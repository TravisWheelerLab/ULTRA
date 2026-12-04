//
//  SequenceStream.cpp
//  ultraP
//

#include "SequenceStream.hpp"
#include "SparseWalk.hpp"
#include "ultra.hpp"
#include "ColumnTeam.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <string>
#include <thread>

namespace {

// Columns kept before a commit point beyond what the model looks back at.
const long long KEEP_MARGIN = 16;
// The buffer must hold this many times the columns kept at a shift.
const unsigned long long MIN_BUFFER_KEEPS = 8;

// A window and a matrix view onto a Path (see SequenceStream::Path), for
// GetNextRepeat and RepeatRegion. Column j of the view is element j - 1;
// column 0 has only the score of the column before element 0.
struct PathWindow {
  SequenceWindow window;
  std::vector<int> trace;
  std::vector<double> scores;
  UMatrix view;

  PathWindow(const std::vector<symbol> &seq, const std::vector<int> &tr,
             const std::vector<double> &score, double scoreBefore,
             unsigned long coord, const std::string &name,
             unsigned long seqID, const UMatrix &m)
      : window(seq.size() + 1), trace(Trace(tr)),
        scores(Scores(score, scoreBefore)),
        view(UMatrix::PathView(m.cellDescriptions, m.cellsPerColumn,
                               trace.data(), scores.data(), seq.size() + 2)) {
    std::copy(seq.begin(), seq.end(), window.seq);
    window.length = seq.size();
    window.start = coord;
    window.seqID = seqID;
    window.sequenceName = name;
    window.readID = 0; // (Ultra::DeliverRepeats numbers the batches)
  }

  static std::vector<int> Trace(const std::vector<int> &tr) {
    std::vector<int> t(tr.size() + 2, 0);
    std::copy(tr.begin(), tr.end(), t.begin() + 1);
    return t;
  }
  // Relative to the first element (exact: the scores are multiples of
  // 1 / SCORE_SCALE, far from the limits of a double)
  static std::vector<double> Scores(const std::vector<double> &score,
                                    double before) {
    const size_t len = score.size();
    double zero = len > 0 ? score[0] : before;
    std::vector<double> s(len + 2, 0.0);
    s[0] = before - zero;
    for (size_t j = 1; j <= len; ++j)
      s[j] = score[j - 1] - zero;
    s[len + 1] = s[len];
    return s;
  }
};

} // namespace

const size_t SequenceStream::MAX_CANDIDATES;
const unsigned long SequenceStream::REANCHOR_EVERY;

ModelBounds StreamModelBounds(long long p, long long ins, long long del) {
  // Order o has min(ins, o - 1) insertion and min(del, o - 1) deletion
  // cells; the largest order is p.
  ins = std::min(std::max(ins, 0LL), std::max(p - 1, 0LL));
  del = std::min(std::max(del, 0LL), std::max(p - 1, 0LL));
  // A match cell of order o: previous column > o - 1, look-back o - 1, o
  // symbols back; insertion (o, k): > 2o + k + 1, o + k + 1, 2o + k;
  // deletion (o, k): > 3o, o + 1, 2o.
  ModelBounds b = {p - 1, p - 1, p};
  if (ins > 0) {
    b.minPrevious = std::max(b.minPrevious, 2 * p + ins + 1);
    b.lookback = std::max(b.lookback, p + ins + 1);
    b.sequenceBack = std::max(b.sequenceBack, 2 * p + ins);
  }
  if (del > 0) {
    b.minPrevious = std::max(b.minPrevious, 3 * p);
    b.lookback = std::max(b.lookback, p + 1);
    b.sequenceBack = std::max(b.sequenceBack, 2 * p);
  }
  return b;
}

namespace {
// StreamKeepColumns from the model's bounds
unsigned long long KeepColumns(const ModelBounds &b, long long p) {
  long long k = std::max(b.minPrevious, b.lookback) + 2;
  k = std::max(k, b.sequenceBack + 2);
  k = std::max(k, p + 3); // a period before a repeat's first column
  return (unsigned long long)(k + KEEP_MARGIN);
}
} // namespace

unsigned long long StreamKeepColumns(long long p, long long ins,
                                     long long del) {
  return KeepColumns(StreamModelBounds(p, ins, del), p);
}

unsigned long long StreamMinBuffer(long long p, long long ins, long long del) {
  return MIN_BUFFER_KEEPS * StreamKeepColumns(p, ins, del);
}

unsigned long StreamColdStart(long long p, long long ins, long long del) {
  ModelBounds b = StreamModelBounds(p, ins, del);
  return (unsigned long)(b.minPrevious + b.lookback + 2);
}

double StreamSegmentBudget(double matrixBytes) {
  return std::max(STREAM_SEGMENT_BUDGET_MIN,
                  STREAM_SEGMENT_BUDGET_MATRICES * matrixBytes);
}

StreamStats &StreamStats::operator+=(const StreamStats &o) {
  commits += o.commits;
  forcedCommits += o.forcedCommits;
  multiCommits += o.multiCommits;
  indelCuts += o.indelCuts;
  unresolved += o.unresolved;
  longRepeats += o.longRepeats;
  chunkSymbols = std::max(chunkSymbols, o.chunkSymbols);
  coupled += o.coupled;
  absorbed += o.absorbed;
  takenOver += o.takenOver;
  checks += o.checks;
  headsWithoutTail += o.headsWithoutTail;
  symbolsExtended += o.symbolsExtended;
  symbolsForeign += o.symbolsForeign;
  symbolsWasted += o.symbolsWasted;
  walkColumns += o.walkColumns;
  waitJob += o.waitJob;
  waitWindow += o.waitWindow;
  waitFinal += o.waitFinal;
  waitNext += o.waitNext;
  helping += o.helping;
  return *this;
}

namespace {
// "1 commit", "2 commits"
std::string Count(unsigned long long n, const char *one, const char *many) {
  return std::to_string(n) + " " + (n == 1 ? one : many);
}
} // namespace

void StreamStats::Print(FILE *out, bool threaded) const {
  if (forcedCommits == 0)
    fprintf(out, "stream: no forced commits: results do not depend on "
                 "--matrix_buffer or --threads\n");
  else
    fprintf(out,
            "stream: %s inside repeats much longer than --matrix_buffer, "
            "whose paths outgrew the memory for them: the repeats around "
            "them may change with --matrix_buffer or --threads\n",
            Count(forcedCommits, "forced commit", "forced commits").c_str());
  fprintf(out, "stream diagnostics: %s, %s keeping several paths (%llu "
               "cut inside indels), %s still open at a commit\n",
          Count(commits, "commit", "commits").c_str(),
          Count(multiCommits, "commit", "commits").c_str(), indelCuts,
          Count(longRepeats, "repeat", "repeats").c_str());
  if (!threaded)
    return;
  fprintf(out,
          "threads: windows of up to %llu bases; %s joined (%s); %s taken over by "
          "the previous window's run (%llu not started, %llu never joined); "
          "%s joined inside a repeat the previous window had not opened\n",
          chunkSymbols, Count(coupled, "boundary", "boundaries").c_str(),
          Count(checks, "attempt", "attempts").c_str(),
          Count(absorbed + takenOver, "window", "windows").c_str(), absorbed,
          takenOver, Count(headsWithoutTail, "boundary", "boundaries").c_str());
  fprintf(out,
          "threads: bases analyzed twice: %llu going on into the next window "
          "(%llu of them by the sparse kernel), %llu in windows taken over, "
          "%llu by runs overtaken later\n",
          symbolsExtended, walkColumns, symbolsForeign, symbolsWasted);
  fprintf(out,
          "threads: seconds waited by all threads: %.1f for a window to "
          "start, %.1f for input, %.1f for the next window, %.1f for the "
          "window before to be joined; %.1f helping other runs\n",
          waitJob, waitWindow, waitNext, waitFinal, helping);
}

SequenceStream::SequenceStream(Ultra *u, uthread *t) {
  ultra = u;
  uth = t;
  matrix = uth->model->matrix;

  // Column cap + 1 is the column computed without emission at the end.
  cap = matrix->length - 3;

  // Columns kept before a commit point, from the bounds the matrix itself
  // derived. Settings checked --matrix_buffer against StreamKeepColumns,
  // which derives them from -p, -i and -d: a difference is a bug. They
  // cover the columns of an indel too (a cut inside indels needs them, see
  // Shift): its cell's warm-up bound is longer than the indel.
  const SteadyState &st = matrix->steady;
  const long long p = (long long)matrix->maxPeriod - 1;
  keep = KeepColumns(
      {st.minPreviousColumn, st.maxLookback, st.maxSequenceBack}, p);
  const unsigned long long expect = StreamKeepColumns(
      p, (long long)matrix->maxInsertions, (long long)matrix->maxDeletions);
  if (keep != expect || cap < MIN_BUFFER_KEEPS * keep ||
      keep <= (unsigned long long)matrix->MaxTracebackJump() + 2) {
    fprintf(stderr,
            "Internal error: stream buffer %llu, keeps %llu (expected %llu)\n",
            cap, keep, expect);
    abort();
  }

  buf.reset(new SequenceWindow(cap + 1));

  double matrixBytes = (double)(matrix->maxPeriod + 1) *
                       (double)(matrix->length + 1) *
                       (sizeof(score_t) + sizeof(int));
  segmentBudget = (size_t)StreamSegmentBudget(matrixBytes);
}

SequenceStream::~SequenceStream() {
  DrainExtraction();
  for (auto r : done)
    delete r;
}

void SequenceStream::Begin(const std::string &name, unsigned long seqID,
                           unsigned long start) {
  DrainExtraction();
  sparseOn = walkMode = false;
  matrix->RestartMatrix();
  matrix->traceback[0] = 0;
  sinceAnchor = 0;
  buf->sequenceName = name;
  buf->seqID = seqID;
  buf->length = 0;
  buf->start = start;
  n = 0;
  scanFrom = 1;
  base = start;
  offset = 0;
  open = false;
  openPath = Path();
  DropSegments();
  afterForced = false;
  computedEnd.store(start, std::memory_order_release);
  {
    std::lock_guard<std::mutex> g(extractLock);
    provisional = false;
    rawJobs.clear();
    marks.clear();
  }
  trimPending = headMode = hadHead = headClosed = false;
  head = Path();
}

void SequenceStream::BeginWalk() { walkMode = true; }

void SequenceStream::EndWalk() { walkMode = false; }

void SequenceStream::StopSparse() {
  if (!sparseOn)
    return;
  sparse->Finish();
  uth->model->ReanchorIndelCells(buf.get());
  sinceAnchor = 0;
  sparseOn = false;
}

void SequenceStream::FeedWalk(const symbol *s, unsigned long count) {
  UModel *model = uth->model;
  if (!sparse) {
    sparse.reset(new SparseWalk());
    sparse->Init(model);
  }
  unsigned long k = 0;
  while (k < count) {
    if (n == cap) {
      StopSparse();
      Commit(false);
    }
    if (!sparseOn) {
      // The walk kernel starts from the matrix once it holds the columns
      // it looks back at (after a commit, a while later).
      const size_t back = sparse->Back();
      const bool can = n > back + 1 && matrix->previousColumnIndex == n &&
                       sparse->CanStart(buf.get(), (int)n);
      if (!can) {
        unsigned long len = std::min<unsigned long>(
            count - k, std::min<unsigned long>((unsigned long)(cap - n),
                                               REANCHOR_EVERY - sinceAnchor));
        if (n <= back + 1)
          len = std::min<unsigned long>(len, (unsigned long)(back + 2 - n));
        memcpy(buf->seq + n, s + k, len);
        model->CalculateColumns(buf.get(), (int)n, len);
        n += len;
        k += len;
        computedEnd.store(base + (unsigned long)n, std::memory_order_release);
        sinceAnchor += len;
        if (sinceAnchor == REANCHOR_EVERY) {
          model->ReanchorIndelCells(buf.get());
          sinceAnchor = 0;
        }
        continue;
      }
      sparse->Start(buf->seq, (size_t)n - 1, (long long)(base + n - 1));
      sparseOn = true;
    }
    unsigned long len = std::min<unsigned long>(count - k,
                                                (unsigned long)(cap - n));
    for (unsigned long j = 0; j < len; ++j) {
      const symbol y = s[k + j];
      buf->seq[n] = y;
      sparse->Column(y);
      matrix->MoveMatrixForward();
      ++n;
    }
    k += len;
    walkColumns += len;
    computedEnd.store(base + (unsigned long)n, std::memory_order_release);
  }
}

void SequenceStream::Feed(const symbol *s, unsigned long count) {
  if (walkMode) {
    FeedWalk(s, count);
    return;
  }
  StopSparse();
  UModel *model = uth->model;
  unsigned long k = 0;
  while (k < count) {
    if (n == cap)
      Commit(false);
    // As many columns at once as there are before the buffer is full or
    // the next re-anchoring (so that a team can share them)
    unsigned long len = std::min<unsigned long>(
        count - k, std::min<unsigned long>((unsigned long)(cap - n),
                                           REANCHOR_EVERY - sinceAnchor));
    memcpy(buf->seq + n, s + k, len);
    model->CalculateColumns(buf.get(), (int)n, len);
    n += len;
    k += len;
    computedEnd.store(base + (unsigned long)n, std::memory_order_release);
    // Keep the rounding errors of the indel rows from adding up (see
    // UModel::ReanchorIndelCells). Each costs about (i + d) * p^2 / 2, about
    // 1% of the columns in between at -p 500; Shift re-anchors as well.
    sinceAnchor += len;
    if (sinceAnchor == REANCHOR_EVERY) {
      model->ReanchorIndelCells(buf.get());
      sinceAnchor = 0;
    }
  }
}

void SequenceStream::End() {
  StopSparse();
  if (n == 0)
    return;
  Commit(true);
  n = 0;
}

void SequenceStream::TakeRepeats(std::vector<RepeatRegion *> &out) {
  DrainExtraction();
  out.insert(out.end(), done.begin(), done.end());
  done.clear();
}

double SequenceStream::PathScore(unsigned long long col) const {
  int row = matrix->traceback[col];
  cell d = matrix->cellDescriptions[row];
  if (d.type != CT_MATCH && d.type != CT_BACKGROUND)
    row = d.parentIndex;
  return ScoreBits((long long)matrix->ScoreAt(col, row) + offset);
}

void SequenceStream::AppendColumns(Path &p, unsigned long long from,
                                   unsigned long long to) const {
  for (unsigned long long x = from; x <= to; ++x) {
    p.seq.push_back(buf->seq[x - 1]);
    p.trace.push_back(matrix->traceback[x]);
    p.score.push_back(PathScore(x));
  }
}

// The columns before scanFrom (a period and a little more, still in the
// matrix), so that a repeat whose first column is at or after scanFrom finds
// its first period.
void SequenceStream::ContextPath(Path &p) const {
  unsigned long long reach = (unsigned long long)matrix->maxPeriod + 2;
  unsigned long long from = scanFrom > reach ? scanFrom - reach : 1;
  p = Path();
  p.coord = base + (unsigned long)from - 1;
  p.scoreBefore = PathScore(from - 1);
  AppendColumns(p, from, scanFrom - 1);
  p.contextLength = p.seq.size();
}

// Columns scanFrom..to get the path that ends in row of column from (at or
// after to): one every later path goes through, or, when last or forced, the
// best one. Their repeats are found.
unsigned long long SequenceStream::CommitPath(unsigned long long from, int row,
                                              unsigned long long to,
                                              bool isLast) {
  int below = -1;
  const unsigned long long first = TraceInto(from, row, below);
  // A cut in the first column of a repeat would miss it (GetNextRepeat looks
  // for a repeat's first column before the end); the column before is
  // background, and every path goes through it too.
  if (!isLast && from == to && to > scanFrom && matrix->traceback[to] != 0 &&
      matrix->traceback[to - 1] == 0)
    --to;
  Path p;
  // For the stream before to stitch to (see CommittedSettled)
  std::vector<int> settled, settledHere;
  int enter = -1;
  if (provisional) {
    // A forced commit's path goes through its cut, which later paths need
    // not: what it settles is what that cell does.
    const bool forced = !isLast && from > to + 1;
    enter = AppendSettled(
        settledHere, first, to,
        forced ? matrix->cellDescriptions[matrix->traceback[to]].order : -1);
  }
  if (segments.empty()) {
    CheckForcedJoin(below >= 0 ? matrix->cellDescriptions[below].order : -1);
    ContextPath(p);
    if (provisional)
      settled.assign(p.seq.size(), -1);
  } else {
    // The path goes on before its first column in one of the last
    // segment's paths: follow the choices back.
    const unsigned long at = Coord(first - 1);
    ResolveSegments(
        PathCell{at, below >= 0 ? matrix->cellDescriptions[below].order : -1},
        p, provisional ? &settled : nullptr, PathCell{at, enter});
  }
  settled.insert(settled.end(), settledHere.begin(), settledHere.end());
  AppendColumns(p, first, to);
  ExtractJob job;
  job.path = std::move(p);
  job.settled = std::move(settled);
  job.isLast = isLast;
  QueueExtract(std::move(job));
  return to;
}

// Writes the path that ends in row of column col into the traceback down to
// scanFrom, and returns its first column: scanFrom, or, when the last
// segment's paths were cut inside indels (see Commit) and this one is
// inside one at scanFrom, the column after the indel's match cell (below,
// the path's row before its first column, as in TraceFrom).
unsigned long long SequenceStream::TraceInto(unsigned long long col, int row,
                                             int &below) {
  unsigned long long belowCol = scanFrom - 1;
  matrix->TraceFrom(col, row, scanFrom, &below,
                    segments.empty() ? nullptr : &belowCol);
  return belowCol + 1;
}

// After a forced commit nothing makes the next path go through the cell
// it was cut at. When it comes in at another order, the open repeat ends
// at the cut rather than taking columns of another path.
void SequenceStream::CheckForcedJoin(int order) {
  if (!afterForced)
    return;
  afterForced = false;
  if (order == forcedOrder)
    return;
  // Queued rather than closed here: the open repeat belongs to the
  // extractor, which must process the commits before this first.
  ExtractJob job;
  job.closeOnly = true;
  job.closeAt = base + (unsigned long)scanFrom - 1;
  QueueExtract(std::move(job));
}

void SequenceStream::Commit(bool isLast) {
  ++stats.commits;
  UModel *model = uth->model;
  const unsigned long long last = matrix->previousColumnIndex;

  if (isLast) {
    model->CalculateCurrentColumnWithoutEmission();
    unsigned long long endCol = matrix->previousColumnIndex;
    CommitPath(endCol, matrix->BestRowAt(endCol), n, true);
    return;
  }

  // A commit point is looked for in the last three quarters of the buffer.
  const unsigned long long quarter = cap / 4;
  const unsigned long long minCut = scanFrom + quarter;
  // Inside a repeat longer than the buffer the paths usually meet in one of
  // its match rows instead of the background: that cut is as final, and the
  // repeat stays open.
  std::vector<UMatrix::CellAt> live;
  unsigned long long cut = matrix->Survivors(last, minCut, 1, live);
  // Every background and match row
  const size_t allRows = (size_t)matrix->maxPeriod;
  if (cut != 0 && walkMode && AddSegment(cut, live)) {
    // Walking into the next chunk, the path is kept as a segment: the
    // stitch may still be in it (and the columns after the stitch are the
    // next chunk's anyway).
  } else if (cut != 0) {
    cut = CommitPath(cut, matrix->matchRows[live[0].order], cut, false);
  } else if ((cut = matrix->Survivors(last, minCut, MAX_CANDIDATES, live)) !=
                 0 &&
             AddSegment(cut, live)) {
    // A few paths are left (the period and its multiples, say): keep each
    // of them until a later commit says which one it is.
    ++stats.multiCommits;
  } else if ((cut = matrix->Survivors(last, minCut, MAX_CANDIDATES, live,
                                      true)) != 0 &&
             AddSegment(cut, live)) {
    // The same, with paths inside indels at the cut (see case 2 in
    // SequenceStream.hpp). Only where there is no cut without: those are
    // the cuts an unlimited buffer would make.
    ++stats.multiCommits;
    ++stats.indelCuts;
  } else if ((cut = matrix->Survivors(last, minCut, allRows, live)) != 0 &&
             AddSegment(cut, live)) {
    // More paths than that (a homopolymer keeps one in nearly every row)
    ++stats.multiCommits;
  } else if ((cut = matrix->Survivors(last, minCut, allRows, live, true)) !=
                 0 &&
             AddSegment(cut, live)) {
    ++stats.multiCommits;
    ++stats.indelCuts;
  } else {
    // No point every path goes through (or the kept paths would take too
    // much memory): commit the best path so far, at a background column of
    // it in the middle half of the buffer if there is one.
    ++stats.forcedCommits;
    cut = 0;
    matrix->TraceFrom(last, matrix->BestRowAt(last), scanFrom);
    for (unsigned long long x = last - quarter; x >= scanFrom + quarter; --x) {
      if (matrix->traceback[x] == 0) {
        cut = x;
        break;
      }
    }
    if (cut == 0) {
      // Inside a repeat: cut at a match column (an indel column keeps no
      // score of its row).
      cut = last - 2 * quarter;
      while (cut > scanFrom &&
             matrix->cellDescriptions[matrix->traceback[cut]].type != CT_MATCH)
        --cut;
    }
    CommitPath(last, matrix->BestRowAt(last), cut, false);
    afterForced = true;
    forcedOrder = matrix->cellDescriptions[matrix->traceback[cut]].order;
  }
  Shift(cut);
}

// Keeps the paths that end in each of the cells live (of column cut, or,
// for a path inside an indel at cut, before it), for columns scanFrom..cut,
// as a segment (see ResolveSegments), unless the segments would then take
// more than segmentBudget.
bool SequenceStream::AddSegment(unsigned long long cut,
                                const std::vector<UMatrix::CellAt> &live) {
  Segment g;
  g.start = Coord(scanFrom);
  for (unsigned long long x = scanFrom; x <= cut; ++x)
    g.seq.push_back(buf->seq[x - 1]);
  // The symbols before start that the paths' scores look back at: a path
  // begins at most an indel's jump before scanFrom (see TraceInto), and
  // looks back at most a period. (Any range is exact: a score whose symbols
  // the segment does not hold is stored, see KeepPath.)
  const unsigned long long reach = (unsigned long long)matrix->maxPeriod +
                                   (unsigned long long)matrix->MaxTracebackJump() +
                                   2;
  const unsigned long long leadCol = scanFrom > reach ? scanFrom - reach : 1;
  g.leadStart = Coord(leadCol);
  for (unsigned long long x = leadCol; x < scanFrom; ++x)
    g.lead.push_back(buf->seq[x - 1]);
  size_t bytes = (g.seq.size() + g.lead.size()) * sizeof(symbol);
  if (keepSettled) {
    g.enterSettled = AppendSettled(g.settled, scanFrom, cut);
    bytes += g.settled.size() * sizeof(int);
  }

  // Each path is traced and kept in turn (one path's columns at a time),
  // until the segments would take more than segmentBudget.
  std::vector<int> trace;
  std::vector<score_t> score;
  for (const UMatrix::CellAt &c : live) {
    if (pendingBytes + bytes > segmentBudget)
      return false;
    int below = -1;
    const unsigned long long first =
        TraceInto(c.col, matrix->matchRows[c.order], below);
    const double scoreBase = PathScore(first);
    trace.clear();
    score.clear();
    for (unsigned long long x = first; x <= c.col; ++x) {
      trace.push_back(matrix->traceback[x]);
      score.push_back(
          (score_t)std::llround((PathScore(x) - scoreBase) * SCORE_SCALE));
    }
    g.end.push_back(PathCell{Coord(c.col), c.order});
    g.enter.push_back(PathCell{
        Coord(first - 1),
        below >= 0 ? matrix->cellDescriptions[below].order : -1});
    g.scoreBase.push_back(scoreBase);
    size_t pathBytes = 0;
    g.paths.push_back(KeepPath(g, Coord(first), trace, score, pathBytes));
    std::vector<int> rows;
    g.pathEnter.push_back(
        keepSettled ? AppendSettled(rows, first, c.col, c.order) : -1);
    std::vector<SettledRun> runs;
    for (size_t x = 0; x < rows.size(); ++x) {
      if (rows[x] < 0)
        continue;
      if (!runs.empty() && runs.back().row == rows[x] &&
          runs.back().from + runs.back().length == x)
        ++runs.back().length;
      else
        runs.push_back(SettledRun{(unsigned int)x, 1, rows[x]});
    }
    runs.shrink_to_fit();
    bytes += pathBytes + runs.size() * sizeof(SettledRun);
    g.pathSettled.push_back(std::move(runs));
  }
  if (pendingBytes + bytes > segmentBudget)
    return false;
  if (segments.empty())
    ContextPath(segmentContext);
  pendingBytes += bytes;
  segments.push_back(std::move(g));

  // Paths of earlier segments that no later path goes on into are dropped.
  for (size_t k = segments.size() - 1; k > 0; --k) {
    const Segment &later = segments[k];
    Segment &earlier = segments[k - 1];
    size_t kept = 0;
    for (size_t i = 0; i < earlier.end.size(); ++i) {
      bool used = std::find(later.enter.begin(), later.enter.end(),
                            earlier.end[i]) != later.enter.end();
      if (!used) {
        pendingBytes -= KeptBytes(earlier.paths[i]) +
                        earlier.pathSettled[i].size() * sizeof(SettledRun);
        continue;
      }
      if (kept != i) {
        earlier.end[kept] = earlier.end[i];
        earlier.enter[kept] = earlier.enter[i];
        earlier.paths[kept] = std::move(earlier.paths[i]);
        earlier.scoreBase[kept] = earlier.scoreBase[i];
        earlier.pathSettled[kept] = std::move(earlier.pathSettled[i]);
        earlier.pathEnter[kept] = earlier.pathEnter[i];
      }
      ++kept;
    }
    earlier.end.resize(kept);
    earlier.enter.resize(kept);
    earlier.paths.resize(kept);
    earlier.scoreBase.resize(kept);
    earlier.pathSettled.resize(kept);
    earlier.pathEnter.resize(kept);
  }
  return true;
}

bool SequenceStream::StayStep(const Segment &g, int row, unsigned long coord,
                              score_t &step) const {
  const UModel *model = uth->model;
  const cell &d = matrix->cellDescriptions[row];
  if (d.type == CT_BACKGROUND) {
    step = model->tscore[CT_BACKGROUND][CT_BACKGROUND];
    return true;
  }
  if (d.type != CT_MATCH || coord < (unsigned long)d.order)
    return false;
  symbol s, before;
  if (!g.Symbol(coord, s) || !g.Symbol(coord - (unsigned long)d.order, before))
    return false;
  step = model->tscore[CT_MATCH][CT_MATCH] + model->mscore[before][s] -
         model->bscore[s];
  return true;
}

SequenceStream::KeptPath
SequenceStream::KeepPath(const Segment &g, unsigned long first,
                         const std::vector<int> &trace,
                         const std::vector<score_t> &score,
                         size_t &bytes) const {
  KeptPath kp;
  kp.length = trace.size();
  for (size_t x = 0; x < trace.size(); ++x) {
    const int row = trace[x];
    if (!kp.runs.empty() && kp.runs.back().row == row)
      ++kp.runs.back().length;
    else
      kp.runs.push_back(KeptPath::Run{1, row});
    score_t step;
    // (a step is exact: the stored score is the same either way)
    const bool stays = x > 0 && trace[x - 1] == row &&
                       StayStep(g, row, first + (unsigned long)x, step) &&
                       (long long)score[x - 1] + step == (long long)score[x];
    if (!stays)
      kp.scores.push_back(KeptPath::Score{(unsigned int)x, score[x]});
  }
  kp.runs.shrink_to_fit();
  kp.scores.shrink_to_fit();
  bytes = KeptBytes(kp);
  return kp;
}

void SequenceStream::ExpandPath(const Segment &g, size_t i, size_t len,
                                std::vector<int> *trace,
                                std::vector<score_t> *score) const {
  const KeptPath &kp = g.paths[i];
  const unsigned long first = g.First(i);
  len = std::min(len, kp.length);
  size_t x = 0, next = 0;
  score_t last = 0;
  for (const KeptPath::Run &r : kp.runs) {
    for (unsigned int k = 0; k < r.length && x < len; ++k, ++x) {
      if (trace != nullptr)
        trace->push_back(r.row);
      if (score == nullptr)
        continue;
      if (next < kp.scores.size() && kp.scores[next].at == x) {
        last = kp.scores[next++].value;
      } else {
        score_t step = 0;
        StayStep(g, r.row, first + (unsigned long)x, step);
        last += step;
      }
      score->push_back(last);
    }
    if (x >= len)
      break;
  }
}

int SequenceStream::PathRow(const Segment &g, size_t i, size_t x) const {
  for (const KeptPath::Run &r : g.paths[i].runs) {
    if (x < r.length)
      return r.row;
    x -= r.length;
  }
  return -1;
}

score_t SequenceStream::PathScoreAt(const Segment &g, size_t i,
                                    size_t x) const {
  std::vector<score_t> score;
  ExpandPath(g, i, x + 1, nullptr, &score);
  return score.back();
}

// The path goes on from cell below at the end of the last segment: picks
// the segments' paths it takes, back to the first, and puts them after the
// segments' context in p. With settled, the rows of the cells settled are
// put there too: those each segment settled from its last columns, and,
// while the cells after a segment settle down to one cell at its last column
// (enter for the last segment), the cells its path settles from that cell.
// Settled follows the cells back one column at a time, so this finds what it
// would find from the commit's last columns had it kept the segments'
// columns (or fewer).
void SequenceStream::ResolveSegments(const PathCell &below, Path &p,
                                     std::vector<int> *settled,
                                     const PathCell &enter) {
  std::vector<size_t> pick(segments.size(), 0);
  CheckForcedJoin(PickPaths(segments.size(), below, pick));
  // The segments whose path's own settled cells hold
  const std::vector<int> chain = ChainSegments(enter);
  const size_t last = segments.size() - 1;
  PickedPath(p, pick, last, segments[last].paths[pick[last]].length);
  if (settled != nullptr) {
    // By coordinate: element k of p is at p.coord + k
    settled->assign(p.seq.size(), -1);
    auto put = [&](unsigned long c, int row) {
      if (c >= p.coord && c - p.coord < settled->size())
        (*settled)[c - p.coord] = row;
    };
    for (size_t k = 0; k < segments.size(); ++k) {
      const Segment &g = segments[k];
      if (g.settled.size() == g.seq.size())
        for (size_t j = 0; j < g.settled.size(); ++j)
          if (g.settled[j] >= 0)
            put(g.start + (unsigned long)j, g.settled[j]);
      if (chain[k] == (int)pick[k])
        for (const SettledRun &r : g.pathSettled[pick[k]])
          for (unsigned int x = 0; x < r.length; ++x)
            put(g.First(pick[k]) + (unsigned long)(r.from + x), r.row);
    }
  }
  DropSegments();
}

// Picks the paths of segments end - 1 down to 0: each the one the path
// after it, which enters from cell, goes on in. Returns the order the
// first one enters from.
int SequenceStream::PickPaths(size_t end, PathCell cell,
                              std::vector<size_t> &pick) {
  for (size_t k = end; k-- > 0;) {
    const Segment &g = segments[k];
    size_t i = g.PathEndingIn(cell);
    if (i == g.end.size()) {
      // Cannot happen when the segments are built as in AddSegment (reported
      // at the end of the run); take the first.
      ++stats.unresolved;
      i = 0;
    }
    pick[k] = i;
    cell = g.enter[i];
  }
  return cell.order;
}

// The segments' context, then the paths pick of segments 0..last, of the
// last only its first len columns. Each path begins right after the one
// before ends (it enters from that one's last cell), so the columns follow
// each other; their symbols are the segments', by coordinate.
void SequenceStream::PickedPath(Path &p, const std::vector<size_t> &pick,
                                size_t last, size_t len) const {
  p = segmentContext;
  for (size_t k = 0; k <= last; ++k) {
    const Segment &g = segments[k];
    const size_t i = pick[k];
    const size_t n = k < last ? g.paths[i].length : len;
    std::vector<score_t> score;
    ExpandPath(g, i, n, &p.trace, &score);
    for (score_t v : score)
      p.score.push_back(g.scoreBase[i] + ScoreBits(v));
  }
  for (size_t k = 0; k <= last && p.seq.size() < p.trace.size(); ++k)
    p.seq.insert(p.seq.end(), segments[k].seq.begin(), segments[k].seq.end());
  p.seq.resize(p.trace.size());
}

void SequenceStream::DropSegments() {
  segments.clear();
  segmentContext = Path();
  pendingBytes = 0;
}

// From the last segment back, the path of each that the cells after it
// settle into: the one that ends in cell enter for the last segment, then
// the one that ends in the cell the path of each settles to before its
// first column. -1 from the first segment where there is none.
std::vector<int> SequenceStream::ChainSegments(PathCell enter) const {
  std::vector<int> chain(segments.size(), -1);
  for (size_t k = segments.size(); k-- > 0;) {
    const Segment &g = segments[k];
    if (enter.order >= 0) {
      const size_t i = g.PathEndingIn(enter);
      if (i < g.end.size())
        chain[k] = (int)i;
    }
    // A cell once settled stays settled: what the segment's own last
    // columns settled when it was kept holds too.
    if (chain[k] >= 0 && g.pathEnter[chain[k]] >= 0)
      enter = PathCell{g.enter[chain[k]].coord, g.pathEnter[chain[k]]};
    else
      enter = PathCell{g.start - 1, g.enterSettled};
  }
  return chain;
}

// Appends to settled, for columns from..to, the row of each cell this
// stream settles from its last columns (UMatrix::Settled), or with seed
// from the cell of that order in column to alone, -1 elsewhere. Returns the
// order of the cell it settles in column from - 1, -1 if none.
int SequenceStream::AppendSettled(std::vector<int> &settled,
                                  unsigned long long from,
                                  unsigned long long to, int seed) {
  std::vector<int> all;
  const unsigned long long low = from > 1 ? from - 1 : from;
  matrix->Settled(seed >= 0 ? to : matrix->previousColumnIndex, low,
                  ultra->settings->show_deltas, all, seed);
  for (unsigned long long x = from; x <= to; ++x) {
    const size_t k = (size_t)(x - low);
    settled.push_back(k < all.size() && all[k] >= 0 ? matrix->matchRows[all[k]]
                                                    : -1);
  }
  return low < from && !all.empty() ? all[0] : -1;
}

void SequenceStream::QueueExtract(ExtractJob &&job) {
  job.name = buf->sequenceName;
  job.seqID = buf->seqID;
  size_t queued;
  {
    std::lock_guard<std::mutex> g(extractLock);
    if (provisional)
      rawJobs.push_back(job);
    extractQueue.push_back(std::move(job));
    queued = extractQueue.size();
  }
  ColumnTeam *team = uth->model->team;
  if (queued > EXTRACT_MAX_QUEUED)
    DrainExtraction();
  else if (team == nullptr || !team->Post(&SequenceStream::ExtractTask, this))
    RunExtraction();
}

void SequenceStream::ExtractTask(void *stream) {
  ((SequenceStream *)stream)->RunExtraction();
}

void SequenceStream::RunExtraction() {
  while (true) {
    bool free = false;
    if (!extracting.compare_exchange_strong(free, true,
                                            std::memory_order_acquire))
      return; // another thread takes the jobs
    while (true) {
      ExtractJob job;
      {
        std::lock_guard<std::mutex> g(extractLock);
        if (extractQueue.empty())
          break;
        job = std::move(extractQueue.front());
        extractQueue.pop_front();
      }
      ProcessJob(job);
      std::lock_guard<std::mutex> g(extractLock);
      if (provisional) {
        Mark m;
        m.open = open;
        m.openCoord = openPath.coord;
        m.openLength = openPath.seq.size();
        m.done = done.size();
        marks.push_back(m);
      }
    }
    extracting.store(false, std::memory_order_release);
    // A job queued after the last look, while the token was still held
    std::lock_guard<std::mutex> g(extractLock);
    if (extractQueue.empty())
      return;
  }
}

void SequenceStream::DrainExtraction() {
  while (true) {
    RunExtraction();
    {
      std::lock_guard<std::mutex> g(extractLock);
      if (extractQueue.empty() &&
          !extracting.load(std::memory_order_acquire))
        return;
    }
    std::this_thread::yield();
  }
}

void SequenceStream::ProcessJob(ExtractJob &job) {
  if (job.closeOnly) {
    // A close before the stitch is for the stream before's columns.
    if (open && !(trimPending && job.closeAt <= trimAfter))
      CloseOpen(job);
  } else if (!trimPending || TrimToStitch(job)) {
    ExtractPath(job);
  }
}

// Finds and processes the repeats of the elements of the job's path after
// its context, which have their final traceback: the open repeat goes on
// into them, and a repeat still going at the end of the path (not when it is
// the last) is kept open.
void SequenceStream::ExtractPath(const ExtractJob &job) {
  const Path &p = job.path;
  const bool isLast = job.isLast;
  const size_t len = p.seq.size();
  PathWindow pw(p.seq, p.trace, p.score, p.scoreBefore, p.coord, job.name,
                job.seqID, *matrix);
  const std::vector<int> &trace = pw.trace; // by view column

  size_t pos = p.contextLength + 1;
  if (open) {
    size_t x = pos;
    for (; x <= len && trace[x] != 0; ++x) {
      openPath.seq.push_back(p.seq[x - 1]);
      openPath.trace.push_back(trace[x]);
      openPath.score.push_back(p.score[x - 1]);
    }
    if (x > len && !isLast)
      return;
    // GetNextRepeat takes the end score from the background column after a
    // repeat, so that column is part of the path.
    if (x <= len) {
      openPath.seq.push_back(p.seq[x - 1]);
      openPath.trace.push_back(trace[x]);
      openPath.score.push_back(p.score[x - 1]);
    }
    CloseOpen(job); // a head is kept, to be joined
    pos = x;
  }

  int at = (int)pos;
  RepeatRegion *r;
  while ((r = GetNextRepeat(&pw.window, &pw.view, &at)) != nullptr) {
    size_t endCol = r->windowStart + r->repeatLength;
    if (!isLast && endCol >= len && trace[len] != 0) {
      // Still going: keep its path from the column after its window start
      // (view column a); its first period is background in the path.
      extractedLong.fetch_add(1, std::memory_order_relaxed);
      open = true;
      const size_t a = r->windowStart;
      const size_t first = a + r->repeatPeriod + 1;
      openPath = Path();
      openPath.coord = p.coord + (unsigned long)a;
      openPath.scoreBefore = a > 0 ? p.score[a - 1] : p.scoreBefore;
      for (size_t x = a + 1; x <= len; ++x) {
        openPath.seq.push_back(p.seq[x - 1]);
        openPath.trace.push_back(x < first ? 0 : trace[x]);
        openPath.score.push_back(p.score[x - 1]);
      }
      delete r;
      break;
    }
    ultra->ProcessRepeat(r, &pw.window, &pw.view, uth);
    done.push_back(r);
  }
}

// Builds the open repeat from its path, as GetNextRepeat would have from a
// window holding all of it.
void SequenceStream::CloseOpen(const ExtractJob &job) {
  open = false;
  if (headMode) {
    // Its first columns are the stream before's: kept, to be joined.
    headMode = false;
    headClosed = true;
    head = std::move(openPath);
    openPath = Path();
    return;
  }
  PathWindow pw(openPath.seq, openPath.trace, openPath.score,
                openPath.scoreBefore, openPath.coord, job.name, job.seqID,
                *matrix);
  int pos = 1;
  RepeatRegion *r;
  while ((r = GetNextRepeat(&pw.window, &pw.view, &pos)) != nullptr) {
    ultra->ProcessRepeat(r, &pw.window, &pw.view, uth);
    done.push_back(r);
  }
  openPath = Path();
}

// Drops the columns before cut - keep. Column cut + 1 is the next to commit.
// A path cut inside an indel goes back at most MaxTracebackJump() + 2
// columns before cut, fewer than keep: its columns stay.
void SequenceStream::Shift(unsigned long long cut) {
  // Even, because ScoreColumn keeps the full columns by parity.
  unsigned long long shift = cut > keep ? cut - keep : 0;
  shift &= ~1ULL;
  if (shift > 0) {
    // Keep the scores near zero: the background score falls every column.
    score_t adjustment = -matrix->HistoryAt(shift, 0);
    std::copy(buf->seq + shift, buf->seq + n, buf->seq);
    matrix->ShiftColumns(shift, adjustment);
    offset -= adjustment;
    n -= shift;
    base += (unsigned long)shift;
  }
  scanFrom = cut + 1 - shift;
  uth->model->ReanchorIndelCells(buf.get());
  sinceAnchor = 0;
}

/*** Stitching ***/

bool SequenceStream::CommittedSettled(unsigned long first,
                                      unsigned long count,
                                      std::vector<int> &rows,
                                      std::vector<double> &scores) {
  rows.assign(count, -1);
  scores.assign(count, 0);
  bool any = false;
  const unsigned long until = first + count;
  std::lock_guard<std::mutex> g(extractLock);
  // The commits' columns (after their context) follow each other
  for (size_t k = rawJobs.size(); k-- > 0;) {
    const ExtractJob &job = rawJobs[k];
    const Path &p = job.path;
    if (job.closeOnly || p.seq.empty() || job.settled.size() != p.seq.size())
      continue;
    const unsigned long from =
        std::max(first, p.coord + (unsigned long)p.contextLength);
    const unsigned long end = p.coord + (unsigned long)p.seq.size();
    if (end <= first)
      break;
    for (unsigned long c = from; c < std::min(end, until); ++c) {
      const size_t i = (size_t)(c - p.coord);
      const int r = job.settled[i];
      if (r >= 0 && p.trace[i] == r) {
        rows[c - first] = r;
        scores[c - first] = p.score[i];
        any = true;
      }
    }
  }
  return any;
}

unsigned long SequenceStream::SettleFrom(unsigned long from) const {
  const unsigned long earliest =
      segments.empty()
          ? base + (unsigned long)scanFrom - 1
          : segmentContext.coord + (unsigned long)segmentContext.seq.size();
  return std::max(from, earliest);
}

bool SequenceStream::SettledCell(unsigned long first,
                                 const std::vector<int> &rows,
                                 unsigned long &coord, int &row,
                                 double &score) {
  auto wanted = [&](unsigned long c, int r) {
    return c >= first && c - first < rows.size() && rows[c - first] == r;
  };
  settledSegment = segments.size();
  // The uncommitted columns (and the column before them, for the segments)
  const unsigned long uncommitted = base + (unsigned long)scanFrom - 1;
  const bool inSegments = !segments.empty() && first < uncommitted;
  unsigned long long low = scanFrom;
  if (inSegments)
    low = scanFrom - 1;
  else if (first > uncommitted)
    low = first - base + 1;
  std::vector<int> all;
  matrix->Settled(matrix->previousColumnIndex, low,
                  ultra->settings->show_deltas, all);
  for (size_t k = all.size(); k-- > 0;) {
    const unsigned long long x = low + k;
    if (x < scanFrom)
      break;
    if (all[k] < 0)
      continue;
    const int r = matrix->matchRows[all[k]];
    const unsigned long c = base + (unsigned long)x - 1;
    if (wanted(c, r)) {
      coord = c;
      row = r;
      score = ScoreBits((long long)matrix->ScoreAt(x, r) + offset);
      return true;
    }
  }
  if (!inSegments || all.empty())
    return false;
  // The pending segments, latest first: the cells settled from the last
  // columns when the segment was kept, and those of the path the cells after
  // it settle into (in the segment's own columns: a path that begins before
  // them is inside an indel there)
  const std::vector<int> chain =
      ChainSegments(PathCell{uncommitted - 1, all[0]});
  for (size_t k = segments.size(); k-- > 0;) {
    const Segment &g = segments[k];
    const unsigned long start = g.start;
    // The path each cell is on: chain[k] for the cells it settles; any path
    // for those settled from the last columns, which every path goes
    // through (another path's trace may only label an indel column with
    // the row)
    std::vector<int> settled(g.seq.size(), -1), path(g.seq.size(), -1);
    if (g.settled.size() == g.seq.size())
      settled = g.settled;
    if (chain[k] >= 0)
      for (const SettledRun &r : g.pathSettled[chain[k]])
        for (unsigned int x = 0; x < r.length; ++x) {
          const unsigned long at =
              g.First(chain[k]) + (unsigned long)(r.from + x);
          if (at < start || at - start >= settled.size())
            continue;
          settled[at - start] = r.row;
          path[at - start] = chain[k];
        }
    for (size_t j = settled.size(); j-- > 0;) {
      const unsigned long c = start + (unsigned long)j;
      if (c < first)
        return false;
      if (settled[j] < 0 || !wanted(c, settled[j]))
        continue;
      const size_t i = path[j] >= 0 ? (size_t)path[j] : 0;
      // (every path has the columns of a cell they all go through)
      const size_t x = (size_t)(c - g.First(i));
      if (x >= g.paths[i].length)
        continue; // (cannot happen: the path has every cell they all go through)
      coord = c;
      row = settled[j];
      score = g.scoreBase[i] + ScoreBits(PathScoreAt(g, i, x));
      settledSegment = k;
      settledPath = i;
      return true;
    }
  }
  return false;
}

bool SequenceStream::StitchAt(unsigned long cutCoord, int cutRow,
                              unsigned long &stitch, int &stitchRow) {
  if (cutCoord >= base + (unsigned long)scanFrom - 1) {
    const unsigned long long col = cutCoord - base + 1;
    if (col > matrix->previousColumnIndex)
      return false;
    unsigned long long s = CommitPath(col, cutRow, col, false);
    stitch = base + (unsigned long)s - 1;
    stitchRow = matrix->traceback[s];
    return true;
  }
  // In a segment: the path into the cell is the one SettledCell found it on,
  // and the paths of the segments before that it goes on in.
  const size_t at = settledSegment;
  if (at >= segments.size())
    return false;
  const Segment &g = segments[at];
  // (the cell SettledCell found, in its segment's own columns)
  const unsigned long start = g.start;
  if (cutCoord < start || cutCoord - start >= g.seq.size())
    return false;
  const size_t j = (size_t)(cutCoord - g.First(settledPath));
  if (PathRow(g, settledPath, j) != cutRow)
    return false;
  std::vector<size_t> pick(at + 1, 0);
  pick[at] = settledPath;
  CheckForcedJoin(PickPaths(at, g.enter[settledPath], pick));
  Path p;
  PickedPath(p, pick, at, j + 1);
  // As CommitPath: not in the first column of a repeat
  size_t last = p.seq.size() - 1;
  if (last > p.contextLength && p.trace[last] != 0 && p.trace[last - 1] == 0) {
    p.seq.pop_back();
    p.trace.pop_back();
    p.score.pop_back();
    --last;
  }
  stitch = p.coord + (unsigned long)last;
  stitchRow = p.trace[last];
  DropSegments();
  ExtractJob job;
  job.path = std::move(p);
  QueueExtract(std::move(job));
  return true;
}

void SequenceStream::BeginProvisional() {
  {
    std::lock_guard<std::mutex> g(extractLock);
    provisional = true;
  }
}

void SequenceStream::Settle(bool trim, unsigned long stitch,
                            bool openAtStitch) {
  DrainExtraction();
  std::vector<ExtractJob> raw;
  std::vector<Mark> mk;
  {
    std::lock_guard<std::mutex> g(extractLock);
    raw.swap(rawJobs);
    mk.swap(marks);
    provisional = false;
  }
  if (!trim)
    return; // the commits were extracted as they are
  // What extraction from this stream's own start found
  std::vector<RepeatRegion *> early;
  early.swap(done);
  const bool earlyOpen = open;
  Path earlyOpenPath = std::move(openPath);
  // Again from the stitch, until extraction stands where it did
  open = false;
  openPath = Path();
  trimPending = true;
  trimAfter = stitch;
  headMode = hadHead = headClosed = false;
  head = Path();
  if (openAtStitch) {
    // The repeat open at the stitch goes on here: its columns from the
    // stitch on are the head.
    headMode = hadHead = open = true;
    openPath.coord = stitch + 1;
  }
  size_t same = raw.size();
  for (size_t i = 0; i < raw.size(); ++i) {
    ProcessJob(raw[i]);
    if (trimPending || headMode)
      continue;
    const Mark &m = mk[i];
    if (open == m.open &&
        (!open || (openPath.coord == m.openCoord &&
                   openPath.seq.size() == m.openLength))) {
      same = i;
      break;
    }
  }
  if (same < raw.size()) {
    // After commit `same` extraction stands where the provisional one did:
    // keep the repeats that one found after it, and its open repeat.
    for (size_t k = 0; k < mk[same].done; ++k)
      delete early[k];
    done.insert(done.end(), early.begin() + (std::ptrdiff_t)mk[same].done,
                early.end());
    open = earlyOpen;
    openPath = std::move(earlyOpenPath);
  } else {
    for (auto r : early)
      delete r;
  }
  trimPending = false;
}

// The first commit's path of a stream with a stitch: the columns up to the
// stitch become context (they are the stream before's). False when the
// whole path is before it.
bool SequenceStream::TrimToStitch(ExtractJob &job) {
  Path &p = job.path;
  const unsigned long end = p.coord + (unsigned long)p.seq.size();
  if (end <= trimAfter + 1)
    return false; // every column up to the stitch
  trimPending = false;
  size_t f = trimAfter >= p.coord ? (size_t)(trimAfter - p.coord + 1) : 0;
  if (f > p.contextLength)
    p.contextLength = f;
  if (headMode)
    openPath.scoreBefore =
        p.contextLength > 0 ? p.score[p.contextLength - 1] : p.scoreBefore;
  return true;
}

void SequenceStream::TakeEnds(Ends &e) {
  DrainExtraction();
  e = Ends();
  e.hadHead = hadHead;
  if (headMode) {
    // The repeat did not end here: all of it so far is the head
    e.head = std::move(openPath);
    e.headClosed = false;
  } else {
    e.head = std::move(head);
    e.headClosed = headClosed;
    if (open) {
      e.tailOpen = true;
      e.tail = std::move(openPath);
    }
  }
  open = headMode = hadHead = headClosed = false;
  openPath = Path();
  head = Path();
}

void SequenceStream::BuildRepeats(const Path &p,
                                  std::vector<RepeatRegion *> &out) {
  PathWindow pw(p.seq, p.trace, p.score, p.scoreBefore, p.coord,
                buf->sequenceName, buf->seqID, *matrix);
  int pos = (int)p.contextLength + 1;
  RepeatRegion *r;
  while ((r = GetNextRepeat(&pw.window, &pw.view, &pos)) != nullptr) {
    ultra->ProcessRepeat(r, &pw.window, &pw.view, uth);
    out.push_back(r);
  }
}

