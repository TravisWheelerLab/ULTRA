//
//  SequenceStream.hpp
//  ultraP
//
//  Analyses a whole sequence with one continuous run of the model, however
//  long the sequence, in the memory of one buffer of columns.
//
//  When the buffer is full, every traceback path that can still end later
//  is followed backwards at once (UMatrix::Survivors). Commit then does one
//  of three things:
//
//  1. All paths go through one cell (the background row or a match row) of
//     a column: everything before it is final, as in a single window as long
//     as the sequence. Its repeats are found and processed exactly as in a
//     window (a repeat going on past the cell stays open, see below), and
//     the matrix is shifted so that only the columns the model still looks
//     back at stay.
//  2. All paths go through a few cells of a column (a long repeat keeps the
//     paths at its multiples of the period apart; a homopolymer keeps one in
//     nearly every row): each of those paths is kept for the columns before
//     (a segment), and a later commit, whose path comes in through one of
//     the cells, says which. This is as exact as 1. A column with at most
//     MAX_CANDIDATES cells is looked for first, then one with any number.
//     A kept path takes a few bytes per change of row (see KeptPath), so a
//     path that stays in one row costs nearly nothing however long it is.
//     While walking into the next chunk (BeginWalk), 1 keeps its one path as
//     a segment too, so that a stitch may still be in its columns.
//     Failing that, the cut may be inside indels: two alignments of an array
//     side by side, one keeping itself alive with an indel every unit, have
//     a path inside an indel at nearly every column. Each such path is then
//     kept up to the match cell its indel starts from, before the cut
//     (UMatrix::Survivors with midJump), and the later path that comes in
//     through it begins inside the indel, before the segment's last column.
//     As exact as 1.
//  3. Otherwise, or when the segments would take more than segmentBudget,
//     the best path so far is committed. This is the only step of one
//     stream that may differ from one window; it happens only inside
//     repeats much longer than the buffer.
//
//  A repeat open at a commit keeps only its path (symbol, traceback row and
//  score of each column, 13 bytes per base) until it ends, and is then built
//  in one piece from that.
//

#ifndef SequenceStream_hpp
#define SequenceStream_hpp

#include <atomic>
#include <deque>
#include <memory>
#include <mutex>
#include <stdio.h>
#include <string>
#include <vector>

#include "SequenceWindow.hpp"
#include "Symbol.hpp"
#include "repeat.hpp"
#include "umatrix.hpp"

class Ultra;
struct s_uthread;
struct SparseWalk;

// How far back the model reaches, for periods up to maxPeriod with at most
// ins insertions and del deletions (the bounds UMatrix::CreateMatrix derives
// as SteadyState): a column needs previousColumnIndex > minPrevious to be
// steady, looks back lookback columns and sequenceBack symbols.
struct ModelBounds {
  long long minPrevious, lookback, sequenceBack;
};
ModelBounds StreamModelBounds(long long maxPeriod, long long ins,
                              long long del);
// Columns a SequenceStream keeps before a commit point: what the model looks
// back at, and a period before a repeat's first column, with a margin.
unsigned long long StreamKeepColumns(long long maxPeriod, long long ins,
                                     long long del);
// The smallest buffer (--matrix_buffer) a SequenceStream accepts.
unsigned long long StreamMinBuffer(long long maxPeriod, long long ins,
                                   long long del);
// The columns after a cold start before every cell of a column can be
// computed as in a stream that started earlier (the model's warm-up): a
// stitch between the two can only be after them (see StreamScheduler).
unsigned long StreamColdStart(long long maxPeriod, long long ins,
                              long long del);
// The most memory the paths kept inside long repeats (case 2 above) may
// take, for a matrix of matrixBytes: at least STREAM_SEGMENT_BUDGET_MIN
// bytes, and STREAM_SEGMENT_BUDGET_MATRICES matrices. Past it a commit is
// forced: in a long array the paths at every multiple of the period stay
// apart to its end, and each takes a few bytes per change of row (at least
// a symbol per column for the segment).
const double STREAM_SEGMENT_BUDGET_MIN = 256.0 * 1024 * 1024;
const double STREAM_SEGMENT_BUDGET_MATRICES = 4;
double StreamSegmentBudget(double matrixBytes);

// What the streams did in a run (--stream_stats).
struct StreamStats {
  // SequenceStream
  unsigned long long commits = 0;
  unsigned long long forcedCommits = 0; // case 3 above
  unsigned long long multiCommits = 0;  // case 2 above
  unsigned long long indelCuts = 0;     // of those, inside indels
  unsigned long long unresolved = 0;    // kept paths not matched (a bug)
  unsigned long long longRepeats = 0;   // repeats open at a commit
  // StreamScheduler
  unsigned long long chunkSymbols = 0;    // length of a chunk
  unsigned long long coupled = 0;         // boundaries stitched
  unsigned long long checks = 0;          // looks for a stitch
  unsigned long long absorbed = 0;        // chunks nobody had started
  unsigned long long takenOver = 0;       // chunks never stitched
  unsigned long long headsWithoutTail = 0; // stitched in a repeat the
                                           // stream before had not opened
  unsigned long long symbolsExtended = 0; // fed going on into a chunk
  unsigned long long symbolsForeign = 0;  // of chunks taken over or absorbed
  unsigned long long symbolsWasted = 0;   // fed by overtaken streams
  unsigned long long walkColumns = 0;     // of those, by SparseWalk
  // Seconds the streams waited: for a chunk to start, for a window, for the
  // next chunk to exist, for their own start to be final
  double waitJob = 0, waitWindow = 0, waitNext = 0, waitFinal = 0;
  double helping = 0; // seconds threads helped other streams' columns

  StreamStats &operator+=(const StreamStats &o);
  void Print(FILE *out, bool threaded) const;
};

class SequenceStream {
public:
  SequenceStream(Ultra *ultra, s_uthread *uth);
  SequenceStream(const SequenceStream &) = delete;
  SequenceStream &operator=(const SequenceStream &) = delete;
  ~SequenceStream();

  // Starts a sequence whose first symbol is at coordinate start.
  void Begin(const std::string &name, unsigned long seqID, unsigned long start);
  // Analyses the next n symbols of the sequence.
  void Feed(const symbol *s, unsigned long n);
  // Commits the rest of the sequence.
  void End();

  // Moves the repeats completed so far, in sequence order, to out.
  void TakeRepeats(std::vector<RepeatRegion *> &out);

  // The coordinate of the next symbol to feed.
  unsigned long NextCoordinate() const { return base + (unsigned long)n; }

  // A run of columns kept outside the matrix: element k is the column of
  // coordinate coord + k. The ends of a chunk (see Ends) are passed to the
  // next one this way.
  struct Path {
    unsigned long coord = 0;
    size_t contextLength = 0; // elements before are context only
    double scoreBefore = 0;   // true score of the column before element 0
    std::vector<symbol> seq;
    std::vector<int> trace;
    std::vector<double> score; // true scores, in bits (exact: see score_t)
  };

  /*** Stitching overlapping streams (StreamScheduler) ***/

  // A stream that started later (at a cold start) scores each cell as one
  // that came from further back plus an offset, but the offset is the
  // cell's own (where the best path into it came from), not one per
  // period. So a stream that goes on into the next chunk stitches to it
  // only at a cell, past that chunk's warm-up, that both streams settle:
  // every path of each from its later columns goes through it, and so
  // does every cell such a path's scores and pointers come from
  // (UMatrix::Settled). Then the best path of either into any later cell
  // that matters goes through the cell, after it the two are the same path
  // with the same pointers, and its scores differ by the cell's offset:
  // this stream's best path into the cell, the other's out of it.
  // Survivors (where every traceback path goes through) is not enough: an
  // indel's score is a window sum from the column after the one TraceFrom
  // goes on from, so a path can take its score from before the cell, where
  // the later stream's scores still carry its cold start.

  // The cells that commits of this stream, whose start is not known yet
  // (BeginProvisional), settled at coordinates first .. first + count - 1
  // (any thread): rows[k] the row of the one at coordinate first + k and
  // scores[k] its true score, -1 where there is none; false if there is
  // none at all.
  bool CommittedSettled(unsigned long first, unsigned long count,
                        std::vector<int> &rows, std::vector<double> &scores);
  // The first coordinate SettledCell can return for from: the columns not
  // committed (those of the pending segments too) at or after from.
  unsigned long SettleFrom(unsigned long from) const;
  // The latest cell at or after coordinate first, in the columns not
  // committed, that this stream settles from its last columns and whose row
  // is rows[coord - first] (another stream's CommittedSettled): its
  // coordinate, row and true score; false if there is none. In a pending
  // segment the cells are those it settled when it was kept, and those of
  // the path that the cells after it settle into (as ResolveSegments).
  bool SettledCell(unsigned long first, const std::vector<int> &rows,
                   unsigned long &coord, int &row, double &score);
  // Ends this stream at that cell: commits its path up to it. The stitch
  // (the last column that is this stream's; the column before when the
  // cell is a repeat's first) and its row. False if the cell is not in
  // the columns not committed.
  bool StitchAt(unsigned long cutCoord, int cutRow, unsigned long &stitch,
                int &stitchRow);

  // Keeps what stitching to or from another stream needs: the cells each
  // path of a segment settles (see SettledCell). For every stream of a
  // StreamScheduler; a single stream needs none of it.
  void KeepSettled() { keepSettled = true; }

  // While walking into the next chunk (StreamScheduler::StitchTo) the
  // columns are computed by SparseWalk (single-threaded, most indel cells
  // left out): every background and match score and pointer is the same,
  // so Survivors, SettledCell and StitchAt see the same columns. EndWalk
  // makes the next Feed complete the indel cells of the last column first,
  // for the full kernel to go on.
  void BeginWalk();
  void EndWalk();

  // The coordinate after the last column computed (any thread).
  unsigned long ComputedEnd() const {
    return computedEnd.load(std::memory_order_acquire);
  }

  // The repeats of a stream whose start is not known yet are extracted as
  // the commits come, as if it were (BeginProvisional), and each commit's
  // path is kept, with where extraction stood after it. Once the start is
  // known (Settle), with a stitch (trim) only the columns after it are this
  // stream's: they are extracted again from there until extraction stands
  // where it did (nothing then differs), and the rest is kept. A repeat
  // open at the stitch (openAtStitch) starts in the stream before, so its
  // columns here are kept apart (the head) for the two to be joined (see
  // Ends, BuildRepeats).
  void BeginProvisional();
  void Settle(bool trim, unsigned long stitch, bool openAtStitch);
  // What is left at the ends after the last commit (after TakeRepeats):
  // the head (hadHead; headClosed once the repeat ended in this stream) and
  // a repeat still open at the end (tailOpen, from tail).
  struct Ends {
    bool hadHead = false, headClosed = false, tailOpen = false;
    Path head, tail;
  };
  void TakeEnds(Ends &e);
  // Builds the repeats of a repeat's path that runs over several streams.
  void BuildRepeats(const Path &p, std::vector<RepeatRegion *> &out);

  // (after End: the repeats of every commit have been extracted)
  StreamStats Stats() const {
    StreamStats s = stats;
    s.longRepeats += extractedLong.load(std::memory_order_acquire);
    s.walkColumns += walkColumns;
    return s;
  }

  // Cells of a cut looked for first (see case 2 above)
  static const size_t MAX_CANDIDATES = 64;
  static const unsigned long REANCHOR_EVERY = 16384; // symbols

private:
  // A background or match cell of a path: its coordinate and order (-1:
  // none, the path's row there is not known)
  struct PathCell {
    unsigned long coord;
    int order;
    bool operator==(const PathCell &o) const {
      return coord == o.coord && order == o.order;
    }
  };
  unsigned long Coord(unsigned long long col) const {
    return base + (unsigned long)col - 1;
  }

  // Columns after a point a few paths go through, with each of those paths
  // (see AddSegment). The segment's columns are start .. start + seq.size()
  // - 1, right after the segment before's. Path i is the columns
  // enter[i].coord + 1 .. end[i].coord: a path cut inside an indel (see
  // case 2 above) ends at the indel's match cell, before the segment's last
  // column, and a path of the next segment that goes on in it begins right
  // after that cell, before that segment's start.
  // A path of a segment: the row of each column as runs, and the score of
  // each column less the path's scoreBase, in score units (exact, and in
  // range: the path's columns were all in the matrix). Only the scores that
  // are not the column before's plus the step of staying in the same
  // background or match row (StayStep) are stored, so a path that stays in
  // one row takes a few bytes however long it is.
  struct KeptPath {
    struct Run {
      unsigned int length;
      int row;
    };
    struct Score {
      unsigned int at; // column from the path's first
      score_t value;
    };
    std::vector<Run> runs;
    std::vector<Score> scores; // by at
    size_t length = 0;
  };
  // Cells of a path, at columns from its first: length columns from from,
  // all in row
  struct SettledRun {
    unsigned int from;
    unsigned int length;
    int row;
  };

  struct Segment {
    unsigned long start = 0;
    std::vector<symbol> seq;
    // The symbols of coordinates leadStart .. start - 1: those the paths'
    // scores look back at before start (see StayStep)
    unsigned long leadStart = 0;
    std::vector<symbol> lead;
    std::vector<PathCell> end;   // the cell each path ends in
    std::vector<PathCell> enter; // the cell it goes on in before its first
    std::vector<KeptPath> paths;
    std::vector<double> scoreBase;
    // BeginProvisional: as ExtractJob::settled, for the segment's columns.
    // Every path goes through these cells: none ends before one (it would
    // be inside an indel there).
    std::vector<int> settled;
    // BeginProvisional, by path: the cells settled from its last cell
    // alone, and the order of its enter cell if that is one (-1 if not).
    // They hold for the path a later commit picks if its own cells settle
    // down to one cell at the last column, the path's (see
    // ResolveSegments).
    std::vector<std::vector<SettledRun>> pathSettled;
    std::vector<int> pathEnter;
    // The order of the cell of the column before start that the last
    // columns settled when it was kept (-1 if none)
    int enterSettled = -1;

    // The path that ends in c, end.size() if none.
    size_t PathEndingIn(const PathCell &c) const {
      size_t i = 0;
      while (i < end.size() && !(end[i] == c))
        ++i;
      return i;
    }
    unsigned long First(size_t i) const { return enter[i].coord + 1; }
    // The symbol of coordinate c, or false if the segment does not hold it
    bool Symbol(unsigned long c, symbol &s) const {
      if (c >= start) {
        if (c - start >= seq.size())
          return false;
        s = seq[c - start];
        return true;
      }
      if (c < leadStart)
        return false;
      s = lead[c - leadStart];
      return true;
    }
  };
  // The score of column coord of a path in row, less that of the column
  // before when the path is in row there too, if a background or match row
  // and the segment holds the symbols it reads; false otherwise.
  bool StayStep(const Segment &g, int row, unsigned long coord,
                score_t &step) const;
  // Path i of segment g as its first len columns' rows and scores (either
  // may be null), or the row and score of one column (PathRow, PathScoreAt)
  void ExpandPath(const Segment &g, size_t i, size_t len,
                  std::vector<int> *trace, std::vector<score_t> *score) const;
  int PathRow(const Segment &g, size_t i, size_t x) const;
  static size_t KeptBytes(const KeptPath &kp) {
    return sizeof(KeptPath) + kp.runs.capacity() * sizeof(KeptPath::Run) +
           kp.scores.capacity() * sizeof(KeptPath::Score);
  }
  score_t PathScoreAt(const Segment &g, size_t i, size_t x) const;
  // The KeptPath of columns from coordinate first with rows trace and
  // scores score, and its bytes
  KeptPath KeepPath(const Segment &g, unsigned long first,
                    const std::vector<int> &trace,
                    const std::vector<score_t> &score, size_t &bytes) const;

  Ultra *ultra;
  s_uthread *uth;
  UMatrix *matrix;

  std::unique_ptr<SparseWalk> sparse;
  bool walkMode = false;  // BeginWalk until EndWalk
  bool sparseOn = false;  // sparse holds the state of the last column
  unsigned long long walkColumns = 0; // computed by sparse
  void FeedWalk(const symbol *s, unsigned long n);
  void StopSparse();
  StreamStats stats;

  std::unique_ptr<SequenceWindow> buf; // seq[k] is the symbol of column k + 1
  unsigned long long cap = 0;          // symbols the buffer holds
  unsigned long long keep = 0;         // columns kept before a commit point
  unsigned long long n = 0;            // symbols in the buffer
  unsigned long long scanFrom = 1;     // first column not committed
  unsigned long base = 0;              // coordinate of buf->seq[0]
  // True score = stored score + offset, in score units
  long long offset = 0;
  unsigned long sinceAnchor = 0; // symbols since the indel rows were redone

  // The repeats of the committed paths are extracted apart from the
  // columns: each commit queues its path, and they are taken in order by
  // whichever thread holds the token (extracting), a helper of the model's
  // team (see ColumnTeam::Post) or this stream. Only that thread touches
  // done, open and openPath; the stream drains the queue before it reads
  // them.
  struct ExtractJob {
    Path path;
    bool isLast = false;
    bool closeOnly = false; // CheckForcedJoin: close the open repeat
    unsigned long closeAt = 0; // (the coordinate of the path after it)
    std::string name;
    unsigned long seqID = 0;
    // BeginProvisional: by element of path, the row of a cell the stream
    // settled (UMatrix::Settled) at a commit, else -1
    std::vector<int> settled;
  };
  std::deque<ExtractJob> extractQueue;
  std::mutex extractLock;
  std::atomic<bool> extracting{false};
  std::atomic<unsigned long long> extractedLong{0};
  void QueueExtract(ExtractJob &&job);
  void RunExtraction();   // jobs, while no other thread has the token
  void DrainExtraction(); // returns when every queued job is done
  static void ExtractTask(void *stream);
  static const size_t EXTRACT_MAX_QUEUED = 8;

  std::vector<RepeatRegion *> done;

  bool open = false; // a repeat goes on past the last commit
  Path openPath;     // its columns, from its window start

  std::vector<Segment> segments;
  Path segmentContext;      // the columns before the first segment
  size_t pendingBytes = 0;  // held by segments
  size_t segmentBudget = 0; // most they may hold
  bool afterForced = false; // the last commit was forced, at a column of
  int forcedOrder = 0;      // this order
  std::atomic<unsigned long> computedEnd{0};

  // BeginProvisional: every commit's job, and after each where extraction
  // stood (under extractLock)
  struct Mark {
    bool open = false;
    unsigned long openCoord = 0;
    size_t openLength = 0;
    size_t done = 0;
  };
  bool provisional = false;
  bool keepSettled = false; // KeepSettled
  // The segment and path of the last cell SettledCell found in a segment
  // (settledSegment is segments.size() if it found none), for StitchAt
  size_t settledSegment = 0, settledPath = 0;
  std::vector<ExtractJob> rawJobs;
  std::vector<Mark> marks;
  void ProcessJob(ExtractJob &job);
  bool trimPending = false; // the first commit after the stitch not seen yet
  unsigned long trimAfter = 0;
  bool headMode = false; // the open repeat is the head (see Ends)
  bool hadHead = false, headClosed = false;
  Path head;

  void Commit(bool isLast);
  // Returns the column committed to (to, or the background column before it).
  unsigned long long CommitPath(unsigned long long from, int row,
                                unsigned long long to, bool isLast);
  void CheckForcedJoin(int order);
  // Keeps the paths of live as a segment, unless that would take the
  // segments past segmentBudget; returns whether it did.
  bool AddSegment(unsigned long long cut,
                  const std::vector<UMatrix::CellAt> &live);
  unsigned long long TraceInto(unsigned long long col, int row, int &below);
  void ResolveSegments(const PathCell &below, Path &p,
                       std::vector<int> *settled, const PathCell &enter);
  int AppendSettled(std::vector<int> &settled, unsigned long long from,
                    unsigned long long to, int seed = -1);
  std::vector<int> ChainSegments(PathCell enter) const;
  int PickPaths(size_t end, PathCell cell, std::vector<size_t> &pick);
  void PickedPath(Path &p, const std::vector<size_t> &pick, size_t last,
                  size_t len) const;
  void DropSegments();
  void ContextPath(Path &p) const;
  void AppendColumns(Path &p, unsigned long long from,
                     unsigned long long to) const;
  bool TrimToStitch(ExtractJob &job);
  void ExtractPath(const ExtractJob &job);
  void CloseOpen(const ExtractJob &job);
  void Shift(unsigned long long cut);
  double PathScore(unsigned long long col) const;
};

#endif /* SequenceStream_hpp */
