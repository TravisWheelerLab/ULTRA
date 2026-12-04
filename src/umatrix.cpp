/*
 umatrix.cpp

 */

#include "UltraError.hpp"
#include "umatrix.hpp"
#include <algorithm>
#include <cassert>
#include <stdio.h>

// The current column is complete: the next one becomes current.
void UMatrix::MoveMatrixForward() {
  previousColumnIndex = currentColumnIndex;
  ++currentColumnIndex;

  currentScoreColumn = ScoreColumn(currentColumnIndex);
  previousScoreColumn = ScoreColumn(previousColumnIndex);

  currentTracebackColumn = tracebackColumns[currentColumnIndex];
}

void UMatrix::MoveTo(unsigned long long col) {
  assert(col >= 1);
  previousColumnIndex = col - 1;
  currentColumnIndex = col;
  currentScoreColumn = ScoreColumn(currentColumnIndex);
  previousScoreColumn = ScoreColumn(previousColumnIndex);
  currentTracebackColumn = tracebackColumns[currentColumnIndex];
}

void UMatrix::RecordHistory(unsigned long long col) {
  score_t *full = ScoreColumn(col);
  for (unsigned long long o = 0; o < maxPeriod; ++o)
    history[o * historyStride + col] = full[matchRows[o]];
}

double UMatrix::BitsAt(unsigned long long col, int row) const {
  if (pathScores != NULL)
    return pathScores[col];
  return ScoreBits(ScoreAt(col, row));
}

score_t UMatrix::ScoreAt(unsigned long long col, int row) const {
  cell d = cellDescriptions[row];
  if (d.type == CT_MATCH || d.type == CT_BACKGROUND)
    return HistoryAt(col, d.order);
  if (IsFullColumn(col))
    return ScoreColumn(col)[row];
  fprintf(stderr,
          "UMatrix: column %llu keeps only its background and match rows\n",
          col);
  abort();
}

// The score of row in the column d before the current one (d = 0 is the
// current column, read as it is being filled).
score_t UMatrix::PreviousScore(int row, int d) {
  score_t s = NEG_INF;

  if (d < length) {
    unsigned long long c = currentColumnIndex - d;
    if (c == currentColumnIndex)
      s = currentScoreColumn[row];
    else
      s = ScoreAt(c, row);
  }

  return s;
}

void UMatrix::RestartMatrix() {
  currentColumnIndex = 1;
  previousColumnIndex = 0;

  previousScoreColumn = ScoreColumn(0);
  currentScoreColumn = ScoreColumn(1);

  currentTracebackColumn = tracebackColumns[1];

  for (unsigned long long i = 0; i < cellsPerColumn; ++i) {
    previousScoreColumn[i] = 0;
  }
  for (unsigned long long o = 0; o < maxPeriod + 1; ++o) {
    history[o * historyStride] = 0;
  }
  for (unsigned long long i = 0; i < maxPeriod + 1; ++i) {
    tracebackColumns[0][i] = 0;
  }
}

/** UMATRIX CLASS MANAGEMENT ***/

/*
 CreateMatrix allocates and initializes resources used by UMatrix:
 1. Count the number of cells in a column.
 2. Create the cellDescriptions array
 3. Allocate matrices
 4. Assign columns
 5. Initialize the 0th columns
 */

void UMatrix::CreateMatrix() {

  int numberOfCells = 0;

  // Calculate the number of cells needed
  for (int i = 0; i < maxPeriod; ++i) {
    ++numberOfCells;

    if (i <= maxInsertions) {
      if (i > 1) {
        numberOfCells += i - 1;
      }
    }

    else {
      numberOfCells += maxInsertions;
    }

    if (i <= maxDeletions) {
      if (i > 1) {
        numberOfCells += i - 1;
      }
    }

    else {
      numberOfCells += maxDeletions;
    }
  }

  cellsPerColumn = numberOfCells;
  cellDescriptions = (cell *)malloc(sizeof(cell) * (cellsPerColumn + 1));
  int cellIndex = 1;

  // 0th order cell description
  cellDescriptions[0].type = CT_BACKGROUND;
  cellDescriptions[0].parentIndex = 0;
  cellDescriptions[0].order = 0;
  cellDescriptions[0].indelNumber = 0;

  for (int i = 1; i < maxPeriod; ++i) {
    int matchIndex = cellIndex;

    cellDescriptions[cellIndex].type = CT_MATCH;
    cellDescriptions[cellIndex].parentIndex = 0;
    cellDescriptions[cellIndex].order = i;
    cellDescriptions[cellIndex].indelNumber = 0;

    ++cellIndex;

    int numIns = maxInsertions;
    int numDel = maxDeletions;

    if (numIns >= i) {
      numIns = i - 1;
    }

    if (numDel >= i) {
      numDel = i - 1;
    }

    // Calculate insertion descriptions
    for (int j = 0; j < numIns; ++j) {
      cellDescriptions[cellIndex].type = CT_INSERTION;
      cellDescriptions[cellIndex].order = i;
      cellDescriptions[cellIndex].parentIndex = matchIndex;
      cellDescriptions[cellIndex].indelNumber = j + 1;
      cellIndex++;
    }

    // Calculate deletion descriptions
    for (int j = 0; j < numDel; ++j) {
      cellDescriptions[cellIndex].type = CT_DELETION;
      cellDescriptions[cellIndex].order = i;
      cellDescriptions[cellIndex].parentIndex = matchIndex;
      cellDescriptions[cellIndex].indelNumber = j + 1;
      cellIndex++;
    }
  }

  cellsPerColumn = cellIndex;

  // The longest jump an indel row makes in the traceback (see TraceFrom)
  maxJump = 0;
  for (unsigned long long r = 0; r < cellsPerColumn; ++r) {
    cell d = cellDescriptions[r];
    if (d.type == CT_INSERTION)
      maxJump = std::max(maxJump, (long long)(d.order + d.indelNumber));
    else if (d.type == CT_DELETION)
      maxJump = std::max(maxJump, (long long)d.order);
  }

  // The row of each order's match cell
  matchRows = (int *)malloc(sizeof(int) * maxPeriod);
  matchRows[0] = 0;
  for (unsigned long long r = 1; r < cellsPerColumn; ++r) {
    if (cellDescriptions[r].type == CT_MATCH)
      matchRows[cellDescriptions[r].order] = (int)r;
  }

  // Steady-state bounds (see SteadyState)
  steady.minPreviousColumn = 0;
  steady.maxLookback = 0;
  steady.maxSequenceBack = 0;
  steady.byOrder.assign(maxPeriod > 0 ? maxPeriod : 1, OrderBounds{0, 0, 0});
  for (unsigned long long r = 0; r < cellsPerColumn; ++r) {
    cell d = cellDescriptions[r];
    long long o = d.order, k = d.indelNumber;
    long long minPrev = 0, lookback = 0, seqBack = 0;
    if (d.type == CT_MATCH) {
      minPrev = o - 1;
      lookback = o - 1;
      seqBack = o;
    } else if (d.type == CT_INSERTION) {
      minPrev = 2 * o + k + 1;
      lookback = o + k + 1;
      seqBack = 2 * o + k;
    } else if (d.type == CT_DELETION) {
      minPrev = 3 * o;
      lookback = o + 1;
      seqBack = 2 * o;
    }
    steady.minPreviousColumn = std::max(steady.minPreviousColumn, minPrev);
    steady.maxLookback = std::max(steady.maxLookback, lookback);
    steady.maxSequenceBack = std::max(steady.maxSequenceBack, seqBack);
    OrderBounds &b = steady.byOrder[d.order];
    b.minPreviousColumn = std::max(b.minPreviousColumn, minPrev);
    b.maxLookback = std::max(b.maxLookback, lookback);
    b.maxSequenceBack = std::max(b.maxSequenceBack, seqBack);
  }
  // Prefix maxima: entry o covers orders 1..o
  for (size_t o = 1; o < steady.byOrder.size(); ++o) {
    OrderBounds p = steady.byOrder[o - 1];
    OrderBounds &b = steady.byOrder[o];
    b.minPreviousColumn = std::max(b.minPreviousColumn, p.minPreviousColumn);
    b.maxLookback = std::max(b.maxLookback, p.maxLookback);
    b.maxSequenceBack = std::max(b.maxSequenceBack, p.maxSequenceBack);
  }

  // Allocate matrices
  historyStride = length + 1;
  fullColumns = (score_t *)calloc(2 * cellsPerColumn, sizeof(score_t));
  history =
      (score_t *)calloc((maxPeriod + 1) * historyStride, sizeof(score_t));
  tracebackMatrix = (int *)malloc(sizeof(int) * (maxPeriod + 1) * (length + 1));
  tracebackColumns = (int **)malloc(sizeof(int *) * (length + 1));
  if (fullColumns == NULL || history == NULL || tracebackMatrix == NULL ||
      tracebackColumns == NULL) {
    ThrowError("Error: out of memory for a matrix of %llu columns of periods "
               "up to %llu (see --matrix_buffer and --mem)",
               (unsigned long long)length, (unsigned long long)maxPeriod - 1);
  }

  // Assign columns of the traceback matrix
  for (unsigned long long i = 0; i <= length; ++i) {
    tracebackColumns[i] = &(tracebackMatrix[(i * (maxPeriod + 1))]);
  }

  previousScoreColumn = ScoreColumn(0);
  currentScoreColumn = ScoreColumn(1);

  currentTracebackColumn = tracebackColumns[1];

  for (int i = 0; i < maxPeriod + 1; ++i) {
    tracebackColumns[0][i] = 0;
  }

  traceback = (int *)malloc(sizeof(int) * (length + 2));

  for (int i = 0; i < length + 2; ++i) {
    traceback[i] = 0;
  }

  currentColumnIndex = 1;
  previousColumnIndex = 0;
}

UMatrix::UMatrix(int maximumPeriod, int maximumInsertions, int maximumDeletions,
                 int matrixLength) {
  maxPeriod = maximumPeriod;
  // A negative indel count builds no indel cells
  maxInsertions = maximumInsertions > 0 ? maximumInsertions : 0;
  maxDeletions = maximumDeletions > 0 ? maximumDeletions : 0;
  length = matrixLength;

  this->CreateMatrix();
}

UMatrix UMatrix::PathView(cell *descriptions, unsigned long long cells,
                          int *trace, const double *scores,
                          unsigned long long len) {
  UMatrix v;
  v.maxPeriod = 0;
  v.maxInsertions = 0;
  v.maxDeletions = 0;
  v.length = len;
  v.cellsPerColumn = cells;
  v.cellDescriptions = descriptions;
  v.traceback = trace;
  v.pathScores = scores;
  v.ownsMemory = false;
  v.currentColumnIndex = 0;
  v.previousColumnIndex = 0;
  return v;
}

// For views only (PathView returns one by value): a view owns nothing, so
// moving copies. An owning matrix is never moved.
UMatrix::UMatrix(UMatrix &&o) noexcept
    : maxPeriod(o.maxPeriod), maxInsertions(o.maxInsertions),
      maxDeletions(o.maxDeletions), length(o.length),
      cellsPerColumn(o.cellsPerColumn),
      currentColumnIndex(o.currentColumnIndex),
      previousColumnIndex(o.previousColumnIndex),
      cellDescriptions(o.cellDescriptions), traceback(o.traceback),
      pathScores(o.pathScores), ownsMemory(o.ownsMemory) {
  assert(!o.ownsMemory);
}

UMatrix::~UMatrix() {
  if (!ownsMemory)
    return;
  free(fullColumns);
  fullColumns = NULL;
  free(history);
  history = NULL;
  free(matchRows);
  matchRows = NULL;

  if (tracebackMatrix != NULL) {
    free(tracebackMatrix);
    tracebackMatrix = NULL;
  }

  if (tracebackColumns != NULL) {
    free(tracebackColumns);
    tracebackColumns = NULL;
  }

  if (traceback != NULL) {
    free(traceback);
    traceback = NULL;
  }

  currentScoreColumn = NULL;
  previousScoreColumn = NULL;
  currentTracebackColumn = NULL;

  if (cellDescriptions != NULL) {
    free(cellDescriptions);
    cellDescriptions = NULL;
  }
}

/*** STREAMING ***/

int UMatrix::BestRowAt(unsigned long long col) const {
  int row = 0;
  score_t best = HistoryAt(col, 0);
  for (unsigned long long o = 1; o < maxPeriod; ++o) {
    score_t v = HistoryAt(col, (int)o);
    if (v > best) {
      row = matchRows[o];
      best = v;
    }
  }
  return row;
}

void UMatrix::TraceFrom(unsigned long long col, int row,
                        unsigned long long stopCol, int *below,
                        unsigned long long *belowCol) {
  if (below != nullptr)
    *below = -1;
  if (belowCol != nullptr)
    *belowCol = stopCol - 1;
  // With belowCol an indel is followed to its end whatever stopCol is
  const bool finishIndel = belowCol != nullptr;
  long long x = (long long)col;
  const long long stop = (long long)stopCol;
  while (x >= stop) {
    cell desc = cellDescriptions[row];
    if (desc.type == CT_MATCH || desc.type == CT_BACKGROUND) {
      traceback[x] = row;
      row = tracebackColumns[x][desc.order];
      --x;
      if (x < stop && below != nullptr)
        *below = row;
      continue;
    }
    // An indel cell is reached charactersBack columns after the indel
    // starts (order + its number for an insertion, order for a deletion):
    // the columns in between are labelled with its parent's row.
    int charactersBack =
        desc.type == CT_INSERTION ? desc.order + desc.indelNumber : desc.order;
    for (int j = 0; j < charactersBack; ++j) {
      if (x < stop && !finishIndel)
        return;
      traceback[x] = desc.parentIndex;
      --x;
    }
    if (x < stop && !finishIndel)
      return;
    traceback[x] = row;
    row = desc.parentIndex;
    --x;
    if (x < stop && below != nullptr) {
      *below = row;
      if (belowCol != nullptr)
        *belowCol = (unsigned long long)x;
    }
  }
}

// Follows every path backwards at once. A path is in a background or match
// row at a column; its predecessor is the row tracebackColumns gives, one
// column back, or, when that is an indel row, the indel's parent match row
// 2 + charactersBack columns back (TraceFrom labels the columns in between).
// Paths that meet are merged. Paths still to come enter the computed columns
// at a background or match row of one of the last MaxTracebackJump() + 2
// columns, so every such row is seeded. When the paths at column x are few
// enough and none is pending further back (no indel jumps past x), every
// path goes through one of those cells of x. With midJump the cells pending
// further back (where the indels over x start) count as well: every path
// goes through one of those or one of x's.
unsigned long long UMatrix::Survivors(unsigned long long lastCol,
                                      unsigned long long minCol, size_t maxLive,
                                      std::vector<CellAt> &live, bool midJump) {
  live.clear();
  if (minCol < 1)
    minCol = 1;
  if (lastCol < minCol)
    return 0;
  const long long J = MaxTracebackJump();
  const unsigned long long ring = (unsigned long long)J + 3;
  const unsigned long long orders = maxPeriod;
  if (survivorRing.size() != ring)
    survivorRing.assign(ring, std::vector<int>());
  for (auto &v : survivorRing)
    v.clear();

  if (survivorStamp.size() != orders) {
    survivorStamp.assign(orders, 0);
    stamp = 0;
  }

  unsigned long long best = 0; // midJump: the cut found so far, cells in live
  long long total = 0;    // paths pending (a cell may hold several)
  size_t occupied = 0;    // columns with any pending (each a cell at least)
  bool escaped = false;
  const long long seedLo = (long long)lastCol - (J + 1);

  auto add = [&](long long x, int order) {
    if (x < (long long)minCol) {
      escaped = true;
      return;
    }
    // Paths that meet are merged when their column comes up.
    std::vector<int> &slot = survivorRing[(unsigned long long)x % ring];
    if (slot.empty())
      ++occupied;
    slot.push_back(order);
    ++total;
  };
  // The distinct orders of the paths pending at column y, at most cap of
  // them, into cells (each order once: a stamp per column)
  auto pendingCells = [&](long long y, size_t cap,
                          std::vector<CellAt> *cells) {
    size_t count = 0;
    ++stamp;
    for (int o : survivorRing[(unsigned long long)y % ring]) {
      if (survivorStamp[(size_t)o] == stamp)
        continue;
      survivorStamp[(size_t)o] = stamp;
      if (++count > cap)
        break;
      if (cells != nullptr)
        cells->push_back(CellAt{(unsigned long long)y, o});
    }
    return count;
  };

  std::vector<int> list;
  for (long long x = (long long)lastCol; x >= (long long)minCol; --x) {
    if (x >= seedLo) {
      for (unsigned long long o = 0; o < orders; ++o)
        add(x, (int)o);
    }
    unsigned long long slot = (unsigned long long)x % ring;
    list.swap(survivorRing[slot]);
    survivorRing[slot].clear();
    total -= (long long)list.size();
    if (!list.empty())
      --occupied;
    // Each order once (a stamp per visit, rather than sorting every column)
    ++stamp;
    size_t kept = 0;
    for (int o : list) {
      if (survivorStamp[(size_t)o] == stamp)
        continue;
      survivorStamp[(size_t)o] = stamp;
      list[kept++] = o;
    }
    list.resize(kept);

    if (escaped)
      break; // a path left minCol: no earlier column can be a cut
    // Every path still to come is at a row of column x, and none jumps
    // past it.
    if (x < seedLo && total == 0 && list.size() <= maxLive) {
      live.clear();
      for (int o : list)
        live.push_back(CellAt{(unsigned long long)x, o});
      std::sort(live.begin(), live.end(),
                [](const CellAt &a, const CellAt &b) { return a.order < b.order; });
      return (unsigned long long)x;
    }
    // Or at a row of x or at a cell pending before it, which are columns
    // x - 1 .. x - J - 2 (an indel jumps at most J + 2 back). Each pending
    // column holds a cell at least and each path at most one, so the cells
    // are only counted when that leaves it possible.
    // The paths are kept for each cell, so of those columns the one with
    // the fewest cells is taken (the latest of them): right after the
    // seeds the paths have not met yet.
    const size_t most = best == 0 ? maxLive : live.size() - 1;
    if (midJump && x < seedLo && list.size() + occupied <= most) {
      const long long low = std::max(x - (J + 2), (long long)minCol);
      size_t cells = list.size();
      if (cells + (size_t)total > most)
        for (long long y = x - 1; y >= low && cells <= most; --y)
          cells += pendingCells(y, most, nullptr);
      if (cells <= most) {
        best = (unsigned long long)x;
        live.clear();
        for (long long y = low; y < x; ++y)
          pendingCells(y, most, &live);
        for (int o : list)
          live.push_back(CellAt{best, o});
        if (live.size() == 1)
          break; // one cell: no column can have fewer
      }
    }

    for (int o : list) {
      int q = tracebackColumns[x][o];
      cell d = cellDescriptions[q];
      if (d.type == CT_MATCH || d.type == CT_BACKGROUND) {
        add(x - 1, d.order);
      } else {
        long long cb =
            d.type == CT_INSERTION ? d.order + d.indelNumber : d.order;
        add(x - 2 - cb, d.order);
      }
    }
    list.clear();
  }
  std::sort(live.begin(), live.end(), [](const CellAt &a, const CellAt &b) {
    return a.col != b.col ? a.col < b.col : a.order < b.order;
  });
  return best;
}

// Follows, backwards from the last columns, every cell the paths of the
// traceback and their scores depend on, one column at a time, each order's
// pending cells as a few runs of columns. From a match cell of order o
// whose pointer is
// - its own row: the cell one column back;
// - the background row: that row o - 1 columns back (where the score comes
//   from; order 1 reads it in its own column) and one column back (where
//   TraceFrom goes on);
// - an indel row (charactersBack cb): the cells of order o 2 + cb columns
//   back (where TraceFrom goes on) and 1 + cb back (the match cell the
//   indel's score is a window sum from, see UModel::FirstInsertionScore,
//   FirstDeletionScore); with labelScores also those up to one column
//   back, which TraceFrom labels with order o (so that their scores are
//   the path's).
// From a background cell: the cell its pointer gives, one column back.
// With a seed, only the cell of that order in column lastCol is followed.
void UMatrix::Settled(unsigned long long lastCol, unsigned long long minCol,
                      bool labelScores, std::vector<int> &all, int seed) {
  if (minCol < 1)
    minCol = 1;
  all.assign(lastCol >= minCol ? (size_t)(lastCol - minCol + 1) : 0, -1);
  if (lastCol < minCol)
    return;
  const int orders = (int)maxPeriod;
  // A later column reaches back at most this many columns (an indel jump,
  // or an entry from the background row)
  const long long K = std::max<long long>(maxJump + 2, (long long)orders);
  const long long last = (long long)lastCol, low = (long long)minCol;
  // A seed cell is itself one (nothing after it is followed)
  const long long seedLo = seed >= 0 ? last + 1 : last - K + 1;
  if (seed < 0 && seedLo <= low)
    return;
  // settleRuns[o]: the pending columns of order o, as runs sorted from the
  // latest down; settleList: the orders with any
  if (settleRuns.size() != (size_t)orders)
    settleRuns.assign((size_t)orders, std::vector<Run>());
  settleList.clear();
  for (int o = 0; o < orders; ++o) {
    settleRuns[o].clear();
    if (seed >= 0 && o != seed)
      continue;
    settleRuns[o].assign(1, Run{seed >= 0 ? last : seedLo, last});
    settleList.push_back(o);
  }
  bool escaped = false;
  // Columns a..b of order o are pending (b at most the current column)
  auto add = [&](int o, long long a, long long b) {
    if (a < low) {
      escaped = true;
      return;
    }
    std::vector<Run> &r = settleRuns[o];
    if (r.empty())
      settleList.push_back(o);
    // Merge with the runs it overlaps or touches
    size_t k = 0;
    while (k < r.size() && r[k].lo > b + 1)
      ++k;
    size_t e = k;
    while (e < r.size() && r[e].hi + 1 >= a) {
      a = std::min(a, r[e].lo);
      b = std::max(b, r[e].hi);
      ++e;
    }
    if (e > k) {
      r[k] = Run{a, b};
      r.erase(r.begin() + (std::ptrdiff_t)k + 1, r.begin() + (std::ptrdiff_t)e);
    } else {
      r.insert(r.begin() + (std::ptrdiff_t)k, Run{a, b});
    }
  };
  std::vector<int> here;
  for (long long x = last; x >= low; --x) {
    const int *tb = tracebackColumns[x];
    // The runs of every pending order end at x or before
    auto atX = [&](int o) {
      const std::vector<Run> &r = settleRuns[o];
      return !r.empty() && r[0].hi == x;
    };
    if (orders > 1 && atX(1) && cellDescriptions[tb[1]].type == CT_BACKGROUND)
      add(0, x, x);
    here.clear();
    bool below = false; // a cell pending before x
    for (int o : settleList) {
      const std::vector<Run> &r = settleRuns[o];
      if (r[0].hi == x) {
        here.push_back(o);
        below |= r[0].lo < x || r.size() > 1;
      } else {
        below = true;
      }
    }
    if (escaped)
      break; // pending before minCol: no column from here on is one
    if (x < seedLo && here.size() == 1 && !below)
      all[(size_t)(x - low)] = here[0];
    for (int o : here) {
      cell d = cellDescriptions[tb[o]];
      if (o == 0 || d.type == CT_MATCH) {
        add(d.order, x - 1, x - 1);
      } else if (d.type == CT_BACKGROUND) {
        add(0, x - 1, x - 1);
        if (o > 1)
          add(0, x - o + 1, x - o + 1);
      } else {
        long long cb =
            d.type == CT_INSERTION ? d.order + d.indelNumber : d.order;
        add(o, x - 2 - cb, labelScores ? x - 1 : x - 1 - cb);
      }
    }
    // Column x is done
    size_t kept = 0;
    for (int o : settleList) {
      std::vector<Run> &r = settleRuns[o];
      if (!r.empty() && r[0].hi >= x) {
        if (r[0].lo >= x)
          r.erase(r.begin());
        else
          r[0].hi = x - 1;
      }
      if (!r.empty())
        settleList[kept++] = o;
    }
    settleList.resize(kept);
  }
}

void UMatrix::ShiftColumns(unsigned long long shift, score_t adjustment) {
  if (shift == 0)
    return;
  if ((shift & 1) != 0 || shift > previousColumnIndex) {
    fprintf(stderr, "UMatrix::ShiftColumns: bad shift %llu\n", shift);
    abort();
  }
  const unsigned long long keep = previousColumnIndex - shift + 1;

  // A cell no path reaches yet stays NEG_INF.
  auto adjust = [adjustment](score_t v) {
    return v == NEG_INF ? v : (score_t)(v + adjustment);
  };
  for (unsigned long long o = 0; o < maxPeriod + 1; ++o) {
    score_t *h = history + o * historyStride;
    for (unsigned long long k = 0; k < keep; ++k)
      h[k] = adjust(h[k + shift]);
  }
  for (unsigned long long r = 0; r < 2 * cellsPerColumn; ++r)
    fullColumns[r] = adjust(fullColumns[r]);

  const unsigned long long rowsPer = maxPeriod + 1;
  std::copy(tracebackMatrix + shift * rowsPer,
            tracebackMatrix + (shift + keep) * rowsPer, tracebackMatrix);
  // The path is kept up to and including the current column
  std::copy(traceback + shift, traceback + shift + keep + 1, traceback);

  previousColumnIndex -= shift;
  currentColumnIndex -= shift;
  currentScoreColumn = ScoreColumn(currentColumnIndex);
  previousScoreColumn = ScoreColumn(previousColumnIndex);
  currentTracebackColumn = tracebackColumns[currentColumnIndex];
}
