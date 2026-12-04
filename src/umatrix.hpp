/*
 umatrix.hpp

 Contains definitions for cell information and the general matrix used by ULTRA

 UMatrix contains two separate matrix spaces:
    a score matrix (score_t, see below)
    an int based transition matrix used to store transitions
        To save memory, the transition matrix only describes transitions
        from CT_BACKGROUND and CT_MATCH cells.

 The matrix holds <length> columns, not the whole sequence: a
 SequenceStream drops the columns it no longer needs (ShiftColumns).

 */

#ifndef umatrix_hpp
#define umatrix_hpp

#include "Symbol.hpp"
#include <stdint.h>
#include <stdlib.h>
#include <vector>

/*** SCORES ***/

// Scores are integers: log2 odds in units of 1 / SCORE_SCALE. The model's
// scores are rounded to these units (UModel::CalculateScores), so every sum
// is exact, and the result does not depend on where the scores were last
// shifted (SequenceStream::Shift), on the matrix buffer or on the threads.
typedef int32_t score_t;
const double SCORE_SCALE = 1024.0;
// A cell no path reaches yet (before its first column): below every score a
// path can have, with room to add a few transitions without overflowing.
const score_t NEG_INF = -(score_t)(3 << 29); // -1.6e9
// The score of a probability of 0 (such as --ii 0 or -m 1), in bits: finite,
// so that sums of scores stay exact and in range, and low enough that a path
// almost never takes it.
const double ZERO_PROBABILITY_BITS = -64.0;
// Every score the matrix holds lies between -MAX_SCORE_BELOW and
// MAX_SCORE_ABOVE: above NEG_INF, and clear of overflow when a few
// transitions and emissions are added (checked for the model and buffer by
// UModel::CheckScoreRange).
const double MAX_SCORE_BELOW = 1.4e9;
const double MAX_SCORE_ABOVE = 1.9e9;

// Score units to log2 odds, exactly (as a double)
inline double ScoreBits(long long units) { return (double)units / SCORE_SCALE; }

/*** CELL AND CELL_TYPE ***/

typedef unsigned char cell_type;

#define CT_BACKGROUND 0
#define CT_MATCH 1
#define CT_INSERTION 2
#define CT_DELETION 3

typedef struct {
  cell_type type;
  int parentIndex; // Points to parent row
  int order;       // Period (or parent period in case of indels)
  int indelNumber; // Which indel does this state represent
} cell;

/*** STEADY-STATE BOUNDS ***/

// The bounds of SteadyState for the cells of a prefix of orders.
typedef struct {
  long long minPreviousColumn;
  long long maxLookback;
  long long maxSequenceBack;
} OrderBounds;

// Bounds past which no cell of a column takes a warm-up branch, every
// look-back column lies at or before the current one without wrapping, and
// every sequence index is in range. Derived from the cell layout. A match
// cell of order o needs previousColumnIndex >= o, looks back o - 1 columns
// and reads o symbols back. An insertion (o, k) needs previousColumnIndex >
// 2o + k + 1, looks back o + k + 1 and reads 2o + k back. A deletion (o, k)
// needs previousColumnIndex > 3o, looks back o + 1 and reads 2o back.
typedef struct {
  // The previous column index must be greater than this.
  long long minPreviousColumn;
  // The largest d any cell passes to PreviousScore.
  long long maxLookback;
  // The largest distance any cell reads back from the current symbol.
  long long maxSequenceBack;
  // The same bounds for the cells of orders 1..o only, entry o (entry 0 is
  // all zeros). Each is non-decreasing in o, so in a column that is not yet
  // steady the orders that are form a prefix.
  std::vector<OrderBounds> byOrder;
} SteadyState;

/*** UMATRIX CLASS ***/

// Scores are kept in two parts:
// - every row of the previous and the current column (fullColumns: column c
//   is slot c % 2), which is all the next column reads besides
// - the background and match rows of every column (history), stored by
//   order: order o (0 is the background row) of column c is at
//   history[o * historyStride + c], so that the look-backs of one order's
//   indel cells are contiguous.
// Nothing reads the insertion and deletion rows of older columns. This is
// 10 to 25 times less memory than keeping every row.
class UMatrix {
  friend struct SparseWalk;

public:
  unsigned long long maxPeriod;     // Orders, with the background: -p + 1
  unsigned long long maxInsertions; // Max insertion is included
  unsigned long long maxDeletions;  // Max deletion is included

  unsigned long long length;         // Number of columns in matrix
  unsigned long long cellsPerColumn; // Number of rows in matrix

  score_t *fullColumns = NULL;   // 2 * cellsPerColumn
  score_t *history = NULL;       // (maxPeriod + 1) * historyStride
  unsigned long long historyStride = 0; // length + 1
  int *matchRows = NULL;         // The row of each order's match cell
                                 // (maxPeriod entries; entry 0 is row 0)

  SteadyState steady;

  int *tracebackMatrix = NULL;
  int **tracebackColumns = NULL;

  unsigned long long currentColumnIndex;
  unsigned long long previousColumnIndex;

  score_t *currentScoreColumn = NULL;
  score_t *previousScoreColumn = NULL;

  int *currentTracebackColumn = NULL;

  cell *cellDescriptions = NULL; // Array of size <cellsPerColumn>

  int *traceback = NULL;

  // Whether every row of column col is kept: the previous or the current
  // column.
  bool IsFullColumn(unsigned long long col) const {
    return col == currentColumnIndex || col == previousColumnIndex;
  }
  // Every row of the previous or the current column.
  score_t *ScoreColumn(unsigned long long col) const {
    return fullColumns + (col & 1) * cellsPerColumn;
  }
  // The background (order 0) or order-order match score of column col.
  score_t HistoryAt(unsigned long long col, int order) const {
    return history[(unsigned long long)order * historyStride + col];
  }
  // Copies the background and match rows of column col, which must be
  // complete and full, into history.
  void RecordHistory(unsigned long long col);
  // The score of row in column col. Background and match rows are kept for
  // every column; insertion and deletion rows only for the previous and the
  // current column. Not for a PathView (see PathScoreAt).
  score_t ScoreAt(unsigned long long col, int row) const;
  // The score of row in column col in bits: ScoreAt, or for a PathView the
  // path's score at col (exact either way).
  double BitsAt(unsigned long long col, int row) const;

  void MoveMatrixForward();
  // Makes col the current column, after columns up to col - 1 were filled
  // in place, as MoveMatrixForward after each would.
  void MoveTo(unsigned long long col);

  // The score of row in the column d before the current one.
  score_t PreviousScore(int row, int d);

  void RestartMatrix();

  /*** STREAMING (see SequenceStream) ***/

  // The background or match row with the best score in column col.
  int BestRowAt(unsigned long long col) const;

  // Writes the path that ends in row of column col into traceback, from col
  // down to stopCol (inclusive). row must be a background or match row.
  // Columns below stopCol are left as they are.
  // When below is given and the path goes on below stopCol from a background
  // or match row, *below is the row it goes on in at column stopCol - 1
  // (-1 otherwise). With belowCol, an indel the path is inside of at
  // stopCol is followed down to the match cell it starts from (its columns
  // below stopCol are written too): *below is that cell's row and *belowCol
  // its column (stopCol - 1 when the path is not inside an indel there).
  void TraceFrom(unsigned long long col, int row, unsigned long long stopCol,
                 int *below = nullptr, unsigned long long *belowCol = nullptr);

  // The largest number of columns one indel cell spans in the traceback.
  long long MaxTracebackJump() const { return maxJump; }

  // A background or match cell
  struct CellAt {
    unsigned long long col;
    int order;
  };
  // The largest column x >= minCol at which every path that can end at or
  // after lastCol is at one of at most maxLive background or match rows of
  // column x itself (none jumps past it), with those cells in live (by
  // order); 0 if there is none. With midJump, a path may also be inside an
  // indel at x (an indel row's pointer jumps over it): its cell in live is
  // then the match cell, before x and at or after minCol, that the indel
  // starts from. Every path still goes through a cell of live: the first it
  // reaches going back identifies it. Of such columns the one with the
  // fewest cells is taken, the latest of those (live by column, then order).
  unsigned long long Survivors(unsigned long long lastCol,
                               unsigned long long minCol, size_t maxLive,
                               std::vector<CellAt> &live,
                               bool midJump = false);
  // The background or match cells (x, all[x - minCol]) of columns x >=
  // minCol (-1 for other columns) that, from the last columns, every path of
  // the traceback goes through, and so does every cell the scores and
  // pointers of such a path come from: the cell an indel's score is a window
  // sum from (o + k columns back, one column after the column TraceFrom goes
  // on from), the background column a match cell enters from (o - 1 back)
  // and, with labelScores, the columns TraceFrom labels inside an indel
  // (their scores are the path's, which only --show_delta writes). Two
  // streams whose cells after such a cell differ only in where they started
  // agree on everything after it (see SequenceStream::SettledCell);
  // Survivors follows only the traceback. With seed >= 0, the paths followed
  // are only the one out of the cell of that order in column lastCol (which
  // is then one itself).
  void Settled(unsigned long long lastCol, unsigned long long minCol,
               bool labelScores, std::vector<int> &all, int seed = -1);

  // Drops the first shift columns: column shift + k becomes column k, for the
  // scores, history, tracebacks and the traceback path. adjustment is added to
  // every kept score. shift must be even (full columns are kept by parity)
  // and leave the steady-state bounds satisfied.
  void ShiftColumns(unsigned long long shift, score_t adjustment);

  // A view onto a stored path, for GetNextRepeat and RepeatRegion: only
  // cellDescriptions, cellsPerColumn, traceback (trace) and BitsAt, which
  // returns pathScores[col] (in bits), are valid. Allocates and frees nothing; used by
  // SequenceStream to build repeats from the paths it keeps.
  static UMatrix PathView(cell *descriptions, unsigned long long cells,
                          int *trace, const double *pathScores,
                          unsigned long long length);
  UMatrix(UMatrix &&other) noexcept; // views only
  UMatrix(const UMatrix &) = delete;
  UMatrix &operator=(const UMatrix &) = delete;

  // Class management
  void CreateMatrix();

  UMatrix(int maximumPeriod, int maximumInsertions, int maximumDeletions,
          int matrixLength);
  ~UMatrix();

private:
  UMatrix() = default;
  const double *pathScores = NULL; // set for a PathView
  bool ownsMemory = true;
  long long maxJump = 0; // MaxTracebackJump
  // Survivors work space: the paths pending at each column, by column
  // modulo its size
  std::vector<std::vector<int>> survivorRing;
  std::vector<unsigned long long> survivorStamp; // Survivors: last visit
  unsigned long long stamp = 0;                  // of each order
  // Settled work space: the runs of columns pending in each order
  struct Run {
    long long lo, hi;
  };
  std::vector<std::vector<Run>> settleRuns;
  std::vector<int> settleList;
};

#endif /* umatrix_hpp */
