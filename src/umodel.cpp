/*
 umodel.cpp

 */

#include "UltraError.hpp"
#include "umodel.hpp"
#include <algorithm>
#include <cstring>
#include <cmath>
#include <cstdio>
#include <cstdlib>

/*** UMODEL SCORE ADJUSTMENT METHODS ***/

void UModel::SetMatchProbabilities(float p) {
  float ip = 1.0 - p;
  ip = ip / 3.0;

  for (int i = 1; i < 5; ++i) {
    for (int j = 1; j < 5; ++j) {
      if (i == j)
        matchProbabilities[i][j] = p;

      else
        matchProbabilities[i][j] = ip;
    }
  }
}

void UModel::SetATCGProbabilities(float A, float T, float C, float G) {

  backgroundProbabilties[N_A] = A;
  backgroundProbabilties[N_T] = T;
  backgroundProbabilties[N_C] = C;
  backgroundProbabilties[N_G] = G;
}

namespace {

// log2 of a probability (or ratio of probabilities) in score units: rounded
// to the nearest unit, and a probability of 0 at ZERO_PROBABILITY_BITS.
score_t Quantise(double bits) {
  if (!(bits > ZERO_PROBABILITY_BITS)) // also -inf and NaN (0 / 0)
    bits = ZERO_PROBABILITY_BITS;
  return (score_t)std::llround(bits * SCORE_SCALE);
}

} // namespace

void UModel::CalculateScores() {
  // In double, then rounded to score units: the scores are exact from here
  // on (see score_t).
  double t[4][4];

  // t[CT_BACKGROUND][*]
  t[CT_BACKGROUND][CT_BACKGROUND] = log2(1.0 - (double)tp_zeroToMatch);

  double sum = 0.0;
  for (unsigned long long i = 0; i < periods; ++i) {
    sum += pow((double)periodDecay, (double)i);
  }

  sum = 1.0 / sum;
  periodDecayOffset = (float)log2(sum);
  decayOffsetScore = Quantise(log2(sum));
  decayScore = Quantise(log2((double)periodDecay));
  periodDecay = (float)log2((double)periodDecay);

  if (adjustForMaximumPeriod) {
    t[CT_BACKGROUND][CT_MATCH] =
        log2((double)tp_zeroToMatch / (double)periods);
  }

  else {
    t[CT_BACKGROUND][CT_MATCH] = log2((double)tp_zeroToMatch);
  }

  // t[CT_MATCH][*]
  t[CT_MATCH][CT_BACKGROUND] = log2((double)tp_matchToZero);

  t[CT_MATCH][CT_MATCH] =
      log2(1.0 - ((double)tp_matchToZero + (double)tp_matchToInsertion +
                  (double)tp_matchToDeletion));
  t[CT_MATCH][CT_INSERTION] = log2((double)tp_matchToInsertion);
  t[CT_MATCH][CT_DELETION] = log2((double)tp_matchToDeletion);

  // t[CT_INSERTION][*]
  t[CT_INSERTION][CT_MATCH] = 0;
  t[CT_INSERTION][CT_INSERTION] = log2((double)tp_consecutiveInsertion);

  // t[CT_DELETION][*]
  t[CT_DELETION][CT_MATCH] = 0;
  t[CT_DELETION][CT_DELETION] = log2((double)tp_consecutiveDeletion);

  for (int a = 0; a < 4; ++a)
    for (int b = 0; b < 4; ++b)
      tscore[a][b] = NEG_INF; // transitions the model does not have
  const int defined[][2] = {
      {CT_BACKGROUND, CT_BACKGROUND}, {CT_BACKGROUND, CT_MATCH},
      {CT_MATCH, CT_BACKGROUND},      {CT_MATCH, CT_MATCH},
      {CT_MATCH, CT_INSERTION},       {CT_MATCH, CT_DELETION},
      {CT_INSERTION, CT_MATCH},       {CT_INSERTION, CT_INSERTION},
      {CT_DELETION, CT_MATCH},        {CT_DELETION, CT_DELETION}};
  for (const auto &d : defined)
    tscore[d[0]][d[1]] = Quantise(t[d[0]][d[1]]);

  for (int i = 1; i < 5; ++i) {
    matchProbabilities[0][i] = backgroundProbabilties[i];
  }

  for (int i = 0; i < 5; ++i) {
    for (int j = 0; j < 5; ++j)
      mscore[i][j] = Quantise(log2((double)matchProbabilities[i][j]));

    bscore[i] = Quantise(log2((double)backgroundProbabilties[i]));
  }
}

unsigned long long UModel::MaxExactColumns() const {
  // The matrix's scores are relative to its first column's background score
  // (SequenceStream::Shift), so they lie within what paths over its columns
  // (and the look-backs before them) can gain or lose. A column's best score
  // rises by at most the largest emission per column (transitions only
  // lower it), and falls by at most the background's own transition, which
  // is always open. Every cell of a column is above the background row by
  // at most a match's exit cost (its transition, the period decay) and an
  // emission, and below the best by at most its transitions (up to the K
  // extensions of an indel and P matches after it), period decay and
  // windows of up to 2P emissions, counted twice for an indel cell's parent
  // match cell.
  const double P = (double)periods;
  long long minDiff = 0, maxDiff = 0, minT = 0;
  for (int a = 0; a < 5; ++a)
    for (int b = 0; b < 5; ++b) {
      long long d = (long long)mscore[a][b] - bscore[b];
      minDiff = std::min(minDiff, d);
      maxDiff = std::max(maxDiff, d);
    }
  for (int a = 0; a < 4; ++a)
    for (int b = 0; b < 4; ++b)
      if (tscore[a][b] != NEG_INF)
        minT = std::min(minT, (long long)tscore[a][b]);
  const double K =
      (double)std::max(insertions, deletions);
  const double decay = (double)std::llabs((long long)decayScore) * P +
                       (double)std::llabs((long long)decayOffsetScore);
  // Per column (rise, fall) and independent of the columns (aboveFixed,
  // belowFixed)
  const double rise = (double)maxDiff;
  const double fall = (double)(-(long long)tscore[CT_BACKGROUND][CT_BACKGROUND]);
  const double aboveFixed = (double)(-minT) + decay + (double)(-minDiff);
  const double belowFixed = 2 * ((double)(-minT) * (K + P + 4) + decay +
                                 (double)(maxDiff - minDiff) * 2 * P);
  double most = 1e18;
  if (rise > 0)
    most = std::min(most, (MAX_SCORE_ABOVE - aboveFixed) / rise);
  else if (aboveFixed > MAX_SCORE_ABOVE)
    most = 0;
  if (fall > 0)
    most = std::min(most, (MAX_SCORE_BELOW - belowFixed) / fall);
  else if (belowFixed > MAX_SCORE_BELOW)
    most = 0;
  most -= 3 * P; // the look-backs before the first column
  return most > 0 ? (unsigned long long)most : 0;
}

void UModel::CheckScoreRange(unsigned long long matrixLength) const {
  if (matrixLength > MaxExactColumns()) {
    ThrowError("Error: a matrix of %llu columns is more than these settings "
               "allow (%llu; see --matrix_buffer)",
               matrixLength, MaxExactColumns());
  }
}

// This does not check if index - d > 0
score_t UModel::PreviousEmissionScore(SequenceWindow *seq, int index, int order,
                                    int d) {

  int p = index - d;
  score_t b = bscore[seq->seq[p]];

  score_t v = mscore[seq->seq[p - order]][seq->seq[p]];

  return v - b;
}

score_t UModel::EmissionScore(SequenceWindow *seq, int index, int order) {

  symbol s1 = seq->seq[index];
  symbol s2 = seq->seq[index - order];

  return mscore[s2][s1] - bscore[s1];
}

void PositionEmissions::Fill(const symbol *seq, size_t seqLen, size_t upto,
                             size_t back, const score_t mscore[5][5],
                             const score_t bscore[5]) {
  // mscore or bscore changed (this runs for every column)
  bool changed = false;
  for (int x = 0; x < 5; ++x) {
    for (int y = 0; y < 5; ++y)
      changed |= mscore[x][y] != mscoreSeen[x][y];
    changed |= bscore[x] != bscoreSeen[x];
  }
  if (changed || values.empty()) {
    for (int x = 0; x < 5; ++x) {
      for (int y = 0; y < 5; ++y) {
        mscoreSeen[x][y] = mscore[x][y];
        // diff[x][y] = mscore[x][y] - bscore[y]: the emission score of
        // symbol y against x, as the general path computes it
        diff[x][y] = mscore[x][y] - bscore[y];
      }
      bscoreSeen[x] = bscore[x];
    }
    filled = 0;
  }
  if (seqLen > stride) {
    stride = seqLen;
    values.assign(10 * stride, 0);
    symbols.assign(stride, 0);
    filled = 0;
  }
  // Positions the column reads that are already filled: keep those up to the
  // first whose symbol has changed
  size_t lo = upto >= back ? upto - back : 0;
  size_t checkedTo = std::min(filled, upto + 1);
  for (size_t a = lo; a < checkedTo; ++a) {
    if (symbols[a] != seq[a]) {
      filled = a;
      break;
    }
  }
  if (filled > upto)
    return;
  size_t from = filled;
  size_t to = upto + 1;
  for (size_t a = from; a < to; ++a)
    symbols[a] = seq[a];
  for (int y = 0; y < 5; ++y) {
    score_t *against = &values[(size_t)y * stride];
    for (size_t a = from; a < to; ++a)
      against[a] = diff[seq[a]][y];
  }
  for (int x = 0; x < 5; ++x) {
    score_t *by = &values[(size_t)(5 + x) * stride];
    for (size_t a = from; a < to; ++a)
      by[a] = diff[x][seq[a]];
  }
  filled = to;
}

namespace {

#if defined(__GNUC__)
#define ULTRA_UNLIKELY(x) __builtin_expect(!!(x), 0)
#else
#define ULTRA_UNLIKELY(x) (x)
#endif

// Updates best / bestFrom with the exits of consecutive rows firstRow.. as the
// general path does, one at a time, keeping the first strictly greater. The
// block's maximum only decides whether any exit needs that check, so the
// result is the same.
inline void TakeExits(const score_t *exit, int n, score_t &best, int &bestFrom,
                      size_t firstRow) {
  score_t m = exit[0];
  for (int l = 1; l < n; ++l)
    m = std::max(m, exit[l]);
  // Rarely taken: an indel's exit seldom beats the match cell. Said so that
  // the compiler keeps the branch rather than doing the update every time.
  if (ULTRA_UNLIKELY(m > best)) {
    for (int l = 0; l < n; ++l) {
      if (exit[l] > best) {
        best = exit[l];
        bestFrom = (int)(firstRow + l);
      }
    }
  }
}

// One order's insertion and deletion cells of a steady column. Every emission
// of these cells is a contiguous run of one of the position arrays, and every
// look-back a contiguous run of the order's history, so the indel loops run on
// blocks of STEADY_LANES cells, which the compiler turns into vector code.
// Within a cell the operations and their order are those of the general path.
struct SteadyOrder {
  const symbol *seq;
  size_t i;
  size_t o;
  size_t r; // The order's match row
  size_t cur;
  size_t nIns;
  size_t nDel;
  score_t es; // The order's match emission, EmissionScore(i, o)
  score_t tInMa;
  score_t tDeMa;
  const score_t *hO; // This order's history row
  const PositionEmissions *pe;

  // Writes the indel rows of the current column c from the previous column
  // p, and takes their exits into bestIn / bestFromIn. Kept out of line so
  // that the loop over orders, which most orders pass through with few or no
  // indel cells, stays small.
#if defined(__GNUC__)
  __attribute__((noinline))
#endif
  void
  Fill(const score_t *p, score_t *c, score_t &bestIn, int &bestFromIn) const {
    const int L = STEADY_LANES;
    const score_t *emitI = pe->Against(seq[i]);
    score_t best = bestIn;
    int bestFrom = bestFromIn;
    // PreviousEmissionScore(i, q, d) = diff[seq[i - d - q]][seq[i - d]]
    const score_t *atO = pe->Against(seq[i - o]);
    score_t parentO = hO[cur - o];
    score_t parentO1 = hO[cur - o - 1];

    // Fewer cells than a block, and the cells after the last block, are
    // filled one at a time straight from the arrays.
    if (nIns < (size_t)L) {
      for (size_t k = 1; k <= nIns; ++k) {
        size_t row = r + k;
        score_t pr = p[row];
        score_t exit = pr + tInMa + es;
        if (exit > best) {
          best = exit;
          bestFrom = (int)row;
        }
        score_t v = pr;
        v -= hO[cur - o - k - 1];
        v += hO[cur - o - k];
        v -= atO[i - 2 * o - k];
        v += emitI[i - o - k];
        c[row] = v;
      }
    } else {
      size_t n = nIns;
      // Index n - k (k = 1..n) of each array: insertion k's match score
      // o + k + 1 and o + k columns back, and its emissions, i - 2o - k
      // against i - o and i - o - k against i.
      const score_t *further = &hO[cur - o - 1 - n];
      const score_t *nearer = &hO[cur - o - n];
      const score_t *eBack = &atO[i - 2 * o - n];
      const score_t *eHere = &emitI[i - o - n];
      const score_t *pin = &p[r + 1];
      score_t *cin = &c[r + 1];
      size_t j = 0;
      while (j + L <= n) {
        // Cells j..j + L; the arrays hold them at n - L - j.. in reverse.
        size_t q = n - L - j;
        score_t v[STEADY_LANES], exit[STEADY_LANES];
        for (int l = 0; l < L; ++l) {
          int x = L - 1 - l;
          score_t t = pin[j + l];
          t -= further[q + x];
          t += nearer[q + x];
          t -= eBack[q + x];
          t += eHere[q + x];
          v[l] = t;
          exit[l] = pin[j + l] + tInMa + es;
        }
        for (int l = 0; l < L; ++l)
          cin[j + l] = v[l];
        TakeExits(exit, L, best, bestFrom, r + 1 + j);
        j += L;
      }
      for (; j < n; ++j) {
        size_t k = j + 1;
        score_t pr = pin[j];
        score_t v = pr;
        v -= hO[cur - o - k - 1];
        v += hO[cur - o - k];
        v -= atO[i - 2 * o - k];
        v += emitI[i - o - k];
        cin[j] = v;
        score_t exit = pr + tInMa + es;
        TakeExits(&exit, 1, best, bestFrom, r + 1 + j);
      }
    }

    if (nDel > 0 && nDel < (size_t)L) {
      const score_t *fromO = pe->From(seq[i - o]);
      const score_t *from2O = pe->From(seq[i - 2 * o]);
      for (size_t k = 1; k <= nDel; ++k) {
        size_t row = r + nIns + k;
        score_t pr = p[row];
        score_t exit = pr + tDeMa + es;
        if (exit > best) {
          best = exit;
          bestFrom = (int)row;
        }
        score_t v = pr;
        v -= parentO1;
        v += parentO;
        v -= atO[i - 2 * o + k];
        v += fromO[i - k];
        v -= from2O[i - k];
        v += emitI[i - 2 * o + k];
        c[row] = v;
      }
    } else if (nDel > 0) {
      size_t n = nDel;
      // Deletion k's emissions: i - 2o + k against i - o and i (index
      // k - 1), and i - k against i - o and i - 2o (index n - k).
      const score_t *eAt = &atO[i - 2 * o + 1];
      const score_t *eUp = &emitI[i - 2 * o + 1];
      const score_t *eByO = &pe->From(seq[i - o])[i - n];
      const score_t *eBy2O = &pe->From(seq[i - 2 * o])[i - n];
      size_t first = r + nIns + 1;
      const score_t *pdel = &p[first];
      score_t *cdel = &c[first];
      size_t j = 0;
      while (j + L <= n) {
        size_t q = n - L - j;
        score_t v[STEADY_LANES], exit[STEADY_LANES];
        for (int l = 0; l < L; ++l) {
          int x = L - 1 - l;
          score_t t = pdel[j + l];
          t -= parentO1;
          t += parentO;
          t -= eAt[j + l];
          t += eByO[q + x];
          t -= eBy2O[q + x];
          t += eUp[j + l];
          v[l] = t;
          exit[l] = pdel[j + l] + tDeMa + es;
        }
        for (int l = 0; l < L; ++l)
          cdel[j + l] = v[l];
        TakeExits(exit, L, best, bestFrom, first + j);
        j += L;
      }
      for (; j < n; ++j) {
        size_t q = n - 1 - j;
        score_t pr = pdel[j];
        score_t t = pr;
        t -= parentO1;
        t += parentO;
        t -= eAt[j];
        t += eByO[q];
        t -= eBy2O[q];
        t += eUp[j];
        cdel[j] = t;
        score_t exit = pr + tDeMa + es;
        TakeExits(&exit, 1, best, bestFrom, first + j);
      }
    }

    bestIn = best;
    bestFromIn = bestFrom;
  }
};

} // namespace

// Fills the current column for symbol nucIndex of sequence from the previous
// column, then moves the matrix forward one column. Columns past their
// warm-up (see SteadyState) are filled by the steady-state kernels, which
// compute the same sums as the general path, so the result is identical.
void UModel::CalculateCurrentColumn(SequenceWindow *sequence, int nucIndex,
                                    bool *canBeRepetitive) {
  const symbol *seq = sequence->seq;
  size_t seqLen = sequence->maxLength + 1;
  size_t maxOrder = matrix->maxPeriod > 0 ? matrix->maxPeriod - 1 : 0;
  if (fastColumns && maxOrder > 0 && nucIndex >= 0 &&
      (size_t)nucIndex < seqLen) {
    // Only the blocked kernel reads emissions by position
    if (UseBlockedKernel()) {
      size_t back = matrix->steady.maxSequenceBack > 0
                        ? (size_t)matrix->steady.maxSequenceBack
                        : 0;
      positionEmissions.Fill(seq, seqLen, (size_t)nucIndex, back, mscore,
                             bscore);
    }
    if (ColumnIsSteady(seqLen, nucIndex)) {
      SteadyColumn(seq, (size_t)nucIndex, maxOrder);
      matrix->MoveMatrixForward();
      return;
    }
    // A column still in its warm-up: the low orders may already be steady.
    // Fill them the fast way and the rest cell by cell, in row order, as the
    // general path would.
    size_t n = SteadyOrders(seqLen, nucIndex);
    if (n > 0) {
      SteadyColumn(seq, (size_t)nucIndex, n);
      CalculateGeneralRows(sequence, nucIndex, matrix->matchRows[n + 1]);
      matrix->RecordHistory(matrix->currentColumnIndex);
      matrix->MoveMatrixForward();
      return;
    }
  }
  CalculateGeneralRows(sequence, nucIndex, 0);
  matrix->RecordHistory(matrix->currentColumnIndex);
  matrix->MoveMatrixForward();
}

// How many orders, from order 1 up, have every cell past its warm-up in the
// current column (see SteadyState::byOrder). The bounds grow with the order,
// so these orders form a prefix.
size_t UModel::SteadyOrders(size_t seqLen, int nucIndex) const {
  long long prev = matrix->previousColumnIndex;
  long long cur = matrix->currentColumnIndex;
  long long length = matrix->length;
  long long i = nucIndex;
  if (i >= (long long)seqLen)
    return 0;
  const std::vector<OrderBounds> &b = matrix->steady.byOrder;
  size_t n = 0;
  for (size_t o = 1; o < b.size(); ++o) {
    if (prev > b[o].minPreviousColumn && cur >= b[o].maxLookback &&
        b[o].maxLookback < length && i >= b[o].maxSequenceBack)
      n = o;
    else
      break;
  }
  return n;
}

// Whether every cell of the current column is past its warm-up: no
// previous-column branch applies, every look-back column is at or before the
// current one without wrapping, and every sequence index is in range.
bool UModel::ColumnIsSteady(size_t seqLen, int nucIndex) const {
  const SteadyState &st = matrix->steady;
  return (long long)matrix->previousColumnIndex > st.minPreviousColumn &&
         (long long)matrix->currentColumnIndex >= st.maxLookback &&
         (unsigned long long)st.maxLookback < matrix->length &&
         (long long)nucIndex >= st.maxSequenceBack &&
         (long long)nucIndex < (long long)seqLen;
}

// The steady-state column for orders 1..nOrders: the blocked kernel, or the
// fused scalar one for models with few indel cells per order.
void UModel::SteadyColumn(const symbol *seq, size_t i, size_t nOrders) {
  UMatrix *m = matrix;
  const size_t cur = m->currentColumnIndex;
  score_t bg = m->ScoreColumn(cur - 1)[0] + tscore[CT_BACKGROUND][CT_BACKGROUND];
  int bgFrom = 0;
  SteadyOrders(seq, i, cur, 1, nOrders, bg, bgFrom);
  m->ScoreColumn(cur)[0] = bg;
  m->tracebackColumns[cur][0] = bgFrom;
  m->history[cur] = bg;
}

void UModel::SteadyOrders(const symbol *seq, size_t i, size_t cur,
                          size_t oFrom, size_t oTo, score_t &bg, int &bgFrom) {
  if (orderBest.size() < matrix->maxPeriod) {
    orderBest.resize(matrix->maxPeriod);
    orderBestFrom.resize(matrix->maxPeriod);
    orderEs.resize(matrix->maxPeriod);
  }
  if (UseBlockedKernel())
    CalculateSteadyColumn(seq, i, cur, oFrom, oTo, bg, bgFrom);
  else
    CalculateSteadyColumnFused(seq, i, cur, oFrom, oTo, bg, bgFrom);
}

// The work of each order, for sharing them among a team: a steady column's
// cells, and ReanchorIndelCells's (about the order times its indel cells).
void UModel::PlanTeam() {
  columnCells.clear();
  anchorCost.clear();
  UMatrix *m = matrix;
  if (m->cellsPerColumn < STEADY_TEAM_MIN_CELLS || m->maxPeriod < 3)
    return;
  columnCells.assign(m->maxPeriod + 1, 0);
  anchorCost.assign(m->maxPeriod + 1, 0);
  for (size_t o = 1; o < m->maxPeriod; ++o) {
    double indels = (double)(std::min<size_t>(m->maxInsertions, o - 1) +
                             std::min<size_t>(m->maxDeletions, o - 1));
    columnCells[o + 1] = columnCells[o] + 1 + indels;
    anchorCost[o + 1] = anchorCost[o] + indels * (double)o;
  }
}

// Thread k of n takes orders Share(k) .. Share(k + 1) - 1 of 1..maxPeriod-1,
// about a 1/n of prefix (a cumulative cost by order, see PlanTeam).
size_t UModel::Share(const std::vector<double> &prefix, size_t k,
                     size_t n) const {
  const size_t top = matrix->maxPeriod; // one past the last order
  if (k == 0)
    return 1;
  if (k >= n)
    return top;
  const double want = prefix[top] * (double)k / (double)n;
  size_t o = (size_t)(std::lower_bound(prefix.begin() + 1,
                                       prefix.begin() + top + 1, want) -
                      prefix.begin());
  return std::max<size_t>(1, std::min(o, top));
}

namespace {

// CalculateColumns with a team (WaveWork): the orders are split into blocks
// of about the same number of cells: block 0 (orders 1 ..), which thread 0
// (the team's model's) computes, and WAVE_BLOCKS_PER_THREAD for each thread.
// A thread computes its own blocks for up to WAVE_GRAB columns at a time
// (thread 0 one column at a time, so as to be back for block 0 as soon as it
// can go on), and takes another's when none of its own can go on.
const size_t WAVE_BLOCKS_PER_THREAD = 3;
const size_t WAVE_MAX_BLOCKS = 128;
const size_t WAVE_GRAB = 64;
const size_t WAVE_RING = 256; // columns of partial maxima kept

struct alignas(CACHE_LINE_BYTES) WaveBlock {
  std::atomic<size_t> done{0};    // columns of the run completed
  std::atomic<bool> taken{false}; // a thread is computing it
  size_t oFrom = 1, oTo = 0, lead = 1;
};

struct alignas(CACHE_LINE_BYTES) WaveColumn {
  std::atomic<size_t> arrived{0}; // blocks that have computed the column
  score_t bg[WAVE_MAX_BLOCKS];      // their running maxima of the exits
  int bgFrom[WAVE_MAX_BLOCKS];
};

} // namespace

struct UModel::Wave {
  UModel *model;
  const symbol *seq;
  size_t i0, cur0, count, blocks, planned;
  WaveBlock block[WAVE_MAX_BLOCKS];
  WaveColumn column[WAVE_RING];
  alignas(CACHE_LINE_BYTES) std::atomic<size_t> final{0}; // columns whose background
                                             // row is complete
};

// Columns cur0 .. cur0 + count - 1 (for positions i0 ..), every order
// steady, on the n threads of a team. Nothing in a column depends on other
// orders but its background row: the first strictly greatest of the base
// (background to background) and of every order's exit, in order of the
// orders. So each block of orders keeps the running maximum of its orders'
// exits for each column, and the last block to compute a column completes
// its background row from them, in order of the blocks, which gives the same
// row. The row of column t is read by order o only at column t + o - 1
// (order 1 reads its own column's running maximum, and the base), so a block
// whose first order is oFrom may be up to oFrom - 1 columns ahead of the
// last complete row; block 0 (with order 2) is the only one that waits for
// every row, and its thread does little else.
void UModel::WaveWork(void *arg, size_t k, size_t n) {
  Wave *w = (Wave *)arg;
  UModel *u = w->model;
  UMatrix *m = u->matrix;
  const size_t count = w->count;
  const size_t nb = w->blocks;
  const score_t tBgBg = u->tscore[CT_BACKGROUND][CT_BACKGROUND];
  // Its own blocks (none if more threads joined than were planned for)
  size_t homeFrom = 0, homeTo = 0;
  if (k < w->planned) {
    homeFrom = 1 + k * (nb - 1) / w->planned;
    homeTo = 1 + (k + 1) * (nb - 1) / w->planned;
  }
  (void)n;
  while (true) {
    size_t f = w->final.load(std::memory_order_acquire);
    if (f >= count)
      return;
    // A block that can go on: its own first, else the one furthest behind
    size_t pick = nb;
    for (int pass = k == 0 ? 0 : 1; pass < 3 && pick == nb; ++pass) {
      // Block 0 (thread 0), its own blocks, any
      size_t from = pass == 0 ? 0 : pass == 1 ? homeFrom : 0;
      size_t to = pass == 0 ? 1 : pass == 1 ? homeTo : nb;
      size_t pickDone = count;
      for (size_t b = from; b < to; ++b) {
        WaveBlock &bl = w->block[b];
        size_t d = bl.done.load(std::memory_order_acquire);
        if (d >= count || d + 1 > f + bl.lead || d >= pickDone ||
            bl.taken.load(std::memory_order_relaxed))
          continue;
        pick = b;
        pickDone = d;
      }
      if (pick != nb &&
          w->block[pick].taken.exchange(true, std::memory_order_acquire))
        pick = nb;
    }
    if (pick == nb) {
      SpinPause();
      continue;
    }
    WaveBlock &bl = w->block[pick];
    const size_t grab = k == 0 && pick != 0 ? 1 : WAVE_GRAB;
    size_t j = bl.done.load(std::memory_order_acquire);
    for (size_t g = 0; g < grab && j < count; ++g, ++j) {
      if (j + 1 > f + bl.lead) {
        f = w->final.load(std::memory_order_acquire);
        if (j + 1 > f + bl.lead)
          break;
      }
      const size_t cur = w->cur0 + j;
      score_t bg = NEG_INF;
      int bgFrom = 0;
      if (pick == 0) // the base: needs column j - 1's row, so lead is 1
        bg = m->history[cur - 1] + tBgBg;
      u->SteadyOrders(w->seq, w->i0 + j, cur, bl.oFrom, bl.oTo, bg, bgFrom);
      WaveColumn &col = w->column[j % WAVE_RING];
      col.bg[pick] = bg;
      col.bgFrom[pick] = bgFrom;
      bl.done.store(j + 1, std::memory_order_release);
      if (col.arrived.fetch_add(1, std::memory_order_acq_rel) + 1 == nb) {
        // The last block of column j: complete its row. Column j - 1's is
        // complete (block 0 waited for it).
        score_t best = col.bg[0];
        int from = col.bgFrom[0];
        for (size_t b = 1; b < nb; ++b) {
          if (col.bg[b] > best) {
            best = col.bg[b];
            from = col.bgFrom[b];
          }
        }
        m->ScoreColumn(cur)[0] = best;
        m->tracebackColumns[cur][0] = from;
        m->history[cur] = best;
        col.arrived.store(0, std::memory_order_relaxed);
        w->final.store(j + 1, std::memory_order_release);
      }
    }
    bl.taken.store(false, std::memory_order_release);
  }
}

void UModel::CalculateColumns(SequenceWindow *sequence, int nucIndex,
                              size_t count) {
  const symbol *seq = sequence->seq;
  const size_t seqLen = sequence->maxLength + 1;
  UMatrix *m = matrix;
  const bool wave = team != nullptr && team->Helpers() > 0 &&
                    count >= WAVE_MIN_COLUMNS && SplitsColumns() &&
                    fastColumns && nucIndex >= 0 &&
                    (size_t)nucIndex + count <= seqLen &&
                    ColumnIsSteady(seqLen, nucIndex);
  if (!wave) {
    for (size_t k = 0; k < count; ++k)
      CalculateCurrentColumn(sequence, nucIndex + (int)k);
    return;
  }
  // Every later column is steady too (the bounds only rise)
  if (UseBlockedKernel()) {
    size_t back = m->steady.maxSequenceBack > 0
                      ? (size_t)m->steady.maxSequenceBack
                      : 0;
    positionEmissions.Fill(seq, seqLen, (size_t)nucIndex + count - 1,
                           back + count - 1, mscore, bscore);
  }
  if (orderBest.size() < m->maxPeriod) {
    orderBest.resize(m->maxPeriod);
    orderBestFrom.resize(m->maxPeriod);
    orderEs.resize(m->maxPeriod);
  }
  if (!wave_)
    wave_.reset(new Wave());
  Wave *w = wave_.get();
  w->model = this;
  w->seq = seq;
  w->i0 = (size_t)nucIndex;
  w->cur0 = m->currentColumnIndex;
  w->count = count;
  // Blocks for the threads that may join (should fewer join, the others
  // take the blocks of those that did not)
  const size_t threads = std::max<size_t>(2, (size_t)team->Helpers() + 1);
  size_t nb = std::min(WAVE_MAX_BLOCKS, 1 + WAVE_BLOCKS_PER_THREAD * threads);
  nb = std::min<size_t>(nb, m->maxPeriod - 1);
  w->blocks = nb;
  w->planned = threads;
  for (size_t b = 0; b < nb; ++b) {
    WaveBlock &bl = w->block[b];
    bl.oFrom = Share(columnCells, b, nb);
    bl.oTo = Share(columnCells, b + 1, nb) - 1;
    // Columns ahead of the last complete row it may be (see WaveWork)
    size_t lead = immediateTransitionToRepeat || b == 0
                      ? 1
                      : std::max<size_t>(1, bl.oFrom - 1);
    bl.lead = std::min(lead, WAVE_RING - 1);
    bl.done.store(0, std::memory_order_relaxed);
    bl.taken.store(false, std::memory_order_relaxed);
  }
  for (auto &c : w->column)
    c.arrived.store(0, std::memory_order_relaxed);
  w->final.store(0, std::memory_order_relaxed);
  team->Run(&UModel::WaveWork, w);
  m->MoveTo(w->cur0 + count);
}

// CalculateSteadyColumn for models with few indel cells per order: one pass
// over the orders, scalar, which is faster when the orders have fewer than two
// full blocks. The same operations in the same order, so the same result.
void UModel::CalculateSteadyColumnFused(const symbol *seq, size_t i,
                                        size_t cur, size_t oFrom, size_t oTo,
                                        score_t &bg, int &bgFrom) {
  const score_t tBgBg = tscore[CT_BACKGROUND][CT_BACKGROUND];
  const score_t tMaBg = tscore[CT_MATCH][CT_BACKGROUND];
  const score_t tBgMa = tscore[CT_BACKGROUND][CT_MATCH];
  const score_t tMaMa = tscore[CT_MATCH][CT_MATCH];
  const score_t tInMa = tscore[CT_INSERTION][CT_MATCH];
  const score_t tDeMa = tscore[CT_DELETION][CT_MATCH];

  UMatrix *m = matrix;
  const size_t maxIns = m->maxInsertions;
  const size_t maxDel = m->maxDeletions;
  int *ct = m->tracebackColumns[cur];
  score_t *c = m->ScoreColumn(cur);
  const score_t *p = m->ScoreColumn(cur - 1);
  const size_t stride = m->historyStride;
  score_t *history = m->history;
  // The background (order 0) or order-order match score of the column d >= 1
  // columns back
#define BACK(order, d) history[(order)*stride + cur - (d)]

  // diff[x][y] = mscore[x][y] - bscore[y]: the emission score of symbol y
  // against x, as the general path computes it
  score_t diff[5][5];
  for (int x = 0; x < 5; ++x)
    for (int y = 0; y < 5; ++y)
      diff[x][y] = mscore[x][y] - bscore[y];
  const symbol sI = seq[i];
  // EmissionScore(i, q) and PreviousEmissionScore(i, q, d)
#define EMIT(q) diff[seq[i - (q)]][sI]
#define EMIT_BACK(q, d) diff[seq[i - (d) - (q)]][seq[i - (d)]]

  size_t r = m->matchRows[oFrom];
  for (size_t o = oFrom; o <= oTo; ++o) {
    int order = (int)o;

    // The match row: first its exit to the background row
    score_t score = p[r] + tMaBg;
    score += Times(decayScore, order);
    score += decayOffsetScore;
    if (score > bg) {
      bg = score;
      bgFrom = (int)r;
    }

    score_t zscore;
    if (immediateTransitionToRepeat) {
      zscore = p[0];
    } else {
      // Order 1 reads the current column's background row live
      zscore = o == 1 ? bg : BACK(0, o - 1);
      zscore += tBgBg * order;
    }
    score_t es = EMIT(o);
    score_t best = zscore + tBgMa + es;
    int bestFrom = 0;
    score_t stay = p[r] + tMaMa + es;
    if (stay > best) {
      best = stay;
      bestFrom = (int)r;
    }

    size_t nIns = std::min(maxIns, o - 1);
    size_t nDel = std::min(maxDel, o - 1);

    // This order's match score o and o + 1 columns back. Insertion k reads it
    // o + k and o + k + 1 columns back, so each iteration loads one new value
    // and reuses the previous one.
    score_t parentO = BACK(o, o);
    score_t parentO1 = BACK(o, o + 1);
    score_t nearer = parentO1;
    for (size_t k = 1; k <= nIns; ++k) {
      size_t row = r + k;
      size_t per = o + k;
      score_t pr = p[row];
      score_t exit = pr + tInMa + es;
      if (exit > best) {
        best = exit;
        bestFrom = (int)row;
      }
      score_t further = BACK(o, per + 1);
      score_t v = pr;
      v -= further;
      v += nearer;
      v -= EMIT_BACK(per, o);
      v += EMIT(per);
      c[row] = v;
      nearer = further;
    }

    for (size_t k = 1; k <= nDel; ++k) {
      size_t row = r + nIns + k;
      size_t delOrder = o - k;
      size_t eOrder = 2 * o - k;
      score_t pr = p[row];
      score_t exit = pr + tDeMa + es;
      if (exit > best) {
        best = exit;
        bestFrom = (int)row;
      }
      score_t v = pr;
      v -= parentO1;
      v += parentO;
      v -= EMIT_BACK(delOrder, o);
      v += EMIT_BACK(delOrder, k);
      v -= EMIT_BACK(eOrder, k);
      v += EMIT(eOrder);
      c[row] = v;
    }

    c[r] = best;
    history[o * stride + cur] = best;
    ct[o] = bestFrom;
    r += 1 + nIns + nDel;
  }
#undef BACK
#undef EMIT
#undef EMIT_BACK
}

// CalculateCurrentColumn for a steady column. The rows are walked in layout
// order (match row of order o, then its insertions, then its deletions)
// without looking up each cell's description, and the look-back columns are
// addressed directly. Every cell computes the same sums as the general path,
// and the max into a parent row keeps the first strictly greater score, so
// the result is identical.
//
// Fills the background row and orders 1..nOrders, which must all be steady.
// With every order this is the whole column; with fewer, the caller fills the
// remaining rows with CalculateGeneralRows and records the history. Does not
// move the matrix forward.
void UModel::CalculateSteadyColumn(const symbol *seq, size_t i, size_t cur,
                                   size_t oFrom, size_t oTo, score_t &bg,
                                   int &bgFrom) {
  const PositionEmissions &pe = positionEmissions;
  const score_t tBgBg = tscore[CT_BACKGROUND][CT_BACKGROUND];
  const score_t tMaBg = tscore[CT_MATCH][CT_BACKGROUND];
  const score_t tBgMa = tscore[CT_BACKGROUND][CT_MATCH];
  const score_t tMaMa = tscore[CT_MATCH][CT_MATCH];
  const score_t tInMa = tscore[CT_INSERTION][CT_MATCH];
  const score_t tDeMa = tscore[CT_DELETION][CT_MATCH];

  UMatrix *m = matrix;
  const size_t maxIns = m->maxInsertions;
  const size_t maxDel = m->maxDeletions;
  int *ct = m->tracebackColumns[cur];
  score_t *c = m->ScoreColumn(cur);
  const score_t *p = m->ScoreColumn(cur - 1);
  const size_t stride = m->historyStride;
  score_t *history = m->history;
  const int *matchRows = m->matchRows;

  // EmissionScore(i, q) = diff[seq[i - q]][seq[i]]
  const score_t *emitI = pe.Against(seq[i]);

  // (orderBest and the others are sized by SteadyColumn; each range writes
  // only its own orders' entries.)
  score_t *best = orderBest.data();
  int *bestFrom = orderBestFrom.data();
  score_t *es = orderEs.data();

  // Pass 1: every order's match row, from the background row and from
  // itself, and its exit to the background row, in order.
  for (size_t o = oFrom; o <= oTo; ++o) {
    size_t r = matchRows[o];
    int order = (int)o;
    score_t score = p[r] + tMaBg;
    score += Times(decayScore, order);
    score += decayOffsetScore;
    if (score > bg) {
      bg = score;
      bgFrom = (int)r;
    }

    score_t zscore;
    if (immediateTransitionToRepeat) {
      zscore = p[0];
    } else {
      // Order 1 reads the current column's background row live
      zscore = o == 1 ? bg : history[cur - (o - 1)];
      zscore += tBgBg * order;
    }
    score_t e = emitI[i - o];
    score_t b = zscore + tBgMa + e;
    int from = 0;
    score_t stay = p[r] + tMaMa + e;
    if (stay > b) {
      b = stay;
      from = (int)r;
    }
    best[o] = b;
    bestFrom[o] = from;
    es[o] = e;
  }

  // Pass 2: the insertion and deletion rows, whose exits can still raise
  // their match row (after its own scores, as in the general path). Order 1
  // has none.
  if (maxIns + maxDel > 0) {
    for (size_t o = std::max<size_t>(oFrom, 2); o <= oTo; ++o) {
      size_t nIns = std::min(maxIns, o - 1);
      size_t nDel = std::min(maxDel, o - 1);
      size_t r = matchRows[o];
      score_t e = es[o];
      const score_t *hO = &history[o * stride];
      if (nIns >= STEADY_LANES || nDel >= STEADY_LANES) {
        SteadyOrder cells = {seq, i,    o,     r,     cur, nIns,
                             nDel, e,   tInMa, tDeMa, hO,  &pe};
        cells.Fill(p, c, best[o], bestFrom[o]);
        continue;
      }
      // Fewer cells than a block: one at a time, inline
      const score_t *atO = pe.Against(seq[i - o]);
      score_t b = best[o];
      int fromRow = bestFrom[o];
      for (size_t k = 1; k <= nIns; ++k) {
        size_t row = r + k;
        score_t pr = p[row];
        score_t exit = pr + tInMa + e;
        if (exit > b) {
          b = exit;
          fromRow = (int)row;
        }
        score_t v = pr;
        v -= hO[cur - o - k - 1];
        v += hO[cur - o - k];
        v -= atO[i - 2 * o - k];
        v += emitI[i - o - k];
        c[row] = v;
      }
      if (nDel > 0) {
        score_t parentO = hO[cur - o];
        score_t parentO1 = hO[cur - o - 1];
        const score_t *byO = pe.From(seq[i - o]);
        const score_t *by2O = pe.From(seq[i - 2 * o]);
        for (size_t k = 1; k <= nDel; ++k) {
          size_t row = r + nIns + k;
          score_t pr = p[row];
          score_t exit = pr + tDeMa + e;
          if (exit > b) {
            b = exit;
            fromRow = (int)row;
          }
          score_t v = pr;
          v -= parentO1;
          v += parentO;
          v -= atO[i - 2 * o + k];
          v += byO[i - k];
          v -= by2O[i - k];
          v += emitI[i - 2 * o + k];
          c[row] = v;
        }
      }
      best[o] = b;
      bestFrom[o] = fromRow;
    }
  }

  // Pass 3: the match rows, their history and their tracebacks.
  for (size_t o = oFrom; o <= oTo; ++o) {
    c[matchRows[o]] = best[o];
    history[o * stride + cur] = best[o];
    ct[o] = bestFrom[o];
  }
}

// The general path of CalculateCurrentColumn for rows startRow.. of the
// current column, looking up each cell's description. Rows before startRow
// must already hold their scores for this column. Does not record the
// column's history or move the matrix forward.
void UModel::CalculateGeneralRows(SequenceWindow *sequence, int nucIndex,
                                  int startRow) {
  bool cbr = false; // can be repetitive: the next character may be in a
                    // repeat
  score_t bestRepeatScore = NEG_INF;

  cell *desc = matrix->cellDescriptions;
  score_t *p = matrix->previousScoreColumn;
  score_t *c = matrix->currentScoreColumn;

  int *ct = matrix->currentTracebackColumn;

  int matind = matrix->previousColumnIndex;

  for (int row = startRow; row < matrix->cellsPerColumn; ++row) {
    int bestToZero = 0;
    switch (desc[row].type) {

      // ****ZEROTH ORDER CELL****
      // Can be transfered to from: zeroth order, nth order
    case CT_BACKGROUND: {
      // Calculate none->none
      c[row] = p[row] + tscore[CT_BACKGROUND][CT_BACKGROUND];
      ct[0] = row;

      break;
    }

      // ****NTH ORDER CELL****
      // Can be transfered to from: zeroth order, nth order, insertion,
      // deletion. Also offers its exit to the background row. Insertion and
      // deletion exits are taken in those cells.
    case CT_MATCH: {

      // Check to see if match->none is a better score than none->none
      int parentIndex = desc[row].parentIndex;
      int order = desc[row].order;
      score_t score = p[row] + tscore[CT_MATCH][CT_BACKGROUND];
      score += Times(decayScore, order);
      score += decayOffsetScore;

      if (score > c[parentIndex]) {
        c[parentIndex] = score;
        ct[0] = row;
        cbr = true;
        bestToZero = order;
      }

      // Too few columns yet for a match of this order
      if (matind < order) {
        c[row] = NEG_INF;
        ct[desc[row].order] = 0;
        break;
      }

      // Calculate none->match

      // Unless immediateTransitionToRepeat, enter from the background row
      // order - 1 columns back, paying order background transitions

      score_t zscore = 0;

      if (immediateTransitionToRepeat) {
        zscore = p[0];
      }

      else {
        zscore = matrix->PreviousScore(0, order - 1);
        zscore += tscore[CT_BACKGROUND][CT_BACKGROUND] * order;
      }

      score_t es = EmissionScore(sequence, nucIndex, order);

      score = zscore + tscore[CT_BACKGROUND][CT_MATCH] + es;

      c[row] = score;
      ct[desc[row].order] = 0;

      // Calculate match->match
      score = p[row] + tscore[CT_MATCH][CT_MATCH] + es;
      if (score > c[row]) {
        c[row] = score;
        ct[desc[row].order] = row;
      }

      // Check to see if this is the best chance of being a m->0
      // transition
      if (c[row] > bestRepeatScore)
        bestRepeatScore = c[row];

      break;
    }

    case CT_INSERTION: {

      int order = desc[row].order;
      int parentIndex = desc[row].parentIndex;
      int peridocity = order + desc[row].indelNumber;
      int minIndex = peridocity + order + 1; // 2 * order + indelnum

      // Past the cell's first column: update from the previous column
      if (matind > minIndex) {

        // Check to see if the match state should transition from here
        score_t score = p[row] + tscore[CT_INSERTION][CT_MATCH] +
                      EmissionScore(sequence, nucIndex, order);
        if (score > c[parentIndex]) {
          c[parentIndex] = score;
          ct[desc[row].order] = row;
        }

        score = p[row];

        // Update changes in match state score
        score -= matrix->PreviousScore(parentIndex, peridocity + 1);
        score += matrix->PreviousScore(parentIndex, peridocity);

        // Update J values

        score -= PreviousEmissionScore(sequence, nucIndex, peridocity, order);
        score += EmissionScore(sequence, nucIndex, peridocity);

        // Update insertion values
        // There is effectively no score for insertions

        c[row] = score;

      }

      // The cell's first column: computed from its match score
      else if (matind == minIndex) {
        score_t score = FirstInsertionScore(
            sequence, nucIndex, matrix->PreviousScore(parentIndex, peridocity),
            desc[row]);
        c[row] = score;

      }

      else {
        c[row] = NEG_INF;
      }

    } break;

    case CT_DELETION: {

      int parentIndex = desc[row].parentIndex;
      int order = desc[row].order;
      int indelNum = desc[row].indelNumber;
      int minIndex = 3 * order;

      int delOrder = order - indelNum;
      int EOrder = 2 * order - indelNum;

      // Past the cell's first column: update from the previous column
      if (matind > minIndex) {

        // Check to see if the match state can transition from the del
        // state
        score_t score = p[row] + tscore[CT_DELETION][CT_MATCH] +
                      EmissionScore(sequence, nucIndex, order);
        if (score > c[parentIndex]) {
          c[parentIndex] = score;
          ct[desc[row].order] = row;
        }

        score = p[row];
        // Update changes in match state score
        score -= matrix->PreviousScore(parentIndex, order + 1);
        score += matrix->PreviousScore(parentIndex, order);

        // Update del values
        score -= PreviousEmissionScore(sequence, nucIndex, delOrder, order);
        score += PreviousEmissionScore(sequence, nucIndex, delOrder, indelNum);

        // Update E values
        score -= PreviousEmissionScore(sequence, nucIndex, EOrder, indelNum);
        score += EmissionScore(sequence, nucIndex, EOrder);

        c[row] = score;

      }

      else if (matind == minIndex) {
        score_t score = FirstDeletionScore(
            sequence, nucIndex, matrix->PreviousScore(parentIndex, order),
            desc[row]);
        c[row] = score;

      }

      else {
        c[row] = NEG_INF;
      }

      break;
    }

    default:
      break;
    }
  }

  // cbr is not used
}

void UModel::CalculateCurrentColumnWithoutEmission(bool *canBeRepetitive) {
  bool cbr = false; // can be repetitive: the next character may be in a
                    // repeat
  score_t bestRepeatScore = NEG_INF;

  cell *desc = matrix->cellDescriptions;
  score_t *p = matrix->previousScoreColumn;
  score_t *c = matrix->currentScoreColumn;

  int *ct = matrix->currentTracebackColumn;

  int matind = matrix->previousColumnIndex;

  for (int row = 0; row < matrix->cellsPerColumn; ++row) {
    int bestToZero = 0;
    switch (desc[row].type) {

      // ****ZEROTH ORDER CELL****
      // Can be transfered to from: zeroth order, nth order
    case CT_BACKGROUND: {
      // Calculate none->none
      c[row] = p[row] + tscore[CT_BACKGROUND][CT_BACKGROUND];
      ct[0] = row;

      break;
    }

      // ****NTH ORDER CELL****
      // Can be transfered to from: zeroth order, nth order, insertion,
      // deletion. Also offers its exit to the background row. Insertion and
      // deletion exits are taken in those cells.
    case CT_MATCH: {

      // Check to see if match->none is a better score than none->none
      int parentIndex = desc[row].parentIndex;
      int order = desc[row].order;
      score_t score = p[row] + tscore[CT_MATCH][CT_BACKGROUND];
      score += Times(decayScore, order);
      score += decayOffsetScore;

      if (score > c[parentIndex]) {
        c[parentIndex] = score;
        ct[0] = row;
        cbr = true;
        bestToZero = order;
      }

      // Too few columns yet for a match of this order
      if (matind < order) {
        c[row] = NEG_INF;
        ct[desc[row].order] = 0;
        break;
      }

      // Calculate none->match

      // Unless immediateTransitionToRepeat, enter from the background row
      // order - 1 columns back, paying order background transitions

      score_t zscore = 0;

      if (immediateTransitionToRepeat) {
        zscore = p[0];
      }

      else {
        zscore = matrix->PreviousScore(0, order - 1);
        zscore += tscore[CT_BACKGROUND][CT_BACKGROUND] * order;
      }

      score_t es = 0;

      score = zscore + tscore[CT_BACKGROUND][CT_MATCH] + es;

      c[row] = score;
      ct[desc[row].order] = 0;

      // Calculate match->match
      score = p[row] + tscore[CT_MATCH][CT_MATCH] + es;
      if (score > c[row]) {
        c[row] = score;
        ct[desc[row].order] = row;
      }

      // Check to see if this is the best chance of being a m->0
      // transition
      if (c[row] > bestRepeatScore)
        bestRepeatScore = c[row];

      break;
    }

    case CT_INSERTION: {

      int order = desc[row].order;
      int parentIndex = desc[row].parentIndex;
      int peridocity = order + desc[row].indelNumber;
      int minIndex = peridocity + order + 1; // 2 * order + indelnum

      // Past the cell's first column: update from the previous column
      if (matind > minIndex) {

        // Check to see if the match state should transition from here
        score_t score = p[row] + tscore[CT_INSERTION][CT_MATCH];
        if (score > c[parentIndex]) {
          c[parentIndex] = score;
          ct[desc[row].order] = row;
        }

        score = p[row];

        // Update changes in match state score
        score -= matrix->PreviousScore(parentIndex, peridocity + 1);
        score += matrix->PreviousScore(parentIndex, peridocity);

        // Update insertion values
        // There is effectively no score for insertions

        c[row] = score;

      }

      // The cell's first column: computed from its match score
      else if (matind == minIndex) {
        score_t score = matrix->PreviousScore(
            parentIndex,
            peridocity); // The match score this insertion comes from
        // (The emission score of the inserted bases is 0
        // = bscore[n] - bscore[n].)

        // Transition cost
        score += tscore[CT_MATCH][CT_INSERTION];
        // The extensions of an insertion of more than one base
        if (desc[row].indelNumber > 1)
          score += Times(tscore[CT_INSERTION][CT_INSERTION],
                         desc[row].indelNumber - 1);
        // The bases after an indel are matches, so they pay the match to match
        // transition (a cheaper one lets a path at period P - 1 with an
        // insertion in every copy outscore the true period P of a long unit).
        score += Times(tscore[CT_MATCH][CT_MATCH], order);

        c[row] = score;

      }

      else {
        c[row] = NEG_INF;
      }

    } break;

    case CT_DELETION: {

      int parentIndex = desc[row].parentIndex;
      int order = desc[row].order;
      int indelNum = desc[row].indelNumber;
      int minIndex = 3 * order;

      int delOrder = order - indelNum;
      int EOrder = 2 * order - indelNum;

      // Past the cell's first column: update from the previous column
      if (matind > minIndex) {

        // Check to see if the match state can transition from the del
        // state
        score_t score = p[row] + tscore[CT_DELETION][CT_MATCH];
        if (score > c[parentIndex]) {
          c[parentIndex] = score;
          ct[desc[row].order] = row;
        }

        score = p[row];
        // Update changes in match state score
        score -= matrix->PreviousScore(parentIndex, order + 1);
        score += matrix->PreviousScore(parentIndex, order);

        c[row] = score;

      }

      else if (matind == minIndex) {

        // Get the match state score
        score_t score = matrix->PreviousScore(parentIndex, order);

        // Calculate transition score
        score += tscore[CT_MATCH][CT_DELETION];
        // The extensions of a deletion of more than one base
        if (indelNum > 1)
          score += Times(tscore[CT_DELETION][CT_DELETION], indelNum - 1);
        // As for insertions
        score += Times(tscore[CT_MATCH][CT_MATCH], order);

        c[row] = score;

      }

      else {
        c[row] = NEG_INF;
      }

      break;
    }

    default:
      break;
    }
  }

  matrix->RecordHistory(matrix->currentColumnIndex);
  matrix->MoveMatrixForward();
  // canBeRepetitive is not set
}

void UModel::ReanchorIndelCells(SequenceWindow *sequence) {
  // With a team the orders are shared out by their cost (see PlanTeam).
  if (team != nullptr && team->Helpers() > 0 && SplitsColumns()) {
    struct Job {
      UModel *model;
      SequenceWindow *sequence;
    } job = {this, sequence};
    team->Run(
        [](void *arg, size_t k, size_t n) {
          Job *j = (Job *)arg;
          UModel *u = j->model;
          size_t from = u->Share(u->anchorCost, k, n);
          size_t to = u->Share(u->anchorCost, k + 1, n);
          if (from < to)
            u->ReanchorIndelCellsRange(j->sequence, from, to - 1);
        },
        &job);
    return;
  }
  ReanchorIndelCellsRange(sequence, 1, matrix->maxPeriod - 1);
}

void UModel::ReanchorIndelCellsRange(SequenceWindow *sequence, size_t oFrom,
                                     size_t oTo) {
  UMatrix *m = matrix;
  const unsigned long long col = m->previousColumnIndex;
  const int nucIndex = (int)col - 1; // the symbol of column col
  score_t *f = m->ScoreColumn(col);
  cell *desc = m->cellDescriptions;
  const unsigned long long rowFrom = m->matchRows[oFrom];
  const unsigned long long rowTo =
      oTo + 1 < m->maxPeriod ? m->matchRows[oTo + 1] : m->cellsPerColumn;
  for (unsigned long long row = rowFrom; row < rowTo; ++row) {
    cell d = desc[row];
    int order = d.order;
    int k = d.indelNumber;
    // The cells before their first column (the bounds of SteadyState, see
    // UMatrix::CreateMatrix) are left as they are.
    if (d.type == CT_INSERTION) {
      if ((long long)col <= 2LL * order + k + 1)
        continue;
      f[row] = FirstInsertionScore(sequence, nucIndex,
                                   m->HistoryAt(col - (order + k), order), d);
    } else if (d.type == CT_DELETION) {
      if ((long long)col <= 3LL * order)
        continue;
      f[row] = FirstDeletionScore(sequence, nucIndex,
                                  m->HistoryAt(col - order, order), d);
    }
  }
}

// The score of insertion cell d in the column of symbol nucIndex, computed
// from the match score it comes from (order + indelNumber columns back), as
// in the first column the cell can be in. Later columns update it from the
// column before instead.
score_t UModel::FirstInsertionScore(SequenceWindow *sequence, int nucIndex,
                                  score_t parentScore, const cell &d) {
  int order = d.order;
  int periodicity = order + d.indelNumber;
  // The emission score of the inserted bases is 0 (= bscore - bscore).
  score_t score = parentScore;
  score += tscore[CT_MATCH][CT_INSERTION];
  // The extensions of an insertion of more than one base
  if (d.indelNumber > 1)
    score += Times(tscore[CT_INSERTION][CT_INSERTION], d.indelNumber - 1);
  // The bases after an indel are matches, so they pay the match to match
  // transition (a cheaper one lets a path at period P - 1 with an insertion in
  // every copy outscore the true period P of a long unit).
  score += Times(tscore[CT_MATCH][CT_MATCH], order);
  // Emission scores of the J states
  for (int j = 0; j < order; ++j)
    score += EmissionScore(sequence, nucIndex - j, periodicity);
  return score;
}

// As FirstInsertionScore, for deletion cell d (its match score is order
// columns back).
score_t UModel::FirstDeletionScore(SequenceWindow *sequence, int nucIndex,
                                 score_t parentScore, const cell &d) {
  int order = d.order;
  int indelNum = d.indelNumber;
  int delOrder = order - indelNum;
  int EOrder = 2 * order - indelNum;
  score_t score = parentScore;
  score += tscore[CT_MATCH][CT_DELETION];
  // The extensions of a deletion of more than one base
  if (indelNum > 1)
    score += Times(tscore[CT_DELETION][CT_DELETION], indelNum - 1);
  // As for insertions
  score += Times(tscore[CT_MATCH][CT_MATCH], order);
  // Deletion state emission scores
  for (int j = 0; j < order - indelNum; ++j)
    score += EmissionScore(sequence, nucIndex - order + 1 + j, delOrder);
  // E state emission scores
  for (int j = 0; j < indelNum; ++j)
    score += EmissionScore(sequence, nucIndex - j, EOrder);
  return score;
}

/*** UMODEL CLASS MANAGEMENT ***/

UModel::UModel(int maxPeriod, int maxInsertions, int maxDeletions,
               int matrixLength)
    : UModel(maxPeriod, maxInsertions, maxDeletions) {
  this->matrix =
      new UMatrix(maxPeriod, maxInsertions, maxDeletions, matrixLength);
}

UModel::UModel(int maxPeriod, int maxInsertions, int maxDeletions) {
  // As UMatrix counts them
  periods = (unsigned long long)maxPeriod;
  insertions = maxInsertions > 0 ? (unsigned long long)maxInsertions : 0;
  deletions = maxDeletions > 0 ? (unsigned long long)maxDeletions : 0;
  this->matrix = nullptr;
  CalculateScores();
}

UModel::~UModel() {
  if (matrix) {
    delete matrix;
    matrix = nullptr;
  }
}
