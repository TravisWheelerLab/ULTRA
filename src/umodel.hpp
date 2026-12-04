/*
 umodel.hpp
 */
#ifndef umodel_hpp
#define umodel_hpp

#include "SequenceWindow.hpp"
#include "ColumnTeam.hpp"
#include "umatrix.hpp"
#include <memory>
#include <stdint.h>
#include <vector>

// Cells per block in the steady column's indel loops.
#define STEADY_LANES 4
// Only a model with at least STEADY_TEAM_MIN_CELLS cells per column shares
// its columns with a team (a smaller one is over before helpers could start).
#define STEADY_TEAM_MIN_CELLS 4000
// CalculateColumns uses the team for at least this many columns
#define WAVE_MIN_COLUMNS 64

// Scores per window position that the blocked kernel keeps (see
// PositionEmissions).
#define POSITION_EMISSION_ARRAYS 10ULL

// Whether a model with these indel counts fills its steady columns with the
// blocked kernel, which also keeps POSITION_EMISSION_ARRAYS scores per window
// position. With fewer than two full blocks per order the fused scalar kernel
// is faster.
inline bool UsesBlockedKernel(unsigned long long maxInsertions,
                              unsigned long long maxDeletions) {
  return maxInsertions / STEADY_LANES + maxDeletions / STEADY_LANES >= 2;
}

// Emission scores by sequence position for the steady-state column. Every
// emission the column scores is diff[seq[a]][seq[b]] (diff[x][y] =
// mscore[x][y] - bscore[y]) with one of the two symbols fixed for a whole run
// of the other, so with ten arrays, Against(y)[a] = diff[seq[a]][y] and
// From(x)[a] = diff[x][seq[a]], each run is a contiguous slice.
//
// A position's values depend only on its symbol and on diff, so the cache
// keeps the symbol each position was filled from. Before every column, Fill
// checks the positions the column will read against the sequence as it is
// now and refills from the first one that differs, then fills up to the
// current position (never ahead of it). The cached values are therefore
// always those the general path would compute from the live sequence. Every
// value is refilled when mscore or bscore changes.
class PositionEmissions {
public:
  size_t filled = 0; // Positions 0..filled hold values

  const score_t *Against(symbol y) const {
    return &values[(size_t)y * stride];
  }
  const score_t *From(symbol x) const {
    return &values[(5 + (size_t)x) * stride];
  }

  // Makes positions upto - back .. upto of seq (seqLen symbols) hold the
  // values for their current symbols and these mscore and bscore; back is
  // how far back the column reads.
  void Fill(const symbol *seq, size_t seqLen, size_t upto, size_t back,
            const score_t mscore[5][5], const score_t bscore[5]);

private:
  score_t mscoreSeen[5][5] = {};
  score_t bscoreSeen[5] = {};
  score_t diff[5][5] = {};
  std::vector<symbol> symbols;
  size_t stride = 0;
  std::vector<score_t> values;
};
class UModel {
  friend struct SparseWalk;

public:
  UMatrix *matrix;
  // The model's size, as its matrix has it: orders with the background
  // (-p + 1), and indel cells per order at most
  unsigned long long periods = 0;
  unsigned long long insertions = 0;
  unsigned long long deletions = 0;

  // (tp = transition probabilities)
  float tp_zeroToMatch = 0.01;
  float tp_matchToZero = 0.02;
  float tp_matchToInsertion = 0.07;
  float tp_matchToDeletion = 0.05;
  float tp_consecutiveInsertion = 0.1;
  float tp_consecutiveDeletion = 0.1;

  float periodDecay = 0.9;
  float periodDecayOffset = 0.0;

  // If true then tp_zeroToMatch is divided by matrix->maxPeriod
  bool adjustForMaximumPeriod = false;

  float matchProbabilities[5][5]{{1.0, .3, .2, .3, .2},           // [N][*]
                                 {1.00, 0.61, 0.13, 0.13, 0.13},  // [T][*]
                                 {1.00, 0.13, 0.61, 0.13, 0.13},  // [C][*]
                                 {1.00, 0.13, 0.13, 0.61, 0.13},  // [A][*]
                                 {1.00, 0.13, 0.13, 0.13, 0.61}}; // [G][*]

  //                                     N     T     C     A     G
  float backgroundProbabilties[5] = {1.00, 0.3, 0.2, 0.3, 0.2};

  float windowedWeight = 0.75;

  // The scores, in units of 1 / SCORE_SCALE bits (see score_t), set by
  // CalculateScores from the probabilities above
  score_t mscore[5][5];
  score_t bscore[5];
  score_t tscore[4][4];
  score_t decayScore = 0;       // periodDecay, per order
  score_t decayOffsetScore = 0; // periodDecayOffset

  bool immediateTransitionToRepeat = false;
  bool adjustMatchMismatchMatrix = true;

  void SetMatchProbabilities(float p);
  void SetATCGProbabilities(float A, float T, float C, float G);

  void CalculateScores(); // Needs to be called before general use

  // The most columns a matrix of this model can have with every score it
  // holds in range (see MAX_SCORE_ABOVE)
  unsigned long long MaxExactColumns() const;
  // Throws an UltraError if matrixLength is more than that
  // (Settings::assign_settings checks the buffer before this).
  void CheckScoreRange(unsigned long long matrixLength) const;

  // t * n, for a transition score t taken n times
  static score_t Times(score_t t, long long n) { return (score_t)(t * n); }

  score_t PreviousEmissionScore(SequenceWindow *seq, int index, int order,
                                int d);

  score_t EmissionScore(SequenceWindow *seq, int index, int order);

  void CalculateCurrentColumn(SequenceWindow *seq, int nucIndex,
                              bool *canBeRepetitive = NULL);
  void CalculateCurrentColumnWithoutEmission(bool *canBeRepetitive = NULL);

  // Recomputes the insertion and deletion rows of the last complete column
  // from the match scores and the sequence, as their first column computes
  // them. Every later column updates them from the column before (adding the
  // change of a sliding sum); with exact scores the two agree, so this only
  // makes sure of it.
  void ReanchorIndelCells(SequenceWindow *seq);

  // Fill steady-state columns with the fast kernels (the result is the same
  // either way; false is for testing)
  bool fastColumns = true;

  // Threads that help compute the steady columns (see ColumnTeam); the
  // result is the same with any number of them.
  ColumnTeam *team = nullptr;
  void PlanTeam();
  // Whether the model shares its columns with a team (PlanTeam found it big
  // enough)
  bool SplitsColumns() const { return !columnCells.empty(); }

  // Computes the columns of positions nucIndex .. nucIndex + count - 1 (whose
  // symbols are in seq), as count calls of CalculateCurrentColumn do, with
  // the team if there is one (see WaveWork).
  void CalculateColumns(SequenceWindow *seq, int nucIndex, size_t count);

private:
  void ReanchorIndelCellsRange(SequenceWindow *seq, size_t oFrom, size_t oTo);
  // An insertion or deletion cell's score in the first column it can be in,
  // from the match score it comes from (CalculateGeneralRows and
  // ReanchorIndelCells)
  score_t FirstInsertionScore(SequenceWindow *seq, int nucIndex,
                              score_t parentScore, const cell &d);
  score_t FirstDeletionScore(SequenceWindow *seq, int nucIndex,
                             score_t parentScore, const cell &d);
  PositionEmissions positionEmissions;
  // Per-order scratch for the steady-state column
  std::vector<score_t> orderBest;
  std::vector<int> orderBestFrom;
  std::vector<score_t> orderEs;

  void CalculateGeneralRows(SequenceWindow *seq, int nucIndex, int startRow);
  void SteadyColumn(const symbol *seq, size_t i, size_t nOrders);
  // Orders oFrom..oTo of the steady column cur (position i), except its
  // background row: bg (from row bgFrom) is the running maximum of the exits
  // to it, which these orders raise.
  void SteadyOrders(const symbol *seq, size_t i, size_t cur, size_t oFrom,
                    size_t oTo, score_t &bg, int &bgFrom);
  void CalculateSteadyColumnFused(const symbol *seq, size_t i, size_t cur,
                                  size_t oFrom, size_t oTo, score_t &bg,
                                  int &bgFrom);
  void CalculateSteadyColumn(const symbol *seq, size_t i, size_t cur,
                             size_t oFrom, size_t oTo, score_t &bg,
                             int &bgFrom);
  // Sharing orders among a team (PlanTeam, Share)
  std::vector<double> columnCells; // cells of orders below o, by o
  std::vector<double> anchorCost;  // ReanchorIndelCells's, likewise
  size_t Share(const std::vector<double> &prefix, size_t k, size_t n) const;
  struct Wave;
  std::unique_ptr<Wave> wave_;
  static void WaveWork(void *arg, size_t k, size_t n);
  bool UseBlockedKernel() const {
    return UsesBlockedKernel(matrix->maxInsertions, matrix->maxDeletions);
  }
  size_t SteadyOrders(size_t seqLen, int nucIndex) const;
  bool ColumnIsSteady(size_t seqLen, int nucIndex) const;

public:

  UModel(int maxPeriod, int maxInsertions, int maxDeletions, int matrixLength);
  // The scores only (CalculateScores, MaxExactColumns), without a matrix
  UModel(int maxPeriod, int maxInsertions, int maxDeletions);

  ~UModel();
};

#endif /* umodel_hpp */
