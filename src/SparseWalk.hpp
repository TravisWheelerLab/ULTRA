//
//  SparseWalk.hpp
//  ultraP
//
//  The columns of a stream walking into the next chunk (StreamScheduler),
//  at a fraction of the cost: the background row and every match row and
//  pointer, as the steady kernels compute them, but the insertion and
//  deletion cells of an order only when a bound does not exclude them.
//
//  In exact arithmetic an indel cell of order o is a telescoping sum (see
//  UModel::FirstInsertionScore, FirstDeletionScore):
//    I_ok(t) = M_o(t-o-k) + q_k(t),   D_ok(t) = M_o(t-o) + q'_k(t),
//  q, q' being transition scores plus window sums of the emissions
//  e_p(j) = diff[seq[j-p]][seq[j]], which prefix sums S_p(j) give in O(1).
//  Per column a window sum moves by at most dc = max diff - min diff (a
//  deletion has two windows), and M_o(s) <= M_o(s+1) + beta with
//  beta = -tMaMa - min diff (its stay candidate). So with Qi, Qd the largest
//  q_k + k beta, q'_k at the last column t0 whose cells were computed,
//    every indel exit at t <= M_o(t-o) + max(Qi + (t-t0) dc, Qd + 2 (t-t0) dc)
//  When that is below the order's fresh and stay candidates, no indel exit
//  can be the match cell's maximum, nor its pointer (it must be strictly
//  greater): the cells are not needed. Otherwise they are computed exactly
//  from the prefix sums (and Qi, Qd re-anchored). Inside arrays this leaves
//  a few dozen orders' cells per column out of P (i + d).
//
//  Every value is the same sum as the full kernel's, so the result is exact
//  in exact arithmetic (bit-identical with scores in multiples of 2^-10);
//  in floats the cells differ from the full kernel's telescoped ones by
//  rounding only, and the bound keeps a margin of a few units in the last
//  place of the scores involved.
//

#ifndef SparseWalk_hpp
#define SparseWalk_hpp

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <vector>

#include "umatrix.hpp"
#include "umodel.hpp"

struct SparseWalk {
  typedef float F;
  UModel *m = nullptr;
  UMatrix *x = nullptr;
  size_t P = 0, Q = 0, D = 0, L = 0, R = 0, HP = 0; // HP: H row length
  F diff[5][5];
  double dc = 0;
  // M_o(s) <= M_o(s + 1) + beta (its stay candidate): the insertion parents
  // M_o(t - o - k) are at most M_o(t - o) + k * beta
  double beta = 0;
  F tBgBg, tMaBg, tBgMa, tMaMa, tInMa, tDeMa, decayOff;
  // emissions by coordinate: E[y][slot] = diff[seq at coordinate][y], each
  // written at slot and slot + R so that any R entries back are contiguous
  std::vector<F> E[5];
  std::vector<F> Bg; // background row by coordinate, likewise
  std::vector<double> S; // D rows of Q prefix sums, by coordinate % D
  // Per column: the H rows of the insertion parents and the prefix-sum rows
  // of the deletion windows, entry k for the k-th insertion or deletion
  std::vector<const F *> hI;
  std::vector<const double *> rK;
  // H[(col + o) % L][o] = M_o(col). L must be at least P + ins + 1: a
  // column reads M_o up to o + ins columns back, and Start fills L - 1.
  std::vector<F> H;
  std::vector<F> stay, mm, Mp, Mc, exK, frK, rI, rD, t0, ex;
  std::vector<int> from, rows;
  std::vector<int> need;
  std::vector<double> tauI, tauD;
  long long epoch = 0, last = -1; // coordinate of the last column

  void Init(UModel *model) {
    m = model;
    x = m->matrix;
    P = x->maxPeriod;
    Q = 2 * P + 1;
    D = P + x->maxDeletions + x->maxInsertions + 4;
    L = P + x->maxInsertions + 4;
    hI.assign(x->maxInsertions + 1, nullptr);
    rK.assign(x->maxDeletions + 1, nullptr);
    R = Q + 2;
    tBgBg = m->tscore[CT_BACKGROUND][CT_BACKGROUND];
    tMaBg = m->tscore[CT_MATCH][CT_BACKGROUND];
    tBgMa = m->tscore[CT_BACKGROUND][CT_MATCH];
    tMaMa = m->tscore[CT_MATCH][CT_MATCH];
    tInMa = m->tscore[CT_INSERTION][CT_MATCH];
    tDeMa = m->tscore[CT_DELETION][CT_MATCH];
    decayOff = m->periodDecayOffset;
    double lo = 1e30, hi = -1e30;
    for (int a = 0; a < 5; ++a)
      for (int b = 0; b < 5; ++b) {
        diff[a][b] = m->mscore[a][b] - m->bscore[b];
        lo = std::min(lo, (double)diff[a][b]);
        hi = std::max(hi, (double)diff[a][b]);
      }
    dc = hi - lo;
    beta = -(double)m->tscore[CT_MATCH][CT_MATCH] - lo;
    for (int y = 0; y < 5; ++y) E[y].assign(2 * R, 0);
    Bg.assign(2 * R, 0);
    S.assign(D * Q, 0.0);
    HP = P + 16;
    H.assign(L * HP, 0);
    Mp.assign(P, 0); Mc.assign(P, 0); exK.assign(P, 0); frK.assign(P, 0);
    rI.assign(P, INFINITY); rD.assign(P, INFINITY); t0.assign(P, 0);
    ex.assign(P, 0); mm.assign(P, 0); stay.assign(P, 0); from.assign(P, 0); rows.assign(P, 0); need.assign(P, 0);
    for (size_t o = 1; o < P; ++o) {
      exK[o] = (F)(int)o * m->periodDecay;
      frK[o] = tBgBg * (F)(int)o;
      rows[o] = (int)x->matchRows[o];
    }
    size_t K = std::max(x->maxInsertions, x->maxDeletions) + 1;
    tauI.assign(K, 0); tauD.assign(K, 0);
    for (size_t k = 1; k < K; ++k) {
      F s = 0;
      s += m->tscore[CT_MATCH][CT_INSERTION];
      if (k > 1) s += m->tscore[CT_INSERTION][CT_INSERTION] * (F)(k - 1);
      tauI[k] = s;
      F d = 0;
      d += m->tscore[CT_MATCH][CT_DELETION];
      if (k > 1) d += m->tscore[CT_DELETION][CT_DELETION] * (F)(k - 1);
      tauD[k] = d;
    }
  }
  // descending: coordinate a - o is at Slot(a) + o (or + o - R, written twice)
  size_t Slot(long long a) const { return R - 1 - (size_t)(a % (long long)R); }
  double *SRow(long long a) { return &S[(size_t)(a % (long long)D) * Q]; }
  void PutSymbol(long long a, symbol s) {
    size_t k = Slot(a);
    for (int y = 0; y < 5; ++y) E[y][k] = E[y][k + R] = diff[s][y];
  }
  void PutBg(long long a, F v) { size_t k = Slot(a); Bg[k] = Bg[k + R] = v; }
  void PushS(long long a, symbol y, bool first) {
    const size_t Q = this->Q;
    double *__restrict n = SRow(a);
    const double *__restrict p = SRow(a - 1);
    const F *__restrict ey = &E[y][Slot(a)];
    if (first) { for (size_t q = 1; q < Q; ++q) n[q] = 0; return; }
    for (size_t q = 1; q < Q; ++q) n[q] = p[q] + (double)ey[q];
  }

  // Whether the column of buffer index i can be computed by this kernel:
  // a steady column (all its look-backs in the matrix) of a model this
  // kernel follows.
  bool CanStart(SequenceWindow *w, int i) const {
    return !m->immediateTransitionToRepeat && m->fastColumns &&
           m->ColumnIsSteady(w->maxLength + 1, i);
  }
  // Symbols (and matrix columns) Start looks back at.
  size_t Back() const { return std::max(R, D + Q) + 2; }
  // Takes over from the matrix: its last column is that of coordinate a
  // (buffer index i of seq).
  void Start(const symbol *seq, size_t i, long long a) {
    const size_t prev = x->previousColumnIndex;
    // symbols and prefix rows, oldest first as Column does: the row of
    // coordinate c reads the symbols up to Q - 1 before c, more than the R
    // the ring holds back from a (Back() covers D + Q)
    const long long back = (long long)(D + Q - 2);
    for (long long k = back; k >= 0; --k) {
      PutSymbol(a - k, seq[i - (size_t)k]);
      if (k < (long long)D) PushS(a - k, seq[i - (size_t)k], k == (long long)D - 1);
    }
    for (long long k = (long long)P + 1; k >= 0; --k) PutBg(a - k, x->HistoryAt(prev - (size_t)k, 0));
    for (size_t j = 0; j + 1 < L; ++j)
      for (size_t o = 1; o < P; ++o)
        H[(size_t)((a - (long long)j + (long long)o) % (long long)L) * HP + o] = x->HistoryAt(prev - j, (int)o);
    for (size_t o = 1; o < P; ++o) { Mp[o] = x->HistoryAt(prev, (int)o); rI[o] = rD[o] = INFINITY; t0[o] = 0; }
    epoch = a;
    last = a;
  }

  // The column of coordinate a = last + 1, symbol y, into the matrix's
  // current column.
  void Column(symbol y) {
    const long long a = last + 1, ap = last;
    const size_t P = this->P, L = this->L;
    PutSymbol(a, y);
    PushS(a, y, false);
    const size_t cur = x->currentColumnIndex;
    const size_t stride = x->historyStride;
    F *history = x->history;
    int *ct = x->tracebackColumns[cur];
    const F *es = &E[y][Slot(a)]; // es[o]
    const F *bq = &Bg[Slot(a)];   // bq[j] = bg(a - j)
    const size_t maxIns = x->maxInsertions;
    const F *__restrict mp = Mp.data();
    F *__restrict exv = ex.data();
    const F *__restrict ek = exK.data();
    // background row: order 1 first (its fresh reads the live row)
    F bg = bq[1] + tBgBg;
    int bgFrom = 0;
    {
      F s1 = mp[1] + tMaBg; s1 += ek[1]; s1 += decayOff;
      if (s1 > bg) { bg = s1; bgFrom = rows[1]; }
      F z = bg; z += frK[1];
      F f = z + tBgMa + es[1];
      F st = mp[1] + tMaMa + es[1];
      F b = f; int fr = 0;
      if (st > b) { b = st; fr = rows[1]; }
      Mc[1] = b; from[1] = fr; need[1] = 1;
    }
    const F off = decayOff, tmb = tMaBg;
    for (size_t o = 2; o < P; ++o) { F s = mp[o] + tmb; s += ek[o]; s += off; exv[o] = s; }
    F mx = -INFINITY;
    {
      // 8 running maxima (max is exact, so the order does not matter)
      F m8[8];
      for (int l = 0; l < 8; ++l) m8[l] = -INFINITY;
      size_t o = 2;
      for (; o + 8 <= P; o += 8)
        for (int l = 0; l < 8; ++l) m8[l] = m8[l] > exv[o + l] ? m8[l] : exv[o + l];
      for (; o < P; ++o) mx = mx > exv[o] ? mx : exv[o];
      for (int l = 0; l < 8; ++l) mx = mx > m8[l] ? mx : m8[l];
    }
    if (mx > bg) {
      size_t o = 2;
      while (exv[o] != mx) ++o;
      bg = mx; bgFrom = rows[o];
    }
    // match rows and the bound test
    const size_t hp = (size_t)(ap % (long long)L);
    auto hrow = [&](size_t back) { return &H[(hp >= back ? hp - back : hp + L - back) * HP]; };
    const F *hD = hrow(0);
    // (one row per insertion, as many as -i: hI and rK are sized in Init)
    for (size_t k = 1; k <= maxIns; ++k) hI[k] = hrow(k);
    const F apf = (F)(ap - epoch), dcf = (F)dc;
    {
      F *__restrict mc = Mc.data();
      int *__restrict nd = need.data();
      const F *__restrict fk = frK.data();
      const F *__restrict ri = rI.data();
      const F *__restrict rd = rD.data();
      const F *__restrict tz = t0.data();
      const F tbm = tBgMa, tmm = tMaMa, tim = tInMa, tdm = tDeMa;
      const F eps = 32 * FLT_EPSILON;
      const F *__restrict bqr = bq;
      const F *__restrict esr = es;
      const F *__restrict hd = hD;
      F *__restrict limv = ex.data(); // (ex reused as scratch)
      F *__restrict stv = stay.data();
      for (size_t o = 2; o < P; ++o) {
        F z = bqr[o - 1] + fk[o];
        F fN = z + tbm;
        F f = fN + esr[o];
        F sN = mp[o] + tmm;
        F s = sN + esr[o];
        mc[o] = s > f ? s : f;
        stv[o] = s > f ? 1.0f : 0.0f;
        limv[o] = fN > sN ? fN : sN;
      }
      for (size_t o = 2; o < P; ++o) {
        F lim = limv[o];
        F drift = (apf - tz[o]) * dcf;
        F bI = hd[o] + (ri[o] + drift) + tim;
        F bD = hd[o] + (rd[o] + 2 * drift) + tdm;
        F bb = bI > bD ? bI : bD;
        F al = lim < 0 ? -lim : lim;
        F ai = ri[o] < 0 ? -ri[o] : ri[o], ad = rd[o] < 0 ? -rd[o] : rd[o];
        F mar = eps * (al + ai + ad + 2 * drift + 1);
        nd[o] = bb >= lim - mar ? 1 : 0;
      }
    }
    // exact indel exits where needed
    const double *r1 = SRow(ap);
    const size_t sh = (size_t)(ap % (long long)D); // row of ap
    auto sback = [&](size_t back) { return &S[(sh >= back ? sh - back : sh + D - back) * Q]; };
    for (size_t k = 1; k <= x->maxDeletions; ++k) rK[k] = sback(k);
    for (size_t o = 2; o < P; ++o) {
      if (!need[o]) continue;
      const size_t nIns = std::min(maxIns, o - 1), nDel = std::min((size_t)x->maxDeletions, o - 1);
      const size_t r = (size_t)rows[o];
      const F e = es[o];
      F best = Mc[o];
      int bf = stay[o] != 0 ? (int)r : 0;
      double ri = -1e300, rd = -1e300;
      const double *rO1 = sback(o);
      const double oMa = (double)(tMaMa * (F)(int)o);
      for (size_t k = 1; k <= nIns; ++k) {
        const F par = hI[k][o];
        double rel = tauI[k] + oMa + (r1[o + k] - rO1[o + k]);
        F v = (F)((double)par + rel);
        F exv2 = v + tInMa + e;
        if (exv2 > best) { best = exv2; bf = (int)(r + k); }
        ri = std::max(ri, (double)v - par + (double)k * beta);
      }
      const F parD = hD[o];
      for (size_t k = 1; k <= nDel; ++k) {
        const double *rk1 = rK[k];
        double rel = tauD[k] + oMa + (rk1[o - k] - rO1[o - k]) + (r1[2 * o - k] - rk1[2 * o - k]);
        F v = (F)((double)parD + rel);
        F exv2 = v + tDeMa + e;
        if (exv2 > best) { best = exv2; bf = (int)(r + nIns + k); }
        rd = std::max(rd, (double)v - parD);
      }
      Mc[o] = best; from[o] = bf;
      // relative parts rounded up so that the bound stays an upper bound
      rI[o] = std::nextafter((F)ri, INFINITY);
      rD[o] = std::nextafter((F)rd, INFINITY);
      t0[o] = apf;
    }
    // store
    const size_t ha = (size_t)(a % (long long)L);
    for (size_t o = 1; o < P; ++o) {
      ct[o] = need[o] ? from[o] : (stay[o] != 0 ? rows[o] : 0);
      size_t w = ha + o; if (w >= L) w -= L;
      H[w * HP + o] = Mc[o];
      history[o * stride + cur] = Mc[o];
    }
    ct[0] = bgFrom;
    history[cur] = bg;
    x->ScoreColumn(cur)[0] = bg;
    PutBg(a, bg);
    Mp.swap(Mc);
    last = a;
  }
  // The match rows of the matrix's last column, so that the full kernel can
  // go on (after UModel::ReanchorIndelCells for its indel rows).
  void Finish() {
    float *c = x->ScoreColumn(x->previousColumnIndex);
    for (size_t o = 1; o < P; ++o) c[rows[o]] = Mp[o];
  }
};

#endif /* SparseWalk_hpp */
