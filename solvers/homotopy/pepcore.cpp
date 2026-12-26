// pepcore: batched Levenberg-Marquardt / Gauss-Newton engine for PEP(s,p,q) systems.
//
//   * residual + exact analytic Jacobian by adjoint ("context") accumulation over the
//     rooted-tree DAG, equations in free-tree energy form (see pep_tables.py);
//   * 8 independent problems per AVX-512 vector, lanes refilled as they finish;
//   * the same templated code runs in double, 8 x double and __float128.
//
// Unknown vector x: strictly lower triangle of A by rows, then b  (arena/polisher.py order).
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <immintrin.h>
#include <mutex>
#include <thread>
#include <vector>

#define EXPORT extern "C" __declspec(dllexport)

typedef double v8 __attribute__((vector_size(64)));
typedef __float128 quad;

static const int SMAX = 14;
static const int NVMAX = SMAX * (SMAX + 1) / 2;

// ---------------------------------------------------------------- scalar traits
static inline v8 splat(double a) { return (v8)_mm512_set1_pd(a); }
template <class T> struct Tr;
template <> struct Tr<double> {
  static inline double c(double a) { return a; }
  static inline double sqrt(double a) { return std::sqrt(a); }
  static inline double pivot(double a) { return a > 1e-300 ? a : 1e-300; }
  static inline double csign(double a, double b) { return std::copysign(a, b); }
};
template <> struct Tr<v8> {
  static inline v8 c(double a) { return splat(a); }
  static inline v8 sqrt(v8 a) { return (v8)_mm512_sqrt_pd((__m512d)a); }
  static inline v8 pivot(v8 a) { return (v8)_mm512_max_pd((__m512d)a, _mm512_set1_pd(1e-300)); }
  static inline v8 csign(v8 a, v8 b) {
    const __m512i m = _mm512_set1_epi64((long long)0x8000000000000000ull);
    return (v8)_mm512_castsi512_pd(_mm512_or_si512(_mm512_andnot_si512(m, _mm512_castpd_si512((__m512d)a)),
                                                   _mm512_and_si512(m, _mm512_castpd_si512((__m512d)b))));
  }
};
template <> struct Tr<quad> {
  static inline quad c(double a) { return (quad)a; }
  static inline quad sqrt(quad a) {
    if (a <= 0) return 0;
    quad y = std::sqrt((double)a);
    for (int i = 0; i < 3; i++) y = (y + a / y) * (quad)0.5;
    return y;
  }
  static inline quad pivot(quad a) { return a > (quad)1e-300 ? a : (quad)1e-300; }
  static inline quad csign(quad a, quad b) { return b < 0 ? (a > 0 ? -a : a) : (a < 0 ? -a : a); }
};

template <class T> struct Buf {
  T *p = nullptr;
  size_t n = 0;
  void alloc(size_t k) {
    n = k;
    p = (T *)_mm_malloc(k * sizeof(T) + 64, 64);
    std::memset((void *)p, 0, k * sizeof(T));
  }
  ~Buf() { if (p) _mm_free(p); }
  T &operator[](size_t i) { return p[i]; }
};

// ---------------------------------------------------------------- equation tables
struct Tab {
  int nt, nc, m;
  std::vector<int> rest, child, cpar, ctree, cneed, pair_off, pctx, psig, eq_off, foff, fidx;
  std::vector<double> pmul, tnum, tden, cnum, cden, rowscale;
  std::vector<char> needA, stored;
  std::vector<int> slot;
  int nslot;
};
static std::vector<Tab *> g_tabs;

EXPORT int pep_make_tables(int nt, int nc, int m, const int *rest, const int *child, const int *cpar,
                           const int *ctree, const int *cneed, const int *pair_off, const int *pctx,
                           const int *psig, const double *pmul, const int *eq_off, const int *foff,
                           const int *fidx, const double *tnum, const double *tden, const double *cnum,
                           const double *cden, const double *rowscale) {
  Tab *t = new Tab;
  t->nt = nt; t->nc = nc; t->m = m;
  t->rest.assign(rest, rest + nt);
  t->child.assign(child, child + nt);
  t->cpar.assign(cpar, cpar + nc);
  t->ctree.assign(ctree, ctree + nc);
  t->cneed.assign(cneed, cneed + nc);
  t->pair_off.assign(pair_off, pair_off + nt + 1);
  int np = pair_off[nt];
  t->pctx.assign(pctx, pctx + np);
  t->psig.assign(psig, psig + np);
  t->pmul.assign(pmul, pmul + np);
  t->eq_off.assign(eq_off, eq_off + m + 1);
  int nterm = eq_off[m];
  t->foff.assign(foff, foff + nterm + 1);
  t->fidx.assign(fidx, fidx + foff[nterm]);
  t->tnum.assign(tnum, tnum + nterm);
  t->tden.assign(tden, tden + nterm);
  t->cnum.assign(cnum, cnum + m);
  t->cden.assign(cden, cden + m);
  t->rowscale.assign(rowscale, rowscale + m);
  t->needA.assign(nt, 0);
  for (int i = 1; i < nt; i++) t->needA[child[i]] = 1;
  std::vector<int> uses(nt, 0);
  for (int k = 0; k < foff[nterm]; k++) uses[fidx[k]]++;
  t->slot.assign(nt, -1);
  t->nslot = 0;
  for (int i = 0; i < nt; i++)
    if (uses[i] > 1) t->slot[i] = t->nslot++;
  g_tabs.push_back(t);
  return (int)g_tabs.size() - 1;
}

// optional structural equations / linear constraints appended below the PEP rows
struct Extra {
  double wD1 = 0;                       // sum_i b_i a_ij = b_j (1 - c_j)
  int kap = 0;                          // 1: kappa-modified D(1)/C(2), kappa = c_2 / (2 (1 - c_2)):
                                        //    A c = c^2/2 - kappa c(1-c),  b^T A = b^T((1-c) + kappa (1-2c)),
                                        //    both multiplied by 2(1-c_2) to stay polynomial
  double wC[5][SMAX] = {{0}};           // wC[k][i]: sum_j a_ij c_j^{k-1} = c_i^k / k   (k=2..4)
  int nlin = 0;                         // nlin rows  K x = r   (r may differ per start)
  std::vector<double> K;                // nlin x n
  std::vector<int> fixed;               // variables kept at their starting value
  int rows(int s) const {
    int r = nlin;
    if (wD1 != 0) r += s;
    for (int k = 2; k <= 4; k++)
      for (int i = 0; i < s; i++) if (wC[k][i] != 0) r++;
    return r;
  }
};

template <class T> struct Work {
  Buf<T> phi, aphi, mu, lam, u, du, F, J, H, L, g, dx;
  int M, n, s;
  void init(const Tab &tb, int s_, int M_) {
    s = s_; n = s * (s + 1) / 2; M = M_;
    phi.alloc((size_t)tb.nt * SMAX); aphi.alloc((size_t)tb.nt * SMAX);
    mu.alloc((size_t)tb.nc * SMAX); lam.alloc((size_t)tb.nc * SMAX);
    u.alloc(tb.nt); du.alloc((size_t)(tb.nslot + 1) * n);
    F.alloc(M); J.alloc((size_t)M * n);
    H.alloc((size_t)n * n); L.alloc((size_t)n * n);
    g.alloc(n); dx.alloc(n);
  }
};

template <class T>
static void add_tree_grad(const Tab &tb, int s, int nA, int t, T gw, Work<T> &w, T *g) {
  for (int k = tb.pair_off[t]; k < tb.pair_off[t + 1]; k++) {
    const T *mu = &w.mu[(size_t)tb.pctx[k] * SMAX];
    const T *ph = &w.phi[(size_t)tb.psig[k] * SMAX];
    T f = gw * Tr<T>::c(tb.pmul[k]);
    int pos = 0;
    if (tb.psig[k] == 0) {
      for (int i = 1; i < s; i++) {
        T a = f * mu[i];
        for (int j = 0; j < i; j++) g[pos + j] += a;
        pos += i;
      }
    } else {
      for (int i = 1; i < s; i++) {
        T a = f * mu[i];
        for (int j = 0; j < i; j++) g[pos + j] += a * ph[j];
        pos += i;
      }
    }
  }
  const T *ph = &w.phi[(size_t)t * SMAX];
  for (int i = 0; i < s; i++) g[nA + i] += gw * ph[i];
}

// J is column-major: J[col*M + row]. rlin: right-hand sides of the linear constraints.
template <class T>
static void evalFJ(const Tab &tb, const Extra &ex, int s, const T *x, const T *rlin, Work<T> &w, bool wantJ) {
  const int nA = s * (s - 1) / 2, n = nA + s, M = w.M;
  const T zero = Tr<T>::c(0.0), one = Tr<T>::c(1.0);
  const T *row[SMAX];
  for (int i = 1, pos = 0; i < s; pos += i, i++) row[i] = x + pos;
  const T *b = x + nA;
  for (int t = 0; t < tb.nt; t++) {
    T *ph = &w.phi[(size_t)t * SMAX];
    if (t == 0) for (int i = 0; i < s; i++) ph[i] = one;
    else {
      const T *p1 = &w.phi[(size_t)tb.rest[t] * SMAX], *p2 = &w.aphi[(size_t)tb.child[t] * SMAX];
      for (int i = 0; i < s; i++) ph[i] = p1[i] * p2[i];
    }
    if (tb.needA[t]) {
      T *ap = &w.aphi[(size_t)t * SMAX];
      ap[0] = zero;
      for (int i = 1; i < s; i++) {
        T acc = zero;
        for (int j = 0; j < i; j++) acc += row[i][j] * ph[j];
        ap[i] = acc;
      }
    }
    T acc = zero;
    for (int i = 0; i < s; i++) acc += b[i] * ph[i];
    w.u[t] = acc;
  }
  if (wantJ) {
    for (int c = 0; c < tb.nc; c++) {
      const T *base = tb.cpar[c] < 0 ? b : &w.lam[(size_t)tb.cpar[c] * SMAX];
      const T *ph = &w.phi[(size_t)tb.ctree[c] * SMAX];
      T *mu = &w.mu[(size_t)c * SMAX];
      for (int i = 0; i < s; i++) mu[i] = base[i] * ph[i];
      if (tb.cneed[c]) {
        T *la = &w.lam[(size_t)c * SMAX];
        for (int j = 0; j < s; j++) la[j] = zero;
        for (int i = 1; i < s; i++)
          for (int j = 0; j < i; j++) la[j] += row[i][j] * mu[i];
      }
    }
    for (int t = 0; t < tb.nt; t++)
      if (tb.slot[t] >= 0) {
        T *d = &w.du[(size_t)tb.slot[t] * n];
        for (int k = 0; k < n; k++) d[k] = zero;
        add_tree_grad(tb, s, nA, t, one, w, d);
      }
  }
  T gbuf[NVMAX];
  int r = 0;
  auto flush = [&](int rr) { for (int k = 0; k < n; k++) w.J[(size_t)k * M + rr] = gbuf[k]; };
  auto clear = [&]() { for (int k = 0; k < n; k++) gbuf[k] = zero; };
  for (int e = 0; e < tb.m; e++, r++) {
    T sc = Tr<T>::c(tb.rowscale[e]);
    T val = Tr<T>::c(tb.cnum[e]) / Tr<T>::c(tb.cden[e]) * sc;
    if (wantJ) clear();
    for (int k = tb.eq_off[e]; k < tb.eq_off[e + 1]; k++) {
      T cf = Tr<T>::c(tb.tnum[k]) / Tr<T>::c(tb.tden[k]) * sc;
      T pr = cf;
      for (int f = tb.foff[k]; f < tb.foff[k + 1]; f++) pr = pr * w.u[tb.fidx[f]];
      val += pr;
      if (wantJ)
        for (int f = tb.foff[k]; f < tb.foff[k + 1]; f++) {
          T gw = cf;
          for (int h = tb.foff[k]; h < tb.foff[k + 1]; h++) if (h != f) gw = gw * w.u[tb.fidx[h]];
          int t = tb.fidx[f];
          if (tb.slot[t] >= 0) {
            const T *d = &w.du[(size_t)tb.slot[t] * n];
            for (int q = 0; q < n; q++) gbuf[q] += gw * d[q];
          } else add_tree_grad(tb, s, nA, t, gw, w, gbuf);
        }
    }
    w.F[r] = val;
    if (wantJ) flush(r);
  }
  const T *c = &w.aphi[0];  // Aphi of the single-node tree = c
  if (ex.wD1 != 0 && ex.kap) {
    const T wt = Tr<T>::c(ex.wD1), two = Tr<T>::c(2.0), t2 = c[1], om = two * (one - t2);
    for (int j = 0; j < s; j++, r++) {
      T d1 = b[j] * (c[j] - one), l2 = one - two * c[j];
      for (int i = j + 1; i < s; i++) d1 += b[i] * row[i][j];
      w.F[r] = wt * (om * d1 - t2 * b[j] * l2);
      if (wantJ) {
        clear();
        gbuf[nA + j] += wt * (om * (c[j] - one) - t2 * l2);
        for (int i = j + 1; i < s; i++) {
          gbuf[nA + i] += wt * om * row[i][j];
          gbuf[i * (i - 1) / 2 + j] += wt * om * b[i];
        }
        for (int k = 0; k < j; k++) gbuf[j * (j - 1) / 2 + k] += wt * two * b[j];
        gbuf[0] += wt * (-two * d1 - b[j] * l2);
        flush(r);
      }
    }
  } else if (ex.wD1 != 0) {
    T wt = Tr<T>::c(ex.wD1);
    for (int j = 0; j < s; j++, r++) {
      T v = b[j] * (c[j] - one);
      for (int i = j + 1; i < s; i++) v += b[i] * row[i][j];
      w.F[r] = wt * v;
      if (wantJ) {
        clear();
        gbuf[nA + j] += wt * (c[j] - one);
        for (int i = j + 1; i < s; i++) {
          gbuf[nA + i] += wt * row[i][j];
          gbuf[i * (i - 1) / 2 + j] += wt * b[i];
        }
        for (int k = 0; k < j; k++) gbuf[j * (j - 1) / 2 + k] += wt * b[j];
        flush(r);
      }
    }
  }
  for (int k = 2; k <= 4; k++)
    for (int i = 0; i < s; i++) {
      if (ex.wC[k][i] == 0) continue;
      T wt = Tr<T>::c(ex.wC[k][i]);
      if (k == 2 && ex.kap) {
        const T two = Tr<T>::c(2.0), t2 = c[1], om = one - t2;
        T v = -c[i] * c[i];
        for (int j = 0; j < i; j++) v += two * row[i][j] * c[j];
        const T bow = c[i] * (one - c[i]);
        w.F[r] = wt * (om * v + t2 * bow);
        if (wantJ) {
          clear();
          const T dci = -two * om * c[i] + t2 * (one - two * c[i]);
          for (int j = 0; j < i; j++) {
            gbuf[i * (i - 1) / 2 + j] += wt * (two * om * c[j] + dci);
            T a = wt * two * om * row[i][j];
            for (int l = 0; l < j; l++) gbuf[j * (j - 1) / 2 + l] += a;
          }
          gbuf[0] += wt * (bow - v);
          flush(r);
        }
        r++;
        continue;
      }
      T cp[SMAX], dp[SMAX];  // c_j^{k-1}, derivative
      for (int j = 0; j <= i; j++) {
        T pw = one, d = one;
        for (int z = 0; z < k - 1; z++) pw = pw * c[j];
        for (int z = 0; z < k - 2; z++) d = d * c[j];
        cp[j] = pw; dp[j] = d * Tr<T>::c(k - 1);
      }
      T v = -(cp[i] * c[i]) / Tr<T>::c(k);
      for (int j = 0; j < i; j++) v += row[i][j] * cp[j];
      w.F[r] = wt * v;
      if (wantJ) {
        clear();
        for (int j = 0; j < i; j++) {
          gbuf[i * (i - 1) / 2 + j] += wt * (cp[j] - cp[i]);
          T a = wt * row[i][j] * dp[j];
          for (int l = 0; l < j; l++) gbuf[j * (j - 1) / 2 + l] += a;
        }
        flush(r);
      }
      r++;
    }
  for (int l = 0; l < ex.nlin; l++, r++) {
    T v = -rlin[l];
    for (int k = 0; k < n; k++) if (ex.K[(size_t)l * n + k] != 0) v += Tr<T>::c(ex.K[(size_t)l * n + k]) * x[k];
    w.F[r] = v;
    if (wantJ) for (int k = 0; k < n; k++) w.J[(size_t)k * M + r] = Tr<T>::c(ex.K[(size_t)l * n + k]);
  }
  if (wantJ)
    for (int k : ex.fixed) for (int q = 0; q < M; q++) w.J[(size_t)k * M + q] = zero;
}

// H = J^T J (lower, row-major), g = J^T F
template <class T> static void normal_eq(Work<T> &w, T *H, T *g) {
  const int n = w.n, M = w.M;
  const T zero = Tr<T>::c(0.0);
  const T *J = &w.J[0], *F = &w.F[0];
  for (int i = 0; i < n; i += 4) {
    int ni = std::min(4, n - i);
    for (int j = 0; j <= i; j += 4) {
      int nj = std::min(4, n - j);
      if (ni == 4 && nj == 4) {
        const T *a0 = J + (size_t)i * M, *a1 = a0 + M, *a2 = a1 + M, *a3 = a2 + M;
        const T *b0 = J + (size_t)j * M, *b1 = b0 + M, *b2 = b1 + M, *b3 = b2 + M;
        T s00 = zero, s01 = zero, s02 = zero, s03 = zero, s10 = zero, s11 = zero, s12 = zero, s13 = zero;
        T s20 = zero, s21 = zero, s22 = zero, s23 = zero, s30 = zero, s31 = zero, s32 = zero, s33 = zero;
        for (int r = 0; r < M; r++) {
          T x0 = a0[r], x1 = a1[r], x2 = a2[r], x3 = a3[r];
          T y0 = b0[r], y1 = b1[r], y2 = b2[r], y3 = b3[r];
          s00 += x0 * y0; s01 += x0 * y1; s02 += x0 * y2; s03 += x0 * y3;
          s10 += x1 * y0; s11 += x1 * y1; s12 += x1 * y2; s13 += x1 * y3;
          s20 += x2 * y0; s21 += x2 * y1; s22 += x2 * y2; s23 += x2 * y3;
          s30 += x3 * y0; s31 += x3 * y1; s32 += x3 * y2; s33 += x3 * y3;
        }
        T *h0 = H + (size_t)i * n + j, *h1 = h0 + n, *h2 = h1 + n, *h3 = h2 + n;
        h0[0] = s00; h0[1] = s01; h0[2] = s02; h0[3] = s03;
        h1[0] = s10; h1[1] = s11; h1[2] = s12; h1[3] = s13;
        h2[0] = s20; h2[1] = s21; h2[2] = s22; h2[3] = s23;
        h3[0] = s30; h3[1] = s31; h3[2] = s32; h3[3] = s33;
      } else {
        for (int a = 0; a < ni; a++)
          for (int c = 0; c < nj; c++) {
            const T *p = J + (size_t)(i + a) * M, *q = J + (size_t)(j + c) * M;
            T acc = zero;
            for (int r = 0; r < M; r++) acc += p[r] * q[r];
            H[(size_t)(i + a) * n + j + c] = acc;
          }
      }
    }
    for (int a = 0; a < ni; a++) {
      const T *p = J + (size_t)(i + a) * M;
      T acc = zero;
      for (int r = 0; r < M; r++) acc += p[r] * F[r];
      g[i + a] = acc;
    }
  }
}

// solve (H + mu I) dx = -g by Cholesky (row-major lower)
template <class T> static void chol_solve(int n, const T *H, const T *g, T mu, T *L, T *dx) {
  T inv[NVMAX];
  for (int j = 0; j < n; j++) {
    T *lj = L + (size_t)j * n;
    T d = H[(size_t)j * n + j] + mu;
    for (int k = 0; k < j; k++) d -= lj[k] * lj[k];
    d = Tr<T>::sqrt(Tr<T>::pivot(d));
    lj[j] = d;
    T di = Tr<T>::c(1.0) / d;
    inv[j] = di;
    int i = j + 1;
    for (; i + 4 <= n; i += 4) {
      T *l0 = L + (size_t)i * n, *l1 = l0 + n, *l2 = l1 + n, *l3 = l2 + n;
      T a0 = H[(size_t)i * n + j], a1 = H[(size_t)(i + 1) * n + j], a2 = H[(size_t)(i + 2) * n + j],
        a3 = H[(size_t)(i + 3) * n + j];
      for (int k = 0; k < j; k++) {
        T z = lj[k];
        a0 -= l0[k] * z; a1 -= l1[k] * z; a2 -= l2[k] * z; a3 -= l3[k] * z;
      }
      l0[j] = a0 * di; l1[j] = a1 * di; l2[j] = a2 * di; l3[j] = a3 * di;
    }
    for (; i < n; i++) {
      T *l0 = L + (size_t)i * n;
      T a0 = H[(size_t)i * n + j];
      for (int k = 0; k < j; k++) a0 -= l0[k] * lj[k];
      l0[j] = a0 * di;
    }
  }
  T y[NVMAX];
  for (int i = 0; i < n; i++) {
    T a = -g[i];
    const T *li = L + (size_t)i * n;
    for (int k = 0; k < i; k++) a -= li[k] * y[k];
    y[i] = a * inv[i];
  }
  for (int i = n - 1; i >= 0; i--) {
    T a = y[i] * inv[i];
    dx[i] = a;
    const T *li = L + (size_t)i * n;
    for (int k = 0; k < i; k++) y[k] -= li[k] * a;
  }
}

// Levenberg-Marquardt step  min |J dx + F|^2 + mu |dx|^2  by Householder QR of [J; sqrt(mu) I].
// Normal equations lose every direction with sigma < 1e-8 sigma_max; order-8 solution sets
// routinely have sigma_min ~ 1e-7, so the orthogonal factorisation is essential there.
// J: column-major M x n;  W: work (M+n) x (n+1)
template <class T> static void qr_solve(int M, int n, const T *J, const T *F, T smu, T *W, T *dx) {
  const T zero = Tr<T>::c(0.0);
  const int ld = M + n;
  for (int j = 0; j < n; j++) {
    T *c = W + (size_t)j * ld;
    const T *a = J + (size_t)j * M;
    for (int r = 0; r < M; r++) c[r] = a[r];
    for (int r = M; r < ld; r++) c[r] = zero;
    c[M + j] = smu;
  }
  T *rhs = W + (size_t)n * ld;
  for (int r = 0; r < M; r++) rhs[r] = -F[r];
  for (int r = M; r < ld; r++) rhs[r] = zero;
  T diag[NVMAX];
  for (int k = 0; k < n; k++) {
    T *v = W + (size_t)k * ld + k;  // active rows k .. M+k
    const int len = M + 1;
    T sg = zero;
    for (int r = 0; r < len; r++) sg += v[r] * v[r];
    T nr = Tr<T>::sqrt(Tr<T>::pivot(sg));
    T al = -Tr<T>::csign(nr, v[0]);
    T be = Tr<T>::c(1.0) / Tr<T>::pivot(sg - v[0] * al);
    v[0] = v[0] - al;
    diag[k] = al;
    int j = k + 1;
    for (; j + 4 <= n + 1; j += 4) {
      T *c0 = W + (size_t)j * ld + k, *c1 = c0 + ld, *c2 = c1 + ld, *c3 = c2 + ld;
      T t0 = zero, t1 = zero, t2 = zero, t3 = zero;
      for (int r = 0; r < len; r++) { T z = v[r]; t0 += z * c0[r]; t1 += z * c1[r]; t2 += z * c2[r]; t3 += z * c3[r]; }
      t0 = t0 * be; t1 = t1 * be; t2 = t2 * be; t3 = t3 * be;
      for (int r = 0; r < len; r++) { T z = v[r]; c0[r] -= t0 * z; c1[r] -= t1 * z; c2[r] -= t2 * z; c3[r] -= t3 * z; }
    }
    for (; j < n + 1; j++) {
      T *c0 = W + (size_t)j * ld + k;
      T t0 = zero;
      for (int r = 0; r < len; r++) t0 += v[r] * c0[r];
      t0 = t0 * be;
      for (int r = 0; r < len; r++) c0[r] -= t0 * v[r];
    }
  }
  for (int i = n - 1; i >= 0; i--) {
    T a = rhs[i] / diag[i];
    dx[i] = a;
    const T *c = W + (size_t)i * ld;
    for (int r = 0; r < i; r++) rhs[r] -= c[r] * a;
  }
}

// ---------------------------------------------------------------- RNG
struct Rng {
  uint64_t s[2];
  static uint64_t mix(uint64_t z) {
    z += 0x9e3779b97f4a7c15ull; z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebull; return z ^ (z >> 31);
  }
  Rng(uint64_t a, uint64_t b) { s[0] = mix(a ^ mix(b)); s[1] = mix(s[0] + b); }
  uint64_t next() {
    uint64_t a = s[0], b = s[1]; s[0] = b; a ^= a << 23; s[1] = a ^ b ^ (a >> 18) ^ (b >> 5); return s[1] + b;
  }
  double u() { return (next() >> 11) * 0x1.0p-53; }
  double nrm() { double a = u() + 1e-300, b = u(); return std::sqrt(-2 * std::log(a)) * std::cos(6.283185307179586 * b); }
};

struct Opts {
  int maxit, stall_every, nthreads;
  double tol;         // stop when max|F| < tol
  double stall_ratio; // abort when cost(now) > ratio * cost(stall_every iterations ago)
  double xmax;        // abort when max|x| exceeds this
  double mu0;         // initial damping relative to max diag(H)
  int qr;             // 1: Householder QR steps, 0: normal equations + Cholesky
};

// Source of starting points: explicit list or random generator
struct Gen {
  const double *x0 = nullptr;  // nstart x n
  const double *rl = nullptr;  // nstart x nlin (rhs of linear constraints)
  uint64_t seed = 0;
  double sigA = 1.0, sigB = 0.3, cspread = 1.0;
  int cs1 = 0;                 // force c_s = 1 at the start
  int sorted = 0;
  void get(long long id, int s, int n, double *x) const {
    if (x0) { std::memcpy(x, x0 + id * n, n * sizeof(double)); return; }
    Rng g(seed, (uint64_t)id);
    double c[SMAX];
    c[0] = 0;
    for (int i = 1; i < s; i++) c[i] = g.u() * cspread;
    if (sorted) std::sort(c + 1, c + s);
    if (cs1) c[s - 1] = 1.0;
    int k = 0;
    for (int i = 1; i < s; i++) {
      double sum = 0, tmp[SMAX];
      for (int j = 0; j < i; j++) { tmp[j] = sigA * g.nrm(); sum += tmp[j]; }
      double corr = (c[i] - sum) / i;
      for (int j = 0; j < i; j++) x[k++] = tmp[j] + corr;
    }
    double sum = 0, tmp[SMAX];
    for (int i = 0; i < s; i++) { tmp[i] = sigB * g.nrm(); sum += tmp[i]; }
    for (int i = 0; i < s; i++) x[k++] = tmp[i] + (1.0 - sum) / s;
  }
};

struct Sink {
  bool keep_all;  // results indexed by start id, otherwise only converged ones appended
  long long cap;
  double *x, *maxF, *cost;
  long long *ids;
  int *iters, *status;
  std::atomic<long long> nout{0}, nconv{0}, totit{0};
};

static void worker(const Tab &tb, const Extra &ex, int s, const Gen &gen, long long nstart, const Opts &op,
                   std::atomic<long long> &ctr, Sink &sk) {
  const int n = s * (s + 1) / 2, M = tb.m + ex.rows(s), W = 8;
  Work<v8> w;
  w.init(tb, s, M);
  Buf<v8> xc, xt, Hc, gc, rl, Jc, Fc, Wq;
  xc.alloc(n); xt.alloc(n); Hc.alloc((size_t)n * n); gc.alloc(n); rl.alloc(ex.nlin + 1);
  if (op.qr) { Jc.alloc((size_t)M * n); Fc.alloc(M); Wq.alloc((size_t)(M + n) * (n + 1)); }
  alignas(64) double cost[W], mu[W], nu[W], ck[W], costn[W], maxf[W], dq[W];
  long long id[W];
  int it[W];
  bool fresh[W], live[W];
  double x0[NVMAX];
  auto load = [&](int l) {
    long long k = ctr.fetch_add(1);
    if (k >= nstart) { live[l] = false; id[l] = -1; for (int i = 0; i < n; i++) ((double *)&xt[i])[l] = 0.1; fresh[l] = false; return; }
    id[l] = k; live[l] = true; fresh[l] = true; it[l] = 0; nu[l] = 2; mu[l] = 1; cost[l] = 1e300; ck[l] = 1e300;
    gen.get(k, s, n, x0);
    for (int i = 0; i < n; i++) ((double *)&xt[i])[l] = x0[i];
    for (int i = 0; i < ex.nlin; i++) ((double *)&rl[i])[l] = gen.rl ? gen.rl[k * ex.nlin + i] : 0.0;
  };
  for (int l = 0; l < W; l++) { dq[l] = 0; mu[l] = 1; load(l); }
  while (true) {
    bool any = false;
    for (int l = 0; l < W; l++) any |= live[l];
    if (!any) break;
    evalFJ<v8>(tb, ex, s, &xt[0], &rl[0], w, true);
    v8 cv = splat(0), mf = splat(0);
    for (int r = 0; r < M; r++) {
      cv += w.F[r] * w.F[r];
      mf = (v8)_mm512_max_pd((__m512d)mf, _mm512_abs_pd((__m512d)w.F[r]));
    }
    _mm512_store_pd(costn, (__m512d)(cv * splat(0.5)));
    _mm512_store_pd(maxf, (__m512d)mf);
    if (op.qr) {
      for (int i = 0; i < n; i++) {
        const v8 *c = &w.J[(size_t)i * M];
        v8 a = splat(0), d = splat(0);
        for (int r = 0; r < M; r++) { a += c[r] * w.F[r]; d += c[r] * c[r]; }
        w.g[i] = a; w.H[(size_t)i * n + i] = d;
      }
    } else normal_eq(w, &w.H[0], &w.g[0]);
    __mmask8 acc = 0;
    for (int l = 0; l < W; l++) {
      if (!live[l]) continue;
      bool ok = std::isfinite(costn[l]) && (fresh[l] || costn[l] < cost[l]);
      if (ok) acc |= (__mmask8)(1 << l);
    }
    for (int i = 0; i < n; i++) {
      xc[i] = (v8)_mm512_mask_blend_pd(acc, (__m512d)xc[i], (__m512d)xt[i]);
      gc[i] = (v8)_mm512_mask_blend_pd(acc, (__m512d)gc[i], (__m512d)w.g[i]);
      v8 *a = &Hc[(size_t)i * n], *b = &w.H[(size_t)i * n];
      for (int j = op.qr ? i : 0; j <= i; j++) a[j] = (v8)_mm512_mask_blend_pd(acc, (__m512d)a[j], (__m512d)b[j]);
    }
    if (op.qr && acc) {
      v8 *a = &Jc[0]; const v8 *b = &w.J[0];
      for (size_t k = 0; k < (size_t)M * n; k++) a[k] = (v8)_mm512_mask_blend_pd(acc, (__m512d)a[k], (__m512d)b[k]);
      for (int r = 0; r < M; r++) Fc[r] = (v8)_mm512_mask_blend_pd(acc, (__m512d)Fc[r], (__m512d)w.F[r]);
    }
    for (int l = 0; l < W; l++) {
      if (!live[l]) continue;
      it[l]++;
      int status = 0;  // 1 converged, 2 stalled, 3 maxit, 4 diverged
      if (acc & (1 << l)) {
        if (fresh[l]) {
          double dm = 0;
          for (int i = 0; i < n; i++) dm = std::max(dm, ((double *)&Hc[(size_t)i * n + i])[l]);
          mu[l] = op.mu0 * dm; nu[l] = 2; fresh[l] = false; ck[l] = costn[l];
        } else {
          double rho = (cost[l] - costn[l]) / std::max(dq[l], 1e-300);
          double z = 2 * rho - 1;
          mu[l] *= std::max(1.0 / 3.0, 1 - z * z * z);
          nu[l] = 2;
        }
        cost[l] = costn[l];
        if (maxf[l] < op.tol) status = 1;
      } else {
        if (fresh[l]) status = 4;
        mu[l] *= nu[l]; nu[l] *= 2;
        if (mu[l] > 1e25) status = 2;
      }
      if (!status && it[l] >= op.maxit) status = 3;
      if (!status && it[l] % op.stall_every == 0) {
        if (cost[l] > op.stall_ratio * ck[l]) status = 2;
        ck[l] = cost[l];
        double xm = 0;
        for (int i = 0; i < n; i++) xm = std::max(xm, std::fabs(((double *)&xc[i])[l]));
        if (xm > op.xmax) status = 4;
      }
      if (status) {
        sk.totit += it[l];
        if (status == 1) sk.nconv++;
        long long pos = -1;
        if (sk.keep_all) pos = id[l];
        else if (status == 1) { pos = sk.nout.fetch_add(1); if (pos >= sk.cap) pos = -1; }
        if (pos >= 0) {
          for (int i = 0; i < n; i++) sk.x[pos * n + i] = ((double *)&xc[i])[l];
          sk.maxF[pos] = maxf[l]; sk.cost[pos] = cost[l]; sk.iters[pos] = it[l]; sk.status[pos] = status;
          if (sk.ids) sk.ids[pos] = id[l];
        }
        load(l);
      }
    }
    v8 muv = (v8)_mm512_load_pd(mu);
    if (op.qr) qr_solve<v8>(M, n, &Jc[0], &Fc[0], Tr<v8>::sqrt(muv), &Wq[0], &w.dx[0]);
    else chol_solve(n, &Hc[0], &gc[0], muv, &w.L[0], &w.dx[0]);
    v8 pr = splat(0);
    for (int i = 0; i < n; i++) pr += w.dx[i] * (muv * w.dx[i] - gc[i]);
    _mm512_store_pd(dq, (__m512d)(pr * splat(0.5)));
    __mmask8 stepm = 0;
    for (int l = 0; l < W; l++) if (live[l] && !fresh[l]) stepm |= (__mmask8)(1 << l);
    for (int i = 0; i < n; i++)
      xt[i] = (v8)_mm512_mask_blend_pd(stepm, (__m512d)xt[i], (__m512d)(xc[i] + w.dx[i]));
  }
}

static Extra make_extra(int s, double wD1, int kap, const double *wC, int nlin, const double *K, const int *fixed) {
  Extra ex;
  int n = s * (s + 1) / 2;
  ex.wD1 = wD1;
  ex.kap = kap;
  if (wC) for (int k = 2; k <= 4; k++) for (int i = 0; i < s; i++) ex.wC[k][i] = wC[(k - 2) * s + i];
  ex.nlin = nlin;
  if (nlin) ex.K.assign(K, K + (size_t)nlin * n);
  if (fixed) for (int k = 0; k < n; k++) if (fixed[k]) ex.fixed.push_back(k);
  return ex;
}

static int g_qr = 1;
EXPORT void pep_set_qr(int v) { g_qr = v; }

static void run_pool(const Tab &tb, const Extra &ex, int s, const Gen &gen, long long nstart, const Opts &op, Sink &sk) {
  std::atomic<long long> ctr{0};
  std::vector<std::thread> th;
  int nt = std::max(1, (int)std::min<long long>(op.nthreads, (nstart + 7) / 8));
  for (int t = 0; t < nt; t++) th.emplace_back([&]() { worker(tb, ex, s, gen, nstart, op, ctr, sk); });
  for (auto &t : th) t.join();
}

// solve from explicit starting points; outputs are indexed by start
EXPORT long long pep_solve(int tab, int s, long long nstart, const double *x0, double wD1, int kap, const double *wC,
                           int nlin, const double *K, const double *rl, const int *fixed, int maxit,
                           int stall_every, double stall_ratio, double tol, double xmax, double mu0,
                           int nthreads, double *x, double *maxF, double *cost, int *iters, int *status) {
  Extra ex = make_extra(s, wD1, kap, wC, nlin, K, fixed);
  Gen gen; gen.x0 = x0; gen.rl = rl;
  Opts op{maxit, stall_every, nthreads, tol, stall_ratio, xmax, mu0, g_qr};
  Sink sk; sk.keep_all = true; sk.cap = nstart; sk.x = x; sk.maxF = maxF; sk.cost = cost; sk.ids = nullptr;
  sk.iters = iters; sk.status = status;
  run_pool(*g_tabs[tab], ex, s, gen, nstart, op, sk);
  return sk.nconv;
}

// random multistart; only converged points are returned (up to cap). stats: [nconv, total iterations]
EXPORT long long pep_random(int tab, int s, long long nstart, uint64_t seed, double sigA, double sigB,
                            double cspread, int cs1, int sorted, double wD1, int kap, const double *wC, int nlin,
                            const double *K, const double *rl_one, const int *fixed, int maxit, int stall_every,
                            double stall_ratio, double tol, double xmax, double mu0, int nthreads, long long cap,
                            double *x, double *maxF, double *cost, long long *ids, int *iters, int *status,
                            long long *stats) {
  Extra ex = make_extra(s, wD1, kap, wC, nlin, K, fixed);
  Gen gen; gen.seed = seed; gen.sigA = sigA; gen.sigB = sigB; gen.cspread = cspread; gen.cs1 = cs1; gen.sorted = sorted;
  std::vector<double> rl;
  if (nlin && rl_one) {  // same rhs for every start: fold into a per-start table lazily
    rl.resize((size_t)nstart * nlin);
    for (long long k = 0; k < nstart; k++) std::memcpy(&rl[k * nlin], rl_one, nlin * sizeof(double));
    gen.rl = rl.data();
  }
  Opts op{maxit, stall_every, nthreads, tol, stall_ratio, xmax, mu0, g_qr};
  Sink sk; sk.keep_all = false; sk.cap = cap; sk.x = x; sk.maxF = maxF; sk.cost = cost; sk.ids = ids;
  sk.iters = iters; sk.status = status;
  run_pool(*g_tabs[tab], ex, s, gen, nstart, op, sk);
  stats[0] = sk.nconv; stats[1] = sk.totit;
  return std::min<long long>(sk.nout, cap);
}

// residual and row-major Jacobian in double for analysis
EXPORT int pep_eval(int tab, int s, const double *x, double wD1, int kap, const double *wC, int nlin, const double *K,
                    const double *rl, const int *fixed, double *F, double *J) {
  const Tab &tb = *g_tabs[tab];
  Extra ex = make_extra(s, wD1, kap, wC, nlin, K, fixed);
  int n = s * (s + 1) / 2, M = tb.m + ex.rows(s);
  Work<double> w;
  w.init(tb, s, M);
  evalFJ<double>(tb, ex, s, x, rl, w, J != nullptr);
  for (int r = 0; r < M; r++) F[r] = w.F[r];
  if (J) for (int r = 0; r < M; r++) for (int k = 0; k < n; k++) J[(size_t)r * n + k] = w.J[(size_t)k * M + r];
  return M;
}

// __float128 Gauss-Newton polish by QR; x given / returned as double-double (hi, lo).
// Every step also tries 2*dx, which restores fast convergence at double roots.
EXPORT int pep_polish_quad(int tab, int s, double *xhi, double *xlo, double wD1, int kap, const double *wC, int nlin,
                           const double *K, const double *rl, const int *fixed, int maxit, double tol, double floor, double *hist) {
  const Tab &tb = *g_tabs[tab];
  Extra ex = make_extra(s, wD1, kap, wC, nlin, K, fixed);
  int n = s * (s + 1) / 2, M = tb.m + ex.rows(s);
  Work<quad> w;
  w.init(tb, s, M);
  Buf<quad> Wq;
  Wq.alloc((size_t)(M + n) * (n + 1));
  std::vector<quad> x(n), r(nlin + 1), xb(n), dx(n), F1(M), y(n);
  for (int k = 0; k < n; k++) x[k] = (quad)xhi[k] + (quad)xlo[k];
  for (int k = 0; k < nlin; k++) r[k] = rl ? rl[k] : 0;
  auto norms = [&](quad &mf, quad &c2) {
    mf = 0; c2 = 0;
    for (int q = 0; q < M; q++) { quad a = w.F[q] < 0 ? -w.F[q] : w.F[q]; if (a > mf) mf = a; c2 += a * a; }
  };
  double best = 1e300;
  int it = 0;
  for (; it < maxit; it++) {
    evalFJ<quad>(tb, ex, s, x.data(), r.data(), w, true);
    quad mf, c2;
    norms(mf, c2);
    double m = (double)mf;
    if (hist) hist[it] = m;
    if (m < best) { best = m; xb = x; }
    if (m < tol || !(m < 1e6)) break;
    quad dm = 0;
    for (int k = 0; k < n; k++) {
      quad a = 0;
      for (int q = 0; q < M; q++) a += w.J[(size_t)k * M + q] * w.J[(size_t)k * M + q];
      if (a > dm) dm = a;
    }
    // damping ~ |F|^2 far below sigma_min^2 of a regular root, and floor*sigma_max^2 for the kernel
    quad mu = dm * (quad)floor + c2 * (quad)1e-4;
    qr_solve<quad>(M, n, &w.J[0], &w.F[0], Tr<quad>::sqrt(mu), &Wq[0], dx.data());
    // choose the best of full, double and shortened steps
    quad cb = -1;
    double sb = 1;
    for (double sc : {1.0, 2.0, 0.5, 0.1}) {
      if (sc < 1.0 && cb >= 0 && cb < c2) break;
      for (int k = 0; k < n; k++) y[k] = x[k] + (quad)sc * dx[k];
      evalFJ<quad>(tb, ex, s, y.data(), r.data(), w, false);
      quad m1, c1;
      norms(m1, c1);
      if (c1 == c1 && (cb < 0 || c1 < cb)) { cb = c1; sb = sc; }
    }
    for (int k = 0; k < n; k++) x[k] += (quad)sb * dx[k];
  }
  for (int k = 0; k < n; k++) { xhi[k] = (double)xb[k]; xlo[k] = (double)(xb[k] - (quad)xhi[k]); }
  return it;
}

// kernel timings in microseconds per 8-lane call: [evalFJ, evalF, normal_eq, chol_solve]
#include <chrono>
EXPORT void pep_bench(int tab, int s, const double *x0, int reps, double *out) {
  const Tab &tb = *g_tabs[tab];
  Extra ex;
  int n = s * (s + 1) / 2, M = tb.m;
  Work<v8> w;
  w.init(tb, s, M);
  Buf<v8> x;
  x.alloc(n);
  for (int k = 0; k < n; k++) x[k] = splat(x0[k]);
  auto now = []() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); };
  double t0 = now();
  for (int r = 0; r < reps; r++) evalFJ<v8>(tb, ex, s, &x[0], nullptr, w, true);
  double t1 = now();
  for (int r = 0; r < reps; r++) evalFJ<v8>(tb, ex, s, &x[0], nullptr, w, false);
  double t2 = now();
  for (int r = 0; r < reps; r++) normal_eq(w, &w.H[0], &w.g[0]);
  double t3 = now();
  for (int r = 0; r < reps; r++) chol_solve(n, &w.H[0], &w.g[0], splat(1e-3), &w.L[0], &w.dx[0]);
  double t4 = now();
  out[0] = (t1 - t0) / reps * 1e6; out[1] = (t2 - t1) / reps * 1e6;
  out[2] = (t3 - t2) / reps * 1e6; out[3] = (t4 - t3) / reps * 1e6;
}
