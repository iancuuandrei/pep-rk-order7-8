// Batched variable-projection / Levenberg-Marquardt campaign for one PEP(S,P,Q) (compile-time -DPS -DPP -DPQ).
//
//  * 8 independent tableaux advance in lock-step in AVX-512 lanes, one batch per OpenMP thread;
//    a lane is re-seeded as soon as it converges / stalls / diverges.
//  * VarPro: when 2(P+1) > Q every condition is linear in b, so b*(A) is recomputed exactly (regularised
//    LSQ) at every trial point and the LM step in A is the Kaufman step (Schur complement of the full GN
//    system; b carries no damping).  Full (A,b) LM is kept as an alternative arm.
//  * Stage 1: + w |x|^2 with geometric decay of w (homotopy towards clean tableaux).
//    Stage 2: w = 0, pure Gauss-Newton limit in double, then __float128 LM to ~1e-33.
//  * Every converged point is re-checked on the referee's own rows (Form R) in __float128.
#include <omp.h>
#include <unistd.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <ctime>
#include <map>
#include <mutex>
#include <numeric>

#include "pep_common.hpp"
#include "pep_module.hpp"
using namespace pep;

#ifndef PX
#define PX 0
#endif
#ifndef PI0
#define PI0 2
#endif
#ifndef PRM
#define PRM 0
#endif
constexpr int S = PS, P = PP, Q = PQ;
using EV = EvalG<V8, S, P, Q, PX, PI0, PRM>;  // PRM > 0: rank-one coupled auxiliary block of PRM stages
using PM = Param<S, PRM>;
constexpr int N = EV::N, M = EV::M, NA = EV::NA, NH_ = tri_size(N);  // search coordinates theta
constexpr int NAX = PM::NAX, NX = PM::NX;                             // tableau coordinates x
constexpr bool LIN = 2 * (P + 1) > Q;

struct Opt {
    double time = 60;
    int threads = 8;
    uint64_t seed = 1;
    std::string pool = "pool";  // pool_S_P_Q.bin (all converged x, doubles) + sol_S_P_Q.jsonl (distinct, 34 digits)
    int maxit = 250, check = 15, trials = 3, maxsave = 1000000;
    double stall = 0.6, xmax = 60, accept_maxc = 1e9;
    int vp = -1, node = -1, row = -1, geo = -1;
    double w0 = -1, wt = 0, hop = 0, hopsig = 0, wx = 0;
    int marq = 0, pk = 0, pm = 0, it2 = 80;
    double thr2 = 0;  // second stage (relation-augmented LM) for lanes that end with |r|^2 below thr2; 0 = off
    int verbose = 1;
    double maxc_filter = 0;  // if >0: penalty restarts keep w so that only |x|<=maxc basins are explored
} opt;

// ------------------------------------------------------------------ quadrature node tables
static double legendre(int n, double x, double* dp = nullptr) {
    double p0 = 1, p1 = x;
    if (n == 0) return dp ? (*dp = 0, 1) : 1;
    for (int k = 2; k <= n; k++) {
        double p2 = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k;
        p0 = p1, p1 = p2;
    }
    if (dp) *dp = n * (x * p1 - p0) / (x * x - 1);
    return p1;
}
template <class F> static std::vector<double> roots(F f, int n) {  // simple roots in (-1,1) by scan+bisection
    std::vector<double> r;
    const int G = 4000;
    double a = -1 + 1e-9, fa = f(a);
    for (int k = 1; k <= G; k++) {
        double b = -1 + 2.0 * k / G - (k == G ? 1e-9 : 0) + 1.3e-7, fb = f(b);
        if ((fa < 0) != (fb < 0)) {
            double lo = a, hi = b, fl = fa;
            for (int i = 0; i < 80; i++) {
                double m = 0.5 * (lo + hi), fm = f(m);
                if ((fm < 0) == (fl < 0)) lo = m, fl = fm;
                else hi = m;
            }
            r.push_back(0.5 * (lo + hi));
        }
        a = b, fa = fb;
    }
    (void)n;
    return r;
}
static std::vector<double> nodes_legendre(int n) {
    auto r = roots([&](double x) { return legendre(n, x); }, n);
    for (auto& v : r) v = 0.5 * (v + 1);
    return r;
}
static std::vector<double> nodes_lobatto(int n) {
    auto r = roots([&](double x) { double d; legendre(n - 1, x, &d); return d; }, n);
    for (auto& v : r) v = 0.5 * (v + 1);
    r.insert(r.begin(), 0.0);
    r.push_back(1.0);
    return r;
}
static std::vector<double> nodes_radau(int n) {
    auto r = roots([&](double x) { return (legendre(n - 1, x) + legendre(n, x)) / (1 + x); }, n);
    for (auto& v : r) v = 0.5 * (v + 1);
    r.insert(r.begin(), 0.0);
    return r;
}
static std::vector<double> nodes_cheb(int n) {
    std::vector<double> r(n);
    for (int k = 0; k < n; k++) r[k] = 0.5 * (1 - std::cos(M_PI * k / (n - 1)));
    return r;
}
static std::vector<double> G_leg[16], G_lob[16], G_rad[16], G_che[16];

static std::string guide_name() {
    static const char* g[] = {"", "C2D1", "kappaC2D1", "C2-pairedD1", "C2C3D1", "C2C3-pairedD1", "C2C3", "C2", "D1"};
    if (PX == 0) return PRM ? "aux" + std::to_string(PRM) + "-rank1-" : "";
    return (PRM ? "aux" + std::to_string(PRM) + "-rank1-" : std::string()) + std::string(g[PX]) + (PX != 2 && PX != 8 ? "-b2..b" + std::to_string(PI0) + "=0" : "") + "-guided-";
}
struct Strat {
    int node = 0, row = 0, vp = 0, geo = 0;
    double sig = 0, lam0 = 0, w0 = 0, wdec = 1;
    std::string name() const {
        static const char* nn[] = {"unif", "wide", "lobatto", "legendre", "radau", "cheb", "dup", "kick", "vwide", "c2out"};
        static const char* rn[] = {"gauss", "dirichlet", "C2", "C3", "pool"};
        char b[160];
        std::snprintf(b, sizeof b, "%s%s/%s-nodes/%s-rows/sig%.2g%s%s", guide_name().c_str(), vp ? "varpro-LM" : "full-LM", nn[node], rn[row], sig, geo ? "/geo" : "",
                      w0 > 0 ? "/coeff-homotopy" : "");
        return b;
    }
};

// ------------------------------------------------------------------ seeding
static void make_seed(Rng& g, Strat& st, double* x) {
    st.node = opt.node >= 0 ? opt.node : g.k(10);
    if (opt.node < 0 && st.node == 7) st.node = 9;
    st.row = opt.row >= 0 ? opt.row : g.k(4);
    st.sig = g.logu(0.03, 1.0);
    st.lam0 = g.logu(1e-3, 1.0);
    if (opt.w0 >= 0) st.w0 = opt.w0;
    else st.w0 = g.u() < 0.85 ? 0.0 : g.logu(1e-6, 1e-3);
    st.wdec = g.u(0.3, 0.7);
    double c[S];
    c[0] = 0;
    auto fill = [&](const std::vector<double>& v, int off) {
        for (int i = off; i < S; i++) c[i] = v[std::min<size_t>(i - off, v.size() - 1)];
    };
    switch (st.node) {
        case 0: for (int i = 1; i < S; i++) c[i] = g.u(); break;
        case 1: for (int i = 1; i < S; i++) c[i] = g.u(-0.3, 1.3); break;
        case 8: for (int i = 1; i < S; i++) c[i] = g.u(-1.0, 2.0); break;
        case 9:  // auxiliary first stage(s) far outside [0,1]
            for (int i = 1; i < S; i++) c[i] = g.u(-0.1, 1.1);
            c[1] = g.u() < 0.65 ? g.u(1.0, 3.0) : g.u(-2.0, 0.0);
            if (g.u() < 0.3) c[2] = g.u(-1.0, 2.5);
            break;
        case 2: fill(G_lob[S], 0); break;
        case 3: fill(G_leg[S - 1], 1); break;
        case 4: fill(G_rad[S], 0); break;
        case 5: fill(G_che[S], 0); break;
        default: {
            int kmin = (Q + 2) / 2, k = kmin + g.k(std::max(1, S - kmin));
            const auto& v = (g.k(3) == 0 ? G_leg : g.k(2) ? G_lob : G_rad)[std::min(k, S - 1)];
            for (int i = 1; i < S; i++) c[i] = v[g.k(int(v.size()))];
            for (size_t i = 0; i < v.size() && int(i) + 1 < S; i++) c[S - 1 - i] = v[v.size() - 1 - i];
        }
    }
    if (st.node >= 2 && st.node < 8) {
        if (g.u() < 0.6) {
            int ns = 1 + g.k(3);
            for (int k = 0; k < ns; k++) std::swap(c[1 + g.k(S - 1)], c[1 + g.k(S - 1)]);
        }
        double sc = g.logu(1e-3, 0.2);
        for (int i = 1; i < S; i++) c[i] += sc * g.n();
    }
    if ((PX == 1 || PX == 4) && g.u() < 0.85) c[S - 1] = 1;  // forced by the full D(1)
    if (PRM > 0 && g.u() < 0.6)                             // auxiliary nodes anywhere
        for (int i = 1; i <= PRM; i++) c[i] = g.u() < 0.5 ? g.u(-1.0, 3.0) : g.logu(0.003, 0.6);
    for (int i = 1; i < S; i++) {
        double* a = x + ia(i, 0);
        if (st.row == 0) {
            double s = 0;
            for (int j = 0; j < i; j++) a[j] = st.sig * g.n(), s += a[j];
            for (int j = 0; j < i; j++) a[j] += (c[i] - s) / i;
        } else if (st.row == 1) {
            double s = 0;
            for (int j = 0; j < i; j++) a[j] = -std::log(g.u() + 1e-12), s += a[j];
            for (int j = 0; j < i; j++) a[j] = a[j] * c[i] / s + 0.3 * st.sig * g.n();
        } else {
            // min-norm rows with stage order k: sum_j a_ij c_j^{m-1} = c_i^m/m, m=1..k
            const int k = std::min(st.row, i);
            double Gm[3][3], rh[3], y[3];
            for (int m = 0; m < k; m++) {
                rh[m] = std::pow(c[i], m + 1) / (m + 1);
                for (int l = 0; l < k; l++) {
                    Gm[m][l] = m == l ? 1e-6 : 0;
                    for (int j = 0; j < i; j++) Gm[m][l] += std::pow(c[j], m) * std::pow(c[j], l);
                }
            }
            for (int m = 0; m < k; m++)
                for (int l = m + 1; l < k; l++) {
                    double f = Gm[l][m] / Gm[m][m];
                    for (int z = m; z < k; z++) Gm[l][z] -= f * Gm[m][z];
                    rh[l] -= f * rh[m];
                }
            for (int m = k - 1; m >= 0; m--) {
                y[m] = rh[m];
                for (int l = m + 1; l < k; l++) y[m] -= Gm[m][l] * y[l];
                y[m] /= Gm[m][m];
            }
            for (int j = 0; j < i; j++) {
                a[j] = 0.3 * st.sig * g.n();
                for (int m = 0; m < k; m++) a[j] += y[m] * std::pow(c[j], m);
            }
        }
    }
    // b: interpolatory-ish quadrature start (overwritten by the exact LSQ solve in the linear case)
    double Gq[S][S + 1];
    for (int i = 0; i < S; i++) {
        for (int j = 0; j < S; j++) {
            Gq[i][j] = i == j ? 1e-6 : 0;
            for (int m = 0; m < Q; m++) Gq[i][j] += std::pow(c[i] * c[j], m);
        }
        Gq[i][S] = 0;
        for (int m = 0; m < Q; m++) Gq[i][S] += std::pow(c[i], m) / (m + 1);
    }
    for (int i = 0; i < S; i++)
        for (int l = i + 1; l < S; l++) {
            double f = Gq[l][i] / Gq[i][i];
            for (int z = i; z <= S; z++) Gq[l][z] -= f * Gq[i][z];
        }
    for (int i = S - 1; i >= 0; i--) {
        double v = Gq[i][S];
        for (int l = i + 1; l < S; l++) v -= Gq[i][l] * x[NAX + l];
        x[NAX + i] = v / Gq[i][i];
        x[NAX + i] = std::clamp(x[NAX + i], -3.0, 3.0);
    }
}

// ------------------------------------------------------------------ shared result store
struct Store {
    std::mutex mu;
    std::vector<std::vector<double>> feats;
    std::map<std::string, double> cell_fit;
    std::map<int, long> dims;
    std::map<std::string, long> by_strat, tries;
    long nsol = 0, nsaved = 0, ntrial = 0, nfinal_fail = 0;
    long hist[24] = {0}, h2try[24] = {0}, h2ok[24] = {0}, h2mid[24] = {0};
    std::vector<std::pair<double, std::vector<double>>> near;  // best non-converged minima
    std::vector<std::pair<double, std::vector<double>>> elite;  // hopping pool: low |r|, well separated stages
    std::atomic<int> nelite{0};
    // reject confluent / duplicate-stage points from the hopping pool
    static bool healthy(const std::vector<double>& x) {
        double mx = 0, c[S];
        for (double v : x) mx = std::max(mx, std::fabs(v));
        for (int i = 0; i < S; i++) {
            c[i] = 0;
            for (int j = 0; j < i; j++) c[i] += x[ia(i, j)];
        }
        if (mx > 12) return false;
        for (int i = 0; i < S; i++)
            for (int j = 0; j < i; j++) {
                double dd = std::fabs(c[i] - c[j]);
                if (dd < 0.01) {  // equal nodes are fine unless the rows coincide too
                    double z = 0;
                    for (int k = 0; k < i; k++) z += std::fabs(x[ia(i, k)] - (k < j ? x[ia(j, k)] : 0.0));
                    if (z < 0.05) return false;
                }
            }
        return true;
    }
    void add_elite(double c, const std::vector<double>& x) {
        if (elite.size() >= 256 && c >= elite.back().first) return;
        if (!healthy(x)) return;
        for (auto& e : elite) {
            double z = 0;
            for (size_t i = 0; i < x.size(); i++) z = std::max(z, std::fabs(x[i] - e.second[i]));
            if (z < 0.02) {
                if (c < e.first) e = {c, x};
                return;
            }
        }
        elite.emplace_back(c, x);
        std::sort(elite.begin(), elite.end(), [](auto& a, auto& b) { return a.first < b.first; });
        if (elite.size() > 256) elite.resize(256);
        nelite = int(elite.size());
    }
    double best_fit = -99, best_istab = 0, best_maxc = 1e9;
    std::atomic<double> near_thr{1e300};
    std::vector<double> failr;  // |r| reached by failed structured finalisations
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    double el() const { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); }
} store;

static std::string sbin(double i) { return i <= 1e-6 ? "I0" : i < 0.2 ? "I1" : i < 0.45 ? "I2" : "I3"; }
static std::string cbin(double c) { return c <= 3 ? "C0" : c <= 10 ? "C1" : c <= 30 ? "C2" : "C3"; }

static AsyncWriter writer;
static int F_POOL = 0, F_JSONL = 1, F_OUT = 2;

static bool on_solution(const double* th, const Strat& st, ErrNorm<S, P, Q>& en, bool module = false) {
    Record R;
    double x[NX];
    PM::tox(th, x);
    bool okq = false;
    double cq = 0;
    if constexpr (PRM > 0) {
        if (module) {
            std::vector<Q128> tq(th, th + N);
            okq = finalize_module<S, P, Q, PX, PI0, PRM>(tq.data(), R, 1e-29, &cq);
        }
    }
    if constexpr (PX != 0 || PRM != 0) { if (!module) okq = finalize_guided<S, P, Q, PX, PI0, PRM>(th, R, 1e-28, &cq); }
    if (!okq && (PX == 0 && PRM == 0)) okq = finalize<S, P, Q>(x, R, 1e-28);
    if (!okq) {
        std::lock_guard<std::mutex> lk(store.mu);
        store.nfinal_fail++;
        if (cq > 0) store.failr.push_back(cq);
        std::vector<double> xs(R.x.begin(), R.x.end());  // keep the polished point: it goes to near_S_P_Q.txt for the rescue tools
        store.near.emplace_back(R.res_l2 * R.res_l2, xs);
        std::sort(store.near.begin(), store.near.end(), [](auto& a, auto& b) { return a.first < b.first; });
        return false;
    }
    double xd[NX];
    for (int i = 0; i < NX; i++) xd[i] = double(R.x[i]);
    R.m = metrics<S, P, Q>(xd, &en);
    R.strategy = st.name() + (module ? "+module-relations" : "");
    if (R.m.max_coeff() > opt.accept_maxc) return true;
    if (!module) R.dim = solution_dim<S, P, Q>(xd);
    std::vector<double> f;
    for (int i = 0; i < S; i++) {
        double c = 0;
        for (int j = 0; j < i; j++) c += xd[ia(i, j)];
        f.push_back(c);
    }
    std::sort(f.begin(), f.end());
    std::vector<double> b(xd + NAX, xd + NX);
    std::sort(b.begin(), b.end());
    f.insert(f.end(), b.begin(), b.end());
    const std::string cell = sbin(R.m.istab_s) + cbin(R.m.max_coeff());
    writer.put(F_POOL, std::string(reinterpret_cast<const char*>(xd), sizeof xd));
    bool save = false, elite = false;
    long id = 0;
    {
        std::lock_guard<std::mutex> lk(store.mu);
        id = ++store.nsol;
        store.dims[R.dim]++;
        store.by_strat[R.strategy.substr(0, R.strategy.find("/sig"))]++;
        store.best_fit = std::max(store.best_fit, R.m.fit);
        store.best_istab = std::max(store.best_istab, R.m.istab_s);
        store.best_maxc = std::min(store.best_maxc, R.m.max_coeff());
        for (auto& g : store.feats) {
            double s = 0;
            for (size_t i = 0; i < f.size(); i++) s += (f[i] - g[i]) * (f[i] - g[i]);
            if (std::sqrt(s / f.size()) < 1e-3) return true;
        }
        store.feats.push_back(f);
        auto itc = store.cell_fit.find(cell);
        elite = itc == store.cell_fit.end() || R.m.fit > itc->second + 0.05;
        if (elite) store.cell_fit[cell] = R.m.fit;
        save = store.nsaved < opt.maxsave || elite;
        if (save) store.nsaved++;
    }
    if (!save) return true;
    writer.put(F_JSONL, json_line(R));
    if (opt.verbose && (elite || id <= 40)) {
        char bf[420];
        std::snprintf(bf, sizeof bf, "[%7.1fs] SOL #%ld dim=%d res=%.1e maxc=%.3f I/s=%.4f Epep=%.2e Ecl=%.2e fit=%.3f %s%s %s\n", store.el(), id, R.dim,
                      R.res_max, R.m.max_coeff(), R.m.istab_s, R.m.e_pep, R.m.e_cl, R.m.fit, cell.c_str(), elite ? "*" : "", R.strategy.c_str());
        writer.put(F_OUT, bf);
    }
    return true;
}

// ------------------------------------------------------------------ lock-step batch
struct alignas(64) Batch {
    EV ev;
    V8 x[N], r[M], J[M][N], H[NH_], g[N], Lf[NH_], dmp[N], dx[N], xt[N], rt[M], xb[N], tmp[N];
    V8 KK[tri_size(S)], KL[tri_size(S)], kd[S], kdmp[S], bs[S], dsc[N];
    double lam[8], w[8], cref[8], lamn[8];
    int it[8];
    Strat st[8];
    Rng rng;
    ErrNorm<S, P, Q> en;
    long iters = 0;
    explicit Batch(uint64_t s) : rng(s) {
        static const double wts[4] = {1.0, 1.4, 1.7, 2.0};
        const double wt = opt.wt > 0 ? opt.wt : wts[rng.k(4)];
        if (wt != 1) ev.set_weights(wt);
        ev.ex.w = bc<V8>(opt.wx > 0 ? opt.wx : rng.logu(0.5, 8.0));
        pick_pair();
    }

    void pick_pair() {  // paired-defect structure: partner stage k in {1, I0+1..m-1}, m = s or s-1
        if (PX != 3 && PX != 5) return;
        ev.ex.pm = opt.pm > 0 ? opt.pm - 1 : (rng.u() < 0.5 ? S - 1 : S - 2);
        int k = opt.pk > 0 ? opt.pk - 1 : rng.k(ev.ex.pm - PI0 + 1);
        ev.ex.pk = opt.pk > 0 ? k : (k == 0 ? 0 : k + PI0 - 1);
    }
    // b <- argmin |K b - d|^2 + mu |b|^2 (needs ev.K valid); one refinement sweep
    void bsolve(const V8* wv, V8* xx) {
        if constexpr (LIN) {
            syrk<V8, M, S>(ev.K, KK);
            for (int i = 0; i < S; i++) {
                V8 s = bc<V8>(0);
                for (int k = 0; k < M; k++) s += ev.K[k][i] * ev.d[k];
                kd[i] = s;
                kdmp[i] = *wv + 1e-13;
            }
            ldlt<V8, S>(KK, kdmp, KL, bc<V8>(1e-14));
            ldlt_solve<V8, S>(KL, kd, xx + NA);
            V8 rr[M], q[S];
            for (int k = 0; k < M; k++) {
                V8 s = -ev.d[k];
                for (int i = 0; i < S; i++) s += ev.K[k][i] * xx[NA + i];
                rr[k] = s;
            }
            for (int i = 0; i < S; i++) {
                V8 s = -(*wv) * xx[NA + i];
                for (int k = 0; k < M; k++) s -= ev.K[k][i] * rr[k];
                q[i] = s;
            }
            ldlt_solve<V8, S>(KL, q, bs);
            for (int i = 0; i < S; i++) xx[NA + i] += bs[i];
        }
    }
    // make b optimal for the stage vectors of xx (A part) and return the residual there.
    // linear form: exact LSQ; polynomial form: two Gauss-Newton sweeps in b from the predicted b.
    V8 project_b(const V8* wv, V8* xx, V8* rr) {
        V8 ct = bc<V8>(0);
        if constexpr (LIN) {
            ev.kmat(xx);
            bsolve(wv, xx);
            for (int k = 0; k < M; k++) {
                V8 s = -ev.d[k];
                for (int i = 0; i < S; i++) s += ev.K[k][i] * xx[NA + i];
                rr[k] = s;
                ct += s * s;
            }
        } else {
            ev.stages(xx);
            for (int in = 0; in < 2; in++) {
                ev.res_K(xx + NA, rr, true);
                syrk<V8, M, S>(ev.K, KK);
                for (int i = 0; i < S; i++) {
                    V8 s = -(*wv) * xx[NA + i];
                    for (int k = 0; k < M; k++) s -= ev.K[k][i] * rr[k];
                    kd[i] = s;
                    kdmp[i] = *wv + 1e-13;
                }
                ldlt<V8, S>(KK, kdmp, KL, bc<V8>(1e-14));
                ldlt_solve<V8, S>(KL, kd, bs);
                for (int i = 0; i < S; i++) xx[NA + i] += bs[i];
            }
            ev.res_K(xx + NA, rr, false);
            for (int k = 0; k < M; k++) ct += rr[k] * rr[k];
        }
        return ct;
    }
    void seed_lane(int l) {
        double xs[N];
        st[l] = Strat{};
        st[l].vp = opt.vp >= 0 ? opt.vp : cur_vp;
        st[l].geo = opt.geo >= 0 ? opt.geo : cur_geo;
        double x0[NX];
        make_seed(rng, st[l], x0);
        PM::fromx(x0, xs);
        if (opt.hop > 0 && rng.u() < opt.hop && store.nelite.load(std::memory_order_relaxed) >= 8) {
            std::lock_guard<std::mutex> lk(store.mu);
            const auto& e = store.elite[rng.k(int(store.elite.size()))].second;
            const double sg = opt.hopsig > 0 ? opt.hopsig * rng.u(0.3, 1.5) : rng.logu(3e-3, 0.3), frac = rng.u() < 0.5 ? 1.0 : rng.u(0.1, 0.6);
            for (int i = 0; i < N; i++) xs[i] = e[i] + (rng.u() < frac ? sg * rng.n() : 0.0);
            st[l].node = 7;
            st[l].row = 4;
            st[l].sig = sg;
            st[l].w0 = 0;
            st[l].lam0 = rng.logu(1e-6, 1e-2);
        }
        for (int i = 0; i < N; i++) x[i][l] = xs[i];
        lam[l] = st[l].lam0;
        w[l] = st[l].w0;
        it[l] = 0;
        cref[l] = 1e300;
    }
    int cur_vp = 1, cur_geo = 0;

    void run(double tend) {
        bool fresh[8];
        cur_vp = rng.u() < 0.92;
        cur_geo = rng.u() < 0.95;
        pick_pair();
        const bool vp = opt.vp >= 0 ? opt.vp : cur_vp, geo = opt.geo >= 0 ? opt.geo : cur_geo;
        for (int l = 0; l < 8; l++) seed_lane(l), fresh[l] = true;
        long local_trials = 0, hist[24] = {0}, h2try[24] = {0}, h2ok[24] = {0}, h2mid[24] = {0};
        std::map<std::string, long> tr;
        while (true) {
            V8 wv;
            for (int l = 0; l < 8; l++) wv[l] = w[l];
            bool anyf = false;
            for (int l = 0; l < 8; l++) anyf |= fresh[l];
            if (anyf && (LIN || vp)) {
                for (int i = 0; i < N; i++) tmp[i] = x[i];
                project_b(&wv, tmp, rt);
                for (int i = NA; i < N; i++)
                    for (int l = 0; l < 8; l++)
                        if (fresh[l] || (vp && LIN)) x[i][l] = tmp[i][l];
            }
            for (int l = 0; l < 8; l++) fresh[l] = false;
            ev.resjac(x, r, J);
            iters += 8;
            V8 c0 = bc<V8>(0), xx = bc<V8>(0);
            for (int k = 0; k < M; k++) c0 += r[k] * r[k];
            for (int i = 0; i < N; i++) xx += x[i] * x[i];
            // ---- lane bookkeeping
            bool reseeded = false;
            for (int l = 0; l < 8; l++) {
                double c = c0[l], mx = 0;
                for (int i = 0; i < N; i++) mx = nmax(mx, std::fabs(x[i][l]));
                bool done = false;
                if (!(c < 1e30) || !(mx <= opt.xmax)) done = true;
                else if (c < 1e-21) {
                    double xs[N];
                    for (int i = 0; i < N; i++) xs[i] = x[i][l];
                    on_solution(xs, st[l], en);
                    done = true;
                } else if ((it[l] >= opt.maxit && (c > 1e-13 || it[l] >= 6 * opt.maxit)) || lam[l] > 1e8)
                    done = true;
                else if (it[l] % opt.check == opt.check - 1) {
                    if (w[l] == 0 && c > (c > 1e-13 ? opt.stall : 0.95) * cref[l]) done = true;
                    cref[l] = c;
                }
                if (done) {
                    int hb = c > 0 && c < 1e30 ? std::clamp(int(-std::log10(c)), 0, 23) : 0;
                    hist[hb]++;
                    if constexpr (PRM > 0) {
                        if (opt.thr2 > 0 && c > 1e-21 && c < opt.thr2 && w[l] == 0 && mx < opt.xmax) {
                            double t2[N];
                            for (int i = 0; i < N; i++) t2[i] = x[i][l];
                            h2try[hb]++;
                            const double f2 = stage2_module<S, P, Q, PX, PI0, PRM>(t2, opt.it2, 1e-13);
                            if (f2 < 1e-9) h2ok[hb] += on_solution(t2, st[l], en, true);
                            else if (f2 < 1e-5) h2mid[hb]++;
                        }
                    }
                    if (c > 1e-21 && c < 1e-3 && mx < opt.xmax && (opt.hop > 0 || c < store.near_thr.load(std::memory_order_relaxed))) {
                        std::lock_guard<std::mutex> lk(store.mu);
                        if (opt.hop > 0 && w[l] == 0 && PRM == 0) {
                            std::vector<double> xs(N);
                            for (int i = 0; i < N; i++) xs[i] = x[i][l];
                            store.add_elite(c, xs);
                        }
                        if (store.near.size() < 40 || c < store.near.back().first) {
                            std::vector<double> xs(NX);
                            double thl[N];
                            for (int i = 0; i < N; i++) thl[i] = x[i][l];
                            PM::tox(thl, xs.data());
                            store.near.emplace_back(c, xs);
                            std::sort(store.near.begin(), store.near.end(), [](auto& a, auto& b) { return a.first < b.first; });
                            if (store.near.size() > 40) store.near.resize(40);
                            if (store.near.size() == 40) store.near_thr = store.near.back().first;
                        }
                    }
                    local_trials++;
                    seed_lane(l);
                    fresh[l] = true;
                    reseeded = true;
                }
                it[l]++;
            }
            if (reseeded) {
                if (store.el() > tend) break;
                continue;
            }
            if ((iters & 1023) == 0 && store.el() > tend) break;
            // ---- normal equations
            syrk<V8, M, N>(J, H);
            for (int j = 0; j < N; j++) {
                V8 s = -wv * x[j];
                for (int k = 0; k < M; k++) s -= J[k][j] * r[k];
                g[j] = s;
            }
            const V8 F0 = c0 + wv * xx;
            double best[8];
            int state[8];  // 0 searching, 1 improved (keep extending), 2 frozen
            for (int l = 0; l < 8; l++) best[l] = F0[l], state[l] = 0, lamn[l] = lam[l];
            for (int i = 0; i < N; i++) xb[i] = x[i];
            for (int tr_ = 0; tr_ < opt.trials; tr_++) {
                V8 lv;
                for (int l = 0; l < 8; l++) lv[l] = lam[l];
                for (int i = 0; i < NA; i++) dsc[i] = opt.marq ? H[tri(i, i)] + 1e-3 : bc<V8>(1.0);
                for (int i = 0; i < NA; i++) dmp[i] = lv * dsc[i] + wv;
                for (int i = NA; i < N; i++) dmp[i] = vp ? wv + 1e-13 : lv + wv;
                ldlt<V8, N>(H, dmp, Lf, bc<V8>(1e-14));
                ldlt_solve<V8, N>(Lf, g, dx);
                V8 pred = bc<V8>(0);
                for (int i = 0; i < N; i++) pred += dx[i] * (g[i] + (i < NA ? lv * dsc[i] * dx[i] : !vp ? lv * dx[i] : bc<V8>(0)));
                if (geo) {
                    // geodesic acceleration: r_vv by finite difference, same factorisation
                    const double h = 0.1;
                    for (int i = 0; i < N; i++) xt[i] = x[i] + h * dx[i];
                    ev.res(xt, rt);
                    for (int k = 0; k < M; k++) {
                        V8 jv = bc<V8>(0);
                        for (int i = 0; i < N; i++) jv += J[k][i] * dx[i];
                        rt[k] = (2.0 / h) * ((rt[k] - r[k]) * (1.0 / h) - jv);
                    }
                    for (int j = 0; j < N; j++) {
                        V8 s = bc<V8>(0);
                        for (int k = 0; k < M; k++) s -= J[k][j] * rt[k];
                        tmp[j] = s;
                    }
                    V8 acc[N], na = bc<V8>(0), nv = bc<V8>(0);
                    ldlt_solve<V8, N>(Lf, tmp, acc);
                    for (int i = 0; i < NA; i++) na += acc[i] * acc[i], nv += dx[i] * dx[i];
                    const V8 use = (4.0 * na <= 0.5625 * nv) ? bc<V8>(0.5) : bc<V8>(0.0);
                    for (int i = 0; i < N; i++) dx[i] += use * acc[i];
                }
                for (int i = 0; i < N; i++) xt[i] = x[i] + dx[i];
                V8 ct = bc<V8>(0);
                if (vp)
                    ct = project_b(&wv, xt, rt);
                else {
                    ev.res(xt, rt);
                    for (int k = 0; k < M; k++) ct += rt[k] * rt[k];
                }
                for (int i = 0; i < N; i++) ct += wv * xt[i] * xt[i];
                bool all = true;
                for (int l = 0; l < 8; l++) {
                    if (state[l] == 2) continue;
                    if (ct[l] < best[l]) {
                        double rho = (F0[l] - ct[l]) / std::max(pred[l], 1e-300);
                        best[l] = ct[l];
                        for (int i = 0; i < N; i++) xb[i][l] = xt[i][l];
                        double z = 2 * rho - 1;
                        lamn[l] = lam[l] * std::clamp(1 - z * z * z, 0.15, 2.0);
                        lam[l] *= 0.1;
                        state[l] = 1;
                    } else if (state[l] == 1) {
                        state[l] = 2;
                    } else {
                        lam[l] = std::max(lam[l] * 6, 1e-12);
                        lamn[l] = lam[l];
                    }
                    all &= state[l] == 2;
                }
                if (all) break;
            }
            for (int l = 0; l < 8; l++) {
                lam[l] = std::max(lamn[l], 1e-14);
                w[l] *= st[l].wdec;
                if (w[l] < 1e-9) w[l] = 0;
            }
            for (int i = 0; i < N; i++) x[i] = xb[i];
        }
        std::lock_guard<std::mutex> lk(store.mu);
        store.ntrial += local_trials;
        for (int i = 0; i < 24; i++) store.hist[i] += hist[i], store.h2try[i] += h2try[i], store.h2ok[i] += h2ok[i], store.h2mid[i] += h2mid[i];
    }
};

int main(int argc, char** argv) {
    for (int i = 1; i + 1 < argc; i += 2) {
        std::string k = argv[i], v = argv[i + 1];
        if (k == "--time") opt.time = std::stod(v);
        else if (k == "--threads") opt.threads = std::stoi(v);
        else if (k == "--seed") opt.seed = std::stoull(v);
        else if (k == "--pool") opt.pool = v;
        else if (k == "--maxit") opt.maxit = std::stoi(v);
        else if (k == "--check") opt.check = std::stoi(v);
        else if (k == "--trials") opt.trials = std::stoi(v);
        else if (k == "--stall") opt.stall = std::stod(v);
        else if (k == "--xmax") opt.xmax = std::stod(v);
        else if (k == "--maxsave") opt.maxsave = std::stoi(v);
        else if (k == "--accept-maxc") opt.accept_maxc = std::stod(v);
        else if (k == "--vp") opt.vp = std::stoi(v);
        else if (k == "--node") opt.node = std::stoi(v);
        else if (k == "--row") opt.row = std::stoi(v);
        else if (k == "--geo") opt.geo = std::stoi(v);
        else if (k == "--w0") opt.w0 = std::stod(v);
        else if (k == "--verbose") opt.verbose = std::stoi(v);
        else if (k == "--wt") opt.wt = std::stod(v);
        else if (k == "--wx") opt.wx = std::stod(v);
        else if (k == "--hop") opt.hop = std::stod(v);
        else if (k == "--hopsig") opt.hopsig = std::stod(v);
        else if (k == "--marq") opt.marq = std::stoi(v);
        else if (k == "--pk") opt.pk = std::stoi(v);
        else if (k == "--pm") opt.pm = std::stoi(v);
        else if (k == "--thr2") opt.thr2 = std::stod(v);
        else if (k == "--it2") opt.it2 = std::stoi(v);
        else { std::fprintf(stderr, "unknown option %s\n", k.c_str()); return 2; }
    }
    for (int n = 2; n < 14; n++) G_leg[n] = nodes_legendre(n), G_lob[n] = nodes_lobatto(n), G_rad[n] = nodes_radau(n), G_che[n] = nodes_cheb(n);
    std::filesystem::create_directories(opt.pool);
    char pn[200];
    // one pair of files per process: concurrent appends to a shared file interleave on the /mnt/d mount
    const long tag = long(std::time(nullptr)) % 100000000L * 100 + long(getpid()) % 100;
    std::snprintf(pn, sizeof pn, "%s/pool_%d_%d_%d.%ld.bin", opt.pool.c_str(), S, P, Q, tag);
    F_POOL = writer.open(pn, "wb");
    std::snprintf(pn, sizeof pn, "%s/sol_%d_%d_%d.%ld.jsonl", opt.pool.c_str(), S, P, Q, tag);
    F_JSONL = writer.open(pn, "wb");
    writer.files.push_back(stdout);
    F_OUT = 2;
    writer.start();
    std::printf("PEP(%d,%d,%d): n=%d unknowns, m=%d equations, %s form, %d threads, %.0fs\n", S, P, Q, N, M, LIN ? "linear-in-b" : "polynomial", opt.threads, opt.time);
    std::fflush(stdout);
    long tot = 0;
#pragma omp parallel num_threads(opt.threads) reduction(+ : tot)
    {
        auto b = std::make_unique<Batch>(opt.seed * 1000003ull + 7919ull * omp_get_thread_num());
        const double slice = std::max(5.0, opt.time / 40);
        while (store.el() < opt.time) b->run(std::min(opt.time, store.el() + slice));
        tot += b->iters;
    }
    double T = store.el();
    writer.finish();
    std::printf("DONE %.1fs: %ld LM iterations (%.0f/s), %ld trials (%.0f/s), %ld solutions (%.3g/s), %ld failed quad finalisation, saved %ld\n", T, tot,
                tot / T, store.ntrial, store.ntrial / T, store.nsol, store.nsol / T, store.nfinal_fail, store.nsaved);
    std::printf("  best fit %.3f  best I/s %.4f  min maxc %.3f  dims:", store.best_fit, store.best_istab, store.best_maxc);
    for (auto& [d, c] : store.dims) std::printf(" %d:%ld", d, c);
    std::printf("\n  hist -log10|r|^2:");
    for (int i = 0; i < 24; i++) std::printf(" %ld", store.hist[i]);
    if (opt.thr2 > 0) {
        std::printf("\n  stage 2 (module relations), per bin of -log10|r|^2: tried/converged(1e-9..1e-5)/exact:");
        for (int i = 0; i < 24; i++) if (store.h2try[i]) std::printf("  %d:%ld/%ld/%ld", i, store.h2try[i], store.h2mid[i], store.h2ok[i]);
    }
    std::printf("\n  solutions by strategy:");
    std::vector<std::pair<long, std::string>> v;
    for (auto& [k, c] : store.by_strat) v.push_back({c, k});
    std::sort(v.rbegin(), v.rend());
    for (size_t i = 0; i < v.size() && i < 12; i++) std::printf("\n     %6ld  %s", v[i].first, v[i].second.c_str());
    std::printf("\n");
    if (!store.failr.empty()) {
        std::sort(store.failr.begin(), store.failr.end());
        std::printf("  failed structured quad finalisations stop at |r|:");
        for (size_t i = 0; i < store.failr.size() && i < 10; i++) std::printf(" %.1e", store.failr[i]);
        std::printf("\n");
    }
    if (!store.near.empty()) {
        std::printf("  lowest non-converged minima |r|_2 (max|x|):");
        for (size_t i = 0; i < store.near.size() && i < 8; i++) {
            double mx = 0;
            for (double z : store.near[i].second) mx = std::max(mx, std::fabs(z));
            std::printf(" %.2e(%.1f)", std::sqrt(store.near[i].first), mx);
        }
        std::printf("\n");
        std::snprintf(pn, sizeof pn, "%s/near_%d_%d_%d.txt", opt.pool.c_str(), S, P, Q);
        if (FILE* f = std::fopen(pn, "w")) {
            for (auto& [c, x] : store.near) {
                std::fprintf(f, "%.6e", std::sqrt(c));
                for (double z : x) std::fprintf(f, " %.17g", z);
                std::fprintf(f, "\n");
            }
            std::fclose(f);
        }
    }
}
