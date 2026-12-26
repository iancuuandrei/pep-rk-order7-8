// Optimisation ON a solution manifold {r(x) = 0} of PEP(S,P,Q).
//
// Start points: exact solutions from pool/pool_S_P_Q.bin.  At a base point x:  J^T P = Q R (pivoted QR) gives
//   * the tangent space (last N-rank columns of Q),
//   * a maximal independent subset of equations and the min-norm Newton corrector  dx = -Q1 R11^{-T} r1.
// Each iteration tries 8 tangent steps in one AVX-512 batch, pulls them back with chord-Newton, and keeps the best
// (evolution strategy in the tangent space with success-based step control and momentum).
//
// modes: 0 arena fitness | 1 I_stab/s with max|A,b| <= cap | 2 min max|A,b| | 3 |b_S| -> 0 (drop last stage)
//        4 merge two stages (equal rows) | 5 classical error -> 0 | 6 leading PEP error -> 0
//        7 arena fitness with I_stab/s >= 0.45 and max|A,b| <= 3 as soft constraints
#include <omp.h>
#include <unistd.h>

#include <ctime>
#include <filesystem>
#include <map>

#include "pep_common.hpp"
using namespace pep;
#ifndef PX
#define PX 0
#endif
#ifndef PI0
#define PI0 2
#endif
constexpr int S = PS, P = PP, Q = PQ;
// PX != 0: walk inside a structured sub-family (extra structure rows imposed) - far better conditioned at q = 8
using ED = EvalS<double, S, P, Q, PX, PI0>;
using EV = EvalS<V8, S, P, Q, PX, PI0>;
static double ranktol = 1e-9, step0 = 0.03;
constexpr int N = ED::N, M = ED::M, NA = ED::NA;

static double cap = 5, eclmin = 1e-4;  // eclmin: floor for the error norms inside the fitness objective (otherwise the optimiser runs into order p+1)
static int maxfail = 40;
struct Obj {
    double f = -1e300;
    Metrics m;
};

static double ffit(Metrics m) { m.e_cl = std::max(m.e_cl, eclmin), m.e_pep = std::max(m.e_pep, eclmin); return fitness(m); }
static double guide(const Metrics& m) { return m.istab > 0 ? 0.0 : -0.3 - std::min(1.0, 2e4 * std::max(0.0, m.dlead)); }
static Obj objective(int mode, const double* x, ErrNorm<S, P, Q>& en) {
    Obj o;
    o.m = metrics<S, P, Q>(x, &en);
    const double mc = o.m.max_coeff();
    switch (mode) {
        case 0: o.f = ffit(o.m) + guide(o.m); break;
        case 1: o.f = o.m.istab_s + guide(o.m) - 0.3 * std::max(0.0, mc - cap); break;
        case 2: o.f = -mc; break;
        case 3: o.f = -std::log10(std::fabs(x[N - 1]) + 1e-14) - 0.1 * std::max(0.0, mc - cap); break;
        case 4: {
            double best = 1e300;
            for (int i = 1; i < S; i++)
                for (int j = 0; j < i; j++) {
                    double z = 0;
                    for (int k = 0; k < i; k++) {
                        const double d = x[ia(i, k)] - (k < j ? x[ia(j, k)] : 0.0);
                        z += d * d;
                    }
                    best = std::min(best, z);
                }
            o.f = -0.5 * std::log10(best + 1e-28) - 0.1 * std::max(0.0, mc - cap);
            break;
        }
        case 5: o.f = -std::log10(o.m.e_cl + 1e-15) - 0.1 * std::max(0.0, mc - cap); break;
        case 6: o.f = -std::log10(o.m.e_pep + 1e-15) - 0.1 * std::max(0.0, mc - cap); break;
        case 7: o.f = ffit(o.m) + guide(o.m) - 20 * std::max(0.0, 0.46 - o.m.istab_s) - 3 * std::max(0.0, mc - 2.95); break;
    }
    return o;
}

struct Frame {  // tangent/normal frame at a base point
    double A[N * M], tau[N], piv[M], R[N * N], Qf[N][N];
    int perm[M], rank = 0;
    bool build(const double (*J)[N], double tol) {
        for (int i = 0; i < N; i++)
            for (int k = 0; k < M; k++) A[i * M + k] = J[k][i];
        rank = qrcp<double>(A, N, M, tau, perm, tol);
        // explicit Q (columns stored as rows of Qf)
        for (int c = 0; c < N; c++) {
            double v[N] = {0};
            v[c] = 1;
            for (int k = rank - 1; k >= 0; k--) {
                double s = v[k];
                for (int i = k + 1; i < N; i++) s += A[i * M + k] * v[i];
                s *= tau[k];
                v[k] -= s;
                for (int i = k + 1; i < N; i++) v[i] -= s * A[i * M + k];
            }
            for (int i = 0; i < N; i++) Qf[c][i] = v[i];
        }
        return rank > 0;
    }
    // y -= Q1 R11^{-T} r1   (R11^T is lower triangular)
    template <class T> void correct(const T* r, T* y) const {
        T z[N];
        for (int i = 0; i < rank; i++) {
            T s = r[perm[i]];
            for (int k = 0; k < i; k++) s -= A[k * M + i] * z[k];
            z[i] = s / A[i * M + i];
        }
        for (int k = 0; k < rank; k++)
            for (int i = 0; i < N; i++) y[i] -= z[k] * Qf[k][i];
    }
};

struct Climber {
    ED ed;
    EV ev;
    Frame F;
    ErrNorm<S, P, Q> en;
    double r[M], J[M][N];
    V8 y[N], rv[M];
    Rng rng;
    explicit Climber(uint64_t s) : rng(s) {}

    bool newton(double* x, int it, double tol) {  // full Newton onto the manifold in double
        for (int k = 0; k < it; k++) {
            ed.resjac(x, r, J);
            double m = 0;
            for (int i = 0; i < M; i++) m = nmax(m, std::fabs(r[i]));
            if (m < tol) return true;
            if (!F.build(J, ranktol)) return false;
            F.correct<double>(r, x);
        }
        ed.res(x, r);
        double m = 0;
        for (int i = 0; i < M; i++) m = nmax(m, std::fabs(r[i]));
        return m < tol * 30;
    }
    // returns final objective; x updated in place
    Obj climb(double* x, int mode, int iters, double target, int& dim) {
        Obj cur = objective(mode, x, en);
        double sig = step0, mom[N] = {0};
        bool have = false;
        int fail = 0;
        for (int it = 0; it < iters; it++) {
            ed.resjac(x, r, J);
            F.build(J, ranktol);
            const int d = N - F.rank;
            dim = d;
            if (d == 0) return cur;
            double step[8][N];
            for (int l = 0; l < 8; l++) {
                double xi[N];
                if (have && l < 2) {  // momentum, projected onto the current tangent space
                    for (int c = 0; c < d; c++) {
                        xi[c] = 0;
                        for (int i = 0; i < N; i++) xi[c] += F.Qf[F.rank + c][i] * mom[i];
                        xi[c] *= l == 0 ? 1.0 : 2.0;
                    }
                } else {
                    const double sc = sig * std::exp(0.8 * rng.n());
                    double nn = 0;
                    for (int c = 0; c < d; c++) xi[c] = rng.n(), nn += xi[c] * xi[c];
                    for (int c = 0; c < d; c++) xi[c] *= sc / std::sqrt(nn);
                    if (d == 1 && (l & 1)) xi[0] = -std::fabs(xi[0]);
                    else if (d == 1) xi[0] = std::fabs(xi[0]);
                }
                for (int i = 0; i < N; i++) {
                    step[l][i] = 0;
                    for (int c = 0; c < d; c++) step[l][i] += xi[c] * F.Qf[F.rank + c][i];
                    y[i][l] = x[i] + step[l][i];
                }
            }
            for (int k = 0; k < 12; k++) {
                ev.res(y, rv);
                F.correct<V8>(rv, y);
            }
            ev.res(y, rv);
            int bl = -1;
            Obj bo = cur;
            for (int l = 0; l < 8; l++) {
                double m = 0, mv = 0, x1[N], st = 0;
                for (int i = 0; i < M; i++) m = nmax(m, std::fabs(rv[i][l]));
                for (int i = 0; i < N; i++) x1[i] = y[i][l], mv = nmax(mv, std::fabs(x1[i] - x[i])), st = std::max(st, std::fabs(step[l][i]));
                if (!(m < 1e-12) || mv > 4 * st + 1e-9) continue;
                Obj o = objective(mode, x1, en);
                if (o.f > bo.f) bo = o, bl = l;
            }
            if (bl >= 0) {
                double x1[N];
                for (int i = 0; i < N; i++) x1[i] = y[i][bl];
                if (!newton(x1, 3, 2e-15)) { sig *= 0.5; fail++; continue; }
                double len = 0;
                for (int i = 0; i < N; i++) mom[i] = x1[i] - x[i], x[i] = x1[i], len += mom[i] * mom[i];
                const double gain = bo.f - cur.f;
                cur = objective(mode, x, en);
                have = true;
                sig = std::clamp(0.5 * (sig + 1.5 * std::sqrt(len)), 1e-11, 0.5);
                fail = gain > 1e-7 * (1 + std::fabs(cur.f)) ? 0 : fail + 1;
                if (cur.f > target) break;
            } else {
                have = false;
                sig *= 0.6;
                fail++;
            }
            if (sig < 1e-11 || fail > maxfail) break;
        }
        return cur;
    }
};

int main(int argc, char** argv) {
    int mode = 0, iters = 400, threads = 16, maxstart = 2000, mindim = 1, rep = 1;
    double tlim = 120, target = 1e300, minf = -1e300;
    uint64_t seed = 1;
    std::string pool = "pool", in;
    for (int i = 1; i + 1 < argc; i += 2) {
        std::string k = argv[i], v = argv[i + 1];
        if (k == "--mode") mode = std::stoi(v);
        else if (k == "--iters") iters = std::stoi(v);
        else if (k == "--threads") threads = std::stoi(v);
        else if (k == "--starts") maxstart = std::stoi(v);
        else if (k == "--time") tlim = std::stod(v);
        else if (k == "--seed") seed = std::stoull(v);
        else if (k == "--cap") cap = std::stod(v);
        else if (k == "--target") target = std::stod(v);
        else if (k == "--savemin") minf = std::stod(v);
        else if (k == "--mindim") mindim = std::stoi(v);
        else if (k == "--pool") pool = v;
        else if (k == "--in") in = v;
        else if (k == "--ranktol") ranktol = std::stod(v);
        else if (k == "--step0") step0 = std::stod(v);
        else if (k == "--maxfail") maxfail = std::stoi(v);
        else if (k == "--rep") rep = std::stoi(v);
        else if (k == "--eclmin") eclmin = std::stod(v);
    }
    char pn[300];
    // default input: every pool_S_P_Q*.bin in the pool directory
    std::vector<std::string> files;
    std::snprintf(pn, sizeof pn, "pool_%d_%d_%d.", S, P, Q);
    if (!in.empty()) files.push_back(in);
    else
        for (auto& e : std::filesystem::directory_iterator(pool))
            if (e.path().filename().string().rfind(pn, 0) == 0) files.push_back(e.path().string());
    std::vector<std::vector<double>> st;
    for (auto& fn : files)
        if (FILE* f = std::fopen(fn.c_str(), "rb")) {
            std::vector<double> x(N);
            while (std::fread(x.data(), 8, N, f) == size_t(N)) st.push_back(x);
            std::fclose(f);
        }
    if (in.empty()) in = pool + "/" + pn + "*bin";
    std::printf("PEP(%d,%d,%d) manifold mode %d: %zu start points in %s\n", S, P, Q, mode, st.size(), in.c_str());
    if (st.empty()) return 1;
    Rng g(seed);
    for (size_t i = st.size() - 1; i > 0; i--) std::swap(st[i], st[g.k(int(i) + 1)]);
    if (st.size() > size_t(maxstart)) st.resize(maxstart);
    const size_t nst = st.size();
    for (int r = 1; r < rep; r++)
        for (size_t i = 0; i < nst; i++) st.push_back(st[i]);  // independent random climbs from the same point
    AsyncWriter w;
    const long tag = long(std::time(nullptr)) % 100000000L * 100 + long(getpid()) % 100;
    std::snprintf(pn, sizeof pn, "%s/pool_%d_%d_%d.%ld.bin", pool.c_str(), S, P, Q, tag);
    const int fb = w.open(pn, "wb");
    std::snprintf(pn, sizeof pn, "%s/sol_%d_%d_%d.%ld.jsonl", pool.c_str(), S, P, Q, tag);
    const int fj = w.open(pn, "wb");
    w.files.push_back(stdout);
    w.start();
    std::mutex mu;
    struct Rec { double f; Metrics m; int dim; std::vector<double> x; };
    std::vector<Rec> top;
    std::map<std::string, double> cells;
    long done = 0, failq = 0, raised = 0;
    const double t0 = omp_get_wtime();
#pragma omp parallel num_threads(threads)
    {
        auto C = std::make_unique<Climber>(seed * 7777 + omp_get_thread_num());
#pragma omp for schedule(dynamic, 1)
        for (size_t s = 0; s < st.size(); s++) {
            if (omp_get_wtime() - t0 > tlim) continue;
            std::vector<double> x = st[s];
            if (!C->newton(x.data(), 6, 2e-15)) continue;
            int dim = 0;
            Obj o = C->climb(x.data(), mode, iters, target, dim);
            if (dim < mindim) {
#pragma omp atomic
                done++;
                continue;
            }
            const std::string cell = std::to_string(o.m.istab_s <= 1e-6 ? 0 : o.m.istab_s < .2 ? 1 : o.m.istab_s < .45 ? 2 : 3) + std::to_string(o.m.max_coeff() <= 3 ? 0 : o.m.max_coeff() <= 10 ? 1 : o.m.max_coeff() <= 30 ? 2 : 3);
            bool isnew;
            {
                std::lock_guard<std::mutex> lk(mu);
                done++;
                isnew = true;
                for (auto& t : top)
                    if (std::fabs(t.f - o.f) < 1e-6 && std::fabs(t.m.istab_s - o.m.istab_s) < 1e-5 && std::fabs(t.m.max_coeff() - o.m.max_coeff()) < 1e-5) isnew = false;
                if (isnew) top.push_back({o.f, o.m, dim, x});
                auto it = cells.find(cell);
                if (it == cells.end() || o.m.fit > it->second) cells[cell] = o.m.fit;
            }
            if (!isnew || o.f < minf) continue;
            Record R;
            double xd[N];
            // vanishing classical error: this point belongs to order p+1, so it is polished on the larger system and labelled with it
            bool up = false;
            if constexpr (P + 1 <= Q)
                if (o.m.e_cl < 1e-7) up = finalize<S, P + 1, Q>(x.data(), R, 1e-30);
            if (up) {
#pragma omp atomic
                raised++;
            } else if (!finalize<S, P, Q>(x.data(), R, 1e-28)) {
#pragma omp atomic
                failq++;
                continue;
            }
            for (int i = 0; i < N; i++) xd[i] = double(R.x[i]);
            if (up) {
                static thread_local ErrNorm<S, std::min(P + 1, Q), Q> e1;
                R.m = metrics<S, std::min(P + 1, Q), Q>(xd, &e1);
                R.dim = solution_dim<S, std::min(P + 1, Q), Q>(xd);
            } else {
                R.m = metrics<S, P, Q>(xd, &C->en);
                R.dim = dim;
            }
            static const char* mn[] = {"fitness", "Istab", "mincoeff", "dropstage", "mergestage", "classical-err", "pep-err", "I3C0-fitness"};
            R.strategy = std::string("varpro-LM+manifold-ES/") + mn[mode];
            w.put(fb, std::string(reinterpret_cast<const char*>(xd), sizeof xd));
            w.put(fj, json_line(R));
        }
    }
    w.finish();
    std::sort(top.begin(), top.end(), [](auto& a, auto& b) { return a.f > b.f; });
    std::printf("DONE %.1fs: %ld starts climbed, %zu distinct optima, %ld failed quad finalisation, %ld re-polished at order p+1\n", omp_get_wtime() - t0, done, top.size(), failq, raised);
    for (size_t i = 0; i < top.size() && i < 14; i++) {
        auto& t = top[i];
        std::printf("  F=%9.4f dim=%d fit=%.3f I/s=%.4f maxc=%.3f Epep=%.2e Ecl=%.2e bS=%.2e\n", t.f, t.dim, t.m.fit, t.m.istab_s, t.m.max_coeff(), t.m.e_pep, t.m.e_cl, t.x[N - 1]);
    }
    std::printf("  best arena fitness per cell (stability bin, cleanliness bin):");
    for (auto& [c, f] : cells) std::printf(" I%cC%c:%.3f", c[0], c[1], f);
    std::printf("\n");
    std::snprintf(pn, sizeof pn, "%s/manifold_%d_%d_%d_m%d.bin", pool.c_str(), S, P, Q, mode);
    if (FILE* f = std::fopen(pn, "wb")) {
        for (size_t i = 0; i < top.size() && i < 400; i++) std::fwrite(top[i].x.data(), 8, N, f);
        std::fclose(f);
    }
}
