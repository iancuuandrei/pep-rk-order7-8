// modwalk: walks on the solution manifold of the relation-augmented system F(theta, l, m) = 0 (regular there), in double, with
// __float128 finalisation and the referee gate.
//   modwalk_S_P_Q_xT iI rR --in "<res> x..." file  --mode m --time s --threads n --seed k --cap c --pool dir [--it n] [--sig0 s]
//   mode 0 arena fitness   1 I_stab/s with max|A,b| <= cap   2 min max|A,b|   5 min classical error
//        8 raise classical order: drive e5 = b C A c^2 - 1/15 (and f6 = b C^2 A c^2 - 1/18 if P >= 5 or --both 1) to zero and finish
//          with the order-5 / order-6 system in quad
#include <omp.h>
#include <unistd.h>

#include <ctime>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>

#include "pep_module.hpp"
using namespace pep;
constexpr int S = PS, P = PP, Q = PQ;
using PM = Param<S, PRM>;
#ifndef PREL
#define PREL 1   // 1: with the two module relations (aux pair class);  0: plain structured system (regular classes)
#endif
#if PREL
using Em = EvalM<double, S, P, Q, PX, PI0, PRM>;
#else
using Em = EvalG<double, S, P, Q, PX, PI0, PRM>;
#endif
constexpr int NX = PM::NX, NT = PM::N, N = Em::N, M = Em::M, NAX = PM::NAX;

struct Opt { std::string in, pool = "build/walk"; int mode = 0, threads = 16, both = 0, it = 4000; double time = 60, cap = 5, sig0 = 0.02; uint64_t seed = 1; double minsave = -1e9; int verbose = 0; } opt;
static AsyncWriter writer;
static int F_POOL, F_JSONL;
static std::mutex mu;
static long nwalk = 0, nsol[8] = {0};
static double t0;

struct Walker {
    std::unique_ptr<Em> ev = std::make_unique<Em>();
    ErrNorm<S, P, Q> en;
    std::vector<double> J = std::vector<double>(size_t(M) * N), B = std::vector<double>(size_t(N) * M), tau = std::vector<double>(M), r = std::vector<double>(M), Z;
    std::vector<int> pm = std::vector<int>(M);
    int rk = 0;
    Rng g;
    explicit Walker(uint64_t s) : g(s) {}
    // QR with column pivoting of J^T at y; fixes the rank by the largest gap (or keeps the given one); builds the tangent basis Z
    void factor(const double* y, int want) {
        ev->resjac(y, r.data(), reinterpret_cast<double(*)[N]>(J.data()));
        for (int k = 0; k < M; k++) for (int i = 0; i < N; i++) B[size_t(i) * M + k] = J[size_t(k) * N + i];
        const int full = qrcp<double>(B.data(), N, M, tau.data(), pm.data(), 1e-15);
        if (want > 0) rk = std::min(want, full);
        else {
            rk = full;
            double bg = 1e3;
            for (int i = 1; i < full; i++) {
                const double a = std::fabs(B[size_t(i - 1) * M + i - 1] / B[0]), b = std::fabs(B[size_t(i) * M + i] / B[0]);
                if (b < 1e-8 && a / b > bg) bg = a / b, rk = i;
            }
        }
        const int d = N - rk;
        Z.assign(size_t(d) * N, 0);
        for (int q = 0; q < d; q++) {
            double* z = &Z[size_t(q) * N];
            z[rk + q] = 1;
            applyQ(z);
        }
    }
    void applyQ(double* z) const {  // z <- Q z  (first rk reflectors)
        for (int k = rk - 1; k >= 0; k--) {
            double s = z[k];
            for (int i = k + 1; i < N; i++) s += B[size_t(i) * M + k] * z[i];
            s *= tau[k];
            z[k] -= s;
            for (int i = k + 1; i < N; i++) z[i] -= s * B[size_t(i) * M + k];
        }
    }
    // chord-Newton projection with the current factorisation
    bool project(double* y, int maxit = 12, double tol = 3e-13) {
        double prev = 1e300, rt[M], z[N];
        for (int it = 0; it < maxit; it++) {
            ev->res(y, rt);
            double m = 0;
            for (int k = 0; k < M; k++) m = nmax(m, std::fabs(rt[k]));
            if (!(m < 1e2)) return false;
            if (m < tol) return true;
            if (it > 1 && m > 0.6 * prev) return m < 1e-10;
            prev = m;
            for (int k = 0; k < rk; k++) {
                double w = -rt[pm[k]];
                for (int j = 0; j < k; j++) w -= B[size_t(j) * M + k] * z[j];
                z[k] = w / B[size_t(k) * M + k];
            }
            for (int i = rk; i < N; i++) z[i] = 0;
            applyQ(z);
            for (int i = 0; i < N; i++) y[i] += z[i];
        }
        return false;
    }
    static void ef(const double* th, double* g2) {
        double x[NX], c[S], q[S];
        PM::tox(th, x);
        g2[0] = -1.0 / 15, g2[1] = -1.0 / 18;
        for (int i = 0; i < S; i++) {
            c[i] = q[i] = 0;
            for (int j = 0; j < i; j++) c[i] += x[ia(i, j)], q[i] += x[ia(i, j)] * c[j] * c[j];
            g2[0] += x[NAX + i] * c[i] * q[i], g2[1] += x[NAX + i] * c[i] * c[i] * q[i];
        }
    }
    double obj(const double* y, Metrics* mo = nullptr) {
        double x[NX];
        PM::tox(y, x);
        const Metrics m = metrics<S, P, Q>(x, &en);
        if (mo) *mo = m;
        const double mc = m.max_coeff();
        if (opt.mode == 0) { Metrics k = m; k.e_cl = std::max(k.e_cl, 1e-4); return fitness(k); }  // floor: do not chase order p+1
        if (opt.mode == 1) return m.istab_s - 0.5 * std::max(0.0, mc - opt.cap);
        if (opt.mode == 2) return -mc;
        return -std::log10(m.e_cl) - 0.5 * std::max(0.0, mc - opt.cap);
    }
};

template <int P2> bool finish(const double* y, const char* tag, ErrNorm<S, P, Q>* en) {
    std::vector<Q128> t(y, y + NT);
    Record R;
    double last;
#if PREL
    if (!finalize_module<S, P2, Q, PX, PI0, PRM>(t.data(), R, 1e-30, &last)) return false;
#else
    if (!finalize_guided<S, P2, Q, PX, PI0, PRM>(y, R, 1e-30, &last)) return false;
#endif
    double xd[NX];
    for (int i = 0; i < NX; i++) xd[i] = double(R.x[i]);
    static thread_local ErrNorm<S, P2, Q> e2;
    R.m = metrics<S, P2, Q>(xd, &e2);
#if !PREL
    R.dim = solution_dim<S, P2, Q>(xd);
#endif
    R.strategy = std::string(PREL ? "structured(C2,D1,aux-rank1,module-relations)-manifold-walk:" : PRM ? "structured(C2,D1,aux-rank1)-manifold-walk:" : PX ? "structured-manifold-walk:" : "manifold-walk:") + tag;
    if (R.m.max_coeff() > 30 || fitness(R.m) < opt.minsave) return true;
    std::lock_guard<std::mutex> lk(mu);
    nsol[P2 & 7]++;
    writer.put(F_POOL, std::string(reinterpret_cast<const char*>(xd), sizeof xd));
    writer.put(F_JSONL, json_line(R));
    std::printf("[%6.1fs] PEP(%d,%d,%d) %-10s res=%.1e maxc=%.3f I/s=%.4f Ecl=%.2e fit=%.3f dim=%d\n", omp_get_wtime() - t0, S, P2, Q, tag, R.res_max, R.m.max_coeff(), R.m.istab_s, R.m.e_cl, fitness(R.m), R.dim);
    std::fflush(stdout);
    return true;
}

int main(int argc, char** argv) {
    for (int i = 1; i + 1 < argc; i += 2) {
        std::string k = argv[i], v = argv[i + 1];
        if (k == "--in") opt.in = v;
        else if (k == "--pool") opt.pool = v;
        else if (k == "--mode") opt.mode = std::stoi(v);
        else if (k == "--time") opt.time = std::stod(v);
        else if (k == "--threads") opt.threads = std::stoi(v);
        else if (k == "--seed") opt.seed = std::stoull(v);
        else if (k == "--cap") opt.cap = std::stod(v);
        else if (k == "--both") opt.both = std::stoi(v);
        else if (k == "--it") opt.it = std::stoi(v);
        else if (k == "--sig0") opt.sig0 = std::stod(v);
        else if (k == "--minsave") opt.minsave = std::stod(v);
        else if (k == "--verbose") opt.verbose = std::stoi(v);
        else { std::fprintf(stderr, "unknown option %s\n", k.c_str()); return 2; }
    }
    std::ifstream f(opt.in);
    std::vector<std::vector<double>> X;
    std::string line, tok;
    while (std::getline(f, line)) {
        std::istringstream is(line);
        is >> tok;
        std::vector<double> x(NX);
        bool ok = true;
        for (auto& v : x) ok &= bool(is >> v);
        if (ok) X.push_back(x);
    }
    if (X.empty()) return std::puts("no start points"), 1;
    std::filesystem::create_directories(opt.pool);
    char pn[300];
    const long tag = long(std::time(nullptr)) % 100000000L * 100 + long(getpid()) % 100;
    std::snprintf(pn, sizeof pn, "%s/pool_%d_%d_%d.%ld.bin", opt.pool.c_str(), S, P, Q, tag);
    F_POOL = writer.open(pn, "wb");
    std::snprintf(pn, sizeof pn, "%s/sol_%d_%d_%d.%ld.jsonl", opt.pool.c_str(), S, P, Q, tag);
    F_JSONL = writer.open(pn, "wb");
    writer.start();
    t0 = omp_get_wtime();
    std::map<int, long> dims;
    double bestg = 1e9;
#pragma omp parallel num_threads(opt.threads)
    {
        auto W = std::make_unique<Walker>(opt.seed * 7919 + 104729ull * omp_get_thread_num());
        double y[N], yt[N], x0[NX], g2[2];
        for (long w = omp_get_thread_num(); omp_get_wtime() - t0 < opt.time; w++) {
            const auto& xs = X[w % X.size()];
            for (int i = 0; i < NX; i++) x0[i] = xs[i];
            PM::fromx(x0, y);
#if PREL
            double sg[2];
            module_lambda<S, double>(x0, y + NT, sg);
#endif
            if (lm_polish<double, Em>(*W->ev, y, 60, 1e-14) > 1e-9) continue;
            W->factor(y, 0);
            const int rk = W->rk, d = N - rk;
#pragma omp critical
            nwalk++, dims[d]++;
            if (d < 1 || d > 12) continue;
            const bool again = w >= long(X.size());
            // random displacement on the manifold for repeated starts
            if (again)
                for (int k = 0; k < 6; k++) {
                    const double sg_ = 0.06 * W->g.u();
                    for (int i = 0; i < N; i++) yt[i] = y[i];
                    for (int q = 0; q < d; q++) { const double a = sg_ * W->g.n(); for (int i = 0; i < N; i++) yt[i] += a * W->Z[size_t(q) * N + i]; }
                    if (W->project(yt)) std::copy(yt, yt + N, y), W->factor(y, rk);
                }
            if (opt.mode == 8) {
                const int nf = (P >= 5 || opt.both) ? 2 : 1, f0 = P >= 5 ? 1 : 0;  // P = 4: e5 (and f6) ; P = 5: f6 only
                const int m = P >= 5 ? 1 : nf;
                double D = 0.02, gn = 1e9;
                Walker::ef(y, g2);
                auto norm = [&](const double* v) { double s = 0; for (int k = 0; k < m; k++) s += v[f0 + k] * v[f0 + k]; return std::sqrt(s); };
                gn = norm(g2);
                int st = 0;
                for (; st < opt.it && gn > 1e-9 && D > 1e-8 && omp_get_wtime() - t0 < opt.time; st++) {
                    std::vector<double> G(size_t(m) * d);
                    for (int q = 0; q < d; q++) {
                        double a[2], b[2];
                        const double h = 1e-5;
                        for (int i = 0; i < N; i++) yt[i] = y[i] + h * W->Z[size_t(q) * N + i];
                        Walker::ef(yt, a);
                        for (int i = 0; i < N; i++) yt[i] = y[i] - h * W->Z[size_t(q) * N + i];
                        Walker::ef(yt, b);
                        for (int k = 0; k < m; k++) G[size_t(k) * d + q] = (a[f0 + k] - b[f0 + k]) / (2 * h);
                    }
                    double K[2][2] = {{0, 0}, {0, 0}}, u[2] = {0, 0};
                    for (int a = 0; a < m; a++) for (int b = 0; b < m; b++) for (int q = 0; q < d; q++) K[a][b] += G[size_t(a) * d + q] * G[size_t(b) * d + q];
                    if (m == 1) u[0] = -g2[f0] / (K[0][0] + 1e-30);
                    else {
                        const double e = 1e-12 * (K[0][0] + K[1][1]), det = (K[0][0] + e) * (K[1][1] + e) - K[0][1] * K[1][0];
                        u[0] = -((K[1][1] + e) * g2[0] - K[0][1] * g2[1]) / det, u[1] = -(-K[1][0] * g2[0] + (K[0][0] + e) * g2[1]) / det;
                    }
                    std::vector<double> dl(d, 0);
                    double nn = 0;
                    for (int q = 0; q < d; q++) { for (int a = 0; a < m; a++) dl[q] += G[size_t(a) * d + q] * u[a]; nn += dl[q] * dl[q]; }
                    nn = std::sqrt(nn);
                    const double sc = nn > D ? D / nn : 1.0;
                    for (int i = 0; i < N; i++) yt[i] = y[i];
                    for (int q = 0; q < d; q++) for (int i = 0; i < N; i++) yt[i] += sc * dl[q] * W->Z[size_t(q) * N + i];
                    double g3[2], mx = 0;
                    bool ok = W->project(yt);
                    if (ok) {
                        Walker::ef(yt, g3);
                        for (int i = 0; i < NT; i++) mx = nmax(mx, std::fabs(yt[i]));
                        ok = norm(g3) < gn && mx < 40;
                    }
                    if (ok) {
                        std::copy(yt, yt + N, y), g2[0] = g3[0], g2[1] = g3[1], gn = norm(g2), D = std::min(0.1, D * 1.5);
                        W->factor(y, rk);
                    } else D *= 0.3;
                }
#pragma omp critical
                {
                    bestg = std::min(bestg, gn);
                    if (opt.verbose && gn > 1e-6) {
                        double x9[NX], c9[S], mc = 0, gap = 1e9;
                        PM::tox(y, x9);
                        for (int i = 0; i < NX; i++) mc = std::max(mc, std::fabs(x9[i]));
                        for (int i = 0; i < S; i++) { c9[i] = 0; for (int j = 0; j < i; j++) c9[i] += x9[ia(i, j)]; for (int j = 0; j < i; j++) gap = std::min(gap, std::fabs(c9[i] - c9[j])); }
                        std::printf("   stuck after %4d steps: e5=%+.3e f6=%+.3e trust=%.1e max|x|=%.2f c-gap=%.1e | c =", st, g2[0], g2[1], D, mc, gap);
                        for (int i = 0; i < S; i++) std::printf(" %.3f", c9[i]);
                        std::printf("\n");
                    }
                }
                if (gn < 1e-6) {
                    if (P >= 5 || opt.both) finish<6>(y, "f6->0", &W->en);
                    else finish<5>(y, "e5->0", &W->en);
                }
                continue;
            }
            // evolution strategy on the manifold
            double fb = W->obj(y), sig = opt.sig0;
            int fail = 0;
            for (int it = 0; it < opt.it && fail < 400 && omp_get_wtime() - t0 < opt.time; it++) {
                for (int i = 0; i < N; i++) yt[i] = y[i];
                for (int q = 0; q < d; q++) { const double a = sig * W->g.n(); for (int i = 0; i < N; i++) yt[i] += a * W->Z[size_t(q) * N + i]; }
                bool ok = W->project(yt);
                double fn = -1e300;
                if (ok) fn = W->obj(yt);
                if (ok && fn > fb) {
                    fail = fn > fb + 1e-6 ? 0 : fail + 1;
                    fb = fn, std::copy(yt, yt + N, y), W->factor(y, rk), sig = std::min(0.2, sig * 1.6);
                } else sig = std::max(sig * 0.9, 1e-7), fail++;
            }
            char tg[40];
            std::snprintf(tg, sizeof tg, "mode%d", opt.mode);
            finish<P>(y, tg, &W->en);
        }
    }
    writer.finish();
    std::printf("PEP(%d,%d,%d) mode %d: %ld walks from %zu starts, solutions by order p: 4:%ld 5:%ld 6:%ld ; manifold dimensions:", S, P, Q, opt.mode, nwalk, X.size(), nsol[4], nsol[5], nsol[6]);
    for (auto& [k, c] : dims) std::printf(" %d:%ld", k, c);
    if (opt.mode == 8) std::printf(" ; smallest |defect| reached %.2e", bestg);
    std::printf("\n");
}
