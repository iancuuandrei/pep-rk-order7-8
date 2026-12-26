// rescue: __float128 continuation of the lowest non-converged minima (near_S_P_Q.txt lines "|r| x...").
// Regular zeros converge quadratically at once; singular zeros are followed with the non-monotone watchdog LM.
//   rescue_S_P_Q  file  [threads] [maxlines] [macro rounds] [K] [pooldir]
#include <omp.h>
#include <unistd.h>

#include <ctime>
#include <fstream>
#include <sstream>

#include "pep_common.hpp"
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
using E = EvalG<Q128, S, P, Q, PX, PI0, PRM>;  // continuation runs in the structured coordinates when PX / PRM are set
using Er = EvalR<Q128, S, P, Q>;
using PM = Param<S, PRM>;
constexpr int NT = E::N, N = PM::NX, NA = PM::NAX;
int main(int argc, char** argv) {
    std::ifstream f(argv[1]);
    const int th = argc > 2 ? atoi(argv[2]) : 16, maxl = argc > 3 ? atoi(argv[3]) : 40, rounds = argc > 4 ? atoi(argv[4]) : 6, K = argc > 5 ? atoi(argv[5]) : 6;
    const std::string pool = argc > 6 ? argv[6] : "pool";
    std::vector<std::vector<double>> X;
    std::string line;
    while (int(X.size()) < maxl && std::getline(f, line)) {
        std::istringstream is(line);
        double c;
        is >> c;
        std::vector<double> x(N);
        bool ok = true;
        for (auto& v : x) ok &= bool(is >> v);
        if (ok) X.push_back(x);
    }
    char pn[300];
    const long tag = long(std::time(nullptr)) % 100000000L * 100 + long(getpid()) % 100;
    AsyncWriter w;
    std::snprintf(pn, sizeof pn, "%s/pool_%d_%d_%d.%ld.bin", pool.c_str(), S, P, Q, tag);
    const int fb = w.open(pn, "wb");
    std::snprintf(pn, sizeof pn, "%s/sol_%d_%d_%d.%ld.jsonl", pool.c_str(), S, P, Q, tag);
    const int fj = w.open(pn, "wb");
    w.start();
    std::vector<std::vector<Q128>> Y(X.size());
    std::vector<double> R1(X.size());
    int nsol = 0;
#pragma omp parallel for num_threads(th) schedule(dynamic, 1)
    for (size_t k = 0; k < X.size(); k++) {
        auto ev = std::make_unique<E>();
        ErrNorm<S, P, Q> en;
        std::vector<Q128> x(X[k].begin(), X[k].end()), t(NT), r(E::M);
        PM::fromx(x.data(), t.data());
        ev->res(t.data(), r.data());
        double r0 = 0;
        for (auto& v : r) r0 += double(v * v);
        r0 = std::sqrt(r0);
        double c = lm_polish<Q128, E>(*ev, t.data(), 60, 2e-33);
        std::string hist;
        int rd = 0;
        for (double prev = c; rd < rounds && c > 2e-33; rd++) {
            c = watchdog_polish<Q128, E>(*ev, t.data(), 40, 2e-33, K);
            char hb[20];
            std::snprintf(hb, sizeof hb, " %.0e", c);
            hist += hb;
            if (c > 0.97 * prev) break;
            prev = c;
        }
        PM::tox(t.data(), x.data());
        Y[k] = x, R1[k] = c;
        double xd[N], cs[S], gap = 1e9;
        for (int i = 0; i < N; i++) xd[i] = double(x[i]);
        for (int i = 0; i < S; i++) {
            cs[i] = 0;
            for (int j = 0; j < i; j++) cs[i] += xd[ia(i, j)];
            for (int j = 0; j < i; j++) gap = std::min(gap, std::fabs(cs[i] - cs[j]));
        }
        Record R;
        const bool ok = referee_gate<S, P, Q>(x, R, 1e-28);
        Metrics m = metrics<S, P, Q>(xd, &en);
        const int dim = solution_dim<S, P, Q>(xd);
#pragma omp critical
        {
            std::printf("%s line %2zu: |r| %.2e -> %.2e  maxc=%.3f min c-gap=%.1e res_referee=%.1e I/s=%.4f Ecl=%.2e |%s\n", ok ? "SOLUTION " : "         ", k, r0, c,
                        m.max_coeff(), gap, R.res_max, m.istab_s, m.e_cl, hist.c_str());
            std::fflush(stdout);
            if (ok) {
                nsol++;
                R.m = m, R.dim = dim, R.strategy = PX || PRM ? "structured(C2,D1" + std::string(PRM ? ",aux" + std::to_string(PRM) + "-rank1" : "") + ")-varpro-LM+quad-rescue" : "varpro-LM+quad-rescue";
                w.put(fb, std::string(reinterpret_cast<const char*>(xd), sizeof xd));
                w.put(fj, json_line(R));
            }
        }
    }
    w.finish();
    std::printf("PEP(%d,%d,%d): %d of %zu near points are exact solutions\n", S, P, Q, nsol, X.size());
    // write the continued points back, so that the next call resumes from them
    if (FILE* g = std::fopen((std::string(argv[1]) + ".cont").c_str(), "w")) {
        for (size_t k = 0; k < X.size(); k++) {
            std::fprintf(g, "%.6e", R1[k]);
            for (int i = 0; i < N; i++) std::fprintf(g, " %.17g", double(Y[k][i]));
            std::fprintf(g, "\n");
        }
        std::fclose(g);
    }
}
