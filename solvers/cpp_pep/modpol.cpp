// modpol: check EvalM's Jacobian (finite differences in quad), then polish points on the module-augmented system.
//   modpol_S_P_Q_xT iI rR  file  threads  maxlines  pooldir     (file: "<res> x..." lines, decimal strings of any precision)
#include <omp.h>
#include <unistd.h>

#include <ctime>
#include <fstream>
#include <sstream>

#include "pep_module.hpp"
using namespace pep;
constexpr int S = PS, P = PP, Q = PQ;
using Em = EvalM<Q128, S, P, Q, PX, PI0, PRM>;
using PM = Param<S, PRM>;
constexpr int N = PM::NX, NT = PM::N;
int main(int argc, char** argv) {
    std::ifstream f(argv[1]);
    const int th = atoi(argv[2]), maxl = atoi(argv[3]);
    const std::string pool = argv[4];
    std::vector<std::vector<Q128>> X;
    std::string line, tok;
    while (int(X.size()) < maxl && std::getline(f, line)) {
        std::istringstream is(line);
        is >> tok;
        std::vector<Q128> x(N);
        bool ok = true;
        for (auto& v : x) ok &= bool(is >> tok), v = strtoflt128(tok.c_str(), nullptr);
        if (ok) X.push_back(x);
    }
    if (!X.empty()) {  // Jacobian self-test
        auto em = std::make_unique<Em>();
        std::vector<Q128> y(Em::N), r(Em::M), J(size_t(Em::M) * Em::N), rp(Em::M), rm(Em::M);
        PM::fromx(X[0].data(), y.data());
        Rng g(5);
        for (int i = 0; i < Em::N; i++) y[i] = (i < NT ? y[i] : Q128(0)) + Q128(0.1 * g.n());
        em->resjac(y.data(), r.data(), reinterpret_cast<Q128(*)[Em::N]>(J.data()));
        double e = 0;
        const Q128 h = 1e-11;
        for (int v = 0; v < Em::N; v++) {
            auto z = y;
            z[v] += h, em->res(z.data(), rp.data()), z[v] -= 2 * h, em->res(z.data(), rm.data());
            for (int k = 0; k < Em::M; k++) e = nmax(e, double(fabsq((rp[k] - rm[k]) / (2 * h) - J[size_t(k) * Em::N + v])));
        }
        std::printf("Jacobian self-test: max|J - FD| = %.1e (%d rows, %d unknowns)\n", e, Em::M, Em::N);
    }
    char pn[300];
    const long tag = long(std::time(nullptr)) % 100000000L * 100 + long(getpid()) % 100;
    AsyncWriter w;
    std::snprintf(pn, sizeof pn, "%s/pool_%d_%d_%d.%ld.bin", pool.c_str(), S, P, Q, tag);
    const int fb = w.open(pn, "wb");
    std::snprintf(pn, sizeof pn, "%s/sol_%d_%d_%d.%ld.jsonl", pool.c_str(), S, P, Q, tag);
    const int fj = w.open(pn, "wb");
    w.start();
    int nsol = 0;
#pragma omp parallel for num_threads(th) schedule(dynamic, 1)
    for (size_t k = 0; k < X.size(); k++) {
        std::vector<Q128> t(NT);
        PM::fromx(X[k].data(), t.data());
        Record R;
        double last, sig[2];
        const bool ok = finalize_module<S, P, Q, PX, PI0, PRM>(t.data(), R, 1e-30, &last, nullptr, sig);
        ErrNorm<S, P, Q> en;
        double xd[N], mv = 0;
        for (int i = 0; i < N; i++) xd[i] = double(R.x[i]), mv = nmax(mv, std::fabs(double(R.x[i] - X[k][i])));
        R.m = metrics<S, P, Q>(xd, &en);
        R.strategy = "structured(C2,D1,aux-rank1)-varpro-LM+module-relations-q128";
#pragma omp critical
        {
            std::printf("%s line %2zu: defects %.1e %.1e  |F|=%.1e moved %.1e  referee=%.1e maxc=%.3f I/s=%.4f Ecl=%.3e dim=%d\n", ok ? "SOLUTION " : "         ", k, sig[0], sig[1], last, mv, R.res_max, R.m.max_coeff(), R.m.istab_s, R.m.e_cl, R.dim);
            std::fflush(stdout);
            if (ok) nsol++, w.put(fb, std::string(reinterpret_cast<const char*>(xd), sizeof xd)), w.put(fj, json_line(R));
        }
    }
    w.finish();
    std::printf("PEP(%d,%d,%d): %d of %zu points are exact solutions\n", S, P, Q, nsol, X.size());
}
