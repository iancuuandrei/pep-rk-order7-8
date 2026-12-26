// dimq: local dimension of the solution variety from a __float128 SVD (gap between true zeros ~1e-28 and small-but-nonzero
// singular values).  stdin: one solution per line, N decimal strings.   dimq_S_P_Q [print]
#include <iostream>
#include <sstream>
#include "pep_common.hpp"
using namespace pep;
constexpr int S = PS, P = PP, Q = PQ;
using E = EvalS<Q128, S, P, Q>;
constexpr int N = E::N, M = E::M;
int main(int argc, char**) {
    std::string line;
    auto ev = std::make_unique<E>();
    int k = 0;
    while (std::getline(std::cin, line)) {
        std::istringstream is(line);
        std::vector<Q128> x(N), r(M), J(size_t(M) * N), sv(N), V(size_t(N) * N);
        std::string t;
        bool ok = true;
        for (auto& v : x) { ok &= bool(is >> t); v = strtoflt128(t.c_str(), nullptr); }
        if (!ok) continue;
        lm_polish<Q128, E>(*ev, x.data(), 40, 1e-33);
        ev->resjac(x.data(), r.data(), reinterpret_cast<Q128(*)[N]>(J.data()));
        double rn = 0;
        for (auto& v : r) rn = std::max(rn, double(fabsq(v)));
        jacobi_svd<Q128>(J.data(), M, N, sv.data(), V.data());
        int best = 0;
        double g = 0;   // largest log-gap below 1e-3
        for (int i = 1; i < N; i++) {
            const double a = std::log10(double(sv[i - 1] / sv[0]) + 1e-60), b = std::log10(double(sv[i] / sv[0]) + 1e-60);
            if (a - b > g && b < -6) g = a - b, best = i;
        }
        const double last = double(sv[N - 1] / sv[0]);
        const int dim = (g > 4) ? N - best : (last > 1e-20 ? 0 : -1);
        std::printf("sol %d: |r|_max=%.1e  dim=%d (gap %.1f decades, smallest nonzero sv %.1e, largest zero %.1e)\n", k++, rn, dim, g, dim > 0 ? double(sv[best - 1] / sv[0]) : last, dim > 0 ? double(sv[best] / sv[0]) : 0.0);
        if (argc > 1) { for (int i = std::max(0, N - 24); i < N; i++) std::printf(" %.0e", double(sv[i] / sv[0])); std::printf("\n"); }
        std::fflush(stdout);
    }
}
