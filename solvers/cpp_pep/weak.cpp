// weak: SVD anatomy of a near point in quad: sigma_i, u_i.r, needed displacement |u_i.r|/sigma_i, and dominant variables
#include <fstream>
#include <sstream>
#include "pep_common.hpp"
using namespace pep;
constexpr int S = PS, P = PP, Q = PQ;
using E = EvalS<Q128, S, P, Q, PX, PI0>;
constexpr int N = E::N, NA = E::NA, M = E::M;
int main(int argc, char** argv) {
    std::ifstream f(argv[1]);
    std::string line;
    for (int k = 0; k <= atoi(argv[2]); k++) std::getline(f, line);
    std::istringstream is(line);
    double c;
    is >> c;
    std::vector<Q128> x(N), r(M), J(size_t(M) * N), sv(N), V(size_t(N) * N), U(size_t(N) * M);
    for (auto& v : x) { double d; is >> d; v = d; }
    auto ev = std::make_unique<E>();
    double cc = lm_polish<Q128, E>(*ev, x.data(), argc > 3 ? atoi(argv[3]) : 30, 1e-33);
    ev->resjac(x.data(), r.data(), reinterpret_cast<Q128(*)[N]>(J.data()));
    jacobi_svd<Q128>(J.data(), M, N, sv.data(), V.data(), U.data());
    std::printf("|r|=%.3e\n", cc);
    auto nm = [&](int v) { char b[20]; if (v >= NA) std::snprintf(b, 20, "b%d", v - NA + 1); else { int i = 1; while (ia(i + 1, 0) <= v) i++; std::snprintf(b, 20, "a%d,%d", i + 1, v - ia(i, 0) + 1); } return std::string(b); };
    for (int i = std::max(0, N - 26); i < N; i++) {
        Q128 p = 0;
        for (int k = 0; k < M; k++) p += U[size_t(i) * M + k] * r[k];
        std::vector<int> o(N);
        for (int v = 0; v < N; v++) o[v] = v;
        std::sort(o.begin(), o.end(), [&](int a, int b) { return fabsq(V[size_t(i) * N + a]) > fabsq(V[size_t(i) * N + b]); });
        std::printf("  sv[%2d]=%.2e  u.r=%+.2e  move=%.2e  ", i, double(sv[i]), double(p), sv[i] > 0 ? std::fabs(double(p / sv[i])) : 0.0);
        for (int k = 0; k < 5; k++) std::printf(" %s:%+.2f", nm(o[k]).c_str(), double(V[size_t(i) * N + o[k]]));
        std::printf("\n");
    }
}
