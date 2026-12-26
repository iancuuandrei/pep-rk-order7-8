// modsv: singular values of the module-augmented Jacobian and the residual components u_i.F at a point (before/after polishing)
#include <fstream>
#include <sstream>
#include "pep_module.hpp"
using namespace pep;
constexpr int S = PS, P = PP, Q = PQ;
using Em = EvalM<Q128, S, P, Q, PX, PI0, PRM>;
using PM = Param<S, PRM>;
constexpr int N = Em::N, M = Em::M, NT = Em::NT;
int main(int argc, char** argv) {
    std::ifstream f(argv[1]);
    std::string line, tok;
    for (int k = 0; k <= atoi(argv[2]); k++) std::getline(f, line);
    std::istringstream is(line);
    is >> tok;
    std::vector<Q128> x(PM::NX), y(N), r(M), J(M * N), sv(N), V(N * N), U(N * M);
    for (auto& v : x) is >> tok, v = strtoflt128(tok.c_str(), nullptr);
    PM::fromx(x.data(), y.data());
    double sg[2];
    module_lambda<S, Q128>(x.data(), &y[NT], sg);
    std::printf("relation defects %.2e %.2e   lambda:", sg[0], sg[1]);
    for (int k = 0; k < KLAM; k++) std::printf(" %+.5f", double(y[NT + k]));
    auto em = std::make_unique<Em>();
    if (argc > 3) std::printf("\nafter %d LM: |F| = %.3e", atoi(argv[3]), lm_polish<Q128, Em>(*em, y.data(), atoi(argv[3]), 2e-33));
    em->resjac(y.data(), r.data(), reinterpret_cast<Q128(*)[N]>(J.data()));
    jacobi_svd<Q128>(J.data(), M, N, sv.data(), V.data(), U.data());
    double a = 0, b = 0;
    for (int k = 0; k < Em::MI; k++) a = nmax(a, double(fabsq(r[k])));
    for (int k = Em::MI; k < M; k++) b = nmax(b, double(fabsq(r[k])));
    std::printf("\nmax raw row %.2e, max relation row %.2e\n", a, b);
    for (int i = N - 22; i < N; i++) {
        Q128 p = 0;
        for (int k = 0; k < M; k++) p += U[i * M + k] * r[k];
        std::printf("  sv[%2d] = %.2e   u.F = %+.2e   step %.1e\n", i, double(sv[i] / sv[0]), double(p), double(fabsq(p) / sv[i]));
    }
}
