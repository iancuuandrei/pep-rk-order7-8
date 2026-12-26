// Reads tableaux x (hex floats) on stdin, prints residual + Jacobian of all three forms.
// Driven by verify_against_polisher.py.   Compile-time problem: -DPS -DPP -DPQ
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <vector>

#include "pep_eval.hpp"
using namespace pep;

template <class T> static double todbl(T x) { return double(x); }

template <class E, class T> static void dump(const char* tag, const std::vector<double>& xd, bool jac) {
    auto ev = std::make_unique<E>();
    std::vector<T> x(E::N), r(E::M);
    for (int i = 0; i < E::N; i++) x[i] = T(xd[i]);
    std::vector<T> Jv(size_t(E::M) * E::N);
    auto J = reinterpret_cast<T(*)[E::N]>(Jv.data());
    ev->resjac(x.data(), r.data(), J);
    std::printf("%s %d %d\n", tag, E::M, E::N);
    for (int k = 0; k < E::M; k++) std::printf("%a ", todbl(r[k]));
    std::printf("\n");
    if (jac)
        for (int k = 0; k < E::M; k++) {
            for (int v = 0; v < E::N; v++) std::printf("%a ", todbl(J[k][v]));
            std::printf("\n");
        }
}

template <class E, class E1> static void dump_v8(const char* tag, const std::vector<double>& xd) {
    // lane k holds x*(1+k*0): all lanes must agree with the scalar code
    auto ev = std::make_unique<E>();
    alignas(64) static V8 x[E::N], r[E::M], J[E::M][E::N];
    for (int i = 0; i < E::N; i++) x[i] = bc<V8>(xd[i]);
    ev->resjac(x, r, J);
    std::printf("%s %d %d\n", tag, E::M, E::N);
    for (int k = 0; k < E::M; k++) std::printf("%a ", r[k][5]);
    std::printf("\n");
    for (int k = 0; k < E::M; k++) {
        for (int v = 0; v < E::N; v++) std::printf("%a ", J[k][v][5]);
        std::printf("\n");
    }
}

int main() {
    constexpr int N = PS * (PS + 1) / 2;
    std::vector<double> x(N);
    char buf[128];
    while (true) {
        for (int i = 0; i < N; i++) {
            if (std::scanf("%127s", buf) != 1) return 0;
            x[i] = std::strtod(buf, nullptr);
        }
        dump<EvalR<double, PS, PP, PQ>, double>("R64", x, true);
        dump<EvalR<Q128, PS, PP, PQ>, Q128>("R128", x, true);
        dump<EvalH<double, PS, PP, PQ>, double>("H64", x, true);
        dump<EvalS<double, PS, PP, PQ>, double>("S64", x, true);
        dump<EvalS<Q128, PS, PP, PQ>, Q128>("S128", x, true);
        dump_v8<EvalS<V8, PS, PP, PQ>, void>("SV8", x);
        std::printf("END\n");
        std::fflush(stdout);
    }
}
