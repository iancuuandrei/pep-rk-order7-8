// dblsvd: second-order anatomy of a (double) root in structured coordinates, __float128.
//   dblsvd_S_P_Q_xT iI rR  file.hend line
// Singular values of J(theta*), left null space U0, right null space V0, quadratic forms  Q_k = V0^T (u_k . F'') V0.
// Double root <=> all Q_k are multiples of one square (l.y)^2 ; l = critical direction (printed as change of c, b, beta, alpha).
#include <fstream>
#include <sstream>

#include "pep_homotopy.hpp"
using namespace pep;
constexpr int S = PS, P = PP, Q = PQ;
using HM = Homotopy<S, P, Q, PX, PI0, PRM>;
using E = HM::E;
using PM = HM::PM;
constexpr int NT = HM::NT, M = HM::M, N = HM::N;
int main(int argc, char** argv) {
    std::ifstream f(argv[1]);
    std::string line, tok;
    for (int k = 0; k <= atoi(argv[2]); k++) std::getline(f, line);
    std::istringstream is(line);
    is >> tok;
    Vq x(N), t(NT);
    for (auto& v : x) is >> tok, v = strtoflt128(tok.c_str(), nullptr);
    PM::fromx(x.data(), t.data());
    auto ev = std::make_unique<E>();
    auto jac = [&](const Vq& th, Vq& J) { Vq r(M); J.assign(size_t(M) * NT, 0); ev->resjac(th.data(), r.data(), reinterpret_cast<Q128(*)[NT]>(J.data())); double m = 0; for (auto& v : r) m = nmax(m, double(fabsq(v))); return m; };
    Vq J, sv(NT), V(size_t(NT) * NT), U(size_t(NT) * M);
    std::printf("max|F| = %.2e\n", jac(t, J));
    jacobi_svd<Q128>(J.data(), M, NT, sv.data(), V.data(), U.data());
    std::printf("sv/sv0:");
    for (int i = 0; i < NT; i++) std::printf(" %.0e", double(sv[i] / sv[0]));
    int rk = NT;
    double g = 0;
    for (int i = 1; i < NT; i++) { const double a = std::log10(double(sv[i - 1] / sv[i])); if (sv[i] / sv[0] < 1e-6 && a > g) g = a, rk = i; }
    if (argc > 3) rk = atoi(argv[3]);
    const int d = NT - rk;
    std::printf("\nrank %d, null dimension %d (gap %.1f decades)\n", rk, d, g);
    // F'' on the null space: columns H_ab = d/dv_a (J v_b); remove the part in range(J) and solve the 2nd-order forms
    const Q128 h = 1e-11;
    std::vector<Vq> H;  // d*(d+1)/2 vectors in R^M, projected on the left null space
    std::vector<std::pair<int, int>> ab;
    for (int a = 0; a < d; a++) {
        Vq tp = t, tm = t, Jp, Jm;
        for (int i = 0; i < NT; i++) tp[i] += h * V[size_t(rk + a) * NT + i], tm[i] -= h * V[size_t(rk + a) * NT + i];
        jac(tp, Jp), jac(tm, Jm);
        for (int b = a; b < d; b++) {
            Vq w(M, 0);
            for (int k = 0; k < M; k++) for (int i = 0; i < NT; i++) w[k] += (Jp[size_t(k) * NT + i] - Jm[size_t(k) * NT + i]) / (2 * h) * V[size_t(rk + b) * NT + i];
            for (int pass = 0; pass < 2; pass++)
                for (int q = 0; q < rk; q++) {
                    Q128 s = 0;
                    for (int k = 0; k < M; k++) s += U[size_t(q) * M + k] * w[k];
                    for (int k = 0; k < M; k++) w[k] -= s * U[size_t(q) * M + k];
                }
            H.push_back(w), ab.push_back({a, b});
        }
    }
    // critical space = range of the sum of squares of all forms; tangent space of the reduced variety = its complement
    if (argc > 4) {
        std::vector<double> G(size_t(d) * d, 0), e(d), Ve(size_t(d) * d), UU(size_t(d) * d);
        auto at = [&](int a, int b) { if (a > b) std::swap(a, b); int j = 0; for (int i = 0; i < a; i++) j += d - i; return j + b - a; };
        double big = 0;
        for (auto& w : H) for (auto& v : w) big = std::max(big, std::fabs(double(v)));
        for (int a = 0; a < d; a++) for (int b = 0; b < d; b++) for (int c = 0; c < d; c++) for (int k = 0; k < M; k++) G[size_t(a) * d + b] += double(H[at(a, c)][k]) / big * double(H[at(c, b)][k]) / big;
        jacobi_svd<double>(G.data(), d, d, e.data(), Ve.data(), UU.data());
        std::printf("critical space spectrum:");
        for (int i = 0; i < d; i++) std::printf(" %.1e", e[i]);
        std::printf("\n");
        FILE* g2 = std::fopen(argv[4], "w");
        auto put = [&](const Vq& th) { Vq xx(N); PM::tox(th.data(), xx.data()); std::fprintf(g2, "0"); for (auto& v : xx) { char q[60]; quadmath_snprintf(q, sizeof q, "%.36Qg", v); std::fprintf(g2, " %s", q); } std::fputc('\n', g2); };
        put(t);
        for (int z = 0; z < d; z++) {
            Vq dir(NT, 0), tp = t, tm = t;
            for (int a = 0; a < d; a++) for (int i = 0; i < NT; i++) dir[i] += Q128(Ve[size_t(z) * d + a]) * V[size_t(rk + a) * NT + i];
            for (int i = 0; i < NT; i++) tp[i] += h * dir[i], tm[i] -= h * dir[i];
            put(tp), put(tm);
        }
        std::fclose(g2);
    }
    // SVD of the M x d(d+1)/2 matrix of forms: number of independent quadratic conditions
    const int nf = int(H.size());
    Vq F(size_t(M) * nf), s2(nf), W(size_t(nf) * nf), U2(size_t(nf) * M);
    for (int k = 0; k < M; k++) for (int j = 0; j < nf; j++) F[size_t(k) * nf + j] = H[j][k] * (ab[j].first == ab[j].second ? Q128(1) : Q128(2));
    jacobi_svd<Q128>(F.data(), M, nf, s2.data(), W.data(), U2.data());
    std::printf("independent quadratic conditions, sv:");
    for (int j = 0; j < std::min(nf, 8); j++) std::printf(" %.1e", double(s2[j]));
    std::printf("\n");
    for (int q = 0; q < 3 && q < nf && s2[q] > 1e-9; q++) {
        std::vector<double> A(size_t(d) * d), e(d), Ve(size_t(d) * d);
        for (int j = 0; j < nf; j++) {
            const double v = double(W[size_t(q) * nf + j]) * (ab[j].first == ab[j].second ? 1.0 : 0.5);
            A[size_t(ab[j].first) * d + ab[j].second] = A[size_t(ab[j].second) * d + ab[j].first] = v;
        }
        std::vector<double> UU(size_t(d) * d);
        jacobi_svd<double>(A.data(), d, d, e.data(), Ve.data(), UU.data());
        std::printf(" form %d: |eigenvalues|", q);
        for (int i = 0; i < d; i++) std::printf(" %.2e", e[i]);
        std::printf("\n");
        // critical direction
        for (int z = 0; z < d && z < 2 && e[z] > 1e-6; z++) {
            Vq dir(NT, 0), xp(N), xm(N);
            for (int a = 0; a < d; a++) for (int i = 0; i < NT; i++) dir[i] += Q128(Ve[size_t(z) * d + a]) * V[size_t(rk + a) * NT + i];
            Vq tp = t, tm = t;
            for (int i = 0; i < NT; i++) tp[i] += h * dir[i], tm[i] -= h * dir[i];
            PM::tox(tp.data(), xp.data()), PM::tox(tm.data(), xm.data());
            std::printf("  direction %d:\n", z);
            for (int i = 1; i <= S; i++) {
                double dc = 0;
                std::printf("   ");
                if (i < S) for (int j = 0; j < i; j++) { const double v = double((xp[ia(i, j)] - xm[ia(i, j)]) / (2 * h)); dc += v; std::printf(" %+.4f", v); }
                else for (int j = 0; j < S; j++) std::printf(" %+.4f", double((xp[N - S + j] - xm[N - S + j]) / (2 * h)));
                if (i < S) std::printf("   | dc=%+.4f", dc);
                std::printf("\n");
            }
        }
    }
}
