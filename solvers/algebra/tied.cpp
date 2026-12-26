// tied.cpp -- PEP(s,>=6,8) in the "tied node" class (THEORY_REPORT, section tied nodes).
//
// Class:  b2=b3=0, a_i2=0 (i>=4), C(2) (rows>=3), C(3) (rows>=4), D(1), c_s=1,
//         c_{s-1}=c_j for one j in {4..s-2}   and   D(2) on every column except s-1 and j, i.e.
//         eps := A^T(bc)-b(1-c^2)/2 = kappa (e_{s-1}-e_j),  kappa = b_{s-1}(1-c_{s-1})^2/2.
// Reason: for theta=0 the defect eps must annihilate 1,c,..,c^5,Ac^3,Ac^4,cAc^3,A^2c^3 and eps_s=0,
// eps_{s-1}!=0; with distinct nodes this needs too many stages, with one repeated node the polynomial
// part is free.
//
// Everything is explicit in  (c_4..c_{s-3}, [c_{s-2} from quadrature if needed], b_{s-1}, free row entries).
// Residuals (s=10: 8 unknowns, 7 equations, p=7: +1):
//   rho_{s-1}=rho_j, sigma_{s-1}=sigma_j, (A rho)_{s-1}=(A rho)_j, (A^T zeta)_3=0, (A^T A^T eps)_3=0,
//   zeta.rho=0, 3 zeta.c^4 = 4 eta.c^3,   [p=7: zeta.c^3=0]
//
//   g++ -O3 -march=native -std=gnu++17 -fopenmp "-Wa,-muse-unaligned-vector-move" -o tied.exe tied.cpp
//   tied --s 10 --p 6 --tmax 60 --threads 14 --out logs/tied_1068.jsonl
#include <omp.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>

using C = std::complex<double>;
static const int SM = 14;
static double re(double x) { return x; }
static double re(const C& x) { return x.real(); }

struct Cfg {
    int s = 10, p = 6, j = 4;
    int nn() const { return s - 5; }                  // distinct inner nodes c_4..c_{s-2}
    int extra() const { return std::max(0, 8 - (s - 3)); }  // quadrature conditions beyond interpolation (order 8)
    // free row entries: rows 7..s-2, row i has i-6 free entries (a_i3 known, two pivots a_i4,a_i5)
    int nfree() const {
        int n = 0;
        for (int i = 7; i <= s - 2; ++i) n += i - 6;
        return n;
    }
    int nmu() const { return std::max(0, nn() - 3 - 2); }  // extra kernel directions when there are >5 inner nodes
    int nx() const { return nn() - extra() + 1 + nmu() + nfree(); }
    int nr() const { return 7 + (p >= 7 ? 1 : 0); }
};

template <class T>
struct Tab {
    T A[SM][SM], b[SM], c[SM];
};

// 2x2 solve helper: u*p1+v*p2=r1, u*p1^2+v*p2^2=r2
template <class T>
static void two(const T& p1, const T& p2, const T& r1, const T& r2, T& u, T& v) {
    T d = p2 - p1;
    u = (r1 * p2 - r2) / (p1 * d);
    v = (r2 - r1 * p1) / (p2 * d);
}

template <class T>
static bool build(const Cfg& K, const T* x, Tab<T>& M) {
    const int s = K.s, j = K.j, n = K.nn();
    T* c = M.c;
    for (int i = 0; i < SM; ++i) {
        M.b[i] = M.c[i] = T(0);
        for (int k = 0; k < SM; ++k) M.A[i][k] = T(0);
    }
    int q = 0;
    std::vector<T> z(n);
    const int nf = n - K.extra();
    for (int i = 0; i < nf; ++i) z[i] = x[q++];
    if (K.extra() == 1) {  // last node from  int s(s-1) prod(s-z_i) ds = 0
        std::vector<T> e(n, T(0));  // coefficients of prod_{i<n-1}(s-z_i), ascending
        std::vector<T> P(1, T(1));
        for (int i = 0; i < n - 1; ++i) {
            std::vector<T> N(P.size() + 1, T(0));
            for (size_t m = 0; m < P.size(); ++m) N[m + 1] += P[m], N[m] -= z[i] * P[m];
            P = N;
        }
        T M0(0), M1(0);
        for (size_t m = 0; m < P.size(); ++m) {
            M0 += P[m] * (-1.0 / ((m + 2.0) * (m + 3.0)));
            M1 += P[m] * (-1.0 / ((m + 3.0) * (m + 4.0)));
        }
        z[n - 1] = M1 / M0;
    } else if (K.extra() > 1)
        return false;
    for (int i = 0; i < n; ++i) c[4 + i] = z[i];
    c[1] = T(0);
    c[s] = T(1);
    c[s - 1] = c[j];
    c[3] = c[4] * (2.0 / 3.0);
    c[2] = c[3] * (2.0 / 3.0);
    // node weights
    std::vector<T> nd(1, T(0));
    for (auto& v : z) nd.push_back(v);
    nd.push_back(T(1));
    const int m = (int)nd.size();
    std::vector<T> B(m);
    for (int i = 0; i < m; ++i) {
        std::vector<T> P(1, T(1));
        T den(1);
        for (int k = 0; k < m; ++k) {
            if (k == i) continue;
            std::vector<T> N(P.size() + 1, T(0));
            for (size_t t = 0; t < P.size(); ++t) N[t + 1] += P[t], N[t] -= nd[k] * P[t];
            P = N;
            den *= nd[i] - nd[k];
        }
        T I(0);
        for (size_t t = 0; t < P.size(); ++t) I += P[t] * (1.0 / (t + 1.0));
        B[i] = I / den;
    }
    T* b = M.b;
    b[1] = B[0];
    for (int i = 0; i < n; ++i) b[4 + i] = B[1 + i];
    b[s] = B[m - 1];
    b[s - 1] = x[q++];
    b[j] -= b[s - 1];
    // kernel stage 3
    std::vector<T> w(n, T(1));
    for (int i = 0; i < n; ++i)
        for (int k = 0; k < n; ++k)
            if (k != i) w[i] *= z[i] - z[k];
    auto& A = M.A;
    A[3][2] = c[3] * c[3] / (c[2] * 2.0);
    A[4][3] = c[4] * 0.75;
    T u, v;
    two(c[3], c[4], c[5] * c[5] * 0.5, c[5] * c[5] * c[5] * (1.0 / 3), u, v);
    A[5][3] = u;
    A[5][4] = v;
    // X_i = (t0 + t1 z + t2 z^2 ..)/w_i,  moments 0,1,2 vanish  -> degree <= n-4
    const int nt = std::max(1, n - 3);
    std::vector<T> t(nt, T(0));
    for (int k = 2; k < nt; ++k) t[k] = x[q++];
    auto val = [&](int i) { return A[4 + i][3] * B[1 + i] * (1.0 - z[i]) * w[i]; };
    T r4 = val(0), r5 = val(1);
    for (int k = 2; k < nt; ++k) r4 -= t[k] * std::pow(z[0], k), r5 -= t[k] * std::pow(z[1], k);
    if (nt < 2) return false;
    t[1] = (r5 - r4) / (z[1] - z[0]);
    t[0] = r4 - t[1] * z[0];
    for (int i = 2; i < n; ++i) {
        T X(0), pw(1);
        for (int k = 0; k < nt; ++k) X += t[k] * pw, pw *= z[i];
        A[4 + i][3] = X / (w[i] * B[1 + i] * (1.0 - z[i]));
    }
    for (int i = 6; i <= s - 2; ++i) {
        T r1 = c[i] * c[i] * 0.5 - A[i][3] * c[3], r2 = c[i] * c[i] * c[i] * (1.0 / 3) - A[i][3] * c[3] * c[3];
        for (int k = 6; k < i; ++k) {
            A[i][k] = x[q++];
            r1 -= A[i][k] * c[k];
            r2 -= A[i][k] * c[k] * c[k];
        }
        two(c[4], c[5], r1, r2, u, v);
        A[i][4] = u;
        A[i][5] = v;
    }
    const T kap = b[s - 1] * (1.0 - c[s - 1]) * (1.0 - c[s - 1]) * 0.5;
    for (int k = 3; k <= s - 2; ++k) {
        T r = b[k] * (1.0 - c[k]) * (1.0 - c[k]) * 0.5;
        if (k == j) r += kap;
        for (int i = k + 1; i <= s - 2; ++i) r -= b[i] * (1.0 - c[i]) * A[i][k];
        A[s - 1][k] = r / (b[s - 1] * (1.0 - c[s - 1]));
    }
    for (int k = 3; k <= s - 1; ++k) {
        T r = b[k] * (1.0 - c[k]);
        for (int i = k + 1; i <= s - 1; ++i) r -= b[i] * A[i][k];
        A[s][k] = r / b[s];
    }
    A[2][1] = c[2];
    for (int i = 3; i <= s; ++i) {
        T r = c[i];
        for (int k = 2; k < i; ++k) r -= A[i][k];
        A[i][1] = r;
    }
    return true;
}

template <class T>
static bool residual(const Cfg& K, const T* x, T* F, Tab<T>& M) {
    if (!build(K, x, M)) return false;
    const int s = K.s, j = K.j;
    auto& A = M.A;
    T *b = M.b, *c = M.c;
    T c3[SM], c4[SM], rho[SM], sig[SM], Ar[SM], ze[SM], et[SM];
    for (int i = 1; i <= s; ++i) c3[i] = c[i] * c[i] * c[i], c4[i] = c3[i] * c[i];
    for (int i = 1; i <= s; ++i) {
        T r = -c4[i] * 0.25, g = -c4[i] * c[i] * 0.2;
        for (int k = 1; k < i; ++k) r += A[i][k] * c3[k], g += A[i][k] * c4[k];
        rho[i] = r;
        sig[i] = g;
    }
    for (int i = 1; i <= s; ++i) {
        T r(0);
        for (int k = 1; k < i; ++k) r += A[i][k] * rho[k];
        Ar[i] = r;
    }
    for (int k = 1; k <= s; ++k) {
        T z = b[k] * (c3[k] - 1.0) * (1.0 / 3), e = b[k] * (c4[k] - 1.0) * 0.25;
        for (int i = k + 1; i <= s; ++i) z += b[i] * c[i] * c[i] * A[i][k], e += b[i] * c3[i] * A[i][k];
        ze[k] = z;
        et[k] = e;
    }
    int m = 0;
    F[m++] = rho[s - 1] - rho[j];
    F[m++] = sig[s - 1] - sig[j];
    F[m++] = Ar[s - 1] - Ar[j];
    T r4(0), r5(0), r6(0), r7(0), r8(0);
    for (int k = 4; k <= s; ++k) r4 += ze[k] * A[k][3];
    for (int k = 4; k <= s - 2; ++k) r5 += (A[s - 1][k] - (k < j ? A[j][k] : T(0))) * A[k][3];
    for (int k = 1; k <= s; ++k) {
        if (k == 2 || k == 3) continue;
        r6 += ze[k] * rho[k];
        r7 += ze[k] * c4[k] * 3.0 - et[k] * c3[k] * 4.0;
        r8 += ze[k] * c3[k];
    }
    F[m++] = r4 * 8.0;
    F[m++] = r5;
    F[m++] = r6 * 200.0;
    F[m++] = r7 * 40.0;
    if (K.p >= 7) F[m++] = r8 * 40.0;
    return true;
}

static bool lsq(std::vector<double> J, std::vector<double> r, int m, int n, double mu, std::vector<double>& d) {
    // (J^T J + mu D) d = -J^T r  through QR of the stacked matrix (Householder)
    std::vector<double> S((m + n) * n, 0.0), y(m + n, 0.0);
    for (int i = 0; i < m; ++i) {
        for (int k = 0; k < n; ++k) S[i * n + k] = J[i * n + k];
        y[i] = -r[i];
    }
    for (int k = 0; k < n; ++k) {
        double cn = 0;
        for (int i = 0; i < m; ++i) cn += J[i * n + k] * J[i * n + k];
        S[(m + k) * n + k] = std::sqrt(mu * std::max(cn, 1e-12));
    }
    const int M = m + n;
    for (int k = 0; k < n; ++k) {
        double nr = 0;
        for (int i = k; i < M; ++i) nr += S[i * n + k] * S[i * n + k];
        nr = std::sqrt(nr);
        if (!(nr > 0) || !std::isfinite(nr)) return false;
        double al = S[k * n + k] > 0 ? -nr : nr;
        std::vector<double> v(M - k);
        for (int i = k; i < M; ++i) v[i - k] = S[i * n + k];
        v[0] -= al;
        double vv = 0;
        for (double t : v) vv += t * t;
        if (vv == 0) continue;
        for (int c = k; c < n; ++c) {
            double dt = 0;
            for (int i = k; i < M; ++i) dt += v[i - k] * S[i * n + c];
            dt *= 2 / vv;
            for (int i = k; i < M; ++i) S[i * n + c] -= dt * v[i - k];
        }
        double dt = 0;
        for (int i = k; i < M; ++i) dt += v[i - k] * y[i];
        dt *= 2 / vv;
        for (int i = k; i < M; ++i) y[i] -= dt * v[i - k];
    }
    d.assign(n, 0);
    for (int k = n - 1; k >= 0; --k) {
        double t = y[k];
        for (int c = k + 1; c < n; ++c) t -= S[k * n + c] * d[c];
        d[k] = t / S[k * n + k];
    }
    return true;
}

// rows from the four linear residuals (indices 0,1,3,6) by regularised least squares at fixed nodes / split / mu
static void init_rows(const Cfg& K, std::vector<double>& x) {
    const int n = K.nx(), nf = K.nfree(), q0 = n - nf, m = K.nr();
    const int L[5] = {0, 1, 3, 6, 7};
    const int nl = K.p >= 7 ? 5 : 4;
    Tab<double> M;
    std::vector<double> F0(m), F1(m), J(nl * nf), r(nl), d;
    if (!residual(K, x.data(), F0.data(), M)) return;
    for (int k = 0; k < nf; ++k) {
        std::vector<double> y = x;
        y[q0 + k] += 1.0;
        residual(K, y.data(), F1.data(), M);
        for (int i = 0; i < nl; ++i) J[i * nf + k] = F1[L[i]] - F0[L[i]];
    }
    for (int i = 0; i < nl; ++i) {
        double s = 0;
        for (int k = 0; k < nf; ++k) s += J[i * nf + k] * J[i * nf + k];
        s = 1 / (std::sqrt(s) + 1e-300);
        for (int k = 0; k < nf; ++k) J[i * nf + k] *= s;
        r[i] = F0[L[i]] * s;
    }
    if (lsq(J, r, nl, nf, 1e-10, d))
        for (int k = 0; k < nf; ++k)
            if (std::isfinite(d[k])) x[q0 + k] += d[k];
}

static std::string arg(int argc, char** argv, const char* k, const char* d) {
    for (int i = 1; i + 1 < argc; ++i)
        if (!std::strcmp(argv[i], k)) return argv[i + 1];
    return d;
}

int main(int argc, char** argv) {
    Cfg K0;
    K0.s = atoi(arg(argc, argv, "--s", "10").c_str());
    K0.p = atoi(arg(argc, argv, "--p", "6").c_str());
    double tmax = atof(arg(argc, argv, "--tmax", "30").c_str());
    int threads = atoi(arg(argc, argv, "--threads", "12").c_str());
    long seed = atol(arg(argc, argv, "--seed", "1").c_str());
    int only = atoi(arg(argc, argv, "--j", "0").c_str());
    int maxsol = atoi(arg(argc, argv, "--maxsol", "1000").c_str());
    double amax = atof(arg(argc, argv, "--amax", "300").c_str());
    int vp = atoi(arg(argc, argv, "--vp", "1").c_str());        // 1: rows from variable projection, repeated after every accepted step (2)
    double lo = atof(arg(argc, argv, "--lo", "0.02").c_str()), hi = atof(arg(argc, argv, "--hi", "0.98").c_str());
    int fixphi = atoi(arg(argc, argv, "--fixphi", "1").c_str());  // b_{s-1} is a free parameter of the family: keep it fixed
    std::string out = arg(argc, argv, "--out", "");
    FILE* fo = out.empty() ? nullptr : fopen(out.c_str(), "a");
    omp_set_num_threads(threads);
    auto t0 = std::chrono::steady_clock::now();
    auto el = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    printf("tied-node class: s=%d p=%d q=8, unknowns %d, residuals %d\n", K0.s, K0.p, K0.nx(), K0.nr());
    long starts = 0, hits = 0;
    std::vector<double> finals;
    std::vector<long> hj(SM, 0), sj(SM, 0);
#pragma omp parallel
    {
        std::mt19937_64 rng(seed * 7919 + omp_get_thread_num());
        std::uniform_real_distribution<double> U(0, 1);
        std::normal_distribution<double> N(0, 1);
        std::vector<double> loc;
        while (el() < tmax && hits < maxsol) {
            Cfg K = K0;
            K.j = only ? only : 4 + (int)(U(rng) * (K.s - 5));
            const int n = K.nx(), m = K.nr();
            std::vector<double> x(n), xn, d;
            for (int i = 0; i < n; ++i) x[i] = 0.6 * N(rng);
            for (int i = 0; i < K.nn() - K.extra(); ++i) x[i] = lo + (hi - lo) * U(rng);
            x[K.nn() - K.extra()] = 0.3 * N(rng);
            Tab<double> M;
            Tab<C> Mc;
            std::vector<double> F(m), Fn(m), J(m * n);
            auto val = [&](const std::vector<double>& y, std::vector<double>& G) {
                if (!residual(K, y.data(), G.data(), M)) return 1e300;
                double ss = 0;
                for (double g : G) ss += g * g;
                double mx = 0;
                for (int i = 1; i <= K.s; ++i) {
                    mx = std::max(mx, std::fabs(M.b[i]));
                    for (int k = 1; k < i; ++k) mx = std::max(mx, std::fabs(M.A[i][k]));
                }
                if (!(mx < amax)) return 1e300;
                return std::isfinite(ss) ? ss : 1e300;
            };
            if (vp) init_rows(K, x);
            double ss = val(x, F);
#pragma omp atomic
            ++starts;
#pragma omp atomic
            ++sj[K.j];
            if (ss > 1e299) continue;
            double mu = 1e-2;
            int stall = 0;
            for (int it = 0; it < 300 && ss > 1e-30; ++it) {
                std::vector<C> xc(n), Fc(m);
                for (int k = 0; k < n; ++k) {
                    for (int i = 0; i < n; ++i) xc[i] = x[i];
                    xc[k] = C(x[k], 1e-40);
                    residual(K, xc.data(), Fc.data(), Mc);
                    for (int i = 0; i < m; ++i) J[i * n + k] = Fc[i].imag() / 1e-40;
                }
                if (fixphi)
                    for (int i = 0; i < m; ++i) J[i * n + K.nn() - K.extra()] = 0;
                bool ok = false;
                double old = ss;
                for (int tr = 0; tr < 10; ++tr) {
                    if (lsq(J, F, m, n, mu, d)) {
                        xn = x;
                        double nd = 0;
                        for (int i = 0; i < n; ++i) nd = std::max(nd, std::fabs(d[i]));
                        double sc = nd > 1.5 ? 1.5 / nd : 1.0;
                        for (int i = 0; i < n; ++i) xn[i] += sc * d[i];
                        if (vp == 2) init_rows(K, xn);
                        double sn = val(xn, Fn);
                        if (sn < ss) {
                            x = xn;
                            F = Fn;
                            ss = sn;
                            mu = std::max(mu * 0.15, 1e-15);
                            ok = true;
                            break;
                        }
                    }
                    mu = std::min(mu * 6, 1e8);
                }
                if (!ok) break;
                stall = ss > 0.7 * old ? stall + 1 : 0;
                if (stall > 40) break;
            }
            loc.push_back(std::sqrt(ss));
            if (ss < 1e-24) {
                val(x, F);
                // singular values of J (Jacobi on J J^T) for the local dimension
                std::vector<double> G(m * m, 0.0);
                std::vector<double> rn(m, 0.0);
                for (int i = 0; i < m; ++i) {
                    for (int k = 0; k < n; ++k) rn[i] += J[i * n + k] * J[i * n + k];
                    rn[i] = std::sqrt(rn[i]) + 1e-300;
                }
                for (int i = 0; i < m; ++i)
                    for (int k = 0; k < m; ++k)
                        for (int t = 0; t < n; ++t) G[i * m + k] += J[i * n + t] * J[k * n + t] / rn[i] / rn[k];
                for (int sw = 0; sw < 60; ++sw)
                    for (int a = 0; a < m; ++a)
                        for (int bb = a + 1; bb < m; ++bb) {
                            double g = G[a * m + bb];
                            if (std::fabs(g) < 1e-18) continue;
                            double th = 0.5 * std::atan2(2 * g, G[a * m + a] - G[bb * m + bb]), co = std::cos(th), si = std::sin(th);
                            for (int t = 0; t < m; ++t) {
                                double p1 = G[a * m + t], q1 = G[bb * m + t];
                                G[a * m + t] = co * p1 + si * q1;
                                G[bb * m + t] = -si * p1 + co * q1;
                            }
                            for (int t = 0; t < m; ++t) {
                                double p1 = G[t * m + a], q1 = G[t * m + bb];
                                G[t * m + a] = co * p1 + si * q1;
                                G[t * m + bb] = -si * p1 + co * q1;
                            }
                        }
                std::vector<double> ev(m);
                for (int i = 0; i < m; ++i) ev[i] = G[i * m + i];
                std::sort(ev.rbegin(), ev.rend());
                int rank = 0;
                for (double e : ev) rank += e > 1e-14 * ev[0];
                double mx = 0;
                for (int i = 1; i <= K.s; ++i) {
                    mx = std::max(mx, std::fabs(M.b[i]));
                    for (int k = 1; k < i; ++k) mx = std::max(mx, std::fabs(M.A[i][k]));
                }
#pragma omp critical
                {
                    ++hits;
                    ++hj[K.j];
                    if (hits <= 12) {
                        printf("  HIT j=%d |F|=%.1e max=%.3f dim=%d smallest ev=%.1e  c:", K.j, std::sqrt(ss), mx, n - rank, ev[m - 1]);
                        for (int i = 1; i <= K.s; ++i) printf(" %.4f", M.c[i]);
                        printf("  b:");
                        for (int i = 1; i <= K.s; ++i) printf(" %.4f", M.b[i]);
                        printf("\n");
                        fflush(stdout);
                    }
                    if (fo) {
                        fprintf(fo, "{\"s\":%d,\"p\":%d,\"q\":8,\"struct\":\"tied%d\",\"max\":%.6g,\"res\":1e-13,\"nullity\":%d,\"x\":[", K.s, K.p, K.j, mx, n - rank);
                        bool first = true;
                        for (int i = 1; i <= K.s; ++i)
                            for (int k = 1; k < i; ++k) fprintf(fo, "%s%.17g", first ? "" : ",", M.A[i][k]), first = false;
                        for (int i = 1; i <= K.s; ++i) fprintf(fo, ",%.17g", M.b[i]);
                        fprintf(fo, "]}\n");
                        fflush(fo);
                    }
                }
            }
        }
#pragma omp critical
        finals.insert(finals.end(), loc.begin(), loc.end());
    }
    std::sort(finals.begin(), finals.end());
    auto q = [&](double f) { return finals.empty() ? -1.0 : finals[(size_t)(f * (finals.size() - 1))]; };
    printf("%ld starts, %ld hits, %.1fs, %.0f starts/s; best=%.2e q1%%=%.1e q10%%=%.1e q50%%=%.1e\n", starts, hits, el(), starts / el(), q(0), q(.01), q(.1), q(.5));
    for (int k = 4; k < K0.s - 1; ++k) printf("   j=%d: %ld hits / %ld starts\n", k, hj[k], sj[k]);
    if (fo) fclose(fo);
}
