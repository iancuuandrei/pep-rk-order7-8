// Scalar utilities shared by the campaign solver and the manifold optimiser:
// RNG, stability polynomial, method metrics, high-precision LM polish, JSON output.
#pragma once
#include <algorithm>
#include <chrono>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <filesystem>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#include "pep_linalg.hpp"

namespace pep {

struct Rng {  // xoshiro256++
    uint64_t s[4];
    explicit Rng(uint64_t seed) {
        for (auto& v : s) {
            seed += 0x9E3779B97F4A7C15ull;
            uint64_t z = seed;
            z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
            z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
            v = z ^ (z >> 31);
        }
    }
    static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    uint64_t next() {
        uint64_t r = rotl(s[0] + s[3], 23) + s[0], t = s[1] << 17;
        s[2] ^= s[0], s[3] ^= s[1], s[1] ^= s[2], s[0] ^= s[3], s[2] ^= t, s[3] = rotl(s[3], 45);
        return r;
    }
    double u() { return (next() >> 11) * 0x1.0p-53; }
    double u(double a, double b) { return a + (b - a) * u(); }
    int k(int n) { return int(u() * n); }
    double n() {  // Box-Muller, one value
        double a = u(), b = u();
        return std::sqrt(-2 * std::log(a + 1e-300)) * std::cos(6.283185307179586 * b);
    }
    double logu(double a, double b) { return std::exp(u(std::log(a), std::log(b))); }
};

// ------------------------------------------------------------------ stability on the imaginary axis
// |R(iy)|^2 - 1 = sum_m d_m y^{2m};  same definition as referee/oracle.py compute_exact_stability
template <class T, int S> void stab_alphas(const T* x, T* al) {
    constexpr int NA = S * (S - 1) / 2;
    T v[S], w[S];
    for (int i = 0; i < S; i++) v[i] = T(1);
    al[0] = T(1);
    for (int k = 1; k <= S; k++) {
        T s = 0;
        for (int i = 0; i < S; i++) s += x[NA + i] * v[i];
        al[k] = s;
        for (int i = 0; i < S; i++) {
            w[i] = 0;
            for (int j = 0; j < i; j++) w[i] += x[ia(i, j)] * v[j];
        }
        for (int i = 0; i < S; i++) v[i] = w[i];
    }
}
template <class T> void stab_d(const T* a, int s, T* d) {
    for (int m = 1; m <= s; m++) {
        T acc = 0;
        for (int j = std::max(0, 2 * m - s); j <= std::min(s, 2 * m); j++) {
            int k = 2 * m - j;
            T z = a[j] * a[k];
            acc += (((j - k) / 2) % 2 == 0) ? z : -z;
        }
        d[m] = acc;
    }
}
// Real roots in (0, X) of sum_{k=0}^n a[k] x^k (ascending), in increasing order.  The critical points come from the derivative by
// recursion, so every root lies in an interval where the polynomial is monotone: close pairs cannot be missed.
inline int poly_roots(const double* a, int n, double X, double* out) {
    if (n < 1) return 0;
    double da[24], cr[24];
    for (int k = 1; k <= n; k++) da[k - 1] = k * a[k];
    const int nc = poly_roots(da, n - 1, X, cr);
    auto f = [&](double x) {
        double r = a[n];
        for (int k = n - 1; k >= 0; k--) r = r * x + a[k];
        return r;
    };
    double lo = 0, fl = a[0];
    int m = 0;
    for (int i = 0; i <= nc; i++) {
        const double hi = i < nc ? cr[i] : X, fh = f(hi);
        if ((fl < 0) != (fh < 0)) {
            double u = lo, v = hi;
            for (int it = 0; it < 80 && v - u > 1e-16 * v; it++) {
                const double w = 0.5 * (u + v);
                ((f(w) < 0) == (fl < 0) ? u : v) = w;
            }
            out[m++] = 0.5 * (u + v);
        }
        lo = hi, fl = fh;
    }
    return m;
}
// I_stab from d[m0..s] (d[1..m0-1] vanish by construction): sqrt of the smallest positive root of sum d_m x^{m-m0}; 0 when
// d_{m0} > 0; the search ends at I = 2s.  An interior maximum that only just fails to cross zero (relative margin 1e-9) counts as
// a crossing, so the value is a safe lower bound at a tangency.
inline double istab_from_d(const double* d, int s, int m0) {
    if (!(d[m0] < 0)) return 0.0;
    const int n = s - m0;
    const double X = 4.0 * s * s;
    if (n < 1) return 2.0 * s;
    double da[24], cr[24];
    for (int k = 1; k <= n; k++) da[k - 1] = k * d[m0 + k];
    const int nc = poly_roots(da, n - 1, X, cr);
    double lo = 0;
    for (int i = 0; i <= nc; i++) {
        const double hi = i < nc ? cr[i] : X;
        auto f = [&](double x, double& sc) {
            double r = d[s];
            sc = std::fabs(r);
            for (int m = s - 1; m >= m0; m--) r = r * x + d[m], sc = sc * x + std::fabs(d[m]);
            return r;
        };
        double sc, fh = f(hi, sc);
        if (fh > 0) {
            double u = lo, v = hi;
            for (int it = 0; it < 80 && v - u > 1e-16 * v; it++) {
                const double w = 0.5 * (u + v);
                (f(w, sc) > 0 ? v : u) = w;
            }
            return std::sqrt(u);
        }
        if (i < nc && fh > -1e-9 * sc) return std::sqrt(hi);
        lo = hi;
    }
    return 2.0 * s;
}

struct Metrics {
    double istab = 0, istab_s = 0, dlead = 0, maxA = 0, maxb = 0, maxc = 0, e_pep = 1, e_cl = 1, fit = -99;
    double max_coeff() const { return std::max(maxA, maxb); }
};

// leading error norms with the referee's weights (e_pep only available for q < 8)
template <int S, int P, int Q> struct ErrNorm {
    static constexpr int Q1 = Q < 8 ? Q + 1 : 8;
    std::unique_ptr<EvalR<double, S, Q1, Q1>> evq = std::make_unique<EvalR<double, S, Q1, Q1>>();
    std::unique_ptr<EvalR<double, S, Q1 - 1, Q1>> evp = std::make_unique<EvalR<double, S, Q1 - 1, Q1>>();
    double r[EvalR<double, S, Q1 - 1, Q1>::M + tb::NT];
    void operator()(const double* x, Metrics& m) {
        evp->res(x, r);  // classical residuals up to Q1-1, then PEP rows of order Q1
        double s = 0;
        for (int t = tb::ORD_BEG[P + 1]; t < tb::ORD_BEG[P + 2]; t++) {
            double z = (evp->u[t] - 1.0 / tb::GAMMA[t]) / tb::SIGMA[t];
            s += z * z;
        }
        m.e_cl = std::sqrt(s);
        if (Q < 8) {
            s = 0;
            using E = EvalR<double, S, Q1 - 1, Q1>;
            for (int k = E::NCL; k < E::M; k++) s += r[k] * r[k];
            m.e_pep = std::sqrt(s);
        } else
            m.e_pep = 1.0;
    }
};

// arena/archive.py composite_fitness
inline double fitness(const Metrics& m) {
    double f = 4.0 * std::min(m.istab_s, 1.0) - 2.5 * std::log10(std::max(m.max_coeff(), 1.0));
    f -= 0.8 * std::log10(std::max(m.e_pep, 1e-16)) + 0.4 * std::log10(std::max(m.e_cl, 1e-16));
    return f;
}
template <int S, int P, int Q> Metrics metrics(const double* x, ErrNorm<S, P, Q>* en) {
    Metrics m;
    constexpr int NA = S * (S - 1) / 2;
    for (int i = 0; i < NA; i++) m.maxA = std::max(m.maxA, std::fabs(x[i]));
    for (int i = 0; i < S; i++) m.maxb = std::max(m.maxb, std::fabs(x[NA + i]));
    double al[S + 1], d[S + 1];
    stab_alphas<double, S>(x, al);
    stab_d<double>(al, S, d);
    const int m0 = Q / 2 + 1;
    if (m0 <= S) {
        m.dlead = d[m0];
        m.istab = istab_from_d(d, S, m0);
    }
    m.istab_s = m.istab / S;
    if (en) (*en)(x, m);
    m.fit = fitness(m);
    return m;
}

// ------------------------------------------------------------------ dense LM in scalar T (polish)
// Trust-region style LM on the augmented system [J; sqrt(mu) I] dx = [-r; 0] via Householder QR.
// Working with J instead of J^T J keeps singular values down to eps (not sqrt(eps)) usable, which is what
// lets it walk down *singular* solutions (sigma_min ~ sqrt|r|, linear rate 1/2) to the quad floor.
template <class T> struct QrLs {
    int m, n;
    std::vector<T> Q, tau;  // J = QR once per point
    std::vector<T> R, qtr;  // n x n upper, first n entries of Q^T(-r)
    void factor(const T* J, const T* r, int m_, int n_) {
        m = m_, n = n_;
        // column-major copy (contiguous columns)
        Q.assign(size_t(n + 1) * m, T(0));
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < n; j++) Q[size_t(j) * m + i] = J[size_t(i) * n + j];
            Q[size_t(n) * m + i] = -r[i];
        }
        const int k1 = std::min(m, n);
        R.assign(size_t(n) * n, T(0));
        qtr.assign(n, T(0));
        for (int k = 0; k < k1; k++) {
            T* c = &Q[size_t(k) * m];
            T s = 0;
            for (int i = k; i < m; i++) s += c[i] * c[i];
            T al = sqrtT(s);
            if (al == 0) continue;
            if (c[k] > 0) al = -al;
            const T v0 = c[k] - al, tk = -v0 / al;
            for (int i = k + 1; i < m; i++) c[i] /= v0;
            c[k] = al;
            for (int j = k + 1; j <= n; j++) {
                T* d = &Q[size_t(j) * m];
                T z = d[k];
                for (int i = k + 1; i < m; i++) z += c[i] * d[i];
                z *= tk;
                d[k] -= z;
                for (int i = k + 1; i < m; i++) d[i] -= z * c[i];
            }
        }
        for (int k = 0; k < k1; k++) {
            for (int j = k; j < n; j++) R[size_t(k) * n + j] = Q[size_t(j) * m + k];
            qtr[k] = Q[size_t(n) * m + k];
        }
    }
    // min |R dx - qtr|^2 + mu |dx|^2 : Givens-free, second Householder pass on [R; sqrt(mu) I]
    void solve(T mu, T* dx) {
        const T sm = sqrtT(mu);
        std::vector<T> A(R), B(size_t(n) * n, T(0)), y(qtr), z(n, T(0));
        for (int i = 0; i < n; i++) B[size_t(i) * n + i] = sm;
        for (int k = 0; k < n; k++) {
            // eliminate B[0..k][k] against A[k][k]
            T s = A[size_t(k) * n + k] * A[size_t(k) * n + k];
            for (int i = 0; i <= k; i++) s += B[size_t(i) * n + k] * B[size_t(i) * n + k];
            T al = sqrtT(s);
            if (al == 0) continue;
            if (A[size_t(k) * n + k] > 0) al = -al;
            const T v0 = A[size_t(k) * n + k] - al, tk = -v0 / al;
            for (int i = 0; i <= k; i++) B[size_t(i) * n + k] /= v0;
            A[size_t(k) * n + k] = al;
            for (int j = k + 1; j < n; j++) {
                T w = A[size_t(k) * n + j];
                for (int i = 0; i <= k; i++) w += B[size_t(i) * n + k] * B[size_t(i) * n + j];
                w *= tk;
                A[size_t(k) * n + j] -= w;
                for (int i = 0; i <= k; i++) B[size_t(i) * n + j] -= w * B[size_t(i) * n + k];
            }
            T w = y[k];
            for (int i = 0; i <= k; i++) w += B[size_t(i) * n + k] * z[i];
            w *= tk;
            y[k] -= w;
            for (int i = 0; i <= k; i++) z[i] -= w * B[size_t(i) * n + k];
        }
        for (int k = n - 1; k >= 0; k--) {
            T w = y[k];
            for (int j = k + 1; j < n; j++) w -= A[size_t(k) * n + j] * dx[j];
            const T d = A[size_t(k) * n + k];
            dx[k] = d != 0 ? w / d : T(0);
        }
    }
};
struct PolishInfo {
    int iters = 0;
    double r = 0, step = 0, mu = 0;
};
template <class T, class E> double lm_polish(E& ev, T* x, int maxit, double tol, double mu0 = 1e-6, PolishInfo* info = nullptr) {
    constexpr int N = E::N, M = E::M;
    std::vector<T> r(M), rt(M), Jv(size_t(M) * N), dx(N), xt(N);
    auto J = reinterpret_cast<T(*)[N]>(Jv.data());
    QrLs<T> qr;
    auto nrm2 = [](const std::vector<T>& v) {
        T s = 0;
        for (auto& z : v) s += z * z;
        return s;
    };
    const double mu_floor = std::is_same<T, Q128>::value ? 1e-66 : 1e-31;
    ev.resjac(x, r.data(), J);
    T c = nrm2(r);
    double mu = std::min(mu0, double(c) * 1e-2), step = 0;
    int it = 0, slow = 0;
    for (; it < maxit; it++) {
        const double c0 = double(c);
        if (std::sqrt(c0) < tol) break;
        qr.factor(Jv.data(), r.data(), M, N);
        bool ok = false;
        for (int tr = 0; tr < 40; tr++) {
            qr.solve(T(mu), dx.data());
            for (int j = 0; j < N; j++) xt[j] = x[j] + dx[j];
            ev.res(xt.data(), rt.data());
            T ct = nrm2(rt);
            if (ct < c) {
                step = 0;
                for (int j = 0; j < N; j++) step = std::max(step, std::fabs(double(dx[j]))), x[j] = xt[j];
                const double red = double(ct) / c0;
                c = ct;
                ok = true;
                mu = std::max(red < 0.3 ? mu * 0.05 : red < 0.7 ? mu * 0.5 : mu * 2, mu_floor);
                break;
            }
            mu = std::max(mu * 6, mu_floor * 100);
            if (mu > 1e6) break;
        }
        if (!ok) break;
        slow = double(c) > 0.9 * c0 ? slow + 1 : 0;
        if (slow > 25) break;
        ev.resjac(x, r.data(), J);
        c = nrm2(r);
    }
    if (info) info->iters = it, info->r = double(sqrtT(c)), info->step = step, info->mu = mu;
    return double(sqrtT(c));
}

// Watchdog LM: macro-step = K LM steps at a fixed damping mu WITHOUT monotonicity, then accept/reject on |r|.
// Lets the iterate make long moves along a curved canyon floor and fall back onto it (corrector steps)
// before |r| is compared; monotone LM is limited to steps ~ sqrt|r| there.
template <class T, class E>
double watchdog_polish(E& ev, T* x, int macro, double tol, int K = 4, bool verbose = false, double mu0 = 0, double max_step = 0.2) {
    constexpr int N = E::N, M = E::M;
    std::vector<T> r(M), Jv(size_t(M) * N), dx(N), y(N), best(N), rb(M);
    auto J = reinterpret_cast<T(*)[N]>(Jv.data());
    QrLs<T> qr0, qr;
    auto nrm = [](const std::vector<T>& v) {
        T s = 0;
        for (auto& z : v) s += z * z;
        return double(sqrtT(s));
    };
    ev.resjac(x, r.data(), J);
    double c = nrm(r);
    qr0.factor(Jv.data(), r.data(), M, N);
    double mu = mu0 > 0 ? mu0 : std::max(c * c, 1e-60);
    int fails = 0;
    for (int it = 0; it < macro && c > tol; it++) {
        for (int j = 0; j < N; j++) y[j] = x[j];
        double bc_ = 1e300, st = 0;
        for (int k = 0; k < K; k++) {
            if (k == 0) qr0.solve(T(mu), dx.data());
            else {
                ev.resjac(y.data(), r.data(), J);
                double ck = nrm(r);
                if (ck < bc_) bc_ = ck, best = y;
                if (!(ck < 1e3 * std::max(c, 1e-6)) || ck < tol) break;
                qr.factor(Jv.data(), r.data(), M, N);
                qr.solve(T(mu), dx.data());
            }
            double m = 0;
            for (int j = 0; j < N; j++) m = std::max(m, std::fabs(double(dx[j])));
            T sc = m > max_step ? T(max_step / m) : T(1);
            for (int j = 0; j < N; j++) y[j] += sc * dx[j];
            st = std::max(st, std::min(m, max_step));
        }
        ev.res(y.data(), r.data());
        double ck = nrm(r);
        if (ck < bc_) bc_ = ck, best = y;
        if (bc_ < c) {
            const double red = bc_ / c;
            for (int j = 0; j < N; j++) x[j] = best[j];
            ev.resjac(x, r.data(), J);
            c = nrm(r);
            qr0.factor(Jv.data(), r.data(), M, N);
            mu = std::max(mu * (red < 0.5 ? 0.02 : 0.2), 1e-66);
            fails = 0;
            if (verbose) std::printf("   macro %3d |r|=%.3e mu=%.1e step=%.1e\n", it, c, mu, st);
        } else {
            mu = std::max(mu * 7, 1e-64);
            if (++fails > 45) break;
        }
    }
    return c;
}

// ------------------------------------------------------------------ local geometry
template <int S, int P, int Q> int solution_dim(const double* x, double* sv_out = nullptr, double tol = 1e-9) {
    using E = EvalS<double, S, P, Q>;
    static thread_local std::unique_ptr<E> ev = std::make_unique<E>();
    std::vector<double> r(E::M), Jv(size_t(E::M) * E::N), sv(E::N), V(size_t(E::N) * E::N);
    ev->resjac(x, r.data(), reinterpret_cast<double(*)[E::N]>(Jv.data()));
    jacobi_svd<double>(Jv.data(), E::M, E::N, sv.data(), V.data());
    int rk = 0;
    for (int i = 0; i < E::N; i++) rk += sv[i] > tol * sv[0];
    if (sv_out)
        for (int i = 0; i < E::N; i++) sv_out[i] = sv[i];
    return E::N - rk;
}

// ------------------------------------------------------------------ output
inline std::string q2s(Q128 v) {
    char b[80];
    quadmath_snprintf(b, sizeof b, "%.35Qe", v);
    return b;
}
struct Record {
    int s, p, q, dim = -1;
    std::string strategy, file;
    double res_max, res_l2;
    Metrics m;
    std::vector<Q128> x;
};
inline std::string json_line(const Record& R) {
    std::string o;
    char bf[400];
    const int s = R.s, NA = s * (s - 1) / 2;
    auto add = [&](const char* fmt, auto... v) {
        std::snprintf(bf, sizeof bf, fmt, v...);
        o += bf;
    };
    add("{\"s\": %d, \"p\": %d, \"q\": %d, \"strategy\": \"%s\", \"island\": \"cpp_pep\", ", s, R.p, R.q, R.strategy.c_str());
    add("\"res_max\": %.6e, \"res_l2\": %.6e, \"max_coeff\": %.12g, ", R.res_max, R.res_l2, R.m.max_coeff());
    add("\"I_stab_per_s\": %.12g, \"I_stab\": %.12g, \"leading_pep_err\": %.6e, \"leading_classical_err\": %.6e, ", R.m.istab_s, R.m.istab, R.m.e_pep, R.m.e_cl);
    add("\"fitness\": %.6f, \"solution_manifold_dim\": %d, \"A\": [", R.m.fit, R.dim);
    for (int i = 0; i < s; i++) {
        o += i ? ", [" : "[";
        for (int j = 0; j < s; j++) o += std::string(j ? ", \"" : "\"") + (j < i ? q2s(R.x[ia(i, j)]) : std::string("0")) + "\"";
        o += "]";
    }
    o += "], \"b\": [";
    for (int i = 0; i < s; i++) o += std::string(i ? ", \"" : "\"") + q2s(R.x[NA + i]) + "\"";
    o += "]}\n";
    return o;
}

// All file output goes through one background thread: file operations on the /mnt/d mount take up to seconds
// on a loaded machine and must never run while a solver thread holds a lock.
struct AsyncWriter {
    std::mutex mu;
    std::condition_variable cv;
    std::deque<std::pair<int, std::string>> q;  // (file index, bytes)
    std::vector<FILE*> files;
    bool stop = false;
    std::thread th;
    int open(const std::string& path, const char* mode = "ab") {
        FILE* f = std::fopen(path.c_str(), mode);
        if (!f) std::fprintf(stderr, "cannot open %s\n", path.c_str());
        files.push_back(f);
        return int(files.size()) - 1;
    }
    void start() {
        th = std::thread([this] {
            std::unique_lock<std::mutex> lk(mu);
            while (true) {
                cv.wait_for(lk, std::chrono::seconds(2), [this] { return stop || q.size() > 64; });
                std::deque<std::pair<int, std::string>> w;
                w.swap(q);
                const bool st = stop;
                lk.unlock();
                for (auto& [k, s] : w)
                    if (files[k]) std::fwrite(s.data(), 1, s.size(), files[k]);
                for (FILE* f : files)
                    if (f) std::fflush(f);
                lk.lock();
                if (st && q.empty()) break;
            }
        });
    }
    void put(int k, std::string s) {
        std::lock_guard<std::mutex> lk(mu);
        q.emplace_back(k, std::move(s));
    }
    void finish() {
        {
            std::lock_guard<std::mutex> lk(mu);
            stop = true;
        }
        cv.notify_all();
        if (th.joinable()) th.join();
        for (FILE* f : files)
            if (f && f != stdout) std::fclose(f);
        files.clear();
    }
};

// maximum that keeps NaN (std::max(m, NaN) returns m)
inline double nmax(double m, double v) { return (v <= m || m != m) ? m : v; }

// The ONE acceptance test: the referee's own rows in __float128 at the unrounded point.  NaN/Inf/huge entries are rejected
// (std::max and "if (a > m)" silently skip NaN, so finiteness is checked explicitly).
template <int S, int P, int Q> bool referee_gate(const std::vector<Q128>& x, Record& R, double accept) {
    using Er = EvalR<Q128, S, P, Q>;
    static thread_local std::unique_ptr<Er> er = std::make_unique<Er>();
    std::vector<Q128> r(Er::M);
    bool fin = true;
    for (auto& v : x) fin = fin && fabsq(v) < Q128(1e6);
    Q128 mx = 0, s2 = 0;
    if (fin) {
        er->res(x.data(), r.data());
        for (auto& v : r) {
            const Q128 a = fabsq(v);
            fin = fin && a < Q128(1e100);
            if (a > mx) mx = a;
            s2 += a * a;
        }
    }
    if (!fin) mx = s2 = Q128(1e200);
    R.s = S, R.p = P, R.q = Q, R.x = x;
    R.res_max = double(mx), R.res_l2 = double(sqrtq(s2));
    return fin && R.res_max < accept;
}

// double -> __float128 polish on the referee's own rows; returns res_max of the referee form
template <int S, int P, int Q> bool finalize(const double* x0, Record& R, double accept = 1e-28) {
    using Es = EvalS<Q128, S, P, Q>;
    static thread_local std::unique_ptr<Es> es = std::make_unique<Es>();
    std::vector<Q128> x(Es::N);
    for (int i = 0; i < Es::N; i++) x[i] = x0[i];
    lm_polish<Q128, Es>(*es, x.data(), 140, 2e-33);
    return referee_gate<S, P, Q>(x, R, accept);
}

// Structured finalisation: polish theta on the guided / rank-one parametrised system (well conditioned where the raw
// system has singular values ~1e-12), then map to the tableau and accept only if the REFEREE rows vanish.
template <int S, int P, int Q, int TX, int I0, int RM> bool finalize_guided(const double* th0, Record& R, double accept = 1e-28, double* last = nullptr) {
    using Eg = EvalG<Q128, S, P, Q, TX, I0, RM>;
    using Pm = Param<S, RM>;
    static thread_local std::unique_ptr<Eg> eg = std::make_unique<Eg>();
    std::vector<Q128> t(th0, th0 + Eg::N), x(Pm::NX);
    double c = lm_polish<Q128, Eg>(*eg, t.data(), 60, 2e-33);
    for (int k = 0; k < 4 && c > 1e-32; k++) {
        const double p = c;
        c = watchdog_polish<Q128, Eg>(*eg, t.data(), 25, 2e-33, 5);
        if (c > 0.8 * p) break;
    }
    if (last) *last = c;
    Pm::tox(t.data(), x.data());
    return referee_gate<S, P, Q>(x, R, accept);
}

}  // namespace pep
