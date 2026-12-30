// Independent zero-dependency ISO C++17 cross-check for PC-2366 (PC-002366)
// Computes:
//   1. Exact 2-gluon S+(0++), S-(0-+), D+(2++), S+(2++), S-(2-+), D-(3++) spectra (Table II & III of arXiv:2503.15146v1)
//   2. Exact 2-body Hall-Post & Herbst stability checks (S+ 0++ vs spinless l=0)
//   3. Exact 3-gluon helicity-basis solver (Berman -> Wick change of basis, Eqs. (119)-(122), (141)-(143), (167)-(173)):
//      - Direct identity operator O=1 normalization check vs j_max
//      - Exact reproduction of arXiv:2503.15146v1 Table VII, Fig. 11, Table VIII, and Eqs. (174)-(175)
//      - Quadrature (N_vbar) and j_max truncation convergence audits (j_max up to 36, N_vbar up to 300)
//      - First calculation of omitted |Psi; A_2''; |mu|=1; J^{mp -}> states (J = 1, 2, 3)
//      - Full coupled A_2' (+) A_2'' diagonalization at mu=0 and |mu|=1
//      - Multi-Gaussian (DGA) variational check on 1+- and 1--
//      - Electric-magnetic (TE/TM) splitting diagnostic via exact dim-6 unitary map
//   4. S3 braid/involution relations & GEVP two-state detectability cross-check
//
// Build: g++ -std=c++17 -O2 -Wall -Wextra -Werror -o build/crosscheck src/crosscheck.cpp

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace {

constexpr double PI = 3.141592653589793238462643383279502884;
using cd = std::complex<double>;

// ---------- Gauss-Legendre nodes/weights on [-1, 1] ----------
struct Quad {
    std::vector<double> x;
    std::vector<double> w;
};

Quad gauss_legendre(int n) {
    Quad q;
    q.x.resize(n);
    q.w.resize(n);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5));
        double z1 = 0.0, pp = 0.0;
        for (int it = 0; it < 100; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            z1 = z;
            z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-15) break;
        }
        q.x[i] = -z;
        q.x[n - 1 - i] = z;
        double wt = 2.0 / ((1.0 - z * z) * pp * pp);
        q.w[i] = wt;
        q.w[n - 1 - i] = wt;
    }
    return q;
}

// ---------- Natural cubic spline (for fast, accurate Theta(p12) eval) ----------
struct CSpline {
    std::vector<double> x, a, b, c, d;
    void build(const std::vector<double>& xs, const std::vector<double>& ys) {
        int n = static_cast<int>(xs.size());
        x = xs;
        a = ys;
        b.assign(n, 0.0);
        c.assign(n, 0.0);
        d.assign(n, 0.0);
        if (n < 3) return;
        std::vector<double> h(n - 1), alpha(n - 1, 0.0);
        for (int i = 0; i < n - 1; ++i) h[i] = x[i + 1] - x[i];
        for (int i = 1; i < n - 1; ++i) {
            alpha[i] = 3.0 * (a[i + 1] - a[i]) / h[i] - 3.0 * (a[i] - a[i - 1]) / h[i - 1];
        }
        std::vector<double> l(n, 1.0), mu(n, 0.0), z(n, 0.0);
        for (int i = 1; i < n - 1; ++i) {
            l[i] = 2.0 * (x[i + 1] - x[i - 1]) - h[i - 1] * mu[i - 1];
            mu[i] = h[i] / l[i];
            z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i];
        }
        for (int j = n - 2; j >= 0; --j) {
            c[j] = z[j] - mu[j] * c[j + 1];
            b[j] = (a[j + 1] - a[j]) / h[j] - h[j] * (c[j + 1] + 2.0 * c[j]) / 3.0;
            d[j] = (c[j + 1] - c[j]) / (3.0 * h[j]);
        }
    }
    double eval(double xv) const {
        if (xv <= x.front()) return a.front();
        if (xv >= x.back()) return a.back();
        auto it = std::upper_bound(x.begin(), x.end(), xv);
        int i = std::max(0, static_cast<int>(it - x.begin()) - 1);
        if (i >= static_cast<int>(x.size()) - 1) i = static_cast<int>(x.size()) - 2;
        double dx = xv - x[i];
        return a[i] + dx * (b[i] + dx * (c[i] + dx * d[i]));
    }
};

// Complex spline wrapper
struct ZSpline {
    CSpline re, im;
    void build(const std::vector<double>& xs, const std::vector<cd>& ys) {
        std::vector<double> yr(ys.size()), yi(ys.size());
        for (size_t i = 0; i < ys.size(); ++i) {
            yr[i] = ys[i].real();
            yi[i] = ys[i].imag();
        }
        re.build(xs, yr);
        im.build(xs, yi);
    }
    cd eval(double xv) const { return cd(re.eval(xv), im.eval(xv)); }
};

// Precomputed natural cubic spline plan for fixed node vector xs and fixed query points qs
// Eliminates repeated tridiagonal factorizations and std::upper_bound binary searches in hot loops.
struct SplinePlan {
    int n = 0;
    std::vector<double> x, h, inv_h, inv_3h, mu, inv_l;

    void init(const std::vector<double>& xs) {
        x = xs;
        n = static_cast<int>(xs.size());
        h.resize(n - 1);
        inv_h.resize(n - 1);
        inv_3h.resize(n - 1);
        for (int i = 0; i < n - 1; ++i) {
            h[i] = x[i + 1] - x[i];
            inv_h[i] = 1.0 / h[i];
            inv_3h[i] = 1.0 / (3.0 * h[i]);
        }
        mu.assign(n, 0.0);
        inv_l.assign(n, 0.0);
        for (int i = 1; i < n - 1; ++i) {
            double li = 2.0 * (x[i + 1] - x[i - 1]) - h[i - 1] * mu[i - 1];
            inv_l[i] = 1.0 / li;
            mu[i] = h[i] * inv_l[i];
        }
    }

    void precompute_queries(const std::vector<double>& qs, std::vector<int>& idx, std::vector<double>& dx) const {
        idx.resize(qs.size());
        dx.resize(qs.size());
        for (size_t k = 0; k < qs.size(); ++k) {
            double xv = qs[k];
            if (xv <= x.front()) { idx[k] = -1; dx[k] = 0.0; }
            else if (xv >= x.back()) { idx[k] = -2; dx[k] = 0.0; }
            else {
                auto it = std::upper_bound(x.begin(), x.end(), xv);
                int i = std::max(0, static_cast<int>(it - x.begin()) - 1);
                if (i >= n - 1) i = n - 2;
                idx[k] = i;
                dx[k] = xv - x[i];
            }
        }
    }

    void fit_eval(const std::vector<cd>& ys,
                  const std::vector<int>& idx1, const std::vector<double>& dx1, std::vector<cd>& out1,
                  const std::vector<int>& idx2, const std::vector<double>& dx2, std::vector<cd>& out2,
                  const std::vector<int>& idx3, const std::vector<double>& dx3, std::vector<cd>& out3,
                  const std::vector<int>& idx4, const std::vector<double>& dx4, std::vector<cd>& out4,
                  std::vector<cd>& z, std::vector<cd>& b, std::vector<cd>& c, std::vector<cd>& d) const {
        z[0] = cd(0.0, 0.0);
        for (int i = 1; i < n - 1; ++i) {
            cd alpha = 3.0 * (ys[i + 1] - ys[i]) * inv_h[i] - 3.0 * (ys[i] - ys[i - 1]) * inv_h[i - 1];
            z[i] = (alpha - h[i - 1] * z[i - 1]) * inv_l[i];
        }
        c[n - 1] = cd(0.0, 0.0);
        b[n - 1] = cd(0.0, 0.0);
        d[n - 1] = cd(0.0, 0.0);
        for (int j = n - 2; j >= 0; --j) {
            c[j] = z[j] - mu[j] * c[j + 1];
            b[j] = (ys[j + 1] - ys[j]) * inv_h[j] - h[j] * (c[j + 1] + 2.0 * c[j]) * (1.0 / 3.0);
            d[j] = (c[j + 1] - c[j]) * inv_3h[j];
        }
        auto apply = [&](const std::vector<int>& idx, const std::vector<double>& dx, std::vector<cd>& out) {
            size_t m = idx.size();
            out.resize(m);
            for (size_t k = 0; k < m; ++k) {
                int i = idx[k];
                if (i == -1) out[k] = ys[0];
                else if (i == -2) out[k] = ys[n - 1];
                else {
                    double t = dx[k];
                    out[k] = ys[i] + t * (b[i] + t * (c[i] + t * d[i]));
                }
            }
        };
        apply(idx1, dx1, out1);
        apply(idx2, dx2, out2);
        apply(idx3, dx3, out3);
        apply(idx4, dx4, out4);
    }
};

// ---------- Exact log-factorial & Wigner small-d ----------
std::vector<double> g_lfact;
void init_lfact(int nmax) {
    g_lfact.resize(nmax + 1);
    g_lfact[0] = 0.0;
    for (int i = 1; i <= nmax; ++i) g_lfact[i] = g_lfact[i - 1] + std::log(static_cast<double>(i));
}

// Compute d^j_{mp, m}(beta) using stable Wigner recursion on cos(beta)
// Base j0 = max(|mp|, |m|): exact closed form!
// Wait: d^j_{mp, m}(beta) obeys (for j >= j0):
//   A_{j} d^{j+1} = (2j+1)[j(j+1) cos(b) - mp*m] d^j - B_j d^{j-1}
//   where A_j = j * sqrt((j+1)^2 - mp^2) * sqrt((j+1)^2 - m^2)
//         B_j = (j+1) * sqrt(j^2 - mp^2) * sqrt(j^2 - m^2)
// Note sign convention matches Varshalovich / Edmonds / arXiv:2503.15146:
//   d^j_{mp, m}(beta) = (-1)^{mp - m} d^j_{m, mp}(beta) = d^j_{-m, -mp}(beta)
// Check j=1: d^1_{1,1} = (1+c)/2, d^1_{1,0} = -s/sqrt(2), d^1_{0,1} = +s/sqrt(2), d^1_{1,-1} = (1-c)/2, d^1_{0,0} = c.
double wigner_d_single(int j, int mp, int m, double beta) {
    if (std::abs(mp) > j || std::abs(m) > j) return 0.0;
    // Map to mp >= |m| using exact symmetries
    int sgn = 1;
    int a = mp, b = m;
    if (std::abs(b) > std::abs(a)) {
        std::swap(a, b);
        if ((std::abs(a - b)) % 2 != 0) sgn = -sgn;
    }
    if (a < 0) {
        a = -a;
        b = -b;
        if ((std::abs(a - b)) % 2 != 0) sgn = -sgn;
    }
    // Now a >= |b| >= 0, j0 = a!
    double cb = std::cos(beta);
    double sb = std::sin(beta);
    double c2 = std::cos(0.5 * beta);
    double s2 = std::sin(0.5 * beta);
    // Exact base value at j = a:
    // d^a_{a, b}(beta) = sqrt((2a)! / ((a+b)!(a-b)!)) * (cos(b/2))^{a+b} * (-sin(b/2))^{a-b}
    // Check a=1, b=0: sqrt(2/1) * cos(b/2) * (-sin(b/2)) = -sin(b)/sqrt(2) == d^1_{1,0}! EXACT!
    // Check a=1, b=1: 1 * cos^2(b/2) = (1+c)/2 == d^1_{1,1}! EXACT!
    // Check a=1, b=-1: 1 * (-sin(b/2))^2 = (1-c)/2 == d^1_{1,-1}! EXACT!
    (void)sb;
    double log_pre = 0.5 * (g_lfact[2 * a] - g_lfact[a + b] - g_lfact[a - b]);
    double val = std::exp(log_pre);
    if (a + b > 0) val *= std::pow(c2, a + b);
    if (a - b > 0) val *= std::pow(-s2, a - b);
    if (j == a) return sgn * val;

    double d_prev = 0.0;
    double d_curr = val;
    for (int k = a; k < j; ++k) {
        double dk = static_cast<double>(k);
        double Ak = (k == 0) ? 1.0 : dk * std::sqrt(((dk + 1.0) * (dk + 1.0) - a * a) * ((dk + 1.0) * (dk + 1.0) - b * b));
        double d_next = 0.0;
        if (k == 0) {
            // a=0, b=0: d^1_{0,0} = cos(beta)
            d_next = cb;
        } else {
            double Bk = (dk + 1.0) * std::sqrt((dk * dk - a * a) * (dk * dk - b * b));
            d_next = ((2.0 * dk + 1.0) * (dk * (dk + 1.0) * cb - a * b) * d_curr - Bk * d_prev) / Ak;
        }
        d_prev = d_curr;
        d_curr = d_next;
    }
    return sgn * d_curr;
}

// Compute vector d^j_{mp, m}(beta) for all j = 0..jmax at fixed (mp, m, beta)
void wigner_d_table(int jmax, int mp, int m, double cb, double c2, double s2, std::vector<double>& out) {
    out.assign(jmax + 1, 0.0);
    int sgn = 1;
    int a = mp, b = m;
    if (std::abs(b) > std::abs(a)) {
        std::swap(a, b);
        if ((std::abs(a - b)) % 2 != 0) sgn = -sgn;
    }
    if (a < 0) {
        a = -a;
        b = -b;
        if ((std::abs(a - b)) % 2 != 0) sgn = -sgn;
    }
    if (a > jmax) return;
    double log_pre = 0.5 * (g_lfact[2 * a] - g_lfact[a + b] - g_lfact[a - b]);
    double val = std::exp(log_pre);
    if (a + b > 0) val *= std::pow(c2, a + b);
    if (a - b > 0) val *= std::pow(-s2, a - b);
    out[a] = sgn * val;
    double d_prev = 0.0, d_curr = val;
    for (int k = a; k < jmax; ++k) {
        double dk = static_cast<double>(k);
        double d_next = 0.0;
        if (k == 0) {
            d_next = cb;
        } else {
            double Ak = dk * std::sqrt(((dk + 1.0) * (dk + 1.0) - a * a) * ((dk + 1.0) * (dk + 1.0) - b * b));
            double Bk = (dk + 1.0) * std::sqrt((dk * dk - a * a) * (dk * dk - b * b));
            d_next = ((2.0 * dk + 1.0) * (dk * (dk + 1.0) * cb - a * b) * d_curr - Bk * d_prev) / Ak;
        }
        out[k + 1] = sgn * d_next;
        d_prev = d_curr;
        d_curr = d_next;
    }
}

// ---------- Exact Clebsch-Gordan (j1 m1 j2 m2 | J M) ----------
double clebsch_gordan(int j1, int m1, int j2, int m2, int J, int M) {
    if (m1 + m2 != M) return 0.0;
    if (std::abs(m1) > j1 || std::abs(m2) > j2 || std::abs(M) > J) return 0.0;
    if (J < std::abs(j1 - j2) || J > j1 + j2) return 0.0;
    double log_pre = 0.5 * (std::log(2.0 * J + 1.0)
        + g_lfact[J + j1 - j2] + g_lfact[J - j1 + j2] + g_lfact[j1 + j2 - J] - g_lfact[j1 + j2 + J + 1]
        + g_lfact[J + M] + g_lfact[J - M] + g_lfact[j1 - m1] + g_lfact[j1 + m1] + g_lfact[j2 - m2] + g_lfact[j2 + m2]);
    int kmin = std::max({0, j2 - J - m1, j1 - J + m2});
    int kmax = std::min({j1 + j2 - J, j1 - m1, j2 + m2});
    double sum = 0.0;
    for (int k = kmin; k <= kmax; ++k) {
        double term = std::exp(log_pre - g_lfact[k] - g_lfact[j1 + j2 - J - k]
            - g_lfact[j1 - m1 - k] - g_lfact[j2 + m2 - k]
            - g_lfact[J - j2 + m1 + k] - g_lfact[J - j1 - m2 + k]);
        if (k % 2 != 0) term = -term;
        sum += term;
    }
    return sum;
}

// ---------- Exact Q_l(z) and (z^2 - 1) Q'_l(z) for z = (1+s^2)/(1-s^2), s in (-1,1), s != 0 ----------
// Returns arrays of length lmax+1
void legendre_Q_and_dQfac(int lmax, double abs_s, std::vector<double>& Q, std::vector<double>& fac_dQ) {
    Q.assign(lmax + 1, 0.0);
    fac_dQ.assign(lmax + 1, 0.0);
    double s2 = abs_s * abs_s;
    double z = (1.0 + s2) / (1.0 - s2);
    double Q0 = -std::log(abs_s);  // exact: 0.5*ln((z+1)/(z-1)) = 0.5*ln(1/s^2) = -ln|s|
    if (z < 1.35) {
        // Forward recurrence is rock-solid near z = 1!
        Q[0] = Q0;
        if (lmax >= 1) Q[1] = z * Q0 - 1.0;
        for (int l = 2; l <= lmax; ++l) {
            Q[l] = ((2.0 * l - 1.0) * z * Q[l - 1] - (l - 1.0) * Q[l - 2]) / l;
        }
    } else {
        // Miller backward recurrence (unconditionally stable for ALL z > 1.35!)
        // Choose Lstart large enough that (z - sqrt(z^2-1))^(2*(Lstart-lmax)) < 1e-32
        double w = (1.0 - abs_s) / (1.0 + abs_s);  // = z - sqrt(z^2-1) in (0, 1)
        int extra = static_cast<int>(std::ceil(38.0 / (-2.0 * std::log(w)))) + 8;
        extra = std::max(extra, 30);
        extra = std::min(extra, 2500);
        int L = lmax + extra;
        double q_next = 0.0, q_curr = 1.0;
        std::vector<double> tmp(lmax + 1, 0.0);
        for (int l = L; l >= 1; --l) {
            double q_prev = ((2.0 * l + 1.0) * z * q_curr - (l + 1.0) * q_next) / l;
            if (l - 1 <= lmax) tmp[l - 1] = q_prev;
            q_next = q_curr;
            q_curr = q_prev;
            // prevent overflow (rescale ALL entries of tmp already written, i.e. 0..lmax)
            if (std::abs(q_curr) > 1e150) {
                double sc = 1e-150;
                q_curr *= sc;
                q_next *= sc;
                for (int k = 0; k <= lmax; ++k) tmp[k] *= sc;
            }
        }
        double norm = Q0 / tmp[0];
        for (int l = 0; l <= lmax; ++l) Q[l] = tmp[l] * norm;
    }
    fac_dQ[0] = -1.0;
    for (int l = 1; l <= lmax; ++l) {
        fac_dQ[l] = static_cast<double>(l) * (z * Q[l] - Q[l - 1]);
    }
}

// ---------- Tiny symmetric generalized eigenproblem solver (Jacobi) for small n ----------
// Symmetric Jacobi eigensolver returning sorted eigenvalues and eigenvector columns (vecs[row][eig_idx])
std::pair<std::vector<double>, std::vector<std::vector<double>>> sym_eig_sorted(std::vector<std::vector<double>> A) {
    int n = static_cast<int>(A.size());
    std::vector<std::vector<double>> V(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) V[i][i] = 1.0;
    for (int sweep = 0; sweep < 200; ++sweep) {
        double max_off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                if (std::abs(A[i][j]) > max_off) {
                    max_off = std::abs(A[i][j]);
                    p = i;
                    q = j;
                }
            }
        }
        if (max_off < 1e-14) break;
        double app = A[p][p], aqq = A[q][q], apq = A[p][q];
        double phi = 0.5 * std::atan2(2.0 * apq, aqq - app);
        double c = std::cos(phi), s = std::sin(phi);
        for (int i = 0; i < n; ++i) {
            if (i != p && i != q) {
                double aip = A[i][p], aiq = A[i][q];
                A[i][p] = A[p][i] = c * aip - s * aiq;
                A[i][q] = A[q][i] = s * aip + c * aiq;
            }
        }
        A[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
        A[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
        A[p][q] = A[q][p] = 0.0;
        for (int i = 0; i < n; ++i) {
            double vip = V[i][p], viq = V[i][q];
            V[i][p] = c * vip - s * viq;
            V[i][q] = s * vip + c * viq;
        }
    }
    std::vector<int> ord(n);
    for (int i = 0; i < n; ++i) ord[i] = i;
    std::sort(ord.begin(), ord.end(), [&](int a, int b) { return A[a][a] < A[b][b]; });
    std::vector<double> ev(n);
    std::vector<std::vector<double>> Vs(n, std::vector<double>(n, 0.0));
    for (int j = 0; j < n; ++j) {
        ev[j] = A[ord[j]][ord[j]];
        for (int i = 0; i < n; ++i) Vs[i][j] = V[i][ord[j]];
    }
    return {ev, Vs};
}

// Complex Hermitian Jacobi eigensolver returning sorted eigenvalues, eigenvector columns (vecs[row][eig_idx]),
// and max eigenvalue residual ||H v_j - lambda_j v_j||_2.
struct HermEigResult {
    std::vector<double> evals;
    std::vector<std::vector<cd>> evecs;
    double max_resid = 0.0;
};

HermEigResult herm_eig_sorted(const std::vector<std::vector<cd>>& H_in) {
    int n = static_cast<int>(H_in.size());
    std::vector<std::vector<cd>> A(n, std::vector<cd>(n, cd(0.0, 0.0)));
    for (int i = 0; i < n; ++i) {
        A[i][i] = cd(H_in[i][i].real(), 0.0);
        for (int j = i + 1; j < n; ++j) {
            cd avg = 0.5 * (H_in[i][j] + std::conj(H_in[j][i]));
            A[i][j] = avg;
            A[j][i] = std::conj(avg);
        }
    }
    std::vector<std::vector<cd>> V(n, std::vector<cd>(n, cd(0.0, 0.0)));
    for (int i = 0; i < n; ++i) V[i][i] = cd(1.0, 0.0);
    int max_rot = std::max(400, 12 * n * n);
    for (int sweep = 0; sweep < max_rot; ++sweep) {
        double max_off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                double mag = std::abs(A[i][j]);
                if (mag > max_off) {
                    max_off = mag;
                    p = i;
                    q = j;
                }
            }
        }
        if (max_off < 1e-14) break;
        double app = A[p][p].real(), aqq = A[q][q].real();
        cd apq = A[p][q];
        double r = std::abs(apq);
        cd em = std::conj(apq) / r; // e^{-i phi}
        double tau = (aqq - app) / (2.0 * r);
        double t = (tau >= 0.0 ? 1.0 : -1.0) / (std::abs(tau) + std::sqrt(1.0 + tau * tau));
        double c = 1.0 / std::sqrt(1.0 + t * t);
        double s = t * c;
        for (int k = 0; k < n; ++k) {
            if (k != p && k != q) {
                cd akp = A[k][p], akq = A[k][q];
                cd nkp = c * akp - s * em * akq;
                cd nkq = s * akp + c * em * akq;
                A[k][p] = nkp;
                A[p][k] = std::conj(nkp);
                A[k][q] = nkq;
                A[q][k] = std::conj(nkq);
            }
        }
        A[p][p] = cd(app - t * r, 0.0);
        A[q][q] = cd(aqq + t * r, 0.0);
        A[p][q] = A[q][p] = cd(0.0, 0.0);
        for (int k = 0; k < n; ++k) {
            cd vkp = V[k][p], vkq = V[k][q];
            V[k][p] = c * vkp - s * em * vkq;
            V[k][q] = s * vkp + c * em * vkq;
        }
    }
    std::vector<int> ord(n);
    for (int i = 0; i < n; ++i) ord[i] = i;
    std::sort(ord.begin(), ord.end(), [&](int a, int b) { return A[a][a].real() < A[b][b].real(); });
    HermEigResult res;
    res.evals.resize(n);
    res.evecs.assign(n, std::vector<cd>(n, cd(0.0, 0.0)));
    for (int j = 0; j < n; ++j) {
        res.evals[j] = A[ord[j]][ord[j]].real();
        for (int i = 0; i < n; ++i) res.evecs[i][j] = V[i][ord[j]];
        double r2 = 0.0;
        for (int i = 0; i < n; ++i) {
            cd hv(0.0, 0.0);
            for (int k = 0; k < n; ++k) hv += H_in[i][k] * res.evecs[k][j];
            r2 += std::norm(hv - res.evals[j] * res.evecs[i][j]);
        }
        res.max_resid = std::max(res.max_resid, std::sqrt(r2));
    }
    return res;
}

struct GenHermEigResult {
    std::vector<double> evals;
    std::vector<std::vector<cd>> evecs; // evecs[row][eig_idx], normalized so v^dag S v = I
    double max_S_herm_err = 0.0;
    double max_H_herm_err = 0.0;
    double min_eig_S = 0.0;
    double cond_S = 0.0;
    double max_eig_resid = 0.0;
    double max_S_orth_err = 0.0;
};

// Complex Hermitian Cholesky generalized eigensolver for H v = E S v (S = S^dag > 0, H = H^dag)
GenHermEigResult gen_herm_eig_sorted(const std::vector<std::vector<cd>>& H_in,
                                     const std::vector<std::vector<cd>>& S_in) {
    int n = static_cast<int>(H_in.size());
    GenHermEigResult res;
    if (n == 0) return res;
    // Diagonal equilibration: d_i = 1 / sqrt(Re(S_ii))
    std::vector<double> d(n, 1.0);
    for (int i = 0; i < n; ++i) {
        double sii = S_in[i][i].real();
        if (sii <= 1e-18 || !std::isfinite(sii))
            throw std::runtime_error("gen_herm_eig_sorted: non-positive diagonal in S");
        d[i] = 1.0 / std::sqrt(sii);
    }
    std::vector<std::vector<cd>> Hn(n, std::vector<cd>(n, cd(0.0, 0.0)));
    std::vector<std::vector<cd>> Sn(n, std::vector<cd>(n, cd(0.0, 0.0)));
    for (int i = 0; i < n; ++i) {
        res.max_S_herm_err = std::max(res.max_S_herm_err, std::abs(S_in[i][i].imag()));
        res.max_H_herm_err = std::max(res.max_H_herm_err, std::abs(H_in[i][i].imag()));
        Sn[i][i] = cd(S_in[i][i].real() * d[i] * d[i], 0.0);
        Hn[i][i] = cd(H_in[i][i].real() * d[i] * d[i], 0.0);
        for (int j = i + 1; j < n; ++j) {
            res.max_S_herm_err = std::max(res.max_S_herm_err, std::abs(S_in[i][j] - std::conj(S_in[j][i])));
            res.max_H_herm_err = std::max(res.max_H_herm_err, std::abs(H_in[i][j] - std::conj(H_in[j][i])));
            cd s_avg = 0.5 * (S_in[i][j] + std::conj(S_in[j][i])) * (d[i] * d[j]);
            cd h_avg = 0.5 * (H_in[i][j] + std::conj(H_in[j][i])) * (d[i] * d[j]);
            Sn[i][j] = s_avg;
            Sn[j][i] = std::conj(s_avg);
            Hn[i][j] = h_avg;
            Hn[j][i] = std::conj(h_avg);
        }
    }
    // Check positive-definiteness and condition number of equilibrated S
    auto sev = herm_eig_sorted(Sn);
    res.min_eig_S = sev.evals.front();
    if (res.min_eig_S <= 1e-12) {
        std::ostringstream oss;
        oss << "gen_herm_eig_sorted: S not strictly positive-definite (min_eig=" << res.min_eig_S << ")";
        throw std::runtime_error(oss.str());
    }
    res.cond_S = sev.evals.back() / sev.evals.front();

    // Complex Cholesky: Sn = L L^dag (L lower triangular, real positive diagonal)
    std::vector<std::vector<cd>> L(n, std::vector<cd>(n, cd(0.0, 0.0)));
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            cd s = Sn[i][j];
            for (int k = 0; k < j; ++k) s -= L[i][k] * std::conj(L[j][k]);
            if (i == j) {
                double val = s.real();
                if (val <= 1e-14) throw std::runtime_error("gen_herm_eig_sorted: Cholesky pivot <= 1e-14");
                L[i][j] = cd(std::sqrt(val), 0.0);
            } else {
                L[i][j] = s / L[j][j].real();
            }
        }
    }
    // Solve L Y = Hn (forward substitution column by column)
    std::vector<std::vector<cd>> Y(n, std::vector<cd>(n, cd(0.0, 0.0)));
    for (int col = 0; col < n; ++col) {
        for (int i = 0; i < n; ++i) {
            cd s = Hn[i][col];
            for (int k = 0; k < i; ++k) s -= L[i][k] * Y[k][col];
            Y[i][col] = s / L[i][i].real();
        }
    }
    // Solve Z L^dag = Y (row by row: sum_{k<=j} Z[row][k] * conj(L[j][k]) = Y[row][j])
    std::vector<std::vector<cd>> Z(n, std::vector<cd>(n, cd(0.0, 0.0)));
    for (int row = 0; row < n; ++row) {
        for (int j = 0; j < n; ++j) {
            cd s = Y[row][j];
            for (int k = 0; k < j; ++k) s -= Z[row][k] * std::conj(L[j][k]);
            Z[row][j] = s / L[j][j].real();
        }
    }
    // Enforce exact Hermiticity of Z before Jacobi
    for (int i = 0; i < n; ++i) {
        Z[i][i] = cd(Z[i][i].real(), 0.0);
        for (int j = i + 1; j < n; ++j) {
            cd avg = 0.5 * (Z[i][j] + std::conj(Z[j][i]));
            Z[i][j] = avg;
            Z[j][i] = std::conj(avg);
        }
    }
    auto her = herm_eig_sorted(Z);
    res.evals = her.evals;
    res.evecs.assign(n, std::vector<cd>(n, cd(0.0, 0.0)));
    // Back-substitute L^dag vn = u, then v[i] = d[i] * vn[i]
    for (int j = 0; j < n; ++j) {
        std::vector<cd> vn(n, cd(0.0, 0.0));
        for (int i = n - 1; i >= 0; --i) {
            cd s = her.evecs[i][j];
            for (int k = i + 1; k < n; ++k) s -= std::conj(L[k][i]) * vn[k];
            vn[i] = s / L[i][i].real();
        }
        for (int i = 0; i < n; ++i) res.evecs[i][j] = d[i] * vn[i];
    }
    // Verify relative generalized residuals and S-orthonormality
    std::vector<std::vector<cd>> Sv(n, std::vector<cd>(n, cd(0.0, 0.0)));
    for (int j = 0; j < n; ++j) {
        double r2 = 0.0, sv2 = 0.0;
        for (int i = 0; i < n; ++i) {
            cd hv(0.0, 0.0), sv(0.0, 0.0);
            for (int k = 0; k < n; ++k) {
                hv += H_in[i][k] * res.evecs[k][j];
                sv += S_in[i][k] * res.evecs[k][j];
            }
            Sv[i][j] = sv;
            sv2 += std::norm(sv);
            r2 += std::norm(hv - res.evals[j] * sv);
        }
        double denom = std::max(1.0, std::abs(res.evals[j]) * std::sqrt(sv2));
        res.max_eig_resid = std::max(res.max_eig_resid, std::sqrt(r2) / denom);
    }
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            cd ov(0.0, 0.0);
            for (int k = 0; k < n; ++k) ov += std::conj(res.evecs[k][i]) * Sv[k][j];
            double target = (i == j) ? 1.0 : 0.0;
            res.max_S_orth_err = std::max(res.max_S_orth_err, std::abs(ov - cd(target, 0.0)));
        }
    }
    return res;
}

std::vector<double> sym_eigvals(std::vector<std::vector<double>> A) {
    return sym_eig_sorted(std::move(A)).first;
}

std::vector<double> gen_sym_eigvals(const std::vector<std::vector<double>>& H,
                                    const std::vector<std::vector<double>>& S) {
    int n = static_cast<int>(H.size());
    if (n == 1) return {H[0][0] / S[0][0]};
    if (n == 2) {
        double a = H[0][0], b = H[0][1], d = H[1][1];
        double p = S[0][0], q = S[0][1], r = S[1][1];
        double A = p * r - q * q;
        double B = -(a * r + d * p - 2.0 * b * q);
        double C = a * d - b * b;
        double disc = std::max(0.0, B * B - 4.0 * A * C);
        return {(-B - std::sqrt(disc)) / (2.0 * A), (-B + std::sqrt(disc)) / (2.0 * A)};
    }
    // Cholesky S = L L^T
    std::vector<std::vector<double>> L(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            double s = S[i][j];
            for (int k = 0; k < j; ++k) s -= L[i][k] * L[j][k];
            if (i == j) L[i][j] = std::sqrt(std::max(1e-18, s));
            else L[i][j] = s / L[j][j];
        }
    }
    // Solve L Y = H  -> then solve L Z^T = Y^T => Z = L^-1 H L^-T
    std::vector<std::vector<double>> Y(n, std::vector<double>(n, 0.0));
    for (int col = 0; col < n; ++col) {
        for (int i = 0; i < n; ++i) {
            double s = H[i][col];
            for (int k = 0; k < i; ++k) s -= L[i][k] * Y[k][col];
            Y[i][col] = s / L[i][i];
        }
    }
    std::vector<std::vector<double>> Z(n, std::vector<double>(n, 0.0));
    for (int row = 0; row < n; ++row) {
        for (int j = 0; j < n; ++j) {
            double s = Y[row][j];
            for (int k = 0; k < j; ++k) s -= L[j][k] * Z[row][k];
            Z[row][j] = s / L[j][j];
        }
    }
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            Z[i][j] = Z[j][i] = 0.5 * (Z[i][j] + Z[j][i]);
    return sym_eigvals(Z);
}

// ---------- Two-body (2-gluon) canonical coefficient C_{l,s}^{J; l1,l2} from Eq. (54) ----------
double two_body_C(int J, int l, int s, int l1, int l2) {
    return std::sqrt((2.0 * l + 1.0) / (2.0 * J + 1.0))
         * clebsch_gordan(1, l1, 1, -l2, s, l1 - l2)
         * clebsch_gordan(l, 0, s, l1 - l2, J, l1 - l2);
}

// ---------- Precomputed (v, s) grid for fast exact two-body potential integrals ----------
struct PairGrid {
    int nv, nvb, lmax;
    double v_scale;
    std::vector<double> v, dv, s, ds;
    std::vector<double> Pp, Pm, Wc, Wl; // flattened [iv * nvb + is]
    // Q_l(z) and (z^2-1)Q'_l(z) stored [is * (lmax+1) + l] (symmetric in s!)
    std::vector<double> Qtab, dQtab;
    std::vector<double> sc_nodes, dsc_nodes; // split s^3 nodes for log-accurate Coulomb
    std::vector<double> Qtab_c, dQlog_c;       // [is_c * (lmax+1) + l] (dQlog_c = (1-s^2)(dQf+1)/s^2)
    std::vector<double> Ppc, Pmc, Wcc, Wlc;  // [iv * nc + is_c]
    bool split_linear;

    PairGrid(int nv_, int nvb_, int lmax_, double v_scale_ = 3.0, bool split_linear_ = false)
        : nv(nv_), nvb(nvb_), lmax(lmax_), v_scale(v_scale_), split_linear(split_linear_) {
        Quad qv = gauss_legendre(nv);
        v.resize(nv);
        dv.resize(nv);
        for (int i = 0; i < nv; ++i) {
            double t = 0.5 * (qv.x[i] + 1.0);
            v[i] = v_scale * t / (1.0 - t);
            dv[i] = 0.5 * v_scale * qv.w[i] / ((1.0 - t) * (1.0 - t));
        }
        // Even GL on (-1, 1) for linear PV
        Quad qs = gauss_legendre(nvb);
        s = qs.x;
        ds = qs.w;
        Pp.resize(nv * nvb);
        Pm.resize(nv * nvb);
        Wc.resize(nv * nvb);
        Wl.resize(nv * nvb);
        for (int iv = 0; iv < nv; ++iv) {
            for (int is = 0; is < nvb; ++is) {
                int idx = iv * nvb + is;
                Pp[idx] = 0.5 * v[iv] * (1.0 + s[is]);
                Pm[idx] = 0.5 * v[iv] * (1.0 - s[is]);
                Wc[idx] = dv[iv] * v[iv] * ds[is];
                Wl[idx] = (dv[iv] / v[iv]) * ds[is];
            }
        }
        Qtab.resize(nvb * (lmax + 1));
        dQtab.resize(nvb * (lmax + 1));
        std::vector<double> Qtmp, dQtmp;
        for (int is = 0; is < nvb; ++is) {
            legendre_Q_and_dQfac(lmax, std::abs(s[is]), Qtmp, dQtmp);
            for (int l = 0; l <= lmax; ++l) {
                Qtab[is * (lmax + 1) + l] = Qtmp[l];
                dQtab[is * (lmax + 1) + l] = dQtmp[l];
            }
        }
        // Split s = +-t^3 grid for Coulomb log-singularity accuracy!
        int nh = nvb / 2;
        Quad qh = gauss_legendre(nh);
        int nc = 2 * nh;
        sc_nodes.resize(nc);
        dsc_nodes.resize(nc);
        for (int i = 0; i < nh; ++i) {
            double t = 0.5 * (qh.x[i] + 1.0);
            double sv = t * t * t;
            double dsv = 0.5 * 3.0 * t * t * qh.w[i];
            sc_nodes[nh + i] = sv;
            dsc_nodes[nh + i] = dsv;
            sc_nodes[nh - 1 - i] = -sv;
            dsc_nodes[nh - 1 - i] = dsv;
        }
        Ppc.resize(nv * nc);
        Pmc.resize(nv * nc);
        Wcc.resize(nv * nc);
        Wlc.resize(nv * nc);
        for (int iv = 0; iv < nv; ++iv) {
            for (int is = 0; is < nc; ++is) {
                int idx = iv * nc + is;
                Ppc[idx] = 0.5 * v[iv] * (1.0 + sc_nodes[is]);
                Pmc[idx] = 0.5 * v[iv] * (1.0 - sc_nodes[is]);
                Wcc[idx] = dv[iv] * v[iv] * dsc_nodes[is];
                Wlc[idx] = (dv[iv] / v[iv]) * dsc_nodes[is];
            }
        }
        Qtab_c.resize(nc * (lmax + 1));
        dQlog_c.assign(nc * (lmax + 1), 0.0);
        std::vector<double> Hharm(lmax + 1, 0.0);
        for (int l = 1; l <= lmax; ++l) Hharm[l] = Hharm[l - 1] + 1.0 / static_cast<double>(l);
        for (int is = 0; is < nc; ++is) {
            double ab = std::abs(sc_nodes[is]);
            legendre_Q_and_dQfac(lmax, ab, Qtmp, dQtmp);
            for (int l = 0; l <= lmax; ++l) {
                Qtab_c[is * (lmax + 1) + l] = Qtmp[l];
                if (l >= 1) {
                    if (ab < 1.5e-4) {
                        // Exact small-s asymptotics: (1-s^2)[(z^2-1)Q'_l(z)+1]/s^2 = l(l+1)(1 - 2 H_l - 2 ln|s|) + O(l^4 s^2 ln|s|)
                        double ll = static_cast<double>(l) * static_cast<double>(l + 1);
                        dQlog_c[is * (lmax + 1) + l] = ll * (1.0 - 2.0 * Hharm[l] - 2.0 * std::log(ab));
                    } else {
                        dQlog_c[is * (lmax + 1) + l] = (1.0 - ab * ab) * (dQtmp[l] + 1.0) / (ab * ab);
                    }
                }
            }
        }
    }

    // Evaluate <phi_a | V_lin*r - V_coul/r | phi_b>_l for real/complex radial funcs evaluated on grid
    // Convention: int p dp pbar dpbar phi_a*(pbar) phi_b(p) O_l(pbar, p)
    cd eval_l_pair(int l, double c_lin, double c_coul,
                   const std::vector<cd>& fa_p, const std::vector<cd>& fb_p, const std::vector<cd>& fb_m,
                   const std::vector<cd>& fa_pc, const std::vector<cd>& fb_mc) const {
        cd lin = 0.0, coul = 0.0;
        int nc = static_cast<int>(sc_nodes.size());
        bool use_split = split_linear && (l >= 1);
        for (int iv = 0; iv < nv; ++iv) {
            int row = iv * nvb;
            for (int is = 0; is < nvb; ++is) {
                int idx = row + is;
                double sv = s[is];
                double s2 = sv * sv;
                double dqf = use_split ? -1.0 : dQtab[is * (lmax + 1) + l];
                cd ker = ((1.0 + sv) * (1.0 + sv) * fb_p[idx] + (1.0 - s2) * dqf * fb_m[idx]) / s2;
                lin += Wl[idx] * std::conj(fa_p[idx]) * ker;
            }
            if (c_coul != 0.0 || use_split) {
                int rowc = iv * nc;
                for (int is = 0; is < nc; ++is) {
                    int idx = rowc + is;
                    cd prod = std::conj(fa_pc[idx]) * fb_mc[idx];
                    if (c_coul != 0.0) {
                        coul += Wcc[idx] * prod * Qtab_c[is * (lmax + 1) + l];
                    }
                    if (use_split) {
                        lin += Wlc[idx] * prod * dQlog_c[is * (lmax + 1) + l];
                    }
                }
            }
        }
        return (c_lin / (2.0 * PI)) * lin - (c_coul / (2.0 * PI)) * coul;
    }

    // Overload for O_l = linear/coulomb radial values (real fast path)
    double eval_l_real(int l, double c_lin, double c_coul,
                       const std::vector<double>& fa_p, const std::vector<double>& fb_p, const std::vector<double>& fb_m,
                       const std::vector<double>& fa_pc, const std::vector<double>& fb_mc) const {
        double lin = 0.0, coul = 0.0;
        int nc = static_cast<int>(sc_nodes.size());
        bool use_split = split_linear && (l >= 1);
        for (int iv = 0; iv < nv; ++iv) {
            int row = iv * nvb;
            for (int is = 0; is < nvb; ++is) {
                int idx = row + is;
                double sv = s[is];
                double s2 = sv * sv;
                double dqf = use_split ? -1.0 : dQtab[is * (lmax + 1) + l];
                double ker = ((1.0 + sv) * (1.0 + sv) * fb_p[idx] + (1.0 - s2) * dqf * fb_m[idx]) / s2;
                lin += Wl[idx] * fa_p[idx] * ker;
            }
            if (c_coul != 0.0 || use_split) {
                int rowc = iv * nc;
                for (int is = 0; is < nc; ++is) {
                    int idx = rowc + is;
                    double prod = fa_pc[idx] * fb_mc[idx];
                    if (c_coul != 0.0) {
                        coul += Wcc[idx] * prod * Qtab_c[is * (lmax + 1) + l];
                    }
                    if (use_split) {
                        lin += Wlc[idx] * prod * dQlog_c[is * (lmax + 1) + l];
                    }
                }
            }
        }
        return (c_lin / (2.0 * PI)) * lin - (c_coul / (2.0 * PI)) * coul;
    }
};

// ---------- Two-gluon spectrum (Section III, Table II & III of arXiv:2503.15146v1) ----------
struct TwoGluonResult {
    std::string label;
    double e_sga_gev;
    double a_opt_sga;
    double e_dga_gev;
    double e_sga_dimless;
    double e_dga_dimless;
    double e_exact_dimless;
};

double two_gluon_E_single(const PairGrid& pg, int J, int sym_type, double a, double c_lin, double c_coul) {
    // sym_type: 0=S+, 1=S-, 2=D+, 3=D-
    double norm = std::sqrt(4.0 * std::pow(2.0 * a, 1.5) / std::sqrt(PI));
    // <2p> = 2 * sqrt(2/(pi*a))
    double T = 2.0 * std::sqrt(2.0 / (PI * a));
    int nc = static_cast<int>(pg.sc_nodes.size());
    std::vector<double> fp(pg.nv * pg.nvb), fm(pg.nv * pg.nvb), fpc(pg.nv * nc), fmc(pg.nv * nc);
    for (size_t i = 0; i < fp.size(); ++i) {
        fp[i] = norm * pg.Pp[i] * std::exp(-a * pg.Pp[i] * pg.Pp[i]);
        fm[i] = norm * pg.Pm[i] * std::exp(-a * pg.Pm[i] * pg.Pm[i]);
    }
    for (size_t i = 0; i < fpc.size(); ++i) {
        fpc[i] = norm * pg.Ppc[i] * std::exp(-a * pg.Ppc[i] * pg.Ppc[i]);
        fmc[i] = norm * pg.Pmc[i] * std::exp(-a * pg.Pmc[i] * pg.Pmc[i]);
    }
    // Weights C_{l,s}^2 from exact Clebsch-Gordan!
    double V = 0.0;
    for (int s = 0; s <= 2; ++s) {
        for (int l = std::abs(J - s); l <= J + s; ++l) {
            double c = 0.0;
            if (sym_type == 0) c = (two_body_C(J, l, s, 1, 1) + two_body_C(J, l, s, -1, -1)) / std::sqrt(2.0);
            if (sym_type == 1) c = (two_body_C(J, l, s, 1, 1) - two_body_C(J, l, s, -1, -1)) / std::sqrt(2.0);
            if (sym_type == 2) c = (two_body_C(J, l, s, 1, -1) + two_body_C(J, l, s, -1, 1)) / std::sqrt(2.0);
            if (sym_type == 3) c = (two_body_C(J, l, s, 1, -1) - two_body_C(J, l, s, -1, 1)) / std::sqrt(2.0);
            if (c * c > 1e-14) {
                V += c * c * pg.eval_l_real(l, c_lin, c_coul, fp, fp, fm, fpc, fmc);
            }
        }
    }
    return T + V;
}

double two_gluon_E_multi(const PairGrid& pg, int J, int sym_type, const std::vector<double>& as,
                         double c_lin, double c_coul, double* e_exc = nullptr) {
    int nb = static_cast<int>(as.size());
    int nc = static_cast<int>(pg.sc_nodes.size());
    std::vector<double> norms(nb);
    std::vector<std::vector<double>> fp(nb, std::vector<double>(pg.nv * pg.nvb));
    std::vector<std::vector<double>> fm(nb, std::vector<double>(pg.nv * pg.nvb));
    std::vector<std::vector<double>> fpc(nb, std::vector<double>(pg.nv * nc));
    std::vector<std::vector<double>> fmc(nb, std::vector<double>(pg.nv * nc));
    for (int k = 0; k < nb; ++k) {
        double a = as[k];
        norms[k] = std::sqrt(4.0 * std::pow(2.0 * a, 1.5) / std::sqrt(PI));
        for (size_t i = 0; i < fp[k].size(); ++i) {
            fp[k][i] = norms[k] * pg.Pp[i] * std::exp(-a * pg.Pp[i] * pg.Pp[i]);
            fm[k][i] = norms[k] * pg.Pm[i] * std::exp(-a * pg.Pm[i] * pg.Pm[i]);
        }
        for (size_t i = 0; i < fpc[k].size(); ++i) {
            fpc[k][i] = norms[k] * pg.Ppc[i] * std::exp(-a * pg.Ppc[i] * pg.Ppc[i]);
            fmc[k][i] = norms[k] * pg.Pmc[i] * std::exp(-a * pg.Pmc[i] * pg.Pmc[i]);
        }
    }
    std::vector<std::pair<int, double>> lweights;
    for (int s = 0; s <= 2; ++s) {
        for (int l = std::abs(J - s); l <= J + s; ++l) {
            double c = 0.0;
            if (sym_type == 0) c = (two_body_C(J, l, s, 1, 1) + two_body_C(J, l, s, -1, -1)) / std::sqrt(2.0);
            if (sym_type == 1) c = (two_body_C(J, l, s, 1, 1) - two_body_C(J, l, s, -1, -1)) / std::sqrt(2.0);
            if (sym_type == 2) c = (two_body_C(J, l, s, 1, -1) + two_body_C(J, l, s, -1, 1)) / std::sqrt(2.0);
            if (sym_type == 3) c = (two_body_C(J, l, s, 1, -1) - two_body_C(J, l, s, -1, 1)) / std::sqrt(2.0);
            if (c * c > 1e-14) lweights.push_back({l, c * c});
        }
    }
    std::vector<std::vector<double>> H(nb, std::vector<double>(nb, 0.0));
    std::vector<std::vector<double>> S(nb, std::vector<double>(nb, 0.0));
    for (int i = 0; i < nb; ++i) {
        for (int j = i; j < nb; ++j) {
            double asum = as[i] + as[j];
            S[i][j] = S[j][i] = norms[i] * norms[j] * std::sqrt(PI) / (4.0 * std::pow(asum, 1.5));
            double T = 2.0 * norms[i] * norms[j] / (2.0 * asum * asum);
            double V = 0.0;
            for (auto [l, wt] : lweights) {
                V += wt * pg.eval_l_real(l, c_lin, c_coul, fp[i], fp[j], fm[j], fpc[i], fmc[j]);
            }
            H[i][j] = H[j][i] = T + V;
        }
    }
    auto ev = gen_sym_eigvals(H, S);
    if (e_exc && ev.size() >= 2) *e_exc = ev[1];
    return ev[0];
}

// ---------- Three-gluon helicity engine (Section V of arXiv:2503.15146v1) ----------
// Kinematic factor IDs:
//   0: 1
//   1..6 (m=1) or 10*m + k (m >= 1, k in 1..6):
//     k=1: 1 + e13^m + e23^-m   (f_+ for +m in A2')
//     k=2: 1 + e13^-m + e23^m   (f_- for -m in A2')
//     k=3: e13^m
//     k=4: e13^-m
//     k=5: e23^m
//     k=6: e23^-m
cd cpow_pos(cd z, int m) {
    cd r(1.0, 0.0);
    for (int i = 0; i < m; ++i) r *= z;
    return r;
}

cd eval_gid_from_e(int gid, cd e13, cd e23) {
    if (gid == 0) return cd(1.0, 0.0);
    int m = (gid <= 6) ? 1 : (gid / 10);
    int k = (gid <= 6) ? gid : (gid % 10);
    cd em13 = (m == 1) ? e13 : cpow_pos(e13, m);
    cd em23 = (m == 1) ? e23 : cpow_pos(e23, m);
    switch (k) {
        case 1: return cd(1.0, 0.0) + em13 + std::conj(em23);
        case 2: return cd(1.0, 0.0) + std::conj(em13) + em23;
        case 3: return em13;
        case 4: return std::conj(em13);
        case 5: return em23;
        case 6: return std::conj(em23);
        default: throw std::runtime_error("bad gid");
    }
}

cd gamma_eval(int gid, double u, double p12, double p3) {
    if (gid == 0) return cd(1.0, 0.0);
    double sq = std::sqrt(4.0 * p12 * p12 + p3 * p3);
    double su = std::sqrt(std::max(0.0, 1.0 - u * u));
    double d13 = sq + u * p3;
    double d23 = sq - u * p3;
    cd e13(-(u * sq + p3) / d13, 2.0 * p12 * su / d13);
    cd e23((u * sq - p3) / d23, 2.0 * p12 * su / d23);
    return eval_gid_from_e(gid, e13, e23);
}

struct Term3g {
    double coeff;
    int mu;
    int l1, l2, l3;
    int gid;
};

// Direct construction of symmetric C=-1 states from Table VI of arXiv:2503.15146v1 for ALL |mu|=0,1,2,3!
// Note: unnormalized relative to |Psi_ab> (caller divides by sqrt(norm_sq))!
std::vector<Term3g> build_3g_state(const std::string& kind, int J, int P) {
    // kind: "A2p_m" or "A2pp_m" for m = 0, 1, 2, 3
    // In Table VI, for sigma = +1 (C = -1):
    //   P = sgn * (-1)^mu  =>  sgn = P * (-1)^mu
    //   Coefficient of -mu block is -sigma * (-1)^{J+mu} = -(-1)^{J+mu}
    std::vector<Term3g> t;
    if (kind == "A2p_0") {
        if (J % 2 == 0) return t;
        int sgn = P;
        double c = 1.0 / std::sqrt(2.0);
        t.push_back({c, 0, +1, +1, +1, 0});
        t.push_back({c * sgn, 0, -1, -1, -1, 0});
    } else if (kind == "A2pp_0") {
        if (J % 2 == 0) return t;
        int sgn = P;
        double c = 1.0 / std::sqrt(6.0);
        t.push_back({c, 0, -1, +1, +1, 0});
        t.push_back({c * sgn, 0, +1, -1, -1, 0});
        t.push_back({c, 0, +1, +1, -1, 0});
        t.push_back({c * sgn, 0, -1, -1, +1, 0});
        t.push_back({c, 0, +1, -1, +1, 0});
        t.push_back({c * sgn, 0, -1, +1, -1, 0});
    } else {
        auto pos = kind.rfind('_');
        if (pos == std::string::npos) throw std::runtime_error("bad 3g kind: " + kind);
        std::string fam = kind.substr(0, pos);
        int m = std::stoi(kind.substr(pos + 1));
        if (m < 1 || m > J) return t;
        int sgn = (m % 2 == 0) ? P : -P;
        int mfac = ((J + m) % 2 == 0) ? -1 : 1;
        int gbase = (m == 1) ? 0 : (10 * m);
        if (fam == "A2p") {
            double c = 0.5;
            t.push_back({c, +m, +1, +1, +1, gbase + 1});
            t.push_back({c * sgn, +m, -1, -1, -1, gbase + 1});
            t.push_back({c * mfac, -m, +1, +1, +1, gbase + 2});
            t.push_back({c * mfac * sgn, -m, -1, -1, -1, gbase + 2});
        } else if (fam == "A2pp" || fam == "A2ppA") {
            double c = 1.0 / std::sqrt(12.0);
            // Printed Table VI state (seed -++):
            // mu = +m: (-++ +/- +--) + e^{-i m phi23}(++- +/- --+) + e^{+i m phi13}(+-+ +/- -+-)
            t.push_back({c, +m, -1, +1, +1, 0});
            t.push_back({c * sgn, +m, +1, -1, -1, 0});
            t.push_back({c, +m, +1, +1, -1, gbase + 6});
            t.push_back({c * sgn, +m, -1, -1, +1, gbase + 6});
            t.push_back({c, +m, +1, -1, +1, gbase + 3});
            t.push_back({c * sgn, +m, -1, +1, -1, gbase + 3});
            // mu = -m: mfac * [ (+-+ +/- -+-) + e^{-i m phi13}(++- +/- --+) + e^{+i m phi23}(-++ +/- +--) ]
            t.push_back({c * mfac, -m, +1, -1, +1, 0});
            t.push_back({c * mfac * sgn, -m, -1, +1, -1, 0});
            t.push_back({c * mfac, -m, +1, +1, -1, gbase + 4});
            t.push_back({c * mfac * sgn, -m, -1, -1, +1, gbase + 4});
            t.push_back({c * mfac, -m, -1, +1, +1, gbase + 5});
            t.push_back({c * mfac * sgn, -m, +1, -1, -1, gbase + 5});
        } else if (fam == "A2ppB") {
            double c = 1.0 / std::sqrt(12.0);
            // Second independent A2'' state (seed +-+; T-conjugate partner of A2ppA):
            // mu = +m: (+-+ +/- -+-) + e^{+i m phi13}(++- +/- --+) + e^{-i m phi23}(-++ +/- +--)
            t.push_back({c, +m, +1, -1, +1, 0});
            t.push_back({c * sgn, +m, -1, +1, -1, 0});
            t.push_back({c, +m, +1, +1, -1, gbase + 3});
            t.push_back({c * sgn, +m, -1, -1, +1, gbase + 3});
            t.push_back({c, +m, -1, +1, +1, gbase + 6});
            t.push_back({c * sgn, +m, +1, -1, -1, gbase + 6});
            // mu = -m: mfac * [ (-++ +/- +--) + e^{+i m phi23}(++- +/- --+) + e^{-i m phi13}(+-+ +/- -+-) ]
            t.push_back({c * mfac, -m, -1, +1, +1, 0});
            t.push_back({c * mfac * sgn, -m, +1, -1, -1, 0});
            t.push_back({c * mfac, -m, +1, +1, -1, gbase + 5});
            t.push_back({c * mfac * sgn, -m, -1, -1, +1, gbase + 5});
            t.push_back({c * mfac, -m, +1, -1, +1, gbase + 4});
            t.push_back({c * mfac * sgn, -m, -1, +1, -1, gbase + 4});
        } else if (fam == "A2ppC") {
            double c = 1.0 / std::sqrt(12.0);
            // Third independent A2'' state (seed ++-; T-invariant):
            // mu = +m: (++- +/- --+) + e^{+i m phi13}(-++ +/- +--) + e^{-i m phi23}(+-+ +/- -+-)
            t.push_back({c, +m, +1, +1, -1, 0});
            t.push_back({c * sgn, +m, -1, -1, +1, 0});
            t.push_back({c, +m, -1, +1, +1, gbase + 3});
            t.push_back({c * sgn, +m, +1, -1, -1, gbase + 3});
            t.push_back({c, +m, +1, -1, +1, gbase + 6});
            t.push_back({c * sgn, +m, -1, +1, -1, gbase + 6});
            // mu = -m: mfac * [ (++- +/- --+) + e^{-i m phi13}(-++ +/- +--) + e^{+i m phi23}(+-+ +/- -+-) ]
            t.push_back({c * mfac, -m, +1, +1, -1, 0});
            t.push_back({c * mfac * sgn, -m, -1, -1, +1, 0});
            t.push_back({c * mfac, -m, -1, +1, +1, gbase + 4});
            t.push_back({c * mfac * sgn, -m, +1, -1, -1, gbase + 4});
            t.push_back({c * mfac, -m, +1, -1, +1, gbase + 5});
            t.push_back({c * mfac * sgn, -m, -1, +1, -1, gbase + 5});
        } else {
            throw std::runtime_error("bad 3g family: " + fam);
        }
    }
    return t;
}

// Compute 3D PMP overlap and kinetic energy between two states (exact Eq. 132 & 99!)
// For identical (a,b) and single state:
//   <Phi_A | O | Phi_B> = sum_{r,s} c_r c_s delta_{mu_r,mu_s} delta_{l1,l2,l3} int (dw1 dw2 dw3 / 8) Psi_A Psi_B conj(Gamma_r) Gamma_s O
// Note: Psi_{a,b} = sqrt(8 w1 w2 w3) exp(-a sum (wi-b)^2), so /8 cancels 8!
std::pair<cd, cd> norm_and_kin_3g_c(const std::vector<Term3g>& A, double aA, double bA,
                                      const std::vector<Term3g>& B, double aB, double bB,
                                      int nw = 48) {
    double am = 0.5 * (aA + aB);
    double bm = (aA * bA + aB * bB) / (aA + aB);
    double wmax = std::max(6.0, bm + 6.5 / std::sqrt(2.0 * am));
    Quad q = gauss_legendre(nw);
    std::vector<double> w(nw), dw(nw);
    for (int i = 0; i < nw; ++i) {
        w[i] = 0.5 * wmax * (q.x[i] + 1.0);
        dw[i] = 0.5 * wmax * q.w[i];
    }
    std::map<std::pair<int, int>, double> gpair;
    for (const auto& ta : A) {
        for (const auto& tb : B) {
            if (ta.mu == tb.mu && ta.l1 == tb.l1 && ta.l2 == tb.l2 && ta.l3 == tb.l3) {
                gpair[{ta.gid, tb.gid}] += ta.coeff * tb.coeff;
            }
        }
    }
    if (gpair.empty()) return {cd(0.0, 0.0), cd(0.0, 0.0)};
    cd ov(0.0, 0.0), kin(0.0, 0.0);
    for (int i1 = 0; i1 < nw; ++i1) {
        double w1 = w[i1];
        double e1 = std::exp(-aA * (w1 - bA) * (w1 - bA) - aB * (w1 - bB) * (w1 - bB));
        for (int i2 = 0; i2 < nw; ++i2) {
            double w2 = w[i2];
            double e12 = e1 * std::exp(-aA * (w2 - bA) * (w2 - bA) - aB * (w2 - bB) * (w2 - bB));
            double mid = std::max(w1, w2);
            double half = std::min(w1, w2);
            for (int i3 = 0; i3 < nw; ++i3) {
                double w3 = mid + half * q.x[i3];
                double wt = dw[i1] * dw[i2] * (half * q.w[i3]) * w1 * w2 * w3 * e12
                          * std::exp(-aA * (w3 - bA) * (w3 - bA) - aB * (w3 - bB) * (w3 - bB));
                cd gval(0.0, 0.0);
                if (gpair.size() == 1 && gpair.begin()->first == std::make_pair(0, 0)) {
                    gval = cd(gpair.begin()->second, 0.0);
                } else {
                    double c13 = std::clamp((w2 * w2 - w1 * w1 - w3 * w3) / (2.0 * w1 * w3), -1.0, 1.0);
                    double c23 = std::clamp((w1 * w1 - w2 * w2 - w3 * w3) / (2.0 * w2 * w3), -1.0, 1.0);
                    cd e13(c13, std::sqrt(std::max(0.0, 1.0 - c13 * c13)));
                    cd e23(c23, std::sqrt(std::max(0.0, 1.0 - c23 * c23)));
                    for (const auto& [pr, coef] : gpair) {
                        gval += coef * (std::conj(eval_gid_from_e(pr.first, e13, e23)) * eval_gid_from_e(pr.second, e13, e23));
                    }
                }
                ov += wt * gval;
                kin += (wt * (w1 + w2 + w3)) * gval;
            }
        }
    }
    return {ov, kin};
}

// Single-pass 3D GL computation of full complex overlap S_raw and kinetic T_raw matrices
// (mathematically identical to calling norm_and_kin_3g_c per pair, ~30-50x faster for 14x14 / 18x18!).
void norm_and_kin_matrix_3g_c(const std::vector<std::vector<Term3g>>& basis,
                              const std::vector<std::pair<double, double>>& shells,
                              bool check_herm, int nw,
                              std::vector<std::vector<cd>>& S_raw,
                              std::vector<std::vector<cd>>& T_raw) {
    int nb_ang = static_cast<int>(basis.size());
    int ns = static_cast<int>(shells.size());
    int nb = ns * nb_ang;
    S_raw.assign(nb, std::vector<cd>(nb, cd(0.0, 0.0)));
    T_raw.assign(nb, std::vector<cd>(nb, cd(0.0, 0.0)));

    double a_min = shells[0].first, b_max = shells[0].second;
    for (int s = 1; s < ns; ++s) {
        a_min = std::min(a_min, shells[s].first);
        b_max = std::max(b_max, shells[s].second);
    }
    double wmax = std::max(6.0, b_max + 6.5 / std::sqrt(2.0 * a_min));
    Quad q = gauss_legendre(nw);
    std::vector<double> w(nw), dw(nw);
    for (int i = 0; i < nw; ++i) {
        w[i] = 0.5 * wmax * (q.x[i] + 1.0);
        dw[i] = 0.5 * wmax * q.w[i];
    }
    // Compact unique gids across basis
    std::vector<int> uniq_gids;
    std::map<int, int> gid_slot;
    for (int r = 0; r < nb_ang; ++r) {
        for (const auto& t : basis[r]) {
            if (gid_slot.find(t.gid) == gid_slot.end()) {
                gid_slot[t.gid] = static_cast<int>(uniq_gids.size());
                uniq_gids.push_back(t.gid);
            }
        }
    }
    int ngid = static_cast<int>(uniq_gids.size());
    struct GEntry { int sA, sB; double coef; };
    struct AngPair { int r, c; bool only_zero; double c0; std::vector<GEntry> entries; };
    std::vector<AngPair> apairs;
    for (int r = 0; r < nb_ang; ++r) {
        for (int c = 0; c < nb_ang; ++c) {
            std::map<std::pair<int, int>, double> gp;
            for (const auto& ta : basis[r]) {
                for (const auto& tb : basis[c]) {
                    if (ta.mu == tb.mu && ta.l1 == tb.l1 && ta.l2 == tb.l2 && ta.l3 == tb.l3) {
                        gp[{gid_slot[ta.gid], gid_slot[tb.gid]}] += ta.coeff * tb.coeff;
                    }
                }
            }
            if (gp.empty()) continue;
            AngPair ap;
            ap.r = r;
            ap.c = c;
            ap.only_zero = (gp.size() == 1 && uniq_gids[gp.begin()->first.first] == 0 && uniq_gids[gp.begin()->first.second] == 0);
            ap.c0 = ap.only_zero ? gp.begin()->second : 0.0;
            if (!ap.only_zero) {
                for (const auto& [pr, cf] : gp)
                    if (std::abs(cf) > 1e-18) ap.entries.push_back({pr.first, pr.second, cf});
            }
            apairs.push_back(std::move(ap));
        }
    }
    // Precompute exp(-a_s*(w[i]-b_s)^2)
    std::vector<std::vector<double>> esh(ns, std::vector<double>(nw, 0.0));
    for (int s = 0; s < ns; ++s)
        for (int i = 0; i < nw; ++i)
            esh[s][i] = std::exp(-shells[s].first * (w[i] - shells[s].second) * (w[i] - shells[s].second));
    std::vector<cd> gval(ngid), gprod(ngid * ngid);
    std::vector<cd> ap_g(apairs.size());
    std::vector<double> wtp(ns * ns), e12_max(nw, 0.0);
    for (int i1 = 0; i1 < nw; ++i1) {
        double w1 = w[i1];
        for (int i2 = 0; i2 < nw; ++i2) {
            double w2 = w[i2];
            double mx12 = 0.0;
            for (int s = 0; s < ns; ++s) mx12 = std::max(mx12, esh[s][i1] * esh[s][i2]);
            if (mx12 < 1e-18) continue;
            double mid = std::max(w1, w2);
            double half = std::min(w1, w2);
            double dw12 = dw[i1] * dw[i2] * half * w1 * w2;
            for (int i3 = 0; i3 < nw; ++i3) {
                double w3 = mid + half * q.x[i3];
                double mx3 = 0.0;
                std::vector<double> e3(ns);
                for (int s = 0; s < ns; ++s) {
                    e3[s] = esh[s][i1] * esh[s][i2] * std::exp(-shells[s].first * (w3 - shells[s].second) * (w3 - shells[s].second));
                    mx3 = std::max(mx3, e3[s]);
                }
                double wt0 = dw12 * q.w[i3] * w3;
                if (wt0 * mx3 * mx3 < 1e-22) continue;
                for (int sA = 0; sA < ns; ++sA)
                    for (int sB = 0; sB < ns; ++sB)
                        wtp[sA * ns + sB] = wt0 * e3[sA] * e3[sB];
                double wsum = w1 + w2 + w3;
                double c13 = std::clamp((w2 * w2 - w1 * w1 - w3 * w3) / (2.0 * w1 * w3), -1.0, 1.0);
                double c23 = std::clamp((w1 * w1 - w2 * w2 - w3 * w3) / (2.0 * w2 * w3), -1.0, 1.0);
                cd e13(c13, std::sqrt(std::max(0.0, 1.0 - c13 * c13)));
                cd e23(c23, std::sqrt(std::max(0.0, 1.0 - c23 * c23)));
                for (int g = 0; g < ngid; ++g) gval[g] = eval_gid_from_e(uniq_gids[g], e13, e23);
                for (int gA = 0; gA < ngid; ++gA) {
                    cd cgA = std::conj(gval[gA]);
                    for (int gB = 0; gB < ngid; ++gB) gprod[gA * ngid + gB] = cgA * gval[gB];
                }
                for (size_t ip = 0; ip < apairs.size(); ++ip) {
                    const auto& ap = apairs[ip];
                    cd gv(0.0, 0.0);
                    if (ap.only_zero) gv = cd(ap.c0, 0.0);
                    else {
                        for (const auto& en : ap.entries) gv += en.coef * gprod[en.sA * ngid + en.sB];
                    }
                    for (int sA = 0; sA < ns; ++sA) {
                        int row = sA * nb_ang + ap.r;
                        for (int sB = (check_herm ? 0 : sA); sB < ns; ++sB) {
                            int col = sB * nb_ang + ap.c;
                            if (!check_herm && col < row) continue;
                            double wtt = wtp[sA * ns + sB];
                            S_raw[row][col] += wtt * gv;
                            T_raw[row][col] += (wtt * wsum) * gv;
                        }
                    }
                }
            }
        }
    }
    if (!check_herm) {
        for (int row = 0; row < nb; ++row) {
            for (int col = row + 1; col < nb; ++col) {
                S_raw[col][row] = std::conj(S_raw[row][col]);
                T_raw[col][row] = std::conj(T_raw[row][col]);
            }
        }
    }
}

std::pair<double, double> norm_and_kin_3g(const std::vector<Term3g>& A, double aA, double bA,
                                          const std::vector<Term3g>& B, double aB, double bB,
                                          int nw = 48) {
    auto [ov, kin] = norm_and_kin_3g_c(A, aA, bA, B, aB, bB, nw);
    if (std::abs(ov.imag()) > 1e-10 * std::max(1.0, std::abs(ov.real()))) {
        std::cerr << "WARNING: nonzero imag in norm_and_kin_3g: " << ov << "\n";
    }
    return {ov.real(), kin.real()};
}

// Compute 3g potential matrix element 3 * <A | V(r_12) | B> (or identity O=1 when identity_mode=true!)
// using exact Eqs. (141)-(143) & (170)-(173) with spline-accelerated Theta(p12)!
struct Solver3gConfig {
    int jmax = 20;
    int Nu = 30;
    int Nv = 30;
    int Nvb = 100;
    int Nx = 30;
    int Np_spline = 110;
    double alpha_s = 0.450;
    double c_lin = 1.0;
    bool use_spline = true;
    bool split_linear = true;
};

// Precompute Theta table on p12 spline nodes at one x value for a given (a, b, gid, jmax)
// Keys needed: (j12, l12, dl) where dl in {-2, 0, +2} and |l12| <= j12.
cd pot_or_id_3g_c(const std::vector<Term3g>& A, double aA, double bA,
                  const std::vector<Term3g>& B, double aB, double bB,
                  int J, const Solver3gConfig& cfg, bool identity_mode = false) {
    // Check which gids and dls are actually needed!
    std::vector<int> gidsA, gidsB;
    auto push_uniq = [](std::vector<int>& v, int x) {
        if (std::find(v.begin(), v.end(), x) == v.end()) v.push_back(x);
    };
    bool need_dl[3] = {false, false, false}; // index: dl/2 + 1 -> -2:0, 0:1, +2:2
    for (const auto& ta : A) {
        for (const auto& tb : B) {
            if (ta.l3 != tb.l3) continue;
            push_uniq(gidsA, ta.gid);
            push_uniq(gidsB, tb.gid);
            need_dl[(ta.l1 - ta.l2) / 2 + 1] = true;
            need_dl[(tb.l1 - tb.l2) / 2 + 1] = true;
        }
    }
    if (gidsA.empty()) return 0.0;

    double c_coul = identity_mode ? 0.0 : 1.5 * cfg.alpha_s;
    double c_lin = identity_mode ? 0.0 : cfg.c_lin;
    int lmax = cfg.jmax + 2;

    // Precompute PairGrid for (p12, pbar12)
    // Note: in dimensionless units, p12 decays like exp(-2*a*p12^2), so v_scale = 2.5/sqrt(a)
    double am = 0.5 * (aA + aB);
    double bm = (aA * bA + aB * bB) / (aA + aB);
    double v_scale = 2.8 / std::sqrt(am);
    PairGrid pg(cfg.Nv, cfg.Nvb, lmax, v_scale, cfg.split_linear);
    int nc = static_cast<int>(pg.sc_nodes.size());

    // Gauss-Legendre on u in [-1, 1]
    Quad qu = gauss_legendre(cfg.Nu);
    // Precompute Wigner d^{j12}_{l12, dl}(arccos u) for all u, dl in {-2, 0, +2}, l12 in [-jmax, jmax], j12 in [0, jmax]!
    // Note: u = cos(beta), so c2 = sqrt((1+u)/2), s2 = sqrt((1-u)/2)
    int jmax = cfg.jmax;
    int n_l12 = 2 * jmax + 1;
    // Storage: dtab[idl][l12 + jmax][iu][j12] -> compact flat!
    auto d_idx = [&](int idl, int il, int iu, int j) {
        return (((idl * n_l12 + il) * cfg.Nu + iu) * (jmax + 1) + j);
    };
    std::vector<double> dtab;
    dtab.assign(3 * n_l12 * cfg.Nu * (jmax + 1), 0.0);
    std::vector<double> dtmp;
    for (int idl = 0; idl < 3; ++idl) {
        if (!need_dl[idl]) continue;
        int dl = (idl - 1) * 2;
        for (int il = 0; il < n_l12; ++il) {
            int l12 = il - jmax;
            for (int iu = 0; iu < cfg.Nu; ++iu) {
                double u = qu.x[iu];
                double c2 = std::sqrt(std::max(0.0, 0.5 * (1.0 + u)));
                double s2 = std::sqrt(std::max(0.0, 0.5 * (1.0 - u)));
                wigner_d_table(jmax, l12, dl, u, c2, s2, dtmp);
                for (int j = 0; j <= jmax; ++j) dtab[d_idx(idl, il, iu, j)] = dtmp[j];
            }
        }
    }

    // Check which (j12, l12) actually have nonzero C coefficients!
    // Precompute d^J_{mu, l12 - l3}(pi/2) for mu in {-1, 0, +1}, l3 in {-1, +1}
    struct PairContrib {
        cd coef; // Exact complex (C_A)* C_B from Eq. (143): exp(i pi/2 * ((l2-l2bar)+(l1bar-l1)+(mubar-mu)))
        int gidA, gidB;
        int il12A, il12B; // 0:(-1,-1), 1:(-1,+1), 2:(+1,-1), 3:(+1,+1)
    };
    static constexpr cd I_POW[4] = {cd(1.0, 0.0), cd(0.0, 1.0), cd(-1.0, 0.0), cd(0.0, -1.0)};
    const int idl_of[4] = {1, 0, 2, 1};
    // Index by (j12, l12+jmax)
    std::vector<std::vector<PairContrib>> active((jmax + 1) * n_l12);
    for (int j12 = 0; j12 <= jmax; ++j12) {
        for (int l12 = -j12; l12 <= j12; ++l12) {
            auto& bucket = active[j12 * n_l12 + (l12 + jmax)];
            for (const auto& ta : A) {
                if (j12 < std::abs(ta.l1 - ta.l2)) continue;
                int mA = l12 - ta.l3;
                if (std::abs(mA) > J) continue;
                double dA = wigner_d_single(J, ta.mu, mA, 0.5 * PI);
                if (std::abs(dA) < 1e-15) continue;
                for (const auto& tb : B) {
                    if (ta.l3 != tb.l3) continue;
                    if (j12 < std::abs(tb.l1 - tb.l2)) continue;
                    int mB = l12 - tb.l3;
                    if (std::abs(mB) > J) continue;
                    double dB = wigner_d_single(J, tb.mu, mB, 0.5 * PI);
                    if (std::abs(dB) < 1e-15) continue;
                    // Exact Eq. (143) phase (handles odd mubar - mu giving +/-i!)
                    int q_ph = (tb.l2 - ta.l2) + (ta.l1 - tb.l1) + (ta.mu - tb.mu);
                    cd ph = I_POW[((q_ph % 4) + 4) % 4];
                    cd cf = ph * (ta.coeff * tb.coeff * 0.5 * (2.0 * j12 + 1.0) * dA * dB);
                    if (std::abs(cf) < 1e-15) continue;
                    int il12A = (ta.l1 == 1 ? 2 : 0) + (ta.l2 == 1 ? 1 : 0);
                    int il12B = (tb.l1 == 1 ? 2 : 0) + (tb.l2 == 1 ? 1 : 0);
                    // Merge identical (gidA, gidB, il12A, il12B)
                    bool merged = false;
                    for (auto& pc : bucket) {
                        if (pc.gidA == ta.gid && pc.gidB == tb.gid && pc.il12A == il12A && pc.il12B == il12B) {
                            pc.coef += cf;
                            merged = true;
                            break;
                        }
                    }
                    if (!merged) bucket.push_back({cf, ta.gid, tb.gid, il12A, il12B});
                }
            }
        }
    }

    // Precompute two-body C_{l,s}^{j12; l1,l2} weights for every (j12, il12A, il12B) -> list of (l, weight)
    // Keeping all 4 (l1, l2) pairs avoids conflating (+1,+1) with (-1,-1) (which flips s=1 sign!).
    const int l1_of[4] = {-1, -1, +1, +1};
    const int l2_of[4] = {-1, +1, -1, +1};
    std::vector<std::vector<std::pair<int, double>>> Cw((jmax + 1) * 16);
    for (int j12 = 0; j12 <= jmax; ++j12) {
        for (int ilA = 0; ilA < 4; ++ilA) {
            for (int ilB = 0; ilB < 4; ++ilB) {
                auto& vec = Cw[j12 * 16 + ilA * 4 + ilB];
                for (int s = 0; s <= 2; ++s) {
                    for (int l = std::abs(j12 - s); l <= j12 + s; ++l) {
                        double cA = two_body_C(j12, l, s, l1_of[ilA], l2_of[ilA]);
                        double cB = two_body_C(j12, l, s, l1_of[ilB], l2_of[ilB]);
                        double wt = cA * cB;
                        if (std::abs(wt) > 1e-15) vec.push_back({l, wt});
                    }
                }
            }
        }
    }

    // Gauss-Legendre on p3 in (0, p3_max) — exact replacement of Gauss-Laguerre in x = 3 a p3^2!
    double p3_max = std::max(5.0, bm + 5.5 / std::sqrt(3.0 * am));
    Quad qx = gauss_legendre(cfg.Nx);

    // Spline grid on p12 in [0, p12_max] — cluster near 0 via p12 = p12_max * t^2.5 so sqrt(p12) ~ t^1.25 is C^1!
    double p12_max = std::max(5.0, 0.5 * bm + 4.5 / std::sqrt(2.0 * am));
    int Nsp = cfg.Np_spline;
    std::vector<double> psp(Nsp);
    for (int i = 0; i < Nsp; ++i) {
        double t = static_cast<double>(i) / (Nsp - 1);
        psp[i] = p12_max * std::pow(t, 2.5);
    }

    // Helper: compute exact Psi_tilde(p12, p3; j12, l12, dl, gid) for a given (side, a, b, p3, p12)
    auto eval_theta = [&](double p12, double p3, double a, double b, int j12, int il, int idl, int gid) -> cd {
        double sq = std::sqrt(4.0 * p12 * p12 + p3 * p3);
        double pre = std::sqrt(p12) / (2.0 * std::sqrt(sq));
        double expo = -0.5 * a * (6.0 * b * b - 4.0 * b * (sq + p3) + 4.0 * p12 * p12 + 3.0 * p3 * p3);
        double F = pre * std::exp(expo);
        cd acc(0.0, 0.0);
        for (int iu = 0; iu < cfg.Nu; ++iu) {
            double u = qu.x[iu];
            double dd = dtab[d_idx(idl, il, iu, j12)];
            if (std::abs(dd) < 1e-16) continue;
            double kin = std::sqrt(std::max(0.0, 8.0 * p12 * p12 + 2.0 * p3 * p3 * (1.0 - u * u)));
            double gu = std::exp(-0.5 * a * p3 * p3 * u * u);
            acc += (qu.w[iu] * kin * dd * gu) * gamma_eval(gid, u, p12, p3);
        }
        return F * acc;
    };

    // Map unique (side, gid, j12, il, idl) needed
    // And for identity_mode, skip PairGrid completely: just sum int p3 dp3 int dp12/4 |Psi_tilde|^2 * 4 = int p3 dp3 dp12 |Psi_tilde|^2!
    cd total(0.0, 0.0);
    Quad qp_id = gauss_legendre(80);
    std::vector<cd> ysp(Nsp);

    for (int ix = 0; ix < cfg.Nx; ++ix) {
        double p3 = 0.5 * p3_max * (qx.x[ix] + 1.0);
        double dp3 = 0.5 * p3_max * qx.w[ix];
        // Eq. (168) has sqrt(p3) inside Psi_tilde, so Psi_tilde* Psi_tilde * p3 dp3 = F^2 * p3^2 dp3!
        double w_p3 = p3 * p3 * dp3;

        // Build spline/direct arrays keyed by (side, gid, j12, il, idl) on-demand for this p3
        // To save RAM and avoid hashing, iterate (j12, il) outside!
        for (int j12 = 0; j12 <= jmax; ++j12) {
            for (int il = 0; il < n_l12; ++il) {
                const auto& bucket = active[j12 * n_l12 + il];
                if (bucket.empty()) continue;

                // Collect unique (side, gid, idl) in this (j12, il) bucket
                std::vector<std::tuple<int, int, int>> keys;
                auto get_key = [&](int side, int gid, int idl) -> int {
                    auto t = std::make_tuple(side, gid, idl);
                    for (size_t k = 0; k < keys.size(); ++k)
                        if (keys[k] == t) return static_cast<int>(k);
                    keys.push_back(t);
                    return static_cast<int>(keys.size()) - 1;
                };
                for (const auto& pc : bucket) {
                    if (std::abs(pc.coef) < 1e-15) continue;
                    get_key(0, pc.gidA, idl_of[pc.il12A]);
                    get_key(1, pc.gidB, idl_of[pc.il12B]);
                }

                // Check parity in u fast-skip: if gid == 0 and dl == 0 and (j12 + l12) odd -> vanishes identically!
                int l12 = il - jmax;
                auto is_zero_sym = [&](int gid, int idl) {
                    return (gid == 0 && idl == 1 && ((j12 + l12) % 2 != 0));
                };

                // Precompute Theta arrays for each key on p-grids (or identity grid)
                int nk = static_cast<int>(keys.size());
                std::vector<bool> zero_key(nk, false);
                std::vector<std::vector<cd>> fp, fm, fpc, fmc, fid;
                if (identity_mode) fid.resize(nk);
                else {
                    fp.resize(nk);
                    fm.resize(nk);
                    fpc.resize(nk);
                    fmc.resize(nk);
                }

                for (int k = 0; k < nk; ++k) {
                    auto [side, gid, idl] = keys[k];
                    if (is_zero_sym(gid, idl)) {
                        zero_key[k] = true;
                        continue;
                    }
                    double a = (side == 0) ? aA : aB;
                    double b = (side == 0) ? bA : bB;
                    if (identity_mode) {
                        fid[k].resize(qp_id.x.size());
                        for (size_t ip = 0; ip < qp_id.x.size(); ++ip) {
                            double p12 = 0.5 * p12_max * (qp_id.x[ip] + 1.0);
                            fid[k][ip] = eval_theta(p12, p3, a, b, j12, il, idl, gid);
                        }
                    } else if (cfg.use_spline) {
                        for (int i = 0; i < Nsp; ++i) {
                            ysp[i] = eval_theta(psp[i], p3, a, b, j12, il, idl, gid);
                        }
                        ZSpline sp;
                        sp.build(psp, ysp);
                        fp[k].resize(pg.nv * pg.nvb);
                        fm[k].resize(pg.nv * pg.nvb);
                        for (size_t i = 0; i < fp[k].size(); ++i) {
                            fp[k][i] = sp.eval(pg.Pp[i]);
                            fm[k][i] = sp.eval(pg.Pm[i]);
                        }
                        fpc[k].resize(pg.nv * nc);
                        fmc[k].resize(pg.nv * nc);
                        for (size_t i = 0; i < fpc[k].size(); ++i) {
                            fpc[k][i] = sp.eval(pg.Ppc[i]);
                            fmc[k][i] = sp.eval(pg.Pmc[i]);
                        }
                    } else {
                        fp[k].resize(pg.nv * pg.nvb);
                        fm[k].resize(pg.nv * pg.nvb);
                        for (size_t i = 0; i < fp[k].size(); ++i) {
                            fp[k][i] = eval_theta(pg.Pp[i], p3, a, b, j12, il, idl, gid);
                            fm[k][i] = eval_theta(pg.Pm[i], p3, a, b, j12, il, idl, gid);
                        }
                        fpc[k].resize(pg.nv * nc);
                        fmc[k].resize(pg.nv * nc);
                        for (size_t i = 0; i < fpc[k].size(); ++i) {
                            fpc[k][i] = eval_theta(pg.Ppc[i], p3, a, b, j12, il, idl, gid);
                            fmc[k][i] = eval_theta(pg.Pmc[i], p3, a, b, j12, il, idl, gid);
                        }
                    }
                }

                // Accumulate all contributions in this (j12, il) bucket!
                for (const auto& pc : bucket) {
                    if (std::abs(pc.coef) < 1e-15) continue;
                    int kA = get_key(0, pc.gidA, idl_of[pc.il12A]);
                    int kB = get_key(1, pc.gidB, idl_of[pc.il12B]);
                    if (zero_key[kA] || zero_key[kB]) continue;
                    if (identity_mode) {
                        if (pc.il12A != pc.il12B) continue; // delta_{l1 l1'} delta_{l2 l2'}
                        cd s = 0.0;
                        for (size_t ip = 0; ip < qp_id.x.size(); ++ip) {
                            double dp12 = 0.5 * p12_max * qp_id.w[ip];
                            s += dp12 * std::conj(fid[kA][ip]) * fid[kB][ip];
                        }
                        total += w_p3 * pc.coef * s;
                    } else {
                        const auto& cwl = Cw[j12 * 16 + pc.il12A * 4 + pc.il12B];
                        if (cwl.empty()) continue;
                        cd v_sum = 0.0;
                        for (auto [l, wt] : cwl) {
                            v_sum += wt * pg.eval_l_pair(l, c_lin, c_coul, fp[kA], fp[kB], fm[kB], fpc[kA], fmc[kB]);
                        }
                        // Eq. (141) has (dpbar/2)(dp/2) = 1/4, and (139) has 4 * (1/4) = 1!
                        // Wait: check two-body (60) vs (59): in (59), factor 4 w1 w2 = 4 pbar p; in (141), (dpbar/2)(dp/2)*4 = dpbar dp!
                        // So eval_l_pair computes int p dp pbar dpbar O_l, which MATCHES Eq. (60) & (141) directly!
                        total += w_p3 * pc.coef * v_sum;
                    }
                }
            }
        }
    }
    return identity_mode ? total : 3.0 * total;
}

double pot_or_id_3g(const std::vector<Term3g>& A, double aA, double bA,
                    const std::vector<Term3g>& B, double aB, double bB,
                    int J, const Solver3gConfig& cfg, bool identity_mode = false) {
    cd total = pot_or_id_3g_c(A, aA, bA, B, aB, bB, J, cfg, identity_mode);
    if (std::abs(total.imag()) > 1e-7 * std::max(1.0, std::abs(total.real()))) {
        std::cerr << "WARNING: nonzero imag in pot_or_id_3g: " << total << "\n";
    }
    return total.real();
}

// ---------- Shared-(a,b) simultaneous N x N full-basis Hamiltonian matrix builder ----------
// Computes V[r][c] (normalized by sqrt(ov[r]*ov[c])) and optional diagonal id_wick[r] in ONE pass
// over (ix, j12, il) so PairGrid, dtab, eval_theta, and eval_l_pair are reused across all pairs!
struct FullBasisResult {
    std::vector<std::string> names;      // Angular basis names (length nb_ang)
    std::vector<std::pair<double, double>> shells; // Radial Gaussian shells (length ns)
    std::vector<std::string> full_names; // Expanded names (length nb = ns * nb_ang)
    double a = 0.0, b = 0.0;             // Convenience for ns == 1
    std::vector<double> diag_norms;
    std::vector<double> id_wick_ratios;  // Diagonal <O=1>_Wick / Re(S_ii)
    std::vector<std::vector<cd>> S;      // Diagonally equilibrated complex Hermitian overlap (diag(S)=1)
    std::vector<std::vector<cd>> H;      // Diagonally equilibrated complex Hermitian Hamiltonian
    std::vector<double> evals;           // Generalized complex Hermitian eigenvalues of H v = E S v
    std::vector<double> evals_real_only; // Generalized eigenvalues of Re(H) v = E Re(S) v
    std::vector<std::vector<cd>> evecs;  // evecs[row][eig_idx], v^dag S v = I
    double max_imag_H_offdiag = 0.0;
    double max_imag_S_offdiag = 0.0;
    double max_herm_err = 0.0;
    double max_S_herm_err = 0.0;
    double max_eig_resid = 0.0;
    double max_S_orth_err = 0.0;
    double min_eig_S = 0.0;
    double cond_S = 0.0;
    double max_T_basis_imag_H = -1.0;    // Max |Im| after transforming to T-real basis (when applicable)
    double max_T_basis_imag_S = -1.0;
};

FullBasisResult eval_full_basis_3g_mg(const std::vector<std::string>& names, int J, int P,
                                      const std::vector<std::pair<double, double>>& shells,
                                      const Solver3gConfig& cfg,
                                      bool check_id = false, bool check_herm = false) {
    int nb_ang = static_cast<int>(names.size());
    int ns = static_cast<int>(shells.size());
    int nb = ns * nb_ang;
    std::vector<std::vector<Term3g>> basis(nb_ang);
    FullBasisResult res;
    res.names = names;
    res.shells = shells;
    res.a = shells[0].first;
    res.b = shells[0].second;
    res.full_names.resize(nb);
    for (int s = 0; s < ns; ++s) {
        for (int r = 0; r < nb_ang; ++r) {
            if (ns == 1) res.full_names[r] = names[r];
            else res.full_names[s * nb_ang + r] = names[r] + "@g" + std::to_string(s);
        }
    }
    res.diag_norms.assign(nb, 0.0);
    res.id_wick_ratios.assign(nb, -1.0);
    res.S.assign(nb, std::vector<cd>(nb, cd(0.0, 0.0)));
    res.H.assign(nb, std::vector<cd>(nb, cd(0.0, 0.0)));
    for (int r = 0; r < nb_ang; ++r) {
        basis[r] = build_3g_state(names[r], J, P);
        if (basis[r].empty()) throw std::runtime_error("empty basis state: " + names[r]);
    }

    // Complex overlap S_raw and kinetic T_raw in a single shared 3D GL pass (exact Eq. 132 & 99!)
    // Use nw=64 when mixing multiple Gaussian shells so narrower shells remain accurate to ~1e-8.
    std::vector<std::vector<cd>> S_raw, T_raw;
    norm_and_kin_matrix_3g_c(basis, shells, check_herm, (ns > 1 ? 64 : 48), S_raw, T_raw);
    std::vector<double> inv_sqrt_d(nb, 1.0);
    for (int i = 0; i < nb; ++i) {
        res.diag_norms[i] = S_raw[i][i].real();
        if (res.diag_norms[i] <= 1e-18) throw std::runtime_error("non-positive diag norm");
        inv_sqrt_d[i] = 1.0 / std::sqrt(res.diag_norms[i]);
    }

    int jmax = cfg.jmax;
    int n_l12 = 2 * jmax + 1;
    int lmax = jmax + 2;
    double c_coul = 1.5 * cfg.alpha_s;
    double c_lin = cfg.c_lin;
    double a_min = shells[0].first, b_max = shells[0].second;
    for (int s = 1; s < ns; ++s) {
        a_min = std::min(a_min, shells[s].first);
        b_max = std::max(b_max, shells[s].second);
    }
    double v_scale = 2.8 / std::sqrt(a_min);
    PairGrid pg(cfg.Nv, cfg.Nvb, lmax, v_scale, cfg.split_linear);
    Quad qu = gauss_legendre(cfg.Nu);
    static constexpr cd I_POW[4] = {cd(1.0, 0.0), cd(0.0, 1.0), cd(-1.0, 0.0), cd(0.0, -1.0)};
    const int idl_of[4] = {1, 0, 2, 1};
    const int l1_of[4] = {-1, -1, +1, +1};
    const int l2_of[4] = {-1, +1, -1, +1};

    bool need_dl[3] = {false, false, false};
    for (int r = 0; r < nb_ang; ++r)
        for (const auto& t : basis[r]) need_dl[(t.l1 - t.l2) / 2 + 1] = true;

    auto d_idx = [&](int idl, int il, int iu, int j) {
        return (((idl * n_l12 + il) * cfg.Nu + iu) * (jmax + 1) + j);
    };
    std::vector<double> dtab(3 * n_l12 * cfg.Nu * (jmax + 1), 0.0), dtmp;
    for (int idl = 0; idl < 3; ++idl) {
        if (!need_dl[idl]) continue;
        int dl = (idl - 1) * 2;
        for (int il = 0; il < n_l12; ++il) {
            int l12 = il - jmax;
            for (int iu = 0; iu < cfg.Nu; ++iu) {
                double u = qu.x[iu];
                double c2 = std::sqrt(std::max(0.0, 0.5 * (1.0 + u)));
                double s2 = std::sqrt(std::max(0.0, 0.5 * (1.0 - u)));
                wigner_d_table(jmax, l12, dl, u, c2, s2, dtmp);
                for (int j = 0; j <= jmax; ++j) dtab[d_idx(idl, il, iu, j)] = dtmp[j];
            }
        }
    }

    std::vector<std::vector<std::pair<int, double>>> Cw((jmax + 1) * 16);
    for (int j12 = 0; j12 <= jmax; ++j12) {
        for (int ilA = 0; ilA < 4; ++ilA) {
            for (int ilB = 0; ilB < 4; ++ilB) {
                auto& vec = Cw[j12 * 16 + ilA * 4 + ilB];
                for (int s = 0; s <= 2; ++s) {
                    for (int l = std::abs(j12 - s); l <= j12 + s; ++l) {
                        double wt = two_body_C(j12, l, s, l1_of[ilA], l2_of[ilA])
                                  * two_body_C(j12, l, s, l1_of[ilB], l2_of[ilB]);
                        if (std::abs(wt) > 1e-15) vec.push_back({l, wt});
                    }
                }
            }
        }
    }

    struct MatPC {
        int r, c;
        cd coef;
        int gidA, gidB;
        int il12A, il12B;
    };
    std::vector<std::vector<MatPC>> active((jmax + 1) * n_l12);
    int mspan = 2 * J + 1;
    std::vector<double> dJtab(mspan * mspan, 0.0);
    for (int mu = -J; mu <= J; ++mu)
        for (int m = -J; m <= J; ++m)
            dJtab[(mu + J) * mspan + (m + J)] = wigner_d_single(J, mu, m, 0.5 * PI);

    for (int j12 = 0; j12 <= jmax; ++j12) {
        for (int l12 = -j12; l12 <= j12; ++l12) {
            auto& bucket = active[j12 * n_l12 + (l12 + jmax)];
            std::map<std::tuple<int, int, int, int, int, int>, cd> acc_map;
            for (int r = 0; r < nb_ang; ++r) {
                for (const auto& ta : basis[r]) {
                    if (j12 < std::abs(ta.l1 - ta.l2)) continue;
                    int mA = l12 - ta.l3;
                    if (std::abs(mA) > J) continue;
                    double dA = dJtab[(ta.mu + J) * mspan + (mA + J)];
                    if (std::abs(dA) < 1e-15) continue;
                    int il12A = (ta.l1 == 1 ? 2 : 0) + (ta.l2 == 1 ? 1 : 0);
                    for (int c = 0; c < nb_ang; ++c) {
                        for (const auto& tb : basis[c]) {
                            if (ta.l3 != tb.l3) continue;
                            if (j12 < std::abs(tb.l1 - tb.l2)) continue;
                            int mB = l12 - tb.l3;
                            if (std::abs(mB) > J) continue;
                            double dB = dJtab[(tb.mu + J) * mspan + (mB + J)];
                            if (std::abs(dB) < 1e-15) continue;
                            int q_ph = (tb.l2 - ta.l2) + (ta.l1 - tb.l1) + (ta.mu - tb.mu);
                            cd ph = I_POW[((q_ph % 4) + 4) % 4];
                            cd cf = ph * (ta.coeff * tb.coeff * 0.5 * (2.0 * j12 + 1.0) * dA * dB);
                            if (std::abs(cf) < 1e-15) continue;
                            int il12B = (tb.l1 == 1 ? 2 : 0) + (tb.l2 == 1 ? 1 : 0);
                            acc_map[{r, c, ta.gid, tb.gid, il12A, il12B}] += cf;
                        }
                    }
                }
            }
            for (const auto& [k, cf] : acc_map) {
                if (std::abs(cf) > 1e-15) {
                    auto [r, c, gA, gB, iA, iB] = k;
                    bucket.push_back({r, c, cf, gA, gB, iA, iB});
                }
            }
        }
    }

    double p3_max = std::max(5.0, b_max + 5.5 / std::sqrt(3.0 * a_min));
    double p12_max = std::max(5.0, 0.5 * b_max + 4.5 / std::sqrt(2.0 * a_min));
    Quad qx = gauss_legendre(cfg.Nx);
    Quad qp_id = gauss_legendre(80);
    int Nsp = cfg.Np_spline;
    std::vector<double> psp(Nsp);
    for (int i = 0; i < Nsp; ++i) {
        double t = static_cast<double>(i) / (Nsp - 1);
        psp[i] = p12_max * std::pow(t, 2.5);
    }
    SplinePlan splan;
    splan.init(psp);
    std::vector<int> idx_p, idx_m, idx_pc, idx_mc;
    std::vector<double> dx_p, dx_m, dx_pc, dx_mc;
    splan.precompute_queries(pg.Pp, idx_p, dx_p);
    splan.precompute_queries(pg.Pm, idx_m, dx_m);
    splan.precompute_queries(pg.Ppc, idx_pc, dx_pc);
    splan.precompute_queries(pg.Pmc, idx_mc, dx_mc);
    std::vector<cd> sp_z(Nsp), sp_b(Nsp), sp_c(Nsp), sp_d(Nsp);

    std::vector<int> uniq_gids;
    std::map<int, int> gid_slot;
    for (int r = 0; r < nb_ang; ++r) {
        for (const auto& t : basis[r]) {
            if (gid_slot.find(t.gid) == gid_slot.end()) {
                gid_slot[t.gid] = static_cast<int>(uniq_gids.size());
                uniq_gids.push_back(t.gid);
            }
        }
    }
    int ngid = static_cast<int>(uniq_gids.size());
    int Nu = cfg.Nu;
    int Nid = static_cast<int>(qp_id.x.size());
    std::vector<double> pid(Nid), wpid(Nid);
    for (int ip = 0; ip < Nid; ++ip) {
        pid[ip] = 0.5 * p12_max * (qp_id.x[ip] + 1.0);
        wpid[ip] = 0.5 * p12_max * qp_id.w[ip];
    }
    std::vector<double> sp_sqp(Nsp), sp_4p2(Nsp), sp_8p2(Nsp);
    for (int i = 0; i < Nsp; ++i) {
        sp_sqp[i] = std::sqrt(psp[i]);
        sp_4p2[i] = 4.0 * psp[i] * psp[i];
        sp_8p2[i] = 8.0 * psp[i] * psp[i];
    }
    std::vector<double> id_sqp(Nid), id_4p2(Nid), id_8p2(Nid);
    for (int i = 0; i < Nid; ++i) {
        id_sqp[i] = std::sqrt(pid[i]);
        id_4p2[i] = 4.0 * pid[i] * pid[i];
        id_8p2[i] = 8.0 * pid[i] * pid[i];
    }

    std::vector<double> bwt_sp(ns * Nsp * Nu), bwt_id(ns * Nid * Nu);
    std::vector<cd> gam_sp(ngid * Nsp * Nu), gam_id(ngid * Nid * Nu);
    std::vector<std::vector<cd>> fp, fm, fpc, fmc, fid;
    std::vector<std::pair<int, int>> keys;
    std::vector<bool> zero_key;
    std::vector<std::vector<cd>> Vmat(nb, std::vector<cd>(nb, cd(0.0, 0.0)));
    std::vector<cd> id_diag(nb, cd(0.0, 0.0));
    std::vector<cd> ysp(Nsp);
    std::vector<double> gu_tab(ns * Nu), om_u2(Nu);

    std::vector<cd> lcache_val;
    std::vector<int> lcache_gen;
    std::vector<cd> idcache_val;
    std::vector<int> idcache_gen;
    int gen = 0;

    for (int ix = 0; ix < cfg.Nx; ++ix) {
        double p3 = 0.5 * p3_max * (qx.x[ix] + 1.0);
        double dp3 = 0.5 * p3_max * qx.w[ix];
        double w_p3 = p3 * p3 * dp3;
        double p3_2 = p3 * p3;
        for (int iu = 0; iu < Nu; ++iu) {
            double u = qu.x[iu];
            om_u2[iu] = 2.0 * p3_2 * (1.0 - u * u);
            for (int s = 0; s < ns; ++s) {
                gu_tab[s * Nu + iu] = qu.w[iu] * std::exp(-0.5 * shells[s].first * p3_2 * u * u);
            }
        }
        for (int s = 0; s < ns; ++s) {
            double a_s = shells[s].first, b_s = shells[s].second;
            for (int i = 0; i < Nsp; ++i) {
                double sq = std::sqrt(sp_4p2[i] + p3_2);
                double F = (sp_sqp[i] / (2.0 * std::sqrt(sq))) * std::exp(-0.5 * a_s * (6.0 * b_s * b_s - 4.0 * b_s * (sq + p3) + sp_4p2[i] + 3.0 * p3_2));
                double* dst = &bwt_sp[(s * Nsp + i) * Nu];
                const double* gu = &gu_tab[s * Nu];
                for (int iu = 0; iu < Nu; ++iu) {
                    double kin = std::sqrt(std::max(0.0, sp_8p2[i] + om_u2[iu]));
                    dst[iu] = F * kin * gu[iu];
                }
            }
            if (check_id) {
                for (int i = 0; i < Nid; ++i) {
                    double sq = std::sqrt(id_4p2[i] + p3_2);
                    double F = (id_sqp[i] / (2.0 * std::sqrt(sq))) * std::exp(-0.5 * a_s * (6.0 * b_s * b_s - 4.0 * b_s * (sq + p3) + id_4p2[i] + 3.0 * p3_2));
                    double* dst = &bwt_id[(s * Nid + i) * Nu];
                    const double* gu = &gu_tab[s * Nu];
                    for (int iu = 0; iu < Nu; ++iu) {
                        double kin = std::sqrt(std::max(0.0, id_8p2[i] + om_u2[iu]));
                        dst[iu] = F * kin * gu[iu];
                    }
                }
            }
        }
        for (int i = 0; i < Nsp; ++i) {
            for (int g = 0; g < ngid; ++g) {
                int gid = uniq_gids[g];
                cd* dst = &gam_sp[(g * Nsp + i) * Nu];
                if (gid == 0) {
                    for (int iu = 0; iu < Nu; ++iu) dst[iu] = cd(1.0, 0.0);
                } else {
                    for (int iu = 0; iu < Nu; ++iu) dst[iu] = gamma_eval(gid, qu.x[iu], psp[i], p3);
                }
            }
        }
        if (check_id) {
            for (int i = 0; i < Nid; ++i) {
                for (int g = 0; g < ngid; ++g) {
                    int gid = uniq_gids[g];
                    cd* dst = &gam_id[(g * Nid + i) * Nu];
                    if (gid == 0) {
                        for (int iu = 0; iu < Nu; ++iu) dst[iu] = cd(1.0, 0.0);
                    } else {
                        for (int iu = 0; iu < Nu; ++iu) dst[iu] = gamma_eval(gid, qu.x[iu], pid[i], p3);
                    }
                }
            }
        }

        for (int j12 = 0; j12 <= jmax; ++j12) {
            for (int il = 0; il < n_l12; ++il) {
                const auto& bucket = active[j12 * n_l12 + il];
                if (bucket.empty()) continue;
                int l12 = il - jmax;
                auto is_zero_sym = [&](int gid, int idl) {
                    return (gid == 0 && idl == 1 && ((j12 + l12) % 2 != 0));
                };
                keys.clear();
                auto get_key = [&](int gid, int idl) -> int {
                    for (size_t k = 0; k < keys.size(); ++k)
                        if (keys[k].first == gid && keys[k].second == idl) return static_cast<int>(k);
                    keys.emplace_back(gid, idl);
                    return static_cast<int>(keys.size()) - 1;
                };
                for (const auto& pc : bucket) {
                    get_key(pc.gidA, idl_of[pc.il12A]);
                    get_key(pc.gidB, idl_of[pc.il12B]);
                }
                int nk = static_cast<int>(keys.size());
                int nsk = ns * nk;
                zero_key.assign(nk, false);
                if (static_cast<int>(fp.size()) < nsk) {
                    fp.resize(nsk); fm.resize(nsk); fpc.resize(nsk); fmc.resize(nsk);
                    if (check_id) fid.resize(nsk);
                }
                for (int k = 0; k < nk; ++k) {
                    auto [gid, idl] = keys[k];
                    if (is_zero_sym(gid, idl)) {
                        zero_key[k] = true;
                        continue;
                    }
                    int g = gid_slot[gid];
                    const double* dptr = &dtab[d_idx(idl, il, 0, j12)];
                    int stride_u = jmax + 1;
                    for (int s = 0; s < ns; ++s) {
                        int sk = s * nk + k;
                        for (int i = 0; i < Nsp; ++i) {
                            const double* bw = &bwt_sp[(s * Nsp + i) * Nu];
                            const cd* gm = &gam_sp[(g * Nsp + i) * Nu];
                            cd acc(0.0, 0.0);
                            if (gid == 0) {
                                double ar = 0.0;
                                for (int iu = 0; iu < Nu; ++iu) ar += bw[iu] * dptr[iu * stride_u];
                                acc = cd(ar, 0.0);
                            } else {
                                for (int iu = 0; iu < Nu; ++iu) acc += (bw[iu] * dptr[iu * stride_u]) * gm[iu];
                            }
                            ysp[i] = acc;
                        }
                        splan.fit_eval(ysp, idx_p, dx_p, fp[sk], idx_m, dx_m, fm[sk], idx_pc, dx_pc, fpc[sk], idx_mc, dx_mc, fmc[sk], sp_z, sp_b, sp_c, sp_d);
                        if (check_id) {
                            fid[sk].resize(Nid);
                            for (int i = 0; i < Nid; ++i) {
                                const double* bw = &bwt_id[(s * Nid + i) * Nu];
                                const cd* gm = &gam_id[(g * Nid + i) * Nu];
                                cd acc(0.0, 0.0);
                                if (gid == 0) {
                                    double ar = 0.0;
                                    for (int iu = 0; iu < Nu; ++iu) ar += bw[iu] * dptr[iu * stride_u];
                                    acc = cd(ar, 0.0);
                                } else {
                                    for (int iu = 0; iu < Nu; ++iu) acc += (bw[iu] * dptr[iu * stride_u]) * gm[iu];
                                }
                                fid[sk][i] = acc;
                            }
                        }
                    }
                }
                ++gen;
                int lneed = nsk * nsk * (lmax + 1);
                if (static_cast<int>(lcache_gen.size()) < lneed) {
                    lcache_val.assign(lneed, cd(0.0, 0.0));
                    lcache_gen.assign(lneed, 0);
                }
                int idneed = nsk * nsk;
                if (check_id && static_cast<int>(idcache_gen.size()) < idneed) {
                    idcache_val.assign(idneed, cd(0.0, 0.0));
                    idcache_gen.assign(idneed, 0);
                }
                // Pre-map pc indices for this bucket once (tiny optimization)
                for (const auto& pc : bucket) {
                    int kA = get_key(pc.gidA, idl_of[pc.il12A]);
                    int kB = get_key(pc.gidB, idl_of[pc.il12B]);
                    if (zero_key[kA] || zero_key[kB]) continue;
                    const auto& cwl = Cw[j12 * 16 + pc.il12A * 4 + pc.il12B];
                    for (int sA = 0; sA < ns; ++sA) {
                        int skA = sA * nk + kA;
                        int row = sA * nb_ang + pc.r;
                        for (int sB = (check_herm ? 0 : sA); sB < ns; ++sB) {
                            int col = sB * nb_ang + pc.c;
                            if (!check_herm && col < row) continue;
                            int skB = sB * nk + kB;
                            if (check_id && row == col && pc.il12A == pc.il12B) {
                                int ik = skA * nsk + skB;
                                if (idcache_gen[ik] != gen) {
                                    cd s(0.0, 0.0);
                                    for (int ip = 0; ip < Nid; ++ip) s += wpid[ip] * std::conj(fid[skA][ip]) * fid[skB][ip];
                                    idcache_val[ik] = s;
                                    idcache_gen[ik] = gen;
                                }
                                id_diag[row] += w_p3 * pc.coef * idcache_val[ik];
                            }
                            if (cwl.empty()) continue;
                            cd v_sum(0.0, 0.0);
                            int base = (skA * nsk + skB) * (lmax + 1);
                            int base_t = (skB * nsk + skA) * (lmax + 1);
                            for (auto [l, wt] : cwl) {
                                int idx_l = base + l;
                                cd vl;
                                if (lcache_gen[idx_l] == gen) {
                                    vl = lcache_val[idx_l];
                                } else if (!check_herm && lcache_gen[base_t + l] == gen) {
                                    vl = std::conj(lcache_val[base_t + l]);
                                    lcache_val[idx_l] = vl;
                                    lcache_gen[idx_l] = gen;
                                } else {
                                    vl = pg.eval_l_pair(l, c_lin, c_coul, fp[skA], fp[skB], fm[skB], fpc[skA], fmc[skB]);
                                    lcache_val[idx_l] = vl;
                                    lcache_gen[idx_l] = gen;
                                }
                                v_sum += wt * vl;
                            }
                            Vmat[row][col] += w_p3 * pc.coef * v_sum;
                        }
                    }
                }
            }
        }
    }

    // Assemble diagonally equilibrated complex Hermitian S and H = T + 3 V
    std::vector<std::vector<cd>> H_raw(nb, std::vector<cd>(nb, cd(0.0, 0.0)));
    std::vector<std::vector<cd>> S_eq(nb, std::vector<cd>(nb, cd(0.0, 0.0)));
    for (int r = 0; r < nb; ++r) {
        if (check_id) res.id_wick_ratios[r] = id_diag[r].real() / res.diag_norms[r];
        for (int c = (check_herm ? 0 : r); c < nb; ++c) {
            double sc = inv_sqrt_d[r] * inv_sqrt_d[c];
            cd hij = (T_raw[r][c] + 3.0 * Vmat[r][c]) * sc;
            cd sij = S_raw[r][c] * sc;
            H_raw[r][c] = hij;
            S_eq[r][c] = sij;
            if (!check_herm && c > r) {
                H_raw[c][r] = std::conj(hij);
                S_eq[c][r] = std::conj(sij);
            }
        }
    }
    if (check_herm) {
        for (int r = 0; r < nb; ++r) {
            res.max_herm_err = std::max(res.max_herm_err, std::abs(H_raw[r][r].imag()));
            res.max_S_herm_err = std::max(res.max_S_herm_err, std::abs(S_eq[r][r].imag()));
            for (int c = r + 1; c < nb; ++c) {
                res.max_herm_err = std::max(res.max_herm_err, std::abs(H_raw[r][c] - std::conj(H_raw[c][r])));
                res.max_S_herm_err = std::max(res.max_S_herm_err, std::abs(S_eq[r][c] - std::conj(S_eq[c][r])));
            }
        }
    }
    std::vector<std::vector<cd>> H_re_c(nb, std::vector<cd>(nb, cd(0.0, 0.0)));
    std::vector<std::vector<cd>> S_re_c(nb, std::vector<cd>(nb, cd(0.0, 0.0)));
    for (int r = 0; r < nb; ++r) {
        res.H[r][r] = cd(H_raw[r][r].real(), 0.0);
        res.S[r][r] = cd(S_eq[r][r].real(), 0.0);
        H_re_c[r][r] = cd(H_raw[r][r].real(), 0.0);
        S_re_c[r][r] = cd(S_eq[r][r].real(), 0.0);
        for (int c = r + 1; c < nb; ++c) {
            cd h_avg = check_herm ? 0.5 * (H_raw[r][c] + std::conj(H_raw[c][r])) : H_raw[r][c];
            cd s_avg = check_herm ? 0.5 * (S_eq[r][c] + std::conj(S_eq[c][r])) : S_eq[r][c];
            res.H[r][c] = h_avg;
            res.H[c][r] = std::conj(h_avg);
            res.S[r][c] = s_avg;
            res.S[c][r] = std::conj(s_avg);
            H_re_c[r][c] = H_re_c[c][r] = cd(h_avg.real(), 0.0);
            S_re_c[r][c] = S_re_c[c][r] = cd(s_avg.real(), 0.0);
            res.max_imag_H_offdiag = std::max(res.max_imag_H_offdiag, std::abs(h_avg.imag()));
            res.max_imag_S_offdiag = std::max(res.max_imag_S_offdiag, std::abs(s_avg.imag()));
        }
    }
    auto ger = gen_herm_eig_sorted(res.H, res.S);
    res.evals = ger.evals;
    res.evecs = ger.evecs;
    res.max_eig_resid = ger.max_eig_resid;
    res.max_S_orth_err = ger.max_S_orth_err;
    res.min_eig_S = ger.min_eig_S;
    res.cond_S = ger.cond_S;
    // Also evaluate real-only generalized eigenproblem Re(H) v = E Re(S) v for comparison (if Re(S) > 0)
    try {
        res.evals_real_only = gen_herm_eig_sorted(H_re_c, S_re_c).evals;
    } catch (...) {
        res.evals_real_only.assign(nb, std::numeric_limits<double>::quiet_NaN());
    }
    // Check T-real basis transformation (phase i^m from Eq. (143) + AB symmetric/antisymmetric combinations)!
    {
        std::vector<std::vector<cd>> U(nb, std::vector<cd>(nb, cd(0.0, 0.0)));
        bool complete_pairs = true;
        std::vector<bool> used(nb, false);
        static constexpr cd I_POW_U[4] = {cd(1.0, 0.0), cd(0.0, 1.0), cd(-1.0, 0.0), cd(0.0, -1.0)};
        const double inv_s2 = 1.0 / std::sqrt(2.0);
        for (int s = 0; s < ns; ++s) {
            for (int r = 0; r < nb_ang; ++r) {
                int idx = s * nb_ang + r;
                if (used[idx]) continue;
                const std::string& nm = names[r];
                auto pos = nm.rfind('_');
                int m = (pos != std::string::npos) ? std::stoi(nm.substr(pos + 1)) : 0;
                cd ph_m = I_POW_U[m % 4];
                if (nm.rfind("A2ppA_", 0) == 0) {
                    std::string partner = "A2ppB_" + nm.substr(6);
                    int p_idx = -1;
                    for (int r2 = 0; r2 < nb_ang; ++r2)
                        if (names[r2] == partner) p_idx = s * nb_ang + r2;
                    if (p_idx < 0) { complete_pairs = false; break; }
                    U[idx][idx] = ph_m * inv_s2;
                    U[p_idx][idx] = ph_m * inv_s2;
                    U[idx][p_idx] = ph_m * cd(0.0, inv_s2);
                    U[p_idx][p_idx] = ph_m * cd(0.0, -inv_s2);
                    used[idx] = used[p_idx] = true;
                } else if (nm.rfind("A2ppB_", 0) == 0) {
                    complete_pairs = false;
                    break;
                } else {
                    U[idx][idx] = ph_m;
                    used[idx] = true;
                }
            }
            if (!complete_pairs) break;
        }
        if (complete_pairs) {
            auto max_im_trans = [&](const std::vector<std::vector<cd>>& M) {
                double mx = 0.0;
                for (int i = 0; i < nb; ++i) {
                    for (int j = 0; j < nb; ++j) {
                        cd acc(0.0, 0.0);
                        for (int p = 0; p < nb; ++p) {
                            cd mp(0.0, 0.0);
                            for (int q = 0; q < nb; ++q) mp += M[p][q] * U[q][j];
                            acc += std::conj(U[p][i]) * mp;
                        }
                        mx = std::max(mx, std::abs(acc.imag()));
                    }
                }
                return mx;
            };
            res.max_T_basis_imag_H = max_im_trans(res.H);
            res.max_T_basis_imag_S = max_im_trans(res.S);
        }
    }
    return res;
}

FullBasisResult eval_full_basis_3g(const std::vector<std::string>& names, int J, int P,
                                   double a, double b, const Solver3gConfig& cfg,
                                   bool check_id = false, bool check_herm = false) {
    return eval_full_basis_3g_mg(names, J, P, {{a, b}}, cfg, check_id, check_herm);
}

std::vector<std::string> complete_basis_names(int J) {
    if (J == 1) return {"A2p_0", "A2pp_0", "A2p_1", "A2ppA_1", "A2ppB_1", "A2ppC_1"};
    if (J == 2) return {"A2p_1", "A2ppA_1", "A2ppB_1", "A2ppC_1", "A2p_2", "A2ppA_2", "A2ppB_2", "A2ppC_2"};
    if (J == 3) return {"A2p_0", "A2pp_0",
                        "A2p_1", "A2ppA_1", "A2ppB_1", "A2ppC_1",
                        "A2p_2", "A2ppA_2", "A2ppB_2", "A2ppC_2",
                        "A2p_3", "A2ppA_3", "A2ppB_3", "A2ppC_3"};
    throw std::runtime_error("unsupported J for complete basis");
}

std::vector<std::string> basis_4_names_J1() {
    return {"A2p_0", "A2pp_0", "A2p_1", "A2ppA_1"};
}

std::vector<std::string> basis_5_names_J1() {
    return {"A2p_0", "A2pp_0", "A2p_1", "A2ppA_1", "A2ppB_1"};
}

void write_cd_matrix_json(std::ostream& js, const std::vector<std::vector<cd>>& M, bool imag_part) {
    js << "[";
    for (size_t r = 0; r < M.size(); ++r) {
        js << "[";
        for (size_t c = 0; c < M[r].size(); ++c) {
            js << (imag_part ? M[r][c].imag() : M[r][c].real()) << (c + 1 < M[r].size() ? ", " : "");
        }
        js << "]" << (r + 1 < M.size() ? ", " : "");
    }
    js << "]";
}

void write_full_basis_json(std::ostream& js, const FullBasisResult& fb, int J, int P, const std::string& indent = "    ") {
    int nb = static_cast<int>(fb.full_names.size());
    // Compute Mulliken weights Re(v_r^* (S v)_r) (exact sum = 1) and |v_r|^2 normalized
    auto state_weights = [&](int eig_idx, bool mulliken) {
        std::vector<double> w(nb, 0.0);
        double tot = 0.0;
        for (int r = 0; r < nb; ++r) {
            if (mulliken) {
                cd sv(0.0, 0.0);
                for (int c = 0; c < nb; ++c) sv += fb.S[r][c] * fb.evecs[c][eig_idx];
                w[r] = (std::conj(fb.evecs[r][eig_idx]) * sv).real();
            } else {
                w[r] = std::norm(fb.evecs[r][eig_idx]);
                tot += w[r];
            }
        }
        if (!mulliken && tot > 0.0)
            for (int r = 0; r < nb; ++r) w[r] /= tot;
        return w;
    };
    auto gs_m = state_weights(0, true);
    auto ex1_m = (nb >= 2) ? state_weights(1, true) : std::vector<double>{};
    auto gs_n = state_weights(0, false);

    js << indent << "{\"J\": " << J << ", \"P\": " << P << ", \"a\": " << fb.a << ", \"b\": " << fb.b
       << ", \"ns\": " << fb.shells.size() << ", \"shells\": [";
    for (size_t s = 0; s < fb.shells.size(); ++s)
        js << "[" << fb.shells[s].first << ", " << fb.shells[s].second << "]" << (s + 1 < fb.shells.size() ? ", " : "");
    js << "], \"basis\": [";
    for (size_t i = 0; i < fb.full_names.size(); ++i) js << "\"" << fb.full_names[i] << "\"" << (i + 1 < fb.full_names.size() ? ", " : "");
    js << "], \"max_imag_offdiag\": " << std::scientific << fb.max_imag_H_offdiag
       << ", \"max_imag_S_offdiag\": " << fb.max_imag_S_offdiag
       << ", \"max_herm_err\": " << fb.max_herm_err
       << ", \"max_S_herm_err\": " << fb.max_S_herm_err
       << ", \"max_eig_resid\": " << fb.max_eig_resid
       << ", \"max_S_orth_err\": " << fb.max_S_orth_err
       << ", \"min_eig_S\": " << fb.min_eig_S
       << ", \"cond_S\": " << fb.cond_S
       << ", \"max_T_basis_imag_H\": " << fb.max_T_basis_imag_H
       << ", \"max_T_basis_imag_S\": " << fb.max_T_basis_imag_S
       << std::fixed << std::setprecision(8);
    js << ", \"id_wick_ratios\": [";
    for (size_t i = 0; i < fb.id_wick_ratios.size(); ++i) js << fb.id_wick_ratios[i] << (i + 1 < fb.id_wick_ratios.size() ? ", " : "");
    js << "], \"evals\": [";
    for (size_t i = 0; i < fb.evals.size(); ++i) js << fb.evals[i] << (i + 1 < fb.evals.size() ? ", " : "");
    js << "], \"evals_real_only\": [";
    for (size_t i = 0; i < fb.evals_real_only.size(); ++i) {
        if (std::isfinite(fb.evals_real_only[i])) js << fb.evals_real_only[i];
        else js << "null";
        js << (i + 1 < fb.evals_real_only.size() ? ", " : "");
    }
    js << "], \"gs_weights\": [";
    for (int i = 0; i < nb; ++i) js << gs_m[i] << (i + 1 < nb ? ", " : "");
    js << "], \"gs_c2_norm\": [";
    for (int i = 0; i < nb; ++i) js << gs_n[i] << (i + 1 < nb ? ", " : "");
    js << "], \"ex1_weights\": [";
    for (size_t i = 0; i < ex1_m.size(); ++i) js << ex1_m[i] << (i + 1 < ex1_m.size() ? ", " : "");
    js << std::setprecision(12);
    js << "], \"S_re\": "; write_cd_matrix_json(js, fb.S, false);
    js << ", \"S_im\": "; write_cd_matrix_json(js, fb.S, true);
    js << ", \"H_re\": "; write_cd_matrix_json(js, fb.H, false);
    js << ", \"H_im\": "; write_cd_matrix_json(js, fb.H, true);
    js << std::setprecision(8) << "}";
}

struct FullMixConfig {
    Solver3gConfig c_fm, c12, c_rad;
    std::vector<std::tuple<int, int, double, double>> fm_specs;
    std::vector<std::tuple<int, double, double>> prog_specs;
    std::vector<int> fjs1, fjs23;
    std::vector<std::tuple<int, int, std::string, std::vector<std::pair<double, double>>>> rad_specs;
};

FullMixConfig make_fullmix_config() {
    FullMixConfig k;
    k.c_fm.jmax = 22; k.c_fm.Nu = 32; k.c_fm.Nv = 34; k.c_fm.Nvb = 80; k.c_fm.Nx = 28; k.c_fm.Np_spline = 120; k.c_fm.split_linear = true;
    k.c12 = k.c_fm; k.c12.jmax = 12;
    k.c_rad = k.c_fm; k.c_rad.jmax = 20; k.c_rad.Nu = 32; k.c_rad.Nv = 40; k.c_rad.Nvb = 90; k.c_rad.Nx = 30; k.c_rad.Np_spline = 130;
    // Optimal (a,b) minima from opt110 4x4 basin searches (1+-,1--,2+-,2--,3+- interior; 3-- flat valley 0.16..0.22, 1.25..1.55)
    k.fm_specs = {
        {1, +1, 0.22, 1.40},
        {1, -1, 0.20, 1.35},
        {2, +1, 0.22, 1.45},
        {2, -1, 0.22, 1.45},
        {3, +1, 0.22, 1.45},
        {3, -1, 0.16, 1.25},
    };
    k.prog_specs = {{+1, 0.30, 1.80}, {-1, 0.30, 1.75}};
    k.fjs1 = {12, 20, 26, 32};
    k.fjs23 = {12, 26};
    std::vector<std::pair<double, double>> sh2 = {{0.16, 1.25}, {0.38, 1.75}};
    std::vector<std::pair<double, double>> sh3 = {{0.13, 1.15}, {0.26, 1.48}, {0.50, 2.00}};
    k.rad_specs = {
        {1, +1, "1G", {{0.22, 1.40}}},
        {1, +1, "2G", sh2},
        {1, +1, "3G", sh3},
        {1, -1, "1G", {{0.20, 1.35}}},
        {1, -1, "2G", sh2},
        {1, -1, "3G", sh3},
        {2, +1, "1G", {{0.22, 1.45}}},
        {2, +1, "2G", {{0.16, 1.30}, {0.38, 1.80}}},
        {2, -1, "1G", {{0.22, 1.45}}},
        {2, -1, "2G", {{0.16, 1.30}, {0.38, 1.80}}},
    };
    return k;
}

void emit_fm_item(std::ostream& js, const FullMixConfig& k, size_t i) {
    auto [J, P, ba, bb] = k.fm_specs[i];
    auto names = complete_basis_names(J);
    auto fb = eval_full_basis_3g(names, J, P, ba, bb, k.c_fm, true, true);
    std::cerr << "[FULLMIX] J=" << J << " P=" << (P > 0 ? "+" : "-")
              << " opt=(" << ba << "," << bb << ") dim=" << names.size()
              << " condS=" << fb.cond_S << " hermH=" << fb.max_herm_err
              << " hermS=" << fb.max_S_herm_err << " T_imH=" << fb.max_T_basis_imag_H
              << " T_imS=" << fb.max_T_basis_imag_S << " eig_res=" << fb.max_eig_resid
              << " E0=" << fb.evals[0] << " E1=" << fb.evals[1] << " E2=" << fb.evals[2]
              << " (re_only E0=" << fb.evals_real_only[0] << ")\n";
    write_full_basis_json(js, fb, J, P);
}

void emit_prog_section(std::ostream& js, const FullMixConfig& k) {
    js << "  \"basis_progression_J1_jmax12\": [\n";
    for (size_t si = 0; si < k.prog_specs.size(); ++si) {
        auto [P, ba, bb] = k.prog_specs[si];
        auto f4 = eval_full_basis_3g(basis_4_names_J1(), 1, P, ba, bb, k.c12, false, false);
        auto f5 = eval_full_basis_3g(basis_5_names_J1(), 1, P, ba, bb, k.c12, false, false);
        auto f6 = eval_full_basis_3g(complete_basis_names(1), 1, P, ba, bb, k.c12, false, false);
        std::cerr << "[PROG J=1 P=" << (P > 0 ? "+" : "-") << " jmax=12 (" << ba << "," << bb << ")] 4x4=" << f4.evals[0]
                  << " -> 5x5=" << f5.evals[0] << " -> 6x6=" << f6.evals[0]
                  << " (E1: " << f4.evals[1] << " -> " << f5.evals[1] << " -> " << f6.evals[1] << ")\n";
        js << "    {\"J\": 1, \"P\": " << P << ", \"a\": " << ba << ", \"b\": " << bb << ", \"jmax\": 12"
           << ", \"E0_4x4\": " << f4.evals[0] << ", \"E1_4x4\": " << f4.evals[1]
           << ", \"E0_5x5\": " << f5.evals[0] << ", \"E1_5x5\": " << f5.evals[1]
           << ", \"E0_6x6\": " << f6.evals[0] << ", \"E1_6x6\": " << f6.evals[1]
           << ", \"condS_5x5\": " << f5.cond_S << ", \"condS_6x6\": " << f6.cond_S << "}"
           << (si == 0 ? ",\n" : "\n");
    }
    js << "  ]";
}

void emit_fj1_item(std::ostream& js, const FullMixConfig& k, size_t i) {
    Solver3gConfig cfj = k.c_fm;
    cfj.jmax = k.fjs1[i];
    auto f1p = eval_full_basis_3g(complete_basis_names(1), 1, +1, std::get<2>(k.fm_specs[0]), std::get<3>(k.fm_specs[0]), cfj, true, false);
    auto f1m = eval_full_basis_3g(complete_basis_names(1), 1, -1, std::get<2>(k.fm_specs[1]), std::get<3>(k.fm_specs[1]), cfj, true, false);
    std::cerr << "[FM1 jmax=" << k.fjs1[i] << "] 1+- E0=" << f1p.evals[0] << " E1=" << f1p.evals[1]
              << " | 1-- E0=" << f1m.evals[0] << " E1=" << f1m.evals[1] << "\n";
    js << "    {\"group\": \"J1\", \"jmax\": " << k.fjs1[i]
       << ", \"E0_1pm\": " << f1p.evals[0] << ", \"E1_1pm\": " << f1p.evals[1]
       << ", \"E0_1mm\": " << f1m.evals[0] << ", \"E1_1mm\": " << f1m.evals[1]
       << ", \"id_min_1pm\": " << *std::min_element(f1p.id_wick_ratios.begin(), f1p.id_wick_ratios.end())
       << ", \"id_min_1mm\": " << *std::min_element(f1m.id_wick_ratios.begin(), f1m.id_wick_ratios.end()) << "}";
}

std::pair<double, double> eval_fj23_one(const FullMixConfig& k, size_t ji, size_t si) {
    Solver3gConfig cfj = k.c_fm;
    cfj.jmax = k.fjs23[ji];
    auto [J, P, ba, bb] = k.fm_specs[si];
    auto fb = eval_full_basis_3g(complete_basis_names(J), J, P, ba, bb, cfj, true, false);
    double idmin = *std::min_element(fb.id_wick_ratios.begin(), fb.id_wick_ratios.end());
    std::cerr << "[FM23 jmax=" << k.fjs23[ji] << " J=" << J << " P=" << (P > 0 ? "+" : "-")
              << "] E0=" << fb.evals[0] << " id_min=" << idmin << "\n";
    return {fb.evals[0], idmin};
}

void emit_rad_item(std::ostream& js, const FullMixConfig& k, size_t i) {
    const auto& [J, P, label, sh] = k.rad_specs[i];
    auto fb = eval_full_basis_3g_mg(complete_basis_names(J), J, P, sh, k.c_rad, false, false);
    std::cerr << "[RAD " << label << " J=" << J << " P=" << (P > 0 ? "+" : "-")
              << " dim=" << fb.full_names.size() << " condS=" << fb.cond_S
              << " eig_res=" << fb.max_eig_resid << "] E0=" << fb.evals[0] << " E1=" << fb.evals[1] << "\n";
    js << "    {\"label\": \"" << label << "\", \"J\": " << J << ", \"P\": " << P
       << ", \"ns\": " << sh.size() << ", \"dim\": " << fb.full_names.size()
       << ", \"jmax\": " << k.c_rad.jmax << ", \"shells\": [";
    for (size_t s = 0; s < sh.size(); ++s)
        js << "[" << sh[s].first << ", " << sh[s].second << "]" << (s + 1 < sh.size() ? ", " : "");
    js << "], \"cond_S\": " << std::scientific << fb.cond_S
       << ", \"min_eig_S\": " << fb.min_eig_S
       << ", \"max_eig_resid\": " << fb.max_eig_resid
       << ", \"max_S_orth_err\": " << fb.max_S_orth_err
       << std::fixed << std::setprecision(8)
       << ", \"evals\": [";
    for (size_t j = 0; j < std::min<size_t>(4, fb.evals.size()); ++j)
        js << fb.evals[j] << (j + 1 < std::min<size_t>(4, fb.evals.size()) ? ", " : "");
    js << "]}";
}

void run_full_basis_section(std::ostream& js, bool trailing_comma) {
    FullMixConfig k = make_fullmix_config();
    js << "  \"full_basis_mixing\": [\n";
    for (size_t i = 0; i < k.fm_specs.size(); ++i) {
        emit_fm_item(js, k, i);
        js << (i + 1 < k.fm_specs.size() ? ",\n" : "\n");
    }
    js << "  ],\n";
    emit_prog_section(js, k);
    js << ",\n";
    js << "  \"fullmix_jmax_sweep\": [\n";
    for (size_t i = 0; i < k.fjs1.size(); ++i) {
        emit_fj1_item(js, k, i);
        js << ",\n";
    }
    for (size_t i = 0; i < k.fjs23.size(); ++i) {
        auto r2p = eval_fj23_one(k, i, 2);
        auto r2m = eval_fj23_one(k, i, 3);
        auto r3p = eval_fj23_one(k, i, 4);
        auto r3m = eval_fj23_one(k, i, 5);
        js << "    {\"group\": \"J23\", \"jmax\": " << k.fjs23[i]
           << ", \"E0_2pm\": " << r2p.first << ", \"E0_2mm\": " << r2m.first
           << ", \"E0_3pm\": " << r3p.first << ", \"E0_3mm\": " << r3m.first
           << ", \"id_min_2pm\": " << r2p.second << ", \"id_min_2mm\": " << r2m.second
           << ", \"id_min_3pm\": " << r3p.second << ", \"id_min_3mm\": " << r3m.second << "}"
           << (i + 1 < k.fjs23.size() ? ",\n" : "\n");
    }
    js << "  ],\n";
    js << "  \"radial_conv\": [\n";
    for (size_t i = 0; i < k.rad_specs.size(); ++i) {
        emit_rad_item(js, k, i);
        js << (i + 1 < k.rad_specs.size() ? ",\n" : "\n");
    }
    js << "  ]" << (trailing_comma ? ",\n" : "\n");
}

// ---------- Fast single-state 3g energy helper ----------
struct State3gEval {
    double norm_pmp;
    double kin;
    double pot;
    double energy;
    double id_wick_ratio; // <O=1>_Wick / norm_pmp (should -> 1 as jmax -> inf!)
};

State3gEval eval_3g_state(const std::string& kind, int J, int P, double a, double b,
                          const Solver3gConfig& cfg, bool check_id = false) {
    auto st = build_3g_state(kind, J, P);
    auto [ov, kin] = norm_and_kin_3g(st, a, b, st, a, b, 48);
    double pot = pot_or_id_3g(st, a, b, st, a, b, J, cfg, false);
    double idw = check_id ? pot_or_id_3g(st, a, b, st, a, b, J, cfg, true) : 0.0;
    return {ov, kin / ov, pot / ov, (kin + pot) / ov, check_id ? idw / ov : -1.0};
}

// Optimize (a, b) on a coarse grid + coordinate refinement for a single state
std::tuple<double, double, State3gEval> optimize_3g_state(
    const std::string& kind, int J, int P,
    double a0, double b0, const Solver3gConfig& cfg) {
    // Evaluate around (a0, b0) with fast grid then refine
    double bestE = 1e99, bestA = a0, bestB = b0;
    State3gEval bestR{};
    std::vector<double> b_grid = {b0 - 0.20, b0, b0 + 0.20};
    std::vector<double> a_grid = {std::max(0.15, a0 - 0.15), a0, a0 + 0.15};
    for (double b : b_grid) {
        if (b < 0.8) continue;
        for (double a : a_grid) {
            if (a < 0.12) continue;
            auto r = eval_3g_state(kind, J, P, a, b, cfg, false);
            if (r.energy < bestE) {
                bestE = r.energy;
                bestA = a;
                bestB = b;
                bestR = r;
            }
        }
    }
    // Single fine refinement step
    double db = 0.10, da = 0.075;
    {
        double cb = bestB, ca = bestA;
        for (int ib = -1; ib <= 1; ++ib) {
            for (int ia = -1; ia <= 1; ++ia) {
                if (ib == 0 && ia == 0) continue;
                double b = cb + ib * db;
                double a = ca + ia * da;
                if (b < 0.8 || a < 0.12) continue;
                auto r = eval_3g_state(kind, J, P, a, b, cfg, false);
                if (r.energy < bestE) {
                    bestE = r.energy;
                    bestA = a;
                    bestB = b;
                    bestR = r;
                }
            }
        }
    }
    return {bestA, bestB, bestR};
}

} // namespace

int main(int argc, char** argv) {
    std::string mode = (argc > 1) ? argv[1] : "full";
    init_lfact(250);
    std::cout << std::fixed << std::setprecision(8);

    // Quick unit tests: Wigner d orthogonality & Clebsch-Gordan & Q_l
    double max_wd_err = 0.0;
    for (int j = 0; j <= 20; ++j) {
        for (int mp : {-2, -1, 0, 1, 2}) {
            if (std::abs(mp) > j) continue;
            double s = 0.0;
            for (int m = -j; m <= j; ++m) {
                double d = wigner_d_single(j, mp, m, 0.73);
                s += d * d;
            }
            max_wd_err = std::max(max_wd_err, std::abs(s - 1.0));
        }
    }
    // Check Q_l recurrence residual for small and large z
    double max_q_err = 0.0;
    for (double sv : {1e-5, 0.01, 0.1, 0.3, 0.6, 0.9, 0.999}) {
        double z = (1.0 + sv * sv) / (1.0 - sv * sv);
        std::vector<double> Q, dQf;
        legendre_Q_and_dQfac(35, sv, Q, dQf);
        for (int l = 2; l <= 35; ++l) {
            double res = l * Q[l] - (2.0 * l - 1.0) * z * Q[l - 1] + (l - 1.0) * Q[l - 2];
            double scale = std::max(1.0, std::abs(Q[l - 2]));
            max_q_err = std::max(max_q_err, std::abs(res) / scale);
        }
    }
    // Quick unit test of complex Hermitian Jacobi eigensolver
    {
        std::vector<std::vector<cd>> Ht = {
            {cd(3.0, 0.0), cd(1.0, -2.0), cd(0.5, 0.7)},
            {cd(1.0, 2.0), cd(2.0, 0.0), cd(-0.4, 1.1)},
            {cd(0.5, -0.7), cd(-0.4, -1.1), cd(4.0, 0.0)},
        };
        auto ht = herm_eig_sorted(Ht);
        double tr = ht.evals[0] + ht.evals[1] + ht.evals[2];
        double frob = 0.0;
        for (int r = 0; r < 3; ++r) for (int c = 0; c < 3; ++c) frob += std::norm(Ht[r][c]);
        double efrob = ht.evals[0]*ht.evals[0] + ht.evals[1]*ht.evals[1] + ht.evals[2]*ht.evals[2];
        if (ht.max_resid > 1e-12 || std::abs(tr - 9.0) > 1e-12 || std::abs(efrob - frob) > 1e-12) {
            std::cerr << "FATAL: herm_eig_sorted check failed! resid=" << ht.max_resid << "\n";
            return 1;
        }
        // Unit test complex Hermitian Cholesky generalized eigensolver H v = E S v
        std::vector<std::vector<cd>> St = {
            {cd(2.0, 0.0), cd(0.4, -0.3), cd(-0.2, 0.5)},
            {cd(0.4, 0.3), cd(1.5, 0.0), cd(0.3, -0.2)},
            {cd(-0.2, -0.5), cd(0.3, 0.2), cd(1.8, 0.0)},
        };
        auto gt = gen_herm_eig_sorted(Ht, St);
        if (gt.max_eig_resid > 1e-12 || gt.max_S_orth_err > 1e-12 || gt.min_eig_S <= 0.0) {
            std::cerr << "FATAL: gen_herm_eig_sorted check failed! resid=" << gt.max_eig_resid
                      << " orth=" << gt.max_S_orth_err << "\n";
            return 1;
        }
        std::cerr << "[init] max_wigner_d_orth_err=" << max_wd_err << " max_Q_rec_err=" << max_q_err
                  << " herm_eig_resid=" << ht.max_resid << " gen_herm_resid=" << gt.max_eig_resid
                  << " gen_S_orth=" << gt.max_S_orth_err << "\n";
    }
    if (max_wd_err > 1e-12 || max_q_err > 1e-12) {
        std::cerr << "FATAL: special function check failed!\n";
        return 1;
    }

    // 0. Fast exact-byte-identical shard mode (runs one independent unit of "full" per core!)
    if (mode == "shard") {
        if (argc < 3) { std::cerr << "Usage: crosscheck shard <name>\n"; return 2; }
        std::string sh = argv[2];
        std::ostringstream out;
        out << std::fixed << std::setprecision(8);
        Solver3gConfig c_paper;
        c_paper.jmax = 20; c_paper.Nu = 30; c_paper.Nv = 30; c_paper.Nvb = 100; c_paper.Nx = 30; c_paper.Np_spline = 120; c_paper.split_linear = false;
        Solver3gConfig c_exact = c_paper; c_exact.Nvb = 80; c_exact.Nv = 36; c_exact.split_linear = true;
        Solver3gConfig c_hi = c_exact; c_hi.jmax = 22; c_hi.Nv = 36; c_hi.Nvb = 80; c_hi.Nu = 36; c_hi.Nx = 32; c_hi.Np_spline = 130; c_hi.split_linear = true;
        Solver3gConfig c_om_search; c_om_search.jmax = 10; c_om_search.Nu = 18; c_om_search.Nv = 18; c_om_search.Nvb = 50; c_om_search.Nx = 16; c_om_search.Np_spline = 60; c_om_search.split_linear = true;
        Solver3gConfig c_om; c_om.jmax = 20; c_om.Nu = 28; c_om.Nv = 30; c_om.Nvb = 72; c_om.Nx = 24; c_om.Np_spline = 100; c_om.split_linear = true;
        FullMixConfig k = make_fullmix_config();
        if (sh.rfind("fm_", 0) == 0) {
            emit_fm_item(out, k, std::stoul(sh.substr(3)));
        } else if (sh == "prog") {
            emit_prog_section(out, k);
        } else if (sh.rfind("fj1_", 0) == 0) {
            emit_fj1_item(out, k, std::stoul(sh.substr(4)));
        } else if (sh.rfind("fj23_", 0) == 0) {
            // fj23_<ji>_<si> where ji in {0,1} and si in {2,3,4,5}
            size_t ji = std::stoul(sh.substr(5, 1));
            size_t si = std::stoul(sh.substr(7, 1));
            auto pr = eval_fj23_one(k, ji, si);
            out << pr.first << " " << pr.second;
        } else if (sh.rfind("rad_", 0) == 0) {
            emit_rad_item(out, k, std::stoul(sh.substr(4)));
        } else if (sh == "tab8") {
            struct State3gSpec { std::string name; std::string kind; int J; int P; double b; double a; double paper_E; };
            std::vector<State3gSpec> tab8 = {
                {"A2p_0_1pm",  "A2p_0",  1, +1, 1.80, 0.35, 10.020},
                {"A2p_0_1mm",  "A2p_0",  1, -1, 1.80, 0.35, 10.020},
                {"A2pp_0_1pm", "A2pp_0", 1, +1, 1.95, 0.45, 10.269},
                {"A2pp_0_1mm", "A2pp_0", 1, -1, 1.90, 0.35, 10.151},
                {"A2p_0_3pm",  "A2p_0",  3, +1, 2.25, 0.55, 11.990},
                {"A2p_0_3mm",  "A2p_0",  3, -1, 2.25, 0.55, 11.990},
                {"A2pp_0_3pm", "A2pp_0", 3, +1, 2.30, 0.55, 12.090},
                {"A2pp_0_3mm", "A2pp_0", 3, -1, 2.25, 0.50, 11.881},
                {"A2p_1_1mm",  "A2p_1",  1, -1, 2.40, 0.60, 12.305},
                {"A2p_1_1pm",  "A2p_1",  1, +1, 2.40, 0.60, 12.305},
                {"A2p_1_2pm",  "A2p_1",  2, +1, 2.40, 0.60, 12.742},
                {"A2p_1_2mm",  "A2p_1",  2, -1, 2.40, 0.60, 12.742},
                {"A2p_1_3mm",  "A2p_1",  3, -1, 2.65, 0.95, 14.113},
                {"A2p_1_3pm",  "A2p_1",  3, +1, 2.65, 0.95, 14.113},
            };
            out << "  \"table_viii_repro\": [\n";
            for (size_t i = 0; i < tab8.size(); ++i) {
                const auto& s = tab8[i];
                auto r = eval_3g_state(s.kind, s.J, s.P, s.a, s.b, c_paper, true);
                auto rx = eval_3g_state(s.kind, s.J, s.P, s.a, s.b, c_exact, false);
                out << "    {\"name\": \"" << s.name << "\", \"a\": " << s.a << ", \"b\": " << s.b
                    << ", \"paper_E\": " << s.paper_E << ", \"E\": " << r.energy << ", \"E_exactQ\": " << rx.energy
                    << ", \"T\": " << r.kin << ", \"V\": " << r.pot << ", \"V_exactQ\": " << rx.pot
                    << ", \"id_wick_ratio\": " << r.id_wick_ratio
                    << ", \"norm_pmp\": " << r.norm_pmp << "}" << (i + 1 < tab8.size() ? "," : "") << "\n";
            }
            out << "  ]";
        } else if (sh == "nvb") {
            out << "  \"nvb_sweep\": [\n";
            std::vector<int> nvbs = {30, 50, 100, 200, 320};
            for (size_t i = 0; i < nvbs.size(); ++i) {
                Solver3gConfig cv = c_paper; cv.Nvb = nvbs[i]; cv.Nv = (nvbs[i] >= 200) ? 40 : 30; cv.split_linear = false;
                auto r1 = eval_3g_state("A2p_0", 1, +1, 0.35, 1.80, cv, false);
                auto r2 = eval_3g_state("A2pp_0", 1, +1, 0.45, 1.95, cv, false);
                auto r3 = eval_3g_state("A2pp_0", 1, -1, 0.35, 1.90, cv, false);
                out << "    {\"Nvb\": " << nvbs[i] << ", \"Nv\": " << cv.Nv << ", \"split_linear\": false"
                    << ", \"A2p_1pm\": " << r1.energy << ", \"A2pp_1pm\": " << r2.energy << ", \"A2pp_1mm\": " << r3.energy << "},\n";
            }
            auto r1 = eval_3g_state("A2p_0", 1, +1, 0.35, 1.80, c_exact, false);
            auto r2 = eval_3g_state("A2pp_0", 1, +1, 0.45, 1.95, c_exact, false);
            auto r3 = eval_3g_state("A2pp_0", 1, -1, 0.35, 1.90, c_exact, false);
            out << "    {\"Nvb\": " << c_exact.Nvb << ", \"Nv\": " << c_exact.Nv << ", \"split_linear\": true"
                << ", \"A2p_1pm\": " << r1.energy << ", \"A2pp_1pm\": " << r2.energy << ", \"A2pp_1mm\": " << r3.energy << "}\n  ]";
        } else if (sh == "jsw") {
            out << "  \"jmax_sweep\": [\n";
            std::vector<int> jmaxs = {4, 6, 8, 10, 12, 16, 20, 26, 32};
            for (size_t i = 0; i < jmaxs.size(); ++i) {
                Solver3gConfig cj = c_exact; cj.jmax = jmaxs[i]; cj.Nv = 36; cj.Nvb = 80; cj.Nu = 36; cj.Nx = 32; cj.Np_spline = 130; cj.split_linear = true;
                auto r1 = eval_3g_state("A2p_0", 1, +1, 0.35, 1.80, cj, true);
                auto r2 = eval_3g_state("A2pp_0", 1, +1, 0.45, 1.95, cj, true);
                auto r3 = eval_3g_state("A2pp_0", 1, -1, 0.35, 1.90, cj, true);
                out << "    {\"jmax\": " << jmaxs[i]
                    << ", \"A2p_1pm\": " << r1.energy << ", \"A2p_id\": " << r1.id_wick_ratio
                    << ", \"A2pp_1pm\": " << r2.energy << ", \"A2pp_1pm_id\": " << r2.id_wick_ratio
                    << ", \"A2pp_1mm\": " << r3.energy << ", \"A2pp_1mm_id\": " << r3.id_wick_ratio << "}"
                    << (i + 1 < jmaxs.size() ? "," : "") << "\n";
            }
            out << "  ]";
        } else if (sh == "mix_mu0") {
            out << "  \"mixing_mu0\": [\n";
            std::vector<std::tuple<int, int, double, double>> mix_specs = {{1, +1, 0.40, 1.85}, {1, -1, 0.35, 1.85}, {3, +1, 0.55, 2.25}, {3, -1, 0.50, 2.25}};
            for (size_t i = 0; i < mix_specs.size(); ++i) {
                auto [J, P, a, b] = mix_specs[i];
                auto s1 = build_3g_state("A2p_0", J, P);
                auto s2 = build_3g_state("A2pp_0", J, P);
                auto [ov1, k1] = norm_and_kin_3g(s1, a, b, s1, a, b, 48);
                auto [ov2, k2] = norm_and_kin_3g(s2, a, b, s2, a, b, 48);
                double v11 = pot_or_id_3g(s1, a, b, s1, a, b, J, c_hi, false) / ov1;
                double v22 = pot_or_id_3g(s2, a, b, s2, a, b, J, c_hi, false) / ov2;
                double v12 = pot_or_id_3g(s1, a, b, s2, a, b, J, c_hi, false) / std::sqrt(ov1 * ov2);
                double h11 = k1 / ov1 + v11, h22 = k2 / ov2 + v22, h12 = v12;
                auto ev = gen_sym_eigvals({{h11, h12}, {h12, h22}}, {{1.0, 0.0}, {0.0, 1.0}});
                out << "    {\"J\": " << J << ", \"P\": " << P << ", \"a\": " << a << ", \"b\": " << b
                    << ", \"H11\": " << h11 << ", \"H22\": " << h22 << ", \"H12\": " << h12
                    << ", \"E1\": " << ev[0] << ", \"E2\": " << ev[1] << "}"
                    << (i + 1 < mix_specs.size() ? "," : "") << "\n";
            }
            out << "  ]";
        } else if (sh.rfind("om_", 0) == 0) {
            std::vector<std::tuple<int, int, double, double>> om_specs = {
                {1, -1, 0.45, 2.00}, {1, +1, 0.45, 2.00}, {2, +1, 0.50, 2.15},
                {2, -1, 0.50, 2.15}, {3, -1, 0.60, 2.40}, {3, +1, 0.60, 2.40},
            };
            auto [J, P, a0, b0] = om_specs[std::stoul(sh.substr(3))];
            auto [aopt, bopt, ropt_s] = optimize_3g_state("A2pp_1", J, P, a0, b0, c_om_search);
            (void)ropt_s;
            auto ropt = eval_3g_state("A2pp_1", J, P, aopt, bopt, c_om, false);
            auto s1 = build_3g_state("A2p_1", J, P);
            auto s2 = build_3g_state("A2pp_1", J, P);
            auto [ov1, k1] = norm_and_kin_3g(s1, aopt, bopt, s1, aopt, bopt, 48);
            auto [ov2, k2] = norm_and_kin_3g(s2, aopt, bopt, s2, aopt, bopt, 48);
            double v11 = pot_or_id_3g(s1, aopt, bopt, s1, aopt, bopt, J, c_om, false) / ov1;
            double id2 = pot_or_id_3g(s2, aopt, bopt, s2, aopt, bopt, J, c_om, true) / ov2;
            cd v12 = pot_or_id_3g_c(s1, aopt, bopt, s2, aopt, bopt, J, c_om, false) / std::sqrt(ov1 * ov2);
            double h11 = k1 / ov1 + v11, h22 = ropt.energy;
            auto hev = herm_eig_sorted({{cd(h11, 0.0), v12}, {std::conj(v12), cd(h22, 0.0)}});
            out << "    {\"J\": " << J << ", \"P\": " << P << ", \"a_opt\": " << aopt << ", \"b_opt\": " << bopt
                << ", \"T\": " << ropt.kin << ", \"V\": " << ropt.pot << ", \"E_A2pp\": " << ropt.energy
                << ", \"id_wick_ratio\": " << id2 << ", \"E_A2p_at_same\": " << h11
                << ", \"H12\": " << v12.real() << ", \"H12_im\": " << v12.imag() << ", \"H12_abs\": " << std::abs(v12)
                << ", \"E_coupled_1\": " << hev.evals[0] << ", \"E_coupled_2\": " << hev.evals[1] << "}";
        } else if (sh == "dga") {
            auto s1 = build_3g_state("A2p_0", 1, +1);
            std::vector<std::pair<double, double>> bases = {{0.22, 1.55}, {0.55, 2.05}};
            std::vector<std::vector<double>> H(2, std::vector<double>(2, 0.0)), S(2, std::vector<double>(2, 0.0));
            for (int i = 0; i < 2; ++i)
                for (int j = i; j < 2; ++j) {
                    auto [ov, kin] = norm_and_kin_3g(s1, bases[i].first, bases[i].second, s1, bases[j].first, bases[j].second, 48);
                    double pot = pot_or_id_3g(s1, bases[i].first, bases[i].second, s1, bases[j].first, bases[j].second, 1, c_hi, false);
                    S[i][j] = S[j][i] = ov;
                    H[i][j] = H[j][i] = kin + pot;
                }
            auto ev = gen_sym_eigvals(H, S);
            out << "  \"dga_A2p_0_1pm\": {\"E1\": " << ev[0] << ", \"E2\": " << ev[1] << ", \"bases\": [[0.22, 1.55], [0.55, 2.05]]}";
        } else if (sh == "base_head") {
            // Fall through below to compute special_checks + two_gluon + stability_and_hall_post + spline_check!
            goto run_base_head;
        } else {
            std::cerr << "Unknown shard: " << sh << "\n";
            return 2;
        }
        std::cout << out.str();
        return 0;
    }
run_base_head:

    // 1. Two-gluon reproduction (Table II & III of arXiv:2503.15146v1)
    double sqrt_sigma = std::sqrt(0.185);
    PairGrid pg2(100, 160, 8, 2.5, true);
    struct State2g { std::string name; int J; int sym; double a_opt; };
    std::vector<State2g> st2 = {
        {"S+ 0++", 0, 0, 0.8},
        {"S- 0-+", 0, 1, 0.8},
        {"D+ 2++", 2, 2, 0.6},
        {"S+ 2++", 2, 0, 0.5},
        {"S- 2-+", 2, 1, 0.5},
        {"D- 3++", 3, 3, 0.45},
        {"D+ 4++", 4, 2, 0.35},
    };
    std::ostringstream js;
    js << std::fixed << std::setprecision(10);
    js << "{\n";
    js << "  \"special_checks\": {\"max_wigner_d_orth_err\": " << std::scientific << max_wd_err
       << ", \"max_Q_rec_err\": " << max_q_err << "},\n" << std::fixed << std::setprecision(8);

    js << "  \"two_gluon\": [\n";
    for (size_t i = 0; i < st2.size(); ++i) {
        // Golden search a in [0.1, 2.5] (dimensionless: H = 2p + 2.25r - 1.35/r)
        double lo = 0.08, hi = 2.0;
        double g = 0.6180339887498949;
        double x1 = hi - g * (hi - lo), x2 = lo + g * (hi - lo);
        double f1 = two_gluon_E_single(pg2, st2[i].J, st2[i].sym, x1, 2.25, 1.35);
        double f2 = two_gluon_E_single(pg2, st2[i].J, st2[i].sym, x2, 2.25, 1.35);
        for (int it = 0; it < 35; ++it) {
            if (f1 < f2) { hi = x2; x2 = x1; f2 = f1; x1 = hi - g * (hi - lo); f1 = two_gluon_E_single(pg2, st2[i].J, st2[i].sym, x1, 2.25, 1.35); }
            else { lo = x1; x1 = x2; f1 = f2; x2 = lo + g * (hi - lo); f2 = two_gluon_E_single(pg2, st2[i].J, st2[i].sym, x2, 2.25, 1.35); }
        }
        double a_opt = 0.5 * (lo + hi);
        double e_sga_dim = two_gluon_E_single(pg2, st2[i].J, st2[i].sym, a_opt, 2.25, 1.35);
        // 8-Gaussian converged eigenvalue!
        std::vector<double> as8 = {0.06, 0.12, 0.24, 0.45, 0.85, 1.6, 3.0, 5.5};
        double e_exc = 0.0;
        double e_conv_dim = two_gluon_E_multi(pg2, st2[i].J, st2[i].sym, as8, 2.25, 1.35, &e_exc);
        // Also 2-Gaussian DGA
        std::vector<double> as2 = {0.35 * a_opt, 1.5 * a_opt};
        double e_dga_exc = 0.0;
        double e_dga_dim = two_gluon_E_multi(pg2, st2[i].J, st2[i].sym, as2, 2.25, 1.35, &e_dga_exc);
        js << "    {\"state\": \"" << st2[i].name << "\", \"a_opt_dimless\": " << a_opt
           << ", \"e_sga_dimless\": " << e_sga_dim << ", \"e_sga_gev\": " << e_sga_dim * sqrt_sigma
           << ", \"e_dga_dimless\": " << e_dga_dim << ", \"e_dga_gev\": " << e_dga_dim * sqrt_sigma
           << ", \"e_conv8_dimless\": " << e_conv_dim << ", \"e_conv8_gev\": " << e_conv_dim * sqrt_sigma
           << ", \"e_exc8_dimless\": " << e_exc << ", \"e_exc8_gev\": " << e_exc * sqrt_sigma << "}"
           << (i + 1 < st2.size() ? "," : "") << "\n";
        std::cerr << "[2g] " << st2[i].name << " SGA=" << e_sga_dim * sqrt_sigma
                  << " GeV (" << e_sga_dim << ") conv8=" << e_conv_dim * sqrt_sigma << " GeV (" << e_conv_dim << ")\n";
    }
    js << "  ],\n";

    // Also exact 2g S+(0++) UV stability check (increasing a_max -> 250)
    // vs spinless l=0 collapse, and pure l=0 Hall-Post bounds (alpha_s=0 and kappa=2/pi)!
    std::vector<double> as_splus = {0.06, 0.15, 0.4, 1.0, 2.5, 6.0, 15.0, 40.0, 100.0, 250.0};
    double e_splus_uv = two_gluon_E_multi(pg2, 0, 0, as_splus, 2.25, 1.35, nullptr);
    double e_splus_uv_lo = two_gluon_E_multi(pg2, 0, 0, {0.06, 0.15, 0.4, 1.0, 2.5, 6.0}, 2.25, 1.35, nullptr);
    double e_hp_0 = 0.0, e_hp_crit = 0.0;
    {
        std::vector<double> as_hp = {0.03, 0.07, 0.15, 0.32, 0.65, 1.3, 2.6, 5.2, 10.0};
        int nb = static_cast<int>(as_hp.size());
        int nc = static_cast<int>(pg2.sc_nodes.size());
        std::vector<double> norms(nb);
        std::vector<std::vector<double>> fp(nb, std::vector<double>(pg2.nv * pg2.nvb)), fm(nb, std::vector<double>(pg2.nv * pg2.nvb));
        std::vector<std::vector<double>> fpc(nb, std::vector<double>(pg2.nv * nc)), fmc(nb, std::vector<double>(pg2.nv * nc));
        for (int k = 0; k < nb; ++k) {
            double a = as_hp[k];
            norms[k] = std::sqrt(4.0 * std::pow(2.0 * a, 1.5) / std::sqrt(PI));
            for (size_t i = 0; i < fp[k].size(); ++i) {
                fp[k][i] = norms[k] * pg2.Pp[i] * std::exp(-a * pg2.Pp[i] * pg2.Pp[i]);
                fm[k][i] = norms[k] * pg2.Pm[i] * std::exp(-a * pg2.Pm[i] * pg2.Pm[i]);
            }
            for (size_t i = 0; i < fpc[k].size(); ++i) {
                fpc[k][i] = norms[k] * pg2.Ppc[i] * std::exp(-a * pg2.Ppc[i] * pg2.Ppc[i]);
                fmc[k][i] = norms[k] * pg2.Pmc[i] * std::exp(-a * pg2.Pmc[i] * pg2.Pmc[i]);
            }
        }
        std::vector<std::vector<double>> H0(nb, std::vector<double>(nb, 0.0)), Hc(nb, std::vector<double>(nb, 0.0)), S(nb, std::vector<double>(nb, 0.0));
        for (int i = 0; i < nb; ++i)
            for (int j = i; j < nb; ++j) {
                double asum = as_hp[i] + as_hp[j];
                S[i][j] = S[j][i] = norms[i] * norms[j] * std::sqrt(PI) / (4.0 * std::pow(asum, 1.5));
                double T = 1.0 * norms[i] * norms[j] / (2.0 * asum * asum);
                H0[i][j] = H0[j][i] = T + pg2.eval_l_real(0, 1.0, 0.0, fp[i], fp[j], fm[j], fpc[i], fmc[j]);
                Hc[i][j] = Hc[j][i] = T + pg2.eval_l_real(0, 1.0, 2.0 / PI, fp[i], fp[j], fm[j], fpc[i], fmc[j]);
            }
        e_hp_0 = gen_sym_eigvals(H0, S)[0];
        e_hp_crit = gen_sym_eigvals(Hc, S)[0];
    }
    js << "  \"stability_and_hall_post\": {\n"
       << "    \"splus_uv_6g\": " << e_splus_uv_lo << ", \"splus_uv_10g\": " << e_splus_uv
       << ", \"three_e_hp_pure_linear\": " << 3.0 * e_hp_0
       << ", \"three_e_hp_herbst_crit\": " << 3.0 * e_hp_crit << "\n  },\n";

    if (mode == "opt110") {
        // Fast interior-(a,b) basin finder + U_T check + MG XCHK + timing profile
        Solver3gConfig cp;
        cp.jmax = 12; cp.Nu = 30; cp.Nv = 30; cp.Nvb = 72; cp.Nx = 24; cp.Np_spline = 100; cp.split_linear = true;
        // 1. Verify U_T (with i^m phase) gives T_imH ~ 1e-15 on 6x6 J=1, 8x8 J=2, 14x14 J=3!
        for (auto [J, P, a, b] : std::vector<std::tuple<int, int, double, double>>{
                {1, +1, 0.25, 1.55}, {2, +1, 0.25, 1.65}, {3, -1, 0.22, 1.55}}) {
            auto fb = eval_full_basis_3g(complete_basis_names(J), J, P, a, b, cp, false, true);
            std::cerr << "[UT J=" << J << " P=" << (P > 0 ? "+" : "-") << " dim=" << fb.full_names.size()
                      << "] E0=" << fb.evals[0] << " T_imH=" << fb.max_T_basis_imag_H << " T_imS=" << fb.max_T_basis_imag_S
                      << " hermH=" << fb.max_herm_err << " hermS=" << fb.max_S_herm_err << " condS=" << fb.cond_S << "\n";
        }
        // 2. Interior (a,b) grids for ALL 6 sectors (compact region suggested by probe110)
        Solver3gConfig cs;
        cs.jmax = 8; cs.Nu = 16; cs.Nv = 16; cs.Nvb = 44; cs.Nx = 14; cs.Np_spline = 52; cs.split_linear = true;
        struct OptSpec { int J, P; std::vector<double> as, bs; };
        std::vector<OptSpec> specs = {
            {1, +1, {0.16, 0.22, 0.28, 0.34}, {1.25, 1.40, 1.55, 1.70}},
            {1, -1, {0.14, 0.20, 0.26, 0.32}, {1.20, 1.35, 1.50, 1.65}},
            {2, +1, {0.16, 0.22, 0.28, 0.34}, {1.30, 1.45, 1.60, 1.75}},
            {2, -1, {0.16, 0.22, 0.28, 0.34}, {1.30, 1.45, 1.60, 1.75}},
            {3, +1, {0.16, 0.22, 0.28, 0.34}, {1.30, 1.45, 1.60, 1.75}},
            {3, -1, {0.16, 0.22, 0.28, 0.34}, {1.25, 1.40, 1.55, 1.70}},
        };
        for (const auto& sp : specs) {
            auto names = complete_basis_names(sp.J);
            double bestE = 1e99, ba = 0.0, bb = 0.0;
            for (double a : sp.as) {
                for (double b : sp.bs) {
                    auto r = eval_full_basis_3g(names, sp.J, sp.P, a, b, cs, false, false);
                    std::cerr << "  [OPT J=" << sp.J << " P=" << (sp.P > 0 ? "+" : "-") << " (" << a << "," << b << ")] E0=" << r.evals[0] << " condS=" << r.cond_S << "\n";
                    if (r.evals[0] < bestE) { bestE = r.evals[0]; ba = a; bb = b; }
                }
            }
            std::cerr << "[OPT_BEST J=" << sp.J << " P=" << (sp.P > 0 ? "+" : "-") << "] opt=(" << ba << "," << bb << ") E0=" << bestE << "\n";
        }
        // 3. Multi-Gaussian check + XCHK (verifies shared v_scale/p3_max/p12_max exactness)
        auto r1g = eval_full_basis_3g_mg(complete_basis_names(1), 1, +1, {{0.25, 1.55}}, cp, false, false);
        auto r2g = eval_full_basis_3g_mg(complete_basis_names(1), 1, +1, {{0.18, 1.35}, {0.42, 1.90}}, cp, false, false);
        auto r3g = eval_full_basis_3g_mg(complete_basis_names(1), 1, +1, {{0.14, 1.25}, {0.26, 1.55}, {0.50, 2.05}}, cp, false, false);
        std::cerr << "[MG 1+- jmax=12] 1G=" << r1g.evals[0] << " (E1=" << r1g.evals[1] << ") 2G=" << r2g.evals[0] << " (cond=" << r2g.cond_S << ") 3G=" << r3g.evals[0] << " (E1=" << r3g.evals[1] << ", cond=" << r3g.cond_S << ")\n";
        auto stA = build_3g_state("A2ppA_1", 1, +1);
        auto stB = build_3g_state("A2ppB_1", 1, +1);
        auto [ovAA, kAA] = norm_and_kin_3g_c(stA, 0.18, 1.35, stA, 0.18, 1.35, 48);
        auto [ovBB, kBB] = norm_and_kin_3g_c(stB, 0.42, 1.90, stB, 0.42, 1.90, 48);
        auto [ovAB, kAB] = norm_and_kin_3g_c(stA, 0.18, 1.35, stB, 0.42, 1.90, 48);
        cd vAB = pot_or_id_3g_c(stA, 0.18, 1.35, stB, 0.42, 1.90, 1, cp, false);
        double sc = 1.0 / std::sqrt(ovAA.real() * ovBB.real());
        std::cerr << "[MG XCHK (3,10)] |H_mg - H_ref|=" << std::abs(r2g.H[3][10] - (kAB + vAB) * sc)
                  << " |S_mg - S_ref|=" << std::abs(r2g.S[3][10] - ovAB * sc) << "\n";
        (void)kAA; (void)kBB;
        return 0;
    }

    if (mode == "probe110") {
        Solver3gConfig cp;
        cp.jmax = 12; cp.Nu = 32; cp.Nv = 34; cp.Nvb = 80; cp.Nx = 28; cp.Np_spline = 120; cp.split_linear = true;
        // 1. Reproduce Schuture's exact 4x4 -> 5x5 drop at jmax=12 and (0.30, 1.80) / (0.30, 1.75), plus 6x6!
        for (auto [P, a, b] : std::vector<std::tuple<int, double, double>>{{+1, 0.30, 1.80}, {-1, 0.30, 1.75}}) {
            auto f4 = eval_full_basis_3g(basis_4_names_J1(), 1, P, a, b, cp, false, true);
            auto f5 = eval_full_basis_3g(basis_5_names_J1(), 1, P, a, b, cp, false, true);
            auto f6 = eval_full_basis_3g(complete_basis_names(1), 1, P, a, b, cp, false, true);
            std::cerr << "[PROBE J=1 P=" << (P > 0 ? "+" : "-") << " jmax=12 (" << a << "," << b << ")]\n"
                      << "  4x4: E0=" << f4.evals[0] << " E1=" << f4.evals[1] << " condS=" << f4.cond_S << " T_imH=" << f4.max_T_basis_imag_H << "\n"
                      << "  5x5: E0=" << f5.evals[0] << " E1=" << f5.evals[1] << " condS=" << f5.cond_S << " hermH=" << f5.max_herm_err << " hermS=" << f5.max_S_herm_err << " T_imH=" << f5.max_T_basis_imag_H << " T_imS=" << f5.max_T_basis_imag_S << "\n"
                      << "  6x6: E0=" << f6.evals[0] << " E1=" << f6.evals[1] << " E2=" << f6.evals[2] << " condS=" << f6.cond_S << " hermH=" << f6.max_herm_err << " hermS=" << f6.max_S_herm_err << " T_imH=" << f6.max_T_basis_imag_H << " T_imS=" << f6.max_T_basis_imag_S << " res=" << f6.max_eig_resid << " S_orth=" << f6.max_S_orth_err << "\n";
        }
        // 2. Quick (a,b) basin check at jmax=10 for complete 6x6 (J=1), 8x8 (J=2), 14x14 (J=3)
        Solver3gConfig cs;
        cs.jmax = 10; cs.Nu = 20; cs.Nv = 20; cs.Nvb = 52; cs.Nx = 18; cs.Np_spline = 64; cs.split_linear = true;
        for (auto [J, P, a0, b0] : std::vector<std::tuple<int, int, double, double>>{
                {1, +1, 0.30, 1.80}, {1, -1, 0.30, 1.75},
                {2, +1, 0.45, 2.05}, {2, -1, 0.45, 2.05},
                {3, +1, 0.35, 1.90}, {3, -1, 0.35, 1.90}}) {
            auto names = complete_basis_names(J);
            double bestE = 1e99, ba = a0, bb = b0;
            for (double da : {-0.08, 0.0, 0.08}) {
                for (double db : {-0.15, 0.0, 0.15}) {
                    double a = a0 + da, b = b0 + db;
                    auto r = eval_full_basis_3g(names, J, P, a, b, cs, false, false);
                    std::cerr << "  [GRID J=" << J << " P=" << (P > 0 ? "+" : "-") << " (" << a << "," << b << ")] E0=" << r.evals[0] << " condS=" << r.cond_S << "\n";
                    if (r.evals[0] < bestE) { bestE = r.evals[0]; ba = a; bb = b; }
                }
            }
            std::cerr << "[BEST J=" << J << " P=" << (P > 0 ? "+" : "-") << "] opt=(" << ba << "," << bb << ") E0=" << bestE << "\n";
        }
        // 3. Multi-Gaussian check on J=1 (1G -> 2G -> 3G) at jmax=12
        auto r1g = eval_full_basis_3g_mg(complete_basis_names(1), 1, +1, {{0.30, 1.80}}, cp, false, false);
        auto r2g = eval_full_basis_3g_mg(complete_basis_names(1), 1, +1, {{0.22, 1.55}, {0.48, 2.05}}, cp, false, false);
        auto r3g = eval_full_basis_3g_mg(complete_basis_names(1), 1, +1, {{0.18, 1.45}, {0.32, 1.80}, {0.58, 2.25}}, cp, false, false);
        std::cerr << "[MG 1+- jmax=12] 1G=" << r1g.evals[0] << " (cond=" << r1g.cond_S << ") 2G=" << r2g.evals[0] << " (cond=" << r2g.cond_S << ") 3G=" << r3g.evals[0] << " (cond=" << r3g.cond_S << ")\n";
        auto m1g = eval_full_basis_3g_mg(complete_basis_names(1), 1, -1, {{0.30, 1.75}}, cp, false, false);
        auto m2g = eval_full_basis_3g_mg(complete_basis_names(1), 1, -1, {{0.22, 1.55}, {0.48, 2.05}}, cp, false, false);
        auto m3g = eval_full_basis_3g_mg(complete_basis_names(1), 1, -1, {{0.18, 1.45}, {0.32, 1.80}, {0.58, 2.25}}, cp, false, false);
        std::cerr << "[MG 1-- jmax=12] 1G=" << m1g.evals[0] << " (cond=" << m1g.cond_S << ") 2G=" << m2g.evals[0] << " (cond=" << m2g.cond_S << ") 3G=" << m3g.evals[0] << " (cond=" << m3g.cond_S << ")\n";
        // Cross-check multi-Gaussian off-diagonal H[3][10] (A2ppA_1@g0 vs A2ppB_1@g1) against standalone pot_or_id_3g_c!
        {
            auto stA = build_3g_state("A2ppA_1", 1, +1);
            auto stB = build_3g_state("A2ppB_1", 1, +1);
            auto [ovAA, kAA] = norm_and_kin_3g_c(stA, 0.22, 1.55, stA, 0.22, 1.55, 48);
            auto [ovBB, kBB] = norm_and_kin_3g_c(stB, 0.48, 2.05, stB, 0.48, 2.05, 48);
            auto [ovAB, kAB] = norm_and_kin_3g_c(stA, 0.22, 1.55, stB, 0.48, 2.05, 48);
            cd vAB = pot_or_id_3g_c(stA, 0.22, 1.55, stB, 0.48, 2.05, 1, cp, false);
            double sc = 1.0 / std::sqrt(ovAA.real() * ovBB.real());
            cd href = (kAB + vAB) * sc;
            cd sref = ovAB * sc;
            std::cerr << "[MG XCHK (3,10)] |H_mg - H_ref|=" << std::abs(r2g.H[3][10] - href)
                      << " |S_mg - S_ref|=" << std::abs(r2g.S[3][10] - sref)
                      << " H_mg=" << r2g.H[3][10] << " S_mg=" << r2g.S[3][10] << "\n";
            // Also check diagonal (0, 6) A2p_0@g0 vs A2p_0@g1
            auto st0 = build_3g_state("A2p_0", 1, +1);
            auto [ov00, k00] = norm_and_kin_3g_c(st0, 0.22, 1.55, st0, 0.22, 1.55, 48);
            auto [ov11, k11] = norm_and_kin_3g_c(st0, 0.48, 2.05, st0, 0.48, 2.05, 48);
            auto [ov01, k01] = norm_and_kin_3g_c(st0, 0.22, 1.55, st0, 0.48, 2.05, 48);
            cd v01 = pot_or_id_3g_c(st0, 0.22, 1.55, st0, 0.48, 2.05, 1, cp, false);
            double sc0 = 1.0 / std::sqrt(ov00.real() * ov11.real());
            std::cerr << "[MG XCHK (0,6)]  |H_mg - H_ref|=" << std::abs(r2g.H[0][6] - (k01 + v01) * sc0)
                      << " |S_mg - S_ref|=" << std::abs(r2g.S[0][6] - ov01 * sc0) << "\n";
            (void)kAA; (void)kBB; (void)k00; (void)k11;
        }
        return 0;
    }

    if (mode == "opt3") {
        Solver3gConfig cs;
        cs.jmax = 8; cs.Nu = 16; cs.Nv = 16; cs.Nvb = 40; cs.Nx = 14; cs.Np_spline = 50; cs.split_linear = true;
        auto names3 = complete_basis_names(3);
        for (int P : {+1, -1}) {
            double bestE = 1e99, ba = 0.0, bb = 0.0;
            for (double b : {1.75, 1.90, 2.05}) {
                for (double a : {0.20, 0.275, 0.35}) {
                    auto r = eval_full_basis_3g(names3, 3, P, a, b, cs, false, false);
                    std::cerr << "[OPT3 P=" << (P > 0 ? "+" : "-") << "] (" << a << "," << b << ") E0=" << r.evals[0] << "\n";
                    if (r.evals[0] < bestE) { bestE = r.evals[0]; ba = a; bb = b; }
                }
            }
            std::cerr << "[OPT3 BEST P=" << (P > 0 ? "+" : "-") << "] opt=(" << ba << "," << bb << ") E0=" << bestE << "\n";
        }
        return 0;
    }

    if (mode == "fullmix") {
        run_full_basis_section(js, false);
        js << "}\n";
        std::cout << js.str();
        return 0;
    }

    if (mode == "quick") {
        // Quick sanity check on 3g at (0.35, 1.80) with small jmax!
        Solver3gConfig cq;
        cq.jmax = 12; cq.Nu = 24; cq.Nv = 24; cq.Nvb = 60; cq.Nx = 20; cq.Np_spline = 80;
        auto r1 = eval_3g_state("A2p_0", 1, +1, 0.35, 1.80, cq, true);
        auto r1m = eval_3g_state("A2p_0", 1, -1, 0.35, 1.80, cq, false);
        std::cerr << "[3g quick] A2p_0 1+-: norm=" << r1.norm_pmp << " id_ratio=" << r1.id_wick_ratio
                  << " T=" << r1.kin << " V=" << r1.pot << " E=" << r1.energy << " | 1-- E=" << r1m.energy << "\n";
        auto r_om = eval_3g_state("A2pp_1", 2, +1, 0.60, 2.40, cq, true);
        std::cerr << "[3g quick] A2pp_1 2+-: norm=" << r_om.norm_pmp << " id_ratio=" << r_om.id_wick_ratio
                  << " T=" << r_om.kin << " V=" << r_om.pot << " E=" << r_om.energy << "\n";
        js << "  \"quick\": true\n}\n";
        std::cout << js.str();
        return 0;
    }

    // 2. Exact spline vs direct verification on A2p_0 1+- (0.35, 1.80)
    {
        Solver3gConfig csp, cdir;
        csp.jmax = 10; csp.Nu = 24; csp.Nv = 24; csp.Nvb = 60; csp.Nx = 20; csp.Np_spline = 180; csp.use_spline = true; csp.split_linear = true;
        cdir = csp; cdir.use_spline = false;
        auto rs = eval_3g_state("A2p_0", 1, +1, 0.35, 1.80, csp, false);
        auto rd = eval_3g_state("A2p_0", 1, +1, 0.35, 1.80, cdir, false);
        std::cerr << "[spline check] spline=" << rs.energy << " direct=" << rd.energy
                  << " diff=" << std::abs(rs.energy - rd.energy) << "\n";
        js << "  \"spline_check\": {\"spline\": " << rs.energy << ", \"direct\": " << rd.energy
           << ", \"abs_diff\": " << std::scientific << std::abs(rs.energy - rd.energy) << "},\n"
           << std::fixed << std::setprecision(8);
    }
    if (mode == "shard") {
        std::cout << js.str();
        return 0;
    }

    // 3. Exact reproduction of arXiv:2503.15146v1 Table VIII (exact same params: jmax=20, Nu=30, Nv=30, Nvb=100, Nx=30)
    struct State3gSpec { std::string name; std::string kind; int J; int P; double b; double a; double paper_E; };
    std::vector<State3gSpec> tab8 = {
        {"A2p_0_1pm",  "A2p_0",  1, +1, 1.80, 0.35, 10.020},
        {"A2p_0_1mm",  "A2p_0",  1, -1, 1.80, 0.35, 10.020},
        {"A2pp_0_1pm", "A2pp_0", 1, +1, 1.95, 0.45, 10.269},
        {"A2pp_0_1mm", "A2pp_0", 1, -1, 1.90, 0.35, 10.151},
        {"A2p_0_3pm",  "A2p_0",  3, +1, 2.25, 0.55, 11.990},
        {"A2p_0_3mm",  "A2p_0",  3, -1, 2.25, 0.55, 11.990},
        {"A2pp_0_3pm", "A2pp_0", 3, +1, 2.30, 0.55, 12.090},
        {"A2pp_0_3mm", "A2pp_0", 3, -1, 2.25, 0.50, 11.881},
        {"A2p_1_1mm",  "A2p_1",  1, -1, 2.40, 0.60, 12.305},
        {"A2p_1_1pm",  "A2p_1",  1, +1, 2.40, 0.60, 12.305},
        {"A2p_1_2pm",  "A2p_1",  2, +1, 2.40, 0.60, 12.742},
        {"A2p_1_2mm",  "A2p_1",  2, -1, 2.40, 0.60, 12.742},
        {"A2p_1_3mm",  "A2p_1",  3, -1, 2.65, 0.95, 14.113},
        {"A2p_1_3pm",  "A2p_1",  3, +1, 2.65, 0.95, 14.113},
    };
    Solver3gConfig c_paper;
    c_paper.jmax = 20; c_paper.Nu = 30; c_paper.Nv = 30; c_paper.Nvb = 100; c_paper.Nx = 30; c_paper.Np_spline = 120; c_paper.split_linear = false;
    Solver3gConfig c_exact = c_paper;
    c_exact.Nvb = 80; c_exact.Nv = 36; c_exact.split_linear = true;
    js << "  \"table_viii_repro\": [\n";
    for (size_t i = 0; i < tab8.size(); ++i) {
        const auto& s = tab8[i];
        auto r = eval_3g_state(s.kind, s.J, s.P, s.a, s.b, c_paper, true);
        auto rx = eval_3g_state(s.kind, s.J, s.P, s.a, s.b, c_exact, false);
        std::cerr << "[Tab8] " << s.name << " E_plain=" << r.energy << " E_exactQ=" << rx.energy
                  << " (paper " << s.paper_E << ", diff_plain=" << (r.energy - s.paper_E)
                  << ", diff_exactQ=" << (rx.energy - s.paper_E) << ") T=" << r.kin
                  << " id_ratio=" << r.id_wick_ratio << "\n";
        js << "    {\"name\": \"" << s.name << "\", \"a\": " << s.a << ", \"b\": " << s.b
           << ", \"paper_E\": " << s.paper_E << ", \"E\": " << r.energy << ", \"E_exactQ\": " << rx.energy
           << ", \"T\": " << r.kin << ", \"V\": " << r.pot << ", \"V_exactQ\": " << rx.pot
           << ", \"id_wick_ratio\": " << r.id_wick_ratio
           << ", \"norm_pmp\": " << r.norm_pmp << "}" << (i + 1 < tab8.size() ? "," : "") << "\n";
    }
    js << "  ],\n";

    // 4. Quadrature (N_vbar) & j_max convergence audit on A2p_0 1+-, A2pp_0 1+-, A2pp_0 1--!
    js << "  \"nvb_sweep\": [\n";
    std::vector<int> nvbs = {30, 50, 100, 200, 320};
    for (size_t i = 0; i < nvbs.size(); ++i) {
        Solver3gConfig cv = c_paper;
        cv.Nvb = nvbs[i];
        cv.Nv = (nvbs[i] >= 200) ? 40 : 30;
        cv.split_linear = false;
        auto r1 = eval_3g_state("A2p_0", 1, +1, 0.35, 1.80, cv, false);
        auto r2 = eval_3g_state("A2pp_0", 1, +1, 0.45, 1.95, cv, false);
        auto r3 = eval_3g_state("A2pp_0", 1, -1, 0.35, 1.90, cv, false);
        std::cerr << "[Nvb=" << nvbs[i] << " plain] A2p=" << r1.energy << " A2pp+=" << r2.energy << " A2pp-=" << r3.energy << "\n";
        js << "    {\"Nvb\": " << nvbs[i] << ", \"Nv\": " << cv.Nv << ", \"split_linear\": false"
           << ", \"A2p_1pm\": " << r1.energy << ", \"A2pp_1pm\": " << r2.energy << ", \"A2pp_1mm\": " << r3.energy << "},\n";
    }
    {
        auto r1 = eval_3g_state("A2p_0", 1, +1, 0.35, 1.80, c_exact, false);
        auto r2 = eval_3g_state("A2pp_0", 1, +1, 0.45, 1.95, c_exact, false);
        auto r3 = eval_3g_state("A2pp_0", 1, -1, 0.35, 1.90, c_exact, false);
        std::cerr << "[Nvb=" << c_exact.Nvb << " split_t3] A2p=" << r1.energy << " A2pp+=" << r2.energy << " A2pp-=" << r3.energy << "\n";
        js << "    {\"Nvb\": " << c_exact.Nvb << ", \"Nv\": " << c_exact.Nv << ", \"split_linear\": true"
           << ", \"A2p_1pm\": " << r1.energy << ", \"A2pp_1pm\": " << r2.energy << ", \"A2pp_1mm\": " << r3.energy << "}\n";
    }
    js << "  ],\n";

    js << "  \"jmax_sweep\": [\n";
    std::vector<int> jmaxs = {4, 6, 8, 10, 12, 16, 20, 26, 32};
    for (size_t i = 0; i < jmaxs.size(); ++i) {
        Solver3gConfig cj = c_exact;
        cj.jmax = jmaxs[i];
        cj.Nv = 36; cj.Nvb = 80; cj.Nu = 36; cj.Nx = 32; cj.Np_spline = 130; cj.split_linear = true;
        auto r1 = eval_3g_state("A2p_0", 1, +1, 0.35, 1.80, cj, true);
        auto r2 = eval_3g_state("A2pp_0", 1, +1, 0.45, 1.95, cj, true);
        auto r3 = eval_3g_state("A2pp_0", 1, -1, 0.35, 1.90, cj, true);
        std::cerr << "[jmax=" << jmaxs[i] << " exactQ] A2p=" << r1.energy << " (id=" << r1.id_wick_ratio
                  << ") A2pp+=" << r2.energy << " (id=" << r2.id_wick_ratio
                  << ") A2pp-=" << r3.energy << " (id=" << r3.id_wick_ratio << ")\n";
        js << "    {\"jmax\": " << jmaxs[i]
           << ", \"A2p_1pm\": " << r1.energy << ", \"A2p_id\": " << r1.id_wick_ratio
           << ", \"A2pp_1pm\": " << r2.energy << ", \"A2pp_1pm_id\": " << r2.id_wick_ratio
           << ", \"A2pp_1mm\": " << r3.energy << ", \"A2pp_1mm_id\": " << r3.id_wick_ratio << "}"
           << (i + 1 < jmaxs.size() ? "," : "") << "\n";
    }
    js << "  ],\n";

    // 5. High-precision re-check of A2p_0 vs A2pp_0 mixing (Eq. 174-175 of arXiv:2503.15146v1)
    js << "  \"mixing_mu0\": [\n";
    Solver3gConfig c_hi = c_exact;
    c_hi.jmax = 22; c_hi.Nv = 36; c_hi.Nvb = 80; c_hi.Nu = 36; c_hi.Nx = 32; c_hi.Np_spline = 130; c_hi.split_linear = true;
    std::vector<std::tuple<int, int, double, double>> mix_specs = {
        {1, +1, 0.40, 1.85},
        {1, -1, 0.35, 1.85},
        {3, +1, 0.55, 2.25},
        {3, -1, 0.50, 2.25},
    };
    for (size_t i = 0; i < mix_specs.size(); ++i) {
        auto [J, P, a, b] = mix_specs[i];
        auto s1 = build_3g_state("A2p_0", J, P);
        auto s2 = build_3g_state("A2pp_0", J, P);
        auto [ov1, k1] = norm_and_kin_3g(s1, a, b, s1, a, b, 48);
        auto [ov2, k2] = norm_and_kin_3g(s2, a, b, s2, a, b, 48);
        double v11 = pot_or_id_3g(s1, a, b, s1, a, b, J, c_hi, false) / ov1;
        double v22 = pot_or_id_3g(s2, a, b, s2, a, b, J, c_hi, false) / ov2;
        double v12 = pot_or_id_3g(s1, a, b, s2, a, b, J, c_hi, false) / std::sqrt(ov1 * ov2);
        double h11 = k1 / ov1 + v11, h22 = k2 / ov2 + v22, h12 = v12;
        auto ev = gen_sym_eigvals({{h11, h12}, {h12, h22}}, {{1.0, 0.0}, {0.0, 1.0}});
        std::cerr << "[mix mu=0] J=" << J << " P=" << (P > 0 ? "+" : "-")
                  << " H11=" << h11 << " H22=" << h22 << " H12=" << h12
                  << " E1=" << ev[0] << " E2=" << ev[1] << "\n";
        js << "    {\"J\": " << J << ", \"P\": " << P << ", \"a\": " << a << ", \"b\": " << b
           << ", \"H11\": " << h11 << ", \"H22\": " << h22 << ", \"H12\": " << h12
           << ", \"E1\": " << ev[0] << ", \"E2\": " << ev[1] << "}"
           << (i + 1 < mix_specs.size() ? "," : "") << "\n";
    }
    js << "  ],\n";

    // 6. FIRST CALCULATION OF OMITTED |Psi; A_2''; |mu|=1; J^{mp -}> STATES (J = 1, 2, 3)
    //    PLUS coupled A_2' (+) A_2'' diagonalization at |mu|=1!
    Solver3gConfig c_om_search;
    c_om_search.jmax = 10; c_om_search.Nu = 18; c_om_search.Nv = 18; c_om_search.Nvb = 50; c_om_search.Nx = 16; c_om_search.Np_spline = 60; c_om_search.split_linear = true;
    Solver3gConfig c_om;
    c_om.jmax = 20; c_om.Nu = 28; c_om.Nv = 30; c_om.Nvb = 72; c_om.Nx = 24; c_om.Np_spline = 100; c_om.split_linear = true;
    std::vector<std::tuple<int, int, double, double>> om_specs = {
        {1, -1, 0.45, 2.00},
        {1, +1, 0.45, 2.00},
        {2, +1, 0.50, 2.15},
        {2, -1, 0.50, 2.15},
        {3, -1, 0.60, 2.40},
        {3, +1, 0.60, 2.40},
    };
    js << "  \"omitted_A2pp_mu1\": [\n";
    for (size_t i = 0; i < om_specs.size(); ++i) {
        auto [J, P, a0, b0] = om_specs[i];
        auto [aopt, bopt, ropt_s] = optimize_3g_state("A2pp_1", J, P, a0, b0, c_om_search);
        (void)ropt_s;
        auto ropt = eval_3g_state("A2pp_1", J, P, aopt, bopt, c_om, false);
        // Also compute coupled A2p_1 (+) A2pp_1 at (aopt, bopt) and verify id_wick_ratio!
        auto s1 = build_3g_state("A2p_1", J, P);
        auto s2 = build_3g_state("A2pp_1", J, P);
        auto [ov1, k1] = norm_and_kin_3g(s1, aopt, bopt, s1, aopt, bopt, 48);
        auto [ov2, k2] = norm_and_kin_3g(s2, aopt, bopt, s2, aopt, bopt, 48);
        double v11 = pot_or_id_3g(s1, aopt, bopt, s1, aopt, bopt, J, c_om, false) / ov1;
        double id2 = pot_or_id_3g(s2, aopt, bopt, s2, aopt, bopt, J, c_om, true) / ov2;
        cd v12 = pot_or_id_3g_c(s1, aopt, bopt, s2, aopt, bopt, J, c_om, false) / std::sqrt(ov1 * ov2);
        double h11 = k1 / ov1 + v11, h22 = ropt.energy;
        auto hev = herm_eig_sorted({{cd(h11, 0.0), v12}, {std::conj(v12), cd(h22, 0.0)}});
        std::cerr << "[OMITTED A2pp_1] J=" << J << " P=" << (P > 0 ? "+" : "-")
                  << " opt=(" << aopt << "," << bopt << ") E_A2pp=" << ropt.energy
                  << " id=" << id2 << " (A2p@same=" << h11 << " V12=" << v12
                  << " coupled=[" << hev.evals[0] << "," << hev.evals[1] << "])\n";
        js << "    {\"J\": " << J << ", \"P\": " << P << ", \"a_opt\": " << aopt << ", \"b_opt\": " << bopt
           << ", \"T\": " << ropt.kin << ", \"V\": " << ropt.pot << ", \"E_A2pp\": " << ropt.energy
           << ", \"id_wick_ratio\": " << id2 << ", \"E_A2p_at_same\": " << h11
           << ", \"H12\": " << v12.real() << ", \"H12_im\": " << v12.imag() << ", \"H12_abs\": " << std::abs(v12)
           << ", \"E_coupled_1\": " << hev.evals[0] << ", \"E_coupled_2\": " << hev.evals[1] << "}"
           << (i + 1 < om_specs.size() ? "," : "") << "\n";
    }
    js << "  ],\n";

    // 7. Two-Gaussian (DGA) check on 1+- and 1-- (A2'_0) to bound single-Gaussian error!
    {
        auto s1 = build_3g_state("A2p_0", 1, +1);
        std::vector<std::pair<double, double>> bases = {{0.22, 1.55}, {0.55, 2.05}};
        std::vector<std::vector<double>> H(2, std::vector<double>(2, 0.0)), S(2, std::vector<double>(2, 0.0));
        for (int i = 0; i < 2; ++i) {
            for (int j = i; j < 2; ++j) {
                auto [ov, kin] = norm_and_kin_3g(s1, bases[i].first, bases[i].second,
                                                 s1, bases[j].first, bases[j].second, 48);
                double pot = pot_or_id_3g(s1, bases[i].first, bases[i].second,
                                          s1, bases[j].first, bases[j].second, 1, c_hi, false);
                S[i][j] = S[j][i] = ov;
                H[i][j] = H[j][i] = kin + pot;
            }
        }
        auto ev = gen_sym_eigvals(H, S);
        std::cerr << "[DGA A2p_0 1+-] E1=" << ev[0] << " E2=" << ev[1] << "\n";
        js << "  \"dga_A2p_0_1pm\": {\"E1\": " << ev[0] << ", \"E2\": " << ev[1]
           << ", \"bases\": [[0.22, 1.55], [0.55, 2.05]]},\n";
    }

    // 8. FULL COMPLETE SYMMETRIC-PSI TABLE VI BASIS DIAGONALIZATION (J=1: 6x6, J=2: 8x8, J=3: 14x14)
    //    with ALL 3 independent A2'' states per |mu|>=1 and complex Hermitian generalized H v = E S v!
    run_full_basis_section(js, false);
    js << "}\n";
    std::cout << js.str();
    return 0;
}
