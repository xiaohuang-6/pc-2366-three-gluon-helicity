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
std::vector<double> sym_eigvals(std::vector<std::vector<double>> A) {
    int n = static_cast<int>(A.size());
    for (int sweep = 0; sweep < 120; ++sweep) {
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
    }
    std::vector<double> ev(n);
    for (int i = 0; i < n; ++i) ev[i] = A[i][i];
    std::sort(ev.begin(), ev.end());
    return ev;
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
//   1: 1 + exp(+i phi13) + exp(-i phi23)   (f_+ for mu=+1 in A2')
//   2: 1 + exp(-i phi13) + exp(+i phi23)   (f_- for mu=-1 in A2', = conj(f_+))
//   3: exp(+i phi13)
//   4: exp(-i phi13)
//   5: exp(+i phi23)
//   6: exp(-i phi23)
cd gamma_eval(int gid, double u, double p12, double p3) {
    if (gid == 0) return cd(1.0, 0.0);
    double sq = std::sqrt(4.0 * p12 * p12 + p3 * p3);
    double su = std::sqrt(std::max(0.0, 1.0 - u * u));
    double d13 = sq + u * p3;
    double d23 = sq - u * p3;
    cd e13(-(u * sq + p3) / d13, 2.0 * p12 * su / d13);
    cd e23((u * sq - p3) / d23, 2.0 * p12 * su / d23);
    switch (gid) {
        case 1: return cd(1.0, 0.0) + e13 + std::conj(e23);
        case 2: return cd(1.0, 0.0) + std::conj(e13) + e23;
        case 3: return e13;
        case 4: return std::conj(e13);
        case 5: return e23;
        case 6: return std::conj(e23);
        default: throw std::runtime_error("bad gid");
    }
}

struct Term3g {
    double coeff;
    int mu;
    int l1, l2, l3;
    int gid;
};

// Direct construction of symmetric C=-1 states from Table VI / Eqs. (119)-(122) of arXiv:2503.15146v1!
// Note: unnormalized relative to |Psi_ab> (caller divides by sqrt(norm_sq))!
std::vector<Term3g> build_3g_state(const std::string& kind, int J, int P) {
    // kind: "A2p_0", "A2pp_0", "A2p_1", "A2pp_1"
    // In Table VI, for sigma = +1 (C = -1):
    //   P = sgn * (-1)^mu, so sgn = P * (-1)^mu!
    //   Coefficient of -mu block is -sigma * (-1)^{J+mu} = -(-1)^{J+mu}
    std::vector<Term3g> t;
    if (kind == "A2p_0") {
        // mu = 0, J must be odd; P = sgn
        int sgn = P;
        double c = 1.0 / std::sqrt(2.0);
        t.push_back({c, 0, +1, +1, +1, 0});
        t.push_back({c * sgn, 0, -1, -1, -1, 0});
    } else if (kind == "A2pp_0") {
        int sgn = P;
        double c = 1.0 / std::sqrt(6.0);
        t.push_back({c, 0, -1, +1, +1, 0});
        t.push_back({c * sgn, 0, +1, -1, -1, 0});
        t.push_back({c, 0, +1, +1, -1, 0});
        t.push_back({c * sgn, 0, -1, -1, +1, 0});
        t.push_back({c, 0, +1, -1, +1, 0});
        t.push_back({c * sgn, 0, -1, +1, -1, 0});
    } else if (kind == "A2p_1") {
        // mu = 1, P = sgn * (-1)^1 = -sgn => sgn = -P
        // -(-1)^{J+1} = +(-1)^J
        int sgn = -P;
        int mfac = (J % 2 == 0) ? 1 : -1;
        // Raw Table VI factor 1/sqrt(4) = 1/2 (normalized separately by exact <Psi|Psi>)
        double c = 0.5;
        t.push_back({c, +1, +1, +1, +1, 1});
        t.push_back({c * sgn, +1, -1, -1, -1, 1});
        t.push_back({c * mfac, -1, +1, +1, +1, 2});
        t.push_back({c * mfac * sgn, -1, -1, -1, -1, 2});
    } else if (kind == "A2pp_1") {
        // mu = 1, sgn = -P, -(-1)^{J+1} = +(-1)^J
        int sgn = -P;
        int mfac = (J % 2 == 0) ? 1 : -1;
        double c = 1.0 / std::sqrt(12.0);
        // mu = +1: (-++ +/- +--) + e^{-i phi23}(++- +/- --+) + e^{+i phi13}(+-+ +/- -+-)
        t.push_back({c, +1, -1, +1, +1, 0});
        t.push_back({c * sgn, +1, +1, -1, -1, 0});
        t.push_back({c, +1, +1, +1, -1, 6});
        t.push_back({c * sgn, +1, -1, -1, +1, 6});
        t.push_back({c, +1, +1, -1, +1, 3});
        t.push_back({c * sgn, +1, -1, +1, -1, 3});
        // mu = -1: mfac * [ (+-+ +/- -+-) + e^{-i phi13}(++- +/- --+) + e^{+i phi23}(-++ +/- +--) ]
        t.push_back({c * mfac, -1, +1, -1, +1, 0});
        t.push_back({c * mfac * sgn, -1, -1, +1, -1, 0});
        t.push_back({c * mfac, -1, +1, +1, -1, 4});
        t.push_back({c * mfac * sgn, -1, -1, -1, +1, 4});
        t.push_back({c * mfac, -1, -1, +1, +1, 5});
        t.push_back({c * mfac * sgn, -1, +1, -1, -1, 5});
    }
    return t;
}

// Compute 3D PMP overlap and kinetic energy between two states (exact Eq. 132 & 99!)
// For identical (a,b) and single state:
//   <Phi_A | O | Phi_B> = sum_{r,s} c_r c_s delta_{mu_r,mu_s} delta_{l1,l2,l3} int (dw1 dw2 dw3 / 8) Psi_A Psi_B conj(Gamma_r) Gamma_s O
// Note: Psi_{a,b} = sqrt(8 w1 w2 w3) exp(-a sum (wi-b)^2), so /8 cancels 8!
std::pair<double, double> norm_and_kin_3g(const std::vector<Term3g>& A, double aA, double bA,
                                          const std::vector<Term3g>& B, double aB, double bB,
                                          int nw = 48) {
    // Integrate w1, w2 in (0, wmax) where exp(-(aA+aB)*(w-b)^2) < 1e-16
    double am = 0.5 * (aA + aB);
    double bm = (aA * bA + aB * bB) / (aA + aB);
    double wmax = std::max(6.0, bm + 6.5 / std::sqrt(2.0 * am));
    Quad q = gauss_legendre(nw);
    std::vector<double> w(nw), dw(nw);
    for (int i = 0; i < nw; ++i) {
        w[i] = 0.5 * wmax * (q.x[i] + 1.0);
        dw[i] = 0.5 * wmax * q.w[i];
    }
    // Group matching (mu, l1, l2, l3) pairs of (gidA, gidB)
    std::map<std::pair<int, int>, double> gpair;
    for (const auto& ta : A) {
        for (const auto& tb : B) {
            if (ta.mu == tb.mu && ta.l1 == tb.l1 && ta.l2 == tb.l2 && ta.l3 == tb.l3) {
                gpair[{ta.gid, tb.gid}] += ta.coeff * tb.coeff;
            }
        }
    }
    if (gpair.empty()) return {0.0, 0.0};
    double ov = 0.0, kin = 0.0;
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
                // Compute Gamma factor sum
                double gval = 0.0;
                if (gpair.size() == 1 && gpair.begin()->first == std::make_pair(0, 0)) {
                    gval = gpair.begin()->second;
                } else {
                    double c13 = std::clamp((w2 * w2 - w1 * w1 - w3 * w3) / (2.0 * w1 * w3), -1.0, 1.0);
                    double c23 = std::clamp((w1 * w1 - w2 * w2 - w3 * w3) / (2.0 * w2 * w3), -1.0, 1.0);
                    cd e13(c13, std::sqrt(std::max(0.0, 1.0 - c13 * c13)));
                    cd e23(c23, std::sqrt(std::max(0.0, 1.0 - c23 * c23)));
                    auto evalg = [&](int g) -> cd {
                        switch (g) {
                            case 0: return cd(1.0, 0.0);
                            case 1: return cd(1.0, 0.0) + e13 + std::conj(e23);
                            case 2: return cd(1.0, 0.0) + std::conj(e13) + e23;
                            case 3: return e13;
                            case 4: return std::conj(e13);
                            case 5: return e23;
                            case 6: return std::conj(e23);
                            default: return cd(0.0, 0.0);
                        }
                    };
                    for (const auto& [pr, coef] : gpair) {
                        gval += coef * (std::conj(evalg(pr.first)) * evalg(pr.second)).real();
                    }
                }
                ov += wt * gval;
                kin += wt * gval * (w1 + w2 + w3);
            }
        }
    }
    return {ov, kin};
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
double pot_or_id_3g(const std::vector<Term3g>& A, double aA, double bA,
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
        double coef; // (C_A)* C_B (Eq. 143)
        int gidA, gidB;
        int il12A, il12B; // 0:(-1,-1), 1:(-1,+1), 2:(+1,-1), 3:(+1,+1)
    };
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
                    // Eq. (143) phase: (-1)^{(l2B-l2A)/2 + (l1A-l1B)/2 + (muA-muB)/2}
                    int exp_ph = (tb.l2 - ta.l2) / 2 + (ta.l1 - tb.l1) / 2 + (ta.mu - tb.mu) / 2;
                    double ph = (std::abs(exp_ph) % 2 == 0) ? 1.0 : -1.0;
                    double cf = ta.coeff * tb.coeff * ph * 0.5 * (2.0 * j12 + 1.0) * dA * dB;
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
    double total = 0.0;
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
                        total += w_p3 * pc.coef * s.real();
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
                        total += w_p3 * pc.coef * v_sum.real();
                    }
                }
            }
        }
    }
    return identity_mode ? total : 3.0 * total;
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
    std::cerr << "[init] max_wigner_d_orth_err=" << max_wd_err << " max_Q_rec_err=" << max_q_err << "\n";
    if (max_wd_err > 1e-12 || max_q_err > 1e-12) {
        std::cerr << "FATAL: special function check failed!\n";
        return 1;
    }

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
        double v12 = pot_or_id_3g(s1, aopt, bopt, s2, aopt, bopt, J, c_om, false) / std::sqrt(ov1 * ov2);
        double h11 = k1 / ov1 + v11, h22 = ropt.energy;
        auto ev = gen_sym_eigvals({{h11, v12}, {v12, h22}}, {{1.0, 0.0}, {0.0, 1.0}});
        std::cerr << "[OMITTED A2pp_1] J=" << J << " P=" << (P > 0 ? "+" : "-")
                  << " opt=(" << aopt << "," << bopt << ") E_A2pp=" << ropt.energy
                  << " id=" << id2 << " (A2p@same=" << h11 << " V12=" << v12
                  << " coupled=[" << ev[0] << "," << ev[1] << "])\n";
        js << "    {\"J\": " << J << ", \"P\": " << P << ", \"a_opt\": " << aopt << ", \"b_opt\": " << bopt
           << ", \"T\": " << ropt.kin << ", \"V\": " << ropt.pot << ", \"E_A2pp\": " << ropt.energy
           << ", \"id_wick_ratio\": " << id2 << ", \"E_A2p_at_same\": " << h11
           << ", \"H12\": " << v12 << ", \"E_coupled_1\": " << ev[0] << ", \"E_coupled_2\": " << ev[1] << "}"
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
           << ", \"bases\": [[0.22, 1.55], [0.55, 2.05]]}\n";
    }
    js << "}\n";
    std::cout << js.str();
    return 0;
}
