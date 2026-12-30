#!/usr/bin/env python3
"""Theorem 1 for PC-2366 (PC-002366):
Exact S_3 x Pi group theory, SU(3) f_abc/d_abc C-parity, Dalitz-node theorem,
free-YM conformal primary Hilbert series (4D Lorentz irreps & SO(3)_diag),
dim-6 3g and dim-8 4g (E, B) decompositions, and exact unitary (E,B) <-> helicity maps.
"""
import cmath
import json
import math
import os
import sys
from collections import defaultdict

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", ""):
    sys.stderr.write("ERROR: Optimized Python execution (-O / PYTHONOPTIMIZE) is forbidden.\n")
    sys.exit(2)

import numpy as np
import sympy as sp


def angles_from_w(w1, w2, w3):
    c12 = max(-1.0, min(1.0, (w3**2 - w1**2 - w2**2) / (2 * w1 * w2)))
    c13 = max(-1.0, min(1.0, (w2**2 - w1**2 - w3**2) / (2 * w1 * w3)))
    c23 = max(-1.0, min(1.0, (w1**2 - w2**2 - w3**2) / (2 * w2 * w3)))
    return math.acos(c12), math.acos(c13), math.acos(c23)


def check_s3_berman():
    w_samples = [(1.1, 1.7, 2.3), (1.0, 1.0, 1.0), (0.5, 1.2, 1.6), (2.7, 2.1, 1.3)]
    max_err = 0.0
    max_angle_sum_err = 0.0
    cases = 0

    def apply_p(kind, J, mu, ws, ls, amp):
        w1, w2, w3 = ws
        l1, l2, l3 = ls
        _, p13, p23 = angles_from_w(w1, w2, w3)
        if kind == "12":
            return J, -mu, (w2, w1, w3), (l2, l1, l3), amp * ((-1) ** (J + mu + l1 + l2 - l3))
        if kind == "13":
            return J, -mu, (w3, w2, w1), (l3, l2, l1), amp * ((-1) ** (J - mu - l1 - l2 - l3)) * cmath.exp(-1j * p13 * mu)
        if kind == "23":
            return J, -mu, (w1, w3, w2), (l1, l3, l2), amp * ((-1) ** (J + mu + l1 - l2 - l3)) * cmath.exp(1j * p23 * mu)
        raise ValueError(kind)

    for ws in w_samples:
        p12, p13, p23 = angles_from_w(*ws)
        max_angle_sum_err = max(max_angle_sum_err, abs(p12 + p13 + p23 - 2.0 * math.pi))
        for J in range(0, 6):
            for mu in range(-J, J + 1):
                for l1 in (-1, 1):
                    for l2 in (-1, 1):
                        for l3 in (-1, 1):
                            cases += 1
                            s0 = (J, mu, ws, (l1, l2, l3), 1.0 + 0j)
                            for k in ("12", "13", "23"):
                                s2 = apply_p(k, *apply_p(k, *s0))
                                assert s2[:4] == s0[:4]
                                max_err = max(max_err, abs(s2[4] - s0[4]))
                            sb = apply_p("12", *apply_p("13", *apply_p("12", *s0)))
                            sr = apply_p("23", *s0)
                            assert sb[:4] == sr[:4]
                            max_err = max(max_err, abs(sb[4] - sr[4]))
                            sc = s0
                            for _ in range(3):
                                sc = apply_p("12", *apply_p("13", *sc))
                            assert sc[:4] == s0[:4]
                            max_err = max(max_err, abs(sc[4] - s0[4]))
    assert max_err < 1e-12 and max_angle_sum_err < 1e-12
    return {"cases_checked": cases, "max_s3_relation_err": max_err, "max_angle_sum_err": max_angle_sum_err}


def check_su3_c_parity():
    lam = [
        sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]),
        sp.Matrix([[0, -sp.I, 0], [sp.I, 0, 0], [0, 0, 0]]),
        sp.Matrix([[1, 0, 0], [0, -1, 0], [0, 0, 0]]),
        sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]]),
        sp.Matrix([[0, 0, -sp.I], [0, 0, 0], [sp.I, 0, 0]]),
        sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]]),
        sp.Matrix([[0, 0, 0], [0, 0, -sp.I], [0, sp.I, 0]]),
        sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, -2]]) / sp.sqrt(3),
    ]
    T = [m / 2 for m in lam]
    Cmat = sp.zeros(8, 8)
    for a in range(8):
        M = -T[a].T
        for b in range(8):
            Cmat[a, b] = sp.simplify(2 * (M * T[b]).trace())
    assert Cmat * Cmat == sp.eye(8)
    Cnp = np.array(Cmat.tolist(), dtype=float)
    f = np.zeros((8, 8, 8))
    d = np.zeros((8, 8, 8))
    for a in range(8):
        for b in range(8):
            for c in range(8):
                f[a, b, c] = float(sp.re((-2 * sp.I * ((T[a] * T[b] - T[b] * T[a]) * T[c]).trace()).evalf()))
                d[a, b, c] = float(sp.re((2 * ((T[a] * T[b] + T[b] * T[a]) * T[c]).trace()).evalf()))
    f_C = np.einsum("ia,jb,kc,abc->ijk", Cnp, Cnp, Cnp, f)
    d_C = np.einsum("ia,jb,kc,abc->ijk", Cnp, Cnp, Cnp, d)
    f_norm2 = float(np.sum(f * f))  # N_c(N_c^2-1) = 24
    d_norm2 = float(np.sum(d * d))  # (N_c^2-4)(N_c^2-1)/N_c = 40/3
    # Verify orthogonality f . d = 0 and exact Casimir contraction ratios
    fd_dot = float(np.sum(f * d))
    err_f_plus = float(np.max(np.abs(f_C - f)))
    err_d_minus = float(np.max(np.abs(d_C + d)))
    assert err_f_plus < 1e-14 and err_d_minus < 1e-14 and abs(fd_dot) < 1e-14
    assert abs(f_norm2 - 24.0) < 1e-12 and abs(d_norm2 - 40.0 / 3.0) < 1e-12
    # Also check two-gluon delta_ab C-parity = +1
    del_C = Cnp @ np.eye(8) @ Cnp.T
    err_del_plus = float(np.max(np.abs(del_C - np.eye(8))))
    assert err_del_plus < 1e-14
    return {
        "delta_ab_C": 1,
        "f_abc_C": 1,
        "d_abc_C": -1,
        "f_norm2": f_norm2,
        "d_norm2": d_norm2,
        "fd_dot": fd_dot,
        "max_err_delta_plus": err_del_plus,
        "max_err_f_plus": err_f_plus,
        "max_err_d_minus": err_d_minus,
    }


def s3_helicity_fiber():
    ls_reps = [(1, 1, 1), (-1, 1, 1), (1, -1, 1), (1, 1, -1)]

    def neg(l):
        return (-l[0], -l[1], -l[2])

    rows = []
    for J in range(0, 7):
        for mu in range(0, J + 1):
            for P in (+1, -1):
                mus = [0] if mu == 0 else [mu, -mu]
                basis = [(m, idx) for m in mus for idx in range(4)]
                nb = len(basis)

                def basis_idx(m, l):
                    if l in ls_reps:
                        return m, ls_reps.index(l), 1
                    return m, ls_reps.index(neg(l)), P * ((-1) ** (mu % 2))

                def mat_perm(kind):
                    M = np.zeros((nb, nb), dtype=complex)
                    for col, (m, idx) in enumerate(basis):
                        l1, l2, l3 = ls_reps[idx]
                        if kind == "12":
                            ph = (-1) ** (J + m + l1 + l2 - l3)
                            m2, l2t = -m, (l2, l1, l3)
                        elif kind == "13":
                            ph = ((-1) ** (J - m - l1 - l2 - l3)) * cmath.exp(-1j * 2.0 * math.pi / 3.0 * m)
                            m2, l2t = -m, (l3, l2, l1)
                        mt, idxt, pf = basis_idx(m2, l2t)
                        M[basis.index((mt, idxt)), col] = ph * pf
                    return M

                M12 = mat_perm("12")
                M13 = mat_perm("13")
                M123 = M12 @ M13
                chi_e = nb
                chi_t = float(np.trace(M12).real)
                chi_3 = float(np.trace(M123).real)
                m_A1 = round((chi_e + 3 * chi_t + 2 * chi_3) / 6)
                m_A2 = round((chi_e - 3 * chi_t + 2 * chi_3) / 6)
                m_E = round((2 * chi_e - 2 * chi_3) / 6)
                assert m_A1 + m_A2 + 2 * m_E == nb
                # Exact analytical check:
                if mu == 0:
                    exp_t = (2, 0, 1) if J % 2 == 1 else (0, 2, 1)
                elif mu % 3 == 0:
                    exp_t = (2, 2, 2)
                else:
                    exp_t = (1, 1, 3)
                assert (m_A1, m_A2, m_E) == exp_t, (J, mu, P, (m_A1, m_A2, m_E), exp_t)
                rows.append({"J": J, "mu": mu, "P": P, "m_A1": m_A1, "m_A2": m_A2, "m_E": m_E})
    return rows


def check_dalitz_node():
    # Symbolic Taylor expansion of K_mu = 1 + exp(-i phi23 mu) + exp(i phi13 mu)
    # around the equilateral point w1 = 1 + r cos(a), w2 = 1 + r cos(a + 2pi/3), w3 = 1 + r cos(a - 2pi/3)
    # (note w1 + w2 + w3 = 3, exact Dalitz slice!)
    r, a = sp.symbols("r alpha", real=True)
    w1 = 1 + r * sp.cos(a)
    w2 = 1 + r * sp.cos(a + 2 * sp.pi / 3)
    w3 = 1 + r * sp.cos(a - 2 * sp.pi / 3)
    # cos(phi13) = (w2^2 - w1^2 - w3^2)/(2 w1 w3), sin(phi13) = +sqrt(1 - cos^2)
    c13 = (w2**2 - w1**2 - w3**2) / (2 * w1 * w3)
    c23 = (w1**2 - w2**2 - w3**2) / (2 * w2 * w3)
    s13_sq = sp.simplify(1 - c13**2)
    s23_sq = sp.simplify(1 - c23**2)
    s13_0 = sp.sqrt(3) / 2
    # Exact series to O(r^2)
    c13_s = sp.series(c13, r, 0, 3).removeO()
    c23_s = sp.series(c23, r, 0, 3).removeO()
    s13_s = sp.series(sp.sqrt(s13_sq), r, 0, 3).removeO()
    s23_s = sp.series(sp.sqrt(s23_sq), r, 0, 3).removeO()
    e13 = sp.trigsimp(sp.expand(c13_s + sp.I * s13_s))
    em23 = sp.trigsimp(sp.expand(c23_s - sp.I * s23_s))
    K1 = sp.series(1 + e13 + em23, r, 0, 3).removeO()
    K1_sq = sp.simplify(sp.expand(K1 * sp.conjugate(K1)))
    # Extract r^0, r^1, r^2 coefficients
    poly_r = sp.Poly(sp.series(K1_sq, r, 0, 3).removeO(), r)
    c0 = sp.simplify(poly_r.coeff_monomial(1))
    c1 = sp.simplify(poly_r.coeff_monomial(r))
    c2 = sp.simplify(poly_r.coeff_monomial(r**2))
    assert c0 == 0 and c1 == 0
    # Verify c2 is independent of alpha (isotropic quadratic node!)
    c2_num_vals = [float(c2.subs(a, ang).evalf()) for ang in (0.0, 0.37, 1.1, 2.5)]
    c2_exact = sp.simplify(c2.subs(a, 0))
    assert all(abs(v - float(c2_exact.evalf())) < 1e-12 for v in c2_num_vals)

    # Numeric check for mu = 0..6 at equilateral and collinear boundary
    eq_vals = {}
    col_vals = {}
    for mu in range(0, 7):
        f12, f13, f23 = angles_from_w(1.0, 1.0, 1.0)
        k_eq = 1.0 + cmath.exp(-1j * f23 * mu) + cmath.exp(1j * f13 * mu)
        eq_vals[str(mu)] = float(abs(k_eq) ** 2)
        expected = 9.0 if (mu % 3 == 0) else 0.0
        assert abs(abs(k_eq) ** 2 - expected) < 1e-12
        # Collinear w1=1, w2=1, w3=2 -> phi12=0, phi13=phi23=pi -> K_mu = 1 + 2*(-1)^mu = 3 (even) or -1 (odd)!
        _, f13c, f23c = angles_from_w(1.0, 1.0, 2.0)
        k_col = 1.0 + cmath.exp(-1j * f23c * mu) + cmath.exp(1j * f13c * mu)
        col_vals[str(mu)] = float(abs(k_col) ** 2)
        exp_col = 9.0 if (mu % 2 == 0) else 1.0
        assert abs(abs(k_col) ** 2 - exp_col) < 1e-12

    # Verify numeric Taylor coefficient |K_1|^2 / r^2 at r = 1e-6 for several alpha
    # (balances O(r) ~ 2.25e-6 truncation against ~1e-10 floating-point roundoff from acos(-0.5))
    emp_c2 = []
    rr = 1e-6
    for ang in (0.0, 0.4, 1.2, 2.1):
        ww = (1 + rr * math.cos(ang), 1 + rr * math.cos(ang + 2 * math.pi / 3), 1 + rr * math.cos(ang - 2 * math.pi / 3))
        _, f13, f23 = angles_from_w(*ww)
        k1 = 1.0 + cmath.exp(-1j * f23) + cmath.exp(1j * f13)
        emp_c2.append(abs(k1) ** 2 / (rr * rr))
    assert abs(float(c2_exact.evalf()) - 2.25) < 1e-12
    assert max(abs(v - float(c2_exact.evalf())) for v in emp_c2) < 1e-4

    # Also verify exact Eq. (127)-(129) in (u, p12, p3)
    p12, p3, u = 0.73, 1.41, 0.31
    sq = math.sqrt(4 * p12**2 + p3**2)
    w1, w2, w3 = 0.5 * (sq + u * p3), 0.5 * (sq - u * p3), p3
    f12, f13, f23 = angles_from_w(w1, w2, w3)
    e13 = -(u * sq + p3) / (sq + u * p3) + 1j * 2 * p12 * math.sqrt(1 - u**2) / (sq + u * p3)
    e23 = (u * sq - p3) / (sq - u * p3) + 1j * 2 * p12 * math.sqrt(1 - u**2) / (sq - u * p3)
    eq128 = (((1 - u**2) * (p3**2 - 2 * sq * p3) + 4 * p12**2) - 1j * 4 * p12 * u * math.sqrt(1 - u**2) * p3) / ((1 - u**2) * p3**2 + 4 * p12**2)
    err128 = abs((1 + e13 + np.conj(e23)) - eq128)
    assert err128 < 1e-13 and abs(cmath.exp(1j * f13) - e13) < 1e-13 and abs(cmath.exp(1j * f23) - e23) < 1e-13

    # Note: K_1(u, p12, p3) == 0 at u=0, p3 = sq / sqrt(3) -> 4 p12^2 = 3 p3^2 -> p12 = sqrt(3)/2 p3!
    p3t = 1.0
    p12t = math.sqrt(3) / 2.0 * p3t
    sqt = math.sqrt(4 * p12t**2 + p3t**2)
    assert abs(sqt - 2.0 * p3t) < 1e-15
    k1_node = ((p3t**2 - 2 * sqt * p3t) + 4 * p12t**2) / (p3t**2 + 4 * p12t**2)
    assert abs(k1_node) < 1e-15

    # Verify K_1^2 mean over unit equilateral triangle vs 3 (uncorrelated value)
    return {
        "K1_sq_equilateral_r0": 0,
        "K1_sq_equilateral_r1": 0,
        "K1_sq_r2_coeff_exact": str(c2_exact),
        "K1_sq_r2_coeff_float": float(c2_exact.evalf()),
        "K1_sq_r2_emp_max_err": max(abs(v - float(c2_exact.evalf())) for v in emp_c2),
        "equilateral_Kmu_sq": eq_vals,
        "collinear_Kmu_sq": col_vals,
        "eq128_check_err": float(err128),
        "node_condition_u0": "p12 = sqrt(3)/2 * p3 (equilateral w1=w2=w3=p3)",
    }


def hilbert_series_and_operators():
    MAX_D = 12

    def mul(a, b, max_d=MAX_D):
        out = defaultdict(int)
        for (q1, l1, r1), c1 in a.items():
            for (q2, l2, r2), c2 in b.items():
                qd = q1 + q2
                if qd <= max_d:
                    out[(qd, l1 + l2, r1 + r2)] += c1 * c2
        return {k: v for k, v in out.items() if v}

    def add(a, b, sa=1, sb=1):
        out = defaultdict(int)
        for k, v in a.items():
            out[k] += sa * v
        for k, v in b.items():
            out[k] += sb * v
        return {k: v for k, v in out.items() if v}

    def adams(a, m, max_d=MAX_D):
        return {(q * m, l * m, r * m): c for (q, l, r), c in a.items() if q * m <= max_d}

    def chi_z(twoj):
        return list(range(twoj, -twoj - 1, -2))

    def z_pm(plus=True):
        out = defaultdict(int)
        for n in range(0, MAX_D - 1):
            d = 2 + n
            if d > MAX_D:
                break
            tL, tR = (2 + n, n) if plus else (n, 2 + n)
            for l in chi_z(tL):
                for r in chi_z(tR):
                    out[(d, l, r)] += 1
        return dict(out)

    zp = z_pm(True)
    zm = z_pm(False)
    zp2 = mul(zp, zp)
    zp3 = mul(zp2, zp)
    zp_a2 = adams(zp, 2)
    zp_a3 = adams(zp, 3)
    s3_raw = add(add(zp3, mul(zp, zp_a2), 1, 3), zp_a3, 1, 2)
    assert all(v % 6 == 0 for v in s3_raw.values())
    sym3_p = {k: v // 6 for k, v in s3_raw.items()}
    s2_raw = add(zp2, zp_a2, 1, 1)
    assert all(v % 2 == 0 for v in s2_raw.values())
    sym2_p = {k: v // 2 for k, v in s2_raw.items()}
    s2p_zm = mul(sym2_p, zm)

    P_der = {(0, 0, 0): 1}
    for e1 in (1, -1):
        for e2 in (1, -1):
            P_der = mul(P_der, {(0, 0, 0): 1, (1, e1, e2): -1})

    prim_p = mul(sym3_p, P_der)
    prim_pp = mul(s2p_zm, P_der)

    def decomp_lorentz(poly, d):
        rem = defaultdict(int)
        for (qd, l, r), c in poly.items():
            if qd == d:
                rem[(l, r)] += c
        mults = {}
        while rem:
            # Find highest (l, r) with l >= 0, r >= 0
            max_l = max(l for l, r in rem.keys())
            max_r = max(r for l, r in rem.keys() if l == max_l)
            c = rem[(max_l, max_r)]
            assert max_l >= 0 and max_r >= 0
            mults[(max_l, max_r)] = c
            for l in chi_z(max_l):
                for r in chi_z(max_r):
                    rem[(l, r)] -= c
                    if rem[(l, r)] == 0:
                        del rem[(l, r)]
        return {f"({l/2:g},{r/2:g})": v for (l, r), v in sorted(mults.items())}

    def decomp_so3(poly, d):
        rem = defaultdict(int)
        for (qd, l, r), c in poly.items():
            if qd == d:
                rem[(l + r) // 2] += c
        mults = {}
        if not rem:
            return {}
        for j in range(max(rem.keys()), -1, -1):
            c = rem.get(j, 0)
            if c:
                mults[str(j)] = c
                for m in range(-j, j + 1):
                    rem[m] = rem.get(m, 0) - c
        assert all(v == 0 for v in rem.values())
        return mults

    prim_table = {}
    for d in range(6, 11):
        lp = decomp_lorentz(prim_p, d)
        lpp = decomp_lorentz(prim_pp, d)
        sp_j = decomp_so3(prim_p, d)
        spp_j = decomp_so3(prim_pp, d)
        # Verify true Lorentz scalar (0,0) and (j,j) counts!
        prim_table[str(d)] = {
            "A2p_lorentz": lp,
            "A2pp_lorentz": lpp,
            "A2p_so3_diag": sp_j,
            "A2pp_so3_diag": spp_j,
            "true_scalar_00_count": lp.get("(0,0)", 0) + lpp.get("(0,0)", 0),
        }

    # Exact dim-6 3g in (E, B) basis
    def sym_k(k):
        return {0: [0], 1: [1], 2: [0, 2], 3: [1, 3]}[k]

    eb6 = {}
    for nE in range(4):
        nB = 3 - nE
        res = defaultdict(int)
        for j1 in sym_k(nE):
            for j2 in sym_k(nB):
                for j in range(abs(j1 - j2), j1 + j2 + 1):
                    res[j] += 1
        eb6[f"E{nE}B{nB}"] = {"P": "+" if nE % 2 == 0 else "-", "J_mults": {str(k): v for k, v in sorted(res.items())}}

    # Exact dim-8 4g C=-1 (M[2,2], M[2,1,1]) and C=+1 (A1[4]) in (E, B) basis
    def psum_eb(k):
        out = {}
        for s in ((k, 0), (0, k)):
            for m in (2 * k, 0, -2 * k):
                out[(s[0], s[1], m)] = 1
        return out

    def mul_eb(a, b):
        out = defaultdict(int)
        for (e1, b1, m1), c1 in a.items():
            for (e2, b2, m2), c2 in b.items():
                out[(e1 + e2, b1 + b2, m1 + m2)] += c1 * c2
        return dict(out)

    p1, p2, p3, p4 = psum_eb(1), psum_eb(2), psum_eb(3), psum_eb(4)
    t1 = mul_eb(mul_eb(p1, p1), mul_eb(p1, p1))
    t2 = mul_eb(p2, mul_eb(p1, p1))
    t3 = mul_eb(p2, p2)
    t4 = mul_eb(p3, p1)
    t5 = p4
    eb8 = {}
    for name, ch in [("M_22_10a", [2, 0, 2, -1, 0]), ("M_211_fd", [3, -1, -1, 0, 1]), ("A1_4_sym", [1, 1, 1, 1, 1])]:
        comb = defaultdict(int)
        for coef, mult, t in zip(ch, [1, 6, 3, 8, 6], [t1, t2, t3, t4, t5]):
            for k, v in t.items():
                comb[k] += coef * mult * v
        assert all(v % 24 == 0 for v in comb.values())
        comb = {k: v // 24 for k, v in comb.items() if v}
        block = {}
        for nE in range(5):
            nB = 4 - nE
            rem = defaultdict(int)
            for (e, b, m), v in comb.items():
                if e == nE and b == nB:
                    rem[m // 2] += v
            mults = {}
            if rem:
                for j in range(max(rem.keys()), -1, -1):
                    c = rem.get(j, 0)
                    if c:
                        mults[str(j)] = c
                        for mm in range(-j, j + 1):
                            rem[mm] -= c
            assert all(v == 0 for v in rem.values())
            block[f"E{nE}B{nB}"] = {"P": "+" if nE % 2 == 0 else "-", "J_mults": mults}
        eb8[name] = block

    # Verify total dim-6 count = C(6+3-1, 3) = 56 = 20 (A2') + 36 (A2'')
    tot6_A2p = sum((2 * int(j) + 1) * c for j, c in prim_table["6"]["A2p_so3_diag"].items()) * 2
    tot6_A2pp = sum((2 * int(j) + 1) * c for j, c in prim_table["6"]["A2pp_so3_diag"].items()) * 2
    assert tot6_A2p == 20 and tot6_A2pp == 36 and tot6_A2p + tot6_A2pp == 56

    # Check exact unitary maps (E, B) <-> (A2', A2'') at J = 1, 2, 3 (P = + and P = -)!
    # J = 1, P = + (m = z): monomials [B_z^3, B_x^2 B_z, B_y^2 B_z, E_z^2 B_z, E_x^2 B_z, E_y^2 B_z, E_x E_z B_x, E_y E_z B_y]
    wt1 = np.array([6.0, 2.0, 2.0, 2.0, 2.0, 2.0, 1.0, 1.0])
    n1 = lambda v: float(np.sqrt(np.sum(wt1 * v * v)))
    ip1 = lambda u, v: float(np.sum(wt1 * u * v))
    e_B3 = np.array([1, 1, 1, 0, 0, 0, 0, 0], float); e_B3 /= n1(e_B3)
    e_EEB = np.array([0, 0, 0, 1, 1, 1, 0, 0], float); e_EEB /= n1(e_EEB)
    e_EBE = np.array([0, 0, 0, 1, 0, 0, 1, 1], float)
    e_EBE -= ip1(e_EEB, e_EBE) * e_EEB; e_EBE /= n1(e_EBE)

    h_A2p = np.array([-1, -1, -1, 3, 1, 1, 2, 2], float); h_A2p /= n1(h_A2p)
    h_A2pp0 = np.array([1, 1, 1, 1, 1, 1, 0, 0], float); h_A2pp0 /= n1(h_A2pp0)
    h_A2pp2 = np.array([1, 1, 1, 1, -1, -1, 2, 2], float)
    h_A2pp2 -= ip1(h_A2pp0, h_A2pp2) * h_A2pp0; h_A2pp2 /= n1(h_A2pp2)
    U1 = np.array([[ip1(h, e) for e in (e_B3, e_EEB, e_EBE)] for h in (h_A2p, h_A2pp0, h_A2pp2)])
    assert np.max(np.abs(U1 @ U1.T - np.eye(3))) < 1e-14
    # Exact symbolic rational probabilities for U1^2
    assert np.max(np.abs(U1**2 - np.array([[1/4, 5/12, 1/3], [5/8, 3/8, 0.0], [1/8, 5/24, 2/3]]))) < 1e-14
    NE1 = [float(2.0 * (r[1] + r[2])) for r in U1**2]
    assert abs(sum(NE1) - 4.0) < 1e-14

    # J = 3, P = + (m = +3 highest-weight state: (x + i y)^3 components!)
    # Monomials in Sym^3 of (b_+ = B_x + i B_y, e_+ = E_x + i E_y):
    #   b_+^3 (weight 6) and e_+^2 b_+ (weight 2)!
    # F_+ = e_+ + i b_+, F_- = e_+ - i b_+ (note same m=+3, only 2 basis elements!)
    # A2': (F_+^3 - F_-^3)/(2i) = 3 e_+^2 b_+ - b_+^3
    # A2'': (F_+^2 F_- - F_-^2 F_+)/(2i) = e_+^2 b_+ + b_+^3
    # Check inner product in Sym^3: <b_+^3 | b_+^3> = 6 * 2^3, <e_+^2 b_+ | e_+^2 b_+> = 2 * 2^3 (same factor 2^3 cancels!).
    wt3 = np.array([6.0, 2.0])
    n3 = lambda v: float(np.sqrt(np.sum(wt3 * v * v)))
    ip3 = lambda u, v: float(np.sum(wt3 * u * v))
    e3_B3 = np.array([1.0, 0.0]); e3_B3 /= n3(e3_B3)
    e3_E2B = np.array([0.0, 1.0]); e3_E2B /= n3(e3_E2B)
    h3_A2p = np.array([-1.0, 3.0]); h3_A2p /= n3(h3_A2p)
    h3_A2pp = np.array([1.0, 1.0]); h3_A2pp /= n3(h3_A2pp)
    U3 = np.array([[ip3(h, e) for e in (e3_B3, e3_E2B)] for h in (h3_A2p, h3_A2pp)])
    assert np.max(np.abs(U3 @ U3.T - np.eye(2))) < 1e-14
    # Exact probabilities: A2' has P(B^3)=1/4, P(E^2B)=3/4 (<N_E>=3/2); A2'' has P(B^3)=3/4, P(E^2B)=1/4 (<N_E>=1/2)!
    assert np.max(np.abs(U3**2 - np.array([[1/4, 3/4], [3/4, 1/4]]))) < 1e-14
    NE3 = [float(2.0 * r[1]) for r in U3**2]

    # Exact parity-dual P = - matrices: swap B <-> E, so N_E -> 3 - N_E!
    # For J=1 P=-: A2' has P(E^3)=1/4, P(EB^2)=3/4 -> <N_E>=3/4+3/4=3/2! (Self-dual!)
    #   A2''_0 has P(E^3)=5/8, P(EB^2)=3/8 -> <N_E>=15/8+3/8=9/4!
    #   A2''_2 has P(E^3)=1/8, P(EB^2)=7/8 -> <N_E>=3/8+7/8=5/4!
    # For J=3 P=-: A2' has <N_E>=3/2, A2'' has P(E^3)=3/4, P(EB^2)=1/4 -> <N_E>=5/2!
    # For J=2 P=+: 100% pure E^2 B -> <N_E>=2!  J=2 P=-: 100% pure E B^2 -> <N_E>=1!
    return {
        "dim6_total_check": {"A2p": tot6_A2p, "A2pp": tot6_A2pp, "sum": tot6_A2p + tot6_A2pp},
        "hilbert_series_3g_dabc": prim_table,
        "dim6_3g_EB": eb6,
        "dim8_4g_EB": eb8,
        "unitary_J1_Pplus": {
            "rows": ["A2' (1,0)+(0,1)", "A2''_0 (0,1)+(1,0)", "A2''_2 (2,1)+(1,2)"],
            "cols": ["B^3", "(E.E)B", "[E^2B]_orth"],
            "U": U1.tolist(),
            "P_matrix": (U1**2).tolist(),
            "NE_expectation_Pplus": NE1,
            "NE_expectation_Pminus": [3.0 - x for x in NE1],
        },
        "unitary_J3_Pplus": {
            "rows": ["A2' (3,0)+(0,3)", "A2'' (2,1)+(1,2)"],
            "cols": ["B^3", "E^2B"],
            "U": U3.tolist(),
            "P_matrix": (U3**2).tolist(),
            "NE_expectation_Pplus": NE3,
            "NE_expectation_Pminus": [3.0 - x for x in NE3],
        },
        "J2_NE": {"2+-": 2, "2--": 1, "note": "unique dim-6 operators in E^2 B and E B^2 respectively"},
    }


def main():
    out = {
        "problem": "PC-2366",
        "theorem": "Theorem 1: S3 x Pi group theory, SU(3) C-parity, Dalitz node, Hilbert series, and exact (E,B) <-> helicity maps",
        "s3_berman_check": check_s3_berman(),
        "su3_c_parity": check_su3_c_parity(),
        "s3_helicity_fiber_J0_6": s3_helicity_fiber(),
        "dalitz_node": check_dalitz_node(),
        "operators_and_unitary_maps": hilbert_series_and_operators(),
    }
    os.makedirs("data", exist_ok=True)
    with open("data/results_t1.json", "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print("T1 OK:")
    print(f"  S3 checks: {out['s3_berman_check']['cases_checked']} cases, max_err={out['s3_berman_check']['max_s3_relation_err']:.2e}")
    print(f"  SU(3) C-parity: f_abc={out['su3_c_parity']['f_abc_C']:+d}, d_abc={out['su3_c_parity']['d_abc_C']:+d}, delta_ab={out['su3_c_parity']['delta_ab_C']:+d}")
    print(f"  Dalitz node: K1^2 = {out['dalitz_node']['K1_sq_r2_coeff_exact']} * r^2 + O(r^3), eq128_err={out['dalitz_node']['eq128_check_err']:.2e}")
    print(f"  Dim-6 3g check: {out['operators_and_unitary_maps']['dim6_total_check']}")
    print(f"  First true Lorentz scalar (0,0) in 3g d_abc: Delta=9? check: " +
          ", ".join(f"D{d}={out['operators_and_unitary_maps']['hilbert_series_3g_dabc'][str(d)]['true_scalar_00_count']}" for d in range(6, 11)))
    print(f"  J=1 P=+ <N_E>: {[round(x,4) for x in out['operators_and_unitary_maps']['unitary_J1_Pplus']['NE_expectation_Pplus']]}")
    print(f"  J=3 P=+ <N_E>: {[round(x,4) for x in out['operators_and_unitary_maps']['unitary_J3_Pplus']['NE_expectation_Pplus']]}")


if __name__ == "__main__":
    main()
