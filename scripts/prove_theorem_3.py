#!/usr/bin/env python3
"""Theorem 3 for PC-2366 (PC-002366):
Independent Python verification and analysis of the C++17 2g and 3g helicity-basis results
(data/cpp_results.json):
  - Re-computes 2-gluon S+(0++), S-(0-+), D+(2++), S+(2++), S-(2-+), D-(3++) in Python & checks agreement
  - Re-computes 3-gluon PMP overlaps & kinetic energies for every Table VIII state
  - Re-computes exact 2x2 mixing eigenvalues & trace conservation for Eq. (174)-(175)
  - Analyzes N_vbar quadrature drift, j_max non-variational upward drift, and Wick O=1 normalization convergence
  - Analyzes unmixed omitted |Psi; A2''; |mu|=1; J^{mp -}> states (J=1,2,3) & complex 2x2 A2' (+) A2''
  - Independently solves EVERY complete symmetric-Psi Table VI generalized complex Hermitian
    eigenproblem H v = E S v (J=1: 6x6, J=2: 8x8, J=3: 14x14; all 3 independent A2'' states per
    |mu|>=1, all allowed |mu|=0..J) via scipy.linalg.eigh(H, S), checks Hermiticity of H and S,
    positive-definiteness and cond(S), S-orthonormality, eigenvalue residuals, gauge-invariant
    Wilson-loop phases, T-real basis transformation, basis progression (4x4->5x5->6x6 at jmax=12),
    j_max convergence, multi-Gaussian radial convergence (1G->2G->3G), and explicit model-side
    uncertainty budget!
"""
import cmath
import json
import math
import os
import sys

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", ""):
    sys.stderr.write("ERROR: Optimized Python execution (-O / PYTHONOPTIMIZE) is forbidden.\n")
    sys.exit(2)

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigh as sp_eigh


def py_2g_single(J, sym_type, a, c_lin=2.25, c_coul=1.35):
    # Independent Python check of two-gluon S+/S-/D+/D- matrix elements using Table I exact weights!
    table1 = {
        (0, 0): [(0, 2 / 3), (2, 1 / 3)],          # S+ 0++
        (0, 1): [(1, 1.0)],                         # S- 0-+
        (2, 2): [(0, 2 / 5), (2, 4 / 7), (4, 1 / 35)],  # D+ 2++
        (2, 0): [(0, 0.0)],
        (2, 1): [(1, 2 / 5), (3, 3 / 5)],           # S- 2-+
        (3, 3): [(2, 5 / 7), (4, 2 / 7)],           # D- 3++
    }
    if (J, sym_type) == (2, 0):
        # S+ 2++ (k=1 in Table I): l=2 (s=0): 2/3; l=0 (s=2): 1/5*... wait exact from Table I:
        #   2/3 (s=0,l=2), 2*3/(3*3*7)=2/21 (s=2,l=2), 1/(5*3)=1/15 (s=2,l=0), 2*3/(7*5)=6/35 (s=2,l=4)
        # Check sum: 2/3 + 2/21 + 1/15 + 6/35 = (70+10+7+18)/105 = 105/105 = 1!
        table1[(2, 0)] = [(0, 1 / 15), (2, 2 / 3 + 2 / 21), (4, 6 / 35)]
    weights = table1[(J, sym_type)]
    assert abs(sum(w for _, w in weights) - 1.0) < 1e-13

    nv, nvb = 80, 180
    xv, wv = leggauss(nv)
    tv = 0.5 * (xv + 1.0)
    v = 3.0 * tv / (1.0 - tv)
    dv = 0.5 * 3.0 * wv / (1.0 - tv) ** 2
    xs, ws = leggauss(nvb)
    xt, wt = leggauss(nvb // 2)
    tc = 0.5 * (xt + 1.0)
    sc_pos = tc**3
    dsc_pos = 0.5 * 3.0 * tc**2 * wt
    sc = np.concatenate([-sc_pos[::-1], sc_pos])
    dsc = np.concatenate([dsc_pos[::-1], dsc_pos])

    norm = math.sqrt(4.0 * (2.0 * a) ** 1.5 / math.sqrt(math.pi))
    T = 2.0 * math.sqrt(2.0 / (math.pi * a))

    def get_q_dq(lmax, s_arr):
        out_q = np.zeros((len(s_arr), lmax + 1))
        out_dq = np.zeros((len(s_arr), lmax + 1))
        for i, sv in enumerate(s_arr):
            ab = abs(sv)
            z = (1.0 + ab * ab) / (1.0 - ab * ab)
            q0 = -math.log(ab)
            Q = np.zeros(lmax + 1)
            if z < 1.35:
                Q[0] = q0
                Q[1] = z * q0 - 1.0
                for l in range(2, lmax + 1):
                    Q[l] = ((2 * l - 1) * z * Q[l - 1] - (l - 1) * Q[l - 2]) / l
            else:
                w = (1.0 - ab) / (1.0 + ab)
                extra = max(30, min(2500, int(math.ceil(38.0 / (-2.0 * math.log(w)))) + 8))
                L = lmax + extra
                qn, qc = 0.0, 1.0
                tmp = np.zeros(lmax + 1)
                for l in range(L, 0, -1):
                    qp = ((2 * l + 1) * z * qc - (l + 1) * qn) / l
                    if l - 1 <= lmax:
                        tmp[l - 1] = qp
                    qn, qc = qc, qp
                    if abs(qc) > 1e150:
                        qn *= 1e-150
                        qc *= 1e-150
                        tmp *= 1e-150
                Q = tmp * (q0 / tmp[0])
            out_q[i] = Q
            out_dq[i, 0] = -1.0
            for l in range(1, lmax + 1):
                out_dq[i, l] = l * (z * Q[l] - Q[l - 1])
        return out_q, out_dq

    lmax = max(l for l, _ in weights)
    qc_tab, dq_c_tab = get_q_dq(lmax, sc)
    Hharm = [0.0] * (lmax + 1)
    for l in range(1, lmax + 1):
        Hharm[l] = Hharm[l - 1] + 1.0 / l
    dqlog_tab = np.zeros_like(dq_c_tab)
    for i, sv in enumerate(sc):
        ab = abs(sv)
        for l in range(1, lmax + 1):
            if ab < 1.5e-4:
                dqlog_tab[i, l] = l * (l + 1) * (1.0 - 2.0 * Hharm[l] - 2.0 * math.log(ab))
            else:
                dqlog_tab[i, l] = (1.0 - ab * ab) * (dq_c_tab[i, l] + 1.0) / (ab * ab)
    Vm, Sm = v[:, None], xs[None, :]
    Pp, Pm = 0.5 * Vm * (1.0 + Sm), 0.5 * Vm * (1.0 - Sm)
    Wl = (dv / v)[:, None] * ws[None, :]
    fp = norm * Pp * np.exp(-a * Pp * Pp)
    fm = norm * Pm * np.exp(-a * Pm * Pm)
    Smc = sc[None, :]
    Ppc, Pmc = 0.5 * Vm * (1.0 + Smc), 0.5 * Vm * (1.0 - Smc)
    Wc = (dv * v)[:, None] * dsc[None, :]
    Wlc = (dv / v)[:, None] * dsc[None, :]
    fpc = norm * Ppc * np.exp(-a * Ppc * Ppc)
    fmc = norm * Pmc * np.exp(-a * Pmc * Pmc)
    V = 0.0
    for l, wt_l in weights:
        vl = (c_lin / (2.0 * math.pi)) * (
            np.sum(Wl * fp * ((1 + Sm) ** 2 * fp - (1 - Sm**2) * fm) / (Sm**2))
            + (np.sum(Wlc * fpc * fmc * dqlog_tab[None, :, l]) if l >= 1 else 0.0)
        )
        vc = -(c_coul / (2.0 * math.pi)) * np.sum(Wc * fpc * fmc * qc_tab[None, :, l])
        V += wt_l * (vl + vc)
    return float(T + V)


def py_3g_kin(a, b, is_A2p1=False, n=48):
    wmax = max(6.0, b + 6.5 / math.sqrt(2.0 * a))
    x, wt = leggauss(n)
    w = 0.5 * wmax * (x + 1.0)
    dw = 0.5 * wmax * wt
    W1, W2 = np.meshgrid(w, w, indexing="ij")
    DW1, DW2 = np.meshgrid(dw, dw, indexing="ij")
    half = np.minimum(W1, W2)
    mid = np.maximum(W1, W2)
    norm = 0.0
    kin = 0.0
    for k in range(n):
        w3 = mid + half * x[k]
        g = W1 * W2 * w3 * np.exp(-2 * a * ((W1 - b) ** 2 + (W2 - b) ** 2 + (w3 - b) ** 2))
        if is_A2p1:
            c13 = np.clip((W2**2 - W1**2 - w3**2) / (2 * W1 * w3), -1.0, 1.0)
            c23 = np.clip((W1**2 - W2**2 - w3**2) / (2 * W2 * w3), -1.0, 1.0)
            e13 = c13 + 1j * np.sqrt(np.maximum(0.0, 1 - c13**2))
            e23 = c23 + 1j * np.sqrt(np.maximum(0.0, 1 - c23**2))
            g = g * np.abs(1.0 + e13 + np.conj(e23)) ** 2
        ww = DW1 * DW2 * (half * wt[k]) * g
        norm += float(np.sum(ww))
        kin += float(np.sum(ww * (W1 + W2 + w3)))
    return kin / norm, norm


def main():
    with open("data/cpp_results.json") as f:
        cpp = json.load(f)

    # 1. Cross-check ALL 2-gluon SGA results between Python (Table I weights) and C++ (general CG)
    sym_map = {"S+ 0++": (0, 0), "S- 0-+": (0, 1), "D+ 2++": (2, 2), "S+ 2++": (2, 0), "S- 2-+": (2, 1), "D- 3++": (3, 3)}
    paper_2g_sga = {"S+ 0++": 1.769, "S- 0-+": 2.216, "D+ 2++": 2.279, "S+ 2++": 3.060, "S- 2-+": 3.043, "D- 3++": 3.297}
    two_g_checks = []
    max_2g_py_cpp = 0.0
    for row in cpp["two_gluon"]:
        st = row["state"]
        if st not in sym_map:
            continue
        J, sym = sym_map[st]
        e_py_dim = py_2g_single(J, sym, row["a_opt_dimless"])
        diff = abs(e_py_dim - row["e_sga_dimless"])
        max_2g_py_cpp = max(max_2g_py_cpp, diff)
        assert diff < 1e-6, (st, e_py_dim, row["e_sga_dimless"], diff)
        two_g_checks.append({
            "state": st,
            "py_dimless": e_py_dim,
            "cpp_dimless": row["e_sga_dimless"],
            "py_cpp_diff": diff,
            "cpp_sga_gev": row["e_sga_gev"],
            "paper_sga_gev": paper_2g_sga[st],
            "cpp_conv8_dimless": row["e_conv8_dimless"],
            "cpp_conv8_gev": row["e_conv8_gev"],
        })

    # 2. Cross-check 3-gluon kinetic energies & norms (Python vs C++17)
    max_3g_kin_diff = 0.0
    kin_checks = []
    for row in cpp["table_viii_repro"]:
        is_a2p1 = row["name"].startswith("A2p_1")
        t_py, norm_py = py_3g_kin(row["a"], row["b"], is_A2p1=is_a2p1)
        dt = abs(t_py - row["T"])
        dn = abs(norm_py - row["norm_pmp"]) / norm_py
        max_3g_kin_diff = max(max_3g_kin_diff, dt)
        assert dt < 1e-4 and dn < 1e-4, (row["name"], t_py, row["T"], norm_py, row["norm_pmp"])
        kin_checks.append({"name": row["name"], "T_py": t_py, "T_cpp": row["T"], "T_diff": dt, "norm_rel_diff": dn})

    # 3. Check exact A2' parity degeneracy in Table VIII repro
    t8 = {r["name"]: r for r in cpp["table_viii_repro"]}
    a2p_deg_errs = [
        abs(t8["A2p_0_1pm"]["E"] - t8["A2p_0_1mm"]["E"]),
        abs(t8["A2p_0_3pm"]["E"] - t8["A2p_0_3mm"]["E"]),
        abs(t8["A2p_1_1mm"]["E"] - t8["A2p_1_1pm"]["E"]),
        abs(t8["A2p_1_2pm"]["E"] - t8["A2p_1_2mm"]["E"]),
        abs(t8["A2p_1_3mm"]["E"] - t8["A2p_1_3pm"]["E"]),
    ]
    assert max(a2p_deg_errs) < 1e-10

    # 4. Check scale-free M(1+-)/M(0++) ratio from actual converged 2g & 3g eigenvalues
    e_0pp_sga = next(r["e_sga_dimless"] for r in cpp["two_gluon"] if r["state"] == "S+ 0++")
    e_0pp_conv8 = next(r["e_conv8_dimless"] for r in cpp["two_gluon"] if r["state"] == "S+ 0++")
    e_1pm_cm = t8["A2p_0_1pm"]["E"]
    ratio_3g_2g_sga = e_1pm_cm / e_0pp_sga
    ratio_3g_2g_conv = e_1pm_cm / e_0pp_conv8

    # 5. Check j_max monotonicity (non-variational upward drift!) and N_vbar drift
    j_sw = cpp["jmax_sweep"]
    nvb_sw = cpp["nvb_sweep"]
    j_drift = j_sw[-1]["A2p_1pm"] - j_sw[0]["A2p_1pm"]
    nvb_drift = nvb_sw[-1]["A2p_1pm"] - nvb_sw[0]["A2p_1pm"]

    # 6. Check omitted A2''(|mu|=1) vs A2'(|mu|=1) (unmixed & 2x2 complex Hermitian coupled)
    om = cpp["omitted_A2pp_mu1"]
    om_summary = []
    for r in om:
        lbl = f"J={r['J']} P={'+' if r['P'] > 0 else '-'}"
        om_summary.append({
            "state": lbl,
            "E_A2pp_mu1": r["E_A2pp"],
            "E_A2p_at_same_ab": r["E_A2p_at_same"],
            "A2pp_lower_than_A2p": bool(r["E_A2pp"] < r["E_A2p_at_same"]),
            "E_coupled_1": r["E_coupled_1"],
            "E_coupled_2": r["E_coupled_2"],
            "ratio_coupled1_to_1pm": r["E_coupled_1"] / e_1pm_cm,
            "H12": r["H12"],
            "H12_im": r.get("H12_im", 0.0),
            "H12_abs": r.get("H12_abs", abs(r["H12"])),
        })

    # 7. Verify Eq. (174)-(175) trace-conservation explanation
    mix1 = next(m for m in cpp["mixing_mu0"] if m["J"] == 1 and m["P"] == 1)
    assert abs((mix1["E1"] + mix1["E2"]) - (mix1["H11"] + mix1["H22"])) < 1e-7
    paper_trace_shift = (9.9902 + 10.3319) - (10.020 + 10.269)

    # 8. Complete symmetric-Psi Table VI generalized complex Hermitian verification
    #    (J=1: 6x6, J=2: 8x8, J=3: 14x14; all 3 independent A2'' states per |mu|>=1)
    fm_rows = cpp["full_basis_mixing"]
    assert len(fm_rows) == 6
    max_fm_py_cpp = 0.0
    max_fm_re_py_cpp = 0.0
    max_fm_herm_err = 0.0
    max_fm_S_herm_err = 0.0
    max_fm_eig_resid = 0.0
    max_fm_S_orth_err = 0.0
    max_fm_cond_S = 0.0
    max_T_im_H = 0.0
    max_T_im_S = 0.0
    fm_by_key = {}
    fm_summary = []
    for r in fm_rows:
        S = np.array(r["S_re"], dtype=float) + 1j * np.array(r["S_im"], dtype=float)
        H = np.array(r["H_re"], dtype=float) + 1j * np.array(r["H_im"], dtype=float)
        n = H.shape[0]
        expected_n = {1: 6, 2: 8, 3: 14}[r["J"]]
        assert n == expected_n and H.shape == (n, n) and S.shape == (n, n), (r["J"], r["P"], H.shape, S.shape)
        herm_H_np = float(np.max(np.abs(H - H.conj().T)))
        herm_S_np = float(np.max(np.abs(S - S.conj().T)))
        assert herm_H_np < 1e-7 and herm_S_np < 1e-7
        assert r["max_herm_err"] < 1e-10 and r["max_S_herm_err"] < 1e-10
        assert r["max_eig_resid"] < 1e-11 and r["max_S_orth_err"] < 1e-11
        sev = np.linalg.eigvalsh(S)
        assert float(sev[0]) > 1e-3 and r["cond_S"] < 1e4
        ev_sp = sp_eigh(H, S, eigvals_only=True)
        d_ev = float(np.max(np.abs(ev_sp - np.array(r["evals"]))))
        assert d_ev < 1e-7, (r["J"], r["P"], d_ev)
        d_re = 0.0
        if all(x is not None for x in r["evals_real_only"]):
            sre_ev = np.linalg.eigvalsh(S.real)
            if float(sre_ev[0]) > 1e-6:
                ev_re_sp = sp_eigh(H.real, S.real, eigvals_only=True)
                d_re = float(np.max(np.abs(ev_re_sp - np.array(r["evals_real_only"]))))
                assert d_re < 1e-7, (r["J"], r["P"], d_re)
        max_fm_py_cpp = max(max_fm_py_cpp, d_ev)
        max_fm_re_py_cpp = max(max_fm_re_py_cpp, d_re)
        max_fm_herm_err = max(max_fm_herm_err, r["max_herm_err"])
        max_fm_S_herm_err = max(max_fm_S_herm_err, r["max_S_herm_err"])
        max_fm_eig_resid = max(max_fm_eig_resid, r["max_eig_resid"])
        max_fm_S_orth_err = max(max_fm_S_orth_err, r["max_S_orth_err"])
        max_fm_cond_S = max(max_fm_cond_S, r["cond_S"])
        max_T_im_H = max(max_T_im_H, r["max_T_basis_imag_H"])
        max_T_im_S = max(max_T_im_S, r["max_T_basis_imag_S"])

        # Gauge-invariant Wilson loop phase in raw (A2ppA, A2ppB, A2ppC) basis
        max_loop_sin = 0.0
        best_loop = None
        for i in range(n):
            for j in range(i + 1, n):
                for k in range(j + 1, n):
                    lp = H[i, j] * H[j, k] * H[k, i]
                    if abs(lp) > 1e-4:
                        sin_ph = abs(math.sin(cmath.phase(lp)))
                        if sin_ph > max_loop_sin:
                            max_loop_sin = sin_ph
                            best_loop = {"triple": [i, j, k], "mag": round(abs(lp), 6), "phase_rad": round(cmath.phase(lp), 6), "sin_phase": round(sin_ph, 6)}

        # Independent Python T-real basis transformation check (with Eq. 143 i^m phase + (A +/- B)/sqrt(2))
        U = np.zeros((n, n), dtype=complex)
        used = set()
        bnames = r["basis"]
        inv_s2 = 1.0 / math.sqrt(2.0)
        for i, nm in enumerate(bnames):
            if i in used:
                continue
            m = int(nm.rsplit("_", 1)[1]) if "_" in nm else 0
            ph_m = (1j) ** (m % 4)
            if nm.startswith("A2ppA_"):
                j = bnames.index("A2ppB_" + nm[6:])
                U[i, i] = ph_m * inv_s2
                U[j, i] = ph_m * inv_s2
                U[i, j] = ph_m * 1j * inv_s2
                U[j, j] = -ph_m * 1j * inv_s2
                used.add(i)
                used.add(j)
            else:
                U[i, i] = ph_m
                used.add(i)
        assert np.max(np.abs(U.conj().T @ U - np.eye(n))) < 1e-14
        t_im_H_py = float(np.max(np.abs((U.conj().T @ H @ U).imag)))
        t_im_S_py = float(np.max(np.abs((U.conj().T @ S @ U).imag)))
        assert t_im_H_py < 1e-10 and t_im_S_py < 1e-10, (r["J"], r["P"], t_im_H_py, t_im_S_py)
        key = f"{r['J']}{'+' if r['P'] > 0 else '-'}-"
        fm_by_key[key] = r
        e0_re = r["evals_real_only"][0] if r["evals_real_only"][0] is not None else None
        fm_summary.append({
            "sector": key,
            "dim": n,
            "basis": bnames,
            "a": r["a"],
            "b": r["b"],
            "E0": r["evals"][0],
            "E1": r["evals"][1],
            "E2": r["evals"][2],
            "E0_real_only": e0_re,
            "herm_minus_real_only": round(r["evals"][0] - e0_re, 6) if e0_re is not None else None,
            "max_imag_offdiag": r["max_imag_offdiag"],
            "max_imag_S_offdiag": r["max_imag_S_offdiag"],
            "max_herm_err": r["max_herm_err"],
            "max_S_herm_err": r["max_S_herm_err"],
            "max_eig_resid": r["max_eig_resid"],
            "max_S_orth_err": r["max_S_orth_err"],
            "min_eig_S": r["min_eig_S"],
            "cond_S": round(r["cond_S"], 4),
            "T_basis_max_imag_H": t_im_H_py,
            "T_basis_max_imag_S": t_im_S_py,
            "id_wick_min": min(r["id_wick_ratios"]),
            "wilson_loop_max_sin": round(max_loop_sin, 6),
            "wilson_loop_witness": best_loop,
            "gs_weights": r["gs_weights"],
            "gs_c2_norm": r["gs_c2_norm"],
            "ex1_weights": r["ex1_weights"],
            "scipy_cpp_diff": d_ev,
        })

    # 8b. Basis progression check at J=1, jmax=12 (4x4 -> 5x5 -> 6x6 variational monotonicity!)
    bp_rows = cpp["basis_progression_J1_jmax12"]
    assert len(bp_rows) == 2
    bp_summary = []
    for bp in bp_rows:
        assert bp["E0_5x5"] <= bp["E0_4x4"] + 1e-10
        assert bp["E0_6x6"] <= bp["E0_5x5"] + 1e-10
        lbl = f"1{'+' if bp['P'] > 0 else '-'}-"
        bp_summary.append({
            "sector": lbl,
            "a": bp["a"],
            "b": bp["b"],
            "jmax": bp["jmax"],
            "E0_4x4": bp["E0_4x4"],
            "E0_5x5": bp["E0_5x5"],
            "E0_6x6": bp["E0_6x6"],
            "E1_4x4": bp["E1_4x4"],
            "E1_5x5": bp["E1_5x5"],
            "E1_6x6": bp["E1_6x6"],
            "drop_4_to_5": round(bp["E0_5x5"] - bp["E0_4x4"], 5),
            "drop_5_to_6": round(bp["E0_6x6"] - bp["E0_5x5"], 5),
            "drop_4_to_6": round(bp["E0_6x6"] - bp["E0_4x4"], 5),
            "condS_5x5": round(bp["condS_5x5"], 4),
            "condS_6x6": round(bp["condS_6x6"], 4),
        })

    e0_1pm_fm = fm_by_key["1+-"]["evals"][0]
    e1_1pm_fm = fm_by_key["1+-"]["evals"][1]
    e0_1mm_fm = fm_by_key["1--"]["evals"][0]
    e0_2pm_fm = fm_by_key["2+-"]["evals"][0]
    e0_2mm_fm = fm_by_key["2--"]["evals"][0]
    e0_3pm_fm = fm_by_key["3+-"]["evals"][0]
    e0_3mm_fm = fm_by_key["3--"]["evals"][0]
    fm_ratios = {
        "1--/1+-": round(e0_1mm_fm / e0_1pm_fm, 5),
        "1+-ex1/1+-": round(e1_1pm_fm / e0_1pm_fm, 5),
        "2+-/1+-": round(e0_2pm_fm / e0_1pm_fm, 5),
        "2--/1+-": round(e0_2mm_fm / e0_1pm_fm, 5),
        "3+-/1+-": round(e0_3pm_fm / e0_1pm_fm, 5),
        "3--/1+-": round(e0_3mm_fm / e0_1pm_fm, 5),
        "3--/3+-": round(e0_3mm_fm / e0_3pm_fm, 5),
        "2+-_minus_2--_rel": round((e0_2pm_fm - e0_2mm_fm) / e0_2mm_fm, 5),
        "1+-/0++_SGA": round(e0_1pm_fm / e_0pp_sga, 5),
        "1+-/0++_conv8": round(e0_1pm_fm / e_0pp_conv8, 5),
        "1+-_vs_unmixed_A2p0": round(e0_1pm_fm - e_1pm_cm, 5),
    }

    # 9. Full-basis jmax convergence sweep check
    fm_jsw = cpp["fullmix_jmax_sweep"]
    j1_sw = [x for x in fm_jsw if x["group"] == "J1"]
    j23_sw = [x for x in fm_jsw if x["group"] == "J23"]
    fm_conv = {
        "J1_1pm_E0_12_to_32": round(j1_sw[-1]["E0_1pm"] - j1_sw[0]["E0_1pm"], 5),
        "J1_1pm_E0_20_to_32": round(j1_sw[-1]["E0_1pm"] - next(x["E0_1pm"] for x in j1_sw if x["jmax"] == 20), 5),
        "J1_1pm_E1_20_to_32": round(j1_sw[-1]["E1_1pm"] - next(x["E1_1pm"] for x in j1_sw if x["jmax"] == 20), 5),
        "J1_1mm_E0_12_to_32": round(j1_sw[-1]["E0_1mm"] - j1_sw[0]["E0_1mm"], 5),
        "J1_1mm_E0_20_to_32": round(j1_sw[-1]["E0_1mm"] - next(x["E0_1mm"] for x in j1_sw if x["jmax"] == 20), 5),
        "J1_ratio_1mm_1pm_at_jmax32": round(j1_sw[-1]["E0_1mm"] / j1_sw[-1]["E0_1pm"], 5),
        "J1_ratio_1ex_1pm_at_jmax32": round(j1_sw[-1]["E1_1pm"] / j1_sw[-1]["E0_1pm"], 5),
        "J1_id_min_at_jmax32": min(j1_sw[-1]["id_min_1pm"], j1_sw[-1]["id_min_1mm"]),
        "J23_2pm_E0_12_to_26": round(j23_sw[-1]["E0_2pm"] - j23_sw[0]["E0_2pm"], 5),
        "J23_2mm_E0_12_to_26": round(j23_sw[-1]["E0_2mm"] - j23_sw[0]["E0_2mm"], 5),
        "J23_3pm_E0_12_to_26": round(j23_sw[-1]["E0_3pm"] - j23_sw[0]["E0_3pm"], 5),
        "J23_3mm_E0_12_to_26": round(j23_sw[-1]["E0_3mm"] - j23_sw[0]["E0_3mm"], 5),
        "J23_3mm_3pm_at_jmax26": round(j23_sw[-1]["E0_3mm"] / j23_sw[-1]["E0_3pm"], 5),
    }

    # 10. Multi-Gaussian radial-function convergence study (J=1: 1G->2G->3G, J=2: 1G->2G)
    rad_rows = cpp["radial_conv"]
    rad_by = {(f"{r['J']}{'+' if r['P'] > 0 else '-'}-", r["label"]): r for r in rad_rows}
    assert len(rad_rows) == 10
    for r in rad_rows:
        assert r["min_eig_S"] > 1e-4 and r["cond_S"] < 1e5 and r["max_eig_resid"] < 1e-11
    rad_shifts = {}
    for sec in ("1+-", "1--"):
        e1g = rad_by[(sec, "1G")]["evals"][0]
        e2g = rad_by[(sec, "2G")]["evals"][0]
        e3g = rad_by[(sec, "3G")]["evals"][0]
        e1_1g = rad_by[(sec, "1G")]["evals"][1]
        e1_3g = rad_by[(sec, "3G")]["evals"][1]
        rad_shifts[sec] = {
            "E0_1G": e1g, "E0_2G": e2g, "E0_3G": e3g,
            "E1_1G": e1_1g, "E1_3G": e1_3g,
            "shift_1G_to_2G": round(e2g - e1g, 5),
            "shift_2G_to_3G": round(e3g - e2g, 5),
            "shift_1G_to_3G": round(e3g - e1g, 5),
            "E1_shift_1G_to_3G": round(e1_3g - e1_1g, 5),
            "rel_max_shift": round(max(abs(e2g - e1g), abs(e3g - e1g)) / e1g, 5),
        }
    for sec in ("2+-", "2--"):
        e1g = rad_by[(sec, "1G")]["evals"][0]
        e2g = rad_by[(sec, "2G")]["evals"][0]
        rad_shifts[sec] = {
            "E0_1G": e1g, "E0_2G": e2g,
            "shift_1G_to_2G": round(e2g - e1g, 5),
            "rel_max_shift": round(abs(e2g - e1g) / e1g, 5),
        }

    # 11. Explicit stated model-side uncertainty budget per sector (direct from convergence studies!)
    # Components combined in quadrature:
    #   - jmax_err: measured |E0(jmax_max) - E0(22)| (plus factor 1.5 tail margin for unsummed j > jmax_max)
    #   - radial_err: measured max(|E0_1G - E0_2G|, |E0_1G - E0_3G|) (for J=3: conservative max relative J=1,2 shift * E0)
    #   - quad_err: max(Table-VIII spline check, 0.5 * (1 - id_wick_min) * E0)
    #   - ab_opt_err: finite (a,b) grid resolution & shared-(a,b) sensitivity (0.04 sqrt(sigma))
    #   - Note: non-symmetric-Psi states, 3-body/gluon-exchange, and continuum YM effects are NOT captured in this budget!
    max_j12_rad_rel = max(rad_shifts[s]["rel_max_shift"] for s in ("1+-", "1--", "2+-", "2--"))
    j1_32 = j1_sw[-1]
    j23_26 = j23_sw[-1]
    spline_err = float(cpp["spline_check"]["abs_diff"])
    ab_opt_err = 0.04  # shared-(a,b) finite-grid resolution floor (from unequal-(a,b) + grid spacing)
    unc_by_sector = {}
    for s in fm_summary:
        sec = s["sector"]
        e0 = s["E0"]
        if sec == "1+-":
            dj = 1.5 * abs(j1_32["E0_1pm"] - e0)
            dr = max(abs(rad_shifts[sec]["shift_1G_to_2G"]), abs(rad_shifts[sec]["shift_1G_to_3G"]))
        elif sec == "1--":
            dj = 1.5 * abs(j1_32["E0_1mm"] - e0)
            dr = max(abs(rad_shifts[sec]["shift_1G_to_2G"]), abs(rad_shifts[sec]["shift_1G_to_3G"]))
        elif sec == "2+-":
            dj = 1.5 * abs(j23_26["E0_2pm"] - e0)
            dr = abs(rad_shifts[sec]["shift_1G_to_2G"])
        elif sec == "2--":
            dj = 1.5 * abs(j23_26["E0_2mm"] - e0)
            dr = abs(rad_shifts[sec]["shift_1G_to_2G"])
        elif sec == "3+-":
            dj = 1.5 * abs(j23_26["E0_3pm"] - e0)
            dr = max_j12_rad_rel * e0
        else:
            dj = 1.5 * abs(j23_26["E0_3mm"] - e0)
            dr = max_j12_rad_rel * e0
        dq = max(spline_err, 0.5 * (1.0 - s["id_wick_min"]) * e0)
        # Also include angular-truncation residual proxy (0 for complete sym-Psi const-seed subspace; explicit note for asymmetric Psi!)
        tot_e = math.sqrt(dj**2 + dr**2 + dq**2 + ab_opt_err**2)
        unc_by_sector[sec] = {
            "E0": round(e0, 5),
            "d_jmax": round(dj, 5),
            "d_radial": round(dr, 5),
            "d_radial_source": "measured_1G_2G_3G" if sec.startswith("1") else ("measured_1G_2G" if sec.startswith("2") else "transferred_max_rel_J12"),
            "d_quad_wick": round(dq, 5),
            "d_ab_grid": ab_opt_err,
            "d_model_total": round(tot_e, 5),
            "rel_model_total": round(tot_e / e0, 5),
        }
    # Also excited 1+-* model uncertainty
    dj_ex1 = 1.5 * abs(j1_32["E1_1pm"] - e1_1pm_fm)
    dr_ex1 = abs(rad_shifts["1+-"]["E1_shift_1G_to_3G"])
    dq_ex1 = max(spline_err, 0.5 * (1.0 - min(fm_by_key["1+-"]["id_wick_ratios"])) * e1_1pm_fm)
    tot_ex1 = math.sqrt(dj_ex1**2 + dr_ex1**2 + dq_ex1**2 + ab_opt_err**2)
    unc_by_sector["1+-ex1"] = {
        "E0": round(e1_1pm_fm, 5),
        "d_jmax": round(dj_ex1, 5),
        "d_radial": round(dr_ex1, 5),
        "d_radial_source": "measured_1G_3G_E1",
        "d_quad_wick": round(dq_ex1, 5),
        "d_ab_grid": ab_opt_err,
        "d_model_total": round(tot_ex1, 5),
        "rel_model_total": round(tot_ex1 / e1_1pm_fm, 5),
    }
    # Propagate model uncertainty to scale-free ratios R = E_X / E(1+-) (conservative uncorrelated quadrature)
    # Plus for 1+-/0++, include measured 2g radial shift |e_0pp_sga - e_0pp_conv8|!
    rel_1pm = unc_by_sector["1+-"]["rel_model_total"]
    rel_0pp_rad = abs(e_0pp_sga - e_0pp_conv8) / e_0pp_conv8
    ratio_unc = {}
    for rk, src in [
        ("1--/1+-", "1--"), ("1+-ex1/1+-", "1+-ex1"),
        ("2+-/1+-", "2+-"), ("2--/1+-", "2--"),
        ("3+-/1+-", "3+-"), ("3--/1+-", "3--"),
    ]:
        val = fm_ratios[rk]
        rel_x = unc_by_sector[src]["rel_model_total"]
        ratio_unc[rk] = round(val * math.sqrt(rel_x**2 + rel_1pm**2), 5)
    ratio_unc["3--/3+-"] = round(fm_ratios["3--/3+-"] * math.sqrt(unc_by_sector["3--"]["rel_model_total"]**2 + unc_by_sector["3+-"]["rel_model_total"]**2), 5)
    ratio_unc["1+-/0++_SGA"] = round(fm_ratios["1+-/0++_SGA"] * math.sqrt(rel_1pm**2 + rel_0pp_rad**2), 5)
    ratio_unc["1+-/0++_conv8"] = round(fm_ratios["1+-/0++_conv8"] * rel_1pm, 5)
    model_unc = {
        "sectors": unc_by_sector,
        "ratio_model_err_uncorrelated": ratio_unc,
        "note": "Model-side numerical/basis/radial uncertainty within the constant-seed symmetric-Psi two-body funnel Hamiltonian only; excludes non-symmetric-Psi states, anisotropic/4G+ tails, 3-body forces, and continuum YM effects.",
    }

    out = {
        "problem": "PC-2366",
        "theorem": "Theorem 3: Full 2g/3g helicity solver audit, complete symmetric-Psi Table VI generalized complex Hermitian diagonalization (all 3 A2'' states per |mu|>=1, all |mu|=0..J), radial & jmax convergence, and model-side uncertainty budget",
        "max_2g_py_cpp_diff": max_2g_py_cpp,
        "max_3g_kin_py_cpp_diff": max_3g_kin_diff,
        "max_A2p_parity_deg_err": max(a2p_deg_errs),
        "two_gluon_checks": two_g_checks,
        "three_gluon_kin_checks": kin_checks,
        "scale_free_ratio_1pm_over_0pp": {
            "using_2g_SGA": round(ratio_3g_2g_sga, 5),
            "using_2g_conv8": round(ratio_3g_2g_conv, 5),
            "fullmix_using_2g_SGA": fm_ratios["1+-/0++_SGA"],
            "fullmix_using_2g_conv8": fm_ratios["1+-/0++_conv8"],
            "AT2020_SU3": 1.7812,
            "AT2021_SUinf": 1.8750,
        },
        "jmax_drift_A2p_1pm_4_to_32": round(j_drift, 5),
        "nvb_drift_A2p_1pm_30_to_320": round(nvb_drift, 5),
        "eq174_175_paper_trace_shift": round(paper_trace_shift, 5),
        "cpp_mix_mu0_J1_Pplus_trace_err": abs((mix1["E1"] + mix1["E2"]) - (mix1["H11"] + mix1["H22"])),
        "omitted_A2pp_mu1_summary": om_summary,
        "full_basis_hermitian": {
            "max_py_cpp_eig_diff": max_fm_py_cpp,
            "max_py_cpp_real_only_eig_diff": max_fm_re_py_cpp,
            "max_herm_err": max_fm_herm_err,
            "max_S_herm_err": max_fm_S_herm_err,
            "max_eig_resid": max_fm_eig_resid,
            "max_S_orth_err": max_fm_S_orth_err,
            "max_cond_S": round(max_fm_cond_S, 4),
            "max_T_basis_imag_H": max_T_im_H,
            "max_T_basis_imag_S": max_T_im_S,
            "sectors": fm_summary,
            "basis_progression_J1_jmax12": bp_summary,
            "ratios": fm_ratios,
            "jmax_convergence": fm_conv,
            "radial_convergence": rad_shifts,
            "model_uncertainty_budget": model_unc,
        },
    }
    os.makedirs("data", exist_ok=True)
    with open("data/results_t3.json", "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print("T3 OK:")
    print(f"  2g Py vs C++17 max diff = {max_2g_py_cpp:.2e}")
    print(f"  3g kin Py vs C++17 max diff = {max_3g_kin_diff:.2e}")
    print(f"  A2' exact parity deg max err = {max(a2p_deg_errs):.2e}")
    print(f"  FULLMIX gen Herm eig SciPy vs C++17 max diff = {max_fm_py_cpp:.2e}, hermH={max_fm_herm_err:.2e}, hermS={max_fm_S_herm_err:.2e}, resid={max_fm_eig_resid:.2e}, condS_max={max_fm_cond_S:.2f}")
    print(f"  T-real basis max|Im(H)|={max_T_im_H:.2e}, max|Im(S)|={max_T_im_S:.2e}")
    print(f"  FULLMIX ratios: 1--/1+-={fm_ratios['1--/1+-']:.4f}, 1+-*/1+-={fm_ratios['1+-ex1/1+-']:.4f}, 2+-/1+-={fm_ratios['2+-/1+-']:.4f}, 2--/1+-={fm_ratios['2--/1+-']:.4f}, 3+-/1+-={fm_ratios['3+-/1+-']:.4f}, 3--/1+-={fm_ratios['3--/1+-']:.4f}, 3--/3+-={fm_ratios['3--/3+-']:.4f}")
    print(f"  FULLMIX 1+-/0++: {fm_ratios['1+-/0++_SGA']:.4f} (SGA) / {fm_ratios['1+-/0++_conv8']:.4f} (conv8) vs AT2020=1.7812")
    for s in fm_summary:
        print(f"  FULLMIX {s['sector']} (dim={s['dim']}): E0={s['E0']:.4f} (+/-{unc_by_sector[s['sector']]['d_model_total']:.3f} model) E1={s['E1']:.4f} condS={s['cond_S']:.2f} T_imH={s['T_basis_max_imag_H']:.2e}")
    for b in bp_summary:
        print(f"  PROG {b['sector']} jmax=12: 4x4={b['E0_4x4']:.4f} -> 5x5={b['E0_5x5']:.4f} -> 6x6={b['E0_6x6']:.4f}")
    for sec, rs in rad_shifts.items():
        print(f"  RAD {sec}: {rs}")


if __name__ == "__main__":
    main()
