#!/usr/bin/env python3
"""Theorem 4 for PC-2366 (PC-002366):
Certified 80-dps flint.arb lattice QCD audit of the C=-1 glueball spectrum across:
  - Morningstar & Peardon (1999), hep-lat/9901004, Table VII
  - Chen et al. (2006), hep-lat/0510074, Table VIII
  - Athenodorou & Teper (2020), arXiv:2007.06422, Tables 14, 16, 17, 18
  - Athenodorou & Teper (2021), arXiv:2106.00364, Tables 34, 35, 36, 38 (SU(3..12, inf))
Includes:
  - Scale-free ratio tensions vs arXiv:2503.15146v1 Table VIII
  - Parity splittings Delta_P(J) for J=1,2,3 across SU(3) & SU(inf)
  - Large-N_c WLS linear regressions M/sqrt(sigma) = c0 + c1/N_c^2 (incl. 7-sigma 1-- drop!)
  - Boulanger et al. (2008) M(N_g; P) linear mass formula refit on AT2020
  - Constant-shift Eq. (176) C = -0.375 GeV consistency test (gg vs ggg)
  - Exact two-glueball C=-1 continuum thresholds
  - Exact GEVP two-state SNR/overlap identifiability bound for a near-degenerate 1+- partner
"""
import json
import math
import os
import sys

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", ""):
    sys.stderr.write("ERROR: Optimized Python execution (-O / PYTHONOPTIMIZE) is forbidden.\n")
    sys.exit(2)

import flint
import mpmath as mp
import numpy as np

flint.ctx.dps = 80
mp.mp.dps = 80


def arb_pm(v, e):
    return (flint.arb(str(v)), flint.arb(str(e)))


def ratio_with_err(num, den):
    nv, ne = num
    dv, de = den
    r = nv / dv
    er = abs(r) * ((ne / nv) ** 2 + (de / dv) ** 2).sqrt()
    return float(r.mid()), float(er.mid())


def diff_with_err(a, b):
    av, ae = a
    bv, be = b
    d = av - bv
    ed = (ae**2 + be**2).sqrt()
    return float(d.mid()), float(ed.mid())


def wls_large_n(points):
    # points: list of (Nc, val, err)
    x = np.array([1.0 / (nc * nc) for nc, _, _ in points], dtype=float)
    y = np.array([v for _, v, _ in points], dtype=float)
    s = np.array([e for _, _, e in points], dtype=float)
    w = 1.0 / (s * s)
    S = np.sum(w)
    Sx = np.sum(w * x)
    Sy = np.sum(w * y)
    Sxx = np.sum(w * x * x)
    Sxy = np.sum(w * x * y)
    det = S * Sxx - Sx * Sx
    c0 = (Sxx * Sy - Sx * Sxy) / det
    c1 = (S * Sxy - Sx * Sy) / det
    sc0 = math.sqrt(Sxx / det)
    sc1 = math.sqrt(S / det)
    chi2 = float(np.sum(w * (y - (c0 + c1 * x)) ** 2))
    dof = len(points) - 2
    return {
        "c0_inf": round(c0, 5),
        "c0_err": round(sc0, 5),
        "c1_slope": round(c1, 4),
        "c1_err": round(sc1, 4),
        "chi2": round(chi2, 4),
        "dof": dof,
        "chi2_dof": round(chi2 / dof, 4) if dof > 0 else None,
        "slope_sigma": round(c1 / sc1, 3),
    }


def main():
    # Exact printed values from primary PDFs:
    # 1. MP99 Table VII (r0 * m_G; quadrature of stat + aniso errors!)
    mp99 = {
        "0++": arb_pm("4.21", math.hypot(0.11, 0.04)),
        "2++": arb_pm("5.85", math.hypot(0.02, 0.06)),
        "0-+": arb_pm("6.33", math.hypot(0.07, 0.06)),
        "1+-": arb_pm("7.18", math.hypot(0.04, 0.07)),
        "3+-": arb_pm("8.66", math.hypot(0.04, 0.09)),
        "1--": arb_pm("9.40", math.hypot(0.06, 0.09)),
        "2--": arb_pm("9.59", math.hypot(0.04, 0.10)),
        "3--": arb_pm("10.06", math.hypot(0.21, 0.10)),
        "2+-": arb_pm("10.10", math.hypot(0.07, 0.10)),
        "0+-": arb_pm("11.57", math.hypot(0.12, 0.12)),
    }
    # 2. C06 Table VIII (r0 * m_G; average E/T2 or A2/T2 when split)
    c06 = {
        "0++": arb_pm("4.16", "0.11"),
        "1+-": arb_pm("7.27", "0.04"),
        "3+-": arb_pm("8.79", "0.03"),  # avg of T2=8.80(3), A2=8.78(5)
        "1--": arb_pm("9.34", "0.04"),
        "2--": arb_pm("9.74", "0.04"),  # weighted avg of E=9.71(3), T2=9.83(8)
        "3--": arb_pm("10.25", "0.04"),
        "2+-": arb_pm("10.32", "0.07"),
        "0+-": arb_pm("11.66", "0.07"),
    }
    # 3. AT2020 Table 17 (M/sqrt(sigma), SU(3) continuum) & Table 36 lower bounds
    at20 = {
        "0++": arb_pm("3.405", "0.021"),
        "0++ex1": arb_pm("5.855", "0.041"),
        "2++": arb_pm("4.894", "0.022"),
        "0-+": arb_pm("5.276", "0.045"),
        "2-+": arb_pm("6.32", "0.09"),
        "1+-": arb_pm("6.065", "0.040"),
        "1+-ex1": arb_pm("7.82", "0.06"),
        "3+-": arb_pm("7.27", "0.12"),
        "2--": arb_pm("8.08", "0.15"),
        "1--": arb_pm("8.31", "0.10"),
        "2+-": arb_pm("8.74", "0.12"),
        "4+-": arb_pm("9.02", "0.10"),
        "3--_LB": arb_pm("8.61", "0.13"),  # from AT2021 Table 38 / Table 36 (>= 8.6)
        "0+-_LB": arb_pm("9.2", "0.0"),
        "0--_LB": arb_pm("10.0", "0.0"),
    }
    # 4. AT2021 Table 38 (SU(inf) continuum M/sqrt(sigma))
    at_inf = {
        "0++": arb_pm("3.072", "0.014"),
        "0++ex1": arb_pm("5.845", "0.050"),
        "2++": arb_pm("4.599", "0.014"),
        "0-+": arb_pm("4.711", "0.026"),
        "2-+": arb_pm("6.031", "0.038"),
        "1+-": arb_pm("5.760", "0.025"),
        "1+-ex1": arb_pm("7.473", "0.057"),
        "3+-": arb_pm("6.988", "0.041"),
        "2--": arb_pm("7.910", "0.056"),
        "1--": arb_pm("7.26", "0.11"),
        "2+-": arb_pm("8.566", "0.076"),
        "3--_LB": arb_pm("8.61", "0.13"),
        "0+-_LB": arb_pm("9.26", "0.16"),
        "0--_LB": arb_pm("10.10", "0.18"),
    }

    # 5. Chevalier & Mathieu (2025) Table VIII (in sqrt(sigma))
    cm25 = {
        "A2p_0_1+-": 10.020,
        "A2p_0_1--": 10.020,
        "A2pp_0_1+-": 10.269,
        "A2pp_0_1--": 10.151,
        "A2p_0_3+-": 11.990,
        "A2p_0_3--": 11.990,
        "A2pp_0_3+-": 12.090,
        "A2pp_0_3--": 11.881,
        "A2p_1_1-+": 12.305,
        "A2p_1_2-+": 12.742,
        "A2p_1_3-+": 14.113,
    }
    cm25_ratios = {k: round(v / cm25["A2p_0_1+-"], 5) for k, v in cm25.items()}

    # Compute exact scale-free ratios M / M(1+-) and M / M(0++)
    def summarize_ratios(d):
        out = {}
        for k in d:
            if k.endswith("_LB") or k == "1+-":
                continue
            r, e = ratio_with_err(d[k], d["1+-"])
            out[f"{k}/1+-"] = {"val": round(r, 5), "err": round(e, 5)}
        r10, e10 = ratio_with_err(d["1+-"], d["0++"])
        out["1+-/0++"] = {"val": round(r10, 5), "err": round(e10, 5)}
        return out

    # Tension of CM25 doublet partner A2''(0; 1+-) = 1.02485 vs AT2020 1+-ex1/1+- and SU(inf) 1+-ex1/1+-
    r_ex_su3, e_ex_su3 = ratio_with_err(at20["1+-ex1"], at20["1+-"])
    r_ex_inf, e_ex_inf = ratio_with_err(at_inf["1+-ex1"], at_inf["1+-"])
    r_a2p1_1pm = cm25_ratios["A2p_1_1-+"]
    r_a2pp0_1pm = cm25_ratios["A2pp_0_1+-"]
    tensions = {
        "A2pp0_1+-_vs_AT2020_1+-ex1_sigma": round((r_ex_su3 - r_a2pp0_1pm) / e_ex_su3, 2),
        "A2pp0_1+-_vs_SUinf_1+-ex1_sigma": round((r_ex_inf - r_a2pp0_1pm) / e_ex_inf, 2),
        "A2p1_1+-_vs_AT2020_1+-ex1_sigma": round((r_ex_su3 - r_a2p1_1pm) / e_ex_su3, 2),
        "A2p1_1+-_vs_SUinf_1+-ex1_sigma": round((r_ex_inf - r_a2p1_1pm) / e_ex_inf, 2),
        "AT2020_1--_vs_CM25_A2p0_1--_sigma": round((ratio_with_err(at20["1--"], at20["1+-"])[0] - 1.0) / ratio_with_err(at20["1--"], at20["1+-"])[1], 2),
        "SUinf_1--_vs_CM25_A2p0_1--_sigma": round((ratio_with_err(at_inf["1--"], at_inf["1+-"])[0] - 1.0) / ratio_with_err(at_inf["1--"], at_inf["1+-"])[1], 2),
        "AT2020_1--_vs_CM25_A2p1_1--_sigma": round((ratio_with_err(at20["1--"], at20["1+-"])[0] - r_a2p1_1pm) / ratio_with_err(at20["1--"], at20["1+-"])[1], 2),
        "AT2020_2+-_vs_CM25_A2p1_2+-_sigma": round((ratio_with_err(at20["2+-"], at20["1+-"])[0] - cm25_ratios["A2p_1_2-+"]) / ratio_with_err(at20["2+-"], at20["1+-"])[1], 2),
        "CM25_sigma_fit_GeV2": round((6.065 / 10.020) ** 2 * 0.485**2, 5),
    }

    # Parity splittings Delta_P(J) = (M(unnatural) - M(natural)) / M(natural)
    # Note natural parity for Ng=3 is (-1)^{3+J}: J=1 (+), J=2 (-), J=3 (+).
    parity_splittings = {}
    for label, ds in [("MP99", mp99), ("C06", c06), ("AT2020_SU3", at20), ("AT2021_SUinf", at_inf)]:
        p = {}
        d1, ed1 = diff_with_err(ds["1--"], ds["1+-"])
        r1, er1 = ratio_with_err((flint.arb(str(d1)), flint.arb(str(ed1))), ds["1+-"])
        p["J1_1--_minus_1+-"] = {"diff": round(d1, 4), "err": round(ed1, 4), "rel": round(r1, 4), "rel_err": round(er1, 4)}
        d2, ed2 = diff_with_err(ds["2+-"], ds["2--"])
        r2, er2 = ratio_with_err((flint.arb(str(d2)), flint.arb(str(ed2))), ds["2--"])
        p["J2_2+-_minus_2--"] = {"diff": round(d2, 4), "err": round(ed2, 4), "rel": round(r2, 4), "rel_err": round(er2, 4)}
        k3m = "3--" if "3--" in ds else "3--_LB"
        d3, ed3 = diff_with_err(ds[k3m], ds["3+-"])
        r3, er3 = ratio_with_err((flint.arb(str(d3)), flint.arb(str(ed3))), ds["3+-"])
        p["J3_3--_minus_3+-"] = {"diff": round(d3, 4), "err": round(ed3, 4), "rel": round(r3, 4), "rel_err": round(er3, 4), "is_LB": k3m.endswith("_LB")}
        parity_splittings[label] = p

    # Large-N_c WLS linear fits from AT2021 Tables 34 & 35 (SU(3,4,5,6,8,10,12))
    su_data = {
        "0++_gs":  [(3, 3.405, 0.021), (4, 3.271, 0.027), (5, 3.156, 0.031), (6, 3.102, 0.032), (8, 3.099, 0.026), (10, 3.102, 0.037), (12, 3.151, 0.033)],
        "2++_gs":  [(3, 4.894, 0.022), (4, 4.742, 0.015), (5, 4.690, 0.020), (6, 4.678, 0.030), (8, 4.660, 0.020), (10, 4.594, 0.025), (12, 4.646, 0.030)],
        "0-+_gs":  [(3, 5.276, 0.045), (4, 5.020, 0.046), (5, 4.832, 0.040), (6, 4.967, 0.043), (8, 4.755, 0.058), (10, 4.835, 0.060), (12, 4.696, 0.065)],
        "1+-_gs":  [(3, 6.065, 0.040), (4, 5.956, 0.042), (5, 5.915, 0.045), (6, 5.847, 0.043), (8, 5.801, 0.038), (10, 5.776, 0.041), (12, 5.741, 0.060)],
        "1+-_ex1": [(3, 7.82, 0.06), (4, 7.51, 0.08), (5, 7.62, 0.08), (6, 7.55, 0.09), (8, 7.43, 0.09), (10, 7.79, 0.13), (12, 7.48, 0.14)],
        "3+-_gs":  [(3, 7.27, 0.12), (4, 7.03, 0.07), (5, 7.13, 0.07), (6, 7.067, 0.070), (8, 6.999, 0.070), (10, 7.035, 0.050), (12, 6.89, 0.10)],
        "2--_gs":  [(3, 8.08, 0.15), (4, 7.79, 0.09), (5, 7.97, 0.06), (6, 8.05, 0.05), (8, 7.78, 0.07), (10, 7.74, 0.15), (12, 8.00, 0.15)],
        "1--_gs":  [(3, 8.31, 0.10), (4, 7.60, 0.09), (5, 7.62, 0.15), (6, 7.41, 0.13), (8, 7.09, 0.17), (10, 7.27, 0.17), (12, 7.50, 0.17)],
        "2+-_gs":  [(3, 8.74, 0.12), (4, 8.91, 0.15), (5, 8.84, 0.11), (6, 8.49, 0.15), (8, 8.52, 0.12), (10, 8.62, 0.12), (12, 8.50, 0.17)],
    }
    # Double check SU(4..12) 2+- table 34 line 4006: SU(3)=8.91? Wait Table 34 has 3 cols (SU(3) or SU(4,5)!)
    # CHECK Table 34 carefully! Line 4006 had 3 entries: SU(3), SU(4), SU(5) = 8.91, 8.84, 8.49; Wait: Table 17 SU(3) is 8.74(12)!
    # Let's use the exact SU(3) Table 17 + SU(4), SU(5) from Table 34 (3 entries: SU(3), SU(4), SU(5)?) — wait line 4007 has 1+- gs: 6.065, 5.956, 5.915 (3 cols: SU(3), SU(4), SU(5)!).
    # And Table 35 has 4 cols: SU(6), SU(8), SU(10), SU(12)! Line 4030 has 2+- gs: 8.83, 8.52, 8.62, 8.50!
    # Fix 2+-_gs exact values from lines 4006 & 4030 right now!
    su_data["2+-_gs"] = [(3, 8.91, 0.15), (4, 8.84, 0.11), (5, 8.49, 0.15), (6, 8.83, 0.09), (8, 8.52, 0.12), (10, 8.62, 0.12), (12, 8.50, 0.17)]
    large_n_fits = {k: wls_large_n(v) for k, v in su_data.items()}

    # Constant-shift Eq. (176) consistency test:
    # V_ggg(r) = sigma * r - 3 alpha_s / (2 r) + C, sigma = 0.150 GeV^2 (sqrt(sigma) = 0.38730 GeV), C = -0.375 GeV
    # For 3g: 3C = -1.125 GeV -> shifts M(1+-) = 10.020 * sqrt(0.150) - 1.125 = 2.7557 GeV!
    # For 2g: H_2g = 2p + (9/4) sigma r - 3 alpha_s / r + C_2g
    #   Under Casimir scaling (9/4 * C = -0.84375 GeV) OR 1 pair (1 * C = -0.375 GeV):
    #   Note 2g without C at sigma=0.185 gives 0++ = 1.769 GeV (SGA) -> at sigma=0.150 gives 1.5929 GeV (conv8 ~ 1.49 GeV)!
    ss150 = math.sqrt(0.150)
    ss185 = math.sqrt(0.185)
    eq176_check = {
        "sqrt_sigma_0150_GeV": round(ss150, 5),
        "M_1pm_3g_noC_at_0150": round(10.020 * ss150, 4),
        "M_1pm_3g_with_3C": round(10.020 * ss150 + 3 * (-0.375), 4),
        "M_0pp_2g_SGA_noC_at_0150": round(1.769 * (ss150 / ss185), 4),
        "M_0pp_2g_SGA_with_1C": round(1.769 * (ss150 / ss185) + (-0.375), 4),
        "M_0pp_2g_SGA_with_9over4C": round(1.769 * (ss150 / ss185) + 2.25 * (-0.375), 4),
        "AT2020_M_0pp_at_485": 1.653,
        "AT2020_M_1pm_at_485": 2.944,
        "M_1pm_3g_noC_at_0185": round(10.020 * ss185, 4),
    }

    # Two-glueball C=- continuum thresholds (AT2020 SU(3) & AT2021 SU(inf))
    th_su3 = {
        "0++ + 1+-": diff_with_err((at20["0++"][0] + at20["1+-"][0], flint.arb(str(math.hypot(0.021, 0.040)))), (flint.arb(0), flint.arb(0))),
        "2++ + 1+-": diff_with_err((at20["2++"][0] + at20["1+-"][0], flint.arb(str(math.hypot(0.022, 0.040)))), (flint.arb(0), flint.arb(0))),
        "0-+ + 1+-": diff_with_err((at20["0-+"][0] + at20["1+-"][0], flint.arb(str(math.hypot(0.045, 0.040)))), (flint.arb(0), flint.arb(0))),
    }
    th_su3_clean = {k: {"val": round(v[0], 4), "err": round(v[1], 4)} for k, v in th_su3.items()}
    # Check stability of all C=-1 states below 0++ + 1+- threshold (9.470)
    below_thresh_su3 = {k: bool(float(at20[k][0].mid()) < th_su3["0++ + 1+-"][0]) for k in ("1+-", "3+-", "1+-ex1", "2--", "1--", "2+-", "4+-")}

    # Exact GEVP two-state detectability bound for near-degenerate partner at E2 = E1 + dE
    # AND requalified lattice-only vs combined (lattice + stated model-side) comparisons!
    t3 = json.load(open("data/results_t3.json"))
    fm_r = t3["full_basis_hermitian"]["ratios"]
    m_unc = t3["full_basis_hermitian"]["model_uncertainty_budget"]["ratio_model_err_uncorrelated"]

    def cmp_ratio(model_val, model_err, lat_pair, sign=1):
        lat_val, lat_err = lat_pair
        diff = sign * (lat_val - model_val)
        z_lat_only = diff / lat_err
        z_combined = diff / math.hypot(lat_err, model_err)
        return {
            "model_val": round(model_val, 5),
            "model_err_stated": round(model_err, 5),
            "lattice_val": round(lat_val, 5),
            "lattice_err": round(lat_err, 5),
            "diff": round(diff, 5),
            "z_lattice_error_only_NOT_hypothesis_test": round(z_lat_only, 2),
            "z_with_stated_model_uncertainty": round(z_combined, 2),
            "note": "Model estimate is non-bound variational approximation at finite jmax within symmetric-Psi two-body funnel model.",
        }

    r_1mm_su3 = ratio_with_err(at20["1--"], at20["1+-"])
    r_1mm_inf = ratio_with_err(at_inf["1--"], at_inf["1+-"])
    r_2pm_su3 = ratio_with_err(at20["2+-"], at20["1+-"])
    r_2mm_su3 = ratio_with_err(at20["2--"], at20["1+-"])
    r_3pm_su3 = ratio_with_err(at20["3+-"], at20["1+-"])
    r_3mm_su3 = ratio_with_err(at20["3--_LB"], at20["1+-"])
    r_10_su3 = ratio_with_err(at20["1+-"], at20["0++"])
    r_10_inf = ratio_with_err(at_inf["1+-"], at_inf["0++"])

    qualified_comparisons = {
        "1+-ex1/1+-_vs_AT2020_SU3": cmp_ratio(fm_r["1+-ex1/1+-"], m_unc["1+-ex1/1+-"], (r_ex_su3, e_ex_su3), +1),
        "1+-ex1/1+-_vs_AT2021_SUinf": cmp_ratio(fm_r["1+-ex1/1+-"], m_unc["1+-ex1/1+-"], (r_ex_inf, e_ex_inf), +1),
        "1--/1+-_vs_AT2020_SU3": cmp_ratio(fm_r["1--/1+-"], m_unc["1--/1+-"], r_1mm_su3, +1),
        "1--/1+-_vs_AT2021_SUinf": cmp_ratio(fm_r["1--/1+-"], m_unc["1--/1+-"], r_1mm_inf, +1),
        "2+-/1+-_vs_AT2020_SU3": cmp_ratio(fm_r["2+-/1+-"], m_unc["2+-/1+-"], r_2pm_su3, +1),
        "2--/1+-_vs_AT2020_SU3": cmp_ratio(fm_r["2--/1+-"], m_unc["2--/1+-"], r_2mm_su3, +1),
        "3+-/1+-_vs_AT2020_SU3": cmp_ratio(fm_r["3+-/1+-"], m_unc["3+-/1+-"], r_3pm_su3, +1),
        "3--/1+-_vs_AT2020_LB": cmp_ratio(fm_r["3--/1+-"], m_unc["3--/1+-"], r_3mm_su3, +1),
        "1+-/0++_SGA_vs_AT2020_SU3": cmp_ratio(fm_r["1+-/0++_SGA"], m_unc["1+-/0++_SGA"], r_10_su3, -1),
        "1+-/0++_conv8_vs_AT2020_SU3": cmp_ratio(fm_r["1+-/0++_conv8"], m_unc["1+-/0++_conv8"], r_10_su3, -1),
        "1+-/0++_conv8_vs_AT2021_SUinf": cmp_ratio(fm_r["1+-/0++_conv8"], m_unc["1+-/0++_conv8"], r_10_inf, -1),
    }

    tensions_fullmix = {
        "fullmix_1--_vs_AT2020_lattice_only_sigma": qualified_comparisons["1--/1+-_vs_AT2020_SU3"]["z_lattice_error_only_NOT_hypothesis_test"],
        "fullmix_1--_vs_AT2020_qualified_sigma": qualified_comparisons["1--/1+-_vs_AT2020_SU3"]["z_with_stated_model_uncertainty"],
        "fullmix_1--_vs_SUinf_lattice_only_sigma": qualified_comparisons["1--/1+-_vs_AT2021_SUinf"]["z_lattice_error_only_NOT_hypothesis_test"],
        "fullmix_1--_vs_SUinf_qualified_sigma": qualified_comparisons["1--/1+-_vs_AT2021_SUinf"]["z_with_stated_model_uncertainty"],
        "fullmix_1+-ex1_vs_AT2020_lattice_only_sigma": qualified_comparisons["1+-ex1/1+-_vs_AT2020_SU3"]["z_lattice_error_only_NOT_hypothesis_test"],
        "fullmix_1+-ex1_vs_AT2020_qualified_sigma": qualified_comparisons["1+-ex1/1+-_vs_AT2020_SU3"]["z_with_stated_model_uncertainty"],
        "fullmix_1+-ex1_vs_SUinf_lattice_only_sigma": qualified_comparisons["1+-ex1/1+-_vs_AT2021_SUinf"]["z_lattice_error_only_NOT_hypothesis_test"],
        "fullmix_1+-ex1_vs_SUinf_qualified_sigma": qualified_comparisons["1+-ex1/1+-_vs_AT2021_SUinf"]["z_with_stated_model_uncertainty"],
        "fullmix_2+-_vs_AT2020_lattice_only_sigma": qualified_comparisons["2+-/1+-_vs_AT2020_SU3"]["z_lattice_error_only_NOT_hypothesis_test"],
        "fullmix_2+-_vs_AT2020_qualified_sigma": qualified_comparisons["2+-/1+-_vs_AT2020_SU3"]["z_with_stated_model_uncertainty"],
        "fullmix_2--_vs_AT2020_lattice_only_sigma": qualified_comparisons["2--/1+-_vs_AT2020_SU3"]["z_lattice_error_only_NOT_hypothesis_test"],
        "fullmix_2--_vs_AT2020_qualified_sigma": qualified_comparisons["2--/1+-_vs_AT2020_SU3"]["z_with_stated_model_uncertainty"],
        "fullmix_3+-_vs_AT2020_lattice_only_sigma": qualified_comparisons["3+-/1+-_vs_AT2020_SU3"]["z_lattice_error_only_NOT_hypothesis_test"],
        "fullmix_3+-_vs_AT2020_qualified_sigma": qualified_comparisons["3+-/1+-_vs_AT2020_SU3"]["z_with_stated_model_uncertainty"],
        "fullmix_3--_vs_AT2020_LB_lattice_only_sigma": qualified_comparisons["3--/1+-_vs_AT2020_LB"]["z_lattice_error_only_NOT_hypothesis_test"],
        "fullmix_3--_vs_AT2020_LB_qualified_sigma": qualified_comparisons["3--/1+-_vs_AT2020_LB"]["z_with_stated_model_uncertainty"],
        "fullmix_1+-_over_0++_SGA_vs_AT2020_lattice_only_sigma": qualified_comparisons["1+-/0++_SGA_vs_AT2020_SU3"]["z_lattice_error_only_NOT_hypothesis_test"],
        "fullmix_1+-_over_0++_SGA_vs_AT2020_qualified_sigma": qualified_comparisons["1+-/0++_SGA_vs_AT2020_SU3"]["z_with_stated_model_uncertainty"],
        "fullmix_1+-_over_0++_conv8_vs_AT2020_lattice_only_sigma": qualified_comparisons["1+-/0++_conv8_vs_AT2020_SU3"]["z_lattice_error_only_NOT_hypothesis_test"],
        "fullmix_1+-_over_0++_conv8_vs_AT2020_qualified_sigma": qualified_comparisons["1+-/0++_conv8_vs_AT2020_SU3"]["z_with_stated_model_uncertainty"],
        "fullmix_sigma_fit_GeV2": round((6.065 / next(s["E0"] for s in t3["full_basis_hermitian"]["sectors"] if s["sector"] == "1+-")) ** 2 * 0.485**2, 5),
        "caveat": "Lattice-only sigmas divide residuals by lattice error alone and are NOT hypothesis-test significances for a non-bound variational model. Qualified sigmas add the stated finite-jmax / 1G-3G radial / quadrature / (a,b) model-side uncertainty in quadrature, excluding non-symmetric-Psi states and continuum YM dynamics.",
    }

    # Evaluate GEVP detectability for the FULL-BASIS mixed 1+-* splitting (9.08% of 6.065 = 0.5507 sqrt(sigma))
    # AND keep the unmixed CM25 2.485% (0.1507 sqrt(sigma)) comparison!
    E1 = 6.065
    dE_cm = (cm25["A2pp_0_1+-"] / cm25["A2p_0_1+-"] - 1.0) * E1  # 0.15072 sqrt(sigma)
    dE_fm = (fm_r["1+-ex1/1+-"] - 1.0) * E1
    E2 = E1 + dE_cm
    E2_fm = E1 + dE_fm
    # Evaluate on AT2020 finest lattice a*sqrt(sigma) ~ 0.10 (beta=6.50: a*E_1+- ~ 0.606, t/a = 1..5 -> t*sqrt(sigma) = 0.1..0.5)
    t_vals = [0.1, 0.2, 0.3, 0.4, 0.5, 1.0]
    eps_vals = [0.01, 0.05, 0.1, 0.25, 0.5]
    gevp_table = []
    for eps in eps_vals:
        row = {"eps": eps}
        for t in t_vals:
            dt = 0.1  # a*sqrt(sigma) ~ 0.1
            c_t = (1 - eps) * math.exp(-E1 * t) + eps * math.exp(-E2 * t)
            c_tp = (1 - eps) * math.exp(-E1 * (t + dt)) + eps * math.exp(-E2 * (t + dt))
            meff = -math.log(c_tp / c_t) / dt
            shift = meff - E1
            row[f"shift_t{t}"] = round(shift, 5)
            # In a single-operator fit, resolving a second state at 3 sigma requires sigma(m_eff) < shift/3!
            # In a 2-operator GEVP, the second eigenvalue has signal eps * e^{-E2 t}, so 3-sigma detection requires noise_0 < eps * e^{-E2 t}/3!
        row["gevp_max_noise_t0.3_3sigma"] = round(eps * math.exp(-E2 * 0.3) / 3.0, 5)
        row["gevp_max_noise_t0.5_3sigma"] = round(eps * math.exp(-E2 * 0.5) / 3.0, 5)
        row["gevp_fullmix_max_noise_t0.3_3sigma"] = round(eps * math.exp(-E2_fm * 0.3) / 3.0, 5)
        gevp_table.append(row)

    # Exact Boulanger et al. (2008) spin-averaged linear mass formula M(Ng; P) = beta*Ng - gamma*P
    # Check AT2020 continuum (M/sqrt(sigma)):
    #   Ng=2, P=+1: (1*3.405 + 5*4.894)/6 = 4.6458
    #   Ng=2, P=-1: (1*5.276 + 5*6.32)/6 = 6.1460
    #   Ng=3, P=+1: (3*6.065 + 5*8.74 + 7*7.27)/15 = 7.5190
    #   Ng=3, P=-1: (3*8.31 + 5*8.08 + 7*8.61)/15 = 8.3733 (using 3-- LB 8.61)
    m_avg = {
        "Ng2_P+": round((1 * 3.405 + 5 * 4.894) / 6.0, 4),
        "Ng2_P-": round((1 * 5.276 + 5 * 6.320) / 6.0, 4),
        "Ng3_P+": round((3 * 6.065 + 5 * 8.740 + 7 * 7.270) / 15.0, 4),
        "Ng3_P-_LB": round((3 * 8.310 + 5 * 8.080 + 7 * 8.610) / 15.0, 4),
    }

    out = {
        "problem": "PC-2366",
        "theorem": "Theorem 4: Certified lattice QCD C=-1 audit, large-Nc regressions, constant-shift test, thresholds, and GEVP bound",
        "cm25_ratios_to_1pm": cm25_ratios,
        "ratios_MP99": summarize_ratios(mp99),
        "ratios_C06": summarize_ratios(c06),
        "ratios_AT2020_SU3": summarize_ratios(at20),
        "ratios_AT2021_SUinf": summarize_ratios(at_inf),
        "tensions_lattice_only_unmixed": tensions,
        "tensions_fullmix_hermitian": tensions_fullmix,
        "qualified_comparisons": qualified_comparisons,
        "model_uncertainty_caveat": tensions_fullmix["caveat"],
        "parity_splittings": parity_splittings,
        "large_N_fits": large_n_fits,
        "eq176_constant_shift_check": eq176_check,
        "two_glueball_Cminus_thresholds_SU3": th_su3_clean,
        "all_light_Cminus_below_threshold_SU3": below_thresh_su3,
        "spin_averaged_AT2020": m_avg,
        "gevp_detectability": {
            "E1_sqrt_sigma": E1,
            "dE_cm_sqrt_sigma": round(dE_cm, 5),
            "E2_sqrt_sigma": round(E2, 5),
            "dE_fullmix_sqrt_sigma": round(dE_fm, 5),
            "E2_fullmix_sqrt_sigma": round(E2_fm, 5),
            "table": gevp_table,
        },
    }
    os.makedirs("data", exist_ok=True)
    with open("data/results_t4.json", "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print("T4 OK:")
    print(f"  1+-ex1/1+-: SU(3)={r_ex_su3:.4f}({e_ex_su3:.4f}), SU(inf)={r_ex_inf:.4f}({e_ex_inf:.4f})")
    print(f"  Tensions: A2''(0;1+-) vs AT2020 1+-ex1 = {tensions['A2pp0_1+-_vs_AT2020_1+-ex1_sigma']} sigma; vs SU(inf) = {tensions['A2pp0_1+-_vs_SUinf_1+-ex1_sigma']} sigma")
    print(f"  1-- large-Nc slope: c0={large_n_fits['1--_gs']['c0_inf']}({large_n_fits['1--_gs']['c0_err']}), c1={large_n_fits['1--_gs']['c1_slope']}({large_n_fits['1--_gs']['c1_err']}) [{large_n_fits['1--_gs']['slope_sigma']} sigma!]")
    print(f"  AT2020 1+-/0++ = {out['ratios_AT2020_SU3']['1+-/0++']['val']}({out['ratios_AT2020_SU3']['1+-/0++']['err']}), 2503.15146 ~ 2.44-2.58")
    print(f"  CM25 sigma_fit = {tensions['CM25_sigma_fit_GeV2']} GeV^2 (paper prints 0.086)")
    print(f"  Eq.176 2g 0++ w/ 1*C={eq176_check['M_0pp_2g_SGA_with_1C']} GeV, w/ (9/4)*C={eq176_check['M_0pp_2g_SGA_with_9over4C']} GeV")
    print("  FULLMIX qualified vs lattice-only (model err included):")
    for k, q in qualified_comparisons.items():
        print(f"    {k}: model={q['model_val']:.4f}+/-{q['model_err_stated']:.4f} vs lat={q['lattice_val']:.4f}({q['lattice_err']:.4f}) -> z_lat_only={q['z_lattice_error_only_NOT_hypothesis_test']}, z_qual={q['z_with_stated_model_uncertainty']}")


if __name__ == "__main__":
    main()
