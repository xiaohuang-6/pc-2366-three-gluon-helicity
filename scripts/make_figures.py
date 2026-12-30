#!/usr/bin/env python3
"""Generate 3 publication-grade matplotlib figures for PC-2366 (PC-002366)."""
import json
import math
import os
import sys

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", ""):
    sys.stderr.write("ERROR: Optimized Python execution (-O / PYTHONOPTIMIZE) is forbidden.\n")
    sys.exit(2)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "savefig.dpi": 180,
    "figure.facecolor": "white",
})


def fig1_spectrum_audit(t4, cpp):
    fig, ax = plt.subplots(figsize=(10.2, 5.2))
    # X categories: J^{PC}
    cats = ["1+-", "2+-", "3+-", "1--", "2--", "3--"]
    xpos = {c: i for i, c in enumerate(cats)}

    # 1. Chevalier & Mathieu 2025 Table VIII (ratio to 10.020)
    t8 = {r["name"]: r for r in cpp["table_viii_repro"]}
    e1 = t8["A2p_0_1pm"]["E"]
    cm_pts = [
        ("1+-", t8["A2p_0_1pm"]["E"] / e1, "A2' (μ=0)"),
        ("1+-", t8["A2pp_0_1pm"]["E"] / e1, "A2'' (μ=0)"),
        ("1+-", t8["A2p_1_1pm"]["E"] / e1, "A2' (|μ|=1)"),
        ("2+-", t8["A2p_1_2pm"]["E"] / e1, "A2' (|μ|=1)"),
        ("3+-", t8["A2p_0_3pm"]["E"] / e1, "A2' (μ=0)"),
        ("3+-", t8["A2pp_0_3pm"]["E"] / e1, "A2'' (μ=0)"),
        ("3+-", t8["A2p_1_3pm"]["E"] / e1, "A2' (|μ|=1)"),
        ("1--", t8["A2p_0_1mm"]["E"] / e1, "A2' (μ=0)"),
        ("1--", t8["A2pp_0_1mm"]["E"] / e1, "A2'' (μ=0)"),
        ("1--", t8["A2p_1_1mm"]["E"] / e1, "A2' (|μ|=1)"),
        ("2--", t8["A2p_1_2mm"]["E"] / e1, "A2' (|μ|=1)"),
        ("3--", t8["A2p_0_3mm"]["E"] / e1, "A2' (μ=0)"),
        ("3--", t8["A2pp_0_3mm"]["E"] / e1, "A2'' (μ=0)"),
        ("3--", t8["A2p_1_3mm"]["E"] / e1, "A2' (|μ|=1)"),
    ]
    for i, (c, y, _) in enumerate(cm_pts):
        ax.scatter(xpos[c] - 0.24, y, color="#1f77b4", marker="s", s=46, zorder=4,
                   label="CM25 helicity (Table VIII)" if i == 0 else None)

    # 2. Newly computed omitted A2''(|mu|=1)
    for i, r in enumerate(cpp["omitted_A2pp_mu1"]):
        c = f"{r['J']}{'+' if r['P'] > 0 else '-'}-"
        ax.scatter(xpos[c] - 0.10, r["E_A2pp"] / e1, color="#9467bd", marker="D", s=44, zorder=5,
                   label="This work: omitted A2'' (|μ|=1)" if i == 0 else None)

    # 3. AT2020 SU(3) continuum (normalized to 6.065)
    at3 = t4["ratios_AT2020_SU3"]
    at3_pts = [("1+-", 1.0, 0.0), ("1+-", at3["1+-ex1/1+-"]["val"], at3["1+-ex1/1+-"]["err"]),
               ("2+-", at3["2+-/1+-"]["val"], at3["2+-/1+-"]["err"]),
               ("3+-", at3["3+-/1+-"]["val"], at3["3+-/1+-"]["err"]),
               ("1--", at3["1--/1+-"]["val"], at3["1--/1+-"]["err"]),
               ("2--", at3["2--/1+-"]["val"], at3["2--/1+-"]["err"])]
    for i, (c, y, e) in enumerate(at3_pts):
        ax.errorbar(xpos[c] + 0.08, y, yerr=e, fmt="o", color="#d62728", markersize=5.5, capsize=3, zorder=5,
                    label="AT2020 SU(3) continuum" if i == 0 else None)
    # 3-- LB arrow
    y3lb = 8.61 / 6.065
    ax.annotate("", xy=(xpos["3--"] + 0.08, y3lb + 0.07), xytext=(xpos["3--"] + 0.08, y3lb),
                arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.4))
    ax.scatter(xpos["3--"] + 0.08, y3lb, color="#d62728", marker="_", s=90, lw=2, zorder=5)

    # 4. AT2021 SU(inf) continuum
    ati = t4["ratios_AT2021_SUinf"]
    ati_pts = [("1+-", 1.0, 0.0), ("1+-", ati["1+-ex1/1+-"]["val"], ati["1+-ex1/1+-"]["err"]),
               ("2+-", ati["2+-/1+-"]["val"], ati["2+-/1+-"]["err"]),
               ("3+-", ati["3+-/1+-"]["val"], ati["3+-/1+-"]["err"]),
               ("1--", ati["1--/1+-"]["val"], ati["1--/1+-"]["err"]),
               ("2--", ati["2--/1+-"]["val"], ati["2--/1+-"]["err"])]
    for i, (c, y, e) in enumerate(ati_pts):
        ax.errorbar(xpos[c] + 0.22, y, yerr=e, fmt="^", color="#2ca02c", markersize=5.5, capsize=3, zorder=5,
                    label="AT2021 SU(∞) continuum" if i == 0 else None)
    y3lb_i = 8.61 / 5.760
    ax.annotate("", xy=(xpos["3--"] + 0.22, y3lb_i + 0.07), xytext=(xpos["3--"] + 0.22, y3lb_i),
                arrowprops=dict(arrowstyle="->", color="#2ca02c", lw=1.4))
    ax.scatter(xpos["3--"] + 0.22, y3lb_i, color="#2ca02c", marker="_", s=90, lw=2, zorder=5)

    # 5. MP99 continuum
    mp9 = t4["ratios_MP99"]
    mp_pts = [("2+-", mp9["2+-/1+-"]["val"], mp9["2+-/1+-"]["err"]),
              ("3+-", mp9["3+-/1+-"]["val"], mp9["3+-/1+-"]["err"]),
              ("1--", mp9["1--/1+-"]["val"], mp9["1--/1+-"]["err"]),
              ("2--", mp9["2--/1+-"]["val"], mp9["2--/1+-"]["err"]),
              ("3--", mp9["3--/1+-"]["val"], mp9["3--/1+-"]["err"])]
    for i, (c, y, e) in enumerate(mp_pts):
        ax.errorbar(xpos[c] + 0.34, y, yerr=e, fmt="v", color="#ff7f0e", markersize=4.5, capsize=2.5, alpha=0.85, zorder=4,
                    label="MP99 anisotropic SU(3)" if i == 0 else None)

    ax.axvline(2.5, color="0.5", ls="--", lw=1.0)
    ax.text(1.0, 1.56, "Positive Parity (P = +)", ha="center", fontweight="bold", fontsize=9.5)
    ax.text(4.0, 1.56, "Negative Parity (P = −)", ha="center", fontweight="bold", fontsize=9.5)
    ax.set_xticks(range(len(cats)))
    ax.set_xticklabels([f"${c[0]}^{{{c[1:]}}}$" for c in cats], fontsize=10.5)
    ax.set_ylabel(r"Mass ratio $M(J^{PC}) / M(1^{+-}_{\mathrm{gs}})$")
    ax.set_ylim(0.86, 1.60)
    ax.grid(axis="y", alpha=0.3)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 0.01), frameon=True, ncol=3, fontsize=7.6)
    ax.set_title("PC-2366: Scale-Free C-Odd Glueball Spectrum — Helicity Model vs Continuum Lattice QCD")
    fig.tight_layout()
    fig.savefig("figures/fig1_spectrum_audit.png")
    plt.close(fig)


def fig2_convergence_and_bounds(t2, t4, cpp):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.6))
    # Left panel: j_max truncation drift (non-variational upward drift!) + Wick O=1 normalization
    js = [r["jmax"] for r in cpp["jmax_sweep"]]
    ax1.plot(js, [r["A2p_1pm"] for r in cpp["jmax_sweep"]], "o-", color="#1f77b4", label=r"$|A_2'; 0; 1^{\pm-}\rangle$ ($E/\sqrt{\sigma}$)")
    ax1.plot(js, [r["A2pp_1pm"] for r in cpp["jmax_sweep"]], "s-", color="#ff7f0e", label=r"$|A_2''; 0; 1^{+-}\rangle$")
    ax1.plot(js, [r["A2pp_1mm"] for r in cpp["jmax_sweep"]], "^-", color="#2ca02c", label=r"$|A_2''; 0; 1^{--}\rangle$")
    ax1.axvline(20, color="0.45", ls=":", lw=1.2, label=r"CM25 cutoff $j_{\max}=20$")
    ax1.set_xlabel(r"Wick partial-wave cutoff $j_{\max}$")
    ax1.set_ylabel(r"Energy $E / \sqrt{\sigma}$")
    ax1.set_title(r"(a) $j_{\max}$ Truncation Drift (Non-Variational)")
    ax1.grid(alpha=0.3)
    ax1.legend(loc="lower right", fontsize=7.5)

    # Inset showing Wick O=1 norm recovery on twin axis
    ax1b = ax1.twinx()
    ln_id = ax1b.plot(js, [r["A2p_id"] for r in cpp["jmax_sweep"]], "o--", color="#7f7f7f", alpha=0.75, ms=3.5, lw=1.1,
                      label=r"Wick $\langle \mathbf{1} \rangle_{j_{\max}}$ ($A_2'$, right axis)")
    ax1b.set_ylabel(r"Wick $\langle \mathbf{1} \rangle_{j_{\max}}$ ($A_2'$)", color="#555555", fontsize=8.5)
    ax1b.tick_params(axis="y", labelcolor="#555555")
    ax1b.set_ylim(0.95, 1.005)
    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax1b.get_legend_handles_labels()
    ax1.legend_.remove()
    ax1.legend(h1 + h2, l1 + l2, loc="lower right", fontsize=7.0, framealpha=0.92)

    # Right panel: Large-Nc 1/Nc^2 evolution of 1+-gs, 1+-ex1, 1--gs, 3+-gs, 2--gs!
    su_pts = {
        "1+- gs": [(3, 6.065, 0.040), (4, 5.956, 0.042), (5, 5.915, 0.045), (6, 5.847, 0.043), (8, 5.801, 0.038), (10, 5.776, 0.041), (12, 5.741, 0.060)],
        "3+- gs": [(3, 7.27, 0.12), (4, 7.03, 0.07), (5, 7.13, 0.07), (6, 7.067, 0.070), (8, 6.999, 0.070), (10, 7.035, 0.050), (12, 6.89, 0.10)],
        "1+- ex1": [(3, 7.82, 0.06), (4, 7.51, 0.08), (5, 7.62, 0.08), (6, 7.55, 0.09), (8, 7.43, 0.09), (10, 7.79, 0.13), (12, 7.48, 0.14)],
        "1-- gs": [(3, 8.31, 0.10), (4, 7.60, 0.09), (5, 7.62, 0.15), (6, 7.41, 0.13), (8, 7.09, 0.17), (10, 7.27, 0.17), (12, 7.50, 0.17)],
    }
    colors = {"1+- gs": "#1f77b4", "3+- gs": "#2ca02c", "1+- ex1": "#ff7f0e", "1-- gs": "#d62728"}
    fit_map = {"1+- gs": "1+-_gs", "3+- gs": "3+-_gs", "1+- ex1": "1+-_ex1", "1-- gs": "1--_gs"}
    xx = np.linspace(0.0, 0.12, 50)
    for lbl, pts in su_pts.items():
        x = [1.0 / (n * n) for n, _, _ in pts]
        y = [v for _, v, _ in pts]
        e = [s for _, _, s in pts]
        ax2.errorbar(x, y, yerr=e, fmt="o", color=colors[lbl], ms=4.5, capsize=2.5, label=f"{lbl}")
        f = t4["large_N_fits"][fit_map[lbl]]
        ax2.plot(xx, f["c0_inf"] + f["c1_slope"] * xx, "-", color=colors[lbl], alpha=0.65, lw=1.2)
    # Mark pure-linear Hall-Post lower bound for H_3g(alpha_s=0)
    hp0 = t2["theorem_2b_herbst_hall_post"]["hall_post_3e0_pure_linear_delta"]
    ax2.axhline(hp0, color="#8c564b", ls="--", lw=1.2, label=rf"HP bound ($\alpha_s=0$): {hp0:.2f}")
    ax2.set_xlabel(r"$1 / N_c^2$")
    ax2.set_ylabel(r"Continuum mass $M / \sqrt{\sigma}$")
    ax2.set_title(r"(b) Large-$N_c$ Evolution & $1^{--}/1^{+-*}$ Crossing")
    ax2.set_xlim(-0.004, 0.122)
    ax2.set_ylim(5.25, 8.70)
    ax2.grid(alpha=0.3)
    ax2.legend(loc="lower center", frameon=True, fontsize=7.4, ncol=3)

    fig.tight_layout()
    fig.savefig("figures/fig2_convergence_and_bounds.png")
    plt.close(fig)


def fig3_dalitz_node_and_eb(t4):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.5))
    # Left: Dalitz triangle slice w1 + w2 + w3 = 3 of |K_1|^2 = |1 + e^{-i phi23} + e^{i phi13}|^2!
    N = 320
    xs = np.linspace(-1.0, 1.0, N)
    ys = np.linspace(-2.0 / math.sqrt(3), 1.0 / math.sqrt(3), N)
    X, Y = np.meshgrid(xs, ys)
    # Barycentric coordinates on w1 + w2 + w3 = 3, physical triangle w_i in (0, 3/2):
    #   w1=0, w2=w3=1.5 -> (0, -2/sqrt(3)); w2=0 -> (1, 1/sqrt(3)); w3=0 -> (-1, 1/sqrt(3)).
    w1 = 1.0 + (math.sqrt(3) / 2.0) * Y
    w2 = 1.0 - (math.sqrt(3) / 4.0) * Y - 0.75 * X
    w3 = 1.0 - (math.sqrt(3) / 4.0) * Y + 0.75 * X
    valid = (w1 > 0.0) & (w2 > 0.0) & (w3 > 0.0) & (w1 < 1.5) & (w2 < 1.5) & (w3 < 1.5)
    c13 = np.where(valid, np.clip((w2**2 - w1**2 - w3**2) / np.maximum(2 * w1 * w3, 1e-12), -1.0, 1.0), 0.0)
    c23 = np.where(valid, np.clip((w1**2 - w2**2 - w3**2) / np.maximum(2 * w2 * w3, 1e-12), -1.0, 1.0), 0.0)
    e13 = c13 + 1j * np.sqrt(np.maximum(0.0, 1.0 - c13**2))
    e23 = c23 + 1j * np.sqrt(np.maximum(0.0, 1.0 - c23**2))
    K1sq = np.where(valid, np.abs(1.0 + e13 + np.conj(e23)) ** 2, np.nan)
    kmax = float(np.nanmax(K1sq))
    im = ax1.pcolormesh(X, Y, K1sq, shading="auto", cmap="viridis", vmin=0.0, vmax=max(1.0, math.ceil(kmax * 10) / 10))
    cbar = fig.colorbar(im, ax=ax1, fraction=0.046, pad=0.04)
    cbar.set_label(r"$|K_1(w_1,w_2,w_3)|^2$")
    ax1.plot([-1, 1, 0, -1], [1 / math.sqrt(3), 1 / math.sqrt(3), -2 / math.sqrt(3), 1 / math.sqrt(3)], "k-", lw=1.1)
    ax1.plot(0, 0, "r*", ms=13, label=r"Node ($w_1=w_2=w_3$): $|K_1|^2=0$")
    ax1.set_aspect("equal")
    ax1.set_xlim(-1.08, 1.08)
    ax1.set_ylim(-1.26, 0.72)
    ax1.set_xlabel("Dalitz x")
    ax1.set_ylabel("Dalitz y")
    ax1.set_title(r"(a) $A_2'$ ($|\mu|=1$) Forced Node at Equilateral Center")
    ax1.legend(loc="lower center", bbox_to_anchor=(0.5, 0.01), fontsize=7.5, framealpha=0.92)

    # Right: GEVP 2-state detectability contour for dE = 0.1507 sqrt(sigma) (AT2020 1+-)
    E1 = t4["gevp_detectability"]["E1_sqrt_sigma"]
    E2 = t4["gevp_detectability"]["E2_sqrt_sigma"]
    eps = np.logspace(-3, -0.3, 120)
    sig_rel = np.logspace(-5, -1, 120)
    EP, SG = np.meshgrid(eps, sig_rel)
    # 3-sigma GEVP detection boundary at t*sqrt(sigma) = 0.3, 0.5, 0.8
    for tval, col, ls in [(0.3, "#1f77b4", "-"), (0.5, "#ff7f0e", "--"), (0.8, "#d62728", ":")]:
        ax2.plot(eps, eps * math.exp(-E2 * tval) / 3.0, color=col, ls=ls, lw=1.8,
                 label=rf"$3\sigma$ GEVP limit at $t\sqrt{{\sigma}}={tval}$")
    ax2.fill_between(eps, 1e-5, eps * math.exp(-E2 * 0.5) / 3.0, color="#ff7f0e", alpha=0.10)
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(1e-3, 0.5)
    ax2.set_ylim(1e-5, 5e-2)
    ax2.set_xlabel(r"Operator overlap onto orthogonal $1^{+-}$ partner, $\varepsilon = |c_2|^2$")
    ax2.set_ylabel(r"Required correlator noise $\sigma_C / C(0)$")
    ax2.set_title(rf"(b) GEVP Detectability ($E_1={E1:.3f},\, E_2={E2:.3f}\sqrt{{\sigma}}$)")
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend(loc="upper left", fontsize=7.8)

    fig.tight_layout()
    fig.savefig("figures/fig3_dalitz_node_and_eb.png")
    plt.close(fig)


def main():
    os.makedirs("figures", exist_ok=True)
    t2 = json.load(open("data/results_t2.json"))
    t4 = json.load(open("data/results_t4.json"))
    cpp = json.load(open("data/cpp_results.json"))
    fig1_spectrum_audit(t4, cpp)
    fig2_convergence_and_bounds(t2, t4, cpp)
    fig3_dalitz_node_and_eb(t4)
    print("FIGURES OK: fig1_spectrum_audit.png, fig2_convergence_and_bounds.png, fig3_dalitz_node_and_eb.png")


if __name__ == "__main__":
    main()
