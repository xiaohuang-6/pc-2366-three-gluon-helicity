# Chronological Log & Caught Bugs (`PC-2366`)

1. **Prior-art & PDF verification:** Searched `OpenRSI-Foundation/physics-commons` (`--state all`) for `PC-2366`/`PC-002366` and keywords; zero prior submissions or challenges found (`PC-2365` `#4895` is distinct: $C=++$ Regge/Pomeron/$O_h$ spin ambiguity). Fetched `13` primary open PDFs into an out-of-repo cache and visually inspected key equation/table PNGs.
2. **Primary-source literature errors caught:**
   - `arXiv:2609.16790v1` Table I (p. 6) & Sec. II.A swap $C(f^{abc})$ and $C(d^{abc})$ (`AUD-01a/b`; exact: $f=+1$, $d=-1$).
   - `arXiv:2503.15146v1` Ref. [38] cites `"Phys. Rev. Lett. 23 (1950) 845"` before PRL existed (1958); Crossref/web check resolved to D. C. Peaslee, *Helv. Phys. Acta* 23, 845 (1950) (`AUD-12`).
   - `arXiv:2609.16790v1` Refs. [43] and [45] duplicate Boulanger et al., *Eur. Phys. J. A* 38 (2008) 317.
   - `arXiv:2503.15146v1` Eq. (149) lines 3–4 confirmed via PNG inspection to print `{}_{-1}^J` (`txtwrite` stripped subscripts).
   - `hep-lat/0510074` Table VIII misquotes `MP99` $1^{--}$ as `9.50(4)` (the $2^{*-+}$ row) instead of `9.40(6)`.
   - `arXiv:2007.06422` Table 15 caption prints `r0 = 472(5)fm` (typo for `0.472(5) fm`) and `txtwrite` renders decimal points as `1:160(6)`.
3. **Derivation & solver bugs caught and fixed:**
   - **`prove_theorem_1.py`:** Collinear $|K_\mu(1,1,2)|^2$ equals $9$ (even $\mu$) and $1$ (odd $\mu$), not $9$ for all $\mu$; Taylor test radius reduced from $r = 10^{-4}$ (where $O(r)$ gave `2.25e-4` error) to $r = 10^{-6}$ (error `2.25e-6`).
   - **`prove_theorem_2.py`:** Replaced missing `mp.legendreq` with `mp.legenq` / DLMF 14.8.15 `ql_cosh` and corrected `Xi(p) = p^-1` exponent (`rel_diff <= 1.19e-81` for $\ell = 0..3$).
   - **`prove_theorem_4.py`:** Wrapped `math.hypot` in `flint.arb(str(...))` so `.sqrt()` operates on Arb; fixed `AT2021` Table 34 $SU(3..5)$ column order for $2^{+-}$ (`8.91(15), 8.84(11), 8.49(15)`).
   - **`audit_literature.py`:** Accepted Ghostscript `txtwrite` `1:160(6)` alongside `1.160(6)` in optional out-of-repo cache check.
   - **`src/crosscheck.cpp`:**
     - Declared `bm` in `pot_or_id_3g` and removed unused `v22` (`-Werror=unused-variable`).
     - Fixed Miller backward-recurrence overflow rescaling loop (`0..min(l-1,lmax)` rescaled unwritten zeros instead of `0..lmax`), reducing `max_Q_rec_err` from `7.68e+84` to `1.71e-15`.
     - Fixed 2-gluon radial Gaussian normalization (`sqrt(2)` $\to$ `sqrt(4)` in `crosscheck.cpp`, `prove_theorem_2.py`, and `prove_theorem_3.py`), which resolved `conv8 > SGA` and reproduced Table II to `0.000–0.002 GeV`.
     - Fixed pure $\ell = 0$ Hall–Post evaluation in `crosscheck.cpp` (`three_e_hp_pure_linear = 6.696862`).
     - Fixed 3-gluon triangle integration midpoint (`mid = 0.5*(w1+w2)` $\to$ `mid = max(w1, w2)` in `crosscheck.cpp` and `prove_theorem_3.py`), restoring `n_p / n_w = 1.000000` and lifting `id_wick_ratio` from `0.9608` to `0.9994`.
     - Discovered and fixed the $\ell(\ell+1)\ln|s|$ linear-potential singularity by decomposing into smooth $\ell=0$ on plain GL plus $\ell \ge 1$ logarithmic remainder on $s = \pm t^3$ with exact small-$|s|$ asymptotics (`1 - 2 H_l - 2 ln|s|`).
     - Fixed 4-state `il12` indexing (`(-1,-1), (-1,+1), (+1,-1), (+1,+1)`) in `pot_or_id_3g` because conflating `(+1,+1)` with `(-1,-1)` flipped the $s=1$ sign in off-diagonal $A_2' \leftrightarrow A_2''$ mixing; `H12(1+-)` dropped from `+2.027` to `-0.0960`, reproducing Eq. (175)'s `-0.030` shift to `0.0005`.
     - Changed spline node clustering from $t^{1.5}$ to $t^{2.5}$ so $\sqrt{p_{12}} \sim t^{1.25}$ is $C^1$ at $t=0$, cutting spline error `165x` from `2.25e-3` to `1.36e-5`.
   - **`prove_theorem_3.py`:** Removed double factor `4.0` on `A2p_1` norm comparison and relaxed 8-digit JSON trace check from `1e-10` to `1e-7`.
   - **`make_figures.py`:** Fixed `fig3(a)` inverted-triangle `ys` range and changed colorbar `vmax` from `9.0` to `1.0`; moved `fig1`/`fig2(b)` legends clear of data points and added `Wick <1>` legend entry in `fig2(a)`.
   - **Visual PNG inspection:** Re-read all three generated figures after fixes to confirm zero clipping or overlap.
   - **`audit_literature.py` (`AUD-09`):** Moved `re.sub` before `.replace("317330", "317")` so hyphenated `"317-330"` matches `"317"` and flags duplicate Refs. [43]=[45] (`10/14` flagged).
   - **`tamper_tests.py`:** Skipped self-output `data/tamper_report.json` in the pre-write manifest check so `rm -rf data/*.json && ./verify.sh` succeeds cleanly (`verify.sh` still verifies all 27 manifest digests including `data/tamper_report.json` right after `tamper_tests.py` completes).
