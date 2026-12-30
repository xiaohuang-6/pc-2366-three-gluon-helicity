# PC-2366: Additional Low-Lying $C$-Odd States in the Three-Gluon Helicity Spectrum

**Verdict:** Honest **partial result** on [PC-2366 (`PC-002366`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2366).

This repository delivers four verified analytical and numerical theorems, the **complete constant-seed symmetric-$\Psi$ Table VI generalized complex Hermitian eigenproblem** $H v = E S v$ across all six $J^{PC}$ channels ($J = 1, 2, 3$; **all three independent $A_2''$ states** `A2ppA`, `A2ppB`, `A2ppC` per $|\mu| \ge 1$; `J=1`: `6×6`, `J=2`: `8×8`, `J=3`: `14×14`), an **exact $T$-real symmetry theorem**, a **basis and multi-Gaussian (`1G -> 2G -> 3G`) convergence study with an explicitly stated model-side uncertainty budget**, a zero-dependency ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Werror`) cross-check, three figures, and a dynamic primary-source audit (`14` calculated checks, `15` manually read items).

## Key Results (`iter110` Complete Sym-$\Psi$ Basis & Requalified Uncertainty)

1. **Exact rank-4 completeness for every $|\mu| \ge 1$ (`A2p, A2ppA, A2ppB, A2ppC`).** Checking all four helicity seeds proves the constant-seed symmetric-$\Psi$ Table VI subspace has rank `4` for every $m \ge 1$ — `A2ppB_m` (requested in `revision-2`) is the $T$-conjugate partner of `A2ppA_m`, and **`A2ppC_m` (seed `++-`, missed by both Table VI and `revision-2`)** is a third independent $T$-invariant state that carries the **single largest ground-state Mulliken weight (`35.6%–42.8%`)** in $J = 1, 2$. Under the $i^m$-phased unitary $U_T$, **both $H$ and $S$ become exact real symmetric (`max|Im(H_T)| <= 1.78e-15`, `max|Im(S_T)| <= 2.04e-16`)**.
2. **Exact `5×5` match to `revision-2` at `jmax = 12` plus `6×6` (`A2ppC_1`):**
   - `1+-` `(0.30, 1.80)`: `4×4 = 9.1915 -> 5×5 = 9.0114 -> 6×6 = 8.8138` (`E1 = 10.0434`).
   - `1--` `(0.30, 1.75)`: `4×4 = 9.3953 -> 5×5 = 9.2679 -> 6×6 = 8.9769` (`E1 = 10.0541`).
3. **Complete `6×6 / 8×8 / 14×14` spectrum at optimal `(a, b)` (`jmax = 22`, `scipy.linalg.eigh(H, S)` diff `<= 4.99e-9`, `cond(S) <= 24.61`, with stated model-side uncertainty and requalified `z_qual` vs `AT2020`/`AT2021`):**
   - **`1+-` (`6×6`, `0.22, 1.40`):** `8.7745 ± 0.0655`, `E1 = 10.1361 ± 0.1569` (`1+-*/1+- = 1.1552 ± 0.0198`, `z_qual = 5.65` vs `AT2020` / `6.22` vs `SU(∞)`; raw `z_lat = 10.29 / 12.49`).
   - **`1--` (`6×6`, `0.20, 1.35`):** `8.9311 ± 0.0647` (`1--/1+- = 1.0178 ± 0.0106`, `z_qual = 16.33` vs `AT2020` / `10.78` vs `SU(∞)`).
   - **`2+-`, `2--` (`8×8`, `0.22, 1.45`):** `9.7466 ± 0.0481` (`1.1108x`, `z_qual = 13.71`) and `9.7912 ± 0.0507` (`1.1159x`, `z_qual = 7.69`; **`2+- < 2--` inverted**).
   - **`3+-`, `3--` (`14×14`):** `10.1622 ± 0.0863` (`1.1581x`, `z_qual = 1.62`) and `9.7086 ± 0.0855` (`1.1064x`, `z_qual = 11.75` below LB; **`3--/3+- = 0.9554` inversion**).
   - **`1+-/0++`:** `2.1335 ± 0.1001` (SGA, `z_qual = 3.48`) / `2.2323 ± 0.0167` (conv8, `z_qual = 19.49` vs `AT2020` / `17.51` vs `SU(∞)`).
4. **Convergence & honest scope:** `1G -> 2G -> 3G` (`jmax=20`, `18×18`, `res <= 3.48e-14`) lowers `1+-`/`1--` by `-0.56% / -0.54%` (`E1`: `-1.49% / -1.67%`); `1G -> 2G` lowers `2+-`/`2--` by `-0.23% / -0.28%`; `jmax = 20 -> 32` shifts `J=1` by `+0.13%`. Model eigenvalues are **not** exact bounds; non-symmetric-$\Psi$ states, 4G+/anisotropic tails, three-body forces, and continuum Yang–Mills non-existence remain strictly open.
5. **Theorems 1–2 & audit:** Exact $|\Delta Q_D| = 6$ parity-degeneracy obstruction, Dalitz node (`|K_1|^2 = 9/4 r^2`), `7.46 σ` large-$N_c$ drop in `1--`, and `10/14` flagged dynamic PDF checks (`AUD-01a/b`, `AUD-09`, `AUD-12`).

## Quick Start

```bash
./verify.sh
```

`verify.sh` caps all 6 thread variables to `1`, checks literal `exit 2` refusal of `python3 -O` and `PYTHONOPTIMIZE=1`, builds & executes `src/crosscheck.cpp` with `-std=c++17 -O2 -Wall -Wextra -Werror`, runs Theorems 1–4, literature audit, figure generation, **`52/52`** adversarial tamper/control tests, checks Markdown/math/leak hygiene (`PYC_COUNT=0`, `LEAK_HITS=0`, `MD_ERRS=0`), and verifies `manifest.json` SHA-256 digests. Optional multi-core execution uses `./build/crosscheck shard <name>` across 41 independent single-core units stitched verbatim into `data/cpp_results.json`.

## Layout

- `proof.md` — full proofs, basis progression, convergence studies, requalified lattice comparisons, and honest scope
- `src/crosscheck.cpp` — zero-dependency ISO C++17 2g/3g multi-Gaussian generalized complex Hermitian solver
- `scripts/prove_theorem_{1,2,3,4}.py` — symbolic/Arb/mpmath/NumPy/SciPy theorem & uncertainty-budget scripts
- `scripts/audit_literature.py` — dynamic zero-hardcoded-boolean primary-source audit
- `scripts/make_figures.py` — generates `figures/fig{1,2,3}_*.png`
- `scripts/tamper_tests.py` — 52 adversarial, negative, truncation, null, Hermitian, basis/radial-monotonicity, uncertainty, and manifest tests
- `scripts/check_md_hygiene.py`, `scripts/build_manifest.py` — hygiene & SHA-256 manifest tools
- `data/*.json`, `figures/*.png`, `manifest.json` — verified deterministic outputs
- `log.md`, `trace/events.jsonl` — chronological bug-catch log & redacted `pc-trace/1` provenance

## License & Attribution

Code is licensed under Apache-2.0; text and data under CC BY 4.0 (see `LICENSE`). No third-party PDFs or `.tex` sources are redistributed. Author: Xiao Huang (Duke University, `xiaohuang-6`, ORCID `0000-0002-8680-7029`).
