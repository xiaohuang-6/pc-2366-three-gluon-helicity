# PC-2366: Additional Low-Lying $C$-Odd States in the Three-Gluon Helicity Spectrum

**Verdict:** Honest **partial result** on [PC-2366 (`PC-002366`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2366).

This repository delivers four verified analytical and numerical theorems, the **complete symmetric-$\Psi$ Table VI complex Hermitian diagonalization** across all six $J^{PC}$ channels ($J = 1, 2, 3$; all allowed $|\mu| = 0, \dots, J$, with the exact complex Eq. (143) phase of `arXiv:2503.15146v1`), a zero-dependency ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Werror`) independent cross-check, three figures, and a dynamic primary-source audit (`14` calculated checks, `15` manually read items).

## Key Results (`iter103` Complete-Basis Update)

1. **Complete Table VI basis (`|\mu| = 0..J`) is irreducibly complex Hermitian ($H = H^\dagger$).** Retaining the exact complex phase $e^{i\frac{\pi}{2}((\lambda_2-\bar\lambda_2)+(\bar\lambda_1-\lambda_1)+(\bar\mu-\mu))}$ of Eq. (143) yields `herm_err <= 3.71e-15`, `eig_resid <= 1.12e-14`, `ov_off = 0`, `Py/C++17 <= 1.00e-8`, and nonzero gauge-invariant Wilson-loop phases (`max|sin φ| = 0.134–1.000`). Across `jmax = 22` (checked to `32` for $J=1$ and `26` for $J=2,3$):
   - **`1+-` (`4×4`):** `E0 = 9.2327` (re-only `9.4474`), `E1 = 10.0710` (`1+-*/1+- = 1.0908` vs `AT2020` `1.2894`, `15.22 σ` SU(3) / `18.15 σ` SU(∞)).
   - **`1--` (`4×4`):** `E0 = 9.4343` (re-only `9.6182`) — the $\mu=0$ `1-- < 1+-` inversion disappears (`1--/1+- = 1.0218` at `jmax=22`, `1.0217` at `jmax=32`), yet stays `18.53 σ` below `AT2020` (`1.3702`).
   - **`2+-`, `2--` (`4×4`, $|\mu|=1,2$):** `10.6150` (`1.1497x`, `13.27 σ` below `AT2020`) and `10.5988` (`1.1480x`, `7.02 σ` below `AT2020`).
   - **`3+-`, `3--` (`8×8`, $|\mu|=0,1,2,3$):** `10.5711` (`1.1450x`, `2.52 σ` below `AT2020`) and `10.3046` (`1.1161x`, `12.98 σ` below `AT2020` LB; `3-- < 3+-` inversion persists at `0.9748`).
   - **`1+-/0++`:** `2.2449` (SGA) / `2.3488` (conv8) vs `AT2020` `1.7812(161)`.
2. **Honest scope:** Single-Gaussian, shared-$(a, b)$, symmetric-$\Psi$ Table VI basis (with `J=1` unequal-$(a,b)$ check giving `+0.0254` / `+0.0360`); full multi-Gaussian/non-symmetric-$\Psi$ states and continuum Yang–Mills non-existence remain open.
3. **Exact $|\Delta Q_D| = 6$ parity-degeneracy obstruction (Theorem 2A) & Dalitz-Node Theorem (Theorem 1).** Any $\le 2$-body operator leaves $A_2'$ strictly parity-degenerate. The isotropic quadratic node $|K_1|^2 = \frac{9}{4} r^2 + O(r^3)$ explains why `A2'(1,2)` carry `<0.04%` ground-state weight while nodeless `A2''` and `A2'(3)` (`|K_3|^2=9`) dominate.
4. **Continuum lattice & primary-source audit (Theorem 4 & `audit_literature.py`).** `AT2021` shows a `7.46 σ` large-$N_c$ drop in `1--`. Dynamic PDF auditing flags `10/14` checks including swapped $f^{abc}/d^{abc}$ $C$-parities (`AUD-01a/b`), mis-cited PRL 1950 Ref. [38] (`AUD-12`), and duplicate Refs. [43]=[45] (`AUD-09`).

## Quick Start

```bash
./verify.sh
```

`verify.sh` caps all 6 thread variables to `1`, checks literal `exit 2` refusal of `python3 -O` and `PYTHONOPTIMIZE=1`, builds & executes `src/crosscheck.cpp` with `-std=c++17 -O2 -Wall -Wextra -Werror`, runs Theorems 1–4, literature audit, figure generation, `45/45` adversarial tamper/control tests, checks Markdown/math/leak hygiene (`PYC_COUNT=0`, `LEAK_HITS=0`, `MD_ERRS=0`), and verifies `manifest.json` SHA-256 digests.

## Layout

- `proof.md` — full proofs, Hermitian matrices, tables, audit summary, and honest scope
- `src/crosscheck.cpp` — zero-dependency ISO C++17 2g/3g complex Hermitian helicity solver
- `scripts/prove_theorem_{1,2,3,4}.py` — symbolic/Arb/mpmath/NumPy/SciPy theorem scripts
- `scripts/audit_literature.py` — dynamic zero-hardcoded-boolean primary-source audit
- `scripts/make_figures.py` — generates `figures/fig{1,2,3}_*.png`
- `scripts/tamper_tests.py` — 45 adversarial, negative, truncation, null, complex-Hermitian, and manifest tests
- `scripts/check_md_hygiene.py`, `scripts/build_manifest.py` — hygiene & SHA-256 manifest tools
- `data/*.json`, `figures/*.png`, `manifest.json` — verified deterministic outputs
- `log.md`, `trace/events.jsonl` — chronological bug-catch log & redacted `pc-trace/1` provenance

## License & Attribution

Code is licensed under Apache-2.0; text and data under CC BY 4.0 (see `LICENSE`). No third-party PDFs or `.tex` sources are redistributed. Author: Xiao Huang (Duke University, `xiaohuang-6`, ORCID `0000-0002-8680-7029`).
