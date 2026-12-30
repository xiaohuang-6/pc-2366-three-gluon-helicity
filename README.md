# PC-2366: Additional Low-Lying $C$-Odd States in the Three-Gluon Helicity Spectrum

**Verdict:** Honest **partial result** on [PC-2366 (`PC-002366`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2366).

This repository delivers four verified analytical and numerical theorems, the first explicit computation of the six omitted $|\Psi; A_2''; |\mu|=1; J^{\mp-}\rangle$ ($J = 1, 2, 3$) states in Chevalier & Mathieu (`arXiv:2503.15146v1`), a zero-dependency ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Werror`) independent cross-check, three figures, and a dynamic primary-source audit (`14` calculated checks, `15` manually read items).

## Key Results

1. **Omitted $A_2''(|\mu|=1)$ states worsen — not fix — the lattice deficits.** Because $A_2'(|\mu|=1)$ has a forced isotropic quadratic node $|K_1|^2 = \frac{9}{4} r^2 + O(r^3)$ at the equilateral peak while $A_2''(|\mu|=1)$ is nodeless (Theorem 1), all six omitted states drop `1.54–2.49 sqrt(sigma)` (`12%–18%`) below $A_2'(|\mu|=1)$: `1+-` at `10.1230` (a third ultra-low `1+-`, `0.67%` above `10.0553`), `1--` at `10.3054` (`1.025x` vs `AT2020` `1.3702x`), `2+-` at `11.3173` (`1.126x` vs `1.4411x`), `2--` at `11.2698`, `3--` at `11.9386`, and `3+-` at `12.0440`.
2. **Exact $|\Delta Q_D| = 6$ parity-degeneracy obstruction (Theorem 2A).** Any 1- or 2-body operator obeys $\langle +++ | H_{\le 2} | --- \rangle \equiv 0$, forcing exact parity degeneracy across all $A_2'$ states. Breaking it requires genuine 3-body helicity-flip / $\mathbf{E}$–$\mathbf{B}$ dynamics (Theorem 2C).
3. **Exact $\ell(\ell+1)\ln|s|$ quadrature bias & $\mu = 0$ parity inversion (Theorem 3).** Splitting the logarithmic singularity in $(z^2-1)Q'_\ell(z)$ resolves the `O(1/N_vbar)` downward bias in `arXiv:2503.15146v1`; $\mu = 0$ coupled $A_2' \oplus A_2''$ diagonalization reproduces Eq. (175) for $1^{+-}$ while inverting $1^{--}$ (`9.9051 < 10.0345`) and $3^{--}$ (`11.8944 < 12.0722`).
4. **Continuum lattice & primary-source audit (Theorem 4).** `AT2021` shows a `7.46 sigma` large-$N_c$ drop in $1^{--}$ (`8.31 -> 7.26 sqrt(sigma)`). Dynamic PDF auditing catches the swapped $f^{abc}/d^{abc}$ $C$-parities in `arXiv:2609.16790v1` Table I (`AUD-01a/b`), the mis-cited PRL 1950 journal in `arXiv:2503.15146v1` Ref. [38] (actual: *Helv. Phys. Acta* 23, 845, 1950; `AUD-12`), and the duplicate Refs. [43]=[45] in `arXiv:2609.16790v1`.

## Quick Start

```bash
./verify.sh
```

`verify.sh` checks literal `exit 2` refusal of `python3 -O` and `PYTHONOPTIMIZE=1`, builds & executes `src/crosscheck.cpp` with `-std=c++17 -O2 -Wall -Wextra -Werror`, runs all theorem/audit/figure scripts with `python3 -B`, executes `39/39` adversarial tamper/control tests, checks Markdown/math/leak hygiene (`PYC_COUNT=0`, `LEAK_HITS=0`, `MD_ERRS=0`), and verifies `manifest.json` SHA-256 digests.

## Layout

- `proof.md` — full proofs, tables, audit summary, and honest scope
- `src/crosscheck.cpp` — zero-dependency ISO C++17 2g/3g helicity solver
- `scripts/prove_theorem_{1,2,3,4}.py` — symbolic/Arb/mpmath theorem scripts
- `scripts/audit_literature.py` — dynamic zero-hardcoded-boolean primary-source audit
- `scripts/make_figures.py` — generates `figures/fig{1,2,3}_*.png`
- `scripts/tamper_tests.py` — 39 adversarial, negative, truncation, null, and manifest tests
- `scripts/check_md_hygiene.py`, `scripts/build_manifest.py` — hygiene & SHA-256 manifest tools
- `data/*.json`, `figures/*.png`, `manifest.json` — verified deterministic outputs
- `log.md`, `trace/events.jsonl` — chronological bug-catch log & redacted `pc-trace/1` provenance

## License & Attribution

Code is licensed under Apache-2.0; text and data under CC BY 4.0 (see `LICENSE`). No third-party PDFs or `.tex` sources are redistributed. Author: Xiao Huang (Duke University, `xiaohuang-6`, ORCID `0000-0002-8680-7029`).
