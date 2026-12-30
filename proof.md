# PC-2366 — Additional Low-Lying $C$-Odd States in the Three-Gluon Helicity Spectrum

**Problem:** [PC-2366 (`PC-002366`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2366) — *"Are extra three-gluon particle states predicted by a simple model real, or are they artifacts that lattice calculations correctly omit?"*
**Honest verdict:** **Partial result.** Whether any additional low-lying $C = -1$ glueball states exist in continuum $SU(3)$ Yang–Mills theory (beyond the established spectrum of `AT2020`, `AT2021`, `MP99`, and `C06`) remains strictly **open** and requires high-statistics continuum lattice QCD with enlarged $\mathbf{E}$- and $\mathbf{B}$-rich $d^{abc}$ operator bases and multi-operator GEVP resolution.

This revised (`iter110`) work delivers **four verified analytical and numerical theorems**, the **complete constant-seed symmetric-$\Psi$ Table VI generalized complex Hermitian eigenproblem** $H v = E S v$ for all six $J^{PC}$ channels ($J = 1, 2, 3$; $P = \pm$; **all allowed $|\mu| = 0, \dots, J$**, including **all three independent $A_2''$ states** `A2ppA`, `A2ppB`, and `A2ppC` per $|\mu| \ge 1$: `J=1`: `6×6`, `J=2`: `8×8`, `J=3`: `14×14`), an **exact time-reversal ($T$) reality theorem** reducing every complete $(H, S)$ pair to real symmetric form to `<= 1.78e-15`, a **basis and multi-Gaussian radial convergence study (`1G -> 2G -> 3G` for `J=1`, `1G -> 2G` for `J=2`) with an explicitly stated model-side uncertainty budget**, a **zero-dependency ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Werror`) cross-check** verified against `scipy.linalg.eigh(H, S)` to `<= 4.99e-9`, and a **dynamic primary-source audit** (`14` calculated checks with `10` flagged discrepancies, `0` hardcoded booleans, plus `15` manually read items) across `13` primary PDFs.

## Headline Finding (Complete Constant-Seed Symmetric-$\Psi$ Basis, `iter110`)

Following reviewer feedback on `#14807` (`#issuecomment-8226598711`, `revision-2`), checking the full $S_3 \times \Pi$ orbits of all four helicity seeds (`+++, -++, +-+, ++-`) for symmetric radial functions $\Psi(\omega_1, \omega_2, \omega_3)$ reveals that **for every $|\mu| = m \ge 1$, the constant-seed subspace has rank `4`, not `2` or `3`**:

- **`A2p_m` (printed in Table VI, seed `+++`):** $T$-invariant.
- **`A2ppA_m` (printed in Table VI, seed `-++`):** $+\mu$ block $|{-++}\rangle + e^{-im\varphi_{23}}|{++-}\rangle + e^{+im\varphi_{13}}|{+-+}\rangle$; $-\mu$ block $-(-1)^{J+m}(|{+-+}\rangle + e^{-im\varphi_{13}}|{++-}\rangle + e^{+im\varphi_{23}}|{-++}\rangle)$ (+ `sgn *` helicity flips, `sgn = P(-1)^m`).
- **`A2ppB_m` (requested in `revision-2`, seed `+-+`):** $+\mu$ block $|{+-+}\rangle + e^{+im\varphi_{13}}|{++-}\rangle + e^{-im\varphi_{23}}|{-++}\rangle$; $-\mu$ block $-(-1)^{J+m}(|{-++}\rangle + e^{+im\varphi_{23}}|{++-}\rangle + e^{-im\varphi_{13}}|{+-+}\rangle)$ (+ `sgn *` helicity flips). **$T$-conjugate partner of `A2ppA_m`.**
- **`A2ppC_m` (third independent state missed by both Table VI and `revision-2`, seed `++-`):** $+\mu$ block $|{++-}\rangle + e^{+im\varphi_{13}}|{-++}\rangle + e^{-im\varphi_{23}}|{+-+}\rangle$; $-\mu$ block $-(-1)^{J+m}(|{++-}\rangle + e^{-im\varphi_{13}}|{-++}\rangle + e^{+im\varphi_{23}}|{+-+}\rangle)$ (+ `sgn *` helicity flips). **$T$-invariant.**

All four satisfy `arXiv:2503.15146v1` Eqs. (86a–c) (`max_err = 8.08e-16`), Table VI parity (`0.00`), and exact rank `4` across all $J = 1, 2, 3$, $P = \pm 1$, $m = 1, \dots, J$ (`data/results_t1.json`). At the equilateral point $\omega_1 = \omega_2 = \omega_3$, `A2p_1` vanishes while `A2ppA_1`, `A2ppB_1`, and `A2ppC_1` all survive with $|\psi|^2 = 1.0$. Because the three `A2''` states are **non-orthogonal** with complex Hermitian overlap $S = S^\dagger$ (`cond(S) = 23.20–24.61`, strictly positive definite), the generalized complex Hermitian eigenproblem $H v = E S v$ must be solved via complex Cholesky factorization (`gen_herm_eig_sorted` in [`src/crosscheck.cpp`](src/crosscheck.cpp), cross-checked against `scipy.linalg.eigh(H, S)` to `<= 4.99e-9`).

Key findings (`jmax = 22`, exact smooth+log split; optimal $(a, b)$ minima found via `opt110` interior basin searches):

- **Exact reproduction of reviewer's `5×5` check at `jmax = 12` (`(0.30, 1.80)` / `(0.30, 1.75)`), plus `6×6` (`A2ppC_1`):**
  - `1+-`: `4×4 = 9.1915` → **`5×5 = 9.0114`** (`-0.1801`; reviewer `9.19 -> 9.01`) → **`6×6 = 8.8138`** (`-0.1976` additional, `-0.3777` total; `E1: 10.0520 -> 10.0472 -> 10.0434`).
  - `1--`: `4×4 = 9.3953` → **`5×5 = 9.2679`** (`-0.1274`; reviewer `9.40 -> 9.27`) → **`6×6 = 8.9769`** (`-0.2910` additional, `-0.4184` total; `E1: 10.1024 -> 10.0668 -> 10.0541`).
- **Exact time-reversal reality theorem restored:** Whereas the incomplete `4×4 / 4×4 / 8×8` basis of `iter103` broke $T$-conjugacy (omitting `A2ppB_m`), the complete `6×6 / 8×8 / 14×14` basis is closed under $T$. Applying the unitary $U_T$ that multiplies each $|\mu|=m$ block by $i^m$ and transforms `(A2ppA_m, A2ppB_m)` into `((A+B)/√2, i(A-B)/√2)` renders **both $H$ and $S$ real symmetric to machine precision** (`max|Im(U_T† H U_T)| <= 1.78e-15`, `max|Im(U_T† S U_T)| <= 2.04e-16`), and gives exact equal Mulliken weights $w(\mathrm{A2''A}_m) \equiv w(\mathrm{A2''B}_m)$ in every eigenstate!
- **Complete `6×6 / 8×8 / 14×14` spectrum at optimal `(a, b)` (`jmax = 22`, with stated model-side uncertainty from convergence studies):**
  - **$1^{+-}$ (`6×6`, `(0.22, 1.40)`):** `E0 = 8.7745 ± 0.065`, `E1 = 10.1361 ± 0.157`. `A2ppC_1` carries the **single largest ground-state Mulliken weight (`39.2%`)**, alongside `A2pp_0` (`35.9%`), `A2ppA_1 = A2ppB_1` (`11.1%` each), `A2p_0` (`2.8%`), and `A2p_1` (`0.04%`). The excited `1+-*` is `95.8% A2p_0` and sits at **`1.1552 ± 0.0198 × E0`** (up from `1.0908` in the incomplete `4×4` basis, vs `AT2020` `1.2894(131)`).
  - **$1^{--}$ (`6×6`, `(0.20, 1.35)`):** `E0 = 8.9311 ± 0.065`, `E1 = 10.1675` (`A2ppC_1 = 42.8%`, `A2pp_0 = 41.3%`). **`1--/1+- = 1.0178 ± 0.0106`** (vs `AT2020` `1.3702(188)` and `SU(∞)` `1.2604(199)`).
  - **$2^{+-}, 2^{--}$ (`8×8`, `(0.22, 1.45)`):** `2+-` drops to **`9.7466 ± 0.048`** (`1.1108 ± 0.0099 × E0`) and `2--` to **`9.7912 ± 0.051`** (`1.1159 ± 0.0101 × E0`), **inverting $2^{+-} < 2^{--}$** (opposite to `AT2020`'s `+8.17%` splitting; `A2ppC_2` dominates at `37.7%` / `35.6%`).
  - **$3^{+-}, 3^{--}$ (`14×14`):** `3+-` at `(0.22, 1.45)` gives **`10.1622 ± 0.086`** (`1.1581 ± 0.0131 × E0`, consistent with `AT2020` `1.1987(213)` at `1.62 σ` qualified), while `3--` at `(0.16, 1.25)` (flat valley `0.16..0.22, 1.25..1.55`, `ΔE <= 0.008`) drops to **`9.7086 ± 0.086`** (`1.1064 ± 0.0128 × E0`, **`3--/3+- = 0.9554 ± 0.0117`**, opposite sign to `AT2020` LB `>= 1.184`).
  - **Ratio to $0^{++}$:** $M(1^{+-})/M(0^{++}) = \mathbf{2.1335 \pm 0.1001}$ (SGA) / **`2.2323 ± 0.0167`** (conv8) vs `AT2020` `1.7812(161)` and `SU(∞)` `1.8750(118)`.
- **Requalified interpretation & honest scope:** None of these variational estimates is an exact bound on the continuum glueball spectrum (and at finite `jmax`, Wick truncation drifts upward non-variationally). **Every lattice discrepancy in Theorem 4 is therefore reported twice**: once as a raw lattice-error-only residual (explicitly labeled *not* a hypothesis-test significance) and once with the stated model-side uncertainty budget (`jmax` tail + `1G -> 2G -> 3G` radial shift + Wick/quadrature residual + `(a, b)` grid resolution, combined conservatively in quadrature). Within this constant-seed symmetric-$\Psi$ two-body funnel model, the radial (`-0.54%` to `-0.56%` on `1+-`/`1--` `E0`, `-1.49%` to `-1.67%` on `E1`, `-0.23%` to `-0.28%` on `2+-`/`2--`) and `jmax` (`+0.10%` over `22 -> 32` for `J=1`, `+0.23%` to `+0.30%` over `12 -> 26` for `J=2,3`) shifts are **small compared with the large ratio gaps** in `1--/1+-`, `2+-/1+-`, `2--/1+-`, `3--/1+-`, `1+-*/1+-`, and `1+-/0++` (qualified `z = 5.65–19.49` against `AT2020`/`AT2021`, while `3+-/1+-` agrees within `1.62 σ`). However, **non-symmetric-$\Psi$ states (the full 8-dimensional $|\mu|\ge 1$ fiber with $\omega$-dependent coefficients), 4G+/anisotropic radial bases, $J \ge 4$ / $0^{--}$ states, three-body / $\mathbf{E}$–$\mathbf{B}$ dynamics, and continuum $SU(3)$ Yang–Mills non-existence remain strictly open**.

![Scale-free C-odd glueball spectrum: unmixed & complete sym-Psi Hermitian basis vs continuum lattice QCD](figures/fig1_spectrum_audit.png)

## Theorem 1 — Exact $S_3 \times \Pi$ Group Theory, Rank-4 Completeness, Dalitz Node, and $(\mathbf{E},\mathbf{B})$ Maps

Computed and verified in [`scripts/prove_theorem_1.py`](scripts/prove_theorem_1.py) $\to$ `data/results_t1.json`.

### 1.1 $SU(3)$ Charge Conjugation (`AUD-01`)

Using explicit Gell-Mann generators $T^a = \lambda^a / 2$ with charge-conjugation matrix $C_{ab} = 2\,\mathrm{Tr}[(-T^{a\top}) T^b]$ ($C^2 = I_8$):
- $\delta_{ab}$: $C(\delta) = +1$, max error `0.0`.
- $f_{abc} = -2i\,\mathrm{Tr}([T^a, T^b] T^c)$: $C(f) = +1$, $\sum f_{abc}^2 = 24.0$, max error `0.0`.
- $d_{abc} = 2\,\mathrm{Tr}(\{T^a, T^b\} T^c)$: $C(d) = -1$, $\sum d_{abc}^2 = 40/3$, max error `0.0`, $f \cdot d = 0.0$.

This contradicts `arXiv:2609.16790v1` Table I (p. 6) and Sec. II.A (which swap $C(f^{abc})$ and $C(d^{abc})$), and agrees with Boulanger et al. (`arXiv:0806.3174` Eqs. B2–B3) and Llanes-Estrada et al. (`hep-ph/0507205`).

### 1.2 $S_3$ Action, Equilateral Multiplicities, and Rank-4 Table VI Completeness

The transpositions $P_{12}, P_{13}, P_{23}$ from `arXiv:2503.15146v1` Eq. (86a–c) satisfy $P_{ij}^2 = 1$, $P_{12} P_{13} P_{12} = P_{23}$, and $(P_{12} P_{13})^3 = 1$ across `1,152` checked configurations (`J = 0..5`, max error `5.89e-15`, max angle-sum error `1.78e-15`).

Equilateral fiber multiplicities $(m_{A_1}, m_{A_2}, m_E)$ (`J = 0..6`, $\mu = 0..J$, $P = \pm 1$): $\mu=0$ odd $J$: `(2,0,1)`; $\mu=0$ even $J$: `(0,2,1)` (no symmetric $0^{\pm-}$ at $\mu=0$); $\mu \not\equiv 0 \pmod 3$: `(1,1,3)`; $\mu > 0, \mu \equiv 0 \pmod 3$: `(2,2,2)`.

For **symmetric radial functions $\Psi(\omega_1, \omega_2, \omega_3)$** and constant helicity-seed coefficients, the $S_3$-projected subspace spans:
- $m = 0$, odd $J$: rank `2` (`A2p_0`, `A2pp_0`); even $J$: rank `0`.
- **$m \ge 1$ (`m = 1, 2, 3`): exact rank `4`** (`A2p_m`, `A2ppA_m`, `A2ppB_m`, `A2ppC_m`) — yielding complete dimensions **`J=1: 6`**, **`J=2: 8`**, **`J=3: 14`**, verified across all $J=1,2,3$, $P=\pm 1$, $m=1..J$ with `max_s3_eq86_err = 8.08e-16`, `max_parity_err = 0.00e+00`, and exact antiunitary $T$-conjugacy (`T: (mu, l) -> (-mu, l)` with $-(-1)^{J+\mu} c^*$: `A2p_m -> A2p_m`, `A2ppC_m -> A2ppC_m`, `A2ppA_m <-> A2ppB_m`, `max_T_conjugacy_err = 0.00e+00`). Allowing $\omega$-dependent non-symmetric radial profiles opens the full 8-dimensional $m \ge 1$ fiber outside this span.

### 1.3 Dalitz-Node Theorem

The factor $K_\mu(\omega_1, \omega_2, \omega_3) = 1 + e^{-i\varphi_{23}\mu} + e^{i\varphi_{13}\mu}$ in `A2p_m` obeys $|K_\mu|^2 = 9$ for $\mu \equiv 0 \pmod 3$ and $0$ for $\mu \not\equiv 0 \pmod 3$ at the equilateral point (`max_err = 1.22e-29`), with exact isotropic quadratic expansion $|K_1|^2 = \frac{9}{4} r^2 + \mathcal{O}(r^3)$ (empirical error `2.25e-6` at $r = 10^{-6}$). At collinear `(1, 1, 2)`, $|K_\mu|^2 = 9$ (even $\mu$) or $1$ (odd $\mu$). Eq. (128) matches Eq. (129) to `3.33e-16`.

![Dalitz node of A2'(|mu|=1) and GEVP detectability contours](figures/fig3_dalitz_node_and_eb.png)

### 1.4 Free-YM $d^{abc}$ Hilbert Series & Dim-6 $(\mathbf{E}, \mathbf{B}) \leftrightarrow$ Helicity Maps

At $\Delta = 6$, total state count is $\binom{6+3-1}{3} = 56 = 20\,(A_2') + 36\,(A_2'')$ with zero $J=0$ operators; across $\Delta = 6..10$, zero true 4D Lorentz scalar $(0,0)$ primaries exist in $d^{abc}$ (contrasting with dim-8 $4g$ $M[2,2]$ $E^0 B^4$, which contains $0^{+-}$). Exact orthogonal maps give:
$$P_1 = \begin{pmatrix} 1/4 & 5/12 & 1/3 \\ 5/8 & 3/8 & 0 \\ 1/8 & 5/24 & 2/3 \end{pmatrix}, \quad \langle N_E \rangle_+ = \left(\frac{3}{2},\, \frac{3}{4},\, \frac{7}{4}\right), \qquad P_3 = \begin{pmatrix} 1/4 & 3/4 \\ 3/4 & 1/4 \end{pmatrix}, \quad \langle N_E \rangle_+ = \left(\frac{3}{2},\, \frac{1}{2}\right),$$
with $P=-$ swapping $\mathbf{B} \leftrightarrow \mathbf{E}$ ($\langle N_E \rangle_- = 3 - \langle N_E \rangle_+$), $2^{+-}$ pure $E^2 B$ ($N_E = 2$), and $2^{--}$ pure $E B^2$ ($N_E = 1$).

## Theorem 2 — $|\Delta Q_D| = 6$ Obstruction, Herbst/Hall–Post Bounds, and Cavity Splitting

Computed at 80 dps in [`scripts/prove_theorem_2.py`](scripts/prove_theorem_2.py) $\to$ `data/results_t2.json`.

- **Theorem 2A ($|\Delta Q_D| = 6$):** Every 1- or 2-body operator preserves the spectator helicity $\delta_{\lambda_k,\bar\lambda_k}$, so $\langle +++ | H_{\le 2} | --- \rangle \equiv 0$ (`allowed_by_le_2body = 0`). Thus every $A_2'$ state is strictly parity-degenerate under any two-body Hamiltonian.
- **Theorem 2B (Herbst & Hall–Post):** DLMF 14.8.15 checked to `rel_diff <= 1.19e-81` ($\ell = 0..3$). At $\alpha_s = 0.450$, spinless $2g$ ($\ell=0$) has $\kappa = 0.675 > 2/\pi = 0.63661977$ (unbounded), while helicity $S^+(0^{++})$ (`0.450`), $D^+(2^{++})$ (`0.270`), and $3g$ pair-collapse (`0.3375`) are stable. Pure-linear ($\alpha_s=0$) Hall–Post bound gives $3 e_0(p+r) = 6.696862\sqrt{\sigma}$ (`3.409804` at $\kappa = 2/\pi$).
- **Theorem 2C (Spherical cavity):** $x_{\mathrm{TE}} = 2.7437072700$, $x_{\mathrm{TM}} = 4.4934094579$, $x_{\mathrm{TM}}/x_{\mathrm{TE}} = 1.6377146014$ ($1^{--}/1^{+-} = 1.2126$, $2^{+-}/2^{--} = 1.1753$).

## Theorem 3 — ISO C++17 Engine, Complete Sym-$\Psi$ Basis, Convergence, and Model-Side Uncertainty Budget

Zero-dependency ISO C++17 solver [`src/crosscheck.cpp`](src/crosscheck.cpp) (`-std=c++17 -O2 -Wall -Wextra -Werror`), independently cross-checked in [`scripts/prove_theorem_3.py`](scripts/prove_theorem_3.py) $\to$ `data/results_t3.json`. Precision gates: Wigner-$d$ err `1.9984e-15`, Legendre $Q_\ell$ recurrence err `1.7054e-15`, Hermitian Jacobi test resid `6.4611e-15`, generalized Hermitian Cholesky test resid `2.6547e-16` (`S_orth = 4.4431e-16`), spline vs direct check `1.3594e-5`, **2g Py vs C++17 = `5.17e-9`**, **3g kin Py vs C++17 = `4.88e-9`**, **$A_2'$ parity deg = `0.00e+00`**, and **all 6 generalized complex Hermitian $(H, S)$ eigenproblems vs `scipy.linalg.eigh(H, S)` <= `4.99e-9`** (`max_herm_err = 9.27e-15`, `max_S_herm_err = 1.11e-16`, `max_eig_resid = 1.91e-15`, `max_S_orth_err = 3.55e-15`, `max_cond_S = 24.61`, `max|Im(U_T† H U_T)| = 1.78e-15`, `max|Im(U_T† S U_T)| = 2.04e-16`).

### 3.1 Two-Gluon Reproduction (`arXiv:2503.15146v1` Table II, $\sqrt{\sigma} = \sqrt{0.185}\,\mathrm{GeV}$)

| State | $a_{\mathrm{opt}}$ | SGA (GeV) | CM25 Table II (GeV) | DGA (GeV) | Conv-8 (GeV) | Conv-8 ($\sqrt{\sigma}$) |
|---|---:|---:|---:|---:|---:|---:|
| $S^+\;0^{++}$ | `0.13294` | **`1.7690`** | `1.769` | `1.6914` | `1.6907` | `3.9307` |
| $S^-\;0^{-+}$ | `0.15839` | **`2.2161`** | `2.216` | `2.2114` | `2.1758` | `5.0587` |
| $D^+\;2^{++}$ | `0.12562` | **`2.2794`** | `2.279` | `2.2531` | `2.2249` | `5.1729` |
| $S^+\;2^{++}$ | `0.11346` | `3.0452` | `3.060` | `3.0791` | `2.9487` | `6.8556` |
| $S^-\;2^{-+}$ | `0.11407` | **`3.0443`** | `3.043` | `3.0792` | `2.9477` | `6.8532` |
| $D^-\;3^{++}$ | `0.10733` | **`3.2990`** | `3.297` | `3.3463` | `3.1723` | `7.3754` |
| $D^+\;4^{++}$ | `0.08657` | `3.9009` | — | `3.9664` | `3.6993` | `8.6006` |

### 3.2 Unmixed Table VIII Reproduction & $\ell(\ell+1)\ln|s|$ Quadrature Audit

Splitting $\ell(\ell+1)(1 - 2 H_\ell - 2\ln|s|)$ on $s = \pm t^3$ removes the $\mathcal{O}(\ell(\ell+1)/N_{\bar v})$ downward bias (`N_vbar=30 -> 320` plain GL drifts `+0.2728` on $A_2'(0;1^{+-})$ toward `E_exactQ = 10.0553`; unmixed $j_{\max}=4\to 32$ drifts `+0.1385` non-variationally while Wick $\langle\mathbf{1}\rangle$ rises `0.9907 -> 0.9998`; DGA shifts $A_2'(0;1^{+-})$ to `10.0339`).

| State | $(a, b)$ | CM25 Table VIII | `E_plain` | `E_exactQ` | `id_wick_ratio` |
|---|---|---:|---:|---:|---:|
| $A_2'(0; 1^{\pm-})$ | `(0.35, 1.80)` | `10.020` | `9.9720` | `10.0553` | `0.999425` |
| $A_2''(0; 1^{+-})$ | `(0.45, 1.95)` | `10.269` | `10.2183` | `10.3113` | `0.998973` |
| $A_2''(0; 1^{--})$ | `(0.35, 1.90)` | `10.151` | `10.1024` | `10.1985` | `0.998697` |
| $A_2'(0; 3^{\pm-})$ | `(0.55, 2.25)` | `11.990` | `11.9427` | `12.0839` | `0.999154` |
| $A_2''(0; 3^{+-})$ | `(0.55, 2.30)` | `12.090` | `12.0460` | `12.1898` | `0.998862` |
| $A_2''(0; 3^{--})$ | `(0.50, 2.25)` | `11.881` | `11.8371` | `11.9872` | `0.998603` |
| $A_2'(1; 1^{\mp-})$ | `(0.60, 2.40)` | `12.305` | `12.2891` | `12.3999` | `0.999105` |
| $A_2'(1; 2^{\pm-})$ | `(0.60, 2.40)` | `12.742` | `12.7267` | `12.8598` | `0.999093` |
| $A_2'(1; 3^{\mp-})$ | `(0.95, 2.65)` | `14.113` | `14.2172` | `14.4268` | `0.998889` |

### 3.3 Subspace Checks ($\mu = 0$ and $|\mu| = 1$ Complex $2\times 2$)

- **$\mu = 0$ $A_2' \oplus A_2''$ (`jmax = 22`, exactQ):** $1^{+-}$ `(0.40,1.85)`: `H12 = -0.0960`, `[10.0345, 10.3691]`; $1^{--}$ `(0.35,1.85)`: `H12 = +0.2165`, `[9.9051, 10.3645]`; $3^{+-}$ `(0.55,2.25)`: `H12 = +0.0454`, `[12.0722, 12.2161]`; $3^{--}$ `(0.50,2.25)`: `H12 = +0.1424`, `[11.8944, 12.1970]`.
- **Unmixed omitted `A2ppA_1` and complex $2\times 2$ `A2p_1 ⊕ A2ppA_1` (`jmax = 20`, exactQ):** `1--`: `10.3054` (`coupled [10.2914, 12.6812]`), `1+-`: `10.1230` (`[10.1147, 12.6636]`), `2+-`: `11.3173`, `2--`: `11.2698`, `3--`: `11.9386`, `3+-`: `12.0440` (full matrix elements in `data/cpp_results.json`).

### 3.4 Complete Constant-Seed Symmetric-$\Psi$ Basis (`6×6`, `8×8`, `14×14`)

Basis ordering:
- **$J = 1$ (`6×6`):** `{A2p_0, A2pp_0, A2p_1, A2ppA_1, A2ppB_1, A2ppC_1}`
- **$J = 2$ (`8×8`):** `{A2p_1, A2ppA_1, A2ppB_1, A2ppC_1, A2p_2, A2ppA_2, A2ppB_2, A2ppC_2}`
- **$J = 3$ (`14×14`):** `{A2p_0, A2pp_0}` + `{A2p_m, A2ppA_m, A2ppB_m, A2ppC_m}` for $m = 1, 2, 3$.

All six sectors at `jmax = 22` (`Nu=32, Nv=34, Nvb=80, Nx=28, Np_spline=120`, exact smooth+log split; 12-digit serialized `H, S` in `data/cpp_results.json`):

| $J^{PC}$ | dim | $(a, b)$ | `E0` | `d_model` | `E0` (Re only) | `E1` | `E2` | `cond(S)` | `T_imH` | `id_wick` min | `E0 / 8.7745` | `AT2020` Ratio |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $1^{+-}$ | `6` | `(0.22, 1.40)` | **`8.7745`** | `±0.0655` | `9.1038` | **`10.1361`** | `11.0395` | `24.41` | `3.21e-16` | `0.99789` | `1.0000` / `1.1552` | `1.0000` / `1.2894` |
| $1^{--}$ | `6` | `(0.20, 1.35)` | **`8.9311`** | `±0.0647` | `9.3947` | `10.1675` | `10.9145` | `23.97` | `2.63e-16` | `0.99784` | **`1.0178`** | `1.3702` |
| $2^{+-}$ | `8` | `(0.22, 1.45)` | **`9.7466`** | `±0.0481` | `9.9218` | `10.9174` | `12.4836` | `24.61` | `1.50e-15` | `0.99705` | **`1.1108`** | `1.4411` |
| $2^{--}$ | `8` | `(0.22, 1.45)` | **`9.7912`** | `±0.0507` | `9.9723` | `11.1667` | `12.3128` | `24.61` | `9.48e-16` | `0.99705` | **`1.1159`** | `1.3322` |
| $3^{+-}$ | `14` | `(0.22, 1.45)` | **`10.1622`** | `±0.0863` | `10.5884` | `10.9367` | `11.2570` | `24.61` | `1.03e-15` | `0.99006` | **`1.1581`** | `1.1987` |
| $3^{--}$ | `14` | `(0.16, 1.25)` | **`9.7086`** | `±0.0855` | `10.2916` | `10.9053` | `11.2243` | `23.20` | `1.74e-15` | `0.98932` | **`1.1064`** | $\ge 1.420$ |

**Basis progression at $J = 1$, `jmax = 12` (using `iter103` `(a, b)` for direct comparison to `revision-2`):**

| $J^{PC}$ | $(a, b)$ | `4×4` (`A2ppA` only) | `5×5` (`A2ppA, B`) | `6×6` (`A2ppA, B, C`) | $\Delta_{4\to 5}$ | $\Delta_{5\to 6}$ | $\Delta_{4\to 6}$ | `condS (5×5 / 6×6)` |
|---|---|---:|---:|---:|---:|---:|---:|---|
| $1^{+-}$ | `(0.30, 1.80)` | `9.1915` | **`9.0114`** | **`8.8138`** | `-0.1801` | `-0.1976` | `-0.3777` | `14.49 / 27.91` |
| $1^{--}$ | `(0.30, 1.75)` | `9.3953` | **`9.2679`** | **`8.9769`** | `-0.1274` | `-0.2910` | `-0.4184` | `14.29 / 27.56` |

**$j_{\max}$ convergence (`fullmix_jmax_sweep`):**
- $J=1$ (`6×6`, `jmax = 12, 20, 26, 32`): `1+- E0`: `8.7532 -> 8.7719 -> 8.7788 -> 8.7834` (`+0.0115` over `20->32`, `E1: 10.1084 -> 10.1464`); `1-- E0`: `8.9091 -> 8.9283 -> 8.9354 -> 8.9399` (`+0.0116` over `20->32`, `id_wick >= 0.99895`). Ratios lock to 5 digits: `1--/1+- = 1.01784 (22) -> 1.01783 (32)`, `1+-*/1+- = 1.15517 (22) -> 1.15519 (32)`.
- $J=2, 3$ (`jmax = 12, 22, 26`): `2+-`: `9.7348 -> 9.7466 -> 9.7489`; `2--`: `9.7738 -> 9.7912 -> 9.7946`; `3+-`: `10.1425 -> 10.1622 -> 10.1660`; `3--`: `9.6840 -> 9.7086 -> 9.7133` (`3--/3+- = 0.95547` at `jmax=26`, `id_wick >= 0.99219`).

**Multi-Gaussian radial-function convergence (`jmax = 20`, `Nv=40, Nvb=90, Nx=30`, `nw=64`, `1G` opt, `2G = {(0.16,1.25),(0.38,1.75)}` for $J=1$ / `{(0.16,1.30),(0.38,1.80)}` for $J=2$, `3G = {(0.13,1.15),(0.26,1.48),(0.50,2.00)}`):**

| Sector | `1G` (`E0 / E1`) | `2G` (`E0 / E1`, `condS`, `res`) | `3G` (`E0 / E1`, `condS`, `res`) | `1G -> 3G` (`E0` / `E1`) |
|---|---:|---:|---:|---:|
| $1^{+-}$ | `8.7719 / 10.1328` | `8.7371 / 10.0389` (`1041`, `2.17e-14`) | `8.7226 / 9.9822` (`3080`, `2.38e-14`) | `-0.56% / -1.49%` |
| $1^{--}$ | `8.9283 / 10.1638` | `8.8979 / 10.0516` (`1041`, `2.32e-14`) | `8.8802 / 9.9942` (`3080`, `3.48e-14`) | `-0.54% / -1.67%` |
| $2^{+-}$ | `9.7451 / 10.9136` | `9.7229 / 10.8095` (`1056`, `1.02e-14`) | — | `-0.23%` (`2G`) |
| $2^{--}$ | `9.7891 / 11.1639` | `9.7620 / 11.0646` (`1056`, `9.89e-15`) | — | `-0.28%` (`2G`) |

**Model-side uncertainty budget (`data/results_t3.json`):** Combined in quadrature from `d_jmax = 1.5 * |E0(jmax_max) - E0(22)|`, `d_radial` (measured `max(|1G-2G|, |1G-3G|)` for $J=1$, `|1G-2G|` for $J=2$, conservatively transferred max relative shift `0.00562 * E0` for $J=3$), `d_quad_wick = max(spline_err, 0.5*(1 - id_wick_min)*E0)`, and `d_ab_grid = 0.04` (finite `(a,b)` grid floor): `1+-: ±0.0655`, `1+-*: ±0.1569`, `1--: ±0.0647`, `2+-: ±0.0481`, `2--: ±0.0507`, `3+-: ±0.0863`, `3--: ±0.0855` (propagated conservatively as uncorrelated into ratios; for `1+-/0++` SGA, includes `|SGA - conv8|`). This budget covers numerical, finite-`jmax`, and 1G–3G radial variations within the constant-seed symmetric-$\Psi$ two-body funnel model **only**; non-symmetric-$\Psi$ states, 4G+/anisotropic tails, three-body forces, and continuum YM dynamics lie outside it.

![Non-variational j_max truncation drift, 3G radial convergence, and large-Nc evolution](figures/fig2_convergence_and_bounds.png)

## Theorem 4 — Continuum Lattice QCD Audit with Requalified Comparisons, Large-$N_c$, Eq. (176), and GEVP

Computed at 80 dps via `python-flint` Arb in [`scripts/prove_theorem_4.py`](scripts/prove_theorem_4.py) $\to$ `data/results_t4.json`.

**Requalified scale-free ratio comparisons (complete `6×6 / 8×8 / 14×14` model vs lattice QCD):**
Raw `z_lat_only` divides residuals by lattice uncertainty alone and is **not** a hypothesis-test significance for a non-bound variational model. `z_qual` adds the stated model-side uncertainty in quadrature:

| Ratio | Model `± d_model` | Lattice `(err)` | `z_lat_only` (not test) | **`z_qual` (with model unc.)** |
|---|---:|---:|---:|---:|
| $1^{+-*}/1^{+-}$ vs `AT2020` $SU(3)$ | `1.1552 ± 0.0198` | `1.2894(131)` | `10.29` | **`5.65`** |
| $1^{+-*}/1^{+-}$ vs `AT2021` $SU(\infty)$ | `1.1552 ± 0.0198` | `1.2974(114)` | `12.49` | **`6.22`** |
| $1^{--}/1^{+-}$ vs `AT2020` $SU(3)$ | `1.0178 ± 0.0106` | `1.3702(188)` | `18.74` | **`16.33`** |
| $1^{--}/1^{+-}$ vs `AT2021` $SU(\infty)$ | `1.0178 ± 0.0106` | `1.2604(199)` | `12.21` | **`10.78`** |
| $2^{+-}/1^{+-}$ vs `AT2020` $SU(3)$ | `1.1108 ± 0.0099` | `1.4411(220)` | `15.05` | **`13.71`** |
| $2^{--}/1^{+-}$ vs `AT2020` $SU(3)$ | `1.1159 ± 0.0101` | `1.3322(262)` | `8.24` | **`7.69`** |
| $3^{+-}/1^{+-}$ vs `AT2020` $SU(3)$ | `1.1581 ± 0.0131` | `1.1987(213)` | `1.90` | **`1.62`** |
| $3^{--}/1^{+-}$ vs `AT2020` LB | `1.1064 ± 0.0128` | `1.4196(234)` | `13.39` | **`11.75`** |
| $1^{+-}/0^{++}$ (SGA) vs `AT2020` | `2.1335 ± 0.1001` | `1.7812(161)` | `21.90` | **`3.48`** |
| $1^{+-}/0^{++}$ (conv8) vs `AT2020` | `2.2323 ± 0.0167` | `1.7812(161)` | `28.05` | **`19.49`** |
| $1^{+-}/0^{++}$ (conv8) vs `SU(∞)` | `2.2323 ± 0.0167` | `1.8750(118)` | `30.28` | **`17.51`** |

(Unmixed CM25 Table VIII lattice-only comparisons are retained under `tensions_lattice_only_unmixed` in `data/results_t4.json`.)

- **Large-$N_c$ WLS linear regressions (`AT2021` Tables 34–35, $N_c = 3..12$; Table 34 prints $SU(3)$ $2^{+-}$ as `8.91(15)`):** $1^{+-}_{\mathrm{gs}}$: `5.759(25) + 2.91(46)/N_c^2` (`6.35 σ`); $1^{+-*}$: `7.472(57) + 2.80(83)/N_c^2` (`3.36 σ`); **$1^{--}_{\mathrm{gs}}$: `7.134(86) + 9.80(1.31)/N_c^2` (`7.46 σ`)**.
- **Constant-shift inconsistency (Eq. 176):** $\sigma = 0.150\,\mathrm{GeV}^2, C = -0.375\,\mathrm{GeV}$ shifts $3g$ $1^{+-}$ from `3.8807` to `2.7557 GeV` ($3C$) while shifting $2g$ $0^{++}$ (`1.5929`) down to `1.2179` ($1C$) or `0.7491` ($\frac{9}{4} C$) vs `AT2020` `1.653 GeV`. Matching `AT2020` `6.065` at $\sqrt{\sigma} = 0.485\,\mathrm{GeV}$ with `8.7745` yields $\sigma_{\mathrm{fit}} = 0.11238\,\mathrm{GeV}^2$ (vs `0.08618` unmixed, still below half of `0.235 GeV^2`).
- **Two-glueball thresholds ($SU(3)$):** $0^{++}+1^{+-} = 9.470(45)\sqrt{\sigma}$, $2^{++}+1^{+-} = 10.959(46)$, $0^{-+}+1^{+-} = 11.341(60)$; all seven light $C=-1$ states sit below $0^{++}+1^{+-}$.
- **GEVP detectability:** At $t\sqrt{\sigma} = 0.3$ and $3\sigma$, resolving an orthogonal partner with overlap $\varepsilon = 0.10$ (`0.01`) requires correlator noise $\sigma_C/C(0) < 0.00516$ (`0.00052`) for the unmixed `2.49%` splitting (`0.1507 sqrt(sigma)`) and `< 0.00407` (`0.00041`) for the complete `6×6` `15.52%` splitting (`0.9411 sqrt(sigma)`).

## Dynamic Primary-Source Audit Summary

[`scripts/audit_literature.py`](scripts/audit_literature.py) (`data/audit_report.json`) executes **`14` `checked_by_calculation` entries (`10` programmatically flagged, zero hardcoded booleans)** and records **`15` `manual_reading_only` entries**:
- **Flagged (`10`):** `AUD-01a/b` (`arXiv:2609.16790v1` swaps $C(d^{abc})=-1$ and $C(f^{abc})=+1$), `AUD-02` (Table VIII `1--/1+- = 1.000` vs `1.3702`), `AUD-03` (Eqs. 174–175 trace shift `+0.0331`), `AUD-04a` (`1.0249` vs `1.2894`), `AUD-06` (Table VII `N_vbar=30 -> 100` shift `+0.0896`), `AUD-08` (`AT2020` vs `MP99` `1.3702` vs `1.3092`), `AUD-09` (duplicate Refs. [43]=[45] in `arXiv:2609.16790v1`), `AUD-10` (Table VIII `1+-/0++` vs `1.7812`), and `AUD-12` (`arXiv:2503.15146v1` Ref. [38] cites `"Phys. Rev. Lett. 23 (1950) 845"`; actual paper is D. C. Peaslee, *Helv. Phys. Acta* 23, 845, 1950).
- **Unflagged (`4`):** `AUD-04b`, `AUD-05` (`0.08618` vs `0.086 GeV^2`), `AUD-07` (`2.9408` vs `2.942 GeV`), `AUD-11` (Table I sums `= 3.0`).
- **Additional PDF inspection notes:** `arXiv:2503.15146v1` Eq. (149) lines 3–4 print `{}_{-1}^J`; `hep-lat/0510074` Table VIII misquotes `MP99` `1--` as `9.50(4)` instead of `9.40(6)`.

## Verification & Reproducibility

Run `./verify.sh` (enforces `PYTHONDONTWRITEBYTECODE=1`, caps all 6 BLAS/OpenMP/FLINT thread vars to `1`, confirms literal `exit 2` refusal of `python3 -O` and `PYTHONOPTIMIZE=1`, builds and runs `src/crosscheck.cpp` with `-std=c++17 -O2 -Wall -Wextra -Werror`, runs Theorems 1–4, literature audit, figure generation, **`52/52`** adversarial tamper/negative/truncation/null/complex-Hermitian/basis-monotonicity/radial/uncertainty/manifest tests, Markdown/math/leak hygiene check with `PYC_COUNT=0 LEAK_HITS=0 MD_ERRS=0`, and verifies `manifest.json`). For multi-core nodes, `src/crosscheck.cpp` also exposes an optional byte-identical `shard <name>` mode (41 atomic single-core units stitched verbatim into `data/cpp_results.json`) without altering `./verify.sh`.
