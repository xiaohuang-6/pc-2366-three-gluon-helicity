# PC-2366 — Additional Low-Lying $C$-Odd States in the Three-Gluon Helicity Spectrum

**Problem:** [PC-2366 (`PC-002366`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2366) — *"Are extra three-gluon particle states predicted by a simple model real, or are they artifacts that lattice calculations correctly omit?"*
**Honest verdict:** **Partial result.** Whether any additional low-lying $C = -1$ glueball states exist in continuum $SU(3)$ Yang–Mills theory (beyond the established spectrum of `AT2020`, `AT2021`, `MP99`, and `C06`) remains strictly **open** and requires high-statistics continuum lattice QCD with enlarged $\mathbf{E}$- and $\mathbf{B}$-rich $d^{abc}$ operator bases and multi-operator GEVP resolution.

This revised (`iter103`) work delivers **four verified analytical and numerical theorems**, the **complete symmetric-$\Psi$ Table VI complex Hermitian basis diagonalization** for all six $J^{PC}$ channels ($J = 1, 2, 3$; $P = \pm$; **all allowed $|\mu| = 0, \dots, J$**, including $|\mu| = 2$ and $|\mu| = 3$, with the exact complex Eq. (143) phase of `arXiv:2503.15146v1`), a **complete zero-dependency ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Werror`) cross-check** verified against `NumPy`/`SciPy` to `<= 1.00e-8`, and a **dynamic primary-source audit** (`14` calculated checks with `10` flagged discrepancies, `0` hardcoded booleans, plus `15` manually read items) across `13` primary PDFs.

## Headline Finding (Complete Table VI Complex Hermitian Diagonalization)

Following reviewer feedback on `#14807` (`#issuecomment-8215929352`), we diagonalized the **complete symmetric-$\Psi$ Table VI basis** in every $J^{PC}$ sector up to $J = 3$ — including all allowed $|\mu| = 0, \dots, J$ projections (`J=1`: `4×4`, `J=2`: `4×4` since $\mu=0$ vanishes for even $J$, `J=3`: `8×8`) — with the exact complex phase of `arXiv:2503.15146v1` Eq. (143):
$$\left(\mathcal{C}_{J\bar\mu;\bar\lambda_1\bar\lambda_2\bar\lambda_3}^{j_{12}\lambda_{12}}\right)^* \mathcal{C}_{J\mu;\lambda_1\lambda_2\lambda_3}^{j_{12}\lambda_{12}} = e^{i\frac{\pi}{2}\big((\lambda_2 - \bar\lambda_2) + (\bar\lambda_1 - \lambda_1) + (\bar\mu - \mu)\big)} \frac{2j_{12}+1}{2} d^J_{\bar\mu,\lambda_{12}-\lambda_3}(\pi/2) d^J_{\mu,\lambda_{12}-\lambda_3}(\pi/2).$$
Because $\bar\mu - \mu$ is odd for $|\bar\mu| - |\mu| = \pm 1$, **all six Hamiltonian matrices $H$ are irreducibly complex Hermitian ($H = H^\dagger$)** — verified numerically by nonzero gauge-invariant Wilson-loop phases $\max_{i<j<k} |\sin\arg(H_{ij} H_{jk} H_{ki})| \in [0.134, 1.000]$, proving no diagonal phase transformation $D H D^\dagger$ can reduce $H$ to real-symmetric form. (In our original submission, integer division `(ta.mu - tb.mu)/2` and taking `.real()` dropped these imaginary parts; in the revision, both `eval_full_basis_3g` and `pot_or_id_3g_c` retain full `std::complex<double>` arithmetic and solve $H = H^\dagger$ with a complex Hermitian Jacobi solver cross-checked against `numpy.linalg.eigvalsh` and `scipy.linalg.eigh`.)

Key findings of the converged, fully mixed single-Gaussian Table VI calculation (`jmax = 22`, checked to `jmax = 32` for $J = 1$ and `jmax = 26` for $J = 2, 3$):

- **Reproducing and sharpening the reviewer's check:** Taking only $\mathrm{Re}(H)$ reproduces the reviewer's values closely — `H(A2''0, A2''1).real = +0.7545` (`1+-`, reviewer `~0.72`) and `+0.5678` (`1--`, reviewer `~0.53`), `Re(H)` ground states `9.4474` (`1+-`, reviewer `~9.4`) and `9.6182` (`1--`, reviewer `~9.6`), and `J = 3` `A2''` couplings `+0.9011` / `+0.6111` (`3+-`) and `+0.9250` / `+0.6963` (`3--`). Retaining the full imaginary parts (`max|Im(H)| = 0.405–0.836`) lowers every ground state by an additional **`0.150–0.305 sqrt(sigma)`**:
  - **$1^{+-}$ (`4×4`):** `E0 = 9.2327` (`41% A2''(0) + 53% A2''(1) + 6% A2'(0)`), `E1 = 10.0710` (`93% A2'(0)`). The earlier unmixed `10.1230` level is superseded: $A_2''(0)$ and $A_2''(|\mu|=1)$ hybridize strongly (`H = +0.7545 - 0.6189i`, `|H| = 0.9759`), pushing the ground state down `-0.7394` below unmixed $A_2'(0)$ (`9.9720` plain / `10.0553` exactQ) and leaving an ultra-low first excited $1^{+-*}$ at **`1.0908 × E0`** (vs `AT2020` `1.2894(130)`, **`15.22 σ`** $SU(3)$ / **`18.15 σ`** $SU(\infty)$ tension).
  - **$1^{--}$ (`4×4`):** `E0 = 9.4343`, `E1 = 10.1283`. **The `1-- < 1+-` parity inversion from the $2\times 2$ $\mu=0$-only calculation disappears** (`1--/1+- = 1.0218` at `jmax=22`, `1.0217` at `jmax=32`, vs `re_only` `1.0181`), yet `1.0218` remains **`18.53 σ`** below `AT2020` (`1.3702(188)`) and **`12.01 σ`** below $SU(\infty)$ (`1.2604(199)`).
  - **$2^{+-}, 2^{--}$ (`4×4`, $|\mu| = 1, 2$):** `2+-` drops to **`10.6150`** (`1.1497 × E0`, **`13.27 σ`** below `AT2020` `1.4411`) and `2--` to **`10.5988`** (`1.1480 × E0`, **`7.02 σ`** below `AT2020` `1.3322`), with `2+- - 2-- = +0.15%` (vs `AT2020` `+8.17%`).
  - **$3^{+-}, 3^{--}$ (`8×8`, $|\mu| = 0, 1, 2, 3$):** `3+-` drops to **`10.5711`** (`1.1450 × E0`, `2.52 σ` below `AT2020` `1.1987`) — restoring `3+- < 2-- < 2+-` — whereas **`3--` drops to `10.3046`** (`1.1161 × E0`, **`12.98 σ`** below `AT2020` LB `>= 1.420`), so a **strong `3-- < 3+-` parity inversion persists** (`3--/3+- = 0.9748`, stable at `0.9749` at `jmax=26`, vs `AT2020` `>= 1.184`). Notably, in `3+-` the `A2'(3)` basis state receives `8.9%` ground-state weight while `A2'(1)` and `A2'(2)` receive `< 0.04%`, directly confirming our **Dalitz-Node Theorem** (`|K_3|^2 = 9` nodeless vs `|K_{1,2}|^2 = 0` nodal at the equilateral peak).
  - **Ratio to $0^{++}$:** $M(1^{+-})/M(0^{++}) = \mathbf{2.2449}$ (SGA) / **`2.3488`** (conv8), vs `AT2020` `1.7812(161)` (`28.83 σ` / `35.29 σ`).
- **Restricted, honest conclusion:** Within the **single-Gaussian, shared-$(a, b)$, symmetric-$\Psi$ Table VI basis** for $J = 1, 2, 3$ under the two-body funnel Hamiltonian of `arXiv:2503.15146v1` (converged in $j_{\max}$ to `0.23%–0.25%` between $j_{\max}=20$ and $32$ for $J=1$, and with Wick $\langle\mathbf{1}\rangle_{j_{\max}} \ge 0.9923$ for $J=3$ at $j_{\max}=22$ / `0.9944` at `jmax=26`; unequal-$(a,b)$ `J=1` check shifts `E0` by `+0.0254` / `+0.0360`), including all allowed $|\mu| \le J$ states and full complex Hermitian coupling removes the `1-- < 1+-` inversion but **does not** remove the extra ultra-low `1+-*` state (`1.091`), the `12–19 σ` deficits in `1--`, `2+-`, `2--`, and `3--`, the `3-- < 3+-` inversion, or the inflated `1+-/0++` ratio. These features are therefore consequences of the two-body-potential symmetric-$\Psi$ helicity model (consistent with Theorem 2A's $|\Delta Q_D| = 6$ obstruction), not artifacts of truncating $|\mu|$. Full multi-Gaussian radial/angular expansions, non-symmetric-$\Psi$ states (e.g., $0^{--}$ and higher mixed-symmetry excitations), and ruling out extra narrow/low-overlap states in continuum $SU(3)$ Yang–Mills remain **open**.

![Scale-free C-odd glueball spectrum: unmixed & full Hermitian helicity model vs continuum lattice QCD](figures/fig1_spectrum_audit.png)

## Theorem 1 — Exact $S_3 \times \Pi$ Group Theory, $SU(3)$ $C$-Parity, Dalitz Node, and $(\mathbf{E},\mathbf{B})$ Maps

Computed and verified in [`scripts/prove_theorem_1.py`](scripts/prove_theorem_1.py) $\to$ `data/results_t1.json`.

### 1.1 $SU(3)$ Charge Conjugation (`AUD-01`)

Using explicit Gell-Mann generators $T^a = \lambda^a / 2$ with charge-conjugation matrix $C_{ab} = 2\,\mathrm{Tr}[(-T^{a\top}) T^b]$ (verifying $C^2 = I_8$):
- $\delta_{ab}$: $C(\delta) = +1$, max error `0.0`.
- $f_{abc} = -2i\,\mathrm{Tr}([T^a, T^b] T^c)$: $C(f) = +1$, $\sum f_{abc}^2 = 24.0$, max error `0.0`.
- $d_{abc} = 2\,\mathrm{Tr}(\{T^a, T^b\} T^c)$: $C(d) = -1$, $\sum d_{abc}^2 = 40/3$, max error `0.0`, with $f \cdot d = 0.0$.

This contradicts `arXiv:2609.16790v1` Table I (p. 6) and Sec. II.A, which swap $C(f^{abc})$ and $C(d^{abc})$, and agrees with Boulanger et al. (`arXiv:0806.3174` Eqs. B2–B3) and Llanes-Estrada et al. (`hep-ph/0507205`).

### 1.2 $S_3$ Action on Berman Helicity States & Equilateral Fiber Multiplicities

The transpositions $P_{12}, P_{13}, P_{23}$ from `arXiv:2503.15146v1` Eq. (86a–c) satisfy all involutions $P_{ij}^2 = 1$, the braid relation $P_{12} P_{13} P_{12} = P_{23}$, and $(P_{12} P_{13})^3 = 1$ across `1,152` checked $(J, \mu, \lambda_1, \lambda_2, \lambda_3, \omega)$ configurations (`J = 0..5`), with max relation error `5.89e-15` and max angle-sum error $|\varphi_{12} + \varphi_{13} + \varphi_{23} - 2\pi| = 1.78\times 10^{-15}$.

Equilateral fiber multiplicities $(m_{A_1}, m_{A_2}, m_E)$ (for $J = 0..6$, $\mu = 0..J$, $P = \pm 1$):
- $\mu = 0$, $J$ odd: $(2, 0, 1)$.
- $\mu = 0$, $J$ even: $(0, 2, 1)$ (no symmetric $0^{\pm-}$ state exists at $\mu = 0$).
- $\mu \not\equiv 0 \pmod 3$: $(1, 1, 3)$ ($A_2''$ survives while $A_2'$ vanishes identically at the equilateral point).
- $\mu > 0$, $\mu \equiv 0 \pmod 3$: $(2, 2, 2)$ (both $A_2'(|\mu|=3)$ and $A_2''(|\mu|=3)$ are nodeless at the equilateral point).

### 1.3 Dalitz-Node Theorem

The factor $K_\mu(\omega_1, \omega_2, \omega_3) = 1 + e^{-i\varphi_{23}\mu} + e^{i\varphi_{13}\mu}$ in $|\Psi; A_2'; |\mu|; J^{\mp-}\rangle$ obeys:
- At the equilateral center $\omega_1 = \omega_2 = \omega_3$ ($\varphi_{12} = \varphi_{13} = \varphi_{23} = 2\pi/3$): $|K_\mu|^2 = 9$ for $\mu \equiv 0 \pmod 3$ and $|K_\mu|^2 = 0$ for $\mu \not\equiv 0 \pmod 3$ (checked for $\mu = 0..6$, max error `1.22e-29`).
- Expanding $\omega_1 = 1 + r\cos\alpha$, $\omega_2 = 1 + r\cos(\alpha + 2\pi/3)$, $\omega_3 = 1 + r\cos(\alpha - 2\pi/3)$ on $\omega_1 + \omega_2 + \omega_3 = 3$ yields the **exact isotropic quadratic node**:
$$|K_1|^2 = \frac{9}{4} r^2 + \mathcal{O}(r^3),$$
independent of $\alpha$ (empirical max error `2.25e-6` at $r = 10^{-6}$).
- At collinear boundaries (e.g., $(1, 1, 2)$, $\varphi_{13} = \varphi_{23} = \pi$): $|K_\mu|^2 = 9$ for even $\mu$ and $1$ for odd $\mu$.
- In Jacobi coordinates $(u, p_{12}, p_3)$, Eq. (128) matches Eq. (129) to `3.33e-16`, and at $u = 0$ the node lies at $p_{12} = \frac{\sqrt{3}}{2} p_3$.

![Dalitz node of A2'(|mu|=1) and GEVP detectability contours](figures/fig3_dalitz_node_and_eb.png)

### 1.4 Free-YM $d^{abc}$ Conformal Primary Hilbert Series & Dim-6 $(\mathbf{E}, \mathbf{B}) \leftrightarrow$ Helicity Maps

- At $\Delta = 6$ ($n_D = 0$), total state count is $\binom{6+3-1}{3} = 56 = 20\,(A_2') + 36\,(A_2'')$: $E^0 B^3$ ($P=+$): $\{1:1,\, 3:1\}$; $E^1 B^2$ ($P=-$): $\{1:2,\, 2:1,\, 3:1\}$; $E^2 B^1$ ($P=+$): $\{1:2,\, 2:1,\, 3:1\}$; $E^3 B^0$ ($P=-$): $\{1:1,\, 3:1\}$ (**zero $J=0$ operators**).
- Across $\Delta = 6, 7, 8, 9, 10$, **zero true 4D Lorentz scalar $(0, 0)$ primaries exist** in the $d^{abc}$ three-gluon sector; $SO(3)_{\mathrm{diag}}$ singlets at $\Delta \ge 7$ come from time components of higher-rank Lorentz tensors. In contrast, dim-8 $4g$ $M[2,2]$ ($C = -1$) contains $0^{+-}$ in $E^0 B^4$ (`J = {0:1, 2:1}`).
- Exact orthogonal unitary maps $U_J$ give rational probability matrices $P_{ij} = (U_J)_{ij}^2$:
  - **$J = 1, P = +$** (rows `A2'`, `A2''_0`, `A2''_2`; cols `B^3`, `(E·E)B`, `[E^2 B]_orth`):
    $$P_1 = \begin{pmatrix} 1/4 & 5/12 & 1/3 \\ 5/8 & 3/8 & 0 \\ 1/8 & 5/24 & 2/3 \end{pmatrix}, \qquad \langle N_E \rangle_+ = \left(\frac{3}{2},\, \frac{3}{4},\, \frac{7}{4}\right), \qquad \langle N_E \rangle_- = \left(\frac{3}{2},\, \frac{9}{4},\, \frac{5}{4}\right).$$
  - **$J = 3, P = +$** (rows `A2'`, `A2''`; cols `B^3`, `E^2 B`):
    $$P_3 = \begin{pmatrix} 1/4 & 3/4 \\ 3/4 & 1/4 \end{pmatrix}, \qquad \langle N_E \rangle_+ = \left(\frac{3}{2},\, \frac{1}{2}\right), \qquad \langle N_E \rangle_- = \left(\frac{3}{2},\, \frac{5}{2}\right).$$
  - **$J = 2$:** $2^{+-}$ is pure $E^2 B$ ($N_E = 2$) and $2^{--}$ is pure $E B^2$ ($N_E = 1$).

## Theorem 2 — $|\Delta Q_D| = 6$ Parity-Degeneracy Obstruction, Herbst/Hall–Post Bounds, and $\mathbf{E}$/$\mathbf{B}$ Splitting

Computed at 80 dps in [`scripts/prove_theorem_2.py`](scripts/prove_theorem_2.py) $\to$ `data/results_t2.json`.

- **Theorem 2A ($|\Delta Q_D| = 6$):** For any $A_2'$ state, parity splitting requires $\langle +++ | H | --- \rangle \ne 0$ (3 simultaneous helicity flips). Every 1- or 2-body operator $V_{ij}$ carries $\delta_{\lambda_k, \bar\lambda_k}$ for the spectator gluon, so $\langle +++ | H_{\le 2} | --- \rangle \equiv 0$ (`allowed_by_le_2body = 0`). Thus **every $A_2'$ state is strictly parity-degenerate** under any two-body Hamiltonian (whereas $A_2' \leftrightarrow A_2''$ mixing via $V_{12}$ has `6` nonzero transitions, matching Eq. 150).
- **Theorem 2B (Herbst & Hall–Post):** $\kappa_{\mathrm{crit}}(\ell) = 2[\Gamma((\ell+2)/2)/\Gamma((\ell+1)/2)]^2$ verified via DLMF 14.8.15 (`rel_diff <= 1.19e-81` for $\ell = 0..3$). At $\alpha_s = 0.450$: spinless $2g$ ($\ell=0$) has $\kappa = 0.675 > 2/\pi = 0.63661977$ (unbounded below), while helicity $S^+(0^{++})$ (`0.450`), $D^+(2^{++})$ (`0.270`), and $3g$ pair-collapse (`0.3375`) are stable. Pure-linear ($\alpha_s = 0$) Hall–Post bound gives $3 e_0(p+r) = 6.696862\sqrt{\sigma} > 6.065(40)\sqrt{\sigma}$ (at Herbst criticality $\kappa = 2/\pi$: `3.409804`).
- **Theorem 2C (Spherical cavity):** $x_{\mathrm{TE}} = 2.7437072700$, $x_{\mathrm{TM}} = 4.4934094579$, $x_{\mathrm{TM}}/x_{\mathrm{TE}} = 1.6377146014$ ($1^{--}/1^{+-} = 1.2126$, $1^{+-*}/1^{+-} = 1.4251$, $2^{+-}/2^{--} = 1.1753$). Transforming $\delta_{EB} N_E$ via $U_1$ yields off-diagonal $A_2' \leftrightarrow A_2''$ mixing (Frobenius norm `0.8660`, eigenvalues `[0, 2, 2]`).

## Theorem 3 — Independent ISO C++17 Solver, Quadrature Bias, and Complete Table VI Complex Hermitian Diagonalization

Zero-dependency ISO C++17 engine [`src/crosscheck.cpp`](src/crosscheck.cpp) compiled cleanly with `g++ -std=c++17 -O2 -Wall -Wextra -Werror`, cross-checked in [`scripts/prove_theorem_3.py`](scripts/prove_theorem_3.py) $\to$ `data/results_t3.json`. Precision gates: Wigner-$d$ err `1.9984e-15`, Legendre $Q_\ell$ recurrence err `1.7054e-15`, Hermitian Jacobi test residual `6.4611e-15`, spline vs direct check `1.3594e-5` ($t^{2.5}$ node clustering), **2g Py vs C++17 = `5.17e-9`**, **3g kinetic Py vs C++17 = `4.88e-9`**, **$A_2'$ parity degeneracy = `0.00e+00`**, **full-basis complex Hermitian eigensolver Py vs C++17 = `1.00e-8`** (`max_herm_err = 3.71e-15`, `max_eig_resid = 1.12e-14`, `max_offdiag_ov_err = 0.0`), and **unequal-$(a,b)$ `SciPy` vs C++17 = `5.99e-9`**.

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

### 3.2 Three-Gluon Unmixed Table VIII Reproduction & $\ell(\ell+1)\ln|s|$ Quadrature Bias

Splitting the $\ell \ge 1$ logarithmic singularity $\ell(\ell+1)(1 - 2 H_\ell - 2\ln|s|)$ on $s = \pm t^3$ removes the $\mathcal{O}(\ell(\ell+1)/N_{\bar v})$ downward bias (`N_vbar=30 -> 320` plain GL drifts `+0.2728` on $A_2'(0;1^{+-})$ toward `E_exactQ = 10.0553`, bracketing Table VIII's `10.020` between `9.9720` plain and `10.0553` exactQ; $j_{\max} = 4 \to 32$ drifts `+0.1385` upward non-variationally while Wick $\langle\mathbf{1}\rangle$ rises `0.9907 -> 0.9998`; DGA shifts $A_2'(0;1^{+-})$ by `-0.31%` to `10.0339`).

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

- **$\mu = 0$ $A_2' \oplus A_2''$ (`jmax = 22`, exactQ):** $1^{+-}$ `(0.40,1.85)`: `H12 = -0.0960`, `[10.0345, 10.3691]` (shift `-0.0303` matching Eq. 175's `-0.0298`); $1^{--}$ `(0.35,1.85)`: `H12 = +0.2165`, `[9.9051, 10.3645]` (inverts $1^{--} < 1^{+-}$ in $\mu=0$-only truncation); $3^{+-}$ `(0.55,2.25)`: `H12 = +0.0454`, `[12.0722, 12.2161]`; $3^{--}$ `(0.50,2.25)`: `H12 = +0.1424`, `[11.8944, 12.1970]`.
- **Unmixed omitted $A_2''(|\mu|=1)$ and complex $2\times 2$ $A_2'(1)\oplus A_2''(1)$ (`jmax = 20`, exactQ):** Using `pot_or_id_3g_c` reveals nonzero imaginary `H(A2'1, A2''1)` as well: $1^{--}$ `(0.45,1.90)`: `E_A2pp = 10.3054`, `V12 = 0.0592 + 0.1720i`, coupled `[10.2914, 12.6812]`; $1^{+-}$ `(0.375,1.90)`: `E_A2pp = 10.1230`, `V12 = 0.0756 + 0.1238i`, coupled `[10.1147, 12.6636]`; $2^{+-}$ `(0.50,2.05)`: `11.3173`, `V12 = 0.0022 - 0.0330i`, `[11.3167, 13.0891]`; $2^{--}$ `(0.425,2.15)`: `11.2698`, `V12 = -0.0072 + 0.0176i`, `[11.2696, 13.0115]`; $3^{--}$ `(0.45,2.20)`: `11.9386`, `V12 = 0.0182 + 0.0306i`, `[11.9382, 15.3757]`; $3^{+-}$ `(0.45,2.20)`: `12.0440`, `V12 = 0.0172 + 0.0269i`, `[12.0437, 15.3757]`. Every omitted $A_2''(|\mu|=1)$ lies `1.54–2.49` below unmixed $A_2'(|\mu|=1)$ (and `1.69–3.44` at the same $(a,b)$).

### 3.4 Complete Table VI Complex Hermitian Diagonalization (All Allowed $|\mu| = 0, \dots, J$)

All six sectors use the exact complex Eq. (143) phase (`jmax = 22`, `Nu = 32`, `Nv = 34`, `Nvb = 80`, `Nx = 28`, `Np_spline = 120`, exact smooth+log split). Full basis lists: $J=1$ `{A2p_0, A2pp_0, A2p_1, A2pp_1}` (`4×4`); $J=2$ `{A2p_1, A2pp_1, A2p_2, A2pp_2}` (`4×4`, $\mu=0$ vanishes identically for even $J$); $J=3$ `{A2p_0, A2pp_0, A2p_1, A2pp_1, A2p_2, A2pp_2, A2p_3, A2pp_3}` (`8×8`).

| $J^{PC}$ | dim | $(a, b)$ | `E0` (Herm.) | `E0` (Re only) | `E1` (Herm.) | `E2` (Herm.) | $\max|\mathrm{Im}\,H|$ | `herm_err` | $\max|\sin\phi_{\mathrm{WL}}|$ | `id_wick` min | `E0 / 9.2327` | `AT2020` Ratio |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $1^{+-}$ | `4` | `(0.30, 1.80)` | **`9.2327`** | `9.4474` | **`10.0710`** | `11.2490` | `0.6189` | `9.13e-16` | `0.1337` | `0.99822` | `1.0000` / `1.0908` | `1.0000` / `1.2894` |
| $1^{--}$ | `4` | `(0.30, 1.75)` | **`9.4343`** | `9.6182` | `10.1283` | `11.0571` | `0.4895` | `1.05e-15` | `0.3865` | `0.99819` | **`1.0218`** | `1.3702` |
| $2^{+-}$ | `4` | `(0.45, 2.05)` | **`10.6150`** | `10.7942` | `11.7703` | `12.9743` | `0.4139` | `2.00e-15` | `0.9135` | `0.99797` | **`1.1497`** | `1.4411` |
| $2^{--}$ | `4` | `(0.45, 2.05)` | **`10.5988`** | `10.7485` | `11.8591` | `12.9695` | `0.4050` | `2.00e-15` | `0.9681` | `0.99797` | **`1.1480`** | `1.3322` |
| $3^{+-}$ | `8` | `(0.35, 1.90)` | **`10.5711`** | `10.8626` | `11.0986` | `11.9347` | `0.8066` | `3.71e-15` | `1.0000` | `0.99229` | **`1.1450`** | `1.1987` |
| $3^{--}$ | `8` | `(0.35, 1.90)` | **`10.3046`** | `10.6099` | `11.0506` | `11.8325` | `0.8355` | `3.71e-15` | `0.9994` | `0.99229` | **`1.1161`** | $\ge 1.420$ |

Explicit `4×4` complex Hermitian matrices for $J = 1$ (basis order `A2p_0, A2pp_0, A2p_1, A2pp_1`, exact entries in `data/cpp_results.json`):
- **$1^{+-}$ at `(0.30, 1.80)`:** `H[0] = [10.0602, -0.0985, -0.3013i, 0.1622 - 0.1013i]`, `H[1] = [-0.0985, 10.3811, +0.0411i, 0.7545 - 0.6189i]`, `H[2] = [+0.3013i, -0.0411i, 12.7487, 0.0800 + 0.1296i]`, `H[3] = [0.1622 + 0.1013i, 0.7545 + 0.6189i, 0.0800 - 0.1296i, 10.1562]`. Ground-state weights: `[0.0565, 0.4108, 0.0003, 0.5323]`; first-excited weights: `[0.9295, 0.0336, 0.0143, 0.0226]`.
- **$1^{--}$ at `(0.30, 1.75)`:** `H[0] = [10.0620, +0.2341, -0.3038i, -0.0705 + 0.0540i]`, `H[1] = [+0.2341, 10.2388, +0.0894i, 0.5678 - 0.4895i]`, `H[2] = [+0.3038i, -0.0894i, 12.8020, 0.0619 + 0.1904i]`, `H[3] = [-0.0705 - 0.0540i, 0.5678 + 0.4895i, 0.0619 - 0.1904i, 10.3670]`. Ground-state weights: `[0.1481, 0.4740, 0.0077, 0.3702]`; first-excited weights: `[0.8341, 0.0530, 0.0055, 0.1074]`.
- **Selected $J = 3$ `A2''` couplings at `(0.35, 1.90)`:** `3+-`: `(0,1) = +0.9011 - 0.8066i`, `(1,2) = +0.6111 - 0.5612i`, `(2,3) = +0.3822 - 0.4852i`; `3--`: `(0,1) = +0.9250 - 0.8355i`, `(1,2) = +0.6963 - 0.6282i`, `(2,3) = +0.4916 - 0.5559i`. Ground-state weights of `3+-`: `A2'(0..3) = [0.0019, 0.0001, 0.0003, 0.0886]`, `A2''(0..3) = [0.2539, 0.3769, 0.2020, 0.0762]`.
- **Full-basis $j_{\max}$ convergence:**
  - $J = 1$ (`jmax = 12, 20, 26, 32`): `1+- E0`: `9.1915 -> 9.2274 -> 9.2410 -> 9.2502` (`+0.0228` over `20->32`, `+0.0587` over `12->32`; `E1: 10.0520 -> 10.0784`); `1-- E0`: `9.3953 -> 9.4294 -> 9.4422 -> 9.4506` (`+0.0213` over `20->32`; `id_wick >= 0.99911`). Ratio `1--/1+-` shifts only from `1.02184` (`jmax=22`) to `1.02167` (`jmax=32`).
  - $J = 2, 3$ (`jmax = 12, 22, 26`): `2+-`: `10.5818 -> 10.6150 -> 10.6214`; `2--`: `10.5630 -> 10.5988 -> 10.6057`; `3+-`: `10.5353 -> 10.5711 -> 10.5784`; `3--`: `10.2670 -> 10.3046 -> 10.3124` (`3--/3+- = 0.97485` at `jmax=26`, `id_wick >= 0.99437`).
- **Unequal-$(a, b)$ sensitivity check ($J = 1$, $4\times 4$ generalized complex Hermitian $H v = E S v$):** Using the individually optimal `(a_r, b_r)` from Table VIII & `omitted_A2pp_mu1` (`1+-`: `(0.35,1.80), (0.45,1.95), (0.60,2.40), (0.375,1.90)`; `1--`: `(0.35,1.80), (0.35,1.90), (0.60,2.40), (0.45,1.90)`) yields `1+- E0 = 9.2580` (`+0.0254` above shared `(0.30, 1.80)`) and `1-- E0 = 9.4703` (`+0.0360` above shared `(0.30, 1.75)`), both matching `scipy.linalg.eigh(H, S)` to `<= 5.99e-9`.

![Non-variational j_max truncation drift and large-Nc evolution](figures/fig2_convergence_and_bounds.png)

## Theorem 4 — Continuum Lattice QCD Audit, Large-$N_c$ Scaling, Eq. (176), and GEVP Bound

Computed with 80-dps `python-flint` Arb in [`scripts/prove_theorem_4.py`](scripts/prove_theorem_4.py) $\to$ `data/results_t4.json`.

- **Scale-free ratio tensions — complete Table VI complex Hermitian vs lattice QCD:**
  - $1^{+-*}/1^{+-} = 1.0908$ vs `AT2020` `1.2894(130)` (**`15.22 σ`**) and `AT2021` $SU(\infty)$ `1.2974(114)` (**`18.15 σ`**).
  - $1^{--}/1^{+-} = 1.0218$ vs `AT2020` `1.3702(188)` (**`18.53 σ`**) and $SU(\infty)$ `1.2604(199)` (**`12.01 σ`**).
  - $2^{+-}/1^{+-} = 1.1497$ vs `AT2020` `1.4411(220)` (**`13.27 σ`**); $2^{--}/1^{+-} = 1.1480$ vs `1.3322(263)` (**`7.02 σ`**).
  - $3^{+-}/1^{+-} = 1.1450$ vs `AT2020` `1.1987(213)` (**`2.52 σ`**); $3^{--}/1^{+-} = 1.1161$ vs `AT2020` LB `>= 1.420` (**`12.98 σ`** below LB, wrong parity sign).
  - $1^{+-}/0^{++} = 2.2449$ (SGA) / `2.3488` (conv8) vs `AT2020` `1.7812(161)` (**`28.83 σ` / `35.29 σ`**).
  - (Unmixed CM25 Table VIII tensions retained in `data/results_t4.json`: `20.28 σ` / `23.94 σ` for $A_2''(0;1^{+-})$ vs $1^{+-*}$, `19.69 σ` / `13.11 σ` for $A_2'(0;1^{--})$ vs $1^{--}$.)
- **Large-$N_c$ WLS linear regressions (`AT2021` Tables 34–35, $N_c = 3,4,5,6,8,10,12$; Table 34 lists $SU(3)$ $2^{+-}$ as `8.91(15)` vs `AT2020` `8.74(12)*`):**
  - $1^{+-}_{\mathrm{gs}}$: $c_0 = 5.759(25), c_1 = 2.91(46)$ (`6.35 σ`, $\chi^2/\mathrm{dof} = 0.32$).
  - $1^{+-*}$: $c_0 = 7.472(57), c_1 = 2.80(83)$ (`3.36 σ`, $\chi^2/\mathrm{dof} = 1.88$).
  - **$1^{--}_{\mathrm{gs}}$: $c_0 = 7.134(86), c_1 = 9.80(1.31)$ (`7.46 σ`, $\chi^2/\mathrm{dof} = 1.65$)** — drops sharply from `8.31(10)` at $SU(3)$ to `7.26(11)` at $SU(\infty)$.
- **Constant-shift inconsistency (`arXiv:2503.15146v1` Eq. 176):** $\sigma = 0.150\,\mathrm{GeV}^2, C = -0.375\,\mathrm{GeV}$ shifts $3g$ $1^{+-}$ from `3.8807` to `2.7557 GeV` ($3C$), while shifting $2g$ $0^{++}$ (`1.5929 GeV`) down to `1.2179 GeV` ($1C$) or `0.7491 GeV` ($\frac{9}{4} C$) vs `AT2020` `1.653 GeV`. (Fitting `AT2020` `6.065` at $\sqrt{\sigma} = 0.485\,\mathrm{GeV}$ with the full-basis `9.2327` shifts $\sigma_{\mathrm{fit}}$ from `0.08618` to `0.10151 GeV^2`, still less than half of `0.235 GeV^2`.)
- **Two-glueball thresholds ($SU(3)$):** $0^{++}+1^{+-} = 9.470(45)\sqrt{\sigma}$, $2^{++}+1^{+-} = 10.959(46)$, $0^{-+}+1^{+-} = 11.341(60)$; all seven light $C=-1$ states sit below $0^{++}+1^{+-}$.
- **GEVP detectability:** At $t\sqrt{\sigma} = 0.3$ and $3\sigma$, resolving an orthogonal partner with overlap $\varepsilon = 0.10$ (`0.01`) requires correlator noise $\sigma_C/C(0) < 0.00516$ (`0.00052`) for the unmixed `2.49%` splitting (`0.1507 sqrt(sigma)`) and `< 0.00458` (`0.00046`) for the full-basis Hermitian `9.08%` splitting (`0.5507 sqrt(sigma)`).

## Dynamic Primary-Source Audit Summary

[`scripts/audit_literature.py`](scripts/audit_literature.py) (`data/audit_report.json`) executes **`14` `checked_by_calculation` entries (`10` programmatically flagged, zero hardcoded booleans)** and records **`15` `manual_reading_only` entries**:
- **Flagged (`10`):** `AUD-01a/b` (`arXiv:2609.16790v1` Table I swaps $C(d^{abc})=-1$ and $C(f^{abc})=+1$), `AUD-02` (Table VIII $1^{--}/1^{+-} = 1.000$ vs `1.3702`), `AUD-03` (Eqs. 174–175 trace shift `+0.0331`), `AUD-04a` (`1.0249` vs `1.2894`), `AUD-06` (Table VII `N_vbar=30 -> 100` shift `+0.0896`), `AUD-08` (`AT2020` vs `MP99` `1.3702` vs `1.3092`), `AUD-09` (duplicate Refs. [43]=[45] in `arXiv:2609.16790v1`), `AUD-10` (Table VIII $1^{+-}/0^{++}$ vs `1.7812`), and `AUD-12` (`arXiv:2503.15146v1` Ref. [38] cites `"Phys. Rev. Lett. 23 (1950) 845"`; actual paper is D. C. Peaslee, *Helv. Phys. Acta* 23, 845, 1950).
- **Unflagged (`4`):** `AUD-04b`, `AUD-05` (`0.08618` vs `0.086 GeV^2`), `AUD-07` (`2.9408` vs `2.942 GeV`), `AUD-11` (`Table I` coefficient sums `= 3.0`).
- **Additional PDF inspection notes:** `arXiv:2503.15146v1` Eq. (149) lines 3–4 print `{}_{-1}^J`; `hep-lat/0510074` Table VIII misquotes `MP99` $1^{--}$ as `9.50(4)` instead of `9.40(6)`.

## Verification & Reproducibility

Run `./verify.sh` (enforces `PYTHONDONTWRITEBYTECODE=1`, caps all 6 BLAS/OpenMP/FLINT thread vars to `1`, confirms literal `exit 2` refusal of `python3 -O` and `PYTHONOPTIMIZE=1`, builds and runs `src/crosscheck.cpp` with `-std=c++17 -O2 -Wall -Wextra -Werror`, runs Theorems 1–4, literature audit, figure generation, `45/45` adversarial tamper/negative/truncation/null/complex-Hermitian/manifest tests, Markdown/math/leak hygiene check with `PYC_COUNT=0 LEAK_HITS=0 MD_ERRS=0`, and verifies `manifest.json`).
