# PC-2366 — Additional Low-Lying $C$-Odd States in the Three-Gluon Helicity Spectrum

**Problem:** [PC-2366 (`PC-002366`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2366) — *"Are extra three-gluon particle states predicted by a simple model real, or are they artifacts that lattice calculations correctly omit?"*
**Honest verdict:** **Partial result.** Whether any additional low-lying $C = -1$ glueball states exist in continuum $SU(3)$ Yang–Mills theory (beyond the established spectrum of `AT2020`, `AT2021`, `MP99`, and `C06`) remains strictly **open** and requires high-statistics continuum lattice QCD with enlarged $\mathbf{E}$- and $\mathbf{B}$-rich $d^{abc}$ operator bases and multi-operator GEVP resolution.

Instead of claiming a lattice discovery or non-existence proof, this work delivers **four verified analytical and numerical theorems**, the **first explicit computation of all six omitted $|\Psi; A_2''; |\mu|=1; J^{\mp-}\rangle$ ($J = 1, 2, 3$) helicity states** from Chevalier & Mathieu (`arXiv:2503.15146v1`), a **complete zero-dependency ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Werror`) cross-check** reproducing both the two-gluon and three-gluon tables of `arXiv:2503.15146v1`, and a **dynamic primary-source audit** (`14` calculated checks with `10` flagged discrepancies, `0` hardcoded booleans, plus `15` manually read items) across `13` primary PDFs.

## Headline Finding

Chevalier & Mathieu (`arXiv:2503.15146v1`, p. 36) omitted the six $|\Psi; A_2''; |\mu|=1; J^{\mp-}\rangle$ ($J = 1, 2, 3$) states due to computational cost and conjectured that adding them might resolve their `10%` $2^{+-}$ and `5%` $1^{--}$ mass deficits relative to lattice QCD. Computing all six omitted states explicitly (with Wick identity checks $\langle\mathbf{1}\rangle_{j_{\max}=20}/\langle\mathbf{1}\rangle = 0.9986\text{–}0.9991$) **refutes that conjecture** and confirms the prediction of our **Dalitz-Node Theorem (Theorem 1)**:

- Because $A_2'$ ($|\mu| = 1$) carries a forced isotropic quadratic node $|K_1|^2 = \frac{9}{4} r^2 + O(r^3)$ at the equilateral peak $w_1 = w_2 = w_3$ while $A_2''$ ($|\mu| = 1$) is nodeless, **every single omitted $A_2''(|\mu|=1)$ state drops $1.54$ to $2.49\sqrt{\sigma}$ ($12.0\%\text{–}18.4\%$) below $A_2'(|\mu|=1)$** (and $1.69$ to $3.44\sqrt{\sigma}$ below $A_2'(|\mu|=1)$ at the same $(a,b)$).
- The omitted $A_2''(|\mu|=1; 1^{+-})$ sits at $10.1230\sqrt{\sigma}$ (`1.0067` times $A_2'(0;1^{+-}) = 10.0553\sqrt{\sigma}$), creating a **third** ultra-low-lying $1^{+-}$ state only `0.67%` above the ground state; $1^{--}$ drops from `1.233` to `1.025` (vs `AT2020` `1.3702`, a **`25.2%` deficit**); $2^{+-}$ drops from `1.279` to `1.126` (vs `AT2020` `1.4411`, a **`21.9%` deficit**); $2^{--}$ drops to `1.121` (vs `AT2020` `1.3322`, a **`15.9%` deficit**); and $3^{--}$ drops to `1.187` (vs `AT2020` $\ge 1.420$).
- Furthermore, re-evaluating the $\mu = 0$ $A_2' \oplus A_2''$ mixing (`Eq. (174)–(175)` of `arXiv:2503.15146v1`) reproduces the paper's $J = 1, P = +$ downward shift (`-0.0303` vs `-0.0298`), while showing that the **unchecked** negative-parity channels have $2.3\times\text{–}3.1\times$ larger $|H_{12}|$ (`+0.2165` for $1^{--}$, `+0.1424` for $3^{--}$) and **invert the parity ordering**: $M(1^{--}) = 9.9051 < M(1^{+-}) = 10.0345$ and $M(3^{--}) = 11.8944 < M(3^{+-}) = 12.0722$, opposite to continuum lattice QCD.

Taken together with the exact $|\Delta Q_D| = 6$ parity-degeneracy obstruction (Theorem 2A), the unsplit $\ell(\ell+1)\ln|s|$ quadrature bias and non-variational $j_{\max}$ drift (Theorem 3), and the continuum lattice QCD / large-$N_c$ / GEVP detectability audit (Theorem 4), the extra low-lying $C = -1$ states predicted by the simple two-body-potential helicity model are **structural artifacts of missing $\mathbf{E}$–$\mathbf{B}$ / three-body helicity-flip dynamics** (and unmixed nodal/parity symmetries), not missing continuum Yang–Mills states. Nevertheless, formally ruling out additional states inside a $2.5\%$ mass window in full $SU(3)$ Yang–Mills remains an open lattice problem.

![Scale-free C-odd glueball spectrum: helicity model vs continuum lattice QCD](figures/fig1_spectrum_audit.png)

## Theorem 1 — Exact $S_3 \times \Pi$ Group Theory, $SU(3)$ $C$-Parity, Dalitz Node, and $(\mathbf{E},\mathbf{B})$ Maps

Computed and verified in [`scripts/prove_theorem_1.py`](scripts/prove_theorem_1.py) $\to$ `data/results_t1.json`.

### 1.1 $SU(3)$ Charge Conjugation (`AUD-01`)

Using explicit Gell-Mann generators $T^a = \lambda^a / 2$ with charge-conjugation matrix $C_{ab} = 2\,\mathrm{Tr}[(-T^{a\top}) T^b]$ (verifying $C^2 = I_8$), we compute:
- $\delta_{ab}$: $C(\delta) = +1$, max error `0.0`.
- $f_{abc} = -2i\,\mathrm{Tr}([T^a, T^b] T^c)$: $C(f) = +1$, $\sum f_{abc}^2 = 24.0$, max error `0.0`.
- $d_{abc} = 2\,\mathrm{Tr}(\{T^a, T^b\} T^c)$: $C(d) = -1$, $\sum d_{abc}^2 = 40/3$, max error `0.0`, with $f \cdot d = 0.0$.

This directly contradicts `arXiv:2609.16790v1` Table I (p. 6) and Sec. II.A, which swap the $C$-parities of $f^{abc}$ and $d^{abc}$, and agrees with Boulanger et al. (`arXiv:0806.3174` Eqs. B2–B3) and Llanes-Estrada et al. (`hep-ph/0507205`).

### 1.2 $S_3$ Action on Berman Helicity States & Equilateral Fiber Multiplicities

The transpositions $P_{12}, P_{13}, P_{23}$ from `arXiv:2503.15146v1` Eq. (86a–c) satisfy all involutions $P_{ij}^2 = 1$, the braid relation $P_{12} P_{13} P_{12} = P_{23}$, and $(P_{12} P_{13})^3 = 1$ across `1,152` checked $(J, \mu, \lambda_1, \lambda_2, \lambda_3, \omega)$ configurations (`J = 0..5`), with max relation error `5.89e-15` and max angle-sum error $|\varphi_{12} + \varphi_{13} + \varphi_{23} - 2\pi| = 1.78\times 10^{-15}$.

Evaluating the exact $S_3$ character decomposition $(m_{A_1}, m_{A_2}, m_E)$ on the helicity fiber at the equilateral point $\omega_1 = \omega_2 = \omega_3$ (for all $J = 0..6$, $\mu = 0..J$, $P = \pm 1$) yields:
- $\mu = 0$, $J$ odd: $(2, 0, 1)$ (symmetric $A_1$ exists; no $A_2$ on the fiber).
- $\mu = 0$, $J$ even: $(0, 2, 1)$ (no symmetric $0^{\pm-}$ state exists at $\mu = 0$).
- $\mu \not\equiv 0 \pmod 3$: $(1, 1, 3)$ (only one $A_1$ and one $A_2$ survive — specifically $A_2''$ survives at the equilateral point while $A_2'$ vanishes identically).
- $\mu > 0$, $\mu \equiv 0 \pmod 3$: $(2, 2, 2)$.

### 1.3 Dalitz-Node Theorem

The symmetrization factor $K_\mu(\omega_1, \omega_2, \omega_3) = 1 + e^{-i\varphi_{23}\mu} + e^{i\varphi_{13}\mu}$ appearing in $|\Psi; A_2'; |\mu|=1; J^{\mp-}\rangle$ obeys:
- At the equilateral center $\omega_1 = \omega_2 = \omega_3$ ($\varphi_{12} = \varphi_{13} = \varphi_{23} = 2\pi/3$): $|K_\mu|^2 = 9$ for $\mu \equiv 0 \pmod 3$ and $|K_\mu|^2 = 0$ for $\mu \not\equiv 0 \pmod 3$ (checked for $\mu = 0..6$, max error `1.22e-29`).
- Expanding $\omega_1 = 1 + r\cos\alpha$, $\omega_2 = 1 + r\cos(\alpha + 2\pi/3)$, $\omega_3 = 1 + r\cos(\alpha - 2\pi/3)$ on the Dalitz slice $\omega_1 + \omega_2 + \omega_3 = 3$ yields the **exact isotropic quadratic node**:
$$|K_1|^2 = \frac{9}{4} r^2 + \mathcal{O}(r^3),$$
independent of $\alpha$ (`c0 = 0`, `c1 = 0`, `c2 = 9/4` symbolically in SymPy; empirical max error `2.25e-6` at $r = 10^{-6}$).
- At the collinear boundaries (e.g., $(1, 1, 2)$ where $\varphi_{13} = \varphi_{23} = \pi$): $K_\mu = 1 + 2(-1)^\mu$, so $|K_\mu|^2 = 9$ for even $\mu$ and $|K_\mu|^2 = 1$ for odd $\mu$.
- In Jacobi coordinates $(u, p_{12}, p_3)$, Eq. (128) is verified to `3.33e-16`, and at $u = 0$ the node lies exactly at $p_{12} = \frac{\sqrt{3}}{2} p_3$.

![Dalitz node of A2'(|mu|=1) and GEVP detectability contours](figures/fig3_dalitz_node_and_eb.png)

### 1.4 Free-YM $d^{abc}$ Conformal Primary Hilbert Series & Dim-6 $(\mathbf{E}, \mathbf{B}) \leftrightarrow$ Helicity Maps

Using exact integer Laurent arithmetic for the $S_3$-symmetric single-gluon self-dual/anti-self-dual characters $z_\pm$:
- At $\Delta = 6$ ($n_D = 0$), total state count is $\binom{6+3-1}{3} = 56 = 20\,(A_2') + 36\,(A_2'')$, decomposing as:
  - $E^0 B^3$ ($P=+$): $J = \{1:1,\, 3:1\}$; $E^1 B^2$ ($P=-$): $\{1:2,\, 2:1,\, 3:1\}$;
  - $E^2 B^1$ ($P=+$): $\{1:2,\, 2:1,\, 3:1\}$; $E^3 B^0$ ($P=-$): $\{1:1,\, 3:1\}$ (**zero $J=0$ operators**).
- Across $\Delta = 6, 7, 8, 9, 10$, **zero true 4D Lorentz scalar $(0, 0)$ primaries exist** in the $d^{abc}$ three-gluon sector (`true_scalar_00_count = 0` for all $\Delta \le 10$); the $SO(3)_{\mathrm{diag}}$ singlets appearing at $\Delta = 7$ (`A2'': 0:1` from `(0.5, 1.5)`/`(1.5, 1.5)`), $\Delta = 8$ (`A2'': 0:1`), $\Delta = 9$ (`A2': 0:1` from `(1.5, 1.5)`, `A2'': 0:2`), and $\Delta = 10$ (`A2'': 0:2`) arise exclusively from time components of higher-rank Lorentz tensors. In contrast, the dim-8 four-gluon $M[2,2]$ (`10_a - 10_a*`, $C = -1$) representation already contains a $0^{+-}$ operator in $E^0 B^4$ (`J = {0:1, 2:1}`).
- Exact orthogonal unitary maps $U_J$ from the $(\mathbf{E}, \mathbf{B})$ basis to the helicity basis give exact rational probability matrices $P_{ij} = (U_J)_{ij}^2$:
  - **$J = 1, P = +$** (rows `A2'`, `A2''_0`, `A2''_2`; cols `B^3`, `(E·E)B`, `[E^2 B]_orth`):
    $$P_1 = \begin{pmatrix} 1/4 & 5/12 & 1/3 \\ 5/8 & 3/8 & 0 \\ 1/8 & 5/24 & 2/3 \end{pmatrix}, \qquad \langle N_E \rangle_+ = \left(\frac{3}{2},\, \frac{3}{4},\, \frac{7}{4}\right), \qquad \langle N_E \rangle_- = \left(\frac{3}{2},\, \frac{9}{4},\, \frac{5}{4}\right).$$
  - **$J = 3, P = +$** (rows `A2'`, `A2''`; cols `B^3`, `E^2 B`):
    $$P_3 = \begin{pmatrix} 1/4 & 3/4 \\ 3/4 & 1/4 \end{pmatrix}, \qquad \langle N_E \rangle_+ = \left(\frac{3}{2},\, \frac{1}{2}\right), \qquad \langle N_E \rangle_- = \left(\frac{3}{2},\, \frac{5}{2}\right).$$
  - **$J = 2$:** unique dim-6 states, so $2^{+-}$ is pure $E^2 B$ ($N_E = 2$) and $2^{--}$ is pure $E B^2$ ($N_E = 1$).

## Theorem 2 — $|\Delta Q_D| = 6$ Parity-Degeneracy Obstruction, Herbst/Hall–Post Bounds, and $\mathbf{E}$/$\mathbf{B}$ Splitting

Computed with 80-dps `python-flint` Arb and `mpmath` in [`scripts/prove_theorem_2.py`](scripts/prove_theorem_2.py) $\to$ `data/results_t2.json`.

### 2.1 Theorem 2A — Exact $|\Delta Q_D| = 6$ Obstruction

For any $A_2'$ state $|\Psi; A_2'; \mu; J^{\pm-}\rangle$, the parity splitting is proportional to $\mathrm{Re}\,\langle +++ | H | --- \rangle$, which changes the total helicity (duality charge) $Q_D = \lambda_1 + \lambda_2 + \lambda_3$ by $|\Delta Q_D| = 6$ and requires **3 simultaneous helicity flips**. Because any 1- or 2-body operator $V_{ij}$ (including arbitrary spin-orbit, tensor, OGE, hyperfine, nonlocal, or velocity-dependent terms) carries $\delta_{\lambda_k, \bar\lambda_k}$ for the spectator gluon $k \ne i, j$, we have $\langle +++ | H_{\le 2} | --- \rangle \equiv 0$ identically (`allowed_by_le_2body = 0`). Hence **every $A_2'$ state is strictly parity-degenerate** for all $(J, \mu, \Psi)$ under any two-body Hamiltonian. In contrast, two-gluon $0^{++}$ vs $0^{-+}$ requires only 2 flips ($|\Delta Q_D| = 4$), and $A_2' \leftrightarrow A_2''$ mixing via $V_{12}$ has exactly `6` nonzero matrix elements (matching `arXiv:2503.15146v1` Eq. 150).

### 2.2 Theorem 2B — Exact Herbst Partial-Wave Stability & Hall–Post Bounds

For the massless Salpeter–Coulomb operator $|p| - \kappa/r$ in partial wave $\ell$, the exact Herbst (1977) critical coupling is
$$\kappa_{\mathrm{crit}}(\ell) = 2 \left[\frac{\Gamma\bigl((\ell+2)/2\bigr)}{\Gamma\bigl((\ell+1)/2\bigr)}\right]^2 = \left\{\frac{2}{\pi},\, \frac{\pi}{2},\, \frac{8}{\pi},\, \frac{9\pi}{8},\, \dots\right\},$$
verified at 80 dps via DLMF 14.8.15 Mellin integration (`rel_diff = 0.0` for $\ell = 0, 1, 2$ and `1.19e-81` for $\ell = 3$). At the model coupling $\alpha_s = 0.450$:
- Spinless $2g$ ($\ell = 0$): $\kappa = 3\alpha_s/2 = 0.675 > 2/\pi = 0.63661977$ ($\alpha_{s,\mathrm{crit}} = 4/(3\pi) = 0.42441318$) — **unbounded below**.
- Helicity $2g$ $S^+(0^{++})$: $\ell = 0$ weight $2/3$ gives $\kappa_{\mathrm{eff}} = 0.450 < 2/\pi$ — **stable** (and $D^+(2^{++})$ has $\ell = 0$ weight $2/5 \implies \kappa_{\mathrm{eff}} = 0.270$, stable).
- Three-gluon pair collapse: $\kappa_{\mathrm{pair}} = 3\alpha_s/4 = 0.3375 < 2/\pi$ — **stable**.
- Using the sharp CM-frame inequality $\sum_{i=1}^3 |\mathbf{p}_i| \ge \frac{1}{2}\sum_{i<j}|\mathbf{p}_i - \mathbf{p}_j|$ (50,000 random samples: min ratio `1.0108 >= 1`), the pure-linear ($\alpha_s = 0$) Hall–Post lower bound gives $E_0(H_{3g}(0)) \ge 3 e_0(p + r) = 6.696862\sqrt{\sigma}$ (`7.103095` for Y-junction $\frac{9}{8}$), already **above** `AT2020`'s $1^{+-} = 6.065(40)\sqrt{\sigma}$ (whereas at Herbst criticality $\kappa = 2/\pi$ it drops to $3.409804\sqrt{\sigma}$).

### 2.3 Theorem 2C — Spherical-Cavity TM/TE Ratio & $\delta_{EB} N_E$ Mixing

Solving $\tan x_{\mathrm{TE}} = x_{\mathrm{TE}}/(1 - x_{\mathrm{TE}}^2)$ and $\tan x_{\mathrm{TM}} = x_{\mathrm{TM}}$ at 80 dps gives $x_{\mathrm{TE}} = 2.7437072700$, $x_{\mathrm{TM}} = 4.4934094579$, and $x_{\mathrm{TM}}/x_{\mathrm{TE}} = 1.6377146014$, yielding zero-parameter cavity ratios $1^{--}/1^{+-} = 1.2126$, $1^{+-*}/1^{+-} = 1.4251$, and $2^{+-}/2^{--} = 1.1753$. Across `AT2020`/`AT2021`, the empirical energy cost per TM/$\mathbf{E}$ mode is $\delta_{EB} \approx 1.4\text{–}1.9\sqrt{\sigma}$ for $2g$ (`0++ -> 0-+`: `1.871(50)` in $SU(3)$, `1.639(30)` in $SU(\infty)$; `2++ -> 2-+`: `1.426(93)`, `1.432(41)`) and `1.50–2.25` for $1^{+-} \to 1^{--}$ (`0.878(36)` / `0.857(31)` per $N_E$ for $1^{+-} \to 1^{+-*}$, `0.66(19)` / `0.656(94)` for $2^{--} \to 2^{+-}$). Transforming $H_{EB} = \delta_{EB} N_E$ into the $J = 1, P = +$ helicity basis via $U_1$ produces large off-diagonal $A_2' \leftrightarrow A_2''$ mixing (Frobenius norm `0.8660` $= \sqrt{3}/2$, eigenvalues `[0, 2, 2]`), directly breaking the $|\Delta Q_D| = 6$ degeneracy.

## Theorem 3 — Independent ISO C++17 Solver, Quadrature Bias Discovery, and First Computation of Omitted $A_2''(|\mu|=1)$

Zero-dependency ISO C++17 engine [`src/crosscheck.cpp`](src/crosscheck.cpp) compiled cleanly with `g++ -std=c++17 -O2 -Wall -Wextra -Werror`, cross-checked in [`scripts/prove_theorem_3.py`](scripts/prove_theorem_3.py) $\to$ `data/results_t3.json`. Special-function tests: Wigner-$d$ orthogonality error `1.9984e-15`, Legendre $Q_\ell$ recurrence error `1.7054e-15`, spline vs direct check `1.3594e-5` (using $p_{12} = p_{12,\max} t^{2.5}$ so $\sqrt{p_{12}} \sim t^{1.25}$ is $C^1$ at $t=0$). Cross-checks: **2g Python vs C++17 max diff = `5.17e-9`**, **3g kinetic Python vs C++17 max diff = `4.88e-9`**, **$A_2'$ exact parity degeneracy err = `0.00e+00`**.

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

Scale-free $M(1^{+-})/M(0^{++})$ in the model is **`2.4247`** (using SGA $0^{++}$) or **`2.5369`** (using converged 8-Gaussian $0^{++}$), vs `AT2020` continuum **`1.7812(161)`** and `AT2021` $SU(\infty)$ **`1.8750(118)`**. The UV stability test on $S^+(0^{++})$ holds flat (`3.9449` at 6G vs `3.9446` at 10G up to $a_{\max} = 250$).

### 3.2 Three-Gluon Table VIII Reproduction & Exact $\ell(\ell+1)\ln|s|$ Quadrature-Bias Discovery

In the linear potential kernel for $\ell \ge 1$,
$$\frac{(1-s^2)\bigl[(z^2-1)Q'_\ell(z) + 1\bigr]}{s^2} = \ell(\ell+1)\bigl(1 - 2 H_\ell - 2\ln|s|\bigr) + \mathcal{O}(\ell^4 s^2 \ln|s|),$$
unsplit Gauss–Legendre quadrature on $s \in (-1, 1)$ suffers an $\mathcal{O}(\ell(\ell+1)/N_{\bar v})$ downward bias (at $\ell=10, a=0.35$, plain $N_{\bar v}=100$ underestimates $\langle r\rangle_{10}$ by `7.16%`, and plain $N_{\bar v}=200$ by `3.60%`). Splitting out the smooth $\ell=0$ term on plain GL and integrating the $\ell \ge 1$ logarithmic remainder on $s = \pm t^3$ with exact small-$|s|$ asymptotics (`|s| < 1.5e-4`) eliminates this bias. Below, `E_plain` uses `Nvb=100` plain GL and `E_exactQ` uses the exact smooth+log split (`Nvb=80`), both at $j_{\max} = 20$:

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

All two-Gaussian variational refinement tests confirm single-Gaussian error is negligible compared to the `25%` lattice discrepancy: DGA on $A_2'(0; 1^{+-})$ with bases `{(0.22, 1.55), (0.55, 2.05)}` yields $E_1 = 10.0339\sqrt{\sigma}$ (`-0.31%` below single-Gaussian `10.0648`), and $E_2 = 13.3174\sqrt{\sigma}$.

### 3.3 Quadrature Drift, Non-Variational $j_{\max}$ Drift, and $\mu = 0$ Parity Inversion

- **$N_{\bar v}$ drift on $A_2'(0; 1^{+-})$ (plain GL):** `9.7825` ($30$) $\to$ `9.8899` ($50$) $\to$ `9.9720` ($100$) $\to$ `10.0135` ($200$) $\to$ `10.0291` ($320$) $\to$ **`10.0553`** (exact smooth+log split), a total `+0.2728` drift.
- **Non-variational $j_{\max}$ upward drift (exact smooth+log):** from $j_{\max} = 4$ to $32$, $A_2'(0; 1^{+-})$ rises **`+0.1385`** (`9.9311 -> 10.0696`, Wick $\langle\mathbf{1}\rangle$: `0.9907 -> 0.9998`), $A_2''(0; 1^{+-})$ rises `+0.2799` (`10.0558 -> 10.3358`, `0.9783 -> 0.9996`), and $A_2''(0; 1^{--})$ rises `+0.3422` (`9.8873 -> 10.2295`, `0.9733 -> 0.9995`).
- **$\mu = 0$ coupled $A_2' \oplus A_2''$ diagonalization ($j_{\max}=22$, exact smooth+log):**
  - $J=1, P=+$ `(0.40, 1.85)`: $H_{11}=10.0648, H_{22}=10.3388, H_{12}=-0.0960 \implies E_1=10.0345, E_2=10.3691$ (shift `-0.0303`, matching CM25 Eq. 175's `9.9902 - 10.020 = -0.0298`!).
  - $J=1, P=-$ `(0.35, 1.85)`: $H_{11}=10.0580, H_{22}=10.2116, H_{12}=+0.2165 \implies E_1=\mathbf{9.9051}, E_2=10.3645$ (inverts $1^{--} < 1^{+-}$!).
  - $J=3, P=+$ `(0.55, 2.25)`: $H_{11}=12.0883, H_{22}=12.2000, H_{12}=+0.0454 \implies E_1=12.0722, E_2=12.2161$.
  - $J=3, P=-$ `(0.50, 2.25)`: $H_{11}=12.0970, H_{22}=11.9944, H_{12}=+0.1424 \implies E_1=\mathbf{11.8944}, E_2=12.1970$ (inverts $3^{--} < 3^{+-}$!).

![Non-variational j_max truncation drift and large-Nc evolution](figures/fig2_convergence_and_bounds.png)

### 3.4 First Explicit Calculation of Omitted $|\Psi; A_2''; |\mu|=1; J^{\mp-}\rangle$ ($J = 1, 2, 3$)

| $J^{PC}$ | $(a_{\mathrm{opt}}, b_{\mathrm{opt}})$ | $E_{A_2''(|\mu|=1)}$ | `id_wick` | $E_{A_2'}$ (same $a,b$) | $H_{12}$ | Coupled $[E_1, E_2]$ | Ratio to `10.0553` | AT2020 Ratio |
|---|---|---:|---:|---:|---:|---|---:|---:|
| $1^{--}$ | `(0.450, 1.90)` | **`10.3054`** | `0.99912` | `12.6673` | `+0.0592` | `[10.3039, 12.6687]` | **`1.0249`** | `1.3702` |
| $1^{+-}$ | `(0.375, 1.90)` | **`10.1230`** | `0.99898` | `12.6553` | `+0.0756` | `[10.1208, 12.6576]` | **`1.0067`** | `1.0000` / `1.2894` |
| $2^{+-}$ | `(0.500, 2.05)` | **`11.3173`** | `0.99881` | `13.0884` | `+0.0022` | `[11.3173, 13.0884]` | **`1.1255`** | `1.4411` |
| $2^{--}$ | `(0.425, 2.15)` | **`11.2698`** | `0.99872` | `13.0113` | `-0.0072` | `[11.2698, 13.0113]` | **`1.1208`** | `1.3322` |
| $3^{--}$ | `(0.450, 2.20)` | **`11.9386`** | `0.99856` | `15.3754` | `+0.0182` | `[11.9385, 15.3755]` | **`1.1873`** | $\ge 1.420$ |
| $3^{+-}$ | `(0.450, 2.20)` | **`12.0440`** | `0.99856` | `15.3754` | `+0.0172` | `[12.0439, 15.3755]` | **`1.1978`** | `1.1987` |

Notice how remarkably small $|H_{12}|$ is across all six channels (`0.0022` to `0.0756`), shifting $A_2''(|\mu|=1)$ by at most `0.0023`. Far from fixing the `2+-` and `1--` deficits, adding $A_2''(|\mu|=1)$ multiplies the spurious low-lying states and deepens both deficits to **`22%–25%`**.

## Theorem 4 — Continuum Lattice QCD Audit, Large-$N_c$ Scaling, Eq. (176), and GEVP Bound

Computed with 80-dps `python-flint` Arb in [`scripts/prove_theorem_4.py`](scripts/prove_theorem_4.py) $\to$ `data/results_t4.json`.

- **Scale-free ratio tensions vs CM25 Table VIII:**
  - $A_2''(0; 1^{+-})/A_2'(0; 1^{+-}) = 1.02485$ vs `AT2020` $1^{+-*}/1^{+-} = 1.2894(130)$ (**`20.28 σ`**) and `AT2021` $SU(\infty)$ $1.2974(114)$ (**`23.94 σ`**).
  - $A_2'(0; 1^{--})/A_2'(0; 1^{+-}) = 1.000$ vs `AT2020` $1.3702(188)$ (**`19.69 σ`**) and $SU(\infty)$ $1.2604(199)$ (**`13.11 σ`**).
  - Even the inflated nodal $A_2'(1; 1^{+-}) = 1.22804$ sits `4.70 σ` ($SU(3)$) and `6.09 σ` ($SU(\infty)$) below $1^{+-*}$, while $A_2'(1; 1^{--})$ is `7.56 σ` below `AT2020` $1^{--}$ and $A_2'(1; 2^{+-}) = 1.27166$ is `7.72 σ` below `AT2020` $2^{+-}$.
- **Large-$N_c$ WLS linear regressions ($M/\sqrt{\sigma} = c_0 + c_1/N_c^2$, `AT2021` Tables 34–35 for $N_c = 3,4,5,6,8,10,12$; note `AT2021` Table 34 lists $SU(3)$ $2^{+-}$ as `8.91(15)` vs `AT2020` Table 17 `8.74(12)*`):**
  - $1^{+-}_{\mathrm{gs}}$: $c_0 = 5.759(25), c_1 = 2.91(46)$ (`6.35 σ`, $\chi^2/\mathrm{dof} = 0.32$).
  - $1^{+-*}$: $c_0 = 7.472(57), c_1 = 2.80(83)$ (`3.36 σ`, $\chi^2/\mathrm{dof} = 1.88$).
  - **$1^{--}_{\mathrm{gs}}$: $c_0 = 7.134(86), c_1 = 9.80(1.31)$ (`7.46 σ`, $\chi^2/\mathrm{dof} = 1.65$)** — drops sharply from `8.31(10)` at $SU(3)$ to `7.26(11)` at $SU(\infty)$ (Table 38), crossing below $1^{+-*}$ at large $N_c$, consistent with suppressed $O(1/N_c^2)$ $d^{abc}$–mixing/$\mathbf{E}$-mode effects in the vector channel.
- **Constant-shift inconsistency (`arXiv:2503.15146v1` Eq. 176):** applying $\sigma = 0.150\,\mathrm{GeV}^2$ and $C = -0.375\,\mathrm{GeV}$ shifts $3g$ $1^{+-}$ from `3.8807` to `2.7557 GeV` (with $3C = -1.125\,\mathrm{GeV}$), while applying either $1\cdot C$ or Casimir $(9/4) C$ to the $2g$ $0^{++}$ (`1.5929 GeV` at $\sigma=0.150$) drives it down to **`1.2179 GeV`** or **`0.7491 GeV`** (vs `AT2020` `1.653 GeV`).
- **Two-glueball thresholds ($SU(3)$):** $0^{++}+1^{+-} = 9.470(45)\sqrt{\sigma}$, $2^{++}+1^{+-} = 10.959(46)$, $0^{-+}+1^{+-} = 11.341(60)$; all seven light $C=-1$ states (`1+-`, `3+-`, `1+-*`, `2--`, `1--`, `2+-`, `4+-`) sit strictly below the $0^{++}+1^{+-}$ continuum threshold.
- **GEVP detectability:** resolving an orthogonal $1^{+-}$ partner split by $\Delta E = 0.15072\sqrt{\sigma}$ (`2.485%` of `6.065`) at $3\sigma$ with overlap $\varepsilon = |c_2|^2$ requires correlator noise $\sigma_C/C(0) < \varepsilon e^{-E_2 t}/3$: at $t\sqrt{\sigma} = 0.3$ (`0.5`), this demands `0.00516` (`0.00149`) for $\varepsilon = 0.10$ and `0.00052` (`0.00015`) for $\varepsilon = 0.01$. Notice `AT2020` uses 27 prototype **purely spacelike** blocked Wilson loops (reflection-positive), whereas `C06` includes temporal (chromoelectric) loops and reproduces `MP99`.

## Dynamic Primary-Source Audit Summary

[`scripts/audit_literature.py`](scripts/audit_literature.py) (`data/audit_report.json`) executes **`14` `checked_by_calculation` entries (`10` programmatically flagged, zero hardcoded booleans)** and records **`15` `manual_reading_only` entries**:

- **Flagged (`10`):**
  - `AUD-01a/b` (`arXiv:2609.16790v1`, Table I & Sec. II.A): **Swaps $C$-parities of $d^{abc}$ (exact $-1$, quoted $+1$) and $f^{abc}$ (exact $+1$, quoted $-1$).**
  - `AUD-02` (`arXiv:2503.15146v1` vs `AT2020`): $A_2'$ $M(1^{--})/M(1^{+-}) = 1.000$ vs `1.3702`.
  - `AUD-03` (`arXiv:2503.15146v1`, Eqs. 174–175): mixed eigenvalue sum `20.3221` vs unmixed sum `20.289` (`+0.0331` from shared $(a,b)$).
  - `AUD-04a` (`arXiv:2503.15146v1` vs `AT2020`): $A_2''(0;1^{+-})/A_2'(0;1^{+-}) = 1.0249$ vs `1.2894`.
  - `AUD-06` (`arXiv:2503.15146v1`, Table VII): `N_vbar=30 -> 100` shift is `+0.0896` despite text saying "stabilizes to two significant digits".
  - `AUD-08` (`AT2020` vs `MP99`): $M(1^{--})/M(1^{+-}) = 1.3702$ vs `1.3092` (`4.7%` shift).
  - `AUD-09` (`arXiv:2609.16790v1`, Refs. [43] & [45]): **Duplicate bibliography entries** for Boulanger et al., *Eur. Phys. J. A* 38 (2008) 317 (distinct count `1` vs expected `2`).
  - `AUD-10` (`arXiv:2503.15146v1` vs `AT2020`): scale-free $M(1^{+-})/M(0^{++}) = 2.425\text{–}2.436$ vs `1.7812`.
  - `AUD-12` (`arXiv:2503.15146v1`, Ref. [38]): cites `"Phys. Rev. Lett. 23 (1950) 845"` — PRL launched in 1958; actual paper is **D. C. Peaslee, *Helv. Phys. Acta* 23, 845 (1950)**.
- **Unflagged (`4`):** `AUD-04b` (`1.2280` vs `1.2894` within `0.05` — note `4.70 σ` in `T4`), `AUD-05` (`sigma_fit = 0.08618` vs `0.086 GeV^2`), `AUD-07` (`AT2020` `6.065 * 1.160 * 0.418 = 2.9408` vs `2.942 GeV`), and `AUD-11` (`Table I` squared weight sums equal `3.0`).
- **Additional visual PDF note (`manual_reading_only`):** `arXiv:2503.15146v1` Eq. (149) lines 3–4 literally print `{}_{-1}^J` (verified by PNG inspection; Ghostscript `txtwrite` strips subscripts); `hep-lat/0510074` Table VIII misquotes `MP99` $1^{--}$ as `9.50(4)` (MP99's $2^{*-+}$ entry) instead of `9.40(6)`.

## Verification & Reproducibility

Run `./verify.sh` (sources no external secrets, enforces `PYTHONDONTWRITEBYTECODE=1`, confirms literal `exit 2` refusal of `python3 -O` and `PYTHONOPTIMIZE=1`, builds and runs `src/crosscheck.cpp` with `-std=c++17 -O2 -Wall -Wextra -Werror`, runs Theorems 1–4, literature audit, figure generation, `39/39` adversarial tamper/negative/truncation/null/manifest tests, Markdown/math/leak hygiene check with `PYC_COUNT=0 LEAK_HITS=0 MD_ERRS=0`, and verifies `manifest.json`).
