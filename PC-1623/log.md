# Research and Verification Log — PC-1623

All timestamps in UTC+8 (2026-12-20).

## 00:33 — Literature Audit and Repository Status Check
- Audited Physics Commons repository issue tracker for existing PC-1623 / Lieb–Thirring submissions: confirmed PC-1623 remains open with no accepted resolution.
- Downloaded and read primary TeX sources:
  - Read & Schulz (`arXiv:2609.10478`, Sept. 2026): proved sharp 1D $\gamma=1$ constant $L_{1,1} = \frac{4}{3\sqrt{3}\pi}$ via cumulative-mass matrix flux $F_q = \frac{1}{4}\sum |Q_{ij}|^2 q((\lambda_i+\lambda_j)/2)$ and lifted via operator-valued Laptev–Weidl to $L_{1,d} \le \frac{2}{\sqrt{3}} L_{1,d}^{\mathrm{cl}}$ ($\approx 1.1547005 \, L_{1,d}^{\mathrm{cl}}$).
  - Baur (`arXiv:2611.21347`, Nov. 2026): confirmed in Section 1 that $L_{\gamma,2}$ remains open for $\gamma \in (0, 1]$, including $\gamma = 1$.
  - Frank, Gontier, & Lewin (`arXiv:2002.04964`, `arXiv:2010.02981`, `arXiv:2109.05984`): proved $L_{\gamma, d}^{(2N)} > L_{\gamma, d}^{(N)}$ for $\gamma > \max(0, 2 - d/2)$ via two-soliton attraction, identifying $\gamma = 1$ as the exact critical threshold in $d = 2$.
  - Frank, Hundertmark, Jex, & Nam (`arXiv:1808.09017`), Seiringer & Solovej (`arXiv:2303.04504`), and Corso & Garrigue (`arXiv:2610.30887`).

## 00:36 — Prong 2 Diagnostics: Linearized Spectrum, Periodic Lattices, and Finite-$N$ Optimization
- Computed the 2D Townes soliton $Q(r)$ and radial P1 finite-element spectrum of $-\Delta - c Q^2$ for $c \in \{1, 2, 3\}$ and $m \in \{0, 1, 2\}$:
  - Confirmed $-\Delta - Q^2$ has only a single negative eigenvalue ($E_1 = -1$ in $m = 0$; lowest eigenvalues in $m = 1, 2$ are strictly positive).
  - Confirmed $-\Delta - 2 Q^2$ acquires a negative $m = 1$ eigenvalue ($E_{1,1} \approx -0.0235 < 0$).
- Derived the exact second-variation formula for $\gamma_\varepsilon = |u_1\rangle\langle u_1| + \varepsilon |u_2\rangle\langle u_2|$: $\mathcal{E}(\gamma_\varepsilon) = \varepsilon \langle u_2, (-\Delta - Q^2) u_2 \rangle - K_2^{(1)} \varepsilon^2 \int |u_2|^4$.
- Derived the exact two-soliton identity (4.1) for symmetrically orthonormalized Townes solitons separated by $R > 0$; proved that at $(d=2, \gamma=1)$ the Pauli overlap repulsion term $\frac{2s}{M}\int Q_+^3 Q_- \sim \frac{2\pi^3 \kappa^4}{M^2} e^{-2R}$ strictly dominates the density overlap attraction $\frac{1}{M}\int Q_+^2 Q_-^2 = O(R^{-1/2} e^{-2R})$ as $R \to \infty$.
- Ran GPU plane-wave SCF tests for 2D triangular and square periodic lattices at $\gamma = 1$. Detected and corrected aliasing artifacts on coarse grids via exact zero-padded $2N_{\text{grid}} \times 2N_{\text{grid}}$ unaliased convolutions: confirmed the triangular lattice stays strictly below $L_{1,2}^{(1)}$ and converges monotonically from below ($1.054288$ at $I=15$, $1.073577$ at $I=25$, $1.073958$ at $I=35$ vs. $L_{1,2}^{(1)}/L_{1,2}^{\mathrm{cl}} = 1.0739665$).
- Ran exact Gauss–Hermite finite-$N$ optimization on $\mathbb{R}^2$: confirmed $N = 2$ stays strictly above $K_2^{(1)}$ ($5.8708 > 5.850448$).

## 00:43 — Discovery of Theorem 2 (2D Coulomb-Matrix / Menger-Curvature Identity)
- Constructed the genuinely 2D matrix Coulomb vector field $\mathbf{A}(x) = \frac{1}{2\pi}\int \frac{x-y}{|x-y|^2} U(y) U(y)^* \, dy$ solving $\nabla \cdot \mathbf{A} = U U^*$ and proved the exact Bogomol'nyi-type identity (3.2) with non-Abelian Melnikov–Menger curvature functional $I[\gamma]$.
- Proved exact zero-residual saturation ($\partial_\mu U + 4\pi A_\mu U \equiv 0$, $K_2 = 2\pi = K_2^{\mathrm{cl}}$) on both the 2D homogeneous Fermi sea and the 2D Liouville/Cauchy soliton $(1 + |x|^2)^{-1}$, and exact Frullani value $4\ln(4/3) \approx 1.150728 < 2/\sqrt{3}$ on the 2D Gaussian.
- Tested the radial $N = 1$ supremum of $8\pi I / \int \rho^2$ via Euler–Lagrange ODE integration ($\approx 1.1644$, slightly above $2/\sqrt{3} \approx 1.1547$) and GPU optimization for $N = 1, 2, 3, 4$ (observed monotonic decrease in $N$ toward $1$).

## 00:52 — Breakthrough Proof of Theorem 1 (Sharp Operator-Valued 2D Radial Lieb–Thirring Inequality)
- Formulated the 2D radial kinetic problem in area coordinates $y = r^2 / 2$ for Hilbert-space-valued orthonormal families $\Phi_1, \dots, \Phi_N \in H^1((0, \infty); \mathcal{H})$ with cumulative mass matrix $A(y) = \int_0^y P(t) \, dt$.
- Discovered that the scalar flux $F_q(y) = \mathrm{Tr}(q(A(y)) P(y))$ yields an exact quadratic divided-difference sum $\sum_{i,j} |P_{ij}|^2 q[\lambda_i, \lambda_j]$ (strictly nonnegative for all $P \ge 0$, avoiding any cubic sign obstruction) and an exact total derivative $-\frac{1}{2y} \frac{d}{dy}\mathrm{Tr}(H(A(y)))$.
- Evaluated the Townes flux $q_Q(m_Q(r^2/2)) = -r Q'(r) / Q(r)$ and proved analytically (Lemma 1) via the Lyapunov energy identity $E(r) = \int_r^\infty \frac{(Q')^2}{t} dt > 0$ that $q_Q'(m) - c_* = \frac{4 c_*}{Q^4} E(r) > 0$ everywhere on $[0, 1)$.
- Applied Cauchy–Schwarz + Daleckii–Krein + Hoffmann–Wielandt to decouple arbitrary $N$ and arbitrary $\mathcal{H}$ with zero loss into $N$ independent 1D functionals $\int_0^\infty ((u_k')^2 - \frac{W(u_k)}{2 y^2}) \, dy$.
- Proved the exact algebraic identity $A'(y) + (q_Q' - c_*) m_Q'' = -q_Q^2 / (2 y^2)$ (Lemma 2), yielding the exact Hamilton–Jacobi calibration $S(u) - \frac{1}{4}(S'(u))^2 = \frac{1}{2} W(u)$ and proving global nonnegativity for all $\alpha \in (0, 1)$ with smooth bounded $q_\alpha(s) = q_Q(\alpha s)$, then letting $\alpha \uparrow 1$.
- Verified every step numerically across 7 random complex vector-valued families $(N, \dim\mathcal{H}) \in \{(1,1),(2,1),(3,1),(5,1),(2,3),(4,3),(3,4)\}$ (after catching and correcting an initial midpoint-quadrature offset at $y = 0$ in the test harness).
- Checked extension to $m \neq 0$ with $Q_m$: caught sign error in the integration by parts of $\frac{m^2}{r^2} Q_m Q_m'$, confirming that $q_Q' > c_*$ is specific to $m = 0$, while Corollary 1.3 still proves $K_2^{(m)} > K_2^{(1)}$ strictly for all $m \neq 0$!
- Proved Corollary 1.2 (full-spectrum sharp bound for all radial potentials with $\|V_-\|_{L^1(\mathbb{R}^2)} \le 4\pi$) via exact Birman–Schwinger trace $\mathrm{Tr}(K_m) = \frac{\|V_-\|_{L^1}}{4\pi|m|} \le \frac{1}{|m|}$ and strict rank $> 1$ inequality $\|K_m\|_{\mathrm{op}} < \mathrm{Tr}(K_m)$.

## 01:02 — Outward-Rounded Interval Certification and Fresh-Copy Verification
- Built outward-rounded 35-digit `mpmath.iv` Taylor ODE certifier (order-36 origin Banach contraction + order-14 Picard–Lindelöf interval stepper + elementary maximum-principle tail enclosure on $w = \sqrt{r} Q$).
- Certified $Q(0) \in [2.206200864650, 2.206200864656]$, $\|Q\|_2^2 \in [11.7008963262, 11.7008967228] < 4\pi$, $K_2^{(1)} \in [5.8504481631, 5.8504483614]$, $L_{1,2}^{(1)} \in [0.042731767645, 0.042731769094]$, $L_{1,2}^{(1)} / L_{1,2}^{\mathrm{cl}} \in [1.0739664584, 1.0739664949]$, and $N_-(-\Delta - Q^2) = 1$ (single Sturm zero in $m = 0$ with $r v'(r) \le -0.79528 < 0$ for all $r \ge 9.0$).
- Wrote complete manuscript `submission/solution.md` and standalone verifier `submission/verify.py` (including 4 negative/falsification controls).
- Executed fresh-copy verification in an isolated directory with `python3 -B -I verify.py`: all checks and all 4 negative controls passed in 19.94s (`VERDICT_JSON` status `"PASS"`), saved to `check_output.txt`.

## 2026-12-21 — Revision 1 Addressing Official Expert Review (#4051)
- **Review Point 1 (Corollary 1.3 scalar-density factor):**
  - Corrected Corollary 1.3(b) in `submission/solution.md` to include the exact angular factor $\frac{2\pi}{\int_{\mathbb{S}^1} |\chi(\theta)|^4 \, d\theta}$ (which reduces to $K_2^{(1)}$ iff $|\chi| = 1$ a.e. on $\mathbb{S}^1$).
  - Reproduced the referee's normalized example $f(r) = \pi^{-1/2} r e^{-r^2/2}$, $\chi(\theta) = 5^{-1/2}(1 + 2\cos\theta + 2\cos 2\theta)$ both analytically in `submission/solution.md` and symbolically (SymPy) in `submission/verify.py` Check 7, confirming $\int |\chi|^2 = 2\pi$, $\int |\chi|^4 = 34\pi/5$, radial kinetic ratio $20\pi/17 \approx 3.695991 < K_2^{(1)}$, and validity of the corrected bound $\frac{5}{17} K_2^{(1)} \approx 1.720720 < 20\pi/17$.
- **Review Point 2 (Uniform positive gap $K_2^{(m)} > K_2^{(1)}$ in every fixed $m \neq 0$ sector):**
  - Proved in Corollary 1.3(c) that scaling the flux $q \mapsto \tau q$ ($\tau > 1$) in (2.17), using convexity of $H_Q$ ($H_\alpha(s) \le C_H s$ with $C_H = H_Q(1) = \frac{1}{M}\int_{\mathbb{R}^2} |x|^2 |\nabla Q|^2 \, dx < \infty$), and absorbing the excess term into the centrifugal energy $T_{\mathrm{cent}} = \frac{m^2}{2}\int_0^\infty \frac{\mathrm{Tr}(A(y))}{y^2} \, dy$ yields the uniform lower bound $K_2^{(m)} \ge \tau_m K_2^{(1)} > K_2^{(1)}$ across all $N \ge 1$ and all finite orthonormal families in $H^1_m(\mathbb{R}^2)$, where $\tau_m = \frac{1 + \sqrt{1 + 4 m^2 / C_H}}{2}$.
  - Extended the outward-rounded `mpmath.iv` ODE certifier (Theorem 4) to certify $C_H \in [1.59375058, 1.59375302]$, $\tau_1 \in [1.43672290, 1.43672342]$, and $\tau_2 \in [2.16126433, 2.16126549]$, and tested random orthonormal families ($N = 1, 2, 3$) in sectors $m = 1, 2$ in `submission/verify.py` Check 7.
- **Review Point 3 (Rigorous overlap estimates in Steps 2 and 4 of Theorem 3(a)):**
  - Replaced Steps 2 and 4 of the proof of Theorem 3(a) (equation (4.2)) with a global decomposition $Q(x) = \kappa K_0(|x|) + \eta(x)$ (proving $|\eta(x)| \le C |x|^{-3/2} e^{-|x|}$ for $|x| \ge 1$ and $|\eta| \le C_1 K_0$ on $\mathbb{R}^2 \setminus \{0\}$) combined with **exact global 2D elliptic coordinates** $(x_1, x_2) \mapsto (\xi, \zeta)$ covering all of $\mathbb{R}^2$ (including $|x_2| \gg R$ with zero transverse approximation). This proves $M s(R) = \pi\kappa^2 \sqrt{\frac{\pi}{2}} R^{1/2} e^{-R}(1 + O(R^{-1}\log R))$ and $J_{22}(R) \le 2\pi C_Q^2 K_0(2R) = O(R^{-1/2} e^{-2R})$ rigorously, while reproducing the referee's $B(0, R/4) \cup B(R e_1, R/4)$ diagnostic in `submission/verify.py` Check 6.
- **Clean Isolated Verification:** Added single-thread BLAS defaults at the top of `submission/verify.py` and re-ran in a fresh isolated directory under `python3 -u -B -I -W error verify.py`; captured verbatim output to both `submission/check_output.txt` and `check_output.txt`.
