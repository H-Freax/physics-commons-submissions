# Work Log: PC-90451 — Exterior Robin Second Eigenvalue at Fixed Perimeter

## 2026-12-19T22:21:43Z — Setup and Literature Audit
- Read `join.txt` and `.github/ISSUE_TEMPLATE/submit-solution.yml`.
- Fetched GitHub issue #3583 (`OpenRSI-Foundation/physics-commons#3583`), confirmed accepted as PC-90451 and still open (no prior solution submissions).
- Fetched proposer's rational disk verifier (`verify_all.py`, commit `ba47daf2c5d6b4db4598e77ec53181f3f98f98ef`) and verified it implements exact rational moment bracketing for $F(x) = x K_0(x)/K_1(x) = -\alpha R - 1$.
- Downloaded LaTeX sources of all three primary arXiv references:
  - Krejčiřík & Lotoreichik (2026), `arXiv:2610.34320v1` (fixed area for convex domains via distance-dependent phase in parallel coordinates).
  - Krejčiřík & Lotoreichik (2023/2024), `arXiv:2307.14286v1` (Calc. Var. PDE 2024, fixed elastic energy for convex domains).
  - Bundrock, Girouard, Grebenkov, Levitin & Polterovich (2025/2026), `arXiv:2511.09490v4` (exterior Steklov Weinstock inequality $\sigma_2(E) P \le 2\pi$).
- Checked arXiv API for newer exterior Robin papers; `2610.34320v1` is the latest.

## 2026-12-19T22:23:00Z — Reformulation, Strong-Coupling Check, and BIE Solver
- Reformulated the fixed-perimeter comparison $\lambda_2^\alpha(E) \le \lambda_2^\alpha(E_R)$ ($\forall \alpha < -1/R$) via the Birman–Schwinger / Helmholtz exterior Dirichlet-to-Neumann (DtN) operator $\Lambda_k$ for $(-\Delta + k^2) u = 0$ in $E$:
  $$\lambda_j^\alpha(E) \le -k^2 \iff \mu_j(k; E) \le -\alpha.$$
  Thus PC-90451 is equivalent to $\mu_2(k; E) \le \mu_2(k; E_R) = k K_0(kR)/K_1(kR) + 1/R$ for all $k > 0$.
- Checked strong-coupling asymptotics ($\alpha \to -\infty$): $\lambda_j^\alpha(E) = -\alpha^2 + |\alpha|\kappa_{\min} + o(|\alpha|)$, while $\lambda_2^\alpha(E_R) = -\alpha^2 + |\alpha|/R + O(1)$. Since $\min \kappa < 1/R$ for every non-circular smooth Jordan curve (by Gauss–Bonnet $\frac{1}{P}\int \kappa\, ds = 1/R$), the inequality holds strictly for every fixed non-disk as $\alpha \to -\infty$ (and near threshold $\alpha \to (-1/R)^-$ by Bundrock et al.'s exterior Weinstock inequality $\sigma_2(E) < 1/R$).
- Checked why Krejčiřík–Lotoreichik (2026) fixed-area proof (`arXiv:2610.34320v1`) does not extend to fixed perimeter ($p = R$): with $p = R$, their angular-phase radial term $+C/(R+t)^3$ is strictly positive while the compensating negative perimeter-excess term $D \propto (p - R)$ vanishes.
- Built a spectrally accurate Kress-quadrature boundary integral equation (BIE) solver (`((1/2)I - K_k') phi = mu S_k phi`) and validated against the exact unit disk to $10^{-15}$–$10^{-11}$ accuracy for $k \in [0.1, 2]$.
- Tested 15 shapes (ellipses up to 10:1, rounded square, constant-width curves, stars $m=2..10$, peanuts, dumbbells, beans, 200 random conformal maps, near-disk perturbations): all satisfied $\mu_2(k; E) < \mu_2(k; E_R)$ with $\mu_2(k; E) - \mu_2(k; E_R)$ decreasing in $k$.

## 2026-12-19T22:28:00Z — Breakthrough: Counterexample Discovery (C-Shaped Cavity / Thin Slit Annulus)
- Tested C-shaped obstacles (thin annular arcs with a small opening gap):
  - `C-shape(rin=0.6, rout=1.0, gap=0.5)` ($R = 1.552$): $\mu_2(1.0; E) - \mu_2(1.0; E_R) = +0.0582 > 0$!
  - `C-shape(rin=0.7, rout=1.0, gap=0.3)` ($R = 1.662$): $\mu_2(1.0; E) - \mu_2(1.0; E_R) = +0.0795 > 0$!
  - `C-shape(rin=0.8, rout=1.0, gap=1.0)` ($R = 1.530$): $\mu_2(1.0; E) - \mu_2(1.0; E_R) = +0.0781 > 0$!
- Identified the exact physical and mathematical mechanism:
  - A thin C-shaped arc near $|x| = 1$ with opening half-angle $\beta > 0$ and half-thickness $\delta \to 0$ has perimeter $P > 4(\pi - \beta)$, so its equal-perimeter disk has radius $R > 2(1 - \beta/\pi) \approx 2$ (double the arc radius!).
  - Cutting $E = \mathbb{R}^2 \setminus \overline{\Omega}$ along the single circular gap arc $\Gamma = \{|x|=1, |\theta| < \beta\}$ separates $E$ into an inner near-unit-disk $D_{\mathrm{in}} \approx B_1$ and an outer near-exterior-unit-disk $D_{\mathrm{out}} \approx E_1$.
  - At $\alpha = -19/20 = -0.95$ (or $\alpha = -1$), the interior unit disk $B_1$ has $\lambda_2^\alpha(B_1) \ge 0$ (only ONE negative eigenvalue!), while the exterior unit disk $E_1$ has $\lambda_1^\alpha(E_1) \approx -0.301$ (for $\alpha = -0.95$) or $-0.354$ (for $\alpha = -1$).
  - Meanwhile, the equal-perimeter exterior disk $E_R$ ($R \approx 2$) has $\lambda_2^\alpha(E_R) \approx -0.365$ (for $\alpha = -0.95$) or $-0.443$ (for $\alpha = -1$), strictly LOWER than $\lambda_1^\alpha(E_1)$!
- Confirmed via high-resolution BIE convergence ($N = 384, 512, 640$) on the exact real-analytic crescent $\Omega_{\delta, \beta}$ with $\delta = 0.15, \beta = 0.1, \alpha = -0.95$: $\mu_2(k_d; E) \approx 1.0146 > 0.9500 = \mu_2(k_d; E_R)$, giving $\lambda_2^\alpha(E) \approx -0.288 > -0.357 = \lambda_2^\alpha(E_R)$.

## 2026-12-19T22:37:00Z — Exact Analytical Lower-Bound Proof & Rational Certification Design
- Constructed the explicit real-analytic ($C^\infty$) bounded simply connected obstacle:
  $$\Omega_{\delta, \beta} = \left\{(r\cos\theta, r\sin\theta) \in \mathbb{R}^2 : r > 0,\; \left(\frac{r-1}{\delta}\right)^2 + \frac{1 + \cos\theta}{1 + \cos\beta} < 1\right\}$$
  with explicit diffeomorphism $(r, \theta) \mapsto \left(\frac{r-1}{\delta}, \frac{\cos(\theta/2)}{\cos(\beta/2)}\right)$ onto the open unit disk.
- Proved exact perimeter lower bound $P > 4(\pi - \beta)$ (hence $R > R_0 = 2(1 - \beta/\pi)$) with $\pm\delta\psi(\theta)$ canceling identically.
- Proved direct elementary lower bound on $\lambda_2^\alpha(E)$ without any PDE black boxes:
  1. Codimension-1 constraint $\ell(u) = \int_{\partial B_{1-\delta}} u \, ds = 0$ on $H^1(E)$.
  2. Split $E \setminus \Gamma = D_{\mathrm{in}} \sqcup D_{\mathrm{out}}$.
  3. On both $D_{\mathrm{in}}$ and $D_{\mathrm{out}}$, transport the boundary trace to $\partial B_{1-\delta}$ and $\partial E_{1+\delta}$ using pure 1D Fundamental Theorem of Calculus + Cauchy–Schwarz + Young's inequality, controlling the tip $|r'_\pm|\,d\theta = dr$ integrals via disjoint angular+radial 1D FTC in the gap region with explicit constants $A_{\mathrm{in}}, B_{\mathrm{in}}, C_{\mathrm{in}}, A_{\mathrm{out}}, B_{\mathrm{out}}, C_{\mathrm{out}}$.
  4. On $B_{1-\delta}$, Fourier expansion + completing the square $\int_0^\rho |u_m' - \frac{|m|}{r} u_m|^2 r \, dr \ge 0$ gives nonnegativity whenever $|\tilde{\alpha}_{\mathrm{in}}|(1-\delta) \le 1$.
  5. On $E_{1+\delta}$, ground-state Picone identity with $\phi(r) = K_0(\kappa_+ r)$ gives $\lambda_1^{\tilde{\alpha}_{\mathrm{out}}}(E_{1+\delta}) \ge -\kappa_+^2$ whenever $\kappa_+ K_1(\kappa_+(1+\delta))/K_0(\kappa_+(1+\delta)) \ge |\tilde{\alpha}_{\mathrm{out}}|$.
  6. Direct 2D shifted trial space $\mathrm{span}\{K_1(k_0(r-R+R_0))\cos\theta, K_1(k_0(r-R+R_0))\sin\theta\}$ on $E_R$ proves $\lambda_2^\alpha(E_R) < -k_0^2$ whenever $F(k_0 R_0) \le -\alpha R_0 - 1$.
- Verified explicit parameters $\alpha = -19/20$, $\beta = 1/20$, $\delta = 10^{-4}$, $\tau = \varepsilon = 1/250$, $\eta = 1/100$, $L_{\mathrm{out}} = L_{\mathrm{in}} = 1/2$ give `inner_cond = 0.9848 < 1`, $\lambda_2^\alpha(E) \ge -0.3306 > -0.3652 > \lambda_2^\alpha(E_R)$ (certified gap $> 0.034$).
- Derived from scratch the exact moment integral $M_n(x) = \int_0^\infty e^{-2xt} t^{n-1/2}(1+t)^{-n-1/2} dt$, its 3-term recurrence, and $F(x) = 2x^2/(2x + 1 - M_1/M_0)$ for pure-rational (`fractions.Fraction`) certification.

## 2026-12-19T22:45:00Z — Pure-Rational Verifier, Complete Proof, and Final Isolation Audit
- Implemented standalone pure-stdlib exact rational verifier `submission/verify.py` (`fractions.Fraction` only; zero floats, zero third-party packages).
- Verified exact rational bounds with conservative outward decimal display (`floor_dec` / `ceil_dec`) on a fresh isolated copy in `/tmp/pc-check-PC-90451` under `python3 -B -I -W error verify.py`, saving verbatim output to `check_output.txt`:
  - Proposer disk benchmarks: 6/6 passed.
  - Counterexample certification (`delta = 1/10000`, `beta = 1/20`, `alpha = -19/20`, `tau = eps = 1/250`, `eta = 1/100`, `L_out = L_in = 1/2`, `psi_hi = 11/1000`, `kappa_+ = 581/1000`, `k_0 = 604/1000`):
    - $R > R_{0,\mathrm{lo}} \ge 1.968169011 > 1.052631579 = -1/\alpha$.
    - Inner nonnegativity condition: $|\tilde{\alpha}_{\mathrm{in}}|(1 - \delta) \le 0.984955101 \le 1$.
    - Outer ground state: $\kappa_+ K_1/K_0 \ge 0.984699488 > 0.984428628 \ge |\tilde{\alpha}_{\mathrm{out}}|$.
    - Lower bound: $\lambda_2^\alpha(E) \ge -0.331103953$.
    - Upper bound: $\lambda_2^\alpha(E_R) < -0.364816000 = -(151/250)^2$.
    - Strict certified gap: $\lambda_2^\alpha(E) - \lambda_2^\alpha(E_R) > 0.033712047$.
  - Negative controls: 6/6 rejected with exact expected diagnostic messages.
- Authored all six deliverables (`README.md`, `log.md`, `submission/solution.md`, `submission/verify.py`, `check_output.txt`, `ISSUE_DRAFT.md`).
