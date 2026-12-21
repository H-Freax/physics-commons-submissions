# Research and Verification Log — PC-3115

## Objective
Establish rigorous, fully explicit, interval-certified sublinear sharp semiclassical bounds $R_\sigma(\Lambda; \Omega) \le L_{\sigma, d}^{\mathrm{cl}} |\Omega| \Lambda^{\sigma + d/2}$ ($\sigma < 1$) for Dirichlet Laplacian Riesz means (Physics Commons PC-3115).

---

## Timeline (UTC)

### 2026-12-19 17:26 — Problem Intake & Literature Baseline
- Loaded PC-3115 metadata from `problems/index.json` (`PC-003115`, status `partially_resolved`, verification tier `V6`, `has_checker: false`).
- Reviewed the baseline literature on sharp semiclassical Riesz-mean bounds: Berezin (1972), Li–Yau (1983), Laptev (1997), Geisinger–Laptev–Weidl (2011), Frank–Larson (2020, `arXiv:1901.09771`), Filonov–Levitin–Polterovich–Sher (2023, `arXiv:2203.07696`), and Frank–Larson (2024/2025, `arXiv:2410.04769`).
- Identified two concrete quantitative gaps:
  1. Frank–Larson (2024/2025) proves the existence of a convex-domain threshold $\gamma_d < 1$ non-constructively, building on a two-term Weyl remainder exponent $-1/11$ (`arXiv:1901.09771`).
  2. No certified explicit sublinear exponents $\sigma_*(d) < 1$ for general bounded convex domains or certified universal low-to-moderate energy thresholds for arbitrary non-convex bounded open sets were available.

### 2026-12-19 17:30–17:55 — Analytical Derivations (Four Pillars + Prong 2)
- **Pillar 1 (Directional-Width Berezin at $\gamma = 1$):** Derived the 1D Fourier-space Lipschitz estimate $|\partial_{\xi_1}\sqrt{g(\xi)}| \le \sqrt{\operatorname{Var}_\Omega(x_1)}$, combined with the exact log-concave variance bound $\operatorname{Var}(p) \le w^2/12$ (via truncated exponential extreme points $q_\alpha$ and the exact power-series proof of $(3-u^2)\sinh^2 u < 3u^2$) and Steinhagen's theorem ($w(\Omega) \le \kappa_d r_{\mathrm{in}}(\Omega)$). Derived the exact 1D variational deficit polynomial $D(y, a) \ge y/18$ for $y \ge 1/2$ across both full and partial regimes.
- **Pillar 2 (Direct Half-Space Two-Term Weyl Law at $\gamma = 1$):** Eliminated Lipschitz-graph coordinate distortion by comparing localized balls $B_\rho(u)$ directly with supporting half-spaces $H_p^+$ (upper bound) and shifted inner half-spaces $H_p^{+, \Delta}$ (lower bound):
  - In $d = 2$, turning-angle averaging ($\int \Delta\theta = 4\pi\ell$) and Sonine's energy bound for $\sqrt{t}|J_2(t)|$ yield remainder exponent **$-1/3$** (a $3.67\times$ exponent improvement over $-1/11$).
  - In $d \ge 3$, the $R$-rolling inner envelope $\Omega^{(R)} = \Omega_R + \overline{B_R}$ and spherical-cap sagitta $\Delta = R - \sqrt{R^2 - \rho^2}$ yield remainder exponent **$-1/4$** ($2.75\times$ exponent improvement over $-1/11$).
  - Derived the exact cancellation $s^{d-2} s^{-2(d/2-1)} \equiv 1$ in the layer-cake surface constant $K_{\mathrm{surf}}(d)$.
- **Pillar 3 (Explicit Dyadic-Cube One-Term Bound at $\gamma = 0$):** Derived explicit constants $(a_0(d), b_0(d))$ for $|f^{(0)}(\mu)| \le (a_0 + b_0\ln_+(r\sqrt{\mu})) P \mu^{(d-1)/2}$ via Whitney dyadic-cube Dirichlet–Neumann bracketing and the sharp mixed-volume outer Steiner bound $|(\Omega + B_\rho)\setminus\Omega| \le \frac{2^d-1}{d}\rho P$ ($\frac{3}{2}\rho P$ in $d = 2$).
- **Pillar 4 (Riesz Log-Convexity + Laptev Extrapolation + Lifting):** Combined Pillars 1–3 via Riesz log-convexity on $[X_0, \infty)$ and Laptev extrapolation on $(\pi/2, X_0)$ (using Hersch–Protter $\lambda_1 \ge \pi^2/(4r^2)$ for $(0, \pi/2]$). Deduced Laptev-lifting corollaries for convex prisms $\Omega_{\mathrm{conv}} \times (0, L)$ (below $1/2$) and arbitrary non-convex products $\Omega_{\mathrm{conv}} \times U$.
- **Prong 2 (General Open Sets):** Derived exact unimodality of $E \mapsto k(E - \bar{\lambda})_+^\sigma / (L_{\sigma,d}^{\mathrm{cl}} E^{\sigma+d/2})$ with peak $E_{\mathrm{peak}} = (1 + 2\sigma/d)\bar{\lambda}$ to certify universal energy thresholds $E_{\mathrm{cert}}(\sigma, d)$ for all bounded open sets from Faber–Krahn, Krahn–Szegő, and Berezin–Li–Yau alone.

### 2026-12-19 17:55–18:00 — Outward-Rounded Interval Verifier (`submission/verify.py`)
- Implemented the 1,202-line standalone outward-rounded 40-digit `mpmath.iv` verifier (`submission/verify.py`) covering:
  - Power-series Bessel enclosures with certified geometric tail bounds and exact first-zero bracketing $j_{d/2-1,1}$;
  - Sonine energy bounds and interval quadrature for $I_0(d), I_1(d), C_{J,2}, K_{\mathrm{surf}}(d)$;
  - Centered-form interval positivity checks for $Q(a)$, $R(a)$, and $D_{\mathrm{part}}(y, a) - y/18$;
  - Full certification of $\sigma_*(d) = 1 - \varepsilon_*(d)$ for $d = 2, 3, 4, 5, 6$ plus 10x-gap falsification controls;
  - Exact unimodal certification of Prong 2 thresholds in $d = 2, 3, 4$;
  - Exact-spectrum Pillar 1 validations (unit square, unit disk, unit 3D cube), unequal disjoint disks stress test, and flat-spectrum Landau falsification check.

### 2026-12-19 18:22 — Independent Isolated Re-Verification (`check_output.txt`)
- Copied `submission/verify.py` into a fresh isolated scratch directory and ran `python3 -B -I verify.py` with `mpmath 1.3.0`.
- All four certification and control suites **PASSED** in **11.44 s**, producing `VERDICT_JSON` with `"status": "PASS"` and `"negative_controls_passed": true`.
- Verified key certified outputs:
  - $d = 2$: $\sigma_*(2) = 1 - 3.0 \times 10^{-8}$, $\mathcal{R}(X_0) = 0.8604 < 1$, $1 - f_1^D(1-\delta_{\min}) \ge 1.243 \times 10^{-9} > 0$.
  - $d = 3$: $\sigma_*(3) = 1 - 1.3 \times 10^{-10}$, $\mathcal{R}(X_0) = 0.8792 < 1$, $1 - f_1^D(1-\delta_{\min}) \ge 1.032 \times 10^{-11} > 0$.
  - $d = 4$: $\sigma_*(4) = 1 - 3.2 \times 10^{-11}$, $\mathcal{R}(X_0) = 0.8886 < 1$, $1 - f_1^D(1-\delta_{\min}) \ge 1.436 \times 10^{-12} > 0$.
  - $d = 5$: $\sigma_*(5) = 1 - 7.0 \times 10^{-12}$, $\mathcal{R}(X_0) = 0.9018 < 1$, $1 - f_1^D(1-\delta_{\min}) \ge 2.939 \times 10^{-13} > 0$.
  - $d = 6$: $\sigma_*(6) = 1 - 1.7 \times 10^{-12}$, $\mathcal{R}(X_0) = 0.9188 < 1$, $1 - f_1^D(1-\delta_{\min}) \ge 1.396 \times 10^{-13} > 0$.
  - General open sets ($\sigma = 0.99$): $E \le 71.85$ ($d=2$), $E \le 63.23$ ($d=3$), $E \le 66.63$ ($d=4$).

### 2026-12-19 18:24–18:30 — Manuscript, Documentation, and Audit
- Cross-checked all algebraic identities (including exact symbolic verification of $D_{\mathrm{full}}$, $D_{\mathrm{part}}$, $Q(a)$, $R(a)$, the Beta-function ratio $(d+2)/36$, the exact vs. conservative Laptev factors $\sigma^\sigma f_1^D$ and $f_1^D$, and $\lambda_{1,\mathrm{FK}} + \lambda_{2,\mathrm{KS}} > S_{2,\mathrm{LY}}$ in $d = 2, 3, 4$).
- Verified all bibliographic metadata (titles, years, arXiv IDs, DOIs) against live sources.
- Completed `submission/solution.md`, `README.md`, `log.md`, and `ISSUE_DRAFT.md`, and ran privacy/hygiene scans confirming zero local paths, credentials, emails, or cache artifacts.

### 2026-12-21 — Revision 1 (addressing #4055 review Points 1–3)
- **Point 1 (Complete localized trace derivation in Theorem 2):** Replaced the variable-shift collar estimate (4.5) with the exact unshifted IMS identity + 3-line heat-kernel spectral-diagonal bound $e_\Omega(\Lambda; x, x) \le C_{\mathrm{diag}}(d)\Lambda^{d/2}$ ($C_{\mathrm{diag}}(d) = (e/(2\pi d))^{d/2}$, zero energy shift). Repaired the gradient cost (4.6) using the exact half-space density bound $e_{H^+}(\Lambda; x, x) \le 2 L_{0,d}^{\mathrm{cl}}\Lambda^{d/2}$ and $|\nabla(\psi_u\zeta_\delta)|^2 \le 2|\nabla\psi_u|^2 + 2\psi_u^2|\nabla\zeta_\delta|^2$, yielding exact cross-term cancellation over all $u \in \mathbb{R}^d$ and $\operatorname{IMS}_{\mathrm{lo}} = L_{0,d}^{\mathrm{cl}}(\frac{3\pi^2}{8 c_b} + j^2 c_b)\frac{h}{\rho}$. Derived the weighted half-space integral for every $u \in \mathcal{U}_{\mathrm{good}}$ via the pointwise discrepancy $D(x)$, exact $\int_{-\rho}^{b+\rho} W_\rho(y_d - t_u)\,dt_u = 1$, and $|J(p, t_u) - 1|$ against $|\Phi_d|$ (handling sign oscillations rigorously), and proved the bad-patch layer-cake bound via nested convex perimeter monotonicity over exact $|\mathcal{U}_{\mathrm{bad}}|/(\rho P)$.
- **Point 2 (Fixed $J_{1/2}$ enclosure and valid all-energy monotonicity in Sections 6.2–6.3):** Fixed `iv_besselj_interval` for $\nu = 1/2$ using the exact closed-form identity $J_{1/2}(t) = \sqrt{2t/\pi}\,\frac{\sin t}{t}$ (raising certified $K_{\mathrm{surf}}^{\mathrm{ub}}(3)$ from $5.0175$ to $5.0942$, with an explicit regression assertion verifying the first cell $[0, 1/200]$ contains both endpoints $0$ and $J_{1/2}(\pi/200)$). Replaced the non-monotone $1 - (1 - R/r)^{d-1}$ terms with Bernoulli pure-power bounds and $Y_{\mathrm{triv}}$ ratio envelopes so $x^{\beta(d)}E_{\mathrm{two}}(x)$ is genuinely decreasing and $y^{d+1}E_{\mathrm{two}}(y)$ is genuinely increasing on $[Y_{\mathrm{triv}}, \infty)$; certified deterministic $\delta_{\mathrm{Riesz}}/\Lambda < 1$, $\delta_{\mathrm{bad}}/r < 1$, $d = 4$ $\ln T_b(Y_{\mathrm{triv}}) > 1$, and Pillar 1 strict monotonicity $5 e_d(Y(\pi/2)) < 2$; and used the exact proved Young factor $\sigma^\sigma f_1^D(\sigma, d)$ to re-certify all exponents: $\sigma_*(2) = 1 - 8.0\times 10^{-9}$, $\sigma_*(3) = 1 - 5.0\times 10^{-11}$, $\sigma_*(4) = 1 - 4.0\times 10^{-12}$, $\sigma_*(5) = 1 - 5.5\times 10^{-13}$, $\sigma_*(6) = 1 - 8.0\times 10^{-14}$.
- **Point 3 (Literature accounting):** Accounted for Tang–Wang (`arXiv:2610.13139v1`, Theorem 1.2, 9 Oct 2026) proving strict Dirichlet Pólya ($\sigma = 0$) for all bounded simply connected planar domains (subsuming planar convex domains and planar-base products) and Frank–Larson (`arXiv:2410.04769`, Remark 1.3(b)) clarifying that their proof uses no compactness argument and is effective in principle though without numerical values. Scoped genuinely new results cleanly to explicit numerical certified exponents in $d = 3, 4, 5, 6$ (and their prisms/products), the sharper $-1/3$ ($d=2$) and $-1/4$ ($d \ge 3$) two-term Weyl remainder exponents at $\gamma = 1$, and universal low-energy thresholds for arbitrary non-convex/non-simply-connected open sets in $d = 2, 3, 4$.
- **Fresh isolated verification:** Ran `python3 -B -I -W error verify.py` on a fresh isolated copy (`submission/check_output.txt` and `check_output.txt`): 100% PASS with 0 warnings in `94.90 s`.
