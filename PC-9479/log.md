# Work Log — Physics Commons PC-9479

## 1. Problem Lookup & Prior-Submission Check
- Inspected official Founding Collection record for `PC-009479` ("Quantitative Active Model B+ coefficients for continuum active Brownian particles", `difficulty=2`, `importance=2`, `status=partially_resolved`, `verification=expert`).
- Verified zero competing GitHub issues or accepted contributions for `PC-9479` / `PC-009479`.

## 2. Primary-Source Literature Audit
Downloaded and read the actual LaTeX sources of all four primary arXiv sources plus two settled sources:
- `arXiv:2610.01672` (Kuroda & Speck, Oct 2026): Uses Bialké–Löwen–Speck (BLS) static/homogeneous/$\phi_2$-averaged closure + RG slow-invariant-manifold reduction. Explicitly leaves open the validity of the quasi-stationary pair-distribution closure and independent quantitative comparison with particle simulations.
- `arXiv:2608.11184` (Pinto-Goldberg & Soto, Aug 2026): High-Pe hard-disk Enskog kinetic theory + Chapman–Enskog expansion; requires ad hoc cubic $\chi_{\text{eff}}(\rho)$ and yields negative $\kappa < 0$.
- `arXiv:2411.03783` (Roy & Yoshinaga, PRE / arXiv 2026): Data-driven sparse regression of hydrodynamic PDEs for Vicsek and WCA ABPs; observes strong dependence of inferred PDE coefficients on spatial cutoff $k_{\max}$ and time window $\tau_w$.
- `arXiv:2401.02252` (Bebon, Robinson & Speck, 2024): Poses the open challenge of a universally agreed microscopic recipe for AMB+ coefficients.
- `arXiv:2310.16691` (Kalz, Sharma & Metzler, J. Phys. A 2024): Dilute chiral hard disks via Bruna–Chapman 1-body PDE + naive adiabatic elimination at weak activity.
- `arXiv:1909.03369` (Bickmann & Wittkowski, PRR 2020): Static homogeneous $g(r,\theta_1,\theta_2)$ + naive QSA; notably includes $A(0,1,-1)$ alongside $A(0,1,0)$.

## 3. Algebraic Audits & Exact Bruna–Chapman Slow-Manifold Derivation
- Audited `arXiv:2310.16691` (Kalz et al.) using an exact 2D non-symmetric test-field basis solver (`residual ~ 9e-16`):
  - Caught index swap in projecting $6\phi p\nabla_\beta\rho$ onto polarization ($6\phi\sigma_\beta\nabla_\alpha\rho$ instead of $6\phi\sigma_\alpha\nabla_\beta\rho$).
  - Caught naive adiabatic elimination ($\partial_t\boldsymbol{\sigma}=0$) dropping $-\partial_{t_2}\mathbf{P}^{(1)}$, which created spurious $k_0 = -D_a D_t/D_r$ (must cancel identically to $0$ at $O(D_a D_t)$) and flipped $\lambda_0$ from $-3\phi D_a D_t/D_r$ to $+\phi D_a D_t/D_r$.
  - Caught dropped antisymmetric part of $(\mathbf{W}_1^{-1})^2$ in chiral case, which actually yields a nonzero odd term $\zeta_\perp\{\nabla^2\rho,\rho\}$ with $\zeta_\perp = +\frac{16 w}{(1+w^2)^2}\phi\frac{D_a D_t}{D_r}$ (verified numerically to $9\times 10^{-5}$ relative FD accuracy).
  - Derived complete slow-manifold Bruna–Chapman AMB+ formulas for arbitrary $D_a/D_t$: $\kappa_0 = \frac{7}{8}D_a^2/D_r$, $\kappa_1 = \phi\frac{D_a}{D_r}(6D_t - 7D_a)$, $\lambda_0 = \phi\frac{D_a}{D_r}(\frac{1}{2}D_a - 3D_t)$, $\zeta_0 = -\phi\frac{D_a}{D_r}(\frac{5}{2}D_a + 8D_t)$.
- Audited `arXiv:2610.01672` (Kuroda & Speck): Proved via exact particle-exchange symmetry $\Psi_2(1,2) = \Psi_2(2,1)$ that $\mathbf{J}_{\text{int}} = -\nabla\cdot\boldsymbol{\Pi}^{\text{IK}}$ has identically zero $O(\nabla^0)$ drag term $-\gamma\rho\mathbf{p}$; equivalently $H_{1,0} + H_{0,1} = 0$ (verified to $<10^{-13}$) and $A(0,1,0)+A(0,1,-1) = 0$.
- Audited `arXiv:2608.11184` (Pinto-Goldberg & Soto): Found explicit omission of $\partial_{t_2} f^{(1)}$ at $O(\varepsilon^3)$ and a sign flip in $f^{(2)}$ (`-A1` instead of `+A1`).

## 4. Exact Closure-Free $O(\rho^2)$ Two-Body Smoluchowski Theory & Discovery of 2D IR-Log Dichotomy
- Formulated the exact closed $O(\rho^2)$ connected pair-correlation PDE in particle-wavevector Fourier space with Schur-complement slow-manifold projection.
- Verified exact $O(U^1)$ Vlasov coefficients ($D_1^{(1)}=\mu\hat{U}_0$, $\kappa_1^{(1)} = \frac{D_a}{D_r}\mu\hat{U}_0 - \mu\hat{U}_2$, $\lambda_0^{(1)} = -\frac{1}{2}\mu\hat{U}_2$, $\zeta_0^{(1)} = -\frac{D_a}{D_r}\mu\hat{U}_0 + \mu\hat{U}_2$) and mobility-invariant TRS measure $\mathcal{I}_{\text{TRS}} = 2\lambda+\zeta = \mathcal{A}-2\mathcal{B}$.
- Initial unconstrained $O(U^2)$ numerical run revealed a massive IR divergence in $\kappa_1, \mathcal{A}_0, \mathcal{B}_0, \lambda_0$ even at $v_0=0$ while $\zeta_0 = \mathcal{A}_0 - \kappa_1$ remained finite!
- Investigated the $q \to 0$ asymptotics analytically and in the exact time-dependent passive 2-body Smoluchowski solution ($t \sim (D_t k^2)^{-1}$): proved Theorem 1 (exact 2D IR-logarithmic Wilsonian RG running $\Lambda\partial_\Lambda\kappa_1^{(2)} = +(\mu\hat{U}_0)^2/(8\pi D_0)$, $\Lambda\partial_\Lambda\lambda_0^{(2)} = +3(\mu\hat{U}_0)^2/(16\pi D_0)$, $\Lambda\partial_\Lambda\zeta_0^{(2)} \equiv 0$; also checked quasistatic $z=0$ where the log kernel becomes $-c K^4 \ln(1/\Lambda)$, still strictly curl-free).
- Verified Theorem 1 numerically via Wilsonian cutoff $\Lambda \in \{0.1, 0.03, 0.01\}$ across $\mathrm{Pe}_r \in \{0, 0.5, 1.0, 2.0\}$: measured slopes matched exact formula within $\sim 0.5\%$, while $\partial\zeta_0/\partial\ln(1/\Lambda) \approx 0$.
- Discovered and proved analytically Theorem 2: at $v_0=0$, superadiabatic pair correlations exactly cancel the static unit-mobility curl $\zeta_0^{(2),\text{static}}$ for *every* smooth radial potential via $\int_0^\infty [2s^2 u' u'' + 2s(u')^2]\,ds = [s^2(u')^2]_0^\infty \equiv 0$ (verified numerically on Gaussian, Yukawa2, Quartic, and Bimodal potentials).
- Computed exact direct-curl comparison across $\mathrm{Pe}_r \in \{0, 0.5, 1, 1.5, 2, 3, 4, 6\}$ comparing `EXACT_2BODY` vs `STATIC_EXSYM_RG`, `BLS_RG (2610.01672)`, `STATIC_AD`, and `BLS_AD`: discovered complete sign reversal of `BLS_RG` for $\mathrm{Pe}_r \ge 2$ (`+20.12` vs exact `-19.94` at $\mathrm{Pe}_r=6$), persistent $24\text{--}32\%$ superadiabatic error of `STATIC_EXSYM_RG` at $\mathrm{Pe}_r=3\text{--}6$, and exact curl-freeness of $-\partial_{t_2}\mathbf{p}^{(1)}$ when Newton's third law holds (`ST+RG == ST+AD`).

## 5. Exact Mathieu Convergence Boundary & Independent Microscopic BD Verification
- Computed exact 1D Mathieu exceptional point via characteristic-polynomial bisection: $k_{\text{EP}}\ell_p = 0.7343843069\dots$, $\Lambda_{\text{EP}}/D_r = -0.5223494461\dots$, with 4th-order error $<1\%$ for $k\ell_p \le 0.38$ and $19.2\%$ at $k\ell_p = 0.70$.
- Built 16-core OpenMP C++17 cell-linked-list 2D overdamped Brownian dynamics simulator:
  - First run of `measure_D` exhibited upward Jensen bias from fitting $\ln A(t)$ per noisy trajectory; fixed by ensemble-averaging $\langle A(t)\rangle$ first with jackknife SE, bringing all 5 Gaussian soft-core diffusivity points into $0.28\sigma\text{--}1.6\sigma$ agreement with exact theory (including $+\kappa_0 k^2$).
  - Direct 2D curl probe at passive $v_0=0$ confirmed exact superadiabatic cancellation ($\zeta_{\text{BD}} = +0.963 \pm 0.189$ vs exact $+0.9425$ at $U_0=0.30$; $+1.722 \pm 0.465$ vs exact $+1.5708$ at $U_0=0.50$).
  - Upgraded active 2D curl probe with exact Common-Random-Numbers ($U_0=0$) twin control variate, reducing SE by $25\text{--}60\times$; all active points ($\mathrm{Pe}_r = 1.0, 1.5, 2.0, 3.0$) agreed with exact theory within $0.22\sigma\text{--}0.82\sigma$.
  - Ran homogeneous virial breakdown sweeps for both strong Gaussian disks ($U_0=2, \mathrm{Pe}_r=4$: $23\%$ three-body drop in $\gamma_{\text{eff}}$ by $\varphi=0.157$) and WCA hard-core disks ($\beta\epsilon=1$, $\mathrm{Pe}_r \in \{2, 6, 15\}$: confirmed stability $P_{\text{tot}}/(\rho_0 D_0) = 0.637$ at $\varphi=0.40, \mathrm{Pe}_r=15$ and nonlinear virial upturn near $\varphi \approx 0.20\text{--}0.30$ at $\mathrm{Pe}_r=2$).

## 6. Isolated Standalone Verification
- Wrote stdlib-only Python 3 verifier `submission/verify.py` covering all 8 verification suites (including a self-contained pure-Python BD sanity check) and executed it in an isolated temporary directory via `python3 -B -I -W error verify.py`.
- Result: `ALL 8 VERIFICATION SUITES PASSED WITH ZERO VIOLATIONS.` (exit code 0, zero warnings, saved to `submission/check_output.txt`).

## 7. Red-Team Audit Polish
- Corrected author list of Reference 1 (`arXiv:2401.02252`) to R. Bebon, J. F. Robinson, and T. Speck across `solution.md`, `README.md`, and `log.md`.
- Fixed the overall curl-denominator sign in `submission/verify.py` Suite 5 (`denom = +6.0 * eps**4`, matching Suite 6's `denom_curl = +6i * eps**4`) so Gaussian static `zeta0_static = -0.391262` matches Theorem 2's $-\pi/8 = -0.392699$ to $0.37\%$, with an explicit $<1\%$ assertion added.
- Replaced unpinned branch URL placeholders in `ISSUE_DRAFT.md` with pending pinned-commit placeholders and re-ran `python3 -B -I -W error verify.py` in a fresh isolated directory into `submission/check_output.txt`.
