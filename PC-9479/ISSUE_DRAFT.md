Title: [PC-9479] Solution: Exact second-virial Active Model B+ coefficients, 2D IR-logarithmic dichotomy, and sharp validity boundaries for 2D active Brownian disks

### Problem
PC-9479 Quantitative Active Model B+ coefficients for continuum active Brownian particles (https://openrsi.foundation/physics-commons/#commons/p/PC-9479)

### Which open part does this address?
Whole problem (exact closure-free second-virial prediction of AMB+ coefficients, resolution of closure/adiabatic discrepancies across prior derivations, and sharp quantitative validity boundaries in density, persistence, and wavenumber verified against microscopic Brownian dynamics)

### Earlier submissions this builds on
None

### Result
From the exact coupled 1-body and 2-body Smoluchowski hierarchy at second-virial order $O(\rho^2)$ (zero uncontrolled closures), we prove a fundamental 2D dichotomy: eliminating pair correlations into a local deterministic fourth-order scalar PDE fails for the curl-free AMB+ coefficients $(\kappa_1, \lambda_0)$ due to gapless diffusive pair modes, yielding exact Wilsonian RG running $\Lambda\partial_\Lambda\kappa_1^{(2)} = +(\mu\hat{U}_0)^2/(8\pi D_0)$ and $\Lambda\partial_\Lambda\lambda_0^{(2)} = +3(\mu\hat{U}_0)^2/(16\pi D_0)$ (on-shell), whereas the rotational coefficient $\zeta_0$ is strictly IR-finite and cutoff-independent ($\Lambda\partial_\Lambda\zeta_0^{(2)} \equiv 0$). We derive exact $O(U^1)+O(U^2)$ coefficients for arbitrary smooth repulsion and $\mathrm{Pe}_r$ (proving exact passive superadiabatic cancellation $\zeta_0^{(2)}(v_0=0) \equiv 0$ for all smooth potentials) and exact slow-manifold dilute hard-disk AMB+ coefficients for arbitrary $D_a/D_t$ (fixing three errors in arXiv:2310.16691 and identifying Newton's-third-law sign reversal of $\zeta_0^{(2)}$ in arXiv:2610.01672), together with four sharp validity boundaries including the exact Mathieu exceptional-point convergence radius $k_{\text{EP}}\ell_p = 0.7343843069\dots$, verified across 8 independent Python suites and microscopic 2D overdamped Brownian dynamics simulations.

### Claim
partial result

### Checker verdict
no checking program for this problem

### Materials
PENDING_PINNED_COMMIT_URL (replace with `https://github.com/H-Freax/<repo>/tree/<40-char-commit-sha>/PC-9479` once published at a pinned commit)

### AI trajectory
PENDING_PINNED_TRAJECTORY_URL (replace with pinned-commit link to redacted `trace/` once published, if required)

### Sources used
- https://arxiv.org/abs/2401.02252
- https://arxiv.org/abs/2411.03783
- https://arxiv.org/abs/2608.11184
- https://arxiv.org/abs/2610.01672
- https://arxiv.org/abs/1909.03369
- https://arxiv.org/abs/2310.16691

### Tools used
Analytic derivation and independent verification using Gemini (high) via Antigravity, Python 3 (stdlib-only verification suite `submission/verify.py`), and C++17 with OpenMP for large-ensemble microscopic 2D overdamped Brownian dynamics simulations.

### AI models and settings
Gemini (high) via Antigravity

### Harness
Antigravity

### Approximate AI working time
1 h

### Tokens or cost
Not tracked

### Contributors
Yaoyao Qian | Gradient | https://iamfreax.com | H-Freax | solver

### Notes
Claim is conservatively marked `partial result` because our exact closure-free analytical formulas hold rigorously at second-virial order $O(\rho^2)$ (and exact Bruna–Chapman dilute hard-disk limit) and map the sharp breakdown boundaries into the dense many-body MIPS regime ($\varphi \gtrsim 0.2\text{--}0.4$), whereas non-perturbative dense many-body ($O(\rho^3)$ and higher) AMB+ coefficients inside MIPS coexistence remain outside two-body kinetic theory. All 8 verification suites in `submission/verify.py` pass with zero warnings under `python3 -B -I -W error`.

### Confirmation
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent
- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
