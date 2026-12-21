# PC-9479: Quantitative Active Model B+ Coefficients for 2D Overdamped Active Brownian Particles

## Summary of Result

We provide an exact second-virial ($O(\rho^2)$) microscopic theory and sharp $(\varphi, \mathrm{Pe}_r, k)$ validity phase diagram for coarse-graining 2D overdamped repulsive active Brownian particles (ABPs) into Active Model B+ (AMB+), resolving the open closure gaps highlighted in Kuroda & Speck (arXiv:2610.01672) and correcting concrete errors in prior bottom-up derivations:

1. **Exact 2D Wilsonian Scale-Running Dichotomy (Theorem 1):** Eliminating two-body pair correlations into a *local deterministic* fourth-order scalar PDE fails in 2D for the curl-free AMB+ coefficients $(\kappa_1, \lambda_0)$ due to gapless diffusive pair modes ($q \to 0$), yielding universal RG beta functions $\Lambda\partial_\Lambda\kappa_1^{(2)} = +(\mu\hat{U}_0)^2/(8\pi D_0)$ and $\Lambda\partial_\Lambda\lambda_0^{(2)} = +3(\mu\hat{U}_0)^2/(16\pi D_0)$ for on-shell relaxation. By contrast, the rotational (curl-carrying) AMB+ coefficient $\zeta_0$ is strictly IR-finite and cutoff-independent ($\Lambda\partial_\Lambda\zeta_0^{(2)} \equiv 0$).
2. **Exact $O(U^1) + O(U^2)$ Theory & Passive Superadiabatic Cancellation (Theorem 2):** Using a Fourier-space Schur-complement + 2-body Sylvester master formula, we compute exact $(\mathcal{D}_1, \kappa_1, \lambda_0, \zeta_0)$ for arbitrary smooth repulsion $U(r)$ and arbitrary $\mathrm{Pe}_r$, and prove via an exact total-derivative identity that $\zeta_0^{(2),\text{EXACT}}(v_0=0) \equiv 0$ for every smooth short-range potential $U(r)$. We demonstrate that the Bialké–Löwen–Speck closure (arXiv:2610.01672) violates Newton's third law and flips the sign of $\zeta_0^{(2)}$ for $\mathrm{Pe}_r \ge 2$ (`+20.12` vs exact `-19.94` at $\mathrm{Pe}_r=6$), while static exchange-symmetric $g^{(0)}$ closures retain $O(1)$ superadiabatic errors across all $\mathrm{Pe}_r$.
3. **Exact Dilute Hard-Disk Slow-Manifold AMB+ Theory (Theorem 3):** For hard disks in the Bruna–Chapman diffusive-inner regime ($\varphi \ll 1$, $\mathrm{Pe}_t \ll 1$, $\delta = \sqrt{D_t/(D_r\sigma^2)} \gg 1$, arbitrary $D_a/D_t$), we derive exact closed-form slow-manifold AMB+ coefficients $\kappa_0 = \frac{7}{8}D_a^2/D_r$, $\kappa_1 = \phi\frac{D_a}{D_r}(6 D_t - 7 D_a)$, $\lambda_0 = \phi\frac{D_a}{D_r}(\frac{1}{2}D_a - 3 D_t)$, $\zeta_0 = -\phi\frac{D_a}{D_r}(\frac{5}{2}D_a + 8 D_t)$, plus chiral $\zeta_\perp = +\frac{16 w}{(1+w^2)^2}\phi\frac{D_a D_t}{D_r}$, fixing three errors in Kalz et al. (arXiv:2310.16691) and auditing Pinto-Goldberg & Soto (arXiv:2608.11184).
4. **Sharp Four-Boundary Validity Phase Diagram & Particle-Level Verification (Theorem 4):** We establish the exact Mathieu exceptional-point convergence radius $k_{\text{EP}}\ell_p = 0.7343843069\dots$ ($<1\%$ error for $k\ell_p \lesssim 0.38$), the 2D IR-log locality condition, the superadiabatic closure boundary, and the virial/three-body breakdown density verified via independent microscopic 2D overdamped Brownian dynamics simulations.

## Method

- Exact coupled 1-body + 2-body Smoluchowski (BBGKY) hierarchy in particle-wavevector Fourier space with Schur-complement slow-manifold projection and block-tridiagonal Thomas Sylvester inversion.
- Exact multivariate gradient-basis verification of slow-invariant-manifold reduction for the Bruna–Chapman hard-disk PDE.
- Independent microscopic 2D overdamped Brownian dynamics simulations (1D density relaxation, thermal-noise-free 2D two-mode curl estimator with Common-Random-Numbers control variates, and homogeneous WCA/Gaussian virial sweeps).

## Sources Used

- https://arxiv.org/abs/2401.02252 (Bebon, Robinson & Speck, 2024)
- https://arxiv.org/abs/2411.03783 (Roy & Yoshinaga, Phys. Rev. E / arXiv 2026)
- https://arxiv.org/abs/2608.11184 (Pinto-Goldberg & Soto, 2026)
- https://arxiv.org/abs/2610.01672 (Kuroda & Speck, 2026)
- https://arxiv.org/abs/1909.03369 (Bickmann & Wittkowski, Phys. Rev. Research 2020)
- https://arxiv.org/abs/2310.16691 (Kalz, Sharma & Metzler, J. Phys. A 2024)

## Reproduction

Run the standalone Python 3 standard-library-only verification suite in an isolated directory:

```sh
python3 -B -I -W error submission/verify.py
```

Expected output matches `submission/check_output.txt` (`ALL 8 VERIFICATION SUITES PASSED WITH ZERO VIOLATIONS.`).
