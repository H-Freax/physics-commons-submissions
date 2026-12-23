# PC-9479: Quantitative Active Model B+ Coefficients, 2D IR-Logarithmic Dichotomy, and Validity Boundaries for Dilute 2D Active Brownian Disks

## Summary of Result

We provide an analytical theory and self-contained numerical benchmark package for coarse-graining 2D overdamped repulsive active Brownian particles (ABPs) into Active Model B+ (AMB+) within two rigorously controlled dilute regimes — (i) the **dilute second-virial Born expansion through $O(\rho^2, U^2)$** for smooth short-range pair potentials $U(r)$ at arbitrary $(\mathrm{Pe}_r, \mathrm{Pe}_t)$, and (ii) the **leading $O(\sigma^2)$ Bruna–Chapman diffusive-inner kinetic limit** for hard disks ($\varphi \ll 1$, $\mathrm{Pe}_t \ll 1$, $\delta = \sqrt{D_t/(D_r\sigma^2)} \gg 1$, arbitrary $D_a/D_t$):

1. **2D IR-Logarithmic Dichotomy & Asymptotic Wilsonian Slopes at $O(\rho^2, U^2)$ (Theorem 1):** Under a sharp relative-wavevector cutoff $|\mathbf{q}| \ge \Lambda > 0$ in the ordered limit $k \to 0$ first at fixed $\Lambda > 0$ followed by $\Lambda \to 0^+$ ($0 < k \ll \Lambda \ll \min(\sigma^{-1}, \ell_p^{-1})$), the exact $O(\rho^2, U^2)$ Born coefficients obey the asymptotic logarithmic slopes $\lim_{\Lambda\to 0^+}\Lambda\partial_\Lambda\kappa_1^{(2)}(\Lambda) = +(\mu\hat{U}_0)^2/(8\pi D_0)$, $\lim_{\Lambda\to 0^+}\Lambda\partial_\Lambda\lambda_0^{(2)}(\Lambda) = +3(\mu\hat{U}_0)^2/(16\pi D_0)$, and $\lim_{\Lambda\to 0^+}\Lambda\partial_\Lambda\zeta_0^{(2)}(\Lambda) = 0$ (on-shell $z = \Omega$; at $z = 0$ the slopes are $-\frac{(\mu\hat{U}_0)^2}{8\pi D_0}$, $+\frac{(\mu\hat{U}_0)^2}{16\pi D_0}$, and $0$). At finite $\Lambda > 0$, $\zeta_0^{(2)}(\Lambda)$ has non-vanishing $O(\Lambda^2)$ cutoff dependence — explicitly $\zeta_0^{(2)}(\Lambda) = \frac{\pi}{16}\Lambda^2(4-\Lambda^2)e^{-\Lambda^2}$ for the passive unit-parameter Gaussian — and exhibits no IR logarithmic divergence.
2. **Exact Dilute Born $O(U^1) + O(U^2)$ Theory & Passive Superadiabatic Cancellation (Theorem 2):** Using a Fourier-space Schur-complement + 2-body Sylvester master formula, we derive exact $O(\rho^2, U^1)$ formulas, prove the exact passive finite-cutoff boundary identity $\zeta_0^{(2)}(\Lambda)|_{v_0=0} = \frac{\mu^2}{16\pi D_t}[-2s u(s)u'(s) - 2s^2 u(s)u''(s) + s^2(u'(s))^2]_{s=\Lambda^2} \to 0$ as $\Lambda \to 0^+$ (exact passive cancellation $\zeta_0^{(2),\text{EXACT}}(v_0=0) \equiv 0$, plus passive causal $q = O(k)$ curl cancellation), and benchmark five closure schemes across $\mathrm{Pe}_r \in [0, 6]$ directly in `submission/verify.py` Suite 6, showing Newton's-third-law violation and sign reversal of BLS+RG (`arXiv:2610.01672`) for $\mathrm{Pe}_r \ge 2$ (`+20.12` vs exact `-19.94` at $\mathrm{Pe}_r=6$) and $24\text{--}32\%$ superadiabatic error of static exchange-symmetric $g^{(0)}$ closures at $\mathrm{Pe}_r = 3\text{--}6$.
3. **Exact Leading-$O(\sigma^2)$ Diffusive-Inner Hard-Disk Slow-Manifold AMB+ Theory (Theorem 3):** Within the Bruna–Chapman hierarchy ($\varphi \ll 1$, $\mathrm{Pe}_t \ll 1$, $\delta \gg 1$, arbitrary $D_a/D_t$), we derive exact closed-form slow-manifold AMB+ coefficients $\kappa_0 = \frac{7}{8}D_a^2/D_r$, $\kappa_1 = \phi\frac{D_a}{D_r}(6 D_t - 7 D_a)$, $\lambda_0 = \phi\frac{D_a}{D_r}(\frac{1}{2}D_a - 3 D_t)$, $\zeta_0 = -\phi\frac{D_a}{D_r}(\frac{5}{2}D_a + 8 D_t)$, plus chiral $\zeta_\perp = +\frac{16 w}{(1+w^2)^2}\phi\frac{D_a D_t}{D_r}$, fixing three errors in Kalz et al. (arXiv:2310.16691) and auditing Pinto-Goldberg & Soto (arXiv:2608.11184).
4. **Supported Analytical & Runnable-Benchmark Validity Boundaries (Theorem 4):** Establishes the exact free-particle Mathieu double-point convergence radius $k_{\text{EP}}\ell_p = |q^*|/2 = 0.734384306892571\dots$ with free orientational eigenvalue $\tilde{\Lambda}_{\text{EP}}/D_r = -a^*/4 = -0.522174725687424\dots$ and full-rate translational shift $\Lambda_{\text{EP}} = -D_t k_{\text{EP}}^2 + \tilde{\Lambda}_{\text{EP}}$ (citing Brimacombe–Corless–Zamir, arXiv:2008.01812v3 Sec. 4, and Boltz–Ihle, arXiv:2601.22733v2 Sec. IV.3 & V), the 2D IR-log locality criterion, the Born $O(U^2)$ superadiabatic closure boundary, and a self-contained pure-Python 2D overdamped BD homogeneous swim-speed sanity benchmark (Suite 8).

## Method

- Exact coupled 1-body + 2-body Smoluchowski (BBGKY) hierarchy at dilute Born order $O(\rho^2, U^2)$ in Fourier space with Schur-complement slow-manifold projection and block-tridiagonal Thomas Sylvester inversion.
- Exact multivariate gradient-basis verification of slow-invariant-manifold reduction for the leading $O(\sigma^2)$ Bruna–Chapman hard-disk PDE.
- 2D Newton double-root solver for the free-particle Mathieu characteristic polynomial and a self-contained pure-Python 2D overdamped BD homogeneous swim-speed sanity benchmark.

## Sources Used

- https://arxiv.org/abs/2401.02252 (Bebon, Robinson & Speck, 2024)
- https://arxiv.org/abs/2411.03783 (Roy & Yoshinaga, Phys. Rev. E / arXiv 2026)
- https://arxiv.org/abs/2608.11184 (Pinto-Goldberg & Soto, 2026)
- https://arxiv.org/abs/2610.01672 (Kuroda & Speck, 2026)
- https://arxiv.org/abs/1909.03369 (Bickmann & Wittkowski, Phys. Rev. Research 2020)
- https://arxiv.org/abs/2310.16691 (Kalz, Sharma & Metzler, J. Phys. A 2024)
- https://arxiv.org/abs/2008.01812 (Brimacombe, Corless & Zamir, arXiv:2008.01812v3 Sec. 4, 2021)
- https://arxiv.org/abs/2601.22733 (Boltz & Ihle, arXiv:2601.22733v2 Sec. IV.3 & V, 2026)

## Reproduction

Run the standalone Python 3 standard-library-only verification suite in an isolated directory:

```sh
python3 -u -B -I -W error submission/verify.py
```

Expected output matches `submission/check_output.txt` (`ALL 8 VERIFICATION SUITES PASSED WITH ZERO VIOLATIONS.`).
