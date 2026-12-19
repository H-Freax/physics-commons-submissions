# PC-90381: Partial Result — Subharmonic Invariance, Closed-Form Contact Mobility, Localized Cutoff-Entropy Non-Contact Criteria, and Sub-Critical $\alpha$-Entropy Dissipation

## Result Summary

For Physics Commons problem **PC-90381** ([OpenRSI-Foundation/physics-commons#3401](https://github.com/OpenRSI-Foundation/physics-commons/issues/3401)), we prove four rigorous analytical theorems strictly strengthening the proposer baseline (`DelicateNorman/middle-film-contact@e377c405`) and provide high-resolution co-moving numerical diagnostics of the nonlinear dynamics. The full continuum yes/no decision for all finite $T > 0$ remains open due to the critical $n = 2$ thin-film mobility barrier.

1. **Theorem 1 (Uniqueness & Exact $15\pi$-Periodicity)**: Every smooth $30\pi$-periodic strictly ordered solution on $[0, T)$ with the PC-90381 initial data is unique and strictly $15\pi$-periodic on $[0, T)$, so all odd harmonics $j \in 2\mathbb{Z}+1$ (including five linearly unstable odd modes $j = 1, 3, 5, 7, 9$) vanish identically. Consequently, the visibly asymmetric single-trough collapse in Traore & Halpern's Fig. 14 (`arXiv:2608.19417v1`) departed from the exact continuum manifold via floating-point symmetry breaking.
2. **Theorem 2 (Exact Closed-Form Contact Mobility & Two-Layer Reduction)**: At contact $R_2 = R_3 = R$, the normalized mobility matrix admits an exact inner/outer orthogonal decomposition proving $m_2$-independence, yielding the closed-form Schur complement
   $$\kappa(R_1, R) = \left(\frac{\alpha}{\alpha\gamma - \beta^2} + \frac{\Delta^2}{I_1}\right)^{-1} \ge \left(\frac{4a^2}{m_3 D_{\mathrm{out}}} + \frac{3R^2}{m_1 \Delta}\right)^{-1} > 0$$
   (sharp to within $1.3\%$), and identifying the limiting drift velocity $V(X, 0) = -w(R)$ with minus the interfacial velocity of the reduced two-layer system with $(m_1, m_3) = (1/2, 1)$ and combined tension $c_2 + c_3 = 5$.
3. **Theorem 3 (Localized Cutoff-Entropy & First-Order Fisher Non-Contact Criterion)**: For every threshold $\eta > 0$ and every $p \ge 4$, using the cutoff entropy $Y_{\eta, p}(t) = \int (\frac{1}{h} - \frac{1}{\eta})_+^p\,dz$ with sharp algebraic cancellation constant $p^3(p+1)$, we strictly strengthen `#3401` by: (i) localizing all hypotheses exclusively to the thin set $\Omega_\eta(t) = \{h < \eta\}$, (ii) eliminating $H''$ in favor of the strictly weaker first-order Fisher quantity $\|\partial_z\sqrt{h}\|_{L^\infty(\Omega_\eta)}^4 \le \frac{1}{4}\|(h'')_+\|_{L^\infty(\Omega_\eta)}^2$ (removing all dependence on negative curvature), (iii) using only the one-sided compressive part $(-V')_+$, and (iv) proving $\int_0^T m_*(t)^{-q}\,dt < \infty$ for every $q > 0$ (excluding all algebraic rupture rates $H_{\min}(t) \le C(T-t)^\alpha$) without any global energy bound, and full non-contact $\inf_{z, t<T} H > 0$ under localized $H^1$ or Fisher energy control.
4. **Theorem 4 (Sub-Critical $\alpha$-Entropy Dissipation for $p \in [0, 1/2)$)**: Using an optimal weighted integration-by-parts quadratic form with sharp threshold $p = 1/2$ ($\det(-Q) = (p+1)(1-2p)/9$), we establish unconditional fourth-order dissipation of $\int h^{-p}\,dz$ ($0 < p < 1/2$) and $\int \ln(\frac{a^2}{2h})\,dz$ ($p = 0$) with **zero** $L^\infty$ derivative bounds on $h$, yielding the uniform thin-film level-set measure bound $|\{z : h(z, t) \le \epsilon\}| \le M_p \epsilon^p$ and excluding uniform finite-time collapse of a broad flat precursor film without lower-order norm blowup.
5. **High-Resolution Co-Moving Diagnostics**: Fourth-order finite-difference BDF simulations ($N = 128$ to $2048$ on $L = 15\pi$) show formation of thick middle-layer bulges separated by a broad flat draining precursor film ($>34\%$ of the domain with $H_2 < 0.01$, $H_2'' \approx 0.002$ at the minimum) undergoing slow, non-accelerating oscillatory thinning ($H_{2,\min} = 1.63\times 10^{-3}$ at $t = 1319.0$, $N=2048$), while all observed zero-crossings ($N=128, 256, 1024$) are grid-scale dispersive undershoots at the moving Landau–Levich capillary dimple ($\ell \sim h^{2/3}$) with bounded curvature $H_2''$.

## Files

- `submission/solution.md`: Complete proofs of Theorems 1–4 and high-resolution numerical diagnostics.
- `submission/verify.py`: Independent symbolic, high-precision, quadrature, and PDE verification script.
- `check_output.txt`: Output of running `verify.py` in a clean isolated directory.
- `log.md`: Research and computation work log.
- `ISSUE_DRAFT.md`: Draft Physics Commons solution issue formatted per `.github/ISSUE_TEMPLATE/submit-solution.yml`.

## Reproduction

Requires Python 3 with `numpy`, `scipy`, `sympy`, and `mpmath`:

```bash
python3 -I submission/verify.py
```

All 6 verification suites pass in ~17 seconds and print a JSON verdict line with `"valid": true`.

## Sources Used

- Physics Commons Issue #3401 (`PC-90381`) and `DelicateNorman/middle-film-contact@e377c405b62da35831a4b26e831c823f81c16dc2`: https://github.com/OpenRSI-Foundation/physics-commons/issues/3401
- A. Traore and D. Halpern, *Stability and nonlinear dynamics of three-layer viscous films inside a vertical cylindrical tube*, arXiv:2608.19417v1: https://arxiv.org/abs/2608.19417v1
- B. Hilder and J. Jansen, *Positivity of solutions to the thin-film equation for $n \ge 87/38$*, arXiv:2612.22845v1: https://arxiv.org/abs/2612.22845v1
- B. Hilder and J. Jansen, *Finite-time rupture for the thin-film equation for $0 < n < 1$*, arXiv:2612.11577v1: https://arxiv.org/abs/2612.11577v1
