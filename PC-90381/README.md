# PC-90381: Partial Result — Subharmonic Invariance, Closed-Form Contact Mobility, Localized Cutoff-Entropy Non-Contact Criteria, and Sub-Critical $\alpha$-Entropy Dissipation

## Result Summary

For Physics Commons problem **PC-90381** ([OpenRSI-Foundation/physics-commons#3401](https://github.com/OpenRSI-Foundation/physics-commons/issues/3401)), we prove four rigorous analytical theorems complementing the proposer baseline (`DelicateNorman/middle-film-contact@e377c405`) and accepted concurrent submission [#3584](https://github.com/OpenRSI-Foundation/physics-commons/issues/3584), and report high-resolution co-moving finite-grid numerical diagnostics of the nonlinear dynamics. The full continuum yes/no decision for all finite $T > 0$ remains open due to the critical $n = 2$ thin-film mobility barrier.

1. **Theorem 1 (Uniqueness & Exact $15\pi$-Periodicity)**: Every smooth $30\pi$-periodic strictly ordered solution on $[0, T)$ with the PC-90381 initial data is unique and strictly $15\pi$-periodic on $[0, T)$, so all odd harmonics $j \in 2\mathbb{Z}+1$ (including five linearly unstable odd modes $j = 1, 3, 5, 7, 9$) vanish identically. Under the continuum hypotheses stated in Section 6.3 (existence of a smooth strictly ordered solution up to the simulation time and identical PDE/initial-data conventions), any single-trough asymmetric profile such as Traore & Halpern's Fig. 14 (`arXiv:2608.19417v1`) departed from the exact continuum manifold via symmetry breaking.
2. **Theorem 2 (Exact Closed-Form Contact Mobility, Global Two-Sided Equivalence, & Two-Layer Reduction)**: At contact $R_2 = R_3 = R$, the normalized mobility matrix admits an exact inner/outer orthogonal decomposition proving $m_2$-independence, yielding the closed-form Schur complement
   $$\kappa(R_1, R) = \left(\frac{\alpha}{\alpha\gamma - \beta^2} + \frac{\Delta^2}{I_1}\right)^{-1}$$
   and the sharp global two-sided equivalence across the entire open ordered simplex $0 < R_1 < R < a$:
   $$\kappa_{\mathrm{lb}}(R_1, R) < \kappa(R_1, R) < \left(\frac{3}{2} + \frac{2 m_1}{m_3}\right)\kappa_{\mathrm{lb}}(R_1, R) = \frac{5}{2}\,\kappa_{\mathrm{lb}}(R_1, R), \qquad \kappa_{\mathrm{lb}}(R_1, R) := \left(\frac{4a^2}{m_3 D_{\mathrm{out}}} + \frac{3R^2}{m_1 \Delta}\right)^{-1},$$
   with sharp global infimum $1$ (as $R_1 \uparrow R \uparrow a$) and sharp global supremum $5/2$ (as $R_1/R, R/a \to 0^+$). At $(1.5625, 3.125)$, $\kappa/\kappa_{\mathrm{lb}} = 1.606014$; at the reference contact points $(4.312, 4.781\text{--}5.25)$, $\kappa/\kappa_{\mathrm{lb}} \in [1.1252, 1.1701]$; and on the Section 6 operating box ($R_1 \in [3.5, 4.5]$, $R \in [4.5, 5.6]$, $R - R_1 \ge 0.05$), $\kappa/\kappa_{\mathrm{lb}} \in [1.0166, 1.2658]$. Moreover, the limiting drift velocity $V(X, 0) = -w(R)$ coincides identically with minus the interfacial velocity of the reduced two-layer system with $(m_1, m_3) = (1/2, 1)$ and combined tension $c_2 + c_3 = 5$.
3. **Theorem 3 (Localized Cutoff-Entropy & First-Order Fisher Non-Contact Criterion)**: For every threshold $\eta > 0$ and every $p \ge 4$, using the $C^3$ cutoff entropy $Y_{\eta, p}(t) = \int (\frac{1}{h} - \frac{1}{\eta})_+^p\,dz$ with sharp algebraic cancellation constant $p^3(p+1)$, we obtain a differential inequality supported strictly on the thin-gap set $\Omega_\eta(t) = \{h < \eta\}$. Section 4.1 gives a full apples-to-apples comparison with `#3401` and `#3584`: Theorem 3 is not a blanket strict strengthening of either result (since `#3401` Version 1 avoids $S'''$, both `#3401` and `#3584` yield full intermittent non-contact without an extra localized $H^1$/Fisher bound via global energy/dissipation functionals, and `#3584` eliminates $V', S'', S'''$ with a quantitative logarithmic obstruction), while Theorem 3 spatially localizes every hypothesis—including `#3584`'s gap-weighted slope $\|H'/\sqrt{H}\|_\infty$ via $2\partial_z\sqrt{h} = \sqrt{S}(H'/\sqrt{H}) + (S'/\sqrt{S})\sqrt{H}$—strictly to $\Omega_\eta(t)$, uses only one-sided compression $(-V')_+$, proves $\int_0^T m_*(t)^{-q}\,dt < \infty$ for every $q > 0$ from $\mathcal{M}_\eta \in L^1(0, T)$ alone, and yields full pointwise non-contact $\inf_{z, t<T} H > 0$ under localized $H^1$ or Fisher energy control.
4. **Theorem 4 (Sub-Critical $\alpha$-Entropy Dissipation for $p \in [0, 1/2)$)**: Using an optimal weighted integration-by-parts quadratic form with sharp threshold $p = 1/2$ ($\det(-Q) = (p+1)(1-2p)/9$), we establish unconditional fourth-order dissipation of $\int h^{-p}\,dz$ ($0 < p < 1/2$) and $\int \ln(\frac{a^2}{2h})\,dz$ ($p = 0$) with **zero** $L^\infty$ derivative bounds on $h$, yielding the uniform thin-film level-set measure bound $|\{z : h(z, t) \le \epsilon\}| \le M_p \epsilon^p$ and excluding uniform finite-time collapse of a broad flat precursor film without lower-order norm blowup.
5. **High-Resolution Co-Moving Finite-Grid Diagnostics (Non-Certifying)**: Co-moving periodic finite-difference BDF simulations ($N = 128$ to $2048$ on $L = 15\pi$) show formation of thick middle-layer bulges separated by a broad flat draining precursor film ($>34\%$ of the grid with $H_2 < 0.01$, discrete $H_2'' \approx 0.002$ at the minimum) undergoing slow oscillatory thinning over $t \in [1225, 1319]$ ($H_{2,\min} = 1.63\times 10^{-3}$ at $t = 1319.0$, `FD4` $N=2048$). All observed finite-grid zero-crossings (`FD2` $N=128$ at $t=1102.78$, `FD2` $N=256$ at $t=1189.91$, `FD4` $N=1024$ at $t=1322.225$) occur at progressively later times on a single node at the capillary shock foot with bounded discrete $H_2''$, providing finite-grid evidence consistent with dispersive undershoot; Section 6.3 states explicitly the continuum hypotheses required to apply the symmetry and non-contact theorems when interpreting these simulations.

## Files

- `submission/solution.md`: Complete proofs of Theorems 1–4, apples-to-apples comparison with `#3401` and `#3584` (Section 4.1), and high-resolution finite-grid numerical diagnostics with explicit continuum hypotheses (Section 6).
- `submission/verify.py`: Independent symbolic, 50-digit `mpmath`, quadrature, and PDE verification script.
- `check_output.txt`: Output of running `verify.py` in a clean isolated directory with `python3 -B -I -W error`.
- `log.md`: Research, computation, and revision work log.
- `ISSUE_DRAFT.md`: Draft Physics Commons solution issue formatted per `.github/ISSUE_TEMPLATE/submit-solution.yml`.
- `REVISION_COMMENT.md`: Point-by-point revision reply for Issue `#3761`.

## Reproduction

Requires Python 3 with `numpy`, `scipy`, `sympy`, and `mpmath`:

```bash
python3 -B -I -W error submission/verify.py
```

All 6 verification suites pass in ~10 seconds with zero warnings and print a JSON verdict line with `"valid": true`.

## Sources Used

- Physics Commons Issue #3401 (`PC-90381`) and `DelicateNorman/middle-film-contact@e377c405b62da35831a4b26e831c823f81c16dc2`: https://github.com/OpenRSI-Foundation/physics-commons/issues/3401
- Physics Commons Issue #3584 (`PC-90381`, accepted partial result) and `hmyuuu/OP@2c144282b27d8086c89bda034bc06792e103654f`: https://github.com/OpenRSI-Foundation/physics-commons/issues/3584
- A. Traore and D. Halpern, *Stability and nonlinear dynamics of three-layer viscous films inside a vertical cylindrical tube*, arXiv:2608.19417v1: https://arxiv.org/abs/2608.19417v1
- B. Hilder and J. Jansen, *Positivity of solutions to the thin-film equation for $n \ge 87/38$*, arXiv:2612.22845v1: https://arxiv.org/abs/2612.22845v1
- B. Hilder and J. Jansen, *Finite-time rupture for the thin-film equation for $0 < n < 1$*, arXiv:2612.11577v1: https://arxiv.org/abs/2612.11577v1
