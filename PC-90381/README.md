# PC-90381: Partial Result — Subharmonic Invariance, Closed-Form Contact Mobility, Localized Cutoff-Entropy Non-Contact Criteria, and Sub-Critical $\alpha$-Entropy Dissipation

## Result Summary

For Physics Commons problem **PC-90381** ([OpenRSI-Foundation/physics-commons#3401](https://github.com/OpenRSI-Foundation/physics-commons/issues/3401)), we prove four rigorous analytical theorems complementing the proposer baseline (`DelicateNorman/middle-film-contact@e377c405`) and accepted concurrent submission [#3584](https://github.com/OpenRSI-Foundation/physics-commons/issues/3584), accompanied by a self-contained reproducible fourth-order co-moving finite-difference verification on $t \in [0, 200]$. The full continuum yes/no decision for all finite $T > 0$ remains open due to the critical $n = 2$ thin-film mobility barrier.

1. **Theorem 1 (Uniqueness & Exact $15\pi$-Periodicity)**: Every smooth $30\pi$-periodic strictly ordered solution on $[0, T)$ with the PC-90381 initial data is unique and strictly $15\pi$-periodic on $[0, T)$, so all odd harmonics $j \in 2\mathbb{Z}+1$ (including five linearly unstable odd modes $j = 1, 3, 5, 7, 9$) vanish identically. Under the continuum hypotheses stated in Section 6.2 (existence of a smooth strictly ordered solution up to the simulation time and identical PDE/initial-data conventions), any single-trough asymmetric profile such as Traore & Halpern's Fig. 14 (`arXiv:2608.19417v1`) departed from the exact continuum manifold via symmetry breaking.
2. **Theorem 2 (Exact Closed-Form Contact Mobility, Global Two-Sided Equivalence, & Two-Layer Velocity Reduction)**: At contact $R_2 = R_3 = R$, the normalized mobility matrix admits an exact inner/outer orthogonal decomposition proving $m_2$-independence, yielding the closed-form Schur complement
   $$\kappa(R_1, R) = \left(\frac{\alpha}{\alpha\gamma - \beta^2} + \frac{\Delta^2}{I_1}\right)^{-1}$$
   and the sharp global two-sided equivalence across the entire open ordered simplex $0 < R_1 < R < a$:
   $$\kappa_{\mathrm{lb}}(R_1, R) < \kappa(R_1, R) < \left(\frac{3}{2} + \frac{2 m_1}{m_3}\right)\kappa_{\mathrm{lb}}(R_1, R) = \frac{5}{2}\,\kappa_{\mathrm{lb}}(R_1, R), \qquad \kappa_{\mathrm{lb}}(R_1, R) := \left(\frac{4a^2}{m_3 D_{\mathrm{out}}} + \frac{3R^2}{m_1 \Delta}\right)^{-1},$$
   with sharp global infimum $1$ (as $R_1 \uparrow R \uparrow a$) and sharp global supremum $5/2$ (as $R_1/R, R/a \to 0^+$). At $(1.5625, 3.125)$, $\kappa/\kappa_{\mathrm{lb}} = 1.606014$; at the reference contact points $(4.312, 4.781\text{--}5.25)$, $\kappa/\kappa_{\mathrm{lb}} \in [1.1252, 1.1701]$; and on the benchmark compact box ($R_1 \in [3.5, 4.7]$, $R \in [4.75, 5.6]$, $R - R_1 \ge 0.05$, containing the reproduced Section 6.1 trajectory), $\kappa/\kappa_{\mathrm{lb}} \in [1.0158, 1.2658]$. For every $h > 0$, $F = -A(X, h)P - \frac{5}{4}h(H''' + D)b(X, h)$ and $V_{\mathrm{flux}} = b^t A^{-1} F = -b^t P - \frac{5}{4}h(H''' + D)(b^t A^{-1} b)$. Evaluated algebraically at a smoothly coalesced interface $h = 0$ with two-layer drives $P^{(0)}$, the reduced two-layer Stokes system ($(m_1, m_3) = (1/2, 1)$, combined tension $c_2 + c_3 = 5$) has cumulative flux $F^{(0)} = -A(X_0, 0)P^{(0)}$ and interfacial velocity $w(R) = b(X_0, 0)^t P^{(0)}$, giving $-b(X_0, 0)^t P^{(0)} = b(X_0, 0)^t A(X_0, 0)^{-1} F^{(0)} = -w(R)$. In a contact limit $h \downarrow 0$, $V_{\mathrm{drive}} = -b^t P \to -w(R^{(0)})$ holds under convergence to compatible two-layer drives $P \to P^{(0)}$ (H1), while $F \to F^{(0)}$ and $V_{\mathrm{flux}} \to -w(R^{(0)})$ hold if and only if $h(H''' + D) \to 0$ (H2) also holds (since $b(X_0, 0)^t A(X_0, 0)^{-1} b(X_0, 0) = \gamma - \kappa > 0$).
3. **Theorem 3 (Localized Cutoff-Entropy & First-Order Fisher Non-Contact Criterion)**: For every threshold $\eta > 0$ and every $p \ge 4$, using the $C^3$ cutoff entropy $Y_{\eta, p}(t) = \int (\frac{1}{h} - \frac{1}{\eta})_+^p\,dz$ with sharp algebraic cancellation constant $p^3(p+1)$, we obtain a differential inequality supported strictly on the thin-gap set $\Omega_\eta(t) = \{h < \eta\}$. Section 4.1 gives a full apples-to-apples comparison with `#3401` and `#3584`: Theorem 3 is not a blanket strict strengthening of either result (since `#3401` Version 1 avoids $S'''$, both `#3401` and `#3584` yield full intermittent non-contact without an extra localized $H^1$/Fisher bound via global energy/dissipation functionals, and `#3584` eliminates $V', S'', S'''$ with a quantitative logarithmic obstruction), while Theorem 3 spatially localizes every hypothesis—including `#3584`'s gap-weighted slope $\|H'/\sqrt{H}\|_\infty$ via $2\partial_z\sqrt{h} = \sqrt{S}(H'/\sqrt{H}) + (S'/\sqrt{S})\sqrt{H}$—strictly to $\Omega_\eta(t)$, uses only one-sided compression $(-V')_+$, proves $\int_0^T m_*(t)^{-q}\,dt < \infty$ for every $q > 0$ from $\mathcal{M}_\eta \in L^1(0, T)$ alone, and yields full pointwise non-contact $\inf_{z, t<T} H > 0$ under localized $H^1$ or Fisher energy control.
4. **Theorem 4 (Sub-Critical $\alpha$-Entropy Dissipation for $p \in [0, 1/2)$)**: Using an optimal weighted integration-by-parts quadratic form with sharp threshold $p = 1/2$ ($\det(-Q) = (p+1)(1-2p)/9$), we establish unconditional fourth-order dissipation of $\int h^{-p}\,dz$ ($0 < p < 1/2$) and $\int \ln(\frac{a^2}{2h})\,dz$ ($p = 0$) with **zero** $L^\infty$ derivative bounds on $h$, yielding the uniform thin-film level-set measure bound $|\{z : h(z, t) \le \epsilon\}| \le M_p \epsilon^p$ and excluding uniform finite-time collapse of a broad flat precursor film without lower-order norm blowup.
5. **Self-Contained Reproducible `FD4` Verification ($t \in [0, 200]$)**: Numerical claims are strictly restricted to the reproducible fourth-order co-moving central finite-difference (`FD4`, $c_0 = 4.2$, BDF `rtol=1e-9, atol=1e-11`, no restarts or frame switches) verification in `submission/verify.py` (Section 6.1): linearized mode-$2$ growth rate $\lambda_2 = 0.04326505$ (phase speed $c_{\mathrm{lin}} = 3.859255$), mesh convergence on $L = 15\pi$ between $N=128$ and $N=256$ to $1.17 \times 10^{-6}$ at $t = 200$ ($H_{2,\min} = 0.3662777$), $15\pi$-periodicity preservation on $L = 30\pi$ ($N=256$) to $3.07 \times 10^{-9}$, and area conservation to $4.30 \times 10^{-13}$. Section 6.2 enumerates all continuum hypotheses required to invoke Theorems 1–4 when interpreting finite-grid simulations.

## Files

- `submission/solution.md`: Complete proofs of Theorems 1–4, apples-to-apples comparison with `#3401` and `#3584` (Section 4.1), and self-contained `FD4` numerical verification with explicit continuum hypotheses (Section 6).
- `submission/verify.py`: Independent symbolic, 50-digit `mpmath`, quadrature, and `FD4` PDE verification script reproducing every numerical figure in `submission/solution.md`.
- `check_output.txt`: Output of running `verify.py` in a clean isolated directory with `python3 -B -I -W error`.
- `log.md`: Research, computation, and revision work log.
- `ISSUE_DRAFT.md`: Draft Physics Commons solution issue formatted per `.github/ISSUE_TEMPLATE/submit-solution.yml`.
- `REVISION_COMMENT.md`: Point-by-point revision reply for Issue `#3761`.

## Reproduction

Requires Python 3 with `numpy`, `scipy`, `sympy`, and `mpmath`:

```bash
python3 -B -I -W error submission/verify.py
```

All 6 verification suites pass in ~10–20 seconds with zero warnings and print a JSON verdict line with `"valid": true`.

## Sources Used

- Physics Commons Issue #3401 (`PC-90381`) and `DelicateNorman/middle-film-contact@e377c405b62da35831a4b26e831c823f81c16dc2`: https://github.com/OpenRSI-Foundation/physics-commons/issues/3401
- Physics Commons Issue #3584 (`PC-90381`, accepted partial result) and `hmyuuu/OP@2c144282b27d8086c89bda034bc06792e103654f`: https://github.com/OpenRSI-Foundation/physics-commons/issues/3584
- A. Traore and D. Halpern, *Stability and nonlinear dynamics of three-layer viscous films inside a vertical cylindrical tube*, arXiv:2608.19417v1: https://arxiv.org/abs/2608.19417v1
- B. Hilder and J. Jansen, *Positivity of solutions to the thin-film equation for $n \ge 87/38$*, arXiv:2612.22845v1: https://arxiv.org/abs/2612.22845v1
- B. Hilder and J. Jansen, *Finite-time rupture for the thin-film equation for $0 < n < 1$*, arXiv:2612.11577v1: https://arxiv.org/abs/2612.11577v1
