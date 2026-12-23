# PC-10565: Late-Time Spin and Energy Transport in Isotropic Power-Law Heisenberg Chains

This folder contains a rigorously verified partial-result submission (Revision 2) for **Physics Commons PC-10565** (*Late-time spin and energy transport in isotropic power-law Heisenberg chains*, `https://openrsi.foundation/openrsi-physics/#commons/p/PC-10565`).

## Summary of Results

For the 1D spin-$1/2$ isotropic power-law Heisenberg chain $H_\alpha = J \sum_{i < j} \mathbf{S}_i \cdot \mathbf{S}_j / |i - j|^\alpha$ ($J > 0$, $2 < \alpha < \infty$) at infinite temperature and zero magnetization, we prove **six self-contained, unconditional mathematical-physics theorems**:

1. **Theorem 1 (Exact Currents, Riemann-Zeta Sum Rules, Static Energy Tail, Initial Spin Curvature, and Bridge Cancellation):** Closed-form spin and bond-energy currents $J_S, J_E$ and exact variances (finite for all $\alpha > 3/2$); exact static energy tail $C_E(x, 0) = \frac{3 J^2}{64}|x|^{-2\alpha}$ and initial spin curvature $\frac{1}{2}\ddot{C}_S(x, 0) = \frac{J^2}{16}|x|^{-2\alpha}$ (whose fourth spatial moments diverge for $2 < \alpha \le 5/2$), plus an all-orders bridge-cancellation lemma for Taylor coefficients $\langle \mathrm{ad}_{H_\alpha}^n(S_x^z) S_0^z \rangle$ ($n \ge 2$). Positive-time ($t > 0$) spatial tails are explicitly noted as open.
2. **Theorem 2 (Exact Finite-Volume Dipole Identity and Ballistic Upper Bounds):** Proves the exact finite-volume open-chain dipole identity $\Sigma_{Q, L}^2(t) - \Sigma_{Q, L}^2(0) = \frac{1}{L\chi_{Q,L}}\|\int_0^t J_Q^{(L)}(s)\,\mathrm{d}s\|_{\mathrm{HS}, L}^2$ and ballistic ceilings $\limsup_{L\to\infty}[\Sigma_{Q, L}^2(t) - \Sigma_{Q, L}^2(0)] \le (v_Q^{\max}(\alpha)\, t)^2$ for all $\alpha > 3/2$, explicitly noting the dominated-convergence hypothesis required to identify $\lim_{L\to\infty}\Sigma_{Q, L}^2(t)$ with the weighted infinite spatial sum $\sum_{x\in\mathbb{Z}} x^2 C_Q(x, t)$.
3. **Theorem 3 (Symmetry Decoupling & Exact 2-Body $SU(2)$-Triplet Non-Existence):** Exact spin–energy decoupling, Mazur exclusion for $J_S$, non-existence of any nonzero 2-body $SU(2)$-triplet conserved charge for all $\alpha \in (2, \infty)$, and non-normalizability of $w(r) = \coth(\kappa r) \notin \ell^2(\mathbb{Z}_+)$ for hyperbolic Inozemtsev ($\kappa > 0$).
4. **Theorem 4 (Exact 3-Body $SU(2)$-Invariant Non-Existence & Certified Inozemtsev Energy Drude-Weight Bound):** Proves $\mathcal{I}(f_\alpha) = (1 - 2^{-\alpha}) 4^{-\alpha} h(\alpha) > 0$ for every $\alpha \in (2, \infty)$ ($h(2)=0$, $h'(\alpha) > \frac{138}{875}$), forcing $g \equiv 0$ by strong induction without symmetry/decay assumptions; proves $[H_{\mathrm{Inoz}}(\kappa), Q_3^{\mathrm{Inoz}}(\kappa)] = 0$ on $\mathbb{Z}$ and refines Appendix SM4 of `arXiv:2602.15933`; certifies rigorously with **directed rounding** (`decimal.Decimal` `ROUND_FLOOR`/`ROUND_CEILING` + `mpmath.iv`) over all $\kappa \in [0, \infty]$ and infinite double sums that $\eta_E^{\mathrm{Inoz}}(\kappa) \ge 0.99430001 > 0.99430$ (`15,221` subintervals; $\eta_E^{\mathrm{Inoz}}(\frac{1}{2}\ln\frac{7}{2}) = 0.994312896613\dots \le 0.994312897250$).
5. **Theorem 5 (Coupling Proximity, Well-Posed Leakage Optimization, and Unconditional Prethermal Windows):** Establishes Eq. (33) with a doubly summable 2-body edge bound $O(r^{-2} d_e^{-\alpha})$ ($\zeta(4)\zeta(2\alpha)$), spin 1-body residual $O(d^{2-2\alpha})$ ($\zeta(4\alpha-4)$), $\kappa = 0$ coverage, and injective-map bulk sum convergence; distinguishes $\epsilon_1^{\mathrm{match}}(\alpha)$ ($\epsilon_1^{\mathrm{match}}(9/4) \approx 0.131622 > 0.13$) from minimized $\epsilon_1(\alpha)$, certifying with **directed rounding** that $\sup_{\alpha > 2} \epsilon_1(\alpha) \le 0.0989914 < 0.0990$ (`159` subintervals), $\epsilon_1(9/4) \ge 0.097272991616 > 0.096988957687199$, and distance $< 0.099$ at $q = 647/1024$; proves $\inf_{g\ne 0}\gamma(H_\alpha, Q_g) = 0$ via $g_N = \mathbf{1}_{1\le u,v\le N}$ vs. strict positivity of finite-diameter and overlap-constrained optima; proves Eq. (37a) in the full $\ell^2(\mathbb{Z}_+^3)$ norm with exact subleading remainder $-6\cdot 3^{-\alpha}\cdot 4^{-\alpha}$; establishes unconditional ballistic lower bounds up to $\Omega(3^{+\alpha})$ ($\alpha\to\infty$) and $\Omega((\alpha-2)^{-1})$ ($\alpha\to 2^+$); and treats FGR scales strictly as conditional heuristics.
6. **Theorem 6 (Self-Contained Duhamel–Lieb–Robinson Inozemtsev-Tracking Theorem):** Proves an explicit-constant exponential Lieb–Robinson bound for $H_{\mathrm{Inoz}}(\kappa)$ and uniform local-correlator tracking up to $t_{\mathrm{track}}(\alpha) = \Omega(3^{\alpha/2})$.

The full asymptotic $t \to \infty$ diffusive limit, weighted thermodynamic moment interchange for $2 < \alpha \le 3$, and positive-time $|x|^{-2\alpha}$ tails remain open.

## Files

- `submission/solution.md`: Revised complete proofs of Theorems 1–6, quantitative table, exact-diagonalization benchmarks, and physical synthesis.
- `submission/verify.py`: Standalone Python verification script (NumPy, SciPy, SymPy, `mpmath.iv`, `decimal.Decimal` directed rounding) verifying all symbolic identities, directed-rounding continuous-range bounds with infinite-sum tails, the $-6\cdot 3^{-\alpha}\cdot 4^{-\alpha}$ remainder, the box-kernel counterexample, finite-diameter benchmarks, and $L = 8$ open / $L = 10$ periodic exact-diagonalization checks.
- `submission/check_output.txt` and `check_output.txt`: Verbatim output of running `verify.py` in a clean isolated temporary directory under `python3 -u -B -I -W error` (`7/7 checks`, `30.45 s`).
- `log.md`: Timestamped UTC research and revision log.
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md`: Prepared Round-2 issue update and point-by-point referee response.

## Reproduction

Requires Python 3.10+ with `numpy`, `scipy`, `sympy`, and `mpmath`:

```bash
python3 -u -B -I -W error submission/verify.py
```

Expected runtime: ~30 seconds, exiting with code 0 and `status: "PASS"`.
