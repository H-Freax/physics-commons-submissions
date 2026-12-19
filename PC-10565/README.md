# PC-10565: Late-Time Spin and Energy Transport in Isotropic Power-Law Heisenberg Chains

This folder contains a rigorously verified partial-result submission for **Physics Commons PC-10565** (*Late-time spin and energy transport in isotropic power-law Heisenberg chains*, `https://openrsi.foundation/openrsi-physics/#commons/p/PC-10565`).

## Summary of Results

For the 1D spin-$1/2$ isotropic power-law Heisenberg chain $H_\alpha = J \sum_{i < j} \mathbf{S}_i \cdot \mathbf{S}_j / |i - j|^\alpha$ ($J > 0$, $2 < \alpha < \infty$) at infinite temperature and zero magnetization, we prove **six self-contained, unconditional mathematical-physics theorems** in the thermodynamic limit ($L \to \infty$ taken first):

1. **Theorem 1 (Exact Currents, Riemann-Zeta Sum Rules, and Heavy-Tail Moment Dichotomy):** Closed-form spin and bond-energy currents $J_S, J_E$ and exact current variances (finite for all $\alpha > 3/2$); exact power-law tails $C_E(x, 0) = \frac{3 J^2}{64}|x|^{-2\alpha}$ and $\frac{1}{2}\ddot{C}_S(x, 0) = \frac{J^2}{16}|x|^{-2\alpha}$ with an all-orders **bridge-cancellation lemma** ruling out $|x|^{-\alpha}$ single-hop tails at every order $n \ge 2$, proving that all even spatial moments $\langle x^{2p} \rangle$ with $2p \ge 2\alpha - 1$ (in particular, the fourth spatial moment / kurtosis for $2 < \alpha \le 5/2$) diverge.
2. **Theorem 2 (Unconditional Ballistic Upper Bounds):** Even in the superlinear Lieb–Robinson regime $2 < \alpha \le 3$, exact conservation + stationarity forbid superballistic spreading of conserved spin and energy densities, with explicit closed-form ceilings $v_S^{\max}(\alpha) = J\sqrt{\zeta(2\alpha-2)/2}$ and $v_E^{\max}(\alpha)$.
3. **Theorem 3 (Symmetry Decoupling & Exact 2-Body $SU(2)$-Triplet Non-Existence):** Proves exact spin–energy decoupling, exact Mazur exclusion for $J_S$, and proves via $\phi(\alpha) = (2/\sqrt{3})^\alpha - (1/\sqrt{3})^\alpha - 1 > 0$ that no nonzero 2-body $SU(2)$-triplet conserved charge exists for any $\alpha \in (2, \infty)$, while for hyperbolic Inozemtsev ($\kappa > 0$) the unique formal solution $w(r) = \coth(\kappa r) \notin \ell^2(\mathbb{Z}_+)$ is non-normalizable.
4. **Theorem 4 (Exact 3-Body $SU(2)$-Invariant Non-Existence & Inozemtsev Energy Drude-Weight Bound):** Isolates the cubic obstruction invariant $\mathcal{I}(f_1, \dots, f_5)$, proves $\mathcal{I}(f_\alpha) = (1 - 2^{-\alpha}) 4^{-\alpha} h(\alpha) > 0$ for every $\alpha \in (2, \infty)$ ($h(2)=0$, $h'(\alpha) > \frac{138}{875}$), and forces $g \equiv 0$ by strong induction without symmetry/decay assumptions. Simultaneously proves $[H_{\mathrm{Inoz}}(\kappa), Q_3^{\mathrm{Inoz}}(\kappa)] = 0$ on $\mathbb{Z}$, settles and refines Appendix SM4 of `arXiv:2602.15933` (exact energy-current conservation at both $\kappa = 0$ and $\kappa = \infty$, strict non-conservation for $0 < \kappa < \infty$), and proves a Mazur lower bound saturating $> 99.43\%$ of the Inozemtsev energy-current variance for all $\kappa \in [0, \infty]$.
5. **Theorem 5 (Exact $O(3^{-\alpha})$ Inozemtsev Proximity & Unconditional Prethermal Ballistic Windows):** Proves that matching $H_{\mathrm{Inoz}}(\kappa^*)$ at $r = 2$ cancels the next-nearest-neighbor term identically, reducing proximity from $\Theta(2^{-\alpha})$ to $\epsilon_1(\alpha) = 3^{-\alpha} + O(4^{-\alpha}) < 0.095$ and reducing quasi-conservation leakage from $\gamma_{J_E}(\alpha) \sim \frac{1}{2} J \cdot 2^{-\alpha}$ to $\gamma_E^{\mathrm{Inoz}}(\alpha) \sim \sqrt{2} J \cdot 3^{-\alpha}$ ($\gamma_3^*(\alpha) \sim 1.06544 J \cdot 3^{-\alpha} \le 0.01053 J$ globally with $> 99.4\%$ overlap). Yields an unconditional ballistic energy lower bound up to $t_{\mathrm{bal}}^E(\alpha) = \Omega(3^{+\alpha})$ (FGR scale $\tau_E^{\mathrm{FGR}} \sim 9^{+\alpha}$) and an unconditional near-Haldane–Shastry ballistic spin window $t_{\mathrm{bal}}^S(\alpha) = \Omega((\alpha-2)^{-1})$.
6. **Theorem 6 (Self-Contained Duhamel–Lieb–Robinson Inozemtsev-Tracking Theorem):** Proves an explicit-constant exponential Lieb–Robinson bound for $H_{\mathrm{Inoz}}(\kappa^*)$ and proves unconditionally that both spin and energy correlators of $H_\alpha$ faithfully track $H_{\mathrm{Inoz}}(\kappa^*)$ up to $t_{\mathrm{track}}(\alpha) = \Omega(3^{\alpha/2})$.

The full asymptotic $t \to \infty$ limit (whether $D_S(\alpha), D_E(\alpha) \in (0, \infty)$ strictly) remains open.

## Files

- `submission/solution.md`: Complete proofs of Theorems 1–6, quantitative table, exact-diagonalization benchmarks, and physical synthesis.
- `submission/verify.py`: Standalone Python verification script (NumPy, SciPy, SymPy) verifying all symbolic identities, inequalities, sum rules, leakage rates, and $L = 8$ open / $L = 10$ periodic exact-diagonalization checks.
- `check_output.txt`: Verbatim output of running `verify.py` in a clean temporary copy under `python -B -I -W error`.
- `log.md`: Timestamped UTC research log.
- `ISSUE_DRAFT.md`: Ready-to-review Physics Commons solution issue draft.

## Reproduction

Requires Python 3.10+ with `numpy`, `scipy`, and `sympy`:

```bash
python3 -B -I -W error submission/verify.py
```

Expected runtime: ~4 seconds, exiting with code 0 and `status: "PASS"`.
