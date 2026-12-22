# PC-90437: Analytic Advances, Improved Unconditional All-Dimensions Bounds, Sharp Contractivity/Mixed Regimes, and Rational $d=3$ Dirichlet Obstruction for Hirche–Reeb Conjecture VII.2

## Summary of Results

For Physics Commons problem **PC-90437** (OpenRSI-Foundation/physics-commons#3561 — Hirche & Reeb, *IEEE Trans. Inf. Theory* 64(7), 4739–4757, 2018, Conjecture VII.2), we establish a **rigorous partial resolution and substantial improvement of the published record** beyond Hirche–Reeb (2018), Briët–Harremoës (2009) / Liu (2023), Hirche–Guan–Tomamichel (2023), and Henry (Nov. 2026), while crediting overlapping ingredients and honestly delineating the remaining open core:

1. **Improved unconditional all-dimensions upper bound (Theorem 3):** For **every** pair of finite dimensions $d_1, d_2 \ge 1$ and arbitrary noncommuting, rank-deficient density matrices $\rho_0^{(i)}, \rho_1^{(i)} \in \mathcal{D}(\mathbb{C}^{d_i})$ with $s_i = H(X_i \mid B_i)$,
   $$H(X_1 \oplus X_2 \mid B_1 B_2) \le \min\!\left\{ s_1 + s_2,\; h_2\!\left(\frac{1 - \sqrt{(1-s_1)(1-s_2)}}{2}\right),\; s_1 + s_2 - 1 + h_2\!\left(\frac{1 - \sqrt{s_1 s_2}}{2}\right) \right\}.$$
   At the symmetric benchmark $s_1 = s_2 = 0.5$ bits, the trace-distance/Holevo bounds of Briët–Harremoës (2009, Theorem 14) and Liu (`arXiv:2303.01952`, Sec. 2.2) already imply an unrestricted bound of $h_2(3/8) \approx 0.9544340029$ bits (improving trivial SSA, $1.000000$ bits). Theorem 3 improves both to **$h_2(1/4) \approx 0.8112781245$ bits**, closing **$75.49\%$ of the $0.25$-bit gap relative to SSA** and **$70.03\%$ of the $0.204434$-bit gap relative to the trace-distance/Holevo bound**.
2. **Self-contained resolvent-moment monotonicity, contractivity-refined sandwich, and $M_2$ supermultiplicativity (Theorems 1–2):** Crediting Henry (Nov. 2026, Eqs. (29)–(33) and Proposition 2.2) for the resolvent-moment sandwich and $M_2$ tensor inequality, we give self-contained alternative proofs (a five-line double-IBP proof of quantitative decay $M_{2m+2} \le \kappa^2 M_{2m}$ yielding the explicit contractivity refinement $I(W) \le c(\kappa) M_2$, a Chebyshev–Hölder proof of $M_{2m} \ge M_2^m$, and a four-line Weierstrass infinite-product proof of $M_2(A\otimes B, X\otimes Y) \ge M_2(A, X) M_2(B, Y)$) that drive the new applications in Theorems 3–5.
3. **Unconditional proof of Conjecture VII.2 in arbitrary-dimension noncommuting contractivity & dual regimes (Theorem 4):** Proves $H(X_1 \oplus X_2 \mid B_1 B_2) \le s_1 + s_2 - s_1 s_2$ for completely arbitrary finite dimensions $d_1, d_2 \ge 1$ and arbitrary higher-rank noncommuting signals whenever the primal entropy-dependent condition $c(\kappa_1) c(\kappa_2) \le c(\min(1, \sqrt{I_1 I_2/(c(\kappa_1)c(\kappa_2))}))$ holds (in particular whenever $c(\kappa_1) c(\kappa_2) \le \frac{1}{2\ln 2}$, e.g. $\kappa_1, \kappa_2 \le \kappa_* \approx 0.8442728251$) or the corresponding dual condition holds for $(\kappa_1^\perp, \kappa_2^\perp, s_1, s_2)$ where $\kappa^\perp = \|P_{\operatorname{supp}\rho_0} P_{\operatorname{supp}\rho_1}\|_\infty$. Explicitly characterizes the uncovered regime as pairs failing both primal and dual entropy-dependent criteria (including asymmetric full-rank pairs with $\kappa_1 < \kappa_*$ and $\kappa_2$ near $1$, where $\kappa_1^\perp = \kappa_2^\perp = 1$).
4. **Unconditional proof of Conjecture VII.2 for mixed classical / dual-classical direct sums $\times$ arbitrary finite-dimensional noncommuting $W_2$ (Theorem 5):** Extends Hirche–Reeb Remark VII.3 and Henry (Nov. 2026) to arbitrary direct sums of commuting and dual-classical (e.g., pure-state) blocks paired with an unrestricted noncommuting qudit $W_2$ of any dimension $d_2 \ge 1$.
5. **Independent derivation of exact order-$\alpha = 3$ sandwiched Rényi and order-$\alpha = 1/3$ Petz Rényi combining identities (Theorem 6):** Presents an independent four-line proof of the $\alpha = 3$ check-node equality (crediting the matching Lean-4 formalized proof in the trureturing dossier `hirche-guan-tomamichel-2023-renyi-order-three-equality`) and a direct matrix-cube proof of the $\alpha = 1/3$ variable-node equality (which also follows from $\alpha = 3$ by the 2023 channel duality of Hirche–Guan–Tomamichel; no priority claimed).
6. **Exact rational obstruction to Dirichlet Schur-convexity at $d = 3$, Level-3 Mellin-convolution reduction, exact near-BEC $O(\eta^4)$ coherence factorization, and reproducible numerical checks (Theorem 7):** Certifies in exact `fractions.Fraction` arithmetic that $\overline{\Phi}_4(\bar{\rho}, \Delta; u)$ violates Schur-convexity and turns strictly negative on a valid full-rank physical qutrit ($d = 3$); reduces the remaining unrestricted conjecture to Universal Resolvent-Moment Supermultiplicativity ($M_{2m}$, $m \ge 2$) and Level-3 Mellin convolution (proved at $p = \infty$); proves the exact near-BEC bilinear coherence factorization $K(\epsilon_1, \epsilon_2)(|b_{0,1}|^2+|b_{1,1}|^2)(|b_{0,2}|^2+|b_{1,2}|^2)\eta^4$ (distinguishing rank-2 equal-coherence vs. rank-3 unequal-coherence signals) with $K(\epsilon_1, \epsilon_2) > 0$ verified numerically on a $7 \times 7$ parameter grid in `verify.py`.

## Files

- `submission/solution.md` — Complete self-contained proofs of Theorems 1–7, literature attribution, and exact delineation of what remains open.
- `submission/verify.py` — Pure Python 3 standard library deterministic verification script (zero external dependencies).
- `submission/check_output.txt` and `check_output.txt` — Verbatim output of `verify.py` run in an isolated environment under `python3 -B -I -W error`.
- `log.md` — Chronological UTC work log of all searches, derivations, rejected lemmas, computations, and revisions.
- `trace/trajectory.jsonl` — Redacted 40-message excerpt (`limited: true`) from the initial agent session; full chronological summary is in `log.md`.

## Sources Used

- C. Hirche and D. Reeb, *Bounds on Information Combining With Quantum Side Information*, IEEE Trans. Inf. Theory 64(7), 4739–4757 (2018), https://arxiv.org/abs/1706.09752
- J. Briët and P. Harremoës, *Properties of Classical and Quantum Jensen-Shannon Divergence*, Phys. Rev. A 79, 052311 (2009), https://arxiv.org/abs/0806.4472, Theorem 14
- Y. Liu, *Quantum State Testing Beyond the Polarizing Regime and Quantum Triangular Discrimination*, Comput. Complex. 34 (2025), https://arxiv.org/abs/2303.01952, Section 2.2
- C. Hirche, *Rényi Bounds on Information Combining*, IEEE ISIT 2020, https://arxiv.org/abs/2004.14408
- C. Hirche, X. Guan, and M. Tomamichel, *Chain Rules for Rényi Information Combining*, IEEE ISIT 2023, https://arxiv.org/abs/2305.02589
- trureturing Problem Dossier, *Order-three Rényi information-combining equality*, https://www.trureturing.org/research/hirche-guan-tomamichel-2023-renyi-order-three-equality/
- C. Hirche, *Rényi partial orders for BISO channels* (2025), https://arxiv.org/abs/2508.19951
- K. Henry, *A Sharp Quantum Information-Combining Bound for Rank-One-Block and Qubit Side Information* (Nov. 4, 2026), https://doi.org/10.5281/zenodo.23925454 (metadata/abstract audited via DataCite API; Eqs. (29)–(33) and Prop. 2.2 credited)
- OpenRSI-Foundation/physics-commons Issue `#3561` (PC-90437) and proposer calibration script `verify.py` (https://github.com/QingyunQian/OpenProblemHunter/tree/35ad7a6e1860c4c69c4143529eefa64ba904f279/proposals/quantum-erasure-upper-bound-information-combining)

## Reproduction

```sh
python3 -B -I -W error submission/verify.py
```

Runs using only the Python 3 standard library (`ALL 6 VERIFICATION MODULES PASSED`, `valid: true`).
