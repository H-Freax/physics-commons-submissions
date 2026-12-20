# PC-90437: Analytic Advances, Unconditional All-Dimensions Bounds, Exact Order-3 Rényi Identities, and Structural Reductions for Hirche–Reeb Conjecture VII.2

## Summary of Results

For Physics Commons problem **PC-90437** (OpenRSI-Foundation/physics-commons#3561 — Hirche & Reeb, *IEEE Trans. Inf. Theory* 64(7), 4739–4757, 2018, Conjecture VII.2), we establish a **rigorous partial resolution and substantial improvement of the published record** strictly beyond Hirche–Reeb (2018), Hirche–Guan–Tomamichel (2023), and Henry (Nov. 2026):

1. **First nontrivial unconditional all-dimensions upper bound (Theorem 3):** For **every** pair of finite dimensions $d_1, d_2 \ge 1$ and arbitrary noncommuting, rank-deficient density matrices $\rho_0^{(i)}, \rho_1^{(i)} \in \mathcal{D}(\mathbb{C}^{d_i})$ with $s_i = H(X_i \mid B_i)$,
   $$H(X_1 \oplus X_2 \mid B_1 B_2) \le \min\!\left\{ s_1 + s_2,\; h_2\!\left(\frac{1 - \sqrt{(1-s_1)(1-s_2)}}{2}\right),\; s_1 + s_2 - 1 + h_2\!\left(\frac{1 - \sqrt{s_1 s_2}}{2}\right) \right\}.$$
   At the symmetric benchmark $s_1 = s_2 = 0.5$ bits, this improves the prior published all-dimensions bound from $1.000000$ bits (trivial SSA) to **$h_2(1/4) = 0.8112781245$ bits**, closing **$75.49\%$** of the $0.25$-bit gap to the conjectured $0.750000$ bits.
2. **Universal resolvent-moment monotonicity, power lower bound, sharp Holevo–BKM sandwich, and $M_2$ supermultiplicativity (Theorems 1–2):** Proves $I(X : B) = \sum_{m=1}^\infty w_m M_{2m}(\bar{\rho}, \Delta)$, $M_{2m+2} \le \kappa^2 M_{2m}$, $M_{2m} \ge M_2^m$, $1 - h_2(\frac{1-\sqrt{M_2}}{2}) \le I(W) \le c(\kappa) M_2 \le M_2$, and $M_2(A\otimes B, X\otimes Y) \ge M_2(A, X) M_2(B, Y)$ for all $d_1, d_2 \ge 1$ via double integration by parts, Chebyshev/Hölder inequalities, and the Weierstrass infinite product of $\sinh t / t$.
3. **Unconditional proof of Conjecture VII.2 in arbitrary-dimension noncommuting contractivity & dual regimes (Theorem 4):** Proves $H(X_1 \oplus X_2 \mid B_1 B_2) \le s_1 + s_2 - s_1 s_2$ for completely arbitrary finite dimensions $d_1, d_2 \ge 1$ and arbitrary higher-rank noncommuting signals whenever $c(\kappa_1) c(\kappa_2) \le \frac{1}{2\ln 2}$ (including all $\kappa_1, \kappa_2 \le \kappa_* \approx 0.8442728251$, i.e. $\rho_0^{(i)} \preceq 11.843\,\rho_1^{(i)}$ and vice versa) as well as in the dual high-distinguishability regime—strictly beyond Henry's (Nov. 2026) rank-one-block/qubit restrictions.
4. **Unconditional proof of Conjecture VII.2 for mixed classical / dual-classical direct sums $\times$ arbitrary finite-dimensional noncommuting $W_2$ (Theorem 5):** Extends Hirche–Reeb Remark VII.3 and Henry (Nov. 2026) to arbitrary direct sums of commuting and dual-classical (e.g., pure-state) blocks paired with an unrestricted noncommuting qudit $W_2$ of any dimension $d_2 \ge 1$.
5. **Exact order-$\alpha = 3$ sandwiched Rényi and order-$\alpha = 1/3$ Petz Rényi combining identities (Theorem 6):** Resolves in four lines the unproved remark of Hirche–Guan–Tomamichel (`arXiv:2305.02589`, Section V, p. 11).
6. **Exact rational obstruction to Dirichlet Schur-convexity at $d = 3$, Level-3 Mellin-convolution reduction, near-BEC perturbation analysis, and adversarial GPU evidence (Theorem 7):** Certifies in exact `fractions.Fraction` arithmetic that the symmetrized Dirichlet kernel $\overline{\Phi}_4(\bar{\rho}, \Delta; u)$ violates Schur-convexity and turns strictly negative on a valid full-rank physical qutrit ($d = 3$), pinpointing why Henry's method stops at $d = 2$; reduces the remaining unrestricted conjecture to Universal Resolvent-Moment Supermultiplicativity ($M_{2m}$, $m \ge 2$) and Level-3 Mellin convolution (proved at $p = \infty$); and confirms zero violations across $>13{,}500$ adversarial float64 GPU gradient-ascent trajectories up to $d = (6, 6)$.

## Files

- `submission/solution.md` — Complete self-contained proofs of Theorems 1–7 and exact delineation of what remains open.
- `submission/verify.py` — Pure Python 3 standard library deterministic verification script (zero external dependencies).
- `check_output.txt` — Verbatim output of `verify.py` run in an isolated environment under `python3 -B -I -W error`.
- `log.md` — Chronological UTC work log of all searches, derivations, rejected lemmas, and computations.
- `ISSUE_DRAFT.md` — Formatted Physics Commons solution submission draft.

## Sources Used

- C. Hirche and D. Reeb, *Bounds on Information Combining With Quantum Side Information*, IEEE Trans. Inf. Theory 64(7), 4739–4757 (2018), https://arxiv.org/abs/1706.09752
- C. Hirche, *Rényi Bounds on Information Combining*, IEEE ISIT 2020, https://arxiv.org/abs/2004.14408
- C. Hirche, X. Guan, and M. Tomamichel, *Chain Rules for Rényi Information Combining*, IEEE ISIT 2023, https://arxiv.org/abs/2305.02589
- C. Hirche, *Rényi partial orders for BISO channels* (2025), https://arxiv.org/abs/2508.19951
- K. Henry, *A Sharp Quantum Information-Combining Bound for Rank-One-Block and Qubit Side Information* (Nov. 4, 2026), https://doi.org/10.5281/zenodo.23925454 (metadata/abstract audited via DataCite API)
- OpenRSI-Foundation/physics-commons Issue `#3561` (PC-90437) and proposer calibration script `verify.py` (https://github.com/QingyunQian/OpenProblemHunter/tree/35ad7a6e1860c4c69c4143529eefa64ba904f279/proposals/quantum-erasure-upper-bound-information-combining)

## Reproduction

```sh
python3 -B -I -W error submission/verify.py
```

Expected runtime: ~1.6 s using only the Python 3 standard library (`ALL 6 VERIFICATION MODULES PASSED`, `valid: true`).
