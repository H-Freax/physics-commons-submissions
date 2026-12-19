# PC-275: Explicit Two-Qubit Violations for Infinite Families of Proper Bipartite Bell Facets

**Problem:** [PC-275 — Can quantum correlations violate every proper bipartite Bell facet?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-275) (IQOQI Problem 26B)  
**Scope:** Major partial resolution (`partial result`) extending the published state of the art (`arXiv:1908.06669`, `arXiv:2004.07673`, `arXiv:2612.25647`).

## Main Theorems Proved

All proofs are completely self-contained in `submission/solution.md` and yield explicit projective violations on a single two-qubit maximally entangled state $|\Phi^+\rangle = \frac{1}{\sqrt{2}}(|00\rangle + |11\rangle)$ (with purely rational projector witnesses in $M_2(\mathbb{Q})$):

1. **Theorem 1 (Universal Two-Qubit Tied-Outcome Violation Criterion):** Closed-form exact violation $\min_\psi \langle\Phi^+|S|\Phi^+\rangle = \frac{1}{2}(C_B - \sqrt{C_B^2 + \Delta^2/4}) < 0$ (and rational witness $\frac{t(\Delta + 2C_B t)}{2(1+t^2)} < 0$) for any bipartite Bell inequality in any finite scenario possessing a tied-outcome pair with nonzero gauge-invariant cross-difference $\Delta$.
2. **Theorem 2 (Degree-2 Outcome Pairs & Complete Resolution of $\min(m_A, m_B) = 2$ with Arbitrary Outcomes):** Every proper bipartite Bell facet with at least one degree-2 outcome pair — and in particular **every proper facet in every scenario $(m_A, 2; \vec{d}_A, (d_1, d_2))$** (arbitrary $m_A \ge 2$ and arbitrary finite outcome counts $\vec{d}_A, d_1, d_2 \ge 2$) — admits an explicit $|\Phi^+\rangle$ violation. Strictly generalizes Pironio (2005) and Yang–Yang (`arXiv:2612.25647`, Dec 2026, which required $d_1 = 2$).
3. **Theorem 3 (Binary-Setting Tie-Dimension Criterion):** Every proper bipartite Bell facet in any finite scenario $(m_A, m_B; \vec{d}_A, \vec{d}_B)$ having at least one active binary setting $x$ with tie-space dimension $d_x < |N_A(x)|$ (in particular, any unsplittable/terminal binary setting $d_x = 1$, on either party) admits an explicit $|\Phi^+\rangle$ violation.
4. **Theorem 4 (Complete Unconditional Resolution of $(3, m_B; (2, 2, 2), \vec{d}_B)$ and $(4, m_B; 2, 2)$):** Every proper facet in every scenario $(3, m_B; (2, 2, 2), \vec{d}_B)$ (arbitrary $m_B \ge 2$ and arbitrary finite outcomes $\vec{d}_B$) and every binary-outcome scenario $(m_A, m_B; 2, 2)$ with $\min(m_A, m_B) \le 4$ admits an explicit $|\Phi^+\rangle$ violation.
5. **Theorem 5 (Exact Sub-XOR Reduction & Pair-Hessian Obstruction):** Structural necessary conditions on any hypothetical counterexample in any finite bipartite scenario (every tight pair $(u, v)$ induces a no-advantage sub-XOR game $\Phi_{u,v}$ and PSD pair Hessian $H_{u,v}(\theta) \succeq 0$; in binary scenarios, any counterexample requires $\min(m_A, m_B) \ge 5$, $|N_A(x)| \ge 3$, $d_x \ge |N_A(x)|$, and symmetrically for Bob).

## Reproduction Instructions

`submission/verify.py` uses only the Python 3 standard library (`fractions.Fraction`, exact rational arithmetic, zero external dependencies) and runs in $< 1$ second:

```bash
python3 -B -I submission/verify.py
```

The final line outputs `VERDICT_JSON: {...}` confirming `status: "PASS"`, `certified_proper_facets: 12`, `lemma_checks_passed: true`, and `negative_controls_passed: 4`.

## File Inventory

- `README.md` — this summary and reproduction guide.
- `log.md` — timestamped research, proof development, and verification log.
- `submission/solution.md` — complete, self-contained mathematical manuscript with full proofs of Lemmas 2.1–2.3 and Theorems 1–5.
- `submission/verify.py` — standalone pure-stdlib exact-rational verifier (12 proper bipartite facets, proof-lemma checks, and 4 negative/falsification controls including tripartite GYNI).
- `check_output.txt` — exact stdout from running `python3 -B -I verify.py` on a clean isolated copy.
- `ISSUE_DRAFT.md` — Physics Commons solution submission draft formatted to `submit-solution.yml`.
