# Physics Commons PC-4049 — Full Solution Package (Revision 1)

**Problem:** [PC-4049: Necessity of the Osterwalder–Schrader linear growth condition for Wightman theories](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4049)

**Verdict:** **Full solution (refutation).** The Osterwalder–Schrader linear growth condition $(E0')$ is **not** necessary for Wightman quantum field theories. We construct an explicit, elementary, massive Hermitian scalar Wightman QFT in $d = 2$ spacetime dimensions (an infinite tower of independent free massive Wick powers $\Phi(x) = \sum_{k=1}^\infty ((2k)!)^{-1/2} :\!\phi_k(x)^{2k}\!:$ with masses $m_k = e^{k^2}$) whose Schwinger functions are real-analytic on $\mathbb{R}^{2n}_{\neq}$, locally integrable on $\mathbb{R}^{2n}$, and satisfy all Osterwalder–Schrader axioms $(E0)$–$(E4)$ with a strict mass gap $M_{\mathrm{gap}} \ge 2e > 0$, yet violate $(E0')$ for every $s \in \mathbb{N}$ and $\alpha, \beta > 0$ by a super-factorial margin $\exp\bigl(\frac{1}{4(s+2)} n (\ln n)^2 - O_{s,\beta}(n \ln n)\bigr) \to +\infty$.

We also establish three structural companion results:
1. **Comparison with Jaffe (1965) and Smirnov–Soloviev (`arXiv:math-ph/0010001v3`, Section 1 & Eq. (12)) (Section 5.5, Proposition 5.2):** Explicitly proves that the single-field massive 2D Wick entire series $\varphi_{\mathrm{Wick}}(x) = \sum_{k=1}^\infty ((2k)!)^{-2} :\!\phi(x)^{2k}\!:$ already violates $(E0')$ via positive bipartite contractions at rate $\exp(c_0 n^{4/3} - O(n\ln n))$ while having sub-polynomial fixed-order Euclidean singularities $O_{n,\varepsilon}(\delta^{-\varepsilon})$, and isolates the precise new contributions of Theorem 3.1's independent-mass construction (decoupled Fock sectors with zero cross-degree contractions, temperedness under much slower coefficient decay $c_k = ((2k)!)^{-1/2}$ stabilized purely by mass separation $m_k = e^{k^2}$, and tunable UV scale separation dialing the $(E0')$ violation down to $\exp(\Omega_s(n(\ln n)^2))$).
2. **Generalized free fields (Proposition 6.1):** Every generalized free scalar field in every dimension $d \ge 2$ satisfies $(E0')$ (proved via a repaired individual pair-weight product + AM–GM estimate replacing the earlier summed weight bound).
3. **Dimensional obstruction (Proposition 6.2):** In $d \ge 3$, no infinite Wick-power tower $\sum_k c_k :\!\phi_k^{N_k}\!:$ with $N_k \to \infty$ can have a tempered two-point function, showing why $d = 2$ logarithmic phase space is sharply necessary for the Wick-tower mechanism.

## Contents

- `submission/solution.md` — Complete, self-contained mathematical proof of Theorem 3.1, Proposition 5.2, and Companion Propositions 6.1–6.2.
- `submission/verify.py` — Standalone pure-Python 3 stdlib verification script checking all 7 suites (Bessel bounds, multigraph counts, Gevrey-2 bump, Minkowski convergence, $(E0')$ violation margins, Proposition 6.1 counterexample & repaired product inequality + $d \ge 3$ obstruction, and Proposition 5.2 Jaffe / Smirnov–Soloviev Wick entire-series check).
- `submission/check_output.txt` and `check_output.txt` — Recorded output of `python3 -u -B -I -W error verify.py` run in a clean isolated temporary directory (all 7 checks passed in `0.30 s`, zero warnings).
- `log.md` — Chronological work log and revision audit trail.
- `trace/` — Redacted AI trajectory.
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md` — Revision 1 issue update and point-by-point referee response.

## Reproduction

Run the standalone verification script with zero external dependencies:

```bash
python3 -u -B -I -W error submission/verify.py
```

Expected exit code `0` and `"verdict": "ALL_CHECKS_PASSED"`.
