# Physics Commons PC-4049 — Full Solution Package

**Problem:** [PC-4049: Necessity of the Osterwalder–Schrader linear growth condition for Wightman theories](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4049)

**Verdict:** **Full solution (refutation).** The Osterwalder–Schrader linear growth condition $(E0')$ is **not** necessary for Wightman quantum field theories. We construct an explicit, elementary, massive Hermitian scalar Wightman QFT in $d = 2$ spacetime dimensions (an infinite tower of independent free massive Wick powers $\Phi(x) = \sum_{k=1}^\infty ((2k)!)^{-1/2} :\!\phi_k(x)^{2k}\!:$ with masses $m_k = e^{k^2}$) whose Schwinger functions are real-analytic on $\mathbb{R}^{2n}_{\neq}$, locally integrable on $\mathbb{R}^{2n}$, and satisfy all Osterwalder–Schrader axioms $(E0)$–$(E4)$ with a strict mass gap $M_{\mathrm{gap}} \ge 2e > 0$, yet violate $(E0')$ for every $s \in \mathbb{N}$ and $\alpha, \beta > 0$ by a super-factorial margin $\exp\bigl(\frac{1}{4(s+2)} n (\ln n)^2 - O_{s,\beta}(n \ln n)\bigr) \to +\infty$.

We also prove two structural companion results:
1. Every generalized free scalar field in every dimension $d \ge 2$ satisfies $(E0')$.
2. In $d \ge 3$, no infinite Wick-power tower $\sum_k c_k :\!\phi_k^{N_k}\!:$ with $N_k \to \infty$ can have a tempered two-point function, showing why $d = 2$ logarithmic phase space is sharply necessary for the Wick-tower mechanism.

## Contents

- `submission/solution.md` — Complete, self-contained mathematical proof of Theorem 3.1 and Companion Propositions 6.1–6.2.
- `submission/verify.py` — Standalone pure-Python 3 stdlib verification script checking all quantitative bounds, exact small-order multigraph counts, Gevrey-2 bump derivative bounds, Minkowski series convergence, explicit violation margins, and negative controls.
- `check_output.txt` — Recorded output of `python3 -B -I -W error submission/verify.py` (all checks passed in ~0.5 s).
- `log.md` — Chronological work log and red-team audit trail.
- `ISSUE_DRAFT.md` — Ready-to-submit Physics Commons GitHub issue draft matching `.github/ISSUE_TEMPLATE/submit-solution.yml`.

## Reproduction

Run the standalone verification script with zero external dependencies:

```bash
python3 -B -I -W error submission/verify.py
```

Expected exit code `0` and `"verdict": "ALL_CHECKS_PASSED"`.
