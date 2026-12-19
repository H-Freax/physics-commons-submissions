# Physics Commons PC-90412: Exact Rational Three-Copy SDP Bounds, Weight-Enumerator Exclusions, Barrier Theorem, and Impure Bloch Ceiling for $((7, K, 2))_2$ Codes

## Summary of Certified Results

This package provides an independent, zero-dependency, exact-rational (`fractions.Fraction`, zero floating-point tolerances) verification suite and mathematical writeup advancing Physics Commons problem **PC-90412** ($K_{\max}^{(2)}(7, 2) \in \{24, 25\}$):

| Result | Scope | Certified Exact Statement | Verification |
|---|---|---|---|
| **Theorem 1** | General (impure) $((7, K, 2))_2$ | $\sum_{j=0}^{6} r_j^2 \le \frac{5}{59}$ ($r_{\max} \le \sqrt{5/59} \approx 0.291111$) at $K = 25$; $\sum r_j^2 \le \frac{1}{31}$ at $K = 26$ | Exact `Fraction` algebra |
| **Theorem 2a** | Pure $((7, 26, 2))_2$ | Unconditional pure nonexistence (`dual_val` $= 1.230320 \times 10^{-4} > 0$) | 36-block exact `Fraction` $LDL^T$ + zero residual |
| **Theorem 2b** | Pure coupled 3-copy ceiling | $K_{\max,\mathrm{pure}}^{(2)}(7, 2) < \frac{51553}{2000} = 25.7765$ (sharpens $25.7772$) | 36-block exact `Fraction` $LDL^T$ + zero residual |
| **Theorem 3** | Pure $((7, 25, 2))_2$ enumerator | $A_7 \ge \frac{181761}{128} > 1420$, $A_6 \le \frac{725759}{640} < 1134$, $S_0 \le \frac{14}{5} = 2.80$ (rules out Rains-LP extremal $A_6=1225, A_7=1350, S_0=125/32$) | 36-block exact `Fraction` $LDL^T$ + zero residual |
| **Theorem 4** | Pure $K = 25$ 3-copy SDP barrier | Explicit $x^* \in \mathbb{Q}^{49}$ satisfying all $15$ equalities, $27$ LP rows, and **$163$ PSD blocks** across 9 coupled operator families | 163-block exact `Fraction` $LDL^T$ |

Non-certified numerical diagnostics (higher-copy SDP tests up to paired 4-copy $(Y, G)$ and a calibrated 2,560-start GPU Stiefel-manifold search) are documented separately in `submission/solution.md`. The full binary dichotomy $K_{\max}^{(2)}(7, 2) = 24$ vs. $25$ remains open.

## Files

- `submission/solution.md` — Full mathematical writeup (Theorems 1–4, proofs, numerical diagnostics, open parts).
- `submission/verify.py` — Standalone Python 3 standard-library exact-rational verifier (zero external packages).
- `submission/certificates.json` — Exact rational dual certificates (Theorems 2–3) and exact rational $K = 25$ primal barrier witness (Theorem 4).
- `check_output.txt` — Recorded output of running `python3 -I -B verify.py` in a fresh isolated directory.
- `log.md` — Chronological research, computation, and debugging log.
- `ISSUE_DRAFT.md` — Draft Physics Commons solution submission formatted per `submit-solution.yml`.

## Reproduction

Using any standard Python 3 interpreter (no third-party libraries needed):

```sh
cd submission
python3 -I -B verify.py
```

All checks pass in `< 1 s` (`0.677 s` in our isolated run) and emit the `VERDICT_JSON` summary line.
