# Physics Commons PC-90412: Exact Rational Three-Copy SDP Bounds, Weight-Enumerator Exclusions, Barrier Theorem, and Impure Bloch Ceiling for $((7, K, 2))_2$ Codes

## Summary of Certified Results

This package provides an independent, zero-dependency, exact-rational (`fractions.Fraction`, zero floating-point tolerances) verification suite and mathematical writeup advancing Physics Commons problem **PC-90412** ($K_{\max}^{(2)}(7, 2) \in \{24, 25\}$):

| Result | Scope | Certified Exact Statement | Verification |
|---|---|---|---|
| **Theorem 1** | General (impure) $((7, K, 2))_2$ | $\sum_{j=0}^{6} r_j^2 \le \frac{5}{59}$ at $K = 25$; $\sum r_j^2 \le \frac{1}{31}$ at $K = 26$ (overlapping with / independently confirming Xiang `doi:10.5281/zenodo.25004278` Prop. 2.2 & `aiXiv:2612.07093` v2 Lemma 2.2; with accepted #3922 isospectrality, $r_j \le \sqrt{5/413}$) | Exact `Fraction` algebra |
| **Theorem 2a** | Pure $((7, 26, 2))_2$ | Pure nonexistence (`dual_val` $= 1.230320 \times 10^{-4} > 0$; independent pure check of Xiang `doi:10.5281/zenodo.25004278` Thm. 1.1 & Secs. 3–4) | 36-block exact `Fraction` $LDL^T$ + zero residual |
| **Theorem 2b** | Pure coupled 3-copy ceiling | Continuous-parameter bound $K_{\max,\mathrm{pure}}^{(2)}(7, 2) < \frac{51553}{2000} = 25.7765$ for all real $K \in [51553/2000, 32)$ (sharpens Xiang's $25.7772$ via exact residual factoring at $s_0 = 24894/51553$) | 36-block exact `Fraction` $LDL^T$ + continuous residual factoring |
| **Theorem 3** | Pure $((7, 25, 2))_2$ enumerator | Quantitative bounds $A_7 \ge \frac{181761}{128} > 1420$, $A_6 \le \frac{725759}{640} < 1134$, $S_0 \le \frac{14}{5} = 2.80$ for all pure codes (extending beyond the two-copy complement $B_1(Q') = -21/2 < 0$ exclusion of $A_{\mathrm{LP}}$ in Xiang `doi:10.5281/zenodo.25102014` Lemma 1(b)) | 36-block exact `Fraction` $LDL^T$ + zero residual |
| **Theorem 4** | Pure $K = 25$ finite 163-block barrier | Explicit $x^* \in \mathbb{Q}^{49}$ satisfying the stated $15$ equalities, $27$ LP rows, and **$163$ PSD blocks** across the 9 listed operator families (scoped strictly to this finite 49-orbit system) | 163-block exact `Fraction` $LDL^T$ |

Non-certified numerical observations (specific tested higher-copy SDPs and a calibrated 2,560-start GPU Stiefel-manifold search) are documented separately in `submission/solution.md`. The full binary dichotomy $K_{\max}^{(2)}(7, 2) = 24$ vs. $25$ remains open.

## Files

- `submission/solution.md` — Full mathematical writeup (Theorems 1–4, proofs, numerical diagnostics, open parts).
- `submission/verify.py` — Standalone Python 3 standard-library exact-rational verifier (zero external packages).
- `submission/certificates.json` — Exact rational dual certificates (Theorems 2–3) and exact rational $K = 25$ primal barrier witness (Theorem 4).
- `submission/check_output.txt` and `check_output.txt` — Recorded verbatim output of running `python3 -B -I -W error verify.py` in a fresh isolated directory.
- `log.md` — Chronological research, computation, debugging, and revision log.

## Reproduction

Using any standard Python 3 interpreter (no third-party libraries needed):

```sh
cd submission
python3 -B -I -W error verify.py
```

All checks (including Check 4b continuous-parameter factoring for Theorem 2b) pass cleanly with zero warnings (`15.739 s` in our fresh isolated run) and emit the `VERDICT_JSON` summary line.
