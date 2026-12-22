# PC-3115: Sharp Semiclassical Bounds for Sublinear Dirichlet Riesz Means

## Summary

This directory contains a complete mathematical proof manuscript and standalone outward-rounded 40-digit interval-arithmetic (`mpmath.iv`) verifier establishing two complementary rigorous partial results for **Physics Commons PC-3115**:

1. **First explicit numerical, interval-certified sublinear exponents $\sigma_*(d) < 1$ for all bounded convex domains in higher dimensions $d = 3, 4, 5, 6$** (quantifying the effective-in-principle result of Frank–Larson `arXiv:2410.04769`, Remark 1.3(b), in dimensions where Tang–Wang `arXiv:2610.13139v1` Theorem 1.2 does not apply), together with improved quantitative two-term Weyl remainder exponents at $\gamma = 1$ ($-1/3$ in $d = 2$ and $-1/4$ in $d \ge 3$):
   - $d = 3$: $\sigma_*(3) = 1 - 5.0 \times 10^{-11}$ (two-term Weyl remainder exponent $-1/4$, improving $-1/11$ by $2.75\times$)
   - $d = 4$: $\sigma_*(4) = 1 - 4.0 \times 10^{-12}$ (remainder exponent $-1/4$)
   - $d = 5$: $\sigma_*(5) = 1 - 5.5 \times 10^{-13}$ (remainder exponent $-1/4$)
   - $d = 6$: $\sigma_*(6) = 1 - 8.0 \times 10^{-14}$ (remainder exponent $-1/4$)
   - $d = 2$: self-contained quantitative two-term Weyl remainder exponent $-1/3$ ($3.67\times$ over $-1/11$) and elementary certified $\sigma_*(2) = 1 - 8.0 \times 10^{-9}$ (explicitly noting that Tang–Wang `arXiv:2610.13139v1` Theorem 1.2 establishes the stronger strict counting bound $\sigma = 0$ for all bounded simply connected planar domains, subsuming planar convex domains and their products).
   - **Corollaries (Laptev lifting, $d \in \{3, 4, 5, 6\}$):** Higher-dimensional convex prisms $\Omega_{\mathrm{conv}} \times (0, L) \subset \mathbb{R}^{d+1}$ ($\mathbb{R}^4, \dots, \mathbb{R}^7$) obey the sharp bound down to $\sigma \ge \frac{1}{2} - \varepsilon_*(d) < \frac{1}{2}$, and arbitrary non-convex Cartesian products $\Omega_{\mathrm{conv}} \times U \subset \mathbb{R}^{d+m}$ (for any bounded open set $U \subset \mathbb{R}^m$) obey the sharp bound for all $\sigma \ge \sigma_*(d)$.

2. **Universal low-to-moderate energy sharp sublinear thresholds for all bounded open sets at smaller/moderate $\sigma$ (zero convexity and zero simple-connectivity assumption)** in $d = 2, 3, 4$ (covering multiply connected and disconnected planar domains outside Tang–Wang Theorem 1.2 as well as all open sets in $d = 3, 4$) using only Faber–Krahn, Krahn–Szegő, and Berezin–Li–Yau: while Wang & Xie (`arXiv:2611.01741v2`, Eqs. 1.7 & 1.10) + Young extrapolation already gives stronger thresholds near $\sigma \to 1^-$ ($E \le 434.65, 472.99, 484.49$ at $\sigma = 0.99$ vs. our $71.85, 63.23, 66.63$), Theorem 5 yields genuine $1.3\times$–$8.6\times$ improvements at $\sigma \in \{0.50, 0.75, 0.90\}$ across all three dimensions (e.g., at $\sigma = 0.50$: $39.80, 44.03, 49.46$ vs. $4.58, 5.45, 5.91$; at $\sigma = 0.90$: $62.90, 56.90, 61.05$ vs. $39.24, 43.28, 44.71$).

## File Inventory

| File | Description |
| :--- | :--- |
| `submission/solution.md` | Complete, self-contained mathematical proof manuscript (Theorems 1–5, all lemmas, certified constant tables, falsification controls, and references). |
| `submission/verify.py` | Standalone outward-rounded 40-digit `mpmath.iv` interval verifier certifying every analytical constant, monotonicity condition, exact-spectrum validation, and negative control. |
| `check_output.txt` | Exact captured stdout and `VERDICT_JSON` from a clean isolated run of `submission/verify.py`. |
| `log.md` | Timestamped research, derivation, and verification log. |
| `ISSUE_DRAFT.md` | Ready-to-review GitHub issue submission formatted to `.github/ISSUE_TEMPLATE/submit-solution.yml`. |
| `README.md` | This overview and reproduction guide. |

## Reproduction Instructions

### Requirements
- Python 3.9+
- `mpmath` (verified with `mpmath 1.3.0`)

### Running the Verifier
Run in a clean isolated environment with bytecode caching disabled and isolated mode enabled:

```bash
python3 -B -I submission/verify.py
```

Expected runtime is ~11–15 seconds on a standard CPU. The script exits with status `0` and prints a final `VERDICT_JSON: {...}` line with `"status": "PASS"` and `"negative_controls_passed": true`.
