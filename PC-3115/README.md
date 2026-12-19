# PC-3115: Sharp Semiclassical Bounds for Sublinear Dirichlet Riesz Means

## Summary

This directory contains a complete mathematical proof manuscript and standalone outward-rounded 40-digit interval-arithmetic (`mpmath.iv`) verifier establishing two complementary rigorous partial results for **Physics Commons PC-3115**:

1. **First explicit certified sublinear exponents $\sigma_*(d) < 1$ for all bounded convex domains in $\mathbb{R}^d$ ($d = 2, 3, 4, 5, 6$),** replacing the existential non-explicit constant of Frank–Larson (`arXiv:2410.04769`):
   - $d = 2$: $\sigma_*(2) = 1 - 3.0 \times 10^{-8}$ (two-term Weyl remainder exponent $-1/3$, improving $-1/11$ by $3.67\times$)
   - $d = 3$: $\sigma_*(3) = 1 - 1.3 \times 10^{-10}$ (two-term Weyl remainder exponent $-1/4$, improving $-1/11$ by $2.75\times$)
   - $d = 4$: $\sigma_*(4) = 1 - 3.2 \times 10^{-11}$ (remainder exponent $-1/4$)
   - $d = 5$: $\sigma_*(5) = 1 - 7.0 \times 10^{-12}$ (remainder exponent $-1/4$)
   - $d = 6$: $\sigma_*(6) = 1 - 1.7 \times 10^{-12}$ (remainder exponent $-1/4$)
   - **Corollaries (Laptev lifting):** Convex prisms $\Omega_{\mathrm{conv}} \times (0, L) \subset \mathbb{R}^{d+1}$ obey the sharp bound down to $\sigma \ge \frac{1}{2} - \varepsilon_*(d) < \frac{1}{2}$, and arbitrary non-convex Cartesian products $\Omega_{\mathrm{conv}} \times U \subset \mathbb{R}^{d+m}$ (for any bounded open set $U \subset \mathbb{R}^m$) obey the sharp bound for all $\sigma \ge \sigma_*(d)$.

2. **Universal low-to-moderate energy sharp sublinear thresholds for all bounded open sets (zero convexity assumption)** in $d = 2, 3, 4$ using only Faber–Krahn, Krahn–Szegő, and Berezin–Li–Yau (reaching $E = \Lambda |\Omega|^{2/d} \le 71.85$ in $d = 2$, $63.23$ in $d = 3$, and $66.63$ in $d = 4$ at $\sigma = 0.99$).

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
