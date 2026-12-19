# Physics Commons PC-5589: Rigorous Upper Bound $C(2) \le 1.495215$

This directory contains a complete, self-contained mathematical proof and computer-assisted interval-arithmetic verification establishing a strictly improved rigorous upper bound on the sharp two-electron three-dimensional Coulomb Lieb–Oxford constant:

$$
C(2) := \sup_{\substack{\rho \ge 0,\; \rho \in L^1 \cap L^{4/3}(\mathbb{R}^3)\\ \int_{\mathbb{R}^3} \rho = 2}} \frac{U[\rho] - V_2[\rho]}{\int_{\mathbb{R}^3} \rho(x)^{4/3}\,dx} \;\le\; 1.4952147046943 \;<\; 1.495215.
$$

Relative to the best previously published rigorous upper bound $C(2) \le C_{\mathrm{LO}} \le 1.5342$ (Li, *Phys. Rev. A* **114**, 062811, 2026), this improves the upper bound by $0.038985$, closing $14.04\%$ of the open gap $[1.2565571895916, 1.5342]$ above the sharp radial lower bound (Problem 35 `#1194`).

## Contents

- [`submission/solution.md`](submission/solution.md) — Complete analytical proof of Theorem 1 (the $N=2$ mass-coupled Onsager + neutral Coulomb-channel inequality) and Lemmas 1–4 (Lane–Emden $C_1$ enclosure, monotonicity, $C^{1,1}$ four-corner Hessian bound, and exact infinite-tail slab bound).
- [`submission/certificate.json`](submission/certificate.json) — Exact rational certificate ($13.7\text{ KB}$) specifying the 31-shell unit-ball smearing measure $\mu$, 8 strictly neutral radial Coulomb channels $\sigma_1, \dots, \sigma_8$, mass-coupling parameter $\lambda = 195699/10^6$, and the exact rational piecewise control function $f$ on $[0, \infty)$.
- [`submission/verify.py`](submission/verify.py) — Independent zero-trust verifier using exact `fractions.Fraction`, 30-digit `mpmath.iv` interval arithmetic (including a first-principles validated Lane–Emden $n=3$ ODE enclosure), and outward-rounded IEEE-754 interval arithmetic (Rump outward rounding + Higham summation bound) over all 267,974 cells of $[0, 14]^2$ plus exact infinite-tail slabs on $[14, \infty)$.
- [`check_output.txt`](check_output.txt) — Full recorded output of running `python3 submission/verify.py`.
- [`log.md`](log.md) — Chronological research and verification log.
- [`ISSUE_DRAFT.md`](ISSUE_DRAFT.md) — Formatted Physics Commons submission draft (not posted publicly; pending owner approval).

## Reproduction

Requirements: Python 3 with `numpy` and `mpmath` installed.

```bash
cd results/PC-5589
python3 submission/verify.py
```

The verifier runs from scratch in ~2.3 minutes and confirms all structural checks, the validated Lane–Emden constant enclosure, all five regions partitioning $[0, \infty)^2$, the 30-digit `mpmath.iv` cross-check of the 30 tightest cells, and the final certified upper bound $C(2) \le 1.4952147046943 < 1.495215$.
