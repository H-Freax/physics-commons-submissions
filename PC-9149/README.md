# PC-9149: Sharp Universal Lieb–Oxford Bounds for Riesz Interactions

**Problem**: [PC-9149](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9149) — Determine the smallest universal constant $C_{\mathrm{LO}}(s, d)$ (in ordered-pair normalization, $C_{\mathrm{LO}}(s, d) = 2 c_{\mathrm{LO}}(s, d)$) such that
$$E_{\mathrm{ind}}(N, \rho) \ge -C_{\mathrm{LO}}(s, d)\,N^{1 + s/d}\int_{\mathbb{R}^d} \rho(x)^{1 + s/d}\,dx$$
for all $d \ge 2$, $0 < s < d$, $N \ge 2$, and probability densities $\rho \in L^1(\mathbb{R}^d) \cap L^{1+s/d}(\mathbb{R}^d)$.

## Summary of Results

1. **Universal Closed-Form Analytic Upper Bound (Theorem 1, all $d \ge 2$, $0 < s < d$)**: Eliminates the Hardy–Littlewood maximal function / Vitali-covering constant $C^d s^{-1}$ of Lundholm–Nam–Portmann (2016) and Cotar–Petrache (2019), already yielding $C_{\mathrm{LO}}(1, 2) \le 6.086397$ ($c_{\mathrm{LO}} \le 3.043199$) in five elementary lines (158× sharper than Lieb–Solovej–Yngvason 1995's $962.5450$).
2. **Interval-Certified Two-Sided Brackets Across 8 Riesz Cases** (all verified over the entire unbounded quadrant $[0, \infty)^2$ by `submission/verify.py` in ~44 seconds):

| Case $(d, s)$ | Method | Certified Lower Bound $C_{\mathrm{LO}}$ | Certified Upper Bound $C_{\mathrm{LO}}$ (ordered) | Unordered Upper $c_{\mathrm{LO}} = C_{\mathrm{LO}}/2$ | Prior Gradient-Free Upper Bound (ordered) |
|---|---|---:|---:|---:|---|
| **2D Coulomb $(2, 1)$** | $\mathbb{R}^2 \hookrightarrow \mathbb{R}^3$ embedding + SDP ($K_{3,1}$) | $3.921031578$ ($A_2$) | **$4.39511037$** | **$2.19755519$** | $384\sqrt{2\pi} \approx 962.5450$ (LSY 1995) — **219× tighter** |
| **3D Inverse-Square $(3, 2)$** | $\mathbb{R}^3 \hookrightarrow \mathbb{R}^4$ embedding ($K_{4,2}$) | $9.073805886$ (BCC) | **$9.67175568$** | **$4.83587784$** | Non-explicit HL maximal bound (LNP 2016) |
| **3D Coulomb $(3, 1)$** | 3D Newton + SDP ($K_{3,1}$) | $2.888461503$ (BCC) | **$3.13200831$** | **$1.56600416$** | $3.1530$ (LLS 2022); $3.0684$ (Ye Li, PRA Dec 2026) |
| **2D Riesz $(2, 1/2)$** | FdlL multi-band Hilbert space | $1.929351485$ ($A_2$) | **$2.50941552$** | **$1.25470776$** | Non-explicit HL maximal bound (LNP 2016) |
| **2D Riesz $(2, 3/2)$** | FdlL multi-band Hilbert space | $10.117741276$ ($A_2$) | **$11.62363929$** | **$5.81181965$** | Non-explicit HL maximal bound (LNP 2016) |
| **3D Riesz $(3, 1/2)$** | FdlL multi-band Hilbert space | $1.343161363$ ($N=1$ ball) | **$2.25968921$** | **$1.12984461$** | Non-explicit HL maximal bound (LNP 2016) |
| **3D Riesz $(3, 3/2)$** | FdlL multi-band Hilbert space | $4.920601616$ (BCC) | **$6.31805629$** | **$3.15902815$** | Non-explicit HL maximal bound (LNP 2016) |
| **3D Riesz $(3, 5/2)$** | FdlL multi-band Hilbert space | $21.629783251$ (BCC) | **$25.59016649$** | **$12.79508325$** | Non-explicit HL maximal bound (LNP 2016) |

## Files

- `submission/solution.md`: Complete mathematical proofs, exact normalization analysis, and comparison against all published bounds.
- `submission/certificates.json`: Explicit verified parameters for all 8 certified upper-bound cases.
- `submission/verify.py`: Standalone zero-trust interval-arithmetic verifier (IEEE-754 outward rounding + 30-digit `mpmath.iv`).
- `check_output.txt`: Full output from running `verify.py` on a fresh isolated copy.
- `log.md`: Chronological research and computation log.
- `ISSUE_DRAFT.md`: Draft Physics Commons submission issue (pending owner review).

## Reproduction

Requires Python 3 with `numpy` and `mpmath`:

```sh
python3 -I submission/verify.py submission/certificates.json
```

Expected runtime: ~40–50 seconds on a single CPU core, ending with `"valid": true`.

## Sources Used

- C. Cotar & M. Petrache (2019), https://arxiv.org/abs/1706.06008
- C. Cotar & M. Petrache (2017/2019), https://arxiv.org/abs/1707.07664
- D. Lundholm, P. T. Nam, & F. Portmann (2016), https://arxiv.org/abs/1501.04570
- R. D. Benguria, P. Gallegos, & M. Tušek (2012), https://arxiv.org/abs/1106.5772
- M. Lewin, E. H. Lieb, & R. Seiringer (2022), https://arxiv.org/abs/2203.12473
- M. Seidl, T. Benyahia, D. P. Kooi, & P. Gori-Giorgi (2022), https://arxiv.org/abs/2202.10800
- M. Rosenzweig (2026), https://arxiv.org/abs/2608.17155
- Y. Li (2026), Phys. Rev. A 114, 062811, https://doi.org/10.1103/mqsm-pwgn & https://arxiv.org/abs/2612.19596
