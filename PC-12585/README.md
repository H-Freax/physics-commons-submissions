# Physics Commons PC-12585 — Restricted Extended-Delsarte Barriers, Fourth-Moment LP Exactness, and Polynomial-Factor 3-Point Separation

**Problem:** [PC-12585 (PC-012585)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12585) — *Sharp exponential growth rates for high-dimensional spherical codes*

## Overview of Results

Building on Andrew Salmon's exact asymptotic two-point Delsarte LP rate $F_{\mathrm S}(s)$ (`arXiv:2610.21263`), accepted Physics Commons issue `#4034` (which established the overlapping elliptic calculus and cap-projection results for $F_{\mathrm S}(s)$), classical degree-3 Levenshtein data and all-degree optimality theory (Boyvalenkov–Kazakov 1995, Eq. (4), pp. 235–236, and Theorem 4; Boumova 2002, Theorem 3.3.1), Barg–Musin (`arXiv:math/0606734`), Bachoc–Vallentin (`arXiv:math/0608426`), and Balla (`arXiv:2305.19047`, Theorem 1 and Corollary 2), `submission/solution.md` establishes:

1. **Analytic Elliptic Prerequisites & Non-Circular Strict Shannon Comparison (Section 2, Lemmas 2.1–2.2, Theorem 1):**
   - Self-contained analytic prerequisites crediting accepted issue `#4034` for the overlapping elliptic differential law, strict convexity, cap-defect monotonicity, global cap-projection obstruction, and boundary expansions, with a repaired strictly decreasing involution proof ($\tan\sigma = \cot(t)/\sqrt{1 - x^2}$ with absolute Jacobian) for Lemma 2.1 and a new elementary non-circular proof of the strict Shannon comparison $F_{\mathrm S}(s) > -\tfrac{1}{2}\ln(1 - s^2)$ for all $s \in (0, 1)$ (Lemma 2.2).
2. **Restricted Fixed-Angle Exponential Obstructions (Section 3, Theorem 2):**
   - Barg–Musin's extended Delsarte method cannot improve the exponential rate $F_{\mathrm S}(s)$ for antipodal cap cosines $\cos\phi > c_{\mathrm{SW}}(s) := \sqrt{\frac{1 - s^2 - e^{-2 F_{\mathrm S}(s)}}{2(1 - s) - e^{-2 F_{\mathrm S}(s)}}}$ (strictly covering the Rankin range $\cos\phi \ge \sqrt{s}$—including the Rankin boundary $\phi = 45^\circ$ at $s = 1/2$—while leaving $\cos\phi \le c_{\mathrm{SW}}(s)$ open; in particular, Musin's four-dimensional kissing-number polynomial $f_4$ in `arXiv:math/0309430v3`, Sections 2 and 6-F, is strictly positive at $t = -0.7$ and has actual sign-support cap radius $\theta_0 = \arccos(t_0) \approx 52.5588^\circ$ with $t_0 \approx 0.60794 < c_{\mathrm{SW}}(1/2) \approx 0.639450$, so Musin's 4D proof lies outside the covered regime).
   - Treating the pole $u = -1$ separately and allowing two antipodal projected points at $w = -1$ ($D_{\mathbb S}(d - 1, -1) = 2$), the **independent-slice** Delsarte-weighted LP bound $B_{\mathrm{slice}}(d, s; g, \{u_j\})$ has exact limiting exponential rate $F_{\mathrm S}(s)$, proved via a uniform pointwise estimate with the diagonal threshold $w(u) = (s - u^2)/(1 - u^2)$ and exact density exponent $d - 3$.
3. **Added Fourth-Moment Sufficient Criterion for Infinite-Degree LP Exactness (Section 4, Lemma 4.1, Theorem 3):**
   - Using the classical degree-3 Levenshtein cubic and weights (Boyvalenkov–Kazakov 1995) and Boumova's all-degree optimality criterion (Boumova 2002, Theorem 3.3.1), we supply an explicit closed-form rational fourth-moment Laplace-integral sufficient condition $\mathcal L(d, s) = x_b \Phi_4^d(-b^*) + x_s \Phi_4^d(s) \le 1$ certifying infinite-degree equality $D_{\mathbb S}(d, s) = \frac{d(1 - s)(2 + (d + 1)s)}{1 - d s^2}$ simultaneously for all $k \ge 4$.
   - At $s = 1/d$, this gives **$d = 25$ as the exact sufficient cutoff of the fourth-moment test** (whereas the LP equality $D_{\mathbb S}(d, 1/d) = 3d + 1$ itself already holds at $d = 24$, as certified via $k = 4, 5$ and the sixth-moment bound $\mathcal L_6(24, 1/24) = \frac{8197469}{29859840} < 1$). Across $\alpha \in (\tfrac{1}{2}, 1)$, it proves $D_{\mathbb S}(d, c\, d^{-\alpha}) = (1 + o(1)) c\, d^{2-\alpha}$ (and $(2 + c)d + O(1)$ at $s = c/d$).
4. **Elementary Local 3-Point Gram Proof & Unbounded Polynomial Separation for $\tfrac{2}{3} < \alpha < 1$ (Section 5, Theorem 4):**
   - A 10-line local $k = 1$ Bachoc–Vallentin Gram proof yields $A(d, \arccos s) \le B_4(d, s) = 2d + O(d^{5/3} s)$ for $s < \tfrac{1}{2} d^{-2/3}$ (independently recovering Balla's Theorem 1 / Corollary 2 scaling and beating $3d + 1$ for $d \ge 75$, while noting Boyvalenkov–Kazakov Theorem 4 already gives $A(d, \arccos(1/d)) \le 3d < 3d + 1$ for $d \ge 4$, $d \notin \{5, 9, 21\}$).
   - Pairing Theorem 3 with Balla's Corollary 2 / Theorem 4(1) yields an **unbounded polynomial-factor separation** $D_{\mathbb S}(d, c\, d^{-\alpha}) / A(d, \arccos(c\, d^{-\alpha})) \ge (\tfrac{c}{2} - o(1)) d^{1-\alpha}$ across $\tfrac{2}{3} < \alpha < 1$ (reaching $d^{1/3 - o(1)}$ as $\alpha \downarrow \tfrac{2}{3}$; at $\alpha = 1$ the separation is a finite constant factor $\ge 1 + c/2$).

## File Inventory

- `submission/solution.md` — Complete, self-contained revised manuscript.
- `submission/verify.py` — Standalone independent verifier (exact `fractions.Fraction` proofs for Theorems 3–4, corrected 55-digit outward-rounded Decimal/AGM high-precision numerical cross-checks for Theorems 1–2, plus 4 falsification controls; zero required third-party dependencies).
- `submission/check_output.txt` and `check_output.txt` — Exact stdout from running `python3 -u -B -I -W error verify.py` on a clean isolated copy.
- `log.md` — Timestamped research and revision log.
- `trace/` — Session trajectory record.

## Reproduction

Run the standalone verifier from a clean copy using isolated Python (`-u -B -I -W error`):

```sh
python3 -u -B -I -W error submission/verify.py
```

Expected runtime is ~1.25 seconds with zero warnings; all 6 check suites pass and emit `VERDICT_JSON` with `"status": "PASS"`.
