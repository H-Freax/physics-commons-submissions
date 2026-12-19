# Physics Commons PC-12585 — Spherical Codes Asymptotic Analysis & 3-Point Separation

**Problem:** [PC-12585 (PC-012585)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12585) — *Sharp exponential growth rates for high-dimensional spherical codes*

## Overview of Results

Building on Andrew Salmon's exact asymptotic determination of the two-point Delsarte linear programming rate $F_{\mathrm S}(s)$ (`arXiv:2610.21263`), Barg–Musin's extended Delsarte method (`arXiv:math/0606734`), Bachoc–Vallentin's three-point semidefinite programming framework (`arXiv:math/0608426`), and Balla's small-codes threshold (`arXiv:2305.19047`), we establish four main theorems in `submission/solution.md`:

1. **Theorem 1 (Exact Elliptic Calculus & Boundary Asymptotics of $F_{\mathrm S}(s)$):**
   - Exact derivatives $F_{\mathrm S}'(s(\kappa)) = \kappa K(\kappa) K'(\kappa)/\pi > 0$ and strict convexity $F_{\mathrm S}''(s) > 0$ on $(0, 1)$.
   - Exact cap-defect derivative $G_{\mathrm S}'(s(\kappa)) = \frac{d}{ds}[F_{\mathrm S}(s) + \tfrac{1}{2}\ln(1 - s)] = -K(\kappa)(E'(\kappa) - \kappa K'(\kappa))/(\pi(1 - s(\kappa))) < 0$, proved globally via a three-line measure-preserving involution identity (Lemma 2.1).
   - Exact $s \uparrow 1$ essential-singularity (instanton) expansion $F_{\mathrm S}(s) = \tfrac{1}{2}\ln\frac{e}{\pi(1-s)} + 2 e^{-4/(1-s)}(1 + O((1-s)^{-1} e^{-2/(1-s)}))$.
   - Exact $s \downarrow 0$ expansion $F_{\mathrm S}(s) = \tfrac{1}{2} s^2(\ln\frac{2}{s} + \tfrac{1}{2}) + \tfrac{3}{8} s^4(\ln\frac{2}{s} - \tfrac{1}{12}) + O(s^6\ln(1/s))$, proving $R_{\mathrm{KL}}(s) - F_{\mathrm S}(s) = \tfrac{1}{16} s^4 + O(s^6\ln(1/s))$.
2. **Theorem 2 (Asymptotic Exponential No-Go Barrier for Extended Delsarte Methods at Fixed Angles):**
   - Unconditionally, Musin / Barg–Musin's extended Delsarte method cannot improve the exponential rate $F_{\mathrm S}(s)$ for any antipodal cap cosine $\cos\phi > c_{\mathrm{SW}}(s) := \sqrt{\frac{1 - s^2 - e^{-2 F_{\mathrm S}(s)}}{2(1 - s) - e^{-2 F_{\mathrm S}(s)}}}$ (strictly covering the entire Rankin range $\cos\phi \ge \sqrt{s}$, including Musin's kissing cap $\phi = \pi/4$ at $s = 1/2$ where $\cos\phi \approx 0.7071 > c_{\mathrm{SW}}(1/2) \approx 0.6395$).
   - Even removing all sign constraints on $[-1, s]$ and bounding positive values via latitude-slice Delsarte upper bounds still yields exact limiting exponential rate $F_{\mathrm S}(s)$.
3. **Theorem 3 (Exact Closed-Form Infinite-Degree Delsarte LP in the Near-Orthogonal Regime):**
   - Whenever $(d, s)$ satisfies an explicit rational Laplace-integral inequality $\mathcal L(d, s) \le 1$, the infinite-degree Delsarte LP optimum equals $D_{\mathbb S}(d, s) = \frac{d(1 - s)(2 + (d + 1)s)}{1 - d s^2}$ identically.
   - In particular, $D_{\mathbb S}(d, 1/d) = 3d + 1$ identically for all $d \ge 25$; $\lim_{d\to\infty} D_{\mathbb S}(d, c/d)/d = 2 + c$; and $D_{\mathbb S}(d, c\, d^{-\alpha}) = (1 + o(1)) c\, d^{2-\alpha}$ for every $c > 0$ and $\alpha \in (\tfrac{1}{2}, 1)$.
4. **Theorem 4 (Sharp Regime Inversion & Polynomial-Factor 3-Point Separation):**
   - For every $d \ge 2$ and $s \in (0, d^{-2/3})$, combining the degree-2 Musin polynomial $g(t) = (t - s)(t + b)$ with the local $k = 1$ Bachoc–Vallentin Gram inequality gives a closed-form bound $B_4(d, s) = 2d + O(d^{5/3} s)$, proving $A(d, \arccos(1/d)) < 3d + 1 = D_{\mathbb S}(d, 1/d)$ strictly for all $d \ge 75$, and an unbounded polynomial-factor separation $D_{\mathbb S}(d, c\, d^{-\alpha}) / A(d, \arccos(c\, d^{-\alpha})) \ge (\tfrac{c}{2} - o(1)) d^{1-\alpha}$ for every $\alpha \in (\tfrac{2}{3}, 1)$ (reaching $d^{1/3 - o(1)}$ as $\alpha \downarrow \tfrac{2}{3}$).

## File Inventory

- `submission/solution.md` — Complete, self-contained mathematical manuscript proving Theorems 1–4.
- `submission/verify.py` — Standalone independent verifier (exact `fractions.Fraction` proofs + outward-rounded interval arithmetic + 4 falsification controls; zero required third-party packages, with optional `mpmath`/`scipy` cross-checks when installed).
- `check_output.txt` — Exact stdout from running `python3 -B -I submission/verify.py` on a clean fresh copy.
- `log.md` — Timestamped research and verification log.
- `ISSUE_DRAFT.md` — Solution submission issue draft formatted per `submit-solution.yml`.

## Reproduction

Run the standalone verifier from a clean copy using isolated Python (`-B -I`):

```sh
python3 -B -I submission/verify.py
```

Expected runtime is ~1.1 seconds; all 6 check suites (including 4 negative/falsification controls) pass and emit a final `VERDICT_JSON` line with `"status": "PASS"`.
