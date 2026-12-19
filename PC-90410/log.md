# Research and Verification Log — PC-90410

Date: 2026-12-19

## 1. Problem Analysis & Literature Inspection
- Inspected Physics Commons Issue #3539 (`PC-90410`), the proposer's companion repository (`DelicateNorman/spherical-pore-branches` commit `fd2847295aa71b19f5a33cc00c81a3a7e55d6314`, files `proof.md`, `verify.py`, `audit.py`), and the arXiv LaTeX sources of Grebenkov (2024, `arXiv:2312.04200v2`) and Moutal & Grebenkov (2022, `arXiv:2206.09721v2`).
- Baseline record in Issue #3539: for all $g > 0$, no branch point below $\operatorname{Re}\lambda < 2$, no order $\ne 2$ below $\operatorname{Re}\lambda < 5$, no nonreal branching below $35/4 = 8.75$, no nonreal order $\ne 2$ below $25/2 = 12.5$; four locally certified branch points near $g = 5.6226, 11.9855, 20.0569, 23.7951$ (orders $2, 4, 4, 2$), without claiming exhaustiveness.

## 2. Numerical Exploration & Discovery of Re-entrant $\mathcal{PT}$-Broken Bubble
- Ran bounded spectral scans across azimuthal sectors $m = 0, \dots, 6$, $g \in (0, 80]$, $\operatorname{Re}\lambda \le 120$.
- Observed no candidate counterexamples (no triple collisions, no nonreal branch points, no cross-sector coincidences; all 21 interior transitions in the scan were simple square-root openings/closings of full order $2$ or $4$).
- Discovered a previously unreported **$\mathcal{PT}$-broken complex bubble** in $m = 0$ born from the near-degenerate Laplacian pair $(\lambda_{0,1,0} \approx 20.1907, \lambda_{3,0,0} \approx 20.3771)$, opening at $g_1^* \approx 4.7320$ ($a > 0$) and closing / re-entering the real axis at $g_2^* \approx 5.4949$ ($a < 0$) — **both strictly below** Grebenkov's lowest reported branch point $g_3^* \approx 5.6226$.
- Identified all 7 branch points in $(0, \infty) \times \{\operatorname{Re}\lambda \le 30\}$ (the 4 known points, the 2 PT-bubble points, and a 7th order-4 point in $m = \pm 1$ near $g \approx 34.9379, \lambda \approx 27.0317$), noting the natural spectral cliff at $\lambda_{4,0} \approx 31.885 > 30$.

## 3. Analytical Breakthroughs
1. **Parity-Isotropy Trace Bound (Theorem 2):** Proved that any nonreal generalized eigenspace $\mathcal{V}_\lambda$ is totally $J$-isotropic, so $\sqrt{2}\Pi_\pm|_{\mathcal{V}_\lambda}$ are isometries into $\mathcal{H}_\pm$. Immediately sharpened the purely analytic nonreal bounds to $> 8.9699$ (no branching) and $> 15.2264$ (no order $\ne 2$).
2. **Exact Gauge-Shifted Harmonic Oscillator Lower Bound (Theorem 3):** Derived the exact identity $\alpha + \omega^4/(4g^2) = \int_\Omega (|\nabla v|^2 + \omega^2(z-\bar{z})^2|v|^2)\,dx \ge \lambda_1^{\mathrm{Neu},(m)}(-\Delta + \omega^2(z-\bar{z})^2;\Omega)$ for $v = e^{i\frac{\omega^2}{2g} z} u$. Coupled with an exact self-adjoint Woodbury lower bound using only $P z P$ and $P z^2 P$, this reduces $(0, \infty) \times \{\operatorname{Re}\lambda \le 30\}$ to compact gradient intervals $g \le g_{\max}(m)$ ($518.8, 306.3, 184.7, 140.5$ for $m = 0, 1, 2, 3$, and empty for $|m| \ge 4$).
3. **Closed-Form Algebraic Matrix Elements & Sturm Completeness:** Derived and verified to 31 digits closed-form Lommel antiderivative formulas for all radial $r$ and $r^2$ matrix elements between Neumann spherical Bessel modes, eliminating numerical quadrature. Combined with Sturm comparison ($\pi$-spacing of zeros of $j_\ell$), this gives rigorous `mpmath.iv` enclosures of $A_{PP}, Z_1, Z_2, \Delta_Z$.
4. **Energy-Weighted Lyapunov–Schur Global Covering & Rank-2 Window Uniqueness:** Constructed an energy-weighted continuous Lyapunov metric on the high block $T_{22}$ ($S = \operatorname{Re}(H_{\mathrm{high}} - \Lambda_{\mathrm{eff}} I) \succ 0$) yielding a uniform-in-$\operatorname{Im}\lambda$ half-plane resolvent bound on $\{\operatorname{Re}\lambda \le \Lambda_{\mathrm{eff}}\}$, plus a complex-$g$ rank-2 Weinstein–Aronszajn determinant factorization + Cauchy second-derivative monotonicity proof inside each of the 7 branch-point windows.
5. **Complement Energy $\ge 31.8$ & $10^{-11}$ Polynomial-Witness Certificates:** Extended the polynomial-witness Schur determinant reduction to $E^\perp$ with complement energy $\ge 31.8$ (proved via exact degree-9 rational Bernstein polynomials for $\ell \ge 4$ Neumann and $\ell \ge 2$ Dirichlet, plus a 4-line Cauchy–Schwarz projection bound $\ge 54.09$ for $\ell = 0 \perp \{1, r^2\}$).

## 4. Independent Verification
- Assembled the standalone script `submission/verify.py`, copied it to a clean directory `/tmp/pc-check-PC-90410/verify.py`, and executed `python3 /tmp/pc-check-PC-90410/verify.py`.
- All 5 stages passed cleanly in 151.14 seconds (exit code 0), certifying:
  - All rational Bernstein and Parity-Isotropy bounds;
  - Lemma 2 large-$g$ cutoffs for $m = 0, 1, 2, 3$;
  - Complete global covering of $[0, g_{\max}(m)]$ across $m = 0..3$ (678 simple steps + 7 certified BP uniqueness windows, pairwise disjoint in $g$);
  - All 7 continuum branch points to radius $10^{-11}$ (Krawczyk ratios $\le 3.16 \times 10^{-6}$, residuals $\le 9.15 \times 10^{-22}$), nested strictly inside their global uniqueness windows, with certified opening coefficients $a$ and NMR double-pole coefficients $b_*$;
  - All 3 negative falsification tests rejected as expected.
- Recorded full output in `check_output.txt`.
