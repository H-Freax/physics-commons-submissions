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

## 5. Revision 1 (2026-12-21 — Addressing Official Review on Issue #4046)
1. **Review Point 1 (Normalized left-residual estimate in `cert_bp_window`):**
   - Corrected the exact left decoupling residual bound (`submission/verify.py`, lines 885–890): for $V_2^{\mathrm{ex}} = (I_2 + \Delta_2) V_{2g}$ with $\|\Delta_2\|_2 \le q := \varepsilon_{\mathrm{id}2}/(1 - \varepsilon_{\mathrm{id}2})$, bounded $\|T_{11g}\Delta_2 V_{2g}\|_F \le q \|T_{11g}\|_2 \|V_{2g}\|_F$ (replacing the previous non-commuting factor $\|T_{11g} V_{2g}\|_F$), with outward scalar rounding throughout `cert_bp_window`.
2. **Review Point 2 (Hermitian eigenvalue validation in `rig_norm_2` and `D_up` positivity test):**
   - Added `rig_symmetrize` (lines 105–117) and `rig_hermitian_eig_bounds` (lines 120–137), which enforce strict IEEE-754 Hermitian symmetrization `H_sym`, include the exact symmetrization rounding error `e_sym`, apply sign-independent outward-rounded Gershgorin row bounds to `H_sym`, and combine with Weyl's inequality $\pm(e_H + e_{\mathrm{sym}})$.
   - Applied `rig_hermitian_eig_bounds` in both `rig_norm_2` (line 182, also accounting for symmetrization error of $A^H A$) and the $D_{\mathrm{up}}^T D_{\mathrm{up}} - \Delta_Z \succ 0$ positivity check (line 520), as well as `rig_symmetrize` in `rig_cert_pd` (line 193).
3. **Review Point 3 (Outward `mpmath.iv` reductions/endpoints in `rig_solve_linear_iv` & `poly_jets`, and exact zero-gap overlap in `cover_sector`):**
   - Rewrote `rig_solve_linear_iv` (lines 1025–1051) so all row sums, $\alpha$, $1 - \alpha$, residual maxima, and radii stay strictly in outward-rounded `mpmath.iv` with interval addition `X0_iv[i, col] + iv_sym_rad(rad_iv)` (zero float64 or round-to-nearest `mp.mpf` reductions).
   - Updated `poly_jets` (lines 1074–1282) to use exact rational complement lower bound $159/5 = 31.8$, keep all error scalars as exact upper-endpoint `ivmpf` values, and replace `mp.mpf` endpoint arithmetic with outward interval addition `val + iv_sym_rad(eij)` (lines 1228, 1236) plus direct `mpmath.iv` Krawczyk ratio and Stage-4 nesting assertions.
   - Updated `cover_sector` (lines 951–1005) to shrink each certified step $[g_0 - \delta, g_0 + \delta]$ inward by 1 ulp (`left_cert = up(g0 - delta)`, `right_cert = dn(g0 + delta)`) and require **exact zero-gap overlap** `left_cert <= x` (removing the old `1e-12` tolerance).
4. **Fresh isolated re-verification (`python3 -B -I -W error verify.py`):**
   - All 5 stages passed with exit code `0` and 0 warnings (680 simple steps + 7 pairwise-disjoint BP windows across $m = 0, 1, 2, 3$ with exact zero-gap overlap; all 7 continuum certificates to $10^{-11}$ with Krawczyk ratios $\le 3.16 \times 10^{-6}$ and strict nesting; all 3 negative controls rejected). Saved verbatim output to `submission/check_output.txt` and `check_output.txt`.
