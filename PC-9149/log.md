# Work Log — PC-9149 (Sharp Universal Lieb–Oxford Constant for Riesz Interactions)

## 1. Literature & Normalization Verification
- Checked GitHub issues (`OpenRSI-Foundation/physics-commons`) and `commons_contributions.json`: 0 existing issues or accepted submissions for PC-9149.
- Downloaded and inspected primary LaTeX sources of:
  - Cotar–Petrache (`arXiv:1706.06008`): confirmed PC-9149's ordered-pair normalization ($\sum_{i \neq j} |x_i - x_j|^{-s}$, probability density $\rho$, $C_{\mathrm{LO}}(s, d) = 2 c_{\mathrm{LO}}(s, d)$), and inspected Appendix A referencing Lundholm–Nam–Portmann (`arXiv:1501.04570`, Lemma 16).
  - Cotar–Petrache (`arXiv:1707.07664`): verified rigorous equality $C_{\mathrm{UEG}}(s, d) = C_{\mathrm{Jel}}(s, d)$ for $s \in [d - 2, d)$, which establishes Ewald lattice values $-\zeta_{\mathcal{L}}(s)$ as rigorous lower bounds on $C_{\mathrm{LO}}(s, d)$ for $s \in [d - 2, d)$.
  - Lundholm–Nam–Portmann (`arXiv:1501.04570`, App. A): verified the general $0 < s < d$ Lieb–Oxford proof via Fefferman–de la Llave + Hardy–Littlewood maximal function (carrying Vitali covering constant $M_{d,s} \sim C^d s^{-1}$).
  - Benguria–Gallegos–Tušek (`arXiv:1106.5772`): confirmed Lieb–Solovej–Yngvason (1995) $c_{\mathrm{LSY}} = 192\sqrt{2\pi} \approx 481.2725$ ($C_{\mathrm{LSY}} = 384\sqrt{2\pi} \approx 962.5450$ ordered) remained the best pure gradient-free 2D Coulomb upper bound, while BGT obtained $c \approx 5.9045$ ($C \approx 11.809$) with an added gradient penalty $\int |\nabla \rho^{1/4}|^2\,dx$.
  - Lewin–Lieb–Seiringer (`arXiv:2203.12473`): studied the radial $(\mu, \nu)$ spherical-shell discretization ($c_{\mathrm{LO}}(1, 3) \le 1.5765$, $C_{\mathrm{LO}} \le 3.1530$).
  - Rosenzweig (`arXiv:2608.17155`): verified strict monotonicity $\Lambda_1 < \Lambda_2 < \dots \uparrow c_{\mathrm{LO}}(s, d)$ and attainment for all $0 < s < d$.
  - Ye Li (`arXiv:2612.19596` and *Phys. Rev. A* 114, 062811, Dec. 10, 2026): noted the 3D Coulomb record $c_{\mathrm{LO}}(1, 3) \le 1.5342$ ($C_{\mathrm{LO}} \le 3.0684$) via signed $\nu$ and neutral radial channels $B_{\sigma_\ell}$.

## 2. Theoretical Breakthroughs
1. **Universal Maximal-Function-Free Fefferman–de la Llave Bound (Theorem 1)**:
   - Replaced the Hardy–Littlewood maximal function in LSY/LNP by an Onsager projection inside the Fefferman–de la Llave Hilbert space $H_{\mathrm{FdlL}}$ with scale cutoff $w(R/\ell) = \mathbf{1}_{R \ge \ell}$ and a two-piece analytic control function $f(r) = \frac{1}{2}r^{2d}$ ($r \le r_*$), $M_{d,s} r^d$ ($r > r_*$).
   - Immediately produced $C_{\mathrm{LO}}(1, 2) \le 6.0653$ (certified $\le 6.0864$ via 1000-step Riemann enclosure), $C_{\mathrm{LO}}(1, 3) \le 4.6353$, $C_{\mathrm{LO}}(1, 8) \le 3.2821$—eliminating exponential $C^d$ scaling.
2. **Exact Higher-Dimensional Isometric Embedding $\mathbb{R}^d \hookrightarrow \mathbb{R}^{s+2}$ + Convex SDP Reformulation (Theorem 2)**:
   - Observed that for integer $s \ge 1$ with $D = s + 2 \ge d$, embedding $\mathbb{R}^d \hookrightarrow \mathbb{R}^D$ turns $|x - y|^{-s}$ into the exact Newtonian kernel of $\mathbb{R}^D$, restoring Newton's theorem for 2D Coulomb ($D = 3$) and 3D inverse-square ($D = 4$).
   - Proved the algebraic identity $I_s(\nu_x, \nu_y) - I_s(\mu_x, \nu_y) - I_s(\nu_x, \mu_y) = -I_s(\mu_x, \mu_y) + I_s(v^{(0)}_x, v^{(0)}_y)$ for $\nu = \mu + v^{(0)}$, collapsing $(\nu, \sigma_1, \dots, \sigma_L)$ into a single positive semidefinite neutral matrix $Q = \sum_\ell v^{(\ell)}(v^{(\ell)})^T \succeq 0$ ($Q\mathbf{1} = 0$) and reducing optimization for fixed $\mu$ to a globally convex SDP solved via spectral column generation + HiGHS LP.
   - Derived the exact closed-form shell–shell kernel $K_{4,2}(r_1, r_2)$ and its 4D Gauss-law second-derivative identity $\partial_{r_1}^2 K_{4,2} + \frac{3}{r_1}\partial_{r_1} K_{4,2} = -\frac{4}{\pi}\frac{\sqrt{1-t_0^2}}{r_1 r_2^2}$, verified to $< 10^{-11}$ against finite differences.
3. **Generalized Fefferman–de la Llave Multi-Band Optimization (Theorem 3)**:
   - Generalized $w(t)$ to a monotone piecewise-constant band profile $0 \le w_1 \le \dots \le w_K \le 1$, preserving global monotonicity of $\mathrm{br}_w(a, b)$ and exact compact support on $[0, 2t_K]^2$.

## 3. Numerical Optimization & Diagnostic Iterations
- Initial SDP runs (with $\delta_0$ included and unregularized $Q$) reached grid values of $3.0498$ (3D Coulomb), $4.3137$ (2D Coulomb), and $9.3840$ (3D $s=2$), but two crucial issues were caught by immediate continuous feasibility checks:
  1. Missing $[0, a_{\min}]$ integral $J_0$ accounted for $\sim 0.094$ in 2D Coulomb and $\sim 0.189$ in 3D $s=2$.
  2. Large $\mathrm{Tr}(Q)$ with $\delta_0$ caused coarse-grid overfitting between knots.
- Switched to strictly positive shells (no $\delta_0$), exact piecewise power-linear control functions $f(r) = \alpha_i r^d + \beta_i r^{2d}$ (exact power-law integrals with no logarithms), trace regularization, and joint $(g, Q)$ cutting planes on dense $320 \times 320$ grids + tail strips.
- Obtained clean continuous zero-violation candidates:
  - 2D Coulomb ($d=2, s=1$): $C_{\mathrm{LO}} \approx 4.391$ ($\mathrm{Tr}(Q) \approx 1.95$).
  - 3D Inverse-Square ($d=3, s=2$): with $Q = 0$ ($\nu = \mu$) in 4D embedding, $C_{\mathrm{LO}} \approx 9.658$ (only 0.05 above $Q > 0$ while eliminating $M_{\mathrm{pos}}$ wrapping).
  - 3D Coulomb ($d=3, s=1$): 12-shell regularized candidate $C_{\mathrm{LO}} \approx 3.126$ ($\mathrm{Tr}(Q) \approx 5.83$).
  - Five non-integer FdlL cases: $(2, 1/2) \approx 2.506$, $(2, 3/2) \approx 11.345$, $(3, 1/2) \approx 2.257$, $(3, 3/2) \approx 6.301$, $(3, 5/2) \approx 23.207$.

## 4. Interval Certification Engineering & Bugs Caught
- **Bug/bottleneck 1**: Pure 0th-order monotone interval arithmetic on $M_{\mathrm{pos}} - M_{\mathrm{neg}}$ suffered $O(h)$ wrapping error, stalling past depth 4. Replaced with a hybrid 0th-order monotone filter + $O(h^2)$ $C^{1,1}$ corner-plus-curvature lemma and 2-way adaptive splitting plus Newton disjoint-box skipping ($R_Q/a_0 + R_Q/b_0 \le 1 \implies \Psi \equiv 0$).
- **Bug/bottleneck 2**: Uniform grid in `CertifiedAsin` gave $1.8 \times 10^{-3}$ width near $x \to 1$; replaced with uniform angle grid $x_k = \sin(\theta_k)$ verified via `iv.sin`, dropping width to $< 10^{-8}$.
- **Bug/bottleneck 3**: Uniform grid in `CertifiedPhi` gave $0.023$ width near $u = 0$ for $s = 1/2$ (due to $u^{-1/2}$ slope); replaced with quadratic grid $x_k = (k/N)^2$, plus added AM–GM check $\mathrm{br}_w \le 2\sqrt{\gamma_a\gamma_b}$ to pass diagonal boxes near $a = b$ immediately.
- **Bug/bottleneck 4**: Additive knot lifts ($+10^{-6}$) and `.8f` truncation inflated small-$r$ integrals $J_0$ on $s > 1$ cases; replaced with `r^d`-scaled lifts and 14-significant-digit formatting.
- **Bug/bottleneck 5**: Sanity assertion `L < U` caught an exponent typo $|B_1|^{1+s/3}$ vs. $|B_1|^{2-s/3}$ in the elementary $N = 1$ 3D ball lower bound for $(3, 1/2)$; fixed to give $1.343161364$.

## 5. Final Independent Verification
Ran `python3 -I verify.py certificates.json` on a fresh isolated copy in `/tmp/pc9149-fresh-check`:
- All 8 upper-bound certificates passed across all 5 regions of $[0, \infty)^2$:
  - `2D_Coulomb`: $C_{\mathrm{LO}}(1, 2) \le 4.39511037$ ($c_{\mathrm{LO}} \le 2.19755518$) — 5.85s
  - `3D_InverseSquare`: $C_{\mathrm{LO}}(2, 3) \le 9.67175567$ ($c_{\mathrm{LO}} \le 4.83587784$) — 14.72s
  - `3D_Coulomb`: $C_{\mathrm{LO}}(1, 3) \le 3.13200831$ ($c_{\mathrm{LO}} \le 1.56600415$) — 9.03s
  - `2D_Riesz_s05`: $C_{\mathrm{LO}}(1/2, 2) \le 2.50941552$ ($c_{\mathrm{LO}} \le 1.25470776$) — 3.37s
  - `2D_Riesz_s15`: $C_{\mathrm{LO}}(3/2, 2) \le 11.62363929$ ($c_{\mathrm{LO}} \le 5.81181964$) — 2.79s
  - `3D_Riesz_s05`: $C_{\mathrm{LO}}(1/2, 3) \le 2.25968921$ ($c_{\mathrm{LO}} \le 1.12984461$) — 2.58s
  - `3D_Riesz_s15`: $C_{\mathrm{LO}}(3/2, 3) \le 6.31805628$ ($c_{\mathrm{LO}} \le 3.15902814$) — 1.29s
  - `3D_Riesz_s25`: $C_{\mathrm{LO}}(5/2, 3) \le 25.59016649$ ($c_{\mathrm{LO}} \le 12.79508324$) — 2.14s
- All 12 Theorem 1 universal analytic evaluations and all 8 lower bounds passed; total runtime 43.62s, exit code 0, `"valid": true`.

## 6. Revision 1 (2026-12-21 — Addressing Official Review on Issue #4048)
1. **Review Point 1 (Upper-bound certificate rigor & outward rounding):**
   - Unified the knot convention across both `verify_method1` and `verify_method2`: every knot is parsed once as an exact IEEE-754 binary rational (`knots_f`) and lifted with zero width to `knots_iv`, guaranteeing exact identity between float64 box coverage and 30-digit `mpmath.iv` segment integrals `J_iv`.
   - Replaced all raw `float(x.a)` / `float(x.b)` conversions (including inside `CertifiedPhi`, where `A_iv`, `B_iv`, `phi_iv`, and Lipschitz bounds are now computed directly in 30-digit `mpmath.iv`) with verified outward helpers `iv_to_float_lo` / `iv_to_float_hi`. Added an explicit regression check at $d=3, s=1/2$, grid index $1507$: `phi_lo=0.038469512951683563 <= exact <= phi_hi=0.03846951295168357` (`PASS`).
   - Replaced all ad-hoc `1e-12` summation cushions with exact IEEE-754 outward-rounded pairwise tree reductions (`sum_up_flat` / `sum_dn_flat`), added `assert_finite(...)` guards rejecting nonfinite enclosures everywhere, eliminated `inf * 0.0` in `CertifiedPhi.eval_point`, and added verified outward decimal formatting (`dec_ceil_str` / `dec_floor_str`).
2. **Review Point 2 (Validated incomplete gamma & outward Ewald tail propagation):**
   - Replaced `mp.gammainc` point evaluations with `gammainc_iv_validated` in 70-digit `mpmath.iv`, using monotonicity in $x > 0$ and the all-positive-term Kummer series $\gamma(a, x) = x^a e^{-x}\sum_{n=0}^\infty x^n/(a)_{n+1}$ with exact geometric tail bound.
   - Replaced heuristic Ewald tail factors with proved sphere-packing shell bounds computed strictly outward in `mpmath.iv` (`rho_tri > 0.53`, `rho_bcc > 0.54`, `rho_fcc > 0.56`) and outward floor conversion of the final lower bounds.
3. **Review Point 3 (2D Coulomb record attribution & accurate identification of #1289 and #3845):**
   - Corrected the 2D Coulomb claim throughout `solution.md`, `README.md`, and issue metadata: explicitly acknowledged accepted #1289 (`PC-4728`, Theorem 1) reporting the stronger ordered upper bound $4.27676264$ ($2.13838132$ unordered), presenting our $4.39511037$ as an independent alternative bound.
   - Accurately identified accepted #3845 (`PC-9149`) as Xiao Huang's Riesz endpoint asymptotics and logarithmic entropy bound at zero.
4. **Fresh isolated re-verification (`python3 -B -I -W error verify.py certificates.json`):**
   - 100% PASS with 0 warnings (exit code 0). Updated outward-rounded upper/lower decimals everywhere (notably $C_{\mathrm{LO}}(1/2, 3) \le 2.25968922$, Theorem 1 $(2, 1) \le 6.086398$, $(3, 1) \le 4.658821$, $(8, 1) \le 3.320198$, and $N=1$ ball lower bound $\ge 1.343161364$). Saved verbatim output to `submission/check_output.txt` and `check_output.txt`.

## 7. Revision 2 (2026-12-21 — Addressing Round-2 Official Review on Issue #4048)
1. **Review Point 1 (Maximum shell radius selection in `submission/verify.py`):**
   - Fixed the bug at `submission/verify.py` line 460 where `max((r.b for r in radii_iv), key=lambda z: z._mpi_[1])` compared raw `_mpi_` tuples (mantissa-first) rather than numeric values (picking $0.918182, 0.785714, 1.6$ instead of the true maximum radii $3, 1, 2.6$). Replaced with `R_Q_iv = radii_iv[-1].b` (with an explicit interval assertion `assert r.b <= R_Q_iv` for every shell radius) and added single-thread BLAS defaults before `import numpy`.
   - Re-ran the full standalone verifier from a fresh isolated copy under `python3 -u -B -I -W error verify.py certificates.json`: all 8 upper-bound certificates pass with the corrected full-shell coverage (`2D_Coulomb` boxes `(10731, 68340)`, `3D_InverseSquare` boxes `(22794, 51168)`, `3D_Coulomb` boxes `(13524, 93722)`), all 12 Theorem 1 evaluations and all 8 lower bounds pass (`110.75 s`, exit code 0, 0 warnings, `"valid": true`); verbatim output saved to `submission/check_output.txt` and `check_output.txt`.
2. **Review Point 2 (Rigorous periodic BCC lower bound at $(d, s) = (3, 1/2)$ and corrected open lattice-comparison range):**
   - Directly opened Lewin, Lieb, and Seiringer (*Floating Wigner crystal with no boundary charge fluctuations*, *Phys. Rev. B* **100**, 035127, 2019, `https://arxiv.org/abs/1905.09138`, Section VI, Theorem 2), which proves $e_{\mathrm{Jel}}(d, s) \le e_{\mathrm{UEG}}(d, s) \le e_{\mathrm{per}}(d, s)$ for all $\max(0, d - 4) < s < d$.
   - Updated `submission/solution.md` (Sections 2, 6, 7, 8), `submission/verify.py`, `README.md`, and the issue body so that our certified Ewald BCC floor $1.721376803$ is reported as a rigorous lower bound on $C_{\mathrm{LO}}(1/2, 3)$ (narrowing the relative gap from 68.2% to 31.3%, while keeping the $N = 1$ ball bound $1.343161364$ as an auxiliary sanity check), and corrected Section 7's open lattice-comparison range to $0 < s \le d - 4$ ($d \ge 5$, alongside full equality $e_{\mathrm{Jel}} = e_{\mathrm{UEG}} = e_{\mathrm{per}}$ for $0 < s < d - 2$ in $d \ge 3$).
