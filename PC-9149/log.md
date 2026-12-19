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
