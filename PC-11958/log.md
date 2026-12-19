# Research and Verification Log — PC-11958

All timestamps are in UTC (ISO-8601).

## 2026-12-19T18:10Z — Literature and Issue Audit
- Audited the Physics Commons problem catalog entry for `PC-011958` (`PC-11958`), submission template `.github/ISSUE_TEMPLATE/submit-solution.yml`, and public issue/contribution records; confirmed zero prior submissions for PC-11958.
- Downloaded and audited primary references directly:
  - Cohn, de Laat, Salmon (2022), arXiv:2206.15373 (exact Theorem 1.1 definition of $S_d = \Delta_3^+$, Table 1.1 rigorous upper bounds for $3 \le d \le 16$, Theorem 2.4 compact-limit transfer, Theorem 3.1 / Lemma 3.3 / Proposition 3.4 duality for $L_d$).
  - de Courcy-Ireland, Dostert, Viazovska (2023), arXiv:2211.09044 ($S_6 < L_6$; notes absence of rigorous $d \to \infty$ analysis of $S_d$).
  - Li (2022), arXiv:2206.09876 (discrete dual reduction on $(\mathbb{Z}/m\mathbb{Z})^d$ under $m \ge 2r$; $S_d < L_d$ for $d = 3, 4, 5$).
  - Cohn, Zhao (2014), arXiv:1212.5966 ($L_d \le \sin^d(\theta/2) A^{\mathrm{LP}}(d, \theta) \le 2^{-0.59905576 d + o(d)}$ via Lemma 2.2).
  - Afkhami-Jeddi, Cohn, Hartman, de Laat, Tajdini / ACHLT (2020), arXiv:2006.02560 (Table 4.1, Table 5.1, Figure 5.1: high-dimensional $L_d$ and implied kissing number $\kappa_{\mathrm{imp}}(d) / A^{\mathrm{LP}}(d, \pi/3)$ dipping below $1$ at $d = 180, 181, 192$ and extrapolating to $2^{(0.3956 - 0.4014)d}$).
  - Tutunov et al. (2025), arXiv:2512.04829 (numerical three-point bounds in $d = 4, \dots, 16$).
  - Épi (2026), arXiv:2610.24944 (§5.2 Table 2: discrete dual bounds certifying $S_d < L_d$ in $d = 10, 11$, with dual values also listed for $d = 9, 13$).

## 2026-12-19T18:30Z — Analytic Development (Theorems 1, 2, 3)
- Derived Theorem 1 (truncated spherical-code transfer $S_d \le \sin^d(\theta/2) \Delta_3^{\mathrm{pt}}(S^{d-1}, \theta)$ at explicit finite cutoff $R = 1/\sin(\theta/2) \in (1, 2]$) using Cohn–Zhao Lemma 2.2 and $O(d)$-invariance under reflection $z \mapsto x - z$.
- Derived Theorem 2: explicit PSD annulus-embedding kernel $K$, multi-shell disjoint partition generalization, zero duality gap for $P(tK)$ via Schwartz-envelope closure, exact IFF characterization $S_d < L_d \iff \exists (R, K)$ with $P'(0^+; K) < 0$, and the sharp thin-shell barrier ($R \downarrow 1$ works iff $\inf_{\mu \in \mathcal{M}_*(d)} \mu(\{|x|=1\}) > A^{\mathrm{LP}}(d, \pi/3)$). Cross-checked against ACHLT (2020) Table 5.1 and Figure 5.1, establishing that thin-shell perturbations cannot prove $S_d < L_d$ for all large $d$ if ACHLT's scaling holds.
- Derived Theorem 3 (explicit large-$d$ three-point bound using Levenshtein's even degree-$2k$ polynomial $g_{2k}$ at $s_k = t_k^{1,1} \le 1/2$ and $R_d = 1 + c/d$).
  - *Self-correction during proof audit:* Caught a subtle sign reversal of $\partial_v t(u, v; r)$ when $r < R_0$ and $v < \sqrt{R_0^2 - r^2}$ (polar cap around $z \approx r e_1$ where $t \to 1$). Resolved rigorously by splitting $\Omega_+(r)$ at $\min(u, v) = \sqrt{(R_0^2 - r^2)_+}$ into Piece A (polar caps, super-exponentially small contribution $\le 2(1 - r^2/R_0^2)_+^{d/2}$) and Piece B (equatorial ridge, where $\partial_u t, \partial_v t \ge 0$ holds identically so $t \le t_{\max}(r) = 1 - (1-s_k)r^2$).
  - Proved the elementary algebraic ridge identity $u^2 + v^2 - 2 s_k u v \le 2(1 - s_k)\max(u, v)^2$ for all $s_k \le 1/2$, yielding a closed-form 3-line bound on $\mathrm{vol}(\Omega_+(r))/\mathrm{vol}(B_{R_0}^d)$.
  - Verified Gegenbauer positivity of $g_{2k}$ and $g_{2k}(1)/c_0 = A^{\mathrm{Lev}}(d, s_k)$ to $< 10^{-13}$ relative error at $d = 16, 24, 32$.
  - Evaluated the closed-form Theorem 3(a) ratio across $16 \le d \le 384$: strict improvement grows monotonically from $15.45\%$ ($d = 16$) to $29.23\%$ ($d = 256$) and $31.03\%$ ($d = 384$).

## 2026-12-19T18:55Z — High-Dimensional $S_d / L_d$ Study ($d = 4, \dots, 30$) & Putinar Collapse
- Built exact Jacobi-recurrence Laguerre SOS two-point solver (eliminating Gauss–Laguerre quadrature underflow) and conservative Putinar three-point SDP solver using an even-degree Taylor upper envelope $T_{\exp}(u) \ge e^{-\pi r_{\mathrm{sd}}^2 u}$ on $[1, R^2]$.
- Observed strict three-point improvements across $4 \le d \le 20$ at $d_3 = 5$, including $S_{18} \le 0.013302$ ($-3.22\%$ vs same-$d_2$ $L_{18}$, $-1.3\%$ vs converged $L_{18}$) and $S_{20} \le 0.007045$ ($-3.97\%$ vs same-$d_2$ $L_{20}$, $-3.4\%$ vs converged $L_{20}$).
- Observed abrupt collapse to $S_d = L_d$ at $d \ge 22$ for $d_3 = 5$; diagnosed and proved Proposition 5 (exact Jacobi-root collapse threshold $\cos\theta(r) \le t_{d_3}^{1,1}(d)$), verified in exact rational arithmetic via $P_5^{(23/2, 23/2)}(1/2) = 0$ ($t_5^{1,1}(24) = 1/2$).

## 2026-12-19T19:10Z — Theorem 4 Discrete Dual Reduction & Exact Algebraic Certification
- Proved Theorem 4 relaxing Li (2022, Theorem 3.1) from $2r \le m$ to $r \le m$ via coordinatewise dominance $|\tilde{x}_i + n_i| \ge |\tilde{x}_i|$ on $(-m/2, m/2]^d$, plus even-parity $D_d$ dual quotienting ($y \sim y + \frac{m}{2}\mathbf{1}$).
- Derived the generating-function identity $|\mathrm{Orb}(y)|\widehat{\mu}(y) = [z^{n(y)}] \sum_x (|\mathrm{Orb}(x)|\mu(x)) \prod_a L_a(z)^{k_a(x)}$ and reverse-mode polynomial tree DP in the exact algebraic-integer rings $\mathbb{Z}[\sqrt{2}]$ ($m=8$), $\mathbb{Z}[\sqrt{3}]$ ($m=12$), and $\mathbb{Z}[1, \sqrt{2}, 2\cos(\pi/8), 2\cos(3\pi/8)]$ ($m=16$).
- Generated strict-interior rounded integer dual certificates for $d \in \{7, 8, 9, 10, 11, 13, 14\}$ via `cvxopt.solvers.lp` on the orthogonalized $D_d$ DFT matrix (also tested $d = 15$ at $m = 6, 8$; peaked at $\delta_{\mathrm{LP}}^{\mathrm{LB}} = 0.088198$ at $m=8, r^2=24$, $0.34\%$ below $\delta_3^+(15) = 0.088498$).

## 2026-12-19T19:22Z — Independent Standalone Verification & Self-Corrections
- Built zero-dependency Python 3 stdlib verifier `submission/verify.py` covering ring consistency + brute-force $(\mathbb{Z}/8\mathbb{Z})^4$ DFT cross-check, exact algebraic verification of all 6 separation certificates ($d \in \{7, 9, 10, 11, 13, 14\}$) with exact `Fraction` comparison against CDS Table 1.1 using $\pi_{\mathrm{LB}} = 3.14159265358979 < \pi$, sharp $E_8$ control ($d = 8$), three negative/falsification controls, Theorem 3 verification, and Theorem 2 PSD kernel Gram check.
- *Self-correction caught by verifier:* Initial run flagged `C_k < a_1^2 - 1` failing at $d = 16, 24$ (where $k/a_1 > \sqrt{2}-1$); computed exact threshold across $24 \le d \le 64$ and confirmed $C_k < a_1^2 - 1$ holds for every $d \ge 28$. Updated both `submission/solution.md` and `submission/verify.py`.
- Re-ran `python3 -B -I verify.py` on a clean isolated fresh copy of `submission/`: **ALL CHECKS PASSED** in `24.38s` across **19,741 dual orbits** (`passed: true`, exit code `0`). Recorded exact stdout in `check_output.txt`.
