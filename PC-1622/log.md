# Research and Verification Log — Physics Commons PC-1622 (`PC-001622`)

All timestamps are in UTC (`YYYY-MM-DD HH:MM UTC`).

## 2026-12-19 17:19 UTC — Literature and Repository Audit
- Audited the Physics Commons specification for `PC-001622` (`PC-1622`, *Sharp Cwikel–Lieb–Rozenblum constant in three dimensions*) and checked existing GitHub issues on `OpenRSI-Foundation/physics-commons` (no prior submissions for PC-1622).
- Audited primary arXiv LaTeX sources directly:
  - Read & Schulz (`arXiv:2609.10478`, Sept. 2026): confirmed sharp 1D $\gamma=1$ Lieb–Thirring constant $L_{1,1} = 4/(3\sqrt{3}\pi)$ (and operator-valued extension), which via Glaser–Grosse–Martin (1978, Eq. 32) settles $L_{0,3}^{\mathrm{rad}} = L_{0,3}^{\mathrm{sob}} = \frac{4}{3\sqrt{3}\pi^2}$ for all radial potentials.
  - Frank, Gontier & Lewin (`arXiv:2109.05984`, *Amer. J. Math.* 2025): audited Section 3 and Section 9 (Corollary 14: $L_{0,3}^{(2)} = \ell_{0,3}^{(2)} = L_{0,3}^{\mathrm{sob}}$ via Ammann–Humbert nodal-domain Sobolev bound; Theorem 3.3: coupled Emden–Fowler Euler–Lagrange equation $W_* = (c \sum |f_j|^2)^2$ in $d=3$; link $\frac{N}{\ell_{0,3}^{(N)}} = E_N(S^3)^{3/2}$ to Yamabe invariants).
  - Hundertmark, Kunstmann, Ried & Vugalter (`arXiv:1809.05069`, *Invent. Math.* 2023) and Corso & Ried (`arXiv:2403.04347`, *Comm. Math. Phys.* 2025): confirmed optimal HKRV bound in $d=3$ is $7.51651\, L_{0,3}^{\mathrm{cl}}$, leaving Lieb's 1976/1980 bound intact as the sharpest universal bound in $d=3$.
  - Checked recent arXiv submissions (`2612.12858` on Weyl laws for conformal eigenvalues on manifolds) to confirm PC-1622 remains open.
- Numerically audited Lieb's exact path-integral upper bound formula in $d=3, 4, 5, 6$: verified that optimizing $g(s) = (s-a)_+$ gives $R_{\mathrm{Lieb}}(a) = 6.84685550984$ at $a = 0.247218903735$ ($L_{0,3} \le 0.1156219$), while Lieb's rounded 1976 value $0.116$ corresponds to $0.116 \cdot 6\pi^2 = 6.86924466316$. Confirmed by Choquet extreme-ray representation that $g(s) = (s-a)_+$ is globally optimal inside Lieb's convex-function variational bound.

## 2026-12-19 17:22 UTC — Conformal $S^3$ Non-Radial Numerical Exploration
- Exploited conformal equivalence between $K_V = (-\Delta)^{-1/2} V (-\Delta)^{-1/2}$ on $\mathbb{R}^3$ and $K_W = L_{S^3}^{-1/2} W L_{S^3}^{-1/2}$ on compact $S^3$ ($L_{S^3} = -\Delta_{S^3} + 3/4$, eigenvalues $E_n = (n+1)^2 - 1/4$, multiplicity $(n+1)^2$).
- Built exact hyperspherical-harmonic quadrature solver on $S^3$ ($L_{\max} = 8$, $\dim = 285$, $8000$ Gauss–Chebyshev-2 $\times$ Gauss–Legendre $\times$ Fourier nodes; orthonormality error $1.19 \times 10^{-14}$). Verified $W \equiv 1$ gives $R_1 = 1.0000000000$, $R_5 = 0.4472135955$, $R_{14} = 0.3513240263$, and conformal invariance on single Möbius lumps ($\beta = 0.5$: $R_1 = 0.9999999999$).
- Tested polyhedral multi-lump clusters on $S^3$: 2 antipodal ($R_2 \le 0.6837$), 3 great-circle ($R_3 \le 0.6574$), 4 tetrahedron ($R_4 \le 0.6454$), 4 square ($R_4 \le 0.5578$), 5-cell ($R_5 \le 0.6213$), 6 octahedron ($R_6 \le 0.5074$), 8 cross-polytope ($R_8 \le 0.4915$), 16 tesseract ($R_{16} \le 0.3604$). All strictly below $1$.
- Built exact 121-sector Jacobi-polynomial solver for non-radial $SO(2) \times SO(2)$-invariant (conformally toroidal) potentials $W(\cos 2\theta)$ on $S^3$ ($M_{\max} = 10$, $K_{\max} = 18$, $100$ Gauss–Legendre nodes; sector orthonormality error $< 10^{-11}$).
- Solved Ding's $O(2) \times O(2)$ odd nodal Yamabe equation $L_{S^3} u = u^5$ to relative residual $2.13 \times 10^{-15}$: found normalized mass $L_{0,3}^{\mathrm{sob}} \int u^6 d\sigma = 16.404625$, top eigenvalues $[4.0821, 1.1827 (\times 4), 1.0000, 0.7781 (\times 4)]$, and $\max_{N \le 20} R_N = 0.502758$.
- Tested ring potentials, Clifford torus profiles, indicator rings, and GPU gradient ascent over toroidal potentials: all gave $R_N \le 0.8907$ ($R_3 \le 0.4882$, $R_4 \le 0.3571$). No counterexample found.

## 2026-12-19 17:27 UTC — Analytical Investigation and Breakthrough Strategy
- Investigated operator-valued lifting of Read–Schulz (`arXiv:2609.10478`, Eq. 395) on the conformal cylinder $\mathbb{R} \times S^2$ and pointwise angular lower bounds on $SO(2) \times SO(2)$ sectors; identified scaling obstructions ($L^2$ vs $L^{3/2}$ on thin rings and 1D $\gamma=0$ gap obstruction on narrow spikes).
- Pivoted to the **unrestricted rank-three CLR constant $L_{0,3}^{(3)}$** and **third Yamabe invariant $E_3(S^3)$**, where the best previously known upper bound was Lieb's universal bound $6.846856\, L_{0,3}^{\mathrm{cl}}$ (published $6.869245\, L_{0,3}^{\mathrm{cl}}$) and Ammann–Humbert / Frank–Gontier–Lewin monotonicity gave only $\frac{3}{2} L_{0,3}^{\mathrm{sob}} = 6.928203\, L_{0,3}^{\mathrm{cl}}$ ($E_3(S^3) \ge 2^{2/3} E_1(S^3)$).
- Observed the nodal-domain Weyl dichotomy for $N = 3$: if $u_3$ has $\ge 3$ nodal domains, $M \ge 3$ immediately; if $u_3$ has $2$ nodal domains $\Omega_\pm$, then $W = W_+ + W_-$ a.e., $\mu_1(W_\pm) \ge 1$, and $1 = \mu_3(W) \le \mu_2(W_+) + \mu_2(W_-) \le \Phi(M_+) + \Phi(M_-)$, where $\Phi(1) = 1/5$!
- Audited Dolbeault–Esteban–Figalli–Frank–Loss (`arXiv:2209.08651`, *Invent. Math.* 2025, Proposition 2.4, Theorem 3.1, Proposition 4.1) to link small Sobolev deficit $1 - M^{-2/3}$ to quantitative $H^1(S^3)$ proximity to a single Aubin–Talenti bubble.

## 2026-12-19 17:33 UTC — Progressive Sharpening of Explicit 3D Stability & Rank-Three CLR Bounds
1. Replaced DEFFL's naive $d=3$ binomial bound (`Proposition 2.4`, giving $\mathscr{C}_{3,\mathrm{BE}}^{\mathrm{pos}} \ge 0.000571$) with exact cube-root $L^2$–$L^6$ interpolation: improved $\mathscr{C}_{3,\mathrm{BE}}^{\mathrm{pos}}$ by 24x to $0.013885$ ($M_{\mathrm{thresh}} = 1.0212$).
2. Derived the closed-form 1-step pointwise inequality $(x^2 - \alpha)_+^{3/2} \le A(x^3 + \frac{1}{2} y^3 - \frac{3}{2} x^2 y) + \alpha^{3/2}\psi_A(y/\sqrt{\alpha})$ (Proposition 4.1), eliminating the Minkowski split loss and proving the exact global cubic envelope $\psi_A(t) \le \frac{A(2A-1)}{2(A-1)^2} t^3$.
3. Proved Theorem 1 symbolically and in exact rational arithmetic: on $\mathcal{H}_2(S^3)$ with $\mathbb{E}[h^2] = 1$, exact symmetric-polynomial identities $\mathbb{E}[h^3] = e_3/8$, $\mathbb{E}[h^4] = (27 - e_4)/10$, $\mathbb{E}[h^5] = 3e_3/4$, $\mathbb{E}[h^6] = (3e_3^2 - 36e_4 + 540)/56$ together with sum-of-squares $|e_3| \le 8$ and AM–GM $e_4 \ge -3$ yield sharp bounds $(1, 3, 6, 15)$, attained simultaneously by $h(\omega) = 4\omega_1^2 - 1$.
4. Proved that all Beckner sharp fractional Sobolev ratios $c_\ell(p) = \gamma_\ell(p)/\gamma_\ell(6)$ ($p \in \{2,3,4,5,6\}$) on $S^3$ are exact rationals strictly decreasing in $\ell$.
5. Combined Beckner bounds, the $\mathcal{H}_2(S^3) \oplus \mathcal{H}_{\ge 3}(S^3)$ decomposition, and parity cancellation ($h^2, h^3 \perp \mathcal{H}_3(S^3)$): pushed $\mathscr{C}_{3,\mathrm{BE}}^{\mathrm{pos}}$ from $0.013885$ to $\ge 0.034907$ (**61x** over DEFFL `firstbound`), $M_{\mathrm{thresh}}$ to $\ge 1.05474$, $M_*$ to $\ge 2.05403$, and $L_{0,3}^{(3)} / L_{0,3}^{\mathrm{cl}}$ down to $\le 6.745954$.
6. Derived and numerically verified Theorem 5: exact $O(R^{-1})$ antibonding repulsion coefficient $c_0 = I_1/I_0 = 16/(3\pi) \approx 1.69765273$ for $N$-bubble Aubin–Talenti clusters in $\mathbb{R}^3$ (verified via 2D quadrature at $R = 10, 25, 50$: $R G_{12}/I_0 = 1.67999, 1.69490, 1.69696 \to 1.69765$).

## 2026-12-19 17:47 UTC — Independent Directed-Rounding Certification & Fresh-Copy Verification
- Built initial `mpmath.iv` prototype confirming $M_* \ge 2.03671$, $L_{0,3}^{(3)}/L_{0,3}^{\mathrm{cl}} \le 6.80333$ in 98.15s.
- Built zero-dependency standalone `submission/verify.py` using exact `fractions.Fraction` arithmetic and C-accelerated 36-digit directed-rounding `decimal` interval arithmetic (`ROUND_FLOOR` / `ROUND_CEILING`) with self-verifying rational-root enclosures and 4 negative/falsification controls, plus optional `mpmath` cross-check.
- Verified identical certified bounds under both stdlib-only `python3 -B -I` (24.07s) and an environment with `mpmath` installed (25.03s, `mpmath_crosscheck: passed`):
  - Theorem 1: exact rational identities and monotonicity PASS.
  - Theorem 2: $\mathscr{C}_{3,\mathrm{BE}}^{\mathrm{pos}} \ge 0.0349068150$, $\mathscr{C}_{3,\mathrm{BE}} \ge 0.0174534075$, $M_{\mathrm{thresh}} \ge 1.0547417248$ PASS.
  - Theorem 3: 24 $(A, q)$ configs certified on all $r \in [-1, \infty)$ PASS.
  - Theorem 4: $M_* \ge 2.0540321098$, $L_{0,3}^{(3)}/L_{0,3}^{\mathrm{cl}} \le 6.74595416$, $L_{0,3}^{(3)} \le 0.11391801$, $E_3(S^3)/E_1(S^3) \ge 1.61586405$ PASS.
  - Theorem 5: $c_0 = 16/(3\pi) \in [1.69765273, 1.69765273]$ PASS.
  - All 4 negative/falsification controls PASS.
- Executed clean fresh-copy run (`python3 -B -I verify.py`) in an isolated directory and saved exact stdout to `check_output.txt`.
