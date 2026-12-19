# Research Log — PC-11953 (Rank-Two Coulomb-Branch Classification)

All timestamps in UTC.

## 2026-12-19 22:17 UTC — Primary Literature Audit (2005–2026)
- Audited cited primary sources and recent 2024–2026 arXiv developments:
  - `hep-th/0504070` (Argyres–Crescimanno–Shapere–Wittig 2005), `arXiv:2209.09248` (Argyres–Martone I), `arXiv:2209.09911` (Argyres–Martone II), `arXiv:2209.10555` (Argyres–Martone III), `arXiv:2312.15014` (Argyres–Martone–Yu 2023/2024).
  - `arXiv:2405.19395` (Argyres–Moscrop–Thakur–Weaver, JHEP 06 (2025) 095): proved completely (iso-)split scale-invariant CB geometries are isotrivial, reducing all rank-2 split fibers to isotrivial classification.
  - `arXiv:2409.03820` (Argyres–Cecotti–Del Zotto–Martone–Moscrop–Smith, JHEP 09 (2025) 107; also matched to the cited InspireHEP JHEP 2025 PDF): proved the exact list of 63 allowed smooth-base rank-2 scaling-dimension pairs ($28$ non-genuine $+ 35$ genuine).
  - `arXiv:2510.02057` (Argyres–Bourget–Grimminger–Lotito–Weaver): classified integral symplectic representations $(J, S, \boldsymbol{\tau})$ with arbitrary Dirac pairings exclusively for real Weyl groups $W(\mathfrak{g})$ ($\mathcal{N}=4$ sYM; only $A_2, BC_2, G_2$ at rank 2).
  - `arXiv:1904.10969` (Argyres–Bourget–Martone, SciPost Phys. 9 (2020) 083): classified rank-2 $\mathcal{N} \ge 3$ orbifolds under principal polarization $\mathrm{Sp}(4,\mathbb{Z})$, leaving open three singular-base CI geometries ($\mathrm{SD}_{16}, M_4(2), \mathrm{Dic}_3 \times \mathbb{Z}_3$) and non-principally polarized groups.
  - `arXiv:2108.10884` (Cecotti–Del Zotto–Martone–Moscrop): sketched $G_5$ and $G_8$ as non-principally polarized isotrivial theories (leaving $G_4, G_{12}$ commented out in draft) without computing exact lattices or polarizations.
  - Confirmed `arXiv:2503.05975` (Deb–Meneghelli–Rastelli, nilpotency index) and `arXiv:2508.07777` (Xie, one-parameter families) do not close the full rank-2 classification; PC-11953 remains genuinely open.

## 2026-12-19 22:22 UTC — Exact Crystallographic Exhaustion & Integral Representations
- Constructed exact $4 \times 4$ integer representations $\rho: G \hookrightarrow \mathrm{GL}(4,\mathbb{Z})$ for $G_4, G_5, G_8, G_{12}$ and all 6 non-real imprimitive CRGs $G(3,1,2), G(4,1,2), G(4,2,2), G(6,1,2), G(6,2,2), G(6,3,2)$.
- Caught and corrected a sign in the Bolza $G_{12}$ automorphism $x \mapsto -1/x$ on $y^2 = x^5 - x$ ($x'^5 - x' = +(x^5-x)/x^6$, giving $y' = y/x^3$ rather than $iy/x^3$), recovering exact order $|G_{12}| = 48$ with 12 order-2 reflections and traces in $\mathbb{Z}[\sqrt{-2}]$.
- Constructed explicit non-crystallography witnesses proving $2\,\mathrm{Re}\,\mathrm{tr}_V(g) \notin \mathbb{Z}$ for $G_6, G_{13}, G_{14}, G_{20}, G_{22}$, completing the exclusion of all 15 non-crystallographic primitive Shephard–Todd groups alongside reflection-order and center-order bounds.

## 2026-12-19 22:26 UTC — Plesken–Pohst Lattice & Polarization Classification (Theorem 2)
- Proved rigidity ($\dim_{\mathbb{C}} \mathrm{Fix}(S) = 0$), unique primitive Dirac pairing ($\dim_{\mathbb{Q}}(\Lambda^2 \mathbb{Q}^4)^G = 1$), and exhaustiveness of Plesken–Pohst centering at $p \in \{2, 3\}$ (via $|G|\,\mathrm{disc}(\mathcal{O}_K) = 2^a 3^b$ and class number $h_K = 1$).
- Discovered the exact non-principal polarization obstructions:
  - $G_5$ forces polarization **exclusively $(1, 6)$** (proved both computationally and via a 2-adic + 3-adic valuation argument using inertness of $2$ in $\mathbb{Q}(\omega)$ and irreducibility of $\mathrm{SL}(2,\mathbb{F}_3)$ mod $(1-\omega)$).
  - $G_8$ has a **unique** lattice with polarization **exclusively $(1, 2)$**.
  - $G_4$ has 3 classes with polarizations $(1, 3)$ (non-maximal endomorphism order $\mathbb{Z}[2\omega]$) and $(1, 6)\times 2$, strictly forbidding $(1,1)$ and $(1,2)$.
- Constructed explicit $\mathrm{Sp}(4,\mathbb{Z})$ generators fixing $\tau_{\mathrm{Bolza}} = \frac{i\sqrt{2}-1}{3}\bigl(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\bigr)$ (after fixing transpose convention $r_2 K r_2^T = K$ for $D_6 \subset G_{12}$), proving $G_{12}$ has a **unique** lattice class with **exclusive principal polarization $(1,1)$**.
- Discovered via exact fixed-point period matrix extraction and 10 even Siegel theta-null evaluations that $G(6,3,2)$ has **two** genuinely distinct $(1,1)$ SK structures: one completely split $E_\omega \times E_\omega$ ($\mathrm{End} = \mathbb{Z}[\omega]$) and one irreducible smooth genus-2 Jacobian $\mathrm{Jac}(y^2 = x^6 - 1)$ ($\mathrm{End} = \mathbb{Z}[2\omega]$, zero vanishing theta-nulls).
- Verified $\mathrm{Aut}(G)$-twisted equivalences across all 10 non-real groups: **22** untwisted classes collapse to **18** $\mathrm{Aut}(G)$-twisted SK structures (explaining why $G(3,1,2)$ retains two distinct $(1,3)$ classes while $G(6,2,2)$ merges them via $-I \in G(6,2,2)$).

## 2026-12-19 22:32 UTC — Explicit Non-Polynomial Genus-2 SW Curves (Theorem 3)
- Proved the Covariant Jacobian Pullback Theorem $Y^2 = (\det J)^{-2} C_0(u_2 X + v_2, u_1 X + v_1)$ converting automorphism-frame curves directly to single-valued canonical-frame binary sextics.
- Derived the explicit non-polynomial canonical-frame genus-2 SW curves for **Bolza $G_{12}$** ($\Delta = \{6,8\}$, pole at $v^3 - 108 u^4 = 0$) and **non-split $G(6,3,2) \cong 2D_6$** ($\Delta = \{4,6\}$, poles at $u(v^2 + 4 u^3) = 0$).
- Verified identically zero symbolic SK integrability PDE residual with explicit meromorphic $b_0, b_1, b_2, b_3$, verified negative control rejection upon $u^7$ perturbation, and verified exact Clebsch–Igusa transvectant invariants ($A = \frac{1}{3}(v^3-108u^4)^3, B = C = 0$ for Bolza; $B/A^2 = \frac{1}{6}, C = 0$ for $2D_6$).
- Analyzed the third rigid point $\mathbb{Z}_{10}$ ($y^2 = x(x^5 - 1)$): no complex reflections, 5 minimal ring generators $\{4,6,8,10,10\}$, 2D polarization cone, empty codimension-1 discriminant locus (flat free-$U(1)^2$ discrete gauging).

## 2026-12-19 22:37 UTC — Singular-Base Factorization & New $\Gamma_{48} \subset G_8$ (Theorem 4)
- Exhaustively enumerated all conjugacy classes of subgroups across $G(4,1,2)$ (22), $G_{12}$ (16), $G(6,1,2)$ (37), $G_5$ (20), and $G_8$ (24), computing $R(\Gamma) \trianglelefteq \Gamma$ and exact Plethystic Logarithms via rational Molien series.
- Resolved the three open singular-base CI geometries from `arXiv:1904.10969`: $\mathrm{SD}_{16} = [W(BC_2)]_{\mathbb{Z}_2}$, $M_4(2) = [\mathbb{Z}_2 \times \mathbb{Z}_2]_{\mathbb{Z}_4}$, and $\mathrm{Dic}_3 \times \mathbb{Z}_3 = [\mathbb{Z}_3 \times \mathbb{Z}_3]_{\mathbb{Z}_4}$.
- Discovered the new strictly non-principally polarized CI singular-base geometry $\Gamma_{48} = \ker(\det^2) \subset G_8$ of order 48, proved its canonical factorization $(\mathbb{C}^2 / G(4,2,2))/\mathbb{Z}_3$, derived its exact degree-24 syzygy $V_{12}^2 - 4 U_8^3 - 108 W_{12}^2 = 0$, and proved via Plesken–Pohst centering that it has a unique lattice class with exclusive $(1,2)$ polarization.

## 2026-12-19 22:41 UTC — Central Charges, 63-Pair Synthesis, and Independent Verification
- Computed exact reflection-hyperplane orbits directly from matrix generators for all 13 irreducible CRGs (catching and fixing the two $I_0^*$ orbits of $G(6,2,2)$ so its $\mathcal{N}=3$ central charge matches $12c = 66$).
- Independently verified all 63 allowed smooth-base rank-2 scaling-dimension pairs ($28$ non-genuine $+ 35$ genuine) and Shapere–Tachikawa / Hofman–Maldacena admissibility for all 13 irreducible CRGs.
- Built standalone `submission/verify.py`, optimized subgroup table lookup to run in ~20 s under `-B -I -W error` with zero warnings, and executed independent fresh-copy verification saving verbatim output to `check_output.txt`.
