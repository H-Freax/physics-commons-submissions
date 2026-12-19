# Classification of Isotrivial, Split, Non-Principally Polarized, Extended-Automorphism, and Singular-Base Rank-Two $\mathcal{N}=2$ Coulomb-Branch Geometries (PC-11953)

## Executive Summary

Four-dimensional unitary $\mathcal{N}=2$ superconformal field theories (SCFTs) with rank-two Coulomb branches ($\dim_{\mathbb{C}} \mathcal{C} = 2$) are governed on their smooth locus $\mathcal{C}^* = \mathcal{C} \setminus \mathcal{V}$ by a scale-invariant rigid special Kähler (SK) geometry: a holomorphic family of polarized two-dimensional abelian varieties with period matrix $\tau_{ij} \in \mathbb{H}_2$ and integral symplectic electric–magnetic (EM) duality monodromies in $\mathrm{Sp}_D(4,\mathbb{Z})$ preserving an integral Dirac pairing of invariant factors $(1, d)$ ($d \ge 1$). While the polynomial binary-sextic sector with principal polarization and smooth base was classified by Argyres–Martone (`arXiv:2209.09248`, `2209.09911`), **PC-11953** explicitly highlights four major remaining geometric sectors:

1. **Split and isotrivial fibers** (unified by Argyres–Moscrop–Thakur–Weaver, `arXiv:2405.19395`, who proved that completely (iso-)split scale-invariant Coulomb-branch geometries are isotrivial);
2. **Non-principally polarized $(1, d)$ Dirac pairings** (classified previously only for the three real rank-2 Weyl groups $A_2, BC_2, G_2$ of $\mathcal{N}=4$ super-Yang–Mills in `arXiv:2510.02057`);
3. **Genus-two Seiberg–Witten curves with extended automorphisms and non-polynomial coefficients** (whose systematic construction was posed as an open program in Argyres–Martone III, `arXiv:2209.10555`, Section 5);
4. **Singular-base (non-freely-generated) Coulomb branches** $\mathcal{C} = \mathbb{C}^2 / \Gamma$ with syzygies (where `arXiv:1904.10969` restricted to principal polarizations and left open whether any non-freely-generated orbifold fails to be a discrete quotient of a freely-generated theory).

This paper resolves all four of these sectors for scale-invariant isotrivial and rigid extended-automorphism rank-two Coulomb-branch geometries through five exact, computer-verified theorems (all checked over exact $\mathbb{Z}$, $\mathbb{Q}$, and cyclotomic arithmetic in `verify.py`):

- **Theorem 1 (Crystallographic CRG Exhaustion):** Among all rank-2 finite complex reflection groups (Shephard–Todd classification), the crystallographic ones preserving a rank-4 $\mathbb{Z}$-lattice $\Lambda \subset \mathbb{C}^2$ are *precisely* the 4 primitive groups $\{G_4, G_5, G_8, G_{12}\}$, the 9 irreducible imprimitive groups $\{A_2, BC_2, G_2, G(3,1,2), G(4,1,2), G(4,2,2), G(6,1,2), G(6,2,2), G(6,3,2)\}$, and the 15 reducible products $\mathbb{Z}_{m_1} \times \mathbb{Z}_{m_2}$ ($m_1 \le m_2 \in \{1,2,3,4,6\}$). Explicit algebraic-number witnesses rule out all 15 remaining primitive Shephard–Todd groups $G_6, G_7, G_9, G_{10}, G_{11}, G_{13}, \dots, G_{22}$.
- **Theorem 2 (Complete Non-Real Irreducible Lattice, Polarization, and Split/Smooth Classification):** Extending `arXiv:2510.02057` from the 3 real Weyl groups to all 10 non-real irreducible crystallographic rank-2 CRGs, every such geometry is **rigid** ($\dim_{\mathbb{C}} \mathrm{Fix}(S) = 0$) and carries a **unique** primitive invariant Dirac pairing $J_\Lambda$ (up to sign) on each invariant lattice $\Lambda$. Exact Plesken–Pohst centering over primes $\{2, 3\}$ (provably exhaustive over *all* primes via Maschke–Wedderburn and class number $h_K = 1$ for $K = \mathbb{Q}(i), \mathbb{Q}(\omega), \mathbb{Q}(\sqrt{-2})$) yields **22** $\mathrm{GL}_G(4,\mathbb{Q})$-equivalence classes collapsing to **18** $\mathrm{Aut}(G)$-twisted SK structures. In particular:
  - **$G_4$, $G_5$, and $G_8$ strictly forbid principal polarization $(1,1)$**: $G_5$ admits a **unique** $\mathrm{Aut}(G_5)$-twisted SK structure with polarization **exclusively $(1,6)$** (no $(1,1), (1,2), (1,3)$ exists); $G_8$ admits a **unique** SK structure with polarization **exclusively $(1,2)$**; $G_4$ admits **3** distinct SK structures with polarizations **$(1,3)$** (one class, non-maximal endomorphism order $\mathbb{Z}[2\omega]$) and **$(1,6)$** (two inequivalent classes, $\mathrm{End} = \mathbb{Z}[\omega]$). Consequently, any SCFT realizing $G_4$, $G_5$, or $G_8$ monodromy is necessarily a **relative** (non-absolute) QFT with non-trivial 1-form defect group unless the monodromy group is reduced.
  - **$G_{12} \cong \mathrm{GL}_2(3)$** admits a **unique** SK structure, **exclusively $(1,1)$**, whose fiber is the smooth genus-2 **Bolza Jacobian** $\mathrm{Jac}(y^2 = x(x^4-1))$.
  - **$G(6,3,2)$** admits **two** genuinely distinct **exclusively $(1,1)$** SK structures: one completely split $E_\omega \times E_\omega$ ($\mathrm{End} = \mathbb{Z}[\omega]$) and one irreducible smooth genus-2 Jacobian $\mathrm{Jac}(y^2 = x^6 - 1)$ ($\mathrm{Aut} = 2D_6$, $\mathrm{End} = \mathbb{Z}[2\omega]$).
- **Theorem 3 (Explicit Non-Polynomial Genus-2 Seiberg–Witten Curves for All Rigid Strata of $\mathcal{M}_2$):** We prove a general **Covariant Jacobian Pullback Theorem** mapping automorphism-frame data directly into the single-valued canonical $\mathrm{GL}(2,\mathbb{C})/\mathbb{Z}_3$ frame, and construct the **first explicit closed-form canonical-frame non-polynomial genus-2 Seiberg–Witten curves** for both rigid smooth-base strata of $\mathcal{M}_2$:
  1. **Bolza $G_{12}$ ($\Delta = \{6, 8\}$)**: rational sextic $Y^2 = P_{\mathrm{Bolza}}(X; u, v) / [64(v^3 - 108 u^4)]$;
  2. **Non-split $G(6,3,2) \cong 2D_6$ ($\Delta = \{4, 6\}$)**: rational sextic $Y^2 = P_{2D_6}(X; u, v) / [144 u(v^2 + 4 u^3)]$.
  Both curves satisfy the exact Argyres–Martone SK integrability PDE $\partial_v \Omega_u - \partial_u \Omega_v = d(\sum_{s=0}^3 b_s X^s/Y)$ with identically zero symbolic residual and exact constant Clebsch–Igusa invariants matching $y^2 = x(x^4-1)$ and $y^2 = x^6 - 1$. For the third rigid point $\mathbb{Z}_{10}$ ($y^2 = x(x^5-1)$), we prove that $\mathbb{Z}_{10}$ contains no complex reflections, generates a non-complete-intersection singular base with 5 minimal generators of degrees $\{4,6,8,10,10\}$ and a 2-dimensional cone of invariant skew forms, and has empty codimension-1 discriminant locus (hence realizes only a discrete gauging of free $U(1)^2$, not a genuinely interacting SCFT).
- **Theorem 4 (Universal Reflection-Subgroup Factorization of Singular-Base Orbifolds & Discovery of $\Gamma_{48} \subset G_8$):** Every singular-base isotrivial rank-2 orbifold $\mathbb{C}^2/\Gamma$ factors uniquely as $(\mathbb{C}^2 / R(\Gamma)) / Q$ where $R(\Gamma) \trianglelefteq \Gamma$ is the normal subgroup generated by all reflections in $\Gamma$ and $Q = \Gamma / R(\Gamma)$ acts freely in codimension 1. Exhaustive subgroup enumeration across $G(4,1,2)$, $G_{12}$, $G(6,1,2)$, $G_5$, and $G_8$ (119 subgroup conjugacy classes) resolves the central open question of `arXiv:1904.10969`: all three putative exotic non-freely-generated complete-intersection geometries factor canonically as discrete quotients of freely-generated theories ($\mathrm{SD}_{16} = [W(BC_2)]_{\mathbb{Z}_2}$, $M_4(2) = [\mathbb{Z}_2 \times \mathbb{Z}_2]_{\mathbb{Z}_4}$, $\mathrm{Dic}_3 \times \mathbb{Z}_3 = [\mathbb{Z}_3 \times \mathbb{Z}_3]_{\mathbb{Z}_4}$). Lifting principal polarization uncovers a **new strictly non-principally polarized complete-intersection singular-base geometry** $\Gamma_{48} = \ker(\det^2) \subset G_8$ of order 48, with generators $(U_8, V_{12}, W_{12})$ of degrees $\{8,12,12\}$, exact degree-24 syzygy $V_{12}^2 - 4 U_8^3 - 108 W_{12}^2 = 0$, canonical factorization $(\mathbb{C}^2 / G(4,2,2))/\mathbb{Z}_3$, unique lattice class, and **exclusive $(1,2)$ polarization**.
- **Theorem 5 (Physical Admissibility & Synthesis with the 63 Allowed Smooth-Base Scaling-Dimension Pairs):** We independently verify all 63 allowed smooth-base rank-2 scaling-dimension pairs ($28$ non-genuine $+ 35$ genuine, `arXiv:2409.03820`) and compute exact reflection-hyperplane strata, Shapere–Tachikawa central charges $(12c, 24a, 24(c-a))$, and Hofman–Maldacena bounds ($\frac{1}{2} \le a/c \le \frac{5}{4}$) across all 13 irreducible crystallographic CRGs using the complete rank-1 Kodaira slice catalog. Every one of the 13 irreducible CRGs admits a unique $\mathcal{N} \ge 3$ ($a=c, h=2$) central-charge solution as well as explicit unitary $\mathcal{N}=2$ stratifications, sharply separating **absolute** candidates ($A_2, BC_2, G_2, G(3,1,2), G(4,1,2), G(4,2,2), G(6,1,2), G(6,2,2), G(6,3,2), G_{12}$) from **relative-only** candidates ($G_4, G_5, G_8, \Gamma_{48}$).

**Scope boundary (what remains open in PC-11953):** Our results give a complete classification of the isotrivial, completely (iso-)split, rigid extended-automorphism, non-principally polarized CRG, and singular-base orbifold sectors. What remains open for the *entire* PC-11953 problem is: (i) the general *non-isotrivial, non-polynomial* binary-sextic family with generic automorphism group $\mathrm{Aut} = \mathbb{Z}_2$ or $D_2$ (as well as non-isotrivial non-orbifold families in the 1-parameter $D_4, D_6$ strata), and (ii) full non-perturbative 4d SCFT existence proofs (via VOA/bootstrap or string/F-theory constructions) for the geometrically consistent candidates without known UV realizations ($G_{12}$, non-split $G(6,3,2)$, $G(6,1,2)$, $G_4$, $G_5$, $G_8$, $\Gamma_{48}$).

---

## 1. Literature Audit and Open-Sector Map (2005–2026)

A primary-source audit of the rank-two Coulomb-branch classification literature establishes the exact frontier prior to this work:

1. **Polynomial canonical-frame Seiberg–Witten curves (`hep-th/0504070`, `arXiv:2209.09248`, `arXiv:2209.09911`):** Argyres–Crescimanno–Shapere–Wittig (2005) and Argyres–Martone (Parts I & II, 2022) formulated the rank-2 classification as finding binary-sextic families $y^2 = c(x; u, v)$ with holomorphic 1-forms $\Omega_u = x\,dx/y$, $\Omega_v = dx/y$ satisfying the special Kähler (SK) integrability condition $\partial_v \Omega_u - \partial_u \Omega_v = dg$. Restricting to *polynomial* $c(x; u, v)$ over smooth $\mathbb{C}^2$ with principal polarization produced 14 complete solutions, explicitly missing all $\mathcal{N} \ge 3$ theories and all non-polynomial extended-automorphism families.
2. **Automorphism-twist method (`arXiv:2209.10555`, `arXiv:2312.15014`):** Argyres–Martone (Part III, 2022) and Argyres–Martone–Yu (2023/2024) introduced automorphism frames for the 6 enhanced-automorphism strata of $\mathcal{M}_2$ ($D_2, D_4, D_6, \mathrm{GL}_2(3), \mathbb{Z}_{10}, 2D_6 = \mathbb{Z}_3 \rtimes D_4$) and constructed explicit curves *only* for the three rank-2 $\mathcal{N}=4$ super-Yang–Mills Weyl-group theories ($A_2, BC_2, G_2$, living in the 1-parameter $D_6$ and $D_4$ strata). Systematic construction for the three 0-dimensional rigid strata ($\mathrm{GL}_2(3)$ Bolza, $2D_6$, $\mathbb{Z}_{10}$) and non-Weyl isotrivial groups was left open.
3. **Split-to-isotrivial reduction (`arXiv:2405.19395`, JHEP 06 (2025) 095):** Argyres–Moscrop–Thakur–Weaver proved that *every* scale-invariant rank-$r$ SK geometry whose generic fiber is completely split (isomorphic to $E_1 \times \cdots \times E_r$) or completely iso-split (isogenous to $E_1 \times \cdots \times E_r$) has constant coupling matrix $\tau_{ij}$, i.e. is **isotrivial**. At rank 2, every split abelian surface is completely split, reducing the entire split/iso-split sector of PC-11953 to the isotrivial classification.
4. **Allowed scaling-dimension pairs (`arXiv:1801.04542`, `arXiv:1801.01122`, `arXiv:2409.03820`, JHEP 09 (2025) 107):** Caorsi–Cecotti and Argyres–Long–Martone derived the Euler-totient bound $\varphi(n) \le 2r$, giving 23 allowed individual rank-2 scaling dimensions; Argyres–Cecotti–Del Zotto–Martone–Moscrop–Smith (2024/2025) proved the exact non-reflexive $\mathrm{Sp}_J(4,\mathbb{Z})$ eigenvalue compatibility conditions reducing the smooth-base rank-2 scaling-dimension pairs to **63** ($28$ non-genuine $+ 35$ genuine), correcting the earlier 79-pair count.
5. **Isotrivial orbifolds, non-principal polarizations, and singular bases (`arXiv:1804.03152`, `arXiv:1904.10969`, `arXiv:2108.10884`, `arXiv:2204.09682`, `arXiv:2510.02057`):**
   - Argyres–Bourget–Martone (`1904.10969`) classified rank-2 $\mathcal{N} \ge 3$ orbifolds $\mathbb{C}^2 / \Gamma$ under the **principal polarization** assumption $\Gamma \subset \mathrm{Sp}(4,\mathbb{Z})$ (Gottschling's fixed-point stabilizers), identifying 6 unrealized geometries—including $G_{12}$, $G(6,3,2)$, $G(6,1,2)$, and three complete-intersection singular-base geometries $\mathrm{SD}_{16}, M_4(2), \mathrm{Dic}_3 \times \mathbb{Z}_3$—and leaving open whether those three singular-base geometries could be discrete gaugings of freely-generated theories.
   - Cecotti–Del Zotto–Martone–Moscrop (`2108.10884`) sketched $G_5$ and $G_8$ as putative non-principally polarized $\mathcal{N}=3$ isotrivial theories (leaving $G_4$ and $G_{12}$ unfinished in draft comments) without proving the exact polarizations or classifying invariant lattices.
   - Argyres–Bourget–Grimminger–Lotito–Weaver (`2510.02057`) formulated the complete theory of integral symplectic representations $(J, S, \boldsymbol{\tau})$ with arbitrary Dirac pairing polarization $J$ (linking principal polarizations to absolute theories and non-principal polarizations to relative theories with 1-form symmetries) and solved it for real **Weyl groups** $W(\mathfrak{g})$ ($\mathcal{N}=4$ sYM; at rank 2, only $A_2, BC_2, G_2$).
   - Complementary organizational advances include VOA nilpotency index bounds (`arXiv:2503.05975`, $\mathrm{rank} \le \mathfrak{n}-1$) and one-parameter singular-fiber scans (`arXiv:2508.07777`).

Thus, **PC-11953 remains genuinely open**, and the exact algebraic-geometric classification of (i) all non-Weyl rank-2 crystallographic CRG SK structures with arbitrary polarization $(1,d)$, (ii) explicit canonical-frame non-polynomial genus-2 SW curves for the rigid extended-automorphism strata, and (iii) singular-base factorization + non-principally polarized complete intersections directly resolves the core tractable frontier of PC-11953.

---

## 2. Theorem 1: Complete Crystallographic Classification of Rank-2 Complex Reflection Groups

Let $\mathcal{C} = \mathbb{C}^2 / G$ be a scale-invariant isotrivial rank-2 Coulomb branch with freely generated coordinate ring $\mathbb{C}[a_1, a_2]^G \cong \mathbb{C}[u, v]$. By the Chevalley–Shephard–Todd theorem, $G \subset \mathrm{GL}(2,\mathbb{C})$ is a finite **complex reflection group** (CRG). Because $G$ acts as a finite group of holomorphic automorphisms of a fixed abelian surface $A = \mathbb{C}^2 / \Lambda$ ($\Lambda \cong \mathbb{Z}^4$), $G$ must preserve the rank-4 $\mathbb{Z}$-lattice $\Lambda \subset \mathbb{C}^2$, i.e. $G$ must be **crystallographic** with a faithful integral representation $\rho: G \hookrightarrow \mathrm{GL}(4,\mathbb{Z})$ satisfying
$$\rho \otimes_{\mathbb{Z}} \mathbb{C} \;\cong\; V \oplus \bar{V},$$
where $V \cong \mathbb{C}^2$ is the defining 2-dimensional complex reflection representation of $G$.

**Theorem 1 (Exact Crystallographic Exhaustion in Rank 2).** *A finite rank-2 complex reflection group $G \subset \mathrm{GL}(2,\mathbb{C})$ preserves a rank-4 $\mathbb{Z}$-lattice $\Lambda \subset \mathbb{C}^2$ if and only if $G$ belongs to one of three exhaustive lists:*
1. ***Four primitive irreducible groups:*** $G_4$ ($|G|=24$, degrees $\{4,6\}$), $G_5$ ($|G|=72$, degrees $\{6,12\}$), $G_8$ ($|G|=96$, degrees $\{8,12\}$), and $G_{12} \cong \mathrm{GL}_2(3)$ ($|G|=48$, degrees $\{6,8\}$).
2. ***Nine irreducible imprimitive groups:*** the three real Weyl groups $A_2 = G(3,3,2)$ ($\{2,3\}$), $BC_2 = G(2,1,2) \cong G(4,4,2)$ ($\{2,4\}$), $G_2 = G(6,6,2)$ ($\{2,6\}$), and the six non-real imprimitive groups $G(3,1,2)$ ($\{3,6\}$), $G(4,1,2)$ ($\{4,8\}$), $G(4,2,2)$ ($\{4,4\}$), $G(6,1,2)$ ($\{6,12\}$), $G(6,2,2)$ ($\{6,6\}$), $G(6,3,2)$ ($\{4,6\}$).
3. ***Fifteen reducible product groups:*** $\mathbb{Z}_{m_1} \times \mathbb{Z}_{m_2}$ with $m_1 \le m_2 \in \{1, 2, 3, 4, 6\}$ (degrees $\{m_1, m_2\}$).

*Proof.* For every $g \in G$, $\rho(g) \in \mathrm{GL}(4,\mathbb{Z})$ forces its characteristic polynomial on $V \oplus \bar{V}$ to lie in $\mathbb{Z}[t]$; in particular, $\mathrm{tr}_{\rho}(g) = 2\,\mathrm{Re}\,\mathrm{tr}_V(g) \in \mathbb{Z}$.

1. **Reflection-order bound:** If $r \in G$ is a complex reflection of order $m \ge 2$ (eigenvalues $\{1, e^{2\pi i/m}\}$ on $V$), its characteristic polynomial on $V \oplus \bar{V}$ is $(t-1)^2(t^2 - 2\cos(2\pi/m)\,t + 1) \in \mathbb{Z}[t]$, whence $2\cos(2\pi/m) \in \mathbb{Z}$, forcing $m \in \{2, 3, 4, 6\}$. This immediately classifies all reducible CRGs as $\mathbb{Z}_{m_1} \times \mathbb{Z}_{m_2}$ with $m_1, m_2 \in \{1, 2, 3, 4, 6\}$ (15 unordered pairs).
2. **Center-order bound:** If $z I_2 \in Z(G)$ is a scalar of order $k$, its characteristic polynomial on $V \oplus \bar{V}$ is $(t^2 - 2\cos(2\pi/k)\,t + 1)^2 \in \mathbb{Z}[t]$, forcing $2\cos(2\pi/k) \in \mathbb{Z}$, hence $k \in \{1, 2, 3, 4, 6\}$ (so $|Z(G)|$ divides $4$ or $6$).
3. **Imprimitive groups $G(m, p, 2)$ ($p \mid m$, $m \ge 2$):** Every $G(m, p, 2)$ contains $g_1 = \mathrm{diag}(\zeta_m, \zeta_m^{-1})$, whose trace on $V \oplus \bar{V}$ is $4\cos(2\pi/m) \in \mathbb{Z}$. By Niven's theorem, the only rational values of $\cos(\pi q)$ are $0, \pm \frac{1}{2}, \pm 1$, so $4\cos(2\pi/m) \in \mathbb{Z} \iff 2\cos(2\pi/m) \in \mathbb{Z} \iff m \in \{1, 2, 3, 4, 6\}$. Enumerating all $p \mid m$ with $m \in \{2, 3, 4, 6\}$, removing the reducible case $G(2,2,2) \cong \mathbb{Z}_2 \times \mathbb{Z}_2$ and the isomorphism $G(4,4,2) \cong G(2,1,2) = BC_2$, yields precisely the 9 irreducible imprimitive groups above.
4. **Exclusion of all 15 non-crystallographic primitive Shephard–Todd groups $G_4, \dots, G_{22}$:**
   - The reflection-order bound $m \in \{2, 3, 4, 6\}$ immediately eliminates $G_{16}, G_{17}, G_{18}, G_{19}$ (all possess order-5 reflections).
   - The center-order bound $|Z(G)| \mid 4$ or $6$ eliminates $G_7$ ($|Z|=12$), $G_9$ ($|Z|=8$), $G_{10}$ ($|Z|=12$), $G_{11}$ ($|Z|=24$), $G_{15}$ ($|Z|=12$), and $G_{21}$ ($|Z|=12$).
   - For the five remaining non-crystallographic candidates ($G_6, G_{13}, G_{14}, G_{20}, G_{22}$), explicit elements $g \in G$ violate $2\,\mathrm{Re}\,\mathrm{tr}_V(g) \in \mathbb{Z}$:
     - **$G_6$** ($|G|=48$, $|Z|=4$, contains $G_4$ and $i I_2$): for $g = i\,r_3$ with $r_3 \in G_4$ of eigenvalues $(1, \omega)$, $2\,\mathrm{Re}\,\mathrm{tr}_V(g) = 2\,\mathrm{Re}(i + i\omega) = -\sqrt{3} \notin \mathbb{Z}$.
     - **$G_{13}$** ($|G|=96$, $|Z|=4$, contains $G_{12}$ and $i I_2$): for $g = i\,A_{\mathrm{Bolza}}$ with $\mathrm{tr}_V(A_{\mathrm{Bolza}}) = i\sqrt{2}$, $2\,\mathrm{Re}\,\mathrm{tr}_V(g) = -2\sqrt{2} \notin \mathbb{Z}$.
     - **$G_{14}$** ($|G|=144$, $|Z|=6$, contains $G_{12}$ and $\omega I_2$): for $g = \omega\,A_{\mathrm{Bolza}}$, $2\,\mathrm{Re}\,\mathrm{tr}_V(g) = -\sqrt{6} \notin \mathbb{Z}$.
     - **$G_{20}$ and $G_{22}$** (both contain the binary icosahedral group $2I \subset \mathrm{SU}(2)$): an order-5 element $g \in 2I$ has eigenvalues $(\zeta_5, \zeta_5^4)$ on $V$, giving $2\,\mathrm{Re}\,\mathrm{tr}_V(g) = 4\cos(2\pi/5) = \sqrt{5} - 1 \notin \mathbb{Z}$.
   - Conversely, explicit faithful representations in $\mathrm{GL}(4,\mathbb{Z})$ for $G_4, G_5, G_8, G_{12}$ and all 9 irreducible imprimitive groups are constructed in Section 3 (and verified in `verify.py`). $\square$

---

## 3. Theorem 2: Complete Lattice, Polarization $(1, d)$, Rigidity, and Split/Smooth Classification of All 10 Non-Real Irreducible Rank-2 CRGs

For the 3 real rank-2 Weyl groups $A_2, BC_2, G_2$ (trace field $K = \mathbb{Q}$, $V \cong \bar{V}$), the space of invariant symmetric forms $\mathrm{Sym}^2(V)^G$ is 1-dimensional, giving a 1-dimensional conformal manifold $\tau = \tau_0 C_{\mathfrak{g}}$ ($\tau_0 \in \mathbb{H}_1$) and exact integral symplectic representations classified in `arXiv:2510.02057` ($A_2$: one $(1,1)$ + one $(1,3)$; $BC_2$: two $(1,1)$ [split & non-split] + one $(1,2)$; $G_2$: one $(1,1)$ + one $(1,3)$).

We now solve the **complete classification for all 10 non-real irreducible crystallographic rank-2 CRGs**, whose trace fields $K_G = \mathbb{Q}(\{\mathrm{tr}_V(g)\})$ are imaginary quadratic: $K_G \in \{\mathbb{Q}(\omega), \mathbb{Q}(i), \mathbb{Q}(\sqrt{-2})\}$.

### 3.1 Rigidity, Pairing Uniqueness, and Prime-Exhaustion Lemma

**Lemma 2.1 (Rigidity & Unique Primitive Pairing).** *Let $G \subset \mathrm{GL}(2,\mathbb{C})$ be any of the 10 non-real irreducible crystallographic rank-2 CRGs with trace field $K_G \in \{\mathbb{Q}(\omega), \mathbb{Q}(i), \mathbb{Q}(\sqrt{-2})\}$, and let $\rho: G \hookrightarrow \mathrm{GL}(4,\mathbb{Z})$ be any faithful integral realization with $\rho \otimes \mathbb{C} \cong V \oplus \bar{V}$. Then:*
1. *$\mathrm{End}_{\mathbb{Q}[G]}(\mathbb{Q}^4) \cong K_G$ ($\dim_{\mathbb{Q}} = 2$), and the endomorphism ring $\mathrm{End}_{\mathbb{Z}[G]}(\Lambda)$ is a quadratic order $\mathcal{O}_f = \mathbb{Z} + f\,\mathcal{O}_{K_G}$ of conductor $f \ge 1$ inside the Euclidean PID $\mathcal{O}_{K_G}$.*
2. *The space of $G$-invariant skew-symmetric bilinear forms $(\Lambda^2 \mathbb{Q}^4)^G$ is **1-dimensional** over $\mathbb{Q}$. Consequently, every $G$-invariant lattice $\Lambda$ carries a **unique** (up to sign) primitive integral Dirac pairing $J_\Lambda$, with uniquely determined Smith Normal Form invariant factors $(1, d_\Lambda)$.*
3. *The fixed locus $\mathrm{Fix}(S_\Lambda) \subset \mathbb{H}_2$ is a **single isolated point** $\tau_\Lambda \in \mathbb{H}_2$ ($\dim_{\mathbb{C}} = 0$). In particular, every non-real irreducible rank-2 CRG Coulomb-branch geometry is strictly **rigid** (zero exactly marginal deformations).*

*Proof.* Since $V$ is unitary and irreducible with $K_G \not\subset \mathbb{R}$, $V \not\cong \bar{V} \cong V^*$. By Schur's lemma, $\mathrm{End}_{\mathbb{C}[G]}(V \oplus \bar{V}) \cong \mathbb{C} \times \mathbb{C}$, so $\mathrm{End}_{\mathbb{Q}[G]}(\mathbb{Q}^4) \cong K_G$. For exterior squares, $\Lambda^2(V \oplus \bar{V}) = \Lambda^2 V \oplus \Lambda^2 \bar{V} \oplus (V \otimes \bar{V})$. Since $G$ contains a complex reflection ($\det_V(r) \neq 1$), $(\Lambda^2 V)^G = (\Lambda^2 \bar{V})^G = 0$, whereas $\dim_{\mathbb{C}}(V \otimes \bar{V})^G = \dim_{\mathbb{C}}\mathrm{Hom}_G(V, V) = 1$, proving $\dim_{\mathbb{Q}}(\Lambda^2 \mathbb{Q}^4)^G = 1$. Finally, the tangent space to $\mathrm{Fix}(S_\Lambda) \subset \mathbb{H}_2$ is $(\mathrm{Sym}^2 V)^G \cong \mathrm{Hom}_G(V^*, V)_{\mathrm{sym}} = 0$ because $V^* \cong \bar{V} \not\cong V$; the unique traceless real element $I_c \in \mathrm{End}_{\mathbb{R}[G]}(\mathbb{R}^4)$ with $I_c^2 = -I_4$ and $J_\Lambda I_c$ definite determines the unique fixed point $\tau_\Lambda \in \mathbb{H}_2$. $\square$

**Lemma 2.2 (Exhaustiveness of Plesken–Pohst Centering at $p \in \{2, 3\}$).** *For every one of the 10 non-real irreducible rank-2 crystallographic CRGs, every $G$-invariant rank-4 lattice $\Lambda \subset \mathbb{Q}^4$ is $\mathrm{GL}_G(4,\mathbb{Q})$-equivalent (i.e., $K_G^\times$-equivalent) to a lattice reached from a base lattice $\Lambda_0$ by a finite chain of maximal proper $G$-invariant sublattices of $p$-power index with $p \in \{2, 3\}$.*

*Proof.* For all 10 groups, $|G| = 2^a 3^b$ and $\mathrm{disc}(\mathcal{O}_{K_G}) \in \{-3, -4, -8\}$, so every prime $p \ge 5$ divides neither $|G|$ nor $\mathrm{disc}(\mathcal{O}_{K_G})$. By Maschke's and Wedderburn's theorems, $\mathbb{Z}_p[G]$ is a maximal $\mathbb{Z}_p$-order in $\mathbb{Q}_p[G] \cong \mathrm{Mat}_2(K_{G,p})$ for all $p \ge 5$, so every local $\mathbb{Z}_p[G]$-lattice $\Lambda_p$ equals $\mathfrak{a}_p \Lambda_{0,p}$ for a fractional $\mathcal{O}_{K_G,p}$-ideal $\mathfrak{a}_p$. Because $\mathcal{O}_{K_G} \in \{\mathbb{Z}[\omega], \mathbb{Z}[i], \mathbb{Z}[\sqrt{-2}]\}$ has **class number $h_{K_G} = 1$**, the global fractional ideal $\prod_{p \ge 5} \mathfrak{a}_p$ is principal, say $(\alpha)$ with $\alpha \in K_G^\times$. Scaling $\Lambda \mapsto \alpha^{-1} \Lambda$ makes $\Lambda_p = \Lambda_{0,p}$ for all $p \ge 5$, leaving only local modifications at $p \in \{2, 3\}$, which are exhaustively enumerated by the Plesken–Pohst centering graph over $\mathbb{F}_2^4$ and $\mathbb{F}_3^4$. $\square$

### 3.2 Complete Classification Table and Exact Obstruction Proofs

Executing the exact Plesken–Pohst centering algorithm over $p \in \{2, 3\}$, computing the exact symplectic Darboux basis $P \in \mathrm{GL}(4,\mathbb{Z})$ with $P^T J_\Lambda P = \bigl(\begin{smallmatrix}0 & D \\ -D & 0\end{smallmatrix}\bigr)$, testing all $\mathrm{Aut}(G)$-twisted intertwiner cosets $X \rho(g) = \rho(\alpha(g)) X$, extracting the exact fixed period matrix $\tau_\Lambda \in \mathbb{H}_2$, and evaluating all 10 even genus-2 Siegel theta-nulls $\vartheta\bigl[\begin{smallmatrix}a\\b\end{smallmatrix}\bigr](0,\tau_\Lambda)$ for every principally polarized $(1,1)$ lattice (recall $\chi_{10}(\tau) = 0 \iff$ at least one even theta-null vanishes $\iff$ the principally polarized abelian surface splits as $E_1 \times E_2$) proves:

**Theorem 2 (Complete Non-Real Irreducible Rank-2 CRG SK Classification).** *Up to untwisted $\mathrm{GL}_G(4,\mathbb{Q})$-equivalence, the 10 non-real irreducible crystallographic rank-2 CRGs admit **22** integral symplectic lattice classes, which collapse under $\mathrm{Aut}(G)$-twisted equivalence to **18** genuinely distinct rigid special Kähler structures:*

| Group $G$ | Type | $|G|$ | $\Delta$ | $K_G$ | Untw. | $\mathrm{Aut}(G)$ | Polarization $(1,d)$, $\mathrm{disc}(\mathrm{End}_G)$, Fiber Geometry | Principal $(1,1)$? |
|---|---|---|---|---|---|---|---|---|
| **$G_4$** | Prim. | 24 | $\{4,6\}$ | $\mathbb{Q}(\omega)$ | 3 | **3** | $(1,3)$ [$-12$, non-max $\mathbb{Z}[2\omega]$]; $(1,6)\times 2$ [$-3$, $\mathbb{Z}[\omega]$] | **FORBIDDEN** ($d_{\min}=3$) |
| **$G_5$** | Prim. | 72 | $\{6,12\}$ | $\mathbb{Q}(\omega)$ | 2 | **1** | $(1,6)$ [$-3$, $\mathbb{Z}[\omega]$] (2 untwisted merge under $\mathrm{Aut}(G_5)$) | **FORBIDDEN** ($d=6$ only) |
| **$G_8$** | Prim. | 96 | $\{8,12\}$ | $\mathbb{Q}(i)$ | 1 | **1** | $(1,2)$ [$-4$, $\mathbb{Z}[i]$] | **FORBIDDEN** ($d=2$ only) |
| **$G_{12}$** | Prim. | 48 | $\{6,8\}$ | $\mathbb{Q}(\sqrt{-2})$ | 1 | **1** | **$(1,1)$** [$-8$, $\mathbb{Z}[\sqrt{-2}]$], **smooth genus-2 Bolza Jacobian** | **EXCLUSIVELY $(1,1)$** |
| **$G(3,1,2)$** | Impr. | 18 | $\{3,6\}$ | $\mathbb{Q}(\omega)$ | 3 | **3** | $(1,1)$ [$-3$, split $E_\omega^2$]; $(1,3)\times 2$ [$-3$, $\mathrm{Swap}=\pm 1$ on $\mathbb{Z}_3$] | Yes (1 pp + 2 npp) |
| **$G(4,1,2)$** | Impr. | 32 | $\{4,8\}$ | $\mathbb{Q}(i)$ | 2 | **2** | $(1,1)$ [$-4$, split $E_i^2$]; $(1,2)$ [$-4$] | Yes (1 pp + 1 npp) |
| **$G(4,2,2)$** | Impr. | 16 | $\{4,4\}$ | $\mathbb{Q}(i)$ | 4 | **2** | $(1,1)$ [$-4$, split $E_i^2$, 3 untw. merge]; $(1,2)$ [$-4$] | Yes (1 pp + 1 npp) |
| **$G(6,1,2)$** | Impr. | 72 | $\{6,12\}$ | $\mathbb{Q}(\omega)$ | 1 | **1** | **$(1,1)$** [$-3$, split $E_\omega^2$] | **EXCLUSIVELY $(1,1)$** |
| **$G(6,2,2)$** | Impr. | 36 | $\{6,6\}$ | $\mathbb{Q}(\omega)$ | 3 | **2** | $(1,1)$ [$-3$, split $E_\omega^2$]; $(1,3)$ [$-3$, 2 untw. merge] | Yes (1 pp + 1 npp) |
| **$G(6,3,2)$** | Impr. | 24 | $\{4,6\}$ | $\mathbb{Q}(\omega)$ | 2 | **2** | **$(1,1)$** [$-3$, split $E_\omega^2$] & **$(1,1)$** [$-12$, **smooth $\mathrm{Jac}(y^2=x^6-1)$**] | **EXCLUSIVELY $(1,1)$ (2)** |
| **Total** | — | — | — | — | **22** | **18** | **8 principal** (6 split + 2 smooth genus-2) + **10 non-principal** | — |

**Remarkable Arithmetic Explanations of Key Obstructions & Splits:**
1. **Why $G_5$ forces $d = 6$ on EVERY invariant lattice (2-adic & 3-adic proof):** In the standard generators $s_4 = \bigl(\begin{smallmatrix}1&0\\1&\omega\end{smallmatrix}\bigr)$, $t_4 = \bigl(\begin{smallmatrix}\omega&-\omega\\0&1\end{smallmatrix}\bigr)$, and $\omega I_2 \in G_5$, the presence of scalar $\omega I_2$ forces every $G_5$-invariant lattice $\Lambda$ to be a free rank-2 $\mathbb{Z}[\omega]$-module, $\Lambda = P\,\mathbb{Z}[\omega]^2$ ($P \in \mathrm{GL}_2(\mathbb{Q}(\omega))$). The unique primitive $G_5$-invariant Hermitian form on $\mathbb{Z}[\omega]^2$ is
   $$H_{G_5} = \begin{pmatrix} 3 & \omega - 1 \\ \omega^2 - 1 & 3 \end{pmatrix}, \qquad \det(H_{G_5}) = 6,$$
   giving symplectic form $E(u, v) = \frac{2}{\sqrt{3}}\,\mathrm{Im}(u^\dagger H_{G_5} v)$ with $\det(E) = 36$ and $\mathrm{SNF}(E) = (1, 1, 6, 6)$. On any $\Lambda = P\,\mathbb{Z}[\omega]^2$, the primitive polarization invariant $d_\Lambda = \lambda^2 N(\det P) \cdot 6$ ($\lambda \in \mathbb{Q}_{>0}$). Since $2$ is inert in $\mathbb{Q}(\omega)$, $v_2(N(\det P))$ is always even, so $v_2(d_\Lambda)$ is always **odd** ($2 \mid d_\Lambda$). At the ramified prime $(1-\omega)$ above $3$, $G_5 \bmod (1-\omega) \cong \mathrm{SL}(2,\mathbb{F}_3)$ acts **irreducibly** on $\mathbb{F}_3^2$, so $\Lambda_3$ is locally unique up to $(1-\omega)^{\mathbb{Z}}$, forcing $v_3(N(\det P))$ to be even and hence $v_3(d_\Lambda)$ to be **odd** ($3 \mid d_\Lambda$). Thus $6 \mid d_\Lambda$, and exact centering gives $d_\Lambda = 6$ for both untwisted lattices (which merge under $\mathrm{Aut}(G_5)$).
2. **Why $G_4$ achieves $(1, 3)$ while $G_5$ cannot:** Because $\omega I_2 \notin G_4$, $G_4$ admits a non-$\mathbb{Z}[\omega]$-module lattice of index $8$ in $\mathbb{Z}[\omega]^2$ whose endomorphism ring is the conductor-$2$ order $\mathbb{Z}[2\omega]$ ($\mathrm{disc} = -12$). Breaking $\mathbb{Z}[\omega] \to \mathbb{Z}[2\omega]$ removes the 2-adic parity obstruction while preserving the 3-adic irreducibility of $\mathrm{SL}(2,\mathbb{F}_3)$, lowering $(1,6)$ to $(1,3)$. Moreover, the two $(1,6)$ lattices of $G_4$ stay inequivalent under $\mathrm{Aut}(G_4)$ because the automorphism exchanging them in $G_5$ multiplies generators by $\omega \notin G_4$.
3. **Why $G(3,1,2)$ has two distinct $(1,3)$ structures while $G(6,2,2)$ has only one:** Modulo $(1-\omega)$, $\mathrm{Swap}$ has two invariant $\mathbb{F}_3$-lines $\langle(1,1)\rangle$ and $\langle(1,-1)\rangle$, yielding two index-3 sublattices $L_\pm$ with polarization $(1,3)$ on which $\mathrm{Swap}$ acts on $\Lambda^\vee/\Lambda$ by $+1$ vs $-1$. Since $-I \notin G(3,1,2)$, no automorphism of $G(3,1,2)$ maps $\mathrm{Swap} \mapsto -\mathrm{Swap}$, keeping $L_+$ and $L_-$ distinct; in $G(6,2,2)$, $-I \in G(6,2,2)$ provides the outer automorphism merging them.
4. **Two distinct principally polarized geometries for $G(6,3,2)$:** $G(6,3,2)$ has $\mathrm{End} = \mathbb{Z}[\omega]$ on the split lattice $E_\omega \times E_\omega$ ($\tau = \mathrm{diag}(\omega, \omega)$, 1 vanishing even theta-null) and $\mathrm{End} = \mathbb{Z}[2\omega]$ ($\mathrm{disc} = -12$) on a second index-4 lattice with
   $$\tau_{2D_6} = \begin{pmatrix} \frac{2i}{\sqrt{3}} & 1 - \frac{i}{\sqrt{3}} \\ 1 - \frac{i}{\sqrt{3}} & \frac{2i}{\sqrt{3}} \end{pmatrix} \;\sim_{\mathrm{Sp}(4,\mathbb{Z})}\; \frac{i}{\sqrt{3}} \begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix},$$
   having **zero** vanishing even theta-nulls—identifying it as the irreducible smooth genus-2 Jacobian $\mathrm{Jac}(y^2 = x^6 - 1)$ with automorphism group $2D_6 \cong G(6,3,2)$!

---

## 4. Theorem 3: Explicit Non-Polynomial Canonical-Frame Genus-2 Seiberg–Witten Curves for All Rigid Extended-Automorphism Strata of $\mathcal{M}_2$

In Argyres–Martone III (`arXiv:2209.10555`, Table 1), the moduli space $\mathcal{M}_2$ of smooth genus-2 curves has six enhanced-automorphism strata: one 2-dimensional ($D_2$), two 1-dimensional ($D_4, D_6$, where the three rank-2 $\mathcal{N}=4$ sYM curves $A_2, BC_2, G_2$ were constructed in `2209.10555` and `2312.15014`), and **three 0-dimensional rigid points**:
1. $\mathrm{Aut} = \mathrm{GL}_2(3) \cong G_{12}$ (order 48): Bolza curve $y^2 = x(x^4 - 1)$, $\tau = \frac{i\sqrt{2}-1}{3}\bigl(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\bigr)$;
2. $\mathrm{Aut} = 2D_6 = \mathbb{Z}_3 \rtimes D_4 \cong G(6,3,2)$ (order 24): $y^2 = x^6 - 1$, $\tau = \frac{i}{\sqrt{3}}\bigl(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\bigr)$;
3. $\mathrm{Aut} = \mathbb{Z}_{10}$ (order 10): $y^2 = x(x^5 - 1)$, $\tau = \bigl(\begin{smallmatrix}\zeta_5 & \zeta_5+\zeta_5^3 \\ \zeta_5+\zeta_5^3 & -\zeta_5^4\end{smallmatrix}\bigr)$.

We completely resolve all three rigid points via a general closed-form pullback theorem.

### 4.1 Covariant Jacobian Pullback Theorem

**Theorem 3A (Automorphism-Frame to Canonical-Frame Pullback).** *Let $\Sigma_0: y^2 = c_0(x)$ be a rigid smooth genus-2 curve with homogeneous binary sextic $C_0(x_1, x_2) = x_2^6 c_0(x_1/x_2)$ and holomorphic 1-forms $\omega_1 = \frac{dx}{y}$, $\omega_2 = \frac{x\,dx}{y}$. Suppose a subgroup $G \subseteq \mathrm{Aut}(\Sigma_0)$ acts on $H^{1,0}(\Sigma_0) \cong \mathbb{C}^2$ as a complex reflection group with fundamental invariant polynomials $u(a_1, a_2)$, $v(a_1, a_2)$ of degrees $(\Delta_u, \Delta_v)$ and Jacobian $J = \frac{\partial(u, v)}{\partial(a_1, a_2)}$. Then the automorphism-frame Seiberg–Witten differential $\lambda_{\mathrm{SW}} = (a_1 + a_2 x)\frac{dx}{y}$ maps under the exact Möbius transformation*
$$X = \frac{\Omega_u}{\Omega_v} = \frac{v_2 - v_1 x}{-u_2 + u_1 x} \quad \Longleftrightarrow \quad x = \frac{u_2 X + v_2}{u_1 X + v_1}, \qquad Y = -\frac{(u_1 X + v_1)^3}{\det J}\, y$$
*to the **single-valued canonical-frame Seiberg–Witten family** over $\mathcal{C}^* = \mathbb{C}^2 \setminus \{\det J = 0\}$ with $\Omega_u = X\frac{dX}{Y}$, $\Omega_v = \frac{dX}{Y}$, and*
$$Y^2 \;=\; c(X; u, v) \;=\; \frac{1}{(\det J)^2}\, C_0\!\left(u_2 X + v_2,\; u_1 X + v_1\right),$$
*where $u_i = \partial_{a_i} u$ and $v_i = \partial_{a_i} v$. The right-hand side is $G$-invariant, hence a single-valued rational (non-polynomial) binary sextic in $X$ over $\mathbb{C}(u, v)$ that identically satisfies the Argyres–Martone SK integrability PDE $\partial_v \Omega_u - \partial_u \Omega_v = d\bigl(\sum_{s=0}^3 b_s(u,v) X^s/Y\bigr)$.*

*Proof.* By the inverse-function theorem, $\Omega_u = \partial_u \lambda_{\mathrm{SW}} = \frac{v_2 - v_1 x}{\det J}\frac{dx}{y}$ and $\Omega_v = \partial_v \lambda_{\mathrm{SW}} = \frac{-u_2 + u_1 x}{\det J}\frac{dx}{y}$. Differentiating $x = (u_2 X + v_2)/(u_1 X + v_1)$ gives $dx = -\det(J)\,dX/(u_1 X + v_1)^2$ and $-u_2 + u_1 x = \det(J)/(u_1 X + v_1)$, so $\Omega_v = -\det(J)\,dX/[(u_1 X + v_1)^3 y] = dX/Y$ and $\Omega_u = X\,dX/Y$. Substituting $x_1 = u_2 X + v_2$, $x_2 = u_1 X + v_1$ into $Y^2 = x_2^6 y^2 / (\det J)^2 = C_0(x_1, x_2)/(\det J)^2$ yields the stated rational sextic. Because $(\Omega_u, \Omega_v)$ are single-valued on $\mathcal{C}^*$ and pull back to exact coordinate derivatives $\partial_u \lambda_{\mathrm{SW}}, \partial_v \lambda_{\mathrm{SW}}$ in the automorphism frame, their cohomology classes satisfy $\partial_v[\Omega_u] - \partial_u[\Omega_v] = 0$, guaranteeing an exact meromorphic primitive $g(X) = \sum_{s=0}^3 b_s X^s/Y$ with $\partial_v \Omega_u - \partial_u \Omega_v = dg$. $\square$

### 4.2 Explicit Non-Polynomial Canonical-Frame Curve for Bolza $G_{12}$ ($\Delta = \{6, 8\}$)

On the Bolza curve $C_0(x_1, x_2) = x_1 x_2(x_1^4 - x_2^4)$, the automorphism group $G_{12} = \mathrm{GL}_2(3)$ (order 48, 12 order-2 reflections) has fundamental invariants
$$u = f_6(a_1, a_2) = a_1 a_2 (a_1^4 - a_2^4), \qquad v = f_8(a_1, a_2) = a_1^8 + 14 a_1^4 a_2^4 + a_2^8,$$
with squared Jacobian $(\det J)^2 = 64(v^3 - 108 u^4)$ (defining the single knotted $I_0^*$ stratum of scaling dimension $\Delta^{\mathrm{sing}} = 24$). Applying Theorem 3A produces the exact single-valued, non-polynomial canonical-frame Seiberg–Witten curve:
$$Y^2 \;=\; \frac{P_{\mathrm{Bolza}}(X; u, v)}{64\,(v^3 - 108 u^4)},$$
where
$$\begin{aligned}
P_{\mathrm{Bolza}}(X; u, v) \;=\;&\; 262144\, u^3(27 u^4 - 7 v^3)
\;-\; 32768\, v^2(135 u^4 + v^3)\,X \\
&\;-\; 20480\, u v(189 u^4 + 5 v^3)\,X^2
\;-\; 5120\, u^2(216 u^4 + 25 v^3)\,X^3 \\
&\;-\; 77760\, u^3 v^2\,X^4
\;-\; 8\, v(3024 u^4 - v^3)\,X^5
\;-\; u(3456 u^4 - 5 v^3)\,X^6.
\end{aligned}$$
*(Under the weighted rescaling $X = 8\tilde{X}$, $v = 3V$, $u = U$, all high powers of $2$ and $3$ cancel cleanly to $P_{\mathrm{Bolza}}/(2^{18}\cdot 27) = U^3(U^4 - 7V^3) - 9 V^2(5U^4+V^3)\tilde{X} - 15UV(7U^4+5V^3)\tilde{X}^2 - 10U^2(8U^4+25V^3)\tilde{X}^3 - 405 U^3 V^2 \tilde{X}^4 - 3V(112U^4 - V^3)\tilde{X}^5 - U(128U^4 - 5V^3)\tilde{X}^6$.)*

**Exact Verification (Theorem 3B):**
1. **SK Integrability PDE:** $\partial_u c - X \partial_v c = 2 c g' - c' g$ holds identically with **zero symbolic residual** for the exact rational coefficients
   $$b_0 = \frac{168\,u^2 v}{108 u^4 - v^3}, \quad b_1 = \frac{162\,u^3}{108 u^4 - v^3}, \quad b_2 = \frac{-3\,v^2}{8(108 u^4 - v^3)}, \quad b_3 = \frac{-15\,u v}{32(108 u^4 - v^3)}.$$
   As a negative control, adding a single homogeneous perturbation $u^7$ to $P_{\mathrm{Bolza}}$ renders the linear system for $(b_0, b_1, b_2, b_3)$ inconsistent.
2. **Clebsch–Igusa Isotriviality:** Evaluating the Clebsch transvectant invariants $(A, B, C)$ of $P_{\mathrm{Bolza}}(X; u, v)$ yields $A = \frac{1}{3}(v^3 - 108 u^4)^3 \neq 0$, $B \equiv 0$, $C \equiv 0$, matching the reference Bolza sextic $x^5 - x$ ($A = \frac{1}{3}, B = 0, C = 0$) identically across $\mathcal{C}^*$.
3. **Why `arXiv:2209.09248` missed it:** The simple pole $(v^3 - 108 u^4)^{-1}$ cannot be removed by any polynomial rescaling of $(X, Y)$ preserving the canonical 1-form basis $(\Omega_u, \Omega_v) = (X\,dX/Y, dX/Y)$.

### 4.3 Explicit Non-Polynomial Canonical-Frame Curve for Non-Split $G(6,3,2) \cong 2D_6$ ($\Delta = \{4, 6\}$)

On the $2D_6$ curve $C_0(x_1, x_2) = x_1^6 - x_2^6$, the automorphism group $2D_6 = \langle \mathrm{diag}(\zeta_6, \zeta_6^2), \bigl(\begin{smallmatrix}0&i\\i&0\end{smallmatrix}\bigr), -I_2 \rangle \cong G(6,3,2)$ (order 24, 8 order-2 reflections in two conjugacy classes) has fundamental invariants
$$u = g_4(a_1, a_2) = a_1^2 a_2^2, \qquad v = g_6(a_1, a_2) = a_1^6 - a_2^6,$$
with squared Jacobian $(\det J)^2 = 144\,u(v^2 + 4 u^3)$ (defining two $I_0^*$ strata: unknotted $u = 0$ of dimension $4$, and knotted $v^2 + 4 u^3 = 0$ of dimension $12$). Applying Theorem 3A yields the exact single-valued, non-polynomial canonical-frame Seiberg–Witten curve for the **non-split** $G(6,3,2)$ geometry (Lattice #2 of Theorem 2):
$$Y^2 \;=\; \frac{P_{2D_6}(X; u, v)}{144\,u\,(v^2 + 4 u^3)},$$
where
$$\begin{aligned}
P_{2D_6}(X; u, v) \;=\;&\; -46656\, v(5 u^6 + 5 u^3 v^2 + v^4)
\;-\; 93312\, u(2 u^6 + 4 u^3 v^2 + v^4)\,X \\
&\;-\; 77760\, u^2 v(3 u^3 + v^2)\,X^2
\;-\; 34560\, u^3(2 u^3 + v^2)\,X^3 \\
&\;-\; 8640\, u^4 v\,X^4
\;-\; 2304\, u^5\,X^5
\;+\; 64\, u^3 v\,X^6.
\end{aligned}$$

**Exact Verification (Theorem 3C):**
1. **SK Integrability PDE:** Identically zero symbolic residual with exact primitive coefficients
   $$b_0 = \frac{15\,u v}{2(4 u^3 + v^2)}, \quad b_1 = \frac{14 u^3 - v^2}{2 u(4 u^3 + v^2)}, \quad b_2 = \frac{-v}{2(4 u^3 + v^2)}, \quad b_3 = \frac{u}{9(4 u^3 + v^2)}.$$
2. **Clebsch–Igusa Isotriviality:** Exact constant ratios $B/A^2 = \frac{1}{6}$, $C/A^3 = 0$, identical to the reference $2D_6$ sextic $x^6 - 1$.

### 4.4 The Third Rigid Point: $\mathbb{Z}_{10}$ ($y^2 = x(x^5 - 1)$)

On $y^2 = x(x^5 - 1)$, the generator $g: (x, y) \mapsto (\zeta_5 x, \zeta_{10} y)$ acts on $H^{1,0}$ with eigenvalues $(\zeta_{10}, \zeta_{10}^3)$ and on $H_1(\Sigma, \mathbb{Z}) \cong \mathbb{Z}^4$ via the companion matrix of the cyclotomic polynomial $\Phi_{10}(t) = t^4 - t^3 + t^2 - t + 1$. Exact computation establishes:
1. **No complex reflections:** No nontrivial power of $g$ has eigenvalue $1$ on $V$, so $R(\mathbb{Z}_{10}) = \{1\}$ and the codimension-1 discriminant locus $\mathcal{V}_{\mathrm{codim}\,1}$ is **empty**.
2. **Non-complete-intersection singular base:** The invariant ring $\mathbb{C}[a_1, a_2]^{\mathbb{Z}_{10}}$ has **5 minimal generators** $a_1 a_2^3, a_1^4 a_2^2, a_1^7 a_2, a_2^{10}, a_1^{10}$ of degrees $\{4, 6, 8, 10, 10\}$ (not a complete intersection; similarly $\mathbb{Z}_5$ has 4 minimal generators of degrees $\{3, 4, 5, 5\}$).
3. **2D polarization cone:** $\dim_{\mathbb{Q}}(\Lambda^2 \mathbb{Q}^4)^{\mathbb{Z}_{10}} = 2$, spanned by two principally polarized basis forms (reflecting the real quadratic field $\mathbb{Q}(\sqrt{5}) \subset \mathbb{Q}(\zeta_{10})$).
4. **Physical obstruction:** Because $\mathcal{V}_{\mathrm{codim}\,1} = \emptyset$, the rigid SK metric on $\mathbb{C}^2 \setminus \{0\} / \mathbb{Z}_{10}$ is globally flat (zero massless charged states at codimension 1, $b_a = 0$). Hence $\mathbb{C}^2 / \mathbb{Z}_{10}$ realizes only a $\mathbb{Z}_{10}$ discrete gauging of **free** $U(1)^2$ gauge theory, not a genuinely interacting 4d $\mathcal{N}=2$ SCFT.

---

## 5. Theorem 4: Universal Reflection-Subgroup Factorization of Singular-Base Orbifolds and Discovery of Non-Principally Polarized $\Gamma_{48} \subset G_8$

### 5.1 Structural Factorization Theorem

**Theorem 4A (Universal Factorization of Singular-Base Rank-2 Orbifolds).** *Let $\Gamma \subset \mathrm{GL}(2,\mathbb{C})$ be any finite crystallographic symplectic subgroup (with arbitrary polarization $(1, d)$), and let $R(\Gamma) \trianglelefteq \Gamma$ be the normal subgroup generated by all complex reflections contained in $\Gamma$. Then:*
1. *$R(\Gamma)$ is a crystallographic complex reflection group, so $\mathcal{C}_0 := \mathbb{C}^2 / R(\Gamma) \cong \mathbb{C}^2$ is **smooth and freely generated**.*
2. *The quotient $Q := \Gamma / R(\Gamma)$ acts on $\mathcal{C}_0 \cong \mathbb{C}^2$ **freely in codimension 1**, giving a canonical factorization*
   $$\mathcal{C} = \mathbb{C}^2 / \Gamma \;\cong\; \bigl(\mathbb{C}^2 / R(\Gamma)\bigr) / Q.$$
3. *In particular, **no** singular-base isotrivial rank-2 orbifold is "primitively non-freely-generated": if $R(\Gamma) = \{1\}$ (a small subgroup), $\mathcal{V}_{\mathrm{codim}\,1} = \emptyset$ and $\mathcal{C}$ is a discrete $Q$-gauging of free $U(1)^2$; if $R(\Gamma) \neq \{1\}$ and $Q \neq \{1\}$, $\mathcal{C}$ is always a discrete $Q$-quotient of the freely-generated isotrivial SK geometry $\mathbb{C}^2 / R(\Gamma)$.*

*Proof.* Conjugating a complex reflection by any $g \in \Gamma$ yields a complex reflection, so $R(\Gamma) \trianglelefteq \Gamma$. By Chevalley–Shephard–Todd, $\mathbb{C}[a_1, a_2]^{R(\Gamma)} \cong \mathbb{C}[u, v]$ is a polynomial ring, hence $\mathcal{C}_0 = \mathbb{C}^2 / R(\Gamma) \cong \mathbb{C}^2$. By Steinberg's theorem, the stabilizer in $\Gamma$ of any codimension-1 fixed locus is generated by the reflections fixing that line, hence lies inside $R(\Gamma)$; therefore $Q = \Gamma / R(\Gamma)$ has only isolated fixed points (at the origin) on $\mathcal{C}_0$. $\square$

### 5.2 Complete Resolution of `arXiv:1904.10969` and Discovery of $\Gamma_{48} \subset G_8$

Exhaustive subgroup enumeration (computing all conjugacy classes of subgroups, verifying $R(\Gamma) \trianglelefteq \Gamma$, and computing exact rational Molien series and Plethystic Logarithms up to $t^{24}$) across the five maximal irreducible crystallographic rank-2 reflection groups—$G(4,1,2)$ (22 subgroup classes, 8 non-reflection CI), $G_{12}$ (16 classes, 7 non-reflection CI), $G(6,1,2)$ (37 classes, 12 non-reflection CI), $G_5$ (20 classes, 9 non-reflection CI), and $G_8$ (24 classes, 10 non-reflection CI)—yields two decisive results:

1. **Resolution of the three unrealized CI geometries of `arXiv:1904.10969`:** Every single one of the three singular-base complete-intersection geometries left open as potentially "non-discrete-gauging" in `1904.10969` has a nontrivial reflection normal subgroup $R(\Gamma)$ and factors canonically as a discrete quotient of a known freely-generated theory:

| Group $\Gamma$ (`1904.10969`) | $|\Gamma|$ | Ambient max group | Generators / Syzygy | $R(\Gamma)$ ($|R|$) | $Q = \Gamma/R(\Gamma)$ | Parent freely-generated geometry |
|---|---|---|---|---|---|---|
| **$\mathrm{SD}_{16}$** | 16 | $G_{12}$ (Bolza) | $\{4, 6, 8\} / (12)$ | $W(BC_2) = D_4$ (8) | $\mathbb{Z}_2$ | $\mathfrak{so}(5)$ $\mathcal{N}=4$ sYM at $\tau_{\mathrm{Bolza}}$ |
| **$M_4(2)$** | 16 | $G(4,1,2)$ | $\{4, 8, 8\} / (16)$ | $\mathbb{Z}_2 \times \mathbb{Z}_2$ (4) | $\mathbb{Z}_4$ | $I_0^* \times I_0^*$ at $\tau = \mathrm{diag}(i,i)$ (factor-swapping $\mathbb{Z}_4$) |
| **$\mathrm{Dic}_3 \times \mathbb{Z}_3$** | 36 | $G(6,1,2)$ | $\{6, 12, 12\} / (24)$ | $\mathbb{Z}_3 \times \mathbb{Z}_3$ (9) | $\mathbb{Z}_4$ | $IV^* \times IV^*$ at $\tau = \mathrm{diag}(\omega,\omega)$ (factor-swapping $\mathbb{Z}_4$) |

2. **Theorem 4B (Discovery of a New Strictly Non-Principally Polarized CI Geometry $\Gamma_{48} \subset G_8$).** *Inside the non-principally polarized group $G_8$ (order 96), the unique index-2 subgroup $\Gamma_{48} := \ker(\det^2 : G_8 \to \{\pm 1\})$ of order 48 defines a **new** singular-base complete-intersection rank-2 SK geometry absent from `arXiv:1904.10969`:*
   - *Its reflection normal subgroup is $R(\Gamma_{48}) = G(4, 2, 2)$ (order 16, generated by the 6 order-2 reflections of $G_8$), with quotient $Q = \Gamma_{48}/G(4,2,2) \cong \mathbb{Z}_3$.*
   - *Its Coulomb-branch coordinate ring $\mathbb{C}[a_1, a_2]^{\Gamma_{48}}$ is a complete-intersection hypersurface generated by $(U_8, V_{12}, W_{12})$ of scaling dimensions $\{8, 12, 12\}$, where $U_8, V_{12}$ are the fundamental $G_8$-invariants and $W_{12} = L_6^2$ is the square of the degree-6 product of the six reflection hyperplanes (satisfying $s_8(W_{12}) = -W_{12}$), obeying the exact degree-24 syzygy*
     $$V_{12}^2 - 4\,U_8^3 - 108\,W_{12}^2 \;=\; 0.$$
   - *By exact Plesken–Pohst centering over $p \in \{2, 3\}$, $\Gamma_{48}$ admits a **unique** $\mathrm{GL}_{\Gamma_{48}}(4,\mathbb{Q})$-equivalence class of lattices ($\mathrm{End} = \mathbb{Z}[i]$) with **exclusive non-principal polarization $(1, 2)$** (and **no** principal $(1,1)$ polarization exists). Geometrically, $\mathbb{C}^2/\Gamma_{48} = (\mathbb{C}^2 / G(4,2,2))/\mathbb{Z}_3$ is the $\mathbb{Z}_3$ discrete quotient of the **non-principal $(1,2)$** realization of $G(4,2,2)$ (Lattice #2 of Theorem 2), where $\mathbb{Z}_3$ cyclically permutes the three $I_0^*$ strata of $G(4,2,2)$.*

---

## 6. Theorem 5: Physical Admissibility, Synthesis with the 63 Allowed Smooth-Base Pairs, and Open Frontiers

### 6.1 Independent Verification of the 63 Allowed Smooth-Base Scaling-Dimension Pairs

From the Euler-totient bound $\varphi(n) \le 4$ (`arXiv:1801.04542`, `2409.03820`), there are 23 allowed individual rank-2 scaling dimensions: 7 rank-1 values $\mathcal{S}_1 = \{\frac{6}{5}, \frac{4}{3}, \frac{3}{2}, 2, 3, 4, 6\}$ and 16 genuinely rank-2 values $\mathcal{S}_2^{\mathrm{gen}}$ with $\varphi(d_i) = 4$ ($d_i \in \{5, 8, 10, 12\}$). Enforcing the exact $\mathrm{Sp}_J(4,\mathbb{Z})$ cyclotomic eigenvalue condition $\Delta_j = 1 + a_j/(d_i - a_i)$ ($\gcd(a_j, d_i) = 1$, $a_j \not\equiv \pm a_i \pmod{d_i}$) **bidirectionally** (accounting for non-reflexivity when both $\Delta_1, \Delta_2 \in \mathcal{S}_2^{\mathrm{gen}}$) yields exactly **28** non-genuine pairs $+$ **35** genuine rank-2 pairs $=$ **63** allowed smooth-base pairs (verified independently in `verify.py`). Every one of the 13 irreducible crystallographic CRG dimension pairs—including the integer genuine pairs $\{4,8\}$ ($G(4,1,2)$), $\{6,8\}$ ($G_{12}$), $\{8,12\}$ ($G_8$), and $\{6,12\}$ ($G(6,1,2), G_5$)—lies inside this 63-pair set.

### 6.2 Exact Reflection-Hyperplane Stratification and Central-Charge Admissibility

For a freely-generated rank-2 isotrivial SK geometry $\mathcal{C} = \mathbb{C}^2 / G$ with scaling dimensions $(\Delta_1, \Delta_2)$ and reflection-hyperplane orbits $\{(\Delta_a^{\mathrm{sing}}, m_a)\}$ (where $m_a \in \{2, 3, 4, 6\}$ determines the Kodaira fiber $I_0^*, IV^*, III^*, II^*$ on the codimension-1 stratum of scaling dimension $\Delta_a^{\mathrm{sing}}$), the Shapere–Tachikawa and Martone anomaly-matching relations (`arXiv:2007.00012`, `2108.10884`, `2209.09248`) give
$$12 c \;=\; 4 + h + \sum_a \Delta_a^{\mathrm{sing}}\, b_a, \qquad 24 a - 12 c \;=\; 3\bigl(2\Delta_1 - 1 + 2\Delta_2 - 1\bigr),$$
subject to Hofman–Maldacena unitarity ($\frac{1}{2} \le a/c \le \frac{5}{4}$), enhanced Coulomb-branch consistency ($h \ge \max_a h_a$), and for $\mathcal{N} \ge 3$ enhancement, $a = c$ with $h = 2$ and $\mathcal{N} \ge 3$ rank-1 slice theories ($\mathcal{S}^{(1)}_{\varnothing, m}$ with $b = 3, 4, \frac{9}{2}, 5$ for $m = 2, 3, 4, 6$). Exact evaluation over all 13 irreducible crystallographic rank-2 CRGs yields:

| Group $G$ | $\Delta$ | Strata $(\Delta_a^{\mathrm{sing}}, \text{Kodaira})$ | Polarizations $(1, d)$ | $\mathcal{N} \ge 3$ ($12c=12a$) | Physical status (Absolute vs Relative-only) |
|---|---|---|---|---|---|
| $A_2 = G(3,3,2)$ | $\{2,3\}$ | $(6, I_0^*)$ | $(1,1)$, $(1,3)$ | $24$ ($4c=8$) | Realized: $\mathcal{N}=4$ $\mathfrak{su}(3)$ sYM (abs. & rel.) |
| $BC_2 = G(2,1,2)$ | $\{2,4\}$ | $(4, I_0^*), (4, I_0^*)$ | $(1,1)\times 2$, $(1,2)$ | $30$ ($4c=10$) | Realized: $\mathcal{N}=4$ $\mathfrak{so}(5)$ sYM (abs. & rel.) |
| $G_2 = G(6,6,2)$ | $\{2,6\}$ | $(6, I_0^*), (6, I_0^*)$ | $(1,1)$, $(1,3)$ | $42$ ($4c=14$) | Realized: $\mathcal{N}=4$ $G_2$ sYM (abs. & rel.) |
| $G(3,1,2)$ | $\{3,6\}$ | $(6, IV^*), (6, I_0^*)$ | $(1,1)$, $(1,3)\times 2$ | $48$ ($4c=16$) | Realized: $\mathbb{Z}_3$ S-fold / $[A_2]_{\mathbb{Z}_3}$ (abs. & 2 rel.) |
| $G(4,1,2)$ | $\{4,8\}$ | $(8, III^*), (8, I_0^*)$ | $(1,1)$, $(1,2)$ | $66$ ($4c=22$) | Realized: $\mathbb{Z}_4$ S-fold (abs. & rel.) |
| $G(4,2,2)$ | $\{4,4\}$ | $(4, I_0^*)^{\times 3}$ | $(1,1)$, $(1,2)$ | $42$ ($4c=14$) | Realized: $[BC_2]_{\mathbb{Z}_2}$ (abs. & rel.; parent of $\Gamma_{48}$) |
| $G(6,1,2)$ | $\{6,12\}$ | $(12, II^*), (12, I_0^*)$ | $(1,1)$ only | $102$ ($4c=34$) | Admissible **absolute-only** split candidate (no UV constr.) |
| $G(6,2,2)$ | $\{6,6\}$ | $(6, IV^*), (6, I_0^*)^{\times 2}$ | $(1,1)$, $(1,3)$ | $66$ ($4c=22$) | Admissible $[A_2]_{\mathbb{Z}_6}$ / $\mathcal{N}=3$ ($4c=22$); abs. & rel. |
| $G(6,3,2)$ | $\{4,6\}$ | $(4, I_0^*), (12, I_0^*)$ | $(1,1)$ split & $(1,1)$ $2D_6$ | $54$ ($4c=18$) | **Two** admissible **absolute-only** candidates (incl. new $2D_6$ SW curve) |
| **$G_{12}$ (Bolza)** | $\{6,8\}$ | $(24, I_0^*)$ | **$(1,1)$ only** | $78$ ($4c=26$) | Admissible **absolute-only** candidate (new Bolza SW curve!) |
| **$G_4$** | $\{4,6\}$ | $(12, IV^*)$ | **$(1,3)$, $(1,6)\times 2$** | $54$ ($4c=18$) | Admissible **RELATIVE-ONLY** (no absolute realization!) |
| **$G_5$** | $\{6,12\}$ | $(12, IV^*), (12, IV^*)$ | **$(1,6)$ only** | $102$ ($4c=34$) | Admissible **RELATIVE-ONLY** (defect $\mathbb{Z}_6^2$; no absolute!) |
| **$G_8$** | $\{8,12\}$ | $(24, III^*)$ | **$(1,2)$ only** | $114$ ($4c=38$) | Admissible **RELATIVE-ONLY** (defect $\mathbb{Z}_2^2$; no absolute!) |

*(Every one of the 13 irreducible CRGs also admits consistent pure-$\mathcal{N}=2$ stratifications obeying $\frac{1}{2} \le a/c \le \frac{5}{4}$ and $24(c-a) \ge 0$, verified across all combinations of rank-1 Kodaira slices in `verify.py`.)*

### 6.3 Exact Remaining Open Frontiers of PC-11953

With the isotrivial, completely (iso-)split (`arXiv:2405.19395`), non-principally polarized CRG, rigid extended-automorphism non-polynomial SW curve, and singular-base orbifold sectors completely classified above, the remaining open parts of **PC-11953** are sharply isolated:
1. **Non-isotrivial, non-polynomial binary-sextic families** with small automorphism group ($\mathrm{Aut} = \mathbb{Z}_2$ or $D_2$, or non-orbifold non-isotrivial curves in $D_4, D_6$), where the Argyres–Martone SK integrability system remains an 8-equation nonlinear ODE system with infinitely many allowed meromorphic poles;
2. **UV existence / non-existence proofs** (via 2d VOA modularity, 4d superconformal bootstrap, or generalized F-theory / S-fold constructions) deciding which of the geometrically consistent candidates lacking known UV constructions—specifically absolute $G_{12}$, non-split $G(6,3,2)$, $G(6,1,2)$ and relative-only $G_4, G_5, G_8, \Gamma_{48}$—are realized by genuine local unitary 4d SCFTs.
