# Local Zero-Entropy Rigidity for Algebraic Deformations of Ellipses and Interval-Certified Non-Perturbative Horseshoes in Smooth Strictly Convex Planar Billiards

**Physics Commons Problem:** PC-2306 (PC-002306) — *Zero topological entropy rigidity for smooth convex planar billiards*  
**Claim:** Partial result (substantial constructive advance beyond generic/open-dense theorems)

---

## 1. Problem Statement, Literature Context, and Summary of Results

Let $\Omega \subset \mathbb{R}^2$ be a bounded planar domain whose boundary $\partial\Omega$ is a smooth ($C^\infty$ or real-analytic), closed, strictly convex curve (strictly positive curvature $\kappa > 0$ everywhere). The billiard collision map $T : \mathbb{A} \to \mathbb{A}$ acts on the closed collision annulus $\mathbb{A} = (\mathbb{R}/L\mathbb{Z}) \times [0, \pi]$ (preserving the area form $\sin\theta\,ds\,d\theta$, extended continuously to the grazing boundaries $\theta \in \{0, \pi\}$). Every elliptical table (including circles) is completely integrable and satisfies $h_{\mathrm{top}}(T) = 0$.

**Problem PC-2306** asks whether the converse holds: *must every smooth strictly convex planar billiard table with $h_{\mathrm{top}}(T) = 0$ be an ellipse?*

### 1.1 Exact Status in the 2024–2026 Literature

The problem remains open in full generality over all $C^\infty$ strictly convex planar tables, and sits at the frontier of billiard rigidity:

1. **Generic ($C^2$-open dense) positive entropy:** Bessa, Del Magno, Lopes Dias, Gaivão, and Torres (*Adv. Math.* 442, 2024, 109592; arXiv:2201.01362) proved that $h_{\mathrm{top}}(T) > 0$ holds on a $C^2$-open and dense subset of smooth strictly convex planar billiards.
2. **Explicit statement of the constructive obstruction:** Weinreich (*Algebraic Billiards in the Fermat Hyperbola*, arXiv:2406.16172, Sec. 1.1) restates zero-entropy rigidity as open and highlights the key gap: *"Yet it is difficult to show that $h_{\mathrm{top}} > 0$ for any particular non-elliptical table."*
3. **Generic analytic positive entropy:** Baldomá, Florio, Leguil, and M.-Seara (*Chaoticity of generic analytic convex billiards*, arXiv:2605.19897, Theorem 1 and Corollary 2.7) proved that $h_{\mathrm{top}}(T) > 0$ holds on an open and dense set in the real-analytic topology (and for generic trigonometric polynomial tables), using non-constructive Baire/analyticity arguments.
4. **Integrability rigidity (stronger hypothesis):** Bialy and Mironov (*Ann. of Math.* 196, 2022; ICM 2026 survey *Integrable Billiards and Related Topics*, arXiv:2510.03790) proved the Birkhoff–Poritsky conjecture for centrally symmetric tables whose phase space is foliated by invariant curves up to rotation number $1/4$. That hypothesis is strictly stronger than $h_{\mathrm{top}}(T) = 0$ (which allows Birkhoff instability zones, islands, and non-transverse homoclinic tangencies).

### 1.2 Summary of Results Proved Here and Literature Attribution

We close two major constructive gaps left open by the generic/open-dense results above, while clearly distinguishing our symmetry-free extensions and specific certified bounds from established results in the literature:

- **Part I — Complete Symmetry-Free Analytic Melnikov Kernel & Local Zero-Entropy Rigidity Along Algebraic Deformations (Theorems 1–3, Proposition 4):**
  - **Theorem 1 (4-Sector Orthogonality, Focal-Pole Cancellation, Single-Pole Formula, and Exact Polynomial Melnikov Kernel):** For *every* non-circular ellipse $E_e$ ($0 < e < 1$) and *every* polynomial perturbation $P(x, y) \in \mathbb{R}[x, y]$ of arbitrary degree $d \ge 3$ (with **no symmetry assumptions**), the discrete Melnikov function $M_P(u)$ along the major-axis heteroclinic separatrix decomposes into four mutually orthogonal parity sectors, exhibits an **exact residue cancellation at the two focal poles** $z_\pm = \pm h + i\frac{\pi}{2}$ (derived directly from the exponentially decaying derivative $g_+'(z)$), and reduces to a single-pole formula at $z_0 = i\frac{\pi}{2}$. Consequently, the exact polynomial kernel of the Melnikov operator is
    $$\ker(\mathcal{M}_{E_e}) \cap \mathbb{R}[x, y] = \left\langle \frac{x^2}{a^2} + \frac{y^2}{b^2} - 1 \right\rangle + \mathbb{R}[x, y]_{\le 2},$$
    precisely the $5$-dimensional tangent space of ellipses at $E_e$ (modulo trivial boundary-vanishing polynomials), with an explicit finite-frequency witness $m \le d_* - 2$.
  - **Theorem 2 (Symmetry-Free Jacobi Elliptic Closed Forms & Universal Simple Zeros for Arbitrary Cubic/Quartic Perturbations):** For the symmetric quartic perturbation $x^2/a^2 + y^2/b^2 = 1 + \varepsilon y^4/b^4$ (the $\cos 4\varphi$ mode modulo $\mathbb{R}[x, y]_{\le 2}$), **Delshams, Fedorov, and Ramírez-Ros** (*Nonlinearity* **14**, 2001, §4.6, Eqs. (4.8)–(4.10) and Theorem 4.4) already derived the exact $\operatorname{dn}^2$ Jacobi elliptic Melnikov potential and proved transverse splitting of the axial homoclinic orbits for every non-circular ellipse. Theorem 2 extends this Jacobi representation **without symmetry assumptions** to all four cubic and quartic modes ($\cos 3\varphi, \sin 3\varphi, \cos 4\varphi, \sin 4\varphi$) and proves via zero-counting that *every* arbitrary mixed non-elliptic perturbation $P \in \mathbb{R}[x, y]_{\le 4} \setminus \ker(\mathcal{M}_{E_e})$ possesses at least one strictly simple zero of $M_P(u)$, yielding transverse heteroclinic intersections and classical Birkhoff–Smale hyperbolic horseshoes ($h_{\mathrm{top}}(T_\varepsilon) > 0$) for all $0 < |\varepsilon| < \varepsilon_0(P)$.
  - **Theorem 3 (Unconditional Local Zero-Entropy Rigidity for Regular Quadratic-Base Real-Analytic Algebraic Curve Families):** Let $E_\varepsilon : F_\varepsilon(x, y) = 0$ be *any* real-analytic $1$-parameter family of algebraic curves of bounded degree $D$ passing through *any* non-circular ellipse $E_0 = E_e$ ($0 < e < 1$) and **admitting a regular quadratic defining polynomial at $\varepsilon = 0$** (i.e., $F_0(x, y) = \frac{x^2}{a^2} + \frac{y^2}{b^2} - 1$ up to a nonzero scalar and Euclidean isometry, with no extraneous nonconstant factor $A(x, y)$), with **no symmetry or simplicity-of-zero assumptions**. If $h_{\mathrm{top}}(T_{\varepsilon_j}) = 0$ along a sequence $\varepsilon_j \to 0$ ($\varepsilon_j \neq 0$), then there exists a sufficiently small neighborhood $|\varepsilon| < \delta_0$ on which $E_\varepsilon$ is an ellipse.
  - **Proposition 4 (Parallel Offsets of Ellipses):** For the Minkowski parallel offset $E_e + \varepsilon B_1$ (support perturbation $\eta \equiv 1$, non-algebraic of degree $> 2$), an exact branch-cut integral across $[-h + i\frac{\pi}{2}, h + i\frac{\pi}{2}]$ proves $\operatorname{Im}\widehat{M}_2 > 0$ strictly for every $e \in (0, 1)$, forcing $h_{\mathrm{top}}(T_\varepsilon) > 0$ for all sufficiently small $|\varepsilon| > 0$.

- **Part II — Non-Perturbative Interval-Certified Topological Horseshoes (Theorems 4–5):**
  - **Theorem 4 (Specialization of the Bánhelyi–Csendes–Garay Weighted-Covering Entropy Bound):** The general weighted covering-graph topological entropy lower bound $h_{\mathrm{top}}(T) \ge \log\lambda_1(A)$ under uniform orbit separation is established in **Bánhelyi, Csendes, and Garay** (2006, *ESI Preprint 1883*, Theorem 2, building on Galias–Zgliczyński 2001). Theorem 4 gives a self-contained specialization to simple directed covering graphs of pairwise disjoint $2\mathrm{D}$ h-sets in which all edges leaving each vertex $i$ share a fixed bounce duration $m_i \ge 1$—ensuring uniform separation at a common bounce time directly from base-box disjointness—yielding $h_{\mathrm{top}}(T) \ge \log\lambda_*$, where $\lambda_* > 1$ is the spectral growth rate of $A(z)_{ij} = z^{-m_i}\mathbf{1}_{(i\to j)\in E}$.
  - **Theorem 5 (Particular Outward-Rounded Interval Certifications on Three Table Classes):** Applying Theorem 4 with outward-rounded interval arithmetic (`mpmath.iv`, $25$-digit precision), step-by-step Mean-Value Centered Form propagation with $2\mathrm{D}/3\mathrm{D}$ automatic differentiation, and rigorous interval Newton root enclosures, we establish explicit non-perturbative positive topological entropy lower bounds on three concrete strictly convex billiard table classes:
    1. **An uncountable continuum and wide large-deformation range of strictly convex quartic ovals** $\Omega_{\mathrm{Q}}(\varepsilon) : \frac{x^2}{4} + y^2 + \varepsilon y^4 \le 1$: certified $h_{\mathrm{top}}(T_{\Omega_{\mathrm{Q}}(\varepsilon)}) \ge \log\lambda_* > 0.212289$ ($\lambda_*^{-2} + \lambda_*^{-5} = 1$) for **every** $\varepsilon \in [0.90, 1.10]$ simultaneously (20 contiguous interval chunks), as well as at discrete milestones $\varepsilon \in \{0.10, 0.25, 0.50, 1.00, 2.00, 5.00\}$.
    2. **A completely asymmetric strictly convex algebraic oval** $\Omega_{\mathrm{A}} : \frac{x^2}{4} + y^2 + 0.02 x^3 + 0.02 x^2 y + 0.002 x^4 + 0.8 y^4 \le 1$ (zero reflection, rotational, or central symmetries): certified $h_{\mathrm{top}}(T_{\Omega_{\mathrm{A}}}) \ge \log\lambda_* > 0.212289$.
    3. **A strictly convex perturbed-circle real-analytic oval with no elliptic base** $\Omega_{\mathrm{T}} : r(\theta) = 1 + 0.085\cos(3\theta)$: certified $h_{\mathrm{top}}(T_{\Omega_{\mathrm{T}}}) \ge \log\lambda_* > 0.113736$ ($\lambda_*^{-2} + \lambda_*^{-14} = 1$) via a $3$-fold symmetric $24$-box covering graph.

### 1.3 Honest Scope Statement (What Remains Open)

Global zero-entropy rigidity over *all* smooth strictly convex planar billiards—including non-algebraic $C^\infty$ tables, algebraic families with a nonconstant extraneous factor $F_0 = A Q_0$ at $\varepsilon = 0$ (whose effective first variation $R/A$ is rational rather than polynomial), arbitrary large deformations far from ellipses, and families passing through a circle $e = 0$ (where the major-axis hyperbolic separatrix degenerates)—remains open. Part I completely settles local rigidity along all real-analytic algebraic deformations admitting a regular quadratic defining polynomial at any non-circular ellipse without genericity or symmetry hypotheses; Part II resolves Weinreich's constructive challenge for concrete non-elliptic tables, an uncountable continuum parameter band, a zero-symmetry oval, and a perturbed circle without an elliptic base.

---

## 2. Part I: Analytic Melnikov Theory and Exact Polynomial Kernel

### 2.1 Exact Separatrix Parameterization and Discrete Melnikov Function

Let $E_e$ be the non-circular ellipse
$$E_e : \quad \frac{x^2}{a^2} + \frac{y^2}{b^2} = 1, \qquad a > b > 0,$$
with focal half-distance $c = \sqrt{a^2 - b^2} > 0$ and eccentricity $e = c/a \in (0, 1)$. Define the hyperbolic parameter $h > 0$ by
$$\tanh h = e = \frac{c}{a}, \qquad \cosh h = \frac{a}{b}, \qquad \sinh h = \frac{c}{b}.$$
The two vertices $p_\pm = (\pm a, 0)$ form a hyperbolic $2$-periodic billiard orbit along the major axis with multipliers $\lambda_\pm = e^{\pm 4h}$ (for $T^2$). By the classical optical property of the ellipse, every ray passing through one focus $F_\pm = (\pm c, 0)$ reflects through the other focus; these rays constitute the coincident stable and unstable manifolds $W^u(p_\pm) = W^s(p_\mp)$ (a figure-eight heteroclinic separatrix).

Parameterizing the ellipse by the eccentric anomaly $\varphi \in \mathbb{R}/2\pi\mathbb{Z}$, $(x, y) = (a\cos\varphi, b\sin\varphi)$, the upper and lower branches of the separatrix are given explicitly by (Delshams–Ramírez-Ros 1996, *Nonlinearity* 9, pp. 1–26):
$$P_n(u) = (-1)^n\big(-a\tanh(u + 2nh),\; b\operatorname{sech}(u + 2nh)\big), \qquad n \in \mathbb{Z},\; u \in \mathbb{R},$$
where even iterates converge to $p_+ = (+a, 0)$ as $n \to -\infty$ and to $p_- = (-a, 0)$ as $n \to +\infty$ (alternating with odd iterates on the $2$-periodic orbit $\{p_+, p_-\}$, with $y > 0$ for even $n$ and $y < 0$ for odd $n$). Along $P_n(u)$, the eccentric anomaly $\varphi_n(u)$ satisfies
$$\cos\varphi_n(u) = (-1)^{n+1}\tanh(u + 2nh), \qquad \sin\varphi_n(u) = (-1)^n \operatorname{sech}(u + 2nh),$$
and the chord incidence angle $\theta_n(u) \in (0, \pi)$ (measured from the positive tangent) satisfies
$$\sin\theta_n(u) = \frac{b}{\sqrt{b^2 + c^2\operatorname{sech}^2(u + 2nh)}} = \frac{\cosh(u + 2nh)}{\sqrt{\cosh^2(u + 2nh) + \sinh^2 h}}.$$

Now consider a smooth (or real-analytic) implicit perturbation of $E_e$:
$$E_{e, \varepsilon} : \quad F_\varepsilon(x, y) = \frac{x^2}{a^2} + \frac{y^2}{b^2} - 1 + \varepsilon P(x, y) + O(\varepsilon^2) = 0.$$
Along $E_e$, the outward unit normal is $\mathbf{n} = \nabla F_0 / \|\nabla F_0\|$ with $\|\nabla F_0\| = 2\sqrt{x^2/a^4 + y^2/b^4} = \frac{2}{ab}\sqrt{b^2\cos^2\varphi + a^2\sin^2\varphi}$. The first-order outward normal displacement of the boundary at $(x, y) \in E_e$ is
$$\eta(\varphi) = -\frac{P(a\cos\varphi, b\sin\varphi)}{\|\nabla F_0(a\cos\varphi, b\sin\varphi)\|}.$$
By the variational principle for the billiard generating function $H_\varepsilon(s, s') = -\|q_\varepsilon(s') - q_\varepsilon(s)\|$, the first-order variation of the action of a billiard trajectory $q_n$ under normal displacement $\eta(q_n)$ is $\delta\mathcal{A} = -2\sum_n \eta(q_n)\sin\theta_n$. Since on $P_n(u)$,
$$\frac{\sin\theta_n(u)}{\|\nabla F_0(P_n(u))\|} = \frac{\frac{\cosh z}{\sqrt{\cosh^2 z + \sinh^2 h}}}{\frac{2}{ab}\sqrt{b^2\tanh^2 z + a^2\operatorname{sech}^2 z}} = \frac{a\cosh^2 z}{2(\cosh^2 z + \sinh^2 h)}, \qquad z = u + 2nh,$$
we obtain the exact **discrete Melnikov potential** (Delshams–Ramírez-Ros 1996, 1997) by pairing consecutive even and odd iterates and subtracting their common asymptotic constant $C_P := -a\big(P(-a, 0) + P(+a, 0)\big)$:
$$L_P(u) = \sum_{k \in \mathbb{Z}} \Big[ g_+(u + 4kh) + g_-(u + (4k+2)h) - C_P \Big],$$
where
$$g_\sigma(z) := -\frac{a\cosh^2 z}{\cosh^2 z + \sinh^2 h}\, P\!\big(-\sigma a\tanh z,\; \sigma b\operatorname{sech} z\big), \qquad \sigma \in \{+, -\}.$$
Indeed, because $g_+(+\infty) = -a P(-a, 0)$, $g_-(+\infty) = -a P(+a, 0)$, $g_+(-\infty) = -a P(+a, 0)$, and $g_-(-\infty) = -a P(-a, 0)$, each even/odd pair $g_+(z) + g_-(z + 2h)$ approaches the **identical** finite limit $C_P = -a(P(-a, 0) + P(+a, 0))$ as $z \to +\infty$ AND as $z \to -\infty$, even when $g_+(+\infty) \neq g_+(-\infty)$ (as occurs for odd cosine modes). Consequently, $g_+(z) + g_-(z + 2h) - C_P = O(e^{-|\operatorname{Re} z|})$ decays exponentially at both ends uniformly on compact strips $|\operatorname{Im} z| < \frac{\pi}{2}$, ensuring absolute and uniform convergence of $L_P(u)$ to a $4h$-periodic real-analytic potential (which may be normalized to have zero mean by subtracting the constant $\frac{1}{4h}\int_0^{4h} L_P(u)\,du$ without affecting its derivative). Differentiating term-by-term (since $g_\sigma'(z) = O(e^{-|\operatorname{Re} z|})$ decays exponentially as $|\operatorname{Re} z| \to \infty$ for every polynomial $P$), the **first-order discrete Melnikov function** $M_P(u) = L_P'(u)$ is $4h$-periodic, real-analytic on $|\operatorname{Im} u| < \frac{\pi}{2}$, automatically has zero mean ($\widehat{M}_0 = \frac{1}{4h}(L_P(4h) - L_P(0)) = 0$), and satisfies
$$M_P(u) = \sum_{k \in \mathbb{Z}} \Big[ g_+'(u + 4kh) + g_-'(u + (4k+2)h) \Big]. \tag{2.1}$$
In symplectic separatrix coordinates $(u, I)$ near $W^u_0(p_-) = W^s_0(p_+)$ (where $I$ is the unperturbed elliptic integral / caustics action vanishing on the separatrix), the perturbed manifolds satisfy
$$I^u_\varepsilon(u) - I^s_\varepsilon(u) = \varepsilon M_P(u) + O(\varepsilon^2)$$
uniformly on compact intervals of $u$.

---

### 2.2 Proof of Theorem 1 (4-Sector Orthogonality, Focal-Pole Cancellation, Single-Pole Formula, and Exact Polynomial Kernel)

**Theorem 1.** *Let $E_e$ ($0 < e < 1$) be any non-circular ellipse and $P(x, y) \in \mathbb{R}[x, y]$ any real polynomial, expanded on $E_e$ as*
$$P(a\cos\varphi, b\sin\varphi) = \sum_{k=0}^{d} \big(c_k \cos(k\varphi) + s_k \sin(k\varphi)\big).$$
*Write the $4h$-periodic Fourier expansion of $M_P(u)$ as $M_P(u) = \sum_{m \in \mathbb{Z}\setminus\{0\}} \widehat{M}_m e^{i\omega_m u}$ with $\omega_m = \frac{\pi m}{2h}$. Then:*

1. *(4-Sector Orthogonality) The Fourier modes decouple completely into four parity sectors:*
   - *Even cosine modes $\cos(2j\varphi)$ contribute exclusively to $\operatorname{Im}\widehat{M}_{2n}$ (purely imaginary even harmonics);*
   - *Even sine modes $\sin(2j\varphi)$ contribute exclusively to $\operatorname{Re}\widehat{M}_{2n}$ (purely real even harmonics);*
   - *Odd cosine modes $\cos((2j+1)\varphi)$ contribute exclusively to $\operatorname{Re}\widehat{M}_{2n+1}$ (purely real odd harmonics);*
   - *Odd sine modes $\sin((2j+1)\varphi)$ contribute exclusively to $\operatorname{Im}\widehat{M}_{2n+1}$ (purely imaginary odd harmonics).*

2. *(Exact Focal-Pole Cancellation & Single-Pole Formula) For every $k \ge 0$ and every $m \equiv k \pmod 2$, the residues of $g_+^{(\cos k)}(z)e^{-i\omega_m z}$ and $g_+^{(\sin k)}(z)e^{-i\omega_m z}$ at the two focal poles $z_\pm = \pm h + i\frac{\pi}{2}$ cancel identically:*
   $$\operatorname{Res}_{z = +h + i\frac{\pi}{2}} + \operatorname{Res}_{z = -h + i\frac{\pi}{2}} = 0.$$
   *Consequently, every Fourier coefficient is given by a single residue at $z_0 = i\frac{\pi}{2}$:*
   $$\widehat{M}_m(\cos k\varphi) = \frac{\pi\omega_m}{2h\sinh(\pi\omega_m/2)}\, e^{-\frac{\pi\omega_m}{2}} \operatorname{Res}_{z = i\frac{\pi}{2}}\!\Big[g_+^{(\cos k)}(z)\,e^{-i\omega_m z}\Big], \qquad m \equiv k \pmod 2, \tag{2.2}$$
   $$\widehat{M}_m(\sin k\varphi) = \frac{-\pi\omega_m}{2h\cosh(\pi\omega_m/2)}\, e^{-\frac{\pi\omega_m}{2}} \operatorname{Res}_{z = i\frac{\pi}{2}}\!\Big[g_+^{(\sin k)}(z)\,e^{-i\omega_m z}\Big], \qquad m \equiv k \pmod 2, \tag{2.3}$$
   *and $\widehat{M}_m = 0$ whenever $m \not\equiv k \pmod 2$.*

3. *(Exact Polynomial Kernel & Finite-Frequency Witness) For every $k \in \{0, 1, 2\}$, $M_{\cos k\varphi} \equiv M_{\sin k\varphi} \equiv 0$. For every $k \ge 3$ and $m \equiv k \pmod 2$, $e^{-\frac{\pi\omega_m}{2}}\operatorname{Res}_{z=i\frac{\pi}{2}}[g_+^{(\cos k/\sin k)}(z)e^{-i\omega_m z}]$ is a polynomial in $\omega_m$ of exact degree $k - 3$ with nonzero leading coefficient:*
   $$e^{-\frac{\pi\omega_m}{2}}\operatorname{Res}_{z=i\frac{\pi}{2}}\!\Big[g_+^{(\cos k)}(z)e^{-i\omega_m z}\Big] = -\frac{a(-2)^{k-1}}{\sinh^2 h}\,\frac{(-i\omega_m)^{k-3}}{(k-3)!} + O(\omega_m^{k-5}), \tag{2.4}$$
   $$e^{-\frac{\pi\omega_m}{2}}\operatorname{Res}_{z=i\frac{\pi}{2}}\!\Big[g_+^{(\sin k)}(z)e^{-i\omega_m z}\Big] = -\frac{i a(-2)^{k-1}}{\sinh^2 h}\,\frac{(-i\omega_m)^{k-3}}{(k-3)!} + O(\omega_m^{k-5}). \tag{2.5}$$
   *Therefore, for every $e \in (0, 1)$:*
   $$\ker(\mathcal{M}_{E_e}) \cap \mathbb{R}[x, y] = \left\langle \frac{x^2}{a^2} + \frac{y^2}{b^2} - 1 \right\rangle + \mathbb{R}[x, y]_{\le 2}. \tag{2.6}$$
   *Moreover, if $d_* = \max\{k \ge 3 : c_k^2 + s_k^2 > 0\}$ is the top nontrivial harmonic degree of $P|_{E_e}$, then at least one Fourier coefficient $\widehat{M}_m(P)$ with $1 \le m \le d_* - 2$ (and $m \equiv d_* \pmod 2$ in the leading sector) is nonzero.*

#### Proof of Theorem 1

**Step 1 (Poisson summation directly on $g_+'$ and parity decoupling).** For $P(a\cos\varphi, b\sin\varphi) = \cos(k\varphi)$ or $\sin(k\varphi)$, the inversion $(x, y) \mapsto (-x, -y)$ shifts $\varphi \mapsto \varphi + \pi$, multiplying $P$ by $(-1)^k$; hence $g_-(z) = (-1)^k g_+(z)$ and $g_-'(z) = (-1)^k g_+'(z)$. Because $\frac{d}{dz}\tanh z = \operatorname{sech}^2 z = O(e^{-2|\operatorname{Re} z|})$, $\frac{d}{dz}\operatorname{sech} z = -\operatorname{sech} z\tanh z = O(e^{-|\operatorname{Re} z|})$, and $\frac{d}{dz}\big(\frac{\cosh^2 z}{\cosh^2 z + \sinh^2 h}\big) = O(e^{-2|\operatorname{Re} z|})$, the derivative $g_+'(z)$ decays exponentially at **both** $\operatorname{Re} z \to +\infty$ and $\operatorname{Re} z \to -\infty$ uniformly on $0 \le \operatorname{Im} z \le \pi$:
$$g_+'(z) = O\!\big(e^{-|\operatorname{Re} z|}\big) \qquad \text{as } |\operatorname{Re} z| \to \infty,\; 0 \le \operatorname{Im} z \le \pi$$
(in particular avoiding any non-decaying constant offset of $g_+(z)$ at $\pm\infty$ for odd cosine modes, where $g_+(+\infty) = +a \neq -a = g_+(-\infty)$). Applying the Poisson summation formula directly to the $4h$-periodic series (2.1) and shifting $w = z + 2h$ in the second term (using $e^{2i\omega_m h} = e^{i\pi m} = (-1)^m$) yields, for every $m \in \mathbb{Z}\setminus\{0\}$ ($\omega_m = \frac{\pi m}{2h}$),
$$\widehat{M}_m = \frac{1}{4h}\int_{-\infty}^{\infty} \big(g_+'(z) + (-1)^k g_+'(z + 2h)\big) e^{-i\omega_m z}\,dz = \frac{1 + (-1)^{k+m}}{4h} \int_{-\infty}^{\infty} g_+'(z)\, e^{-i\omega_m z}\,dz.$$
Thus $\widehat{M}_m = 0$ unless $m \equiv k \pmod 2$, in which case $1 + (-1)^{k+m} = 2$ and
$$\widehat{M}_m = \frac{1}{2h} \int_{-\infty}^{\infty} g_+'(z)\, e^{-i\omega_m z}\,dz \qquad \big(m \equiv k \pmod 2\big). \tag{2.7}$$
Next, check the parity of $g_+'(z)$ under $z \mapsto -z$. Since $\cos\varphi(-z) = -\tanh(-z) = -\cos\varphi(z)$ and $\sin\varphi(-z) = \operatorname{sech}(-z) = \sin\varphi(z)$, the map $z \mapsto -z$ sends $\varphi \mapsto \pi - \varphi$. Therefore:
- $\cos(k(\pi - \varphi)) = (-1)^k \cos(k\varphi)$, so $g_+^{(\cos k)}(-z) = (-1)^k g_+^{(\cos k)}(z)$ and hence $(g_+^{(\cos k)})'(-z) = (-1)^{k+1}(g_+^{(\cos k)})'(z)$;
- $\sin(k(\pi - \varphi)) = (-1)^{k-1} \sin(k\varphi)$, so $g_+^{(\sin k)}(-z) = (-1)^{k-1} g_+^{(\sin k)}(z)$ and hence $(g_+^{(\sin k)})'(-z) = (-1)^k(g_+^{(\sin k)})'(z)$.

For a real even function $f$, $\int_{\mathbb{R}} f(z) e^{-i\omega z}\,dz \in \mathbb{R}$; for a real odd function $f$, $\int_{\mathbb{R}} f(z) e^{-i\omega z}\,dz \in i\mathbb{R}$. Applying this directly to $f = g_+'$ in (2.7) yields the four mutually orthogonal sectors of Claim 1:
- $k$ even, $\cos$: $g_+'$ odd $\implies \widehat{M}_{2n} \in i\mathbb{R}$;
- $k$ even, $\sin$: $g_+'$ even $\implies \widehat{M}_{2n} \in \mathbb{R}$;
- $k$ odd, $\cos$: $g_+'$ even $\implies \widehat{M}_{2n+1} \in \mathbb{R}$;
- $k$ odd, $\sin$: $g_+'$ odd $\implies \widehat{M}_{2n+1} \in i\mathbb{R}$.

**Step 2 (Contour integration of $g_+'(z)e^{-i\omega_m z}$ on the strip $0 \le \operatorname{Im} z \le \pi$).** Shift the contour of (2.7) upward by $+i\pi$. Under $z \mapsto z + i\pi$, $\tanh(z + i\pi) = \tanh z$ and $\operatorname{sech}(z + i\pi) = -\operatorname{sech} z$, so $\varphi \mapsto -\varphi$, giving
$$(g_+^{(\cos k)})'(z + i\pi) = +(g_+^{(\cos k)})'(z), \qquad (g_+^{(\sin k)})'(z + i\pi) = -(g_+^{(\sin k)})'(z),$$
while $e^{-i\omega_m(z+i\pi)} = e^{\pi\omega_m} e^{-i\omega_m z}$. Integrating $g_+'(z) e^{-i\omega_m z}$ around the positively oriented rectangle $[-R, R] \times [0, i\pi]$ and letting $R \to \infty$ (the vertical sides vanish exponentially for *all* $k \ge 0$ and both $\cos$ and $\sin$ because $g_+'(z) = O(e^{-|\operatorname{Re} z|})$ uniformly on $0 \le \operatorname{Im} z \le \pi$), the Cauchy residue theorem gives
$$\big(1 \mp e^{\pi\omega_m}\big)\int_{-\infty}^{\infty} g_+'(z)\,e^{-i\omega_m z}\,dz = 2\pi i \sum_{z_* \in \mathcal{S}} \operatorname{Res}_{z = z_*}\!\Big[g_+'(z)\,e^{-i\omega_m z}\Big],$$
where the sign is $-$ for $\cos(k\varphi)$ and $+$ for $\sin(k\varphi)$, and $\mathcal{S} \subset \{0 < \operatorname{Im} z < \pi\}$ is the set of poles of $g_+(z)$ inside the strip. At every isolated pole $z_* \in \mathcal{S}$, the total derivative $\frac{d}{dz}[g_+(z)e^{-i\omega_m z}] = g_+'(z)e^{-i\omega_m z} - i\omega_m g_+(z)e^{-i\omega_m z}$ has zero residue, yielding the exact local residue identity
$$\operatorname{Res}_{z = z_*}\!\Big[g_+'(z)\,e^{-i\omega_m z}\Big] = i\omega_m \operatorname{Res}_{z = z_*}\!\Big[g_+(z)\,e^{-i\omega_m z}\Big].$$
Substituting this into the Cauchy formula above gives $2\pi i (i\omega_m) = -2\pi\omega_m$. Dividing by $1 - e^{\pi\omega_m} = -2 e^{\frac{\pi\omega_m}{2}}\sinh(\frac{\pi\omega_m}{2})$ (for $\cos$) or $1 + e^{\pi\omega_m} = +2 e^{\frac{\pi\omega_m}{2}}\cosh(\frac{\pi\omega_m}{2})$ (for $\sin$) and multiplying by $\frac{1}{2h}$ from (2.7), we obtain
$$\widehat{M}_m(\cos k\varphi) = \frac{\pi\omega_m}{2h\sinh(\pi\omega_m/2)}\, e^{-\frac{\pi\omega_m}{2}} \sum_{z_* \in \mathcal{S}} \operatorname{Res}_{z = z_*}\!\Big[g_+^{(\cos k)}(z)\,e^{-i\omega_m z}\Big], \tag{2.8}$$
$$\widehat{M}_m(\sin k\varphi) = \frac{-\pi\omega_m}{2h\cosh(\pi\omega_m/2)}\, e^{-\frac{\pi\omega_m}{2}} \sum_{z_* \in \mathcal{S}} \operatorname{Res}_{z = z_*}\!\Big[g_+^{(\sin k)}(z)\,e^{-i\omega_m z}\Big]. \tag{2.9}$$

The singularities of $g_+(z) = -\frac{a\cosh^2 z}{\cosh^2 z + \sinh^2 h} P(-a\tanh z, b\operatorname{sech} z)$ in $0 < \operatorname{Im} z < \pi$ can occur **only** at:
1. $z_0 = i\frac{\pi}{2}$ (zeros of $\cosh z$);
2. the two **focal poles** $z_\pm = \pm h + i\frac{\pi}{2}$ (simple zeros of $\cosh^2 z + \sinh^2 h = \sinh^2 h - \sinh^2(z - i\frac{\pi}{2})$).

**Step 3 (Exact cancellation at the focal poles $z_\pm = \pm h + i\frac{\pi}{2}$).** At $z_\pm = \pm h + i\frac{\pi}{2}$, the denominator $D(z) := \cosh^2 z + \sinh^2 h$ has simple zeros with derivative $D'(z_\pm) = 2\cosh z_\pm \sinh z_\pm = 2(i\sinh(\pm h))(i\cosh(\pm h)) = \mp 2\sinh h\cosh h$. Meanwhile, $\cosh^2 z_\pm = -\sinh^2 h$ is the same at $z_+$ and $z_-$, and
$$\tanh(z_\pm) = \coth(\pm h) = \pm\coth h, \qquad \operatorname{sech}(z_\pm) = \frac{1}{i\sinh(\pm h)} = \mp\frac{i}{\sinh h}.$$
Hence
$$\cos\varphi(z_\pm) = -\tanh(z_\pm) = \mp\coth h, \qquad \sin\varphi(z_\pm) = \operatorname{sech}(z_\pm) = \mp\frac{i}{\sinh h}.$$
Therefore $\cos\varphi(z_-) = -\cos\varphi(z_+)$ and $\sin\varphi(z_-) = -\sin\varphi(z_+)$, meaning $\varphi(z_-) \equiv \varphi(z_+) + \pi \pmod{2\pi}$! Consequently, for both $f(\varphi) = \cos(k\varphi)$ and $f(\varphi) = \sin(k\varphi)$,
$$f(\varphi(z_-)) = (-1)^k f(\varphi(z_+)).$$
At the same time, because $\omega_m h = \frac{\pi m}{2}$ and $m \equiv k \pmod 2$,
$$e^{-i\omega_m z_-} = e^{-i\omega_m(-h + i\frac{\pi}{2})} = e^{2i\omega_m h} e^{-i\omega_m z_+} = e^{i\pi m} e^{-i\omega_m z_+} = (-1)^k e^{-i\omega_m z_+}.$$
Combining with $D'(z_-) = -D'(z_+)$ and $\cosh^2 z_- = \cosh^2 z_+$ gives
$$\operatorname{Res}_{z = z_-}\!\Big[g_+(z)e^{-i\omega_m z}\Big] = \frac{-a\cosh^2 z_-}{D'(z_-)} f(\varphi(z_-)) e^{-i\omega_m z_-} = \frac{-a\cosh^2 z_+}{-D'(z_+)} (-1)^k f(\varphi(z_+)) (-1)^k e^{-i\omega_m z_+} = -\operatorname{Res}_{z = z_+}\!\Big[g_+(z)e^{-i\omega_m z}\Big].$$
Because $(-1)^{2k} = +1$, the two focal-pole residues **cancel identically** for every $k \ge 0$ and every $m \equiv k \pmod 2$! Substituting into (2.8)–(2.9) yields (2.2)–(2.3).

**Step 4 (Laurent expansion at $z_0 = i\frac{\pi}{2}$ and exact kernel).** Set $z = i\frac{\pi}{2} + \zeta$. Then $\cosh z = i\sinh\zeta = i\zeta(1 + \frac{1}{6}\zeta^2 + \dots)$ and $\sinh z = i\cosh\zeta = i(1 + \frac{1}{2}\zeta^2 + \dots)$, so
$$e^{+i\varphi(z)} = \frac{-\sinh z + i}{\cosh z} = \frac{i(1 - \cosh\zeta)}{i\sinh\zeta} = -\tanh\!\left(\frac{\zeta}{2}\right) = -\frac{\zeta}{2} + O(\zeta^3),$$
$$e^{-i\varphi(z)} = \frac{-\sinh z - i}{\cosh z} = \frac{-i(1 + \cosh\zeta)}{i\sinh\zeta} = -\coth\!\left(\frac{\zeta}{2}\right) = -\frac{2}{\zeta} + O(\zeta),$$
and the geometric prefactor has an exact double zero at $\zeta = 0$:
$$-\frac{a\cosh^2 z}{\cosh^2 z + \sinh^2 h} = \frac{a\sinh^2\zeta}{\sinh^2 h - \sinh^2\zeta} = \frac{a\zeta^2}{\sinh^2 h} + O(\zeta^4).$$
Notice that $e^{+ik\varphi}$ is holomorphic at $\zeta = 0$ for all $k \ge 0$, while $e^{-ik\varphi} = (-\coth(\zeta/2))^k = \frac{(-2)^k}{\zeta^k} + O(\zeta^{-(k-2)})$ has a pole of exact order $k$ with parity $(-1)^k$ in $\zeta$. Therefore:
- For $k \in \{0, 1, 2\}$, the double zero $\zeta^2$ of the prefactor cancels the pole $\zeta^{-k}$, making $g_+^{(\cos k)}$ and $g_+^{(\sin k)}$ holomorphic at $z_0 = i\frac{\pi}{2}$. Hence $\operatorname{Res}_{z_0} = 0$, so $M_{\cos k\varphi} \equiv M_{\sin k\varphi} \equiv 0$.
- For $k \ge 3$, since $\cos(k\varphi) = \frac{1}{2}(e^{ik\varphi} + e^{-ik\varphi})$ and $\sin(k\varphi) = \frac{1}{2i}(e^{ik\varphi} - e^{-ik\varphi}) = \frac{i}{2} e^{-ik\varphi} + \text{holomorphic}$, we have
  $$g_+^{(\cos k)}(i\tfrac{\pi}{2} + \zeta) = -\frac{a(-2)^{k-1}}{\sinh^2 h}\,\zeta^{-(k-2)} + \sum_{j=1}^{\lfloor(k-2)/2\rfloor} \alpha_{k,j}\,\zeta^{-(k-2-2j)} + \text{hol.},$$
  $$g_+^{(\sin k)}(i\tfrac{\pi}{2} + \zeta) = -\frac{i a(-2)^{k-1}}{\sinh^2 h}\,\zeta^{-(k-2)} + i\sum_{j=1}^{\lfloor(k-2)/2\rfloor} \alpha_{k,j}\,\zeta^{-(k-2-2j)} + \text{hol.}$$
Expanding $e^{-i\omega_m z} = e^{\frac{\pi\omega_m}{2}} \sum_{r=0}^{\infty} \frac{(-i\omega_m)^r}{r!}\zeta^r$ gives (2.4)–(2.5), where the normalized residue $R_k(\omega_m) := e^{-\frac{\pi\omega_m}{2}}\operatorname{Res}_{z_0}[g_+ e^{-i\omega_m z}]$ is a polynomial in $\omega_m$ of exact degree $k - 3$ (even or odd according to the parity of $k-3$) with nonzero leading coefficient.

Now let $P \in \mathbb{R}[x, y]$ be arbitrary, and suppose $M_P \equiv 0$. By Claim 1, each of the four parity sectors vanishes independently. Suppose $P|_{E_e}$ has a nonzero harmonic of degree $k \ge 3$, and let $d_* \ge 3$ be the largest degree appearing in one of the four sectors. In that sector, the normalized residue of $P$ is a polynomial $Q(\omega_m)$ of exact degree $d_* - 3 \ge 0$ (since every lower harmonic $k < d_*$ in that sector has degree $k - 3 \le d_* - 5 < d_* - 3$). Because $Q(\omega_m)$ has the same parity as $d_* - 3$, $Q$ has at most $\lfloor (d_* - 3)/2 \rfloor$ distinct positive roots $\omega_m > 0$. Evaluating $Q(\omega_m)$ at the first $\lfloor (d_* - 3)/2 \rfloor + 1$ positive indices $m \equiv d_* \pmod 2$ (all of which satisfy $m \le d_* - 2$ when $d_*$ is odd, or $m \le d_* - 2$ when $d_*$ is even—since the $r$-th positive integer of fixed parity is at most $2r$, and $2(\lfloor(d_*-3)/2\rfloor + 1) \le d_* - 1$, in fact $2(\frac{d_*-4}{2}+1) = d_*-2$ for $d_*$ even and $2(\frac{d_*-3}{2})+1 = d_*-2$ for $d_*$ odd!), at least one $\widehat{M}_m(P)$ MUST be nonzero!

Hence $M_P \equiv 0 \iff c_k = s_k = 0$ for all $k \ge 3 \iff P|_{E_e} \in \operatorname{span}\{1, \cos\varphi, \sin\varphi, \cos 2\varphi, \sin 2\varphi\} = \mathbb{R}[x, y]_{\le 2}|_{E_e}$. Since the ideal of polynomials vanishing identically on the irreducible conic $E_e$ is precisely $\langle \frac{x^2}{a^2} + \frac{y^2}{b^2} - 1\rangle$, equation (2.6) follows immediately. $\square$

---

### 2.3 Proof of Theorem 2 (Symmetry-Free Jacobi Elliptic Closed Forms & Universal Simple Zeros for Cubic/Quartic Perturbations)

**Attribution to Delshams–Fedorov–Ramírez-Ros (2001).** For the *symmetric* quartic perturbation $x^2/a^2 + y^2/b^2 = 1 + \varepsilon y^4/b^4$ (which projects onto the single even-cosine harmonic $\cos 4\varphi$ modulo $\mathbb{R}[x, y]_{\le 2}$), **Delshams, Fedorov, and Ramírez-Ros** (*Homoclinic billiard orbits inside symmetrically perturbed ellipsoids*, *Nonlinearity* **14**(5), 2001, 1141–1195; §4.6, Eqs. (4.8)–(4.10), Lemma 4.4, and Theorem 4.4, citing Levallois 1997) already derived the exact $\operatorname{dn}^2$ Jacobi elliptic Melnikov potential and proved that the eight axial primary bi-asymptotic orbits are transverse for every non-circular ellipse (without a flat-limit hypothesis). Theorem 2 below retains the $\cos 4\varphi$ derivative formula ($\propto \frac{d}{dv}\operatorname{dn}^2(v) \propto \operatorname{sn}\operatorname{cn}\operatorname{dn}$) in unified notation and extends the exact Jacobi elliptic closed forms to the three **non-symmetric/odd modes** ($\cos 3\varphi, \sin 3\varphi, \sin 4\varphi$), proving that *every* arbitrary mixed symmetry-free degree-$\le 4$ non-elliptic perturbation possesses a strictly simple zero and a Birkhoff–Smale horseshoe.

**Theorem 2.** *Let $E_e$ ($0 < e < 1$) be any non-circular ellipse. Define the elliptic nome $q = e^{-\pi^2/(2h)}$, modulus $k = (\theta_2(0, q)/\theta_3(0, q))^2$, complete elliptic integral $K = \frac{\pi}{2}\theta_3(0, q)^2$, scaled coordinate $v = K u / h$, and Jacobi amplitude $\psi(u) = \operatorname{am}(v, k)$. Then the exact first-order Melnikov functions of the four cubic and quartic modes are:*
$$M_{\cos 3\varphi}(u) = -\frac{4 a k K^2}{h^2 \sinh^2 h}\,\operatorname{cn}(v)\operatorname{dn}(v), \qquad M_{\sin 3\varphi}(u) = -\frac{4 a k K^2}{h^2 \sinh^2 h}\,\operatorname{sn}(v)\operatorname{dn}(v), \tag{2.10}$$
$$M_{\cos 4\varphi}(u) = +\frac{16 a k^2 K^3}{h^3 \sinh^2 h}\,\operatorname{sn}(v)\operatorname{cn}(v)\operatorname{dn}(v), \qquad M_{\sin 4\varphi}(u) = -\frac{8 a k^2 K^3}{h^3 \sinh^2 h}\,\big(\operatorname{cn}^2(v) - \operatorname{sn}^2(v)\big)\operatorname{dn}(v). \tag{2.11}$$
*Consequently, for EVERY polynomial perturbation $P \in \mathbb{R}[x, y]_{\le 4}$ with $P \notin \ker(\mathcal{M}_{E_e})$, $M_P(u)$ possesses at least one strictly simple zero $u_* \in [0, 4h)$. Therefore, for every sufficiently small $|\varepsilon| > 0$, $W^u_\varepsilon(p_-)$ and $W^s_\varepsilon(p_+)$ intersect transversely, generating a classical Birkhoff–Smale hyperbolic horseshoe with $h_{\mathrm{top}}(T_\varepsilon) > 0$.*

#### Proof of Theorem 2

By Theorem 1 (2.2)–(2.5), for $k = 3$ and $m = 2n+1$ odd ($\omega_m = \frac{(2n+1)\pi}{2h}$), the pole at $z_0 = i\frac{\pi}{2}$ is simple, giving exact Fourier coefficients
$$\widehat{M}_{2n+1}(\cos 3\varphi) = \frac{-2 a \pi \omega_{2n+1}}{h \sinh^2 h \sinh(\pi\omega_{2n+1}/2)}, \qquad \widehat{M}_{2n+1}(\sin 3\varphi) = \frac{+2 i a \pi \omega_{2n+1}}{h \sinh^2 h \cosh(\pi\omega_{2n+1}/2)}.$$
Similarly, for $k = 4$ and $m = 2n \neq 0$ even ($\omega_{2n} = \frac{n\pi}{h}$), the pole at $z_0$ is of exact order $2$ with residue $0$ from the $\zeta^{-1}$ term (by parity), giving exact Fourier coefficients
$$\widehat{M}_{2n}(\cos 4\varphi) = \frac{-4 i a \pi \omega_{2n}^2}{h \sinh^2 h \sinh(\pi\omega_{2n}/2)}, \qquad \widehat{M}_{2n}(\sin 4\varphi) = \frac{-4 a \pi \omega_{2n}^2}{h \sinh^2 h \cosh(\pi\omega_{2n}/2)}.$$
Recall the standard Jacobi Fourier series (with $q = e^{-\pi^2/(2h)}$, so $\frac{2q^{n+1/2}}{1 - q^{2n+1}} = \frac{1}{\sinh(\pi\omega_{2n+1}/2)}$, $\frac{2q^{n+1/2}}{1 + q^{2n+1}} = \frac{1}{\cosh(\pi\omega_{2n+1}/2)}$, $\frac{2q^n}{1 - q^{2n}} = \frac{1}{\sinh(\pi\omega_{2n}/2)}$, $\frac{2q^n}{1 + q^{2n}} = \frac{1}{\cosh(\pi\omega_{2n}/2)}$):
$$\operatorname{sn}(v) = \frac{\pi}{kK}\sum_{n=0}^{\infty}\frac{\sin(\omega_{2n+1}u)}{\sinh(\pi\omega_{2n+1}/2)}, \qquad \operatorname{cn}(v) = \frac{\pi}{kK}\sum_{n=0}^{\infty}\frac{\cos(\omega_{2n+1}u)}{\cosh(\pi\omega_{2n+1}/2)},$$
$$\operatorname{dn}^2(v) = \frac{E}{K} + \frac{\pi^2}{K^2}\sum_{n=1}^{\infty}\frac{n\cos(\omega_{2n}u)}{\sinh(\pi\omega_{2n}/2)}, \qquad \operatorname{sn}(v)\operatorname{cn}(v) = \frac{\pi^2}{k^2 K^2}\sum_{n=1}^{\infty}\frac{n\sin(\omega_{2n}u)}{\cosh(\pi\omega_{2n}/2)}.$$
Differentiating each identity with respect to $v = Ku/h$ (using $\frac{d}{dv}\operatorname{sn} = \operatorname{cn}\operatorname{dn}$, $-\frac{d}{dv}\operatorname{cn} = \operatorname{sn}\operatorname{dn}$, $-\frac{1}{2k^2}\frac{d}{dv}\operatorname{dn}^2 = \operatorname{sn}\operatorname{cn}\operatorname{dn}$, and $\frac{d}{dv}(\operatorname{sn}\operatorname{cn}) = (\operatorname{cn}^2 - \operatorname{sn}^2)\operatorname{dn}$) reproduces the exact Fourier series of $M_{\cos 3\varphi}, M_{\sin 3\varphi}, M_{\cos 4\varphi}, M_{\sin 4\varphi}$, proving (2.10)–(2.11).

Now let $P \in \mathbb{R}[x, y]_{\le 4}$ with $P \notin \ker(\mathcal{M}_{E_e})$. Since $\cos\psi = \operatorname{cn}(v)$, $\sin\psi = \operatorname{sn}(v)$, $\sin 2\psi = 2\operatorname{sn}(v)\operatorname{cn}(v)$, and $\cos 2\psi = \operatorname{cn}^2(v) - \operatorname{sn}^2(v)$, equations (2.10)–(2.11) yield
$$M_P(u) = \operatorname{dn}(v)\, T(\psi(u)), \qquad T(\psi) := A_3\cos\psi + B_3\sin\psi + A_4\sin(2\psi) + B_4\cos(2\psi),$$
with $(A_3, B_3, A_4, B_4) \neq (0, 0, 0, 0)$. Because $\operatorname{dn}(v) \ge \sqrt{1 - k^2} > 0$ and $\psi'(u) = \frac{K}{h}\operatorname{dn}(v) > 0$ everywhere, the map $u \mapsto \psi(u)$ is a real-analytic diffeomorphism from $\mathbb{R}/4h\mathbb{Z}$ onto $\mathbb{R}/2\pi\mathbb{Z}$, preserving all zeros and their multiplicities.

The nonzero trigonometric polynomial $T(\psi)$ has degree $\le 2$ (hence at most $4$ zeros in $[0, 2\pi)$ counted with multiplicity) and zero mean ($\int_0^{2\pi} T(\psi)\,d\psi = 0$). Since $T$ is $2\pi$-periodic and has zero mean, it must change sign at least twice on $[0, 2\pi)$, giving at least two distinct zeros $\psi_1, \psi_2 \in [0, 2\pi)$ of **odd** multiplicity. If neither $\psi_1$ nor $\psi_2$ were simple, each would have multiplicity $\ge 3$, forcing at least $3 + 3 = 6 > 4$ zeros counted with multiplicity—a contradiction! Thus $T(\psi)$ has at least one strictly simple zero $\psi_*$, and $M_P$ has a strictly simple zero $u_* = \psi^{-1}(\psi_*)$. By the implicit function theorem and the Birkhoff–Smale homoclinic theorem (applying $T_\varepsilon$ exchanges $p_+ \leftrightarrow p_-$, so a transverse intersection on $W^u_\varepsilon(p_-) \cap W^s_\varepsilon(p_+)$ simultaneously yields one on $W^u_\varepsilon(p_+) \cap W^s_\varepsilon(p_-)$), $T_\varepsilon$ possesses a hyperbolic Smale horseshoe and $h_{\mathrm{top}}(T_\varepsilon) > 0$ for all sufficiently small $|\varepsilon| > 0$. $\square$

---

### 2.4 Proof of Theorem 3 (Unconditional Local Zero-Entropy Rigidity for Regular Quadratic-Base Real-Analytic Algebraic Curve Families)

**Theorem 3.** *Let $F_\varepsilon(x, y) = F_0(x, y) + \sum_{j=1}^{\infty} \varepsilon^j P_j(x, y)$ be a real-analytic $1$-parameter family of polynomials of bounded degree $\deg P_j \le D$ admitting a **regular quadratic defining polynomial at $\varepsilon = 0$**—that is, after a rigid Euclidean motion and nonzero scalar rescaling, $F_0(x, y) = \frac{x^2}{a^2} + \frac{y^2}{b^2} - 1$ defines a non-circular ellipse $E_0 = E_e$ ($a > b > 0$, $0 < e < 1$)—such that $E_\varepsilon = \{F_\varepsilon = 0\}$ is a smooth strictly convex oval for $|\varepsilon| < \delta$. (No symmetry of $E_\varepsilon$ is assumed.) If there exists a sequence $\varepsilon_n \to 0$ with $\varepsilon_n \neq 0$ and $h_{\mathrm{top}}(T_{\varepsilon_n}) = 0$, then there exists a sufficiently small neighborhood $|\varepsilon| < \delta_0$ ($0 < \delta_0 \le \delta$) on which $E_\varepsilon$ is an ellipse.*

*(Remarks on the local hypotheses.)*
1. *Regular quadratic defining polynomial ($\deg F_0 = 2$):* Restricting to a regular quadratic defining polynomial at $\varepsilon = 0$ rules out extraneous nonconstant polynomial factors $F_0(x, y) = A(x, y) Q_0(x, y)$ ($A \neq 0$ on $E_0$, $\deg A \ge 1$), for which the effective first-order normal displacement along $E_0$ is proportional to the *rational* function $R_1/A$ (which could lie in the rational Melnikov kernel even when the first jet is non-elliptic).
2. *Locality of the conclusion ($|\varepsilon| < \delta_0$):* Without additional global non-degeneracy hypotheses across the full interval $|\varepsilon| < \delta$, an algebraic factorization $F_\varepsilon = \alpha_\varepsilon Q_\varepsilon$ valid near $\varepsilon = 0$ can degenerate at a nonzero parameter value $\varepsilon_* \in (0, \delta)$—for example, $P = \frac{x^2}{4} + y^2 + y^4 - 1$ and $F_t = ((1-t)^2 + t^2 P^2)(((x - 2t)/2)^2 + y^2 - (1-t)^2)$ on $|t| < 2$ yield smooth ellipses for all $t \neq 1$ yet the smooth non-elliptic oval $P = 0$ at $t = 1$ (where the degenerate quadratic contributes only the point $(2, 0) \in \{P = 0\}$). Thus the conclusion holds unconditionally on a sufficiently small neighborhood $|\varepsilon| < \delta_0$ of zero.

#### Proof of Theorem 3

Suppose for contradiction that there is no $\delta_0 \in (0, \delta]$ such that $E_\varepsilon$ is an ellipse for all $|\varepsilon| < \delta_0$. In the finite-dimensional polynomial space $\mathbb{R}[x, y]_{\le D}$, consider the multiplication map
$$\mu : \{(\alpha, Q) \in \mathbb{R}[x, y]_{\le D-2} \times \mathbb{R}[x, y]_{\le 2} : \alpha(0, 0) = 1\} \longrightarrow \mathbb{R}[x, y]_{\le D}, \qquad \mu(\alpha, Q) := \alpha Q.$$
At the base point $(1, F_0)$, the differential is $d\mu_{(1, F_0)}(\dot{\alpha}, \dot{Q}) = \dot{\alpha} F_0 + \dot{Q}$ with $\dot{\alpha}(0, 0) = 0$. If $\dot{\alpha} F_0 + \dot{Q} = 0$, then the irreducible quadratic $F_0$ divides $\dot{Q} \in \mathbb{R}[x, y]_{\le 2}$, forcing $\dot{Q} = c F_0$ and $\dot{\alpha} = -c$; since $\dot{\alpha}(0, 0) = 0$, we obtain $c = 0$, hence $\dot{\alpha} = 0$ and $\dot{Q} = 0$. Therefore $d\mu_{(1, F_0)}$ is injective, so on a small open neighborhood $U \subset \mathbb{R}[x, y]_{\le D}$ of $F_0$ the image $\mathcal{M}_{\mathrm{ell}} \cap U$ of $\mu$ is an embedded real-analytic submanifold of $\mathbb{R}[x, y]_{\le D}$ whose tangent space at $F_0$ is precisely $\langle F_0 \rangle_{\le D} + \mathbb{R}[x, y]_{\le 2}$, and every $F = \alpha Q \in \mathcal{M}_{\mathrm{ell}} \cap U$ has $\{Q = 0\}$ a smooth non-circular ellipse.

Choose $\delta_1 \in (0, \delta]$ small enough that $F_\varepsilon \in U$ for all $|\varepsilon| < \delta_1$. Notice that whenever $F_\varepsilon = \alpha_\varepsilon Q_\varepsilon \in \mathcal{M}_{\mathrm{ell}} \cap U$, the smooth ellipse $\{Q_\varepsilon = 0\}$ is contained in the smooth simple closed curve $E_\varepsilon = \{F_\varepsilon = 0\}$, forcing $E_\varepsilon = \{Q_\varepsilon = 0\}$ to be an ellipse. By our contradiction hypothesis, the real-analytic curve $\varepsilon \mapsto F_\varepsilon$ cannot lie in $\mathcal{M}_{\mathrm{ell}} \cap U$ for all $|\varepsilon| < \delta_1$. Choosing real-analytic local coordinates flattening $\mathcal{M}_{\mathrm{ell}}$ near $F_0$, there exists a unique minimal finite integer $k \ge 1$ and a real-analytic curve $(\alpha_\varepsilon, Q_\varepsilon)$ with $\alpha_0 \equiv 1$ and $Q_0 = F_0$ (where each $\{Q_\varepsilon = 0\}$ is a non-circular ellipse for small $|\varepsilon|$) such that
$$F_\varepsilon(x, y) = \alpha_\varepsilon(x, y) Q_\varepsilon(x, y) + \varepsilon^k R_k(x, y) + O(\varepsilon^{k+1}), \tag{2.12a}$$
with $R_k \in \mathbb{R}[x, y]_{\le D}$ satisfying $R_k \notin T_{F_0}\mathcal{M}_{\mathrm{ell}} = \langle F_0 \rangle_{\le D} + \mathbb{R}[x, y]_{\le 2}$.

To compare the **Euclidean** billiard map $T_\varepsilon$ of $E_\varepsilon$ against the **Euclidean** billiard map of the moving exact ellipse $\{Q_\varepsilon = 0\}$ without affine distortion, apply a real-analytic family of **Euclidean similarities** $\Psi_\varepsilon(x, y) = \lambda_\varepsilon O_\varepsilon (x, y) + w_\varepsilon$ ($\Psi_0 = \mathrm{id}$, with $O_\varepsilon \in SO(2)$, $\lambda_\varepsilon > 0$, $w_\varepsilon \in \mathbb{R}^2$), which **exactly conjugate** Euclidean billiard maps and preserve topological entropy. Choose $\Psi_\varepsilon$ so that $\widetilde{Q}_\varepsilon := Q_\varepsilon \circ \Psi_\varepsilon^{-1}$ takes canonical diagonal form (up to a positive constant factor absorbed into $\widetilde{\alpha}_\varepsilon$):
$$\widetilde{Q}_\varepsilon(x, y) = \frac{x^2}{a_\varepsilon^2} + \frac{y^2}{b_\varepsilon^2} - 1, \qquad a_\varepsilon = a + O(\varepsilon) > b_\varepsilon = b + O(\varepsilon) > 0,$$
with focal half-distance $c_\varepsilon = \sqrt{a_\varepsilon^2 - b_\varepsilon^2} > 0$ and $h_\varepsilon = \operatorname{artanh}(c_\varepsilon / a_\varepsilon) = h + O(\varepsilon)$. Under $\Psi_\varepsilon$, the curve $\widetilde{E}_\varepsilon = \Psi_\varepsilon(E_\varepsilon)$ has defining equation
$$\widetilde{F}_\varepsilon(x, y) := (F_\varepsilon \circ \Psi_\varepsilon^{-1})(x, y) = \widetilde{\alpha}_\varepsilon(x, y)\,\widetilde{Q}_\varepsilon(x, y) + \varepsilon^k \widetilde{R}_k(\varepsilon; x, y) = 0,$$
where $\widetilde{\alpha}_\varepsilon(x, y) = 1 + O(\varepsilon)$ is strictly positive on a neighborhood of $E_0$ and $\widetilde{R}_k(0; x, y) = R_k(x, y)$ (since $\Psi_0 = \mathrm{id}$). Now embed $\widetilde{E}_\varepsilon$ into the **two-parameter family of smooth strictly convex Euclidean billiard tables**
$$\mathcal{C}_{\varepsilon, \tau} : \quad \widetilde{Q}_\varepsilon(x, y) + \tau\, W_\varepsilon(x, y) = 0, \qquad W_\varepsilon(x, y) := \frac{\widetilde{R}_k(\varepsilon; x, y)}{\widetilde{\alpha}_\varepsilon(x, y)} = R_k(x, y) + O(\varepsilon),$$
for $(\varepsilon, \tau)$ in a small neighborhood of $(0, 0) \in \mathbb{R}^2$. Observe two exact Euclidean facts:
1. For $\tau = 0$ and every small $|\varepsilon|$, $\mathcal{C}_{\varepsilon, 0} = \{\widetilde{Q}_\varepsilon = 0\}$ is an **exact Euclidean ellipse**, so its Euclidean billiard map $T_{\varepsilon, 0}$ has a completely unsplit major-axis separatrix.
2. For $\tau = \varepsilon^k$, $\mathcal{C}_{\varepsilon, \varepsilon^k} = \widetilde{E}_\varepsilon$ is Euclidean-similar to $E_\varepsilon$, so $T_{\varepsilon, \varepsilon^k}$ is conjugate to $T_\varepsilon$.

For small $(\varepsilon, \tau)$, the hyperbolic $2$-periodic major-axis orbit $p_\pm(\varepsilon, \tau)$ of $T_{\varepsilon, \tau}$ near $(\pm a_\varepsilon, 0)$ and its local stable and unstable manifolds $W^s_{\varepsilon, \tau}(p_+)$, $W^u_{\varepsilon, \tau}(p_-)$ depend real-analytically on $(\varepsilon, \tau)$. Measuring their signed separation in the real-analytic symplectic separatrix coordinates $(u, I)$ of the moving exact ellipse $\mathcal{C}_{\varepsilon, 0}$ (with $I = 0$ on the unperturbed separatrix of $\widetilde{Q}_\varepsilon$, depending real-analytically on $\varepsilon$), the splitting function $\Delta(\varepsilon, \tau; u) := I^u_{\varepsilon, \tau}(u) - I^s_{\varepsilon, \tau}(u)$ is jointly real-analytic in $(\varepsilon, \tau, u)$ on $\{|\varepsilon| < \delta_1, |\tau| < \delta_1, u \in [0, 4h + 1]\}$ and satisfies $\Delta(\varepsilon, 0; u) \equiv 0$ identically! By Taylor's theorem in $\tau$ at $\tau = 0$ and the first-order Euclidean discrete Melnikov formula (2.1) applied to the exact ellipse $\widetilde{Q}_\varepsilon$ under perturbation $W_\varepsilon$,
$$\Delta(\varepsilon, \tau; u) = \tau\,\frac{\partial \Delta}{\partial \tau}(\varepsilon, 0; u) + O(\tau^2) = \tau\,M_{W_\varepsilon}^{(\widetilde{Q}_\varepsilon)}(u) + O(\tau^2).$$
Because $W_\varepsilon = R_k + O(\varepsilon)$ and $\widetilde{Q}_\varepsilon = F_0 + O(\varepsilon)$ are real-analytic in $\varepsilon$, we have $M_{W_\varepsilon}^{(\widetilde{Q}_\varepsilon)}(u) = M_{R_k}^{(E_0)}(u) + O(\varepsilon)$ uniformly on $[0, 4h]$. Evaluating at $\tau = \varepsilon^k$ (noting $\tau^2 = \varepsilon^{2k} = O(\varepsilon^{k+1})$ since $k \ge 1$) yields the exact Euclidean splitting expansion
$$\Delta_{\widetilde{E}_\varepsilon}(u) = \Delta(\varepsilon, \varepsilon^k; u) = \varepsilon^k M_{R_k}^{(E_0)}(u) + O(\varepsilon^{k+1}).$$

By **Theorem 1** (equation (2.6)), because $R_k \notin \langle F_0 \rangle + \mathbb{R}[x, y]_{\le 2}$, the real-analytic $4h$-periodic function $M_{R_k}^{(E_0)}(u)$ is **not identically zero**. Because $M_{R_k}^{(E_0)}$ has zero mean ($\int_0^{4h} M_{R_k}^{(E_0)}(u)\,du = 0$), there exist $u_1, u_2 \in [0, 4h)$ such that $M_{R_k}^{(E_0)}(u_1) < 0 < M_{R_k}^{(E_0)}(u_2)$.

Hence there exists $\varepsilon_0 > 0$ such that for **every** $0 < |\varepsilon| < \varepsilon_0$, $\Delta_{\widetilde{E}_\varepsilon}(u_1)$ and $\Delta_{\widetilde{E}_\varepsilon}(u_2)$ have opposite strict signs. Because $\Delta_{\widetilde{E}_\varepsilon}(u)$ is real-analytic and non-constant on $[u_1, u_2]$, its zero set in $[u_1, u_2]$ is finite, and at least one zero $u_*(\varepsilon) \in (u_1, u_2)$ is an isolated sign-change zero—meaning $W^u_{\widetilde{E}_\varepsilon}(p_-)$ and $W^s_{\widetilde{E}_\varepsilon}(p_+)$ have a **topological crossing** (not necessarily transverse!). Applying $T_{\widetilde{E}_\varepsilon}$ (which exchanges $p_+ \leftrightarrow p_-$) immediately produces a simultaneous topological crossing of $W^u_{\widetilde{E}_\varepsilon}(p_+)$ and $W^s_{\widetilde{E}_\varepsilon}(p_-)$.

By the **Burns–Weiss Theorem** (*Comm. Math. Phys.* 172, 1995, pp. 95–118), the existence of a heteroclinic cycle of topological crossings between hyperbolic periodic points of a $C^1$ surface diffeomorphism forces a topological horseshoe and strictly positive topological entropy: $h_{\mathrm{top}}(T_\varepsilon) = h_{\mathrm{top}}(T_{\widetilde{E}_\varepsilon}) > 0$ for **all** $0 < |\varepsilon| < \varepsilon_0$. This contradicts $h_{\mathrm{top}}(T_{\varepsilon_n}) = 0$ for $\varepsilon_n \to 0$. $\square$

---

### 2.5 Proof of Proposition 4 (Parallel Offsets of Ellipses)

**Proposition 4.** *For any non-circular ellipse $E_e$ ($0 < e < 1$), let $E_{e, \varepsilon} = E_e + \varepsilon B_1$ be its outer (or inner, for small $|\varepsilon|$) parallel offset at distance $\varepsilon$ (normal displacement $\eta \equiv 1$). Then the even Fourier coefficients of its first-order Melnikov function are given by the exact branch-cut integral*
$$\widehat{M}_{2n}(\eta \equiv 1) = +\frac{2 i \omega_{2n}}{h \sinh(\pi\omega_{2n}/2)} \int_0^h \frac{\sinh x \, \sin(\omega_{2n} x)}{\sqrt{\sinh^2 h - \sinh^2 x}}\,dx, \qquad \omega_{2n} = \frac{n\pi}{h},\; n \ge 1. \tag{2.12}$$
*In particular, for $n = 1$ ($\omega_2 = \pi/h$), the integrand is strictly positive everywhere on $(0, h)$, so $\operatorname{Im}\widehat{M}_2 > 0$ for every $e \in (0, 1)$, proving $h_{\mathrm{top}}(T_\varepsilon) > 0$ for all sufficiently small $|\varepsilon| > 0$.*

#### Proof of Proposition 4

Under uniform normal displacement $\eta \equiv 1$, the first-order generating-function variation is $g_+(z) = g_-(z) = -2\sin\theta(z) = -\frac{2\cosh z}{\sqrt{\cosh^2 z + \sinh^2 h}}$. Inside the strip $0 < \operatorname{Im} z < \pi$, the radicand $\cosh^2 z + \sinh^2 h$ has two simple zeros at $z_\pm = \pm h + i\frac{\pi}{2}$, so $\sqrt{\cosh^2 z + \sinh^2 h}$ admits a single-valued analytic branch outside the finite branch cut $\Gamma = [-h + i\frac{\pi}{2}, h + i\frac{\pi}{2}]$. As $z = x + it$ moves vertically from $t = 0$ to $t = \pi$ at $x > h$, $\cosh z \sim \frac{1}{2}e^{x+it}$ and $\sqrt{\cosh^2 z + \sinh^2 h} \sim \frac{1}{2}e^{x+it}$ both flip sign at $t = \pi$, so $g_+(z + i\pi) = +g_+(z)$ is strictly $i\pi$-periodic.

On $\Gamma$ ($z = x + i\frac{\pi}{2}$, $x \in (-h, h)$), we have $-2\cosh(x + i\frac{\pi}{2}) = -2i\sinh x$, while analytic continuation around $z_+$ from $x > h$ yields $\sqrt{\cosh^2 z + \sinh^2 h} = +\sqrt{\sinh^2 h - \sinh^2 x}$ on the lower lip of $\Gamma$ and $-\sqrt{\sinh^2 h - \sinh^2 x}$ on the upper lip. Because $g_+(z)$ is even with $g_+(+\infty) = g_+(-\infty) = -2$, the shifted function $g_+(z) + 2 = O(e^{-2|\operatorname{Re} z|})$ decays exponentially at both $\pm\infty$, so integration by parts in (2.7) gives $\widehat{M}_{2n} = \frac{i\omega_{2n}}{2h}\int_{-\infty}^\infty (g_+(z) + 2)e^{-i\omega_{2n} z}\,dz$. Applying Cauchy's theorem to the slit rectangle $[-\infty, \infty] \times [0, i\pi] \setminus \Gamma$ gives
$$(1 - e^{\pi\omega_{2n}}) \int_{-\infty}^{\infty} \big(g_+(z) + 2\big) e^{-i\omega_{2n} z}\,dz = \oint_{\Gamma} g_+(z) e^{-i\omega_{2n} z}\,dz,$$
where the positively oriented (CCW) loop around $\Gamma$ traverses the lower lip from $-h$ to $+h$ and the upper lip from $+h$ to $-h$:
$$\oint_\Gamma g_+(z) e^{-i\omega_{2n} z}\,dz = e^{\frac{\pi\omega_{2n}}{2}} \int_{-h}^{h} \frac{-4 i \sinh x}{\sqrt{\sinh^2 h - \sinh^2 x}}\,e^{-i\omega_{2n} x}\,dx = -8 e^{\frac{\pi\omega_{2n}}{2}} \int_0^h \frac{\sinh x \, \sin(\omega_{2n} x)}{\sqrt{\sinh^2 h - \sinh^2 x}}\,dx.$$
Dividing by $1 - e^{\pi\omega_{2n}} = -2 e^{\frac{\pi\omega_{2n}}{2}}\sinh(\frac{\pi\omega_{2n}}{2})$ and multiplying by $\frac{i\omega_{2n}}{2h}$ gives (2.12) identically. For $n = 1$, $\omega_2 x = \pi x / h \in (0, \pi)$ for all $x \in (0, h)$, so $\sinh x > 0$ and $\sin(\pi x / h) > 0$ everywhere on $(0, h)$, proving $\operatorname{Im}\widehat{M}_2 > 0$. Hence $M_{\eta \equiv 1} \not\equiv 0$ is real-analytic and zero-mean, so by Burns–Weiss (1995), $h_{\mathrm{top}}(T_\varepsilon) > 0$ for all sufficiently small $|\varepsilon| > 0$. $\square$

---

## 3. Part II: Non-Perturbative Interval-Certified Topological Horseshoes

### 3.1 Weighted Covering-Relation Entropy Bound (Theorem 4 — Specialization of Bánhelyi–Csendes–Garay 2006)

**Attribution to Bánhelyi–Csendes–Garay (2006, Theorem 2).** The weighted covering-graph topological entropy lower bound $h_{\mathrm{top}}(T) \ge \log\lambda_1(A)$ (where $\lambda_1(A)$ is the dominant eigenvalue of the expanded covering matrix, equivalently the spectral growth rate $\lambda_*$ of $A(z)_{ij} = z^{-m_{ij}}\mathbf{1}_{(i\to j)\in E}$) under uniform separation of distinct covering-chain orbits was established by **Bánhelyi, Csendes, and Garay** (*A Verified Optimization Technique to Bound Topological Entropy Rigorously*, Vienna Preprint ESI 1883, 2006, **Section 2.2, Theorem 2**, building on Galias and Zgliczyński 2001). Theorem 4 below is a self-contained specialization of that established bound to simple directed graphs with fixed outgoing bounce durations $m_i$ per vertex—a criterion that guarantees Bánhelyi–Csendes–Garay's uniform separation hypothesis (a) automatically at a common bounce time from pairwise disjointness of the base h-sets alone (without verifying intermediate-iterate disjointness).

A **$2\mathrm{D}$ h-set** (Zgliczyński–Gidea 2004, *J. Differential Equations* 202, pp. 261–292) in the billiard phase space $\mathbb{A}$ is a compact parallelogram $N = \Phi_N([-1, 1]^2) \subset \mathbb{A}$, where $\Phi_N(u, s) = c_N + u\,\delta_u v_u + s\,\delta_s v_s$ is an invertible affine coordinate chart with $\det[v_u, v_s] \neq 0$ and $\delta_u, \delta_s > 0$. Let $N^- = \Phi_N(\{-1, +1\} \times [-1, 1])$ denote its exit edges.

**Definition (2D Covering Relation).** Given a continuous map $F : N \to \mathbb{A}$ (here $F = T^m$) and two $2\mathrm{D}$ h-sets $N, M \subset \mathbb{A}$, we say $N$ **$F$-covers** $M$, written $N \xRightarrow{F} M$, if in local coordinates $(U(u, s), S(u, s)) := \Phi_M^{-1}(F(\Phi_N(u, s)))$:
1. *(Strict transverse contraction / interior inclusion)* $|S(u, s)| < 1$ for all $(u, s) \in [-1, 1]^2$;
2. *(Strict horizontal stretching across opposite sides)* either
   $$U(-1, s) < -1 \quad\text{and}\quad U(+1, s) > +1 \qquad \forall s \in [-1, 1],$$
   or
   $$U(-1, s) > +1 \quad\text{and}\quad U(+1, s) < -1 \qquad \forall s \in [-1, 1].$$

**Theorem 4 (Covering-Graph Topological Entropy Lower Bound).** *Let $N_0, N_1, \dots, N_{K-1} \subset \mathbb{A}$ be pairwise disjoint $2\mathrm{D}$ h-sets, and let $G = (V, E)$ be a **simple directed graph** on $V = \{0, \dots, K-1\}$ (at most one directed edge per ordered pair $(i, j) \in V \times V$). Suppose each vertex $i \in V$ is assigned a **fixed** positive integer bounce duration $m_i \ge 1$ shared by all edges leaving $i$, such that every directed edge $(i \to j) \in E$ satisfies the covering relation $N_i \xRightarrow{T^{m_i}} N_j$. Define the weighted transition matrix $A(z)_{ij} = z^{-m_i}\mathbf{1}_{(i \to j) \in E}$. If $A(\lambda_*)$ has spectral radius $\rho(A(\lambda_*)) = 1$ for some $\lambda_* > 1$ (supported on a strongly connected component $C \subseteq V$), then*
$$h_{\mathrm{top}}(T) \ge \log \lambda_*. \tag{3.1}$$

*(Necessity of fixed outgoing durations.)* Requiring a fixed outgoing duration $m_i$ per vertex and at most one edge per ordered pair rules out spurious multigraphs—for instance, a single h-set $N_0$ around the hyperbolic diameter orbit of an integrable ellipse satisfies both $N_0 \xRightarrow{T^2} N_0$ and $N_0 \xRightarrow{T^4} N_0$, where distinct edge sequences shadow the same periodic point. With fixed outgoing durations $m_i$ and pairwise disjoint boxes $N_0, \dots, N_{K-1}$, distinct itineraries are guaranteed to occupy distinct boxes at a common bounce time.

#### Proof of Theorem 4

Let $\gamma = (i_0 \to i_1 \to \dots \to i_{r-1} \to i_r = i_0)$ be any finite closed cycle in $G$ with vertex durations $m_{i_k}$. Define the continuous map $H : [-1, 1]^{2r} \to \mathbb{R}^{2r}$ on $(u_0, s_0, \dots, u_{r-1}, s_{r-1}) \in [-1, 1]^{2r}$ by
$$H_{2k}(u, s) = \sigma_k \big(U_{i_k \to i_{k+1}}(u_k, s_k) - u_{k+1}\big), \qquad H_{2k+1}(u, s) = s_{k+1} - S_{i_k \to i_{k+1}}(u_k, s_k), \qquad k = 0, \dots, r-1,$$
with indices modulo $r$, where $\sigma_k = +1$ if $U_{i_k \to i_{k+1}}(-1, \cdot) < -1 < 1 < U_{i_k \to i_{k+1}}(+1, \cdot)$ and $\sigma_k = -1$ in the reversed-orientation case. Check the boundary signs on the faces of the hypercube $[-1, 1]^{2r}$:
- On $u_k = +1$: $\sigma_k U_{i_k \to i_{k+1}}(+1, s_k) > +1 \ge u_{k+1} \implies H_{2k} > 0$.
- On $u_k = -1$: $\sigma_k U_{i_k \to i_{k+1}}(-1, s_k) < -1 \le u_{k+1} \implies H_{2k} < 0$.
- On $s_{k+1} = +1$: $S_{i_k \to i_{k+1}}(u_k, s_k) < +1 \implies H_{2k+1} > 0$.
- On $s_{k+1} = -1$: $S_{i_k \to i_{k+1}}(u_k, s_k) > -1 \implies H_{2k+1} < 0$.

By the **Poincaré–Miranda Theorem**, $H$ has a zero $(u^*, s^*) \in (-1, 1)^{2r}$, which yields a genuine periodic billiard orbit $x_k = \Phi_{N_{i_k}}(u_k^*, s_k^*) \in N_{i_k}$ with $T^{m_{i_k}}(x_k) = x_{k+1}$ for all $k$ and total period $M(\gamma) = \sum_{k=0}^{r-1} m_{i_k}$.

Fix a base vertex $v_0$ in the strongly connected component $C \subseteq V$ supporting $\rho(A_C(\lambda_*)) = 1$, and let $m_{\max} := \max_{i \in C} m_i$ and $\delta_0 := \min_{i \neq j} \operatorname{dist}(N_i, N_j) > 0$. For each integer $L \ge m_{\max}$, let $\mathcal{P}_L$ be the set of all finite admissible vertex paths $\gamma = (v_0 = i_0 \to i_1 \to \dots \to i_r)$ in $C$ satisfying
$$\sum_{\ell=0}^{r-1} m_{i_\ell} \le L < \sum_{\ell=0}^{r} m_{i_\ell}.$$
This family $\mathcal{P}_L$ is **prefix-free** (no path in $\mathcal{P}_L$ is a proper prefix of another). Because $C$ is strongly connected, each $\gamma \in \mathcal{P}_L$ can be extended by a fixed shortest path in $C$ from $i_r$ back to $v_0$ to form a closed cycle $\tilde{\gamma}$, whose Poincaré–Miranda periodic orbit provides a representative point $x(\gamma) \in N_{v_0}$ satisfying $T^{t_k}(x(\gamma)) \in N_{i_k}$ at $t_k := \sum_{\ell=0}^{k-1} m_{i_\ell}$ for all $0 \le k \le r$.

Now take any two **distinct** paths $\gamma^{(1)} = (i_0, \dots, i_{r_1})$ and $\gamma^{(2)} = (j_0, \dots, j_{r_2})$ in $\mathcal{P}_L$. Because $\mathcal{P}_L$ is prefix-free and $i_0 = j_0 = v_0$, there exists a first index $k \ge 1$ ($k \le \min(r_1, r_2)$) such that $i_k \neq j_k$ while $i_\ell = j_\ell$ for all $0 \le \ell < k$. Because every edge leaving vertex $i_\ell$ has the **same fixed duration $m_{i_\ell}$**, both orbits arrive at step $k$ at the **identical common bounce time**
$$t_k = \sum_{\ell=0}^{k-1} m_{i_\ell} = \sum_{\ell=0}^{k-1} m_{j_\ell} \le L.$$
At bounce time $t_k \le L$, we have $T^{t_k}(x(\gamma^{(1)})) \in N_{i_k}$ and $T^{t_k}(x(\gamma^{(2)})) \in N_{j_k}$ with $i_k \neq j_k$, whence the Bowen metric satisfies
$$d_L\big(x(\gamma^{(1)}),\, x(\gamma^{(2)})\big) \ge \operatorname{dist}\big(T^{t_k}(x(\gamma^{(1)})),\, T^{t_k}(x(\gamma^{(2)}))\big) \ge \delta_0 > 0.$$
Thus $\{x(\gamma) : \gamma \in \mathcal{P}_L\}$ is an $(L, \delta_0/2)$-separated set of cardinality $|\mathcal{P}_L|$. Letting $N(n)$ denote the number of admissible paths in $C$ starting at $v_0$ of exact bounce duration $n$, its generating function $\sum_{n=0}^{\infty} N(n) z^{-n} = \big((I - A_C(z))^{-1}\mathbf{1}\big)_{v_0}$ is a nonnegative power series in $z^{-1}$ whose dominant singularity on $(0, \infty)$ is at $z = \lambda_*$ (since $A_C(z)$ is irreducible, entrywise nonnegative, and strictly decreasing on $(0, \infty)$ with $\rho(A_C(\lambda_*)) = 1$). By Pringsheim's theorem and Cauchy–Hadamard, $\limsup_{n\to\infty} N(n)^{1/n} = \lambda_*$. Every path of exact bounce duration $n \in (L - m_{\max}, L]$ belongs to $\mathcal{P}_L$, so $|\mathcal{P}_L| \ge \max_{L - m_{\max} < n \le L} N(n)$, whence
$$h_{\mathrm{top}}(T) \ge \limsup_{L \to \infty} \frac{1}{L}\log s_L(\delta_0/2) \ge \limsup_{L \to \infty} \frac{1}{L}\log |\mathcal{P}_L| = \log\lambda_*. \qquad \square$$

---

### 3.2 Rigorous Interval-Arithmetic Engine & Strict Convexity Proofs

To certify every covering inequality in Theorem 4 with zero unverified floating-point error, we implement a self-contained outward-rounded interval billiard engine (`submission/verify.py`) using `mpmath.iv` at `iv.dps = 25`:

1. **Exact 1-line specular reflection law:** Measuring $\alpha \in (-\frac{\pi}{2}, \frac{\pi}{2})$ from the inward unit normal $\mathbf{n}_{\mathrm{in}} = (\cos\psi, \sin\psi)$ toward the CCW unit tangent $\mathbf{t} = (\cos(\psi - \frac{\pi}{2}), \sin(\psi - \frac{\pi}{2}))$, the outgoing unit ray is $\mathbf{v} = (\cos(\psi - \alpha), \sin(\psi - \alpha)) = (-\cos\beta, -\sin\beta)$ with $\beta = \psi - \alpha + \pi$, and the post-collision angle at the next boundary point with inward normal angle $\psi_{\mathrm{new}}$ is identically
   $$\alpha_{\mathrm{new}} = \beta - \psi_{\mathrm{new}} \pmod{2\pi}.$$
2. **Safe branch-cut-free `atan2_iv_safe`:** Splits $(y, x)$ into four strictly away-from-zero half-planes ($x > 0$, $y > 0$, $y < 0$, $x < 0$) to avoid `mpmath.iv.atan2` branch-cut wrapping.
3. **Rigorous collision-time enclosure:** Every positive hit time $t > 0$ (and radial boundary root $r > 0$ on $\Omega_{\mathrm{A}}$) is enclosed via the Intermediate Value Theorem ($g(t_{\mathrm{lo}}).b < 0 < g(t_{\mathrm{hi}}).a$ with $t_{\mathrm{lo}}.a > 0$) followed by $3$ Interval Newton tightening steps confirming $g'(t) > 0$ strictly across the entire enclosure (simultaneously guaranteeing non-grazing transversality!).
4. **Step-by-step Mean-Value Centered Form, common angular lifts, and nonempty target intersections:** At every single bounce $1, \dots, m$, the map is evaluated both on the tight tile midpoint and on the box with first-order partial derivatives $(\partial_u, \partial_s)$ (or $(\partial_u, \partial_s, \partial_\varepsilon)$ for continuum parameter bands), and the box value is immediately intersected modulo $2\pi$ with its Mean-Value enclosure before the next bounce (explicitly asserting nonempty intersections and non-grazing incidence $|\alpha| < \pi/2$). For each covering relation $N_{\mathrm{src}} \xRightarrow{T^m} N_{\mathrm{dst}}$, the verifier locks a **single common integer angular lift $k_{\mathrm{dst}} \in \mathbb{Z}$** across every tile and both exit edges $u = \pm 1$ (confirming $|\Delta\phi| < \pi$ with no wraparound), explicitly checks **nonempty target-coordinate intersections** ($s_{\mathrm{lo}} \le s_{\mathrm{hi}}$ and $u_{\mathrm{lo}} \le u_{\mathrm{hi}}$) before testing $|s| < 1$ and $|u| > 1$, and certifies the exact rotated h-sets $R^j(N_k)$ of Theorem 5c via outward-rounded `mpmath.iv` shifts $c_\theta + \frac{2\pi j}{3}$.

#### Analytic Strict Convexity Certificates ($\kappa > 0$ everywhere)

- **Quartic oval family $\Omega_{\mathrm{Q}}(\varepsilon): F_\varepsilon(x, y) = \frac{x^2}{4} + y^2 + \varepsilon y^4 - 1 \le 0$ ($\varepsilon \ge 0$):**
  Its Hessian is $\nabla^2 F_\varepsilon(x, y) = \operatorname{diag}\!\big(\frac{1}{2},\; 2 + 12\varepsilon y^2\big) \succ 0$ everywhere on $\mathbb{R}^2$, and $\nabla F_\varepsilon = 0$ only at $(0, 0)$ where $F_\varepsilon = -1 < 0$. Hence $\partial\Omega_{\mathrm{Q}}(\varepsilon)$ is real-analytic and strictly convex ($\kappa > 0$ everywhere) for **all** $\varepsilon \ge 0$.

- **Zero-symmetry cubic-quartic oval $\Omega_{\mathrm{A}}: F(x, y) = \frac{x^2}{4} + y^2 + 0.02 x^3 + 0.02 x^2 y + 0.002 x^4 + 0.8 y^4 - 1 \le 0$:**
  First, on $\{F \le 0\}$, we have $\frac{1}{4}x^2 + 0.02 x^3 + 0.002 x^4 + y^2 + 0.02 x^2 y + 0.8 y^4 \le 1$. Completing the square in $y$ gives $y^2 + 0.02 x^2 y = (y + 0.01 x^2)^2 - 0.0001 x^4$, so $0.0019 x^4 + 0.02 x^3 + 0.25 x^2 \le 1$, which implies $|x| \le 2.3$ (and $|y| \le 1.1$). On $|x| \le 2.3, |y| \le 1.1$, the Hessian satisfies:
  $$F_{xx} = 0.5 + 0.12 x + 0.04 y + 0.024 x^2 \ge 0.5 - 0.276 - 0.044 = 0.180 > 0, \qquad F_{yy} = 2 + 9.6 y^2 \ge 2,$$
  $$|F_{xy}| = |0.04 x| \le 0.092 \implies F_{xx} F_{yy} - F_{xy}^2 \ge 0.360 - 0.0085 = 0.3515 > 0.$$
  Thus $\nabla^2 F \succ 0$ strictly everywhere on $\Omega_{\mathrm{A}}$, certifying strict convexity ($\kappa > 0$ everywhere) while possessing **no** nontrivial Euclidean isometry (neither $x \mapsto -x$, $y \mapsto -y$, $(x, y) \mapsto (-x, -y)$, nor any rotation preserves $F$).

- **Perturbed-circle trigonometric oval $\Omega_{\mathrm{T}}: r(\theta) = 1 + 0.085\cos(3\theta)$:**
  The signed curvature numerator satisfies
  $$r^2 + 2(r')^2 - r r'' \ge r(\theta)\big(r(\theta) - r''(\theta)\big) = \big(1 + 0.085\cos 3\theta\big)\big(1 + 10\cdot 0.085\cos 3\theta\big) \ge (1 - 0.085)(1 - 0.85) = 0.13725 > 0$$
  for every $\theta \in [0, 2\pi]$. Thus $\partial\Omega_{\mathrm{T}}$ is real-analytic and strictly convex ($\kappa > 0$ everywhere), and is a perturbation of the **circle** (not a non-circular ellipse).

---

### 3.3 Certified Non-Perturbative Horseshoes (Theorem 5)

**Theorem 5 (Interval-Certified Positive Topological Entropy Bounds).** *The outward-rounded interval verifier `submission/verify.py` certifies the following rigorous lower bounds on topological entropy:*

1. **Continuum & Large-Deformation Quartic Oval Family $\Omega_{\mathrm{Q}}(\varepsilon)$ ($\frac{x^2}{4} + y^2 + \varepsilon y^4 \le 1$):**
   Using three pairwise disjoint $2\mathrm{D}$ h-sets $N_0$ (centered at the hyperbolic $2$-periodic major-axis vertex $(0, 0)$), $N_1$ (on $W^u(0,0)$), and $N_2$ (near the symmetric homoclinic midpoint $\phi = \frac{\pi}{2}$) forming a simple strongly connected directed graph with fixed outgoing durations $m_0 = 2$, $m_1 = 2$, $m_2 = 3$ satisfying the five covering relations
   $$N_0 \xRightarrow{T^2} N_0, \qquad N_0 \xRightarrow{T^2} N_1, \qquad N_1 \xRightarrow{T^2} N_2, \qquad N_2 \xRightarrow{T^3} N_0, \qquad N_2 \xRightarrow{T^3} N_1,$$
   the weighted transition matrix $A(z)$ has characteristic equation $\det(I - A(z)) = 1 - z^{-2} - z^{-5} = 0$, giving the renewal equation $\lambda_*^{-2} + \lambda_*^{-5} = 1$ ($\lambda_* > 1.2365057033$, certified in `mpmath.iv`). By Theorem 4, we rigorously certify
   $$h_{\mathrm{top}}\!\big(T_{\Omega_{\mathrm{Q}}(\varepsilon)}\big) \ge \log\lambda_* > 0.212289$$
   - simultaneously for **every** $\varepsilon$ in the uncountable continuum interval $\varepsilon \in [0.90, 1.10]$ (via $20$ contiguous parameter sub-intervals of width $0.01$ with linearly tracked centers $c_k(\varepsilon)$ and $3$-variable `IJet3` propagation), AND
   - at all six discrete large-deformation milestones $\varepsilon \in \{0.10, 0.25, 0.50, 1.00, 2.00, 5.00\}$.

2. **Zero-Symmetry Cubic-Quartic Oval $\Omega_{\mathrm{A}}$ ($\frac{x^2}{4} + y^2 + 0.02 x^3 + 0.02 x^2 y + 0.002 x^4 + 0.8 y^4 \le 1$):**
   Using three pairwise disjoint h-sets $N_0$ (at the shifted asymmetric hyperbolic $2$-periodic point $p_+ \approx (-0.0342556, 0)$ with $\lambda_u \approx 190.63$), $N_1$, and $N_2$ along a transverse homoclinic orbit satisfying the same simple $5$-edge covering graph ($m_0 = 2, m_1 = 2, m_2 = 3$), we rigorously certify
   $$h_{\mathrm{top}}\!\big(T_{\Omega_{\mathrm{A}}}\big) \ge \log\lambda_* > 0.212289.$$

3. **Perturbed-Circle Real-Analytic Oval $\Omega_{\mathrm{T}}$ ($r(\theta) = 1 + 0.085\cos(3\theta)$, no elliptic base):**
   Using the $3$-fold rotational symmetry $R(\theta, \alpha) = (\theta + \frac{2\pi}{3}, \alpha)$ (which commutes with $T$) and eight base h-sets $N_0, N_1, \dots, N_7$ together with their **exact `mpmath.iv`-shifted rotations** $R(N_k), R^2(N_k)$ ($24$ pairwise disjoint h-sets in total) along a $12$-bounce symmetric heteroclinic orbit from the hyperbolic $2$-periodic orbit $(0, 0) \leftrightarrow (\pi, 0)$ ($\lambda_u \approx -7.3646$) to $(\frac{2\pi}{3}, 0)$, we certify all $10$ covering relations (every vertex having uniform outgoing duration $m_v = 2$)
   $$N_0 \xRightarrow{T^2} \{N_0, N_1\}, \qquad N_1 \xRightarrow{T^2} N_2 \xRightarrow{T^2} \dots \xRightarrow{T^2} N_7 \xRightarrow{T^2} \{R(N_0), R(N_1)\}.$$
   By exact $3$-fold symmetry, this yields a simple strongly connected $24$-vertex covering graph with uniform outgoing duration $m_v = 2$ at every vertex, whose transition matrix satisfies $\rho(A(\lambda_*)) = 1$ at $\lambda_*^{-2} + \lambda_*^{-14} = 1$ ($\lambda_* > 1.1204565458$, certified in `mpmath.iv`), proving via Theorem 4
   $$h_{\mathrm{top}}\!\big(T_{\Omega_{\mathrm{T}}}\big) \ge \log\lambda_* > 0.113736.$$

4. **Falsification & Negative Controls (Integrable Unperturbed Ellipse $\Omega_{\mathrm{Q}}(0)$):**
   On the unperturbed ellipse $\varepsilon = 0$, the verifier confirms: (i) all six degree-$\le 2$ polynomial perturbations ($1, x, y, x^2, xy, y^2$) yield $|M(u)| < 10^{-30}$; (ii) the tangent vectors $v_u, v_s$ of $W^u(0,0)$ and $W^s(\pi, 0)$ at $\phi = \frac{\pi}{2}$ are collinear ($|\det[v_u, v_s]| < 10^{-25}$), so the covering-relation frame is singular and the horseshoe certificate strictly rejects the integrable ellipse.

---

## 4. References

All references below were opened and verified directly during this work:

1. M. Bessa, G. Del Magno, J. Lopes Dias, J. P. Gaivão, and M. J. Torres, *Billiards in generic convex bodies have positive topological entropy*, Adv. Math. **442** (2024), 109592; arXiv:2201.01362.
2. M. Weinreich, *Algebraic Billiards in the Fermat Hyperbola*, arXiv:2406.16172 (2024/2025).
3. M. Bialy and A. E. Mironov, *Integrable Billiards and Related Topics*, ICM 2026 survey, arXiv:2510.03790 (2025); building on *The Birkhoff–Poritsky conjecture for centrally-symmetric billiard tables*, Ann. of Math. **196** (2022), 389–413.
4. I. Baldomá, A. Florio, M. Leguil, and T. M.-Seara, *Chaoticity of generic analytic convex billiards*, arXiv:2605.19897 (2026).
5. A. Delshams and R. Ramírez-Ros, *Poincaré–Melnikov–Arnold method for analytic planar maps*, Nonlinearity **9** (1996), 1–26; and *Melnikov potential for exact symplectic maps*, Comm. Math. Phys. **190** (1997), 213–245.
6. A. Delshams, Yu. Fedorov, and R. Ramírez-Ros, *Homoclinic billiard orbits inside symmetrically perturbed ellipsoids*, Nonlinearity **14** (2001), no. 5, 1141–1195 (preprint `mp_arc 00-465`, Nov. 2000; §4.6, Eqs. (4.8)–(4.10), Lemma 4.4, and Theorem 4.4).
7. K. Burns and H. Weiss, *A geometric criterion for positive topological entropy*, Comm. Math. Phys. **172** (1995), 95–118.
8. P. Zgliczyński and M. Gidea, *Covering relations for multidimensional dynamical systems*, J. Differential Equations **202** (2004), 261–292.
9. B. Bánhelyi, T. Csendes, and B. M. Garay, *A Verified Optimization Technique to Bound Topological Entropy Rigorously*, Vienna Preprint ESI 1883 (December 2006), https://www.esi.ac.at/preprints/esi1883.pdf (Section 2.2, Theorem 2; building on Z. Galias and P. Zgliczyński 2001).
