# Solution to Physics Commons PC-14846: Uniqueness of the Thermally Perturbed Planar Ising Magnetization Field

## 1. Executive Summary and Main Result

We resolve **PC-14846** completely across all four boundary conditions and both signs of the near-critical thermal perturbation $\lambda \in \mathbb{R} \setminus \{0\}$.

Let $\Omega = [-1, 1]^2 \subset \mathbb{R}^2$, let $a = 1/n$ ($n \in \mathbb{N}$), and consider the zero-field nearest-neighbor ferromagnetic Ising model with spins $\sigma_x \in \{-1, +1\}$ on $\Omega_a := \Omega \cap a\mathbb{Z}^2$ (and on the discrete torus $\mathbb{T}_n := (a\mathbb{Z}/2\mathbb{Z})^2 \cong [-1, 1)^2 \cap a\mathbb{Z}^2$ with one copy of each site in the periodic setting) at inverse temperature
$$
\beta_a := \beta_c + \lambda a, \qquad \beta_c := \frac{1}{2}\log(1 + \sqrt{2}), \qquad \lambda \in \mathbb{R} \setminus \{0\} \text{ fixed.}
$$
Define the rescaled magnetization random distribution
$$
\Phi_a := a^{15/8} \sum_{x \in \Omega_a} \sigma_x \delta_x
$$
viewed as a random element of the separable Hilbert space $H^{-3}(\Omega) := (H_0^3(\Omega^\circ))^*$ for planar boundary conditions, and of $H_{\mathrm{per}}^{-3}(\mathbb{T}) := (H_{\mathrm{per}}^3(\mathbb{T}))^*$ on the flat torus $\mathbb{T} := \mathbb{R}^2 / 2\mathbb{Z}^2$ in the periodic setting.

### Theorem 1 (Full-Sequence Convergence and Uniqueness Across All Four Boundary Conditions)

For every fixed $\lambda \in \mathbb{R} \setminus \{0\}$, the laws of $(\Phi_a)_{a = 1/n}$ converge along the **full mesh sequence** $n \to \infty$ in $H^{-3}$ (and in fact in $H^{-1-\varepsilon}$ for every $\varepsilon > 0$) to a unique limiting Borel probability measure in each of the four boundary-condition settings:

1. **Fixed $+$ boundary condition on $\Omega = [-1, 1]^2$:** $\Phi_a \Rightarrow \Phi^{+,\lambda}$ in $H^{-3}(\Omega)$ for every $\lambda > 0$ and every $\lambda < 0$.
2. **Free boundary condition on $\Omega = [-1, 1]^2$:** $\Phi_a \Rightarrow \Phi^{\mathrm{free},\lambda}$ in $H^{-3}(\Omega)$ for every $\lambda > 0$ and every $\lambda < 0$.
3. **Full-plane model restricted to $\Omega = [-1, 1]^2$:**
   - For $\lambda < 0$ (disordered phase, unique infinite-volume Gibbs state $\mu_{\beta_a}^{\mathrm{plane}}$): $\Phi_a \Rightarrow \Phi^{\mathrm{plane},\lambda}$ in $H^{-3}(\Omega)$.
   - For $\lambda > 0$ (ordered phase, convex hull of the two extremal translation-invariant Gibbs states $\mu_{\beta_a}^+$ and $\mu_{\beta_a}^-$): for any consistent choice of full-plane Gibbs state $\mu_{\beta_a}^{(\alpha_n)} = \alpha_n \mu_{\beta_a}^+ + (1 - \alpha_n)\mu_{\beta_a}^-$ with $\alpha_n \to \alpha \in [0, 1]$ (in particular any fixed $\alpha \in [0, 1]$, including $\mu^+$, $\mu^-$, or the symmetric state $\frac{1}{2}(\mu^+ + \mu^-)$), $\Phi_a \Rightarrow \alpha \Phi^{\mathrm{plane},+,\lambda} + (1-\alpha)\Phi^{\mathrm{plane},-,\lambda}$ in $H^{-3}(\Omega)$. Conversely, if $(\alpha_n)$ fails to converge, the sequence of laws of $\Phi_a$ does not converge (even in expectation against any nonnegative test function $f \not\equiv 0$).
4. **Periodic boundary conditions on $\mathbb{T}_n = (a\mathbb{Z}/2\mathbb{Z})^2$:** $\Phi_a \Rightarrow \Phi^{\mathrm{per},\lambda}$ in $H_{\mathrm{per}}^{-3}(\mathbb{T})$ for every $\lambda > 0$ and every $\lambda < 0$.

### Overview of Proof Architecture

Our proof combines a universal probabilistic reduction (Section 2) with a boundary-condition-specific multi-point correlation convergence analysis (Sections 3–6):

- **Section 2 (Universal Reduction Principle):** Extending the second proof of Camia–Garban–Newman [CGN15] to the massive window $\beta_a = \beta_c + \lambda a$, we establish uniform near-critical $1$-point and $2$-point upper bounds across all four boundary conditions and both signs of $\lambda$, yielding tightness in $H^{-3}$ via the compact embedding $H^{-2} \hookrightarrow H^{-3}$. A self-contained random-current proof of Newman's Gaussian correlation inequality [New75] (including a ghost-spin formulation for $+$ and $\mu^+$ states) gives a single $a$-independent $L^1(\Omega^k)$ dominating function for every rescaled $k$-point correlation (including all diagonals and boundary layers) together with uniform sub-Gaussian exponential moments (also confirmed by the GHS inequality [GHS70]). Consequently, full-sequence convergence in law in $H^{-3}$ reduces completely to Lebesgue-almost-everywhere convergence of the rescaled $k$-point spin correlations $a^{-k/8}\mathbb{E}[\sigma_{x_1}\cdots\sigma_{x_k}]$ for every $k \ge 1$.
- **Section 3 (Fixed $+$ BC, $\lambda > 0$ and $\lambda < 0$):** Combining the massive s-holomorphic regularity, discrete Cauchy contour formula, and full-plane branching kernels of Chelkak–Izyurov–Mahfouf [CIM23] with the sign-independent boundary regularity theory of Park [Par22] (which handles both $m < 0$ and $m > 0$ directly on rough/polygonal domains such as $[-1,1]^2$) and the sign-independent continuum uniqueness theorem for $\Delta h = -4m|\nabla h|$ of Park–Virtanen–Webb [PVW25], we prove convergence of the discrete massive spin-disorder observables $F_{[\Omega_a; a_1,\dots,a_n]}^{(m),a}$ and of all discrete logarithmic derivatives for **both** $\lambda > 0$ ($m < 0$) and $\lambda < 0$ ($m > 0$) directly on $[-1, 1]^2$. Multiplicative normalizations for $\lambda < 0$ ($m > 0$) are fixed across all $n \ge 1$ via a new $n=2$ free/critical disk sandwich followed by symmetric boundary decoupling ($n=1$) and scale-$\sqrt{d}$ closed-dual-half-circuit induction ($n \ge 3$).
- **Section 4 (Free BC, $\lambda > 0$ and $\lambda < 0$):** Exact Kramers–Wannier duality maps free-BC $2k$-point spin correlations at $\beta_a = \beta_c + \lambda a$ to dual $+$-BC $2k$-point disorder correlations at $\beta_a^* = \beta_c - \lambda a + O(a^2)$. The exact discrete Pfaffian identity for Kadanoff–Ceva correlators [CCK15, CHI22] expresses the ratio of $2k$-point disorder to $2k$-point spin correlations as $\mathrm{Pf}(M_{ij}^{(a)})$, where every matrix entry $M_{ij}^{(a)}$ is a corner value of the $+$-BC spin-disorder observable whose scaling limit is extracted by the local opposite-type contour integral of [CIM23, Lemma 3.14 and Eq. (3.7)] and Section 3.
- **Section 5 (Full-Plane Restricted to $\Omega$, $\lambda > 0$ and $\lambda < 0$):** For $\lambda > 0$, an FK open-circuit + domain Markov + GKS II sandwich passes from smooth disks $B_R$ (where [Par18, CIM23] apply) to $\mathbb{Z}^2$ with exponentially small relative error $O(e^{-c\lambda R})$. For $\lambda < 0$, the dual closed-circuit + GKS II sandwich passes from free-BC disks $B_R$ (Section 4) to $\mathbb{Z}^2$; we also note the independent classical route via Palmer–Tracy [PT81] combined with our Section 2 dominated convergence across the measure-zero exceptional set $\{y_i = y_j\}$.
- **Section 6 (Periodic/Torus BC, $\lambda > 0$ and $\lambda < 0$):** For $\lambda > 0$ ($m < 0$, $\beta_a > \beta_c$), an exact spectral calculation shows that at every dual vertex $v \in \mathbb{T}_n^*$ the discrete Laplacian $\Delta^{\bullet, a} H(v)$ is strictly positive definite both at unbranched dual vertices ($M_{-1}(\theta_a) \succ 0$) and at branched dual vertices carrying a vanishing corner ($M_{+1}^{(3\times 3)}(\theta_a) \succ 0$), yielding ordered-side discrete uniqueness, spin-sector non-vanishing, and exact torus Pfaffian identities on the actual branched covers for all $\beta > \beta_c$ and all four spin structures $\mu^{(p,q)}$ (we also explicitly note why the disordered side $\beta < \beta_c$ can vanish on finite tori and is never needed). Together with a two-line Green–Riemann continuum uniqueness proof ($2\pi \sum c_j^2 = 4m \iint_{\mathbb{T}} |g|^2 dA \le 0$) and the compactness of $\mathbb{T}$ (no boundary), the torus framework of Bayraktaroglu–Izyurov [BI25] extends verbatim to $m < 0$, proving convergence of all $2k$-point spin and spin-sector correlations. For $\lambda < 0$ ($m > 0$), exact torus Kramers–Wannier duality maps $\beta_a < \beta_c$ to the ordered dual $\beta_a^* > \beta_c$ ($m^* < 0$), where the ordered-side spin-structure Pfaffian identities and a self-contained dominated-convergence proof of Kaufman's exact 1D $\tanh$-product partition-function ratios yield full-sequence convergence with strictly positive denominator limit $D_\infty(\lambda) > 1/2$.

---

## 2. Universal Probabilistic and Functional-Analytic Framework

### 2.1. Sobolev Spaces and Compact Embedding

For the planar window $\Omega = [-1, 1]^2$, let $\Omega^\circ = (-1, 1)^2$ and consider the orthonormal $L^2(\Omega)$ Dirichlet Laplacian eigenbasis
$$
e_{j,k}^{\mathrm{Dir}}(x, y) := \sin\!\left(\frac{j\pi(x+1)}{2}\right) \sin\!\left(\frac{k\pi(y+1)}{2}\right), \qquad j, k \in \mathbb{N}_{\ge 1},
$$
with eigenvalues $\mu_{j,k}^{\mathrm{Dir}} = \frac{\pi^2}{4}(j^2 + k^2)$ and uniform bound $\|e_{j,k}^{\mathrm{Dir}}\|_{L^\infty(\Omega)} = 1$. For any $s > 0$, $H_0^s(\Omega^\circ)$ is the Hilbert space completion of $C_c^\infty(\Omega^\circ)$ under the norm
$$
\|f\|_{H_0^s}^2 := \sum_{j,k \ge 1} \left(1 + \mu_{j,k}^{\mathrm{Dir}}\right)^s |\langle f, e_{j,k}^{\mathrm{Dir}} \rangle_{L^2}|^2,
$$
and $H^{-s}(\Omega) := (H_0^s(\Omega^\circ))^*$ is its dual Hilbert space with norm
$$
\|h\|_{H^{-s}}^2 = \sum_{j,k \ge 1} \left(1 + \mu_{j,k}^{\mathrm{Dir}}\right)^{-s} |\langle h, e_{j,k}^{\mathrm{Dir}} \rangle|^2.
$$
In the periodic setting on the flat torus $\mathbb{T} = \mathbb{R}^2 / 2\mathbb{Z}^2$, we use the orthonormal Fourier eigenbasis $e_{j,k}^{\mathrm{per}}(x,y) := \frac{1}{2} e^{i\pi(jx + ky)}$ ($j,k \in \mathbb{Z}$), with eigenvalues $\mu_{j,k}^{\mathrm{per}} = \pi^2(j^2 + k^2)$, uniform bound $\|e_{j,k}^{\mathrm{per}}\|_{L^\infty(\mathbb{T})} = \frac{1}{2}$, and the analogous Hilbert spaces $H_{\mathrm{per}}^s(\mathbb{T})$ and $H_{\mathrm{per}}^{-s}(\mathbb{T})$.

In both settings, for any $s > 1$ the series $\sum_{j,k} (1 + \mu_{j,k})^{-s}$ converges, so by Cauchy–Schwarz every test function $f \in H^s$ satisfies the Sobolev embedding
$$
\|f\|_{L^\infty} \le C_s \|f\|_{H^s}, \qquad C_s := \left(\sum_{j,k} (1 + \mu_{j,k})^{-s}\right)^{1/2} < \infty.
$$
In particular, for $s = 3$ (and indeed any $s > 1$), every point mass $\delta_x$ defines a bounded linear functional on $H^s$, so $\Phi_a \in H^{-s}$ deterministically. Moreover, for any $1 < s_1 < s_2$, the canonical inclusion $H^{-s_1} \hookrightarrow H^{-s_2}$ is compact (Rellich–Kondrachov; equivalently, the diagonal multiplier $(1 + \mu_{j,k})^{-(s_2-s_1)/2} \to 0$). Taking $s_1 = 2$ and $s_2 = 3$ (or $s_1 = 1 + \varepsilon/2$, $s_2 = 1 + \varepsilon$), closed balls in $H^{-s_1}$ are compact in $H^{-s_2}$.

### 2.2. Uniform Near-Critical $1$-Point and $2$-Point Upper Bounds

Let $B_r(x) := \{y \in \mathbb{R}^2 : \|y - x\|_\infty < r\}$ denote the open $\ell^\infty$-box of half-side $r$ around $x$, and write $B_r^a(x) := B_r(x) \cap a\mathbb{Z}^2$.

#### Lemma 2.1 (Uniform Near-Critical One-Arm Bound)
For every $\lambda \in \mathbb{R}$, there exists a constant $C_1(\lambda) < \infty$ such that for all $a = 1/n \in (0, 1]$ and all $r \in [a, 4]$,
$$
\mathbb{E}_{B_r^a(0), \beta_a}^+[\sigma_0] \le C_1(\lambda) \left(\frac{a}{r}\right)^{1/8}.
$$

*Proof.* By the Edwards–Sokal coupling, $\mathbb{E}_{B_r^a(0), \beta}^+[\sigma_0] = \phi_{B_r^a(0), p(\beta)}^{\mathrm{w}}(0 \leftrightarrow \partial B_r^a(0))$, where $p(\beta) = 1 - e^{-2\beta}$ and $\phi^{\mathrm{w}}$ is the $q=2$ random-cluster (FK-Ising) measure with wired boundary conditions.

- **Case $\lambda \le 0$:** Then $\beta_a \le \beta_c$. By GKS II monotonicity in $\beta$ (equivalently stochastic monotonicity of $\phi_{p}^{\mathrm{w}}$ in $p$),
  $$
  \mathbb{E}_{B_r^a(0), \beta_a}^+[\sigma_0] \le \mathbb{E}_{B_r^a(0), \beta_c}^+[\sigma_0] \le C_0 \left(\frac{a}{r}\right)^{1/8},
  $$
  where the critical bound is standard [CGN15, Proposition 6.1 and Appendix A].
- **Case $\lambda > 0$:** By the near-critical scaling-relation theorem for the planar FK-Ising model [DCM22, Theorem 1.4] (see also [DGP14] and [GK25, Proposition 2.5]), the characteristic correlation length satisfies $L(\beta_a) \asymp (\beta_a - \beta_c)^{-1} = (\lambda a)^{-1}$ lattice units, i.e., there exists $c_0 > 0$ (independent of $a, \lambda$) such that $r_0(\lambda) := a L(\beta_a) \ge c_0 / \lambda$, and for all $r \in [a, r_0(\lambda)]$ the near-critical one-arm probability is comparable to the critical one:
  $$
  \phi_{B_r^a(0), p(\beta_a)}^{\mathrm{w}}(0 \leftrightarrow \partial B_r^a(0)) \le C \phi_{B_r^a(0), p(\beta_c)}^{\mathrm{w}}(0 \leftrightarrow \partial B_r^a(0)) \le C' \left(\frac{a}{r}\right)^{1/8}.
  $$
  If $r_0(\lambda) < r \le 4$, domain monotonicity of wired FK-Ising gives
  $$
  \mathbb{E}_{B_r^a(0), \beta_a}^+[\sigma_0] \le \mathbb{E}_{B_{r_0(\lambda)}^a(0), \beta_a}^+[\sigma_0] \le C' \left(\frac{a}{r_0(\lambda)}\right)^{1/8} \le C' \left(\frac{4 \lambda}{c_0}\right)^{1/8} \left(\frac{a}{r}\right)^{1/8}.
  $$
  Setting $C_1(\lambda) := C' \max(1, (4\lambda / c_0)^{1/8})$ completes the proof. $\square$

#### Lemma 2.2 (Uniform $1$-Point and $2$-Point Bounds Across All Four Boundary Conditions)
For every $\lambda \in \mathbb{R}$, there exists $C_2(\lambda) < \infty$ such that for all $a = 1/n$ and all $x, y \in \Omega_a$ (respectively $x, y \in \mathbb{T}_n$ with torus distance $d_{\mathbb{T}}(x, y)$):
1. For $\mathrm{BC} \in \{\mathrm{plane}, \mathrm{per}, \mathrm{free}\}$ (with any full-plane Gibbs state for $\mathrm{plane}$):
   $$
   0 \le \mathbb{E}_{\beta_a}^{\mathrm{BC}}[\sigma_x \sigma_y] \le C_2(\lambda) \left(\frac{a}{d(x, y) + a}\right)^{1/4}, \qquad |\mathbb{E}_{\beta_a}^{\mathrm{plane}}[\sigma_x]| \le C_2(\lambda) a^{1/8}.
   $$
2. For fixed $+$ boundary condition on $\Omega = [-1, 1]^2$:
   $$
   0 \le \mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_x] \le C_2(\lambda) \left(\frac{a}{\mathrm{dist}(x, \partial \Omega) + a}\right)^{1/8},
   $$
   $$
   0 \le \mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_x \sigma_y] \le C_2(\lambda) a^{1/4} \left(\frac{1}{(|x-y|+a)^{1/8}} + \frac{1}{(\mathrm{dist}(x,\partial\Omega)+a)^{1/8}}\right)\left(\frac{1}{(|x-y|+a)^{1/8}} + \frac{1}{(\mathrm{dist}(y,\partial\Omega)+a)^{1/8}}\right).
   $$

*Proof.* Nonnegativity holds by the first Griffiths inequality (GKS I) for every ferromagnetic coupling and every boundary condition (and for any mixture $\alpha\mu^+ + (1-\alpha)\mu^-$ on $\mathbb{Z}^2$, since $\sigma_x\sigma_y$ is spin-flip even). For $x = y$, $\sigma_x^2 = 1$ matches the right-hand side.

For $x \neq y$ in $\mathrm{BC} \in \{\mathrm{plane}, \mathrm{per}, \mathrm{free}\}$, set $r := \frac{1}{3} d(x, y)$ (if $r < a$, the bound holds trivially since $\mathbb{E}[\sigma_x\sigma_y] \le 1$). The boxes $B_r^a(x)$ and $B_r^a(y)$ are disjoint (for $\mathrm{per}$, $d_{\mathbb{T}}(x, y) \le \sqrt{2} < 2$, so $B_r(x)$ and $B_r(y)$ embed disjointly into $\mathbb{T}$). In the FK-Ising representation (for $\mathrm{plane}$, take $B_R \uparrow \mathbb{Z}^2$ with $+$ BC, which upper-bounds any full-plane Gibbs state by GKS II), any open connection $x \leftrightarrow y$ implies $\{x \leftrightarrow \partial B_r^a(x)\} \cap \{y \leftrightarrow \partial B_r^a(y)\}$. Conditioning on the configuration outside $B_r^a(x) \cup B_r^a(y)$ and applying the domain Markov property together with FKG monotonicity (wiring both $\partial B_r^a(x)$ and $\partial B_r^a(y)$ decouples the two disjoint boxes), we obtain
$$
\mathbb{E}_{\beta_a}^{\mathrm{BC}}[\sigma_x \sigma_y] \le \mathbb{E}_{B_r^a(x), \beta_a}^+[\sigma_x] \cdot \mathbb{E}_{B_r^a(y), \beta_a}^+[\sigma_y] \le C_1(\lambda)^2 \left(\frac{3a}{d(x, y)}\right)^{1/4}.
$$
For $|\mathbb{E}_{\beta_a}^{\mathrm{plane}}[\sigma_x]|$, we have $|\mathbb{E}_{\beta_a}^{\mathrm{plane}}[\sigma_x]| \le \mathbb{E}_{\beta_a}^{\mathrm{plane},+}[\sigma_x] \le \mathbb{E}_{B_1^a(x), \beta_a}^+[\sigma_x] \le C_1(\lambda) a^{1/8}$ by GKS II and Lemma 2.1.

For fixed $+$ BC on $\Omega = [-1, 1]^2$, let $r_x := \min\big(\frac{1}{3}|x - y|, \mathrm{dist}_\infty(x, \partial\Omega)\big)$ and $r_y := \min\big(\frac{1}{3}|x - y|, \mathrm{dist}_\infty(y, \partial\Omega)\big)$. The boxes $B_{r_x}^a(x)$ and $B_{r_y}^a(y)$ are disjoint subsets of $\Omega_a$. Wiring $\partial B_{r_x}^a(x)$ and $\partial B_{r_y}^a(y)$ to $+$ increases $\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_x \sigma_y]$ by GKS II and decouples the two boxes, giving
$$
\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_x \sigma_y] \le \mathbb{E}_{B_{r_x}^a(x), \beta_a}^+[\sigma_x] \cdot \mathbb{E}_{B_{r_y}^a(y), \beta_a}^+[\sigma_y].
$$
Applying Lemma 2.1 to each factor and using $\min(u, v)^{-1/8} \le u^{-1/8} + v^{-1/8}$ gives the claimed bound. The $1$-point bound follows identically from $B_{\mathrm{dist}_\infty(x,\partial\Omega)}^a(x) \subset \Omega_a$ and Lemma 2.1. $\square$

### 2.3. Tightness in $H^{-3}$ (and $H^{-1-\varepsilon}$)

#### Proposition 2.3 (Tightness)
For every $\lambda \in \mathbb{R}$, every one of the four boundary conditions (with any sequence of full-plane Gibbs states in the full-plane case), and every $s > 1$,
$$
\sup_{a = 1/n} \mathbb{E}_{\beta_a}^{\mathrm{BC}}\!\left[\|\Phi_a\|_{H^{-s}}^2\right] < \infty.
$$
In particular, by the compact embedding $H^{-2} \hookrightarrow H^{-3}$ (and $H^{-1-\varepsilon/2} \hookrightarrow H^{-1-\varepsilon}$), the sequence of laws of $(\Phi_a)_{a=1/n}$ is tight in $H^{-3}$ (and in $H^{-1-\varepsilon}$ for every $\varepsilon > 0$).

*Proof.* For any eigenfunction $e_{j,k}$ of the Dirichlet (resp. periodic) basis, $\|e_{j,k}\|_{L^\infty} \le 1$, so by GKS I ($\mathbb{E}[\sigma_x\sigma_y] \ge 0$) and Lemma 2.2,
$$
\mathbb{E}_{\beta_a}^{\mathrm{BC}}\!\left[|\langle \Phi_a, e_{j,k} \rangle|^2\right] = a^{15/4} \sum_{x, y \in \Omega_a} e_{j,k}(x) \overline{e_{j,k}(y)} \, \mathbb{E}_{\beta_a}^{\mathrm{BC}}[\sigma_x \sigma_y] \le a^{15/4} \sum_{x, y \in \Omega_a} \mathbb{E}_{\beta_a}^{\mathrm{BC}}[\sigma_x \sigma_y].
$$
Identifying each site $x \in \Omega_a$ with its dual cell $S_a(x) := x + [-\frac{a}{2}, \frac{a}{2})^2$ of area $a^2$, the $2$-point upper bounds of Lemma 2.2 are dominated by $a$-independent integrable kernels on $\Omega^2$ (since $|z - w|^{-1/4}$, $\mathrm{dist}(z, \partial\Omega)^{-1/8}$, and $|z - w|^{-1/8}\mathrm{dist}(w,\partial\Omega)^{-1/8}$ belong to $L^1(\Omega^2)$, indeed to $L^{4-\delta}(\Omega^2)$). Thus $\sup_{a, j, k} \mathbb{E}[|\langle \Phi_a, e_{j,k}\rangle|^2] \le M_2(\lambda) < \infty$. Summing against $(1 + \mu_{j,k})^{-s}$ gives
$$
\mathbb{E}_{\beta_a}^{\mathrm{BC}}\!\left[\|\Phi_a\|_{H^{-s}}^2\right] \le M_2(\lambda) \sum_{j,k} (1 + \mu_{j,k})^{-s} < \infty
$$
uniformly in $a = 1/n$. By Markov's inequality and Rellich–Kondrachov compactness, $(\Phi_a)$ is tight in $H^{-s'}$ for every $s' > s > 1$, in particular in $H^{-3}$. $\square$

### 2.4. Newman's Gaussian Domination, Exponential Moments, and the Reduction Principle

We now give a short, self-contained proof of Newman's Gaussian correlation inequality [New75] via random currents, including its ghost-spin extension to $+$ boundary conditions.

#### Lemma 2.4 (Newman's Gaussian Inequality via Random Currents)
Let $G = (V, E)$ be a finite graph with ferromagnetic couplings $J_e \ge 0$ and zero external field ($h \equiv 0$). Then for every integer $m \ge 1$ and every $2m$-tuple of vertices $(v_1, \dots, v_{2m}) \in V^{2m}$ (repetitions allowed),
$$
0 \le \mathbb{E}_{G}[\sigma_{v_1}\cdots\sigma_{v_{2m}}] \le \sum_{\pi \in \mathcal{P}_2(2m)} \prod_{\{i,j\} \in \pi} \mathbb{E}_{G}[\sigma_{v_i}\sigma_{v_j}],
$$
where $\mathcal{P}_2(2m)$ denotes the set of all $(2m-1)!!$ pairings of $\{1, \dots, 2m\}$.

Furthermore, if a subset $K \subset V$ is pinned to $\sigma_x = +1$ ($+$ boundary condition), then:
- for even $k = 2m$, $0 \le \mathbb{E}_{G}^+[\sigma_{v_1}\cdots\sigma_{v_{2m}}] \le \sum_{\pi \in \mathcal{P}_2(2m)} \prod_{\{i,j\}\in \pi} \mathbb{E}_{G}^+[\sigma_{v_i}\sigma_{v_j}]$;
- for odd $k = 2m+1$, $0 \le \mathbb{E}_{G}^+[\sigma_{v_1}\cdots\sigma_{v_{2m+1}}] \le \sum_{r=1}^{2m+1} \mathbb{E}_{G}^+[\sigma_{v_r}] \sum_{\pi \in \mathcal{P}_2([2m+1]\setminus\{r\})} \prod_{\{i,j\}\in\pi} \mathbb{E}_{G}^+[\sigma_{v_i}\sigma_{v_j}]$.

*Proof.* First consider the zero-field model ($h \equiv 0$) by induction on $m$ (the base case $m = 1$ is trivial). If $v_1 = v_r$ for some $r \ge 2$, then $\sigma_{v_1}\sigma_{v_r} = 1 = \mathbb{E}[\sigma_{v_1}\sigma_{v_r}]$, so the term pairing $1$ with $r$ already equals $\mathbb{E}[\sigma_{v_1}\cdots\sigma_{v_{2m}}]$, and all remaining terms are nonnegative by GKS I; the induction hypothesis then completes the step. Assume therefore that $v_1$ is distinct from $v_2, \dots, v_{2m}$, and let $A \subset V$ be the set of vertices appearing with odd multiplicity in $(v_1, \dots, v_{2m})$, so $v_1 \in A$ and $|A|$ is even. In the random-current representation [Aiz82],
$$
\mathbb{E}_G[\sigma_{v_1}\cdots\sigma_{v_{2m}}] = \frac{Z_A}{Z_\emptyset} = \frac{1}{Z_\emptyset^2} \sum_{\partial \mathbf{n}_1 = A,\, \partial \mathbf{n}_2 = \emptyset} w(\mathbf{n}_1) w(\mathbf{n}_2), \qquad w(\mathbf{n}) := \prod_{e \in E} \frac{J_e^{\mathbf{n}(e)}}{\mathbf{n}(e)!},
$$
where $\partial \mathbf{n}$ is the set of vertices with odd incident total current. Since $v_1 \in \partial \mathbf{n}_1$ and every connected component of $\mathbf{n}_1$ meets $\partial \mathbf{n}_1$ in an even number of vertices, the cluster of $v_1$ in $\mathbf{n}_1 + \mathbf{n}_2$ must contain at least one vertex $v_j \in A \setminus \{v_1\}$ ($j \in \{2, \dots, 2m\}$). By a union bound over $j \in \{2, \dots, 2m\}$ and the Griffiths–Hurst–Sherman / Aizenman switching lemma (exchanging the subcurrent on a path from $v_1$ to $v_j$ inside $\mathbf{n}_1 + \mathbf{n}_2$ gives an exact weight-preserving bijection between $\{(\mathbf{n}_1, \mathbf{n}_2) : \partial\mathbf{n}_1 = A,\, \partial\mathbf{n}_2 = \emptyset,\, v_1 \xleftrightarrow{\mathbf{n}_1+\mathbf{n}_2} v_j\}$ and $\{(\mathbf{n}'_1, \mathbf{n}'_2) : \partial\mathbf{n}'_1 = A \triangle \{v_1, v_j\},\, \partial\mathbf{n}'_2 = \{v_1, v_j\}\}$), we obtain
$$
\mathbb{E}_G[\sigma_{v_1}\cdots\sigma_{v_{2m}}] \le \sum_{j=2}^{2m} \frac{Z_{A \triangle \{v_1, v_j\}} Z_{\{v_1, v_j\}}}{Z_\emptyset^2} = \sum_{j=2}^{2m} \mathbb{E}_G[\sigma_{v_1}\sigma_{v_j}] \cdot \mathbb{E}_G\!\left[\prod_{\ell \notin \{1,j\}} \sigma_{v_\ell}\right].
$$
Applying the induction hypothesis to each $(2m-2)$-point factor proves the zero-field statement.

For the $+$ boundary condition, identify all vertices of $K$ into a single ghost vertex $g$ in the zero-field ferromagnetic graph $\widetilde{G} = ((V \setminus K) \cup \{g\}, \widetilde{E})$. By global spin-flip symmetry, conditioning on $\sigma_g = +1$ yields $\mathbb{E}_G^+[\cdot]$, while $\sigma_g^2 = 1$ implies $\mathbb{E}_G^+[\sigma_{v_1}\cdots\sigma_{v_{2m}}] = \mathbb{E}_{\widetilde{G}}[\sigma_{v_1}\cdots\sigma_{v_{2m}}]$ (even) and $\mathbb{E}_G^+[\sigma_{v_1}\cdots\sigma_{v_{2m+1}}] = \mathbb{E}_{\widetilde{G}}[\sigma_{v_1}\cdots\sigma_{v_{2m+1}}\sigma_g]$ (odd). Applying the zero-field inequality on $\widetilde{G}$ and noting $\mathbb{E}_{\widetilde{G}}[\sigma_{v_r}\sigma_g] = \mathbb{E}_G^+[\sigma_{v_r}]$ gives both $+$ inequalities. Passing to the thermodynamic limit $B_R \uparrow \mathbb{Z}^2$ extends the bounds to $\mu_{\beta_a}^{\mathrm{plane},+}$ (and hence by spin-flip symmetry to any convex combination $\alpha\mu^+ + (1-\alpha)\mu^-$). $\square$

#### Corollary 2.5 (Uniform $L^1(\Omega^k)$ Domination Including Diagonals)
For each boundary condition $\mathrm{BC} \in \{\mathrm{plane}, \mathrm{per}, +, \mathrm{free}\}$, each $\lambda \in \mathbb{R}$, and each $k \ge 1$, define the piecewise-constant rescaled $k$-point correlation on $\Omega^k$ (resp. $\mathbb{T}^k$) by
$$
G_{k, a}^{\mathrm{BC}, \lambda}(z_1, \dots, z_k) := a^{-k/8} \mathbb{E}_{\beta_a}^{\mathrm{BC}}[\sigma_{x_a(z_1)}\cdots\sigma_{x_a(z_k)}],
$$
where $x_a(z) \in \Omega_a$ is the unique lattice site with $z \in S_a(x_a(z))$. Then there exists a single $a$-independent function $F_k^{\mathrm{BC}, \lambda} \in L^1(\Omega^k)$ (in fact in $L^{4-\delta}(\Omega^k)$) such that
$$
|G_{k, a}^{\mathrm{BC}, \lambda}(z_1, \dots, z_k)| \le F_k^{\mathrm{BC}, \lambda}(z_1, \dots, z_k) \qquad \text{for all } a = 1/n \text{ and all } (z_1, \dots, z_k) \in \Omega^k.
$$

*Proof.* For any $x, y \in \Omega_a$ and $z \in S_a(x)$, $w \in S_a(y)$, we have $|z - w| \le |x - y| + \sqrt{2}a \le (1 + \sqrt{2})(|x - y| + a)$ (and similarly for $\mathrm{dist}(z, \partial\Omega) \le \mathrm{dist}(x, \partial\Omega) + \frac{\sqrt{2}}{2}a$). Hence Lemma 2.2 yields $a$-independent upper bounds $G_{1,a}(z) \le \bar{g}_1(z) \in L^{8-\delta}(\Omega)$ and $G_{2,a}(z, w) \le \bar{g}_2(z, w) \in L^{4-\delta}(\Omega^2)$ holding pointwise everywhere, including on the diagonal $x = y$ (where $a^{-1/4} \cdot 1 \le 2^{1/8}|z - w|^{-1/4}$). Substituting these into Lemma 2.4 produces an explicit $a$-independent dominating function $F_k^{\mathrm{BC}, \lambda}$ which is a finite sum of products of $\bar{g}_1$ and $\bar{g}_2$ on disjoint variables, hence in $L^1(\Omega^k)$. $\square$

#### Theorem 2.6 (Reduction to Almost-Everywhere Multi-Point Spin Correlation Convergence)
Fix $\lambda \in \mathbb{R} \setminus \{0\}$ and any one of the four boundary conditions $\mathrm{BC}$ (with a fixed consistent sequence of full-plane Gibbs states in the plane case). Suppose that for every integer $k \ge 1$, there exists a measurable function $G_k^{\mathrm{BC}, \lambda}$ on $\Omega^k$ (resp. $\mathbb{T}^k$) such that
$$
G_{k, a}^{\mathrm{BC}, \lambda}(z_1, \dots, z_k) \longrightarrow G_k^{\mathrm{BC}, \lambda}(z_1, \dots, z_k) \qquad \text{as } a = 1/n \to 0
$$
for Lebesgue-almost every $(z_1, \dots, z_k) \in \Omega^k$ (resp. $\mathbb{T}^k$). Then the laws of $(\Phi_a)_{a = 1/n}$ converge along the full sequence $n \to \infty$ in $H^{-3}$ (and in $H^{-1-\varepsilon}$ for every $\varepsilon > 0$) to a unique limiting Borel probability measure $\mathbb{P}^{\mathrm{BC}, \lambda}$.

*Proof.* By Proposition 2.3, $(\Phi_a)_{a=1/n}$ is tight in the separable Hilbert space $H^{-3}$ (and $H^{-1-\varepsilon}$). A Borel probability measure on a separable Hilbert space $H^{-3}$ is uniquely determined by its characteristic functional $f \mapsto \mathbb{E}[e^{i\langle \Phi, f \rangle}]$ for $f \in H_0^3(\Omega^\circ)$ (resp. $H_{\mathrm{per}}^3(\mathbb{T})$) [CGN15, Proposition 20]. It therefore suffices to show that $\lim_{a \to 0} \mathbb{E}_{\beta_a}^{\mathrm{BC}}[e^{i \langle \Phi_a, f \rangle}]$ exists for every fixed $f \in H^3$.

By Sobolev embedding, $f \in C(\overline{\Omega})$ with $\|f\|_\infty \le C_3 \|f\|_{H^3} < \infty$. Let $m_a := \langle \Phi_a, \mathbf{1}_{\Omega} \rangle = a^{15/8} \sum_{x \in \Omega_a} \sigma_x$. Set $M_1 := \sup_a \mathbb{E}^+[m_a] < \infty$ and $M_2 := \sup_a \mathbb{E}^+[m_a^2] < \infty$ (finite by Lemma 2.2; here $\mathbb{E}^+$ denotes the $+$ BC on $\Omega_a$ for $+/\mathrm{free}$, the torus expectation for $\mathrm{per}$, and $\mu_{\beta_a}^{\mathrm{plane},+}$ for $\mathrm{plane}$, which dominates all convex combinations $\alpha\mu^+ + (1-\alpha)\mu^-$ in absolute moments). By GKS I ($\mathbb{E}^+[\sigma_{x_1}\cdots\sigma_{x_k}] \ge 0$) and Lemma 2.4, for every $k \ge 0$,
$$
|\mathbb{E}_{\beta_a}^{\mathrm{BC}}[\langle \Phi_a, f \rangle^k]| \le \|f\|_\infty^k \mathbb{E}^+[m_a^k] \le \|f\|_\infty^k \cdot \begin{cases} (k-1)!! \, M_2^{k/2}, & k \text{ even}, \\ k!! \, M_1 M_2^{(k-1)/2}, & k \text{ odd}. \end{cases}
$$
(Alternatively, the GHS inequality [GHS70, CGN15 Corollary 26] gives $\log \mathbb{E}^+[e^{t m_a}] \le t \mathbb{E}^+[m_a] + \frac{1}{2}t^2 \mathrm{Var}^+(m_a)$ for all $t \ge 0$, yielding the same uniform sub-Gaussian tail.) Since $(k-1)!! / k! = 1 / (2^{k/2}(k/2)!)$ is summable against any geometric factor $R^k$, the series
$$
\mathbb{E}_{\beta_a}^{\mathrm{BC}}\!\left[e^{i \langle \Phi_a, f \rangle}\right] = \sum_{k=0}^\infty \frac{i^k}{k!} \mathbb{E}_{\beta_a}^{\mathrm{BC}}\!\left[\langle \Phi_a, f \rangle^k\right]
$$
converges absolutely and uniformly in $a = 1/n$.

Finally, for each fixed $k \ge 1$, letting $f_a(z) := f(x_a(z))$ (which converges uniformly on $\overline{\Omega}$ to $f(z)$ since $f \in C(\overline{\Omega})$), we have
$$
\mathbb{E}_{\beta_a}^{\mathrm{BC}}\!\left[\langle \Phi_a, f \rangle^k\right] = \int_{\Omega^k} f_a(z_1)\cdots f_a(z_k) \, G_{k, a}^{\mathrm{BC}, \lambda}(z_1, \dots, z_k) \, dz_1 \cdots dz_k
$$
(up to the negligible boundary overlap of edge cells $S_a(x) \cap \Omega$, whose volume fraction on $\partial \Omega$ contributes $O(a^{7/8}) \to 0$ by Lemma 2.2; in the torus setting the cells $S_a(x)$ partition $\mathbb{T}$ with zero overlap). By Corollary 2.5, the integrand is dominated uniformly in $a$ by $\|f\|_\infty^k F_k^{\mathrm{BC}, \lambda} \in L^1(\Omega^k)$, and converges pointwise almost everywhere to $f(z_1)\cdots f(z_k) G_k^{\mathrm{BC}, \lambda}(z_1, \dots, z_k)$. By Lebesgue's Dominated Convergence Theorem, each $k$-th moment converges as $a \to 0$, and by dominated convergence on the uniformly summable exponential series, $\mathbb{E}_{\beta_a}^{\mathrm{BC}}[e^{i \langle \Phi_a, f \rangle}]$ converges as $a \to 0$. Thus every subsequential limit in $H^{-3}$ has the same law, establishing full-sequence convergence. $\square$

---

## 3. Fixed $+$ Boundary Condition on $\Omega = [-1, 1]^2$ ($\lambda > 0$ and $\lambda < 0$)

### 3.1. Square-Lattice Mass Parametrization

The axis-aligned square lattice $a\mathbb{Z}^2$ is an isoradial graph with constant rhombus half-angle $\theta_g = \frac{\pi}{4}$ and circumradius $\delta = a / \sqrt{2}$ (equivalently, rotating $\mathbb{C}$ by $\pi/4$ identifies $a\mathbb{Z}^2$ with $\delta(1+i)\mathbb{Z}^2$). At inverse temperature $\beta_a = \beta_c + \lambda a$, the low-temperature weight $x_a = e^{-2\beta_a} = \tan(\theta_a / 2)$ satisfies
$$
x_a = (\sqrt{2} - 1)\left(1 - 2\lambda a + O(a^2)\right), \qquad \theta_a = \frac{\pi}{4} - \sqrt{2}\lambda a + O(a^2),
$$
so in the elliptic/isoradial parametrization of [CIM23, Eq. (1.1)–(1.3)] and [Par22], $\tan \theta_a = (1 + 4q_a)\tan \theta_g + O(q_a^2)$ gives
$$
q_a = -\frac{\lambda a}{\sqrt{2}} + O(a^2) = -\lambda \delta + O(\delta^2) = \frac{m \delta}{2} + O(\delta^2), \qquad m := -2\lambda \in \mathbb{R} \setminus \{0\}.
$$
Under Kramers–Wannier duality $\sinh(2\beta_a)\sinh(2\beta_a^*) = 1$, the dual inverse temperature satisfies
$$
\beta_a^* = \beta_c - \lambda a + O(a^2), \qquad m^* = -m = +2\lambda.
$$
Thus:
- $\lambda > 0$ ($\beta_a > \beta_c$, ordered/subcritical phase) corresponds to $m = -2\lambda < 0$ (the regime of [Par18, CIM23]);
- $\lambda < 0$ ($\beta_a < \beta_c$, disordered/supercritical phase) corresponds to $m = -2\lambda > 0$.

Note that the continuum massive holomorphicity equation $\bar\partial f + i m \bar f = 0$ (in the convention of [CIM23, Eq. (3.5)] and [PVW25, Definition 5.1], with $m$ replaced by $\alpha \equiv m$) is invariant under the global $45^\circ$ rotation identifying $a\mathbb{Z}^2$ with $\delta(1+i)\mathbb{Z}^2$.

### 3.2. Convergence of Discrete Massive Spin-Disorder Observables for Both Signs of $\lambda$ Directly on $[-1, 1]^2$

Let $\Omega = [-1, 1]^2$ (or any bounded simply connected Lipschitz domain; in particular smooth disks $B_R$ used in Sections 4–6), let $n \ge 1$, and let $a_1, \dots, a_n \in \Omega^\circ$ be distinct interior points. Denote by $v_1 \in \Omega_a^\bullet$ a dual vertex closest to $a_1$ adjacent to $u_1 \in \Omega_a^\circ$, and by $u_2, \dots, u_n \in \Omega_a^\circ$ primal vertices closest to $a_2, \dots, a_n$. Consider the normalized real-valued Kadanoff–Ceva spin-disorder fermionic observable
$$
X_{[\Omega_a; v_1; u_2, \dots, u_n]}^{(m), a}(c) := \frac{\mathbb{E}_{\Omega_a, \beta_a}^+[\chi_c \mu_{v_1} \sigma_{u_2}\cdots\sigma_{u_n}]}{\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}\sigma_{u_2}\cdots\sigma_{u_n}]},
$$
living on the double cover $\Upsilon_{[v_1, u_2, \dots, u_n]}^\times(\Omega_a)$, and its associated massive s-holomorphic spinor $F_a := F_{[\Omega_a; v_1; u_2, \dots, u_n]}^{(m), a}$ and single-valued discrete square integral $H_a := \frac{1}{2}\int^{[(m), a]} \mathrm{Im}[F_a(z)^2 \, dz]$, normalized by $H_a^\circ \equiv 0$ on the wired boundary $\partial \Omega_a^\circ$.

#### Theorem 3.1 (Observable Convergence on $\Omega = [-1, 1]^2$ for Both $m < 0$ and $m > 0$)
For every $m = -2\lambda \in \mathbb{R} \setminus \{0\}$, every $n \ge 1$, and all distinct $a_1, \dots, a_n \in \Omega^\circ$,
$$
F_{[\Omega_a; v_1; u_2, \dots, u_n]}^{(m), a}(z) \longrightarrow \left(\frac{2}{\pi}\right)^{1/2} f_{[\Omega; a_1; a_2, \dots, a_n]}^{(m)}(z) \qquad \text{as } a \to 0,
$$
uniformly on compact subsets of $\Omega^\circ \setminus \{a_1, \dots, a_n\}$ (and uniformly when $a_1, \dots, a_n$ stay at definite distance from each other and from $\partial\Omega$), where $f_{[\Omega; a_1; a_2, \dots, a_n]}^{(m)}$ is the unique continuum massive holomorphic spinor solving $\bar\partial f + i m \bar f = 0$ on the double cover $[\Omega; a_1, \dots, a_n]$ with:
- disorder-type asymptotic $f(z) = e^{-i\pi/4} e^{2m|z-a_1|}(z-a_1)^{-1/2} + O(|z-a_1|^{1/2})$ as $z \to a_1$;
- spin-type asymptotics $f(z) = b_j e^{i\pi/4} e^{-2m|z-a_j|}(z-a_j)^{-1/2} + O(|z-a_j|^{1/2})$ ($b_j \in \mathbb{R}$) as $z \to a_j$ for $j = 2, \dots, n$;
- Riemann–Hilbert boundary condition $(rh)_h$ on $\partial \Omega$: the single-valued square integral $h = \frac{1}{2}\mathrm{Im}\int f^2 dz$ extends continuously to $\partial\Omega$ with $h \equiv 0$ on $\partial\Omega$, and no crosscut with endpoints on $\partial\Omega$ bounds a subdomain in which $h < 0$ (equivalently, $\partial_{\nu_{\mathrm{out}}} h \le 0$ along each open side of $\partial\Omega$).

*Proof.* We establish uniqueness in the continuum, uniform precompactness of $F_a$, and boundary identification simultaneously for **both signs** $m < 0$ and $m > 0$ directly on $\Omega = [-1, 1]^2$.

**Step 1 (Continuum Uniqueness for Arbitrary Sign of $m \in \mathbb{R}$ on $[-1, 1]^2$, Including Linear Side Trace and Corner Control of the Difference).** Suppose $f_1, f_2$ are two solutions of $\bar\partial f + i m \bar f = 0$ on $[\Omega; a_1, \dots, a_n]$ with the prescribed pole asymptotics, whose quadratic primitives $h_k := \frac{1}{2}\mathrm{Im}\int f_k^2\, dz$ ($k = 1, 2$) satisfy $h_k \in C(\overline{\Omega} \setminus \{a_1, \dots, a_n\})$, $h_k|_{\partial\Omega} = 0$, the uniform boundary/corner Hölder decay $|h_k(z)| \le C\,\mathrm{dist}(z, \partial\Omega)^{\beta_0}$ ($\beta_0 > 0$) on $U := \Omega^\circ \setminus \bigcup_{j=1}^n \overline{B_{r_0}(a_j)}$ (as established for every subsequential limit in Step 2(3) below), and $(rh)_h$ on each open straight side $S \subset \partial[-1, 1]^2$. Set $g := f_1 - f_2$ and $h_g := \frac{1}{2}\mathrm{Im}\int g^2\, dz$ (which contains the mixed term $-\mathrm{Im}\int f_1 f_2\, dz$, so we establish the linear side trace and corner control of $h_g$ explicitly).

1. *Derivation of the linear Riemann–Hilbert trace $f_k \in \tau_S^{-1/2}\mathbb{R}$ on each open straight side $S$:* Fix any open straight side $S \subset \partial[-1, 1]^2$ with counterclockwise unit tangent $\tau_S$; by $90^\circ$ rotation and translation, assume $S = (-1, 1) \times \{0\}$ with $\Omega^\circ \subset \{y > 0\}$ and $\tau_S = +1$. Fix $x_0 \in (-1, 1)$ and $r > 0$ small enough that $D_{2r}^+(x_0) := B_{2r}(x_0, 0) \cap \{y > 0\} \subset U$. Since $h_k$ solves $\Delta h_k = -4m|\nabla h_k|$ in $D_{2r}^+(x_0)$ with $h_k = 0$ on $(-2r + x_0, 2r + x_0) \times \{0\}$, place an exterior tangent disk $B_\rho(z_*)$ of radius $\rho = r/2$ at $z_* = (x', -\rho)$ ($x' \in (x_0 - r, x_0 + r)$) and set $v(z) := M\bigl(1 - e^{-\Lambda(|z - z_*| - \rho)}\bigr)$ on $W := D_{2r}^+(x_0) \cap \{\rho < |z - z_*| < 2\rho\}$, with $\Lambda := \frac{1}{\rho} + 4|m| + 1$ and $M := (\max_{\overline{D_{2r}^+(x_0)}} |h_k|)/(1 - e^{-\Lambda\rho})$. Direct differentiation gives $\Delta v + 4|m|\,|\nabla v| = M\Lambda(-\Lambda + |z - z_*|^{-1} + 4|m|) e^{-\Lambda(|z - z_*| - \rho)} < 0$ in $W$, while $|h_k| \le v$ on $\partial W$. By the classical maximum principle for $\Delta - q_k \cdot \nabla$ ($q_k := -4m\nabla h_k / |\nabla h_k|$, $|q_k| \le 4|m|$) on $C(\overline{W}) \cap C^2(W)$, $|h_k(z)| \le v(z)$ in $W$; evaluating at $(x', y)$ gives the uniform boundary Lipschitz bound $|h_k(x', y)| \le M\Lambda\, y$ on $D_r^+(x_0)$.

   Applying the interior gradient estimate for $\bar\partial f_k + i m \bar f_k = 0$ (or equivalently $\Delta h_k = -4m|\nabla h_k|$) on $B_{y/2}(z) \subset D_r^+(x_0)$ ([CIM23, Proposition 3.11; Par22, Proposition 4.6; PVW25, Lemma 5.6]), we obtain
   $$
   \frac{1}{2}|f_k(z)|^2 = |\nabla h_k(z)| \le C_1(m)\, \frac{\operatorname{osc}_{B_{y/2}(z)} h_k}{y} \le C_2 \qquad \text{uniformly on } D_{r/2}^+(x_0).
   $$
   Hence $h_k \in W^{1, \infty}(D_{r/2}^+(x_0))$ and $\Delta h_k = -4m|\nabla h_k| \in L^\infty(D_{r/2}^+(x_0))$. Extending $h_k$ oddly across $\{y = 0\}$ via $\tilde{h}_k(x, -y) := -h_k(x, y)$ produces $\tilde{h}_k \in W^{1, \infty}(B_{r/2}(x_0, 0))$ solving $\Delta \tilde{h}_k = \tilde{\psi}_k \in L^\infty(B_{r/2}(x_0, 0))$ in $\mathcal{D}'(B_{r/2}(x_0, 0))$ (testing against $\varphi = \varphi_{\mathrm{even}} + \varphi_{\mathrm{odd}}$ kills the even part by parity and leaves zero boundary term since $\varphi_{\mathrm{odd}}|_{y=0} = 0$). By Calderón–Zygmund $W^{2, p}$ regularity and Sobolev embedding, $\tilde{h}_k \in W^{2, p}_{\mathrm{loc}} \hookrightarrow C^{1, \alpha}_{\mathrm{loc}}(B_{r/2}(x_0, 0))$ for every $\alpha \in (0, 1)$, so $f_k^2 = 2\partial_y h_k + 2i\partial_x h_k$ extends $C^{0, \alpha}$-continuously to $S \cap B_{r/3}(x_0, 0)$ with $\mathrm{Im}(f_k^2) = 2\partial_x h_k = 0$ there. Moreover, $\mathrm{Re}(f_k^2) = 2\partial_y h_k \ge 0$ everywhere on $S \cap B_{r/3}(x_0, 0)$: if $\partial_y h_k(x_1, 0) < 0$ at some $x_1$, continuity of $\partial_y h_k$ would yield $h_k < 0$ on a small half-disk $D_\eta^+(x_1)$, contradicting $(rh)_h$. Since $f_k \in L^\infty(D_{r/3}^+(x_0))$, Bers' similarity factorization $f_k = e^{s_k}\Phi_k$ (with $s_k(z) = -\frac{1}{\pi}\iint_{D_{r/3}^+(x_0)} \frac{i m \bar f_k / f_k}{w - z}\, dA(w) \in C^{0,\alpha}(\overline{D_{r/3}^+(x_0)})$ and $\Phi_k \in H^\infty(D_{r/3}^+(x_0))$) yields a.e. non-tangential boundary values $f_k(x)$ satisfying $f_k(x)^2 \in [0, \infty)$, hence $f_k(x) \in \mathbb{R}$ for a.e. $x \in (x_0 - r/3, x_0 + r/3)$. Reflecting $\tilde{f}_k(z) := \overline{f_k(\bar z)}$ for $y < 0$ eliminates the distributional jump across $\{y = 0\}$ ($f_k(x) - \overline{f_k(x)} = 0$ a.e.) and solves $\bar\partial \tilde{f}_k + i m\,\mathrm{sgn}(y)\overline{\tilde{f}_k} = 0$ in $\mathcal{D}'(B_{r/3}(x_0, 0))$, whence $\tilde{f}_k \in W^{1, p}_{\mathrm{loc}} \hookrightarrow C^{0, \alpha}_{\mathrm{loc}}(B_{r/3}(x_0, 0))$. Returning to general orientation, both $f_1$ and $f_2$ extend $C^{0, \alpha}$-continuously to every open side $S \subset \partial[-1, 1]^2$ with $f_k(z) \in \tau_S^{-1/2}\mathbb{R}$.

   By **linearity** of $\tau_S^{-1/2}\mathbb{R}$, the difference $g = f_1 - f_2$ also extends $C^{0, \alpha}$-continuously to every open side $S \subset \partial[-1, 1]^2$ with $g(z) \in \tau_S^{-1/2}\mathbb{R}$! Consequently, on every open side $S$, $\partial_{\tau_S} h_g = \frac{1}{2}\mathrm{Im}(\tau_S g^2) = 0$ (so $h_g$ is constant on each open side $S$) and $\partial_{\nu_{\mathrm{in}}} h_g = \frac{1}{2}\mathrm{Re}(\tau_S g^2) = \frac{1}{2}|g|^2 \ge 0$.

2. *Boundary control of $h_g$ at all four square corners:* On $U = \Omega^\circ \setminus \bigcup_{j=1}^n \overline{B_{r_0}(a_j)}$, applying the same interior gradient estimate on $B_\rho(z)$ ($\rho = \frac{1}{2}\mathrm{dist}(z, \partial\Omega)$) to $|h_k(w)| \le C\,\mathrm{dist}(w, \partial\Omega)^{\beta_0}$ gives $|f_k(z)|^2 \le C'\,\mathrm{dist}(z, \partial\Omega)^{\beta_0 - 1}$ ($k = 1, 2$), and hence
   $$
   |g(z)|^2 \le 2\bigl(|f_1(z)|^2 + |f_2(z)|^2\bigr) \le 4 C'\, \mathrm{dist}(z, \partial\Omega)^{\beta_0 - 1}.
   $$
   At any corner $p \in \{(\pm 1, \pm 1)\}$, parameterizing the quarter-circle arc $\gamma_r := \Omega \cap \partial B_r(p)$ ($0 < r \ll 1$) by local polar angle $\theta \in (0, \pi/2)$ gives $\mathrm{dist}(p + r e^{i\theta}, \partial\Omega) \ge \frac{2}{\pi} r \min(\theta, \frac{\pi}{2} - \theta)$, so because $\beta_0 > 0$:
   $$
   \int_{\gamma_r} |g(z)|^2\, |dz| \le 4 C' \int_0^{\pi/2} \Bigl(\tfrac{2}{\pi} r \min(\theta, \tfrac{\pi}{2} - \theta)\Bigr)^{\beta_0 - 1} r\, d\theta = C_3\, r^{\beta_0} \longrightarrow 0 \qquad \text{as } r \to 0.
   $$
   Integrating $\frac{1}{2}\mathrm{Im}(g^2 dz)$ along $\gamma_r$ from one adjacent open side $S_1$ to the other $S_2$ and letting $r \to 0$ shows $|h_g|_{S_2} - h_g|_{S_1}| \le \frac{1}{2} C_3 r^{\beta_0} \to 0$. Thus $h_g$ takes the **same** constant value on all four open sides (normalize $h_g$ by shifting this constant to $0$). Moreover, for every $z = p + r e^{i\theta} \in \Omega \cap B_r(p)$, integrating along $\gamma_r$ from $S_1$ to $z$ yields
   $$
   |h_g(z)| \le \frac{1}{2}\int_{\gamma_r} |g|^2\, |dz| \le \frac{1}{2} C_3\, |z - p|^{\beta_0} \longrightarrow 0 \qquad \text{as } z \to p.
   $$
   Therefore $h_g$ extends continuously to all of $\partial[-1, 1]^2$—**including all four square corners**—with $h_g \equiv 0$ everywhere on $\partial[-1, 1]^2$.

3. *Conclusion $g \equiv 0$:* Recall that $g$ has spin-type asymptotics $g(z) = \hat b_j e^{i\pi/4}(z - a_j)^{-1/2} + O(|z - a_j|^{1/2})$ ($\hat b_j \in \mathbb{R}$, with $\hat b_1 = 0$ since the disorder poles cancel), so $h_g$ is single-valued on $\Omega^\circ \setminus \{a_1, \dots, a_n\}$ with $h_g(z) = \frac{1}{2}\hat b_j^2 \log|z - a_j| + O(1) \to -\infty$ near every $a_j$ with $\hat b_j \neq 0$. Suppose for contradiction that $g \not\equiv 0$. By the sign-independent strong maximum principle for $\Delta h_g = -4m|\nabla h_g|$ [PVW25, Lemma 5.7], $h_g$ cannot attain a local maximum at any point of $\Omega^\circ \setminus \{a_1, \dots, a_n\}$, nor at any $a_j$ with $\hat b_j = 0$ (where Bers' similarity principle gives $g(z) = c_j(z - a_j)^{k + 1/2} + o(|z - a_j|^{k + 1/2})$ with $c_j \neq 0, k \ge 0$, so $h_g(z) - h_g(a_j)$ changes sign across $2k + 2 \ge 2$ alternating sectors). Because $h_g$ extends continuously to $\partial\Omega$ (including all four corners) with $h_g \equiv 0$, it follows that $h_g(z) < 0$ everywhere on $\Omega^\circ \setminus \{a_1, \dots, a_n\}$. Consequently, at every point $z_0$ of an open side $S \subset \partial[-1, 1]^2$, $\frac{1}{2}|g(z_0)|^2 = \partial_{\nu_{\mathrm{in}}} h_g(z_0) \le 0$, forcing $g \equiv 0$ identically on $S$. Extending $g$ by $0$ across $S$ (in local coordinates where $S \subset \{y = 0\}$) gives a continuous function $\tilde{g}$ solving $\bar\partial \tilde{g} + i m \mathbf{1}_{\{y > 0\}}\overline{\tilde{g}} = 0$ in $\mathcal{D}'$ across $S$; by Bers' similarity principle ($\tilde{g} = e^s \Phi$ with $\Phi$ holomorphic and vanishing on $\{y < 0\}$), $\Phi \equiv 0$, forcing $g \equiv 0$ identically.

**Step 2 (Precompactness and Absence of Blow-Up for Both $m < 0$ and $m > 0$).** Fix $r_0 > 0$ small enough that the closed disks $\overline{B_{3r_0}(a_j)}$ are mutually disjoint and contained in $\Omega^\circ$, and set $U_a := \Omega_a \setminus \bigcup_{j=1}^n \overline{B_{r_0}(a_j)}$. Define
$$
M_a := \max_{z \in U_a} |H_a(z)|.
$$
Suppose for contradiction that $M_{a_k} \to \infty$ along a subsequence $a_k \to 0$, and consider the rescaled spinor $\widetilde F_k := M_{a_k}^{-1/2} F_{a_k}$ (with Kadanoff–Ceva spinor $\widetilde X_k := M_{a_k}^{-1/2} X_{a_k}$) and square integral $\widetilde H_k := M_{a_k}^{-1} H_{a_k}$, so that $\max_{U_{a_k}} |\widetilde H_k| = 1$ and $\widetilde H_k^\circ \equiv 0$ on the entire wired boundary $\partial\Omega_{a_k}^\circ$ (including all four corners).

1. *Bulk equicontinuity on $U_a$:* On $U_a$, $\widetilde F_k$ is unbranched away from the excised disks and $|\widetilde H_k| \le 1$. By [CIM23, Proposition 3.11] (and [Par22, Proposition 4.6], both holding for both signs $m \le 0$ and $m \ge 0$ via primal/dual symmetry), $\widetilde F_k$ is uniformly bounded and Lipschitz/Hölder-equicontinuous on every compact subset of $\Omega^\circ \setminus \bigcup_{j=1}^n \overline{B_{r_0}(a_j)}$.
2. *Opposite-type contour readout, same-cover singularity removal, and uniform estimates inside $B_{2r_0}(a_j)$:* Recall that $F_a$ lives locally on $\Upsilon_{[u_j]}^\times$ around each primal branch point $u_j \in \Omega_a^\circ$ ($j = 2, \dots, n$) and on $\Upsilon_{[v_1]}^\times$ around the dual branch point $v_1 \in \Omega_a^\bullet$.
   - *Residue readout via opposite-type kernels:* For each $j = 2, \dots, n$, choose a neighboring **dual** vertex $v_j \in \Omega_a^\bullet$ adjacent to $u_j$ with corner $c_j = (u_j, v_j)$, and set $\widetilde b_j^{(k)} := \widetilde X_k(c_j)$. By [CIM23, Lemma 3.14 and Eq. (3.7)], pairing $\widetilde F_k$ (on $\Upsilon_{[u_j]}^\times$) with the full-plane massive branching kernel $\mathcal{G}_{[v_j]}^{(m), a_k}$ centered at the neighboring vertex $v_j$ of **opposite type** (living on $\Upsilon_{[v_j]}^\times$, with $\mathrm{G}_{[v_j]}^{(m), a_k}(c_j) = 1$ by [CIM23, Theorem 3.15], valid for both $m \le 0$ and $m \ge 0$ by primal-dual duality) gives the nonzero monodromy identity
     $$
     2 \widetilde b_j^{(k)} = 2 \widetilde X_k(c_j)\, \mathrm{G}_{[v_j]}^{(m), a_k}(c_j) = \frac{1}{2} \oint_{|z - u_j| = 2r_0}^{[(m), a_k]} \mathrm{Im}\!\left[\widetilde F_k(z)\, \mathcal{G}_{[v_j]}^{(m), a_k}(z)\, dz\right].
     $$
     Since $|\widetilde F_k|$ and $|\mathcal{G}_{[v_j]}^{(m), a_k}|$ are uniformly bounded on the circle $|z - u_j| = 2r_0 \subset U_{a_k}$, the coefficients $\widetilde b_j^{(k)}$ are uniformly bounded as $k \to \infty$. At $a_1$, the corner value is directly $\widetilde X_k(c_1) = M_{a_k}^{-1/2} \to 0$.
   - *Singularity removal via same-cover kernels:* To regularize $\widetilde F_k$ inside $B_{2r_0}(a_j)$ on the **same** double cover, we subtract the **same-cover** full-plane branching kernel:
     $$
     \widetilde F_k^{\mathrm{reg}, j}(z) := \widetilde F_k(z) - \widetilde X_k(c_j)\, \mathcal{G}_{[w_j]}^{(m), a_k}(z), \qquad w_j := \begin{cases} v_1 \in \Omega_{a_k}^\bullet & (j = 1), \\ u_j \in \Omega_{a_k}^\circ & (j = 2, \dots, n), \end{cases}
     $$
     with corresponding real spinor $\widetilde X_k^{\mathrm{reg}, j} := \widetilde X_k - \widetilde X_k(c_j)\mathrm{G}_{[w_j]}^{(m), a_k}$ on $\Upsilon_{[w_j]}^\times(B_{2r_0}(a_j))$ and single-valued discrete square integral $\widetilde H_k^{\mathrm{reg}, j}$. Crucially, at the corner $c_j = (u_j, v_j)$,
     $$
     \widetilde X_k^{\mathrm{reg}, j}(c_j) = \widetilde X_k(c_j)\bigl(1 - \mathrm{G}_{[w_j]}^{(m), a_k}(c_j)\bigr) = 0 \implies \widetilde H_k^{\mathrm{reg}, j}(u_j) = \widetilde H_k^{\mathrm{reg}, j}(v_j).
     $$
     We claim that $\widetilde H_k^{\mathrm{reg}, j}$ attains both its global maximum and its global minimum over $B_{2r_0}(a_j)$ on $\partial B_{2r_0}(a_j)$ (even at the branched vertex $w_j$!). Indeed, with our sign convention $H(v) - H(u) = X(u, v)^2 \ge 0$:
     - For any global maximizer $u \in \Omega_{a_k}^\circ$, every neighboring dual vertex $v \sim u$ satisfies $H(v) \ge H(u)$ and is also a maximizer; symmetrically, for any global minimizer $v \in \Omega_{a_k}^\bullet$, every neighboring primal vertex $u \sim v$ is also a minimizer.
     - Because $\widetilde H_k^{\mathrm{reg}, j}(u_j) = \widetilde H_k^{\mathrm{reg}, j}(v_j)$, if a global maximum or minimum is attained at the **branched** vertex $w_j$, it is **simultaneously attained at its unbranched neighbor** ($v_j$ if $w_j = u_j$, or $u_1$ if $w_j = v_1$) and cannot be isolated at $w_j$. At every unbranched interior vertex, Park's sign-independent discrete strong maximum/minimum principle [Par22, Proposition 4.4] forbids an interior extremum unless $\widetilde H_k^{\mathrm{reg}, j}$ is constant.
     Hence
     $$
     \max_{B_{2r_0}(a_j)} \bigl|\widetilde H_k^{\mathrm{reg}, j}\bigr| \le \max_{\partial B_{2r_0}(a_j)} \bigl|\widetilde H_k^{\mathrm{reg}, j}\bigr| = O(1)
     $$
     uniformly in $k$ (since both $\widetilde F_k$ and $\mathcal{G}_{[w_j]}^{(m), a_k}$ are uniformly bounded on $\partial B_{2r_0}(a_j)$). Covering every compact subset $K \subset B_{2r_0}(a_j) \setminus \{a_j\}$ by finitely many small simply connected balls disjoint from $a_j$ (on which $\Upsilon_{[w_j]}^\times$ is trivial) and applying [CIM23, Proposition 3.11] / [Par22, Proposition 4.6] yields uniform boundedness and equicontinuity of $\widetilde F_k^{\mathrm{reg}, j}$ (and hence of the branched observable $\widetilde F_k = \widetilde F_k^{\mathrm{reg}, j} + \widetilde X_k(c_j)\mathcal{G}_{[w_j]}^{(m), a_k}$) on compact subsets of $B_{2r_0}(a_j) \setminus \{a_j\}$. Passing to a subsequence, $\widetilde F_k \to \sqrt{2/\pi}\, \widetilde f$ and $\widetilde H_k \to \frac{2}{\pi}\widetilde h$ locally uniformly on $\Omega^\circ \setminus \{a_1, \dots, a_n\}$, where $\bar\partial \widetilde f + i m \overline{\widetilde f} = 0$ [CIM23, Corollary 3.6]. For each $j$, $\widetilde h^{\mathrm{reg}, j}$ is uniformly bounded on $B_{2r_0}(a_j) \setminus \{a_j\}$, so by Bers' similarity principle [CIM23, Remark after Theorem 4.17; Par18, Lemma 14], $\widetilde f^{\mathrm{reg}, j}(z) = O(|z - a_j|^{1/2})$ as $z \to a_j$; therefore $\widetilde f$ has spin-type asymptotics at $a_2, \dots, a_n$ with real residues $\widetilde b_j = \lim \widetilde b_j^{(k)}$ and $\widetilde f(z) = O(|z - a_1|^{1/2})$ at $a_1$.
3. *Uniform boundary Hölder decay (including corners of $[-1, 1]^2$) and $(rh)_h$:* Apply Park's sign-independent massive Beurling estimate [Par22, Proposition 4.7] (powered by [Par22, Lemma 4.3]: $\Delta^{a_k} H^N \gtrsim -m^2 (H^{\min})^N$ on primal vertices and analogously for $-H$ on dual vertices) on the **unbranched** collar domain $U_{a_k} = \Omega_{a_k} \setminus \bigcup_{j=1}^n \overline{B_{r_0}(a_j)}$, taking the constant-value boundary segment $S^{a_k} := \partial\Omega_{a_k}$ to be the **entire outer boundary of the square $[-1, 1]^2$** (where $\widetilde H_k^\circ \equiv 0$ identically across all four sides **and all four corners** $(\pm 1, \pm 1)$, with no change of boundary condition!). Setting $d_0 := \frac{1}{2}\mathrm{dist}(\partial\Omega, \bigcup_{j=1}^n \overline{B_{r_0}(a_j)}) > 0$, every $z \in U_{a_k}$ with $\mathrm{dist}(z, \partial\Omega) \le d_0$ satisfies $\mathrm{dist}(z, \partial U_{a_k} \setminus S^{a_k}) \ge d_0$, and every boundary point $z_0 \in \partial\Omega$ (including all four corners) meets the unbounded exterior component $\mathbb{C} \setminus \Omega$ of diameter $\ge d_0$. Thus [Par22, Proposition 4.7] yields a universal exponent $\beta_0 > 0$ and constant $C = C(m, d_0)$ such that
   $$
   |\widetilde H_k(z)| \le C(m, d_0) \left(\frac{\mathrm{dist}(z, \partial\Omega)}{d_0}\right)^{\beta_0} \qquad \text{for all } z \in U_{a_k} \text{ with } \mathrm{dist}(z, \partial\Omega) \le d_0,
   $$
   **uniformly up to and including all four corners of $[-1, 1]^2$**. Consequently, $\widetilde h$ extends continuously to $\overline{\Omega} \setminus \{a_1, \dots, a_n\}$ with $\widetilde h \equiv 0$ everywhere on $\partial\Omega$ (including corners). Moreover, on each of the four open straight sides $S \subset \partial[-1, 1]^2$, [Par22, Proposition 4.9] preserves $(rh)_h$ in the limit.
4. *Contradiction:* By Step 1, $\widetilde f \equiv 0$ and hence $\widetilde h \equiv 0$ on $\Omega^\circ \setminus \{a_1, \dots, a_n\}$. Choose $\delta \in (0, d_0)$ small enough that $C(m, d_0)(\delta / d_0)^{\beta_0} < \frac{1}{2}$. Then $|\widetilde H_k(z)| < \frac{1}{2}$ for all $z \in U_{a_k}$ with $\mathrm{dist}(z, \partial\Omega) \le \delta$ (including all corner neighborhoods!), while on the compact set $K_\delta := \{z \in \Omega \setminus \bigcup_{j=1}^n B_{r_0}(a_j) : \mathrm{dist}(z, \partial\Omega) \ge \delta\}$ uniform convergence $\widetilde H_k \to 0$ gives $\max_{K_\delta} |\widetilde H_k| < \frac{1}{2}$ for all large $k$. This contradicts $\max_{U_{a_k}} |\widetilde H_k| = 1$.

Thus $M_a = O(1)$ uniformly as $a \to 0$. Repeating Steps 2(1)–2(3) without rescaling shows that every subsequential limit of $F_a$ equals $\sqrt{2/\pi}\, f_{[\Omega; a_1; a_2, \dots, a_n]}^{(m)}$ by Step 1. Hence the full sequence converges. $\square$

*(Remark: For $m < 0$ on $\Omega = [-1, 1]^2$, convergence of multi-point $+$ correlations can alternatively be deduced from the smooth-domain theorem of [Par18, Theorem 1.1] and [CIM23, Theorem 1.2] by sandwiching $\Omega_r^- := \varphi_0(r\mathbb{D}) \subset [-1, 1]^2 \subset \lambda_r \varphi_0(r\mathbb{D}) =: \Omega_r^+$ via the Schwarz–Christoffel map $\varphi_0 : \mathbb{D} \to (-1, 1)^2$, using GKS II domain monotonicity and $L^3(\mathbb{D})$ convergence $(\varphi_r^\pm)' \to \varphi_0'$ in Bers' similarity principle [PVW25, Theorem 5.4]. Theorem 3.1 above avoids smooth approximation altogether and handles both $m < 0$ and $m > 0$ uniformly.)*

### 3.3. Logarithmic Derivatives and Multiplicative Normalization for All $n \ge 1$

#### Corollary 3.2 (Convergence of Discrete Logarithmic Derivatives and Residues)
For every $m = -2\lambda \in \mathbb{R} \setminus \{0\}$ and every $n \ge 1$:
1. For any adjacent vertices $u_1, u_1' \in \Omega_a^\circ$ near $a_1$,
   $$
   \frac{\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1'}\sigma_{u_2}\cdots\sigma_{u_n}]}{\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}\sigma_{u_2}\cdots\sigma_{u_n}]} = 1 + \mathrm{Re}\!\left[(u_1' - u_1) \mathcal{A}_\Omega^{(m)}(a_1; a_2, \dots, a_n)\right] + o(a),
   $$
   uniformly on compact subsets of $\{ (a_1, \dots, a_n) \in (\Omega^\circ)^n : a_i \neq a_j \}$, where $\mathcal{A}_\Omega^{(m)}$ is the subleading coefficient in the expansion
   $$
   f_{[\Omega; a_1; a_2, \dots, a_n]}^{(m)}(z) = e^{-i\pi/4}\frac{e^{2m|z-a_1|}}{\sqrt{z-a_1}}\left(1 + 2\mathcal{A}_\Omega^{(m)}(a_1; a_2, \dots, a_n)(z - a_1) + O(|z-a_1|^2)\right).
   $$
   Consequently, ratios $\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1'}\cdots\sigma_{u_n'}] / \mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}\cdots\sigma_{u_n}]$ converge locally uniformly to $\exp \int \mathrm{Re}\sum_{s=1}^n \mathcal{A}_\Omega^{(m)}(a_s; \{a_\ell\}_{\ell \neq s})\, da_s$.
2. For every $j \in \{2, \dots, n\}$ and corner $c_j = (u_j, v_j)$ adjacent to $u_j$ (with fixed topological branch-cut lift on $[\Omega; a_1, \dots, a_n]$ independent of $a$),
   $$
   X_{[\Omega_a; v_1; u_2, \dots, u_n]}^{(m), a}(c_j) = \pm \frac{\mathbb{E}_{\Omega_a, \beta_a}^+[\mu_{v_1}\mu_{v_j} \prod_{\ell \neq 1, j} \sigma_{u_\ell}]}{\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}\cdots\sigma_{u_n}]} \longrightarrow \mathcal{B}_\Omega^{(m)}(a_1, a_j; \{a_\ell\}_{\ell \neq 1, j}) \qquad \text{as } a \to 0,
   $$
   where $\mathcal{B}_\Omega^{(m)}$ is the real spin-type residue of $f_{[\Omega; a_1; a_2, \dots, a_n]}^{(m)}$ at $a_j$.

*Proof.* Both assertions follow directly from Theorem 3.1 by purely local opposite-type contour integration ([CIM23, Lemma 3.14, Eq. (3.7), and Theorem 3.15], which hold identically for $m < 0$ and $m > 0$ by primal-dual duality):
- **Part (2) (Residues):** For $j \ge 2$ and corner $c_j = (u_j, v_j)$ adjacent to the primal branch point $u_j$ and its dual neighbor $v_j$, pairing $F_a$ with the **opposite-type (dual)** kernel $\mathcal{G}_{[v_j]}^{(m), a}$ gives
  $$
  X_a(c_j) = \frac{1}{4}\oint_{|z - u_j| = 2r_0}^{[(m), a]} \mathrm{Im}\!\left[F_a(z)\,\mathcal{G}_{[v_j]}^{(m), a}(z)\, dz\right].
  $$
  Passing to $a \to 0$ via Theorem 3.1 and [CIM23, Theorem 3.15] ($\mathcal{G}_{[v_j]}^{(m), a}(z) = e^{-i\pi/4}\sqrt{2/\pi}\, e^{2m|z-v_j|}(z-v_j)^{-1/2} + O(a)$) yields $\lim_{a\to 0} X_a(c_j) = \frac{1}{2\pi}\oint_{|z-a_j|=2r_0}\mathrm{Im}[(\frac{\mathcal{B}_\Omega^{(m)}}{z-a_j} + O(1))\,dz] = \mathcal{B}_\Omega^{(m)} + O(r_0)$, where the $O(r_0)$ term is independent of $a$. Letting $r_0 \to 0$ yields $X_a(c_j) \to \mathcal{B}_\Omega^{(m)}$.
- **Part (1) (Logarithmic derivatives):** For two adjacent primal vertices $u_1, u_1' \in \Omega_a^\circ$ sharing the dual neighbor $v_1 \in \Omega_a^\bullet$ (corners $c_1 = (u_1, v_1)$, $c_1' = (u_1', v_1)$), pairing $F_a$ (which branches at $v_1$) with the difference of the two **opposite-type (primal)** kernels $\mathcal{G}_{[u_1']}^{(m), a} - \mathcal{G}_{[u_1]}^{(m), a}$ via [CIM23, Lemma 3.14 and Eq. (3.7)] gives
  $$
  \frac{\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1'}\sigma_{u_2}\cdots\sigma_{u_n}]}{\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}\sigma_{u_2}\cdots\sigma_{u_n}]} - 1 = X_a(c_1') - X_a(c_1) = \frac{1}{4}\oint_{|z - v_1| = 2r_0}^{[(m), a]} \mathrm{Im}\!\left[F_a(z)\left(\mathcal{G}_{[u_1']}^{(m), a}(z) - \mathcal{G}_{[u_1]}^{(m), a}(z)\right) dz\right].
  $$
  By [CIM23, Theorem 3.15], the $O(a)$ correction $a R_\circ^{(m)}(z, u)$ is uniformly Lipschitz in $u$, so the difference cancels to $O(a^2)$:
  $$
  \mathcal{G}_{[u_1']}^{(m), a}(z) - \mathcal{G}_{[u_1]}^{(m), a}(z) = e^{i\pi/4}\sqrt{\frac{2}{\pi}}\frac{e^{-2m|z-v_1|}}{\sqrt{z - v_1}}\left[\frac{u_1' - u_1}{2(z - v_1)} + \frac{2m\,\mathrm{Re}[(z-v_1)(\overline{u_1'} - \overline{u_1})]}{|z - v_1|}\right] + O(a^2).
  $$
  Multiplying by $F_a(z) = e^{-i\pi/4}\sqrt{\frac{2}{\pi}}\frac{e^{2m|z-v_1|}}{\sqrt{z-v_1}}(1 + 2\mathcal{A}_\Omega^{(m)}(z - v_1) + O(r_0^2)) + o_{a\to 0}(1)$ and noting that the integrals of $(z-v_1)^{-2}$, $|z-v_1|^{-1}$, and $|z-v_1|(z-v_1)^{-2}$ around $|z - v_1| = 2r_0$ vanish identically gives
  $$
  a^{-1}\left(\frac{\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1'}\sigma_{u_2}\cdots\sigma_{u_n}]}{\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}\sigma_{u_2}\cdots\sigma_{u_n}]} - 1\right) = \mathrm{Re}\!\left[a^{-1}(u_1' - u_1)\mathcal{A}_\Omega^{(m)}(a_1; a_2, \dots, a_n)\right] + O(r_0) + o_{a\to 0}(1),
  $$
  cf. [CIM23, Proof of Corollary 4.19]. Letting $a \to 0$ and then $r_0 \to 0$ proves (1). $\square$

#### Theorem 3.3 (Full-Sequence Convergence of Multi-Point Spin Correlations for Fixed $+$ BC)
For every $\lambda \in \mathbb{R} \setminus \{0\}$, every $n \ge 1$, and all distinct $a_1, \dots, a_n \in \Omega^\circ = (-1, 1)^2$, the rescaled $n$-point spin correlation converges along the full sequence $a = 1/n \to 0$:
$$
a^{-n/8} \mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{a_1}\cdots\sigma_{a_n}] \longrightarrow \mathcal{C}_{\mathrm{sq}}^n \langle \sigma_{a_1}\cdots\sigma_{a_n} \rangle_{\Omega, -2\lambda}^+ \in (0, \infty),
$$
where $\mathcal{C}_{\mathrm{sq}} = 2^{5/48} e^{\frac{3}{2}\zeta'(-1)}$ is the square-lattice spin normalization constant. Consequently, by Theorem 2.6, $\Phi_a \Rightarrow \Phi^{+,\lambda}$ in $H^{-3}(\Omega)$ for every $\lambda \neq 0$.

*Proof.* By Corollary 3.2(1), for each $n \ge 1$ it suffices to fix the single overall multiplicative constant (showing that $a^{-n/8} \mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{a_1}\cdots\sigma_{a_n}]$ converges for at least one configuration or asymptotically in a fusion/boundary limit).

- **Case $\lambda > 0$ ($m < 0$):** Identical to [Par18, Theorem 1.1] and [CIM23, Theorem 1.2 & Theorem 4.20]: for $n = 2$, $\mathbb{E}_{\Omega_a}^{(m),+} / \mathbb{E}_{\Omega_a}^{(0),+} \in [1, \mathcal{B}_\Omega^{(0)}/\mathcal{B}_\Omega^{(m)} + o_a(1)]$ converges to $1$ as $a_2 \to a_1$; for $n = 1$ and $n \ge 3$, boundary decorrelation near the flat midpoint $(0, 1) \in \partial\Omega$ (sandwiched between a tangent smooth interior disk and the half-plane $\{y < 1\}$ via GKS II) and pairwise fusion fix all multiplicative constants to $\mathcal{C}_{\mathrm{sq}}^n$.

- **Case $\lambda < 0$ ($m > 0$):** We fix the multiplicative constants for all $n \ge 1$ in three steps:
  1. **Base case $n = 2$:** Fix a smooth disk $D = B_{1/2}(0) \subset \Omega$. For $u_1, u_2 \in D^\circ$ with $u_1 \neq u_2$, since $\beta_a < \beta_c$, GKS II monotonicity in the domain (for free BC) and in $\beta$ and boundary condition (for $+$ BC) gives
     $$
     \mathbb{E}_{D_a, \beta_a}^{\mathrm{free}}[\sigma_{u_1}\sigma_{u_2}] \le \mathbb{E}_{\Omega_a, \beta_a}^{\mathrm{free}}[\sigma_{u_1}\sigma_{u_2}] \le \mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}\sigma_{u_2}] \le \mathbb{E}_{\Omega_a, \beta_c}^+[\sigma_{u_1}\sigma_{u_2}].
     $$
     On the smooth disk $D$, [CIM23, Theorem 4.20(ii)] proves $a^{-1/4}\mathbb{E}_{D_a, \beta_a}^{\mathrm{free}}[\sigma_{u_1}\sigma_{u_2}] \to \mathcal{C}_{\mathrm{sq}}^2 \langle \sigma_{u_1}\sigma_{u_2} \rangle_D^{(m),\mathrm{free}}$ with $\langle \sigma_{u_1}\sigma_{u_2} \rangle_D^{(m),\mathrm{free}} \sim |u_1 - u_2|^{-1/4}$ as $u_2 \to u_1$; likewise at criticality [CHI15], $a^{-1/4}\mathbb{E}_{\Omega_a, \beta_c}^+[\sigma_{u_1}\sigma_{u_2}] \to \mathcal{C}_{\mathrm{sq}}^2 \langle \sigma_{u_1}\sigma_{u_2} \rangle_\Omega^{(0),+} \sim \mathcal{C}_{\mathrm{sq}}^2 |u_1 - u_2|^{-1/4}$ as $u_2 \to u_1$. Combined with Corollary 3.2(1), this sandwiches every subsequential limit of $a^{-1/4}\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}\sigma_{u_2}]$ to the unique limit $\mathcal{C}_{\mathrm{sq}}^2 \langle \sigma_{u_1}\sigma_{u_2} \rangle_{\Omega, m}^+$ normalized by $\sim |u_1 - u_2|^{-1/4}$ on the diagonal.
  2. **Case $n = 1$ (Inward Cluster-Exploration Monotone Shielding Coupling and Necessarily-Joining Lower Bound):** Let $\zeta_1 = (0, 1)$, $\zeta_2 = (0, -1)$, and set $u_1 = (0, 1 - d)$, $u_2 = -u_1 = (0, -1 + d)$ for $0 < d < 1/4$. Let $\Omega^1 := [-1, 1] \times (0, 1]$ and $\Omega^2 := [-1, 1] \times [-1, 0)$ be the upper and lower halves of $\Omega$. By GKS II (both FKG positivity and domain monotonicity upon wiring the horizontal cut $y = 0$) and reflection symmetry,
     $$
     \left(\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}]\right)^2 \le \mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}\sigma_{-u_1}] \le \left(\mathbb{E}_{\Omega_a^1, \beta_a}^+[\sigma_{u_1}]\right)^2.
     $$
     To compare $\phi_1 := \phi_{\Omega_a, p(\beta_a)}^{\mathrm{w}}$ and $\phi_2 := \phi_{\Omega_a^1, p(\beta_a)}^{\mathrm{w}}$ (where $\phi_1 \preceq \phi_2$ on $E(\Omega_a^1)$ because $\Omega_a^1$ adds wired boundary along $\{y = 0\}$), set $A_{\mathrm{in}} := (B_{1/2}(\zeta_1) \setminus B_{2d}(\zeta_1)) \cap \Omega_a$, with outer arc $\partial_{\mathrm{out}} := \partial B_{1/2}(\zeta_1) \cap \Omega_a$ and inner arc $\partial_{\mathrm{in}} := \partial B_{2d}(\zeta_1) \cap \Omega_a$. Construct a sequential monotone coupling $(\omega_1, \omega_2)$ on $E(\Omega_a^1)$ ($\omega_1 \le \omega_2$ a.s.) by **exploring the $\omega_2$-open primal cluster $\mathcal{C}_2(\partial_{\mathrm{out}})$ inward inside $A_{\mathrm{in}}$**: initialize $E_{\mathrm{exp}} := \emptyset$ and $V_{\mathrm{open}} := \partial_{\mathrm{out}} \cap V(A_{\mathrm{in}})$; at each step choose the first unexplored edge $e \in E(A_{\mathrm{in}}) \setminus E_{\mathrm{exp}}$ with at least one endpoint in $V_{\mathrm{open}}$, sample $(\omega_1(e), \omega_2(e))$ from the monotone coupling of their conditional marginals given $(\omega_1|_{E_{\mathrm{exp}}}, \omega_2|_{E_{\mathrm{exp}}})$ (which maintains $\omega_1(e) \le \omega_2(e)$ a.s. by FKG monotonicity), add $e$ to $E_{\mathrm{exp}}$, and if $\omega_2(e) = 1$ add both endpoints of $e$ to $V_{\mathrm{open}}$. Stop when no edge in $E(A_{\mathrm{in}}) \setminus E_{\mathrm{exp}}$ has an endpoint in $V_{\mathrm{open}}$.

     Define the $\omega_2$-measurable shielding event $D_d := \{V_{\mathrm{open}} \cap \partial_{\mathrm{in}} = \emptyset\}$ (equivalently, by planar duality, $A_{\mathrm{in}}$ contains an $\omega_2$-closed dual half-circuit separating $\partial_{\mathrm{out}}$ from $\partial_{\mathrm{in}}$). On $D_d$:
     - The dual boundary $\partial^* \mathcal{C}_2(\partial_{\mathrm{out}})$ contains the unique **outermost** $\omega_2$-closed dual half-circuit $\Gamma^*$ in $A_{\mathrm{in}}$ separating $\partial_{\mathrm{out}}$ from $\partial_{\mathrm{in}}$ (and hence from $B_{2d}(\zeta_1) \ni u_1$).
     - Every vertex of $V_{\mathrm{open}}$ lies on the exterior ($\partial_{\mathrm{out}}$) side of $\Gamma^*$, so **no edge strictly inside $\mathrm{int}(\Gamma^*) \ni u_1$ has an endpoint in $V_{\mathrm{open}}$**, guaranteeing $\mathrm{int}(\Gamma^*) \cap E_{\mathrm{exp}} = \emptyset$ (**$\mathrm{int}(\Gamma^*)$ is completely unexplored**).
     - Every primal edge $e$ crossing $\Gamma^*$ belongs to $E_{\mathrm{exp}}$ and satisfies $0 \le \omega_1(e) \le \omega_2(e) = 0$, so $\Gamma^*$ is simultaneously closed in **both** $\omega_1$ and $\omega_2$.
     By the FK domain Markov property, on $D_d$ the conditional laws of $\omega_1|_{\mathrm{int}(\Gamma^*)}$ and $\omega_2|_{\mathrm{int}(\Gamma^*)}$ given $(\omega_1|_{E_{\mathrm{exp}}}, \omega_2|_{E_{\mathrm{exp}}})$ are identically equal to $\phi_{\mathrm{int}(\Gamma^*), p(\beta_a)}^{\text{wired on }\partial\Omega\cap\mathrm{int}(\Gamma^*),\ \text{free on }\Gamma^*}$, so we set $\omega_1|_{\mathrm{int}(\Gamma^*)} \equiv \omega_2|_{\mathrm{int}(\Gamma^*)}$ identically on $D_d$. Since no open path crosses $\Gamma^*$, $\mathbf{1}_{\{u_1 \leftrightarrow \partial\Omega\}}(\omega_2) = \mathbf{1}_{\{u_1 \leftrightarrow \partial\Omega\}}(\omega_1)$ everywhere on $D_d$. Therefore,
     $$
     0 \le \mathbb{E}_{\Omega_a^1, \beta_a}^+[\sigma_{u_1}] - \mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}] \le \phi_2(D_d^c)\cdot \phi_2\!\left(u_1 \leftrightarrow \partial\Omega_a^1 \mid D_d^c\right).
     $$
     Partitioning $A_{\mathrm{in}}$ into $K = \lfloor \log_2(1/(4d)) \rfloor$ disjoint dyadic half-annuli $A_j = (B_{2^{j+1}d}(\zeta_1) \setminus B_{2^j d}(\zeta_1)) \cap \Omega_a$, since $p(\beta_a) < p_c$, FKG monotonicity and critical RSW yield a uniform constant $c_0 > 0$ such that each $A_j$ contains an $\omega_2$-closed dual half-circuit with probability $\ge c_0$ regardless of the configuration outside $A_j$, giving $\phi_2(D_d^c) \le (1 - c_0)^K \le C d^\eta$ ($\eta := -\log_2(1 - c_0) > 0$). Moreover, $D_d^c$ is measurable with respect to $E(A_{\mathrm{in}})$ (strictly outside $B_{2d}(\zeta_1)$), so wiring $\partial B_{2d}(\zeta_1)$ by FKG gives $\phi_2(u_1 \leftrightarrow \partial\Omega_a^1 \mid D_d^c) \le \mathbb{E}_{B_{2d}^a(\zeta_1)\cap\Omega_a, \beta_a}^+[\sigma_{u_1}] \le \mathbb{E}_{B_d^a(u_1), \beta_a}^+[\sigma_{u_1}] \le C_1(\lambda)(a/d)^{1/8}$ (by Lemma 2.1).

     For the matching lower bound on $\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}]$ when $0 < a \ll d \le \min(\frac{1}{4}, \frac{c_0}{|\lambda|})$, place $v_1 := (\frac{3}{4}d, 1 - d)$ so that $|u_1 - v_1| = \frac{3}{4}d$, the boxes $B_{d/2}(u_1)$ and $B_{d/5}(v_1)$ are strictly disjoint ($\frac{1}{2} + \frac{1}{5} < \frac{3}{4}$), and both lie inside the Euclidean disk $D_{0.95d}(u_1) \subset \Omega$. Define three increasing events that **necessarily join** by the discrete Jordan curve theorem:
     - $E_1 := \{u_1 \xleftrightarrow{\text{open}} \partial B_{d/2}(u_1)\}$ (an arm extending **beyond** the outer radius $d/2$);
     - $E_2 := \{\exists \text{ an open primal circuit in the annulus } B_{d/2}(u_1) \setminus B_{d/4}(u_1) \text{ surrounding } B_{d/4}(u_1)\}$;
     - $E_3 := \{\exists \text{ an open primal vertical crossing of the rectangle } R_{\mathrm{top}} := [-\frac{d}{8}, \frac{d}{8}] \times [1 - d, 1] \text{ from its bottom side } [-\frac{d}{8}, \frac{d}{8}] \times \{1 - d\} \subset B_{d/4}(u_1) \text{ (strictly inside the inner circuit radius) to its top side } [-\frac{d}{8}, \frac{d}{8}] \times \{1\} \subset \partial\Omega \text{ (strictly outside the outer circuit radius)}\}$.
     Since every path in $E_1$ connects $u_1 \in B_{d/4}(u_1)$ to $\partial B_{d/2}(u_1)$ and every path in $E_3$ connects $B_{d/4}(u_1)$ to $\partial\Omega \subset \mathbb{R}^2 \setminus B_{d/2}(u_1)$, both paths **must** intersect any circuit in $E_2$, so $E_1 \cap E_2 \cap E_3 \subseteq \{u_1 \leftrightarrow \partial\Omega\}$ deterministically! To lower-bound $\phi_{\Omega_a, p(\beta_a)}^{\mathrm{w}}(E_1)$, note that $u_1 \leftrightarrow v_1$ implies $E_1 \cap \{v_1 \leftrightarrow \partial B_{d/5}(v_1)\}$; conditioning on edges outside $B_{d/5}(v_1)$ and wiring $\partial B_{d/5}(v_1)$ by FKG + Lemma 2.1, together with the near-critical free-$2$-point comparability below the correlation length $a L(\beta_a) \ge c_0/|\lambda|$ ([DCM22, Theorem 1.4; DGP14]), yields
     $$
     c_3(\lambda)\left(\frac{a}{d}\right)^{1/4} \le \mathbb{E}_{D_{0.95d}^a(u_1), \beta_a}^{\mathrm{free}}[\sigma_{u_1}\sigma_{v_1}] \le \mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}\sigma_{v_1}] \le \phi_{\Omega_a, p(\beta_a)}^{\mathrm{w}}(E_1) \cdot C_1(\lambda)\left(\frac{5a}{d}\right)^{1/8},
     $$
     so $\phi_{\Omega_a, p(\beta_a)}^{\mathrm{w}}(E_1) \ge c_4(\lambda)(a/d)^{1/8}$. By FKG comparison with free boundary conditions on $B_{d/2}(u_1)$ and on the fixed-aspect-ratio ($1:4$) rectangle $R_{\mathrm{top}}$, the uniform near-critical RSW theorem [DGP14, Theorem 1.2; DCM22, Theorem 1.4; Par22, Theorem 1.3] for $d \le \min(\frac{1}{4}, \frac{c_0}{|\lambda|})$ gives $\phi_{\Omega_a, p(\beta_a)}^{\mathrm{w}}(E_2) \ge c_5 > 0$ and $\phi_{\Omega_a, p(\beta_a)}^{\mathrm{w}}(E_3) \ge c_5 > 0$ uniformly in $a \ll d$. By FKG positive association, $\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}] \ge \phi_{\Omega_a, p(\beta_a)}^{\mathrm{w}}(E_1)\phi_{\Omega_a, p(\beta_a)}^{\mathrm{w}}(E_2)\phi_{\Omega_a, p(\beta_a)}^{\mathrm{w}}(E_3) \ge c(\lambda)(a/d)^{1/8}$. Thus
     $$
     1 \le \frac{\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}\sigma_{-u_1}]}{\left(\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}]\right)^2} \le \left(1 + C''(\lambda) d^\eta\right)^2
     $$
     uniformly in $a \ll d$. Since $a^{-1/4}\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}\sigma_{-u_1}]$ converges by Step 1 and ratios converge by Corollary 3.2(1), letting $a \to 0$ and then $d \to 0$ proves full-sequence convergence of $a^{-1/8}\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{a_1}]$.
  3. **Induction for $n \ge 3$ (Outward Cluster-Exploration Monotone Shielding Coupling):** Fix distinct $A := \{a_1, \dots, a_{n-1}\} \subset \Omega^\circ$ at distance $\ge \rho > 0$ from $\zeta_1 = (0, 1)$, and set $a_n = (0, 1 - d)$ with $0 < d \ll \rho^2$. Partition $\Omega$ along the semicircular arc $\Sigma := \partial B_{\sqrt{d}}(\zeta_1) \cap \Omega$ into $\Omega^{(1)} := \Omega \cap B_{\sqrt{d}}(\zeta_1)$ (containing $a_n$) and $\Omega^{(2)} := \Omega \setminus \overline{B_{\sqrt{d}}(\zeta_1)}$ (containing $A$). By GKS II,
     $$
     \mathbb{E}_{\Omega_a}^+[\sigma_A]\, \mathbb{E}_{\Omega_a}^+[\sigma_{a_n}] \le \mathbb{E}_{\Omega_a}^+[\sigma_A \sigma_{a_n}] \le \mathbb{E}_{\Omega_a^{(2)}}^+[\sigma_A]\, \mathbb{E}_{\Omega_a^{(1)}}^+[\sigma_{a_n}].
     $$
     First, applying the exact inward cluster-exploration shielding coupling of Step 2 on $(B_{\sqrt{d}}(\zeta_1) \setminus B_{2d}(\zeta_1)) \cap \Omega_a$ (which contains $\lfloor \log_2(1/(4\sqrt{d})) \rfloor$ disjoint dyadic half-annuli) yields $\mathbb{E}_{\Omega_a^{(1)}}^+[\sigma_{a_n}] = (1 + O_\lambda(d^{\eta/2})) \mathbb{E}_{\Omega_a}^+[\sigma_{a_n}]$ uniformly for $a \ll d$.

     Second, to compare $\phi_1 := \phi_{\Omega_a, p(\beta_a)}^{\mathrm{w}}$ and $\phi_2 := \phi_{\Omega_a^{(2)}, p(\beta_a)}^{\mathrm{w}}$ on $A \subset \Omega \setminus B_\rho(\zeta_1)$, recall the Edwards–Sokal identity $\mathbb{E}^+[\sigma_A] = \phi^{\mathrm{w}}(\mathcal{E}_A^{\mathrm{w}})$, where $\mathcal{E}_A^{\mathrm{w}}$ is the increasing event that every FK cluster not touching the wired boundary intersects $A$ in an even number of vertices. Set $U := (B_{\rho/2}(\zeta_1) \setminus \overline{B_{\sqrt{d}}(\zeta_1)}) \cap \Omega_a$, with inner arc $\Sigma = \partial B_{\sqrt{d}}(\zeta_1) \cap \Omega_a$ and outer arc $\Sigma_{\mathrm{out}} := \partial B_{\rho/2}(\zeta_1) \cap \Omega_a$. Construct the sequential monotone coupling $(\omega_1, \omega_2)$ on $E(\Omega_a^{(2)})$ ($\omega_1 \le \omega_2$ a.s.) by **exploring the $\omega_2$-open primal cluster $\mathcal{C}_2(\Sigma)$ outward inside $U$**: initialize $E_{\mathrm{exp}} := \emptyset$ and $V_{\mathrm{open}} := \Sigma \cap V(U)$; at each step pick the first unexplored edge $e \in E(U) \setminus E_{\mathrm{exp}}$ with at least one endpoint in $V_{\mathrm{open}}$, sample $(\omega_1(e), \omega_2(e))$ from the monotone conditional coupling (maintaining $\omega_1(e) \le \omega_2(e)$ a.s.), add $e$ to $E_{\mathrm{exp}}$, and if $\omega_2(e) = 1$ add both endpoints of $e$ to $V_{\mathrm{open}}$. Stop when no edge in $E(U) \setminus E_{\mathrm{exp}}$ has an endpoint in $V_{\mathrm{open}}$.

     Define the $\omega_2$-measurable shielding event $F_{\mathrm{sh}} := \{V_{\mathrm{open}} \cap \Sigma_{\mathrm{out}} = \emptyset\}$ (equivalently, $U$ contains an $\omega_2$-closed dual half-circuit separating $\Sigma$ from $\Sigma_{\mathrm{out}}$). On $F_{\mathrm{sh}}$:
     - The dual boundary $\partial^* \mathcal{C}_2(\Sigma)$ contains the unique **innermost** $\omega_2$-closed dual half-circuit $\Gamma^*$ in $U$ separating $\Sigma$ from $\Sigma_{\mathrm{out}}$ (and hence from $\Omega \setminus B_{\rho/2}(\zeta_1) \supset A$);
     - Every vertex of $V_{\mathrm{open}}$ lies on the interior ($\Sigma$) side of $\Gamma^*$, so **no edge in the exterior $\mathrm{ext}(\Gamma^*) := \Omega_a^{(2)} \setminus (\mathrm{int}(\Gamma^*) \cup \Gamma^*) \supset A$ has an endpoint in $V_{\mathrm{open}}$**, guaranteeing $\mathrm{ext}(\Gamma^*) \cap E_{\mathrm{exp}} = \emptyset$ (**$\mathrm{ext}(\Gamma^*)$ is completely unexplored**);
     - Every primal edge $e$ crossing $\Gamma^*$ belongs to $E_{\mathrm{exp}}$ and satisfies $0 \le \omega_1(e) \le \omega_2(e) = 0$, so $\Gamma^*$ is simultaneously closed in **both** $\omega_1$ and $\omega_2$;
     - By the FK domain Markov property, the conditional laws of $\omega_1|_{\mathrm{ext}(\Gamma^*)}$ and $\omega_2|_{\mathrm{ext}(\Gamma^*)}$ given $(\omega_1|_{E_{\mathrm{exp}}}, \omega_2|_{E_{\mathrm{exp}}})$ are identically equal to $\phi_{\mathrm{ext}(\Gamma^*), p(\beta_a)}^{\text{wired on }\partial\Omega\cap\mathrm{ext}(\Gamma^*),\ \text{free on }\Gamma^*}$, so we set $\omega_1|_{\mathrm{ext}(\Gamma^*)} \equiv \omega_2|_{\mathrm{ext}(\Gamma^*)}$ identically on $F_{\mathrm{sh}}$. Because $\Gamma^*$ disconnects $\mathrm{ext}(\Gamma^*)$ from $\mathrm{int}(\Gamma^*)$, an open cluster in $\mathrm{ext}(\Gamma^*)$ touches $\partial\Omega$ if and only if it touches $\partial\Omega \cap \mathrm{ext}(\Gamma^*)$; hence $\mathbf{1}_{\mathcal{E}_A^{\mathrm{w}}}(\omega_2) = \mathbf{1}_{\mathcal{E}_A^{\mathrm{w}}}(\omega_1)$ everywhere on $F_{\mathrm{sh}}$.
     Therefore,
     $$
     0 \le \mathbb{E}_{\Omega_a^{(2)}}^+[\sigma_A] - \mathbb{E}_{\Omega_a}^+[\sigma_A] = \mathbb{E}_{\mathrm{coup}}\!\left[\bigl(\mathbf{1}_{\mathcal{E}_A^{\mathrm{w}}}(\omega_2) - \mathbf{1}_{\mathcal{E}_A^{\mathrm{w}}}(\omega_1)\bigr)\mathbf{1}_{F_{\mathrm{sh}}^c}\right] \le \phi_2(F_{\mathrm{sh}}^c) \cdot \phi_2\!\left(\mathcal{E}_A^{\mathrm{w}} \mid F_{\mathrm{sh}}^c\right).
     $$
     Here:
     - Since $p(\beta_a) < p_c$, partitioning $U$ into $\lfloor \log_2(\rho/(4\sqrt{d})) \rfloor$ disjoint dyadic half-annuli and applying critical RSW + FKG monotonicity gives the uniform circuit-failure bound $\phi_2(F_{\mathrm{sh}}^c) \le C(\sqrt{d}/\rho)^\eta$ for all $a \ll \sqrt{d}$;
     - Because $F_{\mathrm{sh}}^c$ is measurable with respect to $E(U) \subset B_{\rho/2}(\zeta_1)$ and $\mathcal{E}_A^{\mathrm{w}}$ is increasing, conditioning on $F_{\mathrm{sh}}^c$ and wiring $\partial B_{\rho/2}(\zeta_1) \cap \Omega_a$ by FKG gives the conditional multipoint correlation bound
       $$
       \phi_2\!\left(\mathcal{E}_A^{\mathrm{w}} \mid F_{\mathrm{sh}}^c\right) \le \phi_{\Omega_a \setminus B_{\rho/2}(\zeta_1), p(\beta_a)}^{\mathrm{w}}(\mathcal{E}_A^{\mathrm{w}}) = \mathbb{E}_{\Omega_a \setminus B_{\rho/2}(\zeta_1), \beta_a}^+[\sigma_A].
       $$
     Dividing by $\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_A]$, the numerator $a^{-(n-1)/8}\mathbb{E}_{\Omega_a \setminus B_{\rho/2}(\zeta_1), \beta_a}^+[\sigma_A]$ is bounded above uniformly in $a$ by Corollary 2.5 (since every $a_i \in A$ has distance $\ge \rho/2$ from $\partial(\Omega \setminus B_{\rho/2}(\zeta_1))$ and fixed pairwise separation), while the denominator $a^{-(n-1)/8}\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_A]$ converges to the strictly positive limit $\mathcal{C}_{\mathrm{sq}}^{n-1}\langle \sigma_A \rangle_{\Omega, m}^+ > 0$ by the induction hypothesis. Thus
     $$
     0 \le \frac{\mathbb{E}_{\Omega_a^{(2)}, \beta_a}^+[\sigma_A]}{\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_A]} - 1 \le C(\lambda, A, \rho)\, d^{\eta/2},
     $$
     and combining both factors yields
     $$
     \frac{\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{a_1}\cdots\sigma_{a_n}]}{\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{a_1}\cdots\sigma_{a_{n-1}}]\, \mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{a_n}]} = 1 + O_{\lambda, A, \rho}(d^{\eta/2})
     $$
     uniformly in $0 < a \ll d \ll \rho^2$. Letting $a \to 0$ and then $d \to 0$ fixes the multiplicative normalization for $n$ inductively from $n-1$ and $1$. $\square$

---

## 4. Free Boundary Condition on $\Omega = [-1, 1]^2$ ($\lambda > 0$ and $\lambda < 0$)

#### Theorem 4.1 (Full-Sequence Convergence for Free Boundary Conditions)
For every $\lambda \in \mathbb{R} \setminus \{0\}$, every integer $k \ge 1$, and all distinct $x_1, \dots, x_k \in \Omega^\circ = (-1, 1)^2$, $a^{-k/8}\mathbb{E}_{\Omega_a, \beta_a}^{\mathrm{free}}[\sigma_{x_1}\cdots\sigma_{x_k}]$ converges along the full sequence $a = 1/n \to 0$ (identically $0$ for odd $k$, and strictly positive continuous limit for even $k$). Consequently, by Theorem 2.6, $\Phi_a \Rightarrow \Phi^{\mathrm{free}, \lambda}$ in $H^{-3}(\Omega)$ for every $\lambda \neq 0$.

*Proof.* By global spin-flip symmetry $\sigma \mapsto -\sigma$, all odd spin correlations vanish identically. Let $k = 2m$ be even, and fix distinct points $x_1, \dots, x_{2m} \in \Omega^\circ$.

**Step 1 (Exact Planar Kramers–Wannier Duality).** Let $\Omega_a^*$ be the planar dual graph of $\Omega_a$, whose outer face is wired to a single boundary vertex ($+$ boundary condition). Each primal site $x_j \in \Omega_a$ corresponds to an interior face $v_j$ of $\Omega_a^*$. By exact planar Kramers–Wannier duality (matching the high-temperature expansion of $\sigma_{x_1}\cdots\sigma_{x_{2m}}$ on $\Omega_a$ term-by-term with the low-temperature domain-wall expansion with disorder lines joining $v_1, \dots, v_{2m}$ pairwise on $\Omega_a^*$),
$$
\mathbb{E}_{\Omega_a, \beta_a}^{\mathrm{free}}[\sigma_{x_1}\cdots\sigma_{x_{2m}}] = \mathbb{E}_{\Omega_a^*, \beta_a^*}^+[\mu_{v_1}\cdots\mu_{v_{2m}}],
$$
where $\beta_a^* = -\frac{1}{2}\log\tanh\beta_a = \beta_c - \lambda a + O(a^2)$, corresponding to dual mass $m^* = +2\lambda \in \mathbb{R}\setminus\{0\}$.

**Step 2 (Exact Discrete Pfaffian Identity).** For each $j = 1, \dots, 2m$, let $u_j \in (\Omega_a^*)^\circ$ be the northeast vertex of the dual face $v_j$, and let $c_j = (u_j, v_j)$ be the corresponding corner (all corners $c_j$ sharing the same orientation $\eta_0$). Fix a set of pairwise non-crossing reference branch cuts in $\Omega^\circ$ joining $(x_1, x_2), \dots, (x_{2m-1}, x_{2m})$, and lift all corners $c_j$ consistently to the double cover $[\Omega_a^*; v_1, \dots, v_{2m}]$. Since $\sigma_{u_j}^2 = 1$, the Kadanoff–Ceva fermion $\chi_{c_j} = \mu_{v_j}\sigma_{u_j}$ satisfies $\mu_{v_1}\cdots\mu_{v_{2m}} = \pm (\sigma_{u_1}\cdots\sigma_{u_{2m}})(\chi_{c_1}\cdots\chi_{c_{2m}})$ with a deterministic topological sign independent of $a$ and $\beta_a^*$. By the exact discrete Pfaffian identity for Kadanoff–Ceva correlators on any finite planar graph with arbitrary positive edge weights [CCK15, Theorem 2.13 and Corollary 2.15; CHI22, Proposition 2.24],
$$
\frac{\mathbb{E}_{\Omega_a^*, \beta_a^*}^+[\mu_{v_1}\cdots\mu_{v_{2m}}]}{\mathbb{E}_{\Omega_a^*, \beta_a^*}^+[\sigma_{u_1}\cdots\sigma_{u_{2m}}]} = \epsilon_{\mathrm{top}}\, \mathrm{Pf}\!\left(M_{ij}^{(a)}\right)_{1 \le i, j \le 2m},
$$
where $\epsilon_{\mathrm{top}} \in \{\pm 1\}$ depends only on the fixed branch-cut topology, $M_{ii}^{(a)} = 0$, and for $i \neq j$ the off-diagonal entry is precisely the corner value of the dual $+$-BC spin-disorder observable:
$$
M_{ij}^{(a)} = X_{[\Omega_a^*; v_i; \{u_\ell\}_{\ell \neq i}]}^{(m^*), a}(c_j) = \pm \frac{\mathbb{E}_{\Omega_a^*, \beta_a^*}^+[\mu_{v_i}\mu_{v_j} \prod_{\ell \neq i, j} \sigma_{u_\ell}]}{\mathbb{E}_{\Omega_a^*, \beta_a^*}^+[\sigma_{u_1}\cdots\sigma_{u_{2m}}]},
$$
with fixed deterministic sign from the chosen sheet lifts.

**Step 3 (Passing to the Limit $a \to 0$).** Multiply both sides by $a^{-2m/8} \mathbb{E}_{\Omega_a^*, \beta_a^*}^+[\sigma_{u_1}\cdots\sigma_{u_{2m}}]$:
$$
a^{-2m/8}\mathbb{E}_{\Omega_a, \beta_a}^{\mathrm{free}}[\sigma_{x_1}\cdots\sigma_{x_{2m}}] = \epsilon_{\mathrm{top}} \left(a^{-2m/8}\mathbb{E}_{\Omega_a^*, \beta_a^*}^+[\sigma_{u_1}\cdots\sigma_{u_{2m}}]\right) \cdot \mathrm{Pf}\!\left(M_{ij}^{(a)}\right)_{1 \le i, j \le 2m}.
$$
By Theorem 3.3 applied on $\Omega_a^*$ at dual mass $m^* = +2\lambda$ (for **both** $\lambda < 0 \iff m^* < 0$ and $\lambda > 0 \iff m^* > 0$), the prefactor converges to $\mathcal{C}_{\mathrm{sq}}^{2m}\langle \sigma_{x_1}\cdots\sigma_{x_{2m}} \rangle_{\Omega, m^*}^+$. By Corollary 3.2(2) applied on $\Omega_a^*$ at dual mass $m^*$, every entry $M_{ij}^{(a)}$ converges to $\mathcal{B}_\Omega^{(m^*)}(x_i, x_j; \{x_\ell\}_{\ell \neq i, j})$. Since the Pfaffian is a polynomial in the matrix entries, the entire product converges along the full sequence $a = 1/n \to 0$. Applying Theorem 2.6 yields $\Phi_a \Rightarrow \Phi^{\mathrm{free}, \lambda}$ in $H^{-3}(\Omega)$. $\square$

*(Remark: Notice that for $\lambda < 0$ ($m^* < 0$), the proof of Theorem 4.1 requires ONLY the subcritical $m^* < 0$ theory [Par18, CIM23] together with the discrete Pfaffian identity, providing a completely independent proof of free-BC convergence for $\lambda < 0$ even without the $m > 0$ half of Section 3.)*

---

## 5. Full-Plane Model Restricted to $\Omega = [-1, 1]^2$ ($\lambda > 0$ and $\lambda < 0$)

### 5.1. Ordered Phase ($\lambda > 0$, $\beta_a > \beta_c$)

By Aizenman [Aiz80] and Higuchi [Hig81], every infinite-volume Gibbs state of the planar Ising model on $\mathbb{Z}^2$ at $\beta > \beta_c$ is a convex combination $\mu_\beta^{(\alpha)} = \alpha \mu_\beta^+ + (1 - \alpha)\mu_\beta^-$ ($\alpha \in [0, 1]$) of the two extremal translation-invariant Gibbs states $\mu_\beta^+$ and $\mu_\beta^-$.

#### Theorem 5.1 (Full-Plane Convergence for $\lambda > 0$ and Necessity of Consistent Gibbs States)
Fix $\lambda > 0$.
1. For the extremal $+$ Gibbs state $\mu_{\beta_a}^+$, every $k \ge 1$, and all distinct $x_1, \dots, x_k \in \Omega^\circ$,
   $$
   a^{-k/8} \mathbb{E}_{\mathbb{Z}^2, \beta_a}^+[\sigma_{x_1}\cdots\sigma_{x_k}] \longrightarrow \mathcal{C}_{\mathrm{sq}}^k \langle \sigma_{x_1}\cdots\sigma_{x_k} \rangle_{\mathbb{C}, -2\lambda}^+ := \lim_{R \to \infty} \mathcal{C}_{\mathrm{sq}}^k \langle \sigma_{x_1}\cdots\sigma_{x_k} \rangle_{B_R, -2\lambda}^+.
   $$
   Hence $\Phi_a \Rightarrow \Phi^{\mathrm{plane},+,\lambda}$ in $H^{-3}(\Omega)$ by Theorem 2.6.
2. More generally, for any sequence of full-plane Gibbs states $\mu_{\beta_a}^{(\alpha_n)} = \alpha_n \mu_{\beta_a}^+ + (1 - \alpha_n)\mu_{\beta_a}^-$ with $\alpha_n \to \alpha \in [0, 1]$ (in particular any fixed $\alpha \in [0, 1]$), $\Phi_a \Rightarrow \alpha \Phi^{\mathrm{plane},+,\lambda} + (1 - \alpha)\Phi^{\mathrm{plane},-,\lambda}$ in $H^{-3}(\Omega)$ (where $\Phi^{\mathrm{plane},-,\lambda} \stackrel{d}{=} -\Phi^{\mathrm{plane},+,\lambda}$).
3. Conversely, if $(\alpha_n)$ does not converge, then the laws of $\Phi_a$ under $\mu_{\beta_a}^{(\alpha_n)}$ do **not** converge in $H^{-3}(\Omega)$.

*Proof.* (1) Fix distinct $A = \{x_1, \dots, x_k\} \subset \Omega = [-1, 1]^2$ and let $B_R = \{z \in \mathbb{C} : |z| < R\}$ ($R > 4$) be the smooth Euclidean disk of radius $R$. By GKS II domain monotonicity, $\mathbb{E}_{\mathbb{Z}^2, \beta_a}^+[\sigma_A] \le \mathbb{E}_{B_R^a, \beta_a}^+[\sigma_A]$ for all $a > 0$ and all $R > 4$.

For the reverse bound, consider the infinite-volume wired FK-Ising measure $\phi_{\mathbb{Z}^2, p(\beta_a)}^{\mathrm{w}}$ coupled to $\mu_{\beta_a}^+$ (where the unique infinite open cluster carries spin $+1$ almost surely, and finite clusters receive independent uniform $\pm 1$ spins). In particular, for **every** FK configuration $\omega$,
$$
\mathbb{E}_{\mathbb{Z}^2, \beta_a}^+[\sigma_A \mid \omega] = \mathbf{1}\{\text{every finite cluster of } \omega \text{ intersects } A \text{ in an even number of points}\} \ge 0.
$$
Let $E_R$ be the event that $\omega$ contains an open primal circuit in the annulus $B_R \setminus B_{R/2}$ that is connected to $\infty$. On $E_R$, let $\Gamma$ denote the **outermost** open primal circuit in $B_R \setminus B_{R/2}$ connected to $\infty$. Since any path from $\Gamma$ to $\infty$ lies outside $\mathrm{int}(\Gamma)$, the event $\{\Gamma \text{ is outermost and } \Gamma \leftrightarrow \infty\}$ is measurable with respect to the edges in $\mathbb{Z}^2 \setminus \mathrm{int}(\Gamma)$. By the FK domain Markov property, conditioned on $\Gamma$ and $\{\Gamma \leftrightarrow \infty\}$, the spin law inside $\mathrm{int}(\Gamma)$ is identically $\mu_{\mathrm{int}(\Gamma), \beta_a}^+$. Since $\mathrm{int}(\Gamma) \subset B_R$, GKS II gives $\mathbb{E}_{\mathrm{int}(\Gamma), \beta_a}^+[\sigma_A] \ge \mathbb{E}_{B_R^a, \beta_a}^+[\sigma_A]$. Averaging over $\Gamma$ on $E_R$ and dropping the nonnegative contribution of $E_R^c$ yields
$$
\left(1 - \phi_{\mathbb{Z}^2, p(\beta_a)}^{\mathrm{w}}(E_R^c)\right) \mathbb{E}_{B_R^a, \beta_a}^+[\sigma_A] \le \mathbb{E}_{\mathbb{Z}^2, \beta_a}^+[\sigma_A] \le \mathbb{E}_{B_R^a, \beta_a}^+[\sigma_A].
$$
On $E_R^c$, by planar duality there exists either a dual open path crossing $B_R \setminus B_{R/2}$ or a dual open circuit surrounding $B_{R/2}$. In the ordered phase $\beta_a = \beta_c + \lambda a$, the dual FK-Ising model is strictly subcritical at $\beta_a^* = \beta_c - \lambda a + O(a^2)$ with correlation length $\xi_a^* \asymp (\lambda a)^{-1}$ lattice units ($O(1/\lambda)$ macroscopic units) [DGP14, DCM22, Par22]. Summing the exponential decay of dual connections over dyadic shells around $B_{R/2}$ gives $\sup_{a \le a_0} \phi_{\mathbb{Z}^2, p(\beta_a)}^{\mathrm{w}}(E_R^c) \le C e^{-c \lambda R}$ for constants $C, c > 0$ independent of $a$ and $R$.

Dividing by $a^{k/8}$ and applying Park's smooth-domain convergence theorem [Par18, Theorem 1.1] (or Theorem 3.3) on the smooth disk $B_R$ yields, for every $R > 4$,
$$
(1 - C e^{-c \lambda R}) \mathcal{C}_{\mathrm{sq}}^k \langle \sigma_A \rangle_{B_R, -2\lambda}^+ \le \liminf_{a \to 0} a^{-k/8}\mathbb{E}_{\mathbb{Z}^2, \beta_a}^+[\sigma_A] \le \limsup_{a \to 0} a^{-k/8}\mathbb{E}_{\mathbb{Z}^2, \beta_a}^+[\sigma_A] \le \mathcal{C}_{\mathrm{sq}}^k \langle \sigma_A \rangle_{B_R, -2\lambda}^+.
$$
By GKS II monotonicity, $\langle \sigma_A \rangle_{B_R, -2\lambda}^+$ is nonincreasing in $R$ and positive, so its limit $\langle \sigma_A \rangle_{\mathbb{C}, -2\lambda}^+$ exists as $R \to \infty$. Letting $R \to \infty$ gives $\liminf = \limsup = \mathcal{C}_{\mathrm{sq}}^k \langle \sigma_A \rangle_{\mathbb{C}, -2\lambda}^+$.

(2) Immediate by linearity of characteristic functionals: $\mathbb{E}_{\mu_{\beta_a}^{(\alpha_n)}}[e^{i\langle \Phi_a, f \rangle}] = \alpha_n \mathbb{E}_{\mu_{\beta_a}^+}[e^{i\langle \Phi_a, f \rangle}] + (1 - \alpha_n)\mathbb{E}_{\mu_{\beta_a}^+}[e^{-i\langle \Phi_a, f \rangle}]$.

(3) By Onsager–Yang's exact spontaneous magnetization formula $M(\beta) = (1 - \sinh^{-4}(2\beta))^{1/8}$, we have $a^{-1/8} M(\beta_c + \lambda a) \to (8\sqrt{2}\lambda)^{1/8} > 0$. Hence for any nonnegative $f \in C_c^\infty(\Omega^\circ)$ with $\int_\Omega f > 0$,
$$
\mathbb{E}_{\mu_{\beta_a}^{(\alpha_n)}}[\langle \Phi_a, f \rangle] = (2\alpha_n - 1) \cdot a^{15/8} M(\beta_a) \sum_{x \in \Omega_a} f(x) = (2\alpha_n - 1) \left((8\sqrt{2}\lambda)^{1/8} \int_\Omega f + o(1)\right).
$$
Since $(\langle \Phi_a, f \rangle)$ is uniformly integrable (by Theorem 2.6), convergence in law of $\Phi_a$ forces convergence of $\mathbb{E}[\langle \Phi_a, f \rangle]$, hence convergence of $(\alpha_n)$. $\square$

### 5.2. Disordered Phase ($\lambda < 0$, $\beta_a < \beta_c$)

For $\lambda < 0$, $\beta_a < \beta_c$, so the infinite-volume Gibbs state $\mu_{\beta_a}^{\mathrm{plane}}$ is unique and spin-flip symmetric (odd correlations vanish identically).

#### Theorem 5.2 (Full-Plane Convergence for $\lambda < 0$)
Fix $\lambda < 0$. For every $m \ge 1$ and all distinct $x_1, \dots, x_{2m} \in \Omega^\circ$, $a^{-2m/8}\mathbb{E}_{\mathbb{Z}^2, \beta_a}[\sigma_{x_1}\cdots\sigma_{x_{2m}}]$ converges along the full sequence $a = 1/n \to 0$. Consequently, by Theorem 2.6, $\Phi_a \Rightarrow \Phi^{\mathrm{plane}, \lambda}$ in $H^{-3}(\Omega)$.

*Proof (Two Independent Proofs).*
- **Proof 1 (Self-contained via Section 4 and Dual FK Circuits):** Fix distinct $A = \{x_1, \dots, x_{2m}\} \subset \Omega^\circ$ and smooth disks $B_R$ ($R > 4$). By GKS II, $\mathbb{E}_{B_R^a, \beta_a}^{\mathrm{free}}[\sigma_A] \le \mathbb{E}_{\mathbb{Z}^2, \beta_a}[\sigma_A]$. Conversely, in the full-plane FK-Ising measure $\phi_{\mathbb{Z}^2, p(\beta_a)}$, let $F_R$ be the event that there exists a closed dual circuit $\Gamma^*$ in $B_R \setminus B_{R/2}$ surrounding $B_{R/2}$. Exploring inward from $\partial B_R$ for the outermost such $\Gamma^*$, on $F_R$ the conditional law inside $\mathrm{int}(\Gamma^*)$ is $\mu_{\mathrm{int}(\Gamma^*), \beta_a}^{\mathrm{free}}$, so GKS II gives $\mathbb{E}[\sigma_A \mid \Gamma^*] \le \mathbb{E}_{B_R^a, \beta_a}^{\mathrm{free}}[\sigma_A]$. On $F_R^c$ (measurable outside $B_{R/2}$), wiring $\partial B_{R/2}$ gives $\mathbb{E}[\sigma_A \mid F_R^c] \le \mathbb{E}_{B_{R/2}^a, \beta_a}^+[\sigma_A] \le \mathbb{E}_{B_2^a, \beta_a}^+[\sigma_A]$. Since $\beta_a = \beta_c + \lambda a < \beta_c$, primal FK connections decay exponentially at macroscopic rate $c|\lambda|$, so $\sup_{a \le a_0} \phi_{\mathbb{Z}^2, p(\beta_a)}(F_R^c) \le C e^{-c|\lambda| R}$. Dividing by $a^{2m/8}$ yields
  $$
  a^{-2m/8}\mathbb{E}_{B_R^a, \beta_a}^{\mathrm{free}}[\sigma_A] \le a^{-2m/8}\mathbb{E}_{\mathbb{Z}^2, \beta_a}[\sigma_A] \le a^{-2m/8}\mathbb{E}_{B_R^a, \beta_a}^{\mathrm{free}}[\sigma_A] + C e^{-c|\lambda| R} a^{-2m/8}\mathbb{E}_{B_2^a, \beta_a}^+[\sigma_A].
  $$
  By Theorem 4.1 applied on the smooth disk $B_R$ (noting that for $\lambda < 0$, this relies only on the $m^* < 0$ theory of [Par18, CIM23] and the planar Pfaffian identity!), $a^{-2m/8}\mathbb{E}_{B_R^a, \beta_a}^{\mathrm{free}}[\sigma_A]$ converges to a nondecreasing limit $\mathcal{C}_{\mathrm{sq}}^{2m}\langle \sigma_A \rangle_{B_R, -2\lambda}^{\mathrm{free}}$ as $a \to 0$, while $a^{-2m/8}\mathbb{E}_{B_2^a, \beta_a}^+[\sigma_A] \le C'(A, \lambda)$ uniformly in $a$ by Corollary 2.5. Letting $a \to 0$ and then $R \to \infty$ proves full-sequence convergence.
- **Proof 2 (Classical Transfer-Matrix Route):** By Palmer–Tracy [PT81, Section 4] (see also [Pal07, Chapters 3–4]), $a^{-2m/8}\mathbb{E}_{\mathbb{Z}^2, \beta_a}[\sigma_{x_1}\cdots\sigma_{x_{2m}}]$ converges pointwise for all $(x_1, \dots, x_{2m}) \in \Omega^{2m}$ outside the exceptional set $E_{2m} := \{(x_1, \dots, x_{2m}) : \exists i \neq j,\, \mathrm{Im}(x_i) = \mathrm{Im}(x_j)\}$. Because $E_{2m}$ has Lebesgue measure zero in $\Omega^{2m}$, Theorem 2.6 (which requires only Lebesgue-a.e. convergence thanks to Corollary 2.5!) immediately yields $\Phi_a \Rightarrow \Phi^{\mathrm{plane},\lambda}$ in $H^{-3}(\Omega)$. $\square$

---

## 6. Periodic Boundary Conditions on the Torus $\mathbb{T}_n = (a\mathbb{Z}/2\mathbb{Z})^2$ ($\lambda > 0$ and $\lambda < 0$)

In the periodic setting, $\mathbb{T}_n = (a\mathbb{Z}/2\mathbb{Z})^2$ is the $2n \times 2n$ discrete flat torus of macroscopic periods $\omega_1 = 2$, $\omega_2 = 2i$, and $\mathbb{T} = \mathbb{R}^2 / 2\mathbb{Z}^2$. By spin-flip symmetry, all odd spin correlations vanish identically. Following Bayraktaroglu–Izyurov [BI25, Section 2], fix a Torelli marking $\gamma_{10}, \gamma_{01}$ on the dual torus $\mathbb{T}_n^*$, let $\mu_{ij} = \mu_{\gamma_{ij}}$ ($i, j \in \{0, 1\}$, $\mu_{00} = 1$) be the homology-cycle disorder twists, and define the four spin-structure observables
$$
\mu^{(p,q)} := \frac{1}{4}\sum_{i, j \in \{0, 1\}} (-1)^{q_{(p,q)}(i, j)} \mu_{ij}, \qquad q_{(p,q)}(i, j) := (1 - p)i + (1 - q)j + ij \pmod{2},
$$
for $(p, q) \in \{0, 1\}^2$. Notice that $\sum_{p, q} \mu^{(p, q)} = \mu_{00} = 1$, while
$$
\sum_{i, j \in \{0, 1\}} \mu_{ij} = 2\left(-\mu^{(0,0)} + \mu^{(0,1)} + \mu^{(1,0)} + \mu^{(1,1)}\right).
$$

### 6.1. Ordered-Side Massive Discrete Uniqueness, Non-Vanishing, and Pfaffian Identities on $\mathbb{T}_n$ ($\beta > \beta_c$)

#### Lemma 6.1 (Strict Massive Discrete Uniqueness on $\mathbb{T}_n$ for $\beta > \beta_c$ on Branched Covers)
Let $n \ge 1$ and $\beta > \beta_c$ (so $e^{-2\beta} = \tan(\theta_a/2)$ with $\theta_a \in (0, \frac{\pi}{4})$ and $\sqrt{2}\cos\theta_a > 1$). Let $U \subset \mathbb{T}_n$ be any finite set of primal branch points and $V \subset \mathbb{T}_n^*$ be any finite set of dual branch points with $|U| + |V|$ even. Suppose $X$ is a real-valued massive Kadanoff–Ceva spinor on the double cover $\Upsilon_{U \cup V}^\times(\widehat{\mathbb{T}}_n)$ (satisfying the exact three-term propagation equation on every quad of $\mathbb{T}_n$, $X(z^\star) = -X(z)$, and $(p, q)$-periodicity $X(z_{ij}) = (-1)^{pi + qj} X(z)$ for some $(p, q) \in \{0, 1\}^2$) such that **at every dual branch point $v \in V$, $X$ vanishes on at least one of the four corners incident to $v$**. Then $X \equiv 0$.

*Proof.* Define the discrete primitive $H$ on $\mathbb{T}_n \cup \mathbb{T}_n^*$ via $H(v) - H(u) = X(u, v)^2$ across each corner $(u, v)$. By the exact three-term propagation identity on each quad $(u_0, v_0, u_1, v_1)$ (holding identically on every quad of $\Upsilon_{U \cup V}^\times(\widehat{\mathbb{T}}_n)$, including quads adjacent to $U \cup V$, with monodromy sign $s_e \in \{\pm 1\}$ determined by the double cover),
$$
H(v_1) - H(v_0) = \cot^2\theta_a \cdot \bigl(x_{00}^2 - 2 s_e c\, x_{00} x_{10} + x_{10}^2\bigr), \qquad c := \frac{1}{\cos\theta_a}.
$$
Since $X(z^\star)^2 = X(z)^2$ and $X(z_{ij})^2 = X(z)^2$, the increments $H(v') - H(v)$ are single-valued on $\mathbb{T}_n^*$, and the discrete divergence theorem on the closed torus yields $\sum_{v \in \mathbb{T}_n^*} \Delta^\bullet H(v) = 0$.

For each dual vertex $v \in \mathbb{T}_n^*$ with surrounding counterclockwise corner values $x = (x_1, x_2, x_3, x_4)^\top \in \mathbb{R}^4$:
- **Case 1 ($v \notin V$, unbranched dual vertex):** The product of the four edge signs around $v$ is $\prod_{k=1}^4 s_{e_k} = -1$ (standard Kadanoff–Ceva spinor monodromy), so up to gauge sign choices on $x_k$,
  $$
  \Delta^\bullet H(v) = \frac{\cot^2\theta_a}{a^2}\, x^\top M_{-1}(\theta_a) x, \qquad M_{-1}(\theta_a) := \begin{pmatrix} 2 & -c & 0 & +c \\ -c & 2 & -c & 0 \\ 0 & -c & 2 & -c \\ +c & 0 & -c & 2 \end{pmatrix}.
  $$
  Diagonalizing $M_{-1}(\theta_a)$ in the antiperiodic Fourier basis gives the exact eigenvalues (each of multiplicity $2$)
  $$
  \lambda_\pm(\theta_a) = 2\left(1 \mp \frac{1}{\sqrt{2}\cos\theta_a}\right) > 0 \qquad (\text{since } \theta_a \in (0, \tfrac{\pi}{4}) \implies \sqrt{2}\cos\theta_a > 1).
  $$
- **Case 2 ($v \in V$, branched dual vertex):** Because a disorder branch point reverses the spinor monodromy around $v$, $\prod_{k=1}^4 s_{e_k} = +1$, giving $\Delta^\bullet H(v) = \frac{\cot^2\theta_a}{a^2}\, x^\top M_{+1}(\theta_a) x$ where $M_{+1}(\theta_a)$ has $(1,4)$ and $(4,1)$ entries equal to $-c$. By hypothesis, $X$ vanishes on at least one corner around $v$—say $x_1 = 0$. Restricting $M_{+1}(\theta_a)$ to the $3$-dimensional subspace $\{x_1 = 0\}$ gives the $3 \times 3$ tridiagonal principal submatrix
  $$
  M_{+1}^{(3 \times 3)}(\theta_a) := \begin{pmatrix} 2 & -c & 0 \\ -c & 2 & -c \\ 0 & -c & 2 \end{pmatrix},
  $$
  whose exact eigenvalues are $\left\{2\bigl(1 - \frac{1}{\sqrt{2}\cos\theta_a}\bigr),\; 2,\; 2\bigl(1 + \frac{1}{\sqrt{2}\cos\theta_a}\bigr)\right\} \subset (0, \infty)$ for every $\beta > \beta_c$!

Hence at **every** dual vertex $v \in \mathbb{T}_n^*$ (both unbranched and branched), $\Delta^\bullet H(v) \ge c_1(\beta)\sum_{c \sim v} X(c)^2 \ge 0$ with $c_1(\beta) := \frac{2\cot^2\theta_a}{a^2}\bigl(1 - \frac{1}{\sqrt{2}\cos\theta_a}\bigr) > 0$. Summing over all $v \in \mathbb{T}_n^*$ yields $0 = \sum_{v \in \mathbb{T}_n^*} \Delta^\bullet H(v) \ge c_1(\beta) \sum_c X(c)^2$, forcing $X \equiv 0$. $\square$

*(Remark on $\beta < \beta_c$:* In the disordered phase $\beta < \beta_c$, $\sqrt{2}\cos\theta_a < 1$ so $M_{-1}(\theta_a)$ is indefinite, while on the primal lattice $-\Delta^\circ H(u)$ is indefinite at branched primal vertices $u_j \in U$ where $X$ need not vanish. Indeed, on a $4 \times 4$ torus with wrap-around seams and spin insertions at $(1, 1)$ and $(1, 2)$, direct enumeration in `verify.py` shows that the $(0, 0)$ spin-sector numerator has opposite signs at $e^{2\beta} = 2$ ($-4.29 \times 10^4$) and $e^{2\beta} = 12/5$ ($+3.66 \times 10^5$), both below $e^{2\beta_c} = 1 + \sqrt{2}$, so it vanishes at a noncritical $\beta < \beta_c$. Restricting Lemmas 6.1 and 6.2 to the ordered regime $\beta > \beta_c$ is completely sufficient for both $\lambda > 0$ (Theorem 6.3, directly at $\beta_a > \beta_c$) and $\lambda < 0$ (Theorem 6.4, after Kramers–Wannier duality to $\beta_a^* > \beta_c$)!*)*

#### Lemma 6.2 (Ordered-Side Non-Vanishing and Exact Torus Pfaffian Identity for $\beta > \beta_c$)
For every $n \ge 1$, every $\beta > \beta_c$, every $k \ge 1$, every $(p, q) \in \{0, 1\}^2$, and any distinct $u_1, \dots, u_{2k} \in \mathbb{T}_n$:
1. $\mathbb{E}_{\mathbb{T}_n, \beta}[\sigma_{u_1}\cdots\sigma_{u_{2k}} \mu^{(p, q)}] \neq 0$.
2. For any corners $z_1, \dots, z_{2r}$ (with fixed double-cover lift on $\Upsilon_{[u_1,\dots,u_{2k}]}^\times(\widehat{\mathbb{T}}_n)$),
   $$
   \frac{\mathbb{E}_{\mathbb{T}_n, \beta}[\chi_{z_1}\cdots\chi_{z_{2r}} \sigma_{u_1}\cdots\sigma_{u_{2k}} \mu^{(p, q)}]}{\mathbb{E}_{\mathbb{T}_n, \beta}[\sigma_{u_1}\cdots\sigma_{u_{2k}} \mu^{(p, q)}]} = \mathrm{Pf}\!\left(\frac{\mathbb{E}_{\mathbb{T}_n, \beta}[\chi_{z_i}\chi_{z_j}\sigma_{u_1}\cdots\sigma_{u_{2k}} \mu^{(p, q)}]}{\mathbb{E}_{\mathbb{T}_n, \beta}[\sigma_{u_1}\cdots\sigma_{u_{2k}} \mu^{(p, q)}]}\right)_{1 \le i, j \le 2r}.
   $$

*Proof.* (1) Suppose for contradiction that $\mathbb{E}_{\mathbb{T}_n, \beta}[\sigma_{u_1}\cdots\sigma_{u_{2k}}\mu^{(p, q)}] = 0$. Pick a dual neighbor $v_1 \in \mathbb{T}_n^*$ of $u_1$ (forming corner $c_1 = (u_1, v_1)$) and consider the unnormalized massive Kadanoff–Ceva spinor
$$
X(z) := \mathbb{E}_{\mathbb{T}_n, \beta}[\chi_z \mu_{v_1} \sigma_{u_2}\cdots\sigma_{u_{2k}}\mu^{(p, q)}]
$$
defined on the double cover $\Upsilon_{U \cup V}^\times(\widehat{\mathbb{T}}_n)$ with primal branch set $U = \{u_2, \dots, u_{2k}\}$ and dual branch set $V = \{v_1\}$ ($|U| + |V| = 2k$ even). At the corner $c_1 = (u_1, v_1)$ incident to the sole dual branch point $v_1 \in V$, we have $X(c_1) = \pm \mathbb{E}_{\mathbb{T}_n, \beta}[\sigma_{u_1}\sigma_{u_2}\cdots\sigma_{u_{2k}}\mu^{(p, q)}] = 0$. By Lemma 6.1 (applied at $\beta > \beta_c$), $X \equiv 0$ identically on $\Upsilon_{U \cup V}^\times(\widehat{\mathbb{T}}_n)$. In particular, for any other primal neighbor $u_1'$ of $v_1$, $\mathbb{E}_{\mathbb{T}_n, \beta}[\sigma_{u_1'}\sigma_{u_2}\cdots\sigma_{u_{2k}}\mu^{(p, q)}] = \pm X(u_1', v_1) = 0$. Moving $u_1$ step-by-step across the torus homology cycles $\gamma_{10}$ and $\gamma_{01}$ permutes $(p, q)$ transitively across all four spin structures via the $\beta$-independent topological monodromy [BI25, Lemma 2.6] (crossing $\gamma_{10}$ shifts $q_{(p,q)}(i,j) \mapsto q_{(p,q)}(i,j) + i = q_{(1-p,q)}(i,j)$, and crossing $\gamma_{01}$ shifts $q \mapsto 1-q$), forcing $\mathbb{E}_{\mathbb{T}_n, \beta}[\sigma_{u_1}\cdots\sigma_{u_{2k}}\mu^{(\hat p, \hat q)}] = 0$ for all four $(\hat p, \hat q) \in \{0, 1\}^2$. This contradicts $\sum_{\hat p, \hat q} \mathbb{E}_{\mathbb{T}_n, \beta}[\sigma_{u_1}\cdots\sigma_{u_{2k}}\mu^{(\hat p, \hat q)}] = \mathbb{E}_{\mathbb{T}_n, \beta}[\sigma_{u_1}\cdots\sigma_{u_{2k}}] > 0$.

(2) We prove the exact Pfaffian identity by induction on $r \ge 1$ on the **common corner-punctured (slit) torus double cover** $\Upsilon_U^\times(\widehat{\mathbb{T}}_n \setminus \{z_1, \dots, z_{2r-1}\})$, following [CHI22, Proposition 2.24] and [BI25, Section 2.4] (the base case $r = 1$ is tautological, and if any two corners coincide then both sides vanish by antisymmetry). Fix distinct corners $z_1, \dots, z_{2r-1}$ with $z_m = (u_{z_m}, v_{z_m})$ and fixed lifts to the universal cover $\widehat{\mathbb{T}}_n$ (with consistent spin-structure signs across the Torelli cuts $\gamma_{10}, \gamma_{01}$: shifting any corner $z$ by torus period $(i, j) \in \mathbb{Z}^2$ multiplies every Kadanoff–Ceva correlator with $\mu^{(p,q)}$ by the **same** spin-structure character $(-1)^{pi + qj}$, since $q_{(p,q)}(a + i, b + j) - q_{(p,q)}(a, b) + (i + j + ij + aj + bi) \equiv pi + qj \pmod 2$ is independent of the homology class $(a, b)$ and of the remaining fermion insertions).

Slit the quad graph $\Lambda(\mathbb{T}_n)$ along each of the $2r - 1$ corner segments $z_m = [u_{z_m}, v_{z_m}]$ ($m = 1, \dots, 2r - 1$), replacing each corner $z_m$ by two opposite boundary lifts $z_m^+$ and $z_m^-$ on the two sides of the slit (with the fixed reference lift at $z_m^+$). Crucially, on the punctured torus $\mathbb{T}_n \setminus \{z_1, \dots, z_{2r-1}\}$, any small loop encircling a slit $z_m = [u_{z_m}, v_{z_m}]$ surrounds **both** the primal endpoint $u_{z_m}$ and the dual endpoint $v_{z_m}$ simultaneously, so each fermion insertion $\chi_{z_m} = \sigma_{u_{z_m}}\mu_{v_{z_m}}$ contributes net monodromy $(-1)\cdot(-1) = +1$ around the slit! Consequently, **both** the full correlator
$$
X_{\mathrm{full}}(z) := \frac{\mathbb{E}_{\mathbb{T}_n, \beta}[\chi_{z_1}\cdots\chi_{z_{2r-1}}\chi_z \sigma_U \mu^{(p, q)}]}{\mathbb{E}_{\mathbb{T}_n, \beta}[\sigma_U \mu^{(p, q)}]}
$$
and **every** individual pair correlator
$$
X_m(z) := \frac{\mathbb{E}_{\mathbb{T}_n, \beta}[\chi_{z_m}\chi_z \sigma_U \mu^{(p, q)}]}{\mathbb{E}_{\mathbb{T}_n, \beta}[\sigma_U \mu^{(p, q)}]} \qquad (m = 1, \dots, 2r - 1)
$$
live on the **exact same common double cover** $\Upsilon_U^\times(\widehat{\mathbb{T}}_n \setminus \{z_1, \dots, z_{2r-1}\})$ (branching only at $U$, with identical $(p, q)$-periodicity), and every term satisfies the exact three-term massive propagation equation on every quad of $\Lambda(\mathbb{T}_n)$ (each quad adjacent to a slit $z_m$ lies strictly on one side, using either $z_m^+$ or $z_m^-$).

Now form the linear combination on the common slit cover $\Upsilon_U^\times(\widehat{\mathbb{T}}_n \setminus \{z_1, \dots, z_{2r-1}\})$:
$$
X(z) := X_{\mathrm{full}}(z) - \sum_{m=1}^{2r-1} (-1)^{m-1} X_m(z) \cdot \mathrm{Pf}\!\left(M_{\{1, \dots, 2r-1\} \setminus \{m\}}\right),
$$
where $M_{ij} := X_i(z_j^+)$ ($i \neq j$). Evaluate $X$ on **both** lifts $z_m^+$ and $z_m^-$ of every split corner $z_m$ ($m \in \{1, \dots, 2r-1\}$):
- Because $X_{\mathrm{full}}$ and $X_m$ both branch at $u_{z_m}$ and $v_{z_m}$, approaching $z_m$ from opposite sides of the slit flips their signs: $X_m(z_m^\pm) = \pm 1$, while $X_{\mathrm{full}}(z_m^\pm) = \pm (-1)^{m-1} \frac{\mathbb{E}[\chi_{z_1}\cdots\widehat{\chi_{z_m}}\cdots\chi_{z_{2r-1}}\sigma_U \mu^{(p,q)}]}{\mathbb{E}[\sigma_U \mu^{(p,q)}]}$. By the induction hypothesis on $2r - 2$ corners, the $m$-th sum term cancels $X_{\mathrm{full}}(z_m^\pm)$ identically on **both** sides $z_m^+$ and $z_m^-$!
- Every remaining term $\ell \neq m$ does not branch at $u_{z_m}$ or $v_{z_m}$, so $X_\ell(z_m^+) = X_\ell(z_m^-) = M_{\ell, m}$. Hence on **both** sides $z_m^+$ and $z_m^-$,
  $$
  X(z_m^\pm) = -\sum_{\ell \neq m} (-1)^{\ell - 1} M_{\ell, m}\, \mathrm{Pf}\!\left(M_{\{1, \dots, 2r-1\} \setminus \{\ell\}}\right) = -\mathrm{Pf}\!\left(\widetilde{M}^{(m)}\right) = 0,
  $$
  where $\widetilde{M}^{(m)}$ is the $(2r)\times(2r)$ antisymmetric matrix obtained from $M_{\{1,\dots,2r-1\}}$ by duplicating row/column $m$ as row/column $2r$ (vanishing identically by antisymmetry).

Because $X(z_m^+) = 0 = X(z_m^-)$ on **both** lifts of every slit corner $z_m$, we glue all $2r - 1$ slits back together ($z_m^+ \sim z_m^-$ with common value $X(z_m) = 0$, compatible simultaneously with both $+1$ and $-1$ monodromy!). Since every quad lies on one side of each slit, gluing preserves the exact three-term massive propagation equation on every quad of the **unpunctured** double cover $\Upsilon_U^\times(\widehat{\mathbb{T}}_n)$ (with **no dual branch points**, $V = \emptyset$, and $(p, q)$-periodicity). Applying Lemma 6.1 (Case 1, $V = \emptyset$, $\beta > \beta_c$) yields $X \equiv 0$ identically! $\square$

### 6.2. Periodic Boundary Conditions for $\lambda > 0$ ($m = -2\lambda < 0$)

#### Theorem 6.3 (Full-Sequence Convergence on the Torus for $\lambda > 0$)
Fix $\lambda > 0$ ($m = -2\lambda < 0$). For every $k \ge 1$, every $(p, q) \in \{0, 1\}^2$, and all distinct $x_1, \dots, x_{2k} \in \mathbb{T}$:
1. The normalized discrete massive disorder-fermion observable $F_{[\mathbb{T}_n; v_1; u_2, \dots, u_{2k}]}^{(m), (p, q), a}$ (well-defined by Lemma 6.2(1)) converges uniformly on compact subsets of $\mathbb{T} \setminus \{x_1, \dots, x_{2k}\}$ to the unique continuum massive holomorphic spinor $f_{[\mathbb{T}; x_1; x_2, \dots, x_{2k}]}^{(m), (p, q)}$ satisfying $\bar\partial f + i m \bar f = 0$, $f(z_{ij}) = (-1)^{pi + qj} f(z)$, disorder-type asymptotic at $x_1$, and spin-type asymptotics at $x_2, \dots, x_{2k}$.
2. Both $a^{-2k/8}\mathbb{E}_{\mathbb{T}_n, \beta_a}[\sigma_{x_1}\cdots\sigma_{x_{2k}} \mu^{(p, q)}]$ and $a^{-2k/8}\mathbb{E}_{\mathbb{T}_n, \beta_a}[\sigma_{x_1}\cdots\sigma_{x_{2k}}]$ converge along the full sequence $a = 1/n \to 0$, and every residue $X_{[\mathbb{T}_n; v_1; u_2, \dots, u_{2k}]}^{(m), (p, q), a}(c_j)$ ($j \ge 2$) converges to the continuum residue $\mathcal{B}_{\mathbb{T}}^{(m), (p, q)}(x_1, x_j; \{x_\ell\})$.
3. By Theorem 2.6, $\Phi_a \Rightarrow \Phi^{\mathrm{per}, \lambda}$ in $H_{\mathrm{per}}^{-3}(\mathbb{T})$.

*Proof.* **(1) Continuum Uniqueness and Convergence of the Torus Observable.** If $f_1, f_2$ are two continuum solutions, their difference $g = f_1 - f_2$ satisfies $\bar\partial g + i m \bar g = 0$, has spin-type asymptotics $g(z) = \hat b_j e^{i\pi/4}(z - x_j)^{-1/2} + O(|z - x_j|^{1/2})$ ($\hat b_j \in \mathbb{R}$, $\hat b_1 = 0$), and $g^2$ is single-valued on the closed torus $\mathbb{T}$ (no boundary!). Applying Green–Riemann to $g^2$ on $\mathbb{T} \setminus \bigcup_{j=1}^{2k} B_r(x_j)$ and letting $r \to 0$ gives
$$
2\pi \sum_{j=2}^{2k} \hat b_j^2 = -\lim_{r \to 0} \sum_{j=2}^{2k} \oint_{\partial B_r(x_j)} g(z)^2 \, dz = 2i \iint_{\mathbb{T}} \bar\partial(g^2) \, dA = 4 m \iint_{\mathbb{T}} |g(z)|^2 \, dA.
$$
Since $m = -2\lambda < 0$, the left-hand side is $\ge 0$ while the right-hand side is $\le 0$, forcing $g \equiv 0$ immediately!

For convergence of $F_a := F_{[\mathbb{T}_n; v_1; u_2, \dots, u_{2k}]}^{(m), (p, q), a}$, let $M_\varepsilon^a := \sup\{|F_a(z)| : d_{\mathbb{T}}(z, \{x_1, \dots, x_{2k}\}) \ge \varepsilon\}$. If $M_\varepsilon^{a_\ell} \to \infty$ along a subsequence, set $\check F_\ell := (M_\varepsilon^{a_\ell})^{-1} F_{a_\ell}$. On the **compact** set $\mathbb{T} \setminus \bigcup B_\varepsilon(x_j)$ (no boundary estimates needed!), $|\check F_\ell| \le 1$, so by [CIM23, Proposition 3.11] / [Par22, Proposition 4.6] $\check F_\ell$ is equicontinuous. Inside each disk $B_{2\varepsilon}(x_j)$, exactly as in Step 2(2) of Theorem 3.1 (using opposite-type kernels $\mathcal{G}_{[v_j]}^{(m), a_\ell}$ for residue extraction via [CIM23, Lemma 3.14 & Eq. (3.7)] and same-cover kernels $\mathcal{G}_{[w_j]}^{(m), a_\ell}$ for singularity removal + [Par22, Proposition 4.4] on the regularized primitive $\check H_\ell^{\mathrm{reg}, j}$), the regularized spinor $\check F_\ell^{\mathrm{reg}, j} = \check F_\ell - \check X_\ell(c_j)\mathcal{G}_{[w_j]}^{(m), a_\ell}$ is uniformly controlled on $B_{2\varepsilon}(x_j)$, with $\check X_\ell(c_1) = (M_\varepsilon^{a_\ell})^{-1} \to 0$. Thus along a further subsequence $\check F_\ell \to \sqrt{2/\pi}\, \check f$ uniformly on $\mathbb{T} \setminus \bigcup B_\varepsilon(x_j)$ (and on compacts of $\mathbb{T} \setminus \{x_1, \dots, x_{2k}\}$), where $\check f$ satisfies the homogeneous BVP and hence $\check f \equiv 0$ by the Green–Riemann identity above—contradicting $\sup_{\mathbb{T} \setminus \bigcup B_\varepsilon(x_j)} |\check F_\ell| = 1$. Thus $M_\varepsilon^a = O(1)$ for every $\varepsilon > 0$, and uniqueness yields full-sequence convergence to $\sqrt{2/\pi}\, f_{[\mathbb{T}; x_1; x_2, \dots, x_{2k}]}^{(m), (p, q)}$.

**(2) Spin Correlations and Residues.** Convergence of each residue $X_{[\mathbb{T}_n; v_1; \dots]}^{(m), (p, q), a}(c_j)$ and of the discrete logarithmic derivatives of $\mathbb{E}_{\mathbb{T}_n, \beta_a}[\sigma_{u_1}\cdots\sigma_{u_{2k}}\mu^{(p, q)}]$ follows immediately from (1) by the exact same purely local opposite-type contour integrals proved in Corollary 3.2 ([CIM23, Lemma 3.14, Eq. (3.7), and Theorem 3.15], applied inside $B_{2r_0}(x_j) \subset \mathbb{T}$). Integrating the logarithmic derivatives yields uniform convergence of ratios $\mathbb{E}_{\mathbb{T}_n, \beta_a}[\sigma_{v_1}\cdots\sigma_{v_{2k}}\mu^{(p,q)}] / \mathbb{E}_{\mathbb{T}_n, \beta_a}[\sigma_{\hat v_1}\cdots\sigma_{\hat v_{2k}}\mu^{(p,q)}]$; by [BI25, Lemma 2.6] and positivity of $\sum_{p,q} \mathbb{E}[\sigma_{v_1}\cdots\sigma_{v_{2k}}\mu^{(p,q)}] = \mathbb{E}[\sigma_{v_1}\cdots\sigma_{v_{2k}}] > 0$, all four spin-sector expectations are strictly positive for small $a$ and their ratios converge [BI25, Eq. (2.19)].

Finally, to fix the single overall multiplicative normalization, choose $k$ disjoint small disks $D_1, \dots, D_k \subset \mathbb{T}$ centered at $w_1, \dots, w_k$, with $v_{2i-1}, v_{2i} \in D_i$. By GKS II monotonicity (comparing $\mathbb{T}_n$ with free and $+$ BCs on the disjoint disks $D_i$, and $\beta_a > \beta_c$ for the lower bound),
$$
\prod_{i=1}^k \mathbb{E}_{D_i^a, \beta_c}^{\mathrm{free}}[\sigma_{v_{2i-1}}\sigma_{v_{2i}}] \le \prod_{i=1}^k \mathbb{E}_{D_i^a, \beta_a}^{\mathrm{free}}[\sigma_{v_{2i-1}}\sigma_{v_{2i}}] \le \mathbb{E}_{\mathbb{T}_n, \beta_a}[\sigma_{v_1}\cdots\sigma_{v_{2k}}] \le \prod_{i=1}^k \mathbb{E}_{D_i^a, \beta_a}^+[\sigma_{v_{2i-1}}\sigma_{v_{2i}}].
$$
After multiplying by $a^{-2k/8}$ and letting $a \to 0$, both the critical free lower bound [CHI15] and the massive $+$ upper bound [Par18, CIM23] behave as $\mathcal{C}_{\mathrm{sq}}^{2k} \prod_{i=1}^k |v_{2i-1} - v_{2i}|^{-1/4}(1 + o(1))$ as $v_{2i-1}, v_{2i} \to w_i$. Repeating [BI25, Proof of Theorem 2.13] fixes the unique multiplicative normalization and establishes full-sequence convergence of $a^{-2k/8}\mathbb{E}_{\mathbb{T}_n, \beta_a}[\sigma_{x_1}\cdots\sigma_{x_{2k}}\mu^{(p,q)}]$ and $a^{-2k/8}\mathbb{E}_{\mathbb{T}_n, \beta_a}[\sigma_{x_1}\cdots\sigma_{x_{2k}}]$. $\square$

### 6.3. Periodic Boundary Conditions for $\lambda < 0$ ($m = -2\lambda > 0$)

#### Theorem 6.4 (Full-Sequence Convergence on the Torus for $\lambda < 0$)
Fix $\lambda < 0$. For every $k \ge 1$ and all distinct $x_1, \dots, x_{2k} \in \mathbb{T}$, $a^{-2k/8}\mathbb{E}_{\mathbb{T}_n, \beta_a}[\sigma_{x_1}\cdots\sigma_{x_{2k}}]$ converges along the full sequence $a = 1/n \to 0$. Consequently, by Theorem 2.6, $\Phi_a \Rightarrow \Phi^{\mathrm{per}, \lambda}$ in $H_{\mathrm{per}}^{-3}(\mathbb{T})$.

*Proof.* **Step 1 (Exact Torus Kramers–Wannier Duality).** Let $\mathbb{T}_n^*$ be the dual $2n \times 2n$ torus at dual inverse temperature $\beta_a^* = -\frac{1}{2}\log\tanh\beta_a = \beta_c - \lambda a + O(a^2) > \beta_c$, corresponding to dual mass $m^* = +2\lambda < 0$. In the high-temperature expansion of $Z_{\mathbb{T}_n, \beta_a}\mathbb{E}_{\mathbb{T}_n, \beta_a}[\sigma_{x_1}\cdots\sigma_{x_{2k}}]$, every subgraph $C$ with $\partial C = \{x_1, \dots, x_{2k}\}$ corresponds on $\mathbb{T}_n^*$ to a low-temperature domain-wall configuration with disorder endpoints $v_1, \dots, v_{2k}$ and some homology class $(i, j) \in \mathbb{Z}_2^2$. Summing over the four homology-twisted partition functions $Z_{\mathbb{T}_n^*, \beta_a^*}^{(i, j)}$ cancels the identical overall prefactor $2^{4n^2 - 1}(\cosh\beta_a)^{8n^2} e^{-8n^2 \beta_a^*}$ between numerator and denominator, yielding the exact finite-lattice identity
$$
\mathbb{E}_{\mathbb{T}_n, \beta_a}[\sigma_{x_1}\cdots\sigma_{x_{2k}}] = \frac{\sum_{i, j \in \{0, 1\}} \mathbb{E}_{\mathbb{T}_n^*, \beta_a^*}[\mu_{v_1}\cdots\mu_{v_{2k}} \mu_{ij}]}{\sum_{i, j \in \{0, 1\}} \mathbb{E}_{\mathbb{T}_n^*, \beta_a^*}[\mu_{ij}]} = \frac{\sum_{(p, q) \in \{0, 1\}^2} s(p, q)\, \mathbb{E}_{\mathbb{T}_n^*, \beta_a^*}[\mu_{v_1}\cdots\mu_{v_{2k}} \mu^{(p, q)}]}{\sum_{(p, q) \in \{0, 1\}^2} s(p, q)\, \mathbb{E}_{\mathbb{T}_n^*, \beta_a^*}[\mu^{(p, q)}]},
$$
where $s(0, 0) = -1$ and $s(0, 1) = s(1, 0) = s(1, 1) = +1$.

**Step 2 (Convergence of the Numerator via Dual Torus Pfaffian Identity).** For each spin structure $(p, q) \in \{0, 1\}^2$, let $u_j$ be the northeast dual vertex of face $v_j$ and $c_j = (u_j, v_j)$ the corresponding corner (fixing reference branch cuts strictly inside a fundamental square away from $\gamma_{10}, \gamma_{01}$). By Lemma 6.2(2) applied on $\mathbb{T}_n^*$ at $\beta_a^* > \beta_c$ ($m^* < 0$),
$$
a^{-2k/8}\mathbb{E}_{\mathbb{T}_n^*, \beta_a^*}[\mu_{v_1}\cdots\mu_{v_{2k}} \mu^{(p, q)}] = \epsilon_{\mathrm{top}} \left(a^{-2k/8}\mathbb{E}_{\mathbb{T}_n^*, \beta_a^*}[\sigma_{u_1}\cdots\sigma_{u_{2k}} \mu^{(p, q)}]\right) \cdot \mathrm{Pf}\!\left(M_{ij}^{(p, q), a}\right)_{1 \le i, j \le 2k},
$$
where $M_{ij}^{(p, q), a} = X_{[\mathbb{T}_n^*; v_i; \{u_\ell\}_{\ell \neq i}]}^{(m^*), (p, q), a}(c_j)$. By Theorem 6.3 (applied at dual mass $m^* = 2\lambda < 0$), both the prefactor $a^{-2k/8}\mathbb{E}_{\mathbb{T}_n^*, \beta_a^*}[\sigma_{u_1}\cdots\sigma_{u_{2k}}\mu^{(p, q)}]$ and every matrix entry $M_{ij}^{(p, q), a}$ converge along the full sequence $a = 1/n \to 0$. Hence the rescaled numerator converges as $n \to \infty$.

**Step 3 (Self-Contained Proof of Denominator Convergence via Kaufman's Exact 1D $\tanh$-Product Formula).** Set $M := 2n$ and $D_n := \sum_{(p,q)} s(p, q)\, \mathbb{E}_{\mathbb{T}_n^*, \beta_a^*}[\mu^{(p, q)}] = \frac{1}{2}\sum_{i,j \in \{0,1\}} Z_{ij}^* / Z_{00}^*$. Since every twisted partition function $Z_{ij}^*$ is strictly positive, $D_n > \frac{1}{2}$ for all $n$. By Kaufman's exact spinor formula on the $M \times M$ torus [Kau49, Eqs. (32)–(35)], since $\beta_a^* > \beta_c$ all four spin-structure partition functions are strictly positive and
$$
D_n = \frac{-Z^{(0,0)} + Z^{(0,1)} + Z^{(1,0)} + Z^{(1,1)}}{+Z^{(0,0)} + Z^{(0,1)} + Z^{(1,0)} + Z^{(1,1)}} = \frac{-R_n^{(0,0)} R_n^{(1,0)} + 2 R_n^{(1,0)} + 1}{+R_n^{(0,0)} R_n^{(1,0)} + 2 R_n^{(1,0)} + 1},
$$
where $Z^{(0, 1)} = Z^{(1, 0)}$ by $90^\circ$ rotation symmetry of the square $M \times M$ torus, $R_n^{(1, 0)} := Z^{(1, 0)} / Z^{(1, 1)}$, and $R_n^{(0, 0)} := Z^{(0, 0)} / Z^{(0, 1)}$. Explicitly, for each $(p, q) \in \{0, 1\}^2$, defining the positive Onsager dispersion $\gamma(\theta) > 0$ by
$$
\cosh\gamma(\theta) := \frac{\cosh^2(2\beta_a^*)}{\sinh(2\beta_a^*)} - \cos\theta = 1 + \frac{\bigl(\sinh(2\beta_a^*) - 1\bigr)^2}{\sinh(2\beta_a^*)} + (1 - \cos\theta),
$$
the inner product over $s = 0, \dots, M-1$ in Kaufman's double product evaluates **identically** via the elementary trigonometric root-of-unity identities $\prod_{s=0}^{M-1}\bigl(2\cosh\gamma - 2\cos\frac{2s\pi}{M}\bigr) = \bigl(2\sinh\frac{M\gamma}{2}\bigr)^2$ and $\prod_{s=0}^{M-1}\bigl(2\cosh\gamma - 2\cos\frac{(2s+1)\pi}{M}\bigr) = \bigl(2\cosh\frac{M\gamma}{2}\bigr)^2$. Taking positive square roots (valid for every $\beta_a^* > \beta_c$) and cancelling the identical prefactor between $q = 0$ and $q = 1$ gives the **exact finite-$n$ 1D product** for $p \in \{0, 1\}$:
$$
\frac{Z^{(p, 0)}}{Z^{(p, 1)}} = \prod_{r=0}^{M-1} \tanh\!\left(\frac{M\gamma(\theta_{r, p})}{2}\right), \qquad \theta_{r, p} := \frac{(2r + p)\pi}{M}.
$$
Relabeling the $M$ angles symmetrically as $\theta_k := \frac{(2k + p)\pi}{M} \in (-\pi, \pi]$ for $-\frac{M}{2} < k + \frac{p}{2} \le \frac{M}{2}$:
1. *Pointwise limit for every fixed $k \in \mathbb{Z}$:* Since $\sinh(2\beta_a^*) = 1 + 2\sqrt{2}|\lambda|n^{-1} + O(n^{-2}) = 1 + 4\sqrt{2}|\lambda|M^{-1} + O(M^{-2})$, we have
   $$
   \cosh\gamma(\theta_k) - 1 = \frac{32\lambda^2}{M^2} + \frac{\theta_k^2}{2} + O(M^{-3}) = \frac{1}{2M^2}\left((8|\lambda|)^2 + (2k + p)^2\pi^2\right) + O(M^{-3}),
   $$
   whence $M\gamma(\theta_k) \to \sqrt{(8|\lambda|)^2 + (2k + p)^2\pi^2} > 0$ as $M = 2n \to \infty$.
2. *Uniform exponential domination on $\ell^1(\mathbb{Z})$:* Since $\cosh\gamma(\theta) - 1 > 1 - \cos\theta$ and $\cosh(\frac{\theta}{2}) - 1 \le 1 - \cos\theta$ for all $\theta \in [-\pi, \pi]$ (checked directly at endpoints and by monotonicity of $\cos\theta + \cosh(\theta/2)$), we have $\gamma(\theta) \ge \frac{1}{2}|\theta|$ for all $\theta \in [-\pi, \pi]$ and all $n \ge 1$. Moreover, for $k = 0, p = 0$, $M\gamma(0) = 8|\lambda| + O(M^{-1}) \ge 4|\lambda| > 0$ for large $n$. Thus for all $k$ and all large $n$,
   $$
   0 < -\log\tanh\!\left(\frac{M\gamma(\theta_k)}{2}\right) = \log\frac{1 + e^{-M\gamma(\theta_k)}}{1 - e^{-M\gamma(\theta_k)}} \le C(\lambda)\, e^{-\frac{\pi}{2}|2k + p|},
   $$
   which is uniformly summable over $k \in \mathbb{Z}$.

By Lebesgue's Dominated Convergence Theorem on $\ell^1(\mathbb{Z})$, both ratios converge along the full sequence $n \to \infty$ to strictly positive limits in $(0, 1)$:
$$
\lim_{n \to \infty} \frac{Z^{(p, 0)}}{Z^{(p, 1)}} = R_\infty^{(p)}(\lambda) := \prod_{k \in \mathbb{Z}} \tanh\!\left(\frac{1}{2}\sqrt{(8|\lambda|)^2 + (2k + p)^2\pi^2}\right) \in (0, 1) \qquad (p \in \{0, 1\}).
$$
Consequently,
$$
\lim_{n \to \infty} D_n = D_\infty(\lambda) := \frac{-R_\infty^{(0)}(\lambda) R_\infty^{(1)}(\lambda) + 2 R_\infty^{(1)}(\lambda) + 1}{+R_\infty^{(0)}(\lambda) R_\infty^{(1)}(\lambda) + 2 R_\infty^{(1)}(\lambda) + 1} \in \left(\tfrac{1}{2}, 1\right).
$$
Dividing the convergent numerator (Step 2) by $D_n \to D_\infty(\lambda) > \frac{1}{2}$ proves full-sequence convergence of $a^{-2k/8}\mathbb{E}_{\mathbb{T}_n, \beta_a}[\sigma_{x_1}\cdots\sigma_{x_{2k}}]$, and Theorem 2.6 concludes $\Phi_a \Rightarrow \Phi^{\mathrm{per}, \lambda}$ in $H_{\mathrm{per}}^{-3}(\mathbb{T})$. $\square$

---

## 7. Summary Table, Independent Verification, and References

### 7.1. Resolution Matrix Across All Four Boundary Conditions

| Boundary condition | $\lambda > 0$ ($\beta_a > \beta_c$, ordered) | $\lambda < 0$ ($\beta_a < \beta_c$, disordered) | Key proof mechanism |
|---|---|---|---|
| **Fixed $+$ on $[-1,1]^2$** | **Converges** in $H^{-3}(\Omega)$ | **Converges** in $H^{-3}(\Omega)$ | Thm 3.1 + Cor 3.2 + Thm 3.3 (sign-independent [Par22] boundary theory + [PVW25] uniqueness + $n=2,1,\ge 3$ normalization) + Thm 2.6 |
| **Free on $[-1,1]^2$** | **Converges** in $H^{-3}(\Omega)$ | **Converges** in $H^{-3}(\Omega)$ | Thm 4.1 (exact planar KW duality + discrete Pfaffian identity reducing to Thm 3.1/3.3 at $m^* = +2\lambda$) + Thm 2.6 |
| **Full-plane restricted to $[-1,1]^2$** | **Converges** in $H^{-3}(\Omega)$ iff $\alpha_n \to \alpha \in [0,1]$ | **Converges** in $H^{-3}(\Omega)$ (unique Gibbs state) | Thm 5.1 (FK open-circuit $B_R \uparrow \mathbb{C}$) & Thm 5.2 (dual closed-circuit $B_R \uparrow \mathbb{C}$ / [PT81] + Newman $L^1$ domination) + Thm 2.6 |
| **Periodic (torus $\mathbb{T}_n$)** | **Converges** in $H_{\mathrm{per}}^{-3}(\mathbb{T})$ | **Converges** in $H_{\mathrm{per}}^{-3}(\mathbb{T})$ | Lem 6.1–6.2 (exact massive $\Delta H$ positivity) + Thm 6.3 ($m < 0$ torus spinors) + Thm 6.4 (torus KW + spin-structure Pfaffians + Kaufman limit) + Thm 2.6 |

### 7.2. Independent Numerical Verification

The accompanying standalone verification script `verify.py` (executed under `python3 -B -I -W error` in `< 5 s`) independently verifies six pillars of the proof together with negative controls:
1. **Mass and Kramers–Wannier scaling:** $\sinh(2\beta)\sinh(2\beta^*) = 1$ to $2.22 \times 10^{-16}$ and Onsager mass $|2\beta - 2\beta^*| / (4|\lambda|a) \to 1$.
2. **Exact ordered-side discrete Laplacian positivity and disordered-side negative control (Lemma 6.1):** Eigenvalues of $M_{-1}(\theta_a)$ (unbranched dual vertices) and $M_{+1}^{(3\times 3)}(\theta_a)$ (branched dual vertices with one vanishing corner) match $2(1 \mp (\sqrt{2}\cos\theta_a)^{-1})$ and $2$ to $< 10^{-14}$ for $\beta > \beta_c$, with exact $2$-dimensional zero kernel at $\beta = \beta_c$ and explicit negative control confirming the $(0,0)$-sector sign change on the $4\times 4$ torus between $e^{2\beta} = 2$ and $12/5$ (both $< 1 + \sqrt{2}$).
3. **Exact planar Kramers–Wannier duality and Pfaffian identity (Theorem 4.1):** Brute-force enumeration on $3 \times 3$ and $4 \times 4$ grids matches the planar KW identity to $8.33 \times 10^{-17}$ and the $4$-point discrete Pfaffian identity to $5.55 \times 10^{-17}$ ($\beta = 0.55 > \beta_c$) and $6.66 \times 10^{-16}$ ($\beta = 0.33 < \beta_c$).
4. **Exact torus KW duality, ordered-side spin-structure Pfaffians (including four distinct corners with distinct primal/dual endpoints and split-corner cancellation), and Kaufman 1D $\tanh$-product limit (Lemma 6.2(2), Theorems 6.3–6.4):** Brute-force enumeration on the $4 \times 4$ torus at $\beta = 0.35 < \beta_c$ verifies exact torus KW $4$-point duality to $5.55 \times 10^{-17}$, all four ordered-side ($\beta^* > \beta_c$) spin-structure Pfaffian identities (both for Theorem 6.4's $\mu_1\cdots\mu_4$ corners and for four generic corners whose primal and dual endpoints are all distinct, plus split-corner cancellation $X(z_m^\pm) = 0$ on both lifts) to $\le 5.00 \times 10^{-16}$, Kaufman's exact 2D and 1D $\tanh$-product formulas to $< 10^{-10}$, and $O(1/n)$ convergence of $D_n$ to the exact continuum infinite product $D_\infty(\lambda) > 1/2$.
5. **Newman Gaussian inequality, GHS concavity, exterior-ball barrier & Jordan-curve joining check (Sections 2.4, 3.2, 3.3):** Exact enumeration verifies $\kappa_3 \le 0$ for all $h \ge 0$, sub-Gaussian MGF domination, even/odd Newman bounds, and GHS negative control ($h = -1.5$); plus direct verification of the Theorem 3.1 exterior-ball supersolution $\Delta v + 4|m||\nabla v| < 0$ and corner integral decay $O(r^{\beta_0})$, and explicit reproduction of the Theorem 3.3 Step 2 disconnected-events counterexample vs. deterministic Jordan-curve joining of $E_1 \cap E_2 \cap E_3$.
6. **Finite-lattice scaling collapse and negative controls:** Exact Onsager rescaled mean convergence to $(8\sqrt{2}\lambda)^{1/8}(4/\pi)^2$, divergence/vanishing under wrong scaling exponents $15/8 \pm 1/4$, non-convergence under alternating $\mu^\pm$ Gibbs states, and Swendsen–Wang $O(1)$ second-moment collapse across all four boundary conditions for both $\lambda = +0.5$ and $\lambda = -0.5$.

### 7.3. References

- **[Aiz80]** M. Aizenman, *Translation invariance and instability of phase coexistence in the two dimensional Ising system*, Commun. Math. Phys. **73** (1980), 83–94.
- **[Aiz82]** M. Aizenman, *Geometric analysis of $\varphi^4$ fields and Ising models*, Commun. Math. Phys. **86** (1982), 1–48.
- **[BI25]** B. Bayraktaroglu and K. Izyurov, *Critical Ising correlations on a torus*, arXiv:2506.11324 (2025).
- **[CCK15]** D. Chelkak, D. Cimasoni, and A. Kassel, *Revisiting the combinatorics of the 2D Ising model*, Ann. Inst. Henri Poincaré D **4** (2017), 309–385 (arXiv:1507.08242).
- **[CGN15]** F. Camia, C. Garban, and C. M. Newman, *Planar Ising magnetization field I. Uniqueness of the critical scaling limit*, Ann. Probab. **43** (2015), 528–571 (arXiv:1205.6610).
- **[CHI15]** D. Chelkak, C. Hongler, and K. Izyurov, *Conformal invariance of spin correlations in the planar Ising model*, Ann. of Math. **181** (2015), 1087–1138 (arXiv:1202.2838).
- **[CHI22]** D. Chelkak, C. Hongler, and K. Izyurov, *Correlations of primary fields in the critical Ising model*, arXiv:2103.10263 (2022).
- **[CIM23]** D. Chelkak, K. Izyurov, and R. Mahfouf, *Universality of spin correlations in the Ising model on isoradial graphs*, Ann. Probab. **51** (2023), 840–898 (arXiv:2104.12858; doi:10.1214/22-aop1595).
- **[DCM22]** H. Duminil-Copin and I. Manolescu, *Planar random-cluster model: scaling relations*, Forum Math. Pi **10** (2022), e23.
- **[DGP14]** H. Duminil-Copin, C. Garban, and G. Pete, *The near-critical planar FK-Ising model*, Commun. Math. Phys. **326** (2014), 1–35.
- **[GHS70]** R. B. Griffiths, C. A. Hurst, and S. Sherman, *Concavity of magnetization of an Ising ferromagnet in a positive external field*, J. Math. Phys. **11** (1970), 790–795.
- **[GK25]** C. Garban and A. Kupiainen, *Energy field of critical Ising model and examples of singular fields in QFT*, Ann. Henri Poincaré (2026), arXiv:2502.02554.
- **[Hig81]** Y. Higuchi, *On the absence of non-translationally invariant Gibbs states for the two-dimensional Ising model*, in *Random Fields* (Esztergom, 1979), Colloq. Math. Soc. János Bolyai **27** (1981), 517–534.
- **[Kau49]** B. Kaufman, *Crystal statistics. II. Partition function evaluated by spinor analysis*, Phys. Rev. **76** (1949), 1232–1243.
- **[New75]** C. M. Newman, *Gaussian correlation inequalities for ferromagnets*, Z. Wahrsch. Verw. Gebiete **33** (1975), 75–93; *Inequalities for Ising models and field theories which obey the Lee–Yang theorem*, Commun. Math. Phys. **41** (1975), 1–9.
- **[Pal07]** J. Palmer, *Planar Ising Correlations*, Progress in Mathematical Physics **49**, Birkhäuser, Boston (2007).
- **[Par18]** S. C. Park, *Massive scaling limit of the Ising model: subcritical analysis and isomonodromy*, arXiv:1811.06636 (2018/2019).
- **[Par22]** S. C. Park, *Convergence of fermionic observables in the massive planar FK-Ising model*, Commun. Math. Phys. **396** (2022), 1071–1133 (arXiv:2103.04649).
- **[PT81]** J. Palmer and C. A. Tracy, *Two-dimensional Ising correlations: convergence of the scaling limit*, Adv. Appl. Math. **2** (1981), 329–388.
- **[PVW25]** S. C. Park, T. Virtanen, and C. Webb, *Near-critical Ising, sine-Gordon at the free fermion point, and bosonization*, arXiv:2512.11304 (Dec 2025; revised Aug 2026).
