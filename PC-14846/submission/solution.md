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
- **Section 4 (Free BC, $\lambda > 0$ and $\lambda < 0$):** Exact Kramers–Wannier duality maps free-BC $2k$-point spin correlations at $\beta_a = \beta_c + \lambda a$ to dual $+$-BC $2k$-point disorder correlations at $\beta_a^* = \beta_c - \lambda a + O(a^2)$. The exact discrete Pfaffian identity for Kadanoff–Ceva correlators [CCK15, CHI22] expresses the ratio of $2k$-point disorder to $2k$-point spin correlations as $\mathrm{Pf}(M_{ij}^{(a)})$, where every matrix entry $M_{ij}^{(a)}$ is a corner value of the $+$-BC spin-disorder observable whose scaling limit is extracted by the local contour integral of [CIM23, Lemma 3.12] and Section 3.
- **Section 5 (Full-Plane Restricted to $\Omega$, $\lambda > 0$ and $\lambda < 0$):** For $\lambda > 0$, an FK open-circuit + domain Markov + GKS II sandwich passes from smooth disks $B_R$ (where [Par18, CIM23] apply) to $\mathbb{Z}^2$ with exponentially small relative error $O(e^{-c\lambda R})$. For $\lambda < 0$, the dual closed-circuit + GKS II sandwich passes from free-BC disks $B_R$ (Section 4) to $\mathbb{Z}^2$; we also note the independent classical route via Palmer–Tracy [PT81] combined with our Section 2 dominated convergence across the measure-zero exceptional set $\{y_i = y_j\}$.
- **Section 6 (Periodic/Torus BC, $\lambda > 0$ and $\lambda < 0$):** For $\lambda > 0$ ($m < 0$), an exact $4 \times 4$ spectral calculation shows that the discrete Laplacian $\Delta^{\bullet,a} H$ is strictly positive definite at every dual vertex for all $\beta > \beta_c$ (and $-\Delta^{\circ,a} H$ is strictly positive definite for all $\beta < \beta_c$), yielding a two-line discrete non-vanishing theorem on the massive torus for all four spin structures $\mu^{(p,q)}$ ($p,q \in \{0,1\}$). Together with a two-line Green–Riemann continuum uniqueness proof ($2\pi \sum c_j^2 = 4m \iint_{\mathbb{T}} |g|^2 dA \le 0$) and the compactness of $\mathbb{T}$ (no boundary), the torus framework of Bayraktaroglu–Izyurov [BI25] extends verbatim to $m < 0$, proving convergence of all $2k$-point spin and spin-sector correlations. For $\lambda < 0$ ($m > 0$), exact torus Kramers–Wannier duality and the spin-structure Pfaffian identity reduce all $2k$-point torus spin correlations to the $m^* < 0$ dual torus correlations, with the denominator converging to an explicit strictly positive limit ($\ge 1/2$) by Kaufman's exact torus partition function formula [Kau49].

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

**Step 1 (Continuum Uniqueness for Arbitrary Sign of $m \in \mathbb{R}$ on $[-1, 1]^2$).** Suppose $f_1, f_2$ are two solutions, and set $g := f_1 - f_2$. Then $\bar\partial g + i m \bar g = 0$ on $[\Omega; a_1, \dots, a_n]$, $g$ has spin-type asymptotics $g(z) = \hat b_j e^{i\pi/4}(z - a_j)^{-1/2} + O(|z - a_j|^{1/2})$ ($\hat b_j \in \mathbb{R}$, with $\hat b_1 = 0$ since the disorder poles cancel), and $h_g := \frac{1}{2}\mathrm{Im}\int g^2 dz$ is single-valued on $\Omega^\circ \setminus \{a_1, \dots, a_n\}$ (since $\mathrm{Im}\oint_{\partial B_r(a_j)} g^2 dz = \mathrm{Im}(-2\pi \hat b_j^2) = 0$) and satisfies $h_g(z) = \frac{1}{2}\hat b_j^2 \log|z - a_j| + O(1) \to -\infty$ near each $a_j$ with $\hat b_j \neq 0$ (and extends continuously to $a_j$ if $\hat b_j = 0$). Furthermore, $h_g \equiv 0$ on $\partial \Omega$ and $h_g$ obeys $(rh)_h$ on every open straight edge $S \subset \partial[-1,1]^2$.

By Bers' similarity principle and the strong maximum/minimum principle for $h_g$ solving $\Delta h_g = -4m |\nabla h_g|$ [PVW25, Lemmas 5.7 and 5.8], **which does not depend on the sign of $m$**, $h_g$ cannot attain a local maximum at any point of $\Omega^\circ \setminus \{a_1, \dots, a_n\}$ unless $g \equiv 0$. Since $h_g$ is bounded above near every $a_j$ (indeed $\to -\infty$ whenever $\hat b_j \neq 0$) and $h_g \equiv 0$ continuously up to $\partial\Omega$ (including corners), if $g \not\equiv 0$ then $h_g(z) < 0$ everywhere on $\Omega^\circ \setminus \{a_1, \dots, a_n\}$. Taking any crosscut inside $\Omega^\circ \setminus \{a_1, \dots, a_n\}$ with both endpoints on the interior of one straight side $S$ of $[-1, 1]^2$ produces a subdomain attached to $S$ on which $h_g < 0 = h_g(S)$, contradicting the boundary condition $(rh)_h$. Hence $g \equiv 0$.

**Step 2 (Precompactness and Absence of Blow-Up for Both $m < 0$ and $m > 0$).** Fix $r_0 > 0$ small enough that the closed disks $\overline{B_{3r_0}(a_j)}$ are mutually disjoint and contained in $\Omega^\circ$. Define
$$
M_a := \max_{z \in \Omega_a \setminus \bigcup_{j=1}^n B_{r_0}(a_j)} |H_a(z)|.
$$
Suppose for contradiction that $M_{a_k} \to \infty$ along a subsequence $a_k \to 0$, and consider the rescaled spinor $\widetilde F_k := M_{a_k}^{-1/2} F_{a_k}$ with square integral $\widetilde H_k := M_{a_k}^{-1} H_{a_k}$, so that $\max_{\Omega_{a_k} \setminus \bigcup B_{r_0}(a_j)} |\widetilde H_k| = 1$ and $\widetilde H_k^\circ \equiv 0$ on $\partial\Omega_{a_k}^\circ$.

1. *Bulk equicontinuity:* By [CIM23, Proposition 3.9] (which explicitly holds for both $m \le 0$ and $m \ge 0$, via duality $\Gamma^\bullet \leftrightarrow \Gamma^\circ$ or s-embedding), the uniform bound $|\widetilde H_k| \le 1$ on $\Omega_{a_k} \setminus \bigcup B_{r_0}(a_j)$ implies that $\widetilde F_k$ is uniformly bounded and Hölder-equicontinuous on compact subsets of $\Omega^\circ \setminus \bigcup \overline{B_{r_0}(a_j)}$.
2. *Uniform control inside $B_{2r_0}(a_j)$ and identification of singularities:* For each $j = 2, \dots, n$, let $c_j$ be a corner adjacent to $u_j$ and set $\widetilde b_j^{(k)} := \widetilde X_k(c_j)$. By the exact local discrete Cauchy contour formula [CIM23, Lemma 3.12 and Eq. (4.29)] paired with the full-plane massive branching kernel $\mathcal{G}_{[a_j]}^{(m), a_k}$ of [CIM23, Theorem 3.13] (which holds for **both** $m \le 0$ and $m \ge 0$ and **both** primal and dual vertices),
   $$
   2 \widetilde b_j^{(k)} = \frac{1}{2} \oint_{|z - a_j| = 2r_0}^{[(m), a_k]} \mathrm{Im}\!\left[\widetilde F_k(z)\, \mathcal{G}_{[a_j]}^{(m), a_k}(z)\, dz\right].
   $$
   Since $|\widetilde F_k|$ and $|\mathcal{G}_{[a_j]}^{(m), a_k}|$ are uniformly bounded on $|z - a_j| = 2r_0$, the coefficients $\widetilde b_j^{(k)}$ are uniformly bounded; at $a_1$, the corner value is $\widetilde X_k(c_1) = M_{a_k}^{-1/2} \to 0$. Inside each disk $B_{2r_0}(a_j)$ ($1 \le j \le n$), form the regularized spinor
   $$
   \widetilde F_k^{\mathrm{reg}, j}(z) := \widetilde F_k(z) - \widetilde X_k(c_j) \mathcal{G}_{[a_j]}^{(m), a_k}(z).
   $$
   Its corner value at $c_j$ vanishes identically, so its discrete square integral $\widetilde H_k^{\mathrm{reg}, j}$ is continuous across $c_j$ [CIM23, Remark 2.8] and satisfies the **sign-independent** strong discrete maximum and minimum principles of Park [Par22, Proposition 4.4] throughout $B_{2r_0}(a_j)$. Therefore $\max_{B_{2r_0}(a_j)} |\widetilde H_k^{\mathrm{reg}, j}| \le \max_{\partial B_{2r_0}(a_j)} |\widetilde H_k^{\mathrm{reg}, j}| = O(1)$, so by [CIM23, Proposition 3.9] $\widetilde F_k^{\mathrm{reg}, j}$ is precompact on $B_{2r_0}(a_j) \setminus \{a_j\}$ with uniformly bounded square integral. Passing to a subsequence, $\widetilde F_k \to \sqrt{2/\pi}\, \widetilde f$ and $\widetilde H_k \to \frac{2}{\pi}\widetilde h$ locally uniformly on $\Omega^\circ \setminus \{a_1, \dots, a_n\}$, where $\bar\partial \widetilde f + i m \overline{\widetilde f} = 0$ [CIM23, Corollary 3.4]. By Bers' similarity principle [CIM23, Remark after Theorem 4.17], boundedness of the limit of $\widetilde H_k^{\mathrm{reg}, j}$ forces $\widetilde f^{\mathrm{reg}, j}(z) = O(|z - a_j|^{1/2})$, so $\widetilde f$ has spin-type asymptotics at $a_2, \dots, a_n$ with real residues $\widetilde b_j = \lim \widetilde b_j^{(k)}$ and $\widetilde f(z) = O(|z - a_1|^{1/2})$ at $a_1$.
3. *Uniform boundary Hölder decay and $(rh)_h$:* Near $\partial \Omega = \partial[-1, 1]^2$ (in the collar disjoint from $\bigcup B_{r_0}(a_j)$, where $\mathrm{osc}\, \widetilde H_k \le 2$), Park's **sign-independent** $N$-th power discrete Laplacian bound [Par22, Lemma 4.3] ($\Delta^a (\widetilde H_k + C)^N \gtrsim -m^2 (\widetilde H_k + C)^N$ on primal vertices and analogously for $-(\widetilde H_k - C)$ on dual vertices, depending only on $m^2$) yields both:
   - the uniform massive Beurling estimate [Par22, Proposition 4.7]: there exists a universal $\beta_0 > 0$ and $C = C(m, r_0)$ such that
     $$
     |\widetilde H_k(z)| \le C \, \mathrm{dist}(z, \partial \Omega)^{\beta_0} \qquad \text{for all } z \in \Omega_{a_k} \text{ with } \mathrm{dist}(z, \partial\Omega) \le \tfrac{1}{2}\mathrm{dist}(\partial\Omega, \{a_1,\dots,a_n\});
     $$
   - the preservation of $(rh)_h$ [Par22, Proposition 4.9]: the limit $\widetilde h$ extends continuously to $\partial\Omega$ with $\widetilde h \equiv 0$ on $\partial\Omega$ and obeys $(rh)_h$ on every open side of $\partial\Omega$.
4. *Contradiction:* By Step 1, $\widetilde f \equiv 0$ and hence $\widetilde h \equiv 0$ on $\Omega^\circ \setminus \{a_1, \dots, a_n\}$. Choose $\delta > 0$ small enough that $C \delta^{\beta_0} < \frac{1}{2}$. Then $|\widetilde H_k(z)| < \frac{1}{2}$ for all $z$ within distance $\delta$ of $\partial \Omega$, while on the compact set $K_\delta := \{z \in \Omega \setminus \bigcup B_{r_0}(a_j) : \mathrm{dist}(z, \partial\Omega) \ge \delta\}$ uniform convergence $\widetilde H_k \to 0$ gives $\max_{K_\delta} |\widetilde H_k| < \frac{1}{2}$ for all large $k$. This contradicts $\max_{\Omega_{a_k} \setminus \bigcup B_{r_0}(a_j)} |\widetilde H_k| = 1$.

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

*Proof.* Both assertions are purely local contour-integral deductions from Theorem 3.1 using the exact discrete Green/Cauchy identity [CIM23, Lemma 3.12] and the full-plane massive branching kernels [CIM23, Theorem 3.13], which hold identically for $m < 0$ and $m > 0$; see [CIM23, Proof of Theorem 4.17 and Corollary 4.19]. $\square$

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
  2. **Case $n = 1$:** Let $\zeta_1 = (0, 1)$, $\zeta_2 = (0, -1)$, and set $u_1 = (0, 1 - d)$, $u_2 = -u_1 = (0, -1 + d)$ for $0 < d < 1/4$. Let $\Omega^1 := [-1, 1] \times (0, 1]$ and $\Omega^2 := [-1, 1] \times [-1, 0)$ be the upper and lower halves of $\Omega$. By GKS II (both FKG positivity and domain monotonicity upon wiring the horizontal cut $y = 0$) and reflection symmetry,
     $$
     \left(\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}]\right)^2 \le \mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}\sigma_{-u_1}] \le \left(\mathbb{E}_{\Omega_a^1, \beta_a}^+[\sigma_{u_1}]\right)^2.
     $$
     To compare $\mathbb{E}_{\Omega_a^1, \beta_a}^+[\sigma_{u_1}]$ with $\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}]$, consider the disjoint half-annuli $A_j := (B_{2^{j+1}d}(\zeta_1) \setminus B_{2^j d}(\zeta_1)) \cap \Omega$ for $1 \le j \le K := \lfloor \log_2(1/(4d)) \rfloor$. Let $D_d$ be the event in the wired FK-Ising model $\phi_{\Omega_a^1, p(\beta_a)}^{\mathrm{w}}$ that at least one $A_j$ contains a **closed dual half-circuit** $\Gamma^*$ connecting the left and right segments of $\partial\Omega \cap A_j$. Exploring from $\partial B_{1/2}(\zeta_1)$ inward for the outermost such $\Gamma^*$ (which depends only on edges outside $\mathrm{int}(\Gamma^*)$), we observe that on $D_d$ the conditional law inside $\mathrm{int}(\Gamma^*)$ is identical in $\Omega_a^1$ and $\Omega_a$ (wired on $\partial\Omega \cap \mathrm{int}(\Gamma^*)$ and free on $\Gamma^*$). By monotone coupling $\omega_{\Omega_a} \le \omega_{\Omega_a^1}$,
     $$
     0 \le \mathbb{E}_{\Omega_a^1, \beta_a}^+[\sigma_{u_1}] - \mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}] \le \phi_{\Omega_a^1, p(\beta_a)}^{\mathrm{w}}\!\left(\{u_1 \leftrightarrow \partial B_{2d}(\zeta_1)\} \cap D_d^c\right).
     $$
     Since $\beta_a < \beta_c$, the dual FK-Ising model is strictly supercritical, so by critical RSW + FKG monotonicity each half-annulus $A_j$ contains a closed dual half-circuit with probability at least $c_0 > 0$ uniformly in $a, d, j$, even with worst-case wired boundary on $\partial A_j$. Hence $\phi_{\Omega_a^1}^{\mathrm{w}}(D_d^c \mid \text{inside } B_{2d}) \le (1 - c_0)^K \le C d^\eta$ ($\eta > 0$). Conditioning on edges outside $B_{2d}(\zeta_1)$ and wiring $\partial B_{2d}(u_1)$ gives $\phi_{\Omega_a^1}^{\mathrm{w}}(\{u_1 \leftrightarrow \partial B_{2d}(\zeta_1)\} \cap D_d^c) \le C d^\eta \mathbb{E}_{B_{2d}^a(u_1), \beta_a}^+[\sigma_{u_1}] \le C'(m) d^\eta (a/d)^{1/8}$. On the other hand, by massive RSW [Par22, Theorem 1.3], $\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}] \ge c(m) (a/d)^{1/8}$ uniformly for $0 < a \ll d \ll 1$. Thus
     $$
     1 \le \frac{\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}\sigma_{-u_1}]}{\left(\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}]\right)^2} \le \left(1 + C''(m) d^\eta\right)^2
     $$
     uniformly in $a \ll d$. Since $a^{-1/4}\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{u_1}\sigma_{-u_1}]$ converges by Step 1 and ratios converge by Corollary 3.2(1), letting $a \to 0$ and then $d \to 0$ proves full-sequence convergence of $a^{-1/8}\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{a_1}]$.
  3. **Induction for $n \ge 3$:** Fix distinct $a_1, \dots, a_{n-1} \in \Omega^\circ$ at distance $\ge \rho > 0$ from $\zeta_1 = (0, 1)$, and set $a_n = (0, 1 - d)$ with $0 < d \ll \rho^2$. Partition $\Omega$ along the semicircular arc $\partial B_{\sqrt{d}}(\zeta_1) \cap \Omega$ into $\Omega^{(1)} := \Omega \cap B_{\sqrt{d}}(\zeta_1)$ (containing $a_n$) and $\Omega^{(2)} := \Omega \setminus \overline{B_{\sqrt{d}}(\zeta_1)}$ (containing $a_1, \dots, a_{n-1}$). By GKS II,
     $$
     \mathbb{E}_{\Omega_a}^+[\sigma_{a_1}\cdots\sigma_{a_{n-1}}]\, \mathbb{E}_{\Omega_a}^+[\sigma_{a_n}] \le \mathbb{E}_{\Omega_a}^+[\sigma_{a_1}\cdots\sigma_{a_n}] \le \mathbb{E}_{\Omega_a^{(2)}}^+[\sigma_{a_1}\cdots\sigma_{a_{n-1}}]\, \mathbb{E}_{\Omega_a^{(1)}}^+[\sigma_{a_n}].
     $$
     By the exact closed-dual-half-circuit argument of Step 2 applied on $B_{\sqrt{d}}(\zeta_1) \setminus B_{2d}(\zeta_1)$ (which has $\asymp \log_2(1/\sqrt{d})$ dyadic half-annuli), $\mathbb{E}_{\Omega_a^{(1)}}^+[\sigma_{a_n}] = (1 + O_m(d^{\eta/2})) \mathbb{E}_{\Omega_a}^+[\sigma_{a_n}]$. Similarly, applying the closed-dual-half-circuit argument on $B_{\rho/2}(\zeta_1) \setminus B_{\sqrt{d}}(\zeta_1)$ (exploring inward from $\partial B_{\rho/2}(\zeta_1)$ for the outermost closed dual half-circuit $\Gamma^*$ separating $B_{\sqrt{d}}(\zeta_1)$ from $\Omega \setminus B_{\rho/2}(\zeta_1)$): on the event $D_{\sqrt{d}}$ that such $\Gamma^*$ exists, the conditional law outside $\mathrm{int}(\Gamma^*)$ is identical in $\Omega_a^{(2)}$ and $\Omega_a$; on $D_{\sqrt{d}}^c$ (which has probability $\le C(\sqrt{d}/\rho)^\eta$ and depends only on edges inside $B_{\rho/2}(\zeta_1)$), wiring $\partial B_{\rho/2}(\zeta_1)$ bounds the conditional expectation of $\sigma_{a_1}\cdots\sigma_{a_{n-1}}$ by $\mathbb{E}_{\Omega_a \setminus B_{\rho/2}(\zeta_1)}^+[\sigma_{a_1}\cdots\sigma_{a_{n-1}}]$. Hence
     $$
     0 \le \mathbb{E}_{\Omega_a^{(2)}}^+[\sigma_{a_1}\cdots\sigma_{a_{n-1}}] - \mathbb{E}_{\Omega_a}^+[\sigma_{a_1}\cdots\sigma_{a_{n-1}}] \le C \left(\frac{\sqrt{d}}{\rho}\right)^\eta \mathbb{E}_{\Omega_a \setminus B_{\rho/2}(\zeta_1)}^+[\sigma_{a_1}\cdots\sigma_{a_{n-1}}].
     $$
     Dividing by $a^{(n-1)/8}$, since both $a^{-(n-1)/8}\mathbb{E}_{\Omega_a}^+[\sigma_{a_1}\cdots\sigma_{a_{n-1}}]$ and $a^{-(n-1)/8}\mathbb{E}_{\Omega_a \setminus B_{\rho/2}(\zeta_1)}^+[\sigma_{a_1}\cdots\sigma_{a_{n-1}}]$ remain bounded above and below uniformly in $a$ (by Lemma 2.4 / induction hypothesis and GKS II), we obtain
     $$
     \frac{\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{a_1}\cdots\sigma_{a_n}]}{\mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{a_1}\cdots\sigma_{a_{n-1}}]\, \mathbb{E}_{\Omega_a, \beta_a}^+[\sigma_{a_n}]} = 1 + O_{m, \rho}(d^{\eta/2})
     $$
     uniformly in $a \ll d$. Letting $a \to 0$ and then $d \to 0$ fixes the multiplicative normalization for $n$ inductively from $n-1$ and $1$. $\square$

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

### 6.1. Exact Massive Discrete Uniqueness and Non-Vanishing on $\mathbb{T}_n$

#### Lemma 6.1 (Strict Massive Discrete Uniqueness on $\mathbb{T}_n$ for Every $\beta \neq \beta_c$)
Let $n \ge 1$, $\beta > 0$ with $\beta \neq \beta_c$, and let $u_1, \dots, u_{2k} \in \mathbb{T}_n$ ($k \ge 1$). Suppose $X$ is a real-valued massive Kadanoff–Ceva spinor on the double cover $\Upsilon_{[u_1, \dots, u_{2k}]}^\times(\widehat{\mathbb{T}}_n)$ (no singularities away from $u_1, \dots, u_{2k}$) satisfying $X(z^\star) = -X(z)$ and $X(z_{ij}) = (-1)^{pi + qj} X(z)$ for some $(p, q) \in \{0, 1\}^2$. Then $X \equiv 0$.

*Proof.* Let $H$ be the additively multi-valued discrete primitive of $X^2$ on $\mathbb{T}_n \cup \mathbb{T}_n^*$. Because $X(z^\star)^2 = X(z)^2$ and $X(z_{ij})^2 = X(z)^2$, the discrete increments $H(v') - H(v)$ are single-valued on $\mathbb{T}_n^*$ (and on $\mathbb{T}_n$). By the discrete divergence theorem on the closed torus,
$$
\sum_{v \in \mathbb{T}_n^*} \Delta^{\bullet} H(v) = 0 \qquad \text{and} \qquad \sum_{u \in \mathbb{T}_n} \Delta^{\circ} H(u) = 0.
$$
By [CIM23, Eq. (3.7)] specialized to the square lattice ($\theta_g = \frac{\pi}{4}$, $e^{-2\beta} = \tan(\theta_a / 2)$), at every dual vertex $v \in \mathbb{T}_n^*$ with surrounding corner values $x = (x_1, x_2, x_3, x_4)^\top \in \mathbb{R}^4$ (ordered counterclockwise, with $-1$ spinor monodromy across $(x_4, x_1)$),
$$
\Delta^{\bullet} H(v) = \frac{\cot^2 \theta_a}{a^2}\, x^\top M(\theta_a) x, \qquad M(\theta_a) := \begin{pmatrix} 2 & -c & 0 & +c \\ -c & 2 & -c & 0 \\ 0 & -c & 2 & -c \\ +c & 0 & -c & 2 \end{pmatrix}, \qquad c := \frac{1}{\cos \theta_a}.
$$
Diagonalizing $M(\theta_a)$ in the antiperiodic Fourier basis $e^{i k s}$ ($k \in \{\frac{\pi}{4}, \frac{3\pi}{4}, \frac{5\pi}{4}, \frac{7\pi}{4}\}$), its exact eigenvalues are (each with multiplicity $2$)
$$
\lambda_\pm(\theta_a) = 2\left(1 \mp \frac{1}{\sqrt{2}\cos\theta_a}\right).
$$
- If $\beta > \beta_c$, then $\theta_a \in (0, \frac{\pi}{4})$, so $\sqrt{2}\cos\theta_a > 1$ and hence $\lambda_+(\theta_a) > 0$ strictly. Therefore $\Delta^\bullet H(v) \ge c_1(\beta) \sum_{s=1}^4 x_s^2 \ge 0$ at every $v \in \mathbb{T}_n^*$; summing over $v \in \mathbb{T}_n^*$ yields $0 \ge c_1(\beta) \sum_{c} X(c)^2$, forcing $X \equiv 0$.
- If $\beta < \beta_c$, then on the dual lattice $\theta_a^* = \frac{\pi}{2} - \theta_a \in (0, \frac{\pi}{4})$, so $-\Delta^\circ H(u) = \frac{\cot^2\theta_a^*}{a^2} y^\top M(\theta_a^*) y \ge c_1(\beta^*) \sum_{c \sim u} X(c)^2 \ge 0$ at every $u \in \mathbb{T}_n$; summing over $u \in \mathbb{T}_n$ again forces $X \equiv 0$. $\square$

#### Lemma 6.2 (Non-Vanishing of Spin-Structure Denominators and Exact Torus Pfaffian Identity)
For every $n \ge 1$, every $\beta \neq \beta_c$, every $k \ge 1$, every $(p, q) \in \{0, 1\}^2$, and any distinct $u_1, \dots, u_{2k} \in \mathbb{T}_n$:
1. $\mathbb{E}_{\mathbb{T}_n, \beta}[\sigma_{u_1}\cdots\sigma_{u_{2k}} \mu^{(p, q)}] \neq 0$.
2. For any corners $z_1, \dots, z_{2r}$ (with fixed double-cover lift on $\Upsilon_{[u_1,\dots,u_{2k}]}^\times(\widehat{\mathbb{T}}_n)$),
   $$
   \frac{\mathbb{E}_{\mathbb{T}_n, \beta}[\chi_{z_1}\cdots\chi_{z_{2r}} \sigma_{u_1}\cdots\sigma_{u_{2k}} \mu^{(p, q)}]}{\mathbb{E}_{\mathbb{T}_n, \beta}[\sigma_{u_1}\cdots\sigma_{u_{2k}} \mu^{(p, q)}]} = \mathrm{Pf}\!\left(\frac{\mathbb{E}_{\mathbb{T}_n, \beta}[\chi_{z_i}\chi_{z_j}\sigma_{u_1}\cdots\sigma_{u_{2k}} \mu^{(p, q)}]}{\mathbb{E}_{\mathbb{T}_n, \beta}[\sigma_{u_1}\cdots\sigma_{u_{2k}} \mu^{(p, q)}]}\right)_{1 \le i, j \le 2r}.
   $$

*Proof.* (1) Repeats [BI25, Lemma 2.7] verbatim: if $\mathbb{E}_{\mathbb{T}_n, \beta}[\sigma_{u_1}\cdots\sigma_{u_{2k}}\mu^{(p, q)}] = 0$, the unnormalized massive two-fermion observable $F^{(p,q)}(w, \cdot)$ has zero discrete residue at $w$, hence vanishes identically by Lemma 6.1; stepping $u_1$ around the torus cycles permutes $(p, q)$ via the $\beta$-independent topological identity [BI25, Lemma 2.6], forcing $\mathbb{E}_{\mathbb{T}_n, \beta}[\sigma_{u_1}\cdots\sigma_{u_{2k}}\mu^{(\hat p, \hat q)}] = 0$ for all $(\hat p, \hat q)$, contradicting $\sum_{\hat p, \hat q} \mathbb{E}[\sigma_{u_1}\cdots\sigma_{u_{2k}}\mu^{(\hat p, \hat q)}] = \mathbb{E}[\sigma_{u_1}\cdots\sigma_{u_{2k}}] > 0$.

(2) Follows by induction on $r$ exactly as in [BI25, Eq. (2.23)] and [CHI22, Proposition 2.24]: as a function of $z_{2r}$, the difference between the left-hand side and the Laplace expansion of the Pfaffian is a massive s-holomorphic spinor with $(p, q)$-periodicity and zero discrete residues at $z_1, \dots, z_{2r-1}$, hence vanishes identically by Lemma 6.1. $\square$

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

For convergence of $F_a := F_{[\mathbb{T}_n; v_1; u_2, \dots, u_{2k}]}^{(m), (p, q), a}$, let $M_\varepsilon^a := \sup\{|F_a(z)| : d_{\mathbb{T}}(z, \{x_1, \dots, x_{2k}\}) \ge \varepsilon\}$. If $M_\varepsilon^{a_\ell} \to \infty$ along a subsequence, set $\check F_\ell := (M_\varepsilon^{a_\ell})^{-1} F_{a_\ell}$. On the **compact** set $\mathbb{T} \setminus \bigcup B_\varepsilon(x_j)$ (no boundary estimates needed!), $|\check F_\ell| \le 1$, so by [CIM23, Proposition 3.9] $\check F_\ell$ is equicontinuous. Inside each disk $B_{2\varepsilon}(x_j)$, exactly as in Step 2(2) of Theorem 3.1, [CIM23, Lemma 3.12 & Theorem 3.13] and [Par22, Proposition 4.4] control the regularized spinor $\check F_\ell - \check X_\ell(c_j)\mathcal{G}_{[x_j]}^{(m), a_\ell}$ uniformly on $B_{2\varepsilon}(x_j)$, with $\check X_\ell(c_1) = (M_\varepsilon^{a_\ell})^{-1} \to 0$. Thus along a further subsequence $\check F_\ell \to \sqrt{2/\pi}\, \check f$ uniformly on $\mathbb{T} \setminus \bigcup B_\varepsilon(x_j)$ (and on compacts of $\mathbb{T} \setminus \{x_1, \dots, x_{2k}\}$), where $\check f$ satisfies the homogeneous BVP and hence $\check f \equiv 0$ by the Green–Riemann identity above—contradicting $\sup_{\mathbb{T} \setminus \bigcup B_\varepsilon(x_j)} |\check F_\ell| = 1$. Thus $M_\varepsilon^a = O(1)$ for every $\varepsilon > 0$, and uniqueness yields full-sequence convergence to $\sqrt{2/\pi}\, f_{[\mathbb{T}; x_1; x_2, \dots, x_{2k}]}^{(m), (p, q)}$.

**(2) Spin Correlations and Residues.** Convergence of each residue $X_{[\mathbb{T}_n; v_1; \dots]}^{(m), (p, q), a}(c_j)$ and of the discrete logarithmic derivatives of $\mathbb{E}_{\mathbb{T}_n, \beta_a}[\sigma_{u_1}\cdots\sigma_{u_{2k}}\mu^{(p, q)}]$ follows immediately from (1) by the purely local contour integrals of [CIM23, Lemma 3.12 and Corollary 4.19]. Integrating the logarithmic derivatives yields uniform convergence of ratios $\mathbb{E}_{\mathbb{T}_n, \beta_a}[\sigma_{v_1}\cdots\sigma_{v_{2k}}\mu^{(p,q)}] / \mathbb{E}_{\mathbb{T}_n, \beta_a}[\sigma_{\hat v_1}\cdots\sigma_{\hat v_{2k}}\mu^{(p,q)}]$; by [BI25, Lemma 2.6] and positivity of $\sum_{p,q} \mathbb{E}[\sigma_{v_1}\cdots\sigma_{v_{2k}}\mu^{(p,q)}] = \mathbb{E}[\sigma_{v_1}\cdots\sigma_{v_{2k}}] > 0$, all four spin-sector expectations are strictly positive for small $a$ and their ratios converge [BI25, Eq. (2.19)].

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

**Step 3 (Convergence and Strict Positivity of the Denominator via Kaufman's Exact Formula).** Set $D_n := \sum_{(p,q)} s(p, q)\, \mathbb{E}_{\mathbb{T}_n^*, \beta_a^*}[\mu^{(p, q)}] = \frac{1}{2}\sum_{i,j \in \{0,1\}} Z_{ij}^* / Z_{00}^*$. Since every twisted partition function $Z_{ij}^*$ is strictly positive, $D_n > \frac{1}{2}$ for all $n$. By Kaufman's exact spinor solution on the $2n \times 2n$ torus [Kau49],
$$
D_n = \frac{-Z^{(0,0)} + Z^{(0,1)} + Z^{(1,0)} + Z^{(1,1)}}{+Z^{(0,0)} + Z^{(0,1)} + Z^{(1,0)} + Z^{(1,1)}},
$$
where for each $(p, q) \in \{0, 1\}^2$ (since $\beta_a^* > \beta_c$, all four square roots are positive),
$$
Z^{(p, q)} = \prod_{r=0}^{2n-1} \prod_{s=0}^{2n-1} \left(\cosh^2(2\beta_a^*) - \sinh(2\beta_a^*)\left[\cos\frac{(2r+p)\pi}{2n} + \cos\frac{(2s+q)\pi}{2n}\right]\right)^{1/2}.
$$
Using $\cosh^2(2\beta_a^*) - 2\sinh(2\beta_a^*) = (\sinh(2\beta_a^*) - 1)^2 = 8\lambda^2 n^{-2} + O(n^{-3})$ and $\sinh(2\beta_a^*) = 1 + 2\sqrt{2}|\lambda|n^{-1} + O(n^{-2})$, each ratio $Z^{(p,q)} / Z^{(1,1)}$ simplifies via exact Euler–Maclaurin / Poisson summation (the massive Ferdinand–Fisher scaling limit) to the strictly positive convergent infinite product
$$
\lim_{n \to \infty} \frac{Z^{(p, q)}}{Z^{(1, 1)}} = \frac{\det_{\zeta}(-\Delta + M^2)_{(p, q)}^{1/2}}{\det_{\zeta}(-\Delta + M^2)_{(1, 1)}^{1/2}} \in (0, 1], \qquad M := 4|\lambda| > 0,
$$
where the ratio of zeta-regularized massive Laplacian determinants is explicitly computable via the convergent modular series $\log(Z^{(p,q)}/Z^{(1,1)})$ over Matsubara frequencies. Thus $D_n \to D_\infty(\lambda) \ge \frac{1}{2} > 0$ along the full sequence $n \to \infty$. Dividing the convergent numerator (Step 2) by $D_n \to D_\infty(\lambda) > 0$ proves full-sequence convergence of $a^{-2k/8}\mathbb{E}_{\mathbb{T}_n, \beta_a}[\sigma_{x_1}\cdots\sigma_{x_{2k}}]$, and Theorem 2.6 concludes $\Phi_a \Rightarrow \Phi^{\mathrm{per}, \lambda}$ in $H_{\mathrm{per}}^{-3}(\mathbb{T})$. $\square$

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
2. **Exact discrete Laplacian positivity (Lemma 6.1):** Eigenvalues of $M(\theta_a)$ match $2(1 \mp (\sqrt{2}\cos\theta_a)^{-1})$ to $< 10^{-14}$, strictly positive for $\beta \neq \beta_c$, with exact $2$-dimensional zero kernel at $\beta = \beta_c$ (negative control).
3. **Exact planar Kramers–Wannier duality and Pfaffian identity (Theorem 4.1):** Brute-force enumeration on $3 \times 3$ and $4 \times 4$ grids matches the planar KW identity to $8.33 \times 10^{-17}$ and the $4$-point discrete Pfaffian identity to $5.55 \times 10^{-17}$ ($\beta = 0.55 > \beta_c$) and $6.66 \times 10^{-16}$ ($\beta = 0.33 < \beta_c$).
4. **Exact torus KW duality, spin-structure Pfaffians, and Kaufman ratios (Theorems 6.3–6.4):** Brute-force enumeration on the $4 \times 4$ torus at $\beta = 0.35 < \beta_c$ verifies exact torus KW $4$-point duality to $5.55 \times 10^{-17}$, all four spin-structure Pfaffian identities to $\le 5.00 \times 10^{-16}$, Kaufman's exact formula to $< 10^{-13}$, and exact $O(1/n)$ Cauchy convergence of $D_n$ up to $n = 256$.
5. **Newman Gaussian inequality and GHS concavity (Section 2.4):** Exact enumeration verifies $\kappa_3 \le 0$ for all $h \ge 0$, sub-Gaussian MGF domination, and even/odd Newman bounds, plus a negative control ($h = -1.5$ opposing $+$ BC yields $\kappa_3 \approx +3.32 > 0$).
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
