# Solution to Physics Commons PC-90387

**Problem:** *How triangular can a growing hexagonal crystal be while all six facets stay flat?*  
**Problem page:** `https://openrsi.foundation/openrsi-physics/#commons/p/PC-90387`  
**Proposal issue:** `OpenRSI-Foundation/physics-commons#3383`

---

## 1. Main Result

We determine the maximal triangularity $T_*$ of a flat-faceted dilating equiangular hexagon under the quasistatic planar Stefan model with common kinetic resistance $b > 0$ and full crystalline Gibbs–Thomson condition to a **certified interval of width $0.003189 < 0.005$**, using **128-bit ball arithmetic (`python-flint` Arb)** and **self-certified hardware-directed IEEE-754 `FE_UPWARD` interval arithmetic** (with zero reliance on `libm` rounding or IEEE `binary64` round-to-nearest assumptions):

$$
\boxed{0.7508113792 < T_* \le 0.7540}
\qquad (\text{certified width } 0.00318862 \le 0.005).
$$

Restricting to threefold-symmetric alternating hexagons (with arbitrary, not necessarily centered, interior dilation center $p \in P$), we further certify the exact threefold supremum $T_*^{\mathrm{sym}}$ to width $5.69 \times 10^{-6}$:

$$
\boxed{0.7508113792 < T_*^{\mathrm{sym}} \le 0.7508170666}
\qquad (\text{certified width } 5.69 \times 10^{-6}).
$$

### Comparison with Prior and Concurrent Results

| Source | Universal enclosure for $T_*$ | Width | Threefold enclosure $T_*^{\mathrm{sym}}$ | Arithmetic rigor |
|---|---|---:|---|---|
| Proposal `#3383` (`DelicateNorman/six-facet-growth`) | $(0.74580,\; 0.996]$ | $0.2502$ | — | Arb (lower) / analytic (upper) |
| Accepted `#3578` (`hmyuuu/OP`) | $(0.75079472,\; 0.75575]$ | $0.004955$ | $(0.75079472,\; 0.75082520]$ (width $3.05 \times 10^{-5}$) | Arb (lower, 3-fold); IEEE `binary64` round-to-nearest C++17 (2,060,199 leaves) for universal upper bound |
| **This solution** | **$(0.7508113792,\; 0.7540]$** | **$0.003189$** | **$(0.7508113792,\; 0.7508170666]$** (width $5.69 \times 10^{-6}$) | **100% 128-bit Arb + hardware `FE_UPWARD` directed-rounding C++17 (zero `libm` rounding trust; 85,583 total leaves)** |

Relative to `#3578`, this work:
1. **Tightens the universal certified width by 36%** ($0.003189$ vs. $0.004955$) and **reduces the total leaf count by 24×** (85,583 leaves vs. 2,060,199 leaves).
2. **Eliminates the `binary64` round-to-nearest caveat** noted in `#3578`: every floating-point operation in the 3D and tiny-tip-slab branch-and-bound executes under hardware `FE_UPWARD` directed rounding with self-certified interval arithmetic throughout (including pure-interval Taylor coefficients in `sincos_lin_ser5`, exact centered radii `rad_around(mid)`, interval quadrature midpoints and half-widths, verified-bracket / certified-fallback root routines `sqrt_nonneg`, `cbrt_nonneg`, `acos_iv`, verified small- and large-phase cubic Filon kernels $I_0,\dots,I_3$, strict 6-vertex finiteness guards `strict_min_6`/`strict_max_ub` rejecting any non-finite lower bound, cubic-inclusive first-moment integrals in `W_m1`/`C_m1`, and coarse-boundary-aligned fine grids), independently cross-checked across 1,633 checks against 128-bit Arb.
3. **Tightens the explicit $b > 0$ lower bound** ($0.7508113792$ vs. $0.75079472$) and **tightens the threefold enclosure by 5.4×** ($5.69 \times 10^{-6}$ vs. $3.05 \times 10^{-5}$).

---

## 2. Formulation, Scaling Symmetries, and Exterior Conformal Map

### 2.1. Problem Setup and Invariances

Let $P \subset \mathbb{R}^2$ be a bounded convex hexagon with outward unit normals $n_j = (\cos(j\pi/3), \sin(j\pi/3))$ ($j = 0, \dots, 5$), tangent vectors $t_j = (-\sin(j\pi/3), \cos(j\pi/3))$, and positive side lengths $\ell_j = |E_j| > 0$. By dihedral symmetry of the regular hexagonal Wulff shape, we may assume without loss of generality that the broad edges are the odd-indexed edges $E_1, E_3, E_5$ and the tip edges are the even-indexed edges $E_0, E_2, E_4$, ordered so that
$$
\ell_0 \le \ell_2 \le \ell_4, \qquad
T(P) = \frac{(\ell_1 + \ell_3 + \ell_5) - (\ell_0 + \ell_2 + \ell_4)}{\sum_{j=0}^5 \ell_j} \in [0, 1).
$$

Given an interior dilation center $p \in \mathrm{int}(P)$, the support distances $h_j(p) = (x - p)\cdot n_j$ ($x \in E_j$) are strictly positive and satisfy $\sum_{j=0}^5 h_j(p)\ell_j = 2|P|$. The exterior Neumann problem
$$
\Delta u = 0 \text{ in } \mathbb{R}^2 \setminus P, \qquad
\partial_{n_j} u = h_j(p) \text{ on } E_j, \qquad
u(x) = \frac{|P|}{\pi}\log|x| + C + o(1) \quad (|x|\to\infty)
$$
has a unique solution up to the additive constant $C \in \mathbb{R}$ in the class of harmonic functions continuous up to $\partial P$ with locally finite Dirichlet energy.

**Exact scaling invariance.** Rescaling $x \mapsto \lambda x$ ($\lambda > 0$) transforms $\ell_j \mapsto \lambda \ell_j$, $h_j \mapsto \lambda h_j$, $|P| \mapsto \lambda^2 |P|$, $u \mapsto \lambda^2 u$, and $Q_j \mapsto \lambda^3 Q_j$, while leaving $T(P)$ invariant; adjusting $(b, \Gamma) \mapsto (\lambda b, \lambda^3 \Gamma)$ preserves both the PDE and the full Cahn–Hoffman condition. Hence we may fix the conformal capacity (transfinite diameter) of $P$ to $\mathrm{cap}(P) = 1$.

### 2.2. Exterior Schwarz–Christoffel Parametrization

By the Riemann mapping theorem and Schwarz–Christoffel reflection, there is a unique conformal map $\Phi: \{|w| > 1\} \to \mathbb{R}^2 \setminus P$ with $\Phi(w) = e^{i\rho} w + O(1)$ as $w \to \infty$ (since $\mathrm{cap}(P) = 1$), mapping the unit circle $S^1 = \{e^{i\theta}\}$ homeomorphically onto $\partial P$ with six distinct prevertices $e^{i\theta_0}, \dots, e^{i\theta_5}$ in counterclockwise order. Since each exterior turning angle is $\pi/3$,
$$
\Phi'(w) = e^{i\rho} \prod_{k=0}^5 \left(1 - \frac{e^{i\theta_k}}{w}\right)^{1/3}, \qquad
\sum_{k=0}^5 e^{i\theta_k} = 0,
$$
where the vanishing $w^{-1}$ residue $\sum_{k=0}^5 e^{i\theta_k} = 0$ is necessary and sufficient for $\Phi$ to be single-valued (equivalently, for the polygon $P$ to close). On $S^1$, the boundary speed is
$$
w(\theta) := |\Phi'(e^{i\theta})| = \prod_{k=0}^5 \left|2\sin\frac{\theta - \theta_k}{2}\right|^{1/3},
$$
and the $j$-th edge $E_j$ corresponds to the arc $I_j = [\theta_j, \theta_{j+1}]$ of angular width $\alpha_j = \theta_{j+1} - \theta_j > 0$ ($\theta_6 := \theta_0 + 2\pi$), with arclength $\ell_j = \int_{\theta_j}^{\theta_{j+1}} w(\theta)\,d\theta$.

**Global 3-parameter prevertex bijection.** By rotation on $S^1$, center tip arc $I_0$ symmetrically at $0$:
$$
\theta_0 = -d_0, \quad \theta_1 = +d_0, \qquad
\theta_2 = m_2 - d_2, \quad \theta_3 = m_2 + d_2, \qquad
\theta_4 = m_4 - d_4, \quad \theta_5 = m_4 + d_4,
$$
where $d_0, d_2, d_4 > 0$ are the tip half-widths ($\alpha_{2q} = 2 d_{2q}$). Grouping opposite endpoints of each tip arc, the closure condition $\sum_{k=0}^5 e^{i\theta_k} = 0$ becomes the exact triangle identity
$$
L_0 + L_1 e^{i m_2} + L_2 e^{i m_4} = 0, \qquad L_q := \cos d_{2q} \in (0, 1).
$$
Hence $(m_2, m_4)$ are uniquely determined by the Law of Cosines:
$$
m_2 = \arccos\!\left(-\frac{L_0^2 + L_1^2 - L_2^2}{2 L_0 L_1}\right), \qquad
m_4 = 2\pi - \arccos\!\left(-\frac{L_0^2 + L_2^2 - L_1^2}{2 L_0 L_2}\right),
$$
whenever the triangle inequalities $L_0 + L_1 > L_2$, $L_1 + L_2 > L_0$, $L_2 + L_0 > L_1$ and non-overlapping arc inequalities $\alpha_1, \alpha_3, \alpha_5 > 0$ hold. By 3-fold relabeling of the tip edges, every bounded convex equiangular hexagon (up to dilation, translation, and dihedral symmetry) corresponds uniquely to a point in the ordered domain
$$
0 < d_0 \le d_2 \le d_4 < \frac{\pi}{2}.
$$
The rotation angle aligning $\Phi(I_j)$ with outward normal $n_j$ is $\rho = \frac{2\pi}{3} - \frac{1}{6}\sum_{k=0}^5 \theta_k$.

### 2.3. Exact Conformal Potential and Closed-Form Center-Shift Decomposition

Pulling back $u$ to $|w| > 1$, the exterior Neumann data $\partial_r (u \circ \Phi)(e^{i\theta}) = h(\theta) w(\theta)$ (where $h(\theta) = h_j(p)$ on $I_j$) is given by the exact logarithmic single-layer potential
$$
u(\Phi(e^{i\theta})) = -\frac{1}{\pi}\int_0^{2\pi} \log\left|2\sin\frac{\theta - \phi}{2}\right| h(\phi) w(\phi)\,d\phi + C_0
= \frac{1}{\pi}\sum_{m=1}^{\infty} \frac{\widehat{F}_c(m)\cos(m\theta) + \widehat{F}_s(m)\sin(m\theta)}{m} + C_0,
$$
where $\widehat{F}_c(m) = \int_0^{2\pi} h(\phi)w(\phi)\cos(m\phi)\,d\phi$ and $\widehat{F}_s(m) = \int_0^{2\pi} h(\phi)w(\phi)\sin(m\phi)\,d\phi$.

**Symmetric support-distance identity.** Let $V_0, \dots, V_5$ be the vertices of $P$ with centroid $\bar{V} = \frac{1}{6}\sum_{j=0}^5 V_j$. Using closure $\sum_{k=0}^5 \ell_k t_k = 0$, the centered vertices and reference support distances $H_j := n_j \cdot (V_j - \bar{V})$ admit the exact, cancellation-free, cyclically symmetric formulas:
$$
V_j - \bar{V} = \sum_{r=0}^5 \frac{2r - 5}{12}\,\ell_{(j+r)\bmod 6}\, t_{(j+r)\bmod 6}, \qquad
H_j = \frac{\sqrt{3}}{12}\left(2\ell_{(j+1)\bmod 6} + \ell_{(j+2)\bmod 6} + \ell_{(j+4)\bmod 6} + 2\ell_{(j+5)\bmod 6}\right).
$$
Relative to the centroid $\bar{V}$, any interior point $p = \bar{V} + (p_x, p_y)$ shifts the support distances linearly: $h_j(p) = H_j - p_x n_{j,x} - p_y n_{j,y}$.

**Lemma 1 (Exact closed-form center-shift potentials).** *The unique exterior harmonic functions $u_x, u_y$ satisfying $\partial_n u_x = n_x$, $\partial_n u_y = n_y$ on $\partial P$ and $u_x, u_y = O(|x|^{-1})$ at infinity are given explicitly on $\partial P$ (up to additive constants) by*
$$
u_x(\Phi(e^{i\theta})) = x(\Phi(e^{i\theta})) - 2\cos(\theta + \rho), \qquad
u_y(\Phi(e^{i\theta})) = y(\Phi(e^{i\theta})) - 2\sin(\theta + \rho).
$$
*Proof.* Write $\Phi(w) = x(w) + i y(w) = e^{i\rho} w + c_0 + O(w^{-1})$ for $|w| > 1$. Define two harmonic functions on $\{|w| > 1\}$:
$$
U_x(w) := x(w) - \mathrm{Re}\!\left(e^{i\rho} w + \frac{e^{-i\rho}}{w}\right), \qquad
U_y(w) := y(w) - \mathrm{Im}\!\left(e^{i\rho} w - \frac{e^{-i\rho}}{w}\right).
$$
Both are harmonic on $\{|w| > 1\}$ and bounded at infinity (as the $e^{i\rho} w$ growth cancels identically). On the unit circle $w = e^{i\theta}$, since $i e^{i\theta}\Phi'(e^{i\theta}) = w(\theta) t(\theta)$ and $n = -i t$, the outward radial derivative of $\Phi$ is $\partial_r \Phi(e^{i\theta}) = e^{i\theta}\Phi'(e^{i\theta}) = w(\theta)\, n(\theta)$. Meanwhile, on $|w| = 1$,
$$
\partial_r\!\left(e^{i\rho} w + \frac{e^{-i\rho}}{w}\right) = e^{i\rho} e^{i\theta} - e^{-i\rho} e^{-i\theta} = 2i\sin(\theta+\rho), \qquad
\partial_r\!\left(e^{i\rho} w - \frac{e^{-i\rho}}{w}\right) = e^{i\rho} e^{i\theta} + e^{-i\rho} e^{-i\theta} = 2\cos(\theta+\rho),
$$
so $\mathrm{Re}\,\partial_r(e^{i\rho} w + e^{-i\rho}/w) = 0$ and $\mathrm{Im}\,\partial_r(e^{i\rho} w - e^{-i\rho}/w) = 0$ identically on $|w| = 1$! Therefore $\partial_r U_x(e^{i\theta}) = w(\theta) n_x(\theta)$ and $\partial_r U_y(e^{i\theta}) = w(\theta) n_y(\theta)$, i.e., $\partial_n u_x = n_x$ and $\partial_n u_y = n_y$ on $\partial P$. Finally, on $|w| = 1$, $\mathrm{Re}(e^{i\rho}e^{i\theta} + e^{-i\rho}e^{-i\theta}) = 2\cos(\theta+\rho)$ and $\mathrm{Im}(e^{i\rho}e^{i\theta} - e^{-i\rho}e^{-i\theta}) = 2\sin(\theta+\rho)$, yielding the stated boundary formulas. $\square$

Consequently, the full potential for **any** interior center $p = \bar{V} + (p_x, p_y) \in P$ is **exactly affine in $(p_x, p_y)$**:
$$
u(x; p) = u^{(0)}(x) - p_x\, u_x(x) - p_y\, u_y(x) + C_0,
$$
where $u^{(0)}$ is the centroid potential ($\partial_n u^{(0)} = H_j$). This eliminates the 2D search over $p \in P$ completely: every Cahn–Hoffman linear functional is affine in $p$, so its minimum over the convex hexagon $P$ is attained at one of the **six vertices $V_0, \dots, V_5$**!

---

## 3. Certified Lower Bound: $T_* > 0.7508113792$

Consider a threefold-symmetric alternating hexagon $P(c)$ parametrized by $c = \cos(3 d_0) \in (0, 1)$, centered at $p = 0$. In the 3-fold reduced angle $\phi = 3\theta \in [0, \pi]$, the tip half-arc is $[0, \alpha]$ ($\alpha = \arccos c$) and the broad half-arc is $[\alpha, \pi]$, with boundary speed $w(\phi) = |2(\cos\phi - c)|^{1/3}$ and moments
$$
S_m(c) = \int_0^\alpha \cos(m\phi)\,(2(\cos\phi - c))^{1/3}\,d\phi, \qquad
L_m(c) = \int_\alpha^\pi \cos(m\phi)\,(2(c - \cos\phi))^{1/3}\,d\phi.
$$
The full facet lengths are $s = \frac{2}{3}S_0$, $\ell = \frac{2}{3}L_0$, triangularity $T = \frac{\ell - s}{\ell + s}$, and support-distance ratio $t = \frac{h_{\text{tip}}}{h_{\text{broad}}} = \frac{2\ell + s}{\ell + 2s} \in (1, 2)$. Normalizing $h_{\text{broad}} = 1$, $h_{\text{tip}} = t$, the exterior potential on $\partial P$ has the exact cosine expansion
$$
u(\phi) = \sum_{m=1}^{\infty} B_m \cos(m\phi) + C_0, \qquad
B_m = -\frac{2\big(t S_m + L_m\big)}{3\pi m},
$$
with exact integration-by-parts bounds $|S_m| \le a_s / m$, $|L_m| \le a_\ell / m$ ($a_s = (2(1-c))^{1/3}$, $a_\ell = (2(1+c))^{1/3}$), hence $|B_m| \le D / m^2$ where $D = \frac{2(t a_s + a_\ell)}{3\pi}$.

Choosing an explicit strictly positive kinetic resistance $b > 0$, the facet-mean equations $\bar{u}_s + d_b = b t + \Gamma/s$ and $\bar{u}_\ell + d_b = b + \Gamma/\ell$ uniquely fix
$$
\Gamma = \frac{\bar{u}_s - \bar{u}_\ell - b(t - 1)}{1/s - 1/\ell}, \qquad
d_b = b + \frac{\Gamma}{\ell} - \bar{u}_\ell.
$$
Because $u(\phi)$ is even on each facet, $Q_i(0) = 0$, $Q_i(\ell_i/2) = \Gamma/2$, and $Q_i(\ell_i) = \Gamma$, the full Cahn–Hoffman condition $0 \le Q_i(s) \le \Gamma$ holds on all six facets if:
1. $\Gamma > 0$;
2. On the tip half-edge $[0, \alpha]$, $u(\phi) + d_b - b t > 0$ everywhere (so $Q_{\text{tip}}$ is strictly increasing from $0$ to $\Gamma$);
3. On the broad half-edge $[\alpha, \pi]$, $u(\phi) + d_b - b > 0$ on $[\alpha, \phi_{\text{pos}}]$ and the running central integral $I(\phi) = \int_\phi^\pi (u(\tau) + d_b - b)\frac{w(\tau)}{3}\,d\tau$ satisfies $|I(\phi)| < \Gamma/2$ for all $\phi \in [\phi_{\text{pos}}, \pi]$.

**Certified verification (Stage 2 of `verify.py`, 128-bit Arb, $M = 4096$, $N = 16384$):**
At $c = \frac{7849364}{10000000}$ with explicit **$b = 10^{-8} > 0$**:
- $\Gamma = [0.0386242 \pm 4.29 \times 10^{-8}] > 0$,
- $\min_{\phi \in [0, \alpha]} (u(\phi) + d_b - b t) \ge 0.121373 > 0$,
- Broad normalized central integral $I(\phi)/(\Gamma/2) \in [-0.99999125,\; +4.65 \times 10^{-7}] \subset (-1, 1)$ everywhere (incorporating rigorous Fourier-tail, Lipschitz cell-excursion, and second-derivative trapezoidal remainders),
- $T(c) = [0.7508113792362 \pm 1.27 \times 10^{-14}] \implies \mathbf{T_* > 0.7508113792}$.

---

## 4. Certified Analytic Domain Reduction ($d_4 < 0.80$) and Oscillation Constant

**Lemma 2 (Uniform speed bound and broad-arc lower bound).** *For every bounded convex equiangular hexagon with $\mathrm{cap}(P) = 1$ and $T(P) \ge 3/4$:*
1. *$0 \le w(\theta) \le 2$ for all $\theta \in S^1$, and $\mathrm{perim}(P) \ge 2\pi$.*
2. *Every broad arc width satisfies $\alpha_1, \alpha_3, \alpha_5 > \pi/4 > 0.785$.*
3. *The maximal tip half-width satisfies $d_4 < 4/5 = 0.80$.*

*Proof.*
1. By $\sum_{k=0}^5 e^{i\theta_k} = 0$, $\sum_{k=0}^5 |e^{i\theta} - e^{i\theta_k}|^2 = \sum_{k=0}^5 (2 - 2\cos(\theta - \theta_k)) = 12$. By AM–GM, $\prod_{k=0}^5 |2\sin\frac{\theta-\theta_k}{2}|^2 \le (12/6)^6 = 2^6$, hence $w(\theta) \le 2$. By Cauchy's integral formula applied to $\Phi'(w) = e^{i\rho}(1 + O(w^{-2}))$, $\mathrm{perim}(P) = \int_0^{2\pi} |\Phi'(e^{i\theta})|\,d\theta \ge \left|\int_{|w|=1} \Phi'(w)\,dw/w\right| = 2\pi$.
2. By hexagon closure, $\ell_k - \ell_{(k+3)\bmod 6} = \frac{1}{3}\big((\ell_1+\ell_3+\ell_5) - (\ell_0+\ell_2+\ell_4)\big) = \frac{T}{3}\mathrm{perim}(P)$ for every broad edge $k \in \{1, 3, 5\}$. Hence $\ell_k > \frac{T}{3}\mathrm{perim}(P) \ge \frac{1}{4}\mathrm{perim}(P) \ge \frac{\pi}{2}$. Since $w \le 2$, $\alpha_k \ge \ell_k / 2 > \pi/4$.
3. Because $\alpha_1 + \alpha_3 + \alpha_5 > 3\pi/4$, we have $2 d_4 < 2\pi - 3\pi/4 = 5\pi/4$, so $d_4 < 5\pi/8$. Suppose $d_4 \ge 0.80$. Center tip arc $4$ at $0$; then the four other prevertices lie outside $(-d_4 - \pi/4,\; d_4 + \pi/4)$, so for every $u \in [-0.80, 0.80]$ their circular distance to $u$ is at least $\pi/4 + (d_4 - |u|) \ge \pi/4 + 0.80 - |u| \in (0, 7\pi/8) \subset (0, \pi)$. Since $\sin(x/2)$ is increasing on $[0, \pi]$ and $\cos u - \cos d_4 \ge \cos u - \cos(0.80)$,
$$
\ell_4 \ge 2 \int_0^{0.80} \big(2(\cos u - \cos 0.80)\big)^{1/3} \left(2\sin\frac{\pi/4 + 0.80 - u}{2}\right)^{4/3} du.
$$
Meanwhile $\mathrm{perim}(P) - \ell_4 \le 2(2\pi - 2 d_4) \le 4(\pi - 0.80)$. On the other hand, $T \ge 3/4$ implies $\ell_4 \le \ell_0 + \ell_2 + \ell_4 = \frac{1-T}{2}\mathrm{perim}(P) \le \frac{1}{8}\mathrm{perim}(P)$, hence $\frac{\ell_4}{\mathrm{perim}(P) - \ell_4} \le \frac{1}{7}$. Evaluating the monotone decreasing integrand by a 512-cell right-endpoint Riemann sum in 128-bit Arb (Stage 1 of `verify.py`) certifies
$$
\frac{\ell_4}{\mathrm{perim}(P) - \ell_4} \ge g(0.80) \ge 0.14589963 > \frac{1}{7} = 0.14285714\ldots,
$$
a contradiction. Thus $d_4 < 0.80$. $\square$

**Lemma 3 (Oscillation constant and tip-length bound).**
1. *For any $P$ with $\mathrm{cap}(P) = 1$ and any $p \in P$, $0 \le h(\phi)w(\phi) \le 2\operatorname{diam}(P)$, and $\int_0^{2\pi} (-\log|2\sin(\phi/2)|)\,d\phi = 0$, so splitting the kernel into positive and negative parts yields*
$$
\max_{\partial P} u(\cdot; p) - \min_{\partial P} u(\cdot; p) \le 2 C_{\mathrm{osc}} \operatorname{diam}(P), \qquad
C_{\mathrm{osc}} := \frac{1}{\pi}\int_0^{2\pi} \left|\log\left|2\sin\frac{\phi}{2}\right|\right| d\phi = \frac{8}{\pi}\int_0^{\pi/6} (-\log(2\sin t))\,dt.
$$
*Stage 1 certifies $C_{\mathrm{osc}} = [1.2922638 \pm 7.3 \times 10^{-8}] < 1.300786$.*
2. *For any tip arc $j \in \{0, 2, 4\}$ of half-width $d_j > 0$, $|2\sin\frac{\theta\pm d_j}{2}| \le |\theta \pm d_j|$ and each of the other four chords is $\le 2$, so*
$$
w(\theta) \le 2^{4/3} (d_j^2 - \theta^2)^{1/3} \le 2^{4/3} d_j^{2/3}, \qquad
\ell_j \le 2^{4/3} B\!\left(\tfrac{1}{2}, \tfrac{4}{3}\right) d_j^{5/3}.
$$
*Stage 1 certifies $2^{4/3} B(1/2, 4/3) = [4.239933001 \pm 3.2 \times 10^{-10}] < 4.25285584$.*

---

## 5. Universal Infeasibility Certificate ($T_* \le 0.7540$)

### 5.1. Dual Cahn–Hoffman Infeasibility Functional

Suppose $(P, p, b, \Gamma, u, C)$ is an admissible profile with $b > 0$, $\Gamma > 0$, and $p \in P$.

**Upper bound on $\Gamma$ from unweighted facet averages.** Integrating $Q_j(\ell_j) = \Gamma$ gives $\bar{u}_j(p) - b h_j(p) = \Gamma/\ell_j$, where $\bar{u}_j(p) = \frac{1}{\ell_j}\int_{E_j} u(\cdot; p)\,ds$. Taking the unweighted alternating mean $\frac{1}{3}\sum_{j=0}^5 (-1)^j (\cdot)$ yields
$$
\frac{1}{3}\sum_{j=0}^5 (-1)^j \bar{u}_j(p) - \frac{b}{3}\sum_{j=0}^5 (-1)^j h_j(p) = \Gamma\, D_{\mathrm{inv}}, \qquad
D_{\mathrm{inv}} := \frac{1}{3}\left(\frac{1}{\ell_0} + \frac{1}{\ell_2} + \frac{1}{\ell_4} - \frac{1}{\ell_1} - \frac{1}{\ell_3} - \frac{1}{\ell_5}\right).
$$
Notice that $\sum_{j=0}^5 (-1)^j n_j = 0$, so $\sum_{j=0}^5 (-1)^j h_j(p) = \sum_{j=0}^5 (-1)^j H_j = \frac{\sqrt{3}}{6}\big((\ell_1+\ell_3+\ell_5) - (\ell_0+\ell_2+\ell_4)\big) > 0$ whenever $T(P) > 0$ (independent of $p$!). Since $b > 0$ and $D_{\mathrm{inv}} > 0$ whenever $T(P) > 0$ (in fact $\ell_k > \ell_{(k+3)\bmod 6}$ for $k=1,3,5$ when $T > 0$), we obtain the **strict upper bound**
$$
\Gamma < \Gamma_{\mathrm{unw}}(P, p) := \frac{U_{\mathrm{diff}}(P, p)}{D_{\mathrm{inv}}}, \qquad
U_{\mathrm{diff}}(P, p) := \frac{1}{3}\big(\bar{u}_0 + \bar{u}_2 + \bar{u}_4 - \bar{u}_1 - \bar{u}_3 - \bar{u}_5\big).
$$

**Lower bound on $\Gamma$ from smooth symmetric bumps on broad facets.** On each broad edge $E_k$ ($k \in \{1, 3, 5\}$), let $\psi \in W^{1,\infty}([0, 1])$ be the fixed symmetric unimodal trapezoid bump
$$
\psi(s) = \begin{cases}
0 & s \in [0, \tfrac{9}{32}] \cup [\tfrac{23}{32}, 1], \\
32(s - \tfrac{9}{32}) & s \in [\tfrac{9}{32}, \tfrac{5}{16}], \\
1 & s \in [\tfrac{5}{16}, \tfrac{11}{16}], \\
32(\tfrac{23}{32} - s) & s \in [\tfrac{11}{16}, \tfrac{23}{32}],
\end{cases}
$$
evaluated in conformal arc-parameter $s = (\theta - \theta_k)/\alpha_k \in [0, 1]$. Integrating by parts against $Q_k'(s_{\mathrm{arc}}) = u(x_k(s_{\mathrm{arc}})) - b h_k(p) = u - \bar{u}_k + \Gamma/\ell_k$:
$$
\int_{E_k} \psi\big(\bar{u}_k - u\big)\,ds - \frac{\Gamma}{\ell_k}\int_{E_k} \psi\,ds = -\int_{E_k} \psi\, Q_k'\,ds = \int_{E_k} \psi'\, Q_k\,ds.
$$
Because $\psi' \ge 0$ on $[0, 1/2]$ with total rise $+1$, $\psi' \le 0$ on $[1/2, 1]$ with total fall $-1$, and $0 \le Q_k \le \Gamma$ everywhere, we have $\int_{E_k} \psi'\, Q_k\,ds \le \Gamma \cdot 1 - 0 \cdot 1 = \Gamma$! Rearranging gives, for each $k \in \{1, 3, 5\}$,
$$
L_k(P, p) := \int_{E_k} \big(\psi - r_k\big)(-u(\cdot; p))\,ds \le \Gamma\, W_k, \qquad
r_k := \frac{1}{\ell_k}\int_{E_k}\psi\,ds, \quad W_k := 1 + r_k.
$$
Taking any nonnegative weights $\alpha_1, \alpha_3, \alpha_5 \ge 0$ (not all zero) yields the **valid lower bound**
$$
\Gamma \ge \Gamma_{\min}^{\mathrm{broad}}(P, p; \alpha) := \frac{\sum_{k \in \{1,3,5\}} \alpha_k L_k(P, p)}{\sum_{k \in \{1,3,5\}} \alpha_k W_k}.
$$

**Theorem 1 (Vertex-evaluated infeasibility certificate).** *Fix $T_{\mathrm{hi}} \in (3/4, 1)$. For any hexagon $P$, any nonnegative weights $\alpha_1, \alpha_3, \alpha_5 \ge 0$ ($\sum \alpha_k > 0$), and any $\lambda \ge 0$, define the affine-in-$p$ functional*
$$
\Phi(P, p; \alpha, \lambda) := \Gamma_{\min}^{\mathrm{broad}}(P, p; \alpha) - \Gamma_{\mathrm{unw}}(P, p) + \lambda\big(T_{\mathrm{hi}} - T(P)\big).
$$
*If either*
1. *$\min_{m \in \{0,\dots,5\}} \Phi(P, V_m; \alpha, \lambda) > 0$, or*
2. *$\min_{m \in \{0,\dots,5\}} \Gamma_{\min}^{\mathrm{broad}}(P, V_m; \alpha) > \frac{2 C_{\mathrm{osc}} \operatorname{diam}(P)}{D_{\mathrm{inv}}}$,*

*then no admissible growth profile exists for $P$ with $T(P) \ge T_{\mathrm{hi}}$ and any interior center $p \in P$.*

*Proof.* By Lemma 1, both $\Gamma_{\min}^{\mathrm{broad}}(P, p; \alpha)$ and $\Gamma_{\mathrm{unw}}(P, p)$ are affine functions of $p \in P$, so their minimum over the convex polygon $P$ is attained at a vertex $V_m$. If (1) holds and $T(P) \ge T_{\mathrm{hi}}$, then $\lambda(T_{\mathrm{hi}} - T(P)) \le 0$, whence $\Gamma_{\min}^{\mathrm{broad}}(P, p; \alpha) > \Gamma_{\mathrm{unw}}(P, p)$ for every $p \in P$, contradicting $\Gamma_{\min}^{\mathrm{broad}} \le \Gamma < \Gamma_{\mathrm{unw}}$. If (2) holds, Lemma 3 gives $\Gamma_{\mathrm{unw}}(P, p) \le \frac{2 C_{\mathrm{osc}}\operatorname{diam}(P)}{D_{\mathrm{inv}}} < \Gamma_{\min}^{\mathrm{broad}}(P, p; \alpha)$ for every $p \in P$, giving the same contradiction. $\square$

### 5.2. Smooth $L^2$-Regularized Fourier Derivatives and Self-Certified `FE_UPWARD` Arithmetic

To certify Theorem 1 across 3D boxes $B = [a_0, b_0] \times [a_2, b_2] \times [a_4, b_4]$ with only 85,583 total leaves, we use a **centered-form mean-value enclosure** $\Phi(B) \subset \Phi(m_B) \pm \sum_{q=0}^2 \sup_B |\partial_{d_{2q}} \Phi|\, r_q$ with the following exact analytic techniques:
- **Exact derivative decomposition**: Writing the double integral $I(F, G) = -\frac{1}{\pi}\iint \log|2\sin\frac{\theta-\phi}{2}| F(\theta) G(\phi)\,d\theta\,d\phi$ in arc-normalized coordinates $s, t \in [0, 1]$ splits $\partial_q I$ into:
  - *Term 1 (Fourier + per-arc phase-centered Parseval tail)*: involving the $L^2$-smooth density derivatives $\partial_q(w_j \alpha_j) = c_{j,q} w_j \alpha_j + \tilde{v}_{j,q} \alpha_j$ where $c_{j,q} = \frac{5}{3}\frac{\alpha'_j}{\alpha_j}$ cancels endpoint singularities algebraically (and cancels identically in ratios such as $r_k$, $c_{A,j} w_j$, and $u_x, u_y$); Fourier modes are computed by phase-centered cubic Filon quadrature around $\mu_j = \frac{1}{2}(\theta_j + \theta_{j+1})$ using certified interval phases $h_p = \alpha_{\mathrm{mid}} \cdot \mathrm{dsh}_{\mathrm{iv}}$ and $t_{m,p} = \alpha_{\mathrm{mid}} \cdot (s_{m,\mathrm{iv}} - \frac{1}{2})$ so per-arc Parseval tail norms are invariant under $\mu_j$ phase wrapping. For $x = mh$, the large-phase ($|x| \ge 0.4$) cubic Filon sine moment uses the exact identity
    $$
    I_3(m, h) = \int_{-h}^{h} u^3 \sin(mu)\,du = \frac{2\big((3x^2 - 6)\sin x + (6x - x^3)\cos x\big)}{m^4},
    $$
    paired with the certified power-series branch for $|x| < 0.4$; both phase branches and the broad-facet cell ($d_0 = d_2 = d_4 = 0.221$, $s \in [1/4, 17/64]$, $m = 80$, exact integral $0.000110178766544805$) are cross-checked against 128-bit Arb in Stage 4.
  - *Term 2 (smooth 2D kernel integral)*: $-\frac{1}{2\pi}\sum_{j,k} \iint \cot\frac{\theta_j(s)-\theta_k(t)}{2}\partial_q(\theta_j(s)-\theta_k(t)) F_j(s) G_k(t)\,ds\,dt$, where same-arc ($j=k$) and adjacent-corner singularities cancel via the smooth function $x\cot x$, using exact $(j,k) \leftrightarrow (k,j)$ kernel symmetry and sign-change-safe Taylor-2 bounds on ramp cells of $\psi_k - r_k$. Every fine quadrature grid is refined to include all breakpoints of the active coarse kernel grid `GRID_K2D_*` (verified by an always-active containment invariant $s_0 \ge g_a, s_1 \le g_{a+1}$ on every fine cell), and the first-moment cell integrals $W_{m1}, C_{m1}$ include the full degree-4 expansion
    $$
    \int_{-h}^{h}\!\left(d_{s,m} + \frac{u}{\alpha_j}\right)\!\bigl(c_0 + c_1 u + c_2 u^2 + c_3 u^3 + R_4(u)\bigr)\,du
    = d_{s,m} I_0 + \frac{1}{\alpha_j}\!\left(\frac{2}{3}h^3 c_1 + \frac{2}{5}h^5 c_3\right) + \frac{1}{\alpha_j}\int_{-h}^{h} u R_4(u)\,du,
    $$
    including the exact cubic term $\frac{2}{5}h^5 c_3/\alpha_j$ with rigorous remainder bound $\frac{1}{3} d_h h^5 |c_4(B)| \le d_h \cdot e_c$.
- **Tiny-tip slab $d_0 \in (0, 0.004000]$**: Partitioned without gap into Case A ($d_2, d_4 \ge d_{0,\text{cut}}$, 2D centered-form in $(d_2, d_4)$), Case B ($d_0 \le d_2 \le d_{0,\text{cut}} \le d_4$, 1D centered-form in $d_4$), and Case C ($d_0 \le d_2 \le d_4 \le d_{0,\text{cut}}$, 0th-order), using Lemma 3 on every tiny tip arc and smooth $\operatorname{xcotx}$ bounds across tiny tips so no division by $d_0$ occurs anywhere.
- **Zero `libm` rounding trust (`FE_UPWARD`) and strict 6-vertex finiteness**: Every thread activates and verifies IEEE-754 hardware `FE_UPWARD` rounding (`-frounding-math -ffp-contract=off -fno-fast-math`), representing $[l, h]$ as `(-l, h)`. Centered radii are computed as `rad_around(m) = max(hi - m, mlo + m)` around clamped `m = mid()` (with `abs_hi()` and `rad_around()` explicitly returning `NaN` on non-finite intervals), quadrature midpoints and half-widths are evaluated in interval arithmetic (`0.5*(iv(s0)+iv(s1))`, `0.5*(iv(s1)-iv(s0))`), `sincos_lin_ser5` computes all Taylor coefficients in pure `iv` arithmetic, all hex constants (including $\sqrt{3}/2$ and $2/5$) are verified against 128-bit Arb, and every elementary root routine (`sqrt_nonneg`, `cbrt_nonneg`, `acos_iv`) verifies its final bracket after its capped `nextafter` loop and falls back to certified bisection and/or exact conservative bounds (`0`, `max(1, a_h)`/`+inf`, or `PI_IV.hi`) if not satisfied. Every vertex-obstruction acceptance check across `run_slab` (Cases A, B, and C) and `run_main_3d` (including `recompute_pt`, `Phi`, and `Gb` reductions) uses `strict_min_6` (requiring `std::isfinite` on all six vertices $m \in \{0,\dots,5\}$ and rejecting/splitting if any vertex bound or upper bound is `NaN` or $\pm\infty$), and all upper-bound maxima (`diam_hi`, `u_0th_hi`, `Gunw_hi`) propagate non-finite values to $+\infty$ via `strict_max_ub`. All primitives—including both Filon phase branches, the broad-facet cell $[1/4, 17/64]$ at $d_0=d_2=d_4=0.221, m=80$ (exact Arb $0.000110178766544805$, strictly enclosed by $[0.000110178526496054,\; 0.000110179001421205]$), the tip-cell $[9/32, 5/16]$ first-moment integral at $d_0=d_2=d_4=7/32$ (exact Arb $5.2192313\times 10^{-7}$, strictly enclosed by $[5.219080\times 10^{-7}, 5.219377\times 10^{-7}]$), 6-vertex NaN/Inf rejection (`NAN_GUARD`), and all coarse-grid refinements—are independently cross-checked across 1,633 evaluations against 128-bit Arb in Stage 4 of `verify.py`.

---

## 6. Certified Threefold-Symmetric Upper Bound ($T_*^{\mathrm{sym}} \le 0.7508170666$)

**Lemma 4 (Threefold averaging reduction).** *If a threefold-symmetric alternating hexagon $P(c)$ admits an admissible growth profile $(P(c), p, b, \Gamma, u, C)$ for some interior point $p \in P(c)$ and $b, \Gamma > 0$, then it also admits a centered ($p = 0$), threefold-symmetric, facet-even profile with the same $b, \Gamma > 0$.*

*Proof.* Let $R$ denote rotation by $2\pi/3$ around $0$ and $S$ denote reflection across a symmetry axis of $P(c)$. Because $P(c)$ is invariant under the 6-element dihedral group $D_3 = \langle R, S\rangle$, the Neumann PDE, far-field log asymptotics, and Cahn–Hoffman integral $Q_i(s) = \int_0^s (u - b h_i)\,dr$ are linear in $(p, u, C)$, and the constraint $0 \le Q_i(s) \le \Gamma$ ($Q_i(\ell_i) = \Gamma$) is convex, averaging the six transformed profiles $(g p, b, \Gamma, u \circ g^{-1}, C)$ over $g \in D_3$ produces an admissible profile with center $\bar{p} = \frac{1}{6}\sum_{g \in D_3} g p = 0$ and $D_3$-invariant potential $\bar{u}$. $\square$

For a centered $D_3$-invariant profile on $P(c)$ with $b > 0$, $\Gamma < \Gamma_0(c) := \frac{\bar{u}_s - \bar{u}_\ell}{1/s - 1/\ell}$. Fixing the exact cut angle $\phi_* = \frac{691}{1024}\pi \in (\arccos c, \pi)$, the upper Cahn–Hoffman bound $Q(\phi_*) \le \Gamma$ requires $J(c; \phi_*) := \int_{\phi_*}^\pi (\bar{u}_\ell - u(\phi))\frac{w(\phi)}{3}\,d\phi \le \Gamma\big(\frac{1}{2} + \frac{\ell_*}{\ell}\big)$. Hence no admissible profile exists whenever
$$
\Delta(c; \phi_*) := J(c; \phi_*) - \Gamma_0(c)\left(\frac{1}{2} + \frac{\ell_*(c)}{\ell(c)}\right) \ge 0.
$$
By Leibniz's rule on the moment integrals, $|S_m'(c)| \le -S_0'(c)$ and $|L_m'(c)| \le L_0'(c)$ for all $m \ge 0$, which combined with $|S_m| \le a_s/m$, $|L_m| \le a_\ell/m$, $|P_m| \le a_\ell/m$ yields an explicit, elementary 128-bit Arb Lipschitz bound $|\Delta'(c; \phi_*)| \le L_\Delta \le 6.0364363$ on $[0.784942, 0.788200]$. Since $T(c)$ is strictly increasing in $c$ ($S_0$ strictly decreases and $L_0$ strictly increases with $c$) and $T(0.7882) = [0.75412813624 \pm 3.5 \times 10^{-12}] > 0.7540$, all $c \ge 0.7882$ are ruled out by Theorem 1 ($T_* \le 0.7540$). Stage 3 of `verify.py` covers $c \in [0.784942, 0.788200]$ by 568 exact 128-bit Arb DFT evaluations with rigorous Lipschitz step margins, certifying $\Delta(c; \phi_*) > 0$ on the entire interval and hence $T_*^{\mathrm{sym}} \le T(0.784942) < 0.7508170666$. As an additional sanity check, Stage 3 certifies the failing control $c = 4/5$ ($T \approx 0.766160675$, $\Delta \approx +0.00161 > 0$), consistent with `#3383`.

---

## 7. Independent Verification Summary

Running the standalone verifier `submission/verify.py` under `python3 -u -B -I -W error` (and safe under `python3 -O`, with zero reliance on `assert` statements) in a clean isolated directory executes all six certification stages from scratch:

1. **Stage 1 (128-bit Arb):** Certifies $g(0.80) = 0.1458996334 > 1/7 \implies d_4 < 0.80$, $2^{4/3}B(1/2,4/3) = 4.239933001 < 4.25285584$, $C_{\mathrm{osc}} = 1.2922638 < 1.300786$, and 7/7 C++17 hex interval constants (including $\sqrt{3}/2$ and $2/5$).
2. **Stage 2 (128-bit Arb):** Certifies $T_* > 0.7508113792$ at $c = 7849364/10000000$ with explicit $b = 10^{-8} > 0$.
3. **Stage 3 (128-bit Arb):** Certifies control $c = 4/5$ infeasible and covers $c \in [0.784942, 0.788200]$ via 568 exact Arb points with $L_\Delta \le 6.0364363$ and valid bridge $T(0.7882) = 0.75412813624 > 0.7540$ into the repaired universal certificate, proving $T_*^{\mathrm{sym}} \le 0.7508170666$.
4. **Stage 4 (C++17 `FE_UPWARD` + Arb):** Compiles the embedded certifier with `-O3 -std=c++17 -frounding-math -ffp-contract=off -fno-fast-math -pthread` and verifies 1,633/1,633 checks against 128-bit Arb, including `sincos_lin_ser5`, centered `mid`/`rad`, root-fallback boundary cases, both phase branches ($|x| < 0.4$ and $|x| \ge 0.4$) of cubic Filon kernels $I_0,\dots,I_3$, the broad-facet cell $[1/4, 17/64]$ at $d_0=d_2=d_4=0.221, m=80$ (old buggy $I_3$ upper bound $0.000110167374670187 < \text{Arb } 0.000110178766544805 \in [0.000110178526496054,\; 0.000110179001421205]$), 6-vertex NaN/Inf rejection (`NAN_GUARD=OK`), coarse-grid refinement across all tiers (`GRID_REFINE=OK`), and the tip-cell $[9/32, 5/16]$ first-moment counterexample at $d = 7/32$ (old omitted-cubic upper bound $5.216571 \times 10^{-7} < \text{Arb } 5.219231 \times 10^{-7} \in [5.219080 \times 10^{-7}, 5.219377 \times 10^{-7}]$).
5. **Stage 5 (C++17 `FE_UPWARD`):** Certifies the entire tiny-tip slab $d_0 \in (0, 0.0040000000000000001]$, $d_0 \le d_2 \le d_4 \le 0.80000000000000005$ across 13,270 leaves (`ORD=554, DOM=88, T_PRUNE=3066, PASS=9562`, `splits=12902`, `TREE_OK=TRUE`) with strict 6-vertex finiteness enforced on every accepted leaf.
6. **Stage 6 (C++17 `FE_UPWARD`):** Certifies the entire main 3D domain $[0.0039999999999999992, 0.80000000000000005]^3$ ($d_0 \le d_2 \le d_4$) for $T_* \le 0.7540$ across 72,313 leaves (`ORD=5348, DOM=32, T_PRUNE=4625, PHI_PASS=62308`, `splits=72312`, `TREE_OK=TRUE`) with strict 6-vertex finiteness enforced on every accepted leaf, overlapping both the slab at $d_0 = 0.004$ and the analytic tail at $d_4 = 0.80$.

Exact unedited stdout from the clean fresh-copy verification run is recorded in `check_output.txt`.

---

## References

- Problem statement & baseline bounds (`PC-90387`): `https://openrsi.foundation/openrsi-physics/#commons/p/PC-90387`, `OpenRSI-Foundation/physics-commons#3383`, and companion repository `https://github.com/DelicateNorman/six-facet-growth/tree/bc5414c1ebdfab7d73a86364afce47b0d4101326`.
- Prior accepted submission (`PC-90387`): `OpenRSI-Foundation/physics-commons#3578` (Huai-Ming Yu & Qingyun Qian) and materials at `https://github.com/hmyuuu/OP/tree/97fb942d565937f8dfe587d26c9d64aa6a1c8bb0/problems/PC-090387-hexagonal-crystal-flat-facets`.
- Background literature cited in the problem statement:
  - *Triangular Snowflakes: Growing Structures with Three-fold Symmetry using a Hexagonal Ice Crystal Lattice*, `https://arxiv.org/abs/2106.09809`.
  - *Stability of facets of crystals growing from vapor*, `https://doi.org/10.3934/dcds.2006.14.689`.
  - *Existence of self-similar evolution of crystals grown from supersaturated vapor*, `https://doi.org/10.4171/IFB/107`.
