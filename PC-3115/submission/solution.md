# Sharp Semiclassical Bounds for Sublinear Dirichlet Riesz Means (PC-3115)

## 1. Executive Summary and Main Results

Let $\Omega \subset \mathbb{R}^d$ ($d \ge 2$) be a bounded open set, and let $0 < \lambda_1(\Omega) \le \lambda_2(\Omega) \le \cdots \to \infty$ denote the eigenvalues of the Dirichlet Laplacian $-\Delta_\Omega^D$ counted with multiplicity. For $\sigma \ge 0$ and $\Lambda > 0$, the **Riesz mean** of order $\sigma$ is
$$R_\sigma(\Lambda; \Omega) := \operatorname{Tr}(-\Delta_\Omega^D - \Lambda)_-^\sigma = \sum_{k \ge 1} (\Lambda - \lambda_k(\Omega))_+^\sigma,$$
with $R_0(\Lambda; \Omega) = N^D(\Lambda; \Omega) = \#\{k \ge 1 : \lambda_k(\Omega) < \Lambda\}$. Its leading semiclassical (Weyl) approximation is $L_{\sigma, d}^{\mathrm{cl}} |\Omega| \Lambda^{\sigma + d/2}$, where
$$L_{\sigma, d}^{\mathrm{cl}} := \frac{\Gamma(\sigma + 1)}{(4\pi)^{d/2}\,\Gamma(\sigma + 1 + d/2)}, \qquad \omega_d := \frac{\pi^{d/2}}{\Gamma(d/2 + 1)}, \qquad L_{0,d}^{\mathrm{cl}} = \frac{\omega_d}{(2\pi)^d}.$$

**Problem PC-3115** asks for which sublinear exponents $\sigma \in (0, 1)$ the sharp semiclassical upper bound
$$R_\sigma(\Lambda; \Omega) \le L_{\sigma, d}^{\mathrm{cl}} |\Omega| \Lambda^{\sigma + d/2} \qquad \text{for all } \Lambda > 0 \tag{1.1}$$
holds. At $\sigma \ge 1$, (1.1) holds for every bounded open set by the classical Berezin–Li–Yau theorem (Berezin 1972; Li–Yau 1983). At $\sigma = 0$, (1.1) is Pólya's conjecture (1954), proved for tiling domains (Pólya 1961), Euclidean balls and sectors (Filonov–Levitin–Polterovich–Sher 2023), and—for every bounded simply connected planar domain $\Omega \subset \mathbb{R}^2$—by Tang and Wang (`arXiv:2610.13139v1`, Theorem 1.2, 9 October 2026), which via Aizenman–Lieb and Laptev lifting immediately implies (1.1) for all $\sigma \ge 0$ on every bounded convex planar domain $\Omega \subset \mathbb{R}^2$ and every Cartesian product $\Omega \times U$ with a simply connected planar factor. In dimensions $d \ge 3$ (where Tang–Wang's planar boundary-transport method does not apply), Frank and Larson (`arXiv:2410.04769`) proved that for every $d \ge 2$ there exists $\gamma_d^D < 1$ such that (1.1) holds for all $\sigma \in [\gamma_d^D, 1]$ and all bounded convex domains $\Omega \subset \mathbb{R}^d$. As Frank and Larson explicitly emphasize in Remark 1.3(b) of `arXiv:2410.04769`, their proof uses **no compactness argument** and is therefore effective in principle, though they refrained from providing numerical values because it relies on unquantified error constants in their earlier papers.

In this work, we establish **three complementary quantitative advances**, with every analytical constant and inequality certified via outward-rounded 40-digit interval arithmetic (`mpmath.iv`) in the standalone verifier `submission/verify.py`:

1. **Prong 1A — First Explicit Numerical, Interval-Certified Sublinear Exponents $\sigma_*(d) < 1$ for All Bounded Convex Domains in Higher Dimensions $d = 3, 4, 5, 6$ (and Higher-Dimensional Prisms / Non-Convex Products).**
   Supplying completely explicit, self-contained proofs of all four analytical pillars (avoiding any unquantified constants from earlier papers), we certify explicit numerical exponents $\sigma_*(d) < 1$ in $d = 3, 4, 5, 6$ (where Tang–Wang Theorem 1.2 does not apply), together with Laptev-lifted sublinear bounds strictly below $1/2$ for convex prisms $\Omega_{\mathrm{conv}} \times (0, L) \subset \mathbb{R}^{d+1}$ ($d \in \{3, 4, 5, 6\}$, i.e., in $\mathbb{R}^4, \dots, \mathbb{R}^7$) and arbitrary non-convex products $\Omega_{\mathrm{conv}} \times U \subset \mathbb{R}^{d+m}$ ($d \in \{3, 4, 5, 6\}$). For completeness we also report the self-contained $d = 2$ exponent $\sigma_*(2) = 1 - 8.0 \times 10^{-9}$ produced by our elementary method, while explicitly noting that as an unconditional Riesz-mean bound in $d = 2$ (and for planar-base prisms/products) it is superseded by Tang–Wang (`arXiv:2610.13139v1`, Theorem 1.2, $\sigma = 0$).

2. **Prong 1B — Sharper Explicit Quantitative Two-Term Weyl Laws at $\gamma = 1$ (Exponents $-1/3$ in $d = 2$ and $-1/4$ in $d \ge 3$) and Explicit Directional-Width Berezin & $\gamma = 0$ Bounds.**
   Direct half-space comparison (with an exact unshifted IMS identity and heat-kernel diagonal bound, avoiding coordinate-distortion errors) improves the quantitative two-term Weyl remainder exponent at $\gamma = 1$ for general bounded convex domains from Frank–Larson's $-1/11$ (`arXiv:1901.09771`) to **$-1/3$ in $d = 2$** ($3.67\times$ exponent gain) and **$-1/4$ in $d \ge 3$** ($2.75\times$ exponent gain), independent of Tang–Wang. We also prove an explicit 1D directional-width Berezin deficit (Theorem 1, valid for all finite-width open sets) and explicit dyadic-cube $\gamma = 0$ remainder constants (Theorem 3).

3. **Prong 2 — Universal Low-to-Moderate Energy Sharp Sublinear Thresholds for All Bounded Open Sets at Moderate $\sigma$ (Zero Convexity and Zero Simple-Connectivity Assumption).**
   Without any convexity, simple connectivity, smoothness, or connectedness hypothesis (covering multiply connected and disconnected planar domains outside Tang–Wang Theorem 1.2 as well as arbitrary open sets in $d = 3, 4$), we prove and certify explicit dimensionless energy thresholds $E_{\mathrm{cert}}(\sigma, d)$ up to which (1.1) holds for **every** bounded open set $\Omega \subset \mathbb{R}^d$ ($d = 2, 3, 4$) using only Faber–Krahn, Krahn–Szegő, and Berezin–Li–Yau. Comparing directly with the volume-only shifted Berezin bound of Wang and Xie (`arXiv:2611.01741v2`, 13 November 2026, Eqs. (1.7) and (1.10)) plus Young extrapolation, Wang–Xie already yields strictly larger thresholds near $\sigma \to 1^-$ (e.g., $E \le 434.65, 472.99, 484.49$ at $\sigma = 0.99$ in $d = 2, 3, 4$, superseding our $71.85, 63.23, 66.63$), whereas Theorem 5 supplies **genuine improvements in the smaller-to-moderate sublinear regime** $\sigma \in \{0.50, 0.75, 0.90\}$ across all three dimensions $d = 2, 3, 4$ ($1.3\times$–$8.6\times$ larger than Wang–Xie + Young, exceeding $\lambda_{2,\mathrm{KS}}$ where Wang–Xie + Young at $\sigma = 0.50, 0.75$ falls below $\lambda_{1,\mathrm{FK}}$).

### Main Theorems

**Theorem 1 (Pillar 1 — Explicit 1D Directional-Width Berezin Inequality at $\gamma = 1$).**
Let $\Omega \subset \mathbb{R}^d$ ($d \ge 2$) be any bounded open set with directional variance $\sigma_1^2 := \operatorname{Var}_\Omega(x_1) = \frac{1}{|\Omega|}\int_\Omega (x_1 - \bar{x}_1)^2\,dx$ along a unit direction $e_1$, and let $L \ge \sigma_1$ be any upper bound on $\sigma_1$. For every $\Lambda > 0$ with $Y := L\sqrt{\Lambda} > 1$,
$$R_1(\Lambda; \Omega) \le L_{1,d}^{\mathrm{cl}} |\Omega| \Lambda^{1+d/2}\left[1 - \frac{d+2}{36\, L^2 \Lambda}\bigl(1 - e_d(Y)\bigr)\right], \tag{1.2}$$
where $e_2(Y) := \frac{1}{4 Y^3}$ and $e_d(Y) := \frac{(d-1)\omega_{d-1}}{8 \omega_d Y^3}$ for $d \ge 3$.
In particular, if $\Omega \subset \mathbb{R}^d$ is a bounded convex domain of inradius $r_{\mathrm{in}}(\Omega)$ and minimal width $w(\Omega)$, then by log-concavity of its 1D marginal ($\sigma_1^2 \le w(\Omega)^2/12$) and Steinhagen's theorem ($w(\Omega) \le \kappa_d r_{\mathrm{in}}(\Omega)$ with $\kappa_d = 2\sqrt{d}$ for odd $d$ and $\kappa_d = 2(d+1)/\sqrt{d+2}$ for even $d$), taking $L_{\mathrm{upper}} = \frac{\kappa_d}{2\sqrt{3}} r_{\mathrm{in}}(\Omega)$ yields, for all $x := r_{\mathrm{in}}(\Omega)\sqrt{\Lambda} > \pi/2$,
$$R_1(\Lambda; \Omega) \le \bigl(1 - \delta_1(d; x)\bigr)\, L_{1,d}^{\mathrm{cl}} |\Omega| \Lambda^{1+d/2}, \qquad \delta_1(d; x) := \frac{d+2}{3\,\kappa_d^2\,x^2}\left(1 - e_d\!\left(\frac{\kappa_d x}{2\sqrt{3}}\right)\right) > 0. \tag{1.3}$$

**Theorem 2 (Pillar 2 — Quantitative Two-Term Weyl Law at $\gamma = 1$ with Exponent $-1/3$ in $d = 2$ and $-1/4$ in $d \ge 3$).**
Let $\Omega \subset \mathbb{R}^d$ ($d \ge 2$) be any bounded convex domain with inradius $r = r_{\mathrm{in}}(\Omega)$, volume $|\Omega|$, and perimeter $P = \mathcal{H}^{d-1}(\partial\Omega)$, and write $x = r\sqrt{\Lambda}$. Define the two-term remainder
$$f^{(1)}(\Lambda; \Omega) := L_{1,d}^{\mathrm{cl}} |\Omega| \Lambda^{1+d/2} - \frac{1}{4} L_{1,d-1}^{\mathrm{cl}} P \Lambda^{(d+1)/2} - R_1(\Lambda; \Omega).$$
Then there exist explicit certified functions $E_{\mathrm{up}}(x), E_{\mathrm{lo}}(x)$ such that for all $x \ge Y_{\mathrm{triv}}(d)$,
$$-E_{\mathrm{up}}(x) \cdot \frac{1}{4} L_{1,d-1}^{\mathrm{cl}} P \Lambda^{(d+1)/2} \le f^{(1)}(\Lambda; \Omega) \le E_{\mathrm{lo}}(x) \cdot \frac{1}{4} L_{1,d-1}^{\mathrm{cl}} P \Lambda^{(d+1)/2},$$
with $E_{\mathrm{two}}(x) := \max(E_{\mathrm{up}}(x), E_{\mathrm{lo}}(x)) \le C_{\mathrm{two}}(d)\, x^{-\beta(d)}$ for all $x \ge X_0(d)$, where $\beta(2) = 1/3$ ($C_{\mathrm{two}}(2) \le 22.40$ for $x \ge 1.8 \times 10^5$) and $\beta(d) = 1/4$ for $d \in \{3, 4, 5, 6\}$ ($C_{\mathrm{two}}(d) \le 44.92, 61.79, 81.17, 104.24$ respectively, directed-rounded).

**Theorem 3 (Pillar 3 — Explicit Dyadic-Cube One-Term Weyl Bound at $\gamma = 0$).**
For every bounded convex domain $\Omega \subset \mathbb{R}^d$ ($d \ge 2$) and every $\mu > 0$ (with $x = r\sqrt{\mu}$), the counting-function discrepancy
$$f^{(0)}(\mu; \Omega) := L_{0,d}^{\mathrm{cl}} |\Omega| \mu^{d/2} - \frac{1}{4} L_{0,d-1}^{\mathrm{cl}} P \mu^{(d-1)/2} - N^D(\mu; \Omega)$$
satisfies the explicit universal bound
$$|f^{(0)}(\mu; \Omega)| \le \bigl(a_0(d) + b_0(d)\ln_+(r\sqrt{\mu})\bigr)\, P \mu^{(d-1)/2}, \tag{1.4}$$
with directed-rounded certified pairs $(a_0, b_0)$ given in Table 1 (e.g., $(6.758, 2.598)$ in $d = 2$ and $(5.429, 1.194)$ in $d = 3$).

**Theorem 4 (Pillar 4 — Certified Explicit Numerical Sublinear Exponents for Bounded Convex Domains, Prisms, and Non-Convex Products).**
1. *(Convex domains)* For every $d \in \{3, 4, 5, 6\}$ (new explicit numerical bounds in higher dimensions, where Tang–Wang's planar theorem does not apply) and via the same elementary method in $d = 2$ (where Tang–Wang `arXiv:2610.13139v1` Theorem 1.2 gives the stronger $\sigma = 0$ bound for all simply connected planar domains), every bounded convex domain $\Omega \subset \mathbb{R}^d$, every $\Lambda > 0$, and every $\sigma \ge \sigma_*(d) = 1 - \varepsilon_*(d)$ satisfy the sharp semiclassical inequality (1.1), where:

| Dimension $d$ | Two-term exponent $-\beta(d)$ | Certified $\varepsilon_*(d)$ | Certified $\sigma_*(d) = 1 - \varepsilon_*(d)$ | Split $X_{\mathrm{split}}$ | High-energy $X_0$ | Prism exponent $\sigma_*^{\mathrm{prism}}(d+1)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $2^*$ | $-1/3$ | $8.0 \times 10^{-9}$ | $1 - 8.0 \times 10^{-9}$ | $9.5 \times 10^3$ | $1.8 \times 10^5$ | $1/2 - 8.0 \times 10^{-9}$ (in $\mathbb{R}^3$)$^*$ |
| $3$ | $-1/4$ | $5.0 \times 10^{-11}$ | $1 - 5.0 \times 10^{-11}$ | $9.5 \times 10^4$ | $1.8 \times 10^8$ | $1/2 - 5.0 \times 10^{-11}$ (in $\mathbb{R}^4$) |
| $4$ | $-1/4$ | $4.0 \times 10^{-12}$ | $1 - 4.0 \times 10^{-12}$ | $3.1 \times 10^5$ | $9.5 \times 10^8$ | $1/2 - 4.0 \times 10^{-12}$ (in $\mathbb{R}^5$) |
| $5$ | $-1/4$ | $5.5 \times 10^{-13}$ | $1 - 5.5 \times 10^{-13}$ | $8.0 \times 10^5$ | $3.8 \times 10^9$ | $1/2 - 5.5 \times 10^{-13}$ (in $\mathbb{R}^6$) |
| $6$ | $-1/4$ | $8.0 \times 10^{-14}$ | $1 - 8.0 \times 10^{-14}$ | $2.0 \times 10^6$ | $1.4 \times 10^{10}$ | $1/2 - 8.0 \times 10^{-14}$ (in $\mathbb{R}^7$) |

$^*$In $d = 2$, the stronger strict counting bound ($\sigma = 0$) for all bounded simply connected planar domains—and hence all planar convex domains and their prisms/products—follows from Tang–Wang (`arXiv:2610.13139v1`, Theorem 1.2). Our genuinely new unconditional Riesz-mean exponents in Theorem 4 are for $d = 3, 4, 5, 6$ and their higher-dimensional prisms ($\mathbb{R}^4, \dots, \mathbb{R}^7$) and products.

2. *(Convex prisms — Laptev lifting)* For every bounded convex domain $\Omega_{\mathrm{conv}} \subset \mathbb{R}^d$ ($d \in \{3, 4, 5, 6\}$) and every $L > 0$, the convex prism $\Omega_{\mathrm{conv}} \times (0, L) \subset \mathbb{R}^{d+1}$ obeys (1.1) for all $\sigma \ge \frac{1}{2} - \varepsilon_*(d) < \frac{1}{2}$.
3. *(Arbitrary non-convex Cartesian products)* For every bounded convex domain $\Omega_{\mathrm{conv}} \subset \mathbb{R}^d$ ($d \in \{3, 4, 5, 6\}$) and **every** bounded open set $U \subset \mathbb{R}^m$ ($m \ge 1$, with zero convexity, smoothness, or connectedness assumption on $U$), the product domain $\Omega_{\mathrm{conv}} \times U \subset \mathbb{R}^{d+m}$ obeys (1.1) for all $\sigma \ge \sigma_*(d)$.

**Theorem 5 (Prong 2 — Universal Low-to-Moderate Energy Thresholds for All Bounded Open Sets).**
For every bounded open set $\Omega \subset \mathbb{R}^d$ ($d \in \{2, 3, 4\}$) with **no** convexity or simple-connectivity assumption, (1.1) holds for all $\Lambda > 0$ satisfying $E := \Lambda |\Omega|^{2/d} \le E_{\mathrm{cert}}(\sigma, d)$ at the directed-rounded certified thresholds in Table 2 (Section 7). Relative to the shifted Berezin bound of Wang and Xie (`arXiv:2611.01741v2`, Eqs. (1.7) and (1.10)) plus Young extrapolation—which already gives $E \le 434.65$, $472.99$, and $484.49$ at $\sigma = 0.99$ in $d = 2, 3, 4$—Theorem 5 yields genuine improvements at smaller and moderate sublinear exponents $\sigma \in \{0.50, 0.75, 0.90\}$ in all three dimensions (e.g., at $\sigma = 0.50$: $E \le 39.80$ vs. $4.58$ in $d = 2$, $44.03$ vs. $5.45$ in $d = 3$, and $49.46$ vs. $5.91$ in $d = 4$; at $\sigma = 0.90$: $62.90$ vs. $39.24$, $56.90$ vs. $43.28$, and $61.05$ vs. $44.71$).

---

## 2. Preliminaries and Convex Geometry Identities

Throughout Sections 2–5, $\Omega \subset \mathbb{R}^d$ ($d \ge 2$) is a bounded convex domain with volume $|\Omega|$, perimeter $P := \mathcal{H}^{d-1}(\partial\Omega)$, and inradius $r := r_{\mathrm{in}}(\Omega) = \sup_{x \in \Omega} \operatorname{dist}(x, \partial\Omega)$. Translating $\Omega$ so that an inscribed ball $B_r(0) \subset \Omega$ is centered at the origin, we record four elementary convex-geometry inequalities used repeatedly below.

**Lemma 2.1 (Convex Geometry Toolkit).**
1. *(Inner parallel sets and homothety)* For $t \in [0, r)$, let $\Omega_t := \{x \in \Omega : \operatorname{dist}(x, \partial\Omega) > t\}$. By convexity and $B_r(0) \subset \Omega$, we have $(1 - t/r)\Omega \subset \Omega_t \subset \Omega$, whence
   $$(1 - t/r)^{d-1} P \le \mathcal{H}^{d-1}(\partial\Omega_t) \le P \qquad \text{and} \qquad \frac{r P}{d} \le |\Omega| \le r P. \tag{2.1}$$
   Moreover, for any $t \in (0, r]$, the inner collar $\Omega \setminus \Omega_t$ has volume $|\Omega \setminus \Omega_t| = \int_0^t \mathcal{H}^{d-1}(\partial\Omega_s)\,ds \le t P$.
2. *(Outer collar Steiner bound)* For every $\rho \in (0, r]$, the outer $\rho$-collar $(\Omega + B_\rho) \setminus \Omega$ satisfies
   $$|(\Omega + B_\rho) \setminus \Omega| \le \begin{cases} \dfrac{3}{2}\,\rho P, & d = 2, \\[6pt] \dfrac{2^d - 1}{d}\,\rho P, & d \ge 3. \end{cases} \tag{2.2}$$
   *Proof.* By Steiner's formula, $|(\Omega + B_\rho) \setminus \Omega| = \sum_{m=1}^d \binom{d}{m} W_m(\Omega)\,\rho^m$, where $W_m(\Omega) = V(\Omega,\dots,\Omega, B_1,\dots,B_1)$ is the $m$-th quermassintegral and $W_1(\Omega) = P/d$. Since $B_1 \subset r^{-1}\Omega$, monotonicity of mixed volumes gives $W_m(\Omega) \le r^{-(m-1)} W_1(\Omega) = \frac{P}{d\,r^{m-1}}$ for every $m \ge 1$. Hence
   $$|(\Omega + B_\rho) \setminus \Omega| \le \frac{r P}{d}\left[\left(1 + \frac{\rho}{r}\right)^d - 1\right] \le \frac{2^d - 1}{d}\,\rho P \qquad (\rho \le r),$$
   by convexity of $u \mapsto (1+u)^d - 1$ on $[0, 1]$. For $d = 2$, exact Steiner gives $\rho P + \pi \rho^2 \le \rho P + \pi r \rho \le \frac{3}{2}\rho P$ since $2\pi r = \mathcal{H}^1(\partial B_r) \le P$. $\square$
3. *(Hersch–Protter inradius spectral bound)* For every bounded convex domain $\Omega \subset \mathbb{R}^d$,
   $$\lambda_1(\Omega) \ge \frac{\pi^2}{4 r^2}. \tag{2.3}$$
   *Proof.* Let $\delta(x) := \operatorname{dist}(x, \partial\Omega)$. On convex $\Omega$, $\delta$ is concave (hence $-\Delta \delta \ge 0$ distributionally), $|\nabla \delta| = 1$ a.e., and $0 < \delta \le r$. Setting $v(x) := \sin\bigl(\frac{\pi \delta(x)}{2r}\bigr) > 0$, we compute $-\Delta v \ge \frac{\pi^2}{4r^2}|\nabla\delta|^2 v = \frac{\pi^2}{4r^2} v$ in $\mathcal{D}'(\Omega)$ because $\cos\bigl(\frac{\pi\delta}{2r}\bigr) \ge 0$. Testing with the positive ground state $\psi_1 \in H_0^1(\Omega)$ yields $\lambda_1(\Omega) \ge \frac{\pi^2}{4r^2}$. $\square$
   Consequently, (1.1) holds trivially ($R_\sigma(\Lambda; \Omega) = 0$) whenever $x := r\sqrt{\Lambda} \le \pi/2$.
4. *(Steinhagen's theorem, Steinhagen 1922)* The minimal width $w(\Omega) := \min_{e \in \mathbb{S}^{d-1}} \sup_{x,y \in \Omega} (x - y) \cdot e$ satisfies $w(\Omega) \le \kappa_d\, r$, where
   $$\kappa_d := \begin{cases} 2\sqrt{d}, & d \text{ odd}, \\[4pt] \dfrac{2(d+1)}{\sqrt{d+2}}, & d \text{ even}. \end{cases} \tag{2.4}$$

---

## 3. Pillar 1: Proof of Theorem 1 (1D Directional-Width Berezin Inequality)

The key to controlling low-to-moderate energies $x \in (\pi/2, X_{\mathrm{split}}]$ is an explicit strictly positive deficit below the Berezin–Li–Yau bound at $\gamma = 1$ that depends only on the directional variance $\sigma_1^2 = \operatorname{Var}_\Omega(x_1)$.

### Step 3.1: Sharp Log-Concave Variance Bound

**Lemma 3.1.** *If $p$ is a log-concave probability density supported on $[0, w]$, then $\operatorname{Var}(p) \le \frac{w^2}{12}$. In particular, for any bounded convex domain $\Omega \subset \mathbb{R}^d$ of minimal width $w(\Omega)$ along $e_1$, the 1D marginal $p(t) := |\Omega|^{-1}\mathcal{H}^{d-1}(\Omega \cap \{x_1 = t\})$ satisfies $\operatorname{Var}_\Omega(x_1) \le \frac{w(\Omega)^2}{12}$.*

*Proof.* By the Brunn–Minkowski / Prékopa–Leindler inequality, $p$ is log-concave on an interval of length $w(\Omega)$. By localization (Fradelizi–Guédon / extreme points of log-concave densities on $[0, w]$ maximizing a convex quadratic functional), the supremum of $\operatorname{Var}(p)$ over log-concave densities on $[0, w]$ is attained within the family of truncated exponential densities $q_\alpha(t) = \frac{\alpha e^{\alpha t}}{e^{\alpha w} - 1}$ on $[0, w]$ ($\alpha \in \mathbb{R}$, with $q_0 = w^{-1}\mathbf{1}_{[0,w]}$). Writing $u := |\alpha| w / 2 > 0$, direct integration gives
$$\frac{\operatorname{Var}(q_\alpha)}{w^2} = \frac{1}{4}\left(\frac{1}{u^2} - \frac{1}{\sinh^2 u}\right).$$
We claim $\frac{1}{u^2} - \frac{1}{\sinh^2 u} < \frac{1}{3}$ for all $u > 0$, equivalently $(3 - u^2)\sinh^2 u < 3u^2$. For $u \ge \sqrt{3}$ the left-hand side is $\le 0 < 3u^2$. For $0 < u < \sqrt{3}$, expand $\sinh^2 u = \frac{\cosh(2u)-1}{2} = \sum_{n=1}^\infty \frac{2^{2n-1}}{(2n)!} u^{2n}$:
$$(3 - u^2)\sinh^2 u = 3 u^2 + \sum_{n=3}^\infty \frac{2^{2n-3}}{(2n)!}\bigl(12 - 2n(2n-1)\bigr) u^{2n} < 3 u^2,$$
since the $n=2$ term vanishes identically ($3 \cdot \frac{1}{3} - 1 = 0$) and $2n(2n-1) \ge 30 > 12$ for all $n \ge 3$. Thus $\operatorname{Var}(q_\alpha) \le \frac{w^2}{12}$, with equality at $\alpha = 0$. $\square$

### Step 3.2: 1D Fourier-Space Lipschitz Estimate and Exact Variational Deficit

Let $\{\psi_k\}_{k \ge 1}$ be an $L^2(\Omega)$-orthonormal basis of real-valued Dirichlet eigenfunctions with eigenvalues $\lambda_k$, extended by $0$ outside $\Omega$, and translate $\Omega$ so that $\bar{x}_1 = \frac{1}{|\Omega|}\int_\Omega x_1\,dx = 0$. Define the spectral density
$$F(\xi) := (2\pi)^{-d} \sum_{\lambda_k < \Lambda} |\hat{\psi}_k(\xi)|^2, \qquad g(\xi) := \frac{(2\pi)^d}{|\Omega|} F(\xi) \in [0, 1], \qquad h(\xi) := \sqrt{g(\xi)} \in [0, 1],$$
where $\hat{\psi}_k(\xi) = \int_\Omega e^{-ix\cdot\xi}\psi_k(x)\,dx$. By Plancherel's theorem,
$$R_1(\Lambda; \Omega) = \frac{|\Omega|}{(2\pi)^d} \int_{\mathbb{R}^d} (\Lambda - |\xi|^2)\, h(\xi)^2\,d\xi, \qquad L_{1,d}^{\mathrm{cl}} |\Omega| \Lambda^{1+d/2} = \frac{|\Omega|}{(2\pi)^d} \int_{|\xi| < \sqrt{\Lambda}} (\Lambda - |\xi|^2)\,d\xi.$$
By Cauchy–Schwarz and Bessel's inequality for the orthonormal system $\{\psi_k\}$,
$$|\partial_{\xi_1} F(\xi)| \le 2(2\pi)^{-d}\left(\sum_{\lambda_k < \Lambda} |\hat{\psi}_k(\xi)|^2\right)^{1/2}\left(\sum_{\lambda_k < \Lambda} |\langle x_1 e^{-ix\cdot\xi}, \psi_k \rangle|^2\right)^{1/2} \le 2\sqrt{F(\xi)}\,\sqrt{(2\pi)^{-d} |\Omega|\,\sigma_1^2}.$$
Hence $|\partial_{\xi_1} g(\xi)| \le 2\sigma_1 \sqrt{g(\xi)}$, which means that for any $L \ge \sigma_1$, the non-negative function $h(\xi) = \sqrt{g(\xi)}$ is **$L$-Lipschitz in $\xi_1$**:
$$|\partial_{\xi_1} h(\xi_1, \xi')| \le L \qquad \text{a.e.}, \qquad h(-\xi_1, \xi') = h(\xi_1, \xi') \in [0, 1]. \tag{3.1}$$

Fix $\xi' \in \mathbb{R}^{d-1}$ with $|\xi'| < \sqrt{\Lambda}$ and set $R := \sqrt{\Lambda - |\xi'|^2} > 0$, $y := L R$, and $a := h(R, \xi') \in [0, 1]$. On the half-line $\xi_1 \ge 0$, the local Berezin deficit is
$$\Delta(R; \xi') := \int_0^R (R^2 - t^2)\bigl(1 - h(t, \xi')^2\bigr)\,dt + \int_R^\infty (t^2 - R^2)\, h(t, \xi')^2\,dt.$$
By (3.1), $h(t, \xi') \le \min(1, a + L(R - t))$ on $[0, R]$ and $h(t, \xi') \ge (a - L(t - R))_+$ on $[R, \infty)$. Substituting $u = L|t - R|$ gives $L^3 \Delta(R; \xi') \ge D(y, a)$, where
$$D(y, a) := \int_0^{\min(y, 1-a)} (2yu - u^2)\bigl(1 - (a+u)^2\bigr)\,du + \int_0^a (2yu + u^2)(a - u)^2\,du. \tag{3.2}$$

**Lemma 3.2 (Certified 1D Deficit Lower Bound).** *For all $y \ge \frac{1}{2}$ and all $a \in [0, 1]$, $D(y, a) \ge \frac{y}{18}$.*

*Proof.* Direct polynomial integration of (3.2) yields two regimes:
- **Full regime ($y \ge 1 - a$):**
  $$D_{\mathrm{full}}(y, a) = y\left(a^2 - \frac{4}{3}a + \frac{1}{2}\right) + P(a), \qquad P(a) := \frac{a^3}{3} - \frac{2a^2}{3} + \frac{a}{2} - \frac{2}{15}.$$
  Since $a^2 - \frac{4}{3}a + \frac{1}{2} = \left(a - \frac{2}{3}\right)^2 + \frac{1}{18}$, we have $D_{\mathrm{full}}(y, a) - \frac{y}{18} = y\left(a - \frac{2}{3}\right)^2 + P(a)$.
  - For $a \in [\frac{1}{2}, 1]$, using $y \ge \frac{1}{2}$ gives $D_{\mathrm{full}}(y, a) - \frac{y}{18} \ge Q(a) := \frac{1}{2}\left(a - \frac{2}{3}\right)^2 + P(a) = \frac{a^3}{3} - \frac{a^2}{6} - \frac{a}{6} + \frac{4}{45}$.
  - For $a \in [0, \frac{1}{2}]$, using $y \ge 1 - a$ gives $D_{\mathrm{full}}(y, a) - \frac{y}{18} \ge R(a) := (1 - a)\left(a - \frac{2}{3}\right)^2 + P(a) = -\frac{2a^3}{3} + \frac{5a^2}{3} - \frac{23a}{18} + \frac{14}{45}$.
- **Partial regime ($\frac{1}{2} \le y \le 1 - a$, hence $a \in [0, \frac{1}{2}]$):**
  $$D_{\mathrm{part}}(y, a) - \frac{y}{18} = \frac{2}{3}(1 - a^2)y^3 - \frac{5}{6}a y^4 - \frac{3}{10} y^5 + \frac{a^4}{6} y + \frac{a^5}{30} - \frac{y}{18}.$$

In `submission/verify.py` (`certify_pillar1`), centered-form outward-rounded interval evaluation certifies strict positivity across all three regions:
$$\min_{a \in [1/2, 1]} Q(a) \ge 8.626 \times 10^{-4} > 0, \qquad \min_{a \in [0, 1/2]} R(a) \ge 5.553 \times 10^{-3} > 0, \qquad \min_{\substack{0 \le a \le 1/2 \\ 1/2 \le y \le 1-a}} \left(D_{\mathrm{part}}(y, a) - \frac{y}{18}\right) \ge 5.552 \times 10^{-3} > 0.$$
Hence $D(y, a) \ge y/18$ for all $y \ge 1/2$ and $a \in [0, 1]$. $\square$

### Step 3.3: Integration over $\xi' \in \mathbb{R}^{d-1}$

By symmetry in $\xi_1$ and Lemma 3.2, for every $\xi'$ with $L R(\xi') \ge 1/2$ we have $2\Delta(R(\xi'); \xi') \ge \frac{2}{L^3} \cdot \frac{L R(\xi')}{18} = \frac{R(\xi')}{9 L^2}$ (and $\Delta(R; \xi') \ge 0$ everywhere else). Let $Y := L\sqrt{\Lambda} > 1$ and $r_0 := \sqrt{1 - (2Y)^{-2}}$. Integrating over $|\xi'| < \sqrt{\Lambda}$ and scaling by $\sqrt{\Lambda}$:
$$L_{1,d}^{\mathrm{cl}} |\Omega| \Lambda^{1+d/2} - R_1(\Lambda; \Omega) \ge \frac{|\Omega|}{(2\pi)^d} \cdot \frac{\Lambda^{d/2}}{9 L^2} \int_{|\eta| < r_0} \sqrt{1 - |\eta|^2}\,d\eta.$$
The full-ball integral is $\int_{|\eta| < 1} \sqrt{1 - |\eta|^2}\,d\eta = \frac{\omega_d}{2}$, whereas $L_{1,d}^{\mathrm{cl}} = \frac{1}{(2\pi)^d} \int_{|\eta|<1} \frac{4}{3}(1-|\eta|^2)^{3/2}\,d\eta = \frac{1}{(2\pi)^d}\frac{2\omega_d}{d+2}$ (using $\frac{4}{3} B(\frac{d-1}{2}, \frac{5}{2}) / B(\frac{d-1}{2}, \frac{3}{2}) = \frac{4}{d+2}$). Therefore the full-ball ratio is
$$\frac{\frac{1}{9 L^2} \cdot \frac{\omega_d}{2}}{\frac{2\omega_d}{d+2} \cdot \Lambda} = \frac{d+2}{36\, L^2 \Lambda}.$$
For the excluded rim $r_0 \le |\eta| \le 1$, where $\sqrt{1 - |\eta|^2} \le \frac{1}{2Y}$:
- For $d = 2$: $\int_{r_0}^1 \sqrt{1 - u^2}\,du \le (1 - r_0)\frac{1}{2Y} \le \frac{1}{4Y^2}\frac{1}{2Y} = \frac{1}{8Y^3}$, so the fractional loss relative to $\int_0^1 \sqrt{1-u^2}\,du = \frac{\pi}{4}$ is $\le \frac{1}{2\pi Y^3} < \frac{1}{4 Y^3} = e_2(Y)$.
- For $d \ge 3$: using $u^{d-2} \le u$ on $[0, 1]$,
  $$(d-1)\omega_{d-1}\int_{r_0}^1 \sqrt{1 - u^2}\,u^{d-2}\,du \le \frac{(d-1)\omega_{d-1}}{2Y}\int_{r_0}^1 u\,du = \frac{(d-1)\omega_{d-1}}{16 Y^3},$$
  so the fractional loss relative to $\frac{\omega_d}{2}$ is $\le \frac{(d-1)\omega_{d-1}}{8 \omega_d Y^3} = e_d(Y)$.

This establishes (1.2). Substituting $L = L_{\mathrm{upper}} := \frac{\kappa_d}{2\sqrt{3}} r_{\mathrm{in}}(\Omega)$ (valid by Lemma 3.1 and (2.4)) gives $L_{\mathrm{upper}}^2 = \frac{\kappa_d^2}{12} r_{\mathrm{in}}^2$ and $Y = \frac{\kappa_d x}{2\sqrt{3}} \ge \frac{3\pi}{4\sqrt{3}} > 1.36 > 1$ for all $x > \pi/2$, proving (1.3) and Theorem 1. $\square$

---

## 4. Pillar 2: Proof of Theorem 2 (Quantitative Two-Term Weyl Law at $\gamma = 1$)

Let $h := \Lambda^{-1/2}$, $s := h/r = 1/x$, and denote the target second-term coefficient by
$$T_d := \frac{1}{4} L_{1, d-1}^{\mathrm{cl}},$$
so that we aim to bound $\left|f^{(1)}(\Lambda; \Omega)\right| / \bigl(T_d P \Lambda^{(d+1)/2}\bigr)$. In Frank–Larson (`arXiv:1901.09771`), the two-term error for convex domains decays like $x^{-1/11}$ because boundary patches are straightened via Lipschitz-graph coordinate changes. By comparing localized boundary balls **directly against supporting and shifted half-spaces** $H_p^+$ via Dirichlet domain monotonicity, we avoid coordinate-distortion errors entirely and achieve the sharply improved exponents **$x^{-1/3}$ in $d = 2$** and **$x^{-1/4}$ in $d \ge 3$**.

### Step 4.1: Half-Space Spectral Kernel, Sonine Bounds, and Layer-Cake Constant

For the half-space $H^+ = \{x \in \mathbb{R}^d : x_d > 0\}$, the diagonal of the Dirichlet Riesz-1 operator $(-\Delta_{H^+}^D - \Lambda)_-$ is given explicitly by Fourier reflection:
$$(-\Delta_{H^+}^D - \Lambda)_-(x, x) = L_{1,d}^{\mathrm{cl}} \Lambda^{1+d/2} - \Lambda^{1+d/2}\,\Phi_d(2 x_d / h), \tag{4.1}$$
where
$$\Phi_d(t) := (2\pi)^{-d} \int_{|\xi| < 1} (1 - |\xi|^2) e^{i t \xi_d}\,d\xi = (4\pi)^{-d/2} \frac{J_{d/2 + 1}(t)}{(t/2)^{d/2 + 1}}, \qquad \Phi_d(0) = L_{1,d}^{\mathrm{cl}}, \qquad \frac{1}{2}\int_0^\infty \Phi_d(t)\,dt = T_d. \tag{4.2}$$

**Lemma 4.1 (Certified Kernel Integrals and Sonine Envelope).**
Let $\nu := d/2 + 1 > 1/2$. For $y(t) := \sqrt{t}\,J_\nu(t)$, Bessel's equation reads $y'' + \bigl(1 - \frac{\nu^2 - 1/4}{t^2}\bigr) y = 0$. Consequently, Sonine's energy functional
$$E_\nu(t) := y(t)^2 + \frac{y'(t)^2}{1 - (\nu^2 - 1/4)/t^2}$$
is strictly decreasing for $t > \sqrt{\nu^2 - 1/4}$, whence $\sqrt{t}\,|J_\nu(t)| \le \sqrt{E_\nu(T_0)}$ for all $t \ge T_0 > \sqrt{\nu^2 - 1/4}$. Using $T_0 = 40$ to bound the tail and 40-digit interval integration on $[0, 40]$, `verify.py` (`iv_certify_Phi_integrals`) certifies explicit upper bounds $I_0(d) \ge \int_0^\infty |\Phi_d(t)|\,dt$ and $I_1(d) \ge \int_0^\infty t|\Phi_d(t)|\,dt$ for $d = 2,\dots,6$, as well as the global $d = 2$ envelope
$$\sqrt{t}\,|J_2(t)| \le C_{J,2} < 0.90 \quad \text{for all } t > 0, \qquad |\Phi_2(t)| \le \frac{C_{J,2}}{\pi t^{5/2}}. \tag{4.3}$$
For $d \ge 3$, the elementary bound $|J_\nu(t)| \le 1$ yields $|\Phi_d(t)| \le C_\phi(d)\, t^{-(d/2 + 1)}$ with $C_\phi(d) := 2\pi^{-d/2}$.

**Lemma 4.2 (Ball Cutoff and Layer-Cake Surface Constant).**
Let $\phi_1 \in H_0^1(B_1^d)$ be the radially symmetric, strictly decreasing, $L^2$-normalized first Dirichlet eigenfunction of the unit ball $B_1^d$ with eigenvalue $j^2 := j_{d/2 - 1, 1}^2$, i.e. $\phi_1(s) = c_d s^{-\nu_0} J_{\nu_0}(j s)$ ($\nu_0 = d/2 - 1$), and set $\phi_\rho(z) := \rho^{-d/2}\phi_1(z/\rho)$. Since $\phi_1(s)^2 = \int_s^1 \bigl(-\frac{d}{du}\phi_1(u)^2\bigr)\,du$, integrating the sphere area $d\omega_d u^{d-1}$ by parts yields the **layer-cake surface constant**
$$K_{\mathrm{surf}}(d) := \int_0^1 d\omega_d u^{d-1}\left(-\frac{d}{du}\phi_1(u)^2\right)du = d\omega_d(d-1)\int_0^1 s^{d-2}\phi_1(s)^2\,ds = \frac{2(d-1)}{J_{d/2}(j)^2}\int_0^1 J_{d/2 - 1}(j s)^2\,ds, \tag{4.4}$$
where the powers $s^{d-2}$ and $s^{-2\nu_0} = s^{-(d-2)}$ cancel identically in every dimension $d \ge 2$. Certified outward-rounded enclosures of $j_{d/2-1, 1}$ and $K_{\mathrm{surf}}(d)$ are computed in `verify.py` (`iv_certify_besselj_first_zero`, `iv_certify_K_surf`).

### Step 4.2: Unshifted Two-Scale IMS Decomposition and Exact Localized Trace Bounds

Given a ball localization radius $\rho > 0$ and boundary-layer width $b = c_b \rho$ (with $2b < r$), define the normal partition of unity $\chi_b, \eta_b$ as functions of $t(x) := \operatorname{dist}(x, \partial\Omega)$:
$$\chi_b(t) := \begin{cases} \sin\bigl(\frac{\pi t}{2b}\bigr), & 0 \le t \le b, \\ 1, & t \ge b, \end{cases} \qquad \eta_b(t) := \begin{cases} \cos\bigl(\frac{\pi t}{2b}\bigr), & 0 \le t \le b, \\ 0, & t \ge b, \end{cases}$$
so $\chi_b^2 + \eta_b^2 = 1$ on $\Omega$, $|\nabla \chi_b|^2 + |\nabla \eta_b|^2 = M_1 \mathbf{1}_{\Omega \setminus \Omega_b}$ a.e. with $M_1 := \frac{\pi^2}{4 b^2}$, and $\int_\Omega \eta_b(x)^2\,dx \le \frac{b}{2}P$. Set $\phi_{\rho, u}(x) := \phi_\rho(x - u)$ and $\psi_u(x) := \eta_b(x)\phi_{\rho, u}(x)$ ($u \in \mathbb{R}^d$). Then $\chi_b(x)^2 + \int_{\mathbb{R}^d} \psi_u(x)^2\,du = 1$ on $\Omega$, and because $\int_{\mathbb{R}^d} 2\phi_{\rho, u}\nabla_x\phi_{\rho, u}\,du = \nabla_x\int_{\mathbb{R}^d}\phi_{\rho, u}^2\,du = 0$ identically,
$$|\nabla\chi_b(x)|^2 + \int_{\mathbb{R}^d} |\nabla\psi_u(x)|^2\,du = M_1 \mathbf{1}_{\Omega \setminus \Omega_b}(x) + \frac{j^2}{\rho^2}\eta_b(x)^2 \qquad \text{a.e. on } \Omega. \tag{4.5a}$$

1. **Exact unshifted IMS upper bound on $R_1(\Lambda; \Omega)$ (no variable-shift collar estimate needed):**
   Let $\gamma := \mathbf{1}_{(-\infty, \Lambda)}(-\Delta_\Omega^D) = \sum_{\lambda_k < \Lambda} |\varphi_k\rangle\langle\varphi_k|$, so $0 \le \gamma \le 1$, $R_1(\Lambda; \Omega) = \operatorname{Tr}((\Lambda + \Delta_\Omega^D)\gamma)$, and $\gamma(x, x) = e_\Omega(\Lambda; x, x) := \sum_{\lambda_k < \Lambda}|\varphi_k(x)|^2$. Summing the exact IMS identity $\|\nabla\varphi_k\|^2 = \|\nabla(\chi_b\varphi_k)\|^2 + \int_{\mathbb{R}^d}\|\nabla(\psi_u\varphi_k)\|^2\,du - \int_\Omega(|\nabla\chi_b|^2 + \int |\nabla\psi_u|^2\,du)|\varphi_k|^2\,dx$ over $\lambda_k < \Lambda$ and substituting (4.5a) yields the **exact identity**
   $$R_1(\Lambda; \Omega) = \operatorname{Tr}\bigl((\Lambda + \Delta_\Omega^D)(\chi_b \gamma \chi_b)\bigr) + \int_{\mathbb{R}^d}\operatorname{Tr}\bigl((\Lambda + \Delta_\Omega^D)(\psi_u \gamma \psi_u)\bigr)\,du + \int_\Omega \left(M_1\mathbf{1}_{\Omega\setminus\Omega_b}(x) + \frac{j^2}{\rho^2}\eta_b(x)^2\right) e_\Omega(\Lambda; x, x)\,dx. \tag{4.5b}$$
   - *Pointwise spectral-diagonal bound:* By Dirichlet monotonicity of the heat kernel, $e_\Omega(\Lambda; x, x) \le e^{t\Lambda} p_\Omega^D(t; x, x) \le e^{t\Lambda}(4\pi t)^{-d/2}$ for all $t > 0$ and $x \in \Omega$; optimizing at $t = d/(2\Lambda)$ yields $e_\Omega(\Lambda; x, x) \le C_{\mathrm{diag}}(d)\Lambda^{d/2}$ where $C_{\mathrm{diag}}(d) := \bigl(\frac{e}{2\pi d}\bigr)^{d/2}$. Since $|\Omega\setminus\Omega_b| \le bP$ and $\int_\Omega \eta_b^2\,dx \le \frac{b}{2}P$, the third term of (4.5b) is bounded unconditionally by
     $$\operatorname{IMS}_{\mathrm{up}} \cdot P \Lambda^{(d+1)/2}, \qquad \operatorname{IMS}_{\mathrm{up}} := C_{\mathrm{diag}}(d)\left(\frac{\pi^2}{4 c_b} + \frac{j^2 c_b}{2}\right)\frac{h}{\rho}, \tag{4.5}$$
     with **zero energy shift** in the first two terms!
   - *Interior trace:* By Plancherel and $\langle \chi_b e^{ix\cdot\xi}, \gamma(\chi_b e^{ix\cdot\xi})\rangle \le \|\chi_b e^{ix\cdot\xi}\|_{L^2}^2 = \int_\Omega \chi_b^2\,dx$,
     $$\operatorname{Tr}\bigl((\Lambda + \Delta_\Omega^D)(\chi_b \gamma \chi_b)\bigr) \le L_{1,d}^{\mathrm{cl}} \Lambda^{1+d/2}\int_\Omega \chi_b(x)^2\,dx.$$
   - *Localized boundary trace for every $u \in \mathbb{R}^d$:* Since $\psi_u\varphi_k \in H_0^1(\Omega \cap B_\rho(u))$, for any open domain $G_u \supset \Omega \cap B_\rho(u)$, decomposing $A_u := \Lambda + \Delta_{G_u}^D = (A_u)_+ - (A_u)_-$ and using $0 \le \psi_u \gamma \psi_u \le \psi_u^2$ on $L^2(G_u)$ gives $\operatorname{Tr}((\Lambda + \Delta_\Omega^D)(\psi_u\gamma\psi_u)) = \operatorname{Tr}(A_u(\psi_u\gamma\psi_u)) \le \operatorname{Tr}((A_u)_+ \psi_u^2) = \int_{\Omega \cap B_\rho(u)} \psi_u(x)^2 (-\Delta_{G_u}^D - \Lambda)_-(x, x)\,dx$. Taking $G_u = H_{p(u)}^+ \supset \Omega$ on good centers $u \in \mathcal{U}_{\mathrm{good}}$ and $G_u = \mathbb{R}^d$ on $u \notin \mathcal{U}_{\mathrm{good}}$, the bulk $L_{1,d}^{\mathrm{cl}}\Lambda^{1+d/2}$ terms sum identically to $L_{1,d}^{\mathrm{cl}}|\Omega|\Lambda^{1+d/2}$ (since $\chi_b^2 + \int \psi_u^2\,du = 1$), leaving the unshifted negative boundary integral over $\mathcal{U}_{\mathrm{good}}$:
     $$R_1(\Lambda; \Omega) \le L_{1,d}^{\mathrm{cl}}|\Omega|\Lambda^{1+d/2} + \operatorname{IMS}_{\mathrm{up}} P \Lambda^{(d+1)/2} - \Lambda^{1+d/2}\int_{\mathcal{U}_{\mathrm{good}}}\int_{\Omega\cap B_\rho(u)}\eta_b(t(x))^2\phi_\rho(x-u)^2\Phi_d\!\left(\frac{2 y_d(x)}{h}\right)dx\,du. \tag{4.5c}$$

2. **Exact variational lower bound on $R_1(\Lambda; \Omega)$, gradient cost (4.6), and bad-patch layer-cake bound:**
   For any trace-class test operator $0 \le \gamma_{\mathrm{test}} \le 1$ on $L^2(\Omega)$ with range in $H_0^1(\Omega)$, $R_1(\Lambda; \Omega) \ge \operatorname{Tr}((\Lambda + \Delta_\Omega^D)\gamma_{\mathrm{test}})$. Define $\gamma_0 := \mathbf{1}_{(-\infty, \Lambda)}(-\Delta_{\mathbb{R}^d})$ (so $\gamma_0(x,x) = L_{0,d}^{\mathrm{cl}}\Lambda^{d/2}$ and $((\Lambda+\Delta)\gamma_0)(x,x) = L_{1,d}^{\mathrm{cl}}\Lambda^{1+d/2}$), and for a good center $u \in \mathcal{U}_{\mathrm{good}}$ (where $H_{p(u)}^{+, \Delta(p(u))} \cap B_\rho(u) \subset \Omega \cap B_\rho(u)$), define $\gamma_u^{\mathrm{good}} := \mathbf{1}_{(-\infty, \Lambda)}(-\Delta_{H_{p(u)}^{+,\Delta(p(u))}}^D)$ (extended by $0$ outside $H_{p(u)}^{+,\Delta}$). For every remaining center $u \notin \mathcal{U}_{\mathrm{good}}$, set $\gamma_u^{\mathrm{bad}} := \zeta_\delta \gamma_0 \zeta_\delta$, where $\zeta_\delta(x) := \min(1, t(x)/\delta)$ with $\delta := h\sqrt{2 L_{0,d}^{\mathrm{cl}}/L_{1,d}^{\mathrm{cl}}} = h\sqrt{d+2} < r$ (verified at $Y_{\mathrm{triv}}$). Form
   $$\gamma_{\mathrm{test}} := \chi_b \gamma_0 \chi_b + \int_{\mathcal{U}_{\mathrm{good}}} \psi_u \gamma_u^{\mathrm{good}} \psi_u\,du + \int_{\mathbb{R}^d \setminus \mathcal{U}_{\mathrm{good}}} \psi_u (\zeta_\delta \gamma_0 \zeta_\delta) \psi_u\,du.$$
   Since $0 \le \gamma_0, \gamma_u^{\mathrm{good}}, \zeta_\delta\gamma_0\zeta_\delta \le 1$, we have $0 \le \gamma_{\mathrm{test}} \le \chi_b^2 + \int_{\mathbb{R}^d}\psi_u^2\,du = 1$, and every piece maps into $H_0^1(\Omega)$ ($\chi_b = 0$ on $\partial\Omega$; $\psi_u = 0$ on $\partial B_\rho(u)$ and $\gamma_u^{\mathrm{good}}$ vanishes on $\partial H_{p(u)}^{+,\Delta}$; $\zeta_\delta = 0$ on $\partial\Omega$). Applying integration by parts $\int|\nabla(w v)|^2 = \int w^2\operatorname{Re}(\bar{v}(-\Delta v)) + \int|\nabla w|^2|v|^2$ to each piece:
   - *Interior $\chi_b\gamma_0\chi_b$:* contributes $L_{1,d}^{\mathrm{cl}}\Lambda^{1+d/2}\int_\Omega\chi_b^2\,dx - L_{0,d}^{\mathrm{cl}}\Lambda^{d/2}\int_\Omega|\nabla\chi_b|^2\,dx$.
   - *Good $u \in \mathcal{U}_{\mathrm{good}}$:* by Fourier reflection on any half-space $H^+$, $e_{H^+}(\Lambda; x, x) = (2\pi)^{-d}\int_{|\xi|<\sqrt{\Lambda}} 2\sin^2(y_d\xi_d)\,d\xi \le 2 L_{0,d}^{\mathrm{cl}}\Lambda^{d/2}$ everywhere on $H^+$. Hence the gradient penalty is at most $2 L_{0,d}^{\mathrm{cl}}\Lambda^{d/2}\int_\Omega|\nabla\psi_u|^2\,dx$.
   - *Bad $u \notin \mathcal{U}_{\mathrm{good}}$:* using $|\nabla(\psi_u\zeta_\delta)|^2 \le 2|\nabla\psi_u|^2 + 2\psi_u^2|\nabla\zeta_\delta|^2$ (since $\zeta_\delta^2 \le 1$) and noting that $\psi_u \equiv 0$ on $\Omega$ unless $u \in \mathcal{U}_{\mathrm{supp}} := (\Omega\setminus\Omega_b) + B_\rho$, the gradient penalty splits into $2 L_{0,d}^{\mathrm{cl}}\Lambda^{d/2}\int_\Omega|\nabla\psi_u|^2\,dx$ plus $2 L_{0,d}^{\mathrm{cl}}\Lambda^{d/2}\delta^{-2}\int_{\Omega\setminus\Omega_\delta}\psi_u^2\,dx$ (only for $u \in \mathcal{U}_{\mathrm{bad}} := \mathcal{U}_{\mathrm{supp}}\setminus\mathcal{U}_{\mathrm{good}}$).

   Summing $2 L_{0,d}^{\mathrm{cl}}\Lambda^{d/2}\int_\Omega|\nabla\psi_u|^2\,dx$ over **all** $u \in \mathbb{R}^d$ causes the cross-term $2\eta_b\phi_{\rho, u}\nabla\eta_b\cdot\nabla\phi_{\rho, u}$ to integrate to **identically zero**! Using $\int_0^b \cos^2(\frac{\pi t}{2b})M_1\,dt = \frac{\pi^2}{8b}$, $2\int_0^b\sin^2(\frac{\pi t}{2b})M_1\,dt = \frac{\pi^2}{4b}$, and $2\int_0^b\eta_b^2\frac{j^2}{\rho^2}\,dt = j^2 c_b/\rho$, the total gradient cost is bounded unconditionally by
   $$\operatorname{IMS}_{\mathrm{lo}} \cdot P \Lambda^{(d+1)/2}, \qquad \operatorname{IMS}_{\mathrm{lo}} := L_{0,d}^{\mathrm{cl}}\left(\frac{3\pi^2}{8 c_b} + j^2 c_b\right)\frac{h}{\rho}. \tag{4.6}$$
   Moreover, for **every** $u \in \mathcal{U}_{\mathrm{bad}}$ and every $s \in (0, \delta)$, $\Omega_s$ is convex, so nested convex perimeter monotonicity gives $\mathcal{H}^{d-1}(\partial\Omega_s \cap B_a(u)) \le \mathcal{H}^{d-1}(\partial(\Omega_s \cap B_a(u))) \le \mathcal{H}^{d-1}(\partial B_a(u)) = d\omega_d a^{d-1}$ for all $a \in (0, \rho]$. Applying Tonelli's layer-cake formula (Lemma 4.2) and the coarea formula over $s \in (0, \delta)$ gives, for every $u \in \mathbb{R}^d$,
   $$\int_{\Omega\setminus\Omega_\delta}\psi_u(x)^2\,dx \le \int_0^\delta\int_{\partial\Omega_s}\phi_\rho(x-u)^2\,d\mathcal{H}^{d-1}(x)\,ds \le \frac{\delta}{\rho}\,K_{\mathrm{surf}}(d).$$
   Combining the missing bulk $L_{1,d}^{\mathrm{cl}}\Lambda^{1+d/2}\int_{\Omega\setminus\Omega_\delta}\psi_u^2\,dx$ and extra gradient $\frac{2 L_{0,d}^{\mathrm{cl}}\Lambda^{d/2}}{\delta^2}\int_{\Omega\setminus\Omega_\delta}\psi_u^2\,dx$ at $\delta = h\sqrt{2 L_{0,d}^{\mathrm{cl}}/L_{1,d}^{\mathrm{cl}}}$ and integrating over $u \in \mathcal{U}_{\mathrm{bad}}$ gives the exact bad-patch penalty
   $$\mathrm{bad}_{\mathrm{lo}} \cdot P \Lambda^{(d+1)/2}, \qquad \mathrm{bad}_{\mathrm{lo}} := K_{\mathrm{surf}}(d)\cdot 2\sqrt{2 L_{0,d}^{\mathrm{cl}} L_{1,d}^{\mathrm{cl}}}\cdot \mathrm{bad\_fac}, \qquad \mathrm{bad\_fac} \ge \frac{|\mathcal{U}_{\mathrm{bad}}|}{\rho P}. \tag{4.6b}$$

### Step 4.2b: Uniform $C^{1,1}$ Parallel-Body Geometry, Contact Perimeter, and Normal-Coordinate Area Formula ($d \ge 2$)

The following self-contained geometric lemma supplies the uniform contact-perimeter bound, $C^{1,1}$ inward reach, exact distance identity, and normal-coordinate change-of-variables formula used in **both** Step 4.3 ($d = 2$ with $R = D_0$) and Step 4.4 ($d \ge 3$ with $R = c_R r s^{1/4}$).

**Lemma 4.3 (Contact-Perimeter Estimate and Normal-Coordinate Area Formula on $\partial\Omega^{(R)}$).**
Let $\Omega \subset \mathbb{R}^d$ ($d \ge 2$) be a bounded convex domain with inradius $r$ ($B_r(0) \subset \Omega$), let $R \in (0, r)$, and define the closed inner parallel body, its outer $R$-parallel body, and the contact set:
$$K_R := \overline{\Omega_R} = \{x \in \overline{\Omega} : \operatorname{dist}(x, \partial\Omega) \ge R\}, \qquad \Omega^{(R)} := K_R + \overline{B_R(0)} \subseteq \overline{\Omega}, \qquad \Gamma_R := \partial\Omega \cap \partial\Omega^{(R)}.$$
Then:
1. *(Contact-perimeter lower bound via nearest-point projection)* Let $\pi_{K_R} : \mathbb{R}^d \to K_R$ be the metric nearest-point projection onto the compact convex set $K_R$. Then $\partial K_R \subseteq \pi_{K_R}(\Gamma_R)$, and because $\pi_{K_R}$ is $1$-Lipschitz,
   $$\mathcal{H}^{d-1}(\Gamma_R) \ge \mathcal{H}^{d-1}\bigl(\pi_{K_R}(\Gamma_R)\bigr) \ge \mathcal{H}^{d-1}(\partial K_R) \ge \mathcal{H}^{d-1}\!\bigl(\partial((1 - R/r)\Omega)\bigr) = \left(1 - \frac{R}{r}\right)^{d-1} P. \tag{4.6c}$$
2. *($C^{1,1}$ regularity and principal curvature bounds)* Every $p \in \partial\Omega^{(R)}$ has a unique nearest point $\pi_{K_R}(p) \in \partial K_R$ with $|p - \pi_{K_R}(p)| = R$, and the inward unit normal $\nu(p) := (\pi_{K_R}(p) - p)/R$ is globally $(1/R)$-Lipschitz on $\partial\Omega^{(R)}$. Hence $\partial\Omega^{(R)}$ is a $C^{1,1}$ hypersurface whose principal curvatures satisfy $0 \le \kappa_i(p) \le 1/R$ at $\mathcal{H}^{d-1}$-a.e. $p \in \partial\Omega^{(R)}$; in $d = 2$, $\int_{\partial\Omega^{(R)}} \kappa(p)\,d\mathcal{H}^1(p) = 2\pi \le P/r$. For every $p \in \Gamma_R$, $\nu(p)$ is also the unique inward unit normal to $\partial\Omega$ at $p$, and $B_R(p + R\nu(p)) \subset \operatorname{int}(\Omega^{(R)}) \subset \Omega$.
3. *(Inward reach $\ge R$ and normal-coordinate area formula)* The normal map $\Phi(p, t) := p + t\nu(p)$ is locally Lipschitz and **globally injective** on $\partial\Omega^{(R)} \times (-\infty, R)$. Moreover, for every $p \in \Gamma_R$ and $t \in [0, R)$, $\operatorname{dist}(\Phi(p, t), \partial\Omega) = t$ identically (whence $\Phi(\Gamma \times (-\rho, b+\rho)) \subseteq \mathcal{U}_{\mathrm{supp}} := (\Omega \setminus \Omega_b) + B_\rho$ for every $\Gamma \subseteq \Gamma_R$ whenever $b + \rho < R$). For every measurable $E \subseteq \partial\Omega^{(R)}$, every $0 < \rho < b + \rho < R$, and every measurable $F \ge 0$, Federer's area formula gives
   $$\int_{\Phi(E \times (-\rho, b+\rho))} F(u)\,du = \int_E \int_{-\rho}^{b+\rho} F(p + t\nu(p))\, J(p, t)\,dt\,d\mathcal{H}^{d-1}(p), \qquad J(p, t) := \prod_{i=1}^{d-1}\bigl(1 - t\kappa_i(p)\bigr) > 0. \tag{4.6d}$$

**Proof.**
**(1)** Clearly $(1 - R/r)\overline{\Omega} \subset K_R$ (since $B_r(0) \subset \Omega$). Take any $q \in \partial K_R$. Necessarily $\operatorname{dist}(q, \partial\Omega) = R$ (if $> R$, an open ball around $q$ would lie in $K_R$). By compactness of $\partial\Omega$, pick $p \in \partial\Omega$ with $|p - q| = R$. Since $q \in K_R$, $B_R(q) \subset \Omega$ and $\overline{B_R(q)} \subset K_R + \overline{B_R(0)} = \Omega^{(R)} \subseteq \overline{\Omega}$, so $p \in \partial\Omega \cap \Omega^{(R)} \subseteq \partial\Omega \cap \partial\Omega^{(R)} = \Gamma_R$. Every $y \in K_R$ has $\operatorname{dist}(y, \partial\Omega) \ge R$, hence $|p - y| \ge R = |p - q|$, so $q = \pi_{K_R}(p)$ uniquely. Thus $\partial K_R \subseteq \pi_{K_R}(\Gamma_R)$. Since metric projection onto a closed convex set is $1$-Lipschitz, $\mathcal{H}^{d-1}$ cannot increase under $\pi_{K_R}$, and nested convex perimeter monotonicity on $(1 - R/r)\overline{\Omega} \subseteq K_R$ yields (4.6c).
**(2)** For $p \in \partial\Omega^{(R)}$, $\operatorname{dist}(p, K_R) = R$, so $q = \pi_{K_R}(p)$ is unique and $B_R(q) \subset \operatorname{int}(\Omega^{(R)})$ is internally tangent at $p$ with inward normal $\nu(p) = (q - p)/R$. By firm non-expansiveness of projection onto the closed convex set $K_R$, $\langle p_1 - p_2, \pi_{K_R}(p_1) - \pi_{K_R}(p_2)\rangle \ge |\pi_{K_R}(p_1) - \pi_{K_R}(p_2)|^2$, whence
$$R^2 |\nu(p_1) - \nu(p_2)|^2 = |p_1 - p_2|^2 - 2\langle p_1 - p_2, \pi_{K_R}(p_1) - \pi_{K_R}(p_2)\rangle + |\pi_{K_R}(p_1) - \pi_{K_R}(p_2)|^2 \le |p_1 - p_2|^2.$$
Thus $\nu$ is $(1/R)$-Lipschitz. By Rademacher's theorem, the symmetric Weingarten map $W_p = -d\nu_p$ exists $\mathcal{H}^{d-1}$-a.e. on $\partial\Omega^{(R)}$, is positive semidefinite by convexity of $\Omega^{(R)}$, and satisfies $\|W_p\|_{\mathrm{op}} \le 1/R$, so $0 \le \kappa_i(p) \le 1/R$ a.e. For $d = 2$, the closed convex $C^{1,1}$ curve $\partial\Omega^{(R)}$ has total curvature $2\pi \le P/r$ since $B_r(0) \subset \Omega$.
**(3)** Suppose $\Phi(p_1, t_1) = \Phi(p_2, t_2) = u$ with $p_1, p_2 \in \partial\Omega^{(R)}$ and $t_1, t_2 < R$.
- If $t_1, t_2 \le 0$: $u \notin \operatorname{int}(\Omega^{(R)})$, and $p_j$ satisfies the normal-cone optimality condition for nearest-point projection onto the closed convex set $\Omega^{(R)}$, so $p_1 = p_2 = \pi_{\Omega^{(R)}}(u)$ and $t_1 = t_2$.
- If $t_1 \le 0 < t_2 < R$: impossible, since $t_1 \le 0 \implies u \notin \operatorname{int}(\Omega^{(R)})$ whereas $0 < t_2 < R \implies u \in B_R(\pi_{K_R}(p_2)) \subset \operatorname{int}(\Omega^{(R)})$.
- If $0 < t_1, t_2 < R$: set $q_j := \pi_{K_R}(p_j) = p_j + R\nu(p_j) \in K_R$. Since $u = (1 - t_j/R)p_j + (t_j/R)q_j$, the triangle inequality gives $B_{t_j}(u) \subset B_R(q_j) \subset \operatorname{int}(\Omega^{(R)})$ while $p_j \in \partial B_{t_j}(u) \cap \partial\Omega^{(R)}$, so $\operatorname{dist}(u, \partial\Omega^{(R)}) = t_j$ for both $j = 1, 2$, hence $t_1 = t_2 =: t$. If $p_2 \ne p_1$, then since $u$ is a strict convex combination of $p_1$ and $q_1$ ($0 < t < R$), strict triangle inequality gives $|p_2 - q_1| < |p_2 - u| + |u - q_1| = t + (R - t) = R$, forcing $p_2 \in B_R(q_1) \subset \operatorname{int}(\Omega^{(R)})$, contradicting $p_2 \in \partial\Omega^{(R)}$. Hence $p_1 = p_2$ and $t_1 = t_2$, proving global injectivity on $\partial\Omega^{(R)} \times (-\infty, R)$.

For $p \in \Gamma_R$ and $t \in [0, R)$, $\Omega^{(R)} \subseteq \overline{\Omega}$ and $p \in \partial\Omega$ give $t = \operatorname{dist}(u, \partial\Omega^{(R)}) \le \operatorname{dist}(u, \partial\Omega) \le |u - p| = t$, so $\operatorname{dist}(u, \partial\Omega) = t$ identically; hence $u \in \Omega\setminus\Omega_b$ for $t \in (0, b)$, $|u - p| < \rho$ for $t \in (-\rho, 0]$, and $\operatorname{dist}(u, \Omega\setminus\Omega_b) = t - b < \rho$ for $t \in [b, b+\rho)$, proving $\Phi(\Gamma_R \times (-\rho, b+\rho)) \subseteq \mathcal{U}_{\mathrm{supp}}$. Finally, $D\Phi_{(p,t)} = (I - t W_p) \oplus 1$ on $T_p\partial\Omega^{(R)} \oplus \mathbb{R}\nu(p)$ a.e. has Jacobian determinant $J(p, t) = \prod_{i=1}^{d-1}(1 - t\kappa_i(p)) \ge (1 - \frac{b+\rho}{R})^{d-1} > 0$, so Federer's area formula for locally Lipschitz injective maps yields (4.6d). $\square$

### Step 4.3: Direct Half-Space Turning-Angle Analysis in $d = 2$ (Exponent $-1/3$)

Fix dimensionless parameters $c_b, c_\rho > 0$, $\alpha_0 \in (0, \pi/2)$ (in `verify.py`: $\alpha_0 = 0.35$, with $(c_b, c_\rho) = (0.90, 1.60)$ for the upper bound and $(0.90, 1.20)$ for the lower bound), and scale for $x \ge Y_{\mathrm{triv}} = 500$:
$$\frac{\rho}{r} = c_\rho\, s^{2/3}, \qquad \frac{b}{r} = c_b \frac{\rho}{r}, \qquad \frac{D_0}{r} = (c_b + 2)\frac{\rho}{r} < 1, \qquad 2\frac{b}{r} < 1, \qquad \tan\alpha_0 < \frac{c_b}{2}.$$
Apply Lemma 4.3 with $R = D_0$ to form $K_{D_0} = \overline{\Omega_{D_0}}$, $\Omega^{(D_0)} = K_{D_0} + \overline{B_{D_0}(0)}$, and the contact set $\Gamma_{D_0} = \partial\Omega \cap \partial\Omega^{(D_0)}$ (which satisfies $\mathcal{H}^1(\partial\Omega \setminus \Gamma_{D_0}) \le \frac{D_0}{r} P$ by (4.6c)). Parameterize $\partial\Omega$ by arc length $s_{\mathrm{arc}} \in [0, P)$ with non-decreasing turning angle $\theta(s_{\mathrm{arc}})$ of total variation $2\pi$, and set $\ell := \rho/\cos\alpha_0$ (note $2\ell < 2 D_0 < 2r < 2\pi r \le P$). Define the good boundary set
$$\Gamma_{\mathrm{good}} := \bigl\{p = \gamma(s_{\mathrm{arc}}) \in \Gamma_{D_0} : \Delta\theta(s_{\mathrm{arc}}) := \theta(s_{\mathrm{arc}}+\ell) - \theta(s_{\mathrm{arc}}-\ell) \le \alpha_0\bigr\} \subseteq \Gamma_{D_0}.$$
Since $\int_0^P \Delta\theta(s_{\mathrm{arc}})\,ds_{\mathrm{arc}} = 2\ell \cdot 2\pi \le \frac{2\ell}{r} P$ (as $2\pi r \le P$), Markov's inequality and (4.6c) give $\mathcal{H}^1(\partial\Omega\setminus\Gamma_{\mathrm{good}}) \le \mathrm{lost\_perim}\cdot P$ where
$$\mathrm{lost\_perim} := \frac{D_0}{r} + \frac{2(\rho/r)}{\alpha_0 \cos\alpha_0}. \tag{4.7}$$

Define the good center set $\mathcal{U}_{\mathrm{good}} := \Phi(\Gamma_{\mathrm{good}} \times (-\rho, b+\rho)) = \{p + t_u \nu(p) : p \in \Gamma_{\mathrm{good}},\; t_u \in (-\rho, b+\rho)\}$. Because $b + \rho < D_0$ and $\Gamma_{\mathrm{good}} \subseteq \Gamma_{D_0} \subset \partial\Omega^{(D_0)}$, Lemma 4.3(2)–(3) guarantees that $\mathcal{U}_{\mathrm{good}} \subseteq \mathcal{U}_{\mathrm{supp}}$, $\Phi$ is globally injective on $\Gamma_{\mathrm{good}} \times (-\rho, b+\rho)$ with Jacobian $J(p, t_u) = 1 - \kappa(p) t_u > 0$ ($0 \le \kappa(p) \le 1/D_0$, $\int_{\Gamma_{\mathrm{good}}} \kappa(p)\,ds \le 2\pi \le P/r$), and Federer's area formula (4.6d) applies verbatim!

**Planar graph-height estimate restricted to $|x'| \le \rho$:** Fix $p = \gamma(s_{\mathrm{arc}}) \in \Gamma_{\mathrm{good}}$ and choose orthonormal coordinates $(x', y_2)$ centered at $p = (0, 0)$ with tangent $e_1 = \gamma'(s_{\mathrm{arc}})$ and inward normal $e_2 = \nu(p)$. On the arc $s \in [s_{\mathrm{arc}} - \ell, s_{\mathrm{arc}} + \ell]$, $|\theta(s) - \theta(s_{\mathrm{arc}})| \le \Delta\theta(s_{\mathrm{arc}}) \le \alpha_0 < \pi/2$, so $\frac{dx'}{ds} = \cos(\theta(s) - \theta(s_{\mathrm{arc}})) \ge \cos\alpha_0 > 0$. Hence this arc is a strictly monotone convex graph $y_2 = f(x')$ over an interval $[x'_{\min}, x'_{\max}]$ satisfying $x'_{\max} \ge \ell\cos\alpha_0 = \rho$ and $x'_{\min} \le -\ell\cos\alpha_0 = -\rho$, covering all of $[-\rho, \rho]$. Restricted to $|x'| \le \rho$, $f(0) = 0$ and $|f'(x')| = |\tan(\theta(s(x')) - \theta(s_{\mathrm{arc}}))| \le \tan\Delta\theta(s_{\mathrm{arc}})$, so integrating from $0$ to $x'$ yields
$$0 \le f(x') \le |x'|\tan\Delta\theta(s_{\mathrm{arc}}) \le \rho\tan\Delta\theta(s_{\mathrm{arc}}) =: \Delta_0(s_{\mathrm{arc}}) \le \rho c_{\tan}\Delta\theta(s_{\mathrm{arc}}) \qquad (\forall |x'| \le \rho),$$
where $c_{\tan} := \tan\alpha_0/\alpha_0$. Now let $u = (0, t_u) \in \mathcal{U}_{\mathrm{good}}$ ($t_u \in (-\rho, b+\rho)$) and let $x = (x', y_2) \in B_\rho(u)$ satisfy $y_2 > \Delta_0(s_{\mathrm{arc}})$. Then $|x'| < \rho < D_0$ and $f(x') \le \Delta_0(s_{\mathrm{arc}}) < y_2 < t_u + \rho < b + 2\rho = D_0$. Because $p \in \Gamma_{D_0}$, Lemma 4.3(2) gives $B_{D_0}(0, D_0) \subset \Omega$, so the point $(x', D_0)$ lies in $B_{D_0}(0, D_0) \subset \Omega$ (as $|(x', D_0) - (0, D_0)| = |x'| < D_0$). By convexity of $\Omega$, the open vertical segment from $(x', f(x')) \in \overline{\Omega}$ to $(x', D_0) \in \Omega$ lies entirely in $\Omega$, proving $x = (x', y_2) \in \Omega$. Therefore $H_p^{+,\Delta_0} \cap B_\rho(u) \subset \Omega \cap B_\rho(u) \subset H_p^+ \cap B_\rho(u)$ for **every** $u \in \mathcal{U}_{\mathrm{good}}$. Integrating $\Delta_0$ over $\Gamma_{\mathrm{good}}$ gives
$$\frac{1}{h P}\int_{\Gamma_{\mathrm{good}}} \Delta_0(s_{\mathrm{arc}})\,ds_{\mathrm{arc}} \le \frac{2 c_{\tan}}{\cos\alpha_0}\frac{(\rho/r)^2}{s} =: \Delta_h \sim s^{1/3}. \tag{4.8}$$

**Weighted half-space integral for every $u \in \mathcal{U}_{\mathrm{good}}$:** Set $W_\rho(z) := \int_{\mathbb{R}^{d-1}}\phi_\rho(x', z)^2\,dx'$, so $\int_{-\infty}^\infty W_\rho(z)\,dz = 1$ and $\operatorname{supp}(W_\rho) \subset [-\rho, \rho]$; critically, $\int_{-\rho}^{b+\rho} W_\rho(y_d - t_u)\,dt_u = 1$ **identically** for every $y_d \in [0, b]$.
- *Upper bound (from (4.5c)):* Applying (4.6d) to $\mathcal{U}_{\mathrm{good}}$ and noting that on $H_p^+ \cap B_\rho(u)$ we have $|x'| < \rho$ and $t(x) \le y_d(x)$, the pointwise discrepancy $D(x) := \mathbf{1}_\Omega(x)\eta_b(t(x))^2 - \mathbf{1}_{y_d(x)\le b}$ satisfies $|D(x)| \le \mathbf{1}_{0 < y_d \le \Delta_0} + \frac{\pi^2 y_d^2}{4b^2}\mathbf{1}_{0 < y_d \le b} + \mathbf{1}_{y_d > b}$ at **every** $x \in H_p^+ \cap B_\rho(u)$ (using $H_p^{+,\Delta_0}\cap B_\rho(u)\subset \Omega\cap B_\rho(u)$ on $\Delta_0 < y_d \le b$). Writing $J(p, t_u) = 1 - \kappa(p) t_u$ in the main term (with $|t_u| \le y_d + \rho$ on $\operatorname{supp}(W_\rho(y_d - t_u))$ so $\int_{\Gamma_{\mathrm{good}}}\kappa\int_0^b (y_d+\rho)|\Phi_2(2y_d/h)|\,dy_d\,ds \le h P(\frac{s}{4}I_1(2) + \frac{\rho}{2r}I_0(2))$—handling the oscillating sign of $\Phi_2$ rigorously!) and using $J(p, t_u) \le 1 + \kappa(p)\rho$ in the nonnegative error integrals (giving $\int_{\Gamma_{\mathrm{good}}}(1+\kappa\rho)\Delta_0\,ds \le h P\,\Delta_{h,\mathrm{tot}}$ with $\Delta_{h,\mathrm{tot}} := \Delta_h + \frac{(\rho/r)^2}{s}\tan\alpha_0$, and $\int_{\Gamma_{\mathrm{good}}}(1+\kappa\rho)\,ds \le J_{\mathrm{fac},2}\,P$ with $J_{\mathrm{fac},2} := 1 + \rho(Y_{\mathrm{triv}})/r$) yields:
  $$f_{\mathrm{drop,up}} := L_{1,2}^{\mathrm{cl}}\Delta_{h,\mathrm{tot}}, \qquad \mathrm{tail}_{\mathrm{up}} := \bigl((1 + J_{\mathrm{fac},2}) c_{\mathrm{tail}} + J_{\mathrm{fac},2} c_{\mathrm{cut}}\bigr)\left(\frac{h}{b}\right)^{3/2}, \qquad \mathrm{curv}_{\mathrm{up}} := \frac{s}{4}I_1(2) + \frac{\rho}{2r}I_0(2),$$
  where $c_{\mathrm{tail}} := \frac{C_{J,2}}{6\sqrt{2}\pi}$ and $c_{\mathrm{cut}} := \frac{C_{J,2}\pi\sqrt{2}}{16}$.
- *Lower bound:* Substituting $z := y_d - \Delta_0(p) > 0$ on $H_p^{+,\Delta_0} \cap B_\rho(u)$ and using $1 - \eta_b(t(x))^2 \le \frac{\pi^2(z+\Delta_0)^2}{4b^2} \le \frac{\pi^2 z^2}{2b^2} + \frac{\pi^2\Delta_0^2}{2b^2}$ on $z \in (0, b - \Delta_0]$ (where $z + \Delta_0 \in [0, b]$ so $\int_{-\rho}^{b+\rho} W_\rho(z+\Delta_0-t_u)\,dt_u = 1$ identically), $|t_u| \le z + \Delta_0 + \rho$ in the Jacobian error, and $\mathcal{H}^1(\Gamma_{\mathrm{good}}) \le P$ yields $f_{\mathrm{drop,lo}} := L_{1,2}^{\mathrm{cl}}\Delta_{h,\mathrm{tot}}$,
  $$\mathrm{tail}_{\mathrm{lo}} := (1+J_{\mathrm{fac},2}) c_{\mathrm{tail}}\left(\frac{h}{b_{\mathrm{eff}}}\right)^{3/2} + 2 J_{\mathrm{fac},2} c_{\mathrm{cut}}\left(\frac{h}{b}\right)^{3/2} + J_{\mathrm{fac},2}\frac{\pi^2}{4 c_b^2}\tan\alpha_0\, I_0(2)\frac{h}{\rho}\Delta_{h,\mathrm{tot}}, \qquad \mathrm{curv}_{\mathrm{lo}} := \frac{s}{4}I_1(2) + \frac{\rho(1+\tan\alpha_0)}{2r}I_0(2),$$
  where $b_{\mathrm{eff}} := (c_b - \tan\alpha_0)\rho$.
- *Exact bad-center volume $|\mathcal{U}_{\mathrm{bad}}|$:* Since $\mathcal{U}_{\mathrm{good}} \subseteq \mathcal{U}_{\mathrm{supp}} \subset (\Omega + B_\rho)\setminus\Omega_{b+\rho}$, Steiner's formula gives $|\mathcal{U}_{\mathrm{supp}}| \le (b + 2\rho)P + \frac{\rho^2}{2r}P$, while (4.6d) gives $|\mathcal{U}_{\mathrm{good}}| = \int_{\Gamma_{\mathrm{good}}}\int_{-\rho}^{b+\rho}(1-\kappa t_u)\,dt_u\,ds \ge (b+2\rho)(1-\mathrm{lost\_perim})P - \frac{b(b+2\rho)}{2r}P$. Subtracting yields $\frac{|\mathcal{U}_{\mathrm{bad}}|}{\rho P} \le (c_b + 2)\,\mathrm{lost\_perim} + \frac{c_b(c_b+2)+1}{2}\frac{\rho}{r} =: \mathrm{bad\_fac}$.

Combining all terms gives
$$E_{\mathrm{up}}(x) := \mathrm{lost\_perim} + \frac{\operatorname{IMS}_{\mathrm{up}} + f_{\mathrm{drop,up}} + \mathrm{tail}_{\mathrm{up}} + \mathrm{curv}_{\mathrm{up}}}{T_2}, \qquad E_{\mathrm{lo}}(x) := \frac{\operatorname{IMS}_{\mathrm{lo}} + f_{\mathrm{drop,lo}} + \mathrm{tail}_{\mathrm{lo}} + \mathrm{curv}_{\mathrm{lo}} + \mathrm{bad}_{\mathrm{lo}}}{T_2}. \tag{4.9}$$
Every term in (4.9) is a positive pure power $x^{-\alpha}$ with $\alpha \in [1/3, 1]$, so **$x^{1/3} E_{\mathrm{two}}(x)$ is strictly decreasing** and **$x^3 E_{\mathrm{two}}(x)$ is strictly increasing** on $[Y_{\mathrm{triv}}, \infty)$.

### Step 4.4: Direct Inscribed-Ball Half-Space Analysis in $d \ge 3$ (Exponent $-1/4$)

In $d \ge 3$, fix parameters $c_b, c_\rho, c_R > 0$ and scale for $x \ge Y_{\mathrm{triv}}(d)$:
$$\frac{R}{r} = c_R\, s^{1/4} < 1, \qquad \frac{\rho}{r} = c_\rho\, s^{3/4}, \qquad \frac{b}{r} = c_b \frac{\rho}{r}, \qquad (c_b + 2)\frac{\rho}{r} < \frac{R}{r}.$$
Applying Lemma 4.3 gives $\Omega^{(R)} = K_R + \overline{B_R(0)} \subseteq \overline{\Omega}$, $\Gamma_{\mathrm{good}} := \Gamma_R = \partial\Omega \cap \partial\Omega^{(R)}$, and $\mathcal{U}_{\mathrm{good}} := \Phi(\Gamma_{\mathrm{good}} \times (-\rho, b+\rho)) \subseteq \mathcal{U}_{\mathrm{supp}}$ with the exact normal-coordinate area formula (4.6d) and $0 \le \kappa_i(p) \le 1/R$ a.e.
- By (4.6c) and Bernoulli's inequality, $1 - \mathcal{H}^{d-1}(\Gamma_{\mathrm{good}})/P \le 1 - (1 - R/r)^{d-1} \le (d-1)R/r =: \mathrm{lost\_perim}$ (a pure power $s^{1/4}$).
- For every $u = p + t_u\nu_p \in \mathcal{U}_{\mathrm{good}}$, the inscribed ball $B_R(p + R\nu_p) \subset \Omega$ has $R > b + 2\rho > y_d(x)$ for all $x \in B_\rho(u)$, so if $y_d(x) > \Delta_{\mathrm{exact}} := R - \sqrt{R^2 - \rho^2}$, then $|x - (p + R\nu_p)|^2 = |x'|^2 + (R - y_d)^2 < \rho^2 + (R^2 - \rho^2) = R^2$, proving $H_p^{+,\Delta_{\mathrm{exact}}} \cap B_\rho(u) \subset \Omega \cap B_\rho(u) \subset H_p^+ \cap B_\rho(u)$ identically. Setting $c_{\mathrm{sag}} := (1 + \sqrt{1 - (\rho_Y/R_Y)^2})^{-1}$ (evaluated at $Y_{\mathrm{triv}}$), $\Delta_{\mathrm{exact}} \le c_{\mathrm{sag}} \rho^2/R =: \Delta$ (pure power $s^{5/4}$, so $\Delta_h := \Delta/h \sim s^{1/4}$) and $\Delta/b \le \Delta_Y/b_Y < 1/2$ uniformly on $[Y_{\mathrm{triv}}, \infty)$.
- On $\Gamma_{\mathrm{good}}$, $0 \le \kappa_i \le 1/R$, so $J_{\min} := (1 - \frac{b+\rho}{R})^{d-1} \le J(p, t_u) \le (1 + \frac{\rho}{R})^{d-1} \le J_{\max, Y}$ (evaluated at $Y_{\mathrm{triv}}$). By Bernoulli and the Mean Value Theorem, $|J(p, t_u) - 1| \le (d-1) J_{\max, Y} \frac{b+\rho}{R} =: J_{\mathrm{dev}}$ (pure power $s^{1/2}$), bounding the oscillatory-sign Jacobian integral rigorously by $\mathrm{curv}_{\mathrm{up}} = \mathrm{curv}_{\mathrm{lo}} := J_{\mathrm{dev}} I_0(d)/2$.
- Using $|\Phi_d(t)| \le C_\phi(d) t^{-(d/2+1)}$ with $C_\phi(d) := 2^{1-d/2}\pi^{-d/2}$ beyond $T_b = 2b/h > 2$ gives $\mathrm{tail}_b := \frac{C_\phi(d)}{d} T_b^{-d/2}$ and $\mathrm{cut}_b := \frac{\pi^2}{32}(h/b)^2 I_2(T_b)$, where $I_2(T_b) = 2 C_\phi(3)\sqrt{T_b}$ ($d=3$), $\frac{L_{1,4}^{\mathrm{cl}}}{3} + C_\phi(4)\ln T_b$ ($d=4$; note $T_b(Y_{\mathrm{triv}}) > e$ is certified so $x^{-1/4}\ln T_b$ is strictly decreasing on $[Y_{\mathrm{triv}}, \infty)$), and $\frac{L_{1,d}^{\mathrm{cl}}}{3} + \frac{C_\phi(d)}{d/2 - 2}$ ($d \ge 5$). Setting $T_{b,\mathrm{eff}} := (1 - \Delta_Y/b_Y) T_b$ and $\mathrm{tail}_{b,\mathrm{eff}} := \frac{C_\phi(d)}{d} T_{b,\mathrm{eff}}^{-d/2}$ gives $\mathrm{tail}_{\mathrm{up}} := (1 + J_{\max, Y})\mathrm{tail}_b + J_{\max, Y}\mathrm{cut}_b$ and $\mathrm{tail}_{\mathrm{lo}} := (1 + J_{\max, Y})\mathrm{tail}_{b,\mathrm{eff}} + 2 J_{\max, Y}\mathrm{cut}_b + J_{\max, Y}\frac{\pi^2\Delta^2}{4 b^2} I_0(d)$.
- For $|\mathcal{U}_{\mathrm{bad}}| = |\mathcal{U}_{\mathrm{supp}}| - |\mathcal{U}_{\mathrm{good}}|$, Steiner's bound (Lemma 2.1(2)) gives $\frac{|\mathcal{U}_{\mathrm{supp}}|}{\rho P} \le (c_b + 1) + \frac{(1 + \rho/r)^d - 1}{d(\rho/r)}$, while $\frac{|\mathcal{U}_{\mathrm{good}}|}{\rho P} \ge (1 - \frac{R}{r})^{d-1}\bigl(1 + (c_b+1)(1 - \frac{b+\rho}{R})^{d-1}\bigr)$. Subtracting via Bernoulli yields the pure-power bound
  $$\frac{|\mathcal{U}_{\mathrm{bad}}|}{\rho P} \le (c_b + 2)(d - 1)\frac{R}{r} + (c_b + 1)(d - 1)\frac{b+\rho}{R} + \frac{(1 + \rho_Y/r)^d - 1 - d(\rho_Y/r)}{d(\rho_Y/r)^2}\frac{\rho}{r} =: \mathrm{bad\_fac}.$$

Combining all terms gives
$$E_{\mathrm{up}}(x) := \mathrm{lost\_perim} + \frac{\operatorname{IMS}_{\mathrm{up}} + f_{\mathrm{drop,up}} + \mathrm{tail}_{\mathrm{up}} + \mathrm{curv}_{\mathrm{up}}}{T_d}, \qquad E_{\mathrm{lo}}(x) := \frac{\operatorname{IMS}_{\mathrm{lo}} + f_{\mathrm{drop,lo}} + \mathrm{tail}_{\mathrm{lo}} + \mathrm{curv}_{\mathrm{lo}} + \mathrm{bad}_{\mathrm{lo}}}{T_d}. \tag{4.10}$$
Every term in (4.10) is a positive pure power $x^{-\alpha}$ ($\alpha \in [1/4, 3/2]$) (plus one $c x^{-1/2}\ln(c_1 x^{1/4})$ term in $d = 4$ with certified $T_b(Y_{\mathrm{triv}}) > e$), guaranteeing rigorously that **$x^{1/4} E_{\mathrm{two}}(x)$ is strictly decreasing** and **$x^{d+1} E_{\mathrm{two}}(x)$ is strictly increasing** on $[Y_{\mathrm{triv}}, \infty)$. This completes Theorem 2. $\square$

---

## 5. Pillar 3: Proof of Theorem 3 (Explicit Dyadic-Cube One-Term Weyl Bound at $\gamma = 0$)

Fix the scale parameter $c_0 = 10$ and set $x := r\sqrt{\mu}$.

1. **Small-energy regime ($x \le c_0\sqrt{d}$):**
   Optimizing $\Lambda = (1 + 2/d)\mu$ in $N^D(\mu; \Omega) \le (\Lambda - \mu)^{-1} R_1(\Lambda; \Omega)$ together with Berezin's bound gives $0 \le N^D(\mu; \Omega) \le \bigl(\frac{d+2}{d}\bigr)^{d/2} L_{0,d}^{\mathrm{cl}} |\Omega| \mu^{d/2}$. Using $|\Omega| \le r P$ (Lemma 2.1(1)) yields
   $$\frac{|f^{(0)}(\mu; \Omega)|}{P\mu^{(d-1)/2}} \le \left(\frac{d+2}{d}\right)^{d/2} L_{0,d}^{\mathrm{cl}} c_0\sqrt{d} + \frac{1}{4} L_{0, d-1}^{\mathrm{cl}} =: C_{\mathrm{small}}(d). \tag{5.1}$$

2. **Large-energy regime ($x > c_0\sqrt{d}$) via Whitney dyadic-cube bracketing:**
   Set $\ell_0 := r/\sqrt{d}$ and $K := \lceil \log_2(x / (c_0\sqrt{d})) \rceil \ge 1$, so the finest cube side $\ell_K := 2^{-K}\ell_0$ satisfies
   $$\frac{c_0}{2\sqrt{\mu}} \le \ell_K \le \frac{c_0}{\sqrt{\mu}}, \qquad \sqrt{d}\,\ell_K \le \frac{c_0\sqrt{d}}{\sqrt{\mu}} < r.$$
   Because $c_0\sqrt{d} \ge 10\sqrt{2} > 2$, we have $1 - \frac{\ln(c_0\sqrt{d})}{\ln 2} < 0$, and therefore
   $$K \le 1 + \frac{\ln(x/(c_0\sqrt{d}))}{\ln 2} \le \frac{\ln_+ x}{\ln 2}. \tag{5.2}$$
   Partition $\Omega$ using a dyadic grid of side lengths $\ell_k = 2^{-k}\ell_0$ ($k = 0, 1, \dots, K$): let $\mathcal{I}_0$ be the cubes of side $\ell_0$ contained in $\Omega$; inductively let $\mathcal{I}_k$ ($1 \le k \le K$) be the cubes of side $\ell_k$ contained in $\Omega$ whose parent of side $2\ell_k$ meets $\partial\Omega$; and let $\mathcal{B}_K$ be the cubes of side $\ell_K$ intersecting $\partial\Omega$. By Lemma 2.1(1)–(2):
   - $\#\mathcal{I}_0 \ell_0^{d-1} \le |\Omega|/\ell_0 \le \sqrt{d}\,P$.
   - For $1 \le k \le K$, every $Q \in \mathcal{I}_k$ lies inside the inner collar $\{d(x,\partial\Omega) \le 2\sqrt{d}\ell_k\}$ of volume $\le 2\sqrt{d}\ell_k P$, so $\#\mathcal{I}_k \ell_k^{d-1} \le 2\sqrt{d}\,P$.
   - Every $Q \in \mathcal{B}_K$ lies in the two-sided $\sqrt{d}\ell_K$-collar of $\partial\Omega$; its inner volume is $\le \sqrt{d}\ell_K P$ and its outer volume is $\le \beta_{\mathrm{out}}(d)\sqrt{d}\ell_K P$ by (2.2) (where $\beta_{\mathrm{out}}(2) = 3/2$ and $\beta_{\mathrm{out}}(d) = (2^d-1)/d$ for $d \ge 3$). Hence $\#\mathcal{B}_K \ell_K^{d-1} \le (1 + \beta_{\mathrm{out}}(d))\sqrt{d}\,P =: \beta_{\mathrm{bdry}}(d)\sqrt{d}\,P$.

   For any cube $Q$ of side $\ell$, elementary Gauss lattice-point counting in $\mathbb{Z}_{>0}^d$ and $\mathbb{Z}_{\ge 0}^d$ gives
   $$N^D(\mu; Q) \ge L_{0,d}^{\mathrm{cl}} \ell^d \mu^{d/2} - d\,L_{0,d-1}^{\mathrm{cl}}\ell^{d-1}\mu^{(d-1)/2}, \qquad N^N(\mu; Q) \le \sum_{j=0}^d \binom{d}{j} L_{0,d-j}^{\mathrm{cl}} \ell^{d-j}\mu^{(d-j)/2}$$
   (with $L_{0,0}^{\mathrm{cl}} := 1$). Applying Dirichlet–Neumann bracketing $\sum_{Q \in \bigcup \mathcal{I}_k} N^D(\mu; Q) \le N^D(\mu; \Omega) \le \sum_{Q \in \bigcup \mathcal{I}_k \cup \mathcal{B}_K} N^N(\mu; Q)$:
   - **Lower bound on $N^D(\mu; \Omega)$:** The missing volume $|\Omega \setminus \bigcup \mathcal{I}_k| \le \sqrt{d}\ell_K P \le \sqrt{d} c_0 P \mu^{-1/2}$, and the $j=1$ face sum contributes $d L_{0,d-1}^{\mathrm{cl}} \sqrt{d}(1 + 2K) P \mu^{(d-1)/2}$. Including $\frac{1}{4}L_{0,d-1}^{\mathrm{cl}}$ gives
     $$C_{\mathrm{lo}}(d) := \sqrt{d}\,c_0 L_{0,d}^{\mathrm{cl}} + d\sqrt{d}\,L_{0,d-1}^{\mathrm{cl}} + \frac{1}{4} L_{0,d-1}^{\mathrm{cl}}, \qquad b_0(d) := \frac{2 d\sqrt{d}\,L_{0,d-1}^{\mathrm{cl}}}{\ln 2}.$$
   - **Upper bound on $N^D(\mu; \Omega)$:** The extra outer volume is $\le \beta_{\mathrm{out}}(d)\sqrt{d} c_0 P \mu^{-1/2}$; the $j=1$ faces give $d\sqrt{d}\,L_{0,d-1}^{\mathrm{cl}}(1 + \beta_{\mathrm{bdry}}(d) + 2K)$; and for $j \ge 2$, using $\ell_k^{-(j-1)} = 2^{-(K-k)(j-1)}\ell_K^{-(j-1)} \le 2^{-(K-k)(j-1)}(2\sqrt{\mu}/c_0)^{j-1}$ and $\sum_{k=0}^K 2^{-(K-k)(j-1)} \le 2$ gives
     $$C_{\mathrm{up}}(d) := \beta_{\mathrm{out}}(d)\sqrt{d}\,c_0 L_{0,d}^{\mathrm{cl}} + d\sqrt{d}\,L_{0,d-1}^{\mathrm{cl}}(1 + \beta_{\mathrm{bdry}}(d)) + \sum_{j=2}^d \binom{d}{j} L_{0,d-j}^{\mathrm{cl}}(4 + \beta_{\mathrm{bdry}}(d))\sqrt{d}\left(\frac{2}{c_0}\right)^{j-1} + \frac{1}{4}L_{0,d-1}^{\mathrm{cl}}.$$

Setting $a_0(d) := \max(C_{\mathrm{small}}(d), C_{\mathrm{lo}}(d), C_{\mathrm{up}}(d))$ and using (5.2) establishes Theorem 3 for all $\mu > 0$. $\square$

---

## 6. Pillar 4: Proof of Theorem 4 (Explicit Sublinear Exponents $\sigma_*(d) < 1$ and Product Corollaries)

Fix $d \in \{2, 3, 4, 5, 6\}$, $\sigma = \sigma_*(d) = 1 - \varepsilon_*(d)$, and let $\Omega \subset \mathbb{R}^d$ be any bounded convex domain with inradius $r = r_{\mathrm{in}}(\Omega)$. By Aizenman–Lieb / Riesz-mean lifting, proving (1.1) at $\sigma = \sigma_*(d)$ immediately implies (1.1) for all $\sigma \ge \sigma_*(d)$. We cover all $x := r\sqrt{\Lambda} \in (0, \infty)$ in three regimes:

### Step 6.1: Trivial Regime ($0 < x \le \pi/2$)

By Lemma 2.1(3) (Hersch–Protter), $\lambda_1(\Omega) \ge \frac{\pi^2}{4 r^2}$, so $R_\sigma(\Lambda; \Omega) = 0 \le L_{\sigma, d}^{\mathrm{cl}} |\Omega| \Lambda^{\sigma + d/2}$ whenever $x \le \pi/2$.

### Step 6.2: High-Energy Regime ($x \ge X_0$) via Riesz Log-Convexity

For $\gamma \in [0, 1]$, define the two-term discrepancy
$$f^{(\gamma)}(\Lambda) := L_{\gamma, d}^{\mathrm{cl}} |\Omega| \Lambda^{\gamma + d/2} - \frac{1}{4} L_{\gamma, d-1}^{\mathrm{cl}} P \Lambda^{\gamma + (d-1)/2} - R_\gamma(\Lambda; \Omega).$$
Since $\frac{d}{d\mu} f^{(1)}(\mu) = f^{(0)}(\mu)$ a.e. with $f^{(1)}(0) = 0$, the Riemann–Liouville identity gives
$$f^{(\sigma)}(\Lambda) = \sigma \int_0^\Lambda (\Lambda - \mu)^{\sigma - 1} f^{(0)}(\mu)\,d\mu.$$
For any $\delta \in (0, \Lambda)$, splitting the integral at $\Lambda - \delta$ and integrating by parts on $[0, \Lambda - \delta]$ yields
$$\begin{aligned}
|f^{(\sigma)}(\Lambda)| &\le \sigma \int_{\Lambda-\delta}^\Lambda (\Lambda - \mu)^{\sigma-1} |f^{(0)}(\mu)|\,d\mu + \sigma\delta^{\sigma-1}|f^{(1)}(\Lambda - \delta)| + \sigma(1-\sigma)\int_0^{\Lambda-\delta}(\Lambda-\mu)^{\sigma-2}|f^{(1)}(\mu)|\,d\mu \\
&\le \delta^\sigma M_0(\Lambda) + 2\sigma \delta^{\sigma - 1} M_1(\Lambda),
\end{aligned}$$
where $M_j(\Lambda) := \sup_{\mu \in [0, \Lambda]} |f^{(j)}(\mu)|$ ($j = 0, 1$). Given any explicit upper bounds $\overline{M}_j(\Lambda) \ge M_j(\Lambda)$ ($j = 0, 1$) such that $\delta := \frac{2(1-\sigma)\overline{M}_1(\Lambda)}{\overline{M}_0(\Lambda)} < \Lambda$, substituting this deterministic $\delta \in (0, \Lambda)$ into $\delta^\sigma \overline{M}_0(\Lambda) + 2\sigma \delta^{\sigma-1}\overline{M}_1(\Lambda)$ produces the unconditional **Riesz log-convexity inequality**
$$|f^{(\sigma)}(\Lambda)| \le 2^\sigma (1-\sigma)^{-(1-\sigma)} \overline{M}_0(\Lambda)^{1-\sigma} \overline{M}_1(\Lambda)^\sigma. \tag{6.1}$$

We evaluate $\overline{M}_0(\Lambda)$ and $\overline{M}_1(\Lambda)$ for all $x = r\sqrt{\Lambda} \ge X_0$:
1. By Theorem 3, $|f^{(0)}(\mu)| \le A_0(r\sqrt{\mu}) P \mu^{(d-1)/2}$ where $A_0(y) := a_0(d) + b_0(d)\ln_+ y$ is increasing in $y$; hence $M_0(\Lambda) \le \overline{M}_0(\Lambda) := A_0(x) P \Lambda^{(d-1)/2}$.
2. Writing $y := r\sqrt{\mu} \in [0, x]$, $|f^{(1)}(\mu)| \le T_d P r^{-(d+1)} y^{d+1} E_{\mathrm{bound}}(y)$.
   - For $y \in [Y_{\mathrm{triv}}, x]$, Theorem 2 gives $E_{\mathrm{bound}}(y) \le E_{\mathrm{two}}(y)$, and because every term of (4.9)–(4.10) is a pure power $y^{-\alpha}$ with $\alpha \le 3/2 < d + 1$ (plus one $y^{-1/2}\ln(c_1 y^{1/4})$ term in $d = 4$), $y^{d+1} E_{\mathrm{two}}(y)$ is strictly increasing on $[Y_{\mathrm{triv}}, \infty)$ and attains its maximum at $y = x$.
   - For $y \in [0, Y_{\mathrm{triv}}]$, Berezin–Li–Yau and $|\Omega| \le r P$ give $E_{\mathrm{bound}}(y) \le \max\bigl(1,\, (L_{1,d}^{\mathrm{cl}}/T_d) y\bigr)$. In `verify.py` (`certify_dimension`), we certify at $X_0$ that $(Y_{\mathrm{triv}}/X_0)^{d+1}\max(1, (L_{1,d}^{\mathrm{cl}}/T_d)Y_{\mathrm{triv}}) < 10^{-3} E_{\mathrm{two}}(X_0)$, which strictly decreases for $x \ge X_0$. Hence $M_1(\Lambda) \le \overline{M}_1(\Lambda) := T_d E_{\mathrm{two}}(x) P \Lambda^{(d+1)/2}$ for all $x \ge X_0$.
3. *Unconditional validity of $\delta < \Lambda$:* With these deterministic bounds, $\frac{\delta}{\Lambda} = \frac{2(1-\sigma) T_d E_{\mathrm{two}}(x)}{A_0(x)}$ is strictly decreasing in $x \ge X_0$ and explicitly certified $< 1$ (in fact $< 10^{-8}$) at $x = X_0$ in `verify.py`.

Substituting both suprema into (6.1), we obtain $|f^{(\sigma)}(\Lambda)| \le \frac{1}{4} L_{\sigma, d-1}^{\mathrm{cl}} P \Lambda^{\sigma + (d-1)/2}$—and hence $R_\sigma(\Lambda; \Omega) \le L_{\sigma, d}^{\mathrm{cl}} |\Omega| \Lambda^{\sigma + d/2}$—whenever
$$\mathcal{R}(x) := \frac{2^\sigma (1-\sigma)^{-(1-\sigma)} A_0(x)^{1-\sigma} \bigl(T_d E_{\mathrm{two}}(x)\bigr)^\sigma}{\frac{1}{4} L_{\sigma, d-1}^{\mathrm{cl}}} \le 1. \tag{6.2}$$
Since $x^{\beta(d)} E_{\mathrm{two}}(x)$ is strictly decreasing on $[X_0, \infty)$, we have $E_{\mathrm{two}}(x) \le E_{\mathrm{two}}(X_0)(x/X_0)^{-\beta(d)}$, and the logarithmic derivative of $A_0(x)^{1-\sigma} x^{-\beta(d)\sigma}$ with respect to $\ln x$ is $\frac{(1-\sigma) b_0}{A_0(x)} - \beta(d)\sigma < 0$ for all $x \ge X_0$ (certified at $x = X_0$ in `verify.py`). Thus certifying $\mathcal{R}(X_0) < 1$ proves (1.1) for **all $x \ge X_0$**.

### Step 6.3: Low-to-Moderate Energy Regime ($\pi/2 < x < X_0$) via Laptev Extrapolation

For any $\Lambda' > \Lambda$ and $t \le \Lambda$, Young's inequality applied to $u = \Lambda - t > 0$ and $v = \Lambda' - \Lambda > 0$ gives
$$(\Lambda - t)_+^\sigma \le \sigma^\sigma (1-\sigma)^{1-\sigma} (\Lambda' - \Lambda)^{\sigma - 1} (\Lambda' - t)_+ < (1-\sigma)^{1-\sigma} (\Lambda' - \Lambda)^{\sigma - 1} (\Lambda' - t)_+. \tag{6.3}$$
Summing over eigenvalues and choosing the optimal shifted energy $\Lambda' := \frac{d + 2}{d + 2\sigma}\Lambda$ (so $x' := r\sqrt{\Lambda'} \in (\pi/2, X_1]$ where $X_1 := \sqrt{\frac{d+2}{d+2\sigma}}\,X_0$) yields: if $R_1(\Lambda'; \Omega) \le (1 - \delta_{\min}) L_{1,d}^{\mathrm{cl}} |\Omega| (\Lambda')^{1+d/2}$ for all $x' \in (\pi/2, X_1]$, then
$$\frac{R_\sigma(\Lambda; \Omega)}{L_{\sigma, d}^{\mathrm{cl}} |\Omega| \Lambda^{\sigma + d/2}} \le \sigma^\sigma f_1^D(\sigma, d)(1 - \delta_{\min}) < f_1^D(\sigma, d)(1 - \delta_{\min}), \tag{6.4}$$
where the classical Laptev extrapolation factor is
$$f_1^D(\sigma, d) := \frac{(1 + d/2)^{1+d/2}\,\Gamma(1 + \sigma + d/2)}{(\sigma + d/2)^{\sigma + d/2}\,\Gamma(2 + d/2)\,\Gamma(1 + \sigma)}. \tag{6.5}$$
Using the exact Young factor $\sigma^\sigma f_1^D(\sigma, d)$ from (6.3)–(6.4), it suffices to certify a uniform relative deficit $\delta_{\min} > 0$ on $(\pi/2, X_1]$ such that $\sigma^\sigma f_1^D(\sigma, d)(1 - \delta_{\min}) < 1$. We split $(\pi/2, X_1]$ at $X_{\mathrm{split}}$:
1. **On $(\pi/2, X_{\mathrm{split}}]$ (Pillar 1):** Since $\frac{d}{dx}[x^{-2}(1 - e_d(Y))] = x^{-3}(-2 + 5 e_d(Y))$ and `verify.py` certifies $5 e_d(Y(\pi/2)) < 2$ in every dimension $d \in \{2,\dots,6\}$, $\delta_1(d; x')$ is strictly decreasing on $(\pi/2, X_{\mathrm{split}}]$, so the relative deficit is at least $\delta_1(d; X_{\mathrm{split}})$.
2. **On $[X_{\mathrm{split}}, X_1]$ (Pillar 2):** Using Theorem 2 and $|\Omega| \le r P$ (Lemma 2.1(1)), the relative deficit below $L_{1,d}^{\mathrm{cl}} |\Omega| (\Lambda')^{1+d/2}$ is at least
   $$\frac{T_d P (\Lambda')^{(d+1)/2}\bigl(1 - E_{\mathrm{up}}(x')\bigr)}{L_{1,d}^{\mathrm{cl}} |\Omega| (\Lambda')^{1+d/2}} \ge \frac{T_d}{L_{1,d}^{\mathrm{cl}}} \cdot \frac{1 - C_{\mathrm{up}}(x')^{-\beta(d)}}{x'} =: \delta_2(x'),$$
   where $C_{\mathrm{up}} := E_{\mathrm{up}}(X_{\mathrm{split}}) X_{\mathrm{split}}^{\beta(d)}$ (valid because every term of $E_{\mathrm{up}}(x')(x')^{\beta(d)}$ in (4.9)–(4.10) is monotonically non-increasing on $[Y_{\mathrm{triv}}, \infty)$!). Because $g(y) := (1 - C_{\mathrm{up}} y^{-\beta})/y$ is strictly unimodal on $(C_{\mathrm{up}}^{1/\beta}, \infty)$, its minimum on $[X_{\mathrm{split}}, X_1]$ is attained at an endpoint: $\min_{[X_{\mathrm{split}}, X_1]} \delta_2 = \min(\delta_2(X_{\mathrm{split}}), \delta_2(X_1))$.

Setting $\delta_{\min} := \min\bigl(\delta_1(d; X_{\mathrm{split}}),\, \delta_2(X_{\mathrm{split}}),\, \delta_2(X_1)\bigr)$ and certifying $\sigma^\sigma f_1^D(\sigma_*(d), d)(1 - \delta_{\min}) < 1$ closes the entire interval $(\pi/2, X_0)$ and completes Theorem 4(1).

### Table 1: Complete Directed-Rounded Certified Constants (`submission/verify.py`)

*(All upper bounds are rounded strictly upward via `ROUND_CEILING` and all lower bounds strictly downward via `ROUND_FLOOR`; Bessel tail ratios, centered radii, and dyadic/contiguous quadrature grids are rigorously outward-enclosed in `mpmath.iv`.)*

| $d$ | $j_{d/2-1, 1} \in [\mathrm{lb}, \mathrm{ub}]$ | $K_{\mathrm{surf}}^{\mathrm{ub}}$ | $I_0^{\mathrm{ub}}$ | $I_1^{\mathrm{ub}}$ | $A_0^{\mathrm{ub}}(x) = a_0 + b_0\ln_+ x$ | $E_{\mathrm{up}}^{\mathrm{ub}}(X_{\mathrm{split}})$ | $E_{\mathrm{two}}^{\mathrm{ub}}(X_0)$ | $C_{\mathrm{two}}^{\mathrm{ub}}(X_0)$ | $\mathcal{R}^{\mathrm{ub}}(X_0) < 1$ | $\delta_{\min}^{\mathrm{lb}}$ | $1 - \sigma^\sigma f_1^D(1-\delta_{\min})$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $2^*$ | $[2.404825, 2.404826]$ | $3.5563$ | $0.13236$ | $0.41252$ | $6.758 + 2.598\ln_+ x$ | $\le 0.9498$ | $\le 0.3966$ | $22.40$ | $0.7932$ | $1.641 \times 10^{-9}$ | $\ge 9.635 \times 10^{-11}$ |
| $3$ | $[3.141592, 3.141593]$ | $5.0445$ | $0.02471$ | $0.05890$ | $5.429 + 1.194\ln_+ x$ | $\le 0.9910$ | $\le 0.3878$ | $44.92$ | $0.7756$ | $1.538 \times 10^{-11}$ | $\ge 3.593 \times 10^{-12}$ |
| $4$ | $[3.831705, 3.831706]$ | $6.3669$ | $0.00449$ | $0.00993$ | $3.721 + 0.390\ln_+ x$ | $\le 0.9769$ | $\le 0.3520$ | $61.79$ | $0.7039$ | $1.248 \times 10^{-12}$ | $\ge 1.875 \times 10^{-13}$ |
| $5$ | $[4.493409, 4.493410]$ | $7.7287$ | $0.00084$ | $0.00176$ | $2.368 + 0.103\ln_+ x$ | $\le 0.9726$ | $\le 0.3270$ | $81.17$ | $0.6539$ | $1.822 \times 10^{-13}$ | $\ge 2.461 \times 10^{-14}$ |
| $6$ | $[5.135622, 5.135623]$ | $9.0875$ | $0.00018$ | $0.00034$ | $1.485 + 0.023\ln_+ x$ | $\le 0.9719$ | $\le 0.3031$ | $104.24$ | $0.6061$ | $2.721 \times 10^{-14}$ | $\ge 2.974 \times 10^{-15}$ |

*(Note: $K_{\mathrm{surf}}^{\mathrm{ub}}(3) \le 5.0445$ is computed on an exact dyadic grid of $256$ subintervals with the exact closed-form $J_{1/2}(t) = \sqrt{2t/\pi}\,\frac{\sin t}{t}$ enclosure in `verify.py`, whose first cell $[0, 1/256]$ strictly contains both endpoints $0$ and $J_{1/2}(j/256)$.)*

### Step 6.4: Proof of Theorem 4(2)–(3) (Laptev Lifting for Prisms and Arbitrary Non-Convex Products)

For any Cartesian product $\Omega = \Omega_1 \times \Omega_2 \subset \mathbb{R}^{d_1} \times \mathbb{R}^{d_2}$, the Dirichlet eigenvalues are $\lambda_j(\Omega_1) + \mu_k(\Omega_2)$ and the semiclassical constants satisfy the exact factorization $L_{\sigma, d_1}^{\mathrm{cl}} L_{\sigma + d_1/2, d_2}^{\mathrm{cl}} = L_{\sigma, d_1 + d_2}^{\mathrm{cl}}$ (Laptev 1997).
- **Convex prisms $\Omega = (0, L) \times \Omega_{\mathrm{conv}} \subset \mathbb{R}^{1+d}$:** Since $(0, L) \subset \mathbb{R}^1$ tiles $\mathbb{R}$ and obeys Pólya's conjecture for all $\sigma \ge 0$, for any $\sigma \ge \frac{1}{2} - \varepsilon_*(d)$ we have $\sigma + \frac{1}{2} \ge \sigma_*(d)$, so Theorem 4(1) yields
  $$R_\sigma(\Lambda; (0, L) \times \Omega_{\mathrm{conv}}) = \sum_{k \ge 1} R_\sigma\bigl(\Lambda - \lambda_k(\Omega_{\mathrm{conv}}); (0, L)\bigr) \le L_{\sigma, 1}^{\mathrm{cl}} L\, R_{\sigma + 1/2}(\Lambda; \Omega_{\mathrm{conv}}) \le L_{\sigma, d+1}^{\mathrm{cl}} |(0, L) \times \Omega_{\mathrm{conv}}| \Lambda^{\sigma + (d+1)/2}.$$
- **Arbitrary non-convex products $\Omega = \Omega_{\mathrm{conv}} \times U \subset \mathbb{R}^{d+m}$ ($d \in \{2,\dots,6\}$, $m \ge 1$):** For any $\sigma \ge \sigma_*(d)$ and any bounded open set $U \subset \mathbb{R}^m$ (with **no** convexity, regularity, or connectedness assumption), we have $\sigma + d/2 \ge 1$ since $d \ge 2$. Applying Theorem 4(1) to $\Omega_{\mathrm{conv}}$ and Berezin–Li–Yau (at exponent $\sigma + d/2 \ge 1$) to $U$ gives
  $$R_\sigma(\Lambda; \Omega_{\mathrm{conv}} \times U) = \sum_{j \ge 1} R_\sigma\bigl(\Lambda - \mu_j(U); \Omega_{\mathrm{conv}}\bigr) \le L_{\sigma, d}^{\mathrm{cl}} |\Omega_{\mathrm{conv}}|\, R_{\sigma + d/2}(\Lambda; U) \le L_{\sigma, d+m}^{\mathrm{cl}} |\Omega_{\mathrm{conv}} \times U| \Lambda^{\sigma + (d+m)/2}. \qquad \square$$

---

## 7. Prong 2: Proof of Theorem 5 (Universal Low-to-Moderate Energy Thresholds for All Bounded Open Sets)

Let $\Omega \subset \mathbb{R}^d$ ($d \in \{2, 3, 4\}$) be **any** bounded open set (no convexity assumption). By scale invariance, normalize $|\Omega| = 1$ and write $E := \Lambda |\Omega|^{2/d}$. Three classical inequalities hold universally for every unit-volume bounded open set:
1. **Faber–Krahn (Faber 1923; Krahn 1924, 1926):** $\lambda_1(\Omega) \ge \lambda_{1,\mathrm{FK}}(d) := j_{d/2-1, 1}^2\,\omega_d^{2/d}$.
2. **Krahn–Szegő (Krahn 1926):** $\lambda_2(\Omega) \ge \lambda_{2,\mathrm{KS}}(d) := 2^{2/d}\lambda_{1,\mathrm{FK}}(d)$.
3. **Berezin–Li–Yau (Berezin 1972; Li–Yau 1983):** $\frac{1}{k}\sum_{j=1}^k \lambda_j(\Omega) \ge c_{\mathrm{LY}}(d)\,k^{2/d}$ for all $k \ge 1$, where $c_{\mathrm{LY}}(d) := \frac{d}{d+2}(L_{0,d}^{\mathrm{cl}})^{-2/d}$.

Fix $E \in [\lambda_{1,\mathrm{FK}}, E_{\mathrm{cert}}]$ and let $k := N^D(E; \Omega) = \#\{j : \lambda_j(\Omega) < E\}$. Necessarily $c_{\mathrm{LY}}(d)\,k^{2/d} < E \le E_{\mathrm{cert}}$, which bounds $k \le k_{\max}(E_{\mathrm{cert}}, d)$ finitely.
- For $k = 1$: $R_\sigma(E) = (E - \lambda_1)^\sigma \le (E - \lambda_{1,\mathrm{FK}})^\sigma$.
- For $k = 2$ (possible only for $E > \lambda_{2,\mathrm{KS}}$): since $\lambda_{1,\mathrm{FK}} + \lambda_{2,\mathrm{KS}} > c_{\mathrm{LY}}(d) 2^{1+2/d}$ in $d = 2, 3, 4$, monotonicity immediately yields $R_\sigma(E) \le (E - \lambda_{1,\mathrm{FK}})^\sigma + (E - \lambda_{2,\mathrm{KS}})^\sigma$.
- For $k \ge 3$ (possible only for $E > \lambda_{2,\mathrm{KS}}$): by concavity of $t \mapsto (E - t)^\sigma$ for $\sigma \in (0, 1)$, Jensen's inequality gives
  $$R_\sigma(E) = \sum_{j=1}^k (E - \lambda_j)^\sigma \le k\left(E - \frac{1}{k}\sum_{j=1}^k \lambda_j\right)^\sigma \le k\bigl(E - \bar{\lambda}_k(d)\bigr)_+^\sigma, \qquad \bar{\lambda}_k(d) := \max\!\left(\frac{\lambda_{1,\mathrm{FK}} + (k-1)\lambda_{2,\mathrm{KS}}}{k},\; c_{\mathrm{LY}}(d)\,k^{2/d}\right).$$

For every single-term bound $q(E) := \frac{k (E - \bar{\lambda})_+^\sigma}{L_{\sigma, d}^{\mathrm{cl}} E^{\sigma + d/2}}$, differentiating $\ln q(E)$ shows that $q$ is **strictly unimodal** on $(\bar{\lambda}, \infty)$ with unique global maximum at $E_{\mathrm{peak}} = (1 + 2\sigma/d)\bar{\lambda}$. Thus its exact supremum on any closed interval $[e_{\mathrm{lo}}, e_{\mathrm{hi}}]$ is attained on $\{e_{\mathrm{lo}}, e_{\mathrm{hi}}, E_{\mathrm{peak}}\} \cap [e_{\mathrm{lo}}, e_{\mathrm{hi}}]$, enabling zero-wrapping outward-rounded interval certification in `verify.py` (`certify_general_open_sets`, using 400 subintervals for the $k=2$ sum and exact unimodality for $k=1$ and all $3 \le k \le k_{\max}$).

### Table 2: Directed-Rounded Universal Low-to-Moderate Energy Thresholds vs. Wang–Xie (`arXiv:2611.01741v2`, Eqs. 1.7 & 1.10)

Wang and Xie (`arXiv:2611.01741v2`, 13 November 2026, Equations (1.7) and (1.10)) established the volume-only eigenvalue-sum refinement $\sum_{j=1}^k \lambda_j \ge L_k^{\mathrm{LY}} + \Delta_{\mathrm{WX}}(d) |\Omega|^{-2/d} k$ for every bounded open set $\Omega \subset \mathbb{R}^d$, where $\Delta_{\mathrm{WX}}(d) := \frac{d}{2(d+1)^2}(\frac{\omega_{d-1}}{\omega_d})^2 (\frac{3}{4})^{d-1} (2\pi)^2 \omega_d^{-2/d}$ ($\Delta_{\mathrm{WX}} \ge 0.4244, 0.4506, 0.4321$ in $d = 2, 3, 4$). By Legendre duality, this yields the shifted Berezin bound $R_1(\Lambda; \Omega) \le L_{1,d}^{\mathrm{cl}} |\Omega| (\Lambda - \Delta_{\mathrm{WX}}(d)|\Omega|^{-2/d})_+^{1+d/2}$, and Young extrapolation (6.3)–(6.4) then guarantees (1.1) whenever $E \le E_{\mathrm{WX}}(\sigma, d) := \frac{d+2\sigma}{d+2}\frac{\Delta_{\mathrm{WX}}(d)}{1 - (\sigma^\sigma f_1^D(\sigma, d))^{-2/(d+2)}}$. Table 2 compares our directed-rounded Theorem 5 thresholds $E_{\mathrm{cert}}(\sigma, d)$ side-by-side with $E_{\mathrm{WX}}(\sigma, d)$ (all lower bounds rounded strictly downward via `ROUND_FLOOR`):

| $d$ | $\lambda_{1,\mathrm{FK}}^{\mathrm{lb}}$ | $\lambda_{2,\mathrm{KS}}^{\mathrm{lb}}$ | $\sigma = 0.50$: Ours ($N_{\mathrm{cl}}^{\mathrm{lb}}$) vs. WX | $\sigma = 0.75$: Ours ($N_{\mathrm{cl}}^{\mathrm{lb}}$) vs. WX | $\sigma = 0.90$: Ours ($N_{\mathrm{cl}}^{\mathrm{lb}}$) vs. WX | $\sigma = 0.99$: Ours ($N_{\mathrm{cl}}^{\mathrm{lb}}$) vs. WX |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $2$ | $18.168$ | $36.336$ | **$39.80$** ($3.16$) vs. $4.58$ | **$51.08$** ($4.06$) vs. $13.06$ | **$62.90$** ($5.00$) vs. $39.24$ | $71.85$ ($5.71$) vs. **$434.65$** |
| $3$ | $25.646$ | $40.711$ | **$44.03$** ($4.93$) vs. $5.45$ | **$50.85$** ($6.12$) vs. $14.77$ | **$56.90$** ($7.24$) vs. $43.28$ | $63.23$ ($8.49$) vs. **$472.99$** |
| $4$ | $32.615$ | $46.124$ | **$49.46$** ($7.74$) vs. $5.91$ | **$55.72$** ($9.83$) vs. $15.50$ | **$61.05$** ($11.80$) vs. $44.71$ | $66.63$ ($14.05$) vs. **$484.49$** |

**Exact comparison and genuine remaining improvements:** Near $\sigma \to 1^-$ (e.g., $\sigma = 0.99$), Wang–Xie's volume-only shift + Young extrapolation scales as $E_{\mathrm{WX}} = \Theta((1-\sigma)^{-1})$ and already yields $E \le 434.65$ ($> 430$), $472.99$ ($> 470$), and $484.49$ ($> 480$) in $d = 2, 3, 4$, strictly surpassing our $\sigma = 0.99$ entries ($71.85, 63.23, 66.63$). Conversely, at **smaller and moderate sublinear exponents** $\sigma \in \{0.50, 0.75, 0.90\}$, Wang–Xie + Young falls below $\lambda_{1,\mathrm{FK}}$ at $\sigma = 0.50, 0.75$ and reaches only $39.24, 43.28, 44.71$ at $\sigma = 0.90$, whereas Theorem 5 (incorporating Faber–Krahn and Krahn–Szegő directly into the low-mode unimodal analysis) yields **genuine $1.3\times$–$8.6\times$ improvements** across all three dimensions $d = 2, 3, 4$, strictly exceeding $\lambda_{2,\mathrm{KS}}$ in every case! $\square$

---

## 8. Exact-Spectrum Validations and Negative / Falsification Controls

Section `[4/4]` of `submission/verify.py` executes three independent validation suites:
1. **Positive exact-spectrum Pillar 1 verification:** On the unit square $(0, 1)^2$ ($\Lambda \in \{50, 200, 1000, 5000\}$), the unit disk $B_1^2$ (exact Bessel zeros $j_{m,k}^2$, $\Lambda \in \{20, 100, 400\}$), and the unit 3D cube $(0, 1)^3$ ($\Lambda \in \{100, 500, 1500\}$), the exact Riesz-1 ratio $R_1(\Lambda)/(L_{1,d}^{\mathrm{cl}} |\Omega| \Lambda^{1+d/2})$ strictly obeys the directional-width upper bound (1.2).
2. **Non-convex stress test (unequal disjoint disks):** For disjoint pairs $B_1^2 \sqcup B_{r_2}^2$ ($r_2 \in \{0.5, 0.85, 0.95\}$, exact Bessel-zero spectra), $\sup_E R_{0.5}(E)/(L_{0.5, 2}^{\mathrm{cl}} |\Omega| E^{3/2}) < 1.0$, consistent with Pólya's conjecture for balls (Filonov–Levitin–Polterovich–Sher 2023).
3. **Negative / falsification controls:**
   - *(10x gap falsification)* Testing $10\,\varepsilon_*(d)$ in every dimension $d \in \{2,\dots,6\}$ strictly violates the Laptev certification inequality ($f_1^D(1 - 10\varepsilon_*(d), d)(1 - \delta_{\min}) > 1$ in every dimension), confirming that the verifier rejects over-claimed exponents.
   - *(Flat-spectrum Landau obstruction)* A flat spectrum $\lambda_1 = \cdots = \lambda_N = \lambda_0$ saturating Berezin's bound at $\gamma = 1$ ($N = L_{1,d}^{\mathrm{cl}} |\Omega| \frac{(1+d/2)^{1+d/2}}{(d/2)^{d/2}} \lambda_0^{d/2}$) strictly violates (1.1) at $\Lambda_* = \frac{\sigma + d/2}{d/2}\lambda_0$ by the exact factor $\sigma^\sigma f_1^D(\sigma, d) > 1$ (e.g., $\approx 1.0209$ at $d = 2, \sigma = 0.9$, while the conservative Laptev factor verified in `verify.py` is $f_1^D(0.9, 2) \approx 1.1224 > 1$). Thus Berezin's inequality at $\gamma = 1$ alone can never imply (1.1) at any $\sigma < 1$ without additional spectral or geometric deficit.
   - *(Perforated-domain obstruction)* Removing $N$ tiny balls of radius $\varepsilon \to 0$ from a fixed domain leaves $|\Omega|$ and $R_1(\Lambda; \Omega)$ unchanged in the limit while $P = \mathcal{H}^{d-1}(\partial\Omega) \to \infty$, proving that any universal negative $-c P \Lambda^{(d+1)/2}$ two-term bound requires a geometric regularity/convexity hypothesis.

---

## 9. Scope, Novelty Relative to Recent Literature, and Open Questions

- **What is genuinely new:** This is a **substantial quantitative partial result** for PC-3115:
  1. **First explicit numerical, outward-rounded interval-certified sublinear exponents $\sigma_*(d) < 1$ in dimensions $d = 3, 4, 5, 6$** ($\sigma_*(3) = 1 - 5.0\times 10^{-11}$, $\sigma_*(4) = 1 - 4.0\times 10^{-12}$, $\sigma_*(5) = 1 - 5.5\times 10^{-13}$, $\sigma_*(6) = 1 - 8.0\times 10^{-14}$), together with explicit Laptev-lifted bounds below $1/2$ for higher-dimensional convex prisms $\Omega_{\mathrm{conv}} \times (0, L) \subset \mathbb{R}^{d+1}$ ($d \in \{3, 4, 5, 6\}$) and arbitrary non-convex Cartesian products $\Omega_{\mathrm{conv}} \times U$ ($d \in \{3, 4, 5, 6\}$). While Frank–Larson (`arXiv:2410.04769`, Remark 1.3(b)) emphasize that their proof of $\gamma_d^D < 1$ uses no compactness argument and is effective in principle, they gave no numerical values; meanwhile Tang–Wang (`arXiv:2610.13139v1`, Theorem 1.2, 9 Oct 2026) proved the stronger strict counting bound ($\sigma = 0$) for all bounded simply connected planar domains (which supersedes our planar convex $d = 2$ exponent and planar-base products, but does not apply in $d \ge 3$).
  2. **Improved explicit quantitative two-term Weyl laws at $\gamma = 1$** for general bounded convex domains with complete unshifted-IMS and direct half-space proofs: remainder exponent **$-1/3$ in $d = 2$** and **$-1/4$ in $d \ge 3$** (improving Frank–Larson's $-1/11$ in `arXiv:1901.09771`), plus the explicit 1D directional-width Berezin deficit (Theorem 1, valid for all finite-width open sets) and explicit dyadic-cube $\gamma = 0$ remainder constants (Theorem 3).
  3. **Universal low-to-moderate energy sharp sublinear thresholds $E_{\mathrm{cert}}(\sigma, d)$ at smaller/moderate $\sigma$** for **all** bounded open sets in $d = 2, 3, 4$ with zero convexity and zero simple-connectivity assumption: while Wang–Xie (`arXiv:2611.01741v2`, 13 Nov 2026, Eqs. (1.7) and (1.10)) + Young extrapolation already supersedes our $\sigma = 0.99$ thresholds ($434.65, 472.99, 484.49$ vs. $71.85, 63.23, 66.63$), Theorem 5 provides genuine $1.3\times$–$8.6\times$ improvements over Wang–Xie + Young at $\sigma \in \{0.50, 0.75, 0.90\}$ in all three dimensions $d = 2, 3, 4$.
- **What remains open:** Proving (1.1) for **all** bounded open sets (arbitrary non-convex / non-simply-connected domains) at *all* energies $\Lambda > 0$ for any $\sigma < 1$, and lowering $\sigma_*(d)$ for general convex domains in $d \ge 3$ down toward $0$ (Pólya's conjecture), remain open.

---

## 10. References

1. **F. A. Berezin** (1972), *Covariant and contravariant symbols of operators*, Math. USSR-Izv. **6**(5), 1117–1151. DOI: `10.1070/IM1972V006N05ABEH001913`.
2. **G. Faber** (1923), *Beweis, daß unter allen homogenen Membranen von gleicher Fläche und gleicher Spannung die kreisförmige den tiefsten Grundton gibt*, Sitzungsber. Bayer. Akad. Wiss. München, Math.-Phys. Kl., 169–172.
3. **N. Filonov, M. Levitin, I. Polterovich, and D. A. Sher** (2023), *Pólya's conjecture for Euclidean balls*, Invent. Math. **234**, 129–169. `arXiv:2203.07696`, DOI: `10.1007/s00222-023-01198-1`.
4. **R. L. Frank and S. Larson** (2020), *Two-term spectral asymptotics for the Dirichlet Laplacian in a Lipschitz domain*, J. Reine Angew. Math. (Crelle's Journal) **766**, 195–228. `arXiv:1901.09771`.
5. **R. L. Frank and S. Larson** (2024/2025), *Semiclassical inequalities for Dirichlet and Neumann Laplacians on convex domains*, Comm. Pure Appl. Math. `arXiv:2410.04769` (see especially Remark 1.3(b)).
6. **L. Geisinger, A. Laptev, and T. Weidl** (2011), *Geometrical versions of improved Berezin–Li–Yau inequalities*, J. Spectr. Theory **1**(1), 87–109. `arXiv:1010.2683`, DOI: `10.4171/JST/4`.
7. **E. Krahn** (1926), *Über Minimaleigenschaften der Kugel in drei und mehr Dimensionen*, Acta Comm. Univ. Tartu (Dorpat) **A9**, 1–44.
8. **A. Laptev** (1997), *Dirichlet and Neumann eigenvalue problems on domains in Euclidean spaces*, J. Funct. Anal. **151**(2), 531–545. DOI: `10.1006/jfan.1997.3155`.
9. **P. Li and S.-T. Yau** (1983), *On the Schrödinger equation and the eigenvalue problem*, Comm. Math. Phys. **88**(3), 309–318. DOI: `10.1007/BF01213210`.
10. **P. Steinhagen** (1922), *Über die größte Kugel in einer konvexen Punktmenge*, Abh. Math. Sem. Univ. Hamburg **1**, 15–26. DOI: `10.1007/BF02940577`.
11. **Q. Tang and Z. Wang** (9 Oct 2026), *Strict Dirichlet Pólya inequality for simply connected planar domains*, `arXiv:2610.13139v1` (Theorem 1.2).
12. **Y. Wang and H. Xie** (13 Nov 2026), *Improved Berezin–Li–Yau Bounds for Dirichlet Eigenvalues via Fourier Coupling and Frequency Concentration*, `arXiv:2611.01741v2` (Equations (1.7) and (1.10)).
