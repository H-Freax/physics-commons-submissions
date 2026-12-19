# Sharp Semiclassical Bounds for Sublinear Dirichlet Riesz Means (PC-3115)

## 1. Executive Summary and Main Results

Let $\Omega \subset \mathbb{R}^d$ ($d \ge 2$) be a bounded open set, and let $0 < \lambda_1(\Omega) \le \lambda_2(\Omega) \le \cdots \to \infty$ denote the eigenvalues of the Dirichlet Laplacian $-\Delta_\Omega^D$ counted with multiplicity. For $\sigma \ge 0$ and $\Lambda > 0$, the **Riesz mean** of order $\sigma$ is
$$R_\sigma(\Lambda; \Omega) := \operatorname{Tr}(-\Delta_\Omega^D - \Lambda)_-^\sigma = \sum_{k \ge 1} (\Lambda - \lambda_k(\Omega))_+^\sigma,$$
with $R_0(\Lambda; \Omega) = N^D(\Lambda; \Omega) = \#\{k \ge 1 : \lambda_k(\Omega) < \Lambda\}$. Its leading semiclassical (Weyl) approximation is $L_{\sigma, d}^{\mathrm{cl}} |\Omega| \Lambda^{\sigma + d/2}$, where
$$L_{\sigma, d}^{\mathrm{cl}} := \frac{\Gamma(\sigma + 1)}{(4\pi)^{d/2}\,\Gamma(\sigma + 1 + d/2)}, \qquad \omega_d := \frac{\pi^{d/2}}{\Gamma(d/2 + 1)}, \qquad L_{0,d}^{\mathrm{cl}} = \frac{\omega_d}{(2\pi)^d}.$$

**Problem PC-3115** asks for which sublinear exponents $\sigma \in (0, 1)$ the sharp semiclassical upper bound
$$R_\sigma(\Lambda; \Omega) \le L_{\sigma, d}^{\mathrm{cl}} |\Omega| \Lambda^{\sigma + d/2} \qquad \text{for all } \Lambda > 0 \tag{1.1}$$
holds. At $\sigma \ge 1$, (1.1) holds for every bounded open set by the classical Berezin–Li–Yau theorem (Berezin 1972; Li–Yau 1983). At $\sigma = 0$, (1.1) is Pólya's conjecture (1954), proved for tiling domains (Pólya 1961) and Euclidean balls and sectors (Filonov–Levitin–Polterovich–Sher 2023), yet still open in general. Recently, Frank and Larson (2024, `arXiv:2410.04769`) proved an **existential** sublinear breakthrough for bounded convex domains: for every $d \ge 2$, there exists a non-explicit threshold $\gamma_d < 1$ such that (1.1) holds for all $\sigma \in [\gamma_d, 1]$ and all bounded convex domains $\Omega \subset \mathbb{R}^d$.

In this work, we establish **two complementary quantitative advances**, with every analytical constant and inequality certified via outward-rounded 40-digit interval arithmetic (`mpmath.iv`) in the standalone verifier `submission/verify.py`:

1. **Prong 1 — First Explicit Certified Sublinear Exponents $\sigma_*(d) < 1$ for All Bounded Convex Domains ($d = 2, 3, 4, 5, 6$), Improved Quantitative Two-Term Weyl Laws, and Product/Prism Corollaries.**
   We construct four completely explicit analytical pillars that eliminate all non-constructive compactness/existential steps and improve the quantitative two-term Weyl remainder exponent at $\gamma = 1$ for general bounded convex domains from Frank–Larson's $-1/11$ (`arXiv:1901.09771`) to **$-1/3$ in $d = 2$** ($3.67\times$ exponent gain) and **$-1/4$ in $d \ge 3$** ($2.75\times$ exponent gain).

2. **Prong 2 — Universal Low-to-Moderate Energy Sharp Sublinear Thresholds for All Bounded Open Sets (Zero Convexity Assumption).**
   Without any convexity, smoothness, or connectedness hypothesis, we prove and certify explicit dimensionless energy thresholds $E_{\mathrm{cert}}(\sigma, d)$ up to which (1.1) holds for **every** bounded open set $\Omega \subset \mathbb{R}^d$ ($d = 2, 3, 4$) using only the Faber–Krahn, Krahn–Szegő, and Berezin–Li–Yau inequalities.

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
with $E_{\mathrm{two}}(x) := \max(E_{\mathrm{up}}(x), E_{\mathrm{lo}}(x)) \le C_{\mathrm{two}}(d)\, x^{-\beta(d)}$ for all $x \ge X_0(d)$, where $\beta(2) = 1/3$ ($C_{\mathrm{two}}(2) \le 18.54$ for $x \ge 8 \times 10^4$) and $\beta(d) = 1/4$ for $d \in \{3, 4, 5, 6\}$ ($C_{\mathrm{two}}(d) \le 32.54, 43.27, 60.31, 85.51$ respectively).

**Theorem 3 (Pillar 3 — Explicit Dyadic-Cube One-Term Weyl Bound at $\gamma = 0$).**
For every bounded convex domain $\Omega \subset \mathbb{R}^d$ ($d \ge 2$) and every $\mu > 0$ (with $x = r\sqrt{\mu}$), the counting-function discrepancy
$$f^{(0)}(\mu; \Omega) := L_{0,d}^{\mathrm{cl}} |\Omega| \mu^{d/2} - \frac{1}{4} L_{0,d-1}^{\mathrm{cl}} P \mu^{(d-1)/2} - N^D(\mu; \Omega)$$
satisfies the explicit universal bound
$$|f^{(0)}(\mu; \Omega)| \le \bigl(a_0(d) + b_0(d)\ln_+(r\sqrt{\mu})\bigr)\, P \mu^{(d-1)/2}, \tag{1.4}$$
with certified pairs $(a_0, b_0)$ given in Table 1 (e.g., $(6.757, 2.598)$ in $d = 2$ and $(5.428, 1.193)$ in $d = 3$).

**Theorem 4 (Pillar 4 — Certified Explicit Sublinear Exponents for All Bounded Convex Domains, Prisms, and Non-Convex Products).**
1. *(Convex domains)* For every $d \in \{2, 3, 4, 5, 6\}$, every bounded convex domain $\Omega \subset \mathbb{R}^d$, every $\Lambda > 0$, and every $\sigma \ge \sigma_*(d) = 1 - \varepsilon_*(d)$, the sharp semiclassical inequality (1.1) holds, where:

| Dimension $d$ | Two-term exponent $-\beta(d)$ | Certified $\varepsilon_*(d)$ | Certified $\sigma_*(d) = 1 - \varepsilon_*(d)$ | Split $X_{\mathrm{split}}$ | High-energy $X_0$ | Prism exponent $\sigma_*^{\mathrm{prism}}(d+1)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $2$ | $-1/3$ | $3.0 \times 10^{-8}$ | $1 - 3.0 \times 10^{-8}$ | $2 \times 10^3$ | $8 \times 10^4$ | $1/2 - 3.0 \times 10^{-8}$ (in $\mathbb{R}^3$) |
| $3$ | $-1/4$ | $1.3 \times 10^{-10}$ | $1 - 1.3 \times 10^{-10}$ | $2.85 \times 10^4$ | $3 \times 10^7$ | $1/2 - 1.3 \times 10^{-10}$ (in $\mathbb{R}^4$) |
| $4$ | $-1/4$ | $3.2 \times 10^{-11}$ | $1 - 3.2 \times 10^{-11}$ | $5.35 \times 10^4$ | $9 \times 10^7$ | $1/2 - 3.2 \times 10^{-11}$ (in $\mathbb{R}^5$) |
| $5$ | $-1/4$ | $7.0 \times 10^{-12}$ | $1 - 7.0 \times 10^{-12}$ | $1.12 \times 10^5$ | $3.2 \times 10^8$ | $1/2 - 7.0 \times 10^{-12}$ (in $\mathbb{R}^6$) |
| $6$ | $-1/4$ | $1.7 \times 10^{-12}$ | $1 - 1.7 \times 10^{-12}$ | $2.15 \times 10^5$ | $1.2 \times 10^9$ | $1/2 - 1.7 \times 10^{-12}$ (in $\mathbb{R}^7$) |

2. *(Convex prisms — Laptev lifting)* For every bounded convex domain $\Omega_{\mathrm{conv}} \subset \mathbb{R}^d$ ($d \in \{2,\dots,6\}$) and every $L > 0$, the convex prism $\Omega_{\mathrm{conv}} \times (0, L) \subset \mathbb{R}^{d+1}$ obeys (1.1) for all $\sigma \ge \frac{1}{2} - \varepsilon_*(d) < \frac{1}{2}$.
3. *(Arbitrary non-convex Cartesian products)* For every bounded convex domain $\Omega_{\mathrm{conv}} \subset \mathbb{R}^d$ ($d \in \{2,\dots,6\}$) and **every** bounded open set $U \subset \mathbb{R}^m$ ($m \ge 1$, with zero convexity, smoothness, or connectedness assumption on $U$), the product domain $\Omega_{\mathrm{conv}} \times U \subset \mathbb{R}^{d+m}$ obeys (1.1) for all $\sigma \ge \sigma_*(d)$.

**Theorem 5 (Prong 2 — Universal Low-to-Moderate Energy Thresholds for All Bounded Open Sets).**
For every bounded open set $\Omega \subset \mathbb{R}^d$ ($d \in \{2, 3, 4\}$) with **no** convexity assumption, (1.1) holds for all $\Lambda > 0$ satisfying $E := \Lambda |\Omega|^{2/d} \le E_{\mathrm{cert}}(\sigma, d)$ at the certified thresholds in Table 2 (Section 6), reaching e.g. $E \le 71.85$ in $d = 2$ ($N_{\mathrm{cl}} \approx 5.72$), $E \le 63.23$ in $d = 3$ ($N_{\mathrm{cl}} \approx 8.49$), and $E \le 66.63$ in $d = 4$ ($N_{\mathrm{cl}} \approx 14.06$) at $\sigma = 0.99$.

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

### Step 4.2: Two-Scale IMS Partition of Unity

Given a ball localization radius $\rho > 0$ and boundary-layer width $b = c_b \rho$ (with $2b < r$), define the normal partition of unity $\chi_b, \eta_b$ as functions of $t = \operatorname{dist}(x, \partial\Omega)$:
$$\chi_b(t) := \begin{cases} \sin\bigl(\frac{\pi t}{2b}\bigr), & 0 \le t \le b, \\ 1, & t \ge b, \end{cases} \qquad \eta_b(t) := \begin{cases} \cos\bigl(\frac{\pi t}{2b}\bigr), & 0 \le t \le b, \\ 0, & t \ge b, \end{cases}$$
so $\chi_b^2 + \eta_b^2 = 1$, $|\nabla \chi_b|^2 + |\nabla \eta_b|^2 = \frac{\pi^2}{4b^2}\mathbf{1}_{\{d(x,\partial\Omega)\le b\}}$ a.e., and $\int_0^b \eta_b(t)^2\,dt = \frac{b}{2}$. Further decompose the boundary-layer operator using the continuous family of ball cutoffs $\phi_\rho(\cdot - u)$ ($u \in \mathbb{R}^d$, $\int_{\mathbb{R}^d} \phi_\rho(x - u)^2\,du = 1$, $\int_{\mathbb{R}^d} |\nabla_x \phi_\rho(x - u)|^2\,du = j^2/\rho^2$). Set
$$M_1 := \frac{\pi^2}{4 b^2}, \qquad M_2 := M_1 + \frac{j^2}{\rho^2}, \qquad h^2 M_1 = \frac{\pi^2}{4}\left(\frac{h}{b}\right)^2, \qquad h^2 M_2 = h^2 M_1 + j^2\left(\frac{h}{\rho}\right)^2.$$

1. **IMS error in the upper bound on $R_1(\Lambda; \Omega)$:**
   By the IMS localization formula and Berezin's inequality on the interior component $\chi_b$, shifting the kinetic operator by $-M_1 \mathbf{1}_{\{t \le b\}}$ in the bulk (collar volume $\le b P$) and by $-M_2$ on the boundary layer ($\int_\Omega \eta_b^2 \le \frac{b}{2}P$) increases the bulk Weyl integral by at most
   $$\operatorname{IMS}_{\mathrm{up}} \cdot P \Lambda^{(d+1)/2}, \qquad \operatorname{IMS}_{\mathrm{up}} := L_{1,d}^{\mathrm{cl}}\,\frac{(1 + h^2 M_1)^{1+d/2} - 1}{h/b} + L_{1,d}^{\mathrm{cl}}\,\frac{(1 + h^2 M_2)^{1+d/2} - 1}{2(h/b)}. \tag{4.5}$$
   (For $d = 2$, $L_{1,2}^{\mathrm{cl}}((1+u)^2 - 1) = L_{0,2}^{\mathrm{cl}}(u + u^2/2)$ since $2 L_{1,2}^{\mathrm{cl}} = L_{0,2}^{\mathrm{cl}}$.)
   Moreover, shifting the half-space energy in the boundary layer from $\Lambda$ to $\Lambda + M_2$ multiplies the half-space boundary kernel integral by the factor $\mathrm{shift} := (1 + h^2 M_2)^{(d+1)/2} \ge 1$.

2. **IMS error in the lower bound on $R_1(\Lambda; \Omega)$:**
   By the variational principle (min-max / Peierls–Bogoliubov for $-\Delta_\Omega^D$) applied to the localized test operators, subtracting the gradient energy $\int_0^b (|\chi_b'|^2 + |\eta_b'|^2)\,dt = \frac{\pi^2}{4b}$ and $\frac{j^2}{\rho^2}\int_0^b \eta_b^2\,dt = \frac{j^2 b}{2\rho^2}$ per unit perimeter, and using convexity of $\Lambda \mapsto L_{1,d}^{\mathrm{cl}} \Lambda^{1+d/2}$ (with derivative $L_{0,d}^{\mathrm{cl}} \Lambda^{d/2}$), lowers the trace by at most
   $$\operatorname{IMS}_{\mathrm{lo}} \cdot P \Lambda^{(d+1)/2}, \qquad \operatorname{IMS}_{\mathrm{lo}} := L_{0,d}^{\mathrm{cl}}\left(\frac{\pi^2}{4 c_b} + \frac{j^2 c_b}{2}\right)\frac{h}{\rho}. \tag{4.6}$$

### Step 4.3: Direct Half-Space Turning-Angle Analysis in $d = 2$ (Exponent $-1/3$)

Fix dimensionless parameters $c_b \ge 1$, $c_\rho > 0$, $\alpha_0 \in (0, \pi/2)$ (in `verify.py`: $\alpha_0 = 0.45$, with $(c_b, c_\rho) = (1.30, 1.40)$ for the upper bound and $(1.00, 1.05)$ for the lower bound), and scale
$$\frac{\rho}{r} = c_\rho\, s^{2/3}, \qquad \frac{b}{r} = c_b \frac{\rho}{r}, \qquad \frac{D_0}{r} = (c_b + 2)\frac{\rho}{r} < 1, \qquad \tan\alpha_0 < \frac{c_b}{2}.$$
Parameterize $\partial\Omega$ by arc length $s_{\mathrm{arc}} \in [0, P)$ with non-decreasing turning angle $\theta(s_{\mathrm{arc}})$ of total variation $2\pi$. Let $\ell := \rho / \cos\alpha_0$. A boundary point $p = \gamma(s_{\mathrm{arc}})$ is **good** ($p \in \Gamma_{\mathrm{good}}$) if:
- (i) its inward normal segment of length $D_0 = b + 2\rho$ does not meet the medial axis of $\Omega$; and
- (ii) the turning angle over $[s_{\mathrm{arc}} - \ell, s_{\mathrm{arc}} + \ell]$ satisfies $\Delta\theta(s_{\mathrm{arc}}) := \theta(s_{\mathrm{arc}} + \ell) - \theta(s_{\mathrm{arc}} - \ell) \le \alpha_0$.

By Lemma 2.1(1), failure of (i) has arc-length measure at most $P - P(\Omega_{D_0}) \le \frac{D_0}{r} P$. By Fubini's theorem, $\int_0^P \Delta\theta(s_{\mathrm{arc}})\,ds_{\mathrm{arc}} = 2\ell \cdot 2\pi = 4\pi \ell$, and since $P \ge 2\pi r$, Chebyshev's inequality bounds the measure where (ii) fails by $\frac{4\pi\ell}{\alpha_0} \le \frac{2\rho}{\alpha_0 r \cos\alpha_0} P$. Hence the lost perimeter fraction is at most
$$\mathrm{lost\_perim} := \frac{D_0}{r} + \frac{2(\rho/r)}{\alpha_0 \cos\alpha_0}. \tag{4.7}$$

At every $p = \gamma(s_{\mathrm{arc}}) \in \Gamma_{\mathrm{good}}$, convexity guarantees that $\Omega \subset H_p^+$ (the supporting half-space at $p$) while inside $B_\rho(u)$ (for any $u$ projecting to $p$ at distance $t \le b$), the boundary $\partial\Omega$ deviates from $\partial H_p^+$ by at most
$$\Delta_0(s_{\mathrm{arc}}) \le \rho \tan(\Delta\theta(s_{\mathrm{arc}})) \le \rho\, c_{\tan}\, \Delta\theta(s_{\mathrm{arc}}), \qquad c_{\tan} := \frac{\tan\alpha_0}{\alpha_0},$$
and since $\tan\alpha_0 < c_b/2$, $\Delta_0(s_{\mathrm{arc}}) \le \rho\tan\alpha_0 < b/2$, so the shifted inner half-space $H_p^{+, \Delta_0} := \{x : (x - p)\cdot\nu_p > \Delta_0(s_{\mathrm{arc}})\}$ satisfies $H_p^{+, \Delta_0} \cap B_\rho(u) \subset \Omega \cap B_\rho(u) \subset H_p^+ \cap B_\rho(u)$. Integrating $\Delta_0$ over $\Gamma_{\mathrm{good}}$ gives the exact average height-to-wavelength ratio
$$\frac{1}{h P}\int_{\Gamma_{\mathrm{good}}} \Delta_0(s_{\mathrm{arc}})\,ds_{\mathrm{arc}} \le \frac{\rho c_{\tan} \cdot 4\pi \ell}{h P} \le \frac{2 c_{\tan}}{\cos\alpha_0}\,\frac{(\rho/r)^2}{s} =: \Delta_h \sim s^{1/3}. \tag{4.8}$$

Comparing $\Omega \cap B_\rho(u)$ directly with $H_p^+$ (upper bound) and $H_p^{+, \Delta_0}$ (lower bound) via Dirichlet monotonicity yields the remaining error terms (normalized per unit $P \Lambda^{3/2}$):
- **Boundary-height bulk strip (`f_drop`):** $f_{\mathrm{drop,up}} := (1 + h^2 M_2)^2 L_{1,2}^{\mathrm{cl}} \Delta_h$ and $f_{\mathrm{drop,lo}} := L_{1,2}^{\mathrm{cl}} \Delta_h$.
- **Kernel truncation tail and $\eta_b^2$ cutoff error:** Using (4.3), truncating $\frac{1}{2}\int_0^\infty \Phi_2(t)\,dt$ at $T_b = 2b/h$ incurs at most $c_{\mathrm{tail}}(h/b)^{3/2}$ with $c_{\mathrm{tail}} := \frac{C_{J,2}}{6\sqrt{2}\pi}$, and replacing $\eta_b(t)^2 = \cos^2(\frac{\pi t}{2b})$ by $1$ (using $\sin^2(\frac{\pi t}{2b}) \le \frac{\pi^2 t^2}{4b^2}$) incurs at most $c_{\mathrm{cut}}(h/b)^{3/2}$ with $c_{\mathrm{cut}} := \frac{C_{J,2}\pi\sqrt{2}}{16}$. Thus
  $$\mathrm{tail}_{\mathrm{up}} = (2 c_{\mathrm{tail}} + c_{\mathrm{cut}})\left(\frac{h}{b}\right)^{3/2}, \qquad \mathrm{tail}_{\mathrm{lo}} = 2 c_{\mathrm{tail}}\left(\frac{h}{b_{\mathrm{eff}}}\right)^{3/2} + 2 c_{\mathrm{cut}}\left(\frac{h}{b}\right)^{3/2} + \frac{\pi^2}{4 c_b^2}\tan\alpha_0\, I_0(2)\,\frac{h}{\rho}\,\Delta_h,$$
  where $b_{\mathrm{eff}} := (c_b - \tan\alpha_0)\rho$ is the effective shifted cutoff width.
- **Tubular Jacobian / curvature term:** In normal coordinates $(s_{\mathrm{arc}}, t)$ on the good collar, the Jacobian is $J(s_{\mathrm{arc}}, t) = 1 - \kappa(s_{\mathrm{arc}}) t \le 1$, and $\int_{\partial\Omega} \kappa\,ds_{\mathrm{arc}} = 2\pi \le P/r$, giving
  $$\mathrm{curv}_{\mathrm{up}} = \frac{s}{4} I_1(2), \qquad \mathrm{curv}_{\mathrm{lo}} = \frac{s}{4} I_1(2) + \frac{I_0(2)}{2}\frac{\rho}{r}\tan\alpha_0.$$
- **Bad boundary region (lower bound only):** The bad collar covers boundary measure at most $\mathrm{bad\_fac}\cdot P$, where $\mathrm{bad\_fac} := (c_b + 2)\bigl(\mathrm{lost\_perim} + \frac{b}{2r}\bigr) + \frac{\rho}{2r}$. Applying the layer-cake decomposition (Lemma 4.2) with optimal boundary-collar trial width $\delta = h\sqrt{2 L_{0,2}^{\mathrm{cl}}/L_{1,2}^{\mathrm{cl}}}$ (giving surface loss $2\sqrt{2 L_{0,2}^{\mathrm{cl}} L_{1,2}^{\mathrm{cl}}}$ per unit boundary area) plus the local IMS gradient shift over the bad collar yields
  $$\mathrm{bad}_{\mathrm{lo}} := K_{\mathrm{surf}}(2)\cdot 2\sqrt{2 L_{0,2}^{\mathrm{cl}} L_{1,2}^{\mathrm{cl}}}\,\mathrm{bad\_fac} + L_{0,2}^{\mathrm{cl}}\left(\frac{\pi^2}{4 c_b^2} + j^2\right)\frac{h}{\rho}\,\mathrm{bad\_fac}.$$

Dropping the helpful factor $\mathrm{shift} = (1 + h^2 M_2)^{3/2} \ge 1$ on the main negative boundary term gives the strictly conservative total relative errors:
$$E_{\mathrm{up}}(x) := \mathrm{lost\_perim} + \frac{\mathrm{shift}\,(\mathrm{tail}_{\mathrm{up}} + \mathrm{curv}_{\mathrm{up}}) + \operatorname{IMS}_{\mathrm{up}} + f_{\mathrm{drop,up}}}{T_2}, \qquad E_{\mathrm{lo}}(x) := \frac{\operatorname{IMS}_{\mathrm{lo}} + f_{\mathrm{drop,lo}} + \mathrm{tail}_{\mathrm{lo}} + \mathrm{curv}_{\mathrm{lo}} + \mathrm{bad}_{\mathrm{lo}}}{T_2}. \tag{4.9}$$
Every term in $E_{\mathrm{up}}(x)$ and $E_{\mathrm{lo}}(x)$ is a positive linear combination of powers $x^{-\alpha}$ with $\alpha \in [1/3, 2]$, so **$x^{1/3} E_{\mathrm{two}}(x)$ is strictly decreasing** and **$x^3 E_{\mathrm{two}}(x)$ is strictly increasing** on $[Y_{\mathrm{triv}}, \infty)$.

### Step 4.4: Direct Inscribed-Ball Half-Space Analysis in $d \ge 3$ (Exponent $-1/4$)

In $d \ge 3$, fix parameters $c_b, c_\rho, c_R > 0$ and scale
$$\frac{R}{r} = c_R\, s^{1/4} < 1, \qquad \frac{\rho}{r} = c_\rho\, s^{3/4}, \qquad \frac{b}{r} = c_b \frac{\rho}{r}, \qquad (c_b + 2)\frac{\rho}{r} < \frac{R}{r}.$$
Form the $R$-rolling inner envelope $\Omega^{(R)} := \Omega_R + \overline{B_R(0)} \subset \Omega$, and define $\Gamma_{\mathrm{good}} := \partial\Omega \cap \partial\Omega^{(R)}$. Every point $p \in \Gamma_{\mathrm{good}}$ admits an inscribed ball $B_R \subset \Omega$ tangent to $\partial\Omega$ at $p$.
- By Lemma 2.1(1), $\mathcal{H}^{d-1}(\Gamma_{\mathrm{good}}) \ge \mathcal{H}^{d-1}(\partial\Omega_R) \ge (1 - R/r)^{d-1} P$, so $\mathrm{lost\_perim} := 1 - (1 - R/r)^{d-1}$.
- Since all principal curvatures on $\Gamma_{\mathrm{good}}$ satisfy $0 \le \kappa_i \le 1/R$, the tubular Jacobian satisfies $J_{\min} := \bigl(1 - \frac{b+\rho}{R}\bigr)^{d-1} \le J(p, t) \le 1$ inward and $\le J_{\max} := \bigl(1 + \frac{\rho}{R}\bigr)^{d-1}$ outward.
- Inside $B_\rho$, the inscribed ball $B_R$ deviates from the tangent hyperplane $T_p$ by at most the spherical-cap sagitta $\Delta := R - \sqrt{R^2 - \rho^2} < b/2$, so $\Delta_h := \Delta / h \sim \frac{\rho^2}{2 R h} \sim s^{1/4}$.
- Using $|\Phi_d(t)| \le C_\phi(d) t^{-(d/2+1)}$ beyond $T_b = 2b/h > 2$ gives $\mathrm{tail}_b := \frac{C_\phi(d)}{d} T_b^{-d/2}$ and cutoff integral $\mathrm{cut}_b := \frac{\pi^2}{32}(h/b)^2 I_2(T_b)$, where $I_2(T_b) = 2 C_\phi(3)\sqrt{T_b}$ ($d=3$), $\frac{L_{1,4}^{\mathrm{cl}}}{3} + C_\phi(4)\ln T_b$ ($d=4$), and $\frac{L_{1,d}^{\mathrm{cl}}}{3} + \frac{C_\phi(d)}{d/2 - 2}$ ($d \ge 5$).
- The bad boundary collar factor is $\mathrm{bad\_fac} := (c_b + 2)\,\mathrm{lost\_perim} + \bigl((1 + \rho/r)^{d-1} - 1\bigr)$, giving the exact layer-cake bound $\mathrm{bad}_{\mathrm{lo}} := K_{\mathrm{surf}}(d)\cdot 2\sqrt{2 L_{0,d}^{\mathrm{cl}} L_{1,d}^{\mathrm{cl}}}\,\mathrm{bad\_fac} + L_{0,d}^{\mathrm{cl}}\bigl(\frac{\pi^2}{4 c_b^2} + j^2\bigr)\frac{h}{\rho}\,\mathrm{bad\_fac}$.

Combining all terms (again dropping $\mathrm{shift} = (1 + h^2 M_2)^{(d+1)/2} \ge 1$ on the main term $J_{\min}(1 - \mathrm{lost\_perim})$) produces
$$E_{\mathrm{up}}(x) := \bigl(1 - J_{\min}(1 - \mathrm{lost\_perim})\bigr) + \frac{\mathrm{shift}\,\mathrm{tail}_{\mathrm{up}} + \operatorname{IMS}_{\mathrm{up}} + f_{\mathrm{drop,up}}}{T_d}, \qquad E_{\mathrm{lo}}(x) := (J_{\max} - 1) + \frac{\operatorname{IMS}_{\mathrm{lo}} + f_{\mathrm{drop,lo}} + \mathrm{tail}_{\mathrm{lo}} + \mathrm{bad}_{\mathrm{lo}}}{T_d}. \tag{4.10}$$
Every term in (4.10) is a positive sum of powers $x^{-\alpha}$ with $\alpha \in [1/4, 3/2]$ (up to $\ln x$ in $d = 4$, which still satisfies $\frac{d}{dx}(x^{1/4} E_{\mathrm{two}}) < 0$ and $\frac{d}{dx}(x^{d+1} E_{\mathrm{two}}) > 0$ on $[Y_{\mathrm{triv}}, \infty)$), completing Theorem 2. $\square$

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
where $M_j(\Lambda) := \sup_{\mu \in [0, \Lambda]} |f^{(j)}(\mu)|$ ($j = 0, 1$). Optimizing at $\delta := \frac{2(1-\sigma) M_1(\Lambda)}{M_0(\Lambda)}$ (which satisfies $\delta \ll \Lambda$ for $x \ge X_0$ since $1 - \sigma \le 3 \times 10^{-8}$) produces the explicit **Riesz log-convexity inequality**
$$|f^{(\sigma)}(\Lambda)| \le 2^\sigma (1-\sigma)^{-(1-\sigma)} M_0(\Lambda)^{1-\sigma} M_1(\Lambda)^\sigma. \tag{6.1}$$

We evaluate the suprema $M_0(\Lambda)$ and $M_1(\Lambda)$ for all $x = r\sqrt{\Lambda} \ge X_0$:
1. By Theorem 3, $|f^{(0)}(\mu)| \le A_0(r\sqrt{\mu}) P \mu^{(d-1)/2}$ where $A_0(y) := a_0(d) + b_0(d)\ln_+ y$ is increasing in $y$; hence $M_0(\Lambda) \le A_0(x) P \Lambda^{(d-1)/2}$.
2. Writing $y := r\sqrt{\mu} \in [0, x]$, $|f^{(1)}(\mu)| \le T_d P r^{-(d+1)} y^{d+1} E_{\mathrm{bound}}(y)$.
   - For $y \in [Y_{\mathrm{triv}}, x]$, Theorem 2 gives $E_{\mathrm{bound}}(y) \le E_{\mathrm{two}}(y)$, and $y^{d+1} E_{\mathrm{two}}(y)$ is strictly increasing in $y$, attaining its maximum at $y = x$.
   - For $y \in [0, Y_{\mathrm{triv}}]$, Berezin–Li–Yau ($0 \le R_1(\mu) \le L_{1,d}^{\mathrm{cl}} |\Omega| \mu^{1+d/2}$) and $|\Omega| \le r P$ give $E_{\mathrm{bound}}(y) \le \max\bigl(1,\, (L_{1,d}^{\mathrm{cl}}/T_d) y\bigr)$. In `verify.py` (`certify_dimension`), we certify that at $X_0$,
     $$\left(\frac{Y_{\mathrm{triv}}}{X_0}\right)^{d+1} \max\!\left(1,\, \frac{L_{1,d}^{\mathrm{cl}}}{T_d} Y_{\mathrm{triv}}\right) < 10^{-3} E_{\mathrm{two}}(X_0),$$
     and since $d + 1 > \beta(d)$ this ratio strictly decreases for $x \ge X_0$. Hence $M_1(\Lambda) \le T_d E_{\mathrm{two}}(x) P \Lambda^{(d+1)/2}$ for all $x \ge X_0$.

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
Using the strictly conservative upper bound $f_1^D(\sigma, d)(1 - \delta_{\min}) < 1$ (dropping $\sigma^\sigma < 1$), it suffices to certify a uniform relative deficit $\delta_{\min} > 0$ on $(\pi/2, X_1]$. We split $(\pi/2, X_1]$ at $X_{\mathrm{split}}$:
1. **On $(\pi/2, X_{\mathrm{split}}]$ (Pillar 1):** By Theorem 1, $\delta_1(d; x')$ is strictly decreasing on $(\pi/2, X_{\mathrm{split}}]$, so the relative deficit is at least $\delta_1(d; X_{\mathrm{split}})$.
2. **On $[X_{\mathrm{split}}, X_1]$ (Pillar 2):** Using Theorem 2 and $|\Omega| \le r P$ (Lemma 2.1(1)), the relative deficit below $L_{1,d}^{\mathrm{cl}} |\Omega| (\Lambda')^{1+d/2}$ is at least
   $$\frac{T_d P (\Lambda')^{(d+1)/2}\bigl(1 - E_{\mathrm{up}}(x')\bigr)}{L_{1,d}^{\mathrm{cl}} |\Omega| (\Lambda')^{1+d/2}} \ge \frac{T_d}{L_{1,d}^{\mathrm{cl}}} \cdot \frac{1 - C_{\mathrm{up}}(x')^{-\beta(d)}}{x'} =: \delta_2(x'),$$
   where $C_{\mathrm{up}} := E_{\mathrm{up}}(X_{\mathrm{split}}) X_{\mathrm{split}}^{\beta(d)}$ (since $E_{\mathrm{up}}(x') (x')^{\beta(d)}$ is strictly decreasing). Because $g(y) := (1 - C_{\mathrm{up}} y^{-\beta})/y$ is strictly unimodal (has a unique maximum on $(C_{\mathrm{up}}^{1/\beta}, \infty)$), its minimum on $[X_{\mathrm{split}}, X_1]$ is attained at an endpoint: $\min_{[X_{\mathrm{split}}, X_1]} \delta_2 = \min(\delta_2(X_{\mathrm{split}}), \delta_2(X_1))$.

Setting $\delta_{\min} := \min\bigl(\delta_1(d; X_{\mathrm{split}}),\, \delta_2(X_{\mathrm{split}}),\, \delta_2(X_1)\bigr)$ and certifying $f_1^D(\sigma_*(d), d)(1 - \delta_{\min}) < 1$ closes the entire interval $(\pi/2, X_0)$ and completes Theorem 4(1).

### Table 1: Complete Outward-Rounded Certified Constants (`submission/verify.py`)

| $d$ | $j_{d/2-1, 1}$ | $K_{\mathrm{surf}}^{\mathrm{ub}}$ | $I_0^{\mathrm{ub}}$ | $I_1^{\mathrm{ub}}$ | $A_0(x) = a_0 + b_0\ln_+ x$ | $E_{\mathrm{up}}(X_{\mathrm{split}})$ | $E_{\mathrm{two}}(X_0)$ | $C_{\mathrm{two}}(X_0)$ | $\mathcal{R}(X_0) < 1$ | $\delta_{\min}^{\mathrm{lb}}$ | $1 - f_1^D(1-\delta_{\min})$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $2$ | $2.404826$ | $3.5683$ | $0.14131$ | $0.46159$ | $6.757 + 2.598\ln_+ x$ | $\le 0.9878$ | $\le 0.4302$ | $18.54$ | $0.8604$ | $3.704 \times 10^{-8}$ | $\ge 1.243 \times 10^{-9}$ |
| $3$ | $3.141593$ | $5.0175$ | $0.02696$ | $0.06638$ | $5.428 + 1.193\ln_+ x$ | $\le 0.9802$ | $\le 0.4396$ | $32.54$ | $0.8792$ | $1.710 \times 10^{-10}$ | $\ge 1.032 \times 10^{-11}$ |
| $4$ | $3.831706$ | $6.4249$ | $0.00513$ | $0.01141$ | $3.721 + 0.390\ln_+ x$ | $\le 0.9803$ | $\le 0.4443$ | $43.27$ | $0.8886$ | $4.193 \times 10^{-11}$ | $\ge 1.436 \times 10^{-12}$ |
| $5$ | $4.493409$ | $7.8214$ | $0.00104$ | $0.00212$ | $2.368 + 0.102\ln_+ x$ | $\le 0.9717$ | $\le 0.4509$ | $60.31$ | $0.9018$ | $9.301 \times 10^{-12}$ | $\ge 2.939 \times 10^{-13}$ |
| $6$ | $5.135622$ | $9.2232$ | $0.00024$ | $0.00044$ | $1.485 + 0.023\ln_+ x$ | $\le 0.9735$ | $\le 0.4594$ | $85.51$ | $0.9188$ | $2.355 \times 10^{-12}$ | $\ge 1.396 \times 10^{-13}$ |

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

### Table 2: Certified Universal Low-to-Moderate Energy Thresholds for All Bounded Open Sets

| $d$ | $\lambda_{1,\mathrm{FK}}^{\mathrm{lb}}$ | $\lambda_{2,\mathrm{KS}}^{\mathrm{lb}}$ | $\sigma = 0.50$ ($N_{\mathrm{cl}}$) | $\sigma = 0.75$ ($N_{\mathrm{cl}}$) | $\sigma = 0.90$ ($N_{\mathrm{cl}}$) | $\sigma = 0.99$ ($N_{\mathrm{cl}}$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $2$ | $18.168$ | $36.337$ | $E \le 39.80$ ($3.17$) | $E \le 51.08$ ($4.06$) | $E \le 62.90$ ($5.01$) | $E \le 71.85$ ($5.72$) |
| $3$ | $25.646$ | $40.711$ | $E \le 44.03$ ($4.93$) | $E \le 50.85$ ($6.12$) | $E \le 56.90$ ($7.25$) | $E \le 63.23$ ($8.49$) |
| $4$ | $32.615$ | $46.125$ | $E \le 49.46$ ($7.75$) | $E \le 55.72$ ($9.83$) | $E \le 61.05$ ($11.80$) | $E \le 66.63$ ($14.06$) |

All certified thresholds strictly exceed $\lambda_{2,\mathrm{KS}}$ (up to $1.98\,\lambda_{2,\mathrm{KS}}$ in $d = 2$ at $\sigma = 0.99$) with certified $\max_{E \le E_{\mathrm{cert}}} R_\sigma(E) / (L_{\sigma,d}^{\mathrm{cl}} E^{\sigma+d/2}) < 1$. $\square$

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

## 9. Scope, Limitations, and Open Questions

- **What is proved:** This is a **substantial partial result** for PC-3115. We establish the first explicit, outward-rounded certified sublinear exponents $\sigma_*(d) < 1$ for **all** bounded convex domains in $d = 2, 3, 4, 5, 6$ (replacing the non-explicit existential constant of Frank–Larson 2024), improve the quantitative two-term Weyl remainder exponent for general convex domains from $-1/11$ to $-1/3$ ($d = 2$) and $-1/4$ ($d \ge 3$), deduce explicit sublinear bounds for convex prisms (below $1/2$) and arbitrary non-convex Cartesian products $\Omega_{\mathrm{conv}} \times U$, and certify universal low-to-moderate energy thresholds for all bounded open sets without convexity.
- **What remains open:** Proving (1.1) for **all** bounded open sets (arbitrary non-convex domains) at *all* energies $\Lambda > 0$ for any $\sigma < 1$, and lowering $\sigma_*(d)$ for general convex domains down toward $0$ (Pólya's conjecture), remain open. Note also that replacing the conservative $f_1^D(\sigma, d)$ by the sharp Young factor $\sigma^\sigma f_1^D(\sigma, d)$ (whose slope at $\sigma = 1^-$ is smaller by $\approx 6\times$) would immediately improve $\varepsilon_*(d)$ by roughly an order of magnitude within the same proof framework.

---

## 10. References

1. **F. A. Berezin** (1972), *Covariant and contravariant symbols of operators*, Math. USSR-Izv. **6**(5), 1117–1151. DOI: `10.1070/IM1972V006N05ABEH001913`.
2. **G. Faber** (1923), *Beweis, daß unter allen homogenen Membranen von gleicher Fläche und gleicher Spannung die kreisförmige den tiefsten Grundton gibt*, Sitzungsber. Bayer. Akad. Wiss. München, Math.-Phys. Kl., 169–172.
3. **N. Filonov, M. Levitin, I. Polterovich, and D. A. Sher** (2023), *Pólya's conjecture for Euclidean balls*, Invent. Math. **234**, 129–169. `arXiv:2203.07696`, DOI: `10.1007/s00222-023-01198-1`.
4. **R. L. Frank and S. Larson** (2020), *Two-term spectral asymptotics for the Dirichlet Laplacian in a Lipschitz domain*, J. Reine Angew. Math. (Crelle's Journal) **766**, 195–228. `arXiv:1901.09771`.
5. **R. L. Frank and S. Larson** (2024/2025), *Semiclassical inequalities for Dirichlet and Neumann Laplacians on convex domains*, Comm. Pure Appl. Math. `arXiv:2410.04769`.
6. **L. Geisinger, A. Laptev, and T. Weidl** (2011), *Geometrical versions of improved Berezin–Li–Yau inequalities*, J. Spectr. Theory **1**(1), 87–109. `arXiv:1010.2683`, DOI: `10.4171/JST/4`.
7. **E. Krahn** (1926), *Über Minimaleigenschaften der Kugel in drei und mehr Dimensionen*, Acta Comm. Univ. Tartu (Dorpat) **A9**, 1–44.
8. **A. Laptev** (1997), *Dirichlet and Neumann eigenvalue problems on domains in Euclidean spaces*, J. Funct. Anal. **151**(2), 531–545. DOI: `10.1006/jfan.1997.3155`.
9. **P. Li and S.-T. Yau** (1983), *On the Schrödinger equation and the eigenvalue problem*, Comm. Math. Phys. **88**(3), 309–318. DOI: `10.1007/BF01213210`.
10. **P. Steinhagen** (1922), *Über die größte Kugel in einer konvexen Punktmenge*, Abh. Math. Sem. Univ. Hamburg **1**, 15–26. DOI: `10.1007/BF02940577`.
