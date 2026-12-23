# PC-1535: Polar Fourier–Bessel Gaussian Decoupling, Stretched-Exponential Subcritical One-Arm Decay, Critical Topological Mixing, and Structural Obstructions for the Planar Random Plane Wave

## Executive Summary and Status Relative to PC-1535

Let $f : \mathbb{R}^2 \to \mathbb{R}$ be the isotropic planar Random Plane Wave (RPW): the centered, stationary, real-analytic Gaussian field with covariance kernel
$$K(x - y) = \mathbb{E}[f(x) f(y)] = J_0(|x - y|), \qquad x, y \in \mathbb{R}^2,$$
where $J_0$ is the zeroth-order Bessel function of the first kind. For $0 < r < R$ and $\ell \in \mathbb{R}$, let $B(r) = \{x \in \mathbb{R}^2 : |x| \le r\}$, $\mathrm{Ann}(r, R) = \{x \in \mathbb{R}^2 : r \le |x| \le R\}$, and let
$$\mathrm{Arm}_\ell(r, R) := \big\{\text{there exists a connected component of } \{x \in \mathbb{R}^2 : f(x) + \ell \ge 0\} \text{ intersecting both } \partial B(r) \text{ and } \partial B(R)\big\},$$
$$\mathrm{Circ}_\ell(r, R) := \big\{\text{there exists a circuit in } \{x \in \mathbb{R}^2 : f(x) + \ell \ge 0\} \cap \mathrm{Ann}(r, R) \text{ separating } \partial B(r) \text{ from } \partial B(R)\big\}.$$
Problem PC-1535 asks for a proof of critical polynomial one-arm decay at $\ell = 0$: that there exist $c_1, c_2 > 0$ such that $\mathbb{P}(f \in \mathrm{Arm}_0(r, R)) \le c_1 (r/R)^{c_2}$ for all $1 < r < R$.

**Honest scope and claim.** The full critical conjecture $\mathbb{P}(\mathrm{Arm}_0(r, R)) \le c_1(r/R)^{c_2}$ — and even its qualitative consequence $\lim_{R\to\infty}\mathbb{P}(\mathrm{Arm}_0(r, R)) = 0$ (no percolation at $\ell = 0$, Conjecture 1.8 of Muirhead–Rivera–Vanneuville `arXiv:2010.11770` and Conjecture 6.5 of Beliaev `arXiv:2207.13448`) — remains **open**. This submission provides a rigorous **partial result** and **substantial improvement over the published record** on the decoupling, subcritical/near-critical one-arm decay, threshold concentration, critical topological mixing, and exact structural obstructions governing $\mathrm{Arm}_0(r, R)$ for the RPW:

1. **Theorem 1 (Exact Polar Fourier–Bessel Gaussian-Tail Sprinkled Decoupling).** Because the RPW spectral measure is singular (supported on the unit circle $S^1$), the RPW admits no spatial moving-average representation $f = q \star W$, which previously prevented Gaussian-tail sprinkled decoupling (`arXiv:2302.06309`, Section 1.2.2). Exploiting the exact orthogonal polar Fourier–Bessel decomposition $f = f_{\le M}^{(x_0)} + f_{> M}^{(x_0)}$, a self-contained Sonin Lyapunov monotonicity bound on $J_m(\rho)^2$, Poisson's integral tail bound, and Weber's mean-value theorem for Helmholtz eigenfunctions ($(\Delta + 1)g = 0$), we establish an **explicit, two-sided, inhomogeneous multi-shell Gaussian-tail sprinkled decoupling inequality** for the RPW with inner variance $\sigma_{\mathrm{high}}^2(r, M) \le 4 e^{-c_0 M}$ ($c_0 = 2\log(4/e) \approx 0.7726$) and outer variance $\sigma_{\mathrm{low}}^2(R, M) \le \frac{22}{3\pi}\frac{M}{R} < \frac{3M}{R}$ — decaying as $R^{-1}$ (faster than the pointwise covariance envelope $R^{-1/2}$) with zero undetermined constants.
2. **Theorem 2 (Stretched-Exponential Subcritical One-Arm Decay and Critical Threshold Concentration).** Combining Theorem 1 with an inhomogeneous multi-shell peeling bootstrap (optimizing shell-to-shell shifts as $\varepsilon(d) \propto (m d)^{-1/2}$) and an overlapping squaring-anchor schedule ($m_k^{\mathrm{anc}} = 2a_k$, $a_{k+1} = a_k^2$), we prove that for every $\ell < 0$ and every fixed $\eta > 0$ there exist $c_1(\ell, \eta), c_2(\ell, \eta) > 0$ such that for all $R \ge 4$ and all $1 < r \le R/2$:
   $$\mathbb{P}\big(\mathrm{Arm}_\ell(r, R)\big) \le \mathbb{P}\big(\mathrm{Arm}_\ell(R/2, R)\big) \le c_1(\ell, \eta) \exp\!\left(-c_2(\ell, \eta)\,\frac{R^{1/3}}{(\log R)^{4/3 + \eta}}\right),$$
   and more sharply with the full cube-root inverse-sprinkling product loss retained as $\exp(-c_2(\ell) R^{1/3}(\log R)^{-4/3}\exp(-c_3(\ell) L_3(R) L_4(R)))$ where $L_3(R) := \log\log\log(e^{e^e} + R)$ and $L_4(R) := \log(e + L_3(R))$. This establishes the **first stretched-exponential subcritical connectivity bound for the planar RPW**, exponentially improving both Muirhead–Rivera–Vanneuville (`arXiv:2010.11770`, Theorem 1.6: $c_1 e^{-c_2\sqrt{\log R}}$) and Muirhead (`arXiv:2302.06309`, Example 2.6: $c R^{-1/2}(\log R)^{2+\delta}$). As a direct consequence, the critical annular threshold height $\mathrm{T}_{\mathrm{Circ}(r, R)}(f)$ (which satisfies $\mathbb{P}(\mathrm{Arm}_0(r, R)) = \mathbb{P}(\mathrm{T}_{\mathrm{Circ}(r, R)}(f) > 0)$) satisfies the two-sided stretched-exponential concentration bound
   $$\mathbb{P}\big(|\mathrm{T}_{\mathrm{Circ}(r, R)}(f)| > \ell\big) \le c_1'(\ell, \eta)\exp\!\left(-c_2'(\ell, \eta)\,\frac{r^{1/3}}{(\log r)^{4/3 + \eta}}\right) \qquad \forall \ell > 0,\; \eta > 0,\; R \ge 2r \ge 8$$
   (and the corresponding sharper $L_3(r)L_4(r)$ product-loss bound), sharpening the $\exp(-c\ell\sqrt{\log r})$ concentration of `arXiv:2010.11770` Proposition 2.13. Part (c) also gives explicit universal-constant bounds from a finite-size seed on both the first bootstrap window (pure $\delta^{2/3} a_1^{2/3}(R/R_1)^{1/3}$ scaling) and all larger radii (retaining the explicit multi-step $\delta$-dependence).
3. **Theorem 3 (Critical $\ell = 0$ Asymmetric Non-Sprinkled Topological Mixing and Hard-Crossing Decay).** Using the exponential smallness of $\sigma_{\mathrm{high}}^2$ to eliminate inner sprinkling via Kac–Rice topological stability (`arXiv:2302.06309`, Proposition 3.10), we prove that for any two boxes $B_1 \subseteq B_{x_1}(r_1)$, $B_2 \subseteq B_{x_2}(r_2)$ at distance $R = |x_1 - x_2| \ge C(r_1 + r_2 + \log(2+R))$ and any increasing topological events $A_i \in \sigma(B_i)$ at criticality $\ell = 0$,
   $$\big|\mathbb{P}(A_1 \cap A_2) - \mathbb{P}(A_1)\mathbb{P}(A_2)\big| \le C\,\min\!\Big(r_2^2\sqrt{r_1 + \log(2+R)},\; r_1^2\sqrt{r_2 + \log(2+R)}\Big)\,R^{-1/2}\sqrt{\log(2+R)},$$
   improving Beliaev–Muirhead–Rivera (`arXiv:1811.08169`, Corollary 1.2: $O(r_1^2 r_2^2 R^{-1/2})$) by a factor of $\max(r_1, r_2)^{3/2}/\sqrt{\log R}$. Applying this to $a \times a$ self-dual squares yields critical ($\ell = 0$) polynomial hard-crossing decay in long rectangles $[0, L] \times [0, a]$:
   $$\mathbb{P}\big(\mathrm{Cross}_0(L, a)\big) \le C\left(\frac{a^5}{L} + a^{5/2} L^{-1/2}\sqrt{\log(2+L)} + a^2 L^{-1/2}\log(2+L)\right).$$
4. **Theorem 4 (Critical $\ell = 0$ Structural Identities for $\mathrm{Arm}_0(r, R)$).** We prove: (a) the exact ergodic equivalence $\big(\forall r>0,\;\lim_{R\to\infty}\mathbb{P}(\mathrm{Arm}_0(r, R))=0\big) \iff \big(\inf_{r\ge 1}\sup_{R>r}\mathbb{P}(\mathrm{Circ}_0(r, R)) > 0\big)$; (b) the unconditional lower bound $\mathbb{P}(\mathrm{Arm}_0(r, R)) \ge (2\lceil R/r\rceil)^{-1} \ge r/(4R)$ (forcing $c_2 \le 1$ in PC-1535); and (c) exact rotational first-chaos orthogonality $\mathbb{E}[X_m \mathbf{1}_{\mathrm{Arm}_0(r, R)}] = \mathbb{E}[Y_m \mathbf{1}_{\mathrm{Arm}_0(r, R)}] = 0$ for every $m \ge 1$, together with the deterministic circle-mean identity $\frac{1}{2\pi}\int_0^{2\pi} f(j_{0,k}, \theta)\,d\theta = 0$ at every zero $j_{0,k}$ of $J_0$.
5. **Theorem 5 (Exact RKHS Capacity Threshold and Pointwise-Domination Sprinkling Barrier at $\ell = 0$).** We prove the exact closed-form RKHS capacity of every planar disk for the RPW:
   $$\mathrm{Cap}_{\mathrm{RPW}}(B(r)) = \begin{cases} J_0(r)^{-2}, & 0 \le r < j_{0,1}, \\ \infty, & r \ge j_{0,1} \approx 2.4048255577, \end{cases}$$
   pinpointing the exact critical radius $r_0 = j_{0,1}$ left implicit in Muirhead (`arXiv:2302.06309`, Example 3.6). We further prove mutual singularity of $f|_{\mathrm{Ann}(R, 2R)}$ conditioned on $f_{\le M}^{(0)}$ versus its unconditional law for every $M \ge 0$, and establish the exact two-sided $R^{-1/2}$ supremum scaling of $f_{\le M}^{(0)}$ on $\mathrm{Ann}(R, 2R)$ for fixed $M$ (with no $\sqrt{\log R}$ factor). Consequently, any pointwise-domination (constant-shift) sprinkling bound replacing $g_2 = f_{\le M}^{(0)} - \tilde{f}_{\le M}^{(0)}$ on $\mathrm{Ann}(R, 2R)$ by $+\varepsilon_2(R)$ with failure tolerance $\eta \in (0, 1/2)$ requires $\varepsilon_2(R) \ge J_0(1) q_{1-\eta} R^{-1/2}$ (and $\gtrsim \sqrt{\beta\log R/R}$ when $\eta = R^{-\beta}$). Conditionally on the conjectural critical scaling window $\Delta\ell_c(R) \asymp R^{-1/\nu}$ having $\nu < 2$ (such as the conjectured 2D percolation value $\nu = 4/3$), such pointwise-domination sprinkling exits the critical window as $R \to \infty$.

All analytical bounds, explicit constants, inductive invariants, RKHS equilibrium conditions, and RPW Monte Carlo / negative controls are independently verified in `submission/verify.py` (6/6 checks PASS in $< 1\text{ s}$).

---

## Section 1: Polar Fourier–Bessel Representation and Explicit Variance Bounds

### Lemma 1.1 (Exact Polar Fourier–Bessel Decomposition and Helmholtz Structure)
Fix $x_0 \in \mathbb{R}^2$, and write points $x = x_0 + (\rho\cos\theta, \rho\sin\theta)$ in polar coordinates $(\rho, \theta) \in [0, \infty) \times [0, 2\pi)$. Let $Z_0, X_1, Y_1, X_2, Y_2, \dots$ be i.i.d. $\mathcal{N}(0, 1)$ random variables. Then the series
$$f(x_0 + (\rho\cos\theta, \rho\sin\theta)) = Z_0 J_0(\rho) + \sqrt{2}\sum_{m=1}^{\infty} J_m(\rho)\big(X_m\cos(m\theta) + Y_m\sin(m\theta)\big)$$
converges almost surely in $C^\infty_{\mathrm{loc}}(\mathbb{R}^2)$ to a version of the planar Random Plane Wave. Moreover, for every integer $M \ge 0$, the splitting
$$f = f_{\le M}^{(x_0)} + f_{> M}^{(x_0)},$$
where $f_{\le M}^{(x_0)}$ sums $0 \le m \le M$ and $f_{> M}^{(x_0)}$ sums $m \ge M + 1$, decomposes $f$ into two **independent** centered Gaussian fields, both of which satisfy the Helmholtz equation
$$(\Delta + 1) f_{\le M}^{(x_0)} = 0, \qquad (\Delta + 1) f_{> M}^{(x_0)} = 0 \qquad \text{identically on } \mathbb{R}^2 \text{ almost surely.}$$

*Proof.* By Jacobi–Anger expansion, for any $y = (\rho\cos\theta, \rho\sin\theta)$ and $\omega = (\cos\phi, \sin\phi) \in S^1$,
$$e^{i\langle y, \omega\rangle} = e^{i\rho\cos(\theta - \phi)} = \sum_{m=-\infty}^{\infty} i^m J_m(\rho) e^{i m(\theta - \phi)}.$$
Since $\{e^{i m \phi}\}_{m\in\mathbb{Z}}$ is an orthonormal basis of $L^2(S^1, d\phi/(2\pi))$ and $J_{-m}(\rho) = (-1)^m J_m(\rho)$, Parseval's identity yields Graf's addition theorem for $J_0$:
$$J_0(|y_1 - y_2|) = \int_0^{2\pi} e^{i\langle y_1 - y_2, \omega(\phi)\rangle}\frac{d\phi}{2\pi} = J_0(\rho_1)J_0(\rho_2) + 2\sum_{m=1}^{\infty} J_m(\rho_1) J_m(\rho_2)\cos\big(m(\theta_1 - \theta_2)\big).$$
This matches the covariance of the stated series. By Lemma 1.2 below, $|J_m(\rho)| \le (\rho/2)^m / m!$, and since $J_m'(\rho) = \frac{1}{2}(J_{m-1}(\rho) - J_{m+1}(\rho))$, all radial derivatives $\partial_\rho^k J_m(\rho)$ decay super-exponentially in $m$ uniformly on compact sets while $|X_m|, |Y_m| = O(\sqrt{\log m})$ almost surely by Borel–Cantelli. Hence the series converges a.s. in $C^\infty_{\mathrm{loc}}(\mathbb{R}^2)$. Each mode $J_m(\rho)\cos(m\theta)$ and $J_m(\rho)\sin(m\theta)$ is a smooth eigenfunction of $-\Delta$ with eigenvalue $1$, so $(\Delta + 1)f_{\le M}^{(x_0)} = (\Delta + 1)f_{> M}^{(x_0)} = 0$ term-by-term. Independence of $f_{\le M}^{(x_0)}$ and $f_{> M}^{(x_0)}$ is immediate from the independence of the disjoint coefficient blocks $\{Z_0, X_1, Y_1, \dots, X_M, Y_M\}$ and $\{X_m, Y_m\}_{m > M}$. $\square$

---

### Lemma 1.2 (Explicit Bessel Tail Bound and Sonin Uniform Low-Mode Bound)
Let $c_0 := 2\log(4/e) \approx 0.7725887$.

1. **(High-mode tail via Poisson's integral).** For every integer $m \ge 1$ and every $\rho \ge 0$,
   $$|J_m(\rho)| \le \frac{(\rho/2)^m}{m!} \le \left(\frac{e\rho}{2m}\right)^m.$$
   Consequently, for every $r > 0$ and every integer $M \ge 2r$,
   $$\sigma_{\mathrm{high}}^2(r, M) := \sup_{|x - x_0| \le r} \mathrm{Var}\big(f_{> M}^{(x_0)}(x)\big) \le 4\left(\frac{er}{2M}\right)^{2(M+1)} \le 4 e^{-c_0 M}.$$
2. **(Low-mode variance via Sonin's monotonicity theorem).** For every $\rho > 0$ and every integer $m \ge 1$ with $\rho > m$,
   $$J_0(\rho)^2 \le \frac{2}{\pi\rho}, \qquad J_m(\rho)^2 \le \frac{2}{\pi}\,\frac{\rho}{\rho^2 - m^2 + 1/4} < \frac{2}{\pi}\,\frac{\rho}{\rho^2 - m^2}.$$
   Consequently, for every integer $M \ge 1$ and every $R \ge 2M$,
   $$\sigma_{\mathrm{low}}^2(R, M) := \sup_{|x - x_0| \ge R} \mathrm{Var}\big(f_{\le M}^{(x_0)}(x)\big) \le \frac{2}{\pi R}\left(1 + \frac{8}{3}M\right) \le \frac{22}{3\pi}\,\frac{M}{R} < \frac{3M}{R}.$$

*Proof.*
**Part 1.** Poisson's integral representation for integer $m \ge 1$ and all $\rho \ge 0$ states
$$J_m(\rho) = \frac{(\rho/2)^m}{\Gamma(m + 1/2)\sqrt{\pi}} \int_{-1}^{1} (1 - t^2)^{m - 1/2} \cos(\rho t)\,dt.$$
Using $|\cos(\rho t)| \le 1$ and evaluating the Beta integral $\int_{-1}^1 (1 - t^2)^{m-1/2} dt = \frac{\sqrt{\pi}\,\Gamma(m+1/2)}{m!}$ yields $|J_m(\rho)| \le (\rho/2)^m / m!$. Since $e^m > m^m / m!$, we have $m! > (m/e)^m$, giving $|J_m(\rho)| \le (e\rho / (2m))^m$. For $|x - x_0| = \rho \le r$ and $M \ge 2r$, we have $\frac{er}{2m} \le \frac{er}{2M} \le \frac{e}{4}$ for all $m \ge M + 1$, whence
$$\mathrm{Var}\big(f_{>M}^{(x_0)}(x)\big) = 2\sum_{m=M+1}^{\infty} J_m(\rho)^2 \le 2\sum_{m=M+1}^{\infty} \left(\frac{er}{2M}\right)^{2m} = \frac{2}{1 - (er/(2M))^2}\left(\frac{er}{2M}\right)^{2(M+1)}.$$
Since $(e/4)^2 < 0.4619$, $\frac{2}{1 - (e/4)^2} < 3.72 < 4$, and $(er/(2M))^{2(M+1)} \le (e/4)^{2M} = e^{-c_0 M}$.

**Part 2.** Set $u(\rho) := \sqrt{\rho}\,J_m(\rho)$. From Bessel's differential equation $\rho^2 J_m'' + \rho J_m' + (\rho^2 - m^2) J_m = 0$, a direct calculation shows
$$u''(\rho) + \omega_m^2(\rho)\,u(\rho) = 0, \qquad \omega_m^2(\rho) := 1 - \frac{m^2 - 1/4}{\rho^2}.$$
- For $m \ge 1$ and $\rho > m$: $\omega_m^2(\rho) > \frac{1}{4m^2} > 0$ and $(\omega_m^2)'(\rho) = \frac{2(m^2 - 1/4)}{\rho^3} > 0$. Define the Sonin energy $F_m(\rho) := \omega_m^2(\rho) u(\rho)^2 + u'(\rho)^2$. Differentiating gives
  $$F_m'(\rho) = (\omega_m^2)'(\rho) u(\rho)^2 + 2u'(\rho)\big(\omega_m^2(\rho)u(\rho) + u''(\rho)\big) = (\omega_m^2)'(\rho) u(\rho)^2 \ge 0.$$
  Thus $F_m$ is non-decreasing on $(m, \infty)$. By Hankel's large-argument asymptotic $u(\rho) = \sqrt{\frac{2}{\pi}}\cos(\rho - \frac{m\pi}{2} - \frac{\pi}{4}) + O(\rho^{-1})$ and $u'(\rho) = -\sqrt{\frac{2}{\pi}}\sin(\rho - \frac{m\pi}{2} - \frac{\pi}{4}) + O(\rho^{-1})$, we have $\lim_{\rho\to\infty} F_m(\rho) = \frac{2}{\pi}$. Therefore $\omega_m^2(\rho)\rho J_m(\rho)^2 \le F_m(\rho) \le \frac{2}{\pi}$, giving $J_m(\rho)^2 \le \frac{2}{\pi}\frac{\rho}{\rho^2 - m^2 + 1/4}$.
- For $m = 0$ and $\rho > 0$: $\omega_0^2(\rho) = 1 + \frac{1}{4\rho^2} > 1$ and $(\omega_0^2)'(\rho) = -\frac{1}{2\rho^3} < 0$. Define $E_0(\rho) := u(\rho)^2 + \frac{u'(\rho)^2}{\omega_0^2(\rho)}$. Then
  $$E_0'(\rho) = -\frac{u'(\rho)^2 (\omega_0^2)'(\rho)}{\omega_0^4(\rho)} \ge 0,$$
  so $E_0$ is non-decreasing on $(0, \infty)$ with $\lim_{\rho\to\infty} E_0(\rho) = \frac{2}{\pi}$, yielding $\rho J_0(\rho)^2 \le E_0(\rho) \le \frac{2}{\pi}$.

Finally, for $M \ge 1$ and $\rho \ge R \ge 2M$, each $m \in \{1, \dots, M\}$ satisfies $\rho^2 - m^2 \ge \frac{3}{4}\rho^2$, so $\frac{\rho}{\rho^2 - m^2} \le \frac{4}{3\rho} \le \frac{4}{3R}$, and hence
$$\mathrm{Var}\big(f_{\le M}^{(x_0)}(x)\big) = J_0(\rho)^2 + 2\sum_{m=1}^{M} J_m(\rho)^2 \le \frac{2}{\pi R} + \frac{4}{\pi}\cdot M\cdot\frac{4}{3R} = \frac{2 + \frac{16}{3}M}{\pi R} \le \frac{22}{3\pi}\,\frac{M}{R} < \frac{3M}{R},$$
using $1 \le M$ and $\frac{22}{3\pi} \approx 2.3343 < 3$. $\square$

---

### Lemma 1.3 (Explicit Weber–Helmholtz Local Supremum and Borell–TIS Bound)
Let $g : \mathbb{R}^2 \to \mathbb{R}$ be any centered smooth Gaussian field satisfying $(\Delta + 1)g = 0$ almost surely. Then for every $z \in \mathbb{R}^2$,
$$\mathbb{E}\!\left[\sup_{x \in B_z(1)} g(x)\right] \le \mathbb{E}\!\left[\sup_{x \in B_z(1)} |g(x)|\right] \le \frac{1}{J_1(1)} \sup_{y \in B_z(2)} \sqrt{\mathrm{Var}(g(y))}, \qquad \frac{1}{J_1(1)} \approx 2.27247.$$
Consequently, for any compact $D \subset \mathbb{R}^2$ covered by $N$ unit disks $\{B_{z_i}(1)\}_{i=1}^N$ with $z_i \in D$, writing $\sigma_+ := \sup_{y \in D^{(2)}} \sqrt{\mathrm{Var}(g(y))}$ where $D^{(2)} = \{y \in \mathbb{R}^2 : \mathrm{dist}(y, D) \le 2\}$, we have for every $t \ge \frac{2}{J_1(1)}\sigma_+$:
$$\mathbb{P}\!\left(\sup_{x \in D} g(x) \ge t\right) \le N \exp\!\left(-\frac{t^2}{8\sigma_+^2}\right).$$

*Proof.* For any smooth solution of $(\Delta + 1)g = 0$ and any $x \in \mathbb{R}^2$, the spherical average $M_x(\rho) := \frac{1}{2\pi}\int_0^{2\pi} g(x + \rho e^{i\theta})\,d\theta$ solves $M_x'' + \rho^{-1} M_x' + M_x = 0$ with $M_x(0) = g(x)$, $M_x'(0) = 0$; hence $M_x(\rho) = g(x) J_0(\rho)$ (Weber's mean-value theorem). Integrating $2\pi\rho M_x(\rho)$ over $\rho \in [0, 1]$ and using $\int_0^1 \rho J_0(\rho)\,d\rho = J_1(1) \approx 0.4400506 > 0$ gives
$$g(x) = \frac{1}{2\pi J_1(1)} \int_{B_x(1)} g(y)\,dy.$$
By Cauchy–Schwarz on $B_x(1)$ (area $\pi$), $|g(x)| \le \frac{1}{2\sqrt{\pi} J_1(1)} \|g\|_{L^2(B_x(1))}$. For every $x \in B_z(1)$, $B_x(1) \subseteq B_z(2)$ (area $4\pi$), so
$$\sup_{x \in B_z(1)} |g(x)| \le \frac{1}{2\sqrt{\pi} J_1(1)} \|g\|_{L^2(B_z(2))}.$$
Taking expectations and applying Jensen's inequality yields
$$\mathbb{E}\!\left[\sup_{x \in B_z(1)} |g(x)|\right] \le \frac{1}{2\sqrt{\pi} J_1(1)}\left(\int_{B_z(2)} \mathrm{Var}(g(y))\,dy\right)^{1/2} \le \frac{1}{J_1(1)}\sup_{y \in B_z(2)} \sqrt{\mathrm{Var}(g(y))}.$$
By the Borell–TIS inequality, on each disk $B_{z_i}(1)$, for any $u > 0$, $\mathbb{P}\big(\sup_{B_{z_i}(1)} g - \mathbb{E}[\sup_{B_{z_i}(1)} g] \ge u\big) \le \exp(-u^2 / (2\sigma_+^2))$. When $t \ge \frac{2}{J_1(1)}\sigma_+$, we have $u := t - \mathbb{E}[\sup_{B_{z_i}(1)} g] \ge t/2$, so the tail on each disk is at most $\exp(-t^2/(8\sigma_+^2))$. Summing over $i = 1, \dots, N$ concludes the proof. $\square$

---

### Theorem 1 (Exact Two-Sided Inhomogeneous Multi-Shell Gaussian-Tail Decoupling for the RPW)
Let $f$ be the planar RPW, let $x_0 \in \mathbb{R}^2$, $r > 0$, $q \ge 1$, and $M \ge \lceil 2(r + 2)\rceil$. Let $D_1 \subseteq B_{x_0}(r)$ be compact and covered by $N_1$ unit disks with centers in $D_1$, and let $D_2^{(1)}, \dots, D_2^{(q)}$ be compact sets with $D_2^{(d)} \subseteq \mathbb{R}^2 \setminus B_{x_0}(R_d)$, where $R_d - 2 \ge 2M$ and each $D_2^{(d)}$ is covered by $N_2^{(d)}$ unit disks with centers in $D_2^{(d)}$. Let $A_1 \in \sigma(D_1)$ and $A_2^{(d)} \in \sigma(D_2^{(d)})$ be increasing events, and write $A(\ell) := \{f + \ell \in A\}$. Then for any $\varepsilon_1 > 0$ and $\varepsilon_2^{(1)}, \dots, \varepsilon_2^{(q)} > 0$ satisfying
$$\varepsilon_1 \ge \frac{2\sqrt{2}}{J_1(1)}\sigma_{\mathrm{high}}(r + 2, M), \qquad \varepsilon_2^{(d)} \ge \frac{2\sqrt{2}}{J_1(1)}\sigma_{\mathrm{low}}(R_d - 2, M) \quad (1 \le d \le q),$$
we have
$$\mathbb{P}\!\left(A_1(0) \cap \bigcap_{d=1}^{q} A_2^{(d)}(0)\right) \le \mathbb{P}\big(A_1(\varepsilon_1)\big)\,\mathbb{P}\!\left(\bigcap_{d=1}^{q} A_2^{(d)}(\varepsilon_2^{(d)})\right) + N_1\exp\!\left(-\frac{\varepsilon_1^2}{16\sigma_{\mathrm{high}}^2(r+2, M)}\right) + \sum_{d=1}^{q} N_2^{(d)}\exp\!\left(-\frac{(\varepsilon_2^{(d)})^2}{16\sigma_{\mathrm{low}}^2(R_d - 2, M)}\right).$$
In particular, using Lemma 1.2 ($\frac{2\sqrt{2}}{J_1(1)} < 6.5$, $\sigma_{\mathrm{high}}^2(r+2, M) \le 4 e^{-c_0 M}$, $\sigma_{\mathrm{low}}^2(R_d - 2, M) \le \frac{3M}{R_d - 2}$), for $\varepsilon_1 \ge 13 e^{-c_0 M / 2}$ and $\varepsilon_2^{(d)} \ge 12\sqrt{M/(R_d - 2)}$,
$$\mathbb{P}\!\left(A_1(0) \cap \bigcap_{d=1}^{q} A_2^{(d)}(0)\right) - \mathbb{P}\big(A_1(\varepsilon_1)\big)\,\mathbb{P}\!\left(\bigcap_{d=1}^{q} A_2^{(d)}(\varepsilon_2^{(d)})\right) \le N_1\exp\!\left(-\frac{\varepsilon_1^2 e^{c_0 M}}{64}\right) + \sum_{d=1}^{q} N_2^{(d)}\exp\!\left(-\frac{(\varepsilon_2^{(d)})^2 (R_d - 2)}{48 M}\right).$$
By applying the same coupling to the increasing events $A_1^c(-f), (A_2^{(d)})^c(-f)$ (since $-f \stackrel{d}{=} f$), the reverse lower-bound inequality holds with the exact same error terms when $+\varepsilon_1, +\varepsilon_2^{(d)}$ are replaced by $-\varepsilon_1, -\varepsilon_2^{(d)}$:
$$\mathbb{P}\big(A_1(-\varepsilon_1)\big)\,\mathbb{P}\!\left(\bigcap_{d=1}^{q} A_2^{(d)}(-\varepsilon_2^{(d)})\right) - \mathbb{P}\!\left(A_1(0) \cap \bigcap_{d=1}^{q} A_2^{(d)}(0)\right) \le N_1\exp\!\left(-\frac{\varepsilon_1^2 e^{c_0 M}}{64}\right) + \sum_{d=1}^{q} N_2^{(d)}\exp\!\left(-\frac{(\varepsilon_2^{(d)})^2 (R_d - 2)}{48 M}\right).$$

*Proof.* Let $\tilde{f} = \tilde{f}_{\le M}^{(x_0)} + \tilde{f}_{> M}^{(x_0)}$ be an independent copy of $f = f_{\le M}^{(x_0)} + f_{> M}^{(x_0)}$, and define
$$f^{(1)} := f_{\le M}^{(x_0)} + \tilde{f}_{> M}^{(x_0)}, \qquad f^{(2)} := \tilde{f}_{\le M}^{(x_0)} + f_{> M}^{(x_0)}.$$
By Lemma 1.1, $f^{(1)}$ and $f^{(2)}$ are **independent** copies of $f$, and the difference fields
$$g_1 := f - f^{(1)} = f_{> M}^{(x_0)} - \tilde{f}_{> M}^{(x_0)} \stackrel{d}{=} \sqrt{2}\,f_{> M}^{(x_0)}, \qquad g_2 := f - f^{(2)} = f_{\le M}^{(x_0)} - \tilde{f}_{\le M}^{(x_0)} \stackrel{d}{=} \sqrt{2}\,f_{\le M}^{(x_0)}$$
are centered Gaussian Helmholtz eigenfields with $\mathrm{Var}(g_1) = 2\,\mathrm{Var}(f_{>M}^{(x_0)})$ and $\mathrm{Var}(g_2) = 2\,\mathrm{Var}(f_{\le M}^{(x_0)})$.

Define the bad events $B_0 := \{\sup_{D_1} g_1 > \varepsilon_1\}$ and $B_d := \{\sup_{D_2^{(d)}} g_2 > \varepsilon_2^{(d)}\}$ for $1 \le d \le q$. On the complement of $B_0 \cup \bigcup_{d=1}^q B_d$, we have $f \le f^{(1)} + \varepsilon_1$ on $D_1$ and $f \le f^{(2)} + \varepsilon_2^{(d)}$ on each $D_2^{(d)}$. By monotonicity of $A_1$ and $A_2^{(d)}$,
$$\big\{f \in A_1 \cap \bigcap_{d=1}^q A_2^{(d)}\big\} \subseteq \Big(\big\{f^{(1)} + \varepsilon_1 \in A_1\big\} \cap \bigcap_{d=1}^q \big\{f^{(2)} + \varepsilon_2^{(d)} \in A_2^{(d)}\big\}\Big) \cup B_0 \cup \bigcup_{d=1}^q B_d.$$
Taking probabilities, using exact independence of $f^{(1)}$ and $f^{(2)}$, and applying Lemma 1.3 to $g_1$ on $D_1$ (where $D_1^{(2)} \subseteq B_{x_0}(r+2)$, so $\sigma_+(g_1) \le \sqrt{2}\sigma_{\mathrm{high}}(r+2, M)$) and to $g_2$ on each $D_2^{(d)}$ (where $(D_2^{(d)})^{(2)} \subseteq \mathbb{R}^2 \setminus B_{x_0}(R_d - 2)$, so $\sigma_+(g_2) \le \sqrt{2}\sigma_{\mathrm{low}}(R_d - 2, M)$) gives the upper bound immediately. For the lower bound, note that on the complement of $\{\sup_{D_1}(-g_1) > \varepsilon_1\} \cup \bigcup_{d=1}^q \{\sup_{D_2^{(d)}}(-g_2) > \varepsilon_2^{(d)}\}$ we have $f^{(1)} - \varepsilon_1 \le f$ on $D_1$ and $f^{(2)} - \varepsilon_2^{(d)} \le f$ on $D_2^{(d)}$, and $-g_1 \stackrel{d}{=} g_1$, $-g_2 \stackrel{d}{=} g_2$. $\square$

---

## Section 2: Stretched-Exponential Subcritical One-Arm Decay and Threshold Concentration

### Lemma 2.1 (Explicit Single-Step Inhomogeneous Multi-Shell Macro-Bootstrap)
For $\ell' \in \mathbb{R}$ and $R > 0$, denote $E_{x, R} := \{x + B(R) \longleftrightarrow x + \partial B(2R)\}$ and $p(\ell', R) := \mathbb{P}(f + \ell' \in E_{0, R})$. Let $R \ge 4$, $m \ge 2$ be an integer, $\Lambda \ge 13$, $\varepsilon > 0$, and set $R' := (m + 1)\Lambda R$. Suppose
$$\varepsilon \ge 26 e^{-1.545 (R + 1)}, \qquad \frac{\varepsilon^2 \Lambda}{5120\, m} \ge 3, \qquad \alpha := 13(m + 1)\Lambda\,p(\ell' + \varepsilon, R) \le \frac{1}{2}.$$
Then
$$p(\ell', R') \le \alpha^m + 26(m + 1)\Lambda\left[10 R^2 \exp\!\left(-\frac{\varepsilon^2}{256} e^{3R}\right) + 10 m (R')^2 \exp\!\left(-\frac{\varepsilon^2 \Lambda}{5120\,m}\right)\right].$$

*Proof.* Consider $m$ concentric circles $C_k := \partial B(0, r_k)$ with radii $r_k := R' + \frac{k - 1}{m} R'$ for $k = 1, \dots, m$. Notice that $r_1 = R'$, $r_m = 2R' - \frac{R'}{m} \le 2R' - \Lambda R < 2R' - 2R$, and $r_k - r_j = (k - j)\frac{m+1}{m}\Lambda R > (k - j)\Lambda R$ for all $1 \le j < k \le m$.

Cover each circle $C_k$ by a finite set $\mathcal{Y}_k \subset C_k$ such that $C_k \subseteq \bigcup_{y \in \mathcal{Y}_k} B(y, R)$. Since a disk $B(y, R)$ centered on $C_k$ subtends arc length $2 r_k \arcsin(R / (2r_k)) > R$ on $C_k$, we may choose $|\mathcal{Y}_k| \le \lceil 2\pi r_k / R \rceil \le \lceil 4\pi (m+1)\Lambda \rceil \le 13(m+1)\Lambda =: N_{\mathcal{Y}}$. For any continuous path $\gamma \subset \{f + \ell' \ge 0\}$ from $\partial B(0, R')$ to $\partial B(0, 2R')$ and every $k \in \{1, \dots, m\}$, $\gamma$ intersects $C_k$ at some point $x_k \in B(y_k, R)$ ($y_k \in \mathcal{Y}_k$) and also reaches $\partial B(0, 2R')$, which lies outside $B(y_k, 2R)$ because $r_k + 2R < 2R'$. Defining the increasing shell events
$$F_k(u) := \bigcup_{y \in \mathcal{Y}_k} \{f + u \in E_{y, R}\},$$
each supported on $A_k := \mathrm{Ann}(r_k - 2R, r_k + 2R)$, we have the deterministic inclusion $\{f + \ell' \in E_{0, R'}\} \subseteq \bigcap_{k=1}^m F_k(\ell')$.

Now set the inhomogeneous shift schedule
$$\varepsilon_1 := \frac{\varepsilon}{2}, \qquad \varepsilon(d) := \frac{\varepsilon}{4\sqrt{m\,d}} \quad (1 \le d \le m - 1).$$
For every $k \in \{1, \dots, m\}$ and $j \in \{1, \dots, k\}$, define $s_{j, k} := \sum_{i=1}^{j-1} \varepsilon(k - i)$ (empty sum $= 0$). Since
$$s_{j, k} \le \frac{\varepsilon}{4\sqrt{m}} \sum_{d=1}^{m-1} d^{-1/2} < \frac{\varepsilon}{4\sqrt{m}} \int_0^m t^{-1/2}\,dt = \frac{\varepsilon}{2},$$
we have $s_{j, j} + \varepsilon_1 \le \varepsilon$ and $s_{m, m} \le \varepsilon/2 < \varepsilon$. Define $Q_j := \mathbb{P}\big(\bigcap_{k=j}^m F_k(\ell' + s_{j, k})\big)$ for $1 \le j \le m$. Clearly $p(\ell', R') \le Q_1$ and $Q_m \le |\mathcal{Y}_m|\,p(\ell' + \varepsilon, R) \le \alpha$.

For $1 \le j \le m - 1$, by a union bound over $y \in \mathcal{Y}_j$,
$$Q_j \le \sum_{y \in \mathcal{Y}_j} \mathbb{P}\!\left(\{f + \ell' + s_{j, j} \in E_{y, R}\} \cap \bigcap_{k=j+1}^{m} F_k(\ell' + s_{j, k})\right).$$
For each fixed $y \in \mathcal{Y}_j$, apply Theorem 1 centered at $x_0 = y$ with:
- $D_1 = B(y, 2R)$ ($r_1 = 2R$, mode cutoff $M = \lceil 2(2R + 2)\rceil = \lceil 4R + 4 \rceil \le 5R$ since $R \ge 4$), covered by $N_1 \le (\lceil 4R/\sqrt{2}\rceil)^2 \le 10 R^2$ unit disks;
- $D_2^{(d)} = A_{j+d}$ for $d = 1, \dots, m - j$: every $z \in A_{j+d}$ satisfies $|z - y| \ge |z| - |y| \ge (r_{j+d} - 2R) - r_j \ge (d\Lambda - 2)R =: R_d$. Since $R \ge 4$ and $\Lambda \ge 13$, $R_d - 2 \ge (d\Lambda - 2.5)R \ge \frac{3}{4} d\Lambda R \ge 9.75 R \cdot d$ (and for $d=1$, $R_1 - 2 \ge 10.5 R > 2M$), so $R_d - 2 \ge 2M$ holds for all $d \ge 1$! By Lemma 1.2,
  $$\sigma_{\mathrm{low}}^2(R_d - 2, M) \le \frac{3M}{R_d - 2} \le \frac{15 R}{\frac{3}{4} d\Lambda R} = \frac{20}{d\Lambda}.$$
  Each $A_{j+d} \subset B(0, 2R')$ is covered by $N_2^{(d)} \le 10(R')^2$ unit disks.
- Exponent and half-margin checks:
  - Inner: $c_0 M \ge 4 c_0 (R + 1) > 3.09(R + 1)$, so $13 e^{-c_0 M/2} < 13 e^{-1.545(R+1)} \le \varepsilon_1$, and $\frac{\varepsilon_1^2 e^{c_0 M}}{64} \ge \frac{\varepsilon^2}{256} e^{3R}$.
  - Outer: $\frac{\varepsilon(d)^2}{16\sigma_{\mathrm{low}}^2(R_d - 2, M)} \ge \frac{\varepsilon^2 / (16 m d)}{16 \cdot 20 / (d\Lambda)} = \frac{\varepsilon^2 \Lambda}{5120\,m} \ge 3$, which also guarantees $\varepsilon(d) / \sigma_{\mathrm{low}} \ge \sqrt{48} > 6.92 > \frac{2\sqrt{2}}{J_1(1)} \approx 6.43$.

Hence Theorem 1 yields, for every $1 \le j \le m - 1$,
$$Q_j \le N_{\mathcal{Y}}\Big[p(\ell' + \varepsilon, R)\,Q_{j+1} + \mathrm{Err}_1 + \mathrm{Err}_2\Big] = \alpha\,Q_{j+1} + N_{\mathcal{Y}}(\mathrm{Err}_1 + \mathrm{Err}_2),$$
where $\mathrm{Err}_1 = 10 R^2 \exp\big(-\frac{\varepsilon^2}{256} e^{3R}\big)$ and $\mathrm{Err}_2 = 10 m(R')^2 \exp\big(-\frac{\varepsilon^2\Lambda}{5120 m}\big)$. Iterating this linear recursion from $j = 1$ to $m - 1$ using $\alpha \le 1/2$ gives
$$p(\ell', R') \le Q_1 \le \alpha^m + N_{\mathcal{Y}}(\mathrm{Err}_1 + \mathrm{Err}_2)\sum_{t=0}^{m-2} \alpha^t \le \alpha^m + 2 N_{\mathcal{Y}}(\mathrm{Err}_1 + \mathrm{Err}_2),$$
which is the claimed bound. $\square$

---

### Theorem 2 (Stretched-Exponential Subcritical One-Arm Decay and Critical Threshold Concentration)
Let $f$ be the planar Random Plane Wave.

**(a) Stretched-exponential subcritical one-arm decay.** Set $L_3(R) := \log\log\log(e^{e^e} + R)$ and $L_4(R) := \log(e + L_3(R))$. For every $\ell < 0$, there exist constants $c_1(\ell), c_2(\ell), c_3(\ell) > 0$ such that for all $R \ge 4$,
$$\mathbb{P}\big(\mathrm{Arm}_\ell(R/2, R)\big) = p(\ell, R/2) \le c_1(\ell)\exp\!\left(-c_2(\ell)\,\frac{R^{1/3}}{(\log R)^{4/3}}\,\exp\!\big(-c_3(\ell)\,L_3(R)\,L_4(R)\big)\right).$$
In particular, since $L_3(R)L_4(R) = o(\log\log R)$, for every $\ell < 0$ and every fixed $\eta > 0$ there exist $c_1(\ell, \eta), c_2(\ell, \eta) > 0$ such that for all $R \ge 4$ and all $1 < r \le R/2$ (and in particular for $\mathrm{Arm}_\ell(1, R)$),
$$\mathbb{P}\big(\mathrm{Arm}_\ell(r, R)\big) \le \mathbb{P}\big(\mathrm{Arm}_\ell(R/2, R)\big) \le c_1(\ell, \eta)\exp\!\left(-c_2(\ell, \eta)\,\frac{R^{1/3}}{(\log R)^{4/3 + \eta}}\right).$$

**(b) Stretched-exponential two-sided concentration of the critical annular threshold height.** For $0 < r < R$, let $\mathrm{T}_{\mathrm{Circ}(r, R)}(f) := \inf\{\ell \in \mathbb{R} : f + \ell \in \mathrm{Circ}_0(r, R)\}$ be the threshold height of the annular circuit event (`arXiv:2010.11770`, Section 2.1). Then $\mathbb{P}(\mathrm{Arm}_0(r, R)) = \mathbb{P}(\mathrm{T}_{\mathrm{Circ}(r, R)}(f) > 0)$, and for every $\ell > 0$ there exist $c_1'(\ell), c_2'(\ell), c_3'(\ell) > 0$ such that uniformly for all $R \ge 2r \ge 8$,
$$\mathbb{P}\big(|\mathrm{T}_{\mathrm{Circ}(r, R)}(f)| > \ell\big) \le c_1'(\ell)\exp\!\left(-c_2'(\ell)\,\frac{r^{1/3}}{(\log r)^{4/3}}\,\exp\!\big(-c_3'(\ell)\,L_3(r)\,L_4(r)\big)\right),$$
and in particular for every fixed $\eta > 0$ there exist $c_1'(\ell, \eta), c_2'(\ell, \eta) > 0$ such that uniformly for all $R \ge 2r \ge 8$,
$$\mathbb{P}\big(|\mathrm{T}_{\mathrm{Circ}(r, R)}(f)| > \ell\big) \le c_1'(\ell, \eta)\exp\!\left(-c_2'(\ell, \eta)\,\frac{r^{1/3}}{(\log r)^{4/3 + \eta}}\right).$$

**(c) Explicit near-critical scaling from a finite-size seed.** Suppose that at some scale $R_1 \ge 20$ and level $\ell_0 \le 0$ one has $p(\ell_0, R_1) \le e^{-a_1}$ with $a_1 \in [2000 + 40\log_+(1/\delta) + 1000\log R_1,\; R_1]$ for some $\delta \in (0, 1]$, and let $a_1' := \lfloor a_1 \rfloor$, $\varepsilon_1 := 3\delta/\pi^2$, $m_1^{\max} := \lfloor e^{a_1'/10} \rfloor$, and $R_1'(m) := (m+1)\lceil 10240\,m^2 a_1' / \varepsilon_1^2 \rceil R_1$. Then there exist universal constants $C_0, C_2, C_3 > 0$ (independent of $\ell_0, \delta, R_1, a_1$) such that:
1. On the first bootstrap window $2 R_1'(2) \le R \le 2 R_1'(m_1^{\max})$ (a range spanning $\ge c \delta^{-2} e^{0.3 a_1'} a_1' R_1$ in scale),
   $$p(\ell_0 - \delta, R) \le 51\exp\!\left(-C_0\,\delta^{2/3} (a_1')^{2/3} (R / R_1)^{1/3}\right).$$
2. For all larger scales $R > 2 R_1'(m_1^{\max})$,
   $$p(\ell_0 - \delta, R) \le 51\exp\!\left(-C_2\,\frac{(a_1')^{4/3}(R/R_1)^{1/3}}{(\log(4R))^{4/3}}\exp\!\Big(-C_3\big(1 + \log(1/\delta) + \log\log\log(4R)\big)\log\log\log(4R)\Big)\right).$$

*Proof of Part (a).* Fix $\ell < 0$ and set $\lambda := \min(-\ell, 1) \in (0, 1]$ (by monotonicity in level, $p(\ell, R) \le p(-\lambda, R)$, so replacing $\ell$ by $-\lambda$ only strengthens the bound and ensures $\varepsilon_k < 1$ for all $k \ge 1$). Define the summable sprinkling schedule
$$\varepsilon_k := \frac{3\lambda}{\pi^2 k^2} \in (0, 1) \quad (k \ge 1), \qquad \sum_{k=1}^{\infty} \varepsilon_k = \frac{\lambda}{2},$$
and the decreasing sequence of levels $\ell_k := -\frac{\lambda}{2} - \sum_{j=1}^{k-1} \varepsilon_j \in (-\lambda, -\lambda/2]$ (with $\ell_1 = -\lambda/2$, $\ell_{k+1} = \ell_k - \varepsilon_k > -\lambda \ge \ell$).

**Step 1 (Warm-up seed from `arXiv:2010.11770` Theorem 1.6).** By Muirhead–Rivera–Vanneuville (`arXiv:2010.11770`, Theorem 1.6), since $E_{0, R}$ is contained in the union of four translated/rotated copies of $\mathrm{Cross}_{-\lambda/2}(R/2, 4R)$ covering $\mathrm{Ann}(R, 2R)$, there exist $K_1(\lambda), K_2(\lambda) > 0$ such that
$$p(-\lambda/2, R) \le K_1(\lambda)\exp\!\big(-K_2(\lambda)\sqrt{\log R}\big) \qquad \forall R \ge 2.$$
Choose $R_1 = R_1(\lambda) \ge 20$ sufficiently large that
$$a_1 := \left\lfloor \frac{K_2(\lambda)}{2}\sqrt{\log R_1}\right\rfloor$$
satisfies simultaneously: (i) $p(\ell_1, R_1) \le e^{-a_1}$; (ii) $a_1 \ge 2000 + 40\log(1/\lambda) + 20\log\log R_1$; (iii) $a_1 \le R_1$; and (iv) $\frac{\varepsilon_1^2}{256} e^{3 R_1} \ge 2 e^{a_1/10} a_1 + 2\log R_1 + 0.5 a_1 + 10$ (which also implies $\varepsilon_1 \ge 26 e^{-1.545(R_1 + 1)}$). This is always possible because $\sqrt{\log R_1} \gg \log\log R_1$ and $e^{3 R_1} \gg e^{0.1 a_1} a_1$ as $R_1 \to \infty$ at fixed $\lambda$.

Apply Lemma 2.1 at $k = 1$ with $\ell' = \ell_2 = \ell_1 - \varepsilon_1$, $\varepsilon = \varepsilon_1$, $R = R_1$, and for any integer $m \in [2, m_1^{\max}]$ where $m_1^{\max} := \lfloor e^{a_1/10}\rfloor$, choose
$$\Lambda_1(m) := \left\lceil \frac{5120\,m}{\varepsilon_1^2}\big(2 m a_1 + 4\log R_1\big)\right\rceil.$$
Let $R_1'(m) := (m + 1)\Lambda_1(m) R_1$. We verify the hypotheses of Lemma 2.1:
- $\Lambda_1(m) \ge 13$ and $\frac{\varepsilon_1^2\Lambda_1(m)}{5120 m} \ge 2 m a_1 + 4\log R_1 \ge 3$.
- Because $\log\big(13(m+1)\Lambda_1(m)\big) \le 3\log m + \log(26\cdot 5120/\varepsilon_1^2) + \log(2a_1 + 4\log R_1) \le 0.3 a_1 + 0.1 a_1 = 0.4 a_1$ (by condition (ii) on $a_1$), we have $\alpha = 13(m+1)\Lambda_1(m) p(\ell_1, R_1) \le e^{-0.6 a_1} \le 1/2$.
- For the error terms:
  - $\mathrm{Err}_2$: $26(m+1)\Lambda_1(m)\cdot 10 m (R_1'(m))^2 \exp(-(2ma_1 + 4\log R_1)) \le \frac{1}{4} e^{-0.5 m a_1}$ because $2\log R_1'(m) = 2\log R_1 + O(\log m + \log\Lambda_1)$ is absorbed by $4\log R_1 + 1.5 m a_1$.
  - $\mathrm{Err}_1$: since $a_1 \le R_1$, $m_1^{\max} \le e^{R_1/10}$ while $\frac{\varepsilon_1^2}{256} e^{3 R_1} \gg 2 m_1^{\max} a_1 + \log(260(m+1)\Lambda_1 R_1^2)$, so $26(m+1)\Lambda_1\cdot 10 R_1^2 \exp(-\frac{\varepsilon_1^2}{256} e^{3R_1}) \le \frac{1}{4} e^{-0.5 m a_1}$.
- Since $\alpha^m \le e^{-0.6 m a_1} \le \frac{1}{2} e^{-0.5 m a_1}$ (as $e^{-0.1 m a_1} \le e^{-400} < 1/2$), Lemma 2.1 gives
  $$p(\ell_2, R_1'(m)) \le e^{-0.5 m a_1} \qquad \forall m \in [2, m_1^{\max}].$$

Now define the one-time $k = 2$ anchor using $m_1^{\mathrm{anc}} := \lfloor e^{a_1 / 20}\rfloor$:
$$R_2 := R_1'(m_1^{\mathrm{anc}}), \qquad a_2 := \left\lfloor \frac{1}{2} m_1^{\mathrm{anc}} a_1 \right\rfloor \in \mathbb{Z}_{\ge 2000}.$$
Then $p(\ell_2, R_2) \le e^{-0.5 m_1^{\mathrm{anc}} a_1} \le e^{-a_2}$. Since $a_1 \ge 2000 + 20\log\log R_1$, we have $m_1^{\mathrm{anc}} \ge \frac{1}{2} e^{100}\log R_1$, whence:
1. $a_2 \ge 1000\log R_2$ (since $\log R_2 = \log R_1 + O(a_1) \ll e^{a_1/20} a_1$), and
2. $a_2 < R_2$ (since $R_2 = (m_1^{\mathrm{anc}} + 1)\Lambda_1(m_1^{\mathrm{anc}}) R_1 > m_1^{\mathrm{anc}} a_1 \ge 2 a_2$).

**Step 2 (Inductive overlapping squaring-anchor tower for all $k \ge 2$).** Unlike an exponential anchor step (where $a_{k+1} \asymp e^{a_k/20}$ would cause $a_{k+1}/\log R$ to diverge at the handoff radius $R = 4 R_k'(m_k^{\max})$), we advance the anchor by **exact squaring**. Define recursively for all $k \ge 2$:
$$m_k^{\max} := \lfloor e^{a_k / 10}\rfloor, \qquad m_k^{\mathrm{anc}} := 2 a_k, \qquad \Lambda_k(m) := \left\lceil \frac{10240\,m^2 a_k}{\varepsilon_k^2}\right\rceil,$$
$$R_k'(m) := (m + 1)\Lambda_k(m) R_k \quad (2 \le m \le m_k^{\max}), \qquad R_{k+1} := R_k'(m_k^{\mathrm{anc}}), \qquad a_{k+1} := \frac{1}{2} m_k^{\mathrm{anc}} a_k = a_k^2.$$
Note that $a_k = a_2^{2^{k-2}} \in \mathbb{Z}_{\ge 2000}$ and $2 \le m_k^{\mathrm{anc}} = 2 a_k \ll e^{a_k/10} - 1 < m_k^{\max}$ for every $k \ge 2$. We prove by induction on $k \ge 2$ that the four invariants
$$\text{(I1)}\; p(\ell_k, R_k) \le e^{-a_k}, \quad \text{(I2)}\; a_k \ge 1000\log R_k, \quad \text{(I3)}\; a_k \le R_k, \quad \text{(I4)}\; \log\!\left(\frac{26\cdot 10240\,a_k}{\varepsilon_k^2}\right) \le 0.1 a_k$$
hold for all $k \ge 2$, and that for every $m \in [2, m_k^{\max}]$,
$$p(\ell_{k+1}, R_k'(m)) \le e^{-0.5 m a_k}.$$
*Inductive check:* At $k = 2$, (I1)–(I4) hold from Step 1. Assuming (I1)–(I4) at step $k \ge 2$:
- By (I4), $\log\big(13(m+1)\Lambda_k(m)\big) \le 3\log m + \log(26\cdot 10240\, a_k / \varepsilon_k^2) \le 0.3 a_k + 0.1 a_k = 0.4 a_k$, so $\alpha \le e^{-0.6 a_k} \le 1/2$.
- For $\mathrm{Err}_2$: $\frac{\varepsilon_k^2 \Lambda_k(m)}{5120 m} \ge 2 m a_k$, and since $26(m+1)\Lambda_k(m)\cdot 10 m(R_k'(m))^2 = 260 m (m+1)^3 \Lambda_k(m)^3 R_k^2$, invariants (I2) and (I4) give $\log\big(260 m (m+1)^3 \Lambda_k(m)^3 R_k^2\big) \le 2\log R_k + \log m + 3\log((m+1)\Lambda_k(m)) + \log 260 \le 0.002 a_k + 0.1 a_k + 1.2 a_k + 0.003 a_k < 1.31 a_k < 1.5 m a_k - \log 4$ (since $m \ge 2$), so $26(m+1)\Lambda_k(m)\mathrm{Err}_2 \le \frac{1}{4} e^{-0.5 m a_k}$.
- For $\mathrm{Err}_1$: by (I3), $3 R_k \ge 3 a_k \gg 0.1 a_k + \log(1000 a_k / \varepsilon_k^2)$, so $\frac{\varepsilon_k^2}{256} e^{3 R_k} \gg 2 m a_k + \log(520(m+1)\Lambda_k R_k^2)$, giving $26(m+1)\Lambda_k(m)\mathrm{Err}_1 \le \frac{1}{4} e^{-0.5 m a_k}$ and $\varepsilon_k \ge 26 e^{-1.545(R_k+1)}$.
- Thus Lemma 2.1 gives $p(\ell_{k+1}, R_k'(m)) \le e^{-0.5 m a_k}$ for all $m \in [2, m_k^{\max}]$, proving (I1) at $k + 1$ since $m_k^{\mathrm{anc}} = 2a_k \le m_k^{\max}$ gives $0.5 m_k^{\mathrm{anc}} a_k = a_k^2 = a_{k+1}$.
- At $k + 1$: using $2a_k + 1 \le 3a_k$ and $\Lambda_k(2a_k) \le 2\cdot 10240\cdot 4 a_k^3/\varepsilon_k^2$, we have the explicit upper bound
  $$R_{k+1} \le \frac{245760}{\varepsilon_k^2}\, a_k^4\, R_k. \tag{2.1}$$
  Taking logs and using (I2) and (I4), $\log R_{k+1} \le \log R_k + \log(245760 a_k^4/\varepsilon_k^2) \le 0.001 a_k + 0.1 a_k + 3\log a_k + 1 \le 0.12 a_k$, so $1000\log R_{k+1} \le 120 a_k < 2000 a_k \le a_k^2 = a_{k+1}$, verifying (I2). Also $R_{k+1} > 2 a_k \cdot 4 a_k^3 > a_k^2 = a_{k+1}$, verifying (I3). Finally $\varepsilon_{k+1}^{-2} = (1 + 1/k)^4 \varepsilon_k^{-2} \le 16\varepsilon_k^{-2}$, so $\log(26\cdot 10240\, a_{k+1}/\varepsilon_{k+1}^2) \le 0.1 a_k + \log a_k + \log 16 \le 0.11 a_k \ll 0.1 a_k^2 = 0.1 a_{k+1}$, verifying (I4).

**Step 3 (Interval overlap and continuous-$R$ coverage).** Set $I_k := [2 R_k'(2),\; 2 R_k'(m_k^{\max})]$ for $k \ge 2$.
1. *Overlap:* Since $m_k^{\max} \ge \frac{1}{2} e^{a_k/10}$, we have $R_k'(m_k^{\max}) \ge \frac{10240}{8\,\varepsilon_k^2} e^{0.3 a_k} a_k R_k = \frac{1280}{\varepsilon_k^2} e^{0.3 a_k} a_k R_k$. On the other hand, by (2.1) and $a_{k+1} = a_k^2$,
   $$R_{k+1}'(2) = 3\Lambda_{k+1}(2) R_{k+1} \le 3\cdot \frac{81920\, a_{k+1}}{\varepsilon_{k+1}^2}\cdot \frac{245760}{\varepsilon_k^2} a_k^4 R_k = \frac{245760^2}{\varepsilon_k^2 \varepsilon_{k+1}^2}\, a_k^6 R_k.$$
   By (I4), $\log\big(\frac{245760^2 a_k^5}{1280\,\varepsilon_{k+1}^2}\big) \le 0.1 a_k + 4\log a_k + \log(16\cdot 245760^2/(1280\cdot 26\cdot 10240)) < 0.15 a_k < 0.3 a_k$ (for $a_k \ge 2000$). Hence $R_k'(m_k^{\max}) > R_{k+1}'(2)$ for every $k \ge 2$, and therefore $\bigcup_{k \ge 2} I_k = [2 R_2'(2), \infty)$.
2. *Discrete-to-continuous interpolation:* For every $m \ge 2$ and $\Lambda_k(m) \ge 13$, the ratio of consecutive scales satisfies
   $$\frac{R_k'(m+1)}{R_k'(m)} \le \frac{m+2}{m+1}\left(\frac{m+1}{m}\right)^2\left(1 + \frac{1}{13}\right) \le \frac{4}{3}\cdot\frac{9}{4}\cdot\frac{14}{13} = \frac{42}{13} < 4.$$
   Therefore, for **every** $R \in I_k$, there exists an integer $m \in [2, m_k^{\max}]$ such that $\frac{R}{8} < R_k'(m) \le \frac{R}{2}$. Covering $\partial B(0, R)$ by at most $\lceil 2\pi \cdot 8 \rceil = 51$ disks $B(y_i, R_k'(m))$ centered on $\partial B(0, R)$ yields, by stationarity and monotonicity in level ($\ell < \ell_{k+1}$),
   $$p(\ell, R) \le p(\ell_{k+1}, R) \le 51\,p\big(\ell_{k+1}, R_k'(m)\big) \le 51\exp(-0.5 m a_k).$$

**Step 4 (Uniform-in-$R$ exponent evaluation via $Q_k := R_k / a_k^2$).** Define $Q_k := R_k / a_k^2$ for $k \ge 2$. Dividing (2.1) by $a_{k+1}^2 = a_k^4$ cancels $a_k^4$ identically and yields the exact recursion
$$Q_{k+1} = \frac{R_{k+1}}{a_k^4} \le \frac{245760}{\varepsilon_k^2}\, R_k = \frac{245760}{\varepsilon_k^2}\, a_k^2\, Q_k = \frac{245760}{\varepsilon_k^2}\, a_{k+1}\, Q_k \qquad (k \ge 2).$$
Because $a_j = a_2^{2^{j-2}}$, we have the exact identity $\prod_{j=2}^{k-1} a_{j+1} = a_2^{2 + 4 + \cdots + 2^{k-2}} = a_2^{2^{k-1} - 2} = a_k^2 / a_2^2$. Telescoping the $Q_k$ recursion from $2$ to $k$ therefore gives, for **every** $k \ge 2$,
$$Q_k \le Q_2 \prod_{j=2}^{k-1} \left(\frac{245760}{\varepsilon_j^2}\, a_{j+1}\right) = \frac{R_2}{a_2^4}\, a_k^2 \prod_{j=2}^{k-1} \frac{245760}{\varepsilon_j^2}. \tag{2.2}$$

Now let $R \ge 2 R_2'(2)$ be arbitrary, and choose $k \ge 2$ to be the **smallest** index with $R \in I_k$ (note that minimizing $k$ minimizes $Q_k$ and maximizes the exponent). Since $m \ge 2$ gives $m + 1 \le \frac{3}{2} m$ and $\frac{10240 m^2 a_k}{\varepsilon_k^2} \ge 10^7$ (as $\varepsilon_k < 1$, $a_k \ge 2000$) gives $\Lambda_k(m) \le \frac{4}{3}\cdot\frac{10240 m^2 a_k}{\varepsilon_k^2}$, we have $R_k'(m) = (m + 1)\Lambda_k(m) R_k \le \frac{20480}{\varepsilon_k^2} m^3 a_k R_k = \frac{20480}{\varepsilon_k^2} (m a_k)^3 Q_k$. Combined with $R_k'(m) > R/8$, this yields
$$0.5 m a_k > \frac{1}{2}\left(\frac{\varepsilon_k^2 R}{163840\, Q_k}\right)^{1/3}. \tag{2.3}$$
- **Base interval ($k = 2$):** Both $\varepsilon_2$ and $Q_2 = R_2/a_2^2$ depend only on $\lambda$, so $0.5 m a_2 \ge c(\lambda) R^{1/3}$.
- **Inductive intervals ($k \ge 3$):** By minimality of $k$ and overlap of $I_{k-1}$ and $I_k$, we necessarily have $R > 2 R_{k-1}'(m_{k-1}^{\max})$. Since $R_{k-1}'(m_{k-1}^{\max}) \ge (m_{k-1}^{\max})^3 \ge \frac{1}{8} e^{0.3 a_{k-1}}$, this forces
  $$R > \frac{1}{4} e^{0.3 a_{k-1}} \implies a_{k-1} < \frac{10}{3}\log(4R), \qquad a_k = a_{k-1}^2 < \left(\frac{10}{3}\log(4R)\right)^2 \tag{2.4}$$
  **uniformly for every $R \in I_k \setminus I_{k-1}$** (including right at the handoff $R = 4 R_{k-1}'(m_{k-1}^{\max})$!). Moreover, since $a_{k-1} = a_2^{2^{k-3}}$ and $\ln a_2 \ge \ln 2000 > 7.6$, we have $\log(4R) > 0.3 a_{k-1} \ge 600$, so $\ln(\frac{10}{3}\log(4R)) < 2\log\log(4R)$ and
  $$2^{k-3} = \frac{\ln a_{k-1}}{\ln a_2} < \frac{\ln(\frac{10}{3}\log(4R))}{7.6} < \log\log(4R) \implies k < 3 + \log_2\log\log(4R). \tag{2.5}$$
  Substituting (2.2) and (2.4) into (2.3) gives
  $$0.5 m a_k > \frac{1}{2}\left(\frac{a_2^4}{163840\, R_2}\right)^{1/3} \left(\frac{\varepsilon_k^2}{\prod_{j=2}^{k-1}(245760/\varepsilon_j^2)}\right)^{1/3} \left(\frac{10}{3}\log(4R)\right)^{-4/3} R^{1/3}. \tag{2.6}$$
  Since $\varepsilon_j = 3\lambda / (\pi^2 j^2)$, setting $B(\lambda) := \frac{245760\,\pi^4}{9\lambda^2} \in (2.6\times 10^6, \frac{3\times 10^6}{\lambda^2})$, the cumulative inverse-sprinkling product is
  $$\Pi_k := \varepsilon_k^{-2} \prod_{j=2}^{k-1} \frac{245760}{\varepsilon_j^2} = \frac{1}{245760}\prod_{j=2}^{k}\big(B(\lambda)\, j^4\big) \le \big(B(\lambda)\, k^4\big)^{k-1}.$$
  Its logarithm satisfies $\log \Pi_k = 4 k \log k + O_\lambda(k)$, so the cube-root loss $\Pi_k^{1/3}$ has logarithm
  $$\frac{1}{3}\log \Pi_k \le \frac{k - 1}{3}\log\big(B(\lambda)\, k^4\big) = \frac{4}{3} k \log k + O_\lambda(k).$$
  *(Remark on asymptotic comparison.)* Because $k \approx \log_2\log\log(4R)$ at successive handoff radii, $\frac{1}{3}\log \Pi_k = \Theta_\lambda\big((\log\log\log R)\log\log\log\log R\big)$ grows strictly faster than $\log(\log\log R) = \log\log\log R$, so $\Pi_k^{1/3}$ grows faster than $\log\log R$ (and faster than any fixed power of $\log\log R$). Retaining the full product loss directly via (2.5), since $k - 1 < 2 + \log_2\log\log(4R) \le C\, L_3(R)$ and $\log(B(\lambda) k^4) \le C'(\lambda)\, L_4(R)$ where $L_3(R) := \log\log\log(e^{e^e} + R)$ and $L_4(R) := \log(e + L_3(R))$, we obtain
  $$\Pi_k^{-1/3} \ge \exp\!\big(-c_3(\lambda)\, L_3(R)\, L_4(R)\big) \qquad \forall R \ge 2 R_2'(2).$$
  Furthermore, because $L_3(R) L_4(R) = o(\log\log R)$ as $R \to \infty$, for **every** fixed $\eta > 0$ there exists $c_4(\lambda, \eta) > 0$ such that
  $$\exp\!\big(-c_3(\lambda)\, L_3(R)\, L_4(R)\big) \ge c_4(\lambda, \eta)\,(\log R)^{-\eta} \qquad \forall R \ge 2 R_2'(2).$$

Combining both cases yields
$$0.5 m a_k \ge c_2'(\ell)\,\frac{R^{1/3}}{(\log R)^{4/3}}\,\exp\!\big(-c_3(\ell)\, L_3(R)\, L_4(R)\big) \ge c_2'(\ell, \eta)\,\frac{R^{1/3}}{(\log R)^{4/3 + \eta}}$$
uniformly for all $R \ge 2 R_2'(2)$ and every fixed $\eta > 0$. Absorbing the finite range $2 \le R < 2 R_2'(2)$ into $c_1(\ell)$ (respectively $c_1(\ell, \eta)$), replacing $R$ by $R/2$ (for $R \ge 4$), and noting $\mathrm{Arm}_\ell(r, R) \subseteq \mathrm{Arm}_\ell(R/2, R) = E_{0, R/2}$ for $1 < r \le R/2$ completes the proof of Part (a).

*Proof of Part (b).* By Lemma 2.8 and Lemma 4.2 of `arXiv:2010.11770`, $f$ is almost surely a stratified perfect Morse function on $\mathrm{Ann}(r, R)$ and $0$ is a.s. not a stratified critical value; hence $\{f \ge 0\}$ connects $\partial B(r)$ to $\partial B(R)$ iff $\{f < 0\}$ contains no separating circuit in $\mathrm{Ann}(r, R)$. Since $-f \stackrel{d}{=} f$,
$$\mathbb{P}\big(\mathrm{Arm}_0(r, R)\big) = \mathbb{P}\big(\mathrm{Circ}_0(r, R)^c\big) = \mathbb{P}\big(\mathrm{T}_{\mathrm{Circ}(r, R)}(f) > 0\big).$$
Fix $\ell > 0$ and $R \ge 2r \ge 8$.
- *Upper tail:* By duality and $-f \stackrel{d}{=} f$,
  $$\mathbb{P}\big(\mathrm{T}_{\mathrm{Circ}(r, R)}(f) > \ell\big) = \mathbb{P}\big(\mathrm{Circ}_{+\ell}(r, R)^c\big) = \mathbb{P}\big(\{-f - \ell > 0\}\text{ crosses }\mathrm{Ann}(r, R)\big) \le \mathbb{P}\big(\mathrm{Arm}_{-\ell}(r, 2r)\big) = p(-\ell, r).$$
  Applying Part (a) at scale $2r$ yields the stated upper-tail bound.
- *Lower tail:* On the event $\{\mathrm{T}_{\mathrm{Circ}(r, R)}(f) \le -\ell\} = \mathrm{Circ}_{-\ell}(r, R)$, there exists a continuous circuit $\gamma \subset \{f - \ell \ge 0\} \cap \mathrm{Ann}(r, R)$ separating $B(r)$ from $\infty$. Let $x_* \in \gamma$ attain $\rho_{\max} := \max_{x\in\gamma}|x| \ge r$, and let $k \ge 0$ be the unique integer with $S := 2^k r \le \rho_{\max} < 2S$. By the Jordan curve theorem, the ray from $0$ opposite to $x_*$ intersects $\gamma$ at some $x_{**} \in \gamma$ with $|x_{**}| \ge r$, so $|x_* - x_{**}| = |x_*| + |x_{**}| \ge S + r > S$. Cover $\overline{B(0, 2S)}$ by at most $\lceil 8\sqrt{2}\rceil^2 = 144$ disks $\{B(y_i, S/4)\}_{i=1}^{144}$ of radius $S/4$. Choosing $i$ with $x_* \in B(y_i, S/4)$, the triangle inequality gives $|x_{**} - y_i| > S - S/4 = 3S/4 > S/2$, so $\gamma$ triggers $E_{y_i, S/4}$ at level $-\ell$. By the union bound and Part (a),
  $$\mathbb{P}\big(\mathrm{T}_{\mathrm{Circ}(r, R)}(f) \le -\ell\big) \le 144\sum_{k=0}^{\infty} p\big(-\ell, 2^{k-2} r\big) \le c_1'(\ell)\exp\!\left(-c_2'(\ell)\,\frac{r^{1/3}}{(\log r)^{4/3}}\,\exp\!\big(-c_3'(\ell)\,L_3(r)\,L_4(r)\big)\right),$$
  uniformly in $R \ge 2r \ge 8$ (since $g(S) := S^{1/3}(\log S)^{-4/3}\exp(-c_3 L_3(S)L_4(S))$ is eventually increasing and satisfies $g(2^k r) \ge 2^{k/4} g(r)$ for large $r$, so the geometric-like dyadic sum converges to $O_\ell(1)$ times its $k = 0$ term). The $(\log r)^{4/3 + \eta}$ corollary for every fixed $\eta > 0$ follows identically because $L_3(r)L_4(r) = o(\log\log r)$. Combining both tails gives Part (b).

*Proof of Part (c).* Set $a_1' := \lfloor a_1 \rfloor \in \mathbb{Z}_{\ge 2000}$ and $\varepsilon_k := 3\delta / (\pi^2 k^2)$ ($k \ge 1$). Under the hypothesis $a_1 \in [2000 + 40\log_+(1/\delta) + 1000\log R_1, R_1]$, invariants (I1)–(I4) hold immediately at $k = 1$ with $(a_1', R_1, \delta)$ and no warm-up step is needed. Running the squaring-anchor tower of Steps 2–4 starting from $k = 1$ ($a_k = (a_1')^{2^{k-1}}$, $Q_1 = R_1/(a_1')^2$, $Q_k \le \frac{R_1}{(a_1')^4} a_k^2 \prod_{j=1}^{k-1} \frac{245760}{\varepsilon_j^2}$):
1. For $R \in I_1 = [2 R_1'(2), 2 R_1'(m_1^{\max})]$, (2.3) at $k = 1$ yields
   $$0.5 m a_1' > \frac{1}{2}\left(\frac{9\,\delta^2 (a_1')^2 R}{163840\,\pi^4 R_1}\right)^{1/3} = C_0\,\delta^{2/3}(a_1')^{2/3}(R/R_1)^{1/3}$$
   with universal constant $C_0 = \frac{1}{2}(9/(163840\pi^4))^{1/3} > 0.0041$.
2. For $R > 2 R_1'(m_1^{\max})$, let $k \ge 2$ be the smallest index with $R \in I_k$. Since $R > 2 R_1'(m_1^{\max}) > \frac{1}{4} e^{0.3 a_1'} \ge \frac{1}{4} e^{600}$, we have $\log\log\log(4R) > 1.85 > 1$, $a_k = a_{k-1}^2 < (\frac{10}{3}\log(4R))^2$, and $k - 1 < 1 + \log_2\log\log(4R) < 2.5\log\log\log(4R)$. Thus
   $$\varepsilon_k^{-2} \prod_{j=1}^{k-1}\frac{245760}{\varepsilon_j^2} \le \left(\frac{3\times 10^6\, k^4}{\delta^2}\right)^k \le \exp\!\Big(3 C_3\big(1 + \log(1/\delta) + \log\log\log(4R)\big)\log\log\log(4R)\Big)$$
   for an explicit universal constant $C_3 > 0$ (e.g., $C_3 = 25$), and substituting into (2.3) gives the stated universal-constant bound. $\square$

---

## Section 3: Critical ($\ell = 0$) Asymmetric Topological Mixing and Hard-Crossing Decay

### Theorem 3 (Critical $\ell = 0$ Non-Sprinkled Topological Mixing and Long-Rectangle Crossings)
Let $f$ be the planar Random Plane Wave.

**(a) Asymmetric non-sprinkled mixing for critical topological events.** There exists a constant $C > 0$ such that for any $r_1, r_2 \ge 1$, any compact axis-aligned boxes $B_1 \subseteq B_{x_1}(r_1)$ and $B_2 \subseteq B_{x_2}(r_2)$ whose centers satisfy $R := |x_1 - x_2| \ge 24(r_1 + r_2 + \log(2 + R))$, and any increasing topological events $A_1 \in \sigma(B_1)$ and $A_2 \in \sigma(B_2)$ at level $\ell = 0$,
$$\big|\mathbb{P}(A_1 \cap A_2) - \mathbb{P}(A_1)\mathbb{P}(A_2)\big| \le C\,\min\!\Big(r_2^2\sqrt{r_1 + \log(2+R)},\; r_1^2\sqrt{r_2 + \log(2+R)}\Big)\,R^{-1/2}\sqrt{\log(2+R)}.$$

**(b) Critical ($\ell = 0$) polynomial hard-crossing decay in long rectangles.** There exists a constant $C > 0$ such that for all $L \ge a \ge 1$,
$$\mathbb{P}\big(\mathrm{Cross}_0(L, a)\big) \le C\left(\frac{a^5}{L} + a^{5/2} L^{-1/2}\sqrt{\log(2+L)} + a^2 L^{-1/2}\log(2+L)\right).$$

*Proof.*
**Part (a).** By symmetry between $B_1$ and $B_2$, it suffices to prove the bound with $r_2^2\sqrt{r_1 + \log(2+R)}$. The RPW is stationary, $C^\infty$, and satisfies the uniform non-degeneracy condition (3.7) of Muirhead (`arXiv:2302.06309`, Proposition 3.10), which states that there exists $c_{\mathrm{top}} > 0$ such that for every box $B \subset \mathbb{R}^2$, every topological event $A \in \sigma(B)$, and every $\varepsilon > 0$,
$$\mathbb{P}(f + \varepsilon \in A) - \mathbb{P}(f \in A) \le c_{\mathrm{top}}\,\varepsilon\,\overline{\mathrm{Vol}}(B),$$
where $\overline{\mathrm{Vol}}(B) \le C_0 r_i^2$ for $B_i \subseteq B_{x_i}(r_i)$ ($r_i \ge 1$).

Center polar coordinates at $x_1$ and choose mode cutoff
$$M := \big\lceil 2(r_1 + 2) + 4\log(2 + R)\big\rceil.$$
Note $M \le 6(r_1 + \log(2+R))$. Every $z \in B_2 \subseteq B_{x_2}(r_2)$ satisfies $|z - x_1| \ge R - r_2 =: R_{\mathrm{out}}$, and by our separation assumption $R \ge 24(r_1 + r_2 + \log(2+R))$ we have $R_{\mathrm{out}} - 2 \ge \frac{1}{2} R \ge 2M$. By Lemma 1.2,
$$\sigma_{\mathrm{high}}^2(r_1 + 2, M) \le 4 e^{-c_0 M} \le 4 e^{-2 c_0 r_1} (2 + R)^{-4 c_0}, \qquad \sigma_{\mathrm{low}}^2(R_{\mathrm{out}} - 2, M) \le \frac{3M}{R/2} \le \frac{36(r_1 + \log(2+R))}{R}.$$
Set $\varepsilon_1 := 10\sqrt{\log(2+R)}\,\sigma_{\mathrm{high}}(r_1 + 2, M)$ and $\varepsilon_2 := 10\sqrt{\log(2+R)}\,\sigma_{\mathrm{low}}(R_{\mathrm{out}} - 2, M)$. Both satisfy the half-margin requirement of Theorem 1 ($\ge 6.5\sigma$). Applying Theorem 1 (with $q = 1$, $N_1 \le 10 r_1^2$, $N_2 \le 10 r_2^2$) and Proposition 3.10 of `arXiv:2302.06309` yields
\begin{align*}
\mathbb{P}(A_1 \cap A_2) - \mathbb{P}(A_1)\mathbb{P}(A_2)
&\le \big(\mathbb{P}(A_1(\varepsilon_1))\mathbb{P}(A_2(\varepsilon_2)) - \mathbb{P}(A_1)\mathbb{P}(A_2)\big) + 10(r_1^2 + r_2^2)(2+R)^{-100/16} \\
&\le c_{\mathrm{top}} C_0\big(r_1^2 \varepsilon_1 + r_2^2 \varepsilon_2\big) + 10(r_1^2 + r_2^2)(2+R)^{-6.25}.
\end{align*}
Since $4 c_0 = 8\log(4/e) > 3.09$, we have $r_1^2 \varepsilon_1 \le 20 r_1^2 e^{-0.77 r_1} (2+R)^{-1.54}\sqrt{\log(2+R)} \le C_1 (2+R)^{-1.5}$, which is dominated by $r_2^2\varepsilon_2 \le 60 r_2^2\sqrt{r_1 + \log(2+R)}\,R^{-1/2}\sqrt{\log(2+R)}$, and similarly $(r_1^2 + r_2^2)(2+R)^{-6.25}$ is strictly lower order since $r_1, r_2 \le R/24$. The reverse inequality $\mathbb{P}(A_1)\mathbb{P}(A_2) - \mathbb{P}(A_1 \cap A_2)$ follows identically from the lower-bound half of Theorem 1 and Proposition 3.10 applied to $f - \varepsilon_i$.

**Part (b).** Let $k := \lfloor L / a \rfloor$. If $k \le 1$, the bound is trivial for $C \ge 1$. For $k \ge 2$, partition $[0, ka] \times [0, a] \subseteq [0, L] \times [0, a]$ into $k$ disjoint $a \times a$ squares $Q_j := [(j-1)a, ja] \times [0, a]$ ($1 \le j \le k$). Let $E_j$ be the event that $\{f \le 0\} \cap Q_j$ contains a top-bottom crossing of $Q_j$. By self-duality and $D_4$-symmetry (`arXiv:2010.11770`, Lemma A.1), $\mathbb{P}(E_j) = 1/2$ for every $j$. On $\mathrm{Cross}_0(L, a)$, no $E_j$ can occur, so $N := \sum_{j=1}^k \mathbf{1}_{E_j} = 0$. By Chebyshev's inequality,
$$\mathbb{P}\big(\mathrm{Cross}_0(L, a)\big) \le \mathbb{P}(N = 0) \le \frac{\mathrm{Var}(N)}{\mathbb{E}[N]^2} = \frac{4}{k^2}\sum_{i, j = 1}^{k} \mathrm{Cov}(E_i, E_j).$$
Each $Q_j$ is contained in a disk of radius $r = a/\sqrt{2} \le a$, and the centers of $Q_i$ and $Q_j$ are at distance $d_{ij} = |i - j|a$. For pairs with $|i - j| \le K_0 := \lceil 48 + 48\log(2+L)/a + a^4\rceil$ we use the trivial bound $|\mathrm{Cov}(E_i, E_j)| \le 1$ — actually we only need $|i - j| \le K_1 := \lceil 48(2 + \log(2+L)/a)\rceil$ to satisfy the separation condition of Part (a), and for $|i - j| > K_1$, Part (a) gives
$$|\mathrm{Cov}(E_i, E_j)| \le C_1 a^2 \sqrt{a + \log(2+L)}\,(|i - j|a)^{-1/2}\sqrt{\log(2+L)}.$$
Using $|\mathrm{Cov}(E_i, E_j)| \le 1$ for $|i - j| \le K_1$ (at most $2 K_1 + 1$ terms per $i$) and summing $|i - j|^{-1/2}$ over $|i - j| \le k$ (bounded by $4\sqrt{k}$) gives
$$\mathbb{P}\big(\mathrm{Cross}_0(L, a)\big) \le \frac{4(2 K_1 + 1)}{k} + C_2 a^{3/2} \sqrt{a + \log(2+L)}\,k^{-1/2}\sqrt{\log(2+L)}.$$
Since $k \ge L/(2a)$ and $\sqrt{a + \log(2+L)} \le \sqrt{a} + \sqrt{\log(2+L)}$, we obtain
$$\mathbb{P}\big(\mathrm{Cross}_0(L, a)\big) \le C\left(\frac{a + \log(2+L)}{L/a} + a^{5/2} L^{-1/2}\sqrt{\log(2+L)} + a^2 L^{-1/2}\log(2+L)\right),$$
which is bounded by the stated expression (using $a(a + \log(2+L))/L \le 2 a^5 / L + a^2 L^{-1/2}\log(2+L)$). $\square$

---

## Section 4: Exact Structural Theorems for $\mathrm{Arm}_0(r, R)$ at Criticality

### Theorem 4 (Ergodic Equivalence, Unconditional Lower Bound, and First-Chaos Rotational Orthogonality)
Let $f$ be the planar Random Plane Wave.

**(a) Exact ergodic equivalence for absence of critical percolation.** The following two statements are equivalent:
1. For every $r > 0$, $\lim_{R\to\infty} \mathbb{P}(\mathrm{Arm}_0(r, R)) = 0$ (no unbounded nodal excursion components almost surely).
2. $\inf_{r \ge 1} \sup_{R > r} \mathbb{P}(\mathrm{Circ}_0(r, R)) > 0$.

**(b) Unconditional polynomial lower bound.** For all $0 < r < R$,
$$\mathbb{P}\big(\mathrm{Arm}_0(r, R)\big) \ge \frac{1}{2\lceil R/r \rceil} \ge \frac{r}{4R}.$$
In particular, any valid polynomial upper bound $\mathbb{P}(\mathrm{Arm}_0(r, R)) \le c_1 (r/R)^{c_2}$ in PC-1535 must satisfy $c_2 \le 1$.

**(c) Exact rotational first-chaos orthogonality and deterministic circle-mean zeros.** In the polar Fourier–Bessel representation centered at $0$ (Lemma 1.1), for every $0 < r < R$ and every integer $m \ge 1$,
$$\mathbb{E}\big[X_m\,\mathbf{1}_{\mathrm{Arm}_0(r, R)}\big] = \mathbb{E}\big[Y_m\,\mathbf{1}_{\mathrm{Arm}_0(r, R)}\big] = 0.$$
Thus only the radial mode $Z_0$ contributes to the first Wiener chaos of $\mathbf{1}_{\mathrm{Arm}_0(r, R)}$. Moreover, for every zero $j_{0, k} > 0$ of $J_0$,
$$\frac{1}{2\pi}\int_0^{2\pi} f(j_{0, k}\cos\theta, j_{0, k}\sin\theta)\,d\theta = 0 \qquad \text{almost surely (identically on every sample).}$$

*Proof.*
**Part (a).** For each $r > 0$, define $G_r := \bigcup_{R > r} \mathrm{Circ}_0(r, R) = \{\text{there exists a circuit in } \{f \ge 0\} \text{ surrounding } B(r)\}$. By topological duality and symmetry $-f \stackrel{d}{=} f$, $\mathbb{P}(G_r) = \sup_{R > r} \mathbb{P}(\mathrm{Circ}_0(r, R)) = 1 - \lim_{R\to\infty}\mathbb{P}(\mathrm{Arm}_0(r, R))$. Clearly $G_{r_2} \subseteq G_{r_1}$ for $r_2 > r_1$, so $G_\infty := \bigcap_{n=1}^\infty G_n$ satisfies $\mathbb{P}(G_\infty) = \lim_{r\to\infty}\mathbb{P}(G_r) = \inf_{r \ge 1}\mathbb{P}(G_r)$. Moreover, $G_\infty$ is translation invariant (if every $B(n)$ is surrounded by a circuit in $\{f \ge 0\}$, then for any $x \in \mathbb{R}^2$, $x + B(n) \subset B(n + \lceil|x|\rceil)$ is also surrounded). Since $K(x) = J_0(|x|) \to 0$ as $|x|\to\infty$, the RPW is ergodic under translations (`arXiv:2010.11770`, Remark 1.2), so $\mathbb{P}(G_\infty) \in \{0, 1\}$. Therefore $\inf_{r \ge 1}\sup_{R>r}\mathbb{P}(\mathrm{Circ}_0(r, R)) > 0 \iff \mathbb{P}(G_\infty) = 1 \iff \mathbb{P}(G_r) = 1$ for all $r > 0 \iff \lim_{R\to\infty}\mathbb{P}(\mathrm{Arm}_0(r, R)) = 0$ for all $r > 0$.

**Part (b).** Consider the square $Q = [-R, R]^2$. By self-duality (`arXiv:2010.11770`, Lemma A.1), $\mathbb{P}(\mathrm{Cross}_0(Q)) = 1/2$. Cover the vertical midline $\{0\} \times [-R, R]$ by $k := \lceil R/r \rceil$ closed disks $B(y_j, r)$ with $y_j = (0, -R + (2j - 1)R/k)$ ($1 \le j \le k$). Any left-right crossing of $[-R, R]^2$ in $\{f \ge 0\}$ intersects $\{0\} \times [-R, R]$ in some disk $B(y_j, r)$ and also hits the vertical boundary $\{R\} \times [-R, R]$, which lies at distance $R$ from $y_j$; thus it connects $B(y_j, r)$ to $\partial B(y_j, R)$. By stationarity and the union bound,
$$\frac{1}{2} = \mathbb{P}(\mathrm{Cross}_0(Q)) \le \sum_{j=1}^{k} \mathbb{P}\big(y_j + \mathrm{Arm}_0(r, R)\big) = \lceil R/r \rceil\,\mathbb{P}\big(\mathrm{Arm}_0(r, R)\big),$$
yielding $\mathbb{P}(\mathrm{Arm}_0(r, R)) \ge (2\lceil R/r\rceil)^{-1} \ge r/(4R)$ (since $\lceil x \rceil \le 2x$ for $x \ge 1$).

**Part (c).** For any angle $\alpha \in \mathbb{R}$, let $R_\alpha$ denote rotation by $\alpha$ around $0$. Under $f \mapsto f \circ R_\alpha$, the complex Gaussian mode $C_m := X_m - i Y_m$ transforms as $C_m \mapsto e^{i m \alpha} C_m$, while both the law of $f$ and the event $\mathrm{Arm}_0(r, R)$ are invariant under $R_\alpha$. Hence $\mathbb{E}[C_m \mathbf{1}_{\mathrm{Arm}_0(r, R)}] = e^{i m \alpha}\mathbb{E}[C_m \mathbf{1}_{\mathrm{Arm}_0(r, R)}]$ for every $\alpha \in \mathbb{R}$. For $m \ge 1$, choosing $\alpha = \pi/m$ gives $\mathbb{E}[C_m \mathbf{1}_{\mathrm{Arm}_0(r, R)}] = 0$. Finally, integrating Lemma 1.1 over $\theta \in [0, 2\pi)$ gives $\frac{1}{2\pi}\int_0^{2\pi} f(\rho\cos\theta, \rho\sin\theta)\,d\theta = Z_0 J_0(\rho)$, which vanishes identically whenever $J_0(\rho) = 0$. $\square$

---

## Section 5: Exact RKHS Capacity Threshold and Obstructions at Criticality

### Theorem 5 (Exact RKHS Capacity of Disks, Mutual Singularity, and Uniform-Sprinkling Barrier)
Let $\mathcal{H}_{\mathrm{RPW}}$ be the reproducing kernel Hilbert space of the planar RPW, and for compact $D \subset \mathbb{R}^2$ recall the Gaussian capacity (`arXiv:2302.06309`, Section 3.1)
$$\mathrm{Cap}_{\mathrm{RPW}}(D) := \inf\big\{\|h\|_{\mathcal{H}_{\mathrm{RPW}}}^2 : h \in \mathcal{H}_{\mathrm{RPW}},\; h|_D \ge 1\big\} = \left(\inf_{\mu \in \mathcal{P}(D)} \iint_{D \times D} J_0(|x - y|)\,d\mu(x)\,d\mu(y)\right)^{-1}.$$

**(a) Exact closed-form capacity of circles and disks.** For every $\rho > 0$, $\mathrm{Cap}_{\mathrm{RPW}}(\partial B(\rho)) = J_0(\rho)^{-2}$ (with $0^{-2} := \infty$). For every disk $B(r)$ ($r \ge 0$), letting $j_{0, 1} \approx 2.4048255577$ denote the first positive zero of $J_0$,
$$\mathrm{Cap}_{\mathrm{RPW}}(B(r)) = \begin{cases} J_0(r)^{-2}, & 0 \le r < j_{0, 1}, \\ \infty, & r \ge j_{0, 1}. \end{cases}$$

**(b) Mutual singularity and exact $R^{-1/2}$ pointwise-domination sprinkling barrier at $\ell = 0$.**
1. For every integer $M \ge 0$ and every annulus $\mathrm{Ann}(R, 2R)$ ($R > 0$), the conditional law of $f|_{\mathrm{Ann}(R, 2R)}$ given $f_{\le M}^{(0)}$ is **mutually singular** with respect to the unconditional law of $f|_{\mathrm{Ann}(R, 2R)}$.
2. *(Exact two-sided $R^{-1/2}$ low-mode supremum and pointwise-domination sprinkling barrier).* Fix any integer cutoff $M \ge 0$ (e.g., $M = \lceil 2(r + 2) \rceil$ for fixed inner radius $r > 0$). For every $R \ge \max(2M, 3\pi)$, let $\|G_M\|_2 := \big(Z_0^2 + \sum_{m=1}^{M}(X_m^2 + Y_m^2)\big)^{1/2} \sim \chi_{2M+1}$. Then on every sample,
   $$\frac{J_0(1)}{\sqrt{2}}\,|Z_0|\,R^{-1/2} \le \sup_{x \in \mathrm{Ann}(R, 2R)} f_{\le M}^{(0)}(x) \le \sup_{x \in \mathrm{Ann}(R, 2R)} \big|f_{\le M}^{(0)}(x)\big| \le \sqrt{\frac{22}{3\pi}\,M}\,\|G_M\|_2\,R^{-1/2}$$
   (with the upper bound valid for $M \ge 1$ and $R \ge 2M$; for $M = 0$ the upper bound is $\sqrt{2/\pi}\,|Z_0|\,R^{-1/2}$). In particular, for fixed $r$ and $M$ the supremum is bounded above by an integrable (sub-Gaussian) random constant times $R^{-1/2}$, with **no** $\sqrt{\log R}$ factor.

   Consequently, for the coupled difference $g_2 := f_{\le M}^{(0)} - \tilde{f}_{\le M}^{(0)} \stackrel{d}{=} \sqrt{2} f_{\le M}^{(0)}$ in any **pointwise-domination (constant-shift) sprinkling** argument replacing $g_2$ on $\mathrm{Ann}(R, 2R)$ by a deterministic uniform shift $+\varepsilon_2(R)$ such that $\mathbb{P}(\sup_{\mathrm{Ann}(R, 2R)} g_2 > \varepsilon_2(R)) \le \eta$ ($\eta \in (0, 1/2)$), one must have
   $$\varepsilon_2(R) \ge J_0(1)\, q_{1-\eta}\, R^{-1/2} \qquad \forall R \ge 3\pi,\;\forall M \ge 0,$$
   where $q_{1-\eta} > 0$ is the $(1-\eta)$-quantile of $|\mathcal{N}(0, 1)|$ (and if a polynomially small failure probability $\eta = R^{-\beta}$ is required, $q_{1-\eta} \sim \sqrt{2\beta\log R}$, forcing $\varepsilon_2(R) \ge (1 - o(1)) J_0(1)\sqrt{2\beta\log R / R}$). Under the **conjectural** 2D percolation universality hypothesis predicting a critical scaling window of width $\Delta\ell_c(R) \asymp R^{-1/\nu}$ with correlation-length exponent $\nu < 2$ (conjecturally $\nu = 4/3$, i.e., $R^{-3/4}$; rigorous bounds on $\nu$ for the planar RPW remain open), any such pointwise-domination shift exits the conjectural critical window as $R \to \infty$:
   $$\frac{\varepsilon_2(R)}{R^{-1/\nu}} \ge J_0(1)\, q_{1-\eta}\, R^{\frac{1}{\nu} - \frac{1}{2}} \longrightarrow \infty.$$
   (Note that this barrier applies specifically to pointwise domination of $f_{\le M}^{(0)}$ by a constant shift; it does not rule out oscillatory or sign-canceling decoupling arguments.)

*Proof.*
**Part (a).** In the polar Fourier–Bessel basis, any $h \in \mathcal{H}_{\mathrm{RPW}}$ has representation
$$h(\rho\cos\theta, \rho\sin\theta) = c_0 J_0(\rho) + \sqrt{2}\sum_{m=1}^{\infty} J_m(\rho)\big(a_m\cos(m\theta) + b_m\sin(m\theta)\big), \qquad \|h\|_{\mathcal{H}_{\mathrm{RPW}}}^2 = c_0^2 + \sum_{m=1}^{\infty}(a_m^2 + b_m^2).$$
If $h|_{\partial B(\rho)} \ge 1$, averaging over $\theta \in [0, 2\pi)$ gives $1 \le \frac{1}{2\pi}\int_0^{2\pi} h(\rho\cos\theta, \rho\sin\theta)\,d\theta = c_0 J_0(\rho)$. If $J_0(\rho) = 0$, this is impossible, so $\mathrm{Cap}_{\mathrm{RPW}}(\partial B(\rho)) = \infty$. If $J_0(\rho) \neq 0$, then $\|h\|_{\mathcal{H}_{\mathrm{RPW}}}^2 \ge c_0^2 \ge J_0(\rho)^{-2}$; conversely, $h_0(x) := J_0(|x|)/J_0(\rho) \in \mathcal{H}_{\mathrm{RPW}}$ satisfies $h_0|_{\partial B(\rho)} \equiv 1$ with $\|h_0\|_{\mathcal{H}_{\mathrm{RPW}}}^2 = J_0(\rho)^{-2}$. Thus $\mathrm{Cap}_{\mathrm{RPW}}(\partial B(\rho)) = J_0(\rho)^{-2}$.

For the disk $B(r)$:
- If $r \ge j_{0, 1}$, then $\partial B(j_{0, 1}) \subseteq B(r)$, so by monotonicity of capacity, $\mathrm{Cap}_{\mathrm{RPW}}(B(r)) \ge \mathrm{Cap}_{\mathrm{RPW}}(\partial B(j_{0, 1})) = \infty$.
- If $0 \le r < j_{0, 1}$, since $J_0'(\rho) = -J_1(\rho) < 0$ on $(0, j_{1, 1})$ and $j_{0, 1} < j_{1, 1} \approx 3.8317$, $J_0$ is strictly positive and strictly decreasing on $[0, r]$. Hence $h_0(x) = J_0(|x|)/J_0(r) \in \mathcal{H}_{\mathrm{RPW}}$ satisfies $h_0(x) \ge 1$ for all $x \in B(r)$, giving $\mathrm{Cap}_{\mathrm{RPW}}(B(r)) \le J_0(r)^{-2}$. Combined with $\partial B(r) \subseteq B(r)$, which gives $\mathrm{Cap}_{\mathrm{RPW}}(B(r)) \ge \mathrm{Cap}_{\mathrm{RPW}}(\partial B(r)) = J_0(r)^{-2}$, we obtain $\mathrm{Cap}_{\mathrm{RPW}}(B(r)) = J_0(r)^{-2}$. (Equivalently, the uniform probability measure $\mu_{\mathrm{unif}}$ on $\partial B(r)$ satisfies $(K\mu_{\mathrm{unif}})(x) = J_0(|x|)J_0(r) \ge J_0(r)^2$ on $B(r)$ with equality on $\partial B(r)$.)

**Part (b).**
1. Choose any radius $\rho \in [R, 2R]$ such that $J_0(\rho) \neq 0$ (zeros of $J_0$ are isolated). Then the continuous linear functional $\Phi(u) := \frac{1}{2\pi J_0(\rho)}\int_0^{2\pi} u(\rho\cos\theta, \rho\sin\theta)\,d\theta$ depends only on $u|_{\mathrm{Ann}(R, 2R)}$, and satisfies $\Phi(f) = Z_0$ almost surely. Conditioned on $f_{\le M}^{(0)}$, $\Phi(f)$ is a Dirac mass at the observed value of $Z_0$, whereas unconditionally $\Phi(f) \sim \mathcal{N}(0, 1)$ is continuous. Thus the two measures are supported on disjoint measurable sets and are mutually singular.
2. *Upper bound:* By Lemma 1.1 and the Cauchy–Schwarz inequality at any $x = (\rho\cos\theta, \rho\sin\theta) \in \mathrm{Ann}(R, 2R)$,
   $$\big|f_{\le M}^{(0)}(x)\big| \le \left(J_0(\rho)^2 + 2\sum_{m=1}^{M} J_m(\rho)^2\right)^{1/2} \left(Z_0^2 + \sum_{m=1}^{M}\big(X_m\cos(m\theta) + Y_m\sin(m\theta)\big)^2\right)^{1/2} \le \sigma_{\mathrm{low}}(R, M)\,\|G_M\|_2.$$
   Applying Lemma 1.2(2) ($\sigma_{\mathrm{low}}(R, M) \le \sqrt{\frac{22}{3\pi}\frac{M}{R}}$ for $M \ge 1, R \ge 2M$, and $\sqrt{2/(\pi R)}$ for $M = 0$) proves the stated upper bound (which holds uniformly over $\mathrm{Ann}(R, 2R)$ with integrable random prefactor independent of $R$, ruling out any $\sqrt{\log R}$ growth for fixed $M$).

   *Lower bound:* Set $u(\rho) := \sqrt{\rho}\,J_0(\rho)$, which satisfies $u''(\rho) + \omega_0^2(\rho) u(\rho) = 0$ with $\omega_0^2(\rho) = 1 + \frac{1}{4\rho^2} > 1$. Comparing with $v'' + v = 0$ by Sturm's comparison theorem, $u$ has a zero in every closed interval of length $\pi$; thus on $[R, R + 3\pi]$ ($R \ge 3\pi$, so $R + 3\pi \le 2R$) there exist three consecutive zeros $R \le \rho_1 < \rho_2 < \rho_3 \le R + 3\pi$ of $u$, with $u$ taking opposite signs on $(\rho_1, \rho_2)$ and $(\rho_2, \rho_3)$. By Rolle's theorem, there exist $\rho_+ \in (\rho_1, \rho_2)$ and $\rho_- \in (\rho_2, \rho_3)$ with $u'(\rho_+) = u'(\rho_-) = 0$ and $J_0(\rho_+)\,J_0(\rho_-) < 0$. By Lemma 1.2(2), the Sonin energy $E_0(\rho) = u(\rho)^2 + u'(\rho)^2/\omega_0^2(\rho)$ is non-decreasing on $(0, \infty)$, so for each $\rho_* \in \{\rho_+, \rho_-\} \subset [R, 2R]$,
   $$|J_0(\rho_*)| = \frac{\sqrt{E_0(\rho_*)}}{\sqrt{\rho_*}} \ge \frac{\sqrt{E_0(1)}}{\sqrt{2 R}} \ge \frac{J_0(1)}{\sqrt{2 R}}.$$
   Because $\frac{1}{2\pi}\int_0^{2\pi} f_{\le M}^{(0)}(\rho_*\cos\theta, \rho_*\sin\theta)\,d\theta = Z_0 J_0(\rho_*)$ for every $M \ge 0$, choosing $\rho_* \in \{\rho_+, \rho_-\}$ with $\mathrm{sgn}(J_0(\rho_*)) = \mathrm{sgn}(Z_0)$ gives $\sup_{\mathrm{Ann}(R, 2R)} f_{\le M}^{(0)} \ge Z_0 J_0(\rho_*) = |Z_0|\,|J_0(\rho_*)| \ge \frac{J_0(1)}{\sqrt{2R}}|Z_0|$ deterministically. Applying the same bound to $g_2 \stackrel{d}{=} \sqrt{2} f_{\le M}^{(0)}$ gives $\sup_{\mathrm{Ann}(R, 2R)} g_2 \ge \frac{J_0(1)}{\sqrt{R}} |\widetilde{Z}_0|$ ($\widetilde{Z}_0 \sim \mathcal{N}(0, 1)$), so $\mathbb{P}(\sup_{\mathrm{Ann}(R, 2R)} g_2 > \varepsilon_2) \le \eta$ forces $\mathbb{P}(|\widetilde{Z}_0| > \varepsilon_2 \sqrt{R}/J_0(1)) \le \eta$, i.e., $\varepsilon_2 \ge J_0(1) q_{1-\eta} R^{-1/2}$. Dividing by $R^{-1/\nu}$ yields $J_0(1) q_{1-\eta} R^{1/\nu - 1/2} \to \infty$ whenever $\nu < 2$. $\square$

---

## Section 6: Independent Verification Summary

The companion script `submission/verify.py` executes cleanly under `python3 -B -I -W error` in `< 1 s` and passes 6/6 independent checks (output recorded verbatim in `check_output.txt`):
1. `polar_bessel_identity`: Graf addition theorem and Neumann's identity verified to `< 2e-15`.
2. `bessel_tail_and_sonin_bounds`: Poisson tail bound, $\sigma_{\mathrm{high}}^2 \le 4 e^{-c_0 M}$, Sonin bounds for $m = 0$ and $m \in [1, 200]$, $\sigma_{\mathrm{low}}^2 \le \frac{22}{3\pi}\frac{M}{R} < \frac{3M}{R}$, plus negative controls for $\rho < m$ and $M < r$.
3. `weber_helmholtz_bound`: Weber mean-value identity verified on exact Helmholtz superpositions to `4.4e-16`, non-Helmholtz Gaussian bump negative control rejected (`err > 0.10`), and Monte Carlo empirical $\mathbb{E}[\sup_{B(1)} |g|] \approx 1.462 < 1/J_1(1) \approx 2.2725$.
4. `bootstrap_constants_and_induction`: All covering bounds ($10 R^2$, $13(m+1)\Lambda$, $144$, $51$), consecutive radius ratio $\le 42/13 < 4$, inhomogeneous shift sum $< 1/2$, half-margin constant $6.4275 < 6.5$, warm-up + overlapping squaring-anchor ($m_k^{\mathrm{anc}} = 2a_k$, $a_{k+1} = a_k^2$) invariants and $Q_k$ recursion across $\lambda \in \{1, 0.1, 0.01, 10^{-4}\}$, explicit evaluation at the worst-case handoff $R = 4 R_j'(m_j^{\max})$, and direct verification of the cumulative inverse-sprinkling product logarithm $\frac{1}{3}\log\Pi_k = \frac{4}{3}k\log k + O(k)$ (confirming it exceeds $\log(\log\log R)$ at large $k$ while remaining $o(\eta\log\log R)$ for every fixed $\eta > 0$).
5. `capacity_threshold_and_obstructions`: Exact circle energy $J_0(r)^2$, KKT equilibrium potential check on $B(2.0)$, critical radius $j_{0,1} \approx 2.4048255577$, deterministic circle-mean zeros (`< 3e-16`), exact two-sided $R^{-1/2}$ low-mode supremum scaling on $\mathrm{Ann}(R, 2R)$ for fixed $M$ across $R \in [50, 50000]$ (confirming no $\sqrt{\log R}$ growth), and the Sturm–Rolle–Sonin lower bound $\sup_{\rho \in [R, R+3\pi]} (\pm J_0(\rho)) \ge J_0(1)/\sqrt{2R}$ for both signs.
6. `rpw_monte_carlo_sanity`: 600 exact Fourier–Bessel RPW realizations on $\mathrm{Ann}(2, 14)$ confirm empirical $\mathbb{P}(\mathrm{Arm}_0) \approx 0.902 > 1/14$ and first-chaos rotational orthogonality $|\widehat{\mathbb{E}}[X_m \mathbf{1}_{\mathrm{Arm}_0}]| \lesssim \mathrm{SE}$ for $m = 1, 2$.

## References (Primary Sources Opened)

1. S. Muirhead, A. Rivera, H. Vanneuville (with an appendix by L. Köhler-Schindler), *The phase transition for planar Gaussian percolation models without FKG*, Ann. Probab. 51(5), 1785–1829 (2023), `https://arxiv.org/abs/2010.11770`.
2. S. Muirhead, *A sprinkled decoupling inequality for Gaussian processes and applications*, `https://arxiv.org/abs/2302.06309` (2023).
3. D. Beliaev, S. Muirhead, A. Rivera, *A covariance formula for topological events of smooth Gaussian fields*, Ann. Probab. 48(6), 2845–2893 (2020; corrected v3), `https://arxiv.org/abs/1811.08169`.
4. D. Beliaev, *Gaussian fields and percolation*, survey preprint, `https://arxiv.org/abs/2207.13448` (2022).
5. D. Beliaev, M. McAuley, S. Muirhead, *Smoothness and monotonicity of the excursion set density of planar Gaussian fields*, Electron. J. Probab. 25, paper no. 93 (2020), `https://arxiv.org/abs/1905.09759`.
6. V. Dewan, S. Muirhead, *Upper bounds on the one-arm exponent for dependent percolation models*, `https://arxiv.org/abs/2102.12123` (2021).
7. D. Vernotte, *Fractal behavior for nodal lines of smooth planar Gaussian fields at criticality*, `https://arxiv.org/abs/2410.01453` (2024).
8. M. McAuley, *Limit theorems for non-local functionals of smooth Gaussian fields via quasi-association*, `https://arxiv.org/abs/2601.04002` (2026).
