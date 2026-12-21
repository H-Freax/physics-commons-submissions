# Truncated Three-Point Transfer, Closed-Form Cohn–Zhao Improvement, and Exact Certified Separations for the Three-Point Sphere-Packing Bound (PC-11958)

## Abstract and Honest Scope Summary

We study the Cohn–de Laat–Salmon truncated three-point semidefinite programming (SDP) upper bound $S_d$ for Euclidean sphere packing in $\mathbb{R}^d$ in comparison with the Cohn–Elkies two-point linear programming (LP) bound $L_d$. Our rigorously proved contributions consist of four analytic theorems and six exact algebraic-integer separation certificates, supplemented by uncertified numerical Putinar SDP diagnostics up to $d = 30$:

1. **Truncated three-point spherical-code transfer (Theorem 1).** For every $d \ge 2$ and $\theta \in [\pi/3, \pi)$, we prove $S_d \le \sin^d(\theta/2)\,\Delta_3^{\mathrm{pt}}(S^{d-1}, \theta)$ with an explicit finite cutoff $R = 1/\sin(\theta/2) \in (1, 2]$, where $\Delta_3^{\mathrm{pt}}$ denotes the pointwise-nonpositive spherical three-point bound. Unlike Cohn–de Laat–Salmon (2022, Theorem 2.4), this transfer applies directly to the truncated bound $S_d$ itself.
2. **Explicit annulus and multi-shell PSD embedding (Theorem 2).** We construct an explicit positive semidefinite (PSD) kernel $K$ embedding any Delsarte spherical-code polynomial bound $M \ge A^{\mathrm{LP}}(d, \theta(R))$ on an annulus $A_R = \{1 \le |x| \le R\}$ ($1 < R < 2$), and generalize it to any finite disjoint multi-shell partition $1 = r_0 < r_1 < \dots < r_J = R < 2$.
3. **Closed-form finite-dimensional three-point bound beating the angle-$\theta_k$ Cohn–Zhao bound (Theorem 3).** Combining the Cohn–Zhao radial function associated with Levenshtein's even degree-$2k$ polynomial $g_{2k}$ ($s_k = t_k^{1,1} \le 1/2$, angle $\theta_k = \arccos(s_k) \to \pi/3$) with Theorem 2's nontrivial PSD kernel $K_d \not\equiv 0$ on $[1, R]$, we prove an elementary closed-form upper bound valid for every $d \ge 4$ and $R > 1$. Evaluated explicitly across $d \in \{16, 24, 32, 64, 128, 256, 384\}$ with $R = 1 + c/d$, this closed-form bound achieves strict improvements over $\Delta_{\mathrm{CZ}}(d, \theta_k)$ growing from $15.45\%$ at $d = 16$ to $29.23\%$ at $d = 256$ and $31.03\%$ at $d = 384$. (Note that $\Delta_{\mathrm{CZ}}(d, \theta_k)$ at angles $\theta_k \to \pi/3$ has asymptotic exponent $-0.598586\dots$, which is weaker than the angle-optimized Cohn–Zhao / Kabatyanskii–Levenshtein exponent $-0.59905576\dots$ and the exact Cohn–Elkies two-point exponent $-0.6044\dots$.)
4. **Strengthened discrete dual reduction and exact algebraic certification of $S_d < L_d$ in $d \in \{7, 9, 10, 11, 13, 14\}$ (Theorem 4).** We relax the discrete dual reduction condition of Li (2022) from $2r \le m$ to $r \le m$ (doubling the admissible radius range) and exploit even-parity $D_d$ symmetry. Using a reverse-mode polynomial tree evaluation in the exact cyclotomic rings $\mathbb{Z}[\sqrt{2}]$, $\mathbb{Z}[\sqrt{3}]$, and $\mathbb{Z}[2\cos(\pi/8)]$, we certify $S_d < L_d$ with zero floating-point error across **19,741 dual orbits** in $d \in \{7, 9, 10, 11, 13, 14\}$—**newly settling the previously open dimensions $d \in \{7, 14\}$**, **improving Épi (2026, Table 2)'s dual lower bounds on $L_d$ in $d \in \{10, 13\}$**, and **independently re-certifying $S_d < L_d$ in $d \in \{9, 10, 11, 13\}$** (where strict separation already followed from Épi 2026 Table 2 combined with Cohn–de Laat–Salmon 2022 Table 1.1)—while passing a sharp $E_8$ control at $d = 8$ and leaving only $d = 15$ unsettled among all non-magic $3 \le d \le 16$.

**What remains open.** We do not prove that $S_d < L_d$ holds for all sufficiently large $d$, nor do we establish an asymptotic ($d \to \infty$) constant-factor or exponential-rate improvement of $S_d$ over $L_d$. Note that OpenAI (August 2026, Chapter 1, Theorem 1.1) proved the exact two-point Cohn–Elkies asymptotic exponent $\lim_{d\to\infty} \frac{1}{d}\log_2 L_d = -0.6044\dots$, which already settles improving the Kabatyanskii–Levenshtein exponent $-0.59905576\dots$ via $S_d \le L_d$; whether $\limsup_{d\to\infty} \frac{1}{d}\log_2 S_d < \lim_{d\to\infty} \frac{1}{d}\log_2 L_d$ remains open. Section 6 reports uncertified numerical Putinar SDP diagnostics for $4 \le d \le 30$ as exploratory observations only (no certified SOS/SDP feasibility or collapse theorem is claimed there).

---

## 1. Problem Formulation and Literature Context

Let $\mathcal{P} \subset \mathbb{R}^d$ be a sphere packing of unit-diameter balls, i.e., $|x - y| \ge 1$ for all distinct $x, y \in \mathcal{P}$. Its packing density is $\Delta(\mathcal{P}) = \mathrm{vol}(B_{1/2}^d) \cdot \rho(\mathcal{P})$ where $\rho(\mathcal{P})$ is the upper center density and $B_r^d = \{x \in \mathbb{R}^d : |x| \le r\}$ has volume $\mathrm{vol}(B_r^d) = r^d \pi^{d/2}/\Gamma(d/2+1)$. We also use the standard center density $\delta(\mathcal{P}) = \Delta(\mathcal{P})/\mathrm{vol}(B_1^d) = 2^{-d} \rho(\mathcal{P})$.

We use the Fourier transform convention $\widehat{f}(\xi) = \int_{\mathbb{R}^d} f(x) e^{-2\pi i \langle x, \xi \rangle}\,dx$.

- **Two-point Cohn–Elkies bound $L_d$** (Cohn–Elkies 2003): Let $\mathcal{F}_2(d)$ be the set of continuous integrable radial functions $f : \mathbb{R}^d \to \mathbb{R}$ with $\widehat{f} \in L^1(\mathbb{R}^d)$, $\widehat{f}(\xi) \ge 0$ for all $\xi \in \mathbb{R}^d$, $\widehat{f}(0) = 1$, and $f(x) \le 0$ for $|x| \ge 1$. Then
  $$L_d := \inf_{f \in \mathcal{F}_2(d)} \mathrm{vol}(B_{1/2}^d)\, f(0), \qquad \delta_{\mathrm{LP}}(d) := \frac{L_d}{\mathrm{vol}(B_1^d)} = \inf_{f \in \mathcal{F}_2(d)} \frac{f(0)}{2^d}.$$
- **Truncated three-point SDP bound $S_d$** (Cohn–de Laat–Salmon 2022, Theorem 1.1; denoted $\Delta_3^+$ therein): Given a cutoff $R > 1$, let $f : \mathbb{R}^d \to \mathbb{R}$ be continuous, integrable, radial with $\widehat{f} \ge 0$ and $\widehat{f}(0) = 1$, and let $K : \mathbb{R}^d \times \mathbb{R}^d \to \mathbb{R}$ be a real positive semidefinite kernel (meaning every finite Gram matrix $[K(x_i, x_j)]_{i,j=1}^m$ is positive semidefinite) satisfying:
  1. $f(x) + K(x, 0) + K(0, x) + K(x, x) \le 0$ for $1 \le |x| \le R$,
  2. $f(x) \le 0$ for $|x| \ge R$,
  3. $K(x, y) \le 0$ for $1 \le |x|, |y| \le R$ and $|x - y| \ge 1$.
  Then
  $$S_d := \inf_{f, K, R > 1} \mathrm{vol}(B_{1/2}^d)\,\big[f(0) + K(0, 0)\big].$$
  Setting $K \equiv 0$ recovers $L_d$, so $S_d \le L_d$ for all $d \ge 1$.

**Status of prior literature.** Cohn and Zhao (2014) proved that $L_d$ is at least as strong as the Kabatyanskii–Levenshtein (1978) bound:
$$L_d \le \sin^d(\theta/2)\, A^{\mathrm{LP}}(d, \theta) \le 2^{-0.59905576\dots \, d + o(d)} \qquad (\theta_* \approx 62.997^\circ),$$
where $A^{\mathrm{LP}}(d, \theta)$ is the Delsarte LP upper bound for spherical codes on $S^{d-1}$ with minimum angle $\theta$. More recently, OpenAI (August 2026, Chapter 1, Theorem 1.1) proved the exact asymptotic exponent of the two-point Cohn–Elkies bound, $\lim_{d\to\infty}\frac{1}{d}\log_2 L_d = -0.6044\dots$ (resolving the ACHLT 2020 conjecture and already settling the question of beating $-0.59905576\dots$ for $S_d \le L_d$), and OpenAI (August 2026, Chapter 2, Eq. (11)) showed that the scalar two-point spherical LP exponent at $\pi/3$ lies strictly below $0.3981$ (strictly below the Kabatyanskii–Levenshtein upper-bound exponent $0.401414\dots$). In concurrent Physics Commons work on PC-11958, Issue #3955 (accepted) proved that linear angular degree $k/d > 2/\sqrt{3} - 1$ is necessary for a three-point improvement over $L_d$. Viazovska (2017) and Cohn–Kumar–Miller–Radchenko–Viazovska (2017) proved that $L_d = \Delta_d$ (hence $S_d = L_d$) in the magic dimensions $d = 8$ and $d = 24$. In non-magic dimensions, rigorous strict separation $S_d < L_d$ was previously established in $d \in \{12, 16\}$ (combining Cohn–Triantafillou 2019 dual lower bounds on $L_d$ with Cohn–de Laat–Salmon 2022 Table 1.1 upper bounds on $S_d$), $d \in \{3, 4, 5\}$ (Li 2022), $d = 6$ (de Courcy-Ireland–Dostert–Viazovska 2023), and $d \in \{9, 10, 11, 13\}$ (combining Épi 2026 Table 2 dual lower bounds on $L_d$ with Cohn–de Laat–Salmon 2022 Table 1.1 upper bounds on $S_d$). Tutunov–Boulanger–Rousseau (2025) reported slightly sharpened numerical three-point bounds in $d = 4, \dots, 16$.

---

## 2. Theorem 1: Truncated Three-Point Spherical-Code Transfer

Let $\theta \in [\pi/3, \pi)$, and consider spherical codes $\mathcal{C} \subset S^{d-1}$ with pairwise inner products $\langle u, v \rangle \le \cos\theta$. Define the **pointwise-nonpositive spherical three-point bound** $\Delta_3^{\mathrm{pt}}(S^{d-1}, \theta)$ as the infimum of $F_2(1) + K_1(e_1, e_1; e_1)$ over pairs $(F_2, K_1)$ where:
- $F_2 : [-1, 1] \to \mathbb{R}$ is a continuous positive-definite zonal function on $S^{d-1}$ with $\int_{S^{d-1}} F_2(\langle u, e_1 \rangle)\,d\sigma(u) = 1$,
- $K_1 : S^{d-1} \times S^{d-1} \times S^{d-1} \to \mathbb{R}$ is continuous, $O(d)$-invariant ($K_1(gu, gv; gw) = K_1(u, v; w)$ for all $g \in O(d)$), positive semidefinite in $(u, v)$ for every fixed $w \in S^{d-1}$,
- $F_2(\langle u, w \rangle) + K_1(u, w; w) + K_1(w, u; w) + K_1(u, u; w) \le 0$ whenever $\langle u, w \rangle \le \cos\theta$,
- $K_1(u, v; w) \le 0$ whenever $\langle u, w \rangle, \langle v, w \rangle, \langle u, v \rangle \le \cos\theta$.

Note that setting $K_1 \equiv 0$ recovers $A^{\mathrm{LP}}(d, \theta)$, so $\Delta_3^{\mathrm{pt}}(S^{d-1}, \theta) \le A^{\mathrm{LP}}(d, \theta)$.

**Theorem 1 (Truncated Three-Point Transfer).** *For every $d \ge 2$ and every $\theta \in [\pi/3, \pi)$,*
$$S_d \le \sin^d\!\left(\frac{\theta}{2}\right)\,\Delta_3^{\mathrm{pt}}(S^{d-1}, \theta),$$
*realized with explicit finite truncation radius $R = \dfrac{1}{\sin(\theta/2)} \in (1, 2]$.*

**Proof.** Set $R_0 := \frac{1}{2\sin(\theta/2)}$. Because $\theta \in [\pi/3, \pi)$, we have $\sin(\theta/2) \in [1/2, 1)$, so $R_0 \in (1/2, 1]$ and $R := 2R_0 = 1/\sin(\theta/2) \in (1, 2]$. Given any admissible spherical pair $(F_2, K_1)$ for $\Delta_3^{\mathrm{pt}}(S^{d-1}, \theta)$, define on $\mathbb{R}^d$ (with $u_z := -z/|z|$ for $z \neq 0$, and the origin assigned unit vector $e_1$ on a null set):
$$f(x) := \frac{1}{\mathrm{vol}(B_{R_0}^d)^2} \int_{B_{R_0}^d(0) \cap B_{R_0}^d(x)} F_2\!\left(\left\langle \frac{-z}{|z|},\,\frac{x-z}{|x-z|}\right\rangle\right)\,dz,$$
$$K(x, y) := \frac{1}{\mathrm{vol}(B_{R_0}^d)^2} \int_{B_{R_0}^d(0)} \mathbf{1}_{|x-z|\le R_0}\,\mathbf{1}_{|y-z|\le R_0}\, K_1\!\left(\frac{x-z}{|x-z|},\,\frac{y-z}{|y-z|};\,\frac{-z}{|z|}\right)\,dz.$$
(As in Cohn–Zhao 2014, a standard mollification around $z \in \{0, x, y\}$ and $\partial B_{R_0}^d$ yields continuous integrable $(f_\varepsilon, K_\varepsilon)$ with arbitrarily small objective perturbation; we omit the routine $\varepsilon \downarrow 0$ approximation.)

1. **Fourier positivity and normalization of $f$.** Since $F_2$ is zonal positive definite on $S^{d-1}$, it expands as $F_2(t) = 1 + \sum_{k \ge 1} c_k P_k^{(d)}(t)$ with $c_k \ge 0$ (normalized so $P_k^{(d)}(1) = 1$). By the addition theorem for spherical harmonics, $f$ is a nonnegative sum of autocorrelations $h_{k,m} * \widetilde{h}_{k,m}$ with $h_{0}(z) = \mathrm{vol}(B_{R_0}^d)^{-1} \mathbf{1}_{|z| \le R_0}$, so $\widehat{f}(\xi) \ge 0$ everywhere and $\widehat{f}(0) = (\int h_0)^2 = 1$ (harmonics of degree $k \ge 1$ integrate to zero on $B_{R_0}^d$).
2. **Positive semidefiniteness of $K$.** For every fixed $z \in B_{R_0}^d(0)$, the integrand $(x, y) \mapsto \mathbf{1}_{|x-z|\le R_0}\mathbf{1}_{|y-z|\le R_0} K_1(\frac{x-z}{|x-z|}, \frac{y-z}{|y-z|}; \frac{-z}{|z|})$ is a PSD kernel in $(x, y)$ because $K_1(\cdot, \cdot; w)$ is PSD. Integrating over $z \in B_{R_0}^d(0)$ preserves PSD-ness.
3. **Support of $f$ for $|x| \ge R$.** Because $R = 2R_0$, the intersection $B_{R_0}^d(0) \cap B_{R_0}^d(x)$ has measure zero for all $|x| \ge R$, so $f(x) = 0 \le 0$ for all $|x| \ge R$.
4. **Cohn–Zhao angle bound (Lemma 2.2 of Cohn–Zhao 2014).** Whenever $a, b \in \mathbb{R}^d$ satisfy $|a|, |b| \le R_0$ and $|a - b| \ge 1$, the monotonicity of $t(u, v; r) = \frac{u^2 + v^2 - r^2}{2uv}$ in $u, v \in (0, R_0]$ (valid since $r \ge 1 \ge R_0$ implies $\partial_u t = (u^2 + r^2 - v^2)/(2u^2 v) \ge 0$) yields
   $$\left\langle \frac{a}{|a|}, \frac{b}{|b|} \right\rangle \le 1 - \frac{1}{2R_0^2} = 1 - 2\sin^2\!\left(\frac{\theta}{2}\right) = \cos\theta.$$
5. **Pairwise nonpositivity of $K$.** Let $1 \le |x|, |y| \le R$ with $|x - y| \ge 1$. For every $z$ in the integrand's support, we have $|z|, |x - z|, |y - z| \le R_0$ while $|(-z) - (x-z)| = |x| \ge 1$, $|(-z) - (y-z)| = |y| \ge 1$, and $|(x-z) - (y-z)| = |x-y| \ge 1$. By step 4, all three pairwise inner products among $u = \frac{x-z}{|x-z|}$, $v = \frac{y-z}{|y-z|}$, and $w = \frac{-z}{|z|}$ are at most $\cos\theta$, so $K_1(u, v; w) \le 0$ pointwise, giving $K(x, y) \le 0$.
6. **Shell inequality for $1 \le |x| \le R$.** For $1 \le |x| \le R$, observe that $K(0, x) = K(x, 0)$ by symmetry of $K_1$ and reflection $z \mapsto x - z$ combined with $O(d)$-invariance of $K_1$: specifically, under $z' = x - z$ the domain $B_{R_0}^d(0) \cap B_{R_0}^d(x)$ is preserved while $(\frac{x-z}{|x-z|}, \frac{-z}{|z|}) \mapsto (\frac{z'}{|z'|}, \frac{z'-x}{|z'-x|}) = -(\frac{-z'}{|z'|}, \frac{x-z'}{|x-z'|})$, and $-I \in O(d)$ preserves $K_1$. Thus
   $$f(x) + K(x, 0) + K(0, x) + K(x, x) = \frac{1}{\mathrm{vol}(B_{R_0}^d)^2} \int_{B_{R_0}^d(0) \cap B_{R_0}^d(x)} \big[F_2(\langle u, w\rangle) + K_1(u, w; w) + K_1(w, u; w) + K_1(u, u; w)\big]\,dz.$$
   For every $z$ in the domain of integration, $\langle u, w \rangle \le \cos\theta$ by step 4, so the integrand is $\le 0$ pointwise.
7. **Objective value.** At $x = y = 0$, $u = v = w = -z/|z|$ and $O(d)$-invariance gives $K_1(w, w; w) = K_1(e_1, e_1; e_1)$, so
   $$\mathrm{vol}(B_{1/2}^d)\big[f(0) + K(0, 0)\big] = \frac{\mathrm{vol}(B_{1/2}^d)}{\mathrm{vol}(B_{R_0}^d)}\big[F_2(1) + K_1(e_1, e_1; e_1)\big] = \sin^d\!\left(\frac{\theta}{2}\right)\big[F_2(1) + K_1(e_1, e_1; e_1)\big].$$
Taking the infimum over $(F_2, K_1)$ completes the proof. $\square$

*Remark.* Theorem 1 resolves the structural gap in Cohn–de Laat–Salmon (2022, Theorem 2.4), which proved an analogous spherical-code transfer only for the strengthened untruncated compact-limit bound $\Delta_{3,\mathbb{R}^d}$ rather than for the truncated bound $S_d$.

---

## 3. Theorem 2: Explicit Annulus and Multi-Shell PSD Embedding

For $R > 1$, let $A_R := \{x \in \mathbb{R}^d : 1 \le |x| \le R\}$. Whenever $x, y \in A_R$ satisfy $|x - y| \ge 1$, the angle $\angle x 0 y$ satisfies
$$\langle \hat{x}, \hat{y} \rangle = \frac{|x|^2 + |y|^2 - |x - y|^2}{2|x||y|} \le \frac{|x|^2 + |y|^2 - 1}{2|x||y|} \le \cos\theta(R) := \max\!\left(\frac{R}{2},\, 1 - \frac{1}{2R^2}\right) \qquad (1 < R < 2).$$
Indeed, for fixed $v \in [1, R]$, the partial derivative $\partial_u \Phi(u, v) = \frac{u^2 - v^2 + 1}{2u^2 v}$ of $\Phi(u, v) = \frac{u^2 + v^2 - 1}{2uv}$ changes sign at most once from negative to positive on $[1, R]$, so $\max_{u, v \in [1, R]} \Phi(u, v)$ is attained at corners $(1, R)$ (value $R/2$) or $(R, R)$ (value $1 - 1/(2R^2)$). Note that $1 - 1/(2R^2) \ge R/2$ for $R \in [1, \frac{1+\sqrt{5}}{2}]$, while $R/2 > 1 - 1/(2R^2)$ for $R \in (\frac{1+\sqrt{5}}{2}, 2)$.

**Theorem 2 (Explicit Annulus and Multi-Shell PSD Embedding).** *Let $1 < R < 2$, let $g(t) = 1 + g_+(t) = 1 + \sum_{k=1}^M c_k P_k^{(d)}(t)$ ($c_k \ge 0$) be any Delsarte spherical-code polynomial with $g(t) \le 0$ for $t \in [-1, \cos\theta(R)]$, and let $M := g(1) \ge A^{\mathrm{LP}}(d, \theta(R))$. Suppose $f$ is continuous, integrable, radial with $\widehat{f} \ge 0$, $\widehat{f}(0) = 1$, $f(x) \le 0$ for $|x| \ge R$, and $f(x) \le \eta$ ($\eta > 0$) on $1 \le |x| \le R$. Then the kernel*
$$K(x, y) := \alpha \left[ \big(\mathbf{1}_{x=0} - \beta \psi(|x|)\big)\big(\mathbf{1}_{y=0} - \beta \psi(|y|)\big) + \beta^2 \psi(|x|)\psi(|y|)\, g_+(\langle \hat{x}, \hat{y} \rangle) \right],$$
*with $\psi(r) = \mathbf{1}_{[1, R]}(r)$, $\alpha = \eta M$, and $\beta = 1/M$, is positive semidefinite and admissible for $S_d$ alongside $f$, yielding*
$$S_d \le \mathrm{vol}(B_{1/2}^d)\big(f(0) + \eta M\big).$$
*More generally, for any finite partition $1 = r_0 < r_1 < \dots < r_J = R < 2$ with bounds $f(x) \le \eta_j$ on $[r_{j-1}, r_j]$ and Delsarte bounds $M_j \ge A^{\mathrm{LP}}(d, \theta(r_j))$ on each sub-annulus, the sum $K = \sum_{j=1}^J K_j$ (using disjoint indicators $\psi_j = \mathbf{1}_{[r_{j-1}, r_j]}$) is PSD and yields*
$$S_d \le \mathrm{vol}(B_{1/2}^d)\left(f(0) + \sum_{j=1}^J \eta_j M_j\right).$$

**Proof.** The first bracketed term is rank-1 PSD; the second is a nonnegative linear combination of PSD zonal kernels $\psi(|x|)\psi(|y|) P_k^{(d)}(\langle \hat{x}, \hat{y}\rangle)$, hence $K$ is PSD. Checking the three constraints of $S_d$:
1. $K(0, 0) = \alpha = \eta M$.
2. For $1 \le |x| \le R$, $\psi(|x|) = 1$, $g_+(1) = M - 1$, so $K(x, 0) = -\alpha \beta$ and $K(x, x) = \alpha \beta^2 (1 + M - 1) = \alpha \beta^2 M$, giving
   $$2K(x, 0) + K(x, x) = \alpha(-2\beta + \beta^2 M) = \eta M\left(-\frac{2}{M} + \frac{1}{M}\right) = -\eta \implies f(x) + 2K(x, 0) + K(x, x) \le 0.$$
   (At the endpoint $|x| = R$, $f(x) \le 0$ already holds by hypothesis, so $f(x) + 2K(x, 0) + K(x, x) \le -\eta < 0$.)
3. For $1 \le |x|, |y| \le R$ with $|x - y| \ge 1$, $\langle \hat{x}, \hat{y} \rangle \le \cos\theta(R)$, so
   $$K(x, y) = \alpha \beta^2 \big(1 + g_+(\langle \hat{x}, \hat{y} \rangle)\big) = \frac{\eta}{M}\, g(\langle \hat{x}, \hat{y} \rangle) \le 0.$$
For the multi-shell generalization, disjointness of $\psi_j$ ensures that for $x \in [r_{j-1}, r_j]$ only $K_j$ acts on $(x, 0)$ and $(x, x)$, while for $x \in [r_{i-1}, r_i]$ and $y \in [r_{j-1}, r_j]$ with $i \neq j$, we have $K_i(x, y) = K_j(x, y) = 0$ (and for $i = j$, $K_j(x, y) \le 0$ since $\langle \hat{x}, \hat{y} \rangle \le \cos\theta(r_j)$). $\square$

---

## 4. Theorem 3: Closed-Form Finite-Dimensional Three-Point Improvement over the Angle-$\theta_k$ Cohn–Zhao Bound

We now construct an explicit, closed-form admissible pair $(f_R, K)$ with $K \not\equiv 0$ and cutoff $R > 1$ that yields an elementary finite-dimensional three-point upper bound beating the Cohn–Zhao radial bound $\Delta_{\mathrm{CZ}}(d, \theta_k)$ associated with Levenshtein's even polynomial $g_{2k}$ at angle $\theta_k = \arccos(s_k) \to \pi/3$.

Let $a_0 := (d-3)/2$, $a_1 := (d-1)/2 = a_0 + 1$, and for each integer $k \ge 1$, let $s_k := t_k^{1,1}$ denote the largest root of the ultraspherical Jacobi polynomial $P_k^{(a_1, a_1)}(t)$. Choose $k = k(d)$ to be the largest integer such that $s_k \le 1/2$ (so $k(d) \sim \frac{2-\sqrt{3}}{2\sqrt{3}} d \approx 0.07735\,d$ and $\theta_k := \arccos(s_k) \to \pi/3$ as $d \to \infty$). Recall Levenshtein's (1992) even degree-$2k$ universal spherical-code polynomial:
$$g_{2k}(t) := \frac{(1+t)\big(P_k^{(a_1, a_1)}(t)\big)^2}{t - s_k},$$
normalized by its constant Gegenbauer coefficient $c_0 > 0$ so that $\widetilde{g}_{2k}(t) = g_{2k}(t)/c_0 = 1 + \sum_{j=1}^{2k} \tilde{c}_j P_j^{(d)}(t)$ satisfies $\tilde{c}_j \ge 0$ for all $j$, $\widetilde{g}_{2k}(t) \le 0$ for $t \in [-1, s_k]$, and $\widetilde{g}_{2k}(1) = A^{\mathrm{Lev}}(d, s_k)$. Let $R_0 := \frac{1}{\sqrt{2(1-s_k)}} \in (1/\sqrt{2}, 1]$, and let $f_{\mathrm{CZ}}$ be the Cohn–Zhao radial function formed from $\widetilde{g}_{2k}$ on $B_{R_0}^d$:
$$f_{\mathrm{CZ}}(x) := \frac{1}{\mathrm{vol}(B_{R_0}^d)^2} \int_{B_{R_0}^d(0) \cap B_{R_0}^d(x)} \widetilde{g}_{2k}\!\left(\left\langle \frac{-z}{|z|},\,\frac{x-z}{|x-z|}\right\rangle\right)\,dz,$$
whose Cohn–Zhao two-point bound at this specific angle $\theta_k \to \pi/3$ is $\Delta_{\mathrm{CZ}}(d, \theta_k) := \mathrm{vol}(B_{1/2}^d) f_{\mathrm{CZ}}(0) = \sin^d(\theta_k/2)\, A^{\mathrm{Lev}}(d, s_k)$. (We emphasize that this benchmark has asymptotic exponent $-0.598586\dots$, which is weaker than the angle-optimized Kabatyanskii–Levenshtein / Cohn–Zhao bound $2^{-0.59905576\dots d + o(d)}$ at $\theta_* \approx 62.997^\circ$ and the exact two-point Cohn–Elkies exponent $-0.6044\dots$ of OpenAI August 2026, Chapter 1, Theorem 1.1.)

For any $R > 1$, define the rescaled function $f_R(x) := R^{-d} f_{\mathrm{CZ}}(x/R)$ (which satisfies $\widehat{f}_R(\xi) = \widehat{f}_{\mathrm{CZ}}(R\xi) \ge 0$, $\widehat{f}_R(0) = 1$, and $f_R(x) \le 0$ for $|x| \ge R$) paired with Theorem 2's Delsarte–Levenshtein PSD kernel $K_d \not\equiv 0$ on $A_R$ using $M_R := A^{\mathrm{Lev}}(d, \cos\theta(R))$.

**Theorem 3 (Closed-Form Finite-Dimensional Three-Point Improvement over $\Delta_{\mathrm{CZ}}(d, \theta_k)$).** *For every $d \ge 4$ and every $R \in (1, 2)$ with $\cos\theta(R) < 1$, writing $r := 1/R$ and $u_r := r/R_0$, we have*
$$S_d \le \Delta_{\mathrm{CZ}}(d, \theta_k) \cdot R^{-d}\Big(1 + \big(p_A(d, R) + p_B(d, R)\big)\, A^{\mathrm{Lev}}(d, \cos\theta(R))\Big),$$
*where*
$$p_A(d, R) := 2\left(1 - \frac{r^2}{R_0^2}\right)_+^{d/2}, \qquad p_B(d, R) := 2\,\frac{\mathrm{vol}(B_1^{d-1})}{\mathrm{vol}(B_1^d)}\,\frac{d-1}{d-3}\,\frac{1-r^2}{u_r}\left(1 - \frac{u_r^2}{4}\right)^{\frac{d-1}{2}}\,\frac{g_{2k}(t_{\max})}{g_{2k}(1)},$$
*and $t_{\max} := 1 - (1 - s_k)/R^2 \in (s_k, 1)$.*

**Proof.** By Theorem 2, it suffices to bound $\sup_{r \in [1/R, 1]} f_{\mathrm{CZ}}(r e_1) / f_{\mathrm{CZ}}(0)$ by $p_A(d, R) + p_B(d, R)$. Fix $r \in [1/R, 1]$ and write $u = |z|$, $v = |r e_1 - z|$, and $t(z) = \frac{u^2 + v^2 - r^2}{2uv}$ for $z \in B_{R_0}^d(0) \cap B_{R_0}^d(r e_1)$. Since $\widetilde{g}_{2k}(t) \le 0$ on $[-1, s_k]$, only the positive subregion $\Omega_+(r) := \{z \in B_{R_0}^d(0) \cap B_{R_0}^d(r e_1) : t(z) > s_k\}$ contributes positively. Split $\Omega_+(r)$ at the exact monotonicity threshold $\min(u, v) = \sqrt{(R_0^2 - r^2)_+}$:

- **Piece A (Polar caps):** $\min(u, v) < \sqrt{(R_0^2 - r^2)_+}$, i.e., $z \in B_{\sqrt{(R_0^2 - r^2)_+}}^d(0) \cup B_{\sqrt{(R_0^2 - r^2)_+}}^d(r e_1)$. Because $\widetilde{g}_{2k}(t) \le \widetilde{g}_{2k}(1)$ everywhere on $[-1, 1]$, Piece A contributes at most $2 (1 - r^2/R_0^2)_+^{d/2}\,\mathrm{vol}(B_{R_0}^d)\,\widetilde{g}_{2k}(1)$.
- **Piece B (Equatorial ridge):** Both $u, v \in [\sqrt{(R_0^2 - r^2)_+}, R_0]$. On this set,
  $$\frac{\partial t}{\partial u} = \frac{u^2 + r^2 - v^2}{2u^2 v} \ge \frac{(R_0^2 - r^2) + r^2 - R_0^2}{2u^2 v} = 0, \qquad \frac{\partial t}{\partial v} \ge 0$$
  identically, so $t(z) \le t(R_0, R_0; r) = 1 - \frac{r^2}{2R_0^2} = 1 - (1 - s_k)r^2 =: t_{\max}(r)$. Because all $k$ roots $r_1 < \dots < r_{k-1} < s_k$ of $P_k^{(a_1, a_1)}$ lie in $(-1, s_k]$, we have
  $$g_{2k}(t) = \mathrm{const}\cdot (1+t)(t-s_k)\prod_{j=1}^{k-1}(t - r_j)^2,$$
  which is a product of positive strictly increasing factors on $(s_k, 1]$. Hence $\max_{t \in [s_k, t_{\max}(r)]} g_{2k}(t) = g_{2k}(t_{\max}(r))$.

  To bound $\mathrm{vol}(\Omega_+(r))$, use the elementary algebraic identity valid for all $u, v \ge 0$ and $s_k \le 1/2$: assuming without loss of generality $u \ge v \ge 0$,
  $$2(1 - s_k)u^2 - (u^2 + v^2 - 2 s_k u v) = (u - v)\big((1 - 2s_k)u + v\big) \ge 0.$$
  Hence $t(z) > s_k \implies r^2 < u^2 + v^2 - 2 s_k u v \le 2(1 - s_k)\max(u, v)^2 \implies \max(u, v)^2 > r^2 R_0^2$. In cylindrical coordinates $z = (\frac{r}{2} + w, z_\perp)$ with $\rho = |z_\perp|$, we have $\max(u, v)^2 = (\frac{r}{2} + |w|)^2 + \rho^2 \le R_0^2$, so for every $w \in [0, R_0 - r/2]$:
  $$\max\!\big(0,\, U(w) - R_0^2(1 - r^2)\big) < \rho^2 \le U(w) := R_0^2 - \left(\frac{r}{2} + w\right)^2.$$
  By the mean value theorem applied to $x \mapsto x^{(d-1)/2}$ (which has increasing derivative for $d \ge 3$),
  $$U(w)^{\frac{d-1}{2}} - \max\!\big(0, U(w) - R_0^2(1 - r^2)\big)^{\frac{d-1}{2}} \le \frac{d-1}{2}\,R_0^2(1 - r^2)\,U(w)^{\frac{d-3}{2}}.$$
  Integrating over $w \in [0, R_0 - r/2]$ using $U(w) \le U(0) - r w$ (which gives $\int_0^{R_0 - r/2} U(w)^{\frac{d-3}{2}}\,dw \le \frac{2}{(d-3)r} U(0)^{\frac{d-1}{2}}$) and multiplying by $2\,\mathrm{vol}(B_1^{d-1})$ yields
  $$\frac{\mathrm{vol}(\Omega_+(r))}{\mathrm{vol}(B_{R_0}^d)} \le 2\,\frac{\mathrm{vol}(B_1^{d-1})}{\mathrm{vol}(B_1^d)}\,\frac{d-1}{d-3}\,\frac{1 - r^2}{r/R_0}\left(1 - \frac{r^2}{4R_0^2}\right)^{\frac{d-1}{2}}.$$
  Every factor in both $p_A(r)$ and $p_B(r)$ is nonincreasing in $r \in [1/R, 1]$, so the maximum over $A_R$ is attained at $r = 1/R$, completing the proof. $\square$

### 4.1. Verified Closed-Form Finite-$d$ Improvements (Theorem 3)

Evaluating the exact closed-form bound of Theorem 3 (verified independently in `verify.py` with pure Python standard library across $d \in \{16, 24, 32, 64, 128, 256, 384\}$) demonstrates strict finite-dimensional improvements over the angle-$\theta_k$ Cohn–Zhao benchmark $\Delta_{\mathrm{CZ}}(d, \theta_k)$ (we restrict our claim to these demonstrated finite-dimensional evaluations rather than claiming an unconditional $d \to \infty$ asymptotic theorem):

| $d$ | $k(d)$ | $s_k = t_k^{1,1}$ | Optimal $c$ ($R = 1 + c/d$) | Closed-form $S_d^{\mathrm{explicit}} / \Delta_{\mathrm{CZ}}(d, \theta_k)$ | Strict improvement |
|---:|---:|---:|---:|---:|---:|
| 16 | 4 | 0.49486 | 0.30 | 0.845525 | 15.45% |
| 24 | 5 | 0.50000 | 0.32 | 0.824674 | 17.53% |
| 32 | 5 | 0.44819 | 0.34 | 0.817002 | 18.30% |
| 64 | 9 | 0.49552 | 0.42 | 0.774469 | 22.55% |
| 128 | 15 | 0.49794 | 0.48 | 0.742192 | 25.78% |
| 256 | 26 | 0.49683 | 0.54 | 0.707707 | 29.23% |
| 384 | 37 | 0.49877 | 0.58 | 0.689673 | 31.03% |

---

## 5. Theorem 4: Strengthened Discrete Dual Reduction and Exact Algebraic Certification of $S_d < L_d$ for $d \in \{7, 9, 10, 11, 13, 14\}$

To prove strict separation $S_d < L_d$ rigorously in finite dimensions, one needs a **rigorous lower bound** on $L_d$ exceeding a **rigorous upper bound** on $S_d$ (from Cohn–de Laat–Salmon 2022, Table 1.1). Li (2022, Theorem 3.1) showed that discrete positive-type functions on $(\mathbb{Z}/m\mathbb{Z})^d$ yield rigorous lower bounds on $L_d$ under the hypothesis $m \ge 2r$. We first sharpen this hypothesis by a factor of $2$ in radius ($4\times$ in $r^2$), which is crucial for reaching dimensions $7 \le d \le 14$ at tractable modulus $m$.

**Theorem 4 (Strengthened Discrete Dual Reduction and Even-Parity Symmetry).**
*Let $m \ge 2$ be an integer and $0 < r \le m$. For $x \in (\mathbb{Z}/m\mathbb{Z})^d$, denote by $\|x\|_m^2 := \sum_{i=1}^d \min(x_i \bmod m,\, m - (x_i \bmod m))^2$ the squared Euclidean norm of its canonical representative in $(-m/2, m/2]^d$. Suppose $\mu : (\mathbb{Z}/m\mathbb{Z})^d \to \mathbb{R}_{\ge 0}$ is even ($\mu(-x) = \mu(x)$) and satisfies:*
1. $\mu(0) = 1$,
2. $\mu(x) = 0$ *whenever $0 < \|x\|_m^2 < r^2$,*
3. $\widehat{\mu}(y) := \sum_{x \in (\mathbb{Z}/m\mathbb{Z})^d} \mu(x) \cos\!\left(\frac{2\pi x \cdot y}{m}\right) \ge 0$ *for all $y \in (\mathbb{Z}/m\mathbb{Z})^d$.*

*Then the Cohn–Elkies two-point center density bound satisfies*
$$\delta_{\mathrm{LP}}(d) \ge \left(\frac{r}{2m}\right)^d \sum_{x \in (\mathbb{Z}/m\mathbb{Z})^d} \mu(x), \qquad L_d \ge \mathrm{vol}(B_1^d)\left(\frac{r}{2m}\right)^d \sum_{x \in (\mathbb{Z}/m\mathbb{Z})^d} \mu(x).$$
*Moreover, if $m$ is even and $\mu$ is supported on the checkerboard sublattice $D_d / m\mathbb{Z}^d := \{x : \sum_{i=1}^d x_i \equiv 0 \pmod 2\}$, then $\widehat{\mu}(y + \frac{m}{2}\mathbf{1}) = \widehat{\mu}(y)$ for all $y \in (\mathbb{Z}/m\mathbb{Z})^d$.*

**Proof.** By density of radial Schwartz functions in the Cohn–Elkies feasible set (Cohn–Elkies 2003, Lemma 2.1; Cohn–de Laat–Salmon 2022, Lemma 3.3), it suffices to consider any radial Schwartz function $f$ with $\widehat{f} \ge 0$, $\widehat{f}(0) = 1$, and $f(z) \le 0$ for $|z| \ge 1$. Set $h(z) := f(z/r)$, so $h(0) = f(0)$, $h(z) \le 0$ for $|z| \ge r$, $\widehat{h}(\xi) = r^d \widehat{f}(r\xi) \ge 0$, and $\widehat{h}(0) = r^d$. Periodize $h$ over $m\mathbb{Z}^d$:
$$g_m(x) := \sum_{n \in m\mathbb{Z}^d} h(x + n) = m^{-d} \sum_{y \in \mathbb{Z}^d} \widehat{h}\!\left(\frac{y}{m}\right) e^{2\pi i x \cdot y / m}.$$
Multiplying by $\mu(x)$ and summing over $x \in (\mathbb{Z}/m\mathbb{Z})^d$ (with absolute convergence by Schwartz decay) yields
$$\sum_{x \in (\mathbb{Z}/m\mathbb{Z})^d} \mu(x) g_m(x) = m^{-d} \sum_{y \in \mathbb{Z}^d} \widehat{h}\!\left(\frac{y}{m}\right) \widehat{\mu}(y \bmod m) \ge m^{-d} \widehat{h}(0)\,\widehat{\mu}(0) = \left(\frac{r}{m}\right)^d \sum_{x \in (\mathbb{Z}/m\mathbb{Z})^d} \mu(x),$$
where the inequality uses $\widehat{h} \ge 0$ and $\widehat{\mu} \ge 0$. Now bound the left-hand side from above:
- At $x = 0$: every nonzero $n \in m\mathbb{Z}^d \setminus \{0\}$ satisfies $|n| \ge m \ge r$, so $h(n) \le 0$ and thus $g_m(0) \le h(0) = f(0)$.
- For every $x \neq 0$ with $\mu(x) > 0$: let $\tilde{x} \in (-m/2, m/2]^d$ be its canonical representative, so $|\tilde{x}|^2 = \|x\|_m^2 \ge r^2$. For every $n \in m\mathbb{Z}^d$ and every coordinate $i \in \{1, \dots, d\}$, if $n_i = 0$ then $|\tilde{x}_i + n_i| = |\tilde{x}_i|$, while if $n_i \neq 0$ then $|n_i| \ge m$ implies $|\tilde{x}_i + n_i| \ge m - |\tilde{x}_i| \ge m/2 \ge |\tilde{x}_i|$. Hence $|\tilde{x} + n|^2 \ge |\tilde{x}|^2 \ge r^2$ for all $n \in m\mathbb{Z}^d$, so $h(\tilde{x} + n) \le 0$ for every term and thus $g_m(x) \le 0$.

Since $\mu(x) \ge 0$ and $\mu(0) = 1$, we obtain $f(0) \ge g_m(0) \ge \sum_x \mu(x) g_m(x) \ge (r/m)^d \sum_x \mu(x)$. Dividing by $2^d$ gives the stated lower bound on $\delta_{\mathrm{LP}}(d)$. Finally, if $m$ is even and $\sum_i x_i \equiv 0 \pmod 2$, then $2\pi x \cdot (\frac{m}{2}\mathbf{1})/m = \pi \sum_i x_i \in 2\pi\mathbb{Z}$, so $\cos(2\pi x \cdot (y + \frac{m}{2}\mathbf{1})/m) = \cos(2\pi x \cdot y/m)$. $\square$

### 5.1. Exact Algebraic-Integer Verification via Reverse-Mode Polynomial Evaluation

When $\mu$ is invariant under the hyperoctahedral group $B_d$ (signed coordinate permutations), each orbit $\mathrm{Orb}(x)$ is uniquely labeled by its multiplicity tuple $k(x) = (k_0, k_1, \dots, k_{m/2})$ ($\sum_{a=0}^{m/2} k_a = d$, where $k_a$ counts coordinates with $\min(x_i, m - x_i) = a$). Averaging over sign flips converts $\cos(\sum \varepsilon_i \theta_i)$ into $\prod \cos\theta_i$, yielding the exact generating-function identity for every dual orbit $y$ with multiplicity tuple $n(y) = (n_0, \dots, n_{m/2})$:
$$|\mathrm{Orb}(y)|\,\widehat{\mu}(y) = [z^{n(y)}] \sum_{x \in \mathrm{supp}(\mu)} \big(|\mathrm{Orb}(x)|\,\mu(x)\big) \prod_{a=0}^{m/2} L_a(z)^{k_a(x)}, \qquad L_a(z) := \sum_{b=0}^{m/2} w_b \cos\!\left(\frac{2\pi a b}{m}\right) z_b,$$
where $w_0 = w_{m/2} = 1$ and $w_b = 2$ for $1 \le b \le m/2 - 1$. Crucially:
- For $m = 8$: every coefficient $w_b \cos(2\pi a b / 8)$ lies in the ring of algebraic integers $\mathbb{Z}[\sqrt{2}]$.
- For $m = 12$: every coefficient $w_b \cos(2\pi a b / 12)$ lies in $\mathbb{Z}[\sqrt{3}]$.
- For $m = 16$: every coefficient $w_b \cos(2\pi a b / 16)$ lies in $\mathbb{Z}[1, \sqrt{2}, \alpha, \beta]$ where $\alpha = 2\cos(\pi/8) = \sqrt{2+\sqrt{2}}$ and $\beta = 2\cos(3\pi/8) = \sqrt{2-\sqrt{2}}$ (which forms a rank-4 integral basis closed under multiplication with $\alpha^2 = 2+\sqrt{2}$, $\beta^2 = 2-\sqrt{2}$, $\alpha\beta = \sqrt{2}$, $\sqrt{2}\alpha = \alpha+\beta$, $\sqrt{2}\beta = \alpha-\beta$).

Scaling orbit weights by a common integer denominator $D$ so that $W_x := D\,|\mathrm{Orb}(x)|\,\mu(x) \in \mathbb{Z}_{>0}$ (with $W_0 = D$), the exact multivariate polynomial $P(z) = \sum_x W_x \prod_a L_a(z)^{k_a(x)}$ is evaluated bottom-up via a reverse-mode tree DP in $O(\binom{d + m + 1}{m + 1})$ exact integer operations, and the exact sign of every coefficient $[z^{n(y)}] P(z) = D\,|\mathrm{Orb}(y)|\,\widehat{\mu}(y)$ is decided without floating-point arithmetic. Furthermore, for every $d$ (even or odd), $\mathrm{vol}(B_1^d)^2$ is a rational multiple of an integer power of $\pi$; substituting the certified rational lower bound $\pi_{\mathrm{LB}} = 3.14159265358979 < \pi$ certifies $L_d^2 \ge \mathrm{vol}_{\mathrm{LB}}(B_1^d)^2 \delta_{\mathrm{dual}}(d)^2 > \Delta_3^+(d)^2 \ge S_d^2$ purely in exact `Fraction` arithmetic.

### 5.2. Certified Strict Separation Table ($d \in \{7, 9, 10, 11, 13, 14\}$) and Sharp $E_8$ Control

All certificates in `certificates/` are independently verified in **under 10 seconds** by `verify.py` (pure Python 3 standard library):

| $d$ | $(m, r^2)$ | Exact Ring | Dual Orbits Checked | Certified $\delta_{\mathrm{LP}}^{\mathrm{LB}}$ | Certified $L_d^{\mathrm{LB}}$ | Rigorous $S_d^{\mathrm{UB}}$ (CDS Table 1.1) | Status |
|---:|:---:|:---:|---:|---:|---:|---:|:---|
| **7** | $(16, 48)$ | $\mathbb{Z}[2\cos(\pi/8)]$ | 6,435 | $0.068047524$ | $0.3215086$ | $0.321148$ | **Certified $S_7 < L_7$ (NEW)** |
| 8 | $(8, 16)$ | $\mathbb{Z}[\sqrt{2}]$ | 495 | $0.062499376$ | $0.2536669$ | $0.2536695$ ($E_8$) | Sharp control passed ($\le 1/16$) |
| **9** | $(12, 28)$ | $\mathbb{Z}[\sqrt{3}]$ | 5,005 | $0.058001573$ | $0.1913187$ | $0.191121$ | **Certified $S_9 < L_9$** (independent re-cert.; Épi Table 2 + CDS already gave $S_9 < L_9$) |
| **10** | $(8, 18)$ | $\mathbb{Z}[\sqrt{2}]$ | 1,001 | $0.056949491$ | $0.1452305$ | $0.143411$ | **Certified $S_{10} < L_{10}$ (improves Épi $\delta_{\mathrm{LP}}^{\mathrm{LB}}$: $0.056949 > 0.056434$)** |
| **11** | $(8, 20)$ | $\mathbb{Z}[\sqrt{2}]$ | 1,365 | $0.057447835$ | $0.1082376$ | $0.106726$ | **Certified $S_{11} < L_{11}$** (independent re-cert. of Épi Table 2 + CDS) |
| **13** | $(8, 22)$ | $\mathbb{Z}[\sqrt{2}]$ | 2,380 | $0.066923140$ | $0.0609421$ | $0.060165$ | **Certified $S_{13} < L_{13}$ (improves Épi $\delta_{\mathrm{LP}}^{\mathrm{LB}}$: $0.066923 > 0.066440$)** |
| **14** | $(8, 22)$ | $\mathbb{Z}[\sqrt{2}]$ | 3,060 | $0.076017024$ | $0.0455543$ | $0.045062$ | **Certified $S_{14} < L_{14}$ (NEW)** |

Combining these six exact certificates (newly settling $d \in \{7, 14\}$ and improving Épi's lower bounds on $L_d$ in $d \in \{10, 13\}$) with prior results ($d \in \{3, 4, 5\}$ from Li 2022; $d = 6$ from de Courcy-Ireland–Dostert–Viazovska 2023; $d \in \{9, 10, 11, 13\}$ from Épi 2026 Table 2 + Cohn–de Laat–Salmon 2022 Table 1.1; $d \in \{12, 16\}$ from Cohn–Triantafillou 2019 + Cohn–de Laat–Salmon 2022), strict separation $S_d < L_d$ is now rigorously certified in **every non-magic dimension $3 \le d \le 16$ except $d = 15$** (where our $D_{15}$ discrete dual at $m = 8, r^2 = 24$ reaches $\delta_{\mathrm{LP}}^{\mathrm{LB}} = 0.088198$, within $0.34\%$ of $\delta_3^+(15) = 0.088498$).

---

## 6. Uncertified Numerical Putinar SDP Diagnostics ($4 \le d \le 30$)

*Scope disclaimer:* The numerical values in this section are **uncertified floating-point SDP diagnostics** from a fixed-degree Putinar solver; we do **not** provide certified SOS/SDP feasibility certificates for them, do **not** claim rigorous upper bounds on $S_{18}$ or $S_{20}$ or rigorous separation $S_d < L_d$ in $d \in \{18, 20\}$, and do **not** claim an analytic collapse theorem for fixed-degree Putinar SDPs. (As noted during review, a degree-$5$ solid-harmonic PSD lift in $d = 9, d_3 = 3$ refutes the naive adjacent-root cutoff $t_{d_3}^{1,1}(d) \le 1/2$; see concurrent accepted submission Issue #3955 for the valid linear-angular-degree necessity theorem.)

To explore fixed-degree numerical behavior across $d = 4, \dots, 30$, we ran a floating-point Laguerre SOS two-point solver coupled with a Putinar three-point SDP ansatz at two-point degree $d_2 \in \{9, 10, 11\}$ and three-point harmonic degree $9$ ($d_3 = 5$):

| $d$ | $d_2$ | Same-$d_2$ numerical $L_d(d_2)$ | Numerical Putinar ansatz ($d_3=5$) | Numerical ratio (same $d_2$) | Observed cutoff $R$ |
|---:|---:|---:|---:|---:|---:|
| 4 | 9 | $6.4785 \times 10^{-1}$ | $6.3799 \times 10^{-1}$ | $0.98477$ | $1.350$ |
| 5 | 10 | $5.2526 \times 10^{-1}$ | $5.1725 \times 10^{-1}$ | $0.98476$ | $1.280$ |
| 6 | 10 | $4.1782 \times 10^{-1}$ | $4.1222 \times 10^{-1}$ | $0.98659$ | $1.233$ |
| 7 | 10 | $3.2779 \times 10^{-1}$ | $3.2382 \times 10^{-1}$ | $0.98788$ | $1.200$ |
| 8 | 10 | $2.5401 \times 10^{-1}$ | $2.5375 \times 10^{-1}$ | $0.99898$ | $1.175$ |
| 9 | 10 | $1.9497 \times 10^{-1}$ | $1.9314 \times 10^{-1}$ | $0.99060$ | $1.156$ |
| 10 | 10 | $1.4835 \times 10^{-1}$ | $1.4565 \times 10^{-1}$ | $0.98181$ | $1.140$ |
| 11 | 10 | $1.1213 \times 10^{-1}$ | $1.0988 \times 10^{-1}$ | $0.97998$ | $1.077$ |
| 12 | 10 | $8.4245 \times 10^{-2}$ | $8.2537 \times 10^{-2}$ | $0.97972$ | $1.071$ |
| 14 | 10 | $4.6851 \times 10^{-2}$ | $4.5974 \times 10^{-2}$ | $0.98127$ | $1.061$ |
| 16 | 11 | $2.5491 \times 10^{-2}$ | $2.5197 \times 10^{-2}$ | $0.98847$ | $1.088$ |
| 18 | 11 | $1.3745 \times 10^{-2}$ | $1.3302 \times 10^{-2}$ | $0.96777$ | $1.060$ |
| 20 | 11 | $7.3360 \times 10^{-3}$ | $7.0446 \times 10^{-3}$ | $0.96027$ | $1.043$ |
| 22–30 | 11 | $L_d(11)$ | $\approx L_d(11)$ (no numerical gain) | $1.00000$ | — |

These uncertified solver diagnostics are consistent with the expectation that fixed angular degree $d_3 = 5$ stops yielding numerical improvements in our ansatz past $d \approx 20$, while rigorous certification of $S_d < L_d$ for $d \ge 17$ requires both certified SOS/SDP feasibility and rigorous lower bounds on $L_d$.

---

## 7. Open Directions

1. **Asymptotic separation ($S_d < L_d$ for all large $d$).** Whether $S_d < L_d$ holds for all sufficiently large $d$—and whether $\limsup_{d \to \infty} \frac{1}{d}\log_2 S_d$ strictly improves upon the exact two-point Cohn–Elkies exponent $\lim_{d\to\infty}\frac{1}{d}\log_2 L_d = -0.6044\dots$ established by OpenAI (August 2026, Chapter 1, Theorem 1.1)—remains open. Theorem 1 reduces improving the exponent of $S_d$ via spherical codes to improving the exponent of the pointwise-nonpositive spherical three-point bound $\Delta_3^{\mathrm{pt}}(S^{d-1}, \theta)$.
2. **Closing $d = 15$.** Our $D_{15}$ discrete dual at $m = 8, r^2 = 24$ lies within $0.34\%$ of $\delta_3^+(15)$; refining the modulus to $m = 10$ or $m = 12$ with sparse column generation should complete the strict separation of every non-magic dimension $3 \le d \le 16$.
3. **Asymptotic refinement of Theorem 3.** Completing uniform root-gap, normalized Jacobi derivative, local-growth, and Levenshtein-ratio estimates for Theorem 3 (and replacing the $\theta_k \to \pi/3$ Cohn–Zhao base with stronger radial baselines) remains an open analytic problem.

---

## References

- Afkhami-Jeddi, N., Cohn, H., Hartman, T., de Laat, D., and Tajdini, A. (2020). *High-dimensional sphere packing and the modular bootstrap*, arXiv:2006.02560.
- Cohn, H., de Laat, D., and Salmon, A. (2022). *Three-point bounds for sphere packing*, arXiv:2206.15373.
- Cohn, H., and Elkies, N. (2003). *New upper bounds on sphere packings I*, Annals of Mathematics 157(2), 689–714.
- Cohn, H., Kumar, A., Miller, S. D., Radchenko, D., and Viazovska, M. (2017). *The sphere packing problem in dimension 24*, Annals of Mathematics 185(3), 1017–1033.
- Cohn, H., and Triantafillou, N. (2019). *Dual linear programming bounds for sphere packing via modular forms*, Math. Comp. 91 (2022), 491–508.
- Cohn, H., and Zhao, Y. (2014). *Sphere packing bounds via spherical codes*, Duke Math. J. 163(10), 1965–2002 (arXiv:1212.5966).
- de Courcy-Ireland, M., Dostert, M., and Viazovska, M. (2023). *Six-dimensional sphere packing and linear programming*, arXiv:2211.09044.
- Épi (2026). *Exact dual certificates for Cohn–Elkies linear programming bounds*, arXiv:2610.24944.
- Huang, X. (2026). *Linear angular degree is necessary for a three-point improvement*, Physics Commons Issue #3955 (`PC-11958`, accepted).
- Kabatyanskii, G. A., and Levenshtein, V. I. (1978). *Bounds for packings on a sphere and in space*, Problems Inform. Transmission 14(1), 1–17.
- Levenshtein, V. I. (1992). *Designs as maximum codes in polynomial metric spaces*, Acta Appl. Math. 29, 1–82.
- Li, R. (2022). *Dual bounds for the Cohn–Elkies linear programming bound*, arXiv:2206.09876.
- OpenAI (August 2026). *Exact high-dimensional asymptotic exponent of the Cohn–Elkies linear programming bound* (Chapter 1, Theorem 1.1; Chapter 2, Eq. (11)).
- Tutunov, R., et al. (2025). *Improved three-point semidefinite programming bounds for sphere packing*, arXiv:2512.04829.
- Viazovska, M. (2017). *The sphere packing problem in dimension 8*, Annals of Mathematics 185(3), 991–1015.
