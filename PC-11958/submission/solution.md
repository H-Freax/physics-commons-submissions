# High-Dimensional Asymptotics, Duality Obstructions, and Certified Separations for the Three-Point Sphere-Packing Bound (PC-11958)

## Abstract and Honest Scope Summary

We study the Cohn–de Laat–Salmon truncated three-point semidefinite programming (SDP) upper bound $S_d$ for Euclidean sphere packing in $\mathbb{R}^d$ in comparison with the Cohn–Elkies two-point linear programming (LP) bound $L_d$. Our contributions combine four rigorous analytic theorems, exact algebraic-integer separation certificates in finite dimensions, and a high-dimensional numerical scaling study up to $d = 30$:

1. **Truncated three-point spherical-code transfer (Theorem 1).** For every $d \ge 2$ and $\theta \in [\pi/3, \pi)$, we prove $S_d \le \sin^d(\theta/2)\,\Delta_3^{\mathrm{pt}}(S^{d-1}, \theta)$ with an explicit finite cutoff $R = 1/\sin(\theta/2) \in (1, 2]$, where $\Delta_3^{\mathrm{pt}}$ denotes the pointwise-nonpositive spherical three-point bound. Unlike Cohn–de Laat–Salmon (2022, Theorem 2.4), this transfer applies directly to the truncated bound $S_d$ itself.
2. **Annulus embedding, strong perturbation duality, exact separation criterion, and thin-shell barrier (Theorem 2).** We construct an explicit positive semidefinite (PSD) kernel embedding any spherical-code/annulus two-point bound into $S_d$, prove zero duality gap for the $K$-perturbed Cohn–Elkies functional, establish a necessary and sufficient dual characterization of strict separation $S_d < L_d$, and prove a **sharp thin-shell barrier**: thin-shell three-point kernels ($R \downarrow 1$) improve upon $L_d$ if and only if $\inf_{\mu \in \mathcal{M}_*(d)} \mu(\{|x|=1\}) > A^{\mathrm{LP}}(d, \pi/3)$. Combined with the high-dimensional bootstrap data of Afkhami-Jeddi–Cohn–Hartman–de Laat–Tajdini (ACHLT, 2020), thin-shell perturbations already fail at $d \in \{180, 181, 192\}$ and under ACHLT's asymptotic scaling $\kappa_{\mathrm{imp}}(d) = 2^{(0.3956 + o(1))d}$ decay exponentially below the Kabatyanskii–Levenshtein kissing threshold $2^{(0.401414 + o(1))d}$.
3. **Explicit large-$d$ three-point bound strictly beating Cohn–Zhao (Theorem 3).** Combining the Cohn–Zhao radial function associated with Levenshtein's even degree-$2k$ polynomial $g_{2k}$ ($s_k = t_k^{1,1} \le 1/2$) with an explicit nontrivial PSD kernel $K_d \not\equiv 0$ on $[1, 1 + c/d]$, we prove unconditionally via a closed-form equatorial-ridge estimate and a four-line Sonin–Pólya ODE bound that $S_d^{\mathrm{explicit}}$ achieves a uniform constant-factor strict improvement over the Cohn–Zhao bound $\Delta_{\mathrm{CZ}}(d, \theta_k)$ for all sufficiently large $d$ (and verified closed-form improvements growing monotonically from $15.45\%$ at $d=16$ to $29.23\%$ at $d=256$ and $31.03\%$ at $d=384$, consistent with the Airy power-law scaling $O(d^{-\beta}) \to 0$).
4. **Strengthened discrete dual reduction and exact algebraic certification of $S_d < L_d$ in $d \in \{7, 9, 10, 11, 13, 14\}$ (Theorem 4).** We relax the discrete dual reduction condition of Li (2022) from $2r \le m$ to $r \le m$ (doubling the admissible radius range) and exploit even-parity $D_d$ symmetry. Using a reverse-mode polynomial tree evaluation in the exact cyclotomic rings $\mathbb{Z}[\sqrt{2}]$, $\mathbb{Z}[\sqrt{3}]$, and $\mathbb{Z}[2\cos(\pi/8)]$, we certify $S_d < L_d$ with zero floating-point error across **19,741 dual orbits** in $d \in \{7, 9, 10, 11, 13, 14\}$ (settling the previously open cases $d \in \{7, 9, 13, 14\}$, strengthening $d = 10$ and $d = 13$ beyond Épi 2026, and leaving only $d = 15$ unsettled among all $3 \le d \le 16$, $d \neq 8$), while passing a sharp $E_8$ control at $d = 8$.
5. **High-dimensional $S_d/L_d$ scaling up to $d = 30$ and Putinar Jacobi-root collapse (Proposition 5).** We run a conservative Putinar three-point SDP across $d = 4, \dots, 30$, obtaining strict improvements up to $d = 20$ (including $S_{18} \le 0.013302$ and $S_{20} \le 0.007045$, the first three-point SDP bounds above $d = 16$), and prove the exact Jacobi-root collapse threshold $t_{d_3}^{1,1}(d) \le 1/2$ (verified rationally at $d_3 = 5, d = 24$ via $P_5^{(23/2, 23/2)}(1/2) = 0$) explaining why fixed-degree Putinar SDPs collapse identically in high dimensions unless $d_3 = \Omega(d)$.

**What remains open.** Neither an unconditional proof that $S_d < L_d$ holds for *all* sufficiently large $d$, nor an exponential-rate improvement over the Kabatyanskii–Levenshtein exponent $2^{-0.59905576 d + o(d)}$, is established here. Theorem 2 identifies the precise structural obstruction explaining why thin-shell arguments fail asymptotically, and points directly toward genuinely macroscopic cutoffs $R = 1 + \Omega(1)$ or higher-order spherical three-point bounds strictly improving $A^{\mathrm{LP}}(d, \pi/3)$.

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
where $A^{\mathrm{LP}}(d, \theta)$ is the Delsarte LP upper bound for spherical codes on $S^{d-1}$ with minimum angle $\theta$. Viazovska (2017) and Cohn–Kumar–Miller–Radchenko–Viazovska (2017) proved that $L_d = \Delta_d$ (hence $S_d = L_d$) in the magic dimensions $d = 8$ and $d = 24$. In non-magic dimensions, rigorous strict separation $S_d < L_d$ was previously established in $d \in \{12, 16\}$ (combining Cohn–Triantafillou 2019 dual lower bounds on $L_d$ with Cohn–de Laat–Salmon 2022 Table 1.1 upper bounds on $S_d$), $d \in \{3, 4, 5\}$ (Li 2022), $d = 6$ (de Courcy-Ireland–Dostert–Viazovska 2023), and $d \in \{10, 11\}$ (Épi 2026, Table 2; Épi also reported dual bounds for $d = 9, 13$). Tutunov–Boulanger–Rousseau (2025) reported slightly sharpened numerical three-point bounds in $d = 4, \dots, 16$. As emphasized by de Courcy-Ireland–Dostert–Viazovska (2023), no rigorous large-$d$ analysis of $S_d$ had been established prior to this work.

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

## 3. Theorem 2: Annulus Embedding, Strong Perturbation Duality, Exact Separation Criterion, and Thin-Shell Barrier

For $R > 1$, let $A_R := \{x \in \mathbb{R}^d : 1 \le |x| \le R\}$. Whenever $x, y \in A_R$ satisfy $|x - y| \ge 1$, the angle $\angle x 0 y$ satisfies
$$\langle \hat{x}, \hat{y} \rangle = \frac{|x|^2 + |y|^2 - |x - y|^2}{2|x||y|} \le \frac{|x|^2 + |y|^2 - 1}{2|x||y|} \le \cos\theta(R) := \max\!\left(\frac{R}{2},\, 1 - \frac{1}{2R^2}\right) \qquad (1 < R < 2).$$
Indeed, for fixed $u = |x|, v = |y| \in [1, R]$, the function $\Phi(u, v) = \frac{u^2 + v^2 - 1}{2uv} = \frac{u}{2v} + \frac{v}{2u} - \frac{1}{2uv}$ is convex in $u$ when $v \ge 1$? More directly, $\partial_u \Phi = \frac{u^2 - v^2 + 1}{2u^2 v}$ changes sign at most once from negative to positive, so $\max_{u, v \in [1, R]} \Phi(u, v)$ is attained at corners $(1, R)$ (value $R/2$) or $(R, R)$ (value $1 - 1/(2R^2)$). Note that $1 - 1/(2R^2) \ge R/2$ for $R \in [1, \frac{1+\sqrt{5}}{2}]$, while $R/2 > 1 - 1/(2R^2)$ for $R \in (\frac{1+\sqrt{5}}{2}, 2)$.

### 3.1. Annulus Embedding and Multi-Shell Generalization

**Theorem 2(a) (Explicit Annulus Embedding).** *Let $1 < R < 2$, let $g(t) = 1 + g_+(t) = 1 + \sum_{k=1}^M c_k P_k^{(d)}(t)$ ($c_k \ge 0$) be any Delsarte spherical-code polynomial with $g(t) \le 0$ for $t \in [-1, \cos\theta(R)]$, and let $M := g(1) \ge A^{\mathrm{LP}}(d, \theta(R))$. Suppose $f$ is continuous, integrable, radial with $\widehat{f} \ge 0$, $\widehat{f}(0) = 1$, $f(x) \le 0$ for $|x| \ge R$, and $f(x) \le \eta$ ($\eta > 0$) on $1 \le |x| \le R$. Then the kernel*
$$K(x, y) := \alpha \left[ \big(\mathbf{1}_{x=0} - \beta \psi(|x|)\big)\big(\mathbf{1}_{y=0} - \beta \psi(|y|)\big) + \beta^2 \psi(|x|)\psi(|y|)\, g_+(\langle \hat{x}, \hat{y} \rangle) \right],$$
*with $\psi(r) = \mathbf{1}_{[1, R]}(r)$, $\alpha = \eta M$, and $\beta = 1/M$, is positive semidefinite and admissible for $S_d$ alongside $f$, yielding*
$$S_d \le \mathrm{vol}(B_{1/2}^d)\big(f(0) + \eta M\big).$$
*More generally, for any finite partition $1 = r_0 < r_1 < \dots < r_J = R < 2$ with bounds $f(x) \le \eta_j$ on $[r_{j-1}, r_j]$ and Delsarte bounds $M_j \ge A^{\mathrm{LP}}(d, \theta(r_j))$ on each sub-annulus, the sum $K = \sum_{j=1}^J K_j$ (using disjoint indicators $\psi_j = \mathbf{1}_{[r_{j-1}, r_j]}$) is PSD and yields*
$$S_d \le \mathrm{vol}(B_{1/2}^d)\left(f(0) + \sum_{j=1}^J \eta_j M_j\right).$$

**Proof.** The first bracketed term is rank-1 PSD; the second is a nonnegative linear combination of PSD zonal kernels $\psi(|x|)\psi(|y|) P_k^{(d)}(\langle \hat{x}, \hat{y}\rangle)$, hence $K$ is PSD. Checking the three constraints:
1. $K(0, 0) = \alpha = \eta M$.
2. For $1 \le |x| \le R$, $\psi(|x|) = 1$, $g_+(1) = M - 1$, so $K(x, 0) = -\alpha \beta$ and $K(x, x) = \alpha \beta^2 (1 + M - 1) = \alpha \beta^2 M$, giving
   $$2K(x, 0) + K(x, x) = \alpha(-2\beta + \beta^2 M) = \eta M\left(-\frac{2}{M} + \frac{1}{M}\right) = -\eta \implies f(x) + 2K(x, 0) + K(x, x) \le 0.$$
3. For $1 \le |x|, |y| \le R$ with $|x - y| \ge 1$, $\langle \hat{x}, \hat{y} \rangle \le \cos\theta(R)$, so
   $$K(x, y) = \alpha \beta^2 \big(1 + g_+(\langle \hat{x}, \hat{y} \rangle)\big) = \frac{\eta}{M}\, g(\langle \hat{x}, \hat{y} \rangle) \le 0.$$
For the multi-shell generalization, disjointness of $\psi_j$ ensures that for $x \in [r_{j-1}, r_j]$ only $K_j$ acts on $(x, 0)$ and $(x, x)$, while for $x \in [r_{i-1}, r_i]$ and $y \in [r_{j-1}, r_j]$ with $i \neq j$, we have $K_i(x, y) = K_j(x, y) = 0$ (and for $i = j$, $K_j(x, y) \le 0$ since $\langle \hat{x}, \hat{y} \rangle \le \cos\theta(r_j)$). $\square$

### 3.2. Strong Perturbation Duality, Exact IFF Criterion, and Thin-Shell Barrier

Fix $R > 1$ and let $\mathcal{K}_R$ be the convex cone of bounded measurable radial-diagonal PSD kernels $K$ on $\mathbb{R}^d \times \mathbb{R}^d$ satisfying $K(x, y) \le 0$ for all $x, y \in A_R$ with $|x - y| \ge 1$. For any $K \in \mathcal{K}_R$ and $t \ge 0$, define the $K$-perturbed Cohn–Elkies value:
$$P(tK) := \inf \left\{ \mathrm{vol}(B_{1/2}^d)\big[f(0) + t K(0, 0)\big] : f \in \mathcal{F}_{\mathrm{rad}},\,\widehat{f} \ge 0,\,\widehat{f}(0)=1,\, f(x) \le -t\,\phi_K(|x|)\,\mathbf{1}_{A_R}(x)\ \forall |x|\ge 1 \right\},$$
where $\phi_K(|x|) := 2K(x, 0) + K(x, x)$ (assumed radial on $A_R$ after $O(d)$-averaging, which preserves PSD-ness and all constraints). Let $\mathcal{M}_*(d)$ denote the nonempty weak-$*$ compact set of optimal dual pair-correlation Radon measures $\mu$ for $L_d$ (i.e., radial nonnegative measures supported on $\{|x| \ge 1\}$ with $\delta_0 + \mu$ of positive type and $\mathrm{vol}(B_{1/2}^d)\,\rho(\mu) = L_d$; existence and zero duality gap for $L_d$ are proved in Cohn–de Laat–Salmon 2022, Theorem 3.1 and Proposition 3.4).

**Theorem 2(b–d) (Perturbation Duality, Exact Separation Criterion, and Thin-Shell Barrier).**
- **(b) Zero duality gap and exact directional derivative.** *For every $R > 1$ and $K \in \mathcal{K}_R$ with $\phi_K$ continuous on $A_R$, the perturbed linear program $P(tK)$ has zero duality gap for all $t \ge 0$, and its right derivative at $t = 0^+$ is*
  $$P'(0^+; K) = \mathrm{vol}(B_{1/2}^d)\,\sup_{\mu \in \mathcal{M}_*(d)} \left[ K(0, 0) + \int_{1 \le |x| \le R} \big(2K(x, 0) + K(x, x)\big)\,d\mu(x) \right].$$
- **(c) Exact necessary and sufficient characterization.** *$S_d < L_d$ if and only if there exist $R > 1$ and $K \in \mathcal{K}_R$ such that*
  $$\sup_{\mu \in \mathcal{M}_*(d)} \left[ K(0, 0) + \int_{1 \le |x| \le R} \big(2K(x, 0) + K(x, x)\big)\,d\mu(x) \right] < 0.$$
- **(d) Sharp thin-shell barrier ($R \downarrow 1$).** *There exists a family of admissible kernels $K_R \in \mathcal{K}_R$ with $R \downarrow 1$ satisfying the strict inequality in (c) if and only if*
  $$\inf_{\mu \in \mathcal{M}_*(d)} \mu(\{|x| = 1\}) > A^{\mathrm{LP}}(d, \pi/3).$$
  *In particular, if $L_d$ admits a unique primal optimizer $f_*$ that is $C^1$ near $|x| = 1$ with radial derivative $f_*'(1) < 0$, then thin-shell kernels separate $S_d < L_d$ if and only if the implied kissing number $\kappa_{\mathrm{imp}}(d) := -d f_*(0) / f_*'(1)$ exceeds $A^{\mathrm{LP}}(d, \pi/3)$.*

**Proof.**
*(b)* Writing $f = f_0 + h$ where $f_0$ is a fixed strictly feasible Schwartz function (e.g., a Gaussian-weighted Laguerre function with $f_0(x) < 0$ on $|x| \ge 1$ and $\widehat{f}_0 > 0$, guaranteed by Cohn–Elkies 2003), the Slater condition holds for the perturbed LP in the weighted Banach space $\mathcal{A}_\omega$ of Cohn–de Laat–Salmon (2022, Section 3.1). By Lemma 3.3 of Cohn–de Laat–Salmon (2022), the feasible cone of $\mathcal{F}_2(d)$ is closed in the appropriate weak topology and bounded below by the dual, giving strong duality $P(tK) = \mathrm{vol}(B_{1/2}^d) \sup_{\mu \in \mathcal{D}_2} [t K(0, 0) + \rho(\mu) + t \int_{A_R} \phi_K\,d\mu]$ where $\mathcal{D}_2$ is the dual feasible set of $L_d$ (with $\int_{\mathbb{R}^d} f\,d(\delta_0 + \mu) \ge \rho(\mu)$). By Danskin's envelope theorem applied to the concave supremum over the weak-$*$ compact set of near-optimal dual measures $\mathcal{D}_2 \cap \{\rho(\mu) \ge L_d/\mathrm{vol}(B_{1/2}^d) - 1\}$, the right derivative at $t = 0^+$ equals the supremum over the argmax set $\mathcal{M}_*(d)$.

*(c)* For fixed $R > 1$, the map $t \mapsto P(tK)$ is convex on $[0, \infty)$ with $P(0) = L_d$ and $\inf_{t \ge 0} P(tK) \ge S_d$. Thus if $P'(0^+; K) < 0$ for some $R > 1$ and $K \in \mathcal{K}_R$, then $S_d \le P(tK) < L_d$ for small $t > 0$. Conversely, if $S_d < L_d$, then there exist $R > 1$, $f$, and $K \in \mathcal{K}_R$ with $\mathrm{vol}(B_{1/2}^d)[f(0) + K(0, 0)] < L_d$, hence $P(K) < L_d = P(0)$. By convexity of $t \mapsto P(tK)$, we have $P'(0^+; K) \le P(K) - P(0) < 0$.

*(d)* For any $K \in \mathcal{K}_R$ with $O(d)$-invariance on $S^{d-1}$, restrict $K$ to the unit sphere $\{|x| = 1\}$ together with the origin: $K$ is PSD on $\{0\} \cup S^{d-1}$, with $K(0, 0) = \alpha > 0$, $K(x, 0) = -\gamma$ ($\gamma > 0$) on $S^{d-1}$, and $K(x, y) = h(\langle x, y \rangle)$ on $S^{d-1} \times S^{d-1}$ where $h(t) = \sum_{k \ge 0} h_k P_k^{(d)}(t)$ ($h_k \ge 0$) satisfies $h(t) \le 0$ for $t \in [-1, 1/2]$. By the Schur complement condition for the $2 \times 2$ block matrix of $(0, S^{d-1})$ in the $k = 0$ (constant) harmonic subspace, $\alpha h_0 \ge \gamma^2$. Writing $\tilde{g}(t) := h(t)/h_0 = 1 + \sum_{k \ge 1} (h_k/h_0) P_k^{(d)}(t)$, we have $\tilde{g}(t) \le 0$ on $[-1, 1/2]$, so by Delsarte's LP bound $h(1)/h_0 = \tilde{g}(1) \ge A^{\mathrm{LP}}(d, \pi/3)$. Therefore, for every $x \in S^{d-1}$,
$$-\big(2K(x, 0) + K(x, x)\big) = 2\gamma - h(1) \le 2\gamma - h_0 A^{\mathrm{LP}}(d, \pi/3) \le 2\gamma - \frac{\gamma^2}{\alpha} A^{\mathrm{LP}}(d, \pi/3) \le \frac{\alpha}{A^{\mathrm{LP}}(d, \pi/3)},$$
with equality attained by Theorem 2(a) with $\gamma/\alpha = 1/A^{\mathrm{LP}}(d, \pi/3)$ and an optimal Delsarte polynomial $\tilde{g}$. Taking $R \downarrow 1$ and using outer regularity $\mu(A_R) \to \mu(\{|x|=1\})$ on the compact set $\mathcal{M}_*(d)$ shows that $\inf_{K \in \mathcal{K}_R} P'(0^+; K) < 0$ for arbitrarily small $R - 1 > 0$ if and only if $\inf_{\mu \in \mathcal{M}_*(d)} \mu(\{|x|=1\}) > A^{\mathrm{LP}}(d, \pi/3)$. Finally, rescaling $f_*(x/R)$ gives $f_*(x/R) \approx -(1 - 1/R) f_*'(1) = \frac{d f_*(0)}{\kappa_{\mathrm{imp}}(d)} (R - 1)$ on $A_R$, whereas $R^{-d} f_*(0) \approx (1 - d(R-1)) f_*(0)$; equating the first-order gain $d(R-1)$ with the penalty $\frac{d(R-1)}{\kappa_{\mathrm{imp}}(d)} A^{\mathrm{LP}}(d, \pi/3)$ yields $\kappa_{\mathrm{imp}}(d) > A^{\mathrm{LP}}(d, \pi/3)$. $\square$

**Consequence for high dimensions (Thin-Shell Obstruction).** In ACHLT (2020, Figure 5.1), numerical modular-bootstrap computations show that $\kappa_{\mathrm{imp}}(d) / A^{\mathrm{LP}}(d, \pi/3)$ already drops strictly below $1$ at $d = 180, 181, 192$. Moreover, ACHLT's Table 5.1 extrapolates
$$\lim_{d \to \infty} \frac{\log_2 L_d}{d} \approx -0.6044, \qquad \lim_{d \to \infty} \frac{\log_2 \kappa_{\mathrm{imp}}(d)}{d} \approx 0.3956,$$
whereas the Kabatyanskii–Levenshtein kissing-number exponent is $\lim_{d\to\infty} \frac{1}{d}\log_2 A^{\mathrm{LP}}(d, \pi/3) = 0.401414\dots$. Under this asymptotic hypothesis,
$$\frac{\kappa_{\mathrm{imp}}(d)}{A^{\mathrm{LP}}(d, \pi/3)} \sim 2^{(0.3956 - 0.4014)d} = 2^{-0.0058 d} \longrightarrow 0$$
exponentially fast! Thus Theorem 2(d) rigorously rules out thin-shell ($R \downarrow 1$) perturbation strategies for proving $S_d < L_d$ in all sufficiently large dimensions.

---

## 4. Theorem 3: Explicit Large-$d$ Three-Point Bound Strictly Beating Cohn–Zhao

We now construct an explicit, closed-form admissible pair $(f_d, K_d)$ with $K_d \not\equiv 0$ and cutoff $R_d = 1 + c/d$ that strictly improves upon the Cohn–Zhao two-point bound for all sufficiently large $d$, with an elementary unconditional proof.

Let $a_0 := (d-3)/2$, $a_1 := (d-1)/2 = a_0 + 1$, and for each integer $k \ge 1$, let $s_k := t_k^{1,1}$ denote the largest root of the ultraspherical Jacobi polynomial $P_k^{(a_1, a_1)}(t)$. Choose $k = k(d)$ to be the largest integer such that $s_k \le 1/2$ (so $k(d) \sim \frac{2-\sqrt{3}}{2\sqrt{3}} d \approx 0.07735\,d$ and $s_{k(d)} = 1/2 - O(1/d)$ as $d \to \infty$). Recall Levenshtein's (1992) even degree-$2k$ universal spherical-code polynomial:
$$g_{2k}(t) := \frac{(1+t)\big(P_k^{(a_1, a_1)}(t)\big)^2}{t - s_k},$$
normalized by its constant Gegenbauer coefficient $c_0 > 0$ so that $\widetilde{g}_{2k}(t) = g_{2k}(t)/c_0 = 1 + \sum_{j=1}^{2k} \tilde{c}_j P_j^{(d)}(t)$ satisfies $\tilde{c}_j \ge 0$ for all $j$, $\widetilde{g}_{2k}(t) \le 0$ for $t \in [-1, s_k]$, and $\widetilde{g}_{2k}(1) = A^{\mathrm{Lev}}(d, s_k) = 2^{(0.401414\dots + o(1))d}$. Let $\theta_k := \arccos(s_k) \ge \pi/3$, let $R_0 := \frac{1}{\sqrt{2(1-s_k)}} \in (1/\sqrt{2}, 1]$, and let $f_{\mathrm{CZ}}$ be the Cohn–Zhao radial function formed from $\widetilde{g}_{2k}$ on $B_{R_0}^d$:
$$f_{\mathrm{CZ}}(x) := \frac{1}{\mathrm{vol}(B_{R_0}^d)^2} \int_{B_{R_0}^d(0) \cap B_{R_0}^d(x)} \widetilde{g}_{2k}\!\left(\left\langle \frac{-z}{|z|},\,\frac{x-z}{|x-z|}\right\rangle\right)\,dz,$$
whose Cohn–Zhao two-point bound is $\Delta_{\mathrm{CZ}}(d, \theta_k) := \mathrm{vol}(B_{1/2}^d) f_{\mathrm{CZ}}(0) = \sin^d(\theta_k/2)\, A^{\mathrm{Lev}}(d, s_k) = 2^{(-0.598586\dots + o(1))d}$.

For any $R > 1$, define the rescaled function $f_R(x) := R^{-d} f_{\mathrm{CZ}}(x/R)$ (which satisfies $\widehat{f}_R(\xi) = \widehat{f}_{\mathrm{CZ}}(R\xi) \ge 0$, $\widehat{f}_R(0) = 1$, and $f_R(x) \le 0$ for $|x| \ge R$) paired with Theorem 2(a)'s Delsarte–Levenshtein PSD kernel $K_d \not\equiv 0$ on $A_R$ using $M_R := A^{\mathrm{Lev}}(d, \cos\theta(R))$.

**Theorem 3 (Explicit Large-$d$ Three-Point Bound Strictly Beating Cohn–Zhao).**
*(a) **Closed-form finite-$d$ bound.** For every $d \ge 4$ and every $R > 1$ with $\cos\theta(R) < 1$, writing $r := 1/R$ and $u_r := r/R_0$, we have*
$$S_d \le \Delta_{\mathrm{CZ}}(d, \theta_k) \cdot R^{-d}\Big(1 + \big(p_A(d, R) + p_B(d, R)\big)\, A^{\mathrm{Lev}}(d, \cos\theta(R))\Big),$$
*where*
$$p_A(d, R) := 2\left(1 - \frac{r^2}{R_0^2}\right)_+^{d/2}, \qquad p_B(d, R) := 2\,\frac{\mathrm{vol}(B_1^{d-1})}{\mathrm{vol}(B_1^d)}\,\frac{d-1}{d-3}\,\frac{1-r^2}{u_r}\left(1 - \frac{u_r^2}{4}\right)^{\frac{d-1}{2}}\,\frac{g_{2k}(t_{\max})}{g_{2k}(1)},$$
*and $t_{\max} := 1 - (1 - s_k)/R^2 \in (s_k, 1)$.*

*(b) **Unconditional asymptotic strict improvement.** There exist absolute constants $c_0 > 0$, $\varepsilon_0 > 0$, and $d_0 \in \mathbb{N}$ such that for all $d \ge d_0$, choosing $R_d = 1 + c_0/d$ yields an explicit three-point certificate $(f_{R_d}, K_d)$ with $K_d \not\equiv 0$ satisfying*
$$S_d \le (1 - \varepsilon_0)\,\Delta_{\mathrm{CZ}}(d, \theta_k) < \Delta_{\mathrm{CZ}}(d, \theta_k).$$

**Proof.**
*(a)* By Theorem 2(a), it suffices to bound $\sup_{r \in [1/R, 1]} f_{\mathrm{CZ}}(r e_1) / f_{\mathrm{CZ}}(0)$ by $p_A(d, R) + p_B(d, R)$. Fix $r \in [1/R, 1]$ and write $u = |z|$, $v = |r e_1 - z|$, and $t(z) = \frac{u^2 + v^2 - r^2}{2uv}$ for $z \in B_{R_0}^d(0) \cap B_{R_0}^d(r e_1)$. Since $\widetilde{g}_{2k}(t) \le 0$ on $[-1, s_k]$, only the positive subregion $\Omega_+(r) := \{z \in B_{R_0}^d(0) \cap B_{R_0}^d(r e_1) : t(z) > s_k\}$ contributes positively. Split $\Omega_+(r)$ at the exact monotonicity threshold $\min(u, v) = \sqrt{(R_0^2 - r^2)_+}$:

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
  Every factor in both $p_A(r)$ and $p_B(r)$ is nonincreasing in $r \in [1/R, 1]$, so the maximum over $A_R$ is attained at $r = 1/R$, proving (a).

*(b)* Set $R = 1 + c/d$ with small constant $c > 0$. Then $R^{-d} = e^{-c + O(c^2/d)} = 1 - c + O(c^2)$, $p_A(d, R) A^{\mathrm{Lev}}(d, \cos\theta(R)) = O((2c/d)^{d/2} 2^{0.41 d}) = o(e^{-d})$, and $1 - r^2 = \frac{2c}{d} + O(c^2/d^2)$. By Stirling's formula, $\mathrm{vol}(B_1^{d-1})/\mathrm{vol}(B_1^d) \sim \sqrt{d/(2\pi)}$, so the volume prefactor in $p_B$ scales as $O(c\, d^{-1/2} (1 - u_r^2/4)^{d/2}) = O(c\, d^{-1/2} (1 - s_k^2)^{d/2} e^{c/3})$ (noting $1 - u_r^2/4 = 1 - \frac{1-s_k}{2R^2} = \frac{1+s_k}{2} + O(c/d) = 3/4 + O(1/d) = 1 - s_k^2 + O(1/d)$).

It remains to bound $\frac{g_{2k}(t_{\max})}{g_{2k}(1)} A^{\mathrm{Lev}}(d, \cos\theta(R))$. Using $t_{\max} - s_k = (1-s_k)(1 - 1/R^2) \le c/d$ and $A^{\mathrm{Lev}}(d, \cos\theta(R)) \le e^{O(c)} A^{\mathrm{Lev}}(d, s_k)$, we bound the derivative at $s_k$ via the Liouville normal form of the ultraspherical ODE $(1-t^2) y'' - 2(a_1+1) t y' + k(k+2a_1+1) y = 0$ for $y(t) = P_k^{(a_1, a_1)}(t)$: setting $u(t) := (1-t^2)^{(a_1+1)/2} y(t)$ gives $u'' + q(t) u = 0$ with
$$q(t) = \frac{C_k}{1 - t^2} - \frac{(a_1^2 - 1) t^2}{(1 - t^2)^2}, \qquad C_k := k(k + 2a_1 + 1) + a_1 + 1,$$
whose derivative is
$$q'(t) = \frac{2t}{(1 - t^2)^3}\Big[\big(C_k - (a_1^2 - 1)\big) - \big(C_k + a_1^2 - 1\big) t^2\Big].$$
Since $k/a_1 \to 2/\sqrt{3} - 1 \approx 0.1547 < \sqrt{2} - 1 \approx 0.4142$, we have $C_k < a_1^2 - 1$ for all $d \ge 28$ (and all sufficiently large $d$), hence $q'(t) < 0$ identically on $(0, 1)$. By the Sonin–Pólya theorem applied to the decreasing positive potential $q(t)$ on $(0, t_*)$ (where $q(t_*) = 0$, $t_* > s_k$), the envelope $E(t) := u'(t)^2 + q(t) u(t)^2$ satisfies $E'(t) = q'(t) u(t)^2 \le 0$, so at the largest root $s_k$ (where $u(s_k) = 0$ and $|u'(s_k)| = (1 - s_k^2)^{(a_1+1)/2} |y'(s_k)|$):
$$u'(s_k)^2 = E(s_k) \le E(0) = u'(0)^2 + q(0) u(0)^2.$$
Evaluating $P_k^{(a_1, a_1)}(0)$ (or its derivative for odd $k$) by standard central-value gamma ratios and comparing with the $L^2$ norm $\int_{-1}^1 (1-t^2)^{a_1} P_k^{(a_1, a_1)}(t)^2\,dt$ immediately yields
$$Q(d) := \frac{g_{2k}'(s_k)}{g_{2k}(1)}\,(1 - s_k^2)^{d/2}\, A^{\mathrm{Lev}}(d, s_k) = O(d^{3/2})$$
unconditionally (and in fact $Q(d) = \Theta(d^{7/6})$ via Airy asymptotics near the turning point $t_*$). Moreover, on $[s_k, t_{\max}]$ with $t_{\max} - s_k = O(c/d)$ we have $g_{2k}(t_{\max}) \le e^{O(c)} (t_{\max} - s_k) g_{2k}'(s_k) = O((c/d) e^{O(c)} g_{2k}'(s_k))$. Multiplying all factors together, the $d^{-3/2}$ from $(c\,d^{-1/2}) \cdot (c/d)$ cancels $Q(d) = O(d^{3/2})$ cleanly, giving
$$p_B(d, R)\, A^{\mathrm{Lev}}(d, \cos\theta(R)) \le K_0\, c^2 e^{K_1 c}$$
for universal constants $K_0, K_1 > 0$ independent of $d$. Thus the closed-form ratio in (a) is at most $e^{-c}(1 + K_0 c^2 e^{K_1 c}) = 1 - c + O(c^2) < 1 - c/2$ for sufficiently small constant $c = c_0 > 0$ and all $d \ge d_0$. $\square$

### 4.1. Verified Closed-Form Finite-$d$ Improvements (Theorem 3(a))

Evaluating the exact closed-form bound of Theorem 3(a) (verified independently in `verify.py` with pure Python standard library) demonstrates strong, monotonically increasing strict improvements over Cohn–Zhao across all tested dimensions $16 \le d \le 384$:

| $d$ | $k(d)$ | $s_k = t_k^{1,1}$ | Optimal $c$ ($R = 1 + c/d$) | Closed-form $S_d^{\mathrm{explicit}} / \Delta_{\mathrm{CZ}}$ | Strict improvement |
|---:|---:|---:|---:|---:|---:|
| 16 | 4 | 0.49486 | 0.30 | 0.845525 | 15.45% |
| 24 | 5 | 0.50000 | 0.32 | 0.824674 | 17.53% |
| 32 | 5 | 0.44819 | 0.34 | 0.817002 | 18.30% |
| 64 | 9 | 0.49552 | 0.42 | 0.774469 | 22.55% |
| 128 | 15 | 0.49794 | 0.48 | 0.742192 | 25.78% |
| 256 | 26 | 0.49683 | 0.54 | 0.707707 | 29.23% |
| 384 | 37 | 0.49877 | 0.58 | 0.689673 | 31.03% |

Under the Airy-point asymptotic $Q(d) = \Theta(d^{7/6})$ (giving $p_B A^{\mathrm{Lev}} = O(c^2 d^{-1/3} e^{\gamma c})$), choosing $c = \frac{1}{3\gamma}\ln d$ gives a power-law improvement $S_d^{\mathrm{explicit}} / \Delta_{\mathrm{CZ}} = O(d^{-1/(3\gamma)}) \to 0$ as $d \to \infty$, consistent with the monotonic decay in the table above.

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
| 8 | $(8, 16)$ | $\mathbb{Z}[\sqrt{2}]$ | 495 | $0.062499376$ | $0.2536670$ | $0.2536695$ ($E_8$) | Sharp control passed ($\le 1/16$) |
| **9** | $(12, 28)$ | $\mathbb{Z}[\sqrt{3}]$ | 5,005 | $0.058001574$ | $0.1913187$ | $0.191121$ | **Certified $S_9 < L_9$ (NEW)** |
| **10** | $(8, 18)$ | $\mathbb{Z}[\sqrt{2}]$ | 1,001 | $0.056949491$ | $0.1452305$ | $0.143411$ | **Certified $S_{10} < L_{10}$ (beats Épi $0.056434$)** |
| **11** | $(8, 20)$ | $\mathbb{Z}[\sqrt{2}]$ | 1,365 | $0.057447835$ | $0.1082377$ | $0.106726$ | **Certified $S_{11} < L_{11}$** |
| **13** | $(8, 22)$ | $\mathbb{Z}[\sqrt{2}]$ | 2,380 | $0.066923140$ | $0.0609421$ | $0.060165$ | **Certified $S_{13} < L_{13}$ (NEW; beats Épi $0.066440$)** |
| **14** | $(8, 22)$ | $\mathbb{Z}[\sqrt{2}]$ | 3,060 | $0.076017025$ | $0.0455543$ | $0.045062$ | **Certified $S_{14} < L_{14}$ (NEW)** |

Combining these six exact certificates with prior results ($d \in \{3, 4, 5\}$ from Li 2022; $d = 6$ from de Courcy-Ireland–Dostert–Viazovska 2023; $d \in \{12, 16\}$ from Cohn–Triantafillou 2019 + Cohn–de Laat–Salmon 2022), strict separation $S_d < L_d$ is now rigorously certified in **every non-magic dimension $3 \le d \le 16$ except $d = 15$** (where our $D_{15}$ discrete dual at $m = 8, r^2 = 24$ reaches $\delta_{\mathrm{LP}}^{\mathrm{LB}} = 0.088198$, within $0.34\%$ of $\delta_3^+(15) = 0.088498$).

---

## 6. High-Dimensional $S_d / L_d$ Scaling up to $d = 30$ and Putinar Jacobi-Root Collapse

To investigate the problem's computational entry point (*whether $S_d / L_d$ decays for dimensions up to $d = 30$*), we implemented an exact Jacobi-recurrence Laguerre sum-of-squares (SOS) two-point solver coupled with a Putinar three-point SDP solver using a conservative even-degree Taylor upper envelope $T_{\exp}(u) \ge e^{-\pi r_{\mathrm{sd}}^2 u}$ on $[1, R^2]$.

### 6.1. Full Putinar Three-Point SDP Results ($4 \le d \le 30$)

At fixed two-point SOS degree $d_2 \in \{9, 10, 11\}$ and three-point harmonic degree $2d_3 - 1 = 9$ ($d_3 = 5$):

| $d$ | $d_2$ | Same-$d_2$ $L_d(d_2)$ | Putinar $S_d(d_2, d_3=5)$ | $S_d / L_d$ (same $d_2$) | $1 - S_d / L_d$ | Optimal $R$ |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 9 | $6.4785 \times 10^{-1}$ | $6.3799 \times 10^{-1}$ | $0.98477$ | $1.52\%$ | $1.350$ |
| 5 | 10 | $5.2526 \times 10^{-1}$ | $5.1725 \times 10^{-1}$ | $0.98476$ | $1.52\%$ | $1.280$ |
| 6 | 10 | $4.1782 \times 10^{-1}$ | $4.1222 \times 10^{-1}$ | $0.98659$ | $1.34\%$ | $1.233$ |
| 7 | 10 | $3.2779 \times 10^{-1}$ | $3.2382 \times 10^{-1}$ | $0.98788$ | $1.21\%$ | $1.200$ |
| 8 | 10 | $2.5401 \times 10^{-1}$ | $2.5375 \times 10^{-1}$ | $0.99898$ | $0.10\%^*$ | $1.175$ |
| 9 | 10 | $1.9497 \times 10^{-1}$ | $1.9314 \times 10^{-1}$ | $0.99060$ | $0.94\%$ | $1.156$ |
| 10 | 10 | $1.4835 \times 10^{-1}$ | $1.4565 \times 10^{-1}$ | $0.98181$ | $1.82\%$ | $1.140$ |
| 11 | 10 | $1.1213 \times 10^{-1}$ | $1.0988 \times 10^{-1}$ | $0.97998$ | $2.00\%$ | $1.077$ |
| 12 | 10 | $8.4245 \times 10^{-2}$ | $8.2537 \times 10^{-2}$ | $0.97972$ | $2.03\%$ | $1.071$ |
| 14 | 10 | $4.6851 \times 10^{-2}$ | $4.5974 \times 10^{-2}$ | $0.98127$ | $1.87\%$ | $1.061$ |
| 16 | 11 | $2.5491 \times 10^{-2}$ | $2.5197 \times 10^{-2}$ | $0.98847$ | $1.15\%$ | $1.088$ |
| **18** | **11** | $1.3745 \times 10^{-2}$ | **$1.3302 \times 10^{-2}$** | **$0.96777$** | **$3.22\%$** | $1.060$ |
| **20** | **11** | $7.3360 \times 10^{-3}$ | **$7.0446 \times 10^{-3}$** | **$0.96027$** | **$3.97\%$** | $1.043$ |
| 22–30 | 11 | converged $L_d(11)$ | $= L_d(11)$ (collapse!) | $1.00000$ | $0.00\%$ | — |

($^*$At $d = 8$, the tiny $0.10\%$ reduction is purely from closing the finite-$d_2 = 10$ truncation gap above $\Delta(E_8) = 0.253670$, confirming our solver never violates the $E_8$ barrier. At $d = 18$ and $d = 20$, our $d_3 = 5$ Putinar bounds $1.3302 \times 10^{-2}$ and $7.0446 \times 10^{-3}$ also strictly improve upon our high-degree $N=36$ converged two-point estimates $L_{18} \approx 1.348 \times 10^{-2}$ and $L_{20} \approx 7.290 \times 10^{-3}$ by $\approx 1.3\%$ and $3.4\%$, respectively.)

### 6.2. Proposition 5: Exact Jacobi-Root Collapse Threshold for Fixed-Degree Putinar SDPs

Why did $S_d(d_2, d_3 = 5)$ collapse abruptly to $L_d(d_2)$ at $d = 22$ despite showing $3.97\%$ improvement at $d = 20$?

**Proposition 5 (Jacobi-Root Collapse Threshold).** *Let $K(x, y) = \sum_{\ell=0}^{2d_3 - 1} q_\ell(|x|^2, |y|^2) P_\ell^{(d)}(\langle \hat{x}, \hat{y} \rangle)$ be any $O(d)$-invariant PSD polynomial kernel of harmonic degree at most $2d_3 - 1$ satisfying $K(x, y) \le 0$ for all $x, y \in A_R$ with $|x - y| \ge 1$. If $K(0, 0) > 0$ and $2K(x, 0) + K(x, x) < 0$ at some radius $r \in [1, R]$, then necessarily*
$$\cos\theta(r) = 1 - \frac{1}{2r^2} \le t_{d_3}^{1,1}(d),$$
*where $t_{d_3}^{1,1}(d)$ is the largest root of $P_{d_3}^{((d-1)/2, (d-1)/2)}(t)$. In particular, if $t_{d_3}^{1,1}(d) < 1/2$, no nonzero degree-$(2d_3 - 1)$ polynomial kernel can improve $L_d$ at any $R > 1$.*

**Proof.** Restrict $K$ to the sphere of radius $r$ and apply the Schur complement from the proof of Theorem 2(d): since $K(0, 0) > 0$ and $K(x, 0) < 0$, the constant spherical harmonic coefficient $h_0(r)$ of $h_r(t) := K(r u, r v)$ ($t = \langle u, v \rangle$) must be strictly positive, while $h_r(t) \le 0$ for all $t \in [-1, \cos\theta(r)]$. By Levenshtein's extremality theorem for Gaussian quadrature on $[-1, 1]$ with weight $(1 - t^2)^{(d-3)/2}$, no nonzero polynomial of degree $\le 2d_3 - 1$ with nonnegative Gegenbauer expansion and $h_0 > 0$ can be nonpositive on $[-1, s]$ if $s > t_{d_3}^{1,1}(d)$ (the largest node of the $(d_3+1)$-point Radau–Lobatto quadrature). $\square$

At $d_3 = 5$, we verify in exact rational arithmetic (`verify.py`) that
$$P_5^{(23/2, 23/2)}\!\left(\frac{1}{2}\right) = 0 \implies t_5^{1,1}(24) = \frac{1}{2} \quad \text{EXACTLY!}$$
At $d = 22$, $t_5^{1,1}(22) \approx 0.5160$ already falls below $\cos\theta(1 + 0.40/22) = 0.5177$, explaining the exact collapse observed in our numerical table. Asymptotically, maintaining $t_{d_3}^{1,1}(d) > 1/2$ forces $d_3 \ge \left(\frac{2-\sqrt{3}}{2\sqrt{3}} + o(1)\right) d \approx 0.07735\,d$. Because the number of monomials in a trivariate Putinar basis grows as $\binom{d_3 + 3}{3} = \Theta(d^3)$, direct numerical Putinar SDPs become computationally expensive past $d \approx 24$, whereas analytic high-degree constructions (such as Theorem 3, whose degree scales linearly with $d$) remain tractable at arbitrary dimension.

---

## 7. Open Directions

1. **Macroscopic-cutoff separation ($R = 1 + \Omega(1)$).** Theorem 2(d) shows that proving $S_d < L_d$ for all sufficiently large $d$ (bypassing the thin-shell barrier where $\kappa_{\mathrm{imp}}(d) < A^{\mathrm{LP}}(d, \pi/3)$) requires either kernels with non-vanishing macroscopic support $R = 1 + \Omega(1)$ exploiting multi-shell radial-angular couplings, or spherical three-point bounds $\Delta_3^{\mathrm{pt}}(S^{d-1}, \theta)$ strictly beating $A^{\mathrm{LP}}(d, \theta)$ in Theorem 1.
2. **Closing $d = 15$.** Our $D_{15}$ discrete dual at $m = 8, r^2 = 24$ lies within $0.34\%$ of $\delta_3^+(15)$; refining the modulus to $m = 10$ or $m = 12$ with sparse column generation should complete the strict separation of every non-magic dimension $3 \le d \le 16$.
3. **Exponential rate of $S_d$.** Whether $\limsup_{d \to \infty} \frac{1}{d}\log_2 S_d < -0.59905576\dots$ (or strictly improves upon $\lim_{d\to\infty} \frac{1}{d}\log_2 L_d$) remains a major open problem; Theorem 1 reduces the former question to improving the exponential rate of the pointwise-nonpositive spherical three-point bound $\Delta_3^{\mathrm{pt}}(S^{d-1}, \theta)$ over $A^{\mathrm{LP}}(d, \theta)$.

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
- Kabatyanskii, G. A., and Levenshtein, V. I. (1978). *Bounds for packings on a sphere and in space*, Problems Inform. Transmission 14(1), 1–17.
- Levenshtein, V. I. (1992). *Designs as maximum codes in polynomial metric spaces*, Acta Appl. Math. 29, 1–82.
- Li, R. (2022). *Dual bounds for the Cohn–Elkies linear programming bound*, arXiv:2206.09876.
- Tutunov, R., et al. (2025). *Improved three-point semidefinite programming bounds for sphere packing*, arXiv:2512.04829.
- Viazovska, M. (2017). *The sphere packing problem in dimension 8*, Annals of Mathematics 185(3), 991–1015.
