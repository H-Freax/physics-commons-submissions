# Rigorous Upper Bound $C(2) \le 1.495215$ on the Two-Electron Three-Dimensional Coulomb Lieb–Oxford Constant

**Problem:** Physics Commons `PC-5589` — Exact optimal two-electron Lieb–Oxford constant $C(2)$ in three dimensions  
**Main Theorem:** For every nonnegative density $\rho \in L^1(\mathbb{R}^3) \cap L^{4/3}(\mathbb{R}^3)$ with $\int_{\mathbb{R}^3} \rho(x)\,dx = 2$,
$$
U[\rho] - V_2[\rho] \;\le\; 1.4952147046943 \int_{\mathbb{R}^3} \rho(x)^{4/3}\,dx \;<\; 1.495215 \int_{\mathbb{R}^3} \rho(x)^{4/3}\,dx,
$$
and hence the sharp two-electron Lieb–Oxford constant satisfies
$$
1.2565571895916 \;<\; C(2) \;\le\; 1.495215.
$$
This strictly improves the best previously published rigorous upper bound $C(2) \le C_{\mathrm{LO}} \le 1.5342$ (Li, *Phys. Rev. A* 114, 062811, 2026) by $0.038985$, closing $14.04\%$ of the previously open gap $[1.256557, 1.5342]$ between the sharp radial lower bound and the universal upper bound.

---

## 1. Notation and Problem Statement

For $\rho \ge 0$ in $L^1(\mathbb{R}^3) \cap L^{4/3}(\mathbb{R}^3)$ with $\int_{\mathbb{R}^3} \rho = 2$, let
$$
U[\rho] := D(\rho, \rho) = \frac{1}{2}\iint_{\mathbb{R}^3 \times \mathbb{R}^3} \frac{\rho(x)\rho(y)}{|x - y|}\,dx\,dy,
\qquad
I[\rho] := \int_{\mathbb{R}^3} \rho(x)^{4/3}\,dx,
$$
and
$$
V_2[\rho] := \inf\left\{ \iint_{\mathbb{R}^3 \times \mathbb{R}^3} \frac{dP(x_1, x_2)}{|x_1 - x_2|} \;:\; P \in \mathcal{P}_{\mathrm{sym}}(\mathbb{R}^3 \times \mathbb{R}^3),\; 2(\pi_1)_\# P = \rho(x)\,dx \right\},
$$
where $D(\nu_1, \nu_2) := \frac{1}{2}\iint |x - y|^{-1}\,d\nu_1(x)\,d\nu_2(y)$ is the Coulomb bilinear form. Note that by $L^1 \cap L^{4/3}$ interpolation, $\rho \in L^{6/5}(\mathbb{R}^3)$, so $U[\rho] < \infty$ by the Hardy–Littlewood–Sobolev inequality. The sharp two-particle Lieb–Oxford constant is
$$
C(2) := \sup_{\substack{\rho \ge 0,\; \rho \in L^1 \cap L^{4/3}(\mathbb{R}^3)\\ \int_{\mathbb{R}^3} \rho = 2}} \frac{U[\rho] - V_2[\rho]}{I[\rho]}.
$$

---

## 2. Analytical Framework: $N=2$ Mass-Coupled Onsager + Neutral Coulomb-Channel Inequality

The universal Lieb–Oxford proofs of Lieb–Oxford (1981), Lewin–Lieb–Seiringer (2022), and Li (2026) cannot subtract a positive multiple $\lambda U[\rho]$ from the Hartree error because $\sup_{\int \rho = N} U[\rho] / I[\rho] = N^{2/3} C_1 \to \infty$ as $N \to \infty$. For fixed particle number $N = 2$, however, $U[\rho] \le 2^{2/3} C_1 I[\rho]$ holds with the finite sharp Lane–Emden constant $C_1 \approx 1.091817186$. Subtracting $\lambda U[\rho]$ with $\lambda \in (0, 1)$ directly cuts off the positive outer support of the Onsager remainder kernel $\Psi(a, b)$ and breaks the diagonal integral constraint imposed on universal ($N \to \infty$) neutral-channel bounds.

### Theorem 1 (Fixed-Mass Two-Electron Upper Bound)

Let $\mu = \sum_{i=1}^K w_i \sigma_{r_i}$ be a radial probability measure supported in the closed unit ball $B_1(0) \subset \mathbb{R}^3$, where $\sigma_r$ denotes the uniform probability measure on the sphere $\{|x| = r\}$, with radii $0 < r_1 < \dots < r_K = 1$ and weights $w_i \ge 0$, $\sum_{i=1}^K w_i = 1$. Let $\sigma_1, \dots, \sigma_L$ be neutral signed radial measures supported in $B_1(0)$ of the form
$$
\sigma_\ell = v_{\ell, 0}\,\delta_0 + \sum_{i=1}^K v_{\ell, i}\,\sigma_{r_i}, \qquad v_{\ell, 0} + \sum_{i=1}^K v_{\ell, i} = 0 \quad (\ell = 1, \dots, L),
$$
and let $\lambda \in (0, 1)$. For $a, b \ge 0$ define the symmetric kernel
$$
\Psi(a, b) := a^3 b^3 \left[ (1 - \lambda) - 2 D(\mu_{0, a}, \mu_{e_1, b}) + \sum_{\ell=1}^L 2 D(\sigma_{\ell, 0, a}, \sigma_{\ell, e_1, b}) \right],
$$
where for any radial measure $\tau$, $\tau_{v, s}$ denotes $\tau$ dilated by $1/s$ and centered at $v$ (i.e., $d\tau_{v, s}(y) = d\tau(s(y - v))$), and $e_1 = (1, 0, 0)$. Suppose $f : [0, \infty) \to [0, \infty)$ is a nonnegative measurable function satisfying
$$
\Psi(a, b) \;\le\; f(a) + f(b) \qquad \forall a, b \ge 0,
\tag{1}
$$
with $I[f] := 4\pi \int_0^\infty f(a)\,a^{-5}\,da < \infty$. Then
$$
C(2) \;\le\; \lambda \cdot 2^{2/3} C_1 \;+\; \frac{3}{2}\Big(2\,I[f]\,D(\mu, \mu)^2\Big)^{1/3},
\tag{2}
$$
where $C_1 := \sup_{\rho \ge 0,\; \int \rho = 1} U[\rho] / I[\rho]$ is the sharp one-electron Lane–Emden constant.

### Proof of Theorem 1

Fix any $\rho \in L^1(\mathbb{R}^3) \cap L^{4/3}(\mathbb{R}^3)$ with $\rho \ge 0$ and $\int_{\mathbb{R}^3} \rho = 2$, any $t > 0$, and any symmetric probability measure $P$ on $\mathbb{R}^3 \times \mathbb{R}^3$ with marginal $\rho/2$. For $x \in \mathbb{R}^3$ with $\rho(x) > 0$, define the locally rescaled radial measures
$$
\mu_{x, t} := \mu_{x,\, t\rho(x)^{1/3}}, \qquad \sigma_{\ell, x, t} := \sigma_{\ell,\, x,\, t\rho(x)^{1/3}} \quad (\ell = 1, \dots, L),
$$
and set $\mu_{x, t} = \sigma_{\ell, x, t} = 0$ where $\rho(x) = 0$. Define the smeared densities
$$
\eta_t(z) := \int_{\mathbb{R}^3} \rho(x)\,d\mu_{x, t}(z), \qquad \Sigma_{\ell, t}(z) := \int_{\mathbb{R}^3} \rho(x)\,d\sigma_{\ell, x, t}(z).
$$

**Step 1 (Newton + Onsager for $N = 2$).** For all $x_1, x_2 \in \mathbb{R}^3$ with $\rho(x_1)\rho(x_2) > 0$, Newton's theorem for radial probability measures implies $|x_1 - x_2|^{-1} \ge 2 D(\mu_{x_1, t}, \mu_{x_2, t})$. Since $D(\nu, \nu) = \frac{1}{4\pi^2} \int_{\mathbb{R}^3} |\widehat{\nu}(k)|^2 |k|^{-2}\,dk \ge 0$ for every finite signed measure $\nu$ of finite Coulomb energy, applying positivity to $\mu_{x_1, t} + \mu_{x_2, t} - \eta_t$ gives
$$
\frac{1}{|x_1 - x_2|}
\;\ge\; D(\mu_{x_1, t} + \mu_{x_2, t}, \mu_{x_1, t} + \mu_{x_2, t}) - D(\mu_{x_1, t}, \mu_{x_1, t}) - D(\mu_{x_2, t}, \mu_{x_2, t})
$$
$$
\;\ge\; -D(\eta_t, \eta_t) + 2 D(\mu_{x_1, t} + \mu_{x_2, t}, \eta_t) - t\,D(\mu, \mu)\big(\rho(x_1)^{1/3} + \rho(x_2)^{1/3}\big),
$$
using $D(\mu_{x, t}, \mu_{x, t}) = t\rho(x)^{1/3} D(\mu, \mu)$. Integrating against $P(x_1, x_2)$ (whose summed marginals equal $\rho$) and taking the infimum over $P$ yields
$$
V_2[\rho] \;\ge\; D(\eta_t, \eta_t) - t\,D(\mu, \mu)\,I[\rho],
$$
and hence
$$
U[\rho] - V_2[\rho] \;\le\; D(\rho, \rho) - D(\eta_t, \eta_t) + t\,D(\mu, \mu)\,I[\rho].
\tag{3}
$$

**Step 2 (Positive Coulomb Channels and $\lambda U[\rho]$ Split).** For each $\ell \in \{1, \dots, L\}$, because $\sigma_\ell$ is a finite linear combination of $\delta_0$ and spheres $\sigma_{r_i}$, the smeared charge $\Sigma_{\ell, t}$ satisfies $|\Sigma_{\ell, t}| \le C_\ell \rho$ in $L^{6/5}$? More precisely, since each $\sigma_{r_i, x, t}$ is a probability measure and $\widehat{\sigma}_{r}(q) = \sin(qr)/(qr)$ is bounded by $1$, by Minkowski's inequality and Hardy–Littlewood–Sobolev each spherical component of $\Sigma_{\ell, t}$ has finite Coulomb energy: specifically, for any radial probability measure $\tau$,
$$
D(\tau_t, \tau_t) = \frac{1}{2}\iint \rho(x)\rho(y)\, 2 D(\tau_{x, t}, \tau_{y, t})\,dx\,dy \le \frac{1}{2}\iint \frac{\rho(x)\rho(y)}{|x - y|}\,dx\,dy = U[\rho] < \infty.
$$
By Cauchy–Schwarz in the Coulomb inner product, $\Sigma_{\ell, t}$ has finite Coulomb energy and $D(\Sigma_{\ell, t}, \Sigma_{\ell, t}) \ge 0$. Adding $\sum_{\ell=1}^L D(\Sigma_{\ell, t}, \Sigma_{\ell, t}) \ge 0$ to (3) and splitting $D(\rho, \rho) = \lambda U[\rho] + (1 - \lambda) U[\rho]$ gives
$$
U[\rho] - V_2[\rho]
\;\le\; \lambda U[\rho] + t\,D(\mu, \mu)\,I[\rho]
+ \frac{1}{2}\iint_{\mathbb{R}^3 \times \mathbb{R}^3} \frac{\rho(x)\rho(y)}{|x - y|}\left[ (1 - \lambda) - 2 D(\mu_{x, t}, \mu_{y, t}) + \sum_{\ell=1}^L 2 D(\sigma_{\ell, x, t}, \sigma_{\ell, y, t}) \right] dx\,dy.
$$
By translational and rotational invariance and scaling of the Coulomb kernel, setting $a = t \rho(x)^{1/3}|x - y|$ and $b = t \rho(y)^{1/3}|x - y|$, we have $\rho(x)\rho(y) = a^3 b^3 / (t^6 |x - y|^6)$ and
$$
|x - y|\cdot 2D(\tau_{x, t}, \tau'_{y, t}) = 2 D(\tau_{0, a}, \tau'_{e_1, b}).
$$
Thus the double integral equals
$$
\frac{1}{2 t^6}\iint_{\mathbb{R}^3 \times \mathbb{R}^3} \frac{\Psi\big(t\rho(x)^{1/3}|x - y|,\, t\rho(y)^{1/3}|x - y|\big)}{|x - y|^7}\,dx\,dy.
$$

**Step 3 (Control Function Reduction and Scale Optimization).** Applying (1) pointwise, Tonelli's theorem for the nonnegative measurable function $f$, symmetry in $(x, y)$, and the change of variables $z = t \rho(x)^{1/3}(y - x)$ (for $\rho(x) > 0$) gives
$$
\frac{1}{2 t^6}\iint \frac{\Psi(a, b)}{|x - y|^7}\,dx\,dy
\;\le\; \frac{1}{t^6}\iint \frac{f\big(t\rho(x)^{1/3}|x - y|\big)}{|x - y|^7}\,dx\,dy
\;=\; \frac{I[f]}{t^2}\,I[\rho].
$$
Since $\int \rho = 2$, the rescaled density $\tilde\rho := \rho/2$ has unit mass, so $U[\rho] = 4 U[\tilde\rho] \le 4 C_1 I[\tilde\rho] = 2^{2/3} C_1 I[\rho]$. Combining everything yields
$$
\frac{U[\rho] - V_2[\rho]}{I[\rho]} \;\le\; \lambda \cdot 2^{2/3} C_1 + t\,D(\mu, \mu) + \frac{I[f]}{t^2} \qquad \forall t > 0.
$$
Choosing the optimal $t = (2 I[f] / D(\mu, \mu))^{1/3} > 0$ yields (2). $\square$

---

## 3. Explicit Algebraic Structure of $\Psi(a, b)$ and Exact Certification Lemmas

Write $r_0 := 0$ (representing $\delta_0$) and $0 < r_1 < \dots < r_K = 1$, and define the symmetric effective coefficient matrix $W^{\mathrm{eff}} \in \mathbb{Q}^{(K+1)\times(K+1)}$ by
$$
W^{\mathrm{eff}}_{ij} := w_i w_j\,\mathbf{1}_{i \ge 1, j \ge 1} - \sum_{\ell=1}^L v_{\ell, i} v_{\ell, j}.
$$
Let $K_{r, s}(a, b) := 1 - 2 D(\sigma_{r, 0, a}, \sigma_{s, e_1, b}) \in [0, 1]$ and $\Phi_{r, s}(a, b) := a^3 b^3 K_{r, s}(a, b)$. Because $\sum_{i=1}^K w_i = 1$ and $\sum_{i=0}^K v_{\ell, i} = 0$, we have the exact identity
$$
\Psi(a, b) = -\lambda a^3 b^3 + \sum_{i=0}^K \sum_{j=0}^K W^{\mathrm{eff}}_{ij}\,\Phi_{r_i, r_j}(a, b),
\tag{4}
$$
where:
- $\Phi_{0, 0}(a, b) \equiv 0$;
- $\Phi_{0, s}(a, b) = a^3 b^3 (1 - b/s)_+$ and $\Phi_{r, 0}(a, b) = a^3 b^3 (1 - a/r)_+$;
- for $r, s > 0$, by the exact two-sphere Coulomb interaction formula (Lewin–Lieb–Seiringer 2022, Lemma 3),
$$
\Phi_{r, s}(a, b)
= \frac{a^2 b^2}{4 r s}\Big[ (r b + s a - a b)_+^2 - (|r b - s a| - a b)_+^2 \Big]
$$
$$
= \frac{b^2}{4 r s}\Big[ a^2\big(r b + (s - b) a\big)_+^2 - a^2\big(r b - (s + b) a\big)_+^2 - a^2\big((s - b) a - r b\big)_+^2 \Big].
\tag{5}
$$
Note that in the second line, $(|r b - s a| - a b)_+^2 = (r b - s a - a b)_+^2 + (s a - r b - a b)_+^2$ holds identically because $r b - s a > a b \ge 0$ and $s a - r b > a b \ge 0$ have disjoint supports.

### Lemma 1 (Exact Lane–Emden Constant $C_1$)
The sharp one-electron constant $C_1 = \sup_{\int \rho = 1} U[\rho] / I[\rho]$ is attained by the compactly supported radial Lane–Emden $n = 3$ profile $\rho(r) \propto \theta(r)_+^3$, where $\theta'' + \frac{2}{r}\theta' + \theta^3 = 0$, $\theta(0) = 1$, $\theta'(0) = 0$ (Lieb–Oxford 1981, Appendix A). Letting $\xi_1 > 0$ be the first positive zero of $\theta$ and $\omega_3 := -\xi_1^2 \theta'(\xi_1) = \int_0^{\xi_1} r^2 \theta(r)^3\,dr$, the Pohozaev identity yields
$$
C_1 = 3\left(\frac{\pi}{16\,\omega_3^2}\right)^{1/3}, \qquad 2^{2/3} C_1 = 3\left(\frac{\pi}{4\,\omega_3^2}\right)^{1/3}.
$$
Moreover, for any $r_L \in (0, \xi_1)$ on which $\theta(r) > 0$ throughout $[0, r_L]$, the function $\psi(r) := r^2 \theta'(r)$ satisfies $\psi'(r) = -r^2 \theta(r)^3 < 0$, so $\omega_3 = -\psi(\xi_1) > -\psi(r_L)$.

*Verification:* On $[0, 1/2]$, expanding $\theta(r) = \sum_{k=0}^\infty c_k r^{2k}$ gives $(2k)(2k+1)c_k = -\sum_{i+j+l=k-1} c_i c_j c_l$. By induction $|c_k| \le 1$ for all $k \ge 0$, since the number of nonnegative triples $(i, j, l)$ summing to $k - 1$ is $k(k+1)/2$ and $\frac{k(k+1)/2}{2k(2k+1)} = \frac{k+1}{4(2k+1)} \le \frac{1}{4} < 1$; this also proves $\theta(r) \ge 1 - \sum_{k=1}^\infty (1/2)^{2k} = 2/3 > 0$ on $[0, 1/2]$. Summing $35$ terms with exact geometric tail bounds in 30-digit `mpmath.iv` encloses $(\theta(1/2), \psi(1/2))$, and validated Picard–Lindelöf + order-14 Taylor stepping certifies $\theta > 0$ on $[0, r_L]$ for $r_L = 6.896728515625$, giving
$$
\omega_3 > 2.01823594465493, \qquad C_1 \le 1.09181718806236, \qquad 2^{2/3} C_1 \le 1.73315175288714.
$$

### Lemma 2 (Global Monotonicity of $K_{r, s}$)
For all $r, s \ge 0$, $K_{r, s}(a, b)$ is non-increasing in $a > 0$ and non-increasing in $b > 0$.

*Proof:* For $r = 0$ or $s = 0$ this is immediate from $(1 - b/s)_+$ and $(1 - a/r)_+$. For $r, s > 0$, setting $R = r/a$ and $S = s/b$, $K_{r, s} = 0$ for $R + S \le 1$, $K_{r, s} = 1 - 1/R$ for $R - S \ge 1$, $K_{r, s} = 1 - 1/S$ for $S - R \ge 1$, and $K_{r, s} = (R + S - 1)^2 / (4RS)$ for $|R - S| < 1 < R + S$, whose partial derivative in $R$ is $(R + S - 1)(R - S + 1)/(4 R^2 S) > 0$. Thus $K_{r, s}$ is non-decreasing in $R$ and $S$, hence non-increasing in $a$ and $b$. $\square$

### Lemma 3 (Convex-Chord $C^{1, 1}$ Four-Corner Bound)
Let $B = [a_1, a_2] \times [b_1, b_2] \subset [0, \infty)^2$ be a rectangle whose open interior contains no line $a = r_i$ or $b = r_j$ ($i, j \ge 1$), and let $f$ be affine on $[a_1, a_2]$ and affine on $[b_1, b_2]$. Then $G(a, b) := \Psi(a, b) - f(a) - f(b)$ belongs to $C^{1, 1}(B)$, and if $\partial_{aa} \Psi(a, b) \ge -M_{aa}$ and $\partial_{bb} \Psi(a, b) \ge -M_{bb}$ a.e. on $B$ with $M_{aa}, M_{bb} \ge 0$, then
$$
\max_{(a, b) \in B} G(a, b)
\;\le\; \max_{(a, b) \in \{a_1, a_2\} \times \{b_1, b_2\}} G(a, b)
\;+\; \frac{M_{aa}}{8}(a_2 - a_1)^2 + \frac{M_{bb}}{8}(b_2 - b_1)^2.
\tag{6}
$$

*Proof:* On $B$, the terms $\Phi_{0, s}$ and $\Phi_{r, 0}$ are smooth polynomials (no knot line crosses the interior of $B$), and each branch $a^2(c_0 + c_1 a)_+^2$ in (5) is $C^{1, 1}$ with weak second derivative $(2 c_0^2 + 12 c_0 c_1 a + 12 c_1^2 a^2)\,\mathbf{1}_{c_0 + c_1 a > 0}$. Since $f'' = 0$ on $(a_1, a_2)$ and $(b_1, b_2)$, for fixed $b \in [b_1, b_2]$ the function $h(a) := G(a, b) - L_a(a) + \frac{M_{aa}}{2}(a - a_1)(a - a_2)$ (where $L_a$ is the linear chord of $a \mapsto G(a, b)$ on $[a_1, a_2]$) has $h'' \ge 0$ a.e. and $h(a_1) = h(a_2) = 0$, so $h \le 0$ on $[a_1, a_2]$. Hence
$$
G(a, b) \le \max\big(G(a_1, b),\, G(a_2, b)\big) + \frac{M_{aa}}{8}(a_2 - a_1)^2.
$$
Applying the same 1D estimate in $b$ at $a = a_1$ and $a = a_2$ gives (6). Moreover, by symmetry $\Psi(a, b) = \Psi(b, a)$, $\partial_{bb}\Psi(a, b) = (\partial_{aa}\Psi)(b, a)$. $\square$

### Lemma 4 (Exact Infinite-Tail Bound)
For every $r, s \in (0, 1]$, every $a > 0$, and every $b \ge B > 1$, the difference $\delta_{r, s}(a, b) := K_{r, s}(a, b) - (1 - a/r)_+$ satisfies
$$
0 \;\le\; \delta_{r, s}(a, b) \;\le\; \frac{s}{4(B - s)}\,\mathbf{1}_{\left[\frac{r}{1 + s/B},\; \frac{r}{1 - s/B}\right]}(a).
\tag{7}
$$
Consequently, since every channel $\sigma_\ell$ is strictly neutral ($\sum_{j=0}^K v_{\ell, j} = 0$) and $K_{0, r_j}(a, b) = (1 - b/r_j)_+ = 0$ for $b \ge B > 1$, for every $a \in [0, 2]$ and every $b \ge B > 1$,
$$
\frac{\Psi(a, b)}{b^3}
\;\le\; a^3 \left[ -\lambda + \sum_{i=1}^K w_i \left(1 - \frac{a}{r_i}\right)_+ + \sum_{i, j = 1}^K \max(W^{\mathrm{eff}}_{ij}, 0)\,\frac{r_j}{4(B - r_j)}\,\mathbf{1}_{\left[\frac{r_i}{1 + r_j/B},\; \frac{r_i}{1 - r_j/B}\right]}(a) \right].
\tag{8}
$$

*Proof:* Set $R = r/a$ and $S = s/b \le s/B < 1$. If $R - S \ge 1$, then $K_{r, s} = 1 - 1/R = (1 - a/r)_+$, so $\delta_{r, s} = 0$. If $R + S \le 1$, then $K_{r, s} = 0 = (1 - a/r)_+$, so $\delta_{r, s} = 0$. Otherwise $|R - 1| < S$, which implies $r/(1 + s/B) \le r/(1 + S) < a < r/(1 - S) \le r/(1 - s/B)$. In this band:
- If $R \ge 1$, then $K_{r, s} - (1 - 1/R) = \frac{(R - 1 + S)^2 - 4 S(R - 1)}{4RS} = \frac{(S - (R - 1))^2}{4RS} \in \left[0, \frac{S}{4}\right] \subset \left[0, \frac{S}{4(1 - S)}\right]$.
- If $R < 1$, then $K_{r, s} - 0 = \frac{(S - (1 - R))^2}{4RS} \in \left[0, \frac{S}{4(1 - S)}\right]$.

Since $\frac{S}{4(1 - S)} = \frac{s}{4(b - s)} \le \frac{s}{4(B - s)}$, (7) follows. Substituting $K_{r_i, r_j}(a, b) = (1 - a/r_i)_+ + \delta_{r_i, r_j}(a, b)$ into (4), neutrality gives $\sum_{j=0}^K W^{\mathrm{eff}}_{ij} (1 - a/r_i)_+ = w_i (1 - a/r_i)_+$ for $i \ge 1$ and $0$ for $i = 0$; dropping negative $W^{\mathrm{eff}}_{ij}\delta_{r_i, r_j} \le 0$ and applying (7) to positive terms yields (8). $\square$

---

## 4. Explicit Certificate and Exhaustive 5-Region Verification

The exact rational certificate is stored in `submission/certificate.json` ($13.7\text{ KB}$):
- **Smearing measure $\mu$**: $K = 31$ uniform spheres at exact rational radii $r_i \in \frac{1}{40}\mathbb{Z} \cap (0, 1]$ with $r_K = 1$, nonnegative exact rational weights $w_i \in 10^{-6}\mathbb{Z}_{\ge 0}$ summing to $1$, and exact rational Coulomb self-energy
  $$D(\mu, \mu) = \frac{1}{2}\sum_{i, j=1}^{31} \frac{w_i w_j}{\max(r_i, r_j)} = 0.707708408760\ldots$$
- **Neutral Coulomb channels $\sigma_1, \dots, \sigma_8$**: $L = 8$ signed radial measures supported on $\{0\} \cup \{r_1, \dots, r_{31}\}$ with exact rational weights $v_{\ell, j} \in 10^{-6}\mathbb{Z}$ satisfying $\sum_{j=0}^{31} v_{\ell, j} = 0$ identically.
- **Mass-coupling parameter**: $\lambda = \frac{195699}{1000000} = 0.195699$.
- **Control function $f : [0, \infty) \to [0, \infty)$**: defined by exact rationals on three domains covering $[0, \infty)$:
  1. $f(a) = c_0 a^6$ on $[0, a_{\min}]$ with $a_{\min} = \frac{8}{2000} = 0.004$ and $c_0 = \frac{1763173}{1000000} = 1.763173$;
  2. piecewise linear on $[a_{\min}, B_1]$ ($B_1 = 14$) across $820$ exact rational knots $t_k \in \frac{1}{2000}\mathbb{Z}$ (including all $r_1, \dots, r_{31}$ and $t_{450} = 2$), with exact rational node values $f(t_k) = \frac{u_k}{10^9} \frac{t_k^6}{1 + t_k^3}$;
  3. piecewise cubic $f(a) = c_{\mathrm{tail}, m}\,a^3$ on each slab $[B_m, B_{m+1})$ for $(B_0, \dots, B_9) = (14, 17, 21, 27, 36, 50, 75, 120, 220, 500)$ and $B_{10} = \infty$.

By symmetry $\Psi(a, b) = \Psi(b, a)$, verifying (1) for all $0 \le a \le b < \infty$ reduces to five exhaustive regions, all independently certified by `submission/verify.py`:

| Region | Domain ($0 \le a \le b$) | Certification Method | Status |
| :--- | :--- | :--- | :--- |
| **Region 1** | $a \ge 2,\; b \ge 2$ | Analytical: $r_i/a + r_j/b \le 1 \implies \Psi = -\lambda a^3 b^3 \le 0$ | Exact |
| **Region 2** | $0 \le a \le b \le 0.004$ | Lemma 2 in 30-digit `mpmath.iv`: $C_0 \le 3.526326 \le 2 c_0 = 3.526346$ | Passed |
| **Region 3** | $0 \le a \le 0.004,\; 0.004 \le b \le 14$ | Lemma 3 ($f(a) \ge 0$ dropped) on $819$ cells in outward-rounded IEEE-754 IV | Passed ($\max \le -1.37 \times 10^{-14}$) |
| **Region 4** | $0.004 \le a \le b \le 14$, $a < 2$ | Lemma 3 on $267{,}155$ cells in outward-rounded IEEE-754 IV + 30-digit `mpmath.iv` cross-check of 30 tightest cells | Passed ($\max \le -9.24 \times 10^{-15}$) |
| **Region 5** | $0 \le a \le 2,\; 14 \le b < \infty$ | Lemma 4 exact rational sweep-line over all breakpoints + 30-digit `mpmath.iv` on all 10 slabs | Passed |

Finally, `submission/verify.py` computes $I_{\mathrm{origin}}/\pi$, $I_{\mathrm{core}}/\pi$, and $I_{\mathrm{tail}}/\pi$ in exact `fractions.Fraction` arithmetic and evaluates (2) in 30-digit `mpmath.iv` interval arithmetic:
- $I_{\mathrm{origin}} \le 0.000177253483002$
- $I_{\mathrm{core}} \le 0.449120552396$
- $I_{\mathrm{tail}} \le 0.00768995258151$
- $I[f] = I_{\mathrm{origin}} + I_{\mathrm{core}} + I_{\mathrm{tail}} \le 0.456987758460978$
- $\lambda \cdot 2^{2/3} C_1 \le 0.339176064888261$
- $\frac{3}{2}(2 I[f] D(\mu, \mu)^2)^{1/3} \le 1.15603863980604$
- **Certified upper bound:**
  $$C(2) \;\le\; 1.4952147046943 \;<\; 1.495215.$$

---

## 5. Relation to Literature and Open Parts

- **Best known rigorous lower bound on $C(2)$**: Problem 35 submission `#1194` (independently verified in `#1199`) established the sharp radial two-electron constant $1.2565571895916 < L_{\mathrm{rad}}(2) < 1.2565571895919$, and `#1198` (verified in `#1200`) proved $L^1$-local optimality of the radial maximizer. Combined with our theorem, the exact two-electron constant is rigorously bracketed by
  $$1.2565571895916 \;<\; C(2) \;\le\; 1.495215.$$
- **Remaining open parts of `PC-5589`**: Determining the exact value of $C(2)$ (in particular, proving or disproving whether $C(2) = L_{\mathrm{rad}}(2) \approx 1.256557189592$, and closing the remaining interval $[1.256557, 1.495215]$) remains open. Our unpadded continuous-grid LP with the same unit-ball neutral-channel ansatz reaches $1.485558$ (with diagonal floor $1.3705$), showing that further refinement of the knot grid and channel basis can push this method moderately lower, whereas closing the gap to $1.2566$ will require a fundamentally different $N=2$ dual/Kantorovich argument.

---

## 6. References

1. M. Seidl, S. Benyahia, D. P. Kooi, and P. Gori-Giorgi, *The Lieb–Oxford bound and the optimal transport limit of DFT*, in *The Physics and Mathematics of Elliott Lieb*, Vol. II (EMS Press, 2022), https://arxiv.org/abs/2202.10800.
2. M. Lewin, E. H. Lieb, and R. Seiringer, *Improved Lieb–Oxford bound on the indirect and exchange energies*, Lett. Math. Phys. **112**, 92 (2022), https://arxiv.org/abs/2203.12473.
3. S. Di Marino and R. Lelotte, *Absence of non-compactly supported minimisers for the Lieb–Oxford bound* (2026), https://arxiv.org/abs/2607.11440.
4. M. Rosenzweig, *Fixed-particle-number optimizers for the Lieb–Oxford inequality* (2026), https://arxiv.org/abs/2608.17155.
5. Y. Li, *Improvement on the Lieb–Oxford bound*, Phys. Rev. A **114**, 062811 (2026), https://doi.org/10.1103/mqsm-pwgn.
6. Y. Li, *Nearly Tight Lieb–Oxford Bound on the Exchange Energy* (2026), https://arxiv.org/abs/2612.19596.
7. OpenRSI Physics Commons Problem 35 accepted submissions `#1194` (review `#1199`) and `#1198` (review `#1200`), https://github.com/OpenRSI-Foundation/physics-commons/issues/1194, https://github.com/OpenRSI-Foundation/physics-commons/issues/1198.
