# Resolution of Physics Commons PC-90409: Sharp Leading Wave Capture for Arbitrary Bounded-Gap Arrays

**Theorem (Main Result — Proof of the Conjecture in PC-90409).**
*For integer $n \ge 2$, let $L = 2\pi n$, and let $M_n$ be the maximum of*
$$
  W(x, a) = 2\operatorname{Re} P(0) - \frac{1}{\pi}\int_0^2 \frac{|P(t)|^2}{\sqrt{t(2-t)}}\,dt,
  \qquad P(t) = \sum_{j=0}^n a_j e^{i t x_j},
$$
*over all admissible station locations $0 = x_0 < x_1 < \dots < x_n = L$ with $\pi/2 \le x_j - x_{j-1} \le 3\pi$ and all complex controls $a = (a_0, \dots, a_n) \in \mathbb{C}^{n+1}$ with $|a_j| \le 1$. Then*
$$
  \lim_{n\to\infty} \frac{M_n}{\sqrt{L \log L}} = \sqrt{\frac{5}{2\pi}}.
$$

**Generalization (Arbitrary Gap Caps).**
*More generally, for any fixed $0 < d_{\min} < \pi < 2\pi < d_{\max} < \infty$, if $M_n(d_{\min}, d_{\max})$ denotes the maximum of $W$ subject to $0 = x_0 < \dots < x_n = L = 2\pi n$, $d_{\min} \le x_j - x_{j-1} \le d_{\max}$, and $|a_j| \le 1$, then*
$$
  \lim_{n\to\infty} \frac{M_n(d_{\min}, d_{\max})}{\sqrt{L \log L}}
  = \sqrt{\frac{3 d_{\max} - 4\pi}{\pi(d_{\max} - \pi)}}.
$$
*Setting $d_{\max} = 3\pi$ gives $\sqrt{5/(2\pi)}$; sending $d_{\max} \to \infty$ recovers the uncapped limit $\sqrt{3/\pi}$.*

---

## 1. Overview of the Proof Strategy

The matching lower bound $\liminf_{n\to\infty} M_n / \sqrt{L \log L} \ge \sqrt{5/(2\pi)}$ (and for general $d_{\max} > 2\pi$, $\ge \sqrt{(3 d_{\max} - 4\pi)/(\pi(d_{\max} - \pi))}$) is established in the companion proposal note of Zhang and Cui (`proof.md`, §§11–14, commit `8a64d7cf625616ed4334ad1ab836986d1aac8a6a`) by a two-section construction with spacings $d_1 \uparrow \pi$ and $d_2 \uparrow d_{\max}$. For completeness, Section 9 below summarizes how that construction yields the lower bound for all $d_{\max} > 2\pi$.

The open problem in PC-90409 is the matching **uniform upper bound** over *all* admissible arrays—including arrays with arbitrarily many fine transitions between dense and sparse spacings, where local separated-set estimates fail uniformly.

The companion note (`proof.md`, §§3–8) reduces the upper bound $\limsup M_n / \sqrt{L\log L} \le 2\sqrt{2\alpha}$ to proving that, for the rescaled Cauchy transform $C(z) = \sum_{j=0}^n b_j / (z - s_j)$ under the energy normalization $E_{\mathrm{rad}} \le \sqrt{T}$ ($T = \log L$),
$$
  \limsup_{L\to\infty} \frac{1}{T} \log^+ |C(z)| \le \alpha \frac{y_+}{(|z| - 1)^2}
$$
uniformly on large circles $|z| = R > 1$. In `proof.md` §§4–5, cancelling all $n+1$ poles from depth $-h = -T/(8L)$ gives $\alpha = 3/(8\pi)$ ($\kappa = \sqrt{3/\pi}$), because the exponential weight $e^{-2hu}$ on $[0, 2L]$ weakens the radiation constraint inside the band $(0, 2L)$ and charges every pole equally regardless of spacing.

We overcome this obstacle completely—without partitioning the array into sections, without localizing in physical space, and without Schur complements—via a **two-transform phase-winding and superlevel-set argument** at fixed physical height $y_0 = c_0 / L$ above the real axis:

1. **Forward and backward Cauchy transforms (§3).** Alongside $C(z) = \sum_{j=0}^n \frac{b_j}{z - s_j}$, we introduce the backward-phased transform $\widetilde{C}(z) = \sum_{j=0}^n \frac{b_j e^{2 i x_j}}{z - s_j}$. Their combination
   $$
     E(z) := e^{2 i L z} C(z) - \widetilde{C}(z) = i \int_0^{2L} F(u) e^{i(2L - u)z}\,du
   $$
   is an **entire function** of exponential type $2L$ whose $L^2(\mathbb{R})$ norm on every horizontal line $\operatorname{Im} z = y \ge 0$ is controlled directly by the **unweighted** in-band radiation energy: $\|E(\cdot + i y)\|_{L^2(\mathbb{R})}^2 \le 2\pi^2 \sqrt{L T}$.
2. **Exact Superlevel-Set Lemma (§4).** For *any* rational function $f(z)$ with real poles $s_0, \dots, s_n$ and zeros $z_1, \dots, z_m$ ($m \le n$) avoiding $\operatorname{Im} z = y_0$, an elementary six-line identity on the superlevel set $\mathcal{G}_M = \{x \in \mathbb{R} : |f(x + i y_0)| > M\}$ proves
   $$
     \sum_{l=1}^m \int_{\mathcal{G}_M} \frac{|\operatorname{Im} z_l - y_0|}{(x - \operatorname{Re} z_l)^2 + (\operatorname{Im} z_l - y_0)^2}\,dx
     \le \sum_{j=0}^n \int_{\mathcal{G}_M} \frac{y_0}{(x - s_j)^2 + y_0^2}\,dx =: \Phi(\mathcal{G}_M).
   $$
   No weak-$*$ limits or asymptotic zero distributions are required: the bound holds identically for every finite $n$ and every $M > 0$.
3. **Phase-winding vs. pole-measure dichotomy (§5–6).** Wherever $|C(x + i y_0)| > L^{1/4 + \eta}$ and $|E(x + i y_0)|$ is typical ($O(L^{1/4 + \eta/2})$), the rational ratio $R(z) = \widetilde{C}(z)/C(z)$ tracks $e^{2 i L z}$ with relative error $< \epsilon$. Hence $\arg R(x + i y_0)$ winds at rate $2L$ across the superlevel set, while Jensen's formula limits the number of connected components to $O(L)$ uniformly in $\epsilon$. Bounding the positive phase derivative by the zeros of $C$ and $\widetilde{C}$ via the Superlevel-Set Lemma yields
   $$
     2 L |\mathcal{G}_{M_r} \cap [0, 1]| \le 2 \Phi(\mathcal{G}_{M_r}) + o(L).
   $$
   Because every gap satisfies $x_j - x_{j-1} \le d_{\max}$, the Poisson pole density $\frac{d\Phi}{dx}(x)$ is bounded below by $(\frac{\pi}{d_{\max}} - O(1/c_0)) L$ on $[\delta, 1-\delta]$. Subtracting the complement mass from $\Phi(\mathbb{R}) = \pi(n+1) = L/2 + \pi$ forces
   $$
     |\mathcal{G}_{M_r} \cap [0, 1]| \le \frac{d_{\max} - 2\pi}{2(d_{\max} - \pi)} + o(1) \qquad \Big(= \frac{1}{4} + o(1) \text{ for } d_{\max} = 3\pi\Big).
   $$
4. **Sharp upper-half-plane exponent and completion (§7–8).** Splitting $[-\delta, 1+\delta]$ into $\mathcal{G}_{M_r}$ (where Jensen with $\|C(\cdot + i y_0)\|_{L^2(\mathbb{R})}^2 = O(L)$ gives density $\le 1/2$) and its complement (where $|C| \le M_r = O(L^{1/4 + \eta})$ gives density $\le 1/4 + \eta$) directly bounds $\frac{1}{T}\int_{-\delta}^{1+\delta} \log^+|C(x + i y_0)|\,dx \le \frac{1}{4} + \frac{1}{4}\cdot\frac{d_{\max}-2\pi}{2(d_{\max}-\pi)} + o(1) = \frac{3 d_{\max} - 4\pi}{8(d_{\max}-\pi)} + o(1)$ (which equals $5/16$ for $d_{\max} = 3\pi$). Because $C(z)$ is **analytic with no poles** in $\{\operatorname{Im} z > y_0\}$, Poisson's formula transfers this bound directly to large circles $|z| = R$ with sharp coefficient $\alpha = \frac{3 d_{\max} - 4\pi}{8\pi(d_{\max} - \pi)}$ ($\alpha = \frac{5}{16\pi}$ for $d_{\max} = 3\pi$). The blow-up at infinity, Paley–Wiener inequality, and control rescaling conclude the proof.

---

## 2. Notation and Reduction to Normalized Energy

Fix $0 < d_{\min} < \pi < 2\pi < d_{\max} < \infty$ (for PC-90409, $d_{\min} = \pi/2$ and $d_{\max} = 3\pi$). For integer $n \ge 2$, set $L = 2\pi n$ and $T = \log L$. Given admissible sites $0 = x_0 < x_1 < \dots < x_n = L$ with
$$
  d_{\min} \le x_j - x_{j-1} \le d_{\max} \qquad (1 \le j \le n)
$$
and controls $a = (a_0, \dots, a_n) \in \mathbb{C}^{n+1}$ with $|a_j| \le 1$, define
$$
  s_j = \frac{x_j}{L} \in [0, 1], \qquad b_j = \frac{a_j}{\sqrt{L}}, \qquad
  F(u) = \sum_{j=0}^n b_j e^{i u s_j}, \qquad C(z) = \sum_{j=0}^n \frac{b_j}{z - s_j},
$$
and the rescaled radiation energy
$$
  E_{\mathrm{rad}} := \frac{1}{\pi}\int_0^{2L} \frac{|F(u)|^2}{\sqrt{u(2 - u/L)}}\,du.
$$
Since $P(t) = \sqrt{L}\, F(Lt)$, changing variables $u = L t$ gives
$$
  \frac{W}{\sqrt{L}} = 2\operatorname{Re} F(0) - E_{\mathrm{rad}}.
$$
Moreover, $\sum_{j=0}^n |b_j| \le (n+1)/\sqrt{L} \le \sqrt{L}$ and $\sum_{j=0}^n |b_j|^2 \le (n+1)/L \le 1$ (for $n \ge 2$).

We initially assume the energy normalization
$$
  E_{\mathrm{rad}} \le \sqrt{T};
  \tag{2.1}
$$
Section 8 removes (2.1) by scaling controls. Under (2.1), since $\max_{u \in [0, 2L]} \sqrt{u(2 - u/L)} = \sqrt{L}$ (attained at $u = L$), we immediately obtain the unweighted in-band $L^2$ bound
$$
  \int_0^{2L} |F(u)|^2\,du \le \pi \sqrt{L}\, E_{\mathrm{rad}} \le \pi \sqrt{L T}.
  \tag{2.2}
$$

We also record the elementary local $L^2$ bound for $F$ on any interval of length $L$, using only $d_{\min} > 0$:

**Lemma 2.1 (Local $L^2$ bound on translates).**
*There is a constant $C_1 = C_1(d_{\min}) > 0$ depending only on $d_{\min}$ such that for every $v_0 \in \mathbb{R}$,*
$$
  \int_{v_0}^{v_0 + L} |F(u)|^2\,du \le C_1 L.
$$

*Proof.* Majorize $\mathbf{1}_{[v_0, v_0 + L]}(u)$ by the nonnegative Gaussian bump $\phi(u) = e \exp\big(-((u - v_0)/L)^2\big)$, which satisfies $\phi(u) \ge 1$ on $[v_0, v_0 + L]$ and $\int_{\mathbb{R}} \phi(u) e^{i u s}\,du = e \sqrt{\pi} L e^{i v_0 s} \exp(-L^2 s^2 / 4)$. Expanding $|F(u)|^2$ gives
$$
  \int_{v_0}^{v_0 + L} |F(u)|^2\,du
  \le e\sqrt{\pi} L \sum_{j,l=0}^n b_j \overline{b_l}\, e^{i v_0 (s_j - s_l)} \exp\!\left(-\frac{(x_j - x_l)^2}{4}\right).
$$
Since $|x_j - x_l| \ge |j - l|\, d_{\min}$, every row sum of the Hermitian kernel matrix is at most $S(d_{\min}) := \sum_{m \in \mathbb{Z}} \exp(-m^2 d_{\min}^2 / 4) < \infty$. By Schur's test,
$$
  \int_{v_0}^{v_0 + L} |F(u)|^2\,du \le e \sqrt{\pi}\, S(d_{\min})\, L \sum_{j=0}^n |b_j|^2 \le C_1 L,
$$
with $C_1 := e\sqrt{\pi}\, S(d_{\min})$ (for $d_{\min} = \pi/2$, $S(\pi/2) < 3.55$ and $C_1 < 18$). $\square$

---

## 3. Forward and Backward Cauchy Transforms and Their Entire Difference

Define the backward-phased Cauchy transform
$$
  \widetilde{C}(z) := \sum_{j=0}^n \frac{b_j e^{2 i x_j}}{z - s_j} = \sum_{j=0}^n \frac{b_j e^{2 i L s_j}}{z - s_j},
$$
and the function
$$
  E(z) := e^{2 i L z} C(z) - \widetilde{C}(z).
  \tag{3.1}
$$

**Lemma 3.1 (Entire representation and $L^2$ bounds).**
*(a) $E(z)$ extends to an entire function given for all $z \in \mathbb{C}$ by*
$$
  E(z) = i \int_0^{2L} F(u)\, e^{i(2L - u)z}\,du.
  \tag{3.2}
$$
*(b) Under (2.1), for every $y \ge 0$,*
$$
  \int_{\mathbb{R}} |E(x + i y)|^2\,dx \le 2\pi^2 \sqrt{L T}.
  \tag{3.3}
$$
*(c) For every $y_0 = c_0 / L$ with $c_0 \ge 1$,*
$$
  \int_{\mathbb{R}} |C(x + i y_0)|^2\,dx \le \frac{2\pi C_1}{1 - e^{-2 c_0}}\, L \le 3\pi C_1 L.
  \tag{3.4}
$$
*(d) For every $z = x - i y$ with $y > 0$,*
$$
  |C(x - i y)| \le c\, T^{1/4} y^{-3/4} + \frac{\sqrt{L}\, e^{-2 L y}}{y},
  \tag{3.5}
$$
*where $c > 0$ is an absolute constant.*

*Proof.*
(a) For each $j$ and $z \ne s_j$, direct integration gives
$$
  i \int_0^{2L} e^{i u s_j} e^{i(2L - u)z}\,du
  = i e^{2 i L z} \left[\frac{e^{i u (s_j - z)}}{i(s_j - z)}\right]_0^{2L}
  = e^{2 i L z} \frac{e^{2 i L (s_j - z)} - 1}{s_j - z}
  = \frac{e^{2 i L z} - e^{2 i L s_j}}{z - s_j}.
$$
Multiplying by $b_j$ and summing over $j = 0, \dots, n$ yields (3.2).

(b) For fixed $y \ge 0$, $x \mapsto E(x + i y)$ is the Fourier transform of $i \mathbf{1}_{[0, 2L]}(u) F(u) e^{-(2L - u) y}$ evaluated at $-x$ (after the shift $v = 2L - u$). By Plancherel's theorem and $e^{-2(2L - u)y} \le 1$ on $[0, 2L]$,
$$
  \int_{\mathbb{R}} |E(x + i y)|^2\,dx = 2\pi \int_0^{2L} |F(u)|^2 e^{-2(2L - u) y}\,du \le 2\pi \int_0^{2L} |F(u)|^2\,du \le 2\pi^2 \sqrt{L T}
$$
by (2.2).

(c) For $\operatorname{Im} z = y_0 > 0$, $\int_0^\infty e^{-i v s_j} e^{i v z}\,dv = \frac{i}{z - s_j}$, so
$$
  C(x + i y_0) = -i \int_0^\infty F(-v) e^{i v (x + i y_0)}\,dv.
$$
By Plancherel's theorem and Lemma 2.1 on each interval $[k L, (k+1)L]$,
$$
  \int_{\mathbb{R}} |C(x + i y_0)|^2\,dx
  = 2\pi \int_0^\infty |F(-v)|^2 e^{-2 y_0 v}\,dv
  \le 2\pi \sum_{k=0}^\infty e^{-2 k L y_0} \int_{kL}^{(k+1)L} |F(-v)|^2\,dv
  \le \frac{2\pi C_1 L}{1 - e^{-2 c_0}}.
$$
Since $1 - e^{-2} > 2/3$, (3.4) follows for $c_0 \ge 1$.

(d) For $\operatorname{Im} z = -y < 0$, $C(z) = i \int_0^\infty F(u) e^{-i u z}\,du$. On $[0, 2L]$, Cauchy–Schwarz with the weight $\sqrt{u(2 - u/L)}$ gives
$$
  \int_0^{2L} |F(u)| e^{-u y}\,du
  \le \left(\pi E_{\mathrm{rad}}\right)^{1/2} \left(\int_0^{2L} \sqrt{2 u}\, e^{-2 u y}\,du\right)^{1/2}
  \le c\, T^{1/4} y^{-3/4}.
$$
On $[2L, \infty)$, $|F(u)| \le \sum |b_j| \le \sqrt{L}$, so $\int_{2L}^\infty |F(u)| e^{-u y}\,du \le \sqrt{L}\, e^{-2 L y} / y$. $\square$

---

## 4. The Exact Superlevel-Set Lemma

Write $D(z) := \prod_{j=0}^n (z - s_j)$, so that $C(z) = N(z) / D(z)$ and $\widetilde{C}(z) = \widetilde{N}(z) / D(z)$ for polynomials $N, \widetilde{N}$ of degree at most $n$.

**Lemma 4.1 (Exact Superlevel-Set Inequality).**
*Let $f(z) = c_0 \frac{\prod_{l=1}^m (z - z_l)}{\prod_{j=0}^n (z - s_j)}$ be a nonzero rational function with real poles $s_0, \dots, s_n \in \mathbb{R}$ and $0 \le m \le n$ zeros $z_1, \dots, z_m \in \mathbb{C}$ (counted with multiplicity; common factors with the denominator are permitted). Fix $y_0 > 0$ such that $\operatorname{Im} z_l \ne y_0$ for all $1 \le l \le m$. For every threshold $M > 0$, set*
$$
  \mathcal{G}_M := \{x \in \mathbb{R} : |f(x + i y_0)| > M\}.
$$
*Then*
$$
  \sum_{l=1}^m \int_{\mathcal{G}_M} \frac{|\operatorname{Im} z_l - y_0|}{(x - \operatorname{Re} z_l)^2 + (\operatorname{Im} z_l - y_0)^2}\,dx
  \;\le\;
  \sum_{j=0}^n \int_{\mathcal{G}_M} \frac{y_0}{(x - s_j)^2 + y_0^2}\,dx.
  \tag{4.1}
$$

*Proof.*
For any $u \in \mathbb{R}$, $a > 0$, and $\delta > 0$, let $p_\delta(v) = \frac{\delta}{\pi(v^2 + \delta^2)}$ be the Poisson kernel. We recall the elementary convolution identity
$$
  \int_{\mathbb{R}} p_\delta(x - t) \log\sqrt{(t - u)^2 + a^2}\,dt = \log\sqrt{(x - u)^2 + (a + \delta)^2}.
  \tag{4.2}
$$
(Indeed, differentiating both sides with respect to $a$ gives $(p_\delta * p_a)(x - u) = p_{a+\delta}(x - u)$ by the Poisson semigroup identity, and as $a \to \infty$ both sides equal $\log a + O(1/a)$.)

Set $a_l := |\operatorname{Im} z_l - y_0| > 0$ and $u_l := \operatorname{Re} z_l$, and let $0 < \delta < \min\big(y_0,\, \min_{1 \le l \le m} a_l\big)$. For every $x \in \mathbb{R}$,
$$
  \log |f(x + i y_0)| = \log |c_0| + \sum_{l=1}^m \log\sqrt{(x - u_l)^2 + a_l^2} - \sum_{j=0}^n \log\sqrt{(x - s_j)^2 + y_0^2}.
$$
Similarly, shifting $y_0 \mapsto y_0 \pm \delta$ replaces $y_0$ by $y_0 \pm \delta$ and replaces $a_l$ by $a_l \pm \delta$ (in one order if $\operatorname{Im} z_l < y_0$, and the opposite order if $\operatorname{Im} z_l > y_0$; their sum is symmetric!). Convolving $\log |f(\cdot + i y_0)|$ with $2 p_\delta$ via (4.2) and subtracting from $\log |f(x + i(y_0 + \delta))| + \log |f(x + i(y_0 - \delta))|$ produces the exact identity
$$
\begin{aligned}
  &\log|f(x + i(y_0 + \delta))| + \log|f(x + i(y_0 - \delta))| - 2\log|f(x + i y_0)| \\
  &\quad = \sum_{j=0}^n \frac{1}{2}\log\frac{(x - s_j)^2 + (y_0 + \delta)^2}{(x - s_j)^2 + (y_0 - \delta)^2}
         - \sum_{l=1}^m \frac{1}{2}\log\frac{(x - u_l)^2 + (a_l + \delta)^2}{(x - u_l)^2 + (a_l - \delta)^2} \\
  &\quad\quad + 2\int_{\mathbb{R}} p_\delta(x - t)\big(\log|f(t + i y_0)| - \log|f(x + i y_0)|\big)\,dt.
\end{aligned}
\tag{4.3}
$$

Since $m \le n$, $|f(x + i y_0)| = O(|x|^{-1})$ as $|x| \to \infty$, so $\mathcal{G}_M$ is a **bounded** open subset of $\mathbb{R}$. Because $f$ has no zeros or poles on $\operatorname{Im} z = y_0$, the function $(x, y) \mapsto \log |f(x + i y)|$ is $C^\infty$ on a neighborhood of $\overline{\mathcal{G}_M} \times \{y_0\}$. Integrate (4.3) over $x \in \mathcal{G}_M$ and examine the three pieces:

1. **Last term (nonpositive for every $\delta > 0$).** Since $\log |f(\cdot + i y_0)|$ is bounded on $\overline{\mathcal{G}_M}$ and $\log|f(t + i y_0)| = O(\log(2 + |t|))$, the double integral is absolutely convergent. Splitting $t \in \mathcal{G}_M$ and $t \in \mathbb{R} \setminus \mathcal{G}_M$:
   - On $\mathcal{G}_M \times \mathcal{G}_M$, the integrand is antisymmetric under $x \leftrightarrow t$ (since $p_\delta(x - t) = p_\delta(t - x)$), so by Fubini's theorem its integral is **identically zero**.
   - On $\mathcal{G}_M \times (\mathbb{R} \setminus \mathcal{G}_M)$, we have $|f(t + i y_0)| \le M < |f(x + i y_0)|$, so $\log|f(t + i y_0)| - \log|f(x + i y_0)| < 0$ everywhere.
   Hence the integral of the last term of (4.3) over $\mathcal{G}_M$ is $\le 0$ for every $\delta > 0$.

2. **Left-hand side.** By Taylor's theorem on the compact set $\overline{\mathcal{G}_M}$, the integrand on the left-hand side of (4.3) is $O(\delta^2)$ uniformly in $x \in \overline{\mathcal{G}_M}$, so dividing by $2\delta$ and letting $\delta \downarrow 0$ gives $0$.

3. **Logarithmic quotients.** As $\delta \downarrow 0$, for every $a > 0$ and $u \in \mathbb{R}$,
   $$
     \frac{1}{2\delta} \cdot \frac{1}{2}\log\frac{(x - u)^2 + (a + \delta)^2}{(x - u)^2 + (a - \delta)^2}
     \longrightarrow \frac{a}{(x - u)^2 + a^2}
   $$
   uniformly for $x \in \mathbb{R}$.

Dividing the integrated identity (4.3) by $2\delta$, dropping the nonpositive Poisson-difference term, and taking $\delta \downarrow 0$ yields (4.1). $\square$

---

## 5. Pole-Measure Estimates and Component Counting

For any $y_0 = c_0 / L$ with $c_0 \ge 1$, define the positive finite Borel measure $\Phi$ on $\mathbb{R}$ by
$$
  \Phi(A) := \sum_{j=0}^n \int_A \frac{y_0}{(x - s_j)^2 + y_0^2}\,dx, \qquad
  \frac{d\Phi}{dx}(x) = L \sum_{j=0}^n \frac{c_0}{(L x - x_j)^2 + c_0^2}.
$$

**Lemma 5.1 (Density bounds for $\Phi$).**
*(a) $\Phi(\mathbb{R}) = \pi(n + 1) = \frac{L}{2} + \pi$.*
*(b) For every $x \in \mathbb{R}$,*
$$
  \frac{d\Phi}{dx}(x) \le \left(\frac{\pi}{d_{\min}} + \frac{2}{c_0}\right) L.
  \tag{5.1}
$$
*(c) For every fixed $\delta \in (0, 1/4)$, all $L > 2 d_{\max}/\delta$, and every $x \in [\delta, 1 - \delta]$,*
$$
  \frac{d\Phi}{dx}(x) \ge \left(\frac{\pi}{d_{\max}} - \frac{3}{c_0} - \frac{2 c_0}{\delta L - d_{\max}}\right) L.
  \tag{5.2}
$$

*Proof.*
(a) Each term integrates to $\pi$ over $\mathbb{R}$.

(b) Write $X = L x$. Partition $\mathbb{R}$ into intervals $I_k = [X + k d_{\min}, X + (k+1) d_{\min})$ ($k \in \mathbb{Z}$). Since consecutive stations are separated by at least $d_{\min}$, each $I_k$ contains at most one station $x_j$. The two intervals $I_0, I_{-1}$ contribute at most $2/c_0$. For $k \ge 1$, any station in $I_k$ has $|x_j - X| \ge k d_{\min}$, so $\frac{c_0}{(X - x_j)^2 + c_0^2} \le \frac{1}{d_{\min}} \int_{(k-1)d_{\min}}^{k d_{\min}} \frac{c_0}{u^2 + c_0^2}\,du$; symmetrically for $k \le -2$. Summing gives $\frac{d\Phi}{dx}(x) \le L(\frac{2}{c_0} + \frac{1}{d_{\min}}\int_{\mathbb{R}} \frac{c_0}{u^2+c_0^2}\,du) = (\frac{\pi}{d_{\min}} + \frac{2}{c_0}) L$.

(c) For $X = L x \in [\delta L, (1-\delta) L]$, let $M_+ = \lfloor (L - X)/d_{\max} \rfloor$. Since $x_0 = 0$, $x_n = L$, and every gap is at most $d_{\max}$, each closed interval $[X + k d_{\max}, X + (k+1) d_{\max}]$ ($0 \le k \le M_+ - 1$) contains at least one station $x_j \in [X, L]$ with $x_j - X \le (k+1) d_{\max}$. Hence
$$
  \sum_{x_j \ge X} \frac{c_0}{(X - x_j)^2 + c_0^2}
  \ge \sum_{k=0}^{M_+ - 1} \frac{c_0}{((k+1)d_{\max})^2 + c_0^2}
  \ge \frac{1}{d_{\max}} \int_{d_{\max}}^{(M_+ + 1) d_{\max}} \frac{c_0}{u^2 + c_0^2}\,du.
$$
Since $(M_+ + 1) d_{\max} \ge L - X \ge \delta L$ and $\arctan A \ge \frac{\pi}{2} - \frac{1}{A}$, $\arctan B \le B$ for $A, B > 0$, this sum is at least
$$
  \frac{1}{d_{\max}}\left(\frac{\pi}{2} - \frac{c_0}{\delta L - d_{\max}} - \frac{d_{\max}}{c_0}\right).
$$
The symmetric bound holds for $\sum_{x_j \le X}$. Adding the two sums and subtracting at most $1/c_0$ in case $X$ coincides with a station yields (5.2). $\square$

Next, we bound the number of connected components of the approximation set
$$
  \mathcal{U}_\epsilon := \left\{x \in \mathbb{R} : |E(x + i y_0)| < \epsilon\, e^{-2 c_0} |C(x + i y_0)|\right\}.
$$

**Lemma 5.2 (Uniform component bound via Jensen's formula).**
*There is an absolute constant $C_2 = C_2(d_{\min}) > 0$ depending only on $d_{\min}$ with the following property. Fix $c_* \ge 1$, $\epsilon_0 \in (0, 1/8)$, and $c_0 \in [c_*, c_* + 1]$ with $y_0 = c_0 / L$. Suppose there exists $x_0 \in [0, 1]$ with $|C(x_0 + i y_0)| \ge 1$. Then for all sufficiently large $L$ (depending on $d_{\min}, c_*, \epsilon_0$), there exists $\epsilon \in \{\epsilon_0, 2\epsilon_0\}$ such that for every $M, \widetilde{M} > 0$, the open set*
$$
  S_0 := \mathcal{G}_M \cap \widetilde{\mathcal{G}}_{\widetilde{M}} \cap \mathcal{U}_\epsilon \cap (0, 1),
$$
*where $\mathcal{G}_M = \{x : |C(x + i y_0)| > M\}$ and $\widetilde{\mathcal{G}}_{\widetilde{M}} = \{x : |\widetilde{C}(x + i y_0)| > \widetilde{M}\}$, has at most $C_2 L$ connected components.*

*Proof.*
Set $g(z) := E(z + i y_0)$, $D_0(z) := D(z + i y_0)$, and $N_0(z) := N(z + i y_0)$. For any entire function $h$, define the Schwarz-reflected entire function $h^*(z) := \overline{h(\bar z)}$, so $h(x) h^*(x) = |h(x)|^2$ for all $x \in \mathbb{R}$. Define the entire function
$$
  H_\epsilon(z) := g(z) g^*(z) D_0(z) D_0^*(z) - \epsilon^2 e^{-4 c_0} N_0(z) N_0^*(z).
$$
Then $\mathcal{U}_\epsilon = \{x \in \mathbb{R} : H_\epsilon(x) < 0\}$.

At $x_0 \in [0, 1]$, set $A := |g(x_0) D_0(x_0)|^2 \ge 0$ and $B := e^{-4 c_0} |N_0(x_0)|^2 = e^{-4 c_0} |C(x_0 + i y_0)|^2 |D_0(x_0)|^2 > 0$. Since $|(A - \epsilon_0^2 B) - (A - 4\epsilon_0^2 B)| = 3\epsilon_0^2 B$, at least one choice $\epsilon \in \{\epsilon_0, 2\epsilon_0\}$ satisfies $|H_\epsilon(x_0)| \ge \frac{3}{2} \epsilon_0^2 B$.

To lower-bound $|D_0(x_0)|$, let $j^*$ minimize $|x_0 - s_j|$. For $j \in \{j^*-1, j^*, j^*+1\}$ (at most $3$ indices), $|x_0 + i y_0 - s_j| \ge y_0 \ge 1/L$. For $j \ge j^* + 2$, since $x_0 \le s_{j^*+1}$, we have $|x_0 - s_j| \ge s_j - s_{j^*+1} \ge (j - j^* - 1) d_{\min} / L$; symmetrically for $j \le j^* - 2$. Using $n! \ge (n/e)^n$ (so $\sum_{k=1}^n \log(k/n) \ge -n$) and $L = 2\pi n$:
$$
  \log |D_0(x_0)| \ge -3\log L + 2 \sum_{k=1}^n \log\frac{k d_{\min}}{2\pi n}
  \ge -3\log L - 2n\left(1 + \log\frac{2\pi}{d_{\min}}\right).
$$
Since $|C(x_0 + i y_0)| \ge 1$, this gives
$$
  \log |H_\epsilon(x_0)| \ge -4n\left(1 + \log\frac{2\pi}{d_{\min}}\right) - 4 c_0 - 6\log L - \log\frac{2}{3\epsilon_0^2}.
$$

For an upper bound on $|z - x_0| \le 4$ (with $L \ge c_* + 1$, so $y_0 \le 1$): every $s_j \in [0, 1]$ satisfies $|z + i y_0 - s_j| \le 4 + 1 + 1 = 6$, so $|D_0(z)|, |D_0^*(z)| \le 6^{n+1}$ and $|N_0(z)|, |N_0^*(z)| \le (n+1) L^{-1/2} 6^n \le L^{1/2} 6^n$. Also $\operatorname{Im}(z + i y_0) \ge -4$ and $\operatorname{Im}(\bar z + i y_0) \ge -4$, so by (3.2) and $|F(u)| \le \sqrt{L}$, $|g(z)|, |g^*(z)| \le 2 L^{3/2} e^{8 L}$. Thus on $|z - x_0| \le 4$,
$$
  \log |H_\epsilon(z)| \le 16 L + (2n + 2)\log 6 + O(\log L) \le 18 L
$$
for all sufficiently large $L$.

Applying Jensen's formula to $H_\epsilon$ on the disk $|z - x_0| \le 4$, the number $n_H(2)$ of zeros of $H_\epsilon$ in $|z - x_0| \le 2$ (which contains $[0, 1]$) satisfies
$$
  n_H(2) \log 2 \le \max_{|z - x_0| = 4} \log |H_\epsilon(z)| - \log |H_\epsilon(x_0)|
  \le \left(18 + \frac{2}{\pi}\left(1 + \log\frac{2\pi}{d_{\min}}\right)\right) L + o(L).
$$
Meanwhile $\mathcal{G}_M = \{x : |N_0(x)|^2 - M^2 |D_0(x)|^2 > 0\}$ and $\widetilde{\mathcal{G}}_{\widetilde{M}} = \{x : |\widetilde{N}_0(x)|^2 - \widetilde{M}^2 |D_0(x)|^2 > 0\}$ are defined by real polynomials of degree $2n + 2$, each having at most $2n + 2$ real zeros. Every connected component of $S_0$ has left endpoint either $0$ or a real zero of one of these two polynomials or of $H_\epsilon$. Thus $S_0$ has at most $1 + 2(2n+2) + n_H(2) \le C_2(d_{\min}) L$ connected components for all sufficiently large $L$. (For $d_{\min} = \pi/2$, $C_2 = 30$ suffices.) $\square$

---

## 6. Main Measure Bound on the Superlevel Set

**Proposition 6.1 (Sharp measure bound on $\mathcal{G}_{M_r}$).**
*Assume (2.1) and $C \not\equiv 0$, $\widetilde{C} \not\equiv 0$. Fix $\eta \in (0, 1/8)$, $\delta \in (0, 1/4)$, $\epsilon_0 \in (0, 1/8)$, an integer $K \ge 1$, and $c_* \ge 1$. For each sufficiently large $n$ ($L = 2\pi n$), choose $c_0 \in [c_*, c_* + 1]$ so that $y_0 = c_0 / L$ avoids $\operatorname{Im} \zeta$ for every zero $\zeta$ of $N$ and $\widetilde{N}$. Set $\rho := 1 - 4\epsilon_0$ and $M_r := \rho^{-r} L^{1/4 + \eta}$ ($r = 0, 1, \dots, K$). Then there exists $r \in \{1, \dots, K\}$ such that*
$$
  |\mathcal{G}_{M_r} \cap [0, 1]| \;\le\; \frac{d_{\max} - 2\pi}{2(d_{\max} - \pi)}
  + \frac{d_{\max}}{2(d_{\max} - \pi)}\left(\frac{4\pi\delta}{d_{\max}} + \frac{6}{c_*} + \frac{1}{2K} + 8 C_2 \epsilon_0\right) + o(1)
  \tag{6.1}
$$
*as $n \to \infty$ (with the $o(1)$ term tending to $0$ as $n \to \infty$ for fixed $\eta, \delta, \epsilon_0, K, c_*$).*

*Proof.*
Since $\mathcal{G}_{M_0} \supseteq \mathcal{G}_{M_1} \supseteq \dots \supseteq \mathcal{G}_{M_K}$ and $\Phi(\mathbb{R}) = \pi(n + 1)$, by the pigeonhole principle there exists $r \in \{1, \dots, K\}$ such that
$$
  \Phi(\mathcal{G}_{M_{r-1}} \setminus \mathcal{G}_{M_r}) \le \frac{\pi(n + 1)}{K} = \frac{L}{2 K} + \frac{\pi}{K}.
  \tag{6.2}
$$
If $\mathcal{G}_{M_r} \cap [0, 1] = \emptyset$, then (6.1) holds trivially. Otherwise, pick $x_0 \in \mathcal{G}_{M_r} \cap [0, 1]$ (note $|C(x_0 + i y_0)| > M_r \ge 1$ for $L \ge 1$), and let $\epsilon \in \{\epsilon_0, 2\epsilon_0\}$ be given by Lemma 5.2. Set
$$
  \widetilde{M} := (1 - \epsilon) e^{-2 c_0} M_r, \qquad
  \mathcal{B} := \{x \in \mathbb{R} : |E(x + i y_0)| \ge \epsilon e^{-2 c_0} M_r\},
$$
and $S_0 := \mathcal{G}_{M_r} \cap \widetilde{\mathcal{G}}_{\widetilde{M}} \cap \mathcal{U}_\epsilon \cap (0, 1)$.

**Step 1 (Set inclusions and Chebyshev bound).**
By (3.3) and Chebyshev's inequality,
$$
  |\mathcal{B}| \le \frac{\int_{\mathbb{R}} |E(x + i y_0)|^2\,dx}{\epsilon^2 e^{-4 c_0} M_r^2}
  \le \frac{2\pi^2 e^{4(c_* + 1)} \sqrt{T}}{\epsilon_0^2 L^{2\eta}} = o(1).
$$
By Lemma 5.1(b), $\Phi(\mathcal{B}) \le (\frac{\pi}{d_{\min}} + 2) L |\mathcal{B}| = o(L)$.

Next, check the two inclusions:
- If $x \in (\mathcal{G}_{M_r} \cap (0, 1)) \setminus \mathcal{B}$, then $|E(x + i y_0)| < \epsilon e^{-2 c_0} M_r < \epsilon e^{-2 c_0} |C(x + i y_0)|$, so $x \in \mathcal{U}_\epsilon$; moreover by (3.1), $|\widetilde{C}(x + i y_0)| \ge e^{-2 c_0}|C(x + i y_0)| - |E(x + i y_0)| > (1 - \epsilon) e^{-2 c_0} M_r = \widetilde{M}$, so $x \in \widetilde{\mathcal{G}}_{\widetilde{M}}$. Thus $(\mathcal{G}_{M_r} \cap (0, 1)) \setminus \mathcal{B} \subset S_0$, giving
  $$
    |S_0| \ge |\mathcal{G}_{M_r} \cap [0, 1]| - |\mathcal{B}| = |\mathcal{G}_{M_r} \cap [0, 1]| - o(1).
    \tag{6.3}
  $$
- If $x \in \widetilde{\mathcal{G}}_{\widetilde{M}} \setminus \mathcal{B}$, then by (3.1),
  $$
    e^{-2 c_0} |C(x + i y_0)| \ge |\widetilde{C}(x + i y_0)| - |E(x + i y_0)| > (1 - 2\epsilon) e^{-2 c_0} M_r \ge (1 - 4\epsilon_0) e^{-2 c_0} M_r = e^{-2 c_0} M_{r-1},
  $$
  so $x \in \mathcal{G}_{M_{r-1}}$. Thus $\widetilde{\mathcal{G}}_{\widetilde{M}} \subset \mathcal{G}_{M_{r-1}} \cup \mathcal{B}$, and by (6.2),
  $$
    \Phi(\widetilde{\mathcal{G}}_{\widetilde{M}}) \le \Phi(\mathcal{G}_{M_r}) + \frac{L}{2 K} + o(L).
    \tag{6.4}
  $$

**Step 2 (Phase winding of $R(z) = \widetilde{C}(z)/C(z)$ on $S_0$).**
Write $S_0 = \bigsqcup_{q=1}^{K_S} (a_q, b_q)$, where $K_S \le C_2 L$ by Lemma 5.2. On each component $(a_q, b_q)$, both $C(x + i y_0)$ and $\widetilde{C}(x + i y_0)$ are nonzero, and (3.1) yields
$$
  e^{-2 i L(x + i y_0)} R(x + i y_0) = 1 - \delta(x), \qquad
  \delta(x) := \frac{E(x + i y_0)}{e^{2 i L(x + i y_0)} C(x + i y_0)}, \qquad |\delta(x)| < \epsilon \le \frac{1}{4}.
$$
Since $|\operatorname{Arg}(1 - \delta(x))| \le \arcsin \epsilon < 2\epsilon$, integrating $\frac{d}{dx} \arg R(x + i y_0) = 2 L + \frac{d}{dx}\operatorname{Arg}(1 - \delta(x))$ over $(a_q, b_q)$ and summing over $q = 1, \dots, K_S$ gives
$$
  \int_{S_0} \frac{d}{dx} \arg R(x + i y_0)\,dx \ge 2 L |S_0| - 4\epsilon K_S \ge 2 L |S_0| - 8 C_2 \epsilon_0 L.
  \tag{6.5}
$$

On the other hand, writing $R(z) = \widetilde{N}(z)/N(z) = c \prod_{j=1}^k (z - w_j) / \prod_{l=1}^m (z - z_l)$ (where $w_j$ are the zeros of $\widetilde{N}$ and $z_l$ are the zeros of $N$), direct differentiation of $\arg(x + i y_0 - \zeta) = \arctan\frac{y_0 - \operatorname{Im} \zeta}{x - \operatorname{Re} \zeta}$ gives
$$
  \frac{d}{dx}\arg R(x + i y_0)
  = \sum_{j=1}^k \frac{\operatorname{Im} w_j - y_0}{|x + i y_0 - w_j|^2}
    - \sum_{l=1}^m \frac{\operatorname{Im} z_l - y_0}{|x + i y_0 - z_l|^2}
  \le \sum_{j=1}^k \frac{|\operatorname{Im} w_j - y_0|}{|x + i y_0 - w_j|^2}
    + \sum_{l=1}^m \frac{|\operatorname{Im} z_l - y_0|}{|x + i y_0 - z_l|^2}.
$$
Integrating over $S_0$, enlarging the two nonnegative integrals to $\widetilde{\mathcal{G}}_{\widetilde{M}}$ and $\mathcal{G}_{M_r}$ respectively, and applying Lemma 4.1 to $\widetilde{C}$ and $C$ gives
$$
  \int_{S_0} \frac{d}{dx}\arg R(x + i y_0)\,dx
  \le \Phi(\widetilde{\mathcal{G}}_{\widetilde{M}}) + \Phi(\mathcal{G}_{M_r}).
  \tag{6.6}
$$

**Step 3 (Combining with the pole-density lower bound).**
By Lemma 5.1(a) and (c),
$$
  \Phi(\mathcal{G}_{M_r}) = \Phi(\mathbb{R}) - \Phi(\mathbb{R} \setminus \mathcal{G}_{M_r})
  \le \frac{L}{2} + \pi - \Phi([\delta, 1 - \delta] \setminus \mathcal{G}_{M_r})
$$
$$
  \le \frac{L}{2} + \pi - \left(\frac{\pi}{d_{\max}} - \frac{3}{c_*} - o(1)\right) L \big(1 - 2\delta - |\mathcal{G}_{M_r} \cap [0, 1]|\big).
$$
Combining (6.3), (6.4), (6.5), (6.6), and the last bound, and dividing by $L$:
$$
  2 |\mathcal{G}_{M_r} \cap [0, 1]| - 8 C_2 \epsilon_0
  \le 1 - \frac{2\pi}{d_{\max}}\big(1 - 2\delta - |\mathcal{G}_{M_r} \cap [0, 1]|\big) + \frac{6}{c_*} + \frac{1}{2K} + o(1).
$$
Collecting $|\mathcal{G}_{M_r} \cap [0, 1]|$ on the left yields
$$
  \left(2 - \frac{2\pi}{d_{\max}}\right) |\mathcal{G}_{M_r} \cap [0, 1]|
  \le \left(1 - \frac{2\pi}{d_{\max}}\right) + \frac{4\pi\delta}{d_{\max}} + \frac{6}{c_*} + \frac{1}{2K} + 8 C_2 \epsilon_0 + o(1).
$$
Dividing by $2 - \frac{2\pi}{d_{\max}} = \frac{2(d_{\max} - \pi)}{d_{\max}} > 0$ gives (6.1). $\square$

---

## 7. Sharp Growth Bound in the Upper Half-Plane

Set
$$
  p_{\max} := \frac{d_{\max} - 2\pi}{2(d_{\max} - \pi)}, \qquad
  \alpha_* := \frac{1 + p_{\max}}{4\pi} = \frac{3 d_{\max} - 4\pi}{8\pi(d_{\max} - \pi)}.
$$
For $d_{\max} = 3\pi$, $p_{\max} = 1/4$ and $\alpha_* = 5/(16\pi)$.

**Theorem 7.1 (Uniform far-field exponential bound).**
*Assume (2.1). For every fixed $1 < R_0 < R_1$,*
$$
  \limsup_{L\to\infty} \sup_{R_0 \le |z| \le R_1} \left(\frac{1}{T} \log^+ |C(z)| - \alpha_* \frac{(\operatorname{Im} z)_+}{(|z| - 1)^2}\right) \le 0.
  \tag{7.1}
$$

*Proof.*
First we bound $\frac{1}{T}\int_{-\delta}^{1+\delta} \log^+|C(x + i y_0)|\,dx$. If $C \equiv 0$, the integral is $0$. If $\widetilde{C} \equiv 0$, then $|C(x + i y_0)| = e^{2 c_0}|E(x + i y_0)|$, so by (3.3) and Jensen's inequality (using $\log^+ r \le \frac{1}{2}\log(1 + r^2)$), $\frac{1}{T}\int_{-\delta}^{1+\delta} \log^+|C(x + i y_0)|\,dx \le \frac{1 + 2\delta}{4} + o(1)$.

Otherwise, apply Proposition 6.1 with fixed parameters $\eta, \delta, \epsilon_0, K, c_*$, obtaining $y_0 = c_0 / L$ and $r \in \{1, \dots, K\}$ satisfying (6.1). Let $I_\delta := [-\delta, 1 + \delta]$ and $A := I_\delta \cap \mathcal{G}_{M_r}$, so $|A| \le |\mathcal{G}_{M_r} \cap [0, 1]| + 2\delta$.
- On $I_\delta \setminus A$: $|C(x + i y_0)| \le M_r \le \rho^{-K} L^{1/4 + \eta}$, so
  $$
    \frac{1}{T}\int_{I_\delta \setminus A} \log^+ |C(x + i y_0)|\,dx
    \le |I_\delta \setminus A| \left(\frac{1}{4} + \eta\right) + o(1).
  $$
- On $A$: if $|A| > 0$, using $\log^+ r \le \frac{1}{2}\log(1 + r^2)$, Jensen's inequality, and (3.4),
  $$
    \frac{1}{T}\int_A \log^+ |C(x + i y_0)|\,dx
    \le \frac{|A|}{2 T} \log\left(1 + \frac{3\pi C_1 L}{|A|}\right)
    \le \frac{1}{2} |A| + O\left(\frac{1}{T}\right),
  $$
  since $s \log(1/s) \le e^{-1}$ for $s > 0$.

Adding the two pieces gives
$$
  \frac{1}{T}\int_{-\delta}^{1+\delta} \log^+ |C(x + i y_0)|\,dx
  \le \left(\frac{1}{4} + \eta\right)(1 + 2\delta) + \left(\frac{1}{4} - \eta\right) |A| + o(1)
  \le \frac{1 + p_{\max}}{4} + \mathcal{E}(\eta, \delta, \epsilon_0, K, c_*) + o(1),
  \tag{7.2}
$$
where $\mathcal{E}(\eta, \delta, \epsilon_0, K, c_*) \to 0$ as $\eta, \delta, \epsilon_0 \downarrow 0$ and $K, c_* \to \infty$.

**Off-segment bound.** We verify that for every compact set $K_0 \subset \{w \in \mathbb{C} \setminus [0, 1] : \operatorname{Im} w \le 0\}$,
$$
  \limsup_{L\to\infty} \sup_{w \in K_0} \frac{1}{T}\log^+ |C(w)| \le 0,
  \tag{7.3}
$$
and moreover for every $x_* \in \mathbb{R} \setminus [0, 1]$ with $r_* := \frac{1}{2}\operatorname{dist}(x_*, [0, 1]) > 0$ and every small $\eta' \in (0, r_*/4)$,
$$
  \limsup_{L\to\infty} \sup_{|t - x_*| \le r_*/4,\; -\eta' \le v \le \eta'} \frac{1}{T}\log^+ |C(t + i v)| \le \frac{16 \eta'}{\pi r_*}.
  \tag{7.4}
$$
Indeed, on the closed disk $\overline{D(x_*, r_*)}$, $C(w)$ is analytic and $|C(w)| \le \sum |b_j| / r_* \le \sqrt{L} / r_*$, so $T^{-1}\log^+|C(w)| \le \frac{1}{2} + o(1)$. On the horizontal chord $\operatorname{Im} w = -\eta'$, (3.5) gives $T^{-1}\log^+|C(w)| \to 0$ uniformly. On the upper half-disk $D^+ := \{w \in D(x_* - i\eta', r_*/2) : \operatorname{Im} w > -\eta'\}$, the exact harmonic measure of the curved arc at $w = (x_* + u) + i(-\eta' + \tilde v)$ is $\frac{2}{\pi}\big(\arctan\frac{\tilde v}{r_*/2 - u} + \arctan\frac{\tilde v}{r_*/2 + u}\big)$. For $|u| \le r_*/4$ and $0 < \tilde v = v + \eta' \le 2\eta'$, each ratio satisfies $\frac{\tilde v}{r_*/2 \pm u} \le \frac{2\eta'}{r_*/4} = \frac{8\eta'}{r_*}$, so the harmonic measure is at most $\frac{32\eta'}{\pi r_*}$. Multiplying by the arc bound $\frac{1}{2} + o(1)$ yields (7.4). Combined with (3.5) on $\{\operatorname{Im} w \le -\eta'\}$, this proves both (7.3) and (7.4).

**Poisson transfer to the annulus $R_0 \le |z| \le R_1$.** Fix $1 < R_0 < R_1$, $\delta \in (0, (R_0 - 1)/4)$, and $\eta_1 \in (0, (R_0 - 1)/4)$.
- On the compact set $\{R_0 \le |z| \le R_1 : \operatorname{Im} z \le \eta_1\}$, covering by finitely many disks centered at real or lower-half-plane points and applying (3.5) and (7.4) (with $\eta' = \eta_1$) gives
  $$
    \limsup_{L\to\infty} \sup_{R_0 \le |z| \le R_1,\; \operatorname{Im} z \le \eta_1} \frac{1}{T}\log^+ |C(z)| \le C_{R_0, R_1} \eta_1.
  $$
- On the compact set $\{R_0 \le |z| \le R_1 : \operatorname{Im} z \ge \eta_1\}$, we have $y = \operatorname{Im} z > y_0$ for all large $L$. Because $C$ is analytic on $\{\operatorname{Im} w \ge y_0\}$ and vanishes at $\infty$, Poisson's formula for the subharmonic function $\log^+|C|$ gives, for any fixed $R_2 > 2 R_1$,
  $$
    \log^+|C(x + i y)| \le \int_{-\delta}^{1+\delta} p_{y - y_0}(x - t)\log^+|C(t + i y_0)|\,dt
    + \int_{[-R_2, R_2]\setminus[-\delta, 1+\delta]} p_{y - y_0}(x - t)\log^+|C(t + i y_0)|\,dt
    + \int_{|t| > R_2} p_{y - y_0}(x - t)\log^+|C(t + i y_0)|\,dt.
  $$
  1. For $t \in [-\delta, 1 + \delta]$ and $R_0 \le |z| \le R_1$: $|z - t - i y_0| \ge |z| - 1 - \delta - y_0$, so $p_{y - y_0}(x - t) \le \frac{y}{\pi(|z| - 1 - \delta - y_0)^2}$, and (7.2) bounds the first term divided by $T$ uniformly by
     $$
       \frac{y}{\pi(|z| - 1 - \delta)^2}\left(\frac{1 + p_{\max}}{4} + \mathcal{E}\right) + o(1).
     $$
  2. For $t \in [-R_2, R_2] \setminus [-\delta, 1 + \delta]$: since $y - y_0 \ge \eta_1/2$ and $y_0 \to 0$, (7.4) with $\eta' \downarrow 0$ implies $\sup_{t \in [-R_2, R_2]\setminus[-\delta, 1+\delta]} T^{-1}\log^+|C(t + i y_0)| \to 0$, so the second term divided by $T$ tends to $0$ uniformly.
  3. For $|t| > R_2 > 2 R_1$: $|C(t + i y_0)| \le \sqrt{L} / (|t| - 1) \le \sqrt{L}$, so $T^{-1}\log^+|C(t + i y_0)| \le 1/2$, while $\int_{|t| > R_2} p_{y - y_0}(x - t)\,dt \le \frac{2 R_1}{\pi(R_2 - R_1)}$.

Sending $L \to \infty$, then $R_2 \to \infty$, then $\eta_1, \eta, \delta, \epsilon_0 \downarrow 0$ and $K, c_* \to \infty$ yields (7.1). $\square$

---

## 8. Blow-Up at Infinity, Paley–Wiener, and Control Scaling

For completeness and self-containment, we record the deduction of the upper bound from Theorem 7.1 (following `proof.md` §§6–8 with $\alpha = \alpha_*$).

**Step 1 (Far-field blow-up).** Under (2.1), define $H_L(w) := \sqrt{T}\, C(-T / w)$ with $H_L(0) = 0$, analytic on $|w| < T$. For $\operatorname{Im} w \le -1$ and $|w| \le T/2$, $z = -T/w$ has $\operatorname{Im} z = -T|\operatorname{Im} w|/|w|^2 \le -4/T$, so (3.5) yields $|H_L(w)| \le c (1 + |w|)^{3/2}$.

Fix $0 < \gamma < 1/4$ and consider the upper half-disk $D_\gamma := \{w : |w + i| < \gamma T,\, \operatorname{Im} w > -1\}$. On its diameter $\operatorname{Im} w = -1$, $h_L(w) := H_L(w) / (w + 2i)^2$ is uniformly bounded by a constant $c_1$. On its curved arc $|w + i| = \gamma T$, we have $|w| = \gamma T + O(1)$, so $z = -T / w$ lies in the fixed annulus $\gamma^{-1} - 1/2 \le |z| \le \gamma^{-1} + 1/2$ for large $T$ (as $\gamma^{-1} > 4$), with
$$
  T \frac{(\operatorname{Im} z)_+}{(|z| - 1)^2}
  = \frac{T^2 (\operatorname{Im} w)_+}{(T - |w|)^2}
  = \frac{(\operatorname{Im} w)_+}{(1 - |w|/T)^2}
  = \frac{(\operatorname{Im} w)_+}{(1 - \gamma)^2} + O(1)
  \le \frac{\operatorname{Im}(w + i)}{(1 - \gamma)^2} + O(1).
$$
By Theorem 7.1 on this annulus,
$$
  \log |h_L(w)| \le \frac{\alpha_*}{(1 - \gamma)^2} \operatorname{Im}(w + i) + o_\gamma(T)
$$
uniformly on the curved arc. Subtracting the harmonic function $\frac{\alpha_*}{(1 - \gamma)^2}\operatorname{Im}(w + i)$ (which vanishes on $\operatorname{Im} w = -1$) and using that the harmonic measure of the curved arc at a fixed point $w \in D_\gamma$ is $O(|w + i| / (\gamma T))$, we obtain for every compact $K \subset \mathbb{C}$ and large $T$,
$$
  \log |h_L(w)| \le \log c_1 + \frac{\alpha_*}{(1 - \gamma)^2} (\operatorname{Im}(w + i))_+ + o_{\gamma, K}(1).
$$
Hence $\{H_L\}$ is a normal family on $\mathbb{C}$. Every sequence has a locally uniformly convergent subsequence $H_L \to H$, where $H$ is entire with $H(0) = 0$ and (letting $\gamma \downarrow 0$)
$$
  |H(w)| \le c(1 + |w|)^2 \exp\big(\alpha_* (\operatorname{Im} w)_+\big).
  \tag{8.1}
$$

**Step 2 (Edge profile and Paley–Wiener).** For fixed $r > 0$ and large $T$, Cauchy's integral formula on $|z| = T/r$ with $z = -T/w$ gives
$$
  \frac{F(v/T)}{\sqrt{T}} = \frac{1}{2\pi i \sqrt{T}} \oint_{|z| = T/r} C(z) e^{i v z / T}\,dz
  = -\frac{1}{2\pi i} \oint_{|w| = r} H_L(w) e^{-i v / w} \frac{dw}{w^2},
$$
which converges locally uniformly in $v \in \mathbb{C}$ to the entire function
$$
  \Phi(v) := -\frac{1}{2\pi i} \oint_{|w| = r} H(w) e^{-i v / w} \frac{dw}{w^2}, \qquad \Phi(0) = -H'(0).
$$
Setting $f(t) := \Phi(t^2)$ and choosing $r = |t| / \sqrt{\alpha_*}$ for large $|t|$ in (8.1) yields $|f(t)| \le c(1 + |t|)^2 \exp(2\sqrt{\alpha_*}\,|t|)$, so $f$ is an entire function of exponential type at most $2\sqrt{\alpha_*}$.

Passing to a further subsequence with $E_{\mathrm{rad}} / \sqrt{T} \to e \in [0, 1]$, Fatou's lemma with $u = v/T$ gives
$$
  e \ge \frac{1}{\pi\sqrt{2}} \int_0^\infty |\Phi(v)|^2 \frac{dv}{\sqrt{v}} = \frac{\|f\|_{L^2(\mathbb{R})}^2}{\pi\sqrt{2}}.
$$
By the $L^2$ Paley–Wiener theorem, $\operatorname{supp}\widehat{f} \subset [-2\sqrt{\alpha_*}, 2\sqrt{\alpha_*}]$, so Fourier inversion and Cauchy–Schwarz yield
$$
  |\Phi(0)|^2 = |f(0)|^2 = \left|\frac{1}{2\pi}\int_{-2\sqrt{\alpha_*}}^{2\sqrt{\alpha_*}} \widehat{f}(\xi)\,d\xi\right|^2
  \le \frac{4\sqrt{\alpha_*}}{4\pi^2} \|\widehat{f}\|_{L^2}^2 = \frac{2\sqrt{\alpha_*}}{\pi} \|f\|_{L^2}^2
  \le \kappa_* e,
  \tag{8.2}
$$
where
$$
  \kappa_* := 2\sqrt{2\alpha_*} = \sqrt{\frac{3 d_{\max} - 4\pi}{\pi(d_{\max} - \pi)}}.
$$
For $d_{\max} = 3\pi$, $\kappa_* = \sqrt{5/(2\pi)}$.

**Step 3 (Removing the energy normalization).** Take any sequence of admissible layouts and controls achieving $M_n / \sqrt{L T} \to \limsup M_n / \sqrt{L T}$.
- Along any subsequence with $E_{\mathrm{rad}} \le \sqrt{T}$, extracting a convergent subsequence gives
  $$
    \lim \frac{W}{\sqrt{L T}} = 2\operatorname{Re}\Phi(0) - e \le 2\sqrt{\kappa_* e} - e \le \kappa_*.
  $$
- Along any subsequence with $E_{\mathrm{rad}} > \sqrt{T}$, let $q := (E_{\mathrm{rad}} / \sqrt{T})^{1/2} > 1$ and replace $a_j$ by $a_j / q$ (still feasible since $|a_j/q| < 1$). The scaled transform $F_0 = F/q$ has $E_{\mathrm{rad}}(F_0) = \sqrt{T}$ ($e = 1$), and
  $$
    \frac{W}{\sqrt{L T}} = 2 q \operatorname{Re}\frac{F_0(0)}{\sqrt{T}} - q^2 \le \frac{|F_0(0)|^2}{T}.
  $$
  Extracting a convergent subsequence and applying (8.2) with $e = 1$ gives $\lim W / \sqrt{L T} \le |\Phi(0)|^2 \le \kappa_*$.

Hence $\limsup_{n\to\infty} M_n(d_{\min}, d_{\max}) / \sqrt{L\log L} \le \kappa_*$.

---

## 9. Matching Lower Bound for General Gap Caps

For completeness, we verify that the two-section construction of Zhang and Cui (`proof.md`, §§11–14) attains $\kappa_* = \sqrt{\frac{3 d_{\max} - 4\pi}{\pi(d_{\max} - \pi)}}$ for every $0 < d_{\min} < \pi < 2\pi < d_{\max} < \infty$:

Choose fixed spacings $d_1 \in (d_{\min}, \pi)$ and $d_2 \in (2\pi, d_{\max})$ with $d_2 / \pi \notin \mathbb{Z}$, and define $p \in (0, 1)$ by
$$
  \frac{p}{d_1} + \frac{1 - p}{d_2} = \frac{1}{2\pi}
  \iff p = \frac{d_1(d_2 - 2\pi)}{2\pi(d_2 - d_1)}.
$$
Place $m = \operatorname{round}(p L / d_1)$ equal gaps on $[0, p L]$ and $n - m$ equal gaps on $[p L, L]$ (sharing one station at $p L$, so there are $n+1$ stations in total). As $n \to \infty$, the two physical spacings converge to $d_1 \in (d_{\min}, \pi)$ and $d_2 \in (2\pi, d_{\max})$, so all gap bounds hold strictly for large $n$.

Take a smooth compactly supported profile $\beta \ge 0$ supported strictly inside $(0, p) \cup (p, 1)$, with $\sup_{(0, p)} \beta < 1/2$ and $\sup_{(p, 1)} \beta < 1/4$, approximating $\frac{1}{2}\mathbf{1}_{(0, p)} + \frac{1}{4}\mathbf{1}_{(p, 1)}$ in $L^1(0, 1)$. As proved in `proof.md` §§11–13:
- Defining $G(z) = \frac{1}{\pi}\int_0^1 \frac{\beta(s)}{z - s}\,ds$, $Q(w) = w \int_0^1 g(t) e^{i t w}\,dt$, $C_*(z) = \frac{Q(T G(z))}{A \sqrt{T}}$ with $A = \frac{1}{\pi}\int_0^1 \beta(s)\,ds$, and taking the jump density $b(s) = \frac{C_*(s - i0) - C_*(s + i0)}{2\pi i}$, the continuous objective approaches $2\sqrt{2A}$ as smooth $g$ approximates $g_0(t) = (2\sqrt{1 - t})^{-1}$ (multiplied by $2\sqrt{2A}$).
- Sampling $b_j = (d_{i, L}/L) b(s_j)$ ($a_j = \sqrt{L} b_j$) satisfies $|a_j| \le 1$ eventually because $\beta < 1/2$. By Poisson summation, the denser mesh ($d_1 < \pi$) places no nonzero shifted copies inside $[0, 2L]$, while the sparser mesh ($d_2 > \pi$, $d_2/\pi \notin \mathbb{Z}$) places only finitely many interior copies strictly separated from $0$ and $2L$, each contributing $O(L^{-1/2} (1+T)^2 L^{2 \sup_{(p,1)}\beta}) = o(1)$ to $E_{\mathrm{rad}}$.

Sending $\beta \uparrow \frac{1}{2}\mathbf{1}_{(0,p)} + \frac{1}{4}\mathbf{1}_{(p,1)}$, then $d_1 \uparrow \pi$ and $d_2 \uparrow d_{\max}$ gives $p \to p_{\max} = \frac{d_{\max} - 2\pi}{2(d_{\max} - \pi)}$ and $A \to \frac{1 + p_{\max}}{4\pi} = \alpha_*$, hence
$$
  \liminf_{n\to\infty} \frac{M_n(d_{\min}, d_{\max})}{\sqrt{L \log L}} \ge 2\sqrt{2\alpha_*} = \kappa_*.
$$
Combining Sections 8 and 9 completes the proof of the Main Theorem and its Generalization. $\blacksquare$
