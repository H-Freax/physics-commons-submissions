# Improved Two-Sided Bounds and Structural Theorems for the Asymptotic Gaussian Rainflow Overprediction Coefficient (PC-90402)

## 1. Summary of Proved Results

For integer cutoff $N \ge 1$, consider the $2\pi$-periodic stationary Gaussian process
$$
X(t) = \sum_{k=1}^N \sqrt{v_k}\,(A_k \cos kt + B_k \sin kt), \qquad v_k \ge 0,
$$
where $A_k, B_k$ are i.i.d. standard normal random variables. Let $S(v) = \sum_{k=1}^N \sqrt{k}\,v_k$, $D(v) = \mathbb{E}\sum_i r_i(X)^4$ where $r_i(X)$ are the full cyclic rainflow ranges on $[0, 2\pi]$, and
$$
m_N = \inf_{v \ge 0,\ S(v) = 1} \frac{D(v)}{128}, \qquad K = \lim_{N \to \infty} (\log N)\, m_N .
$$
Existence of the limit $K$ and the baseline bounds $0.3723 < K < 11.468$ (ratio $U/L \approx 30.80$) were established in the problem proposal (Zhang & Cui, pinned commit `02fd503`).

**Main Proved Theorem.** The asymptotic coefficient $K$ satisfies the rigorous two-sided enclosure
$$
\frac{9\sqrt{3}\,\pi^4}{1024} \le K < 11.4062,
$$
that is,
$$
1.4828686 < L \le K \le U < 11.4062, \qquad \frac{U}{L} < 7.6920 .
$$
Specifically:
1. **Closed-form uniform lower bound (Theorem 2.1).** For every $N \ge 3$ and every spectrum $v \ge 0$ with $S(v) = 1$, an explicit finite-$N$ uniform lower bound holds whose $N \to \infty$ limit is
   $$
   K \ge L := \frac{9\sqrt{3}\,\pi^4}{1024} = 1.48286860655\ldots,
   $$
   a $3.982\times$ improvement over the baseline lower bound $0.372395$. The proof uses a four-line turning-point inequality for $V_c(X)$ applied to a filtered derivative $Y'(t)$ with weights $a_k = k/(M^2+k^2)$, the Kac–Rice zero-counting formula, an exact integration-by-parts spectral identity, and the sharp Cauchy–Schwarz inequality $\sqrt{\alpha} + \sqrt{3}\sqrt{1-\alpha} \le 2$.
2. **Sharpness of the linear-filter Rice relaxation and fBm corollary (Section 3).** We show that $9\sqrt{3}\,\pi^4/1024$ is the exact sharp limit of the entire un-gated linear-filter Rice relaxation, attained on the all-harmonic spectrum $v_k \propto k^{-3/2}$. Combining Theorem 2.1 with the all-harmonic benchmark $K_{\mathrm{all}} = (3\pi^2/16)\gamma$ (Zhang & Cui, Section 11) immediately yields a rigorous analytical lower bound on the unit-threshold truncated-variation rate $\gamma$ of standard fractional Brownian motion of Hurst index $1/4$:
   $$
   \gamma(1/4) \ge \frac{3\sqrt{3}\,\pi^2}{64} = 0.8013120128\ldots
   $$
   ($3.979\times$ the single-lag lower bound $\sup_{t>0} t^3 g(t) \approx 0.201389$).
3. **Tightened upper bound via 2-tone slope clipping (Theorem 4.1).** Grouping consecutive tones of a geometric comb ($b = 1080$) into independent 2-tone blocks and proving a deterministic phase-independent slope-clipping bound on the small cycles via the Skorokhod play operator gives the certified upper bound
   $$
   K \le U_{\mathrm{paired}}(1080) < 11.4062,
   $$
   strictly improving both the baseline $11.4676$ ($b = 1296$) and the optimal un-clipped Section-6 value $11.4673$ ($b = 1239$). Together with Theorem 2.1, the proved enclosure ratio $U/L$ is reduced from $30.794$ to $7.6920$ (a $4.003\times$ tightening).
4. **Submodularity and Gaussian Rainflow Comparison (Theorem 5.1).** Using Topkis's theorem on the tube-variation formulation of $V_c$, we prove that $x \mapsto V_c(x)$ and $x \mapsto \operatorname{TV}^c(x, T)$ are submodular on $\mathbb{R}^n$, implying via Kahane's Gaussian interpolation formula that $\sigma_X^2(s, t) \ge \sigma_Y^2(s, t)$ for all $s, t$ implies $\mathbb{E}[V_c(X)] \ge \mathbb{E}[V_c(Y)]$ for all $c \ge 0$ and $D(X) \ge D(Y)$.
5. **Status of the target $U/L \le 1.10$.** This submission is a **record improvement**, not a full resolution of the $1.10$ enclosure target. Section 6 separates our Monte Carlo diagnostics (which localize the geometric-comb minimum near $11.33$ and the all-harmonic benchmark near $31$) from the proved theorems, and explains the remaining mathematical barrier needed to lift $L$ from $1.483$ to $> 10.3$.

All numerical inequalities are certified with self-contained 160-bit interval arithmetic (standard library only, independently cross-checked against `mpmath.iv`) in `submission/verify.py`.

---

## 2. Proof of the Uniform Lower Bound $K \ge \frac{9\sqrt{3}\,\pi^4}{1024}$

Throughout this section fix $N \ge 3$ and any $v = (v_1, \dots, v_N) \ge 0$ with $S(v) = \sum_{k=1}^N \sqrt{k}\,v_k = 1$. Recall from Sections 3–4 of Zhang & Cui (`proof.md`) that for every $c \ge 0$,
$$
V_c(X) = \sup \sum_{j=1}^m \big(|X(t_j) - X(t_{j-1})| - c\big)_+ = 2 \sum_i (r_i(X) - c)_+,
$$
where the supremum runs over finite cyclically ordered partitions $t_0 < t_1 < \dots < t_m = t_0 + 2\pi$ of $\mathbb{T} = \mathbb{R}/2\pi\mathbb{Z}$, and
$$
D(v) = 6 \int_0^\infty c^2 \mathbb{E}[V_c(X)]\, dc = 12\pi \int_0^\infty c^2 F(c)\, dc, \qquad F(c) := \frac{1}{2\pi} \mathbb{E}[V_c(X)].
$$

### Lemma 2.1 (Filtered turning-point inequality)
For any real weights $a_1, \dots, a_N$ with $\sum_{k=1}^N a_k^2 v_k > 0$, define the $2\pi$-periodic stationary Gaussian trigonometric polynomial
$$
Y'(t) := \sum_{k=1}^N a_k \sqrt{v_k}\,(-A_k \sin kt + B_k \cos kt),
$$
with spectral moments
$$
P := \operatorname{Var}(Y'(t)) = \sum_{k=1}^N a_k^2 v_k > 0, \qquad
Q := \operatorname{Var}(Y''(t)) = \sum_{k=1}^N k^2 a_k^2 v_k > 0, \qquad
C := \operatorname{Cov}(X'(t), Y'(t)) = \sum_{k=1}^N k a_k v_k .
$$
Then for every $c \ge 0$,
$$
F(c) \ge \sqrt{\frac{2}{\pi}} \frac{C}{\sqrt{P}} - \frac{c}{\pi} \sqrt{\frac{Q}{P}} .
$$

**Proof.** Since $(Y'(t), Y''(t))$ is a centered Gaussian vector with diagonal covariance $\operatorname{diag}(P, Q)$ ($P, Q > 0$) at every $t \in [0, 2\pi)$, the distribution of $(Y'(t), Y''(t))$ is nondegenerate everywhere. By Bulinskaya's lemma, almost surely $Y'$ has no double zeros on $[0, 2\pi)$. Moreover, $Y' \not\equiv 0$ a.s. (since $P > 0$) and $\int_0^{2\pi} Y'(t)\, dt = 0$, so $Y'$ changes sign at least twice on $\mathbb{T}$. Since $Y'$ is a trigonometric polynomial of degree at most $N$, its zero set on $[0, 2\pi)$ is a finite set of $2m$ simple zeros $t_1 < t_2 < \dots < t_{2m}$ ($1 \le m \le N$) almost surely.

On each open cyclic arc $(t_{j-1}, t_j)$ (with $t_0 := t_{2m} - 2\pi$), $Y'(t)$ has a constant sign $s_j \in \{-1, +1\}$. Applying the supremum definition of $V_c(X)$ to the cyclic partition $\{t_1, \dots, t_{2m}\}$ and using $(|z| - c)_+ \ge s_j z - c$ for $s_j \in \{-1, +1\}$, we obtain almost surely:
$$
V_c(X) \ge \sum_{j=1}^{2m} \big(|X(t_j) - X(t_{j-1})| - c\big)_+
\ge \sum_{j=1}^{2m} \Big(s_j\big(X(t_j) - X(t_{j-1})\big) - c\Big)
= \int_0^{2\pi} \operatorname{sgn}(Y'(t))\, X'(t)\, dt - c \cdot N_0(Y'),
$$
where $N_0(Y') := \#\{t \in [0, 2\pi) : Y'(t) = 0\} = 2m$.

Take expectations of both terms:
1. For every fixed $t$, $(X'(t), Y'(t))$ is centered bivariate Gaussian with $\operatorname{Cov}(X'(t), Y'(t)) = C$ and $\operatorname{Var}(Y'(t)) = P$. Writing $X'(t) = (C/P) Y'(t) + W(t)$ with $W(t) \perp Y'(t)$ gives
   $$
   \mathbb{E}\big[\operatorname{sgn}(Y'(t)) X'(t)\big] = \frac{C}{P}\,\mathbb{E}\big[|Y'(t)|\big] = \sqrt{\frac{2}{\pi}} \frac{C}{\sqrt{P}} .
   $$
   Integrating over $t \in [0, 2\pi]$ (justified by Fubini since $\mathbb{E}|X'(t)| < \infty$) yields $\mathbb{E}\int_0^{2\pi} \operatorname{sgn}(Y'(t)) X'(t)\, dt = 2\pi \sqrt{2/\pi}\, C/\sqrt{P}$.
2. Because $Y'$ is a $C^\infty$ stationary Gaussian trigonometric polynomial with independent $(Y'(t), Y''(t)) \sim \mathcal{N}(0, P) \otimes \mathcal{N}(0, Q)$ and $N_0(Y') \le 2N$, the Kac–Rice formula gives
   $$
   \mathbb{E}[N_0(Y')] = \int_0^{2\pi} \frac{1}{\sqrt{2\pi P}} \mathbb{E}\big[|Y''(t)|\big]\, dt = 2\pi \cdot \frac{1}{\sqrt{2\pi P}} \cdot \sqrt{\frac{2 Q}{\pi}} = 2 \sqrt{\frac{Q}{P}} .
   $$

Dividing $\mathbb{E}[V_c(X)] \ge 2\pi\sqrt{2/\pi}\, C/\sqrt{P} - 2c\sqrt{Q/P}$ by $2\pi$ yields the claimed inequality. $\square$

*(Remark: Lemma 2.1 is an instance of the exact variational duality $V_c(x) = \sup_{\|\varphi\|_\infty \le 1} (\int_0^{2\pi} \varphi x'\, dt - \frac{c}{2}\operatorname{TV}(\varphi))$ evaluated at $\varphi = \operatorname{sgn}(Y')$; the direct four-line proof above avoids BV integration by parts altogether.)*

### Theorem 2.1 (Explicit finite-$N$ and asymptotic uniform lower bound)
For every $N \ge 3$ and every spectrum $v \ge 0$ with $S(v) = 1$,
$$
(\log N)\frac{D(v)}{128} \ge \frac{\log N}{\frac{1}{4}\log N + \log\log N} \cdot \frac{9\sqrt{3}\,\pi^2}{32} \left(\frac{\pi}{4\sqrt{2}} - \frac{2}{\log N} - \frac{2}{3(\log N)^3}\right)_+^2 .
$$
Taking the infimum over $v$ at each $N$ and letting $N \to \infty$ gives
$$
K = \lim_{N \to \infty} (\log N)\, m_N \ge \frac{9\sqrt{3}\,\pi^4}{1024} = 1.48286860655\ldots > 1.4828686 .
$$

**Proof.** For each $u \in \mathbb{R}$, set $M = e^u$ and choose the linear filter weights
$$
a_k(u) := \frac{k}{e^{2u} + k^2} > 0, \qquad 1 \le k \le N .
$$
Define the smooth strictly decreasing function
$$
h(u) := \sum_{k=1}^N \frac{k^2}{e^{2u} + k^2}\, v_k > 0, \qquad y(u) := \sqrt{h(u)} .
$$
Writing $P(u) = \sum_{k=1}^N a_k(u)^2 v_k$, $Q(u) = \sum_{k=1}^N k^2 a_k(u)^2 v_k$, and $C(u) = \sum_{k=1}^N k a_k(u) v_k$, we observe the exact identities:
$$
C(u) = h(u) = e^{2u} P(u) + Q(u), \qquad -h'(u) = \sum_{k=1}^N \frac{2 e^{2u} k^2}{(e^{2u} + k^2)^2}\, v_k = 2 e^{2u} P(u) > 0 .
$$
Define $\alpha(u) := -\frac{h'(u)}{2 h(u)} = \frac{e^{2u} P(u)}{h(u)}$. Since $e^{2u} P(u) > 0$ and $Q(u) > 0$, we have $\alpha(u) \in (0, 1)$,
$$
e^{2u} P(u) = \alpha(u) h(u), \qquad Q(u) = \big(1 - \alpha(u)\big) h(u), \qquad y'(u) = -\alpha(u) y(u) .
$$
Substituting these identities into Lemma 2.1 gives, for every $u \in \mathbb{R}$ and every $c \ge 0$,
$$
F(c) \ge e^u \left(\sqrt{\frac{2}{\pi}} \frac{y(u)}{\sqrt{\alpha(u)}} - \frac{c}{\pi} \sqrt{\frac{1 - \alpha(u)}{\alpha(u)}}\right) .
$$
Now set $\lambda := \sqrt{3\pi/2}$ and evaluate at $c = \lambda y(u)$:
$$
F\big(\lambda y(u)\big) \ge e^u y(u) \sqrt{\frac{2}{\pi}} \frac{1 - \frac{\sqrt{3}}{2}\sqrt{1 - \alpha(u)}}{\sqrt{\alpha(u)}} .
$$
By Cauchy–Schwarz, $\sqrt{\alpha} + \sqrt{3}\sqrt{1 - \alpha} \le \sqrt{1 + 3}\sqrt{\alpha + (1 - \alpha)} = 2$ for all $\alpha \in (0, 1)$ (with equality at $\alpha = 1/4$), which rearranges to
$$
1 - \frac{\sqrt{3}}{2}\sqrt{1 - \alpha} \ge \frac{1}{2}\sqrt{\alpha} .
$$
The factor $\sqrt{\alpha(u)}$ cancels identically, yielding the universal pointwise lower bound
$$
F\big(\lambda y(u)\big) \ge \frac{1}{\sqrt{2\pi}}\, e^u y(u) \qquad \forall u \in \mathbb{R} . \tag{1}
$$

Next, relate $D(v)$ to an integral over $u$. Since $y : \mathbb{R} \to (0, \sqrt{V_0})$ is a strictly decreasing $C^\infty$ bijection, where $V_0 := \sum_{k=1}^N v_k$, changing variables $c = \lambda y(u)$ ($dc = -\lambda \alpha(u) y(u)\, du$) and applying (1) gives
$$
\frac{D(v)}{12\pi \lambda^3} = \int_0^\infty y^2 F(\lambda y)\, dy
\ge \int_0^{\sqrt{V_0}} y^2 F(\lambda y)\, dy
= \int_{-\infty}^\infty \alpha(u) y(u)^3 F\big(\lambda y(u)\big)\, du
\ge \frac{1}{\sqrt{2\pi}} \int_{-\infty}^\infty \alpha(u) e^u y(u)^4\, du . \tag{2}
$$

On the other hand, compute the exact spectral integral of $\alpha(u) e^{u/2} y(u)^2 = -\frac{1}{2} e^{u/2} h'(u)$:
since $h(u) \le V_0$ as $u \to -\infty$ and $h(u) \le e^{-2u} \sum k^2 v_k$ as $u \to +\infty$, the boundary term $e^{u/2} h(u)$ vanishes at both $\pm\infty$. Integrating by parts and substituting $M = e^u$ ($dM/M^{1/2} = e^{u/2} du$) gives
$$
\int_{-\infty}^\infty \alpha(u) e^{u/2} y(u)^2\, du
= \frac{1}{2} \int_{-\infty}^\infty e^{u/2}\big(-h'(u)\big)\, du
= \frac{1}{4} \int_{-\infty}^\infty e^{u/2} h(u)\, du
= \frac{1}{4} \sum_{k=1}^N v_k \int_0^\infty \frac{k^2}{M^2 + k^2} \frac{dM}{M^{1/2}} .
$$
Evaluating the elementary integral $\int_0^\infty \frac{1}{1 + w^2} w^{-1/2}\, dw = \frac{\pi}{\sqrt{2}}$ (substitute $w = z^2$ to get $2\int_0^\infty \frac{dz}{1+z^4} = \frac{\pi}{\sqrt{2}}$) yields
$$
\int_{-\infty}^\infty \alpha(u) e^{u/2} y(u)^2\, du = \frac{\pi}{4\sqrt{2}} \sum_{k=1}^N \sqrt{k}\, v_k = \frac{\pi}{4\sqrt{2}} . \tag{3}
$$

Now introduce the amplitude cutoff $y_0 := N^{-1/4}/\log N$ (for $N \ge 3$). Since $V_0 = \sum_{k=1}^N v_k \ge N^{-1/2} \sum_{k=1}^N \sqrt{k}\, v_k = N^{-1/2}$, we have $\sqrt{V_0} \ge N^{-1/4} > y_0$, while $\sqrt{V_0} \le \sqrt{S(v)} = 1$. Hence there is a unique $u_1 \in \mathbb{R}$ such that $y(u_1) = y_0$.

We bound the upper tail $\int_{u_1}^\infty \alpha(u) e^{u/2} y(u)^2\, du$ uniformly in $v$. Set $u_* := \log N + 2\log\log N$, and use $\alpha(u) < 1$:
- On $[u_1, u_*]$ (if $u_1 < u_*$): $y(u)^2 = h(u) \le y_0^2 = N^{-1/2}(\log N)^{-2}$, so
  $$
  \int_{u_1}^{u_*} \alpha(u) e^{u/2} y(u)^2\, du \le y_0^2 \int_{-\infty}^{u_*} e^{u/2}\, du = 2 y_0^2 e^{u_*/2} = \frac{2}{\log N} .
  $$
- On $[\max(u_1, u_*), \infty)$: $y(u)^2 = h(u) \le e^{-2u} \sum_{k=1}^N k^2 v_k \le e^{-2u} N^{3/2} S(v) = e^{-2u} N^{3/2}$, so
  $$
  \int_{\max(u_1, u_*)}^\infty \alpha(u) e^{u/2} y(u)^2\, du \le N^{3/2} \int_{u_*}^\infty e^{-3u/2}\, du = \frac{2}{3} N^{3/2} e^{-3u_*/2} = \frac{2}{3(\log N)^3} .
  $$
Combining with (3) gives
$$
\int_{-\infty}^{u_1} \alpha(u) e^{u/2} y(u)^2\, du \ge \frac{\pi}{4\sqrt{2}} - \frac{2}{\log N} - \frac{2}{3(\log N)^3} . \tag{4}
$$
Moreover, since $\alpha(u) = -y'(u)/y(u)$ and $\sqrt{V_0} \le 1$,
$$
\int_{-\infty}^{u_1} \alpha(u)\, du = \log\!\left(\frac{\sqrt{V_0}}{y_0}\right) \le \log\!\left(\frac{1}{y_0}\right) = \frac{1}{4}\log N + \log\log N . \tag{5}
$$
Applying Cauchy–Schwarz on $(-\infty, u_1]$ with respect to the positive measure $\alpha(u)\, du$ and combining (2), (4), (5):
$$
\left(\frac{\pi}{4\sqrt{2}} - \frac{2}{\log N} - \frac{2}{3(\log N)^3}\right)_+^2
\le \left(\int_{-\infty}^{u_1} \alpha(u)\, du\right)\left(\int_{-\infty}^{u_1} \alpha(u) e^u y(u)^4\, du\right)
\le \left(\frac{1}{4}\log N + \log\log N\right) \frac{\sqrt{2\pi}\, D(v)}{12\pi \lambda^3} .
$$
Substituting $\lambda^3 = (3\pi/2)^{3/2}$ and simplifying
$$
\frac{12\pi (3\pi/2)^{3/2}}{128 \sqrt{2\pi}} = \frac{12 \cdot 3\sqrt{3}\,\pi^2}{128 \cdot 4} = \frac{9\sqrt{3}\,\pi^2}{128}
$$
(times $4$ from $(\frac{1}{4}\log N)^{-1}$ gives $\frac{9\sqrt{3}\pi^2}{32} \cdot \frac{\pi^2}{32} = \frac{9\sqrt{3}\pi^4}{1024}$) yields the stated finite-$N$ bound and the asymptotic lower bound $K \ge \frac{9\sqrt{3}\,\pi^4}{1024}$. $\square$

---

## 3. Sharpness of the Linear-Filter Rice Relaxation and fBm($H=1/4$) Corollary

### Proposition 3.1 (Exact optimality of $a_k = k/(M^2+k^2)$ and tightness on $v_k \propto k^{-3/2}$)
For any fixed spectrum $v$ and fixed threshold $c > 0$, the supremum of the Lemma 2.1 bound
$$
F_{\mathrm{Rice}}(c) := \sup_{a \in \mathbb{R}^N \setminus \{0\}} \left(\sqrt{\frac{2}{\pi}} \frac{\sum_{k=1}^N k a_k v_k}{\sqrt{\sum_{k=1}^N a_k^2 v_k}} - \frac{c}{\pi} \sqrt{\frac{\sum_{k=1}^N k^2 a_k^2 v_k}{\sum_{k=1}^N a_k^2 v_k}}\right)_+
$$
is attained within the 1-parameter family $a_k = k / (s + k^2)$ ($s > -\min\{k^2 : v_k > 0\}$). On the all-harmonic spectrum $v_k = k^{-3/2}$ ($1 \le k \le N$), normalizing by $S(v) = \sum_{k=1}^N k^{-1} \sim \log N$, we have
$$
\lim_{N \to \infty} (\log N) \frac{3\pi}{32} \int_0^\infty c^2 F_{\mathrm{Rice}}(c)\, dc = \frac{9\sqrt{3}\,\pi^4}{1024} .
$$

**Proof sketch.** Fixing $\sum a_k^2 v_k = 1$ and $\sum k^2 a_k^2 v_k \le \omega^2$, the dual Lagrangian for maximizing $\sum k a_k v_k$ has nonnegative multiplier $\beta \ge 0$ on the second constraint, forcing $a_k \propto k/(\mu + \beta k^2)$ with $\mu + \beta k^2 > 0$ on $\operatorname{supp}(v)$. For $v_k = k^{-3/2}$ in the continuum scaling limit $M = e^u$, $h(u) \sim \frac{\pi}{\sqrt{2}} e^{-u/2}$, so $\alpha(u) = -\frac{h'(u)}{2 h(u)} \to \frac{1}{4}$ identically, which is the exact equality case of $\sqrt{\alpha} + \sqrt{3}\sqrt{1 - \alpha} \le 2$ and makes Cauchy–Schwarz in Theorem 2.1 exact. $\square$

### Corollary 3.2 (Lower bound for fractional Brownian motion of Hurst index $1/4$)
Let $B$ be standard fractional Brownian motion with $\mathbb{E}(B(t) - B(s))^2 = |t - s|^{1/2}$ and $\gamma = \lim_{L \to \infty} L^{-1}\mathbb{E}\operatorname{TV}^1(B, [0, L])$. By Sections 11–13 of Zhang & Cui (`proof.md`), the all-harmonic spectrum $v_k = k^{-3/2}$ satisfies $\lim_{N \to \infty} (\log N) D_N^* / (128 S(v)^2) = \frac{3\pi^2}{16} \gamma$. Applying Theorem 2.1 to $v_k = k^{-3/2}$ immediately yields
$$
\gamma \ge \frac{16}{3\pi^2} \cdot \frac{9\sqrt{3}\,\pi^4}{1024} = \frac{3\sqrt{3}\,\pi^2}{64} = 0.8013120128\ldots > 0.8013120 .
$$

---

## 4. Tightened Upper Bound via 2-Tone Slope-Clipped Paired Geometric Comb

Let $b = 2q \ge 8$ be an even integer and set $a := b^{-1/4}$. Define the decreasing, convex function on $[0, \infty)$:
$$
f(\gamma) := \big(\sqrt{1 - \gamma^2} - \gamma \arccos\gamma\big)\,\mathbf{1}_{0 \le \gamma < 1} .
$$

### Lemma 4.1 (Deterministic phase-independent 2-tone slope-clipping bound)
Let $w(t) = R_0 \cos(t - \phi_0) + a R_1 \cos(b t - \phi_1)$ with $R_0, R_1 \ge 0$ and $\phi_0, \phi_1 \in [0, 2\pi)$. Let $r_1(w) \ge r_2(w) \ge \dots$ be its sorted cyclic rainflow ranges (padded with zeros; $r_i(w) = 0$ for $i > b$). Let $0 = m_1 = m_2 = m_3 = m_4 \le m_5 \le \dots \le m_{b-1}$ be the $b - 1$ smallest elements of the $(b + 1)$-element multiset
$$
\mathcal{M}_b := \{0, 0, 0, 0\} \cup \Big\{\sin\!\Big(\min(2k - 1, b - 2k - 1)\frac{\pi}{b}\Big) : 1 \le k \le q - 1\Big\}
\cup \Big\{\sin\!\Big(\min(2k, b - 2k - 2)\frac{\pi}{b}\Big) : 1 \le k \le q - 2\Big\} .
$$
Define the nonincreasing sequence $\tilde{u} = (u_0, u_1, \dots, u_{b-1}, 0, 0, \dots)$ by
$$
u_0 := 2(R_0 + a R_1), \qquad u_k := 2 a R_1\, f\!\left(\frac{R_0 m_k}{b a R_1}\right) \quad (1 \le k \le b - 1),
$$
with $u_k := 0$ if $R_1 = 0$. Then for every $j \ge 1$,
$$
\sum_{i=1}^j r_i(w) \le \sum_{i=1}^j \tilde{u}_{i-1} .
$$

**Proof.** If $R_1 = 0$, $r_1(w) = 2 R_0 = u_0$ and $r_i(w) = 0$ for $i \ge 2$, which is immediate. Assume $R_1 > 0$. By cyclic time shift we may take $\phi_0 = 0$ and $w(t) = x_0(t) + x_1(t)$ with $x_0(t) = R_0 \cos t$ and $x_1(t) = a R_1 \cos(b t - \phi)$, $\phi = 2\pi s$, $s \in [0, 1)$.

Fix any $c \ge 0$. If $c \ge u_0 = 2(R_0 + a R_1)$, then $\|w\|_\infty \le c/2$, so $V_c(w) = 0$. Assume $0 \le c < u_0$, and set $M_0 := R_0 + a R_1 - c/2 > 0$.

**Step 1 (Constructing a periodic tube approximant $y$).** Let $y_1 : [0, \pi] \to \mathbb{R}$ be the forward Skorokhod play operator of $w$ with tube radius $c/2$ started at $y_1(0) := \min(w(0) + c/2, M_0)$. Since $w(0) \le R_0 + a R_1 = M_0 + c/2$, we have $y_1(0) \in [w(0) - c/2, w(0) + c/2]$. Recall that $y_1$ is continuous, satisfies $\|y_1 - w\|_\infty \le c/2$ on $[0, \pi]$, increases only where $y_1(t) = w(t) - c/2$, and decreases only where $y_1(t) = w(t) + c/2$. Since $-R_0 - a R_1 \le w(t) \le R_0 + a R_1$, it follows that $-M_0 \le y_1(t) \le M_0$ for all $t \in [0, \pi]$.

Continue $y_2 : [\pi, 2\pi] \to \mathbb{R}$ as the play operator of $w$ on $[\pi, 2\pi]$ started at $y_2(\pi) := y_1(\pi) \in [w(\pi) - c/2, w(\pi) + c/2]$. Again $-M_0 \le y_2(t) \le M_0$ and $|y_2(2\pi) - w(0)| = |y_2(2\pi) - w(2\pi)| \le c/2$, so
$$
y_2(2\pi) \le \min(w(0) + c/2, M_0) = y_1(0) .
$$
Define a $2\pi$-periodic BV function $y$ on $[0, 2\pi]$ by gluing $y_1$ on $[0, \pi]$, $y_2$ on $[\pi, 2\pi)$, and closing with a nonnegative upward jump $y_1(0) - y_2(2\pi) \ge 0$ at $2\pi$. Then $\|y - w\|_\infty \le c/2$ (closing jumps can be approximated arbitrarily closely by continuous monotone ramps without increasing total variation). Because $y$ is periodic with $y(0) \le M_0$ and $y(\pi) \ge -M_0$, writing $\operatorname{TV}^+$ and $\operatorname{TV}^-$ for positive and negative variations gives the exact identity
$$
\operatorname{TV}(y) = 2\big(y(0) - y(\pi)\big) + 2\operatorname{TV}^+(y_1, [0, \pi]) + 2\operatorname{TV}^-(y_2, [\pi, 2\pi])
\le 2(u_0 - c) + 2\operatorname{TV}^+(y_1, [0, \pi]) + 2\operatorname{TV}^-(y_2, [\pi, 2\pi]) , \tag{6}
$$
where the upward closing jump at $2\pi$ adds $0$ to $\operatorname{TV}^-(y_2, [\pi, 2\pi])$.

**Step 2 (Bounding $\operatorname{TV}^+(y_1, [0, \pi])$ on each upward half-cycle of $x_1$).** Let $I_1, \dots, I_r$ be the maximal closed intervals in $[0, \pi]$ on which $x_1'(t) = b a R_1 \sin(bt - \phi) \ge 0$, ordered from left to right. Outside $\bigcup_{j=1}^r I_j$, both $x_0'(t) \le 0$ and $x_1'(t) \le 0$, so $w'(t) \le 0$ and $y_1$ cannot increase.

On each $I_j = [\alpha_j, \beta_j]$, change variables to $\theta = bt - \phi - (2k - 1)\pi \in [0, \pi]$ (for the corresponding integer $k$) so that $w'(t) = b a R_1\, g(\theta)$ with $g(\theta) = \sin\theta - \kappa \sin(\theta_0 + \theta/b)$, $\kappa = R_0 / (b a R_1) \ge 0$, and $\theta_0 + \theta/b \in [0, \pi]$. We claim $\{\theta \in [0, \pi] : g(\theta) > 0\}$ is at most one open interval. Indeed, if $g$ had two positive bumps separated by a negative local minimum at $\theta_* \in (\theta_1, \theta_2)$ (where $g(\theta_1) > 0, g(\theta_2) > 0$), then $g''(\theta_*) = -\sin\theta_* + (\kappa/b^2)\sin(\theta_0 + \theta_*/b) \ge 0$. Writing $\theta_* = (1-\lambda)\theta_1 + \lambda\theta_2$ and using concavity of $\sin\theta$ together with $\sin(\theta_0 + \theta_*/b) \le \sec(\frac{\pi}{2b})\big[(1-\lambda)\sin(\theta_0+\theta_1/b) + \lambda\sin(\theta_0+\theta_2/b)\big]$ (on $[0, \pi]$, a chord of length $\le \pi/b$ lies within factor $\cos(\frac{\pi}{2b})$ of the arc) gives
$$
\sin\theta_* > (1-\lambda)\sin\theta_1 + \lambda\sin\theta_2
> \kappa \cos\!\left(\frac{\pi}{2b}\right) \sin(\theta_0 + \theta_*/b)
> \frac{\kappa}{b^2} \sin(\theta_0 + \theta_*/b)
$$
(since $\cos(\pi/(2b)) \ge \cos(\pi/16) > 1/64 \ge 1/b^2$ for $b \ge 8$), contradicting $g''(\theta_*) \ge 0$.

Hence on each $I_j$ where $w'$ takes positive values, there is a unique subinterval $[\alpha'_j, \beta'_j] \subset I_j$ such that $w$ is nonincreasing on $[\alpha_j, \alpha'_j]$, nondecreasing on $[\alpha'_j, \beta'_j]$, and nonincreasing on $[\beta'_j, \beta_j]$. Letting $\mu_j := \min_{t \in I_j} \sin t \ge 0$ and $\gamma_j := R_0 \mu_j / (b a R_1)$, we have
$$
w(\beta'_j) - w(\alpha'_j) = \int_{\alpha'_j}^{\beta'_j} \big(b a R_1 \sin(bt - \phi) - R_0 \sin t\big)\, dt
\le a R_1 \int_0^\pi \big(\sin\theta - \gamma_j\big)_+\, d\theta = 2 a R_1\, f(\gamma_j) .
$$
We now verify that $\operatorname{TV}^+(y_1, I_j) \le \big(w(\beta'_j) - w(\alpha'_j) - c\big)_+$ for every $j = 1, \dots, r$:
- For $j = 1$: $w$ is nonincreasing on $[0, \alpha'_1]$, so $w(\alpha'_1) \le w(0)$ and $y_1(\alpha'_1) = \min(y_1(0), w(\alpha'_1) + c/2)$. If $y_1(\alpha'_1) = w(\alpha'_1) + c/2$, then on $[\alpha'_1, \beta'_1]$ the play operator increases by exactly $(w(\beta'_1) - w(\alpha'_1) - c)_+$. Otherwise $y_1(\alpha'_1) = y_1(0) < w(\alpha'_1) + c/2 \le w(0) + c/2$, forcing $y_1(0) = M_0 \ge w(\beta'_1) - c/2$, so $y_1$ increases by $0$ on $I_1$.
- For $j \ge 2$: we claim $w(\alpha'_j) < w(t)$ for every local minimum $t$ of $w$ in $[0, \alpha'_j)$ (including $t = 0$). Indeed, every earlier trough $\alpha'_i$ ($i < j$) satisfies $w(\alpha'_{i+1}) \le w(\alpha'_i + 2\pi/b) < w(\alpha'_i)$ because $x_0$ is strictly decreasing on $[0, \pi]$ and $x_1$ is $(2\pi/b)$-periodic; and for $t = 0$, the full period $[\beta'_{j-1}, \beta'_j]$ contains a point $2k\pi/b \in (0, \pi]$ where $x_1(2k\pi/b) = x_1(0)$, giving $w(\alpha'_j) \le w(2k\pi/b) < w(0)$. Consequently $\min_{[0, \alpha'_j]} w = w(\alpha'_j)$. Therefore, if $y_1$ ever decreased on $[0, \alpha'_j]$, its last decrease ended at $y_1(s) = w(s) + c/2 \ge w(\alpha'_j) + c/2$, forcing $y_1(\alpha'_j) = w(\alpha'_j) + c/2$ and hence $\operatorname{TV}^+(y_1, I_j) = (w(\beta'_j) - w(\alpha'_j) - c)_+$. If $y_1$ never decreased on $[0, \alpha'_j]$ and $y_1(\alpha'_j) < w(\alpha'_j) + c/2$, then $y_1(0) \le y_1(\alpha'_j) < w(\alpha'_j) + c/2 < w(0) + c/2$, which again forces $y_1(0) = M_0$ and $\operatorname{TV}^+(y_1, I_j) = 0$.

Thus $\operatorname{TV}^+(y_1, [0, \pi]) \le \sum_{j=1}^r \big(2 a R_1 f(\gamma_j) - c\big)_+$. By the exact mirror-image argument on $[\pi, 2\pi]$ (where $x_0$ is increasing and $y_2$ only decreases on the $r'$ downward half-cycles of $x_1$), $\operatorname{TV}^-(y_2, [\pi, 2\pi]) \le \sum_{j=1}^{r'} \big(2 a R_1 f(\gamma'_j) - c\big)_+$.

**Step 3 (Phase-independent lower bound on $\{\mu_j\} \cup \{\mu'_j\}$ and rank truncation).** Recall $\phi = 2\pi s$ with $s \in [0, 1)$. Because $b = 2q$ is even, replacing $s$ by $s - 1/2$ swaps the upward half-cycles of $x_1$ on $[0, \pi]$ with the downward half-cycles of $x_1$ on $[\pi, 2\pi]$ (shifted by $\pi$). Thus without loss of generality $s \in [0, 1/2)$, so $2s \in [0, 1)$:
- The upward half-cycles of $x_1$ intersecting $[0, \pi]$ are $I_k = [(2k - 1 + 2s)\frac{\pi}{b}, (2k + 2s)\frac{\pi}{b}] \cap [0, \pi]$ for $k = 0, 1, \dots, q$ (at most $q + 1$ intervals). For $k = 0$ and $k = q$, $\mu \ge 0$; for $1 \le k \le q - 1$, $I_k \subset [(2k - 1)\frac{\pi}{b}, (2k + 1)\frac{\pi}{b}] \subset [0, \pi]$, so $\mu_k \ge \sin\big(\min(2k - 1, b - 2k - 1)\frac{\pi}{b}\big)$.
- The downward half-cycles of $x_1$ intersecting $[\pi, 2\pi]$ (shifted by $-\pi$) are $J_k = [(2k + 2s)\frac{\pi}{b}, (2k + 1 + 2s)\frac{\pi}{b}] \cap [0, \pi]$ for $k = 0, 1, \dots, q - 1$ ($q$ intervals). For $k = 0$ and $k = q - 1$, $\mu' \ge 0$; for $1 \le k \le q - 2$, $J_k \subset [2k\frac{\pi}{b}, (2k + 2)\frac{\pi}{b}] \subset [0, \pi]$, so $\mu'_k \ge \sin\big(\min(2k, b - 2k - 2)\frac{\pi}{b}\big)$.

Hence the multiset of all $r + r' \le b + 1$ slope minima is elementwise bounded below (in increasing order) by the $b + 1$ sorted elements $m_1 \le m_2 \le \dots \le m_{b+1}$ of $\mathcal{M}_b$. Since $f$ is nonincreasing, setting $u_k := 2 a R_1 f(R_0 m_k / (b a R_1))$ ($1 \le k \le b + 1$) gives $u_0 \ge u_1 \ge \dots \ge u_{b+1}$ and, from (6),
$$
V_c(w) \le \operatorname{TV}(y) \le 2(u_0 - c)_+ + 2 \sum_{k=1}^{b+1} (u_k - c)_+ \qquad \forall c \ge 0 .
$$
By the prefix-sum identity $\sum_{i=1}^j r_i(w) = \inf_{c \ge 0} (jc + \frac{1}{2} V_c(w))$ (Zhang & Cui, Section 5), it follows that $\sum_{i=1}^j r_i(w) \le \sum_{i=1}^j u_{i-1}$ for every $1 \le j \le b$. Finally, because $w$ is a trigonometric polynomial of degree $b$, it has at most $b$ cycles ($r_i(w) = 0$ for $i > b$), so for every $j > b$,
$$
\sum_{i=1}^j r_i(w) = \sum_{i=1}^b r_i(w) \le \sum_{i=1}^b u_{i-1} = \sum_{i=1}^j \tilde{u}_{i-1} . \qquad \square
$$

### Theorem 4.1 (Paired geometric comb upper bound)
Let $b = 2q \ge 8$ be an even integer, $a = b^{-1/4}$, $Y = \sum_{j=0}^\infty a^j R_j$ with i.i.d. standard Rayleigh $R_j$, and let $R_0, R_1, Y'$ be independent with $Y' \stackrel{d}{=} Y$. Then
$$
K \le U_{\mathrm{paired}}(b) := \frac{\log b}{16}\left((1 - b^{-1})\,\mathbb{E}[Y^4] + \frac{1}{b} \sum_{k=1}^{b-1} \mathbb{E}\!\left[\left(R_1 f\!\left(\frac{R_0 m_k}{b a R_1}\right) + a Y'\right)^4\right]\right) .
$$
Evaluating at $b = 1080$ with certified interval arithmetic (`submission/verify.py`) yields
$$
K \le U_{\mathrm{paired}}(1080) < 11.4062 .
$$

**Proof.** For $L \ge 1$, form the $M = 2L$-tone Gaussian process of degree $N_L = b^{2L-1}$ and $S = 2L$:
$$
X(t) = \sum_{m=0}^{L-1} Z_m(t), \qquad Z_m(t) = b^{-m/2} W_m(b^{2m} t),
$$
where $W_m(t) = R_{2m}\cos(t - \phi_{2m}) + a R_{2m+1}\cos(b t - \phi_{2m+1})$ are i.i.d. copies of $W$. By block scaling (Zhang & Cui, Section 5) and Lemma 4.1, the prefix sums of $r(Z_m)$ are majorized by the nonincreasing list $\tilde{U}^{(m)}$ consisting of $b^{2m}$ copies of $a^{2m} u_0(W_m)$ on ranks $1 \le i \le b^{2m}$, $b^{2m}$ copies each of $a^{2m} u_k(W_m)$ ($k = 1, \dots, b - 1$) on ranks $b^{2m} < i \le b^{2m+1}$, and $0$ for $i > b^{2m+1}$.

By prefix majorization (Zhang & Cui, Section 5), $\sum_{i \ge 1} r_i(X)^4 \le \sum_{i \ge 1} \big(\sum_{m=0}^{L-1} \tilde{U}_i^{(m)}\big)^4$. Partition the rank axis:
- Rank $i = 1$: $\sum_{m=0}^{L-1} \tilde{U}_1^{(m)} = 2\sum_{m=0}^{L-1} a^{2m}(R_{2m} + a R_{2m+1}) \le 2 Y$, contributing at most $16\mathbb{E}[Y^4]$.
- Even strips $b^{2l-1} < i \le b^{2l}$ ($1 \le l \le L - 1$, length $(1 - b^{-1}) b^{2l}$): only $m \ge l$ are nonzero, summing to $\le 2 a^{2l} Y'$ ($Y' \stackrel{d}{=} Y$), contributing at most $(1 - b^{-1}) b^{2l} \cdot 16 a^{8l} \mathbb{E}[Y^4] = 16(1 - b^{-1}) \mathbb{E}[Y^4]$.
- Odd strips $b^{2l} < i \le b^{2l+1}$ ($0 \le l \le L - 1$): only $m \ge l$ are nonzero. For each $k \in \{1, \dots, b - 1\}$, on its $b^{2l}$ assigned ranks, block $l$ contributes $2 a^{2l+1} R_{2l+1} f(\gamma_k^{(l)})$ while blocks $m \ge l + 1$ sum to $\le 2 a^{2l+2} Y''$ (with $Y'' \stackrel{d}{=} Y$ independent of $W_l$). Since $b^{2l} (2 a^{2l+1})^4 = 16/b$, strip $l$ contributes at most $\frac{16}{b} \sum_{k=1}^{b-1} \mathbb{E}\big[(R_1 f(\gamma_k) + a Y'')^4\big]$.

Summing all strips, normalizing by $128 S^2 = 128 \cdot 4 L^2 = 512 L^2$, multiplying by $\log N_L = (2L - 1)\log b$, and letting $L \to \infty$ (valid along a subsequence since $K = \lim_{N \to \infty} (\log N) m_N$ exists) gives the stated formula for $U_{\mathrm{paired}}(b)$.

To certify $U_{\mathrm{paired}}(b)$ numerically with zero quadrature error, expand $(R_1 f(\gamma_k) + a Y')^4$ binomially and write $(R_0, R_1) = (r\cos\theta, r\sin\theta)$ in polar coordinates on $(0, \infty) \times (0, \pi/2)$. Since the joint Rayleigh density is $r_0 r_1 e^{-(r_0^2+r_1^2)/2} dr_0 dr_1 = (\frac{1}{2} r^3 e^{-r^2/2}\, dr)(2\sin\theta\cos\theta\, d\theta)$, the variables $r$ and $\theta$ are independent with $\mathbb{E}[r^p] = 2^{p/2}\Gamma(2 + p/2)$ and $\gamma_k = c_k \cot\theta$ ($c_k = m_k / (b a)$) depending only on $\theta$:
$$
\mathbb{E}\big[(R_1 f(\gamma_k))^p\big] = \mathbb{E}[r^p] \int_0^{\pi/2} 2 \sin^{p+1}(\theta) \cos(\theta)\, f(c_k \cot\theta)^p\, d\theta .
$$
Because $\theta \mapsto f(c_k \cot\theta)^p$ is nondecreasing on $(0, \pi/2)$ and $2\sin^{p+1}(\theta)\cos(\theta)\, d\theta = d\big(\frac{2}{p+2}\sin^{p+2}\theta\big)$, on any partition $0 = \theta_0 < \theta_1 < \dots < \theta_{N_t} = \pi/2$ the integral is rigorously upper-bounded by the Stieltjes–Darboux sum
$$
\sum_{i=0}^{N_t - 1} \frac{2}{p + 2}\big(\sin^{p+2}\theta_{i+1} - \sin^{p+2}\theta_i\big)\, f(c_k \cot\theta_{i+1})^p .
$$
Moreover, since $c \mapsto \mathbb{E}[(R_1 f(c\cot\theta))^p]$ is nonincreasing in $c$, binning $m_k = \sin(j\pi/b)$ strictly downward to $\lfloor n_{\mathrm{bins}} m_k \rfloor / n_{\mathrm{bins}}$ preserves the rigorous upper bound. Evaluated in 160-bit interval arithmetic at $b = 1080$, $N_t = 512$, $n_{\mathrm{bins}} = 64$, `submission/verify.py` certifies $U_{\mathrm{paired}}(1080) \in [11.406187074058581, 11.406187074058582] < 11.4062$. $\square$

---

## 5. Submodularity and Gaussian Rainflow Comparison Theorem

We record a structural monotonicity theorem for rainflow damage of Gaussian processes, proved in four lines from the tube representation.

### Theorem 5.1 (Submodularity and Gaussian Rainflow Comparison)
1. For every integer $n \ge 2$ and every $c \ge 0$, both the cyclic truncated variation $V_c : \mathbb{R}^n \to [0, \infty)$ and the interval truncated variation $\operatorname{TV}^c : \mathbb{R}^n \to [0, \infty)$ are **submodular** on $\mathbb{R}^n$:
   $$
   V_c(x \vee x') + V_c(x \wedge x') \le V_c(x) + V_c(x') \qquad \forall x, x' \in \mathbb{R}^n .
   $$
2. Let $X(t)$ and $Y(t)$ be centered continuous $2\pi$-periodic Gaussian processes (or centered Gaussian vectors on any finite index set $T$). If their variograms satisfy
   $$
   \mathbb{E}\big[(X(s) - X(t))^2\big] \ge \mathbb{E}\big[(Y(s) - Y(t))^2\big] \qquad \forall s, t,
   $$
   then $\mathbb{E}[V_c(X)] \ge \mathbb{E}[V_c(Y)]$ for every $c \ge 0$, and consequently $\mathbb{E}\sum_i r_i(X)^4 \ge \mathbb{E}\sum_i r_i(Y)^4$.

**Proof.** (1) By Section 4 of Zhang & Cui (`proof.md`), $V_c(x) = \inf_{y \in \mathbb{R}^n : \|y - x\|_\infty \le c/2} L(y)$, where $L(y) = \sum_{i=1}^n |y_i - y_{i-1}|$ (cyclic indices). For any real numbers $a, b, u, v$, checking cases gives $|(a \vee b) - (u \vee v)| + |(a \wedge b) - (u \wedge v)| \le |a - u| + |b - v|$, so $L$ is submodular on $\mathbb{R}^n$. Moreover, the constraint set $\{(x, y) \in \mathbb{R}^n \times \mathbb{R}^n : \|y - x\|_\infty \le c/2\}$ is a sublattice: if $|y_i - x_i| \le c/2$ and $|y'_i - x'_i| \le c/2$, then $|(y_i \vee y'_i) - (x_i \vee x'_i)| \le c/2$ and $|(y_i \wedge y'_i) - (x_i \wedge x'_i)| \le c/2$. Taking optimal $y, y'$ for $x, x'$ gives
$$
V_c(x \vee x') + V_c(x \wedge x') \le L(y \vee y') + L(y \wedge y') \le L(y) + L(y') = V_c(x) + V_c(x') .
$$
The identical argument applies to interval $\operatorname{TV}^c$ using $\sum_{i=1}^{n-1} |y_i - y_{i-1}|$.

(2) On a finite set $T$ of size $n$, smooth $V_c$ by Gaussian convolution $V_{c,\varepsilon}(x) = \mathbb{E}[V_c(x + \varepsilon G)]$ ($G \sim \mathcal{N}(0, I_n)$). Then $V_{c,\varepsilon}$ is $C^\infty$, shift-invariant ($V_{c,\varepsilon}(x + a\mathbf{1}) = V_{c,\varepsilon}(x)$), linearly bounded at infinity, and submodular, so $\partial_{ij} V_{c,\varepsilon} \le 0$ for all $i \ne j$ and $\sum_j \partial_{ij} V_{c,\varepsilon} = 0$. For the Gaussian interpolation $X_\theta = \sqrt{\theta}\, X + \sqrt{1 - \theta}\, Y$ ($\theta \in [0, 1]$), Gaussian integration by parts and shift-invariance give
$$
\frac{d}{d\theta}\,\mathbb{E}\big[V_{c,\varepsilon}(X_\theta)\big]
= \frac{1}{2} \sum_{i, j} (\Sigma^X_{ij} - \Sigma^Y_{ij})\,\mathbb{E}[\partial_{ij} V_{c,\varepsilon}(X_\theta)]
= -\frac{1}{4} \sum_{i \ne j} \big(\sigma_X^2(i, j) - \sigma_Y^2(i, j)\big)\,\mathbb{E}[\partial_{ij} V_{c,\varepsilon}(X_\theta)] \ge 0 .
$$
Integrating over $\theta \in [0, 1]$ and letting $\varepsilon \downarrow 0$ yields $\mathbb{E}[V_c(X)] \ge \mathbb{E}[V_c(Y)]$ on $T$; for continuous periodic processes, pass to the supremum along increasing dyadic partitions and apply monotone convergence, then integrate $6 c^2\, dc$ for fourth-power damage. $\square$

---

## 6. Diagnostic Landscape (Monte Carlo — Not Proved Bounds) and Remaining Gap

To clarify where $K$ likely resides and what blocks a $1.10$ enclosure, we separate the following **unproved Monte Carlo diagnostics** from the proved theorems above:

1. **Control-variate evaluation of geometric combs.** Using exact 2-tone FFT simulation plus the exact Rayleigh tail $Y_2 = \sum_{j \ge 2} a^j R_j$ paired against the exact Section-6 control variate gives the asymptotic geometric-comb coefficient $K_{\mathrm{comb}}(b)$:
   - $b = 16$: $16.616 \pm 0.132$ (Section-6 upper: $20.832$)
   - $b = 64$: $12.886 \pm 0.039$ (Section-6 upper: $14.021$)
   - $b = 256$: $11.569 \pm 0.016$ (Section-6 upper: $11.978$)
   - $b = 512$: $11.382 \pm 0.017$ (Section-6 upper: $11.607$)
   - $b = 1024$: $11.328 \pm 0.011$ (Section-6 upper: $11.473$)
   - $b = 1296$: $11.351 \pm 0.008$ (Section-6 upper: $11.468$)
2. **All-harmonic / fBm($H = 1/4$) benchmark.** Exact Davies–Harte simulations of $B_{1/4}$ on step sizes $\Delta t = 2^{-4}, 2^{-6}, 2^{-8}, 2^{-10}, 2^{-12}$ give $\gamma_{\Delta t} = 1.432, 2.516, 3.993, 5.644, 7.560$ (so $(3\pi^2/16)\gamma_{\Delta t}$ already reaches $13.99 > U$ at $\Delta t = 2^{-12}$, and $O(\Delta t^{1/4})$ extrapolation suggests $\gamma(1/4) \approx 17$, $K_{\mathrm{all}} \approx 31$).
3. **Multi-tone blocks and gradient search.** Testing multi-tone blocks (`[1,2]`, `[1,2,3]`, `[1,2,3,4]`, `[1..8]`, `[1,16]`, `[1,64]`, narrow bands, decorrelated clusters) and fresh-batch pathwise-gradient Riemannian SGD on $N \le 1024$ revealed no asymptotic construction below $\approx 11.3$.
4. **Remaining gap to $U/L \le 1.10$.** These diagnostics strongly suggest $K \approx 11.0\text{--}11.33$, meaning that the proved upper bound $U < 11.4062$ is likely already within $1\text{--}4\%$ of $K$, whereas bridging the remaining factor of $\approx 7.7$ requires raising $L$ from $1.483$ to $> 10.37$. By Proposition 3.1, no un-gated linear-filter Rice test can exceed $1.4829$ on $v_k = k^{-3/2}$; Hilbert-envelope gating $\varphi = \mathbf{1}_{R > \tau}\operatorname{sgn}(Y')$ raises the lower bound on sparse combs ($b = 1296$) to $\approx 6.78$, but still falls back to $1.483$ on broadband spectra. Reaching $L > 10.37$ uniformly will likely require a genuinely nonlinear multi-scale lower bound that simultaneously captures high-frequency peak boosting on sparse spectra and multi-point excursion roughness on broadband spectra.

---

## 7. Sources Used

1. X. Zhang and Z. Cui, *How much fatigue can one spectral moment overpredict?*, Physics Commons PC-90402 / Issue #3441, pinned repository [`DelicateNorman/spectral-rainflow-limit@02fd503`](https://github.com/DelicateNorman/spectral-rainflow-limit/tree/02fd503ea3ad30927f8e6c59cf0bcec63823855f) (`proof.md`, `verify.py`, `audit.py`, `cycles.cpp`, `grid.txt`, `log.md`).
2. Physics Commons problem page and issue thread: [PC-90402](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90402), [Issue #3441](https://github.com/OpenRSI-Foundation/physics-commons/issues/3441).
