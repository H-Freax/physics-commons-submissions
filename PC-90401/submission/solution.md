# Positive Resolution of PC-90401: Optimality of Uniform Phase Cells for Nearly Ballistic Josephson Diodes

## 1. Main Theorem

Fix $c > 0$ and $s > 0$. For integers $N > s$, let
$$
\frac{2k_B T}{\Delta} = \frac{c}{N}, \qquad \tau = 1 - \frac{s^2}{N^2}, \qquad D(x) = \sqrt{\sin^2(x/2) + (s/N)^2 \cos^2(x/2)},
$$
$$
f_N(x) = -\tau \cos(x/2) \frac{\sin(x/2)}{D(x)} \tanh\!\left(\frac{N D(x)}{c}\right).
$$
For any probability measure $\mu = \sum_{i=1}^N w_i \delta_{\theta_i}$ supported on at most $N$ points of the circle $\mathbb{T} = \mathbb{R} / 2\pi\mathbb{Z}$, set $I = f_N * \mu$, $A = \max_{x \in \mathbb{T}} I(x)$, $B = -\min_{x \in \mathbb{T}} I(x)$, and $b_N(c, s) = \inf \{ B : A \ge 2/\sqrt{N} \}$. For $t > 0$, define
$$
\lambda_j = \sqrt{4s^2 + \pi^2 c^2 (2j + 1)^2} \quad (j \ge 0), \qquad W(t) = 2\pi c t \sum_{j=0}^\infty e^{-\lambda_j t},
$$
and
$$
R(c, s) = \max_{x \in \mathbb{T}} \frac{2}{\pi} \sum_{n=1}^\infty \frac{W(n)}{n} \sin(nx).
$$

For each integer $M \ge 1$ and each probability measure $\nu$ supported on at most $M$ points of $\mathbb{T}$, define the scaled cell ripple function
$$
V_{M,\nu}(x) = \frac{2M}{\pi} \sum_{n=1}^\infty \frac{W(n/M)}{n} \int_{\mathbb{T}} \sin(n(x-y))\, d\nu(y).
$$

**Theorem 1 (Uniform Cell Optimality).** *For every $c > 0$, every $s \ge 0$, every integer $M \ge 1$, and every probability measure $\nu$ supported on at most $M$ points of $\mathbb{T}$,*
$$
\max_{x \in \mathbb{T}} V_{M,\nu}(x) \ge R(c, s),
$$
*with equality if and only if $\nu$ is a rotation of the uniform $M$-point comb $\nu_{\mathrm{unif}, M} = \frac{1}{M} \sum_{m=0}^{M-1} \delta_{2\pi m / M}$.*

**Corollary (Resolution of PC-90401).** *For every fixed $c > 0$ and $s > 0$,*
$$
\lim_{N \to \infty} N b_N(c, s) = 1 + R(c, s).
$$

*Proof of Corollary from Theorem 1.* In the accompanying partial proof of the proposers (`proof.md`, Sections 3–9, at commit `bcbf494bc93a08ed3b2741440b914d961d1921bd`), it is proved that for every fixed $c > 0$ and $s \ge 0$, the limit exists and satisfies
$$
\lim_{N \to \infty} N b_N(c, s) = 1 + \inf_{M \ge 1} \min_{\nu} \max_{x \in \mathbb{T}} V_{M,\nu}(x),
$$
where the minimum ranges over probability measures $\nu$ supported on at most $M$ points of $\mathbb{T}$, and that the uniform comb $\nu_{\mathrm{unif}, M}$ achieves $\max_{x \in \mathbb{T}} V_{M,\nu_{\mathrm{unif}, M}}(x) = R(c, s)$ for every $M \ge 1$. Theorem 1 shows that $\min_{\nu} \max_{x \in \mathbb{T}} V_{M,\nu}(x) = R(c, s)$ for every $M \ge 1$, immediately establishing $\lim_{N \to \infty} N b_N(c, s) = 1 + R(c, s)$. $\square$

---

## 2. Proof Overview

The difficulty at positive reflection ($s > 0$) identified in Section 13 of `proof.md` is that the smoothing kernel $P_M$ (with Fourier multiplier $W(n/M)$) develops algebraic tails $p(u) \sim 2s^2 / |u|^3$ and is **not** variation-diminishing on general piecewise constant inputs.

We bypass this obstruction completely in four self-contained steps:

1. **Pair-energy relaxation (Section 3):** Let $x_1 \in (0, \pi)$ be a global maximizer of the single-arm ripple $\Phi_1(x) = \frac{2}{\pi} \sum_{n=1}^\infty \frac{W(n)}{n} \sin(nx)$, and set $x_0 = x_1 / M \in (0, \pi/M)$. Integrating $V_{M,\nu}(x)$ against the shifted probability measure $\nu * \delta_{x_0}$ bounds $\max_x V_{M,\nu}(x)$ from below by a symmetric quadratic pair energy $\mathcal{E}(\nu) = \iint K(y - y')\, d\nu(y)\, d\nu(y')$, with equality for $\nu = \nu_{\mathrm{unif}, M}$. The even kernel $K(d) = \frac{1}{2}(\Phi_M(x_0+d) + \Phi_M(x_0-d))$ is the convolution of the boxcar $\mathbf{1}_{[-x_0, x_0]}$ with the smoothing kernel.
2. **Positive Gaussian-mixture decomposition of $W(t)$ (Section 4):** Using an explicit elementary integral identity and the Poisson summation formula (Jacobi theta modular transformation), we prove that for **every** $c > 0$ and $s \ge 0$,
   $$
   W(t) = \int_0^\infty e^{-t^2 / (4\tau)} w(\tau)\, d\tau \qquad (t > 0),
   $$
   where $w(\tau) > 0$ for all $\tau > 0$ and $\int_0^\infty w(\tau)\, d\tau = 1$. Consequently, the pair energy $\mathcal{E}(\nu) + \frac{M x_0}{\pi}$ is a **strictly positive mixture** of heat-kernel boxcar pair energies $E_{T(\tau), x_0}(\nu)$ with $T(\tau) = (4\tau M^2)^{-1} > 0$, all sharing the **same** fixed half-width $x_0 \in (0, \pi/M)$.
3. **Self-contained variation-diminishing property for the periodic heat kernel (Section 5):** For each fixed $T > 0$, the periodic heat kernel $\theta_T$ is variation-diminishing with multiplicity on piecewise constant inputs. We give a complete, elementary proof via Taylor/Hermite zero-splitting at $t = T - \epsilon$ and the rational approximation $(1 - \frac{t}{L}\partial_x^2)^{-L} \to e^{t\partial_x^2}$.
4. **Minimizer classification via a sharp cyclic sign-change lemma (Sections 6–7):** At any global minimizer $\nu_* = \sum_{i=1}^k w_i \delta_{y_i}$ ($1 \le k \le M$) of $E_{T, x_0}(\nu)$, first-order optimality forces the potential $U = K_T * \nu_*$ to have $k$ double contact points at $y_1, \dots, y_k$ and no other contact points. Translating $U$ by the smallest cyclic gap $a$ produces $D(x) = U(x) - U(x-a) = (\theta_T * g)(x)$. An elementary combinatorial lemma proves that whenever $0 < x_0 < \pi/k$, the step function $g$ has at most $2k - 2$ cyclic sign changes, forcing $D \equiv 0$, equal spacing, equal weights, and finally $k = M$ via a maximum-principle monotonicity check.

Because $E_{T, x_0}(\nu) \ge E_{T, x_0}(\nu_{\mathrm{unif}, M})$ holds for every $T > 0$ (with equality iff $\nu$ is a rotation of $\nu_{\mathrm{unif}, M}$), integrating against $w(\tau)\, d\tau > 0$ proves Theorem 1 and uniqueness in one line.

---

## 3. Peak Location and Pair-Energy Reduction

Fix $c > 0$, $s \ge 0$, and an integer $M \ge 1$. For $M = 1$, every $1$-atomic probability measure is $\nu = \delta_{y_1}$, so $\max_{x \in \mathbb{T}} V_{1,\nu}(x) = R(c, s)$ trivially. Assume henceforth that $M \ge 2$.

Define the real-analytic, odd, $2\pi$-periodic functions
$$
\Phi_M(x) = \frac{2M}{\pi} \sum_{n=1}^\infty \frac{W(n/M)}{n} \sin(nx) = 4c \sum_{j=0}^\infty \sum_{n=1}^\infty e^{-n \lambda_j / M} \sin(nx),
$$
so that $V_{M,\nu}(x) = (\Phi_M * \nu)(x) = \int_{\mathbb{T}} \Phi_M(x - y)\, d\nu(y)$.

**Lemma 1 (Location of the comb peak).** *We have $R(c, s) > 0$, and every global maximizer $x_1 \in [0, 2\pi]$ of $\Phi_1(x)$ lies in the open interval $(0, \pi)$.*

*Proof.* Using the elementary identity $\sum_{n=1}^\infty r^n \sin(nx) = \operatorname{Im}\!\left(\frac{r e^{ix}}{1 - r e^{ix}}\right) = \frac{\sin x}{2(\cosh\alpha - \cos x)}$ for $r = e^{-\alpha} \in (0, 1)$, Fubini's theorem (justified by $\sum_{j=0}^\infty \sum_{n=1}^\infty e^{-n\lambda_j} < \infty$) yields
$$
\Phi_1(x) = 2c \sum_{j=0}^\infty \frac{\sin x}{\cosh \lambda_j - \cos x}.
$$
Since $\cosh \lambda_j > 1 \ge \cos x$ for all $j \ge 0$, we have $\Phi_1(x) > 0$ for all $x \in (0, \pi)$, $\Phi_1(0) = \Phi_1(\pi) = 0$, and $\Phi_1(x) < 0$ for all $x \in (\pi, 2\pi)$. Thus $R(c, s) = \max_{x \in \mathbb{T}} \Phi_1(x) > 0$, and every global maximizer $x_1$ lies strictly in $(0, \pi)$. $\square$

Fix a global maximizer $x_1 \in (0, \pi)$ of $\Phi_1$ and set
$$
x_0 := \frac{x_1}{M} \in \left(0, \frac{\pi}{M}\right).
$$
For any probability measure $\nu = \sum_{i=1}^k w_i \delta_{y_i}$ supported on $k \le M$ points of $\mathbb{T}$, testing $V_{M,\nu}$ against the shifted probability measure $\nu * \delta_{x_0} = \sum_{i=1}^k w_i \delta_{y_i + x_0}$ gives
$$
\max_{x \in \mathbb{T}} V_{M,\nu}(x) \ge \int_{\mathbb{T}} V_{M,\nu}(x)\, d(\nu * \delta_{x_0})(x) = \sum_{i,j=1}^k w_i w_j \Phi_M(x_0 + y_i - y_j).
$$
Symmetrizing over $(i, j)$ gives
$$
\max_{x \in \mathbb{T}} V_{M,\nu}(x) \ge \mathcal{E}(\nu) := \sum_{i,j=1}^k w_i w_j K(y_i - y_j),
$$
where the even, real-analytic, $2\pi$-periodic kernel $K$ is
$$
K(d) := \frac{1}{2}\big(\Phi_M(x_0 + d) + \Phi_M(x_0 - d)\big) = \frac{2M}{\pi} \sum_{n=1}^\infty \frac{W(n/M)}{n} \sin(n x_0) \cos(nd).
\tag{1}
$$

For the uniform $M$-point comb $\nu_{\mathrm{unif}, M} = \frac{1}{M} \sum_{m=0}^{M-1} \delta_{2\pi m / M}$, we have $\int e^{-iny}\, d\nu_{\mathrm{unif}, M}(y) = 1$ if $M \mid n$ and $0$ otherwise, so $V_{M, \nu_{\mathrm{unif}, M}}(x) = \Phi_1(Mx)$. At every atom $2\pi m / M + x_0$ of $\nu_{\mathrm{unif}, M} * \delta_{x_0}$, $V_{M, \nu_{\mathrm{unif}, M}}(2\pi m/M + x_0) = \Phi_1(x_1) = R(c, s)$. Therefore,
$$
\mathcal{E}(\nu_{\mathrm{unif}, M}) = \int_{\mathbb{T}} V_{M, \nu_{\mathrm{unif}, M}}(x)\, d(\nu_{\mathrm{unif}, M} * \delta_{x_0})(x) = R(c, s).
\tag{2}
$$

---

## 4. Positive Gaussian-Mixture Representation of $W(t)$

**Lemma 2 (Gaussian-mixture representation).** *For every $c > 0$ and $s \ge 0$, define for $\tau > 0$:*
$$
w(\tau) := 2c \sqrt{\frac{\pi}{\tau}} \sum_{j=0}^\infty \big(2\tau \lambda_j^2 - 1\big) e^{-\tau \lambda_j^2}.
$$
*Then:*
1. *$w(\tau)$ is well-defined and strictly positive for every $\tau > 0$;*
2. *for every $t > 0$,*
   $$
   W(t) = \int_0^\infty e^{-\frac{t^2}{4\tau}} w(\tau)\, d\tau;
   \tag{3}
   $$
3. *$\int_0^\infty w(\tau)\, d\tau = 1$.*

*Proof.* First we prove (1). Since $\lambda_j^2 = 4s^2 + \pi^2 c^2 (2j+1)^2$, the series defining $w(\tau)$ converges absolutely for every $\tau > 0$. Setting $\alpha := \tau \pi^2 c^2 > 0$, we factor out $e^{-4\tau s^2}$:
$$
w(\tau) = 2c \sqrt{\frac{\pi}{\tau}}\, e^{-4\tau s^2} \left[ 8\tau s^2 \sum_{j=0}^\infty e^{-\alpha (2j+1)^2} + S(\alpha) \right],
$$
where
$$
S(\alpha) := \sum_{j=0}^\infty \big(2\alpha (2j+1)^2 - 1\big) e^{-\alpha (2j+1)^2}.
$$
Since $8\tau s^2 \sum_{j=0}^\infty e^{-\alpha(2j+1)^2} \ge 0$, it suffices to show $S(\alpha) > 0$ for all $\alpha > 0$.

- For $\alpha \ge \frac{1}{2}$, every term satisfies $2\alpha (2j+1)^2 - 1 \ge (2j+1)^2 - 1 \ge 0$, with strict inequality for $j \ge 1$; hence $S(\alpha) > 0$.
- For $0 < \alpha < \frac{\pi^2}{4}$ (which overlaps $\alpha \ge \frac{1}{2}$), apply the Poisson summation formula $\sum_{n \in \mathbb{Z}} e^{-\alpha n^2} = \sqrt{\pi/\alpha} \sum_{m \in \mathbb{Z}} e^{-\pi^2 m^2 / \alpha}$ to the difference between all integers and even integers:
  $$
  \sum_{n \in \mathbb{Z}} e^{-\alpha (2n+1)^2} = \sum_{n \in \mathbb{Z}} e^{-\alpha n^2} - \sum_{n \in \mathbb{Z}} e^{-4\alpha n^2} = \frac{1}{2}\sqrt{\frac{\pi}{\alpha}} \sum_{m \in \mathbb{Z}} (-1)^m e^{-\frac{\pi^2 m^2}{4\alpha}}.
  $$
  By symmetry in $n \mapsto -n - 1$, $\sum_{j=0}^\infty e^{-\alpha(2j+1)^2} = \frac{1}{2} \sum_{n \in \mathbb{Z}} e^{-\alpha(2n+1)^2}$, so
  $$
  \sqrt{\alpha} \sum_{j=0}^\infty e^{-\alpha (2j+1)^2} = \frac{\sqrt{\pi}}{4} \left( 1 + 2 \sum_{m=1}^\infty (-1)^m e^{-\frac{\pi^2 m^2}{4\alpha}} \right).
  $$
  Differentiating both sides with respect to $\alpha > 0$ (justified by uniform convergence of the differentiated series on compact subsets of $(0, \infty)$) gives
  $$
  -\frac{1}{2\sqrt{\alpha}} S(\alpha) = \frac{\sqrt{\pi}}{2} \sum_{m=1}^\infty (-1)^m \frac{\pi^2 m^2}{4\alpha^2} e^{-\frac{\pi^2 m^2}{4\alpha}},
  $$
  and therefore
  $$
  S(\alpha) = \frac{\pi^{5/2}}{4 \alpha^{3/2}} \sum_{m=1}^\infty (-1)^{m-1} m^2 e^{-\frac{\pi^2 m^2}{4\alpha}}.
  \tag{4}
  $$
  For $0 < \alpha < \frac{\pi^2}{4}$, the function $h(x) = x e^{-\pi^2 x / (4\alpha)}$ satisfies $h'(x) = (1 - \frac{\pi^2 x}{4\alpha}) e^{-\pi^2 x / (4\alpha)} < 0$ for all $x \ge 1$. Hence the magnitudes $a_m = m^2 e^{-\pi^2 m^2 / (4\alpha)} = h(m^2)$ are strictly decreasing in $m \ge 1$ and tend to $0$. Grouping consecutive pairs $(a_1 - a_2) + (a_3 - a_4) + \dots > 0$ gives $S(\alpha) > 0$.

Thus $S(\alpha) > 0$ for all $\alpha > 0$, proving (1).

Next we prove (2). For any $\lambda > 0$ and $t > 0$, substituting $\tau = u^2$ and then $u = \frac{t}{2\lambda r}$ and averaging the two integrals gives the standard identity
$$
\int_0^\infty \tau^{-1/2} e^{-\frac{t^2}{4\tau} - \lambda^2 \tau}\, d\tau
= 2 e^{-\lambda t} \int_0^\infty e^{-\left(\lambda u - \frac{t}{2u}\right)^2}\, du
= e^{-\lambda t} \int_0^\infty \left(1 + \frac{t}{2\lambda u^2}\right) e^{-\left(\lambda u - \frac{t}{2u}\right)^2}\, du
= \frac{\sqrt{\pi}}{\lambda} e^{-\lambda t},
$$
via $v = \lambda u - \frac{t}{2u} \in (-\infty, \infty)$. Differentiating with respect to $\lambda$ (justified by dominated convergence) yields
$$
\int_0^\infty \tau^{1/2} e^{-\frac{t^2}{4\tau} - \lambda^2 \tau}\, d\tau = -\frac{1}{2\lambda} \frac{d}{d\lambda}\!\left(\frac{\sqrt{\pi}}{\lambda} e^{-\lambda t}\right) = \frac{\sqrt{\pi}(1 + \lambda t)}{2\lambda^3} e^{-\lambda t}.
$$
Combining these two identities gives, for every $\lambda > 0$ and $t > 0$,
$$
\int_0^\infty \sqrt{\frac{\pi}{\tau}}\, (2\tau \lambda^2 - 1) e^{-\frac{t^2}{4\tau} - \lambda^2 \tau}\, d\tau
= \pi \left(\frac{1 + \lambda t}{\lambda} - \frac{1}{\lambda}\right) e^{-\lambda t} = \pi t e^{-\lambda t},
$$
and the absolute bound
$$
\int_0^\infty \sqrt{\frac{\pi}{\tau}}\, |2\tau \lambda^2 - 1| e^{-\frac{t^2}{4\tau} - \lambda^2 \tau}\, d\tau
\le \int_0^\infty \sqrt{\frac{\pi}{\tau}}\, (2\tau \lambda^2 + 1) e^{-\frac{t^2}{4\tau} - \lambda^2 \tau}\, d\tau
= \frac{\pi(2 + \lambda t)}{\lambda} e^{-\lambda t}.
$$
For fixed $t > 0$, $\sum_{j=0}^\infty \frac{2 + \lambda_j t}{\lambda_j} e^{-\lambda_j t} < \infty$ because $\lambda_j \ge \pi c (2j+1)$. By Fubini's theorem we may interchange the sum over $j \ge 0$ and the integral over $\tau \in (0, \infty)$, obtaining
$$
\int_0^\infty e^{-\frac{t^2}{4\tau}} w(\tau)\, d\tau = 2c \sum_{j=0}^\infty \pi t e^{-\lambda_j t} = 2\pi c t \sum_{j=0}^\infty e^{-\lambda_j t} = W(t),
$$
which proves (2).

Finally, for (3), observe that as $t \to 0^+$, $e^{-t^2/(4\tau)} \uparrow 1$ monotonically for every $\tau > 0$ and $w(\tau) > 0$. By the monotone convergence theorem, $\int_0^\infty w(\tau)\, d\tau = \lim_{t \to 0^+} W(t)$. To evaluate this limit, write $y_j = \pi c (2j+1)$. For $s = 0$, $W(t) = 2\pi c t \sum_{j=0}^\infty e^{-t y_j} = \frac{\pi c t}{\sinh(\pi c t)} \to 1$. For $s > 0$, $0 \le \lambda_j - y_j = \frac{4s^2}{\lambda_j + y_j} \le \frac{2s^2}{y_j}$, so $0 \le e^{-t y_j} - e^{-t \lambda_j} \le \min\!\left(1, \frac{2s^2 t}{y_j}\right) e^{-t y_j}$. Summing over $j \ge 0$ gives
$$
0 \le \frac{\pi c t}{\sinh(\pi c t)} - W(t) \le 2\pi c t \sum_{j=0}^\infty \frac{2s^2 t}{\pi c (2j+1)} e^{-t \pi c (2j+1)} = 4s^2 t^2 \sum_{j=0}^\infty \frac{e^{-t\pi c (2j+1)}}{2j+1} = O\!\left(t^2 \log(2 + t^{-1})\right) \xrightarrow{t \to 0^+} 0.
$$
Hence $\int_0^\infty w(\tau)\, d\tau = \lim_{t \to 0^+} W(t) = 1$. $\square$

---

Now let $\theta_T$ denote the periodic heat kernel on $\mathbb{T}$ at time $T > 0$:
$$
\theta_T(x) := \frac{1}{2\pi} \sum_{n \in \mathbb{Z}} e^{-T n^2} e^{inx} = \frac{1}{2\pi}\left(1 + 2\sum_{n=1}^\infty e^{-T n^2} \cos(nx)\right),
$$
and let $\mathbf{1}_{[-x_0, x_0]}$ denote the $2\pi$-periodic indicator of $[-x_0, x_0] \subset (-\pi, \pi)$. Define the heat-smoothed boxcar kernel
$$
K_T(d) := (\theta_T * \mathbf{1}_{[-x_0, x_0]})(d) = \int_{-x_0}^{x_0} \theta_T(d - t)\, dt = \frac{x_0}{\pi} + \frac{2}{\pi} \sum_{n=1}^\infty e^{-T n^2} \frac{\sin(n x_0)}{n} \cos(nd).
\tag{5}
$$
For $\tau > 0$, set $T(\tau) := (4\tau M^2)^{-1} > 0$, so that $e^{-T(\tau) n^2} = e^{-(n/M)^2 / (4\tau)}$.

**Corollary 3 (Decomposition of the pair energy).** *For every $d \in \mathbb{T}$,*
$$
K(d) + \frac{M x_0}{\pi} = M \int_0^\infty K_{T(\tau)}(d)\, w(\tau)\, d\tau.
\tag{6}
$$
*Consequently, for every probability measure $\nu = \sum_{i=1}^k w_i \delta_{y_i}$ on $\mathbb{T}$,*
$$
\mathcal{E}(\nu) + \frac{M x_0}{\pi} = M \int_0^\infty E_{T(\tau), x_0}(\nu)\, w(\tau)\, d\tau,
\qquad
E_{T, x_0}(\nu) := \sum_{i,j=1}^k w_i w_j K_T(y_i - y_j).
\tag{7}
$$

*Proof.* By Lemma 2, $w(\tau) > 0$, $\int_0^\infty w(\tau)\, d\tau = 1$, and $W(n/M) = \int_0^\infty e^{-T(\tau) n^2} w(\tau)\, d\tau$. Moreover,
$$
\sum_{n=1}^\infty \int_0^\infty \left|e^{-T(\tau) n^2} \frac{\sin(n x_0) \cos(nd)}{n}\right| w(\tau)\, d\tau
\le \sum_{n=1}^\infty \frac{W(n/M)}{n} < \infty.
$$
Applying Fubini's theorem to (1) and using (5) yields (6). Integrating (6) against $d\nu(y)\, d\nu(y')$ (a finite sum) gives (7). $\square$

---

## 5. Self-Contained Variation-Diminishing Theorem for the Periodic Heat Kernel

For a bounded measurable function $f : \mathbb{T} \to \mathbb{R}$ that is continuous except at finitely many points, let $V_{\mathrm{cyc}}(f)$ denote the supremum over all finite cyclically ordered sequences $z_1 \prec z_2 \prec \dots \prec z_{2r} \prec z_1$ of continuity points of $f$ on $\mathbb{T}$ such that $f(z_1), \dots, f(z_{2r})$ are nonzero and strictly alternate in sign (with $V_{\mathrm{cyc}}(f) = 0$ if $f$ never changes sign on continuity points). Note that $V_{\mathrm{cyc}}(f)$ is always an even nonnegative integer. For a nonzero real-analytic function $v : \mathbb{T} \to \mathbb{R}$, let $Z(v)$ denote the number of zeros of $v$ on $\mathbb{T}$ counted with multiplicity.

**Lemma 4 (Cyclic variation-diminishing property of $\theta_T$).** *Let $T > 0$ and let $f : \mathbb{T} \to \mathbb{R}$ be bounded and piecewise continuous with finitely many discontinuities. If $v := \theta_T * f$ is not identically zero, then*
$$
Z(v) \le V_{\mathrm{cyc}}(f).
$$

*Proof.* The proof consists of three elementary steps.

**Step 1 (First-order resolvents do not increase $V_{\mathrm{cyc}}$).** Let $a > 0$, and let $u : \mathbb{T} \to \mathbb{R}$ be bounded with finitely many discontinuities. The unique periodic absolutely continuous solution $w$ of $w + a w' = u$ (almost everywhere) is
$$
w(x) = \frac{1}{a(1 - e^{-2\pi/a})} \int_0^{2\pi} e^{-s/a} u(x - s)\, ds.
$$
Suppose $w$ takes strictly alternating nonzero signs at $2r$ cyclically ordered points $z_1 \prec z_2 \prec \dots \prec z_{2r} \prec z_1$ on $\mathbb{T}$, say $(-1)^j w(z_j) > 0$. Lifting to $\mathbb{R}$ with $z_1 < z_2 < \dots < z_{2r} < z_{2r+1} = z_1 + 2\pi$, the function $H(x) := e^{x/a} w(x)$ is absolutely continuous with $H'(x) = \frac{1}{a} e^{x/a} u(x)$ a.e. and $(-1)^j H(z_j) > 0$. On each open interval $(z_j, z_{j+1})$,
$$
(-1)^{j+1} \int_{z_j}^{z_{j+1}} \frac{1}{a} e^{x/a} u(x)\, dx = (-1)^{j+1} \big(H(z_{j+1}) - H(z_j)\big) > 0.
$$
Since $u$ has only finitely many discontinuities, there exists a continuity point $\xi_j \in (z_j, z_{j+1})$ with $(-1)^{j+1} u(\xi_j) > 0$. The $2r$ continuity points $\xi_1 \prec \xi_2 \prec \dots \prec \xi_{2r} \prec \xi_1$ strictly alternate in sign for $u$, so $V_{\mathrm{cyc}}(w) \le V_{\mathrm{cyc}}(u)$. The identical argument with $e^{-x/a} w(x)$ applies to $w - a w' = u$.

Applying $(1 + a\partial_x)^{-1}$ followed by $(1 - a\partial_x)^{-1}$ produces the periodic $C^1$ solution of $w - a^2 w'' = u$, which acts as the Fourier multiplier $(1 + a^2 n^2)^{-1}$. By induction, for every $t > 0$ and every integer $L \ge 1$, the function $u_{t, L}$ with Fourier coefficients $\widehat{u_{t, L}}(n) = (1 + t n^2 / L)^{-L} \widehat{f}(n)$ is continuous on $\mathbb{T}$ and satisfies
$$
V_{\mathrm{cyc}}(u_{t, L}) \le V_{\mathrm{cyc}}(f).
\tag{8}
$$

**Step 2 (Uniform approximation of $\theta_t * f$).** Fix any $t > 0$. By Bernoulli's inequality, $(1 + t n^2 / L)^L \ge 1 + t n^2$ for all $L \ge 1$ and $n \in \mathbb{Z}$, and also $e^{t n^2} \ge 1 + t n^2$. Since $|\widehat{f}(n)| \le \|f\|_\infty$ and $\sum_{n \in \mathbb{Z}} (1 + t n^2)^{-1} < \infty$, dominated convergence yields
$$
\sup_{x \in \mathbb{T}} |u_{t, L}(x) - (\theta_t * f)(x)| \le \|f\|_\infty \sum_{n \in \mathbb{Z}} \left| \left(1 + \frac{t n^2}{L}\right)^{-L} - e^{-t n^2} \right| \xrightarrow{L \to \infty} 0.
$$
Since strict signs at finitely many points persist under uniform convergence, (8) implies
$$
V_{\mathrm{cyc}}(\theta_t * f) \le V_{\mathrm{cyc}}(f) \qquad \forall t > 0.
\tag{9}
$$

**Step 3 (Hermite zero-splitting at $t = T - \epsilon$).** Set $u(x, t) := (\theta_t * f)(x)$ for $t > 0$. Because $\sum_{n \in \mathbb{Z}} |\widehat{f}(n)| n^{2r} e^{-t n^2} < \infty$ for all $r \ge 0$ and $t > 0$, $u \in C^\infty(\mathbb{T} \times (0, \infty))$ solves the heat equation $\partial_t u = \partial_x^2 u$, and $u(\cdot, T)$ is real analytic and not identically zero. Thus $u(\cdot, T)$ has finitely many distinct zeros $z_1 < z_2 < \dots < z_p$ on $\mathbb{T}$ (after rotating so $0$ is not a zero) with multiplicities $m_1, \dots, m_p \ge 1$ and total count $Z(v) = \sum_{s=1}^p m_s$. Note that $Z(v)$ is even because $u(0, T) = u(2\pi, T) \ne 0$ and the sign flips across $z_s$ if and only if $m_s$ is odd.

Fix $s \in \{1, \dots, p\}$ and write $m = m_s$. Since $\partial_x^r u(z_s, T) = 0$ for $0 \le r < m$ and $\partial_x^m u(z_s, T) = m!\, c_s \ne 0$, the heat equation $\partial_t^j u = \partial_x^{2j} u$ implies
$$
\partial_x^r \partial_t^j u(z_s, T) = \partial_x^{r + 2j} u(z_s, T) = \begin{cases} 0 & r + 2j < m, \\ m!\, c_s & r + 2j = m. \end{cases}
$$
Applying Taylor's theorem in $(\xi, -\epsilon)$ to total order $m$ at $(z_s, T)$ with $\xi = \sqrt{2\epsilon}\, y$ and $|y| \le R_s$ (so that every term with $r + 2j \ge m + 1$, as well as the total-degree $m + 1$ remainder $O((|\xi| + \epsilon)^{m+1})$, is $O(\epsilon^{(m+1)/2})$ uniformly on $|y| \le R_s$), we obtain
$$
u(z_s + \sqrt{2\epsilon}\, y, T - \epsilon)
= (2\epsilon)^{m/2} c_s \sum_{j=0}^{\lfloor m/2 \rfloor} \frac{m!}{j!\, (m-2j)!} \left(-\frac{1}{2}\right)^j y^{m-2j} + O(\epsilon^{(m+1)/2})
= (2\epsilon)^{m/2} c_s \operatorname{He}_m(y) + O(\epsilon^{(m+1)/2}),
$$
where $\operatorname{He}_m(y) = (-1)^m e^{y^2/2} \frac{d^m}{dy^m} e^{-y^2/2}$ is the monic probabilists' Hermite polynomial of degree $m$. By applying Rolle's theorem $m$ times to $e^{-y^2/2}$, $\operatorname{He}_m$ has $m$ distinct simple real roots $r_1 < r_2 < \dots < r_m$. Choose $R_s > \max(|r_1|, |r_m|) + 1$ and points $-R_s = y_{s, 0} < r_1 < y_{s, 1} < r_2 < \dots < r_m < y_{s, m} = R_s$. Then $c_s \operatorname{He}_m(y_{s, \ell})$ strictly alternates in sign for $\ell = 0, 1, \dots, m$, with $\operatorname{sgn}(c_s \operatorname{He}_m(y_{s, m})) = \operatorname{sgn}(c_s)$ (the sign of $u(\cdot, T)$ immediately to the right of $z_s$) and $\operatorname{sgn}(c_s \operatorname{He}_m(y_{s, 0})) = (-1)^m \operatorname{sgn}(c_s)$ (the sign of $u(\cdot, T)$ immediately to the left of $z_s$).

Collect the $Z(v) = \sum_{s=1}^p m_s$ sample points $x_{s, \ell}(\epsilon) := z_s + \sqrt{2\epsilon}\, y_{s, \ell}$ for $s = 1, \dots, p$ and $\ell = 1, \dots, m_s$ (omitting $\ell = 0$ at each $z_s$). For $\epsilon \in (0, T)$ sufficiently small, the neighborhoods $[z_s - R_s \sqrt{2\epsilon}, z_s + R_s \sqrt{2\epsilon}]$ are pairwise disjoint, so the points $x_{s, \ell}(\epsilon)$ lie in cyclic order around $\mathbb{T}$, and $\operatorname{sgn}(u(x_{s, \ell}(\epsilon), T - \epsilon)) = \operatorname{sgn}(c_s \operatorname{He}_{m_s}(y_{s, \ell}))$ for all $s, \ell$. Within each $s$, the signs strictly alternate in $\ell = 1, \dots, m_s$. Across the gap from $(s, m_s)$ to $(s+1, 1)$ (indices mod $p$), $\operatorname{sgn}(c_s \operatorname{He}_{m_s}(y_{s, m_s}))$ equals the sign of $u(\cdot, T)$ on $(z_s, z_{s+1})$, which coincides with $\operatorname{sgn}(c_{s+1} \operatorname{He}_{m_{s+1}}(y_{s+1, 0}))$ and is therefore strictly opposite to $\operatorname{sgn}(c_{s+1} \operatorname{He}_{m_{s+1}}(y_{s+1, 1}))$.

Thus $u(\cdot, T - \epsilon)$ has $Z(v)$ cyclically alternating strict signs, so $Z(v) \le V_{\mathrm{cyc}}(\theta_{T - \epsilon} * f) \le V_{\mathrm{cyc}}(f)$ by (9). $\square$

---

## 6. Sharp Cyclic Sign-Change Bound for Translated Boxcar Sums

**Lemma 5 (Cyclic sign-change lemma).** *Let $k \ge 2$, let $y_1 < y_2 < \dots < y_k < y_1 + 2\pi$ be $k$ distinct points on $\mathbb{T}$, let $w_1, \dots, w_k > 0$, let $a := \min_{1 \le i \le k} (y_{i+1} - y_i)$ (with $y_{k+1} := y_1 + 2\pi$) be the smallest cyclic gap, and let $0 < x_0 < \frac{\pi}{k}$. Define*
$$
g(x) := \sum_{i=1}^k w_i \Big(\mathbf{1}_{[y_i - x_0, y_i + x_0]}(x) - \mathbf{1}_{[y_i + a - x_0, y_i + a + x_0]}(x)\Big) \qquad (x \in \mathbb{T}).
$$
*Then $V_{\mathrm{cyc}}(g) \le 2k - 2$.*

*Proof.* Set $L := 2x_0 \in \left(0, \frac{2\pi}{k}\right)$. Note that $a \le \frac{2\pi}{k} \le \pi$ and $L < \frac{2\pi}{k} \le \pi$. On $\mathbb{T}$, shifting $g$ by $-x_0$ does not change $V_{\mathrm{cyc}}$ and satisfies the exact identity
$$
\tilde{g}(x) := g(x - x_0) = B(x) - B(x - L) \quad \text{a.e.},
\qquad
B(x) := \sum_{i=1}^k w_i \mathbf{1}_{[y_i, y_i + a)}(x).
$$
Indeed, for each $i$, both $\mathbf{1}_{[y_i - x_0, y_i + x_0]}(x - x_0) - \mathbf{1}_{[y_i + a - x_0, y_i + a + x_0]}(x - x_0)$ and $\mathbf{1}_{[y_i, y_i + a)}(x) - \mathbf{1}_{[y_i, y_i + a)}(x - 2x_0)$ agree almost everywhere (both equal $\mathbf{1}_{[y_i, y_i + \min(a, 2x_0))} - \mathbf{1}_{[y_i + \max(a, 2x_0), y_i + a + 2x_0)}$ on $\mathbb{T}$, since $a + 2x_0 < \frac{4\pi}{k} \le 2\pi$).

By definition of $a$, the $k$ open arcs $I_i := (y_i, y_i + a) \subset \mathbb{T}$ are pairwise disjoint, and likewise the $k$ shifted open arcs $I_i' := (y_i + L, y_i + a + L) \subset \mathbb{T}$ are pairwise disjoint.

Suppose for contradiction that $V_{\mathrm{cyc}}(\tilde{g}) \ge 2k$. Then there exist $2k$ continuity points of $\tilde{g}$ in cyclic order around $\mathbb{T}$,
$$
p_1 \prec q_1 \prec p_2 \prec q_2 \prec \dots \prec p_k \prec q_k \prec p_1,
$$
such that $\tilde{g}(p_r) > 0$ and $\tilde{g}(q_r) < 0$ for every $r = 1, \dots, k$.

Since $\tilde{g}(p_r) = B(p_r) - B(p_r - L) > 0$ and $B \ge 0$, we have $B(p_r) > 0$; because $p_r$ is a continuity point, $p_r \in I_{i_r}$ for a unique index $i_r \in \{1, \dots, k\}$. Similarly, $\tilde{g}(q_r) < 0$ implies $B(q_r - L) > 0$, so $q_r \in I'_{j_r}$ for a unique $j_r \in \{1, \dots, k\}$.

**Claim:** *The indices $i_1, \dots, i_k$ are pairwise distinct, and the indices $j_1, \dots, j_k$ are pairwise distinct.*

*Proof of Claim.* Suppose two points among $p_1, \dots, p_k$ lie in the same arc $I_i$. Because $I_i$ has length $a \le \pi < 2\pi$, the points $\{p_1, \dots, p_k\} \cap I_i$ are linearly ordered inside $I_i$. Taking two consecutive ones in that linear order gives an index $r$ such that the counterclockwise arc from $p_r$ to $p_{r+1}$ (mod $k$) lies entirely inside $I_i$ and therefore contains $q_r$ inside $I_i$. On this arc, $B(p_r) = B(q_r) = B(p_{r+1}) = w_i$. Since $\tilde{g}(q_r) = w_i - B(q_r - L) < 0$, the point $q_r - L$ lies in some arc $I_j$ with $w_j > w_i$. However, the counterclockwise arc from $p_r - L$ to $p_{r+1} - L$ has length strictly less than $a = |I_j|$ and contains $q_r - L \in I_j$. Consequently $I_j$ must contain either $p_r - L$ or $p_{r+1} - L$, forcing either $B(p_r - L) = w_j > w_i$ (contradicting $\tilde{g}(p_r) > 0$) or $B(p_{r+1} - L) = w_j > w_i$ (contradicting $\tilde{g}(p_{r+1}) > 0$). Thus $i_1, \dots, i_k$ are all distinct. The symmetric argument on $I'_j$ (comparing $q_r, p_{r+1}, q_{r+1}$ inside a single $I'_j$) proves that $j_1, \dots, j_k$ are all distinct. $\square$

Relabeling cyclically, we may assume $p_r \in I_r$ for every $r = 1, \dots, k$. Now lift to the covering line $\mathbb{R}$: extend $y_{r + k} := y_r + 2\pi$ and $w_{r + k} := w_r$ for all $r \in \mathbb{Z}$, set $I_r = (y_r, y_r + a)$ and $I'_r = (y_r + L, y_r + a + L)$ on $\mathbb{R}$, and let $p_r = y_r + u_r \in I_r$ ($u_r \in (0, a)$) for $r = 1, \dots, k$, extended by $p_{r + k} := p_r + 2\pi$. Then $p_1 < p_2 < \dots < p_k < p_{k+1} = p_1 + 2\pi$. For each $r = 1, \dots, k$, let $q_r$ be the unique lift of $q_r \in \mathbb{T}$ in the open interval $(p_r, p_{r+1})$, and extend by $q_{r + k} := q_r + 2\pi$. Then for all $r \in \mathbb{Z}$,
$$
p_r < q_r < p_{r+1}.
$$
Each $q_r$ lies in $I'_{m_r} = (y_{m_r} + L, y_{m_r} + a + L)$ for a unique integer $m_r \in \mathbb{Z}$. Since $q_1 < q_2 < \dots < q_k < q_1 + 2\pi$ and the open intervals $I'_m$ are pairwise disjoint and ordered on $\mathbb{R}$, we have $m_1 \le m_2 \le \dots \le m_k \le m_1 + k$. By the Claim, $m_1, \dots, m_k$ are pairwise incongruent modulo $k$, which forces $m_r = r + s$ for a single integer $s \in \mathbb{Z}$ and all $r \in \mathbb{Z}$. Write $q_r = y_{r + s} + L + v_r$ with $v_r \in (0, a)$ and $v_{r+k} = v_r$.

We eliminate every possible value of $s \in \mathbb{Z}$:

- **Case $s \ge 2$:** Summing $q_r < p_{r+1}$ over $r = 1, \dots, k$ and using $\sum_{r=1}^k (y_{r+s} - y_{r+1}) = 2\pi(s - 1)$ gives
  $$
  2\pi(s - 1) + k L < \sum_{r=1}^k (u_{r+1} - v_r) = \sum_{r=1}^k (u_r - v_r) < k a \le 2\pi.
  $$
  Since $s \ge 2$ and $k L > 0$, the left-hand side exceeds $2\pi$, a contradiction.

- **Case $s = 1$:** For any $r$, $y_{r+1} + L < y_{r+1} + L + v_r = q_r < p_{r+1} = y_{r+1} + u_{r+1} < y_{r+1} + a$, so $q_r \in I_{r+1} \cap I'_{r+1}$. Hence $\tilde{g}(q_r) = w_{r+1} - w_{r+1} = 0$, contradicting $\tilde{g}(q_r) < 0$.

- **Case $s = 0$:** By definition of $a$, there exists $i_0 \in \{1, \dots, k\}$ such that $y_{i_0 + 1} = y_{i_0} + a$. Then $I_{i_0}$ and $I_{i_0 + 1}$ share the endpoint $y_{i_0 + 1}$, so $(y_{i_0}, y_{i_0} + 2a) = I_{i_0} \cup \{y_{i_0+1}\} \cup I_{i_0 + 1}$. Since $p_{i_0} < q_{i_0} < p_{i_0 + 1}$ with $p_{i_0} \in I_{i_0}$ and $p_{i_0 + 1} \in I_{i_0 + 1}$, the continuity point $q_{i_0}$ lies in $I_{i_0} \cup I_{i_0 + 1}$. Because $q_{i_0} \in I'_{i_0}$ and $\tilde{g}(q_{i_0}) < 0$, we cannot have $q_{i_0} \in I_{i_0}$ (which gives $\tilde{g} = w_{i_0} - w_{i_0} = 0$); therefore $q_{i_0} \in I_{i_0 + 1}$ and $w_{i_0 + 1} < w_{i_0}$.

  Similarly, $I'_{i_0}$ and $I'_{i_0 + 1}$ share the endpoint $y_{i_0 + 1} + L$. Since $q_{i_0} < p_{i_0 + 1} < q_{i_0 + 1}$ with $q_{i_0} \in I'_{i_0}$ and $q_{i_0 + 1} \in I'_{i_0 + 1}$, the continuity point $p_{i_0 + 1}$ lies in $I'_{i_0} \cup I'_{i_0 + 1}$. Because $p_{i_0 + 1} \in I_{i_0 + 1}$ and $\tilde{g}(p_{i_0 + 1}) > 0$, we cannot have $p_{i_0 + 1} \in I'_{i_0 + 1}$ (which gives $\tilde{g} = 0$); therefore $p_{i_0 + 1} \in I'_{i_0}$ and $w_{i_0 + 1} > w_{i_0}$. This contradicts $w_{i_0 + 1} < w_{i_0}$.

- **Case $s = -1$:** Since $\sum_{r=1}^k (y_r - y_{r-1}) = 2\pi$ and $L < \frac{2\pi}{k}$, there exists $r_0 \in \{1, \dots, k\}$ such that $y_{r_0} - y_{r_0 - 1} \ge \frac{2\pi}{k} > L$. Then
  $$
  y_{r_0 - 1} + L < y_{r_0} < p_{r_0} < q_{r_0} < y_{r_0 - 1} + L + a < y_{r_0} + a.
  $$
  Hence both $p_{r_0}$ and $q_{r_0}$ belong to $I_{r_0} \cap I'_{r_0 - 1}$, so $\tilde{g}(p_{r_0}) = w_{r_0} - w_{r_0 - 1} = \tilde{g}(q_{r_0})$, contradicting $\tilde{g}(p_{r_0}) > 0 > \tilde{g}(q_{r_0})$.

- **Case $s \le -2$:** Summing $p_r < q_r$ over $r = 1, \dots, k$ and using $\sum_{r=1}^k (y_r - y_{r+s}) = 2\pi(-s)$ gives
  $$
  2\pi(-s) < k L + \sum_{r=1}^k (v_r - u_r) < k L + k a < 2\pi + 2\pi = 4\pi.
  $$
  Since $-s \ge 2$, the left-hand side is at least $4\pi$, a contradiction.

Every case leads to a contradiction. Hence $V_{\mathrm{cyc}}(g) = V_{\mathrm{cyc}}(\tilde{g}) \le 2k - 2$. $\square$

---

## 7. Optimality for Each Heat-Boxcar Energy and Proof of Theorem 1

**Proposition 6 (Optimality of the uniform comb for $E_{T, x_0}$).** *Let $M \ge 2$, $T > 0$, and $0 < x_0 < \frac{\pi}{M}$. Among all probability measures $\nu$ supported on at most $M$ points of $\mathbb{T}$, the energy*
$$
E_{T, x_0}(\nu) = \iint_{\mathbb{T} \times \mathbb{T}} K_T(y - y')\, d\nu(y)\, d\nu(y')
$$
*is minimized uniquely (up to rotation) by the uniform $M$-point comb $\nu_{\mathrm{unif}, M}$.*

*Proof.* Parametrizing $\le M$-atomic probability measures by the compact set $\mathbb{T}^M \times \Delta_{M-1}$ and noting that $K_T$ is continuous, a global minimizer $\nu_*$ exists. Merge coincident atoms and discard zero weights so that $\nu_* = \sum_{i=1}^k w_i \delta_{y_i}$ with $1 \le k \le M$, $w_i > 0$, $\sum_{i=1}^k w_i = 1$, and $y_1 < y_2 < \dots < y_k < y_1 + 2\pi$ distinct on $\mathbb{T}$.

Define the potential
$$
U(x) := (K_T * \nu_*)(x) = \sum_{i=1}^k w_i K_T(x - y_i) = (\theta_T * f)(x),
\qquad
f(x) := \sum_{i=1}^k w_i \mathbf{1}_{[y_i - x_0, y_i + x_0]}(x).
$$

**Step 1 (Nonconstancy of $U$).** For every integer $n \in \{1, \dots, k\}$, we have $0 < n x_0 < \frac{k\pi}{M} \le \pi$, so $\sin(n x_0) > 0$. If $U$ were constant, its Fourier coefficients $\widehat{U}(n) = e^{-T n^2} \frac{\sin(n x_0)}{\pi n} \widehat{\nu_*}(n)$ would vanish for all $n \ge 1$, forcing $\widehat{\nu_*}(n) = \int e^{-iny}\, d\nu_*(y) = 0$ for all $1 \le |n| \le k$. However, letting $P(z) = \prod_{i=1}^k (z - e^{i y_i}) = \sum_{m=0}^k a_m z^m$ (monic, so $a_k = 1$),
$$
0 = \int_{\mathbb{T}} |P(e^{iy})|^2\, d\nu_*(y) = \sum_{m=0}^k |a_m|^2 + 2\operatorname{Re} \sum_{0 \le \ell < m \le k} a_m \overline{a_\ell}\, \widehat{\nu_*}(\ell - m) = \sum_{m=0}^k |a_m|^2 \ge 1,
$$
a contradiction. Hence $U$ is nonconstant.

**Step 2 (First-order optimality and exact zero count).** Since $w_1, \dots, w_k > 0$ lie in the interior of the simplex and $K_T$ is even and smooth, stationarity of $E_{T, x_0}(\nu) = \sum_{i,j} w_i w_j K_T(y_i - y_j)$ with respect to the weights $w_i$ (subject to $\sum w_i = 1$) and positions $y_i$ gives a constant $\lambda = E_{T, x_0}(\nu_*)$ such that
$$
U(y_i) = \lambda \qquad \text{and} \qquad U'(y_i) = 0 \qquad (i = 1, \dots, k).
$$
Thus the nonzero real-analytic function $U - \lambda = \theta_T * (f - \lambda)$ has a zero of multiplicity at least $2$ at each of the $k$ distinct points $y_1, \dots, y_k$, giving $Z(U - \lambda) \ge 2k$. On the other hand, $f - \lambda$ is piecewise constant with at most $2k$ jumps (at $y_i \pm x_0$), so it takes constant values on at most $2k$ cyclic arcs and therefore satisfies $V_{\mathrm{cyc}}(f - \lambda) \le 2k$. By Lemma 4,
$$
2k \le Z(U - \lambda) \le V_{\mathrm{cyc}}(f - \lambda) \le 2k.
$$
Consequently $Z(U - \lambda) = 2k$: every $y_i$ is an exact double zero of $U - \lambda$, and $U - \lambda$ has no other zeros on $\mathbb{T}$. In particular, $U - \lambda$ has constant sign on $\mathbb{T} \setminus S$, where $S := \{y_1, \dots, y_k\}$.

**Step 3 (Equal spacing and equal weights).** If $k = 1$, $\nu_*$ is already a uniform $1$-point comb. Assume $k \ge 2$, and let $a := \min_{1 \le i \le k} (y_{i+1} - y_i)$ be the smallest cyclic gap of $S$. Consider the translated difference
$$
D(x) := U(x) - U(x - a) = (\theta_T * g)(x),
$$
where $g(x) = f(x) - f(x - a)$ is the step function of Lemma 5.

Suppose for contradiction that $D \not\equiv 0$. Replacing $U$ by $-U$ if $U \ge \lambda$, assume $U(x) \le \lambda$ for all $x \in \mathbb{T}$ with equality precisely on $S$; then $U(x - a) \le \lambda$ with equality precisely on $S + a$. Because $a$ is the smallest cyclic gap of $S$, the points of $S$ and $S + a$ alternate in cyclic order around $\mathbb{T}$ (allowing ties where $y_i + a = y_{i+1}$). Let $t = |S \cap (S + a)| \ge 1$ be the number of ties and $r = k - t$ be the number of untied points in $S$:
- At every tie $y \in S \cap (S + a)$, $D(y) = \lambda - \lambda = 0$ and $D'(y) = 0 - 0 = 0$, contributing multiplicity at least $2$.
- At every untied $y \in S \setminus (S + a)$, $D(y) = \lambda - U(y - a) > 0$.
- At every untied $y' \in (S + a) \setminus S$, $D(y') = U(y') - \lambda < 0$.

If $r = 0$, the $k$ ties alone give $Z(D) \ge 2k$. If $r \ge 1$, the $2r$ untied points strictly alternate in sign, partitioning $\mathbb{T}$ into $2r$ open arcs $A_1, \dots, A_{2r}$ across each of which $D$ changes sign. If arc $A_m$ contains $s_m$ ties, the sum of multiplicities of all zeros of $D$ in $A_m$ is both odd (by opposite endpoint signs) and at least $2 s_m$ (from the ties), hence at least $2 s_m + 1$. Summing over $m = 1, \dots, 2r$ gives
$$
Z(D) \ge \sum_{m=1}^{2r} (2 s_m + 1) = 2t + 2r = 2k.
$$
However, since $0 < x_0 < \frac{\pi}{M} \le \frac{\pi}{k}$, Lemmas 4 and 5 give $Z(D) \le V_{\mathrm{cyc}}(g) \le 2k - 2$, a contradiction.

Therefore $D \equiv 0$, i.e., $U(x) = U(x - a)$ for all $x \in \mathbb{T}$. Since $S = \{x \in \mathbb{T} : U(x) = \lambda\}$, this implies $S + a = S$. Stepping forward by $a$ from any $y_i \in S$ reaches the next point $y_{i+1}$ by minimality of $a$, so all gaps equal $a = \frac{2\pi}{k}$ and $y_j = y_1 + \frac{2\pi(j-1)}{k}$. Moreover, for every $n \in \{1, \dots, k - 1\}$, we have $0 < n x_0 < \pi$ (so $\sin(n x_0) > 0$) and $1 - e^{-ina} = 1 - e^{-2\pi i n / k} \ne 0$. Since $\widehat{D}(n) = (1 - e^{-ina}) e^{-T n^2} \frac{\sin(n x_0)}{\pi n} \widehat{\nu_*}(n) = 0$, we get $\widehat{\nu_*}(n) = 0$ for all $n = 1, \dots, k - 1$. The discrete Fourier transform of $(w_1, \dots, w_k)$ vanishes at all nonzero frequencies, so $w_1 = \dots = w_k = \frac{1}{k}$. Thus $\nu_*$ is a rotation of $\nu_{\mathrm{unif}, k}$.

**Step 4 (Full budget $k = M$).** Rotate $\nu_*$ so that $\nu_* = \nu_{\mathrm{unif}, k}$ with $y_j = \frac{2\pi(j-1)}{k}$. Then $f(x) = \frac{1}{k} \sum_{j=0}^{k-1} \mathbf{1}_{[\frac{2\pi j}{k} - x_0, \frac{2\pi j}{k} + x_0]}(x)$ is $\frac{2\pi}{k}$-periodic, even, and (since $x_0 < \frac{\pi}{M} \le \frac{\pi}{k}$) nonincreasing on $[0, \pi/k]$: it equals $\frac{1}{k}$ on $[0, x_0)$ and $0$ on $(x_0, \pi/k]$.

We verify that $U = \theta_T * f$ is nonincreasing on $[0, \pi/k]$. Let $f_\delta \in C^\infty(\mathbb{T})$ be $\frac{2\pi}{k}$-periodic, even, and satisfy $f_\delta' \le 0$ on $[0, \pi/k]$ with $f_\delta \to f$ in $L^1(\mathbb{T})$ as $\delta \to 0^+$ (for instance, replacing the jump at $x_0$ by a smooth monotone transition on $[x_0 - \delta, x_0 + \delta]$). For any $a > 0$, the unique periodic solution $v \in C^\infty(\mathbb{T})$ of $v - a^2 v'' = f_\delta$ is also $\frac{2\pi}{k}$-periodic and even (so $v'(0) = v'(\pi/k) = 0$), and its derivative satisfies $v' - a^2 (v')'' = f_\delta' \le 0$ on $[0, \pi/k]$. At any interior maximum $x_* \in (0, \pi/k)$ of $v'$, we have $(v')''(x_*) \le 0$ and hence $v'(x_*) \le f_\delta'(x_*) \le 0$; thus $v' \le 0$ on $[0, \pi/k]$. Iterating $L$ times with $a^2 = T/L$ and letting $L \to \infty$ (uniformly, as in Lemma 4 Step 2) and then $\delta \to 0^+$ shows that $U = \theta_T * f$ is nonincreasing on $[0, \pi/k]$.

Since $U$ is nonconstant (Step 1), even, and $\frac{2\pi}{k}$-periodic, we must have $U(\pi/k) < U(0) = \lambda$. Now suppose $k < M$. Then for $\epsilon \in (0, 1)$, the $(k+1)$-atomic probability measure $\nu_\epsilon := (1 - \epsilon) \nu_* + \epsilon \delta_{\pi/k}$ is admissible (supported on $k + 1 \le M$ points) and satisfies
$$
E_{T, x_0}(\nu_\epsilon) = (1 - \epsilon)^2 E_{T, x_0}(\nu_*) + 2\epsilon(1 - \epsilon) U(\pi/k) + \epsilon^2 K_T(0) = \lambda + 2\epsilon\big(U(\pi/k) - \lambda\big) + O(\epsilon^2) < \lambda
$$
for sufficiently small $\epsilon > 0$, contradicting global minimality of $\nu_*$. Therefore $k = M$, and $\nu_*$ is a rotation of $\nu_{\mathrm{unif}, M}$. $\square$

---

*Proof of Theorem 1.* For $M = 1$, $\max_{x \in \mathbb{T}} V_{1,\nu}(x) = R(c, s)$ trivially. For $M \ge 2$, fix $x_0 = x_1 / M \in (0, \pi/M)$ from Lemma 1. By Section 3, Corollary 3, Lemma 2, and Proposition 6, for every probability measure $\nu$ supported on at most $M$ points of $\mathbb{T}$,
$$
\max_{x \in \mathbb{T}} V_{M,\nu}(x) \ge \mathcal{E}(\nu) = -\frac{M x_0}{\pi} + M \int_0^\infty E_{T(\tau), x_0}(\nu)\, w(\tau)\, d\tau
\ge -\frac{M x_0}{\pi} + M \int_0^\infty E_{T(\tau), x_0}(\nu_{\mathrm{unif}, M})\, w(\tau)\, d\tau
= \mathcal{E}(\nu_{\mathrm{unif}, M}) = R(c, s).
$$
If equality $\max_{x \in \mathbb{T}} V_{M,\nu}(x) = R(c, s)$ holds, then the integral inequality above must be an equality. Because $w(\tau) > 0$ for all $\tau > 0$ and $\tau \mapsto E_{T(\tau), x_0}(\nu) - E_{T(\tau), x_0}(\nu_{\mathrm{unif}, M})$ is continuous and nonnegative on $(0, \infty)$, it must vanish identically for every $\tau > 0$. By the uniqueness part of Proposition 6, $\nu$ is a rotation of $\nu_{\mathrm{unif}, M}$. Conversely, any rotation of $\nu_{\mathrm{unif}, M}$ attains $\max_{x \in \mathbb{T}} V_{M,\nu}(x) = R(c, s)$. $\square$

---

## 8. Remarks

1. **Uniformity across $s = 0$ and $s > 0$.** Theorem 1 and its proof apply identically for all $c > 0$ and $s \ge 0$, recovering the ballistic ($s = 0$) result of `proof.md` Sections 10–13 as the boundary case $s = 0$ without requiring separate zero-count factorization of $\pi c t / \sinh(\pi c t)$.
2. **Sharpness of $x_0 < \pi/M$.** The condition $x_0 = x_1 / M \in (0, \pi/M)$ is structurally sharp: when $x_0 > \pi/k$, the step function $g$ in Lemma 5 can attain $V_{\mathrm{cyc}}(g) = 2k$ (verified numerically in `verify.py`), breaking the contradiction.
3. **Why the proposers' sign-change obstruction does not block the proof.** Although the full Josephson smoothing kernel $P_M$ is not variation-diminishing on signed inputs when $s > 0$, it is a strictly positive mixture of Gaussian heat kernels $\theta_{T(\tau)}$, each of which *is* variation-diminishing. The pair-energy relaxation $\max_x V_{M,\nu}(x) \ge \mathcal{E}(\nu)$ freezes the test shift $x_0 = x_1/M$ independently of $\tau$, allowing the minimization over $\nu$ to be performed *inside* the Gaussian-mixture integral.
