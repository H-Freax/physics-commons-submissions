# Sharp Upper and Continuum Lower Bounds on the First Symmetry-Loss Radius in Seven-Exposure MINFLUX (PC-90382)

## 1. Main Result

For the seven-exposure MINFLUX pupil optimization problem **PC-90382** (OpenRSI Physics Commons issue #3403), let $A(a) = \sup_P J(P, a)$ be the supremum of the worst-direction per-photon Fisher score over all measurable dark phase-only pupils $|P(k)| = 1$ a.e. on the unit disk $D$ with $g(0) = \int_D P\,d\lambda = 0$, and let $B(a)$ be the corresponding supremum restricted to the union of the six $C_6$-covariant sectors $P(Rk) = \omega^m P(k)$ a.e. ($\omega = e^{i\pi/3}$, $m \in \{0,1,2,3,4,5\}$). We establish the following rigorous partial resolution and structural characterization of the first loss radius $a_* = \inf\{a > 0 : A(a) > B(a)\}$:

**Theorem 1 (Certified Enclosure).** *The first symmetry-loss radius satisfies*
$$
0.59 \;\le\; a_* \;<\; 1.4617 .
$$
*Specifically:*
1. *(Continuum lower bound.) For every $a \in (0, 0.59]$, $A(a) = B(a)$ and every maximizing pupil belongs almost everywhere to sector $1$ or sector $5$.*
2. *(Tight upper bounds.) At $a = 1.462$ and $a = 1.4617$, strict symmetry breaking holds:*
   $$
   \begin{array}{c|cc|c}
   a & B(a) \text{ certified below} & A(a) \text{ certified above} & \text{certified gap } A(a)-B(a) \\ \hline
   1.462  & 0.0629060000 & 0.0629348060 & \ge 2.8806 \times 10^{-5} \\
   1.4617 & 0.0629380000 & 0.0629416819 & \ge 3.6850 \times 10^{-6}
   \end{array}
   $$

This improves the previously known certified bounds $0.002 \le a_* < 1.6$ from issue #3403 on both sides: the rigorous continuum lower bound is raised by a factor of $295\times$ (from $0.002$ to $0.59$), and the upper bound is tightened from $1.6$ to $1.4617$.

**Structural Finding (First-Order Topological Transition).** Our high-resolution numerical and exact infinite-dimensional second-variation analysis reveals why the threshold cannot be located by smooth single-charge phase perturbations or local bifurcation alone:
- The optimal sector-$1$ pupil $P_a^*$ remains **strictly locally stable** in $L^\infty(D)$ across all $C_6$ perturbation channels up to a spinodal bifurcation at $a_{\mathrm{bif}} \approx 1.47065$ (purely in the $m \equiv 3 \pmod 6$ threefold channel).
- Strictly **before** this spinodal, at $a_* \approx 1.461569$, a disconnected $C_3$-covariant branch (mixing sectors $1$ and $4$, harmonics $\equiv 1 \pmod 3$) overtakes $B(a) = B_1(a)$ in a **subcritical (first-order) topological phase transition**. The winning pupil nucleates **three isolated phase vortices** inside $D$ at radius $r_* \approx 0.927$ and angles $\theta \in \{\pi/3, \pi, 5\pi/3\}$, switching the azimuthal winding number from $+1$ on $r < r_*$ to $-2$ on $r > r_*$.
- Our certified upper bound $U = 1.4617$ lies within $0.00013$ of the numerical crossing $a_* \approx 1.461569$. What remains open for a full solution of width $\le 0.01$ is proving $A(a) = B(a)$ on the intermediate window $(0.59, 1.452]$; we show numerically that the canonical single-weight Hilbert relaxation $\mathcal{B}_{w_a}$ remains exact up to $a \approx 1.275$, beyond which the pointwise $L^\infty$ constraint $|P| \le 1$ (which suppresses simultaneous $e^{i\theta}$ and $e^{-2i\theta}$ amplitudes via the pointwise quartic bound $|c_1|^4 + 4|c_1|^2|c_{-2}|^2 + |c_{-2}|^4 \le 1$) is essential.

---

## 2. Exact Notation and Normalized Matrix

Following issue #3403 and the companion proof in [DelicateNorman/minflux-scan-symmetry](https://github.com/DelicateNorman/minflux-scan-symmetry/blob/13de353f47a85097b2095b502a3232df3e69f658/proof.md) (commit `13de353`), let $b = 1/4$, $u_j = (\cos(j\pi/3), \sin(j\pi/3))$ ($0 \le j < 6$), and $s = a^2/(9b) = 4a^2/9$. For any dark pupil ($g(0) = 0$) define
$$
X_j(P) = \frac{-3i}{a}\int_D P(k)\big(e^{ia k\cdot u_j} - 1\big)\,d\lambda, \qquad
Y_j(P) = 3\int_D k P(k) e^{ia k\cdot u_j}\,d\lambda, \qquad
v_j(P) = \operatorname{Re}\big(\overline{X_j} Y_j\big).
$$
With $U = 7 + s\sum_{j=0}^5 |X_j|^2$, the normalized Fisher matrix is
$$
T_a(P) = \frac{567}{192 a^2} I(P, a)
= \frac{7}{3}\left[\frac{1}{U}\sum_{j=0}^5 \frac{v_j v_j^t}{1 + s|X_j|^2} - \frac{(\sum_{j=0}^5 v_j)(\sum_{j=0}^5 v_j)^t}{U^2}\right].
$$
Write $f_a(P) = \frac{1}{2}\operatorname{tr} T_a(P)$ and $D_a(P) = \|T_a(P) - f_a(P) I_2\|_{\mathrm{op}}$, so that the normalized score is $J_{\mathrm{norm}}(P, a) = \lambda_{\min}(T_a(P)) = f_a(P) - D_a(P)$. By weak-$*$ compactness and Krein-Milman purification (issue #3403, §3), both $A(a)$ and $B(a)$ are attained by dark phase-only pupils $|P(k)| = 1$ a.e.

---

## 3. Proof of the Continuum Lower Bound $a_* \ge 0.59$

### 3.1. Canonical Optimal Weight $w_a$ and Weighted Hilbert Space $\mathcal{B}_{w_a}$

In sector $1$ ($P(Rk) = \omega P(k)$), $g(0) = 0$ holds automatically and $T_a(P)$ is isotropic. By the Jacobi-Anger expansion $e^{ia r\cos\theta} = \sum_{n\in\mathbb{Z}} i^n J_n(ar) e^{in\theta}$, the $C_6$-projected normalized field and $x$-derivative kernels are
$$
\tilde F_{1,0}(a; r,\theta) = \sum_{k\in\mathbb{Z}} i^{6k} \frac{3 J_{6k-1}(ar)}{a} e^{i(6k-1)\theta}, \qquad
\tilde F_{1,1}(a; r,\theta) = \sum_{k\in\mathbb{Z}} i^{6k}\, 3r J'_{6k-1}(ar) e^{i(6k-1)\theta}.
$$
Both series are smooth at $a = 0$: the $k = 0$ ($n = -1$) terms are $-3r\frac{J_1(ar)}{ar}e^{-i\theta}$ and $-3r J'_1(ar)e^{-i\theta}$, while the $k \ne 0$ tails satisfy $|3 J_{6k-1}(ar)/a| \le O(a^4 r^5)$ and $|3r J'_{6k-1}(ar)| \le O(a^4 r^5)$.

For any scalar multiplier $\tilde\lambda \in \mathbb{R}$, set $\tilde\Psi_{\tilde\lambda}(a; k) = \tilde F_{1,1}(a; k) + \tilde\lambda \tilde F_{1,0}(a; k)$ and $P_{\tilde\lambda} = \overline{\tilde\Psi_{\tilde\lambda}} / |\tilde\Psi_{\tilde\lambda}|$ (whenever $\tilde\Psi_{\tilde\lambda} \ne 0$ for $r > 0$). By reflection symmetry $P_{\tilde\lambda}(r, -\theta) = \overline{P_{\tilde\lambda}(r, \theta)}$, $X_0(P_{\tilde\lambda}) > 0$ and $Y_{0,x}(P_{\tilde\lambda}) > 0$ are real while $Y_{0,y}(P_{\tilde\lambda})$ is purely imaginary. The first-order stationarity equation in sector $1$ is the 1D scalar fixed-point equation
$$
\tilde\lambda = \Phi_a(\tilde\lambda) := \frac{\big(7 - 6 s^2 X(P_{\tilde\lambda})^4\big)\, Y_x(P_{\tilde\lambda})}{X(P_{\tilde\lambda})\big(1 + s X(P_{\tilde\lambda})^2\big)\big(7 + 6 s X(P_{\tilde\lambda})^2\big)},
$$
which approaches $\Phi_0(\tilde\lambda) = 1$ smoothly as $a \to 0$. On every closed subinterval $\mathbf{a} = [a_k, a_{k+1}] \subset [0, 0.59]$, Arb interval arithmetic verifies $\Phi_{\mathbf{a}}([\tilde\lambda_-, \tilde\lambda_+]) \subset (\tilde\lambda_-, \tilde\lambda_+)$ and $\psi_0(r)/r > 0$, proving via the Intermediate Value Theorem that for every $a \in [a_k, a_{k+1}]$ there exists a dark sector-$1$ phase-only solution $P_a^*$ with $\tilde\lambda(a) \in (\tilde\lambda_-, \tilde\lambda_+)$.

Define the normalized $C_6$-invariant probability weight
$$
w_a(k) := \frac{|\tilde\Psi_{\tilde\lambda(a)}(a; k)|}{Z_a}, \qquad Z_a := \int_D |\tilde\Psi_{\tilde\lambda(a)}(a; k)|\,d\lambda(k), \qquad d\mu_a := w_a\,d\lambda.
$$
Every phase-only pupil $|P(k)| = 1$ a.e. lies **exactly on the unit sphere** of $L^2(\mu_a)$: $\|P\|_{L^2(\mu_a)}^2 = 1$. Moreover, because $w_a$ is $C_6$-invariant and reflection-symmetric ($w_a(r, -\theta) = w_a(r, \theta)$):
1. The six $C_6$ sectors $P = \sum_{m=0}^5 P_m$ are **mutually orthogonal** in $L^2(\mu_a)$.
2. In $L^2(\mu_a)$, $P_a^*$ lies in the span of the Riesz representers of $X_0$ and $Y_{0,x}$ in sector $1$ and satisfies the exact stationarity condition $\phi'(t^*) = 0$ on the 1D weighted Gram curve
   $$
   \phi(t) = \frac{7 D \cos^2 t\, (A_0 \cos t + B_0 \sin t)^2}{(1 + s D \cos^2 t)(7 + 6 s D \cos^2 t)}.
   $$
   Because $w_a$ is reflection-symmetric, $\operatorname{Re} K_{12}^\perp = 0$, so by Bessel's inequality $(\operatorname{Re} Y_x^\perp)^2/B_0^2 + (\operatorname{Re} Y_y^\perp)^2/T_0^2 \le \sin^2 t$. For $a \in (0, 0.59]$, $T_0 = O(a^4) \ll B_0 = O(a^2)$ (since $K_{Y_y, X} = K_{XX}$ identically on the $n = -1$ harmonic, leaving only $|n| \ge 5$ in $T_0$). On every interval $[a_k, a_{k+1}] \subset [0, 0.59]$, `verify.py` certifies $\phi''(t) < 0$ on $[0, 0.20]$ (which contains $t^*$) and $\phi(t) < T_1(a)$ on $[0.20, \pi/2]$. This proves that $P_a^*$ is the **exact global maximizer** of $T_a$ over the entire weighted Hilbert ball $\mathcal{B}_{w_a} \cap \text{sector } 1$, with value $T_1(a) = \frac{567}{192a^2} B_1(a)$ and **zero relaxation gap**.

In particular, for any $Q \in \mathcal{B}_{w_a} \cap \text{sector } 1$ with $\|Q\|_{L^2(\mu_a)}^2 = E_1 = 1 - v$, rescaling $\tilde Q = Q/\sqrt{E_1} \in \mathcal{B}_{w_a} \cap \text{sector } 1$ yields the exact scaling deficit
$$
T_a(Q) \;\le\; \frac{E_1^2 (1 + x_{\max})(7 + 6 x_{\max})}{(1 + E_1 x_{\max})(7 + 6 E_1 x_{\max})} T_1(a) \;\le\; T_1(a) - c_{\mathrm{scale}}(a)\, v,
$$
where $x_{\max} = s \|K_X^{(1)}\|_{L^2(\mu_a)}^2$.

### 3.2. Exact Odd/Even Pair Matrix Identity

Decompose any dark phase-only pupil $|P| = 1$ into its odd and even parts under $180^\circ$ rotation $R^3 k = -k$:
$$
P = P_{\mathrm{odd}} + P_{\mathrm{even}}, \qquad
P_{\mathrm{odd}} = P_1 + P_3 + P_5, \qquad
P_{\mathrm{even}} = P_0 + P_2 + P_4.
$$
Define $A_j = X_j(P_{\mathrm{odd}})$, $B_j = X_j(P_{\mathrm{even}})$, $C_j = Y_j(P_{\mathrm{odd}})$, $D_j = Y_j(P_{\mathrm{even}})$. By parity under $u_{j+3} = -u_j$:
$$
A_{j+3} = -A_j,\quad B_{j+3} = +B_j,\quad C_{j+3} = +C_j,\quad D_{j+3} = -D_j.
$$
Consequently, $X_j = A_j + B_j$, $X_{j+3} = -A_j + B_j$, and $v_j = v_j^{\mathrm{odd}} + v_j^{\mathrm{even}}$, $v_{j+3} = -v_j^{\mathrm{odd}} + v_j^{\mathrm{even}}$, where
$$
v_j^{\mathrm{odd}} = \operatorname{Re}(\bar A_j C_j + \bar B_j D_j), \qquad
v_j^{\mathrm{even}} = \operatorname{Re}(\bar A_j D_j + \bar B_j C_j).
$$
Let $m_j^{(0)} = 1 + s(|A_j|^2 + |B_j|^2)$ and $\delta_j = 2s\operatorname{Re}(\bar A_j B_j)$, so $1 + s|X_j|^2 = m_j^{(0)} + \delta_j$ and $1 + s|X_{j+3}|^2 = m_j^{(0)} - \delta_j$, and $U = 7 + s\sum_{j=0}^5(|A_j|^2 + |B_j|^2)$.

**Lemma 1 (Exact Odd/Even Pair Matrix Identity).** *For every $j \in \{0, 1, 2\}$ and $w_j := v_j^{\mathrm{even}} - (\delta_j / m_j^{(0)}) v_j^{\mathrm{odd}}$,*
$$
\frac{v_j v_j^t}{m_j^{(0)} + \delta_j} + \frac{v_{j+3} v_{j+3}^t}{m_j^{(0)} - \delta_j}
\;=\; \frac{2}{m_j^{(0)}} v_j^{\mathrm{odd}} (v_j^{\mathrm{odd}})^t
\;+\; \left(\frac{1}{m_j^{(0)} + \delta_j} + \frac{1}{m_j^{(0)} - \delta_j}\right) w_j w_j^t.
$$
*Proof.* Expanding the right-hand side with $\frac{1}{m+\delta} + \frac{1}{m-\delta} = \frac{2m}{m^2 - \delta^2}$ gives
$$
\frac{2}{m} x x^t + \frac{2m}{m^2-\delta^2}\!\left(y - \frac{\delta}{m}x\right)\!\left(y - \frac{\delta}{m}x\right)^t
= \frac{2m(x x^t + y y^t) - 2\delta(x y^t + y x^t)}{m^2 - \delta^2}
= \frac{(x+y)(x+y)^t}{m+\delta} + \frac{(-x+y)(-x+y)^t}{m-\delta}. \quad \square
$$
Dropping the negative semidefinite rank-one term $-(\sum v_j)(\sum v_j)^t/U^2$ yields the exact Loewner upper bound
$$
T_a(P) \;\preceq\; M_{\mathrm{odd}} + M_{\mathrm{even}},
$$
where $M_{\mathrm{even}} = \frac{7}{3U}\sum_{j=0}^2 \big(\frac{1}{m_j} + \frac{1}{m_{j+3}}\big) w_j w_j^t \succeq 0$ is **purely quadratic** in $e = \|P_{\mathrm{even}}\|_{L^2(\mu_a)}$ (with zero $O(e)$ linear term on the real axis!).

### 3.3. Complete All-6-Sector Orthogonal Decomposition and Two-Region Proof

Further decompose $P_1 = \alpha P_a^* + P_1^\perp$ and $P_5 = \gamma \overline{P_a^*} + P_5^\perp$ orthogonally in $L^2(\mu_a)$. By reflection symmetry (which preserves $J$ and $w_a$ and swaps $P_a^* \leftrightarrow \overline{P_a^*}$) and global phase rotation, assume without loss of generality that $\alpha \ge g := |\gamma| \ge 0$. Set $r_1 = \|P_1^\perp\|_{w_a}$, $r_5 = \|P_5^\perp\|_{w_a}$, $r_3 = \|P_3\|_{w_a}$, $r = \sqrt{r_1^2 + r_5^2 + r_3^2}$, $r_{\mathrm{odd}} = \sqrt{r_5^2 + r_3^2}$, $e = \|P_{\mathrm{even}}\|_{w_a}$, $v = g^2 + r_{\mathrm{odd}}^2 + e^2$, and $\rho_{\mathrm{tot}} = \sqrt{g^2 + r^2 + e^2}$. Because $|P| = 1$ a.e., Parseval in $L^2(\mu_a)$ holds with **exact equality**:
$$
\alpha^2 + g^2 + r_1^2 + r_5^2 + r_3^2 + e^2 = 1.
$$
If $v = 0$, then $P = P_1 \in \text{sector } 1$ a.e. and $J(P, a) \le B_1(a)$. Assume $v > 0$, and fix a threshold $\delta_0 \in (0, 1)$.

- **Region 1 ($\rho_{\mathrm{tot}} \ge \delta_0$).** Write $P_{\mathrm{odd}} = (\alpha P_a^* + \gamma \overline{P_a^*}) + P_{\mathrm{res}}$ where $P_{\mathrm{res}} = P_1^\perp + P_5^\perp + P_3$ has energy $r^2$. The two-mode matrix $T_{\mathrm{2m}} = T_a(\alpha P_a^* + \gamma \overline{P_a^*})$ is evaluated via the exact ratio $T_{\mathrm{2m}}/T_1(a)$ whose $s = 0$ part is closed-form:
  $$
  f_0 = (\alpha^2+g^2)^2 + 2\alpha^2 g^2(1 + \rho_Y^2), \qquad
  \tau_0 = 2(\alpha^2+g^2)\alpha g(1 + \rho_Y) e^{i\psi} + \alpha^2 g^2(1 - \rho_Y)^2 e^{-2i\psi},
  $$
  with $\rho_Y = Y_{sy}/Y_{sx}$ and $\alpha^2 + g^2 = 1 - r^2 - e^2$ substituted directly to eliminate interval dependency. The perturbations from $P_{\mathrm{res}}$ and $P_{\mathrm{even}}$ are bounded rigorously via Parseval over the six vertices using the certified $L^2(\mu_a)$ kernel norms $r_X = \max(n_{X,1^\perp}, n_{X,3})$, $r_Y = \max(n_{Y,1^\perp}, n_{Y,3})$, $n_{Xe} = \max(n_{X,0}, n_{X,2})$, $n_{Ye} = \max(n_{Y,0}, n_{Y,2})$, and both valid inequalities $\lambda_{\min}(A + B) \le f(A) + \frac{1}{2}\operatorname{tr}(B)$ and $\lambda_{\min}(A + B) \le \lambda_{\min}(A) + \operatorname{tr}(B)$ are checked. Adaptive 4D Arb branch-and-bound over $(g, r, e, \psi)$ certifies $\lambda_{\min}(T_a(P)) / T_1(a) < 1$ on all feasible boxes with $\rho_{\mathrm{tot}} \ge \delta_0$.

- **Region 2 ($\rho_{\mathrm{tot}} < \delta_0$ and $v > 0$).** Here $\alpha = \sqrt{1 - \rho_{\mathrm{tot}}^2} > \sqrt{1 - \delta_0^2}$ and $r_1 < \delta_0$. Applying Lemma 1 separates $P_{\mathrm{even}}$ into a purely quadratic contribution bounded by $(1 + \theta)(C_{\mathrm{ev}} + C_{\mathrm{oe}}) e^2$ for any $\theta \in [0, 1]$, leaving the purely odd pupil $Q + H_{\mathrm{odd}}$ ($Q = P_1$, $H_{\mathrm{odd}} = \gamma\overline{P_a^*} + P_{5\perp} + P_3$). Because $Q \in \text{sector } 1$ and $H_{\mathrm{odd}} \perp \text{sector } 1$, exact algebraic expansion of $\sum_{j=0}^5 \|v_j\|^2 / (m_Q + \Delta_j)$ cancels all $O(H_{\mathrm{odd}})$ linear terms identically ($\sum_j v_j^{(0)}\cdot v_j^{(1)} = 0$, $\sum_j \Delta_j^{(1)} = 0$), yielding an explicit quadratic upper bound
  $$
  f_a(Q + H_{\mathrm{odd}}) - f_a(Q) \;\le\; Q_{gg} g^2 + 2 Q_{gr} g r_{\mathrm{odd}} + Q_{rr} r_{\mathrm{odd}}^2.
  $$
  Simultaneously, the traceless anisotropy satisfies $D_a(Q + H_{\mathrm{odd}}) \ge \max(0, \tilde d_g g - \tilde d_r r_{\mathrm{odd}})$ with $\tilde d_g > 0$. Setting $\beta = \tilde d_r / \tilde d_g$, the convex quadratic $Q_{gg} g^2 + 2 Q_{gr} g r_{\mathrm{odd}} - \theta \tilde d_g g$ on $g \in [\beta r_{\mathrm{odd}}, \delta_0]$ is bounded by its value at $g = \beta r_{\mathrm{odd}}$ whenever $(Q_{gg}(1+\beta) + 2 Q_{gr})\delta_0 < \theta \tilde d_g$, which yields
  $$
  Q_{gg} g^2 + 2 Q_{gr} g r_{\mathrm{odd}} + Q_{rr} r_{\mathrm{odd}}^2 - \theta D_a(Q + H_{\mathrm{odd}}) \;\le\; \big(Q_{gg}\beta^2 + 2 Q_{gr}\beta + Q_{rr}\big)(g^2 + r_{\mathrm{odd}}^2).
  $$
  Combining with the exact sector-1 scaling deficit $T_a(Q) \le T_1(a) - c_{\mathrm{scale}} v$, Region 2 reduces to three explicit scalar Arb inequalities:
  $$
  \big(Q_{gg}(1+\beta) + 2 Q_{gr}\big)\delta_0 < \theta \tilde d_g, \qquad
  Q_{gg}\beta^2 + 2 Q_{gr}\beta + Q_{rr} < c_{\mathrm{scale}}, \qquad
  (1+\theta)(C_{\mathrm{ev}} + C_{\mathrm{oe}}) < c_{\mathrm{scale}}.
  $$

Covering $[0, 0.59]$ with $68$ contiguous closed Arb intervals (using certified 2nd-order Taylor-jet midpoint quadrature and explicit Bessel tail bounds for all radial integrals), `verify.py` certifies every condition in $54.17\text{ s}$ across $714{,}728$ total Region-1 boxes, proving $A(a) = B(a)$ for all $a \in (0, 0.59]$.

---

## 4. Proof of the Tight Upper Bounds $a_* < 1.462$ and $a_* < 1.4617$

### 4.1. Tight Sixfold Ceilings $B(a)$ via 1D Radial-Weighted Bessel Gram Bounds

For sectors $m \in \{0, 2, 3\}$ (and $m = 4$ by conjugation), the unweighted $L^2(\lambda)$ Gram relaxation of issue #3403 (§9–§10) already certifies scores well below $0.0629$ at $a \in \{1.4617, 1.462\}$.

For sector $m = 1$ (and $m = 5$ by conjugation), the unweighted $L^2(\lambda)$ relaxation is too loose near $a \approx 1.46$. Instead, we choose an explicit strictly positive radial polynomial weight $w(r) = c_1 r + c_2 r^3 + c_3 r^5$ normalized by $\int_0^1 w(r)\cdot 2r\,dr = \frac{2}{3}c_1 + \frac{2}{5}c_2 + \frac{2}{7}c_3 = 1$:
- At $a = 1.462$: $(c_1, c_2, c_3) = (2.481, -1.805, 0.238)$.
- At $a = 1.4617$: $(c_1, c_2, c_3) = (2.4801, -1.8035, 0.238)$.

Every phase-only pupil $|P| = 1$ satisfies $\int_D w(r)|P|^2\,d\lambda = 1$. Because $w(r)$ is purely radial, distinct harmonics $n = 6k - 1$ are orthogonal in $L^2(w\,d\lambda)$, so the $3 \times 3$ sector-1 Gram matrix reduces to 1D Bessel integrals:
$$
K_{00} = \sum_{n \equiv -1 \pmod 6} \int_0^1 \frac{2 r J_n(ar)^2}{w(r)}\,dr, \qquad
K_{10} = \sum_{n \equiv -1 \pmod 6} \int_0^1 \frac{2 r^2 J_n(ar) J'_n(ar)}{w(r)}\,dr,
$$
$$
K_{11} = \sum_{n \equiv -1 \pmod 6} \int_0^1 \frac{2 r^3 J'_n(ar)^2}{w(r)}\,dr, \qquad
K_{20} = -i \sum_{n \equiv -1 \pmod 6} \frac{n}{a}\int_0^1 \frac{2 r J_n(ar)^2}{w(r)}\,dr, \qquad
K_{22} = \sum_{n \equiv -1 \pmod 6} \frac{n^2}{a^2}\int_0^1 \frac{2 r J_n(ar)^2}{w(r)}\,dr.
$$
Since $w(r)/r = c_1 + c_2 r^2 + c_3 r^4 > w_{\min} > 0$, all integrands are analytic on $[0, 1]$ and integrated rigorously by `acb.integral` for $|k| \le 2$, with an explicit geometric Bessel tail bound for $|k| \ge 3$ ($|n| \ge 17$). Since $w(r)$ is even in $\theta$, $\operatorname{Re} K_{12}^\perp = 0$ and `verify.py` certifies $B_0 > T_0$, so the exact 1D ceiling over $u \in [0, \pi/2]$ is
$$
B_1(a) \;\le\; \max_{u \in [0, \pi/2]} \frac{12 D \cos^2 u \, (A_0 \cos u + B_0 \sin u)^2}{(b + D\cos^2 u)(7b + 6 D\cos^2 u)}.
$$
Adaptive Arb covering certifies $B(1.462) \le 0.0629059999483 < 0.062906$ and $B(1.4617) \le 0.0629379969323 < 0.062938$ (within $3.5 \times 10^{-6}$ of the exact sector-1 optimum!).

### 4.2. Explicit Dark $C_3$ Topological Vortex-Triplet Witnesses

Consider the explicit phase-only pupil
$$
Z(r, \theta) = (1 + c_1 r^2) e^{i\theta} + (c_2 r + c_3 r^2 + c_4 r^3) e^{-2i\theta}, \qquad
P(r, \theta) = \frac{Z(r, \theta)}{|Z(r, \theta)|},
$$
with rational parameters:
- At $a = 1.462$: $(c_1, c_2, c_3, c_4) = (-0.5165, 0.6544, -0.0257, -0.0351)$ ($r_* \approx 0.92671034$).
- At $a = 1.4617$: $(c_1, c_2, c_3, c_4) = (-0.502, 0.665, -0.070, 0.015)$ ($r_* \approx 0.92724317$).

Set $\rho(r) = (c_2 r + c_3 r^2 + c_4 r^3)/(1 + c_1 r^2)$. In both cases `verify.py` certifies $1 + c_1 r^2 > 0$ and $\rho'(r) > 0$ on $[0, 1]$, with $\rho(0) = 0$ and $\rho(1) > 1$. Hence $Z(r, \theta) = 0$ at exactly three isolated points $(r_*, \pi/3), (r_*, \pi), (r_*, 5\pi/3)$ (measure zero), so $|P(k)| = 1$ a.e. Moreover:
1. $P(R^2 k) = \omega^2 P(k)$ ($C_3$-covariant), which forces $g(0) = 0$ identically.
2. $P(r, -\theta) = \overline{P(r, \theta)}$ (reflection symmetry), so $g(-x_1, x_2) = \overline{g(x_1, x_2)}$. Thus all six scan vertices have identical intensity $|g(a, 0)|^2$ and equal-length gradients with zero sum and isotropic outer-product sum, so Eq. (9) of issue #3403 holds exactly:
   $$
   J(P, a) = \frac{12\big[(\operatorname{Re}\bar g g_x)^2 + (\operatorname{Re}\bar g g_y)^2\big]}{(b + |g|^2)(7b + 6|g|^2)}.
   $$

Expanding $P(r, \theta) = e^{i\theta}\frac{1 + \rho(r) e^{-3i\theta}}{|1 + \rho(r) e^{-3i\theta}|} = \sum_{k\in\mathbb{Z}} \alpha_k(\rho(r)) e^{i(1-3k)\theta}$, the Fourier coefficients are exact Gauss hypergeometric functions:
$$
\alpha_k(\rho) =
\begin{cases}
\binom{1/2}{k}\rho^k\, {}_2F_1(k-\tfrac{1}{2}, \tfrac{1}{2}; k+1; \rho^2), & 0 \le \rho < 1,\ k \ge 0, \\
\binom{-1/2}{-k}\rho^{-k}\, {}_2F_1(-k+\tfrac{1}{2}, -\tfrac{1}{2}; -k+1; \rho^2), & 0 \le \rho < 1,\ k < 0, \\
\alpha_{1-k}(1/\rho), & \rho > 1.
\end{cases}
$$
Integrating $\theta$ analytically yields exact 1D radial Bessel integrals for $g, g_x, g_y$ over $[0, r_* - \varepsilon]$ and $[r_* + \varepsilon, 1]$ ($\varepsilon = 10^{-7}$), certified by `acb.integral`, while the tiny singular strip $[r_* - \varepsilon, r_* + \varepsilon]$ is bounded rigorously using $|\alpha_k(\rho)| \le 1$ and the $|k| > 5$ harmonics are bounded by explicit Bessel majorants. This certifies:
- $A(1.462) \ge 0.0629348060 > 0.0629060000 \ge B(1.462)$ (certified gap $\ge 2.8806 \times 10^{-5}$),
- $A(1.4617) \ge 0.0629416819 > 0.0629380000 \ge B(1.4617)$ (certified gap $\ge 3.6850 \times 10^{-6}$).

---

## 5. Independent Verification and Numerical Structure of the Transition

Part 3 of `verify.py` performs an independent direct audit using split-radius 2D polar Gauss-Legendre quadrature (48+32 radial nodes, 288 midpoint angles) and 4-point centered finite differences of the normalized 7-exposure probabilities $p_j(x) = m_j(x)/\sum_{\ell=0}^6 m_\ell(x)$ (without using Eq. (9)):
- At $a = 1.462$: $\lambda_{\min}(I) = \lambda_{\max}(I) = 0.0629355558$, $|g(0)| = 4.72 \times 10^{-17}$, vertex probability spread $= 8.33 \times 10^{-17}$ (consistent with the certified Arb ball $[0.0629355 \pm 6.98 \times 10^{-7}]$).
- At $a = 1.4617$: $\lambda_{\min}(I) = \lambda_{\max}(I) = 0.0629424317$, $|g(0)| = 4.65 \times 10^{-17}$, vertex probability spread $= 2.78 \times 10^{-17}$ (consistent with the certified Arb ball $[0.0629423 \pm 5.74 \times 10^{-7}]$).

Additional exploratory computations (detailed in `log.md`) map the full transition landscape:
- Exact infinite-dimensional $L^\infty$ second-variation spectrum of $P_a^*$ across all $C_6$ channels shows $\lambda_{\max}(a) < 1$ for all $a < a_{\mathrm{bif}} \approx 1.47065$, crossing $1$ exclusively in the threefold $m \equiv 3 \pmod 6$ channel.
- Multi-start global optimization (51 diverse starts per radius, including random 18-complex-parameter Pontryagin dual initializations) across $a \in [0.2, 1.46]$ consistently recovers $B_1(a)$, while the topological $C_3$ branch crosses $B_1(a)$ at $a_* \approx 1.461569$ on a $48 \times 180$ grid.
- The canonical weighted-$L^2(w_a)$ relaxation satisfies $A_{w_a}(a) = B_1(a)$ numerically up to $a \approx 1.275$, after which $L^2(w_a)$ allows unphysical amplitude concentration in $e^{-2i\theta}$ without the forced $e^{+4i\theta}$ harmonic loss required by $|P| = 1$. Closing the remaining interval $(0.59, 1.452]$ is the main open challenge for a complete enclosure of width $\le 0.01$.

---

## 6. Sources Opened and Used

1. **OpenRSI Physics Commons Issue #3403** (`PC-90382`), *"[Newly posed problem] At what scan radius does sixfold pupil symmetry first cost localization information in MINFLUX?"*, Xinglang Zhang and Zhiqing Cui: https://github.com/OpenRSI-Foundation/physics-commons/issues/3403
2. **Proposer companion repository** (pinned commit `13de353f47a85097b2095b502a3232df3e69f658`): https://github.com/DelicateNorman/minflux-scan-symmetry/tree/13de353f47a85097b2095b502a3232df3e69f658 (specifically `proof.md`, `verify.py`, `audit.py`, and `log.md`).

*(Note: Background optics papers listed in issue #3403 — Liu et al. 2025, Tarkowski & Stefani 2025, Rosati et al. 2023, Marin & Ries 2024/2025, Schultze & Grubmüller 2025 — were not independently opened; all derivations and bounds here are self-contained from the exact mathematical statement of PC-90382.)*
