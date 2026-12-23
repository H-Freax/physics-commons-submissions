# Functional Central Limit Theorem for Long-Time Nonequilibrium Hard-Sphere Fluctuations in Dimensions $d \in \{2, 3, 4\}$ (and Pasted Dynamics for All $d \ge 2$)

**Problem:** Physics Commons `PC-2267` (`PC-002267`) — *Functional central limit theorem for long-time nonequilibrium hard-sphere fluctuations*  
**Claim Type:** Partial result (complete resolution in dimensions $d \in \{2, 3, 4\}$ — including the full $d = 3$ functional CLT, the exact $d = 3$ scoped milestone on uniform small-time oscillation, and full $d = 2, 4$ Skorokhod $J_1$ convergence — plus full $J_1$ convergence on the pasted dynamics and pasted-centered true dynamics for all $d \ge 2$; exact microscopic centering transfer for $d \ge 5$ remains open at a sharp $O(\varepsilon^{2-\eta})$ vs. $\varepsilon^{(d-1)/2}$ barrier).

---

## 1. Setup, Context, and Main Theorems

### 1.1. Microscopic hard-sphere system and Boltzmann background

Fix dimension $d \ge 2$ and consider phase space $\mathbb{R}^d_x \times \mathbb{R}^d_v$ with $z = (x, v)$. Write $\omega_d = \pi^{d/2}/\Gamma(d/2 + 1)$ for the volume of the unit ball in $\mathbb{R}^d$ and $\sigma_{d-1} = d \omega_d$ for the surface area of $\mathbb{S}^{d-1}$. For $\beta > 0$, define the spatially summable Gaussian envelope norm (matching Deng–Hani–Ma [DHM, eq. (1.17)])
$$
\|g\|_{\mathrm{Bol}, \beta} := \sum_{a \in \mathbb{Z}^d} \sup_{|x - a| \le \sqrt{d},\; v \in \mathbb{R}^d} e^{\beta |v|^2} |g(x, v)|. \tag{1.1}
$$
With the hard-sphere collision kernel $B(v - v_*, \omega) = [(v - v_*) \cdot \omega]_+$ ($\omega \in \mathbb{S}^{d-1}$, unnormalized surface measure $d\omega$) and post-collisional velocities
$$
v' = v - [(v - v_*)\cdot \omega]\omega, \qquad v'_* = v_* + [(v - v_*)\cdot \omega]\omega, \tag{1.2}
$$
the spatially inhomogeneous Boltzmann equation is
$$
(\partial_t + v \cdot \nabla_x) f = Q(f, f), \qquad Q(f, f)(t, x, v) = \int_{\mathbb{R}^d \times \mathbb{S}^{d-1}} B(v - v_*, \omega)\bigl(f' f'_* - f f_*\bigr)\, dv_* \, d\omega. \tag{1.3}
$$

**Assumption 1.1 (Regular Boltzmann interval).** *Let $f_0 \ge 0$ be a smooth probability density on $\mathbb{R}^{2d}$ such that for some $\beta > 0$,*
$$
\|f_0\|_{\mathrm{Bol}, 2\beta} + \|\nabla_x f_0\|_{\mathrm{Bol}, 2\beta} < \infty. \tag{1.4}
$$
*Assume there exists a nonnegative classical solution $f$ of (1.3) on a prescribed finite interval $[0, T]$ ($T > 0$) with initial datum $f_0$ such that*
$$
M := \sup_{0 \le t \le T} \sup_{x, v \in \mathbb{R}^d} e^{2\beta |v|^2} f(t, x, v) < \infty. \tag{1.5}
$$

For sphere diameter $\varepsilon > 0$, set the Boltzmann–Grad activity $\mu = \mu_\varepsilon := \varepsilon^{-(d-1)}$ and the non-overlapping phase space
$$
\mathcal{D}_N^\varepsilon := \bigl\{ (z_1, \dots, z_N) \in (\mathbb{R}^{2d})^N : |x_i - x_j| > \varepsilon \text{ for } i \neq j \bigr\}.
$$
The grand-canonical initial probability measure on $\bigsqcup_{N \ge 0} \mathcal{D}_N^\varepsilon$ is
$$
\mathbb{P}_\varepsilon(N, dZ_N) = Z_\varepsilon^{-1} \frac{\mu^N}{N!} \mathbf{1}_{\mathcal{D}_N^\varepsilon}(Z_N) \prod_{j=1}^N f_0(z_j)\, dz_j, \qquad 1 \le Z_\varepsilon \le e^\mu. \tag{1.6}
$$
Conditional on the initial configuration $Z_N^0 \in \mathcal{D}_N^\varepsilon$, the particles evolve deterministically by free flight and elastic hard-sphere collisions (well-defined on a full-measure invariant Borel set in $\mathbb{R}^d$ for all $d \ge 2$ by Alexander's theorem and the Burago–Ferleger–Kononenko collision bound [DHM, Proposition 1.2 & Appendix A]). Adopting the right-continuous (càdlàg) velocity convention $v_j(t) = v_j(t^+)$ on the full-measure non-singular set, every particle trajectory $t \mapsto z_j(t) = (x_j(t), v_j(t))$ lies in $D([0, T], \mathbb{R}^{2d})$ and agrees with the left-continuous convention at every fixed deterministic time $t \in [0, T]$ almost surely.

For any real-valued test function $\phi \in C_c^\infty(\mathbb{R}^{2d})$, define the empirical measure and the **exact microscopically centered** fluctuation projection
$$
\pi^\varepsilon_t(\phi) := \mu^{-1} \sum_{j=1}^N \phi\bigl(z_j(t)\bigr), \qquad \zeta^\varepsilon_t(\phi) := \sqrt{\mu}\Bigl[\pi^\varepsilon_t(\phi) - \mathbb{E}_\varepsilon \pi^\varepsilon_t(\phi)\Bigr]. \tag{1.7}
$$
Note that $t \mapsto \mathbb{E}_\varepsilon \pi^\varepsilon_t(\phi)$ is continuous on $[0, T]$ (collisions have no atomic times under the smooth initial law), so $t \mapsto \zeta^\varepsilon_t(\phi)$ has càdlàg sample paths in $D([0, T], \mathbb{R})$.

For $\phi, \psi \in C_c^\infty(\mathbb{R}^{2d})$, write $\Delta\phi = \phi(x, v') + \phi(x, v'_*) - \phi(x, v) - \phi(x, v_*)$, and define the linearized Boltzmann drift operator and instantaneous collision noise covariance
$$
(A_t \phi)(x, v) := v \cdot \nabla_x \phi(x, v) + \int_{\mathbb{R}^d \times \mathbb{S}^{d-1}} B(v - v_*, \omega) f_t(x, v_*) \Delta\phi \, dv_* \, d\omega, \tag{1.8}
$$
$$
C_t(\phi, \psi) := \frac{1}{2} \int_{\mathbb{R}^d \times \mathbb{R}^d \times \mathbb{R}^d \times \mathbb{S}^{d-1}} B(v - v_*, \omega) f_t(x, v) f_t(x, v_*) \Delta\phi \, \Delta\psi \, dx \, dv \, dv_* \, d\omega. \tag{1.9}
$$
The limiting centered Gaussian field $\zeta = (\zeta_t)_{t \in [0, T]}$ solves the linear fluctuating Boltzmann equation
$$
d\zeta_t(\phi) = \zeta_t(A_t \phi)\, dt + dW_t(\phi), \tag{1.10}
$$
with initial field $\zeta_0$ independent of the independent-increment Gaussian noise $W$, initial covariance $\mathbb{E}[\zeta_0(\phi)\zeta_0(\psi)] = \int_{\mathbb{R}^{2d}} f_0 \phi \psi \, dz$, and noise covariance $\mathbb{E}[W_t(\phi)W_s(\psi)] = \int_0^{t \wedge s} C_r(\phi, \psi)\, dr$.

### 1.2. Status of prior work and what is proved here

1. **Deng–Hani–Ma [DHM]** (`arXiv:2408.07818`, Theorem 1) proved the deterministic long-time Boltzmann–Grad limit in $\mathbb{R}^d$ for **all $d \ge 2$** on $[0, T]$ under Assumption 1.1, establishing the layered collision-history bounds, elementary $\{2\}/\{3\}/\{33A\}/\{33B\}/\{44\}$ kernel estimates for $0 < \upsilon < 1/(6d)$, and pure-collision cutting algorithms (`TRANSDN`, `MAINTRUP`).
2. **OpenAI Math Preprint (Sept. 23, 2026) [OAI26]** proved finite-dimensional marginal convergence $(\zeta^\varepsilon_{t_1}(\phi_1), \dots, \zeta^\varepsilon_{t_m}(\phi_m)) \Rightarrow (\zeta_{t_1}(\phi_1), \dots, \zeta_{t_m}(\phi_m))$ in **$d = 3$** on $[0, T]$, explicitly leaving open both (a) path-space tightness / Skorokhod $J_1$ convergence in $d = 3$, and (b) all dimensions $d \neq 3$.
3. **Bodineau–Gallagher–Saint-Raymond–Simonella [BGSRS20, BGSRS22]** proved Skorokhod $J_1$ tightness on $\mathbb{T}^d$ for short nonequilibrium times ($[0, T_0]$) and long equilibrium times via a modified Garsia–Rodemich–Rumsey (GRR) inequality and a 4th-moment increment estimate.

Our main results bridge these gaps as follows.

**Theorem 1.2 (Uniform small-time oscillation and Skorokhod $J_1$ functional CLT in $d \in \{2, 3, 4\}$).** *Fix $d \in \{2, 3, 4\}$ and suppose Assumption 1.1 holds on $[0, T]$. Then:*
1. *(Uniform small-time oscillation / C-tightness — settling the exact $d = 3$ milestone and extending to $d = 2, 4$):* *For every real test $\phi \in C_c^\infty(\mathbb{R}^{2d})$ and every $\eta > 0$,*
   $$
   \lim_{\delta \downarrow 0} \limsup_{\varepsilon \downarrow 0} \mathbb{P}_\varepsilon\left( \sup_{\substack{s, t \in [0, T] \\ |t - s| \le \delta}} \bigl| \zeta^\varepsilon_t(\phi) - \zeta^\varepsilon_s(\phi) \bigr| \ge \eta \right) = 0. \tag{1.11}
   $$
2. *(Joint functional CLT in Skorokhod $J_1$):* *For every integer $k \ge 1$ and every finite list of real tests $\phi_1, \dots, \phi_k \in C_c^\infty(\mathbb{R}^{2d})$, the $\mathbb{R}^k$-valued càdlàg process $\bigl(\zeta^\varepsilon_t(\phi_1), \dots, \zeta^\varepsilon_t(\phi_k)\bigr)_{t \in [0, T]}$ is C-tight and converges weakly in the Skorokhod space $D([0, T], \mathbb{R}^k)$ equipped with the $J_1$ topology (as $\varepsilon \downarrow 0$) to the continuous modification of the Gaussian process $\bigl(\zeta_t(\phi_1), \dots, \zeta_t(\phi_k)\bigr)_{t \in [0, T]}$ solving (1.10).*

**Theorem 1.3 (All dimensions $d \ge 2$ on the pasted dynamics and pasted-centered true dynamics).** *Fix any dimension $d \ge 2$ and suppose Assumption 1.1 holds on $[0, T]$. Let $\zeta^{\varepsilon, \mathrm{p}}_t(\phi) = \sqrt{\mu}[\pi^{\varepsilon, \mathrm{p}}_t(\phi) - \mathbb{E}_\varepsilon \pi^{\varepsilon, \mathrm{p}}_t(\phi)]$ be the exact-centered fluctuation process of the single restarted $(\Lambda_i, \Gamma)$-pasted dynamics defined in Section 2. Then:*
1. *For every $\phi \in C_c^\infty(\mathbb{R}^{2d})$ and every $\eta > 0$, $\zeta^{\varepsilon, \mathrm{p}}_\cdot(\phi)$ satisfies the uniform small-time oscillation bound (1.11).*
2. *For every finite list $\phi_1, \dots, \phi_k \in C_c^\infty(\mathbb{R}^{2d})$, $\bigl(\zeta^{\varepsilon, \mathrm{p}}_t(\phi_1), \dots, \zeta^{\varepsilon, \mathrm{p}}_t(\phi_k)\bigr)_{t \in [0, T]}$ converges weakly in $D([0, T], \mathbb{R}^k)$ ($J_1$ topology) to the continuous Gaussian solution of (1.10).*
3. *Coupled from the same initial configuration (1.6), the true and pasted trajectories agree on all of $[0, T]$ outside an event $E_\varepsilon$ satisfying*
   $$
   \mathbb{P}_\varepsilon(E_\varepsilon) \le C \varepsilon^{\kappa_d}, \qquad \kappa_d = \begin{cases} 1 + \frac{1}{20} & (d = 2, 3), \\ \frac{3}{2} + \frac{1}{40} & (d = 4), \\ 2 - \frac{1}{20} & (d \ge 5). \end{cases} \tag{1.12}
   $$
   *Consequently, for ALL $d \ge 2$, the true empirical process centered by the pasted expectation, $\widetilde{\zeta}^\varepsilon_t(\phi) := \sqrt{\mu}[\pi^\varepsilon_t(\phi) - \mathbb{E}_\varepsilon \pi^{\varepsilon, \mathrm{p}}_t(\phi)]$, converges jointly in $D([0, T], \mathbb{R}^k)$ ($J_1$ topology) to the continuous Gaussian solution of (1.10).*

**Remark 1.4 (Exact $d \ge 5$ honesty boundary).** Transferring exact microscopic centering from $\mathbb{E}_\varepsilon \pi^{\varepsilon, \mathrm{p}}_t(\phi)$ to $\mathbb{E}_\varepsilon \pi^\varepsilon_t(\phi)$ via Hölder's inequality requires $\kappa_d > (d - 1)/2$. Because the free primitive-pair mass bound $\mu \varepsilon^{\alpha + d\gamma} = \varepsilon^{\alpha + d\gamma - (d-1)}$ is strictly capped below $2$ for all $0 < \gamma < \alpha < 1$, we have $\kappa_d > (d-1)/2$ for $d \in \{2, 3, 4\}$ (closing Theorem 1.2 unconditionally), whereas for $d \ge 5$ we have $(d-1)/2 \ge 2 > \kappa_d$. Section 7 documents this exact obstruction in full detail.

---

## 2. General-Dimension Extension ($d \ge 2$) of the Layered-History Fluctuation Framework

We first extend [OAI26, Sections 2–8] from $d = 3$ to general $d \ge 2$, checking every dimension-dependent constant, integral, and exponent explicitly.

### 2.1. Initial ensemble and Gaussian target in $\mathbb{R}^{2d}$ ($d \ge 2$)

Let $\varrho_0(x) = \int_{\mathbb{R}^d} f_0(x, v)\, dv$, $b_\varepsilon = \omega_d \|\varrho_0\|_\infty \varepsilon^d$, and $d_\varepsilon = \mu b_\varepsilon = \omega_d \|\varrho_0\|_\infty \varepsilon = O(\varepsilon)$. Set $\upsilon := 3^{-d-1}$. Note that $0 < \upsilon < 1/(6d)$ for every $d \ge 2$ (indeed $3^{d+1} \ge 27 > 12 = 6 \cdot 2$ for $d = 2$, and $3^{d+2} = 3 \cdot 3^{d+1} > 18 d > 6(d+1)$ inductively).

**Proposition 2.1 (Initial ensemble in $\mathbb{R}^d$, $d \ge 2$).** *For all sufficiently small $\varepsilon > 0$:*
1. *The normalized initial factorial densities satisfy $0 \le F^\varepsilon_{h,0} \le f_0^{\otimes h}$, $(1 - C_d \varepsilon) f_0 \le g_0 \le f_0$, $\|g_0 - f_0\|_{\mathrm{Bol}, 2\beta} = O(\varepsilon)$, and $\sup_{0 < \varepsilon \le \varepsilon_0} \mathbb{E}_\varepsilon[(N/\mu)^p] < \infty$ for every fixed integer $p \ge 1$.*
2. *With $\upsilon = 3^{-d-1}$, for every $h \ge 2$, the normalized initial factorial cumulant densities $c^\varepsilon_{h,0}$ satisfy*
   $$
   \bigl|c^\varepsilon_{h,0}(Z_h)\bigr| \le (C_d h)^{C_d h} \prod_{j=1}^h f_0(z_j) \sum_{T \text{ tree on } [h]} \prod_{\{i, j\} \in T} \bigl(\mathbf{1}_{|x_i - x_j| \le \varepsilon} + \varepsilon^\upsilon\bigr), \tag{2.1}
   $$
   *and for every fixed $h \ge 2$ and $D > 0$,*
   $$
   \bigl|c^\varepsilon_{h,0}(Z_h)\bigr| \le C_{d, D, h} \prod_{j=1}^h f_0(z_j) \sum_{T \text{ tree on } [h]} \prod_{\{i, j\} \in T} \bigl(\mathbf{1}_{|x_i - x_j| \le C_{d,D,h}\varepsilon} + \varepsilon^D\bigr), \qquad \|c^\varepsilon_{h,0}\|_{L^1} \le C_{d, h} \varepsilon^{d(h-1)}. \tag{2.2}
   $$
3. *Exact-centered initial fluctuations converge jointly to the centered Gaussian vector with covariance $\int_{\mathbb{R}^{2d}} f_0 \phi \psi \, dz$. Moreover, $\mu^{h-1}\|c^\varepsilon_{h,0}\|_{L^1} \le C_{d,h} \varepsilon^{h-1} \to 0$ for all $h \ge 2$, while the first excluded-volume mean shift satisfies*
   $$
   \sqrt{\mu}\left(\mathbb{E}_\varepsilon \pi^\varepsilon_0(\phi) - \int_{\mathbb{R}^{2d}} f_0 \phi \, dz\right) = -\omega_d \varepsilon^{(3-d)/2} \int_{\mathbb{R}^{2d}} f_0(x, v)\phi(x, v)\varrho_0(x)\, dx \, dv + O\bigl(\varepsilon^{(5-d)/2}\bigr). \tag{2.3}
   $$

*Proof.* Identical to [OAI26, Proposition 2.1] upon replacing the 3D packing constant $27 = 3^3$ by the $d$-dimensional ball-packing bound $3^d$: if an auxiliary vertex is adjacent to $r$ distinct root proximity components (mutual distances $> \varepsilon$), their disjoint balls of radius $\varepsilon/2$ lie inside a ball of radius $3\varepsilon/2$, giving $r \le (3\varepsilon/2)^d / (\varepsilon/2)^d = 3^d$. Hence $q \le 3^d n$ for $q \ge 2$ root components and $n$ auxiliary vertices, yielding $d_\varepsilon^n \le C^n \varepsilon^{q / 3^d} \le C^n \varepsilon^{(q-1)/3^{d+1}} = C^n \varepsilon^{(q-1)\upsilon}$. Integrating $g_0(z) = f_0(z)[1 - \mu \int_{|x-x_*|\le\varepsilon}\varrho_0(x_*)\,dx_* + O(\varepsilon^2)] = f_0(z)[1 - \omega_d \varepsilon \varrho_0(x) + O(\varepsilon^2)]$ against $\phi$ and multiplying by $\sqrt{\mu} = \varepsilon^{-(d-1)/2}$ gives (2.3). Note that the excluded-volume shift vanishes in $d = 2$, is $O(1)$ in $d = 3$, and diverges as $\varepsilon^{-(d-3)/2}$ in $d \ge 4$, confirming that exact microscopic centering is essential for $d \ge 3$. $\square$

**Proposition 2.2 (Gaussian target in $\mathbb{R}^{2d}$, $d \ge 2$).** *Under Assumption 1.1, Lemmas 2.3–2.4 and Proposition 2.5 of [OAI26] hold verbatim in $\mathbb{R}^{2d}$ for all $d \ge 2$: $\sup_{0 \le t \le T} \int_{\mathbb{R}^{2d}} f_t e^{q|v|^2}\, dx\, dv < \infty$ for $0 < q < 2\beta$; the backward propagator $U(r, t) : E_a^0 \to E_b^0$ ($0 \le a < b < 2\beta$) is well-defined and unique using $\int_{\mathbb{S}^{d-1}} B(v - v_*, \omega)\, d\omega = \omega_{d-1}|v - v_*|$; and the centered Gaussian solution $\zeta$ of (1.10) is well-defined and unique on $E_a^0$ ($0 \le a < \beta$) with covariance*
$$
\mathbb{E}[\zeta_t(\phi)\zeta_s(\psi)] = \int_{\mathbb{R}^{2d}} f_0(z) U(0, t)\phi(z) U(0, s)\psi(z)\, dz + \int_0^{s \wedge t} C_r\bigl(U(r, t)\phi, U(r, s)\psi\bigr)\, dr. \tag{2.4}
$$
*Moreover, for every $\phi \in C_c^\infty(\mathbb{R}^{2d})$, the scalar Gaussian process $(\zeta_t(\phi))_{t \in [0, T]}$ satisfies $\mathbb{E}[(\zeta_t(\phi) - \zeta_s(\phi))^2] \le C_\phi |t - s|$ and therefore admits a continuous modification.*

*Proof.* The Banach-scale estimates of [OAI26, Lemmas 2.3–2.4 & Proposition 2.5] depend only on energy conservation $|v'|^2 + |v'_*|^2 = |v|^2 + |v_*|^2$ and $\int_{\mathbb{S}^{d-1}} B(v-v_*,\omega)\,d\omega = \omega_{d-1}|v-v_*|$. For continuity of $\zeta_t(\phi)$, use (1.10) in integral form $\zeta_t(\phi) - \zeta_s(\phi) = \int_s^t \zeta_r(A_r \phi)\, dr + (W_t(\phi) - W_s(\phi))$: since $\sup_{r \le T} \mathbb{E}[\zeta_r(A_r\phi)^2] \le C_\phi$ and $\mathbb{E}[(W_t(\phi)-W_s(\phi))^2] = \int_s^t C_r(\phi, \phi)\, dr \le C_\phi |t - s|$, we have $\mathbb{E}[(\zeta_t(\phi)-\zeta_s(\phi))^2] \le C'_\phi |t - s|$. By Gaussianity, $\mathbb{E}[(\zeta_t(\phi)-\zeta_s(\phi))^4] = 3(\mathbb{E}[(\zeta_t(\phi)-\zeta_s(\phi))^2])^2 \le 3 (C'_\phi)^2 |t - s|^2$, so Kolmogorov's continuity theorem gives a continuous modification. $\square$

### 2.2. Pasted dynamics, DHM analytic package, and finite-dimensional CLT on pasted dynamics ($d \ge 2$)

Following [DHM, eqs. (1.35)–(1.36)] and [OAI26, Section 3.1], fix $\upsilon = 3^{-d-1}$, a dimensional excess cap $\Gamma$ chosen first, and slab count $L$ with $\tau = T/L$. Set
$$
A_L = \lfloor |\log \varepsilon| \rfloor, \qquad \Lambda_i = A_i^{10 d}, \qquad A_{i-1} = \Lambda_i^{10 d}, \qquad M_i = \lfloor \Lambda_i / 2 \rfloor, \tag{2.5}
$$
$$
\beta_i = \left(1 - \frac{i}{10 L}\right)\frac{\beta}{2}, \qquad \tilde{\beta}_i = \frac{\beta_{i-1} + \beta_i}{2}, \qquad \theta_0 = 3^{-d-8}, \qquad \theta_i = \left(1 - \frac{i}{10 L}\right)\theta_0. \tag{2.6}
$$
The restarted $(\Lambda_i, \Gamma)$-truncated (**pasted**) dynamics runs independently on each slab $[(i-1)\tau, i\tau]$ ($1 \le i \le L$), starting the collision prehistory anew at $(i-1)\tau$ and accepting an incoming elastic collision precisely when adding it keeps the resulting C-cluster at size $\le \Lambda_i$ and cycle excess $\le \Gamma$ (otherwise both spheres pass through straight).

**Proposition 2.3 (DHM package, marked expansion, sharp connected bounds, and pasted finite-dimensional CLT for all $d \ge 2$).** *For every dimension $d \ge 2$ under Assumption 1.1:*
1. *(DHM analytic package [DHM, Propositions 6.1, 6.2, 7.2, 9.7, Section 13.5, Section 14, Proposition A.1]):* *All assertions of [OAI26, Lemma 3.1, Theorem 3.3, Lemma 3.4] hold in $\mathbb{R}^d$ with parameters (2.5)–(2.6), uniformly for any partial final slab $0 \le \sigma \le \tau$.*
2. *(Marked component expansion):* *[OAI26, Section 4: Lemmas 4.1–4.8, Proposition 4.5, Theorem 4.9, Corollary 4.10] hold verbatim for all $d \ge 2$ (noting $A_i \Lambda_i^2 \log(1/\varepsilon) = o(\Lambda_{i-1})$ and $A_i \log(1/\varepsilon) = o(\Lambda_i)$ from (2.5)).*
3. *(Sharp connected bounds and pasted finite-dimensional CLT):* *[OAI26, Sections 5–6: Theorem 5.1, Lemmas 5.2–5.8, Propositions 6.1–6.2] hold verbatim for all $d \ge 2$. In particular, for any fixed $m \ge 1$, times $t_1, \dots, t_m \in [0, T]$, and $\phi_1, \dots, \phi_m \in C_c^\infty(\mathbb{R}^{2d})$,*
   $$
   \bigl(\zeta^{\varepsilon, \mathrm{p}}_{t_1}(\phi_1), \dots, \zeta^{\varepsilon, \mathrm{p}}_{t_m}(\phi_m)\bigr) \Longrightarrow \bigl(\zeta_{t_1}(\phi_1), \dots, \zeta_{t_m}(\phi_m)\bigr) \qquad (\varepsilon \downarrow 0). \tag{2.7}
   $$

*Proof.* Every analytic input imported from [DHM] is proved there for general $d \ge 2$ (Theorem 1 and Sections 6–15 of [DHM] work throughout in $\mathbb{R}^d$, $d \ge 2$, with $\upsilon = 3^{-d-1}$). Section 4 of [OAI26] is purely combinatorial point-process algebra. In Section 5 of [OAI26], only three places involve the dimension $d$:
- **Activity–Jacobian balance ([OAI26, eq. (5.8)]):** Each dynamic merger in $\mathbb{R}^d$ has positional Jacobian $\varepsilon^{d-1}[(v - v_*)\cdot \omega]_+\, dt \, d\omega$, and each physical initial forest link has volume $C_d R_{K,D}^d \varepsilon^d$. With $m$ particle lines, $c$ global components, $p$ physical initial links, and $\sum_i a_i = m - c - p$ dynamic mergers, the net power of $\varepsilon$ is
  $$
  \mu^{m-h} \varepsilon^{(d-1)(m-c-p)} \varepsilon^{dp} = \varepsilon^{-(d-1)(m-h) + (d-1)(m-c-p) + dp} = \varepsilon^{(d-1)(h-c) + p} = \mu^{c-h} \varepsilon^p, \tag{2.8}
  $$
  identical to $d = 3$ for all $d \ge 2$. Erasing at most $K$ initial tail links costs at most $\mu^K = \varepsilon^{-(d-1)K}$, which is defeated by choosing $D > (d-1)K + M$.
- **Velocity integration ([OAI26, Lemma 5.4]):** Integrating $e^{-b_1 E_0}$ over $\mathbb{R}^{dm}$ yields $(\pi/b_1)^{dm/2} = C_d^m$, and integrating merger normals over $(\mathbb{S}^{d-1})^a$ yields $\sigma_{d-1}^a = C_d^a$; the energy-bin sum (5.13) and Stirling/convexity bounds (5.14)–(5.15) are independent of $d$.
- **Extra-contact null sets ([OAI26, Lemma 5.5]):** On any common segment interval, coincidence of two affine flights $d + tu$ is equivalent to the wedge product vanishing $d \wedge u = 0$ in $\Lambda^2 \mathbb{R}^d$ (in $d = 2$, the scalar cross product $d_1 u_2 - d_2 u_1 = 0$), which is a polynomial on the connected real-analytic parameter manifold. For non-neighbors with $k \ge 2$ edges on the joining path, varying an intermediate birth velocity in a direction orthogonal to the nonzero endpoint relative velocity $u$ (which exists for every $d \ge 2$) disproves $d \wedge u \equiv 0$. For neighbors with a subsequent or preceding scattering at time $b$, the explicit two-vector test using orthonormal $e_1, e_2 \in \mathbb{R}^d$ in [OAI26, p. 31] already lies in a 2-plane and therefore holds for every $d \ge 2$.

Section 6 of [OAI26] is completely dimension-independent. This proves Proposition 2.3. $\square$

### 2.3. Quantitative cutoff probability bound in $d \ge 2$ and exact centering transfer in $d \in \{2, 3, 4\}$

We now prove the cutoff probability bound (1.12) in Theorem 1.3 for all $d \ge 2$, extending [OAI26, Section 7] with sharp dimension-dependent parameters $(\alpha, \gamma)$ and a rigorous $d = 2$ tube-hyperplane estimate.

**Lemma 2.4 (General-$d$ local adjacent-pair estimates).** *Fix $d \ge 2$, polylogarithmic velocity/position radius $R \ge 2$, and exponents $0 < \gamma < \alpha < 1$. For any prospective fixed-edge choice $(e_1, e_2)$ of a type-A $\{33\}$ pair with contact times $t_1, t_2$, call $(e_1, e_2)$ **strongly close** if*
$$
|t_2 - t_1| \le \varepsilon^\alpha, \qquad |v_{e_2} - v_{e_1}| \le \varepsilon^\gamma. \tag{2.9}
$$
*Then, uniformly in all previously exposed lines and times:*
1. *(Free primitive pair): A primitive pair satisfying (2.9), cut freely as one piece, has mass at most*
   $$
   C_d R^{C_d} \mu \, \varepsilon^{\alpha + d\gamma} = C_d R^{C_d} \varepsilon^{\alpha + d\gamma - (d-1)}. \tag{2.10}
   $$
2. *(Conditional $\{33A\}$ bound): In the absence of every strongly close primitive pair, each type-A pair used by a cutting sequence has conditional mass at most $C_d R^{C_d} \varepsilon^{\delta_0} |\log \varepsilon|$ (or splits into a neutral $\{2\}$ piece and a $\{3\}$ singleton with this same bound), where*
   $$
   \delta_0 := \min\left\{\frac{1 - \alpha}{2},\; \alpha - \gamma,\; \alpha\right\} > 0. \tag{2.11}
   $$

*Proof.* For (1), parameterize the free two-contact tree by one collision position, two incident velocities at the first contact, the independent third-particle incident velocity at the second contact, two normals in $\mathbb{S}^{d-1}$, and two times. The activity prefactor is $\mu = \varepsilon^{-(d-1)}$. Conditional on the first contact, $t_2$ lies in an interval of length $\le 2\varepsilon^\alpha$, and the third velocity lies in a $d$-dimensional ball of radius $\varepsilon^\gamma$ of volume $\omega_d \varepsilon^{d\gamma}$. All remaining localized volumes and fluxes contribute at most $C_d R^{C_d}$, yielding (2.10).

For (2), reverse local time if needed so the first contact is cut as $\{3\}$ with free parameters $(t_1, \omega, w) \in \mathbb{R} \times \mathbb{S}^{d-1} \times \mathbb{R}^d$ and the second as $\{2\}$ (mass $\le 1$). Denote the two fixed-end velocities by $u, v$, their affine positions by $q_1(t), q_2(t)$, and the shared bond velocity by $z$. The two contact equations yield
$$
(t_2 - t_1)(z - v) = q_2(t_1) - q_1(t_1) + O(\varepsilon). \tag{2.12}
$$
We consider three exhaustive regimes:
- **Regime A ($t_2 - t_1 > \varepsilon^\alpha$):** At fixed $t_1$, (2.12) forces $z - v$ into a bounded 1D $h$-tube $T_h = \{y \in \mathbb{R}^d : |y| \le 2R, \, \operatorname{dist}(y, \mathbb{R} e_L) \le h\}$ of width $h = C\varepsilon^{1-\alpha}$ around a unit direction $e_L \in \mathbb{S}^{d-1}$ (or into an $h$-ball if $q_2(t_1) = q_1(t_1)$). Up to signs, the bond velocity $z$ takes one of three forms:
  1. $z = w$: For fixed $\omega$, $\operatorname{Vol}_d(T_h) \le C_d R h^{d-1} \le C_d R h$.
  2. $z = P_{\omega^\perp} w + (u \cdot \omega)\omega$: Write $w = s\omega + w_\perp$ ($s \in [-R, R]$, $w_\perp \in \omega^\perp$). The vector $z$ lies in the affine hyperplane $H_\omega = \{z : z \cdot \omega = u \cdot \omega\}$. Decomposing $z - v = \lambda e_L + y_\perp$ ($y_\perp \perp e_L$, $|y_\perp| \le h$), taking the dot product with $\omega$ forces $|\lambda (\omega \cdot e_L) - ((u-v)\cdot\omega - y_\perp\cdot\omega)| \le 0$, so $\lambda$ lies in an interval of length $\le \min(4R, 2h/|\omega\cdot e_L|)$, while the remaining $d - 2$ orthogonal directions inside $H_\omega$ have $(d-2)$-volume $\le C_d h^{d-2}$. Hence
     $$
     \int_{\mathbb{S}^{d-1}} \operatorname{Vol}_{d-1}(H_\omega \cap T_h)\, d\omega \le C_d h^{d-2} \int_{\mathbb{S}^{d-1}} \min\left(R, \frac{h}{|\omega \cdot e_L|}\right) d\omega.
     $$
     Writing $\omega \cdot e_L = \cos\theta$, for $d = 2$ we compute explicitly
     $$
     \int_0^\pi \min\left(R, \frac{h}{|\cos\theta|}\right) d\theta = 2R \arcsin\frac{h}{R} + 2h \log\left(\frac{R}{h} + \sqrt{\frac{R^2}{h^2} - 1}\right) \le C h \bigl(1 + \log(R/h)\bigr),
     $$
     and for $d \ge 3$ the same bound yields $C_d h^{d-1}(1 + \log(R/h)) \le C_d R h^{d-2}$. Multiplying by the longitudinal $s$-interval length $2R$ gives $\le C_d R^2 h |\log \varepsilon|$.
  3. $z = u + s\omega$, $s = (w - u)\cdot\omega$: Integrating the $(d-1)$ tangential coordinates of $w \in \omega^\perp$ costs $C_d R^{d-1}$. For the remaining integral $\int_{\mathbb{S}^{d-1}} \int_{-2R}^{2R} \mathbf{1}_{u + s\omega \in T_h}\, ds \, d\omega$, split at $|s| \le \rho$ versus $|s| > \rho$:
     - Inside $|s| \le \rho$, the integral is at most $2 \sigma_{d-1} \rho$.
     - Outside $|s| > \rho$, changing to polar coordinates $z = u + s\omega$ gives $ds\,d\omega = 2|z - u|^{-(d-1)} dz \le 2\rho^{-(d-1)} dz$, so the integral is at most $2 \rho^{-(d-1)} \operatorname{Vol}_d(T_h) \le C_d R (h/\rho)^{d-1}$.
     Choosing $\rho = h^{(d-1)/d}$ balances both terms at $C_d R h^{(d-1)/d} \le C_d R h^{1/2} = C_d R \varepsilon^{(1-\alpha)/2}$ (since $(d-1)/d \ge 1/2$ for all $d \ge 2$).

  Combining all three cases gives $\le C_d R^{C_d} \varepsilon^{(1-\alpha)/2} |\log \varepsilon|$.
- **Regime B ($t_2 - t_1 \le \varepsilon^\alpha$ and $|u - v| > \varepsilon^\gamma$):** Since $\alpha < 1$, (2.12) gives $|q_2(t_1) - q_1(t_1)| \le C R \varepsilon^\alpha$. Because $\frac{d}{dt_1}(q_2(t_1) - q_1(t_1)) = v - u$, the time $t_1$ lies in an interval of length $\le 2CR \varepsilon^\alpha / |v - u| \le 2CR \varepsilon^{\alpha - \gamma}$.
- **Regime C ($t_2 - t_1 \le \varepsilon^\alpha$ and $|u - v| \le \varepsilon^\gamma$):** Since no strongly close primitive pair exists, the pair is non-primitive, so as in [OAI26, Lemma 7.7], a directed chain between its two vertices contains an already-exposed intermediate vertex with time $t_* \in (t_1, t_2)$. Thus $|t_1 - t_*| \le \varepsilon^\alpha$, and splitting the pair into a $\{3\}$ singleton (gaining $\varepsilon^\alpha$) and a $\{2\}$ singleton (mass $\le 1$) gives $\le C_d R^{C_d} \varepsilon^\alpha$. $\square$

**Proposition 2.5 (Cutoff probability bound in all $d \ge 2$ and uniform centering transfer in $d \in \{2, 3, 4\}$).** *Fix $d \ge 2$. Choose the adjacent-pair exponents $(\alpha_d, \gamma_d)$, primitive-pair exponent $E_{\mathrm{prim}}(d) := \alpha_d + d\gamma_d - (d - 1)$, amplified-cut target $K_{\mathrm{tar}}(d)$, and final cutoff rate $\kappa_d$ as:*
- *$d = 2$: $\alpha_2 = \frac{9}{10}$, $\gamma_2 = \frac{4}{5}$, $E_{\mathrm{prim}}(2) = \frac{3}{2}$, $K_{\mathrm{tar}}(2) = \frac{5}{4}$, $\kappa_2 = \frac{21}{20}$ (so $\frac{1}{2} < \kappa_2 < K_{\mathrm{tar}}(2) < E_{\mathrm{prim}}(2)$);*
- *$d = 3$: $\alpha_3 = \frac{9}{10}$, $\gamma_3 = \frac{4}{5}$, $E_{\mathrm{prim}}(3) = \frac{13}{10}$, $K_{\mathrm{tar}}(3) = \frac{6}{5}$, $\kappa_3 = \frac{21}{20}$ (so $1 < \kappa_3 < K_{\mathrm{tar}}(3) < E_{\mathrm{prim}}(3)$);*
- *$d = 4$: $\alpha_4 = \frac{19}{20}$, $\gamma_4 = \frac{9}{10}$, $E_{\mathrm{prim}}(4) = \frac{31}{20} = \frac{124}{80}$, $K_{\mathrm{tar}}(4) = \frac{123}{80}$, $\kappa_4 = \frac{61}{40} = \frac{122}{80}$ (so $\frac{3}{2} < \kappa_4 < K_{\mathrm{tar}}(4) < E_{\mathrm{prim}}(4)$);*
- *$d \ge 5$: $\alpha_d = 1 - \frac{1}{100 d}$, $\gamma_d = 1 - \frac{2}{100 d}$, $E_{\mathrm{prim}}(d) = 2 - \frac{2d+1}{100 d} \ge \frac{989}{500}$, $K_{\mathrm{tar}}(d) = \frac{197}{100}$, $\kappa_d = \frac{39}{20} = \frac{195}{100}$ (so $\kappa_d < K_{\mathrm{tar}}(d) < E_{\mathrm{prim}}(d) < 2 \le \frac{d-1}{2}$).*

*Then for $\Gamma \ge \Gamma_0(d)$ and $L \ge L_0(d, \Gamma, f_0, f, T, \beta)$, the event $E_\varepsilon := \{\text{the coupled true and pasted trajectories differ at some time in } [0, T]\}$ satisfies (1.12):*
$$
\mathbb{P}_\varepsilon(E_\varepsilon) \le C \varepsilon^{\kappa_d}, \qquad \kappa_2 = \kappa_3 = \frac{21}{20}, \quad \kappa_4 = \frac{61}{40}, \quad \kappa_d = \frac{39}{20} \;\; (d \ge 5). \tag{2.13}
$$
*In particular, for $d \in \{2, 3, 4\}$ we have $\kappa_d > \frac{d-1}{2}$, and for every $\phi \in C_c^\infty(\mathbb{R}^{2d})$ there exists $\tilde{\eta}_d > 0$ such that*
$$
\sup_{t \in [0, T]} \sqrt{\mu} \Bigl| \mathbb{E}_\varepsilon \pi^\varepsilon_t(\phi) - \mathbb{E}_\varepsilon \pi^{\varepsilon, \mathrm{p}}_t(\phi) \Bigr| \le C_d \|\phi\|_\infty \varepsilon^{\tilde{\eta}_d} \longrightarrow 0 \qquad (\varepsilon \downarrow 0). \tag{2.14}
$$

*Proof.* Every step of [OAI26, Section 7] adapts directly to general $d \ge 2$ with the strictly separated targets $\kappa_d < K_{\mathrm{tar}}(d) < E_{\mathrm{prim}}(d)$:
1. **Local conditional kernels ([OAI26, Lemma 7.3]) and pure-collision cutting alternatives ([OAI26, Proposition 7.5]):** Both are imported from [DHM, Propositions 9.1–9.3 and Section 15], which hold in $\mathbb{R}^d$ for all $d \ge 2$ with $\upsilon = 3^{-d-1} < 1/(6d)$.
2. **Amplified gain ([OAI26, Lemma 7.8]):** Set $\delta_d := \frac{1}{2}\min(\upsilon, \delta_0(d)) > 0$, where $\delta_0(d) = \min(\frac{1-\alpha_d}{2}, \alpha_d - \gamma_d, \alpha_d) > 0$ equals $\frac{1}{20}$ ($d = 2, 3$), $\frac{1}{40}$ ($d = 4$), and $\frac{1}{200 d}$ ($d \ge 5$). Because $\delta_d \le \delta_0(d)/2$, the logarithmic factor in Lemma 2.4(2) satisfies $\varepsilon^{\delta_0(d)}|\log\varepsilon| \le \varepsilon^{\delta_d}$ for all sufficiently small $\varepsilon > 0$.
   - In the first alternative (a strongly close primitive pair cut freely and finished by neutral completion [OAI26, Lemma 7.6]), Lemma 2.4(1) yields mass $\le C_d R^{C_d} \varepsilon^{E_{\mathrm{prim}}(d)} \le C_d R^{C_d} \varepsilon^{K_{\mathrm{tar}}(d)}$ with **strict** primitive-pair margin $E_{\mathrm{prim}}(d) - K_{\mathrm{tar}}(d)$ equal to $\frac{1}{4}$ ($d=2$), $\frac{1}{10}$ ($d=3$), $\frac{1}{80}$ ($d=4$), and $\frac{d-1}{100 d} \ge \frac{1}{125}$ ($d \ge 5$).
   - In the complementary alternative (no strongly close primitive pair), each type-$\{4\}$ singleton costs $\mu = \varepsilon^{-(d-1)}$, so we choose $D = \lceil (K_{\mathrm{tar}}(d) + d)/\delta_d \rceil$, $B = (10 K_{\mathrm{tar}}(d) + 100 d)/\delta_d$, $R_0 = (105 + 10(K_{\mathrm{tar}}(d) + d)/\delta_d)(1 + 2B)$, and $\kappa_{j+1} > \kappa_j + 40(1 + G(\lceil R_0 \kappa_j \rceil))$, with $\Gamma_0(d) \ge \kappa_D$. All remaining branches of [OAI26, Lemma 7.8] then satisfy $\delta_d g - (d-1) s_4 \ge K_{\mathrm{tar}}(d)$.
3. **Simultaneous ordinary parameter integration and logarithmic-loss absorption ([OAI26, Lemmas 7.9–7.12]):** In Lemma 7.10, with $m = d q$ and $\|A(\omega)\|_{\mathrm{HS}}^2 \le d q$, the ball-volume bound yields $2^{m/2} \operatorname{vol}(B_m(1)) \det(I_m + P A A^T)^{1/2} \le (C_d \sqrt{1 + P/q})^{dq}$. In Lemma 7.12, the energy-bin integrand becomes $e^{-c P} (P/q)^{q/2} (1 + P/q)^{dq/2} \le C_d^q e^{-c P/2}$ since $\sup_{x \ge 0} x^{1/2}(1+x)^{d/2} e^{-cx/2} < \infty$. Choosing $L$ so $C_1 C_d \tau \sqrt{L} < 1/2$ sums the geometric series over $b$ and yields $\mathbb{P}_\varepsilon(E_\varepsilon) \le C_d |\log \varepsilon|^{C_*} \varepsilon^{K_{\mathrm{tar}}(d)}$. Because the log-loss margin $K_{\mathrm{tar}}(d) - \kappa_d > 0$ is **strictly positive** in every dimension — specifically $\frac{1}{5}$ ($d=2$), $\frac{3}{20}$ ($d=3$), $\frac{1}{80}$ ($d=4$), and $\frac{1}{50}$ ($d \ge 5$) — absorbing $|\log \varepsilon|^{C_*}$ yields (2.13) for all sufficiently small $\varepsilon > 0$.
4. **Uniform centering transfer (2.14) for $d \in \{2, 3, 4\}$:** On $E_\varepsilon^c$, the true and pasted trajectories coincide at every $t \in [0, T]$. Since both dynamics preserve $N$, for every $t \in [0, T]$ we have the pointwise-in-$t$ bound
   $$
   \bigl|\pi^\varepsilon_t(\phi) - \pi^{\varepsilon, \mathrm{p}}_t(\phi)\bigr| \le 2 \|\phi\|_\infty \frac{N}{\mu} \mathbf{1}_{E_\varepsilon}.
   $$
   Applying Hölder's inequality with integer $p > \kappa_d / (\kappa_d - \frac{d-1}{2})$ and Proposition 2.1(1) gives
   $$
   \sup_{t \in [0, T]} \sqrt{\mu} \bigl| \mathbb{E}_\varepsilon \pi^\varepsilon_t(\phi) - \mathbb{E}_\varepsilon \pi^{\varepsilon, \mathrm{p}}_t(\phi) \bigr| \le 2 \|\phi\|_\infty \sqrt{\mu} \bigl(\mathbb{E}_\varepsilon(N/\mu)^p\bigr)^{1/p} \mathbb{P}_\varepsilon(E_\varepsilon)^{1 - 1/p} \le C_{d,p} \|\phi\|_\infty \varepsilon^{-\frac{d-1}{2} + \kappa_d(1 - 1/p)}.
   $$
   Using the exact stated cutoff rates $\kappa_2 = \frac{21}{20}$, $\kappa_3 = \frac{21}{20}$, and $\kappa_4 = \frac{61}{40}$, the exact minimal integer Hölder powers $p > \kappa_d / (\kappa_d - \frac{d-1}{2})$ are:
   - $d = 2$: $p > \frac{21}{11} \implies$ taking $p_2 = 3$ (even $p_2 = 2$ gives $\frac{1}{40} > 0$) yields $\tilde{\eta}_2 = -\frac{1}{2} + \frac{21}{20}\cdot\frac{2}{3} = \frac{1}{5} > 0$;
   - $d = 3$: $p > 21 \implies$ taking $p_3 = 22$ yields $\tilde{\eta}_3 = -1 + \frac{21}{20}\cdot\frac{21}{22} = \frac{1}{440} > 0$ (whereas $p = 8$ would give $-1 + \frac{21}{20}\cdot\frac{7}{8} = -\frac{13}{160} < 0$);
   - $d = 4$: $p > 61 \implies$ taking $p_4 = 62$ yields $\tilde{\eta}_4 = -\frac{3}{2} + \frac{61}{40}\cdot\frac{61}{62} = \frac{1}{2480} > 0$. $\square$

---

## 3. Uniform Sup-Norm Coupling Reduction to the Pasted Dynamics

**Lemma 3.1 (Path-space coupling reduction).** *Fix $d \in \{2, 3, 4\}$ and $\phi \in C_c^\infty(\mathbb{R}^{2d})$. Couple the true and pasted dynamics on the same initial configuration (1.6). On the complement $E_\varepsilon^c$,*
$$
\sup_{t \in [0, T]} \bigl| \zeta^\varepsilon_t(\phi) - \zeta^{\varepsilon, \mathrm{p}}_t(\phi) \bigr| \le C_d \|\phi\|_\infty \varepsilon^{\tilde{\eta}_d} \longrightarrow 0. \tag{3.1}
$$
*Consequently, for every $\eta > 0$ and $\delta > 0$,*
$$
\mathbb{P}_\varepsilon\left( \sup_{|t - s| \le \delta} \bigl| \zeta^\varepsilon_t(\phi) - \zeta^\varepsilon_s(\phi) \bigr| \ge \eta \right) \le \mathbb{P}_\varepsilon(E_\varepsilon) + \mathbb{P}_\varepsilon\left( \sup_{|t - s| \le \delta} \bigl| \zeta^{\varepsilon, \mathrm{p}}_t(\phi) - \zeta^{\varepsilon, \mathrm{p}}_s(\phi) \bigr| \ge \frac{\eta}{2} \right) \tag{3.2}
$$
*for all sufficiently small $\varepsilon > 0$. In particular, proving the uniform small-time oscillation bound (1.11) for $\zeta^{\varepsilon, \mathrm{p}}_\cdot(\phi)$ implies (1.11) for $\zeta^\varepsilon_\cdot(\phi)$, and for all $d \ge 2$ implies (1.11) and $J_1$ convergence for the pasted-centered true process $\widetilde{\zeta}^\varepsilon_\cdot(\phi)$.*

*Proof.* On $E_\varepsilon^c$, $\pi^\varepsilon_t(\phi) = \pi^{\varepsilon, \mathrm{p}}_t(\phi)$ simultaneously for all $t \in [0, T]$, so $|\zeta^\varepsilon_t(\phi) - \zeta^{\varepsilon, \mathrm{p}}_t(\phi)| = \sqrt{\mu}|\mathbb{E}_\varepsilon \pi^\varepsilon_t(\phi) - \mathbb{E}_\varepsilon \pi^{\varepsilon, \mathrm{p}}_t(\phi)|$. Taking $\sup_{t \in [0, T]}$ and applying (2.14) proves (3.1). For $2 C_d \|\phi\|_\infty \varepsilon^{\tilde{\eta}_d} \le \eta/2$, the triangle inequality gives (3.2). For the pasted-centered true process $\widetilde{\zeta}^\varepsilon_t(\phi)$ in any $d \ge 2$, $\widetilde{\zeta}^\varepsilon_t(\phi) = \zeta^{\varepsilon, \mathrm{p}}_t(\phi)$ identically on $E_\varepsilon^c$ with $\mathbb{P}_\varepsilon(E_\varepsilon) \le C \varepsilon^{\kappa_d} \to 0$. $\square$

---

## 4. Reverse-Chronological Merger Coordinates and Uniform Fourth-Moment Increment Bound

We now establish the core analytic estimate for tightness on the pasted dynamics in **all dimensions $d \ge 2$**: a uniform 4th-moment increment bound valid across the entire regular Boltzmann interval $[0, T]$, including all cyclic diagrams and initial cumulants.

### 4.1. Exact time-simplex identities

**Lemma 4.1 (Exact 1-merger and 2-merger simplex identities).** *Let $\tau > 0$ and let $[u, v] \subseteq [0, \tau]$ have length $h = v - u$. Write $\Delta_a(\tau) := \{(t_1, \dots, t_a) \in \mathbb{R}^a : 0 < t_1 < \dots < t_a < \tau\}$, which has volume $\tau^a / a!$. Then:*
1. *For every integer $a \ge 1$,*
   $$
   \sum_{k=1}^a \operatorname{Vol}\bigl\{ \mathbf{t} \in \Delta_a(\tau) : t_k \in [u, v] \bigr\} = \frac{a \, h}{\tau} \cdot \frac{\tau^a}{a!}. \tag{4.1}
   $$
2. *For every integer $a \ge 2$,*
   $$
   \sum_{1 \le k_1 < k_2 \le a} \operatorname{Vol}\bigl\{ \mathbf{t} \in \Delta_a(\tau) : t_{k_1}, t_{k_2} \in [u, v] \bigr\} = \binom{a}{2} \frac{h^2}{\tau^2} \cdot \frac{\tau^a}{a!}. \tag{4.2}
   $$

*Proof.* For (1), fixing $t_k = x \in [u, v]$, the $k - 1$ times in $(0, x)$ and $a - k$ times in $(x, \tau)$ have combined volume $\frac{x^{k-1}}{(k-1)!}\frac{(\tau - x)^{a-k}}{(a-k)!}$. Summing over $k = 1, \dots, a$ yields $\frac{(x + (\tau - x))^{a-1}}{(a-1)!} = \frac{\tau^{a-1}}{(a-1)!}$ by the binomial theorem; integrating $x$ over $[u, v]$ gives $h \frac{\tau^{a-1}}{(a-1)!} = \frac{a h}{\tau} \frac{\tau^a}{a!}$.

For (2), fixing $t_{k_1} = x$ and $t_{k_2} = y$ with $u < x < y < v$, the remaining $a - 2$ ordered times in $(0, x)$, $(x, y)$, and $(y, \tau)$ have combined volume $\frac{x^{k_1-1}}{(k_1-1)!} \frac{(y-x)^{k_2-k_1-1}}{(k_2-k_1-1)!} \frac{(\tau-y)^{a-k_2}}{(a-k_2)!}$. Summing over all $1 \le k_1 < k_2 \le a$ yields $\frac{(x + (y-x) + (\tau - y))^{a-2}}{(a-2)!} = \frac{\tau^{a-2}}{(a-2)!}$ by the trinomial theorem. Integrating over $u < x < y < v$ gives $\frac{h^2}{2} \frac{\tau^{a-2}}{(a-2)!} = \binom{a}{2} \frac{h^2}{\tau^2} \frac{\tau^a}{a!}$. $\square$

### 4.2. Reverse-chronological merger coordinates (separate C vs. O coarea, line termination interfaces, and initial links)

Consider a retained layered C/O diagram of complexity $\rho \le K$ on the interval $[0, t]$ (where $t \in ((L' - 1)\tau, L'\tau]$, $1 \le L' \le L$, using the partial-slab expansion of Proposition 2.3(2)), with $h$ designated top roots at time $t$, $m$ distinct particle lines, $c = 1$ global connected component, $p$ physical initial links from (2.2), and $e_i$ contacts in slab $i$. Each particle line $\ell \in \{1, \dots, m\}$ is born at some slab bottom interface $t^{\mathrm{birth}}_\ell \in \{0, \tau, \dots, (L'-1)\tau\}$ (with velocity $v^{\mathrm{birth}}_\ell$ and birth input $g_{i-1}$ or $f_0$) and terminates at its own termination interface $t^{\mathrm{term}}_\ell \in \{\tau, 2\tau, \dots, (L'-1)\tau, t\}$ (with velocity $v^{\mathrm{term}}_\ell$; in particular $t^{\mathrm{term}}_\ell = t$ for every designated top root).

**Lemma 4.2 (Backward coarea parametrization for C and O contacts, line terminations, and time-localized summable majorant).** *Process the diagram's contacts in **decreasing** time order from $t$ down to $0$, introducing each line $\ell$ into the active set at its termination interface $t^{\mathrm{term}}_\ell$ and processing the $p$ physical initial links last (at time $0$). Call a contact a **reverse-merger** if its two particle lines belong to distinct components immediately before it is processed (going backwards in time), and **reverse-redundant** otherwise. Let $a^{\mathrm{rev}}_i$ be the number of reverse-mergers in slab $i$, $p_{\mathrm{rev}} \le p$ the number of physical initial links that merge distinct reverse-chronological components at $t = 0$, and $r_{\mathrm{rev}}$ the number of reverse-redundant dynamic contacts. Then:*
1. *Exact counts:* $\sum_{i=1}^{L'} a^{\mathrm{rev}}_i + p_{\mathrm{rev}} = m - c$, $a^{\mathrm{rev}}_i \le n_i$, $\sum_{i=1}^{L'} (n_i - a^{\mathrm{rev}}_i) = q + c + p_{\mathrm{rev}} \le C_K$, and $r_{\mathrm{rev}} \le r \le C_K$.
2. *Exact backward coarea parametrization (separate C and O rules, line terminations, and initial links):* *Away from a null set, the positive diagram integral in the geometric-normal convention [OAI26, eqs. (3.6)–(3.8)] ($\omega = (X_1(t_a) - X_2(t_a))/\varepsilon$, $u = v_1 - v_2$, $b = [-u \cdot \omega]_+$) is parameterized by:*
   - *the $m$ terminal velocities $v^{\mathrm{term}}_1, \dots, v^{\mathrm{term}}_m \in \mathbb{R}^d$ (evaluated at each line's own termination interface $t^{\mathrm{term}}_\ell$), satisfying the exact total-energy identity*
     $$
     E_0 := \sum_{\ell=1}^m |v^{\mathrm{birth}}_\ell|^2 = \sum_{\ell=1}^m |v^{\mathrm{term}}_\ell|^2, \tag{4.3}
     $$
   - *one free global translation $X_C \in \mathbb{R}^d$ per global component ($1 \le C \le c$),*
   - *for each dynamic **C reverse-merger** $a$ with outgoing velocities $(v_{1'}, v_{2'})$ and $u' := v_{1'} - v_{2'}$: $(t_a, \omega_a) \in \mathbb{R} \times \mathbb{S}^{d-1}$ on the **backward-incoming (forward-exiting)** hemisphere $u' \cdot \omega_a > 0$, with positional Jacobian $\varepsilon^{d-1}[u' \cdot \omega_a]_+ \, dt_a \, d\omega_a$ and backward elastic scattering $(v_1, v_2) = (v_{1'} - (u'\cdot\omega_a)\omega_a, v_{2'} + (u'\cdot\omega_a)\omega_a)$,*
   - *for each dynamic **O reverse-merger** $a$ with $u' := v_{1'} - v_{2'} = u$: $(t_a, \omega_a) \in \mathbb{R} \times \mathbb{S}^{d-1}$ on the **backward-outgoing (forward-entering)** hemisphere $u' \cdot \omega_a < 0$, with positional Jacobian $\varepsilon^{d-1}[-u' \cdot \omega_a]_+ \, dt_a \, d\omega_a$ and identity velocity map $(v_1, v_2) = (v_{1'}, v_{2'})$,*
   - *at each **reverse-redundant C contact** (resp. **reverse-redundant O contact**): zero free parameters, with exact indicator $\mathbf{1}\{\text{unique forward-exiting / backward-incoming crossing } u'\cdot\omega > 0 \text{ in } I\} \le 1$ (resp. $\mathbf{1}\{\text{unique forward-entering / backward-outgoing crossing } u'\cdot\omega < 0 \text{ in } I\} \le 1$),*
   - *at each **reverse initial merger** at $t = 0$: one vector $w_{uv} \in B_{R_{K,D}\varepsilon}(0)$ (Jacobian $1$, volume $\omega_d R_{K,D}^d \varepsilon^d$), and at each **reverse-redundant initial link**: indicator $\mathbf{1}_{|X_u(0) - X_v(0)| \le R_{K,D}\varepsilon} \le 1$.*

   *The net activity–Jacobian prefactor is*
   $$
   \mu^{m-h} \varepsilon^{(d-1)\sum_i a^{\mathrm{rev}}_i} \varepsilon^{d p_{\mathrm{rev}}} = \mu^{c-h} \varepsilon^{p_{\mathrm{rev}}} \le \mu^{c-h}. \tag{4.4}
   $$
3. *(Time-localized summable majorant):* *Let $I = [s, t] \subseteq [0, t]$ have length $h_I = t - s$. Among all connected retained diagrams of complexity $\rho \le K$ on $[0, t]$,*
   - *the summed absolute measure of diagrams having **at least one reverse-merger in $I$** is bounded by $C_{K, h, L, d} \, \mu^{1-h} \, h_I$;*
   - *the summed absolute measure of diagrams having **at least two distinct reverse-mergers in $I$** is bounded by $C_{K, h, L, d} \, \mu^{1-h} \, h_I^2$.*

*Proof.* (1) The spanning forest built by reverse-mergers followed by reverse initial mergers spans the same $m$ vertices and $c$ connected components as the forward spanning forest, so $\sum_i a^{\mathrm{rev}}_i + p_{\mathrm{rev}} = m - c$. The reverse-mergers in slab $i$ form a forest on its $n_i$ lines, so $a^{\mathrm{rev}}_i \le n_i$, and $\sum_i (n_i - a^{\mathrm{rev}}_i) = (m + q) - (m - c - p_{\mathrm{rev}}) = q + c + p_{\mathrm{rev}} \le C_K$. Since every reverse-redundant dynamic contact is a non-tree edge of the full contact-plus-initial-link graph, $r_{\mathrm{rev}} \le (\sum_i e_i + p) - (m - c) = r \le C_K$.

(2) Fix the $m$ terminal velocities $(v^{\mathrm{term}}_1, \dots, v^{\mathrm{term}}_m) \in (\mathbb{R}^d)^m$. Each particle line $\ell$ enters the backward sweep at its termination interface $t^{\mathrm{term}}_\ell$ as an active singleton component with velocity $v^{\mathrm{term}}_\ell$ and an independent affine translation $X_\ell \in \mathbb{R}^d$, and leaves the active set upon reaching its birth interface $t^{\mathrm{birth}}_\ell$ (where its birth velocity $v^{\mathrm{birth}}_\ell$ and birth position $X_\ell(t^{\mathrm{birth}}_\ell)$ are fixed up to the remaining free translation of its current component). Because elastic C-scattering conserves $|v_1|^2 + |v_2|^2 = |v_{1'}|^2 + |v_{2'}|^2$, O-contacts leave velocities unchanged, and continuing lines preserve velocity across slab interfaces, summing $|v^{\mathrm{term}}_\ell|^2 - |v^{\mathrm{birth}}_\ell|^2$ over all $m$ lines telescopes to (4.3). Moreover, at every intermediate time $s \in [0, t]$, the total kinetic energy of all lines active at $s$ is $\sum_{\ell \text{ active at } s} |v_\ell(s)|^2 \le \sum_{\ell : t^{\mathrm{term}}_\ell \ge s} |v^{\mathrm{term}}_\ell|^2 \le E_0$ (as lines born at times $> s$ only discard nonnegative $|v^{\mathrm{birth}}_\ell|^2$).

Now check the coarea measure [OAI26, eqs. (3.6)–(3.7)] separately for C and O contacts in the geometric-normal convention $\omega = (X_1(t_a) - X_2(t_a))/\varepsilon$, $u = v_1 - v_2$, $u' = v_{1'} - v_{2'}$, $b = [-u \cdot \omega]_+$:
- **Scattering C contact (eq. (3.6)):** Since $v_{1'} = v_1 - (u\cdot\omega)\omega$ and $v_{2'} = v_2 + (u\cdot\omega)\omega$, we have $u' = u - 2(u\cdot\omega)\omega$, whence $u' \cdot \omega = -u \cdot \omega$ and $b = [-u \cdot \omega]_+ = [u' \cdot \omega]_+$. Equivalently, reversing time sends $u' \mapsto -u'$ so a C contact is **backward-incoming** ($u' \cdot \omega > 0$, i.e., particles $1', 2'$ separate after $t_a$ and approach the $\varepsilon$-sphere from outside as time runs backwards), with inverse reflection $(v_1, v_2) = (v_{1'} - (u'\cdot\omega)\omega, v_{2'} + (u'\cdot\omega)\omega)$ of Jacobian determinant $1$.
- **Nonscattering O contact (eq. (3.7)):** Here $v_{1'} = v_1$ and $v_{2'} = v_2$, so $u' = u$ and $u' \cdot \omega = u \cdot \omega$ (in particular, when $u \cdot \omega = -1$, forward incoming flux is $b = 1$ whereas reversed incoming flux $[-(-u')\cdot\omega]_+ = [u'\cdot\omega]_+ = 0$). Instead, $b = [-u \cdot \omega]_+ = [-u' \cdot \omega]_+$, meaning that as time runs backwards through $t_a$, the two particles start inside the overlap ball $|X_{1'} - X_{2'}| < \varepsilon$ immediately after $t_a$ and perform a **backward-outgoing** crossing of the $\varepsilon$-sphere with $u' \cdot \omega < 0$ (exit from $|X_{1'} - X_{2'}| < \varepsilon$ to $> \varepsilon$ in backward time).

Proceeding in decreasing time order from $t$ down to $0$:
- At a **reverse-merger** $a$ joining two distinct active backward groups with free translations $X_1, X_2$, the contact condition on their outgoing segments $1', 2'$ is $X_1 - X_2 = -d_{\mathrm{out}}(t_a) + \varepsilon\omega_a$, where $\dot{d}_{\mathrm{out}} = u'$. The map $(t_a, \omega_a) \mapsto X_1 - X_2$ has absolute Jacobian $\varepsilon^{d-1}|u'\cdot\omega_a|$, which combines with the indicator of $b > 0$ to yield $\varepsilon^{d-1}[u'\cdot\omega_a]_+\,dt_a\,d\omega_a$ for a C reverse-merger and $\varepsilon^{d-1}[-u'\cdot\omega_a]_+\,dt_a\,d\omega_a$ for an O reverse-merger (in both cases bounded by $\varepsilon^{d-1}|u'|$), merging the two groups to one common free translation.
- At a **reverse-redundant contact** $a$ between two lines already in the same backward group, their relative flight $r(s) := X_{1'}(s) - X_{2'}(s) = d_0 + s u'$ on the common segment interval $I$ is already fixed independently of the group's remaining global translation. Because $s \mapsto |r(s)|^2$ is strictly convex (for $u' \neq 0$), the sphere $|r(s)| = \varepsilon$ has at most one forward-exiting (backward-incoming) crossing $\frac{d}{ds}|r(s)| = u'\cdot\omega > 0$ and at most one forward-entering (backward-outgoing) crossing $\frac{d}{ds}|r(s)| = u'\cdot\omega < 0$. Integrating the 1D delta measure along $I$ gives exact cancellation of $|\frac{d}{ds}|r(s)|| = |u'\cdot\omega|$ against $b$:
  $$
  \int_I \delta(|r(s)| - \varepsilon)\,[u'\cdot r(s)/\varepsilon]_+\,ds = \mathbf{1}\{\text{backward-incoming C crossing in } I\} \le 1,
  $$
  $$
  \int_I \delta(|r(s)| - \varepsilon)\,[-u'\cdot r(s)/\varepsilon]_+\,ds = \mathbf{1}\{\text{backward-outgoing O crossing in } I\} \le 1,
  $$
  determining $(t_a, \omega_a)$ and the backward velocities uniquely on the crossing branch and giving weight $0$ otherwise.
- Finally, at time $0$, each of the $p_{\mathrm{rev}}$ **reverse initial mergers** $(u, v)$ joining distinct backward components parameterizes the relative translation $X_{G_u} - X_{G_v}$ by $w_{uv} := X_u(0) - X_v(0) \in B_{R_{K,D}\varepsilon}(0)$ (unit Jacobian, volume $\omega_d R_{K,D}^d \varepsilon^d$), while each of the $p - p_{\mathrm{rev}}$ **reverse-redundant initial links** has fixed $X_u(0) - X_v(0)$ and indicator $\mathbf{1}_{|X_u(0)-X_v(0)| \le R_{K,D}\varepsilon} \le 1$.

Every step depends only on coordinates fixed at later times in the backward sweep, so the full change of variables is triangular with multiplicity $\le 1$ on each prescribed branch and leaves exactly $c = m - \sum_i a^{\mathrm{rev}}_i - p_{\mathrm{rev}}$ free global translations (including any component whose lines were all born above $t = 0$). Identity (4.4) follows from $\sum_i a^{\mathrm{rev}}_i + p_{\mathrm{rev}} = m - c$ exactly as in (2.8).

(3) Follow [OAI26, Lemmas 5.3–5.4] in the terminal-velocity coordinates $(v^{\mathrm{term}}_1, \dots, v^{\mathrm{term}}_m)$: for each global component, integrate one chosen birth input (whether born at $t = 0$ or at an interior interface $i\tau$) in its free global translation $X_C$ and take spatial suprema of the remaining birth inputs in that component; by the uniform Gaussian `Bol` envelope of Proposition 4.5 and (4.3), this yields $C_d^m e^{-b \sum_\ell |v^{\mathrm{birth}}_\ell|^2} = C_d^m e^{-b E_0} = C_d^m \prod_{\ell=1}^m e^{-b|v^{\mathrm{term}}_\ell|^2}$. The fresh-label factorial bound of [OAI26, Lemma 5.3] and the dyadic energy-bin tree-sum bound $\prod_i (n_i^{3/2} \sqrt{P})^{a^{\mathrm{rev}}_i}$ hold verbatim going backwards in time (since at each reverse-merger node — C or O — the flux is $\le |v_{1'} - v_{2'}|$, all later velocities and intervening reverse-redundant contacts are fixed, and total active energy is $\le E_0 \le P$).
- If at least one reverse-merger lies in $I = [s, t]$, let $h_i := |I \cap [(i-1)\tau, i\tau]|$ (with the partial top slab $L'$ replaced by $[(L'-1)\tau, t]$ of length $\sigma := t - (L'-1)\tau \in (0, \tau]$), so $\sum_{i=1}^{L'} h_i = h_I$. By Lemma 4.1(1), requiring at least one reverse-merger in a full slab $i_* < L'$ to fall in $I$ yields time volume $\frac{h_{i_*} \tau^{a^{\mathrm{rev}}_{i_*} - 1}}{(a^{\mathrm{rev}}_{i_*} - 1)!} = \frac{a^{\mathrm{rev}}_{i_*} h_{i_*}}{\tau} \frac{\tau^{a^{\mathrm{rev}}_{i_*}}}{a^{\mathrm{rev}}_{i_*}!} \le \frac{n h_{i_*}}{\tau} \frac{\tau^{a^{\mathrm{rev}}_{i_*}}}{a^{\mathrm{rev}}_{i_*}!}$; in the partial top slab $L'$ of length $\sigma \in (0, \tau]$ with $a := a^{\mathrm{rev}}_{L'} \ge 1$, Lemma 4.1(1) gives $\frac{h_{L'} \sigma^{a-1}}{(a-1)!} \le \frac{h_{L'} \tau^{a-1}}{(a-1)!} = \frac{a h_{L'}}{\tau} \frac{\tau^a}{a!}$ (an exact upper bound using $\sigma \le \tau$ that never divides by $\sigma$). Summing over $i_*$ multiplies the summable majorant [OAI26, eq. (5.10)] by $\frac{n h_I}{\tau}$. Since $C_d \tau \sqrt{L} < 1/2$, the extra linear factor $n$ is absorbed into the convergent series $\sum_n C_K (1 + n)^{d_K + 1} (C_d \tau \sqrt{L})^n < \infty$, yielding $C_{K, h, L, d} \, \mu^{1-h} \, h_I$.
- If at least two distinct reverse-mergers lie in $I$, either both lie in the same slab $i_*$ (multiplying that slab's time volume by $\binom{a^{\mathrm{rev}}_{i_*}}{2} \frac{h_{i_*}^2}{\tau^2} \le \frac{n^2 h_{i_*}^2}{\tau^2}$ by Lemma 4.1(2), where in the partial top slab $L'$ with $a := a^{\mathrm{rev}}_{L'} \ge 2$ we similarly bound $\frac{h_{L'}^2}{2}\frac{\sigma^{a-2}}{(a-2)!} \le \frac{h_{L'}^2}{2}\frac{\tau^{a-2}}{(a-2)!} = \binom{a}{2}\frac{h_{L'}^2}{\tau^2}\frac{\tau^a}{a!}$ without dividing by $\sigma$) or they lie in distinct slabs $i_1 < i_2$ (multiplying by $\frac{n^2 h_{i_1} h_{i_2}}{\tau^2}$ by Lemma 4.1(1) and the same partial-top-slab bound). Summing over all slab pairs yields at most $\frac{n^2}{\tau^2}(\sum_i h_i)^2 = \frac{n^2 h_I^2}{\tau^2}$, whose $n^2$ factor is again absorbed into the geometric series, yielding $C_{K, h, L, d} \, \mu^{1-h} \, h_I^2$. $\square$

### 4.3. Topological reverse-merger guarantees in $\mathbb{R}^d$

**Lemma 4.3 (Mandatory reverse-mergers from C-collisions in $I = [s, t]$).** *Consider any realizable hard-sphere C/O diagram on $[0, t]$ and any subinterval $I = [s, t]$ ending at the diagram's terminal time $t$. Then:*
1. *(One C-collision on a root $\implies$ $\ge 1$ reverse-merger in $I$): If a designated top-root line $p$ (so $t^{\mathrm{term}}_p = t$) undergoes at least one C-collision during $I$, then at least one reverse-merger occurs during $I$ (even if $I$ crosses interior slab interfaces).*
2. *(Two distinct C-collisions inside a single top slab $\implies$ $\ge 2$ reverse-mergers in $I$): If $I = [s, t]$ lies inside the single top partial slab $[(L'-1)\tau, t]$ (so no line terminates inside $(s, t)$) and the diagram contains at least two distinct C-collisions $c_1 \neq c_2$ during $I$, then at least two distinct reverse-mergers occur during $I$.*

*Proof.* (1) Because $p$ is a designated top root, it survives all the way to $t$ ($t^{\mathrm{term}}_p = t$) and has no line termination inside $[s, t]$. Since $p$ has a C-collision in $I$, it has a **very last** contact $a_{\mathrm{last}}$ (C or O) in $I$ before time $t$. Going backwards from time $t$, particle $p$ has zero contacts in $(t(a_{\mathrm{last}}), t]$, so immediately before $a_{\mathrm{last}}$ is processed, $\{p\}$ is an isolated singleton component. Therefore $a_{\mathrm{last}}$ necessarily merges $\{p\}$ with a distinct component, so $a_{\mathrm{last}}$ is a reverse-merger in $I$.

(2) Because $I \subseteq [(L'-1)\tau, t]$ contains no interior slab interface, every particle line active during $I$ terminates at $t$ and enters the backward sweep at time $t$ as a singleton component. Let $G_I$ be the multigraph on these lines whose edges are all contacts (C or O) occurring during $I$. Because the system evolves in $\mathbb{R}^d$ (whole space, not a torus), two hard spheres separating after an elastic C-collision move apart monotonically ($|X_u(r) - X_v(r)| > \varepsilon$ for all $r > t(c)$) and cannot undergo another incoming contact (C or O) without at least one of them first undergoing a velocity-changing C-collision with a third particle. Likewise, an O-contact passes straight through the $\varepsilon$-sphere and exits once without a second incoming contact. Consequently, any two distinct C-collisions $c_1 \neq c_2$ in $I$ cannot simply be parallel edges on an isolated 2-vertex component of $G_I$:
- if $c_1, c_2$ lie in the same connected component of $G_I$, that component contains at least $3$ distinct particle lines (either $c_1, c_2$ already involve $3$ distinct lines, or if they share the same pair $\{u, v\}$, some intervening C-collision in $I$ connects $u$ or $v$ to a third line $w$);
- if $c_1, c_2$ lie in distinct connected components of $G_I$, there are at least $2$ non-singleton components of sizes $\ge 2$ each.

In either case, letting $V_1, \dots, V_r$ be the connected components of $G_I$, we have $\sum_{j=1}^r (|V_j| - 1) \ge 2$. Since reverse-chronological processing starts at time $t$ with singleton components and processes all edges of $G_I$ during $I$, the number of reverse-mergers occurring in $I$ equals $\sum_{j=1}^r (|V_j| - 1) \ge 2$. $\square$

### 4.4. Uniform fourth-moment increment bound on the pasted dynamics

**Proposition 4.4 (Uniform 4th-moment increment bound for all $d \ge 2$).** *Fix $d \ge 2$, $\phi \in C_c^\infty(\mathbb{R}^{2d})$, and any accuracy exponent $P_0 > 0$ (we take $P_0 = 6d + 4$). There exists a constant $C_\phi < \infty$, independent of $s, t \in [0, T]$ and $\varepsilon \in (0, \varepsilon_0]$, such that for all $0 \le s < t \le T$,*
$$
\mathbb{E}_\varepsilon\Bigl[ \bigl(\zeta^{\varepsilon, \mathrm{p}}_t(\phi) - \zeta^{\varepsilon, \mathrm{p}}_s(\phi)\bigr)^4 \Bigr] \le C_\phi \left( (t - s)^2 + \frac{t - s}{\mu} + \varepsilon^{P_0 - 2(d-1)} \right). \tag{4.5}
$$

*Proof.* Fix $0 \le s < t \le T$ and write $h = t - s$. Equip each particle in the pasted dynamics on $[0, t]$ with a two-pulse scalar mark $y$ updated by $y \mapsto y - \phi(z(s))$ at time $s$ and $y \mapsto y + \phi(z(t))$ at time $t$, so $y_j = \phi(z_j(t)) - \phi(z_j(s))$ and $|y_j| \le 2\|\phi\|_\infty$. Let $S^\varepsilon = \sum_{j=1}^N y_j$ and $X^\varepsilon = (S^\varepsilon - \mathbb{E}_\varepsilon S^\varepsilon)/\sqrt{\mu} = \zeta^{\varepsilon, \mathrm{p}}_t(\phi) - \zeta^{\varepsilon, \mathrm{p}}_s(\phi)$. By the exact moment–cumulant identity and the factorial-to-ordinary cumulant expansion [OAI26, eq. (6.17)],
$$
\mathbb{E}_\varepsilon[(X^\varepsilon)^4] = 3\,\kappa_2(X^\varepsilon)^2 + \kappa_4(X^\varepsilon), \tag{4.6}
$$
where
$$
\kappa_2(X^\varepsilon) = c^\varepsilon_{1, t}(y^2) + \mu c^\varepsilon_{2, t}(y \otimes y), \tag{4.7}
$$
$$
\kappa_4(X^\varepsilon) = \frac{1}{\mu}\Bigl[ c^\varepsilon_{1, t}(y^4) + \mu c^\varepsilon_{2, t}\bigl(4 y^3 \otimes y + 3 y^2 \otimes y^2\bigr) + 6 \mu^2 c^\varepsilon_{3, t}(y^2 \otimes y \otimes y) + \mu^3 c^\varepsilon_{4, t}(y^{\otimes 4}) \Bigr]. \tag{4.8}
$$

Apply Proposition 2.3(2) (Theorem 4.9 on the partial-slab interval $[0, t]$) for orders $r \in \{1, 2, 3, 4\}$ with fixed accuracy exponent $P_0 = 6d + 4$. This fixes a complexity threshold $K = K(4, P_0)$ (independent of $s, t, \varepsilon$) such that for every $1 \le r \le 4$:
- the expansion variation remainder and the $\rho > K$ retained tail together have total variation $\le C e^{-c \Lambda_L} + \varepsilon^{P_0} \le 2 \varepsilon^{P_0}$ uniformly in $s, t \in [0, T]$;
- choosing $D > (d-1)K + P_0$ in (2.2), all complexity-$\le K$ diagrams containing at least one non-physical initial tail factor $\varepsilon^D$ contribute at most $C \varepsilon^{P_0}$ uniformly in $s, t \in [0, T]$.

For the remaining connected complexity-$\le K$ diagrams (with only physical initial links), consider any integrand $y_1^{\alpha_1} \cdots y_r^{\alpha_r}$ with $\alpha_1 \ge 1$ and $\alpha_1 + \dots + \alpha_r \in \{2, 4\}$. Split the integration domain according to whether root particle $1$ undergoes a C-collision during $[s, t]$:
- **No C-collision on particle $1$ during $[s, t]$:** Particle $1$ moves in free flight on $[s, t]$ with constant velocity $v_1(s) = v_1(t)$. Since $\phi \in C_c^\infty(\mathbb{R}^{2d})$ has compact velocity support $\operatorname{supp}_v(\phi) \subseteq \{|v| \le V_\phi\}$, we have $y_1 = 0$ if $|v_1(s)| > V_\phi$, and otherwise
  $$
  |y_1| = \bigl|\phi(x_1(s) + h v_1(s), v_1(s)) - \phi(x_1(s), v_1(s))\bigr| \le V_\phi \|\nabla_x \phi\|_\infty \, h.
  $$
  Hence $|y_1^{\alpha_1} \cdots y_r^{\alpha_r}| \le (2\|\phi\|_\infty)^{\alpha_1 + \dots + \alpha_r - 1} V_\phi \|\nabla_x \phi\|_\infty \, h$, so the uniform TV bound [OAI26, Theorem 5.1] bounds this contribution by $C_\phi \mu^{1-r} h$.
- **At least one C-collision on particle $1$ during $[s, t]$:** By Lemma 4.3(1), every such diagram has at least one reverse-merger in $[s, t]$. Using $|y_1^{\alpha_1} \cdots y_r^{\alpha_r}| \le (2\|\phi\|_\infty)^4$ and Lemma 4.2(3), the summed absolute contribution of all such diagrams is at most $C_\phi \mu^{1-r} h$.

Summing both parts and multiplying by $\mu^{r-1}$, we obtain uniformly in $0 \le s < t \le T$:
$$
\bigl| \mu^{r-1} c^\varepsilon_{r, t}(y^{\alpha_1} \otimes \dots \otimes y^{\alpha_r}) \bigr| \le C_\phi \bigl( h + \mu^{r-1} \varepsilon^{P_0} \bigr) \qquad (1 \le r \le 4). \tag{4.9}
$$
Inserting (4.9) into (4.7) gives $|\kappa_2(X^\varepsilon)| \le C_\phi(h + \mu \varepsilon^{P_0})$, so $3\kappa_2(X^\varepsilon)^2 \le C'_\phi(h^2 + \mu^2 \varepsilon^{2 P_0})$. Inserting (4.9) into (4.8) gives $|\kappa_4(X^\varepsilon)| \le C'_\phi(\mu^{-1} h + \mu^2 \varepsilon^{P_0})$. Since $\mu^2 = \varepsilon^{-2(d-1)}$, combining via (4.6) proves (4.5). $\square$

---

## 5. Top-Slab Trajectory-Marked Expansion and Micro-Time Oscillation Control ($d \ge 2$)

Set the micro-time cutoff scale
$$
\alpha_\varepsilon := \mu^{-7/3} = \varepsilon^{\frac{7}{3}(d-1)}. \tag{5.1}
$$
Because [OAI26, Theorem 4.9] is formulated for a fixed finite list of observation pulses, we first prove the explicit top-slab trajectory-and-collision-time marked extension needed in Proposition 5.1, with explicit marked kernel identities and uniform total-variation and high-complexity remainder bounds of size $O(\varepsilon^{P_0})$ ($P_0 = 6d + 4$) at a **single fixed** complexity threshold $K$ over all moving endpoints and shrinking micro-intervals.

**Lemma 5.1 (Top-slab trajectory-marked kernel identity and uniform $O(\varepsilon^{P_0})$ remainder bounds).** *Fix $d \ge 2$, parameters $(\Gamma, L)$ as in Proposition 2.3, and accuracy exponent $P_0 = 6d + 4$. For any slab index $k \in \{1, \dots, L\}$ and any moving endpoint $b \in [(k-1)\tau, k\tau]$, let*
$$
\mathcal{W}_{k, b} := D\bigl([(k-1)\tau, b], \mathbb{R}^{2d}\bigr) \times \mathcal{F}_{\mathrm{fin}}\bigl([(k-1)\tau, b]\bigr)
$$
*be the standard Borel space of a particle's càdlàg trajectory and finite set of accepted C-collision times on the single partial top slab $[(k-1)\tau, b]$. Let $\widetilde{F}_{k, b; s}$ ($s \in \{1, 2\}$) be the normalized $s$-particle factorial measure of the pasted dynamics on $(\mathcal{W}_{k, b})^s$ (carrying **zero** records on lower slabs $1, \dots, k-1$), and let $\tilde{c}^\varepsilon_{1, b} := \widetilde{F}_{k, b; 1}$ and $\tilde{c}^\varepsilon_{2, b} := \widetilde{F}_{k, b; 2} - \widetilde{F}_{k, b; 1} \otimes \widetilde{F}_{k, b; 1}$ be its first two factorial cumulants. Then:*
1. *(Exact top-slab marked kernel identity):* *For $S = [s]$ and $V = [s + j]$, letting $\widetilde{\Psi}_{\mathcal{C}}(X)|_S \in (\mathcal{W}_{k, b})^S$ denote the full autonomous top-slab trajectories and accepted C-collision-time sets of the root particles $S$ under the cluster partition $\mathcal{C} \in \mathcal{P}(V)$ starting from unmarked phase points $X_V \in (\mathbb{R}^{2d})^V$ at interface $(k-1)\tau$, define the signed trajectory-marked kernel*
   $$
   \widetilde{K}_{S, V}(X, dW'_S) := \sum_{\mathcal{C} \in \mathcal{P}(V)} \prod_{C \in \mathcal{C}} \kappa_C(X) \sum_{\substack{\mathcal{B} \in \mathcal{P}(\mathcal{C}) \\ (\bigcup_{C \in B} C)\cap S \neq \emptyset,\; |B| < M_k}} \prod_{B \in \mathcal{B}} u(B; X)\, \delta_{\widetilde{\Psi}_{\mathcal{C}}(X)|_S}(dW'_S), \tag{5.1a}
   $$
   *the retained top-slab operator $(\widetilde{L}_{k, s} F)(dW'_S) := \sum_{j=0}^{s(M_k-1)\Lambda_k - s} \frac{\mu^j}{j!} \int F_{s+j}(dX_V) \widetilde{K}_{S, V}(X, dW'_S)$, and the positive stopped operator $\widetilde{E}_{k, s} F$ obtained by replacing the inner sum and $\prod u(B; X)$ with $\sum_{\mathcal{F} \in \mathcal{F}^{\mathrm{stop}}_S(\mathcal{C})} \prod_{e \in E(\mathcal{F})} a_e(X)$ (summing up to $j \le (s+1)(M_k-1)\Lambda_k - s$). Then with the unmarked factorial hierarchy $F_{k-1}$ at interface $(k-1)\tau$,*
   $$
   \widetilde{F}_{k, b; s} = \widetilde{L}_{k, s} F_{k-1} + \widetilde{R}_{k, b; s}, \qquad \bigl|\widetilde{R}_{k, b; s}\bigr| \le \widetilde{E}_{k, s} F_{k-1} \qquad \text{as measures on } (\mathcal{W}_{k, b})^s. \tag{5.1b}
   $$
2. *(Uniform total-variation and high-complexity bounds at a single fixed threshold $K$):* *Setting $\widetilde{\widehat{F}}_{k, b; s} := \widetilde{L}_{k, s} \widehat{F}_{k-1}$ (where $\widehat{F}_{k-1} = L_{k-1}\cdots L_1 F_0$ is the unmarked retained hierarchy on slabs $1, \dots, k-1$), the retained cumulant $\widetilde{\widehat{c}}_{h, b}$ ($h \in \{1, 2\}$) equals the finite sum $\sum_{\rho \ge 0} \widetilde{D}_{k, b; h}^{(\rho)}$ of globally connected layered C/O trajectory-marked diagrams (with **zero** lower-slab records). Moreover, there exists a **single fixed** complexity threshold $K = K(d, L, \Gamma, P_0)$ — independent of $k$, the moving endpoint $b \in [(k-1)\tau, k\tau]$, and $\varepsilon$ — such that uniformly over all $1 \le k \le L$, all $b \in [(k-1)\tau, k\tau]$, and $h \in \{1, 2\}$,*
   $$
   \bigl\| \tilde{c}^\varepsilon_{h, b} - \widetilde{\widehat{c}}_{h, b} \bigr\|_{\mathrm{TV}((\mathcal{W}_{k, b})^h)} \le C e^{-c' \Lambda_L} \le \frac{1}{2} \varepsilon^{P_0}, \qquad
   \sum_{\rho > K} \bigl\| \widetilde{D}_{k, b; h}^{(\rho)} \bigr\|_{\mathrm{TV}((\mathcal{W}_{k, b})^h)} \le \frac{1}{2} \varepsilon^{P_0}, \tag{5.1c}
   $$
   *for all sufficiently small $\varepsilon > 0$.*

*Proof.* (1) On the top partial slab $[(k-1)\tau, b]$, the autonomous cluster connectedness indicator $\kappa_C(X)$ and pairwise incompatibility indicator $a(C, D)$ depend solely on the unmarked initial phase points $X$ at $(k-1)\tau$ and the truncated collisions on $[(k-1)\tau, b]$. Therefore [OAI26, Lemmas 4.1–4.2] hold pointwise for any bounded Borel test $H : (\mathcal{W}_{k, b})^S \to \mathbb{R}$ evaluated at $\widetilde{\Psi}_{\mathcal{C}}(X)|_S$. Summing spectator clusters via [OAI26, eq. (4.2)] and applying the exact binomial counting [OAI26, eq. (4.13)] inside the Janossy formula proves (5.1b) verbatim as in [OAI26, Lemma 4.3].

(2) Write $\widetilde{\Delta}_{k, b; s} := \widetilde{F}_{k, b; s} - \widetilde{\widehat{F}}_{k, b; s} = \widetilde{R}_{k, b; s} + \widetilde{L}_{k, s}(F_{k-1} - \widehat{F}_{k-1})$, with $|\widetilde{R}_{k, b; s}| \le \widetilde{E}_{k, s} \widehat{F}_{k-1} + \widetilde{E}_{k, s}|F_{k-1} - \widehat{F}_{k-1}|$. Because every Dirac pushforward $\delta_{\widetilde{\Psi}_{\mathcal{C}}(X)|_S}$ has total variation norm $1$ on $(\mathcal{W}_{k, b})^s$:
- The crude TV bound [OAI26, eq. (4.14)] holds with the exact same constant on $(\mathcal{W}_{k, b})^s$ uniformly in $b \in [(k-1)\tau, k\tau]$; combining with the unmarked lower-slab bound [OAI26, Lemma 4.8] $\|F_{k-1, q} - \widehat{F}_{k-1, q}\|_{\mathrm{TV}} \le e^{-c_{k-1}\Lambda_{k-1}}$ ($q \le A_{k-1}/2$) and $A_k \Lambda_k^2 \log(1/\varepsilon) = o(\Lambda_{k-1})$ gives $\|\widetilde{L}_{k, s}(F_{k-1} - \widehat{F}_{k-1})\|_{\mathrm{TV}} + \|\widetilde{E}_{k, s}|F_{k-1} - \widehat{F}_{k-1}|\|_{\mathrm{TV}} \le e^{-c'\Lambda_k} \le e^{-c'\Lambda_L}$.
- For $\|\widetilde{E}_{k, s} \widehat{F}_{k-1}\|_{\mathrm{TV}}$, replacing any bounded Borel test $|H| \le 1$ by $1$ and enlarging all top-slab contact-time domains from $[(k-1)\tau, b]$ to the **full** slab $[(k-1)\tau, k\tau]$ is a monotone positive upper bound independent of $b$, reducing directly to the unmarked coarse bound [OAI26, eq. (4.24)] $\le e^{-c\Lambda_k} \le e^{-c\Lambda_L}$. Since $\Lambda_L = \lfloor|\log\varepsilon|\rfloor^{10 d} \gg |\log\varepsilon|$, factorial-cumulant inversion for $h \in \{1, 2\}$ (as in [OAI26, Theorem 4.9(ii)]) gives the first inequality in (5.1c) uniformly in $k, b$.
- Expanding $\widehat{F}_{k-1}$ via [OAI26, Lemma 4.6] (with $R = \emptyset$, i.e., zero lower-slab records and zero dummy continuation lines) and applying [OAI26, Lemma 4.7] gives $\widetilde{\widehat{c}}_{h, b} = \sum_{\rho \ge 0} \widetilde{D}_{k, b; h}^{(\rho)}$, where each diagram determines its full top-slab autonomous trajectories and accepted C-collision times directly (with **zero** observation-pulse segment-insertion multiplicity!). Taking total variation replaces $|H| \le 1$ by $1$ and enlarges $[(k-1)\tau, b]$ to the full slab $[(k-1)\tau, k\tau]$; hence Theorem 3.3(a) and Lemma 3.4(i) yield the $b$-independent coarse bound
  $$
  \sum_{\rho > K} \bigl\| \widetilde{D}_{k, b; h}^{(\rho)} \bigr\|_{\mathrm{TV}((\mathcal{W}_{k, b})^h)} \le C_h \varepsilon^{-C_* h} \sum_{\rho > K} | \log \varepsilon |^{C_* \rho} \varepsilon^{c_* \rho} \le C'_h \varepsilon^{-C_* h + c_* K / 2} \qquad (h \in \{1, 2\}).
  $$
  Fixing the single threshold $K := \lceil 2(P_0 + 2 C_* + 1)/c_* \rceil$ (independent of $k, b, \varepsilon$) gives the second inequality in (5.1c) uniformly for all $1 \le k \le L$ and $b \in [(k-1)\tau, k\tau]$. $\square$

We now prove that the oscillation of $\zeta^{\varepsilon, \mathrm{p}}_\cdot(\phi)$ over all intervals of length $\le 2\alpha_\varepsilon$ vanishes in probability as $\varepsilon \downarrow 0$, adapting [BGSRS20, Lemma 4.3] to the long-time pasted dynamics on $\mathbb{R}^d$.

**Proposition 5.2 (Micro-time oscillation bound for all $d \ge 2$).** *Fix $d \ge 2$ and $\phi \in C_c^\infty(\mathbb{R}^{2d})$. For every $\eta > 0$,*
$$
\lim_{\varepsilon \downarrow 0} \mathbb{P}_\varepsilon\left( \sup_{\substack{s, t \in [0, T] \\ |t - s| \le 2\alpha_\varepsilon}} \bigl| \zeta^{\varepsilon, \mathrm{p}}_t(\phi) - \zeta^{\varepsilon, \mathrm{p}}_s(\phi) \bigr| \ge \eta \right) = 0. \tag{5.2}
$$

*Proof.* Take $\varepsilon$ small enough that $3\alpha_\varepsilon < \tau = T/L$. First note the slab-alignment reduction: if $s < t$ with $t - s \le 2\alpha_\varepsilon$ straddles a slab interface $k\tau$, then $|t - k\tau| \le 2\alpha_\varepsilon$ and $|k\tau - s| \le 2\alpha_\varepsilon$, so by the triangle inequality
$$
\sup_{\substack{s, t \in [0, T] \\ |t - s| \le 2\alpha_\varepsilon}} \bigl|\zeta^{\varepsilon, \mathrm{p}}_t(\phi) - \zeta^{\varepsilon, \mathrm{p}}_s(\phi)\bigr| \le 2 \max_{1 \le k \le L} \sup_{\substack{s, t \in [(k-1)\tau, k\tau] \\ |t - s| \le 2\alpha_\varepsilon}} \bigl|\zeta^{\varepsilon, \mathrm{p}}_t(\phi) - \zeta^{\varepsilon, \mathrm{p}}_s(\phi)\bigr|. \tag{5.3}
$$
Cover each slab $[(k-1)\tau, k\tau]$ by overlapping subintervals $I_{k, j} = [(k-1)\tau + j\alpha_\varepsilon, \min(k\tau, (k-1)\tau + (j+3)\alpha_\varepsilon)]$ ($0 \le j < \lceil \tau/\alpha_\varepsilon \rceil$), so that every pair $s, t \in [(k-1)\tau, k\tau]$ with $|t - s| \le 2\alpha_\varepsilon$ lies inside a single interval $I_{k, j}$ of length $\le 3\alpha_\varepsilon$, and the total number of intervals across all $L$ slabs is $M_\varepsilon \le L(\tau/\alpha_\varepsilon + 1) \le T \alpha_\varepsilon^{-1} + L$. Label these intervals $I_1, \dots, I_{M_\varepsilon}$, with $I_m = [a_m, b_m]$ contained in a single slab and $b_m - a_m \le 3\alpha_\varepsilon$.

For each $m = 1, \dots, M_\varepsilon$, define the bad event
$$
\mathcal{A}_m := \bigl\{ \text{at least two distinct accepted C-collisions occur in the pasted dynamics during } I_m \bigr\}, \qquad \mathcal{A} := \bigcup_{m=1}^{M_\varepsilon} \mathcal{A}_m. \tag{5.4}
$$

**Step 1: Proof that $\mathbb{P}_\varepsilon(\mathcal{A}) \to 0$.** Fix an interval $I_m = [a, b]$ inside a single slab $[(k-1)\tau, k\tau]$, of length $h_m = b - a \le 3\alpha_\varepsilon$. Apply Lemma 5.1 at moving endpoint $b \in [(k-1)\tau, k\tau]$ with $P_0 = 6d + 4$ and its **single fixed** complexity threshold $K = K(d, L, \Gamma, P_0)$ (uniform across all $m = 1, \dots, M_\varepsilon$!). For each particle $p$, the set $J_p := J^{\mathrm{top}}_p \cap I_m$ of its accepted C-collision times in $I_m$ is a measurable function of its top-slab mark $W_p \in \mathcal{W}_{k, b}$, so $\mathbf{1}_{|J_1| \ge 2}$ and $\mathbf{1}_{|J_1| = 1, \, |J_2| = 1, \, \sigma_1 \neq \sigma_2}$ are bounded Borel functionals on $\mathcal{W}_{k, b}$ and $(\mathcal{W}_{k, b})^2$ respectively, and $\tilde{c}^\varepsilon_{1, b} = \widetilde{F}_{k, b; 1}$ is nonnegative. On $\mathcal{A}_m$, either:
- *(Case I)* some particle $i_1 \in [N]$ undergoes at least $2$ accepted C-collisions during $I_m$; or
- *(Case II)* no particle undergoes $\ge 2$ accepted C-collisions during $I_m$, and there exists an ordered pair of distinct particles $(i_1, i_2)$ such that $i_1$ has a unique accepted C-collision time $\sigma_1 \in I_m$, $i_2$ has a unique accepted C-collision time $\sigma_2 \in I_m$, and $\sigma_1 \neq \sigma_2$.

By Markov's inequality,
$$
\mathbb{P}_\varepsilon(\mathcal{A}_m) \le \mu \, \tilde{c}^\varepsilon_{1, b}\bigl(\mathbf{1}_{|J_1| \ge 2}\bigr) + \mu^2 \, \widetilde{F}_{k, b; 2}\bigl(\mathbf{1}_{|J_1| = 1, \, |J_2| = 1, \, \sigma_1 \neq \sigma_2}\bigr). \tag{5.5}
$$
Applying Lemma 5.1(2) (eq. (5.1c)) together with the single-slab reverse-merger bounds of Lemmas 4.2–4.3 (note $I_m \subseteq [(k-1)\tau, b]$ has no interior slab interface, so Lemma 4.3(2) applies directly, and choosing $D > (d-1)K + P_0$ in (2.2) keeps all non-physical initial tail terms $\le C \varepsilon^{P_0}$ uniformly in $m$):
- *Case I term:* On every retained complexity-$\le K$ diagram contributing to $\tilde{c}^\varepsilon_{1, b}(\mathbf{1}_{|J_1| \ge 2})$, particle $1$ has $\ge 2$ distinct C-collisions in $I_m$, so by Lemma 4.3(2) there are $\ge 2$ reverse-mergers in $I_m$. By Lemma 4.2(3) and (5.1c),
  $$
  \mu \, \tilde{c}^\varepsilon_{1, b}\bigl(\mathbf{1}_{|J_1| \ge 2}\bigr) \le C \mu \bigl(h_m^2 + \varepsilon^{P_0}\bigr) \le C \bigl(\mu \alpha_\varepsilon^2 + \mu \varepsilon^{P_0}\bigr). \tag{5.6}
  $$
- *Case II term:* Expand $\widetilde{F}_{k, b; 2} = (\tilde{c}^\varepsilon_{1, b} \otimes \tilde{c}^\varepsilon_{1, b}) + \tilde{c}^\varepsilon_{2, b}$.
  - On the positive product measure $\tilde{c}^\varepsilon_{1, b} \otimes \tilde{c}^\varepsilon_{1, b}$, drop $\mathbf{1}_{\sigma_1 \neq \sigma_2} \le 1$:
    $$
    \mu^2 (\tilde{c}^\varepsilon_{1, b} \otimes \tilde{c}^\varepsilon_{1, b})\bigl(\mathbf{1}_{|J_1| = 1, \, |J_2| = 1, \, \sigma_1 \neq \sigma_2}\bigr) \le \mu^2 \bigl(\tilde{c}^\varepsilon_{1, b}(\mathbf{1}_{|J_1| = 1})\bigr)^2.
    $$
    By Lemma 4.3(1), Lemma 4.2(3), and (5.1c), $\tilde{c}^\varepsilon_{1, b}(\mathbf{1}_{|J_1| = 1}) \le C(h_m + \varepsilon^{P_0})$, so this disconnected contribution is at most $C \mu^2 (\alpha_\varepsilon^2 + \varepsilon^{2 P_0})$.
  - On the connected cumulant $\tilde{c}^\varepsilon_{2, b}$, every complexity-$\le K$ diagram with nonzero weight satisfies $\sigma_1 \neq \sigma_2$, hence contains $\ge 2$ distinct C-collisions in $I_m$. By Lemma 4.3(2), Lemma 4.2(3) (with $h = 2$), and (5.1c),
    $$
    \mu^2 \bigl|\tilde{c}^\varepsilon_{2, b}\bigl(\mathbf{1}_{|J_1| = 1, \, |J_2| = 1, \, \sigma_1 \neq \sigma_2}\bigr)\bigr| \le C \mu \bigl(\alpha_\varepsilon^2 + \mu \varepsilon^{P_0}\bigr).
    $$

Summing (5.5) over all $M_\varepsilon \le T \alpha_\varepsilon^{-1} + L = O(\mu^{7/3})$ intervals (using uniformity of the constants and of the single fixed threshold $K$ in Lemma 5.1(2)) and using $\alpha_\varepsilon = \mu^{-7/3}$ and $P_0 = 6d + 4 > \frac{13}{3}(d-1)$:
$$
\mathbb{P}_\varepsilon(\mathcal{A}) \le C M_\varepsilon \bigl(\mu^2 \alpha_\varepsilon^2 + \mu^2 \varepsilon^{P_0}\bigr) \le C' \bigl(\mu^2 \alpha_\varepsilon + \mu^{13/3} \varepsilon^{P_0}\bigr) = C' \bigl(\mu^{-1/3} + \varepsilon^{\frac{5d + 25}{3}}\bigr) \longrightarrow 0. \tag{5.7}
$$

**Step 2: Oscillation bound on $\mathcal{A}^c$.** Set $\bar{\phi}(x, v) := v \cdot \nabla_x \phi(x, v) \in C_c^\infty(\mathbb{R}^{2d})$. On the event $\mathcal{A}^c$, during every interval $I_m$ at most one accepted collision occurs in the pasted dynamics, so at most $2$ particles experience a velocity jump on $I_m$ while all other particles move in straight lines. Hence, for any $s < t$ in $I_m$,
$$
\sum_{\ell=1}^N \bigl(\phi(z^{\mathrm{p}}_\ell(t)) - \phi(z^{\mathrm{p}}_\ell(s))\bigr) = \int_s^t \sum_{\ell=1}^N \bar{\phi}(z^{\mathrm{p}}_\ell(u))\, du + R_{\mathrm{jump}}(s, t), \qquad |R_{\mathrm{jump}}(s, t)| \le 4\|\phi\|_\infty. \tag{5.8}
$$
For the centering expectation, define the bounded Borel single-particle functional on $\mathcal{W}_{k, t}$ (ending at the moving endpoint $t \in I_m \subseteq [(k-1)\tau, k\tau]$):
$$
g_{s, t}(W) := \phi(z(t)) - \phi(z(s)) - \int_s^t \bar{\phi}(z(u))\, du.
$$
By the Fundamental Theorem of Calculus, $g_{s, t}(W) = 0$ identically whenever particle $1$ has no accepted C-collision in $[s, t]$, while $|g_{s, t}(W)| \le 2\|\phi\|_\infty + 3\alpha_\varepsilon \|\bar{\phi}\|_\infty \le C_\phi$ whenever it does. Applying Lemma 5.1(2) (with the same uniform threshold $K$ and uniform TV/high-complexity remainder $\varepsilon^{P_0}$ at moving endpoint $t$), Lemma 4.3(1), and Lemma 4.2(3) to $\tilde{c}^\varepsilon_{1, t}(g_{s, t})$ yields, uniformly in $s, t \in I_m$ and $m = 1, \dots, M_\varepsilon$,
$$
\left| \sqrt{\mu}\bigl(\mathbb{E}_\varepsilon \pi^{\varepsilon, \mathrm{p}}_t(\phi) - \mathbb{E}_\varepsilon \pi^{\varepsilon, \mathrm{p}}_s(\phi)\bigr) - \int_s^t \sqrt{\mu} \, \mathbb{E}_\varepsilon \pi^{\varepsilon, \mathrm{p}}_u(\bar{\phi})\, du \right| = \sqrt{\mu} \bigl|\tilde{c}^\varepsilon_{1, t}(g_{s, t})\bigr| \le C_\phi \bigl(\sqrt{\mu}\alpha_\varepsilon + \sqrt{\mu}\varepsilon^{P_0}\bigr) \longrightarrow 0. \tag{5.9}
$$
Subtracting (5.9) from (5.8) divided by $\sqrt{\mu}$, on $\mathcal{A}^c$ we have for every $m$ and every $s, t \in I_m$,
$$
\bigl|\zeta^{\varepsilon, \mathrm{p}}_t(\phi) - \zeta^{\varepsilon, \mathrm{p}}_s(\phi)\bigr| \le \left|\int_s^t \zeta^{\varepsilon, \mathrm{p}}_u(\bar{\phi})\, du\right| + \frac{4\|\phi\|_\infty}{\sqrt{\mu}} + C_\phi \bigl(\mu^{-11/6} + \sqrt{\mu}\varepsilon^{P_0}\bigr). \tag{5.10}
$$
For $\varepsilon$ small enough that the deterministic error terms in (5.10) are at most $\eta/4$, using (5.3), a union bound over $m = 1, \dots, M_\varepsilon$, Markov's inequality, and Cauchy–Schwarz gives
$$
\mathbb{P}_\varepsilon\left( \mathcal{A}^c \cap \left\{ \sup_{|t - s| \le 2\alpha_\varepsilon} \bigl|\zeta^{\varepsilon, \mathrm{p}}_t(\phi) - \zeta^{\varepsilon, \mathrm{p}}_s(\phi)\bigr| \ge \eta \right\} \right) \le \frac{16}{\eta^2} \sum_{m=1}^{M_\varepsilon} \mathbb{E}_\varepsilon\left[ \sup_{s, t \in I_m} \left|\int_s^t \zeta^{\varepsilon, \mathrm{p}}_u(\bar{\phi})\, du\right|^2 \right]
$$
$$
\le \frac{16}{\eta^2} \sum_{m=1}^{M_\varepsilon} (3\alpha_\varepsilon) \int_{I_m} \mathbb{E}_\varepsilon\bigl[\zeta^{\varepsilon, \mathrm{p}}_u(\bar{\phi})^2\bigr]\, du. \tag{5.11}
$$
Since $\bar{\phi} \in C_c^\infty(\mathbb{R}^{2d})$, Proposition 2.3(3) (Theorem 5.1 for $h = 1, 2$ uniformly over partial slabs) gives $\sup_{u \in [0, T]} \mathbb{E}_\varepsilon[\zeta^{\varepsilon, \mathrm{p}}_u(\bar{\phi})^2] \le C_{\bar{\phi}} < \infty$. Thus (5.11) is bounded by $\frac{144 C_{\bar{\phi}}}{\eta^2} M_\varepsilon \alpha_\varepsilon^2 \le \frac{C'_\phi}{\eta^2} \alpha_\varepsilon \to 0$. Combining with (5.7) proves (5.2). $\square$

---

## 6. Modified Garsia–Rodemich–Rumsey Inequality and Proofs of Theorems 1.2 and 1.3

### 6.1. Self-contained modified GRR inequality for càdlàg paths

**Lemma 6.1 (Modified GRR inequality with cutoff [BGSRS20, Proposition 4.2]).** *Fix $\gamma = 7/3$, $a > 0$, $\delta \in (0, T]$, and any measurable function $X : [0, T] \to \mathbb{R}$. Define*
$$
B_a(X) := \int_0^T \int_0^T \frac{|X_t - X_s|^4}{|t - s|^\gamma} \, \mathbf{1}_{|t - s| > a}\, ds \, dt. \tag{6.1}
$$
*Then*
$$
\sup_{\substack{s, t \in [0, T] \\ |t - s| \le \delta}} |X_t - X_s| \le 2 \sup_{\substack{s, t \in [0, T] \\ |t - s| \le 2a}} |X_t - X_s| + 56\sqrt{2}\, B_a(X)^{1/4} \, \delta^{1/12}. \tag{6.2}
$$

*Proof.* Without loss of generality assume $B_a(X) < \infty$.

*Step 1 (Unit interval $[0, 1]$ with $a \in (0, 1/4)$):* Write $p(u) = u^{\gamma/4} = u^{7/12}$ and $B_a(t) = \int_0^1 \frac{|X_t - X_s|^4}{|t-s|^\gamma} \mathbf{1}_{|t-s| > a}\, ds$, so $\int_0^1 B_a(t)\, dt = B_a$. Choose $t_0 \in (0, 1)$ with $B_a(t_0) \le B_a$. If $t_0 \le 2a$, set $w = t_0 \in [0, 2a]$. Otherwise build $t_0 > u_1 > t_1 > u_2 > \dots$ recursively while $t_{n-1} > 2a$ by setting $u_n := 2^{-4/\gamma} t_{n-1} = 2^{-12/7} t_{n-1}$ (so $p(u_n) = \frac{1}{2} p(t_{n-1})$). Because $1 - 2^{-12/7} > 1/2$, we have $t_{n-1} - u_n > \frac{1}{2} t_{n-1} > a$, so $|t_{n-1} - s| > a$ for every $s \in [0, u_n]$. Consequently $\int_0^{u_n} \frac{|X_{t_{n-1}} - X_s|^4}{|t_{n-1}-s|^\gamma}\, ds \le B_a(t_{n-1})$ and $\int_0^{u_n} B_a(s)\, ds \le B_a$. By Markov's inequality on $[0, u_n]$, each of the sets $\{s \in [0, u_n] : B_a(s) > 2 B_a / u_n\}$ and $\{s \in [0, u_n] : |X_{t_{n-1}} - X_s|^4 / |t_{n-1}-s|^\gamma > 2 B_a(t_{n-1})/u_n\}$ has measure $< u_n/2$ (when $B_a > 0$; when $B_a = 0$ both hold a.e.), so there exists $t_n \in (0, u_n)$ satisfying both $B_a(t_n) \le 2 B_a/u_n$ and
$$
\frac{|X_{t_{n-1}} - X_{t_n}|^4}{|t_{n-1} - t_n|^\gamma} \le \frac{2 B_a(t_{n-1})}{u_n} \le \frac{4 B_a}{u_n^2}.
$$
Hence $|X_{t_{n-1}} - X_{t_n}| \le (4 B_a)^{1/4} u_n^{-1/2} p(t_{n-1})$. Stopping at the first $N$ with $t_N \le 2a$ and setting $w = t_N \in [0, 2a]$: for $n < N$, $u_n > t_n \implies p(t_{n-1}) = 2 p(u_n) \le 4(p(u_n) - p(u_{n+1}))$, while for $n = N$, $p(t_{N-1}) = 2 p(u_N) \le 4(p(u_N) - p(0))$. Since $u^{-1/2}$ is decreasing, summing over $n = 1, \dots, N$ yields
$$
|X_{t_0} - X_w| \le 4 (4 B_a)^{1/4} \int_0^1 u^{-1/2}\, dp(u) = 4\sqrt{2} \cdot \frac{\gamma}{4} \int_0^1 u^{(\gamma-2)/4 - 1}\, du \cdot B_a^{1/4} = \frac{4\sqrt{2}\gamma}{\gamma - 2} B_a^{1/4} = 28\sqrt{2}\, B_a^{1/4}.
$$
Applying the same argument to $t \mapsto X_{1-t}$ yields $w' \in [0, 2a]$ with $|X_{1-w'} - X_{t_0}| \le 28\sqrt{2}\, B_a^{1/4}$, so $|X_{1-w'} - X_w| \le 56\sqrt{2}\, B_a^{1/4}$.

*Step 2 (Arbitrary $x < y$ in $[0, T]$ with $y - x \le \delta$):* If $y - x \le 4a$, let $m = (x+y)/2$; then $|X_y - X_x| \le |X_y - X_m| + |X_m - X_x| \le 2 \sup_{|t-s|\le 2a}|X_t - X_s|$. If $y - x > 4a$, define $\psi(u) := X(x + (y-x)u)$ on $[0, 1]$ and $\tilde{a} := a/(y-x) \in (0, 1/4)$. By change of variables,
$$
B_{\tilde{a}}(\psi) = (y-x)^{\gamma - 2} \int_x^y \int_x^y \frac{|X_t - X_s|^4}{|t-s|^\gamma}\mathbf{1}_{|t-s| > a}\, ds\, dt \le \delta^{1/3} B_a(X).
$$
Step 1 supplies $w, w' \in [0, 2a]$ with $|X_{y-w'} - X_{x+w}| \le 56\sqrt{2}\, \delta^{1/12} B_a(X)^{1/4}$. Applying the triangle inequality to $X_y - X_{y-w'}$, $X_{y-w'} - X_{x+w}$, and $X_{x+w} - X_x$ proves (6.2). $\square$

### 6.2. Completion of the proofs of Theorems 1.2 and 1.3

*Proof of Theorems 1.2 and 1.3.* Fix $d \ge 2$ and $\phi \in C_c^\infty(\mathbb{R}^{2d})$. Let $\gamma = 7/3$, $\alpha_\varepsilon = \mu^{-7/3}$, and $P_0 = 6d + 4$. By Proposition 4.4 and Tonelli's theorem, the random variable $B_{\alpha_\varepsilon}(\zeta^{\varepsilon, \mathrm{p}}(\phi))$ satisfies
$$
\mathbb{E}_\varepsilon\bigl[B_{\alpha_\varepsilon}(\zeta^{\varepsilon, \mathrm{p}}(\phi))\bigr] \le C_\phi \int_0^T \int_0^T \left( |t-s|^{2-\gamma} + \frac{1}{\mu}|t-s|^{1-\gamma}\mathbf{1}_{|t-s| > \alpha_\varepsilon} + \varepsilon^{P_0 - 2(d-1)} |t-s|^{-\gamma} \mathbf{1}_{|t-s| > \alpha_\varepsilon} \right) ds\, dt.
$$
Evaluating each of the three integrals explicitly for $\gamma = 7/3$ and $\alpha_\varepsilon = \mu^{-7/3}$:
1. $\int_0^T \int_0^T |t-s|^{-1/3}\, ds\, dt = \frac{9}{5} T^{5/3}$;
2. $\mu^{-1} \int_{|t-s| > \alpha_\varepsilon} |t-s|^{-4/3}\, ds\, dt \le 6 T \mu^{-1} \alpha_\varepsilon^{-1/3} = 6 T \mu^{-1 + 7/9} = 6 T \mu^{-2/9} \to 0$;
3. $\varepsilon^{P_0 - 2(d-1)} \int_{|t-s| > \alpha_\varepsilon} |t-s|^{-7/3}\, ds\, dt \le \frac{3}{2} T \varepsilon^{P_0 - 2(d-1)} \alpha_\varepsilon^{-4/3} = \frac{3}{2} T \varepsilon^{P_0 - \frac{46}{9}(d-1)} \to 0$ (since $P_0 = 6d + 4 > \frac{46}{9}(d-1)$ for all $d \ge 2$).

Thus $\sup_{0 < \varepsilon \le \varepsilon_0} \mathbb{E}_\varepsilon[B_{\alpha_\varepsilon}(\zeta^{\varepsilon, \mathrm{p}}(\phi))] \le C'_\phi < \infty$. Applying Lemma 6.1 and Markov's inequality, for every $\eta > 0$ and $\delta \in (0, T]$,
$$
\mathbb{P}_\varepsilon\left( \sup_{|t-s| \le \delta} \bigl|\zeta^{\varepsilon, \mathrm{p}}_t(\phi) - \zeta^{\varepsilon, \mathrm{p}}_s(\phi)\bigr| \ge \eta \right) \le \mathbb{P}_\varepsilon\left( \sup_{|t-s| \le 2\alpha_\varepsilon} \bigl|\zeta^{\varepsilon, \mathrm{p}}_t(\phi) - \zeta^{\varepsilon, \mathrm{p}}_s(\phi)\bigr| \ge \frac{\eta}{4} \right) + \left(\frac{112\sqrt{2}}{\eta}\right)^4 C'_\phi \, \delta^{1/3}. \tag{6.3}
$$
Taking $\limsup_{\varepsilon \downarrow 0}$ (the first term vanishes by Proposition 5.2) and then $\delta \downarrow 0$ proves the uniform small-time oscillation bound (1.11) for $\zeta^{\varepsilon, \mathrm{p}}_\cdot(\phi)$ in all $d \ge 2$.

Now fix any finite vector $\phi_1, \dots, \phi_k \in C_c^\infty(\mathbb{R}^{2d})$ and set $X^{\varepsilon, \mathrm{p}}_t := (\zeta^{\varepsilon, \mathrm{p}}_t(\phi_1), \dots, \zeta^{\varepsilon, \mathrm{p}}_t(\phi_k))$.
- At $t = 0$, $(X^{\varepsilon, \mathrm{p}}_0)$ is tight in $\mathbb{R}^k$ by Proposition 2.1(3).
- By a union bound over $j = 1, \dots, k$, for every $\eta > 0$,
  $$
  \lim_{\delta \downarrow 0} \limsup_{\varepsilon \downarrow 0} \mathbb{P}_\varepsilon\left( \sup_{|t-s| \le \delta} \|X^{\varepsilon, \mathrm{p}}_t - X^{\varepsilon, \mathrm{p}}_s\|_\infty \ge \eta \right) = 0. \tag{6.4}
  $$
- Since the Skorokhod $J_1$ modulus satisfies $w'(X, \delta) \le \sup_{|t-s|\le 2\delta} \|X_t - X_s\|_\infty$, Billingsley's criterion (*Convergence of Probability Measures*, 2nd ed., Theorems 13.2 & 13.4) implies that $(X^{\varepsilon, \mathrm{p}})$ is **C-tight** in $D([0, T], \mathbb{R}^k)$: it is tight in the $J_1$ topology and every subsequential limit is supported on $C([0, T], \mathbb{R}^k)$.
- Combining C-tightness with the finite-dimensional marginal convergence (2.7) (Proposition 2.3(3)) uniquely identifies every subsequential limit as the continuous modification of $(\zeta_t(\phi_1), \dots, \zeta_t(\phi_k))_{t \in [0, T]}$ (Proposition 2.2), proving weak convergence in $D([0, T], \mathbb{R}^k)$ in the $J_1$ topology. This completes Parts (1)–(2) of Theorem 1.3; Part (3) follows immediately from Proposition 2.5 and Lemma 3.1.

Finally, for $d \in \{2, 3, 4\}$, Lemma 3.1 transfers both the uniform small-time oscillation bound (1.11) and joint weak convergence in $D([0, T], \mathbb{R}^k)$ ($J_1$ topology) from $\zeta^{\varepsilon, \mathrm{p}}_\cdot$ to the exact-microscopically-centered true hard-sphere fluctuation process $\zeta^\varepsilon_\cdot$, completing the proof of Theorem 1.2. $\square$

---

## 7. Exact Diagnosis of the $d \ge 5$ Centering-Transfer Obstruction

Every component of the functional CLT — initial ensemble (Proposition 2.1), Gaussian target (Proposition 2.2), DHM analytic package and marked component expansion (Proposition 2.3), reverse-chronological 4th-moment increment bound (Proposition 4.4), micro-time 2-collision bound (Proposition 5.1), and modified GRR C-tightness (Section 6) — holds unconditionally for **all $d \ge 2$**.

The sole remaining obstruction for $d \ge 5$ is transferring the **exact microscopic expectation** $\mathbb{E}_\varepsilon \pi^\varepsilon_t(\phi)$ from the pasted dynamics to the true dynamics at the fluctuation scale $\sqrt{\mu} = \varepsilon^{-(d-1)/2}$:
1. **The single-primitive-pair ceiling:** In Lemma 2.4(2), Regime A ($t_2 - t_1 > \varepsilon^\alpha$) requires $h = C\varepsilon^{1-\alpha} \ll 1$, hence $\alpha < 1$, and Regime B ($t_2 - t_1 \le \varepsilon^\alpha$, $|u - v| > \varepsilon^\gamma$) requires $\varepsilon^{\alpha - \gamma} \ll 1$, hence $\gamma < \alpha < 1$. Therefore the free mass of a single strongly close primitive pair (Lemma 2.4(1)) satisfies
   $$
   \alpha + d\gamma - (d - 1) < 1 + d - (d - 1) = 2 \qquad \text{for all } 0 < \gamma < \alpha < 1. \tag{7.1}
   $$
   (Physically, the expected total number of strongly close 3-particle pairs in a Boltzmann–Grad gas of $\mu = \varepsilon^{-(d-1)}$ particles in $\mathbb{R}^d$ genuinely scales as $\mu \cdot \varepsilon^{\alpha + d\gamma} = \varepsilon^{\alpha + d\gamma - (d-1)} \approx \varepsilon^2$, so no sharpening of the 2-atom integral alone can surpass $\varepsilon^2$.)
2. **Comparison with the centering threshold $\varepsilon^{(d-1)/2}$:**
   - For $d \in \{2, 3, 4\}$, $(d - 1)/2 \in \{1/2, 1, 3/2\} < 2$, so $\alpha + d\gamma - (d-1) > (d-1)/2$ closes with strict positive margin.
   - Precisely at $d = 5$, $(d - 1)/2 = 2$, matching and exceeding the ceiling (7.1).
3. **Why naive extensions do not immediately bypass (7.1):**
   - Cutting multiple strongly close primitive pairs simultaneously requires order-convexity to finish the complement without illegal opposite-sided $\{2\}$ atoms. By Dilworth's theorem, $k^2$ disjoint pairs yield either an antichain of $k$ pairs (which *is* order-convex and gives $\varepsilon^{(2-\delta)k}$) or a directed chain $P_1 \prec \dots \prec P_k$, where an intermediate pair $P_j$ can close cycles in $M_{\mathrm{top}}$ (up to $2\Gamma$, creating a circularity if $k$ is chosen after $\Gamma$).
   - Cutting one primitive pair $P_1$ first leaves fixed boundary ends on $M_{\mathrm{top}} \setminus P_1$ (incoming in the up-set $U$, outgoing in the down-set $D$), which conflicts with DHM's `MAINTRUP` Option 2 cutting $X^+(A)$ before $A$ (creating both incoming and outgoing fixed ends on $A$).
   - Bounding the 1-particle discrepancy $\sup_{t \le T} \|F^{\varepsilon, \mathrm{tr}}_{1, t} - F^{\varepsilon, \mathrm{p}}_{1, t}\|_{L^1} = o(\varepsilon^{(d-1)/2})$ directly without $\mathbb{P}_\varepsilon(E_\varepsilon) = o(\varepsilon^{(d-1)/2})$ requires controlling how a cutoff discrepancy in slab $\ell$ cascades under the untruncated true flow $(\mathcal{S}^E_N(\tau))^{L - \ell}$.

Resolving either (a) a multi-pair pure-collision cutting algorithm beating $\varepsilon^{(d-1)/2}$ in $d \ge 5$, or (b) a direct 1-particle expectation comparison $\|F^{\varepsilon, \mathrm{tr}}_{1, t} - F^{\varepsilon, \mathrm{p}}_{1, t}\|_{L^1} = o(\varepsilon^{(d-1)/2})$, would immediately upgrade Theorem 1.2 to all $d \ge 2$.

---

## 8. Computational and Symbolic Verification Summary

All algebraic identities, rational exponent budgets, deterministic GRR bounds, reverse-merger graph guarantees, 2D hyperplane-tube integrals, and microscopic event-driven hard-sphere sanity checks are independently verified by the standalone stdlib-only script `verify.py` (executed in an isolated environment under `python3 -B -I -W error verify.py`, output recorded in `check_output.txt`):
- **Modified GRR inequality:** Verified $1 - 2^{-12/7} \approx 0.695247 > 1/2$, exact constant $56\sqrt{2} \approx 79.195959$, and zero violations across 500 discontinuous càdlàg test trajectories (max LHS/RHS $= 0.013844$).
- **Exact simplex identities (Lemma 4.1):** Verified symbolically in exact `Fraction` arithmetic for $a = 1, \dots, 8$ (1-merger) and $a = 2, \dots, 7$ (2-merger).
- **Elastic involution & reverse-merger graph bounds (Lemmas 4.2–4.3):** Verified elastic time-reversal involution/energy/flux invariance in $d \in \{2, 3, 4, 5\}$ (max error $4.44 \times 10^{-15}$), exact scaling (4.4) for $d \in \{2, 3, 4, 5, 6, 10\}$, and 100% pass rate on 2,000 random cyclic C/O contact histories.
- **Exact rational exponent audit (Proposition 2.5 & Lemma 5.1):** Verified strict separation $\kappa_d < K_{\mathrm{tar}}(d) < E_{\mathrm{prim}}(d)$ across $d \in \{2, 3, 4, 5, 6, 7, 10\}$ ($\kappa_2 = \kappa_3 = 21/20$, $\kappa_4 = 61/40$, $\kappa_{d\ge 5} = 39/20$; $K_{\mathrm{tar}} = 5/4, 6/5, 123/80, 197/100$), recomputed minimal Hölder powers ($p_2 = 3 \implies \tilde{\eta}_2 = 1/5$, $p_3 = 22 > 21 \implies \tilde{\eta}_3 = 1/440$ confirming $p = 8$ gives $-13/160 < 0$, $p_4 = 62 \implies \tilde{\eta}_4 = 1/2480$), uniform $P_0 = 6d + 4$ union-bound margin $(5d + 25)/3 > 0$, separate C vs. O backward flux/Jacobian rules (reproducing the O-contact normal-velocity $-1$ counterexample where reversed incoming flux is $0$ and backward outgoing flux is $1$), the 2D hyperplane-tube constant $\le 2.247321$, the exact 4th-moment factorial-to-ordinary cumulant identity, and the $d \ge 5$ barrier (7.1).
- **Microscopic hard-sphere sanity simulation:** Verified deterministic event-driven dynamics in $\mathbb{R}^2$ and $\mathbb{R}^3$ (exact energy/momentum conservation, single-jump bound $\le 4\|\phi\|_\infty / \sqrt{\mu}$, zero immediate 2-body recollisions).

---

## References

- **[DHM]** Yu Deng, Zaher Hani, and Xiao Ma, *Long time derivation of the Boltzmann equation from hard sphere dynamics*, arXiv:2408.07818 (v4, Dec. 14, 2026; v3, July 18, 2025), https://arxiv.org/abs/2408.07818.
- **[OAI26]** OpenAI, *Hard-sphere fluctuations on the regular Boltzmann lifespan*, preprint (Sept. 23, 2026), https://raw.githubusercontent.com/openai/math/main/preprints/Hard-sphere-fluctuations-on-the-regular-Boltzmann-lifespan-September-23-2026/paper.pdf.
- **[BGSRS20]** Thierry Bodineau, Isabelle Gallagher, Laure Saint-Raymond, and Sergio Simonella, *Statistical dynamics of a hard sphere gas: fluctuating Boltzmann equation and large deviations*, Annals of Mathematics **198** (2023), no. 3, 1047–1201, arXiv:2008.10403, https://arxiv.org/abs/2008.10403.
- **[BGSRS22]** Thierry Bodineau, Isabelle Gallagher, Laure Saint-Raymond, and Sergio Simonella, *Long-time derivation at equilibrium of the fluctuating Boltzmann equation*, The Annals of Probability **52** (2024), no. 1, 217–295, arXiv:2201.04514, https://arxiv.org/abs/2201.04514.
- **[Bil99]** Patrick Billingsley, *Convergence of Probability Measures*, 2nd ed., Wiley, New York, 1999 (standard reference for Skorokhod $J_1$ C-tightness criteria, Theorems 13.1, 13.2, and 13.4).
