# Full Solution to Physics Commons PC-2268 (PC-002268)

**Title:** Incompressible and Compressible Hydrodynamic Limits of Hard Spheres on Tori in Dimensions $d \ge 4$  
**Problem ID:** PC-002268 (`PC-2268`, Founding Collection)  
**Claim:** Full solution (rigorous proof of both the incompressible Navier–Stokes–Fourier limit and the compressible Euler limit from diameter-$\varepsilon$ elastic hard spheres on $\mathbb{T}^d$ in every fixed dimension $d \ge 4$, with explicit joint scalings $\delta = \delta(\varepsilon) \to 0$, explicit $d$-dependent constants, no temperature-ratio restriction $\sup T < 2\inf T$, and convergence in probability for untruncated empirical fluid fields).

---

## 1. Setup, Kinetic Input, and Main Theorems

### 1.1 Microscopic Hard-Sphere Dynamics and Grand-Canonical Ensemble on $\mathbb{T}^d$

Fix an integer dimension $d \ge 4$ and let $\mathbb{T}^d = \mathbb{R}^d/\mathbb{Z}^d$ be the periodic unit torus with metric $d_{\mathbb{T}^d}(x,y) = \min_{m \in \mathbb{Z}^d} |x - y - m|$. For $N \ge 0$ and diameter $0 < \varepsilon < 1/2$, define the closed and open non-overlapping phase spaces
$$
\overline{\mathcal{D}}_N := \big\{ z_N = (x_i, v_i)_{i=1}^N \in (\mathbb{T}^d \times \mathbb{R}^d)^N : d_{\mathbb{T}^d}(x_i, x_j) \ge \varepsilon \ \forall i \ne j \big\},
$$
$$
\mathcal{D}_N^\circ := \big\{ z_N \in (\mathbb{T}^d \times \mathbb{R}^d)^N : d_{\mathbb{T}^d}(x_i, x_j) > \varepsilon \ \forall i \ne j \big\}.
$$
Particles evolve by free transport $\dot{x}_i = v_i$, $\dot{v}_i = 0$ in $\mathcal{D}_N^\circ$ and instantaneous equal-mass elastic reflection at binary contact $x_i - x_j = \varepsilon \omega$ ($\omega \in \mathbb{S}^{d-1}$, understood via the unique Euclidean representative of length $\varepsilon < 1/2$):
$$
v_i^+ = v_i^- - \big((v_i^- - v_j^-)\cdot \omega\big)\omega, \qquad
v_j^+ = v_j^- + \big((v_i^- - v_j^-)\cdot \omega\big)\omega.
$$
By Alexander's theorem (see Deng–Hani–Ma [DHM25, Prop. 1.2] and Hua [Hua26, Prop. 4.1]), outside an invariant Lebesgue-null singular set, the hard-sphere flow $\mathcal{H}_N(t) : \overline{\mathcal{D}}_N \to \overline{\mathcal{D}}_N$ exists globally, preserves Lebesgue measure, and conserves total particle number $N$, total momentum $\sum_{j=1}^N v_j(t)$, and total kinetic energy $\frac{1}{2}\sum_{j=1}^N |v_j(t)|^2$ identically for all $t \ge 0$.

Given an activity parameter $\alpha > 0$ and a nonnegative one-particle probability density $n_0 \ge 0$ on $\mathbb{T}^d \times \mathbb{R}^d$ with $\int_{\mathbb{T}^d \times \mathbb{R}^d} n_0(z)\,\mathrm{d}z = 1$, set $a_\varepsilon := \alpha \varepsilon^{-(d-1)}$. The initial grand-canonical ensemble on $\overline{\mathcal{D}} := \bigsqcup_{N \ge 0} \overline{\mathcal{D}}_N$ is given by
$$
W_{0,N}(z_N) := \mathcal{Z}_\varepsilon^{-1} a_\varepsilon^N \prod_{j=1}^N n_0(z_j)\, \mathbf{1}_{\overline{\mathcal{D}}_N}(z_N), \qquad
\mathcal{Z}_\varepsilon := \sum_{N=0}^\infty \frac{a_\varepsilon^N}{N!} \int_{\overline{\mathcal{D}}_N} \prod_{j=1}^N n_0(z_j)\,\mathrm{d}z_N,
$$
so that $\mathbb{P}(z^0 = z_N^0 \in A \subseteq \overline{\mathcal{D}}_N) = \frac{1}{N!}\int_A W_{0,N}(z_N)\,\mathrm{d}z_N$. Let $W_N(t, z_N) := W_{0,N}(\mathcal{H}_N(t)^{-1} z_N)$ be the push-forward density at time $t \ge 0$. For each $s \ge 1$, the rescaled $s$-particle correlation function is
$$
f_s(t, z_s) := a_\varepsilon^{-s} \sum_{n=0}^\infty \frac{1}{n!} \int_{(\mathbb{T}^d \times \mathbb{R}^d)^n} W_{s+n}(t, z_{s+n})\,\mathrm{d}z_{s+1}\cdots\mathrm{d}z_{s+n}.
$$

### 1.2 The $d$-Dimensional Hard-Sphere Boltzmann Equation and Imported Kinetic Theorem

The hard-sphere Boltzmann equation on $\mathbb{T}^d \times \mathbb{R}^d$ with collision rate $\alpha > 0$ is
$$
(\partial_t + v \cdot \nabla_x) n(t, x, v) = \alpha \mathcal{Q}(n, n)(t, x, v), \qquad n(0, x, v) = n_0(x, v),
\tag{1.1}
$$
where the bilinear collision operator $\mathcal{Q}$ is defined by
$$
\mathcal{Q}(f, g)(v) := \frac{1}{2} \int_{\mathbb{R}^d} \int_{\mathbb{S}^{d-1}} \big((v - v_1)\cdot \omega\big)_+ \big[ f(v') g(v_1') + g(v') f(v_1') - f(v) g(v_1) - g(v) f(v_1) \big]\,\mathrm{d}\omega\,\mathrm{d}v_1,
\tag{1.2}
$$
with $v' = v - ((v - v_1)\cdot\omega)\omega$ and $v_1' = v_1 + ((v - v_1)\cdot\omega)\omega$ (so $\mathcal{Q}(n,n)$ equals the exact collision integral in [DHM25, Def. 1.4] and [Hua26, Eq. (1.2)]).

We import the higher-dimensional periodic Boltzmann–Grad theorem proved by Zhixu Hua ([Hua26], Theorem 1.1):

> **Theorem 1.1 (Hua, arXiv:2609.29566, Theorem 1.1).** *Fix an integer $d \ge 4$ and $\beta > 0$. There exist constants $c_0 = c_0(d, \beta) > 0$ and $0 < \varepsilon_0 = \varepsilon_0(d, \beta) < e^{-e}$ such that for every $0 < \varepsilon \le \varepsilon_0$, if $\alpha, A, t_{\mathrm{fin}} > 0$ satisfy*
> $$
> \max(1, \alpha)\max(1, A) \le c_0 \sqrt{\log|\log\varepsilon|}, \qquad
> \max(1, \alpha)\max(1, A)\max(1, t_{\mathrm{fin}}) \le c_0 \log|\log\varepsilon|,
> \tag{1.3}
> $$
> *and $n_0 \ge 0$ on $\mathbb{T}^d \times \mathbb{R}^d$ satisfies $\int_{\mathbb{T}^d\times\mathbb{R}^d} n_0 = 1$, and $n$ is a nonnegative, mass-conserving mild solution of (1.1) on $[0, t_{\mathrm{fin}}]$ satisfying*
> $$
> \sup_{0 \le t \le t_{\mathrm{fin}}} \|e^{2\beta |v|^2} n(t)\|_{L^\infty_{x,v}} \le A, \qquad
> \|e^{2\beta |v|^2} \nabla_x n_0\|_{L^\infty_{x,v}} \le A,
> \tag{1.4}
> $$
> *then uniformly for $0 \le t \le t_{\mathrm{fin}}$ and $1 \le s \le |\log\varepsilon|$, the rescaled $s$-particle correlation functions satisfy*
> $$
> \big\| f_s(t) - n(t)^{\otimes s} \mathbf{1}_{\mathcal{D}_s^\circ} \big\|_{L^1((\mathbb{T}^d \times \mathbb{R}^d)^s)} \le \varepsilon^{1/(400d)}.
> \tag{1.5}
> $$

### 1.3 Main Results

Let $M(v) := (2\pi)^{-d/2} e^{-|v|^2/2}$ be the standard $d$-dimensional unit Maxwellian, and let $\mu_d > 0$ and $\tilde{\kappa}_d = \frac{2}{d+2}\kappa_d > 0$ be the exact $d$-dimensional hard-sphere viscosity and thermal diffusivity defined in Section 3.1.

#### Main Theorem 1 (Incompressible Navier–Stokes–Fourier Limit on $\mathbb{T}^d$, $d \ge 4$)

Fix $d \ge 4$. Let $(u, \rho, p) \in C^\infty([0, \tau_*] \times \mathbb{T}^d; \mathbb{R}^d \times \mathbb{R} \times \mathbb{R})$ be a smooth, spatially zero-mean solution on $[0, \tau_*]$ ($\tau_* > 0$) of the $d$-dimensional incompressible Navier–Stokes–Fourier (Boussinesq) system
$$
\begin{cases}
\partial_\tau u + (u \cdot \nabla_x) u - \mu_d \Delta_x u + \nabla_x p = 0, \\
\partial_\tau \rho + u \cdot \nabla_x \rho - \tilde{\kappa}_d \Delta_x \rho = 0, \\
\nabla_x \cdot u = 0, \qquad \theta = -\rho,
\end{cases}
\tag{1.6}
$$
with initial data $(u_0, \rho_0)$ satisfying $\nabla_x \cdot u_0 = 0$ and $\int_{\mathbb{T}^d} u_0 = 0$, $\int_{\mathbb{T}^d} \rho_0 = 0$ (where the first-order pressure perturbation $\rho_0 + \theta_0 = 0$ cancels identically). Let $\gamma_d := \int_{\mathbb{R}^d} M(v)^{3/4}\,\mathrm{d}v = (2\pi)^{d/8} (4/3)^{d/2}$. There exist constants $\delta_0, c_1, A_{\mathrm{NSF}} > 0$ (depending only on $d, \tau_*$, and the smooth norms of $(u, \rho)$ on $[0, \tau_*]$) such that for every $0 < \delta \le \delta_0$, the well-prepared initial density
$$
n_0^\delta(x, v) := M(v)\left[ 1 + \delta \left( \frac{2 + d - |v|^2}{2} \rho_0(x) + v \cdot u_0(x) \right) \right] + \delta^4 \big( M(v)^{3/4} - \gamma_d M(v) \big)
\tag{1.7}
$$
is strictly positive everywhere on $\mathbb{T}^d \times \mathbb{R}^d$ and satisfies $\int_{\mathbb{T}^d\times\mathbb{R}^d} n_0^\delta = 1$.

Consider the diameter-$\varepsilon$ hard-sphere system on $\mathbb{T}^d$ initialized from the grand-canonical ensemble with activity $a_\varepsilon = \delta^{-1}\varepsilon^{-(d-1)}$ ($\alpha = \delta^{-1}$) and one-particle density $n_0^\delta$. Let $c_0 = c_0(d, 1/10)$ and $\varepsilon_0 = \varepsilon_0(d, 1/10)$ be the constants from Theorem 1.1 for $\beta = 1/10$, and set
$$
c_{\mathrm{NSF}} := \min\!\left( \frac{c_0}{\max(1, A_{\mathrm{NSF}})}, \; \sqrt{\frac{c_0}{\max(1, A_{\mathrm{NSF}})\max(1, \tau_*)}} \right).
$$
For any joint scaling $(\varepsilon, \delta) \to (0, 0)$ satisfying $0 < \varepsilon \le \varepsilon_0$, $0 < \delta \le \delta_0$, and
$$
\delta^{-1} \le c_{\mathrm{NSF}} \sqrt{\log|\log\varepsilon|}
\tag{1.8}
$$
(or, when $(u, \rho)$ is global and $\tau_*$ is allowed to grow, $\delta^{-1} \max(1, A_{\mathrm{NSF}}) \le c_0 \sqrt{\log|\log\varepsilon|}$ and $\delta^{-2} \max(1, A_{\mathrm{NSF}}) \max(\delta, \tau_*) \le c_0 \log|\log\varepsilon|$):

1. **(One-particle correlation convergence)** Uniformly in $\tau \in [0, \tau_*]$ at $t = \tau/\delta$,
   $$
   \left\| f_1(\tau/\delta, \cdot, \cdot) - M(v)\left[1 + \delta\left(\frac{2+d-|v|^2}{2}\rho(\tau, x) + v \cdot u(\tau, x)\right)\right] \right\|_{L^1(\mathbb{T}^d \times \mathbb{R}^d)} \lesssim \delta^2 + \varepsilon^{1/(400d)}.
   $$
2. **(Empirical convergence in probability — untruncated)** For every $\tau \in [0, \tau_*]$ and every smooth test function $\psi \in C^\infty(\mathbb{T}^d)$, define the grand-canonical rescaled empirical density and velocity at $t = \tau/\delta$ by
   $$
   \rho_{\mathrm{em}}^{\mathrm{gc}}[\psi](\tau) := \frac{1}{\delta}\left( a_\varepsilon^{-1} \sum_{j=1}^N \psi(x_j(\tau/\delta)) - \int_{\mathbb{T}^d} \psi(x)\,\mathrm{d}x \right), \qquad
   u_{\mathrm{em}}^{\mathrm{gc}}[\psi](\tau) := \frac{1}{\delta} a_\varepsilon^{-1} \sum_{j=1}^N \psi(x_j(\tau/\delta))\, v_j(\tau/\delta),
   $$
   and likewise the self-normalized versions $\rho_{\mathrm{em}}[\psi](\tau), u_{\mathrm{em}}[\psi](\tau)$ with $a_\varepsilon^{-1}$ replaced by $N^{-1}\mathbf{1}_{N \ge 1}$ (as well as velocity-truncated versions with $\mathbf{1}_{|v_j| \le \varepsilon^{-1/(1600d)}}$). Then in probability as $(\varepsilon, \delta) \to (0, 0)$ under (1.8),
   $$
   \big( \rho_{\mathrm{em}}^{\mathrm{gc}}[\psi](\tau),\, u_{\mathrm{em}}^{\mathrm{gc}}[\psi](\tau) \big) \xrightarrow{\;\mathbb{P}\;} \left( \int_{\mathbb{T}^d} \psi(x)\rho(\tau, x)\,\mathrm{d}x,\; \int_{\mathbb{T}^d} \psi(x) u(\tau, x)\,\mathrm{d}x \right),
   \tag{1.9}
   $$
   and the identical convergence in probability holds for $\big(\rho_{\mathrm{em}}[\psi](\tau), u_{\mathrm{em}}[\psi](\tau)\big)$.

---

#### Main Theorem 2 (Compressible Euler Limit on $\mathbb{T}^d$, $d \ge 4$, Arbitrary Temperature Variation)

Fix $d \ge 4$. Let $(\rho, u, T) \in C^\infty([0, T_*] \times \mathbb{T}^d; \mathbb{R}_{>0} \times \mathbb{R}^d \times \mathbb{R}_{>0})$ be a smooth solution on $[0, T_*]$ ($T_* > 0$) of the $d$-dimensional compressible Euler system
$$
\begin{cases}
\partial_t \rho + \nabla_x \cdot (\rho u) = 0, \\
\partial_t (\rho u) + \nabla_x \cdot (\rho u \otimes u) + \nabla_x p = 0, \\
\partial_t E + \nabla_x \cdot \big((E + p) u\big) = 0, \\
p = \rho T, \qquad E = \frac{1}{2} \rho \big(|u|^2 + d T\big),
\end{cases}
\tag{1.10}
$$
normalized by $\int_{\mathbb{T}^d} \rho(0, x)\,\mathrm{d}x = 1$, with arbitrary positive bounds $0 < \rho_{\min} \le \rho(t,x) \le \rho_{\max} < \infty$ and $0 < T_{\min} \le T(t,x) \le T_{\max} < \infty$ on $[0, T_*] \times \mathbb{T}^d$ (**no restriction $T_{\max} < 2 T_{\min}$ is required**).

Let $\mathcal{M}(t,x,v) := \rho(t,x)(2\pi T(t,x))^{-d/2} \exp\big(-|v-u(t,x)|^2/(2T(t,x))\big)$ be the associated local Maxwellian, let $T_{\mathrm{glob}} := 2 T_{\max}$, $\mathcal{M}_*(v) := (2\pi T_{\mathrm{glob}})^{-d/2} \exp(-|v|^2/(2 T_{\mathrm{glob}}))$, and $\gamma_* := \int_{\mathbb{R}^d} \mathcal{M}_*(v)^{3/4}\,\mathrm{d}v$. Set
$$
m := \left\lfloor \frac{d}{2} \right\rfloor + 2, \qquad K := m.
$$
Let $F_1, \dots, F_K$ be the Hilbert-expansion terms constructed in Section 4.1 (with zero-mean macroscopic initial data $\int_{\mathbb{T}^d} \rho_j^0 = 0$ for $1 \le j \le K-1$ and $P_{\mathcal{M}} F_K \equiv 0$). There exist constants $\delta_0, A_{\mathrm{Eul}} > 0$ (depending only on $d, T_*$, and the smooth norms of $(\rho, u, T)$ and the chosen initial data of $(\rho_j, u_j, \theta_j)$) such that for every $0 < \delta \le \delta_0$, the well-prepared initial density
$$
n_0^\delta(x, v) := \mathcal{M}(0, x, v) + \sum_{j=1}^K \delta^j F_j(0, x, v) + \delta^{m + 1/2}\big(\mathcal{M}_*(v)^{3/4} - \gamma_* \mathcal{M}(0, x, v)\big)
\tag{1.11}
$$
is strictly positive everywhere on $\mathbb{T}^d \times \mathbb{R}^d$ and satisfies $\int_{\mathbb{T}^d\times\mathbb{R}^d} n_0^\delta = 1$.

Consider the diameter-$\varepsilon$ hard-sphere system on $\mathbb{T}^d$ initialized from the grand-canonical ensemble with activity $a_\varepsilon = \delta^{-1}\varepsilon^{-(d-1)}$ ($\alpha = \delta^{-1}$) and density $n_0^\delta$. Set $\beta_{\mathrm{Eul}} := (24 T_{\max})^{-1}$, let $c_0 = c_0(d, \beta_{\mathrm{Eul}})$ and $\varepsilon_0 = \varepsilon_0(d, \beta_{\mathrm{Eul}})$ be the constants from Theorem 1.1, and set
$$
c_{\mathrm{Eul}} := \frac{c_0}{\max(1, A_{\mathrm{Eul}})}.
$$
For any joint scaling $(\varepsilon, \delta) \to (0, 0)$ satisfying $0 < \varepsilon \le \varepsilon_0$, $0 < \delta \le \delta_0$, and
$$
\delta^{-1} \le c_{\mathrm{Eul}} \min\!\left( \sqrt{\log|\log\varepsilon|},\; \frac{\log|\log\varepsilon|}{\max(1, T_*)} \right):
\tag{1.12}
$$

1. **(One-particle correlation convergence)** Uniformly in $t \in [0, T_*]$,
   $$
   \big\| f_1(t, \cdot, \cdot) - \mathcal{M}(t, \cdot, \cdot) \big\|_{L^1(\mathbb{T}^d \times \mathbb{R}^d)} \lesssim \delta + \varepsilon^{1/(400d)}.
   $$
2. **(Empirical convergence in probability — untruncated)** For every $t \in [0, T_*]$ and every $\psi \in C^\infty(\mathbb{T}^d)$, define the grand-canonical empirical density, momentum, and total energy
   $$
   \rho_{\mathrm{em}}^{\mathrm{gc}}[\psi](t) := a_\varepsilon^{-1} \sum_{j=1}^N \psi(x_j(t)), \qquad
   J_{\mathrm{em}}^{\mathrm{gc}}[\psi](t) := a_\varepsilon^{-1} \sum_{j=1}^N \psi(x_j(t))\, v_j(t), \qquad
   E_{\mathrm{em}}^{\mathrm{gc}}[\psi](t) := a_\varepsilon^{-1} \sum_{j=1}^N \psi(x_j(t))\, \frac{|v_j(t)|^2}{2},
   $$
   and likewise the self-normalized versions $(\rho_{\mathrm{em}}[\psi](t), J_{\mathrm{em}}[\psi](t), E_{\mathrm{em}}[\psi](t))$ with $N^{-1}\mathbf{1}_{N \ge 1}$. Then in probability as $(\varepsilon, \delta) \to (0, 0)$ under (1.12),
   $$
   \big(\rho_{\mathrm{em}}^{\mathrm{gc}}[\psi](t),\, J_{\mathrm{em}}^{\mathrm{gc}}[\psi](t),\, E_{\mathrm{em}}^{\mathrm{gc}}[\psi](t)\big) \xrightarrow{\;\mathbb{P}\;} \int_{\mathbb{T}^d} \psi(x)\big(\rho(t,x),\, \rho(t,x) u(t,x),\, E(t,x)\big)\,\mathrm{d}x,
   \tag{1.13}
   $$
   and the identical convergence in probability holds for the self-normalized empirical fields.

---

## 2. $d$-Dimensional Hard-Sphere Linearized Boltzmann Theory ($d \ge 4$)

We establish all dimension-dependent spectral, kernel, bilinear, and pseudo-inverse estimates in $\mathbb{R}^d$ ($d \ge 4$) from first principles so that no 2D/3D-restricted theorem is invoked.

### 2.1 Collision Frequency and Linearized Operator

For the unit Maxwellian $M(v) = (2\pi)^{-d/2} e^{-|v|^2/2}$, define the symmetric linearized operator $L$ and bilinear operator $\Gamma$ on $L^2(\mathbb{R}^d)$ by
$$
L h := M^{-1/2}\big(\mathcal{Q}(M, M^{1/2} h) + \mathcal{Q}(M^{1/2} h, M)\big) = -\nu_d(v) h + K h,
$$
$$
\Gamma(h_1, h_2) := M^{-1/2} \mathcal{Q}(M^{1/2} h_1, M^{1/2} h_2).
$$
Let $c_d := \int_{\mathbb{S}^{d-1}} (e_1 \cdot \omega)_+\,\mathrm{d}\omega$. Writing $\omega = (\cos\theta, \sin\theta\,\omega')$ with $\theta \in [0, \pi/2]$ and $\omega' \in \mathbb{S}^{d-2}$ gives
$$
c_d = |\mathbb{S}^{d-2}| \int_0^{\pi/2} \cos\theta \sin^{d-2}\theta\,\mathrm{d}\theta = \frac{|\mathbb{S}^{d-2}|}{d-1} = |\mathbb{B}^{d-1}| = \frac{\pi^{(d-1)/2}}{\Gamma\big((d+1)/2\big)}.
\tag{2.1}
$$
Hence the collision frequency is
$$
\nu_d(v) = c_d \int_{\mathbb{R}^d} |v - v_1| M(v_1)\,\mathrm{d}v_1.
\tag{2.2}
$$

**Lemma 2.1 (Two-sided linear bounds on $\nu_d$).** *Let $\bar{r}_d := \int_{\mathbb{R}^d} |v_1| M(v_1)\,\mathrm{d}v_1 = \sqrt{2}\,\Gamma\big(\frac{d+1}{2}\big)/\Gamma\big(\frac{d}{2}\big)$. For all $v \in \mathbb{R}^d$,*
$$
c_d \max(|v|, \bar{r}_d) \le \nu_d(v) \le c_d (|v| + \bar{r}_d).
$$
*In particular, there exist constants $0 < \nu_{d,-} \le \nu_{d,+} < \infty$ such that $\nu_{d,-} \langle v \rangle \le \nu_d(v) \le \nu_{d,+} \langle v \rangle$, where $\langle v \rangle := (1 + |v|^2)^{1/2}$.*

*Proof.* By symmetry $v_1 \mapsto -v_1$ of $M$, $\frac{1}{2}(|v - v_1| + |v + v_1|) \ge \max(|v|, |v_1|)$. Integrating against $c_d M(v_1)\,\mathrm{d}v_1$ yields $\nu_d(v) \ge c_d \max(|v|, \bar{r}_d)$. The upper bound follows immediately from $|v - v_1| \le |v| + |v_1|$. $\square$

We define the weighted norm $\|h\|_\nu := \|\nu_d^{1/2} h\|_{L^2(\mathbb{R}^d)}$.

### 2.2 Exact $d$-Dimensional Gain Kernels and Weighted Grad Estimates

From (1.2), $\mathcal{Q}(M, M^{1/2} h) = \mathcal{Q}(M^{1/2} h, M)$, so using the Maxwellian energy-conservation identity $M(v) M(v_1) = M(v') M(v_1')$ we obtain the exact decomposition
$$
L h = -\nu_d h + K h, \qquad K := K_{2,a} + K_{2,b} - K_1,
\tag{2.3a}
$$
where $K_1 h(v) = \int_{\mathbb{R}^d} k_1(v, v_1) h(v_1)\,\mathrm{d}v_1$ is the loss-exchange operator with kernel
$$
k_1(v, v_1) = c_d |v - v_1| M(v)^{1/2} M(v_1)^{1/2},
\tag{2.3b}
$$
and the two gain operators correspond respectively to evaluating $h$ at the post-collisional velocities $v' = v - ((v - v_1)\cdot\omega)\omega$ and $v_1' = v_1 + ((v - v_1)\cdot\omega)\omega$:
$$
(K_{2,a} h)(v) := \int_{\mathbb{R}^d} \int_{\mathbb{S}^{d-1}} ((v - v_1)\cdot\omega)_+ M(v_1)^{1/2} M(v_1')^{1/2} h(v')\,\mathrm{d}\omega\,\mathrm{d}v_1,
\tag{2.4a}
$$
$$
(K_{2,b} h)(v) := \int_{\mathbb{R}^d} \int_{\mathbb{S}^{d-1}} ((v - v_1)\cdot\omega)_+ M(v_1)^{1/2} M(v')^{1/2} h(v_1')\,\mathrm{d}\omega\,\mathrm{d}v_1.
\tag{2.4b}
$$
In dimension $d = 3$ the two kernels $k_{2,a}$ and $k_{2,b}$ happen to coincide, whereas in every dimension $d \ge 4$ they are **distinct** integral operators (doubling $k_{2,a}$ would violate energy conservation, as verified explicitly below). We derive both kernels from (1.2).

Fix $v \in \mathbb{R}^d$ and parameterize $v_1 - v = -\rho \omega + z$ with $\rho := (v - v_1)\cdot\omega > 0$ (on the support of $((v - v_1)\cdot\omega)_+$) and $z \in \omega^\perp \cong \mathbb{R}^{d-1}$, so that $v' = v - \rho\omega$, $v_1' = v + z$, $(v' - v) \perp (v_1' - v)$, and $v_1 = v' + v_1' - v$.

1. **First gain kernel $k_{2,a}(v, v')$:** Set $w := v' - v = -\rho\omega$ ($|w| = \rho$). In spherical coordinates on $\mathbb{R}^d$, $\mathrm{d}v' = \rho^{d-1}\,\mathrm{d}\rho\,\mathrm{d}\omega$, so the Carleman Jacobian is
   $$
   ((v - v_1)\cdot\omega)_+\,\mathrm{d}v_1\,\mathrm{d}\omega = \rho\,\mathrm{d}\rho\,\mathrm{d}\omega\,\mathrm{d}\mathcal{H}^{d-1}(z) = \frac{1}{|v' - v|^{d-2}}\,\mathrm{d}v'\,\mathrm{d}\mathcal{H}^{d-1}(z),
   \tag{2.5a}
   $$
   where $z$ ranges over the hyperplane $w^\perp = (v' - v)^\perp$. Decomposing $v = v_\parallel + v_\perp$ with $v_\parallel = \frac{v\cdot w}{|w|^2} w$ and $v_\perp \in w^\perp$ gives $v_1' = v_\parallel + (v_\perp + z)$ and $v_1 = (v_\parallel + w) + (v_\perp + z)$, whence
   $$
   |v_1'|^2 + |v_1|^2 = |v_\parallel|^2 + |v_\parallel + w|^2 + 2|v_\perp + z|^2 = \frac{1}{2}|v' - v|^2 + \frac{(|v'|^2 - |v|^2)^2}{2|v' - v|^2} + 2|v_\perp + z|^2.
   \tag{2.5b}
   $$
   Since $M(v_1)^{1/2} M(v_1')^{1/2} = (2\pi)^{-d/2} \exp(-\frac{1}{4}(|v_1|^2 + |v_1'|^2))$ and $\int_{w^\perp} e^{-\frac{1}{2}|v_\perp + z|^2}\,\mathrm{d}\mathcal{H}^{d-1}(z) = (2\pi)^{(d-1)/2}$, we obtain
   $$
   k_{2,a}(v, v') = \frac{1}{\sqrt{2\pi}} \frac{1}{|v - v'|^{d-2}} \exp\!\left( -\frac{1}{8}|v - v'|^2 - \frac{(|v|^2 - |v'|^2)^2}{8|v - v'|^2} \right).
   \tag{2.6a}
   $$

2. **Second gain kernel $k_{2,b}(v, u)$ (where $u = v_1' = v + z$):** Write $z = s \hat{z}$ with $s = |z| > 0$ and $\hat{z} \in \mathbb{S}^{d-1} \cap \omega^\perp \cong \mathbb{S}^{d-2}$. By $O(d)$-invariance on the Stiefel manifold $V_2(\mathbb{R}^d) = \{(\hat{z}, \omega) \in \mathbb{S}^{d-1}\times\mathbb{S}^{d-1} : \hat{z}\cdot\omega = 0\}$, $\mathrm{d}\sigma_{d-2}(\hat{z})\,\mathrm{d}\sigma_{d-1}(\omega) = \mathrm{d}\sigma_{d-2}(\omega)\,\mathrm{d}\sigma_{d-1}(\hat{z})$, so
   $$
   \mathrm{d}\mathcal{H}^{d-1}(z)\,\mathrm{d}\omega = s^{d-2}\,\mathrm{d}s\,\mathrm{d}\sigma_{d-2}(\hat{z})\,\mathrm{d}\sigma_{d-1}(\omega) = \frac{1}{|z|}\,\mathrm{d}z\,\mathrm{d}\sigma_{d-2}(\omega),
   $$
   where $\omega$ now ranges over $\mathbb{S}^{d-1} \cap z^\perp \cong \mathbb{S}^{d-2}$. Next parameterize $w' := v' - v = -\rho\omega \in z^\perp \cong \mathbb{R}^{d-1}$ in spherical coordinates on $z^\perp$: $\mathrm{d}\mathcal{H}^{d-1}(w') = \rho^{d-2}\,\mathrm{d}\rho\,\mathrm{d}\sigma_{d-2}(\omega)$, hence $\rho\,\mathrm{d}\rho\,\mathrm{d}\sigma_{d-2}(\omega) = |w'|^{-(d-3)}\,\mathrm{d}\mathcal{H}^{d-1}(w')$. Setting $u := v_1' = v + z$ (so $z = u - v$ and $v_1 = u + w'$) yields the exact second Carleman Jacobian
   $$
   ((v - v_1)\cdot\omega)_+\,\mathrm{d}v_1\,\mathrm{d}\omega = \frac{1}{|u - v|} \frac{1}{|w'|^{d-3}}\,\mathrm{d}u\,\mathrm{d}\mathcal{H}^{d-1}(w'), \qquad w' \in (u - v)^\perp.
   \tag{2.5c}
   $$
   Decomposing $v = \tilde{v}_\parallel + \tilde{v}_\perp$ with $\tilde{v}_\parallel = \frac{v\cdot z}{|z|^2} z$ and $\tilde{v}_\perp \in z^\perp = (u - v)^\perp$, we have $v' = \tilde{v}_\parallel + (\tilde{v}_\perp + w')$ and $v_1 = (\tilde{v}_\parallel + z) + (\tilde{v}_\perp + w')$, so
   $$
   |v'|^2 + |v_1|^2 = \frac{1}{2}|u - v|^2 + \frac{(|u|^2 - |v|^2)^2}{2|u - v|^2} + 2|\tilde{v}_\perp + w'|^2.
   \tag{2.5d}
   $$
   Integrating $M(v_1)^{1/2} M(v')^{1/2} = (2\pi)^{-d/2}\exp(-\frac{1}{4}(|v'|^2 + |v_1|^2))$ over $w' \in (u - v)^\perp$ produces the exact second gain kernel
   $$
   k_{2,b}(v, u) = \frac{1}{(2\pi)^{d/2}} \frac{1}{|u - v|} \exp\!\left( -\frac{1}{8}|u - v|^2 - \frac{(|u|^2 - |v|^2)^2}{8|u - v|^2} \right) \int_{(u - v)^\perp} \frac{1}{|w'|^{d-3}} e^{-\frac{1}{2}|\tilde{v}_\perp + w'|^2}\,\mathrm{d}\mathcal{H}^{d-1}(w').
   \tag{2.6b}
   $$
   Note that because $u - v \perp (u - v)^\perp$, the orthogonal projections of $v$ and $u$ onto $(u - v)^\perp$ are identical ($\tilde{u}_\perp = \tilde{v}_\perp$), so $k_{2,b}(v, u) = k_{2,b}(u, v)$ is **strictly symmetric** in $(v, u)$. At $d = 3$, $|w'|^{d-3} = 1$, the transverse Gaussian integral equals $2\pi$, and (2.6b) collapses to (2.6a); for $d \ge 4$, $k_{2,a}$ has singularity $|v - v'|^{-(d-2)}$ while $k_{2,b}$ has the milder singularity $|v - v'|^{-1}$.

3. **Exact energy-conservation check at $v = 0$:** Take $h(v) := |v|^2 M(v)^{1/2} \in \mathrm{Ker}\,L$. At $v = 0$, $h(0) = 0$ (so $-\nu_d(0) h(0) = 0$) and $\tilde{v}_\perp = 0$. Evaluating each kernel directly at $v = 0$:
   - $(K_1 h)(0) = (2\pi)^{-d/4} c_d \mathbb{E}_M[|u|^3] = (2\pi)^{-d/4} |\mathbb{S}^{d-1}| \frac{d + 1}{\sqrt{2\pi}}$,
   - $(K_{2,a} h)(0) = (2\pi)^{-d/4} (2\pi)^{-1/2} |\mathbb{S}^{d-1}| \int_0^\infty r^3 e^{-r^2/2}\,\mathrm{d}r = (2\pi)^{-d/4} |\mathbb{S}^{d-1}| \frac{2}{\sqrt{2\pi}} = \frac{2}{d + 1}(K_1 h)(0)$,
   - Since $\int_{\mathbb{R}^{d-1}} |w'|^{-(d-3)} e^{-\frac{1}{2}|w'|^2}\,\mathrm{d}w' = |\mathbb{S}^{d-2}| \int_0^\infty \rho e^{-\rho^2/2}\,\mathrm{d}\rho = |\mathbb{S}^{d-2}|$,
     $$
     (K_{2,b} h)(0) = (2\pi)^{-d/4} (2\pi)^{-d/2} |\mathbb{S}^{d-2}| |\mathbb{S}^{d-1}| \int_0^\infty r^d e^{-r^2/2}\,\mathrm{d}r = (2\pi)^{-d/4} |\mathbb{S}^{d-1}| \frac{d - 1}{\sqrt{2\pi}} = \frac{d - 1}{d + 1}(K_1 h)(0).
     $$
   Hence $L h(0) = (K_{2,a} + K_{2,b} - K_1) h(0) = \big(\frac{2}{d+1} + \frac{d-1}{d+1} - 1\big) K_1 h(0) = 0$ identically for every $d \ge 2$ (whereas erroneously using $2 K_{2,a}$ would give $(2 K_{2,a} - K_1) h(0) = -\frac{d - 3}{d + 1} K_1 h(0) \ne 0$ for all $d \ge 4$).

**Lemma 2.2 (Weighted Grad kernel and $L^p$ regularizing for $k = k_{2,a} + k_{2,b} - k_1$ in $d \ge 3$).** *Fix $d \ge 3$ and any $0 \le \gamma < 1/4$. Let $k(v, v') := k_{2,a}(v, v') + k_{2,b}(v, v') - k_1(v, v')$, and for any $R > 0$ define the truncated weight $w_{R,\gamma}(v) := \exp(\gamma \min(|v|^2, R^2))$. Then there exist constants $C_\gamma, c_\gamma > 0$ independent of $R$ such that*
$$
\frac{w_{R,\gamma}(v)}{w_{R,\gamma}(v')} |k(v, v')| \le C_\gamma \left[ \left(\frac{1}{|v - v'|^{d-2}} + \frac{1}{|v - v'|}\right) \exp\!\left(-c_\gamma |v - v'|^2 - c_\gamma \frac{(|v|^2 - |v'|^2)^2}{|v - v'|^2}\right) + |v - v'| e^{-c_\gamma(|v|^2 + |v'|^2)} \right],
\tag{2.7}
$$
*and uniformly in $v \in \mathbb{R}^d$ and $R > 0$,*
$$
\int_{\mathbb{R}^d} \frac{w_{R,\gamma}(v)}{w_{R,\gamma}(v')} |k(v, v')|\,\mathrm{d}v' \le \frac{C_\gamma'}{1 + |v|}.
\tag{2.8}
$$
*Moreover, for $\ell \ge 0$, the polynomially weighted kernel $k_\ell(v, v') := \langle v \rangle^\ell \langle v' \rangle^{-\ell} k(v, v')$ also satisfies $\int_{\mathbb{R}^d} |k_\ell(v, v')|\,\mathrm{d}v' \le C_\ell (1 + |v|)^{-1}$.*

*Proof.* Since $s \mapsto \min(s, R^2)$ is nondecreasing and $1$-Lipschitz, $\min(|v|^2, R^2) - \min(|v'|^2, R^2) \le (|v|^2 - |v'|^2)_+$. Set $a_\gamma := \frac{1}{4} - \gamma > 0$ and $c_\gamma := \frac{1}{2} a_\gamma > 0$.
- **First gain $k_{2,a}$:** If $|v| > |v'|$, energy conservation $|v|^2 - |v'|^2 = |v_1'|^2 - |v_1|^2$ gives $M(v_1)^{1/2} M(v_1')^{1/2} e^{\gamma(|v|^2 - |v'|^2)} = (2\pi)^{-d/2} e^{-(\frac{1}{4}-\gamma)|v_1'|^2 - (\frac{1}{4}+\gamma)|v_1|^2} \le (2\pi)^{-d/2} e^{-a_\gamma(|v_1'|^2 + |v_1|^2)}$ (and trivially when $|v| \le |v'|$ with $w_{R,\gamma}(v)/w_{R,\gamma}(v') \le 1$ and $a_\gamma \le 1/4$). Substituting (2.5b) and integrating $e^{-2 a_\gamma |v_\perp + z|^2}$ over $z \in (v'-v)^\perp \cong \mathbb{R}^{d-1}$ yields $(\frac{\pi}{2 a_\gamma})^{(d-1)/2}$, giving the $|v - v'|^{-(d-2)}$ term in (2.7).
- **Second gain $k_{2,b}$:** Writing $u = v_1'$ in (2.4b), energy conservation reads $|v|^2 - |u|^2 = |v'|^2 - |v_1|^2$, so for $|v| > |u|$, $M(v_1)^{1/2} M(v')^{1/2} e^{\gamma(|v|^2 - |u|^2)} = (2\pi)^{-d/2} e^{-(\frac{1}{4}-\gamma)|v'|^2 - (\frac{1}{4}+\gamma)|v_1|^2} \le (2\pi)^{-d/2} e^{-a_\gamma(|v'|^2 + |v_1|^2)}$ (and again trivially when $|v| \le |u|$). Substituting (2.5d) into (2.5c), the transverse integral over $w' \in (u - v)^\perp \cong \mathbb{R}^{d-1}$ is bounded uniformly in $\tilde{v}_\perp \in \mathbb{R}^{d-1}$ by the Hardy–Littlewood symmetric decreasing rearrangement inequality (since both $|w'|^{-(d-3)}$ and $e^{-2 a_\gamma |w'|^2}$ are radial and nonincreasing on $\mathbb{R}^{d-1}$, and $d - 3 < d - 1$):
  $$
  \int_{\mathbb{R}^{d-1}} \frac{1}{|w'|^{d-3}} e^{-2 a_\gamma |\tilde{v}_\perp + w'|^2}\,\mathrm{d}w'
  \le \int_{\mathbb{R}^{d-1}} \frac{1}{|w'|^{d-3}} e^{-2 a_\gamma |w'|^2}\,\mathrm{d}w'
  = |\mathbb{S}^{d-2}| \int_0^\infty \rho e^{-2 a_\gamma \rho^2}\,\mathrm{d}\rho
  = \frac{|\mathbb{S}^{d-2}|}{4 a_\gamma} < \infty.
  $$
  This yields the $|v - v'|^{-1}$ term in (2.7).
- **Loss-exchange $k_1$:** For $|v| > |v'|$, $M(v)^{1/2} M(v')^{1/2} e^{\gamma(|v|^2 - |v'|^2)} = (2\pi)^{-d/2} e^{-(\frac{1}{4}-\gamma)|v|^2 - (\frac{1}{4}+\gamma)|v'|^2} \le (2\pi)^{-d/2} e^{-a_\gamma(|v|^2 + |v'|^2)}$, yielding the last term in (2.7).

For (2.8), the loss-exchange integral is $\le C e^{-\frac{c_\gamma}{2}|v|^2} \le C'(1+|v|)^{-1}$. For both gain terms ($p \in \{d - 2, 1\}$), changing variables to $w = v' - v = r\theta$ ($r > 0$, $\theta \in \mathbb{S}^{d-1}$) with $t = \cos\varphi = \frac{v\cdot\theta}{|v|} \in [-1, 1]$ gives (since $d \ge 3 \implies (1 - t^2)^{(d-3)/2} \le 1$ and $d - 1 - p \in \{1, d - 2\} \ge 1$)
$$
\int_{\mathbb{R}^d} \frac{e^{-c_\gamma |w|^2 - c_\gamma \frac{(|v'|^2 - |v|^2)^2}{|w|^2}}}{|w|^p}\,\mathrm{d}w
= |\mathbb{S}^{d-2}| \int_0^\infty r^{d - 1 - p} e^{-c_\gamma r^2} \left( \int_{-1}^1 e^{-c_\gamma(2|v|t + r)^2} (1 - t^2)^{(d-3)/2}\,\mathrm{d}t \right) \mathrm{d}r.
$$
The inner integral is bounded simultaneously by $2$ and by $\int_{-\infty}^\infty e^{-c_\gamma(2|v|t + r)^2}\,\mathrm{d}t = \frac{\sqrt{\pi / c_\gamma}}{2|v|}$, while $\int_0^\infty r^{d - 1 - p} e^{-c_\gamma r^2}\,\mathrm{d}r < \infty$ for both $p = d - 2$ and $p = 1$, proving (2.8). For the polynomial weight $\langle v \rangle^\ell \langle v' \rangle^{-\ell} \le C_\ell (1 + |v - v'|^\ell)$, absorb $(1 + |v - v'|^\ell)$ by halving $c_\gamma$. $\square$

### 2.3 Compactness, Spectral Gap, Bilinear Bounds, and $L^{-1}$ Exponential Decay

**Lemma 2.3 (Spectral gap and bilinear estimates in $d \ge 4$).**
1. *The operator $K : L^2(\mathbb{R}^d) \to L^2(\mathbb{R}^d)$ is compact and self-adjoint. Consequently, $-L = \nu_d - K$ is self-adjoint, nonnegative, has $(d+2)$-dimensional kernel*
   $$
   \mathrm{Ker}\, L = \mathrm{span}\!\left\{ \psi_0 := M^{1/2},\quad \psi_i := v_i M^{1/2}\ (1 \le i \le d),\quad \psi_{d+1} := \frac{|v|^2 - d}{\sqrt{2d}} M^{1/2} \right\}
   $$
   *(an orthonormal basis of $\mathrm{Ker}\, L$ in $L^2(\mathbb{R}^d)$), and satisfies the coercivity estimate*
   $$
   \langle -L g, g \rangle_{L^2(\mathbb{R}^d)} \ge c_d^{\mathrm{gap}} \|(I - P) g\|_\nu^2 \qquad \forall g \in D(L),
   \tag{2.9}
   $$
   *where $P$ is the $L^2_v$-orthogonal projection onto $\mathrm{Ker}\, L$ and $c_d^{\mathrm{gap}} > 0$.*
2. *(Bilinear $L^2_v$ bound) For all $f, g, h$, $\Gamma(f, g) \in (\mathrm{Ker}\, L)^\perp$ and*
   $$
   \big|\langle \Gamma(f, g), h \rangle_{L^2(\mathbb{R}^d)}\big| \le C_d \big(\|f\|_{L^2_v} \|g\|_\nu + \|f\|_\nu \|g\|_{L^2_v}\big) \|h\|_\nu.
   \tag{2.10}
   $$
3. *(Bilinear $L^\infty_v$ bound) For any $\ell > d$,*
   $$
   \big|\langle v \rangle^\ell \Gamma(\langle v \rangle^{-\ell} h_1, \langle v \rangle^{-\ell} h_2)(v)\big| \le C_{d,\ell} (1 + |v|) \|h_1\|_{L^\infty_v} \|h_2\|_{L^\infty_v}.
   \tag{2.11}
   $$

*Proof.* (1) By (2.7) with $\gamma = 0$, $|k(v, v')| \le C (|v - v'|^{-(d-2)} + |v - v'|^{-1}) e^{-c |v-v'|^2} + C |v - v'| e^{-c(|v|^2 + |v'|^2)}$. Cutting off with the symmetric indicator $\chi_{N,\eta}(v,v') := \mathbf{1}_{\min(|v|,|v'|) \le N}\mathbf{1}_{\max(|v|,|v'|) \le 2N}\mathbf{1}_{|v - v'| \ge \eta}$ gives a Hilbert–Schmidt kernel $k_{N,\eta} = \chi_{N,\eta} k$, while the symmetric remainder $k - k_{N,\eta}$ has row and column $L^1$ norms bounded by $C(N^{-1} + e^{-c N^2/2} + \eta^2) \to 0$ as $N \to \infty, \eta \to 0$ (since $\int_{|w|<\eta} |w|^{-(d-2)}\,\mathrm{d}w = \frac{|\mathbb{S}^{d-1}|}{2}\eta^2$ and $\int_{|w|<\eta} |w|^{-1}\,\mathrm{d}w = \frac{|\mathbb{S}^{d-1}|}{d-1}\eta^{d-1} \le C_d \eta^2$ for $\eta \le 1$, $d \ge 4$). By Schur's test, $K$ is a norm limit of Hilbert–Schmidt operators, hence compact on $L^2(\mathbb{R}^d)$. By Weyl's essential spectrum theorem and $\nu_d(v) \ge \nu_{d,-} > 0$, $\sigma_{\mathrm{ess}}(-L) \subset [\nu_{d,-}, \infty)$. Since $\langle -L g, g \rangle = \frac{1}{4}\iiint ((v-v_1)\cdot\omega)_+ M(v)M(v_1) (g' M'^{-1/2} + g_1' M_1'^{-1/2} - g M^{-1/2} - g_1 M_1^{-1/2})^2\,\mathrm{d}\omega\,\mathrm{d}v_1\,\mathrm{d}v \ge 0$ vanishes iff $g \in \mathrm{Ker}\, L$, $-L$ has a strictly positive spectral gap $\lambda_d > 0$ on $(\mathrm{Ker}\, L)^\perp$. Combining $\langle -L g, g \rangle \ge \lambda_d \|(I-P)g\|_{L^2}^2$ with $\langle -L g, g \rangle = \|g\|_\nu^2 - \langle K g, g \rangle \ge \|g\|_\nu^2 - \|K\|_{L^2 \to L^2} \|g\|_{L^2}^2$ on $g = (I-P)g$ gives (2.9) with $c_d^{\mathrm{gap}} = \frac{\lambda_d}{\lambda_d + \|K\| + 1} > 0$. Orthonormality of $\{\psi_0, \dots, \psi_{d+1}\}$ follows from $\mathbb{E}_M[|v|^2] = d$, $\mathbb{E}_M[|v|^4] = d(d+2)$, giving $\frac{1}{2d}\mathbb{E}_M[(|v|^2 - d)^2] = \frac{d(d+2)-d^2}{2d} = 1$.

(2) For the gain part $\Gamma_+(f,g)$, symmetry in $(f,g)$ reduces to bounding $\iiint ((v-v_1)\cdot\omega)_+ M(v_1)^{1/2} |f(v')| |g(v_1')| |h(v)|\,\mathrm{d}\omega\,\mathrm{d}v_1\,\mathrm{d}v$. By Cauchy–Schwarz with weight $((v-v_1)\cdot\omega)_+ M(v_1)^{1/2}$, the $h$-factor is $\le C \|h\|_\nu$, while the $(f,g)$-factor after the pre-post involution $(v,v_1) \leftrightarrow (v',v_1')$ (using $M(v_1')^{1/2} \le 1$ and $((v-v_1)\cdot\omega)_+ \le |v| + |v_1|$) is bounded by
$$
\left( c_d \iint (|v| + |v_1|) |f(v)|^2 |g(v_1)|^2\,\mathrm{d}v\,\mathrm{d}v_1 \right)^{1/2} \le C_d \big(\|f\|_\nu \|g\|_{L^2_v} + \|f\|_{L^2_v} \|g\|_\nu\big).
$$
The loss part $\Gamma_-(f,g)$ is immediate from $|v-v_1| \le (1+|v|)(1+|v_1|)$ and Cauchy–Schwarz on $M(v_1)^{1/2}$.

(3) Since $|v|^2 \le |v'|^2 + |v_1'|^2$, we have $\langle v \rangle^\ell \le 2^{\ell/2}(\langle v' \rangle^\ell + \langle v_1' \rangle^\ell)$, so $\langle v \rangle^\ell \langle v' \rangle^{-\ell} \langle v_1' \rangle^{-\ell} \le 2^{\ell/2}(\langle v_1' \rangle^{-\ell} + \langle v' \rangle^{-\ell}) \le 2^{\ell/2 + 1}$. In $\Gamma_+$, integrating $((v-v_1)\cdot\omega)_+ M(v_1)^{1/2}$ over $(\omega, v_1)$ gives $\le C (1 + |v|)$ directly (and for $\Gamma_-$, $\int |v-v_1| M(v_1)^{1/2} \langle v_1 \rangle^{-\ell}\,\mathrm{d}v_1 \le C (1+|v|)$ for $\ell > d$, in fact any $\ell \ge 0$). $\square$

**Proposition 2.4 (Self-contained $d$-dimensional Grad–Caflisch exponential decay for $L^{-1}$ and $\mathcal{L}_{\mathcal{M}}^{-1}$).**
1. *For every $d \ge 4$ and every $0 \le \gamma < 1/4$, the pseudo-inverse $L^{-1} : (\mathrm{Ker}\, L)^\perp \to (\mathrm{Ker}\, L)^\perp$ satisfies*
   $$
   \big\| e^{\gamma |v|^2} L^{-1} h \big\|_{L^\infty(\mathbb{R}^d)} \le C_{d,\gamma} \big\| e^{\gamma |v|^2} h \big\|_{L^\infty(\mathbb{R}^d)}.
   \tag{2.12}
   $$
2. *For any local Maxwellian $\mathcal{M}(v) = \rho(2\pi T)^{-d/2} e^{-|v-u|^2/(2T)}$ with $\rho > 0$, $T > 0$, define $\mathcal{L}_{\mathcal{M}} F := \mathcal{Q}(\mathcal{M}, F) + \mathcal{Q}(F, \mathcal{M})$. Under the rescaling $\xi = (v - u)/\sqrt{T}$, $\mathcal{L}_{\mathcal{M}}(\mathcal{M}^{1/2} f(\xi)) = \rho T^{1/2} \mathcal{M}^{1/2} (L f)(\xi)$. Consequently, for every $\eta \in (0, 1/2)$ and every $H \in (\mathrm{Ker}\,\mathcal{L}_{\mathcal{M}})^\perp$ (i.e. $\int \{1, v, |v|^2\} H\,\mathrm{d}v = 0$),*
   $$
   \big\| \mathcal{M}^{-(1-\eta)} \mathcal{L}_{\mathcal{M}}^{-1} H \big\|_{L^\infty(\mathbb{R}^d)} \le C_{d,\eta} \rho^{-1} T^{-1/2} \big\| \mathcal{M}^{-(1-\eta)} H \big\|_{L^\infty(\mathbb{R}^d)}.
   \tag{2.13}
   $$

*Proof.* (1) Let $f = L^{-1} h \in (\mathrm{Ker}\, L)^\perp$. By (2.9), $\|f\|_{L^2_v} \le C \|h\|_{L^2_v} \le C' \|e^{\gamma|v|^2} h\|_\infty$. Rewrite $L f = h$ as
$$
f(v) = \nu_d(v)^{-1} (K f)(v) - \nu_d(v)^{-1} h(v).
\tag{2.14}
$$
First we bootstrap $f$ from $L^2(\mathbb{R}^d)$ to $L^\infty(\mathbb{R}^d)$. By (2.7) at $\gamma = 0$, $|k(v, v')| \le C \Phi(v - v') + C |v - v'| e^{-c(|v|^2 + |v'|^2)}$ where $\Phi(w) := (|w|^{-(d-2)} + |w|^{-1}) e^{-c |w|^2} \in L^r(\mathbb{R}^d)$ for every $1 \le r < \frac{d}{d-2}$ (since $d \ge 4 \implies \frac{d}{d-2} \le 2 < d$, so $|w|^{-1} e^{-c|w|^2} \in L^r(\mathbb{R}^d)$ for all $1 \le r < d$). By Young's convolution inequality, $K : L^p(\mathbb{R}^d) \to L^q(\mathbb{R}^d)$ whenever $0 \le \frac{1}{p} - \frac{1}{q} < \frac{2}{d}$ (and maps $L^p \to L^\infty$ when $p > d/2$). Choosing $m_d := \lfloor d/4 \rfloor + 1$ satisfies $2 m_d > d/2$, so iterating (2.14) $m_d$ times (note $\nu_d^{-1} \le \nu_{d,-}^{-1}$) yields $\|f\|_{L^\infty(\mathbb{R}^d)} \le C_d (\|f\|_{L^2_v} + \|h\|_{L^\infty_v}) \le C_d' \|e^{\gamma |v|^2} h\|_{L^\infty_v}$.

Next, multiply (2.14) by the bounded truncated weight $w_{R,\gamma}(v) = \exp(\gamma \min(|v|^2, R^2))$ and apply Lemma 2.2 (2.8):
$$
w_{R,\gamma}(v) |f(v)| \le \frac{C_\gamma'}{\nu_{d,-} (1 + |v|)^2} \|w_{R,\gamma} f\|_{L^\infty_v} + \frac{1}{\nu_{d,-}} \|e^{\gamma |v|^2} h\|_{L^\infty_v}.
$$
Pick $V_0 > 0$ (independent of $R$) such that $\frac{C_\gamma'}{\nu_{d,-}(1 + V_0)^2} \le \frac{1}{2}$. For $|v| > V_0$, the first term is $\le \frac{1}{2} \|w_{R,\gamma} f\|_\infty$; for $|v| \le V_0$, $w_{R,\gamma}(v) |f(v)| \le e^{\gamma V_0^2} \|f\|_\infty$. Taking the supremum over $v \in \mathbb{R}^d$ and absorbing $\frac{1}{2}\|w_{R,\gamma} f\|_\infty$ gives $\|w_{R,\gamma} f\|_\infty \le 2 e^{\gamma V_0^2} \|f\|_\infty + \frac{2}{\nu_{d,-}} \|e^{\gamma|v|^2} h\|_\infty$ uniformly in $R > 0$. Letting $R \to \infty$ proves (2.12).

(2) Substituting $v_1 = u + \sqrt{T}\,\xi_1$ into $\mathcal{Q}(\mathcal{M}, \mathcal{M}^{1/2} f(\xi))$ gives $\mathrm{d}v_1 = T^{d/2}\,\mathrm{d}\xi_1$, $\mathcal{M}(v_1) = \rho T^{-d/2} M(\xi_1)$ (exact cancellation of $T^{\pm d/2}$), and $((v-v_1)\cdot\omega)_+ = T^{1/2}((\xi-\xi_1)\cdot\omega)_+$, proving $\mathcal{L}_{\mathcal{M}}(\mathcal{M}^{1/2} f(\xi)) = \rho T^{1/2} \mathcal{M}^{1/2}(L f)(\xi)$. Taking $\gamma = \frac{1}{4} - \frac{\eta}{2} \in (0, \frac{1}{4})$ in (2.12) gives $e^{\gamma |\xi|^2} \mathcal{M}^{-1/2} = \rho^{-1/2}(2\pi T)^{d/4} \rho^{1-\eta}(2\pi T)^{-d(1-\eta)/2} \mathcal{M}^{-(1-\eta)}$ up to constant factors of $(\rho, T)$ that cancel identically between the left- and right-hand sides, yielding (2.13). $\square$

### 2.4 Weighted $(t,x)$-Parameter-Derivative Estimates for $P_{\mathcal{M}}$ and $\mathcal{L}_{\mathcal{M}}^{-1}$ in $d \ge 4$

To differentiate the local-Maxwellian Hilbert hierarchy (Section 4.1) rigorously with respect to $(t, x)$ at **fixed velocity $v$** (without introducing any $\nabla_v$-derivatives of $L^{-1}$), we establish weighted bilinear and parameter-derivative bounds for $\mathcal{Q}$, $P_{\mathcal{M}}$, and $\mathcal{L}_{\mathcal{M}}^{-1}$.

**Proposition 2.5 (Weighted bilinear bound and parameter differentiation of $\mathcal{L}_{\mathcal{M}}^{-1}$ and $P_{\mathcal{M}}$ in $d \ge 4$).** *Let $(\rho, u, T) \in C^\infty([0, T_*] \times \mathbb{T}^d)$ satisfy $0 < \rho_{\min} \le \rho \le \rho_{\max}$ and $0 < T_{\min} \le T \le T_{\max}$, and write $\partial^\beta := \partial_t^r \partial_x^\alpha$ ($\beta = (r, \alpha)$, $|\beta| = r + |\alpha|$) for derivatives at fixed $v \in \mathbb{R}^d$.*
1. *(Weighted bilinear bound) For any $0 < \eta < \eta' < 1/2$ and any measurable $G_1, G_2$,*
   $$
   \big\| \mathcal{M}^{-(1-\eta')} \mathcal{Q}(G_1, G_2) \big\|_{L^\infty_v} \le C_{d,\eta,\eta'}(\rho, T)\, \big\| \mathcal{M}^{-(1-\eta)} G_1 \big\|_{L^\infty_v} \big\| \mathcal{M}^{-(1-\eta)} G_2 \big\|_{L^\infty_v}.
   \tag{2.15}
   $$
2. *(Parameter derivatives of $\mathcal{L}_{\mathcal{M}}^{-1}$) Suppose $H(t, x, v) \in (\mathrm{Ker}\,\mathcal{L}_{\mathcal{M}(t,x)})^\perp$ (i.e. $\int_{\mathbb{R}^d} \{1, v, |v|^2\} H(t, x, v)\,\mathrm{d}v = 0$) satisfies $\sup_{[0,T_*]} \sum_{|\beta| \le k} \|\mathcal{M}^{-(1-\eta_0)} \partial^\beta H\|_{L^\infty_{x,v}} < \infty$ for some $k \ge 0$ and $\eta_0 \in (0, 1/2)$. Then $F := \mathcal{L}_{\mathcal{M}}^{-1} H$ satisfies $\partial^\beta F \in (\mathrm{Ker}\,\mathcal{L}_{\mathcal{M}})^\perp$ for every $|\beta| \le k$, obeys the exact Leibniz identity*
   $$
   \partial^\beta (\mathcal{L}_{\mathcal{M}}^{-1} H) = \mathcal{L}_{\mathcal{M}}^{-1}\!\left( \partial^\beta H - \sum_{0 < \gamma \le \beta} \binom{\beta}{\gamma} \big[\mathcal{Q}(\partial^\gamma \mathcal{M}, \partial^{\beta - \gamma} F) + \mathcal{Q}(\partial^{\beta - \gamma} F, \partial^\gamma \mathcal{M})\big] \right),
   \tag{2.16}
   $$
   *and for every $\eta \in (\eta_0, 1/2)$ satisfies*
   $$
   \sup_{t \in [0, T_*]} \sum_{|\beta| \le k} \big\| \mathcal{M}^{-(1-\eta)} \partial^\beta (\mathcal{L}_{\mathcal{M}}^{-1} H)(t) \big\|_{L^\infty_{x,v}} \le C_{d,k,\eta_0,\eta} \sup_{t \in [0, T_*]} \sum_{|\beta| \le k} \big\| \mathcal{M}^{-(1-\eta_0)} \partial^\beta H(t) \big\|_{L^\infty_{x,v}}.
   \tag{2.17}
   $$
3. *(Parameter derivatives of $P_{\mathcal{M}}$) For any smooth $H$ satisfying $\sup_{[0,T_*]} \sum_{|\beta| \le k} \|\mathcal{M}^{-(1-\eta_0)} \partial^\beta H\|_{L^\infty_{x,v}} < \infty$ ($\eta_0 \in (0, 1/2)$), the local-Maxwellian projection $P_{\mathcal{M}} H$ satisfies (2.17) for every $\eta \in (0, 1/2)$.*

*Proof.* (1) Set $C_i := \|\mathcal{M}^{-(1-\eta)} G_i\|_{L^\infty_v}$. By local-Maxwellian energy conservation $\mathcal{M}(v')\mathcal{M}(v_1') = \mathcal{M}(v)\mathcal{M}(v_1)$, both gain and loss integrands in (1.2) satisfy $|G_1(v') G_2(v_1')|, |G_1(v) G_2(v_1)| \le C_1 C_2 \mathcal{M}(v)^{1-\eta} \mathcal{M}(v_1)^{1-\eta}$. Integrating $((v - v_1)\cdot\omega)_+ \mathcal{M}(v_1)^{1-\eta}$ over $(\omega, v_1)$ gives $|\mathcal{Q}(G_1, G_2)(v)| \le 2 C_1 C_2 \mathcal{M}(v)^{1-\eta} \cdot c_d \int_{\mathbb{R}^d} |v - v_1| \mathcal{M}(v_1)^{1-\eta}\,\mathrm{d}v_1 \le C(d, \rho, T, \eta) C_1 C_2 \langle v - u \rangle \mathcal{M}(v)^{1-\eta}$. Since $\sup_v \langle v - u \rangle \mathcal{M}(v)^{\eta' - \eta} \le C(\rho, T, \eta' - \eta)$ for $\eta' > \eta$, (2.15) follows.

(2) A crucial structural fact is that although $\mathrm{Ker}\,\mathcal{L}_{\mathcal{M}(t,x)}$ varies with $(t, x)$, its orthogonal complement $(\mathrm{Ker}\,\mathcal{L}_{\mathcal{M}(t,x)})^\perp = \{ G : \int_{\mathbb{R}^d} \{1, v, |v|^2\} G(v)\,\mathrm{d}v = 0 \}$ is **independent of $(t, x)$**. Let $y \in \{t, x_1, \dots, x_d\}$ and consider difference quotients $\Delta_h^y F := h^{-1}(F(y + h e_y) - F(y))$ at fixed $v$. Since $F(y) \in (\mathrm{Ker}\,\mathcal{L}_{\mathcal{M}(y)})^\perp$, we have $\Delta_h^y F \in (\mathrm{Ker}\,\mathcal{L}_{\mathcal{M}(y)})^\perp$ identically, and subtracting $\mathcal{L}_{\mathcal{M}(y)} F(y) = H(y)$ from $\mathcal{L}_{\mathcal{M}(y+he_y)} F(y+he_y) = H(y+he_y)$ gives (because $\mathcal{Q}$ is constant-coefficient in $v$):
$$
\mathcal{L}_{\mathcal{M}(y)}(\Delta_h^y F) = \Delta_h^y H - \mathcal{Q}\big(\Delta_h^y \mathcal{M}, F(y + h e_y)\big) - \mathcal{Q}\big(F(y + h e_y), \Delta_h^y \mathcal{M}\big) \in (\mathrm{Ker}\,\mathcal{L}_{\mathcal{M}(y)})^\perp.
$$
Every derivative $\partial^\gamma \mathcal{M}$ is a polynomial of degree $\le 2|\gamma|$ in $\xi = (v - u)/\sqrt{T}$ (with smooth $(t, x)$-coefficients) multiplied by $\mathcal{M}$, so $\|\mathcal{M}^{-(1 - \varepsilon_0)} \partial^\gamma \mathcal{M}\|_{L^\infty_{t,x,v}} \le C_{|\gamma|, \varepsilon_0}$ for every $\varepsilon_0 \in (0, 1/2)$ (and likewise for $\Delta_h^y \mathcal{M}$ uniformly in small $h$). Applying Proposition 2.4 (2) (which uses the exact sum of both gain kernels $k_{2,a} + k_{2,b}$) together with (2.15) proves $\Delta_h^y F$ converges in $L^\infty_v(\mathcal{M}^{-(1-\eta_1)})$ as $h \to 0$ to $\partial_y F = \mathcal{L}_{\mathcal{M}}^{-1}(\partial_y H - \mathcal{Q}(\partial_y \mathcal{M}, F) - \mathcal{Q}(F, \partial_y \mathcal{M})) \in (\mathrm{Ker}\,\mathcal{L}_{\mathcal{M}})^\perp$.

We now prove (2.16)–(2.17) by induction on $r = |\beta| \in \{0, 1, \dots, k\}$ using the strictly increasing weight ladder $\eta_r := \eta_0 + \frac{r}{k + 1}(\eta - \eta_0) \in [\eta_0, \eta)$ for $0 \le r \le k$. The base $r = 0$ is Proposition 2.4 (2). Assuming (2.16)–(2.17) hold with weight $\eta_q$ for all orders $q \le r - 1$, differentiating $\mathcal{L}_{\mathcal{M}} F = H$ to order $\beta$ ($|\beta| = r$) yields (2.16) since $\partial^\beta H$ and all $\mathcal{Q}(\cdot, \cdot)$ terms lie in $(\mathrm{Ker}\,\mathcal{L}_{\mathcal{M}})^\perp$. For each $0 < \gamma \le \beta$, $|\beta - \gamma| \le r - 1$, so both $\partial^\gamma \mathcal{M}$ and $\partial^{\beta - \gamma} F$ are controlled in $L^\infty_v(\mathcal{M}^{-(1-\eta_{r-1})})$. Applying (2.15) with $(\eta_{r-1}, \eta_r)$ followed by Proposition 2.4 (2) with weight $\eta_r < \eta$ closes the induction and proves (2.17).

(3) Write $P_{\mathcal{M}} H(t,x,v) = \mathcal{M}\big[\frac{m_0[H]}{\rho} + \frac{m_1[H]\cdot(v-u)}{\rho T} + \frac{m_2[H]}{2\rho d T^2}(|v-u|^2 - dT)\big]$, where $m_0[H] = \int H\,\mathrm{d}v$, $m_1[H] = \int (v-u) H\,\mathrm{d}v$, $m_2[H] = \int (|v-u|^2 - dT) H\,\mathrm{d}v$. Because $\int (1 + |v|^2)\mathcal{M}^{1-\eta_0}\,\mathrm{d}v < \infty$, dominated convergence shows $\partial^\gamma m_a[H]$ is a finite smooth combination of $\int \{1, v, |v|^2\}\partial^{\gamma'} H\,\mathrm{d}v$ ($|\gamma'| \le |\gamma|$), bounded uniformly on $[0, T_*] \times \mathbb{T}^d$. Differentiating the explicit polynomials in $(v - u)$ times $\mathcal{M}$ via Leibniz's rule immediately yields (2.17) for every $\eta \in (0, 1/2)$. $\square$

---

## 3. Proof of the $d \ge 4$ Boltzmann-to-Incompressible-NSF Theorem

Let $(u, \rho, p)$ be a smooth zero-mean solution of (1.6) on $[0, \tau_*]$ and set $\theta = -\rho$. In diffusive time $\tau = \delta t \in [0, \tau_*]$ with $\alpha = \delta^{-1}$, the Boltzmann equation (1.1) reads
$$
\delta \partial_\tau n_\delta + v \cdot \nabla_x n_\delta = \frac{1}{\delta} \mathcal{Q}(n_\delta, n_\delta).
\tag{3.1}
$$
Writing $n_\delta(\tau, x, v) = M(v) + M(v)^{1/2} g_\delta(\tau, x, v)$ and dividing (3.1) by $\delta M(v)^{1/2}$, the exact Boltzmann equation becomes
$$
\partial_\tau g_\delta + \frac{1}{\delta} v \cdot \nabla_x g_\delta - \frac{1}{\delta^2} L g_\delta = \frac{1}{\delta^2} \Gamma(g_\delta, g_\delta).
\tag{3.2}
$$

### 3.1 Diffusive Expansion and $d$-Dimensional Transport Coefficients

Expand
$$
g_\delta(\tau, x, v) = \delta g_1(\tau, x, v) + \delta^2 g_2(\tau, x, v) + \delta^3 g_3(\tau, x, v) + \delta^2 R_\delta(\tau, x, v).
\tag{3.3}
$$
We determine $g_1, g_2, g_3$ inductively by equating powers $\delta^{-1}, \delta^0, \delta^1$ in (3.2):

1. **Order $\delta^{-1}$ ($L g_1 = 0$):** Take
   $$
   g_1(\tau, x, v) := M(v)^{1/2}\!\left( \rho(\tau, x) + u(\tau, x)\cdot v + \theta(\tau, x) \frac{|v|^2 - d}{2} \right) = M(v)^{1/2}\!\left( \frac{2 + d - |v|^2}{2} \rho(\tau, x) + v \cdot u(\tau, x) \right),
   \tag{3.4}
   $$
   since $\theta = -\rho$.

2. **Order $\delta^0$ ($L g_2 = v \cdot \nabla_x g_1 - \Gamma(g_1, g_1)$):** Because $\Gamma(g_1, g_1) \in (\mathrm{Ker}\, L)^\perp$, solvability requires $v \cdot \nabla_x g_1 \perp \mathrm{Ker}\, L$. Using $\mathbb{E}_M[v_i^2] = 1$ and $\mathbb{E}_M[v_i^2(|v|^2 - d)/2] = \frac{d(d+2) - d^2}{2d} = 1$:
   - $\langle M^{1/2}, v \cdot \nabla_x g_1 \rangle = \nabla_x \cdot u = 0$,
   - $\langle v_i M^{1/2}, v \cdot \nabla_x g_1 \rangle = \partial_{x_i}(\rho + \theta) = 0$ (the Boussinesq pressure cancellation),
   - $\langle \frac{|v|^2 - d}{2} M^{1/2}, v \cdot \nabla_x g_1 \rangle = \nabla_x \cdot u = 0$.

   Expanding a local Maxwellian to second order in $\delta$ gives $\mathcal{Q}(\mathcal{M}(\delta), \mathcal{M}(\delta)) = 0 \implies \Gamma(g_1, g_1) = -L\big(\frac{1}{2}(I - P)(M^{-1/2} g_1^2)\big)$. Also, since $\nabla_x \cdot u = 0$ and $\nabla_x \rho = -\nabla_x \theta$,
   $$
   v \cdot \nabla_x g_1 = \sum_{i,j=1}^d A_{ij}(v) \partial_{x_i} u_j + \sum_{i=1}^d B_i(v) \partial_{x_i} \theta,
   $$
   where the $d$-dimensional **Burnett functions** are
   $$
   A_{ij}(v) := \left(v_i v_j - \frac{|v|^2}{d}\delta_{ij}\right) M(v)^{1/2}, \qquad
   B_i(v) := \frac{|v|^2 - (d+2)}{2} v_i M(v)^{1/2}.
   \tag{3.5}
   $$
   Direct Gaussian moment identities ($\mathbb{E}_M[|v|^2] = d$, $\mathbb{E}_M[|v|^4] = d(d+2)$) verify $A_{ij}, B_i \in (\mathrm{Ker}\, L)^\perp$ for all $d \ge 2$. Let $\widehat{A}_{ij} := (-L)^{-1} A_{ij}$ and $\widehat{B}_i := (-L)^{-1} B_i$ in $(\mathrm{Ker}\, L)^\perp$. By $O(d)$-invariance of $L$ and strict positivity of $-L$ on $(\mathrm{Ker}\, L)^\perp$,
   $$
   \langle \widehat{A}_{ij}, A_{kl} \rangle_{L^2_v} = \mu_d \left(\delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk} - \frac{2}{d}\delta_{ij}\delta_{kl}\right), \qquad
   \mu_d := \frac{1}{(d-1)(d+2)} \sum_{i,j=1}^d \langle \widehat{A}_{ij}, A_{ij} \rangle_{L^2_v} > 0,
   \tag{3.6}
   $$
   $$
   \langle \widehat{B}_i, B_j \rangle_{L^2_v} = \kappa_d \delta_{ij}, \qquad
   \kappa_d := \frac{1}{d} \sum_{i=1}^d \langle \widehat{B}_i, B_i \rangle_{L^2_v} > 0, \qquad
   \tilde{\kappa}_d := \frac{2}{d+2} \kappa_d > 0.
   \tag{3.7}
   $$
   We therefore set $g_2 := P g_2 + (I - P) g_2$, where
   $$
   (I - P) g_2 := -\sum_{i,j=1}^d \widehat{A}_{ij} \partial_{x_i} u_j - \sum_{i=1}^d \widehat{B}_i \partial_{x_i} \theta + \frac{1}{2}(I - P)(M^{-1/2} g_1^2),
   $$
   and we choose the macroscopic part $P g_2 := M^{1/2}\big(\rho_2 + u_2 \cdot v + \theta_2 \frac{|v|^2 - d}{2}\big)$ with
   $$
   \rho_2 := p + \frac{|u|^2}{d} - \int_{\mathbb{T}^d} \frac{|u|^2}{d}\,\mathrm{d}x, \qquad \theta_2 := 0, \qquad u_2 := -\nabla_x \Delta_x^{-1}(\partial_\tau \rho) \quad (\text{unique zero-mean field with } \nabla_x \cdot u_2 = -\partial_\tau \rho).
   \tag{3.8}
   $$
   (Note $\int_{\mathbb{T}^d} \partial_\tau \rho\,\mathrm{d}x = 0$ by (1.6), so $\Delta_x^{-1}(\partial_\tau \rho) \in C^\infty([0,\tau_*]\times\mathbb{T}^d)$ is well-defined.)

3. **Order $\delta^1$ ($L g_3 = \partial_\tau g_1 + v \cdot \nabla_x g_2 - 2\Gamma(g_1, g_2)$):** We verify orthogonality of the right-hand side to $\mathrm{Ker}\, L$ (using $\Gamma \perp \mathrm{Ker}\, L$):
   - Against $M^{1/2}$: $\partial_\tau \rho + \nabla_x \cdot u_2 = 0$, satisfied identically by (3.8).
   - Against $v_i M^{1/2}$: writing $v_i v_j M^{1/2} = A_{ij} + \frac{|v|^2}{d}\delta_{ij} M^{1/2}$ and noting that $(I-P)g_2 \perp \frac{|v|^2}{d} M^{1/2}$, $\langle A_{ij}, \widehat{B}_k \rangle = 0$ (parity), and $\langle A_{ij}, \frac{1}{2} M^{-1/2} g_1^2 \rangle = u_i u_j - \frac{|u|^2}{d}\delta_{ij}$, we obtain $\partial_\tau u_i + \partial_{x_i}\big(\rho_2 + \theta_2 - \frac{|u|^2}{d}\big) + (u \cdot \nabla_x) u_i - \mu_d \Delta_x u_i = \partial_\tau u_i + \partial_{x_i} p + (u \cdot \nabla_x) u_i - \mu_d \Delta_x u_i = 0$ by (3.8) and (1.6).
   - Against $\frac{|v|^2 - (d+2)}{2} M^{1/2}$: since $\langle \frac{|v|^2-(d+2)}{2} M^{1/2}, g_1 \rangle = \frac{d}{2}\theta - \rho = \frac{d+2}{2}\theta$, $\langle B_j, P g_2 \rangle = 0$, $\langle B_j, \frac{1}{2} M^{-1/2} g_1^2 \rangle = \frac{1}{4d}\mathbb{E}_M[|v|^2(|v|^2-d-2)(|v|^2-d)] \theta u_j = \frac{d+2}{2} \theta u_j$, and $\langle B_j, -\sum_k \widehat{B}_k \partial_{x_k}\theta \rangle = -\kappa_d \partial_{x_j} \theta$, we obtain $\frac{d+2}{2}(\partial_\tau \theta + u \cdot \nabla_x \theta - \tilde{\kappa}_d \Delta_x \theta) = 0$ by (1.6). Since we already have orthogonality against $M^{1/2}$, orthogonality against $\frac{|v|^2 - d}{2} M^{1/2}$ follows immediately.

   Thus $g_3 := L^{-1}\big(\partial_\tau g_1 + v \cdot \nabla_x g_2 - 2\Gamma(g_1, g_2)\big) \in (\mathrm{Ker}\, L)^\perp$ is uniquely defined. By Proposition 2.4 (1) and smoothness of $(u, \rho, p)$, for every $0 \le \gamma < 1/4$ and every $k \ge 0$,
   $$
   \sup_{\tau \in [0, \tau_*]} \sum_{|\alpha| \le k} \Big( \big\| e^{\gamma |v|^2} \partial_x^\alpha g_j(\tau) \big\|_{L^\infty_{x,v}} + \big\| e^{\gamma |v|^2} \partial_\tau \partial_x^\alpha g_j(\tau) \big\|_{L^\infty_{x,v}} \Big) \le C_{k,\gamma} < \infty \qquad (j = 1, 2, 3).
   \tag{3.9}
   $$

### 3.2 Positivity and Normalization of Initial Data $n_0^\delta$

Consider $n_0^\delta$ defined in (1.7). Clearly $\int_{\mathbb{T}^d\times\mathbb{R}^d} n_0^\delta = 1$ since $\int_{\mathbb{T}^d} \rho_0 = 0$, $\int_{\mathbb{T}^d} u_0 = 0$, and $\int_{\mathbb{R}^d} (M^{3/4} - \gamma_d M)\,\mathrm{d}v = 0$. To check strict positivity, let $C_0 := \sup_{x \in \mathbb{T}^d} (|\rho_0(x)| + |u_0(x)|) + 1$.
- On $|v|^2 \le 64 |\log\delta|$: $\big|\delta(\frac{2+d-|v|^2}{2}\rho_0 + v\cdot u_0)\big| + \gamma_d \delta^4 \le C_0' \delta (1 + |\log\delta|) + \gamma_d \delta^4 \le \frac{1}{2}$ for all $\delta \le \delta_0$, so $n_0^\delta(x,v) \ge \frac{1}{2} M(v) > 0$.
- On $|v|^2 > 64 |\log\delta|$: $M(v) / M(v)^{3/4} = (2\pi)^{-d/8} e^{-|v|^2/8} = (2\pi)^{-d/8} e^{-|v|^2/16} e^{-|v|^2/16} \le (2\pi)^{-d/8} \delta^4 e^{-|v|^2/16}$, hence
  $$
  \left|\delta\left(\frac{2+d-|v|^2}{2}\rho_0 + v\cdot u_0\right) M(v)\right| \le C_0' \delta^5 (1 + |v|^2) e^{-|v|^2/16} M(v)^{3/4} \le C_0'' \delta^5 M(v)^{3/4} \le \frac{1}{2} \delta^4 M(v)^{3/4}
  $$
  for $\delta \le \delta_0$, so $n_0^\delta(x, v) \ge \frac{1}{2}\delta^4 M(v)^{3/4} > 0$.

Thus $n_0^\delta > 0$ everywhere on $\mathbb{T}^d \times \mathbb{R}^d$. Moreover, in the decomposition (3.3), the initial remainder is
$$
R_\delta(0, x, v) = -g_2(0, x, v) - \delta g_3(0, x, v) + \delta^2 \big(M(v)^{1/4} - \gamma_d M(v)^{1/2}\big),
\tag{3.10}
$$
which satisfies $\|R_\delta(0)\|_{H^s_x L^2_v} + \|\langle v \rangle^\ell R_\delta(0)\|_{L^\infty_{x,v}} \le C_0$ uniformly in $\delta \in (0, \delta_0]$ for every $s, \ell \ge 0$.

### 3.3 Exact Remainder Equation, Weighted $H^s_x L^2_v$ Contraction, and $L^\infty_{x,v}$ Closure

Write $\widetilde{g}_\delta := g_1 + \delta g_2 + \delta^2 g_3$, so that $g_\delta = \delta \widetilde{g}_\delta + \delta^2 R_\delta$. Substituting this expansion into the exact equation (3.2) and dividing by $\delta^2$ (using $L g_1 = 0$, $L g_2 = v\cdot\nabla_x g_1 - \Gamma(g_1, g_1)$, and $L g_3 = \partial_\tau g_1 + v\cdot\nabla_x g_2 - 2\Gamma(g_1, g_2)$) yields the exact remainder equation
$$
\partial_\tau R_\delta + \frac{1}{\delta} v \cdot \nabla_x R_\delta - \frac{1}{\delta^2} L R_\delta = \frac{2}{\delta} \Gamma(\widetilde{g}_\delta, R_\delta) + \Gamma(R_\delta, R_\delta) + \mathcal{R}_3,
\tag{3.11}
$$
where the exact source term is
$$
\mathcal{R}_3 := -(\partial_\tau g_2 + v \cdot \nabla_x g_3) + \Gamma(g_2, g_2) + 2\Gamma(g_1, g_3) + \delta\big(-\partial_\tau g_3 + 2\Gamma(g_2, g_3)\big) + \delta^2 \Gamma(g_3, g_3).
$$
By (3.9) and Lemma 2.3 (2)–(3) (noting also that $e^{\gamma|v|^2} g_j$ is uniformly bounded for any $\gamma < 1/4$, so $\langle v \rangle^\ell \Gamma(g_i, g_j)$ is bounded by $C(1 + |v|)$ by (2.11)), for every $s, \ell \ge 0$, $\|\mathcal{R}_3\|_{L^\infty([0,\tau_*]; H^s_x L^2_v)} + \|\langle v \rangle^{\ell - 1} \mathcal{R}_3\|_{L^\infty([0,\tau_*]\times\mathbb{T}^d\times\mathbb{R}^d)} \le C_{s,\ell}(\tau_*)$ uniformly in $\delta \in (0, 1]$.

**Theorem 3.1 (Boltzmann-to-NSF in $d \ge 4$).** *Fix $s := \lfloor d/2 \rfloor + 1 > d/2$ and $\ell := d + 1$. There exist $\delta_0 > 0$ and $C(\tau_*) > 0$ such that for all $0 < \delta \le \delta_0$, (3.11) with initial data (3.10) admits a unique mild solution $R_\delta \in C([0, \tau_*]; H^s_x L^2_v)$ satisfying*
$$
\sup_{\tau \in [0, \tau_*]} \Big( \|R_\delta(\tau)\|_{H^s_x L^2_v} + \|\langle v \rangle^\ell R_\delta(\tau)\|_{L^\infty_{x,v}} \Big) \le C(\tau_*).
\tag{3.12}
$$
*Consequently, $n_\delta(\tau, x, v) = M + M^{1/2}(\delta g_1 + \delta^2 g_2 + \delta^3 g_3 + \delta^2 R_\delta)$ is a nonnegative, mass-conserving mild solution of the actual hard-sphere Boltzmann equation (1.1) on $[0, \tau_*/\delta]$ with $\alpha = \delta^{-1}$ satisfying*
$$
\sup_{\tau \in [0, \tau_*]} \Big\| e^{|v|^2/4} \langle v \rangle^\ell \big(n_\delta(\tau) - M - \delta M^{1/2} g_1(\tau)\big) \Big\|_{L^\infty_{x,v}} \le C'(\tau_*)\, \delta^2,
\tag{3.13}
$$
*and hypothesis (1.4) holds with $\beta = 1/10$ and an explicit constant $A_{\mathrm{NSF}}$ independent of $\delta \in (0, \delta_0]$.*

*Proof.* **Step 1 (Exponentially weighted $H^s_x L^2_v$ existence, uniqueness, and uniform bound by global contraction).**
At fixed $\delta > 0$, $-\frac{1}{\delta} v \cdot \nabla_x + \frac{1}{\delta^2} L$ is $m$-dissipative on $H^s_x L^2_v$ (since $L = -\nu_d + K$ is a bounded perturbation of $-\nu_d$ and commutes with $\partial_x^\alpha$), generating a contraction $C_0$-semigroup $S_\delta(\tau)$. For a fixed time-weight parameter $\Lambda > 0$ (chosen independent of $\delta$ below), equip the space of mild curves on $[0, \tau_*]$ with the complete Banach norm
$$
\|R\|_{\mathcal{Y}_{\delta,\Lambda}}^2 := \sup_{\tau \in [0, \tau_*]} e^{-2\Lambda\tau}\|R(\tau)\|_{H^s_x L^2_v}^2 + \Lambda \int_0^{\tau_*} e^{-2\Lambda\tau}\|R(\tau)\|_{H^s_x L^2_v}^2\,\mathrm{d}\tau + \frac{c_d^{\mathrm{gap}}}{\delta^2} \int_0^{\tau_*} e^{-2\Lambda\tau} \|(I - P) R(\tau)\|_{H^s_x L^2_\nu}^2\,\mathrm{d}\tau.
$$
Define the iteration map $\mathcal{T}(R) := \widehat{R}$ as the mild solution of
$$
\partial_\tau \widehat{R} + \frac{1}{\delta} v\cdot\nabla_x \widehat{R} - \frac{1}{\delta^2} L \widehat{R} = \frac{2}{\delta}\Gamma(\widetilde{g}_\delta, R) + \Gamma(R, R) + \mathcal{R}_3, \qquad \widehat{R}(0) = R_\delta(0).
$$
Because $M(v)$ is independent of $x$, $\partial_x^\alpha$ ($|\alpha| \le s$) commutes identically with $v \cdot \nabla_x$ and $L$. Multiplying by $e^{-2\Lambda\tau} \partial_x^\alpha \widehat{R}$, integrating over $\mathbb{T}^d \times \mathbb{R}^d$, summing over $|\alpha| \le s$, and applying Lemma 2.3 (1)–(2) together with the Sobolev algebra embedding $H^s(\mathbb{T}^d) \hookrightarrow L^\infty(\mathbb{T}^d)$ ($s > d/2$) and $\|R\|_{H^s_x L^2_\nu}^2 \le C_1 \|R\|_{H^s_x L^2_v}^2 + 2\|(I-P)R\|_{H^s_x L^2_\nu}^2$:
- Since $\Gamma(\cdot,\cdot) \in (\mathrm{Ker}\, L)^\perp$, all $\Gamma$-terms pair exclusively with $(I - P)\partial_x^\alpha \widehat{R}$:
  - For the $\frac{2}{\delta}\Gamma(\widetilde{g}_\delta, R)$ term (with constant $C_0$ depending only on $d, s$, and the uniform norms (3.9)):
    $$
    \frac{2}{\delta}\sum_{|\alpha|\le s}\big|\langle \partial_x^\alpha \Gamma(\widetilde{g}_\delta, R), (I-P)\partial_x^\alpha \widehat{R} \rangle\big|
    \le \frac{C_0}{\delta} \|R\|_{H^s_x L^2_\nu} \|(I-P)\widehat{R}\|_{H^s_x L^2_\nu}
    \le \frac{c_d^{\mathrm{gap}}}{8\delta^2}\|(I-P)\widehat{R}\|_{H^s_x L^2_\nu}^2 + C_2 \|R\|_{H^s_x L^2_v}^2 + C_3 \|(I-P)R\|_{H^s_x L^2_\nu}^2,
    $$
    where $C_2 := \frac{2 C_0^2 C_1}{c_d^{\mathrm{gap}}}$ and $C_3 := \frac{4 C_0^2}{c_d^{\mathrm{gap}}}$ are **independent of $\delta$**.
  - For the quadratic term $\Gamma(R, R)$:
    $$
    \sum_{|\alpha|\le s}\big|\langle \partial_x^\alpha \Gamma(R, R), (I-P)\partial_x^\alpha \widehat{R} \rangle\big|
    \le C_4 \|R\|_{H^s_x L^2_v} \|R\|_{H^s_x L^2_\nu} \|(I-P)\widehat{R}\|_{H^s_x L^2_\nu}
    \le \frac{c_d^{\mathrm{gap}}}{8\delta^2}\|(I-P)\widehat{R}\|_{H^s_x L^2_\nu}^2 + \frac{2 C_4^2 \delta^2}{c_d^{\mathrm{gap}}} \|R\|_{H^s_x L^2_v}^2 \|R\|_{H^s_x L^2_\nu}^2.
    $$
- For $\mathcal{R}_3$: $\sum_{|\alpha|\le s}|\langle \partial_x^\alpha \mathcal{R}_3, \partial_x^\alpha \widehat{R} \rangle| \le \frac{\Lambda}{4} \|\widehat{R}\|_{H^s_x L^2_v}^2 + \frac{1}{\Lambda}\|\mathcal{R}_3\|_{H^s_x L^2_v}^2$.

Multiplying by $e^{-2\Lambda\tau}$, integrating from $0$ to $t \in [0, \tau_*]$, absorbing $\frac{\Lambda}{4}\|\widehat{R}\|_{H^s_x L^2_v}^2$ and $\frac{c_d^{\mathrm{gap}}}{4\delta^2}\|(I-P)\widehat{R}\|_{H^s_x L^2_\nu}^2$ into the LHS, and using $\|R(\tau)\|_{H^s_x L^2_v}^2 \le e^{2\Lambda\tau_*}\|R\|_{\mathcal{Y}_{\delta,\Lambda}}^2$ inside the quadratic integral gives, for every $t \in [0, \tau_*]$,
$$
\begin{aligned}
\frac{1}{2} e^{-2\Lambda t}\|\widehat{R}(t)\|_{H^s_x L^2_v}^2 &+ \frac{3\Lambda}{4}\int_0^t e^{-2\Lambda\tau}\|\widehat{R}\|_{H^s_x L^2_v}^2\,\mathrm{d}\tau + \frac{3 c_d^{\mathrm{gap}}}{4\delta^2}\int_0^t e^{-2\Lambda\tau}\|(I-P)\widehat{R}\|_{H^s_x L^2_\nu}^2\,\mathrm{d}\tau \\
&\le \frac{1}{2}\|R_\delta(0)\|_{H^s_x L^2_v}^2 + \frac{1}{\Lambda}\int_0^{\tau_*} e^{-2\Lambda\tau}\|\mathcal{R}_3\|_{H^s_x L^2_v}^2\,\mathrm{d}\tau \\
&\quad + \left(\frac{C_2}{\Lambda} + \frac{C_3 \delta^2}{c_d^{\mathrm{gap}}}\right)\|R\|_{\mathcal{Y}_{\delta,\Lambda}}^2 + C_5 \delta^2 e^{2\Lambda\tau_*}\left(\frac{C_1}{\Lambda} + \frac{2\delta^2}{c_d^{\mathrm{gap}}}\right)\|R\|_{\mathcal{Y}_{\delta,\Lambda}}^4,
\end{aligned}
$$
where $C_5 := \frac{2 C_4^2}{c_d^{\mathrm{gap}}}$. Taking the supremum over $t \in [0, \tau_*]$ for the first term and evaluating at $t = \tau_*$ for the two nonnegative integrals yields
$$
\|\widehat{R}\|_{\mathcal{Y}_{\delta,\Lambda}}^2 \le 4\left[\frac{1}{2}\|R_\delta(0)\|_{H^s_x L^2_v}^2 + \frac{1}{\Lambda}\|\mathcal{R}_3\|_{L^2_\tau H^s_x L^2_v}^2 + \left(\frac{C_2}{\Lambda} + \frac{C_3 \delta^2}{c_d^{\mathrm{gap}}}\right)\|R\|_{\mathcal{Y}_{\delta,\Lambda}}^2 + C_5 \delta^2 e^{2\Lambda\tau_*}\!\left(\frac{C_1}{\Lambda} + \frac{2\delta^2}{c_d^{\mathrm{gap}}}\right)\|R\|_{\mathcal{Y}_{\delta,\Lambda}}^4\right].
$$
Fix $\Lambda := 32 C_2 + 1$ (independent of $\delta$!), so $4 C_2 / \Lambda \le 1/8$, and set $M_0^2 := 8\big(\|R_\delta(0)\|_{H^s_x L^2_v}^2 + \frac{2}{\Lambda}\|\mathcal{R}_3\|_{L^2_\tau H^s_x L^2_v}^2 + 1\big)$. For all $\delta \le \delta_0$ small enough that $4 C_3 \delta^2 / c_d^{\mathrm{gap}} \le 1/8$ and $16 C_5 \delta^2 e^{2\Lambda\tau_*}(\frac{C_1}{\Lambda} + \frac{2\delta^2}{c_d^{\mathrm{gap}}}) M_0^2 \le 1/8$, $\mathcal{T}$ maps the closed ball $\{R : \|R\|_{\mathcal{Y}_{\delta,\Lambda}} \le M_0\}$ into itself. By the exact same estimate on differences $\widehat{D} = \mathcal{T}(R_1) - \mathcal{T}(R_2)$ (which solves $\partial_\tau\widehat{D} + \frac{1}{\delta}v\cdot\nabla_x\widehat{D} - \frac{1}{\delta^2}L\widehat{D} = \frac{2}{\delta}\Gamma(\widetilde{g}_\delta, D) + \Gamma(R_1 + R_2, D)$ with $\widehat{D}(0) = 0$),
$$
\|\mathcal{T}(R_1) - \mathcal{T}(R_2)\|_{\mathcal{Y}_{\delta,\Lambda}}^2 \le 4\left(\frac{C_2}{\Lambda} + \frac{C_3 \delta^2}{c_d^{\mathrm{gap}}} + 4 C_5 \delta^2 e^{2\Lambda\tau_*}\!\left(\frac{C_1}{\Lambda} + \frac{2\delta^2}{c_d^{\mathrm{gap}}}\right) M_0^2\right)\|R_1 - R_2\|_{\mathcal{Y}_{\delta,\Lambda}}^2 \le \frac{3}{8}\|R_1 - R_2\|_{\mathcal{Y}_{\delta,\Lambda}}^2,
$$
so $\mathcal{T}$ is a strict contraction on $[0, \tau_*]$ and admits a unique fixed point $R_\delta$ with $\|R_\delta\|_{\mathcal{Y}_{\delta,\Lambda}} \le M_0$, hence $\sup_{\tau \in [0,\tau_*]} \|R_\delta(\tau)\|_{H^s_x L^2_v} \le e^{\Lambda\tau_*} M_0$ uniformly in $\delta \in (0, \delta_0]$.

**Step 2 (A priori $L^\infty$ finiteness and zero-$\delta$-loss $L^\infty_x L^2_v \to L^\infty_{x,v}(\langle v \rangle^\ell)$ bootstrap).**
Fix $\ell := d + 1$ and define the closed subset $\mathcal{B}_\delta := \{ R \in \mathcal{Y}_{\delta,\Lambda} : \|R\|_{\mathcal{Y}_{\delta,\Lambda}} \le M_0,\ \sup_{\tau \in [0,\tau_*]} \|\langle v \rangle^\ell R(\tau)\|_{L^\infty_{x,v}} \le M_1 \}$, where $M_1 := 4(\|h_\delta(0)\|_\infty + C''(N,\eta) e^{\Lambda\tau_*} M_0 + 1)$ is specified below; clearly $R^{(0)} \equiv 0 \in \mathcal{B}_\delta$. Given any $R \in \mathcal{B}_\delta$, let $\widehat{R} := \mathcal{T}(R)$ be its linear iterate from Step 1, and set $h := \langle v \rangle^\ell R$ and $\widehat{h} := \langle v \rangle^\ell \widehat{R}$. By Step 1 and Sobolev embedding $H^s(\mathbb{T}^d) \hookrightarrow L^\infty(\mathbb{T}^d)$, $\widehat{R}$ is already known in $L^\infty([0,\tau_*]; L^\infty_x L^2_v)$ with $\sup_{\tau \in [0,\tau_*]} \|\widehat{R}(\tau)\|_{L^\infty_x L^2_v} \le C_S e^{\Lambda\tau_*} M_0$.

Split the kernel $k = k^{(c)} + k^{(r)}$ using the **symmetric** cutoff $\chi_{N,\eta}(v, v') := \mathbf{1}_{\min(|v|,|v'|) \le N}\mathbf{1}_{\max(|v|,|v'|) \le 2N}\mathbf{1}_{|v - v'| \ge \eta}$, and set $k_\ell^{(c)}(v, v') := \langle v \rangle^\ell \langle v' \rangle^{-\ell} k^{(c)}(v, v')$ and $k_\ell^{(r)} := k_\ell - k_\ell^{(c)}$. By Lemma 2.2 (for the exact sum $k = k_{2,a} + k_{2,b} - k_1$),
$$
\sup_{v \in \mathbb{R}^d} \int_{\mathbb{R}^d} |k_\ell^{(r)}(v, v')|\,\mathrm{d}v' \le C_\ell \left( \frac{1}{N} + e^{-c N^2/2} + \eta^2 \right) \le \frac{\nu_{d,-}}{4},
$$
and because $k^{(r)}$ is strictly symmetric in $(v, v')$, Schur's test also gives $\|K^{(r)}\|_{L^2_v \to L^2_v} \le \frac{\nu_{d,-}}{4}$ for $N$ sufficiently large and $\eta$ sufficiently small (independent of $\delta$). On the support of $\chi_{N,\eta}$, $|v|, |v'| \le 2N$ and $|v - v'| \ge \eta$, so $|k_\ell^{(c)}(v, v')| \le C(N, \eta)$, and Cauchy–Schwarz in $v'$ alone yields
$$
\big\| K_\ell^{(c)} \widehat{h} \big\|_{L^\infty([0,\tau_*]\times\mathbb{T}^d\times\mathbb{R}^d)} \le C'(N, \eta) \|\widehat{R}\|_{L^\infty_\tau L^\infty_x L^2_v} \le C'(N, \eta) C_S e^{\Lambda\tau_*} M_0.
$$
Define the characteristic Duhamel operator $(\mathcal{S}_\delta F)(\tau, x, v) := \frac{1}{\delta^2}\int_0^\tau e^{-\frac{\nu_d(v)(\tau - s)}{\delta^2}} F(s, x - \frac{\tau - s}{\delta} v, v)\,\mathrm{d}s$. Since $\frac{1}{\delta^2}\int_0^\tau e^{-\nu_d(v)(\tau-s)/\delta^2}\,\mathrm{d}s \le \nu_d(v)^{-1} \le \nu_{d,-}^{-1}\langle v \rangle^{-1}$, we have $\|\mathcal{S}_\delta K_\ell^{(r)}\|_{L^\infty \to L^\infty} \le \frac{1}{4} < 1$. Moreover, by Lemma 2.3 (3) (2.11) (where $(1 + |v|)$ cancels $\nu_d(v)^{-1}$) and $\|h\|_\infty \le M_1$, the known forcing
$$
\widehat{F}_0(\tau, x, v) := e^{-\frac{\nu_d(v)\tau}{\delta^2}} h_\delta\!\left(0, x - \frac{\tau}{\delta} v, v\right) + \mathcal{S}_\delta\!\Big( K_\ell^{(c)} \widehat{h} + \delta^2 \langle v \rangle^\ell \big( \tfrac{2}{\delta}\Gamma(\widetilde{g}_\delta, R) + \Gamma(R, R) + \mathcal{R}_3 \big) \Big)(\tau, x, v)
\tag{3.14}
$$
lies in $L^\infty([0,\tau_*]\times\mathbb{T}^d\times\mathbb{R}^d)$ with $\|\widehat{F}_0\|_\infty \le \|h_\delta(0)\|_\infty + C''(N,\eta) e^{\Lambda\tau_*} M_0 + C \delta M_1 + C \delta^2 M_1^2 + C \delta^2$ (note that the factor $\delta^2$ inside $\mathcal{S}_\delta$ multiplies $\frac{2}{\delta}\Gamma(\widetilde{g}_\delta, R)$ to give $O(\delta M_1)$ and $\Gamma(R, R)$ to give $O(\delta^2 M_1^2)$!). Therefore $(I - \mathcal{S}_\delta K_\ell^{(r)}) \widetilde{h} = \widehat{F}_0$ has a unique solution $\widetilde{h} = \sum_{n=0}^\infty (\mathcal{S}_\delta K_\ell^{(r)})^n \widehat{F}_0 \in L^\infty([0,\tau_*]\times\mathbb{T}^d\times\mathbb{R}^d)$ by Neumann series, establishing a priori $L^\infty$ finiteness with zero circularity. Because $\langle v \rangle^{-\ell} \widetilde{h} \in L^\infty_\tau L^2_{x,v}$ (since $\ell = d + 1 > d/2$) solves the exact same linear mild transport-collision equation as $\widehat{R}$ (with $K^{(c)}\widehat{R}$ and $R$-forcing treated as known $L^2$ sources, and $\|\mathcal{S}_\delta K^{(r)}\|_{L^\infty_\tau L^2_{x,v} \to L^\infty_\tau L^2_{x,v}} \le \nu_{d,-}^{-1}\|K^{(r)}\|_{L^2_v \to L^2_v} \le \frac{1}{4} < 1$), $L^2$-uniqueness yields $\widehat{h} = \widetilde{h}$ a.e. Hence
$$
\sup_{\tau \in [0,\tau_*]} \|\widehat{h}(\tau)\|_{L^\infty_{x,v}} \le \frac{4}{3} \|\widehat{F}_0\|_\infty \le \frac{4}{3}\Big( \|h_\delta(0)\|_\infty + C''(N,\eta) e^{\Lambda\tau_*} M_0 + C \delta M_1 + C \delta^2 M_1^2 + C \delta^2 \Big) \le M_1
$$
for all $\delta \le \delta_0$, proving $\mathcal{T}(\mathcal{B}_\delta) \subseteq \mathcal{B}_\delta$. Passing to the Step 1 contraction limit $R^{(k)} \to R_\delta$ in $\mathcal{Y}_{\delta,\Lambda}$ (which preserves the uniform $L^\infty$ ball bound by weak-* lower semicontinuity) proves (3.12), and multiplying by $M^{1/2} = (2\pi)^{-d/4} e^{-|v|^2/4}$ proves the Gaussian bound (3.13).

**Step 3 (Gaussian bound, additive mild equivalence, nonnegativity via $(|n| - n)\langle v \rangle^2$, uniqueness in $L^1_{x,v}(\langle v \rangle^2)$, mass conservation, and Theorem 1.1 hypothesis check).**
From (3.9) and (3.13), $n_\delta(\tau, x, v) = M + M^{1/2}(\delta g_1 + \delta^2 g_2 + \delta^3 g_3 + \delta^2 R_\delta)$ satisfies $\sup_{t \in [0, \tau_*/\delta]} \|e^{|v|^2/4} \langle v \rangle^\ell n_\delta(t)\|_{L^\infty_{x,v}} \le C < \infty$ in kinetic time $t = \tau/\delta \in [0, t_{\mathrm{fin}}]$ ($t_{\mathrm{fin}} := \tau_*/\delta$). For $\beta = 1/10$, $2\beta = 1/5 < 1/4 < 3/8 < 1/2$, so $e^{2\beta |v|^2} n_\delta(t)$ and $e^{2\beta |v|^2} \nabla_x n_0^\delta$ are uniformly bounded on $[0, t_{\mathrm{fin}}] \times \mathbb{T}^d \times \mathbb{R}^d$ by a constant $A_{\mathrm{NSF}}$ independent of $\delta \in (0, \delta_0]$. In particular, both $\mathcal{Q}_+(n_\delta, n_\delta)$ and $\mathcal{Q}_-(n_\delta, n_\delta) = \nu[n_\delta] n_\delta$ satisfy $|\mathcal{Q}_\pm(n_\delta, n_\delta)(t, x, v)| \le C_{d,\beta} A_{\mathrm{NSF}}^2 \langle v \rangle e^{-2\beta |v|^2}$ (using $|v'|^2 + |v_1'|^2 = |v|^2 + |v_1|^2$ in $\mathcal{Q}_+$) and are uniformly integrable along every characteristic $s \mapsto (s, x - (t-s)v, v)$. By the fundamental theorem of calculus for absolutely continuous functions along characteristics, the exponential integrating-factor Duhamel form of Step 2 is identically equivalent to the additive mild formulation of (1.1) with $\alpha = \delta^{-1}$,
$$
n(t, x, v) = n(0, x - tv, v) + \frac{1}{\delta} \int_0^t \mathcal{Q}(n, n)\big(s, x - (t-s)v, v\big)\,\mathrm{d}s \qquad \text{for a.e. } (x, v) \in \mathbb{T}^d \times \mathbb{R}^d,
$$
and the Gaussian bound yields the uniform $L^\infty_x L^1_v(\langle v \rangle^3)$ control $M_3[n] := \sup_{t \in [0, t_{\mathrm{fin}}],\, x \in \mathbb{T}^d} \int_{\mathbb{R}^d} |n(t, x, v)| \langle v \rangle^3\,\mathrm{d}v \le C_{d,\beta} A < \infty$ for any mild solution $n$ satisfying $\sup_{t \in [0, t_{\mathrm{fin}}]} \|e^{2\beta |v|^2} n(t)\|_{L^\infty_{x,v}} \le A$.

We now establish **nonnegativity** and **uniqueness** in this Gaussian-bounded class on $[0, t_{\mathrm{fin}}]$ using the energy weight $\langle v \rangle^2 = 1 + |v|^2$, where exact kinetic energy conservation $|v'|^2 + |v_1'|^2 = |v|^2 + |v_1|^2$ cancels the leading $|v|^2$ growth of the hard-sphere gain term:
- *Nonnegativity via Grönwall on $\mathcal{E}_-(t) := \iint_{\mathbb{T}^d \times \mathbb{R}^d} (|n(t)| - n(t))\langle v \rangle^2\,\mathrm{d}x\,\mathrm{d}v$:* Let $n$ be any Gaussian-bounded mild solution of (1.1) on $[0, t_{\mathrm{fin}}]$ with $\alpha = \delta^{-1}$ and nonnegative initial data $n(0) \ge 0$ (in particular $n = n_\delta$, since $n_0^\delta > 0$). Write $n = n_+ - n_-$ with $n_\pm := \max(\pm n, 0) \ge 0$, so $|n| - n = 2 n_-$, $\mathcal{E}_-(t) = 2\iint n_-(t)\langle v \rangle^2\,\mathrm{d}x\,\mathrm{d}v \ge 0$, and $\mathcal{E}_-(0) = 0$. For $\eta > 0$, set $\psi_\eta(r) := 2(\sqrt{r_-^2 + \eta^2} - \eta) \in C^1(\mathbb{R})$, which satisfies $0 \le \psi_\eta(r) \le |r| - r$, $|\psi_\eta'(r)| \le 2$, $\psi_\eta(r) \to |r| - r$, and $\psi_\eta'(r) = \frac{2r}{\sqrt{r^2+\eta^2}}\mathbf{1}_{\{r<0\}} \to -2\mathbf{1}_{\{r<0\}}$ pointwise for every $r \in \mathbb{R}$. Applying the chain rule along a.e. characteristic $s \mapsto n^\#(s) := n(s, x_0 + sv, v)$ (which is absolutely continuous with $\frac{\mathrm{d}}{\mathrm{d}s} n^\#(s) = \delta^{-1}\mathcal{Q}(n, n)^\#(s)$ a.e.), multiplying by $\langle v \rangle^2$, integrating over $(x_0, v) \in \mathbb{T}^d \times \mathbb{R}^d$ via Fubini and the measure-preserving shift $x = x_0 + sv$, and letting $\eta \downarrow 0$ by dominated convergence (justified by $|n|\langle v \rangle^2, |\mathcal{Q}(n, n)|\langle v \rangle^2 \in L^\infty_t L^1_{x,v}$) yields
  $$
  \mathcal{E}_-(t) = -\frac{2}{\delta} \int_0^t \iint_{\mathbb{T}^d \times \mathbb{R}^d} \mathbf{1}_{\{n(s,x,v) < 0\}}\, \mathcal{Q}(n, n)(s, x, v)\, \langle v \rangle^2\,\mathrm{d}x\,\mathrm{d}v\,\mathrm{d}s.
  $$
  Substituting $n = n_+ - n_-$ into (1.2) and using $\mathbf{1}_{\{n(v)<0\}} n(v) = -n_-(v)$ together with $-\mathbf{1}_{\{n(v)<0\}}[n_+(v')n_+(v_1') + n_-(v')n_-(v_1')] \le 0$ gives the pointwise bound
  $$
  -\mathbf{1}_{\{n(v)<0\}}\big[n(v') n(v_1') - n(v) n(v_1)\big] \le n_-(v') n_+(v_1') + n_+(v') n_-(v_1') - n_-(v) n_+(v_1) + n_-(v) n_-(v_1).
  $$
  Multiplying by $((v - v_1)\cdot\omega)_+ \langle v \rangle^2$ and integrating over $(v, v_1, \omega) \in \mathbb{R}^d \times \mathbb{R}^d \times \mathbb{S}^{d-1}$, the unit-Jacobian pre-post involution $(v, v_1, \omega) \mapsto (v', v_1', -\omega)$ (followed by the relabeling $(v, v_1, \omega) \mapsto (v_1, v, -\omega)$ on the second gain term) maps the first two terms to $n_-(v) n_+(v_1)(\langle v' \rangle^2 + \langle v_1' \rangle^2)$. By exact elastic energy conservation, the leading $|v|^2$ cancels identically:
  $$
  \langle v' \rangle^2 + \langle v_1' \rangle^2 - \langle v \rangle^2 = (1 + |v'|^2) + (1 + |v_1'|^2) - (1 + |v|^2) = 1 + |v_1|^2 = \langle v_1 \rangle^2.
  \tag{3.15}
  $$
  Integrating over $\omega \in \mathbb{S}^{d-1}$ ($\int_{\mathbb{S}^{d-1}} ((v-v_1)\cdot\omega)_+\,\mathrm{d}\omega = c_d |v - v_1|$) and applying the elementary sum-of-squares inequality $(|v| + |v_1|)^2 \le \langle v \rangle^4 \langle v_1 \rangle^2$ (since $\langle v \rangle^4 \langle v_1 \rangle^2 - (|v|+|v_1|)^2 = (1 - |v||v_1|)^2 + |v|^2\langle v \rangle^2 \langle v_1 \rangle^2 \ge 0$), which gives both $|v - v_1|\langle v_1 \rangle^2 \le \langle v \rangle^2 \langle v_1 \rangle^3$ and (swapping $v \leftrightarrow v_1$) $|v - v_1|\langle v \rangle^2 \le \langle v \rangle^3 \langle v_1 \rangle^2$, we obtain
  $$
  \begin{aligned}
  -\int_{\mathbb{R}^d} \mathbf{1}_{\{n(v)<0\}} \mathcal{Q}(n, n)(v)\,\langle v \rangle^2\,\mathrm{d}v
  &\le c_d \iint_{\mathbb{R}^{2d}} |v - v_1| \big[ n_-(v) n_+(v_1) \langle v_1 \rangle^2 + n_-(v) n_-(v_1) \langle v \rangle^2 \big]\,\mathrm{d}v_1\,\mathrm{d}v \\
  &\le c_d \iint_{\mathbb{R}^{2d}} n_-(v) \langle v \rangle^2 \big( n_+(v_1) + n_-(v_1) \big) \langle v_1 \rangle^3\,\mathrm{d}v_1\,\mathrm{d}v \le c_d M_3[n] \int_{\mathbb{R}^d} n_-(v)\langle v \rangle^2\,\mathrm{d}v
  \end{aligned}
  $$
  (after relabeling $v \leftrightarrow v_1$ in the $n_- n_-$ integral and using $n_+ + n_- = |n|$). Integrating over $x \in \mathbb{T}^d$ and $s \in [0, t]$ yields
  $$
  \mathcal{E}_-(t) \le \frac{c_d M_3[n]}{\delta} \int_0^t \mathcal{E}_-(s)\,\mathrm{d}s \qquad \forall t \in [0, t_{\mathrm{fin}}].
  $$
  Since $\mathcal{E}_-(0) = 0$ and $M_3[n] < \infty$, Grönwall's inequality gives $\mathcal{E}_-(t) = 0$ for all $t \in [0, t_{\mathrm{fin}}]$, hence $n(t, x, v) \ge 0$ a.e. on $[0, t_{\mathrm{fin}}] \times \mathbb{T}^d \times \mathbb{R}^d$ (in particular $n_\delta \ge 0$).
- *Uniqueness in $L^1_{x,v}(\langle v \rangle^2)$:* Let $n_1, n_2$ be any two Gaussian-bounded mild solutions of (1.1) on $[0, t_{\mathrm{fin}}]$ with the same nonnegative initial data $n_1(0) = n_2(0) \ge 0$. By the nonnegativity bound just proved, both $n_1 \ge 0$ and $n_2 \ge 0$ a.e., so $m := \frac{1}{2}(n_1 + n_2) \ge 0$ a.e. with $M_3[m] < \infty$. Set $w := n_1 - n_2$ and $\mathcal{W}(t) := \iint_{\mathbb{T}^d \times \mathbb{R}^d} |w(t, x, v)| \langle v \rangle^2\,\mathrm{d}x\,\mathrm{d}v$ ($\mathcal{W}(0) = 0$). By bilinearity and symmetry of (1.2), $\mathcal{Q}(n_1, n_1) - \mathcal{Q}(n_2, n_2) = 2\mathcal{Q}(w, m)$ has integrand $w(v')m(v_1') + m(v')w(v_1') - w(v)m(v_1) - m(v)w(v_1)$. Applying the same characteristic regularization with $\phi_\eta(r) := \sqrt{r^2 + \eta^2} - \eta \in C^\infty(\mathbb{R})$ ($\phi_\eta(r) \to |r|$, $\phi_\eta'(r) \to \operatorname{sgn}(r)$ for every $r \in \mathbb{R}$ with $\operatorname{sgn}(0) = 0$) and dominated convergence as $\eta \downarrow 0$, then using $m \ge 0$, $\operatorname{sgn}(w(v)) w(v) = |w(v)|$, the pre-post involution and $(v, v_1, \omega) \mapsto (v_1, v, -\omega)$ relabeling, and the identical energy-conservation cancellation (3.15), we obtain
  $$
  \begin{aligned}
  \int_{\mathbb{R}^d} \operatorname{sgn}(w(v)) \big[\mathcal{Q}(n_1, n_1) - \mathcal{Q}(n_2, n_2)\big](v)\,\langle v \rangle^2\,\mathrm{d}v
  &\le \iiint ((v - v_1)\cdot\omega)_+\, |w(v)|\, m(v_1)\, \big(\langle v' \rangle^2 + \langle v_1' \rangle^2 - \langle v \rangle^2 + \langle v_1 \rangle^2\big)\,\mathrm{d}\omega\,\mathrm{d}v_1\,\mathrm{d}v \\
  &= 2 c_d \iint_{\mathbb{R}^{2d}} |v - v_1|\, |w(v)|\, m(v_1)\, \langle v_1 \rangle^2\,\mathrm{d}v_1\,\mathrm{d}v \\
  &\le 2 c_d M_3[m] \int_{\mathbb{R}^d} |w(v)| \langle v \rangle^2\,\mathrm{d}v,
  \end{aligned}
  $$
  where the last step again uses $|v - v_1|\langle v_1 \rangle^2 \le \langle v \rangle^2 \langle v_1 \rangle^3$. Integrating in $(x, s)$ gives
  $$
  \mathcal{W}(t) \le \mathcal{W}(0) + \frac{2 c_d M_3[m]}{\delta} \int_0^t \mathcal{W}(s)\,\mathrm{d}s \qquad \forall t \in [0, t_{\mathrm{fin}}],
  $$
  so Grönwall's inequality yields $\mathcal{W}(t) = 0$ and $n_1 = n_2$ a.e. on $[0, t_{\mathrm{fin}}] \times \mathbb{T}^d \times \mathbb{R}^d$.

Finally, integrating the additive mild form of (1.1) over $\mathbb{T}^d \times \mathbb{R}^d$ (justified by Fubini since $\mathcal{Q}(n_\delta, n_\delta) \in L^\infty_t L^1_{x,v}$) and using $\int_{\mathbb{R}^d} \mathcal{Q}(n_\delta, n_\delta)\,\mathrm{d}v = 0$ gives mass conservation $\int n_\delta(t) = \int n_0^\delta = 1$ for all $t \in [0, \tau_*/\delta]$. Thus $n_\delta$ satisfies every hypothesis of Theorem 1.1 ([Hua26, Eq. (1.3)–(1.4)]). $\square$

---

## 4. Proof of the $d \ge 4$ Boltzmann-to-Compressible-Euler Theorem (Arbitrary Temperature Ratio)

Let $(\rho, u, T) \in C^\infty([0, T_*] \times \mathbb{T}^d)$ be a smooth solution of the $d$-dimensional compressible Euler system (1.10) with $0 < \rho_{\min} \le \rho \le \rho_{\max}$ and $0 < T_{\min} \le T \le T_{\max}$. Set $T_{\mathrm{glob}} := 2 T_{\max}$ and define the global Maxwellian $\mathcal{M}_*(v) := (2\pi T_{\mathrm{glob}})^{-d/2} e^{-|v|^2/(2 T_{\mathrm{glob}})}$.

### 4.1 $d$-Dimensional Hilbert Expansion and Linearized Friedrichs Symmetrizer

Set $m := \lfloor d/2 \rfloor + 2$ and $K := m$, and expand
$$
n_\delta(t, x, v) = \mathcal{M}(t, x, v) + \sum_{j=1}^K \delta^j F_j(t, x, v) + \delta^m F_R(t, x, v).
\tag{4.1}
$$
Equating powers $\delta^{j-1}$ ($j = 1, \dots, K$) in $(\partial_t + v \cdot \nabla_x) n_\delta = \delta^{-1} \mathcal{Q}(n_\delta, n_\delta)$ yields the Hilbert hierarchy
$$
\mathcal{L}_{\mathcal{M}} F_j = (\partial_t + v \cdot \nabla_x) F_{j-1} - \sum_{i=1}^{j-1} \mathcal{Q}(F_i, F_{j-i}), \qquad F_0 := \mathcal{M}.
\tag{4.2}
$$
Decompose $F_j = P_{\mathcal{M}} F_j + (I - P_{\mathcal{M}}) F_j$ using the $L^2(\mathcal{M}^{-1}\,\mathrm{d}v)$-orthogonal projection onto $\mathrm{Ker}\,\mathcal{L}_{\mathcal{M}} = \mathrm{span}\{\mathcal{M}, (v_i - u_i)\mathcal{M}, (|v-u|^2 - dT)\mathcal{M}\}$, parameterized by
$$
P_{\mathcal{M}} F_j(t, x, v) = \mathcal{M}(t, x, v)\!\left[ \frac{\rho_j}{\rho} + \frac{u_j \cdot (v - u)}{T} + \frac{\theta_j}{2 T}\left( \frac{|v - u|^2}{T} - d \right) \right].
\tag{4.3}
$$
- For $j = 1$, orthogonality of $(\partial_t + v \cdot \nabla_x) \mathcal{M}$ to $\{1, v, |v|^2\}$ is equivalent to the compressible Euler system (1.10), so $(I - P_{\mathcal{M}}) F_1 = \mathcal{L}_{\mathcal{M}}^{-1}((\partial_t + v \cdot \nabla_x)\mathcal{M})$ is well-defined.
- Inductively for $j = 1, \dots, K - 1$, given $(I - P_{\mathcal{M}}) F_j$, the solvability condition for (4.2) at order $j + 1$ (since $\mathcal{Q}(\cdot, \cdot) \perp \{1, v, |v|^2\}$) is the $d$-dimensional **linearized compressible Euler system** for $U_j := (\rho_j, u_j, \theta_j)^T \in \mathbb{R}^{d+2}$:
  $$
  \begin{cases}
  \partial_t \rho_j + \nabla_x \cdot (\rho u_j + \rho_j u) = 0, \\
  \partial_t u_j + (u \cdot \nabla_x) u_j + \frac{T}{\rho} \nabla_x \rho_j + \nabla_x \theta_j + B_{u,j}(U_j) = -\frac{1}{\rho}\nabla_x \cdot \int (v - u)\otimes(v - u)(I - P_{\mathcal{M}}) F_j\,\mathrm{d}v, \\
  \partial_t \theta_j + u \cdot \nabla_x \theta_j + \frac{2 T}{d} \nabla_x \cdot u_j + B_{\theta,j}(U_j) = -\frac{2}{d\rho}\!\left( \nabla_x \cdot \int \frac{|v-u|^2}{2}(v-u)(I-P_{\mathcal{M}})F_j\,\mathrm{d}v + \sum_{k,l} \partial_{x_l} u_k \int (v_k - u_k)(v_l - u_l)(I-P_{\mathcal{M}})F_j\,\mathrm{d}v \right),
  \end{cases}
  \tag{4.4}
  $$
  where $B_{u,j}, B_{\theta,j}$ are smooth zero-order linear terms in $U_j$ (involving $\nabla_x(\rho, u, T)$). Multiplying the principal operator $\partial_t + \sum_{k=1}^d A_k(t,x)\partial_{x_k}$ on the left by the strictly positive diagonal **Friedrichs symmetrizer**
  $$
  S(t, x) := \operatorname{diag}\!\left( \frac{T}{\rho},\; \rho I_d,\; \frac{d \rho}{2 T} \right)
  \tag{4.5}
  $$
  makes every $S(t,x) A_k(t,x)$ symmetric (the off-diagonal entries are $(S A_k)_{0, 1+k} = (S A_k)_{1+k, 0} = T$ and $(S A_k)_{1+k, d+1} = (S A_k)_{d+1, 1+k} = \rho$). Hence (4.4) is a linear symmetric hyperbolic system on $[0, T_*] \times \mathbb{T}^d$ with smooth coefficients, so for any smooth zero-mean initial data (in particular $U_j(0, \cdot) \equiv 0$, which preserves $\int_{\mathbb{T}^d} \rho_j(t, x)\,\mathrm{d}x = 0$), it admits a unique smooth solution $U_j \in C^\infty([0, T_*] \times \mathbb{T}^d)$.
- At $j = K$, we define $(I - P_{\mathcal{M}}) F_K := \mathcal{L}_{\mathcal{M}}^{-1}\big((\partial_t + v\cdot\nabla_x) F_{K-1} - \sum_{i=1}^{K-1}\mathcal{Q}(F_i, F_{K-i})\big)$ and set $P_{\mathcal{M}} F_K \equiv 0$.

We now prove by induction on $j = 0, 1, \dots, K$ that for every $\eta \in (0, 1/2)$ and every derivative order $k \ge 0$,
$$
\sup_{t \in [0, T_*]} \sum_{|\alpha| + r \le k} \big\| \mathcal{M}^{-(1 - \eta)} \partial_t^r \partial_x^\alpha F_j(t) \big\|_{L^\infty_{x,v}} \le C_{j,k,\eta} < \infty \qquad (0 \le j \le K).
\tag{4.6}
$$
Indeed, for $j = 0$, $F_0 = \mathcal{M}$ satisfies (4.6) directly because every $(t,x)$-derivative of $\mathcal{M}$ at fixed $v$ is a polynomial in $(v - u)/\sqrt{T}$ times $\mathcal{M}$. Assuming (4.6) holds up to order $j - 1$ for every $\eta \in (0, 1/2)$ and every $k \ge 0$, consider $H_j := (\partial_t + v\cdot\nabla_x) F_{j-1} - \sum_{i=1}^{j-1}\mathcal{Q}(F_i, F_{j-i}) \in (\mathrm{Ker}\,\mathcal{L}_{\mathcal{M}})^\perp$. Given any target $\eta \in (0, 1/2)$ and $k \ge 0$, pick $\eta_0 := \eta/4 < \eta_1 := \eta/2 < \eta$:
- Applying $\partial^\beta$ ($|\beta| \le k$) to $(\partial_t + v\cdot\nabla_x) F_{j-1}$ yields derivatives of $F_{j-1}$ of order $\le k + 1$ multiplied by at most one power of $v$, which is bounded in $L^\infty(\mathcal{M}^{-(1-\eta_1)})$ by the inductive hypothesis at weight $\eta_0$ (since $|v|\mathcal{M}^{\eta_1 - \eta_0} \le C$).
- Applying $\partial^\beta$ to $\mathcal{Q}(F_i, F_{j-i})$ via the Leibniz rule $\sum_{\gamma \le \beta}\binom{\beta}{\gamma} \mathcal{Q}(\partial^\gamma F_i, \partial^{\beta-\gamma} F_{j-i})$ and Proposition 2.5 (1) (2.15) with $(\eta_0, \eta_1)$ bounds every term in $L^\infty(\mathcal{M}^{-(1-\eta_1)})$.
- By Proposition 2.5 (2) (2.16)–(2.17) (built on the corrected two-gain-kernel bound of Proposition 2.4 (2)), $(I - P_{\mathcal{M}}) F_j = \mathcal{L}_{\mathcal{M}}^{-1} H_j$ satisfies (4.6) at weight $\eta$ for every $k \ge 0$.
- For $1 \le j \le K - 1$, dominated convergence with (4.6) shows that the stress and heat-flux source terms on the RHS of (4.4) belong to $C^\infty([0, T_*] \times \mathbb{T}^d)$; hence the symmetric hyperbolic system (4.4) admits a unique smooth solution $U_j \in C^\infty([0, T_*] \times \mathbb{T}^d)$, and $P_{\mathcal{M}} F_j$ (given by (4.3), or equivalently Proposition 2.5 (3)) also obeys (4.6) for every $\eta \in (0, 1/2)$ and $k \ge 0$ (while $P_{\mathcal{M}} F_K \equiv 0$).

Fix
$$
\eta := \min\!\left(\frac{1}{8},\; \frac{T_{\min}}{32 m T_{\max}}\right) > 0.
$$
By (4.6) (applied at weight $\eta/2$) and Proposition 2.5 (1) (2.15) (applied with $(\eta/2, 2\eta)$), the Hilbert residual
$$
R_K := -(\partial_t + v \cdot \nabla_x) F_K + \sum_{\substack{1 \le i, j \le K \\ i + j \ge K + 1}} \delta^{i + j - K - 1} \mathcal{Q}(F_i, F_j)
\tag{4.7}
$$
satisfies $\sup_{t \in [0, T_*]} \|\mathcal{M}^{-(1 - 2\eta)} R_K(t)\|_\infty \le C$, and since $T_{\mathrm{glob}} = 2 T_{\max}$ and $\eta \le 1/8$ satisfy $\frac{1 - 2\eta}{2 T_{\max}} \ge \frac{3}{8 T_{\max}} > \frac{1}{4 T_{\mathrm{glob}}} = \frac{1}{8 T_{\max}}$, we have
$$
\sup_{t \in [0, T_*]} \Big( \big\| \mathcal{M}_*^{-1/2} R_K(t) \big\|_{L^2_{x,v}} + \big\| \langle v \rangle^\ell \mathcal{M}_*^{-1/2} R_K(t) \big\|_{L^\infty_{x,v}} \Big) \le C < \infty.
\tag{4.8}
$$
The initial data (1.11) corresponds to $F_R^0(x,v) := \delta^{1/2}\big(\mathcal{M}_*(v)^{3/4} - \gamma_* \mathcal{M}(0, x, v)\big)$, which satisfies $\int n_0^\delta = 1$ (since $\int \rho(0) = 1$, $\int \rho_j(0) = 0$, and $\int (\mathcal{M}_*^{3/4} - \gamma_* \mathcal{M}_0) = 0$). To verify strict positivity $n_0^\delta(x, v) > 0$ everywhere for **arbitrary** $T_{\max}/T_{\min} \ge 1$, set the velocity threshold $V_\delta^2 := 16 m T_{\max} |\log\delta|$:
- On $|v|^2 \le V_\delta^2$: using $|v - u_0|^2 \le 2|v|^2 + 2\|u_0\|_\infty^2$, we have $\frac{\eta}{2 T_{\min}}|v - u_0|^2 \le \frac{\eta}{T_{\min}} V_\delta^2 + C \le \frac{1}{2}|\log\delta| + C$ by our choice of $\eta$, hence by (4.6) $\sum_{j=1}^K \delta^j |F_j(0)| / \mathcal{M}_0 \le C' \sum_{j=1}^K \delta^{j - 1/2} \le C'' \delta^{1/2} \le \frac{1}{4}$ for $\delta \le \delta_0$, giving $n_0^\delta \ge \frac{1}{2}\mathcal{M}_0 > 0$.
- On $|v|^2 > V_\delta^2$: since $\eta \le 1/8$ and $|v - u_0|^2 \ge \frac{6}{7}|v|^2 - 6\|u_0\|_\infty^2$, we have $\mathcal{M}_0^{1-\eta}/\mathcal{M}_*^{3/4} \le C \exp\big((-\frac{7}{16 T_{\max}}\cdot\frac{6}{7} + \frac{3}{16 T_{\max}})|v|^2\big) = C e^{-\frac{3}{16 T_{\max}}|v|^2} \le C e^{-\frac{1}{8 T_{\max}}|v|^2} \le C \delta^{2m}$, hence $\sum_{j=1}^K \delta^j |F_j(0)| \le C' \delta^{2m + 1} \mathcal{M}_*^{3/4} \le \frac{1}{2} \delta^{m + 1/2} \mathcal{M}_*^{3/4}$ for $\delta \le \delta_0$, giving $n_0^\delta \ge \frac{1}{2}\delta^{m+1/2}\mathcal{M}_*^{3/4} > 0$. Moreover,
$$
\|\mathcal{M}_*^{-1/2} F_R^0\|_{L^2_{x,v}} + \|\langle v \rangle^\ell \mathcal{M}_*^{-1/2} F_R^0\|_{L^\infty_{x,v}} \le C_0 \delta^{1/2}.
\tag{4.9}
$$

### 4.2 Arbitrary-Temperature-Ratio Caflisch Splitting and $\mathcal{M}_*$-Weighted Kernel Bounds

The remainder $F_R$ satisfies (with $K = m$)
$$
\left( \partial_t + v \cdot \nabla_x - \frac{1}{\delta} \mathcal{L}_{\mathcal{M}} \right) F_R = \mathcal{N}_\delta(F_R) + R_K, \qquad F_R(0) = F_R^0,
\tag{4.10}
$$
where $\mathcal{N}_\delta(F_R) := \sum_{j=1}^K \delta^{j-1} [\mathcal{Q}(F_j, F_R) + \mathcal{Q}(F_R, F_j)] + \delta^{m-1} \mathcal{Q}(F_R, F_R)$.

Write $\mathcal{L}_{\mathcal{M}} F = -\nu_{\mathcal{M}}(t,x,v) F + \mathcal{K}_{\mathcal{M}} F$, where $\nu_{\mathcal{M}}(t,x,v) = \rho(t,x) T(t,x)^{1/2} \nu_d\big((v-u)/\sqrt{T}\big)$ satisfies $\nu_0 \langle v \rangle \le \nu_{\mathcal{M}}(t,x,v) \le \nu_1 \langle v \rangle$ uniformly on $[0, T_*] \times \mathbb{T}^d$. Define the $\mathcal{M}_*$-conjugated operator $K_* g := \mathcal{M}_*^{-1/2} \mathcal{K}_{\mathcal{M}}(\mathcal{M}_*^{1/2} g)$ with kernel $k_*(t, x; v, v')$.

**Lemma 4.1 ($\mathcal{M}_*$-weighted kernel and bilinear bounds with NO restriction on $T_{\max}/T_{\min}$, using both gain kernels).** *With $T_{\mathrm{glob}} = 2 T_{\max} > T_{\max}$:*
1. *There exist $C, c > 0$ depending only on $(d, \rho_{\min}, \rho_{\max}, T_{\min}, T_{\max}, \|u\|_\infty)$ such that uniformly on $[0, T_*] \times \mathbb{T}^d$, the full $\mathcal{M}_*$-conjugated kernel $k_* = k_{*,2a} + k_{*,2b} - k_{*,1}$ satisfies*
   $$
   |k_*(t, x; v, v')| \le C \left[ \left(\frac{1}{|v - v'|^{d-2}} + \frac{1}{|v - v'|}\right) \exp\!\left(-c|v - v'|^2 - c \frac{(|v|^2 - |v'|^2)^2}{|v - v'|^2}\right) + |v - v'| e^{-c(|v|^2 + |v'|^2)} \right].
   \tag{4.11}
   $$
   *In particular, the upper bound is symmetric in $(v, v')$, so both row and column integrals satisfy*
   $$
   \int_{\mathbb{R}^d} |k_*(t, x; v, v')|\,\mathrm{d}v' \le \frac{C'}{1 + |v|}, \qquad
   \int_{|v| > R} |k_*(t, x; v, v')|\,\mathrm{d}v \le \frac{C'}{1 + R},
   \tag{4.12}
   $$
   *and likewise $k_{*,\ell}(v,v') := \langle v \rangle^\ell \langle v' \rangle^{-\ell} k_*(v, v')$ satisfies $\int_{\mathbb{R}^d} |k_{*,\ell}(v, v')|\,\mathrm{d}v' \le C_\ell (1+|v|)^{-1}$.*
2. *For $F_j$ ($1 \le j \le K$) obeying (4.6) with $\eta = 1/8$, and any $g$ with $F = \mathcal{M}_*^{1/2} g$,*
   $$
   \big\| \nu_{\mathcal{M}}^{-1/2} \mathcal{M}_*^{-1/2} \big(\mathcal{Q}(F_j, F) + \mathcal{Q}(F, F_j)\big) \big\|_{L^2_v} \le C \|g\|_\nu,
   \tag{4.13}
   $$
   *and for $F_a = \mathcal{M}_*^{1/2} g_a$, $F_b = \mathcal{M}_*^{1/2} \langle v \rangle^{-\ell} h_b$ ($\ell > d$),*
   $$
   \big\| \nu_{\mathcal{M}}^{-1/2} \mathcal{M}_*^{-1/2} \mathcal{Q}(F_a, F_b) \big\|_{L^2_v} \le C \|h_b\|_{L^\infty_v} \|g_a\|_\nu,
   \tag{4.14}
   $$
   *while in $L^\infty_v(\langle v \rangle^\ell)$ ($\ell > d$),*
   $$
   \langle v \rangle^\ell \big|\mathcal{M}_*^{-1/2} \mathcal{Q}(F_j, F_b)(v)\big| \le C (1 + |v|) \|h_b\|_{L^\infty_v}, \qquad
   \langle v \rangle^\ell \big|\mathcal{M}_*^{-1/2} \mathcal{Q}(F_a, F_b)(v)\big| \le C (1 + |v|) \|h_a\|_{L^\infty_v} \|h_b\|_{L^\infty_v}.
   \tag{4.15}
   $$

*Proof.* (1) From (1.2), $\mathcal{K}_{\mathcal{M}} = \mathcal{K}_{\mathcal{M},2a} + \mathcal{K}_{\mathcal{M},2b} - \mathcal{K}_{\mathcal{M},1}$.
- *Loss-exchange $k_{*,1}$:* $k_{*,1}(v,v') = c_d |v - v'| \frac{\mathcal{M}(v)}{\mathcal{M}_*(v)^{1/2}} \mathcal{M}_*(v')^{1/2}$, where $-\frac{|v-u|^2}{2T} + \frac{|v|^2}{4 T_{\mathrm{glob}}} \le -\big(\frac{1}{2 T_{\max}} - \frac{1}{8 T_{\max}}\big)|v|^2 + C|v| \le -\frac{1}{4 T_{\max}}|v|^2 + C'$.
- *First gain $k_{*,2a}$ ($g$ at $v'$):* By energy conservation $|v|^2 - |v'|^2 = |v_1'|^2 - |v_1|^2$,
  $$
  \frac{\mathcal{M}(v_1') \mathcal{M}_*(v')^{1/2}}{\mathcal{M}_*(v)^{1/2}} \le C \exp\!\left( -\frac{|v_1' - u|^2}{2T} + \frac{|v_1'|^2 - |v_1|^2}{4 T_{\mathrm{glob}}} \right) \le C' \exp\!\left( -\frac{3}{8 T_{\max}}|v_1'|^2 - \frac{1}{8 T_{\max}}|v_1|^2 + C|v_1'| \right) \le C'' e^{-\frac{1}{10 T_{\max}}(|v_1'|^2 + |v_1|^2)}.
  $$
  Substituting (2.5a)–(2.5b) and integrating over $z \in (v'-v)^\perp$ gives the $|v - v'|^{-(d-2)}$ term in (4.11).
- *Second gain $k_{*,2b}$ ($g$ at $v_1'$):* By energy conservation $|v|^2 - |v_1'|^2 = |v'|^2 - |v_1|^2$,
  $$
  \frac{\mathcal{M}(v') \mathcal{M}_*(v_1')^{1/2}}{\mathcal{M}_*(v)^{1/2}} \le C \exp\!\left( -\frac{|v' - u|^2}{2T} + \frac{|v'|^2 - |v_1|^2}{4 T_{\mathrm{glob}}} \right) \le C'' e^{-\frac{1}{10 T_{\max}}(|v'|^2 + |v_1|^2)}.
  $$
  Substituting (2.5c)–(2.5d) and bounding the transverse integral $\int_{(v_1'-v)^\perp} |w'|^{-(d-3)} e^{-\frac{1}{5 T_{\max}}|\tilde{v}_\perp + w'|^2}\,\mathrm{d}\mathcal{H}^{d-1}(w') \le \frac{5 T_{\max}}{2}|\mathbb{S}^{d-2}|$ by symmetric decreasing rearrangement gives the $|v - v'|^{-1}$ term in (4.11).

The row bound in (4.12) follows verbatim from Lemma 2.2 (with $p \in \{d - 2, 1\}$). For the column bound over $|v| > R$: if $|v'| > R/2$, symmetry of (4.11) gives $\le C'/(1 + R/2)$; if $|v'| \le R/2$, then $|v - v'| > R/2$, so (4.11) decays as $e^{-c R^2/8}$.

(2) For (4.13), $|F_j(w)| \le C \mathcal{M}(w)^{7/8}$ implies for both gain terms ($w = v_1'$ with $g(v')$, and $w = v'$ with $g(v_1')$) that
$$
\frac{|F_j(v_1')|\mathcal{M}_*(v')^{1/2}}{\mathcal{M}_*(v)^{1/2}} \le C' e^{-\frac{1}{10 T_{\max}}(|v_1'|^2 + |v_1|^2)}, \qquad
\frac{|F_j(v')|\mathcal{M}_*(v_1')^{1/2}}{\mathcal{M}_*(v)^{1/2}} \le C' e^{-\frac{1}{10 T_{\max}}(|v'|^2 + |v_1|^2)},
$$
since $\frac{7}{16 T_{\max}} - \frac{1}{8 T_{\max}} = \frac{5}{16 T_{\max}} > \frac{1}{10 T_{\max}}$. Applying Cauchy–Schwarz in $(\omega, v_1)$ with the respective exponential weights (each integrating to $\le C(1+|v|) \le C'\nu_{\mathcal{M}}(v)$), dividing by $\nu_{\mathcal{M}}(v) \ge \nu_0$, and applying the pre-post involution $(v, v_1) \leftrightarrow (v', v_1')$ (plus relabeling $v \leftrightarrow v_1$ for the second gain term) yields (4.13); the loss terms follow directly from $|v - v_1| \le (1 + |v|)(1 + |v_1|)$. For (4.14), energy conservation of the global Maxwellian $\mathcal{M}_*$ gives $\mathcal{M}_*(v)^{-1/2}\mathcal{M}_*(v')^{1/2}\mathcal{M}_*(v_1')^{1/2} = \mathcal{M}_*(v_1)^{1/2}$; applying Cauchy–Schwarz with weight $((v-v_1)\cdot\omega)_+ \mathcal{M}_*(v_1)^{1/2}$ and then the pre-post involution (and $v \leftrightarrow v_1$ relabeling for the symmetric term) gives $\le C \|h_b\|_\infty^2 \iiint ((v-v_1)\cdot\omega)_+ \langle v_1 \rangle^{-2\ell} |g_a(v)|^2\,\mathrm{d}\omega\,\mathrm{d}v_1\,\mathrm{d}v \le C' \|h_b\|_\infty^2 \|g_a\|_\nu^2$ since $2\ell > d + 1$. Inequality (4.15) follows identically from (2.11) with $M$ replaced by $\mathcal{M}_*$. $\square$

### 4.3 Coupled $(g_1, g_2)$ Energy Estimate and Single-Iteration $L^2 \to L^\infty$ Closure

Following Caflisch's splitting idea, write the remainder $F_R$ as a sum of two parts:
$$
F_R(t, x, v) = \mathcal{M}(t, x, v)^{1/2} g_1(t, x, v) + \mathcal{M}_*(v)^{1/2} g_2(t, x, v),
\tag{4.16}
$$
where $R \gg 1$ is a large velocity cutoff chosen independently of $\delta$. Let $A(t,x,v) := \mathcal{M}^{-1/2}(\partial_t + v\cdot\nabla_x)\mathcal{M}^{1/2} = \frac{1}{2}(\partial_t + v\cdot\nabla_x)\log \mathcal{M}$, which satisfies $|A(t,x,v)| \le C(1 + |v|^3)$, and let $L_{\mathcal{M}} g := \mathcal{M}^{-1/2}\mathcal{L}_{\mathcal{M}}(\mathcal{M}^{1/2} g)$. Require $(g_1, g_2)$ to solve the coupled system on $[0, T_*] \times \mathbb{T}^d \times \mathbb{R}^d$:
$$
\begin{cases}
\displaystyle \left(\partial_t + v \cdot \nabla_x + \mathbf{1}_{|v| \le R} A - \frac{1}{\delta} L_{\mathcal{M}}\right) g_1 = \frac{1}{\delta} \mathbf{1}_{|v| \le R} \mathcal{M}^{-1/2} \mathcal{K}_{\mathcal{M}}(\mathcal{M}_*^{1/2} g_2), & g_1(0) = 0, \\[8pt]
\displaystyle \left(\partial_t + v \cdot \nabla_x + \frac{\nu_{\mathcal{M}}}{\delta} - \frac{1}{\delta} \mathbf{1}_{|v| > R} K_*\right) g_2 = -\mathbf{1}_{|v| > R} A \frac{\mathcal{M}^{1/2}}{\mathcal{M}_*^{1/2}} g_1 + \mathcal{M}_*^{-1/2} \mathcal{N}_\delta(F_R) + \mathcal{M}_*^{-1/2} R_K, & g_2(0) = \mathcal{M}_*^{-1/2} F_R^0.
\end{cases}
\tag{4.17}
$$
Multiplying the first equation by $\mathcal{M}^{1/2}$, the second by $\mathcal{M}_*^{1/2}$, and summing shows immediately that $F_R = \mathcal{M}^{1/2} g_1 + \mathcal{M}_*^{1/2} g_2$ solves the exact remainder equation (4.10) with $F_R(0) = F_R^0$! Notice that the cubic transport commutator $A$ on $|v| > R$ has been moved into the $g_2$ equation, where it is multiplied by $\mathcal{M}^{1/2}/\mathcal{M}_*^{1/2} \le C e^{-\frac{1}{8 T_{\max}}|v|^2}$ (bounded uniformly because $T_{\mathrm{glob}} = 2 T_{\max} > T_{\max}$).

**Theorem 4.2 (Boltzmann-to-Compressible-Euler in $d \ge 4$, arbitrary temperature ratio).** *Set $m = K = \lfloor d/2 \rfloor + 2$ and $\ell := d + 1$. There exist $\delta_0 > 0$ and $C(T_*) > 0$ such that for every $0 < \delta \le \delta_0$, the system (4.17) admits a unique solution $(g_1, g_2)$ on $[0, T_*]$ whose sum $F_R = \mathcal{M}^{1/2} g_1 + \mathcal{M}_*^{1/2} g_2$ satisfies*
$$
\sup_{t \in [0, T_*]} \left( \|g_1(t)\|_{L^2_{x,v}} + \delta^{-1/2} \|g_2(t)\|_{L^2_{x,v}} + \delta^{d/2} \big\|\langle v \rangle^\ell \mathcal{M}_*^{-1/2} F_R(t)\big\|_{L^\infty_{x,v}} \right) \le C(T_*).
\tag{4.18}
$$
*Consequently, $n_\delta = \mathcal{M} + \sum_{j=1}^K \delta^j F_j + \delta^m F_R$ is a nonnegative, mass-conserving mild solution of (1.1) on $[0, T_*]$ with $\alpha = \delta^{-1}$ satisfying*
$$
\sup_{t \in [0, T_*]} \big\| \mathcal{M}_*^{-1/2} \langle v \rangle^\ell \delta^m F_R(t) \big\|_{L^\infty_{x,v}} \le C(T_*)\, \delta^{m - d/2} \le C(T_*)\, \delta^{3/2},
\tag{4.19}
$$
*and hypothesis (1.4) holds with $\beta_{\mathrm{Eul}} = (24 T_{\max})^{-1}$ and a constant $A_{\mathrm{Eul}}$ independent of $\delta \in (0, \delta_0]$.*

*Proof.* **Step 1 (Combined weighted $L^2$ energy inequality).**
Set $h_R := \langle v \rangle^\ell \mathcal{M}_*^{-1/2} F_R$ and note that $\mathcal{M}_*^{-1/2} F_R = \frac{\mathcal{M}^{1/2}}{\mathcal{M}_*^{1/2}} g_1 + g_2$, so $\|\mathcal{M}_*^{-1/2} F_R\|_\nu \le C(\|g_1\|_{L^2} + \|(I-P_{\mathcal{M}})g_1\|_\nu + \|g_2\|_\nu)$ globally on $\mathbb{T}^d \times \mathbb{R}^d$ (using $\sup \frac{\mathcal{M}^{1/2}}{\mathcal{M}_*^{1/2}} \le C$ and $\|P_{\mathcal{M}} g_1\|_\nu \le C \|g_1\|_{L^2}$).

Take the $L^2(\mathbb{T}^d \times \mathbb{R}^d)$ inner product of the $g_1$-equation with $g_1$. By (2.9) rescaled to $\mathcal{M}$, $\langle -L_{\mathcal{M}} g_1, g_1 \rangle \ge c_1 \|(I - P_{\mathcal{M}}) g_1\|_\nu^2$. Since $|A| \le C(R)$ on $|v| \le R$ and $\mathbf{1}_{|v| \le R} \mathcal{M}^{-1/2} \mathcal{K}_{\mathcal{M}}(\mathcal{M}_*^{1/2} \cdot)$ is bounded on $L^2_v$ with norm $C_1(R)$ (because $\mathcal{M}^{-1/2} \le C(R)$ on $|v| \le R$ and $K_*$ is bounded on $L^2_v$ by (4.12)),
$$
\frac{1}{2}\frac{\mathrm{d}}{\mathrm{d}t}\|g_1\|_{L^2}^2 + \frac{c_1}{\delta} \|(I - P_{\mathcal{M}}) g_1\|_\nu^2 \le C(R) \|g_1\|_{L^2}^2 + \frac{C_1(R)}{\delta} \|g_2\|_{L^2} \|g_1\|_{L^2}.
\tag{4.20}
$$

Next, take the $L^2(\mathbb{T}^d \times \mathbb{R}^d)$ inner product of the $g_2$-equation with $g_2$. By Schur's test using BOTH row and column bounds in (4.12),
$$
\left|\frac{1}{\delta}\langle \mathbf{1}_{|v| > R} K_* g_2, g_2 \rangle\right| \le \frac{C'}{\delta (1 + R)} \|g_2\|_{L^2}^2 \le \frac{\nu_0}{2\delta} \|g_2\|_\nu^2
$$
once $R$ is fixed large enough that $C'/(1 + R) \le \nu_0/2$. Fix this $R$ once and for all. For the remaining RHS terms of the $g_2$-equation, apply Cauchy–Schwarz with weight $\nu_{\mathcal{M}}^{\pm 1/2}$ against $\frac{\nu_0}{4\delta}\|g_2\|_\nu^2$ and Lemma 4.1 (4.13)–(4.14):
$$
\frac{1}{2}\frac{\mathrm{d}}{\mathrm{d}t}\|g_2\|_{L^2}^2 + \frac{\nu_0}{4\delta}\|g_2\|_\nu^2 \le C \delta \Big[ \|g_1\|_{L^2}^2 + \|(I - P_{\mathcal{M}}) g_1\|_\nu^2 + \|g_2\|_\nu^2 + \delta^{2(m-1)} \|h_R\|_\infty^2 \big(\|g_1\|_{L^2}^2 + \|(I - P_{\mathcal{M}}) g_1\|_\nu^2 + \|g_2\|_\nu^2\big) + \|R_K\|_{L^2(\mathcal{M}_*^{-1})}^2 \Big].
\tag{4.21}
$$

Now add (4.20) to **$\frac{1}{\delta}$ times (4.21)**! The crucial cross-term in (4.20) is absorbed by Young's inequality against the $\frac{\nu_0}{4\delta^2}\|g_2\|_\nu^2$ dissipation from $\frac{1}{\delta}$(4.21):
$$
\frac{C_1(R)}{\delta} \|g_2\|_{L^2} \|g_1\|_{L^2} \le \frac{\nu_0}{8\delta^2}\|g_2\|_{L^2}^2 + \frac{2 C_1(R)^2}{\nu_0} \|g_1\|_{L^2}^2,
$$
where the leftover $\|g_1\|_{L^2}^2$ coefficient is **$O(1)$** (independent of $\delta$!), while in $\frac{1}{\delta}$(4.21) the factor $\frac{1}{\delta} \cdot C\delta = C$ cancels $\delta$ identically! Therefore, for all $\delta \le \delta_0$ (so $C \le \min(\frac{c_1}{4\delta}, \frac{\nu_0}{16\delta^2})$) and assuming the bootstrap bound $\delta^{m-1} \sup_{[0,T_*]} \|h_R\|_\infty \le 1$, we obtain
$$
\frac{1}{2}\frac{\mathrm{d}}{\mathrm{d}t}\!\left(\|g_1\|_{L^2}^2 + \frac{1}{\delta}\|g_2\|_{L^2}^2\right) + \frac{c_1}{2\delta}\|(I - P_{\mathcal{M}})g_1\|_\nu^2 + \frac{\nu_0}{16\delta^2}\|g_2\|_\nu^2 \le C_*(R)\|g_1\|_{L^2}^2 + C_2.
\tag{4.22}
$$
Since $g_1(0) = 0$ and $\delta^{-1}\|g_2(0)\|_{L^2}^2 \le C_0^2$ by (4.9), Grönwall on $[0, T_*]$ yields
$$
\sup_{t \in [0, T_*]} \left(\|g_1(t)\|_{L^2}^2 + \frac{1}{\delta}\|g_2(t)\|_{L^2}^2\right) + \int_0^{T_*}\!\left(\frac{c_1}{\delta}\|(I-P_{\mathcal{M}})g_1\|_\nu^2 + \frac{\nu_0}{8\delta^2}\|g_2\|_\nu^2\right)\mathrm{d}t \le C_3(R, T_*).
\tag{4.23}
$$

**Step 2 (Rigorous time-dependent linear evolution with spatial transport, a priori $L^\infty$ finiteness, and single-iteration $L^2 \to L^\infty$ bootstrap).**
Define the Picard iteration $(g_1^{(k)}, g_2^{(k)}) \mapsto (g_1^{(k+1)}, g_2^{(k+1)})$ on $[0, T_*]$ starting from $(g_1^{(0)}, g_2^{(0)}) = (0, 0)$, where $(g_1^{(k+1)}, g_2^{(k+1)})$ solves the non-autonomous linear coupled transport system obtained from (4.17) by keeping all linear terms $\mathcal{L}_{\mathrm{pert}}(F_R^{(k+1)}) := \sum_{j=1}^K \delta^{j-1}[\mathcal{Q}(F_j, F_R^{(k+1)}) + \mathcal{Q}(F_R^{(k+1)}, F_j)]$ on the left-hand side and freezing only the quadratic input $S^{(k)} := \delta^{m-1}\mathcal{M}_*^{-1/2}\mathcal{Q}(F_R^{(k)}, F_R^{(k)}) + \mathcal{M}_*^{-1/2} R_K$ on the right-hand side.

- *(Rigorous non-autonomous linear evolution with spatial transport in $L^2 \times L^2$)* Rewrite the linear system for $U = (g_1, g_2)$ with source $S \in L^2([0, T_*]; L^2_{\nu^{-1}})$ in characteristic-damping form:
  $$
  \left(\partial_t + v\cdot\nabla_x + \frac{\nu_{\mathcal{M}}(t,x,v)}{\delta}\right) \begin{pmatrix} g_1 \\ g_2 \end{pmatrix} = \mathcal{B}_{\mathrm{bdd}}(t) \begin{pmatrix} g_1 \\ g_2 \end{pmatrix} + \begin{pmatrix} 0 \\ \mathcal{M}_*^{-1/2}\mathcal{L}_{\mathrm{pert}}(\mathcal{M}^{1/2} g_1 + \mathcal{M}_*^{1/2} g_2) + S \end{pmatrix},
  $$
  where $\mathcal{B}_{\mathrm{bdd}}(t)$ collects the $L^2_{x,v} \to L^2_{x,v}$-bounded operators $-\mathbf{1}_{|v|\le R} A$, $\frac{1}{\delta} K_{\mathcal{M}}$, $\frac{1}{\delta}\mathbf{1}_{|v|\le R}\mathcal{M}^{-1/2}\mathcal{K}_{\mathcal{M}}(\mathcal{M}_*^{1/2}\cdot)$, $-\mathbf{1}_{|v|>R} A \frac{\mathcal{M}^{1/2}}{\mathcal{M}_*^{1/2}}$, and $\frac{1}{\delta}\mathbf{1}_{|v|>R} K_*$, obeying $\|\mathcal{B}_{\mathrm{bdd}}(t)\|_{L^2 \to L^2} \le C_B(R) \delta^{-1}$ uniformly on $[0, T_*]$ (by Lemmas 2.2 and 4.1). Define the explicit free-transport damping propagator
  $$
  (\mathcal{U}(t, s) f)(x, v) := \exp\!\left(-\frac{1}{\delta}\int_s^t \nu_{\mathcal{M}}(\sigma, x - (t-\sigma)v, v)\,\mathrm{d}\sigma\right) f\big(x - (t - s)v, v\big).
  $$
  For any subinterval $[t_0, t_1] \subseteq [0, T_*]$ of length $\Delta t = t_1 - t_0$, equip $C([t_0, t_1]; L^2_{x,v}^2) \cap L^2([t_0, t_1]; (L^2_\nu)^2)$ with the Banach norm $\|U\|_{\mathcal{E}([t_0, t_1])}^2 := \sup_{t \in [t_0, t_1]} \|U(t)\|_{L^2}^2 + \frac{1}{\delta}\int_{t_0}^{t_1} \|U(s)\|_\nu^2\,\mathrm{d}s$. Along each characteristic $x(t) = x_0 + tv$ (measure-preserving on $\mathbb{T}^d$), differentiating $\frac{1}{2}|w(t, x_0 + tv, v)|^2$ for $w(t) := \int_{t_0}^t \mathcal{U}(t, s) f(s)\,\mathrm{d}s$ ($f \in L^2([t_0, t_1]; L^2_{\nu^{-1}})$) and integrating over $(x_0, v)$ via Fubini gives the exact characteristic energy bound
  $$
  \sup_{t \in [t_0, t_1]} \|w(t)\|_{L^2_{x,v}}^2 + \frac{1}{\delta}\int_{t_0}^{t_1} \|w(s)\|_{L^2_\nu}^2\,\mathrm{d}s \le \delta \int_{t_0}^{t_1} \|f(s)\|_{L^2_{\nu^{-1}}}^2\,\mathrm{d}s.
  $$
  Let $\Psi_{t_0}(U)(t) := \mathcal{U}(t, t_0) U(t_0) + \int_{t_0}^t \mathcal{U}(t, s) [\mathcal{B}_{\mathrm{bdd}}(s) U(s) + (0, \mathcal{M}_*^{-1/2}\mathcal{L}_{\mathrm{pert}}(\mathcal{M}^{1/2} g_1 + \mathcal{M}_*^{1/2} g_2) + S)(s)]\,\mathrm{d}s$. By Lemma 4.1 (4.13) (since $\mathcal{M}^{1/2}/\mathcal{M}_*^{1/2} \le C$), $\|\nu_{\mathcal{M}}^{-1/2}\mathcal{M}_*^{-1/2}\mathcal{L}_{\mathrm{pert}}(\mathcal{M}^{1/2} g_1 + \mathcal{M}_*^{1/2} g_2)\|_{L^2} \le C_L (\|g_1\|_\nu + \|g_2\|_\nu)$ with $C_L$ independent of $\delta$. Hence for any $U, \widetilde{U}$ sharing initial data at $t_0$ ($D = U - \widetilde{U}$),
  $$
  \|\Psi_{t_0}(U) - \Psi_{t_0}(\widetilde{U})\|_{\mathcal{E}([t_0, t_1])}^2
  \le 2\delta \int_{t_0}^{t_1} \Big( \nu_0^{-1} C_B(R)^2 \delta^{-2} \|D(s)\|_{L^2}^2 + 2 C_L^2 \|D(s)\|_\nu^2 \Big)\,\mathrm{d}s
  \le \Big( \frac{2 C_B(R)^2}{\nu_0 \delta} \Delta t + 4 C_L^2 \delta^2 \Big) \|D\|_{\mathcal{E}([t_0, t_1])}^2.
  $$
  Choosing $\delta \le \delta_0$ so $4 C_L^2 \delta^2 \le \frac{1}{8}$ and setting $\Delta t := \min(T_*, \frac{\nu_0 \delta}{16 C_B(R)^2})$, $\Psi_{t_0}$ is a strict contraction (factor $\le \frac{1}{2}$) on $\mathcal{E}([t_0, t_0+\Delta t])$. Stepping forward $\lceil T_* / \Delta t \rceil$ times from $t_0 = 0$ constructs the **unique** mild solution $(g_1^{(k+1)}, g_2^{(k+1)}) \in C([0, T_*]; L^2_{x,v}^2) \cap L^2([0, T_*]; (L^2_\nu)^2)$ of the linear spatial-transport system (4.17) on all of $[0, T_*]$. Furthermore, because both $g_i$ and the transport-collision RHS belong to $L^2([0, T_*]; L^2_\nu)$ and $L^2([0, T_*]; L^2_{\nu^{-1}})$ respectively, integrating the a.e. characteristic identity $\frac{\mathrm{d}}{\mathrm{d}t}\big(\frac{1}{2}|g_i(t, x_0 + tv, v)|^2\big)$ over $(x_0, v) \in \mathbb{T}^d \times \mathbb{R}^d$ by Fubini rigorously justifies the energy inequalities (4.20)–(4.23) without requiring any spatial derivatives of $(g_1, g_2)$.

- *(A priori finiteness of $\|h_R^{(k+1)}\|_{L^\infty([0,T_*]\times\mathbb{T}^d\times\mathbb{R}^d)}$)* Suppose inductively that $\|h_R^{(k)}\|_{L^\infty([0,T_*]\times\mathbb{T}^d\times\mathbb{R}^d)} \le M_\infty \delta^{-d/2} < \infty$. Setting $F_R^{(k+1)} := \mathcal{M}^{1/2} g_1^{(k+1)} + \mathcal{M}_*^{1/2} g_2^{(k+1)}$ and $h := h_R^{(k+1)} = \langle v \rangle^\ell \mathcal{M}_*^{-1/2} F_R^{(k+1)}$, the sum $F_R^{(k+1)}$ satisfies $(\partial_t + v\cdot\nabla_x + \frac{\nu_{\mathcal{M}}}{\delta}) h = \frac{1}{\delta} K_{*,\ell} h + \mathcal{L}_{\mathrm{pert},\ell} h + \widetilde{G}^{(k)}$, where $\mathcal{L}_{\mathrm{pert},\ell} h := \langle v \rangle^\ell \mathcal{M}_*^{-1/2}\mathcal{L}_{\mathrm{pert}}(\mathcal{M}_*^{1/2}\langle v \rangle^{-\ell} h)$ and $\widetilde{G}^{(k)} := \langle v \rangle^\ell S^{(k)}$. Integrating along characteristics $X(s) = x - (t-s)v$ on any short subinterval $[t_0, t_0 + \Delta t] \subseteq [0, T_*]$ of length $\Delta t = c \delta$ ($c > 0$ small, independent of $\delta$) gives
  $$
  h(t, x, v) = e^{-\frac{1}{\delta}\int_{t_0}^t \nu} h(t_0, x-(t-t_0)v, v) + \int_{t_0}^t e^{-\frac{1}{\delta}\int_s^t \nu}\!\left[\frac{1}{\delta} (K_{*,\ell} h) + \mathcal{L}_{\mathrm{pert},\ell} h + \widetilde{G}^{(k)}\right]\!(s, x-(t-s)v, v)\,\mathrm{d}s.
  \tag{4.24}
  $$
  By (4.8) and (4.15), the $\widetilde{G}^{(k)}$ integral lies in $L^\infty([t_0, t_0+\Delta t]\times\mathbb{T}^d\times\mathbb{R}^d)$ (bounded by $C\delta(1 + \delta^{m-1} M_\infty^2 \delta^{-d})$). For any $h \in L^\infty([t_0, t_0+\Delta t]\times\mathbb{T}^d\times\mathbb{R}^d)$, splitting velocities at a large radius $V > 0$ and applying Lemma 4.1 (4.12) gives
  $$
  \frac{1}{\delta}\int_{t_0}^t e^{-\frac{\nu_0(1+|v|)(t-s)}{\delta}} |(K_{*,\ell} h)(s, x-(t-s)v, v)|\,\mathrm{d}s \le \left(\frac{C_\ell}{\nu_0 (1 + V)^2} + \frac{C_\ell \Delta t}{\delta}\right)\|h\|_\infty = \left(\frac{C_\ell}{\nu_0(1+V)^2} + c C_\ell\right)\|h\|_\infty \le \frac{1}{4}\|h\|_\infty
  $$
  for $V$ sufficiently large and $c$ sufficiently small (independent of $\delta$), while Lemma 4.1 (4.15) bounds the $\mathcal{L}_{\mathrm{pert},\ell} h$ integral by $C \delta \|h\|_\infty \le \frac{1}{4}\|h\|_\infty$ for $\delta \le \delta_0$. Hence (4.24) is a strict contraction of norm $\le \frac{1}{2}$ on $L^\infty([t_0, t_0+\Delta t]\times\mathbb{T}^d\times\mathbb{R}^d)$. Stepping forward $\lceil T_* / (c\delta)\rceil$ times from $t_0 = 0$ produces a unique solution $\widetilde{h}^{(k+1)} \in L^\infty([0, T_*]\times\mathbb{T}^d\times\mathbb{R}^d)$. Since $\mathcal{M}_*^{1/2}\langle v \rangle^{-\ell}\widetilde{h}^{(k+1)}$ solves the identical linear mild equation in $L^2([0,T_*]\times\mathbb{T}^d\times\mathbb{R}^d)$ as $F_R^{(k+1)}$, $L^2$-uniqueness identifies $h_R^{(k+1)} = \widetilde{h}^{(k+1)} \in L^\infty([0, T_*]\times\mathbb{T}^d\times\mathbb{R}^d)$ a priori before any bootstrap absorption.

- *(Uniform-in-$\delta$ single-iteration Vidav/Guo $L^2 \to L^\infty$ estimate)* With $\sup_{t \in [0,T_*]} \|h_R^{(k+1)}(t)\|_\infty < \infty$ now established, write (4.24) on $[0, t]$ with $G_\delta := \mathcal{L}_{\mathrm{pert},\ell} h_R^{(k+1)} + \widetilde{G}^{(k)}$. By (4.8), (4.15), and $\int_0^t e^{-\frac{\nu_0(1+|v|)(t-s)}{\delta}}(1+|v|)\,\mathrm{d}s \le \frac{\delta}{\nu_0}$, the $G_\delta$ contribution is bounded by $C(\delta \sup \|h_R^{(k+1)}\|_\infty + \delta^m \sup \|h_R^{(k)}\|_\infty^2 + \delta)$. Split $k_{*,\ell} = k_{*,\ell}^{(c)} + k_{*,\ell}^{(r)}$ with $k_{*,\ell}^{(c)} := \mathbf{1}_{|v|\le N}\mathbf{1}_{|v'|\le 2N}\mathbf{1}_{|v-v'|\ge\eta}\, k_{*,\ell}$. By Lemma 4.1 (1), $\sup_v \int |k_{*,\ell}^{(r)}(v,v')|\,\mathrm{d}v' \le \varepsilon_1(N, \eta)$ can be made arbitrarily small, while $\sup_v \int |k_{*,\ell}(v,v')|\,\mathrm{d}v' \le C_0$ is independent of $(N, \eta)$. Thus the $K_{*,\ell}^{(r)}$ contribution to (4.24) is $\le \frac{1}{8}\sup \|h_R^{(k+1)}\|_\infty$.

For the compact bounded kernel $K_{*,\ell}^{(c)}$, substitute (4.24) **once** into $h_R^{(k+1)}(s, x - (t-s)v, v')$:
- The initial-data and $G_\delta$ pieces give $\le C \|h_R(0)\|_\infty + C(\delta \sup \|h_R^{(k+1)}\|_\infty + \delta^m \sup \|h_R^{(k)}\|_\infty^2 + \delta)$.
- The $K_{*,\ell}^{(c)} K_{*,\ell}^{(r)}$ piece gives $\le C_0 \nu_0^{-2} \varepsilon_1(N, \eta) \sup \|h_R^{(k+1)}\|_\infty \le \frac{1}{8}\sup \|h_R^{(k+1)}\|_\infty$.
- In the double compact integral
  $$
  \frac{1}{\delta^2}\int_0^t e^{-\frac{1}{\delta}\int_s^t \nu(v)} \int_0^s e^{-\frac{1}{\delta}\int_\tau^s \nu(v')} \int_{|v'| \le 2N}\int_{|v''| \le 2N} k_{*,\ell}^{(c)}(v,v') k_{*,\ell}^{(c)}(v',v'') h_R^{(k+1)}\big(\tau, x-(t-s)v-(s-\tau)v', v''\big)\,\mathrm{d}v''\,\mathrm{d}v'\,\mathrm{d}\tau\,\mathrm{d}s,
  $$
  split the $\tau$-integral at $s - \tau = \kappa \delta$:
  - On $s - \tau \le \kappa \delta$: bounded by $C_0^2 \nu_0^{-1} \kappa \sup \|h_R^{(k+1)}\|_\infty \le \frac{1}{8}\sup \|h_R^{(k+1)}\|_\infty$ for small $\kappa > 0$.
  - On $s - \tau > \kappa \delta$: since $|k_{*,\ell}^{(c)}| \le C(N, \eta)$, apply Cauchy–Schwarz in $(v', v'') \in B_{2N}(0)^2$ and change variables $v' \mapsto y := x - (t-s)v - (s-\tau)v' \pmod{\mathbb{Z}^d}$, which has Jacobian $(s-\tau)^d$ and covering multiplicity at most $(4 N (s-\tau) + 3)^d \le C(N, T_*)\max(1, (s-\tau)^d)$. Hence
    $$
    \left(\iint_{B_{2N}^2} |h_R^{(k+1)}(\tau, x-(t-s)v-(s-\tau)v', v'')|^2\,\mathrm{d}v''\,\mathrm{d}v'\right)^{1/2} \le C(N, T_*, \kappa) \delta^{-d/2} \big\|\mathbf{1}_{|v''|\le 2N} h_R^{(k+1)}(\tau)\big\|_{L^2_{x,v''}} \le C'(N, T_*, \kappa) \delta^{-d/2} \|\mathcal{M}_*^{-1/2} F_R^{(k+1)}(\tau)\|_{L^2_{x,v}}.
    $$
  Since $\frac{1}{\delta^2}\int_0^t \int_0^s e^{-\nu_0(t-s)/\delta} e^{-\nu_0(s-\tau)/\delta}\,\mathrm{d}\tau\,\mathrm{d}s \le \nu_0^{-2}$ and $\sup_{[0,T_*]}\|h_R^{(k+1)}\|_\infty < \infty$, absorbing $\frac{3}{8}\sup\|h_R^{(k+1)}\|_\infty + C\delta \sup\|h_R^{(k+1)}\|_\infty \le \frac{1}{2}\sup\|h_R^{(k+1)}\|_\infty$ into the LHS yields
  $$
  \sup_{t \in [0, T_*]} \|h_R^{(k+1)}(t)\|_\infty \le C \|h_R(0)\|_\infty + C \delta + C \delta^m \sup_{t \in [0, T_*]} \|h_R^{(k)}(t)\|_\infty^2 + C_4 \delta^{-d/2} \sup_{t \in [0, T_*]} \big(\|g_1^{(k+1)}(t)\|_{L^2} + \|g_2^{(k+1)}(t)\|_{L^2}\big).
  \tag{4.25}
  $$

**Step 3 (Contraction closure, positivity, additive mild equivalence, and Theorem 1.1 hypothesis check).**
Because $m = \lfloor d/2 \rfloor + 2$, we have
$$
m - 1 - \frac{d}{2} \ge \frac{1}{2}, \qquad m - \frac{d}{2} \ge \frac{3}{2}.
\tag{4.26}
$$
Hence on the closed ball $\{(g_1, g_2) : \sup \|g_1\|_{L^2} + \delta^{-1/2}\sup\|g_2\|_{L^2} \le M_2,\ \delta^{d/2}\sup\|h_R\|_\infty \le M_\infty\}$ (with $M_2 = 2\sqrt{C_3}$, $M_\infty = 4 C_4 M_2 + 1$):
- The $L^2$ nonlinear bootstrap condition holds: $\delta^{m-1} \|h_R^{(k)}\|_\infty \le M_\infty \delta^{m - 1 - d/2} \le M_\infty \delta^{1/2} \ll 1$, so (4.23) gives $\sup \|g_1^{(k+1)}\|_{L^2} + \delta^{-1/2}\sup\|g_2^{(k+1)}\|_{L^2} \le M_2$.
- The $L^\infty$ quadratic term in (4.25) satisfies $C \delta^m \|h_R^{(k)}\|_\infty^2 \le C M_\infty^2 \delta^{m - d} = (C M_\infty \delta^{m - d/2}) M_\infty \delta^{-d/2} \ll M_\infty \delta^{-d/2}$, so (4.25) gives $\delta^{d/2}\sup \|h_R^{(k+1)}\|_\infty \le M_\infty$.
- **Convergence of the nonlinear remainder iteration:** For $k \ge 1$, set $D^{(k)} = (D_1^{(k)}, D_2^{(k)}) := (g_1^{(k)} - g_1^{(k-1)}, g_2^{(k)} - g_2^{(k-1)})$, $F_D^{(k)} := \mathcal{M}^{1/2} D_1^{(k)} + \mathcal{M}_*^{1/2} D_2^{(k)}$, and $h_D^{(k)} := \langle v \rangle^\ell \mathcal{M}_*^{-1/2} F_D^{(k)}$. Then $D^{(k+1)}$ solves the linear system (4.17) with zero initial data ($D^{(k+1)}(0) = 0$) and quadratic difference source (using symmetry of $\mathcal{Q}$)
  $$
  \Delta S^{(k)} := \delta^{m-1}\mathcal{M}_*^{-1/2}\mathcal{Q}\big(F_R^{(k)} + F_R^{(k-1)},\, F_D^{(k)}\big).
  $$
  Weighting by $e^{-\Lambda t}$ with $\Lambda := C_*(R) + 1$ in the complete norm
  $$
  \|D\|_{\mathcal{X}_\delta}^2 := \sup_{t \in [0,T_*]} e^{-2\Lambda t}\!\left(\|D_1(t)\|_{L^2}^2 + \frac{1}{\delta}\|D_2(t)\|_{L^2}^2\right) + \int_0^{T_*} e^{-2\Lambda t}\!\left(\frac{c_1}{2\delta}\|(I-P_{\mathcal{M}})D_1\|_\nu^2 + \frac{\nu_0}{16\delta^2}\|D_2\|_\nu^2\right)\mathrm{d}t,
  $$
  the exact weighted characteristic energy inequality (4.22) applied to $D^{(k+1)}$ with Lemma 4.1 (4.14) (using $\|h_R^{(k)} + h_R^{(k-1)}\|_\infty \le 2 M_\infty \delta^{-d/2}$ and $\|\mathcal{M}_*^{-1/2} F_D^{(k)}\|_\nu \le C(\|D_1^{(k)}\|_{L^2} + \|(I-P_{\mathcal{M}})D_1^{(k)}\|_\nu + \|D_2^{(k)}\|_\nu)$) gives
  $$
  \|D^{(k+1)}\|_{\mathcal{X}_\delta}^2 \le C' M_\infty^2 \delta^{2(m - 1 - d/2)} \int_0^{T_*} e^{-2\Lambda t}\big(\|D_1^{(k)}\|_{L^2}^2 + \|(I-P_{\mathcal{M}})D_1^{(k)}\|_\nu^2 + \|D_2^{(k)}\|_\nu^2\big)\,\mathrm{d}t \le C_5^2 M_\infty^2 (T_* + 1) \delta^{2(m - 1 - d/2)} \|D^{(k)}\|_{\mathcal{X}_\delta}^2,
  $$
  hence $\|D^{(k+1)}\|_{\mathcal{X}_\delta} \le C_5' M_\infty \delta^{1/2} \|D^{(k)}\|_{\mathcal{X}_\delta}$ (since $m - 1 - d/2 \ge 1/2$). Simultaneously, applying the single-iteration Vidav/Guo $L^2 \to L^\infty$ estimate (4.25) to $h_D^{(k+1)}$ (which has $h_D^{(k+1)}(0) = 0$ and $\langle v \rangle^\ell |\Delta S^{(k)}| \le 2 C M_\infty \delta^{m - 1 - d/2}(1+|v|)\|h_D^{(k)}\|_\infty$ by Lemma 4.1 (4.15)) and multiplying by $\delta^{d/2}$ yields
  $$
  \delta^{d/2} \sup_{t \in [0, T_*]} \|h_D^{(k+1)}(t)\|_\infty \le \big(C_6 M_\infty \delta^{m - d/2}\big) \cdot \delta^{d/2}\sup_{t \in [0, T_*]} \|h_D^{(k)}(t)\|_\infty + C_4 e^{\Lambda T_*} \|D^{(k+1)}\|_{\mathcal{X}_\delta}.
  $$
  In the coupled Banach norm $\||D|\| := \|D\|_{\mathcal{X}_\delta} + \eta_* \delta^{d/2}\sup_{t \in [0, T_*]} \|h_D(t)\|_\infty$ with $\eta_* := (8 C_4 e^{\Lambda T_*})^{-1}$ (independent of $\delta$), combining the two inequalities gives
  $$
  \||D^{(k+1)}|\| \le \frac{9}{8}\|D^{(k+1)}\|_{\mathcal{X}_\delta} + \big(C_6 M_\infty \delta^{3/2}\big)\eta_*\delta^{d/2}\sup_{t\in[0,T_*]}\|h_D^{(k)}(t)\|_\infty \le \left(\frac{9}{8} C_5' M_\infty \delta^{1/2} + C_6 M_\infty \delta^{3/2}\right) \||D^{(k)}|\| \le \frac{1}{4} \||D^{(k)}|\|
  $$
  for all $\delta \le \delta_0$. Thus $\{(g_1^{(k)}, g_2^{(k)})\}$ is a Cauchy sequence converging strongly in $\mathcal{X}_\delta$ and uniformly in $L^\infty([0, T_*]\times\mathbb{T}^d\times\mathbb{R}^d; \langle v \rangle^\ell \mathcal{M}_*^{-1/2})$ to the unique mild solution $(g_1, g_2)$ of (4.17) obeying (4.18)–(4.19).

For $\beta_{\mathrm{Eul}} = (24 T_{\max})^{-1} = (12 T_{\mathrm{glob}})^{-1}$, we have $2\beta_{\mathrm{Eul}} = \frac{1}{6 T_{\mathrm{glob}}} < \frac{1}{4 T_{\mathrm{glob}}} < \frac{3}{8 T_{\mathrm{glob}}} < \frac{7}{16 T_{\max}}$, so $e^{2\beta_{\mathrm{Eul}}|v|^2} n_\delta(t)$ and $e^{2\beta_{\mathrm{Eul}}|v|^2} \nabla_x n_0^\delta$ are bounded uniformly in $\delta \in (0, \delta_0]$ on $[0, T_*] \times \mathbb{T}^d \times \mathbb{R}^d$ by a constant $A_{\mathrm{Eul}}$, giving uniform $L^\infty_x L^1_v(\langle v \rangle^3)$ control $M_3[n_\delta] \le C_{d,\beta_{\mathrm{Eul}}} A_{\mathrm{Eul}} < \infty$. Consequently, both $\mathcal{Q}_+(n_\delta, n_\delta)$ and $\mathcal{Q}_-(n_\delta, n_\delta) = \nu[n_\delta] n_\delta$ satisfy $|\mathcal{Q}_\pm(n_\delta, n_\delta)(t, x, v)| \le C_{d,\beta_{\mathrm{Eul}}} A_{\mathrm{Eul}}^2 \langle v \rangle e^{-2\beta_{\mathrm{Eul}}|v|^2}$ and are uniformly integrable along every characteristic, so the exponential integrating-factor Duhamel form is identically equivalent to the additive mild form $n_\delta(t, x, v) = n_0^\delta(x - tv, v) + \delta^{-1}\int_0^t \mathcal{Q}(n_\delta, n_\delta)(s, x - (t-s)v, v)\,\mathrm{d}s$ for a.e. $(x, v)$. Because $n_\delta$ solves (1.1) on $[0, T_*]$ with $\alpha = \delta^{-1}$, initial data $n_0^\delta > 0$, and finite $M_3[n_\delta] < \infty$, the exact same two weighted Grönwall arguments from Step 3 of Theorem 3.1 apply verbatim on $[0, t_{\mathrm{fin}}] = [0, T_*]$ with $\beta = \beta_{\mathrm{Eul}}$: Grönwall on $\mathcal{E}_-(t) = \iint_{\mathbb{T}^d\times\mathbb{R}^d}(|n_\delta(t)| - n_\delta(t))\langle v \rangle^2\,\mathrm{d}x\,\mathrm{d}v$ (using energy-conservation cancellation (3.15) and $\mathcal{E}_-(0) = 0$) proves $n_\delta(t) \ge 0$ a.e., and Grönwall on $\mathcal{W}(t) = \iint_{\mathbb{T}^d\times\mathbb{R}^d}|n_1(t) - n_2(t)|\langle v \rangle^2\,\mathrm{d}x\,\mathrm{d}v$ proves uniqueness of $n_\delta$ in the Gaussian-bounded class. Integrating the additive mild form over $\mathbb{T}^d \times \mathbb{R}^d$ gives mass conservation $\int n_\delta(t) = \int n_0^\delta = 1$, verifying every hypothesis of Theorem 1.1 ([Hua26, Eq. (1.3)–(1.4)]). $\square$

---

## 5. Particle-to-Fluid Coupling and Untruncated Empirical Convergence in Probability

We now couple Theorem 1.1 ([Hua26, Thm. 1.1]) with Theorems 3.1 and 4.2 to complete the proofs of Main Theorems 1 and 2.

### 5.1 Exact Grand-Canonical Second-Moment Bound, Energy-Tail Control, and $N/a_\varepsilon$ Concentration

**Lemma 5.1 (Grand-canonical variance, initial hard-core monotonicity, and $N/a_\varepsilon$ concentration).** *Under the hypotheses of Theorem 1.1, let $\theta_d := \frac{1}{400 d}$ and $\Pi_\varepsilon(t)[\phi] := a_\varepsilon^{-1} \sum_{j=1}^N \phi(x_j(t), v_j(t))$. Then:*
1. *(Pointwise initial monotonicity) For every $\varepsilon, \alpha > 0$ and almost every $z \in \mathbb{T}^d \times \mathbb{R}^d$, $0 \le f_1(0, z) \le n_0(z)$.*
2. *(Exact variance bound for bounded tests) For every bounded measurable $\phi : \mathbb{T}^d \times \mathbb{R}^d \to \mathbb{R}$ and every $t \in [0, t_{\mathrm{fin}}]$,*
   $$
   \mathbb{E}\Big[\big(\Pi_\varepsilon(t)[\phi] - \langle n(t), \phi \rangle\big)^2\Big] \le C_d \|\phi\|_\infty^2 \Big( \varepsilon^{\theta_d} + \alpha^{-1} \varepsilon^{d-1} + A^2 \varepsilon^d \Big) \le C_d' \|\phi\|_\infty^2 \varepsilon^{\theta_d},
   \tag{5.1}
   $$
   *where $\langle n(t), \phi \rangle := \int_{\mathbb{T}^d \times \mathbb{R}^d} n(t, z)\phi(z)\,\mathrm{d}z$.*
3. *(Particle-number concentration) Taking $\phi \equiv 1$ at $t = 0$ yields $\mathbb{E}\big[(N/a_\varepsilon - 1)^2\big] \le C_d' \varepsilon^{\theta_d}$, and hence*
   $$
   \mathbb{P}\!\left( \left| \frac{N}{a_\varepsilon} - 1 \right| > \varepsilon^{\theta_d / 4} \right) \le C_d' \varepsilon^{\theta_d / 2}.
   \tag{5.2}
   $$
4. *(Untruncated high-velocity tails via exact energy conservation) For every $R > 0$ and $t \in [0, t_{\mathrm{fin}}]$,*
   $$
   \mathbb{E}\!\left[ a_\varepsilon^{-1} \sum_{j=1}^N |v_j(t)|\, \mathbf{1}_{|v_j(t)| > R} \right] \le \frac{1}{R} \int_{\mathbb{T}^d \times \mathbb{R}^d} |v|^2 n_0(z)\,\mathrm{d}z,
   \tag{5.3}
   $$
   $$
   \mathbb{E}\!\left[ a_\varepsilon^{-1} \sum_{j=1}^N |v_j(t)|^2\, \mathbf{1}_{|v_j(t)| > R} \right] \le R^2 \varepsilon^{\theta_d} + \int_{|v| > R} |v|^2 n(t, z)\,\mathrm{d}z \le R^2 \varepsilon^{\theta_d} + C_{d,\beta} A e^{-\beta R^2}.
   \tag{5.4}
   $$

*Proof.* (1) Since $\mathbf{1}_{\overline{\mathcal{D}}_{n+1}}(z, z_1, \dots, z_n) \le \mathbf{1}_{\overline{\mathcal{D}}_n}(z_1, \dots, z_n)$ pointwise,
$$
f_1(0, z) = a_\varepsilon^{-1} \sum_{n=0}^\infty \frac{1}{n!} \mathcal{Z}_\varepsilon^{-1} a_\varepsilon^{n+1} n_0(z) \int_{\overline{\mathcal{D}}_{n+1}} \prod_{j=1}^n n_0(z_j)\,\mathrm{d}z_1\cdots\mathrm{d}z_n \le n_0(z) \cdot \mathcal{Z}_\varepsilon^{-1} \sum_{n=0}^\infty \frac{a_\varepsilon^n}{n!} \int_{\overline{\mathcal{D}}_n} \prod_{j=1}^n n_0(z_j)\,\mathrm{d}z_1\cdots\mathrm{d}z_n = n_0(z).
$$

(2) By definition of $f_1, f_2$, $\mathbb{E}[\Pi_\varepsilon(t)[\phi]] = \int \phi f_1(t)$ and $\mathbb{E}[\Pi_\varepsilon(t)[\phi]^2] = a_\varepsilon^{-1} \int \phi^2 f_1(t) + \iint \phi(z_1)\phi(z_2) f_2(t, z_1, z_2)\,\mathrm{d}z_1\,\mathrm{d}z_2$. Setting $\lambda := \langle n(t), \phi \rangle$ and expanding $\mathbb{E}[(\Pi_\varepsilon(t)[\phi] - \lambda)^2]$ gives the exact identity
$$
\begin{aligned}
\mathbb{E}\big[(\Pi_\varepsilon(t)[\phi] - \lambda)^2\big]
&= a_\varepsilon^{-1} \int \phi^2 f_1(t) - 2\lambda \int \phi\big(f_1(t) - n(t)\big) \\
&\quad + \iint \phi(z_1)\phi(z_2)\Big(f_2(t, z_1, z_2) - n(t, z_1)n(t, z_2)\mathbf{1}_{\mathcal{D}_2^\circ}(z_1, z_2)\Big)\,\mathrm{d}z_1\,\mathrm{d}z_2 \\
&\quad - \iint_{d_{\mathbb{T}^d}(x_1, x_2) \le \varepsilon} \phi(z_1)\phi(z_2) n(t, z_1) n(t, z_2)\,\mathrm{d}z_1\,\mathrm{d}z_2.
\end{aligned}
$$
Applying Theorem 1.1 (1.5) for $s = 1, 2$ (noting $|\lambda| \le \|\phi\|_\infty$, $\|f_1(t)\|_{L^1} \le 1 + \varepsilon^{\theta_d}$, and the overlap integral is $\le \|\phi\|_\infty^2 |\mathbb{B}^d| \varepsilon^d \|n(t)\|_{L^\infty_x L^1_v}^2 \le C_d A^2 \|\phi\|_\infty^2 \varepsilon^d$) yields (5.1) since $\alpha \ge 1$ and $d - 1 \ge 3 > \theta_d$.

(3) Immediate from (5.1) with $\phi \equiv 1$ at $t = 0$ and Chebyshev's inequality.

(4) Because elastic hard-sphere dynamics conserves total kinetic energy identically, $\sum_{j=1}^N |v_j(t)|^2 = \sum_{j=1}^N |v_j(0)|^2$. Hence $|v_j(t)|\mathbf{1}_{|v_j(t)| > R} \le R^{-1} |v_j(t)|^2$, so taking expectation and using (1) yields
$$
\mathbb{E}\!\left[a_\varepsilon^{-1}\sum_{j=1}^N |v_j(t)|\mathbf{1}_{|v_j(t)| > R}\right] \le \frac{1}{R}\mathbb{E}\!\left[a_\varepsilon^{-1}\sum_{j=1}^N |v_j(0)|^2\right] = \frac{1}{R}\int |v|^2 f_1(0, z)\,\mathrm{d}z \le \frac{1}{R}\int |v|^2 n_0(z)\,\mathrm{d}z,
$$
proving (5.3). Similarly, for (5.4), energy conservation of both the microscopic system and the Boltzmann solution $n(t)$ (note $\int |v|^2 n(t) = \int |v|^2 n_0$ since $n$ decays as $e^{-2\beta|v|^2}$) together with $f_1(0) \le n_0$ gives
$$
\begin{aligned}
0 \le \mathbb{E}\!\left[a_\varepsilon^{-1}\sum_{j=1}^N |v_j(t)|^2 \mathbf{1}_{|v_j(t)| > R}\right]
&= \int |v|^2 f_1(0, z)\,\mathrm{d}z - \int_{|v| \le R} |v|^2 f_1(t, z)\,\mathrm{d}z \\
&\le \int |v|^2 n(t, z)\,\mathrm{d}z - \int_{|v| \le R} |v|^2 f_1(t, z)\,\mathrm{d}z \\
&= \int_{|v| > R} |v|^2 n(t, z)\,\mathrm{d}z + \int_{|v| \le R} |v|^2 \big(n(t, z) - f_1(t, z)\big)\,\mathrm{d}z \\
&\le C_{d,\beta} A e^{-\beta R^2} + R^2 \|f_1(t) - n(t)\|_{L^1} \le C_{d,\beta} A e^{-\beta R^2} + R^2 \varepsilon^{\theta_d},
\end{aligned}
$$
proving (5.4). $\square$

### 5.2 Proof of Main Theorem 1 (Incompressible NSF)

Apply Theorem 3.1 to obtain the nonnegative mass-1 mild solution $n_\delta$ on $[0, \tau_*/\delta]$ with $\alpha = \delta^{-1}$ and uniform bound (1.4) for $\beta = 1/10$ and $A = A_{\mathrm{NSF}}$. Under the joint scaling (1.8), we have $t_{\mathrm{fin}} = \delta^{-1} \tau_*$, so
$$
\max(1, \delta^{-1}) \max(1, A_{\mathrm{NSF}}) \le c_0 \sqrt{\log|\log\varepsilon|}, \qquad
\max(1, \delta^{-1}) \max(1, A_{\mathrm{NSF}}) \max(1, \delta^{-1} \tau_*) \le c_0 \log|\log\varepsilon|,
$$
verifying (1.3) in Theorem 1.1! Hence (1.5) holds uniformly for $t \in [0, \tau_*/\delta]$ and $s = 1, 2$.

1. **One-particle correlation bound:** By the triangle inequality, (1.5) ($s = 1$), and (3.13) integrated in $(x, v)$,
   $$
   \big\| f_1(\tau/\delta) - M(v)[1 + \delta(\tfrac{2+d-|v|^2}{2}\rho(\tau,x) + v\cdot u(\tau,x))] \big\|_{L^1_{x,v}} \le \varepsilon^{\theta_d} + C(\tau_*) \delta^2.
   $$
2. **Empirical convergence in probability:** Fix $\tau \in [0, \tau_*]$ and $\psi \in C^\infty(\mathbb{T}^d)$.
   - For density $\rho_{\mathrm{em}}^{\mathrm{gc}}[\psi](\tau)$: apply (5.1) with $\phi(x,v) = \psi(x)$ (bounded!) and divide by $\delta$:
     $$
     \mathbb{E}\!\left[\left|\rho_{\mathrm{em}}^{\mathrm{gc}}[\psi](\tau) - \frac{1}{\delta}\left(\langle n_\delta(\tau/\delta), \psi \rangle - \int_{\mathbb{T}^d}\psi\right)\right|^2\right] \le C_d' \|\psi\|_\infty^2 \delta^{-2} \varepsilon^{\theta_d}.
     $$
     By (3.13), $\frac{1}{\delta}(\langle n_\delta(\tau/\delta), \psi \rangle - \int\psi) = \int \psi \rho(\tau, x)\,\mathrm{d}x + O(\delta)$. Under (1.8), $\delta^{-2}\varepsilon^{\theta_d} \lesssim (\log|\log\varepsilon|)\varepsilon^{1/(400d)} \to 0$, proving $\rho_{\mathrm{em}}^{\mathrm{gc}}[\psi](\tau) \xrightarrow{\mathbb{P}} \int \psi \rho(\tau, x)\,\mathrm{d}x$.
   - For velocity $u_{\mathrm{em}}^{\mathrm{gc}}[\psi](\tau)$: choose velocity cutoff $R_\varepsilon := \varepsilon^{-\theta_d / 4} = \varepsilon^{-1/(1600d)}$ and split $\psi(x) v = \phi_<(x,v) + \phi_>(x,v)$ on $\{|v| \le R_\varepsilon\}$ and $\{|v| > R_\varepsilon\}$.
     - On $\{|v| \le R_\varepsilon\}$: $\|\phi_<\|_\infty \le \|\psi\|_\infty R_\varepsilon$, so (5.1) divided by $\delta^2$ yields
       $$
       \mathbb{E}\!\left[\left|\delta^{-1}\big(\Pi_\varepsilon(\tau/\delta)[\phi_<] - \langle n_\delta(\tau/\delta), \phi_< \rangle\big)\right|^2\right] \le C_d' \|\psi\|_\infty^2 \delta^{-2} R_\varepsilon^2 \varepsilon^{\theta_d} = C_d' \|\psi\|_\infty^2 \delta^{-2} \varepsilon^{\theta_d / 2} \to 0.
       $$
     - On $\{|v| > R_\varepsilon\}$: by Lemma 5.1 (5.3),
       $$
       \mathbb{E}\!\left[\delta^{-1}\left|a_\varepsilon^{-1}\sum_{j=1}^N \phi_>(x_j(\tau/\delta), v_j(\tau/\delta))\right|\right] \le C \|\psi\|_\infty \delta^{-1} R_\varepsilon^{-1} = C \|\psi\|_\infty \delta^{-1} \varepsilon^{\theta_d / 4} \to 0,
       $$
       and $|\delta^{-1}\langle n_\delta(\tau/\delta), \phi_> \rangle| \le C \|\psi\|_\infty \delta^{-1} e^{-\frac{1}{10} R_\varepsilon^2} \to 0$.
     - Finally, $\delta^{-1} \langle n_\delta(\tau/\delta), \psi v \rangle = \int \psi u(\tau, x)\,\mathrm{d}x + O(\delta)$ by (3.13). Combining these via Markov and Chebyshev proves $u_{\mathrm{em}}^{\mathrm{gc}}[\psi](\tau) \xrightarrow{\mathbb{P}} \int \psi u(\tau, x)\,\mathrm{d}x$.
   - For the self-normalized observables ($\frac{1}{N}\mathbf{1}_{N\ge 1}$): on the event $E_\varepsilon := \{|N/a_\varepsilon - 1| \le \varepsilon^{\theta_d/4}\}$ (whose complement has probability $\le C_d' \varepsilon^{\theta_d/2} \to 0$ by (5.2)), we have $N \ge 1$ and $\delta^{-1}|a_\varepsilon/N - 1| \le 2\delta^{-1}\varepsilon^{\theta_d/4} \to 0$. Writing
     $$
     \rho_{\mathrm{em}}[\psi] = \frac{a_\varepsilon}{N} \rho_{\mathrm{em}}^{\mathrm{gc}}[\psi] + \frac{1}{\delta}\!\left(\frac{a_\varepsilon}{N} - 1\right)\int_{\mathbb{T}^d}\psi, \qquad
     u_{\mathrm{em}}[\psi] = \frac{a_\varepsilon}{N} u_{\mathrm{em}}^{\mathrm{gc}}[\psi],
     $$
     immediately transfers convergence in probability to $(\rho_{\mathrm{em}}[\psi], u_{\mathrm{em}}[\psi])$. $\square$

### 5.3 Proof of Main Theorem 2 (Compressible Euler)

Apply Theorem 4.2 to obtain the nonnegative mass-1 mild solution $n_\delta$ on $[0, T_*]$ with $\alpha = \delta^{-1}$ and uniform bound (1.4) for $\beta_{\mathrm{Eul}} = (24 T_{\max})^{-1}$ and $A = A_{\mathrm{Eul}}$. Under the joint scaling (1.12), $t_{\mathrm{fin}} = T_*$ satisfies both inequalities in (1.3), so Theorem 1.1 yields (1.5) uniformly for $t \in [0, T_*]$ and $s = 1, 2$.

1. **One-particle correlation bound:** By (1.5) ($s = 1$), (4.6), and (4.19), $\|f_1(t) - \mathcal{M}(t)\|_{L^1_{x,v}} \le \varepsilon^{\theta_d} + C \delta$.
2. **Empirical convergence in probability:** Fix $t \in [0, T_*]$ and $\psi \in C^\infty(\mathbb{T}^d)$. Note that the moments of $\mathcal{M}(t,x,v)$ are $\int \mathcal{M}\,\mathrm{d}v = \rho$, $\int v\mathcal{M}\,\mathrm{d}v = \rho u$, and $\int \frac{|v|^2}{2}\mathcal{M}\,\mathrm{d}v = \frac{1}{2}\rho(|u|^2 + d T) = E$, while $\|n_\delta(t) - \mathcal{M}(t)\|_{L^1_{x,v}(\langle v \rangle^2)} \le C \delta$ by (4.6) and (4.19).
   - **Density $\rho_{\mathrm{em}}^{\mathrm{gc}}[\psi](t)$:** Immediate from (5.1) with $\phi = \psi$: $L^2$ error $\le C_d' \|\psi\|_\infty^2 \varepsilon^{\theta_d} \to 0$.
   - **Momentum $J_{\mathrm{em}}^{\mathrm{gc}}[\psi](t)$:** With $R_\varepsilon = \varepsilon^{-\theta_d / 4}$, (5.1) gives $L^2$ error $\le C_d' \|\psi\|_\infty^2 \varepsilon^{\theta_d / 2} \to 0$ on $\{|v| \le R_\varepsilon\}$, while (5.3) gives $L^1$ tail error $\le C \|\psi\|_\infty \varepsilon^{\theta_d / 4} \to 0$ on $\{|v| > R_\varepsilon\}$.
   - **Total energy $E_{\mathrm{em}}^{\mathrm{gc}}[\psi](t)$:** Choose cutoff $\widetilde{R}_\varepsilon := \varepsilon^{-\theta_d / 6} = \varepsilon^{-1/(2400 d)}$ and split $\frac{1}{2}\psi(x)|v|^2 = \phi_< + \phi_>$ at $|v| = \widetilde{R}_\varepsilon$.
     - On $\{|v| \le \widetilde{R}_\varepsilon\}$: $\|\phi_<\|_\infty \le \frac{1}{2}\|\psi\|_\infty \widetilde{R}_\varepsilon^2$, so (5.1) gives
       $$
       \mathbb{E}\!\left[\big|\Pi_\varepsilon(t)[\phi_<] - \langle n_\delta(t), \phi_< \rangle\big|^2\right] \le C_d' \|\psi\|_\infty^2 \widetilde{R}_\varepsilon^4 \varepsilon^{\theta_d} = C_d' \|\psi\|_\infty^2 \varepsilon^{\theta_d / 3} \to 0.
       $$
     - On $\{|v| > \widetilde{R}_\varepsilon\}$: by Lemma 5.1 (5.4),
       $$
       \mathbb{E}\!\left[\left|a_\varepsilon^{-1}\sum_{j=1}^N \phi_>(x_j(t), v_j(t))\right|\right] \le \frac{1}{2}\|\psi\|_\infty \Big( \widetilde{R}_\varepsilon^2 \varepsilon^{\theta_d} + C_{d,\beta_{\mathrm{Eul}}} A_{\mathrm{Eul}} e^{-\beta_{\mathrm{Eul}} \widetilde{R}_\varepsilon^2} \Big) \le C \|\psi\|_\infty \varepsilon^{2\theta_d / 3} \to 0,
       $$
       and $|\langle n_\delta(t), \phi_> \rangle| \le C \|\psi\|_\infty e^{-\beta_{\mathrm{Eul}} \widetilde{R}_\varepsilon^2} \to 0$.
   - Transfer to the self-normalized observables $(\rho_{\mathrm{em}}[\psi], J_{\mathrm{em}}[\psi], E_{\mathrm{em}}[\psi])$ follows directly from $a_\varepsilon / N \xrightarrow{\mathbb{P}} 1$ via (5.2). $\square$

---

## 6. Independent Verification and References

An independent zero-dependency Python 3 verifier (`verify.py`) executed in an isolated environment (`python3 -u -B -I -W error`) confirms all eight algebraic, analytical, and quantitative pillars across $d \in \{4, 5, 6, 7, 8, 10\}$:
1. $d$-dimensional sphere/ball identities, angular factor $c_d = |\mathbb{B}^{d-1}|$, and two-sided linear collision frequency bounds for $\nu_d(v)$ verified against 2D quadrature.
2. Exact two-gain-kernel decomposition $K = K_{2,a} + K_{2,b} - K_1$ derived from (1.2), reproducing the doubled-gain counterexample $(2 K_{2,a} - K_1) h(0) = -\frac{d-3}{d+1} K_1 h(0) \ne 0$ for $d \ge 4$, confirming exact energy conservation $(K_{2,a} + K_{2,b} - K_1) h(0) = 0$ analytically and $L h(e_1) = 0$ by quadrature in $d = 4, 5$, and verifying the rearrangement bound $I_d(v_\perp; a_\gamma) \le I_d(0; a_\gamma)$.
3. Exact rational (`fractions.Fraction`) verification of $\mathrm{Ker}\, L$ orthonormality, Burnett orthogonality $A_{ij}, B_i \perp \mathrm{Ker}\, L$, Boussinesq pressure cancellation, viscosity normalization $(d-1)(d+2)$, thermal diffusivity factor $\frac{2}{d+2}$, and Euler local-Maxwellian moments.
4. Grad–Carleman kernel singularities ($d-2$ and $1$), Riesz-Young iteration count $m_d = \lfloor d/4 \rfloor + 1$, $L^{-1}$ exponential weight $0 \le \gamma < 1/4$, and Caflisch-splitting exponential margins up to temperature ratio $T_{\max}/T_{\min} = 100$.
5. Exact symmetry and positive-definiteness of the $(d+2) \times (d+2)$ linearized compressible Euler Friedrichs symmetrizer $S A_k = (S A_k)^T$ for every coordinate direction $k = 1, \dots, d$.
6. Exact $\delta^{-2}$ nonlinear scaling in (3.2), recomputed remainder equation (3.11) with $\frac{2}{\delta}\Gamma(\widetilde{g}_\delta, R) + \Gamma(R, R) + \mathcal{R}_3$, Proposition 2.5 weight-ladder closure, and coupled contraction exponents for Theorems 3.1 and 4.2.
7. Explicit joint-scaling inequalities (1.8) and (1.12) against Hua's Theorem 1.1 conditions (1.3) and empirical variance/tail exponents ($\theta_d/2$, $\theta_d/4$, $\theta_d/3$, $2\theta_d/3 > 0$).
8. Hard-sphere $L^1_{x,v}(\langle v \rangle^2)$ uniqueness and $(|n| - n)\langle v \rangle^2$ nonnegativity Grönwall estimates (Theorem 3.1 Step 3 and Theorem 4.2 Step 3): exact energy-conservation cancellation $\langle v' \rangle^2 + \langle v_1' \rangle^2 - \langle v \rangle^2 = \langle v_1 \rangle^2$, polynomial inequalities $(|v| + |v_1|)\langle v_1 \rangle^2 \le \langle v \rangle^2 \langle v_1 \rangle^3$ and $(|v| + |v_1|)\langle v \rangle^2 \le \langle v \rangle^3 \langle v_1 \rangle^2$ (via exact sum-of-squares), and quantitative contrast against the $O(|v|^2)$ non-closure of the $\langle v \rangle$ weight.

### Primary Sources Cited
- **[Hua26]** Z. Hua, *A Periodic Long-Time Boltzmann–Grad Limit in Every Fixed Dimension $d \ge 4$*, arXiv:2609.29566 (2026), Theorem 1.1 and Section 4. https://arxiv.org/abs/2609.29566
- **[DHM25]** Y. Deng, Z. Hani, and X. Ma, *Hilbert's sixth problem: derivation of fluid equations via Boltzmann's kinetic theory*, arXiv:2503.01800 (2025), Theorems 1–3 and Section 1.2. https://arxiv.org/abs/2503.01800
- **[DHM24]** Y. Deng, Z. Hani, and X. Ma, *Long time derivation of the Boltzmann equation from hard sphere dynamics*, arXiv:2408.07818 (2024). https://arxiv.org/abs/2408.07818
- **[Caf80]** R. E. Caflisch, *The fluid dynamic limit of the nonlinear Boltzmann equation*, Comm. Pure Appl. Math. 33 (1980), 651–666.
- **[Guo06]** Y. Guo, *Boltzmann diffusive limit beyond the Navier–Stokes approximation*, Comm. Pure Appl. Math. 59 (2006), 626–687.
- **[GJJ09]** Y. Guo, J. Jang, and N. Jiang, *Local Hilbert expansion for the Boltzmann equation*, Kinet. Relat. Models 2 (2009), 205–214.
- **[GT20]** I. Gallagher and I. Tristani, *On the convergence of smooth solutions from Boltzmann to Navier–Stokes*, Ann. Henri Lebesgue 3 (2020), 561–614 (arXiv:1903.02214). https://arxiv.org/abs/1903.02214
- **[JLT21]** N. Jiang, Y.-L. Luo, and S. Tang, *Compressible Euler limit from Boltzmann equation with complete diffusive boundary condition in half-space*, arXiv:2104.11964 (2021). https://arxiv.org/abs/2104.11964
- **[JLT22]** N. Jiang, Y.-L. Luo, and S. Tang, *Grad–Caflisch pointwise decay estimates revisited*, arXiv:2206.02677 (2022). https://arxiv.org/abs/2206.02677
