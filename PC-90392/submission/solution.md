# Breaking the $\nu^{1/6}$ Linear Barrier for PC-90392: Sharp Time-Weighted Density Mixing, Exact Quasilinear Remainder Energy, and a $\nu^{1/8+\epsilon}$ Nonlinear Stability Radius

## 1. Problem Setup, Context, and Main Results

Let $\mathbb{T} = \mathbb{R}/(2\pi\mathbb{Z})$ with normalized Haar measure $\frac{d\theta}{2\pi}$, and $\mathbb{T}^2 = (\mathbb{R}/(2\pi\mathbb{Z}))^2$ with normalized Haar measure $\frac{dx}{(2\pi)^2}$. Put $e(\theta) = (\cos\theta,\sin\theta)$ and $PF(t,x) = \int_{\mathbb{T}} F(t,x,\theta)\,\frac{d\theta}{2\pi}$. We consider the active Brownian particle (ABP) equation with density-dependent speed and rotational diffusion $\nu > 0$ (no spatial diffusion):
$$
\partial_t F + \nabla_x\cdot\big(e(\theta)(1 - PF)F\big) = \nu\,\partial_\theta^2 F, \qquad (t,x,\theta) \in [0,\infty) \times \mathbb{T}^2 \times \mathbb{T}.
\tag{1.1}
$$
Write $F = \frac{1}{3} + g$, $r = Pg$, and $a = 1 - PF = \frac{2}{3} - r$. Since $(1 - PF)F = \frac{2}{9} + \frac{2}{3}g - \frac{1}{3}r - gr$, the perturbation $g$ satisfies
$$
\partial_t g + e(\theta)\cdot\nabla_x\left(\frac{2}{3}g - \frac{1}{3}r\right) - \nu\,\partial_\theta^2 g = e(\theta)\cdot\nabla_x(gr),
\tag{1.2}
$$
for smooth real initial data $g_0$ satisfying the zero-spatial-mean constraint
$$
\int_{\mathbb{T}^2} g_0(x,\theta)\,\frac{dx}{(2\pi)^2} = 0 \qquad \text{for every }\theta \in \mathbb{T},
\tag{1.3}
$$
with $\delta := \|g_0\|_{H^8(\mathbb{T}^2\times\mathbb{T})}$. Throughout, integer Sobolev norms $\|h\|_{H^m}$ denote the square root of the sum of squared $L^2$ norms of all derivatives up to order $m$; for spatial-only Sobolev norms we set
$$
X_j(t) := \|g(t)\|_{H^j_x L^2_\theta}, \qquad Y_j(t) := \|r(t)\|_{H^j_x}, \qquad A_j(t) := \|\partial_\theta g(t)\|_{H^j_x L^2_\theta}.
$$
Spatial Fourier coefficients are written $g_k(t,\theta) = \int_{\mathbb{T}^2} g(t,x,\theta) e^{-ik\cdot x}\,\frac{dx}{(2\pi)^2}$ ($k \in \mathbb{Z}^2$), so (1.3) means $g_0(t,\theta) \equiv 0$ for all $t \ge 0$ (as integrating (1.2) in $x$ gives $\partial_t \bar{g} = \nu \partial_\theta^2 \bar{g}$ with $\bar{g}(0)=0$). Let $L_k(t)$ denote the linear semigroup on $L^2(\mathbb{T})$ solving
$$
\partial_t v_k + i(k\cdot e(\theta))\left(\frac{2}{3}v_k - \frac{1}{3}Pv_k\right) - \nu\,\partial_\theta^2 v_k = 0 \qquad (k \in \mathbb{Z}^2\setminus\{0\}),
\tag{1.4}
$$
and let $g_{\mathrm{lin}}(t,x,\theta) = \sum_{k\ne 0} (L_k(t) g_{0,k})(\theta) e^{ik\cdot x}$ and $r_{\mathrm{lin}} = P g_{\mathrm{lin}}$ denote the exact linear evolution of $g_0$. Define the nonlinear remainder
$$
\tilde{g} := g - g_{\mathrm{lin}}, \qquad \tilde{r} := P\tilde{g} = r - r_{\mathrm{lin}}, \qquad F_{\mathrm{lin}} := \frac{1}{3} + g_{\mathrm{lin}}.
\tag{1.5}
$$

### Relation to Earlier Work and Honest Scope

- The problem proposal by X. Zhang and Z. Cui (`OpenRSI-Foundation/physics-commons#3398`, pinned `proof.md`) proves global smooth stability and $\|g(t)\|_{H^6_x L^2_\theta} \le C e^{-c\sqrt{\nu}\,t}\delta$ in full 2D for $\delta \le c_0 \nu^{1/4}$, building on the linear enhanced-dissipation and Landau-damping framework of Coti Zelati, Ertzbischoff, and Gérard-Varet (`arXiv:2512.17649v1`) and Coti Zelati, Dietert, and Gérard-Varet (`arXiv:2404.01906v3`).
- The concurrent submission by H.-M. Yu and Q. Qian (`OpenRSI-Foundation/physics-commons#3572`) improves the full-2D stability radius to $\delta \le \epsilon \nu^{1/6}$ (with $H^7_x L^2_\theta$ exponential decay), and in its Section 7 proves that the *generic* unweighted linear $L^1_t$ density map $v \mapsto P L_k(t)(i(k\cdot e)v)$ on inputs with $\|v\|_{L^2},\|v\|_{L^4} \lesssim 1$ and $\|v\|_{H^1_\theta} \lesssim \nu^{-1/3}$ has sharp operator norm of order $\nu^{-1/6}$ (already achieved on 1D plane waves $|k|=1$). That linear lower bound explains why treating $g(s)$ as an unstructured $H^1_\theta$-growing source in the Duhamel integral cannot cross $\nu^{1/6}$.

In this paper we **break the $\nu^{1/6}$ barrier** by splitting $g = g_{\mathrm{lin}} + \tilde{g}$ and exploiting two structural mechanisms that are invisible to the unstructured linear bound of `#3572`:
1. **In full 2D ($\mathbb{T}^2 \times \mathbb{T}$)**: we prove a sharp time-weighted $L^2_t$ linear density-mixing estimate and a zero-derivative-loss Plancherel convolution bound (Theorem 1), and we derive an **exact quasilinear remainder energy** for $\tilde{g} = g - g_{\mathrm{lin}}$ that closes with **zero $\nu$-loss** in $H^7_x L^2_\theta$ (Theorem 2), showing that the unstructured remainder $\tilde{g}$ has quadratic amplitude $O(R^2)$ rather than $O(R)$ and therefore only forces $R^2 \nu^{-1/4-\epsilon} \ll 1 \iff R \ll \nu^{1/8+\epsilon}$.
2. **For all unidirectional (rank-one) smooth perturbations on $\mathbb{T}^2 \times \mathbb{T}$** — i.e., data $g_0(x,\theta) = \tilde{g}_0(n\cdot x,\theta)$ for any primitive $n \in \mathbb{Z}^2\setminus\{0\}$, a flow-invariant subspace that contains the 1D wavepackets achieving the sharp $\nu^{-1/6}$ lower bound in `#3572` Section 7 — we prove a coherent bilinear operator bound for the $g_{\mathrm{lin}}\cdot r$ interaction (Theorem 3, losing at most $\nu^{-1/20 - 2\epsilon}$) and close the full nonlinear bootstrap down to **$\delta \le c_\epsilon \nu^{\frac{1}{8}+\epsilon}$** for any $\epsilon \in (0, \frac{1}{40})$ (Theorem 4).

**What remains open:** Extending Theorem 3 (the coherent bilinear operator $\mathcal{K}_{k,l}^{(\nu)}$) to non-collinear 2D wavevectors $k \nparallel l$ at $\nu > 0$ (which is supported by our inviscid Hörmander analysis and numerical SVD diagnostics in Section 7, but not proved here with Brownian paths) would immediately upgrade Theorem 4 to general 2D data on $\mathbb{T}^2 \times \mathbb{T}$ via Theorems 1–2. Determining whether a fixed $\nu$-independent stability radius $\epsilon > 0$ exists (or fails) remains open.

---

### Statements of Theorems 1–4

**Theorem 1 (Full 2D Sharp Time-Weighted $L^2_t$ Linear Density Mixing & Zero-Loss Plancherel Convolution).**
*Fix any $\alpha \in (\frac{1}{2}, \frac{3}{4})$ and $\gamma \in (\max(\alpha, 2\alpha - \frac{1}{2}), 1)$ (in particular, $\alpha = \frac{1}{2} + \epsilon$ and $\gamma = \frac{1}{2} + 3\epsilon$ for any $\epsilon \in (0, \frac{1}{40})$). There exist absolute constants $\nu_0, c_0 > 0$ and a constant $C_{\alpha,\gamma} > 0$ such that for all $0 < \nu \le \nu_0$, all $k \in \mathbb{Z}^2\setminus\{0\}$, and all $v \in H^\gamma(\mathbb{T})$, setting $\lambda_k := c_0\sqrt{\nu|k|}$ and $\lambda := c_0\sqrt{\nu}$:*
1. *(Weighted $L^2_t$ mixing)*
$$
\left(\int_0^\infty (1 + |k|t)^{2\alpha} e^{2\lambda_k t} |P L_k(t) v|^2\,|k|\,dt\right)^{1/2} \le C_{\alpha,\gamma} \|v\|_{H^\gamma(\mathbb{T})}.
\tag{1.6}
$$
2. *(Weighted $L^1_t$ mixing)*
$$
|k| \int_0^\infty e^{\lambda_k t} |P L_k(t) v|\,dt \le C_{\alpha,\gamma} \|v\|_{H^\gamma(\mathbb{T})}.
\tag{1.7}
$$
3. *(Zero-derivative-loss Plancherel convolution bound)* For every $T > 0$ and every $f_k \in L^2(0,T; H^\gamma(\mathbb{T}))$,
$$
\left\| e^{\lambda t} \int_0^t P L_k(t-s)\big(i(k\cdot e(\theta)) f_k(s)\big)\,ds \right\|_{L^2_t(0,T)} \le C_{\alpha,\gamma} \|e^{\lambda s} f_k\|_{L^2_s(0,T; H^\gamma(\mathbb{T}))}.
\tag{1.8}
$$
4. *(Pointwise dispersive decay)* For every $\tau \ge 0$,
$$
\big|P L_k(\tau)\big(i(k\cdot e(\theta)) v\big)\big| \le C e^{-\lambda_k \tau} |k| (1 + |k|\tau)^{-3/4}\big(1 + \log(2 + |k|/\nu)\big)\|v\|_{H^{3/4}(\mathbb{T})}.
\tag{1.9}
$$

**Theorem 2 (Full 2D Exact Quasilinear Remainder Energy).**
*On any interval $[0,T]$ of smooth existence of (1.1) in $\mathbb{T}^2 \times \mathbb{T}$ with $|g| \le \frac{1}{12}$ and $|g_{\mathrm{lin}}| \le \frac{1}{12}$, the remainder $\tilde{g} = g - g_{\mathrm{lin}}$ solves the exact quasilinear PDE*
$$
\partial_t \tilde{g} + e(\theta)\cdot\nabla_x\big(a\tilde{g} - F_{\mathrm{lin}}\tilde{r}\big) - \nu\,\partial_\theta^2 \tilde{g} = e(\theta)\cdot\nabla_x(g_{\mathrm{lin}} r_{\mathrm{lin}}), \qquad \tilde{g}(0) = 0.
\tag{1.10}
$$
*Define for $1 \le |\beta| \le 7$ the quotient variables $\tilde{Z}_\beta = \partial_x^\beta \tilde{g}$, $\tilde{p}_\beta = P\tilde{Z}_\beta$, $\tilde{W}_\beta = \tilde{Z}_\beta / F$, $\tilde{l}_\beta = \tilde{p}_\beta / a$, and*
$$
\tilde{E}_7 := \sum_{1\le |\beta|\le 7} \frac{1}{2}\left(\int \frac{\tilde{Z}_\beta^2}{F} - \int \frac{\tilde{p}_\beta^2}{a}\right), \qquad \tilde{B}_7^2 := \sum_{1\le |\beta|\le 7} \int F |\partial_\theta \tilde{W}_\beta|^2.
\tag{1.11}
$$
*Then $\tilde{E}_7 \asymp \|\tilde{g}\|_{H^7_x L^2_\theta}^2$, the top density gradient $\nabla_x \tilde{p}_\beta$ cancels identically in $\frac{d}{dt}\tilde{E}_7$, and*
$$
\begin{aligned}
\frac{d}{dt}\tilde{E}_7 + \nu \tilde{B}_7^2 \le C\Big(&\|\tilde{g}\|_{H^7_x L^2_\theta}^2 Y_3 + \|\tilde{g}\|_{H^7_x L^2_\theta}\big(X_3 \tilde{Y}_7 + \|\tilde{g}\|_{H^3_x L^2_\theta}(Y_7 + Y_8^{\mathrm{lin}}) + \|g_{\mathrm{lin}}\|_{H^8_x L^2_\theta} \tilde{Y}_3\big) \\
&+ \|\tilde{g}\|_{H^7_x L^2_\theta}\big(\|g_{\mathrm{lin}}\|_{H^8_x L^2_\theta} Y_3^{\mathrm{lin}} + \|g_{\mathrm{lin}}\|_{H^3_x L^2_\theta} Y_8^{\mathrm{lin}}\big)\Big),
\end{aligned}
\tag{1.12}
$$
*where $Y_j^{\mathrm{lin}} := \|r_{\mathrm{lin}}\|_{H^j_x}$ and $\tilde{Y}_j := \|\tilde{r}\|_{H^j_x}$. Moreover, for all $t \ge 0$, the linear angular gradient satisfies the $L^\infty_{x,\theta}$ bound*
$$
\|\partial_\theta F_{\mathrm{lin}}(t)\|_{L^\infty_{x,\theta}} \le C \nu^{-1/3} e^{-\lambda t} \delta, \qquad \nu \int_0^\infty \|\partial_\theta F_{\mathrm{lin}}(t)\|_{L^\infty_{x,\theta}}^2\,dt \le C \delta^2 \nu^{-1/6},
\tag{1.13}
$$
*so whenever $\delta \le c_1 \nu^{1/12}$ and $\int_0^T (Y_7 + Y_8^{\mathrm{lin}})\,dt \lesssim R$, the unweighted angular dissipation $\nu \int_0^T \|\partial_\theta \tilde{g}\|_{H^7_x L^2_\theta}^2\,dt \le C \tilde{E}_7^{\max}$ is recovered from $\nu\int_0^T \tilde{B}_7^2\,dt$ with zero $\nu$-loss.*

**Theorem 3 (Coherent Bilinear Operator Bound for Unidirectional Wavevectors).**
*Fix a primitive $n \in \mathbb{Z}^2\setminus\{0\}$, $\epsilon \in (0, \frac{1}{40})$, $\alpha = \frac{1}{2}+\epsilon$, $\gamma = \frac{1}{2}+3\epsilon$, and let $k = k_1 n$, $l = l_1 n$ with $k_1, l_1 \in \mathbb{Z}\setminus\{0\}$ and $m_1 = k_1 - l_1 \ne 0$. For $g_{0,l} \in H^2(\mathbb{T})$ and $\psi \in L^2_{\mathrm{loc}}([0,\infty))$, define the coherent bilinear operator*
$$
\big(\mathcal{K}_{k,l}^{(\nu)} \psi\big)(t) := \int_0^t P L_k(t-s)\big(i(k\cdot e(\theta)) (L_l(s) g_{0,l})\big)\,\psi(s)\,ds.
\tag{1.14}
$$
*Then for all $0 < \nu \le \nu_0$ and all $T > 0$, with $w(t) = e^{\lambda t}$ ($\lambda = c_0\sqrt{\nu}$):*
1. *(Same sign, $k_1 l_1 > 0$)*
   - If $|l_1| \ge \frac{1}{2}|k_1|$:
   $$
   \left\|(1+t)^\alpha w(t) \mathcal{K}_{k,l}^{(\nu)} \psi\right\|_{L^2_t(0,T)} \le C_\epsilon \nu^{-\frac{\epsilon}{2}} \|g_{0,l}\|_{H^1(\mathbb{T})} \|(1+s)^\alpha w(s)\psi\|_{L^2_s(0,T)}.
   \tag{1.15a}
   $$
   - If $|l_1| < \frac{1}{2}|k_1|$:
   $$
   \left\|(1+t)^\alpha w(t) \mathcal{K}_{k,l}^{(\nu)} \psi\right\|_{L^2_t(0,T)} \le C_\epsilon \nu^{-\frac{\epsilon}{2}} \|g_{0,l}\|_{H^2(\mathbb{T})} \|(1+s)^\alpha w(s)\psi\|_{L^2_s(0,T)}.
   \tag{1.15b}
   $$
2. *(Opposite signs, $k_1 l_1 < 0$)*
   $$
   \left\|(1+t)^\alpha w(t) \mathcal{K}_{k,l}^{(\nu)} \psi\right\|_{L^2_t(0,T)} \le C_\epsilon \left(\frac{|l_1|}{\nu}\right)^{\frac{1}{20}+\epsilon} \left(\frac{|m_1|}{|k_1|}\right)^{\alpha+\frac{1}{4}} \|g_{0,l}\|_{H^1(\mathbb{T})} \|(1+s)^\alpha w(s)\psi\|_{L^2_s(0,T)}.
   \tag{1.16}
   $$
3. *(Pointwise $L^\infty_t$ bound at low spatial frequency)* For all $k_1, l_1 \ne 0$ ($k_1 \ne l_1$),
   $$
   \sup_{0\le t\le T} (1+t)^\alpha w(t) \left|\big(\mathcal{K}_{k,l}^{(\nu)} \psi\big)(t)\right| \le C_\epsilon \left(\frac{|k_1|+|l_1|}{\nu}\right)^{\frac{1}{20}+\epsilon} \|g_{0,l}\|_{H^2(\mathbb{T})} \left(\|(1+s)^\alpha w\psi\|_{L^2_s(0,T)} + \sup_{0\le s\le T}(1+s)^\alpha w(s)|\psi(s)|\right).
   \tag{1.17}
   $$

**Theorem 4 (Main Result: $\nu^{\frac{1}{8}+\epsilon}$ Nonlinear Stability Radius for Unidirectional Perturbations).**
*Fix any $\epsilon \in (0, \frac{1}{40})$ and any primitive direction $n \in \mathbb{Z}^2\setminus\{0\}$. There exist constants $\nu_0, c_\epsilon, c, C > 0$ (depending only on $\epsilon$, and independent of $\nu$, $n$, and $g_0$) such that for every $0 < \nu \le \nu_0$ and every smooth real unidirectional perturbation $g_0(x,\theta) = \tilde{g}_0(n\cdot x,\theta)$ satisfying (1.3) and*
$$
\delta = \|g_0\|_{H^8(\mathbb{T}^2\times\mathbb{T})} \le c_\epsilon \nu^{\frac{1}{8} + \epsilon},
\tag{1.18}
$$
*the initial value $F(0) = \frac{1}{3} + g_0$ admits a unique global smooth positive solution to (1.1) on $[0,\infty) \times \mathbb{T}^2 \times \mathbb{T}$ with $PF < \frac{1}{2}$ and*
$$
\|g(t)\|_{H^6_x L^2_\theta} \le C e^{-c\sqrt{\nu}\,t}\,\delta \qquad (t \ge 0).
\tag{1.19}
$$
*Furthermore, $\sup_{t\ge 0} \|g(t)\|_{H^7_x L^2_\theta} \le C\delta$, $\sup_{t\ge 0} \|g(t) - g_{\mathrm{lin}}(t)\|_{H^7_x L^2_\theta} \le C\delta^2$, and $\|(1+t)^{\frac{1}{2}+\epsilon} e^{c\sqrt{\nu}\,t} r(t)\|_{L^2_t(0,\infty; H^7_x)} \le C\delta$.*

*(Remark on $n$-independence: for $g_0(x,\theta) = \tilde{g}_0(n\cdot x,\theta)$, changing coordinates to the rotated orthonormal frame aligned with $n/|n|$ replaces spatial frequencies $k_1 n$ by $k_1 |n|$ with $|n| \ge 1$; since every bound in Theorems 1–3 only improves as $|k| = |k_1||n| \ge |k_1|$ increases and $|k_1|/|l_1|$ is unchanged, all constants are completely independent of $n$.)*

---

## 2. Proof of Theorem 1 (Full 2D Sharp Time-Weighted Linear Mixing)

### 2.1. Exact Reduction to the Odd Half-Line Chain

Fix $k \in \mathbb{Z}^2\setminus\{0\}$, write $k = |k|(\cos\phi_k,\sin\phi_k)$, and change angular variable to $\vartheta = \theta - \phi_k$ so $k\cdot e(\theta) = |k|\cos\vartheta$. Set the scaled time and diffusivity
$$
z := \frac{2}{3}|k| t, \qquad \eta := \frac{3\nu}{2|k|}, \qquad D := \eta^{-1/2}, \qquad b := \eta^{1/4} = D^{-1/2}, \qquad T := \eta^{-1/3}.
\tag{2.1}
$$
Both $\cos\vartheta$, $P$, and $\partial_\vartheta^2$ preserve the orthogonal decomposition $L^2(\mathbb{T}) = L^2_{\mathrm{even}}(\mathbb{T}) \oplus L^2_{\mathrm{odd}}(\mathbb{T})$ (even and odd in $\vartheta$). On $L^2_{\mathrm{odd}}(\mathbb{T})$, $P \equiv 0$, so $P L_k(t) v = P L_k(t) v^{\mathrm{even}}$.

Expand $v^{\mathrm{even}}(\vartheta) = v_0 + \sum_{m=1}^\infty v_m \sqrt{2}\cos(m\vartheta)$ in the orthonormal cosine basis $\{e_0 = 1,\ e_m = \sqrt{2}\cos(m\vartheta)\}_{m\ge 1}$. Using $\cos\vartheta\cdot e_0 = \frac{1}{\sqrt{2}}e_1$, $\cos\vartheta\cdot e_1 = \frac{1}{\sqrt{2}}e_0 + \frac{1}{2}e_2$, and $\cos\vartheta\cdot e_m = \frac{1}{2}(e_{m-1}+e_{m+1})$ ($m\ge 2$), the rescaled coefficients
$$
h_0(z) := \frac{1}{\sqrt{2}}\hat{g}_{k,0}(t) = \frac{1}{\sqrt{2}} P L_k(t) v, \qquad h_m(z) := \hat{g}_{k,m}(t) \quad (m \ge 1),
\tag{2.2}
$$
satisfy the exact half-line Jacobi chain (with $h_{-1} := 0$)
$$
\partial_z h_m + \frac{i}{2}(h_{m-1} + h_{m+1}) + \eta m^2 h_m = 0 \qquad (m \ge 0).
\tag{2.3}
$$
Identify $h = (h_m)_{m\ge 0}$ with the odd $2\pi$-periodic function
$$
u(z,\vartheta) := \sum_{m=0}^\infty h_m(z)\,\sqrt{2}\sin\big((m+1)\vartheta\big) \in L^2_{\mathrm{odd}}(\mathbb{T}),
\tag{2.4}
$$
and let $\mathcal{B}_k : L^2(\mathbb{T}) \to L^2_{\mathrm{odd}}(\mathbb{T})$ be the map sending $v$ to $u(0) = v_0\sin\vartheta + \sum_{m\ge 1} v_m \sqrt{2}\sin((m+1)\vartheta)$. Note that $\|\mathcal{B}_k v\|_{H^s(\mathbb{T})} \asymp_s \|v^{\mathrm{even}}\|_{H^s(\mathbb{T})}$ for all $s \ge 0$, and we have the exact transport commutator identity
$$
\mathcal{B}_k\big(\cos\vartheta\, v^{\mathrm{even}}\big) = \cos\vartheta\,(\mathcal{B}_k v) + \frac{Pv}{2}\sin(2\vartheta).
\tag{2.5}
$$
*(Verification of (2.5): $\cos\vartheta\cdot 1 = \frac{1}{\sqrt{2}}e_1 \mapsto \sin(2\vartheta) = \cos\vartheta\sin\vartheta + \frac{1}{2}\sin(2\vartheta)$, while for $m\ge 1$ both sides map $e_m$ to $\frac{1}{\sqrt{2}}(\sin(m\vartheta)+\sin((m+2)\vartheta))$.)*

Since $\cos\vartheta\,\sqrt{2}\sin((m+1)\vartheta) = \frac{1}{2}\sqrt{2}(\sin(m\vartheta)+\sin((m+2)\vartheta))$ and $m^2 = (m+1)^2 - (2(m+1)-1)$, equation (2.3) is equivalent to
$$
\partial_z u + i\cos\vartheta\, u - \eta\,\partial_\vartheta^2 u = \eta(2N_{\mathrm{odd}} - I) u, \qquad u(0) = f := \mathcal{B}_k v,
\tag{2.6}
$$
where $N_{\mathrm{odd}} \sin((m+1)\vartheta) = (m+1)\sin((m+1)\vartheta)$, and the density observable is
$$
P L_k(t) v = \sqrt{2}\, h_0(z) = \int_{\mathbb{T}} u(z,\vartheta)\,2\sin\vartheta\,\frac{d\vartheta}{2\pi} =: \langle 2\sin\vartheta,\ u(z)\rangle.
\tag{2.7}
$$
Let $U_\eta(z)$ denote the free odd semigroup solving $\partial_z \tilde{u} + i\cos\vartheta\,\tilde{u} - \eta\,\partial_\vartheta^2 \tilde{u} = 0$. By Duhamel,
$$
u(z) = U_\eta(z) f + \int_0^z U_\eta(z-\zeta)\big(\eta(2N_{\mathrm{odd}} - I) u(\zeta)\big)\,d\zeta =: U_\eta(z) f + \mathcal{C}_\eta(z) f.
\tag{2.8}
$$

### 2.2. Gaussian Walk Representation and Enhanced Dissipation

As in `#3572` Section 1.1–1.2 (which reproduces the resolvent argument of Zhang–Cui's `proof.md`), $U_\eta(z)$ is an $L^p$-contraction for all $2 \le p \le \infty$, preserves oddness, and satisfies for an absolute $\sigma > 0$:
$$
\|U_\eta(z) f\|_{L^2} \le C e^{-2\sigma z / D}\|f\|_{L^2}, \qquad \|U_\eta(z) f\|_{L^2} \le C \min\big(1, (\eta z^3)^{-1/2}\big)\|f\|_{H^1} \quad (0 < z \le D),
\tag{2.9}
$$
and the finite Gaussian walk product formula
$$
(U_\eta(z) f)(\vartheta) = \lim_{N\to\infty} \mathbb{E}\left[\exp\left(-i h \sum_{j=0}^{N-1}\cos(\vartheta + W_j)\right) f(\vartheta + W_N)\right], \qquad h = \frac{z}{N},\quad W_j = \sqrt{2\eta h}\sum_{m=1}^j Z_m,
\tag{2.10}
$$
with $Z_m \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0,1)$. Passing to the continuum limit (or keeping the discrete mesh $w(r) = W_{\lfloor r/h\rfloor}$ and taking $h\to 0$ at the end; every estimate below is uniform in $h$, using standard Brownian motion $w(r) = \sqrt{2\eta} B(r)$ with $B(0)=0$), changing variable $\phi = \vartheta + w(z)$ and reversing time $\tilde{w}(r) := w(z-r) - w(z) \stackrel{d}{=} w(r)$ yields the exact representation of the free density observable:
$$
I_0(z) := \langle 2\sin\vartheta,\ U_\eta(z) f \rangle = \mathbb{E}\int_{\mathbb{T}} e^{-i\Phi_{\tilde{w}}(z,\phi)}\, 2\sin(\phi + \tilde{w}(z))\, f(\phi)\,\frac{d\phi}{2\pi},
\tag{2.11}
$$
where $\Phi_{\tilde{w}}(z,\phi) := \int_0^z \cos(\phi + \tilde{w}(r))\,dr$. Notice the exact separation of variables
$$
\Phi_{\tilde{w}}(z,\phi) = z\cos\phi + \Delta X(z)\cos\phi - Y(z)\sin\phi,
\tag{2.12}
$$
where $\Delta X(z) := \int_0^z (\cos\tilde{w}(r) - 1)\,dr$ and $Y(z) := \int_0^z \sin\tilde{w}(r)\,dr$ depend **only on $z$**, never on $\phi$.

### 2.3. Sharp Weighted $L^2_z$ Estimate on $[0, D]$ for $U_\eta(z)$

We prove that for $\alpha \in (\frac{1}{2}, \frac{3}{4})$ and $\gamma \in (\max(\alpha, 2\alpha - \frac{1}{2}), 1)$, and every odd $f \in H^\gamma(\mathbb{T})$,
$$
\left(\int_0^D (1+z)^{2\alpha} |I_0(z)|^2\,dz\right)^{1/2} \le C_{\alpha,\gamma} \|f\|_{H^\gamma(\mathbb{T})}.
\tag{2.13}
$$
*(Note: the same proof holds on $[0, 2D]$ with the same bound up to a factor $2^\alpha$.)*

Fix a smooth partition of unity on $\mathbb{T}$: $1 = \chi_{\mathrm{in}}(\phi) + \sum_{a \in \mathcal{A}} \chi_a(\phi)$, where $\chi_{\mathrm{in}}$ is supported on $|\sin\phi| \le 60 b$, and $\mathcal{A} = \{2^{-j} : 30 b \le 2^{-j} \le 1\}$ indexes dyadic arcs with $\mathrm{supp}\,\chi_a \subset A_a := \{|\sin\phi| \in [\frac{a}{2}, 4a]\}$ and $|\chi_a'| \lesssim a^{-1}$. Write $I_0 = I_{\mathrm{in}} + \sum_{a\in\mathcal{A}} I_a$.

**Step 1 (Inner region $|\sin\phi| \le 60 b$).**
Since $f$ is odd, $f(0) = f(\pi) = 0$. For $\gamma > \frac{1}{2}$, 1D Morrey–Sobolev embedding gives $|f(\phi)| \le C_\gamma |\sin\phi|^{\gamma - 1/2}\|f\|_{H^\gamma}$. Define $G_D := \sup_{0\le r\le D} |\tilde{w}(r)| / (\sqrt{2}\,b)$; by the reflection principle, $\mathbb{P}(G_D > \lambda) \le 4 e^{-\lambda^2/2}$, so all moments of $G_D$ are bounded by absolute constants. On $\mathrm{supp}\,\chi_{\mathrm{in}}$, $|\sin(\phi + \tilde{w}(z))| \le (60 + \sqrt{2} G_D)b$ and $\mathrm{meas}(\mathrm{supp}\,\chi_{\mathrm{in}}) \lesssim b$, whence
$$
|I_{\mathrm{in}}(z)| \le C_\gamma \mathbb{E}[60 + \sqrt{2} G_D]\, b \cdot b^{\gamma - 1/2} \cdot b\,\|f\|_{H^\gamma} \le C_\gamma b^{\gamma + 3/2}\|f\|_{H^\gamma}.
$$
Integrating $(1+z)^{2\alpha}$ over $[0, D]$ (using $D = b^{-2}$) gives
$$
\|(1+z)^\alpha I_{\mathrm{in}}\|_{L^2(0,D)} \le C_\gamma D^{\alpha + 1/2} b^{\gamma + 3/2}\|f\|_{H^\gamma} = C_\gamma b^{\gamma + \frac{1}{2} - 2\alpha}\|f\|_{H^\gamma} \le C_\gamma \|f\|_{H^\gamma},
\tag{2.14}
$$
since $\gamma + \frac{1}{2} - 2\alpha > 0$.

**Step 2 (Outer arc $A_a$, $a \ge 30 b$: short and intermediate times $z \in [0, T_a]$).**
Define the local enhanced-dissipation time scale of arc $A_a$:
$$
T_a := \eta^{-1/3} a^{-2/3} = b^{-4/3} a^{-2/3}.
$$
Since $a \ge 30 b$, we have $a^{-2} < \frac{1}{80} T_a < T_a \le D$. Let $g(\phi)$ be any $L^2$ function supported on $A_a$. We first establish the **exact pathwise-Taylor Plancherel lemma** on any interval $[0, S]$ with $S \le T_a$:
$$
\left\|\mathbb{E}\int_{A_a} e^{-i\Phi_{\tilde{w}}(z,\phi)} 2\sin(\phi+\tilde{w}(z)) g(\phi)\,\frac{d\phi}{2\pi}\right\|_{L^2_z(0,S)} \le C a^{1/2} \|g\|_{L^2(A_a)}.
\tag{2.15}
$$
*Proof of (2.15):* Put $G_S := \sup_{0\le r\le S} |\tilde{w}(r)| / \sqrt{2\eta S}$, so $\mathbb{P}(G_S > \lambda) \le 4 e^{-\lambda^2/2}$. For every $z \in [0, S]$:
$$
|\Delta X(z)| \le \frac{1}{2} S (G_S\sqrt{2\eta S})^2 = G_S^2 \eta S^2 \le G_S^2 \left(\frac{b}{a}\right)^{4/3}, \qquad 4a|Y(z)| \le 4a S (G_S\sqrt{2\eta S}) \le 4\sqrt{2}\,G_S \left(\frac{S}{T_a}\right)^{3/2} \le 4\sqrt{2}\,G_S.
$$
By (2.12), expand $e^{-i(\Delta X(z)\cos\phi - Y(z)\sin\phi)} = \sum_{p,q\ge 0} \frac{(-i\Delta X(z))^p (i Y(z))^q}{p!\,q!} (\cos\phi)^p (\sin\phi)^q$, and write $2\sin(\phi+\tilde{w}(z)) = \cos(\tilde{w}(z))\cdot 2\sin\phi + \sin(\tilde{w}(z))\cdot 2\cos\phi$. On each of the four monotonic connected components $A_a^{(\iota)}$ of $A_a$, the change of variable $u = \cos\phi$ ($|du/d\phi| = |\sin\phi| \in [\frac{a}{2}, 4a]$) and 1D Plancherel in $z \in \mathbb{R}$ give
$$
\left\|\int_{A_a^{(\iota)}} e^{-iz\cos\phi} h(\phi)\,\frac{d\phi}{2\pi}\right\|_{L^2_z(\mathbb{R})}^2 = \frac{1}{2\pi}\int_{A_a^{(\iota)}} \frac{|h(\phi)|^2}{|\sin\phi|}\,d\phi.
\tag{2.16}
$$
Applying (2.16) to $h_{p,q}^{(1)}(\phi) = 2\sin\phi (\cos\phi)^p (\sin\phi)^q g(\phi)$ gives $\le C a^{1/2} (4a)^q \|g\|_{L^2(A_a)}$, and to $h_{p,q}^{(2)}(\phi) = 2\cos\phi (\cos\phi)^p (\sin\phi)^q g(\phi)$ gives $\le C a^{-1/2} (4a)^q \|g\|_{L^2(A_a)}$ multiplied by $\sup_{z\le S}|\sin\tilde{w}(z)| \le G_S\sqrt{2\eta T_a} = \sqrt{2} G_S (b/a)^{4/3}\cdot a$. Summing over $p,q \ge 0$ yields a pathwise bound
$$
C a^{1/2} \|g\|_{L^2(A_a)} \big(1 + G_S(b/a)^{4/3}\big)\exp\Big(G_S^2 (b/a)^{4/3} + 4\sqrt{2}\,G_S\Big).
$$
Since $a \ge 30 b$, we have $(b/a)^{4/3} \le 30^{-4/3} < \frac{1}{80} \ll \frac{1}{2}$, so the Gaussian expectation over $G_S$ is bounded by an absolute constant $C$. By Minkowski's integral inequality, (2.15) follows without ever differentiating $\tilde{w}(z)$ in $z$. $\square$

We also note the **1-IBP variant** of (2.15) on dyadic intervals $[S, 2S] \subset [a^{-2}, T_a]$ for smooth $g_{\mathrm{low}}$ supported on $A_a$: let $\mathcal{E}_a := \{\sup_{0\le r\le 2S}|\tilde{w}(r)| \le \frac{a}{8}\}$. Since $\mathrm{Var}(\tilde{w}(2S)) = 4\eta S \le 4\eta T_a = 4 a^2 (b/a)^{8/3}$, $\mathbb{P}(\mathcal{E}_a^c) \le 4 e^{-c_1 (a/b)^{8/3}}$. On $\mathcal{E}_a^c$, using $|\sin(\phi+\tilde{w}(z))| \lesssim a(1 + G_{2S}(b/a)^{4/3})$ and $\|g_{\mathrm{low}}\|_{L^1(A_a)} \lesssim a^{1/2}\|g_{\mathrm{low}}\|_{L^2(A_a)}$ gives a contribution to $\|(1+z)^\alpha I_a\|_{L^2(S,2S)}$ bounded by
$$
C S^{\alpha + 1/2} a^{3/2} e^{-c_1(a/b)^{8/3}} \|g_{\mathrm{low}}\|_{L^2(A_a)} \le C a^{\gamma + \frac{1}{2} - 2\alpha} (a/b)^{\frac{4}{3}(\alpha+1/2)} e^{-c_1(a/b)^{8/3}}\|f\|_{H^\gamma} \le C a^{\gamma + \frac{1}{2} - 2\alpha}\|f\|_{H^\gamma}.
$$
On $\mathcal{E}_a$, write $\partial_\phi \Phi_{\tilde{w}}(z,\phi) = -z\sin\phi\big(1 + \frac{\Delta X(z)}{z} + \cot\phi\frac{Y(z)}{z}\big)$, where $|\frac{\Delta X(z)}{z}| + |\cot\phi\frac{Y(z)}{z}| \le \frac{1}{2}$ on $\mathcal{E}_a$. Integrating by parts once in $\phi$ via $e^{-i\Phi_{\tilde{w}}} = \frac{i}{\partial_\phi\Phi_{\tilde{w}}}\partial_\phi(e^{-i\Phi_{\tilde{w}}})$, expanding $(1 + \frac{\Delta X}{z} + \cot\phi\frac{Y}{z})^{-1}$ in a convergent geometric series (with each term separated in $z$ and $\phi$), and applying (2.16) + the Taylor expansion of $e^{-i(\Delta X\cos\phi - Y\sin\phi)}$ exactly as in (2.15) yields
$$
\left\|\mathbb{E}\big[\mathbf{1}_{\mathcal{E}_a} I_a(z; g_{\mathrm{low}})\big]\right\|_{L^2_z(S,2S)} \le C S^{-1}\Big(a^{-1/2}\|g_{\mathrm{low}}'\|_{L^2(A_a)} + a^{-3/2}\|g_{\mathrm{low}}\|_{L^2(A_a)}\Big).
\tag{2.17}
$$

Now apply (2.15) and (2.17) to $f$:
- **Subinterval $z \in [0, a^{-2}]$:** Since $f(0) = f(\pi) = 0$, the fractional Hardy inequality $\|f\|_{L^2(A_a)} \le C_\gamma a^\gamma \|f\|_{H^\gamma}$ (proved by interpolating $\|f\|_{L^2(A_a)} \le \|f\|_{L^2}$ with $\|f\|_{L^2(A_a)} \le C a \|f'\|_{L^2}$) and (2.15) give
$$
\|(1+z)^\alpha I_a\|_{L^2(0, a^{-2})} \le C a^{-2\alpha} \cdot a^{1/2} \|f\|_{L^2(A_a)} \le C_\gamma a^{\gamma + \frac{1}{2} - 2\alpha}\|f\|_{H^\gamma}.
\tag{2.18}
$$
- **Dyadic subintervals $[S, 2S] \subset [a^{-2}, T_a]$:** Split $f = P_{\le N} f + P_{> N} f$ in the odd sine basis at frequency $N := \lfloor a S \rfloor \ge 1$.
  - For $P_{>N} f$: $\|P_{>N} f\|_{L^2} \le N^{-\gamma}\|f\|_{H^\gamma} \lesssim (aS)^{-\gamma}\|f\|_{H^\gamma}$, so (2.15) gives
    $$
    S^\alpha \|I_a(\cdot; \chi_a P_{>N} f)\|_{L^2(S,2S)} \le C S^\alpha a^{1/2} (aS)^{-\gamma}\|f\|_{H^\gamma} = C a^{\frac{1}{2}-\gamma} S^{\alpha-\gamma}\|f\|_{H^\gamma}.
    $$
  - For $P_{\le N} f$: $\|(\chi_a P_{\le N} f)'\|_{L^2(A_a)} + a^{-1}\|\chi_a P_{\le N} f\|_{L^2(A_a)} \le C \|(P_{\le N} f)'\|_{L^2} \le C N^{1-\gamma}\|f\|_{H^\gamma}$ (by Hardy on $P_{\le N} f$, which vanishes at $0,\pi$), so (2.17) gives
    $$
    S^\alpha \|I_a(\cdot; \chi_a P_{\le N} f)\|_{L^2(S,2S)} \le C S^{\alpha-1} a^{-1/2} (aS)^{1-\gamma}\|f\|_{H^\gamma} = C a^{\frac{1}{2}-\gamma} S^{\alpha-\gamma}\|f\|_{H^\gamma} + C a^{\gamma+\frac{1}{2}-2\alpha}\|f\|_{H^\gamma}.
    $$
  Since $\alpha < \gamma$, summing $S^{\alpha-\gamma}$ over dyadic $S \ge a^{-2}$ gives $C a^{\frac{1}{2}-\gamma} (a^{-2})^{\alpha-\gamma} = C a^{\gamma + \frac{1}{2} - 2\alpha}\|f\|_{H^\gamma}$!

**Step 3 (Outer arc $A_a$, $a \ge 30 b$: enhanced-dissipation regime $z \in [T_a, D]$ via independent Brownian bridges).**
Tile $[T_a, D]$ by windows $[z_0, z_0 + \tau_0]$ with $\tau_0 := \frac{1}{5} T_a$ and $z_0 = m\tau_0 \ge T_a$ ($m \ge 5$). Write $z = z_0 + z'$ ($z' \in [0, \tau_0]$) and split the Brownian path $\tilde{w}$ at $z_0$:
$$
\Phi_{\tilde{w}}(z_0+z',\phi) = \Phi_{\tilde{w}}(z_0,\phi) + \Phi_{\hat{w}}(z', \phi + \tilde{w}(z_0)), \qquad \hat{w}(s) := \tilde{w}(z_0+s) - \tilde{w}(z_0),
$$
where $\hat{w}$ is independent of $\{\tilde{w}(r): 0 \le r \le z_0\}$. Subdivide $[0, z_0]$ into $M := \lfloor 2 z_0 / T_a \rfloor \ge 2$ equal blocks $[t_{j-1}, t_j]$ of length $\tau_{\mathrm{br}} := z_0 / M \in [\frac{1}{2}T_a, T_a]$. On each block $[t_{j-1}, t_j]$, decompose $\tilde{w}(r) = L_j(r) + B_j(r)$ into the piecewise-linear interpolation $L_j$ of the skeleton $\mathcal{F}_{\mathrm{skel}} := \sigma(\tilde{w}(t_0), \dots, \tilde{w}(t_M))$ plus an independent Brownian bridge $B_j$ vanishing at $t_{j-1}, t_j$ with covariance $\mathrm{Cov}(B_j(u), B_j(v)) = 2\eta \frac{\min(u,v)(\tau_{\mathrm{br}} - \max(u,v))}{\tau_{\mathrm{br}}}$. Conditioned on $\mathcal{F}_{\mathrm{skel}}$ and $\hat{w}$, the $M$ bridges are mutually independent, so
$$
H_{\mathrm{skel}}(z_0,\phi) := \mathbb{E}\big[e^{-i\Phi_{\tilde{w}}(z_0,\phi)} \mid \mathcal{F}_{\mathrm{skel}}\big] = e^{-i\Phi^{\mathrm{det}}(z_0,\phi)} \prod_{j=1}^M \widetilde{F}_j(\phi),
\tag{2.19}
$$
where $\Phi^{\mathrm{det}}(z_0,\phi) = \int_0^{z_0}\cos(\phi + L(r))\,dr$ and
$$
\widetilde{F}_j(\phi) := \mathbb{E}\left[\exp\big(i Z_j(\phi) - i R_j(\phi)\big) \mid \mathcal{F}_{\mathrm{skel}}\right], \qquad Z_j(\phi) := \int_{t_{j-1}}^{t_j}\sin(\phi+L_j(r)) B_j(r)\,dr,
$$
with $|R_j(\phi)| \le \frac{1}{2}\int_{t_{j-1}}^{t_j} B_j(r)^2\,dr$. On the good skeleton event $\mathcal{G}_a := \{\max_{0\le j\le M}|\tilde{w}(t_j)| \le \frac{a}{8}\}$, for every $\phi \in A_a$ the sign of $\sin(\phi+L_j(r))$ is constant and $|\sin(\phi+L_j(r))| \ge \frac{3}{8}a$. Because $\mathrm{Cov}(B_j(u),B_j(v)) \ge 0$ everywhere and $\int_0^{\tau_{\mathrm{br}}}\int_0^{\tau_{\mathrm{br}}}\frac{\min(u,v)(\tau_{\mathrm{br}}-\max(u,v))}{\tau_{\mathrm{br}}}\,du\,dv = \frac{\tau_{\mathrm{br}}^3}{12}$, the centered Gaussian $Z_j(\phi)$ has variance
$$
\sigma_j^2 \ge \left(\frac{3}{8}a\right)^2 \cdot 2\eta\frac{\tau_{\mathrm{br}}^3}{12} = \frac{3}{128}\eta a^2 \tau_{\mathrm{br}}^3 \ge \frac{3}{1024},
$$
while $\mathbb{E}[|R_j(\phi)| \mid \mathcal{F}_{\mathrm{skel}}] \le \frac{1}{6}\eta \tau_{\mathrm{br}}^2 \le \frac{1}{6}(b/a)^{4/3}$. Since $a \ge 30 b$, we have $\frac{1}{6} 30^{-4/3} < 0.0018$ whereas $1 - e^{-3/2048} > 0.00146$ — taking $a \ge 60 b$ (so $\frac{1}{6} 60^{-4/3} < 0.00072 < \frac{1}{2}(1 - e^{-3/2048})$) ensures $|\widetilde{F}_j(\phi)| \le e^{-c_3}$ with $c_3 = 0.0007 > 0$. Moreover, differentiating $\widetilde{F}_j(\phi)$ in $\phi$ gives
$$
|\partial_\phi \widetilde{F}_j(\phi)| \le \mathbb{E}[|\partial_\phi Z_j(\phi)| + |\partial_\phi R_j(\phi)| \mid \mathcal{F}_{\mathrm{skel}}] \le \sqrt{\frac{\eta \tau_{\mathrm{br}}^3}{6}} + \frac{1}{6}\eta \tau_{\mathrm{br}}^2 \le C a^{-1}.
$$
Hence the amplitude $A_{\mathrm{skel}}(z_0,\phi) := \prod_{j=1}^M \widetilde{F}_j(\phi)$ satisfies
$$
|A_{\mathrm{skel}}(z_0,\phi)| \le e^{-c_3 M}, \qquad |\partial_\phi A_{\mathrm{skel}}(z_0,\phi)| \le C M a^{-1} e^{-c_3(M-1)}.
\tag{2.20}
$$
Meanwhile, $\mathbb{P}(\mathcal{G}_a^c) \le 4 e^{-a^2/(256\eta D)} = 4 e^{-(a/b)^2/256}$; on $\mathcal{G}_a^c$, using $|\sin(\phi+\tilde{w}(z))| \lesssim a(1 + G_D b/a)$ and $\|f\|_{L^1(A_a)} \lesssim a^{1/2+\gamma}\|f\|_{H^\gamma}$ bounds the $\mathcal{G}_a^c$ contribution to $\|(1+z)^\alpha I_a\|_{L^2(T_a, D)}$ by
$$
C D^{\alpha+1/2} a^{3/2+\gamma} e^{-(a/b)^2/256}\|f\|_{H^\gamma} = C a^{\gamma + \frac{1}{2} - 2\alpha} (a/b)^{2\alpha+1} e^{-(a/b)^2/256}\|f\|_{H^\gamma} \le C a^{\gamma+\frac{1}{2}-2\alpha}\|f\|_{H^\gamma}.
$$
On $\mathcal{G}_a$, split $f = P_{\le N_a} f + P_{> N_a} f$ at $N_a := \lfloor a T_a \rfloor$:
- For $P_{>N_a} f$: $H_{\mathrm{skel}}(z_0,\phi) (\chi_a P_{>N_a} f)(\phi)$ is independent of $z'$ with $L^2(A_a)$ norm $\le e^{-c_3 M} (a T_a)^{-\gamma}\|f\|_{H^\gamma}$. Applying (2.15) on $z' \in [0,\tau_0]$ directly gives
  $$
  \| \mathbf{1}_{\mathcal{G}_a} I_a(z_0 + \cdot; \chi_a P_{>N_a} f) \|_{L^2_{z'}(0,\tau_0)} \le C a^{1/2} e^{-c_3 M} (a T_a)^{-\gamma}\|f\|_{H^\gamma}.
  $$
- For $P_{\le N_a} f$: integrate by parts once in $\phi$ against the total phase $\Phi^{\mathrm{det}}(z_0,\phi) + \Phi_{\hat{w}}(z',\phi+\tilde{w}(z_0))$, whose $\phi$-derivative is $D_0(\phi) + D_1(z',\phi)$ with $|D_0(\phi)| \ge \frac{3}{8} a z_0$ and $|D_1(z',\phi)| \le \frac{9}{4} a \tau_0$ on $\{\sup_{s\le\tau_0}|\hat{w}(s)|\le\frac{a}{8}\}$; taking $z_0 \ge 10\tau_0 = 2 T_a$ (and including $[0, 2T_a]$ in Step 2, which only adjusts the absolute constant $60$ in $a \ge 60 b$) gives $|D_1/D_0| \le \frac{9/4}{30/8} = \frac{3}{5} < 1$. Expanding $(D_0+D_1)^{-1}$ in a geometric series (separated in $z'$ and $\phi$), using (2.20) (note $\frac{|\partial_\phi A_{\mathrm{skel}}|}{|D_0|} \lesssim \frac{M a^{-1} e^{-c_3(M-1)}}{M a \tau_{\mathrm{br}}} = \frac{1}{a^2 \tau_{\mathrm{br}}} e^{-c_3(M-1)}$, which combines with Hardy $\|\chi_a P_{\le N_a} f\|_{L^2(A_a)} \lesssim a\|(P_{\le N_a} f)'\|_{L^2}$ to give $(a T_a)^{-1} \|(P_{\le N_a} f)'\|_{L^2}$!), and applying (2.15) on $z' \in [0,\tau_0]$ gives
  $$
  \| \mathbf{1}_{\mathcal{G}_a} I_a(z_0 + \cdot; \chi_a P_{\le N_a} f) \|_{L^2_{z'}(0,\tau_0)} \le C a^{1/2} e^{-c_3(M-1)} (a T_a)^{-1} N_a^{1-\gamma}\|f\|_{H^\gamma} \le C a^{1/2} e^{-c_4 z_0/T_a} (a T_a)^{-\gamma}\|f\|_{H^\gamma}.
  $$
Squaring, multiplying by $z_0^{2\alpha}$, and summing over $z_0 = m\tau_0$ ($m \ge 10$) gives
$$
\|(1+z)^\alpha I_a\|_{L^2(2T_a, D)} \le C T_a^\alpha a^{1/2} (a T_a)^{-\gamma}\|f\|_{H^\gamma} + C a^{\gamma+\frac{1}{2}-2\alpha}\|f\|_{H^\gamma} \le C a^{\gamma + \frac{1}{2} - 2\alpha}\|f\|_{H^\gamma},
$$
because $\alpha < \gamma$ and $T_a \ge a^{-2}$ imply $T_a^{\alpha-\gamma} a^{\frac{1}{2}-\gamma} \le (a^{-2})^{\alpha-\gamma} a^{\frac{1}{2}-\gamma} = a^{\gamma+\frac{1}{2}-2\alpha}$.

**Step 4 (Summing over dyadic arcs).**
Since $\gamma + \frac{1}{2} - 2\alpha > 0$, summing the geometric series $\sum_{a \in \mathcal{A}} a^{\gamma+\frac{1}{2}-2\alpha} < \infty$ together with (2.14) proves (2.13).

### 2.4. Extension to $[0, \infty)$ with Exponential Weight and Even-Chain Shift

**Long slabs $[nD, (n+1)D]$ ($n \ge 1$).**
Interpolating the two bounds in (2.9) at $z = D/4$ gives $\|U_\eta(D/4) f\|_{L^2} \le C b^\gamma \|f\|_{H^\gamma}$. By exponential contraction, $\|U_\eta(z) f\|_{L^2} \le C e^{-2\sigma n} b^\gamma \|f\|_{H^\gamma}$ for all $z \in [(n-\frac{3}{4})D, (n-\frac{1}{2})D]$. By the $L^2$ energy dissipation $\eta \int_{(n-3/4)D}^{(n-1/2)D} \|(U_\eta f)'\|_{L^2}^2\,dz \le \frac{1}{2}\|U_\eta((n-\frac{3}{4})D)f\|_{L^2}^2$, there exists $s_n \in [(n-\frac{3}{4})D, (n-\frac{1}{2})D]$ such that
$$
\|U_\eta(s_n) f\|_{L^2} \le C e^{-2\sigma n} b^\gamma \|f\|_{H^\gamma}, \qquad \|(U_\eta(s_n) f)'\|_{L^2} \le C \frac{e^{-2\sigma n} b^\gamma}{\sqrt{\eta D}}\|f\|_{H^\gamma} = C e^{-2\sigma n} b^{\gamma - 1}\|f\|_{H^\gamma}.
\tag{2.21}
$$
Interpolating $L^2$ and $H^1$ at exponent $\gamma$ gives an **exact cancellation** $b^{\gamma(1-\gamma) + (\gamma-1)\gamma} = 1$:
$$
\|U_\eta(s_n) f\|_{H^\gamma} \le C e^{-2\sigma n}\|f\|_{H^\gamma}.
\tag{2.22}
$$
For $z \in [nD, (n+1)D]$, we have $z - s_n \in [\frac{1}{2}D, \frac{7}{4}D] \subset [0, 2D]$ and $\frac{1+z}{1+z-s_n} \le 4n$. Applying (2.13) on $[0, 2D]$ to $U_\eta(s_n) f$ and summing over $n \ge 1$ with $\sigma' = \sigma$ yields
$$
\left(\int_0^\infty (1+z)^{2\alpha} e^{2\sigma z/D} |I_0(z)|^2\,dz\right)^{1/2} \le C_{\alpha,\gamma}\left(1 + \sum_{n=1}^\infty (4n)^\alpha e^{-\sigma n}\right)\|f\|_{H^\gamma} \le C_{\alpha,\gamma}'\|f\|_{H^\gamma}.
\tag{2.23}
$$

**Even-chain diffusion shift $\mathcal{C}_\eta(z) f$.**
For the exact even-chain solution $u(z)$ of (2.6), let $g(\zeta) := \eta(2N_{\mathrm{odd}}-I) u(\zeta)$.
- For $f \in L^2$: by the exact chain energy $\eta\int_0^\infty e^{2\sigma \zeta/D} \|N_{\mathrm{odd}} u\|_{L^2}^2\,d\zeta \lesssim \|f\|_{L^2}^2$ and Cauchy–Schwarz against $e^{-2\sigma\zeta/D}$,
  $$
  \int_0^\infty e^{\frac{3}{2}\sigma\zeta/D}\|g(\zeta)\|_{L^2}\,d\zeta \le C \sqrt{\eta D}\|f\|_{L^2} = C \eta^{1/4}\|f\|_{L^2}.
  \tag{2.24a}
  $$
- For $f \in H^1$: on $[0, T]$, $\int_0^T \|g(\zeta)\|_{L^2}\,d\zeta \le C\sqrt{\eta T}\|f\|_{L^2} = C \eta^{1/3}\|f\|_{L^2}$. On $[T, D]$, dyadic slabs $[S, 2S]$ have $\|u(\zeta)\|_{L^2} \lesssim (\eta S^3)^{-1/2}\|f\|_{H^1}$ (by (2.9) and Duhamel perturbation, since $\int_0^D \|g\|_{L^2} \lesssim \eta^{1/4}\|f\|_{L^2}$), so Cauchy–Schwarz gives $\int_S^{2S} \|g\|_{L^2}\,d\zeta \le C \sqrt{\eta S} (\eta S^3)^{-1/2}\|f\|_{H^1} = C S^{-1}\|f\|_{H^1}$, summing to $C T^{-1}\|f\|_{H^1} = C \eta^{1/3}\|f\|_{H^1}$. On $[D, \infty)$, (2.21) at $\gamma=1$ gives $\|u(D)\|_{L^2} \lesssim b\|f\|_{H^1}$, so (2.24a) from $z=D$ gives $C \eta^{1/4} b\|f\|_{H^1} = C\eta^{1/2}\|f\|_{H^1}$. Thus
  $$
  \int_0^\infty e^{\frac{3}{2}\sigma\zeta/D}\|g(\zeta)\|_{L^2}\,d\zeta \le C \eta^{1/3}\|f\|_{H^1}.
  \tag{2.24b}
  $$
Interpolating (2.24a) and (2.24b) at $\gamma$ gives $\int_0^\infty e^{\frac{3}{2}\sigma\zeta/D}\|g(\zeta)\|_{L^2}\,d\zeta \le C \eta^{\frac{1}{4}+\frac{\gamma}{12}}\|f\|_{H^\gamma}$. Meanwhile, for any $v \in L^2_{\mathrm{odd}}(\mathbb{T})$, the unweighted $L^2_z$ estimate (from (2.15) summed over arcs or from the exact $M$-multiplier $\frac{d}{dz}\langle h, Mh\rangle = -|h_0|^2 + O(\eta\|Nh\|^2)$) gives $\|e^{\frac{3}{2}\sigma\tau/D}\langle 2\sin\vartheta, U_\eta(\tau)v\rangle\|_{L^2_\tau(0,\infty)} \le C\|v\|_{L^2}$. Multiplying by $(1+z)^\alpha e^{\sigma z/D} \le C D^\alpha e^{\frac{3}{2}\sigma z/D} = C \eta^{-\alpha/2} e^{\frac{3}{2}\sigma z/D}$ and applying Minkowski's inequality in $\zeta$ yields
$$
\left\|(1+z)^\alpha e^{\sigma z/D} \langle 2\sin\vartheta,\ \mathcal{C}_\eta(z) f\rangle\right\|_{L^2_z(0,\infty)} \le C \eta^{\frac{1}{4} + \frac{\gamma}{12} - \frac{\alpha}{2}}\|f\|_{H^\gamma}.
\tag{2.25}
$$
Check the exponent for $\alpha = \frac{1}{2}+\epsilon$, $\gamma = \frac{1}{2}+3\epsilon$:
$$
\frac{1}{4} + \frac{\gamma}{12} - \frac{\alpha}{2} = \frac{1}{4} + \frac{1}{24} + \frac{\epsilon}{4} - \frac{1}{4} - \frac{\epsilon}{2} = \frac{1}{24} - \frac{\epsilon}{4} > 0 \qquad \left(\text{for all }\epsilon < \frac{1}{6}\right).
$$
Converting scaled time $z = \frac{2}{3}|k|t$ back to physical time $t$ (with $dz = \frac{2}{3}|k|\,dt$, $\lambda_k = \frac{2}{3}\sigma\sqrt{\frac{2}{3}\nu|k|} =: c_0\sqrt{\nu|k|}$) proves **(1.6)**.

### 2.5. Proofs of (1.7), (1.8), and (1.9)

- **Proof of (1.7):** Apply Cauchy–Schwarz in $t$ to (1.6) using $\int_0^\infty (1+|k|t)^{-2\alpha} |k|\,dt = \frac{1}{2\alpha - 1} < \infty$.
- **Proof of (1.8) (Zero-derivative-loss Plancherel convolution):** Extend $f_k(s)$ by $0$ outside $[0,T]$ and put $F_k(s) := e^{\lambda s} f_k(s)$. Define the causal kernel $K_k(\tau) v := \mathbf{1}_{\tau > 0} e^{\lambda\tau} P L_k(\tau)(i(k\cdot e(\theta)) v)$. Note that $\lambda = c_0\sqrt{\nu} \le \lambda_k$ and $\|i(k\cdot e(\theta)) v\|_{H^\gamma(\mathbb{T})} \le C|k|\|v\|_{H^\gamma(\mathbb{T})}$. For every real frequency $\omega \in \mathbb{R}$, the time-Fourier transform $\widehat{K}_k(\omega) v := \int_0^\infty e^{-i\omega\tau} K_k(\tau) v\,d\tau$ satisfies, by (1.7),
  $$
  |\widehat{K}_k(\omega) v| \le \int_0^\infty e^{\lambda_k\tau} |P L_k(\tau)(i(k\cdot e(\theta)) v)|\,d\tau \le C_{\alpha,\gamma} |k|^{-1} \|i(k\cdot e(\theta)) v\|_{H^\gamma(\mathbb{T})} \le C'_{\alpha,\gamma}\|v\|_{H^\gamma(\mathbb{T})},
  $$
  uniformly in $\omega \in \mathbb{R}$, $k \in \mathbb{Z}^2\setminus\{0\}$, and $0 < \nu \le \nu_0$. Therefore, by Plancherel's theorem in $t$,
  $$
  \left\|e^{\lambda t}\int_0^t P L_k(t-s)(i(k\cdot e)f_k(s))\,ds\right\|_{L^2_t(0,T)} \le \frac{1}{\sqrt{2\pi}}\|\widehat{K}_k(\omega) \widehat{F}_k(\omega)\|_{L^2_\omega(\mathbb{R})} \le C'_{\alpha,\gamma} \|F_k\|_{L^2_s(0,T; H^\gamma(\mathbb{T}))}.
  $$
- **Proof of (1.9) (Pointwise dispersive decay via the exact Jacobi generator $G_2(z)$):** On the half-line chain (2.3), define the operators $(Jh)_m = \frac{1}{2}(h_{m-1}+h_{m+1})$, $(Mh)_m = i(h_{m-1}-h_{m+1})$ ($h_{-1}:=0$), and $(Nh)_m = m h_m$. Direct coordinate computation gives the exact Lie algebra identities:
  $$
  [iJ, M] = -e_0 e_0^*, \qquad [iJ, N] = -\frac{1}{2}M, \qquad [N, M] = 2iJ.
  \tag{2.26}
  $$
  Set $G_c(z) := N + cI + \frac{1}{2} z M$ ($c \in \mathbb{R}$). On the inviscid chain ($\partial_z + iJ = 0$), $\partial_z G_c + [iJ, G_c] = \frac{1}{2}M - \frac{1}{2}M - \frac{1}{2} z e_0 e_0^* = -\frac{1}{2} z e_0 e_0^*$. Testing $h$ against $G_c(z)$ at $c = 2$ (and including diffusion $\eta N^2$, whose commutator with $G_2$ is controlled by $\eta\|N^{3/2} h\|^2$) yields the classical free-streaming $H^1 \to L^\infty$ decay $|h_0(z)| \lesssim (1+z)^{-1} (1+\log(2+z)) \|h(0)\|_{H^1}$: specifically, in the continuum representation (2.11) for $v \in H^1_{\mathrm{odd}}(\mathbb{T})$, on $[0, D]$ splitting at $|\sin\phi| \le \max(60 b, (1+z)^{-1/2})$ and integrating by parts once in $\phi$ on the outer region $|\sin\phi| \ge \rho := \max(60 b, (1+z)^{-1/2})$ (using $|I_{\mathrm{in}}(z)| \lesssim \rho^{5/2}\|f\|_{H^1}$ and outer $\frac{1}{z}\int_\rho^1 \big(|f'| + \frac{|f|}{\phi}\big)\,d\phi \lesssim \frac{1}{z}(1 + \log(1/\rho))\|f\|_{H^1}$) gives
  $$
  |I_0(z)| \le C (1+z)^{-1}\big(1 + \log(2 + \eta^{-1})\big)\|f\|_{H^1(\mathbb{T})} \qquad (0 \le z \le D),
  \tag{2.27}
  $$
  Interpolating (2.27) (weight $3/4$) with the trivial bound $|I_0(z)| \le 2\|f\|_{L^2(\mathbb{T})}$ (weight $1/4$) gives $|I_0(z)| \le C (1+z)^{-3/4}(1+\log(2+\eta^{-1}))\|f\|_{H^{3/4}(\mathbb{T})}$ on $[0, D]$, and restarting at $s_n$ via (2.22) extends this with $e^{-\sigma z/D}$ to $[0, \infty)$. For the even-chain shift $\mathcal{C}_\eta(z)f$ on $z \in [0, D]$:
  - When $z \le T$, $z^{3/4}\int_0^z \|g(\zeta)\|_{L^2}\,d\zeta \lesssim z^{3/4}\sqrt{\eta z}\|f\|_{L^2} = \eta^{1/2} z^{5/4}\|f\|_{L^2} \le \eta^{1/12}\|f\|_{L^2}$.
  - When $z \in [T, D]$, split $\int_0^z = \int_0^{z/2} + \int_{z/2}^z$. On $\zeta \in [0, z/2]$, $z-\zeta \ge z/2 \ge T/2$ so $|\langle 2\sin\vartheta, U_\eta(z-\zeta)g(\zeta)\rangle| \lesssim (\eta z^3)^{-1/2}\|g(\zeta)\|_{L^2}$ by (2.9), while (2.24a)–(2.24b) interpolated at $\gamma = \frac{3}{4}$ give $\int_0^{z/2}\|g(\zeta)\|_{L^2}\,d\zeta \lesssim \eta^{5/16}\|f\|_{H^{3/4}}$; hence $z^{3/4}(\eta z^3)^{-1/2}\eta^{5/16} = \eta^{-3/16} z^{-3/4} \le \eta^{-3/16} T^{-3/4} = \eta^{1/16}$. On $\zeta \in [z/2, z]$, (2.9) interpolated at $\frac{3}{4}$ gives $\|u(\zeta)\|_{L^2} \lesssim (\eta z^3)^{-3/8}\|f\|_{H^{3/4}}$, so $\int_{z/2}^z \|g(\zeta)\|_{L^2}\,d\zeta \lesssim \sqrt{\eta z}(\eta z^3)^{-3/8}\|f\|_{H^{3/4}} = \eta^{1/8} z^{-5/8}\|f\|_{H^{3/4}}$, and multiplying by $z^{3/4}$ yields $\eta^{1/8} z^{1/8} \le \eta^{1/8} D^{1/8} = \eta^{1/16}$.
  Restarting on $[nD,(n+1)D]$ via (2.22) extends the bound to all $z \ge 0$ with $e^{-\sigma z/D}$, proving (1.9). $\square$

---

## 3. Proof of Theorem 2 (Full 2D Exact Quasilinear Remainder Energy)

### 3.1. Exact Algebraic Decomposition

Subtracting the linear PDE $\partial_t g_{\mathrm{lin}} + e\cdot\nabla_x(\frac{2}{3}g_{\mathrm{lin}} - \frac{1}{3}r_{\mathrm{lin}}) - \nu\partial_\theta^2 g_{\mathrm{lin}} = 0$ from (1.2) yields
$$
\partial_t \tilde{g} + e(\theta)\cdot\nabla_x\left(\frac{2}{3}\tilde{g} - \frac{1}{3}\tilde{r} - gr\right) - \nu\,\partial_\theta^2 \tilde{g} = 0.
$$
Using $g = g_{\mathrm{lin}} + \tilde{g}$, $r = r_{\mathrm{lin}} + \tilde{r}$, $a = \frac{2}{3} - r$, and $F_{\mathrm{lin}} = \frac{1}{3} + g_{\mathrm{lin}}$, we have the **exact algebraic flux identity**
$$
\frac{2}{3}\tilde{g} - \frac{1}{3}\tilde{r} - gr = \left(\frac{2}{3} - r\right)\tilde{g} - \left(\frac{1}{3} + g_{\mathrm{lin}}\right)\tilde{r} - g_{\mathrm{lin}} r_{\mathrm{lin}} = a\tilde{g} - F_{\mathrm{lin}}\tilde{r} - g_{\mathrm{lin}} r_{\mathrm{lin}}.
\tag{3.1}
$$
Substituting (3.1) yields (1.10) with zero approximation.

### 3.2. Order-7 Quotient Energy Identity

Assume $|g| \le \frac{1}{12}$ and $|g_{\mathrm{lin}}| \le \frac{1}{12}$, so $F \in [\frac{1}{4}, \frac{5}{12}]$, $PF \le \frac{5}{12}$, and $a \in [\frac{7}{12}, \frac{3}{4}]$, whence $PF/a \le \frac{5}{7} < 1$. By Cauchy–Schwarz in $\theta$, $\tilde{p}_\beta^2 = (P\tilde{Z}_\beta)^2 \le PF\, P(\tilde{Z}_\beta^2 / F)$, so
$$
\frac{1}{7}\int \frac{\tilde{Z}_\beta^2}{F} \le \frac{1}{2}\left(\int \frac{\tilde{Z}_\beta^2}{F} - \int \frac{\tilde{p}_\beta^2}{a}\right) \le \frac{1}{2}\int \frac{\tilde{Z}_\beta^2}{F},
$$
and because $\tilde{g}$ has zero spatial mean for every $\theta$, $\tilde{E}_7 \asymp \|\tilde{g}\|_{H^7_x L^2_\theta}^2$.

Apply $\partial_x^\beta$ ($1 \le |\beta| \le 7$) to (1.10). By the Leibniz rule,
$$
\begin{aligned}
\partial_x^\beta(a\tilde{g}) &= a\tilde{Z}_\beta - (\partial_x^\beta r)\tilde{g} - \sum_{0<\xi<\beta}\binom{\beta}{\xi}(\partial_x^\xi r)(\partial_x^{\beta-\xi}\tilde{g}), \\
-\partial_x^\beta(F_{\mathrm{lin}}\tilde{r}) &= -F_{\mathrm{lin}}\tilde{p}_\beta - (\partial_x^\beta g_{\mathrm{lin}})\tilde{r} - \sum_{0<\xi<\beta}\binom{\beta}{\xi}(\partial_x^\xi g_{\mathrm{lin}})(\partial_x^{\beta-\xi}\tilde{r}).
\end{aligned}
$$
Splitting $\partial_x^\beta r = \partial_x^\beta r_{\mathrm{lin}} + \tilde{p}_\beta$ combines the two top-order density terms into
$$
-(\partial_x^\beta r)\tilde{g} - F_{\mathrm{lin}}\tilde{p}_\beta = -(\partial_x^\beta r_{\mathrm{lin}})\tilde{g} - (F_{\mathrm{lin}} + \tilde{g})\tilde{p}_\beta = -(\partial_x^\beta r_{\mathrm{lin}})\tilde{g} - F\tilde{p}_\beta.
\tag{3.2}
$$
Hence $\tilde{Z}_\beta$ satisfies the exact symmetrized equation
$$
\partial_t \tilde{Z}_\beta + e(\theta)\cdot\nabla_x\big(a\tilde{Z}_\beta - F\tilde{p}_\beta\big) - \nu\,\partial_\theta^2\tilde{Z}_\beta = \tilde{R}_\beta^{\mathrm{int}} + \tilde{R}_\beta^{\mathrm{lin}} + S_\beta,
\tag{3.3}
$$
where
$$
\begin{aligned}
\tilde{R}_\beta^{\mathrm{int}} &:= e(\theta)\cdot\nabla_x \sum_{0<\xi<\beta}\binom{\beta}{\xi}\Big((\partial_x^\xi r)(\partial_x^{\beta-\xi}\tilde{g}) + (\partial_x^\xi g_{\mathrm{lin}})(\partial_x^{\beta-\xi}\tilde{r})\Big), \\
\tilde{R}_\beta^{\mathrm{lin}} &:= e(\theta)\cdot\nabla_x\big(\tilde{g}\,\partial_x^\beta r_{\mathrm{lin}} + \tilde{r}\,\partial_x^\beta g_{\mathrm{lin}}\big), \qquad S_\beta := e(\theta)\cdot\nabla_x \partial_x^\beta(g_{\mathrm{lin}} r_{\mathrm{lin}}).
\end{aligned}
\tag{3.4}
$$
Because the left-hand side of (3.3) carries the exact full-nonlinear transport operator $a\tilde{Z}_\beta - F\tilde{p}_\beta$ paired with the weights $F$ and $a$ solving $\partial_t F + e\cdot\nabla_x(aF) = \nu\partial_\theta^2 F$ and $\partial_t a = \nabla_x\cdot(a J_F)$ ($J_H := P(eH)$), differentiating $\tilde{E}_7$ cancels shared conservative transport, $\nabla_x\tilde{p}_\beta$, and $J_F$ identically while combining diffusion with $-\frac{1}{2}\int \tilde{W}_\beta^2 \nu\partial_\theta^2 F$ into $-\nu\int F|\partial_\theta\tilde{W}_\beta|^2 = -\nu\tilde{B}_7^2$. This yields the exact energy identity
$$
\frac{d}{dt}\tilde{E}_7 + \nu \tilde{B}_7^2 = \sum_{1\le |\beta|\le 7}\left(\int \tilde{l}_\beta J_{\tilde{Z}_\beta}\cdot\nabla_x a + \int \tilde{W}_\beta \tilde{p}_\beta\, e\cdot\nabla_x F + \int (\tilde{W}_\beta - \tilde{l}_\beta)(\tilde{R}_\beta^{\mathrm{int}} + \tilde{R}_\beta^{\mathrm{lin}} + S_\beta)\right).
\tag{3.5}
$$
We bound every term on the right-hand side of (3.5) via standard Moser/convolution estimates on $\mathbb{T}^2$ (placing the $\ell^2$ weight on the higher frequency and $\ell^1 \hookrightarrow H^2_x$ on the lower frequency):
1. $|\int \tilde{l}_\beta J_{\tilde{Z}_\beta}\cdot\nabla_x a| \le C \|\tilde{g}\|_{H^7}^2 Y_3$.
2. $|\int \tilde{W}_\beta \tilde{p}_\beta\, e\cdot\nabla_x F| \le C \|\tilde{g}\|_{H^7} X_3 \tilde{Y}_7$.
3. In $\tilde{R}_\beta^{\mathrm{int}}$, each proper-subindex term $0 < \xi < \beta$ has at most $8$ derivatives total and between $1$ and $7$ derivatives on each factor, giving
   $$
   \|\tilde{R}_\beta^{\mathrm{int}}\|_{L^2} \le C\Big(\|\tilde{g}\|_{H^7} Y_3 + \|\tilde{g}\|_{H^3} Y_7 + \|g_{\mathrm{lin}}\|_{H^7} \tilde{Y}_3 + \|g_{\mathrm{lin}}\|_{H^3} \tilde{Y}_7\Big).
   $$
4. Expanding the outer $e\cdot\nabla_x$ in $\tilde{R}_\beta^{\mathrm{lin}}$ gives
   $$
   \|\tilde{R}_\beta^{\mathrm{lin}}\|_{L^2} \le C\Big(\|\tilde{g}\|_{H^3} Y_8^{\mathrm{lin}} + \tilde{Y}_3 \|g_{\mathrm{lin}}\|_{H^8}\Big).
   $$
5. Similarly, $\|S_\beta\|_{L^2} \le C\big(\|g_{\mathrm{lin}}\|_{H^8} Y_3^{\mathrm{lin}} + \|g_{\mathrm{lin}}\|_{H^3} Y_8^{\mathrm{lin}}\big)$.

Combining items 1–5 proves (1.12). Integrating (1.12) over $[0, T]$ from $\tilde{g}(0) = 0$ and using $\sup_t \|g_{\mathrm{lin}}(t)\|_{H^8_x L^2_\theta} \le C\delta$ (by $L^2$-stability of $L_k$), $\int_0^\infty Y_8^{\mathrm{lin}}\,dt \le C\delta$ (by Theorem 1 (1.7), since $|k|^8\cdot |k|^{-1}\|g_{0,k}\|_{H^\gamma_\theta} = |k|^7\|g_{0,k}\|_{H^\gamma_\theta} \le \|g_0\|_{H^{7+\gamma}} \le \delta$), $\sup_t X_3 \le R$, and $\int_0^T (Y_7 + \tilde{Y}_7)\,dt \le C R$ yields
$$
\sup_{0\le t\le T} \|\tilde{g}(t)\|_{H^7_x L^2_\theta}^2 + \nu\int_0^T \tilde{B}_7^2\,dt \le C_0\Big(\sup \|\tilde{g}\|_{H^7}^2 R + \sup \|\tilde{g}\|_{H^7}\cdot(R^2 + \delta R + \delta^2)\Big).
$$
By Young's inequality (for $R \ll 1$),
$$
\sup_{0\le t\le T} \|\tilde{g}(t)\|_{H^7_x L^2_\theta} + \left(\nu\int_0^T \tilde{B}_7^2\,dt\right)^{1/2} \le C_1 R^2.
\tag{3.6}
$$

### 3.3. Recovery of Unweighted Angular Dissipation $\nu\int_0^T \|\partial_\theta\tilde{g}\|_{H^7}^2\,dt$

Write $\partial_\theta \tilde{Z}_\beta = F \partial_\theta \tilde{W}_\beta + \tilde{W}_\beta \partial_\theta F$, where $\partial_\theta F = \partial_\theta F_{\mathrm{lin}} + \partial_\theta \tilde{g}$.
1. **Linear $L^\infty_{x,\theta}$ angular gradient bound (1.13):** For each $k \ne 0$, in the rotated variable $\vartheta = \theta - \phi_k$ and scaled time $z = \frac{2}{3}|k|t$, differentiate the free odd equation $\partial_z u_k + i\cos\vartheta\, u_k - \eta_k \partial_\vartheta^2 u_k = 0$ in $\vartheta$ to get $\partial_z u_k' + i\cos\vartheta\, u_k' - \eta_k \partial_\vartheta^2 u_k' = i\sin\vartheta\, u_k$. Because $U_{\eta_k}$ is an $L^\infty_\theta$-contraction, Duhamel gives
   $$
   \|u_k'(z)\|_{L^\infty_\theta} \le \|u_k'(0)\|_{L^\infty_\theta} + \int_0^z \|\sin\vartheta\, u_k(\zeta)\|_{L^\infty_\theta}\,d\zeta.
   $$
   Now check $\|\sin\vartheta\, U_{\eta_k}(\zeta) f\|_{L^\infty_\theta}$ for $0 < \zeta \le D_k$: apply the exact Gaussian integration-by-parts identity of `#3572` Section 1.2 (which uses only translation invariance of the $L^p$ norm, valid identically at $p = \infty$ as at $p = 2$!) to obtain
   $$
   \|\sin\vartheta\, U_{\eta_k}(\zeta) f\|_{L^\infty_\theta} \le C \min\big(1, (\eta_k \zeta^3)^{-1/2}\big)\|f\|_{L^\infty_\theta} \qquad (0 < \zeta \le D_k).
   \tag{3.8}
   $$
   Integrating (3.8) over $\zeta \in [0, D_k]$ gives $\int_0^{D_k} \min(1, (\eta_k\zeta^3)^{-1/2})\,d\zeta \le C T_k = C \eta_k^{-1/3} = C(|k|/\nu)^{1/3}$. Combining with the exponential decay $e^{-\lambda_k t}$ on $[n D_k, (n+1)D_k]$ (and the identical bound for the odd part of $g_{\mathrm{lin},k}$, which has $P=0$, and the even-chain shift $\mathcal{C}_{\eta_k}$, which gains $\eta_k^{1/4}$), we obtain for every $k \ne 0$:
   $$
   \|\partial_\theta g_{\mathrm{lin},k}(t)\|_{L^\infty_\theta} \le C e^{-\lambda_k t}\Big(\|g_{0,k}'\|_{L^\infty_\theta} + \left(\frac{|k|}{\nu}\right)^{1/3}\|g_{0,k}\|_{L^\infty_\theta}\Big).
   $$
   Summing over $k \in \mathbb{Z}^2\setminus\{0\}$ using Sobolev embedding $H^2_\theta \hookrightarrow W^{1,\infty}_\theta$ and Cauchy–Schwarz in $k$ ($\sum_{k\ne 0} |k|^{2/3} |k|^{-6} < \infty$ in 2D!) gives
   $$
   \|\partial_\theta F_{\mathrm{lin}}(t)\|_{L^\infty_{x,\theta}} \le C \nu^{-1/3} e^{-\lambda t} \|g_0\|_{H^5_x H^2_\theta} \le C \nu^{-1/3} e^{-\lambda t} \delta,
   \tag{3.9}
   $$
   and squaring and integrating over $t \in [0,\infty)$ gives $\nu\int_0^\infty \|\partial_\theta F_{\mathrm{lin}}(t)\|_{L^\infty_{x,\theta}}^2\,dt \le C \nu \cdot \nu^{-1/2} \cdot \delta^2 \nu^{-2/3} = C \delta^2 \nu^{-1/6}$, proving (1.13).

2. **Unweighted gradient recovery for $\tilde{g}$:** Let $\tilde{A}_j := \|\partial_\theta \tilde{g}\|_{H^j_x L^2_\theta}$. Using $\partial_\theta \tilde{Z}_\beta = F \partial_\theta \tilde{W}_\beta + \tilde{W}_\beta \partial_\theta F_{\mathrm{lin}} + \tilde{W}_\beta \partial_\theta \tilde{g}$, at each $x$ the 1D Gagliardo–Nirenberg inequality $\|\tilde{W}_\beta(x,\cdot)\|_{L^\infty_\theta}^2 \lesssim \|\tilde{W}_\beta(x,\cdot)\|_{L^2_\theta}^2 + \|\tilde{W}_\beta(x,\cdot)\|_{L^2_\theta}\|\partial_\theta \tilde{W}_\beta(x,\cdot)\|_{L^2_\theta}$ gives
   $$
   \|\tilde{W}_\beta \partial_\theta \tilde{g}\|_{L^2_{x,\theta}}^2 \le \sup_x \|\partial_\theta \tilde{g}(x,\cdot)\|_{L^2_\theta}^2 \int_x \|\tilde{W}_\beta(x,\cdot)\|_{L^\infty_\theta}^2 \le C \tilde{A}_2^2 \big(\|\tilde{g}\|_{H^7}^2 + \|\tilde{g}\|_{H^7}\tilde{B}_7\big),
   $$
   and Young's inequality gives
   $$
   \tilde{A}_7^2 \le C \tilde{B}_7^2 + C\Big(\|\partial_\theta F_{\mathrm{lin}}\|_{L^\infty_{x,\theta}}^2 + \tilde{A}_2^2 + \tilde{A}_2^4\Big)\|\tilde{g}\|_{H^7}^2.
   \tag{3.10}
   $$
   Now we bound $\sup_{0\le t\le T} \tilde{A}_5(t)$ by the exact sliding-$T_\nu$ argument (`#3572` Section 4) applied to $\tilde{U} := \partial_\theta \tilde{g}$: differentiating (1.10) in $\theta$ gives
   $$
   \partial_t \tilde{U} + e\cdot\nabla_x(a\tilde{U}) - \nu\,\partial_\theta^2 \tilde{U} = e'\cdot\nabla_x\big(F_{\mathrm{lin}}\tilde{r} - a\tilde{g} + g_{\mathrm{lin}} r_{\mathrm{lin}}\big) + e\cdot\nabla_x\big((\partial_\theta F_{\mathrm{lin}})\tilde{r} + (\partial_\theta g_{\mathrm{lin}}) r_{\mathrm{lin}}\big).
   $$
   Taking the $H^5_x L^2_\theta$ energy (integrating by parts in $x$ on the undifferentiated transport $a e\cdot\nabla_x \tilde{U}$ and using $\|\partial_\theta F_{\mathrm{lin}}\|_{H^6_x L^2_\theta} \lesssim \nu^{-1/3}\delta$) gives the norm differential inequality
   $$
   \tilde{A}_5' \le C\big(Y_3 + Y_6\big)\tilde{A}_5 + C\big(\|\tilde{g}\|_{H^6} + \nu^{-1/3}\delta (Y_6 + Y_6^{\mathrm{lin}})\big).
   $$
   On $[0, T]$, we also get $\nu\int_0^T \tilde{A}_5^2\,dt \le C R^4$ directly from the unweighted $S$-energy of (1.10) at order 5 (whose linear transport is skew-adjoint and whose nonlinear source pairs as $\int \|\tilde{g}\|_{H^5}\|rg\|_{H^6} \lesssim R^4$!). Therefore, on every interval $[t - T_\nu, t]$ of length $T_\nu = \nu^{-1/3}$ ($t \ge T_\nu$), there is a starting time $t_*$ with $\tilde{A}_5(t_*) \lesssim R^2 / \sqrt{\nu T_\nu} = R^2 \nu^{-1/3}$ (and for $t < T_\nu$ start at $0$ where $\tilde{A}_5(0)=0$). Integrating over $[t_*, t]$ using $\int (Y_3+Y_6)\,ds \lesssim R \ll 1$ and $\int_0^T \nu^{-1/3}\delta(Y_6+Y_6^{\mathrm{lin}})\,ds \lesssim \nu^{-1/3}\delta R$ gives
   $$
   \sup_{0\le t\le T} \tilde{A}_5(t) \le C R^2 \nu^{-1/3}.
   \tag{3.11}
   $$
   Substituting (3.11) and (1.13) into (3.10) and integrating in time:
   $$
   \nu\int_0^T \tilde{A}_7^2\,dt \le C \nu\int_0^T \tilde{B}_7^2\,dt + C\left(\delta^2 \nu^{-1/6} + R^4 + R^8 \nu^{-2/3}\right) \sup_t \|\tilde{g}\|_{H^7}^2 \le C' R^4,
   \tag{3.12}
   $$
   since $\delta \le c_1 \nu^{1/12}$ and $R \ll \nu^{1/12}$. This completes the proof of Theorem 2. $\square$

---

## 4. Proof of Theorem 3 (Unidirectional Coherent Bilinear Operator)

Fix a primitive $n \in \mathbb{Z}^2\setminus\{0\}$ and rotate the angle coordinate once and for all by $\vartheta := \theta - \phi_n$, where $n = |n|(\cos\phi_n,\sin\phi_n)$. Then for **every** wavevector $k = k_1 n$ ($k_1 \in \mathbb{Z}\setminus\{0\}$), $k\cdot e(\theta) = k_1|n|\cos\vartheta$ with the **same** angle $\vartheta$! Absorbing $|n| \ge 1$ into the effective wave numbers $\kappa := k_1 |n|$, $\ell := l_1 |n|$, $\mu := m_1 |n| = \kappa - \ell$ (note that $|\kappa| \ge |k_1|$, $|\ell| \ge |l_1|$, $|\mu| \ge |m_1|$, and ratios like $|\mu|/|\kappa| = |m_1|/|k_1|$ are unchanged), we drop the tilde and write $\kappa, \ell, \mu$ with $|\kappa|,|\ell|,|\mu| \ge 1$.

### 4.1. Single-Frame Decomposition and Exact Cancellation of Hilbert Transforms

Because every mode $k = k_1 n$ shares the same axis $\vartheta = 0$, the **single** map $\mathcal{B} := \mathcal{B}_n : L^2(\mathbb{T}) \to L^2_{\mathrm{odd}}(\mathbb{T})$ from Section 2.1 diagonalizes the even chain for **both** $k$ and $l$ simultaneously, with signed drift $\frac{2}{3}\kappa\cos\vartheta$ and $\frac{2}{3}\ell\cos\vartheta$:
$$
\partial_t u_\kappa + i\frac{2}{3}\kappa\cos\vartheta\, u_\kappa - \nu\,\partial_\vartheta^2 u_\kappa = \nu(2N_{\mathrm{odd}}-I) u_\kappa,
$$
and similarly for $u_\ell(s) = \mathcal{B}(L_l(s) g_{0,l})$ with initial datum $f_l := \mathcal{B} g_{0,l} \in H^1_{\mathrm{odd}}(\mathbb{T})$ (and $\|f_l\|_{H^s} \asymp \|g_{0,l}^{\mathrm{even}}\|_{H^s}$).

Let $v_l(s) := L_l(s) g_{0,l}$. Since $P L_k(\tau)(i\kappa\cos\vartheta\, v_l(s))$ annihilates $v_l^{\mathrm{odd}}(s)$ by parity, applying the exact transport identity (2.5) gives
$$
\mathcal{B}\big(i\kappa\cos\vartheta\, v_l^{\mathrm{even}}(s)\big) = i\kappa\cos\vartheta\, u_\ell(s) + \frac{i\kappa}{2} r_{\mathrm{lin},l}(s)\sin(2\vartheta).
\tag{4.1}
$$
Write $L_k^{\mathrm{even}}(\tau) = U_\kappa(\tau) + \mathcal{C}_\kappa(\tau)$ and $u_\ell(s) = U_\ell(s) f_l + \mathcal{C}_\ell(s) f_l$ in physical time, where $U_\kappa(\tau)$ solves $\partial_\tau + i\frac{2}{3}\kappa\cos\vartheta - \nu\partial_\vartheta^2 = 0$. Substituting (4.1) into (1.14) decomposes $\mathcal{K}_{k,l}^{(\nu)} \psi$ into four terms:
$$
\mathcal{K}_{k,l}^{(\nu)}\psi = \mathcal{K}_{\mathrm{main}}\psi + \mathcal{K}_{\sin 2\vartheta}\psi + \mathcal{K}_{\mathrm{corr},l}\psi + \mathcal{K}_{\mathrm{corr},k}\psi.
\tag{4.2}
$$
We immediately bound the three secondary terms (for both signs of $\kappa\ell$):

1. **The $\sin(2\vartheta)$ term:** For $\sin(2\vartheta) \in C^\infty_{\mathrm{odd}}(\mathbb{T})$, Theorem 1 (1.6)–(1.8) gives $|\kappa|\int_0^\infty e^{\lambda_k\tau}|P L_k(\tau)(\sin(2\vartheta))|\,d\tau \le C$ and $\|(1+|\kappa|\tau)^\alpha e^{\lambda_k\tau} P L_k(\tau)(\sin(2\vartheta))\|_{L^2_\tau} \le C|\kappa|^{-1/2}$. Using $(1+t)^\alpha \lesssim (1+t-s)^\alpha + (1+s)^\alpha$, Young's inequality on $(1+s)^\alpha$, Minkowski on $(1+t-s)^\alpha$, and $\sup_{s\ge 0} |r_{\mathrm{lin},l}(s)| \le \|g_{0,l}\|_{L^2}$ yields
   $$
   \|(1+t)^\alpha w \mathcal{K}_{\sin 2\vartheta}\psi\|_{L^2_t} \le C \|g_{0,l}\|_{L^2} \|(1+s)^\alpha w\psi\|_{L^2_s}.
   \tag{4.3}
   $$
2. **The inner shift $\mathcal{K}_{\mathrm{corr},l}$:** As shown at the end of Section 2.4, for $g_l(\zeta) = \eta_\ell(2N_{\mathrm{odd}}-I)u_\ell(\zeta)$ in scaled time $z_l = \frac{2}{3}|\ell| s$, we have $\int_0^\infty e^{\frac{3}{2}\sigma\zeta/D_l}\|g_l(\zeta)\|_{L^2}\,d\zeta \lesssim \eta_\ell^{1/3}\|f_l\|_{H^1}$ (where $\eta_\ell = \frac{3\nu}{2|\ell|}$), and parabolic smoothing $\|U_\ell(\tau) v\|_{H^\gamma} \lesssim ((\eta_\ell\tau)^{-\gamma/2} + \eta_\ell^{-\gamma/3}) e^{-\sigma\tau/D_l}\|v\|_{L^2}$ together with $\|g_l(\zeta)\|_{L^2} \lesssim \eta_\ell^{2/3}\|f_l\|_{H^1}$ on $\zeta \in [z_l-1, z_l]$ yields
   $$
   \sup_{s\ge 0} e^{\lambda_l s} \|\mathcal{C}_\ell(s) f_l\|_{H^\gamma(\mathbb{T})} \le C \eta_\ell^{\frac{1}{3}-\frac{\gamma}{2}} \|f_l\|_{H^1} = C \left(\frac{\nu}{|\ell|}\right)^{\frac{1}{12}-\frac{3\epsilon}{2}}\|f_l\|_{H^1} \le C\|f_l\|_{H^1}.
   $$
   Applying Theorem 1 (1.6) (on $(1+t-s)^\alpha$) and (1.8) (on $(1+s)^\alpha$) gives
   $$
   \|(1+t)^\alpha w \mathcal{K}_{\mathrm{corr},l}\psi\|_{L^2_t} \le C_\epsilon \|f_l\|_{H^1}\|(1+s)^\alpha w\psi\|_{L^2_s}.
   \tag{4.4}
   $$
3. **The outer shift $\mathcal{K}_{\mathrm{corr},k}$:** By (2.24a) and the unweighted $L^2_z$ bound, for any $v \in L^2_{\mathrm{odd}}(\mathbb{T})$,
   $$
   \|e^{\frac{3}{2}\lambda_k\tau} \langle 2\sin\vartheta, \mathcal{C}_\kappa(\tau)(i\kappa\cos\vartheta\, v)\rangle\|_{L^2_\tau(0,\infty)} \le C |\kappa|^{1/2}\eta_\kappa^{1/4}\|v\|_{L^2} = C (\nu|\kappa|)^{1/4}\|v\|_{L^2}.
   $$
   Hence:
   - By Cauchy–Schwarz against $e^{-\frac{1}{2}\lambda_k\tau}$, its $L^1_\tau$ norm with weight $e^{\lambda_k\tau}$ is $\le C (\nu|\kappa|)^{1/4} (\nu|\kappa|)^{-1/4}\|v\|_{L^2} = C\|v\|_{L^2}$ (exact cancellation!), bounding the $(1+s)^\alpha$ part by $C\|f_l\|_{L^2}\|(1+s)^\alpha w\psi\|_{L^2_s}$.
   - Multiplying by $(1+\tau)^\alpha e^{-\frac{1}{2}\lambda_k\tau} \le C (\nu|\kappa|)^{-\alpha/2}$ gives $L^2_\tau$ norm $\le C(\nu|\kappa|)^{\frac{1}{4}-\frac{\alpha}{2}}\|v\|_{L^2} = C(\nu|\kappa|)^{-\frac{\epsilon}{2}}\|v\|_{L^2} \le C\nu^{-\frac{\epsilon}{2}}\|v\|_{L^2}$, bounding the $(1+t-s)^\alpha$ part by $C_\epsilon\nu^{-\frac{\epsilon}{2}}\|f_l\|_{L^2}\|(1+s)^\alpha w\psi\|_{L^2_s}$!
   Thus
   $$
   \|(1+t)^\alpha w \mathcal{K}_{\mathrm{corr},k}\psi\|_{L^2_t} \le C_\epsilon \nu^{-\frac{\epsilon}{2}} \|f_l\|_{L^2} \|(1+s)^\alpha w\psi\|_{L^2_s}.
   \tag{4.5}
   $$

### 4.2. The Main Coherent Kernel and Exact 2D Rotation Identity

The main operator is $(\mathcal{K}_{\mathrm{main}}\psi)(t) = \int_0^t K_{\kappa,\ell}(t,s)\psi(s)\,ds$ with kernel
$$
K_{\kappa,\ell}(t,s) := \langle 2\sin\vartheta,\ U_\kappa(t-s)\big(i\kappa\cos\vartheta\, U_\ell(s) f_l\big)\rangle = \langle U_\kappa(t-s)^*(2\sin\vartheta),\ i\kappa\cos\vartheta\, U_\ell(s) f_l \rangle.
\tag{4.6}
$$
Writing $\tau = t - s \ge 0$ and using two **independent** Brownian motions $w_1(r) = \sqrt{2\nu} B_1(r)$ on $[0,\tau]$ and $w_2(r) = \sqrt{2\nu} B_2(r)$ on $[0,s]$, the Feynman–Kac formula for $U_\kappa(\tau)^*(2\sin\vartheta)$ and $U_\ell(s) f_l$ gives
$$
K_{\kappa,\ell}(t,s) = i\kappa\,\mathbb{E}_{w_1,w_2}\int_{\mathbb{T}} e^{-i\Phi_{\mathrm{tot}}(t,s,\vartheta)}\,2\sin(\vartheta+w_1(\tau))\cos\vartheta\, f_l(\vartheta+w_2(s))\,\frac{d\vartheta}{2\pi},
\tag{4.7}
$$
where the combined phase satisfies the **exact 2D rotation identity** $e(\vartheta + w) = R(w) e(\vartheta)$:
$$
\Phi_{\mathrm{tot}}(t,s,\vartheta) := \frac{2}{3}\kappa\int_0^\tau \cos(\vartheta+w_1(r))\,dr + \frac{2}{3}\ell\int_0^s \cos(\vartheta+w_2(r))\,dr = \mathbf{V}_w(t,s)\cdot e(\vartheta),
\tag{4.8}
$$
with the random 2D vector
$$
\mathbf{V}_w(t,s) = (V_{w,1}, V_{w,2}) := \frac{2}{3}\kappa\int_0^\tau \begin{pmatrix}\cos w_1(r)\\ -\sin w_1(r)\end{pmatrix}dr + \frac{2}{3}\ell\int_0^s \begin{pmatrix}\cos w_2(r)\\ -\sin w_2(r)\end{pmatrix}dr.
\tag{4.9}
$$
Set the physical time scales $D_k := (\nu|\kappa|)^{-1/2}$, $D_l := (\nu|\ell|)^{-1/2}$, $T_k := \nu^{-1/3}|\kappa|^{-2/3}$, $T_l := \nu^{-1/3}|\ell|^{-2/3}$, $b_k := (\nu/|\kappa|)^{1/4}$, $b_l := (\nu/|\ell|)^{1/4}$.

First, observe how **long $\tau$-slabs** $\tau \in [q D_k, (q+1)D_k]$ ($q \ge 1$) reduce to $\tau \in [0, 2D_k]$: by (2.22) applied to the adjoint $U_\kappa(\tau)^*(2\sin\vartheta)$ (which starts from the $C^\infty$ datum $2\sin\vartheta$!), there is $\tau_q \in [(q-\frac{3}{4})D_k, (q-\frac{1}{2})D_k]$ with $\|U_\kappa(\tau_q)^*(2\sin\vartheta)\|_{H^1} \le C e^{-2\sigma q}$ and $\|U_\kappa(\tau_q)^*(2\sin\vartheta)\|_{L^2} \le C b_k e^{-2\sigma q}$. Since $\tau - \tau_q \in [\frac{1}{2}D_k, \frac{7}{4}D_k]$ has $(1+\tau)/(1+\tau-\tau_q) \le 4q$, every bound proved for $\tau \in [0, 2D_k]$ immediately sums over $q \ge 1$ with exponential factor $e^{-\sigma q}$ (producing the $e^{-\lambda_k \tau}$ decay!).

Second, observe how **long $s$-tails** $s \ge D_l$ are bounded in one line for **both** signs of $\kappa\ell$: for every $s \in [n D_l, (n+1)D_l]$ ($n \ge 1$), by (2.21) at $\gamma = 1$ there exists $s_n \in [(n-\frac{3}{4})D_l, (n-\frac{1}{2})D_l]$ with $\|U_\ell(s_n) f_l\|_{L^2} \le C b_l e^{-2\sigma n}\|f_l\|_{H^1}$ and $\|(U_\ell(s_n) f_l)'\|_{L^2} \le C e^{-2\sigma n}\|f_l\|_{H^1}$. Moreover, differentiating $\partial_s u + i\frac{2}{3}\ell\cos\vartheta\, u - \nu u'' = 0$ in $\vartheta$ and applying (2.9) twice ($\|\sin\vartheta\, u(\sigma)\|_{L^2} \lesssim (\sigma/T_l)^{-3/2}\|u(\sigma/2)\|_{L^2}$) gives for all $s \in [T_l, D_l]$:
$$
\|U_\ell(s) f_l\|_{L^2} \le C\left(\frac{s}{T_l}\right)^{-3/2}\|f_l\|_{H^1}, \qquad \|(U_\ell(s) f_l)'\|_{L^2} \le C\left(\frac{|\ell|}{\nu}\right)^{1/3}\left(\frac{s}{T_l}\right)^{-2}\|f_l\|_{H^1},
\tag{4.10}
$$
and interpolating at $\gamma = \frac{1}{2} + 3\epsilon$ gives for all $s \ge T_l$ (continuously across $s = D_l$, where $(|\ell|/\nu)^{\gamma/3}(D_l/T_l)^{-\frac{3}{2}-\frac{\gamma}{2}} = b_l^{1-\gamma}$!):
$$
\|U_\ell(s) f_l\|_{H^\gamma(\mathbb{T})} \le C e^{-\lambda_l s}\min\left(\left(\frac{|\ell|}{\nu}\right)^{\gamma/3}\left(\frac{s}{T_l}\right)^{-\frac{3}{2}-\frac{\gamma}{2}},\ b_l^{1-\gamma}\text{ for }s\ge D_l\right)\|f_l\|_{H^1}.
\tag{4.11}
$$
In particular, for $s \ge D_l$, $\|U_\ell(s) f_l\|_{H^\gamma} \le C e^{-\lambda_l s} b_l^{1-\gamma}\|f_l\|_{H^1} \le C e^{-\lambda_l s}\|f_l\|_{H^1}$, so Theorem 1 (1.6) and (1.8) immediately bound the entire $s \ge D_l$ contribution by $C_\epsilon \|f_l\|_{H^1}\|(1+s)^\alpha w\psi\|_{L^2_s}$ with **zero $\nu$-loss**!

It therefore suffices to bound $\mathcal{K}_{\mathrm{main}}\psi$ on the finite box $0 \le \tau \le 2 D_k$, $0 \le s \le D_l$.

### 4.3. Case 1: Same Sign ($\kappa\ell > 0$, No Echo)

Without loss of generality assume $\kappa > 0, \ell > 0$.

**Subcase 1a: If $\ell < \frac{1}{2}\kappa$, peel off the inner arc $|\sin\vartheta| \le 120 b_l$.**
Let $\chi_{\mathrm{mid}}(\vartheta)$ be a smooth cutoff equal to $1$ on $|\sin\vartheta| \le 120 b_l$ and supported on $|\sin\vartheta| \le 240 b_l$. Put $f_l^{\mathrm{mid}} := \chi_{\mathrm{mid}} f_l$. Since $f_l(0)=f_l(\pi)=0$ and $\|f_l'\|_{L^\infty} \lesssim \|f_l\|_{H^2}$, we have $\|f_l^{\mathrm{mid}}\|_{L^2} \lesssim b_l^{3/2}\|f_l\|_{H^2}$ and $\|f_l^{\mathrm{mid}}\|_{H^1} \lesssim b_l^{1/2}\|f_l\|_{H^2}$. Differentiating the Feynman–Kac formula for $u_{\mathrm{mid}}(s) := U_\ell(s) f_l^{\mathrm{mid}}$ on $s \in [0, D_l]$ (where $|\sin(\vartheta+w_2(r))| \le (240 + 2 G_2)b_l$ on the support of $f_l^{\mathrm{mid}}(\vartheta+w_2(s))$ and $\ell D_l = b_l^{-2}$) gives
$$
\|\partial_\vartheta u_{\mathrm{mid}}(s)\|_{L^2} \le \|(f_l^{\mathrm{mid}})'\|_{L^2} + C \ell s \cdot b_l \|f_l^{\mathrm{mid}}\|_{L^2} \le C\big(b_l^{1/2} + b_l^{-2}\cdot b_l\cdot b_l^{3/2}\big)\|f_l\|_{H^2} = C b_l^{1/2}\|f_l\|_{H^2}.
$$
Interpolating $L^2$ and $H^1$ at $\gamma = \frac{1}{2}+3\epsilon$ gives $\|u_{\mathrm{mid}}(s)\|_{H^\gamma} \le C b_l^{1-3\epsilon}\|f_l\|_{H^2} \le C\|f_l\|_{H^2}$ for all $s \in [0, D_l]$. Applying Theorem 1 (1.6) and (1.8) bounds the $f_l^{\mathrm{mid}}$ contribution by $C_\epsilon b_l^{1-3\epsilon}\|f_l\|_{H^2}\|(1+s)^\alpha w\psi\|_{L^2_s}$ with **zero $\kappa$-loss and positive power of $\nu$**.

For the remaining piece (either $(1-\chi_{\mathrm{mid}})f_l$ when $\ell < \frac{1}{2}\kappa$, or all of $f_l$ when $\ell \ge \frac{1}{2}\kappa$ since then $b_l \le 2^{1/4} b_k$), every outer dyadic arc $A_a$ has $a \ge 60 \max(b_k, b_l)$.

**Bound on the weighted operator norm via Schur + Minkowski:**
Split the integration domain $0 \le s \le t$ into Region A ($\{t \le 2s\} \cup \{t \le 1\}$, where $\frac{(1+t)^\alpha}{(1+s)^\alpha} \le 2^\alpha$) and Region B ($\{t > \max(1, 2s)\}$, where $\tau = t - s > t/2$).

1. **Fixed-$s$, $\tau$-integral (used for both Region A Schur and Region B Minkowski):**
   Fix $s \in [0, D_l]$ and a path $w_2$ on $[0, s]$. In (4.7), the factor $e^{-i\frac{2}{3}\ell\int_0^s \cos(\vartheta+w_2(r))\,dr}$ is **independent of $\tau$** and has **modulus $1$**, so it drops out of the 1D Plancherel identity (2.16) in $\tau$! Furthermore, because $\kappa > 0$ and $\ell > 0$ have the **same sign**, on every outer arc $A_a$ ($a \ge 60\max(b_k, b_l)$) the $\vartheta$-derivative of the combined phase $\Phi_{\mathrm{tot}}$ satisfies $|\partial_\vartheta \Phi_{\mathrm{tot}}| \ge \frac{1}{2}a(\kappa\tau + \ell s) \ge \frac{1}{2}a\kappa\tau$. Therefore, repeating Steps 1–4 of Section 2.3 verbatim in $\tau \in [0, 2D_k]$ (with the inner region $|\sin\vartheta| \le 120 b_k$ handled by Step 1 when $\ell \ge \frac{1}{2}\kappa$, and already removed when $\ell < \frac{1}{2}\kappa$) yields
   $$
   \left(\int_0^{2D_k} (1 + \kappa\tau)^{2\alpha} |K_{\kappa,\ell}(s+\tau, s)|^2\,d\tau\right)^{1/2} \le C_{\alpha,\gamma} \kappa^{1/2} \|f_l\|_{H^\gamma(\mathbb{T})}.
   \tag{4.12}
   $$
   From (4.12) we get **both** bounds immediately:
   - *(Region A, $t$-Schur integral)* By Cauchy–Schwarz in $\tau$ (since $\alpha > \frac{1}{2}$),
     $$
     \sup_{s \in [0, D_l]} \int_s^{s + 2D_k} |K_{\kappa,\ell}(t,s)|\,dt \le \left(\int_0^\infty (1+\kappa\tau)^{-2\alpha}\,d\tau\right)^{1/2} C_{\alpha,\gamma}\kappa^{1/2}\|f_l\|_{H^\gamma} \le C_\epsilon \|f_l\|_{H^\gamma(\mathbb{T})}.
     \tag{4.13}
     $$
   - *(Region B, Minkowski in $s$)* For $t > \max(1, 2s)$, $\tau = t - s > t/2$, so $1 + t \le 4\tau \le 4\kappa^{-1}(1+\kappa\tau)$. Hence by Minkowski's integral inequality in $s$ and (4.12),
     $$
     \left\|(1+t)^\alpha \int_0^{t/2} |K_{\kappa,\ell}(t,s)|\,|\psi(s)|\,ds\right\|_{L^2_t(1,\infty)} \le C \kappa^{-\alpha} \int_0^{D_l} |\psi(s)| \cdot C_{\alpha,\gamma}\kappa^{1/2}\|f_l\|_{H^\gamma}\,ds
     \le C_\epsilon \kappa^{-\epsilon} \|f_l\|_{H^\gamma} \|(1+s)^\alpha \psi\|_{L^2_s},
     \tag{4.14}
     $$
     where $\kappa^{\frac{1}{2}-\alpha} = \kappa^{-\epsilon} \le 1$ actually gains a negative power of $\kappa$!

2. **Region A, $s$-Schur integral ($\sup_t \int_{t/2}^t |K_{\kappa,\ell}(t,s)|\,ds$, plus $t \le 1$):**
   On the good event $\mathcal{E}_0 := \{\sup_{r\le 2D_k}|w_1(r)| \le \frac{1}{4},\ \sup_{r\le D_l}|w_2(r)| \le \frac{1}{4}\}$ (whose complement has probability $\le 8 e^{-c/\sqrt{\nu}} \ll \nu^{10}$), let $V := |\mathbf{V}_w(t,s)| \ge \frac{1}{3}(\kappa\tau + \ell s)$ and $\alpha_w := \arg\mathbf{V}_w(t,s)$, so $\Phi_{\mathrm{tot}} = V\cos(\vartheta - \alpha_w)$. Because $\mathbf{V}_w$ is a positive-weighted sum (4.9), its angle is a weighted average:
   $$
   |\alpha_w| \le C \frac{\kappa\tau\, G_1\sqrt{\nu\tau} + \ell s\, G_2\sqrt{\nu s}}{\kappa\tau + \ell s}, \qquad |w_1(\tau)| \le \sqrt{2}\,G_1\sqrt{\nu\tau}.
   $$
   Decompose $\sin(\vartheta + w_1(\tau)) = \sin(\vartheta - \alpha_w)\cos(\alpha_w + w_1(\tau)) + \cos(\vartheta - \alpha_w)\sin(\alpha_w + w_1(\tau))$ inside (4.7):
   - **First term ($\sin(\vartheta-\alpha_w)$):** Since $\partial_\vartheta\cos(\vartheta-\alpha_w) = -\sin(\vartheta-\alpha_w)$, the sine factor cancels the phase derivative identically. One integration by parts over $\mathbb{T}$ yields $\le \frac{C}{1+V}\|f_l\|_{H^1}$. When $\ell \ge \frac{1}{2}\kappa$, we have $V \ge \frac{1}{6}\kappa t$ on $s \in [0, t]$, so $\int_0^t \frac{\kappa}{1 + \frac{1}{6}\kappa t}\,ds \le 6$. When $\ell < \frac{1}{2}\kappa$, we have $f_l \in H^2_{\mathrm{odd}}(\mathbb{T})$, so $|f_l(\vartheta)| \le |\sin\vartheta|\|f_l\|_{H^2}$; splitting $\mathbb{T}$ at $|\sin(\vartheta-\alpha_w)| \le V^{-1/2}$ and integrating by parts twice on the outer region yields $\le C\big((1+V)^{-5/4} + (1+V)^{-1/2}(|\alpha_w|+|w_2(s)|)\big)\|f_l\|_{H^2}$, where $\int_0^t \kappa(1+\kappa(t-s)+\ell s)^{-5/4}\,ds \le 4$ for all $\kappa, \ell > 0$!
   - **Second term ($\sin(\alpha_w + w_1(\tau))$):** By van der Corput's lemma ($|\partial_\vartheta^2\Phi_{\mathrm{tot}}| \asymp V$ at the two non-degenerate critical points $\vartheta = \alpha_w, \alpha_w + \pi$), this term is bounded by $C\kappa (1+V)^{-1/2}(|\alpha_w| + |w_1(\tau)|)\|f_l\|_{H^1}$. Integrating over $s \in [0, \min(t, D_l)]$ with $\tau = t - s \le 2 D_k$:
     - For the $w_1$ contribution ($\kappa V^{-1/2}\sqrt{\nu\tau} \le \sqrt{3}\kappa^{1/2}\nu^{1/2}$):
       $$
       \int_0^{2D_k} \kappa^{1/2}\nu^{1/2}\,d\tau = 2\kappa^{1/2}\nu^{1/2}(\nu\kappa)^{-1/2} = 2.
       $$
     - For the $w_2$ contribution inside $|\alpha_w|$: when $\ell \ge \frac{1}{2}\kappa$, $\int_0^{D_l} \kappa(\ell s)^{-1/2}(\nu s)^{1/2}\,ds \le 2\ell^{1/2}\nu^{1/2} D_l = 2$. When $\ell < \frac{1}{2}\kappa$, splitting at $s \le t/2$ and $s \ge t/2$ gives
       $$
       \int_{t/2}^{\min(t, D_l)} \frac{\kappa\,\ell t(\nu t)^{1/2}}{(\kappa(t-s)+\ell t/2)^{3/2}}\,ds \le 4(\ell\nu)^{1/2} D_l = 4,
       $$
       $$
       \int_0^{\min(t/2, D_l)} \frac{\kappa\,\ell\nu^{1/2} s^{3/2}}{(\kappa t/2)^{3/2}}\,ds \le C\left(\frac{\ell}{\kappa}\right)^{1/2}(\ell\nu)^{1/2} D_l \le C.
       $$
     (The same calculation applies to the $w_2(s)$ remainder in the $\ell < \frac{1}{2}\kappa$ case above, since $f_l^{\mathrm{mid}}$ was already removed and $|w_2(s)| \le \sqrt{2} G_2\sqrt{\nu s}$ combines with $V \ge \frac{1}{3}\kappa\tau$ on $s \le t/2$ and $V \ge \frac{1}{3}\ell s$ on $s \ge t/2$ to give $\int_0^{D_l} \kappa V^{-1/2}(\nu s)^{1/2}\,ds$ — or simply using the $s$-average directly via $|\alpha_w| \le C\frac{\kappa\tau\sqrt{\nu\tau} + \ell s\sqrt{\nu s}}{\kappa\tau+\ell s}$ without shifting $\vartheta$, so $w_2(s)$ only enters $|f_l(\vartheta+w_2(s))|$ which needs no vanishing at $0$ when bounded by $V^{-1/2}$!)

Combining (4.13), (4.14), the $s$-Schur bound, and (4.3)–(4.5) proves (1.15a) and (1.15b).

### 4.4. Case 2: Opposite Signs ($\kappa\ell < 0$, Echo Regime)

Without loss of generality assume $\kappa > 0$ and $\ell = -|\ell| < 0$, so $\mu = \kappa - \ell = \kappa + |\ell| > \max(\kappa, |\ell|)$. Set the echo-cutoff parameter
$$
M := \left(\frac{\nu}{|\ell|}\right)^{-1/15}.
\tag{4.15}
$$
Split the $s$-integral in $\mathcal{K}_{\mathrm{main}}\psi$ into $s \in [0, M T_l]$ and $s \in [M T_l, \infty)$.

**Part 2A ($s \ge M T_l$):** By (4.11), for all $s \ge M T_l$ we have
$$
\|U_\ell(s) f_l\|_{H^\gamma(\mathbb{T})} \le C e^{-\lambda_l s} \left(\frac{|\ell|}{\nu}\right)^{\gamma/3} M^{-\frac{3}{2}-\frac{\gamma}{2}} \|f_l\|_{H^1} = C e^{-\lambda_l s} \left(\frac{|\ell|}{\nu}\right)^{\frac{3\gamma - 1}{10}} \|f_l\|_{H^1}.
$$
At $\gamma = \frac{1}{2} + 3\epsilon$, the exponent is $\frac{3\gamma-1}{10} = \frac{1}{20} + \frac{9\epsilon}{10} < \frac{1}{20} + \epsilon$. Applying Theorem 1 (1.6) on $(1+t-s)^\alpha$ and (1.8) on $(1+s)^\alpha$ immediately bounds the $s \ge M T_l$ part by
$$
C_\epsilon \left(\frac{|\ell|}{\nu}\right)^{\frac{1}{20}+\epsilon} \|f_l\|_{H^1} \|(1+s)^\alpha w\psi\|_{L^2_s}.
\tag{4.16}
$$

**Part 2B ($0 \le s \le \min(t, M T_l)$ and $0 \le \tau \le 2 D_k$):**
On $s \le M T_l$, the random phase vector $\mathbf{V}_w(t,s)$ in (4.9) has components
$$
V_{w,1} = \frac{2}{3}\kappa\int_0^\tau \cos w_1(r)\,dr - \frac{2}{3}|\ell|\int_0^s \cos w_2(r)\,dr, \qquad V_{w,2} = -\frac{2}{3}\kappa\int_0^\tau \sin w_1(r)\,dr + \frac{2}{3}|\ell|\int_0^s \sin w_2(r)\,dr.
$$
On the good event $\mathcal{E}_0$ ($\sup |w_1|, \sup |w_2| \le \frac{1}{4}$), notice that the echo center $t_* = t_*(s)$ (where $V_{w,1} = 0$) occurs at $\tau_* \asymp \frac{|\ell|}{\kappa} s$, so $t_* = s + \tau_* \asymp \frac{\kappa + |\ell|}{\kappa} s = \frac{\mu}{\kappa} s$. Therefore:
- On $t \le 4\frac{\mu}{\kappa} s$ (or $t \le 1$): $\frac{(1+t)^\alpha}{(1+s)^\alpha} \le C \left(\frac{\mu}{\kappa}\right)^\alpha$!
- On $t > \max(1, 4\frac{\mu}{\kappa} s)$: $\kappa\tau \ge 3|\ell|s$, so $V_{w,1} \ge \frac{1}{3}\kappa\tau$, and repeating the exact Minkowski bound (4.14) gives $C_\epsilon \kappa^{-\epsilon}\|f_l\|_{H^\gamma}\|(1+s)^\alpha\psi\|_{L^2_s}$!

It remains to bound the unweighted $L^2_s(0, M T_l) \to L^2_t$ norm of $K_{\kappa,\ell}(t,s)$ on $0 \le s \le M T_l$, $0 \le \tau \le 2 D_k$. For fixed paths $w_1, w_2$ on $\mathcal{E}_0$, write $V_{w,1}(t,s) = X_1(\tau) - X_2(s)$, where $X_1(\tau) = \frac{2}{3}\kappa\int_0^\tau \cos w_1(r)\,dr$ has $X_1'(\tau) \in [\frac{1}{2}\kappa, \frac{2}{3}\kappa]$ and $X_2(s) = \frac{2}{3}|\ell|\int_0^s \cos w_2(r)\,dr$ has $X_2'(s) \in [\frac{1}{2}|\ell|, \frac{2}{3}|\ell|]$. Note that $\partial_\tau V_{w,1} \asymp \kappa$ and $\partial_s V_{w,1} = -X_1'(t-s) - X_2'(s) \asymp -(\kappa + |\ell|) = -\mu$. Setting $V := |\mathbf{V}_w(t,s)| = \sqrt{V_{w,1}^2 + V_{w,2}^2}$, decompose $\sin(\vartheta + w_1(\tau)) = \sin(\vartheta - \alpha_w)\cos(\alpha_w + w_1(\tau)) + \cos(\vartheta - \alpha_w)\sin(\alpha_w + w_1(\tau))$:

1. **First term ($\sin(\vartheta-\alpha_w)$):** One integration by parts over $\mathbb{T}$ gives $\frac{C\kappa}{1+V}\|f_l\|_{H^1} \le \frac{C\kappa}{1+|V_{w,1}|}\|f_l\|_{H^1}$. Changing variables $u = V_{w,1}$ in $\tau$ ($du \asymp \kappa\,d\tau$) and in $s$ ($|du| \asymp \mu\,ds$) yields both Schur integrals bounded by
   $$
   C \log\big(2 + \kappa D_k + |\ell| M T_l\big)\|f_l\|_{H^1} \le C \log\big(2 + (\kappa + |\ell|)/\nu\big)\|f_l\|_{H^1}.
   $$
2. **Second term ($\sin(\alpha_w + w_1(\tau))$):** Since $|\sin(\alpha_w + w_1(\tau))| \le \frac{|V_{w,2}|}{V} + |w_1(\tau)|$, van der Corput's lemma bounds this contribution by
   $$
   C\kappa\left(\frac{|V_{w,2}|}{(1 + |V_{w,1}| + |V_{w,2}|)^{3/2}} + \frac{|w_1(\tau)|}{(1 + |V_{w,1}|)^{1/2}}\right)\|f_l\|_{H^1}.
   $$
   - For the $|V_{w,2}|$ piece: using $\int_{-\infty}^\infty \frac{W\,du}{(1 + |u| + W)^{3/2}} \le 4 W^{1/2}$, the Schur integrals in $\tau$ and $s$ are bounded by $C (\sup |V_{w,2}|)^{1/2}$ on the echo zone $\kappa\tau \le 2|\ell|s$:
     - The $w_2$ part of $|V_{w,2}|$ satisfies $|V_{w,2}^{(2)}| \le C G_2 |\ell|s\sqrt{\nu s} \le C G_2 M^{3/2}$, so $(|V_{w,2}^{(2)}|)^{1/2} \le C G_2^{1/2} M^{3/4} = C G_2^{1/2}(|\ell|/\nu)^{1/20}$.
     - The $w_1$ part satisfies $|V_{w,2}^{(1)}| \le C G_1 \kappa\tau\sqrt{\nu\tau}$. On $\kappa\tau \le 2|\ell|s \le 2|\ell| M T_l$, we have $\tau \le 2\frac{|\ell|}{\kappa} M \nu^{-1/3}|\ell|^{-2/3}$, so
       $$
       \big(\kappa\tau\sqrt{\nu\tau}\big)^{1/2} = \kappa^{1/2}\nu^{1/4}\tau^{3/4} \le 2^{3/4}\left(\frac{|\ell|}{\kappa}\right)^{1/4} M^{3/4} = 2^{3/4}\left(\frac{|\ell|}{\kappa}\right)^{1/4}\left(\frac{|\ell|}{\nu}\right)^{1/20}.
       $$
     - Outside the echo zone ($\kappa\tau > 2|\ell|s$), $V_{w,1} \ge \frac{1}{3}\kappa\tau$, so $\kappa\frac{\kappa\tau\sqrt{\nu\tau}}{(\kappa\tau)^{3/2}} = \kappa^{1/2}\nu^{1/2}$, whose integral over $\tau \in [0, 2D_k]$ is $2$.
   - For the $|w_1(\tau)| \le 2 G_1 b_k$ piece: on $\tau \in [0, 2D_k]$ and $s \in [0, M T_l]$, the variable $u = V_{w,1}$ varies over an interval of length at most $2\kappa D_k + |\ell| M T_l$. Hence the $\tau$-Schur integral is $\le C b_k (\kappa D_k)^{1/2} = C$, and the $s$-Schur integral is
     $$
     \le C\frac{\kappa}{\mu} b_k\Big((\kappa D_k)^{1/2} + (|\ell| M T_l)^{1/2}\Big) \le C + C\frac{\kappa^{3/4}|\ell|^{1/6}}{\kappa+|\ell|}\nu^{1/12} M^{1/2} \le C\left(\frac{|\ell|}{\nu}\right)^{1/20}.
     $$

Taking expectations over $G_1, G_2$, absorbing $\log(2 + (\kappa+|\ell|)/\nu) \le C_\epsilon\big((|\ell|/\nu)^{\epsilon/2} + (\mu/\kappa)^{\epsilon/2}\big)$, and noting $\left(\frac{\mu}{\kappa}\right)^\alpha \left(\frac{|\ell|}{\kappa}\right)^{1/4} \le \left(\frac{\mu}{\kappa}\right)^{\alpha+\frac{1}{4}}$ (together with (4.16) and (4.3)–(4.5)) yields (1.16).

### 4.5. Proof of (1.17) (Pointwise $L^\infty_t$ Bound at Low Frequency)

For fixed $t \in [0, T]$, split $\int_0^t$ into the region $\{s \ge t/2\} \cup \{t \le 4\frac{\mu}{\kappa} s\}$ and its complement $\{s < \min(t/2, \frac{\kappa}{4\mu} t)\}$:
- On $\{s \ge t/2\} \cup \{t \le 4\frac{\mu}{\kappa} s\}$: $(1+t)^\alpha \le C(\frac{\mu}{\kappa})^\alpha (1+s)^\alpha$, so pulling out $\sup_s (1+s)^\alpha w(s)|\psi(s)|$ leaves the exact $s$-Schur integral $\int_0^t |K_{\kappa,\ell}(t,s)|\,ds \le C_\epsilon\left(\frac{|\kappa|+|\ell|}{\nu}\right)^{\frac{1}{20}+\epsilon}\|f_l\|_{H^2}$ established in Sections 4.3–4.4 (plus (4.16) on $s \ge M T_l$ via (1.9) and (4.11)).
- On $\{s < \min(t/2, \frac{\kappa}{4\mu} t)\}$: we have $\tau \ge t/2$ and $V \ge \frac{1}{3}\kappa t$, so the two-IBP bound for $f_l \in H^2_{\mathrm{odd}}(\mathbb{T})$ gives $|K_{\kappa,\ell}(t,s)| \le C\kappa(1+\kappa t)^{-5/4}\|f_l\|_{H^2} + C\kappa(\kappa t)^{-1/2}(|\alpha_w|+|w_1(\tau)|)\|f_l\|_{H^1}$. Multiplying by $(1+t)^\alpha$ and integrating $|\psi(s)|$ over $s \in [0, t/2]$ using $\int_0^{t/2}|\psi(s)|\,ds \le \min\big(t^{1/2}\|\psi\|_{L^2},\, C_\epsilon\|(1+s)^\alpha\psi\|_{L^2}\big)$ bounds both terms by $C_\epsilon (|\kappa|+|\ell|)^{1/2}\|f_l\|_{H^2}\|(1+s)^\alpha\psi\|_{L^2_s}$ (on $\tau \le 2D_k$, $(1+t)^\alpha \kappa(\kappa t)^{-1/2}(\nu t)^{1/2} \le (\nu\kappa)^{\frac{1}{2}-\frac{\alpha}{2}} \le 1$).

Combining both regions with the secondary terms (4.3)–(4.5) yields (1.17) and completes Theorem 3. $\square$

---

## 5. Proof of Theorem 4 (Nonlinear Bootstrap at $\delta \le c_\epsilon \nu^{\frac{1}{8}+\epsilon}$)

Fix $\epsilon \in (0, \frac{1}{40})$, set $\alpha := \frac{1}{2}+\epsilon$, $\gamma := \frac{1}{2}+3\epsilon$, $\lambda := c_0\sqrt{\nu}$, $w(t) := e^{\lambda t}$, and fix a primitive $n \in \mathbb{Z}^2\setminus\{0\}$. For unidirectional data $g_0(x,\theta) = \tilde{g}_0(n\cdot x,\theta)$, the PDE (1.1) preserves the unidirectional subspace (by uniqueness of smooth solutions, Section 6), so every nonzero Fourier mode has $k = k_1 n$ ($k_1 \in \mathbb{Z}\setminus\{0\}$).

### 5.1. Bootstrap Hypothesis

Let $R := M_0 \delta$ and $M_1 \ge 1$ be fixed large constants (chosen below, independent of $\nu, n, \delta$) and assume $\delta \le c_\epsilon \nu^{\frac{1}{8}+\epsilon}$ with $c_\epsilon$ sufficiently small. On a maximal interval $[0, T]$ of smooth existence on which the following four bounds hold:
$$
\begin{aligned}
\text{(H1)} &\quad \sup_{0\le t\le T} X_7(t) \le R, \qquad \sup_{0\le t\le T} |g(t)| \le \frac{1}{12}, \\
\text{(H2)} &\quad \sup_{0\le t\le T} w(t) X_6(t) \le R, \\
\text{(H3)} &\quad \sup_{0\le t\le T} \|\tilde{g}(t)\|_{H^7_x L^2_\theta} \le M_1 R^2, \\
\text{(H4)} &\quad \|(1+t)^\alpha w(t) Y_7(t)\|_{L^2_t(0,T)} \le R, \qquad \sup_{0\le t\le T} (1+t)^\alpha w(t) Y_1(t) \le R,
\end{aligned}
\tag{5.1}
$$
we show that each bound improves strictly (to $\le \frac{1}{2} R$, $\le \frac{1}{2} M_1 R^2$, and $|g| \le \frac{1}{24}$). Note immediately from (H4) and Cauchy–Schwarz in $t$ (since $\alpha = \frac{1}{2}+\epsilon > \frac{1}{2}$):
$$
\int_0^T w(t) Y_7(t)\,dt \le \left(\int_0^\infty (1+t)^{-2\alpha}\,dt\right)^{1/2} \|(1+t)^\alpha w Y_7\|_{L^2_t(0,T)} \le C_\epsilon R.
\tag{5.2}
$$
Also note that for unidirectional data in 1D, Sobolev embedding gives $\|h\|_{L^\infty_x} \le C\|h\|_{H^1_x}$, so $d_j := \sum_{k\ne 0} |k|^j |r_k| \le C Y_{j+1}$, and in particular $\int_0^T w(t) d_6(t)\,dt \le C_\epsilon R$.

### 5.2. Closing (H1), (H2), and (H3) with Zero $\nu$-Loss

1. **Closing (H1):** Applying the exact full-nonlinear quotient energy $E_7 = \sum_{1\le |\beta|\le 7}\frac{1}{2}(\int Z_\beta^2/F - \int p_\beta^2/a)$ (`#3572` eq. (8) at order 7) gives
   $$
   \frac{d}{dt} E_7 + \nu B_7^2 \le C\big(X_7^2 Y_2 + X_7 X_2 Y_7\big).
   $$
   Integrating over $[0, T]$ using (H1) and (5.2):
   $$
   \sup_{0\le t\le T} X_7(t)^2 + \nu\int_0^T B_7^2\,dt \le C\Big(\delta^2 + R^2 \int_0^T Y_7\,dt\Big) \le C\big(\delta^2 + C_\epsilon R^3\big) \le \frac{1}{4} R^2,
   \tag{5.3}
   $$
   for $M_0$ large and $R$ small. Furthermore, the maximum principle for $H(t,\theta) := \|g(t,\cdot,\theta)\|_{H^2_x}^2$ (`#3572` eq. (13)) gives $(\partial_t - \nu\partial_\theta^2) H \le C Y_4 (H + \sqrt{H})$, so $\sup_{t,x,\theta}|g| \le C(\delta + R\int_0^T Y_4\,dt) \le C(\delta + R^2) < \frac{1}{24}$.

2. **Closing (H2):** By Duhamel for (1.2) on each mode $k \ne 0$, using $\|L_k(t-s)\|_{L^2_\theta\to L^2_\theta} \le C e^{-2\lambda(t-s)}$:
   $$
   w(t) X_6(t) \le C\delta + C \int_0^t e^{-\lambda(t-s)} w(s)\|r g\|_{H^7_x L^2_\theta}\,ds \le C\delta + C\int_0^T w(s)\big(X_7 Y_2 + X_2 Y_7\big)\,ds.
   $$
   By (H1) and (5.2), $\int_0^T w(s)(X_7 Y_2 + X_2 Y_7)\,ds \le C R \int_0^T w Y_7\,ds \le C_\epsilon R^2$, so
   $$
   \sup_{0\le t\le T} w(t) X_6(t) \le C\delta + C_\epsilon R^2 \le \frac{1}{2} R.
   \tag{5.4}
   $$

3. **Closing (H3) and angular remainder bounds:** Since $\delta \le c_\epsilon \nu^{\frac{1}{8}+\epsilon} \ll \nu^{1/12}$, Theorem 2 (eqs. (3.6), (3.11), (3.12)) applies with zero $\nu$-loss and gives
   $$
   \sup_{0\le t\le T} \|\tilde{g}(t)\|_{H^7_x L^2_\theta} \le C_1 R^2 \le \frac{1}{2} M_1 R^2,
   \tag{5.5a}
   $$
   $$
   \left(\nu\int_0^T \|\partial_\theta \tilde{g}\|_{H^7_x L^2_\theta}^2\,dt\right)^{1/2} \le C_2 R^2, \qquad \sup_{0\le t\le T} \|\partial_\theta \tilde{g}(t)\|_{H^5_x L^2_\theta} \le C_2 R^2 \nu^{-1/3},
   \tag{5.5b}
   $$
   once we set $M_1 := 2 C_1$. Decomposing $\|v\|_{H^\gamma(\mathbb{T})} \le \|v\|_{L^2(\mathbb{T})} + \|v\|_{\dot{H}^\gamma(\mathbb{T})}$ with $\|v\|_{\dot{H}^\gamma(\mathbb{T})} \le \|v\|_{L^2(\mathbb{T})}^{1-\gamma}\|\partial_\theta v\|_{L^2(\mathbb{T})}^\gamma$, (5.5a)–(5.5b) yield the mixed space-time interpolation bounds
   $$
   \|\tilde{g}\|_{L^{2/\gamma}_t(0,T; H^7_x \dot{H}^\gamma_\theta)} \le (M_1 R^2)^{1-\gamma}(C_2 R^2 \nu^{-1/2})^\gamma \le C R^2 \nu^{-\gamma/2},
   \tag{5.6a}
   $$
   $$
   \sup_{0\le t\le T} \|\tilde{g}(t)\|_{H^5_x H^\gamma_\theta} \le C R^2 \nu^{-\gamma/3}, \qquad \sup_{0\le t\le T} \|\tilde{g}(t)\|_{H^5_x H^{3/4}_\theta} \le C R^2 \nu^{-1/4}.
   \tag{5.6b}
   $$
   In parallel, interpolating the $L^1_s$ bound (5.2) and the $L^\infty_s$ bound in (H4) gives, for every $q \in [1, \infty]$,
   $$
   \|w Y_1\|_{L^q_s(0,T)} \le \|w Y_1\|_{L^1_s}^{1/q}\|w Y_1\|_{L^\infty_s}^{1-1/q} \le C_\epsilon R,
   \tag{5.7}
   $$
   and interpolating the $L^2_s$ and $L^\infty_s$ bounds in (H4) gives, at $q_2 = \frac{2}{1-\gamma} > 2$,
   $$
   \|(1+s)^\alpha w Y_1\|_{L^{\frac{2}{1-\gamma}}_s(0,T)} \le \|(1+s)^\alpha w Y_1\|_{L^2_s}^{1-\gamma}\|(1+s)^\alpha w Y_1\|_{L^\infty_s}^\gamma \le R.
   \tag{5.8}
   $$

### 5.3. Closing (H4): Weighted $L^2_t$ Estimate for $Y_7$ and Pointwise Bound for $Y_1$

Take the projection $P$ of the Duhamel formula for (1.2) on each mode $k = k_1 n \ne 0$, and split $g = g_{\mathrm{lin}} + \tilde{g}$ inside the nonlinear flux $gr$:
$$
r_k(t) = P L_k(t) g_{0,k} + \underbrace{\sum_{l+m=k} \big(\mathcal{K}_{k,l}^{(\nu)} r_m\big)(t)}_{\text{Term I (coherent } g_{\mathrm{lin}} r\text{)}} + \underbrace{\int_0^t P L_k(t-s)\big(i(k\cdot e(\theta)) (\tilde{g} r)_k(s)\big)\,ds}_{\text{Term II (remainder } \tilde{g} r\text{)}}.
\tag{5.9}
$$

#### A. Closing $\|(1+t)^\alpha w(t) Y_7(t)\|_{L^2_t(0,T)}$

1. **Linear term:** By Theorem 1 (1.6),
   $$
   \left(\sum_{k\ne 0} |k|^{14}\int_0^\infty (1+t)^{2\alpha} w(t)^2 |P L_k(t) g_{0,k}|^2\,dt\right)^{1/2} \le C_\epsilon \left(\sum_{k\ne 0} |k|^{14 - 2\alpha - 1} \|g_{0,k}\|_{H^\gamma_\theta}^2\right)^{1/2} \le C_\epsilon \|g_0\|_{H^{7+\gamma}} \le C_\epsilon \delta.
   \tag{5.10}
   $$
   *(Since $|k|^{14}(1+t)^{2\alpha} \le |k|^{14 - 2\alpha}(1+|k|t)^{2\alpha}$ and $14 - 2\alpha - 1 = 12 - 2\epsilon < 14$.)*

2. **Term I (coherent $g_{\mathrm{lin}} r$):** Multiply by $|k|^7$, take $\ell^2_k L^2_t((1+t)^{2\alpha} w^2 dt)$, and split the convolution sum $l + m = k$ ($k_1 = l_1 + m_1$) into three cases:
   - **Case 1a ($k_1 l_1 > 0$ and $|l_1| \ge \frac{1}{2}|k_1|$):** $|k_1|^7 \le 2^7 |l_1|^7$. By Theorem 3 (1.15a) and Young's convolution in $k_1$ ($\ell^2$ on $l_1$, $\ell^1$ on $m_1$, using $\sum_{m_1\ne 0} |m_1|^{-7} \le C$):
     $$
     \le C_\epsilon \nu^{-\frac{\epsilon}{2}} \left(\sum_{l_1\ne 0} |l_1|^{14} \|g_{0,l}\|_{H^1_\theta}^2\right)^{1/2} \sum_{m_1\ne 0} \|(1+s)^\alpha w r_m\|_{L^2_s} \le C_\epsilon \nu^{-\frac{\epsilon}{2}} \|g_0\|_{H^8} \|(1+s)^\alpha w Y_7\|_{L^2_s} \le C_\epsilon \nu^{-\frac{\epsilon}{2}} \delta R.
     $$
   - **Case 1b ($k_1 l_1 > 0$ and $|l_1| < \frac{1}{2}|k_1|$):** $|m_1| \ge \frac{1}{2}|k_1|$, so $|k_1|^7 \le 2^7 |m_1|^7$. By Theorem 3 (1.15b) and Young's convolution ($\ell^1$ on $l_1$, $\ell^2$ on $m_1$):
     $$
     \le C_\epsilon \nu^{-\frac{\epsilon}{2}} \left(\sum_{l_1\ne 0} \|g_{0,l}\|_{H^2_\theta}\right) \|(1+s)^\alpha w Y_7\|_{L^2_s} \le C_\epsilon \nu^{-\frac{\epsilon}{2}} \|g_0\|_{H^8} R = C_\epsilon \nu^{-\frac{\epsilon}{2}} \delta R.
     $$
   - **Case 2 ($k_1 l_1 < 0$):** $|m_1| = |k_1| + |l_1| > \max(|k_1|, |l_1|)$. By Theorem 3 (1.16) (with the unified factor $(|m_1|/|k_1|)^{\alpha+1/4}$), notice that $|k_1|^7 (|m_1|/|k_1|)^{\alpha+1/4} = |k_1|^{7-\alpha-1/4} |m_1|^{\alpha+1/4} \le |m_1|^7$! Therefore by Young's convolution ($\ell^1$ on $l_1$, $\ell^2$ on $m_1$, noting $\sum_{l_1\ne 0} |l_1|^{\frac{1}{20}+\epsilon}\|g_{0,l}\|_{H^1_\theta} \le C\|g_0\|_{H^8}$):
     $$
     \le C_\epsilon \nu^{-\frac{1}{20}-\epsilon} \left(\sum_{l_1\ne 0} |l_1|^{\frac{1}{20}+\epsilon} \|g_{0,l}\|_{H^1_\theta}\right) \|(1+s)^\alpha w Y_7\|_{L^2_s} \le C_\epsilon \nu^{-\frac{1}{20}-\epsilon} \delta R.
     $$
   Collecting all three cases,
   $$
   \|\text{Term I}\|_{L^2_t((1+t)^{2\alpha} w^2; H^7_x)} \le C_\epsilon \nu^{-\frac{1}{20}-\epsilon} \delta R.
   \tag{5.11}
   $$
   Since $\delta \le c_\epsilon \nu^{\frac{1}{8}+\epsilon} \ll \nu^{\frac{1}{20}+\epsilon}$, we have $C_\epsilon \nu^{-\frac{1}{20}-\epsilon}\delta R \ll R$ with massive room to spare!

3. **Term II (remainder $\tilde{g} r$):** Split $(1+t)^\alpha \le 2^\alpha\big((1+t-s)^\alpha + (1+s)^\alpha\big)$ inside Term II:
   - **Part II-1 ($(1+t-s)^\alpha$):** Apply Minkowski's inequality in $s$ and Theorem 1 (1.6) (noting $|k|^7 (1+t-s)^\alpha \cdot |k|^{-1/2} \|i(k\cdot e)(\tilde{g} r)_k\|_{H^\gamma_\theta} \le C |k|^{7+\frac{1}{2}-\alpha} \|(\tilde{g} r)_k\|_{H^\gamma_\theta} = C |k|^{7-\epsilon}\|(\tilde{g} r)_k\|_{H^\gamma_\theta} \le C |k|^7 \|(\tilde{g} r)_k\|_{H^\gamma_\theta}$!):
     $$
     \left\| \int_0^t (1+t-s)^\alpha e^{\lambda(t-s)} P L_k(t-s)(i k\cdot e\, w(s)(\tilde{g} r)_k(s))\,ds \right\|_{\ell^2_k(|k|^{14}) L^2_t} \le C_\epsilon \int_0^T w(s) \|\tilde{g}(s) r(s)\|_{H^7_x H^\gamma_\theta}\,ds.
     $$
     By the product rule in $H^7_x$ (using $H^1_x \hookrightarrow L^\infty_x$ in 1D),
     $$
     \|\tilde{g} r\|_{H^7_x H^\gamma_\theta} \le C\Big(\|\tilde{g}\|_{H^7_x H^\gamma_\theta} Y_1 + \|\tilde{g}\|_{H^1_x H^\gamma_\theta} Y_7\Big).
     $$
     Using (5.6a)–(5.6b), (5.7), and (5.2):
     - $\int_0^T \|\tilde{g}\|_{H^7_x L^2_\theta} w Y_1\,ds \le C_\epsilon M_1 R^3$,
     - $\int_0^T \|\tilde{g}\|_{H^7_x \dot{H}^\gamma_\theta} w Y_1\,ds \le \|\tilde{g}\|_{L^{2/\gamma}_s H^7_x \dot{H}^\gamma_\theta} \|w Y_1\|_{L^{\frac{2}{2-\gamma}}_s} \le C_\epsilon R^3 \nu^{-\gamma/2}$,
     - $\int_0^T \|\tilde{g}\|_{H^1_x H^\gamma_\theta} w Y_7\,ds \le C R^2 \nu^{-\gamma/3} \cdot C_\epsilon R = C_\epsilon R^3 \nu^{-\gamma/3}$.
     Thus Part II-1 is bounded by $C_\epsilon R^3 \nu^{-\gamma/2} = C_\epsilon R^3 \nu^{-\frac{1}{4}-\frac{3\epsilon}{2}}$!

   - **Part II-2 ($(1+s)^\alpha$):** Apply Theorem 1 (1.8) (zero-derivative-loss Plancherel convolution bound!) on each mode $k$, square, and sum with $|k|^{14}$:
     $$
     \left\| e^{\lambda t}\int_0^t P L_k(t-s)\big(i k\cdot e\, (1+s)^\alpha r(s)\tilde{g}(s)\big)_k\,ds \right\|_{\ell^2_k(|k|^{14}) L^2_t} \le C_\epsilon \left\| (1+s)^\alpha w(s) \|\tilde{g}(s) r(s)\|_{H^7_x H^\gamma_\theta} \right\|_{L^2_s(0,T)}.
     $$
     Expand $\|\tilde{g} r\|_{H^7_x H^\gamma_\theta} \le C\big(\|\tilde{g}\|_{H^7_x H^\gamma_\theta} Y_1 + \|\tilde{g}\|_{H^1_x H^\gamma_\theta} Y_7\big)$:
     - Low-high: $\left(\sup_s \|\tilde{g}\|_{H^1_x H^\gamma_\theta}\right) \|(1+s)^\alpha w Y_7\|_{L^2_s} \le C R^2 \nu^{-\gamma/3} \cdot R = C R^3 \nu^{-\gamma/3}$!
     - High-low ($L^2_\theta$ part): $\left(\sup_s \|\tilde{g}\|_{H^7_x L^2_\theta}\right)\|(1+s)^\alpha w Y_1\|_{L^2_s} \le M_1 R^3$!
     - High-low ($\dot{H}^\gamma_\theta$ part): by Hölder's inequality with (5.6a) and (5.8),
       $$
       \left\| \|\tilde{g}\|_{H^7_x \dot{H}^\gamma_\theta} \cdot (1+s)^\alpha w Y_1 \right\|_{L^2_s} \le \|\tilde{g}\|_{L^{2/\gamma}_s H^7_x \dot{H}^\gamma_\theta} \|(1+s)^\alpha w Y_1\|_{L^{\frac{2}{1-\gamma}}_s} \le C R^3 \nu^{-\gamma/2}!!
       $$

   Combining (5.10), (5.11), and Parts II-1 and II-2 gives
   $$
   \|(1+t)^\alpha w Y_7\|_{L^2_t(0,T)} \le C_\epsilon \delta + C_\epsilon \nu^{-\frac{1}{20}-\epsilon}\delta R + C_\epsilon R^3 \nu^{-\frac{1}{4}-\frac{3\epsilon}{2}}.
   \tag{5.12}
   $$
   Look at the **critical threshold** in (5.12):
   $$
   C_\epsilon R^3 \nu^{-\frac{1}{4}-\frac{3\epsilon}{2}} \ll R \iff R^2 \ll \nu^{\frac{1}{4}+\frac{3\epsilon}{2}} \iff R \ll \nu^{\frac{1}{8}+\frac{3\epsilon}{4}}!
   $$
   Since $R = M_0 \delta \le M_0 c_\epsilon \nu^{\frac{1}{8}+\epsilon} \ll \nu^{\frac{1}{8}+\frac{3\epsilon}{4}}$, (5.12) closes strictly to $\le \frac{1}{2} R$!

#### B. Closing $\sup_{0\le t\le T} (1+t)^\alpha w(t) Y_1(t)$

In (5.9), take the $H^1_x$ norm (note $Y_1^2 = \sum_{k\ne 0} (1+|k|^2)|r_k|^2$, and by (H4) we have $|r_m(s)| \le |m|^{-1} Y_1(s)$):
1. **Linear term:** For $g_{0,k} \in H^2(\mathbb{T})$, integrating by parts twice in $\phi$ on $|\sin\phi| \ge \max(60 b, (1+z)^{-1/2})$ in (2.11) (and using the same split for $\mathcal{C}_\eta$ as in Section 2.5) gives $|P L_k(t) g_{0,k}| \le C e^{-\lambda_k t} (1+|k|t)^{-1}\|g_{0,k}\|_{H^2(\mathbb{T})}$ with no logarithmic factor. Since $\alpha < 1$,
   $$
   \sup_{t\ge 0} (1+t)^\alpha w(t) Y_1^{\mathrm{lin}}(t) \le C \|g_0\|_{H^2_x H^2_\theta} \le C \delta.
   $$
2. **Term I:** By Theorem 3 (1.17) and Cauchy–Schwarz in $k, l, m$ (using $\|g_{0,l}\|_{H^2_\theta} \le |l|^{-6}\delta$ and $|k| \le |l| + |m|$):
   $$
   \sup_{0\le t\le T} (1+t)^\alpha w(t) \|\text{Term I}\|_{H^1_x} \le C_\epsilon \nu^{-\frac{1}{20}-\epsilon} \delta R \ll R.
   $$
3. **Term II:** By Theorem 1 (1.9) applied to $(\tilde{g} r)_k(s)$ (using $\log(2+|k|/\nu) \le C_\epsilon (|k|/\nu)^{\epsilon/2}$ and $\|(\tilde{g} r)(s)\|_{H^3_x H^{3/4}_\theta} \le C \|\tilde{g}(s)\|_{H^3_x H^{3/4}_\theta} Y_3(s)$):
   $$
   (1+t)^\alpha w(t) \|\text{Term II}(t)\|_{H^1_x} \le C_\epsilon \nu^{-\frac{\epsilon}{2}} \int_0^t \frac{(1+t)^\alpha}{(1+t-s)^{3/4}} \|\tilde{g}(s)\|_{H^3_x H^{3/4}_\theta} w(s) Y_3(s)\,ds.
   $$
   Use $(1+t)^\alpha \lesssim (1+t-s)^\alpha + (1+s)^\alpha$ and $\sup_s \|\tilde{g}(s)\|_{H^3_x H^{3/4}_\theta} \le C R^2 \nu^{-1/4}$ from (5.6b)!
   - For $(1+t-s)^\alpha$: $\frac{(1+t-s)^\alpha}{(1+t-s)^{3/4}} \le 1$ (since $\alpha < \frac{3}{4}$), leaving $\int_0^T w Y_3\,ds \le C_\epsilon R$!
   - For $(1+s)^\alpha$: apply Cauchy–Schwarz in $s$ using $\|(1+t-s)^{-3/4}\|_{L^2(0,t)} \le C$ (since $\frac{3}{2} > 1$!) and $\|(1+s)^\alpha w Y_3\|_{L^2_s} \le R$!
   Thus
   $$
   \sup_{0\le t\le T} (1+t)^\alpha w(t) \|\text{Term II}(t)\|_{H^1_x} \le C_\epsilon R^3 \nu^{-\frac{1}{4}-\frac{\epsilon}{2}} \ll R \qquad\left(\text{since } R \le M_0 c_\epsilon \nu^{\frac{1}{8}+\epsilon}\right).
   \tag{5.13}
   $$
Hence both parts of (H4) improve strictly to $\le \frac{1}{2} R$, closing the entire bootstrap!

---

## 6. Local Existence, Uniqueness, Positivity, and Global Continuation

To ensure the a priori bootstrap of Section 5 produces the stated unique global smooth positive solution on $[0,\infty) \times \mathbb{T}^2 \times \mathbb{T}$, we follow the standard vanishing-spatial-viscosity construction (`#3572` Section 6):

1. **Regularized problem ($\kappa\Delta_x F$, $0 < \kappa \le 1$):** Add $\kappa\Delta_x F$ to the right-hand side of (1.1). For fixed $\nu, \kappa > 0$, the Duhamel heat integral equation is a contraction on a short interval in $C_t H^8(\mathbb{T}^2\times\mathbb{T})$, preserves smoothness ($H^m$ for every $m \ge 8$ by Moser product estimates) and the zero spatial mean (1.3), and preserves unidirectional symmetry $F(t,x,\theta) = \tilde{F}(t, n\cdot x, \theta)$ by uniqueness.
2. **Uniform-in-$\kappa$ local existence:** On the regularized equation, the order-$m$ spatial quotient energy $E_m$ ($m \ge 8$) receives the extra viscosity term $-\kappa\sum_{1\le|\beta|\le m}(\int F|\nabla_x(Z_\beta/F)|^2 - \int a|\nabla_x(p_\beta/a)|^2)$, whose leading part is negative coercive and whose lower terms are bounded above by $C\kappa\|\nabla_x F\|_\infty^2\|Z_\beta\|_{L^2}^2$. Combined with the scalar maximum principle for $(\partial_t + a e\cdot\nabla_x - \kappa\Delta_x - \nu\partial_\theta^2) F = F e\cdot\nabla_x r$ (controlling $\|g\|_\infty$ and $\|\nabla_x F\|_\infty$), Gronwall yields a common lifespan $T_{\mathrm{loc}} > 0$ depending only on $X_8(0)$ and $\|\nabla_x F(0)\|_\infty$, uniform in $\kappa \in (0, 1]$, on which all $H^p_x H^j_\theta$ norms remain uniformly bounded by induction on $j$ (differentiating the scalar equation $j$ times in $\theta$). Passing to $\kappa \downarrow 0$ via Sobolev embedding and diagonal extraction gives a local smooth solution of (1.1).
3. **Uniqueness:** For any two smooth solutions $F_1, F_2$ with the same initial datum, let $Z = F_1 - F_2$ and let $F = \frac{1}{2}(F_1 + F_2)$ be their midpoint. The flux difference is **identically** $e(\theta)(a Z - F PZ)$ evaluated at the midpoint $(F, a=1-PF)$! Applying the quotient energy $\frac{1}{2}(\int Z^2/F - \int (PZ)^2/a)$ cancels $\nabla_x(PZ)$ identically, and Gronwall gives $Z \equiv 0$ while $|F - \frac{1}{3}| \le \frac{1}{12}$, hence globally by continuity.
4. **Global continuation, positivity, and density cap:** Since the bootstrap (5.1) holds strictly at $t = 0$ (where $\tilde{g}(0) = 0$) and improves strictly on every interval $[0, T]$ of smooth existence, it persists throughout the maximal interval $[0, T_{\max})$. On $[0, T_{\max})$, $|g| \le \frac{1}{24}$ gives strict positivity $F \ge \frac{1}{3} - \frac{1}{24} = \frac{7}{24} > 0$ and the density cap $PF \le \frac{1}{3} + \frac{1}{24} = \frac{3}{8} < \frac{1}{2}$. Moreover, the order-8 spatial energy $E_8' \le C(Y_2 + X_2) E_8$ (with $\int_0^{T_{\max}} Y_2\,dt \le C_\epsilon R$ and $X_2 \le R$) and the scalar gradient bound keep $X_8(t)$ and $\|\nabla_x F(t)\|_\infty$ finite on every finite subinterval $[0, T] \subset [0, T_{\max})$. Hence $T_{\max} = \infty$, completing the proof of Theorem 4. $\square$

---

## 7. Numerical Diagnostics and Open Path to Full 2D and Fixed Radius

To cross-check both our proved bounds and the outlook for the remaining open parts of PC-90392, we performed independent numerical experiments (details in `log.md`):

1. **Linear weighted $L^2_t$ SVD check (Theorem 1):** Exact singular-value decomposition of the discrete linear map $H^\gamma(\mathbb{T}) \to L^2((1+z)^{2\alpha} e^{2\sigma z/D}\,dz)$ for $\eta \in [10^{-4}, 10^{-2}]$ confirms uniform boundedness and actually mild decrease as $\eta \downarrow 0$ (at $(\alpha,\gamma) = (0.55, 0.65)$, operator norm $2.56 \to 2.39$; at $(0.60, 0.75)$, $2.65 \to 2.46$).
2. **Coherent bilinear operator $\mathcal{K}_{k,l}^{(\nu)}$ in 1D and 2D:** Direct SVD computations of $\mathcal{K}_{k,l}^{(\nu)}$ on $L^2_t$ and $(1+t)^{0.6} e^{\lambda t} L^2_t$ across collinear and non-collinear wavevectors $k, l \in \mathbb{Z}^2\setminus\{0\}$ ($k \nparallel l$, $\nu \in [0, 10^{-2}]$, $T \le 140$) consistently yield uniformly bounded operator norms ($\approx 2.3$–$4.8$). At $\nu = 0$, the 2D non-collinear operator $\mathcal{K}_{k,l}^{(0)}$ has a smooth non-degenerate phase $\Phi(t,s)$ with $\partial_t\partial_s\Phi \ne 0$ and bounded Hörmander symbol $a|\partial_t\partial_s\Phi|^{-1/2} = \sqrt{s/t} \le 1$; extending this oscillatory integral bound to $\nu > 0$ on Brownian paths (which lack second time derivatives) is the sole remaining technical ingredient needed to lift Theorem 4 from unidirectional data to general 2D data on $\mathbb{T}^2 \times \mathbb{T}$ at the same $\nu^{\frac{1}{8}+\epsilon}$ radius.
3. **1D+$\theta$ nonlinear spectral simulations ($\nu \in \{10^{-2}, 10^{-3}, 10^{-4}, 0\}$):** Nonlinear simulations up to $T = 80$ across multiple smooth initial data families (`cos_x`, `mixed`, `odd_plus_even`, `odd_plus_highk`, `echo_cascade`) exhibit uniform-in-$\nu$ boundedness of $X_6, X_8, \int Y_6\,dt, \int Y_8\,dt$ and clean $e^{-c\sqrt{\nu}t}$ decay even at fixed $\delta \sim 0.05$–$0.1$, suggesting that the true nonlinear stability radius may indeed be independent of $\nu$ (or at least much larger than $\nu^{1/8}$). Proving a fixed $\nu$-independent radius would require controlling higher-order nonlinear echoes beyond the $g = g_{\mathrm{lin}} + \tilde{g}$ Born decomposition (for example, via a nonlinear characteristic / Lagrangian diffeomorphism or a multi-step echo cascade analysis).

---

## 8. Sources

Every source listed below was opened and read directly during this work:

1. **Proposal & partial result ($\delta \le c_0 \nu^{1/4}$):** X. Zhang and Z. Cui, *PC-90392 proposal* (`OpenRSI-Foundation/physics-commons#3398`, https://github.com/OpenRSI-Foundation/physics-commons/issues/3398) and pinned proof `proof.md` (https://github.com/DelicateNorman/rotational-gas-stability/blob/6a96c4dba9fd15115f17a026a9e376772d9094ea/proof.md).
2. **Concurrent partial result ($\delta \le \epsilon \nu^{1/6}$ and Section 7 linear lower bound):** H.-M. Yu and Q. Qian, *A larger stability ball for PC-90392* (`OpenRSI-Foundation/physics-commons#3572`, https://github.com/OpenRSI-Foundation/physics-commons/issues/3572) and pinned proof `proof.md` (https://github.com/hmyuuu/OP/blob/fbe7c1f3395622642d0cbd2b1daf51e60e405c59/problems/PC-90392-active-brownian-stability-radius/proof.md).
3. **Linear & background ABP theory:** M. Coti Zelati, L. Ertzbischoff, and D. Gérard-Varet, *Stability analysis for active Brownian particle models*, arXiv:2512.17649v1 (https://arxiv.org/abs/2512.17649).
4. **Related active suspension stability:** M. Coti Zelati, H. Dietert, and D. Gérard-Varet, *Nonlinear stability for active suspensions*, arXiv:2404.01906v3 (https://arxiv.org/abs/2404.01906).
