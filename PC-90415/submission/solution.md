# Exact Optimality and Uniqueness of the Shortest Periodic Orbit for All Nine Observables of PC-90415 in the Classical Lorenz System

## 1. Main Result

Consider the classical Lorenz system on $\mathbb{R}^3$:
$$\dot{x} = 10(y - x), \qquad \dot{y} = 28 x - y - x z, \qquad \dot{z} = x y - \frac{8}{3} z, \tag{1}$$
which is equivariant under the involution $S(x, y, z) = (-x, -y, z)$, i.e., $f(Sx) = S f(x)$. For any polynomial observable $\Phi : \mathbb{R}^3 \to \mathbb{R}$, define its maximal long-time average over all trajectories:
$$\Phi^* := \sup_{x_0 \in \mathbb{R}^3} \limsup_{T \to \infty} \frac{1}{T} \int_0^T \Phi(x(t)) \, dt,$$
where $x(t) = \phi_t(x_0)$ denotes the forward trajectory of (1) starting at $x(0) = x_0$. Let $\mathcal{O}$ denote the shortest nontrivial periodic orbit of (1) (symbolic itinerary $LR$, also written $\oplus\ominus$), which is $S$-symmetric and intersects the Poincaré section $\Sigma^+ = \{z = 27,\; \dot{z} < 0\}$ twice per period at $p^* = (x^*, y^*, 27)$ and $S p^* = (-x^*, -y^*, 27)$. Let $\mu_{\mathcal{O}}$ denote the unique invariant probability measure supported on $\mathcal{O}$, and write $\bar{\Phi}_{\mathcal{O}} := \int \Phi \, d\mu_{\mathcal{O}} = \frac{1}{T_{\mathcal{O}}} \int_0^{T_{\mathcal{O}}} \Phi(\phi_t(p^*)) \, dt$.

**Theorem 1 (Complete Resolution of PC-90415 — All 9 Observables).**
*For the classical Lorenz system (1):*
1. *(Periodic orbit enclosure)* There exists a unique $S$-symmetric periodic orbit $\mathcal{O} = LR$ passing through $p^* = (x^*, y^*, 27) \in \Sigma^+$ with period $T_{\mathcal{O}}$, enclosed in outward-rounded IEEE-754 interval arithmetic by
   $$x^* \in [2.147367631,\; 2.147367632], \qquad y^* \in [-2.078048212,\; -2.078048211], \qquad T_{\mathcal{O}} \in [1.558652210,\; 1.558652211]$$
   (interval radii $\le 1.363\times 10^{-12}$, $6.702\times 10^{-13}$, and $1.989\times 10^{-13}$, respectively).
2. *(Exact optimality for all 9 observables)* For every observable $\Phi$ in the complete PC-90415 suite — namely the main observable $z^4$ and all eight graded observables $y^2$, $y^2 z$, $x^4$ (which equals $x^3 y$ on long-time average along every trajectory), $x^2 y^2$, $x^2 z^2$, $x y^3$, $y^4$, and $y^2 z^2$ — the maximal long-time average is attained **exactly** on $\mathcal{O}$:
   $$\Phi^* = \bar{\Phi}_{\mathcal{O}},$$
   with rigorously enclosed values given in Table 1.
3. *(Uniqueness of the maximizing measure)* For each of the 9 observables, $\mu_{\mathcal{O}}$ is the **unique** flow-invariant Borel probability measure on $\mathbb{R}^3$ satisfying $\int \Phi \, d\mu = \Phi^*$.

| # | Observable $\Phi$ | Exact Optimal Value $\Phi^* = \bar{\Phi}_{\mathcal{O}}$ (Rigorous Enclosure) | Status |
|---|---|---|---|
| 1 | $z^4$ (main) | $[592827.338424,\; 592827.338427]$ | **Proved exact & unique** |
| 2 | $y^2$ | $[83.676130,\; 83.676131]$ | **Proved exact & unique** |
| 3 | $y^2 z$ | $[2020.783142,\; 2020.783143]$ | **Proved exact & unique** |
| 4 | $x^4$ ($=\langle x^3 y\rangle$) | $[9907.612183,\; 9907.612184]$ | **Proved exact & unique** |
| 5 | $x^2 y^2$ | $[11910.566632,\; 11910.566633]$ | **Proved exact & unique** |
| 6 | $x^2 z^2$ | $[62426.212013,\; 62426.212014]$ | **Proved exact & unique** |
| 7 | $x y^3$ | $[15545.496442,\; 15545.496443]$ | **Proved exact & unique** |
| 8 | $y^4$ | $[21492.831660,\; 21492.831661]$ | **Proved exact & unique** |
| 9 | $y^2 z^2$ | $[55028.884282,\; 55028.884284]$ | **Proved exact & unique** |

*Remark on $x^3 y$ vs. $x^4$.* Along every solution of (1), $\frac{d}{dt}\!\left(\frac{1}{40} x^4\right) = \frac{1}{10} x^3 \dot{x} = x^3 y - x^4$. Because every trajectory enters the compact absorbing ball $B$ of Lemma 1 in finite time and remains bounded, $\frac{1}{40 T}(x(T)^4 - x(0)^4) \to 0$ as $T \to \infty$, so $\limsup_{T\to\infty} \frac{1}{T}\int_0^T x^3 y\,dt = \limsup_{T\to\infty} \frac{1}{T}\int_0^T x^4\,dt$ for every initial condition (and $\int x^3 y\,d\mu = \int x^4\,d\mu$ for every invariant probability measure $\mu$). Thus settling $x^4$ simultaneously settles $x^3 y$.

---

## 2. Conceptual Overview: Breaking the Polynomial Barrier

Tobasco, Goluskin, and Doering (2018) [arXiv:1705.07096] proved upper bounds on $\Phi^*$ via the auxiliary-function inequality
$$\Phi(x) + f(x) \cdot \nabla V(x) \le U \qquad \forall x \in B, \tag{2}$$
using sum-of-squares (SOS) polynomials $V$, reaching $592827.344$ at degree 12 for $z^4$ (matching $\bar{\Phi}_{\mathcal{O}} \approx 592827.338425$ to 7 significant digits), and observed that no pure polynomial $V$ is expected to achieve equality $U = \bar{\Phi}_{\mathcal{O}}$ because the zero set of $D_{\mathrm{poly}}(x) := \bar{\Phi}_{\mathcal{O}} - \Phi(x) - f(x) \cdot \nabla V_{\mathrm{poly}}(x)$ would have to contain the non-algebraic curve $\mathcal{O}$.

Our proof breaks this polynomial-only barrier by constructing, for each observable $\Phi$, an explicit **globally $C^2(\mathbb{R}^3)$ tube-patched non-polynomial auxiliary function**
$$\tilde{V}(x) = V_{\mathrm{poly}}(x) + \chi(\|u\|)\,\big(\psi_0(\theta) + a(\theta)^T u\big) \qquad \text{for } x = \Psi(\theta, u) \in \mathcal{T}_{r_2}, \tag{3}$$
extended identically by $\tilde{V}(x) = V_{\mathrm{poly}}(x)$ outside a rigorously embedded $C^\infty$ tubular neighborhood $\mathcal{T}_{r_2} = \Psi(S^1 \times \overline{B}_{r_2}(0))$ around $\mathcal{O}$ ($r_2 = 0.070$ in scaled coordinates). Here:
- $V_{\mathrm{poly}}$ is an explicit degree-12 $S$-even polynomial (230 monomials, stored as exact dyadic IEEE-754 hex-floats in `pc90415_certs.h`) that nearly solves (2) globally and has strictly positive transverse Hessian $\nabla_u^2 D_{\mathrm{poly}} \succ 0$ along $\mathcal{O}$.
- $\psi_0(\theta)$ and $a(\theta) = (a_1(\theta), a_2(\theta))^T$ are the **exact** $C^\infty$ $\pi$-periodic solutions of the 0th- and 1st-order cohomological equations along $\mathcal{O}$ that force the patched dissipation $\tilde{D}(x) := \bar{\Phi}_{\mathcal{O}} - \Phi(x) - f(x) \cdot \nabla \tilde{V}(x)$ to satisfy
  $$\tilde{D}(\gamma(\theta)) \equiv 0, \qquad \nabla_u \tilde{D}(\gamma(\theta)) \equiv 0 \qquad \forall \theta \in S^1.$$
  We do **not** merely approximate $a(\theta)$: we prove the exact existence and uniqueness of $a(\theta)$ and compute rigorous component-wise $L^\infty$ bounds on $a - \hat{a}$ via an explicit $2\pi$-antiperiodic Floquet diagonalizing frame $P(\theta)$ and a 2-variable M-matrix maximum principle (Lemma 4).
- $\chi : [0, \infty) \to [0, 1]$ is a $C^2$ quintic Hermite bump equal to $1$ on $[0, r_1]$ ($r_1 = 0.025$) and $0$ on $[r_2, \infty)$ ($r_2 = 0.070$). Because $V_{\mathrm{poly}}$ already matches $\mathcal{O}$ to $\sim 10^{-8}$–$10^{-6}$, the exact local corrections $\psi_0, a$ are tiny ($\sim 10^{-9}$–$10^{-5}$), so cutting them off in the transition shell $r_1 \le \|u\| \le r_2$ preserves strict positivity $\tilde{D} > 0$!
- Inside the inner core $\|u\| \le r_0 = 0.004 < r_1$ (where $\chi \equiv 1$), exact vanishing of the 0th and 1st jets combined with rigorous positive definiteness of the transverse Hessian $\nabla_u^2 (\tilde{D}\circ \Psi) \succ 0$ implies $\tilde{D}(\Psi(\theta, u)) > 0$ for all $0 < \|u\| \le r_0$ by the exact integral Taylor remainder theorem — with **zero** remaining margin gap at $u = 0$!

Every analytical step reduces to finite checks executed by the standalone, zero-dependency C++17 verifier `verify_pc90415.cpp` using strictly outward-rounded IEEE-754 interval arithmetic (`FE_UPWARD` rounding on every OpenMP thread, `-frounding-math -fno-fast-math -fno-associative-math`, explicit compiler optimization barriers, and libc-independent outward decimal/scientific printers).

---

## 3. Scaled Coordinates and Absorbing Ball

We work in the shifted and scaled coordinates
$$X = \frac{x}{20}, \qquad Y = \frac{y}{20}, \qquad Z = \frac{z - 25}{20}, \tag{4}$$
in which the Lorenz vector field (1) becomes
$$f_{\mathrm{sc}}(X, Y, Z) = \begin{pmatrix} 10(Y - X) \\ 3 X - Y - 20 X Z \\ 20 X Y - \tfrac{8}{3} Z - \tfrac{10}{3} \end{pmatrix}. \tag{5}$$
The symmetry $S(X, Y, Z) = (-X, -Y, Z)$ satisfies $f_{\mathrm{sc}}(S q) = S f_{\mathrm{sc}}(q)$, and all nine observables are $S$-even: $\Phi(Sq) = \Phi(q)$.

**Lemma 1 (Compact Global Absorbing Ball).**
*Define $W(x, y, z) := x^2 + y^2 + (z - 38)^2$ and the compact ball*
$$B := \{(x, y, z) \in \mathbb{R}^3 : W(x, y, z) \le 40^2 = 1600\} = \left\{(X, Y, Z) : X^2 + Y^2 + \left(Z - \frac{13}{20}\right)^2 \le 4\right\}.$$
*Then:*
1. *Along every trajectory of (1), $\dot{W} \le -2\left(W - \frac{23104}{15}\right)$, so $\dot{W} \le -\frac{1792}{15} < -119.46$ everywhere on $\mathbb{R}^3 \setminus B$.*
2. *Every solution of (1) exists for all $t \ge 0$, enters $B$ in finite time $t_0 \ge 0$, and remains in $B$ for all $t \ge t_0$.*
3. *Every flow-invariant Borel probability measure $\mu$ on $\mathbb{R}^3$ satisfies $\mu(B) = 1$.*
4. *In scaled coordinates, $B \subset [-2, 2] \times [-2, 2] \times [-1.36, 2.66]$.*

*Proof.* Differentiating $W$ along (1), the cubic and $xy$ terms cancel identically ($10 + 28 - 38 = 0$):
$$\frac{1}{2}\dot{W} = 10 x(y - x) + y(28 x - y - x z) + (z - 38)\left(x y - \frac{8}{3} z\right) = -10 x^2 - y^2 - \frac{8}{3} z^2 + \frac{304}{3} z.$$
Adding $W = x^2 + y^2 + z^2 - 76 z + 1444$ yields
$$\frac{1}{2}\dot{W} + W = -9 x^2 - \frac{5}{3} z^2 + \frac{76}{3} z + 1444 = -9 x^2 - \frac{5}{3}\left(z - \frac{38}{5}\right)^2 + \frac{23104}{15} \le \frac{23104}{15}.$$
Hence $\dot{W} \le -2(W - \frac{23104}{15})$. Since $\frac{23104}{15} = 1540.2\overline{6} < 1600$, we have $\dot{W} \le -\frac{1792}{15} < 0$ whenever $W \ge 1600$. Thus $W$ cannot blow up in finite time, $B$ is positively invariant, and $W(x(t)) - \frac{23104}{15} \le e^{-2t}(W(x_0) - \frac{23104}{15})$ forces every trajectory into $B$ in finite time. For any invariant Borel probability measure $\mu$ on $\mathbb{R}^3$, $\mathbf{1}_{\mathbb{R}^3 \setminus B}(\phi_t(x)) \to 0$ pointwise for every $x \in \mathbb{R}^3$ as $t \to \infty$, so by invariance and dominated convergence $\mu(\mathbb{R}^3 \setminus B) = \lim_{t \to \infty} \int \mathbf{1}_{\mathbb{R}^3 \setminus B}(\phi_t(x))\,d\mu(x) = 0$. Finally, $X^2 + Y^2 + (Z - \frac{13}{20})^2 \le 4$ implies $|X| \le 2$, $|Y| \le 2$, and $Z \in [-1.35, 2.65] \subset [-1.36, 2.66]$. $\square$

---

## 4. Rigorous Periodic Orbit, Tubular Diffeomorphism, and Floquet Adjoint

### 4.1. Existence and Enclosure of $\mathcal{O} = LR$ (Check 1)

On the Poincaré section $\Sigma^+ = \{z = 27,\; \dot{z} < 0\}$, let $P : U \subset \Sigma^+ \to \Sigma^+$ be the $S$-folded first-return map $P(x, y) = (-x(\tau), -y(\tau))$, where $\tau(x, y) > 0$ is the first return time to $\Sigma^+$ with $\dot{z} < 0$. By $S$-symmetry, a fixed point $p^* = (x^*, y^*)$ of $P$ defines an $S$-symmetric periodic orbit $\mathcal{O}$ of full period $T_{\mathcal{O}} = 2 \tau(p^*)$ and angular frequency $\omega := \pi / \tau(p^*) = 2\pi / T_{\mathcal{O}}$, parameterized in scaled coordinates by $\gamma(\theta) := \phi_{\theta / \omega}^{\mathrm{sc}}(p^*_{\mathrm{sc}})$ with $\gamma(\theta + \pi) = S \gamma(\theta)$.

**Lemma 2 (Periodic Orbit and Averages — Check 1).**
*Let $\bar{p} = (\texttt{LR\_INIT\_X}, \texttt{LR\_INIT\_Y})$ and $B_0 = \bar{p} + [-10^{-9}, 10^{-9}]^2$. Using an order-16 Taylor integrator with CAPD doubleton Lohner wrapping control (`m + C r0 + B r`) for both the flow and variational matrix $D\phi_t$ and an interval Newton transverse section enclosure on $\Sigma^+$, Check 1 proves that the Krawczyk operator $K(B_0) := \bar{p} - C(P(\bar{p}) - \bar{p}) + (I - C(DP(B_0) - I))(B_0 - \bar{p})$ satisfies*
$$K(B_0) \subset \operatorname{int}(B_0), \qquad \|I - C(DP(B_0) - I)\|_\infty < 0.5.$$
*Hence $P$ has a unique fixed point $p^* \in K(B_0)$. Re-integrating $K(B_0)$ with order-12 Taylor models certifies the enclosures of $p^*, T_{\mathcal{O}}$, and all nine exact orbit averages $\bar{\Phi}_{\mathcal{O}}$ in Theorem 1, and constructs a 512-segment order-12 Taylor polynomial enclosure of $\gamma(\theta)$ on $[0, \pi]$ (extended to $[\pi, 2\pi]$ via $\gamma(\theta + \pi) = S\gamma(\theta)$).*

*Proof.* Standard Krawczyk fixed-point theorem on the convex compact box $B_0 \subset \mathbb{R}^2$: $K(B_0) \subset \operatorname{int}(B_0)$ implies $G(p) := P(p) - p$ has a unique zero $p^* \in K(B_0)$ with $DG(p^*)$ nonsingular. By $S$-evenness of each $\Phi$, $\frac{1}{T_{\mathcal{O}}}\int_0^{T_{\mathcal{O}}} \Phi(\phi_t(p^*))\,dt = \frac{1}{\tau(p^*)}\int_0^{\tau(p^*)} \Phi(\phi_t(p^*))\,dt$, enclosed rigorously via order-12 Taylor models over each integration step. Verified in Check 1 of `verify_pc90415.cpp`. $\square$

### 4.2. Global $S$-Equivariant Tubular Diffeomorphism (Check 2)

Let $e_1(\theta), e_2(\theta) \in C^\infty(S^1, \mathbb{R}^3)$ be the explicit 32-harmonic trigonometric normal frame stored in `pc90415_certs.h`, constructed with exact $S$-equivariance $e_i(\theta + \pi) = S e_i(\theta)$ (odd Fourier harmonics in $X, Y$; even harmonics in $Z$). Define the tubular map
$$\Psi : S^1 \times \overline{B}_{r_2}(0) \to \mathbb{R}^3, \qquad \Psi(\theta, u_1, u_2) = \gamma(\theta) + u_1 e_1(\theta) + u_2 e_2(\theta), \qquad r_2 = 0.070, \tag{6}$$
and the compact tubular neighborhood $\mathcal{T}_{r_2} := \Psi(S^1 \times \overline{B}_{r_2}(0))$.

**Lemma 3 (Global Tubular Embedding — Check 2).**
*The map $\Psi$ is a global $C^\infty$ diffeomorphism from $S^1 \times \overline{B}_{r_2}(0)$ onto $\mathcal{T}_{r_2}$, satisfying $\Psi(\theta + \pi, u) = S \Psi(\theta, u)$.*

*Proof.* Partition $[0, \pi]$ into $N_2 = 2048$ quarter-segments $I_a = [\frac{a\pi}{N_2}, \frac{(a+1)\pi}{N_2}]$. Check 2 verifies two exhaustive conditions:
1. *Local immersion and injectivity on overlapping 4-quarter-segment arcs*: On every 4-quarter-segment arc $J_a = \bigcup_{k=0}^3 I_{a+k}$ (wrapping modulo $S$-symmetry), Check 2 evaluates an interval enclosure of $D\Psi(J_a \times [-r_2, r_2]^2)$, verifies $\det D\Psi \ge 0.288750 > 0$, and with an approximate midpoint inverse $C_a$ and diagonal scaling $D = \operatorname{diag}(d_0, 1, 1)$ ($d_0 \in \{0.2, 0.35, 0.5, 1.0\}$) verifies
   $$\sup_{q \in J_a \times [-r_2, r_2]^2} \|D^{-1}(I - C_a D\Psi(q)) D\|_\infty \le 0.5324 < 0.95 < 1.$$
   For any $q_1, q_2 \in J_a \times \overline{B}_{r_2}(0)$ with $\Psi(q_1) = \Psi(q_2)$, the fundamental theorem of calculus gives $0 = C_a(\Psi(q_2) - \Psi(q_1)) = M(q_2 - q_1)$ where $M = \int_0^1 C_a D\Psi((1-s)q_1 + s q_2)\,ds$ satisfies $\|D^{-1}(I - M) D\|_\infty < 1$, hence $M$ is invertible and $q_1 = q_2$. Thus $\Psi$ is a local diffeomorphism and injective whenever $|\theta_1 - \theta_2|_{S^1} < 4\pi/N_2$.
2. *Global non-local injectivity*: For every pair of quarter-segments $(I_i, I_j)$ on $S^1$ with circular index separation $\ge 4$ (modulo $S$-symmetry), Check 2 verifies $\Psi(I_i \times \overline{B}_{r_2}(0)) \cap \Psi(I_j \times \overline{B}_{r_2}(0)) = \emptyset$, either by Euclidean ball separation $\|\gamma(I_i) - \gamma(I_j)\|_2 > r_2(\sigma_{\max}(E(I_i)) + \sigma_{\max}(E(I_j)))$ or by an explicit separating hyperplane with unit chord normal $v$: $(\gamma(I_j) - \gamma(I_i))\cdot v > r_2(\|E(I_i)^T v\|_2 + \|E(I_j)^T v\|_2)$ (minimum verified margin $\ge 1.344 \times 10^{-7} > 0$).

Hence $\Psi$ is a smooth bijection with everywhere nonsingular Jacobian from a compact manifold with boundary to a Hausdorff space, i.e., a global $C^\infty$ diffeomorphism onto $\mathcal{T}_{r_2}$. $\square$

### 4.3. Exact Existence, Uniqueness, and Error Bounds for $\psi_0$ and $a(\theta)$ (Checks 3a & 3b)

For each observable $\Phi$, let $V_{\mathrm{poly}}(X, Y, Z)$ be the explicit degree-12 $S$-even polynomial in `pc90415_certs.h`, and let
$$D_{\mathrm{poly}}(X, Y, Z) := \bar{\Phi}_{\mathcal{O}} - \Phi(X, Y, Z) - f_{\mathrm{sc}}(X, Y, Z) \cdot \nabla V_{\mathrm{poly}}(X, Y, Z). \tag{7}$$
In tubular coordinates $(\theta, u) \in S^1 \times \overline{B}_{r_2}(0)$, the pullback vector field $v(\theta, u) = (\dot{\theta}, \dot{u}_1, \dot{u}_2)^T$ is uniquely defined by
$$D\Psi(\theta, u) \, v(\theta, u) = f_{\mathrm{sc}}(\Psi(\theta, u)), \qquad D\Psi(\theta, u) = \big[\omega^{-1} f_{\mathrm{sc}}(\gamma(\theta)) + u_1 e_1'(\theta) + u_2 e_2'(\theta),\; e_1(\theta),\; e_2(\theta)\big]. \tag{8}$$
Along $u = 0$, $v(\theta, 0) = (\omega, 0, 0)^T$. Differentiating (8) in $u$ at $u = 0$ gives the linear system
$$D\Psi(\theta, 0) \begin{pmatrix} c(\theta)^T \\ A(\theta) \end{pmatrix} = Df_{\mathrm{sc}}(\gamma(\theta)) E(\theta) - \omega E'(\theta), \tag{9}$$
where $E(\theta) = [e_1(\theta)\; e_2(\theta)]$, $c(\theta)^T = \partial_u \dot{\theta}(\theta, 0) \in \mathbb{R}^{1\times 2}$, and $A(\theta) = \partial_u \dot{u}(\theta, 0) \in \mathbb{R}^{2\times 2}$ are $C^\infty$ and $\pi$-periodic by $S$-equivariance.

For a $\pi$-periodic correction $\psi(\theta, u) = \psi_0(\theta) + a(\theta)^T u$ on $\mathcal{T}_{r_1}$ (where $\chi \equiv 1$), the patched dissipation $\tilde{D}(\Psi(\theta, u)) = D_{\mathrm{poly}}(\Psi(\theta, u)) - \big[\dot{\theta}(\psi_0'(\theta) + a'(\theta)^T u) + \dot{u}^T a(\theta)\big]$ satisfies $\tilde{D}(\gamma(\theta)) \equiv 0$ and $\nabla_u \tilde{D}(\gamma(\theta)) \equiv 0$ if and only if:
$$\omega \psi_0'(\theta) = D_{\mathrm{poly}}(\gamma(\theta)), \qquad \psi_0(0) = 0, \tag{10}$$
$$\omega a'(\theta) + A(\theta)^T a(\theta) = b(\theta) := E(\theta)^T \nabla D_{\mathrm{poly}}(\gamma(\theta)) - \psi_0'(\theta)\, c(\theta). \tag{11}$$

**Lemma 4 (Exact Cohomological Solution and Floquet M-Matrix Error Bounds — Checks 3a & 3b).**
1. *Equation (10) has a unique $C^\infty$ $\pi$-periodic solution $\psi_0(\theta) = \omega^{-1} \int_0^\theta D_{\mathrm{poly}}(\gamma(s))\,ds$ with $\psi_0(0) = \psi_0(\pi) = 0$, rigorously enclosed on all 512 segments of $[0, \pi]$ in Check 3b by intersecting forward integration from $0$ and backward integration from $\pi$.*
2. *Let $P(\theta) \in C^\infty(\mathbb{R}, \mathbb{R}^{2\times 2})$ be the explicit 64-odd-harmonic $2\pi$-antiperiodic matrix ($P(\theta + \pi) = -P(\theta)$) in `pc90415_certs.h`, and define $\tilde{A}(\theta) := P(\theta)^{-1}(A(\theta) P(\theta) - \omega P'(\theta))$. Check 3a certifies across 65,536 sub-intervals of $[0, \pi]$ that $P(\theta)$ is everywhere invertible and*
   $$\tilde{A}_{11}(\theta) \ge \alpha_1 \ge 0.894842, \quad -\tilde{A}_{22}(\theta) \ge \alpha_2 \ge 14.538740, \quad |\tilde{A}_{12}(\theta)| \le \beta_{12} \le 0.065316, \quad |\tilde{A}_{21}(\theta)| \le \beta_{21} \le 0.433517,$$
   *with M-matrix determinant $\Delta := \alpha_1 \alpha_2 - \beta_{12}\beta_{21} \ge 12.981561 > 0$.*
3. *Consequently, the adjoint ODE (11) possesses a **unique** $C^\infty$ $\pi$-periodic solution $a(\theta)$. Moreover, for the explicit 64-even-harmonic approximation $\hat{a}(\theta)$ stored in `pc90415_certs.h` with defect $r(\theta) := b(\theta) - \omega \hat{a}'(\theta) - A(\theta)^T \hat{a}(\theta)$ and transformed defect $\tilde{r}(\theta) := P(\theta)^T r(\theta)$, the exact error $e(\theta) := a(\theta) - \hat{a}(\theta)$ satisfies $w(\theta) := P(\theta)^T e(\theta)$ with*
   $$|w_1(\theta)| \le M_1 := \frac{\alpha_2 \|\tilde{r}_1\|_\infty + \beta_{21} \|\tilde{r}_2\|_\infty}{\Delta}, \qquad |w_2(\theta)| \le M_2 := \frac{\beta_{12} \|\tilde{r}_1\|_\infty + \alpha_1 \|\tilde{r}_2\|_\infty}{\Delta} \qquad \forall \theta \in \mathbb{R}, \tag{12}$$
   *and hence $e(\theta) = (P(\theta)^{-1})^T w(\theta)$ and $\omega e'(\theta) = r(\theta) - (P(\theta)^{-1} A(\theta))^T w(\theta)$.*

*Proof.* For (1), $\int_0^\pi D_{\mathrm{poly}}(\gamma(\theta))\,d\theta = \omega \int_0^{\tau(p^*)} \big(\bar{\Phi}_{\mathcal{O}} - \Phi(\phi_t(p^*)) - \frac{d}{dt} V_{\mathrm{poly}}(\phi_t(p^*))\big)\,dt = 0$ because $\bar{\Phi}_{\mathcal{O}} = \tau(p^*)^{-1}\int_0^{\tau(p^*)} \Phi\,dt$ and $V_{\mathrm{poly}}(S p^*) = V_{\mathrm{poly}}(p^*)$. Hence $\psi_0(\pi) = 0$ and $\psi_0$ is $\pi$-periodic.

For (2)–(3), suppose $e \in C^1(\mathbb{R}, \mathbb{R}^2)$ is any $\pi$-periodic solution of $\omega e' + A^T e = r$, and set $w(\theta) := P(\theta)^T e(\theta)$. Since $P(\theta + \pi) = -P(\theta)$ and $e(\theta + \pi) = e(\theta)$, $w$ is $2\pi$-antiperiodic ($w(\theta + \pi) = -w(\theta)$). Differentiating $w = P^T e$ yields
$$\omega w' = \omega (P')^T e + P^T (\omega e') = \big(\omega (P')^T - P^T A^T\big) (P^{-1})^T w + P^T r = -\tilde{A}(\theta)^T w + \tilde{r}(\theta),$$
i.e., $\omega w_1' + \tilde{A}_{11} w_1 + \tilde{A}_{21} w_2 = \tilde{r}_1$ and $\omega w_2' + \tilde{A}_{12} w_1 + \tilde{A}_{22} w_2 = \tilde{r}_2$. Set $W_i := \max_{\theta \in [0, 2\pi]} |w_i(\theta)|$. By $2\pi$-antiperiodicity, there exists $\theta_1 \in [0, 2\pi]$ with $w_1(\theta_1) = W_1 \ge 0$ and $w_1'(\theta_1) = 0$, whence
$$\alpha_1 W_1 \le \tilde{A}_{11}(\theta_1) W_1 = \tilde{r}_1(\theta_1) - \tilde{A}_{21}(\theta_1) w_2(\theta_1) \le \|\tilde{r}_1\|_\infty + \beta_{21} W_2.$$
Similarly, there exists $\theta_2 \in [0, 2\pi]$ with $w_2(\theta_2) = W_2 \ge 0$ and $w_2'(\theta_2) = 0$, whence
$$\alpha_2 W_2 \le (-\tilde{A}_{22}(\theta_2)) W_2 = \tilde{A}_{12}(\theta_2) w_1(\theta_2) - \tilde{r}_2(\theta_2) \le \beta_{12} W_1 + \|\tilde{r}_2\|_\infty.$$
Multiplying these two inequalities by the nonnegative inverse of the $2\times 2$ M-matrix $\begin{pmatrix} \alpha_1 & -\beta_{21} \\ -\beta_{12} & \alpha_2 \end{pmatrix}$ (whose determinant is $\Delta > 0$) yields (12).

Setting $r \equiv 0$ gives $W_1 = W_2 = 0$, hence $e \equiv 0$: the homogeneous $\pi$-periodic ODE $\omega e' + A^T e = 0$ has only the trivial $\pi$-periodic solution. Equivalently, if $\Phi_A(\theta)$ is the fundamental matrix of $\omega e' + A^T e = 0$ with $\Phi_A(0) = I$, then $\det(\Phi_A(\pi) - I) \ne 0$, so by the Fredholm alternative (variation of constants), for every $C^\infty$ $\pi$-periodic forcing $b(\theta)$ the inhomogeneous system (11) has a unique $C^\infty$ $\pi$-periodic solution $a(\theta)$, and its error $e = a - \hat{a}$ satisfies (12). Check 3b rigorously bounds $\|\tilde{r}_1\|_\infty, \|\tilde{r}_2\|_\infty$ via order-2 automatic differentiation (`Jet2`) across $512 \times 512 = 262{,}144$ sub-intervals of $[0, \pi]$. $\square$

---

## 5. Globally $C^2$ Patched Auxiliary Function and Positivity of $\tilde{D}$

Define the quintic Hermite cutoff $\chi : [0, \infty) \to [0, 1]$ with $r_1 = 0.025$ and $r_2 = 0.070$:
$$\chi(\rho) = \begin{cases} 1, & 0 \le \rho \le r_1, \\ 1 - 10 t^3 + 15 t^4 - 6 t^5, & t = \frac{\rho - r_1}{r_2 - r_1} \in (0, 1), \\ 0, & \rho \ge r_2. \end{cases} \tag{13}$$
Because $\chi'(r_1) = \chi''(r_1) = \chi(r_2) = \chi'(r_2) = \chi''(r_2) = 0$, the function $\chi(\|u\|)$ belongs to $C^2(\mathbb{R}^2)$ (and is $C^\infty$ on $\|u\| < r_1$ and $\|u\| > r_2$). By Lemma 3 and Lemma 4, the patched auxiliary function
$$\tilde{V}(q) := \begin{cases} V_{\mathrm{poly}}(q) + \chi(\|u\|)\,\big(\psi_0(\theta) + a(\theta)^T u\big), & q = \Psi(\theta, u) \in \mathcal{T}_{r_2}, \\ V_{\mathrm{poly}}(q), & q \in \mathbb{R}^3 \setminus \mathcal{T}_{r_2}, \end{cases} \tag{14}$$
is well-defined, globally $C^2(\mathbb{R}^3)$, and $S$-even ($\tilde{V}(Sq) = \tilde{V}(q)$). Its dissipation function
$$\tilde{D}(q) := \bar{\Phi}_{\mathcal{O}} - \Phi(q) - f_{\mathrm{sc}}(q) \cdot \nabla \tilde{V}(q) \tag{15}$$
is continuous on $\mathbb{R}^3$ and $S$-even, and on $\mathcal{T}_{r_2}$ has the explicit tubular-coordinate formula
$$\tilde{D}(\Psi(\theta, u)) = D_{\mathrm{poly}}(\Psi(\theta, u)) - \chi(\rho)\Big[\dot{\theta}\big(\psi_0'(\theta) + a'(\theta)^T u\big) + \dot{u}^T a(\theta)\Big] - \chi'(\rho)\,\frac{u^T \dot{u}}{\rho}\,\big(\psi_0(\theta) + a(\theta)^T u\big), \tag{16}$$
where $\rho = \|u\|_2$ and $(\dot{\theta}, \dot{u}) = v(\theta, u)$ solves (8).

**Lemma 5 (Strict Positivity of $\tilde{D}$ on $B \setminus \mathcal{O}$ — Checks 4, 5, 6).**
*For each of the nine observables, $\tilde{D}(q) \ge 0$ for all $q \in B$, with $\tilde{D}(q) = 0$ if and only if $q \in \mathcal{O}$.*

*Proof.* Decompose $B$ into three overlapping/adjacent regions and exploit $S$-symmetry ($\theta \in [0, \pi]$ in the tube; $X \in [0, 2]$ outside):

1. **Inner Core ($\|u\| \le r_0 = 0.004 < r_1$) — Check 4.**
   Since $\chi \equiv 1$ on $\|u\| \le r_0$, $F(\theta, u) := \tilde{D}(\Psi(\theta, u))$ is $C^\infty$ on $S^1 \times \overline{B}_{r_0}(0)$ and satisfies $F(\theta, 0) = 0$ and $\nabla_u F(\theta, 0) = 0$ identically by Lemma 4. By the exact integral Taylor theorem in $u$ at fixed $\theta$,
   $$F(\theta, u) = \int_0^1 (1 - s)\, u^T \nabla_u^2 F(\theta, s u)\, u \, ds.$$
   Check 4 rigorously encloses $\nabla_u^2 F(\theta, u)$ over all adaptive boxes covering $[0, \pi] \times [-r_0, r_0]^2$ (pruning only boxes strictly outside $\|u\| \le r_0$), using centered 3rd-derivative enclosures for $\nabla^2 D_{\mathrm{poly}}$, exact quadratic flow cancellation in (8), and the exact Floquet error envelopes of Lemma 4 (using $(P^{-1} A)^T w$ so the stiff contracting mode multiplies only the tiny $M_2$). On each box, Check 4 conjugates $\nabla_u^2 F$ by an invertible point rotation $Q$ ($Q_c^2 + Q_s^2 > 0.5$) aligned with the midpoint eigenbasis to eliminate stiff-vs-soft eigenvalue cancellation, and verifies Sylvester's criterion $(Q^T \nabla_u^2 F Q)_{11} > 0$ and $\det(Q^T \nabla_u^2 F Q) > 0$. Since $Q$ is invertible, $\nabla_u^2 F(\theta, u) \succ 0$ everywhere on $S^1 \times \overline{B}_{r_0}(0)$. Hence $F(\theta, u) > 0$ for all $0 < \|u\| \le r_0$ and $F(\theta, 0) = 0$.

2. **Annulus ($r_0 = 0.004 \le \|u\| \le r_2 = 0.070$) — Check 5.**
   Check 5 covers $[0, \pi] \times \{r_0 \le \|u\| \le r_2\}$ by adaptive Cartesian boxes in $(s, u_1, u_2)$ (pruning only boxes strictly inside $\|u\| < r_0$ or $\|u\| > r_2$) and verifies $\tilde{D}(\Psi(\theta, u)) > 0$ directly on every box using exact 1st-order mean-value expansion in $\theta$, exact 2nd-order Taylor expansion in $u$ at fixed $\theta_m$, and exact algebraic cancellation of the linear $\Delta u_1, \Delta u_2$ terms between $D_{\mathrm{poly}}$ and $\chi(\dot{\theta}(\psi_0' + a'^T u) + \dot{u}^T a)$.

3. **Exterior ($B \setminus \mathcal{T}_{r_2}$) — Check 6.**
   On $\mathbb{R}^3 \setminus \mathcal{T}_{r_2}$, $\tilde{D}(q) = D_{\mathrm{poly}}(q)$. By $S$-symmetry and Lemma 1(4), it suffices to verify $D_{\mathrm{poly}} > 0$ on $(B \cap \{X \ge 0\}) \setminus \mathcal{T}_{r_2} \subset [0, 2] \times [-2, 2] \times [-1.36, 2.66]$. Check 6 partitions this box by a 3D interval octree where every leaf box $\mathcal{B}$ is pruned only if at least one of three rigorous certificates succeeds:
   - $X^2 + Y^2 + (Z - \frac{13}{20})^2 > 4$ on $\mathcal{B}$ (strictly outside $B$);
   - $D_{\mathrm{poly}}(\mathcal{B}) > 0$ via centered-form polynomial interval evaluation; or
   - Parameterized 3D Krawczyk inversion of $\Psi$ proves $\mathcal{B} \subset \Psi(S^1 \times B_{r_2}(0)) \subset \mathcal{T}_{r_2}$ (so $\mathcal{B}$ is already covered by Checks 4 & 5). Specifically, for a nearby segment midpoint $q_0 = (s_0, u_{1,0}, u_{2,0})$ with $s_0 \in [0, 1]$, a 3D box $Q = s_{\mathrm{box}} \times u_{1,\mathrm{box}} \times u_{2,\mathrm{box}}$ satisfying $s_{\mathrm{box}} \subset [-0.5, 1.5]$ and $u_{1,\mathrm{box}}^2 + u_{2,\mathrm{box}}^2 < r_2^2$, and an approximate inverse $C$, Check 6 proves that for **every** $x \in \mathcal{B}$ simultaneously, the Krawczyk map $K_x(Q) := q_0 - C(\Psi(q_0) - x) + (I - C D\Psi(Q))(Q - q_0)$ satisfies $K_x(Q) \subset \operatorname{int}(Q)$, guaranteeing a solution $q \in Q$ to $\Psi(q) = x$ and hence $x \in \mathcal{T}_{r_2}$.

Combining (1)–(3) gives $\tilde{D}(q) > 0$ for all $q \in B \setminus \mathcal{O}$ and $\tilde{D}(q) = 0$ on $\mathcal{O}$. $\square$

---

## 6. Proof of Theorem 1

*Proof of Theorem 1.* Part (1) is Lemma 2. For part (2), let $x_0 \in \mathbb{R}^3$ be arbitrary. By Lemma 1, the trajectory $x(t) = \phi_t(x_0)$ enters $B$ at some finite time $t_0 \ge 0$ and satisfies $x(t) \in B$ for all $t \ge t_0$. Since $\tilde{V} \in C^2(\mathbb{R}^3)$, along $x(t)$ we have $\frac{d}{dt}\tilde{V}(x(t)) = f(x(t)) \cdot \nabla \tilde{V}(x(t))$, so by (15) and Lemma 5,
$$\Phi(x(t)) = \bar{\Phi}_{\mathcal{O}} - \frac{d}{dt}\tilde{V}(x(t)) - \tilde{D}(x(t)) \le \bar{\Phi}_{\mathcal{O}} - \frac{d}{dt}\tilde{V}(x(t)) \qquad \forall t \ge t_0.$$
Integrating from $t_0$ to $T > t_0$ and dividing by $T$ gives
$$\frac{1}{T}\int_0^T \Phi(x(t))\,dt \le \frac{1}{T}\int_0^{t_0} \Phi(x(t))\,dt + \frac{T - t_0}{T}\bar{\Phi}_{\mathcal{O}} - \frac{\tilde{V}(x(T)) - \tilde{V}(x(t_0))}{T}.$$
Since $\tilde{V}$ is continuous on the compact ball $B$, $|\tilde{V}(x(T)) - \tilde{V}(x(t_0))| \le 2 \max_{B} |\tilde{V}| < \infty$. Taking $\limsup_{T \to \infty}$ yields
$$\limsup_{T \to \infty} \frac{1}{T}\int_0^T \Phi(x(t))\,dt \le \bar{\Phi}_{\mathcal{O}}.$$
Choosing $x_0 = p^* \in \mathcal{O}$ attains $\lim_{T \to \infty} \frac{1}{T}\int_0^T \Phi(x(t))\,dt = \bar{\Phi}_{\mathcal{O}}$, proving $\Phi^* = \bar{\Phi}_{\mathcal{O}}$.

For part (3), let $\mu$ be any flow-invariant Borel probability measure on $\mathbb{R}^3$ with $\int \Phi\,d\mu = \bar{\Phi}_{\mathcal{O}}$. By Lemma 1(3), $\mu(B) = 1$. For every $t > 0$, invariance gives $\int_B \frac{\tilde{V}(\phi_t(x)) - \tilde{V}(x)}{t}\,d\mu(x) = 0$. Since $\tilde{V} \in C^2(\mathbb{R}^3)$ and $B$ is compact and positively invariant, $\frac{\tilde{V}(\phi_t(x)) - \tilde{V}(x)}{t} \to f(x)\cdot\nabla\tilde{V}(x)$ uniformly on $B$ as $t \downarrow 0$, whence $\int_B (f \cdot \nabla \tilde{V})\,d\mu = 0$. Integrating (15) against $\mu$ gives
$$0 = \bar{\Phi}_{\mathcal{O}} - \int_B \Phi\,d\mu = \int_B \tilde{D}\,d\mu.$$
Because $\tilde{D} \ge 0$ is continuous on $B$ and strictly positive on $B \setminus \mathcal{O}$ (Lemma 5), $\int_B \tilde{D}\,d\mu = 0$ forces $\operatorname{supp}(\mu) \subseteq \mathcal{O}$. Since $\mathcal{O}$ is a single periodic orbit, its only invariant probability measure is $\mu_{\mathcal{O}}$, hence $\mu = \mu_{\mathcal{O}}$. $\square$

---

## 7. Verification Summary and Negative Controls

The standalone C++17 verifier `verify_pc90415.cpp` (with exact dyadic hex-float certificate header `pc90415_certs.h` and stdlib-only runner `verify.py`) requires zero external libraries and compiles cleanly under `g++ -O2 -Wall -Wextra -Werror -fopenmp -frounding-math -fno-fast-math -fno-associative-math -std=c++17`.

### Shared Certificates (Checks 0–3a)
- **Check 0** (`FE_UPWARD` IEEE-754 interval arithmetic, Machin $\pi$, trigonometric & square-root self-tests): **PASS**.
- **Check 1** (2D Krawczyk existence of $\mathcal{O} = LR$ & order-12 Taylor-model enclosures of all 9 averages): **PASS**.
- **Check 2** (Global $C^\infty$ tubular diffeomorphism $\Psi$ on $S^1 \times \overline{B}_{0.070}(0)$): **PASS** ($\min \det D\Psi \ge 0.288750$, $\max \rho_{\mathrm{loc}} \le 0.5324$, $\min\text{-sep-margin} \ge 1.344 \times 10^{-7}$).
- **Check 3a** (Floquet M-matrix dichotomy on 65,536 sub-intervals of $[0, \pi]$): **PASS** ($\tilde{A}_{11} \ge 0.894842$, $-\tilde{A}_{22} \ge 14.538740$, $|\tilde{A}_{12}| \le 0.065316$, $|\tilde{A}_{21}| \le 0.433517$, $\Delta \ge 12.981561$).

### Per-Observable Rigorous Bounds (Checks 3b, 4, 5, 6)

Full fresh isolated verification output (total wall time **3978.13 s** including compilation; **3975.14 s** verifier execution on 16 CPU threads, exit code 0) is recorded verbatim in `check_output.txt`. Table 2 summarizes every per-observable outward-rounded bound certified by Checks 3b–6:

| # | $\Phi$ | $|\psi_0| \le$ | $M_1 \le$ | $M_2 \le$ | $H_{11} \ge$ | $\det H \ge$ | $\tilde{D}_{\mathrm{ann}} \ge$ | Octree nodes (outB / $D>0$ / inTube) | Time (s) |
|---|---|---|---|---|---|---|---|---|---|
| 1 | $z^4$ | $2.745\times 10^{-7}$ | $2.936\times 10^{-8}$ | $5.453\times 10^{-10}$ | $1.748\times 10^{-1}$ | $9.286\times 10^{-8}$ | $5.331\times 10^{-13}$ | 439,646 (1,878 / 187,160 / 31,809) | 134.43 |
| 2 | $y^2$ | $5.197\times 10^{-8}$ | $6.341\times 10^{-9}$ | $1.180\times 10^{-10}$ | $5.224\times 10^{-2}$ | $5.040\times 10^{-8}$ | $8.448\times 10^{-13}$ | 475,830 (1,865 / 201,837 / 35,237) | 146.16 |
| 3 | $y^2 z$ | $2.463\times 10^{-8}$ | $1.519\times 10^{-9}$ | $2.813\times 10^{-11}$ | $7.305\times 10^{-2}$ | $3.524\times 10^{-9}$ | $6.440\times 10^{-14}$ | 383,798 (1,446 / 156,788 / 34,689) | 199.95 |
| 4 | $x^4$ | $6.962\times 10^{-8}$ | $1.328\times 10^{-8}$ | $2.455\times 10^{-10}$ | $6.672\times 10^{-2}$ | $2.807\times 10^{-10}$ | $1.517\times 10^{-13}$ | 907,544 (2,644 / 402,222 / 49,930) | 280.18 |
| 5 | $x^2 y^2$ | $1.002\times 10^{-7}$ | $2.331\times 10^{-8}$ | $4.313\times 10^{-10}$ | $9.304\times 10^{-2}$ | $3.291\times 10^{-11}$ | $6.096\times 10^{-14}$ | 1,184,372 (2,795 / 533,183 / 57,232) | 507.71 |
| 6 | $x^2 z^2$ | $8.059\times 10^{-8}$ | $1.070\times 10^{-8}$ | $1.980\times 10^{-10}$ | $5.785\times 10^{-2}$ | $2.608\times 10^{-8}$ | $1.733\times 10^{-13}$ | 591,164 (2,035 / 255,274 / 39,297) | 196.08 |
| 7 | $x y^3$ | $1.897\times 10^{-7}$ | $3.967\times 10^{-8}$ | $7.335\times 10^{-10}$ | $1.469\times 10^{-1}$ | $3.262\times 10^{-9}$ | $9.366\times 10^{-15}$ | 1,368,308 (2,893 / 619,265 / 63,020) | 739.22 |
| 8 | $y^4$ | $3.767\times 10^{-7}$ | $6.957\times 10^{-8}$ | $1.287\times 10^{-9}$ | $2.947\times 10^{-1}$ | $3.411\times 10^{-8}$ | $6.768\times 10^{-13}$ | 1,531,842 (2,857 / 697,024 / 67,064) | 1047.17 |
| 9 | $y^2 z^2$ | $4.305\times 10^{-8}$ | $5.706\times 10^{-9}$ | $1.058\times 10^{-10}$ | $6.586\times 10^{-2}$ | $4.203\times 10^{-10}$ | $3.690\times 10^{-14}$ | 694,190 (1,979 / 295,838 / 50,302) | 722.83 |

### Adversarial Negative Controls
To verify that the checker genuinely rejects invalid bounds and corrupted certificates, three negative-control mutations were tested on isolated copies:
1. Shifting the claimed upper bound $\bar{\Phi}_{\mathcal{O}}$ for $z^4$ downward by $1.0$ ($\sim 1.7\times 10^{-6}$ relative): rejected immediately at Check 3b (`FATAL [z^4]: psi0 fwd/bwd disjoint at seg 0!`, exit code 1).
2. Perturbing a $V_{\mathrm{poly}}$ coefficient for $y^2$: rejected at Check 4 (`FATAL [y^2]: Inner tube Hessian check FAILED`, exit code 1).
3. Perturbing an adjoint coefficient $\hat{a}$ for $y^2$: rejected at Check 4 (`FATAL [y^2]: Inner tube Hessian check FAILED`, exit code 1).

---

## 8. Reproduction

From inside `submission/`:
```bash
python3 -I verify.py
```
To spot-check a single observable (e.g., index `0` for $z^4$ or `1` for $y^2$):
```bash
python3 -I verify.py --obs 0
```

---

## 9. References

1. I. Tobasco, D. Goluskin, and C. R. Doering, "Optimal bounds and extremal trajectories for time averages in nonlinear dynamical systems," *Phys. Lett. A* **382** (2018), 382–386, https://arxiv.org/abs/1705.07096.
2. D. Goluskin, "Bounding averages rigorously using semidefinite programming: mean moments of the Lorenz system," *J. Nonlinear Sci.* **28** (2018), 621–651, https://arxiv.org/abs/1610.05335.
3. J. P. Parker and D. Goluskin, "Computation of minimal periods for ordinary differential equations," https://arxiv.org/abs/2510.13650.
4. D. Goluskin, "Bounding extrema over global attractors using polynomial optimisation," *Nonlinearity* **33** (2020), https://arxiv.org/abs/1807.09814.
5. O. Jenkinson, "Ergodic optimization in dynamical systems," *Ergodic Theory Dynam. Systems* **39** (2019), https://arxiv.org/abs/1712.02307.
6. Physics Commons Problem PC-90415: https://github.com/OpenRSI-Foundation/physics-commons/issues/3459.
