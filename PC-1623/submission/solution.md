# Sharp Operator-Valued Radial Lieb–Thirring Inequality, Full-Spectrum Sub-$4\pi$ Radial Resolution, Non-Abelian Menger-Curvature Identity, and Certified Two-Soliton Repulsion for PC-1623

**Problem:** Physics Commons PC-1623 — *Sharp two-dimensional fermionic kinetic-energy constant at $\gamma = 1$* (`https://openrsi.foundation/openrsi-physics/#commons/p/PC-001623`).

---

## Abstract and Scope

Let $\psi_1, \dots, \psi_N \in H^1(\mathbb{R}^2)$ be a finite orthonormal family in $L^2(\mathbb{R}^2)$ with single-particle density $\rho(x) = \sum_{j=1}^N |\psi_j(x)|^2$, and let $K_2$ be the sharp constant (independent of $N$) in the two-dimensional fermionic kinetic-energy inequality
$$
\sum_{j=1}^N \int_{\mathbb{R}^2} |\nabla \psi_j(x)|^2 \, dx \ge K_2 \int_{\mathbb{R}^2} \rho(x)^2 \, dx.
$$
Dually, $L_{1,2} = \frac{1}{4 K_2}$ is the sharp constant in the two-dimensional Lieb–Thirring inequality $\mathrm{Tr}(-\Delta + V)_- \le L_{1,2} \int_{\mathbb{R}^2} V_-(x)^2 \, dx$. Problem PC-1623 asks whether $K_2 = K_2^{(1)}$ (equivalently $L_{1,2} = L_{1,2}^{(1)}$), where $K_2^{(1)} = \|Q\|_2^2 / 2$ is attained at $N = 1$ by the unique positive radial 2D Townes soliton $-\Delta Q + Q = Q^3$.

Following Read and Schulz's September 2026 resolution of the one-dimensional $\gamma = 1$ conjecture (`arXiv:2609.10478`), which established $L_{1,1} = L_{1,1}^{(1)} = \frac{4}{3\sqrt{3}\pi}$ and lifted it to $L_{1,2} \le \frac{2}{\sqrt{3}} L_{1,2}^{\mathrm{cl}} \approx 1.1547005 \, L_{1,2}^{\mathrm{cl}}$, the unrestricted non-radial constant $K_2$ in $d = 2$ remains open within the $7.5\%$ window $L_{1,2}^{(1)} \approx 1.0739665 \, L_{1,2}^{\mathrm{cl}} \le L_{1,2} \le \frac{2}{\sqrt{3}} L_{1,2}^{\mathrm{cl}}$.

In this work we establish four rigorous advances on PC-1623:

1. **Theorem 1 (Sharp Operator-Valued 2D Radial Kinetic and Spectral Lieb–Thirring Inequality):** Using a cumulative-mass matrix flux adapted to the exact 2D Townes soliton profile, together with the Daleckii–Krein formula, Cauchy–Schwarz, the Hoffmann–Wielandt eigenvalue-derivative bound, and an exact Hamilton–Jacobi calibration, we prove that for every separable complex Hilbert space $\mathcal{H}$, every $N \ge 1$, and every orthonormal family $\Phi_1, \dots, \Phi_N \in L^2((0,\infty); \mathcal{H})$ with $\int_0^\infty y \|\Phi_j'(y)\|_{\mathcal{H}}^2 \, dy < \infty$,
   $$
   \sum_{j=1}^N \int_0^\infty 2y \|\Phi_j'(y)\|_{\mathcal{H}}^2 \, dy \ge \frac{K_2^{(1)}}{2\pi} \int_0^\infty \mathrm{Tr}_{\mathcal{H}}\!\left(R(y)^2\right) dy,
   $$
   where $R(y) f = \sum_{j=1}^N \langle \Phi_j(y), f \rangle_{\mathcal{H}} \, \Phi_j(y)$. The constant $K_2^{(1)} / (2\pi) = \|Q\|_2^2 / (4\pi)$ is **exact and sharp**.
   - **Corollary 1.1 (Complete Resolution of PC-1623 in the Radial Subspace):** For every $N \ge 1$ and every orthonormal family $\psi_1, \dots, \psi_N \in H^1_{\mathrm{rad}}(\mathbb{R}^2)$, $\sum_{j=1}^N \int_{\mathbb{R}^2} |\nabla \psi_j|^2 \, dx \ge K_2^{(1)} \int_{\mathbb{R}^2} \rho^2 \, dx$. Thus $K_2^{\mathrm{rad}} = K_2^{(1)}$ and $L_{1,2}^{(m=0)} = L_{1,2}^{(1)}$ **exactly**.
   - **Corollary 1.2 (Full-Spectrum Sharp 2D Lieb–Thirring Bound for Radial Potentials with $\|V_-\|_{L^1(\mathbb{R}^2)} \le 4\pi$):** Combining Theorem 1 with an exact Birman–Schwinger trace bound on every angular-momentum channel $|m| \ge 1$, we prove that every radial potential $V \in L^1_{\mathrm{rad}}(\mathbb{R}^2) \cap L^2_{\mathrm{rad}}(\mathbb{R}^2)$ satisfying the scale-invariant condition $\|V_-\|_{L^1(\mathbb{R}^2)} \le 4\pi$ has zero non-radial negative eigenvalues and satisfies the **full-spectrum** sharp 2D Lieb–Thirring inequality $\mathrm{Tr}(-\Delta + V)_- \le L_{1,2}^{(1)} \int_{\mathbb{R}^2} V_-^2 \, dx$. Since $\|Q\|_2^2 \approx 11.7008965 < 4\pi \approx 12.5663706$, this strictly contains an open $L^1$-neighborhood of the entire Townes soliton manifold.
   - **Corollary 1.3 (General Non-Radial Polar Hilbert–Schmidt Bound, Angular-Factor Correction, and Uniform Gap for $m \neq 0$):** Taking $\mathcal{H} = L^2(\mathbb{S}^1)$ yields for *every* (non-radial) orthonormal family $\psi_1, \dots, \psi_N \in H^1(\mathbb{R}^2)$ the sharp radial-derivative bound $\sum_{j=1}^N \int_{\mathbb{R}^2} |\partial_r \psi_j|^2 \, dx \ge \frac{K_2^{(1)}}{2\pi} \int_0^\infty \left(\iint_{\mathbb{S}^1 \times \mathbb{S}^1} |\gamma(r\omega, r\omega')|^2 \, d\omega \, d\omega'\right) r \, dr$. For separated profiles $\psi_j(r,\theta) = \chi(\theta) f_j(r)$ normalized by $\int_{\mathbb{S}^1} |\chi|^2 \, d\theta = 2\pi$, this gives $\sum_{j=1}^N \int_{\mathbb{R}^2} |\partial_r \psi_j|^2 \, dx \ge \frac{2\pi}{\int_{\mathbb{S}^1} |\chi|^4 \, d\theta} K_2^{(1)} \int_{\mathbb{R}^2} \rho^2 \, dx$ (which reduces to $K_2^{(1)}$ iff $|\chi| = 1$ a.e.). Furthermore, scaling the flux in (2.17) and absorbing the excess term into the centrifugal energy proves a **uniform positive gap** $K_2^{(m)} \ge \tau_m K_2^{(1)} > K_2^{(1)}$ over all $N \ge 1$ and all finite orthonormal families in every fixed angular-momentum sector $m \neq 0$, where $\tau_m = \frac{1 + \sqrt{1 + 4 m^2 / C_H}}{2}$ with $C_H = H_Q(1) = \frac{1}{M}\int_{\mathbb{R}^2} |x|^2 |\nabla Q|^2 \, dx \in [1.59375058, 1.59375302]$ (giving $\tau_1 \ge 1.4367229$ for $m = \pm 1$).

2. **Theorem 2 (Exact 2D Coulomb-Matrix / Non-Abelian Menger-Curvature Bogomol'nyi Identity):** For any finite orthonormal family $u_1, \dots, u_N \in H^1(\mathbb{R}^2)$ (with no symmetry assumptions) and any $\lambda > 0$, letting $\mathbf{A}(x) = \frac{1}{2\pi} \int_{\mathbb{R}^2} \frac{x-y}{|x-y|^2} U(y) U(y)^* \, dy$ solve $\nabla \cdot \mathbf{A} = U U^*$, we prove the exact identity
   $$
   \sum_{j=1}^N \int_{\mathbb{R}^2} |\nabla u_j|^2 \, dx = \lambda \int_{\mathbb{R}^2} \rho^2 \, dx - \lambda^2 I[\gamma] + \sum_{\mu=1}^2 \int_{\mathbb{R}^2} |\partial_\mu U + \lambda A_\mu U|^2 \, dx,
   $$
   where $I[\gamma] = \frac{1}{24\pi^2} \iiint_{(\mathbb{R}^2)^3} c(x,y,z)^2 \operatorname{Re}(\gamma(x,y)\gamma(y,z)\gamma(z,x)) \, dx \, dy \, dz$ is the non-Abelian Melnikov–Menger curvature functional. At $\lambda = 4\pi$, this identity saturates with **identically zero residual** (recovering $K_2^{\mathrm{cl}} = 2\pi$ exactly) on both the 2D homogeneous Fermi sea ($N \to \infty$) and the 2D Liouville/Cauchy soliton $u(x) = \pi^{-1/2}(1+|x|^2)^{-1}$ ($N = 1$).

3. **Theorem 3 (Asymptotic Two-Soliton Repulsion at the Critical FGL Threshold $(d=2, \gamma=1)$ and First-Order Local Stability):** Frank, Gontier, and Lewin (`arXiv:2002.04964`, `arXiv:2109.05984`) proved that for $\gamma > \max(0, 2 - d/2)$ (i.e. $\gamma > 1$ in $d = 2$), two widely separated solitons attract, yielding $L_{\gamma, 2}^{(2)} > L_{\gamma, 2}^{(1)}$. At the exact critical threshold $(d = 2, \gamma = 1)$, we prove an exact identity for two symmetrically orthonormalized Townes solitons separated by $R > 0$ and show that as $R \to \infty$,
   $$
   T(R) - K_2^{(1)} \int_{\mathbb{R}^2} \rho_R^2 \, dx = \frac{2\pi^3 \kappa^4}{\|Q\|_2^4} e^{-2R}\left(1 - O(R^{-1/2})\right) > 0,
   $$
   where $\kappa = \int_0^\infty I_0(r) Q(r)^3 r \, dr > 0$, rigorously proving asymptotic Pauli repulsion at the critical threshold. We also derive the exact second-variation formula for adding an infinitesimal orthogonal orbital to the Townes soliton.

4. **Theorem 4 (Outward-Rounded Interval Certification of the 2D Townes Constants and $N_-(-\Delta - Q^2) = 1$):** Using outward-rounded interval Taylor integration (`mpmath.iv`), elementary maximum-principle exponential tail enclosures for $w(r) = \sqrt{r} Q(r)$, and Sturm oscillation theory, we certify
   - $Q(0) \in [2.206200864650, \, 2.206200864656]$,
   - $\|Q\|_2^2 \in [11.7008963262, \, 11.7008967228] < 4\pi$,
   - $K_2^{(1)} \in [5.8504481631, \, 5.8504483614]$,
   - $L_{1,2}^{(1)} \in [0.042731767645, \, 0.042731769094]$,
   - $L_{1,2}^{(1)} / L_{1,2}^{\mathrm{cl}} \in [1.0739664584, \, 1.0739664949]$,
   - $C_H = H_Q(1) \in [1.59375058, \, 1.59375302]$ (yielding uniform sector gaps $\tau_1 \ge 1.4367229$, $\tau_2 \ge 2.1612643$),
   - and $N_-(-\Delta - Q^2) = 1$ (exact absence of any second negative eigenvalue in all angular-momentum channels $m \in \mathbb{Z}$).

**Honest Scope Note:** This manuscript does **not** claim to settle the unrestricted non-radial problem $K_2 = K_2^{(1)}$ for general non-radial multi-orbital families $\psi_1, \dots, \psi_N \in H^1(\mathbb{R}^2)$ or for radial potentials with $\|V_-\|_{L^1(\mathbb{R}^2)} > 4\pi$ having non-radial bound states. The best known universal upper bound for all potentials remains $L_{1,2} \le \frac{2}{\sqrt{3}} L_{1,2}^{\mathrm{cl}}$ (Read–Schulz, 2026). All claims proved here are stated with their exact hypotheses.

---

## 1. Preliminaries on the 2D Townes Soliton

Let $Q \in H^1(\mathbb{R}^2)$ be the unique (up to translation) positive radially symmetric solution of the cubic nonlinear Schrödinger equation
$$
-\Delta Q + Q = Q^3 \quad \text{in } \mathbb{R}^2, \qquad Q(x) = Q(|x|) > 0, \qquad \lim_{r \to \infty} Q(r) = 0.
$$
Existence, radial symmetry, strict radial decrease ($Q'(r) < 0$ for all $r > 0$), exponential decay, and uniqueness of $Q$ are classical (Gidas–Ni–Nirenberg 1981; Kwong 1989; McLeod 1993). Writing $Q = Q(r)$, $Q$ satisfies the radial ODE
$$
Q''(r) + \frac{1}{r} Q'(r) - Q(r) + Q(r)^3 = 0 \qquad (r > 0), \qquad Q'(0) = 0.
\tag{1.1}
$$
Multiplying (1.1) by $Q$ and by $x \cdot \nabla Q$ and integrating over $\mathbb{R}^2$ gives the Pohozaev identities
$$
M := \int_{\mathbb{R}^2} Q^2 \, dx = \int_{\mathbb{R}^2} |\nabla Q|^2 \, dx = \frac{1}{2} \int_{\mathbb{R}^2} Q^4 \, dx.
\tag{1.2}
$$
Consequently, the sharp $N = 1$ Gagliardo–Nirenberg (Weinstein 1983) constant and the corresponding one-particle Lieb–Thirring constant are
$$
K_2^{(1)} = \frac{M}{2}, \qquad L_{1,2}^{(1)} = \frac{1}{4 K_2^{(1)}} = \frac{1}{2 M}, \qquad L_{1,2}^{\mathrm{cl}} = \frac{1}{8\pi}, \qquad \frac{L_{1,2}^{(1)}}{L_{1,2}^{\mathrm{cl}}} = \frac{4\pi}{M}.
\tag{1.3}
$$
Throughout Section 2, we set the dimensionless sharp constant
$$
c_* := \frac{K_2^{(1)}}{2\pi} = \frac{M}{4\pi}.
\tag{1.4}
$$

---

## 2. Sharp Operator-Valued 2D Radial Lieb–Thirring Inequality

### 2.1. The Townes Cumulative-Mass Profile and Exact Energy Identity

Introduce the radial area coordinate $y := r^2 / 2 \in [0, \infty)$ (so $dy = r \, dr$, $\partial_r = r \partial_y = \sqrt{2y} \, \partial_y$). Define the normalized cumulative mass function of the Townes soliton:
$$
m_Q(y) := \frac{2\pi}{M} \int_0^{\sqrt{2y}} Q(t)^2 t \, dt = \frac{1}{2 c_*} \int_0^y Q(\sqrt{2s})^2 \, ds.
\tag{2.1}
$$
Since $Q > 0$ is smooth and exponentially decaying, $m_Q : [0, \infty) \to [0, 1)$ is a strictly increasing $C^\infty$ bijection with derivative
$$
p_Q(y) := m_Q'(y) = \frac{Q(\sqrt{2y})^2}{2 c_*} > 0.
\tag{2.2}
$$
Define the Townes flux function $q_Q : [0, 1) \to [0, \infty)$ implicitly by
$$
q_Q(m_Q(y)) := -\frac{r Q'(r)}{Q(r)}\bigg|_{r = \sqrt{2y}} = -2 y \frac{\frac{d}{dy} Q(\sqrt{2y})}{Q(\sqrt{2y})}.
\tag{2.3}
$$
Because $Q'(r) < 0$ for all $r > 0$ and $Q'(0) = 0$, we have $q_Q(0) = 0$ and $q_Q(s) > 0$ for all $s \in (0, 1)$, and $q_Q \in C^\infty([0, 1))$.

**Lemma 1 (Strict Monotonicity of $q_Q$ Beyond $c_*$).** *For every $y \ge 0$ (and hence every $s = m_Q(y) \in [0, 1)$), writing $r = \sqrt{2y}$,*
$$
q_Q'(m_Q(y)) - c_* = \frac{4 c_*}{Q(r)^4} \int_r^\infty \frac{(Q'(t))^2}{t} \, dt > 0.
\tag{2.4}
$$
*In particular, $q_Q'(s) > c_*$ everywhere on $[0, 1)$, with $q_Q'(0) = 2 c_* (1 - Q(0)^{-2}) > c_*$.*

*Proof.* Define the radial Lyapunov energy
$$
E(r) := \frac{1}{2} (Q'(r))^2 - \frac{1}{2} Q(r)^2 + \frac{1}{4} Q(r)^4.
$$
By (1.1), $E'(r) = Q'(r) (Q''(r) - Q(r) + Q(r)^3) = -\frac{1}{r} (Q'(r))^2 < 0$ for all $r > 0$. Since $Q(r), Q'(r) \to 0$ exponentially as $r \to \infty$, integrating from $r$ to $\infty$ yields
$$
E(r) = \int_r^\infty \frac{(Q'(t))^2}{t} \, dt > 0 \qquad \forall r \ge 0.
\tag{2.5}
$$
On the other hand, differentiating $q(r) := q_Q(m_Q(r^2/2)) = -r Q'(r) / Q(r)$ using (1.1) (i.e. $-(r Q'' + Q') = r(Q^3 - Q)$) gives
$$
\frac{dq}{dr} = -\frac{r Q'' + Q'}{Q} + \frac{r (Q')^2}{Q^2} = r\left(Q^2 - 1 + \frac{(Q')^2}{Q^2}\right).
\tag{2.6}
$$
Dividing by $\frac{d}{dr} m_Q(r^2/2) = \frac{r Q(r)^2}{2 c_*}$ produces
$$
q_Q'(m_Q(y)) = 2 c_* \left(1 + \frac{(Q'(r))^2 - Q(r)^2}{Q(r)^4}\right) = c_* + \frac{4 c_*}{Q(r)^4} \left(\frac{1}{2}(Q'(r))^2 - \frac{1}{2} Q(r)^2 + \frac{1}{4} Q(r)^4\right) = c_* + \frac{4 c_*}{Q(r)^4} E(r).
$$
Substituting (2.5) proves (2.4). At $r = 0$, $Q'(0) = 0$ and $E(0) > 0$ imply $Q(0)^2 > 2$, so $q_Q'(0) = 2 c_*(1 - Q(0)^{-2}) > c_*$. $\square$

---

### 2.2. Exact Algebraic Euler–Lagrange Identity and Hamilton–Jacobi Calibration

By Lemma 1, we may define strictly increasing $C^\infty$ functions $f_Q : [0, 1) \to [0, u_{\max})$ and $H_Q : [0, 1) \to [0, \infty)$ by
$$
f_Q(s) := \int_0^s \sqrt{q_Q'(t) - c_*} \, dt, \qquad H_Q(s) := \int_0^s q_Q(t)^2 \, dt, \qquad u_{\max} := \lim_{s \uparrow 1} f_Q(s) \in (0, \infty].
\tag{2.7}
$$
(In fact $u_{\max} < \infty$ because $q_Q'(s) \sim (2(1-s))^{-1}$ as $s \uparrow 1$, though our proof only evaluates $f_Q$ on compact subsets $[0, \alpha] \subset [0, 1)$.) Since $f_Q' > 0$ on $[0, 1)$, $f_Q$ has a smooth inverse $f_Q^{-1} : [0, u_{\max}) \to [0, 1)$, and we define
$$
W(u) := H_Q(f_Q^{-1}(u)), \qquad u_Q(y) := f_Q(m_Q(y)) \quad (y \ge 0).
\tag{2.8}
$$
Since both $m_Q : [0, \infty) \to [0, 1)$ and $f_Q : [0, 1) \to [0, u_{\max})$ are strictly increasing $C^\infty$ bijections, $u_Q : [0, \infty) \to [0, u_{\max})$ is a strictly increasing $C^\infty$ bijection with inverse $y_Q : [0, u_{\max}) \to [0, \infty)$.

**Lemma 2 (Exact Hamilton–Jacobi Calibration).** *Define $S : [0, u_{\max}) \to [0, \infty)$ by*
$$
S(u_Q(y)) := \frac{1}{2} W(u_Q(y)) + y^2 (u_Q'(y))^2 \qquad (y \ge 0).
\tag{2.9}
$$
*Then $S \in C^\infty([0, u_{\max}))$ satisfies $S(0) = 0$, $S(u) = O(u^2)$ as $u \downarrow 0$, and solves the exact Hamilton–Jacobi equation*
$$
S'(u_Q(y)) = 2 y \, u_Q'(y), \qquad S(u) - \frac{1}{4} \left(S'(u)\right)^2 = \frac{1}{2} W(u) \qquad \forall u \in [0, u_{\max}).
\tag{2.10}
$$
*Consequently, for any $\alpha \in (0, 1)$ and any locally Lipschitz function $u : [0, \infty) \to [0, f_Q(\alpha)]$ with $u(y) = O(y)$ as $y \downarrow 0$,*
$$
\int_0^\infty (u'(y))^2 \, dy \ge \frac{1}{2} \int_0^\infty \frac{W(u(y))}{y^2} \, dy.
\tag{2.11}
$$

*Proof.* Set $p(y) = m_Q'(y) = Q(\sqrt{2y})^2 / (2 c_*)$ and $q(y) = q_Q(m_Q(y)) = -r Q'(r) / Q(r)$. From (2.2), (2.3), and (2.6) we have the two exact first-order ODEs in $y = r^2 / 2$:
$$
p'(y) = \frac{1}{2 c_*} \frac{2 Q Q'}{r} = -\frac{q p}{y}, \qquad q'(y) = \frac{1}{r} \frac{dq}{dr} = Q^2 - 1 + \frac{q^2}{2 y} = 2 c_* p - 1 + \frac{q^2}{2 y}.
\tag{2.12}
$$
In particular, $q_Q'(m_Q(y)) = q'(y) / p(y) = 2 c_* - \frac{1}{p} + \frac{q^2}{2 y p}$, so the quantity $A(y) := (q_Q'(m_Q(y)) - c_*) p(y)$ equals
$$
A(y) = c_* p - 1 + \frac{q^2}{2 y}.
$$
Differentiating $A(y)$ and substituting (2.12) gives
$$
A'(y) = c_* p' + \frac{q q'}{y} - \frac{q^2}{2 y^2} = -\frac{c_* q p}{y} + \frac{q}{y}\left(2 c_* p - 1 + \frac{q^2}{2 y}\right) - \frac{q^2}{2 y^2} = \frac{c_* q p - q}{y} + \frac{q^3 - q^2}{2 y^2}.
$$
Meanwhile, since $m_Q'' = p' = -q p / y$, we have
$$
(q_Q'(m_Q) - c_*) m_Q'' = A(y)\left(-\frac{q}{y}\right) = -\frac{c_* q p - q}{y} - \frac{q^3}{2 y^2}.
$$
Adding these two identities cancels every term except $-\frac{q^2}{2 y^2}$:
$$
A'(y) + (q_Q'(m_Q(y)) - c_*) m_Q''(y) = 2 (q_Q'(m_Q) - c_*) m_Q'' + q_Q''(m_Q) (m_Q')^2 = -\frac{q(y)^2}{2 y^2}.
\tag{2.13}
$$
Now compute $u_Q''(y)$ from $u_Q'(y) = \sqrt{q_Q'(m_Q) - c_*} \, m_Q'$:
$$
2 u_Q''(y) = \frac{2 (q_Q'(m_Q) - c_*) m_Q'' + q_Q''(m_Q) (m_Q')^2}{\sqrt{q_Q'(m_Q) - c_*}} = -\frac{q(y)^2}{2 y^2 \sqrt{q_Q'(m_Q) - c_*}} = -\frac{W'(u_Q(y))}{2 y^2},
\tag{2.14}
$$
where the last equality uses $W'(u_Q) = H_Q'(m_Q) / f_Q'(m_Q) = q_Q(m_Q)^2 / \sqrt{q_Q'(m_Q) - c_*}$. Differentiating (2.9) with respect to $y$ and applying (2.14) immediately gives
$$
\frac{d}{dy} S(u_Q(y)) = \frac{1}{2} W'(u_Q) u_Q' + 2 y (u_Q')^2 + 2 y^2 u_Q' u_Q'' = u_Q' \left(\frac{1}{2} W'(u_Q) + 2 y^2 u_Q'' + 2 y u_Q'\right) = 2 y (u_Q'(y))^2.
$$
Dividing by $u_Q'(y) > 0$ yields $S'(u_Q(y)) = 2 y u_Q'(y)$, and substituting this into (2.9) proves $S(u) - \frac{1}{4}(S'(u))^2 = \frac{1}{2} W(u)$ identically on $[0, u_{\max})$.

Near $y = 0$, $u_Q(y) = \sqrt{q_Q'(0) - c_*} \, p_Q(0) y + O(y^2)$ with positive linear coefficient, $W(u_Q(y)) = O(y^3)$, and $y^2 (u_Q'(y))^2 = O(y^2)$, so $S(u) = O(u^2)$ as $u \downarrow 0$.

Finally, let $u : [0, \infty) \to [0, f_Q(\alpha)]$ be locally Lipschitz with $u(y) = O(y)$ as $y \downarrow 0$. Because $S$ is $C^\infty$ on $[0, f_Q(\alpha)]$, $S(u(y))/y$ is locally Lipschitz on $(0, \infty)$, and by (2.10), for a.e. $y > 0$,
$$
(u'(y))^2 - \frac{W(u(y))}{2 y^2} = (u'(y))^2 - \frac{S(u(y)) - \frac{1}{4}(S'(u(y)))^2}{y^2} = \left(u'(y) - \frac{S'(u(y))}{2 y}\right)^2 + \frac{d}{dy}\!\left(\frac{S(u(y))}{y}\right) \ge \frac{d}{dy}\!\left(\frac{S(u(y))}{y}\right).
$$
Integrating over $[\varepsilon, R]$ gives
$$
\int_\varepsilon^R \left((u'(y))^2 - \frac{W(u(y))}{2 y^2}\right) dy \ge \frac{S(u(R))}{R} - \frac{S(u(\varepsilon))}{\varepsilon}.
$$
Since $S \ge 0$, $\frac{S(u(R))}{R} \ge 0$ (and in fact $\to 0$ as $R \to \infty$ since $S$ is bounded on $[0, f_Q(\alpha)]$), while $S(u(\varepsilon)) / \varepsilon = O(\varepsilon) \to 0$ as $\varepsilon \downarrow 0$. Letting $\varepsilon \downarrow 0$ and $R \uparrow \infty$ proves (2.11). $\square$

---

### 2.3. Proof of Theorem 1 (Operator-Valued 2D Radial Kinetic and Spectral Inequality)

**Theorem 1 (Sharp Operator-Valued 2D Radial Kinetic Lieb–Thirring Inequality).** *Let $\mathcal{H}$ be a separable complex Hilbert space, let $N \ge 1$, and let $\Phi_1, \dots, \Phi_N \in L^2((0, \infty); \mathcal{H})$ be an orthonormal family with $\int_0^\infty y \|\Phi_j'(y)\|_{\mathcal{H}}^2 \, dy < \infty$. Define the non-negative finite-rank density operator $R(y)$ on $\mathcal{H}$ by*
$$
R(y) f := \sum_{j=1}^N \langle \Phi_j(y), f \rangle_{\mathcal{H}} \, \Phi_j(y), \qquad f \in \mathcal{H},
$$
*with inner product linear in the second argument. Then*
$$
\sum_{j=1}^N \int_0^\infty 2 y \|\Phi_j'(y)\|_{\mathcal{H}}^2 \, dy \ge \frac{K_2^{(1)}}{2\pi} \int_0^\infty \mathrm{Tr}_{\mathcal{H}}\!\left(R(y)^2\right) dy,
\tag{2.15}
$$
*where $K_2^{(1)} = \|Q\|_2^2 / 2$. The constant $K_2^{(1)} / (2\pi) = c_*$ is sharp, attained at $N = 1$ and $\dim \mathcal{H} = 1$ by $\Phi_1(y) = \sqrt{2\pi / M} \, Q(\sqrt{2y})$.*

*Proof.* **Step 1 (Density reduction).** Let $\mathcal{X}(\mathcal{H})$ denote the Hilbert space of functions $\Phi \in L^2((0,\infty); \mathcal{H})$ with norm $\|\Phi\|_{\mathcal{X}}^2 := \int_0^\infty (\|\Phi(y)\|_{\mathcal{H}}^2 + 2y \|\Phi'(y)\|_{\mathcal{H}}^2) \, dy < \infty$. Under $y = r^2 / 2$, scalar functions in $\mathcal{X}(\mathbb{C})$ correspond isometrically to radial functions in $H^1_{\mathrm{rad}}(\mathbb{R}^2)$, in which $C_c^\infty(\mathbb{R}^2)_{\mathrm{rad}}$ is dense; by Whitney's theorem, smooth radial functions on $\mathbb{R}^2$ are precisely smooth functions of $y = r^2 / 2$ on $[0, \infty)$. Expanding in an orthonormal basis of $\mathcal{H}$, truncating to a finite-dimensional subspace $\mathcal{H}_0 \subset \mathcal{H}$, approximating each component in $\mathcal{X}(\mathbb{C})$ by $C_c^\infty([0, \infty))$, and applying Gram–Schmidt orthonormalization shows that it suffices to prove (2.15) for orthonormal $\Phi_1, \dots, \Phi_N \in C_c^\infty([0, \infty); \mathcal{H}_0)$. Indeed, by the diamagnetic inequality $|\partial_y \|\Phi_j\|_{\mathcal{H}}| \le \|\Phi_j'\|_{\mathcal{H}}$ and the 2D Gagliardo–Nirenberg inequality on $H^1_{\mathrm{rad}}(\mathbb{R}^2)$, $\mathcal{X}(\mathcal{H}) \hookrightarrow L^4((0, \infty); \mathcal{H})$ continuously, so $\int_0^\infty \mathrm{Tr}_{\mathcal{H}}(R(y)^2) \, dy \le \int_0^\infty (\sum_j \|\Phi_j(y)\|_{\mathcal{H}}^2)^2 \, dy$ is continuous on $\mathcal{X}(\mathcal{H})^N$.

**Step 2 (Gram matrix, cumulative mass matrix, and polynomial flux identity).** For smooth compactly supported orthonormal $\Phi_1, \dots, \Phi_N \in C_c^\infty([0, \infty); \mathcal{H}_0)$, define $W(y) : \mathcal{H}_0 \to \mathbb{C}^N$ by $(W(y) f)_j := \langle \Phi_j(y), f \rangle_{\mathcal{H}}$, so $W^*(y) c = \sum_{j=1}^N c_j \Phi_j(y)$. Define the $N \times N$ Hermitian Gram matrix $P(y)$ and cumulative mass matrix $A(y)$ by
$$
P(y) := W(y) W(y)^* \quad \bigl(P_{ij}(y) = \langle \Phi_i(y), \Phi_j(y) \rangle_{\mathcal{H}}\bigr), \qquad A(y) := \int_0^y P(t) \, dt.
$$
Then $A \in C^\infty([0, \infty); \mathrm{Herm}_N)$ satisfies $A(0) = 0$, $A(\infty) = I_N$, $A'(y) = P(y) \ge 0$, $0 \le A(y) \le I_N$ for all $y \ge 0$, and $A(y) = O(y)$ as $y \downarrow 0$. Since $P = W W^*$ and $R = W^* W$ have the same nonzero eigenvalues,
$$
\mathrm{Tr}_{\mathcal{H}}\!\left(R(y)^2\right) = \mathrm{Tr}_{\mathbb{C}^N}\!\left(P(y)^2\right), \qquad \sum_{j=1}^N \|\Phi_j'(y)\|_{\mathcal{H}}^2 = \|W'(y)\|_{\mathrm{HS}}^2.
$$
Let $q(s) = \sum_{r=1}^D a_r s^r$ be any real polynomial with $q(0) = 0$, and set $H(s) := \int_0^s q(t)^2 \, dt$ (a polynomial with $H(s) = O(s^3)$ near $s = 0$). Define the smooth real scalar flux
$$
F_q(y) := \mathrm{Tr}\!\left(q(A(y)) P(y)\right) = \sum_{r=1}^D a_r \mathrm{Tr}\!\left(A(y)^r P(y)\right).
$$
Differentiating using $P' = W' W^* + W (W')^*$, $A' = P$, and cyclicity of the trace yields
$$
F_q'(y) = 2 \operatorname{Re}\mathrm{Tr}\!\left((q(A) W)^* W'\right) + \sum_{r=1}^D a_r \sum_{\ell=0}^{r-1} \mathrm{Tr}\!\left(A^\ell P A^{r-1-\ell} P\right).
$$
At any fixed $y > 0$, express $P(y)$ in an orthonormal eigenbasis of $A(y)$ with eigenvalues $\lambda_1, \dots, \lambda_N \in [0, 1]$: the double sum becomes $\sum_{i,j=1}^N |P_{ij}|^2 q[\lambda_i, \lambda_j]$, where $q[s,t] = (q(s)-q(t))/(s-t)$ for $s \neq t$ and $q[s,s] = q'(s)$. Completing the Hilbert–Schmidt square with $2y \|W'\|_{\mathrm{HS}}^2$ gives
$$
2 y \|W'(y)\|_{\mathrm{HS}}^2 + F_q'(y) = 2 y \left\|W'(y) + \frac{1}{2y} q(A(y)) W(y)\right\|_{\mathrm{HS}}^2 - \frac{1}{2y} \|q(A(y)) W(y)\|_{\mathrm{HS}}^2 + \sum_{i,j=1}^N |P_{ij}(y)|^2 q[\lambda_i, \lambda_j].
\tag{2.16}
$$
Observe that $\|q(A) W\|_{\mathrm{HS}}^2 = \mathrm{Tr}(q(A)^2 W W^*) = \mathrm{Tr}(q(A)^2 A') = \frac{d}{dy} \mathrm{Tr}(H(A(y)))$. Since $A(0) = 0$, $q(0) = 0$, and $\Phi_j$ has compact support, $F_q(0) = 0$ and $F_q(y) = 0$ for large $y$. Moreover, $H(s) = O(s^3)$ and $A(y) = O(y)$ as $y \downarrow 0$ imply $\frac{\mathrm{Tr}(H(A(y)))}{y} = O(y^2) \to 0$ as $y \downarrow 0$, while $\frac{\mathrm{Tr}(H(A(y)))}{y} = O(1/y) \to 0$ as $y \to \infty$. Integrating (2.16) over $(0, \infty)$ and integrating the $-\frac{1}{2y} \frac{d}{dy} \mathrm{Tr}(H(A))$ term by parts gives
$$
\sum_{j=1}^N \int_0^\infty 2y \|\Phi_j'(y)\|_{\mathcal{H}}^2 \, dy \ge \int_0^\infty \sum_{i,j=1}^N |P_{ij}(y)|^2 q[\lambda_i(y), \lambda_j(y)] \, dy - \frac{1}{2} \int_0^\infty \frac{\mathrm{Tr}(H(A(y)))}{y^2} \, dy.
\tag{2.17}
$$

**Step 3 ($\alpha$-regularization and passage from polynomials to $q_\alpha$).** Fix $\alpha \in (0, 1)$ and define
$$
q_\alpha(s) := q_Q(\alpha s) \in C^\infty([0, 1]), \qquad H_\alpha(s) := \int_0^s q_\alpha(t)^2 \, dt = \frac{1}{\alpha} H_Q(\alpha s).
$$
Then $q_\alpha(0) = 0$ and, by Lemma 1, $q_\alpha'(s) = \alpha q_Q'(\alpha s) > \alpha c_*$ for all $s \in [0, 1]$. Let $r_n$ be real polynomials converging uniformly to $q_\alpha'$ on $[0, 1]$, and set $q_n(s) := \int_0^s r_n(t) \, dt$. Then $q_n(0) = 0$, $q_n \to q_\alpha$ in $C^1([0, 1])$, $\sup_{s,t \in [0,1]} |q_n[s,t] - q_\alpha[s,t]| \le \|q_n' - q_\alpha'\|_\infty \to 0$, and $H_n(s) = \int_0^s q_n(t)^2 \, dt \le C s^3$ uniformly in $n$ on $[0, 1]$. Since $\sum_{i,j} |P_{ij}|^2 = \mathrm{Tr}(P^2) \in L^1(0, \infty)$ and $\lambda_k(y) = O(y)$ near $0$ with $\lambda_k(y) \le 1$, dominated convergence lets us pass to the limit $n \to \infty$ in (2.17):
$$
\sum_{j=1}^N \int_0^\infty 2y \|\Phi_j'(y)\|_{\mathcal{H}}^2 \, dy - \alpha c_* \int_0^\infty \mathrm{Tr}(P(y)^2) \, dy \ge \int_0^\infty \sum_{i,j=1}^N |P_{ij}(y)|^2 \left(q_\alpha[\lambda_i, \lambda_j] - \alpha c_*\right) dy - \frac{1}{2} \int_0^\infty \frac{\mathrm{Tr}(H_\alpha(A(y)))}{y^2} \, dy.
\tag{2.18}
$$

**Step 4 (Cauchy–Schwarz, Daleckii–Krein, and Hoffmann–Wielandt eigenvalue decoupling).** Define $f_\alpha \in C^\infty([0, 1])$ by
$$
f_\alpha(s) := \int_0^s \sqrt{q_\alpha'(t) - \alpha c_*} \, dt = \frac{1}{\sqrt{\alpha}} f_Q(\alpha s).
$$
For every $s, t \in [0, 1]$, Cauchy–Schwarz yields
$$
\left(f_\alpha[s, t]\right)^2 = \left(\frac{1}{s - t} \int_t^s \sqrt{q_\alpha'(\tau) - \alpha c_*} \, d\tau\right)^2 \le \frac{1}{s - t} \int_t^s (q_\alpha'(\tau) - \alpha c_*) \, d\tau = q_\alpha[s, t] - \alpha c_*.
\tag{2.19}
$$
Consider the smooth Hermitian matrix path $Y(y) := f_\alpha(A(y))$ on $[0, \infty)$. By the Daleckii–Krein formula (obtained directly from polynomial approximation of $f_\alpha$), in an eigenbasis of $A(y)$ we have $(Y'(y))_{ij} = f_\alpha[\lambda_i, \lambda_j] P_{ij}(y)$, and hence
$$
\sum_{i,j=1}^N |P_{ij}(y)|^2 \left(q_\alpha[\lambda_i, \lambda_j] - \alpha c_*\right) \ge \sum_{i,j=1}^N |P_{ij}(y)|^2 \left(f_\alpha[\lambda_i, \lambda_j]\right)^2 = \|Y'(y)\|_{\mathrm{HS}}^2.
\tag{2.20}
$$
Let $\lambda_1(y) \le \dots \le \lambda_N(y)$ be the ordered eigenvalues of $A(y)$, and $\mu_k(y) := f_\alpha(\lambda_k(y))$ the ordered eigenvalues of $Y(y)$. Because $Y$ is locally Lipschitz, Weyl's inequality implies that each $\mu_k$ is locally Lipschitz on $[0, \infty)$ (hence differentiable a.e.), and the Hoffmann–Wielandt inequality gives for all $y \ge 0$ and $h > 0$:
$$
\sum_{k=1}^N \left(\frac{\mu_k(y + h) - \mu_k(y)}{h}\right)^2 \le \left\|\frac{Y(y + h) - Y(y)}{h}\right\|_{\mathrm{HS}}^2.
$$
Letting $h \downarrow 0$ yields $\sum_{k=1}^N (\mu_k'(y))^2 \le \|Y'(y)\|_{\mathrm{HS}}^2$ for a.e. $y > 0$.

**Step 5 (Hamilton–Jacobi calibration and $\alpha \uparrow 1$).** Set $u_k(y) := \sqrt{\alpha} \, \mu_k(y) = f_Q(\alpha \lambda_k(y)) \in [0, f_Q(\alpha)]$. Then each $u_k$ is locally Lipschitz on $[0, \infty)$ with $u_k(y) = O(y)$ as $y \downarrow 0$, and $H_\alpha(\lambda_k(y)) = \frac{1}{\alpha} H_Q(\alpha \lambda_k(y)) = \frac{1}{\alpha} W(u_k(y))$. Substituting (2.20) and the Hoffmann–Wielandt bound into (2.18) yields
$$
\sum_{j=1}^N \int_0^\infty 2y \|\Phi_j'(y)\|_{\mathcal{H}}^2 \, dy - \alpha c_* \int_0^\infty \mathrm{Tr}(P(y)^2) \, dy \ge \frac{1}{\alpha} \sum_{k=1}^N \int_0^\infty \left((u_k'(y))^2 - \frac{W(u_k(y))}{2 y^2}\right) dy \ge 0,
$$
where the final inequality is Lemma 2 (2.11) applied independently to each $k = 1, \dots, N$. Dividing by $1$ and letting $\alpha \uparrow 1$ proves (2.15). Sharpness follows at $N = 1, \dim\mathcal{H} = 1$ from $\Phi_1(y) = \sqrt{2\pi / M} \, Q(\sqrt{2y})$, for which $\int_0^\infty 2y (\Phi_1')^2 \, dy = \frac{1}{M} \int_{\mathbb{R}^2} |\nabla Q|^2 \, dx = 1$ and $\int_0^\infty \Phi_1^4 \, dy = \frac{2\pi}{M^2} \int_{\mathbb{R}^2} Q^4 \, dx = \frac{4\pi}{M} = c_*^{-1}$. $\square$

---

### 2.4. Dual Spectral Formulation and Corollaries

**Theorem 1' (Sharp Operator-Valued 2D Radial Spectral Lieb–Thirring Inequality).** *Let $\mathcal{H}$ be a separable complex Hilbert space, and let $y \mapsto \mathcal{V}(y)$ be a strongly measurable family of nonnegative compact self-adjoint operators on $\mathcal{H}$ with $\int_0^\infty \mathrm{Tr}_{\mathcal{H}}(\mathcal{V}(y)^2) \, dy < \infty$. Let $H_{\mathrm{rad}} := -2 \frac{d}{dy}(y \frac{d}{dy}) \otimes I_{\mathcal{H}}$ be the Friedrichs self-adjoint operator on $L^2((0, \infty); \mathcal{H})$ associated with the closed quadratic form $\int_0^\infty 2y \|\Phi'(y)\|_{\mathcal{H}}^2 \, dy$. Then*
$$
\mathrm{Tr}_{L^2((0,\infty);\mathcal{H})}\!\left(H_{\mathrm{rad}} - \mathcal{V}\right)_- \le 2\pi L_{1,2}^{(1)} \int_0^\infty \mathrm{Tr}_{\mathcal{H}}\!\left(\mathcal{V}(y)^2\right) dy,
\tag{2.21}
$$
*with the exact sharp constant $2\pi L_{1,2}^{(1)} = \frac{\pi}{\|Q\|_2^2}$.*

*Proof.* By the variational principle, for any finite orthonormal family $\Phi_1, \dots, \Phi_N$ in the form domain of $H_{\mathrm{rad}}$,
$$
\sum_{j=1}^N \langle \Phi_j, (\mathcal{V} - H_{\mathrm{rad}}) \Phi_j \rangle = \int_0^\infty \mathrm{Tr}_{\mathcal{H}}(\mathcal{V}(y) R(y)) \, dy - \sum_{j=1}^N \int_0^\infty 2y \|\Phi_j'(y)\|_{\mathcal{H}}^2 \, dy.
$$
Applying Theorem 1 and Cauchy–Schwarz for the Hilbert–Schmidt inner product $\mathrm{Tr}_{\mathcal{H}}(\mathcal{V} R) \le \frac{1}{4 c_*} \mathrm{Tr}_{\mathcal{H}}(\mathcal{V}^2) + c_* \mathrm{Tr}_{\mathcal{H}}(R^2)$ yields
$$
\sum_{j=1}^N \langle \Phi_j, (\mathcal{V} - H_{\mathrm{rad}}) \Phi_j \rangle \le \frac{1}{4 c_*} \int_0^\infty \mathrm{Tr}_{\mathcal{H}}(\mathcal{V}(y)^2) \, dy = 2\pi L_{1,2}^{(1)} \int_0^\infty \mathrm{Tr}_{\mathcal{H}}(\mathcal{V}(y)^2) \, dy.
$$
Taking the supremum over all finite orthonormal families proves (2.21). $\square$

**Corollary 1.1 (Complete Resolution of PC-1623 in the Radial Subspace).** *For every $N \ge 1$ and every finite orthonormal family $\psi_1, \dots, \psi_N \in H^1_{\mathrm{rad}}(\mathbb{R}^2)$,*
$$
\sum_{j=1}^N \int_{\mathbb{R}^2} |\nabla \psi_j(x)|^2 \, dx \ge K_2^{(1)} \int_{\mathbb{R}^2} \rho(x)^2 \, dx.
$$
*Dually, for every real radial potential $V \in L^2_{\mathrm{rad}}(\mathbb{R}^2)$, the negative $s$-wave ($m = 0$) eigenvalues $\{E_{k,0}\}$ of $-\Delta + V$ satisfy*
$$
\sum_{k \ge 1} |E_{k,0}| \le L_{1,2}^{(1)} \int_{\mathbb{R}^2} V_-(x)^2 \, dx.
$$

*Proof.* Take $\mathcal{H} = \mathbb{C}$ and $\Phi_j(y) := \sqrt{2\pi} \, \psi_j(\sqrt{2y})$. Then $\int_0^\infty |\Phi_j|^2 \, dy = \int_{\mathbb{R}^2} |\psi_j|^2 \, dx$, $\int_0^\infty 2y |\Phi_j'|^2 \, dy = \int_{\mathbb{R}^2} |\nabla \psi_j|^2 \, dx$, and $\int_0^\infty (\sum_j |\Phi_j|^2)^2 \, dy = 2\pi \int_{\mathbb{R}^2} \rho^2 \, dx$, so Theorem 1 gives $\sum_j \int |\nabla \psi_j|^2 \, dx \ge \frac{K_2^{(1)}}{2\pi} \cdot 2\pi \int \rho^2 \, dx = K_2^{(1)} \int \rho^2 \, dx$. The dual statement follows from Theorem 1' with $\mathcal{V}(y) = V_-(\sqrt{2y})$, noting $2\pi \int_0^\infty V_-(\sqrt{2y})^2 \, dy = \int_{\mathbb{R}^2} V_-^2 \, dx$. $\square$

**Corollary 1.2 (Full-Spectrum Sharp 2D Lieb–Thirring Inequality for Radial Potentials with $\|V_-\|_{L^1(\mathbb{R}^2)} \le 4\pi$).** *Let $V \in L^1_{\mathrm{rad}}(\mathbb{R}^2) \cap L^2_{\mathrm{rad}}(\mathbb{R}^2)$ be a real radial potential satisfying the scale-invariant threshold*
$$
\int_{\mathbb{R}^2} V_-(x) \, dx \le 4\pi.
\tag{2.22}
$$
*Then every non-radial angular-momentum channel $|m| \ge 1$ of $-\Delta + V$ has no negative eigenvalues, and the full 2D Schrödinger operator $-\Delta + V$ satisfies the sharp Lieb–Thirring inequality*
$$
\mathrm{Tr}_{L^2(\mathbb{R}^2)}(-\Delta + V)_- = \sum_{j \ge 1} |E_j(-\Delta + V)| \le L_{1,2}^{(1)} \int_{\mathbb{R}^2} V_-(x)^2 \, dx.
\tag{2.23}
$$
*In particular, since $\|Q\|_2^2 \approx 11.7008965 < 4\pi \approx 12.5663706$ (certified in Theorem 4), (2.23) holds with the exact Townes constant on an open $L^1$-neighborhood of the entire Townes soliton manifold $\{ -\beta^2 Q(\beta \cdot)^2 : \beta > 0 \}$.*

*Proof.* Decompose $L^2(\mathbb{R}^2) = \bigoplus_{m \in \mathbb{Z}} L^2((0,\infty), r \, dr) \otimes \mathbb{C} e^{i m \theta}$. On channel $m \in \mathbb{Z}$, substituting $u(r) = r^{-1/2} \phi(r)$ gives the unitarily equivalent operator $H_m = -\frac{d^2}{dr^2} + \frac{m^2 - 1/4}{r^2} + V(r)$ on $L^2(0, \infty)$ (with Dirichlet boundary condition at $0$ for $|m| \ge 1$). Fix $|m| \ge 1$ and set $W := V_- \ge 0$; we may assume $W \not\equiv 0$. The operator $H_m^0 := -\frac{d^2}{dr^2} + \frac{m^2 - 1/4}{r^2}$ on $L^2(0, \infty)$ has positive Green's kernel
$$
G_m(r, s) = \frac{1}{2 |m|} \sqrt{r s} \left(\frac{\min(r, s)}{\max(r, s)}\right)^{|m|} > 0 \qquad (r, s > 0).
$$
Let $K_m := W^{1/2} (H_m^0)^{-1} W^{1/2}$ be the Birman–Schwinger operator on $L^2(0, \infty)$. It is a positive trace-class integral operator with kernel $W(r)^{1/2} G_m(r, s) W(s)^{1/2}$ and trace
$$
\mathrm{Tr}(K_m) = \int_0^\infty G_m(r, r) W(r) \, dr = \frac{1}{2 |m|} \int_0^\infty r W(r) \, dr = \frac{1}{4\pi |m|} \int_{\mathbb{R}^2} V_-(x) \, dx \le \frac{1}{|m|} \le 1.
$$
Because $W \in L^1 \cap L^2$ is non-zero, the support of $W$ has positive Lebesgue measure, so the strictly positive kernel $G_m(r, s)$ has at least two nonzero eigenvalues on $\operatorname{supp}(W)$ (indeed, $G_m(r, s)$ is not of rank $1$, since for any $0 < r_1 < r_2$ in the essential support of $W$, $\det\bigl[G_m(r_i, r_j)\bigr]_{i,j=1}^2 = \frac{r_1 r_2}{4 m^2}(1 - (r_1/r_2)^{2|m|}) > 0$). Hence $K_m$ has at least two strictly positive eigenvalues, so its operator norm satisfies the strict inequality $\|K_m\|_{\mathrm{op}} < \mathrm{Tr}(K_m) \le 1$. By the Birman–Schwinger principle, $H_m \ge -\frac{d^2}{dr^2} + \frac{m^2 - 1/4}{r^2} - W$ has no negative eigenvalues for any $|m| \ge 1$. Thus $\mathrm{Tr}(-\Delta + V)_- = \mathrm{Tr}(H_0)_-$ and Corollary 1.1 yields (2.23). $\square$

**Corollary 1.3 (Non-Radial Polar Hilbert–Schmidt Bound, Exact Angular-Factor Scalar Density Inequality, and Uniform Gap for $m \neq 0$).**
*(a) (Polar Hilbert–Schmidt radial-derivative bound): For every $N \ge 1$ and every finite orthonormal family $\psi_1, \dots, \psi_N \in H^1(\mathbb{R}^2)$ (with no symmetry assumption), letting $\gamma(x, y) = \sum_{j=1}^N \psi_j(x) \overline{\psi_j(y)}$,*
$$
\sum_{j=1}^N \int_{\mathbb{R}^2} |\partial_r \psi_j(x)|^2 \, dx \ge \frac{K_2^{(1)}}{2\pi} \int_0^\infty \left(\iint_{\mathbb{S}^1 \times \mathbb{S}^1} |\gamma(r \omega, r \omega')|^2 \, d\omega \, d\omega'\right) r \, dr.
\tag{2.24}
$$
*(b) (Separated angular profiles): If $\psi_j(r, \theta) = \chi(\theta) f_j(r)$ for a fixed angular profile $\chi \in L^4(\mathbb{S}^1)$ normalized by $\int_{\mathbb{S}^1} |\chi(\theta)|^2 \, d\theta = 2\pi$, then*
$$
\sum_{j=1}^N \int_{\mathbb{R}^2} |\partial_r \psi_j(x)|^2 \, dx \ge \frac{2\pi}{\int_{\mathbb{S}^1} |\chi(\theta)|^4 \, d\theta} \, K_2^{(1)} \int_{\mathbb{R}^2} \rho(x)^2 \, dx.
\tag{2.25}
$$
*By Cauchy–Schwarz, $\int_{\mathbb{S}^1} |\chi(\theta)|^4 \, d\theta \ge 2\pi$, with equality (so that the prefactor equals $K_2^{(1)}$) if and only if $|\chi(\theta)| = 1$ for a.e. $\theta \in \mathbb{S}^1$ (for instance $\chi(\theta) = e^{i m \theta}$).*

*(c) (Uniform positive gap in every fixed angular-momentum sector $m \neq 0$): Define the finite-rank infimum in the angular-momentum sector $H^1_m(\mathbb{R}^2) := \{ \psi(r,\theta) = (2\pi)^{-1/2} e^{i m \theta} \Phi(r^2/2) \in H^1(\mathbb{R}^2) \}$ by*
$$
K_2^{(m)} := \inf_{N \ge 1} \inf_{\substack{\psi_1, \dots, \psi_N \in H^1_m(\mathbb{R}^2) \\ \langle \psi_i, \psi_j \rangle = \delta_{ij}}} \frac{\sum_{j=1}^N \int_{\mathbb{R}^2} |\nabla \psi_j(x)|^2 \, dx}{\int_{\mathbb{R}^2} \rho(x)^2 \, dx}.
$$
*Set the finite Townes moment constant*
$$
C_H := H_Q(1) = \int_0^1 q_Q(t)^2 \, dt = \frac{1}{M} \int_{\mathbb{R}^2} |x|^2 |\nabla Q(x)|^2 \, dx \in (0, \infty).
\tag{2.26}
$$
*Then for every $m \in \mathbb{Z} \setminus \{0\}$, uniformly over all $N \ge 1$ and all finite orthonormal families in $H^1_m(\mathbb{R}^2)$,*
$$
K_2^{(m)} \ge \tau_m K_2^{(1)} > K_2^{(1)}, \qquad \text{where} \quad \tau_m := \frac{1 + \sqrt{1 + 4 m^2 / C_H}}{2} > 1.
\tag{2.27}
$$
*(In Theorem 4 we certify $C_H \in [1.59375058, 1.59375302]$, giving explicit uniform lower bounds $\tau_1 \ge 1.4367229$ and $\tau_2 \ge 2.1612643$.)*

*Proof.* (a) Apply Theorem 1 with $\mathcal{H} = L^2(\mathbb{S}^1, d\theta)$ and $\Phi_j(y)(\theta) := \psi_j(\sqrt{2y}, \theta)$. Then $\mathrm{Tr}_{\mathcal{H}}(R(y)^2) = \iint_{\mathbb{S}^1 \times \mathbb{S}^1} |\gamma(r\omega, r\omega')|^2 \, d\omega \, d\omega'$ with $r = \sqrt{2y}$, giving (2.24).

(b) When $\psi_j(r, \theta) = \chi(\theta) f_j(r)$ with $\int_{\mathbb{S}^1} |\chi(\theta)|^2 \, d\theta = 2\pi$, set $F(r) := \sum_{j=1}^N |f_j(r)|^2$. Then $\rho(r, \theta) = |\chi(\theta)|^2 F(r)$, so
$$
\int_{\mathbb{R}^2} \rho(x)^2 \, dx = \left(\int_{\mathbb{S}^1} |\chi(\theta)|^4 \, d\theta\right) \int_0^\infty F(r)^2 r \, dr,
$$
whereas $\iint_{\mathbb{S}^1 \times \mathbb{S}^1} |\gamma(r\omega, r\omega')|^2 \, d\omega \, d\omega' = \left(\int_{\mathbb{S}^1} |\chi(\theta)|^2 \, d\theta\right)^2 F(r)^2 = 4\pi^2 F(r)^2$. Substituting into (2.24) gives
$$
\sum_{j=1}^N \int_{\mathbb{R}^2} |\partial_r \psi_j|^2 \, dx \ge \frac{K_2^{(1)}}{2\pi} \cdot 4\pi^2 \int_0^\infty F(r)^2 r \, dr = \frac{2\pi}{\int_{\mathbb{S}^1} |\chi(\theta)|^4 \, d\theta} \, K_2^{(1)} \int_{\mathbb{R}^2} \rho^2 \, dx,
$$
proving (2.25). The factor $\frac{2\pi}{\int_{\mathbb{S}^1} |\chi|^4 d\theta}$ is indispensable when $|\chi|$ is non-constant: for example, with $f(r) = \pi^{-1/2} r e^{-r^2/2}$ and $\chi(\theta) = 5^{-1/2}(1 + 2\cos\theta + 2\cos 2\theta)$, $\psi = f\chi$ has $\|\psi\|_2^2 = 1$, $\int_{\mathbb{S}^1} |\chi|^2 d\theta = 2\pi$, $\int_{\mathbb{S}^1} |\chi|^4 d\theta = \frac{34\pi}{5}$, $\int_{\mathbb{R}^2} |\partial_r \psi|^2 dx = 1$, and $\int_{\mathbb{R}^2} \rho^2 dx = \frac{17}{20\pi}$, yielding the radial kinetic ratio $\frac{20\pi}{17} \approx 3.6960 < K_2^{(1)} \approx 5.8504$, whereas (2.25) holds cleanly since $\frac{5}{17} K_2^{(1)} \approx 1.7207 < \frac{20\pi}{17}$.

(c) Fix $m \in \mathbb{Z} \setminus \{0\}$. Writing $\psi_j(r, \theta) = (2\pi)^{-1/2} e^{i m \theta} \Phi_j(y)$ ($y = r^2 / 2$), each $\Phi_j$ lies in the Hilbert space $\mathcal{D}_m := \{ \Phi \in L^2(0, \infty) : \int_0^\infty (|\Phi|^2 + 2y |\Phi'|^2 + \frac{m^2}{2y}|\Phi|^2) \, dy < \infty \}$, with
$$
T_{\mathrm{rad}} := \sum_{j=1}^N \int_{\mathbb{R}^2} |\partial_r \psi_j|^2 \, dx = \sum_{j=1}^N \int_0^\infty 2y |\Phi_j'(y)|^2 \, dy, \qquad
T_{\mathrm{cent}} := \sum_{j=1}^N \int_{\mathbb{R}^2} \frac{m^2}{r^2} |\psi_j|^2 \, dx = \frac{m^2}{2} \int_0^\infty \frac{\mathrm{Tr}(P(y))}{y} \, dy,
$$
and $\int_0^\infty \mathrm{Tr}(P(y)^2) \, dy = 2\pi \int_{\mathbb{R}^2} \rho^2 \, dx$ (as $|e^{im\theta}| = 1$). We first observe that $C_c^\infty((0, \infty))$ is dense in $\mathcal{D}_m$: taking a smooth cutoff $\chi_\delta(y)$ equal to $0$ on $[0, \delta]$ and $1$ on $[2\delta, \infty)$ with $0 \le \chi_\delta' \le 2/\delta$, we have on $[\delta, 2\delta]$ that $2y (\chi_\delta')^2 \le 4\delta \cdot 4/\delta^2 = 16/\delta \le 32/y$, so $\int_0^\infty 2y |\chi_\delta' \Phi|^2 \, dy \le 32 \int_\delta^{2\delta} \frac{|\Phi(y)|^2}{y} \, dy \to 0$ as $\delta \downarrow 0$ by dominated convergence (since $|\Phi|^2/y \in L^1(0, \infty)$). Truncating smoothly at $\infty$ with $\eta_R(y) = \chi_1(2 - y/R)$ (where $\int_R^{2R} 2y |\eta_R' \Phi|^2 \, dy \le \frac{16}{R} \int_R^{2R} |\Phi|^2 \, dy \to 0$), mollifying on $(0, \infty)$, and applying Gram–Schmidt reduces the proof of (2.27) to orthonormal $\Phi_1, \dots, \Phi_N \in C_c^\infty((0, \infty))$.

For $\Phi_1, \dots, \Phi_N \in C_c^\infty((0, \infty))$, $A(y) = \int_0^y P(t) \, dt$ vanishes identically near $y = 0$ and equals $I_N$ for large $y$, so integration by parts gives
$$
T_{\mathrm{cent}} = \frac{m^2}{2} \int_0^\infty \frac{\mathrm{Tr}(A'(y))}{y} \, dy = \frac{m^2}{2} \left[\frac{\mathrm{Tr}(A(y))}{y}\right]_0^\infty + \frac{m^2}{2} \int_0^\infty \frac{\mathrm{Tr}(A(y))}{y^2} \, dy = \frac{m^2}{2} \int_0^\infty \frac{\mathrm{Tr}(A(y))}{y^2} \, dy.
\tag{2.28}
$$
Now fix $\alpha \in (0, 1)$ and $\tau > 1$. Scaling the polynomial flux $q_n \mapsto \tau q_n$ in Step 2 (equation (2.17)) multiplies the linear flux term by $\tau$ and the quadratic $H$-term by $\tau^2$; passing $n \to \infty$ as in Step 3 yields
$$
T_{\mathrm{rad}} \ge \tau \int_0^\infty \sum_{i,j=1}^N |P_{ij}(y)|^2 q_\alpha[\lambda_i, \lambda_j] \, dy - \frac{\tau^2}{2} \int_0^\infty \frac{\mathrm{Tr}(H_\alpha(A(y)))}{y^2} \, dy.
$$
Rearranging this inequality and applying Steps 4–5 of Theorem 1 (which established that the parenthesized expression below is nonnegative for every $\alpha \in (0, 1)$) gives
$$
\begin{aligned}
T_{\mathrm{rad}} - \tau \alpha c_* \int_0^\infty \mathrm{Tr}(P(y)^2) \, dy
&\ge \tau \left(\int_0^\infty \sum_{i,j=1}^N |P_{ij}|^2 \left(q_\alpha[\lambda_i, \lambda_j] - \alpha c_*\right) dy - \frac{1}{2} \int_0^\infty \frac{\mathrm{Tr}(H_\alpha(A))}{y^2} \, dy\right) \\
&\quad - \frac{\tau(\tau - 1)}{2} \int_0^\infty \frac{\mathrm{Tr}(H_\alpha(A(y)))}{y^2} \, dy \\
&\ge -\frac{\tau(\tau - 1)}{2} \int_0^\infty \frac{\mathrm{Tr}(H_\alpha(A(y)))}{y^2} \, dy.
\end{aligned}
$$
By Lemma 1, $q_Q(t) \ge 0$ is strictly increasing on $[0, 1)$, so $H_Q(u) = \int_0^u q_Q(t)^2 \, dt$ is convex on $[0, 1]$ with $H_Q(0) = 0$. Moreover, changing variables $t = m_Q(r^2 / 2)$ ($dt = \frac{2\pi}{M} Q(r)^2 r \, dr$) confirms that $C_H$ is finite:
$$
C_H = H_Q(1) = \int_0^1 q_Q(t)^2 \, dt = \frac{2\pi}{M} \int_0^\infty \left(\frac{r Q'(r)}{Q(r)}\right)^2 Q(r)^2 r \, dr = \frac{2\pi}{M} \int_0^\infty r^3 (Q'(r))^2 \, dr = \frac{1}{M} \int_{\mathbb{R}^2} |x|^2 |\nabla Q(x)|^2 \, dx < \infty.
$$
By convexity of $H_Q$ with $H_Q(0) = 0$, $H_Q(u) \le C_H u$ for all $u \in [0, 1]$. Consequently, for every $s \in [0, 1]$ and every $\alpha \in (0, 1)$,
$$
H_\alpha(s) = \frac{1}{\alpha} H_Q(\alpha s) \le \frac{1}{\alpha} (C_H \alpha s) = C_H s.
\tag{2.29}
$$
Because $0 \le A(y) \le I_N$ has all eigenvalues in $[0, 1]$, (2.29) yields $\mathrm{Tr}(H_\alpha(A(y))) \le C_H \mathrm{Tr}(A(y))$ for every $y > 0$. Combining this with (2.28) at $\tau = \tau_m$ (which solves $\tau_m(\tau_m - 1) C_H = m^2$) gives
$$
T_{\mathrm{rad}} + T_{\mathrm{cent}} - \tau_m \alpha c_* \int_0^\infty \mathrm{Tr}(P(y)^2) \, dy \ge \frac{1}{2} \int_0^\infty \frac{\left(m^2 - \tau_m(\tau_m - 1) C_H\right) \mathrm{Tr}(A(y))}{y^2} \, dy = 0.
$$
Letting $\alpha \uparrow 1$ and using $c_* \int_0^\infty \mathrm{Tr}(P^2) \, dy = K_2^{(1)} \int_{\mathbb{R}^2} \rho^2 \, dx$ proves $\sum_{j=1}^N \int_{\mathbb{R}^2} |\nabla \psi_j|^2 \, dx \ge \tau_m K_2^{(1)} \int_{\mathbb{R}^2} \rho^2 \, dx$ for every finite orthonormal family in $H^1_m(\mathbb{R}^2)$, establishing (2.27). $\square$

---

## 3. Exact 2D Coulomb-Matrix / Non-Abelian Menger-Curvature Bogomol'nyi Identity

We next establish a genuinely two-dimensional, non-radial exact kinetic-energy identity for arbitrary orthonormal families in $H^1(\mathbb{R}^2)$ that simultaneously saturates the exact semiclassical constant $K_2^{\mathrm{cl}} = 2\pi$ on both the 2D homogeneous Fermi sea ($N \to \infty$) and the 2D Liouville/Cauchy soliton ($N = 1$).

**Theorem 2 (2D Coulomb-Matrix / Non-Abelian Menger-Curvature Identity).** *Let $u_1, \dots, u_N \in H^1(\mathbb{R}^2)$ be an orthonormal family in $L^2(\mathbb{R}^2)$ with $U(x) = (u_1(x), \dots, u_N(x))^{\mathsf T}$, $\rho(x) = |U(x)|^2$, and $\gamma(x, y) = \sum_{j=1}^N u_j(x) \overline{u_j(y)}$. Define the $N \times N$ Hermitian matrix-valued 2D Coulomb vector field $\mathbf{A}(x) = (A_1(x), A_2(x))$ by*
$$
\mathbf{A}(x) := \frac{1}{2\pi} \int_{\mathbb{R}^2} \frac{x - y}{|x - y|^2} U(y) U(y)^* \, dy, \qquad \nabla \cdot \mathbf{A}(x) = U(x) U(x)^*.
\tag{3.1}
$$
*Then for every $\lambda > 0$,*
$$
\sum_{j=1}^N \int_{\mathbb{R}^2} |\nabla u_j(x)|^2 \, dx = \lambda \int_{\mathbb{R}^2} \rho(x)^2 \, dx - \lambda^2 I[\gamma] + \sum_{\mu=1}^2 \int_{\mathbb{R}^2} |\partial_\mu U(x) + \lambda A_\mu(x) U(x)|^2 \, dx,
\tag{3.2}
$$
*where the cubic density-matrix functional $I[\gamma] \ge 0$ admits the non-Abelian Melnikov–Menger curvature representation*
$$
I[\gamma] := \int_{\mathbb{R}^2} U(x)^* (A_1(x)^2 + A_2(x)^2) U(x) \, dx = \frac{1}{24 \pi^2} \iiint_{(\mathbb{R}^2)^3} c(x, y, z)^2 \operatorname{Re}\!\left(\gamma(x, y)\gamma(y, z)\gamma(z, x)\right) dx \, dy \, dz,
\tag{3.3}
$$
*with $c(x, y, z) = 1 / R(x, y, z) = 4 \, \mathrm{Area}(\triangle xyz) / (|x-y||y-z||z-x|)$ the Menger curvature of the triangle $(x, y, z)$.*

*Moreover, at $\lambda = 4\pi$:*
1. *(2D Liouville/Cauchy soliton saturation, $N = 1$): For $u(x) = \pi^{-1/2}(1 + |x|^2)^{-1}$, $\nabla u + 4\pi \mathbf{A} u \equiv 0$, $I[|u\rangle\langle u|] / \int u^4 = \frac{1}{8\pi}$, and (3.2) recovers $\int |\nabla u|^2 = 2\pi \int u^4 = K_2^{\mathrm{cl}} \int u^4$ with zero residual.*
2. *(2D homogeneous Fermi sea saturation, $N \to \infty$): For the translation-invariant Fermi disk projection $\gamma_F(x, y) = \int_{|k| \le k_F} e^{i k \cdot (x-y)} \frac{dk}{(2\pi)^2}$, the energy density satisfies $I[\gamma_F] / \mathrm{Vol} = \frac{1}{8\pi} \rho_F^2$, and $\partial_\mu U + 4\pi A_\mu U \equiv 0$, recovering $K_2^{\mathrm{cl}} = 2\pi$ with zero residual.*
3. *(Gaussian evaluation, $N = 1$): For $u(x) = \pi^{-1/2} e^{-|x|^2/2}$, $8\pi I[|u\rangle\langle u|] / \int u^4 = 4 \ln(4/3) \approx 1.15072829 < \frac{2}{\sqrt{3}}$.*

*Proof.* By density, assume $u_j \in C_c^\infty(\mathbb{R}^2)$. Then $\mathbf{A} \in C^\infty(\mathbb{R}^2; \mathrm{Herm}_N^2)$ satisfies $\nabla \cdot \mathbf{A} = U U^*$ and $|\mathbf{A}(x)| = O(|x|^{-1})$ as $|x| \to \infty$. Consider the real vector field $\mathbf{F}(x) := U(x)^* \mathbf{A}(x) U(x)$, which has compact support and divergence
$$
\nabla \cdot \mathbf{F} = \sum_{\mu=1}^2 \left(2 \operatorname{Re}\bigl((\partial_\mu U)^* A_\mu U\bigr) + U^* (\partial_\mu A_\mu) U\right) = 2 \operatorname{Re}\sum_{\mu=1}^2 (\partial_\mu U)^* A_\mu U + (U^* U)^2.
$$
Adding $\lambda \nabla \cdot \mathbf{F}$ to $|\nabla U|^2 = \sum_{\mu=1}^2 |\partial_\mu U|^2$ and completing the square gives
$$
|\nabla U|^2 + \lambda \nabla \cdot \mathbf{F} = \sum_{\mu=1}^2 |\partial_\mu U + \lambda A_\mu U|^2 + \lambda \rho^2 - \lambda^2 \sum_{\mu=1}^2 |A_\mu U|^2.
$$
Integrating over $\mathbb{R}^2$ eliminates $\lambda \nabla \cdot \mathbf{F}$ and yields (3.2).

To prove (3.3), write $\mathbf{K}(z) = \frac{1}{2\pi} \frac{z}{|z|^2}$ and observe that
$$
A_\mu(x) U(x) = \int_{\mathbb{R}^2} K_\mu(x - y) U(y) (U(y)^* U(x)) \, dy = \int_{\mathbb{R}^2} K_\mu(x - y) \gamma(y, x) U(y) \, dy
$$
(using $(U(y)^* U(x)) = \sum_j \overline{u_j(y)} u_j(x) = \gamma(x, y)$, so $U(y)^* U(x) = \gamma(x, y)$). Taking the squared norm and integrating over $x$ yields
$$
I[\gamma] = \int_{\mathbb{R}^2} \sum_{\mu=1}^2 |A_\mu(x) U(x)|^2 \, dx = \frac{1}{4\pi^2} \iiint_{(\mathbb{R}^2)^3} \frac{(x-y) \cdot (x-z)}{|x-y|^2 |x-z|^2} \overline{\gamma(x, y)} \gamma(x, z) \gamma(y, z) \, dx \, dy \, dz.
$$
Since $\gamma$ is Hermitian, $\overline{\gamma(x, y)} \gamma(x, z) \gamma(y, z) = \gamma(y, x) \gamma(x, z) \gamma(z, y) = \overline{\gamma(x, y)\gamma(y, z)\gamma(z, x)}$, whose real part is invariant under all cyclic permutations of $(x, y, z)$. Symmetrizing the kernel over cyclic permutations of $(x, y, z)$ with side vectors $a = y - z$, $b = z - x$, $c = x - y$ ($a + b + c = 0$) and triangle angles $A, B, C$ gives
$$
\frac{1}{3}\left(\frac{\cos A}{|b||c|} + \frac{\cos B}{|c||a|} + \frac{\cos C}{|a||b|}\right) = \frac{|a|\cos A + |b|\cos B + |c|\cos C}{3 |a||b||c|} = \frac{4 R \sin A \sin B \sin C}{3 |a||b||c|} = \frac{1}{6 R^2} = \frac{1}{6} c(x, y, z)^2,
$$
where we used the Law of Sines $|a| = 2 R \sin A$ and $\sin 2A + \sin 2B + \sin 2C = 4 \sin A \sin B \sin C$. Since $I[\gamma]$ is real, taking the real part gives (3.3).

For claim 1, $u(x) = \pi^{-1/2}(1+r^2)^{-1}$ has cumulative mass $m(r) = \frac{r^2}{1+r^2}$, so by Newton's shell theorem $\mathbf{A}(x) = \frac{m(r)}{2\pi r} \hat{r} = \frac{r}{2\pi(1+r^2)} \hat{r}$, while $\nabla u = -\frac{2r}{1+r^2} u \hat{r} = -4\pi \mathbf{A} u$. For claim 2, using $\widehat{\mathbf{K}}(q) = -i q / |q|^2$, the Fourier-space representation for $\gamma_F$ with Fermi radius $k_F = 1$ ($\rho_F = 1/(4\pi)$) is
$$
\frac{I[\gamma_F]}{\mathrm{Vol}} = \frac{1}{(2\pi)^6} \int_{|k_2| \le 1} |v(k_2)|^2 \, dk_2, \qquad v(k_2) := \int_{|k_1| \le 1} \frac{k_2 - k_1}{|k_2 - k_1|^2} \, dk_1 = \pi k_2,
$$
by the 2D Newton shell theorem on the unit disk; hence $I[\gamma_F] / \mathrm{Vol} = \frac{\pi^2}{(2\pi)^6} \cdot \frac{\pi}{2} = \frac{1}{128\pi^3} = \frac{1}{8\pi} \rho_F^2$. For claim 3, for the radial Gaussian $u(r) = \pi^{-1/2} e^{-r^2/2}$, $p(y) = 2\pi u(\sqrt{2y})^2 = 2 e^{-2y}$, $m(y) = 1 - e^{-2y}$, and Frullani's integral gives
$$
8\pi \frac{I[|u\rangle\langle u|]}{\int u^4} = \frac{2 \int_0^\infty 2 e^{-2y} (1 - e^{-2y})^2 \frac{dy}{y}}{\int_0^\infty 4 e^{-4y} \, dy} = 4 \int_0^\infty \frac{e^{-t} - 2 e^{-2t} + e^{-3t}}{t} \, dt = 4 \ln\!\left(\frac{4}{3}\right). \qquad \square
$$

**Remark 3.1 (Radial Extremal Bound of Theorem 2).** Optimizing $\lambda$ in (3.2) yields $T \ge \frac{1}{4 C[\gamma]} \int \rho^2$ with $C[\gamma] := I[\gamma] / \int \rho^2$. For $N = 1$ radial densities $p(y) = m'(y)$, substituting $s = 1/y$ and $v(s) = m(1/s)$ transforms $8\pi C[|u\rangle\langle u|] = \frac{2}{3} \frac{\int_0^\infty v(s)^3 \, ds}{\int_0^\infty s^2 v'(s)^2 \, ds}$, whose supremum over $v: (0,\infty) \to [0,1]$ is $\approx 1.1644$ (only $0.8\%$ above Read–Schulz's $2/\sqrt{3} \approx 1.1547$), while numerical GPU optimization indicates $8\pi C[\gamma]$ decreases monotonically as $N$ increases toward the Fermi-sea limit $1$.

---

## 4. Asymptotic Two-Soliton Repulsion at $(d = 2, \gamma = 1)$ and First-Order Local Stability

Frank, Gontier, and Lewin (`arXiv:2002.04964`, Theorem 2; `arXiv:2109.05984`, Theorem 6) proved that whenever $\gamma > \max(0, 2 - d/2)$, two widely separated Gagliardo–Nirenberg optimizers attract, implying $L_{\gamma, d}^{(2)} > L_{\gamma, d}^{(1)}$ and $L_{\gamma, d} > L_{\gamma, d}^{(N)}$ for all $N \ge 1$. In $d = 2$, the threshold $2 - d/2$ equals **precisely $\gamma = 1$**. We prove that at this critical point, the interaction sign reverses to strict asymptotic **repulsion**.

**Theorem 3 (Two-Soliton Repulsion and First-Order Local Stability at $(d = 2, \gamma = 1)$).**
*(a) (Exact Two-Soliton Identity and Asymptotic Repulsion): For $R > 0$, let $Q_\pm(x) := Q(x \pm \frac{R}{2} e_1)$, $u_\pm := M^{-1/2} Q_\pm$, $s(R) := \langle u_+, u_- \rangle \in (0, 1)$, and let*
$$
\psi_1 := \frac{u_+ + u_-}{\sqrt{2(1 + s)}}, \qquad \psi_2 := \frac{u_+ - u_-}{\sqrt{2(1 - s)}}
$$
*be the symmetrically orthonormalized two-soliton family with density $\rho_R = |\psi_1|^2 + |\psi_2|^2$ and kinetic energy $T(R) = \int_{\mathbb{R}^2}(|\nabla \psi_1|^2 + |\nabla \psi_2|^2) \, dx$. Then for every $R > 0$,*
$$
(1 - s^2)^2 \left(T(R) - K_2^{(1)} \int_{\mathbb{R}^2} \rho_R^2 \, dx\right) = -2 s^4 + \frac{2 s (1 + s^2)}{M} \int_{\mathbb{R}^2} Q_+^3 Q_- \, dx - \frac{1 + 2 s^2}{M} \int_{\mathbb{R}^2} Q_+^2 Q_-^2 \, dx.
\tag{4.1}
$$
*As $R \to \infty$, letting $\kappa := \int_0^\infty I_0(r) Q(r)^3 r \, dr = \lim_{r \to \infty} Q(r) / K_0(r) > 0$, we have*
$$
T(R) - K_2^{(1)} \int_{\mathbb{R}^2} \rho_R^2 \, dx = \frac{2\pi^3 \kappa^4}{M^2} e^{-2R} \left(1 + O(R^{-1/2})\right) > 0
\tag{4.2}
$$
*for all sufficiently large $R > 0$.*

*(b) (First-Order Local Stability of the Townes Soliton): Let $u_1 = M^{-1/2} Q$ and let $u_2 \in H^1(\mathbb{R}^2)$ satisfy $\|u_2\|_2 = 1$ and $\langle u_1, u_2 \rangle = 0$. For the rank-two density matrix $\gamma_\varepsilon := |u_1\rangle\langle u_1| + \varepsilon |u_2\rangle\langle u_2|$ ($\varepsilon \in [0, 1]$),*
$$
\mathrm{Tr}(-\Delta \gamma_\varepsilon) - K_2^{(1)} \int_{\mathbb{R}^2} \rho_{\gamma_\varepsilon}^2 \, dx = \varepsilon \langle u_2, (-\Delta - Q^2) u_2 \rangle - K_2^{(1)} \varepsilon^2 \int_{\mathbb{R}^2} |u_2|^4 \, dx.
\tag{4.3}
$$
*Since $-\Delta - Q^2$ has no second negative eigenvalue (certified in Theorem 4), $\langle u_2, (-\Delta - Q^2) u_2 \rangle > 0$ for every nonzero $u_2 \perp Q$.*

*Proof.* (a) Direct expansion yields $\rho_R = (1 - s^2)^{-1}(u_+^2 + u_-^2 - 2 s u_+ u_-)$. Using $\int |\nabla u_\pm|^2 = 1$, $\int u_\pm^4 = 2/M$, and
$$
t_1 := \int \nabla u_+ \cdot \nabla u_- = \frac{1}{M} \int (-\Delta Q_+) Q_- = \frac{1}{M} \int (Q_+^3 - Q_+) Q_- = \frac{1}{M} \int Q_+^3 Q_- - s,
$$
we obtain
$$
T(R) = \frac{2(1 - s t_1)}{1 - s^2} = \frac{2}{1 - s^2}\left(1 + s^2 - \frac{s}{M} \int Q_+^3 Q_-\right),
$$
and
$$
K_2^{(1)} \int \rho_R^2 = \frac{M}{2(1 - s^2)^2} \left(\frac{4}{M} + \frac{2 + 4 s^2}{M^2} \int Q_+^2 Q_-^2 - \frac{8 s}{M^2} \int Q_+^3 Q_-\right) = \frac{1}{(1-s^2)^2}\left(2 + \frac{1+2s^2}{M} \int Q_+^2 Q_-^2 - \frac{4 s}{M} \int Q_+^3 Q_-\right).
$$
Multiplying $T(R) - K_2^{(1)} \int \rho_R^2$ by $(1 - s^2)^2$ and simplifying $2(1-s^2)(1+s^2) - 2 = -2 s^4$ and $-2s(1-s^2) + 4s = 2s(1+s^2)$ proves (4.1).

For the asymptotics (4.2), since $(-\Delta + 1) Q = Q^3$ and the fundamental solution of $-\Delta + 1$ on $\mathbb{R}^2$ is $G_1(x) = \frac{1}{2\pi} K_0(|x|)$, we have $Q(x) = \frac{1}{2\pi} \int_{\mathbb{R}^2} K_0(|x - y|) Q(y)^3 \, dy$. Set $\kappa := \frac{1}{2\pi} \int_{\mathbb{R}^2} e^{y_1} Q(y)^3 \, dy = \int_0^\infty I_0(r) Q(r)^3 r \, dr > 0$ and define the remainder $\eta(x) := Q(x) - \kappa K_0(|x|)$. We first establish the quantitative remainder bound
$$
|\eta(x)| \le C |x|^{-3/2} e^{-|x|} \quad (|x| \ge 1), \qquad |\eta(x)| \le C_1 K_0(|x|) \quad (x \in \mathbb{R}^2 \setminus \{0\}).
\tag{4.4}
$$
Indeed, from $K_0(s) = \sqrt{\frac{\pi}{2s}} e^{-s} \cdot \frac{1}{\sqrt{\pi}} \int_0^\infty t^{-1/2} e^{-t} (1 + \frac{t}{2s})^{-1/2} \, dt$ and $1 - \frac{t}{4s} \le (1 + \frac{t}{2s})^{-1/2} \le 1$, we have $K_0(s) = \sqrt{\frac{\pi}{2s}} e^{-s}(1 + \theta(s))$ with $-\frac{1}{8s} \le \theta(s) \le 0$ for all $s > 0$. Fix $x \in \mathbb{R}^2$ with $r := |x| \ge 1$ and unit vector $\hat{x} = x / r$; by radial symmetry of $Q$, $\kappa = \frac{1}{2\pi} \int_{\mathbb{R}^2} e^{\hat{x} \cdot y} Q(y)^3 \, dy$. Split $\eta(x) = \frac{1}{2\pi} \int_{\mathbb{R}^2} (K_0(|x - y|) - K_0(r) e^{\hat{x}\cdot y}) Q(y)^3 \, dy$ at $|y| \le \frac{2}{3} r$ and $|y| > \frac{2}{3} r$:
- On $|y| \le \frac{2}{3} r$, we have $|x - y| \ge \frac{1}{3} r$ and $r - \hat{x}\cdot y \ge \frac{1}{3} r$, so $\delta(x, y) := |x - y| - (r - \hat{x}\cdot y) = \frac{|y|^2 - (\hat{x}\cdot y)^2}{|x - y| + r - \hat{x}\cdot y} \in [0, \frac{3|y|^2}{2r}]$. Using $|\sqrt{r/|x - y|} - 1| \le \sqrt{3}|y|/r$, $0 \le 1 - e^{-\delta(x,y)} \le \frac{3|y|^2}{2r}$, and $|\frac{1 + \theta(|x - y|)}{1 + \theta(r)} - 1| \le \frac{C}{r}$ for $r \ge 1$, we get $|K_0(|x - y|) - K_0(r) e^{\hat{x}\cdot y}| \le C K_0(r) e^{\hat{x}\cdot y} \frac{1 + |y| + |y|^2}{r}$. Multiplying by $Q(y)^3 \le C' e^{-3|y|}$ and integrating over $|y| \le \frac{2}{3} r$ gives $O(r^{-1} K_0(r)) = O(r^{-3/2} e^{-r})$.
- On $|y| > \frac{2}{3} r$, $K_0(r) \int_{|y| > 2r/3} e^{\hat{x}\cdot y} Q(y)^3 \, dy = O(r^{-1/2} e^{-r} \cdot e^{-4r/3}) = O(e^{-2r})$. For $\int_{|y| > 2r/3} K_0(|x - y|) Q(y)^3 \, dy$: on $|x - y| \le 1$, $|y| \ge r - 1$ gives $O(r^{-3/2} e^{-3r})$; on $|x - y| > 1$, $K_0(|x - y|) Q(y)^3 \le C e^{-|x-y| - 3|y|} \le C e^{-(|x-y| + |y|) - \frac{3}{2}|y| - \frac{1}{2}|y|} \le C e^{-2r - |y|/2}$, integrating to $O(e^{-2r})$.

This proves the first inequality in (4.4). Since $K_0(r) \ge K_0(1) > 0$ on $(0, 1]$ and $Q$ is bounded, $|\eta(x)| \le Q(0) + \kappa K_0(|x|) \le C_1 K_0(|x|)$ on $0 < |x| \le 1$, while for $|x| \ge 1$ the first inequality implies $|\eta(x)| \le C_1 K_0(|x|)$, giving the second inequality in (4.4).

We now evaluate all three overlap integrals using **exact 2D elliptic coordinates** centered at $0$ and $R e_1$ ($R \ge 4$):
$$
x_1 = \frac{R}{2}(1 + \xi \zeta), \qquad x_2 = \pm \frac{R}{2} \sqrt{(\xi^2 - 1)(1 - \zeta^2)}, \qquad (\xi, \zeta) \in [1, \infty) \times [-1, 1],
$$
which cover $\mathbb{R}^2$ globally (with factor $2$ for the upper and lower half-planes $x_2 \gtrless 0$) and satisfy the exact identities
$$
|x| = \frac{R}{2}(\xi + \zeta), \qquad |x - R e_1| = \frac{R}{2}(\xi - \zeta), \qquad |x| + |x - R e_1| = R \xi, \qquad dx = \frac{|x|\,|x - R e_1|}{\sqrt{(\xi^2 - 1)(1 - \zeta^2)}} \, d\zeta \, d\xi.
\tag{4.5}
$$
1. For $J_3(R) := \int_{\mathbb{R}^2} Q_+^3 Q_- \, dx = \int_{\mathbb{R}^2} Q(y)^3 Q(y - R e_1) \, dy$, splitting at $|y| \le \frac{2}{3} R$ and $|y| > \frac{2}{3} R$ exactly as above gives
   $$
   J_3(R) = 2\pi \kappa^2 K_0(R)(1 + O(R^{-1})) = \kappa^2 \sqrt{2\pi^3} \, R^{-1/2} e^{-R} (1 + O(R^{-1})).
   $$
2. For $s(R) = M^{-1} \int_{\mathbb{R}^2} Q(x) Q(x - R e_1) \, dx$, note that excising radius-$R/4$ balls around $0$ and $R e_1$ would discard an $\Omega(R^{1/2} e^{-R})$ contribution of the same leading order as $M s(R)$. Instead, we substitute $Q = \kappa K_0 + \eta$ globally over all of $\mathbb{R}^2$:
   $$
   M s(R) = \kappa^2 \int_{\mathbb{R}^2} K_0(|x|) K_0(|x - R e_1|) \, dx + 2\kappa \int_{\mathbb{R}^2} \eta(x) K_0(|x - R e_1|) \, dx + \int_{\mathbb{R}^2} \eta(x) \eta(x - R e_1) \, dx.
   $$
   - The main term is exact by Plancherel's theorem ($\widehat{K_0}(k) = \frac{2\pi}{1 + |k|^2}$):
     $$
     \kappa^2 \int_{\mathbb{R}^2} K_0(|x|) K_0(|x - R e_1|) \, dx = \frac{\kappa^2}{(2\pi)^2} \int_{\mathbb{R}^2} \frac{4\pi^2}{(1+|k|^2)^2} e^{i k_1 R} \, dk = \pi \kappa^2 R K_1(R) = \pi \kappa^2 \sqrt{\frac{\pi}{2}} R^{1/2} e^{-R} (1 + O(R^{-1})).
     $$
   - For the cross term $I_\eta(R) := \int_{\mathbb{R}^2} |\eta(x)| K_0(|x - R e_1|) \, dx$, split $\mathbb{R}^2$ into the unit disks $B(0, 1)$, $B(R e_1, 1)$, and $\Omega_R := \{x \in \mathbb{R}^2 : |x| \ge 1,\; |x - R e_1| \ge 1\}$:
     - On $B(0, 1)$, $|\eta| \le C_1 K_0 \in L^1(B(0,1))$ and $|x - R e_1| \ge R - 1$, contributing $O(R^{-1/2} e^{-R})$.
     - On $B(R e_1, 1)$, $|x| \ge R - 1$ implies $|\eta(x)| \le C R^{-3/2} e^{-R}$ while $K_0 \in L^1(B(0,1))$, contributing $O(R^{-3/2} e^{-R})$.
     - On $\Omega_R$, (4.4) gives $|\eta(x)| K_0(|x - R e_1|) \le C' |x|^{-3/2} |x - R e_1|^{-1/2} e^{-|x| - |x - R e_1|}$, and $|x| = \frac{R}{2}(\xi + \zeta) \ge 1$ gives $\xi + \zeta \ge \max(1 + \zeta, 2/R)$ while $\xi - \zeta \le \xi + 1$. Substituting (4.5) yields
       $$
       \int_{\Omega_R} |\eta(x)| K_0(|x - R e_1|) \, dx \le 2 C' \iint_{\xi \ge 1,\, |\zeta| \le 1} \frac{\sqrt{\frac{\xi + 1}{\max(1 + \zeta, 2/R)}}}{\sqrt{(\xi^2 - 1)(1 - \zeta^2)}} e^{-R\xi} \, d\zeta \, d\xi
       = 2 C' \left(\int_1^\infty \frac{e^{-R\xi}}{\sqrt{\xi - 1}} \, d\xi\right) \left(\int_{-1}^1 \frac{d\zeta}{\sqrt{1 - \zeta^2}\sqrt{\max(1+\zeta, 2/R)}}\right).
       $$
       The $\xi$-integral equals $\sqrt{\pi / R} \, e^{-R}$ identically. For the $\zeta$-integral ($R \ge 4$), splitting at $-1 + 2/R$ and $0$ gives
       $$
       \int_{-1}^{-1+2/R} \frac{d\zeta}{\sqrt{1-\zeta}\sqrt{1+\zeta}\sqrt{2/R}} + \int_{-1+2/R}^0 \frac{d\zeta}{(1+\zeta)\sqrt{1-\zeta}} + \int_0^1 \frac{d\zeta}{(1+\zeta)\sqrt{1-\zeta}} \le 2 + \ln\!\left(\frac{R}{2}\right) + 2 = O(\log R).
       $$
       Hence $I_\eta(R) = O(R^{-1/2} (\log R) e^{-R})$.
   - By the second inequality of (4.4), $\left|\int_{\mathbb{R}^2} \eta(x) \eta(x - R e_1) \, dx\right| \le C_1 I_\eta(R) = O(R^{-1/2} (\log R) e^{-R})$.
   Combining all three pieces yields
   $$
   M s(R) = \pi \kappa^2 \sqrt{\frac{\pi}{2}} R^{1/2} e^{-R} \big(1 + O(R^{-1} \log R)\big).
   $$
3. Therefore $\frac{2 s(R)}{M} J_3(R) = \frac{2\pi^3 \kappa^4}{M^2} e^{-2R}(1 + O(R^{-1} \log R))$, while $s(R)^4 = O(R^2 e^{-4R}) = o(R^{-1/2} e^{-2R})$.
4. For $J_{22}(R) := \int_{\mathbb{R}^2} Q_+^2 Q_-^2 \, dx = \int_{\mathbb{R}^2} Q(x)^2 Q(x - R e_1)^2 \, dx$, since $Q$ is bounded and $Q(r) = O(r^{-1/2} e^{-r})$ as $r \to \infty$, there exists $C_Q > 0$ such that $Q(x)^2 \le \frac{C_Q}{1 + |x|} e^{-2|x|}$ for all $x \in \mathbb{R}^2$. Applying the global elliptic-coordinate identity (4.5) over all of $\mathbb{R}^2$ (with no transverse small-angle approximation for $|x_2| \gg R$) and using $\frac{|x|\,|x - R e_1|}{(1 + |x|)(1 + |x - R e_1|)} \le 1$ everywhere on $\mathbb{R}^2$ gives
   $$
   J_{22}(R) \le C_Q^2 \int_{\mathbb{R}^2} \frac{e^{-2(|x| + |x - R e_1|)}}{(1 + |x|)(1 + |x - R e_1|)} \, dx
   = 2 C_Q^2 \int_1^\infty \int_{-1}^1 \frac{|x|\,|x - R e_1|}{(1 + |x|)(1 + |x - R e_1|)} \frac{e^{-2 R \xi}}{\sqrt{(\xi^2 - 1)(1 - \zeta^2)}} \, d\zeta \, d\xi
   \le 2\pi C_Q^2 K_0(2 R) = O(R^{-1/2} e^{-2R}),
   $$
   where we used $\int_{-1}^1 (1 - \zeta^2)^{-1/2} d\zeta = \pi$ and $\int_1^\infty (\xi^2 - 1)^{-1/2} e^{-2 R \xi} d\xi = K_0(2 R) = \sqrt{\frac{\pi}{4 R}} e^{-2R}(1 + O(R^{-1}))$.

   Since $R^{-1} \log R = o(R^{-1/2})$, both the error in $\frac{2s}{M} J_3$ and the term $\frac{1+2s^2}{M} J_{22}$ are $O(R^{-1/2} e^{-2R})$, strictly smaller than the leading positive term $\frac{2\pi^3 \kappa^4}{M^2} e^{-2R}$. Substituting into (4.1) proves (4.2).

(b) Expanding $\rho_{\gamma_\varepsilon} = u_1^2 + \varepsilon |u_2|^2 = \frac{Q^2}{M} + \varepsilon |u_2|^2$ and using $\int |\nabla u_1|^2 = 1$, $\int u_1^4 = 2/M$, and $K_2^{(1)} = M/2$ directly yields (4.3). Because $(-\Delta - Q^2) Q = -Q$, $Q$ is the simple ground state of $-\Delta - Q^2$; since $N_-(-\Delta - Q^2) = 1$ (Theorem 4), $-\Delta - Q^2 \ge 0$ on $\{Q\}^\perp$, with strict positivity for every nonzero $u_2 \perp Q$ because $0$ is not an eigenvalue (as the unique radial zero-energy solution $v$ of Theorem 4 diverges logarithmically, and $\|K_m\|_{\mathrm{op}} < 1$ excludes zero-energy resonances for all $|m| \ge 1$). $\square$

---

## 5. Outward-Rounded Interval Certification of the Townes Constants and $N_-(-\Delta - Q^2) = 1$

**Theorem 4 (Certified Enclosures and Spectral Absence of a Second Bound State).** *The unique positive radial 2D Townes soliton $Q$ satisfies the rigorous outward-rounded interval enclosures:*
$$
Q(0) \in [2.206200864650, \, 2.206200864656],
\tag{5.1}
$$
$$
\|Q\|_2^2 \in [11.7008963262, \, 11.7008967228] < 4\pi,
\tag{5.2}
$$
$$
K_2^{(1)} \in [5.8504481631, \, 5.8504483614], \qquad L_{1,2}^{(1)} \in [0.042731767645, \, 0.042731769094],
\tag{5.3}
$$
$$
\frac{L_{1,2}^{(1)}}{L_{1,2}^{\mathrm{cl}}} = \frac{4\pi}{\|Q\|_2^2} \in [1.0739664584, \, 1.0739664949],
\tag{5.4}
$$
$$
C_H = H_Q(1) \in [1.59375058, \, 1.59375302], \qquad \tau_1 \in [1.43672290, \, 1.43672342], \qquad \tau_2 \in [2.16126433, \, 2.16126549].
\tag{5.5}
$$
*Moreover, the Schrödinger operator $-\Delta - Q^2$ on $L^2(\mathbb{R}^2)$ has **exact** negative eigenvalue count $N_-(-\Delta - Q^2) = 1$ (with simple eigenvalue $E_1 = -1$ and no other negative eigenvalues).*

*Proof (Certification Method Verified in `verify.py`).*
1. **Rigorous shooting bracket for $Q(0)$:** Let $u(r; a)$ solve (1.1) with $u(0) = a, u'(0) = 0$. On $[0, r_0]$ ($r_0 = 0.25$), we expand $u$ and the zero-energy $m = 0$ solution $v$ of $v'' + \frac{1}{r} v' + u^2 v = 0$ ($v(0) = 1, v'(0) = 0$) in even power series of order $2K = 36$ and enclose the truncation remainder rigorously via a Banach contraction check on the integral operator $T[\delta](r) = \int_0^r s^{-1} \int_0^s t (\dots) \, dt \, ds$. On $[r_0, R]$, we propagate the 5-dimensional ODE $(u, u', M, v, v')$ (where $M'(r) = 2\pi r u^2$) by an order-14 interval Taylor method with a priori Picard–Lindelöf box validation at every step in 35-digit outward-rounded `mpmath.iv` arithmetic.
   - At $a_{\mathrm{lo}} = 2.206200864650$, we certify $u(r; a_{\mathrm{lo}}) > 0$ on $[0, 14.5]$ and $E(14.5; a_{\mathrm{lo}}) \le -2.64 \times 10^{-14} < 0$. Since $E'(r) = -r^{-1} (u')^2 \le 0$ and $E(r_z) = \frac{1}{2} (u'(r_z))^2 \ge 0$ at any zero, $u(\cdot; a_{\mathrm{lo}})$ remains strictly positive forever and cannot decay to $0$ (where $E = 0$). By Kwong's uniqueness and shooting monotonicity (Kwong 1989; McLeod 1993), $a_{\mathrm{lo}} < Q(0)$.
   - At $a_{\mathrm{hi}} = 2.206200864656$, we certify $u(15.0; a_{\mathrm{hi}}) \le -2.90 \times 10^{-7} < 0$, so $u(\cdot; a_{\mathrm{hi}})$ changes sign and $a_{\mathrm{hi}} > Q(0)$.
2. **Certified mass enclosure and elementary exponential tail bound:** Integrating the certified interval $[a_{\mathrm{lo}}, a_{\mathrm{hi}}]$ to $R = 9.0$ yields rigorous enclosures for $Q(R) > 0$ and $M(R) = 2\pi \int_0^R Q(r)^2 r \, dr$. For $r \ge R$, $w(r) := \sqrt{r} Q(r) > 0$ solves
   $$
   w''(r) = \left(1 - \frac{1}{4 r^2} - Q(r)^2\right) w(r).
   $$
   Since $Q$ is decreasing, $\mu_{\min}^2 := 1 - \frac{1}{4 R^2} - Q(R)^2 \le 1 - \frac{1}{4 r^2} - Q(r)^2 \le 1$ for all $r \ge R$. By the maximum principle on $[R, \infty)$ (as $w(\infty) = 0$), $w(R) e^{-(r - R)} \le w(r) \le w(R) e^{-\mu_{\min}(r - R)}$ for all $r \ge R$. Squaring and integrating $2\pi \int_R^\infty Q(r)^2 r \, dr = 2\pi \int_R^\infty w(r)^2 \, dr$ gives the elementary two-sided tail bound
   $$
   \pi R Q(R)^2 \le 2\pi \int_R^\infty Q(r)^2 r \, dr \le \frac{\pi R Q(R)^2}{\mu_{\min}}.
   \tag{5.6}
   $$
   Adding (5.6) to $M(R)$ in outward-rounded arithmetic yields (5.2)–(5.4) and certifies $\|Q\|_2^2 < 4\pi$. Similarly, propagating the sixth ODE component $H'(r) = 2\pi r^3 (Q'(r))^2$ to $R = 9.0$ and noting that $w > 0$, $w'' \in [\mu_{\min}^2 w, w]$, and $w(\infty) = 0$ imply $w' < 0$ and $\mu_{\min} w \le -w' \le w$ on $[R, \infty)$ (multiplying $w'' - w \le 0$ and $w'' - \mu_{\min}^2 w \ge 0$ by $2w' < 0$ and integrating to $\infty$), we have $\mu_{\min} r^{-1/2} w(r) \le |Q'(r)| = r^{-1/2}|w'(r)| + \frac{1}{2} r^{-3/2} w(r) \le (1 + \frac{1}{2R}) r^{-1/2} w(r)$ for all $r \ge R$. Squaring and integrating against $2\pi r^3$ against the exponential envelopes $w(R) e^{-(r-R)} \le w(r) \le w(R) e^{-\mu_{\min}(r-R)}$ yields the certified interval enclosures (5.5) for $C_H = H(\infty)/M$, $\tau_1$, and $\tau_2$.
3. **Certified proof of $N_-(-\Delta - Q^2) = 1$:**
   - For all $|m| \ge 1$, Corollary 1.2 with $V = -Q^2$ and $\|Q\|_2^2 < 4\pi$ immediately implies $N_-(H_m) = 0$.
   - For $m = 0$, the interval integration of $v$ on $[0, 9.0]$ certifies that $v > 0$ on $[0, r_1^-]$, $v' < 0$ across $[r_1^-, r_1^+]$, and $v < 0$ on $[r_1^+, 9.0]$ with $v(9.0) < 0$ and $9 v'(9.0) < -0.795$. On $[R, \infty)$ ($R = 9.0$), as long as $v < 0$ and $r v'(r) \le 0$, we have $-v(s) \le |v(R)| + |R v'(R)| \ln(s/R) \le |v(R)| + |R v'(R)| \frac{s-R}{R}$, so integrating $(r v')' = -r Q^2 v = w(r)^2 (-v)$ gives
     $$
     r v'(r) \le R v'(R) + w(R)^2 \left(\frac{|v(R)|}{2\mu_{\min}} + \frac{|R v'(R)|}{4 R \mu_{\min}^2}\right) \le -0.79528 < 0 \qquad \forall r \ge R.
     $$
     Thus $v$ stays strictly negative and strictly decreasing for all $r \ge R$, so $v$ has **exactly one** zero on $(0, \infty)$. By Sturm oscillation theory, $N_-(H_0) = 1$. Combining $m = 0$ and $|m| \ge 1$ proves $N_-(-\Delta - Q^2) = 1$. $\square$

---

## 6. Literature Context and Supplementary Numerical Diagnostics

Our results fit into the current state of the 2D $\gamma = 1$ Lieb–Thirring problem as follows:
- **Universal upper bound:** Read and Schulz (`arXiv:2609.10478`, Sept. 2026) proved $L_{1,1} = L_{1,1}^{(1)} = \frac{4}{3\sqrt{3}\pi}$ and its operator-valued extension, yielding $L_{1,2} \le \frac{2}{\sqrt{3}} L_{1,2}^{\mathrm{cl}} \approx 1.1547005 \, L_{1,2}^{\mathrm{cl}}$ (improving Corso–Ried `arXiv:2403.04347` $1.44655$ and Frank–Hundertmark–Jex–Nam `arXiv:1808.09017` $1.456$). Theorem 1 proves the exact sharp constant $L_{1,2}^{(1)} \approx 1.0739665 \, L_{1,2}^{\mathrm{cl}}$ in the entire radial ($m=0$) operator-valued setting and on the full spectrum of all radial potentials with $\|V_-\|_{L^1} \le 4\pi$.
- **Comparison with $\gamma > 1$ and $\gamma \to 0$ in $d = 2$:** Frank, Gontier, and Lewin (`arXiv:2002.04964`, `arXiv:2010.02981`, `arXiv:2109.05984`) proved $L_{\gamma, 2} > L_{\gamma, 2}^{(1)}$ for $\gamma > 1$ via two-soliton attraction and exhibited periodic optimizers for $\gamma$ near $1.1653$, while Baur (`arXiv:2611.21347`, Nov. 2026) established the $\gamma \to 0$ asymptotics of $L_{\gamma, 2}^{(1)}$. Our Theorem 3 proves that at the exact threshold $\gamma = 1$, two Townes solitons repel asymptotically. Consistently, unaliased plane-wave self-consistent field tests of the 2D triangular periodic lattice at $\gamma = 1$ remain strictly below $L_{1,2}^{(1)}$ (converging monotonically from below as $I \to \infty$: $L/L_{1,2}^{\mathrm{cl}} = 1.054288$ at $I = 15$, $1.073577$ at $I = 25$, $1.073958$ at $I = 35$, versus $L_{1,2}^{(1)}/L_{1,2}^{\mathrm{cl}} = 1.0739665$), and exact Gauss–Hermite finite-rank optimization at $N = 2$ stays strictly above $K_2^{(1)}$.
- **Gradient-corrected inequalities:** Corso and Garrigue (`arXiv:2610.30887`, Oct. 2026) proved a sharp 1D gradient-corrected inequality using cumulative-mass coordinates, while Seiringer and Solovej (`arXiv:2303.04504`) gave a simplified 2D/higher-$d$ gradient-corrected semiclassical bound. Our Theorem 1 shows that in 2D radial coordinates, the nonlinear Townes cumulative-mass flux avoids any gradient loss and achieves the exact sharp Townes constant directly.

---

## References

1. R. D. Benguria and M. Loss, *Connection between the Lieb–Thirring conjecture for Schrödinger operators and an isoperimetric problem for ovals on the plane*, Contemp. Math. **362** (2004), 53–61.
2. M. Baur, *On the blow-up of the one-particle Lieb–Thirring constant in dimension two*, `arXiv:2611.21347` (2026).
3. T. Carvalho Corso and L. Garrigue, *A sharp gradient-corrected Lieb–Thirring inequality in one dimension with applications to density functional theory*, `arXiv:2610.30887` (2026).
4. T. Carvalho Corso and T. Ried, *On a variational problem related to the Cwikel–Lieb–Rozenblum and Lieb–Thirring inequalities*, Comm. Math. Phys. **406** (2025), 50 (`arXiv:2403.04347`).
5. R. L. Frank, *The Lieb–Thirring inequalities: recent results and open problems*, Proc. Sympos. Pure Math. **104** (2021), 45–86 (`arXiv:2007.09326`).
6. R. L. Frank, D. Gontier, and M. Lewin, *The nonlinear Schrödinger equation for orthonormal functions: II. Application to Lieb–Thirring inequalities*, Comm. Math. Phys. **384** (2021), 1783–1828 (`arXiv:2002.04964`).
7. R. L. Frank, D. Gontier, and M. Lewin, *The periodic Lieb–Thirring inequality*, EMS Ser. Congr. Rep. **18** (2021), 135–154 (`arXiv:2010.02981`).
8. R. L. Frank, D. Gontier, and M. Lewin, *Optimizers for the finite-rank Lieb–Thirring inequality*, Amer. J. Math. (2023) (`arXiv:2109.05984`).
9. R. L. Frank, D. Hundertmark, M. Jex, and P. T. Nam, *The Lieb–Thirring inequality revisited*, J. Eur. Math. Soc. **23** (2021), 2583–2600 (`arXiv:1808.09017`).
10. B. Gidas, W.-M. Ni, and L. Nirenberg, *Symmetry of positive solutions of nonlinear elliptic equations in $\mathbb{R}^n$*, Adv. in Math. Suppl. Stud. **7a** (1981), 369–402.
11. M. K. Kwong, *Uniqueness of positive solutions of $\Delta u - u + u^p = 0$ in $\mathbb{R}^n$*, Arch. Ration. Mech. Anal. **105** (1989), 243–266.
12. K. McLeod, *Uniqueness of positive radial solutions of $\Delta u + f(u) = 0$ in $\mathbb{R}^n$. II*, Trans. Amer. Math. Soc. **339** (1993), 495–505.
13. L. Read and M. R. Schulz, *The sharp one-dimensional Lieb–Thirring inequality for the sum of eigenvalues*, `arXiv:2609.10478` (2026).
14. R. Seiringer and J. P. Solovej, *A simple approach to Lieb–Thirring type inequalities*, J. Funct. Anal. **285** (2023), 110129 (`arXiv:2303.04504`).
15. M. I. Weinstein, *Nonlinear Schrödinger equations and sharp interpolation estimates*, Comm. Math. Phys. **87** (1983), 567–576.
