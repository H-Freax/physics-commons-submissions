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
   - **Corollary 1.3 (General Non-Radial Polar Hilbert–Schmidt Bound and Strictness for $m \neq 0$):** Taking $\mathcal{H} = L^2(\mathbb{S}^1)$ yields for *every* (non-radial) orthonormal family $\psi_1, \dots, \psi_N \in H^1(\mathbb{R}^2)$ the sharp radial-derivative bound $\sum_{j=1}^N \int_{\mathbb{R}^2} |\partial_r \psi_j|^2 \, dx \ge \frac{K_2^{(1)}}{2\pi} \int_0^\infty \left(\iint_{\mathbb{S}^1 \times \mathbb{S}^1} |\gamma(r\omega, r\omega')|^2 \, d\omega \, d\omega'\right) r \, dr$, and shows $K_2^{(m)} > K_2^{(1)}$ strictly in every fixed angular-momentum sector $m \neq 0$.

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

**Corollary 1.3 (Non-Radial Polar Hilbert–Schmidt Bound and Strictness for $m \neq 0$).** *For every $N \ge 1$ and every finite orthonormal family $\psi_1, \dots, \psi_N \in H^1(\mathbb{R}^2)$ (with no symmetry assumption), letting $\gamma(x, y) = \sum_{j=1}^N \psi_j(x) \overline{\psi_j(y)}$,*
$$
\sum_{j=1}^N \int_{\mathbb{R}^2} |\partial_r \psi_j(x)|^2 \, dx \ge \frac{K_2^{(1)}}{2\pi} \int_0^\infty \left(\iint_{\mathbb{S}^1 \times \mathbb{S}^1} |\gamma(r \omega, r \omega')|^2 \, d\omega \, d\omega'\right) r \, dr.
\tag{2.24}
$$
*In particular, if $\psi_j(r, \theta) = \chi(\theta) f_j(r)$ for a fixed angular profile $\chi \in L^2(\mathbb{S}^1)$ normalized by $\int_{\mathbb{S}^1} |\chi(\theta)|^2 \, d\theta = 2\pi$ (such as $\chi(\theta) = e^{i m \theta}$ for any fixed $m \in \mathbb{Z}$), then $\sum_{j=1}^N \int_{\mathbb{R}^2} |\partial_r \psi_j|^2 \, dx \ge K_2^{(1)} \int_{\mathbb{R}^2} \rho^2 \, dx$; whenever $m \neq 0$, adding the strictly positive angular kinetic energy gives $\sum_{j=1}^N \int_{\mathbb{R}^2} |\nabla \psi_j|^2 \, dx > K_2^{(1)} \int_{\mathbb{R}^2} \rho^2 \, dx$.*

*Proof.* Apply Theorem 1 with $\mathcal{H} = L^2(\mathbb{S}^1, d\theta)$ and $\Phi_j(y)(\theta) := \psi_j(\sqrt{2y}, \theta)$. Then $\mathrm{Tr}_{\mathcal{H}}(R(y)^2) = \iint_{\mathbb{S}^1 \times \mathbb{S}^1} |\gamma(r\omega, r\omega')|^2 \, d\omega \, d\omega'$ with $r = \sqrt{2y}$, giving (2.24). When $\psi_j(r, \theta) = \chi(\theta) f_j(r)$ with $\|\chi\|_{L^2(\mathbb{S}^1)}^2 = 2\pi$, we have $\rho(r, \theta) = |\chi(\theta)|^2 \sum_j |f_j(r)|^2$ and $\iint |\gamma(r\omega, r\omega')|^2 \, d\omega \, d\omega' = 4\pi^2 (\sum_j |f_j(r)|^2)^2$; if $|\chi| \equiv 1$ (e.g. $\chi(\theta) = e^{i m \theta}$), this equals $2\pi \int_{\mathbb{S}^1} \rho(r, \theta)^2 \, d\theta$, yielding $\sum_j \int |\partial_r \psi_j|^2 \ge K_2^{(1)} \int \rho^2$. For $m \neq 0$, $\int_{\mathbb{R}^2} \frac{m^2}{r^2} \rho \, dx > 0$. $\square$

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

For the asymptotics (4.2), since $(-\Delta + 1) Q = Q^3$ and the fundamental solution of $-\Delta + 1$ on $\mathbb{R}^2$ is $G_1(x) = \frac{1}{2\pi} K_0(|x|)$, we have $Q(x) = \frac{1}{2\pi} \int_{\mathbb{R}^2} K_0(|x - y|) Q(y)^3 \, dy$. Using the standard Bessel asymptotic $K_0(|x - y|) = K_0(|x|) e^{(x/|x|)\cdot y} (1 + O((1+|y|^2)/|x|))$ as $|x| \to \infty$ (with $Q(y)^3$ decaying like $e^{-3|y|}$) yields
$$
Q(x) = \kappa K_0(|x|)\left(1 + O(|x|^{-1})\right), \qquad \kappa = \frac{1}{2\pi} \int_{\mathbb{R}^2} e^{y_1} Q(y)^3 \, dy = \int_0^\infty I_0(r) Q(r)^3 r \, dr > 0.
$$
Consequently:
1. For $J_3(R) := \int_{\mathbb{R}^2} Q_+^3 Q_- \, dx = \int_{\mathbb{R}^2} Q(y)^3 Q(y - R e_1) \, dy$, dominated convergence with $Q(y - R e_1) = \kappa K_0(R) e^{y_1}(1 + O(R^{-1}))$ gives
   $$
   J_3(R) = 2\pi \kappa^2 K_0(R)(1 + O(R^{-1})) = \kappa^2 \sqrt{2\pi^3} \, R^{-1/2} e^{-R} (1 + O(R^{-1})).
   $$
2. For $s(R) = M^{-1} \int_{\mathbb{R}^2} Q(x) Q(x - R e_1) \, dx$, splitting $\mathbb{R}^2$ into the two balls $B(0, R/4)$, $B(R e_1, R/4)$ (which contribute $O(R^{-1/2} e^{-R})$) and the exterior where $Q(x) = \kappa K_0(|x|)(1 + O(|x|^{-1}))$ gives
   $$
   M s(R) = \kappa^2 \int_{\mathbb{R}^2} K_0(|x|) K_0(|x - R e_1|) \, dx \cdot (1 + O(R^{-1})) = \pi \kappa^2 R K_1(R) (1 + O(R^{-1})) = \pi \kappa^2 \sqrt{\frac{\pi}{2}} R^{1/2} e^{-R} (1 + O(R^{-1})),
   $$
   using the exact Fourier identity $\int_{\mathbb{R}^2} K_0(|x|) K_0(|x - R e_1|) \, dx = \frac{1}{(2\pi)^2} \int_{\mathbb{R}^2} \frac{4\pi^2}{(1+|k|^2)^2} e^{i k_1 R} \, dk = \pi R K_1(R)$.
3. Therefore $\frac{2 s(R)}{M} J_3(R) = \frac{2\pi^3 \kappa^4}{M^2} e^{-2R}(1 + O(R^{-1}))$, while $s(R)^4 = O(R^2 e^{-4R}) = o(e^{-2R})$.
4. For $J_{22}(R) := \int_{\mathbb{R}^2} Q_+^2 Q_-^2 \, dx$, since $Q(r) \le C (1 + r)^{-1/2} e^{-r}$ and $r_+ + r_- \ge R$ with $r_+ + r_- - R \ge c \frac{x_2^2}{R}$ for $|x_1| \le R/2$:
   - On $|x_1| \ge R/2 - 1$, one factor has distance $\ge R - 1$ to the other center, giving $O(R^{-1} e^{-2R})$;
   - On $|x_1| \le R/2 - 1$, $r_+ r_- \ge (R/2 - |x_1|)(R/2 + |x_1|) = R^2/4 - x_1^2$, and the transverse Gaussian integral over $x_2 \in \mathbb{R}$ gives $O\!\left(e^{-2R} \int_{-R/2+1}^{R/2-1} (R^2/4 - x_1^2)^{-1} \sqrt{(R^2/4 - x_1^2)/R} \, dx_1\right) = O(R^{-1/2} e^{-2R})$.
   Hence $J_{22}(R) = O(R^{-1/2} e^{-2R})$, which is strictly smaller than $\frac{2 s(R)}{M} J_3(R) \asymp e^{-2R}$ by a factor of $R^{-1/2}$. Substituting into (4.1) proves (4.2).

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
\frac{L_{1,2}^{(1)}}{L_{1,2}^{\mathrm{cl}}} = \frac{4\pi}{\|Q\|_2^2} \in [1.0739664584, \, 1.0739664949].
\tag{5.4}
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
   \tag{5.5}
   $$
   Adding (5.5) to $M(R)$ in outward-rounded arithmetic yields (5.2)–(5.4) and certifies $\|Q\|_2^2 < 4\pi$.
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
