# Rigorous Computer-Assisted Lower Bound on the Hausdorff Dimension of the Classical Lorenz Attractor

**Problem:** Physics Commons `PC-90406` (Issue `#3457`)
**Main Result (Milestone 1):** For the classical Lorenz attractor $\Lambda \subset \mathbb{R}^3$ at parameters $\sigma = 10$, $\rho = 28$, $\beta = 8/3$,
$$
\dim_H(\Lambda) \;\ge\; L \;=\; \frac{4113}{2000} \;=\; 2.0565.
$$
Combined with the known Lyapunov dimension upper bound of Leonov (2002) and Leonov–Kuznetsov–Korzhemanova–Kusakin (2016), rigorously enclosed by $U = \frac{60033}{25000} = 2.40132$, we obtain the explicit certified rational enclosure
$$
\frac{4113}{2000} \;=\; 2.0565 \;\le\; \dim_H(\Lambda) \;\le\; \frac{60033}{25000} \;=\; 2.40132, \qquad U - L = 0.34482.
$$

---

## 1. Statement of the Main Theorem

Consider the classical Lorenz system in $\mathbb{R}^3$:
$$
\dot{x} = \sigma(y - x), \qquad \dot{y} = \rho x - y - xz, \qquad \dot{z} = xy - \beta z,
\tag{1}
$$
with $\sigma = 10$, $\rho = 28$, $\beta = 8/3$, and denote its smooth flow by $\varphi_t : \mathbb{R}^3 \to \mathbb{R}^3$. By Tucker's computer-assisted proof (2002), equation (1) possesses a robust singular-hyperbolic strange attractor $\Lambda \subset \mathbb{R}^3$ containing the origin $0 = (0,0,0)$, defined as the maximal invariant set $\Lambda = \bigcap_{t \ge 0} \varphi_t(U_T)$ of Tucker's forward-invariant trapping region $U_T$.

**Theorem 1.** *Let $\Lambda \subset \mathbb{R}^3$ be the classical Lorenz attractor at $(\sigma, \rho, \beta) = (10, 28, 8/3)$. Then*
$$
\dim_H(\Lambda) \;\ge\; \frac{4113}{2000} \;=\; 2.0565.
$$

**Corollary 1.** *Combining Theorem 1 with Leonov's exact Lyapunov dimension formula for the global Lorenz attractor,*
$$
\dim_H(\Lambda) \;\le\; \dim_L(\Lambda) \;=\; 3 - \frac{2(\sigma + \beta + 1)}{\sigma + 1 + \sqrt{(\sigma - 1)^2 + 4\sigma\rho}} \;=\; 3 - \frac{82}{3(11 + \sqrt{1201})} \;<\; \frac{60033}{25000} \;=\; 2.40132,
$$
*yields $\dim_H(\Lambda) \in \bigl[\frac{4113}{2000},\, \frac{60033}{25000}\bigr] = [2.0565,\, 2.40132]$.*

### Overview of Proof Architecture

Our proof achieves **Milestone 1** ($L > 2$) — and in fact captures over $90\%$ of the numerically estimated excess $\dim_H(\Lambda) - 2 \approx 0.0627$ — while remaining completely elementary in its dimension-theoretic core:

1. **Exact coordinate conjugacy and symmetry reduction (§2):** We pass from standard Lorenz coordinates $(x, y, z)$ to Tucker's diagonalized coordinates $(X_0, X_1, X_2)$ on the Poincaré section $\Sigma = [-6, 6]^2 \times \{27\}$, and apply a degree-6 rational shear diffeomorphism $\Phi(u, v) = (u, \psi(u) + v)$ ($\det D\Phi \equiv 1$) aligning the horizontal coordinate $u$ with the attractor centerline and the vertical coordinate $v \in [-\delta, \delta]$ ($\delta = 2^{-11}$) with the strongly contracting direction.
2. **Airtight inclusion in Tucker's attractor $\Lambda$ (§3):** Using Fabian Immler's Isabelle/HOL formalization (`Lorenz_Approximation`, `Lorenz_C0`, `Lorenz_C1`; *J. Autom. Reason.* 61 (2018), 73–111) of Tucker's trapping region $N_I = N_I^+ \cup N_I^- \subset \Sigma$ (400 dyadic rectangles plus their $S$-symmetric images, encoded verbatim in `ni_boxes.h`), together with a rigorous computer-assisted proof that the unstable branch $W^u(0)^+$ hits $\Sigma$ strictly inside $\operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$, we prove that the maximal invariant set $\Lambda_I$ of $N_I$ satisfies $\Lambda_I \subset \Lambda$. Every backward-invariant set constructed strictly inside $N_I^+ \setminus \Gamma$ therefore lies inside $\Lambda$.
3. **One-step overlapping Markov strip system (§4):** Rather than composing high iterates $R^m$ (which amplifies interval wrapping) or bounding $C^2$ holonomy distortion, we construct a **1-step** overlapping Markov graph on $225$ active rectangles $D_i = J_i \times [-\delta, \delta] \subset \operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$ strictly bounded away from the singular curve $\Gamma = W^s(0) \cap \Sigma$ (gap $> 0.088$). Every target rectangle $D_i$ has at most two incoming edges — at most one from the left of $\Gamma$ and at most one from the right of $\Gamma$ — whose source rectangles are strictly disjoint. Because the symmetry-reduced return map $\tilde{R}$ is injective on $N_I^+ \setminus \Gamma$, incoming horizontal strips inside every $D_i$ are strictly disjoint.
4. **Elementary zero-$C^2$ vertical thickness, gap, and Mass Distribution Principle (§5):** Using only $C^1$ unstable-cone invariance ($|\eta'| \le \alpha |\xi'|$ with $\alpha = 5/32$), Liouville's exact determinant identity $\det DG(u, v) = \frac{f_z(\Phi(u,v))}{f_z(\Phi(G(u,v)))} e^{-\frac{41}{3} \tau(\Phi(u,v))}$ (which eliminates catastrophic cancellation in the $\sim 10^{-5}$ determinant), the Fundamental Theorem of Calculus, and a finite positive Perron–Frobenius vector certificate $(A(s) v)_i \ge v_i$, we prove $\dim_H(E) \ge 1 + s$ directly via the Mass Distribution Principle and lift to $\dim_H(\Lambda) \ge 2 + s$ via a local 3D flow box — requiring **no $C^2$ bounds and no black-box thermodynamic formalism or geometric measure theory theorems**.
5. **Validated interval-arithmetic verification (§6):** All ODE, variational, topological covering, inclusion, and Perron–Frobenius inequalities are verified in `verify_lorenz.cpp` (compiled and checked by `verify.py`) using outward-rounded IEEE-754 interval arithmetic (`FE_UPWARD`, `-frounding-math -fno-fast-math -fno-associative-math`), order-16 Taylor series with Moore rough enclosures, CAPD doubleton Lohner propagation, and Mean Value Theorem refinement. Total wall-clock verification time is $\approx 25\text{ s}$ on 16 cores.

---

## 2. Coordinates, Symmetry, and Liouville's Determinant Formula

### 2.1 Tucker's Diagonalized Coordinates
Let $\Delta := \sqrt{(\sigma + 1)^2 + 4\sigma(\rho - 1)} = \sqrt{121 + 1080} = \sqrt{1201}$, and set
$$
K_1 = \frac{10}{\Delta}, \qquad K_2 = \frac{9 + \Delta}{20}, \qquad K_3 = \frac{9 - \Delta}{20}, \qquad E_1 = \frac{-11 + \Delta}{2}, \qquad E_2 = \frac{-11 - \Delta}{2}, \qquad E_3 = -\frac{8}{3}.
$$
The linear isomorphism $P : \mathbb{R}^3 \to \mathbb{R}^3$ given by
$$
x = X_0 + X_1, \qquad y = K_2 X_0 + K_3 X_1, \qquad z = X_2,
\tag{2}
$$
with inverse $X_0 = K_1(y - K_3 x)$, $X_1 = K_1(K_2 x - y)$, $X_2 = z$ (since $K_2 - K_3 = \Delta/10 = K_1^{-1}$), conjugates the classical Lorenz system (1) to Tucker's diagonalized system:
$$
\dot{X}_0 = E_1 X_0 - K_1(X_0 + X_1) X_2, \qquad \dot{X}_1 = E_2 X_1 + K_1(X_0 + X_1) X_2, \qquad \dot{X}_2 = E_3 X_2 + (X_0 + X_1)(K_2 X_0 + K_3 X_1).
\tag{3}
$$
Both (1) and (3) are invariant under the exact linear involution $S(x, y, z) = (-x, -y, z)$, equivalently $S(X_0, X_1, X_2) = (-X_0, -X_1, X_2)$, which preserves the Poincaré section
$$
\Sigma := [-6, 6] \times [-6, 6] \times \{27\} \subset \{X_2 = 27\}.
$$
Let $\Gamma := \{p \in \Sigma : \forall t > 0,\; \varphi_t(p) \notin \Sigma \text{ and } \lim_{t \to +\infty} \varphi_t(p) = 0\}$ be the first-hit curve of $W^s(0)$ on $\Sigma$, and let $R : \mathrm{Dom}(R) \to \Sigma$ be the Poincaré first-return map $R(p) = \varphi_{\tau(p)}(p)$ on $\Sigma$. By uniqueness of solutions to (1) in forward and backward time, $R$ is injective on $\mathrm{Dom}(R)$ and commutes with $S$: $R(S(p)) = S(R(p))$.

### 2.2 Symmetry-Reduced Return Map and Centerline Shear Coordinates
Let $N_I^+ \subset \Sigma$ be the union of the 400 dyadic rectangles from Immler's Archive of Formal Proofs (`Lorenz_Approximation/Result_File_Coarse.thy`, formalizing Tucker's `ResultFile`), stored verbatim as integer quadruples $(x_0, x_1, y_0, y_1)$ in `ni_boxes.h`, where each rectangle represents
$$
\left[\frac{x_0 - 1}{256},\, \frac{x_1 + 1}{256}\right] \times \left[\frac{y_0 - 1}{256},\, \frac{y_1 + 1}{256}\right] \times \{27\},
$$
and let $N_I^- := S(N_I^+)$, $N_I := N_I^+ \cup N_I^-$.

**Lemma 2.1 (Disjointness and Injectivity).** *The sets $N_I^+$ and $N_I^-$ are strictly disjoint. Consequently, the symmetry-reduced first-return map $\tilde{R} : N_I^+ \setminus \Gamma \to N_I^+$ defined by*
$$
\tilde{R}(p) := \begin{cases} R(p) & \text{if } R(p) \in N_I^+, \\ S(R(p)) & \text{if } R(p) \in N_I^-, \end{cases}
$$
*is injective.*

*Proof.* `[Check 1]` in `verify_lorenz.cpp` verifies in interval arithmetic that $5 X_1 - 2 X_0 > 0$ on every one of the 400 rectangles of $N_I^+$ (the minimum value is $3.984375 > 0$). Hence $5 X_1 - 2 X_0 < 0$ on $N_I^- = S(N_I^+)$, so $N_I^+ \cap N_I^- = \emptyset$. If $p_1, p_2 \in N_I^+ \setminus \Gamma$ satisfy $\tilde{R}(p_1) = \tilde{R}(p_2)$, then either $R(p_1) = R(p_2)$ or $R(p_1) = S(R(p_2)) = R(S(p_2))$. By injectivity of $R$, either $p_1 = p_2$ or $p_1 = S(p_2)$. Since $p_1, p_2 \in N_I^+$ and $N_I^+ \cap S(N_I^+) = \emptyset$, the second case is impossible; thus $p_1 = p_2$. $\square$

Next, define the exact rational degree-6 polynomial
$$
\psi(u) := 10^{-6}\bigl(1888756 + 332603 u - 41210 u^2 + 3746 u^3 - 369 u^4 + 46 u^5 - 4 u^6\bigr)
$$
and the shear diffeomorphism $\Phi : \mathbb{R}^2 \to \{X_2 = 27\}$, $\Phi(u, v) := (u,\, \psi(u) + v,\, 27)$. Its derivative in $(X_0, X_1)$ coordinates is
$$
D\Phi(u, v) = \begin{pmatrix} 1 & 0 \\ \psi'(u) & 1 \end{pmatrix}, \qquad \det D\Phi(u, v) \equiv 1.
$$
Let $G := \Phi^{-1} \circ \tilde{R} \circ \Phi$ wherever defined.

**Lemma 2.2 (Exact Liouville Determinant Identity).** *At every point $z = (u, v)$ where $\tilde{R}$ is $C^1$ near $p = \Phi(z)$ with first-return time $\tau(p)$ and $f_z(p) < 0$, $f_z(R(p)) < 0$,*
$$
\det DG(z) \;=\; \frac{f_z(p)}{f_z(R(p))} \exp\!\left(-\frac{41}{3}\,\tau(p)\right) \;>\; 0.
\tag{4}
$$

*Proof.* The Lorenz vector field (1) has constant divergence $\operatorname{div}(f) = -\sigma - 1 - \beta = -10 - 1 - 8/3 = -41/3$ everywhere in $\mathbb{R}^3$. By Liouville's theorem, $\det D\varphi_{\tau(p)}(p) = \exp(-\frac{41}{3}\tau(p))$. Expressing the linear map $D\varphi_{\tau(p)}(p)$ in the basis $(e_1, e_2, f(p))$ at $p$ and $(e_1, e_2, f(R(p)))$ at $R(p)$ (using $D\varphi_{\tau(p)}(p) f(p) = f(R(p))$ and $DR(p) w = D\varphi_{\tau(p)}(p) w + (D\tau(p) w) f(R(p)) \in T_{R(p)}\Sigma$) gives
$$
\det D\varphi_{\tau(p)}(p) = \frac{\det[e_1, e_2, f(R(p))]}{\det[e_1, e_2, f(p)]} \det DR(p) = \frac{f_z(R(p))}{f_z(p)} \det DR(p).
$$
Since $P$ is a constant linear isomorphism, $S|_\Sigma(X_0, X_1) = (-X_0, -X_1)$ has $\det(DS|_\Sigma) = (-1)^2 = +1$, and $\det D\Phi \equiv 1$, we have $\det DG(z) = \det D\tilde{R}(p) = \det DR(p) = \frac{f_z(p)}{f_z(R(p))} e^{-\frac{41}{3}\tau(p)}$. Since $f_z(p) < 0$ and $f_z(R(p)) < 0$, the ratio is strictly positive. $\square$

---

## 3. Rigorous Inclusion in Tucker's Attractor $\Lambda$

We rely on two published results regarding the classical Lorenz system (1):
- **Tucker (2002), Main Theorem** (*Found. Comput. Math.* **2** (2002), 53–117): the classical Lorenz equations support a robust singular-hyperbolic strange attractor $\Lambda = \bigcap_{t \ge 0} \varphi_t(U_T)$ containing the origin $0 \in \operatorname{int}(U_T)$. In particular, $\Lambda$ is a compact, $\varphi_t$-invariant attracting set whose intersection with $\Sigma$ contains nontrivial $C^1$ local unstable manifolds accumulating on $W^u(0) \cap \Sigma$.
- **Immler (2018)** (*J. Autom. Reason.* **61** (2018), 73–111; Isabelle/HOL Archive of Formal Proofs entries `Lorenz_Approximation`, `Lorenz_C0`, `Lorenz_C1`, theorem `lorenz_bounds` and lemma `expansion_main` under Tucker's local normal-form condition `NF`): on the explicit compact set $N_I = N_I^+ \cup N_I^- \subset \Sigma$ defined by the 400 dyadic rectangles in `ni_boxes.h` and their $S$-images,
  1. every $p \in N_I \setminus \Gamma$ returns to $\Sigma$ with $R(p) \in N_I$,
  2. the cone field $\mathcal{C}$ is forward-invariant under $DR$ with uniform expansion satisfying Tucker's combinatorial criterion (`expansion_main`), which by Tucker (2002, §2) yields a uniformly contracting $DR$-invariant $C^1$ stable foliation $\mathcal{W}^s$ on $N_I$ whose 1D quotient map $\bar{R}$ is locally eventually onto (l.e.o.).

**Lemma 3.1 ($q^+ \in W^u(0)^+ \cap \operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$).** *The positive branch $W^u(0)^+$ of the 1D unstable manifold of the origin intersects $\Sigma$ at a point $q^+ \in \Lambda \cap \operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$.*

*Proof.* First, since $0 \in \Lambda \subset \operatorname{int}(U_T)$ and $\varphi_t(U_T) \subset U_T$ for all $t \ge 0$, every $y \in W^u(0)$ satisfies $\varphi_{-t}(y) \in U_T$ for all sufficiently large $t \ge T$, whence $y = \varphi_t(\varphi_{-t}(y)) \in \varphi_t(U_T)$ for all $t \ge T$. Since $\varphi_s(U_T)$ is nested decreasing in $s$, $y \in \bigcap_{t \ge 0} \varphi_t(U_T) = \Lambda$. Thus $W^u(0) \subset \Lambda$.

Second, in Tucker's coordinates (3), consider the closed wedge
$$
W_\varepsilon := \bigl\{(X_0, X_1, X_2) : 0 \le X_0 \le \varepsilon,\; |X_1| \le c_1 X_0,\; |X_2| \le c_2 X_0\bigr\}
$$
with $\varepsilon = 2^{-13}$, $c_1 = 2^{-10}$, $c_2 = 2^{-7}$. `[Check 2]` in `verify_lorenz.cpp` rigorously verifies in interval arithmetic that on $W_\varepsilon \setminus \{0\}$:
1. $\dot{X}_0 / X_0 > 10 > 0$,
2. $(X_1 / X_0)(\dot{X}_1 / X_0) < 0$ on the side faces $|X_1| = c_1 X_0$, so $\frac{d}{dt}(X_1^2 - c_1^2 X_0^2) < 0$,
3. $(X_2 / X_0)(\dot{X}_2 / X_0) < 0$ on the side faces $|X_2| = c_2 X_0$, so $\frac{d}{dt}(X_2^2 - c_2^2 X_0^2) < 0$.

Since $W^u_{\mathrm{loc}}(0)^+$ is tangent to the positive $X_0$-axis $(1, 0, 0)$ at $0$, the trajectory $\gamma^+(t) \subset W^u(0)^+$ enters $\operatorname{int}(W_\varepsilon)$ for sufficiently negative $t$, cannot exit through the side faces $|X_1| = c_1 X_0$ or $|X_2| = c_2 X_0$, and has $\dot{X}_0 > 10 X_0$, so it must exit through the front face $F_\varepsilon := \{\varepsilon\} \times [-c_1\varepsilon, c_1\varepsilon] \times [-c_2\varepsilon, c_2\varepsilon]$. Rigorous Lohner integration of $F_\varepsilon$ in `[Check 2]` certifies that every trajectory starting in $F_\varepsilon$ crosses $\Sigma$ downward inside
$$
X_0 \in [-4.343430,\, -4.340102], \qquad X_1 \in [-0.884047,\, -0.878588],
$$
which lies strictly inside $\operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$. Hence $q^+ \in W^u(0)^+ \cap \Sigma \subset \Lambda \cap \operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$. $\square$

**Proposition 3.2 (Inclusion of Backward-Invariant Subsets of $N_I \setminus \Gamma$ in $\Lambda$).** *Let $x \in N_I \setminus \Gamma$ be any point admitting an infinite backward sequence $(y_k)_{k \ge 0} \subset N_I \setminus \Gamma$ such that $y_0 = x$ and $R(y_k) = y_{k-1}$ for all $k \ge 1$. Then $x \in \Lambda$.*

*Proof.* By Lemma 3.1, $q^+ \in \Lambda \cap \operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$. Since $\Lambda$ is Tucker's singular-hyperbolic attractor, regular points of $\Lambda \cap \Sigma$ carrying nontrivial $C^1$ local unstable curves $W^u_{\mathrm{loc}}(p) \subset \Lambda \cap \Sigma$ accumulate on $q^+ \in \operatorname{int}_\Sigma(N_I^+)$; thus there exists a nontrivial $C^1$ unstable arc $\gamma_0 \subset \Lambda \cap \operatorname{int}_\Sigma(N_I^+)$. Because points on $\gamma_0$ separate exponentially under forward iteration of $R$ whereas points on a single stable leaf of $\mathcal{W}^s$ converge exponentially, $\gamma_0$ is not contained in a single leaf of $\mathcal{W}^s$. Its quotient projection $\pi(\gamma_0)$ is therefore a non-degenerate interval $J_0$ in the 1D leaf space $I$ of $N_I$.

By the l.e.o. property of the quotient map $\bar{R}$ on $N_I$, there exists $n \ge 0$ such that $\bar{R}^n(J_0) = I$; equivalently, $R^n(\gamma_0) \subset \Lambda \cap N_I$ intersects every stable leaf $\mathcal{W}^s(y)$ for every $y \in N_I$. For each $k \ge 1$, pick $z_k \in R^n(\gamma_0) \cap \mathcal{W}^s(y_k)$. Then:
- $z_k \in \Lambda \cap N_I$, so $R^k(z_k) \in \Lambda \cap N_I$ by forward invariance of $\Lambda$ (note $y_k$ stays away from $\Gamma$ for $k$ steps, and by invariance of $\mathcal{W}^s$ the leaves $\mathcal{W}^s(R^j(y_k))$ stay disjoint from $\Gamma$ for $0 \le j < k$);
- $\operatorname{dist}(R^k(z_k), x) = \operatorname{dist}(R^k(z_k), R^k(y_k)) \le C \lambda_s^k \to 0$ as $k \to \infty$ by uniform contraction along $\mathcal{W}^s$.

Since $\Lambda$ is closed, $x = \lim_{k \to \infty} R^k(z_k) \in \Lambda$. $\square$

---

## 4. Overlapping 1-Step Markov Strip System and Vertical Gap Lemma

Let $\delta = 2^{-11} = 1/2048$, $\alpha = 5/32$, and consider a finite collection of closed intervals $J_1, \dots, J_P \subset [-1.625, 2.625] \setminus (0.6875, 0.875)$ (allowed to overlap!) with rectangles $D_i := J_i \times [-\delta, \delta]$, where each $J_i = [a_i, b_i]$ lies strictly on one side of $\Gamma$:
- $\text{side}(i) = -1$ if $b_i \le 0.6875$ (left of $\Gamma$, where $R$ maps $N_I^+$ into $N_I^-$ so $\tilde{R} = S \circ R$),
- $\text{side}(i) = +1$ if $a_i \ge 0.8750$ (right of $\Gamma$, where $R$ maps $N_I^+$ into $N_I^+$ so $\tilde{R} = R$).

Suppose the following conditions hold on every $D_j$ ($j = 1, \dots, P$):
- **(H1) Inclusion:** $\Phi(D_j) \subset \operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$ and $f_z < 0$ on $\Phi(D_j)$, and $G = \Phi^{-1} \circ \tilde{R} \circ \Phi$ is $C^1$ on a neighborhood of $D_j$.
- **(H2) Vertical trapping:** $G_2(D_j) \subset (-\delta, \delta)$.
- **(H3) Unstable cone invariance:** Writing $DG(z) = \begin{pmatrix} A(z) & B(z) \\ C(z) & E(z) \end{pmatrix}$, on every $D_j$ the sign of $A(z)$ is constant ($\operatorname{sign}(A(z)) = \text{side}(j)$), $|A(z)| - \alpha |B(z)| > 0$, and
  $$
  \frac{|C(z)| + \alpha |E(z)|}{|A(z)| - \alpha |B(z)|} \;\le\; \alpha.
  \tag{5}
  $$
  Hence the cone $C^u_\alpha := \{(\xi, \eta) \in \mathbb{R}^2 : |\eta| \le \alpha |\xi|\}$ is forward-invariant under $DG(z)$ with nonvanishing horizontal component $\xi' = A\xi + B\eta \neq 0$.

For each target $i \in \{1, \dots, P\}$, we assign an incoming edge set $\mathrm{In}(i) \subset \{1, \dots, P\}$ of size $|\mathrm{In}(i)| \in \{1, 2\}$ containing **at most one** $j$ with $\text{side}(j) = -1$ and **at most one** $j$ with $\text{side}(j) = +1$, such that for every $j \in \mathrm{In}(i)$:
- **(H4) Horizontal covering:** Either $G_1(\{a_j\} \times [-\delta, \delta]) < a_i$ and $G_1(\{b_j\} \times [-\delta, \delta]) > b_i$ (if $\text{side}(j) = +1$), or $G_1(\{a_j\} \times [-\delta, \delta]) > b_i$ and $G_1(\{b_j\} \times [-\delta, \delta]) < a_i$ (if $\text{side}(j) = -1$).
- **(H5) Contraction rate lower bound:** There is an explicit constant $\lambda_{j \to i} \in (0, 1)$ such that for every $z \in D_j$ with $G_1(z) \in J_i$,
  $$
  \frac{|A(z)| + \alpha |B(z)|}{\det DG(z)} \;\le\; \frac{1}{\lambda_{j \to i}}.
  \tag{6}
  $$

Now define a **backward admissible path** of length $n \ge 0$ starting at $s_0 \in \{1, \dots, P\}$ to be a tuple $\omega = (s_0, s_1, \dots, s_n)$ with $s_r \in \mathrm{In}(s_{r-1})$ for all $r = 1, \dots, n$, and define the nested horizontal strips inductively:
$$
H_{(s_0)} := D_{s_0}, \qquad H_{(s_0, s_1, \dots, s_n)} := G\bigl(D_{s_1} \cap H_{(s_1, \dots, s_n)}\bigr) \cap D_{s_0} \qquad (n \ge 1).
\tag{7}
$$
Note that for $n = 1$, $H_{(s_0, s_1)} = G(D_{s_1}) \cap D_{s_0}$.

**Lemma 4.1 (Horizontal Strip Structure & Minimum Gap).**
1. *For every backward admissible path $\omega = (s_0, \dots, s_n)$, $H_\omega$ is a horizontal strip*
   $$
   H_\omega = \{(u, v) : u \in J_{s_0},\; h^-_\omega(u) \le v \le h^+_\omega(u)\},
   $$
   *where $h^-_\omega, h^+_\omega : J_{s_0} \to [-\delta, \delta]$ are $C^1$ functions with $h^-_\omega(u) < h^+_\omega(u)$ and $|(h^\pm_\omega)'(u)| \le \alpha$ for all $u \in J_{s_0}$.*
2. *For every $i \in \{1, \dots, P\}$ and distinct $j_1, j_2 \in \mathrm{In}(i)$, the compact strips $H_{(i, j_1)}$ and $H_{(i, j_2)}$ are strictly disjoint. Consequently,*
   $$
   \eta_0 := \min_{i = 1, \dots, P} \;\min_{\substack{j_1, j_2 \in \mathrm{In}(i) \\ j_1 \neq j_2}} \;\min_{u \in J_i} \operatorname{dist}\bigl([h^-_{(i, j_1)}(u), h^+_{(i, j_1)}(u)],\; [h^-_{(i, j_2)}(u), h^+_{(i, j_2)}(u)]\bigr) \;>\; 0.
   \tag{8}
   $$
3. *For every backward admissible path $\tau = (s_0, \dots, s_k)$ ($k \ge 0$), every pair of distinct $a, b \in \mathrm{In}(s_k)$, and every $u_0 \in J_{s_0}$, writing $I_\omega(u_0) := [h^-_\omega(u_0), h^+_\omega(u_0)]$,*
   $$
   \operatorname{dist}\bigl(I_{\tau a}(u_0),\, I_{\tau b}(u_0)\bigr) \;\ge\; \eta_0 \prod_{r=1}^k \lambda_{s_r \to s_{r-1}}.
   \tag{9}
   $$
   *(With empty product equal to $1$ when $k = 0$.)*

*Proof.*
**(1)** By induction on $n$. For $n = 0$, $h^-_{(s_0)} \equiv -\delta$, $h^+_{(s_0)} \equiv +\delta$, slope $0 \le \alpha$. For $n \ge 1$, write $\omega = (s_0, \omega')$ with $\omega' = (s_1, \dots, s_n)$ and $s_1 \in \mathrm{In}(s_0)$. By induction, the top and bottom boundaries of $H_{\omega'} \subset D_{s_1}$ are $C^1$ curves $\gamma^\pm(u) = (u, h^\pm_{\omega'}(u))$ ($u \in J_{s_1}$) whose tangent vectors lie in $C^u_\alpha$. By (H1)–(H3), $G$ is a $C^1$ diffeomorphism on a neighborhood of $D_{s_1}$ mapping $C^u_\alpha$ into $C^u_\alpha$ with strictly monotonic horizontal coordinate $G_1$ along $\gamma^\pm$. By (H4), $G_1(\gamma^\pm(J_{s_1})) \supset J_{s_0}$; by (H2), $G_2(H_{\omega'}) \subset (-\delta, \delta)$. Thus $G(\gamma^\pm) \cap D_{s_0}$ are graphs of disjoint $C^1$ functions over $J_{s_0}$ with slope bounded by $\alpha$, which we label $h^-_\omega(u) < h^+_\omega(u)$. Because $G(\partial_{\text{left/right}} H_{\omega'})$ lies strictly outside $J_{s_0} \times \mathbb{R}$, the connected open region $\{(u, v) : u \in \operatorname{int}(J_{s_0}),\; h^-_\omega(u) < v < h^+_\omega(u)\}$ cannot meet $\partial G(H_{\omega'})$ and contains points inside $G(H_{\omega'})$; taking closures yields $H_\omega = G(H_{\omega'}) \cap D_{s_0} = \{(u, v) : u \in J_{s_0},\; h^-_\omega(u) \le v \le h^+_\omega(u)\}$.

**(2)** If $j_1, j_2 \in \mathrm{In}(i)$ are distinct, then by construction one has $\text{side}(j_1) = -1$ ($J_{j_1} \subset [-1.625, 0.6875]$) and the other has $\text{side}(j_2) = +1$ ($J_{j_2} \subset [0.875, 2.625]$). Thus $D_{j_1} \cap D_{j_2} = \emptyset$. Since $G = \Phi^{-1} \circ \tilde{R} \circ \Phi$ is injective on $\bigcup_j D_j$ (Lemma 2.1), $G(D_{j_1}) \cap G(D_{j_2}) = \emptyset$, so $H_{(i, j_1)}$ and $H_{(i, j_2)}$ are disjoint compact strips over $J_i$. Continuity on the compact interval $J_i$ yields $\eta_0 > 0$.

**(3)** For any horizontal strip $S = \{(u, v) : u \in J_{s_1},\; g^-(u) \le v \le g^+(u)\} \subset D_{s_1}$ bounded by $C^1$ curves of slope $\le \alpha$ with minimum vertical thickness $w_{\min}(S) := \min_{u \in J_{s_1}}(g^+(u) - g^-(u)) > 0$, consider its image strip $S' = G(S) \cap D_{s_0}$ (which by the proof of (1) is bounded by $C^1$ curves $\tilde{g}^-(u) < \tilde{g}^+(u)$ of slope $\le \alpha$ on $J_{s_0}$). Fix any $u_0 \in J_{s_0}$, let $v_- = \tilde{g}^-(u_0) < v_+ = \tilde{g}^+(u_0)$, and define the $C^1$ preimage curve
$$
\alpha(t) = (u(t), v(t)) := (G|_{D_{s_1}})^{-1}(u_0, t), \qquad t \in [v_-, v_+].
$$
Its endpoints $\alpha(v_-), \alpha(v_+)$ lie on opposite boundary curves of $S$; without loss of generality (reversing roles if $G$ reverses vertical orientation), $v(v_+) = g^+(u(v_+))$ and $v(v_-) = g^-(u(v_-))$. For every $t \in [v_-, v_+]$, we have $G(\alpha(t)) = (u_0, t) \in D_{s_0}$ (so $G_1(\alpha(t)) = u_0 \in J_{s_0}$) and
$$
\alpha'(t) = DG(\alpha(t))^{-1} \begin{pmatrix} 0 \\ 1 \end{pmatrix} = \frac{1}{\det DG(\alpha(t))} \begin{pmatrix} -B(\alpha(t)) \\ A(\alpha(t)) \end{pmatrix}.
$$
Using the triangle inequality, $|(g^-)'| \le \alpha$, the Fundamental Theorem of Calculus, and (H5):
$$
\begin{aligned}
w_{\min}(S) &\le g^+(u(v_+)) - g^-(u(v_+)) \\
&\le |v(v_+) - v(v_-)| + |g^-(u(v_-)) - g^-(u(v_+))| \\
&\le |v(v_+) - v(v_-)| + \alpha |u(v_+) - u(v_-)| \\
&\le \int_{v_-}^{v_+} \bigl(|v'(t)| + \alpha |u'(t)|\bigr)\, dt \\
&= \int_{v_-}^{v_+} \frac{|A(\alpha(t))| + \alpha |B(\alpha(t))|}{\det DG(\alpha(t))}\, dt \;\le\; \frac{v_+ - v_-}{\lambda_{s_1 \to s_0}}.
\end{aligned}
$$
Hence $\tilde{g}^+(u_0) - \tilde{g}^-(u_0) = v_+ - v_- \ge \lambda_{s_1 \to s_0} \, w_{\min}(S)$ for every $u_0 \in J_{s_0}$, so
$$
w_{\min}\bigl(G(S) \cap D_{s_0}\bigr) \;\ge\; \lambda_{s_1 \to s_0}\, w_{\min}(S).
\tag{10}
$$
Now fix $\tau = (s_0, \dots, s_k)$ and distinct $a, b \in \mathrm{In}(s_k)$. By (2), one of $H_{(s_k, a)}, H_{(s_k, b)}$ lies strictly below the other in $D_{s_k}$; let $S_0 \subset D_{s_k}$ be the closed gap strip between them (bounded by $h^+_{(s_k, a)}$ and $h^-_{(s_k, b)}$, or vice versa), which has boundary slopes $\le \alpha$ and $w_{\min}(S_0) \ge \eta_0$. Applying (10) $k$ times along $s_k \to s_{k-1} \to \dots \to s_0$ shows that the gap strip separating $H_{\tau a}$ and $H_{\tau b}$ in $D_{s_0}$ has minimum vertical thickness at least $\eta_0 \prod_{r=1}^k \lambda_{s_r \to s_{r-1}}$, proving (9). $\square$

---

## 5. Markov Mass Distribution Principle and 3D Flow-Box Lift

**Theorem 5.1 (Dimension Lower Bound from a Positive Perron–Frobenius Vector).** *Under hypotheses (H1)–(H5), suppose there exist $s > 0$ and a strictly positive vector $v = (v_1, \dots, v_P) \in \mathbb{R}_{>0}^P$ such that*
$$
\sum_{j \in \mathrm{In}(i)} \lambda_{j \to i}^s\, v_j \;\ge\; v_i \qquad \text{for every } i \in \{1, \dots, P\}.
\tag{11}
$$
*Then $\dim_H(\Lambda) \ge 2 + s$.*

*Proof.* Fix any vertex $s_0 \in \{1, \dots, P\}$ and consider the compact set
$$
E := \bigcap_{n=1}^\infty \;\bigcup_{\omega \in \Omega_n(s_0)} H_\omega \;\subset\; D_{s_0},
$$
where $\Omega_n(s_0)$ is the set of backward admissible paths of length $n$ starting at $s_0$.

**Step 1 ($\Phi(E) \subset \Lambda$).** Let $z \in E$. By nested compactness of the strips $H_\omega$, there exists an infinite backward admissible sequence $(s_0, s_1, s_2, \dots)$ such that $z \in H_{(s_0, \dots, s_n)}$ for all $n \ge 1$. By (7), setting $z_0 = z$ and $z_k = (G|_{D_{s_k}})^{-1}(z_{k-1}) \in D_{s_k}$ for all $k \ge 1$ yields a backward $G$-orbit in $\bigcup_{j=1}^P D_j$. Setting $p_k := S^{\epsilon_k}(\Phi(z_k)) \in N_I \setminus \Gamma$ (with $\epsilon_0 = 0$ and $\epsilon_k \in \{0, 1\}$ chosen to undo the symmetry sign at each step, using $R \circ S = S \circ R$) gives an infinite backward $R$-orbit $(p_k)_{k \ge 0} \subset N_I \setminus \Gamma$ with $p_0 = \Phi(z)$ and $R(p_k) = p_{k-1}$. By Proposition 3.2, $\Phi(z) \in \Lambda$. Thus $\Phi(E) \subset \Lambda$.

**Step 2 (1D vertical slice measure $\mu_u$).** For each $i \in \{1, \dots, P\}$ and $j \in \mathrm{In}(i)$, define the transition probability
$$
p_{i \leftarrow j} := \frac{\lambda_{j \to i}^s\, v_j}{\sum_{j' \in \mathrm{In}(i)} \lambda_{j' \to i}^s\, v_{j'}} \;\le\; \frac{\lambda_{j \to i}^s\, v_j}{v_i},
$$
where the inequality follows from (11). Clearly $p_{i \leftarrow j} > 0$ and $\sum_{j \in \mathrm{In}(i)} p_{i \leftarrow j} = 1$. Fix $u \in J_{s_0}$ and let $K(u) := \{v \in [-\delta, \delta] : (u, v) \in E\} = \bigcap_{n=1}^\infty \bigcup_{\omega \in \Omega_n(s_0)} I_\omega(u)$. Because the strips at each level are compact, nested, and pairwise disjoint (Lemma 4.1), there is a unique Borel probability measure $\mu_u$ supported on $K(u)$ satisfying
$$
\mu_u\bigl(I_{(s_0, s_1, \dots, s_n)}(u)\bigr) \;=\; \prod_{r=1}^n p_{s_{r-1} \leftarrow s_r} \;\le\; \frac{v_{s_n}}{v_{s_0}} \prod_{r=1}^n \lambda_{s_r \to s_{r-1}}^s \;\le\; C_v \prod_{r=1}^n \lambda_{s_r \to s_{r-1}}^s,
\tag{12}
$$
where $C_v := (\max_i v_i) / (\min_i v_i) < \infty$.

Let $U \subset \mathbb{R}$ be any set with $0 < r := \operatorname{diam}(U) < \eta_0$. Let $\mathcal{Q}_r$ be the set of minimal finite backward admissible paths $\omega = (s_0, s_1, \dots, s_n)$ ($n \ge 1$) such that
$$
\eta_0 \prod_{r'=1}^n \lambda_{s_{r'} \to s_{r'-1}} \;\le\; r.
$$
Since $\lambda_{\max} := \max_{j \to i} \lambda_{j \to i} < 1$, every infinite backward admissible path has a unique prefix in $\mathcal{Q}_r$, so $\{I_\omega(u) : \omega \in \mathcal{Q}_r\}$ is a finite partition of $K(u)$. Take any two distinct paths $\omega, \omega' \in \mathcal{Q}_r$, and let $\tau = (s_0, \dots, s_k)$ ($k \ge 0$) be their longest common prefix, so $\omega$ continues with $a \in \mathrm{In}(s_k)$ and $\omega'$ continues with $b \in \mathrm{In}(s_k)$, $a \neq b$. Because $\tau$ is a strict prefix of $\omega \in \mathcal{Q}_r$ (and $r < \eta_0$ when $k = 0$), we have $\eta_0 \prod_{r'=1}^k \lambda_{s_{r'} \to s_{r'-1}} > r$. By Lemma 4.1(3),
$$
\operatorname{dist}\bigl(I_\omega(u), I_{\omega'}(u)\bigr) \;\ge\; \operatorname{dist}\bigl(I_{\tau a}(u), I_{\tau b}(u)\bigr) \;\ge\; \eta_0 \prod_{r'=1}^k \lambda_{s_{r'} \to s_{r'-1}} \;>\; r \;=\; \operatorname{diam}(U).
$$
Therefore $U$ intersects **at most one** cylinder $I_\omega(u)$ with $\omega \in \mathcal{Q}_r$. By (12),
$$
\mu_u(U) \;\le\; \mu_u\bigl(I_\omega(u)\bigr) \;\le\; C_v \left(\prod_{r'=1}^n \lambda_{s_{r'} \to s_{r'-1}}\right)^s \;\le\; C_v\, \eta_0^{-s}\, r^s.
\tag{13}
$$

**Step 3 (3D flow-box product measure and Mass Distribution Principle).** Because $\Phi(D_{s_0}) \subset \Sigma$ is compact and the Lorenz vector field satisfies $f_z < 0$ everywhere on $\Phi(D_{s_0})$ (strictly transverse to $\Sigma = \{z = 27\}$), there exists $\tau_0 > 0$ such that the local flow-box map
$$
\Psi : D_{s_0} \times [-\tau_0, \tau_0] \to \mathbb{R}^3, \qquad \Psi(u, v, t) := \varphi_t(\Phi(u, v)),
$$
is a $C^1$ diffeomorphism onto its image, hence bi-Lipschitz on the compact domain $D_{s_0} \times [-\tau_0, \tau_0]$. Since $\Phi(E) \subset \Lambda$ and $\Lambda$ is $\varphi_t$-invariant, we have $\Psi(E \times [-\tau_0, \tau_0]) \subset \Lambda$.

Define the Borel probability measure $\nu$ supported on $E \times [-\tau_0, \tau_0] \subset \mathbb{R}^3$ by
$$
\nu(A) := \frac{1}{2\tau_0 |J_{s_0}|} \int_{-\tau_0}^{\tau_0} \int_{J_{s_0}} \mu_u\bigl(\{v : (u, v, t) \in A\}\bigr)\, du\, dt.
$$
(Measurability of $u \mapsto \mu_u(B_u)$ for Borel sets $B$ follows from the continuity of the strip boundaries $h^\pm_\omega(u)$ in $u$.) For any set $W \subset \mathbb{R}^3$ with $0 < r := \operatorname{diam}(W) < \eta_0$, the projections of $W$ onto the $t$-axis and $u$-axis each have diameter at most $r$, and every vertical slice $W_{u, t} := \{v : (u, v, t) \in W\}$ has diameter at most $r$. By (13),
$$
\nu(W) \;\le\; \frac{1}{2\tau_0 |J_{s_0}|} \cdot r \cdot r \cdot C_v \eta_0^{-s} r^s \;=\; \frac{C_v \eta_0^{-s}}{2\tau_0 |J_{s_0}|}\, r^{2 + s}.
$$
Hence for any countable cover $\{W_m\}$ of $E \times [-\tau_0, \tau_0]$ by sets of diameter $< \eta_0$,
$$
1 = \nu\bigl(E \times [-\tau_0, \tau_0]\bigr) \le \sum_m \nu(W_m) \le \frac{C_v \eta_0^{-s}}{2\tau_0 |J_{s_0}|} \sum_m \operatorname{diam}(W_m)^{2 + s},
$$
which proves $\mathcal{H}^{2 + s}(E \times [-\tau_0, \tau_0]) \ge 2\tau_0 |J_{s_0}| C_v^{-1} \eta_0^s > 0$ and thus $\dim_H(E \times [-\tau_0, \tau_0]) \ge 2 + s$. Since $\Psi$ is bi-Lipschitz and $\Psi(E \times [-\tau_0, \tau_0]) \subset \Lambda$,
$$
\dim_H(\Lambda) \;\ge\; \dim_H\bigl(\Psi(E \times [-\tau_0, \tau_0])\bigr) \;=\; \dim_H(E \times [-\tau_0, \tau_0]) \;\ge\; 2 + s. \qquad \square
$$

---

## 6. Computer-Assisted Verification Details

The standalone C++17 verifier `verify_lorenz.cpp` (invoked by `verify.py`) executes seven sequential rigorous checks using IEEE-754 outward-rounded interval arithmetic (`fesetround(FE_UPWARD)` set and verified in every OpenMP thread, compiled with `-frounding-math -fno-fast-math -fno-associative-math`, plus inline assembly barriers and self-certifying `sqrt`, Taylor-series `exp`, and `log`):

| Check | Description | Verified Result |
| :--- | :--- | :--- |
| **[Check 0]** | Directed-rounding IEEE-754 interval arithmetic self-test (`+`, `-`, `*`, `/`, `sqrt(1201)`, `exp`, `log`, `pow`, `LN2`). | **PASS** |
| **[Check 1]** | Exact 400 dyadic rectangles of $N_I^+$ from Immler AFP `Result_File_Coarse.thy` (`ni_boxes.h`): seamless $X_0$-tiling (`x1[i]+1 == x0[i+1]-1`) and $5 X_1 - 2 X_0 > 0$ everywhere ($\min = 3.984375$), proving $N_I^+ \cap N_I^- = \emptyset$. | **PASS** |
| **[Check 2]** | Unstable-wedge inward-flow verification on $W_\varepsilon$ ($\varepsilon = 2^{-13}$) + rigorous Lohner integration of exit face $F_\varepsilon$ to $\Sigma$: $q^+ \in [-4.343430, -4.340102] \times [-0.884047, -0.878588] \times \{27\} \subset \operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$. | **PASS** |
| **[Check 3]** | All 260 elementary dyadic cells of width $1/64$ on $[-1.625, 2.625] \setminus (0.6875, 0.875)$ with half-width $\delta = 1/2048$ map under $\Phi$ strictly into $\operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$ (checked on width-$1/512$ slices). | **PASS** |
| **[Check 4]** | Adaptive order-16 Taylor + CAPD doubleton Lohner + MVT certification of all 260 elementary cells ($11{,}368$ sub-boxes) and all grid endpoints: strict first-return phase verification on $\Sigma = [-6, 6]^2 \times \{27\}$, vertical trapping $G_2 \subset (-\delta, \delta)$, unstable cone invariance ($\alpha = 5/32$), constant $\operatorname{sign}(A)$, and exact Liouville-based upper bounds on $(|A| + \alpha |B|)/\det DG$. | **PASS** (25.04 s) |
| **[Check 5]** | Overlapping 1-step Markov graph with vertex width $W = 12$ cells ($3/16 = 0.1875$): pruned to $225$ active vertices and $419$ certified edges (at most 1 from left of $\Gamma$ and 1 from right of $\Gamma$ per vertex). Exact integer Perron vector $v \in \mathbb{Z}_{>0}^{225}$ rigorously satisfies $\sum_{j \in \mathrm{In}(i)} \lambda_{j \to i}^{113/2000} v_j \ge v_i$ for every active vertex $i$ ($\min_i \text{LHS}_i / v_i = 1.000275 > 1$). | **PASS** ($L = \frac{4113}{2000} = 2.0565$) |
| **[Check 6]** | Interval enclosure of Leonov's exact Lyapunov dimension formula: $\dim_L(\Lambda) = 3 - \frac{82}{3(11 + \sqrt{1201})} \in [2.40131277, 2.40131277] \le \frac{60033}{25000} = 2.40132$. | **PASS** ($U = \frac{60033}{25000} = 2.40132$) |

### Technical Notes on Rigor
- **Exact dyadic grid and rational parameters:** Every grid endpoint ($k/64$), strip half-width ($\delta = 1/2048$), cone slope ($\alpha = 5/32$), and ODE time step ($h = 1/64$, $h_{\text{cross}} = 1/128$) is an exact dyadic rational represented with zero error in IEEE-754 `double`. All non-dyadic parameters ($\beta = 8/3$, $\sqrt{1201}$, $\psi$ coefficients, $s = 113/2000$) are constructed strictly inside interval arithmetic from exact integers.
- **Strict first-return verification:** During integration in `poincare_uv_1step_raw`, a four-phase state machine verifies rigorously that trajectories leave $\Sigma$ strictly downward ($f_z < 0$), cross $z = 27$ upward strictly outside Tucker's $\Sigma = [-6, 6]^2 \times \{27\}$ ($|X_0| > 6$ or $|X_1| > 6$), stay strictly above $z = 27$ prior to descent, and cross $\Sigma$ downward monotonically ($f_z < 0$) strictly inside $(-6, 6)^2 \times \{27\}$.
- **Dependency on Tucker (2002) and Immler (2018):** Our proof takes as established the existence of Tucker's singular-hyperbolic attractor $\Lambda$ (which defines the object of PC-90406) and Immler's Isabelle/HOL verification (`Lorenz_C0`, `Lorenz_C1`) of Tucker's trapping region $N_I$ (under Tucker's local normal-form theorem `NF` at the origin) together with Tucker's expansion criterion (`expansion_main`), which supplies the contracting stable foliation $\mathcal{W}^s$ and l.e.o. quotient dynamics needed for Proposition 3.2. Every geometric, variational, and dimension-theoretic step on our Markov subsystem is certified independently from scratch by `verify_lorenz.cpp`.

---

## 7. Sources

1. W. Tucker, *A Rigorous ODE Solver and Smale's 14th Problem*, Foundations of Computational Mathematics **2** (2002), 53–117. DOI: `https://doi.org/10.1007/s002080010018`.
2. F. Immler, *A Verified ODE Solver and the Lorenz Attractor*, Journal of Automated Reasoning **61** (2018), 73–111. DOI: `https://doi.org/10.1007/s10817-017-9448-y`. Companion Archive of Formal Proofs entries (inspected directly for exact trapping region `Result_File_Coarse.thy` and theorem `lorenz_bounds`): `https://www.isa-afp.org/browser_info/current/AFP/Lorenz_Approximation/Result_File_Coarse.html`, `https://www.isa-afp.org/browser_info/current/AFP/Lorenz_Approximation/Lorenz_Approximation.html`, `https://www.isa-afp.org/browser_info/current/AFP/Lorenz_C0/Lorenz_C0.html`, `https://www.isa-afp.org/browser_info/current/AFP/Lorenz_C1/Lorenz_C1.html`.
3. G. A. Leonov, N. V. Kuznetsov, N. A. Korzhemanova, D. V. Kusakin, *Lyapunov dimension formula for the global attractor of the Lorenz system*, Commun. Nonlinear Sci. Numer. Simul. **41** (2016), 84–103, `https://arxiv.org/abs/1508.07498`.
4. V. Araújo, I. Melbourne, *Exponential decay of correlations for nonuniformly hyperbolic flows with a $C^{1+\alpha}$ stable foliation, including the classical Lorenz attractor*, Ann. Henri Poincaré **17** (2016), 2975–3004, `https://arxiv.org/abs/1504.04316`.
5. C. G. Moreira, M. J. Pacifico, S. Romaña, *Hausdorff Dimension, Lagrange and Markov Dynamical Spectra for Geometric Lorenz Attractors*, Bull. Amer. Math. Soc. **57** (2020), 269–292, `https://arxiv.org/abs/1611.01174`.
6. E. Rego, P. Varandas, *Hausdorff Dimension and Flexibility for Attractors of Non-Uniformly Hyperbolic Flows*, `https://arxiv.org/abs/2610.13160` (2026).
7. A. Śpiewak, *On the convergence of the False Nearest Neighbours algorithm*, `https://arxiv.org/abs/2611.18087` (2026).
