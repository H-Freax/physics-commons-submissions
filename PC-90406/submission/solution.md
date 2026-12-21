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
2. **Airtight inclusion in Tucker's attractor $\Lambda$ (§3):** Using Fabian Immler's Isabelle/HOL formalization (`Lorenz_Approximation`, `Lorenz_C0`, `Lorenz_C1`; *J. Autom. Reason.* 61 (2018), 73–111) of Tucker's trapping region $N_I = N_I^+ \cup N_I^- \subset \Sigma$ (400 dyadic rectangles plus their $S$-symmetric images, encoded verbatim in `ni_boxes.h`), together with our own interval-arithmetic verification of $\tau(p) > 0.5$, $\det DR(p) \le 0.005209$, Tucker's Proposition 5.1 expansion/covering bounds on $N_I$, and $q^+ \in W^u(0)^+ \cap \operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$, we apply Tucker (2002, §2.4 and Proposition 5.1) explicitly to establish the contracting stable foliation $\mathcal{W}^s$, the core quotient domain $I_{\mathrm{core}}$ (including singular and boundary leaves), and its locally eventually onto (l.e.o.) property, proving that every backward-invariant subset of $N_I \setminus \Gamma$ lies inside Tucker's local attractor $\Lambda$.
3. **One-step overlapping Markov strip system (§4):** Rather than composing high iterates $R^m$ (which amplifies interval wrapping) or bounding $C^2$ holonomy distortion, we construct a **1-step** overlapping Markov graph on $225$ active rectangles $D_i = J_i \times [-\delta, \delta] \subset \operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$ strictly bounded away from the singular curve $\Gamma = W^s(0) \cap \Sigma$ (gap $> 0.088$). Every target rectangle $D_i$ has at most two incoming edges — at most one from the left of $\Gamma$ and at most one from the right of $\Gamma$ — whose source rectangles are strictly disjoint. Because the symmetry-reduced return map $\tilde{R}$ is injective on $N_I^+ \setminus \Gamma$, incoming horizontal strips inside every $D_i$ are strictly disjoint.
4. **Elementary zero-$C^2$ vertical thickness, gap, and Borel Mass Distribution Principle (§5):** Using only $C^1$ unstable-cone invariance ($|\eta'| \le \alpha |\xi'|$ with $\alpha = 5/32$), Liouville's exact determinant identity $\det DG(u, v) = \frac{f_z(\Phi(u,v))}{f_z(\Phi(G(u,v)))} e^{-\frac{41}{3} \tau(\Phi(u,v))}$ (which eliminates catastrophic cancellation in the $\sim 10^{-5}$ determinant), the Fundamental Theorem of Calculus, and a finite positive Perron–Frobenius vector certificate $(A(s) v)_i \ge v_i$, we push the Markov path measure forward via the jointly Borel lower-endpoint limit $a_\infty(u, \omega) = \lim_{n \to \infty} h^-_{(\omega_0, \dots, \omega_n)}(u)$ (handling possibly non-singleton nested cylinder limits cleanly), apply Tonelli's theorem and the Mass Distribution Principle over Borel closures to prove $\dim_H(E \times [-\tau_0, \tau_0]) \ge 2 + s$, and lift to $\dim_H(\Lambda) \ge 2 + s$ via a local 3D flow box — requiring **no $C^2$ bounds and no black-box thermodynamic formalism or geometric measure theory theorems**.
5. **Validated interval-arithmetic verification (§6):** All ODE, variational, area-contraction, Proposition 5.1, topological covering, inclusion, and Perron–Frobenius inequalities are verified in `verify_lorenz.cpp` (compiled cleanly under `-Wall -Wextra -Werror` and checked by `verify.py`) using race-free OpenMP and outward-rounded IEEE-754 interval arithmetic (`FE_UPWARD`, `-frounding-math -fno-fast-math -fno-associative-math`), order-16 Taylor series with Moore rough enclosures, CAPD doubleton Lohner propagation, and Mean Value Theorem refinement. Total wall-clock verification time is $\approx 29\text{ s}$ on 16 cores.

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

In this section we justify rigorously, for Immler's exact coarsened trapping region $N_I = N_I^+ \cup N_I^-$, the existence of the contracting stable foliation $\mathcal{W}^s$, the core quotient domain $I_{\mathrm{core}}$ (explicitly handling singular leaves, boundary leaves, and the staircase boundary of $N_I$), and the locally eventually onto (l.e.o.) property via Tucker (2002, §2.4 and Proposition 5.1), and deduce that every backward-invariant subset of $N_I \setminus \Gamma$ lies inside Tucker's local attractor $\Lambda$.

### 3.1 Primary Inputs and Independently Certified Bounds on $N_I$

We rely on two published results regarding the classical Lorenz system (1):
- **Tucker (2002, Main Theorem & §3/Proposition 3.1)** (*Found. Comput. Math.* **2** (2002), 53–117): the classical Lorenz equations support a robust singular-hyperbolic strange attractor $\Lambda = \bigcap_{t \ge 0} \varphi_t(U_T)$, where $U_T \subset \mathbb{R}^3$ is a compact forward-invariant trapping region ($\varphi_t(U_T) \subset \operatorname{int}(U_T)$ for all $t > 0$) containing the origin $0 \in \Lambda \subset \operatorname{int}(U_T)$. Furthermore, inside the cube $L = [-0.1, 0.1]^3$ around $0$, the local normal-form estimates (`NF`, Tucker 2002, Proposition 3.1; Immler 2018, Assumption 14) control the exit positions and tangent cones of trajectories passing near $0$.
- **Immler (2018, Theorems 1, 2, 15, 16)** (*J. Autom. Reason.* **61** (2018), 73–111; Isabelle/HOL Archive of Formal Proofs entries `Lorenz_Approximation`, `Lorenz_C0`, `Lorenz_C1`, theorem `lorenz_bounds` under `NF`): on the explicit compact union $N_I = N_I^+ \cup N_I^- \subset \Sigma$ of the 400 dyadic rectangles $N(\mathrm{res}_k)$ ($k = 0, \dots, 399$) from `Result_File_Coarse.thy` (stored verbatim with all 13 fields per rectangle in `ni_boxes.h`) and their $S$-images:
  1. **Return & forward invariance (Theorem 1 & Theorem 15):** Every $x \in N_I \setminus \Gamma$ returns to $\Sigma$ with $R(x) \in N_I$; specifically, if $x \in N(\mathrm{res}) \setminus \Gamma$, then $R(x) \in N(\mathrm{ret})$ for some $\mathrm{ret} \in \mathrm{return\text{-}of}(\mathrm{res})$ (defined by Immler's overlap predicate `get_results`).
  2. **Differentiability, cone invariance, and expansion (Theorem 2 & Theorem 15):** Every $x \in N_I \setminus \Gamma$ has a $C^1$ return map $R$ near $x$ whose derivative $DR|_x$ satisfies, for every $v \in \mathfrak{C}(x) := \bigcup_{\mathrm{res} \in \mathrm{results\text{-}at}(x)} \mathfrak{C}(\mathrm{res})$,
     $$
     DR|_x \cdot v \in \mathfrak{C}(R(x)), \qquad \|DR|_x \cdot v\| \ge \mathcal{E}(x)\|v\|, \qquad \|DR|_x \cdot v\| \ge \mathcal{E}^{-1}(R(x))\|v\|,
     $$
     with strictly positive horizontal image component ($u_x > 0$ in `check-cone-bounds`, Theorem 15).

Because Immler (2018, §8.1) left both the meta-theorem linking `expansion_main` to the l.e.o. property and the derivation of the stable foliation outside Isabelle/HOL, we **independently verify** all auxiliary geometric, area-contraction, and combinatorial Proposition 5.1 bounds on $N_I$ directly in outward-rounded interval arithmetic in `[Check 1]` and `[Check 1b]` of `verify_lorenz.cpp`:
- **(B1) Geometry and uniform cone separation:** The 400 rectangles of $N_I^+$ tile $X_0 \in [-1130/256, 1270/256] = [-4.4140625, 4.9609375]$ seamlessly (`x1[k]+1 == x0[k+1]-1`), with adjacent vertical overlap $\ge 2/256$ everywhere and $5 X_1 - 2 X_0 > 0$ (so $N_I^+ \cap N_I^- = \emptyset$). Every cone $\mathfrak{C}(x)$ on $N_I$ has boundary angles strictly inside $[-1.51^\circ, 53.70^\circ]$ (strictly bounded away from the vertical $90^\circ$), $\min_{x \in N_I \setminus \Gamma} \mathcal{E}(x) \ge 0.30272206 > 0$, and box `221` ($X_0 \in [196/256, 202/256]$) is the unique rectangle of $N_I^+$ with `invoke-nf = true` (containing $\Gamma^+ := \Gamma \cap N_I^+$).
- **(B2) Uniform return-time and Liouville area-contraction bounds:** Across all 400 rectangles of $N_I^+$ (and hence on $N_I$ by $S$-symmetry, since $f_z \circ S = f_z$), $f_z(p) \in [-77, -15] < 0$. Adaptive Lohner integration of all 400 rectangles over $t \in [0, 0.5]$ certifies that every trajectory starting in $N_I^+$ leaves $\Sigma$ strictly downward ($f_z < 0$) and does not return to $\Sigma = [-6, 6]^2 \times \{27\}$ during $(0, 0.5]$; hence $\tau(p) > 0.5$ on all of $N_I \setminus \Gamma$. By Lemma 2.2,
  $$
  0 \;<\; \det DR(p) \;=\; \frac{f_z(p)}{f_z(R(p))} \exp\!\left(-\frac{41}{3}\tau(p)\right) \;\le\; 0.005209 \qquad \forall p \in N_I \setminus \Gamma.
  \tag{4a}
  $$
- **(B3) Tucker's Proposition 5.1 combinatorial expansion & covering bounds on `Result_File_Coarse`:** Let $F_0^+ := \bigcup_{k=167}^{272} N(\mathrm{res}_k) \subset N_I^+$ (matching Immler's $-128 \le \mathrm{gridx}_0 \le \mathrm{gridx}_1 \le 512$, i.e. $X_0 \in [-0.5, 1.984375]$), $F_0^- := S(F_0^+)$, and $F_0 := F_0^+ \cup F_0^-$. Under Immler's exact `get_results` transition graph on the symmetrized 800-box list, `[Check 1b]` certifies in directed-rounding interval arithmetic:
  1. $N_I \setminus F_0$ is acyclic under `return-of`, and every orbit outside $F_0$ enters $F_0$ in at most $36$ iterates;
  2. $\min_{x \in F_0 \setminus \Gamma} \mathcal{E}(x) \ge 1.1689 > 1$;
  3. every excursion starting in $F_0 \setminus \Gamma$, exiting to $N_I \setminus F_0$, and first returning to $F_0$ (after $2 \le m \le 37$ iterates) expands every vector $v \in \mathfrak{C}(x)$ by at least
     $$
     \|DR^m(x) v\| \;\ge\; 2.9899\, \|v\| \;>\; 2\|v\|,
     $$
     and every box in $F_0^+$ whose return image intersects the boundary box `167` has 1-step expansion $\mathcal{E}(x) > 2.59$ (so its 2-step image into `boxes 244..248` expands by $> 2.59 \times 1.1689 > 3.02 > 2.9899$);
  4. boxes `0..219` map strictly into $N_I^-$, boxes `222..399` map strictly into $N_I^+$, all boxes `273..399` shift strictly leftward (`max_target < i`), and the exact boundary-box images satisfy:
     - `box 3` $\to -[395..397]$, `box 167` $\to -[244..248]$, `box 248` $\to +[200..205]$, `box 205` $\to -[171..178]$,
     - `box 272` $\to +[243..247]$, `box 247` $\to +[198..203]$, `box 203` $\to -[176..183]$,
     - `box 395` $\to +[392..394]$, `box 392` $\to +[389..391]$, `box 389` $\to +[386..388]$
     (where $+$ denotes $N_I^+$ and $-$ denotes $S(N_I^+) = N_I^-$).

### 3.2 First Hit of the Unstable Manifold of the Origin

**Lemma 3.1 ($q^+ \in W^u(0)^+ \cap \operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$).** *The positive branch $W^u(0)^+$ of the 1D unstable manifold of the origin intersects $\Sigma$ at a point $q^+ \in \Lambda \cap \operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$ lying strictly inside box `3` of $N_I^+$.*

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
X_0 \in [-4.343431,\, -4.340102], \qquad X_1 \in [-0.884048,\, -0.878588],
$$
which lies strictly inside box `3` ($[-1112/256, -1106/256] \times [-238/256, -204/256] = [-4.34375, -4.3203125] \times [-0.9296875, -0.796875]$) of $\operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$. Hence $q^+ \in W^u(0)^+ \cap \Sigma \subset \Lambda \cap \operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$. $\square$

### 3.3 Contracting Stable Foliation $\mathcal{W}^s$ and Core Quotient Domain $I_{\mathrm{core}}$ on $N_I$

We now apply Tucker (2002, §2.4) to the certified bounds (B1)–(B3) on $N_I$:

1. **Dominated splitting and contracting stable foliation $\mathcal{W}^s$:** By (B1) and (B2), every $p \in N_I \setminus \Gamma$ satisfies $\det DR(p) \le 0.005209$ and $\|DR(p) v\| \ge \mathcal{E}(p)\|v\| \ge 0.3027\|v\|$ for all $v \in \mathfrak{C}(p)$, yielding the one-step dominated ratio
   $$
   \frac{\det DR(p)}{\mathcal{E}(p)^2} \;\le\; \frac{0.005209}{(0.3027)^2} \;<\; 0.057 \;\ll\; 1.
   $$
   At every $p \in N_I \setminus \bigcup_{k \ge 0} R^{-k}(\Gamma)$, the backward-pulled-back complementary cones $\mathfrak{C}^s_k(p) := DR^k(p)^{-1}(\overline{T_{R^k(p)}\Sigma \setminus \mathfrak{C}(R^k(p))})$ are nested closed sectors whose angular width contracts exponentially (at rate $< 0.057$ per iterate) to a unique 1D subspace $E^s(p) \subset T_p\Sigma$ strictly transverse to $\mathfrak{C}(p)$. On the singular curve $\Gamma \cap N_I = \Gamma^+ \cup \Gamma^-$ (the transverse intersection of the smooth 2D local stable manifold $W^s(0)$ with $\Sigma$), we set $E^s(p) := T_p \Gamma$, and on each smooth preimage $R^{-k}(\Gamma) \cap N_I$ we set $E^s(p) := DR^k(p)^{-1}(T_{R^k(p)}\Gamma) \subset \mathfrak{C}^s_k(p)$. By Tucker's normal-form estimates `NF` near $0$ (under which $\det DR(p) \to 0$ and $\|DR(p) v\| \to \infty$ as $p \to \Gamma$, aligning the contracting direction with $T_p\Gamma$) and the invariant-section / fiber-contraction theorem (Tucker 2002, §2.4; Robinson 1999, Theorem 5.18; see also Araújo–Melbourne 2016 for $C^{1+\alpha}$ regularity), $E^s$ extends to a continuous $DR$-invariant contracting line field on $N_I$ strictly transverse to $\mathfrak{C}$, integrating uniquely to a $DR$-invariant, uniformly contracting $C^1$ stable foliation $\mathcal{W}^s$ on $N_I$:
   - $\Gamma^+$ and $\Gamma^-$ are single leaves of $\mathcal{W}^s$;
   - $R(\mathcal{W}^s(p)) \subset \mathcal{W}^s(R(p))$ for every $p \in N_I \setminus \Gamma$;
   - there exist constants $C_s \ge 1$ and $\lambda_s \in (0, 1)$ such that whenever $y, z$ lie on the same stable leaf segment $\ell \subset N_I$ with $R^j(\ell) \cap \Gamma = \emptyset$ for $0 \le j < k$,
     $$
     \operatorname{dist}\bigl(R^k(y), R^k(z)\bigr) \;\le\; C_s \lambda_s^k \operatorname{dist}(y, z).
     \tag{4b}
     $$
2. **Quotient domain $I_{\mathrm{core}}$ (singular leaves, boundary leaves, and staircase boundary):** Because $DR|_x$ maps $\mathfrak{C}(x)$ into $\mathfrak{C}(R(x))$ with strictly positive horizontal component ($u_x > 0$ in Immler Theorem 15), $R$ preserves the transverse $X_0$-ordering of stable leaves on each of the four connected components of $N_I \setminus \Gamma$, with one-sided limits at the singular leaves:
   $$
   \lim_{x \to (\Gamma^+)^+} R(x) = q^+, \qquad \lim_{x \to (\Gamma^+)^-} R(x) = q^- := S(q^+), \qquad \lim_{x \to (\Gamma^-)^+} R(x) = q^+, \qquad \lim_{x \to (\Gamma^-)^-} R(x) = q^-.
   $$
   Define the four **boundary leaves**
   $$
   \ell_L^+ := \mathcal{W}^s(q^+), \qquad \ell_R^+ := \mathcal{W}^s\bigl(S(R(q^+))\bigr), \qquad \ell_L^- := S(\ell_R^+) = \mathcal{W}^s(R(q^+)), \qquad \ell_R^- := S(\ell_L^+) = \mathcal{W}^s(q^-).
   $$
   By Lemma 3.1 and (B3)(4), $q^+$ lies strictly inside box `3`, $R(q^+) \in N_I^-$ lies in boxes `-[395..397]`, and $S(R(q^+)) \in N_I^+$ lies in boxes `+[395..397]`. The outer padding rectangles of $N_I$ outside $[\ell_L^\pm, \ell_R^\pm]$ (such as boxes `0..2` to the left of $\ell_L^+$ and box `399` to the right of $\ell_R^+$) are transient in at most two iterates:
   - By strict monotonicity on each component of $N_I \setminus \Gamma$ and the one-sided limits at $\Gamma^\pm$, every $p \in N_I \setminus \Gamma$ maps strictly to the right of $\ell_L^+$ (if $R(p) \in N_I^+$) or strictly to the left of $\ell_R^-$ (if $R(p) \in N_I^-$).
   - At the second iterate, no point of $R(N_I \setminus \Gamma)$ lies on or outside $\ell_L^+, \ell_R^-$; hence on the flipping branches, $R(N_I \setminus \Gamma) \cap (\ell_L^+, \Gamma^+)$ maps strictly to the right of $\ell_L^- = \mathcal{W}^s(R(q^+))$ and symmetrically $R(N_I \setminus \Gamma) \cap (\Gamma^-, \ell_R^-)$ maps strictly to the left of $\ell_R^+ = \mathcal{W}^s(R(q^-))$, while on the non-flipping branches boxes `273..399` shift strictly leftward (`max_target < i` in (B3)(4)). Thus **every point of $R^2(N_I \setminus \Gamma)$ lies strictly between $\ell_L^+$ and $\ell_R^+$ (in $N_I^+$) or strictly between $\ell_L^-$ and $\ell_R^-$ (in $N_I^-$)**.

   As in Tucker (2002, §2.4), because $R(N_I \setminus \Gamma)$ is strongly contracted along $\mathcal{W}^s$ into a thin sheet inside $\operatorname{int}_\Sigma(N_I)$ (Immler 2018, Fig. 10), passing to the smooth-bounded foliation-adapted core domain $N_{I,\mathrm{core}} = N_{I,\mathrm{core}}^+ \sqcup N_{I,\mathrm{core}}^- \subset N_I$ — bounded laterally by the boundary leaves $\ell_L^\pm, \ell_R^\pm$ and above/below by smooth curves tangent to $\mathfrak{C}$ enclosing $\overline{R^2(N_I \setminus \Gamma)}$ — removes the staircase corners of $\partial N_I$: every stable leaf meets $N_{I,\mathrm{core}}^\pm$ in a single connected $C^1$ arc running from bottom to top, transverse to every curve in $\mathfrak{C}$. Collapsing these leaves gives the quotient projection $\pi : N_{I,\mathrm{core}} \to I_{\mathrm{core}}$, where $I_{\mathrm{core}}$ is homeomorphic to the disjoint union of two compact closed intervals
   $$
   I_{\mathrm{core}} = I_{\mathrm{core}}^+ \sqcup I_{\mathrm{core}}^- = [c_L^+, c_R^+] \sqcup [c_L^-, c_R^-], \qquad c_L^\pm = \pi(\ell_L^\pm),\; c_R^\pm = \pi(\ell_R^\pm),
   $$
   with interior singular points $c_0^\pm := \pi(\Gamma^\pm) \in (c_L^\pm, c_R^\pm)$ and induced forward-invariant quotient map $\bar{R} : I_{\mathrm{core}} \setminus \{c_0^+, c_0^-\} \to I_{\mathrm{core}}$ strictly increasing on each of its four branches, with
   $$
   \pi\bigl(R^2(N_I \setminus \Gamma)\bigr) \;\subset\; \operatorname{int}(I_{\mathrm{core}}) \;=\; (c_L^+, c_R^+) \sqcup (c_L^-, c_R^-).
   \tag{4c}
   $$

### 3.4 Locally Eventually Onto Property on $I_{\mathrm{core}}$ via Tucker's Proposition 5.1

**Lemma 3.2 (l.e.o. on $\operatorname{int}(I_{\mathrm{core}})$).** *For every nontrivial $C^1$ arc $\gamma_0 \subset N_{I,\mathrm{core}}^+$ tangent to the cone field $\mathfrak{C}$, there exists an integer $n \ge 1$ such that $\pi(R^n(\gamma_0)) \supset \operatorname{int}(I_{\mathrm{core}})$, i.e., $R^n(\gamma_0)$ intersects the stable leaf $\mathcal{W}^s(y)$ for every $y \in R^2(N_I \setminus \Gamma)$.*

*Proof.* We work first with Euclidean arc length $\ell(\gamma)$ along the symmetry-reduced map $\tilde{R} : N_{I,\mathrm{core}}^+ \setminus \Gamma^+ \to N_{I,\mathrm{core}}^+$. Because $DS|_\Sigma = -I$ is an isometry preserving $\mathfrak{C}$ and $R \circ S = S \circ R$, every unbroken $C^1$ arc $\gamma \subset N_{I,\mathrm{core}}^+ \setminus \Gamma^+$ tangent to $\mathfrak{C}$ maps under $\tilde{R}$ to a $C^1$ arc tangent to $\mathfrak{C}$ satisfying $\|D\tilde{R}(x) v\| = \|DR(x) v\|$ for all $v \in \mathfrak{C}(x)$. Moreover, because every cone angle lies in $[-1.51^\circ, 53.70^\circ]$ and $X_0 \in [-4.42, 4.97]$ on $N_I^+$, every connected $C^1$ arc $\gamma \subset N_I^+$ tangent to $\mathfrak{C}$ is a graph over $X_0$ of slope $\le \tan(54^\circ) < 1.38$ and therefore has uniformly bounded Euclidean arc length $\ell(\gamma) \le L_{\max} := 9.5 / \cos(54^\circ) < 17$.

Define inductively a sequence of unbroken $C^1$ arcs $\gamma_k \subset N_{I,\mathrm{core}}^+$ tangent to $\mathfrak{C}$ by cutting **only** at $\Gamma^+$:
- if $\gamma_k \cap \Gamma^+ = \emptyset$, set $\gamma_{k+1} := \tilde{R}(\gamma_k)$;
- if $\gamma_k \cap \Gamma^+ \neq \emptyset$, let $\tilde{\gamma}_k$ be the longer of the two open sub-arcs of $\gamma_k \setminus \Gamma^+$ (so $\ell(\tilde{\gamma}_k) \ge \frac{1}{2}\ell(\gamma_k)$) and set $\gamma_{k+1} := \tilde{R}(\tilde{\gamma}_k)$.

Let $b_L^+ \in I_{\mathrm{core}}^+$ be a stable leaf passing through the center of box `167` (strictly contained in box `167` inside the thin core domain $N_{I,\mathrm{core}}^+$) and $b_R^+ \in I_{\mathrm{core}}^+$ a stable leaf passing through the center of box `272` (strictly contained in box `272` inside $N_{I,\mathrm{core}}^+$), and define the leaf-saturated central strip $\widetilde{F}_0^+ := \pi^{-1}([b_L^+, b_R^+]) \subset F_0^+$. Notice that $c_L^+ < b_L^+ < c_0^+ < b_R^+ < c_R^+$, and every point of $N_{I,\mathrm{core}}^+ \setminus \widetilde{F}_0^+$ lies in $(N_I^+ \setminus F_0^+) \cup \text{box } 167 \cup \text{box } 272$.

**Claim 1 (Some $\gamma_k$ spans a fundamental interval).** *There exists $k \ge 0$ such that $\pi(\gamma_k)$ contains one of the three intervals $(c_L^+, b_L^+]$, $[b_L^+, c_0^+)$, or $(c_0^+, b_R^+]$.*

*Proof of Claim 1.* Suppose for contradiction that no $\pi(\gamma_k)$ contains any of these three intervals. First, there must be infinitely many cutting times $0 \le n_1 < n_2 < \dots$ where $\gamma_{n_r} \cap \Gamma^+ \neq \emptyset$: otherwise, for some $N_0$, $\gamma_{N_0 + j} = \tilde{R}^j(\gamma_{N_0})$ undergoes no cuts for all $j \ge 0$. Along any forward orbit $x_j = \tilde{R}^j(x)$ ($x \in \gamma_{N_0}$), by (B3)(1)–(3) the orbit enters $F_0^+$ within at most $36$ steps, and thereafter decomposes into 1-step stays inside $F_0^+$ (expansion $\ge 1.1689$) and full excursions $F_0^+ \to (N_I^+ \setminus F_0^+)^+ \to F_0^+$ of length $\le 37$ (expansion $\ge 2.9899$). Hence $\|D\tilde{R}^j(x) v\| \ge c_0 \mu^j \|v\|$ with $\mu := \min(1.1689,\, 2.9899^{1/37}) > 1$ uniformly for $x \in \gamma_{N_0}$, giving $\ell(\gamma_{N_0 + j}) \ge c_0 \mu^j \ell(\gamma_{N_0}) \to \infty$, contradicting $\ell(\gamma_n) \le L_{\max}$.

Now consider any two consecutive cutting times $n_r < n_{r+1}$. Because $\gamma_{n_r}$ intersects $\Gamma^+$ (leaf $c_0^+$), the kept half $\tilde{\gamma}_{n_r}$ has one endpoint on $\Gamma^+$ and therefore satisfies $\pi(\tilde{\gamma}_{n_r}) \subset [b_L^+, b_R^+]$, i.e. $\tilde{\gamma}_{n_r} \subset \widetilde{F}_0^+ \subset F_0^+$ (otherwise $\pi(\tilde{\gamma}_{n_r})$ would contain $[b_L^+, c_0^+)$ or $(c_0^+, b_R^+]$). Similarly, $\gamma_{n_r + 1} = \tilde{R}(\tilde{\gamma}_{n_r})$ has one endpoint at $q^+$ ($\pi(q^+) = c_L^+$) and therefore satisfies $\pi(\gamma_{n_r + 1}) \subset (c_L^+, b_L^+)$ (otherwise $\pi(\gamma_{n_r + 1}) \supset (c_L^+, b_L^+]$). Finally, $\gamma_{n_{r+1}}$ intersects $\Gamma^+$ and hence satisfies $\pi(\gamma_{n_{r+1}}) \subset [b_L^+, b_R^+]$, i.e. $\gamma_{n_{r+1}} \subset \widetilde{F}_0^+ \subset F_0^+$. Since there are no cuts between $n_r + 1$ and $n_{r+1}$, we have $\gamma_{n_{r+1}} = \tilde{R}^{m_r}(\tilde{\gamma}_{n_r})$ with $m_r := n_{r+1} - n_r \ge 2$. For every point $x \in \tilde{\gamma}_{n_r}$, either:
- $\tilde{R}(x) \in N_I^+ \setminus F_0^+$, in which case letting $r(x) \in \{2, \dots, m_r\}$ be its first return time to $F_0^+$ gives $\|D\tilde{R}^{r(x)}(x) v\| \ge 2.9899\|v\|$ by (B3)(3); or
- $\tilde{R}(x)$ lies in the left half of box `167` ($\pi(\tilde{R}(x)) < b_L^+$), in which case by (B3)(3) and (B3)(4) we have $\|D\tilde{R}(x) v\| > 2.59\|v\|$ and $\tilde{R}^2(x) \in \text{boxes } 244..248 \subset \widetilde{F}_0^+$ with $\|D\tilde{R}^2(x) v\| > 2.59 \times 1.1689\|v\| > 3.02\|v\| > 2.9899\|v\|$ (so $r(x) := 2 \le m_r$).

In both cases, on the remaining time interval $\{r(x), \dots, m_r\}$ (whose endpoints both lie in $F_0^+$), decomposing at every visit to $F_0^+$ splits the orbit into 1-step stays in $F_0^+$ (expansion $\ge 1.1689 > 1$) and full excursions out of and back into $F_0^+$ (expansion $\ge 2.9899 > 1$). By the chain rule and cone invariance, $\|D\tilde{R}^{m_r}(x) v\| \ge 2.9899\|v\|$ for every $x \in \tilde{\gamma}_{n_r}$. Integrating over $\tilde{\gamma}_{n_r}$ yields
$$
\ell(\gamma_{n_{r+1}}) \;=\; \int_{\tilde{\gamma}_{n_r}} \|D\tilde{R}^{m_r}(x)\, \tilde{\gamma}_{n_r}'(t)\|\, dt \;\ge\; 2.9899\, \ell(\tilde{\gamma}_{n_r}) \;\ge\; \frac{2.9899}{2}\, \ell(\gamma_{n_r}) \;>\; 1.49\, \ell(\gamma_{n_r}).
$$
Iterating over $r \ge 1$ gives $\ell(\gamma_{n_r}) > 1.49^{r-1} \ell(\gamma_{n_1}) \to \infty$, contradicting $\ell(\gamma_n) \le L_{\max}$. This proves Claim 1.

**Claim 2 (Exact 4-step covering chain for the unreduced map $R$).** Since each $\gamma_k$ is either an unbroken sub-arc of $R^k(\gamma_0)$ (in $N_{I,\mathrm{core}}^+$) or the $S$-image of an unbroken sub-arc of $R^k(\gamma_0)$ (in $N_{I,\mathrm{core}}^-$), Claim 1 yields an integer $k_0 \ge 0$ and a sub-arc $\beta \subset R^{k_0}(\gamma_0)$ whose quotient projection $\pi(\beta)$ (up to applying $S$ to all labels below, by exact $S$-symmetry of $R$) contains one of $(c_L^+, b_L^+]$, $[b_L^+, c_0^+)$, or $(c_0^+, b_R^+]$ in $I_{\mathrm{core}}^+$.
- If $\pi(\beta) \supset (c_0^+, b_R^+]$, then by (B3)(4) (`box 272 -> +[243..247]`) and monotonicity on $(c_0^+, c_R^+]$, $\bar{R}(\pi(\beta)) \supset (c_L^+, \pi(\text{box } 243^+)] \supset (c_L^+, b_L^+]$ (since $243 > 167$).
- If $\pi(\beta) \supset [b_L^+, c_0^+)$, then by (B3)(4) (`box 167 -> -[244..248]`) and monotonicity on $[c_L^+, c_0^+)$, $\bar{R}(\pi(\beta)) \supset [\pi(\text{box } 248^-), c_R^-) \supset [b_L^-, c_R^-)$ (the $S$-symmetric copy of $(c_L^+, b_L^+]$ in $I_{\mathrm{core}}^-$; indeed `box 167^-` lies between `box 248^-` and `box 3^-` = $c_R^-$).

Thus in all cases (passing to $k_1 \in \{k_0, k_0 + 1\}$ and using $S$-symmetry if in $I_{\mathrm{core}}^-$), $\bar{R}^{k_1}(\pi(\gamma_0))$ contains $(c_L^+, b_L^+]$. Now apply $\bar{R}$ four times using the strictly increasing branches and verified box-image bounds (B3)(4):
1. **Iterate 1:** On $(c_L^+, b_L^+] \subset [c_L^+, c_0^+)$, $\bar{R}(c_L^+) = c_L^-$ (`box 3 -> -[395..397]`) and $\bar{R}(b_L^+) \ge \pi(\text{box } 248^-)$ (`box 167 -> -[244..248]`), so $\bar{R}((c_L^+, b_L^+]) \supset (c_L^-, \pi(\text{box } 248^-)] \subset [c_L^-, c_0^-)$.
2. **Iterate 2:** On $(c_L^-, \pi(\text{box } 248^-)]$, $\bar{R}(c_L^-) \le \pi(\text{box } 392^-)$ (`box 395 -> +[392..394]`, hence `box 395^- -> -[392..394]`) and $\bar{R}(\pi(\text{box } 248^-)) \ge \pi(\text{box } 205^-)$ (`box 248^- -> -[200..205]`), where `box 205^-` lies strictly to the right of $c_0^-$ (`box 221^-`). Thus $\bar{R}^2((c_L^+, b_L^+]) \supset [\pi(\text{box } 392^-), \pi(\text{box } 205^-)]$, straddling $c_0^-$.
3. **Iterate 3:** Splitting at $c_0^-$, the left part $[\pi(\text{box } 392^-), c_0^-)$ maps onto $[\bar{R}(\pi(\text{box } 392^-)), c_R^-) \supset [\pi(\text{box } 389^-), c_R^-) \subset I_{\mathrm{core}}^-$ (`box 392^- -> -[389..391]`), while the right part $(c_0^-, \pi(\text{box } 205^-)]$ flips to $I_{\mathrm{core}}^+$ and maps onto $(c_L^+, \bar{R}(\pi(\text{box } 205^-))] \supset (c_L^+, \pi(\text{box } 171^+)] \supset (c_L^+, b_L^+]$ (`box 205^- -> +[171..178]`, with $171 > 167$).
4. **Iterate 4:** Applying $\bar{R}$ to both pieces from Iterate 3:
   - $(c_L^+, b_L^+]$ maps onto $(c_L^-, \pi(\text{box } 248^-)] \subset I_{\mathrm{core}}^-$;
   - the left part $[\pi(\text{box } 389^-), c_0^-)$ of $[\pi(\text{box } 389^-), c_R^-)$ maps onto $[\pi(\text{box } 386^-), c_R^-) \subset I_{\mathrm{core}}^-$ (`box 389^- -> -[386..388]`), which overlaps $(c_L^-, \pi(\text{box } 248^-)]$ (since $386 > 248$, so $\pi(\text{box } 386^-) < \pi(\text{box } 248^-)$ on $I_{\mathrm{core}}^-$), covering the entire open interval $(c_L^-, c_R^-) = \operatorname{int}(I_{\mathrm{core}}^-)$;
   - the right part $(c_0^-, c_R^-)$ of $[\pi(\text{box } 389^-), c_R^-)$ maps onto $(\bar{R}((c_0^-)^+), \bar{R}(c_R^-)) = (c_L^+, c_R^+) = \operatorname{int}(I_{\mathrm{core}}^+)$.

Setting $n := k_1 + 4$ gives $\bar{R}^n(\pi(\gamma_0)) \supset \operatorname{int}(I_{\mathrm{core}}^+) \sqcup \operatorname{int}(I_{\mathrm{core}}^-) = \operatorname{int}(I_{\mathrm{core}})$. By (4c), $R^n(\gamma_0)$ intersects $\mathcal{W}^s(y)$ for every $y \in R^2(N_I \setminus \Gamma)$. $\square$

### 3.5 Inclusion of Backward-Invariant Subsets in Tucker's Attractor $\Lambda$

**Proposition 3.2 (Inclusion of Backward-Invariant Subsets of $N_I \setminus \Gamma$ in $\Lambda$).** *Let $x \in N_I \setminus \Gamma$ be any point admitting an infinite backward sequence $(y_k)_{k \ge 0} \subset N_I \setminus \Gamma$ such that $y_0 = x$ and $R(y_k) = y_{k-1}$ for all $k \ge 1$. Then $x \in \Lambda$.*

*Proof.* By Lemma 3.1, $q^+ \in W^u(0)^+ \cap \Sigma \subset \Lambda \cap \operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$. Because $\Lambda = \bigcap_{t \ge 0} \varphi_t(U_T)$ lies strictly in the interior $\operatorname{int}(U_T)$ of Tucker's compact forward-invariant trapping region $U_T$, the set
$$
V_0 := \operatorname{int}(U_T) \cap \operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)
$$
is an open neighborhood of $q^+$ in $\Sigma$. Since $q^+ \in \ell_L^+$ is a point on the left boundary leaf of $N_{I,\mathrm{core}}^+$, the intersection $V_0 \cap \operatorname{int}_\Sigma(N_{I,\mathrm{core}}^+)$ is a nonempty open subset of $\Sigma$ and therefore contains a short straight line segment $\gamma_0 \subset V_0 \cap \operatorname{int}_\Sigma(N_{I,\mathrm{core}}^+)$ tangent to the cone field $\mathfrak{C}$.

By Lemma 3.2, there exists $n \ge 1$ such that $R^n(\gamma_0)$ intersects $\mathcal{W}^s(y)$ for every $y \in R^2(N_I \setminus \Gamma)$. For every $k \ge 0$, we have $y_k = R^2(y_{k+2}) \in R^2(N_I \setminus \Gamma)$, so we may pick a point $z_k \in R^n(\gamma_0) \cap \mathcal{W}^s(y_k)$. Observe that:
1. Because $\gamma_0 \subset U_T$ and $U_T$ is forward-invariant under $\varphi_t$, we have $z_k \in R^n(\gamma_0) \subset U_T$. Moreover, since $y_k, R(y_k), \dots, R^{k-1}(y_k) \notin \Gamma$ and $\Gamma^+, \Gamma^-$ are single stable leaves, none of the leaf segments $R^j(\mathcal{W}^s(y_k))$ ($0 \le j < k$) intersects $\Gamma$. Thus $R^k(z_k) = \varphi_{T_k(z_k)}(z_k) \in \varphi_{T_k(z_k)}(U_T)$, where by (B2) every return time satisfies $\tau > 0.5$, giving
   $$
   T_k(z_k) \;=\; \sum_{j=0}^{k-1} \tau\bigl(R^j(z_k)\bigr) \;>\; \frac{k}{2}.
   $$
2. By uniform contraction (4b) along $\mathcal{W}^s$,
   $$
   \operatorname{dist}\bigl(R^k(z_k),\, x\bigr) \;=\; \operatorname{dist}\bigl(R^k(z_k),\, R^k(y_k)\bigr) \;\le\; C_s \lambda_s^k \operatorname{diam}(N_I) \;\longrightarrow\; 0 \qquad (k \to \infty).
   $$

Now fix any $T > 0$. For every integer $k \ge 2T$, we have $T_k(z_k) > T$ and hence $R^k(z_k) \in \varphi_{T_k(z_k)}(U_T) \subset \varphi_T(U_T)$ by forward invariance of $U_T$. Because $U_T$ is compact and $\varphi_T$ is continuous, $\varphi_T(U_T)$ is closed; taking $k \to \infty$ gives $x = \lim_{k \to \infty} R^k(z_k) \in \varphi_T(U_T)$. Since $T > 0$ was arbitrary, $x \in \bigcap_{T > 0} \varphi_T(U_T) = \Lambda$. $\square$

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

**Step 2 (Jointly Borel lower-endpoint selection and 1D vertical slice measure $\mu_u$).** Because Lemma 4.1 only lower-bounds the separation between sibling intervals $I_{\tau a}(u), I_{\tau b}(u)$ (without asserting that nested cylinder diameters shrink to zero), an infinite nested intersection $\bigcap_{n=1}^\infty I_{(\omega_0, \dots, \omega_n)}(u)$ may in principle be a non-degenerate closed interval. We therefore construct the slice measures explicitly via a jointly Borel selection from the symbolic path space.

Let
$$
\Omega_\infty(s_0) := \bigl\{\omega = (\omega_0, \omega_1, \dots) \in \{1, \dots, P\}^{\mathbb{N}_0} : \omega_0 = s_0 \text{ and } \omega_r \in \mathrm{In}(\omega_{r-1}) \text{ for all } r \ge 1\bigr\},
$$
equipped with the compact metrizable product topology. For each finite backward admissible path $\eta = (s_0, s_1, \dots, s_n) \in \Omega_n(s_0)$, denote the corresponding clopen cylinder by $[\eta] := \{\omega \in \Omega_\infty(s_0) : (\omega_0, \dots, \omega_n) = \eta\}$. For each $i \in \{1, \dots, P\}$ and $j \in \mathrm{In}(i)$, define the transition probability
$$
p_{i \leftarrow j} := \frac{\lambda_{j \to i}^s\, v_j}{\sum_{j' \in \mathrm{In}(i)} \lambda_{j' \to i}^s\, v_{j'}} \;\le\; \frac{\lambda_{j \to i}^s\, v_j}{v_i},
$$
where the inequality follows from (11). Clearly $p_{i \leftarrow j} > 0$ and $\sum_{j \in \mathrm{In}(i)} p_{i \leftarrow j} = 1$. By the Kolmogorov extension theorem (equivalently, Carathéodory extension from the algebra of finite unions of clopen cylinders on the compact space $\Omega_\infty(s_0)$), there exists a unique Borel probability measure $\mathbb{P}$ on $\Omega_\infty(s_0)$ satisfying
$$
\mathbb{P}\bigl([s_0, s_1, \dots, s_n]\bigr) \;=\; \prod_{r=1}^n p_{s_{r-1} \leftarrow s_r} \;\le\; \frac{v_{s_n}}{v_{s_0}} \prod_{r=1}^n \lambda_{s_r \to s_{r-1}}^s \;\le\; C_v \prod_{r=1}^n \lambda_{s_r \to s_{r-1}}^s,
\tag{12}
$$
where $C_v := (\max_i v_i) / (\min_i v_i) < \infty$.

For each $n \ge 1$, define $a_n : J_{s_0} \times \Omega_\infty(s_0) \to [-\delta, \delta]$ to be the lower endpoint of the level-$n$ cylinder interval:
$$
a_n(u, \omega) := h^-_{(\omega_0, \dots, \omega_n)}(u).
$$
Because $h^-_\eta : J_{s_0} \to [-\delta, \delta]$ is $C^1$ (hence continuous) for every $\eta \in \Omega_n(s_0)$ (Lemma 4.1(1)) and $\omega \mapsto (\omega_0, \dots, \omega_n)$ is locally constant on the finite clopen partition $\{[\eta] : \eta \in \Omega_n(s_0)\}$ of $\Omega_\infty(s_0)$, each map $a_n$ is jointly continuous on $J_{s_0} \times \Omega_\infty(s_0)$. By nestedness $H_{(\omega_0, \dots, \omega_{n+1})} \subset H_{(\omega_0, \dots, \omega_n)}$ (from (7)), for every $(u, \omega) \in J_{s_0} \times \Omega_\infty(s_0)$ we have
$$
-\delta \;\le\; a_1(u, \omega) \;\le\; a_2(u, \omega) \;\le\; \dots \;\le\; h^+_{(\omega_0, \dots, \omega_n)}(u) \;\le\; \delta.
$$
Hence the monotone pointwise limit
$$
a_\infty(u, \omega) := \lim_{n \to \infty} a_n(u, \omega) \;=\; \sup_{n \ge 1} a_n(u, \omega)
$$
exists everywhere on $J_{s_0} \times \Omega_\infty(s_0)$. As a pointwise limit of jointly continuous functions on the metrizable product $J_{s_0} \times \Omega_\infty(s_0)$, $a_\infty$ is **jointly Borel measurable**. Moreover, because each interval $I_{(\omega_0, \dots, \omega_n)}(u) = [h^-_{(\omega_0, \dots, \omega_n)}(u), h^+_{(\omega_0, \dots, \omega_n)}(u)]$ is closed and contains $a_m(u, \omega)$ for all $m \ge n$, we have
$$
a_\infty(u, \omega) \;\in\; \bigcap_{n=1}^\infty I_{(\omega_0, \dots, \omega_n)}(u) \;\subset\; K(u) := \{v \in [-\delta, \delta] : (u, v) \in E\}.
$$

For each fixed $u \in J_{s_0}$, define the slice measure $\mu_u$ on $\mathbb{R}$ as the Borel pushforward of $\mathbb{P}$ under $\omega \mapsto a_\infty(u, \omega)$:
$$
\mu_u(B) := \mathbb{P}\bigl(\{\omega \in \Omega_\infty(s_0) : a_\infty(u, \omega) \in B\}\bigr) \qquad \text{for every Borel set } B \subset \mathbb{R}.
$$
Then $\mu_u$ is a Borel probability measure supported on the compact set $K(u)$ ($\mu_u(K(u)) = 1$). Furthermore, for any finite path $\eta \in \Omega_n(s_0)$:
- if $\omega \in [\eta]$, then $a_\infty(u, \omega) \in I_\eta(u)$;
- if $\omega \notin [\eta]$, then $\eta' := (\omega_0, \dots, \omega_n) \neq \eta$ satisfies $\operatorname{dist}(I_\eta(u), I_{\eta'}(u)) > 0$ by Lemma 4.1(2)–(3), so $a_\infty(u, \omega) \in I_{\eta'}(u)$ cannot belong to $I_\eta(u)$.

Hence $\{\omega \in \Omega_\infty(s_0) : a_\infty(u, \omega) \in I_\eta(u)\} = [\eta]$ exactly, giving the cylinder mass identity and bound
$$
\mu_u\bigl(I_\eta(u)\bigr) \;=\; \mathbb{P}([\eta]) \;\le\; C_v \prod_{r=1}^n \lambda_{s_r \to s_{r-1}}^s.
\tag{12a}
$$

Now let $B \subset \mathbb{R}$ be any Borel set with $0 < r := \operatorname{diam}(B) < \eta_0$. Let $\mathcal{Q}_r$ be the set of minimal finite backward admissible paths $\eta = (s_0, s_1, \dots, s_n)$ ($n \ge 1$) such that
$$
\eta_0 \prod_{r'=1}^n \lambda_{s_{r'} \to s_{r'-1}} \;\le\; r.
$$
Since $\lambda_{\max} := \max_{j \to i} \lambda_{j \to i} < 1$, every $\omega \in \Omega_\infty(s_0)$ has a unique prefix in $\mathcal{Q}_r$, so $\{I_\eta(u) : \eta \in \mathcal{Q}_r\}$ is a finite cover of $K(u)$ by pairwise disjoint closed intervals. Take any two distinct paths $\eta, \eta' \in \mathcal{Q}_r$, and let $\tau = (s_0, \dots, s_k)$ ($k \ge 0$) be their longest common prefix, so $\eta$ continues with $a \in \mathrm{In}(s_k)$ and $\eta'$ continues with $b \in \mathrm{In}(s_k)$, $a \neq b$. Because $\tau$ is a strict prefix of $\eta \in \mathcal{Q}_r$ (and $r < \eta_0$ when $k = 0$), we have $\eta_0 \prod_{r'=1}^k \lambda_{s_{r'} \to s_{r'-1}} > r$. By Lemma 4.1(3),
$$
\operatorname{dist}\bigl(I_\eta(u), I_{\eta'}(u)\bigr) \;\ge\; \operatorname{dist}\bigl(I_{\tau a}(u), I_{\tau b}(u)\bigr) \;\ge\; \eta_0 \prod_{r'=1}^k \lambda_{s_{r'} \to s_{r'-1}} \;>\; r \;=\; \operatorname{diam}(B).
$$
Therefore $B$ intersects **at most one** cylinder $I_\eta(u)$ with $\eta \in \mathcal{Q}_r$. Since $\mu_u(\mathbb{R} \setminus K(u)) = 0$, (12a) gives
$$
\mu_u(B) \;=\; \mu_u\bigl(B \cap K(u)\bigr) \;\le\; \mu_u\bigl(I_\eta(u)\bigr) \;\le\; C_v \left(\prod_{r'=1}^n \lambda_{s_{r'} \to s_{r'-1}}\right)^s \;\le\; C_v\, \eta_0^{-s}\, r^s.
\tag{13}
$$
If instead $\operatorname{diam}(B) = 0$ (so $B$ is empty or a singleton $\{v_0\}$), applying (13) to open intervals $(v_0 - \varepsilon, v_0 + \varepsilon)$ with $0 < 2\varepsilon < \eta_0$ and letting $\varepsilon \to 0^+$ shows $\mu_u(B) = 0$. Thus (13) holds for every Borel set $B \subset \mathbb{R}$ with $\operatorname{diam}(B) < \eta_0$.

**Step 3 (3D flow-box product measure and Mass Distribution Principle).** Because $\Phi(D_{s_0}) \subset \Sigma$ is compact and the Lorenz vector field satisfies $f_z < 0$ everywhere on $\Phi(D_{s_0})$ (strictly transverse to $\Sigma = \{z = 27\}$), there exists $\tau_0 > 0$ such that the local flow-box map
$$
\Psi : D_{s_0} \times [-\tau_0, \tau_0] \to \mathbb{R}^3, \qquad \Psi(u, v, t) := \varphi_t(\Phi(u, v)),
$$
is a $C^1$ diffeomorphism onto its image, hence bi-Lipschitz on the compact domain $D_{s_0} \times [-\tau_0, \tau_0]$. Since $\Phi(E) \subset \Lambda$ and $\Lambda$ is $\varphi_t$-invariant, we have $\Psi(E \times [-\tau_0, \tau_0]) \subset \Lambda$.

Define the jointly Borel measurable map
$$
\Theta : J_{s_0} \times \Omega_\infty(s_0) \times [-\tau_0, \tau_0] \to E \times [-\tau_0, \tau_0] \subset \mathbb{R}^3, \qquad \Theta(u, \omega, t) := \bigl(u,\, a_\infty(u, \omega),\, t\bigr),
$$
and let $\nu := \Theta_*\!\left(\frac{du}{|J_{s_0}|} \otimes \mathbb{P} \otimes \frac{dt}{2\tau_0}\right)$ be the pushforward Borel probability measure on $\mathbb{R}^3$, which satisfies $\nu(E \times [-\tau_0, \tau_0]) = 1$. By Tonelli's theorem for the nonnegative Borel function $\mathbf{1}_A \circ \Theta$, for every Borel set $A \subset \mathbb{R}^3$ the slice map $(u, t) \mapsto \mu_u(A_{u,t})$ (where $A_{u,t} := \{v \in \mathbb{R} : (u, v, t) \in A\}$ is Borel) is Borel measurable and
$$
\nu(A) \;=\; \frac{1}{2\tau_0 |J_{s_0}|} \int_{-\tau_0}^{\tau_0} \int_{J_{s_0}} \mu_u(A_{u,t})\, du\, dt.
\tag{14}
$$

Now let $\{W_m\}$ be any countable cover of $E \times [-\tau_0, \tau_0]$ by arbitrary subsets $W_m \subset \mathbb{R}^3$ with $\operatorname{diam}(W_m) < \eta_0$. For each $m$, the closure $\overline{W_m}$ is closed (hence Borel) with identical diameter $r_m := \operatorname{diam}(\overline{W_m}) = \operatorname{diam}(W_m) < \eta_0$. The projections of $\overline{W_m}$ onto the $t$-axis and $u$-axis each lie in a closed interval of length $r_m$, and every vertical slice $(\overline{W_m})_{u,t}$ is closed (hence Borel) with diameter at most $r_m$. Applying (13) and (14) to the Borel set $\overline{W_m}$ yields
$$
\nu(\overline{W_m}) \;\le\; \frac{1}{2\tau_0 |J_{s_0}|} \cdot r_m \cdot r_m \cdot C_v \eta_0^{-s} r_m^s \;=\; \frac{C_v \eta_0^{-s}}{2\tau_0 |J_{s_0}|}\, r_m^{2 + s}.
$$
Since $E \times [-\tau_0, \tau_0] \subset \bigcup_m W_m \subset \bigcup_m \overline{W_m}$, countable subadditivity of the Borel probability measure $\nu$ gives
$$
1 \;=\; \nu\bigl(E \times [-\tau_0, \tau_0]\bigr) \;\le\; \sum_m \nu(\overline{W_m}) \;\le\; \frac{C_v \eta_0^{-s}}{2\tau_0 |J_{s_0}|} \sum_m \operatorname{diam}(W_m)^{2 + s}.
$$
Taking the infimum over all countable $\eta_0$-covers $\{W_m\}$ gives $\mathcal{H}^{2 + s}_{\eta_0}(E \times [-\tau_0, \tau_0]) \ge 2\tau_0 |J_{s_0}| C_v^{-1} \eta_0^s > 0$, hence $\mathcal{H}^{2 + s}(E \times [-\tau_0, \tau_0]) > 0$ and $\dim_H(E \times [-\tau_0, \tau_0]) \ge 2 + s$. Since $\Psi$ is bi-Lipschitz and $\Psi(E \times [-\tau_0, \tau_0]) \subset \Lambda$,
$$
\dim_H(\Lambda) \;\ge\; \dim_H\bigl(\Psi(E \times [-\tau_0, \tau_0])\bigr) \;=\; \dim_H(E \times [-\tau_0, \tau_0]) \;\ge\; 2 + s. \qquad \square
$$

---

## 6. Computer-Assisted Verification Details

The standalone C++17 verifier `verify_lorenz.cpp` (invoked by `verify.py`) executes eight sequential rigorous checks using race-free OpenMP (no `std::vector<bool>`, only thread-independent array elements and `std::atomic` counters; compiles cleanly under `-Wall -Wextra -Werror`) and IEEE-754 outward-rounded interval arithmetic (`fesetround(FE_UPWARD)` set and verified in every OpenMP thread, compiled with `-frounding-math -fno-fast-math -fno-associative-math`, plus inline assembly barriers and self-certifying `sqrt`, Taylor-series `exp`, and `log`):

| Check | Description | Verified Result |
| :--- | :--- | :--- |
| **[Check 0]** | Directed-rounding IEEE-754 interval arithmetic self-test (`+`, `-`, `*`, `/`, `sqrt(1201)`, `exp`, `log`, `pow`, `LN2`). | **PASS** |
| **[Check 1]** | Exact 400 dyadic rectangles of $N_I^+$ from Immler AFP `Result_File_Coarse.thy` (`ni_boxes.h`): seamless $X_0$-tiling (`x1[i]+1 == x0[i+1]-1`), adjacent vertical overlap $\ge 2/256$, and $5 X_1 - 2 X_0 > 0$ everywhere ($\min = 3.984375$), proving $N_I^+ \cap N_I^- = \emptyset$. | **PASS** |
| **[Check 1b]** | Full $N_I$ area-contraction and Tucker Proposition 5.1 check: $f_z \in [-77, -15]$ and Lohner-verified $\tau(p) > 0.5$ across all 400 boxes of $N_I^+$ ($\det DR(p) \le 0.005209$), cone angles $\subset [-1.51^\circ, 53.70^\circ]$, acyclic $N_I \setminus F_0$ (max depth $36$), $\min_{F_0} \mathcal{E} \ge 1.1689$, full excursion expansion $\ge 2.9899 > 2$, and exact 4-step l.e.o. covering-chain box transitions. | **PASS** |
| **[Check 2]** | Unstable-wedge inward-flow verification on $W_\varepsilon$ ($\varepsilon = 2^{-13}$) + rigorous Lohner integration of exit face $F_\varepsilon$ to $\Sigma$: $q^+ \in [-4.343431, -4.340102] \times [-0.884048, -0.878588] \times \{27\} \subset \operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$ (box `3`). | **PASS** |
| **[Check 3]** | All 260 elementary dyadic cells of width $1/64$ on $[-1.625, 2.625] \setminus (0.6875, 0.875)$ with half-width $\delta = 1/2048$ map under $\Phi$ strictly into $\operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$ (checked on width-$1/512$ slices). | **PASS** |
| **[Check 4]** | Adaptive order-16 Taylor + CAPD doubleton Lohner + MVT certification of all 260 elementary cells ($11{,}368$ sub-boxes) and all grid endpoints: strict first-return phase verification on $\Sigma = [-6, 6]^2 \times \{27\}$, vertical trapping $G_2 \subset (-\delta, \delta)$, unstable cone invariance ($\alpha = 5/32$), constant $\operatorname{sign}(A)$, and exact Liouville-based upper bounds on $(|A| + \alpha |B|)/\det DG$. | **PASS** |
| **[Check 5]** | Overlapping 1-step Markov graph with vertex width $W = 12$ cells ($3/16 = 0.1875$): pruned to $225$ active vertices and $419$ certified edges (at most 1 from left of $\Gamma$ and 1 from right of $\Gamma$ per vertex). Exact integer Perron vector $v \in \mathbb{Z}_{>0}^{225}$ rigorously satisfies $\sum_{j \in \mathrm{In}(i)} \lambda_{j \to i}^{113/2000} v_j \ge v_i$ for every active vertex $i$ ($\min_i \text{LHS}_i / v_i \ge 1.000274 > 1$). | **PASS** ($L = \frac{4113}{2000} = 2.0565$) |
| **[Check 6]** | Interval enclosure of Leonov's exact Lyapunov dimension formula: $\dim_L(\Lambda) = 3 - \frac{82}{3(11 + \sqrt{1201})} \in [2.40131276, 2.40131277] \le \frac{60033}{25000} = 2.40132$. | **PASS** ($U = \frac{60033}{25000} = 2.40132$) |

### Technical Notes on Rigor
- **Exact dyadic grid and rational parameters:** Every grid endpoint ($k/64$), strip half-width ($\delta = 1/2048$), cone slope ($\alpha = 5/32$), and ODE time step ($h = 1/64$, $h_{\text{cross}} = 1/128$) is an exact dyadic rational represented with zero error in IEEE-754 `double`. All non-dyadic parameters ($\beta = 8/3$, $\sqrt{1201}$, $\psi$ coefficients, $s = 113/2000$, and `Result_File_Coarse` decimal bounds stored as exact $10^{10}$-scaled integers $< 2^{53}$) are constructed strictly inside interval arithmetic from exact integers.
- **Strict first-return verification:** During integration in `poincare_uv_1step_raw`, a four-phase state machine verifies rigorously that trajectories leave $\Sigma$ strictly downward ($f_z < 0$), cross $z = 27$ upward strictly outside Tucker's $\Sigma = [-6, 6]^2 \times \{27\}$ ($|X_0| > 6$ or $|X_1| > 6$), stay strictly above $z = 27$ prior to descent, and cross $\Sigma$ downward monotonically ($f_z < 0$) strictly inside $(-6, 6)^2 \times \{27\}$.
- **Thread safety and determinism:** All OpenMP parallel loops write only to disjoint per-index struct elements (`certs[i]`, `edge_out[i]`) and `std::atomic` accumulators (`fail_count`, `total_subboxes`, `tau_fail`), with zero `std::vector<bool>` containers anywhere in the program; `fesetround(FE_UPWARD)` is set and asserted at entry to every OpenMP parallel region. Independent runs across different thread counts (`OMP_NUM_THREADS=2` and `OMP_NUM_THREADS=16`) produce identical verification counts and certified bounds.
- **Dependency on Tucker (2002) and Immler (2018):** Our proof takes as established the existence of Tucker's singular-hyperbolic attractor $\Lambda = \bigcap_{t \ge 0} \varphi_t(U_T)$ (which defines the object of PC-90406), Tucker's local normal-form estimates `NF` near the origin (Tucker 2002, §3 & Proposition 3.1; Immler 2018, Assumption 14), and Immler's Isabelle/HOL verification (Immler 2018, Theorems 1, 2, 15, 16; `Lorenz_C0`, `Lorenz_C1`) of the return, cone, and expansion bounds on $N_I$ (`Result_File_Coarse.thy`, imported verbatim into `ni_boxes.h`). All auxiliary area-contraction ($\tau > 0.5$, $\det DR \le 0.005209$), Tucker Proposition 5.1 expansion/covering bounds, $q^+ \in W^u(0)^+ \cap \operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$, and every geometric, ODE, variational, and dimension-theoretic step on our 225-vertex Markov subsystem are verified independently from scratch by `verify_lorenz.cpp`.

---

## 7. Sources

1. W. Tucker, *A Rigorous ODE Solver and Smale's 14th Problem*, Foundations of Computational Mathematics **2** (2002), 53–117. DOI: `https://doi.org/10.1007/s002080010018`.
2. F. Immler, *A Verified ODE Solver and the Lorenz Attractor*, Journal of Automated Reasoning **61** (2018), 73–111. DOI: `https://doi.org/10.1007/s10817-017-9448-y`. Companion Archive of Formal Proofs entries (inspected directly for exact trapping region `Result_File_Coarse.thy`, `Result_Elements.thy`, and theorem `lorenz_bounds`): `https://www.isa-afp.org/browser_info/current/AFP/Lorenz_Approximation/Result_File_Coarse.html`, `https://www.isa-afp.org/browser_info/current/AFP/Lorenz_Approximation/Result_Elements.html`, `https://www.isa-afp.org/browser_info/current/AFP/Lorenz_Approximation/Lorenz_Approximation.html`, `https://www.isa-afp.org/browser_info/current/AFP/Lorenz_C0/Lorenz_C0.html`, `https://www.isa-afp.org/browser_info/current/AFP/Lorenz_C1/Lorenz_C1.html`.
3. C. Robinson, *Dynamical Systems: Stability, Symbolic Dynamics, and Chaos*, 2nd ed., CRC Press, Boca Raton (1999). DOI: `https://doi.org/10.1007/978-1-4613-0003-8`.
4. G. A. Leonov, N. V. Kuznetsov, N. A. Korzhemanova, D. V. Kusakin, *Lyapunov dimension formula for the global attractor of the Lorenz system*, Commun. Nonlinear Sci. Numer. Simul. **41** (2016), 84–103, `https://arxiv.org/abs/1508.07498`.
5. V. Araújo, I. Melbourne, *Exponential decay of correlations for nonuniformly hyperbolic flows with a $C^{1+\alpha}$ stable foliation, including the classical Lorenz attractor*, Ann. Henri Poincaré **17** (2016), 2975–3004, `https://arxiv.org/abs/1504.04316`.
6. C. G. Moreira, M. J. Pacifico, S. Romaña, *Hausdorff Dimension, Lagrange and Markov Dynamical Spectra for Geometric Lorenz Attractors*, Bull. Amer. Math. Soc. **57** (2020), 269–292, `https://arxiv.org/abs/1611.01174`.
7. E. Rego, P. Varandas, *Hausdorff Dimension and Flexibility for Attractors of Non-Uniformly Hyperbolic Flows*, `https://arxiv.org/abs/2610.13160` (2026).
8. A. Śpiewak, *On the convergence of the False Nearest Neighbours algorithm*, `https://arxiv.org/abs/2611.18087` (2026).
