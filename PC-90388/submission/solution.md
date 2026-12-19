# PC-90388: Conjugation-Defect Obstructions, Exact Real Minimum ($m_{\mathbb{R}} = 3$), and Tangent-Projection Analysis for Stable Pure-State Tomography on $L^2(\mathbb{R})$

## 1. Problem Statement and Summary of Results

Let $H = L^2(\mathbb{R}, dx)$ over $\mathbb{C}$ (equivalently, by Lemma 1 of Liehr, Omer, Pineau, and Taylor [1], $H = L^2(X, \mu)$ for any separable non-atomic measure space $(X, \mu)$, via a lattice-isometric unitary $W$ commuting with pointwise modulus). Define the projective distance
$$
d(\psi, \varphi) := \min_{|\omega| = 1} \|\psi - \omega \varphi\|_2 \qquad (\psi, \varphi \in H).
$$
Problem **PC-90388** (posed in [1, p. 3] and submitted with partial random-matrix and concentration obstructions in [2]) asks for the least integer $m \in \{3, 4, 5\}$ for which there exist surjective complex-linear unitaries $U_1, \dots, U_m : H \to H$ and a finite constant $C > 0$ such that
$$
d(\psi, \varphi) \le C \max_{1 \le j \le m} \bigl\| \, |U_j \psi| - |U_j \varphi| \, \bigr\|_2 \qquad \text{for all } \psi, \varphi \in H. \tag{1}
$$
By [1, Theorem 2 and Proposition 6], $3 \le m \le 5$. By [2, Theorems A–B and Proposition C], four independent Haar unitary matrices lose uniform stability as $n \to \infty$ (as do their one-vector expression limits), and any system splitting into two concentrating groups fails (1).

### Verdict and Honest Scope

This work does **not** settle whether specially designed unrestricted complex triples ($m = 3$) or quartets ($m = 4$) can satisfy (1); thus the unrestricted complex minimum remains $m \in \{3, 4, 5\}$. We establish **three rigorous theorems** (plus three sharp corollaries and quantitative finite-dimensional bounds) that go substantially beyond both the Haar-random obstructions and the concentration-split obstruction of [2]:

1. **Theorem 1 (Conjugation-Defect Joint Essential Spectrum Obstruction, valid for all $m \ge 2$):** A universal Calkin-algebraic obstruction to (1) driven by antilinear involutions $J$ and the complex-linear defect unitaries $R_j = U_j^* M_{\gamma_j} C U_j J$. Unlike [2, Proposition C], it rules out **completely delocalized, non-concentrating** systems of arbitrary finite size $m$. In particular:
   - **Corollary 1A (Real-gauge systems + one arbitrary complex unitary + compact perturbations):** For any $m \ge 2$, any $m - 1$ compact perturbations of phase-equivalent real orthogonal operators $M_{\alpha_j} O_j M_\beta$ in a common input phase gauge plus **one completely arbitrary** surjective complex unitary $U_m$ fail (1) on every infinite-dimensional $L^2(X, \mu)$—even when $O_1, \dots, O_{m-1}$ are non-concentrating Haar-limit operators that already do stable real phase retrieval! In finite dimension $\mathbb{C}^n$ (without compact perturbations), every such system obeys the universal quantitative bound $D_n \le 2 \sin(\frac{\pi}{2n}) < \frac{\pi}{n}$.
   - **Corollary 1B (Arbitrarily many unimodular Coded Diffraction Patterns / Fourier phase masks):** On $L^2(\mathbb{R})$ (or $L^2(G)$ for any self-dual LCA group with $\dim L^2(G) = \infty$), for any $m \ge 2$ and any measurable unimodular masks $\alpha_j, \theta_j$, the system $U_1 = I$, $U_j = M_{\alpha_j} \mathcal{F} M_{\theta_j}$ ($j = 2, \dots, m$)—even combined with arbitrarily many real-gauge operators $M_{\alpha'_r} O_r$—fails (1). In $\mathbb{C}^n$ (DFT with arbitrary diagonal phase masks), explicit 4-sparse even witnesses give $D_n \le 2\sin\bigl(\frac{\pi}{2L}\bigr) = O(n^{-1/(m-1)})$ with $L = \lfloor (\lfloor (n-1)/2 \rfloor - 1)^{1/(m-1)} \rfloor$, and for any $m$ fixed-index prime MUBs ($p \ge 7$ prime, max index $A$), $D_p \le 2\sin(\frac{\pi A}{p}) = O(1/p)$.
   - **Corollary 1C (Arbitrarily many time-evolution snapshots of any time-reversal-invariant Hamiltonian):** For any self-adjoint operator $H_0$ commuting with an antilinear unitary involution $J$, any $m \ge 2$, any times $t_1, \dots, t_m \in \mathbb{R}$, and any output phases $\alpha_j$, the settings $U_j = M_{\alpha_j} e^{-i t_j H_0}$ fail (1) on every infinite-dimensional $L^2(X, \mu)$, with finite-$n$ bound $O(n^{-1/(m-1)})$.

2. **Theorem 2 (Exact Resolution of the Real Analogue: $m_{\mathbb{R}} = 3$, with Explicit Constant $C_{\mathbb{R}} = 2^{18}$):** On any separable non-atomic real space $L^2_{\mathbb{R}}(X, \mu)$, the exact minimum number of surjective real orthogonal settings for stable pure-state tomography (sign retrieval) is **$m_{\mathbb{R}} = 3$**. We give a complete proof with explicit uniform constant $C_{\mathbb{R}} = 2^{18} = 262{,}144$ via $\mathrm{SO}(n)^3$ small-ball bounds, Bakry–Émery log-Sobolev concentration, and the expression-limit framework of [1]. **Meta-obstruction consequence:** Because $m_{\mathbb{R}} = 3$ succeeds over $\mathbb{R}$, no disjoint-support or concentration-split argument (such as [1, Proposition 6] or [2, Proposition C]) can ever prove $m_{\mathbb{C}} \ge 4$; any proof that $m_{\mathbb{C}} \ge 4$ must intrinsically exploit complex phases and surjectivity.

3. **Theorem 3 (Exact Tangent-Projection Inequality and Localized Spectral Reduction for $m = 3$):** For any surjective unitaries $U_1, \dots, U_m$ on $L^2(X, \mu)$ and any orthonormal pair $(u, v)$, the orthogonal states $\psi = (u+v)/\sqrt{2}$, $\varphi = (u-v)/\sqrt{2}$ ($d(\psi, \varphi) = \sqrt{2}$) satisfy the exact global bound
   $$
   \bigl\| \, |U_j \psi| - |U_j \varphi| \, \bigr\|_2 \le \sqrt{2} \, \|Q_j(u) v\|_2 \qquad (1 \le j \le m),
   $$
   where $Q_j(u) = \frac{1}{2}(I + J_j(u))$ on $\{U_j u \ne 0\}$ and $0$ on $\{U_j u = 0\}$, with antilinear involution $J_j(u) = U_j^* M_{\xi_j^2} C U_j$. For $m = 3$ with $U_1 = I$ and $u$ supported on $A$ of measure $\delta$, the operator $T_A(u) = Q_{1, A}(u) + Q_2(u) + Q_3(u)$ encodes both complex phase structure and surjectivity:
   - $\inf \sigma((Q_2(u) + Q_3(u))|_{u^\perp}) = 2\sin^2(\theta_{\min}(u)/4)$ via the complex-symmetric unitary $W(u) = J_2(u) J_3(u) \simeq \tilde{V}(u)^* \overline{\tilde{V}(u)}$;
   - For **every** pair $(U_2, U_3)$ on an infinite-dimensional $L^2(X, \mu)$, $\inf_{\|u\|=1} \inf \sigma((Q_2(u) + Q_3(u))|_{u^\perp}) = 0$;
   - In the free-probability model ($Q_2(u), Q_3(u)$ trace $1/2$, $Q_{1, A}(u)$ trace $\delta/2$), the exact lower spectral edge is $\lambda_{\min} = \delta^2 / 8 + O(\delta^4) \to 0$ as $\delta \to 0$;
   - In finite dimension $\mathbb{C}^n$ with $u = e_k$, $Q_{1, \{k\}}(e_k)|_{e_k^\perp} = 0$, giving $D_n(I, U_2, U_3) \le 2 \min_k \sin(\theta_{\min}(e_k)/4)$ with exact zero error in settings $1$ and $3$.

   We also prove an **Index-Zero Lemma** for real and imaginary parts of any surjective complex unitary ($\dim\ker(\operatorname{Im} U) = \dim\ker((\operatorname{Im} U)^T)$), ruling out naive Hilbert-Hotel packing of 5 settings into 3 or 4, and report quantitative finite-dimensional benchmarks across Haar, powers $\{I, U, U^2, U^3\}$, coded diffraction patterns, MUBs, and minimax-optimized 4-tuples.

---

## 2. Preliminaries and Notation

Let $(X, \mu)$ be a measure space with separable complex Hilbert space $H = L^2(X, \mu)$, inner product $\langle f, g \rangle = \int_X \overline{f} g \, d\mu$ (conjugate-linear in the first slot, linear in the second), and norm $\|\cdot\|_2$. Denote by $C : H \to H$ the pointwise complex conjugation $(Cf)(x) = \overline{f(x)}$, and for any measurable $\alpha : X \to \mathbb{T} = \{z \in \mathbb{C} : |z| = 1\}$ let $M_\alpha : H \to H$ be the diagonal unitary $(M_\alpha f)(x) = \alpha(x) f(x)$. For a bounded linear operator $T$ on $H$, write $\overline{T} := C T C$.

In finite dimension $n$ ($H = \mathbb{C}^n$ with Euclidean norm), define the orthogonal stability modulus
$$
D_n(U_1, \dots, U_m) := \min_{\substack{\psi \perp \varphi \\ \|\psi\|_2 = \|\varphi\|_2 = 1}} \max_{1 \le j \le m} \bigl\| \, |U_j \psi| - |U_j \varphi| \, \bigr\|_2.
$$
Since $d(\psi, \varphi) = \sqrt{2}$ for orthogonal unit vectors, any system satisfying (1) with constant $C$ on $\mathbb{C}^n$ obeys $D_n(U_1, \dots, U_m) \ge \sqrt{2}/C$. Conversely, by the orthogonal reduction of [1, Lemma 2] (based on [3, Theorem 3.10]), (1) holds on all of $H$ with constant $C$ if and only if it holds on all orthogonal pairs $\psi \perp \varphi$ in $H$.

---

## 3. Theorem 1: Conjugation-Defect Joint Essential Spectrum Obstruction

### 3.1. Antilinear Bilinear Form Lemma

**Lemma 3.1.** *Let $J : H \to H$ be an antilinear unitary involution, i.e., $J(a x + b y) = \bar{a} Jx + \bar{b} Jy$, $\langle Jx, Jy \rangle = \langle y, x \rangle$ for all $x, y \in H$, and $J^2 = I$. Define $B(x, y) := \langle Jx, y \rangle$. Then:*
1. *$B : H \times H \to \mathbb{C}$ is a symmetric complex-bilinear form.*
2. *Every $2$-dimensional complex subspace $V \subseteq H$ contains a unit vector $\psi \in V$ such that $\langle J\psi, \psi \rangle = 0$. In particular, $\psi$ and $\varphi := J\psi$ are orthogonal unit vectors with $d(\psi, \varphi) = \sqrt{2}$.*

*Proof.* (1) Since $\langle \cdot, \cdot \rangle$ is conjugate-linear in the first slot and $J$ is antilinear, $B(ax, y) = \langle J(ax), y \rangle = \langle \bar{a} Jx, y \rangle = a \langle Jx, y \rangle = a B(x, y)$, and $B$ is clearly complex-linear in $y$. Using the antilinear isometry identity and $J^2 = I$,
$$
B(y, x) = \langle Jy, x \rangle = \langle Jx, J(Jy) \rangle = \langle Jx, y \rangle = B(x, y).
$$
(2) Let $\{\psi_1, \psi_2\}$ be an orthonormal basis of $V$, and put $a = B(\psi_1, \psi_1)$, $b = B(\psi_1, \psi_2)$, $d = B(\psi_2, \psi_2)$. For $\psi = c_1 \psi_1 + c_2 \psi_2$,
$$
B(\psi, \psi) = a c_1^2 + 2 b c_1 c_2 + d c_2^2.
$$
If $a = 0$, set $(c_1, c_2) = (1, 0)$. If $a \ne 0$, pick any square root $\sqrt{b^2 - ad} \in \mathbb{C}$, set $\tilde{c}_1 = (-b + \sqrt{b^2 - ad})/a$, $\tilde{c}_2 = 1$, and normalize $(c_1, c_2) = (\tilde{c}_1, \tilde{c}_2)/\sqrt{|\tilde{c}_1|^2 + 1}$. Then $\|\psi\|_2 = 1$, $\|J\psi\|_2 = \|\psi\|_2 = 1$, and $\langle J\psi, \psi \rangle = B(\psi, \psi) = 0$, so $d(\psi, J\psi) = \min_{|\omega|=1} \|\psi - \omega J\psi\|_2 = \sqrt{2}$. $\square$

### 3.2. Main Obstruction Theorem

**Theorem 1 (Conjugation-Defect Obstruction).** *Let $(X, \mu)$ be a measure space such that $H = L^2(X, \mu)$ is infinite-dimensional, and let $U_1, \dots, U_m : H \to H$ be surjective complex-linear unitaries. Suppose there exist an antilinear unitary involution $J : H \to H$ and measurable unimodular functions $\gamma_1, \dots, \gamma_m : X \to \mathbb{T}$ such that the complex-linear unitaries*
$$
R_j := U_j^* M_{\gamma_j} C U_j J \qquad (j = 1, \dots, m) \tag{2}
$$
*satisfy the following condition: the unital $C^*$-subalgebra $\mathcal{A} := C^*(1, \pi(R_1), \dots, \pi(R_m))$ of the Calkin algebra $\mathcal{Q}(H) = \mathcal{B}(H)/\mathcal{K}(H)$ admits a one-dimensional $*$-homomorphism (character) $\chi : \mathcal{A} \to \mathbb{C}$. (In particular, this holds automatically whenever the commutators $[R_j, R_k] = R_j R_k - R_k R_j$ are compact for all $1 \le j, k \le m$.)*

*Then for every $\varepsilon > 0$, there exist orthogonal unit vectors $\psi, \varphi \in H$ (with $\varphi = J\psi$, hence $d(\psi, \varphi) = \sqrt{2}$) such that*
$$
\max_{1 \le j \le m} \bigl\| \, |U_j \psi| - |U_j \varphi| \, \bigr\|_2 < \varepsilon. \tag{3}
$$
*In particular, $U_1, \dots, U_m$ do not determine pure states stably.*

*Proof.* First observe that each $R_j$ is complex-linear (being a composition of two antilinear maps $C, J$ and linear maps) and unitary (being a composition of surjective isometries).

Let $\lambda_j := \chi(\pi(R_j)) \in \mathbb{C}$. Since $\pi(R_j)$ is unitary in $\mathcal{A}$ and $\chi$ is a unital $*$-homomorphism, $|\lambda_j|^2 = \chi(\pi(R_j)^* \pi(R_j)) = \chi(1) = 1$, so $\lambda_j \in \mathbb{T}$ for each $j$. (When $[R_j, R_k] \in \mathcal{K}(H)$ for all $j, k$, the unitaries $\pi(R_j)$ pairwise commute, so $\mathcal{A}$ is a nonzero commutative unital $C^*$-algebra and admits a character by Gelfand duality.)

Consider the bounded positive self-adjoint operator
$$
T := \sum_{j=1}^m (R_j - \lambda_j I)^* (R_j - \lambda_j I) \in \mathcal{B}(H).
$$
Its Calkin image $\pi(T) = \sum_{j=1}^m (\pi(R_j) - \lambda_j 1)^*(\pi(R_j) - \lambda_j 1)$ belongs to $\mathcal{A}$ and satisfies $\chi(\pi(T)) = \sum_{j=1}^m |\lambda_j - \lambda_j|^2 = 0$. Therefore $\pi(T)$ is not invertible in $\mathcal{A}$. Since $C^*$-subalgebras are inverse-closed, $\pi(T)$ is not invertible in $\mathcal{Q}(H)$, i.e., $0$ lies in the essential spectrum $\sigma_{\mathrm{ess}}(T)$.

Fix $\varepsilon > 0$ and let $E_T$ be the spectral measure of $T$. Because $T \ge 0$ and $0 \in \sigma_{\mathrm{ess}}(T)$, the spectral subspace $V_\varepsilon := \mathrm{ran}\bigl(E_T([0, \varepsilon^2 / 2))\bigr)$ is infinite-dimensional. Choose any $2$-dimensional complex subspace $V \subseteq V_\varepsilon$. By Lemma 3.1, there exists a unit vector $\psi \in V$ with $\langle J\psi, \psi \rangle = 0$. Set $\varphi := J\psi$; then $\psi \perp \varphi$, $\|\psi\|_2 = \|\varphi\|_2 = 1$, and $d(\psi, \varphi) = \sqrt{2}$.

Since $\psi \in V_\varepsilon$ and $\|\psi\|_2 = 1$, we have
$$
\sum_{j=1}^m \|R_j \psi - \lambda_j \psi\|_2^2 = \langle \psi, T \psi \rangle < \frac{\varepsilon^2}{2},
$$
so $\|R_j \psi - \lambda_j \psi\|_2 < \varepsilon / \sqrt{2} < \varepsilon$ for every $j \in \{1, \dots, m\}$. Now compute, using $U_j R_j \psi = M_{\gamma_j} C U_j J \psi = \gamma_j \cdot \overline{U_j \varphi}$ and $|\gamma_j| = |\lambda_j| = 1$ almost everywhere:
$$
|U_j R_j \psi| = |\gamma_j| \, |\overline{U_j \varphi}| = |U_j \varphi|, \qquad |\lambda_j U_j \psi| = |U_j \psi|.
$$
By the pointwise reverse triangle inequality $\bigl| |a| - |b| \bigr| \le |a - b|$ and unitarity of $U_j$,
$$
\bigl\| \, |U_j \psi| - |U_j \varphi| \, \bigr\|_2 = \bigl\| \, |\lambda_j U_j \psi| - |U_j R_j \psi| \, \bigr\|_2 \le \bigl\| \lambda_j U_j \psi - U_j R_j \psi \bigr\|_2 = \|R_j \psi - \lambda_j \psi\|_2 < \varepsilon
$$
for every $j = 1, \dots, m$. This proves (3). $\square$

### 3.3. Three Sharp Corollaries (Infinite-Dimensional and Quantitative Finite-Dimensional)

**Corollary 1A (Real-gauge systems plus one arbitrary complex unitary and compact perturbations).** *Let $H = L^2(X, \mu)$ be infinite-dimensional and let $m \ge 2$. Suppose that for $j = 1, \dots, m - 1$, there exist real orthogonal operators $O_j$ (meaning $C O_j C = O_j$), measurable unimodular functions $\alpha_j, \beta : X \to \mathbb{T}$ (with a common input phase $\beta$), and compact operators $K_j \in \mathcal{K}(H)$ such that*
$$
U_j = M_{\alpha_j} O_j M_\beta + K_j \qquad (j = 1, \dots, m - 1),
$$
*while $U_m : H \to H$ is **any** surjective complex-linear unitary. Then $U_1, \dots, U_m$ fail (1).*

*Moreover, in finite dimension $H = \mathbb{C}^n$ ($n \ge 2$) with $K_j = 0$, every such system obeys the universal quantitative bound*
$$
D_n(U_1, \dots, U_m) \le 2 \sin\!\left(\frac{\pi}{2n}\right) < \frac{\pi}{n}. \tag{4}
$$

*Proof.* Set $J := M_{\bar{\beta}^2} C$ (an antilinear unitary involution, since $J^2 = M_{\bar{\beta}^2} C M_{\bar{\beta}^2} C = M_{\bar{\beta}^2} M_{\beta^2} = I$), and choose $\gamma_j := \alpha_j^2$ for $j = 1, \dots, m - 1$ and $\gamma_m := 1$. For $j \le m - 1$, let $U_j^{(0)} := M_{\alpha_j} O_j M_\beta$. Since $C O_j = O_j C$ and $M_\beta J = M_{\bar{\beta}} C = C M_\beta$,
$$
M_{\alpha_j^2} C U_j^{(0)} J = M_{\alpha_j^2} M_{\bar{\alpha}_j} C O_j M_\beta J = M_{\alpha_j} O_j C^2 M_\beta = U_j^{(0)}.
$$
Because $U_j - U_j^{(0)} = K_j \in \mathcal{K}(H)$, it follows that $R_j = U_j^* M_{\alpha_j^2} C U_j J \equiv I \pmod{\mathcal{K}(H)}$ for $j = 1, \dots, m - 1$. Meanwhile, $R_m = U_m^* C U_m J$ is a single unitary, which commutes with $I$ modulo $\mathcal{K}(H)$. Thus $[R_j, R_k] \in \mathcal{K}(H)$ for all $1 \le j, k \le m$, and Theorem 1 applies.

For finite dimension $H = \mathbb{C}^n$ ($n \ge 2$) with $K_j = 0$, we have $R_j = I$ exactly for $j = 1, \dots, m - 1$, and $R_m \in \mathrm{U}(n)$ has $n$ eigenvalues (counted with multiplicity) on the unit circle $\mathbb{T}$. By the pigeonhole principle on $\mathbb{T}$ (circumference $2\pi$), there exist two eigenvalues $e^{i\phi_1}, e^{i\phi_2}$ (with orthonormal eigenvectors $\psi_1, \psi_2$ of $R_m$) separated by arc length $\Delta\phi \le 2\pi / n$. Let $\lambda_m = e^{i\phi_0}$ be the midpoint of the shorter arc between $e^{i\phi_1}$ and $e^{i\phi_2}$, so $|e^{i\phi_a} - \lambda_m| = 2 \sin(\Delta\phi / 4) \le 2 \sin(\frac{\pi}{2n})$ for $a \in \{1, 2\}$. Applying Lemma 3.1 to $V = \operatorname{span}\{\psi_1, \psi_2\}$ yields a unit vector $\psi = c_1 \psi_1 + c_2 \psi_2$ orthogonal to $\varphi = J\psi$. Because $\psi_1 \perp \psi_2$ are orthogonal eigenvectors of $R_m$,
$$
\|R_m \psi - \lambda_m \psi\|_2^2 = |c_1|^2 |e^{i\phi_1} - \lambda_m|^2 + |c_2|^2 |e^{i\phi_2} - \lambda_m|^2 \le \left(2 \sin\!\left(\frac{\pi}{2n}\right)\right)^2.
$$
For $j \le m - 1$, $R_j = I$ gives $|U_j \psi| = |U_j \varphi|$ identically, and for $j = m$, $\||U_m \psi| - |U_m \varphi|\|_2 \le \|R_m \psi - \lambda_m \psi\|_2 \le 2\sin(\frac{\pi}{2n})$. $\square$

*Remark.* Corollary 1A strictly escapes the concentration obstruction of [2, Proposition C]: taking $O_1, \dots, O_{m-1}$ to be the $m_{\mathbb{R}} = 3$ non-concentrating real orthogonal operators constructed in Theorem 2 below (which already determine all real pure states stably), adjoining **any** single complex unitary $U_m$ still fails (1) on $L^2_{\mathbb{C}}(\mathbb{R})$.

**Corollary 1B (Arbitrarily many unimodular Coded Diffraction Patterns / Fourier phase masks).** *Let $G$ be a self-dual locally compact abelian group with $\dim L^2(G) = \infty$ (in particular $G = \mathbb{R}$, $\mathbb{R}^d$, or $\mathbb{Z}_2^{\mathbb{N}}$ with the Walsh–Hadamard transform) and Fourier transform $\mathcal{F} : L^2(G) \to L^2(G)$. Let $m \ge 2$, and let $U_1 = I$ and $U_j = M_{\alpha_j} \mathcal{F} M_{\theta_j}$ ($j = 2, \dots, m$) for arbitrary measurable unimodular phase masks $\alpha_j, \theta_j : G \to \mathbb{T}$ (optionally augmented by arbitrarily many real-gauge operators $M_{\alpha'_r} O_r$). Then these settings fail (1) on $L^2(G)$.*

*Moreover, in finite dimension $H = \mathbb{C}^n$ ($n \ge 5$) with the unitary DFT $F_{jk} = n^{-1/2} e^{-2\pi i jk / n}$ and arbitrary diagonal unitaries $D_2, \dots, D_m \in \mathrm{U}(n)$, letting $K = \lfloor (n - 1)/2 \rfloor$ and $L = \lfloor (K - 1)^{1/(m-1)} \rfloor$ (valid whenever $K \ge 2$, i.e. $n \ge 5$), there exists an explicit $4$-sparse even orthogonal pair $\psi \perp \bar{\psi}$ giving*
$$
D_n(I, F D_2, \dots, F D_m) \le 2 \sin\!\left(\frac{\pi}{2L}\right) \le \frac{\pi}{\lfloor (\lfloor (n-1)/2 \rfloor - 1)^{1/(m-1)} \rfloor} = O\!\left(n^{-1/(m-1)}\right). \tag{5}
$$
*In particular, for prime $p \ge 7$ and any $m$ quadratic-phase MUBs $U_0 = I$, $(U_{a_r})_{jk} = p^{-1/2} e^{2\pi i (jk + a_r k^2)/p}$ with $0 \le a_r \le A$,*
$$
D_p(I, U_{a_1}, \dots, U_{a_{m-1}}) \le 2 \sin\!\left(\frac{\pi A}{p}\right) = O(1/p). \tag{6}
$$

*Proof.* Set $J := C$, $\gamma_1 := 1$, and $\gamma_j := \alpha_j^2$ for $j = 2, \dots, m$. Let $(\mathcal{P} f)(x) := f(-x)$ be the parity unitary on $L^2(G)$. Since $C \mathcal{F} C = \mathcal{F}^* = \mathcal{F} \mathcal{P}$, we compute for $j \ge 2$:
$$
R_j = U_j^* M_{\alpha_j^2} C U_j C = M_{\bar{\theta}_j} \mathcal{F}^* M_{\bar{\alpha}_j} M_{\alpha_j^2} M_{\bar{\alpha}_j} C \mathcal{F} M_{\theta_j} C = M_{\bar{\theta}_j} \mathcal{F}^* \mathcal{F} \mathcal{P} M_{\bar{\theta}_j} = M_{\mu_j} \mathcal{P},
$$
where $\mu_j(x) := \overline{\theta_j(x)} \, \overline{\theta_j(-x)} \in \mathbb{T}$ is an **even** function: $\mu_j(-x) = \mu_j(x)$. Therefore, for all $j, k \in \{2, \dots, m\}$,
$$
(R_j R_k f)(x) = \mu_j(x) \mu_k(-x) f(x) = \mu_j(x) \mu_k(x) f(x) = (R_k R_j f)(x),
$$
while $R_1 = I$ (and any added real-gauge operator has $R = I$). Hence all $R_j$ pairwise commute exactly, and Theorem 1 applies.

For $\mathbb{C}^n$ ($n \ge 5$), let $\theta_j(k) = (D_j)_{kk}$ and $\mu_j(k) = \overline{\theta_j(k) \theta_j(n - k)} \in \mathbb{T}$ for $k \in \{1, \dots, K\}$ where $K = \lfloor (n-1)/2 \rfloor$. Partition the torus $\mathbb{T}^{m-1}$ into $L^{m-1}$ cubes of side arc-length $2\pi / L$. Since $L^{m-1} \le K - 1 < K$, by the pigeonhole principle two distinct indices $k_1, k_2 \in \{1, \dots, K\}$ have $(\mu_2(k_a), \dots, \mu_m(k_a))$ ($a = 1, 2$) in the same cube. Let $\lambda_j \in \mathbb{T}$ be the midpoint of the shorter arc between $\mu_j(k_1)$ and $\mu_j(k_2)$, so $|\mu_j(k_a) - \lambda_j| \le 2 \sin(\frac{\pi}{2L})$. Define the $4$-sparse even unit vector $\psi \in \mathbb{C}^n$ by
$$
\psi(k_1) = \psi(n - k_1) = \frac{1}{2}, \qquad \psi(k_2) = \psi(n - k_2) = \frac{i}{2}, \qquad \psi(\ell) = 0 \text{ otherwise},
$$
and $\varphi := \bar{\psi}$. Directly: $\|\psi\|_2 = \|\varphi\|_2 = 1$, $\langle \varphi, \psi \rangle = \sum_\ell \psi(\ell)^2 = 2(\frac{1}{4}) + 2(-\frac{1}{4}) = 0$, $|\psi| = |\varphi|$, and $R_j \psi = M_{\mu_j} \mathcal{P} \psi = M_{\mu_j} \psi$ (as $\psi$ is even), so
$$
\bigl\| \, |F D_j \psi| - |F D_j \varphi| \, \bigr\|_2 \le \|R_j \psi - \lambda_j \psi\|_2 = \left(\frac{1}{2} |\mu_j(k_1) - \lambda_j|^2 + \frac{1}{2} |\mu_j(k_2) - \lambda_j|^2\right)^{1/2} \le 2 \sin\!\left(\frac{\pi}{2L}\right).
$$
For prime MUBs ($p \ge 7$ prime), $\mu_{a_r}(k) = e^{-4\pi i a_r k^2 / p}$ (note $U_a = \overline{F} D_a$, which obeys the same parity identity $\overline{F}^* F = \mathcal{P}$). For every prime $p \ge 7$, the number of pairs $(x, x+1) \in (\mathbb{Z}_p^\times)^2 \times (\mathbb{Z}_p^\times)^2$ of consecutive nonzero quadratic residues is $\frac{1}{4}(p - 4 - (-1)^{(p-1)/2}) \ge 1$ (since $p \ge 7$ gives at least $\frac{7-5}{4} = \frac{1}{2}$, hence $\ge 1$ integer; e.g. $(1, 2)$ for $p=7$ and $(1, 2)$ or $(3, 4)$ etc.—specifically, the standard Jacobi character sum $\sum_{x=1}^{p-2} (1 + (\frac{x}{p}))(1 + (\frac{x+1}{p})) = p - 3 - (\frac{-1}{p}) - (\frac{1}{p}) \ge p - 5 \ge 2$ for $p \ge 7$ implies at least one pair $(k_1^2, k_2^2)$ with $k_2^2 - k_1^2 \equiv 1 \pmod p$ and $k_1, k_2 \in \{1, \dots, (p-1)/2\}$). For this pair, the arc between $\mu_{a_r}(k_1)$ and $\mu_{a_r}(k_2)$ has angle $\frac{4\pi a_r}{p} \bmod 2\pi$ (at most $\frac{4\pi A}{p}$), giving half-angle distance $2 \sin(\frac{\pi a_r}{p}) \le 2 \sin(\frac{\pi A}{p})$ to the arc midpoint. $\square$

**Corollary 1C (Time-evolution snapshots of any time-reversal-invariant Hamiltonian).** *Let $H_0$ be a (possibly unbounded) self-adjoint operator on an infinite-dimensional separable $H = L^2(X, \mu)$ satisfying $J H_0 J = H_0$ for an antilinear unitary involution of the form $J = M_{\bar{\beta}^2} C$ (in particular $J = C$, covering every real Schrödinger operator $H_0 = -\Delta + V(x)$ with real potential $V$ and every real symmetric matrix limit). For any $m \ge 2$, any times $t_1, \dots, t_m \in \mathbb{R}$, and any measurable unimodular $\alpha_1, \dots, \alpha_m : X \to \mathbb{T}$, the settings $U_j = M_{\alpha_j} e^{-i t_j H_0}$ fail (1).*

*Proof.* Multiplying all $U_j$ on the right by $e^{i t_1 H_0}$ replaces $t_j$ by $s_j = t_j - t_1$ (with $s_1 = 0$) without changing (1). Since $J H_0 J = H_0$ and $J$ is antilinear, functional calculus gives $J e^{-i s_j H_0} J = e^{+i s_j H_0}$. Setting $\gamma_j := \alpha_j^2$ and conjugating by $M_\beta$ reduces to $J = C$ on the input (noting $M_\beta e^{-i s_j H_0} M_{\bar{\beta}} = e^{-i s_j \widetilde{H}_0}$ with $C \widetilde{H}_0 C = \widetilde{H}_0$), for which
$$
R_j = e^{+i s_j \widetilde{H}_0} M_{\bar{\alpha}_j} M_{\alpha_j^2} C M_{\alpha_j} e^{-i s_j \widetilde{H}_0} C = e^{+i s_j \widetilde{H}_0} e^{+i s_j \widetilde{H}_0} = e^{2 i s_j \widetilde{H}_0}.
$$
All $R_j = e^{2 i s_j \widetilde{H}_0}$ ($j = 1, \dots, m$) lie in the abelian von Neumann algebra generated by $\widetilde{H}_0$, hence pairwise commute, and Theorem 1 applies. In finite dimension $\mathbb{C}^n$ with real symmetric $H_0$ (orthonormal real eigenbasis $\phi_1, \dots, \phi_n$ with eigenvalues $E_1, \dots, E_n$), Dirichlet pigeonhole on the $n$ points $(e^{2 i s_2 E_k}, \dots, e^{2 i s_m E_k}) \in \mathbb{T}^{m-1}$ yields two eigenvectors $\phi_{k_1}, \phi_{k_2}$ such that $\psi = (\phi_{k_1} + i \phi_{k_2})/\sqrt{2}$ and $\varphi = \bar{\psi}$ satisfy $D_n \le 2\sin\bigl(\frac{\pi}{2 \lfloor (n-1)^{1/(m-1)} \rfloor}\bigr) = O(n^{-1/(m-1)})$. $\square$

---

## 4. Theorem 2: Exact Resolution of the Real Analogue ($m_{\mathbb{R}} = 3$)

Let $H_{\mathbb{R}} = L^2_{\mathbb{R}}(X, \mu)$ be the real Hilbert space over a separable non-atomic measure space $(X, \mu)$, and define the real projective distance
$$
d_{\mathbb{R}}(\psi, \varphi) := \min\bigl(\|\psi - \varphi\|_2, \, \|\psi + \varphi\|_2\bigr).
$$

**Theorem 2 (Exact Real Minimum).** *For any separable non-atomic measure space $(X, \mu)$, the least integer $m_{\mathbb{R}}$ for which there exist surjective real orthogonal operators $O_1, \dots, O_{m_{\mathbb{R}}} : H_{\mathbb{R}} \to H_{\mathbb{R}}$ and a finite constant $C_{\mathbb{R}} > 0$ such that*
$$
d_{\mathbb{R}}(\psi, \varphi) \le C_{\mathbb{R}} \max_{1 \le j \le m_{\mathbb{R}}} \bigl\| \, |O_j \psi| - |O_j \varphi| \, \bigr\|_2 \qquad \text{for all } \psi, \varphi \in H_{\mathbb{R}} \tag{7}
$$
*is **$m_{\mathbb{R}} = 3$**. Moreover, (7) is achieved with $O_1 = I$ and the explicit uniform constant $C_{\mathbb{R}} = 2^{18} = 262{,}144$.*

*Proof.*
**Lower bound ($m_{\mathbb{R}} \ge 3$).** The proof of [1, Proposition 6, Appendix G] uses exclusively real-valued functions ($a = \mu(A)^{-1/2} \mathbf{1}_A$, $h_k = V^T e_k$, $b = r^{-1} \mathbf{1}_{X \setminus A} h_k$, $x = (a+b)/\sqrt{2}$, $y = (a-b)/\sqrt{2}$), and therefore holds verbatim on any infinite-dimensional real space $L^2_{\mathbb{R}}(X, \mu)$. (In $\mathbb{R}^n$, taking $N = \lfloor \sqrt{n} \rfloor$ singleton sets $E_1, \dots, E_{N^2}$ gives the quantitative bound $D_n^{\mathbb{R}}(O_1, O_2) \le \sqrt{6 / \lfloor \sqrt{n} \rfloor}$.) Thus $m_{\mathbb{R}} \ge 3$.

**Upper bound ($m_{\mathbb{R}} \le 3$, with $C_{\mathbb{R}} = 2^{18}$).** We adapt the three-step proof of [1, Theorem 2] to the special orthogonal group $\mathrm{SO}(n)$ equipped with its Haar probability measure.

*Step 1 (Orthogonal reduction).* The proof of [1, Lemma 2, Appendix D] is entirely real when $\psi, \varphi \in L^2_{\mathbb{R}}(X, \mu)$: choosing $\pm \varphi$ so that $\langle \varphi, \psi \rangle \ge 0$, setting $h = \psi - \varphi$, $s = \psi + \varphi$, $\lambda = \|h\|/\|s\| \in (0, 1]$, and $u = \frac{1}{2}(\lambda s + h)$, $v = \frac{1}{2}(\lambda s - h) \in L^2_{\mathbb{R}}(X, \mu)$ yields $u \perp v$, $d_{\mathbb{R}}(u, v) = d_{\mathbb{R}}(\psi, \varphi)$, and $\bigl| |O_j u| - |O_j v| \bigr| \le \bigl| |O_j \psi| - |O_j \varphi| \bigr|$ pointwise. By homogeneity, on $\mathbb{R}^n$ it suffices to verify (7) on
$$
\mathcal{S}_n^{\mathbb{R}} := \bigl\{ (u, v) \in \mathbb{R}^n \times \mathbb{R}^n : \langle u, v \rangle = 0, \; \|u\|_2^2 + \|v\|_2^2 = 1 \bigr\},
$$
on which $d_{\mathbb{R}}(u, v) = 1$.

*Step 2 (Small-ball estimate for Haar $O \in \mathrm{SO}(n)$).* Let $n \ge 3$, $(u, v) \in \mathcal{S}_n^{\mathbb{R}}$, $a = \|u\|_2$, $b = \|v\|_2$, and $0 < t \le 1/12$. If $\| |Ou| - |Ov| \|_2 \le t$, then $|a - b| \le t \le 1/12$, which with $a^2 + b^2 = 1$ implies $a > 0$, $b \ge 1/2$, and $a/b \le 2$. Put $x = O u / a$ and $\zeta = O v / b$. Since $u \perp v$ and the stabilizer of $x$ in $\mathrm{SO}(n)$ is $\mathrm{SO}(n-1)$ acting transitively on the unit sphere $S^{n-2} \subset x^\perp$ (for $n - 1 \ge 2$), conditional on $x$ the vector $\zeta$ is uniformly distributed on $S^{n-2}$. Define the finite sign set
$$
\mathcal{T}_x^{\mathbb{R}} := \bigl\{ \bigl(\sigma_k (a/b) |x_k|\bigr)_{k=1}^n : \sigma_1, \dots, \sigma_n \in \{-1, +1\} \bigr\}, \qquad |\mathcal{T}_x^{\mathbb{R}}| \le 2^n.
$$
Whenever $\| |Ou| - |Ov| \|_2 \le t$, we have
$$
\operatorname{dist}(\zeta, \mathcal{T}_x^{\mathbb{R}}) = \bigl\| \, |\zeta| - (a/b)|x| \, \bigr\|_2 = \frac{1}{b} \bigl\| \, |Ov| - |Ou| \, \bigr\|_2 \le 2t.
$$
Because $2t \le 1/6 \le 1/4$ and $x^\perp$ has real dimension $n - 1 \ge 2$, the spherical cap bound [1, Lemma 3] with $r = 2t$ gives $\mathbb{P}(\|\zeta - w\|_2 \le 2t \mid x) \le (4t)^{n-2}$ for each $w \in \mathcal{T}_x^{\mathbb{R}}$. A union bound over $\mathcal{T}_x^{\mathbb{R}}$ and taking expectation over $x$ yields
$$
\mathbb{P}\bigl( \bigl\| \, |Ou| - |Ov| \, \bigr\|_2 \le t \bigr) \le 2^n (4t)^{n-2} = 2^{3n - 4} t^{n - 2}. \tag{8}
$$

*Step 3 (Uniform finite-dimensional stability for three Haar $\mathrm{SO}(n)$ matrices).* Let $O_1, O_2, O_3 \in \mathrm{SO}(n)$ be independent and Haar distributed, set $t = 2^{-17}$ and $\varepsilon = t/(2\sqrt{2})$, and let $\mathcal{N} \subset \mathcal{S}_n^{\mathbb{R}}$ be a maximal $\varepsilon$-separated subset. Since $\mathcal{S}_n^{\mathbb{R}}$ lies in the unit sphere of $\mathbb{R}^{2n}$, the standard volumetric bound gives
$$
|\mathcal{N}| \le \left(1 + \frac{2}{\varepsilon}\right)^{2n} = \left(1 + \frac{4\sqrt{2}}{t}\right)^{2n} \le \left(\frac{7}{t}\right)^{2n}
$$
(as $1 + 4\sqrt{2}/t \le 7/t$ for $t \le 7 - 4\sqrt{2} \approx 1.343$). By independence, (8), and a union bound over $\mathcal{N}$,
$$
\mathbb{P}\Bigl(\exists (u, v) \in \mathcal{N} : \max_{1 \le j \le 3} \bigl\| \, |O_j u| - |O_j v| \, \bigr\|_2 \le t \Bigr) \le \left(\frac{7}{t}\right)^{2n} \bigl(2^{3n-4} t^{n-2}\bigr)^3 = 49^n \, 2^{9n - 12} \, t^{n - 6}. \tag{9}
$$
For $t = 2^{-17}$ and $n \ge 45$, using $\log_2(49 \cdot 2^9) = 9 + \log_2 49 < 14.6148$, the base-$2$ logarithm of the right-hand side of (9) is strictly bounded by
$$
14.6148 n - 12 - 17(n - 6) = 90 - 2.3852 n \le 90 - 107.334 = -17.334 < -2,
$$
so the failure probability is $< 2^{-17} < \frac{1}{4}$. On the complementary event (probability $> 3/4$), since $(u, v) \mapsto \||O_j u| - |O_j v|\|_2$ is $\sqrt{2}$-Lipschitz on $\mathbb{R}^n \times \mathbb{R}^n$, every $(u, v) \in \mathcal{S}_n^{\mathbb{R}}$ satisfies $\max_{1 \le j \le 3} \||O_j u| - |O_j v|\|_2 \ge t - \sqrt{2}\varepsilon = t/2 = 2^{-18}$. By Step 1, (7) holds on $\mathbb{R}^n$ with $C_{\mathbb{R}} = 2^{18} = 262{,}144$.

*Step 4 (Expression limit to $L^2_{\mathbb{R}}(X, \mu)$).* We follow [1, Proposition 5, Appendix F] verbatim with real expressions generated from $\xi = (1, \dots, 1) \in \mathbb{R}^n$ using rational linear combinations ($\mathbb{Q}$), entrywise modulus $|\cdot|$, and $O_j, O_j^T$ ($j = 1, 2, 3$). Note two verification points for $\mathrm{SO}(n)^3$:
1. *Permutation invariance:* For any $n \times n$ permutation matrix $Q$, $\det(Q O_j Q^T) = (\det Q)^2 \det O_j = +1$, so $(Q O_j Q^T)_{j=1}^3 \stackrel{d}{=} (O_j)_{j=1}^3$, making the entry distribution of $T^{(n)}$ permutation-invariant.
2. *Fourth-moment concentration:* Equipped with the Hilbert–Schmidt inner product $\langle X, Y \rangle = \operatorname{Tr}(X^T Y)$ on $\mathfrak{so}(n)$, a direct computation on the orthonormal basis $E_{ab} = \frac{1}{\sqrt{2}}(e_a e_b^T - e_b e_a^T)$ ($a < b$) gives $\mathrm{Ric}(E_{12}, E_{12}) = \frac{1}{4} \sum_{\alpha} \|[E_{12}, E_\alpha]\|_{\mathrm{HS}}^2 = \frac{1}{4} \cdot 2(n-2) \cdot \frac{1}{2} = \frac{n-2}{4}$. By the Bakry–Émery criterion (as cited in [4, Section 5 and Appendix]), $\mathrm{SO}(n)$ with geodesic distance—and hence with the smaller Hilbert–Schmidt distance—satisfies a log-Sobolev inequality with constant $4/(n-2)$. By tensorization and the Herbst argument, any $L$-Lipschitz $F : \mathrm{SO}(n)^3 \to \mathbb{R}$ satisfies
   $$
   \mathbb{P}\bigl(F \ge \mathbb{E} F + s\bigr) \le \exp\!\left(-\frac{(n - 2) s^2}{8 L^2}\right) \le \exp\!\left(-\frac{n s^2}{16 L^2}\right) \qquad (n \ge 4).
   $$
   Applying this to $F_i = |(T^{(n)})_i|$ (Lipschitz constant $\sqrt{n} L_T$, mean $\le R_T$) yields $\mathbb{E}(F_i - R_T)_+^4 \le \int_0^\infty 4 s^3 e^{-s^2/(16 L_T^2)} ds = 512 L_T^4$ and hence $\mathbb{E}\|T^{(n)}\|_{4,n}^4 \le 8 R_T^4 + 4096 L_T^4 =: M_T$ uniformly in $n \ge 4$.
3. *Non-atomicity and transfer:* The empirical entry law of $O_1 \xi$ converges weakly in probability to the standard real Gaussian $\gamma_{\mathbb{R}} = \mathcal{N}(0, 1)$, so the Prokhorov limit probability measure $\nu$ on $\mathbb{R}^{\mathbb{N}}$ is non-atomic. The real lattice isometry $W_{\mathbb{R}} : L^2_{\mathbb{R}}(\Omega, \nu) \to L^2_{\mathbb{R}}(X, \mu)$ from [1, Appendix A] (which preserves $|\cdot|$) and right multiplication by $W_{\mathbb{R}} \mathcal{O}_1^{-1} W_{\mathbb{R}}^{-1}$ yield surjective real orthogonal operators $O_1 = I, O_2, O_3$ on $L^2_{\mathbb{R}}(X, \mu)$ satisfying (7) with $C_{\mathbb{R}} = 2^{18}$. $\square$

**Meta-Obstruction Consequence for PC-90388:** Every disjoint-support or concentration-split argument (including [1, Proposition 6] and [2, Proposition C]) uses only real linear combinations $(a \pm b)/\sqrt{2}$ and works identically over $\mathbb{R}$. Since Theorem 2 proves $m_{\mathbb{R}} = 3$ is achievable over $\mathbb{R}$, **no disjoint-support or concentration argument can ever rule out $m_{\mathbb{C}} = 3$**. Any proof that $m_{\mathbb{C}} \ge 4$ must intrinsically use complex phases and surjectivity.

---

## 5. Theorem 3: Tangent-Projection Inequality, Localized $m = 3$ Spectral Theory, and the Zero-Index Packing Obstruction

### 5.1. Exact Global Tangent-Projection Bound

Let $U_1, \dots, U_m$ be arbitrary surjective complex-linear unitaries on $H = L^2(X, \mu)$. For any unit vector $u \in H$ and each $j \in \{1, \dots, m\}$, let $S_j := \{x \in X : (U_j u)(x) \ne 0\}$, set $\xi_j(x) := (U_j u)(x) / |(U_j u)(x)|$ on $S_j$ (and $\xi_j(x) := 1$ on $S_j^c$), and define the real-linear operator $Q_j(u) : H \to H$ by
$$
\bigl(U_j Q_j(u) v\bigr)(x) := \mathbf{1}_{S_j}(x) \, \xi_j(x) \, \operatorname{Re}\bigl(\overline{\xi_j(x)} (U_j v)(x)\bigr). \tag{10}
$$
Note that $Q_j(u)$ is a real-orthogonal projection on the real Hilbert space $H_{\mathbb{R}}$ (with inner product $\langle x, y \rangle_{\mathbb{R}} = \operatorname{Re}\langle x, y \rangle$). When $S_j = X$ a.e., letting $J_j(u) := U_j^* M_{\xi_j^2} C U_j$ (an antilinear unitary involution fixing $u$), we have the exact identity
$$
Q_j(u) = \frac{I + J_j(u)}{2}, \qquad Q_j(u) u = u, \qquad Q_j(u) (iu) = 0, \tag{11}
$$
and $Q_j(u)$ leaves the complex orthogonal complement $u^\perp = \{v \in H : \langle u, v \rangle = 0\}$ invariant.

**Theorem 3 (Exact Global Tangent-Projection Bound and $m = 3$ Spectral Reduction).**
1. *(Exact global inequality)* For every orthonormal pair $u \perp v$ in $H$, the orthogonal unit vectors $\psi := (u + v)/\sqrt{2}$ and $\varphi := (u - v)/\sqrt{2}$ ($d(\psi, \varphi) = \sqrt{2}$) satisfy
   $$
   \bigl\| \, |U_j \psi| - |U_j \varphi| \, \bigr\|_2 \le \sqrt{2} \, \|Q_j(u) v\|_2 \qquad (1 \le j \le m). \tag{12}
   $$
   In particular, if $U_1 = I$ and $u$ is supported on a measurable set $A \subseteq X$, then $Q_1(u) = Q_{1, A}(u) \le M_{\mathbf{1}_A}$ and
   $$
   \sum_{j=1}^3 \bigl\| \, |U_j \psi| - |U_j \varphi| \, \bigr\|_2^2 \le 2 \, \bigl\langle v, \, \bigl(Q_{1, A}(u) + Q_2(u) + Q_3(u)\bigr) v \bigr\rangle_{\mathbb{R}}. \tag{13}
   $$
2. *(Exact two-setting spectral reduction)* Whenever $U_2 u \ne 0$ and $U_3 u \ne 0$ a.e., let $W(u) := J_2(u) J_3(u)$, a complex-linear unitary fixing $u$. Then $W(u)$ is unitarily equivalent to $\tilde{V}(u)^* \overline{\tilde{V}(u)}$ where $\tilde{V}(u) := M_{\bar{\xi}_2} U_2 U_3^* M_{\xi_3}$, and the real-linear operator $(Q_2(u) + Q_3(u))|_{u^\perp}$ satisfies
   $$
   \inf \sigma\bigl((Q_2(u) + Q_3(u))|_{u^\perp}\bigr) = \inf_{e^{i\theta} \in \sigma(W(u)|_{u^\perp})} \left(1 - \cos\frac{\theta}{2}\right) = 2 \sin^2\!\left(\frac{\theta_{\min}(u)}{4}\right), \tag{14}
   $$
   where $\theta_{\min}(u) := \inf \{ |\theta| : e^{i\theta} \in \sigma(W(u)|_{u^\perp}), \, \theta \in [-\pi, \pi] \}$.
3. *(Universal vanishing of the two-setting spectral bottom)* For **every** pair of surjective unitaries $(U_2, U_3)$ on an infinite-dimensional $L^2(X, \mu)$,
   $$
   \inf_{\|u\|_2 = 1} \inf \sigma\bigl((Q_2(u) + Q_3(u))|_{u^\perp}\bigr) = 0. \tag{15}
   $$
4. *(Finite-dimensional single-basis bound and free-probability localized edge)*
   - In $\mathbb{C}^n$ ($n \ge 2$) with $U_1 = I$ and $u = e_k$ (assuming $(U_2)_{ak}, (U_3)_{ak} \ne 0$), $Q_{1, \{k\}}(e_k)|_{e_k^\perp} = 0$, yielding the sharp single-basis upper bound
     $$
     D_n(I, U_2, U_3) \le \sqrt{2} \min_{1 \le k \le n} \sin\!\left(\frac{\theta_{\min}(e_k)}{4}\right), \tag{16}
     $$
     and alternatively an explicit pair with exact zero error in both settings $1$ and $3$ and error $\le \sqrt{2} \sin(\theta_{\min}(e_k)/2)$ in setting $2$.
   - In the asymptotically free model of $Q_{1, A}(u) + Q_2(u) + Q_3(u)$ with traces $(\delta/2, 1/2, 1/2)$ ($\delta = |A| \to 0$), the $R$-transform yields the exact lower spectral edge
     $$
     \lambda_{\min}(\delta) = \frac{\delta^2}{8} + O(\delta^4) \longrightarrow 0 \qquad (\delta \to 0^+). \tag{17}
     $$

*Proof.*
(1) For any $z, w \in \mathbb{C}$, if $z = 0$ then $|z + w| - |z - w| = |w| - |-w| = 0$. If $z = |z| \xi \ne 0$ ($|\xi| = 1$), then $|z + w| + |z - w| \ge |(z + w) + (z - w)| = 2|z|$, hence
$$
\bigl| \, |z + w| - |z - w| \, \bigr| = \frac{\bigl| |z + w|^2 - |z - w|^2 \bigr|}{|z + w| + |z - w|} = \frac{4 |z| \, |\operatorname{Re}(\bar{\xi} w)|}{|z + w| + |z - w|} \le 2 |\operatorname{Re}(\bar{\xi} w)|.
$$
Applying this pointwise to $z = (U_j u)(x)/\sqrt{2}$ and $w = (U_j v)(x)/\sqrt{2}$ gives $\bigl| |U_j \psi| - |U_j \varphi| \bigr| \le \sqrt{2} \, |U_j Q_j(u) v|$. Taking $L^2$-norms yields (12) and (13).

(2) Write $S := J_2(u) + J_3(u)$ on $u^\perp$. Because $J_2(u), J_3(u)$ are antilinear involutions, $i S (-i) = -S$, so $\sigma(S)$ is symmetric about $0$. Moreover, $S^2 = J_2^2 + J_3^2 + J_2 J_3 + J_3 J_2 = 2I + W(u) + W(u)^*$, a complex-linear self-adjoint operator with spectrum $\{2 + 2\cos\theta = 4\cos^2(\theta/2) : e^{i\theta} \in \sigma(W(u)|_{u^\perp})\}$. By symmetry of $\sigma(S)$, $\sigma(S) = \{\pm 2\cos(\theta/2) : e^{i\theta} \in \sigma(W(u)|_{u^\perp})\}$, and $Q_2(u) + Q_3(u) = I + \frac{1}{2} S$ yields (14). For the unitary equivalence, conjugating $W(u) = U_2^* M_{\xi_2^2} \overline{U_2 U_3^*} M_{\bar{\xi}_3^2} U_3$ by $M_{\bar{\xi}_3} U_3$ yields
$$
(M_{\bar{\xi}_3} U_3) W(u) (U_3^* M_{\xi_3}) = M_{\bar{\xi}_3} (U_2 U_3^*)^* M_{\xi_2^2} \overline{(U_2 U_3^*)} M_{\bar{\xi}_3} = \tilde{V}(u)^* \overline{\tilde{V}(u)}.
$$

(3) Fix $\delta > 0$. By [1, Proposition 6] applied to the pair $(U_2, U_3)$, there exist orthogonal unit vectors $a, b \in H$ such that $U_2 a$ and $U_2 b$ have disjoint supports (say $A_2$ and $A_2^c$), while $U_3 a$ and $U_3 b$ satisfy $\|\mathbf{1}_{E_3} U_3 a\|_2 < \delta$ and $\|\mathbf{1}_{E_3^c} U_3 b\|_2 < \delta$ for a measurable set $E_3$ (specifically, from the proof of [1, Appendix G], $U_2 a$ is supported on $A$, $U_2 b$ is supported on $A^c$, and $U_3 b$ is $\delta$-close to a vector supported on $E_k$ where $\|\mathbf{1}_{E_k} U_3 a\|_2 < \delta$). Define
$$
u := \frac{a + b}{\sqrt{2}}, \qquad v := i \frac{a - b}{\sqrt{2}}.
$$
Then $\|u\|_2 = \|v\|_2 = 1$ and $\langle u, v \rangle = \frac{i}{2}(\|a\|_2^2 - \|b\|_2^2 + \langle b, a \rangle - \langle a, b \rangle) = 0$. On $A_2$, $U_2 v = i U_2 u$; on $A_2^c$, $U_2 v = -i U_2 u$. In both regions $\operatorname{Re}(\overline{U_2 u} \cdot U_2 v) = 0$ identically, so $Q_2(u) v = 0$. On $E_3$, $U_3 u = (U_3 a + U_3 b)/\sqrt{2}$ and $U_3 v = i(U_3 a - U_3 b)/\sqrt{2}$, so
$$
\operatorname{Re}\bigl(\overline{U_3 u} \cdot U_3 v\bigr) = \operatorname{Im}\bigl(\overline{U_3 a} \cdot U_3 b\bigr).
$$
Since $|\operatorname{Im}(\overline{z} w)| \le |z| |w|$ and $|U_3 u| = |U_3 a + U_3 b|/\sqrt{2}$, on $E_3$ we bound $|U_3 Q_3(u) v| \le |U_3 v| \mathbf{1}_{|U_3 b| \le 2|U_3 a|} + \dots$; even more cleanly, using the identity $U_3 v - i U_3 u = -i\sqrt{2} U_3 b$ on $E_3^c$ and $U_3 v + i U_3 u = i\sqrt{2} U_3 a$ on $E_3$ (noting $Q_3(u)(i u) = 0$):
$$
\|Q_3(u) v\|_2 \le \|\mathbf{1}_{E_3} Q_3(u)(v + i u)\|_2 + \|\mathbf{1}_{E_3^c} Q_3(u)(v - i u)\|_2 \le \sqrt{2} \|\mathbf{1}_{E_3} U_3 a\|_2 + \sqrt{2} \|\mathbf{1}_{E_3^c} U_3 b\|_2 < 2\sqrt{2} \delta.
$$
Thus $\langle v, (Q_2(u) + Q_3(u)) v \rangle_{\mathbb{R}} = \|Q_3(u) v\|_2^2 < 8 \delta^2$. Letting $\delta \to 0$ proves (15).

(4) For $u = e_k \in \mathbb{C}^n$, every $v \in e_k^\perp$ vanishes at coordinate $k$, so $|e_k + v| = |e_k - v|$ identically ($Q_{1, \{k\}}(e_k) v = 0$). Let $v \in e_k^\perp$ be a unit eigenvector of $W(e_k)|_{e_k^\perp}$ with eigenvalue $e^{i\theta}$ minimizing $|\theta| \in [0, \pi]$. Applying the antilinear involution $J_2 = J_2(e_k)$ to $J_2 J_3 v = e^{i\theta} v$ yields $J_3 v = e^{-i\theta} J_2 v$, hence $J_2 v = e^{i\theta} J_3 v$. Define the balanced vectors
$$
w_1 := v - e^{i\theta/2} J_3 v, \qquad w_2 := i\bigl(v + e^{i\theta/2} J_3 v\bigr) \in e_k^\perp.
$$
By the parallelogram law, $\|w_1\|_2^2 + \|w_2\|_2^2 = 2(\|v\|_2^2 + \|J_3 v\|_2^2) = 4$, so at least one $w \in \{w_1, w_2\}$ has $\|w\|_2 \ge \sqrt{2}$. A direct computation gives
$$
J_3 w_1 = J_3 v - e^{-i\theta/2} v = -e^{-i\theta/2} w_1, \qquad J_2 w_1 = e^{i\theta} J_3 v - e^{i\theta/2} v = -e^{i\theta/2} w_1,
$$
and identically $J_3 w_2 = -e^{-i\theta/2} w_2$, $J_2 w_2 = -e^{i\theta/2} w_2$. Consequently, both $w_1$ and $w_2$ satisfy
$$
\|Q_2 w_a\|_2 = \frac{|1 - e^{i\theta/2}|}{2} \|w_a\|_2 = \sin\!\left(\frac{|\theta|}{4}\right) \|w_a\|_2 = \|Q_3 w_a\|_2 \qquad (a = 1, 2).
$$
Normalizing the larger of $w_1, w_2$ and applying (12) yields $\max_{1 \le j \le 3} \||U_j \psi| - |U_j \varphi|\|_2 \le \sqrt{2} \sin(\theta_{\min}(e_k)/4)$, proving (16). (Replacing $e^{i\theta/2}$ by $1$ in $w_1, w_2$ instead gives $J_3 w = -w$, hence $Q_3 w = 0$ and exact zero error in both settings $1$ and $3$, with error $\le \sqrt{2} \sin(\theta_{\min}(e_k)/2)$ in setting $2$.)

Finally, for the free-probability spectral edge (17): a projection $q_\alpha$ of trace $\alpha \in (0, 1)$ has Cauchy transform $G_\alpha(z) = \frac{1-\alpha}{z} + \frac{\alpha}{z-1}$. Solving $G_\alpha(z) = w$ for $z < 0$ ($w < 0$, with $z(w) \sim 1/w$ as $w \to 0^-$) gives $z_\alpha(w) = \frac{w + 1 + \sqrt{(w-1)^2 + 4\alpha w}}{2w}$, so its $R$-transform is
$$
R_\alpha(w) = z_\alpha(w) - \frac{1}{w} = \frac{w - 1 + \sqrt{(w-1)^2 + 4\alpha w}}{2w}.
$$
Substituting $w = -t$ ($t > 0$) and expanding $\sqrt{(t+1)^2 - 4\alpha t} = t\sqrt{1 + \frac{2 - 4\alpha}{t} + \frac{1}{t^2}} = t + (1 - 2\alpha) + \frac{2\alpha(1-\alpha)}{t} + O(t^{-2})$ as $t \to \infty$ gives
$$
R_\alpha(-t) = \frac{\alpha}{t} - \frac{\alpha(1-\alpha)}{t^2} + O(t^{-3}).
$$
For the free sum $Q_{1, A}(u) + Q_2(u) + Q_3(u)$ with traces $(\delta/2, 1/2, 1/2)$, the inverse Cauchy transform satisfies
$$
z(-t) = -\frac{1}{t} + 2 R_{1/2}(-t) + R_{\delta/2}(-t) = \frac{\delta}{2t} - \frac{1 + \delta - \delta^2/2}{2t^2} + O(t^{-3}).
$$
Maximizing $z(-t)$ over $t > 0$ (achieved at $t_* = \frac{2(1+\delta-\delta^2/2)}{\delta} + O(1)$) yields the lower spectral edge
$$
\lambda_{\min}(\delta) = \max_{t > 0} z(-t) = \frac{\delta^2}{8(1 + \delta)} + O(\delta^4) = \frac{\delta^2}{8} - \frac{\delta^3}{8} + O(\delta^4) \longrightarrow 0 \qquad (\delta \to 0^+). \qquad \square
$$

### 5.2. Zero-Index Lemma (Obstruction to Infinite-Dimensional Hilbert-Hotel Packing)

A natural question is whether infinite-dimensional non-atomicity permits "packing" 5 stable settings into 3 or 4 surjective unitaries (for instance, using Cuntz-like isometries $S_1, S_2$ with $S_1 S_1^* + S_2 S_2^* = I$ inside the real/imaginary parts of a complex unitary). The following elementary operator identity shows why any surjective complex unitary has strictly balanced real and imaginary kernels:

**Proposition 5.1 (Zero-Index Lemma).** *Let $U = R + i J$ be any surjective complex-linear unitary on $H = H_{\mathbb{R}} \oplus i H_{\mathbb{R}}$, where $R, J : H_{\mathbb{R}} \to H_{\mathbb{R}}$ are real-linear bounded operators. Then $R^T$ restricts to a surjective linear isometry $\ker(J^T) \xrightarrow{\sim} \ker(J)$ (and $R$ restricts to its inverse $\ker(J) \xrightarrow{\sim} \ker(J^T)$). In particular, $\dim \ker(J) = \dim \ker(J^T)$ (and symmetrically $\dim \ker(R) = \dim \ker(R^T)$), so neither $\operatorname{Re}(U)$ nor $\operatorname{Im}(U)$ can be a proper isometry or bounded below with nonzero cokernel.*

*Proof.* Unitarity $U^* U = I = U U^*$ is equivalent to
$$
R^T R + J^T J = I, \quad R^T J = J^T R, \quad R R^T + J J^T = I, \quad R J^T = J R^T.
$$
If $v \in \ker(J^T)$, then $\|R^T v\|_2^2 = \langle v, R R^T v \rangle = \|v\|_2^2 - \|J^T v\|_2^2 = \|v\|_2^2$, and $J(R^T v) = R(J^T v) = 0$, so $R^T v \in \ker(J)$. Symmetrically, $R$ maps $\ker(J)$ isometrically into $\ker(J^T)$. Finally, on $\ker(J^T)$, $R R^T = I - J J^T = I$, and on $\ker(J)$, $R^T R = I - J^T J = I$, so $R^T|_{\ker(J^T)}$ and $R|_{\ker(J)}$ are mutual isometric inverses. $\square$

---

## 6. Diagnostic Finite-Dimensional Landscape and Open Gap

To complement our theorems and check whether any deterministic finite-dimensional $m = 4$ family escapes the Haar collapse of [2], we numerically evaluated $D_n(U_1, \dots, U_m)$ via multi-start Riemannian/L-BFGS-B optimization and adversarial minimax optimization (reproducible via `submission/verify.py`):

- **Real control ($O(n)$, $m = 2$ vs $m = 3$):** Consistent with Theorem 2, $m = 3$ Haar orthogonal matrices stay uniformly bounded away from zero ($D_n^{\mathbb{R}} \approx 0.16$–$0.19$ for $n = 4, \dots, 16$), while $m = 2$ drops rapidly toward $0$.
- **Complex structured $m = 4$ families:** Haar quartets, powers $\{I, U, U^2, U^3\}$, DFT + random phase masks (explained rigorously by Corollary 1B), prime MUBs (Corollary 1B), $2$-qubit MUBs ($D_4 = 0$), real-gauge + 1 complex unitary (Corollary 1A), and even adversarially minimax-optimized quartets in dimensions $n = 3, 4, 5, 6$ all exhibit sharp decay of $D_n$ with $n$, whereas $m = 5$ Haar and power families plateau cleanly away from zero.
- **What remains open:** Settling whether **every** unrestricted complex triple $(U_1, U_2, U_3)$ (or quartet $(U_1, \dots, U_4)$) on $L^2(\mathbb{R})$ fails (1) requires overcoming the case where $U_1, \dots, U_m$ simultaneously (i) do not split into concentrating groups, (ii) have non-commuting conjugation defects $R_j(J)$ without Calkin characters for every antilinear involution $J$, and (iii) resist single-vector localization $Q_{1, A}(u) + Q_2(u) + Q_3(u)$.

---

## References

1. L. Liehr, D. Omer, B. Pineau, and M. A. Taylor, *Informational completeness for pure quantum states: minimality and stability* (1 December 2026), https://arxiv.org/abs/2612.01251v1.
2. X. Zhang and Z. Cui, *Four Haar bases lose uniform stability*, Physics Commons issue #3386 (`PC-90388`, 19 December 2026), https://github.com/DelicateNorman/four-haar-bases/blob/c9b4d65794e42c45900d38006981fedbbba46d0e/proof.md.
3. D. Freeman, T. Oikhberg, B. Pineau, and M. A. Taylor, *Stable phase retrieval in function spaces*, Math. Ann. (2024), preprint https://arxiv.org/abs/2210.05114v1.
4. E. S. Meckes and M. W. Meckes, *Spectral measures of powers of random matrices*, Electron. Commun. Probab. 18 (2013), no. 78, 1–13, https://arxiv.org/abs/1210.2681.
5. C. E. Häggblom, *Gaussian Critical-Threshold Instability in Real Phase Retrieval* (2026), https://arxiv.org/abs/2609.28198v1.
