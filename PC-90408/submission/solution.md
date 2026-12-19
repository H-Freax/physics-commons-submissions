# Partial Resolution of PC-90408: Infinite-Moduli Theorems for Odd-$N$ and Composite-$d$ AME States, Complete Resolution of $(6, 6)$, $(7, 4)$, and $(7, 5)$, and Exact Local Isolation with Multiplicity $6$ in $\mathfrak{M}_{6,3}$

## Executive Summary

We address Physics Commons problem **PC-90408** (Open Problem **T5** of Rajchel-Mieldzioć et al. 2026, `arXiv:2508.04777v3`): whether there exist integers $N, d \ge 2$ for which the full local-unitary (LU) moduli space $\mathfrak{M}_{N,d} := \mathcal{A}_{N,d} / \!\sim_{\mathrm{LU}}$ of normalized $\operatorname{AME}(N, d)$ states satisfies $1 < |\mathfrak{M}_{N,d}| < \infty$.

While the global question for all $(N, d)$ remains open—narrowed here to the single remaining $N = 6$ cell $(6, 3)$ and the smallest unclassified $N = 7$ cell $(7, 3)$—we establish **four rigorous theorems** that settle **three of the five** smallest unclassified frontier cells explicitly highlighted in PC-90408 and Ramadas–Lakshminarayan (`arXiv:2411.04096`, Table 1), establish two general infinite-moduli mechanisms, and give an exact finite-field isolation and multiplicity analysis of the remaining $d = 3$ frontier:

1. **Theorem 1 (Odd-Party Infinite Moduli via Code Orthogonality).** Whenever a pure $((2k+1, K, k+1))_d$ quantum error-correcting code $\mathcal{C} \subset (\mathbb{C}^d)^{\otimes (2k+1)}$ exists with $k \ge 1$ and $K \ge 2$—in particular whenever $\mathcal{A}_{2k+2, d} \neq \emptyset$ (taking $K = d$)—the projective code space $\mathbb{P}(\mathcal{C}) \cong \mathbb{CP}^{K-1}$ lies inside $\mathcal{A}_{2k+1, d}/\mathrm{U}(1)$ and meets every $\mathrm{PU}(d)^{2k+1}$-orbit orthogonally in the Fubini–Study metric, hence in finitely many points. Therefore $|\mathfrak{M}_{2k+1, d}| = 2^{\aleph_0} = \infty$.
   - **Corollary 1.1:** Unifies $|\mathfrak{M}_{3,d}| = \infty$ ($d \ge 3$) and $|\mathfrak{M}_{5,d}| = \infty$ ($d \ge 2$).
   - **Corollary 1.2 (Resolution of $(7, 4)$):** $|\mathfrak{M}_{7, 4}| = 2^{\aleph_0} = \infty$, certified by an explicit $15$-qubit binary graph state $A_{7,4}$ defining a pure $((7, 2, 4))_4$ code (bypassing the open existence problem for $\operatorname{AME}(8, 4)$).
   - **Corollary 1.3 (Resolution of $(7, 5)$):** $|\mathfrak{M}_{7, 5}| = 2^{\aleph_0} = \infty$, certified by an explicit $8 \times 8$ symmetric matrix $A_{8,5}$ over $\mathbb{F}_5$ realizing $\operatorname{AME}(8, 5)$ (equivalently a pure $((7, 5, 4))_5$ code).

2. **Theorem 2 (Composite-Dimension Infinite Moduli via Cross-Factor Controlled Phase).** Whenever $N \ge 4$ and $d = d_1 d_2$ ($d_1, d_2 \ge 2$) with $\mathcal{A}_{N, d_1} \neq \emptyset$ and $\mathcal{A}_{N, d_2} \neq \emptyset$, the explicit periodic curve $|\gamma(t)\rangle = \exp(i t\, P_1^{(1)} \otimes Q_2^{(2)})(|\psi_1\rangle \otimes |\psi_2\rangle)$ (with nonzero traceless integer-spectrum Hermitian $P, Q$) lies in $\mathcal{A}_{N, d_1 d_2}$ for all $t \in \mathbb{R}$, embeds as a compact circle in $\mathbb{P}((\mathbb{C}^d)^{\otimes N})$, and has velocity strictly Fubini–Study orthogonal to the $\mathrm{PU}(d)^N$-orbit at every $t$. Hence $|\mathfrak{M}_{N, d_1 d_2}| = 2^{\aleph_0} = \infty$.
   - **Corollary 2.1 (Resolution of $(6, 6)$):** $|\mathfrak{M}_{6, 6}| = 2^{\aleph_0} = \infty$, leaving **$(6, 3)$ as the unique remaining open cell at $N = 6$**. For the explicit curve $|\Psi_{6,6}(t)\rangle = \exp(i t\, |1\rangle\langle 1|_0^{(2)} \otimes |0\rangle\langle 0|_1^{(3)})(|\psi_{6,2}\rangle \otimes |\psi_{6,3}\rangle)$, we further prove in exact rational arithmetic (`fractions.Fraction`, zero floating-point error) that the degree-$4$ realignment LU invariant across $(A, B, C) = (\{0,2\}, \{1,3\}, \{4,5\})$ obeys the closed-form law
     $$I_R(t) := \operatorname{Tr}\!\left(\left(R_{A|B}(\rho_{AB}(t))\,R_{A|B}(\rho_{AB}(t))^\dagger\right)^2\right) = \frac{19 + 4\cos t + 4\cos^2 t}{1259712},$$
     which varies strictly monotonically on $t \in [0, \pi/2]$ from $1/46656$ to $19/1259712$.

3. **Theorem 3 (Exact Local Isolation, Multiplicity $6$, and Complete Stabilizer Classification for $\operatorname{AME}(6, 3)$).** Let $|\psi_{6,3}\rangle \in \mathcal{A}_{6,3}$ be the $6$-qutrit $\mathbb{F}_3$ graph state with adjacency matrix $A_{6,3}$.
   - **(a) Exhaustive stabilizer classification:** Every $\operatorname{AME}(6, 3)$ graph state over $\mathbb{F}_3$ (hence every $\operatorname{AME}(6, 3)$ stabilizer state) lies in the single $\mathrm{LC} \rtimes S_6$ orbit of $|\psi_{6,3}\rangle$.
   - **(b) Exact LU multiplicity $6$ via synthematic totals of $K_6$:** Across the $15$ unordered $(2,2,2)$ partitions $\{A, B, C\}$ of $\{0,\dots,5\}$, the cubic partial-transpose LU invariant $J_3(A, B, C; |\psi\rangle) := \operatorname{Tr}((\rho_{AB}^{T_A})^3)$ equals $1/81$ (PPT, spectrum $\{0^{72}, (1/9)^9\}$) on $10$ partitions and $1/729$ (NPT, spectrum $\{(-1/27)^{27}, (+1/27)^{54}\}$) on $5$ partitions forming a $1$-factorization (synthematic total) of $K_6$. Its stabilizer in $S_6$ is the exotic subgroup $\mathrm{PGL}(2, 5) \cong S_5 \subset S_6$ of order $120$ and index $6$ (matching the exact LC stabilizer in $S_6$). Thus the $S_6$-orbit of $|\psi_{6,3}\rangle$ splits into **exactly $6$ pairwise LU-inequivalent orbits** in $\mathfrak{M}_{6,3}$ (in particular $|\mathfrak{M}_{6,3}| \ge 6$).
   - **(c) Exact finite-field local isolation:** In the exact integer linearization $J_{\mathbb{Z}} \in \mathbb{Z}^{7290 \times 1458}$ of the $10$ balanced $3|3$ unitarity equations at $|\psi_{6,3}\rangle$, exact Gaussian elimination over $\mathbb{F}_5$ (independently checked over $\mathbb{F}_7, \mathbb{F}_{101}, \mathbb{F}_{1000003}$) certifies $\operatorname{rank}_{\mathbb{R}}(J_{\mathbb{Z}}) \ge \operatorname{rank}_{\mathbb{F}_5}(J_{\mathbb{Z}} \bmod 5) = 1409$. Combined with the exact LU-orbit tangent dimension $6 \cdot 3^2 - 5 = 49$ (proved analytically from $2$-uniformity), $\dim_{\mathbb{R}} \ker(J_{\mathbb{Z}}) = 49$ identically, so **all $6$ LU orbits are strictly locally isolated in $\mathfrak{M}_{6,3}$**.
   - **(d) Numerical evidence & conjecture:** Across $160$ unconstrained L-BFGS trials from random complex/real/sparse initializations ($62$ converged to AME loss $< 10^{-12}$, visiting all $6$ synthematic totals with counts $[7,9,9,11,12,14]$) and $30$ adversarial penalized runs pushing $\sum_{15} J_3$ away from $95/729$, **zero** states outside these $6$ orbits were found. Meanwhile, the $4$-party marginal $((4,9,2))_3$ code variety has $40$ non-LU tangent directions (nullity $72$ vs. orbit dimension $32$), showing why Rains' qubit $((4,4,2))_2$ uniqueness route does not directly generalize to qutrits. This isolates the concrete conjecture **$|\mathfrak{M}_{6,3}| = 6$** as a direct target for an affirmative resolution of PC-90408.

4. **Theorem 4 (Local Isolation and LC Orbit Structure of $\operatorname{AME}(7, 3)$).** The circulant $7$-qutrit graph state $|\psi_{7,3}\rangle$ over $\mathbb{F}_3$ (adjacency $A_{ij} = 1$ iff $\min(|i-j|, 7-|i-j|) \in \{2,3\}$) is an $\operatorname{AME}(7,3)$ state whose $S_7$-orbit has exact LC stabilizer of order $42$ ($|\mathrm{AGL}(1,7)|$, giving $120$ distinct LC orbits) and is strictly locally isolated in $\mathfrak{M}_{7,3}$ with exact tangent kernel dimension $57 = 7 \cdot 3^2 - 6$.

---

## 1. Preliminaries and Geometric Lemmas

Let $\mathcal{H} = (\mathbb{C}^d)^{\otimes N}$ with unit sphere $S(\mathcal{H})$ and projective space $\mathbb{P}(\mathcal{H})$. Denote by $G = U(d)^N$ the local-unitary group and by $PG = \mathrm{PU}(d)^N = U(d)^N / U(1)^N$ its projective quotient acting smoothly and isometrically on $\mathbb{P}(\mathcal{H})$ equipped with the Fubini–Study metric. At any unit vector $|\psi\rangle \in S(\mathcal{H})$, the horizontal subspace orthogonal to the $U(1)$ fiber $\mathbb{R}(i|\psi\rangle)$ is $|\psi\rangle^\perp \subset \mathcal{H}$, identified with $T_{[\psi]}\mathbb{P}(\mathcal{H})$ with real inner product $\langle u, v \rangle_{\mathbb{R}} = \operatorname{Re}\langle u | v \rangle$.

### Lemma 1 (Finite Intersection of Orbit and Orthogonal Submanifold)
Let $K$ be a compact Lie group acting smoothly on a manifold $X$, and let $N \subset X$ be a compact smooth embedded submanifold. Suppose that for every $x \in N$,
$$T_x(K \cdot x) \cap T_x N = \{0\}.$$
Then for every $x_0 \in X$, the intersection $(K \cdot x_0) \cap N$ is finite. In particular, if $\dim N \ge 1$, then $N$ meets uncountably many ($2^{\aleph_0}$) distinct $K$-orbits.

**Proof.** Because $K$ is compact, every orbit $M := K \cdot x_0$ is a compact smooth embedded submanifold of $X$. Take any $x \in M \cap N$, and choose a smooth coordinate chart $\varphi: U \to \mathbb{R}^D$ around $x$ in $X$. Consider the smooth map
$$F: (M \cap U) \times (N \cap U) \to \mathbb{R}^D, \qquad F(m, n) = \varphi(m) - \varphi(n).$$
Its differential at $(x, x)$ is $dF_{(x,x)}(u, v) = d\varphi_x(u) - d\varphi_x(v)$ for $(u, v) \in T_x M \times T_x N$. Since $d\varphi_x$ is a linear isomorphism, $dF_{(x,x)}(u, v) = 0$ implies $u = v \in T_x M \cap T_x N = \{0\}$, so $dF_{(x,x)}$ is injective. By the Immersion Theorem (a consequence of the Inverse Function Theorem), $F$ is injective on a product neighborhood $W_M \times W_N$ of $(x, x)$ in $M \times N$. Since $F(x, x) = 0$, the only point $(m, n) \in W_M \times W_N$ satisfying $m = n$ is $(x, x)$, so $(W_M \cap W_N) \cap (M \cap N) = \{x\}$. Thus every point of $M \cap N$ is isolated. Because $M$ and $N$ are compact, $M \cap N$ is a compact discrete space, hence finite. Finally, if $\dim N \ge 1$, then $|N| = 2^{\aleph_0}$; partitioning $N$ into finite intersections with $K$-orbits yields $2^{\aleph_0}$ distinct $K$-orbits. $\blacksquare$

### Lemma 2 (Universal LU-Orbit Dimension for $N \ge 4$)
Let $N \ge 4$, $d \ge 2$, and $|\psi\rangle \in \mathcal{A}_{N, d}$. Then the real tangent space to the local-unitary orbit $U(d)^N \cdot |\psi\rangle$ inside $S(\mathcal{H})$ has exact dimension
$$\dim_{\mathbb{R}} T_{|\psi\rangle}\!\left(U(d)^N \cdot |\psi\rangle\right) = N d^2 - (N - 1).$$

**Proof.** The Lie algebra of $U(d)^N$ is spanned over $\mathbb{R}$ by $i I$ together with $i H_j^{(a)}$ for $j \in \{1,\dots,N\}$ and an orthogonal basis $\{H^{(a)}\}_{a=1}^{d^2-1}$ of traceless Hermitian operators on $\mathbb{C}^d$ satisfying $\operatorname{Tr}(H^{(a)} H^{(b)}) = d\,\delta_{ab}$. The tangent space $T_{|\psi\rangle}(U(d)^N \cdot |\psi\rangle)$ is spanned over $\mathbb{R}$ by the $1 + N(d^2 - 1) = N d^2 - (N - 1)$ vectors $v_0 = i|\psi\rangle$ and $v_{j,a} = i H_j^{(a)} |\psi\rangle$. Because $N \ge 4$, we have $\lfloor N/2 \rfloor \ge 2$, so every $1$-party marginal is $I_d/d$ and every $2$-party marginal is $I_{d^2}/d^2$. Consequently:
- $\langle v_0 | v_{j,a} \rangle = \langle \psi | H_j^{(a)} | \psi \rangle = \frac{1}{d}\operatorname{Tr}(H^{(a)}) = 0$;
- for $j \neq k$, $\langle v_{j,a} | v_{k,b} \rangle = \langle \psi | H_j^{(a)} \otimes H_k^{(b)} | \psi \rangle = \frac{1}{d^2}\operatorname{Tr}(H^{(a)})\operatorname{Tr}(H^{(b)}) = 0$;
- for $j = k$, $\langle v_{j,a} | v_{j,b} \rangle = \langle \psi | H_j^{(a)} H_j^{(b)} | \psi \rangle = \frac{1}{d}\operatorname{Tr}(H^{(a)} H^{(b)}) = \delta_{ab}$.

Thus these $N d^2 - (N - 1)$ vectors are orthonormal over $\mathbb{C}$, hence linearly independent over $\mathbb{R}$. $\blacksquare$

---

## 2. Proof of Theorem 1 (Odd-Party Infinite Moduli via Code Orthogonality)

**Theorem 1.** *Let $k \ge 1$, $d \ge 2$, and $K \ge 2$ be integers. Suppose there exists a $K$-dimensional subspace $\mathcal{C} \subset (\mathbb{C}^d)^{\otimes (2k+1)}$ forming a pure $((2k+1, K, k+1))_d$ quantum error-correcting code, i.e., for every $S \subseteq \{1,\dots,2k+1\}$ with $|S| = k$ and every pair $|\psi\rangle, |\eta\rangle \in \mathcal{C}$,*
$$\operatorname{Tr}_{S^c}\!\left(|\psi\rangle\langle\eta|\right) = \frac{\langle \eta | \psi \rangle}{d^k} I_{d^k}. \tag{1}$$
*Then every unit vector $|\psi\rangle \in \mathcal{C}$ belongs to $\mathcal{A}_{2k+1, d}$, and every $U(d)^{2k+1}$-orbit intersects $\mathbb{P}(\mathcal{C}) \cong \mathbb{CP}^{K-1}$ in finitely many points. Consequently, $|\mathfrak{M}_{2k+1, d}| = 2^{\aleph_0} = \infty$. In particular, whenever $\mathcal{A}_{2k+2, d} \neq \emptyset$, we have $|\mathfrak{M}_{2k+1, d}| = 2^{\aleph_0} = \infty$.*

**Proof.** Setting $|\eta\rangle = |\psi\rangle$ in (1) shows directly that $\operatorname{Tr}_{S^c}(|\psi\rangle\langle\psi|) = I_{d^k}/d^k$ for every $k$-subset $S$ (where $k = \lfloor (2k+1)/2 \rfloor$), so $\mathbb{P}(\mathcal{C}) \subset \mathcal{A}_{2k+1, d}/\mathrm{U}(1)$. Note that if $|\Phi\rangle \in \mathcal{A}_{2k+2, d}$ exists, expanding $|\Phi\rangle = d^{-1/2}\sum_{r=0}^{d-1} |r\rangle_{2k+2} |\phi_r\rangle_{1\dots 2k+1}$ gives an orthonormal basis $\{|\phi_r\rangle\}_{r=0}^{d-1}$ of a $d$-dimensional subspace $\mathcal{C}$ satisfying (1) because for every $k$-subset $S \subset \{1,\dots,2k+1\}$, $|S \cup \{2k+2\}| = k+1$ implies $\operatorname{Tr}_{(S \cup \{2k+2\})^c}(|\Phi\rangle\langle\Phi|) = d^{-(k+1)} I_S \otimes I_{2k+2}$ (cf. Tan `arXiv:2601.19677v2`, Section 3).

Now let $|\psi\rangle \in S(\mathcal{C})$ be arbitrary. Under the horizontal identification $T_{[\psi]}\mathbb{P}(\mathcal{H}) \cong |\psi\rangle^\perp$, the tangent space $T_{[\psi]}\mathbb{P}(\mathcal{C})$ is $\mathcal{C} \cap |\psi\rangle^\perp$. On the other hand, any tangent vector to the projective LU orbit $\mathrm{PU}(d)^{2k+1} \cdot [\psi]$ is the horizontal projection $v^\perp = v - \langle\psi|v\rangle|\psi\rangle$ of $v = i \sum_{j=1}^{2k+1} H_j |\psi\rangle$ with $H_j = H_j^\dagger \in \operatorname{End}(\mathbb{C}^d)$. Take any $|\eta\rangle \in \mathcal{C} \cap |\psi\rangle^\perp$. For each $j \in \{1,\dots,2k+1\}$, choose any $k$-subset $S \ni j$ (possible since $k \ge 1$). Applying (1) gives
$$\langle \eta | H_j | \psi \rangle = \operatorname{Tr}_S\!\left((H_j \otimes I_{S\setminus\{j\}})\,\operatorname{Tr}_{S^c}(|\psi\rangle\langle\eta|)\right) = \frac{\langle \eta | \psi \rangle}{d^k}\operatorname{Tr}_S(H_j \otimes I_{S\setminus\{j\}}) = 0$$
since $\langle \eta | \psi \rangle = 0$. Hence
$$\langle \eta, v^\perp \rangle_{\mathbb{R}} = \operatorname{Re}\langle \eta | v \rangle = \operatorname{Re}\!\left(i \sum_{j=1}^{2k+1} \langle \eta | H_j | \psi \rangle\right) = 0.$$
Thus $T_{[\psi]}\mathbb{P}(\mathcal{C}) \perp T_{[\psi]}(\mathrm{PU}(d)^{2k+1}\cdot[\psi])$, so their intersection is $\{0\}$ at every $[\psi] \in \mathbb{P}(\mathcal{C})$. Applying Lemma 1 to the compact Lie group $K = \mathrm{PU}(d)^{2k+1}$ and the compact embedded submanifold $N = \mathbb{P}(\mathcal{C}) \cong \mathbb{CP}^{K-1}$ (which has real dimension $2(K-1) \ge 2$) proves that every LU orbit intersects $\mathbb{P}(\mathcal{C})$ in finitely many points, and therefore $|\mathfrak{M}_{2k+1, d}| = 2^{\aleph_0} = \infty$. $\blacksquare$

### Corollary 1.2: Resolution of $(7, 4)$ via an Explicit Pure $((7, 2, 4))_4$ Binary Graph Code
Identify $(\mathbb{C}^4)^{\otimes 7} \otimes \mathbb{C}^2 \cong (\mathbb{C}^2)^{\otimes 15}$, grouping qubits $(2j, 2j+1)$ ($j = 0,\dots,6$) into $7$ ququarts and keeping qubit $14$ as an ancilla. For any symmetric zero-diagonal adjacency matrix $A \in \mathbb{F}_2^{15 \times 15}$, the $15$-qubit graph state $|\Phi_A\rangle = 2^{-15/2}\sum_{x \in \mathbb{F}_2^{15}} (-1)^{\sum_{u<v} A_{uv} x_u x_v} |x\rangle$ satisfies $\operatorname{Tr}_{W^c}(|\Phi_A\rangle\langle\Phi_A|) = 2^{-|W|} I_{2^{|W|}}$ for a subset $W \subset \{0,\dots,14\}$ whenever the off-diagonal submatrix $A[W, W^c]$ has full row rank $|W|$ over $\mathbb{F}_2$. Indeed, for distinct $x_W, x'_W \in \mathbb{F}_2^{|W|}$, the phase difference on $x_{W^c}$ is linear with coefficient vector $(x_W \oplus x'_W)^T A[W, W^c] \neq 0$, so summing $(-1)^{(\cdots)}$ over $x_{W^c} \in \mathbb{F}_2^{|W^c|}$ vanishes identically.

Consider the explicit symmetric binary matrix $A_{7,4} \in \mathbb{F}_2^{15 \times 15}$:
```
0 0 0 0 1 1 1 0 1 0 1 1 1 1 1
0 0 0 1 1 1 0 1 0 1 0 1 0 0 1
0 0 0 0 0 1 0 0 0 1 1 0 1 1 0
0 1 0 0 0 1 0 0 0 1 0 1 0 1 1
1 1 0 0 0 0 1 1 0 0 1 1 1 1 1
1 1 1 1 0 0 0 0 1 1 0 0 0 0 1
1 0 0 0 1 0 0 0 0 1 0 0 1 1 1
0 1 0 0 1 0 0 0 1 0 0 0 0 1 1
1 0 0 0 0 1 0 1 0 0 1 0 1 1 0
0 1 1 1 0 1 1 0 0 0 1 0 0 0 1
1 0 1 0 1 0 0 0 1 1 0 0 1 1 0
1 1 0 1 1 0 0 0 0 0 0 0 1 0 0
1 0 1 0 1 0 1 0 1 0 1 1 0 0 1
1 0 1 1 1 0 1 1 1 0 1 0 0 0 0
1 1 0 1 1 1 1 1 0 1 0 0 1 0 0
```
For every $3$-subset $S \subset \{0,\dots,6\}$ of ququarts ($\binom{7}{3} = 35$ cuts), the $7 \times 8$ binary submatrix $A_{7,4}[W_S, W_S^c]$ with $W_S = \{2j, 2j+1 : j \in S\} \cup \{14\}$ has exact rank $7$ over $\mathbb{F}_2$ (certified by exact $\mathbb{F}_2$ Gaussian elimination in `submission/verify.py`, and also verified directly on the $4^7$-amplitude superposition $\cos(0.7)|\phi_0\rangle + e^{0.4i}\sin(0.7)|\phi_1\rangle$ to Frobenius error $3.47 \times 10^{-16}$ across all $35$ cuts). Thus $\operatorname{span}\{|\phi_0\rangle, |\phi_1\rangle\}$ is a pure $((7, 2, 4))_4$ code, and Theorem 1 gives **$|\mathfrak{M}_{7, 4}| = 2^{\aleph_0} = \infty$**.

### Corollary 1.3: Resolution of $(7, 5)$ via an Explicit $\operatorname{AME}(8, 5)$ Graph State over $\mathbb{F}_5$
For any prime $p$ and symmetric zero-diagonal matrix $A \in \mathbb{F}_p^{2m \times 2m}$, the $2m$-qudit graph state $|\psi_A\rangle = p^{-m}\sum_{x \in \mathbb{F}_p^{2m}} \omega_p^{\sum_{u<v} A_{uv} x_u x_v} |x\rangle$ ($\omega_p = e^{2\pi i/p}$) belongs to $\mathcal{A}_{2m, p}$ iff for every $m$-subset $S \subset \{0,\dots,2m-1\}$ (equivalently all $\frac{1}{2}\binom{2m}{m}$ complementary pairs with $0 \in S$), the $m \times m$ submatrix $A[S, S^c]$ is invertible over $\mathbb{F}_p$.

Consider the explicit symmetric matrix $A_{8,5} \in \mathbb{F}_5^{8 \times 8}$:
```
0 1 3 3 0 4 0 0
1 0 2 1 4 0 1 3
3 2 0 1 2 3 4 3
3 1 1 0 2 3 2 2
0 4 2 2 0 3 3 3
4 0 3 3 3 0 1 0
0 1 4 2 3 1 0 3
0 3 3 2 3 0 3 0
```
Exact $\mathbb{F}_5$ elimination verifies that all $\frac{1}{2}\binom{8}{4} = 35$ complementary $4 \times 4$ blocks $A_{8,5}[S, S^c]$ are invertible mod $5$ (`submission/verify.py`). Thus $|\psi_{A_{8,5}}\rangle \in \mathcal{A}_{8, 5}$, so $\mathcal{A}_{8, 5} \neq \emptyset$, and Theorem 1 gives **$|\mathfrak{M}_{7, 5}| = 2^{\aleph_0} = \infty$**.

---

## 3. Proof of Theorem 2 (Composite-Dimension Infinite Moduli)

**Theorem 2.** *Let $N \ge 4$ and $d_1, d_2 \ge 2$ be integers such that $\mathcal{A}_{N, d_1} \neq \emptyset$ and $\mathcal{A}_{N, d_2} \neq \emptyset$. Fix any $|\psi_1\rangle \in \mathcal{A}_{N, d_1}$ and $|\psi_2\rangle \in \mathcal{A}_{N, d_2}$, and define diagonal traceless Hermitian operators $P = \operatorname{diag}(1, -1, 0, \dots, 0) \in \operatorname{End}(\mathbb{C}^{d_1})$ and $Q = \operatorname{diag}(1, -1, 0, \dots, 0) \in \operatorname{End}(\mathbb{C}^{d_2})$. Under the local tensor identification $(\mathbb{C}^{d_1 d_2})^{\otimes N} \cong (\mathbb{C}^{d_1})^{\otimes N} \otimes (\mathbb{C}^{d_2})^{\otimes N}$, let $P_1^{(1)}$ act as $P$ on factor $1$ of party $1$ and $Q_2^{(2)}$ act as $Q$ on factor $2$ of party $2$, and define*
$$|\gamma(t)\rangle := U_{12}(t)\left(|\psi_1\rangle \otimes |\psi_2\rangle\right), \qquad U_{12}(t) := \exp\!\left(i t\, P_1^{(1)} \otimes Q_2^{(2)}\right). \tag{2}$$
*Then $|\gamma(t)\rangle \in \mathcal{A}_{N, d_1 d_2}$ for all $t \in \mathbb{R}$, and $|\mathfrak{M}_{N, d_1 d_2}| = 2^{\aleph_0} = \infty$.*

**Proof.** We establish three claims.

*Claim 1: $|\gamma(t)\rangle \in \mathcal{A}_{N, d_1 d_2}$ for every $t \in \mathbb{R}$.* Let $S \subseteq \{1,\dots,N\}$ with $|S| \le \lfloor N/2 \rfloor$, and set $|\Psi_0\rangle = |\psi_1\rangle \otimes |\psi_2\rangle$ and $\rho_S(t) = \operatorname{Tr}_{S^c}(|\gamma(t)\rangle\langle\gamma(t)|)$. Note that $\rho_S(0) = \rho_{1, S} \otimes \rho_{2, S} = d_1^{-|S|} I_{d_1^{|S|}} \otimes d_2^{-|S|} I_{d_2^{|S|}} = d^{-|S|} I_{d^{|S|}}$.
- If $1, 2 \in S$: $U_{12}(t)$ acts solely on $S$, so $\rho_S(t) = U_{12}(t)\,\rho_S(0)\,U_{12}(t)^\dagger = d^{-|S|} I_{d^{|S|}}$.
- If $1, 2 \in S^c$: $U_{12}(t)$ acts solely on $S^c$, so by cyclicity of the partial trace $\rho_S(t) = \rho_S(0) = d^{-|S|} I_{d^{|S|}}$.
- If $1 \in S, 2 \in S^c$: decompose $U_{12}(t) = \sum_{a=0}^{d_1 - 1} |a\rangle\langle a|_1^{(1)} \otimes V_2^{(2)}(a, t)$, where each $V_2^{(2)}(a, t) = e^{i t P_{aa} Q_2^{(2)}}$ is unitary on factor $2$ of party $2$. Writing $\rho_{1, S}(x_S, x'_S)$ in the computational basis of factor $1$ on $S$,
  $$\rho_S(t) = \sum_{a, a'=0}^{d_1-1} \left(|a\rangle\langle a|_1^{(1)} \rho_{1, S} |a'\rangle\langle a'|_1^{(1)}\right) \otimes \operatorname{Tr}_{S^c}^{(2)}\!\left(V_2^{(2)}(a, t) |\psi_2\rangle\langle\psi_2| V_2^{(2)}(a', t)^\dagger\right).$$
  Because $\rho_{1, S} = d_1^{-|S|} I_{d_1^{|S|}}$ is diagonal, every off-diagonal term $a \neq a'$ vanishes identically. For $a = a'$, unitarity of $V_2^{(2)}(a, t)$ on $2 \in S^c$ cancels inside $\operatorname{Tr}_{S^c}^{(2)}$, leaving $\rho_{2, S} = d_2^{-|S|} I_{d_2^{|S|}}$, so $\rho_S(t) = d^{-|S|} I_{d^{|S|}}$.
- If $2 \in S, 1 \in S^c$: the exact symmetric argument with the roles of factors $1$ and $2$ exchanged yields $\rho_S(t) = d^{-|S|} I_{d^{|S|}}$.

*Claim 2: The projective curve $[\gamma]: \mathbb{R}/T\mathbb{Z} \to \mathbb{P}(\mathcal{H})$ is a compact embedded circle ($T = \pi$ if $d_1 = d_2 = 2$, $T = 2\pi$ if $d_1 d_2 > 4$).* Since $P \otimes Q$ has eigenvalues $+1, -1, 0$, let $\Pi_+, \Pi_-, \Pi_0$ be the corresponding orthogonal spectral projections on $\mathbb{C}^{d_1} \otimes \mathbb{C}^{d_2}$ (acting on party $1$ factor $1$ and party $2$ factor $2$). Since $N \ge 4$, the $2$-party marginal on $\{1, 2\}$ is maximally mixed, so $\|\Pi_\pm |\Psi_0\rangle\|^2 = \frac{\operatorname{Tr}(\Pi_\pm)}{d_1 d_2} = \frac{2}{d_1 d_2} > 0$, while $\|\Pi_0 |\Psi_0\rangle\|^2 = 1 - \frac{4}{d_1 d_2}$ (zero iff $d_1 = d_2 = 2$). We have
$$|\gamma(t)\rangle = e^{it}\Pi_+ |\Psi_0\rangle + e^{-it}\Pi_- |\Psi_0\rangle + \Pi_0 |\Psi_0\rangle.$$
If $[\gamma(t_1)] = [\gamma(t_2)]$, there exists $\lambda \in U(1)$ with $e^{it_1} = \lambda e^{it_2}$ and $e^{-it_1} = \lambda e^{-it_2}$, giving $e^{2i(t_1 - t_2)} = 1$, i.e. $t_1 - t_2 \in \pi\mathbb{Z}$; when $d_1 d_2 > 4$, $\Pi_0|\Psi_0\rangle \neq 0$ further forces $\lambda = 1$ and hence $t_1 - t_2 \in 2\pi\mathbb{Z}$. Moreover, the derivative $\gamma'(t) = i (P_1^{(1)} \otimes Q_2^{(2)})|\gamma(t)\rangle$ satisfies
$$\langle \gamma(t) | \gamma'(t) \rangle = i\langle \Psi_0 | P_1^{(1)} \otimes Q_2^{(2)} | \Psi_0 \rangle = i\,\frac{\operatorname{Tr}(P)}{d_1}\frac{\operatorname{Tr}(Q)}{d_2} = 0, \qquad \|\gamma'(t)\|^2 = \frac{\operatorname{Tr}(P^2)\operatorname{Tr}(Q^2)}{d_1 d_2} = \frac{4}{d_1 d_2} > 0,$$
so $\gamma'(t)$ is already horizontal and nowhere vanishing. Thus $[\gamma]: \mathbb{R}/T\mathbb{Z} \to \mathbb{P}(\mathcal{H})$ is a smooth injective immersion of $S^1$, hence a compact embedded $1$-dimensional submanifold.

*Claim 3: Strict Fubini–Study orthogonality to every LU orbit.* Fix any $t \in \mathbb{R}$ and any local Hermitian operator $H_j \in \operatorname{End}(\mathbb{C}^{d_1} \otimes \mathbb{C}^{d_2})$ acting on party $j \in \{1,\dots,N\}$. Write $H_j = c_j I + \tilde{H}_j$ with $\operatorname{Tr}(\tilde{H}_j) = 0$. We compute $\langle \gamma'(t) | i H_j \gamma(t) \rangle = \langle \gamma(t) | (P_1^{(1)} \otimes Q_2^{(2)}) H_j | \gamma(t) \rangle$:
- The scalar part $c_j I$ contributes $c_j \frac{\operatorname{Tr}(P)\operatorname{Tr}(Q)}{d_1 d_2} = 0$.
- For $j = 1$: since $|\gamma(t)\rangle \in \mathcal{A}_{N, d}$ and $N \ge 4$, the $2$-party marginal $\rho_{\{1,2\}}(t) = I_{d^2}/d^2$, so
  $$\langle \gamma(t) | (P_1^{(1)} \otimes Q_2^{(2)}) \tilde{H}_1 | \gamma(t) \rangle = \frac{1}{d^2}\operatorname{Tr}_1\!\left((P_1^{(1)} \otimes I_{d_2})\tilde{H}_1\right)\cdot \operatorname{Tr}_2\!\left(I_{d_1} \otimes Q_2^{(2)}\right) = 0$$
  because $\operatorname{Tr}(Q) = 0$.
- For $j = 2$: symmetrically, $\operatorname{Tr}(P) = 0$ yields $0$.
- For $j \ge 3$: the unitary $U_{12}(t)$ acts solely on $\{1,2\}$ and commutes with both $P_1^{(1)} \otimes Q_2^{(2)}$ and $\tilde{H}_j$. Hence
  $$\langle \gamma(t) | (P_1^{(1)} \otimes Q_2^{(2)}) \tilde{H}_j | \gamma(t) \rangle = \langle \psi_1 \otimes \psi_2 | (P_1^{(1)} \otimes Q_2^{(2)}) \tilde{H}_j | \psi_1 \otimes \psi_2 \rangle.$$
  Expanding $\tilde{H}_j = \sum_\alpha A_{j,\alpha}^{(1)} \otimes B_{j,\alpha}^{(2)}$ and using that $|\psi_1\rangle \in \mathcal{A}_{N, d_1}$ ($N \ge 4$) has maximally mixed $2$-party marginal on $\{1, j\}$, each factor $\langle \psi_1 | P_1^{(1)} \otimes A_{j,\alpha}^{(1)} | \psi_1 \rangle = d_1^{-2}\operatorname{Tr}(P)\operatorname{Tr}(A_{j,\alpha}) = 0$.

Therefore $\gamma'(t) \perp T_{[\gamma(t)]}(\mathrm{PU}(d)^N \cdot [\gamma(t)])$ at every $t \in \mathbb{R}$. By Lemma 1, every $U(d)^N$-orbit meets $[\gamma](S^1)$ in finitely many points, so $|\mathfrak{M}_{N, d_1 d_2}| = 2^{\aleph_0} = \infty$. $\blacksquare$

### Corollary 2.1: Complete Resolution of $(6, 6)$ with Exact Polynomial LU Invariant
Applying Theorem 2 to $|\psi_{6,2}\rangle \in \mathcal{A}_{6,2}$ (the $5$-wheel $6$-qubit graph state) and $|\psi_{6,3}\rangle \in \mathcal{A}_{6,3}$ (the $6$-qutrit $\mathbb{F}_3$ graph state below) immediately establishes **$|\mathfrak{M}_{6, 6}| = 2^{\aleph_0} = \infty$**.

For direct polynomial-invariant certification, consider the rank-$1$ controlled-phase variant
$$|\Psi_{6,6}(t)\rangle := \exp\!\left(i t\, |1\rangle\langle 1|_0^{(2)} \otimes |0\rangle\langle 0|_1^{(3)}\right)\left(|\psi_{6,2}\rangle \otimes |\psi_{6,3}\rangle\right)$$
(which is $\operatorname{AME}(6,6)$ for all $t \in \mathbb{R}$ by the same proof as Claim 1; direct check across all $10$ balanced $3|3$ cuts at $t = 0.73$ gives Frobenius error $8.23 \times 10^{-17}$). Partition $\{0,\dots,5\}$ into $A = \{0, 2\}$, $B = \{1, 3\}$, $C = \{4, 5\}$, and let $R_{A|B}(\rho_{AB})$ be the realignment matrix $(R_{A|B}(\rho_{AB}))_{(a,a'),(b,b')} = (\rho_{AB})_{ab, a'b'}$ of $\rho_{AB} = \operatorname{Tr}_C(|\Psi\rangle\langle\Psi|)$. Because $U_{01}(t)$ acts within $A \cup B$, it commutes with $\operatorname{Tr}_C$, and decomposing along the orthogonal projectors $P_0 = |1\rangle\langle 1|_0^{(2)}$, $P_1 = |0\rangle\langle 0|_0^{(2)}$ on $A$ and $Q_0 = |0\rangle\langle 0|_1^{(3)}$, $Q_1 = I - Q_0$ on $B$ yields the exact block decomposition
$$I_R(t) := \operatorname{Tr}\!\left(\left(R_{A|B}(\rho_{AB}(t))\,R_{A|B}(\rho_{AB}(t))^\dagger\right)^2\right) = \sum_{\mu,\mu',\nu,\nu' \in \{00,01,10,11\}} \cos(\Delta_{\mu\mu'\nu\nu'} t)\, A_{\mu,\mu'}\, B_{\nu,\nu'},$$
where $A_{\mu,\mu'} = \|(P_{a}\otimes P_{a'}^T) R_1 R_1^\dagger (P_{\tilde{a}}\otimes P_{\tilde{a}'}^T)\|_F^2$ depends only on $|\psi_{6,2}\rangle$, $B_{\nu,\nu'} = \|(Q_b^T\otimes Q_{b'}) R_2^\dagger R_2 (Q_{\tilde{b}}^T\otimes Q_{\tilde{b}'})\|_F^2$ depends only on $|\psi_{6,3}\rangle$, and $\Delta_{\mu\mu'\nu\nu'} = E_{\mu\nu} - E_{\mu'\nu} + E_{\mu'\nu'} - E_{\mu\nu'}$ with $E_{(a,a'),(b,b')} = \delta_{a0}\delta_{b0} - \delta_{a'0}\delta_{b'0}$. Exact rational arithmetic over $\mathbb{Z}$ and $\mathbb{Z}[\omega]$ (`submission/verify.py`) yields:
$$A = \frac{1}{512}\begin{pmatrix} 1 & 0 & 0 & 1 \\ 0 & 1 & 1 & 0 \\ 0 & 1 & 1 & 0 \\ 1 & 0 & 0 & 1 \end{pmatrix}, \qquad B = \frac{1}{19683}\begin{pmatrix} 1 & 0 & 0 & 2 \\ 0 & 2 & 2 & 2 \\ 0 & 2 & 2 & 2 \\ 2 & 2 & 2 & 6 \end{pmatrix},$$
and therefore the exact closed-form LU-invariant trigonometric polynomial
$$I_R(t) = \frac{7}{419904} + \frac{1}{314928}\cos t + \frac{1}{629856}\cos(2t) = \frac{19 + 4\cos t + 4\cos^2 t}{1259712}. \tag{3}$$
Since $I_R(t)$ is strictly decreasing on $t \in [0, \pi/2]$ (from $I_R(0) = \frac{1}{46656}$ to $I_R(\pi/2) = \frac{19}{1259712}$), the states $\{|\Psi_{6,6}(t)\rangle : t \in [0, \pi/2]\}$ are pairwise LU-inequivalent.

---

## 4. Proof of Theorem 3 (Exact Isolation, Multiplicity $6$, and Stabilizer Classification for $\operatorname{AME}(6, 3)$)

Let $|\psi_{6,3}\rangle \in (\mathbb{C}^3)^{\otimes 6}$ be the $6$-qutrit graph state over $\mathbb{F}_3$ ($\omega = e^{2\pi i/3}$) with symmetric adjacency matrix
$$A_{6,3} = \begin{pmatrix} 0 & 1 & 0 & 1 & 0 & 2 \\ 1 & 0 & 1 & 0 & 2 & 0 \\ 0 & 1 & 0 & 1 & 2 & 0 \\ 1 & 0 & 1 & 0 & 0 & 1 \\ 0 & 2 & 2 & 0 & 0 & 1 \\ 2 & 0 & 0 & 1 & 1 & 0 \end{pmatrix} \in \mathbb{F}_3^{6 \times 6}.$$

### 4.1 Exhaustive Classification of All $\operatorname{AME}(6, 3)$ Stabilizer States
Every $6$-qutrit stabilizer state over $\mathbb{F}_3$ is local-Clifford (LC) equivalent to a graph state with symmetric zero-diagonal adjacency matrix $A \in \mathbb{F}_3^{6 \times 6}$ (with stabilizer generator matrix $[I_6 \mid A]$). Such a state is $\operatorname{AME}(6, 3)$ iff all $10$ complementary $3 \times 3$ blocks $A[S, S^c]$ are invertible over $\mathbb{F}_3$. Writing $A = \begin{pmatrix} U & B \\ B^T & V \end{pmatrix}$ with $B \in \mathrm{GL}(3, \mathbb{F}_3)$ ($|\mathrm{GL}(3, \mathbb{F}_3)| = 11{,}232$), reducing $B$ modulo $(S_3 \times S_3)$ party permutations and local diagonal sign flips $D_i \in \{1, 2\}$ (which are LC operations) yields exactly $18$ canonical representatives for $B$. Exhaustively testing all $18 \times 27 \times 27 = 13{,}122$ triples $(B, U, V)$ yields exactly $448$ valid canonical $\operatorname{AME}(6, 3)$ adjacency matrices.

Two graph states $A, A'$ over $\mathbb{F}_3$ are LC-equivalent iff there exist $M_k = \begin{pmatrix} a_k & b_k \\ c_k & d_k \end{pmatrix} \in \mathrm{SL}(2, \mathbb{F}_3)$ ($k=0,\dots,5$) such that $(D_a + A D_c) A' = D_b + A D_d \pmod 3$ and $\det(D_a + A D_c) \not\equiv 0 \pmod 3$—a $36 \times 24$ linear system over $\mathbb{F}_3$ followed by determinant filtering. Running this exact algebraic test (`submission/verify.py`) establishes:
1. $|\operatorname{Stab}_{\mathrm{LC}}(A_{6,3}) \le S_6| = 120$, so the $S_6$-orbit of $A_{6,3}$ consists of exactly $720 / 120 = 6$ distinct LC orbits (furthermore, $2 A_{6,3}$, corresponding to $|\psi_{6,3}^*\rangle$, is LC-equivalent to $A_{6,3}$).
2. Every one of the $448$ valid canonical $\operatorname{AME}(6, 3)$ graph matrices is LC-equivalent to one of those $6$ permutations of $A_{6,3}$ (counts $[70, 72, 74, 74, 84, 74]$, $0$ unmatched). Hence **all $\operatorname{AME}(6, 3)$ stabilizer states form a single $\mathrm{LC} \rtimes S_6$ orbit, splitting into exactly $6$ LC orbits**.

### 4.2 Exact Multiplicity $6$ under Full LU via Synthematic Totals of $K_6$
For any unordered $(2, 2, 2)$ partition $\{A, B, C\}$ of $\{0,\dots,5\}$ ($15$ total), let $\rho_{AB} = \operatorname{Tr}_C(|\psi\rangle\langle\psi|)$ and define the degree-$3$ polynomial LU invariant
$$J_3(A, B, C; |\psi\rangle) := \operatorname{Tr}\!\left(\left(\rho_{AB}^{T_A}\right)^3\right).$$
(Note that $J_3(A, B, C; |\psi\rangle)$ is manifestly invariant under all $U_0 \otimes \cdots \otimes U_5 \in U(3)^6$ and symmetric in $A, B, C$.) For $|\psi_{6,3}\rangle$, exact evaluation in $\mathbb{Z}[\omega]$ (`submission/verify.py`) proves that:
- On **10** unordered $(2, 2, 2)$ partitions, $J_3(A, B, C; |\psi_{6,3}\rangle) = \frac{1}{81}$ (where $\rho_{AB}^{T_A} \ge 0$ is a scaled rank-$9$ projector with spectrum $\{0^{72}, (1/9)^9\}$).
- On the remaining **5** unordered $(2, 2, 2)$ partitions:
  $$\{\{0,1\},\{2,4\},\{3,5\}\},\quad \{\{0,2\},\{1,3\},\{4,5\}\},\quad \{\{0,3\},\{1,4\},\{2,5\}\},\quad \{\{0,4\},\{1,5\},\{2,3\}\},\quad \{\{0,5\},\{1,2\},\{3,4\}\},$$
  we have $J_3(A, B, C; |\psi_{6,3}\rangle) = \frac{1}{729}$ (where $\rho_{AB}^{T_A}$ has spectrum $\{(-1/27)^{27}, (+1/27)^{54}\}$).

These $5$ partitions are pairwise edge-disjoint perfect matchings of $K_6$ covering all $15$ edges—a **$1$-factorization (synthematic total)** of $K_6$. It is a classical fact (and directly verified over all $720$ permutations in `submission/verify.py`) that $S_6$ acts transitively on the $6$ synthematic totals of $K_6$ with point stabilizer the exotic subgroup $\mathrm{PGL}(2, 5) \cong S_5 \subset S_6$ of order $120$. Because $J_3$ is a strict LU invariant, two permutations $\pi_1, \pi_2 \in S_6$ mapping $|\psi_{6,3}\rangle$ to different synthematic totals **cannot be LU-equivalent** (even under arbitrary non-Clifford local unitaries in $U(3)^6$). Conversely, since $|\operatorname{Stab}_{\mathrm{LC}}(A_{6,3}) \le S_6| = 120$, every permutation in the stabilizer of the total already preserves $|\psi_{6,3}\rangle$ up to LC $\subset$ LU. Therefore the $S_6$-orbit of $|\psi_{6,3}\rangle$ splits into **exact multiplicity $6$ pairwise LU-inequivalent orbits** in $\mathfrak{M}_{6,3}$.

### 4.3 Exact Finite-Field Proof of Local Isolation in $\mathfrak{M}_{6,3}$
To prove rigorously (with zero floating-point error, following the finite-field linearization methodology of Pandya `arXiv:2612.00509v1`, Section V / Appendix I) that $|\psi_{6,3}\rangle$ is strictly locally isolated in the full real algebraic variety $\mathcal{A}_{6,3} \subset (\mathbb{C}^3)^{\otimes 6}$, consider the real smooth map
$$F: (\mathbb{C}^3)^{\otimes 6} \cong \mathbb{R}^{1458} \to \mathcal{H}_{27}^{10} \cong \mathbb{R}^{7290}, \qquad F(|\psi\rangle) = \left(M_c M_c^\dagger - \frac{1}{27} I_{27}\right)_{c=1}^{10},$$
where $c$ runs over the $10$ balanced $3|3$ cuts with $0 \in S_c$, and $M_c \in \mathbb{C}^{27 \times 27}$ is the matricization of $|\psi\rangle$ across $S_c | S_c^c$. Clearly $\mathcal{A}_{6,3} = F^{-1}(0)$.

At $|\psi_{6,3}\rangle$, every amplitude satisfies $54\,\psi_k = 2\,\omega^{\phi_k} \in \{2, -1 + i\sqrt{3}, -1 - i\sqrt{3}\} \subset \mathbb{Z}[i\sqrt{3}]$. Parametrize real tangent perturbations $\delta\psi \in (\mathbb{C}^3)^{\otimes 6}$ by $\delta\psi_k = u_k + i\sqrt{3}\, v_k$ ($u_k, v_k \in \mathbb{R}$), and represent each Hermitian output matrix $H = (\delta M_c) M_c^\dagger + M_c (\delta M_c)^\dagger$ by the $729$ real coordinates $\operatorname{Re}(H_{rr})$ ($27$ diagonal entries), $\operatorname{Re}(H_{ab})$ ($351$ upper-triangular entries $a < b$), and $\frac{1}{\sqrt{3}}\operatorname{Im}(H_{ab})$ ($351$ upper-triangular entries $a < b$). Scaling $M_c$ by $54$, every entry of the resulting Jacobian matrix $J_{\mathbb{Z}} \in \mathbb{Z}^{7290 \times 1458}$ is an **exact integer** in $\{-6, \dots, 6\}$.

For any prime $p$, reduction modulo $p$ obeys $\operatorname{rank}_{\mathbb{R}}(J_{\mathbb{Z}}) \ge \operatorname{rank}_{\mathbb{F}_p}(J_{\mathbb{Z}} \bmod p)$. Exact bit-sliced $\mathbb{F}_5$ Gaussian elimination on the first $6$ of the $10$ cuts (`submission/verify.py`, pure Python 3 standard library, $\sim 5\text{ s}$) certifies
$$\operatorname{rank}_{\mathbb{F}_5}(J_{\mathbb{Z}} \bmod 5) = 1409$$
(independently reproduced over $\mathbb{F}_7, \mathbb{F}_{101}$, and $\mathbb{F}_{1000003}$). Therefore:
$$\dim_{\mathbb{R}} \ker(dF_{|\psi_{6,3}\rangle}) = 1458 - \operatorname{rank}_{\mathbb{R}}(J_{\mathbb{Z}}) \le 1458 - 1409 = 49.$$
On the other hand, by Lemma 2, $U(3)^6 \cdot |\psi_{6,3}\rangle \subseteq \mathcal{A}_{6,3} = F^{-1}(0)$ has exact orbit tangent dimension $\dim_{\mathbb{R}} T_{|\psi_{6,3}\rangle}(U(3)^6 \cdot |\psi_{6,3}\rangle) = 6 \cdot 3^2 - 5 = 49$. Hence
$$\ker(dF_{|\psi_{6,3}\rangle}) = T_{|\psi_{6,3}\rangle}\!\left(U(3)^6 \cdot |\psi_{6,3}\rangle\right)$$
has exact dimension $49$. Letting $\Sigma \subset \mathbb{R}^{1458}$ be the affine slice through $|\psi_{6,3}\rangle$ orthogonal to $T_{|\psi_{6,3}\rangle}(U(3)^6 \cdot |\psi_{6,3}\rangle)$, the restricted differential $d(F|_\Sigma)_{|\psi_{6,3}\rangle}$ is injective. By the Immersion Theorem, $|\psi_{6,3}\rangle$ is an isolated zero of $F|_\Sigma$; since the orbit action $U(3)^6 \times \Sigma \to \mathbb{R}^{1458}$ is a local submersion at $(I, |\psi_{6,3}\rangle)$, every $|\phi\rangle \in \mathcal{A}_{6,3}$ sufficiently close to $|\psi_{6,3}\rangle$ lies in $U(3)^6 \cdot |\psi_{6,3}\rangle$. By $S_6$-equivariance, **all $6$ LU orbits in the $S_6$-orbit of $|\psi_{6,3}\rangle$ are strictly locally isolated in $\mathfrak{M}_{6,3}$**. $\blacksquare$

### 4.4 Empirical Exploration and Obstruction to $((4, 9, 2))_3$ Reduction
To test whether non-stabilizer $\operatorname{AME}(6, 3)$ states exist outside these $6$ isolated orbits, we ran:
- **Unconstrained L-BFGS-B search** on $L(\psi) = \sum_{c=1}^{10} \|M_c M_c^\dagger - I_{27}/27\|_F^2$ from $160$ random initializations ($100$ complex Gaussian, $30$ pure real, $30$ sparse support $81$): $62 / 160$ converged to $L < 10^{-12}$, and **all $62$** exhibited the exact stabilizer PPT signature ($30$ ordered PPT splits, $15$ ordered NPT splits with $\lambda_{\min} = -1/27$), distributed across all $6$ synthematic totals with counts $[7, 9, 9, 11, 12, 14]$. Full $81$-eigenvalue spectra across all $45$ $(2,2,2)$ splits matched $\{0^{72}, (1/9)^9\}$ and $\{(-1/27)^{27}, (+1/27)^{54}\}$ to $10^{-6}$ on every sampled converged state.
- **Adversarial penalized L-BFGS-B search** ($30$ runs across $6$ objectives pushing $\sum_{15} J_3$ up, down, or toward targets $0.08, 0.11, 0.15, 0.185$, followed by pure AME polishing): every single converged solution snapped back to $\sum_{15} J_3 = 95/729$ within $4 \times 10^{-13}$.
- **Tangent analysis of $((4, 9, 2))_3$:** Unlike the qubit $((4, 4, 2))_2$ code (proved unique by Rains 1999, `quant-ph/9704043`, yielding $|\mathfrak{M}_{6,2}| = 1$), linearizing the Knill–Laflamme conditions on the Grassmannian $\mathrm{Gr}(9, 81)$ at the $4$-party marginal $\operatorname{Im}(\rho_{0123})$ of $|\psi_{6,3}\rangle$ gives a $2592 \times 1296$ Jacobian of rank $1224$ and nullity $72$, leaving $72 - 32 = 40$ non-LU tangent directions. Thus a global proof of $|\mathfrak{M}_{6,3}| = 6$ must use genuinely $5$- or $6$-party constraints (equivalently classification of $((5, 3, 3))_3$ codes).

---

## 5. Summary of $\operatorname{AME}(7, 3)$ Rigidity (Theorem 4)

The circulant $7$-qutrit graph state $|\psi_{7,3}\rangle$ over $\mathbb{F}_3$ with adjacency matrix $A_{ij} = 1$ iff $\min((i-j)\bmod 7, (j-i)\bmod 7) \in \{2, 3\}$ satisfies all $\binom{7}{3} = 35$ balanced $3|4$ cuts (max Frobenius error $1.34 \times 10^{-16}$). Exact LC-equivalence testing over all $5040$ elements of $S_7$ yields $|\operatorname{Stab}_{\mathrm{LC}}(A_{7,3}) \le S_7| = 42$ (generated by cyclic shifts, reversal, and $i \mapsto 2i \bmod 7$, i.e. $\mathrm{AGL}(1, 7)$), splitting the $S_7$-orbit into $120$ distinct LC orbits. (Unlike $\operatorname{AME}(6, 3)$, the cubic partial-transpose invariants across $(2,2,3)$, $(2,3,2)$, and $(3,3,1)$ splits are constant at $1/729$ on all cuts, so separating these $120$ LC orbits under full non-Clifford LU requires higher-order invariants.) Computing the Gram matrix $J^T J \in \mathbb{R}^{4374 \times 4374}$ of the $35$-cut real linearization gives exact nullity $57 = 7 \cdot 3^2 - 6$ (smallest nonzero eigenvalue $0.100315$ vs. zero block $\le 7.85 \times 10^{-15}$), matching Lemma 2. Furthermore, exact bit-sliced Gaussian elimination over $\mathbb{F}_5$ on the integer Jacobian $J_{\mathbb{Z}} \in \mathbb{Z}^{25515 \times 4374}$ reaches exact rank $4317 / 4374$ at cut $34/35$ (reproducible via `python3 -B submission/verify.py --check-ame73-f5`), certifying $\dim_{\mathbb{R}} \ker(J_{\mathbb{Z}}) \le 4374 - 4317 = 57 = \dim_{\mathbb{R}} T_{|\psi_{7,3}\rangle}(U(3)^7 \cdot |\psi_{7,3}\rangle)$ with zero floating-point error and rigorously proving strict local isolation of $|\psi_{7,3}\rangle$ in $\mathfrak{M}_{7,3}$.

---

## 6. Updated Open-Frontier Table for $|\mathfrak{M}_{N,d}|$

| $N \setminus d$ | $2$ | $3$ | $4$ | $5$ | $6$ | $7$ |
|---|---|---|---|---|---|---|
| **$2$** | $1$ | $1$ | $1$ | $1$ | $1$ | $1$ |
| **$3$** | $1$ | $\infty$ | $\infty$ | $\infty$ | $\infty$ | $\infty$ |
| **$4$** | $0$ | $1$ | $\infty$ | $\infty$ | $\infty$ | $\infty$ |
| **$5$** | $\infty$ | $\infty$ | $\infty$ | $\infty$ | $\infty$ | $\infty$ |
| **$6$** | $1$ | **Open** ($\ge 6$; $6$ exact isolated orbits) | $\infty$ | $\infty$ | **$\infty$ (Thm. 2, NEW)** | $\infty$ |
| **$7$** | $0$ | **Open** (isolated orbit; $120$ LC orbits) | **$\infty$ (Thm. 1, NEW)** | **$\infty$ (Thm. 1, NEW)** | $\infty$ (Pandya 2026) | $\infty$ |

---

## References (All Opened Directly)

1. G. Rajchel-Mieldzioć, R. Bistroń, A. Rico, A. Lakshminarayan, and K. Życzkowski, *Absolutely maximally entangled pure states of multipartite quantum systems*, Rep. Prog. Phys. **89**, 057601 (2026), https://arxiv.org/abs/2508.04777 (v3, Section XI Open Problem T5).
2. N. Ramadas and A. Lakshminarayan, *Local unitary equivalence of absolutely maximally entangled states constructed from orthogonal arrays*, J. Phys. A: Math. Theor. **58**, 125301 (2025), https://arxiv.org/abs/2411.04096 (Table 1).
3. S. A. Rather, N. Ramadas, V. Kodiyalam, and A. Lakshminarayan, *Absolutely maximally entangled state equivalence and the construction of infinite quantum solutions to the problem of 36 officers of Euler*, Phys. Rev. A **108**, 032412 (2023), https://arxiv.org/abs/2212.06737 (v2, Theorem 1).
4. I. Tan, *Classification of five-qubit absolutely maximally entangled states*, https://arxiv.org/abs/2507.02185 (v4).
5. I. Tan, *Transversal gates of the ((3,3,2)) qutrit code and local symmetries of the absolutely maximally entangled state of four qutrits*, https://arxiv.org/abs/2601.19677 (v2, Section 3).
6. P. Pandya, *Absolutely maximally entangled states in composite dimensions beyond product constructions*, https://arxiv.org/abs/2612.00509 (v1, Section V).
7. F. Huber and M. Grassl, *Quantum Codes of Maximal Distance and Highly Entangled Subspaces*, Quantum **4**, 284 (2020), https://arxiv.org/abs/1907.07733 (v2).
8. E. M. Rains, *Quantum codes of minimum distance two*, IEEE Trans. Inf. Theory **45**, 266–271 (1999), https://arxiv.org/abs/quant-ph/9704043 (v1).
9. Physics Commons Issue #3592 (`PC-90408`) and companion repository (`verify.py`), https://github.com/QingyunQian/OpenProblemHunter/tree/62a219af45446a1de3716ceedf1ac01a5f3207eb/proposals/finite-nontrivial-lu-moduli-ame-states.
