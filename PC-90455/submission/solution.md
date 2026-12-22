# Exact Upper Bound $R_9 < 0.647$ for Nine Cylinders Touching a Unit Ball (PC-90455)

## 1. Main Theorem and Summary of Results

Let $R_9$ denote the supremum (attained maximum) of common radii $r > 0$ for which nine closed infinite circular cylinders of radius $r$ with pairwise disjoint interiors can simultaneously touch the closed unit ball $B^3 \subset \mathbb{R}^3$ externally. Physics Commons problem **PC-90455** (Issue `#3599`) asks whether $R_9 \ge \omega_8$, where
$$\omega_8 = \frac{\sin(\pi/8)}{1 - \sin(\pi/8)} \approx 0.619914404422$$
is the common radius of eight parallel cylinders arranged around a regular octagon. The question is equivalent to Conjecture 13.1 of Matić, Radoičić, and Spomer [1], which predicts $R_9 < \omega_8$.

Prior to this work, the best known bounds were
$$0.611963 < R_9 < 0.726,$$
combining the proposer's exact integer-quaternion nine-cylinder witness ($R_9 > 0.611963074$) [3] with Glazyrin's spherical-quadrilateral upper bound $R_9 < 0.726$ [2, Theorem 1].

**Theorem 1 (Certified Upper Bound).**
$$R_9 < \frac{647}{1000} = 0.647.$$
Equivalently, at normalized line-separation threshold $\tau = \frac{2r}{1+r} = \frac{1294}{1647}$ ($\tau^2 = \frac{1674436}{2712609} \approx 0.6172788$), at most eight tangent lines $L_i = p_i + \mathbb{R} v_i$ ($p_i, v_i \in S^2$, $p_i \cdot v_i = 0$) can satisfy $\operatorname{dist}(L_i, L_j) \ge \tau$ for all $i \ne j$.

This reduces the published upper bound by $0.079$, eliminates **$74.47\%$** of the upper gap above the eight-ring threshold $\omega_8$ (from $0.106086$ down to $0.027086$), and narrows the total open bracket $(0.611963, 0.726)$ by **$69.28\%$** to
$$0.611963 < R_9 < 0.647.$$

**What is proved vs. what remains open:**
- **Proved rigorously (100% exact integer/rational machine verification):** $R_9 < \frac{647}{1000} = 0.647$. No floating-point arithmetic is used in the verification.
- **Still open:** Conjecture 13.1 ($R_9 < \omega_8 \approx 0.6199144$) remains open in the narrowed window $0.611963 < R_9 < 0.647$ (specifically whether $R_9$ lies in $[\omega_8, 0.647)$ or below $\omega_8$).
- **Finite-degree two-point harmonic SDP observations (numerical):** Evaluating the sampled two-point Lovász theta harmonic SDP on $\mathrm{SO}(3)$ at $r = \omega_8$ across finite truncation degrees $L = 4, 6, 8, 10$ gives the finite-degree numerical observations $1 + T^*(\tau_8, L) = 11.70838, 9.38601, 9.32603, 9.31962$. Empirical extrapolation from $L \le 10$ suggests a limiting value near $\approx 9.318 > 9$ at $r = \omega_8$ and an estimated limiting two-point radius near $\approx 0.646$ (near our certified bound $R_9 < 0.647$); we emphasize that these are finite-degree numerical observations and empirical extrapolations rather than a rigorous all-degree obstruction proof.
- **Global lower-bound evidence (computational finding):** Across $81{,}936$ GPU optimization trajectories (smooth-min, hinge loss, and noisy Langevin/simulated annealing) plus $12$ exact parallel-bundle partition families, no nine-cylinder packing exceeds the proposer's $C_2$-symmetric 21-contact basin ($d_{\min}^2 = 0.576501247142$, $R = 0.611963077174$), which we verify numerically to be a second-order rigid strict local maximum modulo $\mathrm{SO}(3)$.

---

## 2. Proof of Theorem 1 ($R_9 < 647/1000$)

Our proof uses the two-point harmonic bound on $\mathrm{SO}(3)$ (de Oliveira Filho–Spomer–Vallentin, presented in the exact polynomial form of Matić–Radoičić–Spomer [1, Sections 7–12]) at harmonic truncation degree $L = 9$ and sum-of-squares multiplier exponent $k = 1$ (total homogeneous degree $2(L+k) = 20$ in quaternion variables $q = (q_0, q_1, q_2, q_3)$). Every algebraic step is verified from first principles in exact integer/rational arithmetic by `verify.py` using `cert_r0647.json.gz`.

### 2.1 Reduction to Tangent Lines and Quaternions

By [1, Lemma 2.1 and Lemma 2.3], scaling a packing of $N$ non-overlapping cylinders of radius $r$ tangent to the unit ball by $(1+r)^{-1}$ yields $N$ unit-sphere tangent lines $L_i = p_i + \mathbb{R} v_i$ ($p_i, v_i \in S^2$, $p_i \cdot v_i = 0$) with pairwise line distances $\operatorname{dist}(L_i, L_j) \ge \tau = \frac{2r}{1+r}$. Fixing the reference line $\ell_0 = e_3 + \mathbb{R} e_1$, each tangent line is $g_i \cdot \ell_0$ for some $g_i \in \mathrm{SO}(3)$, and non-overlap requires $g_i^{-1} g_j \in \mathrm{Dom}(\tau) := \{g \in \mathrm{SO}(3) : \operatorname{dist}(\ell_0, g \cdot \ell_0) \ge \tau\}$ for all $i \ne j$.

For $q = (q_0, q_1, q_2, q_3) \in \mathbb{R}^4 \setminus \{0\}$, let $|q|^2 = q_0^2 + q_1^2 + q_2^2 + q_3^2$ and let $R(q) \in \mathbb{Z}[q]^{3\times 3}$ be the quadratic rotation matrix of [1, Section 8.1]:
$$R(q) = \begin{pmatrix}
q_0^2+q_1^2-q_2^2-q_3^2 & 2(q_1 q_2 - q_0 q_3) & 2(q_1 q_3 + q_0 q_2) \\
2(q_1 q_2 + q_0 q_3) & q_0^2-q_1^2+q_2^2-q_3^2 & 2(q_2 q_3 - q_0 q_1) \\
2(q_1 q_3 - q_0 q_2) & 2(q_2 q_3 + q_0 q_1) & q_0^2-q_1^2-q_2^2+q_3^2
\end{pmatrix}.$$
Check 1 of `verify.py` verifies directly in $\mathbb{Z}[q]$ and $\mathbb{Z}[p,q]$ that:
1. $R(q)^\top R(q) = |q|^4 I_3$, $\det R(q) = |q|^6$, and $R(p * q) = R(p) R(q)$ for the Hamilton product $p * q$; hence $q \mapsto |q|^{-2} R(q)$ maps $\mathbb{R}^4 \setminus \{0\}$ surjectively onto $\mathrm{SO}(3)$ (two-to-one on $S^3$).
2. Writing $g = |q|^{-2} R(q)$, the three safe-zone polynomial identities of [1, Lemma 8.3] hold identically:
   $$\|e_1 \times g e_1\|^2 = \frac{4(q_0^2+q_1^2)(q_2^2+q_3^2)}{|q|^4}, \qquad
   (g e_3 - e_3) \cdot (e_1 \times g e_1) = \frac{-4 q_1 q_2}{|q|^2},$$
   $$\|(g e_3 - e_3) \times e_1\|^2 = \frac{4\bigl[(q_2 q_3 - q_0 q_1)^2 + (q_1^2 + q_2^2)^2\bigr]}{|q|^4}.$$

For $\tau^2 = \frac{A}{B} = \frac{1674436}{2712609}$ (corresponding to $r = \frac{647}{1000}$ and $\tau = \frac{1294}{1647}$), define the homogeneous quartic polynomials
$$Q_{\mathrm{h},\mathbb{Q}}(q) = 4 q_1^2 q_2^2 - \frac{A}{B}(q_0^2+q_1^2)(q_2^2+q_3^2), \qquad
U_{\mathrm{h},\mathbb{Q}}(q) = 4\bigl[(q_2 q_3 - q_0 q_1)^2 + (q_1^2 + q_2^2)^2\bigr] - \frac{A}{B}(|q|^2)^2.$$
By [1, Theorem 8.4], for every $q \in \mathbb{R}^4 \setminus \{0\}$,
$$|q|^{-2} R(q) \in \mathrm{Dom}(\tau) \iff Q_{\mathrm{h},\mathbb{Q}}(q) \ge 0 \ \text{ and } \ U_{\mathrm{h},\mathbb{Q}}(q) \ge 0.$$
This characterization covers both skew lines (where $Q_{\mathrm{h},\mathbb{Q}} \ge 0 \implies U_{\mathrm{h},\mathbb{Q}} \ge 0$) and parallel or antiparallel lines (where $(q_0^2+q_1^2)(q_2^2+q_3^2) = 0$, $Q_{\mathrm{h},\mathbb{Q}} = 0$, and $U_{\mathrm{h},\mathbb{Q}} \ge 0$ is exact).

### 2.2 Exact Integer Harmonic Representations and Fischer Orthogonality

For each degree $\ell \in \{1, \dots, 9\}$, let $\mathcal{H}_\ell \subset \mathbb{R}[x,y,z]$ be the $(2\ell+1)$-dimensional space of homogeneous harmonic polynomials of degree $\ell$, equipped with the **Fischer inner product**
$$\langle f, h \rangle_F = \sum_{\alpha_1+\alpha_2+\alpha_3=\ell} \alpha_1! \alpha_2! \alpha_3! \, f_\alpha h_\alpha.$$
**Lemma (O(3)-invariance of $\langle \cdot, \cdot \rangle_F$).** For every $g \in \mathrm{O}(3)$ and homogeneous degree-$\ell$ polynomials $f, h$, letting $(g \cdot f)(x) = f(g^\top x)$, we have $\langle g \cdot f, g \cdot h \rangle_F = \langle f, h \rangle_F$.

*Proof.* Linear forms raised to the $\ell$-th power, $p_u(x) = (u \cdot x)^\ell$ ($u \in \mathbb{R}^3$), span $\mathbb{R}[x,y,z]_\ell$, and a direct multinomial expansion gives $\langle p_u, p_v \rangle_F = \ell! (u \cdot v)^\ell$. Since $(g \cdot p_u)(x) = (u \cdot g^\top x)^\ell = (gu \cdot x)^\ell = p_{gu}(x)$ and $gu \cdot gv = u \cdot v$, bilinearity yields the claim. $\square$

For each $\ell = 1, \dots, 9$, Check 2 of `verify.py` constructs $2\ell+1$ explicit integer solid harmonics $f_{\ell,1}, \dots, f_{\ell,2\ell+1} \in \mathbb{Z}[x,y,z]$ (split into even-$m$ cosine, even-$m$ sine, odd-$m$ cosine, and odd-$m$ sine subspaces) and verifies in exact integer arithmetic that:
1. Every $f_{\ell,a}$ is homogeneous of degree $\ell$ and satisfies $\Delta f_{\ell,a} = 0$ identically;
2. $\langle f_{\ell,a}, f_{\ell,b} \rangle_F = w^\ell_a \delta_{ab}$ with positive integer weights $w^\ell_a > 0$ for all $1 \le a, b \le 2\ell+1$;
3. For every $1 \le b \le 2\ell+1$, the rotated polynomial $f_{\ell,b}(R(q)^\top x)$ equals $\sum_{a=1}^{2\ell+1} \frac{U^\ell_{ab}(q)}{w^\ell_a} f_{\ell,a}(x)$ identically in $\mathbb{Q}[x,y,z,q]$, where $U^\ell_{ab}(q) = \langle f_{\ell,a}(x), f_{\ell,b}(R(q)^\top x) \rangle_F \in \mathbb{Z}[q]$ is homogeneous of degree $2\ell$.

Setting $D_\ell = \operatorname{diag}(w^\ell_1, \dots, w^\ell_{2\ell+1})$ and $T^\ell_{\mathrm{h}}(q)_{ab} = U^\ell_{ab}(q) / w^\ell_a$, it follows immediately from $R(p*q) = R(p)R(q)$ and the $\mathrm{O}(3)$-invariance of $\langle \cdot, \cdot \rangle_F$ that $T^\ell(g) := |q|^{-2\ell} T^\ell_{\mathrm{h}}(q)$ is a well-defined matrix representation of $\mathrm{SO}(3)$ satisfying $T^\ell(g_1 g_2) = T^\ell(g_1) T^\ell(g_2)$ and $T^\ell(g)^\top D_\ell T^\ell(g) = D_\ell$. Moreover, $(D_\ell T^\ell_{\mathrm{h}}(q))_{ab} = U^\ell_{ab}(q)$.

### 2.3 Two-Point Bound and Exact Symmetry-Reduced Certificate

Let $\widetilde C_\ell \in \mathbb{Q}^{(2\ell+1)\times(2\ell+1)}$ ($\ell = 1, \dots, L$) be symmetric positive semidefinite matrices. Since the stabilizer of the unoriented reference line $\ell_0 = e_3 + \mathbb{R} e_1$ in $\mathrm{O}(3)$ contains the $180^\circ$ rotation $R_z(\pi)$ and reflection $\sigma_y : (x,y,z) \mapsto (x,-y,z)$, we take $\widetilde C_\ell$ to be block-diagonal with nonzero PSD blocks only on the even-$m$ cosine subspace ($\widetilde C_{\ell,+}$) and the even-$m$ sine subspace ($\widetilde C_{\ell,-}$), and identically zero on all odd-$m$ rows and columns. Specifically, each block is stored via exact integers $\widehat C_{\ell,\pm} \in \mathbb{Z}^{d \times d}$, power-of-two diagonal scalings $M_i = 2^{b_i}$, and global scale $S_C = 2^{40}$, defining
$$(\widetilde C_{\ell,\pm})_{ij} = \frac{(\widehat C_{\ell,\pm})_{ij}}{S_C M_i M_j} \in \mathbb{Q}.$$
Because $\widetilde C_{\ell,\pm}$ is congruent to $\widehat C_{\ell,\pm}$ via the positive diagonal matrix $\operatorname{diag}(1/(M_i \sqrt{S_C}))$, we have $\widetilde C_\ell \succeq 0 \iff \widehat C_{\ell,\pm} \succeq 0$.

Define the homogeneous degree-$2L$ polynomial
$$P(q) = \sum_{\ell=1}^{L} (|q|^2)^{L-\ell} \operatorname{tr}\!\bigl(\widetilde C_\ell D_\ell T^\ell_{\mathrm{h}}(q)\bigr) = \sum_{\ell=1}^{L} (|q|^2)^{L-\ell} \sum_{\pm} \sum_{i,j} (\widetilde C_{\ell,\pm})_{ij} U^{\ell,\pm}_{ji}(q),$$
and $G(q) = -(|q|^2)^L - P(q)$. For any non-overlapping configuration $g_1, \dots, g_N \in \mathrm{SO}(3)$ at separation $\tau$, setting $S_\ell = \sum_{i=1}^N T^\ell(g_i)$ and using $T^\ell(g_i^{-1} g_j) = D_\ell^{-1} T^\ell(g_i)^\top D_\ell T^\ell(g_j)$ gives
$$0 \le \sum_{\ell=1}^{L} \operatorname{tr}\!\bigl(\widetilde C_\ell S_\ell^\top D_\ell S_\ell\bigr) = \sum_{i=1}^N \sum_{j=1}^N \sum_{\ell=1}^{L} \operatorname{tr}\!\bigl(\widetilde C_\ell D_\ell T^\ell(g_i^{-1} g_j)\bigr) = N T^* + \sum_{i \ne j} \frac{P(q_{ij})}{(|q_{ij}|^2)^L},$$
where $T^* = \sum_{\ell=1}^L \operatorname{tr}(\widetilde C_\ell D_\ell) = \sum_{\ell,\pm} \sum_i w^\ell_i (\widetilde C_{\ell,\pm})_{ii}$ and $q_{ij} \in S^3$ represents $g_i^{-1} g_j \in \mathrm{Dom}(\tau)$. If $G(q) \ge 0$ for all $q \in \mathcal{K}(\tau) := \{q \ne 0 : Q_{\mathrm{h},\mathbb{Q}}(q) \ge 0,\; U_{\mathrm{h},\mathbb{Q}}(q) \ge 0\}$, then $P(q_{ij}) / (|q_{ij}|^2)^L \le -1$ for every $i \ne j$, whence
$$0 \le N T^* - N(N-1) \implies N \le 1 + \lfloor T^* \rfloor.$$

### 2.4 Exact Sum-of-Squares Positivstellensatz and Integer PSD Witnesses

To prove $G(q) \ge 0$ on $\mathcal{K}(\tau)$ algebraically, our certificate provides $16$ symmetric positive semidefinite integer matrices (4 blocks per multiplier $a \in \{0, 1, 2, 3\}$, block-diagonalized by the four $V_4$-characters $\chi(e) = ((e_2+e_3)\bmod 2, (e_1+e_3)\bmod 2)$ on monomials of degrees $10, 8, 8, 6$) with exact positive denominators $d_{a,\chi}$, defining four exact sums of squares $\sigma_0, \sigma_1, \sigma_2, \sigma_3$ of degrees $20, 16, 16, 12$.

`verify.py` verifies all four required certificate checks in pure Python integer/rational arithmetic (zero floating-point operations):
1. **PSD certification of all 33 blocks** (17 harmonic blocks $\widehat C_{\ell,\pm}$ + 16 SOS Gram blocks $\widehat \Sigma_a^{(\chi)}$): For each integer symmetric matrix $\widehat M$, the certificate supplies a positive integer $K$ and an upper-triangular integer matrix $W$ such that $E = K^2 \widehat M - W^\top W$ satisfies $E_{ii} \ge \sum_{j \ne i} |E_{ij}|$ for every row $i$. By Gershgorin's circle theorem / [1, Lemma 11.1 and Proposition 11.2], $E \succeq 0$, hence $K^2 \widehat M = E + W^\top W \succeq 0$, proving $\widehat M \succeq 0$ exactly.
2. **Exact trace bound:**
   $$T^* = \frac{590102752353474319985}{73786976294838206464} = \frac{590102752353474319985}{2^{66}} \approx 7.997383576141 < 8,$$
   with exact gap $8 - T^* \approx 0.002616423859 > 0$. Thus $N_{\max}(\tau) \le 1 + \lfloor T^* \rfloor = 8$.
3. **Exact degree-20 polynomial identity:**
   $$(|q|^2)^1 G(q) = \sigma_0(q) + \sigma_1(q) U_{\mathrm{h},\mathbb{Q}}(q) + \sigma_2(q) Q_{\mathrm{h},\mathbb{Q}}(q) + \sigma_3(q) U_{\mathrm{h},\mathbb{Q}}(q) Q_{\mathrm{h},\mathbb{Q}}(q)$$
   holds identically in $\mathbb{Q}[q_0, q_1, q_2, q_3]$ across all $\binom{23}{3} = 1771$ degree-20 monomials ($286$ nonzero all-even monomials and $1485$ identically zero monomials) with exact zero residual. Hence for every $q \in \mathcal{K}(\tau)$, $(|q|^2) G(q) \ge 0$, so $G(q) \ge 0$.
4. **Conclusion:** No nine non-overlapping cylinders of radius $r = \frac{647}{1000} = 0.647$ can touch the unit ball. Since $R_9$ is attained by compactness of the configuration space [1, Corollary 2.8; 2, Section 1], it follows strictly that $R_9 < \frac{647}{1000} = 0.647$. $\square$

---

## 3. Structural Findings Beyond Theorem 1

### 3.1 Finite-Degree Numerical Observations for the Two-Point Harmonic SDP at $r = \omega_8$

Using a cutting-plane SDP over $57{,}214$ sampled points in $\mathrm{Dom}(\tau_8)$ (interior, skew boundary, and parallel/antiparallel boundary), we obtained the following finite-degree numerical observations for the unrelaxed two-point Lovász theta SDP value $1 + T^*(\tau_8, L)$ at the eight-ring target $r = \omega_8 \approx 0.619914404$:

| Harmonic degree $L$ | Symmetry-reduced SDP vars | Sampled $1 + T^*(\tau_8, L)$ at $r = \omega_8$ |
|---:|---:|---:|
| 4 | 18 | $11.70838$ |
| 6 | 43 | $9.38601$ |
| 8 | 84 | $9.32603$ |
| 10 | 145 | $9.31962$ |

These values are finite-degree numerical observations on the sampled point set. Empirical extrapolation of the $L = 4, 6, 8, 10$ sequence suggests a limiting value near $\approx 9.318 > 9.0$ at $r = \omega_8$, and sweeping radii at $L = 8, 9$ finds the sampled $1 + T^*$ crossing $9$ near $r \approx 0.6468$ (extrapolating to an estimated limiting radius near $\approx 0.646$, close to our certified bound $R_9 < 0.647$). We do **not** claim a rigorous all-degree obstruction or proved $L \to \infty$ threshold; proving a lower bound on $\lim_{L\to\infty}(1 + T^*(\tau_8, L))$ remains open.

### 3.2 Large-Scale Lower-Bound Exploration and Local Rigidity Audit

To test whether Conjecture 13.1 could instead be refuted by a nine-cylinder construction, we ran $81{,}936$ parallel trajectories in `float64` on GPU across three distinct optimization regimes:
1. $16{,}384$ annealed smooth-min ($\beta: 10 \to 10^4$) trajectories from Haar-uniform, perturbed proposer, perturbed 8-ring+1, perturbed 9-ring, and symmetry-structured (`3+3+3`, `4+4+1`, `C_2`) initializations;
2. $32{,}784$ hinge-loss trajectories $\sum_{i<j} \max(0, T - d_{ij}^2)^2$ directly targeting $T \in \{0.578, 0.580, 0.583, 0.586, 0.592, 0.605\}$;
3. $32{,}768$ noisy Langevin / simulated-annealing trajectories;
plus dedicated exact-parallel-distance SLSQP searches over $12$ parallel-bundle partitions (`(9,)`, `(8,1)`, `(7,2)`, `(6,3)`, `(5,4)`, `(5,2,2)`, `(4,4,1)`, `(4,3,2)`, etc.).

No trajectory exceeded the proposer's $C_2$-symmetric 21-contact basin ($d_{\min}^2 = 0.576501247142$, $R = 0.611963077174$; second-best distinct basin at $d_{\min}^2 = 0.569235$, $R = 0.605751$). First- and second-order KKT analysis of the top basin confirms:
- All $21$ active-contact Lagrange multipliers are strictly positive ($\lambda_{\min} = 0.025123$, $\lambda_{\max} = 0.095977$);
- The constraint Jacobian has rank $20$ in the $27$-dimensional tangent space of $\mathrm{SO}(3)^9$ (leaving $3$ global $\mathrm{SO}(3)$ modes plus $4$ infinitesimal flex modes);
- Restricting the Lagrangian Hessian to the $7$-dimensional nullspace yields four strictly negative eigenvalues ($-98.03, -59.62, -0.200, -0.126$) alongside the three zero global-rotation modes, establishing numerical second-order rigidity of this local maximum.

---

## 4. Verification and Reproduction

The verification requires **Python 3.9+ standard library only** (zero third-party packages, zero network access, zero floating-point arithmetic in proof steps). From `submission/`:

```sh
python3 -B -I -W error verify.py
```

Expected runtime: ~12 seconds on a single CPU core. Expected final verdict line:

```json
{"problem": "PC-90455", "valid": true, "claim": "improvement of the published record", "bound_proved": "R_9 < 647/1000 = 0.647000", "previous_upper_bound": "R_9 < 0.726 (Glazyrin, arXiv:2611.00251v1)", "L": 9, "k": 1, "exact_1_plus_T_star_approx": 8.997383576141, "N_max_bound": 8, "psd_blocks_verified": 33, "sos_monomials_verified": 286}
```

### File Checksums (SHA-256)
- `verify.py`: `e7fb784c15161f9cdaa0cd9062f7f098ae8e10c1e3d3f172b23b79c28bb2db7b`
- `cert_r0647.json.gz`: `f13c46494e6a37e72333db885d8255fccf5d4512fa816fff779fd3e0b67a31b2`

---

## 5. References

1. Ivan Matić, Radoš Radoičić, and Andreas Spomer, *Insertion and expansion of cylinders around the unit ball*, arXiv:2610.13972v2 (revised 14 October 2026), https://arxiv.org/abs/2610.13972v2.
2. Alexey Glazyrin, *Upper bounds for packings of cylinders around the unit sphere*, arXiv:2611.00251v1 (30 October 2026), https://arxiv.org/abs/2611.00251v1.
3. Huai-Ming Yu, *Physics Commons PC-90455 / Issue #3599 supporting materials*, https://github.com/hmyuuu/OP/tree/main/research/OP-0005-nine-cylinders-unit-ball and https://github.com/OpenRSI-Foundation/physics-commons/issues/3599.
