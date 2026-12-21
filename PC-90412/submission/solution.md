# PC-90412: Exact Rational Coupled Three-Copy SDP Bounds, Weight-Enumerator Exclusions, Barrier Theorem, and Impure Bloch Ceiling for $((7, K, 2))_2$ Quantum Codes

## Executive Summary

We investigate the open dichotomy $K_{\max}^{(2)}(7, 2) \in \{24, 25\}$ for unrestricted seven-qubit distance-two quantum error-detecting codes $((7, K, 2))_2$ on $(\mathbb{C}^2)^{\otimes 7}$. While the full binary question of whether a $((7, 25, 2))_2$ code exists remains open, we establish **four rigorously certified exact-rational theorems** (all machine-checked in `~15.7 s` with `python3 -B -I -W error verify.py` using only Python 3 standard-library integer and `fractions.Fraction` arithmetic, with zero floating-point tolerances) together with **numerical observations** (specific higher-copy SDP tests and a calibrated 2,560-start GPU Stiefel-manifold search):

1. **Theorem 1 (Exact Analytic Impure Bloch-Norm Ceiling — independent confirmation of Xiang):** For *any* general (possibly impure, nonadditive, non-CWS, qubit-asymmetric) $((7, K, 2))_2$ code with single-qubit Bloch norms $r_j = \|c^{(j)}\|_2 \in [0, 1]$ ($j \in \{0, \dots, 6\}$),
   $$(3K - 16)\sum_{j=0}^{6} r_j^2 + \frac{2}{K}(A_2 + A_3) + \frac{1}{K}(A_4 + A_5) + \frac{32}{K} S_0 = 80 - 3K.$$
   In particular, every general $((7, 25, 2))_2$ code must satisfy $\sum_{j=0}^{6} r_j^2 \le \frac{5}{59} \approx 0.084746$ and $\max_j r_j \le \sqrt{5/59} \approx 0.291111$ (and every general $((7, 26, 2))_2$ code must satisfy $\sum_{j=0}^{6} r_j^2 \le \frac{1}{31}$). This identity and these Bloch-norm bounds overlap with and independently confirm the concurrent results of Xiang (`doi:10.5281/zenodo.25004278` / `aiXiv:2612.03139`, Proposition 2.2; `aiXiv:2612.07093` v2, Lemma 2.2). Combined with the one-qubit isospectrality theorem of accepted Physics Commons #3922 (Qian & Yu), the $K = 25$ bound further yields the uniform per-qubit ceiling $r_j \le \sqrt{5/413} \approx 0.110029$.
2. **Theorem 2 (Sharpened Continuous-Parameter Pure Coupled Three-Copy Upper Bound & Pure $K = 26$ Check):** Using the zero-$\sqrt{3}$ rational diagonal congruence $D_{ii} = 3^{i/2}$ (concurrently introduced in Xiang, `doi:10.5281/zenodo.25004278` / `aiXiv:2612.03139`, Section 3) of the $(\mathrm{SU}(2)^{\otimes 7} \rtimes S_7) \times S_3$ Terwilliger algebra coupled to the single-qubit partial-trace complement $Q'_0 = I_{64} - 2\operatorname{Tr}_0(P)$ (Xiang, Section 4, Lemma 4.1), we construct exact rational dual SDP certificates (`36` PSD blocks verified via exact `fractions.Fraction` symmetric $LDL^T$, exact zero dual residual across all `49` pure $S_3$-orbits) proving:
   - **Theorem 2a (independent pure $K = 26$ confirmation):** No pure $((7, 26, 2))_2$ code exists (`dual_val` $= 1.230320 \times 10^{-4} > 0$), independently confirming the pure subcase of Xiang's unconditional general $K = 26$ exclusion (`doi:10.5281/zenodo.25004278`, Theorem 1.1 and Theorem 4.2(a));
   - **Theorem 2b (sharpened continuous-parameter pure 3-copy ceiling):** In the continuous coupled three-copy relaxation,
     $$K_{\max,\mathrm{pure}}^{(2)}(7, 2) < \frac{51553}{2000} = 25.7765,$$
     strictly sharpening the pure three-copy ceiling $25.7772$ reported in Xiang (`doi:10.5281/zenodo.25004278`, Section 4). In addition to exact infeasibility at $K_0 = 51553/2000$ (`dual_val` $= 3.276115 \times 10^{-8} > 0$), we prove infeasibility across the entire continuous interval $K \in [51553/2000, 32)$ by factoring the dual residual at $s_0 = 24894/51553$ ($s = 64/K - 2$) and verifying $R_0(s)/(s - s_0) \ge 492/10^9$ and $R_w(s)/((s - s_0) N_w) \ge (1235 - 198 w)/10^9$ ($w = 2, \dots, 7$), yielding an exact sign contradiction for all $s < s_0$ via normalization and $B_1(P) = 0$.
3. **Theorem 3 (Quantitative Exact-Rational Weight-Enumerator Bounds for Pure $((7, 25, 2))_2$ Codes):** Every pure $((7, 25, 2))_2$ code must obey all three exact rational bounds:
   $$A_7(P) \ge \frac{181761}{128} = 1420.0078125 > 1420, \qquad A_6(P) \le \frac{725759}{640} = 1133.9984375 < 1134, \qquad S_0(P) \le \frac{14}{5} = 2.80.$$
   While the single extremal Rains shadow-LP pure enumerator $A_{\mathrm{LP}} = (625, 0, 0, 0, 0, 0, 1225, 1350)$ ($S_0 = 125/32$) is already ruled out at the two-copy complement level by Xiang (`doi:10.5281/zenodo.25102014` / `hexagon:2612.01318v1`, Lemma 1(b), which yields $B_1(Q') = -21/2 < 0$), Theorem 3 provides strictly stronger quantitative three-copy constraints valid across *all* pure $((7, 25, 2))_2$ weight enumerators.
4. **Theorem 4 (Exact Rational $K = 25$ Finite Barrier Witness for the 163-Block Coupled Three-Copy System):** We exhibit an explicit rational orbit vector $x^* \in \mathbb{Q}^{49}$ satisfying all **$15$ exact projector/Knill–Laflamme equalities** to exact $0$, all **$27$ exact shadow and MacWilliams LP inequalities** $\ge 0$, and all **$163$ exact rational PSD blocks** spanning the nine listed coupled three-copy operator families
   $$\big\{\Gamma(P),\ \Gamma(Q'_0),\ \Gamma^c(P),\ \Gamma^c(Q'_0),\ \Gamma(I-P),\ \Gamma(S_Q),\ \Gamma(7(I-P)-S_Q),\ \Gamma(\Pi_{0,s}),\ \Gamma(I_{64}-\Pi_{0,s})\big\}$$
   via exact `fractions.Fraction` symmetric $LDL^T$. Consequently, no semidefinite program formed exclusively from these $15$ equalities, $27$ linear inequalities, and $163$ PSD blocks can exclude a pure $((7, 25, 2))_2$ code. (This finite barrier conclusion is scoped strictly to the stated 49-orbit system and complements the degree-4/8 and coupled degree-6 barriers of Xiang, `aiXiv:2612.07093` v2, and the marginal-isospectrality / local-symmetry results of accepted #3922.)

**Separately, as non-certified numerical diagnostics:** (i) specific larger numerical SDP tests—654-block 1+6 Schur–Weyl blocks, 2-qubit and 3-qubit partial-trace compressions, and a specific paired four-copy quartic $(Y, G)$ SDP—remained numerically feasible at $K = 25$ in Clarabel; (ii) a calibrated 2,560-start GPU Stiefel-manifold search recovers exact $((7, 24, 2))_2$ codes in $20.7\%$ (pure) and $22.7\%$ (impure) of random starts (including a pure $((7, 24, 2))_2$ code with non-Rains weight enumerator $A = (576, 0, 0, 24, 80, 64, 880, 1448)$, $S_0 = 0$), yet finds **0 / 2,560** solutions at $K = 25$ across five search regimes, hitting a uniform loss floor $\mathcal{L}_{\mathrm{impure}} \approx 2.483\text{--}2.485$ with Bloch norms collapsing below $6 \times 10^{-4}$.

---

## 1. Preliminaries and Notation

Let $\mathcal{P}_n = \{I, X, Y, Z\}^{\otimes n}$ be the $n$-qubit Pauli group modulo phases, and let $P = P^\dagger = P^2$ be a rank-$K$ orthogonal projector on $(\mathbb{C}^2)^{\otimes n}$ representing a $((n, K, 2))_2$ quantum error-detecting code. Define the real Pauli traces $p_E := \operatorname{Tr}(PE)$ for $E \in \mathcal{P}_n$, the Shor–Laflamme weight enumerators
$$A_w(P) := \sum_{\operatorname{wt}(E) = w} p_E^2, \qquad B_w(P) := \frac{1}{2^n} \sum_{j=0}^{n} K_w(j; n)\, A_j(P) = \sum_{\operatorname{wt}(E) = w} \operatorname{Tr}(P E P E),$$
where $K_w(j; n) = \sum_{r=0}^{\min(w, j)} (-1)^r 3^{w-r} \binom{j}{r}\binom{n-j}{w-r}$ is the quaternary Krawtchouk polynomial, and the Rains shadow enumerator
$$S_w(P) := \frac{1}{2^n} \sum_{j=0}^{n} (-1)^j K_w(j; n)\, A_j(P) \ge 0.$$
By idempotency $P^2 = P$, $\sum_{w=0}^{n} A_w(P) = 2^n K$ and $A_0(P) = K^2$.

The distance-two Knill–Laflamme (KL) conditions state that for every weight-one Pauli $E \in \mathcal{P}_n$ ($\operatorname{wt}(E) = 1$), $P E P = c_E P$ for a real scalar $c_E = p_E / K$. On qubit $j \in \{0, \dots, n-1\}$, the three scalars $(c_{X_j}, c_{Y_j}, c_{Z_j}) \in \mathbb{R}^3$ form the single-qubit Bloch vector $c^{(j)}$ of the maximally mixed code state $P/K$, with squared Euclidean norm
$$r_j^2 := c_{X_j}^2 + c_{Y_j}^2 + c_{Z_j}^2 \in [0, 1], \qquad \sum_{j=0}^{n-1} r_j^2 = \frac{A_1(P)}{K^2}.$$
Moreover, $P E P = c_E P$ implies $\operatorname{Tr}(P E P E) = c_E^2 \operatorname{Tr}(P) = p_E^2 / K$, so summing over all $3n$ weight-one Paulis yields the exact Shor–Laflamme relation
$$B_1(P) = \frac{1}{K} A_1(P). \tag{1}$$
A code is **pure** if $c_E = 0$ for all weight-one $E$, equivalently $A_1(P) = B_1(P) = 0$.

---

## 2. Proof of Theorem 1: Exact Analytic Impure Bloch-Norm Ceiling

**Theorem 1.** *Let $P$ be any general (possibly impure, nonadditive, non-CWS, qubit-asymmetric) $((7, K, 2))_2$ code projector with single-qubit Bloch norms $r_0, \dots, r_6$. Then*
$$(3K - 16)\sum_{j=0}^{6} r_j^2 + \frac{2}{K}(A_2(P) + A_3(P)) + \frac{1}{K}(A_4(P) + A_5(P)) + \frac{32}{K} S_0(P) = 80 - 3K. \tag{2}$$
*Consequently, since $A_w(P) \ge 0$ and $S_0(P) \ge 0$:*
- *For $K = 25$: $\sum_{j=0}^{6} r_j^2 \le \frac{5}{59} \approx 0.0847458$, hence $\max_{0 \le j \le 6} r_j \le \sqrt{5/59} \approx 0.291111$.*
- *For $K = 26$: $\sum_{j=0}^{6} r_j^2 \le \frac{1}{31} \approx 0.0322581$, hence $\max_{0 \le j \le 6} r_j \le \sqrt{1/31} \approx 0.179605$.*

**Proof.** At $n = 7$, $K_1(w; 7) = 21 - 4w$, so the three exact linear identities
$$\sum_{w=0}^{7} A_w = 128 K, \qquad \sum_{w=0}^{7} (21 - 4w) A_w = 128 B_1 = \frac{128}{K} A_1, \qquad \sum_{w=0}^{7} (-1)^w A_w = 128 S_0$$
hold for every $((7, K, 2))_2$ projector $P$. Taking the linear combination $5 \cdot (\text{first}) + 1 \cdot (\text{second}) - 2 \cdot (\text{third})$ gives the weight-$w$ coefficient
$$c_w := 5 + (21 - 4w) - 2(-1)^w = (24, 24, 16, 16, 8, 8, 0, 0) \quad \text{for } w = 0, 1, \dots, 7.$$
In particular $c_6 = c_7 = 0$, eliminating $A_6$ and $A_7$ exactly:
$$24 A_0 + 24 A_1 + 16(A_2 + A_3) + 8(A_4 + A_5) = 640 K + \frac{128}{K} A_1 - 256 S_0.$$
Substituting $A_0 = K^2$ and moving $\frac{128}{K} A_1$ and $-256 S_0$ to the left-hand side yields
$$\frac{24 K - 128}{K} A_1 + 16(A_2 + A_3) + 8(A_4 + A_5) + 256 S_0 = 8 K(80 - 3K).$$
Substituting $A_1 = K^2 \sum_{j=0}^6 r_j^2$ and dividing both sides by $8 K > 0$ gives (2). Since $A_2, A_3, A_4, A_5, S_0 \ge 0$ (Rains's shadow inequality) and $3K - 16 > 0$ for $K \ge 6$, dropping the nonnegative terms yields $\sum_{j=0}^{6} r_j^2 \le \frac{80 - 3K}{3K - 16}$, which evaluates to $\frac{5}{59}$ at $K = 25$ and $\frac{1}{31}$ at $K = 26$. $\square$

*(Verified symbolically and arithmetically in `verify.py`, Check 2.)*

**Attribution and relation to concurrent work.** Equation (2) and its Bloch-norm consequences overlap with and independently confirm the concurrent results of C. Xiang: `doi:10.5281/zenodo.25004278` (`aiXiv:2612.03139`, Proposition 2.2) derives $K^2(80 - 3K) \ge (3K - 16) A_1(P)$ and $\sum_{j=1}^7 r_j^2 \le 1/31$ at $K = 26$, and `aiXiv:2612.07093` v2 (Lemma 2.2, Eqs. (2.2)–(2.3)) states the equivalent normalized shadow-slack identity $5C - 24 = (24 - C)A_1 + 16(A_2 + A_3) + 8(A_4 + A_5) + 2S$ ($C = 128/K$) and $\sum_{j=1}^7 r_j^2 \le 5/59$ at $K = 25$. Furthermore, accepted Physics Commons submission **#3922** (Qian & Yu) proves that every $((7, 25, 2))_2$ code has isospectral one-qubit marginals ($r_0 = \dots = r_6$), which combined with $\sum_{j=0}^6 r_j^2 \le 5/59$ immediately strengthens the single-qubit bound to $r_j \le \sqrt{5/413} \approx 0.110029$ for every qubit.

---

## 3. Exact Rational Zero-$\sqrt{3}$ Coupled Three-Copy Terwilliger Framework

### 3.1 Single-Qubit Partial-Trace Complement and Derived Projectors for Pure Codes

Let $P$ be a **pure** $((7, K, 2))_2$ projector ($P E P = 0$ for all $\operatorname{wt}(E) = 1$). Writing $P = \frac{1}{2}(I_j \otimes R_j + \sum_{a \in \{X, Y, Z\}} \sigma_a^{(j)} \otimes T_{j,a})$ on qubit $j \in \{0, \dots, 6\}$ with $R_j = 2 \operatorname{Tr}_j(P)$ and $T_{j,a} = 2\operatorname{Tr}_j(\sigma_a^{(j)} P)$ acting on the remaining $6$ qubits, expanding $P^2 = P$ and $P \sigma_a^{(j)} P = 0$ ($a \in \{X, Y, Z\}$) yields:
1. $R_j^2 = R_j$ and $\operatorname{Tr}(R_j) = 2K$: thus $R_j = 2\operatorname{Tr}_j(P)$ is a rank-$2K$ orthogonal projector on $(\mathbb{C}^2)^{\otimes 6}$, and its complement
   $$Q'_j := I_{64} - 2\operatorname{Tr}_j(P)$$
   is a rank-$r_Q$ orthogonal projector with $r_Q := 64 - 2K$ satisfying $(I_j \otimes Q'_j) P = 0$.
   Its Pauli traces on the $6$ complementary qubits are determined linearly by $P$:
   $$\operatorname{Tr}(Q'_j E) = \begin{cases} 64 - 2K & E = I^{\otimes 6}, \\ -2\, \operatorname{Tr}(P (I_j \otimes E)) & E \ne I^{\otimes 6}. \end{cases} \tag{3}$$
2. The operators $\{T_{j,X}, T_{j,Y}, T_{j,Z}\}$ satisfy the $3$-generator Clifford algebra on $\operatorname{Im}(R_j)$, $T_{j,a} T_{j,b} + T_{j,b} T_{j,a} = 2\delta_{ab} R_j$. Consequently, for every unit Bloch vector $s \in S^2$, the $6$-qubit slice
   $$\Pi_{j, s} := \operatorname{Tr}_j\big((I_j + s \cdot \vec{\sigma}_j) P\big) = \frac{1}{2}(R_j + s \cdot \vec{T}_j)$$
   is a rank-$K$ orthogonal projector ($\Pi_{j,s}^2 = \Pi_{j,s}$, $\operatorname{Tr}(\Pi_{j,s}) = K$), and $I_{64} - \Pi_{j,s}$ is a rank-$(64 - K)$ projector.
3. Summing over all $7$ qubits yields the $S_7$-symmetric positive semidefinite operators
   $$S_Q := \sum_{j=0}^{6} (I_j \otimes Q'_j) \succeq 0, \qquad S'_Q := 7(I_{128} - P) - S_Q = \sum_{j=0}^{6} \big(I_{128} - P - I_j \otimes Q'_j\big) \succeq 0,$$
   since $I_j \otimes Q'_j$ and $P$ are orthogonal projectors so $I_j \otimes Q'_j \preceq I_{128} - P$ for each $j$. For any $7$-qubit Pauli $E$ of weight $w \ge 1$, exactly $7 - w$ qubits carry $I$ in $E$, giving the exact linear Pauli-trace identity
   $$\operatorname{Tr}(S_Q E) = \begin{cases} 7(128 - 4K) = 896 - 28K & w = 0, \\ -4(7 - w)\, \operatorname{Tr}(P E) & w \ge 1. \end{cases} \tag{4}$$

### 3.2 Three-Copy Pauli-Gram Matrices and Exact Rational Congruence

Following Anglès Munné and Huber (`arXiv:2408.10323`, `arXiv:2603.19901v1`), for any positive semidefinite $n$-qubit operator $O \succeq 0$ with Pauli traces $o_E = \operatorname{Tr}(O E)$, define the $4^n \times 4^n$ three-copy Pauli-Gram matrix $\Gamma(O)$ and its signed complement $\Gamma^c(O)$ indexed by $E_a, E_b \in \mathcal{P}_n$:
$$\Gamma(O)_{a,b} := \begin{cases} \eta(a, b)\, o_{E_a} o_{E_b} o_{E_{a \oplus b}} & \text{if } [E_a, E_b] = 0, \\ 0 & \text{if } \{E_a, E_b\} = 0, \end{cases} \qquad \Gamma^c(O)_{a,b} := o_I\, o_{E_{a \oplus b}}^2 - \Gamma(O)_{a,b},$$
where $E_a E_b = \eta(a, b) E_{a \oplus b}$ ($\eta(a,b) \in \{\pm 1\}$ when $[E_a, E_b] = 0$). Both $\Gamma(O) \succeq 0$ and $\Gamma^c(O) \succeq 0$ hold for every $O \succeq 0$ (since $\Gamma(O)$ is the compression of $O^{\otimes 3}$ to the symmetric Pauli-triple operators and $\Gamma^c(O) = (o_I \sum_c o_c^2 |c\rangle\langle c| \text{ in Fourier}) - \Gamma(O)$ corresponds to $O \otimes (O_2 - O_3)$ positivity; we also independently verified $\Gamma(O) \succeq 0$ and $\Gamma^c(O) \succeq 0$ on the full $1024 \times 1024$ Pauli-Gram matrices of $((5, 6, 2))_2$ and exact rational Rains $((7, 24, 2))_2$).

Averaging $\Gamma(P)$ over $\mathrm{SU}(2)^{\otimes 7} \rtimes S_7$ projects it into the quaternary Terwilliger algebra $\mathcal{T}_7$ spanned by $4$-tuples $(i, j, t, p)$ with $i = \operatorname{wt}(E_a)$, $j = \operatorname{wt}(E_b)$, $t = |\operatorname{supp}(E_a) \cap \operatorname{supp}(E_b)|$, $p = |\{q : (E_a)_q = (E_b)_q \ne I\}|$, $k := \operatorname{wt}(E_a E_b) = i + j - t - p$, and $t - p$ even (commuting pairs). Because $\eta(a,b)\, p_a p_b p_{a \oplus b}$ is invariant under $S_3$ permutations of $(E_a, E_b, E_a E_b)$ and vanishes whenever any weight equals $1$ (purity), all averaged three-copy moments depend on just **$N = 49$ canonical $S_3$-orbit variables** $x_o$ indexed by $(\operatorname{sorted}(i, j, k), t - p)$ with $1 \notin \{i, j, k\}$ and $x_0 = K^3$.

In the standard Terwilliger block decomposition (`arXiv:2408.10323`, Section III), the $(a, k)$-block entry $\alpha(i, j, t, p; a, k)$ contains an irrational factor $3^{(i+j)/2 - t}$. Observing that $3^{(i+j)/2 - t} = 3^{i/2} \cdot 3^{-t} \cdot 3^{j/2}$, we apply the strictly positive diagonal congruence $D_{ii} = 3^{i/2}$ to every block (concurrently introduced for GST Terwilliger blocks in Xiang, `doi:10.5281/zenodo.25004278` / `aiXiv:2612.03139`, Section 3; see also Section 4 and Lemma 4.1 there for coupling the single-qubit partial-trace complement $Q'_j$ to three-copy moments):
$$\widetilde{M}_{a,k}(x) := D^{-1} M_{a,k}(x) D^{-1}, \qquad \widetilde{\alpha}(i, j, t, p; a, k) := \frac{\beta_{i-a, j-a, k-a}^{n-a, t-a}}{3^t} \sum_{g=0}^{p} (-1)^{a-g} \binom{a}{g}\binom{t-a}{p-g} 2^{t-a-p+g} \in \mathbb{Q}. \tag{5}$$
Because $D \succ 0$ is real diagonal, $\widetilde{M}_{a,k}(x) \succeq 0 \iff M_{a,k}(x) \succeq 0$, while **every single coefficient of every equality, linear inequality, and PSD block matrix lies strictly in $\mathbb{Q}$**, enabling exact zero-float `fractions.Fraction` $LDL^T$ certification.

Crucially, by (3), (4), and averaging $\Gamma(\Pi_{0,s})$ over the six coordinate Bloch directions $s \in \{\pm X, \pm Y, \pm Z\}$ (which eliminates all odd powers of $\sigma_a^{(0)}$), the symmetrized Terwilliger orbit variables of **all nine operator families** ($P$, $Q'_0$, $\Gamma^c(P)$, $\Gamma^c(Q'_0)$, $I-P$, $S_Q$, $S'_Q = 7(I-P)-S_Q$, $\Pi_{0,s}$, and $I_{64}-\Pi_{0,s}$) are **exact rational linear functions of the same $49$ orbit variables $x \in \mathbb{R}^{49}$**:
- For $Q'_0$ on $6$ qubits: $x_{Q'_0}(0,0,0,0) = \frac{r_Q^3}{K^3} x_0$; $x_{Q'_0}(w,0,0,0) = \frac{4 r_Q}{K} x_{(0,w,w),0}$; $x_{Q'_0}(i,j,t,p) = -8 x_{\mathrm{orb}(i,j,t,p)}$ when $i, j, k \ge 2$.
- For $\Pi_{0,s}$ averaged over $s \in \{\pm X, \pm Y, \pm Z\}$ on $6$ qubits:
  $$x_{\Pi}(i, j, t, p) = x(i, j, t, p) + x(i, j+1, t, p) + x(i+1, j, t, p) + x(i+1, j+1, t+1, p+1), \tag{6}$$
  since on qubit $0$ each of the three cross-terms $(I, \sigma, \sigma)$, $(\sigma, I, \sigma)$, $(\sigma, \sigma, I)$ sums over $\sigma \in \{X, Y, Z\}$ with average weight $\frac{1}{3} \cdot 3 = 1$.
- For any linear combination $O = a I + b P + c S_Q$ on $7$ qubits: $o_I = 128 a + K b + (896 - 28K) c$ and $o_E = (b - 4(7 - w)c) p_E$ for $\operatorname{wt}(E) = w \ge 2$.

Every one of these linear maps and all $163$ block matrices were independently cross-checked directly against the explicit integer Rains $((7, 24, 2))_2$ isometry (all $15$ equalities exact $0$, all $27$ LP rows $\ge 0$, all $163$ blocks exact `Fraction` $LDL^T$ PSD) and the full $1024 \times 1024$ Pauli-Gram matrices of $((5, 6, 2))_2$ (max error $\le 5.7 \times 10^{-14}$).

---

## 4. Exact Rational Dual Certificates (Theorems 2 and 3)

For any pure $((7, K, 2))_2$ code, the $49$-variable orbit vector $x \in \mathbb{R}^{49}$ satisfies the $15$ exact rational linear equalities $A_{\mathrm{eq}} x = b_{\mathrm{eq}}$ encoding:
- Normalization $x_0 = K^3$ ($1$ row),
- Idempotency $P^2 = P$ for weights $k \in \{0, 2, 3, 4, 5, 6, 7\}$ ($7$ rows),
- Pure KL condition $B_1(P) = 0$ ($1$ row),
- Complement idempotency $(Q'_0)^2 = Q'_0$ on $6$ qubits for $k \in \{0, 2, 3, 4, 5, 6\}$ ($6$ rows),

together with the $36$ congruent Terwilliger PSD constraints $\widetilde{M}_b(x) = \sum_{o=0}^{48} x_o F_{b,o} \succeq 0$ ($20$ blocks for $P$ on $n = 7$ and $16$ blocks for $Q'_0$ on $n = 6$, weight-$1$ rows/columns removed).

**Dual Soundness Principle.** Suppose $(y \in \mathbb{Q}^{m}, \{Y_b \in \mathbb{Q}^{d_b \times d_b}\}_{b=1}^{36})$ satisfies:
1. $Y_b = Y_b^T$ and $Y_b \succeq 0$ (verified by exact rational symmetric $LDL^T$ with all pivots $\ge 0$ and zero off-diagonal columns under any zero pivot);
2. For every orbit $o \in \{0, \dots, 48\}$,
   $$\sum_{e=1}^{m} y_e (A_{\mathrm{eq}})_{e,o} + \sum_{b=1}^{36} \langle Y_b, F_{b,o} \rangle = c_o \quad \text{(exact rational equality)}.$$
Then for **every** feasible primal orbit vector $x \in \mathbb{R}^{49}$, taking the inner product with $x$ yields
$$c^T x = y^T b_{\mathrm{eq}} + \sum_{b=1}^{36} \langle Y_b, \widetilde{M}_b(x) \rangle \ge y^T b_{\mathrm{eq}},$$
since $\langle Y_b, \widetilde{M}_b(x) \rangle \ge 0$ for PSD matrices.
- When $c = 0$ and $y^T b_{\mathrm{eq}} > 0$, we obtain the contradiction $0 \ge y^T b_{\mathrm{eq}} > 0$, proving **unconditional infeasibility** of the primal system.
- When $c^T x = f(x)$ (e.g., $A_7(P)$, $-A_6(P)$, or $-S_0(P)$), we obtain the **rigorous exact inequality** $f(x) \ge y^T b_{\mathrm{eq}}$.

Using interior-point solutions from Clarabel followed by exact rational QR-pivoted / weighted-Gram projection in `fractions.Fraction`, we obtain five exact rational certificates stored in `submission/certificates.json` and independently verified by `submission/verify.py`:

| Theorem / Certificate | Target $K$ | Certified Exact Rational Statement | Exact Dual Margin ($y^T b_{\mathrm{eq}}$) | Min Exact $LDL^T$ Pivot |
|---|---:|---|---:|---:|
| **Thm. 2a** (`dual_pure_K26`) | $26$ | No pure $((7, 26, 2))_2$ code exists | $+1.230320 \times 10^{-4} > 0$ | $1.450 \times 10^{-8}$ |
| **Thm. 2b** (`dual_pure_K25_7765`) | $\frac{51553}{2000} = 25.7765$ | $K_{\max,\mathrm{pure}}^{(2)}(7, 2) < \frac{51553}{2000} = 25.7765$ (beats $25.7772$) | $+3.276115 \times 10^{-8} > 0$ | $7.805 \times 10^{-9}$ |
| **Thm. 3a** (`dual_K25_A7_ge_1420`) | $25$ | $A_7(P) \ge \frac{181761}{128} = 1420.0078125 > 1420$ | $\frac{181761}{128}$ | $1.297 \times 10^{-2}$ |
| **Thm. 3b** (`dual_K25_A6_le_1134`) | $25$ | $A_6(P) \le \frac{725759}{640} = 1133.9984375 < 1134$ | $-\frac{725759}{640}$ | $2.594 \times 10^{-3}$ |
| **Thm. 3c** (`dual_K25_S0_le_14_5`) | $25$ | $S_0(P) \le \frac{14}{5} = 2.80$ | $-\frac{14}{5}$ | $5.728 \times 10^{-4}$ |

**Theorem 2b (Continuous-Parameter Pure Coupled Three-Copy Exclusion for All Real $K \ge \frac{51553}{2000}$).** *No feasible primal orbit vector $x \in \mathbb{R}^{49}$ exists for the pure coupled $(P, Q'_0)$ three-copy SDP at any real $K \in \left[\frac{51553}{2000}, 32\right)$. Combined with Rains's bound $K \le \frac{80}{3} < 32$ (Theorem 1), every pure $((7, K, 2))_2$ code satisfies $K < \frac{51553}{2000} = 25.7765$.*

**Proof.** Reparameterize the continuous coupled $(P, Q'_0)$ system by $s := \frac{64}{K} - 2 = \frac{r_Q}{K} > 0$, so $K \in \left[\frac{51553}{2000}, 32\right)$ corresponds to $s \in (0, s_0]$ with $s_0 := \frac{64}{51553/2000} - 2 = \frac{24894}{51553}$. Keep the dual multipliers $(y_{\mathrm{eq}}, \{Y_b\}_{b=1}^{36})$ of the exact rational certificate `dual_pure_K25_7765` fixed (with $Y_b \succeq 0$ for all $36$ blocks and normalization multiplier $y_{\mathrm{eq},0} > 0$, specifically $y_{\mathrm{eq},0} \approx 1.912878 \times 10^{-12} \in \mathbb{Q}_{>0}$), and let
$$R(s) := A_{\mathrm{eq}}(s)^T y_{\mathrm{eq}} + \sum_{b=1}^{36} \langle Y_b, F_b(s) \rangle \in \mathbb{Q}[s]^{49}$$
be its dual residual vector evaluated at parameter $s$. By construction of `dual_pure_K25_7765`, $R(s_0) = 0$ identically, which already contradicts $y_{\mathrm{eq},0} K_0^3 > 0$ at $s = s_0$ ($K = K_0 = 51553/2000$).

Now suppose $x \in \mathbb{R}^{49}$ is any feasible primal orbit vector at some $s \in (0, s_0)$ (so $K \in (K_0, 32)$ and $s - s_0 < 0$). Dotting $R(s)$ with $x$ and using $A_{\mathrm{eq}}(s) x = b_{\mathrm{eq}}(K)$ (where only the normalization row $e = 0$ has nonzero right-hand side $K^3$) together with $\langle Y_b, \widetilde{M}_b(s; x) \rangle \ge 0$ gives
$$R(s)^T x = y_{\mathrm{eq},0} K^3 + \sum_{b=1}^{36} \langle Y_b, \widetilde{M}_b(s; x) \rangle \ge y_{\mathrm{eq},0} K^3 > 0. \tag{7}$$
On the other hand, inspect how $s = r_Q / K$ enters $A_{\mathrm{eq}}(s)$ and $F_b(s)$:
1. On all $42$ non-two-copy orbits ($i, j, k \ge 2$), every coefficient in $A_{\mathrm{eq}}(s)$ and $F_b(s)$ is constant (independent of $s$; in particular `map_Q_coeff` equals $-8$). Since $R_o(s_0) = 0$, we have $R_o(s) \equiv 0$ identically for all $42$ non-two-copy orbits and all $s \in \mathbb{R}$.
2. On the weight-$0$ orbit $o_0 = ((0,0,0),0)$, the coefficients of $A_{\mathrm{eq}}(s)$ and $F_b(s)$ are polynomials of degree at most $3$ in $s$ (entering via $s^3$ in $Q'_0$ blocks and $2(s+2)$ in $P^2=P$, noting $e = 9$ is not in `eq_indices`). Factoring out $(s - s_0)$ yields an exact rational quadratic $R_0(s) = (s - s_0) q_0(s)$ where $q_0(s) = a s^2 + b s + c$ satisfies (checked in exact `Fraction` arithmetic in `verify.py`, Check 4b):
   $$a > 0, \qquad b > 0, \qquad c = q_0(0) \approx 4.983334 \times 10^{-7} \ge \frac{492}{10^9},$$
   and even the global minimum $c - b^2/(4a) \approx 4.9675 \times 10^{-7}$ over all $s \in \mathbb{R}$ exceeds $\frac{492}{10^9}$. Hence
   $$\frac{R_0(s)}{s - s_0} = q_0(s) \ge \frac{492}{10^9} \qquad \text{for all } s \in (0, s_0).$$
3. On each weight-$w$ two-copy orbit $o_w = ((0,w,w),0)$ ($w \in \{2, 3, 4, 5, 6, 7\}$), every $s$-dependent coefficient in $A_{\mathrm{eq}}(s)$ and $F_b(s)$ is strictly affine in $s$ (via $4s$ in $Q'_0$ blocks, $-2(s+2)$ in $P^2=P$, and $-4(s+2)$ in $(Q'_0)^2 = Q'_0$), so $R_w(s) = c_{1,w} (s - s_0)$ is exactly linear in $(s - s_0)$. Letting $N_w := 3^w \binom{7}{w} = \gamma_{q4}(7, w, 0, 0, 0)$, exact `Fraction` evaluation verifies for every $w \in \{2, \dots, 7\}$:
   $$\frac{R_w(s)}{(s - s_0) N_w} = \frac{c_{1,w}}{N_w} \ge \frac{1235 - 198 w}{10^9}.$$
   (Specifically, the exact rational ratios $c_{1,w}/N_w$ are approximately $8.5236, 7.8838, 4.6155, 2.4669, 4.5755, -1.4906 \times 10^{-7}$ against the respective lower bounds $8.39, 6.41, 4.43, 2.45, 0.47, -1.51 \times 10^{-7}$.)

Recall that $x_0 = K^3 = K A_0$ and $N_w x_{o_w} = K A_w \ge 0$ for $w \in \{2, \dots, 7\}$ (with $A_1 = 0$ by purity). Note also the exact algebraic decomposition
$$1235 - 198 w = \frac{391}{2} + \frac{99}{2}(21 - 4w).$$
Applying normalization ($\sum_{w=2}^7 A_w = 128 K - A_0 = 128 K - K^2$) and purity $B_1(P) = 0$ ($\sum_{w=2}^7 (21 - 4w) A_w = -21 A_0 = -21 K^2$), we obtain
$$\begin{aligned}
\frac{R(s)^T x}{K(s - s_0)}
&= \frac{R_0(s)}{s - s_0} A_0 + \sum_{w=2}^{7} \frac{R_w(s)}{(s - s_0) N_w} A_w \\
&\ge \frac{1}{10^9}\left[492 A_0 + \sum_{w=2}^{7} (1235 - 198 w) A_w\right] \\
&= \frac{1}{10^9}\left[492 K^2 + \frac{391}{2}(128 K - K^2) + \frac{99}{2}(-21 K^2)\right] \\
&= \frac{K(25024 - 743 K)}{10^9}.
\end{aligned}$$
For every $K \in (K_0, 32)$, $25024 - 743 K > 25024 - 743 \cdot 32 = 1248 > 0$. Since $K > 0$ and $s - s_0 < 0$, multiplying by $K(s - s_0) < 0$ reverses the inequality and yields
$$R(s)^T x \le \frac{K^2(25024 - 743 K)}{10^9}(s - s_0) < 0,$$
directly contradicting (7). Thus no feasible primal point exists for any real $K \in \left[\frac{51553}{2000}, 32\right)$. $\square$

*(All polynomial coefficients, linear-factor checks, inequalities, and the exact identity $492 K^2 + \sum_{w=2}^7 (1235 - 198 w) A_w = K(25024 - 743 K)$ are independently verified in exact `fractions.Fraction` arithmetic in `verify.py`, Check 4b.)*

**Remark on Theorem 3 and the earlier two-copy complement exclusion of the Rains shadow-LP face.** The unique weight-$\{0, 6, 7\}$ pure shadow-LP enumerator at $K = 25$ is $A_{\mathrm{LP}} = (625, 0, 0, 0, 0, 0, 1225, 1350)$, which satisfies $\sum A_w = 3200 = 128 \cdot 25$, $B_1(P) = 0$, and $S_0(P) = 125/32 = 3.90625$. As already established at the two-copy complement level by Xiang (`doi:10.5281/zenodo.25102014` / `hexagon:2612.01318v1`, Lemma 1(b)), evaluating the averaged single-qubit complement enumerator $A_0(Q') = (64 - 2K)^2 = 196$, $A_w(Q') = \frac{4(7-w)}{7} A_w(P)$ ($A_6(Q') = 700$, $A_1 = \dots = A_5 = 0$) yields $B_1(Q') = \frac{1}{64}(18\cdot 196 - 6\cdot 700) = -\frac{21}{2} < 0$, immediately ruling out $A_{\mathrm{LP}}$ without three-copy constraints. Theorem 3 goes strictly beyond ruling out this single extremal vector by certifying uniform three-copy quantitative bounds ($A_7(P) \ge 181761/128 > 1420$, $A_6(P) \le 725759/640 < 1134$, $S_0(P) \le 14/5 = 2.80$) valid for *every* pure $((7, 25, 2))_2$ code (and verified to exclude $A_{\mathrm{LP}}$ on all three inequalities simultaneously).

---

## 5. Exact Rational $K = 25$ Coupled Three-Copy Barrier (Theorem 4)

A natural question is whether enriching the pure $K = 25$ coupled three-copy Terwilliger SDP with additional derived positive semidefinite operators ($\Gamma^c(P)$, $\Gamma^c(Q'_0)$, $I - P$, the global complement sum $S_Q$ and $S'_Q = 7(I-P)-S_Q$, or the $6$-qubit Bloch-sliced rank-$25$ projectors $\Pi_{0,s}$ and $I_{64} - \Pi_{0,s}$) or with all $27$ shadow and MacWilliams LP inequalities can exclude $K = 25$.

**Theorem 4 (Finite Barrier Witness for the 163-Block Coupled Three-Copy SDP at $K = 25$).** *There exists an explicit rational orbit vector $x^* \in \mathbb{Q}^{49}$ (stored in `submission/certificates.json` under `primal_barrier_K25`) satisfying:*
1. *All $15$ exact projector and pure KL linear equalities ($x_0 = 25^3$, $P^2 = P$, $B_1(P) = 0$, $(Q'_0)^2 = Q'_0$) with exact residual $0$;*
2. *All $27$ exact Rains shadow and MacWilliams linear inequalities ($S_j(P) \ge 0$, $K B_j(P) - A_j(P) \ge 0$, $S_j(Q'_0) \ge 0$, $r_Q B_j(Q'_0) - A_j(Q'_0) \ge 0$);*
3. *Exact positive semidefiniteness $\widetilde{M}_b(x^*) \succeq 0$ (verified via exact `fractions.Fraction` symmetric $LDL^T$) across all **$163$ coupled three-copy Terwilliger PSD blocks** spanning the nine stated operator families:*
   - $\Gamma(P)$ ($20$ blocks), $\Gamma(Q'_0)$ ($16$ blocks),
   - $\Gamma^c(P)$ ($19$ blocks), $\Gamma^c(Q'_0)$ ($15$ blocks),
   - $\Gamma(I - P)$ ($20$ blocks), $\Gamma(S_Q)$ ($20$ blocks), $\Gamma(7(I-P) - S_Q)$ ($20$ blocks),
   - $\Gamma(\Pi_{0,s})$ ($17$ blocks), $\Gamma(I_{64} - \Pi_{0,s})$ ($16$ blocks).

*Consequently, no semidefinite program constructed solely from these $15$ equalities, $27$ linear inequalities, and $163$ PSD blocks can refute the existence of a pure $((7, 25, 2))_2$ code.*

**Scope of Theorem 4.** This exact barrier conclusion applies strictly to the stated 49-orbit system ($15$ equalities, $27$ LP rows, and $163$ PSD blocks across the nine listed operator families). It does not rule out stronger relaxations incorporating additional constraints outside this system (such as higher-degree moment hierarchies, site-resolved or repeated-axis constraints, or discrete spectral integrality). For comparison with concurrent barrier results, Xiang (`aiXiv:2612.07093` v2, Theorems 1 and 3) constructs exact rational $K = 25$ witnesses for degree-4 projector / degree-8 encoding SOS systems and coupled degree-6 relaxations while simultaneously exhibiting an active degree-6 cut on a biased chord (Proposition 11.2).

**Structural note on exact rational feasibility.** Purity ($B_1(P) = 0$) combined with $\Gamma(P) \succeq 0$ forces exact rational structural nullvectors in three blocks of $\widetilde{M}(x)$: $[(21 - 4w) 3^w]$ in `P_0_0`, $[3^w]$ in `P_0_1`, and $[3^w]$ in `P_1_1` (in addition to the $P^2 = P$ and $(Q'_0)^2 = Q'_0$ nullvectors). Enforcing these four extra exact rational nullspace equalities (`19` independent equalities, `30` free orbit coordinates) and maximizing the interior margin on the orthogonal complement yields a strictly interior point that rounds cleanly at denominator $D_p = 10^6$ to $x^* \in \mathbb{Q}^{49}$ with weight enumerator
$$A(x^*) \approx (625.0,\ 0.0,\ 5.2436,\ 4.8148,\ 25.1856,\ 78.8849,\ 946.1960,\ 1514.6751), \qquad S_0(x^*) \approx 0.025394,$$
which visibly satisfies $A_7(x^*) > 1420$, $A_6(x^*) < 1134$, and $S_0(x^*) < 2.80$.

---

## 6. Non-Certified Numerical Diagnostics (Clearly Separated from Theorems 1–4)

The following results are **numerical diagnostics** rather than exact-rational proofs, and are reported strictly as evidence informing future attacks on $K = 25$:

1. **Exact Numerical 3-Copy Breakpoint & Higher-Order SDP Tests:**
   - Bisecting the pure coupled $(P, Q'_0)$ three-copy SDP gives $K_{\text{3-copy}}^* \in [25.7756567, 25.7756592]$ (Clarabel).
   - Adding the specific tested extensions—the 654-block $1+6$ coupled Schur–Weyl relaxation for $(P, R_0, I_0 \otimes Q'_0, \tilde{P}, I_0 \otimes \tilde{Q}'_0)^{\otimes 3}$, $2$-qubit ($5$-qubit) and $3$-qubit ($4$-qubit) partial-trace compressions, and the specific paired four-copy quartic SDP in $(Y_{ab} = p_a^2 p_b^2, G_{ab} = p_a p_b \operatorname{Tr}(P E_a P E_b))$ with $W(P) - Y(P)/K^2 \succeq 0$ and $W(Q'_0) - Y(Q'_0)/r_Q^2 \succeq 0$—all remained numerically feasible at $K = 25$ in Clarabel (with the tested paired four-copy SDP remaining feasible up to $K = 25.60$, interior margin $t^* = -9.45 \times 10^{-12}$, `status = optimal`).
   - These are strictly numerical feasibility observations for the specific SDP formulations tested above; they do not establish a barrier for all three-copy or four-copy SDP hierarchies, nor do they rule out stronger cuts within higher-dimensional three-copy, four-copy, or degree-six relaxations (cf. Xiang, `aiXiv:2612.07093` v2, Proposition 11.2).

2. **Calibrated 2,560-Start GPU Stiefel-Manifold Search for $((7, 25, 2))_2$ Codes:**
   - We minimized the exact KL objective $\mathcal{L}_{\mathrm{impure}}(V) = \sum_{\operatorname{wt}(E)=1} \|V^\dagger E V - \frac{\operatorname{Tr}(V^\dagger E V)}{K} I_K\|_F^2$ (and $\mathcal{L}_{\mathrm{pure}}(V)$) over $128 \times K$ complex isometries $V^\dagger V = I_K$ using batched complex64 Adam on an NVIDIA H20-3e GPU followed by double-precision (`complex128`) CPU L-BFGS polishing.
   - **Calibration at $K = 24$:**
     - Pure random complex starts: **53 / 256 (20.7%)** converged to exact $((7, 24, 2))_2$ codes (polished `kl_loss = 2.296e-16`, `max_kl = 5.941e-10`).
     - Impure random complex starts: **58 / 256 (22.7%)** converged to exact $((7, 24, 2))_2$ codes (`kl_loss = 7.305e-17`, `max_kl = 2.870e-10`; all Bloch norms converged to $0$).
     - Inspecting one recovered pure $((7, 24, 2))_2$ solution revealed exact $2\operatorname{Tr}_q(P)$ eigenvalues ($16$ zeros, $48$ ones on every qubit) with a non-Rains-lift weight enumerator $A \approx (576, 0, 0, 24, 80, 64, 880, 1448)$, $S_0 = 0$ (distinct from Rains's Lemma 5 code $(576, 0, 0, 0, 192, 0, 768, 1536)$, $S_0 = 6$).
   - **Search at $K = 25$ (5 regimes, 2,560 total starts — 0 hits):**
     - Pure random complex ($512$ starts): 0 hits; best L-BFGS `kl_loss = 2.485`, `max_kl = 6.15e-2`.
     - Unrestricted impure random complex ($512$ starts): 0 hits; best L-BFGS `kl_loss = 2.483`, `max_kl = 6.91e-2`; all 7 Bloch norms collapsed to $< 6 \times 10^{-4}$.
     - Warm-starts from Rains's $((7, 24, 2))_2$ plus $1$ random orthogonal vector, jointly optimized ($512$ starts): 0 hits; best `kl_loss = 2.484`, `max_kl = 6.65e-2`.
     - Seeded fixed Bloch-norm profiles (1-, 2-, 3-, 7-qubit and random targets, then free impure polish; $512$ starts): 0 hits; best `kl_loss = 2.485`.
     - Real orthogonal $O(128)$ starts followed by complex polish ($512$ starts): 0 hits; best `kl_loss = 2.485`.
   - At the persistent $K = 25$ numerical floor (`kl_loss = 2.485517`), every qubit $q$ has $14 = 64 - 2\cdot 25$ near-zero eigenvalues of $2\operatorname{Tr}_q(P)$, while $3$ qubits peak at $\lambda_{\max} \approx 1.1335$ and $4$ qubits peak at $\lambda_{\max} \approx 1.4177$ (reflecting $\mathcal{L}_{\mathrm{pure}}(P) = \frac{1}{2}\sum_{q=0}^6 \sum_r \lambda_r^{(q)}(\lambda_r^{(q)} - 1)$). While non-exhaustive, the stark contrast between $20.7\text{--}22.7\%$ recovery at $K = 24$ and $0 / 2560$ recovery at $K = 25$ (with a uniform positive floor $\approx 2.483$) is consistent with the conjecture $K_{\max}^{(2)}(7, 2) = 24$.

---

## 7. Comparison with Concurrent Literature, Accepted #3922, and Open Parts Remaining

### 7.1 Attribution and Additional Quantitative Contributions

| Result | Concurrent Literature / Accepted #3922 | Additional Quantitative Contribution Here |
|---|---|---|
| **Theorem 1** (Bloch identity & ceilings $\sum r_j^2 \le 5/59$ at $K=25$, $\le 1/31$ at $K=26$) | Overlaps with Xiang (`doi:10.5281/zenodo.25004278` / `aiXiv:2612.03139`, Prop. 2.2; `aiXiv:2612.07093` v2, Lemma 2.2). Combined with accepted #3922 (isospectral one-qubit marginals), implies $r_j \le \sqrt{5/413}$. | Independent exact-rational verification included in the self-contained stdlib verifier. |
| **Zero-$\sqrt{3}$ congruence & Theorem 2a** (pure $K = 26$) | Overlaps with Xiang (`doi:10.5281/zenodo.25004278`, Thm. 1.1 & Secs. 3–4), which unconditionally excludes *general* (impure) $K = 26$ and introduces $D_i = 3^{-i/2}$ and $Q'_j$. | Independent compact pure $K = 26$ dual certificate (`dual_pure_K26`). |
| **Theorem 2b** (continuous pure bound $K_{\max,\mathrm{pure}}^{(2)}(7, 2) < 51553/2000 = 25.7765$) | Xiang (`doi:10.5281/zenodo.25004278`, Sec. 4) reports the pure coupled 3-copy ceiling $25.7772$. | Strictly sharpens the certified pure 3-copy ceiling to $51553/2000 = 25.7765$ with an explicit continuous-parameter exact-rational factoring proof over all real $K \in [51553/2000, 32)$. |
| **Theorem 3** (pure $K=25$ enumerator bounds $A_7 \ge 181761/128$, $A_6 \le 725759/640$, $S_0 \le 14/5$) | Xiang (`doi:10.5281/zenodo.25102014` / `hexagon:2612.01318v1`, Lemma 1(b)) already rules out the single extremal Rains-LP vector $A_{\mathrm{LP}}$ via $B_1(Q') = -21/2 < 0$; #3922 restricts local symmetries and proves marginal isospectrality. | Certifies uniform exact-rational three-copy quantitative bounds on $A_7(P)$, $A_6(P)$, and $S_0(P)$ holding for *every* pure $((7, 25, 2))_2$ code. |
| **Theorem 4** (163-block, 27-LP-row, 15-equality $K=25$ primal barrier witness $x^* \in \mathbb{Q}^{49}$) | Complementary to Xiang's degree-4/8 scalar SOS and coupled degree-6 barriers (`aiXiv:2612.07093` v2, Thms. 1 & 3) and #3922's local-symmetry exclusions. | Compact 49-orbit exact-rational witness proving infeasibility cannot arise from the stated 15 equalities, 27 LP rows, and 163 Terwilliger PSD blocks (including $\Gamma(S_Q)$, $\Gamma(7(I-P)-S_Q)$, $\Gamma(\Pi_{0,s})$, $\Gamma(I_{64}-\Pi_{0,s})$). |

### 7.2 Open Parts Remaining

The full integer dichotomy $K_{\max}^{(2)}(7, 2) = 24$ vs. $25$ remains open for both pure and general (impure) codes. Specifically:
- **Unresolved:** Proving or disproving the existence of a pure or impure $((7, 25, 2))_2$ quantum error-detecting code.
- **Concrete implication of our results:** Theorem 4 rules out closing $K = 25$ using only the stated $15$ equalities, $27$ LP rows, and $163$ PSD blocks across the nine listed three-copy operator families, while Theorem 3 restricts any pure $((7, 25, 2))_2$ weight enumerator to $A_7 \ge 181761/128 > 1420$, $A_6 \le 725759/640 < 1134$, and $S_0 \le 14/5 = 2.80$, complementing the concurrent general $K = 26$ exclusion and Bloch ceiling of Xiang and the marginal-isospectrality and local-symmetry restrictions of accepted #3922.

---

## 8. Verification Instructions

Run the standalone Python 3 standard-library verifier from the `submission/` directory (zero third-party packages required):
```sh
python3 -B -I -W error verify.py
```
Expected result: `ALL CHECKS PASSED` (`~15.7 s` in our fresh isolated run), verifying the exact integer Rains $((7,24,2))_2$ baseline, Theorem 1, Theorems 2a–2b (including the exact continuous-parameter residual factoring proof at $s_0 = 24894/51553$ in Check 4b), Theorems 3a–3c (plus the exact two-copy complement $B_1(Q') = -21/2$ cross-check), Theorem 4 ($163$ PSD blocks + $27$ LP rows + $15$ equalities), and both negative controls.
