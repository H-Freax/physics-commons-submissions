# Exact Rational Lower Bounds, Golay Rigidity, and Structural Obstructions for Distance-7 Binary CSS Codes with Transversal $T$ Gates (PC-90457)

## Executive Summary

Consider a binary CSS code $[[n, 1, d]]$ with $X$-stabilizer space $C = \operatorname{span}_{\mathbb{F}_2}\{g_1, \dots, g_r\} \subseteq \mathbb{F}_2^n$, logical-$X$ representative $g_0 \in \mathbb{F}_2^n \setminus C$, $C_1 := C + \operatorname{span}_{\mathbb{F}_2}\{g_0\}$, and odd physical $T$-exponents $a_1, \dots, a_n \in \{1, 3, 5, 7\}$ implementing logical $T$ without Clifford correction:
$$\sum_{i=1}^n a_i g_{0,i} \equiv 1 \pmod 8, \qquad \sum_{i=1}^n a_i g_{j,i} \equiv 0 \pmod 8 \quad (1 \le j \le r),$$
$$\sum_{i=1}^n a_i g_{j,i} g_{k,i} \equiv 0 \pmod 4 \quad (0 \le j < k \le r), \qquad \sum_{i=1}^n g_{j,i} g_{k,i} g_{l,i} \equiv 0 \pmod 2 \quad (0 \le j < k < l \le r),$$
with minimum distance $d = \min(d_X, d_Z) = d_Z = \min\{\operatorname{wt}(z) : z \in C^\perp \setminus C_1^\perp\} \ge 7$. The previously best-known bracket for the minimum block length $n_{\min}(d=7)$ was $56 \le n_{\min}(d=7) \le 95$, where the lower bound $56$ came from shortening against the $10^5$-core-hour exhaustive classification of Wills, Jain, and Singh through $n \le 54$ (`arXiv:2609.30860`), and the upper bound $95$ is Sullivan's doubled Golay code (`arXiv:2307.14425`; Jain–Albert `arXiv:2408.12752`).

We establish the following **strictly stronger, completely self-contained, exact-rationally certified theorems** (requiring **zero** reliance on external computer classifications, verified by 752 exact integer/rational Farkas dual certificates in pure Python 3 standard library `fractions.Fraction` arithmetic):

| Result / Scope | Previous Best | **New Certified Result** | Status / Method |
|---|---|---|---|
| **General odd $a_i \in \{1,3,5,7\}$, $d \ge 7$ (ALL codes)** | $n \ge 56$ | **$n_{\min}(d=7) \ge 63$** (and no projective code at $n = 64$) | **Proved** (+7 qubits; exact rational LP + Golay-coset bijection) |
| **Projective generalised triorthogonal $k=1, U=T$, $d_Z \ge 6$** | $n \ge 55$ | **$n \ge 62$** (ALL $n \le 61$ ruled out) | **Proved** (+7 qubits beyond `arXiv:2609.30860`) |
| **Mandatory $X$-distance ($d_Z \ge 6$, projective)** | $d_X \ge 7$ | **$d_X \ge 23$** (with Golay rigidity at weight $23$) | **Proved** (self-orthogonal support restriction + exact LP) |
| **Uniform $a_i \equiv a \pmod 8$ (triply-even $C$, ALL codes)** | $n \ge 56$ | **$n \ge 71$** (projective: **$n \ge 79$**, $n \notin \{80,86,88,89,90\}$) | **Proved** (non-projective doubly-even restriction + exact LP) |
| **Uniform $a_i \equiv 1 \pmod 8$ ($T^{\otimes n} \mapsto T_L$, ALL codes)** | $n \ge 56$ | **$n \ge 113$** (projective: **$n \ge 119$**) | **Proved** (rules out $n \le 112$, explaining why $[[95,1,7]]$ requires $a_i=7$) |
| **Uniform $a_i \equiv 5 \pmod 8$ ($(T^5)^{\otimes n}$, ALL codes)** | $n \ge 56$ | **$n \ge 101$** (projective: **$n \ge 108$**) | **Proved** |
| **Uniform $a_i \equiv 3 \pmod 8$ ($(T^3)^{\otimes n}$, ALL codes)** | $n \ge 56$ | **$n \ge 75$** (projective: **$n \ge 91$**) | **Proved** |
| **Uniform $a_i \equiv 7 \pmod 8$ ($(T^\dagger)^{\otimes n}$, ALL codes)** | $n \ge 56$ | **$n \ge 71$** (projective: **$n \ge 79$**) | **Proved** |
| **Mixed $a_i \in \{1, 5\}$ ($a_i \equiv 1 \pmod 4$, ALL codes)** | $n \ge 56$ | **$n \ge 93$** | **Proved** |
| **Footprint at $n = 95$, $d = 7$** | $r = 25, N = 26$, max stab wt $72$ | **$r = 23, N = 24$, max stab wt $40$** (`code_95_r23.json`) | **Constructed & verified** (passes proposer `--check-json`) |

The open general window for PC-90457 is therefore strictly narrowed from $[56, 95]$ to **$63 \le n_{\min}(d=7) \le 95$** (with $n=64$ additionally excluded for projective codes), and for the entire class of uniform-exponent (triply-even) codes—which encompasses every published distance-7 transversal-$T$ code—to **$71 \le n_{\min}^{\text{uniform}}(d=7) \le 95$** ($79 \le n \le 95$ projective, strictly requiring $a_i \equiv 7$ or $3 \pmod 8$).

---

## 1. Preliminaries, Projective Reduction, and Weight Gaps (Theorem 1)

Write $G = \begin{bmatrix} g_0 \\ G_0 \end{bmatrix} \in \mathbb{F}_2^{(1+r)\times n}$ for the full generator matrix, with $C = \operatorname{rowspan}(G_0)$ and $C_1 = \operatorname{rowspan}(G) = C \cup (g_0 + C)$. Let $S_w := |\{c \in C : \operatorname{wt}(c) = w\}|$ and $L_w := |\{x \in g_0 + C : \operatorname{wt}(x) = w\}|$ be the weight enumerators of $C$ and $g_0 + C$, respectively.

### Lemma 1.1 (Mod-2 Generalised Triorthogonality and Projective Reduction)
1. Reducing the mod-$8/4/2$ equations modulo $2$ shows that every $x \in C$ has even weight, every $x \in g_0 + C$ has odd weight, and for all $u, v, w \in C_1$, the triple overlap $\langle u, v, w \rangle := \sum_{i=1}^n u_i v_i w_i \pmod 2$ equals $0$ whenever at least one of $u, v, w$ lies in $C$ (and equals $1$ when all three lie in $g_0 + C$). Thus $G$ is a **generalised triorthogonal matrix** with $k = 1$ and output gate $U = T$ (Wills–Jain–Singh `arXiv:2609.30860`).
2. Deleting any all-zero column of $G$ (decreasing $n$ by $1$) or any pair of identical columns of $G$ (decreasing $n$ by $2$) preserves all mod-$2$ generalised triorthogonal equations, preserves $g_0 \notin C$, and cannot decrease $d_Z$ (since padding any $Z$-logical of the reduced matrix with zeros on deleted coordinates yields a $Z$-logical of the same weight in $G$). Iterating yields a **projective** (pairwise distinct, nonzero columns) generalised triorthogonal matrix $G'$ of length $n' \le n$ with $k = 1$, $U = T$, and $d_Z(G') \ge d_Z(G)$.
3. For any fixed exponent subset $E \subseteq \{1, 3, 5, 7\}$, deleting an all-zero column of $G$ preserves every weighted mod-$8/4/2$ equation identically on the remaining $n-1$ qubits with exponents in $E$, without lowering $d_Z$. Hence every minimal-length code in any exponent class $E$ is **idle-free** ($W_{C_1^\perp, 1} = 0$).
4. In any projective generalised triorthogonal matrix with $d_Z \ge 3$, the columns of $G_0$ alone are pairwise distinct and nonzero: a zero column of $G_0$ with $(g_0)_i = 1$ gives a weight-$1$ $Z$-logical $e_i$; two equal columns of $G_0$ with distinct $(g_0)_i \neq (g_0)_j$ give a weight-$2$ $Z$-logical $e_i + e_j$. Thus $d(C^\perp) \ge 3$ and $d(C_1^\perp) \ge 3$ ($W_{C_1^\perp, 1} = W_{C_1^\perp, 2} = 0$).

### Theorem 1 (Weight Gaps in $C$ and $g_0 + C$)
Let $G$ be any projective generalised triorthogonal matrix with $k = 1, U = T$, and $d_Z \ge 3$. Then:
1. **$S_w = 0$ for all odd $w$, for $w \in \{2, 4, 6, 10\}$, and for $w = n$.** In particular, $d(C) \ge 8$ and $\mathbf{1}_n \notin C$.
2. **$L_w = 0$ for all even $w$ and for $w \in \{n - 6, n - 5, n - 4, n - 3, n - 2, n - 1\}$.** Moreover, $L_n \in \{0, 1\}$, with $L_n = 1 \iff n$ is odd and $\mathbf{1}_n \in g_0 + C$, in which case $L_{n-w} = S_w$ for all $0 \le w \le n$.

**Proof.**
- *$\mathbf{1}_n \notin C$:* If $\mathbf{1}_n \in C$, then $0 \equiv \langle \mathbf{1}_n, g_0, g_0 \rangle = \operatorname{wt}(g_0) \equiv 1 \pmod 2$, contradiction.
- *$S_w = 0$ for $w \in \{2, 4, 6, 10\}$:* Let $c \in C \setminus \{0\}$ have support $S = \operatorname{supp}(c)$ of size $w$ (even). For all $u, v \in C$, $\langle u|_S, v|_S \rangle = \langle c, u, v \rangle = 0 \pmod 2$, so $D := C|_S \subseteq \mathbb{F}_2^w$ is a self-orthogonal binary code containing $\mathbf{1}_S = c|_S$. Because the columns of $G_0$ (and hence of $G_0|_S$) are pairwise distinct, $d(D^\perp) \ge 3$, so $D^\perp$ (and hence $D$) contains no weight-$2$ codeword, and the remaining $\dim(D) - 1$ rows must distinguish all $w$ columns, requiring $2^{\dim(D)-1} \ge w$, while self-orthogonality requires $\dim(D) \le w/2$.
  - $w = 2$: $\dim(D) \le 1 < 2$, impossible.
  - $w = 4$: $\dim(D) \le 2$; if $\dim(D) = 1$ all $4$ columns coincide; if $\dim(D) = 2$ then $D$ contains a weight-$2$ codeword $v$, forcing duplicate columns ($v \in D \subseteq D^\perp$).
  - $w = 6$: $\dim(D) \le 3$; any $v \in D \setminus \{0, \mathbf{1}_6\}$ has weight $2$ or $4$, so either $v$ or $v + \mathbf{1}_6$ has weight $2$, forcing duplicate columns.
  - $w = 10$: $2^{\dim(D)-1} \ge 10 \implies \dim(D) \ge 5$, while $\dim(D) \le 10/2 = 5$, forcing $D = D^\perp$ to be a $[10, 5, \ge 4]$ self-dual binary code containing $\mathbf{1}_{10}$. We rule this out directly in five lines: any nonzero $v \in D \setminus \{\mathbf{1}_{10}\}$ has weight $4$ or $6$, so replacing $v$ by $v + \mathbf{1}_{10}$ if necessary yields $c_4 \in D$ of weight $4$ with support $S_4$ ($|S_4| = 4$) and complement $T_6$ ($|T_6| = 6$). Every $u \in D$ satisfies $u \cdot c_4 = 0$, so $u|_{S_4}$ lies in the $3$-dimensional even-weight subspace of $\mathbb{F}_2^4$. Hence the kernel $D_0 := \{u \in D : u|_{S_4} = 0\} \subseteq \mathbb{F}_2^{T_6}$ has $\dim(D_0) \ge 5 - 3 = 2$. Since $c_4 + \mathbf{1}_{10} = (0^4, 1^6) \in D_0$, picking any $u \in D_0 \setminus \{0, c_4 + \mathbf{1}_{10}\}$ gives a nonzero even-weight codeword on $T_6$ of weight $2$ or $4$; then $u$ or $u + (c_4 + \mathbf{1}_{10})$ lies in $D$ and has weight $2$, contradicting $d(D) \ge 4$.
- *$L_{n-t} = 0$ for $1 \le t \le 6$:* Let $x \in g_0 + C$ have weight $n - t$ ($t \ge 1$), and set $T := [n] \setminus \operatorname{supp}(x)$ ($|T| = t$). For all $u, v \in C$,
  $$\langle u|_T, v|_T \rangle = \langle u, v \rangle - \langle x, u, v \rangle \equiv 0 - 0 = 0 \pmod 2,$$
  so $C|_T \subseteq \mathbb{F}_2^t$ is self-orthogonal of dimension $d_T \le \lfloor t/2 \rfloor$ with $t$ pairwise distinct nonzero columns (since $G_0$ has pairwise distinct nonzero columns). Thus $2^{\lfloor t/2 \rfloor} - 1 \ge t$, which immediately fails for $t \in \{1, 2, 3, 4, 5\}$. For $t = 6$, $d_T \le 3$ and $2^{d_T} - 1 \ge 6$ forces $d_T = 3$, so $C|_T$ is a $[6, 3]$ self-dual binary code; since $\mathbf{1}_6 \in (C|_T)^\perp = C|_T$, the $w = 6$ argument above forces a weight-$2$ codeword in $C|_T = (C|_T)^\perp$, contradicting distinct columns. $\blacksquare$

---

## 2. Exact $X$-Distance Bound $d_X \ge 23$, Stabilizer Complement Bounds, and Golay Rigidity (Theorem 2)

Recall the binary Krawtchouk polynomials $K_k^{(n)}(x) = \sum_{j=0}^k (-1)^j \binom{x}{j} \binom{n-x}{k-j}$ and normalized Krawtchouk coefficients $P_k^{(n)}(x) := K_k^{(n)}(x) / \binom{n}{k} \in \mathbb{Q}$. For any binary CSS code $C \subset C_1 = C \cup (g_0 + C) \subset C^\perp$, the MacWilliams identities express the dual weight enumerators $W_{C_1^\perp, k}$ (of $Z$-stabilizers) and $W_{C^\perp \setminus C_1^\perp, k}$ (of $Z$-logicals) as:
$$W_{C_1^\perp, k} = \frac{\binom{n}{k}}{2|C|} \sum_{w=0}^n \left(S_w + L_w\right) P_k^{(n)}(w), \qquad W_{C^\perp \setminus C_1^\perp, k} = \frac{\binom{n}{k}}{2|C|} \sum_{w=0}^n \left(S_w - L_w\right) P_k^{(n)}(w).$$
In particular, when $n$ is odd and $\mathbf{1}_n \in g_0 + C$, we have $L_{n-w} = S_w$ and $P_k^{(n)}(n-w) = (-1)^k P_k^{(n)}(w)$, so $W_{C_1^\perp, k} = 0$ for all odd $k$, $W_{C^\perp \setminus C_1^\perp, k} = 0$ for all even $k$, and for every $k \in \{0, \dots, n\}$:
$$\frac{1}{\binom{n}{k}} |C| \cdot W_{C^\perp, k} = \sum_{w \text{ even}} S_w P_k^{(n)}(w) \ge 0 \qquad (\text{with equality at } k \in \{1, 2, 3, 5\} \text{ whenever } d_Z \ge 6 \text{ and } d(C_1^\perp) \ge 3).$$

### Theorem 2a (Mandatory $X$-Distance $d_X \ge 23$ for $d_Z \ge 6$)
Let $G$ be any projective generalised triorthogonal matrix with $k = 1, U = T$, and $d_Z \ge 6$. Then every $X$-logical $x \in g_0 + C$ has weight $\operatorname{wt}(x) \ge 23$, i.e., **$d_X \ge 23$**.

**Proof.** Let $x \in g_0 + C$ have odd weight $w$ and support $S = \operatorname{supp}(x)$.
1. For all $u, v \in C$, $\langle u|_S, v|_S \rangle = \langle x, u, v \rangle = 0 \pmod 2$, so $D := C|_S \subseteq \mathbb{F}_2^w$ is self-orthogonal, and $\langle u|_S, \mathbf{1}_S \rangle = \langle x, x, u \rangle = 0 \pmod 2$, so $\mathbf{1}_S \in D^\perp \setminus D$.
2. Because $G_0$ has pairwise distinct nonzero columns, so does $G_0|_S$; hence $d(D^\perp) \ge 3$.
3. Every odd-weight vector $z \in D^\perp$ extends by zeros outside $S$ to $\tilde{z} \in C^\perp$ with $\tilde{z} \cdot g_0 = \tilde{z} \cdot x = z \cdot \mathbf{1}_S = \operatorname{wt}(z) \equiv 1 \pmod 2$, so $\tilde{z}$ is a $Z$-logical of $G$. Hence $\operatorname{wt}(z) \ge d_Z \ge 6$, which—since $\operatorname{wt}(z)$ is odd—forces **$\operatorname{wt}(z) \ge 7$**!
4. Let $E := \{v \in D^\perp : \operatorname{wt}(v) \text{ is even}\}$. Then $D \subseteq E \subsetneq D^\perp$, $\dim(E) = w - 1 - \dim(D)$, and the binary dot product induces a non-degenerate alternating bilinear form on $E / D$ (since $v \cdot v = \operatorname{wt}(v) = 0 \pmod 2$ for all $v \in E$, and $E \cap E^\perp = E \cap (D + \operatorname{span}\{\mathbf{1}_S\}) = D$). Choosing any Lagrangian subspace of $E/D$ and pulling back yields a $[w, (w-1)/2]$ self-orthogonal binary code $D_{\max}$ with $D \subseteq D_{\max} \subseteq D_{\max}^\perp = D_{\max} + \operatorname{span}\{\mathbf{1}_S\} \subseteq D^\perp$. Thus $D_{\max}$ has $|D_{\max}| = 2^{(w-1)/2}$, all nonzero weights even in $[4, w - 7]$, and dual weights vanishing at $k \in \{1, 2, 3, 5\}$.
5. For $w \in \{7, 9\}$, $[4, w - 7]$ contains no even integer, immediate contradiction. For $w \in \{11, 13, 15, 17, 19, 21\}$, `verify.py` verifies exact integer Farkas dual certificates (`thm2a_dx23`) proving infeasibility of the MacWilliams LP in pure `Fraction` arithmetic. $\blacksquare$

### Theorem 2b (Upper Bound on Stabilizer Weights via Complement Codes)
Let $G$ be any projective generalised triorthogonal matrix with $k = 1, U = T$, and let $c \in C \setminus \{0\}$ have weight $w$, with complement $T := [n] \setminus \operatorname{supp}(c)$ of size $m := n - w$.
- If $d_Z \ge 7$, then **$m \ge 23$ and $m \neq 24$** (so $\operatorname{wt}(c) \le n - 23$ and $\operatorname{wt}(c) \neq n - 24$).
- If $d_Z \ge 6$, then **$m \ge 22$** (so $\operatorname{wt}(c) \le n - 22$).

**Proof.** For all $u, v \in C$, $\langle u|_T, v|_T \rangle = \langle u, v \rangle - \langle c, u, v \rangle = 0 \pmod 2$, so $D_T := C|_T \subseteq \mathbb{F}_2^m$ is self-orthogonal. For $x_T := g_0|_T$, we have $x_T \cdot u|_T = \langle g_0, u \rangle - \langle c, g_0, u \rangle = 0 \pmod 2$ (so $x_T \in D_T^\perp$) and $x_T \cdot x_T = \langle g_0, g_0 \rangle - \langle c, g_0, g_0 \rangle = 1 \pmod 2$ (so $x_T \notin D_T$, forcing $\dim(D_T) \le \lfloor (m-1)/2 \rfloor$ even when $m$ is even, since $D_T \subsetneq D_T + \operatorname{span}\{x_T\} \subseteq D_T^\perp \implies 2\dim(D_T) + 1 \le m$). Furthermore, $d(D_T^\perp) \ge 3$ (distinct nonzero columns of $G_0|_T$), and every $z \in D_T^\perp$ with $z \cdot x_T = 1$ extends by zeros outside $T$ to a $Z$-logical of $G$, so $\operatorname{wt}(z) \ge d_Z$. In particular, $D_T$ has even weights $\ge 4$, $x_T + D_T \subseteq D_T^\perp \setminus (D_T + x_T)^\perp$ has odd weights $\ge 7$ (since odd $\ge 6 \iff \ge 7$), $W_{(D_T + x_T)^\perp, k} = 0$ for $k \in \{1, 2\}$, and $W_{D_T^\perp \setminus (D_T + x_T)^\perp, k} = 0$ for $0 \le k \le d_Z - 1$. Thus $m \ge 7$ trivially; for $d_Z \ge 7$ and $m \in \{7, \dots, 22, 24\}$ (`thm2b_comp_d7`), and for $d_Z \ge 6$ and $m \in \{7, \dots, 21\}$ (`thm2b_comp_d6`), `verify.py` verifies exact integer Farkas dual certificates in pure `Fraction` arithmetic. $\blacksquare$

### Theorem 2c (Exact Rational Golay Rigidity at Length 23 and the Golay-Coset Bijection)
1. **(Support Rigidity for $X$-logicals of weight $23$):** Let $D \subseteq \mathbb{F}_2^{23}$ be ANY self-orthogonal binary code (without assuming $\dim(D) = 11$) such that $\mathbf{1}_{23} \in D^\perp$, $d(D^\perp) \ge 3$, and $d_{\text{odd}}(D^\perp) \ge 7$. Then **uniquely** $\dim(D) = 11$ ($|D| = 2048$) and
   $$W_D(y) = 1 + 506 y^8 + 1288 y^{12} + 253 y^{16}$$
   (the exact weight enumerator of the $[23, 11]$ even binary Golay code).
2. **(Complement Rigidity for Stabilizers of weight $n - 23$):** Let $D_T \subseteq \mathbb{F}_2^{23}$ be ANY self-orthogonal binary code with $x_T \in D_T^\perp$ ($x_T \cdot x_T = 1$), $d(D_T^\perp) \ge 3$, and $\min\{\operatorname{wt}(z) : z \in D_T^\perp, z \cdot x_T = 1\} \ge 7$. Then **uniquely** $\dim(D_T) = 11$ ($|D_T| = 2048$) and $W_{D_T}(y) = 1 + 506 y^8 + 1288 y^{12} + 253 y^{16}$.

**Proof.**
- *Part 1 (Pure Degree-6 Rational Polynomial):* Let $A_w = |\{u \in D : \operatorname{wt}(u) = w\}|$ ($w \in \{0, 4, 6, 8, 10, 12, 14, 16\}$). Consider the explicit degree-$6$ Krawtchouk combination $F(w) = \sum_{k=0}^6 \alpha_k P_k^{(23)}(w)$ with exact rational coefficients
  $$\alpha = \left(0,\; -\frac{66758}{57},\; \frac{369869}{57},\; -\frac{522685}{19},\; 56170,\; -100000,\; 68069\right).$$
  Since $\alpha_0 = 0, \alpha_4 > 0, \alpha_6 > 0$ and $W_{D^\perp, k} = 0$ for $k \in \{1, 2, 3, 5\}$, MacWilliams non-negativity gives $0 \le \sum_{k=0}^6 \alpha_k \frac{|D|}{\binom{23}{k}} W_{D^\perp, k} = \sum_w F(w) A_w$. Exact rational evaluation (verified in `verify.py`) yields:
  $$F(0) = 2047, \qquad F(8) = F(12) = F(16) = -1,$$
  $$F(4) = -\frac{196288595}{100947} < -1944, \quad F(6) = -\frac{2134933}{14421} < -148, \quad F(10) = -\frac{2134997}{14421} < -148, \quad F(14) = -\frac{2134805}{14421} < -148.$$
  Therefore $0 \le 2048 - |D| - 147(A_4 + A_6 + A_{10} + A_{14})$. Since self-orthogonality forces $|D| \le 2^{11} = 2048$, we immediately obtain $|D| = 2048$ and $A_4 = A_6 = A_{10} = A_{14} = 0$. Finally, the $3 \times 3$ Krawtchouk system $W_{D^\perp, k} = 0$ ($k = 1, 2, 3$) on $(A_8, A_{12}, A_{16})$ has nonzero determinant (`verify.py`) and unique solution $(506, 1288, 253)$.
- *Part 2 (Pure Degree-7 Rational Polynomial):* Analogously, `certificates.json` (`thm2c_golay_rigidity.general_xT`) provides exact integers $\alpha_0, \dots, \alpha_7$ ($\alpha_k \ge 0$ for $k \notin \{1, 2\}$) and $\beta_0, \dots, \beta_7$ ($\beta_7 \ge 0$) with scale $s > 0$ such that $F(w) := \sum_{k=0}^7 (\alpha_k + \beta_k) P_k^{(23)}(w)$ satisfies $F(0) = 2047 s$, $F(8) = F(12) = F(16) = -s$, $F(w) < -s$ for all even $w \in \{4, 6, 10, 14, 18, 20, 22\}$, and $G(w) := \sum_{k=0}^7 (\alpha_k - \beta_k) P_k^{(23)}(w) \le 0$ for all odd $w \in \{7, 9, \dots, 23\}$. Since $0 \le \sum_w F(w) S_w + \sum_w G(w) L_w \le s(2048 - |D_T|) - \epsilon \sum_{w \notin \{0,8,12,16\}} S_w$, self-orthogonality ($|D_T| \le 2048$) forces $|D_T| = 2048$, $S_w = 0$ for $w \notin \{0, 8, 12, 16\}$, and $(S_8, S_{12}, S_{16}) = (506, 1288, 253)$. $\blacksquare$

### Corollary 2.1 (The Golay-Coset Bijection and Pair Decomposition)
Let $G$ be a projective generalised triorthogonal code with $k = 1, U = T$, and $d_Z \ge 6$.
1. **($L_{23} > 0$ Bijection):** If there exists $x \in g_0 + C$ of weight $23$ (with support $S$), then by Theorem 2c(1) the restriction map $C \to C|_S \cong G_{23,\text{even}}$ is surjective onto a $[23, 11]$ code of weight enumerator $1 + 506 y^8 + 1288 y^{12} + 253 y^{16}$ with kernel $C_0 = \{u \in C : u|_S = 0\}$ of size $V := 2^{r-11} \ge 1$. Under the bijection $u \mapsto u + x$ ($C \to g_0 + C$),
   $$\operatorname{wt}(u + x) - \operatorname{wt}(u) = 23 - 2\operatorname{wt}(u|_S) \in \{+23,\; +7,\; -1,\; -9\},$$
   partitioning the $2^r$ pairs $(u, u+x)$ into four exact classes of cardinalities $V$ (containing $(0, x)$ of weights $(0, 23)$), $506 V$, $1288 V$, and $253 V$ respectively.
2. **($S_{n-23} > 0$ Pair Decomposition for $d_Z \ge 7$):** If there exists $c \in C$ of weight $w^* := n - 23$ (with complement $T$ of size $23$), then by Theorem 2c(2) the restriction $C \to C|_T$ is surjective with kernel $C_0 = \{u \in C : u|_T = 0\}$ containing $\{0, c\}$ of size $2U$ ($U := 2^{r-12} \ge 1$). Grouping $C$ into $2^{r-1}$ unordered pairs $\{u, u+c\}$ satisfies the exact pair-sum identity
   $$\operatorname{wt}(u) + \operatorname{wt}(u + c) = w^* + 2\operatorname{wt}(u|_T) \in \{w^*,\; w^* + 16,\; w^* + 24,\; w^* + 32\},$$
   partitioning the pairs $\{u, u+c\}$ into four exact classes of cardinalities $U$ (containing $\{0, c\}$ of weights $(0, w^*)$), $506 U$, $1288 U$, and $253 U$ respectively.

---

## 3. Main Lower Bounds for General Odd Exponents $a_i \in \{1, 3, 5, 7\}$ (Theorem 3)

### Theorem 3a (Main General Lower Bound for PC-90457)
**No binary CSS code $[[n, 1, d]]$ with $d \ge 7$ supporting a transversal odd-power $T$ gate ($a_1, \dots, a_n \in \{1, 3, 5, 7\}$, without Clifford correction) exists for any $n \le 62$.** That is,
$$n_{\min}(d=7) \ge 63.$$
Moreover, no **projective** generalised triorthogonal code with $k = 1, U = T$, and $d_Z \ge 7$ exists at $n = 64$.

**Proof.** By Lemma 1.1(2), any valid binary CSS code of length $n$ (projective or non-projective) reduces mod $2$ to a projective generalised triorthogonal code of length $n' \le n$ with $k = 1, U = T$, and $d_Z \ge 7$. By Theorem 2a, $n' \ge d_X \ge 23$. For every $n' \in \{23, \dots, 62\} \cup \{64\}$:
- By Theorems 1, 2a, and 2b, $S_0 = 1$, $S_w$ is supported only on even $w \in [8, n'-23] \setminus \{10, n'-24\}$, and $L_w$ is supported only on odd $w \in [23, n'-7]$ (plus possibly $w = n'$ if $n'$ is odd and $\mathbf{1}_{n'} \in g_0 + C$).
- **Case 1 ($\mathbf{1}_{n'} \notin g_0 + C$, so $L_{n'} = 0$):** For $n' \le 62$, the direct Quantum MacWilliams LP is infeasible (certified by exact integer Farkas duals in `thm3a_gen_d7[n']["Ln0"]`). For $n' = 64$, we split on $L_{23} = 0$ vs. $L_{23} > 0$: the $L_{23} = 0$ LP is certified infeasible directly (`L23_zero`), and the $L_{23} > 0$ LP equipped with the exact Golay-coset bijection of Corollary 2.1(1) ($V \ge 1$) is certified infeasible (`L23_pos_golay`).
- **Case 2 ($n'$ odd and $\mathbf{1}_{n'} \in g_0 + C$, so $L_{n'-w} = S_w$):** For all odd $n' \in \{23, \dots, 59\}$, the direct unital-odd MacWilliams LP is certified infeasible (`thm3a_gen_d7[n']["unital"]["direct"]`). For $n' = 61$, we split on $S_{38} = 0$ vs. $S_{38} > 0$: the $S_{38} = 0$ LP is certified infeasible (`Sn23_zero`), and the $S_{38} > 0$ LP equipped with the exact Golay-coset pair decomposition of Corollary 2.1(2) ($U \ge 1$) is certified infeasible (`Sn23_pos_golay`).

All certificates are verified in pure `Fraction` arithmetic by `verify.py`. Thus no projective code exists for $n' \le 62$ (nor at $n' = 64$), proving $n_{\min}(d=7) \ge 63$ unconditionally. $\blacksquare$

### Theorem 3b (Companion Lower Bound for $d_Z \ge 6$)
**No projective generalised triorthogonal code with $k = 1, U = T$, and $d_Z \ge 6$ exists for any $n \le 61$.**

**Proof.** By Theorems 1, 2a, and 2b, any projective code with $d_Z \ge 6$ satisfies $n \ge d_X \ge 23$, $S_w$ supported on even $w \in [8, n-22] \setminus \{10\}$, and $L_w$ supported on odd $w \in [23, n-7]$ (plus possibly $w = n$ when $n$ is odd).
- When $n$ is odd and $\mathbf{1}_n \in g_0 + C$, every $Z$-logical in $C^\perp \setminus C_1^\perp$ has odd weight, so $d_Z \ge 6 \iff d_Z \ge 7$, already ruled out for all odd $n \le 61$ by Theorem 3a.
- When $L_n = 0$, every $n \in \{23, \dots, 59\}$ is certified infeasible directly (`thm3b_gen_d6`), and $n \in \{60, 61\}$ are certified infeasible by splitting on $L_{23} = 0$ (`L23_zero`) vs. $L_{23} > 0$ via Corollary 2.1(1) (`L23_pos_golay`).

*Independent Corollary:* Since shortening any $n \le 62$, $d_Z \ge 7$ code at a single qubit and taking its projective reduction yields a projective $n' \le 61$, $d_Z \ge 6$ code, Theorem 3b independently re-proves $n_{\min}(d=7) \ge 63$. Note that Theorem 3b extends the $d_Z \ge 6$ non-existence frontier of Wills–Jain–Singh (`arXiv:2609.30860`, $n \le 54$) by 7 full block lengths purely from exact rational LP duality. $\blacksquare$

---

## 4. Sharp Lower Bounds for Uniform (Triply-Even) and Doubly-Even Exponent Subfamilies (Theorem 4)

Every published distance-7 binary CSS transversal-$T$ code (`[[95, 1, 7]]` doubled Golay, `[[127, 1, 7]]` punctured $RM^*(2,7)$, Jain–Albert QR towers, Wills decreasing monomial codes) uses **uniform odd exponents** $a_i \equiv a \pmod 8$ ($a \in \{1, 3, 5, 7\}$), or more broadly **doubly-even** $X$-stabilizers $a_i \equiv \pm 1 \pmod 4$. Unlike the mod-2 general setting, deleting a pair of duplicate columns with equal exponents $a_i = a_j$ does **not** preserve weighted mod-8 sums ($2a_i \not\equiv 0 \pmod 8$), so one must carefully distinguish **all** (possibly non-projective) codes from **projective** codes!

### Lemma 4.1 (Non-Projective Doubly-Even Restrictions)
Suppose all physical exponents satisfy $a_i \equiv a \pmod 4$ (i.e., either $a_i \in \{1, 5\}$ or $a_i \in \{3, 7\}$), and the code is idle-free ($W_{C_1^\perp, 1} = 0$, no zero columns; duplicate columns $W_{C_1^\perp, 2} \ge 0$ are **allowed**). Then:
1. For every $x \in g_0 + C$ of weight $w = |S|$, every $u \in C$ satisfies $a \sum_{i \in S} u_i \equiv \sum_{i=1}^n a_i x_i u_i \equiv 0 \pmod 4$, so $D = C|_S \subseteq \mathbb{F}_2^w$ is **doubly-even** ($\operatorname{wt}(u|_S) \equiv 0 \pmod 4$) automatically—even without projectivity! Moreover, $d_{\text{odd}}(D^\perp) \ge 7$ and $|D| \le 2^{(w-1)/2}$. Exact rational Farkas certificates (`thm4_de_w`) rule out **all**
   $$w \in \{7, 9, 11, 13, 15, 17, 19, 21, 25, 29, 33\}.$$
   In particular, $d_X \ge 23$ holds even without projectivity; for $a_i \equiv 1 \pmod 4$ ($w \equiv 1 \pmod 4$), $d_X \ge 37$; and for uniform $a_i \equiv 1 \pmod 8$ ($w \equiv 1 \pmod 8$), **$d_X \ge 41$**!
2. For every $c \in C \setminus \{0\}$ of weight $w$ and complement $T = [n] \setminus \operatorname{supp}(c)$ of size $m = n - w$, every $u \in C$ satisfies $\operatorname{wt}(u|_T) = \operatorname{wt}(u) - |u \cap c| \equiv 0 - 0 \equiv 0 \pmod 4$, so $D_T = C|_T$ is doubly-even with $W_{(D_T + x_T)^\perp, 1} = 0$ (no zero column) and $|D_T| \le 2^{\lfloor(m-1)/2\rfloor}$. Exact rational Farkas certificates (`thm4_de_m`) rule out **all**
   $$m \in \{1, \dots, 22\} \cup \{24, 25, 26\}.$$

### Theorem 4 (Exact Rational Lower Bounds for Uniform and Doubly-Even Exponent Families)
For **any** binary CSS code $[[n, 1, d \ge 7]]$ (projective or non-projective, reducing to an idle-free code of length $n' \le n$ by Lemma 1.1(3)) with odd exponents in the specified class:

| Exponent Class | Condition on $W_C, W_{g_0+C}$ | **ALL Codes (incl. non-projective)** | **Projective Codes ($W_{C_1^\perp, 2} = 0$)** |
|---|---|---|---|
| Uniform $a_i \equiv 1 \pmod 8$ ($T^{\otimes n} \mapsto T_L$) | $C \equiv 0\ (8)$, $g_0+C \equiv 1\ (8)$ | **$n \ge 113$** | **$n \ge 119$** |
| Uniform $a_i \equiv 5 \pmod 8$ ($(T^5)^{\otimes n} \mapsto T_L$) | $C \equiv 0\ (8)$, $g_0+C \equiv 5\ (8)$ | **$n \ge 101$** | **$n \ge 108$** |
| Uniform $a_i \equiv 3 \pmod 8$ ($(T^3)^{\otimes n} \mapsto T_L$) | $C \equiv 0\ (8)$, $g_0+C \equiv 3\ (8)$ | **$n \ge 75$** (idle-free: $\notin \{77..82\}$) | **$n \ge 91$** |
| Uniform $a_i \equiv 7 \pmod 8$ ($(T^\dagger)^{\otimes n} \mapsto T_L$) | $C \equiv 0\ (8)$, $g_0+C \equiv 7\ (8)$ | **$n \ge 71$** (idle-free: $\notin \{72,73,74\}$) | **$n \ge 79$** ($\notin \{80,86,88,89,90\}$) |
| **Union: ALL uniform $a_i \equiv a \pmod 8$ (triply-even $C$)** | $C$ triply-even | **$n \ge 71$** | **$n \ge 79$** ($\notin \{80,86,88,89,90\}$) |
| Mixed $a_i \in \{1, 5\}$ ($a_i \equiv 1 \pmod 4$) | $C \equiv 0\ (4)$, $g_0+C \equiv 1\ (4)$ | **$n \ge 93$** | **$n \ge 93$** |
| Mixed $a_i \in \{3, 7\}$ ($a_i \equiv 3 \pmod 4$) | $C \equiv 0\ (4)$, $g_0+C \equiv 3\ (4)$ | **$n \ge 63$** | **$n \ge 63$** |

**Proof.** Every excluded length in every row is certified by exact integer Farkas duals in `certificates.json` and checked in pure `Fraction` arithmetic by `verify.py` (with $W_{C_1^\perp, 2} \ge 0$ allowed for ALL codes and $W_{C_1^\perp, 2} = 0$ for projective codes, and $L_{n-2}, \dots, L_{n-6}$ NOT forbidden in the non-projective case). $\blacksquare$

**Structural Consequence:** Theorem 4 reveals a striking $42$-qubit asymmetry between $T^{\otimes n} \mapsto T_L$ ($n \ge 113$, projective $\ge 119$) and $(T^\dagger)^{\otimes n} \mapsto T_L$ ($n \ge 71$, projective $\ge 79$, achieved at $n = 95$), driven by the congruence $23 \equiv 7 \pmod 8$ of the $[23, 11]$ Golay code versus the non-existence of doubly-even odd-length $d_Z \ge 7$ codes at $w \in \{9, 17, 25, 33\}$. In particular, **no uniform-exponent code with $n \le 94$ can use $a_i \equiv 1$ or $5 \pmod 8$**, and any projective uniform-exponent code with $n \le 90$ must use $a_i \equiv 7 \pmod 8$ at $n \in \{79, 81, 82, 83, 84, 85, 87\}$.

---

## 5. Upper-Bound Front: Reduced-Footprint $[[95, 1, 7]]$ Code and Structured Search Audit

### 5.1 New Reduced-Footprint $[[95, 1, 7]]$ Code ($r = 23$, $N = 24$)
Doubling the $[23, 11]$ doubly-even binary Golay subcode with the newly classified minimal-footprint $[[49, 1, 5]]$ ($N = 12, r = 11$) triorthogonal code from Wills, Jain, and Singh (`arXiv:2609.30860`, Table 1)—using bridge row $(0^{23}, \mathbf{1}_{23}, g_0^{(49)})$ and logical-$X$ row $(\mathbf{1}_{23}, \mathbf{1}_{23}, g_0^{(49)})$ of weight $46 + 17 = 63 \equiv 7 \pmod 8$—yields an explicit uniform $(T^\dagger)^{\otimes 95}$ ($a_i = 7$) binary CSS code (`code_95_r23.json`) with:
- **$n = 95$**, **$r = 23$** $X$-stabilizer generators (spatial footprint $N = 24$, improving Sullivan's $r = 25, N = 26$ by $2$ stabilizers),
- **Maximum $X$-stabilizer weight $40$** (versus $72$ in Sullivan's doubled Golay code),
- Exact $d_Z = 7$ (zero $Z$-logicals of weight $\le 6$, explicit weight-$7$ witness `[0, 1, 2, 3, 9, 12, 21]`), verified independently by both `verify.py` and the proposer's `--check-json` checker (`accepted: true`).

Its triple-product $\mathbb{F}_2$-rank remains $95/95$, forbidding direct puncturing.

### 5.2 Structured Construction Search Audit for $63 \le n \le 94$
Guided by our Theorem 3–4 structural constraints, we systematically tested multiple algebraic and symmetry-reduced construction avenues outside standard doubling; none yielded $d_Z \ge 7$ at $n \le 94$:
1. **Single-row deletion on $[[95, 1, 7]]$:** Exhaustively tested all $25$ single-row deletions; none retains $d_Z = 7$ (all drop $d_Z \in \{1, 3, 5\}$).
2. **Reed–Muller subspace puncturings:** Tested `RM(2, 6)` ($n = 63$) triorthogonal subspaces (400 randomized trials; max $r = 14$, below the $r \ge 16$ required at $n = 63$) and `RM(2, 7)` restricted to rank-$2, 4, 6$ quadrics ($n = 95, 79, 71$), cubics, and flat complements ($n = 75, 87, 91$) (max $d_Z = 3$).
3. **Pure binary cyclic codes ($61 \le n \le 93$, odd):** Independently re-audited all cyclotomic coset subsets; confirmed max exact $d_Z = 5$ (at $n = 85, r = 16$ and $n = 93, r = 15$).
4. **Extension-field $\mathbb{F}_4$-cyclic codes ($21 \le M \le 31$, odd, `CS`-to-`T` embedded to $n = 3M \in [63, 93]$):** Exhaustively checked all 4-cyclotomic coset subsets; max triple-zero-sum-free $\mathbb{F}_4$-dimension is $5$ (10 binary rows, at $M = 31$, $n = 93$), insufficient for $d_Z \ge 7$.
5. **Quasi-cyclic $Z_{31}$ ($n = 93$, 3 blocks):** Exhaustively solved the exact $\mathbb{F}_{32}^3$ Frobenius triple-sum system on $(I_1, I_3, I_5)$ (29,791 triples); zero non-degenerate solutions exist.
6. **Quasi-cyclic $Z_{23}$ ($n = 92$, 4 orbits in $\mathbb{F}_2^{11}$):** Found all $89$ self-orthogonal $Z_{23}$-orbits (rank-11 triple-moment map via $\operatorname{Tr}(U V^4 W^{64})$) and all $979$ length-92 unital triorthogonal 4-orbit spaces; quotient $V_X / L_X$ has dimension $15$, yielding max $d_Z = 4$ in tested completions.
7. **Quasi-cyclic $Z_7$ over $\mathbb{F}_8$ ($n = 7m \in \{63, 77, 91\}$ with both conjugate ideals $I_1 \oplus I_2$):** Fast C++17 search (60,000 trials enforcing full block support to eliminate local $[7,4,3]$ Hamming weight-3 logicals) reached max $d_Z = 3$, obstructed by quadratic product-rank growth $\dim(A \star A) \approx \binom{k_A+1}{2}$.
8. **Triorthogonal subcodes of $QR(71)_{\text{even}}$ ($[71, 35, 12]$) and $QR(79)_{\text{even}}$ ($[79, 39, 16]$):** Exact linear-nullspace greedy search in C++17 (600 trials) plus affine $Z_q$-invariant projections saturated at $r \le 10$ (max $d_Z = 3$), because the generic triple-product tensor imposes $\binom{r}{2} \approx D$ independent constraints.

---

## 6. Sources Opened and Cited

1. M. Sullivan, *Code conversion with the quantum Golay code for a universal transversal gate set*, Phys. Rev. A 109, 042416 (2024), https://doi.org/10.1103/PhysRevA.109.042416, https://arxiv.org/abs/2307.14425.
2. S. P. Jain and V. V. Albert, *Transversal Clifford and T-Gate Codes of Short Length and High Distance*, IEEE J. Sel. Areas Inf. Theory 6, 127–137 (2025), https://doi.org/10.1109/JSAIT.2025.3570832, https://arxiv.org/abs/2408.12752.
3. A. Wills, S. P. Jain, and S. Singh, *Classification of Generalised Triorthogonal Codes through Length 54* (2026), https://arxiv.org/abs/2609.30860, and accompanying repository https://github.com/AWillsQuantum/generalised_triorthogonal_classification.
4. A. Wills, *Improved Quantum Codes with Transversal T Gates* (2026), https://arxiv.org/abs/2608.24000.
5. A. Gong, C. A. Pattison, P. Rall, and A. Wills, *Magic State Distillation via Codes over Binary Extension Fields* (2026), https://arxiv.org/abs/2608.09727.
6. H. Jacinto, X. Valcarce, V. Barizien, É. Gouzien, and N. Sangouard, *Exploring the landscape of compact magic-state distillation factories* (2026), https://arxiv.org/abs/2606.07734.
7. S. Nezami and J. Haah, *Classification of small triorthogonal codes*, Phys. Rev. A 106, 012437 (2022), https://doi.org/10.1103/PhysRevA.106.012437, https://arxiv.org/abs/2107.09684.
8. S. Koutsioumpas, D. Banfield, and A. Kay, *The Smallest Code with Transversal T* (2022), https://arxiv.org/abs/2210.14066.
9. S. Bravyi and A. Cross, *Doubled Color Codes* (2015), https://arxiv.org/abs/1509.03239.
10. OpenRSI-Foundation/physics-commons Issue #3691 (PC-90457) and proposer verification suite: https://github.com/OpenRSI-Foundation/physics-commons/issues/3691 and https://github.com/QingyunQian/OpenProblemHunter/tree/5c8c269b12f8626a6f707038a2f8e8142522ea51/proposals/smallest-distance-7-css-code-transversal-t.
