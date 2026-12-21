# Structural and Algorithmic Results for Bounded-Degree Permutation Gates in the Clifford Hierarchy (PC-90411)

## Abstract

We establish four structural and algorithmic results advancing **PC-90411** (Issue #3549; Xu–Wang 2026 Open Problem 3; Anderson–Connelly–Lovejoy-Johnson 2026 Open Problem 1) on determining Clifford-hierarchy membership $U_\pi \in \mathcal{C}_\infty(n)$ and exact hierarchy level $\ell_n(U_\pi)$ from bounded-degree algebraic normal forms (ANFs) of $\pi$ and $\pi^{-1}$, and explicitly compare each component with the earlier-opened and accepted solution **#3866** (Qian & Yu):

1. **Exact Palindromic Matrix-Word Characterization & Improved Fixed-Level Complexity for Quadratic Pairs ($d = 2$) (Theorem 1):** When $\deg(\pi) \le 2$ and $\deg(\pi^{-1}) \le 2$, every iterated Pauli conjugate $\mathcal{F}_{U_\pi}[P_1, \dots, P_r]$ remains a degree-$\le 2$ involution times a degree-$\le 2$ diagonal sign gate ($\in \mathcal{C}_2(n)$). Consequently, $Z$-phases decouple completely and for every $r \ge 1$,
   $$U_\pi \in \mathcal{C}_{r+2}(n) \iff \forall a_1, \dots, a_r \in \mathbb{F}_2^n, \quad W_r(a_1; a_2, \dots, a_r)\, M_\pi(a_1)\big|_{V_{\mathrm{inv}}} = 0,$$
   where $M_\pi(a)v = B_\pi(v,a)$, $M_{\pi^{-1}}(b)v = B_{\pi^{-1}}(v,b)$, $A(a,b) = M_\pi(a)M_{\pi^{-1}}(b)$, $W_1 = I_n$, and $W_r = W_{r-1} A(a_1, a_r) W_{r-1}$. While this quadratic recurrence overlaps with `#3866` Theorem 3 ($M_{j+1} = M_j N_{b_j} M_j$, $M_{k-2} N_{b_{k-2}} = 0$), precomputing $M_{\pi^{-1}}(e_k) M_\pi(e_i) v$ on a basis of $V_{\mathrm{inv}}$ improves the $\mathcal{C}_4(n)$ decision complexity from `#3866`'s $O(n^7)$ to deterministic **$O(n^5)$ bit-vector operations** (in the $O(n)$-bit word / bit-vector cost model, equivalently **$O(n^6)$ scalar $\mathbb{F}_2$ operations**), and yields an exact total-degree fixed-level complexity $O(n^{2^{k-2}+2})$ bit-vector / $O(n^{2^{k-2}+3})$ scalar operations for every constant $k \ge 3$ (accounting for the exact degree $2^{k-2-s}$ in argument $a_s$).
2. **Automatic Affine-Dressing Recognition & Exact Uniform $O(n^4 \log n)$ Algorithm for Quasi-Controlled-Affine $(2, 2)$-Permutations (Theorem 2):** Whenever a $(2, 2)$-pair $(\pi, \pi^{-1})$ is affine-equivalent to a multi-controlled affine map $(x, c) \mapsto (M(c)x + b(c), c)$—automatically recognized and canonicalized from arbitrary Clifford-dressed ANFs in **$O(n^4)$ time via Lemma 2.1** (computing $L_1(\pi)$ and checking absence of target-target quadratic monomials $x_i x_j$)—the degree-2 inverse constraint enforces $N_j K_k = N_k K_j$, $[S_j, S_k] = 0$, and $[S_j, N_a K_b] = 0$ for $S_j := N_j + K_j = N_j K_j$. By the characteristic-2 Frobenius endomorphism, $W_r$ collapses to a multilinear operator, yielding a deterministic **$O(n^4 \log n)$** exact membership and level algorithm. The $O(n^4 \log n)$ Frobenius-collapse solver overlaps with `#3866` Theorem 4(a); Lemma 2.1 extends it to arbitrary Clifford-dressed inputs without requiring the control/target partition to be given in advance.
3. **Sylow $2$-Group / Strictly Triangular Equivalence, $O(n^{d+3})$ Canonical Filtration, and Sharp Logarithmic Level Ceiling for Triangular $(2, 2)$-Pairs (Theorem 3):** For every $n \ge 1$ and $\pi \in S_{2^n}$, $H_1(\pi) := \langle \mathcal{T}_n, \pi \mathcal{T}_n \pi^{-1} \rangle \le S_{2^n}$ is a $2$-group iff $\pi$ is affine-equivalent ($L \circ \pi \circ R$, $L, R \in \mathrm{AGL}(n, \mathbb{F}_2)$) to a strictly triangular permutation $\tilde{\pi}_j(x) = x_j + f_j(x_{j+1}, \dots, x_n)$. This gives a **sufficient condition** for $U_\pi \in \mathcal{C}_\infty(n)$ (with the general converse left open here) and is decidable in deterministic **$O(n^{d+3})$ time** for every fixed $d \ge 2$ via a canonical blockwise subspace filtration (overlapping with `#3866` Theorem 2(b)–(c)'s Sylow-triangularization and Confluent Greedy Flag-Extraction). As an additional structural advance, Theorem 3.3 proves the **sharp universal logarithmic level ceiling**
   $$\ell_n(U_\pi) \le \lceil \log_2(n - 1) \rceil + 2 \qquad (n \ge 3)$$
   for every **affine-equivalent strictly triangular pair $(\pi, \pi^{-1})$ with both $\deg(\pi) \le 2$ and $\deg(\pi^{-1}) \le 2$** (saturated for every $n \ge 3$ by the Xu–Wang Jordan-block family, and implying $\ell_n(U_\pi) \le 4$ for all such pairs on $n \le 5$ qubits).
4. **Minimal $6$-Qubit Counterexample to Single-Qubit Generator Testing for $\mathcal{C}_4$ Among Triangular $(2, 2)$-Pairs (Theorem 4):** We exhibit an explicit **$6$-qubit** strictly triangular pair with $\deg(\pi) = \deg(\pi^{-1}) = 2$ (filtration depth $5$, not quasi-controlled-affine) whose $12$ single-qubit Pauli conjugates all lie in $\mathcal{C}_3(6)$, yet $U_\pi (X_4 X_5) U_\pi^\dagger \notin \mathcal{C}_3(6)$ and $\ell_6(U_\pi) = 5$. This improves the qubit count by more than a factor of two compared to `#3866` Theorem 4(b)'s $13$-qubit witness $\pi_{\mathrm{GF}}^{(4)}$, and by Theorem 3.3 $n = 6$ is **strictly minimal** among all affine-equivalent strictly triangular pairs with $\deg(\pi), \deg(\pi^{-1}) \le 2$.

In light of `#3866` Theorem 1 & Corollary 1.1 (which already establish $\mathsf{NP}$/$\mathsf{coNP}$-hardness and a $2^{\Omega(n)}$ ETH lower bound for exact-level determination at every fixed $d \ge 3$), Section 6 isolates the remaining open questions: the converse of Theorem 3.1 for $\mathcal{C}_\infty(n)$ membership and the exact-level complexity of general non-quasi-controlled-affine $(2, 2)$-permutations at $d = 2$. All theorems, algorithms, and counterexamples are independently verified by the pure Python 3 standard-library suite `submission/verify.py`.

---

## 1. Preliminaries and Notation

Let $n \ge 1$ and identify computational basis states with vectors $x = (x_0, \dots, x_{n-1}) \in \mathbb{F}_2^n$. For $a, b \in \mathbb{F}_2^n$, write $X^a := \bigotimes_{j=0}^{n-1} X_j^{a_j}$ and $Z^b := \bigotimes_{j=0}^{n-1} Z_j^{b_j}$, so that $\mathcal{P}_n = \{ \omega X^a Z^b : \omega \in \{\pm 1, \pm i\},\, a, b \in \mathbb{F}_2^n \}$. Let $\mathcal{T}_n := \{ T_a : a \in \mathbb{F}_2^n \} \le S_{2^n}$ denote the regular elementary abelian $2$-subgroup of translations $T_a(x) := x + a$, and let $\mathrm{AGL}(n, \mathbb{F}_2) = N_{S_{2^n}}(\mathcal{T}_n)$ be the group of invertible affine permutations.

For any permutation $\pi \in S_{2^n}$, define the permutation unitary $U_\pi |x\rangle := |\pi(x)\rangle$, and for any Boolean function $f : \mathbb{F}_2^n \to \mathbb{F}_2$, define the diagonal sign gate $D_f := \sum_{x \in \mathbb{F}_2^n} (-1)^{f(x)} |x\rangle\langle x|$. We use three standard facts from the literature:
- **Diagonal level (`HRT26` Lemma 2.11; Cui–Gottesman–Krishna 2017):** $D_f \in \mathcal{C}_k(n) \iff \deg(f) \le k$.
- **Clifford permutations (`HRT26` Proposition 2.15):** $U_\pi \in \mathcal{C}_2(n) \iff \pi \in \mathrm{AGL}(n, \mathbb{F}_2)$ (and $U_\pi \in \mathcal{C}_1(n) \iff \pi \in \mathcal{T}_n$).
- **Conjugation of Paulis and $Z$-splitting (Anderson 2024, Theorem A.10 / Corollary A.11.1):** For every $a, b \in \mathbb{F}_2^n$,
  $$U_\pi (X^a Z^b) U_\pi^\dagger = U_{\tau_a} D_{b \cdot \pi^{-1}}, \qquad \tau_a(y) := (\pi \circ T_a \circ \pi^{-1})(y) = \pi(\pi^{-1}(y) + a).$$
  We define the iterated conjugation maps $\mathcal{F}_U[P_1] := U P_1 U^\dagger$, $\mathcal{F}_U[P_1, \dots, P_r] := \mathcal{F}_{\mathcal{F}_U[P_1, \dots, P_{r-1}]}[P_r]$, and on permutations $\Phi_\pi(a_1) := \pi T_{a_1} \pi^{-1}$, $\Phi_\pi(a_1, \dots, a_r) := \Phi_{\Phi_\pi(a_1, \dots, a_{r-1})}(a_r)$. By induction on Definition 1 of $\mathcal{C}_k(n)$, for every $k \ge 3$,
  $$U \in \mathcal{C}_k(n) \iff \forall P_1, \dots, P_{k-2} \in \mathcal{P}_n,\quad \mathcal{F}_U[P_1, \dots, P_{k-2}] \in \mathcal{C}_2(n).$$

For any quadratic map $g : \mathbb{F}_2^n \to \mathbb{F}_2^n$ ($\deg(g) \le 2$), we decompose uniquely $g(x) = c_g + L_g x + Q_g(x)$, where $c_g \in \mathbb{F}_2^n$, $L_g \in M_n(\mathbb{F}_2)$, and $Q_g(x)$ is homogeneous of degree $2$ (a sum of monomials $x_i x_j$ with $i < j$). Its associated **discrete second derivative** (symmetric alternating bilinear map) is
$$B_g(x, y) := Q_g(x + y) + Q_g(x) + Q_g(y) \qquad (x, y \in \mathbb{F}_2^n),$$
which satisfies $B_g(x, x) = 0$ and $g(x + a) = g(x) + L_g a + Q_g(a) + B_g(x, a)$ for all $x, a \in \mathbb{F}_2^n$. For each $a \in \mathbb{F}_2^n$, define the linear operator $M_g(a) \in M_n(\mathbb{F}_2)$ by $M_g(a) v := B_g(v, a)$, which depends linearly on $a$.

---

## 2. Theorem 1: Exact Palindromic Matrix-Word Criterion for $d = 2$

### Lemma 1.1 (Degree-2 Closure of Involutions Under Translation Conjugation)
*Let $g \in S_{2^n}$ be an involution ($g^2 = \mathrm{id}$) with $\deg(g) \le 2$. Then for every $b \in \mathbb{F}_2^n$, the conjugate $g_b := g \circ T_b \circ g^{-1} = g \circ T_b \circ g$ is again an involution with $\deg(g_b) \le 2$. Moreover, its homogeneous quadratic part and bilinear map satisfy*
$$Q_{g_b}(y) = B_g\bigl(Q_g(y),\, b\bigr) = M_g(b)\, Q_g(y), \qquad B_{g_b}(x, y) = M_g(b)\, B_g(x, y).$$

*Proof.* Since $g$ and $T_b$ are involutions, $(g T_b g)^2 = g T_b g^2 T_b g = g^2 = \mathrm{id}$. Expanding $g(x + b) = g(x) + L_g b + Q_g(b) + B_g(x, b)$ and substituting $x = g(y)$ (using $g(g(y)) = y$) gives
$$g_b(y) = g\bigl(g(y) + b\bigr) = y + L_g b + Q_g(b) + B_g\bigl(g(y),\, b\bigr).$$
Writing $g(y) = c_g + L_g y + Q_g(y)$ and using linearity of $v \mapsto B_g(v, b) = M_g(b) v$, we obtain
$$g_b(y) = \bigl(L_g b + Q_g(b) + M_g(b) c_g\bigr) + \bigl(I_n + M_g(b) L_g\bigr) y + M_g(b)\, Q_g(y).$$
Because $M_g(b)$ is linear and $\deg(Q_g) \le 2$, we have $\deg(g_b) \le 2$ with exact quadratic part $Q_{g_b}(y) = M_g(b) Q_g(y)$. Applying $B_{g_b}(x, y) = Q_{g_b}(x+y) + Q_{g_b}(x) + Q_{g_b}(y)$ yields $B_{g_b}(x, y) = M_g(b) B_g(x, y)$. $\blacksquare$

### Theorem 1 (Exact $Z$-Phase Decoupling and Palindromic Word Criterion for $d = 2$)
*Let $\pi \in S_{2^n}$ satisfy $\deg(\pi) \le 2$ and $\deg(\pi^{-1}) \le 2$. Define $A(a, b) := M_\pi(a) M_{\pi^{-1}}(b) \in M_n(\mathbb{F}_2)$ and $V_{\mathrm{inv}} := \operatorname{span}_{\mathbb{F}_2}\{ B_{\pi^{-1}}(e_i, e_j) : 0 \le i < j < n \} \subseteq \mathbb{F}_2^n$. Define the matrix words recursively by*
$$W_1 := I_n, \qquad W_r(a_1; a_2, \dots, a_r) := W_{r-1}(a_1; a_2, \dots, a_{r-1})\, A(a_1, a_r)\, W_{r-1}(a_1; a_2, \dots, a_{r-1}) \quad (r \ge 2).$$
*Then:*
1. *For every $r \ge 1$ and every $P_1, \dots, P_r \in \mathcal{P}_n$ with $X$-parts $a_1, \dots, a_r \in \mathbb{F}_2^n$, there exist a phase $\omega_r \in \{\pm 1, \pm i\}$ and a Boolean polynomial $f_r : \mathbb{F}_2^n \to \mathbb{F}_2$ of degree at most $2$ such that*
   $$\mathcal{F}_{U_\pi}[P_1, \dots, P_r] = \omega_r\, U_{\Phi_\pi(a_1, \dots, a_r)}\, D_{f_r},$$
   *where $\Phi_\pi(a_1, \dots, a_r)$ is an involution of degree at most $2$ whose quadratic part is*
   $$Q_{\Phi_\pi(a_1, \dots, a_r)}(y) = W_r(a_1; a_2, \dots, a_r)\, M_\pi(a_1)\, Q_{\pi^{-1}}(y).$$
2. *For every $r \ge 1$ (level $k = r + 2 \ge 3$),*
   $$U_\pi \in \mathcal{C}_{r+2}(n) \iff \forall a_1, \dots, a_r \in \mathbb{F}_2^n, \quad W_r(a_1; a_2, \dots, a_r)\, M_\pi(a_1)\big|_{V_{\mathrm{inv}}} = 0.$$

*Proof.*
**(1)** We induct on $r \ge 1$. For $r = 1$, write $P_1 = \omega X^{a_1} Z^{b_1}$. Then
$$\mathcal{F}_{U_\pi}[P_1] = \omega\, U_{\tau_{a_1}} D_{b_1 \cdot \pi^{-1}},$$
where $\tau_{a_1} = \pi T_{a_1} \pi^{-1}$ is an involution and $f_1(y) := b_1 \cdot \pi^{-1}(y)$ has $\deg(f_1) \le \deg(\pi^{-1}) \le 2$. Expanding $\pi(\pi^{-1}(y) + a_1) = y + L_\pi a_1 + Q_\pi(a_1) + M_\pi(a_1) \pi^{-1}(y)$ shows $\deg(\tau_{a_1}) \le 2$ with exact quadratic part $Q_1(y) = M_\pi(a_1) Q_{\pi^{-1}}(y) = W_1 M_\pi(a_1) Q_{\pi^{-1}}(y)$ and bilinear map $B_1(x, y) = M_\pi(a_1) B_{\pi^{-1}}(x, y)$.

For the inductive step $r \to r + 1$, suppose $\mathcal{F}_{U_\pi}[P_1, \dots, P_r] = \omega_r U_g D_{f_r}$ where $g = \Phi_\pi(a_1, \dots, a_r)$ is a degree-$\le 2$ involution with $Q_g(y) = W_r M_\pi(a_1) Q_{\pi^{-1}}(y)$ (and hence $B_g(x, y) = W_r M_\pi(a_1) B_{\pi^{-1}}(x, y)$) and $\deg(f_r) \le 2$. Let $P_{r+1} = \eta X^{a_{r+1}} Z^{b_{r+1}}$. Then
$$U_g D_{f_r} (X^{a_{r+1}} Z^{b_{r+1}}) D_{f_r} U_g^\dagger = U_g \bigl(D_{f_r} X^{a_{r+1}} D_{f_r}\bigr) Z^{b_{r+1}} U_g^\dagger.$$
On every basis state $|x\rangle$,
$$\bigl(D_{f_r} X^{a_{r+1}} D_{f_r}\bigr) |x\rangle = (-1)^{f_r(x) + f_r(x + a_{r+1})} |x + a_{r+1}\rangle.$$
Because $\deg(f_r) \le 2$, the discrete derivative $f_r(x) + f_r(x + a_{r+1}) = c_0 + c_1 \cdot x$ is affine ($\deg \le 1$) for some $c_0 \in \mathbb{F}_2$ and $c_1 \in \mathbb{F}_2^n$. Hence $D_{f_r} X^{a_{r+1}} D_{f_r} Z^{b_{r+1}} = (-1)^{c_0} X^{a_{r+1}} Z^{c_1 + b_{r+1}}$. Conjugating by $U_g$ (using $g^{-1} = g$) yields
$$\mathcal{F}_{U_\pi}[P_1, \dots, P_{r+1}] = \omega_{r+1}\, U_{g T_{a_{r+1}} g}\, D_{f_{r+1}}, \qquad f_{r+1}(y) := (c_1 + b_{r+1}) \cdot g(y).$$
By Lemma 1.1, $g' := g T_{a_{r+1}} g = \Phi_\pi(a_1, \dots, a_{r+1})$ is an involution of degree $\le 2$, and therefore $\deg(f_{r+1}) \le \deg(g) \le 2$. Moreover, Lemma 1.1 gives
$$Q_{g'}(y) = B_g(Q_g(y), a_{r+1}) = W_r M_\pi(a_1) B_{\pi^{-1}}(Q_g(y), a_{r+1}) = W_r \underbrace{M_\pi(a_1) M_{\pi^{-1}}(a_{r+1})}_{A(a_1, a_{r+1})} W_r M_\pi(a_1) Q_{\pi^{-1}}(y) = W_{r+1} M_\pi(a_1) Q_{\pi^{-1}}(y).$$

**(2)** Since $U_\pi \in \mathcal{C}_{r+2}(n) \iff \mathcal{F}_{U_\pi}[P_1, \dots, P_r] \in \mathcal{C}_2(n)$ for all $P_1, \dots, P_r \in \mathcal{P}_n$, and $\deg(f_r) \le 2 \implies D_{f_r} \in \mathcal{C}_2(n)$ (by `HRT26` Lemma 2.11) while $\mathcal{C}_2(n)$ is a group, we have
$$\omega_r U_{\Phi_\pi(a_1, \dots, a_r)} D_{f_r} \in \mathcal{C}_2(n) \iff U_{\Phi_\pi(a_1, \dots, a_r)} \in \mathcal{C}_2(n) \iff Q_{\Phi_\pi(a_1, \dots, a_r)}(y) \equiv 0.$$
Since $Q_{\pi^{-1}}(y) = \sum_{0 \le i < j < n} y_i y_j B_{\pi^{-1}}(e_i, e_j)$ has distinct degree-2 monomials $y_i y_j$, a linear operator $T$ annihilates $Q_{\pi^{-1}}(y)$ for all $y \in \mathbb{F}_2^n$ if and only if $T B_{\pi^{-1}}(e_i, e_j) = 0$ for all $i < j$, i.e., $T|_{V_{\mathrm{inv}}} = 0$. Setting $T = W_r(a_1; a_2, \dots, a_r) M_\pi(a_1)$ completes the proof. $\blacksquare$

### Corollary 1.1 (Exact Polynomial-Time Decision for Every Fixed Level $k \ge 3$ at $d = 2$)
*For any fixed constant $k \ge 3$, deciding $U_\pi \in \mathcal{C}_k(n)$ from degree-$\le 2$ ANFs of $\pi$ and $\pi^{-1}$ takes deterministic polynomial time $O(n^{2^{k-2} + 2})$ in the $O(n)$-bit bit-vector cost model (equivalently $O(n^{2^{k-2} + 3})$ scalar $\mathbb{F}_2$ operations). In particular, for $k = 4$ ($r = 2$),*
$$U_\pi \in \mathcal{C}_4(n) \iff \begin{cases} M_\pi(e_i) M_{\pi^{-1}}(e_k) M_\pi(e_i)\big|_{V_{\mathrm{inv}}} = 0 & \forall i, k \in \{0, \dots, n-1\}, \\ \bigl(M_\pi(e_i) M_{\pi^{-1}}(e_k) M_\pi(e_j) + M_\pi(e_j) M_{\pi^{-1}}(e_k) M_\pi(e_i)\bigr)\big|_{V_{\mathrm{inv}}} = 0 & \forall 0 \le i < j < n,\; \forall k, \end{cases}$$
*which runs in deterministic **$O(n^5)$ bit-vector operations** (in the $O(n)$-bit word / bit-vector cost model where each $n$-bit vector XOR takes $O(1)$ operations, equivalently **$O(n^6)$ scalar $\mathbb{F}_2$ bit operations**), improving upon both Anderson's (2024, Appendix D) $2^n \cdot n$ exponential query complexity and the $O(n^7)$ scalar matrix-multiplication bound of accepted `#3866` (Corollary 3.1).*

*Proof.* By Theorem 1(2) with $r = k - 2$, $P(a_1, \dots, a_r; v) := W_r(a_1; a_2, \dots, a_r) M_\pi(a_1) v$ is a vector-valued polynomial over $\mathbb{F}_2$ of degree $2^{r-1} = 2^{k-3}$ in $a_1$, $2^{r-2} = 2^{k-4}$ in $a_2$, $\dots$, and $1$ in $a_r$ (total degree $2^r - 1 = 2^{k-2} - 1$; note that for $k \ge 5$, intermediate arguments $a_2, \dots, a_{r-1}$ also have degree $> 1$ rather than being multilinear). Over $\mathbb{F}_2$, a polynomial of degree at most $d_s$ in argument $a_s$ vanishes identically iff it vanishes on all tuples with $\operatorname{wt}(a_s) \le d_s$ (at most $\prod_{s=1}^r O(n^{d_s}) = O(n^{2^{k-2}-1})$ tuples in total). Evaluating $W_r M_\pi(a_1) v$ across $\dim(V_{\mathrm{inv}}) \le n$ basis vectors takes $O(n^2)$ bit-vector operations ($O(n^3)$ scalar operations) per tuple for fixed $k$, giving $O(n^{2^{k-2}+2})$ bit-vector / $O(n^{2^{k-2}+3})$ scalar operations. Specifically for $k = 4$ ($r = 2$), $P(a_1, a_2; v) = M_\pi(a_1) M_{\pi^{-1}}(a_2) M_\pi(a_1) v$ is linear in $a_2$ and quadratic in $a_1$, so its ANF coefficients are precisely the diagonal terms $a_1 = e_i$ and cross terms $a_1 = e_i + e_j$ at $a_2 = e_k$. Precomputing $u_{i, k, v} := M_{\pi^{-1}}(e_k) M_\pi(e_i) v$ for a basis of $V_{\mathrm{inv}}$ ($\le n$ vectors) takes $O(n^4)$ bit-vector operations ($O(n^5)$ scalar ops), and evaluating $M_\pi(e_j) u_{i, k, v} + M_\pi(e_i) u_{j, k, v}$ across all $\binom{n}{2} n \cdot \dim(V_{\mathrm{inv}}) \le n^4$ tuples $(i < j, k, v)$ takes $O(n)$ bit-vector operations ($O(n^2)$ scalar ops) per tuple, totaling **$O(n^5)$ bit-vector operations** ($O(n^6)$ scalar $\mathbb{F}_2$ operations). $\blacksquare$

### Corollary 1.2 (Nilpotency Necessary Condition for $U_\pi \in \mathcal{C}_\infty(n)$ at $d = 2$)
*If $\deg(\pi), \deg(\pi^{-1}) \le 2$ and $U_\pi \in \mathcal{C}_{r+2}(n)$, then for every $a_1, b \in \mathbb{F}_2^n$, the matrix $A(a_1, b) = M_\pi(a_1) M_{\pi^{-1}}(b)$ satisfies $A(a_1, b)^{2^{r-1}} = 0$. In particular, $U_\pi \in \mathcal{C}_\infty(n)$ implies that $A(a_1, b)$ is nilpotent for all $a_1, b \in \mathbb{F}_2^n$.*

*Proof.* Set $a_2 = a_3 = \dots = a_r = b$ in Theorem 1(2). By induction $W_r(a_1; b, \dots, b) = A(a_1, b)^{2^{r-1} - 1}$. Because $\operatorname{im}(M_{\pi^{-1}}(b)) \subseteq V_{\mathrm{inv}}$, we have $\operatorname{im}(A(a_1, b)) = M_\pi(a_1)\operatorname{im}(M_{\pi^{-1}}(b)) \subseteq M_\pi(a_1)(V_{\mathrm{inv}})$. Hence $A(a_1, b)^{2^{r-1} - 1} M_\pi(a_1)|_{V_{\mathrm{inv}}} = 0$ implies $A(a_1, b)^{2^{r-1}} = A(a_1, b)^{2^{r-1} - 1} A(a_1, b) = 0$. $\blacksquare$

---

## 3. Theorem 2: Exact Uniform $O(n^4 \log n)$ Algorithm for Clifford-Dressed Multi-Controlled Affine $d = 2$ Permutations

We say that a permutation $\pi \in S_{2^n}$ with $\deg(\pi), \deg(\pi^{-1}) \le 2$ is **quasi-controlled-affine** if it is affine-equivalent ($L \circ \pi \circ R$ for $L, R \in \mathrm{AGL}(n, \mathbb{F}_2)$) to a multi-controlled affine quadratic permutation
$$\tilde{\pi}(x, c) = \bigl(M(c)\, x + b(c),\; c\bigr) \qquad (x \in \mathbb{F}_2^m,\; c \in \mathbb{F}_2^s,\; m + s = n),$$
where $M(c) = M_0 + \sum_{j=1}^s c_j \widetilde{N}_j \in \mathrm{GL}_m(\mathbb{F}_2)$ for all $c \in \mathbb{F}_2^s$, $\deg(b) \le 2$, and $\deg(\tilde{\pi}^{-1}) \le 2$. This class strictly generalizes all Clifford-dressed single-controlled Clifford permutations of Xu–Wang (2026) (`XW26`, Proposition 8 & Theorem 3), arbitrary multi-controlled linear/affine quadratic permutations (with non-commuting linear layers and quadratic shifts $b(c)$), and non-members such as $\mathrm{TOF}_{1,2,3}\mathrm{TOF}_{1,3,2}$.

### Lemma 2.1 (Polynomial-Time Recognition of Quasi-Controlled-Affine Form)
*Given degree-$\le 2$ ANFs of $\pi$ and $\pi^{-1}$, one can decide in deterministic $O(n^4)$ time whether $\pi$ is quasi-controlled-affine, and if so construct explicit $L, R \in \mathrm{AGL}(n, \mathbb{F}_2)$ putting $\tilde{\pi} = L \circ \pi \circ R$ into normalized form $\tilde{\pi}(x, c) = ((I_m + \sum_{j=1}^s c_j N_j) x + b(c),\; c)$ with $\tilde{\pi}(0, 0) = (0, 0)$ and $\tilde{\pi}^{-1}(y, c) = ((I_m + \sum_{j=1}^s c_j K_j) y + b'(c),\; c)$.*

*Proof.* Shift $\pi$ by $\pi(0)$ so $\pi(0) = 0$, and compute the subspace of affine output functionals
$$L_1(\pi) := \bigl\{ \lambda \in (\mathbb{F}_2^n)^* : \deg(\lambda \circ \pi) \le 1 \bigr\}$$
by solving the homogeneous linear system of $\binom{n}{2}$ equations in $n$ variables over $\mathbb{F}_2$ requiring every degree-2 monomial of $\sum_i \lambda_i \pi_i$ to vanish ($O(n^4)$ time). Let $s := \dim L_1(\pi)$ and $m := n - s$. For a basis $\lambda_1, \dots, \lambda_s$ of $L_1(\pi)$, the linear forms $\mu_j := \lambda_j \circ \pi$ are linearly independent (since $\pi$ is a bijection). Completing $\{\lambda_j\}$ and $\{\mu_j\}$ to bases of $(\mathbb{F}_2^n)^*$ yields $L, R \in \mathrm{GL}_n(\mathbb{F}_2)$ such that $\hat{\pi}(x, c) := (L \circ \pi \circ R)(x, c) = (\hat{\pi}_x(x, c),\; c)$ for $x \in \mathbb{F}_2^m, c \in \mathbb{F}_2^s$.

If $\pi$ is affine-equivalent to $(M_{\mathrm{old}}(c_{\mathrm{old}}) x_{\mathrm{old}} + b_{\mathrm{old}}(c_{\mathrm{old}}), c_{\mathrm{old}})$, then every coordinate of $c_{\mathrm{old}}$ lies in $L_1(\pi)$, so moving any additional affine target coordinates from $x_{\mathrm{old}}$ into $c$ converts their products with $c_{\mathrm{old}}$ into quadratic terms purely in $c$ and can never introduce a target-target quadratic monomial $x_i x_j$. Conversely, $\hat{\pi}$ has no quadratic monomial $x_i x_j$ ($0 \le i < j < m$) if and only if $\hat{\pi}_x(x, c) = M(c) x + b(c)$ is affine in $x$ for every $c$. Finally, since $\hat{\pi}$ is a bijection on the slice $c = 0$, $M_0 := M(0) \in \mathrm{GL}_m(\mathbb{F}_2)$; left-multiplying the $x$-block by $M_0^{-1}$ (which is a Clifford permutation preserving $\mathcal{C}_k(n)$ for all $k \ge 2$) normalizes $M(c) = I_m + \sum_{j=1}^s c_j N_j$ and $M(c)^{-1} = I_m + \sum_{j=1}^s c_j K_j$. $\blacksquare$

### Theorem 2 (Exact Commutation Collapse and $O(n^4 \log n)$ Uniform Decision & Exact-Level Algorithm)
*Let $\tilde{\pi}(x, c) = ((I_m + N(c))x + b(c),\; c)$ and $\tilde{\pi}^{-1}(y, c) = ((I_m + K(c))y + b'(c),\; c)$ be a normalized quasi-controlled-affine $d = 2$ bijection, with $N(c) = \sum_{j=1}^s c_j N_j$ and $K(c) = \sum_{j=1}^s c_j K_j$. Set $S_j := N_j + K_j \in M_m(\mathbb{F}_2)$ and $S(c) := \sum_{j=1}^s c_j S_j$. Then:*
1. *(Algebraic commutation identities)* *For all $j, k, a, b \in \{1, \dots, s\}$ and all $c_1, c_2 \in \mathbb{F}_2^s$:*
   $$N_j K_j = K_j N_j = S_j, \qquad N_j K_k = N_k K_j, \qquad K_j N_k = K_k N_j,$$
   $$S_j S_k = S_k S_j, \qquad S_j (N_a K_b) = (N_a K_b) S_j, \qquad S(c_1) = N(c_1) K(c_1).$$
2. *(Exact Frobenius multilinear collapse)* *For every $r \ge 2$, every $c_1, \dots, c_r \in \mathbb{F}_2^s$, and every $v \in \mathbb{F}_2^m$,*
   $$W_r\bigl((x_1, c_1); (x_2, c_2), \dots, (x_r, c_r)\bigr)\, M_{\tilde{\pi}}(x_1, c_1)\,(v, 0) = \Bigl(S(c_1)^{2^{r-2}} S(c_2)^{2^{r-3}} \cdots S(c_{r-1})^{2^0} N(c_r)\, v,\; 0\Bigr),$$
   *where $S(c)^{2^t} = \sum_{j=1}^s c_j S_j^{2^t}$ is linear in $c$ by the characteristic-2 Frobenius endomorphism.*
3. *(Exact uniform $O(n^4 \log n)$ algorithm)* *Let $V_{\mathrm{inv}} \subseteq \mathbb{F}_2^m$ be the span of all columns of $K_1, \dots, K_s$ together with all quadratic coefficient vectors of $b'(c)$. Define the descending chain of subspaces $U_0 \supseteq U_1 \supseteq \cdots \subseteq \mathbb{F}_2^m$ by*
   $$U_0 := \sum_{j=1}^s N_j(V_{\mathrm{inv}}), \qquad U_t := \sum_{j=1}^s S_j^{2^{t-1}}(U_{t-1}) \quad (t \ge 1).$$
   *Let $t_{\max} := \lceil \log_2 \max(m, 2) \rceil + 1$. Assuming $\tilde{\pi}$ is non-affine ($\ell_n(U_{\tilde{\pi}}) \ge 3$):*
   - *If $U_0 = \{0\}$, then $\ell_n(U_{\tilde{\pi}}) = 3$.*
   - *If $U_{t_{\max}} = \{0\}$ and $U_0 \neq \{0\}$, then $U_{\tilde{\pi}} \in \mathcal{C}_\infty(n)$ with exact level $\ell_n(U_{\tilde{\pi}}) = \min\{ t \ge 1 : U_t = \{0\} \} + 3$.*
   - *If $U_{t_{\max}} \neq \{0\}$, then $U_{\tilde{\pi}} \notin \mathcal{C}_\infty(n)$ (equivalently, some $I_m + N_j$ is not unipotent).*
   *The entire recognition and computation runs in deterministic $O(n^4 + s m^3 \log m) = O(n^4 \log n)$ time uniformly across arbitrary growing levels $\ell_n(U_\pi)$ and non-members.*

*Proof.*
**(1)** Expanding $(I_m + \sum_j c_j N_j)(I_m + \sum_k c_k K_k) = I_m$ in ANF over $\mathbb{F}_2$ (using $c_j^2 = c_j$) equates the coefficient of $c_j$ to $N_j + K_j + N_j K_j = 0$, i.e., $N_j K_j = N_j + K_j = S_j$, and the coefficient of $c_j c_k$ ($j < k$) to $N_j K_k + N_k K_j = 0$, i.e., $N_j K_k = N_k K_j$. Expanding $(I_m + \sum_k c_k K_k)(I_m + \sum_j c_j N_j) = I_m$ similarly gives $K_j N_j = S_j$ and $K_j N_k = K_k N_j$. By bilinearity, $N(c_1) K(c_2) = N(c_2) K(c_1)$, $K(c_1) N(c_2) = K(c_2) N(c_1)$, and $N(c) K(c) = N(c) + K(c) = S(c)$. For any $j, a, b$:
$$N_a K_b S_j = N_a (K_b N_j) K_j = (N_a K_j)(N_b K_j) = (N_j K_a)(N_j K_b) = N_j (K_a N_j) K_b = N_j K_j N_a K_b = S_j N_a K_b.$$
Setting $a = b = k$ immediately gives $S_k S_j = S_j S_k$.

**(2)** For $\tilde{\pi}(x, c) = ((I_m + N(c))x + b(c), c)$, the output of $B_{\tilde{\pi}}$ and $B_{\tilde{\pi}^{-1}}$ has zero $c$-component, and on any vector $(v, 0) \in \mathbb{F}_2^m \times \{0\}$, we have $M_{\tilde{\pi}}(x_1, c_1)(v, 0) = (N(c_1) v, 0)$ and $M_{\tilde{\pi}^{-1}}(x_2, c_2)(v, 0) = (K(c_2) v, 0)$—both completely independent of $x_1, x_2$ and of $b, b'$. Thus on $\mathbb{F}_2^m \times \{0\}$, $A((x_1, c_1), (x_2, c_2))$ acts as $N(c_1) K(c_2)$. We induct on $r \ge 2$:
- Base $r = 2$: $W_2 N(c_1) v = N(c_1) (K(c_2) N(c_1)) v = N(c_1) (K(c_1) N(c_2)) v = S(c_1) N(c_2) v$.
- Step $r - 1 \to r$: Since $W_r N(c_1) v = W_{r-1} N(c_1) K(c_r) \cdot W_{r-1} N(c_1) v$, applying the inductive hypothesis to both $W_{r-1} N(c_1)$ factors gives
  $$\Bigl(S(c_1)^{2^{r-3}} \cdots S(c_{r-2}) N(c_{r-1}) K(c_r)\Bigr) \Bigl(S(c_1)^{2^{r-3}} \cdots S(c_{r-2}) N(c_{r-1}) v\Bigr).$$
  By (1), every $S(c_i)$ commutes with every $S(c_j)$ and with $N(c_{r-1}) K(c_r)$, so collecting $S$-powers on the left yields
  $$S(c_1)^{2^{r-2}} \cdots S(c_{r-2})^{2^1} \underbrace{N(c_{r-1}) K(c_r) N(c_{r-1})}_{= S(c_{r-1}) N(c_r)} v = S(c_1)^{2^{r-2}} \cdots S(c_{r-1})^{2^0} N(c_r) v.$$
Because $S_1, \dots, S_s$ pairwise commute over $\mathbb{F}_2$, the Frobenius identity $(A + B)^{2^t} = A^{2^t} + B^{2^t}$ gives $S(c)^{2^t} = \sum_{j=1}^s c_j S_j^{2^t}$.

**(3)** By (2) and Theorem 1(2), $U_{\tilde{\pi}} \in \mathcal{C}_{r+2}(n)$ ($r \ge 2$) holds if and only if the multilinear operator $(c_1, \dots, c_r, v) \mapsto S(c_1)^{2^{r-2}} \cdots S(c_{r-1})^{2^0} N(c_r) v$ vanishes for all $c_1, \dots, c_r \in \mathbb{F}_2^s$ and $v \in V_{\mathrm{inv}}$. By multilinearity, this holds if and only if
$$S_{j_1}^{2^{r-2}} S_{j_2}^{2^{r-3}} \cdots S_{j_{r-1}}^{2^0} N_{j_r} v = 0 \qquad \forall j_1, \dots, j_r \in \{1, \dots, s\},\; \forall v \in V_{\mathrm{inv}},$$
which is by induction on $t = r - 1$ literally the condition $U_{r-1} = \{0\}$. Note that $S_j(U_0) \subseteq U_0$ for all $j$, because $S_j N_a v = N_a K_j N_j v \in N_a(\operatorname{im}(K_j)) \subseteq N_a(V_{\mathrm{inv}}) \subseteq U_0$, so $U_0 \supseteq U_1 \supseteq U_2 \supseteq \cdots$ is descending.
- If every $S_j$ is nilpotent on $U_0$, then since $\dim(U_0) \le m$, $S_j^m|_{U_0} = 0$. Since $2^{t_{\max} - 1} = 2^{\lceil \log_2 \max(m, 2) \rceil} \ge m$, every $S_j^{2^{t_{\max} - 1}}|_{U_0} = 0$, forcing $U_{t_{\max}} = \sum_j S_j^{2^{t_{\max}-1}}(U_{t_{\max}-1}) \subseteq \sum_j S_j^{2^{t_{\max}-1}}(U_0) = \{0\}$.
- Conversely, if some $S_j$ is not nilpotent on $U_0$, then $S_j^{2^t - 1}(U_0) \neq \{0\}$ for every $t \ge 1$. Since $S_j^{2^{t-1}} \cdots S_j^1(U_0) = S_j^{2^t - 1}(U_0) \subseteq U_t$, we have $U_t \neq \{0\}$ for all $t \ge 1$, so $U_{\tilde{\pi}} \notin \mathcal{C}_\infty(n)$. (Moreover, any generalized eigenvector of $S_j = N_j K_j$ with nonzero eigenvalue lies in $N_j(\operatorname{im}(K_j)) \subseteq U_0$, so $S_j|_{U_0}$ is nilpotent iff $S_j = N_j^2(I_m + N_j)^{-1}$ is nilpotent iff $I_m + N_j$ is unipotent.)

Each step $t \in \{1, \dots, t_{\max}\}$ applies $s$ matrices of size $m \times m$ to a basis of size $\le m$ and squares $s$ matrices, taking $O(s m^3)$ operations per step, for total runtime $O(n^4 + s m^3 \log m) = O(n^4 \log n)$. $\blacksquare$

---

## 4. Theorem 3: Sylow $2$-Group / Strictly Triangular Equivalence, $O(n^{d+3})$ Canonical Filtration, and Sharp $d = 2$ Level Ceiling

### Theorem 3.1 (Sylow $2$-Group / Strictly Triangular Equivalence)
*For every $n \ge 1$ and every permutation $\pi \in S_{2^n}$, define $H_1(\pi) := \langle \mathcal{T}_n, \pi \mathcal{T}_n \pi^{-1} \rangle \le S_{2^n}$. The following are equivalent:*
1. *$H_1(\pi)$ is a $2$-group.*
2. *There exist Clifford permutations $L, R \in \mathrm{AGL}(n, \mathbb{F}_2)$ such that $\tilde{\pi} := L \circ \pi \circ R$ is **strictly triangular**:*
   $$\tilde{\pi}_j(x_0, \dots, x_{n-1}) = x_j + f_j(x_{j+1}, \dots, x_{n-1}) \qquad (j = 0, 1, \dots, n-1).$$
*Moreover, whenever (1)/(2) holds, $U_\pi \in \mathcal{C}_\infty(n)$. (Thus Theorem 3.1 provides a **sufficient** condition for membership $U_\pi \in \mathcal{C}_\infty(n)$—which is also necessary for $U_\pi \in \mathcal{C}_3(n)$ as noted in `#3866` Theorem 2(b)—while the general converse $U_\pi \in \mathcal{C}_\infty(n) \implies H_1(\pi)$ is a $2$-group is left open here.)*

*Proof.*
**(1) $\implies$ (2):** A Sylow $2$-subgroup $P \le S_{2^n}$ is the automorphism group of a complete binary tree on the $2^n$ leaves $\mathbb{F}_2^n$, i.e., a nested chain of partitions $\mathcal{B}_0, \mathcal{B}_1, \dots, \mathcal{B}_n$ where $\mathcal{B}_i$ partitions $\mathbb{F}_2^n$ into $2^{n-i}$ blocks of size $2^i$. Since $H_1(\pi)$ is a $2$-group, $H_1(\pi) \le P$ for some Sylow $2$-subgroup $P$. Because $\mathcal{T}_n \le H_1(\pi)$ acts regularly and preserves each $\mathcal{B}_i$, the block $V_i \in \mathcal{B}_i$ containing $0$ is a subgroup (linear subspace) of $\mathbb{F}_2^n$ of dimension $i$, and the blocks of $\mathcal{B}_i$ are its cosets $y + V_i$. Similarly, $\pi \mathcal{T}_n \pi^{-1} \le P$ means $\mathcal{T}_n$ preserves $\pi^{-1}(\mathcal{B}_i)$, so the blocks of $\pi^{-1}(\mathcal{B}_i)$ are the cosets of a flag of subspaces $0 = W_0 \subset W_1 \subset \cdots \subset W_n = \mathbb{F}_2^n$ ($\dim W_i = i$). Choosing $L, R \in \mathrm{AGL}(n, \mathbb{F}_2)$ mapping $V_i$ and $W_i$ onto $\operatorname{span}(e_0, \dots, e_{i-1})$ (and fixing $0$), $\tilde{\pi} := L \circ \pi \circ R$ maps cosets of $\operatorname{span}(e_0, \dots, e_{i-1})$ to cosets of $\operatorname{span}(e_0, \dots, e_{i-1})$ for all $i$. Thus $\tilde{\pi}_j(x)$ depends only on $(x_j, x_{j+1}, \dots, x_{n-1})$, and bijectivity on every fixed slice $(x_{j+1}, \dots, x_{n-1})$ forces $\tilde{\pi}_j(x) = x_j + f_j(x_{j+1}, \dots, x_{n-1})$ over $\mathbb{F}_2$.

**(2) $\implies$ (1):** A strictly triangular permutation $\tilde{\pi}$ preserves the cosets of $V_i = \operatorname{span}(e_0, \dots, e_{i-1})$ for all $i$, so both $\mathcal{T}_n$ and $\tilde{\pi} \mathcal{T}_n \tilde{\pi}^{-1}$ lie in the Sylow $2$-subgroup preserving the standard binary tree; hence $H_1(\tilde{\pi})$ is a $2$-group. Since $L, R \in N_{S_{2^n}}(\mathcal{T}_n)$, $H_1(\pi) = L^{-1} H_1(\tilde{\pi}) L$ is also a $2$-group.

**(1)/(2) $\implies U_\pi \in \mathcal{C}_\infty(n)$:** We give two independent proofs.
- *2-Group Nilpotency Proof:* Let $\mathcal{D}_4 := \{ \mathrm{diag}(i^{g(x)}) : g : \mathbb{F}_2^n \to \mathbb{Z}_4 \} \cong \mathbb{Z}_4^{2^n}$, which has order $2^{2^{n+1}}$. When $H_1(\pi)$ is a $2$-group, the semidirect product $\widehat{H} := \mathcal{D}_4 \rtimes H_1(\pi)$ is a finite $2$-group containing $\mathcal{P}_n$ and $U_\pi \mathcal{P}_n U_\pi^\dagger$, so the quotient $\overline{H} := \widehat{H} / \{\pm 1, \pm i\}$ is nilpotent of some finite class $c$. Since $\overline{\mathcal{P}_n} := \mathcal{P}_n / \{\pm 1, \pm i\}$ is abelian, writing $U_1 := \mathcal{F}_{U_\pi}[P_1] \in \overline{H}$ and inducting on $m \ge 1$ gives $U_m = g_m P_m$ in $\overline{H}$ with $g_m \in \gamma_m(\overline{H})$ (the $m$-th term of the lower central series), because $(g_m P_m) P_{m+1} (g_m P_m)^{-1} = g_m P_{m+1} g_m^{-1} = [g_m, P_{m+1}] P_{m+1}$ in $\overline{H}$. At $m = c + 1$, $\gamma_{c+1}(\overline{H}) = \{1\}$, so $U_{c+1} \in \mathcal{P}_n$ and thus $U_\pi \in \mathcal{C}_{c+2}(n) \subset \mathcal{C}_\infty(n)$.
- *Inductive Hadamard-Diagonalization Proof:* By Clifford invariance it suffices to check strictly triangular $\tilde{\pi}$. Induct on $n$: coordinate $x_0$ appears only in $\tilde{\pi}_0(x) = x_0 + f_0(x_1, \dots, x_{n-1})$, never in $\tilde{\pi}_1, \dots, \tilde{\pi}_{n-1}$. Conjugating qubit $0$ by Hadamard $H_0$ gives $H_0 U_{\tilde{\pi}} H_0 = D_{x_0 f_0(x_1, \dots, x_{n-1})} \cdot (I_2 \otimes U_{\tilde{\pi}'})$, where $\tilde{\pi}'$ is strictly triangular on $n - 1$ qubits. Since $D_{x_0 f_0} \in \mathcal{C}_n(n)$ and $U_{\tilde{\pi}'} \in \mathcal{C}_\infty(n-1)$ by induction, Anderson (2024, Theorem A.10: $PD \in \mathcal{C}_\infty \iff P, D \in \mathcal{C}_\infty$) yields $U_{\tilde{\pi}} \in \mathcal{C}_\infty(n)$. $\blacksquare$

### Theorem 3.2 (Canonical $O(n^{d+3})$ Triangularization Algorithm for Every Fixed $d \ge 2$)
*Fix $d \ge 2$. Given degree-$\le d$ ANFs of $\pi$ (with $\pi(0) = 0$ after shift), define inductively subspaces $L_t, M_t \subseteq (\mathbb{F}_2^n)^*$ starting from $L_0 = M_0 = \{0\}$ by*
$$L_{t+1} := \bigl\{ \lambda \in (\mathbb{F}_2^n)^* : \text{every degree-}\ge 2\text{ monomial of } \lambda \circ \pi \text{ lies in } \operatorname{Alg}(M_t) \bigr\},$$
$$M_{t+1} := M_t + \bigl\{ \operatorname{lin}(\lambda \circ \pi) : \lambda \in L_{t+1} \bigr\},$$
*where $\operatorname{lin}(p)$ denotes the degree-1 part of $p$ (computed in coordinates adapting to $M_t$). Then $\pi$ is affine-equivalent to a strictly triangular permutation if and only if $L_T = (\mathbb{F}_2^n)^*$ for some $T \le n$. Moreover, this filtration runs in deterministic $O(n^{d+3})$ time and explicitly outputs $L, R \in \mathrm{AGL}(n, \mathbb{F}_2)$ realizing the strict triangularization.*

*Proof.*
- ($\Leftarrow$) Suppose $L_T = (\mathbb{F}_2^n)^*$. At each step $t$, choose complementary coordinates to $M_t$ and pick output functionals in $L_{t+1} \setminus L_t$; their nonlinear monomials depend solely on $M_t$-coordinates, while their linear parts modulo $M_t$ must be linearly independent because $\pi$ is a bijection. Applying an invertible linear map within each block puts $L \circ \pi \circ R$ into strict triangular form.
- ($\Rightarrow$) Conversely, suppose $L \circ \pi \circ R$ is strictly triangular with output flag $V_0 \subset \cdots \subset V_n$ and input flag $W_0 \subset \cdots \subset W_n$, so $\tilde{\pi}_j(x) = x_j + f_j(x_{j+1}, \dots, x_{n-1})$. By induction on $k = 0, 1, \dots, n$, we show $V_{n-k}^\perp \subseteq L_k$ and $W_{n-k}^\perp \subseteq M_k$: the base $k = 0$ is trivial, and if $W_{n-k}^\perp = \operatorname{span}(x_{n-k}^*, \dots, x_{n-1}^*) \subseteq M_k$, then $y_{n-k-1} = x_{n-k-1} + f_{n-k-1}(x_{n-k}, \dots, x_{n-1})$ has every degree-$\ge 2$ monomial supported in $M_k$ and linear part $x_{n-k-1}$ modulo $M_k$, placing $y_{n-k-1}^* \in L_{k+1}$ and $x_{n-k-1}^* \in M_{k+1}$. At $k = n$, $L_n = (\mathbb{F}_2^n)^*$.
- *Runtime:* There are at most $n$ iterations. At each step, changing basis on $O(n^d)$ monomials takes $O(n^{d+2})$ operations and finding the nullspace of an $O(n^d) \times n$ binary matrix takes $O(n^{d+2})$ operations, yielding $O(n^{d+3})$ total time. $\blacksquare$

### Theorem 3.3 (Sharp Universal Logarithmic Level Ceiling for Affine-Equivalent Strictly Triangular $(2, 2)$-Pairs)
*For every $n \ge 3$ and every permutation $\pi \in S_{2^n}$ that is affine-equivalent to a strictly triangular permutation and has **both ANFs of degree at most two** ($\deg(\pi) \le 2$ and $\deg(\pi^{-1}) \le 2$),*
$$\ell_n(U_\pi) \le \lceil \log_2(n - 1) \rceil + 2.$$
*This upper bound is **exactly tight** for every $n \ge 3$ (saturated by the Xu–Wang Jordan-block controlled-CNOT family). In particular, every affine-equivalent strictly triangular pair $(\pi, \pi^{-1})$ with $\deg(\pi), \deg(\pi^{-1}) \le 2$ on $n \le 5$ qubits satisfies $\ell_n(U_\pi) \le 4$, and on $n \le 9$ qubits satisfies $\ell_n(U_\pi) \le 5$.*

*Proof.* By Clifford invariance, replace $\pi$ by its strictly triangular form $\tilde{\pi}_j(x) = x_j + f_j(x_{j+1}, \dots, x_{n-1})$ ($j = 0, \dots, n - 1$). Note that $\tilde{\pi}^{-1}$ is also strictly triangular of degree $\le 2$. Because any Boolean function of at most $1$ variable over $\mathbb{F}_2$ is affine, the last two coordinates $\tilde{\pi}^{-1}_{n-1}(y) = y_{n-1}$ and $\tilde{\pi}^{-1}_{n-2}(y) = y_{n-2} + g_{n-2}(y_{n-1})$ have degree $\le 1$. Therefore every vector $v \in V_{\mathrm{inv}} = \operatorname{im}(B_{\tilde{\pi}^{-1}})$ is supported on coordinates $\{0, 1, \dots, n - 3\}$ (maximum nonzero index $\le n - 3$).

For every $a \in \mathbb{F}_2^n$, the strictly triangular structure implies that $M_{\tilde{\pi}}(a)$ and $M_{\tilde{\pi}^{-1}}(a)$ are strictly upper triangular in the standard basis: each maps $e_k$ into $\operatorname{span}\{e_0, \dots, e_{k-1}\}$, strictly decreasing the maximum nonzero index by at least $1$. Hence:
- $M_{\tilde{\pi}}(a_1) v$ has maximum index $\le n - 4$;
- each matrix $A(a_1, a_j) = M_{\tilde{\pi}}(a_1) M_{\tilde{\pi}^{-1}}(a_j)$ strictly decreases the maximum index by at least $2$;
- since $W_r(a_1; a_2, \dots, a_r)$ is a product of $2^{r-1} - 1$ matrices $A(a_1, a_j)$, the vector $W_r(a_1; a_2, \dots, a_r) M_{\tilde{\pi}}(a_1) v$ has maximum nonzero index at most
  $$(n - 4) - 2(2^{r-1} - 1) = n - 2 - 2^r.$$
Choosing $r = \lceil \log_2(n - 1) \rceil$ yields $2^r \ge n - 1 > n - 2$, so $n - 2 - 2^r < 0$ and thus $W_r(a_1; a_2, \dots, a_r) M_{\tilde{\pi}}(a_1)|_{V_{\mathrm{inv}}} = 0$ identically. By Theorem 1(2), $U_\pi \in \mathcal{C}_{r+2}(n) = \mathcal{C}_{\lceil \log_2(n-1) \rceil + 2}(n)$. Tightness for every $n \ge 3$ follows immediately from Xu–Wang (2026, Theorem 3 & Corollary 2). $\blacksquare$

---

## 5. Theorem 4: Minimal $6$-Qubit Counterexample to Single-Qubit Pauli Generator Testing for $\mathcal{C}_4$ at $d = 2$

For $\mathcal{C}_3(n)$, because $\mathcal{C}_2(n)$ is a group, checking the $2n$ single-qubit Pauli conjugates $U_\pi X_i U_\pi^\dagger, U_\pi Z_i U_\pi^\dagger \in \mathcal{C}_2(n)$ is both necessary and sufficient. Theorem 1's Corollary 1.1 shows that for $\mathcal{C}_4(n)$ at $d = 2$, weight-$2$ cross terms $a_1 = e_i + e_j$ also appear. We prove that weight-$2$ Pauli checks are genuinely indispensable—and identify the exact minimum qubit number $n = 6$.

### Theorem 4 (Minimal $6$-Qubit Single-Qubit $\mathcal{C}_4$ Fooler at $d = 2$)
*Define the $6$-qubit strictly triangular permutation $\pi : \mathbb{F}_2^6 \to \mathbb{F}_2^6$ by*
$$\begin{aligned}
y_5 &= x_5, & y_4 &= x_4, & y_3 &= x_3 + x_4 x_5, \\
y_2 &= x_2 + x_3 x_4, & y_1 &= x_1 + x_2 x_4 + x_3 x_4, & y_0 &= x_0 + x_2 x_3 + x_1 x_5.
\end{aligned}$$
*Then:*
1. *Its exact inverse $\pi^{-1}$ is also strictly quadratic ($\deg(\pi) = \deg(\pi^{-1}) = 2$):*
   $$\begin{aligned}
   x_5 &= y_5, & x_4 &= y_4, & x_3 &= y_3 + y_4 y_5, \\
   x_2 &= y_2 + y_3 y_4 + y_4 y_5, & x_1 &= y_1 + y_2 y_4, & x_0 &= y_0 + y_2 y_3 + y_3 y_4 + y_1 y_5 + y_4 y_5.
   \end{aligned}$$
2. *$\pi$ has canonical filtration depth $T = 5$ and is **not** affine-equivalent to any multi-controlled affine permutation (since $L_1(\pi) = \operatorname{span}(e_4^*, e_5^*)$ and $y_0$ contains the target-target quadratic monomial $x_2 x_3$).*
3. *All $12$ single-qubit Pauli conjugates satisfy $U_\pi X_i U_\pi^\dagger \in \mathcal{C}_3(6)$ (exact levels $1, 2, 3, 3, 3, 3$ for $i = 0, \dots, 5$) and $U_\pi Z_i U_\pi^\dagger \in \mathcal{C}_2(6)$.*
4. *Yet the weight-$2$ Pauli conjugate $U_\pi (X_4 X_5) U_\pi^\dagger \notin \mathcal{C}_3(6)$, and $U_\pi \in \mathcal{C}_5(6) \setminus \mathcal{C}_4(6)$, so $\ell_6(U_\pi) = 5$ (saturating Theorem 3.3's ceiling $\lceil \log_2 5 \rceil + 2 = 5$).*
5. *Among all affine-equivalent strictly triangular pairs $(\pi, \pi^{-1})$ with both $\deg(\pi) \le 2$ and $\deg(\pi^{-1}) \le 2$, $n = 6$ is **strictly minimal** for this phenomenon.*

*Proof.*
**(1)** Direct substitution verifies $\pi^{-1}(\pi(x)) = x$: specifically, $x_3 = y_3 + y_4 y_5$, $x_2 = y_2 + (y_3 + y_4 y_5) y_4 = y_2 + y_3 y_4 + y_4 y_5$, $x_1 = y_1 + (x_2 + x_3) y_4 = y_1 + (y_2 + y_3 + y_3 y_4) y_4 = y_1 + y_2 y_4$, and in $x_0 = y_0 + x_2 x_3 + x_1 y_5$, the cubic terms $y_2 y_4 y_5$ from $x_2 x_3 = (y_2 + y_3 y_4 + y_4 y_5)(y_3 + y_4 y_5) = y_2 y_3 + y_2 y_4 y_5 + y_3 y_4 + y_4 y_5$ and $x_1 y_5 = y_1 y_5 + y_2 y_4 y_5$ cancel identically over $\mathbb{F}_2$.

**(2)** Since $x_4 x_5, x_3 x_4, x_2 x_4 + x_3 x_4, x_2 x_3 + x_1 x_5$ are linearly independent quadratic polynomials, $L_1(\pi) = \operatorname{span}(e_4^*, e_5^*)$. Modulo $(x_4, x_5)$, $y_0$ retains $x_2 x_3$, proving $\pi$ is not quasi-controlled-affine. Each filtration step adds one coordinate $y_3, y_2, y_1, y_0$, giving depth $T = 5$.

**(3)–(4)** For $Z_i$, $\deg(\pi^{-1}) = 2 \implies U_\pi Z_i U_\pi^\dagger \in \mathcal{C}_2(6) \subset \mathcal{C}_3(6)$. For $X_i$ ($i = 0, \dots, 5$), direct evaluation of the bilinear operators $M_\pi(a_1)$ and $M_{\pi^{-1}}(a_2)$ shows that $M_\pi(e_i) M_{\pi^{-1}}(a_2) M_\pi(e_i)|_{V_{\mathrm{inv}}} = 0$ for every $i \in \{0, \dots, 5\}$ and every $a_2 \in \mathbb{F}_2^6$: the unique length-3 path from $V_{\mathrm{inv}}$ to $e_0$ is
$$e_3 \xrightarrow{M_\pi(a_1):\; (a_1)_4} e_2 + e_1 \xrightarrow{M_{\pi^{-1}}(a_2):\; (a_2)_4} e_1 \xrightarrow{M_\pi(a_1):\; (a_1)_5} e_0,$$
whose coefficient is $(a_1)_4 (a_1)_5 (a_2)_4$. This vanishes whenever $(a_1)_4 = 0$ or $(a_1)_5 = 0$ (in particular, for every weight-1 vector $a_1 = e_i$, proving $U_\pi X_i U_\pi^\dagger \in \mathcal{C}_3(6)$ by Theorem 1), and equals $1$ at $a_1 = e_4 + e_5$, $a_2 = e_4$ (proving $U_\pi (X_4 X_5) U_\pi^\dagger \notin \mathcal{C}_3(6)$ and hence $U_\pi \notin \mathcal{C}_4(6)$). By Theorem 3.3, $\ell_6(U_\pi) \le \lceil \log_2(6 - 1) \rceil + 2 = 5$, whence $\ell_6(U_\pi) = 5$. Both the single-qubit $\mathcal{C}_3$ checks and the exhaustive $63 \times 63$ check for $\mathcal{C}_5(6)$ are independently confirmed in `submission/verify.py`.

**(5)** By Theorem 3.3, every affine-equivalent strictly triangular pair $(\pi, \pi^{-1})$ with $\deg(\pi), \deg(\pi^{-1}) \le 2$ on $n \le 5$ qubits satisfies $\ell_n(U_\pi) \le \lceil \log_2 4 \rceil + 2 = 4$, so no such pair on $n \le 5$ qubits can fail $\mathcal{C}_4(n)$. Thus $n = 6$ is strictly minimal within this class. (By comparison, accepted `#3866` Theorem 4(b) constructs a $13$-qubit strictly triangular $(2, 2)$-witness $\pi_{\mathrm{GF}}^{(4)}$ with $\ell_{13} = 5$ exhibiting the same single-qubit-vs.-weight-2 separation.) $\blacksquare$

---

## 6. Comparison with Accepted #3866 and Exact Remaining Open Frontier for PC-90411

### 6.1 Comparison with Earlier-Opened Accepted Submission #3866

The earlier-opened and now accepted solution **#3866** (Qian & Yu) resolves the main exact-level question of PC-90411 negatively for every fixed $d \ge 3$ ($\mathsf{NP}$-hardness, $\mathsf{coNP}$-hardness, and a $2^{\Omega(n)}$ ETH lower bound even when promised $U_\pi \in \mathcal{C}_\infty(n)$ and $\pi \in \mathcal{W}_n$, Theorem 1 & Corollary 1.1) and develops overlapping structural results at $d = 2$ and for Sylow triangularization. The table below maps each overlapping component and identifies the specific advances in this submission:

| Component | Accepted `#3866` (Qian & Yu) | This submission (`#4045`) & specific advances |
|---|---|---|
| **General $d \ge 3$ exact level** | Theorem 1 & Cor. 1.1: $\mathsf{NP}$-hard, $\mathsf{coNP}$-hard, and $2^{\Omega(n)}$ under ETH for every fixed $d \ge 3$ (even for strictly triangular $\pi \in \mathcal{W}_n$). | Not proved here; we update the open frontier below to reflect `#3866`'s conditional hardness resolution for all $d \ge 3$. |
| **$d = 2$ quadratic recurrence & fixed-level complexity** | Theorem 3 & Cor. 3.1: exact recurrence $M_{j+1} = M_j N_{b_j} M_j$, $O(n^7)$ scalar time for $\mathcal{C}_4(n)$. | Theorem 1 & Cor. 1.1: equivalent palindromic recurrence $W_r M_\pi(a_1)|_{V_{\mathrm{inv}}} = 0$; precomputing $M_{\pi^{-1}}(e_k) M_\pi(e_i) v$ on a basis of $V_{\mathrm{inv}}$ improves $\mathcal{C}_4(n)$ to **$O(n^5)$ bit-vector** ($O(n^6)$ scalar $\mathbb{F}_2$) operations, with exact total-degree fixed-$k$ accounting $O(n^{2^{k-2}+2})$ bit-vector / $O(n^{2^{k-2}+3})$ scalar. |
| **Controlled-affine $d = 2$ solver** | Theorem 4(a): $O(n^4 \log n)$ central-operator Frobenius collapse assuming split coordinates $(c, y)$. | Theorem 2 + **Lemma 2.1**: same $O(n^4 \log n)$ solver, plus **automatic deterministic $O(n^4)$ recognition and canonicalization** of arbitrary Clifford-dressed inputs via $L_1(\pi)$ and the absence of target-target quadratic monomials $x_i x_j$. |
| **Sylow $2$-group / flag algorithm & triangular level bound** | Theorem 2(b)–(c): $G_1(\pi)$ is a $2$-group iff $A \circ \pi \circ C \in \mathcal{W}_n$ (sufficient for $\mathcal{C}_\infty$, necessary for $\mathcal{C}_3$); $O(n^{d+3})$ Confluent Greedy Flag-Extraction. | Theorems 3.1–3.2 (blockwise canonical filtration in $O(n^{d+3})$) + **Theorem 3.3**: proves the **sharp universal logarithmic ceiling** $\ell_n(U_\pi) \le \lceil \log_2(n-1) \rceil + 2$ ($n \ge 3$) for *every* affine-equivalent strictly triangular pair $(\pi, \pi^{-1})$ with $\deg(\pi), \deg(\pi^{-1}) \le 2$ (extending beyond controlled-affine maps). |
| **Single-qubit $\mathcal{C}_4$ counterexample at $d = 2$** | Theorem 4(b): $13$-qubit strictly triangular $(2, 2)$-witness $\pi_{\mathrm{GF}}^{(4)}$ ($\ell_{13} = 5$). | **Theorem 4**: explicit **$6$-qubit** strictly triangular $(2, 2)$-witness ($\ell_6 = 5$), proved **strictly minimal** among affine-equivalent strictly triangular pairs with $\deg(\pi), \deg(\pi^{-1}) \le 2$ by Theorem 3.3. |

### 6.2 Exact Remaining Open Frontier

Combining our results with accepted `#3866`, two sharp open questions remain for PC-90411:

1. **Converse of Theorem 3.1 (Membership Characterization):** Theorem 3.1 gives a *sufficient* condition for $U_\pi \in \mathcal{C}_\infty(n)$ (and necessary for $\mathcal{C}_3(n)$); the general converse—whether every $U_\pi \in \mathcal{C}_\infty(n)$ has $H_1(\pi) = \langle \mathcal{T}_n, \pi \mathcal{T}_n \pi^{-1} \rangle$ a $2$-group (equivalently, is affine-equivalent to a strictly triangular permutation)—remains open here. By Theorem 3.2, for **any fixed degree class** $\mathcal{D}_d$ (such as all degree-$\le d$ permutations, or specifically $(2, 2)$-pairs) on which that converse holds, canonical filtration immediately yields a deterministic $O(n^{d+3})$ membership algorithm for $U_\pi \in \mathcal{C}_\infty(n)$ within that degree class (specifically $O(n^5)$ for $(2, 2)$-pairs).
2. **Exact-Level Complexity for General Non-Quasi-Controlled-Affine $(2, 2)$-Permutations ($d = 2$):** Whereas exact-level determination for every fixed $d \ge 3$ is conditionally intractable by `#3866` Theorem 1 & Corollary 1.1 ($\mathsf{NP}$-hard, $\mathsf{coNP}$-hard, and $2^{\Omega(n)}$ under ETH), the uniform complexity at **$d = 2$** remains open outside the quasi-controlled-affine class. Precisely, Theorem 2 solves in $O(n^4 \log n)$ time every $(2, 2)$-pair satisfying the **controlled-affine recognition criterion of Lemma 2.1** (after basis change via $L_1(\pi)$, $\hat{\pi}(x, c) = (\hat{\pi}_x(x, c), c)$ has no target-target quadratic monomials $x_i x_j$). Note that this recognized class already contains maps of arbitrary filtration depth $T \ge 3$—for example, the single-controlled map $(t, x_1, x_2, x_3) \mapsto (t, x_1 + t x_2, x_2 + t x_3, x_3)$ has quadratic inverse $(t, y_1 + t y_2 + t y_3, y_2 + t y_3, y_3)$ and filtration depth $T = 3$, yet satisfies Lemma 2.1 and is solved by Theorem 2. On affine-equivalent strictly triangular $(2, 2)$-pairs, Theorem 1 and Theorem 3.3 reduce exact-level determination to testing $W_r(a_1; a_2, \dots, a_r) M_\pi(a_1)|_{V_{\mathrm{inv}}} = 0$ across $r \le \lceil \log_2(n - 1) \rceil$; settling whether a uniform polynomial-time algorithm exists—or whether hardness holds—for general $(2, 2)$-pairs that fail Lemma 2.1 (i.e., have non-eliminable target-target quadratic monomials, as in Theorem 4 and `#3866` Theorem 4(b)) remains open.

---

## References

- Q. Qian and H.-M. Yu, *NP/coNP-hardness and ETH lower bound for $d \ge 3$ Clifford-hierarchy levels, with $O(n^{d+3})$ triangularization and $d = 2$ dichotomy*, Physics Commons accepted submission **#3866** (PC-90411), https://github.com/OpenRSI-Foundation/physics-commons/issues/3866.

- Z. He, L. Robitaille, and X. Tan, *Characterization of Permutation Gates in the Third Level of the Clifford Hierarchy*, TQC 2026, LIPIcs **389**, 2:1–2:17 (2026), `arXiv:2510.04993v1`.
- Y. Xu and X. Wang, *Controlled jump in the Clifford hierarchy* (2026), `arXiv:2602.22201v1`.
- J. T. Anderson and M. Weippert, *Controlled Gates in the Clifford Hierarchy* (2024; v3, 2025), `arXiv:2410.04711v3`.
- J. T. Anderson, *On Groups in the Qubit Clifford Hierarchy*, Quantum **8**, 1370 (2024), `arXiv:2212.05398v2`.
- J. T. Anderson, A. Connelly, and M. Lovejoy-Johnson, *Affine Equivalence in the Clifford Hierarchy*, accepted in *Quantum* (2026), `arXiv:2507.14370v3`.
