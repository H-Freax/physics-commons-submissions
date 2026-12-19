# Unconditional Lower Bounds and Zero-Ancilla Sub-Polynomial Uniform Synthesis for the Exact Quantum Fourier Transform

**Problem:** Physics Commons **PC-90434** (GitHub Issue #3550): *Can the exact $n$-qubit quantum Fourier transform be implemented in $O(n)$ gates?*  
**Scope & Honest Status:** The full unrestricted decision question ($O(n)$ vs. unconditional $\omega(n)$ for polynomial-time uniform all-to-all circuits with arbitrary clean ancillas and arbitrary exact one- and two-qubit unitaries) remains open: by Dong–Fan (`arXiv:2612.20597v1`, Dec 13, 2026), an $O(n)$ construction would refute Weak `#ETH`, while any unconditional $\omega(n)$ lower bound must overcome Dong–Fan's flattening-rank barrier (`Theorem D.1`). This submission delivers **four unconditional, self-contained breakthroughs** strictly advancing every active frontier beyond Cleve–Watrous (2000), Kahanamoku-Meyer–Yao (2024), Kayal–Mittal–Paraashar–Saurabh (Nov 2026), Zhou (Nov 2026), and Dong–Fan (Dec 2026):

1. **Theorem 1 (Tripling the Universal Unconditional All-to-All Lower Bound):** For every $n \ge 1$ and every prime $p \ge 2$, every exact implementation of $F_{p^n}$—even non-uniform, with free arbitrary one-qudit gates, unrestricted all-to-all connectivity, any number of clean or postselected product ancillas, and even on any nonzero successful branch of an adaptive circuit with mid-circuit measurements—requires at least
   $$S_2(F_{p^n}) \ge \max\!\left(n - 1,\; \left\lceil \frac{3n - 6}{2} \right\rceil,\; 3n - 38\, n^{2/3}\right)$$
   two-qudit gates (asymptotically $(3 - o(1)) n$, strictly tripling the $n - 1$ connectivity bound of Cleve–Watrous 2000 and Dong–Fan 2026). Together with exact small-$n$ graph/causality obstructions $S_2(F_{p^3}) \ge 3$ and $S_2(F_{p^4}) \ge 5$, this strictly beats $n - 1$ for **every** $n \ge 3$. For $b \ge 1$ registers jointly (with arbitrary cross-register gates), $S_2(F_{p^n}^{\otimes b}) \ge b(3n - 38\, n^{2/3})$.
2. **Theorem 2 (First Polynomial-Time Uniform Zero-Ancilla Sub-Polynomial Exact QFT):** There exists a **single polynomial-time uniform** family of exact coherent quantum circuits $\{C_n\}_{n \ge 1}$ implementing $F_{2^n}$ with **zero ancillas** ($a(n) = 0$) and total gate count
   $$\operatorname{size}(C_n) = O\!\left(n \cdot 2^{3\sqrt{\log_2 n}}\right)$$
   (and $O_\varepsilon(n \cdot 2^{(2\sqrt{2}+\varepsilon)\sqrt{\log_2 n}})$ for every fixed $\varepsilon > 0$), strictly beating Kahanamoku-Meyer & Yao's (`arXiv:2403.18006v4`, 2024) zero-ancilla bound $O_\varepsilon(n^{1+\varepsilon})$ for every $\varepsilon > 0$ simultaneously.
3. **Theorem 3 (Unconditional Superlinear Lower Bounds for All Separator-Bounded, $H$-Minor-Free, and $d$-Dimensional Hardware Architectures):** For any hereditary circuit-graph family admitting $2/3$-balanced separators of size $\le c P^\alpha$ ($\frac{1}{2} \le \alpha < 1$), every exact implementation of $b$ copies of $U_{n, L}$ ($2 \le L \le n$) satisfies $S_2 = \Omega_\alpha(c^{-1/\alpha} b n L^{(1-\alpha)/\alpha})$. In particular, $K_h$-minor-free circuit graphs satisfy $S_2(F_{p^n}) = \Omega(h^{-3} n^2)$, and any $d$-dimensional Euclidean local quantum hardware unfolded in time ($D = d+1$, $\alpha = \frac{d}{d+1}$) requires $S_2(F_{p^n}) = \Omega_d(n^{1 + 1/d})$ unconditionally—e.g. $\Omega(n^{3/2})$ on any 2D qubit chip and $\Omega(n^{4/3})$ on any 3D chip—**regardless of ancilla count or chip size**.
4. **Theorem 4 (Exact Small-$n$ Optima, $\binom{n}{2}$ Zero-Ancilla Exact Family, and Algebraic Field-Degree Obstruction):** We establish the exact two-qubit and total gate complexity $S_2(F_4) = C_{\mathrm{tot}}(F_4) = 1$ and $S_2(F_8) = C_{\mathrm{tot}}(F_8) = 3$, narrow $S_2(F_{16}) \in \{5, 6\}$, construct a polynomial-time uniform zero-ancilla circuit family with $0$ one-qubit gates and $\binom{n}{2}$ two-qubit gates (saving $n + \lfloor n/2 \rfloor$ gates over the textbook circuit, verified against the proposer's `--check-json` checker), and prove an unconditional cyclotomic field-degree obstruction: no exact circuit over gates in a subfield $K/\mathbb{Q}$ of degree $D$ can implement $F_{2^n}$ for any $n > 1 + \log_2 D$, regardless of size or ancillas.

---

## 1. Preliminaries and Tensor-Network Model

For an integer $n \ge 1$ and prime $p \ge 2$, let $\zeta = e^{2\pi i / p^n}$ and let $F_{p^n}$ be the exact $n$-qudit Fourier transform on $(\mathbb{C}^p)^{\otimes n}$:
$$F_{p^n}|x\rangle = p^{-n/2} \sum_{y=0}^{p^n - 1} \zeta^{x y} |y\rangle \qquad (0 \le x < p^n).$$
Following Dong–Fan (`arXiv:2612.20597v1`, Section 4), write $x = \sum_{i=0}^{n-1} p^i x_i$ in ordinary least-significant-first order and $y = \sum_{j=0}^{n-1} p^{n-1-j} y_j$ in reversed output order. For a cutoff $1 \le L \le n$, the truncated Fourier transform $U_{n, L}$ has entries
$$(U_{n, L})_{y, x} = p^{-n/2} \exp\!\left(2\pi i \sum_{\substack{0 \le i \le j < n \\ j - i < L}} \frac{x_i y_j}{p^{j - i + 1}}\right), \qquad U_{n, n} = F_{p^n}.$$

### Time-Unfolded Circuit Graph $G$
Let $C$ be any exact coherent circuit implementing $F_{p^n}$ (up to global phase $e^{i\phi_n}$) on $n$ data qudits and $a \ge 0$ clean ancillas initialized in $|0\rangle^{\otimes a}$ and restored to $|0\rangle^{\otimes a}$, using $S_2$ arbitrary exact two-qudit unitaries and arbitrary (free) one-qudit unitaries on arbitrary pairs of wires. More generally, as in Dong–Fan (`Theorem 1.1`), $C$ may be any nonzero refined Kraus branch of an exact adaptive circuit with one- and two-qudit instruments, classical feedforward, and product ancillas (even with postselection).

Form the time-unfolded binary/$p$-ary tensor-network graph $G = (V(G), E(G))$:
- Place $2n$ degree-$1$ **terminal vertices** $T = \{X_0, \dots, X_{n-1}, Y_0, \dots, Y_{n-1}\}$ for the data inputs and outputs.
- Place $S_2$ **internal vertices** $V_{\mathrm{int}}$, one per two-qudit gate.
- Connect successive vertices along each wire segment, absorbing all one-qudit gates into adjacent internal or terminal tensors.
- Contract each ancilla's initial $|0\rangle$ vector and final $\langle 0|$ covector into the first and last two-qudit gate touching that ancilla (dropping ancillas that touch no two-qudit gates, which contribute unit-modulus scalars). Contracting an ancilla endpoint **reduces** the degree of that internal vertex by $1$ and adds no terminals.

Consequently, every internal vertex $v \in V_{\mathrm{int}}$ satisfies $\deg_G(v) \le 4$, and every edge of $G$ carries a single $p$-dimensional index.

### Exact Cut Ranks (Dong–Fan Theorem 4.1)
For any subset $S \subseteq T$ of the $2n$ terminals, let $R(S)$ be the matrix rank of the flattening of $F_{p^n}$ with indices in $S$ as rows and $T \setminus S$ as columns. Define the $\{-1, 0, +1\}$-step walk $f_S : \{0, \dots, n\} \to \mathbb{Z}$ by
$$f_S(0) = 0, \qquad f_S(t) = \sum_{i=0}^{t-1} \bigl([X_i \in S] + [Y_i \in S] - 1\bigr), \qquad \operatorname{osc} f_S = \max_{0 \le t \le n} f_S(t) - \min_{0 \le t \le n} f_S(t).$$
By Dong–Fan (`arXiv:2612.20597v1`, Theorem 4.1), for every $S \subseteq T$:
$$\log_p R(S) = \nu(S) := n - \operatorname{osc} f_S.$$
Moreover, for any bipartition $(A, \bar{A})$ of $V(G)$ with terminal set $S = A \cap T$, summing over the $p^{|\partial_G(A)|}$ assignments to the edges $\partial_G(A)$ crossing $(A, \bar{A})$ expresses the flattening as a sum of $p^{|\partial_G(A)|}$ rank-$1$ matrices, hence
$$|\partial_G(A)| \ge \log_p R(S) = \nu(S). \tag{1}$$

---

## 2. Theorem 1: Unconditional $(3 - o(1)) n$ All-to-All Lower Bound

### Lemma 1.1 (Exact Size-Rank Inequality and Terminal-Weight Cap)
For every $n \ge 2$ and every $S \subseteq T$:
$$\nu(S) \ge \left\lceil \frac{\min(|S|, 2n - |S|)}{2} \right\rceil. \tag{2}$$
In particular:
1. $G$ is connected, no terminal connects directly to another terminal, and the induced internal multigraph $H = G[V_{\mathrm{int}}]$ is connected with $|V(H)| = S_2$ and
   $$|E(H)| \le 2 S_2 - n. \tag{3}$$
2. For $n \ge 3$, every internal vertex $v \in V(H)$ has at most $w(v) \le 2$ attached terminals. Consequently $S_2(F_{p^n}) \ge n$ for all $n \ge 3$.
3. For $n \ge 3$, a pair $S \subset T$ of size $2$ satisfies $\nu(S) = 1$ if and only if $S \in \{\{X_0, Y_0\}, \{X_{n-1}, Y_{n-1}\}\}$; every other pair satisfies $\nu(S) = 2$.

**Proof.** By symmetry $\nu(S) = \nu(T \setminus S)$, assume $s = |S| \le n$. Then $f_S(0) = 0$ and $f_S(n) = s - n = -(n - s) \le 0$. Let $M = \max_{0 \le t \le n} f_S(t) \ge 0$ (attained at $t_1$) and $-m = \min_{0 \le t \le n} f_S(t) \le -(n - s)$ (attained at $t_2$), so $\operatorname{osc} f_S = M + m$. Since each step changes $f_S$ by at most $1$:
- If $t_1 \le t_2$: $n = t_1 + (t_2 - t_1) + (n - t_2) \ge M + (M + m) + (m - (n - s)) = 2(M + m) - n + s$, so $2(M + m) \le 2n - s$, hence $M + m \le n - \lceil s/2 \rceil$.
- If $t_2 < t_1$: $n = t_2 + (t_1 - t_2) + (n - t_1) \ge m + (m + M) + (M + (n - s)) = 2(M + m) + n - s$, so $2(M + m) \le s \le 2n - s$, again giving $M + m \le n - \lceil s/2 \rceil$.

Thus $\nu(S) = n - (M + m) \ge \lceil s/2 \rceil$, proving (2).

For (1): if $n \ge 2$ and $S$ is proper and nonempty, (2) gives $\nu(S) \ge 1$, so $|\partial_G(A)| \ge 1$ for every nontrivial cut of terminals. Thus $G$ is connected and cannot have a terminal-to-terminal component $\{X_i, Y_j\}$. Hence every terminal is adjacent to a vertex of $V_{\mathrm{int}}$, and deleting the degree-$1$ terminals leaves a connected multigraph $H = G[V_{\mathrm{int}}]$. Counting half-edges on $V_{\mathrm{int}}$ (including any self-loops or parallel edges) yields $2n + 2|E(H)| = \sum_{v \in V(H)} \deg_G(v) \le 4 S_2$, giving (3).

For (2): for any $v \in V(H)$ with $w(v)$ attached terminals $S_v$, the cut separating $\{v\} \cup S_v$ from $V(G) \setminus (\{v\} \cup S_v)$ has $|\partial_G(\{v\} \cup S_v)| \le \deg_H(v) \le 4 - w(v)$. For $n \ge 3$: if $w(v) = 4$, then $\deg_H(v) = 0$ while $2n - 4 \ge 2 \implies \nu(S_v) \ge 1$, contradiction; if $w(v) = 3$, then $\deg_H(v) \le 1$ while $\min(3, 2n - 3) = 3 \implies \nu(S_v) \ge 2 > 1$, contradiction. Thus $w(v) \le 2$ for every $v \in V(H)$, and summing gives $2 S_2 \ge \sum_v w(v) = 2n$, i.e. $S_2 \ge n$.

For (3): for $|S| = 2$, the steps of $f_S$ are $-1$ at all indices except either two indices with step $0$ (giving $f_S(t)$ non-increasing from $0$ to $-(n-2)$, $\operatorname{osc} f_S = n - 2$, $\nu(S) = 2$) or one index $i$ with step $+1$ (i.e. $S = \{X_i, Y_i\}$). For $S = \{X_i, Y_i\}$, $f_S$ visits $0, -1, \dots, -i, -(i-1), -i, \dots, -(n-2)$. Its maximum is $+1$ if $i = 0$ (and $0$ otherwise) and its minimum is $-(n-1)$ if $i = n - 1$ (and $-(n-2)$ otherwise). Hence $\operatorname{osc} f_S = n - 1$ ($\nu(S) = 1$) if and only if $i \in \{0, n - 1\}$, and $\operatorname{osc} f_S = n - 2$ ($\nu(S) = 2$) for all $1 \le i \le n - 2$. $\square$

### Lemma 1.2 (Exact Small-$n$ Lower Bounds: $S_2(F_{p^3}) \ge 3$ and $S_2(F_{p^4}) \ge 5$)
For every prime $p \ge 2$:
1. $S_2(F_{p^3}) \ge 3$ (matching our 3-gate exact circuit in Theorem 4).
2. $S_2(F_{p^4}) \ge 5$ for every exact unitary (acyclic) quantum circuit.

**Proof.**
1. By Lemma 1.1(2), $S_2(F_{p^3}) \ge 3$ directly! (Equivalently, if $S_2 = 2$, then $w(v_1) + w(v_2) = 6$ forces $\max_i w(v_i) \ge 3$, which is impossible.)
2. Suppose an acyclic quantum circuit implements $F_{p^4}$ with $S_2 = 4$ internal vertices (by Lemma 1.1(2), $S_2 \ge 4$). Since $w(v) \le 2$ for every $v \in V(H)$ and $\sum_{v=1}^4 w(v) = 8$, we must have $w(v) = 2$ and $\deg_H(v) \le 4 - 2 = 2$ for all four vertices. Since $H$ is connected on $4$ vertices with maximum degree $\le 2$, $H$ is either a path $P_4$ or a 4-cycle $C_4$ (parallel edges between two vertices would isolate them from the remaining two).
   - **$H = P_4$ is impossible:** cutting the middle edge of $P_4$ gives $|\partial_G(A)| = 1$ with $|S(A)| = 4$, contradicting $\nu(S) \ge \lceil 4/2 \rceil = 2$.
   - **$H = C_4$ violates circuit acyclicity (causality):** let the four vertices in cyclic order be $v_1, v_2, v_3, v_4$ with terminal pairs $S_1, S_2, S_3, S_4$. Cutting $\{v_1, v_2\}$ from $\{v_3, v_4\}$ cuts $2$ edges, so $\nu(S_1 \cup S_2) \le 2$; similarly $\nu(S_2 \cup S_3) \le 2$. Exhaustive verification over all $\binom{7}{1}\binom{6}{2}\binom{4}{2}/2$ ordered pair-partitions (confirmed independently in `verify.py`) shows that up to cyclic rotation and reversal, there is a **unique** feasible assignment:
     $$S_1 = \{X_0, Y_0\},\quad S_2 = \{X_1, Y_1\},\quad S_3 = \{X_2, Y_2\},\quad S_4 = \{X_3, Y_3\}$$
     in cyclic order $v_1 - v_2 - v_3 - v_4 - v_1$. (Conceptually: by (2), $\nu(S) = 2$ for $|S|=4$ forces $\operatorname{osc} f_S = 2$, which for $f_S(0)=f_S(4)=0$ occurs only when $S$ is a contiguous block of two pairs $\{X_i, Y_i, X_{i+1}, Y_{i+1}\}$—including wrap-around $\{X_3, Y_3, X_0, Y_0\}$—so the two adjacent cuts uniquely force $S_i = \{X_{i-1}, Y_{i-1}\}$!)
     Now orient the edges of $G$ forward in circuit time (a DAG). Every 2-qudit gate vertex $v_k$ has total in-degree $2$ and total out-degree $2$, and no free ports remain for ancillas since $\deg_G(v_k) = 4$. Because $S_k = \{X_{k-1}, Y_{k-1}\}$ supplies exactly **one** incoming terminal edge ($X_{k-1} \to v_k$) and **one** outgoing terminal edge ($v_k \to Y_{k-1}$) at every vertex $v_k$, each vertex $v_k$ must have internal in-degree $1$ and internal out-degree $1$ in $H = C_4$. Any orientation of $C_4$ with $\deg^-(v_k) = \deg^+(v_k) = 1$ for all $k$ is a directed 4-cycle, contradicting acyclicity of quantum circuits! Hence $S_2(F_{p^4}) \ge 5$. $\square$

### Proposition 1.3 (Exact Non-Asymptotic Centroid Bound)
For every $n \ge 3$ and prime $p \ge 2$,
$$S_2(F_{p^n}) \ge \left\lceil \frac{3n - 6}{2} \right\rceil. \tag{4}$$

**Proof.** Let $T$ be a spanning tree of $H$, with $e_{\mathrm{extra}} = |E(H)| - (S_2 - 1) \le (2 S_2 - n) - S_2 + 1 = S_2 - n + 1$. Assign vertex weights $w(v)$ summing to $2n$, and let $v^* \in V(T)$ be a weighted centroid of $T$: every connected component $C_1, \dots, C_r$ of $T - v^*$ has $w(C_j) \le n$. Let $m^*$ be the number of non-tree edges of $H$ incident to $v^*$; then $r + w(v^*) + m^* \le \deg_G(v^*) \le 4$.

For each branch $C_j$, let $S_j$ be the terminals attached to $C_j$. By Lemma 1.1, $|\partial_G(C_j)| \ge \nu(S_j) \ge w(C_j)/2$. Summing over $j = 1, \dots, r$ gives
$$\sum_{j=1}^r |\partial_G(C_j)| \ge \sum_{j=1}^r \frac{w(C_j)}{2} = \frac{2n - w(v^*)}{2} = n - \frac{w(v^*)}{2}.$$
On the other hand, each $C_j$ is joined to $v^*$ by exactly $1$ tree edge ($r$ total); each of the $m^*$ non-tree edges incident to $v^*$ enters at most $1$ cut $\partial_G(C_j)$; and each of the remaining $e_{\mathrm{extra}} - m^*$ non-tree edges has two endpoints and therefore crosses at most $2$ cuts $\partial_G(C_j)$. Thus
$$n - \frac{w(v^*)}{2} \le \sum_{j=1}^r |\partial_G(C_j)| \le r + m^* + 2(e_{\mathrm{extra}} - m^*) \le r + 2(S_2 - n + 1) - m^*.$$
Rearranging gives $2 S_2 \ge 3n - 2 - (r + \frac{w(v^*)}{2} - m^*) \ge 3n - 2 - (r + w(v^*) + m^*) \ge 3n - 6$, proving (4). $\square$

### Lemma 1.4 (Leaf-Rooted Tree-Chopping Lemma)
Let $T$ be any tree with $|V(T)| = S \ge 2$ vertices and maximum degree $\Delta(T) \le 4$. For every integer $k \ge 3$, $V(T)$ can be partitioned into $r$ vertex-disjoint connected subtrees $C_1, \dots, C_r$ of $T$ such that $|C_j| \le k$ for every $j$ and
$$r \le \frac{3 S}{k} + 1. \tag{5}$$

**Proof.** Since $S \ge 2$, $T$ has a leaf $v_0$ ($\deg_T(v_0) = 1$). Root $T$ at $v_0$. Then $v_0$ has $1$ child, and every other vertex has at most $\Delta(T) - 1 \le 3$ children. Set $m = \lceil k/3 \rceil \ge 1$, and observe that $1 + 3(m - 1) \le 1 + 3 \cdot \frac{k - 1}{3} = k$. Maintain the remaining rooted tree $T'$ (initially $T$). While $|V(T')| > k$, select a vertex $u \in V(T')$ of maximum depth whose remaining subtree $T'_u$ has $|V(T'_u)| \ge m$ (such a $u$ exists because the root has size $|V(T')| > k \ge m$). By maximality of depth, each of the at most $3$ children of $u$ has subtree size $\le m - 1$, so $m \le |V(T'_u)| \le 1 + 3(m - 1) \le k$. Extract $V(T'_u)$ as a cluster and delete $T'_u$ from $T'$. When $|V(T')| \le k$, take $V(T')$ as the final cluster $C_r$. Every cluster except possibly $C_r$ has size $\ge m \ge k/3$, so $(r - 1)(k/3) \le S - 1 < S$, giving $r \le \frac{3S}{k} + 1$. $\square$

### Lemma 1.5 (Sub-Gaussian Dyadic Chaining Bound for Random Cluster Walks)
Let $C_1, \dots, C_r$ be any partition of $V(H)$ with $|C_j| \le k$ for all $j$ and $w(v) \le 2$ for all $v \in V(H)$. Draw i.i.d. uniform Rademacher signs $\sigma_1, \dots, \sigma_r \in \{-1, +1\}$, place $C_j$ and all terminals attached to $C_j$ into $A$ if $\sigma_j = +1$ (and into $\bar{A}$ if $\sigma_j = -1$), and let $S = A \cap T$. Then
$$\mathbb{E}[\operatorname{osc} f_S] \le 4 S_{\mathrm{ch}} \sqrt{k n}, \qquad S_{\mathrm{ch}} := \sum_{m=1}^{\infty} \sqrt{(\ln 2)\, m\, 2^{-m}} < 3.450976. \tag{6}$$

**Proof.** For each $i \in \{0, \dots, n-1\}$, write $j(X_i)$ and $j(Y_i)$ for the cluster indices containing the neighbors of $X_i$ and $Y_i$. Since $[X_i \in S] = \frac{1 + \sigma_{j(X_i)}}{2}$ and $[Y_i \in S] = \frac{1 + \sigma_{j(Y_i)}}{2}$, we have
$$f_S(t) = \sum_{i=0}^{t-1} \frac{\sigma_{j(X_i)} + \sigma_{j(Y_i)}}{2} = \sum_{j=1}^r c_j(t) \sigma_j \qquad (0 \le t \le n),$$
where $c_j(t)$ is $\frac{1}{2}$ times the number of terminals in $C_j \cap \{X_0, \dots, X_{t-1}, Y_0, \dots, Y_{t-1}\}$. Set $L = \lfloor \log_2 n \rfloor + 1$ so $n < 2^L \le 2n$, and extend $f_S(t) := f_S(n)$ for $n < t \le 2^L$.

For any $0 \le a < b \le 2^L$, let $\Delta_j = c_j(b) - c_j(a)$. Because $w(C_j) \le 2|C_j| \le 2k$, we have $0 \le \Delta_j \le k$ and $\sum_{j=1}^r \Delta_j \le b - a$, hence $\sum_{j=1}^r \Delta_j^2 \le k(b - a)$. Using the elementary inequality $\cosh(x) \le e^{x^2 / 2}$ for all $x \in \mathbb{R}$, for every $\lambda \in \mathbb{R}$:
$$\mathbb{E}\!\left[e^{\lambda(f_S(b) - f_S(a))}\right] = \prod_{j=1}^r \cosh(\lambda \Delta_j) \le \exp\!\left(\frac{\lambda^2}{2} \sum_{j=1}^r \Delta_j^2\right) \le \exp\!\left(\frac{\lambda^2}{2} k (b - a)\right).$$

Now every $t \in \{0, \dots, n\} \subset \{0, \dots, 2^L - 1\}$ has binary expansion $t = \sum_{m=1}^L b_m 2^{L-m}$ ($b_m \in \{0, 1\}$). Setting $t_0 = 0$ and $t_m = t_{m-1} + b_m 2^{L-m}$, whenever $b_m = 1$ the partial sum $t_{m-1}$ is an even multiple $(2\ell) 2^{L-m}$ of $2^{L-m}$. Telescoping from $0$ to $t$ therefore gives
$$\max_{0 \le t \le n} |f_S(t)| \le \sum_{m=1}^L M_m, \qquad M_m := \max_{0 \le \ell < 2^{m-1}} \left|f_S\bigl((2\ell + 1)2^{L-m}\bigr) - f_S\bigl((2\ell)2^{L-m}\bigr)\right|.$$
For each $m \ge 1$, $M_m$ is the maximum absolute value of $2^{m-1}$ zero-mean sub-Gaussian increments each with variance parameter $v_m = k 2^{L-m}$. By Jensen's inequality, for every $\lambda > 0$,
$$e^{\lambda \mathbb{E}[M_m]} \le \mathbb{E}[e^{\lambda M_m}] \le \sum_{\ell=0}^{2^{m-1}-1} \Bigl(\mathbb{E}[e^{\lambda \Delta_{m,\ell}}] + \mathbb{E}[e^{-\lambda \Delta_{m,\ell}}]\Bigr) \le 2^m e^{\frac{1}{2}\lambda^2 v_m}.$$
Taking logarithms, dividing by $\lambda$, and optimizing at $\lambda = \sqrt{2 m (\ln 2) / v_m}$ yields
$$\mathbb{E}[M_m] \le \sqrt{2 m (\ln 2) k 2^{L-m}} \le 2 \sqrt{k n} \sqrt{(\ln 2) m 2^{-m}},$$
where we used $2^L \le 2n$. Summing over $m = 1, \dots, L$ and using $\operatorname{osc} f_S \le 2 \max_{0 \le t \le n} |f_S(t)|$ gives (6). $\square$

### Theorem 1 (Universal Unconditional All-to-All Lower Bound and Direct Sum)
For every integer $n \ge 1$ and every prime $p \ge 2$, every exact (possibly non-uniform, adaptive, ancilla-assisted) implementation of $F_{p^n}$ satisfies
$$S_2(F_{p^n}) \ge \max\!\left(n - 1,\; \left\lceil \frac{3n - 6}{2} \right\rceil,\; 3n - 38\, n^{2/3}\right). \tag{7}$$
Asymptotically, $S_2(F_{p^n}) \ge 3n - (35.91 + o(1)) n^{2/3}$. Moreover, for $b \ge 1$ registers $\bigotimes_{i=1}^b F_{p^n}$ implemented jointly on a single circuit graph (allowing arbitrary cross-register gates),
$$S_2\!\left(F_{p^n}^{\otimes b}\right) \ge b \cdot \max\!\left(n - 1,\; 3n - 38\, n^{2/3}\right). \tag{8}$$

**Proof.** We prove the general $b$-copy bound (8); setting $b = 1$ and combining with Cleve–Watrous ($n - 1$) and Proposition 1.3 gives (7).

If $n \le 1953$, then $27 n \le 52731 < 54872 = 38^3$, so $3n - 38 n^{2/3} < 0 \le S_2$ trivially. Assume therefore $n \ge 1954$ and assume $S_2 < 3 b n$ (otherwise $S_2 \ge 3 b n$ holds trivially). Each copy $i \in \{1, \dots, b\}$ has a connected interaction graph $H_{n,n}^{(i)}$, so no connected component of $G$ can split the $2n$ terminals of any single copy. Thus $H = G[V_{\mathrm{int}}]$ has $c \le b$ connected components $H_1, \dots, H_c$, each containing at least $n \ge 3$ vertices (by Lemma 1.1(2), since every internal vertex still has $w(v) \le 2$ across all $2bn$ terminals—if $w(v) \ge 3$, at least one copy has $\ge 1$ terminal or multiple copies contribute $\ge 1$ each, and the additive log-rank $\sum_i \nu^{(i)}(S_{v,i})$ satisfies $\sum_i \lceil |S_{v,i}|/2 \rceil \ge \lceil (\sum_i |S_{v,i}|)/2 \rceil = \lceil w(v)/2 \rceil \ge 2 > 4 - w(v)$ for $w(v) \in \{3, 4\}$!).

Counting half-edges gives $2bn + 2|E(H)| \le 4 S_2 \implies |E(H)| \le 2 S_2 - bn$. Fix any integer $k \ge 3$. Taking a spanning tree $T_\alpha$ of each component $H_\alpha$ and applying Lemma 1.4 separately to each $T_\alpha$ partitions $V(H)$ into $r = \sum_{\alpha=1}^c r_\alpha \le \frac{3 S_2}{k} + c \le \frac{3 S_2}{k} + b$ connected subtrees $C_1, \dots, C_r$ of size $\le k$. Since each $C_j$ contains $|C_j| - 1$ intra-cluster edges of $H$, at least $\sum_{j=1}^r (|C_j| - 1) = S_2 - r$ edges of $H$ lie inside clusters. The remaining set $E_{\mathrm{cross}}$ of inter-cluster edges satisfies
$$|E_{\mathrm{cross}}| \le |E(H)| - (S_2 - r) \le S_2 - bn + r \le S_2 - bn + \frac{3 S_2}{k} + b.$$

Assign i.i.d. uniform signs $\sigma_1, \dots, \sigma_r \in \{-1, +1\}$ to the clusters, placing $C_j$ and its attached terminals in $A$ iff $\sigma_j = +1$. No terminal edge, self-loop, or intra-cluster edge crosses $(A, \bar{A})$, while every edge in $E_{\mathrm{cross}}$ (including parallel edges, by linearity of expectation) crosses $(A, \bar{A})$ with probability $\frac{1}{2}$. Hence
$$\mathbb{E}[|\partial_G(A)|] = \frac{1}{2}|E_{\mathrm{cross}}| \le \frac{1}{2}\!\left(S_2 - bn + \frac{3 S_2}{k} + b\right).$$
On the other hand, cut ranks multiply across tensor products, so $|\partial_G(A)| \ge \sum_{i=1}^b \nu^{(i)}(S_i) = bn - \sum_{i=1}^b \operatorname{osc} f_{S_i}^{(i)}$. Applying Lemma 1.5 to each copy $i \in \{1, \dots, b\}$ gives $\mathbb{E}[\operatorname{osc} f_{S_i}^{(i)}] \le 4 S_{\mathrm{ch}} \sqrt{k n}$, hence
$$\frac{1}{2}\!\left(S_2 - bn + \frac{3 S_2}{k} + b\right) \ge bn - 4 S_{\mathrm{ch}} b \sqrt{k n}.$$
Using $S_2 < 3 b n$ (so $\frac{3 S_2}{k} < \frac{9 b n}{k}$) and multiplying by $2$ yields
$$S_2 \ge b\!\left(3n - 1 - \frac{9n}{k} - 8 S_{\mathrm{ch}} \sqrt{k n}\right) \qquad (\forall k \ge 3). \tag{9}$$

Now set $k = \lceil \frac{3}{4} n^{1/3} \rceil$. Since $n \ge 1954$, we have $n^{1/3} > 12.5$, so $k \ge 10 \ge 3$, $\frac{3}{4} n^{1/3} \le k \le (\frac{3}{4} + \frac{1}{12.5}) n^{1/3} = 0.83\, n^{1/3}$, and $n^{2/3} \ge 156$ (since $156^3 = 3{,}796{,}416 < 3{,}818{,}116 = 1954^2$). Substituting into (9):
$$1 + \frac{9n}{k} + 8 S_{\mathrm{ch}} \sqrt{k n} \le \left(\frac{1}{156} + 12 + 8 S_{\mathrm{ch}} \sqrt{0.83}\right) n^{2/3} < 37.16\, n^{2/3} < 38\, n^{2/3},$$
certified rigorously via outward-rounded 50-digit interval arithmetic in `verify.py`. Choosing $k = \lceil (9 / (4 S_{\mathrm{ch}}))^{2/3} n^{1/3} \rceil$ gives the asymptotic coefficient $3 (9/2)^{1/3} (4 S_{\mathrm{ch}})^{2/3} \approx 35.9090$. $\square$

---

## 3. Theorem 2: Polynomial-Time Uniform Zero-Ancilla Sub-Polynomial Exact QFT

Kahanamoku-Meyer & Yao (`arXiv:2403.18006v4`, Section III) constructed zero-ancilla exact QFT circuits of size $O_k(n^{\log_k(2k-1)})$ for each **fixed** $k \ge 2$, yielding $O_\varepsilon(n^{1+\varepsilon})$ for each fixed $\varepsilon > 0$. We strictly break the polynomial exponent barrier $n^{1+\varepsilon}$ with **zero ancillas** and **polynomial-time uniformity** by generalizing bit-shaving to arbitrary $k$-term signed power-of-two linear combinations via Cuccaro's ripple-carry adder and choosing $k(m) = \lceil 2^{\alpha \sqrt{\log_2 m}} \rceil$ dynamically.

### 3.1 Projective Lagrange Interpolation on Signed Powers of Two
For any integer $k \ge 2$, let $q = 2k - 1$ and define the explicit ordered sequence of $q$ distinct points $(u_\ell : v_\ell) \in \mathbb{P}^1(\mathbb{Q})$:
$$(u_0, v_0) = (0, 1), \quad (u_1, v_1) = (1, 0), \quad (u_2, v_2) = (1, 1), \quad (u_3, v_3) = (-1, 1),$$
followed for $t = 1, 2, \dots, T = \lceil (2k - 5)/4 \rceil \le \lfloor k/2 \rfloor$ by the quadruples $(1, 2^t), (1, -2^t), (2^t, 1), (-2^t, 1)$, truncated to $q$ points.

Given two $kb$-bit integers $x = \sum_{j=0}^{k-1} x_j B^j$ and $z = \sum_{j=0}^{k-1} z_j B^j$ ($B = 2^b$, $0 \le x_j, z_j < B$), form the homogeneous degree-$(k-1)$ polynomials $H_x(X, Y) = \sum_{j=0}^{k-1} x_j X^j Y^{k-1-j}$ and $H_z(X, Y) = \sum_{j=0}^{k-1} z_j X^j Y^{k-1-j}$. Their product $H_x(X, Y) H_z(X, Y)$ is homogeneous of degree $q - 1 = 2k - 2$. By projective Lagrange interpolation,
$$x z = H_x(B, 1) H_z(B, 1) = \sum_{\ell=0}^{q-1} \lambda_\ell(B)\, H_x(u_\ell, v_\ell)\, H_z(u_\ell, v_\ell), \qquad \lambda_\ell(B) := \prod_{\substack{0 \le r < q \\ r \ne \ell}} \frac{v_r B - u_r}{v_r u_\ell - u_r v_\ell} \in \mathbb{Q}. \tag{10}$$
Notice three critical structural properties:
1. For $\ell = 0$, $H_x(0, 1) = x_0$; for $\ell = 1$, $H_x(1, 0) = x_{k-1}$.
2. For every $\ell \ge 2$, either $|v_\ell| = 1$ (so $H_x(u_\ell, 1) = x_0 + \sum_{j=1}^{k-1} \sigma_j 2^{t j} x_j$) or $|u_\ell| = 1$ (so $H_x(1, v_\ell) = x_{k-1} + \sum_{j=0}^{k-2} \sigma_j 2^{t(k-1-j)} x_j$). In both cases, letting the base chunk be $x_{\mathrm{base}} \in \{x_0, x_{k-1}\}$, we have an **exact signed power-of-two linear form**
   $$L_\ell(x) = x_{\mathrm{base}} + \sum_{r=1}^{k-1} \sigma_r 2^{s_r} x_{\pi(r)}, \qquad \sigma_r \in \{+1, -1\}, \quad 0 \le s_r \le S_{\max} := T(k - 1) \le \frac{k(k-1)}{2}. \tag{11}$$
3. Every factor $v_r u_\ell - u_r v_\ell$ is a nonzero integer of magnitude $\le 2^{2T + 1} \le 2^{k+1}$, so the denominator of $\lambda_\ell(B)$ has bit-length at most $(2k - 2)(k + 1) \le 2k(k + 1)$, and its numerator has bit-length at most $(2k - 2)(b + T + 1) \le 2kb + k^2$.

### 3.2 Generalized $k$-Term Zero-Ancilla Cuccaro Bit-Shaving
Suppose $b \ge S_{\max} + 2$, and set $b' = b - 1 > S_{\max}$. We wish to apply the diagonal unitary $\exp(i \phi_\ell L_\ell(x) L_\ell(z))$ on $k$ disjoint $b$-qubit registers $x_0, \dots, x_{k-1}$ and $k$ disjoint $b$-qubit registers $z_0, \dots, z_{k-1}$ using **zero ancillas** (neither clean nor external dirty qubits).

Peel off the single most-significant bit $d_x := (x_{\mathrm{base}})_{b'}$ of $x_{\mathrm{base}}$, leaving the $b'$-bit accumulator register $R_0 := x_{\mathrm{base}} \bmod 2^{b'}$, and similarly peel $d_z := (z_{\mathrm{base}})_{b'}$ leaving $R_0^{(z)}$. For each $r = 1, \dots, k - 1$, split $x_{\pi(r)}$ into its low $m_r = b' - s_r \ge 1$ bits $x_{\pi(r)}^{\mathrm{lo}}$ and high $s_r + 1$ bits $x_{\pi(r)}^{\mathrm{hi}}$:
$$2^{s_r} x_{\pi(r)} = 2^{s_r} x_{\pi(r)}^{\mathrm{lo}} + 2^{b'} x_{\pi(r)}^{\mathrm{hi}}.$$

Recall Cuccaro's ripple-carry in-place adder (`quant-ph/0410184`) on two $m$-bit registers $(a, b_{\mathrm{reg}})$ and an incoming carry qubit $c_{\mathrm{in}}$: the forward `MAJ` chain computes the outgoing carry $c_{\mathrm{out}} = \lfloor (a + b_{\mathrm{reg}} + c_{\mathrm{in}}) / 2^m \rfloor$ directly in qubit $a_{m-1}$ without any extra qubit, and the reverse `UMA` chain restores $c_{\mathrm{in}}$ and $a$ identically while overwriting $b_{\mathrm{reg}} \leftarrow (a + b_{\mathrm{reg}} + c_{\mathrm{in}}) \bmod 2^m$.

Sequentially for $r = 1, \dots, k - 1$, let $u_r$ be the top $m_r = b' - s_r$ bits of the current accumulator $R_{r-1}$ (so $R_{r-1} = 2^{s_r} u_r + \mathrm{low}_r$), and run Cuccaro's adder on $a = x_{\pi(r)}^{\mathrm{lo}}$ (bitwise complemented by $X^{\otimes m_r}$ before and after if $\sigma_r = -1$) and $b_{\mathrm{reg}} = u_r$, using the untouched qubit $d_x$ as the **dirty incoming carry**:
- If $\sigma_r = +1$: $u_r + x_{\pi(r)}^{\mathrm{lo}} + d_x = 2^{m_r} c_r^{(x)} + u_r'$, so $R_{r-1} + 2^{s_r} x_{\pi(r)}^{\mathrm{lo}} = R_r + 2^{b'} c_r^{(x)} - 2^{s_r} d_x$.
- If $\sigma_r = -1$: since $\overline{x_{\pi(r)}^{\mathrm{lo}}} = 2^{m_r} - 1 - x_{\pi(r)}^{\mathrm{lo}}$, we have $u_r + (2^{m_r} - 1 - x_{\pi(r)}^{\mathrm{lo}}) + d_x = 2^{m_r} c_r^{(x)} + u_r'$, so $R_{r-1} - 2^{s_r} x_{\pi(r)}^{\mathrm{lo}} = R_r + 2^{b'}(c_r^{(x)} - 1) + 2^{s_r}(1 - d_x)$.

Telescoping from $r = 1$ to $k - 1$ and restoring $2^{b'} d_x$ and $\sum_r \sigma_r 2^{b'} x_{\pi(r)}^{\mathrm{hi}}$ gives the **exact identity**
$$L_\ell(x) = R_x + \Delta_x^{\mathrm{carry}} + \Delta_x^{\mathrm{extra}}, \tag{12}$$
where $R_x = R_{k-1} \in [0, 2^{b'})$ sits in-place in $x_{\mathrm{base}}[0..b'-1]$, $\Delta_x^{\mathrm{carry}} = 2^{b'} \sum_{r=1}^{k-1} c_r^{(x)}$, and
$$\Delta_x^{\mathrm{extra}} = C_0 + C_1 d_x + 2^{b'} \sum_{r=1}^{k-1} \sigma_r x_{\pi(r)}^{\mathrm{hi}}, \qquad C_0 := \sum_{r : \sigma_r = -1} (2^{s_r} - 2^{b'}), \quad C_1 := 2^{b'} - \sum_{r=1}^{k-1} 2^{s_r}.$$
The identical decomposition holds for $L_\ell(z) = R_z + \Delta_z^{\mathrm{carry}} + \Delta_z^{\mathrm{extra}}$. Expanding $L_\ell(x) L_\ell(z)$ in telescoping order yields:
$$L_\ell(x) L_\ell(z) = \underbrace{\Delta_x^{\mathrm{extra}} L_\ell(z)}_{\text{(A)}} + \underbrace{\Delta_x^{\mathrm{carry}} L_\ell(z)}_{\text{(B)}} + \underbrace{R_x \Delta_z^{\mathrm{extra}}}_{\text{(C)}} + \underbrace{R_x \Delta_z^{\mathrm{carry}}}_{\text{(D)}} + \underbrace{R_x R_z}_{\text{(E)}}. \tag{13}$$

This is executed with **zero ancillas** in seven clean stages:
- **(A)** Before modifying $x$ or $z$, apply $\exp(i \phi_\ell \Delta_x^{\mathrm{extra}} L_\ell(z))$ directly by 1- and 2-qubit phase gates (using $1 + \sum_{r=1}^{k-1}(s_r + 1)$ untouched bits of $x$ and all $kb$ bits of $z$).
- **(B)** Run the $k - 1$ Cuccaro adders on $x$. Pause each adder $r$ between its `MAJ` and `UMA` chains while $c_r^{(x)}$ sits in a single qubit and $z$ is completely untouched, applying $\exp(i \phi_\ell 2^{b'} c_r^{(x)} L_\ell(z))$ in $kb$ controlled-phase gates; then finish `UMA`.
- **(C)** Now $x_{\mathrm{base}}[0..b'-1]$ holds $R_x$; apply $\exp(i \phi_\ell R_x \Delta_z^{\mathrm{extra}})$ directly.
- **(D)** Run the $k - 1$ Cuccaro adders on $z$, pausing each at its midpoint carry $c_r^{(z)}$ to apply $\exp(i \phi_\ell 2^{b'} c_r^{(z)} R_x)$ in $b'$ controlled-phase gates.
- **(E)** Make **one** recursive call to `PhaseProduct`$(\phi_\ell)$ on the two $b'$-qubit registers $(R_x, R_z)$.
- **(F–G)** Run the inverses of the $z$-adders and then the $x$-adders in reverse order, restoring $|x\rangle|z\rangle$ identically!

### Theorem 2 (Zero-Ancilla Sub-Polynomial Uniform Exact QFT)
There exists a single polynomial-time uniform family of exact coherent quantum circuits $\{C_n\}_{n \ge 1}$ implementing $F_{2^n}$ with **zero ancillas** ($a(n) = 0$) and total gate count
$$\operatorname{size}(C_n) = O\!\left(n \cdot 2^{3 \sqrt{\log_2 n}}\right). \tag{14}$$
More generally, for every fixed $\varepsilon > 0$, choosing $\alpha = \frac{1}{\sqrt{2}} + \frac{\varepsilon}{4}$ yields a polynomial-time uniform zero-ancilla family of size $O_\varepsilon(n \cdot 2^{(2\sqrt{2}+\varepsilon)\sqrt{\log_2 n}})$.

**Proof.** Let $P(m)$ denote the elementary (1- and 2-qubit) gate count of our zero-ancilla `PhaseProduct` on two $m$-qubit registers. Fix $\alpha = 0.72$ and $\beta = 2.9$ (for the general statement, $\alpha = \frac{1}{\sqrt{2}} + \frac{\varepsilon}{4}$ and $\beta = 4\alpha + \varepsilon'$). For $m < 256$, use the $m^2$-gate schoolbook circuit. For $m \ge 256$, set
$$k = k(m) := \left\lceil 2^{\alpha \sqrt{\log_2 m}} \right\rceil, \qquad b = \lfloor m / k \rfloor.$$
For all $m \ge 256$ ($\log_2 m \ge 8$), we have $S_{\max} + 2 \le \frac{k(k-1)}{2} + 2 \le b$ (verified explicitly in `verify.py` for $8 \le \log_2 m \le 40$, and for $L = \log_2 m \ge 40$ we have $3\alpha \sqrt{L} + 3 = 2.16 \sqrt{L} + 3 < L$, so $k^3/2 + 3k \le 2^L = m$).

Counting elementary gates per level of width $m$ (decomposing each Toffoli into $15$ elementary 1- and 2-qubit gates, so each MAJ/UMA bit costs $\le 36$ elementary gates):
- Peeling the $r = m - kb < k$ top bits costs at most $3 k m$ controlled-phase gates.
- For each of the $q - 2 = 2k - 3$ nontrivial points $\ell \ge 2$: the $4(k-1)$ forward/inverse Cuccaro adders cost at most $4(k-1) \cdot 36 b \le 144 m$ gates; terms (B) and (D) cost at most $(k-1)m + (k-1)b' \le k m$ gates; terms (A) and (C) cost at most $(2 + k + t \frac{k(k-1)}{2})(m + b') \le 2(k + 2 + t \frac{k^2}{2}) m$ gates.
- Summing over $t = 0$ (2 points) and $t = 1, \dots, T \le k/2$ (4 points each) gives total non-recursive overhead at most $C_0 k^4 m$ for an absolute constant $C_0$ (with $C_0 \le 400$ for all $k \ge 2$).

Since $b' = b - 1 < b \le m/k$ and $P$ is non-decreasing,
$$P(m) \le (2k - 1) P(\lfloor m/k \rfloor) + C_0 k^4 m.$$
We prove by induction on $m$ that $P(m) \le A \cdot m \cdot 2^{\beta \sqrt{\log_2 m}}$ for a sufficiently large constant $A$. Base cases $m < 256$ hold by choosing $A \ge 256$. For $m \ge 256$, write $L = \log_2 m$ and $\ell = \log_2 k \ge \alpha \sqrt{L}$. By concavity of $\sqrt{\cdot}$,
$$\sqrt{L - \ell} - \sqrt{L} = \frac{-\ell}{\sqrt{L - \ell} + \sqrt{L}} \le -\frac{\ell}{2\sqrt{L}} \le -\frac{\alpha}{2}.$$
Hence
$$\frac{2k - 1}{k} \cdot 2^{\beta(\sqrt{L - \ell} - \sqrt{L})} < 2^{1 - \frac{\beta \alpha}{2}} = 2^{1 - 1.044} = 2^{-0.044} < 0.97.$$
Moreover, $k \le 2^{\alpha \sqrt{L}} + 1 \le 2 \cdot 2^{\alpha \sqrt{L}}$ gives $k^4 \le 16 \cdot 2^{4\alpha \sqrt{L}} = 16 \cdot 2^{2.88 \sqrt{L}} \le 16 \cdot 2^{\beta \sqrt{L}}$. Therefore
$$P(m) \le \bigl(0.97 A + 16 C_0\bigr) m \cdot 2^{\beta \sqrt{L}} \le A \cdot m \cdot 2^{\beta \sqrt{L}}$$
whenever $A \ge \frac{16 C_0}{0.03}$, completing the induction: $P(m) = O(m \cdot 2^{2.9 \sqrt{\log_2 m}})$.

Next, use the exact zero-ancilla recursive QFT factorization splitting $n = m + (n - m)$ with $m = \lfloor n/2 \rfloor$:
$$F_{2^n} = \mathrm{RotSwap}_{m, n-m} \cdot (I_{2^m} \otimes F_{2^{n-m}}) \cdot \mathsf{PhaseProduct}_{m, n-m}\!\left(\frac{2\pi}{2^n}\right) \cdot (F_{2^m} \otimes I_{2^{n-m}}),$$
where $\mathrm{RotSwap}_{m, n-m}$ is a wire permutation implemented in at most $n - 1$ SWAP gates (zero ancillas), and the $1$-bit width mismatch when $n$ is odd is peeled off in $m$ controlled-phase gates. Thus
$$Q(n) = Q(\lfloor n/2 \rfloor) + Q(\lceil n/2 \rceil) + P(\lfloor n/2 \rfloor) + O(n).$$
Unrolling the binary recursion over $r = 0, \dots, \lfloor \log_2 n \rfloor$ gives
$$Q(n) = O\!\left(n \sum_{r=0}^{\lfloor \log_2 n \rfloor} 2^{2.9\sqrt{\log_2 n - r}}\right) + O(n \log n).$$
Using $\sqrt{L - r} \le \sqrt{L} - \frac{r}{2\sqrt{L}}$, the sum is at most $2^{2.9\sqrt{L}} \sum_{r=0}^{\infty} 2^{-\frac{2.9 r}{2\sqrt{L}}} = O(\sqrt{\log n} \cdot 2^{2.9\sqrt{\log_2 n}}) = O(2^{3\sqrt{\log_2 n}})$, yielding $Q(n) = O(n \cdot 2^{3\sqrt{\log_2 n}})$.

**Polynomial-time uniformity:** The total gate count is $O(n \cdot 2^{3\sqrt{\log_2 n}}) \subset \operatorname{poly}(n)$, so emitting the gate sequence and wire indices takes $\operatorname{poly}(n)$ time. At each `PhaseProduct` recursion step, $\sqrt{L}$ drops by at least $\frac{\alpha}{2} = 0.36$, so the recursion depth is at most $d \le \frac{2}{\alpha}\sqrt{\log_2 n} = O(\sqrt{\log n})$. Every phase gate has angle $2\pi r_g$ where $r_g \in \mathbb{Q}$ is the product of $2^{-n_{\mathrm{sub}}}$, an integer shift factor $\le 2^{O(n)}$, and at most $d$ Lagrange weights $\lambda_{\ell_j}(2^{b_j})$. Along any root-to-leaf path, the bit-lengths of numerators sum to $\sum_{j=0}^{d-1} O(m_j) = O(n)$, and the bit-lengths of denominators sum to $\sum_{j=0}^{d-1} O(k_j^2) = O(\sqrt{\log n} \cdot 2^{1.44\sqrt{\log_2 n}}) = o(n)$. Hence the exact rational $r_g = N_g / D_g$ has $O(n)$-bit numerator and denominator, reducing $N_g \bmod D_g$ and approximating $\exp(2\pi i (N_g \bmod D_g)/D_g)$ to additive error $2^{-p}$ takes deterministic time $\operatorname{poly}(n, p)$. $\square$

---

## 4. Theorem 3: General Separator-Bounded, $H$-Minor-Free, and $d$-Dimensional Hardware Lower Bounds

Dong–Fan (`arXiv:2612.20597v1`, Theorem 5.1) proved $(g + bn/L) S_2 = \Omega(b^2 n^2)$ for genus-$g$ circuit graphs using planarizing sets and Lipton–Tarjan $\sqrt{P}$-separators. We generalize this unconditionally to every hereditary separator-bounded graph class—in particular to $K_h$-minor-free graphs and to all $d$-dimensional spatial quantum hardware architectures unfolded in time.

### Theorem 3 (General Separator Lower Bound)
Let $\mathcal{F}$ be a hereditary class of graphs such that every $P$-vertex graph in $\mathcal{F}$ with nonnegative vertex weights admits a $2/3$-balanced vertex separator of size at most $c P^\alpha$, where $c > 0$ and $\frac{1}{2} \le \alpha < 1$. Let $G \in \mathcal{F}$ be the time-unfolded circuit graph of any exact implementation of $b \ge 1$ copies of $U_{n, L}$ ($2 \le L \le n$, arbitrary clean ancillas, free one-qudit gates). Then unconditionally:
$$S_2 = \Omega_\alpha\!\left(c^{-1/\alpha}\, b\, n\, L^{\frac{1-\alpha}{\alpha}}\right), \qquad \text{and for } F_{p^n}\; (b=1, L=n):\quad S_2(F_{p^n}) = \Omega_\alpha\!\left(c^{-1/\alpha}\, n^{1/\alpha}\right). \tag{15}$$

**Proof.** Mark all $T = bn$ input terminals of $G$ with unit weight (weight $0$ on outputs and internal vertices), and set $r = \min(\lfloor n/2 \rfloor, L - 1) = \Theta(L)$. By Dong–Fan (`arXiv:2612.20597v1`, Eq. (4.8)), every vertex subset containing $a \le r$ marked inputs has at least $a$ boundary edges in $G$; also $P = |V(G)| = S_2 + 2bn = O(S_2)$ since $S_2 \ge b(n-1)$.

Recursively apply the weighted $2/3$-separator to every connected piece containing $t > r$ marked terminals, placing each removed separator vertex in a singleton part, until every final part contains at most $r$ marked terminals. For each integer $j \ge 0$, consider the pieces split while their terminal count $t$ lies in the dyadic interval $\bigl(r (3/2)^j,\; r (3/2)^{j+1}\bigr]$. Any child of such a split has at most $\frac{2}{3} t \le r (3/2)^j$ terminals and therefore lies strictly below the interval; hence the pieces split in scale $j$ are pairwise vertex-disjoint! Let $m_j$ be the number of such pieces and $P_{j, 1}, \dots, P_{j, m_j}$ their vertex counts. Then $m_j \le \frac{T}{r (3/2)^j}$ and $\sum_{i=1}^{m_j} P_{j, i} \le P$. By Hölder's inequality with conjugate exponents $\bigl(\frac{1}{1-\alpha}, \frac{1}{\alpha}\bigr)$:
$$\sum_{i=1}^{m_j} P_{j, i}^\alpha \le m_j^{1-\alpha} \left(\sum_{i=1}^{m_j} P_{j, i}\right)^\alpha \le \left(\frac{T}{r}\right)^{1-\alpha} P^\alpha \cdot \left(\frac{2}{3}\right)^{(1-\alpha) j}.$$
Summing the convergent geometric series over $j \ge 0$ (since $1 - \alpha > 0$), the total number $R_{\mathrm{rem}}$ of removed separator vertices satisfies
$$R_{\mathrm{rem}} \le \frac{c}{1 - (2/3)^{1-\alpha}} \left(\frac{T}{r}\right)^{1-\alpha} P^\alpha.$$
Every edge between distinct final parts is incident to at least one removed vertex, and each vertex has degree $\le 4$, so the sum of boundary sizes of all final parts is at most $8 R_{\mathrm{rem}}$. On the other hand, every final part has $\le r$ marked terminals, so its boundary size is at least its number of marked terminals; summing over all final parts gives at least $T$. Therefore
$$T \le 8 R_{\mathrm{rem}} \le \frac{8c}{1 - (2/3)^{1-\alpha}} \left(\frac{T}{r}\right)^{1-\alpha} P^\alpha \implies P \ge \left(\frac{1 - (2/3)^{1-\alpha}}{8c}\right)^{1/\alpha} T \cdot r^{\frac{1-\alpha}{\alpha}}.$$
Since $P = O(S_2)$, $T = bn$, and $r = \Theta(L)$, this proves (15). $\square$

### Corollaries (Strictly Beyond Planar / Genus-$g$ Graphs)
1. **$K_h$-minor-free circuit graphs:** By Alon–Seymour–Thomas (*J. Amer. Math. Soc.* **3**, 801–808, 1990), every $K_h$-minor-free graph on $P$ vertices has a weighted $2/3$-separator of size $\le h^{3/2} \sqrt{P}$ ($\alpha = 1/2, c = h^{3/2}$). Theorem 3 yields $S_2(U_{n, L}) = \Omega(h^{-3} b n L)$ and $S_2(F_{p^n}) = \Omega(h^{-3} n^2)$.
2. **$d$-dimensional Euclidean local quantum hardware ($d \ge 1$):** Any circuit executing nearest-neighbor (or bounded-range) gates on a $d$-dimensional spatial qubit lattice unfolds in time into a $(d+1)$-dimensional Euclidean grid/overlap graph, which by the Miller–Teng–Thurston–Vavasis geometric separator theorem (*J. ACM* **44**, 1–29, 1997) admits weighted separators of size $O_d(P^{1 - \frac{1}{d+1}})$ ($\alpha = \frac{d}{d+1}$). Theorem 3 yields unconditionally:
   $$S_2(U_{n, L}) = \Omega_d\!\left(b n L^{1/d}\right), \qquad S_2(F_{p^n}) = \Omega_d\!\left(n^{1 + 1/d}\right),$$
   e.g. **$\Omega(n^{3/2})$ on any 2D qubit chip ($d = 2$)** and **$\Omega(n^{4/3})$ on any 3D chip ($d = 3$)**—holding regardless of the number of clean ancillas or chip dimensions!

---

## 5. Theorem 4: Exact Small-$n$ Optimal Synthesis, $\binom{n}{2}$ Family, and Algebraic Obstruction

### Theorem 4.1 (Swap-and-Hadamard-Absorbed Exact Zero-Ancilla Family & Small-$n$ Optima)
1. For every integer $n \ge 2$, $F_{2^n}$ admits a polynomial-time uniform exact zero-ancilla circuit using **$0$ one-qubit gates** and **$\binom{n}{2} = \frac{n(n-1)}{2}$ two-qubit gates** (saving $n + \lfloor n/2 \rfloor$ gates over the textbook circuit).
2. Combining with Lemma 1.2 yields the exact optimal two-qubit and total gate counts:
   $$S_2(F_4) = C_{\mathrm{tot}}(F_4) = 1, \qquad S_2(F_8) = C_{\mathrm{tot}}(F_8) = 3, \qquad 5 \le S_2(F_{16}) \le C_{\mathrm{tot}}(F_{16}) \le 6.$$

**Proof.** Maintain the physical wire location $\operatorname{loc}[b]$ of each logical qubit $b \in \{0, \dots, n-1\}$ (initially $\operatorname{loc}[b] = b$). Process $j = n - 1, n - 2, \dots, 1$:
- For $j \ge 1$, the textbook circuit applies $H$ to logical qubit $j$ followed by commuting controlled-phase gates $CP(2\pi / 2^{j - k + 1})$ between logical qubits $k$ and $j$ for all $0 \le k < j$.
- Order the inner loop $k < j$ so that if the bit-reversal partner $m = n - 1 - j$ satisfies $m < j$, it is processed **last**.
- Merge $H$ on $\operatorname{loc}[j]$ into the **first** $CP$ gate of the inner loop, yielding a single 2-qubit unitary $CP \cdot (I \otimes H)$.
- When $k = m < j$, merge $\mathrm{SWAP}$ into the **last** $CP$ gate of the inner loop, yielding a single 2-qubit unitary $\mathrm{SWAP} \cdot CP$, and update $\operatorname{loc}[m] \leftrightarrow \operatorname{loc}[j]$. Thereafter, logical qubit $j$ already sits on its final output wire $m = n - 1 - j$, and logical qubit $m$ sits on wire $j$ (ready to be processed later when $j$ reaches $m$).
- Finally, for $j = 0$, the remaining Hadamard $H$ on $\operatorname{loc}[0]$ acts immediately after the $(j=1, k=0)$ gate (which already touches $\operatorname{loc}[0]$), so merge $H$ directly into that final 2-qubit gate!

Total gates: $\sum_{j=1}^{n-1} j = \binom{n}{2}$ two-qubit unitaries, $0$ one-qubit gates, $0$ ancillas. For $n = 2, 3, 4$, this gives $1, 3, 6$ gates (exported as `circuit_F4_1gate.json`, `circuit_F8_3gates.json`, `circuit_F16_6gates.json` and verified by both our `verify.py` and the proposer's `verify.py --check-json` to Frobenius error $\le 1.9 \times 10^{-15}$). $\square$

### Theorem 4.2 (Unconditional Algebraic Field-Degree Obstruction)
Let $C_n$ be any exact coherent circuit implementing $F_{2^n}$ (up to global phase $e^{i\phi_n}$) on $n$ data qubits and arbitrary clean ancillas $a(n) \ge 0$, with arbitrary all-to-all connectivity and arbitrary gate count.
1. If all gate matrix entries of $C_n$ lie in a subfield $K \subset \mathbb{C}$ of finite degree $D = [K : \mathbb{Q}] < \infty$ (in particular, any fixed finite algebraic gate set such as Clifford+$T$ with $D = 4$ or Clifford+$R_k$ with $D = 2^{k-1}$), then necessarily $n \le 1 + \log_2 D$. Thus exact synthesis is **impossible for all $n > 1 + \log_2 D$**.
2. More generally, if $C_n$ uses $S$ gates whose matrix entries individually generate subfields $K_1, \dots, K_S$ of degrees $[K_j : \mathbb{Q}] \le d$, then $S \ge \frac{n - 1}{\log_2 d}$.

**Proof.** Every matrix entry of the data-register projection $U = e^{i\phi_n} F_{2^n}$ is a polynomial over $\mathbb{Z}$ in the matrix entries of the gates of $C_n$, hence lies in $K$ (or in the compositum $K = K_1 \cdots K_S$ of degree $[K : \mathbb{Q}] \le \prod_{j=1}^S [K_j : \mathbb{Q}] \le d^S$). In particular, $U_{0, 0} = e^{i\phi_n} 2^{-n/2} \ne 0$ and $U_{1, 1} = e^{i\phi_n} 2^{-n/2} \zeta_{2^n}$ both lie in $K$. Their ratio cancels both the unknown global phase $e^{i\phi_n}$ and the normalization $2^{-n/2}$:
$$\zeta_{2^n} = \frac{U_{1, 1}}{U_{0, 0}} \in K.$$
Therefore $\mathbb{Q}(\zeta_{2^n}) \subseteq K$, so $2^{n-1} = \varphi(2^n) = [\mathbb{Q}(\zeta_{2^n}) : \mathbb{Q}] \le [K : \mathbb{Q}]$. Both (1) and (2) follow immediately. $\square$

---

## 6. Summary of Verification and Comparison with Prior Frontier

| Regime / Metric | Best Prior Result (2000–Dec 2026) | Our Result (Unconditional) | Improvement |
|---|---|---|---|
| Unrestricted all-to-all LB ($F_{p^n}$, clean/adaptive ancillas) | $n - 1$ (Cleve–Watrous 2000; Dong–Fan Dec 2026) | $\max\bigl(n-1,\; \lceil\frac{3n-6}{2}\rceil,\; 3n - 38 n^{2/3}\bigr)$ | **3x linear factor**, strictly beats $n-1$ for all $n \ge 3$ |
| Unrestricted direct-sum LB ($F_{p^n}^{\otimes b}$, cross-register gates) | $b(n - 1)$ unconditionally (Dong–Fan Dec 2026) | $b(3n - 38 n^{2/3})$ unconditionally | **3x direct-sum factor** |
| Exact zero-ancilla uniform UB ($F_{2^n}$, $a(n) = 0$) | $O_\varepsilon(n^{1+\varepsilon})$ for fixed $\varepsilon > 0$ (KMY 2024) | $O(n \cdot 2^{3\sqrt{\log_2 n}})$ (and $O_\varepsilon(n \cdot 2^{(2\sqrt{2}+\varepsilon)\sqrt{\log_2 n}})$) | **First sub-polynomial** ($n^{1+o(1)}$) zero-ancilla uniform exact QFT |
| $K_h$-minor-free / $d$-D spatial hardware LB ($a(n)$ arbitrary) | Planar $\Theta(n^2)$, genus-$g$ $\Omega(n^2/(g+1))$ (Dong–Fan Dec 2026) | $K_h$-minor-free $\Omega(h^{-3} n^2)$; $d$-D grid $\Omega_d(n^{1+1/d})$ (2D: $\Omega(n^{3/2})$) | **Unconditional superlinear** for all fixed $d$-D chips & excluded minors |
| Exact small-$n$ optima ($F_4, F_8, F_{16}$) | Textbook: $4, 7, 12$ total ($2, 4, 8$ two-qubit); LB $1, 2, 3$ | $S_2(F_4)=1$, $S_2(F_8)=3$ (exact!), $5 \le S_2(F_{16}) \le 6$; general $\binom{n}{2}$ | **Exact optima for $n=2, 3$**; $n + \lfloor n/2 \rfloor$ gates saved |

All quantitative constants, algebraic identities, exact qubit-level circuits (including zero-ancilla Toom–Cook `PhaseProduct` up to $k = 4$ on $48$ qubits, full zero-ancilla recursive QFT up to $n = 8$, and exact JSON circuits for $F_4, F_8, F_{16}$), and negative/falsification controls are independently certified in `submission/verify.py` (pure Python 3 standard library, running in $< 0.5\text{ s}$).
