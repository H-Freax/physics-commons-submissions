# Improved $q^2 \log q$ Dimension Scaling and Explicit Certified Thresholds for Long-Range Order in Proper $q$-Colorings of $\mathbb{Z}^d$

**Target problem:** Physics Commons PC-1536 (PC-001536) — *Critical number of colors $q_c(d)$ and linear dimension scaling for long-range order on $\mathbb{Z}^d$*.

---

## 1. Main Results and Scope

Let $\mathbb{Z}^d$ ($d \ge 2$) be the $d$-dimensional nearest-neighbor hypercubic lattice with even and odd sublattices $\mathcal{E} = \{x \in \mathbb{Z}^d : \sum_{i=1}^d x_i \text{ even}\}$ and $\mathcal{O} = \mathbb{Z}^d \setminus \mathcal{E}$. For an integer $q \ge 3$, a **proper $q$-coloring** of a finite or infinite subgraph $G \subseteq \mathbb{Z}^d$ is a map $f \colon V(G) \to [q] := \{1, \dots, q\}$ with $f(u) \neq f(v)$ for every edge $\{u, v\} \in E(G)$. Let $h_{\mathrm{top}}(q, d) := \lim_{n \to \infty} n^{-d} \log Z^{\mathrm{free}}_{[0, n-1]^d}(q)$ denote the topological entropy per site, where $Z^{\mathrm{free}}_\Lambda(q)$ is the number of proper $q$-colorings of $\Lambda$. A probability measure $\mu$ on $[q]^{\mathbb{Z}^d}$ is a **periodic maximal-entropy Gibbs state** if it is a Gibbs measure for the uniform proper $q$-coloring specification, is invariant under a full-rank sublattice of $\mathbb{Z}^d$, and has Kolmogorov–Sinai entropy per site $h(\mu) = h_{\mathrm{top}}(q, d)$. Let $q_c(d)$ denote the largest integer $q$ for which proper $q$-colorings on $\mathbb{Z}^d$ admit multiple periodic maximal-entropy Gibbs states.

A **dominant pattern** is an ordered pair $P = (A, B)$ of disjoint subsets of $[q]$ with $A \cup B = [q]$ and $\{|A|, |B|\} = \{\lfloor q/2 \rfloor, \lceil q/2 \rceil\}$. Let $\mathcal{M}(K_q)$ denote the set of all dominant patterns, and set
$$M(q) := \left\lfloor \frac{q}{2} \right\rfloor \left\lceil \frac{q}{2} \right\rceil, \qquad |\mathcal{M}(K_q)| = \begin{cases} \binom{q}{q/2} & q \text{ even}, \\[4pt] 2\binom{q}{\lfloor q/2 \rfloor} & q \text{ odd}. \end{cases}$$

Previously, Peled and Spinka (arXiv:1808.03597, *Invent. Math.* 2022; arXiv:2010.03177) established long-range order and classified all periodic maximal-entropy Gibbs states whenever $d \ge C q^{10} \log^2 q$ for a large implicit universal constant $C \ge 1$ (giving $q_c(d) \ge c\, d^{1/10}(\log d)^{-1/5}$), while Goldberg–Martin–Paterson (2005) established uniqueness whenever $q > 2\alpha d - \gamma$ ($\alpha \log \alpha = 1$, $2\alpha \approx 3.5264$, $\gamma \approx 0.4703$).

We introduce a self-contained method combining **site-reflection positivity** on $\mathbb{T}_{4L}^d$ with $\{0,1,2\}^d$ blocks (effective volume $2^d$), a **conditional edge-Shearer entropy bound** under a 1-coordinate hyperplane partial order (zero boundary error as $L \to \infty$), an **exact algebraic Hamming-distance penalty** for non-dominant edge pairs, a **4-cycle vertex separator** mapped to **Harper's vertex isoperimetric theorem** on $Q_{2d}$, and a **2D Peierls contour argument** followed by **site-reflection gluing** and ergodic decomposition. This slashes the required dimension from $C q^{10}\log^2 q$ to $(\frac{3}{2} + o(1))\, q^2 \log q$ — a reduction by eight powers of $q$ and one logarithmic factor — and produces small, explicit, outward-rounded interval-certified thresholds $d_0(q)$ for every $q \ge 3$.

### Theorem 1 (Universal $q^2 \log q$ Dimension Scaling)
For every integer $q \ge 3$ and every dimension $d$ satisfying
$$d \ge 3 q^2 \log q + 250 \qquad (\text{and } d \ge 3 q^2 \log q \text{ for all } q \ge 45),$$
the uniform proper $q$-coloring model on $\mathbb{Z}^d$ admits at least $|\mathcal{M}(K_q)|$ distinct, pairwise mutually singular, $(2\mathbb{Z})^d$-periodic maximal-entropy Gibbs states $\{\mu_P\}_{P \in \mathcal{M}(K_q)}$, each breaking sublattice symmetry toward its dominant pattern $P = (A, B)$. Moreover, for every constant $C > \frac{3}{2}$ there exists $q_0(C)$ such that the same conclusion holds for all $q \ge q_0(C)$ and all $d \ge C q^2 \log q$. Consequently,
$$q_c(d) \ge \left(\frac{2}{\sqrt{3}} - o(1)\right) \sqrt{\frac{d}{\log d}} \approx 1.1547 \sqrt{\frac{d}{\log d}} \qquad (d \to \infty).$$

*(Here and throughout, $\log$ denotes the natural logarithm.)*

### Theorem 2 (Explicit Certified Thresholds $d_0(q)$ for Small $q$)
For each $q$ listed below and every dimension $d \ge d_0(q)$, proper $q$-colorings on $\mathbb{Z}^d$ admit at least $|\mathcal{M}(K_q)|$ distinct $(2\mathbb{Z})^d$-periodic maximal-entropy Gibbs states (hence $q_c(d) \ge q$):

| $q$ | Certified $d_0(q)$ | $d_0(q)/(q^2 \log q)$ | $|\mathcal{M}(K_q)|$ | $q$ | Certified $d_0(q)$ | $d_0(q)/(q^2 \log q)$ | $|\mathcal{M}(K_q)|$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | **146** | 14.766 | 6 | 13 | **1529** | 3.527 | 3432 |
| 4 | **148** | 6.672 | 6 | 14 | **1386** | 2.680 | 3432 |
| 5 | **303** | 7.531 | 20 | 15 | **2017** | 3.310 | 12870 |
| 6 | **290** | 4.496 | 20 | 16 | **1827** | 2.574 | 12870 |
| 7 | **505** | 5.296 | 70 | 17 | **2579** | 3.150 | 48620 |
| 8 | **461** | 3.464 | 70 | 18 | **2344** | 2.503 | 48620 |
| 9 | **767** | 4.310 | 252 | 19 | **3223** | 3.032 | 184756 |
| 10 | **699** | 3.036 | 252 | 20 | **2941** | 2.454 | 184756 |
| 11 | **1112** | 3.833 | 924 | 25 | **5628** | 2.797 | $1.04 \times 10^7$ |
| 12 | **1003** | 2.803 | 924 | 30 | **6981** | 2.281 | $1.55 \times 10^8$ |

*(Note: Even $q$ has strictly smaller thresholds than the preceding odd $q$ — e.g. $d_0(6) = 290 < d_0(5) = 303$, $d_0(8) = 461 < d_0(7) = 505$ — both because $\Delta_{\mathrm{nd}} \ge 4/q^2$ vs. $4/(q+1)^2$ and because Case 2 of the 4-cycle separator Lemma 6 is vacuous when $q$ is even, eliminating the factor-of-3 separator enlargement $|W|$.)*

### Honest Scope and Barrier Remark
This work is an **improvement of the published record** on PC-1536, improving the lower-bound exponent of $q_c(d)$ fivefold from $d^{1/10}(\log d)^{-1/5}$ to $d^{1/2}(\log d)^{-1/2}$ and providing the first small, explicit, machine-certified thresholds $d_0(q)$ for all $q \ge 3$. The full Kotecký–Sokal–Swart linear scaling conjecture $q_c(d) = \Omega(d)$, the exact value of $q_c(d)$, and uniqueness characterization of all periodic maximal-entropy Gibbs states at $d = \Theta(q^2 \log q)$ remain open. Notably, single-edge Shearer entropy has an intrinsic barrier at $d = \Omega(q^2 \log q)$: for odd $q = 2k+1$, a non-dominant pair $(A, B)$ with $|A| = |B| = k$ and $A \cap B = \emptyset$ incurs an exact entropy deficit $\log\frac{k^2(k+1)^2}{k^2(k^2+2k)} = \frac{4}{(q+1)^2} + O(q^{-4})$ per edge while encoding a single changed color costs $\frac{\log q}{2d}$ per edge. Thus Theorem 1 attains the optimal scaling of single-edge Shearer up to a constant factor.

---

## 2. Site-Reflection Positivity, $\{0,1,2\}^d$ Blocks, and the Chessboard Estimate

For an integer $L \ge 2$, let $\mathbb{T} = \mathbb{T}_{4L}^d := (\mathbb{Z} / 4L\mathbb{Z})^d$ be the even discrete torus of side length $4L$ and vertex count $N := (4L)^d$. Let $\mu_L$ denote the uniform probability measure on the set $\mathrm{Hom}(\mathbb{T}, K_q)$ of proper $q$-colorings of $\mathbb{T}$, with partition function $Z_{\mathbb{T}} := |\mathrm{Hom}(\mathbb{T}, K_q)|$. Since pure $(A, B)$-colorings for any dominant pattern $P \in \mathcal{M}(K_q)$ are proper, we have the trivial lower bound
$$Z_{\mathbb{T}} \ge M(q)^{N/2}. \tag{2.1}$$

### Lemma 2.1 (Site-Reflection Positivity)
For any coordinate $i \in \{1, \dots, d\}$ and any $k \in \{0, 1, \dots, L-1\}$, let $H_{i,k} := \{x \in \mathbb{T} : x_i \in \{2k, 2k+2L\}\}$ be a pair of antipodal site hyperplanes, splitting $\mathbb{T}$ into two closed half-tori $\Lambda_+$ and $\Lambda_-$ intersecting along $H_{i,k}$, and let $\theta_{i,k} \colon \mathbb{T} \to \mathbb{T}$ be the site reflection $x_i \mapsto 4k - x_i \pmod{4L}$ (fixing all other coordinates). Then for every real function $F$ depending only on the spins in $\Lambda_+$,
$$\mathbb{E}_{\mu_L}\big[F(f) \, F(f \circ \theta_{i,k})\big] \ge 0. \tag{2.2}$$

*Proof.* Every edge $\{u, v\} \in E(\mathbb{T})$ satisfies $|u_i - v_i| \le 1$, so no edge connects $\Lambda_+ \setminus H_{i,k}$ directly to $\Lambda_- \setminus H_{i,k}$. Since $\mathbf{1}_{\{a \neq b\}} = \mathbf{1}_{\{a \neq b\}}^2$, the indicator of being a proper coloring factorizes as
$$\mathbf{1}_{\mathrm{Hom}(\mathbb{T}, K_q)}(f) = W_+(f|_{\Lambda_+}) \, W_+(f \circ \theta_{i,k}|_{\Lambda_+}), \qquad W_+(g) := \prod_{\{u, v\} \in E(\Lambda_+)} \mathbf{1}_{\{g(u) \neq g(v)\}}.$$
Summing over $f|_{\Lambda_+ \setminus H_{i,k}}$ and $f|_{\Lambda_- \setminus H_{i,k}}$ conditionally on $f|_{H_{i,k}} = \eta$ yields
$$Z_{\mathbb{T}} \, \mathbb{E}_{\mu_L}[F(f) F(f \circ \theta_{i,k})] = \sum_{\eta \in [q]^{H_{i,k}}} \left(\sum_{g \in [q]^{\Lambda_+ \setminus H_{i,k}}} W_+(g, \eta) \, F(g, \eta)\right)^2 \ge 0. \qquad \square$$

*(Remark: Bond-reflection positivity fails for proper $q$-colorings because the adjacency matrix $1 - I_q$ has eigenvalue $-1$; for $q=3$ on $\mathbb{T}_4^2$, the mean-zero observable $F = \mathbf{1}_{\{f(1,0)=0\}} - \frac{1}{3}$ satisfies $\mathbb{E}[F \cdot \theta_{\mathrm{bond}} F] = -\frac{1}{9} < 0$, verified explicitly in Layer 4 of `verify.py`. Site-reflection positivity holds unconditionally for every symmetric nearest-neighbor interaction and additionally preserves sublattice parity since $4k - x_i \equiv x_i \pmod 2$.)*

### Block Tiling and Exact Stationary Measure $\pi$
Partition the index torus $\mathbb{T}_{2L}^d := (\mathbb{Z}/2L\mathbb{Z})^d$ (of size $M_{\mathrm{blocks}} := (2L)^d$) into $M_{\mathrm{blocks}}$ overlapping blocks of side length $2$ (each isomorphic to $\{0, 1, 2\}^d$):
$$B_y := \prod_{i=1}^d \{2y_i, 2y_i + 1, 2y_i + 2\} \pmod{4L}, \qquad y \in \mathbb{T}_{2L}^d.$$
The **effective volume per block** is
$$V_{\mathrm{eff}} := \frac{N}{M_{\mathrm{blocks}}} = \frac{(4L)^d}{(2L)^d} = 2^d. \tag{2.3}$$
Equip the fundamental block $B_0 = \{0, 1, 2\}^d$ with the reflection-symmetric product probability measure $\pi_{B_0} := w^{\otimes d}$, where $w(0) = \frac{1}{4}$, $w(1) = \frac{1}{2}$, $w(2) = \frac{1}{4}$ (i.e., $\mathrm{Bin}(2, \frac{1}{2})$), and define $\pi_{B_y}$ on $B_y$ by translating $\pi_{B_0}$.

### Lemma 2.2 (Exact Pushforward and Parity Identity)
1. For every vertex $z \in \mathbb{T}_{4L}^d$,
   $$\sum_{y \in \mathbb{T}_{2L}^d} \pi_{B_y}(z) = 2^{-d} = \frac{M_{\mathrm{blocks}}}{N}. \tag{2.4}$$
   Consequently, for every subset $S \subseteq \mathbb{T}_{4L}^d$, $\frac{|S|}{N} = \frac{1}{M_{\mathrm{blocks}}} \sum_{y \in \mathbb{T}_{2L}^d} \pi_{B_y}(S \cap B_y)$.
2. Every block $B_y$ has $2d$ boundary faces $F_{y, i, \sigma} := \{x \in B_y : x_i = 2y_i + 2\sigma\}$ ($i \in [d]$, $\sigma \in \{0, 1\}$), each of measure $\pi_{B_y}(F) = \frac{1}{4}$. On every block $B_y$ and every face $F$, the induced measures satisfy $\pi_{B_y}(\mathcal{E}) = \pi_{B_y}(\mathcal{O}) = \frac{1}{2}$ and $\pi_F(\mathcal{E}) = \pi_F(\mathcal{O}) = \frac{1}{2}$, where $\pi_F(\cdot) := 4 \pi_{B_y}(\cdot \cap F)$.

*Proof.* Along each coordinate $i$: if $z_i$ is odd, $z_i$ belongs to a unique block interval $\{2y_i, 2y_i+1, 2y_i+2\}$ at local coordinate $1$, contributing $w(1) = \frac{1}{2}$; if $z_i$ is even, $z_i$ belongs to exactly two block intervals at local coordinates $0$ and $2$, contributing $w(0) + w(2) = \frac{1}{4} + \frac{1}{4} = \frac{1}{2}$. Multiplying across all $d$ coordinates yields (2.4). For (2), $w(\{0, 2\}) = w(\{1\}) = \frac{1}{2}$, so the coordinate parities are i.i.d. $\mathrm{Bern}(\frac{1}{2})$, making the parity of $\sum_{i=1}^d x_i$ (and of $\sum_{j \neq i} x_j$ on any face $F$) exact $\mathrm{Bern}(\frac{1}{2})$. $\square$

### Lemma 2.3 (Site-Reflection Chessboard Estimate)
Let $E \subseteq [q]^{B_0}$ be an event supported on $B_0 = \{0, 1, 2\}^d$ that is invariant under all $d$ coordinate reflections $x_i \mapsto 2 - x_i$ of $B_0$. Write $E_y := \{f : f|_{B_y} \in \tau_{2y}(E)\}$ for the translated copy of $E$ on $B_y$ (note that reflection across $x_i = 2k$ maps $B_y$ to $B_{y'}$ while preserving sublattice parity and $E$). Then for every subset $\mathcal{S} \subseteq \mathbb{T}_{2L}^d$,
$$\mu_L\left(\bigcap_{y \in \mathcal{S}} E_y\right) \le \left[\mu_L\left(\bigcap_{y \in \mathbb{T}_{2L}^d} E_y\right)\right]^{|\mathcal{S}| / M_{\mathrm{blocks}}}. \tag{2.5}$$

*Proof.* This is the standard Fröhlich–Israel–Lieb–Simon (1978, Theorem 2.2) / Biskup (2009, Theorem 5.8) chessboard estimate applied to the reflection-positive measure $\mu_L$ on the $(2L)^d$ tile lattice $\mathbb{T}_{2L}^d$ (with even side length $2L$ in every coordinate). Specifically, for any family of reflection-symmetric block events $\{A_y\}_{y \in \mathbb{T}_{2L}^d}$, consider the quantity $Q((A_y)) := \mu_L(\bigcap_y A_y) / \prod_y \mu_L(\bigcap_z \vartheta_z(A_y))^{1/M_{\mathrm{blocks}}}$ (taking $0/0 = 0$). If $M_{\mathrm{blocks}}$-tuple $(A_y^*)$ maximizes $Q$ (over all choices of $A_y \in \{E, \Omega\}$) and has maximal number of coordinates equal to $E$, applying Cauchy–Schwarz via Lemma 2.1 across any hyperplane $H_{i,k}$ shows that both reflected halves must also maximize $Q$. Iterating reflections along each coordinate axis $i = 1, \dots, d$ disseminates any $E$-coordinate across the entire torus, showing $\max Q \le 1$, which gives (2.5) upon setting $A_y = E_y$ for $y \in \mathcal{S}$ and $A_y = \Omega$ for $y \notin \mathcal{S}$. $\square$

### Local Definition of Good and Bad Blocks
Fix parameters $\beta_{\mathrm{face}} := \frac{9}{20} = 0.45$, $k_{\max} := \lceil q/2 \rceil$, and
$$\delta_{\mathrm{blk}} := \frac{100 \beta_{\mathrm{face}}}{801 \, k_{\max}} = \frac{45}{801 \, k_{\max}}. \tag{2.6}$$
Notice that $8 \delta_{\mathrm{blk}} = \frac{800}{801} \frac{\beta_{\mathrm{face}}}{k_{\max}} < \frac{\beta_{\mathrm{face}}}{k_{\max}}$. Given a dominant pattern $P = (A, B) \in \mathcal{M}(K_q)$, write $P(\mathcal{E}) := A$, $P(\mathcal{O}) := B$, and say a vertex $v$ is **in $P$** if $f(v) \in P(s(v))$ (where $s(v) \in \{\mathcal{E}, \mathcal{O}\}$ is its parity). We say that block $B_y$ is **$P$-good** if:
1. $\pi_{B_y}(\{v \in B_y : v \text{ is in } P\}) \ge 1 - \delta_{\mathrm{blk}}$; and
2. on every one of the $2d$ boundary faces $F$ of $B_y$, for each parity $s \in \{\mathcal{E}, \mathcal{O}\}$ and every color $c \in P(s)$,
   $$\pi_F\big(\{v \in F \cap s : f(v) = c\} \mid s\big) \ge \frac{\beta_{\mathrm{face}}}{|P(s)|}. \tag{2.7}$$

We say $B_y$ is **bad** if it is not $P$-good for any $P \in \mathcal{M}(K_q)$. Crucially, the event $\{B_y \text{ is bad}\}$ depends **strictly on $f|_{B_y}$** and is invariant under all coordinate reflections of $B_y$.

### Lemma 2.4 (Uniqueness and Face Compatibility of Good Blocks)
1. No block $B_y$ can be both $P_1$-good and $P_2$-good for $P_1 \neq P_2$.
2. If $y, y' \in \mathbb{T}_{2L}^d$ are $\ell_1$-adjacent ($\|y - y'\|_1 = 1$), $B_y$ is $P_1$-good, and $B_{y'}$ is $P_2$-good, then $P_1 = P_2$.

*Proof.* In (2), $B_y$ and $B_{y'}$ share a boundary face $F$ with $\pi_{B_y}(F \cap s) = \frac{1}{8}$ for each parity $s \in \{\mathcal{E}, \mathcal{O}\}$. Suppose $P_1 \neq P_2$. Since $P_1, P_2 \in \mathcal{M}(K_q)$, there exists a parity $s \in \{\mathcal{E}, \mathcal{O}\}$ and a color $c \in P_2(s) \setminus P_1(s)$. By Condition (2) on $B_{y'}$, $\pi_F(\{v \in F \cap s : f(v) = c\} \mid s) \ge \frac{\beta_{\mathrm{face}}}{|P_2(s)|} \ge \frac{\beta_{\mathrm{face}}}{k_{\max}}$. On the other hand, every vertex $v \in F \cap s$ with $f(v) = c$ is not in $P_1$, so Condition (1) on $B_y$ forces $\pi_F(\{v \in F \cap s : f(v) = c\} \mid s) \le 8 \, \pi_{B_y}(\{v \in B_y : v \notin P_1\}) \le 8 \delta_{\mathrm{blk}} < \frac{\beta_{\mathrm{face}}}{k_{\max}}$, a contradiction. Part (1) follows identically using any face $F$ of $B_y$. $\square$

---

## 3. Conditional Edge-Shearer Inequality with Hyperplane Order

Let $\Omega \subseteq \mathrm{Hom}(\mathbb{T}_{4L}^d, K_q)$ be any nonempty set of proper $q$-colorings of $\mathbb{T} = \mathbb{T}_{4L}^d$, and let $f \sim \mathrm{Unif}(\Omega)$. For any edge $e = (u, v) \in E(\mathbb{T})$ in coordinate direction $k \in [d]$ (oriented with $u \in \mathcal{E}$ or along $+e_k$; specifically we orient $v = u + e_k$), define the **transverse neighborhoods**
$$M_u^{(k)} := \{u \pm e_j : j \neq k\}, \qquad M_v^{(k)} := \{v \pm e_j : j \neq k\}, \qquad M_e := M_u^{(k)} \cup M_v^{(k)}.$$
Since $4L \ge 8$, the $m := 2d - 2$ pairs $\{(u + \sigma e_j, v + \sigma e_j) : j \neq k,\, \sigma \in \{+1, -1\}\}$ are **pairwise vertex-disjoint edges** of $\mathbb{T}$. Let
$$B_e := f(M_u^{(k)}) \subseteq [q], \qquad A_e := f(M_v^{(k)}) \subseteq [q], \qquad T_e := (B_e, A_e)$$
be the color palettes observed on $M_u^{(k)}$ and $M_v^{(k)}$, and define the **parity-ordered edge pattern**
$$P_e := \begin{cases} (A_e, B_e) & \text{if } u \in \mathcal{E}, \\[2pt] (B_e, A_e) & \text{if } u \in \mathcal{O}. \end{cases}$$
Note that $M_u^{(k)}$ consists of neighbors of $u$ (opposite parity to $u$) and $M_v^{(k)}$ consists of neighbors of $v$ (same parity as $u$); consequently, whenever $P_e = P = (A, B) \in \mathcal{M}(K_q)$ (equivalently $T_e \in \mathcal{M}(K_q)$), properness guarantees $f(u) \in B_e^c = P(u)$ and $f(v) \in A_e^c = P(v)$ for **both** parities of $u$. For any two subsets $X, Y \subseteq [q]$, let
$$g(X, Y) := |\{(x, y) \in X \times Y : x \neq y\}| = |X|\,|Y| - |X \cap Y|.$$
Since $f$ is a proper coloring, every edge in $M_e$ takes values in $\{(x, y) \in B_e \times A_e : x \neq y\}$ (at most $g(B_e, A_e)$ choices per edge) and $(f(u), f(v))$ takes values in $\{(x, y) \in B_e^c \times A_e^c : x \neq y\}$ (at most $g(B_e^c, A_e^c)$ choices). Define the **non-dominant edge penalty**
$$\Delta_{\mathrm{nd}}(e) := \log \frac{M(q)^2}{g(B_e, A_e) \, g(B_e^c, A_e^c)} \ge 0. \tag{3.1}$$

Fix a threshold integer $t \in [5, d - 2]$ (chosen later as $t = \lfloor \alpha m / k_{\max} \rfloor$). Define two binary edge indicators:
- $E_{\mathrm{rare}}(e) := \mathbf{1}\{\exists x \in B_e \text{ appearing } \le 2 \text{ times on } M_u^{(k)},\text{ or } \exists y \in A_e \text{ appearing } \le 2 \text{ times on } M_v^{(k)}\}$;
- $E_{\mathrm{unbal}}(e) := \mathbf{1}\{T_e \in \mathcal{M}(K_q),\; E_{\mathrm{rare}}(e) = 0,\; \text{and } \exists x \in B_e \text{ or } y \in A_e \text{ appearing } < t \text{ times}\}$.

Call an edge $e$ **strongly ideal** if $T_e \in \mathcal{M}(K_q)$ and $E_{\mathrm{rare}}(e) = E_{\mathrm{unbal}}(e) = 0$ (so every color in $B_e$ appears $\ge t$ times on $M_u^{(k)}$ and every color in $A_e$ appears $\ge t$ times on $M_v^{(k)}$); otherwise call $e$ **bad** ($e \in E_{\mathrm{bad}}(f)$).

### Lemma 3.1 (Conditional Shearer's Inequality — Kahn 2001)
Let $X = (X_v)_{v \in V}$ be a discrete random vector, $\prec$ any partial order on $V$, and $\mathcal{A}$ a family of subsets of $V$ covering every $v \in V$ at least $m$ times. Then
$$H(X) \le \frac{1}{m} \sum_{S \in \mathcal{A}} H\big(X_S \mid (X_w : w \prec S)\big),$$
where $w \prec S$ means $w \prec s$ for all $s \in S$.

*Proof.* Extend $\prec$ to a linear order $<_{\mathrm{lin}}$ on $V$. By the chain rule, $H(X) = \sum_{v \in V} H(X_v \mid (X_w : w <_{\mathrm{lin}} v))$. For each $S \in \mathcal{A}$, applying the chain rule along $<_{\mathrm{lin}}|_S$ and using $\{w : w \prec S\} \cup \{s \in S : s <_{\mathrm{lin}} v\} \subseteq \{w : w <_{\mathrm{lin}} v\}$ gives $H(X_S \mid (X_w : w \prec S)) \ge \sum_{v \in S} H(X_v \mid (X_w : w <_{\mathrm{lin}} v))$. Summing over $S \in \mathcal{A}$ and dividing by $m$ completes the proof. $\square$

### Proposition 3.2 (Hyperplane Conditional Edge-Shearer Bound with KL Deficit)
Fix distinct coordinate directions $k, i \in [d]$. For $(a, b) \in \{0, 1\}^2$, let
$$U_b := \left\{x \in \mathbb{T} : \sum_{r \neq k} x_r \equiv b \pmod 2\right\}, \qquad \mathcal{M}_{k,a,b} := \big\{e = (u, u + e_k) : u \in U_b,\; u_k \equiv a \pmod 2\big\}.$$
For every edge $e = (u, v) \in \mathcal{M}_{k,a,b}$ with canonical integer coordinate $\tilde{u}_i \in \{3, 4, \dots, 4L - 2\}$ (call these **bulk edges** $\mathcal{E}_{\mathrm{bulk}}$), let $w(e) := e - 2 e_i = (u_0, v_0)$ and let $B_0^-(e) := f(M_{u_0}^{(k)} \setminus \{u - e_i\})$. Define the two Hamming-distance random variables
$$D_B(e) := |B_0^-(e) \triangle B_e|, \qquad D_A(e) := |B_e^c \triangle A_e|.$$
Let $\delta_{\mathrm{rare}}(e) \ge 0$ and $\delta_{\mathrm{unbal}} \ge 0$ be any deterministic penalties such that for every realization of $T_e = (B, A)$:
- $H(f|_{M_e} \mid T_e = (B, A), E_{\mathrm{rare}}(e) = 1) \le m \log g(B, A) - m \, \delta_{\mathrm{rare}}(B, A)$, and
- $H(f|_{M_e} \mid T_e = (B, A), E_{\mathrm{rare}}(e) = 0, E_{\mathrm{unbal}}(e) = 1) \le m \log g(B, A) - m \, \delta_{\mathrm{unbal}}$.

Let $\bar{\Delta}_{\mathrm{tot}} := \frac{1}{dN} \sum_{e \in E(\mathbb{T})} \mathbb{E}\big[\Delta_{\mathrm{nd}}(e) + \delta_{\mathrm{rare}}(T_e) E_{\mathrm{rare}}(e) + \delta_{\mathrm{unbal}} E_{\mathrm{unbal}}(e)\big]$, $\bar{\varepsilon}_{\mathrm{rare}} := \frac{1}{dN} \sum_e \mathbb{P}(E_{\mathrm{rare}}(e) = 1)$, $\bar{\varepsilon}_{\mathrm{unbal}} := \frac{1}{dN} \sum_e \mathbb{P}(E_{\mathrm{unbal}}(e) = 1)$, and
$$D_{\mathrm{avg}} := \frac{1}{2dN} \sum_{x \in \mathbb{T}} \sum_{e \ni x} \sum_{P \in \mathcal{M}(K_q)} \mathbb{P}(P_e = P) \, D_{\mathrm{KL}}\Big(\mathcal{L}\big(f(x) \mid P_e = P\big) \,\Big\|\, \mathrm{Unif}(P(x))\Big). \tag{3.2}$$
Finally, let $\bar{\mu}_B := \mathrm{Avg}_{k,i,a,b,e \in \mathcal{E}_{\mathrm{bulk}}} \mathbb{E}[D_B(e)]$ and $\bar{\mu}_A := \mathrm{Avg}_{k,i,a,b,e \in \mathcal{E}_{\mathrm{bulk}}} \mathbb{E}[D_A(e)]$. Then
$$\frac{1}{N} \log \frac{|\Omega|}{M(q)^{N/2}} \le \frac{\Phi_T(\bar{\mu}_B, \bar{\mu}_A) + H_{\mathrm{bin}}(\bar{\varepsilon}_{\mathrm{rare}}) + H_{\mathrm{bin}}(\bar{\varepsilon}_{\mathrm{unbal}})}{8(d - 1)} - \frac{1}{4}\bar{\Delta}_{\mathrm{tot}} - \frac{1}{2} D_{\mathrm{avg}} + \frac{q \log 2}{4(d - 1)L}, \tag{3.3}$$
where $H_{\mathrm{bin}}(p) := -p \log p - (1-p)\log(1-p)$, $h_{\mathrm{geom}}(\mu) := (\mu+1)\log(\mu+1) - \mu\log\mu$, and
$$\Phi_T(\mu_B, \mu_A) := \min\Big\{ (\mu_B + \mu_A)\log q + 2 h_{\mathrm{geom}}\!\left(\tfrac{\mu_B + \mu_A}{2}\right),\; (\mu_B + \mu_A)\log(2q) + h_{\mathrm{geom}}(\mu_B + \mu_A) \Big\}. \tag{3.4}$$

*Proof.* Fix $(k, i, a, b)$. Every edge in direction $j \neq k$ connects $U_b$ to $U_{1-b}$, so by the chain rule and dropping edges between distinct pairs of $\mathcal{M}_{k,a,b}$ inside $U_b$,
$$H(f) = H(f|_{U_{1-b}}) + H(f|_{U_b} \mid f|_{U_{1-b}}) \le H(f|_{U_{1-b}}) + \sum_{e \in \mathcal{M}_{k,a,b}} H(f|_e \mid T_e). \tag{3.5}$$
For the second sum, because the parity of $u$ is fixed for each edge $e = (u, v)$, $P_e$ and $T_e = (B_e, A_e)$ are in deterministic bijection, so $H(f|_e \mid T_e) = H(f|_e \mid P_e)$. Conditioning on $T_e = (B, A)$ gives $H(f|_e \mid T_e = (B, A)) \le \log g(B^c, A^c)$; moreover, when the parity-ordered pattern satisfies $P_e = P = (A, B) \in \mathcal{M}(K_q)$, properness forces $f(u) \in P(u)$ and $f(v) \in P(v)$ with $|P(u)|\,|P(v)| = |A|\,|B| = M(q)$ for both $u \in \mathcal{E}$ and $u \in \mathcal{O}$. Hence $\mathcal{L}(f(u) \mid P_e = P)$ is supported in $P(u)$ and $\mathcal{L}(f(v) \mid P_e = P)$ is supported in $P(v)$, so subadditivity and the exact finite KL-deficit identity $H(X) = \log |S| - D_{\mathrm{KL}}(\mathcal{L}(X) \| \mathrm{Unif}(S))$ yield
$$H(f|_e \mid P_e = P) \le \log M(q) - D_{\mathrm{KL}}\big(\mathcal{L}(f(u) \mid P_e = P) \,\|\, \mathrm{Unif}(P(u))\big) - D_{\mathrm{KL}}\big(\mathcal{L}(f(v) \mid P_e = P) \,\|\, \mathrm{Unif}(P(v))\big).$$
*(Note that using the unordered convention $T_e = (B_e, A_e)$ in (3.2) fails at even $u$: for $q=3$ on $\mathbb{T}_8^{146}$, coloring even sites $1$ and odd sites $2$ or $3$ by the parity of $\sum_{j=1}^{73} x_j$ gives $T_{(0,e_1)} = (\{2,3\}, \{1\})$ with $f(0) = 1$, which would produce an infinite KL divergence; with the parity-ordered $P_{(0,e_1)} = (A_e, B_e) = (\{1\}, \{2,3\})$, $f(0) = 1 \in P_e(0) = \{1\}$ has zero KL divergence and $f(e_1) \in P_e(e_1) = \{2,3\}$ has finite KL divergence $\log 2$, so (3.3) holds strictly.)*

For $H(f|_{U_{1-b}})$, endow $U_{1-b}$ with the **hyperplane partial order** $x \prec y \iff \tilde{x}_i < \tilde{y}_i$ (using canonical representatives in $\{0, \dots, 4L-1\}$). Each vertex $w \in U_{1-b}$ has exactly $m = 2d - 2$ neighbors in $U_b$, belonging to $m$ distinct edges of $\mathcal{M}_{k,a,b}$, so $\{M_e : e \in \mathcal{M}_{k,a,b}\}$ covers every vertex of $U_{1-b}$ exactly $m$ times. By Lemma 3.1,
$$H(f|_{U_{1-b}}) \le \frac{1}{m} \sum_{e \in \mathcal{M}_{k,a,b}} H\big(f|_{M_e} \mid (f(x) : x \in U_{1-b},\, x \prec M_e)\big). \tag{3.6}$$
For any bulk edge $e \in \mathcal{E}_{\mathrm{bulk}}$ ($\tilde{u}_i \in \{3, \dots, 4L-2\}$), every vertex of $M_e$ satisfies $\tilde{x}_i \ge \tilde{u}_i - 1$, whereas every vertex of $M_{w(e)}^- := M_{w(e)} \setminus \{(u - e_i, v - e_i)\} \subseteq U_{1-b}$ satisfies $\tilde{x}_i \in \{\tilde{u}_i - 3, \tilde{u}_i - 2\} < \tilde{u}_i - 1$. Hence $M_{w(e)}^- \prec M_e$, so $(f(x) : x \prec M_e)$ determines $B_0^-(e)$. Conditioning on $(T_e, E_{\mathrm{rare}}(e), E_{\mathrm{unbal}}(e))$ gives
$$H\big(f|_{M_e} \mid (f(x) : x \prec M_e)\big) \le H\big(T_e \mid B_0^-(e)\big) + H_{\mathrm{bin}}\big(\varepsilon_{\mathrm{rare}}(e)\big) + H_{\mathrm{bin}}\big(\varepsilon_{\mathrm{unbal}}(e)\big) + m\,\mathbb{E}\big[\log g(B_e, A_e) - \delta_{\mathrm{rare}}(T_e)E_{\mathrm{rare}}(e) - \delta_{\mathrm{unbal}}E_{\mathrm{unbal}}(e)\big].$$
To bound $H(T_e \mid B_0^-(e))$, we have two valid bounds:
1. $H(T_e \mid B_0^-(e)) = H(B_e \mid B_0^-(e)) + H(A_e \mid B_e, B_0^-(e)) \le H(D_B(e)) + \mathbb{E}[\log \binom{q}{D_B(e)}] + H(D_A(e)) + \mathbb{E}[\log \binom{q}{D_A(e)}] \le h_{\mathrm{geom}}(\mathbb{E}[D_B(e)]) + h_{\mathrm{geom}}(\mathbb{E}[D_A(e)]) + (\mathbb{E}[D_B(e)] + \mathbb{E}[D_A(e)])\log q$, since $\binom{q}{s} \le q^s$ and $h_{\mathrm{geom}}(\mu)$ is the maximum entropy of any $\mathbb{Z}_{\ge 0}$-valued random variable with mean $\mu$.
2. Setting $D(e) := D_B(e) + D_A(e) \in \{0, \dots, 2q\}$, given $B_0^-(e)$ and $D(e) = s$ there are at most $\binom{2q}{s} \le (2q)^s$ choices for $(B_e, A_e)$ (flipping $s_1$ bits of $B_0^-(e)$ to get $B_e$ and $s_2 = s - s_1$ bits of $B_e^c$ to get $A_e$), giving $H(T_e \mid B_0^-(e)) \le h_{\mathrm{geom}}(\mathbb{E}[D(e)]) + \mathbb{E}[D(e)] \log(2q)$.

For the $|\mathcal{M}_{k,a,b} \setminus \mathcal{E}_{\mathrm{bulk}}| = \frac{1}{L} |\mathcal{M}_{k,a,b}|$ non-bulk edges ($\tilde{u}_i \in \{0, 1, 2, 4L-1\}$), we drop the conditioning on $x \prec M_e$ and bound $H(T_e) \le 2q \log 2$ directly, contributing at most $\frac{1}{L} \cdot \frac{2q \log 2}{8(d-1)} = \frac{q \log 2}{4(d-1)L}$ after dividing by $N$ (since $|\mathcal{M}_{k,a,b}| = N/4$). Substituting into (3.5)–(3.6), noting $\log(g(B_e, A_e)g(B_e^c, A_e^c)) = 2 \log M(q) - \Delta_{\mathrm{nd}}(e)$, dividing by $N$, averaging over all $4 d(d-1)$ tuples $(k, i, a, b)$, and applying Jensen's inequality to the concave functions $H_{\mathrm{bin}}$ and $h_{\mathrm{geom}}$ yields (3.3). $\square$

---

## 4. Exact Algebraic Non-Dominant Penalty, Rare/Unbalanced Penalties, and Path Triangle Inequality

### Lemma 4.1 (Exact Algebraic Non-Dominant Hamming Penalty)
For every integer $q \ge 3$ and every pair of nonempty proper subsets $A, B \subset [q]$ with $(A, B) \notin \mathcal{M}(K_q)$ and $g(A, B) g(A^c, B^c) > 0$, let $s := |A \triangle B^c| = |A \cap B| + |A^c \cap B^c|$. Define $C_{\mathrm{nd}}(q) := q^2 / 4$ if $q$ is even and $C_{\mathrm{nd}}(q) := (q+1)^2 / 4$ if $q$ is odd. Then
$$\Delta_{\mathrm{nd}}(A, B) = \log \frac{M(q)^2}{g(A, B) g(A^c, B^c)} \ge \frac{\max(s, 1)}{C_{\mathrm{nd}}(q)}. \tag{4.1}$$

*Proof.* Write $a = |A|, b = |B| \in \{1, \dots, q-1\}$, $c = |A \cap B|$, $m = |A^c \cap B^c| = q - a - b + c$, so $s = c + m$ and $x := c - m = a + b - q$ satisfies $|x| \le q - 2$ and $x \equiv s \pmod 2$.

*Case $s = 0$.* Then $B = A^c$, $a + b = q$, and since $(A, B) \notin \mathcal{M}(K_q)$, $g(A, B) = g(A^c, B^c) = ab \le M(q) - 1$ (for even $q$) or $M(q) - 2$ (for odd $q$). Hence $\Delta_{\mathrm{nd}}(A, B) \ge 2 \log \frac{M(q)}{M(q) - 1} \ge \frac{2}{M(q)} \ge \frac{8}{q^2} > \frac{1}{C_{\mathrm{nd}}(q)}$.

*Case $s \ge 1$.* By AM-GM, $4ab \le (a+b)^2 = (q+x)^2$ and $4(q-a)(q-b) \le (q-x)^2$. Writing $c = \frac{s+x}{2}$ and $m = \frac{s-x}{2}$, direct polynomial expansion yields the exact identity
$$16 \, g(A, B) g(A^c, B^c) \le \big((q+x)^2 - 4c\big)\big((q-x)^2 - 4m\big) = (q^2 - 2s)^2 - x^2 \big(2q^2 - 8q + 4s + 4 - x^2\big). \tag{4.2}$$
Let $\psi(u) := u(2q^2 - 8q + 4s + 4 - u)$ for $u = x^2 \in [0, (q-2)^2]$. Its derivative satisfies $\psi'(u) = 2q^2 - 8q + 4s + 4 - 2u \ge 2q^2 - 8q + 4s + 4 - 2(q-2)^2 = 4(s - 1) \ge 0$, so $\psi$ is non-decreasing on $[0, (q-2)^2]$ for all $q \ge 3$ and $s \ge 1$.

- **Subcase 1 ($q$ even):** Since $u = x^2 \ge 0$, $\psi(u) \ge \psi(0) = 0$, so $16 g_1 g_2 \le (q^2 - 2s)^2 = 16 M(q)^2 (1 - \frac{2s}{q^2})^2 \le 16 M(q)^2 e^{-4s/q^2}$.
- **Subcase 2 ($q$ odd, $x$ even):** Then $a + b = q + x$ is odd, so $4ab \le (q+x)^2 - 1$ and $4(q-a)(q-b) \le (q-x)^2 - 1$. Direct expansion gives the exact identity
  $$16 \, g_1 g_2 \le \big((q+x)^2 - 1 - 4c\big)\big((q-x)^2 - 1 - 4m\big) = (q^2 - 1 - 2s)^2 - x^2\big(2q^2 - 8q + 4s + 6 - x^2\big).$$
  If $q = 3$, then $|x| \le 1$ and $x$ even forces $x = 0$. If $q \ge 5$, then $x$ even and $|x| \le q-2$ forces $|x| \le q - 3$, so $2q^2 - 8q + 4s + 6 - x^2 \ge (q-1)^2 + 4(s-1) > 0$. Thus in all cases $16 g_1 g_2 \le (q^2 - 1 - 2s)^2 = 16 M(q)^2 (1 - \frac{2s}{q^2-1})^2 \le 16 M(q)^2 e^{-4s/(q^2-1)} < 16 M(q)^2 e^{-4s/(q+1)^2}$.
- **Subcase 3 ($q$ odd, $x$ odd):** Then $u = x^2 \ge 1$, so by monotonicity of $\psi$, $16 g_1 g_2 \le (q^2 - 2s)^2 - \psi(1) = (q^2 - 2s)^2 - (2q^2 - 8q + 4s + 3)$. Setting $t := s - 1 \in \{0, \dots, q-1\}$, direct algebraic expansion gives the exact identity
  $$(q^2 - 1)^2\left(1 - \frac{2s}{(q+1)^2}\right)^2 - \Big[(q^2 - 2s)^2 - (2q^2 - 8q + 4s + 3)\Big] = \frac{4}{(q+1)^2}\Big[(q-1)^2 + 2qt\big((q-1)(q+3) - 2t\big)\Big] > 0,$$
  since $(q-1)(q+3) - 2t \ge (q-1)(q+1) > 0$. Hence $16 g_1 g_2 < 16 M(q)^2 (1 - \frac{2s}{(q+1)^2})^2 \le 16 M(q)^2 e^{-4s/(q+1)^2}$.

Taking logarithms yields (4.1) in every case. $\square$

### Lemma 4.2 (Additive Rare-Color and Unbalanced-Edge Penalties)
Let $m = 2d - 2$ and $t = \lfloor \alpha m / k_{\max} \rfloor$ with $\alpha \in (0, 1)$.
1. **Rare-color penalty:** For any realizable pair $T_e = (B, A)$ (with $a = |A|, b = |B|, c = |A \cap B|$), let $p_{\min}(a, b, c) := \min\big(\{\frac{b}{g_1} : a > c\} \cup \{\frac{b-1}{g_1} : c > 0, b \ge 2\} \cup \{\frac{a}{g_1} : b > c\} \cup \{\frac{a-1}{g_1} : c > 0, a \ge 2\}\big)$. Then $p_{\min}(a, b, c) \ge \frac{1}{2(q-1)}$, and
   $$H\big(f|_{M_e} \mid T_e = (B, A),\, E_{\mathrm{rare}}(e) = 1\big) \le m \log g(B, A) - m \, \delta_{\mathrm{rare}}(a, b, c),$$
   where
   $$\delta_{\mathrm{rare}}(a, b, c) := -\frac{1}{m} \log\left((a + b) \sum_{r=0}^2 \binom{m}{r} p_{\min}^r (1 - p_{\min})^{m-r}\right) \ge \frac{m-2}{m}\log\frac{2q-2}{2q-3} - \frac{\log\big(2q(1 + m + \binom{m}{2})\big)}{m}. \tag{4.3}$$
2. **Unbalanced dominant-edge penalty:** For any dominant pattern $P = (B, A) \in \mathcal{M}(K_q)$,
   $$H\big(f|_{M_e} \mid T_e = P,\, E_{\mathrm{rare}}(e) = 0,\, E_{\mathrm{unbal}}(e) = 1\big) \le m \log M(q) - m \, \delta_{\mathrm{unbal}},$$
   where $\delta_{\mathrm{unbal}} := d_{\mathrm{bin}}\!\left(\frac{\alpha}{k_{\max}} \,\Big\|\, \frac{1}{k_{\max}}\right) - \frac{\log q}{m} \ge \frac{1 - \alpha + \alpha \log \alpha}{k_{\max}} - \frac{\log q}{m}$.

*Proof.* (1) Under the uniform distribution on the $g_1 = ab - c$ valid color pairs $(x, y) \in A \times B$ ($x \neq y$) of a single edge of $M_e$, a color $x \in A \setminus B$ appears on the $M_v$-endpoint with probability $b/g_1 \ge 1/a \ge 1/(q-1)$, and $x \in A \cap B$ appears with probability $(b-1)/g_1$ (note $b \ge 2$ whenever $x \in A \cap B$ actually occurs on $M_v$, since $b = 1$ forbids $x$ on $M_v$), which is $\ge (b-1)/(ab) \ge 1/(2a) \ge 1/(2(q-1))$. Across the $m$ independent disjoint edges of $M_e$, the count of $x$ is $\mathrm{Bin}(m, p_x)$ with $p_x \ge p_{\min}$. Taking a union bound over all $a + b \le 2q$ colors and using the monotonicity of $\mathbb{P}(\mathrm{Bin}(m, p) \le 2)$ in $p$ gives (4.3). (2) When $P = (B, A) \in \mathcal{M}(K_q)$, $A \cap B = \emptyset$, so each of the $q$ colors appears independently with probability $\ge 1/k_{\max}$; the exact Chernoff–Cramér lower tail $\mathbb{P}(\mathrm{Bin}(m, 1/k_{\max}) \le \alpha m / k_{\max}) \le e^{-m d_{\mathrm{bin}}(\alpha/k_{\max} \| 1/k_{\max})}$ and union bound over $q$ colors give the result, with $d_{\mathrm{bin}}(\alpha p \| p) \ge (1 - \alpha + \alpha \log \alpha) p$ following from $\log(1 + y) \ge y/(1+y)$ for $y = \frac{(1-\alpha)p}{1-p}$. $\square$

### Lemma 4.3 (4-Edge Path Hamming Triangle Inequality)
For every bulk edge $e = (u, v) \in \mathcal{E}_{\mathrm{bulk}}$ (in direction $k$ with shift direction $i \neq k$), let $e_0 := w(e) = (u - 2e_i, v - 2e_i)$, $e_1 := (u - 2e_i, u - e_i)$, $e_2 := (u - e_i, u)$, and $e_3 := e$. Then deterministically for every proper coloring $f$,
$$D_B(e) \le C_{\mathrm{nd}}\big(\Delta_{\mathrm{nd}}(e_1) + \Delta_{\mathrm{nd}}(e_2)\big) + 3 E_{\mathrm{rare}}(e_0) + 2 E_{\mathrm{rare}}(e_1) + 2 E_{\mathrm{rare}}(e_2) + 2 E_{\mathrm{rare}}(e_3), \qquad D_A(e) \le C_{\mathrm{nd}}\Delta_{\mathrm{nd}}(e_3). \tag{4.4}$$
Consequently, averaging over all $4 d(d-1)$ tuples $(k, i, a, b)$ and all bulk edges $e \in \mathcal{E}_{\mathrm{bulk}}$,
$$\bar{\mu}_B + \bar{\mu}_A \le 3 C_{\mathrm{nd}} \bar{\Delta}_{\mathrm{nd}} + 9 \bar{\varepsilon}_{\mathrm{rare}} \le K_{\mathrm{tot}} \, \bar{\Delta}_{\mathrm{tot}}, \tag{4.5}$$
where $K_{\mathrm{tot}} := \max\big(3 C_{\mathrm{nd}},\, \sup_{(a,b,c)} \frac{3 C_{\mathrm{nd}} \Delta_{\mathrm{nd}}(a,b,c) + 9}{\Delta_{\mathrm{nd}}(a,b,c) + \delta_{\mathrm{rare}}(a,b,c)}\big) \le \max\big(3 C_{\mathrm{nd}},\, \frac{9}{\delta_{\mathrm{rare}}^{\mathrm{unif}}}\big)$.

*Proof.* Set $u_0 = u - 2e_i$, $u_1 = u - e_i$, $u_2 = u$, and write $B_0 := f(M_{u_0}^{(k)})$, $S_1 := f(M_{u_0}^{(i)})$, $S_2 := f(M_{u_1}^{(i)})$, $S_3 := f(M_{u_2}^{(i)})$. By the triangle inequality for symmetric difference $\triangle$,
$$D_B(e) = |B_0^-(e) \triangle B_e| \le |B_0^-(e) \triangle B_0| + |B_0 \triangle S_1| + |S_1 \triangle S_2^c| + |S_2^c \triangle S_3| + |S_3 \triangle B_e|.$$
1. $M_{u_0}^{(k)} \setminus (M_{u_0}^{(k)} \setminus \{u_1\}) = \{u_1\}$ has 1 vertex, so $|B_0^-(e) \triangle B_0| \le 1$; if nonzero, the color $f(u_1)$ appears only once on $M_{u_0}^{(k)}$, so $E_{\mathrm{rare}}(e_0) = 1$. Thus $|B_0^-(e) \triangle B_0| \le E_{\mathrm{rare}}(e_0)$.
2. $M_{u_0}^{(k)} \setminus M_{u_0}^{(i)} = \{u_0 \pm e_i\}$ has 2 vertices, so $|B_0 \setminus S_1| \le 2$, and if nonzero, some color of $B_0$ appears $\le 2$ times on $M_{u_0}^{(k)}$, forcing $E_{\mathrm{rare}}(e_0) = 1$. Symmetrically $|S_1 \setminus B_0| \le 2 E_{\mathrm{rare}}(e_1)$. Hence $|B_0 \triangle S_1| \le 2 E_{\mathrm{rare}}(e_0) + 2 E_{\mathrm{rare}}(e_1)$.
3. By Lemma 4.1 applied to $e_1 = (u_0, u_1)$ and $e_2 = (u_1, u_2)$, $|S_1 \triangle S_2^c| \le C_{\mathrm{nd}} \Delta_{\mathrm{nd}}(e_1)$ and $|S_2^c \triangle S_3| = |S_2 \triangle S_3^c| \le C_{\mathrm{nd}} \Delta_{\mathrm{nd}}(e_2)$.
4. Identically to (2), $|S_3 \triangle B_e| \le 2 E_{\mathrm{rare}}(e_2) + 2 E_{\mathrm{rare}}(e_3)$, and Lemma 4.1 on $e_3 = e$ gives $D_A(e) = |B_e^c \triangle A_e| \le C_{\mathrm{nd}} \Delta_{\mathrm{nd}}(e_3)$.

This proves (4.4). As $(a, b)$ runs over $\{0,1\}^2$ and $e = (u, u+e_k)$ runs over $\mathcal{M}_{k,a,b}$, the vertex $u$ visits every vertex of $\mathbb{T}$ exactly once; therefore $e_0$ and $e_3$ each visit every direction-$k$ edge once, while $e_1$ and $e_2$ each visit every direction-$i$ edge once. Averaging over all $d(d-1)$ ordered pairs $(k, i)$ ($k \neq i$) weights every direction equally, giving total coefficients $1 + 2 = 3$ on $C_{\mathrm{nd}}\Delta_{\mathrm{nd}}$ and $3 + 2 + 2 + 2 = 9$ on $E_{\mathrm{rare}}$, establishing (4.5). $\square$

---

## 5. 4-Cycle Vertex Separator and Harper Isoperimetry on $\{0, 1, 2\}^d$

Fix a coloring $f \in \mathrm{Hom}(\mathbb{T}, K_q)$ and $t \in [5, d - 2]$. Recall that an edge $e = (u, v)$ in direction $k$ is **strongly ideal** of pattern $P = (A, B) \in \mathcal{M}(K_q)$ if $f(M_u^{(k)}) = P_{\mathrm{opp}}(u)$, $f(M_v^{(k)}) = P_{\mathrm{opp}}(v)$, and every color in those sets appears at least $t$ times (where $P_{\mathrm{opp}}(x) := [q] \setminus P(x)$).

### Lemma 5.1 (Adjacency Consistency of Strongly Ideal Edges)
If two strongly ideal edges $e_1 = (u, v)$ and $e_2 = (u, w)$ share a vertex $u$, then they have the same dominant pattern $P(e_1) = P(e_2)$.

*Proof.* If $e_1, e_2$ lie in the same direction $k$, then $M_u^{(k)}$ is identical for both, so $P_{\mathrm{opp}}(u)$ is identical. If $e_1$ is in direction $k$ and $e_2$ is in direction $j \neq k$, suppose for contradiction that $P_1 \neq P_2$. Without loss of generality pick $c \in P_{1,\mathrm{opp}}(u) \setminus P_{2,\mathrm{opp}}(u)$. Then $c$ appears $\ge t \ge 3$ times on $M_u^{(k)}$; since $|M_u^{(k)} \setminus M_u^{(j)}| = 2$, $c$ appears at least once on $M_u^{(j)}$, contradicting $c \notin P_{2,\mathrm{opp}}(u)$. $\square$

For each $P \in \mathcal{M}(K_q)$, define:
- $V_P(f) := \{u \in \mathbb{T} : u \text{ is incident to at least one strongly ideal edge of pattern } P\}$,
- $V_P^{(2)}(f) := \{u \in V_P(f) : u \text{ is incident to strongly ideal edges of pattern } P \text{ in at least } 2 \text{ distinct directions}\}$,
- $V_{\mathrm{single}}(f) := \bigcup_{P \in \mathcal{M}(K_q)} \big(V_P(f) \setminus V_P^{(2)}(f)\big)$.

By Lemma 5.1, the sets $\{V_P(f)\}_{P \in \mathcal{M}(K_q)}$ are **pairwise disjoint**. Moreover, for every $u \in V_P^{(2)}(f)$, $N(u) = M_u^{(k_1)} \cup M_u^{(k_2)}$ for two distinct directions $k_1 \neq k_2$, so $f(N(u)) = P_{\mathrm{opp}}(u)$ and hence $f(u) \in P(u)$ (every vertex in $V_P^{(2)}(f)$ is in pattern $P$). Define the separator sets
$$B_1 := \left\{u \in \mathbb{T} : \mathrm{deg}_{\mathrm{bad}}(u) \ge \frac{t - 2}{2}\right\}, \qquad B_2 := \left\{u \in \mathbb{T} : |N(u) \cap V_{\mathrm{single}}(f)| \ge \frac{t - 2}{2}\right\},$$
$$B_{\mathrm{vertex}} := B_1 \cup B_2, \qquad W := \begin{cases} \emptyset & q \text{ even}, \\ \{u \in \mathbb{T} : |N(u) \cap B_{\mathrm{vertex}}| \ge d\} & q \text{ odd}, \end{cases} \qquad S(f) := B_{\mathrm{vertex}} \cup W.$$

### Lemma 5.2 (4-Cycle Vertex Separator Bound)
Let $\varepsilon_{\mathrm{bad}}(f) := |E_{\mathrm{bad}}(f)| / (dN)$. Then:
1. $S(f)$ contains $\mathbb{T} \setminus \bigcup_{P \in \mathcal{M}(K_q)} V_P^{(2)}(f)$ and separates every $V_{P_1}^{(2)}(f) \setminus S(f)$ from every $V_{P_2}^{(2)}(f) \setminus S(f)$ ($P_1 \neq P_2$), meaning no edge of $\mathbb{T}$ joins $V_{P_1}^{(2)}(f) \setminus S(f)$ to $V_{P_2}^{(2)}(f) \setminus S(f)$.
2. Setting $\kappa_q := 1$ for even $q$ and $\kappa_q := 3$ for odd $q$,
   $$\frac{|S(f)|}{N} \le \kappa_q \cdot \frac{4d}{t - 2}\left(1 + \frac{d}{d - 1}\right) \varepsilon_{\mathrm{bad}}(f) =: C_{\mathrm{sep}}(q, d) \, \varepsilon_{\mathrm{bad}}(f). \tag{5.1}$$

*Proof.* (1) Every vertex $u \notin \bigcup_P V_P^{(2)}(f)$ has strongly ideal edges in at most one direction (at most $2$ strongly ideal edges), so $\mathrm{deg}_{\mathrm{bad}}(u) \ge 2d - 2 \ge \frac{t-2}{2}$, hence $u \in B_1 \subseteq S(f)$.

Now suppose $u \in \mathcal{E} \cap V_{P_1}^{(2)}(f)$ and $v \in \mathcal{O} \cap V_{P_2}^{(2)}(f)$ are adjacent along direction $k$, with $P_1 = (A_1, B_1) \neq P_2 = (A_2, B_2)$.
- **Case 1a ($A_2 \setminus A_1 \neq \emptyset$):** Pick $c \in A_2 \setminus A_1$. Since $v \in V_{P_2}^{(2)}(f)$, $c$ appears $\ge t$ times on some $M_v^{(j_2)} \subseteq N(v)$; excluding $\{v \pm e_k\}$ leaves at least $t - 2$ neighbors $v' = v + \sigma e_j$ ($j \neq k$) with $f(v') = c \notin A_1$. For each such $v'$, its 4-cycle partner $u' = u + \sigma e_j \sim u$ is adjacent to $v'$ and hence cannot lie in $V_{P_1}^{(2)}(f)$ (which forces $f(N(u')) = A_1$). Thus $u$ has $\ge t - 2$ neighbors $u' \notin V_{P_1}^{(2)}(f)$. For each such $u'$, either $u' \notin V_{P_1}(f)$ (so $(u, u') \in E_{\mathrm{bad}}(f)$ by Lemma 5.1) or $u' \in V_{P_1}(f) \setminus V_{P_1}^{(2)}(f) \subseteq V_{\mathrm{single}}(f)$. By pigeonhole, $u \in B_1 \cup B_2 = B_{\mathrm{vertex}}$.
- **Case 1b ($B_1 \setminus B_2 \neq \emptyset$):** Symmetrically, $v \in B_{\mathrm{vertex}}$.
- **Case 2 ($A_2 \subseteq A_1$ and $B_1 \subseteq B_2$):** Since $A_1 \sqcup B_1 = [q] = A_2 \sqcup B_2$ and $P_1 \neq P_2$, this forces $|A_2| < |A_1|$, which is **impossible when $q$ is even** (so $W = \emptyset$ suffices for even $q$). When $q$ is odd, $A_1 \setminus A_2 = B_2 \setminus B_1 = \{c\}$. Consider all $2d - 2$ parallel pairs $(u', v') = (u + \sigma e_j, v + \sigma e_j)$ ($j \neq k$). If at least $t - 2$ of the $u'$ lie outside $V_{P_1}^{(2)}(f)$, then $u \in B_{\mathrm{vertex}}$ as above; if at least $t - 2$ of the $v'$ lie outside $V_{P_2}^{(2)}(f)$, then $v \in B_{\mathrm{vertex}}$. Otherwise, since $2t \le d$ (verified by `verify.py` for every parameter setting, as $\alpha \le 0.30$ and $k_{\max} \ge 2$ imply $t \le 0.30(d-1)$), at least $(2d - 2) - 2(t - 2) = 2d - 2t + 2 > d$ pairs $(u', v')$ satisfy $u' \in \mathcal{O} \cap V_{P_1}^{(2)}$ and $v' \in \mathcal{E} \cap V_{P_2}^{(2)}$. On every such pair $(v', u')$, $A_1 \setminus A_2 = \{c\} \neq \emptyset$ and $B_2 \setminus B_1 = \{c\} \neq \emptyset$, so Case 1a/1b places $u' \in B_{\mathrm{vertex}}$ (and $v' \in B_{\mathrm{vertex}}$). Therefore $u$ has $\ge d$ neighbors in $B_{\mathrm{vertex}}$, so $u \in W \subseteq S(f)$.

(2) By double counting: $|B_1| \le \frac{2 |E_{\mathrm{bad}}|}{ (t-2)/2 } = \frac{4d}{t-2} \varepsilon_{\mathrm{bad}} N$; every vertex in $V_{\mathrm{single}}$ has $\ge 2d-2$ bad edges, so $|V_{\mathrm{single}}| \le \frac{2 |E_{\mathrm{bad}}|}{2d-2} = \frac{d}{d-1} \varepsilon_{\mathrm{bad}} N$, whence $|B_2| \le \frac{2d}{(t-2)/2} |V_{\mathrm{single}}| \le \frac{4d^2}{(d-1)(t-2)} \varepsilon_{\mathrm{bad}} N$. Finally, for odd $q$, double counting edges between $W$ and $B_{\mathrm{vertex}}$ gives $d |W| \le 2d |B_{\mathrm{vertex}}|$, so $|W| \le 2 |B_{\mathrm{vertex}}|$ and $|S| \le 3 |B_{\mathrm{vertex}}|$. $\square$

### Lemma 5.3 (Harper Pushforward Isoperimetry on $(B_0, \pi_{B_0})$ for Half-Space Measures)
Let $\mu_{2d}$ be the uniform probability measure on the $2d$-dimensional hypercube $Q_{2d} = \{0, 1\}^{2d}$. For any subset $U \subseteq B_0 = \{0, 1, 2\}^d$ with $\pi_{B_0}(U) \in [\alpha, \frac{1}{2}]$ ($0 < \alpha \le \frac{1}{2}$), its external vertex boundary $\partial_V^{B_0} U := \{v \in B_0 \setminus U : \exists u \in U,\, u \sim v\}$ satisfies
$$\pi_{B_0}\big(\partial_V^{B_0} U\big) \ge h_{\mathrm{Harp}}(2d, \alpha), \tag{5.2}$$
where $h_{\mathrm{Harp}}(n, \alpha) := \min\{\binom{n}{j_{\min}}, \binom{n}{j_{\min}+1}\} \cdot 2^{-n}$ for the unique $j_{\min} \le \lfloor n/2 \rfloor$ with $\sum_{r=0}^{j_{\min}-1}\binom{n}{r}2^{-n} < \alpha \le \sum_{r=0}^{j_{\min}} \binom{n}{r}2^{-n}$. Moreover, for all $d \ge 1$ and $0 < \alpha \le \frac{1}{2}$,
$$h_{\mathrm{Harp}}(2d, \alpha) \ge \frac{\alpha}{2 \sqrt{d \log(2 / \alpha)} + 4} =: h_{\mathrm{elem}}(d, \alpha). \tag{5.3}$$

*Proof.* Define the graph contraction $\Phi \colon Q_{2d} \to B_0$ by $\Phi(a_1, b_1, \dots, a_d, b_d) := (a_1 + b_1, \dots, a_d + b_d)$. Since $a_i + b_i \sim \mathrm{Bin}(2, \frac{1}{2}) = w$, $\Phi$ pushes $\mu_{2d}$ exactly onto $\pi_{B_0}$. Flipping one coordinate of $Q_{2d}$ changes one coordinate of $\Phi$ by $\pm 1$, so $\Phi^{-1}(\partial_V^{B_0} U) \supseteq \partial_V^{Q_{2d}}(\Phi^{-1}(U))$. Set $A := \Phi^{-1}(U) \subset Q_{2d}$, so $\mu_{2d}(A) = \pi_{B_0}(U) \in [\alpha, \frac{1}{2}]$. Since $\sum_{r=0}^{d-1}\binom{2d}{r}2^{-2d} = \frac{1 - \binom{2d}{d}2^{-2d}}{2} < \frac{1}{2} < \sum_{r=0}^d \binom{2d}{r}2^{-2d}$, there is a unique integer $j \in [j_{\min}, d]$ and $\theta \in (0, 1]$ such that $|A| = \sum_{r=0}^{j-1}\binom{2d}{r} + \theta \binom{2d}{j}$. By Harper's vertex isoperimetric theorem on $Q_{2d}$, $|\partial_V^{Q_{2d}}(A)|$ is minimized by the simplicial initial segment $I(|A|)$ consisting of all layers $0, \dots, j-1$ plus a subset $L \subset \binom{[2d]}{j}$ of size $|L| = \theta\binom{2d}{j}$. Its external boundary is the disjoint union of $\binom{[2d]}{j} \setminus L$ (size $(1-\theta)\binom{2d}{j}$) and the upper shadow $\partial^+ L \subset \binom{[2d]}{j+1}$. By the local LYM inequality (double counting edges between $L$ and $\partial^+ L$), $|\partial^+ L| \ge \frac{2d - j}{j + 1}|L| = \theta\binom{2d}{j+1}$, so
$$|\partial_V^{Q_{2d}}(A)| \ge (1 - \theta)\binom{2d}{j} + \theta\binom{2d}{j+1} \ge \min\!\left(\binom{2d}{j}, \binom{2d}{j+1}\right).$$
Because $\binom{2d}{r}$ is strictly increasing for $0 \le r \le d$ and $\binom{2d}{d+1} = \binom{2d}{d-1}$, for every $j \in [j_{\min}, d]$ we have $\min(\binom{2d}{j}, \binom{2d}{j+1}) \ge \min(\binom{2d}{j_{\min}}, \binom{2d}{j_{\min}+1})$ (trivially for $j = j_{\min}$, since $\binom{2d}{j} \ge \binom{2d}{j_{\min}}$ for $j_{\min} \le j \le d-1$, and since $\binom{2d}{d+1} = \binom{2d}{d-1} \ge \binom{2d}{j_{\min}}$ when $j = d > j_{\min}$). Dividing by $2^{2d}$ yields (5.2).

*(Remark on the upper measure limit $\frac{1}{2}$.)* Requiring $\pi_{B_0}(U) \le \frac{1}{2}$ (rather than $1 - \alpha$) is essential for the external boundary bound (5.2): when $\pi_{B_0}(U) \in (\frac{1}{2}, 1 - \alpha]$, the external boundary of $U$ is the interior boundary of $U^c$ and can lie in layer $j_{\min} - 1$ rather than $j_{\min}$. For instance, at $q=3, d=153, \alpha = 5/712$, taking $W$ to be the union of coordinate-sum layers $\le 131$ plus the vertices in layer $132$ with first two coordinates zero and setting $U := B_0 \setminus W$ gives $\pi_{B_0}(U) \approx 0.992820 \in [\alpha, 1 - \alpha]$, while $\pi_{B_0}(\partial_V^{B_0} U) \le 0.002189 < 0.002553 \approx h_{\mathrm{Harp}}(306, 5/712)$ (verified in Layer 4 of `verify.py`). By contrast, its complement $W$ satisfies $\pi_{B_0}(W) \approx 0.007180 \in [\alpha, \frac{1}{2}]$ and obeys (5.2).

For the elementary lower bound (5.3), let $X \sim \mathrm{Bin}(2d, \frac{1}{2})$ and set $k_0 := \lceil d - \sqrt{d \log(2/\alpha)} \rceil$. By Hoeffding's inequality, $\mathbb{P}(X < k_0) \le \exp(-2(d - k_0)^2 / (2d)) \le \alpha / 2$. Since $p_r := \binom{2d}{r} 2^{-2d}$ is strictly increasing for $0 \le r \le j_{\min} \le d$,
$$\frac{\alpha}{2} < \mathbb{P}(k_0 \le X \le j_{\min}) = \sum_{r = \max(0, k_0)}^{j_{\min}} p_r \le (j_{\min} - k_0 + 1) p_{j_{\min}} \le \left(\sqrt{d \log(2/\alpha)} + 2\right) p_{j_{\min}}.$$
For $j_{\min} \le d - 1$, $p_{j_{\min}} \le p_{j_{\min}+1}$ directly; for $j_{\min} = d$, $\min(p_d, p_{d+1}) = p_{d-1} = \frac{d}{d+1} p_d \ge \frac{1}{2} p_d$ and $\sum_{r=0}^{d-1} p_r = \frac{1 - p_d}{2} < \alpha \le \frac{1}{2}$ implies $p_{d-1} = \frac{d}{d+1}\binom{2d}{d}2^{-2d} \ge \frac{1}{4\sqrt{d}} \ge \frac{1/2}{2\sqrt{d\log 4} + 4} \ge h_{\mathrm{elem}}(d, \alpha)$. In all cases (5.3) holds. $\square$

---

## 6. Partitioning $\Omega_{\mathrm{all\,bad}}$: Case A (Split) and Case B (Face KL Deficit)

Let $\Omega_{\mathrm{all\,bad}} := \bigcap_{y \in \mathbb{T}_{2L}^d} \{f \in \mathrm{Hom}(\mathbb{T}, K_q) : B_y \text{ is bad}\}$. To upper-bound $|\Omega_{\mathrm{all\,bad}}|$, we assign to every $f \in \Omega_{\mathrm{all\,bad}}$ and every block $y \in \mathbb{T}_{2L}^d$ a discrete label $\tau_y(f)$ (note that $\tau$ is used solely to partition $\Omega_{\mathrm{all\,bad}}$ for counting; it is never used in the chessboard estimate):
- If $\max_{P \in \mathcal{M}(K_q)} \pi_{B_y}(V_P^{(2)}(f) \cap B_y) < 1 - \delta_{\mathrm{blk}}$, set $\tau_y(f) := \mathtt{SPLIT}$.
- Otherwise, there is a unique dominant pattern $P_y \in \mathcal{M}(K_q)$ with $\pi_{B_y}(V_{P_y}^{(2)}(f) \cap B_y) \ge 1 - \delta_{\mathrm{blk}}$. Since every vertex in $V_{P_y}^{(2)}(f)$ is in $P_y$, Condition (1) of "$B_y$ is $P_y$-good" holds automatically. Because $B_y$ is bad, Condition (2) must fail for $P_y$: there exist a boundary face $F_y$ (among $2d$ faces), a parity $s_y \in \{\mathcal{E}, \mathcal{O}\}$, and a color $c_y \in P_y(s_y)$ such that $\pi_{F_y}(\{x \in F_y \cap s_y : f(x) = c_y\} \mid s_y) < \frac{\beta_{\mathrm{face}}}{|P_y(s_y)|}$. Set $\tau_y(f) := (P_y, F_y, s_y, c_y)$.

The number of possible labels per block is at most $1 + |\mathcal{M}(K_q)| \cdot (2d) \cdot q \le 1 + 4 d q \cdot 2^q$, so the number of global labelings $\tau = (\tau_y)_{y \in \mathbb{T}_{2L}^d}$ is at most $(1 + 4dq \cdot 2^q)^{M_{\mathrm{blocks}}}$. Thus
$$\frac{1}{N} \log \frac{|\Omega_{\mathrm{all\,bad}}|}{M(q)^{N/2}} \le \frac{q \log 2 + \log(4dq + 1)}{2^d} + \max_{\tau} \frac{1}{N} \log \frac{|\Omega_\tau|}{M(q)^{N/2}}, \tag{6.1}$$
where $\Omega_\tau := \{f \in \Omega_{\mathrm{all\,bad}} : \tau(f) = \tau\}$. Fix any nonempty $\Omega_\tau$ and let $f \sim \mathrm{Unif}(\Omega_\tau)$. Partition $\mathbb{T}_{2L}^d = \mathcal{B}_1(\tau) \sqcup \mathcal{B}_2(\tau)$ into $\mathtt{SPLIT}$ blocks and face-deficient blocks.

### Case A: $|\mathcal{B}_1(\tau)| \ge \frac{1}{2} M_{\mathrm{blocks}}$
Fix any $f \in \Omega_\tau$ and any $y \in \mathcal{B}_1(\tau)$. We claim $\pi_{B_y}(S(f) \cap B_y) \ge \tilde{h}(2d, \delta_{\mathrm{blk}} / 4) := \min\big(\delta_{\mathrm{blk}} / 4,\; h_{\mathrm{Harp}}(2d, \delta_{\mathrm{blk}} / 4)\big)$.
- If $\pi_{B_y}(S(f) \cap B_y) \ge \delta_{\mathrm{blk}} / 4$, the claim holds immediately.
- Otherwise, $\sum_{P} \pi_{B_y}(V_P^{(2)}(f) \cap B_y \setminus S(f)) > 1 - \delta_{\mathrm{blk}}/4$, while each individual summand is $< 1 - \delta_{\mathrm{blk}}$. Grouping the pairwise disjoint sets $\{V_P^{(2)}(f) \cap B_y \setminus S(f)\}_P$ greedily into two disjoint unions $U_1, U_2$ yields $\pi_{B_y}(U_1), \pi_{B_y}(U_2) \ge \delta_{\mathrm{blk}} / 4$ (if some summand is $\ge \delta_{\mathrm{blk}}/4$, make it $U_1$ and the rest $U_2$, giving $\pi(U_2) > (1-\delta_{\mathrm{blk}}/4) - (1-\delta_{\mathrm{blk}}) = \frac{3}{4}\delta_{\mathrm{blk}}$; otherwise accumulate summands into $U_1$ until $\pi(U_1) \in [\frac{1}{4}\delta_{\mathrm{blk}}, \frac{1}{2}\delta_{\mathrm{blk}}]$). Let $U_* \in \{U_1, U_2\}$ be the **smaller** of the two separated unions: because $U_1 \cap U_2 = \emptyset$, $\pi_{B_y}(U_1) + \pi_{B_y}(U_2) \le 1$, so
  $$\frac{\delta_{\mathrm{blk}}}{4} \le \pi_{B_y}(U_*) \le \frac{1}{2}.$$
  By Lemma 5.2(1), no edge of $B_y$ joins $U_1$ to $U_2$, so $\partial_V^{B_y} U_* \subseteq S(f) \cap B_y$. Applying the half-space Harper pushforward bound (Lemma 5.3) to $U_*$ yields $\pi_{B_y}(S(f) \cap B_y) \ge \pi_{B_y}(\partial_V^{B_y} U_*) \ge h_{\mathrm{Harp}}(2d, \delta_{\mathrm{blk}}/4) \ge \tilde{h}(2d, \delta_{\mathrm{blk}}/4)$.

Averaging over all $y \in \mathbb{T}_{2L}^d$ via Lemma 2.2(1) and applying Lemma 5.2(2) gives, for every $f \in \Omega_\tau$,
$$\varepsilon_{\mathrm{bad}}(f) \ge \frac{|S(f)|}{C_{\mathrm{sep}}(q, d) N} \ge \frac{\tilde{h}(2d, \delta_{\mathrm{blk}}/4)}{2 C_{\mathrm{sep}}(q, d)} =: \varepsilon_{\min}(q, d). \tag{6.2}$$
Since $E_{\mathrm{bad}}(f)$ is the disjoint union of $\{T_e \notin \mathcal{M}(K_q)\}$, $\{T_e \in \mathcal{M}(K_q), E_{\mathrm{rare}}=1\}$, and $\{E_{\mathrm{unbal}}=1\}$, we have $\bar{\Delta}_{\mathrm{tot}} \ge \delta_{\mathrm{eff}} \, \varepsilon_{\min} =: D_{\min}(q, d)$, where $\delta_{\mathrm{eff}} := \min(\delta_{\min}, \delta_{\mathrm{comb,rare}}, \delta_{\mathrm{unbal}})$. Because $x \mapsto h_{\mathrm{geom}}(x)/x$ and $x \mapsto H_{\mathrm{bin}}(\min(\frac{1}{2}, x))/x$ are strictly decreasing on $(0, \infty)$, Proposition 3.2 and Lemma 4.3 imply
$$\frac{1}{N} \log \frac{|\Omega_\tau|}{M(q)^{N/2}} \le -\frac{1}{4}\big(1 - R(q, d)\big) D_{\min}(q, d) + \frac{q \log 2}{4(d-1)L}, \tag{6.3}$$
where the **Shearer ratio** is
$$R(q, d) := \frac{\Phi_T(K_{\mathrm{tot}} D_{\min} / 2, \, K_{\mathrm{tot}} D_{\min} / 2) + H_{\mathrm{bin}}(\min(\frac{1}{2}, D_{\min}/\delta_{\mathrm{comb,rare}})) + H_{\mathrm{bin}}(\min(\frac{1}{2}, D_{\min}/\delta_{\mathrm{unbal}}))}{2(d - 1) D_{\min}}. \tag{6.4}$$
Whenever $R(q, d) < 1$, Case A incurs a strictly positive entropy drop $\mathrm{drop}_A := \frac{1}{4}(1 - R(q, d)) D_{\min} > 0$ per vertex!

### Case B: $|\mathcal{B}_2(\tau)| \ge \frac{1}{2} M_{\mathrm{blocks}}$
Fix $\gamma_0 := \frac{1}{20} = 0.05$ (assuming $\varepsilon_{\min} < \gamma_0 / 32$, verified in all cases).
- If $\bar{\varepsilon}_{\mathrm{bad}} \ge \gamma_0 / 32$, then $\bar{\Delta}_{\mathrm{tot}} \ge \delta_{\mathrm{eff}} \bar{\varepsilon}_{\mathrm{bad}} > D_{\min}$ already holds, so the exact same bound (6.3) yields entropy drop $\ge \mathrm{drop}_A$.
- Otherwise, $\bar{\varepsilon}_{\mathrm{bad}} < \gamma_0 / 32$. For each $y \in \mathcal{B}_2(\tau)$ with $\tau_y = (P_y, F_y, s_y, c_y)$, define
  $$\gamma_y := \sum_{x \in F_y \cap s_y} \pi_{F_y}(x \mid s_y) \cdot \frac{1}{2d} \sum_{e \ni x} \mathbb{P}(e \in E_{\mathrm{bad}}(f)).$$
  Since $\pi_{F_y}(x \mid s_y) = 8 \pi_{B_y}(x) \mathbf{1}_{\{x \in F_y \cap s_y\}}$, Lemma 2.2(1) gives $\sum_{y \in \mathcal{B}_2(\tau)} \pi_{F_y}(x \mid s_y) \le 8 \frac{M_{\mathrm{blocks}}}{N}$ for every $x \in \mathbb{T}$. Therefore $\frac{1}{|\mathcal{B}_2(\tau)|} \sum_{y \in \mathcal{B}_2(\tau)} \gamma_y \le \frac{8 M_{\mathrm{blocks}}}{|\mathcal{B}_2(\tau)|} \bar{\varepsilon}_{\mathrm{bad}} \le 16 \bar{\varepsilon}_{\mathrm{bad}} < \gamma_0 / 2$. By Markov's inequality, the subset $\mathcal{B}_2^*(\tau) := \{y \in \mathcal{B}_2(\tau) : \gamma_y < \gamma_0\}$ has size $|\mathcal{B}_2^*(\tau)| \ge \frac{1}{2}|\mathcal{B}_2(\tau)| \ge \frac{1}{4} M_{\mathrm{blocks}}$.

  For each $y \in \mathcal{B}_2^*(\tau)$, let $(x, e)$ be sampled by drawing $x \sim \pi_{F_y}(\cdot \mid s_y)$ and then choosing $e \ni x$ uniformly among the $2d$ incident edges. Because $\pi_{B_y}(B_y \setminus V_{P_y}^{(2)}(f)) \le \delta_{\mathrm{blk}}$ deterministically and $\pi_{B_y}(F_y \cap s_y) = \frac{1}{8}$, we have $\mathbb{P}(x \in V_{P_y}^{(2)}(f)) \ge 1 - 8\delta_{\mathrm{blk}} > 1 - \frac{\beta_{\mathrm{face}}}{k_{\max}}$. Whenever $x \in V_{P_y}^{(2)}(f)$ and $e = (u, v) \ni x$ is strongly ideal ($e \notin E_{\mathrm{bad}}(f)$), Lemma 5.1 forces $e$ to have dominant pattern $P_y$, i.e., $f(M_u^{(k)}) = P_{y,\mathrm{opp}}(u)$ and $f(M_v^{(k)}) = P_{y,\mathrm{opp}}(v)$, which means the **parity-ordered** pattern satisfies $P_e = P_y$ identically for both parities of $u$. Thus
  $$\bar{p}_y := \mathbb{E}_{(x, e)}\big[\mathbb{P}(P_e = P_y)\big] \ge 1 - \frac{\beta_{\mathrm{face}}}{k_{\max}} - \gamma_0 =: p_T, \qquad \bar{r}_y := \mathbb{E}_{(x, e)}\big[\mathbb{P}(P_e = P_y, f(x) = c_y)\big] < \frac{\beta_{\mathrm{face}}}{|P_y(s_y)|}.$$
  By the data-processing inequality for KL divergence and **joint convexity of the perspective function** $(p, r) \mapsto p \, d_{\mathrm{bin}}(r/p \| v)$ ($v = 1/|P_y(s_y)| \ge 1/k_{\max}$), Jensen's inequality gives
  $$\mathbb{E}_{(x, e)}\Big[\mathbb{P}(P_e = P_y) \, D_{\mathrm{KL}}\big(\mathcal{L}(f(x) \mid P_e = P_y) \,\|\, \mathrm{Unif}(P_y(s_y))\big)\Big] \ge p_T \, d_{\mathrm{bin}}\!\left(\frac{\beta_{\mathrm{face}}}{p_T k_{\max}} \,\Big\|\, \frac{1}{k_{\max}}\right).$$
  Summing over $y \in \mathcal{B}_2^*(\tau)$ and dividing by the overlap bound $8 M_{\mathrm{blocks}}$ yields
  $$D_{\mathrm{avg}} \ge \frac{1}{32} \, p_T \, d_{\mathrm{bin}}\!\left(\frac{\beta_{\mathrm{face}}}{p_T k_{\max}} \,\Big\|\, \frac{1}{k_{\max}}\right) =: D_{\mathrm{avg},\min}. \tag{6.5}$$
  Finally, in (3.3): if $\bar{\Delta}_{\mathrm{tot}} \ge D_{\min}$ then the Shearer error minus $\frac{1}{4}\bar{\Delta}_{\mathrm{tot}}$ is $\le 0$; if $\bar{\Delta}_{\mathrm{tot}} < D_{\min}$ then by monotonicity of $\Phi_T$ and $H_{\mathrm{bin}}(\min(\frac{1}{2}, \cdot))$, the Shearer error is strictly bounded by $\frac{1}{4} R(q, d) D_{\min} < \frac{1}{4} D_{\min}$. In both cases, Case B incurs entropy drop at least $\mathrm{drop}_B := \frac{1}{2} D_{\mathrm{avg},\min} - \frac{1}{4} D_{\min} > 0$.

Combining Cases A and B with (2.1) and (6.1), whenever $\mathrm{drop} := \min(\mathrm{drop}_A, \mathrm{drop}_B) > 2 \cdot \frac{q\log 2 + \log(4dq+1)}{2^d}$ and $L$ is sufficiently large so that $\frac{q \log 2}{4(d-1)L} \le \frac{1}{4}\mathrm{drop}$, we obtain
$$\mu_L\left(\bigcap_{y \in \mathbb{T}_{2L}^d} \{B_y \text{ is bad}\}\right) \le \exp\Big(-N \cdot \tfrac{1}{4}\mathrm{drop}\Big), \tag{6.6}$$
and therefore by the Chessboard Estimate (Lemma 2.3) with $V_{\mathrm{eff}} = N / M_{\mathrm{blocks}} = 2^d$, for every subset $\mathcal{S} \subseteq \mathbb{T}_{2L}^d$,
$$\mu_L\left(\bigcap_{y \in \mathcal{S}} \{B_y \text{ is bad}\}\right) \le p_{\mathrm{block}}^{|\mathcal{S}|}, \qquad p_{\mathrm{block}} := \exp\!\left(-2^d \cdot \tfrac{1}{4}\mathrm{drop}\right). \tag{6.7}$$

---

## 7. 2D Peierls Contours, Site-Reflection Gluing, and Periodic Maximal-Entropy Gibbs States

### Proposition 7.1 (Uniform Long-Range Order on $\mathbb{T}_{4L}^d$)
Assume $8 e \, p_{\mathrm{block}} < \frac{1}{2}$. Then for all sufficiently large $L$ and every $y \in \mathbb{T}_{2L}^d$,
$$\mu_L\big(B_0 \text{ is bad}\big) \le p_{\mathrm{block}}, \qquad \mu_L\big(\exists P_1 \neq P_2 : B_0 \text{ is } P_1\text{-good and } B_y \text{ is } P_2\text{-good}\big) \le \eta_0 + \varepsilon_L, \tag{7.1}$$
where
$$\eta_0 := d \, p_{\mathrm{block}} + \lceil d / 2 \rceil \sum_{m=4}^\infty 2m (8 e \, p_{\mathrm{block}})^m, \qquad \varepsilon_L := 2\lceil d / 2 \rceil (2L)^2 (8 e \, p_{\mathrm{block}})^{2L} \xrightarrow{L \to \infty} 0.$$

*Proof.* The first bound is (6.7) with $\mathcal{S} = \{0\}$. For the second, connect $0$ to $y = (y_1, \dots, y_d)$ through $r := \lceil d/2 \rceil$ intermediate points $z^{(0)} = 0, z^{(1)} = (y_1, y_2, 0, \dots, 0), \dots, z^{(r)} = y$, where each consecutive pair $(z^{(j-1)}, z^{(j)})$ lies in a common 2D coordinate plane $\mathcal{P}_j \cong \mathbb{T}_{2L}^2$. By a union bound, either some intermediate $B_{z^{(j)}}$ ($1 \le j \le r-1$) is bad (probability $\le d \, p_{\mathrm{block}}$) or some consecutive pair in $\mathcal{P}_j$ is good in distinct patterns $P \neq P'$.

Within a 2D plane $\mathcal{P} \cong \mathbb{T}_{2L}^2$, let $C$ be the $\ell_1$-connected component of $P$-good blocks containing $z^{(j-1)}$. By Lemma 2.4(2), its external vertex boundary $\partial_{\mathrm{ext}} C$ consists solely of bad blocks and separates $z^{(j-1)}$ from $z^{(j)}$ on $\mathbb{T}_{2L}^2$. Let $\Gamma \subseteq \partial_{\mathrm{ext}} C$ be a minimal $\ell_\infty$-connected (king's-move, maximum degree $\Delta = 8$) bad contour of size $m := |\Gamma| \ge 4$ separating $z^{(j-1)}$ from $z^{(j)}$ (note that a pair of wrapping contours, such as rows $2$ and $6$ separating $(0,0)$ and $(0,4)$ on $\mathbb{T}_8^2$, can avoid any single horizontal anchoring row). Split by size:
- **Small contours ($4 \le m < 2L$):** Because $|\Gamma| < 2L$, $\Gamma$ cannot wrap around either coordinate direction of $\mathbb{T}_{2L}^2$ (it omits at least one row and at least one column), so $\Gamma$ embeds into a $(2L - 1)\times(2L - 1)$ planar square inside $\mathbb{Z}^2$ where it separates $z^{(j-1)}$ from $z^{(j)}$. Thus at least one of $z^{(j-1)}$ or $z^{(j)}$ lies in a bounded component of $\mathbb{Z}^2 \setminus \Gamma$, and the $+e_1$ ray from that point hits $\Gamma$ within distance $k \in \{1, \dots, m\}$, yielding at most $2m$ possible starting vertices for $\Gamma$.
- **Large / wrapping contours ($m \ge 2L$):** Every such contour contains at least one of the $(2L)^2$ vertices of $\mathbb{T}_{2L}^2$.

In any graph of maximum degree $\Delta = 8$, the number of connected $m$-vertex subsets containing a fixed vertex is at most $(e \Delta)^m = (8e)^m$ (e.g., Bollobás, *The Art of Mathematics*, Ch. 45). By (6.7) and a union bound over both cases (using $\sum_{m=2L}^\infty (8e\,p_{\mathrm{block}})^m \le 2(8e\,p_{\mathrm{block}})^{2L}$ since $8e\,p_{\mathrm{block}} < \frac{1}{2}$), the probability of disagreement within $\mathcal{P}_j$ is at most
$$\sum_{m=4}^{2L - 1} 2m (8e\, p_{\mathrm{block}})^m + (2L)^2 \sum_{m=2L}^{\infty} (8e\, p_{\mathrm{block}})^m \le \sum_{m=4}^\infty 2m (8e\, p_{\mathrm{block}})^m + 2(2L)^2 (8e\, p_{\mathrm{block}})^{2L}.$$
Summing over $j = 1, \dots, r$ yields (7.1). $\square$

### Proposition 7.2 (Maximal-Entropy Gibbs Limit and Grid-Independent Phase Multiplicity)
Under the hypothesis of Proposition 7.1 with $8 p_{\mathrm{block}} + 4 \eta_0 < \delta_{\mathrm{blk}}$ (implied by $2^d \cdot \frac{1}{4}\mathrm{drop} > \log(16 d e / \delta_{\mathrm{blk}}) + 2$), proper $q$-colorings on $\mathbb{Z}^d$ admit at least $|\mathcal{M}(K_q)|$ distinct, pairwise mutually singular, $(2\mathbb{Z})^d$-periodic maximal-entropy Gibbs states $\{\mu_P\}_{P \in \mathcal{M}(K_q)}$.

*Proof.*
1. **Site-reflection gluing.** Partition proper $q$-colorings of the box $[0, 2L]^d$ by their boundary values $\eta$ on $\partial [0, 2L]^d$, writing $Z_{[0,2L]^d}(\eta)$ for the count with boundary $\eta$. Reflecting $[0, 2L]^d$ across each hyperplane $x_i = 2L$ maps $0 \mapsto 4L \equiv 0 \pmod{4L}$ and fixes $2L$, so any $2^d$-tuple of proper colorings of $[0, 2L]^d$ sharing the same boundary configuration $\eta$ glues (after coordinate reflections) into a distinct proper $q$-coloring of $\mathbb{T}_{4L}^d$. Since $|\partial [0, 2L]^d| \le 2d (2L+1)^{d-1}$, Jensen's inequality gives
   $$Z_{\mathbb{T}_{4L}^d} \ge \sum_{\eta \in [q]^{\partial [0,2L]^d}} Z_{[0,2L]^d}(\eta)^{2^d} \ge q^{-(2^d - 1)|\partial [0,2L]^d|} \Big(Z^{\mathrm{free}}_{[0,2L]^d}\Big)^{2^d}. \tag{7.2}$$
   Taking $(4L)^{-d} \log$ and letting $L \to \infty$ gives $\liminf_{L \to \infty} (4L)^{-d} \log Z_{\mathbb{T}_{4L}^d} \ge h_{\mathrm{top}}(q, d)$.
2. **Weak limit and maximal entropy via fixed-box subadditivity.** By compactness of $[q]^{\mathbb{Z}^d}$, choose a subsequence $L_n \to \infty$ along which $\mu_{L_n} \Rightarrow \mu$. Since each $\mu_{L_n}$ is invariant under all $\mathbb{Z}^d$-translations and color permutations $\mathfrak{S}_q$ and satisfies the proper $q$-coloring DLR equations on finite boxes inside $\mathbb{T}_{4L_n}^d$, $\mu$ is a $\mathbb{Z}^d$-translation-invariant, $\mathfrak{S}_q$-invariant Gibbs state on $\mathbb{Z}^d$. To prove $h(\mu) = h_{\mathrm{top}}(q, d)$ without lifting finite-torus laws periodically to $\mathbb{Z}^d$ (whose periodic lifts have KS entropy density zero), fix any integer box side length $K \ge 1$ and set $\Lambda_K := [0, K-1]^d$. For any $4L > K$, write $m := \lfloor 4L / K \rfloor$ and partition $\mathbb{T}_{4L}^d$ into $m^d$ pairwise disjoint translates $\Lambda_K + K u$ ($u \in \{0, \dots, m-1\}^d$) plus a remainder $R_{L, K}$ of cardinality $|R_{L, K}| = (4L)^d - (mK)^d \le d K (4L)^{d-1}$. By Shannon entropy subadditivity and translation invariance of $\mu_L$ on $\mathbb{T}_{4L}^d$,
   $$\frac{\log Z_{\mathbb{T}_{4L}^d}}{(4L)^d} = \frac{H(\mu_L)}{(4L)^d} \le \frac{m^d}{(4L)^d} H\big(\mu_L|_{\Lambda_K}\big) + \frac{d K}{4L} \log q.$$
   Passing to the limit $L = L_n \to \infty$ at **fixed** $K$, weak convergence gives $H(\mu_{L_n}|_{\Lambda_K}) \to H(\mu|_{\Lambda_K})$, while $m^d / (4L_n)^d \to K^{-d}$ and $\frac{dK}{4L_n}\log q \to 0$. Combining with (7.2) yields $h_{\mathrm{top}}(q, d) \le K^{-d} H(\mu|_{\Lambda_K})$ for every $K \ge 1$. Now letting $K \to \infty$ gives $h(\mu) = \lim_{K \to \infty} K^{-d} H(\mu|_{\Lambda_K}) \ge h_{\mathrm{top}}(q, d)$; since $h(\mu) \le h_{\mathrm{top}}(q, d)$ always holds, we obtain $h(\mu) = h_{\mathrm{top}}(q, d)$. Furthermore, because $\{B_0 \text{ is } P_1\text{-good and } B_y \text{ is } P_2\text{-good}\}$ are clopen cylinder events and $\varepsilon_{L_n} \to 0$, (7.1) passes to $\mu$ for every $y \in \mathbb{Z}^d$ with upper bound $\eta_0$.
3. **Construction of $|\mathcal{M}(K_q)|$ periodic maximal-entropy Gibbs states (both even and odd $q$).** By the multidimensional ergodic theorem under $(2\mathbb{Z})^d$-shifts, both the block-goodness Cesàro densities $\rho_P(\omega) := \lim_{R \to \infty} (2R+1)^{-d} \sum_{y \in [-R, R]^d} \mathbf{1}\{B_y(\omega) \text{ is } P\text{-good}\}$ and the **grid-independent** vertex-agreement densities
   $$\nu_P(\omega) := \lim_{R \to \infty} \frac{1}{(2R+1)^d} \sum_{x \in [-R, R]^d} \mathbf{1}\big\{\omega(x) \in P(s(x))\big\}$$
   exist $\mu$-a.s., satisfy $\sum_{P \in \mathcal{M}(K_q)} \rho_P \le 1$ (Lemma 2.4(1)), and are measurable with respect to the $(2\mathbb{Z})^d$-invariant tail $\sigma$-algebra $\mathcal{T}$. By dominated convergence and (7.1),
   $$\mathbb{E}_\mu\!\left[\sum_{P \in \mathcal{M}(K_q)} \rho_P^2\right] = \lim_{R \to \infty} \frac{1}{(2R+1)^{2d}} \sum_{y, y' \in [-R, R]^d} \mu\big(\exists P : B_y, B_{y'} \text{ both } P\text{-good}\big) \ge 1 - 2 p_{\mathrm{block}} - \eta_0.$$
   Set $\theta := 1 - \frac{1}{4}\delta_{\mathrm{blk}}$ and $A_P := \{\rho_P > \theta\}$. On $(\bigcup_P A_P)^c$, $\sum_P \rho_P^2 \le \theta \sum_P \rho_P \le \theta$, so
   $$1 - 2 p_{\mathrm{block}} - \eta_0 \le \mu\!\left(\bigcup_P A_P\right) + \theta\left(1 - \mu\!\left(\bigcup_P A_P\right)\right) \implies \mu\!\left(\bigcup_P A_P\right) \ge 1 - \frac{4(2 p_{\mathrm{block}} + \eta_0)}{\delta_{\mathrm{blk}}} > 0.$$
   Now define the **grid-independent** tail events
   $$E_P := \left\{\omega \in [q]^{\mathbb{Z}^d} : \nu_P(\omega) > 1 - \frac{5}{4}\delta_{\mathrm{blk}} \;\text{ and }\; \nu_Q(\omega) \le 1 - \frac{3}{2}\delta_{\mathrm{blk}} \;\;\forall Q \in \mathcal{M}(K_q) \setminus \{P\}\right\}.$$
   We verify $A_P \subseteq E_P$ for every $P \in \mathcal{M}(K_q)$. By Lemma 2.2(1), for every $\omega$ and $Q \in \mathcal{M}(K_q)$, $\nu_Q(\omega) = \lim_{R \to \infty} (2R+1)^{-d} \sum_{y \in [-R, R]^d} \pi_{B_y}(\{x \in B_y : \omega(x) \in Q(s(x))\})$. On every $P$-good block $B_y$, Condition (1) gives $\pi_{B_y}(\omega \text{ in } P) \ge 1 - \delta_{\mathrm{blk}}$; meanwhile, for any $Q \neq P$, pick $s \in \{\mathcal{E}, \mathcal{O}\}$ and $c \in P(s) \setminus Q(s)$. Because the two opposite $x_1$-boundary faces $F_{y,1,0}$ and $F_{y,1,1}$ of $B_y$ are **disjoint**, each with $\pi_{B_y}(F_{y,1,\sigma} \cap s) = \frac{1}{8}$, Condition (2) yields
   $$\pi_{B_y}(\omega \notin Q) \ge \sum_{\sigma \in \{0, 1\}} \pi_{B_y}\big(\{x \in F_{y,1,\sigma} \cap s : \omega(x) = c\}\big) \ge 2 \cdot \frac{1}{8}\frac{\beta_{\mathrm{face}}}{k_{\max}} = \frac{801}{400}\delta_{\mathrm{blk}} > 2\delta_{\mathrm{blk}},$$
   so $\pi_{B_y}(\omega \text{ in } Q) \le 1 - 2\delta_{\mathrm{blk}}$. Hence for any $\omega \in A_P$,
   $$\nu_P(\omega) \ge \rho_P(\omega)(1 - \delta_{\mathrm{blk}}) > \left(1 - \frac{1}{4}\delta_{\mathrm{blk}}\right)(1 - \delta_{\mathrm{blk}}) > 1 - \frac{5}{4}\delta_{\mathrm{blk}},$$
   $$\nu_Q(\omega) \le \rho_P(\omega)(1 - 2\delta_{\mathrm{blk}}) + (1 - \rho_P(\omega)) = 1 - 2\delta_{\mathrm{blk}}\rho_P(\omega) < 1 - 2\delta_{\mathrm{blk}}\!\left(1 - \frac{1}{4}\delta_{\mathrm{blk}}\right) < 1 - \frac{3}{2}\delta_{\mathrm{blk}}$$
   (since $\delta_{\mathrm{blk}} < \frac{1}{2}$), proving $A_P \subseteq E_P$ and hence $\mu(\bigcup_P E_P) \ge \mu(\bigcup_P A_P) > 0$.

   Crucially, unlike the block-grid events $A_P$ (which are not preserved by a unit shift $T_{e_1}$ when $q$ is odd because $T_{e_1}$ shifts the $2\mathbb{Z}^d$-anchored block grid; e.g. for $q=3, d \ge 4$, the coloring with even sites $1$ and odd sites $3$ iff $x_1, x_2$ are both even, $2$ otherwise, is $(\{1\}, \{2,3\})$-good on every original block yet after a unit $e_1$-shift omits color $3$ on every $x_1$-even face), the vertex-density events $\{E_P\}_{P \in \mathcal{M}(K_q)}$ are pairwise disjoint, $(2\mathbb{Z})^d$-invariant, tail-measurable, and **strictly equivariant** under both $\mathfrak{S}_q$ and $T_{e_1}$: since $s(x + e_1) = \mathrm{opp}(s(x))$, $\nu_{P^{\mathrm{swap}}}(T_{e_1}\omega) = \nu_P(\omega)$ for every $\omega$, so $T_{e_1}^{-1}(E_{P^{\mathrm{swap}}}) = E_P$. Because $\mu$ is invariant under $\mathfrak{S}_q$ and $T_{e_1}$, and $\mathfrak{S}_q \times \langle T_{e_1} \rangle$ acts transitively on $\mathcal{M}(K_q)$ (covering both pattern sizes for odd $q$), we obtain
   $$\mu(E_P) = \frac{1}{|\mathcal{M}(K_q)|}\,\mu\!\left(\bigcup_{Q \in \mathcal{M}(K_q)} E_Q\right) > 0 \qquad \forall\, P \in \mathcal{M}(K_q).$$
   Define $\mu_P(\cdot) := \mu(\cdot \mid E_P)$. Because $E_P \in \mathcal{T}$ is $(2\mathbb{Z})^d$-invariant, each $\mu_P$ is a $(2\mathbb{Z})^d$-periodic Gibbs state; because $\{E_P\}$ are pairwise disjoint, the $|\mathcal{M}(K_q)|$ measures $\{\mu_P\}$ are pairwise mutually singular. Finally, by affine additivity of Kolmogorov–Sinai entropy across the $(2\mathbb{Z})^d$-invariant partition $\{E_P\} \cup \{(\bigcup_P E_P)^c\}$ and the variational bound $h(\nu) \le h_{\mathrm{top}}(q, d)$ for every $(2\mathbb{Z})^d$-invariant measure $\nu$,
   $$h_{\mathrm{top}}(q, d) = h(\mu) = \sum_{P \in \mathcal{M}(K_q)} \mu(E_P) h(\mu_P) + \mu\!\left(\Big(\bigcup_P E_P\Big)^c\right) h\!\left(\mu \,\Big|\, \Big(\bigcup_P E_P\Big)^c\right) \le h_{\mathrm{top}}(q, d),$$
   forcing $h(\mu_P) = h_{\mathrm{top}}(q, d)$ for every $P \in \mathcal{M}(K_q)$. $\square$

---

## 8. Proof of Theorems 1 and 2, Smooth Tail Monotonicity, and Gap-Free Outward-Rounded Certification

### Why Exact-Parameter Ratio Monotonicity Fails and How We Replace It
Because the exact-parameter Shearer ratio $R(q, d)$ in (6.4) depends on two discrete step functions — $t = \lfloor \alpha(2d-2)/k_{\max} \rfloor$ and the exact Harper layer $j_{\min}(2d, \alpha_H)$ — $R(q, d)$ is **not** monotone in $d$ near threshold. For example, at $q = 20$, $\alpha = \frac{1}{4}$, $\beta_{\mathrm{face}} = \frac{9}{20}$, $R(20, 2930) \approx 0.99999368 < 1$, whereas $R(20, 2938) \approx 1.00122081 > 1$ (and $R(20, d) > 1$ for $d \in \{2938, 2939, 2940\}$; similarly $R(13, 1528) > 1$ above $1522$). Hence checking only a single dimension $d_0(q)$ does not suffice to certify all $d \ge d_0(q)$.

We therefore replace single-point monotonicity with a **completely rigorous two-stage gap-free certification** for every $q$:

### Stage 1: Smooth Monotone Tail Bound for All $d \ge d_1(q)$
Fix $q \ge 3$, $\alpha \in (0, 0.30]$, and $\beta_{\mathrm{face}} = \frac{9}{20}$. Replace the discrete quantities in (6.4) by smooth, provably monotone bounds (valid for all $d$ with $\frac{2\alpha(d-1)}{k_{\max}} > 3$ and $2\alpha(d-1)/k_{\max} \le d/2$, noting $t = \lfloor 2\alpha(d-1)/k_{\max} \rfloor > \frac{2\alpha(d-1)}{k_{\max}} - 1$):
1. **Continuous rare-color penalty:** For every valid triple $(a, b, c)$ with $p_{\min} \in (0, 1)$, using $1 + m + \binom{m}{2} \le m^2$ ($m = 2d-2 \ge 2$),
   $$\delta_{\mathrm{rare}}(a, b, c; m) \ge \delta_{\mathrm{rare}}^{\mathrm{cont}}(a, b, c; m) := \left(1 - \frac{2}{m}\right)\log\frac{1}{1 - p_{\min}} - \frac{\log\big((a+b)m^2\big)}{m}.$$
   Since $\frac{\partial}{\partial m}\delta_{\mathrm{rare}}^{\mathrm{cont}} = \frac{2}{m^2}\log\frac{1}{1-p_{\min}} + \frac{\log((a+b)m^2) - 2}{m^2} > 0$ for all $m \ge 2$ and $a+b \ge 2$ (as $(a+b)m^2 \ge 8 > e^2$), $\delta_{\mathrm{comb,rare}}^{\mathrm{cont}}(q, d)$ is strictly increasing in $d$, $\delta_{\mathrm{unbal}}(q, d) = d_{\mathrm{bin}}(\alpha/k_{\max}\|1/k_{\max}) - \frac{\log q}{2d-2}$ is strictly increasing in $d$, $\delta_{\mathrm{eff}}^{\mathrm{cont}}(q, d)$ is non-decreasing in $d$, and $K_{\mathrm{tot}}^{\mathrm{cont}}(q, d)$ is non-increasing in $d$.
2. **Continuous separator and elementary Harper:** Set
   $$C_{\mathrm{sep}}^{\mathrm{cont}}(q, d) := \kappa_q \frac{4d}{\frac{2\alpha(d-1)}{k_{\max}} - 3}\left(1 + \frac{d}{d-1}\right) \ge C_{\mathrm{sep}}(q, d), \qquad h_{\mathrm{elem}}(d, \alpha_H) := \frac{\alpha_H}{2\sqrt{d\log(2/\alpha_H)} + 4} \le \tilde{h}(2d, \alpha_H).$$
   Because $\frac{d}{ad - b}$ is strictly decreasing in $d > b/a$ for $a, b > 0$, $C_{\mathrm{sep}}^{\mathrm{cont}}(q, d)$ is strictly decreasing in $d$. Moreover, for any $d_1$ and $\lambda := d / d_1 \ge 1$, $h_{\mathrm{elem}}(\lambda d_1, \alpha_H) \ge \lambda^{-1/2} h_{\mathrm{elem}}(d_1, \alpha_H)$. Hence $D_{\min}^{\mathrm{cont}}(q, d) := \delta_{\mathrm{eff}}^{\mathrm{cont}}(q, d)\frac{h_{\mathrm{elem}}(d, \alpha_H)}{2 C_{\mathrm{sep}}^{\mathrm{cont}}(q, d)}$ satisfies
   $$D_{\min}^{\mathrm{cont}}(q, \lambda d_1) \ge D_*(q, d) := \frac{D_{\min}^{\mathrm{cont}}(q, d_1)}{\sqrt{\lambda}} \qquad \forall \lambda = \frac{d}{d_1} \ge 1.$$
3. **Smooth entropy envelopes and exact $\lambda$-decay:** Using the elementary bounds $\frac{h_{\mathrm{geom}}(u)}{u} \le \tilde{g}_{\mathrm{geom}}(u) := \log(1/u) + 1 + u$ ($u > 0$) and $\frac{H_{\mathrm{bin}}(u)}{u} \le \tilde{g}_{\mathrm{bin}}(u) := 1 + \log(1/u)$ ($u \in (0, 1]$), define the smooth ratio $R^{\mathrm{cont}}(q, d_1)$ at $D_1 := D_{\min}^{\mathrm{cont}}(q, d_1)$ by
   $$R^{\mathrm{cont}}(q, d_1) := \frac{\min\big(K_1(\log q + \tilde{g}_{\mathrm{geom}}(K_1 D_1/2)),\; K_1(\log(2q) + \tilde{g}_{\mathrm{geom}}(K_1 D_1))\big) + \delta_{r,1}^{-1}\tilde{g}_{\mathrm{bin}}(D_1/\delta_{r,1}) + \delta_{u,1}^{-1}\tilde{g}_{\mathrm{bin}}(D_1/\delta_{u,1})}{2(d_1 - 1)}.$$
   Assume that at $d = d_1$ we certify simultaneously: (i) $R^{\mathrm{cont}}(q, d_1) < 1$; (ii) $\max(K_1 D_1, D_1/\delta_{r,1}, D_1/\delta_{u,1}) \le e^{-1}$ (so every $\tilde{g} \ge 2$); (iii) $\varepsilon_{\min}^{\mathrm{cont}}(q, d_1) < \gamma_0 / 32$ and $\mathrm{drop}_B(q, d_1) = \frac{1}{2}D_{\mathrm{avg},\min} - \frac{1}{4} D_1 > 0$; and (iv) the label-cost and Peierls inequalities hold with $\mathrm{drop}_1 := \min(\frac{1}{4}(1 - R^{\mathrm{cont}}(q, d_1))D_1, \mathrm{drop}_B(q, d_1))$.

   Then for **every** integer $d = \lambda d_1 \ge d_1$ ($\lambda \ge 1$), using the threshold $D_*(q, d) = D_1 / \sqrt{\lambda} \le D_{\min}^{\mathrm{cont}}(q, d)$ in Cases A and B:
   - Replacing $u \mapsto u/\sqrt{\lambda}$ increases $\tilde{g}_{\mathrm{geom}}(u)$ and $\tilde{g}_{\mathrm{bin}}(u)$ by at most $+\frac{1}{2}\log\lambda$, which by (ii) is at most $\frac{1}{4}\log\lambda$ times each corresponding term of $2(d_1 - 1)R^{\mathrm{cont}}(q, d_1)$. Since $\frac{d_1 - 1}{\lambda d_1 - 1} \le \frac{1}{\lambda}$,
     $$R(q, d; D_*(q, d)) \le \frac{1 + \frac{1}{4}\log\lambda}{\lambda}\,R^{\mathrm{cont}}(q, d_1) \le R^{\mathrm{cont}}(q, d_1) < 1 \qquad (\forall \lambda \ge 1),$$
     because $\frac{d}{d\lambda}\big(\frac{1 + \frac{1}{4}\log\lambda}{\lambda}\big) = \frac{-3/4 - \frac{1}{4}\log\lambda}{\lambda^2} < 0$ on $[1, \infty)$.
   - In Case B, since $D_*(q, d) \le D_1$ and $\delta_{\mathrm{eff}}^{\mathrm{cont}}(q, d) \ge \delta_{\mathrm{eff}}^{\mathrm{cont}}(q, d_1)$, $\bar{\varepsilon}_{\mathrm{bad}} \ge \gamma_0/32 \implies \bar{\Delta}_{\mathrm{tot}} \ge D_*(q, d)$, while $\bar{\Delta}_{\mathrm{tot}} < D_*(q, d)$ yields drop $\ge \frac{1}{2}D_{\mathrm{avg},\min} - \frac{1}{4}D_*(q, d) \ge \mathrm{drop}_B(q, d_1)$.
   - Hence $\mathrm{drop}(q, d) \ge \lambda^{-1/2}\mathrm{drop}_1$, while the label cost decays by $2^{-(d - d_1)}\frac{q\log 2 + \log(4dq+1)}{q\log 2 + \log(4d_1 q+1)} \ll \lambda^{-1/2}$ and $2^d \cdot \frac{1}{4}\mathrm{drop}(q, d)$ grows exponentially in $d - d_1$, strictly preserving both the label-cost and Peierls inequalities for **every** $d \ge d_1(q)$.

### Stage 2: Exhaustive Integer-by-Integer Certification on $[d_0(q), d_1(q) - 1]$
For each $q$ in Theorem 2 (and every $q \in [3, 44]$ in Theorem 1 where $d_{\mathrm{univ}}(q) = \lceil 3 q^2 \log q + 250 \rceil < d_1(q)$), `submission/verify.py` first certifies a smooth tail threshold $d_1(q)$ in outward-rounded interval arithmetic, and then **individually certifies every single integer $d \in \{d_0(q), d_0(q) + 1, \dots, d_1(q) - 1\}$** using exact outward-rounded interval arithmetic (with exact integer Pascal-recurrence Harper computation at every $d$). Thus **every integer $d \ge d_0(q)$** is certified with zero gaps. (Updating $d_0(13) = 1529$, $d_0(20) = 2941$, and $d_0(30) = 6981$ eliminates all discrete sawtooth dips above $d_0(q)$.)

### Universal Closed-Form Tail ($q \ge 45$, $d \ge C q^2 \log q$) and Asymptotic Constant $\frac{3}{2}$
Fix $\alpha = \frac{1}{4}$ and $\beta_{\mathrm{face}} = \frac{9}{20}$, and consider any $q \ge q_0$ and $d \ge C q^2 \log q$.
- Using Lemma 4.1 ($C_{\mathrm{nd}} \le \frac{(q+1)^2}{4}$, $\delta_{\min} \ge \frac{4}{(q+1)^2}$), Lemma 4.2 (uniform $p_{\min} \ge \frac{1}{2(q-1)}$ with $\delta_{\mathrm{rare}}^{\mathrm{cont}}$), and the elementary bound (5.3) for $h_{\mathrm{elem}}(d, \alpha_H)$ with $\alpha_H = \frac{50 \beta_{\mathrm{face}}}{801(q+1)} =: \frac{c_\alpha}{q+1}$, all ingredients are smooth and satisfy Stage 1 above, so for every fixed $q \ge q_0$ the bound at $d = C q^2 \log q$ rigorously implies the bound for **every** integer $d \ge C q^2 \log q$.
- For $q_0 = 45$ and $C = 3$, outward-rounded certification verifies $\frac{9}{\delta_{\mathrm{rare}}^{\mathrm{cont}}} < \frac{3}{4}(q+1)^2$ and $\frac{4}{(q+1)^2} < \min(\delta_{\mathrm{rare}}^{\mathrm{cont}}, \delta_{\mathrm{unbal}})$, so $K_{\mathrm{tot}} = \frac{3}{4}(q+1)^2$ and $\delta_{\mathrm{eff}} = \frac{4}{(q+1)^2}$ for all $q \ge 45$.
- Consequently, $K_{\mathrm{tot}} D_{\min} \ge c_{KD} \, (q+1)^{-2} \big(2\sqrt{d \log(2(q+1)/c_\alpha)} + 4\big)^{-1} = \Theta\big(q^{-3}(\log q)^{-1}\big)$ at $d = C q^2 \log q$. Using $\tilde{g}_{\mathrm{geom}}$ and $\tilde{g}_{\mathrm{bin}}$, the smooth Shearer ratio decomposes as $R^{\mathrm{cont}}(q, C q^2 \log q) \le t_1(q) + t_2(q) + t_3(q)$, where every term is manifestly decreasing in $q \ge q_0$:
  - $t_1(q) = \frac{3(1+1/q)^2}{8(C - 1/(q^2\log q))} \Big(4 + \frac{\log(2/c_{KD}) + 2\log(1+1/q) + \log(M_S \log q) + 1 + K_{\mathrm{tot}} D_{\min}}{\log q}\Big) \xrightarrow{q \to \infty} \frac{3/2}{C}$,
  - $t_2(q) = O\big(\frac{1}{q}\big) \to 0$, and $t_3(q) = O\big(\frac{1}{q}\big) \to 0$.
- For $C = 3$ and $q_0 = 45$, outward-rounded interval arithmetic certifies $t_1 \le 0.90163$, $t_2 \le 0.04928$, $t_3 \le 0.03108$, giving $R^{\mathrm{cont}}(q, d) \le 0.98200 < 1$ for **all** $q \ge 45$ and **all** $d \ge 3 q^2 \log q$ (with all $\tilde{g}$ arguments $< e^{-1}$), together with Case B positivity and Peierls log-margin $> 15991$.
- For every integer $q \in [3, 44]$, `verify.py` certifies $d_1(q)$ via Stage 1 and individually certifies every integer $d \in [\lceil 3 q^2 \log q + 250 \rceil,\, d_1(q) - 1]$ via Stage 2, completing the gap-free proof of Theorem 1 for **every** $q \ge 3$ and **every** $d \ge 3 q^2 \log q + 250$.
- Because $\lim_{q \to \infty} (t_1(q) + t_2(q) + t_3(q)) = \frac{3/2}{C}$, every $C > \frac{3}{2}$ satisfies $R^{\mathrm{cont}}(q, d) < 1$ for all sufficiently large $q$ and all $d \ge C q^2 \log q$ (for example, `verify.py` certifies $C = 1.60$ for all $q \ge 10^{30}$ with $R^{\mathrm{cont}} \le 0.98239 < 1$). Inverting $d = (\frac{3}{2} + o(1)) q^2 \log q$ using $\log d = (2 + o(1))\log q$ gives $q_c(d) \ge (\frac{2}{\sqrt{3}} - o(1))\sqrt{d / \log d}$.

### Independent Machine Certification (`submission/verify.py`)
All numerical and algebraic claims in Theorems 1–2 and Lemmas 2.1–5.3 are independently checked by `submission/verify.py` (zero third-party dependencies using 60-digit directed-rounding `decimal.Decimal` intervals, and identically with 50-digit `mpmath.iv`):
- **Layer 1:** Verifies the exact polynomial identities of Lemma 4.1 over integers and exhaustively certifies all 22,402 valid $(q, a, b, c)$ triples for $q \in [3, 25]$ in outward-rounded interval arithmetic.
- **Layer 2 (Gap-Free Two-Stage Certification):** Certifies every integer $d \ge d_0(q)$ for all 20 sharp thresholds in Theorem 2 (exhaustively checking every integer $d \in [d_0(q), d_1(q) - 1]$ plus the smooth monotone tail $d \ge d_1(q)$), certifies every integer $d \ge \lceil 3 q^2 \log q + 250 \rceil$ for all $q \in [3, 44]$ via the same two-stage scheme, certifies the monotone universal tail $d \ge 3 q^2 \log q$ for all $q \ge 45$ ($R^{\mathrm{cont}} \le 0.98200$), and certifies $C = 1.60$ for all $q \ge 10^{30}$ ($R^{\mathrm{cont}} \le 0.98239$).
- **Layer 3:** Enumerates all $Z(\mathbb{T}_4^2, 3) = 2970$ proper $3$-colorings of $\mathbb{T}_4^2$ in exact integer arithmetic, confirming site-RP ($\ge 0$ across 5 observables), the chessboard estimate ($[660, 468, 276, 228]$), reflection-gluing ($918 \le 2970$), the exact pushforward identity on $\mathbb{T}_4^2$ and $\mathbb{T}_8^3$, and the Edge-Shearer inequality ($7.99632 < 9.45593$).
- **Layer 4 (Negative Controls & Referee Counterexample Checks):** Verifies bond-RP fails ($\mathbb{E}[F \cdot \theta_{\mathrm{bond}} F] = -1/9 < 0$), unit-cube chessboard alone cannot beat the 2D Peierls constant ($\sqrt{3/4} > 1/3$), tightness of $d_0(q)$ fails at $d_0(q) - 1$ for $q \in \{3, 4, 5, 6, 8, 10, 13, 20\}$, $(q=3, d=2)$ is rejected, reproduces the exact $(q=3, d=153, \alpha=5/712)$ complement counterexample to the old $[\alpha, 1-\alpha]$ Lemma 5.3 ($\pi(U) \approx 0.992820$, $\pi(\partial_V U) \le 0.002189 < 0.002553$), and reproduces the exact $(q=20, \alpha=1/4, \beta_{\mathrm{face}}=9/20)$ non-monotonicity jump $R(20, 2930) \approx 0.999994 < 1 < 1.001221 \approx R(20, 2938)$.

---

## References

1. R. Peled and Y. Spinka, *Rigidity of proper colorings of $\mathbb{Z}^d$*, Invent. Math. 232 (2023), 79–162; arXiv:1808.03597.
2. R. Peled and Y. Spinka, *Three lectures on random proper colorings of $\mathbb{Z}^d$*, arXiv:2001.11566 (2020/2022).
3. R. Peled and Y. Spinka, *Long-range order in discrete spin systems*, Commun. Math. Phys. (2026); arXiv:2010.03177.
4. J. Engbers and D. Galvin, *$H$-coloring tori*, J. Combin. Theory Ser. B 102 (2012), 1110–1133; arXiv:1101.0840.
5. L. A. Goldberg, R. Martin, and M. Paterson, *Strong spatial mixing with fewer colors for lattice graphs*, SIAM J. Comput. 35 (2005), 486–517.
6. J. Fröhlich, R. Israel, E. H. Lieb, and B. Simon, *Phase transitions and reflection positivity. I. General theory and long range lattice models*, Commun. Math. Phys. 62 (1978), 1–34.
7. M. Biskup, *Reflection positivity and phase transitions in lattice spin models*, Methods of Contemporary Mathematical Statistical Physics, Lecture Notes in Math. 1970 (2009), 1–86.
8. J. Kahn, *Range of cube-indexed random walk*, Israel J. Math. 124 (2001), 189–201.
9. L. H. Harper, *Optimal numberings and isoperimetric problems on graphs*, J. Combin. Theory 1 (1966), 385–393.
10. H.-O. Georgii, *Gibbs Measures and Phase Transitions*, 2nd ed., de Gruyter (2011).
