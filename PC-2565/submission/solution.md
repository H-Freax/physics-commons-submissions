# Temperature-Uniform Plus-Boundary Ising Mixing in Dimensions $d \ge 3$: Zero-Temperature Coupling, All-Plus Quasi-Polynomial Mixing, Thick Slabs, and Full-Cube Sub-Surface-Barrier Bounds

**Problem:** Physics Commons `PC-2565` (`PC-002565`) — *Temperature-uniform quasi-polynomial plus-boundary Ising mixing in dimensions three and higher* (posed as Assumption 1.1 in Gheissari–Sly, `arXiv:2605.08052`, May 2026).

**Scope & Honest Summary of Results:**
The full conjecture of `PC-2565` asks whether for every $d \ge 3$ there exist $\beta_0(d) < \infty$ and $C(d) < \infty$ such that the worst-start continuous-time Glauber mixing time on the hypercube $\Lambda_L = [1, L]^d \subset \mathbb{Z}^d$ with all-$+$ boundary conditions satisfies $t_{\mathrm{mix}}(\Lambda_L^+, \beta) \le C \exp[(\log L)^C]$ uniformly for all $L \ge 1$ and $\beta > \beta_0(d)$. That full conjecture on $[1, L]^d$ remains open (indeed, even at fixed $\beta > \beta_0(d)$ without temperature uniformity, quasi-polynomial worst-start mixing on $[1, L]^d$ for $d \ge 3$ is open).

In this work we establish **five rigorous, quantitative theorems** that resolve `PC-2565` in three major regimes (the zero-temperature-coupled regime on full cubes, the all-plus initialization on full cubes for all $L$ and $\beta > \beta_0(d)$, and all $d$-dimensional slabs $[1, L]^{d-k} \times [1, H]^k$ with fixed or polylogarithmically growing thickness $H(L) \le (\log L)^\alpha$ uniformly in $\beta > \beta_0(d)$), and sharpen the full-cube worst-start bound to a **temperature-uniform** $\exp(C_d L^{d-2} \log(L+2))$ bound:

1. **Theorem 1 (All-$d \ge 3$ Zero-Temperature Coupling Regime & Reduction of `PC-2565`):** On every sub-box $\Lambda \subseteq [1, L]^d$ (including the full cube $[1, L]^d$), for all $\beta > \beta_0^{(1)}(d) := \frac{1}{2}\log(12 e (d-1))$ and all $L \ge 1$ satisfying $L^{d+2}(\log(L+2))^c \le \frac{1+e^{4\beta}}{16 C_1(d)}$ (in particular $L \le c'_d e^{\frac{4\beta}{d+2}} \beta^{-\frac{c}{d+2}}$), $t_{\mathrm{mix}}(\Lambda^+, \beta) \le C_1(d) L^2 (\log(L+2))^c$ uniformly in $\beta$. Consequently, `PC-2565` is strictly equivalent to bounding $t_{\mathrm{mix}}([1, L]^d, +, \beta)$ in the finite-$\beta$ window $\beta_0(d) < \beta \le \frac{d+2}{4}\log L + O_d(\log\log L)$.
2. **Theorem 2 (Self-Contained Temperature-Uniform Quasi-Polynomial Mixing from $\mathbf{+1}$ on $[1, L]^d$):** For every $d \ge 3$, every $L \ge 1$, and every $\beta > \beta_0^{(2)}(d) := \log(12 e (d-1))$, the mixing time from the all-$+$ start on the full cube $[1, L]^d$ satisfies $t_{\mathrm{mix}}^{(\mathbf{+1})}([1, L]^d, +, \beta) \le C_+(d) \exp\bigl(C_+(d) (\log(L+2))^{d-1}\bigr)$ (and is identically $0$ when $L \le c_d e^{4\beta}$). Every step is self-contained beyond the Peres–Winkler censoring inequality.
3. **Theorem 3 (Self-Contained Uniform Strong Spatial Mixing on $d$-Dimensional Slabs):** On every slab $\Lambda_{L,H}^{(d,k)} = [1, L]^{d-k} \times [1, H]^k$ ($1 \le k \le d-1$) with all-$+$ boundary conditions, for all $H \ge 1$ and all $\beta > \beta_0^{(3)}(d) := \frac{5}{3}\log(6 e (d-1))$ (explicit and independent of both $H$ and $L$), side-boundary influence at lateral distance $R \ge R_0(d, k, H) = \Theta_{d,k}(H^k \log(H+2))$ decays as $\le R H \exp(-\frac{3}{5} k \beta R)$. The proof is completely self-contained, including an elementary $\mathbb{Z}_2$-homology proof of dual plaquette ridge-connectedness and a discrete coarea Peierls cut argument.
4. **Theorem 4 (Temperature-Uniform Polynomial and Quasi-Polynomial Mixing on $d$-Dimensional Slabs, Including Growing Thickness $H(L) = (\log L)^\alpha$):** Combining Theorems 1 and 3 with Peres–Winkler censoring and Sinclair's canonical-path bound yields, uniformly for all $\beta > \beta_0(d)$ and all $1 \le H \le L$:
   - **Polynomial mixing** on thick 2D slabs $[1, L]^2 \times [1, H]^{d-2}$ (and 1D rods $[1, L] \times [1, H]^{d-1}$) for every fixed $H \ge 1$: $t_{\mathrm{mix}}([1, L]^2 \times [1, H]^{d-2}, +, \beta) \le C_d(H)\, L^{A_d H^{2(d-2)}\log(H+2)}$ (in $d=3$: $C_3(H)\, L^{A_3 H^2 \log(H+2)}$);
   - **Quasi-polynomial mixing** on general slabs $[1, L]^{d-k} \times [1, H]^k$ ($1 \le k \le d-1$) for fixed $H$ and for every polylogarithmically growing thickness $H(L) \le (\log(L+2))^\alpha$ ($\alpha \ge 0$).
5. **Theorem 5 (Temperature-Uniform $\exp(C_d L^{d-2}\log(L+2))$ Mixing on the Full Cube $[1, L]^d$):** Combining Theorems 1 and 2 with Dobrushin's infinite-cylinder interface rigidity in $d \ge 3$ (Dobrushin 1972/1973; Bricmont–Lebowitz–Pfister 1979; Gheissari–Lubetzky 2020, `arXiv:1901.04980v3`, Theorem 2.26 & Remark 1.4), a self-contained Ising hard-floor / soft-floor shifted-Dobrushin comparison (Lemma 7.1, adapting Chen–Gheissari–Lubetzky `arXiv:2409.06079v2`, Lemma 2.3 & Proposition 2.4 to all $d \ge 3$ and all $M \ge h$, and rigorously taking the cylinder half-height $K \to \infty$ via transfer-matrix weak convergence and uniform barrier-slice localization), and an exact moving-slab Peres–Winkler censoring induction gives $t_{\mathrm{mix}}([1, L]^d, +, \beta) \le C_5(d)\exp\bigl(C_5(d) L^{d-2} \log(L+2)\bigr)$ uniformly for all $L \ge 1$ and all $\beta > \beta_0^{\mathrm{cube}}(d)$ (e.g., $\exp(C_3 L \log(L+2))$ in $d = 3$), upgrading the fixed-$\beta$ $\exp(O_\beta(L^{d-2}\log L))$ bound noted in Gheissari–Sinclair (2022/2024) to explicit uniformity as $\beta \to \infty$.

---

## 1. Setup, Notation, and Literature Context

Fix an integer dimension $d \ge 3$ and a finite box $\Lambda \subset \mathbb{Z}^d$. Let $E(\mathbb{Z}^d)$ denote the nearest-neighbor edge set of $\mathbb{Z}^d$, and let $\partial \Lambda := \{w \in \mathbb{Z}^d \setminus \Lambda : \exists u \in \Lambda,\; u \sim w\}$ be the exterior vertex boundary of $\Lambda$. Given an inverse temperature $\beta > 0$ and a boundary configuration $\eta \in \{\pm 1\}^{\mathbb{Z}^d \setminus \Lambda}$, the zero-field ferromagnetic Ising Gibbs measure on $\Omega_\Lambda := \{\pm 1\}^\Lambda$ is
$$\mu_{\Lambda, \beta}^\eta(\sigma) = \frac{1}{Z_{\Lambda, \beta}^\eta} \exp\!\bigl(\beta H_\Lambda^\eta(\sigma)\bigr), \qquad H_\Lambda^\eta(\sigma) := \sum_{\substack{\{u,v\} \in E(\mathbb{Z}^d) \\ \{u,v\} \cap \Lambda \neq \emptyset}} \sigma_u \sigma_v,$$
with the convention $\sigma_w := \eta_w$ for $w \notin \Lambda$. When $\eta \equiv +1$ we write $\mu_{\Lambda, \beta}^+$ (or $\mu_\Lambda^+$).

The **continuous-time heat-bath (Glauber) dynamics** $(X_t)_{t \ge 0}$ on $\Lambda$ with boundary condition $\eta$ assigns each site $v \in \Lambda$ an independent rate-$1$ Poisson clock. Whenever the clock at $v$ rings at time $t$, $X_t(w) = X_{t^-}(w)$ for $w \neq v$, while $X_t(v)$ is resampled from $\mu_{\Lambda, \beta}^\eta(\sigma_v = \cdot \mid \sigma_{\Lambda \setminus \{v\}} = X_{t^-}(\Lambda \setminus \{v\}))$:
$$\mathbb{P}\bigl(X_t(v) = +1 \mid X_{t^-}\bigr) = \frac{e^{\beta S_v}}{e^{\beta S_v} + e^{-\beta S_v}} = \frac{1}{1 + e^{-2\beta S_v}}, \qquad S_v := \sum_{w \sim v} X_{t^-}(w). \tag{1.1}$$
Because every vertex $v \in \mathbb{Z}^d$ has even degree $2d$, the neighbor sum $S_v$ always takes values in $2\mathbb{Z} \cap [-2d, 2d]$. In the **zero-temperature limit** $\beta \to \infty$, (1.1) converges to the majority rule with fair coin tie-breaking:
$$\mathbb{P}\bigl(X_t^\infty(v) = +1 \mid X_{t^-}^\infty\bigr) = \mathbf{1}_{\{S_v > 0\}} + \tfrac{1}{2}\mathbf{1}_{\{S_v = 0\}}. \tag{1.2}$$
Let $P_{\Lambda, t}^{\eta}(\sigma_0, \cdot)$ denote the law of $X_t$ started from $\sigma_0 \in \Omega_\Lambda$. The worst-start mixing time is
$$t_{\mathrm{mix}}(\Lambda^\eta, \beta) := \inf\left\{t \ge 0 : \max_{\sigma_0 \in \Omega_\Lambda} \bigl\|P_{\Lambda, t}^{\eta}(\sigma_0, \cdot) - \mu_{\Lambda, \beta}^\eta\bigr\|_{\mathrm{TV}} \le \frac{1}{4}\right\},$$
and the mixing time from a specific start $\sigma_0$ (e.g., $\mathbf{+1}$ or $\mathbf{-1}$) is denoted $t_{\mathrm{mix}}^{(\sigma_0)}(\Lambda^\eta, \beta)$.

### Primary-Source Literature Audit
- **Two dimensions ($d = 2$):** Martinelli (1994) proved $t_{\mathrm{mix}}(\Lambda_L^+, \beta) \le \exp(c_\beta L^{1/2+\epsilon})$ at large $\beta$; Martinelli–Toninelli (2010, `arXiv:0905.3040`) improved this to $\exp(c_\beta L^\epsilon)$; Lubetzky–Martinelli–Sly–Toninelli (2013, `arXiv:1012.1271`) established quasi-polynomial mixing $L^{c_\beta \log L}$ for all $\beta > \beta_c(2)$; Gheissari–Sly (May 2026, `arXiv:2605.08052`, Theorem 3) established **temperature-uniform** quasi-polynomial mixing $\exp(C(1 \vee \log L)^3)$ for all $\beta > \beta_0(2)$ and showed (Theorem 2) that in any $d \ge 2$ the uniform-in-$\beta$ quasi-polynomial assumption (`Assumption 1.1` = `PC-2565`) implies rapid phase ordering from biased i.i.d. initializations; Ganguly–Gheissari (Nov 2026, `arXiv:2611.31180`) proved polynomial mixing $L^{C_\beta}$ for each fixed $\beta > \beta_c(2)$.
- **Zero temperature in $d \ge 3$ ($\beta = \infty$):** Caputo–Martinelli–Simenhaus–Toninelli (2011, `arXiv:1007.3599`) proved that in $d = 3$ on $[1, L]^3$ with $+$ boundary, the absorption time $\tau_+$ from $\mathbf{-1}$ satisfies $L^2 / (c \log L) \le \tau_+ \le C L^2 (\log L)^c$ with high probability; Lacoin (2013, `arXiv:1102.3466`) extended the upper bound $\tau_+ \le C(d) L^2 (\log L)^{10}$ to every dimension $d \ge 4$.
- **Finite low temperature in $d \ge 3$:** Worst-start quasi-polynomial mixing on $[1, L]^d$ with $+$ boundary remains open even for fixed $\beta > \beta_0(d)$. Using Dobrushin's interface rigidity (Dobrushin 1972; Gheissari–Lubetzky 2020, `arXiv:1901.04980`), Gheissari–Sinclair (2022/2024, `arXiv:2106.11296`, Remark following Theorem 1.1) observed that the trivial $\exp(O_\beta(L^{d-1}))$ bound improves to $\exp(O_\beta(L^{d-2}\log L))$ at fixed large $\beta$, while mixing from a $\frac{1}{2}$–$\frac{1}{2}$ mixture of $\mathbf{+1}$ and $\mathbf{-1}$ on the torus $(\mathbb{Z}/L\mathbb{Z})^d$ is quasi-polynomial via weak spatial mixing within a phase.

---

## 2. Self-Contained Combinatorial, Homological, and Markov-Chain Preliminaries

We first establish five elementary lemmas from first principles so that Theorems 1–4 are self-contained (using only standard FKG monotonicity and the Peres–Winkler censoring inequality).

### Lemma 2.1 (Dual Plaquette Adjacency Degree and Rooted Animal Bound)
Let $(\mathbb{Z}^d)^*$ denote the dual $(d-1)$-plaquette graph of $\mathbb{Z}^d$, where each vertex is a $(d-1)$-dimensional unit plaquette dual to a lattice edge $e \in E(\mathbb{Z}^d)$, and two distinct plaquettes are adjacent if and only if they share a $(d-2)$-dimensional boundary face (a **ridge**). Then:
1. Every plaquette has exactly $2(d-1)$ boundary ridges, and every ridge is incident to exactly $4$ plaquettes. Consequently, $(\mathbb{Z}^d)^*$ is regular of degree
   $$\Delta_{\mathrm{pl}}(d) = 6(d-1). \tag{2.1}$$
2. For any vertex $p_0$ in any graph $G$ of maximum degree $\Delta \ge 3$ and any integer $m \ge 1$, the number $N_m(p_0)$ of connected vertex subsets of $G$ of cardinality $m$ containing $p_0$ satisfies
   $$N_m(p_0) \le \bigl(e(\Delta - 1)\bigr)^{m-1} e \left(\frac{\Delta - 1}{\Delta - 2}\right)^2 \le (e \Delta)^m \qquad (\text{for } \Delta \ge 6). \tag{2.2}$$

*Proof.* (1) Represent a $(d-1)$-plaquette by its doubled center $2u + e_a \in \mathbb{Z}^d$ (one odd coordinate $a \in \{1,\dots,d\}$, $d-1$ even coordinates). Its boundary $(d-2)$-ridges are obtained by shifting any of the $d-1$ even coordinates by $\pm 1$, giving $2(d-1)$ distinct ridges (each having exactly two odd coordinates $\{a, j\}$). Each ridge is incident to the $4$ plaquettes obtained by shifting either odd coordinate $a$ or $j$ by $\pm 1$; excluding the original plaquette leaves $3$ neighbors per ridge. Since distinct ridges of a plaquette share no other incident plaquette (shifting back $a$ gives two neighbors differing from $2u+e_a$ in both coordinates $a$ and $j$, while shifting back $j$ gives the unique coplanar neighbor differing by $\pm 2 e_j$), all $3 \cdot 2(d-1) = 6(d-1)$ neighbors are distinct.

(2) Consider independent site percolation on $G$ with open probability $p \in (0, 1)$, conditioning on $p_0$ being open. For each connected subset $S \subset V(G)$ with $p_0 \in S$ and $|S| = m$, the event $\mathcal{E}_S := \{\text{open cluster of } p_0 \text{ equals } S\}$ requires all $m-1$ vertices in $S \setminus \{p_0\}$ to be open and all vertices in the exterior vertex boundary $\partial_{\mathrm{ext}} S$ to be closed. Because $S$ is connected, $|\partial_{\mathrm{ext}} S| \le \sum_{v \in S} \deg(v) - 2(m-1) \le (\Delta - 2)m + 2$. The events $\{\mathcal{E}_S\}$ are pairwise disjoint over all connected $S \ni p_0$ of size $m$, so
$$1 \ge \sum_{|S|=m,\, p_0 \in S} \mathbb{P}(\mathcal{E}_S) \ge N_m(p_0)\, p^{m-1} (1 - p)^{(\Delta - 2)m + 2}.$$
Setting $p = \frac{1}{\Delta - 1}$ gives $1 - p = \frac{\Delta - 2}{\Delta - 1}$, so
$$N_m(p_0) \le (\Delta - 1)^{m-1} \left(1 + \frac{1}{\Delta - 2}\right)^{(\Delta - 2)m + 2} \le (\Delta - 1)^{m-1} e^m \left(\frac{\Delta - 1}{\Delta - 2}\right)^2.$$
For $\Delta \ge 6$, $\frac{1}{\Delta - 1}\bigl(\frac{\Delta - 1}{\Delta - 2}\bigr)^2 = \frac{\Delta - 1}{(\Delta - 2)^2} \le \frac{5}{16} < 1$, and $(\Delta - 1)^m < \Delta^m$, yielding $N_m(p_0) \le (e \Delta)^m$. $\square$

### Lemma 2.2 (Elementary $\mathbb{Z}_2$-Homology Proof of Boundary Ridge-Connectedness)
Let $V \subset \mathbb{Z}^d$ ($d \ge 2$) be a nonempty finite connected subset of $\mathbb{Z}^d$ whose complement $\mathbb{Z}^d \setminus V$ is also connected in $\mathbb{Z}^d$. Then the set of dual $(d-1)$-plaquettes $\partial V$ dual to edges between $V$ and $\mathbb{Z}^d \setminus V$ is a connected subgraph of the dual plaquette graph $(\mathbb{Z}^d)^*$ (under ridge-adjacency).

*Proof.* Suppose for contradiction that $\partial V = F_1 \sqcup F_2$ is a partition into two nonempty subsets sharing no $(d-2)$-ridge. Every $(d-2)$-ridge is surrounded by a lattice $4$-cycle $C_4$ of four vertices in $\mathbb{Z}^d$. As one traverses $C_4$, the number of edges crossing between $V$ and $V^c$ is even ($0$, $2$, or $4$), so every ridge is incident to an even number of plaquettes in $\partial V$. Because $F_1$ and $F_2$ share no ridge, every ridge is incident to an even number of plaquettes in $F_1$ alone.

In the cubic lattice $\mathbb{Z}^d$, every closed lattice walk is a $\mathbb{Z}_2$-linear combination of elementary $4$-cycles around $(d-2)$-ridges (since $H_1(\mathbb{R}^d; \mathbb{Z}_2) = 0$, or concretely by inductively contracting any closed walk on $\mathbb{Z}^d$ coordinate by coordinate using $4$-cycles). Hence every closed walk in $\mathbb{Z}^d$ crosses $F_1$ an even number of times. Choose a base vertex $x_\infty \in \mathbb{Z}^d$ outside a bounding box containing $F_1$, and define $W_1 \subset \mathbb{Z}^d$ to be the set of vertices $x \in \mathbb{Z}^d$ such that walks from $x_\infty$ to $x$ cross $F_1$ an odd number of times. By the even-crossing property, $W_1$ is well-defined, finite (any vertex outside the bounding box connects to $x_\infty$ without crossing $F_1$), and satisfies $\partial W_1 = F_1$ (an edge $\{x, y\}$ lies in $\partial W_1$ iff $x, y$ have opposite parities, iff $\{x, y\} \in F_1$). Similarly, there exists a finite $W_2 \subset \mathbb{Z}^d$ with $\partial W_2 = F_2$.

Now $\partial(W_1 \triangle W_2) = \partial W_1 \triangle \partial W_2 = F_1 \sqcup F_2 = \partial V$. Since both $V$ and $W_1 \triangle W_2$ are finite and $\mathbb{Z}^d$ is connected, $V = W_1 \triangle W_2$. Observe that because $F_1 \cap F_2 = \emptyset$, no edge of $\mathbb{Z}^d$ belongs to both $\partial W_1$ and $\partial W_2$. Consequently:
- No edge connects $W_1 \setminus W_2$ to $W_2 \setminus W_1$ (such an edge would cross both $\partial W_1$ and $\partial W_2$). Since $V = (W_1 \setminus W_2) \sqcup (W_2 \setminus W_1)$ is connected, one of these two sets is empty; by symmetry assume $W_1 \setminus W_2 = \emptyset$, i.e., $W_1 \subset W_2$.
- Then $V = W_2 \setminus W_1$ and $\mathbb{Z}^d \setminus V = W_1 \sqcup (\mathbb{Z}^d \setminus W_2)$. Both $W_1$ (since $\partial W_1 = F_1 \neq \emptyset$) and $\mathbb{Z}^d \setminus W_2$ (since $W_2$ is finite) are nonempty, yet no edge connects $W_1$ to $\mathbb{Z}^d \setminus W_2$ (such an edge would cross both $\partial W_1$ and $\partial W_2$), contradicting the connectedness of $\mathbb{Z}^d \setminus V$. $\square$

### Lemma 2.3 (Cluster-Exploration Boundary Influence Inequality)
Let $\Lambda \subset \mathbb{Z}^d$ be finite, and let $\eta^{(1)}, \eta^{(2)} \in \{\pm 1\}^{\partial \Lambda}$ satisfy $\eta^{(1)} \equiv +1$ on $\partial \Lambda$, while $\eta^{(2)}_w = +1$ on $B_+ \subset \partial \Lambda$ and $\eta^{(2)}_w = -1$ on $B_- := \partial \Lambda \setminus B_+$. For any vertex $v \in \Lambda$, let $C_-(B_-)$ be the set of vertices in $\Lambda$ connected to $B_-$ by a path of $-1$ spins inside $\Lambda$. Then
$$0 \le \mu_{\Lambda, \beta}^+(\sigma_v = +1) - \mu_{\Lambda, \beta}^{\eta^{(2)}}(\sigma_v = +1) \le \mu_{\Lambda, \beta}^{\eta^{(2)}}\bigl(v \in C_-(B_-)\bigr). \tag{2.3}$$
Similarly, if $\Lambda_1 \subseteq \Lambda_2 \subset \mathbb{Z}^d$ are finite boxes and $v \in \Lambda_1$, then
$$0 \le \mu_{\Lambda_1, \beta}^+(\sigma_v = +1) - \mu_{\Lambda_2, \beta}^+(\sigma_v = +1) \le \mu_{\Lambda_2, \beta}^+\bigl(v \xleftrightarrow{-1} \partial \Lambda_1\bigr), \tag{2.4}$$
where $\{v \xleftrightarrow{-1} \partial \Lambda_1\}$ denotes the event that $v$ is connected to a vertex $w \in \partial \Lambda_1 \cap \Lambda_2$ by a path of $-1$ spins in $\Lambda_1 \cup (\partial \Lambda_1 \cap \Lambda_2)$.

*Proof.* The lower bounds follow from FKG monotonicity. For (2.3), perform breadth-first exploration of $C_-(B_-)$ starting from all vertices of $\Lambda$ adjacent to $B_-$. This reveals precisely the spins in $C_-(B_-)$ (all $-1$) and the exterior vertex boundary $\partial_{\mathrm{ext}} C_-(B_-) \cap \Lambda$ (all $+1$). Conditioned on the realization $C_-(B_-) = C$, the spins in the unexplored region $U(C) := \Lambda \setminus (C \cup \partial_{\mathrm{ext}} C)$ have boundary spins identically $+1$ on $\partial U(C)$, so by the domain Markov property the conditional law on $U(C)$ is $\mu_{U(C), \beta}^+$. Since $U(C) \subseteq \Lambda$, FKG monotonicity gives $\mu_{U(C), \beta}^+(\sigma_v = +1) \ge \mu_{\Lambda, \beta}^+(\sigma_v = +1)$ for $v \in U(C)$, while for $v \in \partial_{\mathrm{ext}} C \cap \Lambda$ we have $\sigma_v = +1$ deterministically ($\ge \mu_{\Lambda, \beta}^+(\sigma_v = +1)$). Averaging over all realizations $C$ with $v \notin C$ gives
$$\mu_{\Lambda, \beta}^{\eta^{(2)}}(\sigma_v = +1) \ge \bigl(1 - \mu_{\Lambda, \beta}^{\eta^{(2)}}(v \in C_-(B_-))\bigr)\,\mu_{\Lambda, \beta}^+(\sigma_v = +1),$$
which rearranges to (2.3). For (2.4), apply the same exploration inside $\Lambda_1$ starting from $\{w \in \partial \Lambda_1 \cap \Lambda_2 : \sigma_w = -1\}$: conditioned on the revealed $-1$ cluster $C \subset \Lambda_1$ not containing $v$, the conditional law on the unexplored region $U \subseteq \Lambda_1$ has all-$+$ boundary and hence dominates $\mu_{\Lambda_1, \beta}^+$. $\square$

### Lemma 2.4 (Self-Contained Lexicographic Canonical-Path Spectral Gap Bound)
Let $B = \prod_{j=1}^{d} [1, L_j] \subset \mathbb{Z}^d$ be any finite rectangular box of volume $V = \prod_{j=1}^{d} L_j$, ordered lexicographically as $w_1 < w_2 < \dots < w_V$ by $(x_1, x_2, \dots, x_d)$. Define the lexicographic cut width
$$W_{\mathrm{cut}}(B) := \max_{1 \le i \le V} \bigl|E\bigl(\{w_1, \dots, w_{i-1}\},\, \{w_{i+1}, \dots, w_V\}\bigr)\bigr|.$$
Then for **any** boundary condition $\eta \in \{\pm 1\}^{\partial B}$ and **any** $\beta > 0$:
1. The spectral gap $\mathrm{gap}(B^\eta, \beta)$ of continuous-time heat-bath Glauber dynamics on $B$ satisfies
   $$\frac{1}{\mathrm{gap}(B^\eta, \beta)} \le 2 V^2 \exp\!\Bigl(4\beta \bigl(W_{\mathrm{cut}}(B) + 2d\bigr) + 4d\beta\Bigr) = 2 V^2 \exp\!\bigl(4\beta W_{\mathrm{cut}}(B) + 12 d \beta\bigr). \tag{2.5}$$
2. Consequently, for every initial configuration $\sigma_0 \in \Omega_B$ and every $t \ge 0$,
   $$\bigl\|P_{B, t}^\eta(\sigma_0, \cdot) - \mu_{B, \beta}^\eta\bigr\|_{\mathrm{TV}} \le \frac{1}{2} \exp\!\left(\frac{V}{2}(\log 2 + 4d\beta) - t \cdot \mathrm{gap}(B^\eta, \beta)\right). \tag{2.6}$$
3. In particular, if $B \subseteq [1, M]^{d-k} \times [1, H]^k$ with $1 \le k \le d-1$, $M \ge 3$, and $H \ge 1$, then
   $$W_{\mathrm{cut}}(B) \le 2 M^{d-k-1} H^k. \tag{2.7}$$

*Proof.* (1) Write $\mu := \mu_{B, \beta}^\eta$ and let $q(\omega, \omega^{(u)}) = \frac{1}{1 + \exp(2\beta \omega_u S_u(\omega))}$ be the single-site flip rate from $\omega$ to $\omega^{(u)}$ (the configuration obtained by flipping $\omega_u$). Since $|S_u(\omega)| \le 2d$, we have $q(\omega, \omega^{(u)}) \ge \frac{1}{2} e^{-4d\beta}$. For each ordered pair $(\sigma, \tau) \in \Omega_B^2$, let $\gamma_{\sigma \to \tau}$ be the directed path flipping the sites where $\sigma_u \neq \tau_u$ one by one in lexicographic order; clearly $|\gamma_{\sigma \to \tau}| \le V$.

For any function $f : \Omega_B \to \mathbb{R}$, writing $f(\tau) - f(\sigma) = \sum_{e \in \gamma_{\sigma \to \tau}} (f(e_+) - f(e_-))$ and applying Cauchy–Schwarz gives
$$\mathrm{Var}_\mu(f) = \frac{1}{2}\sum_{\sigma, \tau} \mu(\sigma)\mu(\tau)\bigl(f(\tau)-f(\sigma)\bigr)^2 \le \frac{1}{2}\sum_{e=(\omega, \omega^{(u)})} \mu(\omega) q(\omega, \omega^{(u)})\bigl(f(\omega^{(u)}) - f(\omega)\bigr)^2 \cdot \rho(e),$$
where the congestion at edge $e = (\omega, \omega^{(u)})$ (flipping the $i$-th site $u = w_i$) is
$$\rho(e) := \frac{1}{\mu(\omega) q(\omega, \omega^{(u)})} \sum_{\substack{\sigma, \tau :\, e \in \gamma_{\sigma \to \tau}}} \mu(\sigma)\mu(\tau) |\gamma_{\sigma \to \tau}|.$$
Set $P_i := \{w_1, \dots, w_{i-1}\}$ and $S_i := \{w_{i+1}, \dots, w_V\}$. Whenever $e \in \gamma_{\sigma \to \tau}$, we have $\omega = (\tau_{P_i}, \sigma_u, \sigma_{S_i})$ and $\tau_u = -\sigma_u = -\omega_u$. Define the complementary configuration $\bar{\omega} := (\sigma_{P_i}, \omega_u, \tau_{S_i})$. The map $(\sigma, \tau) \mapsto \bar{\omega}$ is injective at fixed $e$ (recovering $\sigma = (\bar{\omega}_{P_i}, \omega_u, \omega_{S_i})$ and $\tau = (\omega_{P_i}, -\omega_u, \bar{\omega}_{S_i})$).

Decompose $H_B^\eta(\xi) = H_{\mathrm{in}}(P_i; \xi) + H_{\mathrm{in}}(S_i; \xi) + H_{\mathrm{cross}}(\xi) + H_{\mathrm{site}}(u; \xi)$, where $H_{\mathrm{in}}(P_i)$ counts edges inside $P_i$ and between $P_i$ and $\partial B$, $H_{\mathrm{in}}(S_i)$ counts edges inside $S_i$ and between $S_i$ and $\partial B$, $H_{\mathrm{cross}}$ counts edges in $E(P_i, S_i)$, and $H_{\mathrm{site}}(u)$ counts the $\le 2d$ edges incident to $u$. Because $\{\sigma|_{P_i}, \tau|_{P_i}\} = \{\bar{\omega}|_{P_i}, \omega|_{P_i}\}$ and $\{\sigma|_{S_i}, \tau|_{S_i}\} = \{\omega|_{S_i}, \bar{\omega}|_{S_i}\}$, the $H_{\mathrm{in}}(P_i)$ and $H_{\mathrm{in}}(S_i)$ terms cancel identically in $H(\sigma) + H(\tau) - H(\omega) - H(\bar{\omega})$. Each of the $\le W_{\mathrm{cut}}(B) + 2d$ remaining edges contributes at most $+2$ to $H(\sigma) + H(\tau)$ and at least $-2$ to $H(\omega) + H(\bar{\omega})$, so
$$\frac{\mu(\sigma)\mu(\tau)}{\mu(\omega)\mu(\bar{\omega})} = \exp\!\Bigl(\beta\bigl[H(\sigma) + H(\tau) - H(\omega) - H(\bar{\omega})\bigr]\Bigr) \le \exp\!\Bigl(4\beta\bigl(W_{\mathrm{cut}}(B) + 2d\bigr)\Bigr).$$
Summing over $(\sigma, \tau)$ with $e \in \gamma_{\sigma \to \tau}$ using $\sum_{\bar{\omega}} \mu(\bar{\omega}) \le 1$, $|\gamma_{\sigma \to \tau}| \le V$, and $q(\omega, \omega^{(u)}) \ge \frac{1}{2} e^{-4d\beta}$ yields $\rho(e) \le 2 V \exp\bigl(4\beta(W_{\mathrm{cut}}(B) + 2d) + 4d\beta\bigr)$. Since the Dirichlet form $\mathcal{E}(f, f) = \frac{1}{2}\sum_{\omega, \omega'} \mu(\omega) q(\omega, \omega')(f(\omega') - f(\omega))^2$ carries the same $\frac{1}{2}$ prefactor as $\mathrm{Var}_\mu(f)$, we obtain $\mathrm{gap}(B^\eta, \beta)^{-1} \le \max_e \rho(e) \le 2 V \exp(4\beta W_{\mathrm{cut}}(B) + 12d\beta) \le 2 V^2 \exp(4\beta W_{\mathrm{cut}}(B) + 12d\beta)$.

(2) By standard $L^2$-to-TV decay for reversible continuous-time Markov chains, $\|P_{B,t}^\eta(\sigma_0, \cdot) - \mu\|_{\mathrm{TV}} \le \frac{1}{2} \mu(\sigma_0)^{-1/2} e^{-t \cdot \mathrm{gap}}$. Since at most $2d V$ edges touch $B$, $H_B^\eta(\sigma) - H_B^\eta(\tau) \le 4d V$ for all $\sigma, \tau$, whence $\mu(\sigma_0) \ge 2^{-V} e^{-4d\beta V}$, giving (2.6).

(3) Embed $B$ into $[1, M]^{d-k} \times [1, H]^k$ (dropping vertices can only decrease cut width). For any split point $w_i = (a_1, \dots, a_d)$, an edge in direction $e_r$ ($1 \le r \le d$) crossing from $P_i$ to $S_i$ must agree with $(a_1, \dots, a_{r-1})$ on the first $r-1$ coordinates and step across $a_r$, leaving at most $\prod_{j=r+1}^{d} L_j$ choices (and $0$ choices if $L_r = 1$). Hence
$$W_{\mathrm{cut}}(B) \le \sum_{r=1}^{d-k} M^{d-k-r} H^k + \mathbf{1}_{\{H \ge 2\}} \sum_{s=1}^{k} H^{k-s}.$$
If $d - k = 1$, the first sum is $H^k$ and the second is $\le \mathbf{1}_{\{H \ge 2\}} \frac{H^k - 1}{H - 1} \le H^k$, giving $\le 2 H^k = 2 M^0 H^k$. If $d - k \ge 2$ and $M \ge 3$, the first sum is $\le \frac{M}{M-1} M^{d-k-1} H^k \le \frac{3}{2} M^{d-k-1} H^k$ and the second is $\le H^k \le \frac{1}{3} M^{d-k-1} H^k$, giving $\le \frac{11}{6} M^{d-k-1} H^k \le 2 M^{d-k-1} H^k$. $\square$

### Lemma 2.5 (Peres–Winkler Censoring and Monotone Worst-Start Reduction)
Let $\Lambda \subset \mathbb{Z}^d$ be finite with all-$+$ boundary condition and invariant measure $\mu := \mu_{\Lambda, \beta}^+$.
1. *(Peres–Winkler 2013, Theorem 1.1)* If $(X_t^{\mathrm{cens}})_{t \ge 0}$ is obtained from continuous-time Glauber dynamics by censoring (ignoring) an arbitrary deterministic subset of update times, then starting from $\mathbf{+1}$ (resp. $\mathbf{-1}$), the uncensored law $\mu_t^+$ (resp. $\mu_t^-$) satisfies
   $$\mu \preceq \mu_t^+ \preceq \mu_t^{\mathrm{cens}, +}, \qquad \mu_t^{\mathrm{cens}, -} \preceq \mu_t^- \preceq \mu,$$
   and moreover $\|\mu_t^+ - \mu\|_{\mathrm{TV}} \le \|\mu_t^{\mathrm{cens}, +} - \mu\|_{\mathrm{TV}}$ and $\|\mu_t^- - \mu\|_{\mathrm{TV}} \le \|\mu_t^{\mathrm{cens}, -} - \mu\|_{\mathrm{TV}}$.
2. For any initial configuration $\sigma_0 \in \Omega_\Lambda$ and any $t \ge 0$,
   $$\bigl\|P_{\Lambda, t}^+(\sigma_0, \cdot) - \mu\bigr\|_{\mathrm{TV}} \le \sum_{v \in \Lambda} \bigl(\mu_t^+(\sigma_v = +1) - \mu_t^-(\sigma_v = +1)\bigr) \le |\Lambda|\Bigl(\|\mu_t^+ - \mu\|_{\mathrm{TV}} + \|\mu_t^- - \mu\|_{\mathrm{TV}}\Bigr). \tag{2.8}$$

*Proof.* (1) is the Peres–Winkler censoring theorem (the TV inequality follows immediately from the stochastic dominance because the Radon–Nikodym derivative $d\mu_t^-/d\mu$ is decreasing, so its Scheffé set $A_* = \{d\mu_t^-/d\mu > 1\}$ is a decreasing event and $\mu_t^-(A_*) - \mu(A_*) \le \mu_t^{\mathrm{cens},-}(A_*) - \mu(A_*) \le \|\mu_t^{\mathrm{cens},-} - \mu\|_{\mathrm{TV}}$; symmetrically for $\mathbf{+1}$). (2) Under the monotone grand coupling $(X_t^-, X_t^{\sigma_0}, X_t^+, X_t^\mu)$ with $X_0^\mu \sim \mu$, we have $X_t^- \le X_t^{\sigma_0} \le X_t^+$ and $X_t^- \le X_t^\mu \le X_t^+$ at all times, so $\{X_t^{\sigma_0} \neq X_t^\mu\} \subseteq \{X_t^- \neq X_t^+\} = \bigcup_{v \in \Lambda} \{X_t^+(v) = +1,\, X_t^-(v) = -1\}$, whose probability is at most $\sum_{v \in \Lambda} (\mu_t^+(\sigma_v = +1) - \mu_t^-(\sigma_v = +1))$. $\square$

---

## 3. Theorem 1: Zero-Temperature Coupling Regime in All Dimensions $d \ge 3$

**Theorem 1 (All-$d \ge 3$ Zero-Temperature Coupling Regime & Exact Reduction of `PC-2565`).**
Fix $d \ge 3$ and set $\beta_0^{(1)}(d) := \frac{1}{2}\log\bigl(12 e (d-1)\bigr)$. By Caputo–Martinelli–Simenhaus–Toninelli (2011, `arXiv:1007.3599`, $d = 3$) and Lacoin (2013, `arXiv:1102.3466`, $d \ge 4$), there exist constants $C_1(d) > 0$ and $c > 0$ (with $c = 10$ for $d \ge 4$) such that on $\Lambda_L = [1, L]^d$ with all-$+$ boundary, the zero-temperature Glauber dynamics started from $\mathbf{-1}$ satisfies $\mathbb{P}(X_{T_0(L)}^{\mathbf{-1}, \infty} \neq \mathbf{+1}) \le \frac{1}{16}$ at time $T_0(L) := C_1(d) L^2 (\log(L+2))^c$.

Then for **every** $\beta > \beta_0^{(1)}(d)$, **every** integer $L \ge 1$ satisfying
$$L^{d+2} (\log(L+2))^c \le \frac{1 + e^{4\beta}}{16 C_1(d)} \qquad \text{and} \qquad 4d L^d \bigl(6 e (d-1) e^{-2\beta}\bigr)^{2d} \le \frac{1}{16}, \tag{3.1}$$
and **every** finite sub-box $\Lambda \subseteq [1, L]^d$, the finite-temperature Glauber dynamics on $\Lambda$ with all-$+$ boundary satisfies
$$t_{\mathrm{mix}}(\Lambda^+, \beta) \le T_0(L) = C_1(d) L^2 (\log(L+2))^c. \tag{3.2}$$
In particular, there exist $c'_d > 0$ and $\beta_1(d) \ge \beta_0^{(1)}(d)$ such that (3.1)–(3.2) hold for all $\beta > \beta_1(d)$ and all $1 \le L \le c'_d \, e^{\frac{4\beta}{d+2}} \beta^{-\frac{c}{d+2}}$.

*Proof.* Fix $\Lambda \subseteq [1, L]^d$ and an arbitrary initial state $\sigma_0 \in \Omega_\Lambda$. Couple the finite-$\beta$ chain $(X_t^{\sigma_0, \beta})_{t \ge 0}$ on $\Lambda^+$ and the zero-temperature chain $(X_t^{\sigma_0, \infty})_{t \ge 0}$ on $\Lambda^+$ using the grand coupling (shared rate-$1$ Poisson clocks and $\mathrm{Unif}[0,1]$ update variables $\mathcal{U}_{v,t}$).

1. **Zero-temperature absorption on $\Lambda \subseteq [1, L]^d$:** Couple $(X_t^{\sigma_0, \infty})$ on $\Lambda^+$ with the zero-temperature chain $(Y_t^{\mathbf{-1}, \infty})$ on $\Lambda_L^+$ started from $\mathbf{-1}$ using the same clocks and coins on $\Lambda$. At $t = 0$, $X_0^{\sigma_0, \infty} \ge \mathbf{-1} = Y_0^{\mathbf{-1}, \infty}$ on $\Lambda$, while outside $\Lambda$ the boundary of $\Lambda^+$ is fixed at $+1 \ge Y_t^{\mathbf{-1}, \infty}$. By monotonicity of the grand coupling (which holds at $\beta = \infty$ since (1.2) is non-decreasing in $S_v$), $X_t^{\sigma_0, \infty}(v) \ge Y_t^{\mathbf{-1}, \infty}(v)$ for all $v \in \Lambda$ and $t \ge 0$. Hence
   $$\mathbb{P}\bigl(X_{T_0(L)}^{\sigma_0, \infty} \neq \mathbf{+1}\bigr) \le \mathbb{P}\bigl(Y_{T_0(L)}^{\mathbf{-1}, \infty} \neq \mathbf{+1}\bigr) \le \frac{1}{16}.$$

2. **Exact coupling discrepancy bound via hazard rate:** At any clock ring at site $v \in \Lambda$ with neighbor sum $S_v \in 2\mathbb{Z}$, compare the update rules (1.1) and (1.2):
   - If $S_v = 0$, both output $+1$ with probability $\frac{1}{2}$, so the disagreement probability is $0$.
   - If $|S_v| \ge 2$, the disagreement probability is $\frac{1}{1 + e^{2\beta |S_v|}} \le \frac{1}{1 + e^{4\beta}} =: p_\beta$.

   Let $\tau_{\mathrm{dis}} := \inf\{t \ge 0 : X_t^{\sigma_0, \beta} \neq X_t^{\sigma_0, \infty}\}$. On $\{\tau_{\mathrm{dis}} > t^-\}$, the two processes have identical neighbor sums at every $v \in \Lambda$, so the instantaneous rate of generating a first disagreement is at most $|\Lambda| p_\beta$. Therefore the counting process $M_t := \mathbf{1}_{\{\tau_{\mathrm{dis}} \le t\}}$ has predictable compensator at most $\int_0^{t \wedge \tau_{\mathrm{dis}}} |\Lambda| p_\beta\, ds \le |\Lambda| p_\beta t$, giving
   $$\mathbb{P}\bigl(\tau_{\mathrm{dis}} \le T_0(L)\bigr) \le \frac{|\Lambda| T_0(L)}{1 + e^{4\beta}} \le \frac{L^d \cdot C_1(d) L^2 (\log(L+2))^c}{1 + e^{4\beta}} \le \frac{1}{16},$$
   by the first condition in (3.1).

3. **Self-contained Peierls bound on $\mu_{\Lambda, \beta}^+(\sigma \neq \mathbf{+1})$:** If $\sigma \in \Omega_\Lambda \setminus \{\mathbf{+1}\}$, pick a connected component $C$ of $\{u \in \Lambda : \sigma_u = -1\}$ and let $\tilde{C} := \mathbb{Z}^d \setminus U_\infty$ be its topological filling, where $U_\infty$ is the unique infinite component of $\mathbb{Z}^d \setminus C$. Because $\Lambda$ is a box, $\mathbb{Z}^d \setminus \Lambda \subset U_\infty$, so $\tilde{C} \subseteq \Lambda$. Every boundary edge $\{u, w\} \in \partial \tilde{C}$ ($u \in \tilde{C}, w \in U_\infty$) has $u \in C$ (else $u \in U_\infty$) and $\sigma_w = +1$ (either $w \in \Lambda \setminus C$ by maximality of $C$, or $w \in \partial \Lambda$ by the $+$-boundary condition). Thus every plaquette in $\partial \tilde{C}$ is disagreed in $\sigma$.
   - Since $\tilde{C}$ is nonempty and finite, $|\partial \tilde{C}| \ge 2d$ (each coordinate direction contributes at least $2$ boundary plaquettes).
   - By Lemma 2.2, $\partial \tilde{C}$ is connected in $(\mathbb{Z}^d)^*$.
   - Flipping $\sigma_u \mapsto -\sigma_u$ for all $u \in \tilde{C}$ is an involution on $\Omega_\Lambda$ that preserves all internal edges of $\tilde{C}$ and turns all $|\partial \tilde{C}|$ disagreed boundary edges into agreed edges, increasing $H_\Lambda^+$ by $2|\partial \tilde{C}|$. Hence $\mu_{\Lambda, \beta}^+(\tilde{C}(\sigma) = V) \le e^{-2\beta |\partial V|}$.
   - There are at most $2d |\Lambda|$ edges touching $\Lambda$ (choices for a root plaquette $p_0 \in \partial \tilde{C}$). By Lemma 2.1 (with $\Delta_{\mathrm{pl}}(d) = 6(d-1) \ge 12$ for $d \ge 3$),
     $$\mu_{\Lambda, \beta}^+(\sigma \neq \mathbf{+1}) \le 2d |\Lambda| \sum_{m = 2d}^{\infty} \bigl(6 e (d-1) e^{-2\beta}\bigr)^m \le 4d L^d \bigl(6 e (d-1) e^{-2\beta}\bigr)^{2d} \le \frac{1}{16},$$
     where we used $6 e (d-1) e^{-2\beta} \le \frac{1}{2}$ (from $\beta > \beta_0^{(1)}(d)$) and the second condition in (3.1).

4. **Conclusion:** By the triangle inequality,
   $$\bigl\|P_{\Lambda, T_0(L)}^+(\sigma_0, \cdot) - \mu_{\Lambda, \beta}^+\bigr\|_{\mathrm{TV}} \le \mathbb{P}\bigl(X_{T_0(L)}^{\sigma_0, \infty} \neq \mathbf{+1}\bigr) + \mathbb{P}\bigl(\tau_{\mathrm{dis}} \le T_0(L)\bigr) + \mu_{\Lambda, \beta}^+(\sigma \neq \mathbf{+1}) \le \frac{3}{16} < \frac{1}{4}. \quad \square$$

**Corollary 3.1 (Reduction of `PC-2565`).** For every $d \ge 3$, `PC-2565` holds for all $L \ge 1$ and $\beta > \beta_0(d)$ if and only if there exist $\beta_0(d), C(d)$ such that $t_{\mathrm{mix}}([1, L]^d, +, \beta) \le C \exp[(\log L)^C]$ holds in the bounded-$\beta$ regime
$$\beta_0(d) < \beta \le \frac{d+2}{4}\log L + \frac{c}{4}\log\log(L+2) + C_2(d). \tag{3.3}$$

---

## 4. Theorem 2: Self-Contained Temperature-Uniform Quasi-Polynomial Mixing from the All-Plus Initialization on $[1, L]^d$

**Theorem 2 (All-$d \ge 3$ All-Plus Start Mixing on Full Cubes).**
Fix $d \ge 3$ and set $\beta_0^{(2)}(d) := \log\bigl(12 e (d-1)\bigr) = 2\beta_0^{(1)}(d)$. There exists an explicit constant $C_+(d) > 0$ such that for **all** $L \ge 1$ and **all** $\beta > \beta_0^{(2)}(d)$, the Glauber dynamics on $\Lambda_L = [1, L]^d$ with all-$+$ boundary started from $\mathbf{+1}$ satisfies
$$t_{\mathrm{mix}}^{(\mathbf{+1})}\bigl([1, L]^d,\, +,\, \beta\bigr) \le C_+(d) \exp\!\Bigl(C_+(d)\, (\log(L+2))^{d-1}\Bigr). \tag{4.1}$$
Moreover, whenever $4d L^d (6e(d-1)e^{-2\beta})^{2d} \le \frac{1}{4}$ (i.e., $L \le c_d e^{4\beta}$), $t_{\mathrm{mix}}^{(\mathbf{+1})}([1, L]^d, +, \beta) = 0$; in the complementary regime $L > c_d e^{4\beta}$, $t_{\mathrm{mix}}^{(\mathbf{+1})}([1, L]^d, +, \beta) \le C_+(d) \exp\bigl(C_+(d)\, \frac{(\log(L+2))^{d-1}}{\beta^{d-2}}\bigr)$.

*Proof.*
**Case 1:** $4d L^d (6e(d-1)e^{-2\beta})^{2d} \le \frac{1}{4}$. By the Peierls bound proved in Step 3 of Theorem 1, at $t = 0$ we already have $\|\delta_{\mathbf{+1}} - \mu_{\Lambda_L, \beta}^+\|_{\mathrm{TV}} = \mu_{\Lambda_L, \beta}^+(\sigma \neq \mathbf{+1}) \le \frac{1}{4}$, so $t_{\mathrm{mix}}^{(\mathbf{+1})} = 0$.

**Case 2:** $4d L^d (6e(d-1)e^{-2\beta})^{2d} > \frac{1}{4}$. Taking logarithms and using $\beta > \beta_0^{(2)}(d) = \log(12 e (d-1))$ (so $6 e (d-1) e^{-2\beta} \le e^{-\beta}$), we obtain $4d L^d e^{-2d\beta} > \frac{1}{4}$, hence
$$\beta < \frac{1}{2}\log L + \frac{1}{2d}\log(16 d). \tag{4.2}$$

Fix an integer radius $r \ge 1$ to be chosen below. For each $v \in \Lambda_L$, define the sub-cube $K_r(v) := \Lambda_L \cap (v + [-r, r]^d)$. By monotonicity ($\mu_{\Lambda_L}^+ \preceq \mu_t^+$) and Peres–Winkler censoring (Lemma 2.5(1)) applied to the censored chain $\tilde{\mu}_t^{+, K_r(v)}$ that freezes $\Lambda_L \setminus K_r(v)$ at $\mathbf{+1}$,
$$\mu_t^+(\sigma_v = +1) - \mu_{\Lambda_L}^+(\sigma_v = +1) \le \bigl(\mu_{K_r(v)}^+(\sigma_v = +1) - \mu_{\Lambda_L}^+(\sigma_v = +1)\bigr) + \bigl\|\tilde{\mu}_t^{+, K_r(v)} - \mu_{K_r(v)}^+\bigr\|_{\mathrm{TV}}.$$
By Lemma 2.3 (eq. (2.4)), the equilibrium term is bounded by $\mu_{\Lambda_L}^+(v \xleftrightarrow{-1} \partial K_r(v))$. On the event $\{v \xleftrightarrow{-1} \partial K_r(v)\}$, the filled $-1$ cluster $\tilde{C}$ of $v$ in $\Lambda_L$ has $\ell_\infty$-diameter at least $r$, so along at least one coordinate axis $j \in \{1, \dots, d\}$ its coordinate projection covers at least $r + 1$ consecutive integers. Each of these $r + 1$ slices is a nonempty finite subset of $\mathbb{Z}^{d-1}$, which contributes at least $2(d-1)$ boundary plaquettes to $\partial \tilde{C}$ perpendicular to the remaining $d-1$ axes. Hence $|\partial \tilde{C}| \ge 2(d-1)(r+1)$. Moreover, the $+e_1$ ray from $v$ hits $\partial \tilde{C}$ at one of at most $L$ plaquettes. By Lemmas 2.1–2.2 and the Peierls involution on $\tilde{C}$, since $6 e (d-1) e^{-2\beta} \le e^{-\beta} \le \frac{1}{2}$ for $\beta > \beta_0^{(2)}(d)$:
$$\mu_{\Lambda_L}^+\bigl(v \xleftrightarrow{-1} \partial K_r(v)\bigr) \le L \sum_{m \ge 2(d-1)(r+1)} e^{-\beta m} \le 2 L \exp\!\bigl(-2(d-1)\beta (r+1)\bigr).$$

Choose $r := \max\!\left\{1,\; \left\lceil \frac{(d+1)\log(L+2) + \log(16)}{2(d-1)\beta} \right\rceil\right\}$. Then summing over all $L^d$ sites $v \in \Lambda_L$,
$$\sum_{v \in \Lambda_L} \bigl(\mu_{K_r(v)}^+(\sigma_v = +1) - \mu_{\Lambda_L}^+(\sigma_v = +1)\bigr) \le 2 L^{d+1} \cdot \frac{1}{16 L^{d+1}} = \frac{1}{8}.$$
For the dynamical term on $K_r(v)$ (side length $M = 2r+1 \ge 3$, volume $V \le (2r+1)^d$, cut width $W_{\mathrm{cut}}(K_r(v)) \le 2 (2r+1)^{d-1}$ by Lemma 2.4(3) with $k=1, H=M$ or directly $W_{\mathrm{cut}}([1,M]^d) \le \sum_{j=1}^d M^{d-j} \le 2 M^{d-1}$), Lemma 2.4(1)–(2) gives $\|\tilde{\mu}_t^{+, K_r(v)} - \mu_{K_r(v)}^+\|_{\mathrm{TV}} \le \frac{1}{8 L^d}$ at time
$$t = 2 V^2 \exp\!\bigl(8 \beta (2r+1)^{d-1} + 12 d \beta\bigr) \left(\frac{V}{2}(\log 2 + 4d\beta) + \log(4 L^d)\right).$$
Summing over $v \in \Lambda_L$ yields $\|\mu_t^+ - \mu_{\Lambda_L}^+\|_{\mathrm{TV}} \le \frac{1}{8} + \frac{1}{8} = \frac{1}{4}$. Finally, by our choice of $r$ and (4.2):
- If $r = 1$, then $8\beta \cdot 3^{d-1} + 12 d \beta \le C_d \log(L+2) \le C_d (\log(L+2))^{d-1}$ (using (4.2)).
- If $r \ge 2$, then $2r + 1 \le \frac{C'_d}{\beta} \log(L+2)$, so $8\beta (2r+1)^{d-1} \le C''_d \frac{(\log(L+2))^{d-1}}{\beta^{d-2}} \le C''_d (\log(L+2))^{d-1}$ (since $d \ge 3$ and $\beta > \beta_0^{(2)}(d) > 1$).

This establishes (4.1). $\square$

---

## 5. Theorem 3: Self-Contained Uniform Strong Spatial Mixing on $d$-Dimensional Slabs

Fix $d \ge 3$, an integer $k \in \{1, \dots, d-1\}$, and slab dimensions $L \ge 1, H \ge 1$. Consider the $d$-dimensional slab
$$\Lambda_{L, H}^{(d, k)} := [1, L]^{d-k} \times [1, H]^k \subset \mathbb{Z}^d$$
with all-$+$ boundary conditions on $\partial \Lambda_{L, H}^{(d, k)}$. Write each vertex as $v = (v', z)$ with lateral coordinate $v' \in [1, L]^{d-k}$ and transverse coordinate $z \in [1, H]^k$. For any $v \in \Lambda_{L, H}^{(d,k)}$ and integer $R \ge 1$, define the lateral sub-box
$$B_R(v) := \bigl((v' + [-R, R]^{d-k}) \cap [1, L]^{d-k}\bigr) \times [1, H]^k \subseteq \Lambda_{L, H}^{(d,k)}.$$
Let $\eta(v) \in \{\pm 1\}^{\partial B_R(v)}$ denote the worst-case mixed boundary condition on $B_R(v)$ that is $+1$ on $\partial B_R(v) \cap \partial \Lambda_{L, H}^{(d,k)}$ (which includes all $2k$ transverse faces) and $-1$ on the interior lateral boundary $\partial_{\mathrm{lat}}^{\mathrm{int}} B_R(v) := \partial B_R(v) \cap \Lambda_{L, H}^{(d,k)}$.

**Theorem 3 (Uniform Strong Spatial Mixing on $d$-Dimensional Slabs).**
Set $\beta_0^*(d) := \frac{5}{6}\log\bigl(6 e (d-1)\bigr)$ and $\beta_0^{(3)}(d) := 2\beta_0^*(d) = \frac{5}{3}\log\bigl(6 e (d-1)\bigr)$ (both explicit and independent of $H$, $L$, and $k$). Define the crossover radius
$$R_0(d, k, H) := \min\left\{R \ge 2 : \lfloor R/2 \rfloor \ge (d-k)\!\left(\frac{2(d-k) H^k}{k} + 1\right) \log(2R+1)\right\}. \tag{5.1}$$
Then $R_0(d, k, H) = \Theta_{d,k}\!\bigl(H^k \log(H+2)\bigr)$, and for **all** $H \ge 1$, **all** $L \ge 1$, **all** $\beta > \beta_0^{(3)}(d)$, **all** $R \ge R_0(d, k, H)$, and every $v \in \Lambda_{L, H}^{(d,k)}$,
$$0 \le \mu_{B_R(v), \beta}^{+}(\sigma_v = +1) - \mu_{B_R(v), \beta}^{\eta(v)}(\sigma_v = +1) \le R H \exp\!\left(-\frac{3}{5} k \beta R\right). \tag{5.2}$$

*Proof.* If $\partial_{\mathrm{lat}}^{\mathrm{int}} B_R(v) = \emptyset$, then $\eta(v) \equiv +1$ and (5.2) is identically $0$. Assume $\partial_{\mathrm{lat}}^{\mathrm{int}} B_R(v) \neq \emptyset$. By Lemma 2.3 (eq. (2.3)), the left-hand side of (5.2) is bounded above by $\mu_{B_R(v), \beta}^{\eta(v)}(\mathcal{E}_R)$, where $\mathcal{E}_R := \{v \in C_-(\partial_{\mathrm{lat}}^{\mathrm{int}} B_R(v))\}$ is the event that $v$ is connected inside $B_R(v)$ by a path of $-1$ spins to a vertex adjacent to $\partial_{\mathrm{lat}}^{\mathrm{int}} B_R(v)$ (hence at lateral $\ell_\infty$-distance $R$ from $v'$).

**Step 1 (Discrete coarea cut radius).** Suppose $\sigma \in \mathcal{E}_R$. For each $r \in \{1, \dots, R\}$, let $C_r$ be the connected component of $v$ in $\{u \in B_r(v) : \sigma_u = -1\}$, let $A_r := \pi_{d-k}(C_r) \subseteq (v' + [-r, r]^{d-k}) \cap [1, L]^{d-k}$ be its lateral projection, and let $a_r := |A_r|$. Clearly $A_1 \subseteq A_2 \subseteq \dots \subseteq A_R$, and because the $-1$ path from $v$ to lateral distance $R$ meets every $\ell_\infty$-shell $\|u' - v'\|_\infty = s$ ($0 \le s \le r$) inside $B_r(v)$, we have $a_r \ge r + 1$. Also $a_R \le (2R+1)^{d-k}$.

We claim there exists $r \in [\lceil R/2 \rceil, R - 1]$ such that
$$(d-k) H^k (a_{r+1} - a_r) \le \frac{k}{2} a_r. \tag{5.3}$$
Indeed, suppose (5.3) fails for every $r \in [r_0, R-1]$, where $r_0 := \lceil R/2 \rceil$. Setting $\alpha := \frac{k}{2(d-k) H^k}$, we have $a_{r+1} > (1 + \alpha) a_r$ for all $R - r_0 = \lfloor R/2 \rfloor$ steps, hence
$$(2R+1)^{d-k} \ge a_R > (1 + \alpha)^{\lfloor R/2 \rfloor} a_{r_0} \ge (1 + \alpha)^{\lfloor R/2 \rfloor} (r_0 + 1).$$
Taking logarithms and using $\log(1+\alpha) \ge \frac{\alpha}{1+\alpha} = \frac{1}{\frac{2(d-k)H^k}{k} + 1}$ gives
$$\lfloor R/2 \rfloor \cdot \left(\frac{2(d-k)H^k}{k} + 1\right)^{-1} < (d-k)\log(2R+1) - \log(r_0 + 1) < (d-k)\log(2R+1),$$
contradicting $R \ge R_0(d, k, H)$ in (5.1). Thus a good radius $r \in [\lceil R/2 \rceil, R - 1]$ satisfying (5.3) exists.

**Step 2 (Topological filling and geometric energy balance).** For the good radius $r$, let $U_\infty$ be the unique infinite connected component of $\mathbb{Z}^d \setminus C_r$, and define the filling $\tilde{C}_r := \mathbb{Z}^d \setminus U_\infty$. Since $B_r(v)$ is a convex box, $\mathbb{Z}^d \setminus B_r(v) \subset U_\infty$, so $\tilde{C}_r \subseteq B_r(v)$. Moreover, every boundary edge $\{u, w\} \in \partial \tilde{C}_r$ (with $u \in \tilde{C}_r, w \in U_\infty$) satisfies $u \in C_r$ (otherwise $u \in \mathbb{Z}^d \setminus C_r$ is adjacent to $w \in U_\infty$, contradicting $u \notin U_\infty$), hence $\sigma_u = -1$. Partition $\partial \tilde{C}_r = \Gamma_+ \sqcup S_-$, where
$$S_- := \bigl\{\{u, w\} \in \partial \tilde{C}_r : w \in B_{r+1}(v) \setminus B_r(v) \text{ and } \sigma_w = -1\bigr\}, \qquad \Gamma_+ := \partial \tilde{C}_r \setminus S_-.$$
Check the spin $\sigma_w$ on every $\{u, w\} \in \Gamma_+$:
- If $w \in B_r(v)$, then $w \in U_\infty \cap B_r(v) \subseteq B_r(v) \setminus C_r$ is adjacent to $u \in C_r$, so by maximality of $C_r$, $\sigma_w = +1$.
- If $w \notin \Lambda_{L, H}^{(d,k)}$, then $w \in \partial \Lambda_{L, H}^{(d,k)}$, so $\sigma_w = +1$.
- If $w \in B_{r+1}(v) \setminus B_r(v)$ and $\{u, w\} \notin S_-$, then $\sigma_w = +1$ by definition of $S_-$.

Hence **every** edge in $\Gamma_+$ is disagreed in $\sigma$ ($\sigma_u = -1, \sigma_w = +1$), while every edge in $S_-$ is agreed ($\sigma_u = -1, \sigma_w = -1$). Now bound $|\Gamma_+|$ from below and $|S_-|$ from above:
- **Lower bound on $|\Gamma_+|$:** For each lateral point $x' \in A_r$, pick one vertex $u(x') \in C_r \cap (\{x'\} \times [1, H]^k) \subseteq \tilde{C}_r$. From $u(x')$, shoot the $2k$ axis-aligned rays in the transverse directions $\pm e_j$ ($j = d-k+1, \dots, d$). Each ray stays strictly inside the transverse fiber $\{x'\} \times [0, H+1]^k$ and hits the exterior $+$-boundary at coordinate $0$ or $H+1$ (which lies in $U_\infty$). The last edge of each ray crossing from $\tilde{C}_r$ into $U_\infty$ is a transverse edge (never entering $B_{r+1}(v) \setminus B_r(v)$), hence lies in $\Gamma_+$. Distinct directions $\pm e_j$ yield distinct edges (different axis or opposite side of $u(x')$), and distinct $x' \in A_r$ have disjoint fibers. Therefore
  $$|\Gamma_+| \ge 2 k a_r. \tag{5.4}$$
- **Upper bound on $|S_-|$:** Every $\{u, w\} \in S_-$ has $u \in C_r$ and $w \in B_{r+1}(v) \setminus B_r(v)$ with $\sigma_w = -1$, so $w \in C_{r+1} \setminus C_r$. Since $u \in B_r(v)$ and $w \in B_{r+1}(v) \setminus B_r(v)$, the edge $\{u, w\}$ is lateral, so $\pi_{d-k}(w) \in A_{r+1} \setminus A_r$. Each $y' \in A_{r+1} \setminus A_r$ has at most $H^k$ vertices $w \in \{y'\} \times [1, H]^k$, and each such $w$ has at most $d-k$ neighbors in $B_r(v)$ (one per lateral coordinate where $|w_j - v'_j| = r + 1$). Combining this with (5.3) and (5.4) yields
  $$|S_-| \le (d-k) H^k (a_{r+1} - a_r) \le \frac{k}{2} a_r \le \frac{1}{4} |\Gamma_+|. \tag{5.5}$$

Let $M := |\partial \tilde{C}_r| = |\Gamma_+| + |S_-|$. By (5.4)–(5.5),
$$M \ge |\Gamma_+| \ge 2 k a_r \ge 2 k (r + 1) \ge k(R + 2), \qquad M \le \frac{5}{4}|\Gamma_+|, \qquad |\Gamma_+| - |S_-| \ge \frac{3}{4}|\Gamma_+| \ge \frac{3}{5} M. \tag{5.6}$$

**Step 3 (Peierls involution and contour summation).** Fix a radius $r \in [\lceil R/2 \rceil, R - 1]$ and a candidate finite connected set $V \subseteq B_r(v)$ with $v \in V$ and $\mathbb{Z}^d \setminus V$ connected. Let $\mathcal{E}(r, V)$ be the event that $\tilde{C}_r(\sigma) = V$ and $|\Gamma_+(\sigma)| - |S_-(\sigma)| \ge \frac{3}{5}|\partial V|$. On $\mathcal{E}(r, V)$, define the spin-flip involution $\Phi_V(\sigma)$ by negating $\sigma_u \mapsto -\sigma_u$ for all $u \in V$ and keeping $\sigma_w$ unchanged for $w \notin V$. Internal edges of $V$ are preserved, every edge of $\Gamma_+$ flips from disagreed to agreed, and every edge of $S_-$ flips from agreed to disagreed, so
$$H_{B_R(v)}^{\eta(v)}(\Phi_V(\sigma)) - H_{B_R(v)}^{\eta(v)}(\sigma) = 2\bigl(|\Gamma_+| - |S_-|\bigr) \ge \frac{6}{5} |\partial V|.$$
Because $\Phi_V$ is an involution on $\Omega_{B_R(v)}$, summing over $\sigma \in \mathcal{E}(r, V)$ yields
$$\mu_{B_R(v), \beta}^{\eta(v)}\bigl(\mathcal{E}(r, V)\bigr) \le \exp\!\left(-\frac{6}{5}\beta |\partial V|\right).$$
By Lemma 2.2, $\partial V$ is connected in $(\mathbb{Z}^d)^*$, and because $v \in V$ while $(v', z_1, \dots, z_{k-1}, H+1) \notin V$, the $+e_d$ ray from $v$ must intersect $\partial V$ at one of at most $H$ candidate root plaquettes $p_0$. Moreover, $V$ is uniquely determined by $\partial V$ (as the finite interior of $\partial V$). Summing over $r \in [\lceil R/2 \rceil, R-1]$ (at most $R/2$ choices), the $\le H$ root plaquettes $p_0$, and all connected plaquette sets of size $M \ge k(R+2)$ via Lemma 2.1 ($\Delta_{\mathrm{pl}}(d) = 6(d-1) \ge 12$):
$$\mu_{B_R(v), \beta}^{\eta(v)}(\mathcal{E}_R) \le \frac{R H}{2} \sum_{M = k(R+2)}^{\infty} \bigl(6 e (d-1) e^{-\frac{6}{5}\beta}\bigr)^M.$$
Set $\rho := 6 e (d-1) e^{-\frac{6}{5}\beta} = \exp\bigl(-\frac{6}{5}(\beta - \beta_0^*(d))\bigr)$. Since $\beta > \beta_0^{(3)}(d) = 2\beta_0^*(d)$, we have $\beta - \beta_0^*(d) > \frac{1}{2}\beta$ and $\rho < (6 e (d-1))^{-1} \le \frac{1}{12 e} < \frac{1}{2}$, so $\frac{1}{1-\rho} < 2$. Hence
$$\mu_{B_R(v), \beta}^{\eta(v)}(\mathcal{E}_R) \le R H \rho^{k(R+2)} \le R H \exp\!\left(-\frac{3}{5} k \beta R\right). \quad \square$$

---

## 6. Theorem 4: Temperature-Uniform Polynomial and Quasi-Polynomial Mixing on $d$-Dimensional Slabs

**Theorem 4 (Temperature-Uniform Slab Mixing in All Dimensions $d \ge 3$).**
Fix $d \ge 3$ and $1 \le k \le d-1$. Let $\beta_0(d) := \max\bigl(\beta_1(d),\, \beta_0^{(3)}(d)\bigr)$ from Theorems 1 and 3 (independent of $L$, $H$, and $k$). Then for **all** integers $1 \le H \le L$ and **all** $\beta > \beta_0(d)$:

1. **(Thick 2D Slabs $k = d-2$ and 1D Rods $k = d-1$ — Polynomial Mixing for Fixed $H$, Quasi-Polynomial for Polylogarithmic $H(L)$):**
   There exist constants $C_d, A_d > 0$ depending only on $d$ such that for all $1 \le H \le L$ and all $\beta > \beta_0(d)$,
   $$t_{\mathrm{mix}}\bigl([1, L]^2 \times [1, H]^{d-2},\, +,\, \beta\bigr) \le C_d (L H)^{A_d H^{2(d-2)} \log(H+2)}, \tag{6.1}$$
   and for $k = d-1$ (1D rods),
   $$t_{\mathrm{mix}}\bigl([1, L] \times [1, H]^{d-1},\, +,\, \beta\bigr) \le C_d (L H)^{A_d H^{d-1}}. \tag{6.1'}$$
   In particular, in dimension $d = 3$, for every fixed $H \ge 1$ the slab $[1, L]^2 \times [1, H]$ mixes in **temperature-uniform polynomial time** $C_3 L^{A_3 H^2 \log(H+2)}$; for any growing thickness $H(L) \le (\log(L+2))^\alpha$ ($\alpha \ge 0$), $[1, L]^2 \times [1, H(L)]^{d-2}$ mixes in **temperature-uniform quasi-polynomial time**
   $$t_{\mathrm{mix}}\bigl([1, L]^2 \times [1, H(L)]^{d-2},\, +,\, \beta\bigr) \le C_{d,\alpha} \exp\!\Bigl(C_{d,\alpha} (\log(L+2))^{2(d-2)\alpha + 1} \log\log(L+3)\Bigr), \tag{6.2}$$
   and the 1D rod $[1, L] \times [1, H(L)]^{d-1}$ mixes in **temperature-uniform quasi-polynomial time** $C_{d,\alpha}\exp\bigl(C_{d,\alpha}(\log(L+2))^{(d-1)\alpha + 1}\bigr)$ (note that even for $H = 1$ and $\beta = \log L$, the coupon-collector lower bound from $\mathbf{-1}$ forces $t_{\mathrm{mix}}([1, L] \times [1]^{d-1}, +, \beta) = \Omega(\log L)$, which is accommodated by (6.1') rather than an $O(1)$ bound).

2. **(General Slabs $[1, L]^{d-k} \times [1, H]^k$ for $1 \le k \le d - 2$, Including Codimension-$1$ Hyperslabs $k = 1$):**
   For every $1 \le k \le d - 2$, there exist constants $C_{d,k}, A_{d,k} > 0$ depending only on $d, k$ such that for all $1 \le H \le L$ and all $\beta > \beta_0(d)$,
   $$t_{\mathrm{mix}}\bigl([1, L]^{d-k} \times [1, H]^k,\, +,\, \beta\bigr) \le C_{d,k} \exp\!\Bigl(A_{d,k}\, H^{k(d-k)} (\log(H+2))^{d-k-1} (\log(L+2))^{d-k-1}\Bigr). \tag{6.3}$$
   For any polylogarithmically growing thickness $H(L) \le (\log(L+2))^\alpha$ ($\alpha \ge 0$) and $1 \le k \le d - 2$,
   $$t_{\mathrm{mix}}\bigl([1, L]^{d-k} \times [1, H(L)]^k,\, +,\, \beta\bigr) \le C_{d,k,\alpha} \exp\!\Bigl(C_{d,k,\alpha}\, (\log(L+2))^{\max(d-k-1 + k\alpha,\, k(d-k)\alpha + 1)} (\log\log(L+3))^{d-k-1}\Bigr). \tag{6.4}$$

*Proof.* Set $\Lambda := \Lambda_{L, H}^{(d,k)}$; since $H \le L$, we have $\Lambda \subseteq [1, L]^d$ and $|\Lambda| = L^{d-k} H^k \le L^d$.

**Case 1:** Condition (3.1) holds. By Theorem 1, $t_{\mathrm{mix}}(\Lambda^+, \beta) \le C_1(d) L^2 (\log(L+2))^c$, which is bounded by (6.1)–(6.4) for suitable $C_{d,k}, A_{d,k}$.

**Case 2:** Condition (3.1) fails. Then (as noted in Corollary 3.1) we have the explicit upper bound
$$\beta \le \frac{d+2}{4}\log L + \frac{c}{4}\log\log(L+2) + C_2(d) \le B_d \log(L+2) \tag{6.5}$$
for a constant $B_d > 0$ depending only on $d$.

Choose the censoring radius
$$R := \max\!\left\{R_0(d, k, H),\; \left\lceil \frac{5}{3 k \beta} \log\bigl(16 |\Lambda| L H\bigr) \right\rceil\right\}. \tag{6.6}$$
Note that if $R \ge L$, then $B_R(v) = \Lambda$ for every $v \in \Lambda$ and we may simply cap the effective side length of $B_R(v)$ at $M := \min(2R+1, L) \ge 3$ (for $L \le 2$, $|\Lambda| \le 2^d$ and (6.5) bounds the mixing time trivially by $C_d (L+2)^{C_d}$). Let $v \in \Lambda$ be arbitrary. Applying Lemma 2.5(1) (Peres–Winkler censoring) to freeze all updates outside $B_R(v)$ from both $\mathbf{+1}$ and $\mathbf{-1}$ yields
$$\mu_t^+(\sigma_v = +1) - \mu_t^-(\sigma_v = +1) \le \bigl(\mu_{B_R(v)}^+(\sigma_v = +1) - \mu_{B_R(v)}^{\eta(v)}(\sigma_v = +1)\bigr) + \bigl\|\tilde{\mu}_t^{+, B_R(v)} - \mu_{B_R(v)}^+\bigr\|_{\mathrm{TV}} + \bigl\|\tilde{\mu}_t^{-, B_R(v)} - \mu_{B_R(v)}^{\eta(v)}\bigr\|_{\mathrm{TV}}.$$
By Theorem 3 and (6.6) (if $R \ge L$, the equilibrium term is $0$; if $R < L$, then $R H < L H$ and $\exp(-\frac{3}{5} k \beta R) \le \frac{1}{16 |\Lambda| L H}$),
$$\mu_{B_R(v)}^+(\sigma_v = +1) - \mu_{B_R(v)}^{\eta(v)}(\sigma_v = +1) \le \frac{1}{16 |\Lambda|}.$$
For the two dynamical terms on $B_R(v)$, let $V := |B_R(v)| \le M^{d-k} H^k$ and note $W_{\mathrm{cut}}(B_R(v)) \le 2 M^{d-k-1} H^k$ by Lemma 2.4(3). By Lemma 2.4(1)–(2), both TV distances are at most $\frac{1}{16 |\Lambda|}$ as soon as
$$t \ge 2 V^2 \exp\!\Bigl(8\beta M^{d-k-1} H^k + 12 d \beta\Bigr) \left(\frac{V}{2}(\log 2 + 4d\beta) + \log(8 |\Lambda|)\right). \tag{6.7}$$
Summing over all $v \in \Lambda$ and applying Lemma 2.5(2) gives $\max_{\sigma_0} \|P_{\Lambda, t}^+(\sigma_0, \cdot) - \mu_\Lambda^+\|_{\mathrm{TV}} \le \frac{3}{16} < \frac{1}{4}$.

It remains to bound the exponent $8\beta M^{d-k-1} H^k + 12 d \beta$ in (6.7) using (6.5) and (6.6). From (5.1) and (6.6),
$$M \le 2 R + 1 \le K_{d,k} \max\!\left\{H^k \log(H+2),\; \frac{1}{\beta}\log(L+2)\right\}$$
for an explicit constant $K_{d,k}$ (using $H \le L$ so $\log(16|\Lambda| L H) = O_d(\log(L+2))$). Therefore
$$\beta M^{d-k-1} H^k \le K'_{d,k} \max\!\left\{\beta \, H^{k(d-k)} (\log(H+2))^{d-k-1},\; \frac{H^k}{\beta^{d-k-2}} (\log(L+2))^{d-k-1}\right\}. \tag{6.8}$$
Now inspect the two terms in (6.8) for each $1 \le k \le d-1$:
- **Case $k = d - 1$ (1D rods):** $M^{d-k-1} = M^0 = 1$, so $\beta M^0 H^{d-1} = \beta H^{d-1} \le B_d H^{d-1} \log(L+2)$ by (6.5). Substituting into (6.7) (and absorbing the $O_d(L^d)$ volume prefactor and $12d\beta \le 12d B_d \log(L+2)$ term) yields (6.1') (and the polylogarithmic rod bound upon setting $H(L) \le (\log(L+2))^\alpha$). Notice that here the exponent of $\log(L+2)$ is $1$ (not $d-k-1 = 0$), which is why (6.3)–(6.4) are restricted to $1 \le k \le d - 2$.
- **Case $k = d - 2$ (thick 2D slabs):** $d - k - 2 = 0$, so **$\beta$ cancels identically** in the second term of (6.8), giving $H^{d-2} \log(L+2)$, while by (6.5) the first term is at most $B_d H^{2(d-2)} \log(H+2) \log(L+2)$. Both terms are bounded by $O_d\bigl(H^{2(d-2)} \log(H+2) \log(L+2)\bigr)$, yielding (6.1), (6.2), and the $k = d - 2$ case of (6.3)–(6.4).
- **Case $1 \le k \le d - 3$ (higher-dimensional slabs, $d \ge 4$):** Here $d - k - 2 \ge 1$ and $\beta > \beta_0(d) > 1$, so $\beta^{-(d-k-2)} \le 1$. Thus the second term of (6.8) is $\le K'_{d,k} H^k (\log(L+2))^{d-k-1}$, and by (6.5) the first term is $\le K'_{d,k} B_d H^{k(d-k)} (\log(H+2))^{d-k-1} \log(L+2)$. Combining both terms yields (6.3) and (6.4) for $1 \le k \le d - 3$.

Finally, the polynomial prefactor $2 V^2 (\frac{V}{2}(\log 2 + 4d\beta) + \log(8|\Lambda|))$ and the $12 d \beta$ term in (6.7) are absorbed into $C_{d,k}, A_{d,k}$ via (6.5). $\square$

---

## 7. Theorem 5: Temperature-Uniform $\exp(C_d L^{d-2}\log(L+2))$ Mixing on the Full Cube $[1, L]^d$

We now prove a temperature-uniform upper bound on the full $d$-dimensional cube $\Lambda_L = [1, L]^d$ ($d \ge 3$) that improves the trivial $\exp(O(\beta L^{d-1}))$ barrier to $\exp(C_d L^{d-2}\log(L+2))$ uniformly for all $\beta > \beta_0^{\mathrm{cube}}(d)$. This theorem uses one external equilibrium result: **Dobrushin's interface rigidity theorem** in dimensions $d \ge 3$, combined with a self-contained **hard-floor to soft-floor shifted-Dobrushin comparison** (Lemma 7.1 below) that properly accounts for entropic repulsion away from a hard $-1$ face.

### External Equilibrium Input (Infinite-Cylinder Dobrushin Rigidity: Dobrushin 1972/1973; Bricmont–Lebowitz–Pfister 1979; Gheissari–Lubetzky 2020, `arXiv:1901.04980v3`, Theorem 2.26 & Remark 1.4)
For every dimension $d \ge 3$, there exist $\beta_{\mathrm{Dob}}(d) < \infty$ and constants $c_{\mathrm{Dob}}(d), C_{\mathrm{Dob}}(d) > 0$ such that for all $\beta > \beta_{\mathrm{Dob}}(d)$ and all $L \ge 1$, on the **infinite cylinder** $\Lambda_{L, \infty} := [1, L]^{d-1} \times \mathbb{Z}$ with Dobrushin boundary conditions $\eta^{\mathrm{dob}}$ ($-1$ on $\partial \Lambda_{L, \infty} \cap \{y_d \le 0\}$ and $+1$ on $\partial \Lambda_{L, \infty} \cap \{y_d \ge 1\}$), letting $\mathcal{I}_{\mathrm{Dob}}$ denote the Dobrushin interface (Definition 2.1 of `arXiv:1901.04980v3`: the restriction to $\mathcal{F}(\Lambda_{L, \infty})$ of the unique infinite $*$-connected component of disagreed $(d-1)$-plaquettes containing the exterior horizontal plane $\mathcal{L}_0 \setminus \mathcal{F}(\Lambda_{L, \infty})$ at height $\frac{1}{2}$, which is a.s. finite under $\mu_{\Lambda_{L, \infty}, \beta}^{\mathrm{dob}}$), for every column $x' \in [1, L]^{d-1}$ and every integer $h_0 \ge 1$,
$$\mu_{\Lambda_{L, \infty}, \beta}^{\mathrm{dob}}\Bigl(\exists\, f \in \mathcal{I}_{\mathrm{Dob}} \text{ above } x' \text{ with } |\mathrm{hgt}(f)| \ge h_0\Bigr) \le C_{\mathrm{Dob}}(d) \exp\!\bigl(-c_{\mathrm{Dob}}(d)\, \beta h_0\bigr), \tag{7.1a}$$
uniformly in $L \ge 1$ and $\beta > \beta_{\mathrm{Dob}}(d)$.

*Remark on applicability and two-sidedness of (7.1a):* In `arXiv:1901.04980v3`, Theorem 2.26 and the nested-wall excess-area tail in its proof (citing Dobrushin 1972/1973 and Bricmont–Lebowitz–Pfister 1979, with extension from $d = 3$ to all $d \ge 3$ noted in Remark 1.4) are proved directly on the infinite cylinder $\Lambda_{L, \infty}$ with explicit $\beta$-uniform exponent $-(\beta - C_d)$ (since any face $f \in \mathcal{I}_{\mathrm{Dob}}$ above $x'$ at height $\ge h_0$ requires total excess area $\mathfrak{m}(\mathfrak{F}_{x'}) \ge h_0$ of the nested group of walls enclosing $x'$). Two-sidedness ($|\mathrm{hgt}(f)| \ge h_0$ rather than only $+\mathrm{hgt}(f) \ge h_0$) follows immediately from exact vertical-reflection + spin-flip symmetry $(x', y_d, \sigma) \mapsto (x', 1 - y_d, -\sigma)$ of the infinite-cylinder Dobrushin measure $\mu_{\Lambda_{L, \infty}, \beta}^{\mathrm{dob}}$ (and a union bound doubling $C_{\mathrm{Dob}}(d)$). Crucially, we apply (7.1a) **only** on the infinite cylinder $\Lambda_{L, \infty}$ (after rigorously taking $K \to \infty$ in Step 3 below), avoiding the finite-box aspect-ratio restriction ($d=3$, half-height $\ge L/2$) of `arXiv:2409.06079v2`, Theorem 2.5.

### Lemma 7.1 (Hard-Ceiling Mixed-Boundary Bound Beyond Entropic Repulsion)
*Note on entropic repulsion:* Under the mixed boundary measure $\mu_{Q_M, \beta}^{+,-}$ on $Q_M := [1, L]^{d-1} \times [1, M]$ with $-1$ on the top face $\{x_d = M+1\}$ and $+1$ on the bottom and all $2(d-1)$ lateral faces (which, upon reflecting $y_d := M+1-x_d$, is the hard-floor geometry $\mu_{Q_M, \beta}^{\mathrm{fl}}$ with $-1$ on the floor $\{y_d = 0\}$ and $+1$ on the other $2d-1$ faces), Chen, Gheissari, and Lubetzky (`arXiv:2409.06079v2`, Theorem 1.1 & Definition 2.1) proved that in $d = 3, M = L$ entropic repulsion pushes the boundary-connected $-1$ interface to typical depth $\approx \xi^{-1}\log L \approx \frac{1}{4\beta}\log L$ below the hard $-1$ face; hence an unshifted $C e^{-c\beta h}$ bound cannot hold at depths $h \lesssim \frac{1}{4\beta}\log L$. Nevertheless, adapting the soft-floor comparison of Chen–Gheissari–Lubetzky (`arXiv:2409.06079v2`, Lemma 2.3 & Proposition 2.4) to the Ising model ($q = 2$, where plain Ising FKG and Domain Markov suffice in all $d \ge 3$ and all $M \ge 1$) yields the exact per-site bound needed at depth $h = 2h_0 + 1 = O_d(1 + \frac{\log(L+2)}{\beta})$:

*Fix $d \ge 3$, $L \ge 1$, $\beta > \beta_{\mathrm{Dob}}(d)$, and set*
$$h_0 := \left\lceil \frac{1}{c_{\mathrm{Dob}}(d)\, \beta} \log\!\bigl(64 C_{\mathrm{Dob}}(d) L^{2d}\bigr) \right\rceil \ge 1, \qquad h := 2 h_0 + 1. \tag{7.1b}$$
*Then for **every** box height $M \ge h$ and **every** vertex $v = (x', z) \in Q_M := [1, L]^{d-1} \times [1, M]$ at depth $M + 1 - z \ge h$ below the top face $\{x_d = M+1\}$, the connected $-1$-component $C_{\mathrm{top}}$ of $\{x_d = M+1\}$ in $Q_M \cup \{x_d = M+1\}$ satisfies*
$$\mu_{Q_M, \beta}^{+, -}\bigl(v \in C_{\mathrm{top}}\bigr) \le \frac{1}{32 L^{2d}}. \tag{7.1}$$

*Proof.* Reflect vertically via $y_d := M + 1 - x_d \in [1, M]$, so $Q_M = [1, L]^{d-1} \times [1, M]$ carries the hard-floor measure $\mu_{Q_M}^{\mathrm{fl}}$ with $-1$ on the bottom face $\partial_- Q_M := [1, L]^{d-1} \times \{0\}$ and $+1$ on $\partial_+ Q_M := \partial Q_M \setminus \partial_- Q_M$, and $v = (x', y_d)$ satisfies $y_d \ge h = 2h_0 + 1$. For any box $\Omega$ with boundary partition $\partial \Omega = \partial_- \Omega \sqcup \partial_+ \Omega$, write $V_-^{(\Omega)}$ for the $-1$-connected component of $\partial_- \Omega$ in $\Omega \cup \partial_- \Omega$, $A_-^{(\Omega), c}$ for the connected component of $\partial_+ \Omega$ in $(\Omega \cup \partial_+ \Omega) \setminus V_-^{(\Omega)}$, and $A_-^{(\Omega)} := (\Omega \cup \partial_- \Omega) \setminus A_-^{(\Omega), c}$. Clearly $C_{\mathrm{bot}} = V_-^{(Q_M)} \cap Q_M \subseteq A_-^{(Q_M)}$.

**Step 1 (Eliminating dependence on box height $M$ via Ising FKG):** Let $K \ge \max(M, 3h_0 + 2)$ be an **arbitrary** integer (which we will send to $\infty$ in Step 3), and set $M' := h_0 + K > M$. On $Q_{M'} := [1, L]^{d-1} \times [1, M']$ with hard-floor measure $\mu_{Q_{M'}}^{\mathrm{fl}}$, conditioning on the increasing event $\{\sigma_u = +1\ \forall u \in [1, L]^{d-1} \times \{M+1\}\}$ induces $\mu_{Q_M}^{\mathrm{fl}}$ on $Q_M$ and makes $\{v \in A_-^{(Q_{M'})}\}$ coincide with $\{v \in A_-^{(Q_M)}\}$. Because $\{v \in A_-^{(Q_{M'})}\}$ is a decreasing event in the spins $\sigma$ on $Q_{M'}$, Ising FKG monotonicity yields
$$\mu_{Q_M}^{\mathrm{fl}}\bigl(v \in C_{\mathrm{bot}}\bigr) \le \mu_{Q_M}^{\mathrm{fl}}\bigl(v \in A_-^{(Q_M)}\bigr) = \mu_{Q_{M'}}^{\mathrm{fl}}\bigl(v \in A_-^{(Q_{M'})} \mid \sigma|_{\{y_d = M+1\}} \equiv +1\bigr) \le \mu_{Q_{M'}}^{\mathrm{fl}}\bigl(v \in A_-^{(Q_{M'})}\bigr). \tag{7.1c}$$

**Step 2 (Hard-floor to soft-floor shifted-Dobrushin comparison for every finite $K \ge \max(M, 3h_0 + 2)$):** Consider the vertically symmetric shifted Dobrushin box $\widetilde{Q}_K := [1, L]^{d-1} \times [h_0 - K + 1,\, h_0 + K]$ (a vertical translate by $+h_0$ of $\Lambda_{L, K}$) with boundary condition $\mathrm{dob}, h_0$: $-1$ on $\partial_- \widetilde{Q}_K := \partial \widetilde{Q}_K \cap \{y_d \le h_0\}$ and $+1$ on $\partial_+ \widetilde{Q}_K := \partial \widetilde{Q}_K \cap \{y_d \ge h_0 + 1\}$. Define the soft-floor event
$$\mathcal{F}_0^{(K)} := \bigl\{\widetilde{Q}_K \cap \{y_d \le 0\} \subseteq A_-^{(\widetilde{Q}_K)}\bigr\},$$
and let $\widehat{\mu}_{\widetilde{Q}_K}^{h_0}(\cdot) := \mu_{\widetilde{Q}_K}^{\mathrm{dob}, h_0}(\cdot \mid \mathcal{F}_0^{(K)})$. Let $A^{(K)} := \{v \in A_-^{(\widetilde{Q}_K)}\}$; notice that $A^{(K)}$ is decreasing in $\sigma$ and measurable with respect to $A_-^{(\widetilde{Q}_K), c}$.

Under $\widehat{\mu}_{\widetilde{Q}_K}^{h_0}$, reveal the random vertex set $V_0 \subseteq \widetilde{Q}_K$ consisting of: (i) all vertices in $\widetilde{Q}_{\le 0} := \widetilde{Q}_K \cap \{y_d \le 0\}$, (ii) for every $u \in \widetilde{Q}_K \cap \{y_d = 0\}$ with $\sigma_u = +1$, its $+1$-connected component $\mathcal{C}_u$ in $\widetilde{Q}_K$, and (iii) the exterior vertex boundary of each $\mathcal{C}_u$ inside $\widetilde{Q}_K$. Under $\mathcal{F}_0^{(K)}$, no $\mathcal{C}_u$ can touch $\partial_+ \widetilde{Q}_K$ (else a $+1$-path would connect $u$ to $\partial_+ \widetilde{Q}_K$ avoiding $V_-$, forcing $u \in A_-^c$ and contradicting $\mathcal{F}_0^{(K)}$). Hence the inner vertex boundary $\Gamma := \{x \in V_0 : \exists y \in \widetilde{Q}_K \setminus V_0,\ y \sim x\}$ consists exclusively of $-1$ spins, and whether $V_0 = S$ with $\sigma|_S = \eta$ is determined solely by $\sigma|_S$.

Fix any realization $(S, \eta)$ compatible with $\mathcal{F}_0^{(K)}$, and let $\mathcal{B}_\eta := \{\sigma|_{S^c} : (\eta, \sigma|_{S^c}) \in \mathcal{F}_0^{(K)}\}$. Since $\mathcal{F}_0^{(K)}$ is decreasing in $\sigma$, $\mathcal{B}_\eta$ is decreasing in $\sigma|_{S^c}$. Moreover, for every $\sigma|_{S^c} \in \mathcal{B}_\eta$, we have $S \subseteq A_-(\eta, \sigma|_{S^c})$: every $x \in \widetilde{Q}_{\le 0}$ lies in $A_-$ by $\mathcal{F}_0^{(K)}$, and if some $x \in S \setminus \widetilde{Q}_{\le 0}$ lay in $A_-^c$, then appending a $V_-$-avoiding path from $x$ to $\partial_+ \widetilde{Q}_K$ to the $+1$-path inside $\mathcal{C}_u$ connecting $u \in \{y_d = 0\}$ to $x$ (which avoids $V_-$ since all vertices of $\mathcal{C}_u$ are $+1$, and $x \notin V_-$ since $x \in A_-^c$) would put $u \in A_-^c$, contradicting $\mathcal{F}_0^{(K)}$.

Now define $\eta' \equiv -1$ on $S$. We verify that $A_-^c(\eta, \sigma|_{S^c}) = A_-^c(\eta', \sigma|_{S^c})$ identically for every $\sigma|_{S^c} \in \mathcal{B}_\eta$:
- Since $\eta' \le \eta$, $V_-(\eta, \sigma|_{S^c}) \subseteq V_-(\eta', \sigma|_{S^c})$, so $A_-^c(\eta', \sigma|_{S^c}) \subseteq A_-^c(\eta, \sigma|_{S^c})$.
- Conversely, let $w \in A_-^c(\eta, \sigma|_{S^c})$. Since $S \subseteq A_-(\eta, \sigma|_{S^c})$, there is a path $\gamma$ from $w$ to $\partial_+ \widetilde{Q}_K$ lying entirely in $A_-^c(\eta, \sigma|_{S^c}) \subseteq S^c$. If $\gamma$ met some $z \in V_-(\eta', \sigma|_{S^c}) \cap S^c$, then $z \notin V_-(\eta, \sigma|_{S^c})$, so any $-1$-path $\pi$ from $z$ to $\partial_- \widetilde{Q}_K$ in $(\eta', \sigma|_{S^c})$ must enter $S$ at some first boundary vertex $x \in \Gamma$, with every vertex of $\pi$ prior to $x$ lying in $S^c \setminus V_-(\eta, \sigma|_{S^c})$ (and hence $x \notin V_-(\eta, \sigma|_{S^c})$ too). Traversing $\pi$ backwards from $x$ to $z$ and then following $\gamma$ to $\partial_+ \widetilde{Q}_K$ would yield a $V_-(\eta, \sigma|_{S^c})$-avoiding path from $x \in S$ to $\partial_+ \widetilde{Q}_K$, contradicting $S \subseteq A_-(\eta, \sigma|_{S^c})$. Hence $\gamma$ avoids $V_-(\eta', \sigma|_{S^c})$, so $w \in A_-^c(\eta', \sigma|_{S^c})$.

Because $\eta|_\Gamma = \eta'|_\Gamma \equiv -1$, the Ising Domain Markov property on $S^c$ and the identity $A_-^c(\eta, \sigma|_{S^c}) = A_-^c(\eta', \sigma|_{S^c})$ on $\mathcal{B}_\eta$ give
$$\mu_{\widetilde{Q}_K}^{\mathrm{dob}, h_0}\bigl(A^{(K)} \mid V_0 = S,\, \sigma|_S = \eta,\, \mathcal{F}_0^{(K)}\bigr) = \mu_{\widetilde{Q}_K}^{\mathrm{dob}, h_0}\bigl(A^{(K)} \mid \sigma|_S \equiv -1,\, \mathcal{B}_\eta\bigr).$$
Under $\mu_{\widetilde{Q}_K}^{\mathrm{dob}, h_0}(\cdot \mid \sigma|_S \equiv -1,\, \mathcal{B}_\eta)$, since $\widetilde{Q}_{\le 0} \subseteq S$ is pinned to $-1$, the configuration on $Q_{M'} = [1, L]^{d-1} \times [1, M']$ sees a hard $-1$ floor at $\{y_d = 0\}$, extra $-1$ spins pinned on $S \cap Q_{M'}$, $-1$ lateral boundary on $1 \le y_d \le h_0$, and conditioning on the decreasing event $\mathcal{B}_\eta$. Removing the decreasing conditioning $\mathcal{B}_\eta$, unpinning the $-1$ spins on $S \cap Q_{M'}$, and flipping the lateral boundary on $1 \le y_d \le h_0$ from $-1$ to $+1$ all stochastically increase the Ising spins on $Q_{M'}$ by FKG and transform the law on $Q_{M'}$ into $\mu_{Q_{M'}}^{\mathrm{fl}}$. Since $A^{(K)}$ is decreasing in the spins on $Q_{M'}$,
$$\mu_{\widetilde{Q}_K}^{\mathrm{dob}, h_0}\bigl(A^{(K)} \mid V_0 = S,\, \sigma|_S = \eta,\, \mathcal{F}_0^{(K)}\bigr) \ge \mu_{Q_{M'}}^{\mathrm{fl}}\bigl(v \in A_-^{(Q_{M'})}\bigr).$$
Averaging over $(V_0, \eta)$ under $\widehat{\mu}_{\widetilde{Q}_K}^{h_0}$ and combining with (7.1c) yields, for **every** finite $K \ge \max(M, 3h_0 + 2)$,
$$\mu_{Q_M}^{\mathrm{fl}}\bigl(v \in C_{\mathrm{bot}}\bigr) \le \widehat{\mu}_{\widetilde{Q}_K}^{h_0}\bigl(A^{(K)}\bigr) = \frac{\mu_{\widetilde{Q}_K}^{\mathrm{dob}, h_0}\bigl(v \in A_-^{(\widetilde{Q}_K)},\, \mathcal{F}_0^{(K)}\bigr)}{\mu_{\widetilde{Q}_K}^{\mathrm{dob}, h_0}\bigl(\mathcal{F}_0^{(K)}\bigr)} \le \frac{\mu_{\widetilde{Q}_K}^{\mathrm{dob}, h_0}\bigl(v \in A_-^{(\widetilde{Q}_K)}\bigr)}{\mu_{\widetilde{Q}_K}^{\mathrm{dob}, h_0}\bigl(\mathcal{F}_0^{(K)}\bigr)}. \tag{7.1d}$$

**Step 3 (Passing to $K \to \infty$ with convergence of both interface probabilities, and applying infinite-cylinder Dobrushin rigidity):**
Because the left-hand side of (7.1d) is independent of $K$, we let $K \to \infty$ to pass to the infinite cylinder $\widetilde{Q}_\infty := [1, L]^{d-1} \times \mathbb{Z}$ with shifted Dobrushin boundary condition $\mathrm{dob}, h_0$ ($-1$ on $\partial_- \widetilde{Q}_\infty := \partial \widetilde{Q}_\infty \cap \{y_d \le h_0\}$ and $+1$ on $\partial_+ \widetilde{Q}_\infty := \partial \widetilde{Q}_\infty \cap \{y_d \ge h_0 + 1\}$). Define $V_-^{(\widetilde{Q}_\infty)}$, $A_-^{(\widetilde{Q}_\infty), c}$, $A_-^{(\widetilde{Q}_\infty)}$, and $\mathcal{F}_0^{(\infty)} := \{\widetilde{Q}_\infty \cap \{y_d \le 0\} \subseteq A_-^{(\widetilde{Q}_\infty)}\}$ identically on $\widetilde{Q}_\infty$.

1. *Weak convergence of $\mu_{\widetilde{Q}_K}^{\mathrm{dob}, h_0}$ on every finite sub-cylinder:* At fixed $L \ge 1$ and $\beta > 0$, the horizontal cross-section $S := [1, L]^{d-1}$ is finite ($|\Omega_S| = 2^{L^{d-1}}$). Writing the Gibbs weight on $\widetilde{Q}_K$ as a product of strictly positive finite transfer matrices $T_-$ (for $y_d \le h_0$) and $T_+$ (for $y_d \ge h_0 + 1$) between consecutive slices $S_z := [1, L]^{d-1} \times \{z\}$, the Perron–Frobenius theorem implies that for every fixed integer $R \ge M + 2$, the marginal of $\mu_{\widetilde{Q}_K}^{\mathrm{dob}, h_0}$ on the finite sub-cylinder $\widetilde{Q}_R^{\mathrm{loc}} := [1, L]^{d-1} \times [-R, R]$ converges in total variation (exponentially fast in $K$) as $K \to \infty$ to the marginal of the unique infinite-cylinder Dobrushin Gibbs measure $\mu_{\widetilde{Q}_\infty}^{\mathrm{dob}, h_0}$.
2. *Uniform-in-$K$ barrier-slice localization and convergence of both interface probabilities:* For any integer $R \ge M + 2$, define the local event (measurable on $\widetilde{Q}_R^{\mathrm{loc}}$)
   $$\mathcal{G}_R := \Bigl\{\exists\, z_+ \in (M, R] : \sigma|_{S_{z_+}} \equiv +1\Bigr\} \cap \Bigl\{\exists\, z_- \in [-R, -1] : \sigma|_{S_{z_-}} \equiv -1\Bigr\}.$$
   Consider the $\lfloor (R - M)/2 \rfloor$ even slices $S_{2r}$ with $2r \in (M, R]$ and the $\lfloor R/2 \rfloor$ even slices $S_{-2r}$ with $-2r \in [-R, -1]$. Since distinct even slices share no lattice edges, by the DLR Domain Markov property, conditioned on all spins in odd slices (and the boundary), the even slices are conditionally independent. Because each vertex in $S_{2r}$ has degree $2d$, even under worst-case neighboring spins the conditional probability that all $L^{d-1}$ spins in $S_{2r}$ equal $+1$ (or that all $L^{d-1}$ spins in $S_{-2r}$ equal $-1$) is at least $p_0 := (1 + e^{4d\beta})^{-L^{d-1}} > 0$, independent of $K$ and the odd-slice configuration. Therefore, for **every** $K \in (R + h_0, \infty]$ (including $K = \infty$),
   $$\mu_{\widetilde{Q}_K}^{\mathrm{dob}, h_0}(\mathcal{G}_R^c) \le (1 - p_0)^{\lfloor (R - M)/2 \rfloor} + (1 - p_0)^{\lfloor R/2 \rfloor} =: \varepsilon_R \xrightarrow{R \to \infty} 0 \qquad \text{uniformly in } K \in (R + h_0, \infty].$$
   Now suppose $\sigma \in \mathcal{G}_R$ with witnesses $z_+ \in (M, R]$ and $z_- \in [-R, -1]$.
   - Since $z_+ > M > h_0$ and $\sigma|_{S_{z_+}} \equiv +1$ touches $\partial_+ \widetilde{Q}_K$, no $-1$-path from $\partial_- \widetilde{Q}_K$ can meet $S_{z_+}$, so $V_-^{(\widetilde{Q}_K)} \cap \{y_d \ge z_+\} = \emptyset$ and $S_{z_+} \subseteq A_-^{(\widetilde{Q}_K), c}$.
   - Since $z_- \le -1 < h_0$ and $\sigma|_{S_{z_-}} \equiv -1$ touches $\partial_- \widetilde{Q}_K$, we have $S_{z_-} \subseteq V_-^{(\widetilde{Q}_K)}$, so no $V_-^{(\widetilde{Q}_K)}$-avoiding path from $\partial_+ \widetilde{Q}_K$ can meet or cross $S_{z_-}$; hence $A_-^{(\widetilde{Q}_K), c} \subseteq \{y_d > z_-\}$ and automatically $\widetilde{Q}_K \cap \{y_d \le z_-\} \subseteq A_-^{(\widetilde{Q}_K)}$.
   - Consequently, for every vertex $w \in [1, L]^{d-1} \times (z_-, z_+)$ (which includes $v$, since $y_d(v) \in [2h_0 + 1, M]$, and the entire slice $\{y_d = 0\}$), whether $w \in A_-^{(\widetilde{Q}_K)}$ depends **solely** on the restriction of $\sigma$ to $[1, L]^{d-1} \times [z_-, z_+] \subseteq \widetilde{Q}_R^{\mathrm{loc}}$ (treating $S_{z_-}$ as $-$-boundary and $S_{z_+}$ as $+$-boundary), **identically** for every $K \in (R + h_0, \infty]$ including $K = \infty$.

   Thus on $\mathcal{G}_R$, $\{v \in A_-^{(\widetilde{Q}_K)}\}$ and $\mathcal{F}_0^{(K)}$ coincide with fixed local cylinder events $E_{v, R}$ and $F_{0, R}$ depending only on $\sigma|_{\widetilde{Q}_R^{\mathrm{loc}}}$. For all $K > R + h_0$,
   $$\Bigl|\mu_{\widetilde{Q}_K}^{\mathrm{dob}, h_0}\bigl(v \in A_-^{(\widetilde{Q}_K)}\bigr) - \mu_{\widetilde{Q}_\infty}^{\mathrm{dob}, h_0}\bigl(v \in A_-^{(\widetilde{Q}_\infty)}\bigr)\Bigr| \le 2\varepsilon_R + \Bigl|\mu_{\widetilde{Q}_K}^{\mathrm{dob}, h_0}(E_{v, R} \cap \mathcal{G}_R) - \mu_{\widetilde{Q}_\infty}^{\mathrm{dob}, h_0}(E_{v, R} \cap \mathcal{G}_R)\Bigr|.$$
   Sending $K \to \infty$ kills the second term by Step 3(1), and then sending $R \to \infty$ ($\varepsilon_R \to 0$) yields
   $$\lim_{K \to \infty} \mu_{\widetilde{Q}_K}^{\mathrm{dob}, h_0}\bigl(v \in A_-^{(\widetilde{Q}_K)}\bigr) = \mu_{\widetilde{Q}_\infty}^{\mathrm{dob}, h_0}\bigl(v \in A_-^{(\widetilde{Q}_\infty)}\bigr), \qquad \lim_{K \to \infty} \mu_{\widetilde{Q}_K}^{\mathrm{dob}, h_0}\bigl(\mathcal{F}_0^{(K)}\bigr) = \mu_{\widetilde{Q}_\infty}^{\mathrm{dob}, h_0}\bigl(\mathcal{F}_0^{(\infty)}\bigr). \tag{7.1e}$$
   Moreover, since $\mu_{\widetilde{Q}_\infty}^{\mathrm{dob}, h_0}(\bigcup_{R \ge M+2} \mathcal{G}_R) = 1$, $\partial A_-^{(\widetilde{Q}_\infty)}$ is a.s. finite (contained between $z_-$ and $z_+$). Every plaquette of $\partial A_-^{(\widetilde{Q}_\infty)}$ separates a vertex $u \in V_-^{(\widetilde{Q}_\infty)}$ ($\sigma_u = -1$) from a vertex $w \in A_-^{(\widetilde{Q}_\infty), c}$ ($\sigma_w = +1$, else $w \in V_-$), so $\partial A_-^{(\widetilde{Q}_\infty)}$ consists solely of disagreed plaquettes; because the extended minus-side domain $A_-^{(\widetilde{Q}_\infty)} \cup (\{y_d \le h_0\} \setminus \widetilde{Q}_\infty)$ and its complement are both connected in $\mathbb{Z}^d$, applying Lemma 2.2 on a box containing $[1, L]^{d-1} \times [z_-, z_+]$ shows that $\partial A_-^{(\widetilde{Q}_\infty)}$ is ridge-connected to the exterior Dobrushin plane $\mathcal{L}_{h_0} \setminus \mathcal{F}(\widetilde{Q}_\infty)$, and hence $\partial A_-^{(\widetilde{Q}_\infty)} \subseteq \mathcal{I}_{\mathrm{Dob}}$ a.s. under $\mu_{\widetilde{Q}_\infty}^{\mathrm{dob}, h_0}$.
3. *Evaluating numerator and denominator on $\widetilde{Q}_\infty$ via infinite-cylinder Dobrushin rigidity (7.1a):*
   - *Numerator:* On $\{v \in A_-^{(\widetilde{Q}_\infty)}\} \cap (\bigcup_R \mathcal{G}_R)$ (with $y_d(v) \ge 2h_0 + 1$), the $+e_d$ ray from $v$ eventually hits $S_{z_+} \subset A_-^{(\widetilde{Q}_\infty), c}$ ($z_+ > M \ge y_d(v)$) and must therefore cross $\partial A_-^{(\widetilde{Q}_\infty)} \subseteq \mathcal{I}_{\mathrm{Dob}}$ at height $\ge 2h_0 + \frac{3}{2}$, i.e., at distance $\ge h_0 + 1 > h_0$ above the Dobrushin plane $y_d = h_0 + \frac{1}{2}$. Shifting by $-h_0 e_d$ and applying (7.1a) and (7.1b) gives
     $$\mu_{\widetilde{Q}_\infty}^{\mathrm{dob}, h_0}\bigl(v \in A_-^{(\widetilde{Q}_\infty)}\bigr) \le C_{\mathrm{Dob}}(d) \exp\!\bigl(-c_{\mathrm{Dob}}(d)\beta h_0\bigr) \le \frac{1}{64 L^{2d}}.$$
   - *Denominator:* Every path from $\widetilde{Q}_\infty \cap \{y_d \le 0\}$ to $\partial_+ \widetilde{Q}_\infty \subset \{y_d \ge h_0 + 1\}$ must cross the slice $\{y_d = 0\}$, so $(\mathcal{F}_0^{(\infty)})^c = \bigcup_{x' \in [1, L]^{d-1}} \{(x', 0) \in A_-^{(\widetilde{Q}_\infty), c}\}$. On $\{(x', 0) \in A_-^{(\widetilde{Q}_\infty), c}\} \cap (\bigcup_R \mathcal{G}_R)$, the $-e_d$ ray from $(x', 0)$ hits $S_{z_-} \subset A_-^{(\widetilde{Q}_\infty)}$ ($z_- \le -1$) and must cross $\partial A_-^{(\widetilde{Q}_\infty)} \subseteq \mathcal{I}_{\mathrm{Dob}}$ at height $\le -\frac{1}{2}$, i.e., at distance $\ge h_0 + 1 > h_0$ below the Dobrushin plane $y_d = h_0 + \frac{1}{2}$. By the two-sided infinite-cylinder bound (7.1a) and a union bound over the $L^{d-1}$ columns $x' \in [1, L]^{d-1}$,
     $$\mu_{\widetilde{Q}_\infty}^{\mathrm{dob}, h_0}\bigl((\mathcal{F}_0^{(\infty)})^c\bigr) \le L^{d-1} C_{\mathrm{Dob}}(d) \exp\!\bigl(-c_{\mathrm{Dob}}(d)\beta h_0\bigr) \le \frac{L^{d-1}}{64 L^{2d}} \le \frac{1}{64} < \frac{1}{2},$$
     so $\mu_{\widetilde{Q}_\infty}^{\mathrm{dob}, h_0}(\mathcal{F}_0^{(\infty)}) \ge \frac{1}{2} > 0$.

Taking $K \to \infty$ in (7.1d) via (7.1e) and substituting both bounds yields $\mu_{Q_M, \beta}^{+, -}(v \in C_{\mathrm{top}}) \le \frac{1/(64 L^{2d})}{1/2} = \frac{1}{32 L^{2d}}$. $\square$

**Theorem 5 (Temperature-Uniform Sub-Surface-Barrier Mixing on Full Cubes $[1, L]^d$).**
Fix $d \ge 3$ and let $\beta_0^{\mathrm{cube}}(d) := \max\bigl(\beta_1(d),\, \beta_0^{(2)}(d),\, \beta_{\mathrm{Dob}}(d)\bigr)$. There exists a constant $C_5(d) > 0$ (independent of $L$ and $\beta$) such that for **all** $L \ge 1$ and **all** $\beta > \beta_0^{\mathrm{cube}}(d)$,
$$t_{\mathrm{mix}}\bigl([1, L]^d,\, +,\, \beta\bigr) \le C_5(d) \exp\!\Bigl(C_5(d)\, L^{d-2} \log(L+2)\Bigr). \tag{7.2}$$

*Proof.* If Condition (3.1) holds, Theorem 1 immediately yields $t_{\mathrm{mix}}([1, L]^d, +, \beta) \le C_1(d) L^2 (\log(L+2))^c$. Assume therefore that (3.1) fails, so (6.5) holds: $\beta \le B_d \log(L+2)$. Also assume $L \ge 3$ (for $L \le 2$, Lemma 2.4 and (6.5) give a constant bound).

1. **All-plus start:** By Theorem 2 (choosing $r$ slightly larger so the TV distance is $\le \frac{1}{8 L^d}$ instead of $\frac{1}{4}$, which multiplies $r$ by a constant factor $\le 2$!), there is a time $T_+ \le C'_+(d) \exp\bigl(C'_+(d)(\log(L+2))^{d-1}\bigr)$ such that
   $$\|\mu_{T_+}^+ - \mu_{\Lambda_L}^+\|_{\mathrm{TV}} \le \frac{1}{8 L^d}. \tag{7.3}$$

2. **All-minus start via moving-slab Peres–Winkler censoring induction:**
   Set $\delta := \frac{1}{8 L^{d+1}}$ and define the moving-slab thickness using (7.1b):
   $$h_0 := \left\lceil \frac{1}{c_{\mathrm{Dob}}(d)\, \beta} \log\!\bigl(64 C_{\mathrm{Dob}}(d) L^{2d}\bigr) \right\rceil, \qquad h := 2 h_0 + 1. \tag{7.4}$$
   For each $k \in \{0, 1, \dots, L\}$, let $Q_k := [1, L]^{d-1} \times [1, k]$ (with $Q_0 := \emptyset$), and for $1 \le k \le L$ define the slab
   $$S_k := [1, L]^{d-1} \times \bigl[k,\, \min(k + h,\, L)\bigr].$$
   Each slab $S_k$ has volume $|S_k| \le L^{d-1}(h+1)$ and lexicographic cut width $W_{\mathrm{cut}}(S_k) \le 2 L^{d-2}(h+1)$ (by Lemma 2.4(3) with $k_{\mathrm{tr}} = 1$, $M = L \ge 3$, and height $\le h+1$). By Lemma 2.4(1)–(2), there exists a uniform slab-mixing time
   $$T_{\mathrm{slab}} := 2 L^{2d} \exp\!\Bigl(8\beta L^{d-2}(h+1) + 12 d \beta\Bigr) \left(\frac{L^d}{2}(\log 2 + 4d\beta) + \log(32 L^{2d})\right)$$
   such that for every $k \in \{1, \dots, L\}$, every boundary condition $\zeta \in \{\pm 1\}^{\partial S_k}$, and every initial state on $S_k$,
   $$\bigl\|P_{S_k, T_{\mathrm{slab}}}^\zeta(\sigma_0, \cdot) - \mu_{S_k, \beta}^\zeta\bigr\|_{\mathrm{TV}} \le \frac{1}{16 L^{2d}}. \tag{7.5}$$
   Observe the key cancellation of $\beta$ in $T_{\mathrm{slab}}$: by (7.4) and (6.5), since $h + 1 = 2 h_0 + 2 \le \frac{2}{c_{\mathrm{Dob}}(d)\beta}\log(64 C_{\mathrm{Dob}}(d) L^{2d}) + 4$,
   $$8\beta L^{d-2}(h+1) + 12 d \beta \le \frac{16}{c_{\mathrm{Dob}}(d)} L^{d-2} \log\!\bigl(64 C_{\mathrm{Dob}}(d) L^{2d}\bigr) + \bigl(32 L^{d-2} + 12 d\bigr) B_d \log(L+2) \le A_5(d)\, L^{d-2}\log(L+2) \tag{7.6}$$
   for a constant $A_5(d)$ **completely independent of $\beta$**!

   Now define a deterministic censoring schedule $\mathcal{S}_L$ of total duration $T_- := L \cdot T_{\mathrm{slab}}$ starting from $\mathbf{-1}$: during the $k$-th epoch $[(k-1)T_{\mathrm{slab}},\, k T_{\mathrm{slab}}]$ ($k = 1, \dots, L$), allow updates **only** inside $S_k$ (censoring all updates in $\Lambda_L \setminus S_k$). Let $\nu_k$ be the law of the censored chain at time $k T_{\mathrm{slab}}$.

   **Inductive Claim:** For every $k \in \{0, 1, \dots, L\}$, there exists a coupling $(X_k, \tau_k)$ on $\Omega_{\Lambda_L}^2$ such that $X_k \sim \nu_k$, $\tau_k \sim \mu_{\Lambda_L}^+$, $X_k \le \tau_k$ pointwise on $\Lambda_L$, and
   $$\mathbb{P}\bigl(X_k|_{Q_k} \neq \tau_k|_{Q_k}\bigr) \le k \delta. \tag{7.7}$$

   *Proof of Inductive Claim.* For $k = 0$, $Q_0 = \emptyset$, take $X_0 \equiv \mathbf{-1} \le \tau_0 \sim \mu_{\Lambda_L}^+$, so $\mathbb{P}(X_0|_{Q_0} \neq \tau_0|_{Q_0}) = 0$. Suppose (7.7) holds for $k \in \{0, \dots, L-1\}$. Define the auxiliary configuration $Y_k \in \Omega_{\Lambda_L}$ by $Y_k|_{Q_k} := \tau_k|_{Q_k}$ and $Y_k|_{\Lambda_L \setminus Q_k} := \mathbf{-1}$. Notice that $Y_k \le \tau_k$ everywhere deterministically, and on the good event $\mathcal{G}_k := \{X_k|_{Q_k} = \tau_k|_{Q_k}\}$ we also have $Y_k \le X_k$ everywhere on $\Lambda_L$.

   Evolve all three configurations $(X_k, Y_k, \tau_k)$ simultaneously for time $T_{\mathrm{slab}}$ under the monotone grand coupling of the Glauber dynamics restricted to $S_{k+1}$, obtaining $(X_{k+1}, Y_{k+1}, \tau_{k+1})$. Since the dynamics on $S_{k+1}$ preserves $\mu_{\Lambda_L}^+$, we have $X_{k+1} \sim \nu_{k+1}$, $\tau_{k+1} \sim \mu_{\Lambda_L}^+$, and by monotonicity $X_{k+1} \le \tau_{k+1}$ everywhere, $Y_{k+1} \le \tau_{k+1}$ everywhere, and $Y_{k+1} \le X_{k+1}$ on $\mathcal{G}_k$. Moreover, spins in $Q_k$ are frozen during epoch $k+1$, so $X_{k+1}|_{Q_k} = X_k|_{Q_k}$ and $\tau_{k+1}|_{Q_k} = \tau_k|_{Q_k}$. Writing $F_{k+1} := [1, L]^{d-1} \times \{k+1\}$ (the $(k+1)$-th layer), we have
   $$\mathbb{P}\bigl(X_{k+1}|_{Q_{k+1}} \neq \tau_{k+1}|_{Q_{k+1}}\bigr) \le \mathbb{P}(\mathcal{G}_k^c) + \mathbb{P}\bigl(\mathcal{G}_k \cap \{X_{k+1}|_{F_{k+1}} \neq \tau_{k+1}|_{F_{k+1}}\}\bigr).$$
   On $\mathcal{G}_k$, we have $Y_{k+1} \le X_{k+1} \le \tau_{k+1}$, so for each $v \in F_{k+1}$, $\mathbf{1}_{\mathcal{G}_k}\mathbf{1}_{\{X_{k+1}(v) \neq \tau_{k+1}(v)\}} = \mathbf{1}_{\mathcal{G}_k} \frac{\tau_{k+1}(v) - X_{k+1}(v)}{2} \le \frac{\tau_{k+1}(v) - Y_{k+1}(v)}{2}$. By a union bound over $v \in F_{k+1}$:
   $$\mathbb{P}\bigl(\mathcal{G}_k \cap \{X_{k+1}|_{F_{k+1}} \neq \tau_{k+1}|_{F_{k+1}}\}\bigr) \le \sum_{v \in F_{k+1}} \Bigl(\mu_{\Lambda_L}^+(\sigma_v = +1) - \mathbb{E}_{\tau \sim \mu_{\Lambda_L}^+}\bigl[P_{S_{k+1}, T_{\mathrm{slab}}}^{\zeta(\tau)}(\mathbf{-1},\, \sigma_v = +1)\bigr]\Bigr),$$
   where $\zeta(\tau)$ is the boundary condition on $S_{k+1} = [1, L]^{d-1} \times [k+1, \min(k+1+h, L)]$ equal to $\tau$ on $\{x_d = k\}$ (if $k \ge 1$), $+1$ on the $2(d-1)$ lateral faces (and on $\{x_d = 0\}$ if $k = 0$), and $-1$ on the top face $\{x_d = k+1+h+1\}$ when $k+1+h < L$ (or $+1$ on $\{x_d = L+1\} \subset \partial\Lambda_L$ when $k+1+h \ge L$).

   Let $M_k := \min(k+1+h, L)$. For each $v \in F_{k+1}$, apply (7.5):
   $$\mathbb{E}_{\tau \sim \mu_{\Lambda_L}^+}\bigl[P_{S_{k+1}, T_{\mathrm{slab}}}^{\zeta(\tau)}(\mathbf{-1},\, \sigma_v = +1)\bigr] \ge \mathbb{E}_{\tau \sim \mu_{\Lambda_L}^+}\bigl[\mu_{S_{k+1}}^{\zeta(\tau)}(\sigma_v = +1)\bigr] - \frac{1}{16 L^{2d}}.$$
   - If $k + 1 + h \ge L$, then the top boundary of $S_{k+1}$ lies in $\partial \Lambda_L$ and is $+1$, so by the DLR Markov property of $\mu_{\Lambda_L}^+$, $\mathbb{E}_{\tau \sim \mu_{\Lambda_L}^+}[\mu_{S_{k+1}}^{\zeta(\tau)}(\sigma_v = +1)] = \mu_{\Lambda_L}^+(\sigma_v = +1)$ identically!
   - If $k + 1 + h < L$, then $M_k = k + 1 + h \ge h + 1 > h$, and every $v \in F_{k+1}$ sits at depth $M_k + 1 - (k+1) = h + 1 > h$ below the top face $\{x_d = M_k + 1\}$. On $Q_{M_k} = [1, L]^{d-1} \times [1, M_k]$, by FKG monotonicity $\mu_{Q_{M_k}}^{+,-} \preceq \mu_{\Lambda_L}^+|_{Q_{M_k}} \preceq \mu_{Q_{M_k}}^{+,+}$. In particular, the bottom boundary law $\mu_{\Lambda_L}^+|_{Q_k}$ stochastically dominates $\mu_{Q_{M_k}}^{+,-}|_{Q_k}$, so by FKG monotonicity and the DLR property of $\mu_{Q_{M_k}}^{+,-}$,
     $$\mathbb{E}_{\tau \sim \mu_{\Lambda_L}^+}\bigl[\mu_{S_{k+1}}^{\zeta(\tau)}(\sigma_v = +1)\bigr] \ge \mathbb{E}_{\sigma \sim \mu_{Q_{M_k}}^{+,-}}\bigl[\mu_{S_{k+1}}^{\zeta(\sigma)}(\sigma_v = +1)\bigr] = \mu_{Q_{M_k}}^{+,-}(\sigma_v = +1).$$
     Meanwhile $\mu_{\Lambda_L}^+(\sigma_v = +1) \le \mu_{Q_{M_k}}^{+,+}(\sigma_v = +1)$. By Lemma 2.3 (eq. (2.3)) and Lemma 7.1 (eq. (7.1), valid since $M_k > h$ and $v$ is at depth $h + 1 > h$),
     $$\mu_{Q_{M_k}}^{+,+}(\sigma_v = +1) - \mu_{Q_{M_k}}^{+,-}(\sigma_v = +1) \le \mu_{Q_{M_k}}^{+,-}(v \in C_{\mathrm{top}}) \le \frac{1}{32 L^{2d}}.$$

   Summing over all $L^{d-1}$ vertices $v \in F_{k+1}$ gives
   $$\mathbb{P}\bigl(\mathcal{G}_k \cap \{X_{k+1}|_{F_{k+1}} \neq \tau_{k+1}|_{F_{k+1}}\}\bigr) \le L^{d-1}\left(\frac{1}{32 L^{2d}} + \frac{1}{16 L^{2d}}\right) < \frac{1}{8 L^{d+1}} = \delta,$$
   completing the induction (7.7).

3. **Conclusion:** At $k = L$, (7.7) yields $\|\nu_L - \mu_{\Lambda_L}^+\|_{\mathrm{TV}} \le L \delta = \frac{1}{8 L^d}$. By Lemma 2.5(1) (Peres–Winkler censoring), the uncensored chain at $T_- = L \cdot T_{\mathrm{slab}}$ satisfies $\|\mu_{T_-}^- - \mu_{\Lambda_L}^+\|_{\mathrm{TV}} \le \frac{1}{8 L^d}$. Taking $T := \max(T_+, T_-)$ (which satisfies $T \le C_5(d)\exp(C_5(d) L^{d-2}\log(L+2))$ by (7.6) and Theorem 2) and applying Lemma 2.5(2) gives
   $$\max_{\sigma_0 \in \Omega_{\Lambda_L}} \bigl\|P_{\Lambda_L, T}^+(\sigma_0, \cdot) - \mu_{\Lambda_L}^+\bigr\|_{\mathrm{TV}} \le L^d\left(\frac{1}{8 L^d} + \frac{1}{8 L^d}\right) = \frac{1}{4}. \quad \square$$

---

## 8. Computational Verification and Exact Finite-Volume Diagnostics

All explicit combinatorial inequalities, exact continuous-time Markov-chain mixing times on small 3D boxes and slabs, negative controls (free boundary exponential blowup), and zero-temperature kinetic Monte Carlo absorption scalings are certified deterministically by the standalone pure-Python script `submission/verify.py` (see `check_output.txt` for the full isolated run):

1. **Exact continuous-time mixing times on $[2]^3$ and $[3, 3, 1]$ (uniformization of the $2^n$-state generator):**
   - $[2]^3$ with **all-$+$ boundary**: $t_{\mathrm{mix}} = 3.4083$ ($\beta=0.2$), $3.9160$ ($\beta=0.5$), $3.7138$ ($\beta=1.0$), $3.6871$ ($\beta=2.0$), $3.6866$ ($\beta \in \{3, 5, 10, \infty\}$), demonstrating uniform boundedness and $O(e^{-4\beta})$ convergence to the exact $\beta = \infty$ limit.
   - $[2]^3$ with **free boundary** (negative control): exact Cheeger bottleneck $1/(2\Phi)$ grows exponentially from $0.5694$ ($\beta=0.2$) to $367.46$ ($\beta=1.0$) and $9.75 \times 10^6$ ($\beta=2.0$), confirming that breaking symmetry via $+$ boundary is essential for temperature uniformity.
   - $[3, 3, 1]$ slab with **all-$+$ boundary**: converges monotonically for $\beta \ge 0.5$ from $3.9002$ to $3.6842$ ($\beta = \infty$).
2. **Exact combinatorial certifications:**
   - Dual plaquette adjacency degree $\Delta_{\mathrm{pl}}(d) = 6(d-1)$ verified by explicit geometric construction for $d \in \{2, 3, 4, 5\}$ ($6, 12, 18, 24$).
   - Lemma 2.2 ($\mathbb{Z}_2$-homology ridge-connectedness) verified exhaustively on all $167$ valid connected subsets of $[2]^3$ (with connected complement) and on $500$ deterministic random valid subsets of $[3]^3$ ($667$ total) with zero counterexamples.
   - Lemma 2.4(3) lexicographic cut width $W_{\mathrm{cut}}(B) \le 2 M^{d-k-1} H^k$ verified across $9$ geometries in $d = 3, 4$.
   - Single-site update TV discrepancy $\max_{S \in 2\mathbb{Z} \cap [-2d, 2d]} |\frac{1}{1+e^{-2\beta S}} - \mathbf{1}_{S>0} - \frac{1}{2}\mathbf{1}_{S=0}| = \frac{1}{1+e^{4\beta}}$ ($240$ checks, max error $1.39 \times 10^{-16}$) and explicit thresholds $\beta_0^{(1)}(d), \beta_0^{(2)}(d), \beta_0^{(3)}(d)$ and $R_0(d, k, H)$ verified across $d \in \{3, 4, 5\}$ (e.g., for $d = 3$: $\beta_0^{(1)}(3) = 2.089027$, $\beta_0^{(2)}(3) = 4.178054$, $\beta_0^{(3)}(3) = 5.808178$).
3. **Zero-temperature kinetic Monte Carlo absorption times:**
   - 3D cubes $[L]^3$ ($L = 2, 3, 4, 5$): $\mathbb{E}[\tau_+]/L^2 \in [0.6515, 0.7985]$ (confirming Lifshitz $O(L^2)$ scaling; for $[2]^3$, $q_{75} = 3.8652$ matches exact $t_{\mathrm{mix}}([2]^3, +, \infty) = 3.6866$).
   - 3D slabs $[L]^2 \times [H]$ ($H = 1, 2$, $L = 4, 6, 8$): $\mathbb{E}[\tau_+]/L \in [0.8496, 0.9063]$ ($H=1$) and $[1.5987, 2.0681]$ ($H=2$), confirming ballistic $O(L)$ erosion on fixed-thickness slabs.

---

## 9. Precise Identification of the Remaining Open Obstruction

Theorems 1–5 isolate the exact frontier of `PC-2565` on the full hypercube $[1, L]^d$ ($d \ge 3$):
- The **all-$+$ start** is already temperature-uniform quasi-polynomial (Theorem 2).
- The **low-temperature small-box regime** $L \le c'_d e^{\frac{4\beta}{d+2}}\beta^{-\frac{c}{d+2}}$ is already temperature-uniform polynomial $\tilde{O}(L^2)$ (Theorem 1).
- **All slabs** $[1, L]^{d-k} \times [1, H]^k$ up to polylogarithmic thickness $H(L) = (\log L)^\alpha$ are already temperature-uniform polynomial/quasi-polynomial (Theorems 3–4).
- On the **full cube** $[1, L]^d$ from $\mathbf{-1}$ in the remaining window $\beta_0(d) < \beta \le \frac{d+2}{4}\log L + O_d(\log\log L)$, Theorem 5 achieves temperature-uniform $\exp(C_d L^{d-2}\log(L+2))$ by censoring slabs of thickness $h \asymp \frac{1}{\beta}\log L$ and paying the canonical-path barrier across each $(L^{d-2} \times h)$ slice.

Improving $\exp(C_d L^{d-2}\log(L+2))$ to $\exp((\log L)^C)$ in this window requires controlling the mixing time of a **$(d-1)$-dimensional rigid Ising interface** on a thin slab $[1, L]^{d-1} \times [1, h]$ with mixed $(+, -)$ top/bottom boundary conditions—specifically replacing the canonical-path bound $\exp(O(\beta L^{d-2} h))$ on $S_k$ with a recursive multiscale bound (analogous to Martinelli–Toninelli 2010 / LMST 2013 in $d = 2$, where $L^{d-2} = 1$, or to a finite-temperature analogue of Caputo–Martinelli–Simenhaus–Toninelli 2011 / Lacoin 2013 without losing monotonicity or running into entropic-repulsion bottlenecks of rigid interfaces).

---

## References

1. R. Gheissari and A. Sly, *Rapid phase ordering of Ising dynamics on $\mathbb{Z}^2$*, `arXiv:2605.08052` (May 2026).
2. S. Ganguly and R. Gheissari, *Polynomial mixing for 2D Ising with plus boundary conditions*, `arXiv:2611.31180` (Nov 2026).
3. R. Gheissari and A. Sinclair, *Low-temperature Ising dynamics with random initializations*, STOC 2022 / *Annals of Applied Probability*, `arXiv:2106.11296`.
4. R. Gheissari and E. Lubetzky, *Maximum and shape of interfaces in 3D Ising crystals*, *Comm. Pure Appl. Math.*, `arXiv:1901.04980` (2020).
5. H. Lacoin, *Approximate Lifshitz law for the zero-temperature stochastic Ising model in any dimension*, *Comm. Math. Phys.* **318** (2013), 291–305, `arXiv:1102.3466`.
6. P. Caputo, F. Martinelli, F. Simenhaus, and F. L. Toninelli, *"Zero" temperature stochastic 3D Ising model and dimer covering fluctuations: a first step towards interface mean curvature motion*, *Comm. Pure Appl. Math.* **64** (2011), 778–831, `arXiv:1007.3599`.
7. E. Lubetzky, F. Martinelli, A. Sly, and F. L. Toninelli, *Quasi-polynomial mixing of the 2D stochastic Ising model with "plus" boundary up to criticality*, *J. Eur. Math. Soc.* **15** (2013), 339–386, `arXiv:1012.1271`.
8. F. Martinelli and F. L. Toninelli, *On the mixing time of the 2D stochastic Ising model with "plus" boundary conditions at low temperature*, *Comm. Math. Phys.* **296** (2010), 175–213, `arXiv:0905.3040`.
9. Y. Peres and P. Winkler, *Can extra updates delay mixing?*, *Comm. Math. Phys.* **323** (2013), 1007–1016.
10. R. L. Dobrushin, *Gibbs state describing coexistence of phases for a three-dimensional Ising model*, *Theory Probab. Appl.* **17** (1972), 582–600.
11. J. Bricmont, J. L. Lebowitz, and C.-E. Pfister, *On the surface tension of lattice systems*, *Ann. N.Y. Acad. Sci.* **337** (1980), 214–223; *Non-translation invariant Gibbs states with coexisting phases*, *Comm. Math. Phys.* **66** (1979), 1–20.
12. Z. Chen, R. Gheissari, and E. Lubetzky, *Logarithmic delocalization of low temperature 3D Ising and Potts interfaces above a hard floor*, `arXiv:2409.06079v2` (2025).
