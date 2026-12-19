# Complexity Classification, Quasipolynomial Collapse, and Exact-Kernel Hardness for Relative-Error Betti Number Estimation on Gapped Clique Complexes (PC-9332)

## 1. Problem Formulation and Summary of Results

Let $G = (V, E)$ be an unweighted simple graph on $N = |V|$ vertices, and let $X = \mathrm{Cl}(G)$ be its clique (flag) complex, whose $k$-simplices $X_k$ are the $(k+1)$-cliques of $G$. Fixing an arbitrary vertex ordering, let $C_k(X)$ be the real (or complex) vector space spanned by oriented $k$-simplices, $\partial_k : C_k(X) \to C_{k-1}(X)$ the standard unweighted boundary operator, and
$$\Delta_k(X) = \partial_k^* \partial_k + \partial_{k+1}\partial_{k+1}^*$$
the degree-$k$ combinatorial Hodge Laplacian. By discrete Hodge theory, the ordinary $k$-th Betti number equals $\beta_k(X) = \dim \ker \Delta_k(X)$. We write $\tilde{\beta}_k(X) = \dim \tilde{H}_k(X; \mathbb{R})$ for the reduced Betti number (so $\tilde{\beta}_k = \beta_k$ for all $k \ge 1$, $\tilde{\beta}_0 = \beta_0 - 1$ for nonempty $X$, $\tilde{\beta}_0(\emptyset) = 0$, and $\tilde{\beta}_{-1}(\emptyset) = 1$). For any positive semidefinite operator $A$, let $\lambda_{\min}^+(A) := \min(\mathrm{spec}(A) \setminus \{0\})$ denote its smallest positive eigenvalue (with $\lambda_{\min}^+(0) = +\infty$).

PC-9332 asks about the computational complexity of three nested promise estimation problems:

- **General Gapped Relative-Error Betti Estimation ($\mathsf{GREBE}$):** Given an unweighted simple graph $G$ on $N$ vertices, an integer $0 \le k \le N-1$, and a target relative error $\varepsilon \ge 1/\mathrm{poly}(N)$, under the two-sided promise that $\beta_k(\mathrm{Cl}(G)) \ge 1$ and $\lambda_{\min}^+(\Delta_k(\mathrm{Cl}(G))) / (2N) \ge 1/\mathrm{poly}(N)$, output an estimate $b$ satisfying $|b - \beta_k| \le \varepsilon \beta_k$ with probability at least $2/3$.
- **Simplex-Dense Variant ($\mathsf{GREBE}_{|X_k|}$):** $\mathsf{GREBE}$ with the additional promise $\beta_k(\mathrm{Cl}(G)) \ge |X_k| / \mathrm{poly}(N)$.
- **Ambient-Dense Variant ($\mathsf{GREBE}_{\binom{N}{k+1}}$):** $\mathsf{GREBE}$ with the additional promise $\beta_k(\mathrm{Cl}(G)) \ge \binom{N}{k+1} / \mathrm{poly}(N)$.

Notice that the ambient-dense condition $\beta_k / \binom{N}{k+1} \ge 1/\mathrm{poly}(N)$ is precisely the product of clique density $|X_k|/\binom{N}{k+1} \ge 1/\mathrm{poly}(N)$ and Betti density $\beta_k/|X_k| \ge 1/\mathrm{poly}(N)$, which is the exact regime in which the Lloyd–Garnerone–Zanardi (LGZ) and Berry et al. quantum TDA algorithms estimate $\beta_k$ to relative error in quantum polynomial time.

### Main Results

We establish a sharp three-tier complexity classification separating all three regimes of PC-9332:

| Regime | Density Promise | Sharp Degree Ceiling ($k \ge 1$) | Deterministic Exact Algorithm | Quantum Upper Bound | Proven Hardness / No-Go |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **$\mathsf{GREBE}$** (general) | $\beta_k \ge 1$ | $k \le \lfloor N/2 \rfloor - 1$ (tight: $K_{2,\dots,2}$) | $2^{O(N)}$ | $\notin \mathsf{BQP}$ unless $\mathsf{NP} \subseteq \mathsf{BQP}$ | **$\mathsf{SDQC}_1^{G_2}$-hard, $\mathsf{SDQC}_1^{G_{\mathbb{R}}}$-hard, $\mathsf{BQP}_1^G$-hard ($\forall G \subset \mathbb{Q}(\zeta_{2^k})$), $\mathsf{NP}$-hard, FPRAS-$\#\mathrm{SAT}$-hard** (even at $\varepsilon = 1/20$) |
| **$\mathsf{GREBE}_{|X_k|}$** (simplex-dense) | $\beta_k \ge \frac{|X_k|}{\mathrm{poly}(N)}$ | $k = O(\sqrt{N \log N})$ (tight up to $\sqrt{2}$: $\mathcal{T}_{N,k+1}$) | $\mathsf{DTIME}(2^{O(\sqrt{N}\log^{3/2} N)})$ | $\mathsf{BQP}$ only with $X_k$-sampling oracle | Open for unweighted; explicit barriers rule out joins, disjoint unions, and clique blow-ups of sparse gadgets |
| **$\mathsf{GREBE}_{\binom{N}{k+1}}$** (ambient-dense) | $\beta_k \ge \frac{\binom{N}{k+1}}{\mathrm{poly}(N)}$ | $k = O(\log N)$ (tight: $\mathcal{T}_{N,k+1}$) | **$\mathsf{DTIME}(2^{O(\log^2 N)}) \subset \mathsf{QP}$** | **$\mathsf{BQP}$** (LGZ / Berry et al.) | **NO-GO:** Cannot be $\mathsf{DQC}_1$-hard (nor $\mathsf{BQP}$- or $\mathsf{NP}$-hard) unless $\mathsf{DQC}_1 \subseteq \mathsf{DTIME}(2^{O(\log^2 n)})$ |

Specifically, we prove four main theorems:

1. **Theorem 1 (Complete Conditional Negative Resolution of $\mathsf{GREBE}_{\binom{N}{k+1}}$):** For every unweighted simple graph $G$ on $N$ vertices and every $k \ge 1$, $\beta_k(\mathrm{Cl}(G)) = 0$ if $N < 2(k+1)$, and otherwise
   $$\frac{\beta_k(\mathrm{Cl}(G))}{\binom{N}{k+1}} < \frac{(k+1)!}{(k+1)^{k+1}} < e(k+2)e^{-(k+1)}.$$
   Consequently, $\beta_k \ge \binom{N}{k+1}/p(N)$ for any polynomial $p(N)$ forces $k = O(\log N)$ (or $k=0$), placing **exact** Betti number computation in $\mathsf{DTIME}(2^{O(\log^2 N)})$ with zero error and no spectral-gap promise. Therefore $\mathsf{GREBE}_{\binom{N}{k+1}}$ cannot be $\mathsf{DQC}_1$-hard under polynomial-time reductions unless $\mathsf{DQC}_1 \subseteq \mathsf{DTIME}(2^{O(\log^2 n)})$ (or $\mathsf{BPTIME}(2^{O(\log^2 n)})$ under randomized reductions). We also show $\mathsf{GREBE}_{\binom{N}{k+1}} \in \mathsf{BQP}$ and prove tightness of $k = \Theta(\log N)$ via Turán complexes $\mathcal{T}_{N, k+1}$.
2. **Theorem 2 (Exact Simplex-Density Ceiling and Independent-Set Blow-Up Decomposition for $\mathsf{GREBE}_{|X_k|}$):** For every simple graph $G$ on $N$ vertices and $k \ge 1$ with $|X_k| > 0$,
   $$\frac{\beta_k(\mathrm{Cl}(G))}{|X_k(\mathrm{Cl}(G))|} \le \prod_{j=0}^{k}\left(1 - \frac{k+1-j}{N - 2j}\right) \le \exp\!\left(-\frac{(k+1)(k+2)}{2N}\right),$$
   with exact equality in the product bound on every cross-polytope $K_{2,\dots,2}$. Thus $\beta_k \ge |X_k|/p(N)$ forces $k = O(\sqrt{N\log N})$ (tight up to $\sqrt{2}$ on Turán graphs $\mathcal{T}_{N, k+1}$) and yields an exact deterministic $2^{O(\sqrt{N}\log^{3/2} N)}$ algorithm. We further prove three structural barriers showing why joins, disjoint unions, and Hayakawa's clique blow-up cannot turn sparse clique-gadget constructions into $\mathsf{GREBE}_{|X_k|}$ instances, and establish the exact unitary spectral decomposition of the independent-set blow-up $H[\overline{K_m}]$.
3. **Theorem 3 (Unconditional $\mathsf{SDQC}_1^{G_2}$, $\mathsf{SDQC}_1^{G_{\mathbb{R}}}$, $\mathsf{BQP}_1^G$, $\mathsf{NP}$, and FPRAS-$\#\mathrm{SAT}$ Hardness of General $\mathsf{GREBE}$):** Combining a 1-bit unconstrained padding with Cheng Xin's finite-certificate degenerate-kernel transfer theorem (`arXiv:2610.00075`) and Hayakawa's unweighted common-copy blow-up (`arXiv:2608.02726`), we prove that general $\mathsf{GREBE}$ (even at constant relative error $\varepsilon = 1/20$) is hard under deterministic polynomial-time many-one reductions for $\mathsf{SDQC}_1^{G_2}$, $\mathsf{SDQC}_1^{G_{\mathbb{R}}}$ ($G_2 = \{X, \mathrm{CNOT}, \mathrm{Toffoli}, H\otimes H\}$, $G_{\mathbb{R}} = \{X, \mathrm{CNOT}, \mathrm{Toffoli}, H\}$), $\mathsf{BQP}_1^G$ for every finite cyclotomic gate set $G \subset \mathbb{Q}(\zeta_{2^k})$, $\mathsf{NP}$, and relative-error $\#\mathrm{SAT}$. As a bonus corollary, the same argument resolves Conjecture 1 of Lowe–Kim–Bondesan–Hayakawa (`arXiv:2607.03278`) for $G_2$ and $G_{\mathbb{R}}$, strictly strengthening `arXiv:2610.00075`.
4. **Theorem 4 (Exact Relativization and Two-Sided Gap Obstructions Between $\mathsf{SDQC}_1^{G_2}$ and Full $\mathsf{DQC}_1$):** By Theorem 3, $\mathsf{GREBE}$ is $\mathsf{DQC}_1$-hard if $\mathsf{DQC}_1 \subseteq \mathsf{SDQC}_1^{G_2}$ (or $\mathsf{DQC}_1 \subseteq \mathsf{GappedQMA}_1^{G_2}$). We prove two obstructions pinning down why bridging $\mathsf{SDQC}_1^{G_2}$ to full $\mathsf{DQC}_1$ is fundamentally non-trivial: (a) there exists a controlled-unitary oracle $O_\theta = \mathrm{c\text{-}}(e^{i\theta} I)$ relative to which $\mathsf{DQC}_1^O \not\subseteq \mathsf{QMA}_1^O$, ruling out all black-box/relativizing exact-kernel reductions; and (b) the non-relativizing $\mathsf{QMA} = \mathsf{QMA}_1$ construction of Liu–Vidick (`arXiv:2609.15926`), even specialized to $w = 0$ ($\mathsf{BQP}$), produces strictly positive adjacent-label eigenvalues $|K(m^* \pm 1)|^2 = (1-p_x)^{2d}/4^{k+1} \le 2^{-2hd-6}$, violating the two-sided $1/\mathrm{poly}(N)$ spectral gap promise of PC-9332 (while any polynomial-size exact-label gap enforcement would imply $\mathsf{PP} \subseteq \mathsf{QCMA}$).

---

## 2. Quasipolynomial-Time Collapse of $\mathsf{GREBE}_{\binom{N}{k+1}}$ (Proof of Theorem 1)

### 2.1 Self-Contained Flag-Complex Turán Upper Bound

We first record the standard Mayer–Vietoris vertex-deletion inequality and give a completely self-contained proof of the Turán upper bound on $\beta_k(\mathrm{Cl}(G))$ (cf. Kozlov 1997; Adamaszek 2014; Beers–Botnan 2025, `arXiv:2502.21294`).

**Lemma 2.1 (Vertex-deletion inequality).** For any finite simplicial complex $X$, any vertex $v \in V(X)$, and any integer $k \ge 0$,
$$\tilde{\beta}_k(X) \le \tilde{\beta}_k(X - v) + \tilde{\beta}_{k-1}(\mathrm{lk}_X(v)).$$

*Proof.* Decompose $X = (X - v) \cup \mathrm{st}_X(v)$, whose intersection is $\mathrm{lk}_X(v)$. Since $\mathrm{st}_X(v)$ is a cone with apex $v$, $\tilde{H}_j(\mathrm{st}_X(v); \mathbb{R}) = 0$ for all $j \ge -1$. The reduced Mayer–Vietoris exact sequence
$$\cdots \to \tilde{H}_k(X - v) \oplus 0 \to \tilde{H}_k(X) \to \tilde{H}_{k-1}(\mathrm{lk}_X(v)) \to \cdots$$
immediately yields $\dim \tilde{H}_k(X) \le \dim \tilde{H}_k(X - v) + \dim \tilde{H}_{k-1}(\mathrm{lk}_X(v))$. $\square$

**Proposition 2.2 (Flag-complex Betti bound).** For every unweighted simple graph $G$ on $N \ge 1$ vertices and every integer $k \ge 0$,
$$\tilde{\beta}_k(\mathrm{Cl}(G)) \le \begin{cases} 0, & \text{if } k \ge 1 \text{ and } N < 2(k+1), \\ \left(\dfrac{N}{k+1} - 1\right)^{k+1}, & \text{otherwise.} \end{cases}$$

*Proof.* We induct on $k \ge 0$ (and for fixed $k$, simultaneously over all $N \ge 1$).
For $k = 0$, a graph $G$ on $N \ge 1$ vertices has $c(G) \le N$ connected components, so $\tilde{\beta}_0(\mathrm{Cl}(G)) = c(G) - 1 \le N - 1 = (N/1 - 1)^1$.

Now let $k \ge 1$ and assume the claim holds for $k - 1$ and all vertex counts $N' \ge 1$ (noting that for $N' = 0$, $\tilde{\beta}_{k-1}(\emptyset) = 0$ since $k - 1 \ge 0$). Let $\overline{G}$ be the complement graph of $G$, and pick a vertex $v \in V(G)$ of minimum degree $d = \deg_{\overline{G}}(v)$ in $\overline{G}$.

- If $d = 0$, then $v$ is adjacent to every other vertex of $G$, so $\mathrm{Cl}(G)$ is a cone with apex $v$ and $\tilde{\beta}_k(\mathrm{Cl}(G)) = 0$.
- If $d \ge 1$, let $u_1, \dots, u_d$ be the non-neighbors of $v$ in $G$. Set $G_0 = G$ and $G_i = G - \{u_1, \dots, u_i\}$ for $1 \le i \le d$. In $G_d$, $v$ is adjacent to every other vertex, so $\mathrm{Cl}(G_d)$ is a cone and $\tilde{\beta}_k(\mathrm{Cl}(G_d)) = 0$. Applying Lemma 2.1 successively to $u_1, \dots, u_d$ gives
  $$\tilde{\beta}_k(\mathrm{Cl}(G)) \le \sum_{i=0}^{d-1} \tilde{\beta}_{k-1}\!\left(\mathrm{lk}_{\mathrm{Cl}(G_i)}(u_{i+1})\right).$$
  Because $\mathrm{Cl}(G_i)$ is a flag complex, $\mathrm{lk}_{\mathrm{Cl}(G_i)}(u_{i+1}) = \mathrm{Cl}(G_i[N_{G_i}(u_{i+1})])$. By minimality of $d$, every vertex $u_{i+1}$ has $\deg_{\overline{G}}(u_{i+1}) \ge d$, so $|N_{G_i}(u_{i+1})| \le |N_G(u_{i+1})| = N - 1 - \deg_{\overline{G}}(u_{i+1}) \le N - 1 - d =: N'$.
  - If $k = 1$ and $N' \le 1$, then every graph on $\le 1$ vertex has $\tilde{\beta}_0 = 0$, so $\tilde{\beta}_1(\mathrm{Cl}(G)) = 0$.
  - If $k \ge 2$ and $N' < 2k$, then by the induction hypothesis every summand vanishes, so $\tilde{\beta}_k(\mathrm{Cl}(G)) = 0$.
  - Note that if $N < 2(k+1)$, then $N' = N - 1 - d \le N - 2 < 2k$ (since $d \ge 1$), so one of the two cases above applies and $\tilde{\beta}_k(\mathrm{Cl}(G)) = 0$.
  - Otherwise $N' \ge 2k$ (for $k=1$, $N' \ge 2$), whence $N = N' + d + 1 \ge 2k + 2 = 2(k+1)$. By the induction hypothesis, each of the $d$ summands is at most $(N'/k - 1)^k$, giving
    $$\tilde{\beta}_k(\mathrm{Cl}(G)) \le d \cdot \left(\frac{N - 1 - d}{k} - 1\right)^k.$$
    Applying the AM–GM inequality to the $k+1$ positive numbers $a_0 = d$ and $a_1 = \dots = a_k = \frac{N - 1 - d}{k} - 1$, whose sum is $a_0 + k a_1 = N - (k+1)$, yields
    $$\tilde{\beta}_k(\mathrm{Cl}(G)) \le \left(\frac{N - (k+1)}{k+1}\right)^{k+1} = \left(\frac{N}{k+1} - 1\right)^{k+1}. \quad \square$$

### 2.2 Proof of Theorem 1

**Theorem 1 (Ambient-dense collapse and no-go).**
1. *(Exact ratio bound.)* For every unweighted simple graph $G$ on $N$ vertices and every integer $k \ge 1$: if $N < 2(k+1)$ then $\beta_k(\mathrm{Cl}(G)) = 0$; if $N \ge 2(k+1)$, then setting $m = k + 1$,
   $$\frac{\beta_k(\mathrm{Cl}(G))}{\binom{N}{k+1}} < \frac{m!}{m^m} < e(m+1)\, e^{-m}.$$
2. *(Logarithmic degree ceiling.)* If $\beta_k(\mathrm{Cl}(G)) \ge \binom{N}{k+1} / p(N)$ for a polynomial $p(N) \ge 1$ and $k \ge 1$, then
   $$k + 1 \le 2 \ln\!\bigl(e\, p(N)\bigr) + 2 = O(\log N).$$
3. *(Exact deterministic quasipolynomial-time algorithm.)* Restricted to instances $(G, k)$ with $\beta_k(\mathrm{Cl}(G)) \ge \binom{N}{k+1}/p(N)$ (for any fixed polynomial $p(N) = C N^c$), the **exact** integer value $\beta_k(\mathrm{Cl}(G))$ is computable deterministically in time $2^{O(\log^2 N)}$, with zero approximation error and without any spectral-gap promise.
4. *(Conditional no-go for $\mathsf{DQC}_1$-hardness.)* $\mathsf{GREBE}_{\binom{N}{k+1}}$ is not $\mathsf{DQC}_1$-hard (nor $\mathsf{BQP}$-hard, nor $\mathsf{NP}$-hard) under polynomial-time Turing reductions unless $\mathsf{DQC}_1 \subseteq \mathsf{DTIME}(2^{O(\log^2 n)})$ (or $\mathsf{BPTIME}(2^{O(\log^2 n)})$ under randomized reductions).
5. *(Quantum upper bound and tightness.)* $\mathsf{GREBE}_{\binom{N}{k+1}} \in \mathsf{BQP}$, and the degree ceiling $k = \Theta(\log N)$ is tight: for any $c > 0$, Turán graphs $\mathcal{T}_{N, k+1}$ with $k + 1 = \lfloor c \ln N \rfloor$ satisfy both $\beta_k / \binom{N}{k+1} = \Omega(\sqrt{\ln N}\, N^{-c})$ and $\lambda_{\min}^+(\Delta_k)/(2N) = \lfloor N/(k+1)\rfloor / (2N) = \Omega(1/\log N)$.

*Proof.*
**(1)** For $k \ge 1$, $\beta_k = \tilde{\beta}_k$. If $N < 2m$, Proposition 2.2 gives $\beta_k = 0$. If $N \ge 2m$, then $N - m > 0$ and for every $0 \le j \le m - 1$ we have $N - j > N - m > 0$, so
$$\binom{N}{m} = \frac{1}{m!}\prod_{j=0}^{m-1}(N - j) > \frac{(N - m)^m}{m!}.$$
Combining with Proposition 2.2, $\beta_k(\mathrm{Cl}(G)) \le (N/m - 1)^m = (N - m)^m / m^m$, yields the strict inequality
$$\frac{\beta_k(\mathrm{Cl}(G))}{\binom{N}{m}} < \frac{(N - m)^m / m^m}{(N - m)^m / m!} = \frac{m!}{m^m}.$$
For the elementary upper bound, since $\ln x$ is strictly increasing on $[1, \infty)$,
$$\ln(m!) = \sum_{j=1}^m \ln j < \int_1^{m+1} \ln x\, dx = (m+1)\ln(m+1) - m,$$
so $m! < (m+1)^{m+1} e^{-m}$ and hence
$$\frac{m!}{m^m} < (m+1)\left(1 + \frac{1}{m}\right)^m e^{-m} < e(m+1)e^{-m}.$$
(Robbins' sharpening gives the tighter constant $m!/m^m \le \sqrt{2\pi m}\, e^{1/(12m)} e^{-m}$.)

**(2)** From $1/p(N) \le \beta_k / \binom{N}{m} < e(m+1)e^{-m}$ we obtain $m - \ln(m+1) < \ln(e\, p(N))$. Since $e^{m/2 + 1} = e \cdot e^{m/2} \ge e(1 + m/2) > m + 1$ for all $m \ge 1$, we have $\ln(m+1) < \frac{m}{2} + 1$, whence $\frac{m}{2} - 1 < \ln(e\, p(N))$ and therefore $m = k + 1 \le 2\ln(e\, p(N)) + 2 = O(\log N)$.

**(3)** If $k = 0$, BFS/DFS computes $\beta_0(\mathrm{Cl}(G))$ (the number of connected components of $G$) in $O(N^2)$ time. If $k \ge 1$, part (2) gives $k + 1 = O(c \log N)$, so the total number of simplices in degrees $k - 1, k, k + 1$ satisfies
$$M := |X_{k-1}| + |X_k| + |X_{k+1}| \le \binom{N}{k} + \binom{N}{k+1} + \binom{N}{k+2} \le 3 N^{k+2} = 2^{O(\log^2 N)}.$$
Simple backtracking enumerates $X_{k-1}, X_k, X_{k+1}$ and constructs the integer boundary matrices $\partial_k \in \{-1, 0, 1\}^{|X_{k-1}| \times |X_k|}$ and $\partial_{k+1} \in \{-1, 0, 1\}^{|X_k| \times |X_{k+1}|}$ in time $O(N^{k+2} k^2) = 2^{O(\log^2 N)}$. By Bareiss's exact fraction-free Gaussian elimination algorithm (1968), every intermediate integer pivot is an exact minor of $\partial_k$ (or $\partial_{k+1}$). Since each column has at most $k+2$ nonzero entries in $\{-1, 1\}$, Hadamard's inequality bounds every $r \times r$ minor in magnitude by $(k+2)^{r/2} \le N^{M/2}$, i.e., bit-length $O(M \log N)$. Hence exact rational ranks $\mathrm{rank}_{\mathbb{Q}}(\partial_k)$ and $\mathrm{rank}_{\mathbb{Q}}(\partial_{k+1})$ are computed deterministically in $O(M^3 \cdot (M \log N)^2) = 2^{O(\log^2 N)}$ bit operations, yielding the exact Betti number $\beta_k = |X_k| - \mathrm{rank}_{\mathbb{Q}}(\partial_k) - \mathrm{rank}_{\mathbb{Q}}(\partial_{k+1})$.

**(4)** Suppose a deterministic polynomial-time Turing reduction maps any size-$n$ instance of a problem $L \in \mathsf{DQC}_1$ to polynomially many queries $(G_i, k_i, \varepsilon_i)$ to $\mathsf{GREBE}_{\binom{N}{k+1}}$, each on $N_i \le n^a$ vertices. Answering each query exactly via part (3) takes deterministic time $2^{O(\log^2(n^a))} = 2^{O(\log^2 n)}$, yielding $L \in \mathsf{DTIME}(2^{O(\log^2 n)})$. Under randomized reductions, the same simulation places $\mathsf{DQC}_1 \subseteq \mathsf{BPTIME}(2^{O(\log^2 n)})$.

**(5)** For $\mathsf{BQP}$ containment, define $H_k = P_{\mathrm{clique}} \frac{\Delta_k}{2N} P_{\mathrm{clique}} + (I - P_{\mathrm{clique}})$ acting on the $\binom{N}{k+1}$-dimensional Hilbert space of $(k+1)$-subsets of $[N]$, where $P_{\mathrm{clique}}$ projects onto $X_k$ (checkable in $O(k^2)$ reversible gates). Then $\ker(H_k) = \ker(\Delta_k)$ has dimension $\beta_k$, $\|H_k\| \le 1$, and $\lambda_{\min}^+(H_k) \ge \min(\gamma, 1) \ge 1/\mathrm{poly}(N)$. Since $\Delta_k/(2N)$ is $O(N^2)$-sparse and row-computable in $\mathrm{poly}(N)$ time, quantum phase estimation (or QSVT zero-projector) with precision $\gamma/2$ on a classically sampled uniformly random $(k+1)$-subset accepts with probability $p = \beta_k / \binom{N}{k+1} \ge 1/\mathrm{poly}(N)$. Repeating $O(p^{-2} \varepsilon^{-2}) = \mathrm{poly}(N)$ times estimates $p$ to additive error $\varepsilon p$, hence $\beta_k = p \binom{N}{k+1}$ to relative error $\varepsilon$, in $\mathsf{BQP}$.

For tightness, take $m = k + 1 = \lfloor c \ln N \rfloor$ and $q = \lfloor N/m \rfloor$ with $N' = qm$. The Turán graph $\mathcal{T}_{N', m}$ is the $m$-fold join $\overline{K_q} * \cdots * \overline{K_q}$. Each factor $\overline{K_q}$ has $\tilde{\beta}_0 = q - 1$ and $\tilde{\Delta}_0(\overline{K_q})$ has spectrum $\{0^{(q-1)}, q^{(1)}\}$. By the exact Künneth and Kronecker-sum Laplacian theorem for joins,
$$\beta_{m-1}(\mathrm{Cl}(\mathcal{T}_{N', m})) = (q - 1)^m, \qquad \mathrm{spec}\!\left(\Delta_{m-1}(\mathrm{Cl}(\mathcal{T}_{N', m}))\right) = \left\{\, r q \text{ with mult. } \binom{m}{r}(q-1)^{m-r} : 0 \le r \le m \,\right\},$$
so $\lambda_{\min}^+(\Delta_{m-1})/(2N') = q/(2qm) = \frac{1}{2m} = \Omega(1/\log N')$. Moreover,
$$\frac{\beta_{m-1}}{\binom{N'}{m}} = \frac{m!}{m^m}\prod_{j=0}^{m-1}\frac{N' - m}{N' - j} \ge \sqrt{2\pi m}\, e^{-m}\left(1 - \frac{m}{N'}\right)^m = \Omega\!\left(\sqrt{\ln N'}\, (N')^{-c}\right),$$
since $(1 - m/N')^m = 1 - O((\ln N')^2/N') \to 1$. $\square$

---

## 3. Simplex-Density Ceiling and Structural Barriers for $\mathsf{GREBE}_{|X_k|}$ (Proof of Theorem 2)

### 3.1 Exact Upper Bound on $\beta_k(\mathrm{Cl}(G)) / |X_k(\mathrm{Cl}(G))|$

Unlike $\mathsf{GREBE}_{\binom{N}{k+1}}$, the simplex-dense condition $\beta_k \ge |X_k|/\mathrm{poly}(N)$ does **not** collapse $k$ to $O(\log N)$. Nevertheless, flag structure still imposes a tight $O(\sqrt{N\log N})$ degree ceiling—in stark contrast to general (non-flag) simplicial complexes, where the $k$-skeleton of the $(N-1)$-simplex satisfies $\beta_k/|X_k| = 1 - (k+1)/N = \Omega(1)$ even at $k = N/2$.

**Theorem 2 (Exact simplex-density bound and sub-exponential exact algorithm).**
1. *(Sharp product and exponential bounds.)* For every integer $k \ge 0$, every $N \ge 2(k+1)$, and every unweighted simple graph $G$ on $n \le N$ vertices,
   $$\tilde{\beta}_k(\mathrm{Cl}(G)) \le |X_k(\mathrm{Cl}(G))| \cdot \prod_{j=0}^{k}\left(1 - \frac{k+1-j}{N - 2j}\right) \le |X_k(\mathrm{Cl}(G))| \cdot \exp\!\left(-\frac{(k+1)(k+2)}{2N}\right).$$
   For every $k \ge 1$, the first inequality holds with **exact equality** on the $(k+1)$-dimensional cross-polytope $K_{2,2,\dots,2}$ ($N = 2(k+1)$, where $\beta_k/|X_k| = 2^{-(k+1)}$).
2. *(Tight $O(\sqrt{N\log N})$ degree ceiling.)* If $k \ge 1$ and $\beta_k(\mathrm{Cl}(G)) \ge |X_k(\mathrm{Cl}(G))| / p(N)$ for a polynomial $p(N) \ge 1$, then
   $$k + 1 \le \sqrt{2 N \ln p(N)} = O\!\left(\sqrt{N \log N}\right).$$
   This bound is tight up to the factor $\sqrt{2}$: for $r = \lfloor \sqrt{N \ln p(N)} \rfloor$ and $q = \lfloor N/r \rfloor$, the Turán graph $\mathcal{T}_{qr, r}$ achieves $\beta_{r-1}/|X_{r-1}| = (1 - 1/q)^r \approx \exp(-r^2/(qr)) \ge 1/p(N)$ with scaled gap $\frac{1}{2r} = \Omega((N\log N)^{-1/2})$; at $r = \lfloor \sqrt{N}\rfloor$, it achieves constant density $\beta_{r-1}/|X_{r-1}| \ge e^{-1}$ with $|X_{r-1}| = N^{\Theta(\sqrt{N})}$.
3. *(Exact sub-exponential deterministic algorithm.)* On instances of $\mathsf{GREBE}_{|X_k|}$, exact computation of $\beta_k(\mathrm{Cl}(G))$ via Bareiss elimination runs in deterministic sub-exponential time $2^{O(\sqrt{N}\log^{3/2} N)} = 2^{o(N)}$.

*Proof.*
**(1)** We prove the product inequality by induction on $k \ge 0$.
- *Base case $k = 0$:* Let $N \ge 2$ and $|V(G)| = n \le N$. If $n = 0$, $\tilde{\beta}_0(\emptyset) = 0 = |X_0(\emptyset)|$. If $n \ge 1$, then $\tilde{\beta}_0(\mathrm{Cl}(G)) = c(G) - 1 \le n - 1 = n(1 - 1/n) \le |X_0(\mathrm{Cl}(G))| (1 - 1/N)$ since $n \le N$.
- *Inductive step ($k - 1 \implies k$, for $k \ge 1$):* Let $N \ge 2(k+1)$ and $|V(G)| = n \le N$. If $|X_k(G)| = 0$, then $\tilde{\beta}_k(\mathrm{Cl}(G)) = 0$ and the bound is trivial. Suppose $|X_k(G)| > 0$. By double counting incident pairs $(v, \sigma)$ with $v \in \sigma \in X_k(G)$,
  $$\sum_{v \in V(G)} |X_{k-1}(\mathrm{lk}_{\mathrm{Cl}(G)}(v))| = (k+1) |X_k(G)|.$$
  Hence there exists a vertex $v \in V(G)$ such that
  $$|X_{k-1}(\mathrm{lk}_{\mathrm{Cl}(G)}(v))| \ge \frac{k+1}{n} |X_k(G)| \ge \frac{k+1}{N} |X_k(G)|.$$
  Let $U(v) = \{u_1, \dots, u_d\} = V(G) \setminus N_G[v]$ be the non-neighbors of $v$, and define $G_0 = G$ and $G_i = G - \{u_1, \dots, u_i\}$ for $1 \le i \le d$. As in Proposition 2.2, $\mathrm{Cl}(G_d)$ is a cone with apex $v$, so $\tilde{\beta}_k(\mathrm{Cl}(G_d)) = 0$, and Lemma 2.1 gives
  $$\tilde{\beta}_k(\mathrm{Cl}(G)) \le \sum_{i=0}^{d-1} \tilde{\beta}_{k-1}(\mathrm{Cl}(H_i)), \qquad H_i := G_i[N_{G_i}(u_{i+1})].$$
  Simultaneously, partitioning $X_k(G_i)$ into $k$-simplices omitting $u_{i+1}$ (which lie in $X_k(G_{i+1})$) and those containing $u_{i+1}$ (which biject onto $X_{k-1}(H_i)$) yields the exact identity
  $$|X_k(G)| = |X_k(G_d)| + \sum_{i=0}^{d-1} |X_{k-1}(H_i)|.$$
  Crucially, **every** $k$-simplex $\sigma \in X_k(G)$ containing $v$ is a clique containing $v$, hence contains no non-neighbor of $v$, so $\sigma \in X_k(G_d)$. Therefore $|X_k(G_d)| \ge |X_{k-1}(\mathrm{lk}_{\mathrm{Cl}(G)}(v))| \ge \frac{k+1}{N}|X_k(G)|$, which implies
  $$\sum_{i=0}^{d-1} |X_{k-1}(H_i)| = |X_k(G)| - |X_k(G_d)| \le \left(1 - \frac{k+1}{N}\right) |X_k(G)|.$$
  Furthermore, for each $0 \le i \le d - 1$, neither $u_{i+1}$ nor $v$ belongs to $V(H_i)$ (since $G$ is simple and $u_{i+1} \notin N_G[v]$), so $|V(H_i)| \le n - 2 \le N - 2$. Since $N - 2 \ge 2k$, the induction hypothesis at $(N - 2, k - 1)$ applies to every $H_i$:
  $$\tilde{\beta}_{k-1}(\mathrm{Cl}(H_i)) \le |X_{k-1}(H_i)| \cdot \prod_{r=0}^{k-1}\left(1 - \frac{k - r}{(N-2) - 2r}\right) = |X_{k-1}(H_i)| \cdot \prod_{j=1}^{k}\left(1 - \frac{k+1-j}{N - 2j}\right).$$
  Summing over $i = 0, \dots, d - 1$ gives
  $$\tilde{\beta}_k(\mathrm{Cl}(G)) \le \left(1 - \frac{k+1}{N}\right)|X_k(G)| \cdot \prod_{j=1}^{k}\left(1 - \frac{k+1-j}{N - 2j}\right) = |X_k(G)| \cdot \prod_{j=0}^{k}\left(1 - \frac{k+1-j}{N - 2j}\right).$$
  Finally, using $N - 2j \le N$ and $1 - x \le e^{-x}$,
  $$\prod_{j=0}^{k}\left(1 - \frac{k+1-j}{N - 2j}\right) \le \exp\!\left(-\frac{1}{N}\sum_{j=0}^{k}(k+1-j)\right) = \exp\!\left(-\frac{(k+1)(k+2)}{2N}\right).$$
  On $K_{2,\dots,2}$ with $N = 2(k+1)$, every factor in the product equals $1 - \frac{k+1-j}{2(k+1-j)} = \frac{1}{2}$, giving $2^{-(k+1)} = 1 / 2^{k+1} = \beta_k / |X_k|$.

**(2) & (3)** If $\beta_k / |X_k| \ge 1/p(N)$, then $(k+1)^2 < (k+1)(k+2) \le 2 N \ln p(N)$, so $k+1 \le \sqrt{2N\ln p(N)} = O(\sqrt{N\log N})$. Consequently $M = |X_{k-1}| + |X_k| + |X_{k+1}| \le 3 N^{k+2} = 2^{O(\sqrt{N}\log^{3/2} N)}$, and Bareiss elimination computes $\beta_k$ exactly in deterministic time $\mathrm{poly}(M) = 2^{O(\sqrt{N}\log^{3/2} N)}$. $\square$

### 3.2 Structural Barriers Against Boosting Existing Unweighted Clique Gadgets to $\mathsf{GREBE}_{|X_k|}$

Because $k = \Theta(\sqrt{N})$ still allows $N = n^2$ vertices to host $k = n$ factors and $2^{\Theta(n \log n)}$ simplices, Theorem 2 does **not** rule out a polynomial-time reduction to $\mathsf{GREBE}_{|X_k|}$ by a complexity collapse. However, three concrete algebraic obstructions explain why **no** existing unweighted clique-gadget construction achieves $\beta_k \ge |X_k|/\mathrm{poly}(N)$:

1. **Simplicial-join density monotonicity:** For any two simple graphs $G_1, G_2$ with $X = \mathrm{Cl}(G_1)$, $Y = \mathrm{Cl}(G_2)$ having reduced homology concentrated in degrees $d$ and $r$ respectively, Künneth gives $\beta_{d+r+1}(X * Y) = \beta_d(X)\beta_r(Y)$, while $|(X * Y)_{d+r+1}| = \sum_{p+q=d+r} |X_p| |Y_q| \ge |X_d| |Y_r|$. Thus
   $$\frac{\beta_{d+r+1}(X * Y)}{|(X * Y)_{d+r+1}|} \le \frac{\beta_d(X)}{|X_d|} \cdot \frac{\beta_r(Y)}{|Y_r|} \le \frac{\beta_d(X)}{|X_d|}.$$
   Joining can never increase the Betti-to-simplex density.
2. **Disjoint-union relative-separation barrier:** If $G' = G \sqcup H$, then $\beta_k(G') = \beta_k(G) + \beta_k(H)$ and $|X_k(G')| = |X_k(G)| + |X_k(H)|$. Achieving both $\beta_k(G') \ge |X_k(G')|/\mathrm{poly}(N)$ and a $1/\mathrm{poly}(N)$ relative separation between YES and NO instances $G_{\mathrm{yes}}, G_{\mathrm{no}}$ requires $\beta_k(H) \ge |X_k(G)|/\mathrm{poly}(N)$ and simultaneously $|\beta_k(G_{\mathrm{yes}}) - \beta_k(G_{\mathrm{no}})| \ge \beta_k(H)/\mathrm{poly}(N)$, which forces $|\beta_k(G_{\mathrm{yes}}) - \beta_k(G_{\mathrm{no}})| \ge |X_k(G)|/\mathrm{poly}(N)$ already before taking the disjoint union.
3. **Hayakawa's common-copy clique blow-up suppression:** In the unweighted reductions of Hayakawa (`arXiv:2608.02726`) and Cheng Xin (`arXiv:2610.00075`), each register vertex is blown up into a clique of $F = \lambda^{-2} = \mathrm{poly}(N)$ copies. This preserves $\beta_d$ identically while multiplying $|X_d|$ by at least $F^{d+1} = (\mathrm{poly}(N))^{\Omega(d)}$ (on top of the $(2/8)^n = 4^{-n}$ register-density loss of $n$ bowtie qubits and $(T+1)/2^T$ unary-clock loss), crushing $\beta_d/|X_d|$ super-exponentially.

### 3.3 Exact Spectral Decomposition of the Independent-Set Blow-Up $H[\overline{K_m}]$

By contrast, replacing each vertex of a graph $H$ by an **independent set** $\overline{K_m}$ (the lexicographic product $G = H[\overline{K_m}]$ on $N = m|V(H)|$ vertices, where $(u,a) \sim (v,b) \iff u \sim v$ in $H$) *preserves* $\beta_k/|X_k| = \Omega(1)$ on $(k+2)$-clique-free graphs with $m = \Omega(k)$. We record its exact Hodge-Laplacian decomposition, which clarifies the spectral obstacle to turning $H[\overline{K_m}]$ into a hardness reduction for $\mathsf{GREBE}_{|X_k|}$:

**Proposition 3.1 (Exact spectrum of independent-set blow-ups).** For any simple graph $H$, integer $m \ge 2$, and degree $k \ge 0$, letting $G = H[\overline{K_m}]$, the degree-$k$ combinatorial Laplacian satisfies the exact unitary equivalence
$$\Delta_k(\mathrm{Cl}(G)) \;\cong\; m \cdot \Delta_k(\mathrm{Cl}(H)) \;\oplus\; \bigoplus_{\substack{S \in \mathrm{Cl}(H) \\ 1 \le |S| \le k+1}} I_{(m-1)^{|S|}} \otimes \Bigl(m \cdot \tilde{\Delta}_{k - |S|}\!\left(\mathrm{lk}_{\mathrm{Cl}(H)}(S)\right)\Bigr),$$
where $\tilde{\Delta}_{-1}(\mathrm{lk}(S))$ acts on $\tilde{C}_{-1}(\mathrm{lk}(S)) = \mathbb{R}$ as multiplication by $|V(\mathrm{lk}_{\mathrm{Cl}(H)}(S))|$. Consequently,
$$\beta_k(\mathrm{Cl}(G)) = \beta_k(\mathrm{Cl}(H)) + \sum_{\substack{S \in \mathrm{Cl}(H) \\ 1 \le |S| \le k+1}} (m-1)^{|S|}\, \tilde{\beta}_{k - |S|}\!\left(\mathrm{lk}_{\mathrm{Cl}(H)}(S)\right).$$

*Proof.* Since each fiber $\{v\} \times [m]$ is an independent set, every $k$-simplex of $G$ projects bijectively onto a $k$-simplex $\sigma \in X_k(H)$ with fiber labels in $[m]^{k+1}$, so $C_k(\mathrm{Cl}(G)) = \bigoplus_{\sigma \in X_k(H)} (\mathbb{R}^m)^{\otimes (k+1)}$. Decompose $\mathbb{R}^m = \mathbb{R}\mathbf{1}_m \oplus W$ orthogonally, where $\mathbf{1}_m = m^{-1/2}\sum_{a=1}^m e_a$ and $W = \mathbf{1}_m^\perp$ ($\dim W = m - 1$). Expanding $(\mathbb{R}^m)^{\otimes (k+1)}$ according to the subset $S \subseteq \sigma$ of vertices carrying vectors in $W$ yields an orthogonal decomposition of $C_*(\mathrm{Cl}(G))$ indexed by cliques $S \in \mathrm{Cl}(H)$:
$$C_k(\mathrm{Cl}(G)) = \bigoplus_{\substack{S \in \mathrm{Cl}(H) \\ 0 \le |S| \le k+1}} \left(\bigotimes_{v \in S} W_v\right) \otimes \tilde{C}_{k - |S|}\!\left(\mathrm{lk}_{\mathrm{Cl}(H)}(S)\right)$$
(with unaugmented $C_k(\mathrm{Cl}(H))$ for $S = \emptyset$). Applying $\partial_k^G$ to a pure tensor with $w_v \in W_v$ for $v \in S$ and $\mathbf{1}_v$ for $v \in \sigma \setminus S$: deleting any $v \in S$ sums the coordinates of $w_v \in \mathbf{1}_m^\perp$ and vanishes identically, whereas deleting $v \in \sigma \setminus S$ yields $\sum_{a=1}^m m^{-1/2} = \sqrt{m}$. Thus $\partial^G$ preserves $S$ and acts on each summand $S$ as $I_{(m-1)^{|S|}} \otimes (\sqrt{m}\, \tilde{\partial}^{\mathrm{lk}(S)})$ (and $\sqrt{m}\, \partial^H$ for $S = \emptyset$). Squaring yields the stated unitary equivalence and Betti formula. $\square$

In particular, when $X_{k+1}(H) = \emptyset$, the $|S| = k+1$ sector yields $(m-1)^{k+1}|X_k(H)| = (1 - 1/m)^{k+1}|X_k(G)|$ zero modes—forcing $\beta_k/|X_k| = \Omega(1)$ for $m = k + 2$—while encoding the `#P`-hard count $|X_k(H)|$. However, ensuring $\lambda_{\min}^+(\Delta_k(\mathrm{Cl}(G))) \ge 1/\mathrm{poly}(N)$ requires **every** link Laplacian $\tilde{\Delta}_{k-|S|}(\mathrm{lk}_H(S))$ ($0 \le |S| \le k$) to be simultaneously $1/\mathrm{poly}(N)$-gapped, which fails on standard CSP/3-SAT multipartite encodings whose residual solution spaces can contain exponentially long paths of adjacent simplices.

---

## 4. Unconditional Hardness of General $\mathsf{GREBE}$ (Proof of Theorem 3)

We now address the main problem $\mathsf{GREBE}$ (unweighted simple graph $G$ on $N$ vertices, $\beta_k \ge 1$, two-sided scaled spectral gap $\lambda_{\min}^+(\Delta_k)/(2N) \ge 1/\mathrm{poly}(N)$, relative error $\varepsilon = 1/\mathrm{poly}(N)$). We show that $\mathsf{GREBE}$ is unconditionally hard—already at constant relative error $\varepsilon = 1/20$—for $\mathsf{SDQC}_1^{G_2}$, $\mathsf{SDQC}_1^{G_{\mathbb{R}}}$, $\mathsf{BQP}_1^G$ (for every finite cyclotomic gate set $G \subset \mathbb{Q}(\zeta_{2^k})$), $\mathsf{NP}$, and relative-error $\#\mathrm{SAT}$.

Let $G_2 = \{X, \mathrm{CNOT}, \mathrm{Toffoli}, H \otimes H\}$ and $G_{\mathbb{R}} = \{X, \mathrm{CNOT}, \mathrm{Toffoli}, H\}$. Recall the complexity class $\mathsf{SDQC}_1^{\mathcal{G}}$ (Subspace $\mathsf{DQC}_1$ with perfect completeness) introduced by Lowe, Kim, Bondesan, and Hayakawa (`arXiv:2607.03278`, Definition 2): a promise problem $L = (L_{\mathrm{yes}}, L_{\mathrm{no}})$ lies in $\mathsf{SDQC}_1^{\mathcal{G}}$ if for each instance $x$ of length $n$ there is a poly-time uniform $q(n)$-qubit circuit $U_x$ over $\mathcal{G}$ (with 1 clean qubit initialized to $|0\rangle$ and $q(n) - 1$ maximally mixed qubits) and a subspace $\mathcal{S}_x \subseteq (\mathbb{C}^2)^{\otimes(q(n)-1)}$ such that, letting $M_x := (\langle 0|_1 \otimes I_{q-1}) U_x^\dagger (|1\rangle\langle 1|_1 \otimes I_{q-1}) U_x (|0\rangle_1 \otimes I_{q-1})$,
1. $M_x|_{\mathcal{S}_x} = I$ (perfect completeness on $\mathcal{S}_x$),
2. $M_x|_{\mathcal{S}_x^\perp} \preceq \frac{1}{3} I$ (soundness ceiling on $\mathcal{S}_x^\perp$),
3. $\frac{1}{2^{q-1}}\mathrm{Tr}(M_x) \ge \frac{2}{3}$ if $x \in L_{\mathrm{yes}}$, and $\frac{1}{2^{q-1}}\mathrm{Tr}(M_x) \le \frac{1}{3}$ if $x \in L_{\mathrm{no}}$.

As proved in `arXiv:2607.03278` (Section 3.1, eq. (2)), decomposing $\mathrm{Tr}(M_x)$ over $\mathcal{S}_x \oplus \mathcal{S}_x^\perp$ gives
$$\frac{\dim \mathcal{S}_x}{2^{q-1}} \le \frac{\mathrm{Tr}(M_x)}{2^{q-1}} \le \frac{2}{3}\frac{\dim \mathcal{S}_x}{2^{q-1}} + \frac{1}{3},$$
which forces the strict perfect-subspace separation
$$\frac{\dim \mathcal{S}_x}{2^{q-1}} \ge \frac{1}{2} \quad (x \in L_{\mathrm{yes}}), \qquad \frac{\dim \mathcal{S}_x}{2^{q-1}} \le \frac{1}{3} \quad (x \in L_{\mathrm{no}}).$$
Notice that in the notation of Cheng Xin (`arXiv:2610.00075`, Appendix B.5), where a trace promise $p \ge a$ vs. $p \le b$ with off-perfect ceiling $r$ forces a perfect-space gap whenever $(a - r)/(1 - r) > b$, Lowe et al.'s parameters $(a, b, r) = (2/3, 1/3, 1/3)$ **do** satisfy $(a - r)/(1 - r) = 1/2 > 1/3 = b$.

### 4.1 Proof of Theorem 3

**Theorem 3 (Unconditional hardness of general $\mathsf{GREBE}$).** Under deterministic polynomial-time many-one reductions, $\mathsf{GREBE}$ (even with fixed constant relative error $\varepsilon = 1/20$) is:
1. $\mathsf{SDQC}_1^{G_2}$-hard and $\mathsf{SDQC}_1^{G_{\mathbb{R}}}$-hard;
2. $\mathsf{BQP}_1^G$-hard for every finite gate set $G$ with matrix entries in a cyclotomic field $\mathbb{Q}(\zeta_{2^k})$, $k \in \mathbb{N}$ (e.g., Clifford+$T$), already at $\varepsilon = 1/4$;
3. $\mathsf{NP}$-hard (at $\varepsilon = 1/4$), and $\mathsf{GREBE}$ at $\varepsilon = 1/\mathrm{poly}(N)$ solves $(1 \pm \varepsilon)$-relative-error $\#\mathrm{SAT}$;
4. $\mathsf{GappedQMA}_1^{G_2}$-hard (for any $\mathsf{QMA}_1^{G_2}$ promise problem whose compressed acceptance operator $M_x$ satisfies $M_x|_{\ker(I-M_x)^\perp} \preceq (1 - 1/\mathrm{poly}(n)) I$ on both YES and NO instances).

*Proof.* We invoke Cheng Xin's exact kernel-transfer machinery (`arXiv:2610.00075`, Lemma 5.1, Proposition 5.2, Theorem 3.3) together with Hayakawa's unweighted common-copy clique blow-up (`arXiv:2608.02726`, Lemma 4.2 and Theorem 4.3; `arXiv:2610.00075`, Section 6). Let us check every hypothesis explicitly.

Given any poly-time uniform circuit $U'$ over $G_2$ on $n_{\mathrm{clean}} + n_{\mathrm{mix}}$ work qubits (with clean-input space $C = \{|0\rangle^{\otimes n_{\mathrm{clean}}}\} \otimes (\mathbb{C}^2)^{\otimes n_{\mathrm{mix}}}$ of dimension $D = 2^{n_{\mathrm{mix}}} > 0$) and single-qubit computational-basis acceptance projector $P_{\mathrm{acc}}$, let $M' = J^* (U')^* P_{\mathrm{acc}} U' J$ and $S' = \ker(I - M')$. Suppose $M'|_{{S'}^\perp} \preceq (1 - \delta) I$ for some $\delta \ge 1/\mathrm{poly}(n)$ (in particular, $\delta = 2/3$ whenever $M'|_{{S'}^\perp} \preceq \frac{1}{3} I$).

- **Step 1 (Rational gain/loss history Hamiltonian):** Split each $H \otimes H$ gate into a gain edge $K = \sqrt{2} H$ followed immediately by a loss edge $K^{-1} = H/\sqrt{2}$ enforced by Rudolph's orthonormal rational three-term vectors $u_0, u_1, d_0, d_1$ (`arXiv:2411.02681`, Appendix D.1; `arXiv:2610.00075`, Appendix B.1), with unary clock of length $L = \mathrm{poly}(n)$ and $s_t \in \{1, \sqrt{2}\}$, $Z = \sum_t s_t^2 \in [L, 2L]$. By Proposition 5.2 and Appendix B.2–B.3 of `arXiv:2610.00075`—whose weighted path Poincaré inequality and two-positive-operator estimate are completely independent of $D = \dim C$—the initial and final history Hamiltonians $H_{\mathrm{in}}$ and $H_{\mathrm{out}} = H_{\mathrm{in}} + H_{\mathrm{rej}}$ satisfy
  $$\ker H_{\mathrm{in}} = \mathcal{V} C \;\;(\dim = D), \qquad \ker H_{\mathrm{out}} = \mathcal{V} S' \;\;(\dim = \dim S'),$$
  $$g_{\mathrm{in}} := \lambda_{\min}^+(H_{\mathrm{in}}) \ge \frac{1}{8L^2}, \qquad g_{\mathrm{out}} := \lambda_{\min}^+(H_{\mathrm{out}}) \ge \frac{g_{\mathrm{in}} \cdot (\delta / Z)}{g_{\mathrm{in}} + 1} \ge \frac{\delta}{2L(8L^2 + 1)} \ge \frac{\delta}{18 L^3}.$$
  (For $\delta = 2/3$, this recovers $g_{\mathrm{out}} \ge \frac{1}{27 L^3}$.)
- **Step 2 (Exact kernel transfer to weighted clique complexes):** Every local projector of $H_{\mathrm{in}}$ and $H_{\mathrm{out}}$ belongs to the fixed finite certified palette of locality $m \le 6$ (`arXiv:2610.00075`, Lemma 5.1 & Appendix C), with $t_{\max} = \mathrm{poly}(n)$ gadgets attached with independent private interiors to the $n_{\mathrm{tot}}$-bowtie register ($7 n_{\mathrm{tot}}$ vertices, target degree $d = 2 n_{\mathrm{tot}} - 1$). Theorem 3.3 of `arXiv:2610.00075` uses constants depending **only** on the fixed finite palette (independent of $D = \dim C$ and $n_{\mathrm{tot}}$). Taking $\eta = 1/10$ and dyadic private vertex weight $\lambda = 2^{-b} = \Theta(1/t_{\max})$ produces weighted clique complexes $X_{\mathrm{in}} \subseteq X_{\mathrm{out}}$ with exact Betti numbers $\beta_d(X_{\mathrm{in}}) = D$, $\beta_d(X_{\mathrm{out}}) = \dim S'$, and weighted positive-spectrum lower bound $E_{\mathrm{out}} = \Omega(g_{\mathrm{out}} / t_{\max}^{26}) \ge 1/\mathrm{poly}(n)$.
- **Step 3 (Unweighted common-copy blow-up):** Applying Hayakawa's common-copy blow-up (`arXiv:2608.02726`, Lemma 4.2 & Theorem 4.3; `arXiv:2610.00075`, Section 6) with $F = \lambda^{-2} = 2^{2b} = \mathrm{poly}(n)$ replaces each register vertex by a clique of $F$ copies and each private vertex by $1$ copy, producing an unweighted simple graph $G_{\mathrm{out}}$ on $N = O(F(n_{\mathrm{tot}} + t_{\max})) = \mathrm{poly}(n)$ vertices and $O(F^2(n_{\mathrm{tot}}^2 + t_{\max} n_{\mathrm{tot}}))$ edges such that
  $$\beta_d(\mathrm{Cl}(G_{\mathrm{out}})) = \dim S', \qquad \lambda_{\min}^+\!\left(\Delta_d(\mathrm{Cl}(G_{\mathrm{out}}))\right) \ge \min\{F E_{\mathrm{out}}, 1\} = \Omega\!\left(\frac{g_{\mathrm{out}}}{t_{\max}^{24}}\right) = \frac{1}{\mathrm{poly}(N)}.$$
  Hence $\lambda_{\min}^+(\Delta_d(\mathrm{Cl}(G_{\mathrm{out}}))) / (2N) \ge 1/\mathrm{poly}(N)$.

We now instantiate Steps 1–3 for each complexity class:

**(1) $\mathsf{SDQC}_1^{G_2}$ and $\mathsf{SDQC}_1^{G_{\mathbb{R}}}$:** Given an $\mathsf{SDQC}_1^{G_2}$ circuit $U_x$ on $q$ qubits ($1$ clean, $q-1$ mixed) with acceptance operator $M_x$ and perfect subspace $\mathcal{S}_x$, add one unconstrained ("mixed") padding bit $b \in \{0, 1\}$ and clean scratch bits, run $U_x$, and compute the reversible output predicate $q' = (b = 0) \lor (b = 1 \land q)$ using only $\{X, \mathrm{CNOT}, \mathrm{Toffoli}\} \subset G_2$ (preserving $b$ and uncomputing scratch). The padded acceptance operator on $(\mathbb{C}^2)^{\otimes q}$ is
$$M'_x = |0\rangle\langle 0|_b \otimes I_{q-1} + |1\rangle\langle 1|_b \otimes M_x.$$
Its perfect eigenspace is $\mathcal{S}'_x = (|0\rangle \otimes (\mathbb{C}^2)^{\otimes(q-1)}) \oplus (|1\rangle \otimes \mathcal{S}_x)$ with $\dim \mathcal{S}'_x = 2^{q-1} + \dim \mathcal{S}_x \ge 2^{q-1} \ge 1$ unconditionally, and its off-perfect restriction satisfies $M'_x|_{(\mathcal{S}'_x)^\perp} = M_x|_{\mathcal{S}_x^\perp} \preceq \frac{1}{3} I$ ($\delta = 2/3$). Steps 1–3 output $(G_{\mathrm{out}}, d)$ satisfying all $\mathsf{GREBE}$ promises with
$$\beta_d(\mathrm{Cl}(G_{\mathrm{out}})) = 2^{q-1} + \dim \mathcal{S}_x \in \begin{cases} \left[\frac{3}{2} \cdot 2^{q-1},\; 2^q\right], & x \in L_{\mathrm{yes}}, \\ \left[2^{q-1},\; \frac{4}{3} \cdot 2^{q-1}\right], & x \in L_{\mathrm{no}}. \end{cases}$$
Any estimate $b$ with $|b - \beta_d| \le \frac{1}{20}\beta_d$ satisfies $b \ge \frac{19}{20} \cdot \frac{3}{2} \cdot 2^{q-1} = 1.425 \cdot 2^{q-1}$ on YES instances and $b \le \frac{21}{20} \cdot \frac{4}{3} \cdot 2^{q-1} = 1.400 \cdot 2^{q-1}$ on NO instances, deciding $L$ via the threshold $1.4125 \cdot 2^{q-1}$.
For $G_{\mathbb{R}} = \{X, \mathrm{CNOT}, \mathrm{Toffoli}, H\}$, apply Cheng Xin's spectator-qubit extension (`arXiv:2610.00075`, Appendix B.5): add one unmeasured unconstrained spectator qubit $a$ and replace each single $H_j$ by $H_j \otimes H_a$. For either parity of the Hadamard count $h$, $M''_x = M'_x \otimes I_a$, which doubles both $\dim \mathcal{S}'_x$ and $2^q$ while leaving the $9/8$ multiplicative ratio and off-perfect ceiling $\le 1/3$ unchanged.

**(2) $\mathsf{BQP}_1^G$:** By Rudolph (`arXiv:2411.02681`, Theorem 3.4 & Theorem 2.3), $\mathsf{BQP}_1^G \subseteq \mathsf{BQP}_1^{G_2}$ with soundness $\le 1/3$. Add one unconstrained bit $z \in \{0, 1\}$ and accept iff $(z = 0) \lor (z = 1 \land q = 1)$, giving $M'_x = \mathrm{diag}(1, p_x)$. Steps 1–3 yield $\beta_d = 2$ (YES) vs. $\beta_d = 1$ (NO) with two-sided $1/\mathrm{poly}(N)$ gap, separated by any relative error $\varepsilon \le 1/4$ (threshold $3/2$).

**(3) $\mathsf{NP}$ and $(1 \pm \varepsilon)$-relative-error $\#\mathrm{SAT}$:** Given a 3-SAT formula $\phi(x_1, \dots, x_n)$, let $U'_\phi$ be the reversible classical circuit over $\{X, \mathrm{CNOT}, \mathrm{Toffoli}\} \subset G_2$ acting on unconstrained bits $(b, x_1, \dots, x_n)$ and clean scratch bits that accepts iff $(b = 0 \land x = 0^n) \lor (b = 1 \land \phi(x) = 1)$ (uncomputing scratch). Then $M'_\phi$ is diagonal in the computational basis with **every** eigenvalue in $\{0, 1\}$, so $\delta = 1$, $\dim S' = 1 + \#\mathrm{SAT}(\phi) \ge 1$, and $g_{\mathrm{out}} \ge \frac{1}{18 L^3}$. Steps 1–3 produce $(G_\phi, d)$ with $\beta_d(\mathrm{Cl}(G_\phi)) = 1 + \#\mathrm{SAT}(\phi) \ge 1$ and $\lambda_{\min}^+(\Delta_d)/(2N) \ge 1/\mathrm{poly}(N)$. At $\varepsilon = 1/4$, YES ($\beta_d \ge 2$) and NO ($\beta_d = 1$) are separated cleanly ($\mathsf{NP}$-hardness). At $\varepsilon = 1/\mathrm{poly}(N)$ (when $\#\mathrm{SAT}(\phi) \ge 1$, or by duplicating $\phi$ to scale $\#\mathrm{SAT}$ relative to the $+1$ pad), estimating $\beta_d$ to relative error $\varepsilon/2$ yields $\#\mathrm{SAT}(\phi)$ to relative error $\varepsilon$.

**(4) $\mathsf{GappedQMA}_1^{G_2}$:** The exact same 1-bit padding $M'_x = |0\rangle\langle 0| \otimes |0^w\rangle\langle 0^w| + |1\rangle\langle 1| \otimes M_x$ (using a single clean witness configuration on the $b=0$ branch) enforces $\dim S' = 1 + \dim \ker(I - M_x) \ge 1$ (NO: $= 1$; YES: $\ge 2$) while preserving the $1/\mathrm{poly}(n)$ off-perfect gap $\delta$. $\square$

**Corollary 4.1 (Resolution of Lowe et al. Conjecture 1 for $G_2$ and $G_{\mathbb{R}}$).** Applying Steps 1–3 *without* the 1-bit pad to any $\mathsf{SDQC}_1^{G_2}$ (or $\mathsf{SDQC}_1^{G_{\mathbb{R}}}$) instance yields nested unweighted gapped clique complexes $\widehat{X}_{\mathrm{in}} \subseteq \widehat{X}_{\mathrm{out}}$ with normalized harmonic persistence $q_d(\widehat{X}_{\mathrm{in}}, \widehat{X}_{\mathrm{out}}) = \dim \mathcal{S}_x / 2^{q-1}$ ($\ge 1/2$ in YES vs. $\le 1/3$ in NO, additive gap $1/6$, separated by $\varepsilon = 1/18$). Thus unweighted gapped Normalized Harmonic Persistence (`arXiv:2607.03278`, Problem 9) is $\mathsf{SDQC}_1^{G_2}$-hard and $\mathsf{SDQC}_1^{G_{\mathbb{R}}}$-hard.

**Corollary 4.2 (Conditional separation of $\mathsf{GREBE}$ and $\mathsf{GREBE}_{\binom{N}{k+1}}$).** Under $\mathsf{NP} \not\subseteq \mathsf{DTIME}(2^{O(\log^2 n)})$ (a weaker consequence of the Exponential Time Hypothesis), general $\mathsf{GREBE}$ is strictly harder than $\mathsf{GREBE}_{\binom{N}{k+1}}$ (and $\mathsf{GREBE} \notin \mathsf{BQP}$ unless $\mathsf{NP} \subseteq \mathsf{BQP}$, whereas $\mathsf{GREBE}_{\binom{N}{k+1}} \in \mathsf{BQP} \cap \mathsf{DTIME}(2^{O(\log^2 N)})$).

---

## 5. Exact Obstructions Between $\mathsf{SDQC}_1^{G_2}$ and Full $\mathsf{DQC}_1$ (Proof of Theorem 4)

By Theorem 3, an affirmative resolution of $\mathsf{DQC}_1 \subseteq \mathsf{SDQC}_1^{G_2}$ (or $\mathsf{DQC}_1 \subseteq \mathsf{GappedQMA}_1^{G_2}$) would immediately establish unconditional $\mathsf{DQC}_1$-hardness of general $\mathsf{GREBE}$. We prove two theorems showing why bridging $\mathsf{SDQC}_1^{G_2}$ to full $\mathsf{DQC}_1$ faces deep structural barriers.

**Theorem 4A (Quantum-oracle separation $\mathsf{DQC}_1^O \not\subseteq \mathsf{QMA}_1^O$).** There exists a family of controlled-unitary oracles $O_\theta = \mathrm{c\text{-}}(e^{i\theta} I_n)$ such that a promise problem decidable by a single-query $\mathsf{DQC}_1^O$ circuit does not lie in $\mathsf{QMA}_1^O$ (for any finite query bound $T$, even exponential in $n$, and any witness size $w$), and hence $\mathsf{DQC}_1^O \not\subseteq \mathsf{SDQC}_1^O$ and $\mathsf{DQC}_1^O \not\subseteq \mathsf{BQP}_1^O$.

*Proof.* Define the promise problem on controlled-unitary oracles $O_\theta = |0\rangle\langle 0| \otimes I_n + |1\rangle\langle 1| \otimes e^{i\theta} I_n$:
- **YES:** $\theta \in [-\pi/6, \pi/6]$;
- **NO:** $\theta \in [2\pi/3, 4\pi/3]$.

A single-query $\mathsf{DQC}_1^O$ circuit prepares $|+\rangle = H|0\rangle$ on the clean qubit, applies $O_\theta$, applies $H$ to the clean qubit, and measures $|0\rangle$ (acceptance). The acceptance probability is $\frac{1}{2}(1 + \cos\theta)$, which is at least $\frac{2+\sqrt{3}}{4} > 0.933$ on every YES oracle and at most $\frac{1}{4}$ on every NO oracle.

Now suppose toward a contradiction that a $\mathsf{QMA}_1^O$ verifier $V^{O_\theta}$ makes $T$ queries to $O_\theta$ and $O_\theta^\dagger$ on $a$ ancilla qubits and $w$ witness qubits. Since every matrix entry of $O_\theta$ and $O_\theta^\dagger$ is in $\{0, 1, e^{i\theta}, e^{-i\theta}\}$, every entry of the unitary $V^{O_\theta}$ is a Laurent polynomial in $z = e^{i\theta}$ of degree at most $T$, and every entry of the $2^w \times 2^w$ acceptance operator $M(\theta) = (\langle 0^a| \otimes I_w) (V^{O_\theta})^\dagger \Pi_{\mathrm{acc}} V^{O_\theta} (|0^a\rangle \otimes I_w)$ is a Laurent polynomial in $z = e^{i\theta}$ of degree at most $2T$. Consequently,
$$f(z) := \det\!\left(I_{2^w} - M(\theta)\right)$$
is a Laurent polynomial in $z$ of degree at most $2T \cdot 2^w$. Perfect completeness on YES instances requires $\ker(I_{2^w} - M(\theta)) \neq \{0\}$ for all $\theta \in [-\pi/6, \pi/6]$, so $f(e^{i\theta}) = 0$ for infinitely many $z = e^{i\theta} \in \mathbb{C}^\times$. A Laurent polynomial with infinitely many roots vanishes identically: $f(z) \equiv 0$. Setting $\theta = \pi$ gives $\det(I_{2^w} - M(\pi)) = 0$, so there exists a unit witness $|\psi^*\rangle$ accepted with probability $1$ at the NO instance $\theta = \pi$, contradicting soundness. $\square$

Theorem 4A rules out every black-box / unitary-relativizing exact-kernel reduction from $\mathsf{DQC}_1$ to $\mathsf{GREBE}$. Any reduction from full $\mathsf{DQC}_1$ to $\mathsf{GREBE}$ must therefore be **non-relativizing**, exploiting the discrete gate structure of $U_x$ (as in Liu–Vidick's September 2026 proof of $\mathsf{QMA} = \mathsf{QMA}_1$, `arXiv:2609.15926`). However, our next theorem shows that Liu–Vidick's non-relativizing kernel construction fails the **two-sided** $1/\mathrm{poly}(N)$ spectral gap promise of PC-9332:

**Theorem 4B (Quantitative breakdown of Liu–Vidick $\mathsf{QMA} = \mathsf{QMA}_1$ under two-sided gaps).** Consider Liu–Vidick Protocol 3 (`arXiv:2609.15926`, Section 6) applied to a $\mathsf{BQP}^{\mathcal{G}}$ verifier $V_x$ ($w = 0$, $d = w + 3 = 3$) with $h$ Hadamard gates and acceptance probability $p_x \in 2^{-h}\mathbb{Z} \cap [1 - \frac{1}{2d}, 1)$ (a YES instance without exact completeness). Then:
1. The honest integer label $m^* = 2^{hd}(1 + p_x)^d$ satisfies $K(m^*) = 0$, giving a genuine zero mode;
2. The adjacent valid integer label $m' = m^* + 1$ (with bit length $k = \lfloor \log_2 m' \rfloor + 1 \ge hd + 3$) yields a strictly positive rejection probability (eigenvalue of $K(m')^\dagger K(m')$) equal to
   $$|K(m')|^2 = \frac{(1 - p_x)^{2d}}{4^{k+1}} \le 2^{-2hd - 6} = 2^{-\Omega(h)},$$
   which is exponentially small and violates the two-sided $1/\mathrm{poly}(N)$ spectral gap promise of PC-9332.
3. More generally, any polynomial-size exact-label verifier $W_{x, m}$ over $G_2$ that accepts $m = 2^H p_x$ with probability $1$ and enforces an inverse-polynomial rejection gap $\ge 1/\mathrm{poly}(n)$ against every $m \neq 2^H p_x$ would imply $\mathsf{PP} \subseteq \mathsf{QCMA}$.

*Proof.*
**(1)–(2)** For $w = 0$, $M = p_x$ is a $1 \times 1$ scalar and Liu–Vidick's block-encoded matrix for valid label $m \in [2^{hd+2}, 2^{(h+1)d+1})$ is
$$K(m) = \alpha(1 - p_x)^d\bigl(1 - \beta(1 + p_x)^d\bigr), \qquad \alpha = \frac{m}{2^{k+1}}, \qquad \beta = \frac{2^{hd}}{m}.$$
Since $m^* = 2^{hd}(1 + p_x)^d \ge 6 \cdot 2^{hd}$ (`arXiv:2609.15926`, eq. (6.3)) and $m^* \le 2^{(h+1)d}$, we have $K(m^*) = 0$, and $m' = m^* + 1 < 2^{(h+1)d+1}$ is also a valid label with bit length $k \ge hd + 3$. Direct substitution yields
$$K(m') = \frac{m'}{2^{k+1}}(1 - p_x)^d \left(1 - \frac{m^*}{m'}\right) = \frac{(1 - p_x)^d}{2^{k+1}},$$
which is strictly positive since $p_x < 1$. Squaring gives $|K(m')|^2 = (1 - p_x)^{2d} / 4^{k+1} < 4^{-(hd+3)} = 2^{-2hd-6}$. In any history Hamiltonian encoding $V'_x$, the corresponding legal history state on label $m'$ has strictly positive energy $\le |K(m')|^2 / Z \le 2^{-2hd-6}$, destroying the $1/\mathrm{poly}(N)$ gap above $\ker H_{\mathrm{out}}$.

**(3)** Any language $L \in \mathsf{PP}$ reduces in polynomial time to deciding whether $2^H p_x \ge 2^{H-1}$ for a polynomial-size $G_2$ circuit $V_x$ with $h$ gates of type $H \otimes H$ ($H = 2h$). If a polynomial-size quantum verifier $W_{x, m}$ accepted $m = 2^H p_x$ with probability $1$ and every $m \neq 2^H p_x$ with probability $\le 1 - 1/\mathrm{poly}(n)$, then Merlin could send the classical $H$-bit integer $m = 2^H p_x$ and Arthur could check $m \ge 2^{H-1}$ and execute $W_{x, m}$ (amplifying the $1/\mathrm{poly}(n)$ gap), placing $L \in \mathsf{QCMA}_1 = \mathsf{QCMA}$. $\square$

---

## 6. Verification and Primary Sources

### Computational Verification (`verify.py`)

All mathematical claims, inequalities, spectral identities, and negative controls are independently verified in the companion zero-dependency script `submission/verify.py` (executed cleanly under `python3 -B -I -W error` in `< 1 s`):

1. **Theorem 1:** Exhaustive verification on all $1024$ graphs on $N = 5$ vertices, $320$ random graphs on $N = 6\text{--}9$ vertices, exact Bareiss rational ranks and Jacobi Laplacian spectra on Turán graphs $\mathcal{T}_{N, k+1}$ confirming $\lambda_{\min}^+(\Delta_k) = \lfloor N/(k+1)\rfloor$, and asymptotic tightness at $k+1 = \lfloor \ln N \rfloor$ up to $N = 10^5$.
2. **Theorem 2:** Exact equality $\beta_k/|X_k| = \prod_{j=0}^k (1 - \frac{k+1-j}{N-2j}) = 2^{-(k+1)}$ on cross-polytopes $K_{2,\dots,2}$ ($k = 1, 2, 3, 4$), zero violations across exhaustive $N = 5$ and $400$ random $N = 6\text{--}9$ graphs, and $\beta_k/|X_k| > e^{-1}$ tightness at $k+1 = \Theta(\sqrt{N})$.
3. **Proposition 3.1 & Density Barriers:** Machine-precision ($< 10^{-10}$) verification of the exact unitary spectral decomposition of $H[\overline{K_m}]$ for non-bipartite graphs ($C_5+\text{chord}$, $\text{house}+\text{diag}$), Kronecker-sum join spectrum and join density monotonicity on $C_4 * C_5$, and Hayakawa's unweighted common-copy blow-up ($F = 2$) on a bowtie cone gadget confirming symmetric $F\Delta_1$ scaling, asymmetric gap $\ge 1$, and simplex blow-up.
4. **Theorem 3:** Exact verification of Rudolph's rational gain/loss vectors $(u_0, u_1, d_0, d_1)$, an explicit 6-clock rational-split history Hamiltonian for $U = (H \otimes H)\mathrm{CNOT}_{0\to 1}(H \otimes H)$ verifying $\dim \ker H_{\mathrm{in}} = 2 \to \dim \ker H_{\mathrm{out}} = 1$ and gaps $\ge \frac{1}{8L^2}, \frac{1}{27 L^3}$, explicit 1-bit padded $\#\mathrm{SAT}$ history Hamiltonians ($\#\mathrm{SAT} \in \{0, 1, 3\}$), spectator-qubit single-$H$ extension, and $\mathsf{SDQC}_1$ $9/8$ relative separation at $\varepsilon = 1/20$.
5. **Theorem 4 & Negative Controls:** Verification of the $\mathsf{DQC}_1^{O_\theta}$ oracle acceptance gap, exact rational verification of Liu–Vidick's $|K(m^* + 1)|^2 = (1 - p_x)^{2d}/4^{k+1} \le 2^{-2hd-6}$ decay ($2.939 \times 10^{-39}$ at $h = 10$), and non-flag negative controls showing that the $2$-skeleton of $\Delta_7$ violates both Theorem 1 ($0.625 > 0.222$) and Theorem 2 ($0.625 > 0.3125$).

### Sources Used

All primary sources listed below were opened and audited directly during this investigation:

1. M. Crichigno and T. Kohler, *Clique Homology is $\mathsf{QMA}_1$-hard*, `https://arxiv.org/abs/2209.11793` (*Nature Communications* 15, 5411, 2024).
2. D. W. Berry, Y. Su, C. Gyurik, R. King, J. Basso, A. Del Toro Barba, A. Rajput, N. Wiebe, V. Dunjko, and R. Babbush, *Analyzing Prospects for Quantum Advantage in Topological Data Analysis*, `https://arxiv.org/abs/2209.13581` (*PRX Quantum* 5, 010319, 2024).
3. A. Schmidhuber and S. Lloyd, *Complexity-Theoretic Limitations on Quantum Algorithms for Topological Data Analysis*, `https://arxiv.org/abs/2209.14286` (*PRX Quantum* 4, 040349, 2023).
4. S. McArdle, A. Gilyén, and M. Berta, *A streamlined quantum algorithm for topological data analysis with exponentially fewer qubits*, `https://arxiv.org/abs/2209.12887`.
5. R. King and T. Kohler, *Gapped Clique Homology on Weighted Graphs is $\mathsf{QMA}_1$-Hard and Contained in $\mathsf{QMA}$*, `https://arxiv.org/abs/2311.17234` (FOCS 2024; *SIAM J. Comput.*, 2026).
6. D. Rudolph, *Towards a universal gateset for $\mathsf{QMA}_1$*, `https://arxiv.org/abs/2411.02681`.
7. M. Adamaszek, *Extremal problems related to Betti numbers of flag complexes*, `https://arxiv.org/abs/1109.4775` (*Discrete Appl. Math.*, 2014).
8. L. Beers and M. B. Botnan, *Extremal Betti Numbers and Persistence in Flag Complexes*, `https://arxiv.org/abs/2502.21294`.
9. D. Lowe, M. S. Kim, R. Bondesan, and R. Hayakawa, *Complexity of Normalized Persistence Problems for Topological Data Analysis and Local Hamiltonians*, `https://arxiv.org/abs/2607.03278`.
10. R. Hayakawa, *Unweighted Gapped Clique Homology is $\mathsf{QMA}_1$-complete*, `https://arxiv.org/abs/2608.02726`.
11. Y. Liu and T. Vidick, *Achieving perfect completeness for one- and two-message quantum proof systems*, `https://arxiv.org/abs/2609.15926`.
12. C. Xin, *Exact Kernel Transfer to Clique Complexes and the Hardness of Normalized Persistence*, `https://arxiv.org/abs/2610.00075`.
13. T. Barak, *A Complete Proof of $\mathsf{QMA}_1$-Hardness for Weighted Gapped Clique Homology*, `https://arxiv.org/abs/2610.03584`.
