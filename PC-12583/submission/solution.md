# Rigorous Algorithmic, Spectral, and Counting-vs-Sampling Barriers for Large Independent Sets on Random $d$-Regular Graphs

**Problem:** Physics Commons `PC-12583` (*Polynomial-time construction of large independent sets on random regular graphs*)  
**Classification:** Substantial rigorous partial resolution (optimal switching-stable / linear-degree polynomial / local barriers directly on simple random $d$-regular graphs $\mathcal{G}_{n,d}$, sharp finite-$d$ annealed Kesten–Stigum overlap-exclusion onset at $d = 29$ below $\alpha_{\mathrm{1st}}(d)$, and rigorous counting-vs-sampling separation across the zero-free replica-symmetric regime of Chen–Wang–Zhang 2026)

---

## 1. Problem Statement, Scope, and Summary of Main Results

### 1.1. The Open Problem (`PC-12583`)

Let $d \ge 3$ be a fixed integer, and let $n \ge d + 1$ be an admissible integer (meaning $dn$ is even). Let $\mathcal{G}_{n,d}$ denote the uniform distribution on simple $d$-regular graphs on vertex set $[n] = \{1, \dots, n\}$. An *independent set* $I \subseteq [n]$ contains no pair of adjacent vertices, corresponding to an allowed configuration of a hard-core lattice gas. As $n \to \infty$ followed by $d \to \infty$, the normalized independence number $\alpha_{\max}(G) = \frac{1}{n}\max_{I \in \mathcal{I}(G)} |I|$ concentrates around $(2 - o_d(1))\frac{\ln d}{d}$, whereas simple greedy and local algorithms construct independent sets of density $(1 - o_d(1))\frac{\ln d}{d}$.

`PC-12583` asks:
> For each sufficiently large $d$ held fixed as $n$ grows through admissible values, can a randomized algorithm running in time polynomial in $n$ output an independent set of at least $(1 + \varepsilon)\frac{\ln d}{d} n$ vertices with probability tending to $1$ over $G \sim \mathcal{G}_{n,d}$ and the algorithm's randomness, with the *same* $\varepsilon > 0$ working for all such $d$?

### 1.2. Context from the Primary Sources and Honest Scope

Direct inspection of the four cited primary sources establishes the exact state of the art:
1. **Wein (2020, `arXiv:2010.06563`) and Huang–Sellke (2025, `arXiv:2501.06427v2`, Corollary 3.16):** Wein (`arXiv:2010.06563`) established optimal low-degree polynomial hardness at $(1 + \varepsilon)\frac{\ln d}{d} n$ up to degree $D \le \frac{C_1 n}{\gamma \ln n}$ **on sparse Erdős–Rényi graphs $G(n, d/n)$** (with exponentially small failure probability $\delta$), relying critically on i.i.d. edge indicators for both the edge-by-edge resampling path and the Boolean Fourier–Walsh total-influence bound. Subsequently, **Huang and Sellke (`arXiv:2501.06427v2`, Corollary 3.16)** strengthened this on sparse Erdős–Rényi graphs $G(n, d/n)$ to **strong low-degree hardness**, proving $o_n(1)$ success probability for all degree-$o(n)$ polynomials with bounded second moment per vertex ($\mathbb{E}[\|\mathcal{A}^\circ\|^2] \le C n$). Neither paper treats uniformly random **simple** $d$-regular graphs $\mathcal{G}_{n,d}$, whose edges are globally constrained by exact $d$-regularity. Our **Corollary 1.1** works directly on $\mathcal{G}_{n,d}$ in the configuration-model-normalized weak-hardness regime $D \le C_1 n/\gamma$ and $\delta \le n^{-2}\exp(-C_2 \gamma D)$ (lifting to simple regular graphs and removing Wein's $\ln n$ factor in degree, while upgrading $\mathcal{G}_{n,d}$ to strong $o_n(1)$ success as in Huang–Sellke remains open).
2. **Gerencsér and Harangi (2025, `arXiv:2510.12600v2`, Eq. (8) and Claim 8.1):** Independently established the equal-density overlap rate function $f_{d,\alpha}(\beta) = \Psi_d(\alpha, \alpha, \beta)$ and its exact value, stationarity, and second-derivative identities at $\beta = \alpha^2$ (Eq. (8), Section 4, and Claim 8.1), including the observation that the first-moment root crosses the Kesten–Stigum local-concavity threshold $\alpha_{\mathrm{KS}}(d) = \frac{\sqrt{d-1}-1}{d-2} = \frac{1}{1+\sqrt{d-1}}$ precisely at $d \ge 29$, which already implies annealed interior overlap exclusion just below $\alpha_{\mathrm{1st}}(d)$ for all $d \ge 29$. Our Section 4 credits Gerencsér–Harangi for these equal-density overlap identities and the $d \ge 29$ crossing, and supplies the unequal-density extension $\Psi_d(\alpha_1, \alpha_2, \rho)$ needed for grand-canonical planted-shell bottlenecks, outward-rounded 50-digit interval-arithmetic certificates ($3 \le d \le 50$ plus universal $d \ge 50$ analytic proof, annealed witnesses across $29 \le d \le 1000$, and $d = 29$ maximal-IS exponent certification), and uniform global large-$d$ threshold asymptotics (Lemma 2.1 & Proposition 2.1).
3. **Sahasrabudhe (2025, `arXiv:2512.15077`):** Surveys probabilistic combinatorics at exponentially small scales, including Shearer's $(1+o(1))\frac{n\ln d}{d}$ bound for triangle-free graphs and distribution-tilting / semi-random methods.
4. **Chen, Wang, and Zhang (2026, `arXiv:2610.40510`):** Establishes complex zero-freeness of the hard-core partition function $Z_G(\alpha)$ on $\mathcal{G}_{n,d}$ throughout the interior of the replica-symmetric (RS) regime $\alpha < \alpha_{\mathrm{RSB}}(d) = \frac{2\ln d - 2\ln\ln d + 2 - 2\ln 2 + o_d(1)}{d}$, yielding a deterministic polynomial-time approximate counting algorithm (Corollary 1.3) up to $\alpha_{\mathrm{RSB}}(d)$—strictly surpassing the $\frac{\ln d}{d}$ search barrier by a factor of $2 - o_d(1)$. In Section 6 (second open problem), they explicitly ask whether a computational separation persists between counting and sampling/search on $\mathcal{G}_{n,d}$ where vertex-pinning self-reduction leaves the regular-graph ensemble.
5. **Schillewaert and Verstraëte (2026, `arXiv:2611.20167`):** In Concluding Remarks (p. 156), explicitly restate the $r = 1$ (graph) case of finding $(1+\varepsilon)\frac{\ln d}{d} n$ independent sets in random $d$-regular graphs as a salient open question tracing back to Karp (1976).

**Scope Honesty:** As proved in **Theorem 4** below, an *unconditional* negative answer to `PC-12583` for arbitrary randomized polynomial-time algorithms would immediately imply $\mathsf{NP} \not\subseteq \mathsf{BPP}$ (and hence $\mathsf{P} \neq \mathsf{NP}$). Accordingly, a full unconditional resolution cannot be obtained without resolving a major complexity-class separation (unless a positive algorithm beating $\frac{\ln d}{d}$ exists). This work proves **four self-contained rigorous theorems** advancing the mathematical frontier directly on $\mathcal{G}_{n,d}$:

### 1.3. Summary of Main Theorems

- **Theorem 1 (Optimal Switching-Stable, Linear-Degree Polynomial, and Local Algorithmic Barrier Directly on $\mathcal{G}_{n,d}$):**  
  We lift Wein's optimal $(1+\varepsilon)\frac{\ln d}{d}$ barrier directly to uniformly random **simple** $d$-regular graphs $\mathcal{G}_{n,d}$ via four new technical ingredients:
  1. **Exact Spectral Dirichlet Bound on the Perfect-Matching Scheme $\mathcal{M}_{2m}$ (Lemma 1.1):** Using Frobenius's transposition character formula on the Gelfand pair $(S_{2m}, B_m)$, every degree-$D$ polynomial $f$ in the configuration-model matching indicators (which strictly contains all degree-$D$ polynomials in the multigraph adjacency matrix $A_G$) satisfies the **sharp** spectral Dirichlet inequality
     $$\mathcal{E}_{T_{\mathrm{tr}}}(f, f) \le \frac{4Dm - D^2 - D}{m(2m - 1)} \, \mathbb{E}_{\mathrm{CM}_{n,d}}\!\left[\|f\|^2\right] \le \frac{2D}{m - 1/2} \, \mathbb{E}_{\mathrm{CM}_{n,d}}\!\left[\|f\|^2\right] \qquad (1 \le D \le m - 1),$$
     with exact equality achieved on every degree subspace $V_{\le D}$ (certified in exact rational arithmetic for $2m = 4, 6$ and to $10^{-14}$ for $2m = 8$).
  2. **Reversible-Pair Entropy Potential on Simple 2-Switches $Q_{\mathrm{simp}}$ (Lemma 1.2):** On the lazy Metropolis simple 2-switch chain $Q_{\mathrm{simp}}$ acting *purely* on simple $d$-regular graphs $\mathcal{M}_{2m}^{\mathrm{simp}}$, any algorithm with simple-switching Dirichlet influence $\kappa$ traverses no $c$-bad step in $T$ steps with probability at least $\exp\big(-\frac{4(\ln 2)\kappa T}{c m}\big)$—**with no $\ln n$ entropy factor**!
  3. **Linear-Time Worst-Case Spread on $Q_{\mathrm{simp}}$ (Lemma 1.3):** Via an elementary 6-line supermartingale on the matched-pair count $X_s = |M^{(s)} \cap \binom{H(U)}{2}|$, we prove exponential spread in only $T_0 = m = dn/2$ steps (bypassing the $\Theta(m \ln m)$ global mixing time!).
  4. **Rejection-Set Decoupling & Coupled Sequential $K$-Tuple OGP on $\mathcal{G}_{n,d}$ (Theorem 1A):** By decoupling the $O_{K,d}(1)$ rejected simplicity-violating transpositions via a union bound over rejection sets $|J| \le \frac{1}{64}\Phi$, controlling half-edge collisions via Binomial domination, and bounding single-matching avoidance via a **predictable survival supermartingale** during sequential half-edge exposure, we prove that with probability $1 - \exp(-\Omega(n))$, no sequential $K$-tuple of independent sets of density $\ge (1+\varepsilon)\frac{\ln d}{d}$ with fresh increments in $[\frac{\varepsilon}{4}, \frac{\varepsilon}{2}]\frac{\ln d}{d}$ exists along $Q_{\mathrm{simp}}$ ($K = \lceil 1 + 6/\varepsilon^2 \rceil$).
  - **Consequences (Theorem 1B & Corollaries 1.1–1.2):** On $\mathcal{G}_{n,d}$, no switching-stable algorithm with $\kappa \le C_1 n/\gamma$ and $\delta \le n^{-2}\exp(-C_2 \gamma \kappa)$ finds an independent set of size $(1+\varepsilon)\frac{\ln d}{d} n$. In particular:
    - **Low-degree polynomials** (in matching/adjacency indicators, normalized on $\mathrm{CM}_{n,d}$) fail on simple regular graphs $\mathcal{G}_{n,d}$ in the supported regime $D \le C_1 n/\gamma$ and $\delta \le n^{-2}\exp(-C_2 \gamma D)$ (contrasted with Huang–Sellke `arXiv:2501.06427v2`, Corollary 3.16, which proves $o(1)$ success for degree-$o(n)$ polynomials with bounded second moment per vertex on sparse Erdős–Rényi graphs $G(n, d/n)$);
    - **Local / message-passing / GNN algorithms** on $\mathcal{G}_{n,d}$ fail up to growing radius $r(n) \le \frac{1}{2}\log_{d-1} n - \omega(1)$ for any failure probability $\delta = o(1/n)$.

- **Theorem 2 (Unequal-Density Pairwise Overlap Landscape, Certified $d = 29$ Kesten–Stigum Certificates, and Uniform Global Large-$d$ Threshold Asymptotics):**  
  Crediting **Gerencsér and Harangi (`arXiv:2510.12600v2`, Eq. (8) and Claim 8.1)** for the equal-density overlap rate function, exact $\rho = \alpha^2$ derivative identities, and the $d \ge 29$ first-moment/Kesten–Stigum crossing (which already imply annealed interior overlap exclusion just below $\alpha_{\mathrm{1st}}(d)$ for $d \ge 29$), we extend the pairwise rate function $\Psi_d(\alpha_1, \alpha_2, \rho)$ to unequal densities (with unique closed-form quadratic maximizer $\gamma^*(\alpha_1, \alpha_2, \rho)$), supply outward-rounded 50-digit interval-arithmetic certificates for $3 \le d \le 50$ (with exact-squaring-bracketed `IV.sqrt`) plus an elementary monotonic proof for $d \ge 50$, explicit interval-certified annealed witnesses across $29 \le d \le 1000$, and certification that the $d = 29$ witness $\alpha \approx 0.158885$ exceeds $\alpha^*(29)$ ($m_{29}(\alpha) \le -9.818 \times 10^{-4} < -5 \times 10^{-4}$ on $[0.1588, 0.16]$ with $s_{29} < 0$ above $0.16$). We further prove **Lemma 2.1** and **Proposition 2.1**, establishing sharp large-$d$ annealed threshold asymptotics **uniformly over all smaller densities** (including $\alpha = o(\ln d/d)$), proving the unique first sign change of the diagonal grand-canonical maximum, and establishing uniform positivity of $\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d, c\frac{\ln d}{d})$ across $c \in [1 + \varepsilon, 2]$.

- **Theorem 3 (Rigorous Counting-vs-Sampling Separation Across the Zero-Free RS Regime of `arXiv:2610.40510` and Finite-$d$ Rate Certificates):**  
  Directly addressing Section 6 of Chen–Wang–Zhang (2026), we prove (**Theorem 3A**) that for every fixed $\varepsilon \in (0, 1)$, all sufficiently large fixed $d \ge d_0(\varepsilon)$, and every fixed rational $\alpha \in [(1+\varepsilon)\frac{\ln d}{d},\; \alpha_{\mathrm{RSB}}(d))$ (by our uniform positivity bound on $c \in [1 + \varepsilon, 2]$; and more generally at any fixed $d \ge 29$ and $\alpha \in (0, \alpha_{\mathrm{RSB}}(d))$ with $\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d, \alpha) > 0$), where deterministic polynomial-time approximate counting of $Z_G(\alpha)$ succeeds w.h.p. (`arXiv:2610.40510`, Corollary 1.3), the hard-core Gibbs measure $\mu_{G,\alpha}$ is exponentially shattered: typical clusters $C(I) = \{I' : |I' \cap I| \ge \rho_* n\}$ have $\mu_{G,\alpha}(C(I)) \le \frac{1}{2}$ and conductance bottleneck $\le \exp\big(-\frac{1}{2}\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d,\alpha) n\big)$, forcing **exponential mixing time**
  $$t_{\mathrm{mix}}\!\left(\frac{1}{4}\right) \ge \frac{1}{4}\exp\!\left(\frac{1}{2}\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d,\alpha)\, n\right), \qquad \gamma_{\mathrm{shat}}^{\mathrm{GC}}\!\left(d, c\frac{\ln d}{d}\right) = \left(\frac{(c-1)^2}{2} + o_d(1)\right)\frac{(\ln d)^2}{d},$$
  for single-site Glauber dynamics and *every* reversible Markov chain with $o(n)$ Hamming step size. Moreover (**Theorem 3B**), we certify *self-containedly* concrete **finite-$d$ annealed rate inequalities** at $d \in \{300, 500, 1000\}$ and grand-canonical planted-shell / diagonal second-moment rate inequalities across $d \in \{50, 100, 500, 1000, 20000\}$ (strictly limited to these proved rate inequalities without claiming unproved w.h.p. finite-$d$ quenched shattering).

- **Theorem 4 (Complexity-Theoretic Boundary):**  
  We prove via standard self-reducibility of `MIS` that $\mathsf{NP} \subseteq \mathsf{BPP}$ implies a positive answer to `PC-12583`, establishing that any unconditional negative resolution for all randomized polynomial-time algorithms must separate $\mathsf{NP}$ from $\mathsf{BPP}$.

---

## 2. Preliminaries: Configuration Model, Simple Regular Graphs, and the Simple 2-Switch Chain

Fix an integer $d \ge 3$ and an admissible integer $n \ge d + 1$ ($dn$ even). Set $m := dn/2$, so $2m = dn$ is the total number of half-edges (stubs). Partition $[2m]$ into $n$ vertex blocks $H(1), \dots, H(n)$ of size $|H(v)| = d$; for any vertex subset $S \subseteq [n]$, write $H(S) := \bigcup_{v \in S} H(v)$, so $|H(S)| = d|S|$.

- Let $\mathcal{M}_{2m}$ denote the set of all $(2m-1)!! = \frac{(2m)!}{2^m m!}$ perfect matchings on $[2m]$. A uniformly random matching $M \sim \mathrm{Unif}(\mathcal{M}_{2m})$ induces the configuration-model $d$-regular multigraph $\pi(M) \sim \mathrm{CM}_{n,d}$.
- Let $\mathcal{M}_{2m}^{\mathrm{simp}} \subseteq \mathcal{M}_{2m}$ be the subset of matchings whose projected graph $\pi(M)$ is *simple* (no self-loops and no parallel edges). Since every simple $d$-regular graph on $[n]$ has exactly $(d!)^n$ preimages in $\mathcal{M}_{2m}^{\mathrm{simp}}$, projecting $M \sim \mathrm{Unif}(\mathcal{M}_{2m}^{\mathrm{simp}})$ yields the **exact** uniform distribution $\mathcal{G}_{n,d}$.
- By the classical Bollobás–Bender–Canfield theorem, as $n \to \infty$ with $d$ fixed,
  $$p_{\mathrm{simp}}(n, d) := \frac{|\mathcal{M}_{2m}^{\mathrm{simp}}|}{|\mathcal{M}_{2m}|} = \mathbb{P}_{M \sim \mathrm{CM}_{n,d}}\!\left(M \in \mathcal{M}_{2m}^{\mathrm{simp}}\right) \longrightarrow \exp\!\left(-\frac{d^2 - 1}{4}\right) > 0.$$
  In particular, for all sufficiently large $n \ge n_0(d)$, $p_{\mathrm{simp}}(n, d) \ge \frac{1}{2}\exp\big(-\frac{d^2-1}{4}\big) > 0$.

### 2.1. The Lazy Random-Transposition Walk and Simple 2-Switch Chain $Q_{\mathrm{simp}}$

For any transposition $\tau = (a, b) \in S_{2m}$ ($1 \le a < b \le 2m$) and matching $M \in \mathcal{M}_{2m}$, let $\tau(M)$ be the matching obtained by swapping the labels $a$ and $b$:
- If $\{a, b\} \in M$, then $\tau(M) = M$.
- If $\{a, u\}, \{b, v\} \in M$ are distinct edges, then $\tau(M) = \big(M \setminus \{\{a,u\}, \{b,v\}\}\big) \cup \{\{b,u\}, \{a,v\}\}$ (a single **2-switch**).

Let $T_{\mathrm{tr}}$ denote the uniform random-transposition Markov operator on $L^2(\mathcal{M}_{2m})$:
$$(T_{\mathrm{tr}} f)(M) := \frac{1}{\binom{2m}{2}} \sum_{1 \le a < b \le 2m} f(\tau_{a,b}(M)).$$
Because $T_{\mathrm{tr}}$ is symmetric with respect to the uniform measure on $\mathcal{M}_{2m}$, its Dirichlet form is
$$\mathcal{E}_{T_{\mathrm{tr}}}(f, f) := \frac{1}{2} \mathbb{E}_{M \sim \mathrm{CM}_{n,d},\; \tau}\!\left[\|f(M) - f(\tau(M))\|^2\right] = \langle f,\, (I - T_{\mathrm{tr}}) f \rangle_{L^2(\mathcal{M}_{2m})}.$$

**Definition 2.1 (Lazy Simple 2-Switch Chain $Q_{\mathrm{simp}}$ on $\mathcal{M}_{2m}^{\mathrm{simp}}$).**  
Start at $M^{(0)} \sim \mathrm{Unif}(\mathcal{M}_{2m}^{\mathrm{simp}})$. At each step $t = 1, 2, \dots, T$:
1. Sample a uniformly random transposition $\tau_t = (a_t, b_t)$ on $[2m]$ and an independent fair coin $b_t \in \{0, 1\}$.
2. If $b_t = 1$ and $\tau_t(M^{(t-1)}) \in \mathcal{M}_{2m}^{\mathrm{simp}}$, set $M^{(t)} := \tau_t(M^{(t-1)})$; otherwise set $M^{(t)} := M^{(t-1)}$.

For every fixed transposition $\tau$, the transition kernel $K_\tau^{\mathrm{simp}}$ (move to $\tau(M)$ with probability $1/2$ if $\tau(M) \in \mathcal{M}_{2m}^{\mathrm{simp}}$, else stay at $M$) is symmetric on $\mathcal{M}_{2m}^{\mathrm{simp}}$ because $\tau^2 = \mathrm{id}$ implies $M \in \mathcal{M}_{2m}^{\mathrm{simp}}, \tau(M) \in \mathcal{M}_{2m}^{\mathrm{simp}} \iff \tau(M)$ and $\tau(\tau(M)) = M$ are both in $\mathcal{M}_{2m}^{\mathrm{simp}}$. Hence:
- Every $M^{(t)}$ is **exact** $\mathrm{Unif}(\mathcal{M}_{2m}^{\mathrm{simp}})$, so every $G^{(t)} = \pi(M^{(t)})$ has the **exact** distribution $\mathcal{G}_{n,d}$;
- Every adjacent pair $(G^{(t-1)}, G^{(t)})$ differs by **at most one simple 2-switch** (symmetric difference of at most $4$ edges).

Let the **simple-switching Dirichlet form** of a map $f: \mathcal{M}_{2m}^{\mathrm{simp}} \to \mathbb{R}^n$ be
$$\mathcal{E}_{\mathrm{simp}}(f, f) := \frac{1}{2} \mathbb{E}_{M \sim \mathrm{Unif}(\mathcal{M}_{2m}^{\mathrm{simp}}),\; \tau}\!\left[\|f(M) - f(\tau(M))\|^2 \, \mathbf{1}_{\{\tau(M) \in \mathcal{M}_{2m}^{\mathrm{simp}}\}}\right].$$
We say $f$ has **simple-switching influence at most $\kappa$** if $\mathcal{E}_{\mathrm{simp}}(f, f) \le \frac{\kappa}{m} \mathbb{E}_{M \sim \mathrm{Unif}(\mathcal{M}_{2m}^{\mathrm{simp}})}[\|f(M)\|^2]$.

---

## 3. Theorem 1: Optimal Switching-Stable, Low-Degree, and Local Barriers Directly on $\mathcal{G}_{n,d}$

We adopt the standard near-indicator rounding map $V_f^\eta$ of Gamarnik–Jagannath–Wein / Wein (`arXiv:2010.06563`, Definition 1.1): given $f: \mathcal{M}_{2m}^{\mathrm{simp}} \times \Omega \to \mathbb{R}^n$ and $\eta > 0$, set $A := \{v \in [n] : f_v(M,\omega) \ge 1\}$, $\widetilde{A} := \{v \in A : v \text{ has no neighbor in } A \text{ in } \pi(M)\}$, $B := \{v \in [n] : f_v(M,\omega) \in (1/2, 1)\}$, and
$$V_f^\eta(M, \omega) := \begin{cases} \widetilde{A} & \text{if } |A \setminus \widetilde{A}| + |B| \le \eta n, \\ \emptyset & \text{otherwise.} \end{cases}$$
A randomized algorithm $f(M, \omega)$ is said to **$(k, \delta, \gamma, \eta)$-optimize** independent set on $\mathcal{G}_{n,d}$ if $\mathbb{E}_{M,\omega}[\|f(M,\omega)\|^2] \le \gamma k$ and $\mathbb{P}_{M,\omega}[|V_f^\eta(M,\omega)| \ge k] \ge 1 - \delta$ for $M \sim \mathrm{Unif}(\mathcal{M}_{2m}^{\mathrm{simp}})$.

A map $f: \mathcal{M}_{2m} \to \mathbb{R}^n$ is a **degree-$D$ matching polynomial** if each coordinate $f_v(M)$ is a multivariate polynomial of degree at most $D$ in the matching indicators $\{X_{\{a,b\}}(M) = \mathbf{1}_{\{\{a,b\} \in M\}}\}_{1 \le a < b \le 2m}$. Since every entry of the multigraph adjacency matrix $A_G$ is linear in $X$ ($A_{uv} = \sum_{a \in H(u), b \in H(v)} X_{\{a,b\}}$), every degree-$D$ polynomial in the adjacency matrix $A_G$ is a degree-$D$ matching polynomial. Equivalently, $f_v$ lies in the degree-$\le D$ polynomial subspace
$$V_{\le D} := \operatorname{span}_{\mathbb{R}}\!\left\{\mathbf{1}_{\{E \subseteq M\}} : E \text{ is a partial matching of } [2m] \text{ with } |E| \le D\right\} \subseteq L^2(\mathcal{M}_{2m}).$$

### 3.1. Lemma 1.1: Exact Spectral Dirichlet Inequality on $\mathcal{M}_{2m}$

**Lemma 1.1 (Exact Spectral Dirichlet Bound for Degree-$D$ Matching Polynomials).**  
*For every integer $m \ge 2$, every $1 \le D \le m - 1$, and every $f: \mathcal{M}_{2m} \to \mathbb{R}^n$ whose coordinates lie in $V_{\le D}$,*
$$\mathcal{E}_{T_{\mathrm{tr}}}(f, f) = \langle f,\, (I - T_{\mathrm{tr}}) f \rangle_{L^2(\mathcal{M}_{2m})} \le \frac{4Dm - D^2 - D}{m(2m - 1)} \, \mathbb{E}_{M \sim \mathrm{CM}_{n,d}}\!\left[\|f(M)\|^2\right] \le \frac{2D}{m - 1/2} \, \mathbb{E}_{M \sim \mathrm{CM}_{n,d}}\!\left[\|f(M)\|^2\right].$$
*Moreover, the constant $\lambda^*(m, D) := \frac{4Dm - D^2 - D}{m(2m-1)}$ is **exact** (attained by a nonzero eigenfunction in $V_{\le D}$ for every $1 \le D \le m - 1$).*

**Proof.**  
By linearity across coordinates $f_1, \dots, f_n$, it suffices to treat a scalar function $f \in V_{\le D}$. The symmetric group $S_{2m}$ acts transitively on $\mathcal{M}_{2m}$ with point stabilizer isomorphic to the hyperoctahedral group $B_m = S_2 \wr S_m$. Because $(S_{2m}, B_m)$ is a Gelfand pair, the permutation representation decomposes multiplicity-freely into Specht modules indexed by partitions of $2m$ with all parts even:
$$L^2(\mathcal{M}_{2m}) \cong \operatorname{Ind}_{B_m}^{S_{2m}}(\mathbf{1}) \cong \bigoplus_{\lambda \vdash m} S^{2\lambda},$$
where $2\lambda = (2\lambda_1, 2\lambda_2, \dots)$. Since $T_{\mathrm{tr}} = \frac{1}{\binom{2m}{2}} \sum_{\tau \in \mathcal{T}} \tau$ lies in the center of the group algebra $\mathbb{R}[S_{2m}]$ (where $\mathcal{T}$ is the conjugacy class of transpositions), Schur's lemma implies that $T_{\mathrm{tr}}$ acts as a scalar $\theta_{2\lambda}$ on each irreducible component $S^{2\lambda}$. By Frobenius's classical character formula for transpositions,
$$\theta_\mu = \frac{c(\mu)}{\binom{2m}{2}}, \qquad c(\mu) := \sum_{(i, j) \in \mu} (j - i) = \sum_{i \ge 1} \binom{\mu_i}{2} - \sum_{j \ge 1} \binom{\mu'_j}{2}.$$

Next, we identify which irreducibles $S^{2\lambda}$ can appear in $V_{\le D}$. For any partial matching $E$ of size $r \le D$, the indicator $\mathbf{1}_{\{E \subseteq M\}}$ is invariant under the subgroup $S_{2m - 2r}$ permuting the $2m - 2r$ vertices not incident to $E$. Thus the $S_{2m}$-module generated by $\{\mathbf{1}_{\{E \subseteq M\}} : |E| = r\}$ is a quotient of $\operatorname{Ind}_{S_{2m - 2r}}^{S_{2m}}(\mathbf{1})$. By Frobenius reciprocity and the branching rule of $S_{2m}$, an irreducible $S^\mu$ occurs in $\operatorname{Ind}_{S_{2m - 2r}}^{S_{2m}}(\mathbf{1})$ only if the Young diagram of $\mu$ contains the single-row diagram $(2m - 2r)$, which forces $\mu_1 \ge 2m - 2r \ge 2m - 2D$. Hence
$$V_{\le D} \subseteq \bigoplus_{\substack{\lambda \vdash m \\ 2\lambda_1 \ge 2m - 2D}} S^{2\lambda}.$$

Fix any $\mu = 2\lambda \vdash 2m$ with $\mu_1 = 2m - 2k$ ($0 \le k \le D$). The remaining $2k$ boxes sit in rows $i \ge 2$ as $k$ horizontal dominoes $\{(i, 2t-1), (i, 2t)\}$. Moving any domino from columns $(2t-1, 2t)$ with $t \ge 2$ to a new bottom row in columns $(1, 2)$ strictly decreases both column indices $j$ (from $\ge 3, 4$ to $1, 2$) and strictly increases the row index $i$, thereby strictly decreasing its contribution $(j-i)$ to $c(\mu)$. Consequently, among all even partitions $\mu = 2\lambda \vdash 2m$ with $\mu_1 = 2m - 2k$, $c(\mu)$ is uniquely minimized by the hook-like even partition $\mu^*(k) := (2m - 2k, 2, 2, \dots, 2)$ (with $k$ parts equal to $2$). Its content sum is
$$c(\mu^*(k)) = \binom{2m - 2k}{2} + \sum_{i=2}^{k+1} \big[(1 - i) + (2 - i)\big] = (m - k)(2m - 2k - 1) - k^2 = m(2m - 1) - 4km + k^2 + k.$$
Therefore, for every $2\lambda$ appearing in $V_{\le D}$,
$$1 - \theta_{2\lambda} = \frac{m(2m-1) - c(2\lambda)}{m(2m-1)} \le \frac{4km - k^2 - k}{m(2m - 1)}.$$
Since $\frac{d}{dk}(4km - k^2 - k) = 4m - 2k - 1 > 0$ for all $0 \le k \le m - 1$, the upper bound is strictly increasing in $k \in [0, D]$, attaining its maximum at $k = D$:
$$1 - \theta_{2\lambda} \le \frac{4Dm - D^2 - D}{m(2m - 1)} \le \frac{4Dm}{m(2m - 1)} = \frac{2D}{m - 1/2}.$$
Finally, $\mu^*(D)$ actually occurs in $V_{\le D}$ (since $\operatorname{Ind}_{S_{2m-2D} \times B_D}^{S_{2m}}(\mathbf{1})$ contains $\mu^*(D)$ with multiplicity $1$ by the Littlewood–Richardson rule and $V_{\le D}$ equals the image of that induced module in $L^2(\mathcal{M}_{2m})$), establishing exact sharpness. $\blacksquare$

*(Numerical certification: `verify.py` certifies exact rational PSD of $\lambda^*(m, D) G - E$ and explicit rational eigenvectors for $2m = 4, D = 1$ ($\lambda^* = 1$) and $2m = 6, D \in \{1, 2\}$ ($\lambda^* = 2/3, 6/5$), refutes the $D = 1$ bound on $V_{\le 2}$ as a negative control, and certifies $2m = 8, D \in \{1, 2, 3\}$ ($\lambda^* = 14/28, 26/28, 36/28$) to residual $< 2 \times 10^{-14}$.)*

### 3.2. Lemma 1.2: Reversible-Pair Entropy Potential on Simple 2-Switches $Q_{\mathrm{simp}}$

Call a pair $(M, M') \in \mathcal{M}_{2m}^{\mathrm{simp}} \times \mathcal{M}_{2m}^{\mathrm{simp}}$ **$c$-bad** for a deterministic map $f: \mathcal{M}_{2m}^{\mathrm{simp}} \to \mathbb{R}^n$ if
$$\|f(M) - f(M')\|^2 \ge c \, \mathbb{E}_{\widetilde{M} \sim \mathrm{Unif}(\mathcal{M}_{2m}^{\mathrm{simp}})}\!\left[\|f(\widetilde{M})\|^2\right].$$
Let $E_{\mathrm{bad}}$ denote the (symmetric, irreflexive) set of $c$-bad pairs.

**Lemma 1.2 (Entropy Potential Stability on $Q_{\mathrm{simp}}$).**  
*Let $M^{(0)}, M^{(1)}, \dots, M^{(T)}$ be the length-$T$ lazy simple 2-switch chain $Q_{\mathrm{simp}}$ (Definition 2.1). For any deterministic $f: \mathcal{M}_{2m}^{\mathrm{simp}} \to \mathbb{R}^n$ and any $c > 0$,*
$$\mathbb{P}\!\left[\forall t \in [T],\; (M^{(t-1)}, M^{(t)}) \notin E_{\mathrm{bad}}\right] \ge \exp\!\left(-(\ln 2) T \, \mathbb{P}_{M \sim \mathrm{Unif}(\mathcal{M}_{2m}^{\mathrm{simp}}),\; \tau}\!\left[\tau(M) \in \mathcal{M}_{2m}^{\mathrm{simp}} \text{ and } (M, \tau(M)) \in E_{\mathrm{bad}}\right]\right).$$
*In particular, if $f$ has simple-switching influence at most $\kappa$, then*
$$\mathbb{P}\!\left[\text{no step of } M^{(0)}, \dots, M^{(T)} \text{ is } c\text{-bad}\right] \ge \exp\!\left(-\frac{2(\ln 2) \kappa T}{c m}\right).$$

**Proof.**  
Condition on any deterministic sequence of proposed transpositions $\boldsymbol{\tau} = (\tau_1, \dots, \tau_T)$. For $0 \le r \le T$ and $M \in \mathcal{M}_{2m}^{\mathrm{simp}}$, let $q_r(M)$ be the conditional probability (over the fair coins $b_{T-r+1}, \dots, b_T$) that steps $T - r + 1, \dots, T$ traverse no pair in $E_{\mathrm{bad}}$, given $M^{(T-r)} = M$. Then $q_0(M) \equiv 1$, and for $r \ge 1$ with $\tau := \tau_{T-r+1}$:
- If $\tau(M) \notin \mathcal{M}_{2m}^{\mathrm{simp}}$ or $\tau(M) = M$, the chain stays at $M$ deterministically, so $q_r(M) = q_{r-1}(M)$ and $-\ln q_r(M) = -\ln q_{r-1}(M)$.
- If $\tau(M) \in \mathcal{M}_{2m}^{\mathrm{simp}} \setminus \{M\}$ and $(M, \tau(M)) \notin E_{\mathrm{bad}}$, then $q_r(M) = \frac{1}{2} q_{r-1}(M) + \frac{1}{2} q_{r-1}(\tau(M))$, so by convexity of $x \mapsto -\ln x$,
  $$-\ln q_r(M) \le -\frac{1}{2}\ln q_{r-1}(M) - \frac{1}{2}\ln q_{r-1}(\tau(M)).$$
- If $\tau(M) \in \mathcal{M}_{2m}^{\mathrm{simp}} \setminus \{M\}$ and $(M, \tau(M)) \in E_{\mathrm{bad}}$, the walk survives the step iff $b_{T-r+1} = 0$, so $q_r(M) = \frac{1}{2} q_{r-1}(M)$ and $-\ln q_r(M) = \ln 2 - \ln q_{r-1}(M)$.

Because $\tau$ is an involution preserving $\mathcal{M}_{2m}^{\mathrm{simp}}$ on pairs $\{M, \tau(M)\}$ with both endpoints simple, averaging over $M \sim \mathrm{Unif}(\mathcal{M}_{2m}^{\mathrm{simp}})$ yields
$$-\mathbb{E}_M[\ln q_r(M)] \le (\ln 2) \, \mathbb{P}_M\!\left[\tau(M) \in \mathcal{M}_{2m}^{\mathrm{simp}} \text{ and } (M, \tau(M)) \in E_{\mathrm{bad}}\right] - \mathbb{E}_M[\ln q_{r-1}(M)].$$
Summing from $r = 1$ to $T$ and applying Jensen's inequality twice (first $\mathbb{E}_M[q_T(M)] \ge \exp(\mathbb{E}_M[\ln q_T(M)])$, then $\mathbb{E}_{\boldsymbol{\tau}}[\exp(-X)] \ge \exp(-\mathbb{E}_{\boldsymbol{\tau}}[X])$ over i.i.d. uniform $\tau_1, \dots, \tau_T$) yields the first inequality. By Markov's inequality on $\mathcal{E}_{\mathrm{simp}}(f, f) \le \frac{\kappa}{m} \mathbb{E}[\|f\|^2]$,
$$\mathbb{P}_{M, \tau}\!\left[\tau(M) \in \mathcal{M}_{2m}^{\mathrm{simp}},\; (M, \tau(M)) \in E_{\mathrm{bad}}\right] \le \frac{2 \mathcal{E}_{\mathrm{simp}}(f, f)}{c \, \mathbb{E}[\|f\|^2]} \le \frac{2\kappa}{c m},$$
giving the second inequality. $\blacksquare$

### 3.3. Lemma 1.3: Linear-Time Worst-Case Spread on $Q_{\mathrm{simp}}$

Let $\Phi := \frac{\ln d}{d} n$.

**Lemma 1.3 (Linear-Time Worst-Case Spread on $Q_{\mathrm{simp}}$).**  
*Fix constants $\varepsilon \in (0, 1)$ and $a > 0$. There exists $d_1(\varepsilon, a)$ such that for every $d \ge d_1(\varepsilon, a)$, all sufficiently large admissible $n$, EVERY deterministic starting simple matching $M_0 \in \mathcal{M}_{2m}^{\mathrm{simp}}$, and EVERY fixed vertex subset $S \subseteq [n]$ with $|S| \le a \Phi$, after $T_0 := m = dn/2$ steps of the lazy simple 2-switch chain $Q_{\mathrm{simp}}$ starting from $M^{(0)} = M_0$,*
$$\mathbb{P}\!\left[\exists \text{ independent set } S' \text{ in } \pi(M^{(T_0)}) \text{ with } |S \cap S'| \ge \varepsilon \Phi\right] \le \exp\!\left(-\frac{\varepsilon^2}{40} \Phi \ln d\right).$$

**Proof.**  
Fix a subset $U \subseteq S$ of size $|U| = \lceil \varepsilon \Phi \rceil =: b\Phi$ (so $b \in [\varepsilon, \varepsilon + o(1)]$), and let $r := |H(U)| = d|U| = b(\ln d) n$. For $s = 0, 1, \dots, T_0$, let
$$X_s := \left|M^{(s)} \cap \binom{H(U)}{2}\right|$$
be the number of edges of $M^{(s)}$ with both endpoints in $H(U)$; $U$ is independent in $\pi(M^{(T_0)})$ iff $X_{T_0} = 0$.

First, observe that $X_{s+1} - X_s \in \{-1, 0, +1\}$ deterministically: a transposition $\tau$ modifies at most two edges of $M^{(s)}$; if both modified edges lie inside $H(U)$, all four endpoints lie in $H(U)$ so any re-pairing still yields two edges inside $H(U)$ ($X_{s+1} = X_s$), while if at most one modified edge lies inside $H(U)$ then $X_s$ can change by at most $1$.

Let $x_* := \lfloor \frac{r^2}{32 m} \rfloor = \lfloor \frac{b^2}{16}\Phi \ln d \rfloor$. Consider any state $M^{(s)}$ with $X_s \le x_*$.
- **Upward transitions ($X_{s+1} = X_s + 1$):** There are exactly $r - 2X_s$ boundary edges $\{u_\ell, w_\ell\} \in M^{(s)}$ with $u_\ell \in H(U)$ and $w_\ell \notin H(U)$. For any ordered pair $(\ell_1, \ell_2)$ with $\ell_1 \neq \ell_2$, applying $\tau = (u_{\ell_1}, w_{\ell_2})$ replaces $\{u_{\ell_1}, w_{\ell_1}\}, \{u_{\ell_2}, w_{\ell_2}\}$ with $\{u_{\ell_1}, u_{\ell_2}\} \subseteq H(U)$ and $\{w_{\ell_1}, w_{\ell_2}\} \subseteq H(U)^c$, increasing $X_s$ by $+1$. Since $u_{\ell_1} \in H(U)$ and $w_{\ell_2} \notin H(U)$, these $(r - 2X_s)(r - 2X_s - 1)$ transpositions are all distinct. For each fixed $\ell_1$, $\tau(M^{(s)})$ fails simplicity only if $v(u_{\ell_2})$ lies in $\{v(u_{\ell_1})\} \cup N_{M^{(s)}}(v(u_{\ell_1}))$ (at most $d(d+1)$ half-edges) or $v(w_{\ell_2})$ lies in $\{v(w_{\ell_1})\} \cup N_{M^{(s)}}(v(w_{\ell_1}))$ (at most $d(d+1)$ half-edges), so at most $2d(d+1)(r - 2X_s)$ such transpositions are rejected. For $d$ sufficiently large so $b \frac{\ln d}{d} \le \frac{1}{2}$ (giving $2x_* \le \frac{r^2}{16m} \le \frac{r}{8}$) and $n$ sufficiently large so $2d(d+1) + 1 \le \frac{r}{8}$, we have $(r - 2X_s)(r - 2X_s - 1) - 2d(d+1)(r - 2X_s) \ge \frac{49}{64}r^2 - \frac{1}{4}r^2 = \frac{33}{64} r^2$, whence
  $$p_+(M^{(s)}) := \mathbb{P}(X_{s+1} = X_s + 1 \mid M^{(s)}) \ge \frac{1}{2} \cdot \frac{\frac{33}{64} r^2}{\binom{2m}{2}} \ge \frac{33}{256} \frac{r^2}{m^2} > \frac{r^2}{8 m^2}.$$
- **Downward transitions ($X_{s+1} = X_s - 1$):** Decreasing $X_s$ requires selecting one of the $2X_s$ half-edges of an internal edge in $H(U)$ and one of the at most $2m - r$ half-edges outside $H(U)$, so (even ignoring rejections)
  $$p_-(M^{(s)}) := \mathbb{P}(X_{s+1} = X_s - 1 \mid M^{(s)}) \le \frac{1}{2} \cdot \frac{2X_s(2m - r)}{\binom{2m}{2}} \le \frac{2 X_s}{2m - 1} \le \frac{r^2}{16 m (2m - 1)} \le \frac{r^2}{30 m^2}$$
  for all sufficiently large $n$.

Set $\theta := \frac{1}{2}$. Using the certified inequality $\frac{1 - e^{-1/2}}{8} - \frac{e^{1/2} - 1}{30} > 0.02755 > \frac{1}{40}$ (verified by `verify.py`), for every $M^{(s)}$ with $X_s \le x_*$,
$$\mathbb{E}\!\left[e^{-\theta X_{s+1}} \mid M^{(s)}\right] = e^{-\theta X_s}\!\left(1 - (1 - e^{-\theta}) p_+ + (e^\theta - 1) p_-\right) \le \left(1 - \frac{r^2}{40 m^2}\right) e^{-\theta X_s}.$$
If instead $X_s > x_*$, then $X_{s+1} \ge X_s - 1 \ge x_*$, so $e^{-\theta X_{s+1}} \le e^{-\theta x_*}$. Combining both cases yields, unconditionally for every $M^{(s)} \in \mathcal{M}_{2m}^{\mathrm{simp}}$,
$$\mathbb{E}\!\left[e^{-\theta X_{s+1}} \mid M^{(s)}\right] \le \left(1 - \frac{r^2}{40 m^2}\right) e^{-\theta X_s} + e^{-\theta x_*}.$$
Iterating $T_0 = m$ times from $e^{-\theta X_0} \le 1$ and using $\frac{r^2}{m} = 2 b^2 \Phi \ln d$ gives
$$\mathbb{P}(X_{T_0} = 0) \le \mathbb{E}[e^{-\theta X_{T_0}}] \le \left(1 - \frac{r^2}{40 m^2}\right)^m + m e^{-\theta x_*} \le \exp\!\left(-\frac{b^2}{20}\Phi\ln d\right) + m \exp\!\left(-\frac{b^2}{32}\Phi\ln d + \frac{1}{2}\right).$$
Finally, the number of subsets $U \subseteq S$ of size $b\Phi$ is at most $\binom{\lfloor a\Phi \rfloor}{b\Phi} \le \left(\frac{e a}{b}\right)^{b\Phi} = \exp\big(b\Phi \ln\frac{ea}{b}\big) = \exp\big(o_d(\Phi\ln d)\big)$. Taking a union bound over all such $U \subseteq S$, for $d \ge d_1(\varepsilon, a)$ and large $n$, the total probability is at most $\exp\big(-\frac{\varepsilon^2}{40}\Phi \ln d\big)$. $\blacksquare$

### 3.4. Theorem 1A: Coupled Sequential $K$-Tuple OGP on Simple $d$-Regular Graphs $\mathcal{G}_{n,d}$

We first record the elementary single-graph maximum independent set bound in $\mathcal{G}_{n,d}$: for any $\varepsilon > 0$ and sufficiently large $d$, the probability that $G \sim \mathcal{G}_{n,d}$ has an independent set of size $k = \lceil (2+\varepsilon)\Phi \rceil$ is bounded by $p_{\mathrm{simp}}(n,d)^{-1} \binom{n}{k} \mathbb{P}_{\mathrm{CM}_{n,d}}(S \text{ indep.}) \le O_d(1) \exp\big(\Phi \ln d (2 + \varepsilon - \frac{(2+\varepsilon)^2}{2} + o_d(1))\big) = \exp(-\Omega(n))$, since $2 + \varepsilon - \frac{(2+\varepsilon)^2}{2} = -\varepsilon - \frac{\varepsilon^2}{2} < 0$.

**Theorem 1A (Coupled Sequential $K$-Tuple Forbidden Structure on $Q_{\mathrm{simp}}$).**  
*Fix $\varepsilon \in (0, 1)$, let $K := \lceil 1 + 6/\varepsilon^2 \rceil$, and let $M^{(0)}, M^{(1)}, \dots, M^{(T)}$ be the lazy simple 2-switch chain $Q_{\mathrm{simp}}$ of length $T := (K - 1) m$. There exists $d_2(\varepsilon)$ such that for every $d \ge d_2(\varepsilon)$, with probability $1 - \exp(-\Omega(n))$, there does NOT exist a sequence of vertex subsets $S_1, \dots, S_K \subseteq [n]$ and timestamps $0 \le t_1 < t_2 < \dots < t_K \le T$ satisfying:*
1. *$S_k$ is an independent set in $\pi(M^{(t_k)})$ for all $k \in [K]$;*
2. *$(1 + \varepsilon)\Phi \le |S_k| \le (2 + \varepsilon)\Phi$ for all $k \in [K]$;*
3. *$|S_k \setminus \bigcup_{\ell < k} S_\ell| \in \big[\frac{\varepsilon}{4}\Phi,\; \frac{\varepsilon}{2}\Phi\big]$ for all $2 \le k \le K$.*

**Proof.**  
Let $\mathcal{F}(M^{(0)}, \dots, M^{(T)})$ denote the existence of such a forbidden tuple $(S_1,\dots,S_K;\, t_1,\dots,t_K)$.

**Step 1 (Rejection-set decoupling).**  
Let $J_{\mathrm{rej}} \subseteq [T]$ be the random set of steps $t \in [T]$ at which $b_t = 1$ and $\tau_t(M^{(t-1)}) \notin \mathcal{M}_{2m}^{\mathrm{simp}}$, and let $R := |J_{\mathrm{rej}}|$. At any step $t$, conditioned on $M^{(t-1)} \in \mathcal{M}_{2m}^{\mathrm{simp}}$, each half-edge $a \in [2m]$ (incident to vertex $u$ and matched to vertex $v$) has at most $2d$ half-edges $b$ creating a self-loop ($v(b) \in \{u, v\}$) and at most $2d^2$ half-edges $b$ creating a parallel edge ($v(b) \in N(v)$ or $v(\text{partner}(b)) \in N(u)$), hence at most $\frac{1}{2}(2m) \cdot 2d(d+1) = d^2(d+1)n$ unordered bad pairs $\{a, b\}$ out of $\binom{dn}{2}$. Therefore, uniformly conditioned on the past,
$$\mathbb{P}(t \in J_{\mathrm{rej}} \mid M^{(0)}, \dots, M^{(t-1)}) \le \frac{1}{2} \cdot \frac{d^2(d+1)n}{\binom{dn}{2}} = \frac{d(d+1)}{dn - 1} \le \frac{2(d+1)}{n} \qquad (dn \ge 2).$$
Hence $R$ is stochastically dominated by $\mathrm{Bin}\big(T, \frac{2(d+1)}{n}\big)$ with mean $\mu_R = (K-1)d(d+1) = O_{K,d}(1)$. Setting $r_0 := \lfloor \frac{1}{64}\Phi \rfloor$,
$$\mathbb{P}(R > r_0) \le \binom{T}{r_0} \left(\frac{2(d+1)}{n}\right)^{r_0} \le \left(\frac{e \mu_R}{r_0}\right)^{r_0} = \exp\big(-\Omega(n \ln n)\big).$$
For every fixed subset $J \subseteq [T]$, define the *deterministic-skip* unconstrained walk $\widetilde{M}_J^{(0)} := M^{(0)}$ and, for $t = 1, \dots, T$,
$$\widetilde{M}_J^{(t)} := \begin{cases} \widetilde{M}_J^{(t-1)} & \text{if } t \in J \text{ or } b_t = 0, \\ \tau_t(\widetilde{M}_J^{(t-1)}) & \text{if } t \notin J \text{ and } b_t = 1. \end{cases}$$
Crucially, $\widetilde{M}_J^{(t)} = \Pi_{J, t}(M^{(0)})$ where the random permutations $\Pi_{J, t} \in S_{2m}$ depend **only** on $(\tau_s, b_s)_{s \notin J}$ and are **completely independent** of $M^{(0)}$. On the event $\{J_{\mathrm{rej}} = J\}$, we have $M^{(t)} = \widetilde{M}_J^{(t)}$ for all $0 \le t \le T$. Since $\sum_{j=0}^{r_0} \binom{T}{j} \le (r_0 + 1)\big(\frac{eT}{r_0}\big)^{r_0} \le \exp\big((\frac{1}{32} + o_d(1))\Phi \ln d\big)$ (using $\frac{eT}{r_0} = \frac{32 e (K-1) d^2}{\ln d}(1+o(1))$), conditioning on $M^{(0)} \in \mathcal{M}_{2m}^{\mathrm{simp}}$ yields
$$\mathbb{P}_{\mathcal{M}_{2m}^{\mathrm{simp}}}(\mathcal{F}) \le \exp(-\Omega(n\ln n)) + \frac{1}{p_{\mathrm{simp}}(n,d)} \sum_{\substack{J \subseteq [T] \\ |J| \le r_0}} \mathbb{P}_{\mathrm{CM}_{n,d}}\!\left(\mathcal{F}(\widetilde{M}_J^{(0)}, \dots, \widetilde{M}_J^{(T)})\right).$$

**Step 2 (Entropy count and half-edge collision control for a fixed $J$).**  
Fix $J \subseteq [T]$ with $|J| \le r_0$. Write $|S_k| = a_k \Phi$, $U_k := S_k \setminus \bigcup_{\ell < k} S_\ell$ with $|U_k| = b_k \Phi$ ($U_1 = S_1$), and $|\bigcup_{k=1}^K S_k| = c\Phi \le C_{\max}\Phi$, where $C_{\max} := (2+\varepsilon) + (K-1)\frac{\varepsilon}{2}$. There are at most $n^{2K} (T+1)^K = \exp(O_K(\ln n))$ choices for $(\{a_k\}, \{b_k\}, \{t_k\})$. For fixed sizes, the number of tuples $(S_1, \dots, S_K)$ is at most
$$\binom{n}{a_1\Phi} \prod_{k=2}^K \binom{n}{b_k\Phi}\binom{c\Phi}{(a_k - b_k)\Phi} \le \exp\!\left\{\left(a_1 + \sum_{k=2}^K b_k + o_d(1)\right)\Phi\ln d\right\}.$$

Fix $(S_1, \dots, S_K)$ and $0 \le t_1 < \dots < t_K \le T$, and define the pulled-back half-edge sets
$$\widetilde{H}_k := \Pi_{J, t_k}^{-1}\big(H(S_k)\big), \qquad \widetilde{U}_k := \widetilde{H}_k \setminus \bigcup_{\ell < k} \widetilde{H}_\ell, \qquad W := \bigcup_{k=1}^K \widetilde{H}_k.$$
Then $S_k$ is independent in $\pi(\widetilde{M}_J^{(t_k)})$ iff $M^{(0)}$ contains no edge inside $\widetilde{H}_k$. Observe that for every $2 \le k \le K$ and every $1 \le \ell < k$, applying $\Pi_{J, t_\ell}$ gives
$$\left|\Pi_{J, t_k}^{-1}\big(H(U_k)\big) \cap \Pi_{J, t_\ell}^{-1}\big(H(S_\ell)\big)\right| = \left|\Sigma_{J, \ell \to k}^{-1}\big(H(U_k)\big) \cap H(S_\ell)\right|,$$
where $\Sigma_{J, \ell \to k} := \Pi_{J, t_k} \circ \Pi_{J, t_\ell}^{-1}$ is a product of at most $T$ i.i.d. lazy random transpositions, and $H(U_k) \cap H(S_\ell) = \emptyset$. Starting from $Z_0 = 0$, at each transposition step the intersection size $Z_s$ increases by $+1$ only if the transposition picks one element in $\Sigma_s^{-1}(H(U_k)) \setminus H(S_\ell)$ and one in $H(S_\ell) \setminus \Sigma_s^{-1}(H(U_k))$, which has probability at most $\frac{1}{2}\frac{|H(U_k)||H(S_\ell)|}{\binom{2m}{2}} \le \frac{2 C_{\max}^2 (\ln d)^2}{d^2}$ (for large $n$). Thus $Z_{t_k - t_\ell}$ is stochastically dominated by $\mathrm{Bin}\big(T, \frac{2 C_{\max}^2 (\ln d)^2}{d^2}\big)$, with mean $\mu_{\mathrm{col}} \le (K-1) C_{\max}^2 \frac{(\ln d)^2}{d} n$.

Set $\delta_{\mathrm{col}} := \frac{\varepsilon}{16 K}$. Since $|H(U_k)| = b_k (\ln d) n \ge \frac{\varepsilon}{4}(\ln d) n$, the Chernoff bound $\mathbb{P}(\mathrm{Bin} \ge r) \le (e \mu / r)^r$ gives
$$\mathbb{P}\!\left(\left|\Sigma_{J, \ell \to k}^{-1}(H(U_k)) \cap H(S_\ell)\right| \ge \delta_{\mathrm{col}} |H(U_k)|\right) \le \left(\frac{64 e K(K-1) C_{\max}^2 \ln d}{\varepsilon^2 d}\right)^{\frac{\varepsilon^2}{64 K} (\ln d) n} = \exp\!\left(-\frac{\varepsilon^2}{64 K}(1 - o_d(1))(\ln d)^2 n\right).$$
Because $(\ln d)^2 n = d \cdot \Phi \ln d$ exceeds the combined entropy of $(J, S_1,\dots,S_K, t_1,\dots,t_K)$ by a factor of $\Theta(d)$, the union bound over all $\binom{K}{2}$ pairs $(\ell, k)$ shows that the collision-failure event $\mathcal{B}_{\mathrm{col}}$ contributes at most $\exp(-\Omega((\ln d)^2 n))$ to the expected count. On $\overline{\mathcal{B}_{\mathrm{col}}}$, every $k \ge 2$ satisfies
$$\widetilde{b}_k := \frac{|\widetilde{U}_k|}{d\Phi} \in \left[\left(1 - \frac{\varepsilon}{16}\right) b_k,\; a_k\right].$$

**Step 3 (Single-matching sequential exposure on $M^{(0)} \sim \mathrm{CM}_{n,d}$).**  
Condition on any realization of $(\Pi_{J, t_1}, \dots, \Pi_{J, t_K}) \in \overline{\mathcal{B}_{\mathrm{col}}}$. Since $M^{(0)} \sim \mathrm{Unif}(\mathcal{M}_{2m})$ is independent of $\Pi_{J,\cdot}$, the event $\bigcap_{k=1}^K \{S_k \text{ indep. in } \pi(\widetilde{M}_J^{(t_k)})\}$ is precisely $\{M^{(0)} \cap E_{\mathrm{forb}} = \emptyset\}$, where $E_{\mathrm{forb}} := \bigcup_{k=1}^K \binom{\widetilde{H}_k}{2}$. Because the sets $\widetilde{U}_1, \dots, \widetilde{U}_K$ are pairwise disjoint and $x \mapsto x(2a_k - x)$ is strictly increasing on $[0, a_k]$,
$$|E_{\mathrm{forb}}| \ge \binom{|\widetilde{H}_1|}{2} + \sum_{k=2}^K \left[\binom{|\widetilde{U}_k|}{2} + |\widetilde{U}_k|\big(|\widetilde{H}_k| - |\widetilde{U}_k|\big)\right] \ge \frac{1}{2}(\ln d)^2 n^2 \left[a_1^2 + \sum_{k=2}^K \widetilde{b}_k (2 a_k - \widetilde{b}_k)\right] - O(w),$$
where $w := |W| \le C_W (\ln d) n$ with $C_W := K(2+\varepsilon)$.

Let $L := \big|M^{(0)} \cap \binom{W}{2}\big|$ and set $L_0 := \lceil 10 C_W^2 \Phi \ln d \rceil$. First, since $\frac{w^2}{2m} \le C_W^2 \Phi \ln d$,
$$\mathbb{P}(L \ge L_0) \le \binom{\binom{w}{2}}{L_0} \frac{(2m - 2L_0 - 1)!!}{(2m - 1)!!} \le \left(\frac{e w^2}{2 L_0 (2m - 2L_0)}\right)^{L_0} \le \left(\frac{e}{19}\right)^{L_0} \le \exp\!\left(-10 C_W^2 \Phi \ln d\right),$$
which dominates the total entropy $\exp(O_K(\Phi\ln d))$ since $10 C_W^2 > C_W$.

Second, to bound $\mathbb{P}_{M^{(0)}}(M^{(0)} \cap E_{\mathrm{forb}} = \emptyset \text{ and } L < L_0)$ rigorously without conditioning on future matching events, we use a **predictable survival supermartingale** during sequential half-edge exposure. Order $W = \{v_1, \dots, v_w\}$ and reveal the matching partners of $v_1, \dots, v_w$ in $M^{(0)}$ one by one; let $\mathcal{F}_i$ denote the $\sigma$-algebra generated by the matching edges revealed during steps $1, \dots, i$ ($\mathcal{F}_0$ trivial). At step $i \in \{1, \dots, w\}$, let $A_{i-1} \subseteq W$ be the **$\mathcal{F}_{i-1}$-measurable** set of vertices in $W$ already matched during steps $1, \dots, i - 1$, and define the **$\mathcal{F}_{i-1}$-measurable** (predictable) random variables
$$I_i := \mathbf{1}_{\{v_i \notin A_{i-1}\}}, \qquad D_i := \big|\{v_\ell \in N_{E_{\mathrm{forb}}}(v_i) : \ell > i \text{ and } v_\ell \notin A_{i-1}\}\big|.$$
Let $Y_i := \mathbf{1}_{\{\text{step } i \text{ reveals no edge in } E_{\mathrm{forb}}\}}$ (so $Y_i = 1$ deterministically if $I_i = 0$). Whenever $I_i = 1$, conditioned on $\mathcal{F}_{i-1}$ (which has revealed $s_{i-1} \le i - 1$ edges of $M^{(0)}$), the partner of $v_i$ is uniformly distributed over the $2m - 2s_{i-1} - 1 < 2m$ remaining unmatched half-edges, among which all $D_i$ vertices counted in $D_i$ are currently unmatched and distinct from $v_i$. Hence, almost surely for both $I_i = 0$ and $I_i = 1$,
$$\mathbb{P}(Y_i = 1 \mid \mathcal{F}_{i-1}) \;\le\; \left(1 - \frac{D_i}{2m}\right)^{I_i} \;\le\; \exp\!\left(-\frac{I_i D_i}{2m}\right).$$
Define $Z_0 := 1$ and, for $i = 1, \dots, w$,
$$Z_i := \left(\prod_{j=1}^{i} Y_j\right) \exp\!\left(+\frac{1}{2m} \sum_{j=1}^{i} I_j D_j\right) \;\ge\; 0.$$
Because $I_i$ and $D_i$ are $\mathcal{F}_{i-1}$-measurable,
$$\mathbb{E}[Z_i \mid \mathcal{F}_{i-1}] = Z_{i-1} \exp\!\left(+\frac{I_i D_i}{2m}\right) \mathbb{P}(Y_i = 1 \mid \mathcal{F}_{i-1}) \;\le\; Z_{i-1} \qquad \text{a.s.},$$
so $(Z_i)_{i=0}^w$ is a nonnegative supermartingale and $\mathbb{E}[Z_w] \le Z_0 = 1$.

Now let $d_j^+ := |\{v_\ell \in N_{E_{\mathrm{forb}}}(v_j) : \ell > j\}|$, so $\sum_{j=1}^w d_j^+ = |E_{\mathrm{forb}}|$. Deterministically on the event $\{L < L_0\}$:
1. every skipped index $j$ ($I_j = 0$) corresponds to a distinct internal edge in $M^{(0)} \cap \binom{W}{2}$ matching $v_j$ to an earlier vertex in $W$, so $|\{j \in [w] : I_j = 0\}| = L < L_0$ and $\sum_{j : I_j = 0} d_j^+ \le L w < L_0 w$;
2. for every unskipped index $j$ ($I_j = 1$), every vertex in $A_{j-1} \cap \{v_{j+1}, \dots, v_w\}$ was matched to an earlier vertex in $\{v_1, \dots, v_{j-1}\} \subseteq W$, forming a distinct internal edge in $M^{(0)} \cap \binom{W}{2}$, so $|A_{j-1} \cap \{v_{j+1}, \dots, v_w\}| \le L < L_0$ and hence $D_j \ge d_j^+ - L_0$.

Summing over $j = 1, \dots, w$ shows that on the event $\{M^{(0)} \cap E_{\mathrm{forb}} = \emptyset\} \cap \{L < L_0\}$ we have $\prod_{j=1}^w Y_j = 1$ and $\sum_{j=1}^w I_j D_j \ge |E_{\mathrm{forb}}| - 2 L_0 w$ deterministically, whence
$$Z_w \;\ge\; \exp\!\left(+\frac{|E_{\mathrm{forb}}| - 2 L_0 w}{2m}\right) \mathbf{1}_{\{M^{(0)} \cap E_{\mathrm{forb}} = \emptyset \text{ and } L < L_0\}}.$$
Taking expectations and using $\mathbb{E}[Z_w] \le 1$ yields unconditionally
$$\mathbb{P}_{M^{(0)}}\!\left(M^{(0)} \cap E_{\mathrm{forb}} = \emptyset \text{ and } L < L_0\right) \;\le\; \exp\!\left(-\frac{|E_{\mathrm{forb}}| - 2 L_0 w}{2m}\right).$$
Observe that $\frac{2 L_0 w}{2m} = O_K\!\left(\frac{\ln d}{d}\right)\Phi \ln d = o_d(\Phi \ln d)$, while $\frac{(\ln d)^2 n^2}{2m} = \Phi \ln d$.

**Step 4 (Combining the exponents).**  
Using $\widetilde{b}_k \ge (1 - \frac{\varepsilon}{16}) b_k$, $a_k \ge 1 + \varepsilon$, $b_k \in [\frac{\varepsilon}{4}, \frac{\varepsilon}{2}]$, and the exact inequality (certified in `verify.py`)
$$\left(1 - \frac{\varepsilon}{16}\right)\left(a_k - \frac{b_k}{2}\right) - 1 \ge \left(1 - \frac{\varepsilon}{16}\right)\left(1 + \frac{3\varepsilon}{4}\right) - 1 = \frac{44 - 3\varepsilon}{64}\varepsilon \ge \frac{41}{64}\varepsilon > \frac{\varepsilon}{2} \qquad \forall \varepsilon \in (0, 1),$$
we obtain $\widetilde{b}_k(a_k - \frac{\widetilde{b}_k}{2}) - b_k \ge b_k \cdot \frac{\varepsilon}{2} \ge \frac{\varepsilon^2}{8}$ for each $k = 2, \dots, K$. With $K - 1 \ge 6/\varepsilon^2$ and $\sup_{a_1} (a_1 - a_1^2/2) = \frac{1}{2}$, the combined exponential rate (including the $\frac{1}{32}\Phi\ln d$ entropy of $J$) is at most
$$E_{\mathrm{tot}} \le \frac{1}{32} + \frac{1}{2} - \frac{6}{\varepsilon^2}\cdot \frac{\varepsilon^2}{8} + o_d(1) + o(1) = -\frac{7}{32} + o_d(1) + o(1) < -\frac{1}{8}$$
for all $d \ge d_2(\varepsilon)$ and sufficiently large $n$. Dividing by $p_{\mathrm{simp}}(n, d) = \Theta_d(1)$ completes the proof by Markov's inequality. $\blacksquare$

### 3.5. Theorem 1B and Corollaries: Switching-Stable, Linear-Degree Polynomial, and Local Hardness on $\mathcal{G}_{n,d}$

**Theorem 1B (Switching-Stable Algorithmic Barrier on $\mathcal{G}_{n,d}$).**  
*For every $\varepsilon > 0$, there exists $d^*(\varepsilon)$ such that for every $d \ge d^*(\varepsilon)$, there exist constants $\eta, C_1, C_2 > 0$ (depending only on $\varepsilon, d$) such that for all sufficiently large admissible $n$, every $\gamma \ge 1$, every switching-influence parameter $1 \le \kappa \le \frac{C_1 n}{\gamma}$, and every $\delta \le \exp(-C_2 \gamma \kappa - 2\ln n)$, there is NO randomized algorithm $f(M, \omega)$ with simple-switching influence at most $\kappa$ (in expectation over $\omega$) that $(k, \delta, \gamma, \eta)$-optimizes the independent set problem on $\mathcal{G}_{n,d}$ at $k = (1 + \varepsilon)\frac{\ln d}{d} n$.*

**Proof.**  
Without loss of generality assume $\varepsilon \in (0, 1/2)$ (replacing $\varepsilon$ by $\min(\varepsilon, 1/2)$ only weakens the target size $k$). Set $K := \lceil 1 + 6/\varepsilon^2 \rceil$, $T := (K - 1) m$, and $\eta := \frac{\varepsilon \ln d}{16 d}$. Suppose for contradiction that such a randomized algorithm $f(M, \omega)$ exists. By Markov's inequality over the random seed $\omega$ (requiring all three quantities $\mathbb{E}_M[\|f\|^2]$, $\mathbb{P}_M[|V_f^\eta| < k]$, and $\mathcal{E}_{\mathrm{simp}}(f, f)$ to be at most $4$ times their $\omega$-expectations, each failing with probability $\le 1/4$, total $< 1$), there exists a deterministic seed $\omega^*$ such that $f(\cdot) := f(\cdot, \omega^*)$ satisfies
$$\mathbb{E}_M[\|f(M)\|^2] \le 4\gamma(1+\varepsilon)\Phi, \qquad \mathbb{P}_M[|V_f^\eta(M)| < (1+\varepsilon)\Phi] \le 4\delta, \qquad \mathcal{E}_{\mathrm{simp}}(f, f) \le \frac{4\kappa}{m} \cdot \gamma(1+\varepsilon)\Phi.$$
Set the fixed normalization ceiling $B_0 := 4\gamma(1+\varepsilon)\Phi$ and define a pair $(M, M')$ to be **$c$-bad** if $\|f(M) - f(M')\|^2 \ge c B_0$. By Markov's inequality on $\mathcal{E}_{\mathrm{simp}}(f, f)$,
$$\mathbb{P}_{M, \tau}\!\left[\tau(M) \in \mathcal{M}_{2m}^{\mathrm{simp}},\; (M, \tau(M)) \text{ is } c\text{-bad}\right] \le \frac{2 \mathcal{E}_{\mathrm{simp}}(f, f)}{c B_0} \le \frac{2\kappa}{c m},$$
which feeds directly into Lemma 1.2 regardless of whether $\mathbb{E}_M[\|f\|^2]$ is smaller than $B_0$.

Sample $M^{(0)}, \dots, M^{(T)}$ from $Q_{\mathrm{simp}}$, set $U_t := V_f^\eta(M^{(t)})$, and define the greedy selection process: $S_1 := U_0$, and for $k = 2, \dots, K$, let $t_k := \min\{t \le T : |U_t \setminus \bigcup_{\ell < k} S_\ell| \ge \frac{\varepsilon}{4}\Phi\}$ and $S_k := U_{t_k}$. Consider the three events:
- **(E1):** $(1+\varepsilon)\Phi \le |U_t| \le (2+\varepsilon)\Phi$ for all $0 \le t \le T$, and the process $S_1, \dots, S_K$ succeeds by time $T$;
- **(E2):** No step $(M^{(t-1)}, M^{(t)})$ ($1 \le t \le T$) is $c$-bad for $f$, where $c := \frac{\varepsilon}{128 \gamma (1+\varepsilon)}$;
- **(E3):** The forbidden structure of Theorem 1A does not occur.

By Lemma 1.2, $\mathbb{P}(\mathrm{E2}) \ge \exp\big(-\frac{2(\ln 2)(K-1)\kappa}{c}\big)$. By Theorem 1A, $\mathbb{P}(\overline{\mathrm{E3}}) \le \exp(-c_0 n)$ for a constant $c_0 = c_0(\varepsilon, d) > 0$. For (E1): a union bound over all $T + 1 \le K dn$ steps gives $\mathbb{P}(\exists t : |U_t| \notin [(1+\varepsilon)\Phi, (2+\varepsilon)\Phi]) \le 4\delta (T + 1) + \exp(-\Omega(n))$. Moreover, inductively conditioned on $M^{(0)}, \dots, M^{(t_{k-1})}$ (with $t_{k-1} \le (k-2)m$ and $|\bigcup_{\ell < k} S_\ell| \le (2+\varepsilon)(k-1)\Phi$), Lemma 1.3 applies *worst-case* from $M^{(t_{k-1})}$ over the next $T_0 = m$ steps to guarantee $|U_{t_{k-1}+m} \cap \bigcup_{\ell < k} S_\ell| < \varepsilon\Phi$ with probability $1 - \exp(-\Omega(n))$, whence $|U_{t_{k-1}+m} \setminus \bigcup_{\ell < k} S_\ell| > \Phi > \frac{\varepsilon}{4}\Phi$ and $t_k \le t_{k-1} + m \le (k-1)m$. Thus $\mathbb{P}(\overline{\mathrm{E1}}) \le 4\delta K dn + \exp(-c_0' n)$.

Hence $\mathbb{P}(\mathrm{E1} \cap \mathrm{E2} \cap \mathrm{E3}) > 0$ whenever
$$\exp\!\left(-\frac{2(\ln 2)(K-1)\kappa}{c}\right) > 4\delta K dn + \exp(-c_0'' n),$$
which holds for $\kappa \le \frac{C_1 n}{\gamma}$ and $\delta \le \exp(-C_2 \gamma \kappa - 2\ln n)$ with explicit constants $C_1, C_2 > 0$ depending only on $\varepsilon, d$.

On $\mathrm{E1} \cap \mathrm{E2} \cap \mathrm{E3}$, for every $1 \le t \le T$, the definition of $V_f^\eta$ (since neither $U_{t-1}$ nor $U_t$ triggers failure) implies that at least $|U_t \triangle U_{t-1}| - 2\eta n$ coordinates $i \in [n]$ satisfy $|f_i(M^{(t)}) - f_i(M^{(t-1)})| \ge \frac{1}{2}$, so
$$\frac{1}{4}\big(|U_t \triangle U_{t-1}| - 2\eta n\big) \le \|f(M^{(t)}) - f(M^{(t-1)})\|^2 < c B_0 = 4 c \gamma (1+\varepsilon)\Phi = \frac{\varepsilon}{32}\Phi,$$
yielding $|U_t \triangle U_{t-1}| \le \frac{\varepsilon}{8}\Phi + 2\eta n = \frac{\varepsilon}{4}\Phi$. By minimality of $t_k$, $|S_k \setminus \bigcup_{\ell < k} S_\ell| \in [\frac{\varepsilon}{4}\Phi, \frac{\varepsilon}{2}\Phi]$, so $(S_1,\dots,S_K;\, t_1,\dots,t_K)$ realizes the forbidden structure of Theorem 1A, contradicting (E3). $\blacksquare$

**Corollary 1.1 (Linear-Degree Polynomial Hardness Directly on $\mathcal{G}_{n,d}$).**  
*For every $\varepsilon > 0$ and $d \ge d^*(\varepsilon)$, there exist $\eta, C_1, C_2 > 0$ such that for all sufficiently large admissible $n$, every $\gamma \ge 1$, every degree $1 \le D \le \frac{C_1 n}{\gamma}$, and every $\delta \le \exp(-C_2 \gamma D - 2\ln n)$, NO randomized degree-$D$ matching polynomial (hence no degree-$D$ polynomial in the multigraph adjacency matrix $A_G$) satisfying $\mathbb{E}_{M \sim \mathrm{CM}_{n,d}, \omega}[\|f(M,\omega)\|^2] \le \gamma k$ can output $|V_f^\eta(M,\omega)| \ge k = (1+\varepsilon)\frac{\ln d}{d} n$ with probability $\ge 1 - \delta$ on simple graphs $M \sim \mathrm{Unif}(\mathcal{M}_{2m}^{\mathrm{simp}})$.*

**Proof.**  
By Lemma 1.1 and the restriction $\mathcal{M}_{2m}^{\mathrm{simp}} \subseteq \mathcal{M}_{2m}$,
$$\mathcal{E}_{\mathrm{simp}}(f, f) \le \frac{1}{p_{\mathrm{simp}}(n,d)} \mathcal{E}_{T_{\mathrm{tr}}}(f, f) \le \frac{2D}{p_{\mathrm{simp}}(n,d)(m - 1/2)} \mathbb{E}_{\mathrm{CM}_{n,d}}[\|f\|^2] \le \frac{\kappa}{m} \gamma k$$
with $\kappa := 5 e^{(d^2-1)/4} D$ (for large $n$). Applying the fixed-ceiling $B_0 = 4\gamma(1+\varepsilon)\Phi$ proof of Theorem 1B directly yields the result (with constants $C_1, C_2$ absorbing $5 e^{(d^2-1)/4}$). $\blacksquare$

*(Comparison with Erdős–Rényi low-degree hardness — Wein 2020 and Huang–Sellke `arXiv:2501.06427v2`, Corollary 3.16):* On sparse **Erdős–Rényi** graphs $G(n, d/n)$, Wein (`arXiv:2010.06563`, Theorem 1.3) proved weak low-degree hardness for $D \le C_1 n / (\gamma \ln n)$ and exponentially small $\delta$, and **Huang and Sellke (`arXiv:2501.06427v2`, Corollary 3.16)** subsequently established **strong low-degree hardness** ($o_n(1)$ success probability) for all degree-$o(n)$ polynomials with bounded second moment per vertex ($\mathbb{E}[\|\mathcal{A}^\circ\|^2] \le C n$). Corollary 1.1 operates in a distinct graph ensemble and normalization: **uniformly random simple $d$-regular graphs $\mathcal{G}_{n,d}$** (with exact $d$-regularity constraints), under **configuration-model normalization** $\mathbb{E}_{\mathrm{CM}_{n,d}}[\|f\|^2] \le \gamma k$, in the supported weak-hardness regime $D \le C_1 n / \gamma$ and $\delta \le n^{-2}\exp(-C_2 \gamma D)$ (removing the $\ln n$ factor relative to Wein's weak bound because binary entropy $H(d/n) \sim \frac{d\ln n}{n}$ is replaced by $\ln 2$ on $Q_{\mathrm{simp}}$, while lifting strong $o_n(1)$ hardness to $\mathcal{G}_{n,d}$ remains open).

**Corollary 1.2 (Growing-Radius Local / MPNN / GNN Barrier on $\mathcal{G}_{n,d}$ with Mild Failure Probability $\delta = o(1/n)$).**  
*Let $\mathcal{A}$ be any randomized $r$-local algorithm (or $r$-round message-passing / graph neural network with i.i.d. vertex features) on $\mathcal{G}_{n,d}$ whose radius satisfies $r(n) \le \frac{1}{2}\log_{d-1} n - \omega(1)$ (equivalently $d^{r(n)} = o(n)$). Then for every $\varepsilon > 0$ and $d \ge d^*(\varepsilon)$, $\mathcal{A}$ cannot output an independent set of size $(1+\varepsilon)\frac{\ln d}{d} n$ on $\mathcal{G}_{n,d}$ with failure probability $\delta(n) = o(1/n)$.*

**Proof.**  
Under any single simple 2-switch $G^{(t-1)} \to G^{(t)}$, at most $4$ vertices have their incident edges altered, so at most $4 \big(1 + d + d(d-1) + \dots + d(d-1)^{r-1}\big) \le 4 d^{r(n)+1} = o(n) < \frac{\varepsilon}{4}\Phi$ vertices have their $r(n)$-neighborhood altered. Thus $|U_t \triangle U_{t-1}| < \frac{\varepsilon}{4}\Phi$ holds **deterministically** for every step $t \in [T]$ (event (E2) has probability $1$!). Consequently, $\mathbb{P}(\mathrm{E1} \cap \mathrm{E2} \cap \mathrm{E3}) \ge 1 - \delta(n) K dn - \exp(-\Omega(n)) > 0$ whenever $\delta(n) = o(1/n)$, yielding an immediate contradiction with Theorem 1A. $\blacksquare$

---
## 4. Theorem 2: Exact Pairwise Overlap Landscape, Kesten–Stigum Onset at $d = 29$, and Finite-$d$ Atlas

### 4.1. Exact Configuration-Model Rate Functions $s_d(\alpha)$ and $\Psi_d(\alpha_1, \alpha_2, \rho)$

For any fixed integer $d \ge 3$ and densities $\alpha_1, \alpha_2 \in (0, 1/2)$, $\rho \in [0, \min(\alpha_1, \alpha_2)]$ with $c := 1 - \alpha_1 - \alpha_2 + \rho > 0$, write $b_1 := \alpha_1 - \rho$, $b_2 := \alpha_2 - \rho$, and $h(x) := -x\ln x - (1-x)\ln(1-x)$.

1. **Single-set rate $s_d(\alpha)$:** For a subset $S \subseteq [n]$ of size $\alpha n$ (with $\alpha n \in \mathbb{Z}$), all $d\alpha n$ half-edges of $S$ must match outside $H(S)$, giving
   $$\mathbb{P}_{\mathrm{CM}_{n,d}}(S \in \mathcal{I}) = \frac{\binom{dn - d\alpha n}{d\alpha n}(d\alpha n)!(dn - 2d\alpha n - 1)!!}{(dn - 1)!!} = \frac{(dn - d\alpha n)!\, 2^{d\alpha n} (dn/2)!}{(dn/2 - d\alpha n)!\, (dn)!}.$$
   By Stirling's formula, the expected number $N(\alpha)$ of independent sets of size $\alpha n$ satisfies $\frac{1}{n}\ln \mathbb{E}_{\mathrm{CM}_{n,d}}[N(\alpha)] \to s_d(\alpha)$, where
   $$s_d(\alpha) := h(\alpha) + d(1 - \alpha)\ln(1 - \alpha) - \frac{d}{2}(1 - 2\alpha)\ln(1 - 2\alpha).$$
   Since $s_d'(\alpha) = -\ln\lambda(\alpha)$ where $\lambda(\alpha) := \frac{\alpha(1-\alpha)^{d-1}}{(1-2\alpha)^d}$ is strictly increasing on $(0, 1/2)$ (as $\frac{d}{d\alpha}\ln\lambda(\alpha) = \frac{1}{\alpha} + \frac{d + 1 - 2\alpha}{(1-\alpha)(1-2\alpha)} > 0$), $s_d$ is strictly concave on $(0, 1/2)$ with $s_d(0^+) = 0$, $s_d'(0^+) = +\infty$, and $s_d(\frac{1}{2}^-) = \ln 2 - \frac{d}{2}\ln 2 < 0$ ($d \ge 3$). Hence $s_d(\alpha) = 0$ has a unique root $\alpha_{\mathrm{1st}}(d) \in (0, 1/2)$.

2. **Pairwise-overlap rate $\Psi_d(\alpha_1, \alpha_2, \rho)$:** Partition $[n]$ into $A = S_1 \cap S_2$ ($\rho n$), $B_1 = S_1 \setminus S_2$ ($b_1 n$), $B_2 = S_2 \setminus S_1$ ($b_2 n$), and $C = [n] \setminus (S_1 \cup S_2)$ ($c n$). Let $d\gamma n$ be the number of edges between $B_1$ and $B_2$, where $\max(0, \alpha_1 + \alpha_2 - \rho - \frac{1}{2}) \le \gamma \le \min(b_1, b_2)$, leaving $d u n := d(1 - 2\alpha_1 - 2\alpha_2 + 2\rho + 2\gamma)n \ge 0$ half-edges inside $C$ to be matched internally. Exact counting of matchings yields
   $$\mathbb{P}_{\mathrm{CM}_{n,d}}\!\left(S_1, S_2 \in \mathcal{I},\; e(B_1, B_2) = d\gamma n\right) = \frac{(d b_1 n)!\,(d b_2 n)!\,(d c n)!\, 2^{d(1-u)n/2} (dn/2)!}{(d\gamma n)!\,(d(b_1-\gamma)n)!\,(d(b_2-\gamma)n)!\,(dun/2)!\,(dn)!}.$$
   All linear Stirling terms and $\ln 2$ factors cancel identically, giving $\frac{1}{n}\ln \mathbb{E}_{\mathrm{CM}_{n,d}}[N_2(\alpha_1, \alpha_2, \rho)] \to \Psi_d(\alpha_1, \alpha_2, \rho)$, where
   $$\Psi_d(\alpha_1, \alpha_2, \rho) := H(\rho, b_1, b_2, c) + \max_\gamma F_d(\alpha_1, \alpha_2, \rho, \gamma),$$
   with $H(\rho, b_1, b_2, c) := -\rho\ln\rho - b_1\ln b_1 - b_2\ln b_2 - c\ln c$ and
   $$F_d(\alpha_1, \alpha_2, \rho, \gamma) := d\!\left[b_1\ln b_1 + b_2\ln b_2 + c\ln c - \gamma\ln\gamma - (b_1 - \gamma)\ln(b_1 - \gamma) - (b_2 - \gamma)\ln(b_2 - \gamma) - \frac{u}{2}\ln u\right].$$

**Theorem 2A (Unequal-Density Closed-Form Maximizer & Exact Second-Derivative Identity at $\rho = \alpha^2$; equal-density case due to Gerencsér–Harangi `arXiv:2510.12600v2`).**  
*Attribution:* In the equal-density case $\alpha_1 = \alpha_2 = \alpha$, the overlap rate function $\Psi_d(\alpha, \alpha, \rho)$, its quadratic maximizer $\gamma^*(\alpha, \alpha, \rho)$, and the exact $\rho = \alpha^2$ value, stationarity, and second-derivative identities below were already established by **Gerencsér and Harangi (`arXiv:2510.12600v2`, Eq. (8), Section 4, and Claim 8.1)**. We extend the maximizer formula to unequal densities $(\alpha_1, \alpha_2)$ (required for grand-canonical planted-shell bottlenecks in Proposition 2.1 and Theorem 3A) and record the self-contained derivation for completeness.

*For every $d \ge 3$ and feasible $(\alpha_1, \alpha_2, \rho)$ with $b_1 b_2 > 0$, $\gamma \mapsto F_d(\alpha_1, \alpha_2, \rho, \gamma)$ is strictly concave and uniquely maximized at*
$$\gamma^*(\alpha_1, \alpha_2, \rho) = \frac{-(1 - \alpha_1 - \alpha_2) + \sqrt{(1 - \alpha_1 - \alpha_2)^2 + 4 b_1 b_2}}{2} = \frac{2 b_1 b_2}{(1 - \alpha_1 - \alpha_2) + \sqrt{(1 - \alpha_1 - \alpha_2)^2 + 4 b_1 b_2}}.$$
*Furthermore, for every $d \ge 3$ and every $\alpha \in (0, 1/2)$, at the uncorrelated overlap $\rho = \alpha^2$ we have $\gamma^*(\alpha, \alpha, \alpha^2) = \alpha^2$ and the exact identities:*
$$\Psi_d(\alpha, \alpha, \alpha^2) = 2 s_d(\alpha), \qquad \left.\frac{\partial \Psi_d(\alpha,\alpha,\rho)}{\partial \rho}\right|_{\rho = \alpha^2} = 0, \qquad \left.\frac{\partial^2 \Psi_d(\alpha,\alpha,\rho)}{\partial \rho^2}\right|_{\rho = \alpha^2} = \frac{(d-1)\alpha^2 - (1-\alpha)^2}{\alpha^2(1-\alpha)^2(2\alpha^2 - 2\alpha + 1)}.$$

**Proof.**  
Differentiating $F_d$ with respect to $\gamma$ gives $\frac{1}{d}\frac{\partial F_d}{\partial \gamma} = \ln\frac{(b_1 - \gamma)(b_2 - \gamma)}{\gamma u}$ and $\frac{1}{d}\frac{\partial^2 F_d}{\partial \gamma^2} = -\frac{1}{\gamma} - \frac{1}{b_1-\gamma} - \frac{1}{b_2-\gamma} - \frac{2}{u} < 0$. Setting $(b_1 - \gamma)(b_2 - \gamma) = \gamma u$ simplifies directly to the quadratic $\gamma^2 + (1 - \alpha_1 - \alpha_2)\gamma - b_1 b_2 = 0$, whose unique positive root is $\gamma^*$. Checking signs at the boundary endpoints confirms $\gamma^*$ lies strictly in the interior of the feasible interval.

At $\alpha_1 = \alpha_2 = \alpha$ and $\rho = \alpha^2$, we have $b_1 = b_2 = \alpha(1-\alpha)$, $c = (1-\alpha)^2$, and $(1-2\alpha)^2 + 4\alpha^2(1-\alpha)^2 = (1 - 2\alpha + 2\alpha^2)^2$, whence $\gamma^* = \alpha^2$, $b_1 - \gamma^* = \alpha(1-2\alpha)$, and $u = (1-2\alpha)^2$. Substituting directly gives $\Psi_d(\alpha,\alpha,\alpha^2) = 2 s_d(\alpha)$. By the envelope theorem ($\frac{\partial F_d}{\partial \gamma}\big|_{\gamma^*} = 0$),
$$\frac{\partial \Psi_d}{\partial \rho} = -\ln\rho + 2\ln b - \ln c + d\big(-2\ln b + \ln c + 2\ln(b - \gamma^*) - \ln u\big),$$
which vanishes identically at $\rho = \gamma^* = \alpha^2$. Differentiating once more via $\frac{d^2\Psi_d}{d\rho^2} = \Psi_{\rho\rho} - \frac{\Psi_{\rho\gamma}^2}{\Psi_{\gamma\gamma}}$ at $\rho = \gamma^* = \alpha^2$ (where $b = \alpha(1-\alpha)$, $c = (1-\alpha)^2$, $b-\gamma^* = \alpha(1-2\alpha)$, $u = (1-2\alpha)^2$):
$$\Psi_{\rho\rho} = -\frac{1}{\alpha^2} - \frac{2}{\alpha(1-\alpha)} - \frac{1}{(1-\alpha)^2} + d\!\left(\frac{2}{\alpha(1-\alpha)} + \frac{1}{(1-\alpha)^2} - \frac{2}{\alpha(1-2\alpha)} - \frac{2}{(1-2\alpha)^2}\right),$$
$$\Psi_{\rho\gamma} = -\frac{2d}{\alpha(1-2\alpha)^2}(1-\alpha), \qquad \Psi_{\gamma\gamma} = -\frac{d(2\alpha^2 - 2\alpha + 1)}{\alpha^2(1-2\alpha)^2}.$$
Algebraic simplification (independently cross-checked in `verify.py` via interval finite differences) yields
$$\Psi_{\rho\rho} - \frac{\Psi_{\rho\gamma}^2}{\Psi_{\gamma\gamma}} = \frac{(d-1)\alpha^2 - (1-\alpha)^2}{\alpha^2(1-\alpha)^2(2\alpha^2 - 2\alpha + 1)}. \qquad \blacksquare$$

### 4.2. Theorem 2B: Exact Onset Degree $d = 29$ of Kesten–Stigum Local Concavity and Annealed Overlap Exclusion Below $\alpha_{\mathrm{1st}}(d)$

Recall the Kesten–Stigum (KS) stability threshold $\alpha_{\mathrm{KS}}(d) := \frac{1}{1 + \sqrt{d-1}}$ on the infinite $d$-regular tree, satisfying $(d-1)\big(\frac{\alpha}{1-\alpha}\big)^2 = 1$. By Theorem 2A, $\partial_\rho^2 \Psi_d(\alpha, \alpha, \rho)\big|_{\rho=\alpha^2} < 0$ if and only if $\alpha < \alpha_{\mathrm{KS}}(d)$. Define the **annealed** microcanonical overlap-exclusion thresholds relative to the ordinary first-moment bound $\alpha_{\mathrm{1st}}(d)$:
$$\alpha_{\mathrm{2-OGP}}^{\mathrm{ann}}(d) := \inf\!\left\{\alpha \in (0, \alpha_{\mathrm{1st}}(d)) : \inf_{\rho \in (\alpha^2, \alpha)} \Psi_d(\alpha, \alpha, \rho) < 0\right\}, \qquad \alpha_{\mathrm{shat}}^{\mathrm{MC,ann}}(d) := \inf\!\left\{\alpha \in (0, \alpha_{\mathrm{1st}}(d)) : \inf_{\rho \in (\alpha^2, \alpha)} \big[\Psi_d(\alpha, \alpha, \rho) - s_d(\alpha)\big] < 0\right\}.$$

**Theorem 2B (Certified $d = 29$ Kesten–Stigum Crossing and Annealed Overlap Exclusion Below $\alpha_{\mathrm{1st}}(d)$; crossing due to Gerencsér–Harangi `arXiv:2510.12600v2`, Claim 8.1).**  
*Attribution:* The exact crossing $\alpha_{\mathrm{1st}}(d) < \alpha_{\mathrm{KS}}(d) \iff d \ge 29$ (which already implies annealed interior overlap exclusion just below $\alpha_{\mathrm{1st}}(d)$ for all $d \ge 29$) was established by **Gerencsér and Harangi (`arXiv:2510.12600v2`, Claim 8.1)**. Our additional contributions here are: (i) outward-rounded 50-digit interval-arithmetic verification across $3 \le d \le 50$ paired with the elementary monotonic analytic proof for all $d \ge 50$, (ii) explicit interval-certified annealed witnesses $(\alpha, \rho_*)$ across $29 \le d \le 1000$ (Section 4.3), and (iii) outward-rounded certification that the $d = 29$ witness exceeds $\alpha^*(29)$ via the maximal-IS exponent $m_{29}(\alpha)$.

*For every integer $d \ge 3$:*
1. *If $3 \le d \le 28$, then $\alpha_{\mathrm{1st}}(d) > \alpha_{\mathrm{KS}}(d)$ strictly, so $\partial_\rho^2 \Psi_d(\alpha_{\mathrm{1st}}(d), \alpha_{\mathrm{1st}}(d), \rho)\big|_{\rho=\alpha_{\mathrm{1st}}(d)^2} > 0$ ($\rho = \alpha^2$ is Kesten–Stigum unstable at $\alpha_{\mathrm{1st}}(d)$).*
2. *If $d \ge 29$, then $\alpha_{\mathrm{1st}}(d) < \alpha_{\mathrm{KS}}(d)$ strictly, so $\partial_\rho^2 \Psi_d(\alpha, \alpha, \rho)\big|_{\rho=\alpha^2} < 0$ for every $\alpha \in (0, \alpha_{\mathrm{1st}}(d)]$. Consequently, for EVERY $d \ge 29$, the annealed overlap-exclusion criteria are satisfied strictly below $\alpha_{\mathrm{1st}}(d)$: $\alpha_{\mathrm{shat}}^{\mathrm{MC,ann}}(d) \le \alpha_{\mathrm{2-OGP}}^{\mathrm{ann}}(d) < \alpha_{\mathrm{1st}}(d)$.*

**Scope Remark (Strictly Annealed Criterion at $d = 29$, Not Quenched Shattering).**  
Theorem 2B is strictly an **annealed overlap-exclusion and local-concavity criterion** relative to the ordinary first-moment bound $\alpha_{\mathrm{1st}}(d)$. It does **not** establish a nonempty typical ensemble, populations on both sides of the overlap gap, or quenched microcanonical shattering at $d = 29$ (nor does it rule out a non-local annealed dip away from $\rho = \alpha^2$ at $d \le 28$). In fact, for the maximal-independent-set first-moment exponent
$$m_{29}(\alpha) := s_{29}(\alpha) - (1 - \alpha)\!\left(\frac{1 - 2\alpha}{1 - \alpha}\right)^{29},$$
outward-rounded interval certification in `verify.py` confirms that $\max_{\alpha \in [0.1588,\, 0.16]} m_{29}(\alpha) \le -9.818 \times 10^{-4} < -5 \times 10^{-4}$ and $s_{29}(\alpha) \le s_{29}(0.16) \le -4.946 \times 10^{-3} < 0$ for all $\alpha \ge 0.16$ (by strict concavity of $s_{29}$). Since the $d = 29$ annealed witness $\alpha = 0.15888523602862 > 0.1588$ lies in $[0.1588, 0.16]$ where $m_{29}(\alpha) < 0$, it strictly exceeds the typical independence number $\alpha^*(29) < 0.1588$: independent sets of density $0.15888523602862$ do not exist w.h.p. on $\mathcal{G}_{n,29}$.

**Proof of Theorem 2B.**  
Because $s_d$ is strictly positive on $(0, \alpha_{\mathrm{1st}}(d))$ and strictly negative on $(\alpha_{\mathrm{1st}}(d), 1/2)$, we have $\alpha_{\mathrm{1st}}(d) < \alpha_{\mathrm{KS}}(d) \iff s_d(\alpha_{\mathrm{KS}}(d)) < 0$.
- **Finite range $3 \le d \le 50$:** Using 50-digit outward-rounded interval arithmetic with exact-squaring-bracketed `IV.sqrt` (`verify.py`, Tests 0 & 2), we certify strictly $s_d(\alpha_{\mathrm{KS}}(d)) > 0$ for every integer $3 \le d \le 28$ (at $d = 28$, $\alpha_{\mathrm{1st}}(28) \in [0.16240041, 0.16240042] > \alpha_{\mathrm{KS}}(28) \in [0.16139048, 0.16139049]$ and $\partial_\rho^2 \Psi_{28}|_{\alpha_{\mathrm{1st}}^2} \in [0.7811868, 0.7811869] > 0$), and strictly $s_d(\alpha_{\mathrm{KS}}(d)) < 0$ for every integer $29 \le d \le 50$ (at $d = 29$, $\alpha_{\mathrm{1st}}(29) \in [0.158885236028, 0.158885236030] < \alpha_{\mathrm{KS}}(29) \in [0.158944541559, 0.158944541561]$ and $\partial_\rho^2 \Psi_{29}|_{\alpha_{\mathrm{1st}}^2} \in [-0.0479539, -0.0479538] < 0$).
- **All $d \ge 50$:** Using the exact Taylor expansion $(1-\alpha)\ln(1-\alpha) - \frac{1}{2}(1-2\alpha)\ln(1-2\alpha) = \sum_{k=2}^\infty \frac{1 - 2^{k-1}}{k(k-1)}\alpha^k \le -\frac{1}{2}\alpha^2$ (every term $k \ge 2$ is strictly negative) together with $h(\alpha) \le \alpha\ln(e/\alpha)$, we obtain the universal upper bound
  $$s_d(\alpha) \le \alpha\left[\ln\!\left(\frac{e}{\alpha}\right) - \frac{d}{2}\alpha\right] \qquad \forall d \ge 3,\; \forall \alpha \in (0, 1/2).$$
  Setting $x := \sqrt{d - 1}$ so $d = x^2 + 1$ and $\alpha_{\mathrm{KS}}(d) = \frac{1}{1+x}$, the bracket equals $-g(x)$ where
  $$g(x) := \frac{x^2 + 1}{2(1 + x)} - \big(1 + \ln(1 + x)\big).$$
  Its derivative is $g'(x) = \frac{x^2 + 2x - 1}{2(1+x)^2} - \frac{1}{1+x} = \frac{x^2 - 3}{2(1+x)^2} > 0$ for all $x \ge 2$. At $x = 7$ ($d = 50$), `verify.py` certifies $g(7) = \frac{50}{16} - (1 + \ln 8) \in [0.0455584, 0.0455585] > 0$. Therefore $g(x) > 0$, hence $s_d(\alpha_{\mathrm{KS}}(d)) < 0$ and $\alpha_{\mathrm{1st}}(d) < \alpha_{\mathrm{KS}}(d)$, for **all** $d \ge 50$.

Finally, for every $d \ge 29$, since $\Psi_d(\alpha_{\mathrm{1st}}, \alpha_{\mathrm{1st}}, \alpha_{\mathrm{1st}}^2) = 2 s_d(\alpha_{\mathrm{1st}}) = 0$, $\partial_\rho \Psi_d|_{\alpha_{\mathrm{1st}}^2} = 0$, and $\partial_\rho^2 \Psi_d|_{\alpha_{\mathrm{1st}}^2} < 0$, there exists $\rho_* \in (\alpha_{\mathrm{1st}}^2, \alpha_{\mathrm{1st}})$ with $\Psi_d(\alpha_{\mathrm{1st}}, \alpha_{\mathrm{1st}}, \rho_*) < 0$. By continuity of $\Psi_d$ and $s_d$ in $\alpha$, for $\alpha$ slightly below $\alpha_{\mathrm{1st}}(d)$ we still have $\Psi_d(\alpha, \alpha, \rho_*) < 0$ (hence $\Psi_d(\alpha, \alpha, \rho_*) - s_d(\alpha) < 0$ as well), proving $\alpha_{\mathrm{shat}}^{\mathrm{MC,ann}}(d) \le \alpha_{\mathrm{2-OGP}}^{\mathrm{ann}}(d) < \alpha_{\mathrm{1st}}(d)$ for every $d \ge 29$. $\blacksquare$

### 4.3. Theorem 2C: Interval-Certified Finite-$d$ Atlas and Global Large-$d$ Annealed Asymptotics

The table below collects outward-rounded certified enclosures and annealed overlap-exclusion witnesses produced by `verify.py` (all widths $< 10^{-14}$ for $\alpha_{\mathrm{1st}}, \alpha_{\mathrm{KS}}$; note that the witnesses near $\alpha_{\mathrm{1st}}(d)$ certify $\Psi_d < 0$ in the annealed configuration model and do not assert $\alpha \le \alpha^*(d)$ at small $d$):

| $d$ | $\alpha_{\mathrm{1st}}(d)$ (certified) | $\alpha_{\mathrm{KS}}(d)$ (certified) | Certified annealed witness $(\alpha, \rho_*)$ with $\Psi_d < 0$ | Certified $\Psi_d$ upper bound |
|---:|---:|---:|---|---:|
| $3$ | $0.45906212$ | $0.41421356$ | None ($\alpha_{\mathrm{1st}} > \alpha_{\mathrm{KS}}$) | — |
| $4$ | $0.42060933$ | $0.36602540$ | None ($\alpha_{\mathrm{1st}} > \alpha_{\mathrm{KS}}$) | — |
| $5$ | $0.38868414$ | $0.33333333$ | None ($\alpha_{\mathrm{1st}} > \alpha_{\mathrm{KS}}$) | — |
| $10$ | $0.28819957$ | $0.25000000$ | None ($\alpha_{\mathrm{1st}} > \alpha_{\mathrm{KS}}$) | — |
| $28$ | $0.16240041$ | $0.16139048$ | None ($\partial_\rho^2 \Psi_{28}\big|_{\alpha_{\mathrm{1st}}^2} \ge +0.781$) | — |
| **$29$** | **$0.15888524$** | **$0.15894454$** | **$(0.15888523602862,\; 0.025320)$** *(annealed only; $> \alpha^*(29)$)* | **$-4.271 \times 10^{-11}$** |
| $30$ | $0.15554126$ | $0.15661303$ | $(0.15554125,\; 0.025500)$ | $-2.060 \times 10^{-7}$ |
| $50$ | $0.11126316$ | $0.12500000$ | $(0.111240,\; 0.026000)$ | $-3.228 \times 10^{-4}$ |
| $100$ | $0.06802930$ | $0.09132525$ | $(0.067900,\; 0.021700)$ | $-1.586 \times 10^{-3}$ |
| $300$ | $0.02923309$ | $0.05466985$ | $(0.029000,\; 0.011000)$ | $-2.539 \times 10^{-3}$ |
| $500$ | $0.01935657$ | $0.04284801$ | $(0.019100,\; 0.008000)$ | $-2.068 \times 10^{-3}$ |
| $1000$ | $0.01090555$ | $0.03066830$ | $(0.010700,\; 0.004800)$ | $-1.669 \times 10^{-3}$ |

To prove sharp large-$d$ asymptotics globally over all overlaps $\rho \in (\alpha^2, \alpha)$ and all $\alpha' \in [\rho, 1/2)$—beyond fixed-scale expansions—we first establish an elementary uniform global lower bound on $\Psi_d(\alpha, \alpha, \alpha - b) - s_d(\alpha)$.

**Lemma 2.1 (Uniform Global Overlap Lower Bound).**  
*For every integer $d \ge 3$, every $\alpha \in (0, 1/8]$, and every $\rho \in (0, \alpha)$, setting $b := \alpha - \rho \in (0, \alpha)$:*
$$\Psi_d(\alpha, \alpha, \alpha - b) - s_d(\alpha) \;\ge\; b\!\left[\ln\frac{\alpha}{b^2} + 2 - d\alpha + \frac{b}{2}\!\left(d - \frac{2}{\alpha}\right) - (4 + 9 d\alpha)\alpha\right].$$

**Proof.**  
Since $0 < b < \alpha \le 1/8$, the trial value $\gamma := b^2$ is strictly feasible ($0 < b^2 < b$ and $u_0 := 1 - 2\alpha - 2b + 2b^2 > 1 - 4\alpha \ge 1/2 > 0$), so $\Psi_d(\alpha, \alpha, \alpha - b) \ge H(\alpha - b, b, b, 1-\alpha-b) + F_d(\alpha, \alpha, \alpha - b, b^2)$. Let $f(z) := (1-z)\ln(1-z)$, so $f'(z) = -1 - \ln(1-z)$ and $f''(z) = \frac{1}{1-z}$.

1. *Edge-rate difference:* At $\gamma = b^2$, the logarithmic singularities in $b$ cancel identically: $2b\ln b - b^2\ln(b^2) - 2(b-b^2)\ln(b-b^2) = -2(b-b^2)\ln(1-b) \ge 2b^2 - 2b^3$ (using $-\ln(1-b) \ge b$). Hence
   $$\frac{F_d(\alpha,\alpha,\alpha-b,b^2) - F_d^{\mathrm{single}}(\alpha)}{d} \ge \big[f(\alpha+b) - f(\alpha)\big] - \frac{1}{2}\big[f(2\alpha + \Delta) - f(2\alpha)\big] + 2b^2 - 2b^3,$$
   where $\Delta := 2b - 2b^2 \in (0, 2\alpha)$. Since $f''(z) \ge 1$ on $[0, 1/2]$ and $f''(z) \le \frac{1}{1-4\alpha} \le 1 + 8\alpha$ on $[0, 4\alpha]$ (for $\alpha \le 1/8$), Taylor's theorem gives $f(\alpha+b) - f(\alpha) \ge -b - b\ln(1-\alpha) + \frac{b^2}{2}$ and $-\frac{1}{2}[f(2\alpha+\Delta)-f(2\alpha)] \ge (b-b^2)(1+\ln(1-2\alpha)) - b^2(1-b)^2(1+8\alpha)$. Summing cancels $-b + b = 0$ and $-2b^3 + 2b^3 = 0$, leaving
   $$b\ln\frac{1-2\alpha}{1-\alpha} - b^2\ln(1-2\alpha) + \frac{b^2}{2} - b^4 - 8\alpha b^2(1-b)^2.$$
   Using $\ln\frac{1-2\alpha}{1-\alpha} = \ln\big(1-\frac{\alpha}{1-\alpha}\big) \ge -\alpha - 2\alpha^2$ (valid on $(0, 1/8]$), $-b^2\ln(1-2\alpha) \ge 2\alpha b^2$, and $b^4 + 8\alpha b^2(1-b)^2 - 2\alpha b^2 \le 7\alpha b^2 \le 7\alpha^2 b$ yields $F_d(\alpha,\alpha,\alpha-b,b^2) - F_d^{\mathrm{single}}(\alpha) \ge d(-\alpha b + \frac{b^2}{2} - 9\alpha^2 b)$.
2. *Entropy difference:* Exactly, $H(\alpha-b, b, b, 1-\alpha-b) - h(\alpha) = b\ln\frac{\alpha}{b^2} - (\alpha - b)\ln\big(1 - \frac{b}{\alpha}\big) + \int_\alpha^{\alpha+b}(1 + \ln(1-z))\,dz$. Since $-\ln(1-b/\alpha) \ge b/\alpha$ and $\ln(1-z) \ge \ln(1-2\alpha) \ge -4\alpha$ on $[0, 2\alpha]$ ($\alpha \le 1/8$), this is at least $b\ln\frac{\alpha}{b^2} + 2b - \frac{b^2}{\alpha} - 4\alpha b$.

Adding (1) and (2) gives the claimed uniform lower bound for all $b \in (0, \alpha)$. $\blacksquare$

**Proposition 2.1 (Exact Large-$d$ Annealed Threshold Asymptotics with Global Density and Overlap Control).**  
*As $d \to \infty$, the configuration-model annealed thresholds satisfy:*
1. $\alpha_{\mathrm{shat}}^{\mathrm{MC,ann}}(d) = \dfrac{\ln d + \ln\ln d + (4 - 4\ln 2) + o_d(1)}{d}$ *(where $4 - 4\ln 2 \approx 1.227411$);*
2. $\alpha_{\mathrm{shat}}^{\mathrm{GC}}(d) := \inf\{\alpha \in (0, \alpha_{\mathrm{1st}}(d)) : \gamma_{\mathrm{shat}}^{\mathrm{GC}}(d, \alpha) > 0\} = (1 + o_d(1))\dfrac{\ln d}{d}$, *and for every fixed $\varepsilon \in (0, 1)$, uniformly over all $c \in [1 + \varepsilon, 2]$:*
   $$\gamma_{\mathrm{shat}}^{\mathrm{GC}}\!\left(d, c\frac{\ln d}{d}\right) = \left(\frac{(c - 1)^2}{2} + O\!\left(\frac{\ln\ln d}{\ln d}\right)\right)\frac{(\ln d)^2}{d} \;\ge\; \frac{\varepsilon^2}{4}\frac{(\ln d)^2}{d} > 0 \qquad (\forall d \ge d_0(\varepsilon));$$
3. $\alpha_{\mathrm{2-OGP}}^{\mathrm{ann}}(d) = \left(1 + \dfrac{1}{\sqrt{2}} + o_d(1)\right)\dfrac{\ln d}{d}$, *and the diagonal ($I_1 = I_2$) grand-canonical second-moment maximum $D_d(\alpha) := \sup_{x \in (0, 1/2)} [s_d(x) + 2x\ln\lambda(\alpha) - 2\phi_d(\alpha)]$ has a **unique** sign change on $(0, 1/2)$ at $\alpha_{\mathrm{2nd}}^{\mathrm{GC,diag}}(d) := \inf\{\alpha > 0 : D_d(\alpha) > 0\} = \left(1 + \dfrac{1}{\sqrt{2}} + o_d(1)\right)\dfrac{\ln d}{d}$.*

**Proof.**  
1. *Upper bound on $\alpha_{\mathrm{shat}}^{\mathrm{MC,ann}}(d)$:* Set $\alpha = \frac{\ln d + \ln\ln d + c}{d}$ and $\rho = \alpha - \frac{4}{d}$ ($b = \frac{4}{d}$). Since $\gamma^* = b^2(1 + O(\alpha))$, expanding $H - h(\alpha) = \frac{4}{d}(\ln d + \ln\ln d + 2 - 2\ln 4 + o_d(1))$ and $F_d - F_d^{\mathrm{single}} = -\frac{4}{d}(\ln d + \ln\ln d + c - 2 + o_d(1))$ gives $d[\Psi_d(\alpha,\alpha,\alpha-4/d) - s_d(\alpha)] = 4(4 - 4\ln 2 - c + o_d(1)) < 0$ for any fixed $c > 4 - 4\ln 2$ and large $d$.  
   *Matching global lower bound uniformly over ALL smaller densities $\alpha \in (0, \frac{\ln d + \ln\ln d + c}{d}]$ (including $\alpha = o(\ln d/d)$):* Fix any $c < 4 - 4\ln 2$, take **any** $\alpha \in (0, \frac{\ln d + \ln\ln d + c}{d}]$ (set $A := d\alpha \in (0, \ln d + \ln\ln d + c]$), and take **any** $\rho \in (0, \alpha)$ (set $b := \alpha - \rho \in (0, \alpha)$ and $t := d b \in (0, A)$).
   - *Sub-regime $A \in (0, \frac{3}{4}\ln d]$ (covering all $\alpha = o(\ln d/d)$ and small constant multiples):* Since $b < \alpha$, we have $\frac{b}{\alpha} < 1$, $\frac{b}{2} d \ge 0$, and $\ln\frac{\alpha}{b^2} > \ln\frac{1}{\alpha} = \ln d - \ln A$. Substituting into Lemma 2.1 yields
     $$\frac{\Psi_d(\alpha,\alpha,\alpha-b) - s_d(\alpha)}{b} \;\ge\; \ln d - A - \ln A + 1 - (4 + 9A)\frac{A}{d}.$$
     Because $A \mapsto A + \ln A$ is strictly increasing on $(0, \infty)$ (tending to $-\infty$ as $A \downarrow 0$), we have $A + \ln A \le \frac{3}{4}\ln d + \ln(\frac{3}{4}\ln d)$ for every $A \in (0, \frac{3}{4}\ln d]$, whence $\frac{\Psi_d(\alpha,\alpha,\alpha-b) - s_d(\alpha)}{b} \ge \frac{1}{4}\ln d - \ln\ln d - O(1) > 0$ uniformly for all sufficiently large $d$.
   - *Sub-regime $A \in [\frac{3}{4}\ln d,\; \ln d + \ln\ln d + c]$:* Here $\frac{2}{A} \le \frac{8}{3\ln d} =: \varepsilon_d \to 0$ uniformly, and $A \mapsto \ln A - A$ is strictly decreasing on $[1, \infty)$. Writing $\ln\frac{\alpha}{b^2} = \ln d + \ln A - 2\ln t$ in Lemma 2.1 gives, uniformly over all $A$ in this range and all $t \in (0, A)$,
     $$\frac{\Psi_d(\alpha,\alpha,\alpha-b) - s_d(\alpha)}{b} \;\ge\; \ln d + (\ln A - A) + 2 - 2\ln t + \frac{t}{2}(1 - \varepsilon_d) - O\!\left(\frac{(\ln d)^2}{d}\right) \;\ge\; (4 - 4\ln 2) + 2\ln(1 - \varepsilon_d) - c - o_d(1) > 0$$
     for all sufficiently large $d$ (minimizing $t \mapsto 2 - 2\ln t + \frac{t}{2}(1 - \varepsilon_d)$ globally at $t^* = \frac{4}{1-\varepsilon_d}$).
   Combining both sub-regimes proves that for all sufficiently large $d$, **every** $\alpha \in (0, \frac{\ln d + \ln\ln d + c}{d}]$ and **every** $\rho \in (\alpha^2, \alpha)$ satisfy $\Psi_d(\alpha, \alpha, \rho) - s_d(\alpha) > 0$, hence $\inf_{\rho \in (\alpha^2, \alpha)} [\Psi_d(\alpha, \alpha, \rho) - s_d(\alpha)] \ge 0$ (note the excess tends to $0$ as $\rho \uparrow \alpha$, so the infimum is $0$, not strictly positive). Therefore $\alpha_{\mathrm{shat}}^{\mathrm{MC,ann}}(d) \ge \frac{\ln d + \ln\ln d + c}{d}$, proving (1).

2. *Uniform global lower bound on $\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d, c\frac{\ln d}{d})$ over $c \in [1 + \varepsilon, 2]$:* Fix $\varepsilon \in (0, 1)$, let $c \in [1 + \varepsilon, 2]$ be arbitrary, set $\alpha = c\frac{\ln d}{d}$, and choose $\rho = \frac{\ln d}{d} \in (\alpha^2, \alpha)$. We bound $Q(\alpha') := \Psi_d(\alpha, \alpha', \rho) + (\alpha' - \alpha)\ln\lambda(\alpha) - s_d(\alpha)$ uniformly over ALL $(c, \alpha') \in [1 + \varepsilon, 2] \times [\rho, 1/2)$:
   - *Tail $\alpha' \in [\frac{5\ln d}{d}, \frac{1}{2})$:* Dropping the independence constraint on $S_1$ yields $\Psi_d(\alpha, \alpha', \rho) \le h(\alpha) + s_d(\alpha')$. Since $g_\alpha(\alpha') := s_d(\alpha') + \alpha'\ln\lambda(\alpha)$ is strictly concave on $(0, 1/2)$ with unique maximum at $\alpha' = \alpha \le \frac{2\ln d}{d} < \frac{5\ln d}{d}$, $g_\alpha$ is strictly decreasing on $[\frac{5\ln d}{d}, \frac{1}{2})$. Using $\ln\lambda(\alpha) = \big(c - 1 + O(\frac{\ln\ln d}{\ln d})\big)\ln d$ uniformly for $c \in [1 + \varepsilon, 2]$ (as $|\ln c| \le \ln 2$), for ALL $c \in [1+\varepsilon, 2]$ and ALL $\alpha' \in [\frac{5\ln d}{d}, \frac{1}{2})$,
     $$Q(\alpha') \le [h(\alpha) - s_d(\alpha)] + g_\alpha\!\left(\frac{5\ln d}{d}\right) - \alpha\ln\lambda(\alpha) = \left[-\frac{25}{2} + 6c - \frac{c^2}{2} + O\!\left(\frac{\ln\ln d}{\ln d}\right)\right]\frac{(\ln d)^2}{d} \le \left(-\frac{5}{2} + O\!\left(\frac{\ln\ln d}{\ln d}\right)\right)\frac{(\ln d)^2}{d},$$
     strictly below $-\frac{(c-1)^2}{2}\frac{(\ln d)^2}{d}$ since $\frac{(c-1)^2}{2} \le \frac{1}{2}$ on $[1 + \varepsilon, 2]$.
   - *Compact range $\alpha' = c'\frac{\ln d}{d}$ with $c' \in [1, 5]$:* Here $b_1 = (c-1)\frac{\ln d}{d} \in [\varepsilon\frac{\ln d}{d}, \frac{\ln d}{d}]$, $b_2 = (c'-1)\frac{\ln d}{d} \in [0, 4\frac{\ln d}{d}]$, $\gamma^* \le 4 b_1 b_2 \le 16\frac{(\ln d)^2}{d^2}$ (so $d\gamma^*\ln(1/\gamma^*) = O(\frac{(\ln d)^3}{d}) = o(\frac{(\ln d)^2}{d})$ uniformly, including at $c' = 1$ where $b_2 = \gamma^* = 0$), and $\sup_{u \in [0, 4]} |u\ln u| = 4\ln 4 < \infty$. Hence Taylor expansion holds **uniformly** over ALL $(c, c') \in [1 + \varepsilon, 2] \times [1, 5]$:
     $$Q(\alpha') = \left[(c'-1) - \frac{(c')^2 - 1}{2} + (c'-c)(c-1) + O\!\left(\frac{\ln\ln d}{\ln d}\right)\right]\frac{(\ln d)^2}{d} = \left[-\frac{(c'-c)^2}{2} - \frac{(c-1)^2}{2} + O\!\left(\frac{\ln\ln d}{\ln d}\right)\right]\frac{(\ln d)^2}{d}.$$
   Combining both ranges gives $\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d, c\frac{\ln d}{d}) \ge \big(\frac{(c-1)^2}{2} - O(\frac{\ln\ln d}{\ln d})\big)\frac{(\ln d)^2}{d} \ge \frac{\varepsilon^2}{4}\frac{(\ln d)^2}{d} > 0$ **uniformly** for all $c \in [1 + \varepsilon, 2]$ and all $d \ge d_0(\varepsilon)$, hence $\limsup_{d\to\infty}\frac{d}{\ln d}\alpha_{\mathrm{shat}}^{\mathrm{GC}}(d) \le 1$.  
   *Matching uniform lower bound on $\alpha_{\mathrm{shat}}^{\mathrm{GC}}(d)$ (over ALL smaller $\alpha$) and upper bound on $\gamma_{\mathrm{shat}}^{\mathrm{GC}}$:* For any fixed $c_0 \in (0, 1)$ and all sufficiently large $d$, **every** $\alpha \in (0, c_0\frac{\ln d}{d}]$ satisfies $\alpha \le \frac{\ln d + \ln\ln d}{d}$, so Part 1 already gives $\sup_{\alpha' \in [\rho, 1/2)} Q(\alpha') \ge \Psi_d(\alpha, \alpha, \rho) - s_d(\alpha) > 0$ for every $\rho \in (\alpha^2, \alpha)$, hence $\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d, \alpha) \le 0$ uniformly for ALL $\alpha \in (0, c_0\frac{\ln d}{d}]$ (including $\alpha = o(\ln d/d)$), proving $\alpha_{\mathrm{shat}}^{\mathrm{GC}}(d) \ge c_0\frac{\ln d}{d}$. Meanwhile, for any $c \in [1 + \varepsilon, 2]$ and any $\rho = \alpha - u\frac{\ln d}{d}$ ($u \in (0, c)$), Lemma 2.1 with $\ln\frac{\alpha}{b^2} > \ln\frac{1}{\alpha} = \ln d - \ln\ln d - \ln c$ gives uniformly
   $$\sup_{\alpha' \in [\rho, 1/2)} Q(\alpha') \ge \Psi_d(\alpha, \alpha, \rho) - s_d(\alpha) \ge u\frac{\ln d}{d}\!\left[\left(1 - c + \frac{u}{2}\right)\ln d - \ln\ln d - O(1)\right] \ge -\left(\frac{(c-1)^2}{2} + O\!\left(\frac{\ln\ln d}{\ln d}\right)\right)\frac{(\ln d)^2}{d},$$
   proving the matching uniform upper bound on $\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d, c\frac{\ln d}{d})$ and completing (2).

3. *Global 2-OGP and exact first sign change of the diagonal GC maximum:* For $\alpha = c\frac{\ln d}{d}$ ($c > 1 + \frac{1}{\sqrt{2}}$), evaluating at $\rho = \frac{\ln d}{d}$ gives $\Psi_d(\alpha, \alpha, \frac{\ln d}{d}) = \big(2c - c^2 - \frac{1}{2} + o_d(1)\big)\frac{(\ln d)^2}{d} < 0$, so $\limsup_{d\to\infty}\frac{d}{\ln d}\alpha_{\mathrm{2-OGP}}^{\mathrm{ann}}(d) \le 1 + \frac{1}{\sqrt{2}}$. Conversely, fix any $c_0 \in (1, 1 + \frac{1}{\sqrt{2}})$ and take **any** $\alpha \in (0, c_0\frac{\ln d}{d}]$ and **any** $\rho \in (\alpha^2, \alpha)$:
   - If $\alpha \in (0, \frac{\ln d}{d}]$ (including all $\alpha = o(\ln d/d)$): Part 1 gives $\Psi_d(\alpha, \alpha, \rho) > s_d(\alpha) > 0$ for all large $d$ (since $s_d(\alpha) > 0$ on $(0, \alpha_{\mathrm{1st}}(d))$).
   - If $\alpha = c\frac{\ln d}{d}$ with $c \in [1, c_0]$: adding $s_d(\alpha) = \big(c - \frac{c^2}{2} - O(\frac{\ln\ln d}{\ln d})\big)\frac{(\ln d)^2}{d}$ to the uniform lower bound of Part 2 gives $\Psi_d(\alpha, \alpha, \rho) \ge \big(2c - c^2 - \frac{1}{2} - O(\frac{\ln\ln d}{\ln d})\big)\frac{(\ln d)^2}{d} \ge \big(2c_0 - c_0^2 - \frac{1}{2} - O(\frac{\ln\ln d}{\ln d})\big)\frac{(\ln d)^2}{d} > 0$ uniformly for all $c \in [1, c_0]$ and all $\rho \in (\alpha^2, \alpha)$.
   Thus $\inf_{\rho \in (\alpha^2, \alpha)} \Psi_d(\alpha, \alpha, \rho) \ge 0$ for every $\alpha \in (0, c_0\frac{\ln d}{d}]$, proving $\alpha_{\mathrm{2-OGP}}^{\mathrm{ann}}(d) \ge c_0\frac{\ln d}{d}$.

   Finally, for the diagonal ($I_1 = I_2$) grand-canonical maximum $D_d(\alpha) := \sup_{x \in (0, 1/2)} [s_d(x) + 2x\ln\lambda(\alpha) - 2\phi_d(\alpha)]$, because $s_d''(x) < 0$ on $(0, 1/2)$ and $\lambda : (0, 1/2) \to (0, \infty)$ is a strictly increasing $C^\infty$ bijection, the supremum is attained at the unique root $x^*(\alpha) \in (0, 1/2)$ of $\lambda(x^*(\alpha)) = \lambda(\alpha)^2$. Using $\phi_d'(\alpha) = \alpha\lambda'(\alpha)/\lambda(\alpha)$ and the envelope theorem yields the exact derivative identity for **every** $d \ge 3$ and $\alpha \in (0, 1/2)$:
   $$D_d'(\alpha) = 2\big(x^*(\alpha) - \alpha\big)\frac{\lambda'(\alpha)}{\lambda(\alpha)}.$$
   Let $\alpha_1(d) \in (0, 1/2)$ be the unique root of $\lambda(\alpha_1(d)) = 1$ (equivalently $s_d'(\alpha_1(d)) = 0$). Since $\lambda'(\alpha)/\lambda(\alpha) > 0$:
   - On $(0, \alpha_1(d))$: $\lambda(\alpha) < 1 \implies \lambda(x^*(\alpha)) = \lambda(\alpha)^2 < \lambda(\alpha) \implies x^*(\alpha) < \alpha \implies D_d'(\alpha) < 0$. Because $\lim_{\alpha \downarrow 0} D_d(\alpha) = 0$, this forces $D_d(\alpha) < 0$ **strictly** for every $\alpha \in (0, \alpha_1(d)]$.
   - On $(\alpha_1(d), 1/2)$: $\lambda(\alpha) > 1 \implies \lambda(x^*(\alpha)) = \lambda(\alpha)^2 > \lambda(\alpha) \implies x^*(\alpha) > \alpha \implies D_d'(\alpha) > 0$, with $D_d(\alpha_{\mathrm{1st}}(d)) > s_d(\alpha_{\mathrm{1st}}(d)) = 0$.
   Hence for every $d \ge 3$, $D_d(\alpha)$ has a **unique** (therefore first!) sign change $\alpha_{\mathrm{2nd}}^{\mathrm{GC,diag}}(d) \in (\alpha_1(d), \alpha_{\mathrm{1st}}(d))$. Evaluating at $\alpha = c\frac{\ln d}{d}$ ($c \in (1, 2)$) gives $x^*(\alpha) = (2c - 1 + o_d(1))\frac{\ln d}{d}$ and $D_d(\alpha) = \big(\frac{(2c-1)^2}{2} - c^2 + o_d(1)\big)\frac{(\ln d)^2}{d}$, which changes sign uniquely at $c = 1 + \frac{1}{\sqrt{2}}$, proving $\alpha_{\mathrm{2nd}}^{\mathrm{GC,diag}}(d) = (1 + \frac{1}{\sqrt{2}} + o_d(1))\frac{\ln d}{d}$. $\blacksquare$

---

## 5. Theorem 3: Rigorous Counting-vs-Sampling Separation in the Zero-Free RS Regime

Chen, Wang, and Zhang (`arXiv:2610.40510`, Theorem 1.2 & Corollary 1.3) prove that for every $d \ge 3$ and every fixed rational $\alpha \in (0, \alpha_{\mathrm{RSB}}(d))$, where $\alpha_{\mathrm{RSB}}(d) = \frac{2\ln d - 2\ln\ln d + 2 - 2\ln 2 + o_d(1)}{d}$, the hard-core partition function $Z_G(\alpha)$ admits a deterministic polynomial-time $(1 \pm \varepsilon)$-multiplicative approximation w.h.p. over $G \sim \mathcal{G}_{n,d}$, and moreover satisfies thermodynamic replica symmetry $\frac{1}{n}\ln Z_G(\alpha) \xrightarrow{p} \phi_d(\alpha) = s_d(\alpha) + \alpha\ln\lambda(\alpha)$ and exponential planted overlap concentration around $\alpha^2$.

Define the **grand-canonical planted-shell bottleneck exponent**:
$$\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d, \alpha) := -\inf_{\rho \in (\alpha^2, \alpha)} \sup_{\alpha' \in [\rho, 1/2)} \Big[\Psi_d(\alpha, \alpha', \rho) + (\alpha' - \alpha)\ln\lambda(\alpha) - s_d(\alpha)\Big].$$

### 5.1. Theorem 3A: Exponential Mixing-Time Lower Bound Across the Zero-Free Counting Regime

**Theorem 3A (Counting-vs-Sampling Separation Across $\big[(1+\varepsilon)\frac{\ln d}{d},\; \alpha_{\mathrm{RSB}}(d)\big)$).**  
*Fix any $d \ge 29$ and any rational $\alpha \in (0, \alpha_{\mathrm{RSB}}(d))$ for which $\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d, \alpha) > 0$. (By Proposition 2.1(2)'s uniform bound on $c \in [1 + \varepsilon, 2]$, for every fixed $\varepsilon \in (0, 1)$ there exists $d_0(\varepsilon)$ such that for every fixed $d \ge d_0(\varepsilon)$, **every** fixed rational $\alpha \in \big[(1+\varepsilon)\frac{\ln d}{d},\; \alpha_{\mathrm{RSB}}(d)\big)$ satisfies $\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d, \alpha) \ge \frac{\varepsilon^2}{4}\frac{(\ln d)^2}{d} > 0$.) Then with probability $1 - o_n(1)$ over $G \sim \mathcal{G}_{n,d}$, the hard-core Gibbs measure $\mu_{G,\alpha}$ exhibits an exponential conductance bottleneck: every reversible Markov chain on $\mathcal{I}(G)$ with stationary distribution $\mu_{G,\alpha}$ whose single-step transitions alter at most $k = o(n)$ vertices (including single-site Glauber dynamics $k = 1$ and constant-block Glauber dynamics) has mixing time*
$$t_{\mathrm{mix}}\!\left(\frac{1}{4}\right) \ge \frac{1}{4}\exp\!\left(\frac{1}{2}\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d, \alpha)\, n\right).$$

**Proof.**  
Set $\gamma_0 := \gamma_{\mathrm{shat}}^{\mathrm{GC}}(d, \alpha) > 0$, and let $\rho_* \in (\alpha^2, \alpha)$ be a witness achieving $\sup_{\alpha' \in [\rho_*, 1/2)} \big[\Psi_d(\alpha, \alpha', \rho_*) + (\alpha' - \alpha)\ln\lambda(\alpha) - s_d(\alpha)\big] \le -\frac{3}{4}\gamma_0$. By continuity of $\Psi_d(\alpha_1, \alpha', \rho)$ in $(\alpha_1, \rho)$ (uniformly on compact intervals, and using the strict concavity tail bound $\Psi_d(\alpha_1, \alpha', \rho) \le h(\alpha_1) + s_d(\alpha')$ near $\alpha' \to 1/2$), there exists $\delta > 0$ (with $\alpha - \delta > \rho_*$) such that for every $\alpha_1 \in [\alpha - \delta, \alpha + \delta]$, every $\rho \in [\rho_*, \rho_* + \delta]$, and every $\alpha' \in [\rho, 1/2)$,
$$\Psi_d(\alpha_1, \alpha', \rho) + (\alpha' - \alpha_1)\ln\lambda(\alpha) - s_d(\alpha_1) \le -\frac{2}{3}\gamma_0.$$

**Step 1 (Exponential size concentration under $\mu_{G,\alpha}$).**  
For $g_\alpha(\alpha') := s_d(\alpha') + \alpha'\ln\lambda(\alpha)$, we have $g_\alpha'(\alpha') = \ln\lambda(\alpha) - \ln\lambda(\alpha')$, so $g_\alpha$ is strictly concave on $(0, 1/2)$ with unique global maximum $g_\alpha(\alpha) = \phi_d(\alpha)$. Let $\eta_1 := \frac{1}{2}\min\big(\phi_d(\alpha) - g_\alpha(\alpha - \delta),\; \phi_d(\alpha) - g_\alpha(\alpha + \delta)\big) > 0$, and set $\eta := \min(\frac{1}{2}\eta_1,\; \frac{1}{24}\gamma_0)$. Since $\alpha < \alpha_{\mathrm{RSB}}(d)$, the event $\mathcal{E}_Z := \{Z_G(\alpha) \ge e^{(\phi_d(\alpha) - \eta)n}\}$ has probability $1 - o_n(1)$ over $G \sim \mathcal{G}_{n,d}$ (`arXiv:2610.40510`, Theorem 1.1). Since $\mathbb{E}_{\mathcal{G}_{n,d}}\big[\sum_{|I| \notin [(\alpha-\delta)n, (\alpha+\delta)n]} \lambda(\alpha)^{|I|}\big] \le O_d(n) e^{(\phi_d(\alpha) - 2\eta_1 + o(1))n}$, Markov's inequality implies that on $\mathcal{E}_Z$, $\mu_{G,\alpha}(|I|/n \notin [\alpha-\delta, \alpha+\delta]) \le e^{-\eta_1 n}$ w.h.p.

**Step 2 (Cluster boundary bottleneck via planted-to-Gibbs transfer).**  
For any $I_0 \in \mathcal{I}(G)$, define its cluster and $k$-step boundary shell:
$$C(I_0) := \big\{I' \in \mathcal{I}(G) : |I' \cap I_0| \ge \rho_* n\big\}, \qquad \partial_k C(I_0) := \big\{I' \in \mathcal{I}(G) : \rho_* n \le |I' \cap I_0| \le \rho_* n + k\big\}.$$
Since $I_0 \in C(I_0)$, we have $\mu_{G,\alpha}(C(I_0)) \ge \mu_{G,\alpha}(\{I_0\}) = \lambda(\alpha)^{|I_0|} / Z_G(\alpha)$, whence
$$\frac{\mu_{G,\alpha}(\partial_k C(I_0))}{\mu_{G,\alpha}(C(I_0))} \le \sum_{I' \in \partial_k C(I_0)} \lambda(\alpha)^{|I'| - |I_0|} =: R_k(G, I_0).$$
For $k = o(n)$ and large $n$, we have $k/n \le \delta$. Let $\mathcal{I}_\delta(G) := \{I_0 \in \mathcal{I}(G) : |I_0|/n \in [\alpha - \delta, \alpha + \delta]\}$. Using $p_{\mathrm{simp}}(n,d) = \Theta_d(1)$, the annealed expectation of the bad Gibbs mass on $\mathcal{E}_Z$ satisfies:
$$\mathbb{E}_{\mathcal{G}_{n,d}}\!\left[\mathbf{1}_{\mathcal{E}_Z} \sum_{I_0 \in \mathcal{I}_\delta(G)} \mu_{G,\alpha}(I_0) \, R_k(G, I_0)\right] \le e^{-(\phi_d(\alpha) - \eta)n} \, \mathbb{E}_{\mathcal{G}_{n,d}}\!\left[\sum_{I_0 \in \mathcal{I}_\delta(G)} \sum_{I' \in \partial_k C(I_0)} \lambda(\alpha)^{|I'|}\right].$$
For each fixed $|I_0| = \alpha_1 n$, $|I'| = \alpha' n$, $|I_0 \cap I'| = \rho n$ with $\alpha_1 \in [\alpha-\delta,\alpha+\delta]$ and $\rho \in [\rho_*, \rho_* + k/n]$, the inner expectation is at most $O_d(1)\exp\big((\Psi_d(\alpha_1, \alpha', \rho) + \alpha'\ln\lambda(\alpha) + o(1))n\big)$. Adding and subtracting $s_d(\alpha_1) + \alpha_1\ln\lambda(\alpha) = g_\alpha(\alpha_1) \le \phi_d(\alpha)$ yields
$$\Psi_d(\alpha_1, \alpha', \rho) + \alpha'\ln\lambda(\alpha) - \phi_d(\alpha) \le \Psi_d(\alpha_1, \alpha', \rho) + (\alpha' - \alpha_1)\ln\lambda(\alpha) - s_d(\alpha_1) \le -\frac{2}{3}\gamma_0.$$
Summing over the at most $n^3$ choices of $(|I_0|, |I'|, |I_0 \cap I'|)$ gives
$$\mathbb{E}_{\mathcal{G}_{n,d}}\!\left[\mathbf{1}_{\mathcal{E}_Z} \, \mathbb{E}_{I_0 \sim \mu_{G,\alpha}}\!\left[\mathbf{1}_{I_0 \in \mathcal{I}_\delta(G)} R_k(G, I_0)\right]\right] \le O_d(n^3)\exp\!\left(\left(\eta - \frac{2}{3}\gamma_0 + o(1)\right)n\right) \le \exp\!\left(-\frac{7}{12}\gamma_0 n\right).$$
By Markov's inequality, w.h.p. over $G \sim \mathcal{G}_{n,d}$, at least a $1 - o(1)$ fraction of $I_0 \sim \mu_{G,\alpha}$ simultaneously satisfies $I_0 \in \mathcal{I}_\delta(G)$ and $\frac{\mu_{G,\alpha}(\partial_k C(I_0))}{\mu_{G,\alpha}(C(I_0))} \le \exp(-\frac{1}{2}\gamma_0 n)$.

**Step 3 (Cluster weight $\le 1/2$ and Cheeger lower bound).**  
Inside the replica-symmetric regime $\alpha < \alpha_{\mathrm{RSB}}(d)$, two independent samples $I_0, I' \sim \mu_{G,\alpha}$ satisfy $\mathbb{E}_G[\mu_{G,\alpha}^{\otimes 2}(|I_0 \cap I'| \ge \rho_* n)] \to 0$ (by RS overlap concentration around $\alpha^2 < \rho_*$, `arXiv:2610.40510`, Sec. 3). Since $\mathbb{E}_{I_0 \sim \mu_{G,\alpha}}[\mu_{G,\alpha}(C(I_0))] = \mu_{G,\alpha}^{\otimes 2}(|I_0 \cap I'| \ge \rho_* n)$, Markov's inequality gives $\mu_{G,\alpha}(C(I_0)) \le \frac{1}{2}$ for a $1 - o(1)$ fraction of $I_0 \sim \mu_{G,\alpha}$ w.h.p.

Thus, w.h.p. over $G \sim \mathcal{G}_{n,d}$, there exists $I_0 \in \mathcal{I}(G)$ whose cluster $A := C(I_0)$ satisfies $0 < \mu_{G,\alpha}(A) \le \frac{1}{2}$ and $\frac{\mu_{G,\alpha}(\partial_k A)}{\mu_{G,\alpha}(A)} \le \exp(-\frac{1}{2}\gamma_0 n)$. For any reversible Markov chain $P$ on $\mathcal{I}(G)$ with stationary measure $\mu_{G,\alpha}$ and Hamming step size at most $k$, any transition from $A$ to $A^c$ must originate in $\partial_k A$, so the conductance satisfies
$$\Phi(A) = \frac{\sum_{x \in A, y \in A^c} \mu_{G,\alpha}(x) P(x, y)}{\mu_{G,\alpha}(A)} \le \frac{\mu_{G,\alpha}(\partial_k A)}{\mu_{G,\alpha}(A)} \le \exp\!\left(-\frac{1}{2}\gamma_0 n\right).$$
By the standard conductance mixing-time lower bound (Sinclair–Jerrum / Levin–Peres), $t_{\mathrm{mix}}(1/4) \ge \frac{1}{4\Phi(A)} \ge \frac{1}{4}\exp(\frac{1}{2}\gamma_0 n)$.

**Asymptotic exponent at $\alpha = c\frac{\ln d}{d}$ ($c \in (1, 2)$):** Evaluating at $\rho = \frac{\ln d}{d}$ ($r = 1$) and $\alpha' = c'\frac{\ln d}{d}$ ($c' \ge 1$) with $\ln\lambda(\alpha) = (c - 1 + o_d(1))\ln d$ yields
$$\Psi_d(\alpha, \alpha', \rho) + (\alpha' - \alpha)\ln\lambda(\alpha) - s_d(\alpha) = \left[(c' - 1) - \frac{(c')^2 - 1}{2} + (c' - c)(c - 1) + o_d(1)\right]\frac{(\ln d)^2}{d}.$$
Using the exact algebraic identity $(c' - 1) - \frac{(c')^2 - 1}{2} + (c' - c)(c - 1) = -\frac{1}{2}(c' - c)^2 - \frac{1}{2}(c - 1)^2$ (maximized at $c' = c$), we obtain $\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d, c\frac{\ln d}{d}) \ge \big(\frac{(c-1)^2}{2} - o_d(1)\big)\frac{(\ln d)^2}{d}$, while checking $\rho = r\frac{\ln d}{d}$ gives the matching upper bound $\frac{(c-1)^2}{2}$ (achieved uniquely at $r = 1$). $\blacksquare$

### 5.2. Theorem 3B: Certified Finite-$d$ Annealed Rate Inequalities

Without invoking `arXiv:2610.40510`, our outward-rounded interval verifier (`verify.py`, Test 3) certifies the following finite-$d$ configuration-model rate inequalities, which we state with their exact local-concavity neighborhoods and scope boundaries:

**Theorem 3B (Certified Finite-$d$ Annealed Second-Moment & Barrier Rate Inequalities).**  
*At each of the following finite degrees and densities, define the certified neighborhood $I_{\mathrm{loc}} := [\alpha^2 - \delta_{\mathrm{loc}},\; \alpha^2 + \delta_{\mathrm{loc}}]$ with $\delta_{\mathrm{loc}} = \min\big(\frac{\alpha^2}{4},\; \frac{\alpha - \alpha^2}{40}\big)$:*
- *$d = 300,\; \alpha = 0.02825$ ($\alpha^2 = 7.980625 \times 10^{-4}$, $\delta_{\mathrm{loc}} = 1.99515625 \times 10^{-4}$):*
  1. *strict local concavity $\partial_\rho^2 \Psi_{300}(\alpha,\alpha,\rho) \le -362.018 < 0$ for all $\rho \in I_{\mathrm{loc}}$ (hence $\Psi_{300}(\alpha,\alpha,\rho) - 2 s_{300}(\alpha) \le -181.009 (\rho - \alpha^2)^2$ on $I_{\mathrm{loc}}$);*
  2. *uniform exterior negative excess $\max_{\rho \in [0,\alpha] \setminus I_{\mathrm{loc}}} [\Psi_{300}(\alpha,\alpha,\rho) - 2 s_{300}(\alpha)] \le -1.233 \times 10^{-5} < 0$;*
  3. *microcanonical annealed barrier $\Psi_{300}(\alpha,\alpha,\rho_*) - s_{300}(\alpha) \le -3.713 \times 10^{-4} < 0$ at $\rho_* = 0.01100$.*
- *$d = 500,\; \alpha = 0.01860$ ($\alpha^2 = 3.4596 \times 10^{-4}$, $\delta_{\mathrm{loc}} = 8.649 \times 10^{-5}$):*
  1. *$\partial_\rho^2 \Psi_{500}(\alpha,\alpha,\rho) \le -1302.449 < 0$ on $I_{\mathrm{loc}}$;*
  2. *$\max_{\rho \in [0,\alpha] \setminus I_{\mathrm{loc}}} [\Psi_{500}(\alpha,\alpha,\rho) - 2 s_{500}(\alpha)] \le -3.727 \times 10^{-6} < 0$;*
  3. *$\Psi_{500}(\alpha,\alpha,\rho_*) - s_{500}(\alpha) \le -1.221 \times 10^{-3} < 0$ at $\rho_* = 0.00800$.*
- *$d = 1000,\; \alpha = 0.01040$ ($\alpha^2 = 1.0816 \times 10^{-4}$, $\delta_{\mathrm{loc}} = 2.704 \times 10^{-5}$):*
  1. *$\partial_\rho^2 \Psi_{1000}(\alpha,\alpha,\rho) \le -5461.359 < 0$ on $I_{\mathrm{loc}}$;*
  2. *$\max_{\rho \in [0,\alpha] \setminus I_{\mathrm{loc}}} [\Psi_{1000}(\alpha,\alpha,\rho) - 2 s_{1000}(\alpha)] \le -1.833 \times 10^{-6} < 0$;*
  3. *$\Psi_{1000}(\alpha,\alpha,\rho_*) - s_{1000}(\alpha) \le -1.488 \times 10^{-3} < 0$ at $\rho_* = 0.00480$.*

*Direct annealed consequence and explicit scope limit:* Combining (1) and (2) via the standard Laplace / Stirling saddle-point bound on $\mathbb{E}_{\mathrm{CM}_{n,d}}[N(\alpha)^2] = \sum_{\rho n} \mathbb{E}_{\mathrm{CM}_{n,d}}[N_2(\alpha,\alpha,\rho)]$ implies $\mathbb{E}_{\mathrm{CM}_{n,d}}[N(\alpha)^2] / \mathbb{E}_{\mathrm{CM}_{n,d}}[N(\alpha)]^2 = O_d(1)$ (and hence $\mathbb{P}_{\mathrm{CM}_{n,d}}(N(\alpha) \ge \frac{1}{2}\mathbb{E}_{\mathrm{CM}_{n,d}}[N(\alpha)]) = \Omega_d(1)$ by Paley–Zygmund). Notice that inside $I_{\mathrm{loc}}$, the excess approaches $0$ quadratically as $\rho \to \alpha^2$ (for example, at $d = 300, \alpha = 0.02825, \rho = 0.0007990625 = \alpha^2 + 10^{-6} \in I_{\mathrm{loc}}$, `verify.py` certifies $\Psi_{300}(\alpha,\alpha,\rho) - 2 s_{300}(\alpha) \in [-4.95138 \times 10^{-10},\, -4.95136 \times 10^{-10}] > -1.17 \times 10^{-9}$, consistent with the local quadratic bound rather than the exterior bound $-1.233 \times 10^{-5}$). Upgrading the $\Omega_d(1)$ Paley–Zygmund bound on $\mathrm{CM}_{n,d}$ to $1 - o(1)$ w.h.p. quenched microcanonical shattering and overlap concentration on $\mathcal{G}_{n,d}$ would require a full small-subgraph conditioning / cycle-variance calculation, which we do not carry out here; Theorem 3B is therefore strictly limited to the proved rate inequalities and the resulting $O_d(1)$ configuration-model second-moment ratio.

*(Grand-canonical finite-$d$ rate certificates: `verify.py` also certifies strictly positive planted-shell bottleneck rates $\gamma_{\mathrm{shat}}^{\mathrm{GC}} > 0$ at $d = 50$ ($\ge 2.076 \times 10^{-4}$), $d = 100$ ($\ge 1.051 \times 10^{-3}$), $d = 500$ ($\ge 1.887 \times 10^{-3}$), $d = 1000$ ($\ge 1.755 \times 10^{-3}$), and $d = 20000$ ($\ge 4.109 \times 10^{-6}$ at $\alpha = 0.000684, \rho_* = 0.000440$), feeding directly into Theorem 3A whenever $\alpha < \alpha_{\mathrm{RSB}}(d)$. At $d = 20000, \alpha = 0.000684$, `verify.py` additionally certifies the **diagonal** ($I_1 = I_2$) grand-canonical second-moment rate inequality $\max_{x \in (0, 1/2)} [s_d(x) + 2x\ln\lambda(\alpha) - 2\phi_d(\alpha)] \le -2.453 \times 10^{-5} < 0$; because the diagonal bound alone does not control unequal-set overlaps $I_1 \neq I_2$, we do not claim a self-contained finite-$d$ grand-canonical second-moment proof at $d = 20000$.)*

---

## 6. Theorem 4: Complexity-Theoretic Boundary of `PC-12583`

**Theorem 4 (Conditional Barrier to Unconditional Negative Resolution).**  
*If $\mathsf{NP} \subseteq \mathsf{BPP}$ (in particular, if $\mathsf{P} = \mathsf{NP}$), then `PC-12583` has a POSITIVE answer for every $\varepsilon \in (0, 1)$.*

**Proof.**  
The decision problem $\mathrm{INDSET} = \{(G, k) : \alpha(G) \ge k\}$ belongs to $\mathsf{NP}$. Assuming $\mathsf{NP} \subseteq \mathsf{BPP}$, standard probability amplification yields a randomized polynomial-time oracle $\mathcal{O}(G, k)$ deciding whether $\alpha(G) \ge k$ with error probability at most $\frac{1}{4n^2}$ on every $n$-vertex graph $G$. Given $G \sim \mathcal{G}_{n,d}$:
1. Find $k^* = \alpha(G)$ via binary search over $k \in \{0, 1, \dots, n\}$ using $\lceil \log_2(n+1) \rceil$ calls to $\mathcal{O}(G, k)$.
2. Perform standard vertex-by-vertex self-reduction: iterate over $v = 1, \dots, n$; query $\mathcal{O}(G - v, k^*)$—if YES, delete $v$ from $G$ (keeping $k^*$ unchanged), else commit $v$ to $I$, delete $\{v\} \cup N_G(v)$, and decrement $k^* \leftarrow k^* - 1$.

The algorithm runs in polynomial time, makes at most $n + \lceil \log_2(n+1) \rceil$ oracle calls, and by a union bound outputs an **exact maximum independent set** $I^*$ of $G$ with probability at least $1 - \frac{1}{2n}$. Since for every fixed $\varepsilon \in (0, 1)$ and sufficiently large $d$, $\alpha(G) \ge (2 - o_d(1))\frac{\ln d}{d} n > (1 + \varepsilon)\frac{\ln d}{d} n$ with probability $1 - o_n(1)$ over $G \sim \mathcal{G}_{n,d}$ (Frieze–Łuczak 1992; Ding–Sly–Sun 2016), this polynomial-time algorithm answers `PC-12583` affirmatively. $\blacksquare$

**Summary of What Is Proved vs. What Remains Open:**
- **Proved here:** (i) Optimal $(1+\varepsilon)\frac{\ln d}{d}$ barrier directly on simple random $d$-regular graphs $\mathcal{G}_{n,d}$ for all switching-stable algorithms, linear-degree matching/adjacency polynomials, and growing-radius local/MPNN/GNN algorithms (Theorem 1); (ii) exact finite-$d$ pairwise overlap landscape, certified sharp $d = 29$ Kesten–Stigum annealed overlap-exclusion onset below $\alpha_{\mathrm{1st}}(d)$, and globally justified large-$d$ annealed threshold asymptotics (Theorem 2 & Proposition 2.1); (iii) rigorous exponential mixing-time lower bound and counting-vs-sampling separation throughout Chen–Wang–Zhang's zero-free RS counting regime $\big((1+\varepsilon)\frac{\ln d}{d}, \alpha_{\mathrm{RSB}}(d)\big)$ (Theorem 3A) plus self-contained certified finite-$d$ annealed rate inequalities (Theorem 3B); and (iv) the $\mathsf{NP} \not\subseteq \mathsf{BPP}$ obstruction to an unconditional negative resolution (Theorem 4).
- **Still open:** Determining whether any *non-stable, non-low-degree* randomized polynomial-time algorithm (for example, one exploiting algebraic cancellations or global LP/SDP rounding outside bounded switching influence) can surpass $\frac{\ln d}{d} n$ on $\mathcal{G}_{n,d}$, or proving average-case hardness of $\mathcal{G}_{n,d}$ independent set under a standard worst-case or cryptographic assumption.

---

## 7. Independent Verification and References

### 7.1. Independent Verification Summary

The standalone pure-Python-3 verifier `submission/verify.py` (zero external dependencies; executed in isolation via `python3 -u -B -I -W error verify.py`, completing in $\approx 16\,\mathrm{s}$) independently verifies:
0. Outward-rounded `IV.sqrt` bracketing via exact squaring inequalities under `ROUND_FLOOR`/`ROUND_CEILING` (repairing Python's `Decimal.sqrt()` half-to-even rounding; certifying strict `lo^2 < n < hi^2` in 120-digit arithmetic for $n \in \{2, 3, 5, 7, 28, 29, 50\}$ with width $10^{-49}$ for $\sqrt{2}$).
1. Exact rational (`fractions.Fraction`) LDL$^T$ PSD certification and explicit rational eigenvector witnesses for Lemma 1.1 at $2m = 4, 6$, plus negative control ($D=2$ refutes the $D=1$ bound $2/3$), plus certified $N=105$ ($2m = 8, D \in \{1, 2, 3\}$) verification to residual $< 2 \times 10^{-14}$.
2. 50-digit outward-rounded interval arithmetic certifying Theorem 2A's identities, Theorem 2B's exact $d = 28$ vs. $d = 29$ Kesten–Stigum crossing ($3 \le d \le 50$ plus universal $d \ge 50$ tail certificate $g(7) > 0.0455 > 0$), all 7 annealed overlap-exclusion witnesses ($d \in \{29, 30, 50, 100, 300, 500, 1000\}$), the $d = 29$ scope check confirming $m_{29}(\alpha) \le -9.818 \times 10^{-4} < -5 \times 10^{-4}$ on $[0.1588, 0.16]$ and $s_{29}(0.16) < 0$, the global lower bound of Lemma 2.1 / Proposition 2.1, the Theorem 3B finite-$d$ local concavity and exterior excess bounds at $d \in \{300, 500, 1000\}$ (including explicit reproduction of the interior point $d = 300, \alpha = 0.02825, \rho = 0.0007990625$ with excess $\approx -4.951 \times 10^{-10} > -1.17 \times 10^{-9}$), and all 5 grand-canonical planted-shell bottlenecks (including $d = 20000$ diagonal second-moment rate negativity).
3. Exact constant checks for Lemma 1.3 and Theorem 1A, plus negative controls at $d = 28$ ($\partial_\rho^2 \Psi_{28} > +0.78 > 0$) and below threshold ($a = 0.9 < 1$, where the sequential OGP exponent diverges positively as $K$ grows).

### 7.2. Primary Sources Inspected

Every primary reference below was directly retrieved and inspected from its source manuscript:
1. A. S. Wein, *Optimal Low-Degree Hardness of Maximum Independent Set*, `https://arxiv.org/abs/2010.06563` (2020; published in *Math. Stat. Learn.* 2022).
2. B. Huang and M. Sellke, *Strong Low Degree Hardness for Stable Optimization Problems*, `https://arxiv.org/abs/2501.06427v2` (2025/2026, Corollary 3.16).
3. B. Gerencsér and V. Harangi, *Second moment method for independent sets in random regular graphs*, `https://arxiv.org/abs/2510.12600v2` (2025/2026, Eq. (8), Section 4, and Claim 8.1).
4. J. Sahasrabudhe, *Probabilistic combinatorics at exponentially small scales*, `https://arxiv.org/abs/2512.15077` (Dec 2025, ICM 2026 survey).
5. Z. Chen, C. Wang, and X. Zhang, *Zero-Freeness for Random Regular Graphs up to the Replica Symmetry Breaking Threshold*, `https://arxiv.org/abs/2610.40510` (Nov 2026).
6. J. Schillewaert and J. Verstraëte, *Maximal Independent Sets in Set Systems*, `https://borowiecki.dev/pdf/2611.20167` / `https://arxiv.org/abs/2611.20167` (Nov 2026, Concluding Remarks, p. 156).

Standard foundational background results cited inside these primary sources (e.g., Frobenius's transposition character formula on $(S_{2m}, B_m)$, Bollobás's configuration-model simplicity probability $\exp(-(d^2-1)/4)$, Frieze–Łuczak 1992, Ding–Sly–Sun 2016, Gamarnik–Sudan 2014/2017, Rahman–Virág 2017, Sinclair–Jerrum conductance bound) are used only where explicitly stated or re-proved from first principles above.
