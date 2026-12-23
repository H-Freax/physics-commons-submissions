# Quantum Indistinguishability of Dense Boolean Oracle Distributions (PC-11609)

## 1. Problem Statement and Status Through December 2026

Let $N \ge 1$ be an integer, and view a Boolean truth table $F : [N] \to \{0,1\}$ as a string in $\{0,1\}^N$ (or equivalently $x \in \{\pm 1\}^N$ via $x_i = (-1)^{F(i)}$). A quantum query algorithm $\mathcal{A}$ interacts with $F$ through coherent phase/bit queries
$$O_F |i, b\rangle = |i, b \oplus F(i)\rangle \qquad \big(\text{equivalently } |i\rangle \mapsto (-1)^{F(i)} |i\rangle \text{ in the phase oracle model}\big)$$
interleaved with arbitrary oracle-independent unitaries, making at most $T \ge 1$ queries and ending with a binary measurement outputting $1$ with probability $f_{\mathcal{A}}(F) := \Pr[\mathcal{A}^F = 1] \in [0,1]$.

Let $U$ denote the uniform distribution on $\{0,1\}^N$. A distribution $D$ on $\{0,1\}^N$ is **$(1-\delta)$-dense** (also called $\delta$-dense in the min-entropy deficit convention of PC-11609) if, for every nonempty subset $S \subseteq [N]$ and every bit pattern $y \in \{0,1\}^S$,
$$\Pr_{F \sim D}\big[F|_S = y\big] \le 2^{-(1-\delta)|S|}, \qquad \text{i.e., } H_\infty(F|_S) \ge (1-\delta)|S|.$$
We also consider the strictly weaker **Shannon-entropy $(1-\delta)$-density** condition
$$H(F|_S) \ge (1-\delta)|S| \qquad \forall S \subseteq [N],$$
where $H(\cdot)$ denotes Shannon entropy in bits.

**Conjecture (PC-11609 / Dense Indistinguishability Conjecture).** *Do there exist absolute constants $C > 0$, $a \ge 0$, and $b > 0$ such that for every $N \ge 1$, every $0 < \delta < 1$, every $(1-\delta)$-dense distribution $D$ on $\{0,1\}^N$, and every (possibly adaptive) $T$-query quantum algorithm $\mathcal{A}$,*
$$\Big|\Pr_{F \sim D}[\mathcal{A}^F = 1] - \Pr_{F \sim U}[\mathcal{A}^F = 1]\Big| \le C \cdot T^a \cdot \delta^b \;?$$

### State of the Literature Through December 2026

1. **Classical queries:** Coretti, Dodis, Guo, and Steinberger (2018) showed that every classical (possibly adaptive) $T$-query algorithm has distinguishing advantage at most $1 - 2^{-\delta T} \le (\ln 2)\,\delta T$ (i.e., $a = 1, b = 1$).
2. **STOC 2025 (`arXiv:2411.14416`):** Liu, Mutreja, and Yuen formulated the permutation and Boolean dense indistinguishability conjectures and proved a Fourier-analytic bound (`Lemma 1.4` / `lem:weaker`, via Dinur–Friedgut–Kindler–O'Donnell junta approximation and hypercontractivity) for general adaptive $T$-query algorithms:
   $$\Big|\mathbb{E}_D[f] - \mathbb{E}_U[f]\Big| \le \frac{\sqrt{\delta}\,2^{O(T)}}{\varepsilon} + O\!\Big((\delta N)^{T/2}\,\varepsilon\Big) \qquad (\forall \varepsilon > 0).$$
   Optimizing $\varepsilon$ yields $O\big(2^{O(T)}\,\delta^{(T+2)/4}\,N^{T/4}\big)$, which is already nontrivial whenever $\delta \ll 2^{-O(1)} N^{-T/(T+2)}$ and even reaches the super-constant global KL regime $\delta N \to \infty$ at sub-logarithmic query depth (for example, as exhibited in `arXiv:2411.14416` Section 1, setting $T = \frac{1}{4}\sqrt{\log N}$, $\delta = 2^{\sqrt{\log N}}/N$, and $\varepsilon = N^{-1/3}$ gives $o(1)$ bias with $\delta N = 2^{\sqrt{\log N}} \to \infty$). However, its dependence on $T$ is exponential ($2^{O(T)}$) and its polynomial-in-$N$ exponent degrades as $N^{-T/(T+2)} \to N^{-1}$ for growing $T$.
3. **August/October 2026 (`arXiv:2608.20297`):** Liu and Mutreja proved a coordinate-wise *Good Coupling Theorem* ($\Pr[M^*(O)_i \neq O_i] \le \sqrt{\frac{\ln 2}{2}\delta} + o(1)$ via a 12-page matrix-tree determinant induction) and deduced PC-11609 for: (i) $1$-layer $T$-parallel quantum algorithms with bound $T^{1/2}(\frac{\ln 2}{2}\delta)^{1/4} + o(1)$ (and note that combining the $1$-query case of `arXiv:2608.20297` with the equivalence between bounded degree-$2$ polynomials and $1$-query quantum algorithms via Grothendieck's inequality in Aaronson–Ambainis–Iraids–Kokainis–Smotrovs, `arXiv:1511.08682`, Theorem 4 and Lemmas 8–9, already implies the $O(\delta^{1/4})$ order for bounded degree-$2$ polynomials under min-entropy density); (ii) $r$ adaptive classical queries followed by $T$ parallel quantum queries; and (iii) $r$ adaptive quantum queries followed by $T$ parallel quantum queries with an **exponential-in-$r$** bound $(C\log(e/\delta))^r T^{1/2}\delta^{1/4}$. They also proved the Aaronson–Ambainis simulation conjecture (but *not* dense indistinguishability) for $d = O(1)$ adaptive parallel-query layers.
4. **November–December 2026 breakthroughs on Aaronson–Ambainis (`arXiv:2611.09773`, `arXiv:2611.11626`, `arXiv:2611.12795`, `arXiv:2612.06198`, `arXiv:2612.10644`, `arXiv:2612.11454`):** Turturean proved the Aaronson–Ambainis conjecture ($\max_i \operatorname{Inf}_i(f) \ge c_0 \operatorname{Var}(f)^{5/2}/d^6$), and December 2026 preprints established the *Strong Aaronson–Ambainis Simulation Theorem* (`arXiv:2612.06198`, `arXiv:2612.11454`, and concurrently Bansal–Lovett–Sinha, `arXiv:2612.10644`, Corollaries 1.3–1.4, achieving deterministic decision-tree depth $O(T^6 \varepsilon^{-3}\log^2(2/\eta))$ under $U$ and $O(T^6 \varepsilon^{-3}(k + \log(2/\eta))^2)$ under any distribution with $H_\infty \ge N - k$).

Crucially, **full adaptive PC-11609 remains open** even after the resolution of the Aaronson–Ambainis conjecture: dense indistinguishability implies simulation and Boolean presampling, whereas simulation under $U$ (or under bounded total KL divergence $B$) does not directly control $(1-\delta)$-dense distributions whose global KL divergence $D_{\mathrm{KL}}(D\|U) = \Theta(\delta N)$ grows linearly with $N$.

---

## 2. Summary of Main Unconditional Results

We establish **six unconditional theorems** advancing PC-11609 on both upper bounds and lower bounds, together with an analysis of the structural barriers blocking a full adaptive resolution:

1. **Theorem 1 (Sharp Exact Good Coupling under Shannon-Entropy Density):** Every Shannon-entropy $(1-\delta)$-dense distribution $D$ on $\{0,1\}^N$ admits an exact coupling $(X,Y)$ with $X \sim D$, $Y \sim U$ satisfying
   $$\max_{i \in [N]} \Pr[X_i \neq Y_i] \le \eta(\delta) := \frac{1}{2} - h_2^{-1}(1 - \delta) \le \sqrt{\frac{\ln 2}{2}\,\delta},$$
   with **no $+o(1)$ error term**, where $h_2(p) = -p\log_2 p - (1-p)\log_2(1-p)$. The proof takes five lines via von Neumann's minimax theorem, concave Jensen's inequality, and Abel summation by parts, replacing the 12-page matrix-tree proof of `arXiv:2608.20297`.
2. **Theorem 2 (Exact LP Duality Characterization and Sharp Degree-1 Bound):** For every $f : \{0,1\}^N \to [0,1]$ and $\delta \in (0,1)$, the maximum distinguishing advantage over all $(1-\delta)$-dense distributions equals the minimum of a one-sided nonnegative conical subcube upper approximation functional. For all bounded degree-$1$ polynomials $f : \{\pm 1\}^N \to [-1,1]$, the exact sharp bound is $2^\delta - 1 \le \delta$, which corresponds to the exact sharp classical $1$-query acceptance gap $(2^\delta - 1)/2$ for $[0,1]$-valued algorithms.
3. **Theorem 3 (Direct Shannon-Entropy Bound for All Bounded Degree-2 Polynomials):** Every multilinear degree-$2$ polynomial $f : \{\pm 1\}^N \to [-1,1]$ and every Shannon-entropy $(1-\delta)$-dense distribution $D$ satisfy
   $$\big|\mathbb{E}_D[f] - \mathbb{E}_U[f]\big| \le 2\eta(\delta) + 16 K_G^{\mathbb{R}}\sqrt{\eta(\delta)} < 23.1\,\delta^{1/4},$$
   proved self-containedly via multilinear polarization, Grothendieck–Pietsch factorization, and Theorem 1. While the $O(\delta^{1/4})$ order under min-entropy density already follows by combining `arXiv:1511.08682` (Theorem 4 and Lemmas 8–9) with the $1$-query case of `arXiv:2608.20297`, Theorem 3 extends it directly to Shannon-entropy density with an explicit constant $< 23.1$ and no $+o(1)$ term.
4. **Theorem 4 (Linear-in-$T$ Indistinguishability for Unbounded-Depth Incoherent Block-Adaptive Quantum Algorithms, Including $T$-Fold Forrelation):** For every $T$-round adaptive quantum algorithm querying $T$ disjoint oracle blocks $O^{(1)},\dots,O^{(T)}$ via controlled phase queries $D_{O^{(t)}} = \Pi_0^{(t)} + \sum_{j \in [N_t]} O_j^{(t)}\Pi_j^{(t)}$ (where $\Pi_0^{(t)} := I - \sum_{j=1}^{N_t} \Pi_j^{(t)}$, specializing to complete phase queries when $\Pi_0^{(t)} = 0$) and $\mu$-incoherent transition unitaries ($\max_{j \in [N_t],\, i \in \{0\} \cup [N_{t-1}]}\|\Pi_j^{(t)} U_{t-1} \Pi_i^{(t-1)}\|_{\mathrm{op}} \le \mu/\sqrt{N_t}$, including $T$-fold Forrelation with $\Pi_0^{(t)} = 0$ and $\mu = 1$ for arbitrary adaptive depth $T$) and every Shannon-entropy $(1-\delta)$-dense distribution $D$,
   $$\Big|\Pr_{O \sim D}[\mathcal{A}^O = 1] - \Pr_{O \sim U}[\mathcal{A}^O = 1]\Big| \le 2\sqrt{\eta(\delta)} + 2\mu(T-1)\sqrt{e\,\eta(\delta)\big(2\lceil\ln(1/\eta(\delta))\rceil + 1\big)} = O\Big(\mu T\,\delta^{1/4}\sqrt{\log(e/\delta)}\Big).$$
   This gives a polynomial-in-$T$ (linear-in-$T$) dense-indistinguishability theorem for unbounded adaptive quantum query depth $T$ in this incoherent block-adaptive class.
5. **Theorem 5 and Corollary 5.1 (Polynomial-in-$T$ Bounds for All Adaptive $T$-Query Quantum Algorithms via Strong AA Simulation + Dense Cutoff):** Combining Turturean's AA theorem (`arXiv:2611.09773`), the bounded-KL leaf coupling analysis (`arXiv:2612.11454`), and a $(1-\delta)$-dense decision-tree cutoff that eliminates an entire factor of $B = D_{\mathrm{KL}}(D\|U)$, we prove that for **every** adaptive $T$-query quantum algorithm $\mathcal{A}$ and **every** $(1-\delta)$-dense distribution $D$ on $\{0,1\}^N$,
   $$\Big|\Pr_{O \sim D}[\mathcal{A}^O = 1] - \Pr_{O \sim U}[\mathcal{A}^O = 1]\Big| \le C\cdot T^{3/2}\,\delta^{7/24}\,N^{5/24}$$
   (and $\tilde{O}(T^{18/11}\delta^{7/22} N^{5/22})$ with a block-exponential cutoff), eliminating the $2^{O(T)}$ factor of `arXiv:2411.14416` (`Lemma 1.4`) and giving a nontrivial bound whenever $\delta \ll T^{-36/7} N^{-5/7}$. Moreover, combining the same $(1-\delta)$-dense leaf estimate with the concurrent high-entropy simulation theorem of Bansal–Lovett–Sinha (`arXiv:2612.10644`, Corollaries 1.3–1.4) yields the sharper bound (Corollary 5.1)
   $$\Big|\Pr_{O \sim D}[\mathcal{A}^O = 1] - \Pr_{O \sim U}[\mathcal{A}^O = 1]\Big| \le O\!\left(T^{3/2}\,\delta^{1/4}\,\big(\delta N + \log(e/\delta)\big)^{1/2}\right),$$
   which extends the polynomial-in-$T$ frontier from $\delta \ll N^{-5/7}$ to $\delta \ll T^{-2} N^{-2/3}$ (super-constant global KL divergence $D_{\mathrm{KL}}(D\|U) \ll N^{1/3}/T^2$).
6. **Theorem 6 (Strict Quantum–Classical Exponent Separation and Unconditional Necessary Conditions on $(a,b)$):** Using a truncated Gibbs distribution supported on an incoherent orthogonal matrix $Q \in O(m)$ (proved to exist for every $m \ge 6$ via an elementary 3-line spherical cap bound), we construct for every sufficiently small $\delta > 0$ a min-entropy $(1-\delta)$-dense distribution $D$ on $\{0,1\}^{2m}$ with $m = \Theta(\delta^{-2}\ln(1/\delta))$ such that:
   - a **$1$-query** quantum algorithm distinguishes $D$ from $U$ with advantage $\Omega(\delta^{3/4}\ln^{-1/4}(1/\delta))$ — strictly separating quantum $1$-query advantage from the sharp classical $1$-query acceptance gap $(2^\delta - 1)/2 = \frac{\ln 2}{2}\delta + O(\delta^2)$;
   - a **$T$-query** Grover-amplified quantum algorithm with $T = \Theta(\delta^{-3/4}\ln^{1/4}(1/\delta))$ distinguishes $D$ from $U$ with constant advantage $\ge 0.44 > 1/3$.
   Consequently, any valid exponents $(a,b)$ in PC-11609 **must** satisfy the necessary conditions
   $$b \le \frac{3}{4} \qquad \text{and} \qquad b \le \frac{3}{4}\,a$$
   (whether these exponents are sharp remains open, as matching upper bounds are not yet known). For the Shannon-entropy relaxation of $(1-\delta)$-density, the Hadamard truncated-Gibbs distribution yields $1$-query advantage $\Omega(\delta^{1/2})$ and constant advantage $\ge 0.43 > 1/3$ in $T = O(\delta^{-1/2})$ queries, forcing the necessary conditions $b \le \frac{1}{2}$ and $b \le \frac{1}{2}\,a$.

---

## 3. Theorem 1: Sharp Exact Good Coupling under Shannon-Entropy Density

Let $h_2 : [0,1] \to [0,1]$ be the binary entropy function $h_2(p) := -p\log_2 p - (1-p)\log_2(1-p)$ (with $0\log_2 0 = 0$). Since $h_2$ is strictly increasing and concave on $[0, 1/2]$ with $h_2(0) = 0$ and $h_2(1/2) = 1$, its inverse $h_2^{-1} : [0,1] \to [0,1/2]$ is well defined. Set
$$\eta(\delta) := \frac{1}{2} - h_2^{-1}(1 - \delta) \in [0, 1/2] \qquad (\delta \in [0,1]).$$
Since $h_2(1/2 - e) = 1 - \frac{1}{2\ln 2}\sum_{k=1}^\infty \frac{(2e)^{2k}}{k(2k-1)} \le 1 - \frac{2}{\ln 2} e^2$ for all $e \in [0,1/2]$, we have the strict improvement
$$\eta(\delta) \le \sqrt{\frac{\ln 2}{2}\,\delta}, \qquad \text{with } \eta(1) = \frac{1}{2} < \sqrt{\frac{\ln 2}{2}} \approx 0.5887.$$

**Theorem 1 (Sharp Exact Good Coupling).** *Let $D$ be any distribution on $\{0,1\}^N$ satisfying $H(X_S) \ge (1-\delta)|S|$ for every subset $S \subseteq [N]$ (in particular, any min-entropy $(1-\delta)$-dense distribution). Then there exists a coupling $\pi \in \Pi(D, U)$ of $X \sim D$ and $Y \sim U$—specifically a convex combination of sequential couplings $\{M_\sigma : \sigma \in S_N\}$—such that for every coordinate $i \in [N]$,*
$$\Pr_{(X,Y) \sim \pi}[X_i \neq Y_i] \le \eta(\delta) = \frac{1}{2} - h_2^{-1}(1 - \delta) \le \sqrt{\frac{\ln 2}{2}\,\delta}.$$

*Proof.* For any permutation $\sigma \in S_N$, let $M_\sigma$ be the sequential maximal bit-by-bit coupling that reveals coordinates in order $\sigma(1), \sigma(2), \dots, \sigma(N)$: at step $k \in \{1,\dots,N\}$, conditioned on the prefix $X_{\sigma(1..k-1)} = x$, let $q_{x,b} := \Pr[X_{\sigma(k)} = b \mid X_{\sigma(1..k-1)} = x]$ and $e_{x} := |q_{x,0} - 1/2| = |q_{x,1} - 1/2|$. If $q_{x, X_{\sigma(k)}} > 1/2$, set $Y_{\sigma(k)} = 1 - X_{\sigma(k)}$ with probability $(q_{x, X_{\sigma(k)}} - 1/2)/q_{x, X_{\sigma(k)}}$ and $Y_{\sigma(k)} = X_{\sigma(k)}$ otherwise; if $q_{x, X_{\sigma(k)}} \le 1/2$, set $Y_{\sigma(k)} = X_{\sigma(k)}$.

As verified in `arXiv:2608.20297`, at each step $k$, $Y_{\sigma(k)}$ is uniform in $\{0,1\}$ and independent of $X_{\sigma(1..k-1)}$ (hence of $Y_{\sigma(1..k-1)}$), so $Y \sim U$. Moreover, the flip probability of coordinate $\sigma(k)$ under $M_\sigma$ is
$$r_\sigma(\sigma(k)) := \Pr_{M_\sigma}[X_{\sigma(k)} \neq Y_{\sigma(k)}] = \mathbb{E}_{x \sim X_{\sigma(1..k-1)}}[e_x].$$
Now fix any prefix length $j \in \{1, \dots, N\}$. By the chain rule of Shannon entropy and the assumption $H(X_{\sigma(1..j)}) \ge (1-\delta)j$,
$$(1-\delta)j \le H(X_{\sigma(1..j)}) = \sum_{k=1}^j H\big(X_{\sigma(k)} \mid X_{\sigma(1..k-1)}\big) = \sum_{k=1}^j \mathbb{E}_{x \sim X_{\sigma(1..k-1)}}\!\Big[h_2\big(\tfrac{1}{2} - e_x\big)\Big].$$
Since $e \mapsto h_2(\frac{1}{2} - e)$ is concave on $[0, 1/2]$, Jensen's inequality applied jointly over $k \in \{1,\dots,j\}$ and $x \sim X_{\sigma(1..k-1)}$ yields
$$1 - \delta \le \frac{1}{j}\sum_{k=1}^j \mathbb{E}\big[h_2(\tfrac{1}{2} - e_x)\big] \le h_2\!\left(\frac{1}{2} - \frac{1}{j}\sum_{k=1}^j r_\sigma(\sigma(k))\right).$$
Since $h_2(\frac{1}{2} - \cdot)$ is strictly decreasing on $[0, 1/2]$, inverting gives
$$\sum_{k=1}^j r_\sigma(\sigma(k)) \le j\,\eta(\delta) \qquad \forall j \in \{1, \dots, N\}. \tag{1}$$

Now let $\mathcal{C} := \operatorname{conv}\{M_\sigma : \sigma \in S_N\} \subseteq \Pi(D, U)$, which is a compact convex polytope, and let $\Delta_N := \{w \in \mathbb{R}_{\ge 0}^N : \sum_{i=1}^N w_i = 1\}$. By von Neumann's minimax theorem,
$$\min_{\pi \in \mathcal{C}} \max_{i \in [N]} \Pr_\pi[X_i \neq Y_i] = \min_{\pi \in \mathcal{C}} \max_{w \in \Delta_N} \sum_{i=1}^N w_i \Pr_\pi[X_i \neq Y_i] = \max_{w \in \Delta_N} \min_{\pi \in \mathcal{C}} \sum_{i=1}^N w_i \Pr_\pi[X_i \neq Y_i].$$
Fix any $w \in \Delta_N$ and choose a permutation $\sigma \in S_N$ sorting $w$ in nonincreasing order: $w_{\sigma(1)} \ge w_{\sigma(2)} \ge \dots \ge w_{\sigma(N)} \ge 0$, with the convention $w_{\sigma(N+1)} := 0$. Applying Abel summation by parts together with (1) and $w_{\sigma(j)} - w_{\sigma(j+1)} \ge 0$,
$$\sum_{i=1}^N w_i r_\sigma(i) = \sum_{k=1}^N w_{\sigma(k)} r_\sigma(\sigma(k)) = \sum_{j=1}^N \big(w_{\sigma(j)} - w_{\sigma(j+1)}\big) \sum_{k=1}^j r_\sigma(\sigma(k)) \le \eta(\delta) \sum_{j=1}^N j\big(w_{\sigma(j)} - w_{\sigma(j+1)}\big) = \eta(\delta) \sum_{k=1}^N w_{\sigma(k)} = \eta(\delta).$$
Hence $\min_{\pi \in \mathcal{C}} \sum_{i=1}^N w_i \Pr_\pi[X_i \neq Y_i] \le \eta(\delta)$ for every $w \in \Delta_N$, and the minimax identity yields a coupling $\pi^* \in \mathcal{C}$ with $\max_{i \in [N]} \Pr_{\pi^*}[X_i \neq Y_i] \le \eta(\delta)$. $\square$

**Corollary 1.1 (Exact 1-Layer Parallel Bound without $o(1)$ under Shannon-Entropy Density).** *For every $1$-layer $T$-parallel-query quantum algorithm $\mathcal{A}$ and every Shannon-entropy $(1-\delta)$-dense distribution $D$,*
$$\Big|\Pr_{O \sim D}[\mathcal{A}^O = 1] - \Pr_{O \sim U}[\mathcal{A}^O = 1]\Big| \le 2\sqrt{T\,\eta(\delta)} \le 2\,T^{1/2}\left(\frac{\ln 2}{2}\,\delta\right)^{1/4}.$$

*Proof.* Write the state immediately before the parallel query layer as $|\psi_0\rangle = \sum_{\vec{i} \in ([N]\cup\{\perp\})^T} |\vec{i}\rangle|\phi_{\vec{i}}\rangle$, where $\perp$ denotes an inactive (identity) branch and $\sum_{\vec{i}} \|\phi_{\vec{i}}\|_2^2 = 1$. Let $O_O^{\otimes T}$ act by $\prod_{r : i_r \in [N]} O_{i_r}$ on $|\vec{i}\rangle$. For any $(O, \widetilde{O}) \in \{\pm 1\}^N \times \{\pm 1\}^N$, the phase difference on branch $\vec{i}$ lies in $\{-2, 0, 2\}$ and is nonzero only if $O_{i_r} \neq \widetilde{O}_{i_r}$ for at least one active $r \in [T]$, so
$$\big\|(O_O^{\otimes T} - O_{\widetilde{O}}^{\otimes T})|\psi_0\rangle\big\|_2^2 \le 4\sum_{\vec{i}} \|\phi_{\vec{i}}\|_2^2\,\mathbf{1}\big[\exists r \in [T] : i_r \in [N],\; O_{i_r} \neq \widetilde{O}_{i_r}\big] \le 4\sum_{r=1}^T \sum_{i=1}^N p_r(i)\,\mathbf{1}[O_i \neq \widetilde{O}_i],$$
where $p_r(i) := \sum_{\vec{i} : i_r = i} \|\phi_{\vec{i}}\|_2^2$ satisfies $\sum_{i=1}^N p_r(i) \le 1$. By unitary invariance and the pure-state trace-distance inequality $|\Pr[\mathcal{A}^O=1] - \Pr[\mathcal{A}^{\widetilde{O}}=1]| \le \sqrt{1 - |\langle\Psi(O)|\Psi(\widetilde{O})\rangle|^2} \le \||\Psi(O)\rangle - |\Psi(\widetilde{O})\rangle\|_2 = \|(O_O^{\otimes T} - O_{\widetilde{O}}^{\otimes T})|\psi_0\rangle\|_2$, averaging over $(O,\widetilde{O}) \sim \pi^*$ from Theorem 1 and applying Jensen's inequality gives
$$\Big|\Pr_{O \sim D}[\mathcal{A}^O = 1] - \Pr_{O \sim U}[\mathcal{A}^O = 1]\Big| \le 2\sqrt{\sum_{r=1}^T \sum_{i=1}^N p_r(i)\Pr_{\pi^*}[O_i \neq \widetilde{O}_i]} \le 2\sqrt{T\,\eta(\delta)} \le 2\,T^{1/2}\left(\frac{\ln 2}{2}\,\delta\right)^{1/4}.$$
*(Note that the factor of $2$ is genuinely necessary: for $N = 8$, $T = 1$, i.i.d. signs $O_i \in \{\pm 1\}$ with $\Pr[O_i = +1] = 31/32$—which is min-entropy $(1-\delta)$-dense at $\delta = \log_2(31/16)$ with $\sqrt{\eta(\delta)} \approx 0.7035$—projecting $O_O|+\rangle$ back onto the uniform state $|+\rangle$ yields an exact acceptance gap $\frac{1831}{2048} - \frac{1}{8} = \frac{1575}{2048} \approx 0.7690 > \sqrt{\eta(\delta)}$, whereas $2\sqrt{\eta(\delta)} \approx 1.4071$ holds.)* $\square$

---

## 4. Theorem 2: Exact LP Duality Characterization and Sharp Degree-1 Bound

Let $\mathcal{P}_{N,\delta}$ denote the polytope of all min-entropy $(1-\delta)$-dense probability distributions on $\{0,1\}^N$.

**Theorem 2 (Exact LP Duality Characterization of PC-11609).** *For every function $f : \{0,1\}^N \to \mathbb{R}$ and every $\delta \in (0,1)$,*
$$\max_{D \in \mathcal{P}_{N,\delta}} \Big(\mathbb{E}_D[f] - \mathbb{E}_U[f]\Big) = \min_{\substack{\alpha \in \mathbb{R}, \; \lambda_{S,y} \ge 0 \\ g(x) := \alpha + \sum_{S \neq \emptyset, y} \lambda_{S,y} \mathbf{1}[x|_S = y] \ge f(x) \; \forall x}} \left( \mathbb{E}_U[g - f] + \sum_{S \neq \emptyset, \, y \in \{0,1\}^S} \lambda_{S,y}\, 2^{-|S|} \big(2^{\delta|S|} - 1\big) \right). \tag{2}$$

*Proof.* The left-hand side is the optimal value of the finite-dimensional linear program
$$\max_{p \in \mathbb{R}_{\ge 0}^{2^N}} \sum_{x \in \{0,1\}^N} p(x)\big(f(x) - \mathbb{E}_U[f]\big) \quad \text{s.t.} \quad \sum_x p(x) = 1, \quad \sum_{x : x|_S = y} p(x) \le 2^{-(1-\delta)|S|} \;\; (\forall S \neq \emptyset,\, y \in \{0,1\}^S).$$
The feasible region $\mathcal{P}_{N,\delta}$ is nonempty (it contains $U$) and bounded, so strong LP duality holds. Introducing dual variables $\alpha \in \mathbb{R}$ for $\sum_x p(x) = 1$ and $\lambda_{S,y} \ge 0$ for each subset constraint $(S,y)$, the dual linear program is
$$\min_{\alpha \in \mathbb{R}, \, \lambda_{S,y} \ge 0} \left(\alpha - \mathbb{E}_U[f] + \sum_{S \neq \emptyset, y} \lambda_{S,y}\,2^{-(1-\delta)|S|}\right) \quad \text{s.t.} \quad \alpha + \sum_{S \neq \emptyset, y} \lambda_{S,y}\,\mathbf{1}[x|_S = y] \ge f(x) \quad \forall x \in \{0,1\}^N.$$
Writing $g(x) := \alpha + \sum_{S \neq \emptyset, y} \lambda_{S,y}\mathbf{1}[x|_S = y]$, we have $\mathbb{E}_U[g] = \alpha + \sum_{S \neq \emptyset, y} \lambda_{S,y} 2^{-|S|}$, so
$$\alpha - \mathbb{E}_U[f] + \sum_{S \neq \emptyset, y} \lambda_{S,y}\,2^{-(1-\delta)|S|} = \mathbb{E}_U[g - f] + \sum_{S \neq \emptyset, y} \lambda_{S,y}\,2^{-|S|}\big(2^{\delta|S|} - 1\big),$$
which proves (2). $\square$

**Corollary 2.1 (Exact Optimal Bound for Degree-1 Bounded Polynomials).** *For every degree-$1$ polynomial $f(x) = c_0 + \sum_{i=1}^N c_i x_i$ satisfying $|f(x)| \le 1$ for all $x \in \{\pm 1\}^N$ and every $D \in \mathcal{P}_{N,\delta}$,*
$$\big|\mathbb{E}_D[f] - \mathbb{E}_U[f]\big| \le 2^\delta - 1 \le \delta,$$
*and $2^\delta - 1$ is tight for every $N \ge 1$ and $\delta \in (0,1)$. Equivalently, for any $[0,1]$-valued degree-$1$ polynomial (including every classical $1$-query acceptance probability $f : \{0,1\}^N \to [0,1]$), scaling $\tilde{f} = 2f - 1 \in [-1,1]$ yields the exact sharp bound $|\mathbb{E}_D[f] - \mathbb{E}_U[f]| \le \frac{2^\delta - 1}{2}$, attained by $f(x) = x_1 \in \{0,1\}$ and $D = \mathrm{Bern}(2^{-(1-\delta)}) \otimes U_{N-1}$.*

*Proof.* Since $|f(x)| \le 1$, the odd part $L(x) = \frac{f(x) - f(-x)}{2} = \sum_{i=1}^N c_i x_i$ satisfies $|L(x)| \le 1$ for all $x \in \{\pm 1\}^N$, whence $\sum_{i=1}^N |c_i| = L(\operatorname{sgn}(c)) \le 1$. Writing $c_i x_i = -|c_i| + 2|c_i|\,\mathbf{1}[x_i = \operatorname{sgn}(c_i)]$ gives an exact representation $g = L$ in Theorem 2 with $|S|=1$ and $\sum_{S,y} \lambda_{S,y} 2^{-|S|} = \sum_{i=1}^N 2|c_i| \cdot \frac{1}{2} = \sum_i |c_i| \le 1$, yielding $\mathbb{E}_D[L] \le 2^\delta - 1$. Applying the same to $-f$ yields $|\mathbb{E}_D[f] - \mathbb{E}_U[f]| \le 2^\delta - 1$. Tightness is attained by $f(x) = x_1$ and $D = \mathrm{Bern}(2^{-(1-\delta)}) \otimes U_{N-1}$, for which $\mathbb{E}_D[x_1] = 2 \cdot 2^{-(1-\delta)} - 1 = 2^\delta - 1$. $\square$

---

## 5. Theorem 3: Direct Shannon-Entropy Bound for All Bounded Degree-2 Polynomials

Aaronson, Ambainis, Iraids, Kokainis, and Smotrovs (`arXiv:1511.08682`, Theorem 4 and Lemmas 8–9) proved via Grothendieck's inequality and variable splitting that every bounded degree-$2$ polynomial $f : \{\pm 1\}^N \to [-1,1]$ can be realized (up to rescaling by the Grothendieck constant $K_G^{\mathbb{R}}$) as the acceptance bias of a $1$-query quantum algorithm; combining that equivalence with the $1$-query case of `arXiv:2608.20297` already implies the $O(\delta^{1/4})$ order under min-entropy $(1-\delta)$-density. Here we give a direct, self-contained proof via multilinear polarization, Grothendieck–Pietsch factorization, and Theorem 1 that extends this bound to **Shannon-entropy** $(1-\delta)$-density with an explicit constant $< 23.1$ and no $+o(1)$ error term.

**Theorem 3 (All Bounded Degree-2 Polynomials).** *Let $f : \{\pm 1\}^N \to [-1,1]$ be any multilinear polynomial of degree at most $2$, and let $D$ be any Shannon-entropy $(1-\delta)$-dense distribution on $\{\pm 1\}^N$. Then*
$$\big|\mathbb{E}_D[f] - \mathbb{E}_U[f]\big| \le 2\eta(\delta) + 16 K_G^{\mathbb{R}}\,\sqrt{\eta(\delta)} < 23.1\,\delta^{1/4},$$
*where $K_G^{\mathbb{R}} \le \frac{\pi}{2\ln(1+\sqrt{2})} < 1.7822$ is the real Grothendieck constant.*

*Proof.* Write $f(x) = c_0 + L(x) + Q(x)$, where $L(x) = \sum_{i=1}^N c_i x_i$ and $Q(x) = \sum_{1 \le i < j \le N} a_{ij} x_i x_j = x^T A x$ with $A$ symmetric and zero-diagonal ($A_{ij} = A_{ji} = \frac{1}{2}a_{ij}$ for $i \neq j$, $A_{ii} = 0$).

1. **Linear part.** $L(x) = \frac{f(x) - f(-x)}{2} \in [-1,1]$ for all $x \in \{\pm 1\}^N$, so $\sum_{i=1}^N |c_i| \le 1$. By Theorem 1, let $(X, Y) \sim \pi^*$ couple $X \sim D$ and $Y \sim U$ with $\Pr[X_i \neq Y_i] \le \eta(\delta)$ for all $i \in [N]$. Since $|X_i - Y_i| = 2\,\mathbf{1}[X_i \neq Y_i]$,
   $$\big|\mathbb{E}_D[L] - \mathbb{E}_U[L]\big| = \big|\mathbb{E}[L(X) - L(Y)]\big| \le \sum_{i=1}^N |c_i|\cdot 2\Pr[X_i \neq Y_i] \le 2\eta(\delta).$$

2. **Quadratic part and polarization.** Since $Q(x) = \frac{f(x) + f(-x)}{2} - c_0$, with $|c_0| = |\mathbb{E}_U[f]| \le 1$ and $|\frac{f(x)+f(-x)}{2}| \le 1$, we have $|Q(x)| \le 2$ for all $x \in \{\pm 1\}^N$. Because $A$ has zero diagonal, $Q(w) = w^T A w$ is affine-linear in each coordinate $w_i$ separately, so its extrema over the hypercube $[-1,1]^N$ are attained at vertices $\{\pm 1\}^N$; hence $|Q(w)| \le 2$ for all $w \in [-1,1]^N$. For any $u, v \in [-1,1]^N$, both $\frac{u+v}{2}$ and $\frac{u-v}{2}$ lie in $[-1,1]^N$, so the polarization identity yields
   $$|B(u,v)| := |u^T A v| = \left|Q\!\left(\frac{u+v}{2}\right) - Q\!\left(\frac{u-v}{2}\right)\right| \le 2 + 2 = 4.$$

3. **Self-contained Grothendieck–Pietsch domination.** By Grothendieck's inequality, for all vectors $v_1,\dots,v_N, w_1,\dots,w_N$ in any real Hilbert space with $\|v_i\|_2 \le 1$ and $\|w_j\|_2 \le 1$,
   $$\left|\sum_{i,j=1}^N A_{ij}\langle v_i, w_j\rangle\right| \le 4 K_G^{\mathbb{R}}.$$
   Consider the convex set
   $$K := \operatorname{conv}\!\left\{\Big((u_1^2,\dots,u_N^2),\,(v_1^2,\dots,v_N^2)\Big) \in \mathbb{R}^{2N} : u, v \in \mathbb{R}^N,\; u^T A v \ge 4 K_G^{\mathbb{R}}\right\}.$$
   We claim that $K$ is disjoint from the open cone $W := \{(\xi,\zeta) \in \mathbb{R}^{2N} : \xi_i < 1,\; \zeta_j < 1 \;\forall i,j\}$. Indeed, suppose $\sum_{k=1}^r \lambda_k (u^{(k)}_i)^2 < 1$ and $\sum_{k=1}^r \lambda_k (v^{(k)}_j)^2 < 1$ for a convex combination ($\lambda_k \ge 0$, $\sum_k \lambda_k = 1$) of pairs with $(u^{(k)})^T A v^{(k)} \ge 4 K_G^{\mathbb{R}}$. Defining $\tilde{v}_i := (\sqrt{\lambda_1} u^{(1)}_i, \dots, \sqrt{\lambda_r} u^{(r)}_i) \in \mathbb{R}^r$ and $\tilde{w}_j := (\sqrt{\lambda_1} v^{(1)}_j, \dots, \sqrt{\lambda_r} v^{(r)}_j) \in \mathbb{R}^r$ gives $\|\tilde{v}_i\|_2 < 1$ and $\|\tilde{w}_j\|_2 < 1$ for all $i, j$, whence Grothendieck's inequality implies
   $$4 K_G^{\mathbb{R}} \le \sum_{k=1}^r \lambda_k (u^{(k)})^T A v^{(k)} = \sum_{i,j=1}^N A_{ij}\langle \tilde{v}_i, \tilde{w}_j\rangle < 4 K_G^{\mathbb{R}},$$
   a contradiction (the strict inequality follows by scaling $\tilde{v}_i$ slightly up to unit norm). By the hyperplane separation theorem, there exist nonnegative weights $p, q \in \mathbb{R}_{\ge 0}^N$ with $\sum_i p_i + \sum_j q_j = 2$ such that $\sum_i p_i u_i^2 + \sum_j q_j v_j^2 \ge 2$ whenever $u^T A v \ge 4 K_G^{\mathbb{R}}$. Replacing $(u, v)$ by $(t u, t^{-1} v)$ and minimizing over $t > 0$ yields $2\sqrt{(\sum_i p_i u_i^2)(\sum_j q_j v_j^2)} \ge 2$. Since $(\sum_i p_i)(\sum_j q_j) \le 1$ by AM–GM, normalizing $\tilde{p}_i = p_i / \sum p$ and $\tilde{q}_j = q_j / \sum q$ (with $\tilde{p}, \tilde{q} \in \Delta_N$; if either sum is $0$, $A = 0$ and the claim is trivial) gives, for all $u, v \in \mathbb{R}^N$,
   $$|u^T A v| \le 4 K_G^{\mathbb{R}} \left(\sum_{i=1}^N \tilde{p}_i u_i^2\right)^{1/2} \left(\sum_{j=1}^N \tilde{q}_j v_j^2\right)^{1/2}. \tag{3}$$

4. **Averaging over the Good Coupling.** Using $Q(X) - Q(Y) = B(X - Y, X) + B(Y, X - Y)$, $(X_i - Y_i)^2 = 4\,\mathbf{1}[X_i \neq Y_i]$, $X_j^2 = Y_j^2 = 1$, (3), and Jensen's inequality,
   $$\mathbb{E}\big[|B(X - Y, X)|\big] \le 4 K_G^{\mathbb{R}}\,\mathbb{E}\!\left[2\sqrt{\sum_{i=1}^N \tilde{p}_i\,\mathbf{1}[X_i \neq Y_i]}\right] \le 8 K_G^{\mathbb{R}}\sqrt{\sum_{i=1}^N \tilde{p}_i \Pr[X_i \neq Y_i]} \le 8 K_G^{\mathbb{R}}\sqrt{\eta(\delta)},$$
   and identically $\mathbb{E}[|B(Y, X - Y)|] \le 8 K_G^{\mathbb{R}}\sqrt{\eta(\delta)}$. Combining the linear and quadratic bounds gives $|\mathbb{E}_D[f] - \mathbb{E}_U[f]| \le 2\eta(\delta) + 16 K_G^{\mathbb{R}}\sqrt{\eta(\delta)}$. Using Krivine's bound $K_G^{\mathbb{R}} \le \frac{\pi}{2\ln(1+\sqrt{2})} < 1.7822$ and $\eta(\delta) \le \sqrt{\frac{\ln 2}{2}\delta} < 0.5888\,\delta^{1/2}$ for $\delta \in (0,1)$ yields $2(0.5888)\delta^{1/2} + 16(1.7822)(0.5888)^{1/2}\delta^{1/4} < 23.1\,\delta^{1/4}$. $\square$

---

## 6. Theorem 4: Unbounded-Depth Incoherent Block-Adaptive Quantum Algorithms (Including $T$-Fold Forrelation)

Prior to this work, `arXiv:2608.20297` proved dense indistinguishability for adaptive quantum algorithms only with an exponential loss $(C\log(e/\delta))^r$ in the adaptive query depth $r$, because it used degree-$r$ vector-valued hypercontractivity. Here we show that for disjoint-block adaptive quantum algorithms with incoherent transition unitaries—most notably **$T$-fold Forrelation** for arbitrary adaptive depth $T$—conditional independence of the freshly queried uniform block completely prevents moment growth with depth $t$, yielding a **linear-in-$T$** bound.

Let the oracle $O = (O^{(1)}, \dots, O^{(T)}) \in \{\pm 1\}^{N_1} \times \dots \times \{\pm 1\}^{N_T}$ ($N = \sum_{t=1}^T N_t$) be partitioned into $T$ disjoint blocks. Consider any $T$-query adaptive quantum algorithm $\mathcal{A}$ whose $t$-th (possibly controlled) unitary phase query on block $O^{(t)}$ is
$$D_{O^{(t)}} = \Pi_0^{(t)} + \sum_{j \in [N_t]} O^{(t)}_j \Pi_j^{(t)}, \qquad \Pi_0^{(t)} := I - \sum_{j=1}^{N_t} \Pi_j^{(t)},$$
where $\{\Pi_0^{(t)}, \Pi_1^{(t)}, \dots, \Pi_{N_t}^{(t)}\}$ is a complete family of mutually orthogonal projectors on $\mathcal{H}$ ($\Pi_0^{(t)}$ is the inactive/idle subspace where query $t$ acts as the identity, and $\Pi_0^{(t)} = 0$ for standard complete phase queries), with oracle-independent unitaries $U_1, \dots, U_T$ between queries:
$$|\Psi_T(O)\rangle = U_T D_{O^{(T)}} U_{T-1} D_{O^{(T-1)}} \cdots U_1 D_{O^{(1)}} |\psi_0\rangle.$$
We say $\mathcal{A}$ is **$\mu$-incoherent** if, for every $t \in \{2, \dots, T\}$,
$$\max_{j \in [N_t], \; i \in \{0\} \cup [N_{t-1}]} \big\|\Pi_j^{(t)} U_{t-1} \Pi_i^{(t-1)}\big\|_{\mathrm{op}} \le \frac{\mu}{\sqrt{N_t}}. \tag{4}$$
Notice that including $i = 0$ in (4) controls transitions from the inactive subspace $\Pi_0^{(t-1)}$ into the active query subspaces $\Pi_j^{(t)}$; for complete phase queries ($\Pi_0^{(t-1)} = 0$), the $i = 0$ bound is vacuous ($0 \le \mu/\sqrt{N_t}$). (In standard $T$-fold Forrelation on $T$ functions $f_1,\dots,f_T : \{0,1\}^n \to \{\pm 1\}$, we have $N_t = 2^n$, $\Pi_0^{(t)} = 0$, and $U_t = H^{\otimes n}$, so $|(H^{\otimes n})_{ji}| = 2^{-n/2} = N_t^{-1/2}$, giving $\mu = 1$.) Without the $i = 0$ condition, an alternating idle/active circuit ($\Pi_0^{(2k-1)} \xrightarrow{U_{2k-1}} \Pi_1^{(2k)} \xrightarrow{U_{2k}} \Pi_0^{(2k+1)}$) would have $\Pi_j^{(t)} U_{t-1} \Pi_i^{(t-1)} = 0$ for all active pairs $(j,i) \in [N_t] \times [N_{t-1}]$ while freely reading coordinates on even steps and achieving a large distinguishing gap.

**Lemma 4.1 (Hilbert-Space Degree-1 Khintchine Inequality).** *Let $v_1, \dots, v_m$ be vectors in a complex Hilbert space $\mathcal{H}$, and let $\varepsilon_1, \dots, \varepsilon_m \in \{\pm 1\}$ be i.i.d. uniform signs. Then for every integer $s \ge 1$,*
$$\left(\mathbb{E}_\varepsilon\!\left[\left\|\sum_{i=1}^m \varepsilon_i v_i\right\|_2^{2s}\right]\right)^{1/s} \le (2s - 1)\sum_{i=1}^m \|v_i\|_2^2.$$

*Proof.* Expand each $v_i$ in an orthonormal basis $\{e_k\}$ of $\mathcal{H}$ as $\langle e_k, v_i\rangle = a_{ik} + \mathrm{i}\,b_{ik}$ ($a_{ik}, b_{ik} \in \mathbb{R}$), so $\|\sum_i \varepsilon_i v_i\|_2^2 = \sum_k \big[(\sum_i \varepsilon_i a_{ik})^2 + (\sum_i \varepsilon_i b_{ik})^2\big]$. Applying Minkowski's inequality in $L_s$ over the nonnegative summands and the scalar Bonami–Beckner / Khintchine inequality $\big(\mathbb{E}[(\sum_i \varepsilon_i c_i)^{2s}]\big)^{1/s} \le (2s - 1)\sum_i c_i^2$ (valid for all $s \ge 1$, e.g. O'Donnell, *Analysis of Boolean Functions*, Theorem 9.21) to each real and imaginary component gives
$$\left(\mathbb{E}\!\left[\left\|\sum_{i=1}^m \varepsilon_i v_i\right\|_2^{2s}\right]\right)^{1/s} \le \sum_k (2s - 1)\sum_{i=1}^m \big(a_{ik}^2 + b_{ik}^2\big) = (2s - 1)\sum_{i=1}^m \|v_i\|_2^2. \quad \square$$

**Theorem 4 (Linear-in-$T$ Indistinguishability for Unbounded-Depth Incoherent Block-Adaptive Algorithms).** *Let $\mathcal{A}$ be any $\mu$-incoherent $T$-query disjoint-block adaptive quantum algorithm ($T \ge 1$), and let $D$ be any Shannon-entropy $(1-\delta)$-dense distribution on $\{\pm 1\}^N$ ($0 < \delta < 1$). Then*
$$\Big|\Pr_{O \sim D}[\mathcal{A}^O = 1] - \Pr_{O \sim U}[\mathcal{A}^O = 1]\Big| \le 2\sqrt{\eta(\delta)} + 2\mu(T-1)\sqrt{e\,\eta(\delta)\big(2\lceil\ln(1/\eta(\delta))\rceil + 1\big)} = O\!\left(\mu\,T\,\delta^{1/4}\sqrt{\log(e/\delta)}\right).$$

*Proof.* By Theorem 1, let $(O, \widetilde{O}) \sim \pi^*$ be a coupling of $O \sim D$ and $\widetilde{O} \sim U$ with $\Pr[O^{(t)}_j \neq \widetilde{O}^{(t)}_j] \le \eta := \eta(\delta)$ for every block $t \in [T]$ and every coordinate $j \in [N_t]$. For $r \in \{0, 1, \dots, T\}$, define the hybrid oracle $H^{(r)} := (\widetilde{O}^{(1)}, \dots, \widetilde{O}^{(r)}, O^{(r+1)}, \dots, O^{(T)})$, so $H^{(0)} = O \sim D$ and $H^{(T)} = \widetilde{O} \sim U$. Let $|\Psi(H^{(r)})\rangle$ be the final state on $H^{(r)}$. By the triangle inequality and the trace-distance bound $|\Pr[\mathcal{A}^{H^{(r-1)}}=1] - \Pr[\mathcal{A}^{H^{(r)}}=1]| \le \||\Psi(H^{(r-1)})\rangle - |\Psi(H^{(r)})\rangle\|_2$,
$$\Big|\Pr_{O \sim D}[\mathcal{A}^O = 1] - \Pr_{\widetilde{O} \sim U}[\mathcal{A}^{\widetilde{O}} = 1]\Big| \le \sum_{t=1}^T \mathbb{E}_{(O,\widetilde{O})}\!\Big[\big\||\Psi(H^{(t-1)})\rangle - |\Psi(H^{(t)})\rangle\big\|_2\Big].$$
Since $H^{(t-1)}$ and $H^{(t)}$ agree on blocks $1,\dots,t-1$ (where both equal $\widetilde{O}$) and on blocks $t+1,\dots,T$, unitary invariance of $\|\cdot\|_2$ gives
$$\big\||\Psi(H^{(t-1)})\rangle - |\Psi(H^{(t)})\rangle\big\|_2 = \big\|\big(D_{O^{(t)}} - D_{\widetilde{O}^{(t)}}\big)|\phi_t\rangle\big\|_2 = 2\sqrt{\sum_{j=1}^{N_t} p_{t,j}\,\mathbf{1}\big[O^{(t)}_j \neq \widetilde{O}^{(t)}_j\big]},$$
where $|\phi_t\rangle$ is the state right before query $t$ (depending **only** on $\widetilde{O}^{(1)}, \dots, \widetilde{O}^{(t-1)}$) and $p_{t,j} := \|\Pi_j^{(t)}|\phi_t\rangle\|_2^2$ satisfies $\sum_{j=1}^{N_t} p_{t,j} \le 1$.

- **Step $t = 1$:** $|\phi_1\rangle = |\psi_0\rangle$ is deterministic, so Jensen's inequality yields
  $$\mathbb{E}\!\Big[2\sqrt{\sum_{j=1}^{N_1} p_{1,j}\mathbf{1}[O^{(1)}_j \neq \widetilde{O}^{(1)}_j]}\Big] \le 2\sqrt{\sum_{j=1}^{N_1} p_{1,j}\eta} \le 2\sqrt{\eta}.$$

- **Steps $t \ge 2$:** Condition on $\widetilde{O}^{(1)}, \dots, \widetilde{O}^{(t-2)}$, which fixes the unit vector $|w\rangle := |\phi_{t-1}\rangle$ before query $t-1$. Define $|w_i\rangle := \Pi_i^{(t-1)}|w\rangle$ for $i \in \{0\} \cup [N_{t-1}]$, so $\sum_{i=0}^{N_{t-1}} \|w_i\|_2^2 = \||w\rangle\|_2^2 = 1$ by completeness of $\{\Pi_0^{(t-1)}, \Pi_1^{(t-1)}, \dots, \Pi_{N_{t-1}}^{(t-1)}\}$. After the unitary controlled query $D_{\widetilde{O}^{(t-1)}} = \Pi_0^{(t-1)} + \sum_{i=1}^{N_{t-1}} \widetilde{O}_i^{(t-1)}\Pi_i^{(t-1)}$ on the **fresh independent uniform block** $\widetilde{O}^{(t-1)}$ and unitary $U_{t-1}$,
  $$\Pi_j^{(t)}|\phi_t\rangle = v_{j,0} + \sum_{i=1}^{N_{t-1}} \widetilde{O}^{(t-1)}_i\,v_{j,i}, \qquad v_{j,i} := \Pi_j^{(t)} U_{t-1}\Pi_i^{(t-1)}|w_i\rangle \quad \big(i \in \{0\} \cup [N_{t-1}]\big).$$
  Let $\varepsilon_0 \in \{\pm 1\}$ be a fresh uniform Rademacher sign independent of $\widetilde{O}^{(t-1)}$, and set $\varepsilon_i := \varepsilon_0 \widetilde{O}^{(t-1)}_i$ for $i \in [N_{t-1}]$. Then $(\varepsilon_0, \varepsilon_1, \dots, \varepsilon_{N_{t-1}})$ is uniformly distributed on $\{\pm 1\}^{N_{t-1}+1}$, and for every realization $|\varepsilon_0| = 1$ gives
  $$p_{t,j} = \big\|\Pi_j^{(t)}|\phi_t\rangle\big\|_2^2 = \left\|\varepsilon_0\!\left(v_{j,0} + \sum_{i=1}^{N_{t-1}} \widetilde{O}^{(t-1)}_i v_{j,i}\right)\right\|_2^2 = \left\|\sum_{i=0}^{N_{t-1}} \varepsilon_i\,v_{j,i}\right\|_2^2.$$
  By the $\mu$-incoherence condition (4) for all $i \in \{0\} \cup [N_{t-1}]$, $\|v_{j,i}\|_2 \le \frac{\mu}{\sqrt{N_t}}\|w_i\|_2$, so $\sum_{i=0}^{N_{t-1}} \|v_{j,i}\|_2^2 \le \frac{\mu^2}{N_t}\sum_{i=0}^{N_{t-1}}\|w_i\|_2^2 = \frac{\mu^2}{N_t}$. Applying Lemma 4.1 (with $N_{t-1}+1$ vectors $\{v_{j,i}\}_{i=0}^{N_{t-1}}$) conditionally on $\widetilde{O}^{(1..t-2)}$ and then taking total expectation gives, for every integer $s \ge 1$ and every $j \in [N_t]$,
  $$\big(\mathbb{E}[p_{t,j}^s]\big)^{1/s} \le (2s - 1)\,\frac{\mu^2}{N_t}. \tag{5}$$
  Crucially, (5) has **no dependence on $t$**. Now apply Hölder's inequality with exponents $(s, s')$ ($1/s + 1/s' = 1$):
  $$\mathbb{E}\big[p_{t,j}\,\mathbf{1}[O^{(t)}_j \neq \widetilde{O}^{(t)}_j]\big] \le \big(\mathbb{E}[p_{t,j}^s]\big)^{1/s}\,\Pr[O^{(t)}_j \neq \widetilde{O}^{(t)}_j]^{1 - 1/s} \le (2s - 1)\,\frac{\mu^2}{N_t}\,\eta^{1 - 1/s}.$$
  Summing over $j \in [N_t]$ cancels $N_t$ identically:
  $$\mathbb{E}\!\left[\sum_{j=1}^{N_t} p_{t,j}\,\mathbf{1}[O^{(t)}_j \neq \widetilde{O}^{(t)}_j]\right] \le (2s - 1)\mu^2\,\eta^{1 - 1/s}.$$
  Choosing $s := \max\!\big(1, \lceil\ln(1/\eta)\rceil\big)$ gives $\eta^{-1/s} \le e$ and $2s - 1 \le 2\lceil\ln(1/\eta)\rceil + 1$. By Jensen's inequality, each step $t \in \{2,\dots,T\}$ contributes at most $2\mu\sqrt{e\,\eta\,(2\lceil\ln(1/\eta)\rceil + 1)}$. Summing over $t = 1, \dots, T$ yields the stated bound. $\square$

---

## 7. Theorem 5 & Corollary 5.1: Polynomial-in-$T$ Bounds for All Adaptive $T$-Query Quantum Algorithms via Strong AA Simulation

In `arXiv:2411.14416` (`Lemma 1.4` / `lem:weaker`), Liu, Mutreja, and Yuen proved that every adaptive $T$-query algorithm satisfies $|\mathbb{E}_D[f] - \mathbb{E}_U[f]| \le \sqrt{\delta}\,2^{O(T)}/\varepsilon + O((\delta N)^{T/2}\varepsilon)$ (giving $O(2^{O(T)}\delta^{(T+2)/4}N^{T/4})$, which already reaches the super-constant KL regime $\delta N = 2^{\sqrt{\log N}} \to \infty$ at $T = \frac{1}{4}\sqrt{\log N}$ and $\varepsilon = N^{-1/3}$, but incurs a $2^{O(T)}$ factor and degrades toward $\delta \ll N^{-1}$ as $T$ grows). Combining the November 2026 proof of the Aaronson–Ambainis conjecture (`arXiv:2611.09773`) with the bounded-KL leaf analysis of `arXiv:2612.11454` (`Section 3`) and a $(1-\delta)$-dense decision-tree cutoff yields a **strictly polynomial-in-$T$** bound in the polynomial-in-$N$ super-constant KL regime. Pairing the same dense-leaf estimate with the concurrent high-entropy simulation theorem of Bansal–Lovett–Sinha (`arXiv:2612.10644`, Corollaries 1.3–1.4) extends this frontier further to $\delta \ll T^{-2} N^{-2/3}$ (Corollary 5.1 below).

**Theorem 5 (General Adaptive $T$-Query Algorithms via Strong AA + Dense Cutoff).** *There exists an absolute constant $C > 0$ such that for every $N \ge 1$, every $\delta \in (0,1)$, every $(1-\delta)$-dense distribution $D$ on $\{0,1\}^N$, and every (possibly adaptive) $T$-query quantum algorithm $\mathcal{A}$ ($T \ge 1$),*
$$\Big|\Pr_{O \sim D}[\mathcal{A}^O = 1] - \Pr_{O \sim U}[\mathcal{A}^O = 1]\Big| \le C \cdot T^{3/2}\,\delta^{7/24}\,N^{5/24}, \tag{6}$$
*and with a block-exponential cutoff,*
$$\Big|\Pr_{O \sim D}[\mathcal{A}^O = 1] - \Pr_{O \sim U}[\mathcal{A}^O = 1]\Big| \le C \cdot T^{18/11}\,\delta^{7/22}\,N^{5/22}\,\log^{1/11}\!\left(e + \frac{1}{T^{18}\delta^{7/2}N^{5/2}}\right). \tag{7}$$
*In particular, PC-11609 holds unconditionally for all adaptive $T$-query quantum algorithms whenever $\delta \ll T^{-36/7} N^{-5/7}$ (corresponding to global relative entropy $D_{\mathrm{KL}}(D\|U) \ll N^{2/7}/T^{36/7} \to \infty$).*

*Proof.* Let $f(O) := \Pr[\mathcal{A}^O = 1] \in [0,1]$, let $p_{j,i}(O)$ be the query weight of the $j$-th query of $\mathcal{A}$ on coordinate $i \in [N]$, and for any partial database $S$ let $a_i(S) := \mathbb{E}_{O \sim U_S}[\sum_{j=1}^T p_{j,i}(O)]$ be the conditional expected total query weight on $i \notin \operatorname{Dom}(S)$. Let $B := D_{\mathrm{KL}}(D \| U) = N\ln 2 - H_{\text{nats}}(D) \le (\ln 2)\,\delta N$ (in nats).

Fix accuracy parameter $z \in (0, 1/2)$ and threshold $\xi \in (0, 1]$ to be optimized below. Consider the deterministic greedy classical decision tree $\mathcal{T}_\infty$ of Blanc–Docter–Strassle–Tan (`arXiv:2612.06198`, `arXiv:2612.11454`): starting from $S = \emptyset$, while there exists $i \notin \operatorname{Dom}(S)$ with $a_i(S) > \xi$, query the smallest such $i$ and add $(i, O_i)$ to $S$; upon halting at leaf $S$, output $g_\infty(O) := \mathbb{E}_{O' \sim U_S}[f(O')]$. Let $\mathcal{T}_K$ be the truncated tree of depth at most $K$ that halts and outputs $0$ if $\mathcal{T}_\infty$ has not stopped after $K$ queries, with output $g_K(O) \in [0,1]$.

1. **Error of $\mathcal{T}_\infty$ under $D$ (via Turturean's AA theorem and leaf coupling).** At every leaf $S$ of $\mathcal{T}_\infty$, all unqueried coordinates satisfy $a_i(S) \le \xi$. By Turturean's Aaronson–Ambainis theorem (`arXiv:2611.09773`: $\max_i \operatorname{Inf}_i(h) \ge c_0 \operatorname{Var}(h)^{5/2}/d^6$ for $h : \{0,1\}^I \to [0,1]$ of degree $\le d$) applied via random signs (`arXiv:2612.11454`, Eq. (1)), for every query $j \in [T]$,
   $$\mathbb{E}_{O \sim U_S}\!\left[\sum_{i \notin \operatorname{Dom}(S)} p_{j,i}(O)^2\right] \le \kappa := \xi + 4\left(\frac{256\,T^7\xi}{c_0}\right)^{2/5}. \tag{8}$$
   Let $D_S$ be $D$ conditioned on reaching leaf $S$, with $b_S := D_{\mathrm{KL}}(D_S \| U_S)$. Coupling $\widetilde{O} \sim U_S$ and $O^* \sim D_S$ coordinate by coordinate as in `arXiv:2612.11454` (`Section 3`) gives $d_i(\widetilde{O}) := \Pr[O^*_i \neq \widetilde{O}_i \mid \widetilde{O}]$ satisfying $\sum_{i \notin \operatorname{Dom}(S)} \mathbb{E}[d_i^2] \le b_S$. By Cauchy–Schwarz and (8), $\mathbb{E}[\sum_{i \notin \operatorname{Dom}(S)} p_{j,i}(\widetilde{O}) d_i(\widetilde{O})] \le \sqrt{\kappa\,b_S}$. By the BBBV hybrid bound and Jensen's inequality,
   $$\big|\mathbb{E}_{D_S}[f] - \mathbb{E}_{U_S}[f]\big| \le 4 T (\kappa\,b_S)^{1/4}.$$
   Since $\mathcal{T}_\infty$ is a deterministic decision tree, the chain rule for KL divergence yields $\mathbb{E}_{S \sim D}[b_S] \le D_{\mathrm{KL}}(D \| U) = B$. Averaging over leaves $S \sim D$ and applying Jensen's inequality gives
   $$\big|\mathbb{E}_D[f] - \mathbb{E}_D[g_\infty]\big| \le 4 T (\kappa B)^{1/4}, \qquad \text{while } \mathbb{E}_U[g_\infty] = \mathbb{E}_U[f]. \tag{9}$$
   Set $h_0 := \frac{z^4}{256\,T^4 B}$ (if $h_0 \ge 1$, then $z \ge 4 T B^{1/4} \ge \sqrt{2B} \ge d_{\mathrm{TV}}(D, U)$ already by Pinsker's inequality, so the desired bound holds trivially; hence assume $h_0 < 1$). Choose
   $$\xi := \min\!\left\{\frac{h_0}{2},\; \frac{c_0}{256\,T^7}\left(\frac{h_0}{8}\right)^{5/2}\right\} = \Theta\!\left(T^{-17}\,B^{-5/2}\,z^{10}\right). \tag{10}$$
   Then $\kappa \le h_0$, so (9) gives $|\mathbb{E}_D[f] - \mathbb{E}_D[g_\infty]| \le z$.

2. **Sharp $(1-\delta)$-dense depth cutoff (shaving off a factor of $B$).** Let $Q_\infty(O)$ be the number of queries made by $\mathcal{T}_\infty$. Using the potential $\Phi(S) = \sum_{i \notin \operatorname{Dom}(S)} a_i(S) \in [0, T]$ (whose conditional mean drops by $a_i(S) > \xi$ at every query under $U$), we have $\mathbb{E}_U[Q_\infty] \le T/\xi$, and applying Markov's inequality to consecutive blocks of $\ell := \lceil 2T/\xi \rceil$ queries yields $\Pr_U[Q_\infty \ge r\ell] \le 2^{-r}$ for every integer $r \ge 1$ (`arXiv:2612.11454`, `Section 3`).

   In `arXiv:2612.11454`, bounding $\Pr_D[Q_\infty \ge K]$ from $\Pr_U[Q_\infty \ge K] \le 2^{-r}$ using only $D_{\mathrm{KL}}(D\|U) \le B$ required $r = \Theta(B/z)$, inflating $K$ by an extra factor of $B$. Here, because $D$ is $(1-\delta)$-dense and the event $\{Q_\infty(O) \ge K\}$ is decided by a classical decision tree of depth $K$, the Coretti–Dodis–Guo–Steinberger bound applies directly:
   $$\Big|\Pr_D[Q_\infty \ge K] - \Pr_U[Q_\infty \ge K]\Big| \le 1 - 2^{-\delta K} \le (\ln 2)\,\delta K.$$
   Likewise, since $g_K$ is a depth-$K$ classical decision tree with values in $[0,1]$, $|\mathbb{E}_D[g_K] - \mathbb{E}_U[g_K]| \le (\ln 2)\,\delta K$. By the triangle inequality (using $|g_K - g_\infty| \le \mathbf{1}[Q_\infty \ge K]$),
   $$\begin{aligned}
   \big|\mathbb{E}_D[f] - \mathbb{E}_U[f]\big| &\le \big|\mathbb{E}_D[f] - \mathbb{E}_D[g_\infty]\big| + \Pr_D[Q_\infty \ge K] + \big|\mathbb{E}_D[g_K] - \mathbb{E}_U[g_K]\big| + \Pr_U[Q_\infty \ge K] \\
   &\le z + 2\Pr_U[Q_\infty \ge K] + 2(\ln 2)\,\delta K. \tag{11}
   \end{aligned}$$

3. **Parameter optimization.**
   - *Markov cutoff (log-free bound (6)):* Set $K := \lceil T/(\xi z)\rceil = O(T^{18} B^{5/2} z^{-11})$, so $\Pr_U[Q_\infty \ge K] \le z$. Plugging $B \le (\ln 2)\delta N$ into (11) yields $|\mathbb{E}_D[f] - \mathbb{E}_U[f]| \le 3z + C_2 T^{18} \delta^{7/2} N^{5/2} z^{-11}$. Choosing $z = (T^{18} \delta^{7/2} N^{5/2})^{1/12}$ (if $z \ge 1/2$, the bound (6) is $\ge 1$ and holds trivially) gives (6): $C\,T^{3/2}\delta^{7/24} N^{5/24}$.
   - *Block-exponential cutoff (bound (7)):* Set $r := \lceil \log_2(1/z)\rceil$ and $K := r\lceil 2T/\xi\rceil = O(T^{18} B^{5/2} z^{-10}\log(2/z))$, so $\Pr_U[Q_\infty \ge K] \le z$. Balancing $z$ against $\delta K$ yields $z = \Theta\big((T^{18}\delta^{7/2} N^{5/2}\log(e + 1/(T^{18}\delta^{7/2}N^{5/2})))^{1/11}\big)$, proving (7). $\square$

**Corollary 5.1 (Sharper Frontier via Concurrent Strong Simulation of `arXiv:2612.10644`).** *Combining the dense-leaf estimate above with the concurrent average-case Talagrand / Strong Simulation theorem of Bansal, Lovett, and Sinha (`arXiv:2612.10644`, Corollaries 1.3–1.4), there exists an absolute constant $C' > 0$ such that for every $N \ge 1$, every $\delta \in (0,1)$, every min-entropy $(1-\delta)$-dense distribution $D$ on $\{0,1\}^N$, and every (possibly adaptive) $T$-query quantum algorithm $\mathcal{A}$ ($T \ge 1$),*
$$\Big|\Pr_{O \sim D}[\mathcal{A}^O = 1] - \Pr_{O \sim U}[\mathcal{A}^O = 1]\Big| \le C'\,T^{3/2}\,\delta^{1/4}\,\Big(\delta N + \log(e/\delta)\Big)^{1/2}. \tag{11b}$$
*In particular, PC-11609 holds unconditionally for all adaptive $T$-query quantum algorithms whenever $\delta \ll T^{-2} N^{-2/3}$ (global KL divergence $D_{\mathrm{KL}}(D\|U) = O(\delta N) \ll N^{1/3}/T^2$), strictly extending Theorem 5's $\delta \ll T^{-36/7} N^{-5/7}$ frontier.*

*Proof.* Since $D$ is min-entropy $(1-\delta)$-dense, $H_\infty(D) \ge N - \delta N$ (taking $k = \delta N$ in `arXiv:2612.10644`, Corollary 1.4(a)). Fix $\varepsilon \in [\delta, 1]$ (if the right-hand side of (11b) exceeds $1$, the bound is trivial; otherwise the optimal $\varepsilon$ below satisfies $\varepsilon \ge \delta$). Applying `arXiv:2612.10644`, Corollary 1.3 with failure probability $\eta_{\mathrm{fail}} := \varepsilon \cdot 2^{-\delta N}$ (equivalently Corollary 1.4(a) with $k = \delta N$ and failure probability $\varepsilon$) produces a deterministic classical decision tree $g_K : \{0,1\}^N \to [0,1]$ of depth
$$K = O\!\left(T^6\,\varepsilon^{-3}\,\big(\delta N + \log(2/\varepsilon)\big)^2\right)$$
such that $\Pr_U[|f(O) - g_K(O)| > \varepsilon] \le \varepsilon \cdot 2^{-\delta N}$, and hence by $(1-\delta)$-density of $D$ (since $D(x) \le 2^{\delta N} U(x)$ everywhere), $\Pr_D[|f(O) - g_K(O)| > \varepsilon] \le \varepsilon$. Because $g_K$ is a depth-$K$ classical decision tree with values in $[0,1]$, the Coretti–Dodis–Guo–Steinberger bound gives $|\mathbb{E}_D[g_K] - \mathbb{E}_U[g_K]| \le (\ln 2)\,\delta K$. By the triangle inequality (using $|f - g_K| \le 1$ on the failure events and $\log(2/\varepsilon) \le \log(2/\delta) = O(\log(e/\delta))$),
$$\big|\mathbb{E}_D[f] - \mathbb{E}_U[f]\big| \le \mathbb{E}_D[|f - g_K|] + \big|\mathbb{E}_D[g_K] - \mathbb{E}_U[g_K]\big| + \mathbb{E}_U[|f - g_K|] \le 4\varepsilon + C_0\,\delta\,T^6\,\varepsilon^{-3}\,\big(\delta N + \log(e/\delta)\big)^2.$$
Balancing the two terms by setting $\varepsilon := T^{3/2}\,\delta^{1/4}\,(\delta N + \log(e/\delta))^{1/2} \ge \delta$ yields (11b). $\square$

---

## 8. Theorem 6: Strict Quantum–Classical Exponent Separation and Lower Bounds on $(a,b)$

Classically, every $1$-query algorithm has acceptance probability $f : \{0,1\}^N \to [0,1]$ of degree $1$, so by Corollary 2.1 its sharp maximum distinguishing advantage over $(1-\delta)$-dense distributions is $\frac{2^\delta - 1}{2} = \frac{\ln 2}{2}\delta + O(\delta^2)$ (exponent $b = 1$), and every $T$-query classical algorithm has advantage at most $1 - 2^{-\delta T} \le (\ln 2)\delta T$ (exponents $a = 1, b = 1$). We prove that **quantum algorithms strictly beat the classical exponent $b = 1$ already at $T = 1$ query**, and via exact Grover rotation establish unconditional necessary conditions on $(a, b)$ in PC-11609.

### 8.1 Elementary Spherical Cap Bound and Incoherent Orthogonal Matrices

**Lemma 6.1 (Spherical Cap Tail Bound).** *For every integer $m \ge 3$, every fixed unit vector $u \in S^{m-1}$, and a Haar-random unit vector $z \sim \mathrm{Unif}(S^{m-1})$,*
$$\Pr_{z \sim \mathrm{Unif}(S^{m-1})}\big[|\langle u, z\rangle| \ge t\big] \le (1 - t^2)^{(m-3)/2} \le \exp\!\left(-\frac{(m-3)t^2}{2}\right) \qquad \forall t \in [0,1].$$

*Proof.* By rotational invariance, $\langle u, z\rangle \stackrel{d}{=} z_1$, whose density on $[-1,1]$ is proportional to $(1 - s^2)^{(m-3)/2}$. For all $t \in [0,1]$ and $u \in [0, 1-t]$, we have the algebraic identity
$$(1 - t^2)(1 - u^2) - \big(1 - (t + u)^2\big) = 2tu + t^2 u^2 \ge 0,$$
whence $1 - (t + u)^2 \le (1 - t^2)(1 - u^2)$. Integrating over $u \in [0, 1-t]$ and dividing by $\int_0^1 (1 - u^2)^{(m-3)/2}\,du$ gives
$$\Pr[|z_1| \ge t] = \frac{\int_t^1 (1 - s^2)^{(m-3)/2}\,ds}{\int_0^1 (1 - u^2)^{(m-3)/2}\,du} = \frac{\int_0^{1-t} (1 - (t+u)^2)^{(m-3)/2}\,du}{\int_0^1 (1 - u^2)^{(m-3)/2}\,du} \le (1 - t^2)^{(m-3)/2} \le e^{-(m-3)t^2/2}. \quad \square$$

**Lemma 6.2 (Existence of Submatrix-Incoherent Orthogonal Matrices).** *For every integer $m \ge 6$, there exists an orthogonal matrix $Q \in O(m)$ such that for all nonempty subsets $S_1, S_2 \subseteq [m]$ with $|S_1| = k_1$, $|S_2| = k_2$, $k = k_1 + k_2$, and all sign vectors $a_1 \in \{\pm 1\}^{S_1}$, $a_2 \in \{\pm 1\}^{S_2}$,*
$$\big|a_1^T Q_{S_1, S_2} a_2\big| \le 2\,\frac{k^{3/2}\sqrt{\ln(4em/k)}}{\sqrt{m}}. \tag{12}$$

*Proof.* Draw $Q \sim \mathrm{Haar}(O(m))$. For fixed $(S_1, S_2, a_1, a_2)$, pad $a_1, a_2$ with zeros to $\tilde{a}_1, \tilde{a}_2 \in \{-1,0,1\}^m$ and let $u = \tilde{a}_1/\sqrt{k_1}$, $v = \tilde{a}_2/\sqrt{k_2} \in S^{m-1}$. Then $Q v \sim \mathrm{Unif}(S^{m-1})$, and $a_1^T Q_{S_1, S_2} a_2 = \sqrt{k_1 k_2}\,\langle u, Qv\rangle$. Since $m \ge 6$ implies $(m-3)/2 \ge m/4$, Lemma 6.1 gives $\Pr[|\langle u, Qv\rangle| \ge t] \le \exp(-mt^2/4)$.

For fixed $(k_1, k_2) \in [m]^2$, the number of tuples $(S_1, S_2, a_1, a_2)$ is
$$\binom{m}{k_1}\binom{m}{k_2} 2^{k_1 + k_2} \le \left(\frac{2em}{k_1}\right)^{k_1}\left(\frac{2em}{k_2}\right)^{k_2} \le \left(\frac{4em}{k}\right)^k$$
(using $\binom{m}{r} \le (em/r)^r$ and concavity of $r \mapsto r\ln(2em/r)$). Set $t_{k} := \sqrt{\frac{4k\ln(4em/k) + 12\ln(2m)}{m}}$. For every $k \in [1, 2m]$ and $m \ge 6$, $k\ln(4em/k)$ is increasing in $k$ (its derivative is $\ln(4m/k) > 0$) and satisfies $k\ln(4em/k) \ge \ln(4em) > \ln(2m)$, so $4k\ln(4em/k) + 12\ln(2m) \le 16k\ln(4em/k)$, giving $t_k \le 4\sqrt{k\ln(4em/k)/m}$. By the union bound over all $m^2$ pairs $(k_1, k_2)$ and all tuples $(S_1, S_2, a_1, a_2)$, the failure probability is at most
$$\sum_{k_1=1}^m \sum_{k_2=1}^m \left(\frac{4em}{k}\right)^k \exp\!\left(-\frac{m t_k^2}{4}\right) = \sum_{k_1, k_2 = 1}^m (2m)^{-3} = \frac{1}{8m} < 1.$$
Hence there exists $Q \in O(m)$ satisfying $|a_1^T Q_{S_1, S_2} a_2| \le \sqrt{k_1 k_2}\,t_k \le \frac{k}{2}\cdot 4\sqrt{k\ln(4em/k)/m} = 2k^{3/2}\sqrt{\ln(4em/k)/m}$ simultaneously for all $(S_1, S_2, a_1, a_2)$. $\square$

### 8.2 Exact 1-Query Orthogonal Forrelation Circuit and Grover Amplification

For any $Q \in O(m)$ and oracle $O = (x, y) \in \{\pm 1\}^{2m}$ ($N = 2m$), define the $1$-query quantum unitary $V_O$ on $\mathbb{C}^2 \otimes \mathbb{C}^m$ as follows:
1. Prepare $|\psi_0\rangle = \frac{1}{\sqrt{2m}}\sum_{i=1}^m (|0\rangle + |1\rangle)|i\rangle$ ($0$ queries).
2. Apply **one** phase query $O_F$ mapping $|0\rangle|i\rangle \mapsto x_i|0\rangle|i\rangle$ and $|1\rangle|j\rangle \mapsto y_j|1\rangle|j\rangle$.
3. Apply controlled-$Q^T$ on the $|0\rangle$ branch: $|0\rangle|i\rangle \mapsto |0\rangle(Q^T|i\rangle)$ ($0$ queries).
4. Apply the Hadamard gate $H$ to the first qubit ($0$ queries), obtaining $\frac{1}{2\sqrt{m}}\sum_{j=1}^m \big[((Q^T x)_j + y_j)|0\rangle + ((Q^T x)_j - y_j)|1\rangle\big]|j\rangle$.

Measuring the first qubit and accepting on outcome $0$ has **exact** acceptance probability
$$p_1(O) := \frac{\|Q^T x + y\|_2^2}{4m} = \frac{\|x\|_2^2 + \|y\|_2^2 + 2\langle Q^T x, y\rangle}{4m} = \frac{1}{2} + \frac{1}{2m}\,x^T Q y \in [0, 1]. \tag{13}$$
Furthermore, let $G_O := -V_O (I - 2|0\rangle\langle 0|) V_O^\dagger (I - 2\Pi_{\mathrm{acc}})$ be the standard Grover iterate for $V_O$ ($\Pi_{\mathrm{acc}} = |0\rangle\langle 0| \otimes I_m$). Each application of $G_O$ uses $2$ queries ($V_O$ and $V_O^\dagger$), so preparing $G_O^k V_O|0\rangle$ and measuring $\Pi_{\mathrm{acc}}$ makes **$T = 2k + 1$ adaptive queries** and accepts with exact probability
$$p_T(O) = \sin^2\!\big((2k+1)\theta(O)\big), \qquad \theta(O) := \arcsin\!\sqrt{p_1(O)} \in [0, \pi/2]. \tag{14}$$

### 8.3 Truncated Gibbs Distribution and Proof of Theorem 6

For any $Q \in O(m)$, $\gamma > 0$, and $\eta > 0$, write $S(x,y) := x^T Q y$ and $\gamma' := \gamma + \eta$. Define:
- The **Gibbs distribution** $D_\gamma(x,y) := \frac{2^{-2m}}{Z_{\mathrm{G}}(\gamma)} e^{\gamma S(x,y)}$, where $Z_{\mathrm{G}}(\beta) := \mathbb{E}_{(x,y)\sim U}[e^{\beta S(x,y)}]$.
- The **truncated Gibbs distribution**
  $$D_{\gamma,\eta}(x,y) := \frac{2^{-2m}}{Z}\,\min\!\Big(1,\; e^{\gamma(S(x,y) - \gamma' m)}\Big), \qquad Z := \mathbb{E}_{(x,y)\sim U}\!\Big[\min\!\big(1, e^{\gamma(S(x,y) - \gamma' m)}\big)\Big]. \tag{15}$$

**Lemma 6.3 (Exact Bounds for $D_\gamma$ and $D_{\gamma,\eta}$).** *For every $m \ge 1$, every $Q \in O(m)$, and every $\beta, \gamma, \eta > 0$:*
1. *(Partition function bounds)* $\exp\!\left(\frac{\beta^2 m}{2} - \frac{\beta^4 m}{4}\right) \le Z_{\mathrm{G}}(\beta) \le \exp\!\left(\frac{\beta^2 m}{2}\right)$.
2. *(Gibbs concentration)* $\Pr_{D_\gamma}[S > (\gamma + \eta)m] \le \epsilon_{\mathrm{tr}}$ and $\Pr_{D_\gamma}[S < (\gamma - \eta)m] \le \epsilon_{\mathrm{tr}}$, where $\epsilon_{\mathrm{tr}} := \exp\!\left(-\frac{\eta^2 m}{2} + \frac{\gamma^4 m}{4}\right)$.
3. *(Truncation closeness and $Z$ lower bound)* $Z \ge (1 - \epsilon_{\mathrm{tr}})\,e^{-\gamma\gamma' m} Z_{\mathrm{G}}(\gamma)$ and $d_{\mathrm{TV}}(D_{\gamma,\eta}, D_\gamma) \le \epsilon_{\mathrm{tr}}$.
4. *(Exact conditional MGF)* For every $S_1, S_2 \subseteq [m]$ ($|S_1|=k_1, |S_2|=k_2, k = k_1+k_2$) and $a_1 \in \{\pm 1\}^{S_1}, a_2 \in \{\pm 1\}^{S_2}$,
   $$\mathbb{E}_{x',y'}\!\left[e^{\gamma S(x,y)} \;\middle|\; x|_{S_1} = a_1,\; y|_{S_2} = a_2\right] \le \exp\!\left(\gamma\,a_1^T Q_{S_1, S_2} a_2 + \frac{\gamma^2 m}{2} + \frac{\gamma^2 \min(k_1, k_2)}{2}\right). \tag{16}$$

*Proof.*
1. For every fixed $x \in \{\pm 1\}^m$, set $v := Q^T x$, so $\|v\|_2^2 = m$ and $\mathbb{E}_y[e^{\beta v\cdot y}] = \prod_{j=1}^m \cosh(\beta v_j)$. Since $\ln\cosh(t) \le t^2/2$ for all $t \in \mathbb{R}$, we obtain $Z_{\mathrm{G}}(\beta) \le e^{\beta^2 m/2}$. Conversely, $\frac{d}{dt}\ln\cosh(t) = \tanh(t) \ge t - t^3/3$ for $t \ge 0$ integrates to $\ln\cosh(t) \ge t^2/2 - t^4/12$ for all $t \in \mathbb{R}$. By Jensen's inequality on $\exp(\cdot)$ and $\mathbb{E}_x[(Q^T x)_j^4] = \sum_i Q_{ij}^4 + 3\sum_{i\neq i'} Q_{ij}^2 Q_{i'j}^2 \le 3(\sum_i Q_{ij}^2)^2 = 3$,
   $$\ln Z_{\mathrm{G}}(\beta) = \ln\mathbb{E}_x\!\left[\exp\!\Big(\sum_{j=1}^m \ln\cosh(\beta (Q^T x)_j)\Big)\right] \ge \frac{\beta^2 m}{2} - \frac{\beta^4}{12}\sum_{j=1}^m \mathbb{E}_x[(Q^T x)_j^4] \ge \frac{\beta^2 m}{2} - \frac{\beta^4 m}{4}.$$
2. By Markov's inequality and part 1,
   $$\Pr_{D_\gamma}[S > (\gamma + \eta)m] \le e^{-\eta(\gamma+\eta)m}\frac{Z_{\mathrm{G}}(\gamma+\eta)}{Z_{\mathrm{G}}(\gamma)} \le \exp\!\left(-\eta\gamma m - \eta^2 m + \frac{(\gamma+\eta)^2 m}{2} - \frac{\gamma^2 m}{2} + \frac{\gamma^4 m}{4}\right) = \epsilon_{\mathrm{tr}}.$$
   Replacing $\eta$ by $-\eta$ (using $e^{\eta(\gamma-\eta)m} Z_{\mathrm{G}}(\gamma-\eta)/Z_{\mathrm{G}}(\gamma)$) yields $\Pr_{D_\gamma}[S < (\gamma-\eta)m] \le \epsilon_{\mathrm{tr}}$ identically.
3. Let $w_1(x,y) := e^{\gamma(S - \gamma' m)}$ (mean $Z_1 = e^{-\gamma\gamma' m} Z_{\mathrm{G}}(\gamma)$) and $w_2(x,y) := \min(1, w_1(x,y))$ (mean $Z$). Since $0 \le w_2 \le w_1$ everywhere and $w_2 = w_1$ on $\{S \le \gamma' m\}$, we have $Z_1 - Z = \mathbb{E}_U[(w_1 - w_2)\mathbf{1}_{S > \gamma' m}] \le Z_1 \Pr_{D_\gamma}[S > \gamma' m] \le \epsilon_{\mathrm{tr}} Z_1$. Hence $Z \ge (1 - \epsilon_{\mathrm{tr}})Z_1$, and
   $$d_{\mathrm{TV}}(D_{\gamma,\eta}, D_\gamma) = \frac{1}{2}\mathbb{E}_U\!\left|\frac{w_2}{Z} - \frac{w_1}{Z_1}\right| \le \frac{1}{2}\mathbb{E}_U\!\left[\frac{w_1 - w_2}{Z_1}\right] + \frac{1}{2}\mathbb{E}_U[w_2]\left(\frac{1}{Z} - \frac{1}{Z_1}\right) = \frac{Z_1 - Z}{Z_1} \le \epsilon_{\mathrm{tr}}.$$
4. Condition on $x' \in \{\pm 1\}^{\overline{S_1}}$ first, setting $v = Q^T x$ ($x = (a_1, x')$, $\|v\|_2^2 = m$). Since $\ln\cosh(t) \le t^2/2$,
   $$\mathbb{E}_{y'}\big[e^{\gamma x^T Q y} \mid x'\big] = e^{\gamma\langle v_{S_2}, a_2\rangle}\prod_{j \notin S_2}\cosh(\gamma v_j) \le \exp\!\left(\gamma\langle v_{S_2}, a_2\rangle + \frac{\gamma^2}{2}\sum_{j\notin S_2} v_j^2\right) \le \exp\!\left(\gamma a_1^T Q_{S_1, S_2} a_2 + \gamma (x')^T Q_{\overline{S_1}, S_2} a_2 + \frac{\gamma^2 m}{2}\right).$$
   Taking the expectation over $x' \sim U(\{\pm 1\}^{\overline{S_1}})$ and using $\|Q_{\overline{S_1}, S_2} a_2\|_2^2 \le \|Q \tilde{a}_2\|_2^2 = k_2$ yields $\exp(\gamma a_1^T Q_{S_1, S_2} a_2 + \frac{\gamma^2 m}{2} + \frac{\gamma^2 k_2}{2})$. By symmetry (conditioning on $y'$ first), $k_2$ can be replaced by $\min(k_1, k_2)$. $\square$

**Theorem 6 (Quantum–Classical Exponent Separation and Lower Bounds on $(a,b)$).**
1. *(Min-entropy $(1-\delta)$-dense)* For every $\gamma \in (0, 10^{-2}]$, set
   $$\delta := 20\,\gamma^{4/3}\ln^{1/3}(e/\gamma), \qquad m := \left\lfloor \frac{\delta}{4\gamma^4}\right\rfloor, \qquad \eta := \sqrt{\frac{4\ln(2/\delta)}{m}},$$
   let $Q \in O(m)$ satisfy Lemma 6.2, and let $D := D_{\gamma,\eta}$ on $\{0,1\}^{2m}$ (note that since $\gamma \asymp \delta^{3/4}\ln^{-1/4}(1/\delta)$, the block size satisfies $m = \lfloor \delta/(4\gamma^4) \rfloor = \Theta(\delta^{-2}\ln(1/\delta))$). Then:
   - $D$ is **min-entropy $(1-\delta)$-dense**;
   - the $1$-query circuit $V_O$ of (13) distinguishes $D$ from $U$ with advantage at least $\frac{\gamma}{8} = \Omega\!\big(\delta^{3/4}\ln^{-1/4}(1/\delta)\big)$;
   - the Grover-amplified circuit $G_O^k V_O$ of (14) with $T = 2k + 1 \equiv 1 \pmod 4$, $|T - \frac{\pi}{2\gamma}| \le 2$ (so $T = \Theta(\delta^{-3/4}\ln^{1/4}(1/\delta))$ queries) distinguishes $D$ from $U$ with advantage $\ge 0.44 > \frac{1}{3}$ for every $\gamma \in (0, 10^{-2}]$.
   Consequently, any universal constants $(C,a,b)$ satisfying PC-11609 **must** obey
   $$b \le \frac{3}{4} \qquad \text{and} \qquad b \le \frac{3}{4}\,a.$$
2. *(Shannon-entropy $(1-\delta)$-dense)* For every $\gamma \in (0, 10^{-3}]$, set $\delta := 1600\,\gamma^2$, choose the power of two $m = 2^n \in [\frac{\delta}{8\gamma^4}, \frac{\delta}{4\gamma^4}] = [\frac{200}{\gamma^2}, \frac{400}{\gamma^2}]$ and $\eta := \sqrt{\frac{4\ln(2/\delta)}{m}}$, and take $Q = H^{\otimes n}$ (the normalized Hadamard matrix). Then $D := D_{\gamma,\eta}$ on $\{0,1\}^{2m}$ is **Shannon-entropy $(1-\delta)$-dense**, is distinguished from $U$ by $V_O$ in $1$ query with advantage $\ge \frac{\gamma}{8} = \frac{1}{320}\delta^{1/2} = \Omega(\delta^{1/2})$, and is distinguished from $U$ by the Grover-amplified circuit $G_O^k V_O$ of (14) with $T = 2k + 1 \equiv 1 \pmod 4$, $|T - \frac{\pi}{2\gamma}| \le 2$ ($T = O(\delta^{-1/2})$ queries) with advantage $\ge 0.43 > \frac{1}{3}$ for every $\gamma \in (0, 10^{-3}]$. Consequently, any universal bound $C T^a \delta^b$ for Shannon-entropy dense distributions requires $b \le \frac{1}{2}$ and $b \le \frac{1}{2}\,a$.

*Proof.*
**Part 1 (Min-entropy).** For $\gamma \in (0, 10^{-2}]$, we have $\delta \in (0, 0.08)$ and $m \ge 1.9 \times 10^6 \ge 6$. By choice of $m$ and $\eta$:
- $\frac{\gamma^4 m}{4} \le \frac{\delta}{16}$,
- $\epsilon_{\mathrm{tr}} = \exp(-\frac{\eta^2 m}{2} + \frac{\gamma^4 m}{4}) \le \frac{\delta^2}{4} e^{\delta/16} < \frac{\delta}{32}$, so $\ln\frac{1}{1-\epsilon_{\mathrm{tr}}} \le 2\epsilon_{\mathrm{tr}} < \frac{\delta}{16}$,
- $\eta = \sqrt{\frac{4\ln(2/\delta)}{m}} \le 0.3\,\gamma < \frac{\gamma}{2}$.

Now fix any nonempty $S = S_1 \cup S_2 \subseteq [2m]$ ($|S_1|=k_1, |S_2|=k_2, k = k_1 + k_2 \in [1, 2m]$) and any $(a_1, a_2) \in \{\pm 1\}^{k}$. Using $\min(1, e^{\gamma(S - \gamma' m)}) \le 1$ and $\min(1, e^{\gamma(S - \gamma' m)}) \le e^{\gamma(S - \gamma' m)}$ together with Lemma 6.3(1,3,4),
$$\frac{\Pr_D[x|_{S_1} = a_1, y|_{S_2} = a_2]}{2^{-k}} = \frac{\mathbb{E}_{x',y'}[\min(1, e^{\gamma(S - \gamma' m)})]}{Z} \le \frac{e^{\gamma^4 m / 4}}{1 - \epsilon_{\mathrm{tr}}}\,\min\!\left(e^{\gamma^2 m/2 + \gamma\eta m},\; e^{\gamma |a_1^T Q_{S_1, S_2} a_2| + \gamma^2 k/4}\right).$$
Taking logarithms, dividing by $k$, and letting $\alpha := k/m \in (0, 2]$ (using $\frac{\delta/16 + \delta/16}{k} \le \frac{\delta}{8}$ for all $k \ge 1$, $\eta < \gamma/2$, and Lemma 6.2):
$$\frac{1}{k}\ln\frac{\Pr_D[x|_{S_1} = a_1, y|_{S_2} = a_2]}{2^{-k}} \le \frac{\delta}{8} + \min\!\left(\frac{\gamma^2}{\alpha},\; 2\gamma\sqrt{\alpha\ln(4e/\alpha)} + \frac{\gamma^2}{4}\right).$$
Set $\alpha_0 := \gamma^{2/3}\ln^{-1/3}(e/\gamma) \in (0, 1)$.
- If $\alpha \ge \alpha_0$, then $\frac{\gamma^2}{\alpha} \le \gamma^{4/3}\ln^{1/3}(e/\gamma) = \frac{\delta}{20}$.
- If $\alpha < \alpha_0$, since $u \mapsto u\ln(4e/u)$ is increasing on $(0, 4]$ and $\ln(4e/\alpha_0) = \ln(4e) + \frac{2}{3}\ln(1/\gamma) + \frac{1}{3}\ln\ln(e/\gamma) \le 3\ln(e/\gamma)$ for $\gamma \le 10^{-2}$, we have $2\gamma\sqrt{\alpha\ln(4e/\alpha)} + \frac{\gamma^2}{4} \le (2\sqrt{3} + 0.1)\gamma^{4/3}\ln^{1/3}(e/\gamma) < 3.6\,\gamma^{4/3}\ln^{1/3}(e/\gamma) = \frac{3.6}{20}\delta$.

Hence for **every** $S_1, S_2, a_1, a_2$,
$$\frac{1}{k}\ln\frac{\Pr_D[x|_{S_1} = a_1, y|_{S_2} = a_2]}{2^{-k}} \le \left(\frac{1}{8} + \frac{3.6}{20}\right)\delta = 0.305\,\delta < (\ln 2)\,\delta,$$
proving that $D$ is min-entropy $(1-\delta)$-dense.

For the $1$-query advantage: rather than combining $\mathbb{E}_{D_\gamma}[S/m] \ge \frac{\gamma}{2} - \frac{\gamma^3}{4}$ with a worst-case total-variation subtraction $-2\epsilon_{\mathrm{tr}}$ (which falls short at $\gamma = 10^{-2}$, where $\frac{\gamma}{2} - \frac{\gamma^3}{4} - 2\epsilon_{\mathrm{tr}} \approx 0.00205646 < \frac{\gamma}{4} = 0.0025$), we use the lower-tail estimate of Lemma 6.3(2,3) directly. Specifically, for every $\gamma \in (0, 10^{-2}]$, Lemma 6.3(2,3) gives
$$\Pr_D\!\left[\frac{S}{m} < \gamma - \eta\right] \le \Pr_{D_\gamma}\!\left[\frac{S}{m} < \gamma - \eta\right] + d_{\mathrm{TV}}(D, D_\gamma) \le 2\epsilon_{\mathrm{tr}}.$$
Since $|S(x,y)| = |x^T Q y| \le \|x\|_2 \|Qy\|_2 = m$, we have $S/m \ge -1$ everywhere, and therefore
$$\mathbb{E}_D\!\left[\frac{S}{m}\right] \ge (\gamma - \eta)\Pr_D\!\left[\frac{S}{m} \ge \gamma - \eta\right] - \Pr_D\!\left[\frac{S}{m} < \gamma - \eta\right] \ge (\gamma - \eta)(1 - 2\epsilon_{\mathrm{tr}}) - 2\epsilon_{\mathrm{tr}}.$$
Over $\gamma \in (0, 10^{-2}]$, we have $\eta \le 0.27\gamma$ (so $\gamma - \eta \ge 0.73\gamma$) and
$$\frac{\epsilon_{\mathrm{tr}}}{\gamma} \le \frac{\delta^2}{4\gamma}\,e^{\delta/16} = 100\,e^{\delta/16}\,\gamma^{5/3}\ln^{2/3}(e/\gamma),$$
which is strictly increasing on $(0, 10^{-2}]$ (since $\frac{d}{d\gamma}[\gamma^{5/3}\ln^{2/3}(e/\gamma)] = \frac{1}{3}\gamma^{2/3}\ln^{-1/3}(e/\gamma)(5\ln(e/\gamma) - 2) > 0$) and attains its maximum at $\gamma = 10^{-2}$, where $\epsilon_{\mathrm{tr}} < 0.001472$ and $\epsilon_{\mathrm{tr}}/\gamma < 0.148$. Hence for **every** $\gamma \in (0, 10^{-2}]$,
$$\mathbb{E}_D\!\left[\frac{S}{m}\right] \ge 0.73\gamma\,(1 - 0.003) - 0.296\gamma > 0.43\gamma > \frac{\gamma}{4},$$
and thus $\mathbb{E}_D[p_1(O)] - \mathbb{E}_U[p_1(O)] = \frac{1}{2}\mathbb{E}_D[S/m] > 0.215\gamma > \frac{\gamma}{8}$. *(In fact, because the truncation $w_2(x,y) = \min(1, e^{\gamma(S - \gamma' m)})$ agrees with $w_1$ on $\{S \le \gamma' m\}$, one even has $D(x,y) \le \frac{1}{1-\epsilon_{\mathrm{tr}}}D_\gamma(x,y)$ on $\{S \le 0\}$, giving $\Pr_D[S < 0] \le \frac{1}{1-\epsilon_{\mathrm{tr}}}e^{-\gamma^2 m/2 + \gamma^4 m/4} < 10^{-40}$ and $\mathbb{E}_D[S/m] > 0.72\gamma$.)*

For the $T$-query Grover amplification (used in both Parts 1 and 2), note the exact trigonometric identity $\theta(O) = \arcsin\sqrt{\frac{1}{2} + \frac{S}{2m}} = \frac{\pi}{4} + \frac{1}{2}\arcsin(S/m)$ for all $S/m \in [-1,1]$. Hence for **every** integer $T = 2k + 1 \equiv 1 \pmod 4$,
$$p_T(O) = \sin^2\!\big(T\theta(O)\big) = \frac{1 - \cos\!\big(\frac{T\pi}{2} + T\arcsin(S/m)\big)}{2} = \frac{1}{2} + \frac{1}{2}\sin\!\big(T\arcsin(S/m)\big). \tag{17}$$
Under $U$, the involution $(x,y) \mapsto (x,-y)$ negates $S(x,y)$ while preserving $U$, so $\sin(T\arcsin(S/m))$ is an odd function of a symmetric random variable and therefore
$$\mathbb{E}_U[p_T(O)] = \frac{1}{2} \qquad \text{identically for every } T \equiv 1 \pmod 4.$$
Choose $T = 2k + 1 \equiv 1 \pmod 4$ with $|T - \frac{\pi}{2\gamma}| \le 2$. In Part 1 ($\gamma \in (0, 10^{-2}]$), Lemma 6.3(2,3) gives $p_{\mathrm{bad}} := \Pr_D[|S/m - \gamma| > \eta] \le 3\epsilon_{\mathrm{tr}} < 0.005$, and $\eta \le 0.27\,\gamma$. On the event $|S/m - \gamma| \le \eta$, we have $u := S/m \in [0.73\gamma, 1.27\gamma] \subset (0, 0.02)$ and $u \le \arcsin(u) \le u + u^3$, so $T\arcsin(u) = \frac{\pi}{2} + \Delta$ with $|\Delta| \le 0.27\frac{\pi}{2} + 2(0.0127) + 160(0.0127)^3 < 0.451$. Since $\sin(\frac{\pi}{2} + \Delta) = \cos(\Delta) \ge \cos(0.451) > 0.900$ on this event and $\sin(\cdot) \ge -1$ everywhere, (17) yields
$$\mathbb{E}_D[p_T(O)] - \mathbb{E}_U[p_T(O)] = \frac{1}{2}\mathbb{E}_D\!\Big[\sin\!\big(T\arcsin(S/m)\big)\Big] \ge \frac{1}{2}\big((1 - p_{\mathrm{bad}})\cdot 0.900 - p_{\mathrm{bad}}\big) > 0.445 > \frac{1}{3}$$
for every $\gamma \in (0, 10^{-2}]$. Substituting $T = \Theta(\delta^{-3/4}\ln^{1/4}(1/\delta))$ into $C T^a \delta^b \ge 1/3$ as $\delta \to 0^+$ forces $b \le \frac{3}{4} a$, and the $T = 1$ bound $\Omega(\delta^{3/4}\ln^{-1/4}(1/\delta)) \le C \delta^b$ forces $b \le \frac{3}{4}$.

**Part 2 (Shannon-entropy with Hadamard $H^{\otimes n}$).** Fix $\gamma \in (0, 10^{-3}]$, set $\delta := 1600\,\gamma^2 \in (0, 0.0016]$, choose $m = 2^n \in [\frac{\delta}{8\gamma^4}, \frac{\delta}{4\gamma^4}] = [\frac{200}{\gamma^2}, \frac{400}{\gamma^2}]$ (so $c := m\gamma^2 \in [200, 400]$), set $\eta := \sqrt{\frac{4\ln(2/\delta)}{m}}$, and take $Q = H = H^{\otimes n}$. (Note that a larger constant $c = m\gamma^2 \ge 200$ is required so that fluctuations of $S/m$ under $D_\gamma$, of standard deviation $\approx 1/\sqrt{m} = \gamma/\sqrt{c}$, remain small compared to the mean $\gamma$; at $c = 5/4$, Gaussian dephasing caps the limiting gap of (14) at $\max_{\lambda > 0} \frac{1}{2}e^{-2\lambda^2/5}|\sin(\lambda)| \approx 0.2836 < \frac{1}{3}$.)

For every $a, b \in \{0,1\}^n$, the involution $(x_u, y_v) \mapsto ((-1)^{b\cdot u} x_{u\oplus a},\, (-1)^{a\cdot v + a\cdot b} y_{v\oplus b})$ leaves $S(x,y) = x^T H y$ invariant, so $H_{ij}\mathbb{E}_{D_\gamma}[x_i y_j]$ is identical for all $(i,j) \in [m]^2$ and hence equals $\frac{1}{m^2}\mathbb{E}_{D_\gamma}[S]$. By convexity of $\ln Z_{\mathrm{G}}(\beta)$ and Lemma 6.3(1),
$$\mathbb{E}_{D_\gamma}[S] \le \frac{\ln Z_{\mathrm{G}}(\gamma + \gamma^2) - \ln Z_{\mathrm{G}}(\gamma)}{\gamma^2} \le \left(\gamma + \frac{3}{4}\gamma^2\right)m \le 2\gamma m.$$
Therefore, for every $S_1, S_2 \subseteq [m]$ with $|S_1|=k_1, |S_2|=k_2, k = k_1 + k_2$ (using $k_1 k_2 \le m\min(k_1, k_2) \le \frac{mk}{2}$),
$$\mathbb{E}_{D_\gamma}[x_{S_1}^T H_{S_1, S_2} y_{S_2}] = \frac{k_1 k_2}{m^2}\mathbb{E}_{D_\gamma}[S] \le \frac{2\gamma k_1 k_2}{m} \le \gamma k.$$
Using Lemma 6.3(1,3,4) inside $D_{\mathrm{KL}}(D|_{S} \| U_S) = \mathbb{E}_{D}[\ln(\Pr_D[x|_{S_1}, y|_{S_2}]/2^{-k})]$ and $|x_{S_1}^T H_{S_1, S_2} y_{S_2}| \le \sqrt{k_1 k_2} \le k/2$ with $d_{\mathrm{TV}}(D, D_\gamma) \le \epsilon_{\mathrm{tr}}$ (so $|\mathbb{E}_D[x_{S_1}^T H_{S_1,S_2} y_{S_2}] - \mathbb{E}_{D_\gamma}[x_{S_1}^T H_{S_1,S_2} y_{S_2}]| \le 2\cdot\frac{k}{2}\epsilon_{\mathrm{tr}} = \epsilon_{\mathrm{tr}} k$),
$$D_{\mathrm{KL}}(D|_S \| U_S) \le \ln\frac{1}{1-\epsilon_{\mathrm{tr}}} + \frac{\gamma^4 m}{4} + \gamma\big(\gamma k + \epsilon_{\mathrm{tr}} k\big) + \frac{\gamma^2 k}{4}.$$
Since $\gamma^4 m / 4 \le \delta/16$, $\epsilon_{\mathrm{tr}} = \exp(-\frac{\eta^2 m}{2} + \frac{\gamma^4 m}{4}) \le \frac{\delta^2}{4} e^{\delta/16} < 10^{-6} < \frac{\delta}{100}$, and $\frac{5}{4}\gamma^2 = \frac{5}{6400}\delta < 0.001\,\delta$, dividing by $k \ge 1$ gives $D_{\mathrm{KL}}(D|_S \| U_S) \le 0.09\,\delta k < (\ln 2)\delta k$ for every nonempty $S \subseteq [2m]$. Thus $D$ is Shannon-entropy $(1-\delta)$-dense. For its $1$-query advantage, applying Lemma 6.3(2,3) with $\eta_{\mathrm{conc}} = 0.2\gamma$ gives $\Pr_D[S/m < 0.8\gamma] \le \exp(-(0.2)^2 m\gamma^2/2 + \gamma^4 m/4) + \epsilon_{\mathrm{tr}} < 0.019$ (and $\epsilon_{\mathrm{tr}} \le 6.5 \times 10^{-4}\gamma$ over $\gamma \in (0, 10^{-3}]$, so $\mathbb{E}_D[S/m] \ge \frac{\gamma}{2} - \frac{\gamma^3}{4} - 2\epsilon_{\mathrm{tr}} > 0.49\gamma > \frac{\gamma}{4}$ also holds directly); hence $\mathbb{E}_D[p_1(O)] - \mathbb{E}_U[p_1(O)] = \frac{1}{2}\mathbb{E}_D[S/m] > \frac{\gamma}{8} = \frac{1}{320}\delta^{1/2} = \Omega(\delta^{1/2})$.

For the $T$-query Grover amplification in Part 2, apply Lemma 6.3(2) with deviation parameter $\eta_{\mathrm{conc}} := 0.2\,\gamma$ (independent of the truncation threshold $\eta$) and transfer from $D_\gamma$ to $D = D_{\gamma,\eta}$ via Lemma 6.3(3):
$$p_{\mathrm{bad}} := \Pr_D\big[|S/m - \gamma| > 0.2\,\gamma\big] \le 2\exp\!\left(-\frac{(0.2)^2 m\gamma^2}{2} + \frac{\gamma^4 m}{4}\right) + \epsilon_{\mathrm{tr}} \le 2\exp(-4 + 10^{-4}) + 10^{-6} < 0.037.$$
Choose $T = 2k + 1 \equiv 1 \pmod 4$ with $|T - \frac{\pi}{2\gamma}| \le 2$. On the event $|S/m - \gamma| \le 0.2\,\gamma$, we have $u := S/m \in [0.8\gamma, 1.2\gamma] \subset (0, 0.0012]$, so $T\arcsin(u) = \frac{\pi}{2} + \Delta$ with $|\Delta| \le 0.2\frac{\pi}{2} + 2(0.0012) + 1600(0.0012)^3 < 0.317$, giving $\cos(\Delta) > 0.950$. By (17) and $\mathbb{E}_U[p_T(O)] = \frac{1}{2}$,
$$\mathbb{E}_D[p_T(O)] - \mathbb{E}_U[p_T(O)] \ge \frac{1}{2}\big((1 - p_{\mathrm{bad}})\cdot 0.950 - p_{\mathrm{bad}}\big) > 0.438 > \frac{1}{3}$$
for every $\gamma \in (0, 10^{-3}]$, with $T = \frac{\pi}{2\gamma} + O(1) = O(\delta^{-1/2})$ queries. Consequently, any universal bound $C T^a \delta^b$ for Shannon-entropy dense distributions requires $b \le \frac{1}{2}$ and $b \le \frac{1}{2}\,a$. $\square$

---

## 9. Structural Barriers Separating Strong AA Simulation from Full Adaptive PC-11609

Our results clarify precisely what remains open in PC-11609 and why the November–December 2026 resolution of the Aaronson–Ambainis conjecture (`arXiv:2611.09773`, `arXiv:2612.06198`, `arXiv:2612.11454`) does not immediately settle it:

1. **Barrier against $U$-concentration / Strong AA alone:** Consider a $T$-query quantum algorithm running in uniform superposition over $M \to \infty$ disjoint copies of a depth-$r$ pointer tree (or Quantum Amplitude Estimation on $\mathrm{Bern}(1/2+\eta)^{\otimes N}$). Every coordinate has expected query weight $a_i \le T/M \to 0$ and $\mathbb{E}_U[\sum_i W_i^2] \le T^2/M \to 0$, so the BDST/Strong-AA simulator makes **zero** queries, while $D$ concentrates on an event of $U$-measure $2^{-\Theta(\delta N)}$ where $D_{\mathrm{KL}}(D\|U) = \Theta(\delta N)$ grows linearly with $N$.
2. **Barrier against fixed-coupling marginal arguments (`arXiv:2608.20297`, Section 5.2):** Any proof relying solely on the coordinate-wise flip marginal $\Pr[i \in \mathrm{Flip}] \le \eta$ (forgetting multi-coordinate $(1-\delta)$-density) must incur an exponential loss $2^{\Omega(r)}$ in adaptive depth $r$, because even a *classical* depth-$r$ binary pointer tree hits a correlated set of marginal density $2^{-r}$ with probability $1$.
3. **Barrier against $\ell_2$-regularization alone (`arXiv:2608.20297`, Section 6):** Finite-output regularization reduces $\mathbb{E}_U[\|\mathbf{p}^O - \mathbb{E}[\mathbf{p}^O \mid Y]\|_2^2]$ to $\eta$, not the $\ell_1$ distance (indeed, $1$-query Fourier sampling already has $\|\mathbf{p}^O - \boldsymbol{\mu}\|_1 \approx 0.968 = \Omega(1)$ after $o(N)$ classical queries).
4. **The open frontier:** The minimal completely open case of PC-11609 is now **two adaptive parallel layers** ($T_1$ parallel queries followed by $1$ adaptive query) in the regime $\delta \gg N^{-2/3}$ (beyond Corollary 5.1) with general (non-incoherent) unitaries—equivalently, by Theorem 2, proving that every adaptive $T$-query acceptance probability $f : \{0,1\}^N \to [0,1]$ admits a one-sided nonnegative conical subcube upper approximation $g \ge f$ with dual cost $C T^a \delta^b$ independent of $N$.

---

## 10. References

1. **J. Liu, S. Mutreja, and H. Yuen**, *QMA vs. QCMA and Pseudorandomness*, STOC 2025, `https://arxiv.org/abs/2411.14416`.
2. **Q. Liu and S. Mutreja**, *Parallel Quantum Advantage with Limited Adaptivity Requires Structure*, Aug/Oct 2026, `https://arxiv.org/abs/2608.20297`.
3. **S. Aaronson, A. Ambainis, J. Iraids, M. Kokainis, and J. Smotrovs**, *Polynomials, Quantum Query Complexity, and Grothendieck's Inequality*, CCC 2016, `https://arxiv.org/abs/1511.08682`.
4. **D. Turturean**, *A proof of the Aaronson–Ambainis conjecture*, Nov 2026, `https://arxiv.org/abs/2611.09773`.
5. **G. Blanc, J. Docter, C. Strassle, and L.-Y. Tan**, *Proof of the Aaronson–Ambainis Conjecture: An Exposition*, Nov 2026, `https://arxiv.org/abs/2611.11626`.
6. **T. Huffstutler, D. Miloschewsky, and S. Podder**, *A short proof of the Aaronson–Ambainis Conjecture via the completion framework*, Nov 2026, `https://arxiv.org/abs/2611.12795`.
7. **A. Cakan, D. Khurana, and A. Tomer**, *Impossibility of PKE from Quantum Random Oracles via a Strong Aaronson–Ambainis Simulation Theorem*, Dec 2026, `https://arxiv.org/abs/2612.06198`.
8. **N. Bansal, S. Lovett, and M. Sinha**, *An Average-Case Talagrand Inequality with Applications to Quantum Speedups*, Dec 2026, `https://arxiv.org/abs/2612.10644`.
9. **A. Cojocaru**, *Classical Eavesdroppers Break Public-Key Encryption from Quantum Random Oracles*, Dec 2026, `https://arxiv.org/abs/2612.11454`.
10. **S. Coretti, Y. Dodis, S. Guo, and J. Steinberger**, *Random Oracles and Non-Uniformity*, EUROCRYPT 2018 (cited in `arXiv:2411.14416` and `arXiv:2608.20297`).
11. **C. H. Bennett, E. Bernstein, G. Brassard, and U. Vazirani**, *Strengths and Weaknesses of Quantum Computing*, SIAM J. Comput. 1997 (cited in `arXiv:2608.20297`).
