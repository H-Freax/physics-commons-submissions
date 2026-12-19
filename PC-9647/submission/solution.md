# Complete Resolution of PC-9647: Average-Case `#P`-Hardness of Linear-Mode Fock BosonSampling for All $1 \le \alpha \le 2$

## Abstract

We resolve Physics Commons problem **PC-9647** (*Approximate Fock BosonSampling hardness at two or fewer modes per photon*) in the affirmative across the **entire range of fixed mode-to-photon ratios $1 \le \alpha \le 2$** (and, in fact, for every fixed $\alpha \ge 1$). Specifically, for $m = \lceil \alpha n \rceil$ optical modes, $n$ single-photon inputs, Haar-random interferometers $U \sim \mathrm{Haar}(U(m))$, and uniformly random Fock output patterns $S \sim \mathcal{U}_{m,n}$, we prove two complementary theorems:

1. **Theorem 1 (Full Resolution for All Fixed $\alpha \ge 1$ via Four-Involution Unitary Interpolation).** For every fixed $\alpha \ge 1$, estimating $|\mathrm{Per}(U_S)|^2$ to additive error
   $$\varepsilon = \exp\!\left(-\frac{643}{24}\, n \log n - O_\alpha(n)\right) = \exp\!\left(-O(n \log n)\right)$$
   (and in general $\exp\!\left(-\big(\frac{80}{3} + 2\eta\big) n \log n - O_{\alpha,\eta}(n)\right)$ for any fixed $0 < \eta \le \frac{\alpha^2}{2(\alpha+1)^3}$) with failure probability $\delta = 1/\mathrm{poly}(n)$ (in fact any $\delta \le 1/128$ for all sufficiently large $n$) over $(U, S) \sim \mathrm{Haar}(U(m)) \times \mathcal{U}_{m,n}$ is **`#P`-hard under $\mathrm{BPP}^{\mathrm{NP}}$ reductions**. This matches the $\exp(-O(n \log n))$ robustness established by Bouland et al. (*Phys. Rev. X* 2026; arXiv:2312.00286) for $\alpha > 2$ and breaks the $\exp(-\Theta(n^2 \log n))$ Cayley-path barrier for $1 \le \alpha \le 2$.

2. **Theorem 2 (Sharper Linear-Shift Theorem on $[\varphi, \infty)$ and Exact Golden-Ratio Threshold $\varphi = \frac{1+\sqrt{5}}{2}$).** For every fixed $\alpha \ge \varphi = \frac{1+\sqrt{5}}{2} \approx 1.618034$ (covering the entire upper interval $[\varphi, 2]$, the boundary $\alpha = 2$, and simplifying the $\alpha > 2$ proof), exploiting the exact rectangular $c_S \times n$ truncated-unitary density and Schur-complement log-concavity of $\log\det(I_c - Z Z^\dagger)$ yields an elementary, probability-1 unitary-completable linear-shift reduction establishing average-case `#P`-hardness to the sharper additive error
   $$\varepsilon = \exp\!\left(-4.5\, n \log n - O_\alpha(n)\right)$$
   (or $\exp(-(4 + 2\eta) n \log n - O_{\alpha,\eta}(n))$ for any fixed $0 < \eta < \frac{\alpha}{\alpha+1}$), improving even the $\exp(-5 n \log n - O(n))$ constant of Bouland et al. for $\alpha > 2$. Moreover, we prove that $\alpha = \varphi$ is the **exact** threshold below which $c_S + n > m$ with probability $1 - \exp(-\Omega_\alpha(n))$, forcing $\Omega_\alpha(n)$ unit singular values and causing linear shift-and-scale invariance on truncated submatrices to fail—explaining structurally why unitary-group interpolation (Theorem 1) is required on $[1, \varphi)$.

All technical ingredients—geometric-conditioning occupancy concentration, the explicit $3k \times 3k$ unitary permanent gadget $W(\tilde{X})$ and DFT completion, the four-involution low-degree unitary path and its CUE eigenvalue-perturbation TVD bound, the rectangular truncated-unitary density derivation and log-concavity TVD bound, hypergeometric real-rootedness at $\alpha = \varphi$, and the Discrete Remez / Robust Berlekamp–Welch extrapolation bound—are proved self-containedly below.

---

## 1. Setup, Notation, and Background

Let $n \ge 1$ denote the number of photons and $m = \lceil \alpha n \rceil \ge n$ the number of optical modes for a fixed constant $\alpha \ge 1$. Write
$$\mathcal{S}_{m,n} := \left\{ S = (s_1, \dots, s_m) \in \mathbb{Z}_{\ge 0}^m : \sum_{i=1}^m s_i = n \right\}, \qquad |\mathcal{S}_{m,n}| = \binom{m + n - 1}{n},$$
and let $\mathcal{U}_{m,n}$ be the uniform distribution on $\mathcal{S}_{m,n}$. For $S \in \mathcal{S}_{m,n}$, define:
- the support $\mathrm{supp}(S) := \{i \in [m] : s_i \ge 1\}$,
- the number of occupied modes (clicks) $c_S := |\mathrm{supp}(S)|$,
- the multiplicity counts $n_r(S) := |\{i \in [m] : s_i = r\}|$ for $r \in \mathbb{Z}_{\ge 0}$ (so $n_0(S) = m - c_S$, $\sum_{r \ge 1} n_r(S) = c_S$, and $\sum_{r \ge 1} r\, n_r(S) = n$).

For an interferometer $U \in U(m)$ and outcome $S \in \mathcal{S}_{m,n}$, let $U_S \in \mathbb{C}^{n \times n}$ be the matrix formed from the first $n$ columns of $U$ by repeating row $i$ exactly $s_i$ times (in canonical order of $i \in [m]$). The ideal Fock BosonSampling transition probability from $|1^n, 0^{m-n}\rangle$ to $|S\rangle$ is
$$p_U(S) = \frac{|\mathrm{Per}(U_S)|^2}{\prod_{i=1}^m s_i!}.$$

We consider an average-case estimation oracle $\mathcal{O}$ for $|\mathrm{Per}(U_S)|^2$ with additive error $\varepsilon > 0$ and failure probability $\delta > 0$:
$$\Pr_{\substack{U \sim \mathrm{Haar}(U(m)) \\ S \sim \mathcal{U}_{m,n}}}\!\Big[\big|\mathcal{O}(U, S) - |\mathrm{Per}(U_S)|^2\big| > \varepsilon\Big] \le \delta.$$
We note that both our theorems apply identically to the submatrix-input formulation $\lvert \mathrm{SUPER}\rvert^2_\pm$ of Bouland et al. (arXiv:2312.00286, Problem 1), where the oracle receives $V = U_S \sim \mathcal{D}_{m,n}$ rather than $(U, S)$, because both Theorem 1 and Theorem 2 construct exact unitary matrices $U(s) \in U(m)$ whose marginal TVD to $\mathrm{Haar}(U(m))$ is bounded; by the data-processing inequality, the TVD between $U(s)_S$ and $U_S$ (conditioned on $S$) is at most $\mathrm{TV}(U(s), \mathrm{Haar}(U(m)))$.

Throughout, $\|\cdot\|_{\mathrm{op}}$ denotes the spectral (operator) norm, $\|\cdot\|_F$ denotes the Frobenius (Hilbert–Schmidt) norm, $\log$ denotes the natural logarithm, and total variation distance between probability measures $\mu, \nu$ is $\mathrm{TV}(\mu, \nu) = \sup_B (\mu(B) - \nu(B)) = \frac{1}{2}\int |d\mu - d\nu|$.

### Why Prior Methods Stalled at $\alpha > 2$
In Bouland et al. (arXiv:2312.00286; *Phys. Rev. X* 2026), Theorem 4 proves approximate shift-and-scale invariance for the $n \times n$ top-left submatrix $Z$ of $U \sim \mathrm{Haar}(U(m))$, whose density is $\propto \det(I_n - Z Z^\dagger)^{m-2n} \mathbf{1}_{\|Z\|_{\mathrm{op}} < 1}$, and then discards $n - c_S$ rows by the data-processing inequality. Because the density gradient bound requires $m - 2n = \Omega(n)$, their proof requires $\alpha > 2$. For $m \le 2n$, they observe (Section IV.B.1) that the standard Cayley path $U(t) = U_0 (I - itH)^{-1}(I + itH)$ on $U(m)$ produces a rational function with denominator $\det(I - itH)^n$ of degree $m n = \Theta(n^2)$, inflating the extrapolation error to $\exp(-\Theta(n^2 \log n))$. Similarly, Go et al. (arXiv:2608.24008) remain restricted to $\alpha > 2$.

---

## 2. Self-Contained Robust Extrapolation (Discrete Remez & Robust Berlekamp–Welch)

We first establish a completely self-contained, sharp Discrete Remez and Robust Berlekamp–Welch lemma, which drives both Theorem 1 and Theorem 2.

### Lemma 1 (Elementary Discrete Remez Inequality)
Let $p(t) \in \mathbb{C}[t]$ be a polynomial of degree at most $d \ge 1$, and let $0 \le t_0 < t_1 < \dots < t_d \le \Delta \le 1$ be $d+1$ points satisfying $t_{j+1} - t_j \ge \delta_{\mathrm{sep}} > 0$ for all $0 \le j \le d-1$. Then
$$|p(1)| \le \frac{2^d}{d!\,\delta_{\mathrm{sep}}^d} \max_{0 \le j \le d} |p(t_j)| \le \left(\frac{2e}{d\,\delta_{\mathrm{sep}}}\right)^d \max_{0 \le j \le d} |p(t_j)|.$$

**Proof.** By Lagrange interpolation at $t = 1$,
$$p(1) = \sum_{j=0}^d p(t_j) \prod_{k \neq j} \frac{1 - t_k}{t_j - t_k}.$$
Since $0 \le t_k \le 1$, we have $|1 - t_k| \le 1$ for every $k$. For each $j \in \{0, \dots, d\}$, the spacing condition gives $t_j - t_k = \sum_{i=k}^{j-1}(t_{i+1} - t_i) \ge (j-k)\delta_{\mathrm{sep}}$ for $k < j$, and $t_k - t_j \ge (k-j)\delta_{\mathrm{sep}}$ for $k > j$. Hence
$$\prod_{k \neq j} |t_j - t_k| \ge j!\,(d-j)!\,\delta_{\mathrm{sep}}^d = \frac{d!}{\binom{d}{j}}\,\delta_{\mathrm{sep}}^d.$$
Summing over $j = 0, \dots, d$ yields
$$|p(1)| \le \max_{0 \le j \le d} |p(t_j)| \cdot \frac{1}{d!\,\delta_{\mathrm{sep}}^d} \sum_{j=0}^d \binom{d}{j} = \frac{2^d}{d!\,\delta_{\mathrm{sep}}^d} \max_{0 \le j \le d} |p(t_j)|.$$
Finally, $d! \ge (d/e)^d$ (since $e^d = \sum_{k=0}^\infty d^k/k! \ge d^d/d!$) gives the second inequality. $\square$

### Lemma 2 (Robust Berlekamp–Welch Extrapolation in $\mathrm{P}^{\mathrm{NP}}$)
Let $d \ge 1$, $\Delta \in (0, 1]$, $\varepsilon > 0$, $B_{\mathrm{coeff}} \ge 1$, and $M := 2d + 2$. Let $x_r := \frac{r}{M - 1}\Delta$ ($r = 0, \dots, M - 1$) be $M$ equally spaced points on $[0, \Delta]$. Suppose $q(t) = \sum_{j=0}^d c_j t^j \in \mathbb{R}[t]$ is an unknown polynomial with $|c_j| \le B_{\mathrm{coeff}}$ for all $j$, and we are given noisy values $(x_r, y_r)_{r=0}^{M-1}$ such that
$$\#\{r \in \{0, \dots, M-1\} : |y_r - q(x_r)| > \varepsilon\} < \frac{M}{4}.$$
Suppose further that $q(1) = \Gamma \cdot N$ for a known positive number $\Gamma > 0$ and an unknown integer $N \in \{0, 1, \dots, N_{\max}\}$, and that
$$\frac{5}{2}\,\varepsilon \left(\frac{6e}{\Delta}\right)^d < \frac{\Gamma}{2}.$$
Then there is a deterministic $\mathrm{P}^{\mathrm{NP}}$ algorithm (running in time $\mathrm{poly}(d, \log(B_{\mathrm{coeff}}/\varepsilon), \log N_{\max}, \log(1/\Gamma))$) that recovers the exact integer $N$.

**Proof.** Let $\varepsilon_0 := \frac{\varepsilon}{2(d+1)}$. Rounding each coefficient $c_j$ of $q$ to the nearest integer multiple of $\varepsilon_0$ produces a rational polynomial $\tilde{q}(t) = \sum_{j=0}^d \tilde{c}_j t^j$ whose coefficients have bit-length $O(\log(d B_{\mathrm{coeff}} / \varepsilon))$ and which satisfies $|\tilde{q}(t) - q(t)| \le (d+1)\varepsilon_0 = \frac{\varepsilon}{2}$ for all $t \in [0, 1]$. Consequently, $\tilde{q}$ satisfies
$$\#\left\{r : |\tilde{q}(x_r) - y_r| > \frac{3}{2}\varepsilon\right\} < \frac{M}{4}.$$
Now let $P(t) \in \mathbb{R}[t]$ be *any* degree-$d$ polynomial with rational coefficients of bit-length at most that of $\tilde{q}$ satisfying $\#\{r : |P(x_r) - y_r| > \frac{3}{2}\varepsilon\} < M/4$. The set of indices $r$ where both $|q(x_r) - y_r| \le \varepsilon$ and $|P(x_r) - y_r| \le \frac{3}{2}\varepsilon$ has cardinality strictly greater than $M - 2(M/4) = M/2 = d + 1$, hence contains at least $d + 1$ grid points $t_0 < \dots < t_d$ with separation at least $\delta_{\mathrm{sep}} = \frac{\Delta}{M - 1} = \frac{\Delta}{2d + 1}$. On each $t_j$, $|(P - q)(t_j)| \le \frac{5}{2}\varepsilon$. Applying Lemma 1 to $p = P - q$ gives
$$|P(1) - q(1)| \le \frac{5}{2}\varepsilon \left(\frac{2e(2d + 1)}{d\,\Delta}\right)^d \le \frac{5}{2}\varepsilon \left(\frac{6e}{\Delta}\right)^d < \frac{\Gamma}{2},$$
using $\frac{2d+1}{d} \le 3$ for all $d \ge 1$.

Thus, for every candidate integer $v \in \{0, \dots, N_{\max}\}$, the $\mathrm{NP}$ decision query
> *"Does there exist a rational degree-$d$ polynomial $P$ (with coefficients of bit-length $O(\log(d B_{\mathrm{coeff}}/\varepsilon))$) agreeing with at least $\lceil \frac{3}{4} M \rceil + 1$ points $(x_r, y_r)$ to within $\frac{3}{2}\varepsilon$ and satisfying $P(1) \ge \Gamma(v - \frac{1}{2})$?"*

evaluates to YES if $v \le N$ (witnessed by $\tilde{q}$, since $\tilde{q}(1) \ge q(1) - \frac{\varepsilon}{2} > \Gamma N - \frac{\Gamma}{2}$) and NO if $v \ge N + 1$ (since every valid $P$ has $P(1) < \Gamma N + \frac{\Gamma}{2} \le \Gamma(v - \frac{1}{2})$). Binary search over $v \in \{0, \dots, N_{\max}\}$ finds $N$ exactly in $\lceil \log_2(N_{\max} + 1) \rceil$ queries to $\mathrm{NP}$. $\square$

---

## 3. Theorem 1: Full Resolution for All Fixed $\alpha \ge 1$ via Four-Involution Unitary Interpolation

### 3.1 Concentration of Multiplicity Counts Under $\mathcal{U}_{m,n}$

#### Lemma 3 (Geometric-Conditioning Concentration for $n_r(S)$)
Let $m \ge n \ge 1$, $p := \frac{m}{m+n}$, and $r \in \mathbb{Z}_{\ge 0}$. For every $t > 0$,
$$\Pr_{S \sim \mathcal{U}_{m,n}}\!\Big[\big|n_r(S) - m\,p(1-p)^r\big| \ge t m\Big] \le 12\sqrt{n}\, e^{-2 t^2 m}.$$
In particular, for every fixed $\alpha \ge 1$, $m = \lceil \alpha n \rceil$, and any fixed $\eta \in \left(0, \frac{\alpha^2}{2(\alpha+1)^3}\right]$, defining $k := \lfloor \eta n \rfloor$, we have
$$\Pr_{S \sim \mathcal{U}_{m,n}}\!\big[n_1(S) \ge k \;\text{ and }\; n_2(S) \ge k\big] \ge 1 - \exp\!\left(-\Omega_{\alpha,\eta}(n)\right).$$

**Proof.** Let $G_1, \dots, G_m \stackrel{\text{i.i.d.}}{\sim} \mathrm{Geom}(p)$ on $\mathbb{Z}_{\ge 0}$, so $\Pr[G_i = s] = p(1-p)^s$. For any $S = (s_1, \dots, s_m) \in \mathcal{S}_{m,n}$,
$$\Pr[G_1 = s_1, \dots, G_m = s_m] = p^m (1-p)^n,$$
which is independent of $S$. Hence the conditional distribution of $(G_1, \dots, G_m)$ given $\sum_{i=1}^m G_i = n$ is identically $\mathcal{U}_{m,n}$. Moreover, by Robbins' Stirling bounds $\sqrt{2\pi k}(k/e)^k e^{1/(12k+1)} \le k! \le \sqrt{2\pi k}(k/e)^k e^{1/(12k)}$ and $m \ge n$,
$$\Pr\!\left[\sum_{i=1}^m G_i = n\right] = \binom{m+n-1}{n} p^m (1-p)^n = \frac{m}{m+n}\binom{m+n}{n}\!\left(\frac{m}{m+n}\right)^m\!\left(\frac{n}{m+n}\right)^n \ge \frac{1}{2}\sqrt{\frac{m+n}{2\pi m n}}\,e^{-1/6} \ge \frac{1}{6\sqrt{n}}.$$
Therefore, for any event $E \subset \mathbb{Z}_{\ge 0}^m$,
$$\Pr_{S \sim \mathcal{U}_{m,n}}[S \in E] = \Pr\!\left[G \in E \;\Big|\; \sum_{i=1}^m G_i = n\right] \le 6\sqrt{n}\, \Pr[G \in E].$$
Since $n_r(G) = \sum_{i=1}^m \mathbf{1}_{G_i = r}$ is a sum of $m$ i.i.d. $\mathrm{Bernoulli}(p(1-p)^r)$ random variables, Hoeffding's inequality gives $\Pr[|n_r(G) - m p(1-p)^r| \ge t m] \le 2 e^{-2 t^2 m}$, yielding the first claim.

For the second claim, as $n \to \infty$ with $m = \lceil \alpha n \rceil$,
$$m p(1-p) = \frac{m^2 n}{(m+n)^2} = \frac{\alpha^2}{(\alpha+1)^2} n + O(1), \qquad m p(1-p)^2 = \frac{m^2 n^2}{(m+n)^3} = \frac{\alpha^2}{(\alpha+1)^3} n + O(1).$$
Since $\frac{\alpha^2}{(\alpha+1)^2} > \frac{\alpha^2}{(\alpha+1)^3} \ge 2\eta$, choosing $t = \frac{\alpha^2}{4\alpha(\alpha+1)^3}$ and taking a union bound over $r \in \{1, 2\}$ yields $\Pr[n_1(S) < k \text{ or } n_2(S) < k] \le 24\sqrt{n}\,e^{-2t^2 m} = \exp(-\Omega_{\alpha,\eta}(n))$. (Note that on $\alpha \in [1, 2]$, $\frac{\alpha^2}{2(\alpha+1)^3}$ attains its minimum at $\alpha = 1$, equal to $\frac{1}{16}$, so $k = \lfloor n/16 \rfloor$ is valid uniformly for all $\alpha \in [1, 2]$.) $\square$

---

### 3.2 Explicit Unitary Permanent Gadget $W(\tilde{X})$ and Full $U(m)$ Completion for All $m \ge n$

#### Lemma 4 (Unitary Worst-Case Permanent Embedding for All $m \ge n$)
Let $m \ge n \ge 1$ and $S \in \mathcal{S}_{m,n}$ satisfy $n_1(S) \ge k$ and $n_2(S) \ge k$ for some integer $k \ge 1$. Then for every binary matrix $X \in \{0, 1\}^{k \times k}$ and scale $\lambda := 2k$, there is an explicit unitary matrix $V \in U(m)$ (computable to $\mathrm{poly}(n)$ bits of precision in $\mathrm{poly}(n)$ time) such that
$$\mathrm{Per}(V_S) = \lambda^{-k}\, \mathrm{Per}(X) \cdot \prod_{i \in D} \frac{s_i!}{s_i^{s_i/2}},$$
where $D \subset \mathrm{supp}(S)$ is the set of occupied modes not used in the $3k \times 3k$ gadget block. Furthermore, the explicitly computable normalization constant
$$\Gamma(S, k) := \lambda^{-2k} \prod_{i \in D} \frac{(s_i!)^2}{s_i^{s_i}}$$
satisfies $|\mathrm{Per}(V_S)|^2 = \Gamma(S, k)\,\mathrm{Per}(X)^2$ and $\Gamma(S, k) \ge (2k)^{-2k}$.

**Proof.** Set $\tilde{X} := \lambda^{-1} X$. Since $X \in \{0, 1\}^{k \times k}$, we have $\|\tilde{X}\|_{\mathrm{op}} \le \lambda^{-1} \|X\|_F \le \frac{k}{2k} = \frac{1}{2}$. Hence $I_k - \tilde{X}\tilde{X}^\dagger \succeq \frac{3}{4} I_k$ and $I_k - \tilde{X}^\dagger \tilde{X} \succeq \frac{3}{4} I_k$ are strictly positive definite, so their unique positive-definite Hermitian square roots
$$R := \sqrt{I_k - \tilde{X}\tilde{X}^\dagger}, \qquad Q := \sqrt{I_k - \tilde{X}^\dagger \tilde{X}}$$
are well-defined and computable to $\mathrm{poly}(n)$-bit precision in $\mathrm{poly}(n)$ time via the geometrically convergent binomial series $\sqrt{I - Y} = \sum_{j=0}^\infty \binom{1/2}{j}(-Y)^j$ ($\|Y\|_{\mathrm{op}} \le \frac{1}{4}$). Define the $3k \times 3k$ block matrix
$$W(\tilde{X}) := \begin{pmatrix} \tilde{X} & \frac{1}{\sqrt{2}} R & -\frac{1}{\sqrt{2}} R \\[4pt] 0 & \frac{1}{\sqrt{2}} I_k & \frac{1}{\sqrt{2}} I_k \\[4pt] Q & -\frac{1}{\sqrt{2}} \tilde{X}^\dagger & \frac{1}{\sqrt{2}} \tilde{X}^\dagger \end{pmatrix} \in \mathbb{C}^{3k \times 3k}.$$
We verify $W(\tilde{X}) W(\tilde{X})^\dagger = I_{3k}$ block by block:
- $(1,1)$: $\tilde{X}\tilde{X}^\dagger + \frac{1}{2} R^2 + \frac{1}{2} R^2 = I_k$;
- $(2,2)$: $\frac{1}{2} I_k + \frac{1}{2} I_k = I_k$;
- $(3,3)$: $Q^2 + \frac{1}{2}\tilde{X}^\dagger \tilde{X} + \frac{1}{2}\tilde{X}^\dagger \tilde{X} = I_k$;
- $(1,2)$: $\frac{1}{2} R - \frac{1}{2} R = 0$;
- $(2,3)$: $-\frac{1}{2}\tilde{X} + \frac{1}{2}\tilde{X} = 0$;
- $(1,3)$: $\tilde{X} Q - \frac{1}{2} R \tilde{X} - \frac{1}{2} R \tilde{X} = \tilde{X}\sqrt{I_k - \tilde{X}^\dagger \tilde{X}} - \sqrt{I_k - \tilde{X}\tilde{X}^\dagger}\,\tilde{X} = 0$ (by the SVD identity $\tilde{X} f(\tilde{X}^\dagger \tilde{X}) = f(\tilde{X}\tilde{X}^\dagger)\tilde{X}$).

Thus $W(\tilde{X}) \in U(3k)$. For the output occupation pattern $S_{\mathrm{blk}} = (1^k, 2^k, 0^k)$ on $3k$ modes, the bottom $k$ rows of $W(\tilde{X})$ are omitted and the middle $k$ rows are repeated twice, yielding
$$W(\tilde{X})_{S_{\mathrm{blk}}} = \begin{pmatrix} \tilde{X} & \frac{1}{\sqrt{2}} R & -\frac{1}{\sqrt{2}} R \\[4pt] 0 & \frac{1}{\sqrt{2}} I_k & \frac{1}{\sqrt{2}} I_k \\[4pt] 0 & \frac{1}{\sqrt{2}} I_k & \frac{1}{\sqrt{2}} I_k \end{pmatrix}.$$
Because the first $k$ columns vanish on the bottom $2k$ rows, every permutation contributing to $\mathrm{Per}(W(\tilde{X})_{S_{\mathrm{blk}}})$ must match the first $k$ columns to the first $k$ rows, and the last $2k$ columns to the bottom $2k$ rows. Consequently, the upper-right blocks $\pm \frac{1}{\sqrt{2}} R$ drop out identically, and
$$\mathrm{Per}\!\big(W(\tilde{X})_{S_{\mathrm{blk}}}\big) = \mathrm{Per}(\tilde{X}) \cdot \mathrm{Per}\!\begin{pmatrix} \frac{1}{\sqrt{2}} I_k & \frac{1}{\sqrt{2}} I_k \\ \frac{1}{\sqrt{2}} I_k & \frac{1}{\sqrt{2}} I_k \end{pmatrix} = \mathrm{Per}(\tilde{X}) \cdot \left(\mathrm{Per}\!\left(\frac{1}{\sqrt{2}}\begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}\right)\right)^k = \mathrm{Per}(\tilde{X}) \cdot 1^k = \lambda^{-k}\mathrm{Per}(X).$$

Now embed $W(\tilde{X})$ into $U(m)$ for the given $S \in \mathcal{S}_{m,n}$. Observe first that the total number of empty modes in $S$ satisfies
$$n_0(S) = m - c_S = (m - n) + (n - c_S) = (m - n) + \sum_{i \in \mathrm{supp}(S)} (s_i - 1) \ge \sum_{i : s_i = 2} 1 = n_2(S) \ge k.$$
Choose $k$ modes $A \subset \{i : s_i = 1\}$, $k$ modes $B \subset \{i : s_i = 2\}$, and $k$ empty modes $C \subset \{i : s_i = 0\}$. Let $D := \mathrm{supp}(S) \setminus (A \cup B)$ be the remaining occupied modes. The number of remaining empty modes is
$$n_0(S) - k = (m - n) + \sum_{i \in D} (s_i - 1),$$
so we may assign to each mode $i \in D$ a disjoint set $Z_i$ of $s_i - 1$ unused empty modes, leaving exactly $m - n$ unused empty modes $Z_{\mathrm{rem}}$. Partition the $n$ input columns $[n]$ into $3k$ columns for $W(\tilde{X})$ and disjoint blocks of $s_i$ columns for each $i \in D$ (note $3k + \sum_{i \in D} s_i = n$). Define $V \in U(m)$ as the block-diagonal unitary (up to row/column permutation):
- $W(\tilde{X}) \in U(3k)$ on rows $A \cup B \cup C$ and the first $3k$ input columns;
- for each $i \in D$, the $s_i \times s_i$ unitary discrete Fourier transform matrix $F_{s_i}$ (whose first row is $(s_i^{-1/2}, \dots, s_i^{-1/2})$, placed on row $i$, with remaining rows on $Z_i$) on its $s_i$ assigned input columns;
- $I_{m-n}$ on rows $Z_{\mathrm{rem}}$ and the unused input columns $\{n+1, \dots, m\}$.

Then $V \in U(m)$ is exact unitary, and up to row/column permutations (which preserve the permanent), $V_S$ is the direct sum of $W(\tilde{X})_{S_{\mathrm{blk}}}$ and the $s_i \times s_i$ constant matrices $s_i^{-1/2} J_{s_i \times s_i}$ ($i \in D$). Since $\mathrm{Per}(s^{-1/2} J_{s \times s}) = s! / s^{s/2}$, we obtain the stated identity. Finally, $\frac{(s!)^2}{s^s} \ge 1$ for every integer $s \ge 1$ (base cases $s=1,2$ give $1$; for $s \ge 2$, the ratio from $s$ to $s+1$ is $\frac{s+1}{(1+1/s)^s} > \frac{s+1}{e} > 1$), so $\Gamma(S, k) \ge \lambda^{-2k} = (2k)^{-2k}$. $\square$

---

### 3.3 Four-Involution Low-Degree Exact Unitary Path on $U(m)$

#### Lemma 5 (Explicit Four-Involution Factorization of $U(m)$)
For every $m \ge 2$ and every $\theta = (\theta_1, \dots, \theta_m) \in \mathbb{R}^m$, let $\bar{\theta} := \frac{1}{m}\sum_{j=1}^m \theta_j$ and $t_j := \theta_j - \bar{\theta}$ (so $\sum_{j=1}^m t_j = 0$), and define the partial sums $S_b(\theta) := \sum_{j=1}^b t_j$ for $1 \le b \le m - 1$. Define four block-diagonal $m \times m$ matrices $\tilde{H}_1, \tilde{H}_2(\theta), \tilde{H}_3, \tilde{H}_4(\theta)$ as follows:
- On consecutive pairs $(1, 2), (3, 4), \dots, (2\lfloor m/2 \rfloor - 1, 2\lfloor m/2 \rfloor)$, set the $2 \times 2$ blocks of $\tilde{H}_1$ and $\tilde{H}_2(\theta)$ on $\{2a-1, 2a\}$ to
  $$\tilde{H}_1|_{\{2a-1, 2a\}} = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}, \qquad \tilde{H}_2(\theta)|_{\{2a-1, 2a\}} = \begin{pmatrix} 0 & e^{-i S_{2a-1}(\theta)} \\ e^{i S_{2a-1}(\theta)} & 0 \end{pmatrix},$$
  and if $m$ is odd, set $(\tilde{H}_1)_{m,m} = (\tilde{H}_2(\theta))_{m,m} = 1$.
- Set $(\tilde{H}_3)_{1,1} = (\tilde{H}_4(\theta))_{1,1} = 1$; on consecutive pairs $(2, 3), (4, 5), \dots, (2\lfloor (m-1)/2 \rfloor, 2\lfloor (m-1)/2 \rfloor + 1)$, set the $2 \times 2$ blocks of $\tilde{H}_3$ and $\tilde{H}_4(\theta)$ on $\{2a, 2a+1\}$ to
  $$\tilde{H}_3|_{\{2a, 2a+1\}} = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}, \qquad \tilde{H}_4(\theta)|_{\{2a, 2a+1\}} = \begin{pmatrix} 0 & e^{-i S_{2a}(\theta)} \\ e^{i S_{2a}(\theta)} & 0 \end{pmatrix},$$
  and if $m$ is even, set $(\tilde{H}_3)_{m,m} = (\tilde{H}_4(\theta))_{m,m} = 1$.

Then each $\tilde{H}_r$ ($r = 1, 2, 3, 4$) is a **Hermitian involution** ($\tilde{H}_r^\dagger = \tilde{H}_r$ and $\tilde{H}_r^2 = I_m$), and
$$\tilde{H}_1 \tilde{H}_2(\theta) \tilde{H}_3 \tilde{H}_4(\theta) = \operatorname{diag}\!\big(e^{i t_1}, \dots, e^{i t_m}\big) = e^{-i\bar{\theta}}\operatorname{diag}\!\big(e^{i\theta_1}, \dots, e^{i\theta_m}\big).$$
Moreover, for every $\ell \in [m]$ and $r \in \{1, 2, 3, 4\}$, $\left\|\partial_{\theta_\ell} \tilde{H}_r(\theta)\right\|_{\mathrm{op}} \le 1$.

**Proof.** Each $2 \times 2$ block $\begin{pmatrix} 0 & e^{-i\phi} \\ e^{i\phi} & 0 \end{pmatrix}$ is Hermitian and squares to $I_2$, and each $1 \times 1$ block is $1$, so $\tilde{H}_r^\dagger = \tilde{H}_r$ and $\tilde{H}_r^2 = I_m$. Direct block multiplication yields two diagonal matrices:
$$\tilde{H}_1 \tilde{H}_2(\theta) = \operatorname{diag}\!\big(e^{i S_1}, e^{-i S_1}, e^{i S_3}, e^{-i S_3}, \dots\big), \qquad \tilde{H}_3 \tilde{H}_4(\theta) = \operatorname{diag}\!\big(1, e^{i S_2}, e^{-i S_2}, e^{i S_4}, e^{-i S_4}, \dots\big),$$
with trailing $1$ in $\tilde{H}_1\tilde{H}_2$ (if $m$ odd) or in $\tilde{H}_3\tilde{H}_4$ (if $m$ even). Multiplying the $j$-th diagonal entries gives:
- $j = 1$: $e^{i S_1} \cdot 1 = e^{i t_1}$;
- $j = 2a$ ($1 \le a \le \lfloor (m-1)/2 \rfloor$): $e^{-i S_{2a-1}} e^{i S_{2a}} = e^{i (S_{2a} - S_{2a-1})} = e^{i t_{2a}}$;
- $j = 2a+1$ ($1 \le a \le \lfloor (m-1)/2 \rfloor$, $2a+1 < m$): $e^{i S_{2a+1}} e^{-i S_{2a}} = e^{i t_{2a+1}}$;
- $j = m$: $e^{-i S_{m-1}} \cdot 1 = e^{i (S_m - S_{m-1})} = e^{i t_m}$ since $S_m = \sum_{j=1}^m t_j = 0$.

For the derivative bound: $\tilde{H}_1$ and $\tilde{H}_3$ are constant ($\partial_{\theta_\ell} \tilde{H}_1 = \partial_{\theta_\ell} \tilde{H}_3 = 0$). For $\tilde{H}_2$ and $\tilde{H}_4$, each partial sum $S_b(\theta) = \sum_{j=1}^b \theta_j - \frac{b}{m}\sum_{j=1}^m \theta_j$ satisfies $|\partial_{\theta_\ell} S_b(\theta)| = |\mathbf{1}_{\ell \le b} - \frac{b}{m}| \le 1$. Differentiating each $2 \times 2$ block yields a matrix of spectral norm $|\partial_{\theta_\ell} S_b| \le 1$, and since $\partial_{\theta_\ell} \tilde{H}_r$ is block-diagonal with disjoint $2 \times 2$ (and zero $1 \times 1$) blocks, $\|\partial_{\theta_\ell} \tilde{H}_r\|_{\mathrm{op}} \le 1$. $\square$

#### Definition (Phase-Randomized Four-Involution Unitary Path)
Fix $V \in U(m)$ and sample $U_0 \sim \mathrm{Haar}(U(m))$. Set $W := U_0^\dagger V \in U(m)$. Almost surely $W$ has $m$ distinct eigenvalues $e^{i\theta_1}, \dots, e^{i\theta_m}$ with strictly ordered principal angles $-\pi < \theta_1 < \theta_2 < \dots < \theta_m < \pi$. Let $Q_0 \in U(m)$ be a unitary matrix of corresponding eigenvectors ($W = Q_0 D(\theta) Q_0^\dagger$, $D(\theta) := \operatorname{diag}(e^{i\theta_1}, \dots, e^{i\theta_m})$), draw independent uniform phases $\phi_1, \dots, \phi_m \stackrel{\text{i.i.d.}}{\sim} \mathrm{Unif}[0, 2\pi)$, and set $Q := Q_0 \operatorname{diag}(e^{i\phi_1}, \dots, e^{i\phi_m})$ (so $W = Q D(\theta) Q^\dagger$ still holds). Define
$$H_r := Q \tilde{H}_r(\theta) Q^\dagger, \qquad G_r(s) := \frac{(1 - s) I_m + i s H_r}{\sqrt{(1 - s)^2 + s^2}} \qquad (r = 1, 2, 3, 4),$$
and the unitary path
$$U(s) := U_0\, G_1(s)\, G_2(s)\, G_3(s)\, G_4(s) \qquad (s \in \mathbb{R}).$$

#### Proposition 1 (Exact Unitarity, Endpoint, and Linear Degree $8n$)
For every $U_0 \in U(m)$ with distinct eigenvalues of $U_0^\dagger V$ and every $S \in \mathcal{S}_{m,n}$:
1. $U(s) \in U(m)$ for every $s \in \mathbb{R}$.
2. $U(0) = U_0$, and $U(1) = e^{-i\bar{\theta}} V$, so $|\mathrm{Per}(U(1)_S)|^2 = |\mathrm{Per}(V_S)|^2$.
3. The rescaled function
   $$q(s) := \big((1 - s)^2 + s^2\big)^{4n} |\mathrm{Per}(U(s)_S)|^2$$
   is a real polynomial in $s$ of **degree at most $d = 8n$**, with coefficients bounded in absolute value by $(n!)^2 81^{2n}$, satisfying $q(1) = |\mathrm{Per}(V_S)|^2$ and $0 \le \big((1-s)^2 + s^2\big)^{4n} \le 1$ for all $s \in [0, 1]$.

**Proof.**
1. Since $H_r^\dagger = H_r$ and $H_r^2 = I_m$, we have $((1-s)I_m - i s H_r)((1-s)I_m + i s H_r) = ((1-s)^2 + s^2) I_m$, so each $G_r(s) \in U(m)$ and therefore $U(s) \in U(m)$.
2. At $s = 0$, $G_r(0) = I_m$ so $U(0) = U_0$. At $s = 1$, $G_r(1) = i H_r$, so $U(1) = U_0 (i^4) H_1 H_2 H_3 H_4 = U_0 Q (\tilde{H}_1 \tilde{H}_2 \tilde{H}_3 \tilde{H}_4) Q^\dagger = U_0 (e^{-i\bar{\theta}} W) = e^{-i\bar{\theta}} V$. Multiplying a matrix by a unit-modulus scalar $e^{-i\bar{\theta}}$ multiplies its $n \times n$ permanent by $e^{-i n \bar{\theta}}$, leaving $|\mathrm{Per}|^2$ unchanged.
3. Let $M(s) := U_0 \prod_{r=1}^4 ((1-s) I_m + i s H_r)$, so $U(s) = ((1-s)^2 + s^2)^{-2} M(s)$. Each entry of $M(s)$ is a complex polynomial in $s$ of degree at most $4$. By multilinearity of the permanent, $\mathrm{Per}(M(s)_S)$ is a complex polynomial in $s$ of degree at most $4n$, so $q(s) = |\mathrm{Per}(M(s)_S)|^2 = \mathrm{Per}(M(s)_S)\overline{\mathrm{Per}(M(s)_S)}$ is a real polynomial on $\mathbb{R}$ of degree at most $8n$. Extending $q$ holomorphically to $z \in \mathbb{C}$ via $q(z) = \mathrm{Per}(M(z)_S)\,\mathrm{Per}(\overline{M(\bar{z})}_S)$, on the unit circle $|z| = 1$ we have $\|(1-z)I_m + i z H_r\|_{\mathrm{op}} \le |1-z| + |z| \le 3$, so $\|M(z)\|_{\mathrm{op}} \le 3^4 = 81$, every entry has modulus $\le 81$, and $|q(z)| \le (n!)^2 81^{2n}$. By Cauchy's coefficient inequality, every coefficient $c_j$ of $q$ satisfies $|c_j| \le (n!)^2 81^{2n}$. Finally, $(1-s)^2 + s^2 = 1 - 2s(1-s) \in [\frac{1}{2}, 1]$ for $s \in [0, 1]$, with value $1$ at $s = 1$. $\square$

---

### 3.4 Exact Conjugation-Invariance Reduction and Total Variation Distance Bound

#### Lemma 6 (Exact Reduction to Eigenvalue TVD and CUE Gap Tail Bound)
Let $\Delta_m := \{\theta \in \mathbb{R}^m : -\pi < \theta_1 < \theta_2 < \dots < \theta_m < \pi\}$, equipped with the ordered $\mathrm{CUE}(m)$ probability density
$$p_{\mathrm{CUE}}(\theta) = \frac{1}{(2\pi)^m} \prod_{1 \le j < k \le m} |e^{i\theta_j} - e^{i\theta_k}|^2.$$
For each $s \in \mathbb{R}$ and $\theta \in \Delta_m$, define the unitary matrix
$$A(\theta, s) := \tilde{G}_4(\theta, s)^\dagger \tilde{G}_3(s)^\dagger \tilde{G}_2(\theta, s)^\dagger \tilde{G}_1(s)^\dagger D(\theta) \in U(m), \qquad \tilde{G}_r(\theta, s) := \frac{(1-s)I_m + i s \tilde{H}_r(\theta)}{\sqrt{(1-s)^2 + s^2}},$$
and let $F_s(\theta) \in \overline{\Delta_m}$ denote the vector of principal eigenphases of $A(\theta, s)$ sorted in nondecreasing order. Then:
1. For every fixed $V \in U(m)$ and every $s \in \mathbb{R}$,
   $$\mathrm{TV}\big(U(s),\, \mathrm{Haar}(U(m))\big) = \mathrm{TV}\big(F_s(\theta),\, \theta\big) \qquad (\theta \sim p_{\mathrm{CUE}}).$$
2. For any $\delta \in (0, 1]$, define the open convex polytope
   $$\Omega_\delta := \left\{\theta \in \mathbb{R}^m : -\pi + \delta < \theta_1,\; \theta_m < \pi - \delta,\; \theta_{j+1} - \theta_j > \delta \;\; (1 \le j \le m - 1)\right\} \subset \Delta_m.$$
   Then
   $$\Pr_{\theta \sim p_{\mathrm{CUE}}}[\theta \notin \Omega_\delta] \le \frac{m \delta}{\pi} + \frac{m^4 \delta^3}{72\pi}.$$

**Proof.**
1. Since $U_0 \sim \mathrm{Haar}(U(m))$ and $V$ is fixed, $W = U_0^\dagger V \sim \mathrm{Haar}(U(m))$. By Weyl's integration formula for $U(m)$, writing $W = Q D(\theta) Q^\dagger$ with ordered eigenphases $\theta \in \Delta_m$ and independently phase-randomized eigenvectors $Q$ makes $\theta \sim p_{\mathrm{CUE}}$ and $Q \sim \mathrm{Haar}(U(m))$ **mutually independent**. Since $U \mapsto (V^\dagger U)^\dagger$ is a Haar-measure-preserving bijection on $U(m)$ and
   $$(V^\dagger U(s))^\dagger = \big(W^\dagger G_1(s) G_2(s) G_3(s) G_4(s)\big)^\dagger = Q\, A(\theta, s)\, Q^\dagger,$$
   we have $\mathrm{TV}(U(s), \mathrm{Haar}(U(m))) = \mathrm{TV}(Q A(\theta, s) Q^\dagger, \mathrm{Haar}(U(m)))$. Diagonalizing $A(\theta, s) = R(\theta, s) D(F_s(\theta)) R(\theta, s)^\dagger$ with $R(\theta, s) \in U(m)$, right-invariance of Haar measure and independence of $Q$ from $\theta$ imply that $Q' := Q R(\theta, s) \sim \mathrm{Haar}(U(m))$ is independent of $F_s(\theta)$. Hence $Q A(\theta, s) Q^\dagger \stackrel{d}{=} Q' D(F_s(\theta)) (Q')^\dagger$ has the exact conjugation-invariant law determined by its ordered eigenphases $F_s(\theta)$. Because taking ordered eigenphases and conjugating by an independent Haar unitary are both Markov kernels inverting one another on conjugation-invariant laws, the data-processing inequality in both directions yields exact equality $\mathrm{TV}(U(s), \mathrm{Haar}(U(m))) = \mathrm{TV}(F_s(\theta), \theta)$.

2. The $1$-point correlation function of $\mathrm{CUE}(m)$ on $(-\pi, \pi)$ is identically $\rho_1(\theta) = \frac{m}{2\pi}$, so by Markov's inequality,
   $$\Pr[\theta_1 \le -\pi + \delta \text{ or } \theta_m \ge \pi - \delta] \le \int_{(-\pi, -\pi+\delta] \cup [\pi-\delta, \pi)} \rho_1(\theta)\,d\theta = \frac{m \delta}{\pi}.$$
   The $2$-point correlation function of $\mathrm{CUE}(m)$ is $\rho_2(\theta, \phi) = \frac{1}{(2\pi)^2}\!\left(m^2 - \frac{\sin^2(m(\theta - \phi)/2)}{\sin^2((\theta - \phi)/2)}\right)$. Using the Dirichlet kernel identity and $\cos u \ge 1 - \frac{1}{2} u^2$,
   $$\frac{\sin(mx)}{\sin x} = \sum_{k=0}^{m-1} \cos\big((2k - m + 1)x\big) \ge m - \frac{x^2}{2}\sum_{k=0}^{m-1} (2k - m + 1)^2 = m - \frac{m(m^2 - 1)}{6} x^2.$$
   If the right-hand side is nonnegative, squaring yields $m^2 - \frac{\sin^2(mx)}{\sin^2 x} \le \frac{m^2(m^2-1)}{3} x^2 \le \frac{m^4}{3} x^2$; if it is negative, then $\frac{m^2-1}{6} x^2 > 1$ so $m^2 - \frac{\sin^2(mx)}{\sin^2 x} \le m^2 < \frac{m^4}{3} x^2$ still holds. Substituting $x = (\theta - \phi)/2$ gives $\rho_2(\theta, \phi) \le \frac{m^4}{48\pi^2}(\theta - \phi)^2$ for all $\theta, \phi$. Integrating over $\{(\theta, \phi) : \mathrm{dist}_{S^1}(\theta, \phi) \le \delta\}$ gives
   $$\mathbb{E}\big[\#\{(j, k) : j \neq k,\, \mathrm{dist}_{S^1}(\theta_j, \theta_k) \le \delta\}\big] \le 2\pi \int_{-\delta}^{\delta} \frac{m^4 u^2}{48\pi^2}\,du = \frac{m^4 \delta^3}{36\pi}.$$
   Since every unordered close pair contributes $2$ to this count, Markov's inequality gives $\Pr[\exists\, j \neq k : \mathrm{dist}_{S^1}(\theta_j, \theta_k) \le \delta] \le \frac{m^4 \delta^3}{72\pi}$. Combining both events via a union bound completes the proof. $\square$

#### Theorem 1A (Explicit TVD Bound for the Four-Involution Unitary Path)
For every $m \ge 2$, every fixed $V \in U(m)$, every $\delta \in (0, 1]$, and every $s \in [0, 1/4]$ satisfying $\frac{200 m^2 s}{\delta} \le \frac{1}{2}$,
$$\mathrm{TV}\big(U(s),\, \mathrm{Haar}(U(m))\big) \le \frac{400 m^2 s}{\delta} + \frac{m \delta}{\pi} + \frac{m^4 \delta^3}{72\pi}.$$
In particular, for any $\eta \in (0, 1/2]$, setting $\delta := \frac{\eta}{2 m^{4/3}}$ yields
$$\mathrm{TV}\big(U(s),\, \mathrm{Haar}(U(m))\big) \le \eta \qquad \text{for all } 0 \le s \le \Delta(m, \eta) := \frac{\eta^2}{1600\, m^{10/3}}.$$

**Proof.** Write $A(\theta, s) = D(\theta) + E(\theta, s)$ where $E(\theta, s) := K(\theta, s) D(\theta)$ and $K(\theta, s) := \tilde{G}_4^\dagger \tilde{G}_3^\dagger \tilde{G}_2^\dagger \tilde{G}_1^\dagger - I_m$.

*Step 1 (Perturbation and derivative bounds on $E$).* For $s \in [0, 1/4]$, $d(s) := \sqrt{(1-s)^2 + s^2} \ge \frac{1}{\sqrt{2}}$ and $|(1-s) - d(s)| = \frac{s^2}{(1-s) + d(s)} \le s^2$. Since $\|\tilde{H}_r\|_{\mathrm{op}} = 1$,
$$\|\tilde{G}_r(s)^\dagger - I_m\|_{\mathrm{op}} = \left\|\frac{(1-s) - d(s)}{d(s)} I_m - \frac{i s}{d(s)} \tilde{H}_r\right\|_{\mathrm{op}} \le \sqrt{2}(s^2 + s) \le 2s.$$
Telescoping the product of four unitaries gives $\|K(\theta, s)\|_{\mathrm{op}} \le 8s$, hence $\|E(\theta, s)\|_{\mathrm{op}} \le 8s$. Differentiating with respect to $\theta_\ell$ ($\ell \in [m]$): by Lemma 5, $\|\partial_{\theta_\ell} \tilde{H}_2\|_{\mathrm{op}} \le 1$, $\|\partial_{\theta_\ell} \tilde{H}_4\|_{\mathrm{op}} \le 1$, and $\partial_{\theta_\ell} \tilde{H}_1 = \partial_{\theta_\ell} \tilde{H}_3 = 0$, so $\|\partial_{\theta_\ell} \tilde{G}_r^\dagger\|_{\mathrm{op}} \le \frac{s}{d(s)} \le \sqrt{2} s$ for $r \in \{2, 4\}$. By the product rule and unitarity of $\tilde{G}_r$, $\|\partial_{\theta_\ell} K\|_{\mathrm{op}} \le 2\sqrt{2} s \le 3s$. Since $\partial_{\theta_\ell} D(\theta) = i e^{i\theta_\ell} e_\ell e_\ell^\dagger$ has spectral norm $1$,
$$\|\partial_{\theta_\ell} E(\theta, s)\|_{\mathrm{op}} \le \|\partial_{\theta_\ell} K\|_{\mathrm{op}} + \|K\|_{\mathrm{op}} \le 11 s \qquad (\forall\, \ell \in [m]).$$

*Step 2 (Eigenvalue localization and Hellmann–Feynman Jacobian bound on $\Omega_\delta$).* Fix $\theta \in \Omega_\delta$. Every pair $j \neq k$ satisfies $\mathrm{dist}_{S^1}(\theta_j, \theta_k) \ge \delta$ (including wrap-around, since $\theta_m - \theta_1 < 2\pi - 2\delta$), so the chordal gap satisfies $|e^{i\theta_j} - e^{i\theta_k}| = 2\sin(\mathrm{dist}_{S^1}(\theta_j, \theta_k)/2) \ge \frac{2}{\pi}\delta =: g$. The assumption $\frac{200 m^2 s}{\delta} \le \frac{1}{2}$ implies $s \le \frac{\delta}{400 m^2} \le \frac{\delta}{16\pi}$, so $\|E\|_{\mathrm{op}} \le 8s \le \frac{\delta}{2\pi} = \frac{g}{4}$. By Bauer–Fike for normal matrices, every eigenvalue of $A(\theta, s)$ lies within distance $8s \le g/4$ of $\{e^{i\theta_1}, \dots, e^{i\theta_m}\}$; since these $m$ disks are pairwise disjoint, continuity in $s$ ensures each disk $B(e^{i\theta_j}, 8s)$ contains a unique simple eigenvalue $\tilde{\lambda}_j = e^{i\tilde{\theta}_j}$ of $A(\theta, s)$. In arc length, $|\tilde{\theta}_j - \theta_j| \le \frac{\pi}{2}|\tilde{\lambda}_j - e^{i\theta_j}| \le 4\pi s \le \frac{\delta}{4}$, so $-\pi + \frac{3}{4}\delta < \tilde{\theta}_1 < \dots < \tilde{\theta}_m < \pi - \frac{3}{4}\delta$. Hence $F_s(\theta) = (\tilde{\theta}_1, \dots, \tilde{\theta}_m) \in \Delta_m$ is real-analytic on $\Omega_\delta$.

Let $C_j := \{z \in \mathbb{C} : |z - e^{i\theta_j}| = r\}$ with $r := g/2 = \delta/\pi$. On $C_j$, $\|(z I - D(\theta))^{-1}\|_{\mathrm{op}} \le 1/r$ and $\|E\|_{\mathrm{op}} \le r/2$, so by Neumann series $\|(z I - A(\theta, s))^{-1}\|_{\mathrm{op}} \le 2/r$. The rank-1 orthogonal eigenprojection $P_j(\theta, s) = \frac{1}{2\pi i}\oint_{C_j} (z I - A)^{-1}\,dz$ satisfies
$$\|P_j - e_j e_j^\dagger\|_{\mathrm{op}} = \left\|\frac{1}{2\pi i}\oint_{C_j} (zI - A)^{-1} E (zI - D)^{-1}\,dz\right\|_{\mathrm{op}} \le r \cdot \frac{2}{r} \cdot \|E\|_{\mathrm{op}} \cdot \frac{1}{r} = \frac{2\|E\|_{\mathrm{op}}}{r} \le \frac{16\pi s}{\delta}.$$
Because $A(\theta, s)$ is unitary (hence normal) and $\tilde{\lambda}_j = e^{i\tilde{\theta}_j}$ is simple, the exact Hellmann–Feynman formula gives
$$i e^{i\tilde{\theta}_j} \frac{\partial \tilde{\theta}_j}{\partial \theta_\ell} = \frac{\partial \tilde{\lambda}_j}{\partial \theta_\ell} = \operatorname{Tr}\!\left(P_j \frac{\partial A}{\partial \theta_\ell}\right) = i e^{i\theta_\ell} \operatorname{Tr}(P_j e_\ell e_\ell^\dagger) + \operatorname{Tr}\!\left(P_j \frac{\partial E}{\partial \theta_\ell}\right).$$
Dividing by $i e^{i\tilde{\theta}_j}$, writing $\operatorname{Tr}(e_j e_j^\dagger e_\ell e_\ell^\dagger) = \delta_{j\ell}$, and using $|e^{i(\theta_j - \tilde{\theta}_j)} - 1| \le 4\pi s$ and $|\operatorname{Tr}(P_j \partial_{\theta_\ell} E)| \le \|\partial_{\theta_\ell} E\|_{\mathrm{op}} \le 11 s$, every entry of the Jacobian $J(\theta) := DF_s(\theta)$ satisfies
$$|J_{j\ell}(\theta) - \delta_{j\ell}| \le 4\pi s + \frac{16\pi s}{\delta} + 11 s \le \frac{(20\pi + 11) s}{\delta} < \frac{74 s}{\delta} \qquad (\forall\, j, \ell \in [m],\; \delta \le 1).$$

*Step 3 (Global injectivity, Jacobian determinant, and Vandermonde ratio).* Write $\Delta(\theta) := J(\theta) - I_m$, so $\|\Delta(\theta)\|_F \le \frac{74 m s}{\delta} \le \frac{74}{400 m} < \frac{1}{2}$. For any $\theta, \theta' \in \Omega_\delta$, convexity of $\Omega_\delta$ places the segment $\gamma(u) = (1-u)\theta + u\theta'$ inside $\Omega_\delta$, so
$$\|F_s(\theta') - F_s(\theta)\|_2 = \left\|\left(I_m + \int_0^1 \Delta(\gamma(u))\,du\right)(\theta' - \theta)\right\|_2 \ge \frac{1}{2}\|\theta' - \theta\|_2.$$
Thus $F_s : \Omega_\delta \to F_s(\Omega_\delta) \subset \Delta_m$ is a global $C^1$-diffeomorphism. By Mirsky's singular value inequality, the singular values $\sigma_1, \dots, \sigma_m$ of $J(\theta) = I_m + \Delta(\theta)$ satisfy $\sum_{j=1}^m |\sigma_j - 1| \le \sqrt{m}\|\Delta(\theta)\|_F \le \frac{74 m^{3/2} s}{\delta} \le \frac{1}{2}$. Since $(1 - x)^{-1} \le e^{2x}$ on $[0, 1/2]$,
$$|\det J(\theta)|^{-1} = \prod_{j=1}^m \sigma_j^{-1} \le \exp\!\left(2\sum_{j=1}^m |\sigma_j - 1|\right) \le \exp\!\left(\frac{148 m^{3/2} s}{\delta}\right).$$
For the Vandermonde ratio, each pair $1 \le j < k \le m$ satisfies $\big||\tilde{\lambda}_j - \tilde{\lambda}_k| - |e^{i\theta_j} - e^{i\theta_k}|\big| \le 16 s$ and $|e^{i\theta_j} - e^{i\theta_k}| \ge \frac{2}{\pi}\delta$, so
$$\frac{|e^{i\theta_j} - e^{i\theta_k}|}{|\tilde{\lambda}_j - \tilde{\lambda}_k|} \le \left(1 - \frac{8\pi s}{\delta}\right)^{-1} \le \exp\!\left(\frac{16\pi s}{\delta}\right),$$
as $\frac{8\pi s}{\delta} < \frac{1}{2}$. Taking squares and multiplying over all $\binom{m}{2} < \frac{m^2}{2}$ pairs yields
$$\frac{p_{\mathrm{CUE}}(\theta)}{p_{\mathrm{CUE}}(F_s(\theta))} \le \exp\!\left(\frac{16\pi m^2 s}{\delta}\right).$$
Multiplying the two bounds and noting $16\pi + 148/\sqrt{m} < 200$ for all $m \ge 1$ gives, for every $\theta \in \Omega_\delta$,
$$\frac{p_{\mathrm{CUE}}(\theta)\,|\det J(\theta)|^{-1}}{p_{\mathrm{CUE}}(F_s(\theta))} \le \exp\!\left(\frac{200 m^2 s}{\delta}\right) \le 1 + \frac{400 m^2 s}{\delta},$$
since $e^x \le 1 + 2x$ on $[0, 1/2]$.

*Step 4 (Total variation bound).* Let $\mu$ be the $\mathrm{CUE}(m)$ law on $\Delta_m$ and $\mu_s := (F_s)_*\mu$. For any Borel set $B \subset \Delta_m$, changing variables $y = F_s(\theta)$ on $\Omega_\delta$ gives
$$\mu_s(B) = \mu(F_s^{-1}(B) \cap \Omega_\delta) + \mu(F_s^{-1}(B) \setminus \Omega_\delta) \le \left(1 + \frac{400 m^2 s}{\delta}\right)\mu(B \cap F_s(\Omega_\delta)) + \mu(\Delta_m \setminus \Omega_\delta) \le \mu(B) + \frac{400 m^2 s}{\delta} + \mu(\Delta_m \setminus \Omega_\delta).$$
Taking the supremum over $B$ and applying Lemma 6 yields the first bound. Substituting $\delta = \frac{\eta}{2 m^{4/3}}$ and $s \le \frac{\eta^2}{1600 m^{10/3}}$ gives $\frac{200 m^2 s}{\delta} \le \frac{\eta}{4} \le \frac{1}{8}$ and
$$\mathrm{TV}(U(s), \mathrm{Haar}(U(m))) \le \frac{\eta}{2} + \frac{\eta}{2\pi m^{1/3}} + \frac{\eta^3}{576\pi} < \eta. \qquad \square$$

---

### 3.5 Proof of Theorem 1 (Average-Case `#P`-Hardness for All Fixed $\alpha \ge 1$)

#### Theorem 1 (Main Result — Full Resolution of PC-9647)
Fix any constant $\alpha \ge 1$, let $m = \lceil \alpha n \rceil$, and fix any constant $\eta_0 \in \left(0, \frac{\alpha^2}{2(\alpha+1)^3}\right]$ (for $\alpha \in [1, 2]$, one may take $\eta_0 = \frac{1}{16}$). Then for any failure probability $\delta = 1/\mathrm{poly}(n)$ (in fact any $\delta \le \frac{1}{128}$ for all sufficiently large $n$), estimating $|\mathrm{Per}(U_S)|^2$ over $(U, S) \sim \mathrm{Haar}(U(m)) \times \mathcal{U}_{m,n}$ to additive error
$$\varepsilon = \exp\!\left(-\left(\frac{80}{3} + 2\eta_0\right) n \log n - O_{\alpha, \eta_0}(n)\right)$$
(explicitly $\exp(-\frac{643}{24} n \log n - O_\alpha(n)) = \exp(-O(n \log n))$ for $\eta_0 = \frac{1}{16}$ on all of $1 \le \alpha \le 2$) is **`#P`-hard under $\mathrm{BPP}^{\mathrm{NP}}$ reductions**.

**Proof.** Let $\mathcal{O}$ be an oracle solving the average-case estimation task with additive error $\varepsilon$ and failure probability $\delta \le \frac{1}{128}$. Given a worst-case binary matrix $X \in \{0, 1\}^{k \times k}$ (whose permanent $\mathrm{Per}(X) \in \{0, \dots, k!\}$ is `#P`-hard by Valiant's theorem), set $n := \lceil k / \eta_0 \rceil = \Theta_{\eta_0}(k)$ and $m := \lceil \alpha n \rceil$. (Pad $X$ with $I_{\lfloor \eta_0 n \rfloor - k}$ if needed so its dimension is $k' = \lfloor \eta_0 n \rfloor$ without changing $\mathrm{Per}(X)$.)

In one trial of the $\mathrm{BPP}^{\mathrm{NP}^{\mathcal{O}}}$ reduction:
1. Sample $S \sim \mathcal{U}_{m,n}$ in polynomial time (via exact binomial counting of $\mathcal{S}_{m,n}$). Call $S$ *combinatorially good* if $n_1(S) \ge k'$ and $n_2(S) \ge k'$, and *oracle-good* if
   $$p_{\mathrm{fail}}(S) := \Pr_{U \sim \mathrm{Haar}(U(m))}\!\Big[\big|\mathcal{O}(U, S) - |\mathrm{Per}(U_S)|^2\big| > \varepsilon\Big] \le \frac{1}{32}.$$
   By Lemma 3, $\Pr_S[S \text{ not combinatorially good}] \le e^{-\Omega_{\alpha,\eta_0}(n)} \le \frac{1}{32}$ for sufficiently large $n$. By Markov's inequality, $\Pr_S[p_{\mathrm{fail}}(S) > \frac{1}{32}] \le 32\delta \le \frac{1}{4}$. Thus $S$ is both combinatorially good and oracle-good with probability at least $1 - \frac{1}{4} - \frac{1}{32} = \frac{23}{32}$.
2. Construct the explicit unitary $V \in U(m)$ of Lemma 4 (to $\mathrm{poly}(n)$-bit precision) so $|\mathrm{Per}(V_S)|^2 = \Gamma(S, k')\,\mathrm{Per}(X)^2$ with $\Gamma(S, k') \ge (2k')^{-2k'}$.
3. Draw $U_0 \sim \mathrm{Haar}(U(m))$ and construct the phase-randomized four-involution unitary path $U(s)$ of Section 3.3, with $d := 8n$, $M := 2d + 2 = 16n + 2$, $\eta := \frac{1}{32}$, and $\Delta := \Delta(m, \frac{1}{32}) = \frac{1}{1600 \cdot 1024\, m^{10/3}}$.
4. Evaluate $U(s_r)$ at the $M$ equally spaced points $s_r = \frac{r}{M-1}\Delta$ ($r = 0, \dots, M-1$), query $\hat{z}_r := \mathcal{O}(U(s_r), S)$, and set $y_r := ((1-s_r)^2 + s_r^2)^{4n} \hat{z}_r$. Since $((1-s_r)^2 + s_r^2)^{4n} \le 1$, whenever $|\hat{z}_r - |\mathrm{Per}(U(s_r)_S)|^2| \le \varepsilon$ we also have $|y_r - q(s_r)| \le \varepsilon$.
5. Condition on a good $S$. For every $r \in \{0, \dots, M-1\}$, Theorem 1A gives $\mathrm{TV}(U(s_r), \mathrm{Haar}(U(m))) \le \frac{1}{32}$, so
   $$\Pr_{U_0}\big[|y_r - q(s_r)| > \varepsilon\big] \le p_{\mathrm{fail}}(S) + \mathrm{TV}(U(s_r), \mathrm{Haar}(U(m))) \le \frac{1}{32} + \frac{1}{32} = \frac{1}{16}.$$
   By linearity of expectation over $r = 0, \dots, M-1$ (requiring no independence across $r$), the expected number of corrupted points $N_{\mathrm{bad}} := \#\{r : |y_r - q(s_r)| > \varepsilon\}$ satisfies $\mathbb{E}_{U_0}[N_{\mathrm{bad}}] \le M/16$. By Markov's inequality, $\Pr_{U_0}[N_{\mathrm{bad}} \ge M/4] \le \frac{1}{4}$.
6. When $N_{\mathrm{bad}} < M/4$, Lemma 2 applies provided
   $$\frac{5}{2}\,\varepsilon \left(\frac{6e}{\Delta}\right)^{8n} < \frac{\Gamma(S, k')}{2}.$$
   Since $(6e/\Delta)^{8n} = (6e \cdot 1600 \cdot 1024\, m^{10/3})^{8n} = \exp(\frac{80}{3} n \log n + O_\alpha(n))$ and $\Gamma(S, k')^{-1} \le (2k')^{2k'} = \exp(2\eta_0 n \log n + O_{\eta_0}(n))$, this inequality holds for $\varepsilon = \exp(-(\frac{80}{3} + 2\eta_0) n \log n - C_{\alpha, \eta_0} n)$ with an explicit constant $C_{\alpha, \eta_0}$. Hence the $\mathrm{P}^{\mathrm{NP}}$ binary-search algorithm of Lemma 2 outputs the exact integer $N = \mathrm{Per}(X)^2$, whose integer square root is $\mathrm{Per}(X)$.

The overall success probability of one trial is at least $\frac{23}{32} \cdot \frac{3}{4} = \frac{69}{128} > \frac{1}{2}$ (and $\ge \frac{3}{4} - o(1)$ when $\delta = 1/\mathrm{poly}(n)$). Repeating $O(n)$ independent trials and taking the majority vote recovers exact $\mathrm{Per}(X)$ with probability $1 - 2^{-\Omega(n)}$. (Finite-precision truncation of matrix entries to $B = \mathrm{poly}(n)$ bits introduces permanent error $\ll \varepsilon / 4$ and preserves the TVD bound by data processing.) $\square$

---

## 4. Theorem 2: Sharper Linear-Shift Theorem on $[\varphi, \infty)$ and Exact Golden-Ratio Threshold

Although Theorem 1 resolves all $\alpha \ge 1$, for $\alpha \ge \varphi = \frac{1+\sqrt{5}}{2} \approx 1.6180339887$ one can obtain a dramatically simpler proof and a **sharper additive-error exponent** $\exp(-4.5\, n \log n - O_\alpha(n))$ (beating even the $\exp(-5 n \log n - O(n))$ constant of Bouland et al. for $\alpha > 2$) by exploiting the **rectangular $c_S \times n$ truncated-unitary law** directly rather than discarding rows of an $n \times n$ submatrix.

### 4.1 Rectangular Truncated-Unitary Density and 6-Line Log-Concavity TVD Bound

#### Lemma 7 (Exact Rectangular Truncated-Unitary Density)
Let $U \sim \mathrm{Haar}(U(m))$, let $1 \le c, n \le m$ satisfy $m \ge n + c$, and let $Z \in \mathbb{C}^{c \times n}$ be any $c \times n$ submatrix of $U$. Then $Z$ is supported on the open operator-norm unit ball $\mathcal{B}_{c,n} := \{Z \in \mathbb{C}^{c \times n} : \|Z\|_{\mathrm{op}} < 1\}$ with exact probability density (with respect to Lebesgue measure on $\mathbb{C}^{c \times n} \cong \mathbb{R}^{2cn}$)
$$P_{m,c,n}(Z) = C_{m,c,n}\, \det(I_c - Z Z^\dagger)^{m - n - c}\, \mathbf{1}_{\|Z\|_{\mathrm{op}} < 1}.$$
Moreover, given any $Z \in \mathcal{B}_{c,n}$, the exact conditional distribution of $U$ given that its top-left $c \times n$ block equals $Z$ is generated in classical polynomial time by drawing a Haar-random isometry $\tilde{W} \in \mathbb{C}^{(m-c) \times n}$ ($\tilde{W}^\dagger \tilde{W} = I_n$), setting $W := \tilde{W}(I_n - Z^\dagger Z)^{1/2}$ to form the first $n$ columns $\binom{Z}{W}$, and completing the remaining $m - n$ columns by a Haar-random unitary on their orthogonal complement.

**Proof.** By left/right Haar invariance, assume $Z$ is the top-left $c \times n$ block of $U$. The first $n$ columns of $U$ form a Haar-random $m \times n$ isometry $\binom{Z}{W}$ satisfying $W^\dagger W = H := I_n - Z^\dagger Z$. When $\|Z\|_{\mathrm{op}} < 1$, $H \succ 0$ and (since $m - c \ge n$) the fiber $\{W \in \mathbb{C}^{(m-c) \times n} : W^\dagger W = H\}$ is nonempty. Changing variables $W = \tilde{W} H^{1/2}$:
1. Right-multiplying each of the $m - c$ rows of $\tilde{W} \in \mathbb{C}^{(m-c) \times n}$ by $H^{1/2}$ has real Jacobian $|\det(H^{1/2})|^{2(m-c)} = \det(H)^{m-c}$.
2. On the $n^2$-dimensional real space $\mathrm{Herm}(n)$ of $n \times n$ Hermitian matrices, the congruence map $X \mapsto H^{1/2} X H^{1/2}$ has real determinant $\det(H)^n$ (in the eigenbasis of $H = \operatorname{diag}(\lambda_1, \dots, \lambda_n)$, diagonal entries scale by $\lambda_i$ and off-diagonal complex entries $X_{ij}$ ($i < j$) scale by $\sqrt{\lambda_i \lambda_j}$ with real Jacobian $\lambda_i \lambda_j$, giving $\prod_i \lambda_i \prod_{i<j} \lambda_i \lambda_j = (\prod_i \lambda_i)^n = \det(H)^n$). Hence $\delta(W^\dagger W - H) = \det(H)^{-n} \delta(\tilde{W}^\dagger \tilde{W} - I_n)$.

Integrating over $W$ therefore gives marginal density proportional to $\det(H)^{m - c - n} = \det(I_n - Z^\dagger Z)^{m - n - c} = \det(I_c - Z Z^\dagger)^{m - n - c}$ (by Sylvester's determinant identity), with conditional law of $\tilde{W} = W H^{-1/2}$ independent of $Z$ and Haar-uniform on the Stiefel manifold $V_n(\mathbb{C}^{m-c})$. $\square$

#### Theorem 2A (Elementary Log-Concavity Shift-and-Scale Bound for All $m \ge n + c$)
Let $m \ge n + c$ (explicitly including the boundary $m = n + c$), let $Z_0 \sim P_{m,c,n}$, and let $A \in \mathbb{C}^{c \times n}$ be any deterministic matrix with $\|A\|_{\mathrm{op}} \le \frac{1}{2}$. For $t \in [0, 1)$, let $Z_t := (1 - t) Z_0 + t A$ with density $P_t$, and let $U_t \in U(m)$ be obtained from $Z_t$ by the probability-1 Haar conditional completion of Lemma 7. Then:
1. $Z_t \in \mathcal{B}_{c,n}$ with probability $1$, and for every $Z \in t A + (1 - t)\mathcal{B}_{c,n}$,
   $$P_{m,c,n}(Z) \ge (1 - t)^{2cn}\!\left(\frac{3}{4}\right)^{t(m - n - c) c} P_t(Z).$$
2. Consequently,
   $$\mathrm{TV}\big(U_t,\, \mathrm{Haar}(U(m))\big) = \mathrm{TV}(Z_t, Z_0) \le 1 - (1 - t)^{2cn}\!\left(\frac{3}{4}\right)^{t(m - n - c) c} \le c\big(2n + (m - n - c)\ln(4/3)\big) t \le 2 m n t.$$

**Proof.**
1. For any $Z_0 \in \mathcal{B}_{c,n}$, $\|Z_t\|_{\mathrm{op}} \le (1-t)\|Z_0\|_{\mathrm{op}} + t\|A\|_{\mathrm{op}} < (1-t) + \frac{t}{2} < 1$, so $t A + (1-t)\mathcal{B}_{c,n} \subset \mathcal{B}_{c,n}$. On this image, the affine change of variables $Z_0 = \frac{Z - tA}{1-t}$ has constant real Jacobian $(1-t)^{-2cn}$, so $P_t(Z) = (1-t)^{-2cn} P_{m,c,n}(Z_0)$.

   Define $\Phi(Z) := \log\det(I_c - Z Z^\dagger)$ on $\mathcal{B}_{c,n}$. By the Schur complement identity,
   $$\Phi(Z) = \log\det M(Z), \qquad M(Z) := \begin{pmatrix} I_c & Z \\ Z^\dagger & I_n \end{pmatrix} \succ 0 \quad (\forall\, Z \in \mathcal{B}_{c,n}).$$
   Since $Z \mapsto M(Z)$ is affine and $\log\det$ is concave on the positive-definite Hermitian cone, $\Phi$ is concave on $\mathcal{B}_{c,n}$. Moreover, $0 \prec I_c - Z_0 Z_0^\dagger \preceq I_c \implies \Phi(Z_0) \le 0 \implies (1-t)\Phi(Z_0) \ge \Phi(Z_0)$, and $\|A\|_{\mathrm{op}} \le \frac{1}{2} \implies I_c - A A^\dagger \succeq \frac{3}{4} I_c \implies \Phi(A) \ge c \log(3/4)$. Therefore, with $k := m - n - c \ge 0$,
   $$k\,\Phi(Z) \ge k(1-t)\Phi(Z_0) + k t\,\Phi(A) \ge k\,\Phi(Z_0) + t k c \log(3/4).$$
   Exponentiating and substituting $P_t(Z) = (1-t)^{-2cn} P_{m,c,n}(Z_0)$ yields $P_{m,c,n}(Z) \ge \gamma P_t(Z)$ everywhere, with $\gamma := (1-t)^{2cn}(3/4)^{tkc} \in (0, 1]$.

2. Since $P_{m,c,n} \ge \gamma P_t$ everywhere, $(P_t - P_{m,c,n})_+ \le (1 - \gamma) P_t$, so integrating gives $\mathrm{TV}(Z_t, Z_0) = \int (P_t - P_{m,c,n})_+ \, dZ \le 1 - \gamma$. By Bernoulli's inequality $(1-t)^{2cn} \ge 1 - 2cnt$, $e^{-x} \ge 1 - x$, and $(1-a)(1-b) \ge 1 - a - b$, we obtain $1 - \gamma \le c(2n + (m - n - c)\ln(4/3))t$. Finally, since $c \le n$ and $m - n - c \le m - n$,
   $$c\big(2n + (m - n - c)\ln(4/3)\big) \le 2n^2 + (m - n) n \cdot 0.288 \le 2 m n.$$
   Equality $\mathrm{TV}(U_t, \mathrm{Haar}(U(m))) = \mathrm{TV}(Z_t, Z_0)$ holds because the conditional completion kernel of Lemma 7 is identical for $Z_0$ and $Z_t$ and has projection onto the $(c, n)$-block as a left inverse. $\square$

---

### 4.2 Exact Golden-Ratio Phase Transition at $\alpha = \varphi = \frac{1+\sqrt{5}}{2}$

#### Lemma 8 (Occupancy Phase Transition at $\alpha = \varphi$)
Let $m = \lceil \alpha n \rceil$ and $S \sim \mathcal{U}_{m,n}$. Then $c_S$ follows the hypergeometric distribution $\Pr[c_S = c] = \binom{m}{c}\binom{n-1}{n-c} / \binom{m+n-1}{n}$ with exact mean $\mu_{m,n} = \frac{mn}{m+n-1}$ and variance $\sigma_{m,n}^2 = \frac{mn(n-1)(m-1)}{(m+n-1)^2(m+n-2)}$. Let $\varphi := \frac{1+\sqrt{5}}{2} \approx 1.6180339887$ be the positive root of $\alpha^2 - \alpha - 1 = 0$.
1. **Supercritical regime ($\alpha > \varphi$):** $\Pr[c_S \le m - n] = 1 - \exp(-\Omega_\alpha(n))$.
2. **Critical golden-ratio boundary ($\alpha = \varphi$):** For all $n \ge 2$, $m - n > \mu_{m,n} - 1$ and $c_S$ has the exact distribution of a sum of independent Bernoulli random variables; by Berry–Esseen,
   $$\Pr[c_S \le m - n] \ge \frac{1}{2} - \frac{1.4}{\sigma_{m,n}} = \frac{1}{2} - O(n^{-1/2}),$$
   so $\Pr[\frac{n}{4} \le c_S \le m - n] \ge \frac{1}{3}$ for all sufficiently large $n$.
3. **Subcritical regime ($1 \le \alpha < \varphi$):** Let $\beta(\alpha) := \frac{1 + \alpha - \alpha^2}{\alpha + 1} > 0$. Then with probability $1 - \exp(-\Omega_\alpha(n))$, we have $c_S + n - m \ge \frac{1}{2}\beta(\alpha)\, n = \Omega_\alpha(n)$, and therefore the $c_S \times n$ submatrix $Z = U_{\mathrm{supp}(S), [n]}$ of *every* $U \in U(m)$ has at least $\frac{1}{2}\beta(\alpha)\, n$ singular values identically equal to $1$. In particular, the law of $Z$ is singular with respect to Lebesgue measure on $\mathbb{C}^{c_S \times n}$, and for any $A$ and any $t \in (0, 1)$ such that $Z_t = (1-t)Z_0 + t A$ has $\|Z_t\|_{\mathrm{op}} < 1$ a.s., $\mathrm{TV}(Z_t, Z_0) = 1$.

**Proof.** The exact hypergeometric law is Bouland et al., Lemma 1. By Lemma 3 applied to $n_0(S) = m - c_S$, $c_S$ concentrates around $\frac{\alpha}{\alpha+1} n$ with exponential tails $\exp(-\Omega(t^2 n))$. Note that
$$(m - n) - \frac{\alpha}{\alpha+1} n = \frac{\alpha^2 - \alpha - 1}{\alpha + 1} n + O(1),$$
which immediately proves (1) for $\alpha > \varphi$ and the probability bound in (3) for $1 \le \alpha < \varphi$. For the singular-value assertion in (3): for any $U \in U(m)$, the $c_S$ rows of $U_{\mathrm{supp}(S), [m]}$ span a $c_S$-dimensional subspace $\mathcal{V}_1 \subset \mathbb{C}^m$, and $\mathcal{V}_2 := \mathrm{span}\{e_1, \dots, e_n\}$ has dimension $n$. Hence $\dim(\mathcal{V}_1 \cap \mathcal{V}_2) \ge c_S + n - m$. Every unit vector $v \in \mathcal{V}_1 \cap \mathcal{V}_2$ lies in the row space of $Z = U_{\mathrm{supp}(S), [n]}$ and satisfies $\|Z^\dagger u\|_2 = 1$ for the corresponding unit row combination $u \in \mathbb{C}^{c_S}$, forcing at least $c_S + n - m$ singular values of $Z$ to equal $1$. If $\|Z_t\|_{\mathrm{op}} < 1$ a.s., the laws of $Z_t$ and $Z_0$ have disjoint supports, so $\mathrm{TV}(Z_t, Z_0) = 1$.

For (2) at $\alpha = \varphi$, $m = \lceil \varphi n \rceil \ge \varphi n$ gives $m^2 - mn - n^2 \ge (\varphi^2 - \varphi - 1)n^2 = 0$, hence
$$m - n - \mu_{m,n} = \frac{m^2 - mn - n^2 - (m - n)}{m + n - 1} \ge -\frac{m - n}{m + n - 1} > -1.$$
To express $c_S$ as a sum of independent Bernoullis, observe that its unnormalized probability generating function $P_{m,n}(z) = \sum_{c=1}^{\min(m,n)} \binom{m}{c}\binom{n-1}{c-1} z^c$ is the Hadamard product of $(1 + z)^m$ and $z(1 + z)^{n-1}$, both of which have exclusively real nonpositive roots. By Malo's composition theorem, all roots of $P_{m,n}(z)$ are real and nonpositive, so $P_{m,n}(z)/P_{m,n}(1) = \prod_{j=1}^L \frac{z + \rho_j}{1 + \rho_j}$ ($\rho_j \ge 0$), which is the PGF of a sum of independent $\mathrm{Bernoulli}((1+\rho_j)^{-1})$ random variables. For any sum of independent Bernoullis with variance $\sigma^2$, the third central moments satisfy $\sum_j \mathbb{E}|X_j - p_j|^3 \le \sum_j p_j(1-p_j) = \sigma^2$, so the Berry–Esseen theorem (with classical constant $C_{\mathrm{BE}} \le 1$) yields
$$\Pr[c_S \le m - n] \ge \Phi\!\left(\frac{m - n - \mu_{m,n}}{\sigma_{m,n}}\right) - \frac{1}{\sigma_{m,n}} \ge \Phi(-1/\sigma_{m,n}) - \frac{1}{\sigma_{m,n}} \ge \frac{1}{2} - \left(\frac{1}{\sqrt{2\pi}} + 1\right)\frac{1}{\sigma_{m,n}} > \frac{1}{2} - \frac{1.4}{\sigma_{m,n}}.$$
Since $\sigma_{m,n}^2 \sim \varphi^{-4} n \approx 0.1459\, n$ and $\Pr[c_S < n/4] = e^{-\Omega(n)}$, the bound $\Pr[n/4 \le c_S \le m - n] \ge \frac{1}{3}$ follows for all sufficiently large $n$. $\square$

---

### 4.3 Proof of Theorem 2 (Sharper Linear-Shift Hardness for All Fixed $\alpha \ge \varphi$)

#### Theorem 2 (Sharper Linear-Shift Theorem for $\alpha \ge \varphi = \frac{1+\sqrt{5}}{2}$)
Fix any constant $\alpha \ge \varphi = \frac{1+\sqrt{5}}{2} \approx 1.6180339887$, let $m = \lceil \alpha n \rceil$, and fix any $\eta_0 \in \left(0, \frac{\alpha}{\alpha+1}\right)$ (for instance $\eta_0 = \frac{1}{4}$). For any failure probability $\delta = 1/\mathrm{poly}(n)$ (and any constant $\delta \le \frac{1}{128}$ when $\alpha > \varphi$, or $\delta \le \frac{1}{384}$ when $\alpha = \varphi$), estimating $|\mathrm{Per}(U_S)|^2$ over $(U, S) \sim \mathrm{Haar}(U(m)) \times \mathcal{U}_{m,n}$ to additive error
$$\varepsilon = \exp\!\left(-(4 + 2\eta_0)\, n \log n - O_{\alpha, \eta_0}(n)\right)$$
(explicitly $\exp(-4.5\, n \log n - O_\alpha(n))$ for $\eta_0 = \frac{1}{4}$) is **`#P`-hard under $\mathrm{BPP}^{\mathrm{NP}}$ reductions**.

**Proof.** Given $X_0 \in \{0, 1\}^{r \times r}$, set $n := \lceil r / \eta_0 \rceil$ (padding $X_0$ by identity if needed so $r = \lfloor \eta_0 n \rfloor$) and $m := \lceil \alpha n \rceil$. Define the good outcome set $E := \{S \in \mathcal{S}_{m,n} : r \le c_S \le m - n\}$. By Lemma 8, $\Pr_{S \sim \mathcal{U}_{m,n}}[S \in E] \ge \frac{1}{3}$ for all sufficiently large $n$ (and $1 - e^{-\Omega_\alpha(n)}$ for $\alpha > \varphi$). Sample $S \sim \mathcal{U}_{m,n} \mid E$ in $\mathrm{BPP}$ via rejection sampling (expected at most $3$ draws). Conditioned on $S \in E$, the average oracle failure probability is at most $\delta / \Pr[E] \le 3\delta$, so by Markov's inequality, with probability at least $1 - 96\delta \ge \frac{3}{4}$ over $S \in E$, $p_{\mathrm{fail}}(S) \le \frac{1}{32}$.

For such $S \in E$ with $c = c_S$ occupied modes (indexed $1, \dots, c$ without loss of generality), construct the **column-rescaled Bouland–Grier–Brod matrix** $A \in \mathbb{R}^{c \times n}$:
$$A = \begin{pmatrix} \frac{1}{4r} X_0 & 0 & \tilde{Y}_{\mathrm{top}} \\ 0 & \frac{1}{4} I_{c - r} & \tilde{Y}_{\mathrm{bot}} \end{pmatrix},$$
where for each occupied row $i \in \{1, \dots, c\}$ with $s_i \ge 2$, the submatrix $\tilde{Y} \in \mathbb{R}^{c \times (n-c)}$ contains $s_i - 1$ columns equal to $\frac{1}{4\sqrt{s_i - 1}} e_i$. Then:
1. **Operator norm $\le 1/2$:** The first $c$ columns have block-diagonal operator norm $\max\!\left(\frac{\|X_0\|_{\mathrm{op}}}{4r}, \frac{1}{4}\right) \le \frac{1}{4}$, and $\tilde{Y}\tilde{Y}^\dagger = \frac{1}{16}\operatorname{diag}(\mathbf{1}_{s_i \ge 2}) \preceq \frac{1}{16} I_c \implies \|\tilde{Y}\|_{\mathrm{op}} \le \frac{1}{4}$. Hence $\|A\|_{\mathrm{op}} \le \frac{1}{4} + \frac{1}{4} = \frac{1}{2}$.
2. **Exact permanent identity:** By Laplace expansion on the last $n - c$ columns (identical to Bouland et al., Lemma 3) and column multilinearity,
   $$\mathrm{Per}(A_S) = (4r)^{-r}\, 4^{-(c - r)} \left(\prod_{i : s_i \ge 2} \big(4\sqrt{s_i - 1}\big)^{-(s_i - 1)}\right) \mathrm{Per}(X_0) \prod_{i=1}^c s_i!.$$
   Since $\frac{s!}{(s-1)^{(s-1)/2}} = s \cdot \frac{(s-1)!}{(s-1)^{(s-1)/2}} \ge s \ge 2$ for every integer $s \ge 2$, the explicit scale factor $\Gamma_1(S, r)$ in $|\mathrm{Per}(A_S)|^2 = \Gamma_1(S, r)\,\mathrm{Per}(X_0)^2$ satisfies
   $$\Gamma_1(S, r) \ge 4^{-2n} r^{-2r} = \exp\!\left(-2\eta_0 n \log n - O(n)\right).$$

Now draw $Z_0 \sim P_{m,c,n}$, form $Z_t = (1-t)Z_0 + t A$, and complete $Z_t$ to an exact unitary $U_t \in U(m)$ via Lemma 7. Then $q(t) := |\mathrm{Per}((U_t)_S)|^2 = |\mathrm{Per}((Z_t)_S)|^2$ is a real polynomial of degree $d = 2n$ with $q(1) = \Gamma_1(S, r)\,\mathrm{Per}(X_0)^2$ and coefficients bounded by $(n!)^2 2^{2n}$. By Theorem 2A, $\mathrm{TV}(U_t, \mathrm{Haar}(U(m))) \le 2 m n t \le \frac{1}{32}$ for all $t \in [0, \Delta]$ with $\Delta := \frac{1}{64 m n} = \Theta_\alpha(n^{-2})$. Querying $\mathcal{O}(U_{t_j}, S)$ at $M = 2d + 2 = 4n + 2$ equally spaced points on $[0, \Delta]$ and applying Markov's inequality + Lemma 2 recovers exact $\mathrm{Per}(X_0)^2$ whenever
$$\frac{5}{2}\,\varepsilon \left(\frac{6e}{\Delta}\right)^{2n} < \frac{\Gamma_1(S, r)}{2},$$
which holds for $\varepsilon = \exp(-(4 + 2\eta_0) n \log n - O_{\alpha,\eta_0}(n))$. Repeating $O(n)$ trials and taking majority vote boosts success probability to $1 - 2^{-\Omega(n)}$. $\square$

---

## 5. Summary Comparison of Regimes

| Regime | Prior Best (Bouland et al., PRX 2026) | This Work (Theorem 1 / Theorem 2) | Polynomial Degree $d$ | Step Size $\Delta$ | Additive Error Tolerance $\varepsilon$ |
| :--- | :--- | :--- | :---: | :---: | :--- |
| $\alpha > 2$ | $\exp(-5 n \log n - O(n))$ | **Theorem 2:** $\exp(-4.5 n \log n - O_\alpha(n))$ | $2n$ | $(64 m n)^{-1}$ | Strictly improves constant ($4.5$ vs $5$) & 6-line TVD proof |
| $\alpha = 2$ | $\exp(-\Theta(n^2 \log n))$ (Cayley) | **Theorem 2:** $\exp(-4.5 n \log n - O(n))$ | $2n$ | $(64 m n)^{-1}$ | Closes $\alpha = 2$ boundary |
| $\varphi \le \alpha < 2$ ($\varphi \approx 1.618$) | $\exp(-\Theta(n^2 \log n))$ (Cayley) | **Theorem 2:** $\exp(-4.5 n \log n - O_\alpha(n))$ | $2n$ | $(64 m n)^{-1}$ | Exact sharpness of linear shift at $\alpha = \varphi$ |
| $1 \le \alpha < \varphi$ (incl. $\alpha = 1$) | $\exp(-\Theta(n^2 \log n))$ (Cayley) | **Theorem 1:** $\exp(-\frac{643}{24} n \log n - O_\alpha(n))$ | $8n$ | $c\,m^{-10/3}$ | **Full resolution down to $m = n$ ($\alpha = 1$)** |

### Remark on Sampling-Scale Conjectures and Anticoncentration
Together with the saturated-regime anticoncentration theorem proved down to $m = n$ by Kolarovszki et al. (arXiv:2604.15258, Result 2) and the Stockmeyer reduction of Bouland et al. (arXiv:2312.00286, Appendix A, which requires no assumption on $\alpha \ge 1$), Theorem 1 brings the average-case `#P`-hardness evidence for Fock BosonSampling across **every** fixed ratio $1 \le \alpha \le 2$ (including $m = n$) to the exact same $\exp(-O(n \log n))$ footing as the dilute ($m = \Omega(n^2)$) and $\alpha > 2$ regimes. Closing the remaining gap from $\exp(-O(n \log n))$ to the sampling scale $1/|\mathcal{S}_{m,n}| = \exp(-O(n))$ remains open across all linear-mode regimes $\alpha \ge 1$ (just as the Permanent-of-Gaussians Conjecture remains open in the dilute regime).

---

## References

1. A. Bouland, D. J. Brod, I. Datta, B. Fefferman, D. Grier, F. Hernández, and M. Oszmaniec, *Complexity-theoretic foundations of BosonSampling with a linear number of modes*, Physical Review X (2026), DOI: `10.1103/xc7b-sjm5`, arXiv:`2312.00286`.
2. A. Bouland, I. Datta, B. Fefferman, and F. Hernández, *Exponential improvements to the average-case hardness of BosonSampling*, arXiv:`2411.04566`.
3. Z. Kolarovszki, Á. Kaposi, Z. Zimborás, and M. Oszmaniec, *General framework for anticoncentration and linear cross-entropy benchmarking in photonic quantum advantage experiments*, arXiv:`2604.15258`.
4. P. Clifford and R. Clifford, *Faster classical Boson Sampling*, arXiv:`2005.04214`.
5. B. Go et al., *Threshold and Parity BosonSampling in the Linear-Mode Regime*, arXiv:`2608.24008`.
6. L. G. Valiant, *The complexity of computing the permanent*, Theoretical Computer Science 8(2), 189–201 (1979).
