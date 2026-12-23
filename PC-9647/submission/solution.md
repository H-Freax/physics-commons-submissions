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

### Finite-Bit Oracle Promise (Both Input Formulations)
To ensure that all oracle queries and interpolation data are finite bit-strings processable by a $\mathrm{BPP}^{\mathrm{NP}}$ machine, let $b = b(n) = \mathrm{poly}(n)$ be an input bit-precision parameter, and let $\mathbb{D}_b := \{a \cdot 2^{-b} : a \in \mathbb{Z}\}$. Define the entrywise rounding map $\mathrm{round}_b : \mathbb{C}^{r \times c} \to (\mathbb{D}_b + i\mathbb{D}_b)^{r \times c}$ by rounding the real and imaginary parts of each entry independently to the nearest integer multiple of $2^{-b}$ (breaking half-way ties upward), so $|\mathrm{round}_b(M)_{ij} - M_{ij}| \le \frac{\sqrt{2}}{2} 2^{-b} < 2^{-b}$ for every $(i, j)$. Note that entrywise rounding commutes with row repetition: $(\mathrm{round}_b(U))_S = \mathrm{round}_b(U_S)$.

We fix any polynomial input precision $b(n) \ge \lceil \log_2(1/\varepsilon) + 2 n \log_2 n + 10 \rceil$ (for Theorem 1, $b(n) = \lceil 42 n \log_2 n + C_\alpha n \rceil$ suffices; for Theorem 2, $b(n) = \lceil 10 n \log_2 n + C_\alpha n \rceil$ suffices). An average-case estimation oracle $\mathcal{O}$ with additive error $\varepsilon > 0$ and failure probability $\delta > 0$ is specified under either of the two standard input formulations:
1. **Unitary-input formulation $\mathcal{O}_{\mathrm{unit}}$:** On input $(\hat{U}, S) \in (\mathbb{D}_b + i\mathbb{D}_b)^{m \times m} \times \mathcal{S}_{m,n}$, $\mathcal{O}_{\mathrm{unit}}$ outputs a rational estimate satisfying
   $$\Pr_{\substack{U \sim \mathrm{Haar}(U(m)) \\ S \sim \mathcal{U}_{m,n}}}\!\Big[\big|\mathcal{O}_{\mathrm{unit}}\big(\mathrm{round}_b(U), S\big) - |\mathrm{Per}(U_S)|^2\big| > \varepsilon\Big] \le \delta.$$
2. **Submatrix-input formulation $\mathcal{O}_{\mathrm{sub}}$ ($\lvert \mathrm{SUPER}\rvert^2_\pm$ of Bouland et al., arXiv:2312.00286, Problem 1):** On input $\hat{Z} \in (\mathbb{D}_b + i\mathbb{D}_b)^{n \times n}$, $\mathcal{O}_{\mathrm{sub}}$ outputs a rational estimate satisfying
   $$\Pr_{\substack{U \sim \mathrm{Haar}(U(m)) \\ S \sim \mathcal{U}_{m,n}}}\!\Big[\big|\mathcal{O}_{\mathrm{sub}}\big(\mathrm{round}_b(U_S)\big) - |\mathrm{Per}(U_S)|^2\big| > \varepsilon\Big] \le \delta.$$

*Equivalence of exact vs. rounded target permanent.* For any two $n \times n$ matrices $A, B$ with $\|A\|_{\max}, \|B\|_{\max} \le 1 + \delta_{\max}$ and $\|A - B\|_{\max} \le \delta_{\max} \le \frac{1}{2n}$, multilinearity across the $n$ rows gives
$$|\mathrm{Per}(A) - \mathrm{Per}(B)| \le n \cdot n!\, (1 + \delta_{\max})^{n-1} \delta_{\max} \le 2 n \cdot n!\, \delta_{\max},$$
and since $|\mathrm{Per}(A)|, |\mathrm{Per}(B)| \le 2\, n!$,
$$\Big||\mathrm{Per}(A)|^2 - |\mathrm{Per}(B)|^2\Big| \le 8 n (n!)^2 \delta_{\max}. \tag{1.1}$$
Taking $A = U_S$ and $B = \mathrm{round}_b(U_S)$ with $\delta_{\max} = 2^{-b}$ and $b \ge \log_2(1/\varepsilon) + 2 n \log_2 n + 10$ gives $\big||\mathrm{Per}(U_S)|^2 - |\mathrm{Per}(\mathrm{round}_b(U)_S)|^2\big| \le 8 n (n!)^2 2^{-b} \le \varepsilon / 8$. Hence stating the oracle promise relative to $|\mathrm{Per}(\mathrm{round}_b(U)_S)|^2$ rather than $|\mathrm{Per}(U_S)|^2$ changes the additive error by at most $\varepsilon / 8$. Moreover, because $(\mathrm{round}_b(\widetilde{U}))_S = \mathrm{round}_b(\widetilde{U}_S)$, any bound on $\mathrm{TV}(\mathrm{round}_b(\widetilde{U}), \mathrm{round}_b(U))$ immediately yields the same bound on $\mathrm{TV}(\mathrm{round}_b(\widetilde{U}_S), \mathrm{round}_b(U_S))$ by the data-processing inequality, so Theorems 1 and 2 apply identically to both $\mathcal{O}_{\mathrm{unit}}$ and $\mathcal{O}_{\mathrm{sub}}$.

Throughout, $\|\cdot\|_{\mathrm{op}}$ denotes the spectral (operator) norm, $\|\cdot\|_F$ denotes the Frobenius (Hilbert–Schmidt) norm, $\|\cdot\|_{\max} := \max_{i,j} |M_{ij}|$, $\log$ denotes the natural logarithm, and total variation distance between probability measures $\mu, \nu$ is $\mathrm{TV}(\mu, \nu) = \sup_B (\mu(B) - \nu(B)) = \frac{1}{2}\int |d\mu - d\nu|$.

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

### Lemma 2 (Robust Berlekamp–Welch Extrapolation in $\mathrm{P}^{\mathrm{NP}}$ with Rational Data)
Let $d \ge 1$, $\Delta \in (0, 1] \cap \mathbb{Q}$, $\varepsilon' \in \mathbb{Q}_{>0}$, $\Gamma \in \mathbb{Q}_{>0}$, $B_{\mathrm{coeff}} \ge 1$, and $M := 2d + 2$. Let $x_r := \frac{r}{M - 1}\Delta \in \mathbb{Q}$ ($r = 0, \dots, M - 1$) be $M$ equally spaced rational points on $[0, \Delta]$. Suppose $q(t) = \sum_{j=0}^d c_j t^j \in \mathbb{R}[t]$ is an unknown real polynomial with $|c_j| \le B_{\mathrm{coeff}}$ for all $j$, and we are given rational noisy values $(x_r, y_r)_{r=0}^{M-1} \subset \mathbb{Q}^2$ (of bit-length $\mathrm{poly}(d, \log(B_{\mathrm{coeff}}/\varepsilon'), \log(1/\Delta), \log(1/\Gamma))$) such that
$$N_{\mathrm{bad}} := \#\{r \in \{0, \dots, M-1\} : |y_r - q(x_r)| > \varepsilon'\} < \frac{M}{4}.$$
Suppose further that $q(1) = \Gamma \cdot N$ for an unknown integer $N \in \{0, 1, \dots, N_{\max}\}$, and that
$$\frac{5}{2}\,\varepsilon' \left(\frac{6e}{\Delta}\right)^d < \frac{\Gamma}{2}.$$
Then there is a deterministic $\mathrm{P}^{\mathrm{NP}}$ algorithm (running in time $\mathrm{poly}(d, \log(B_{\mathrm{coeff}}/\varepsilon'), \log(1/\Delta), \log N_{\max}, \log(1/\Gamma))$) that recovers the exact integer $N$ for every outlier count $N_{\mathrm{bad}} \in \{0, 1, \dots, \lceil M/4 \rceil - 1\}$ permitted by the hypothesis.

**Proof.** Set $T_{\mathrm{agree}} := \lfloor \frac{3M}{4} \rfloor + 1$. Note the exact integer identity $M - \lceil M/4 \rceil = \lfloor 3M/4 \rfloor$, so the outlier hypothesis $N_{\mathrm{bad}} < M/4$ (equivalently $N_{\mathrm{bad}} \le \lceil M/4 \rceil - 1$) is equivalent to the good-point set $G := \{r \in \{0, \dots, M-1\} : |y_r - q(x_r)| \le \varepsilon'\}$ having cardinality
$$|G| = M - N_{\mathrm{bad}} \ge M - \left(\left\lceil \frac{M}{4} \right\rceil - 1\right) = \left\lfloor \frac{3M}{4} \right\rfloor + 1 = T_{\mathrm{agree}}.$$
(In particular, when $d$ is even so $M = 2d + 2 = 4q + 2$—which holds in both Theorem 1 ($d = 8n$) and Theorem 2 ($d = 2n$)—the maximum permitted outlier count is $N_{\mathrm{bad}} = q$, leaving $|G| = 3q + 2 = \lfloor 3M/4 \rfloor + 1$ good points.)

Let $L_0 := \lceil \log_2(2(d+1)/\varepsilon') \rceil$ and $\varepsilon_0 := 2^{-L_0} \le \frac{\varepsilon'}{2(d+1)}$. Rounding each coefficient $c_j$ of $q$ to the nearest integer multiple of $\varepsilon_0$ produces a dyadic-rational polynomial $\tilde{q}(t) = \sum_{j=0}^d \tilde{c}_j t^j$ whose coefficients have bit-length at most $L := \lceil \log_2(B_{\mathrm{coeff}} + 1) \rceil + L_0 + 2 = O(\log(d B_{\mathrm{coeff}} / \varepsilon'))$ and which satisfies $|\tilde{q}(t) - q(t)| \le (d+1)\varepsilon_0 \le \frac{\varepsilon'}{2}$ for all $t \in [0, 1]$. Consequently, for every $r \in G$, $|\tilde{q}(x_r) - y_r| \le |\tilde{q}(x_r) - q(x_r)| + |q(x_r) - y_r| \le \frac{3}{2}\varepsilon'$, so $\tilde{q}$ agrees with at least $|G| \ge \lfloor \frac{3M}{4} \rfloor + 1$ points $(x_r, y_r)$ to within $\frac{3}{2}\varepsilon'$ for every permitted outlier count $N_{\mathrm{bad}} \le \lceil M/4 \rceil - 1$.

Conversely, let $P(t) = \sum_{j=0}^d \hat{c}_j t^j \in \mathbb{Q}[t]$ be *any* degree-$d$ rational polynomial (with coefficients of bit-length at most $L$) whose agreement set $A(P) := \{r \in \{0, \dots, M-1\} : |P(x_r) - y_r| \le \frac{3}{2}\varepsilon'\}$ satisfies $|A(P)| \ge \lfloor \frac{3M}{4} \rfloor + 1$. Because $\lfloor \frac{3M}{4} \rfloor + 1 > \frac{3M}{4}$, the overlap $G \cap A(P)$ has cardinality
$$|G \cap A(P)| \ge |G| + |A(P)| - M \ge 2\left(\left\lfloor \frac{3M}{4} \right\rfloor + 1\right) - M > \frac{3M}{2} - M = \frac{M}{2} = d + 1,$$
so $|G \cap A(P)| \ge d + 2 \ge d + 1$. Choosing any $d + 1$ grid points $t_0 < \dots < t_d$ from $\{x_r : r \in G \cap A(P)\}$, their pairwise separation is at least $\delta_{\mathrm{sep}} = \frac{\Delta}{M - 1} = \frac{\Delta}{2d + 1}$, and on each $t_j$ we have $|P(t_j) - q(t_j)| \le |P(t_j) - y_{r_j}| + |y_{r_j} - q(t_j)| \le \frac{5}{2}\varepsilon'$. Applying Lemma 1 to $p = P - q$ gives
$$|P(1) - q(1)| \le \frac{5}{2}\varepsilon' \left(\frac{2e(2d + 1)}{d\,\Delta}\right)^d \le \frac{5}{2}\varepsilon' \left(\frac{6e}{\Delta}\right)^d < \frac{\Gamma}{2},$$
using $\frac{2d+1}{d} \le 3$ for all $d \ge 1$.

Now consider, for every candidate integer $v \in \{0, \dots, N_{\max}\}$, the $\mathrm{NP}$ decision query:
> *"Does there exist a rational degree-$d$ polynomial $P$ (with coefficients of bit-length at most $L$) agreeing with at least $\lfloor \frac{3M}{4} \rfloor + 1$ points $(x_r, y_r)$ to within $\frac{3}{2}\varepsilon'$ and satisfying $P(1) \ge \Gamma(v - \frac{1}{2})$?"*

Because $x_r, y_r, \varepsilon', \Gamma$ and the coefficients of $P$ are all rationals of polynomial bit-length, the $\mathrm{NP}$ verifier checks all inequalities in exact polynomial-time rational arithmetic.
- If $v \le N$, the witness $P = \tilde{q}$ satisfies the agreement count $|A(\tilde{q})| \ge |G| \ge \lfloor \frac{3M}{4} \rfloor + 1$ and $\tilde{q}(1) \ge q(1) - \frac{\varepsilon'}{2} > \Gamma N - \frac{\Gamma}{2} \ge \Gamma(v - \frac{1}{2})$ (since $\frac{\varepsilon'}{2} < \frac{5}{2}\varepsilon'(6e/\Delta)^d < \frac{\Gamma}{2}$), so the query evaluates to YES.
- If $v \ge N + 1$, every polynomial $P$ with $|A(P)| \ge \lfloor \frac{3M}{4} \rfloor + 1$ satisfies $P(1) < q(1) + \frac{\Gamma}{2} = \Gamma(N + \frac{1}{2}) \le \Gamma(v - \frac{1}{2})$, so the query evaluates to NO.

Thus the answer is monotone in $v$ with unique transition at $v = N$, and binary search over $v \in \{0, \dots, N_{\max}\}$ recovers $N$ exactly in $\lceil \log_2(N_{\max} + 1) \rceil$ queries to $\mathrm{NP}$ for every outlier count $N_{\mathrm{bad}} < M/4$. $\square$

### Lemma 2B (Rounding-Boundary Coupling & TVD for Finite-Bit Queries)
Let $m \ge 2$, $b \ge 1$, and $\tau > 0$. Let $U \sim \mathrm{Haar}(U(m))$, let $U_{\mathrm{ideal}} \in U(m)$ be any random unitary matrix with $\mathrm{TV}(U_{\mathrm{ideal}}, U) \le \eta_{\mathrm{path}}$, and let $\widetilde{U} \in \mathbb{C}^{m \times m}$ be a computed approximation coupled to $U_{\mathrm{ideal}}$ such that $\Pr[\|\widetilde{U} - U_{\mathrm{ideal}}\|_{\max} > \tau] \le \zeta_1$. Then:
1. The probability that any real or imaginary entry of $U \sim \mathrm{Haar}(U(m))$ lies within distance $\tau$ of a $b$-bit rounding boundary $\mathbb{Z}\cdot 2^{-b} + 2^{-b-1}$ satisfies
   $$\Pr_{U \sim \mathrm{Haar}(U(m))}\!\big[U \in \mathcal{N}_\tau(\mathcal{H}_b)\big] \le 8 m^{5/2} 2^b \tau.$$
2. Consequently, the total variation distance between the computed rounded query $\mathrm{round}_b(\widetilde{U})$ and the ideal rounded query $\mathrm{round}_b(U_{\mathrm{ideal}})$ satisfies
   $$\mathrm{TV}\!\big(\mathrm{round}_b(\widetilde{U}),\, \mathrm{round}_b(U_{\mathrm{ideal}})\big) \le \Pr\!\big[\mathrm{round}_b(\widetilde{U}) \neq \mathrm{round}_b(U_{\mathrm{ideal}})\big] \le \zeta_1 + 8 m^{5/2} 2^b \tau + \eta_{\mathrm{path}},$$
   and hence by the triangle and data-processing inequalities,
   $$\mathrm{TV}\!\big(\mathrm{round}_b(\widetilde{U}),\, \mathrm{round}_b(U)\big) \le 2\eta_{\mathrm{path}} + \zeta_1 + 8 m^{5/2} 2^b \tau.$$
3. If in addition the law of $U_{\mathrm{ideal}}$ has density everywhere bounded by $C_{\mathrm{dens}}$ times the Haar measure on $U(m)$ (as in Theorem 2A with $C_{\mathrm{dens}} = \gamma^{-1} \le 2$), then the tighter rounding-mismatch and TVD bounds hold:
   $$\mathrm{TV}\!\big(\mathrm{round}_b(\widetilde{U}),\, \mathrm{round}_b(U_{\mathrm{ideal}})\big) \le \Pr\!\big[\mathrm{round}_b(\widetilde{U}) \neq \mathrm{round}_b(U_{\mathrm{ideal}})\big] \le \zeta_1 + 8 C_{\mathrm{dens}}\, m^{5/2} 2^b \tau,$$
   $$\mathrm{TV}\!\big(\mathrm{round}_b(\widetilde{U}),\, \mathrm{round}_b(U)\big) \le \eta_{\mathrm{path}} + \zeta_1 + 8 C_{\mathrm{dens}}\, m^{5/2} 2^b \tau.$$

**Proof.** Every column of $U \sim \mathrm{Haar}(U(m))$ is uniformly distributed on the real unit sphere $S^{2m - 1} \subset \mathbb{R}^{2m}$, so each individual real or imaginary entry $x \in [-1, 1]$ has exact marginal probability density
$$f_m(x) = \frac{\Gamma(m)}{\sqrt{\pi}\,\Gamma(m - \tfrac{1}{2})}(1 - x^2)^{m - 3/2} \le \frac{\Gamma(m)}{\sqrt{\pi}\,\Gamma(m - \tfrac{1}{2})} \le \sqrt{m} \qquad (\forall\, m \ge 2)$$
(since by Gautschi's inequality $\Gamma(m)/\Gamma(m - \tfrac{1}{2}) \le \sqrt{m}$ and $\sqrt{\pi} > 1$). Inside $[-1, 1]$ there are at most $2^{b + 1}$ half-grid rounding boundaries $\mathbb{Z}\cdot 2^{-b} + 2^{-b-1}$, whose $\tau$-neighborhoods have total Lebesgue measure at most $2^{b+1}\cdot 2\tau = 2^{b+2}\tau$. Integrating $f_m(x) \le \sqrt{m}$ over this set and taking a union bound over all $2m^2$ real and imaginary entries of $U$ gives $\Pr[U \in \mathcal{N}_\tau(\mathcal{H}_b)] \le 2 m^2 \cdot \sqrt{m} \cdot 2^{b+2}\tau = 8 m^{5/2} 2^b \tau$, proving (1).

Whenever $\|\widetilde{U} - U_{\mathrm{ideal}}\|_{\max} \le \tau$ and $U_{\mathrm{ideal}} \notin \mathcal{N}_\tau(\mathcal{H}_b)$, every real and imaginary entry of $\widetilde{U}$ falls in the exact same $b$-bit rounding cell as the corresponding entry of $U_{\mathrm{ideal}}$, so $\mathrm{round}_b(\widetilde{U}) = \mathrm{round}_b(U_{\mathrm{ideal}})$. By definition of total variation distance, $\Pr[U_{\mathrm{ideal}} \in \mathcal{N}_\tau(\mathcal{H}_b)] \le \Pr[U \in \mathcal{N}_\tau(\mathcal{H}_b)] + \mathrm{TV}(U_{\mathrm{ideal}}, U) \le 8 m^{5/2} 2^b \tau + \eta_{\mathrm{path}}$, yielding the first inequality of (2). The second follows by adding $\mathrm{TV}(\mathrm{round}_b(U_{\mathrm{ideal}}), \mathrm{round}_b(U)) \le \mathrm{TV}(U_{\mathrm{ideal}}, U) \le \eta_{\mathrm{path}}$. Under the density ratio hypothesis of (3), $\Pr[U_{\mathrm{ideal}} \in \mathcal{N}_\tau(\mathcal{H}_b)] \le C_{\mathrm{dens}}\Pr[U \in \mathcal{N}_\tau(\mathcal{H}_b)] \le 8 C_{\mathrm{dens}} m^{5/2} 2^b \tau$, giving (3). $\square$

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

**Proof.** Let $\mathcal{O}$ be a finite-bit oracle ($\mathcal{O}_{\mathrm{unit}}$ or $\mathcal{O}_{\mathrm{sub}}$) with precision $b = b(n) \ge \lceil \log_2(1/\varepsilon) + 2 n \log_2 n + 10 \rceil = \mathrm{poly}(n)$, additive error $\varepsilon$, and failure probability $\delta \le \frac{1}{128}$. Given a worst-case binary matrix $X \in \{0, 1\}^{k \times k}$ (whose permanent $\mathrm{Per}(X) \in \{0, \dots, k!\}$ is `#P`-hard by Valiant's theorem), set $n := \lceil k / \eta_0 \rceil = \Theta_{\eta_0}(k)$ and $m := \lceil \alpha n \rceil$. (Pad $X$ with $I_{\lfloor \eta_0 n \rfloor - k}$ if needed so its dimension is $k' = \lfloor \eta_0 n \rfloor$ without changing $\mathrm{Per}(X)$.)

In one trial of the $\mathrm{BPP}^{\mathrm{NP}^{\mathcal{O}}}$ reduction, set the internal working precision
$$b_{\mathrm{work}} := b + 12 n + \lceil 4 \log_2 m \rceil + \lceil 2 \log_2(2 b + 24 n + 64) \rceil + 36 = \mathrm{poly}(n, b)$$
(with unit roundoff $u := 2^{-b_{\mathrm{work}}}$):
1. **Sampling $S \sim \mathcal{U}_{m,n}$:** Sample $S \sim \mathcal{U}_{m,n}$ in polynomial time via exact binomial sequential sampling using exact integers of bit-length $O(m + n)$ (failure probability $\le 2^{-2n}$ if rejection-sampling uniform integers is capped at $O(n)$ draws per mode). Call $S$ *combinatorially good* if $n_1(S) \ge k'$ and $n_2(S) \ge k'$, and *oracle-good* if
   $$p_{\mathrm{fail}}(S) := \Pr_{U \sim \mathrm{Haar}(U(m))}\!\Big[\big|\mathcal{O}\big(\mathrm{round}_b(U), S\big) - |\mathrm{Per}(U_S)|^2\big| > \varepsilon\Big] \le \frac{1}{32}$$
   (with $\mathcal{O}_{\mathrm{sub}}(\mathrm{round}_b(U_S))$ in the submatrix formulation). By Lemma 3, $\Pr_S[S \text{ not combinatorially good}] \le e^{-\Omega_{\alpha,\eta_0}(n)} \le \frac{1}{32}$ for sufficiently large $n$. By Markov's inequality, $\Pr_S[p_{\mathrm{fail}}(S) > \frac{1}{32}] \le 32\delta \le \frac{1}{4}$. Thus $S$ is both combinatorially good and oracle-good with probability at least $1 - \frac{1}{4} - \frac{1}{32} = \frac{23}{32}$.
2. **Polynomial-time computation of $\widetilde{V}$ and exact rational $\Gamma(S, k')$:** Compute the approximation $\widetilde{V}$ to the exact unitary $V \in U(m)$ of Lemma 4 in $\mathrm{poly}(n, b_{\mathrm{work}})$ time by truncating the binomial series for $R = \sqrt{I_{k'} - \tilde{X}\tilde{X}^\dagger}$ and $Q = \sqrt{I_{k'} - \tilde{X}^\dagger \tilde{X}}$ at $T = \lceil b_{\mathrm{work}}/2 \rceil + 10$ terms (since $\|\tilde{X}\tilde{X}^\dagger\|_{\mathrm{op}} \le 1/4$, the truncation tail is $\le \sum_{j > T} 4^{-j} < 2^{-b_{\mathrm{work}} - 20}$ and accumulated rounding across the $T$ powers is $\le 8 T k'^2 u$) and evaluating the DFT entries to $b_{\mathrm{work}}$ bits, giving $\|\widetilde{V} - V\|_{\mathrm{op}} \le m^2 b_{\mathrm{work}} 2^{6 - b_{\mathrm{work}}}$. Note that the exact scale factor
   $$\Gamma(S, k') = (2k')^{-2k'} \prod_{i \in D} \frac{(s_i!)^2}{s_i^{s_i}} \in \mathbb{Q}_{>0}$$
   is an **exact rational** of bit-length $O(n \log n)$ satisfying $\Gamma(S, k') \ge (2k')^{-2k'}$.
3. **Polynomial-time generation of $\widetilde{U}(x_r)$ coupled to ideal $U(x_r)$ with $\tau = 2^{-b - 3n}$:**
   - **Haar sampling via Box–Muller complex Ginibre + Householder QR (quantitative guard-bit and failure-probability bounds):** Generate $2 m^2$ independent $b_{\mathrm{work}}$-bit uniform dyadic pairs $(\tilde{u}_{jk}, \tilde{v}_{jk})$, coupled to i.i.d. continuous pairs $(u_{jk}, v_{jk}) \in (0, 1]^2$ with $u_{jk} - \tilde{u}_{jk}, v_{jk} - \tilde{v}_{jk} \in (0, u]$, and clamp $\hat{u}_{jk} := \max(\tilde{u}_{jk}, u)$. Define the Box–Muller tail event $\mathcal{F}_{\mathrm{BM}} := \{\exists (j,k) : u_{jk} < 2^{-3n} \text{ or } u_{jk} > 1 - 2^{-3n}\}$, which satisfies $\Pr[\mathcal{F}_{\mathrm{BM}}] \le 2 m^2 2^{-3n}$. On $\mathcal{F}_{\mathrm{BM}}^c$, every $u_{jk}$ and $\hat{u}_{jk}$ lies in $[2^{-3n-1}, 1 - 2^{-3n-1}]$, where $-\ln x \in [2^{-3n-1}, 3n]$ and $\big|\frac{d}{dx}\sqrt{-\ln x}\big| = (2x\sqrt{-\ln x})^{-1} \le 2^{5n}$. Hence evaluating $G_{jk} = \sqrt{-\ln u_{jk}}\,e^{2\pi i v_{jk}}$ via $(\hat{u}_{jk}, \tilde{v}_{jk})$ at precision $b_{\mathrm{work}}$ produces $\widetilde{G}$ coupled to the exact standard complex Ginibre matrix $G$ ($\|G\|_{\mathrm{op}} \le \|G\|_F \le m\sqrt{3n} \le 2m\sqrt{n}$ deterministically on $\mathcal{F}_{\mathrm{BM}}^c$) with $\|\widetilde{G} - G\|_F \le m 2^{5n + 4 - b_{\mathrm{work}}}$.

     Next, for the smallest singular value of $G$, the $j$-th row $h_j^\dagger$ of $G^{-1}$ has $\|h_j\|_2 = d_j^{-1}$ where $d_j = \operatorname{dist}(g_j, \mathrm{span}\{g_\ell : \ell \neq j\})$ satisfies $d_j^2 \sim \mathrm{Exp}(1)$ (since $g_j \sim \mathcal{CN}(0, I_m)$ is independent of $\{g_\ell : \ell \neq j\}$). Defining $\mathcal{F}_{\mathrm{sig}} := \{\exists j \in [m] : d_j < 2^{-n}\}$, a union bound gives $\Pr[\mathcal{F}_{\mathrm{sig}}] \le m(1 - e^{-2^{-2n}}) \le m 2^{-2n}$, and on $\mathcal{F}_{\mathrm{sig}}^c$ we have $\sigma_{\min}(G) = \|G^{-1}\|_{\mathrm{op}}^{-1} \ge \|G^{-1}\|_F^{-1} \ge m^{-1/2} 2^{-n}$.

     Run Householder QR (enforcing positive real diagonal on the triangular factor) on $\widetilde{G}$ at precision $b_{\mathrm{work}}$ to obtain $\widetilde{U}_0$. By backward stability of Householder QR, there exist an exact unitary $\widehat{Q} \in U(m)$ and a perturbation $\Delta G$ with $\|\Delta G\|_F \le 20 m^2 u \|\widetilde{G}\|_F$ and $\|\widetilde{U}_0 - \widehat{Q}\|_F \le 20 m^2 u$ such that $G' := \widetilde{G} + \Delta G = \widehat{Q}\widetilde{R}$ has positive diagonal in $\widetilde{R}$. Letting $G = U_0 R$ be the exact QR factorization with positive diagonal ($U_0 \sim \mathrm{Haar}(U(m))$), set $E_G := G' - G$ and $F := U_0^\dagger E_G R^{-1}$. On $(\mathcal{F}_{\mathrm{BM}} \cup \mathcal{F}_{\mathrm{sig}})^c$, $\|E_G\|_F \le m 2^{5n + 5 - b_{\mathrm{work}}}$ and $\|F\|_F \le \|E_G\|_F / \sigma_{\min}(G) \le m^{3/2} 2^{6n + 5 - b_{\mathrm{work}}} \le \frac{1}{24}$. Let $R_F := \widetilde{R} R^{-1}$ (upper triangular with positive diagonal) and $H_F := F + F^\dagger + F^\dagger F$ (Hermitian with $\|H_F\|_F \le 3\|F\|_F \le \frac{1}{8}$), so $R_F^\dagger R_F = I_m + H_F$. On the closed ball $\mathcal{B} := \{X \text{ upper triangular} : \|X\|_F \le 2\|H_F\|_F\}$, the map $\Phi(X) := \operatorname{up}(H_F - X^\dagger X)$ (where $\operatorname{up}(M)$ retains the strictly upper triangle of $M$ and halves its diagonal, so $\operatorname{up}(M) + \operatorname{up}(M)^\dagger = M$ and $\|\operatorname{up}(M)\|_F \le \|M\|_F$) maps $\mathcal{B}$ into itself and is a $\frac{1}{2}$-contraction, so its unique fixed point $X^*$ satisfies $(I + X^*)^\dagger(I + X^*) = I + H_F$ with real positive diagonal $1 + X^*_{jj} \ge \frac{3}{4}$. By uniqueness of Cholesky factorization, $R_F = I + X^*$, giving $\|R_F - I\|_F \le 6\|F\|_F$, $\|R_F^{-1} - I\|_F \le 12\|F\|_F$, and $\|\widehat{Q} - U_0\|_F = \|(I + F)R_F^{-1} - I\|_F \le 14\|F\|_F$. Adding $\|\widetilde{U}_0 - \widehat{Q}\|_F \le 20 m^2 u$ gives
     $$\|\widetilde{U}_0 - U_0\|_{\mathrm{op}} \le \|\widetilde{U}_0 - U_0\|_F \le m^2 2^{6n + 10 - b_{\mathrm{work}}}.$$

   - **Approximate eigendecomposition via symmetrized Cayley transform (no exact-unitarity assumption):** Form $\widetilde{W} := \operatorname{fl}(\widetilde{U}_0^\dagger \widetilde{V})$ directly in precision $b_{\mathrm{work}}$ (we do **not** apply Newton–Schulz projection, since for an input of the form $x W$ with $W \in U(m)$ and $0 < x < 1$, one exact Newton–Schulz step leaves a strictly positive unitarity defect $1 - \frac{1}{2}x(3 - x^2) = \frac{1}{2}(1 - x)^2(x + 2) > 0$, so finitely many iterations never yield an exact unitary). Then
     $$\varepsilon_W := \|\widetilde{W} - W\|_{\mathrm{op}} \le \|\widetilde{U}_0 - U_0\|_{\mathrm{op}} + \|\widetilde{V} - V\|_{\mathrm{op}} + \|\widetilde{U}_0 - U_0\|_{\mathrm{op}}\|\widetilde{V} - V\|_{\mathrm{op}} + m^2 2^{4 - b_{\mathrm{work}}} \le 4 m^2 b_{\mathrm{work}} 2^{6n + 10 - b_{\mathrm{work}}}.$$
     By Lemma 6(2) at $\delta_{\mathrm{eig}} := 2^{-n}$, the ideal unitary $W = U_0^\dagger V \sim \mathrm{Haar}(U(m))$ satisfies $\theta(W) \in \Omega_{2^{-n}}$ outside an event $\mathcal{F}_{\mathrm{gap}}$ of probability $\Pr[\mathcal{F}_{\mathrm{gap}}] \le \frac{m 2^{-n}}{\pi} + \frac{m^4 2^{-3n}}{72\pi}$. On $\mathcal{F}_{\mathrm{gap}}^c$, every eigenphase of $W$ lies in $(-\pi + 2^{-n}, \pi - 2^{-n})$ with pairwise gap $\ge 2^{-n}$, so $|1 + e^{i\theta_j}| = 2\cos(\theta_j/2) \ge \frac{2}{\pi} 2^{-n}$ and $\|(I + W)^{-1}\|_{\mathrm{op}} \le \frac{\pi}{2} 2^n \le 2^{n+1}$. Therefore the exact Cayley transform $A_{\mathrm{exact}} := i(I - W)(I + W)^{-1}$ is **exact Hermitian**, shares the exact eigenvectors of $W$, and has simple real eigenvalues $\lambda_j = \tan(\theta_j/2) \in [-2^{n+1}, 2^{n+1}]$ with pairwise gap $\Delta_\lambda := \min_{j \neq k}|\lambda_j - \lambda_k| \ge \frac{1}{2}\min_{j \neq k}|\theta_j - \theta_k| \ge 2^{-n-1}$ (since $\frac{d}{du}\tan u = \sec^2 u \ge 1$).

     Compute $C := \operatorname{fl}\!\big(i(I - \widetilde{W})(I + \widetilde{W})^{-1}\big)$ by Householder QR linear solves at precision $b_{\mathrm{work}}$ and explicitly **symmetrize** to form the **exact Hermitian** matrix
     $$\widetilde{A} := \frac{1}{2}\big(C + C^\dagger\big).$$
     Since $\varepsilon_W \cdot \|(I + W)^{-1}\|_{\mathrm{op}} \le \frac{1}{4}$, Neumann series gives $\|(I + \widetilde{W})^{-1}\|_{\mathrm{op}} \le 2^{n+2}$. Using the exact algebraic identity $i(I - \widetilde{W})(I + \widetilde{W})^{-1} - i(I - W)(I + W)^{-1} = 2i(I + \widetilde{W})^{-1}(W - \widetilde{W})(I + W)^{-1}$, backward stability of the QR linear solve ($\kappa(I + \widetilde{W}) \le 3 \cdot 2^{n+2}$), and the fact that symmetrizing around the exact Hermitian $A_{\mathrm{exact}}$ cannot increase operator-norm error ($\|\frac{1}{2}(E + E^\dagger)\|_{\mathrm{op}} \le \|E\|_{\mathrm{op}}$), we obtain
     $$\varepsilon_A := \|\widetilde{A} - A_{\mathrm{exact}}\|_{\mathrm{op}} \le \|C - A_{\mathrm{exact}}\|_{\mathrm{op}} \le 2^{2n + 4}\varepsilon_W + m^3 2^{2n + 10 - b_{\mathrm{work}}} \le m^3 b_{\mathrm{work}} 2^{8n + 17 - b_{\mathrm{work}}}.$$
     Now apply a deterministic polynomial-time Hermitian eigensolver (Householder tridiagonalization, Sturm-sequence bisection, and inverse iteration with reorthogonalization at precision $b_{\mathrm{work}}$) to the exact Hermitian matrix $\widetilde{A}$, producing approximate eigenvalues $\tilde{\lambda}_1 < \dots < \tilde{\lambda}_m$ and unit vectors $\tilde{q}_{0,1}, \dots, \tilde{q}_{0,m}$. Let $(\hat{\lambda}_j, \hat{q}_j)$ be the exact eigenpairs of $\widetilde{A}$ (with $\hat{q}_j$ phase-aligned so $\langle q_{0,j}, \hat{q}_j \rangle \ge 0$). Since $2\varepsilon_A \le \frac{1}{4}\Delta_\lambda$, Weyl's inequality gives $|\tilde{\lambda}_j - \lambda_j| \le \varepsilon_A + m^2 2^{n+10-b_{\mathrm{work}}} \le 2\varepsilon_A$, so $\tilde{\theta}_j := 2\arctan(\tilde{\lambda}_j)$ (evaluated to $b_{\mathrm{work}}$ bits) satisfies $|\tilde{\theta}_j - \theta_j| \le 4\varepsilon_A + 2^{2-b_{\mathrm{work}}} \le 5\varepsilon_A$ (as $|\frac{d}{d\lambda}(2\arctan\lambda)| \le 2$). By the Davis–Kahan $\sin\Theta$ theorem applied to 1D eigenspaces with spectral gap $\ge \Delta_\lambda / 2 \ge 2^{-n-2}$, $\|\hat{q}_j - q_{0,j}\|_2 \le \frac{\sqrt{2}\,\varepsilon_A}{\Delta_\lambda/2} \le 2^{n+3}\varepsilon_A$; likewise, the solver residual $\|\widetilde{A}\tilde{q}_{0,j} - \tilde{\lambda}_j\tilde{q}_{0,j}\|_2 \le m^2 2^{n+10-b_{\mathrm{work}}}$ aligns $\tilde{q}_{0,j}$ (up to a deterministic phase $e^{i\alpha_j}$) with $\hat{q}_j$ to within $2^{n+3}\varepsilon_A$. Multiplying each $\tilde{q}_{0,j}$ by an independent $b_{\mathrm{work}}$-bit uniform dyadic phase $e^{i\tilde{\phi}_j}$ coupled to the Haar-uniform ideal phase $e^{i(\phi_j - \alpha_j)}$ gives $\widetilde{Q}$ coupled to $Q$ with
     $$\|\widetilde{Q} - Q\|_F \le \sqrt{m}\big(2^{n+4}\varepsilon_A + 8 \cdot 2^{-b_{\mathrm{work}}}\big) \le m^{7/2} b_{\mathrm{work}} 2^{9n + 22 - b_{\mathrm{work}}}.$$
     By Lemma 5, $\|\tilde{H}_a(\tilde{\theta}) - \tilde{H}_a(\theta)\|_{\mathrm{op}} \le \sum_{\ell=1}^m |\tilde{\theta}_\ell - \theta_\ell| \le 5 m \varepsilon_A$, so $\widetilde{H}_a := \operatorname{fl}(\widetilde{Q}\tilde{H}_a(\tilde{\theta})\widetilde{Q}^\dagger)$ satisfies $\|\widetilde{H}_a - H_a\|_{\mathrm{op}} \le 4 m^{7/2} b_{\mathrm{work}} 2^{9n + 22 - b_{\mathrm{work}}}$, and hence $\widetilde{G}_a(x_r) := \operatorname{fl}\!\big(((1-x_r)I_m + i x_r \widetilde{H}_a)/\sqrt{(1-x_r)^2 + x_r^2}\big)$ satisfies $\|\widetilde{G}_a(x_r) - G_a(x_r)\|_{\mathrm{op}} \le 6 m^{7/2} b_{\mathrm{work}} 2^{9n + 22 - b_{\mathrm{work}}}$. Telescoping the 5-factor product $\widetilde{U}(x_r) = \operatorname{fl}(\widetilde{U}_0 \widetilde{G}_1(x_r)\widetilde{G}_2(x_r)\widetilde{G}_3(x_r)\widetilde{G}_4(x_r))$ yields, for our explicit $b_{\mathrm{work}}$,
     $$\max_{0 \le r < M} \|\widetilde{U}(x_r) - U(x_r)\|_{\max} \le \max_{0 \le r < M} \|\widetilde{U}(x_r) - U(x_r)\|_{\mathrm{op}} \le m^4 b_{\mathrm{work}} 2^{9n + 28 - b_{\mathrm{work}}} \le 2^{-b - 3n} =: \tau$$
     outside the combined conditioning failure event $\mathcal{F}_{\mathrm{cond}} := \mathcal{F}_{\mathrm{BM}} \cup \mathcal{F}_{\mathrm{sig}} \cup \mathcal{F}_{\mathrm{gap}}$, whose total probability satisfies
     $$\zeta_1 := \Pr[\mathcal{F}_{\mathrm{cond}}] \le 2 m^2 2^{-3n} + m 2^{-2n} + \frac{m 2^{-n}}{\pi} + \frac{m^4 2^{-3n}}{72\pi} \le m 2^{-n}$$
     for all sufficiently large $n$.
4. **Rational grid points, ideal unrounded oracle-success event, rounding-mismatch coupling, and dyadic interpolation tolerance:**
   Set $d := 8n$, $M := 2d + 2 = 16n + 2$, $\eta_{\mathrm{path}} := \frac{1}{96}$, and the **exact rational** step bound
   $$\Delta := \frac{1}{1600 \cdot 96^2 \cdot \lceil m^{10/3} \rceil} \in \mathbb{Q} \qquad \Big(\Delta \le \Delta(m, \tfrac{1}{96})\Big).$$
   Then the grid points $x_r := \frac{r}{M - 1}\Delta \in \mathbb{Q}$ ($r = 0, \dots, M - 1$) are exact rationals of bit-length $O(\log n)$. By Theorem 1A, $\mathrm{TV}(U(x_r), \mathrm{Haar}(U(m))) \le \eta_{\mathrm{path}} = \frac{1}{96}$ for every $r$.

   Query $\hat{z}_r := \mathcal{O}_{\mathrm{unit}}(\mathrm{round}_b(\widetilde{U}(x_r)), S)$ (or $\mathcal{O}_{\mathrm{sub}}(\mathrm{round}_b(\widetilde{U}(x_r)_S))$), clamp $\hat{z}_r$ to $[0, (n!)^2 + 1]$, multiply by the exact rational factor $w_r := ((1 - x_r)^2 + x_r^2)^{4n} \in (0, 1] \cap \mathbb{Q}$, and round to the nearest integer multiple of $\varepsilon_{\mathrm{rnd}} := 2^{-\lceil \log_2(8/\varepsilon) \rceil} \le \varepsilon / 8$ to obtain rational data $y_r \in \mathbb{Q}$ of bit-length $O(\log(n!/\varepsilon)) = \mathrm{poly}(n)$. Set the dyadic-rational interpolation tolerance
   $$\varepsilon' := 2^{-\lfloor \log_2(1/(2\varepsilon)) \rfloor} \in [2\varepsilon,\, 4\varepsilon) \cap \mathbb{Q}$$
   (since $k := \lfloor \log_2(1/(2\varepsilon)) \rfloor$ satisfies $k \le \log_2(1/(2\varepsilon)) < k + 1$, hence $2\varepsilon \le 2^{-k} < 4\varepsilon$).

   For each $r \in \{0, \dots, M - 1\}$, decompose failure into two events on the coupled space of $(U(x_r), \widetilde{U}(x_r))$:
   - the **ideal unrounded oracle-failure event** $B_{\mathrm{ideal}}(r) := \big\{|\mathcal{O}(\mathrm{round}_b(U(x_r)), S) - |\mathrm{Per}(U(x_r)_S)|^2| > \varepsilon\big\}$ (with $\mathcal{O}_{\mathrm{sub}}(\mathrm{round}_b(U(x_r)_S))$ in the submatrix formulation), which depends only on the ideal unrounded unitary $U(x_r)$ (and the oracle's independent coins, if any), so
     $$\Pr\big[B_{\mathrm{ideal}}(r)\big] \le p_{\mathrm{fail}}(S) + \mathrm{TV}\!\big(U(x_r),\, \mathrm{Haar}(U(m))\big) \le p_{\mathrm{fail}}(S) + \eta_{\mathrm{path}};$$
   - the **rounding-mismatch event** $B_{\mathrm{mis}}(r) := \big\{\mathrm{round}_b(\widetilde{U}(x_r)) \neq \mathrm{round}_b(U(x_r))\big\}$, which by Lemma 2B(2) (with $\tau = 2^{-b - 3n}$ and $\zeta_1 \le m 2^{-n}$) satisfies
     $$\Pr\big[B_{\mathrm{mis}}(r)\big] \le \zeta_1 + 8 m^{5/2} 2^b \tau + \eta_{\mathrm{path}} \le \frac{1}{96} + m 2^{-n} + 8 m^{5/2} 2^{-3n}.$$
   On the complement $B_{\mathrm{ideal}}(r)^c \cap B_{\mathrm{mis}}(r)^c$, the oracle receives the exact ideal bit-string $\mathrm{round}_b(\widetilde{U}(x_r)) = \mathrm{round}_b(U(x_r))$ (and identically $\mathrm{round}_b(\widetilde{U}(x_r)_S) = (\mathrm{round}_b(\widetilde{U}(x_r)))_S = \mathrm{round}_b(U(x_r)_S)$), so $|\hat{z}_r - |\mathrm{Per}(U(x_r)_S)|^2| \le \varepsilon$ (or $\le \frac{9}{8}\varepsilon$ under the rounded-permanent convention via Eq. (1.1)). Clamping to $[0, (n!)^2 + 1]$ cannot increase the error, multiplying by $w_r \in (0, 1]$ preserves it, and rounding to $\varepsilon_{\mathrm{rnd}} \le \varepsilon / 8$ adds at most $\frac{1}{2}\varepsilon_{\mathrm{rnd}} \le \varepsilon/16$, yielding $|y_r - q(x_r)| \le \frac{5}{4}\varepsilon < 2\varepsilon \le \varepsilon'$.
5. **Recovery probability and precision:** Conditioned on a combinatorially good and oracle-good $S$ ($p_{\mathrm{fail}}(S) \le \frac{1}{32}$), a union bound over $B_{\mathrm{ideal}}(r)$ and $B_{\mathrm{mis}}(r)$ gives, for every $r \in \{0, \dots, M - 1\}$,
   $$\Pr\big[|y_r - q(x_r)| > \varepsilon'\big] \le \Pr[B_{\mathrm{ideal}}(r)] + \Pr[B_{\mathrm{mis}}(r)] \le p_{\mathrm{fail}}(S) + 2\eta_{\mathrm{path}} + \zeta_1 + 8 m^{5/2} 2^b \tau \le \frac{1}{32} + \frac{2}{96} + m 2^{-n} + 8 m^{5/2} 2^{-3n} \le \frac{1}{16}$$
   for all sufficiently large $n$. By linearity of expectation over $r = 0, \dots, M - 1$ (requiring no independence across $r$), the expected outlier count $N_{\mathrm{bad}} := \#\{r : |y_r - q(x_r)| > \varepsilon'\}$ satisfies $\mathbb{E}[N_{\mathrm{bad}}] \le M/16$, so Markov's inequality gives $\Pr[N_{\mathrm{bad}} \ge M/4] \le \frac{1}{4}$.
6. **Robust Berlekamp–Welch recovery:** When $N_{\mathrm{bad}} < M/4$, Lemma 2 (with agreement threshold $\lfloor 3M/4 \rfloor + 1 = 12n + 2$, covering every permitted outlier count $0 \le N_{\mathrm{bad}} \le 4n$) recovers the exact integer $N = \mathrm{Per}(X)^2$ provided
   $$\frac{5}{2}\,\varepsilon' \left(\frac{6e}{\Delta}\right)^{8n} < \frac{\Gamma(S, k')}{2}.$$
   Since $\varepsilon' < 4\varepsilon$ (so $\frac{5}{2}\varepsilon' < 10\varepsilon$), $(6e/\Delta)^{8n} = (6e \cdot 1600 \cdot 96^2 \lceil m^{10/3} \rceil)^{8n} = \exp(\frac{80}{3} n \log n + O_\alpha(n))$, and $\Gamma(S, k')^{-1} \le (2k')^{2k'} = \exp(2\eta_0 n \log n + O_{\eta_0}(n))$, this inequality holds for $\varepsilon = \exp(-(\frac{80}{3} + 2\eta_0) n \log n - C_{\alpha, \eta_0} n)$ with an explicit constant $C_{\alpha, \eta_0}$ (preserving the exact leading exponent $\frac{643}{24}$ at $\eta_0 = \frac{1}{16}$). Taking the exact integer square root yields $\mathrm{Per}(X)$.

The overall success probability of one trial is at least $\frac{23}{32} \cdot \frac{3}{4} - 2^{-2n} = \frac{69}{128} - 2^{-2n} > \frac{1}{2}$ (and $\ge \frac{3}{4} - o(1)$ when $\delta = 1/\mathrm{poly}(n)$). Repeating $O(n)$ independent trials and taking the majority vote recovers exact $\mathrm{Per}(X)$ with probability $1 - 2^{-\Omega(n)}$. $\square$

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

**Proof.** Given $X_0 \in \{0, 1\}^{r \times r}$, set $n := \lceil r / \eta_0 \rceil$ (padding $X_0$ by identity if needed so $r = \lfloor \eta_0 n \rfloor$) and $m := \lceil \alpha n \rceil$. Define the good outcome set $E := \{S \in \mathcal{S}_{m,n} : r \le c_S \le m - n\}$. By Lemma 8, $\Pr_{S \sim \mathcal{U}_{m,n}}[S \in E] \ge \frac{1}{3}$ for all sufficiently large $n$ when $\alpha = \varphi$, and $\Pr[E] = 1 - e^{-\Omega_\alpha(n)} \ge \frac{32}{33}$ for all sufficiently large $n$ when $\alpha > \varphi$. Sample $S \sim \mathcal{U}_{m,n} \mid E$ in $\mathrm{BPP}$ via rejection sampling capped at $4n$ draws (failure probability $\le (2/3)^{4n} + 4n\cdot 2^{-3n} \le 2^{-2n}$). Conditioned on $S \in E$, the average oracle failure probability is at most $\delta / \Pr[E]$, so by Markov's inequality the conditional probability that $S$ is oracle-good ($p_{\mathrm{fail}}(S) \le \frac{1}{32}$) satisfies
$$\Pr_{S \sim \mathcal{U}_{m,n} \mid E}\!\left[p_{\mathrm{fail}}(S) \le \frac{1}{32}\right] \ge 1 - \frac{32\,\delta}{\Pr[E]}.$$
- When $\alpha > \varphi$ and $\delta \le \frac{1}{128}$, $\Pr[E] \ge \frac{32}{33}$ gives $1 - \frac{32\delta}{\Pr[E]} \ge 1 - \frac{33}{128} = \frac{95}{128}$ (whereas the cruder bound $1 - 96\delta$ would be only $\frac{1}{4}$ at $\delta = \frac{1}{128}$).
- When $\alpha = \varphi$ and $\delta \le \frac{1}{384}$, $\Pr[E] \ge \frac{1}{3}$ gives $1 - \frac{32\delta}{\Pr[E]} \ge 1 - \frac{96}{384} = \frac{3}{4}$.
- When $\delta = 1/\mathrm{poly}(n)$ (either regime), $1 - \frac{32\delta}{\Pr[E]} = 1 - o(1)$.

For such $S \in E$ with $c = c_S$ occupied modes (indexed $1, \dots, c$ without loss of generality), construct the **column-rescaled Bouland–Grier–Brod matrix** $A \in \mathbb{R}^{c \times n}$:
$$A = \begin{pmatrix} \frac{1}{4r} X_0 & 0 & \tilde{Y}_{\mathrm{top}} \\ 0 & \frac{1}{4} I_{c - r} & \tilde{Y}_{\mathrm{bot}} \end{pmatrix},$$
where for each occupied row $i \in \{1, \dots, c\}$ with $s_i \ge 2$, the submatrix $\tilde{Y} \in \mathbb{R}^{c \times (n-c)}$ contains $s_i - 1$ columns equal to $\frac{1}{4\sqrt{s_i - 1}} e_i$. Then:
1. **Operator norm $\le 1/2$:** The first $c$ columns have block-diagonal operator norm $\max\!\left(\frac{\|X_0\|_{\mathrm{op}}}{4r}, \frac{1}{4}\right) \le \frac{1}{4}$, and $\tilde{Y}\tilde{Y}^\dagger = \frac{1}{16}\operatorname{diag}(\mathbf{1}_{s_i \ge 2}) \preceq \frac{1}{16} I_c \implies \|\tilde{Y}\|_{\mathrm{op}} \le \frac{1}{4}$. Hence $\|A\|_{\mathrm{op}} \le \frac{1}{4} + \frac{1}{4} = \frac{1}{2}$.
2. **Exact permanent identity:** By Laplace expansion on the last $n - c$ columns (identical to Bouland et al., Lemma 3) and column multilinearity,
   $$\mathrm{Per}(A_S) = (4r)^{-r}\, 4^{-(c - r)} \left(\prod_{i : s_i \ge 2} \big(4\sqrt{s_i - 1}\big)^{-(s_i - 1)}\right) \mathrm{Per}(X_0) \prod_{i=1}^c s_i!.$$
   Since $\frac{s!}{(s-1)^{(s-1)/2}} = s \cdot \frac{(s-1)!}{(s-1)^{(s-1)/2}} \ge s \ge 2$ for every integer $s \ge 2$, the explicit scale factor $\Gamma_1(S, r)$ in $|\mathrm{Per}(A_S)|^2 = \Gamma_1(S, r)\,\mathrm{Per}(X_0)^2$ satisfies
   $$\Gamma_1(S, r) \ge 4^{-2n} r^{-2r} = \exp\!\left(-2\eta_0 n \log n - O(n)\right).$$

Now set $d := 2n$, $M := 2d + 2 = 4n + 2$, and the **exact rational** step size $\Delta := \frac{1}{128 m n} \in \mathbb{Q}$, with exact rational grid points $t_r := \frac{r}{M - 1}\Delta \in \mathbb{Q}$ ($r = 0, \dots, M - 1$). Note that the squared scale factor
$$\Gamma_1(S, r) = (4r)^{-2r} 4^{-2(c - r)} \left(\prod_{i : s_i \ge 2} \big(16(s_i - 1)\big)^{-(s_i - 1)}\right) \prod_{i=1}^c (s_i!)^2 \in \mathbb{Q}_{>0}$$
is an **exact rational** of bit-length $O(n \log n)$ (all square roots cancel upon squaring!). Let $q(t) := |\mathrm{Per}((U_t)_S)|^2 = |\mathrm{Per}((Z_t)_S)|^2$, an exact real polynomial of degree $d = 2n$ with $q(1) = \Gamma_1(S, r)\,\mathrm{Per}(X_0)^2$ and coefficients bounded by $(n!)^2 2^{2n}$.

*Polynomial-time query generation, quantitative guard bits, and finite-bit recovery:* Fix internal working precision
$$b'_{\mathrm{work}} := b + 11 n + \lceil 24 \log_2(2 m n b) \rceil + 40 = \mathrm{poly}(n, b)$$
where $b \ge \lceil \log_2(1/\varepsilon) + 2 n \log_2 n + 10 \rceil$ (unit roundoff $u' := 2^{-b'_{\mathrm{work}}}$). Sample $\widetilde{U}_0$ coupled to $U_0 \sim \mathrm{Haar}(U(m))$ via Box–Muller + Householder QR exactly as in Theorem 1 (yielding $\|\widetilde{U}_0 - U_0\|_{\mathrm{op}} \le m^2 2^{6n + 10 - b'_{\mathrm{work}}}$ outside an event $\mathcal{F}_0$ of probability $\le 2 m^2 2^{-3n} + m 2^{-2n}$), and extract its $c \times n$ block $\widetilde{Z}_0$ (approximating $Z_0 \sim P_{m,c,n}$). Compute $\widetilde{A}$ to $b'_{\mathrm{work}}$ bits (rational entries and $1/\sqrt{s_i - 1}$ via Newton's method, giving $\|\widetilde{A} - A\|_{\mathrm{op}} \le m 2^{2 - b'_{\mathrm{work}}}$) and form $\widetilde{Z}_{t_r} := \operatorname{fl}((1 - t_r)\widetilde{Z}_0 + t_r \widetilde{A})$, so $\varepsilon_Z := \|\widetilde{Z}_{t_r} - Z_{t_r}\|_{\mathrm{op}} \le 2 m^2 2^{6n + 10 - b'_{\mathrm{work}}}$.
- For the submatrix-input oracle $\mathcal{O}_{\mathrm{sub}}$, we directly query $\mathrm{round}_b((\widetilde{Z}_{t_r})_S)$, already satisfying $\max_r \|(\widetilde{Z}_{t_r})_S - (Z_{t_r})_S\|_{\max} \le \varepsilon_Z \le 2^{-b - 3n} =: \tau$ outside $\mathcal{F}_0$.
- For the unitary-input oracle $\mathcal{O}_{\mathrm{unit}}$, set $\widetilde{U}_{t_0} := \widetilde{U}_0$ at $r = 0$. For each $r \in \{1, \dots, M - 1\}$, since $\|Z_0\|_{\mathrm{op}} < 1$ and $\|A\|_{\mathrm{op}} \le \frac{1}{2}$, we have $\|Z_{t_r}\|_{\mathrm{op}} \le 1 - \frac{t_r}{2}$, so $H_{t_r} := I_n - Z_{t_r}^\dagger Z_{t_r}$ satisfies $\lambda_0 I_n \preceq H_{t_r} \preceq I_n$ with $\lambda_0 := \frac{t_r}{2} \ge \frac{1}{256 m n (4n + 1)} \ge \frac{1}{2048 m n^2}$. Form the **exact Hermitian** matrix $\widetilde{H}_{t_r} := \frac{1}{2}(B + B^\dagger)$ where $B = \operatorname{fl}(I_n - \widetilde{Z}_{t_r}^\dagger \widetilde{Z}_{t_r})$; then $\|\widetilde{H}_{t_r} - H_{t_r}\|_{\mathrm{op}} \le 4\varepsilon_Z \le \frac{\lambda_0}{4}$, so $\widetilde{Y}_{t_r} := I_n - \widetilde{H}_{t_r}$ satisfies $0 \preceq \widetilde{Y}_{t_r} \preceq (1 - \frac{\lambda_0}{2}) I_n$. Compute $\widetilde{S}_{t_r} := \sum_{j=0}^{T} \binom{1/2}{j}(-\widetilde{Y}_{t_r})^j$ via the truncated binomial series with $T := \lceil \frac{2}{\lambda_0} b'_{\mathrm{work}} \ln 2 \rceil = O(m n^2 b'_{\mathrm{work}}) = \mathrm{poly}(n, b'_{\mathrm{work}})$ terms (no matrix inversions or eigengap assumptions required): its truncation error is $\le \frac{2}{\lambda_0} e^{-T\lambda_0/2} \le \frac{2}{\lambda_0} u'$ and its cumulative rounding error across $T$ products of norm $< 1$ is $\le 8 T^2 n^2 u'$. Moreover, by the elementary Hermitian square-root perturbation bound $\|H_1^{1/2} - H_2^{1/2}\|_F \le \|H_1 - H_2\|_F / \sqrt{2\lambda_0}$ for $H_1, H_2 \succeq \frac{\lambda_0}{2} I_n$ (immediate in the eigenbases of $H_1^{1/2}, H_2^{1/2}$ from $H_1 - H_2 = H_1^{1/2}(H_1^{1/2}-H_2^{1/2}) + (H_1^{1/2}-H_2^{1/2})H_2^{1/2}$), we obtain
  $$\|\widetilde{S}_{t_r} - H_{t_r}^{1/2}\|_{\mathrm{op}} \le \frac{\sqrt{n}\,4\varepsilon_Z}{\sqrt{2\lambda_0}} + 16 T^2 n^2 u' \le 256 m^{3/2} n^{3/2}\varepsilon_Z + 16 T^2 n^2 u'.$$
  Complete the $n$-column isometry $V_{1,r} = \binom{Z_{t_r}}{W_{\mathrm{iso},r} H_{t_r}^{1/2}}$ and the remaining $m - n$ columns (Lemma 7) using two independent Box–Muller + Householder QR draws: (i) an $(m - c) \times n$ complex Ginibre draw $G^{(1)}_r$ (since $m - c \ge n$, the column-to-span distance $d_j$ satisfies $d_j^2 \sim \mathrm{Gamma}(m - c - n + 1, 1) \succeq_{\mathrm{st}} \mathrm{Exp}(1)$, so $\sigma_{\min}(G^{(1)}_r) \ge n^{-1/2} 2^{-n}$ outside probability $\le n 2^{-2n}$), and (ii) an $m \times (m - n)$ complex Ginibre draw $G^{(2)}_r$ projected onto $\operatorname{im}(\widetilde{V}_{1,r})^\perp$ via $(I_m - \widetilde{V}_{1,r}\widetilde{V}_{1,r}^\dagger)\widetilde{G}^{(2)}_r$ (whose exact counterpart $(I_m - V_{1,r} V_{1,r}^\dagger)G^{(2)}_r$ is a square $(m-n)\times(m-n)$ complex Ginibre matrix inside $\operatorname{im}(V_{1,r})^\perp$, so its smallest singular value is $\ge (m-n)^{-1/2} 2^{-n}$ outside probability $\le (m-n) 2^{-2n}$). The exact same Banach-contraction QR perturbation proof from Section 3.5 extends identically to rectangular full-column-rank matrices ($\|\widehat{Q} - Q\|_F \le 14\|E_B\|_F/\sigma_{\min}(B)$), yielding, for our explicit $b'_{\mathrm{work}}$,
  $$\max_{0 \le r < M} \|\widetilde{U}_{t_r} - U_{t_r}\|_{\max} \le \max_{0 \le r < M} \|\widetilde{U}_{t_r} - U_{t_r}\|_{\mathrm{op}} \le \mathrm{poly}(m, n, b'_{\mathrm{work}})\, 2^{7n - b'_{\mathrm{work}}} \le 2^{-b - 3n} =: \tau$$
  outside a combined Ginibre-conditioning failure event of total probability
  $$\zeta_1 \le (2M - 1)\big(2 m^2 2^{-3n} + m 2^{-2n}\big) \le 10 m n\, 2^{-2n} \le 2^{-n}$$
  for all sufficiently large $n$.

By Theorem 2A, for every $r = 0, \dots, M - 1$, $\mathrm{TV}(U_{t_r}, \mathrm{Haar}(U(m))) \le \eta_{\mathrm{path}} := 2 m n \Delta = \frac{1}{64}$ and $P_{t_r}(Z) \le \gamma^{-1} P_{m,c,n}(Z) \le 2 P_{m,c,n}(Z)$ everywhere on $\mathcal{B}_{c,n}$ (hence the density of $U_{t_r}$ is bounded everywhere by $C_{\mathrm{dens}} = 2$ times the Haar density on $U(m)$). Rounding the clamped oracle outputs to multiples of $\varepsilon_{\mathrm{rnd}} := 2^{-\lceil \log_2(8/\varepsilon) \rceil} \le \varepsilon/8$ yields rational interpolation values $y_r \in \mathbb{Q}$ of bit-length $\mathrm{poly}(n)$. Set the dyadic-rational tolerance $\varepsilon' := 2^{-\lfloor \log_2(1/(2\varepsilon)) \rfloor} \in [2\varepsilon, 4\varepsilon) \cap \mathbb{Q}$. Just as in Section 3.5, decompose failure at point $r$ into:
- the **ideal unrounded oracle-failure event** $B_{\mathrm{ideal}}(r) := \big\{|\mathcal{O}(\mathrm{round}_b(U_{t_r}), S) - |\mathrm{Per}((U_{t_r})_S)|^2| > \varepsilon\big\}$ (with $\mathcal{O}_{\mathrm{sub}}(\mathrm{round}_b((Z_{t_r})_S))$ in the submatrix formulation), which satisfies $\Pr[B_{\mathrm{ideal}}(r)] \le p_{\mathrm{fail}}(S) + \mathrm{TV}(U_{t_r}, \mathrm{Haar}(U(m))) \le p_{\mathrm{fail}}(S) + \frac{1}{64}$; and
- the **rounding-mismatch event** $B_{\mathrm{mis}}(r) := \big\{\mathrm{round}_b(\widetilde{U}_{t_r}) \neq \mathrm{round}_b(U_{t_r})\big\}$, which by Lemma 2B(3) ($C_{\mathrm{dens}} = 2$, $\tau = 2^{-b - 3n}$, $\zeta_1 \le 2^{-n}$) satisfies $\Pr[B_{\mathrm{mis}}(r)] \le \zeta_1 + 16 m^{5/2} 2^{-3n} \le 2^{-n} + 16 m^{5/2} 2^{-3n}$.

On $B_{\mathrm{ideal}}(r)^c \cap B_{\mathrm{mis}}(r)^c$, we have $|y_r - q(t_r)| \le \frac{5}{4}\varepsilon < 2\varepsilon \le \varepsilon'$. Conditioned on an oracle-good $S \in E$ ($p_{\mathrm{fail}}(S) \le \frac{1}{32}$), a union bound gives, for every $r \in \{0, \dots, M - 1\}$,
$$\Pr\big[|y_r - q(t_r)| > \varepsilon'\big] \le \frac{1}{32} + \frac{1}{64} + 2^{-n} + 16 m^{5/2} 2^{-3n} \le \frac{1}{16}$$
for all sufficiently large $n$, so by Markov's inequality $\Pr[N_{\mathrm{bad}} \ge M/4 \mid S] \le \frac{1}{4}$. Whenever $N_{\mathrm{bad}} < M/4$, Lemma 2 (with agreement threshold $\lfloor 3M/4 \rfloor + 1 = 3n + 2$, covering every permitted outlier count $0 \le N_{\mathrm{bad}} \le n$) recovers exact $\mathrm{Per}(X_0)^2$ whenever
$$\frac{5}{2}\,\varepsilon' \left(\frac{6e}{\Delta}\right)^{2n} < \frac{\Gamma_1(S, r)}{2}.$$
Since $\varepsilon' < 4\varepsilon$ (so $\frac{5}{2}\varepsilon' < 10\varepsilon$), this inequality holds for $\varepsilon = \exp(-(4 + 2\eta_0) n \log n - O_{\alpha,\eta_0}(n))$, preserving the exact leading exponent $4.5$ at $\eta_0 = \frac{1}{4}$. Combining the conditional good-outcome bound $1 - 32\delta/\Pr[E]$ with the conditional recovery probability $\ge \frac{3}{4}$ and the rejection-sampling failure $\le 2^{-2n}$, each trial succeeds with probability at least:
- $\frac{95}{128}\cdot\frac{3}{4} - 2^{-2n} = \frac{285}{512} - 2^{-2n} > \frac{1}{2}$ for $\alpha > \varphi$ and $\delta \le \frac{1}{128}$ (for all sufficiently large $n$),
- $\frac{3}{4}\cdot\frac{3}{4} - 2^{-2n} = \frac{9}{16} - 2^{-2n} > \frac{1}{2}$ for $\alpha = \varphi$ and $\delta \le \frac{1}{384}$ (for all sufficiently large $n$), and
- $\frac{3}{4} - o(1) > \frac{1}{2}$ for $\delta = 1/\mathrm{poly}(n)$ in either regime.
Repeating $O(n)$ independent trials and taking the majority vote boosts the overall success probability to $1 - 2^{-\Omega(n)}$. $\square$

---

## 5. Summary Comparison of Regimes

| Regime | Prior Best (Bouland et al., PRX 2026) | This Work (Theorem 1 / Theorem 2) | Polynomial Degree $d$ | Step Size $\Delta$ | Additive Error Tolerance $\varepsilon$ |
| :--- | :--- | :--- | :---: | :---: | :--- |
| $\alpha > 2$ | $\exp(-5 n \log n - O(n))$ | **Theorem 2:** $\exp(-4.5 n \log n - O_\alpha(n))$ | $2n$ | $(128 m n)^{-1}$ | Strictly improves constant ($4.5$ vs $5$) & 6-line TVD proof |
| $\alpha = 2$ | $\exp(-\Theta(n^2 \log n))$ (Cayley) | **Theorem 2:** $\exp(-4.5 n \log n - O(n))$ | $2n$ | $(128 m n)^{-1}$ | Closes $\alpha = 2$ boundary |
| $\varphi \le \alpha < 2$ ($\varphi \approx 1.618$) | $\exp(-\Theta(n^2 \log n))$ (Cayley) | **Theorem 2:** $\exp(-4.5 n \log n - O_\alpha(n))$ | $2n$ | $(128 m n)^{-1}$ | Exact sharpness of linear shift at $\alpha = \varphi$ |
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
