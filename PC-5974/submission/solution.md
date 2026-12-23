# Explicit Classical Barriers, Worst-Case Prange Universality, and Algorithmic Delineation for Scalar Optimal Polynomial Intersection (PC-5974)

## Abstract

We investigate the explicit scalar Optimal Polynomial Intersection (OPI) problem in the benchmark parameter regime of Jordan et al. (arXiv:2408.08292; *Nature* 646, 831–837, 2025) and Physics Commons problem **PC-5974**: odd primes $p \to \infty$, block length $m = p - 1$, code rate $R = n / m \to 1/10$, and explicit balanced acceptance lists $F_y \subset \mathbb{F}_p$ of size $r = \lfloor p/2 \rfloor = (p-1)/2$ for every $y \in \mathbb{F}_p^\times$. While Decoded Quantum Interferometry (DQI) achieves worst-case expected satisfaction $\frac{1}{2} + \frac{\sqrt{19}}{20} \approx 0.717945$, the best known polynomial-time classical algorithm (Prange's information-set interpolation) reaches $0.55 + o(1)$, and prior rigorous classical lower bounds (Kramer et al., arXiv:2610.02145) apply only to *folded* OPI in a membership-oracle model with super-polynomial block alphabet.

Addressing the open **explicit scalar** (non-folded, non-oracle) regime, we establish five rigorous, self-contained theorems that sharpen the classical baseline, prove unconditional non-oracle obstructions across the dominant classical algorithmic paradigms, and sharply delineate the boundary between classically tractable and intractable OPI instances:

1. **Theorem 1 (Worst-Case Prange Universality, Concentration, and Deterministic Derandomization over $\mathbb{F}_p$):** Whereas deterministic arbitrary-choice Prange fails catastrophically in the worst case (collapsing to satisfaction $R = n/m$), single-draw *randomized* Prange achieves worst-case expected satisfaction within $(1 - R)\frac{p+1}{2p}\beta_p^{n-1}$ of the exact center
   $$R + (1 - R)\frac{p-1}{2p} = 0.55 - \frac{9}{20p} + (R - 0.1)\frac{p+1}{2p}$$
   on **every** allowed input $\{F_y\}$ for all odd primes $p \ge 5$, where $R = n/m$ and $\beta_p = \frac{1}{(p-1)\sin(\pi/(2p))} \in (\frac{2}{\pi}, \frac{\sqrt{5}+1}{4}]$. Using Möbius injectivity of Lagrange weight ratios, we prove worst-case pairwise covariance decay $O(n \beta_p^{n-1})$ and variance $\mathrm{Var}[s(P)] \le \frac{1 - R}{4 m} + O(n\beta_p^{n-1})$. Via FFT conditional expectations, we derandomize this into a **deterministic** $O(nmp)$-time classical algorithm guaranteeing $R + (1 - R)\frac{p-1}{2p} - (1 - R)\frac{p+1}{2p}\beta_p^{n-1}$ on every input. Conversely, we show that pointwise independence breaks down over binary extension fields $\mathbb{F}_{2^t}$ ($t \ge 2$), where balanced absolute-trace hyperplanes force $\mathbb{P}(P(y_0) \in F_{y_0}) = 0$ at any chosen target $y_0 \notin S$.
2. **Theorem 2 (Exact Vanishing-Ideal Degree and Linear-Degree SoS / Projection-Consistency Sherali–Adams Blindness):** In the evaluation-indicator algebra $\mathbb{C}[X_{y,v}]/I_{\mathrm{simplex}}$, the minimum degree of any nonzero polynomial vanishing on the Reed–Solomon code $C$ is **exactly** $\lceil (n+1)/2 \rceil$. Consequently, the trivial independent product distribution $\mu_{\mathrm{prod}} = \bigotimes_{y} \mathrm{Unif}(F_y)$ is a feasible solution to the **level-$n$ projection-consistency Sherali–Adams** relaxation (local distributions supported on $C|_T$ for $|T| \le n$ without global code-ideal constraints across combined support $> n$) and a feasible **total-degree-$k$ Sum-of-Squares (Lasserre)** pseudo-distribution for every cutoff $k \le \lfloor n/2 \rfloor$ (enforcing all simplex constraints and all code-ideal constraints $\widetilde{\mathbb{E}}[q\cdot g] = 0$ with $\deg(q) + \deg(g) \le k$), achieving pseudo-score $1.00$ on every input (requiring SoS total degree $\ge \lceil (n+1)/2 \rceil = \Omega(p)$ and SDP size $p^{\Omega(p)}$ to breach). Whenever $\frac{n\ln p}{m} < \ln(\frac{2p}{p-1})$ (at $n = \lfloor m/10 \rfloor$, all primes $p \le 1049$; the first-moment condition first fails at $p = 1051$ and fails for all $p \ge 1087$ at fixed rate $0.1$), explicit finite-size Chernoff tails at any $\alpha \in (\alpha_{\mathrm{FM}}, 1]$ certify strict integrality gaps $1/\alpha > 1$ (both existentially and with high probability $1 - \epsilon$ whenever $\frac{n\ln p + \ln(1/\epsilon)}{m} < \ln(\frac{2p}{p-1})$). Dually, in polynomial-coefficient space $\mathbb{F}_p^n$, every non-constant Fourier mode of every clause has exact full Hamming degree $n$.
3. **Theorem 3 (Influence-to-Score Law and Explicit Sublinear-Degree Polynomial Barrier):** On both uniform balanced OPI and the 1-bit-per-coordinate **Boolean Sign-Flipped OPI** subclass ($F_y \in \{F_{+1}, F_{-1}\}$ with $F_{+1} \cap F_{-1} = \emptyset$), every randomized algorithm $A$ satisfies $\mathbb{E}[s_F(A(F))] \le \frac{1}{2} + \frac{1}{m}\sum_{y=1}^m I_y(A)$ (with $\frac{r}{p}$ on uniform balanced lists). Combining the exact Efron–Stein / Hoeffding identity with the Reed–Solomon minimum distance $d(C) = m - n + 1$, every polynomial algorithm of row-degree $D$ in the explicit $m \times p$ input matrix that rounds to a codeword within radius $\eta\sqrt{m}$ (failure probability $\epsilon$, $\mathbb{E}[\|f\|_F^2] \le C_0 m$) satisfies $\mathbb{E}[s_F(A(F))] \le \rho_\nu + \frac{2 C_0 D}{\gamma^2 m} + 2\epsilon$ where $\gamma = \sqrt{2(1 - R + 1/m)} - 2\eta > 0$; in particular, whenever $\frac{C_0 D}{\gamma^2 m} = o(1)$ and $\epsilon = o(1)$ (e.g., for a fixed positive rounding margin $\eta \le \sqrt{(1-R)/2} - \delta_0$, $C_0 = O(1)$, and any $D = o(m)$ such as $D = p^{0.99}$), $\mathbb{E}[s_F(A(F))] \le \frac{1}{2} + o(1)$ — strictly below Prange's $0.55$. In information-set or coefficient space, simplex parallelogram rigidity forces every exact row-degree-$1$ map to depend on at most $n$ rows, capping its expected score at the exact Prange bound $\frac{n}{m} + \left(1-\frac{n}{m}\right)\frac{r}{p} < 0.55$.
4. **Theorem 4 (Exact Non-Asymptotic $K$-Tuple Overlap Gap Property at the Prange Threshold $0.55$):** For any overlap fraction $\tau \in [0, 1)$ and target score $\alpha > \frac{1+\tau}{2}$, we prove a non-asymptotic $K$-OGP bound over $K$ instances agreeing on a subset $U$ of size $\le \tau m$ and independent on $\bar{U}$, and an exact instability bound $\eta(U) \le 2\epsilon + \exp\left(-\frac{1}{2}(1-\tau)m\,D_{\mathrm{KL}}(\gamma\|1/2)\right)$ for any (even computationally unbounded) algorithm succeeding with probability $\ge 1 - \epsilon$. Under a **fixed positive gap** $\alpha - \frac{1+\tau}{2} \ge \delta_0 > 0$ (with $1 - \tau$ bounded away from $0$) and high-probability success ($\epsilon = o(1)$), $K = \Theta(\log p)$ instances forbid a common solution with probability $1 - \exp(-\Omega(m \log p))$, and every such algorithm exhibits catastrophic output instability $\eta(U) \le 2\epsilon + e^{-\Omega(p)}$ whenever $U$ (including any information set of size $n$, where Prange has stability $1$) is held fixed. We also rule out fixed-set or **nonanticipatively selected** bounded-freedom adaptive Prange up to $k = o(p/\log p)$ free coordinates (subexponential search $2^{o(p)}$), yielding score $\le \frac{1+R}{2} + O(\sqrt{(k\ln p + t)/p}) = 0.55 + o(1)$ with probability $\ge 1 - e^{-t}$ for any $t \to \infty$ with $t = o(p)$.
5. **Theorem 5 (Algorithmic Delineation via Centroid Reed–Solomon Decoding):** On corrupted shifted-shape and shifted quadratic-residue OPI instances ($F_y = F_0 + P^*(y)$ on a $\gamma$-fraction of points, adversarial on the rest), field-centroid decoding $\mu(F_y) = r^{-1}\sum_{v \in F_y} v \in \mathbb{F}_p$ via Berlekamp–Welch ($\gamma > \frac{1+R}{2}$, i.e., $0.55$ at $R = 0.1$) or Guruswami–Sudan ($\gamma > \sqrt{R} \approx 0.3163$ with random remainder) runs in $\mathrm{poly}(p)$ classical time and strictly beats Prange — and exceeds DQI's $0.717945$ whenever $\gamma \ge 0.72$ (worst-case) or $\gamma > \sqrt{19}/10 \approx 0.4359$ (random remainder). Conversely, centroid-agreement decoding breaks down completely on uniform random OPI $\nu_{\mathrm{bal}}$ (maximum polynomial agreement $O(n)$ w.h.p.); on sign-flipped lists, we note that equal-centroid pairs such as $(\mathrm{QR}_p, \mathrm{NQR}_p)$ yield $100\%$ centroid agreement with $Q \equiv 0$, yet the resulting constant-shift OPI score still concentrates at $1/2 + O(m^{-1/2}) < 0.55$.

**Scope and Open Status:** Because DQI solves every instance of scalar OPI to $0.717945$ in $\mathsf{BQP}$, proving unconditional hardness against *all* polynomial-time classical Turing machines would separate $\mathsf{BPP}$ from $\mathsf{BQP}$ (implying $\mathsf{P} \neq \mathsf{PSPACE}$), and establishing NP-hardness of beating $0.55$ is impossible unless $\mathsf{NP} \subseteq \mathsf{BQP}$. Thus this manuscript constitutes a **partial result** that resolves the explicit-input behavior of Prange's baseline and establishes unconditional non-oracle classical barriers for the principal algebraic, convex-relaxation, low-degree, stability/OGP, and bounded-freedom algorithmic families in the exact scalar regime of PC-5974, while leaving open whether an arbitrary $\mathrm{poly}(p)$ classical algorithm can beat $0.55$ worst-case or whether a conditional reduction from a $\mathsf{BQP}$-tractable assumption (such as Discrete Logarithm) exists.

---

## 1. Setup, Notation, and Relation to Prior Literature

### 1.1 Problem Formulation (Scalar OPI at Rate $1/10$)

Let $p \ge 5$ be an odd prime, set $m := p - 1$, $r := \lfloor p/2 \rfloor = (p-1)/2$, and let $1 \le n \le m - 1$ be an integer degree parameter (with the benchmark scaling $n / m \to 1/10$, e.g., $n = \lfloor m / 10 \rfloor$ or $\operatorname{round}(m / 10)$). Let $\rho_p := r / p = \frac{p-1}{2p} = \frac{1}{2} - \frac{1}{2p}$.

The primal Reed–Solomon code of length $m$ and dimension $n$ over $\mathbb{F}_p$ is
$$
C := \left\{ \big(P(y)\big)_{y \in \mathbb{F}_p^\times} : P \in \mathbb{F}_p[x],\; \deg(P) < n \right\} \subseteq \mathbb{F}_p^m.
$$
Its parameters are $[m, n, d(C)]_p$ with minimum Hamming distance $d(C) = m - n + 1$. Its dual code $C^\perp := \{h \in \mathbb{F}_p^m : \sum_{y \in \mathbb{F}_p^\times} h_y c_y = 0 \;\forall c \in C\}$ is a generalized Reed–Solomon (MDS) code with parameters $[m, m - n, d(C^\perp)]_p$ and exact minimum Hamming distance $d(C^\perp) = n + 1$.

An **allowed input** (explicit scalar OPI instance) is a tuple $F = (F_y)_{y \in \mathbb{F}_p^\times}$ of explicit subsets $F_y \subset \mathbb{F}_p$ satisfying $|F_y| = r = (p-1)/2$ for every $y \in \mathbb{F}_p^\times$. Equivalently, the explicit input is the binary membership matrix $M \in \{0, 1\}^{m \times p}$ with $M_{y, v} = \mathbf{1}_{v \in F_y}$ (input size $\Theta(p^2)$ bits, or $\Theta(p^2 \log p)$ bits as explicit lists). The **satisfaction fraction** of a polynomial $P \in \mathbb{F}_p[x]_{<n}$ (equivalently, codeword $c \in C$) is
$$
s_F(P) := \frac{1}{m} \big|\{ y \in \mathbb{F}_p^\times : P(y) \in F_y \}\big|.
$$

Throughout, we write $\omega := e^{2\pi i / p}$ and define the unnormalized discrete Fourier transform of any function $f : \mathbb{F}_p \to \mathbb{C}$ by $\widehat{f}(a) := \sum_{v \in \mathbb{F}_p} f(v)\,\omega^{a v}$, so Fourier inversion reads $f(v) = \frac{1}{p}\sum_{a \in \mathbb{F}_p} \widehat{f}(-a)\,\omega^{a v}$. For a subset $F \subset \mathbb{F}_p$ of size $r$, its normalized characteristic function is $\phi_F(a) := \frac{1}{r}\widehat{\mathbf{1}_F}(a) = \frac{1}{r}\sum_{v \in F} \omega^{a v}$.

### 1.2 Relation to Primary Sources

- **Jordan et al. (arXiv:2408.08292; *Nature* 646, 831–837, 2025):** Introduced DQI and OPI, proving that DQI with Berlekamp–Massey decoding achieves worst-case expected satisfaction converging to the semicircle law $\operatorname{SCL}_{1/2}(n/(2m)) = \frac{1}{2} + \sqrt{\frac{n}{2m}\left(1 - \frac{n}{2m}\right)}$, which evaluates to $\frac{1}{2} + \frac{\sqrt{19}}{20} \approx 0.717945$ at $n/m = 1/10$. Section 11.3 describes Prange's algorithm ("choose arbitrarily among the $r$ elements ... assuming the $f_i$ are random") yielding $0.55 + o(1)$ heuristically on random lists; Sections 11.1–11.2, 11.6–11.7 survey simulated annealing (empirically), Guruswami–Sudan list recovery (which fails when $|F_y| > m/n = 10$), and Bleichenbacher–Nguyen lattice attacks (empirically failing for $r \approx p/2$).
- **Sun and Wootters (arXiv:2604.09533, 2026):** Proved existentially that worst-case OPI solutions beat the semicircle law for $n/m \ge 0.6225$ and reach $1 - o(1)$ for $n/m \ge 0.7496$ via local leakage resilience of Massey secret sharing; restated in Section 1 that Prange achieves $1/2 + \mu + o(1)$ "even on average-case instances."
- **Horinaga and Yamakawa (arXiv:2607.14650, 2026):** Constructed worst-case quantum algorithms surpassing DQI's semicircle law at high rates ($R > 0.75$) using discrete Brascamp–Lieb inequalities.
- **Kramer, Gil-Fuster, Jones, Eisert, and Schreiber (arXiv:2610.02145, 2026):** Established a provable query-complexity separation between DQI and arbitrary classical algorithms for *folded* OPI in a block-membership oracle model where the block alphabet size $|\Sigma| = q^h$ grows super-polynomially. Their Prange analysis (Section 4.2) assumes sampled random acceptance sets, and Sections 1 and 6 explicitly leave the **scalar** (explicit-input, non-oracle) OPI regime open.
- **Kammerlander et al. (arXiv:2610.32595, 2026):** Compendium entry for OPI confirms that no polynomial-time classical method is known to exceed Prange's satisfaction fraction and that the classical complexity of doing so in the explicit scalar regime remains open.

None of these prior works establish (i) unconditional worst-case mean, concentration, and deterministic derandomization of Prange over $\mathbb{F}_p$, (ii) exponential-degree SoS / Sherali–Adams blindness, (iii) non-oracle explicit-input low-degree polynomial barriers, or (iv) exact non-asymptotic $K$-OGP stability obstructions at $0.55$ in the scalar regime.

---

## 2. Theorem 1: Worst-Case Prange Universality, Pairwise Concentration, Deterministic Derandomization, and Extension-Field Contrast

### 2.1 Extremal Finite-Field Fourier Bound

**Lemma 1.1 (Sharp Modular-Arc Fourier Bound).** *Let $p \ge 3$ be an odd prime and $r = (p-1)/2$. For every subset $F \subset \mathbb{F}_p$ of size $|F| = r$ and every nonzero frequency $a \in \mathbb{F}_p^\times$,*
$$
\left|\phi_F(a)\right| = \left|\frac{1}{r} \sum_{v \in F} \omega^{a v}\right| \le \beta_p := \frac{1}{(p-1)\sin\!\left(\frac{\pi}{2p}\right)}.
$$
*Equality holds if and only if $a F \bmod p$ is a contiguous modular arc of length $r$. Moreover, $\beta_p$ is strictly decreasing in $p \ge 3$, with $\beta_3 = 1$, $\beta_5 = \frac{\sqrt{5}+1}{4} \approx 0.809017$, and $\beta_p = \frac{2}{\pi} + \frac{2}{\pi p} + O(p^{-2})$ as $p \to \infty$; in particular $\frac{2}{\pi} < \beta_p \le \frac{\sqrt{5}+1}{4} < 0.81$ for all odd primes $p \ge 5$.*

*Proof.* Set $U := \{a v \bmod p : v \in F\}$. Because $a \in \mathbb{F}_p^\times$, $|U| = r$. Choose $\theta \in \mathbb{R}$ such that $e^{-i\theta}\sum_{u \in U} e^{2\pi i u/p} = \left|\sum_{u \in U} e^{2\pi i u/p}\right| \ge 0$. Then
$$
\left|\sum_{u \in U} e^{2\pi i u/p}\right| = \sum_{u \in U} \cos\!\left(\frac{2\pi u}{p} - \theta\right).
$$
Because the $p$ roots of unity $\{e^{2\pi i u/p} : u \in \mathbb{F}_p\}$ are equally spaced by $2\pi/p$ around the unit circle and $\cos(\cdot)$ decreases strictly with angular distance from $0$, any $r$-element subset maximizing $\sum_{u \in U} \cos(2\pi u/p - \theta)$ is a contiguous modular arc $I = \{j_0, j_0 + 1, \dots, j_0 + r - 1\} \pmod p$ of length $r$. Hence
$$
\left|\sum_{u \in U} e^{2\pi i u/p}\right| \le \sum_{u \in I} \cos\!\left(\frac{2\pi u}{p} - \theta\right) = \operatorname{Re}\!\left(e^{-i\theta}\sum_{j=0}^{r-1} e^{2\pi i (j_0 + j)/p}\right) \le \left|\sum_{j=0}^{r-1} e^{2\pi i j/p}\right|.
$$
Evaluating the geometric series with $r = (p-1)/2$ gives
$$
\left|\sum_{j=0}^{r-1} e^{2\pi i j/p}\right| = \frac{\sin(\pi r / p)}{\sin(\pi / p)} = \frac{\sin\!\left(\frac{\pi}{2} - \frac{\pi}{2p}\right)}{\sin(\pi / p)} = \frac{\cos\!\left(\frac{\pi}{2p}\right)}{2\sin\!\left(\frac{\pi}{2p}\right)\cos\!\left(\frac{\pi}{2p}\right)} = \frac{1}{2\sin\!\left(\frac{\pi}{2p}\right)}.
$$
Dividing by $r = (p-1)/2$ yields $|\phi_F(a)| \le \frac{1}{(p-1)\sin(\pi/(2p))} = \beta_p$, with equality precisely when $U = I$ is a contiguous modular arc and $\theta$ aligns with its midpoint. For monotonicity, define $g(x) := (x-1)\sin\!\left(\frac{\pi}{2x}\right)$ on $[3, \infty)$. Then
$$
g'(x) = \cos\!\left(\frac{\pi}{2x}\right)\!\left[\tan\!\left(\frac{\pi}{2x}\right) - \frac{\pi}{2x} + \frac{\pi}{2x^2}\right] > 0
$$
since $\tan(u) > u$ for all $u \in (0, \pi/2)$. Thus $\beta_p = 1/g(p)$ decreases strictly toward $\lim_{p \to \infty} \frac{1}{(p-1)(\pi/(2p))} = \frac{2}{\pi}$. $\square$

### 2.2 Main Statement and Proof of Theorem 1

**Theorem 1 (Worst-Case Prange Universality, Concentration, Derandomization, and Extension-Field Contrast).** *Let $p \ge 5$ be an odd prime, $m = p - 1$, $r = (p-1)/2$, $1 \le n \le m - 1$, and fix any information set $S \subset \mathbb{F}_p^\times$ of size $|S| = n$.*

1. **(Worst-case failure of arbitrary-choice deterministic Prange.)** *For any deterministic selection rule choosing a single element $v_x(F_x) \in F_x$ for each $x \in S$ (such as $\min F_x$ or the first listed element), there exists an allowed input $F = (F_y)_{y \in \mathbb{F}_p^\times}$ on which deterministic Prange achieves satisfaction **exactly** $s_F(P_{\mathrm{det}}) = n/m$, even while a constant polynomial achieves $s_F(P_{\mathrm{const}}) = 1$.*
2. **(Unconditional worst-case mean of Randomized Prange.)** *Write $R := n / m$. Let $P_{\mathrm{Prange}} \in \mathbb{F}_p[x]_{<n}$ be the unique polynomial interpolating independent uniform draws $v_x \sim \mathrm{Unif}(F_x)$ for $x \in S$. Then for **every** allowed input $F$ and every $y \in \mathbb{F}_p^\times \setminus S$,*
   $$
   \left|\mathbb{P}\big(P_{\mathrm{Prange}}(y) \in F_y\big) - \frac{p - 1}{2p}\right| \le \frac{p + 1}{2p}\,\beta_p^{\,n-1},
   $$
   *and consequently*
   $$
   \left|\mathbb{E}\big[s_F(P_{\mathrm{Prange}})\big] - \left(R + (1 - R)\frac{p - 1}{2p}\right)\right| \le (1 - R)\frac{p + 1}{2p}\,\beta_p^{\,n-1}.
   $$
   *Equivalently, expanding the exact center around $R = 0.1$ via the exact identity*
   $$
   R + (1 - R)\frac{p - 1}{2p} = 0.55 - \frac{9}{20p} + (R - 0.1)\frac{p + 1}{2p},
   $$
   *we obtain $\mathbb{E}[s_F(P_{\mathrm{Prange}})] = 0.55 - \frac{9}{20p} + (R - 0.1)\frac{p+1}{2p} + O(\beta_p^{n-1})$ uniformly over all worst-case inputs (reducing to $0.55 - \frac{9}{20p} + O(\beta_p^{n-1})$ when $R = 0.1$ identically, e.g., $p \equiv 1 \pmod{10}$ with $n = m/10$).*
3. **(Worst-case pairwise near-independence and concentration.)** *For **every** allowed input $F$ and every pair of distinct points $y_1, y_2 \in \mathbb{F}_p^\times \setminus S$,*
   $$
   \left|\mathrm{Cov}\!\left(\mathbf{1}_{P_{\mathrm{Prange}}(y_1) \in F_{y_1}},\; \mathbf{1}_{P_{\mathrm{Prange}}(y_2) \in F_{y_2}}\right)\right| \le C_{\mathrm{cov}}(p, n)\,\beta_p^{\,n-1},
   $$
   *where $C_{\mathrm{cov}}(p, n) := \frac{n(p^2 - 1)}{4 p^2} + \frac{(p^2 - 1)\sqrt{p+1}}{4 p^2} + \frac{(p+1)^2}{4p^2}\beta_p^{\,n-1}$. Consequently,*
   $$
   \mathrm{Var}\big[s_F(P_{\mathrm{Prange}})\big] \le \frac{m - n}{4 m^2} + \frac{(m - n)(m - n - 1)}{m^2}\,C_{\mathrm{cov}}(p, n)\,\beta_p^{\,n-1} = \frac{1 - n/m}{4 m} + e^{-\Omega(n)}.
   $$
4. **(Exact deterministic $O(nmp)$ derandomization.)** *There exists a deterministic classical algorithm running in $O(n m p)$ arithmetic/FFT operations (i.e., $O(p^3)$ at constant rate $R = n/m$) that outputs a polynomial $P_{\mathrm{det}}^* \in \mathbb{F}_p[x]_{<n}$ satisfying*
   $$
   s_F(P_{\mathrm{det}}^*) \ge R + (1 - R)\frac{p - 1}{2p} - (1 - R)\frac{p + 1}{2p}\,\beta_p^{\,n-1}
   $$
   *on **every** allowed input $F$.*
5. **(Prime-field necessity: single-target absolute-trace failure over binary extension fields $\mathbb{F}_{2^t}$.)** *Let $q = 2^t$ ($t \ge 2$), $m = q - 1$, $r = q/2$. For any information set $S \subset \mathbb{F}_q^\times$ of size $n < m$ and any target point $y_0 \in \mathbb{F}_q^\times \setminus S$, choosing the balanced absolute-trace hyperplanes $F_x := \{v \in \mathbb{F}_q : \mathrm{Tr}_{\mathbb{F}_q/\mathbb{F}_2}(\lambda_{y_0, x} v) = 0\}$ ($x \in S$, each of size $2^{t-1} = q/2$) and $F_{y_0} := \{v \in \mathbb{F}_q : \mathrm{Tr}_{\mathbb{F}_q/\mathbb{F}_2}(v) = 1\}$ (size $q/2$) forces $\mathbb{P}(P_{\mathrm{Prange}}(y_0) \in F_{y_0}) = 0$ identically over all $(q/2)^n$ draws.*
   *(Note: an $\mathbb{F}_{2^s}$-linear hyperplane in $\mathbb{F}_{2^t}$ for $s \mid t$ has cardinality $2^{t-s}$, which equals the balanced size $q/2 = 2^{t-1}$ only for $s = 1$; thus only the $\mathbb{F}_2$-linear absolute-trace construction produces balanced lists of size $q/2$.)*

*Proof.*

**Part 1.** For each $x \in S$, set $F_x = \{0, 1, \dots, r - 1\}$ if the selection rule picks $0$ on this set; more generally, let $v_x^* = v_x(F_x)$ be the element chosen by the deterministic rule on $F_x := \{0, 1, \dots, r-1\}$, and let $P_0 \in \mathbb{F}_p[x]_{<n}$ be the unique polynomial with $P_0(x) = v_x^*$ for $x \in S$. Pick any $c_0 \in \mathbb{F}_p$ such that $c_0 \in F_x$ for all $x \in S$ (e.g., $c_0 = 1$ when $v_x^* = 0$ for $\min F_x$); for each $y \notin S$, choose $F_y \subset \mathbb{F}_p \setminus \{P_0(y)\}$ of size $r$ containing $c_0$ (possible since $p - 1 \ge r$ and $P_0(y) \neq c_0$ whenever $P_0(y) = 0 \neq 1$, or simply any $r$-subset avoiding $P_0(y)$). Specifically, for the canonical rule $v_x = \min F_x$: set $F_x = \{0, 1, \dots, r-1\}$ ($x \in S$), giving $P_0 \equiv 0$, and $F_y = \{1, 2, \dots, r\}$ ($y \notin S$). Then $P_0(y) = 0 \notin F_y$ for every $y \notin S$, so $s_F(P_0) = n/m$, while the constant polynomial $P \equiv 1$ hits $1 \in F_y$ for every $y \in \mathbb{F}_p^\times$ ($s_F(1) = 1$).

**Part 2.** By Lagrange interpolation, for any $y \in \mathbb{F}_p^\times \setminus S$,
$$
P_{\mathrm{Prange}}(y) = \sum_{x \in S} \lambda_{y, x}\,v_x \pmod p, \qquad \lambda_{y, x} := \prod_{x' \in S \setminus \{x\}} \frac{y - x'}{x - x'} \in \mathbb{F}_p^\times.
$$
Expanding $\mathbf{1}_{P(y) \in F_y} = \frac{1}{p}\sum_{k \in \mathbb{F}_p} \widehat{\mathbf{1}_{F_y}}(-k)\,\omega^{k P(y)}$ and taking expectation over independent $v_x \sim \mathrm{Unif}(F_x)$ yields
$$
\mathbb{P}\big(P_{\mathrm{Prange}}(y) \in F_y\big) - \frac{r}{p} = \frac{1}{p} \sum_{k=1}^{p-1} \widehat{\mathbf{1}_{F_y}}(-k) \prod_{x \in S} \phi_{F_x}(k\,\lambda_{y, x}).
$$
Fix any $x_1 \in S$. For every $k \in \mathbb{F}_p^\times$ and every $x \in S \setminus \{x_1\}$, $k \lambda_{y, x} \not\equiv 0 \pmod p$, so $|\phi_{F_x}(k\lambda_{y, x})| \le \beta_p$ by Lemma 1.1. Applying Cauchy–Schwarz and Parseval ($\sum_{k=1}^{p-1} |\widehat{\mathbf{1}_F}(k)|^2 = p r - r^2 = r(p - r)$) to the remaining two factors $F_y$ and $F_{x_1}$:
$$
\left|\mathbb{P}\big(P_{\mathrm{Prange}}(y) \in F_y\big) - \frac{r}{p}\right| \le \frac{\beta_p^{\,n-1}}{p} \sum_{k=1}^{p-1} \left|\widehat{\mathbf{1}_{F_y}}(-k)\right| \left|\frac{\widehat{\mathbf{1}_{F_{x_1}}}(k\lambda_{y, x_1})}{r}\right| \le \frac{\beta_p^{\,n-1}}{p r} \sqrt{r(p-r)}\sqrt{r(p-r)} = \left(1 - \frac{r}{p}\right)\beta_p^{\,n-1}.
$$
Averaging over $y \in \mathbb{F}_p^\times$ (where all $n$ points $y \in S$ satisfy $P_{\mathrm{Prange}}(y) \in F_y$ with probability $1$) gives Part 2.

**Part 3.** Fix distinct $y_1, y_2 \in \mathbb{F}_p^\times \setminus S$. By Fourier inversion and independence of $\{v_x\}_{x \in S}$, all terms with $k_1 = 0$ or $k_2 = 0$ cancel identically in the covariance, leaving
$$
\mathrm{Cov}\!\left(\mathbf{1}_{P(y_1) \in F_{y_1}},\, \mathbf{1}_{P(y_2) \in F_{y_2}}\right) = T_1 - T_2,
$$
where $T_2 = \left(\mathbb{P}(P(y_1)\in F_{y_1}) - \frac{r}{p}\right)\left(\mathbb{P}(P(y_2)\in F_{y_2}) - \frac{r}{p}\right)$ satisfies $|T_2| \le \left(1 - \frac{r}{p}\right)^2 \beta_p^{2n-2} = \frac{(p+1)^2}{4p^2}\beta_p^{2n-2}$, and
$$
T_1 := \frac{1}{p^2} \sum_{k_1=1}^{p-1}\sum_{k_2=1}^{p-1} \widehat{\mathbf{1}_{F_{y_1}}}(-k_1)\,\widehat{\mathbf{1}_{F_{y_2}}}(-k_2) \prod_{x \in S} \phi_{F_x}(k_1 \lambda_{y_1, x} + k_2 \lambda_{y_2, x}).
$$
Define $W_S(y) := \prod_{x' \in S}(y - x') \in \mathbb{F}_p^\times$. For every $x \in S$, the ratio of Lagrange weights is
$$
\frac{\lambda_{y_1, x}}{\lambda_{y_2, x}} = \frac{W_S(y_1)}{W_S(y_2)} \cdot \frac{y_2 - x}{y_1 - x}.
$$
Since $y_1 \neq y_2$, the Möbius map $x \mapsto \frac{y_2 - x}{y_1 - x}$ is **injective** on $\mathbb{F}_p \setminus \{y_1\}$. Therefore, for every $(k_1, k_2) \in (\mathbb{F}_p^\times)^2$, at most **one** $x_0 \in S$ can satisfy $k_1 \lambda_{y_1, x_0} + k_2 \lambda_{y_2, x_0} \equiv 0 \pmod p$. Partition $(\mathbb{F}_p^\times)^2 = \mathcal{Z} \sqcup \mathcal{N}$ into the set $\mathcal{Z}$ of pairs with exactly one zero hit and $\mathcal{N}$ of pairs with zero hits:
- On $\mathcal{Z}$: for each fixed $x_0 \in S$, $k_2 = -k_1 \lambda_{y_1, x_0} \lambda_{y_2, x_0}^{-1}$ is a bijection of $k_1 \in \mathbb{F}_p^\times$, while the other $n - 1$ factors satisfy $|\phi_{F_x}(\cdot)| \le \beta_p$. By Cauchy–Schwarz and Parseval,
  $$
  |T_{1,\mathcal{Z}}| \le \frac{\beta_p^{\,n-1}}{p^2} \sum_{x_0 \in S} \sum_{k_1=1}^{p-1} \left|\widehat{\mathbf{1}_{F_{y_1}}}(-k_1)\right|\left|\widehat{\mathbf{1}_{F_{y_2}}}(k_1 \lambda_{y_1,x_0}\lambda_{y_2,x_0}^{-1})\right| \le \frac{n\,r(p-r)}{p^2}\beta_p^{\,n-1} = \frac{n(p^2 - 1)}{4p^2}\beta_p^{\,n-1}.
  $$
- On $\mathcal{N}$: fix $x_1 \in S$; bound the $n - 1$ factors $x \in S \setminus \{x_1\}$ by $\beta_p^{n-1}$. For each fixed $k_1 \in \mathbb{F}_p^\times$, as $k_2$ ranges over $\{k_2 \in \mathbb{F}_p^\times : k_1 \lambda_{y_1, x_1} + k_2 \lambda_{y_2, x_1} \not\equiv 0\}$, the argument $a = k_1\lambda_{y_1,x_1} + k_2\lambda_{y_2,x_1}$ ranges injectively over a subset of $\mathbb{F}_p^\times$. Applying Cauchy–Schwarz and Parseval in $k_2$, then Cauchy–Schwarz in $k_1$:
  $$
  |T_{1,\mathcal{N}}| \le \frac{\beta_p^{\,n-1}}{p^2}\sum_{k_1=1}^{p-1}\left|\widehat{\mathbf{1}_{F_{y_1}}}(-k_1)\right| \cdot \frac{\sqrt{r(p-r)}\sqrt{r(p-r)}}{r} \le \frac{(p-r)\sqrt{(p-1)r(p-r)}}{p^2}\beta_p^{\,n-1} = \frac{(p^2-1)\sqrt{p+1}}{4p^2}\beta_p^{\,n-1}.
  $$
Combining $|T_{1,\mathcal{Z}}| + |T_{1,\mathcal{N}}| + |T_2|$ yields the covariance bound, and summing $\mathrm{Var}(\mathbf{1}_{P(y)\in F_y}) \le 1/4$ over $y \notin S$ plus the $(m-n)(m-n-1)$ off-diagonal covariances yields the variance bound.

**Part 4 (Exact $O(nmp)$ FFT Derandomization).** Index $S = \{x_0, \dots, x_{n-1}\}$. Precompute all $\widehat{\mathbf{1}_{F_y}}(\pm a)$ ($y \in \mathbb{F}_p^\times, a \in \mathbb{F}_p$) in $O(mp \log p)$ time via length-$p$ FFTs, and precompute the suffix products $\Phi_j(y, a) := \prod_{t=j+1}^{n-1} \phi_{F_{x_t}}(a \lambda_{y, x_t})$ backward from $j = n - 1$ to $0$ in $O(n m p)$ time. Suppose $v_0 \in F_{x_0}, \dots, v_{j-1} \in F_{x_{j-1}}$ have been fixed, with running partial evaluation $c_y^{(j)} := \sum_{t=0}^{j-1} \lambda_{y, x_t} v_t \bmod p$ for $y \notin S$. For any candidate $v \in F_{x_j}$, the exact conditional expected number of satisfied constraints outside $S$ is
$$
E_j(v) := \sum_{y \notin S} \mathbb{P}\big(P(y) \in F_y \mid v_0, \dots, v_{j-1}, v_j = v\big) = \frac{1}{p}\sum_{y \notin S}\sum_{a \in \mathbb{F}_p} \widehat{\mathbf{1}_{F_y}}(-a)\,\omega^{a c_y^{(j)}}\,\Phi_j(y, a)\,\omega^{a \lambda_{y, x_j} v}.
$$
Substituting $b = a \lambda_{y, x_j} \bmod p$ (bijective in $a$ for each $y \notin S$) and accumulating $H_j(b) := \sum_{y \notin S} \widehat{\mathbf{1}_{F_y}}(-b\lambda_{y,x_j}^{-1})\,\omega^{b \lambda_{y,x_j}^{-1} c_y^{(j)}}\,\Phi_j(y, b\lambda_{y,x_j}^{-1})$ in $O(mp)$ operations, the entire vector $(E_j(v))_{v \in \mathbb{F}_p}$ is computed simultaneously by a single inverse FFT of length $p$: $E_j(v) = \operatorname{Re}\!\left(\frac{1}{p}\sum_{b \in \mathbb{F}_p} H_j(b)\,\omega^{b v}\right)$. Choosing $v_j := \arg\max_{v \in F_{x_j}} E_j(v)$ guarantees $E_j(v_j) \ge \frac{1}{r}\sum_{v \in F_{x_j}} E_j(v) = E_{j-1}(v_{j-1})$ at every step $j = 0, \dots, n-1$. By induction, the final deterministic score satisfies $m \cdot s_F(P_{\mathrm{det}}^*) = n + E_{n-1}(v_{n-1}) \ge n + E_{-1} = m \cdot \mathbb{E}[s_F(P_{\mathrm{Prange}})]$, and the total runtime is $O(n m p + n p \log p) = O(n m p)$.

**Part 5.** Over $\mathbb{F}_q$ ($q = 2^t, t \ge 2$), $\mathrm{Tr}_{\mathbb{F}_q/\mathbb{F}_2} : \mathbb{F}_q \to \mathbb{F}_2$ is a surjective $\mathbb{F}_2$-linear functional, so for every $\alpha \in \mathbb{F}_q^\times$ both $\{v : \mathrm{Tr}(\alpha v) = 0\}$ and $\{v : \mathrm{Tr}(\alpha v) = 1\}$ have exact size $2^{t-1} = q/2$. For any $(v_x)_{x \in S} \in \prod_{x \in S} F_x$, linearity of trace gives $\mathrm{Tr}(P(y_0)) = \sum_{x \in S} \mathrm{Tr}(\lambda_{y_0, x} v_x) = 0$, hence $P(y_0) \notin F_{y_0}$ with probability $1$. $\square$

---

## 3. Theorem 2: Exact Vanishing-Ideal Degree and Linear-Degree Sum-of-Squares / Sherali–Adams Blindness

Consider the canonical polynomial optimization encoding of explicit scalar OPI in evaluation-indicator variables $X = (X_{y, v})_{y \in \mathbb{F}_p^\times, v \in \mathbb{F}_p}$ (where $X_{y, v} = \mathbf{1}_{P(y) = v}$):
- Objective (degree $1$): $s_F(X) = \frac{1}{m}\sum_{y \in \mathbb{F}_p^\times}\sum_{v \in F_y} X_{y, v}$.
- Simplex ideal $I_{\mathrm{simplex}} \subset \mathbb{R}[X]$ generated by $X_{y,v}^2 - X_{y,v}$, $X_{y,v} X_{y,v'}$ ($v \neq v'$), and $\sum_{v \in \mathbb{F}_p} X_{y,v} - 1$.
- Code vanishing ideal $I(C) := \{g \in \mathbb{R}[X]/I_{\mathrm{simplex}} : g(X_c) = 0 \;\forall c \in C\}$, where $(X_c)_{y, v} = \mathbf{1}_{c_y = v}$.

Modulo $I_{\mathrm{simplex}}$, every polynomial $g$ has a unique representative linear combination of square-free monomials $\prod_{j=1}^s X_{y_j, v_j}$ with distinct $y_1, \dots, y_s$, whose degree $\deg(g)$ is the maximum number of distinct coordinates $y$ appearing in any monomial. Equivalently, via the coordinatewise invertible Fourier transform $Z_{y, a} = \sum_{v \in \mathbb{F}_p} \omega^{a v} X_{y, v}$, $\deg(g) = \max\{|\mathrm{supp}(\alpha)| : \widehat{g}(\alpha) \neq 0\}$ in the unique expansion $g(c) = \sum_{\alpha \in \mathbb{F}_p^m} \widehat{g}(\alpha)\,\chi_\alpha(c)$, where $\chi_\alpha(c) := \prod_{y \in \mathbb{F}_p^\times} \omega^{\alpha_y c_y}$.

**Theorem 2 (Exact Algebraic Blindness of SoS, Sherali–Adams, and Coefficient-Space Truncations).** *Let $p \ge 5$ be an odd prime, $m = p - 1$, $1 \le n \le m - 1$, and $C \subset \mathbb{F}_p^m$ the $[m, n, m - n + 1]_p$ Reed–Solomon code.*

1. **(Exact vanishing-ideal degree threshold.)** *Every nonzero polynomial $g \in I(C)$ (real or complex) has degree*
   $$
   \deg(g) \ge \left\lceil \frac{n + 1}{2} \right\rceil,
   $$
   *and this lower bound is **exact**: there exists a nonzero real polynomial $g^* \in I(C)$ with $\deg(g^*) = \lceil (n+1)/2 \rceil$.*
2. **(Linear-degree Sum-of-Squares and level-$n$ projection-consistency Sherali–Adams blindness.)** *For **every** allowed input $F = (F_y)_{y \in \mathbb{F}_p^\times}$, let $\mu_{\mathrm{prod}} := \bigotimes_{y \in \mathbb{F}_p^\times} \mathrm{Unif}(F_y)$ and define the linear functional $\widetilde{\mathbb{E}}[f] := \mathbb{E}_{c \sim \mu_{\mathrm{prod}}}[f(X_c)]$ on $\mathbb{R}[X]$. Then $\widetilde{\mathbb{E}}$ achieves pseudo-objective value $\widetilde{\mathbb{E}}[s_F(X)] = \mathbf{1}$ identically and is feasible for both of the following explicitly specified relaxations:*
   - *(Level-$n$ projection-consistency Sherali–Adams relaxation):* *The family of local probability distributions $\{\mu_T := \mu_{\mathrm{prod}}|_T : T \subseteq \mathbb{F}_p^\times,\, |T| \le n\}$ satisfies exact marginal consistency ($\mu_T|_{T'} = \mu_{T'}$ for $T' \subseteq T$), exact simplex/indicator support, and exact local code-projection consistency ($\mathrm{supp}(\mu_T) \subseteq C|_T$ for every $|T| \le n$, since $C|_T = \mathbb{F}_p^T$ for $|T| \le n$). (Note: this relaxation enforces projection consistency on subsets of size $\le n$ and does **not** enforce global code-ideal equations linking disjoint subsets of combined size $n + 1$; see Remark 2.1 below.)*
   - *(Total-degree-$k$ Sum-of-Squares / Lasserre relaxation with cutoff $k \le \lfloor n/2 \rfloor$):* *On the space $\mathbb{R}[X]_{\le k}$ of polynomials of total degree at most $k$ in the indicator variables $X = (X_{y,v})$, $\widetilde{\mathbb{E}}$ satisfies the full SoS constraints with respect to the exact code ideal $I(C)$: (i) normalization $\widetilde{\mathbb{E}}[1] = 1$; (ii) positive semidefiniteness $\widetilde{\mathbb{E}}[q^2] \ge 0$ for all $q \in \mathbb{R}[X]$ with $2\deg(q) \le k$ (in fact for all $q$ of arbitrary degree); (iii) simplex-ideal annihilation $\widetilde{\mathbb{E}}[q \cdot h] = 0$ for all $h \in I_{\mathrm{simplex}}$ and $q \in \mathbb{R}[X]$ with $\deg(q) + \deg(h) \le k$; and (iv) code-ideal annihilation $\widetilde{\mathbb{E}}[q \cdot g] = 0$ for all $g \in I(C)$ and $q \in \mathbb{R}[X]$ with $\deg(q) + \deg(g) \le k$.*

   *In particular, breaking blindness of the exact code-ideal SoS relaxation requires total-degree cutoff $k \ge \lceil (n+1)/2 \rceil = \Omega(p)$ (and hence SDP size $p^{\Omega(p)}$). Moreover, whenever $\frac{n \ln p}{m} < \ln\!\left(\frac{2p}{p-1}\right)$, let $\alpha_{\mathrm{FM}}(p, n) \in (\rho_p, 1)$ denote the unique root of $D_{\mathrm{KL}}(\alpha_{\mathrm{FM}} \| \rho_p) = \frac{n \ln p}{m}$. Then for **every** $\alpha \in (\alpha_{\mathrm{FM}}(p, n), 1]$,*
   $$
   \mathbb{P}_{F \sim \nu_{\mathrm{bal}}}\big(\mathrm{OPT}(F) \ge \alpha\big) \le p^n \exp\!\Big(-m\,D_{\mathrm{KL}}(\alpha \| \rho_p)\Big) = \exp\!\Big(-m\big(D_{\mathrm{KL}}(\alpha \| \rho_p) - D_{\mathrm{KL}}(\alpha_{\mathrm{FM}} \| \rho_p)\big)\Big) < 1.
   $$
   *Consequently:*
   - *(Finite-size existence and explicit tail bound):* *For every prime $p$ and $n$ satisfying $\frac{n\ln p}{m} < \ln(1/\rho_p)$ (at $n = \lfloor m/10 \rfloor$, all primes $p \le 1049$; note that at fixed rate $R = 0.1$ this first-moment condition first fails at $p = 1051$ and fails for all primes $p \ge 1087$), there exist allowed inputs $F$ with $\mathrm{OPT}(F) < \alpha$ for every $\alpha \in (\alpha_{\mathrm{FM}}, 1)$, and for any $\epsilon \in (0, 1)$ such that $\frac{n\ln p + \ln(1/\epsilon)}{m} < \ln(1/\rho_p)$, letting $\alpha_\epsilon \in (\alpha_{\mathrm{FM}}, 1)$ solve $D_{\mathrm{KL}}(\alpha_\epsilon \| \rho_p) = \frac{n\ln p + \ln(1/\epsilon)}{m}$ certifies $\mathrm{OPT}(F) < \alpha_\epsilon < 1$ (hence strict SoS integrality gap $> 1/\alpha_\epsilon > 1$) with probability at least $1 - \epsilon$ over $F \sim \nu_{\mathrm{bal}}$.*
   - *(Asymptotic sub-logarithmic rate regime):* *Along any sequence with $R = n/m \le c / \ln p$ for a fixed constant $c < \ln 2$, $\alpha_{\mathrm{FM}}$ remains bounded uniformly below $1$, and for any fixed $\delta > 0$ with $\alpha_{\mathrm{FM}} + \delta < 1$, $\mathrm{OPT}(F) < \alpha_{\mathrm{FM}} + \delta < 1$ holds with probability $1 - \exp(-\Omega_\delta(m))$.*
3. **(Dual coefficient-space Fourier blindness.)** *Viewing the OPI objective as a function $s_F(q) = \frac{1}{m}\sum_{y \in \mathbb{F}_p^\times} \mathbf{1}_{P_q(y) \in F_y}$ of the polynomial coefficients $q = (q_0, \dots, q_{n-1}) \in \mathbb{F}_p^n$, every non-constant Fourier character $\chi_\xi(q) = \omega^{\langle \xi, q \rangle}$ appearing with nonzero amplitude in any clause $\mathbf{1}_{P_q(y) \in F_y}$ has **exact full Hamming weight** $|\mathrm{supp}(\xi)| = n$. Consequently, every degree-$<n$ Fourier/ANOVA truncation of $s_F(q)$ in coefficient space is identically equal to the constant $\rho_p = r/p$.*

*Proof.*

**Part 1.** Let $g \in \mathbb{C}[X]/I_{\mathrm{simplex}}$ have $\deg(g) \le \lfloor n/2 \rfloor$, with Fourier expansion $g(c) = \sum_{|\alpha| \le \lfloor n/2 \rfloor} \widehat{g}(\alpha)\,\chi_\alpha(c)$. Averaging $|g(c)|^2$ uniformly over $C$ gives
$$
\mathbb{E}_{c \sim \mathrm{Unif}(C)}\big[|g(c)|^2\big] = \sum_{|\alpha|, |\beta| \le \lfloor n/2 \rfloor} \widehat{g}(\alpha)\overline{\widehat{g}(\beta)}\,\mathbb{E}_{c \sim \mathrm{Unif}(C)}[\chi_{\alpha - \beta}(c)] = \sum_{\substack{|\alpha|, |\beta| \le \lfloor n/2 \rfloor \\ \alpha - \beta \in C^\perp}} \widehat{g}(\alpha)\overline{\widehat{g}(\beta)},
$$
using $\mathbb{E}_{c \sim \mathrm{Unif}(C)}[\chi_u(c)] = \mathbf{1}_{u \in C^\perp}$. For any $\alpha, \beta$ with $|\mathrm{supp}(\alpha)|, |\mathrm{supp}(\beta)| \le \lfloor n/2 \rfloor$, we have $|\mathrm{supp}(\alpha - \beta)| \le 2\lfloor n/2 \rfloor \le n < n + 1 = d(C^\perp)$. Hence $\alpha - \beta \in C^\perp$ if and only if $\alpha = \beta$, so
$$
\mathbb{E}_{c \sim \mathrm{Unif}(C)}\big[|g(c)|^2\big] = \sum_{|\alpha| \le \lfloor n/2 \rfloor} |\widehat{g}(\alpha)|^2 = \mathbb{E}_{c \sim \mathrm{Unif}(\mathbb{F}_p^m)}\big[|g(c)|^2\big].
$$
Thus $g|_C \equiv 0 \implies \widehat{g}(\alpha) = 0$ for all $\alpha \implies g \equiv 0$.

For exact attainment, since $C^\perp$ is an $[m, m-n, n+1]_p$ MDS code ($n \le m - 1$), there exists $h \in C^\perp$ with $|\mathrm{supp}(h)| = n + 1$. Partition $\mathrm{supp}(h) = A \sqcup B$ with $|A| = \lceil (n+1)/2 \rceil$ and $|B| = \lfloor (n+1)/2 \rfloor$, and define $\alpha, \beta \in \mathbb{F}_p^m$ by $\alpha = h|_A$ and $\beta = -h|_B$, so $\alpha - \beta = h \in C^\perp$ and $\mathrm{supp}(\alpha) \cap \mathrm{supp}(\beta) = \emptyset$. Set
$$
g^*(c) := \operatorname{Re}\!\left(\chi_\alpha(c) - \chi_\beta(c)\right) = \frac{1}{2}\big(\chi_\alpha(c) + \chi_{-\alpha}(c) - \chi_\beta(c) - \chi_{-\beta}(c)\big).
$$
For every $c \in C$, $\chi_\alpha(c) = \chi_\beta(c)\,\chi_h(c) = \chi_\beta(c)$, so $g^*(c) = 0$, i.e., $g^* \in I(C)$ is a real polynomial modulo $I_{\mathrm{simplex}}$. Because $p$ is odd and $\alpha \neq 0$, $\alpha \neq -\alpha$; because $\mathrm{supp}(\alpha) \cap \mathrm{supp}(\beta) = \emptyset$, $\alpha \neq \pm\beta$. Thus $\widehat{g^*}(\alpha) = 1/2 \neq 0$, so $g^* \not\equiv 0$ and $\deg(g^*) = \max(|A|, |B|) = \lceil (n+1)/2 \rceil$.

**Part 2.** Because $\mu_{\mathrm{prod}}$ is a bona fide probability distribution supported on one-hot assignments in $\prod_y F_y \subseteq \mathbb{F}_p^m$, $\widetilde{\mathbb{E}}[1] = 1$, $\widetilde{\mathbb{E}}[q^2] \ge 0$ for all real $q$, $\widetilde{\mathbb{E}}[q \cdot h] = 0$ for all $h \in I_{\mathrm{simplex}}$, and $\widetilde{\mathbb{E}}[s_F(X)] = 1$. For the total-degree-$k$ SoS relaxation with cutoff $k \le \lfloor n/2 \rfloor$, Part 1 implies there is no nonzero $g \in I(C)$ with $\deg(g) \le k$, so the code-ideal constraint $\widetilde{\mathbb{E}}[q \cdot g] = 0$ holds vacuously (hence unconditionally) whenever $\deg(q) + \deg(g) \le k$. For the level-$n$ projection-consistency Sherali–Adams relaxation, on any $T \subseteq \mathbb{F}_p^\times$ with $|T| \le n$, the projection $C|_T$ equals all of $\mathbb{F}_p^T$ (by Vandermonde invertibility), so every tuple $v_T \in \prod_{y \in T} F_y$ extends to $p^{n-|T|}$ valid codewords in $C$; hence $\mu_T = \mu_{\mathrm{prod}}|_T$ is a valid convex combination of restricted codewords with consistent marginals. Finally, for random $F \sim \nu_{\mathrm{bal}}$, for any $\alpha \in (\alpha_{\mathrm{FM}}, 1]$, the union and Chernoff bounds give $\mathbb{P}(\mathrm{OPT}(F) \ge \alpha) \le p^n \exp(-m D_{\mathrm{KL}}(\alpha \| \rho_p)) = \exp(-m(D_{\mathrm{KL}}(\alpha \| \rho_p) - D_{\mathrm{KL}}(\alpha_{\mathrm{FM}} \| \rho_p))) < 1$ (note that at the exact root $\alpha = \alpha_{\mathrm{FM}}$ this upper bound equals $1$, so stepping strictly above $\alpha_{\mathrm{FM}}$ to $\alpha \in (\alpha_{\mathrm{FM}}, 1]$ is required for a strictly nontrivial tail bound). Choosing $\alpha = \alpha_\epsilon$ where $D_{\mathrm{KL}}(\alpha_\epsilon \| \rho_p) = \frac{n\ln p + \ln(1/\epsilon)}{m} < \ln(1/\rho_p)$ gives $\mathbb{P}(\mathrm{OPT}(F) \ge \alpha_\epsilon) \le \epsilon$, certifying both finite-size existence and $1 - \epsilon$ high-probability strict integrality gaps $1/\alpha_\epsilon > 1$ (and exponential tails $1 - e^{-\Omega_\delta(m)}$ when $R \le c/\ln p$ with $c < \ln 2$).

*Remark 2.1 (Sharpness of the $\lceil (n+1)/2 \rceil$ Degree Threshold and Why Level-$n$ Projection Consistency Does Not Imply Code-Ideal Feasibility).* The scoping of the level-$n$ Sherali–Adams result to projection consistency (and of SoS to total-degree cutoff $k \le \lfloor n/2 \rfloor$) is strictly necessary: $\mu_{\mathrm{prod}}$ **violates** degree-$\lceil (n+1)/2 \rceil$ elements of the code ideal $I(C)$ even though $\lceil (n+1)/2 \rceil \le n$. Concretely, take $p = 101$ and $n = 10$, let $h \in C^\perp$ be a dual codeword supported on rows $\{1, \dots, 11\}$, and split its support into $A = \{1, \dots, 6\}$ ($|A| = 6 = \lceil(n+1)/2\rceil$) and $B = \{7, \dots, 11\}$ ($|B| = 5$). The degree-$6$ polynomial $g_{\mathrm{zero}}(c) := \mathbf{1}\!\left[\sum_{y \in A} h_y c_y = 0\right] - \mathbf{1}\!\left[\sum_{y \in B} h_y c_y = 0\right]$ vanishes identically on every codeword $c \in C$ (since $\sum_{A} h_y c_y = -\sum_B h_y c_y$), so $g_{\mathrm{zero}} \in I(C)$ with $\deg(g_{\mathrm{zero}}) = 6 \le n = 10$. Yet for the balanced lists $F_y := h_y^{-1}\{\pm 1, \dots, \pm 25\}$ ($|F_y| = 50$) on $\{1, \dots, 11\}$, the independent variables $Z_y := h_y c_y \sim \mathrm{Unif}(\{\pm 1, \dots, \pm 25\})$ yield exact expectation
$$
\widetilde{\mathbb{E}}[g_{\mathrm{zero}}] = \mathbb{P}\!\left(\sum_{y \in A} Z_y \equiv 0 \pmod{101}\right) - \mathbb{P}\!\left(\sum_{y \in B} Z_y \equiv 0 \pmod{101}\right) = -\frac{266853}{390625000} \neq 0.
$$
Thus degree-$6$ code-ideal constraints (in either SoS or a code-ideal-augmented Sherali–Adams LP) already refute $\mu_{\mathrm{prod}}$ at $n = 10$, confirming that $\lfloor n/2 \rfloor = 5$ is the exact maximum total-degree cutoff for code-ideal blindness of $\mu_{\mathrm{prod}}$.

**Part 3.** For any $y \in \mathbb{F}_p^\times$,
$$
\mathbf{1}_{P_q(y) \in F_y} = \frac{r}{p} + \frac{1}{p} \sum_{k=1}^{p-1} \widehat{\mathbf{1}_{F_y}}(-k)\,\omega^{\sum_{j=0}^{n-1} (k y^j)\,q_j}.
$$
Since $k \in \mathbb{F}_p^\times$ and $y \in \mathbb{F}_p^\times$, every coordinate $k y^j$ ($j = 0, \dots, n-1$) is nonzero in $\mathbb{F}_p$. Hence every non-constant frequency vector $\xi^{(y, k)} = (k, k y, \dots, k y^{n-1}) \in \mathbb{F}_p^n$ has full Hamming weight $n$. $\square$

---

## 4. Theorem 3: Influence-to-Score Law and Explicit Sublinear-Degree Polynomial Barriers

We consider two natural product distributions over explicit balanced OPI instances $F = (F_1, \dots, F_m) \in \Omega^m$:
- **Uniform balanced distribution** $\nu_{\mathrm{bal}} := \bigotimes_{y \in \mathbb{F}_p^\times} \mathrm{Unif}\!\left(\binom{\mathbb{F}_p}{r}\right)$, with $\Omega = \binom{\mathbb{F}_p}{r}$ and single-coordinate baseline $\rho_p = \frac{r}{p} = \frac{p-1}{2p} < \frac{1}{2}$.
- **Boolean Sign-Flipped distribution** $\nu_{\mathrm{sign}}$: fix any two disjoint subsets $F_{+1}, F_{-1} \subset \mathbb{F}_p$ of size $r = (p-1)/2$ (leaving one excluded element $v^* \in \mathbb{F}_p \setminus (F_{+1} \cup F_{-1})$), sample $\sigma \sim \mathrm{Unif}(\{\pm 1\}^m)$, and set $F_y := F_{\sigma_y}$ (so $\Omega = \{\pm 1\}$ encodes only $m$ random bits).

For $F \in \Omega^m$ and $y \in \mathbb{F}_p^\times$, let $F^{\oplus y}$ denote the instance obtained by replacing coordinate $F_y$ with an independent copy $F'_y \sim \nu_y$ while keeping all other coordinates $F_{-y}$ fixed. For any randomized algorithm $A(F; R) \in C$ (with internal randomness $R$ independent of $F$), define the **row-influence** of coordinate $y$ and **total row-influence** by
$$
I_y(A) := \mathbb{E}_R\!\left[\mathbb{P}_{F, F'_y}\big(A(F; R) \neq A(F^{\oplus y}; R)\big)\right], \qquad \mathbf{I}(A) := \sum_{y \in \mathbb{F}_p^\times} I_y(A).
$$

**Theorem 3 (Influence-to-Score Law, Sublinear-Degree Polynomial Barrier, and Simplex Rigidity).** *Let $\nu \in \{\nu_{\mathrm{bal}}, \nu_{\mathrm{sign}}\}$, and write $\rho_\nu := \rho_p$ for $\nu_{\mathrm{bal}}$ and $\rho_\nu := \frac{1}{2}$ for $\nu_{\mathrm{sign}}$.*

1. **(Exact Influence-to-Score Law.)** *For **every** randomized algorithm $A : \Omega^m \to C$,*
   $$
   \mathbb{E}_{F \sim \nu,\, R}\big[s_F(A(F; R))\big] \le \rho_\nu + \frac{1}{m}\,\mathbf{I}(A).
   $$
   *In particular, any algorithm achieving expected satisfaction $\ge 0.55 + \delta$ must have total row-influence $\mathbf{I}(A) \ge (0.05 + \delta) m$ (and matching DQI's $\frac{1}{2} + \frac{\sqrt{19}}{20}$ requires $\mathbf{I}(A) \ge \frac{\sqrt{19}}{20} m \approx 0.2179\,m$).*
2. **(Explicit sublinear-degree polynomial barrier in evaluation space.)** *Let $f : \Omega^m \to \mathbb{R}^{m \times p}$ be any function of row-degree at most $D$ (i.e., its Efron–Stein / Hoeffding orthogonal decomposition $f(F) = \sum_{S \subseteq [m]} f_S(F_S)$ satisfies $f_S \equiv 0$ for $|S| > D$; in particular, every polynomial of total degree $\le D$ in the explicit $m \times p$ binary matrix $M$ or in $\sigma \in \{\pm 1\}^m$ has row-degree $\le D$). Suppose $\mathbb{E}[\|f(F)\|_F^2] \le C_0 m$, and suppose $f(F)$ rounds to a codeword $A(F) \in C$ such that*
   $$
   \mathbb{P}\big(\|f(F) - X_{A(F)}\|_F \le \eta\sqrt{m}\big) \ge 1 - \epsilon,
   $$
   *where $0 \le \eta < \sqrt{\frac{1 - n/m + 1/m}{2}}$ and $\gamma := \sqrt{2(1 - n/m + 1/m)} - 2\eta > 0$. Then*
   $$
   \mathbb{E}_{F \sim \nu}\big[s_F(A(F))\big] \le \rho_\nu + \frac{2 C_0 D}{\gamma^2 m} + 2\epsilon.
   $$
   *Consequently, whenever $\epsilon = o(1)$ and $\frac{C_0 D}{\gamma^2 m} = o(1)$, we have $\mathbb{E}[s_F(A(F))] \le \frac{1}{2} + o(1)$ — strictly below Prange's $0.55$. In particular, for any fixed positive rounding margin $\eta \le \sqrt{\frac{1 - R}{2}} - \delta_0$ (with a fixed constant $\delta_0 > 0$, ensuring $\gamma \ge 2\delta_0 = \Omega(1)$), $C_0 = O(1)$, $\epsilon = o(1)$, and any sublinear row-degree $D = o(m)$ (including all $\mathrm{poly}(\log p)$-degree and even $p^{0.99}$-degree polynomials in the explicit input table), $\mathbb{E}[s_F(A(F))] \le \frac{1}{2} + o(1)$. (By contrast, at the boundary radius $\eta = \sqrt{(1-R)/2}$—e.g. $\eta = \sqrt{0.45}$ at $R = 0.1$—the strict finite-$m$ inequality $\eta < \sqrt{\frac{1-R+1/m}{2}}$ still holds, but $\gamma = \sqrt{2(1-R+1/m)} - \sqrt{2(1-R)} = \Theta(1/m)$, so $\frac{2 C_0 D}{\gamma^2 m} = \Theta(C_0 D m)$ does not vanish without a sufficient margin $\gamma = \omega(\sqrt{C_0 D / m})$.)*
3. **(Exact $0.55$ barrier for exact row-degree-$1$ information-set/coefficient maps and $n$-row juntas.)** *Let $g : \Omega^m \to \{e_0, \dots, e_{p-1}\}^n \subset \mathbb{R}^{n \times p}$ be any exact row-degree-$1$ (row-additive) map outputting $n$ field symbols (either the $n$ coefficients of $P \in \mathbb{F}_p[x]_{<n}$ or its evaluations on a fixed information set $S$ of size $n$), followed by exact Reed–Solomon interpolation to $P(F) \in C$. Then each of the $n$ output symbols depends on at most one row $y \in \mathbb{F}_p^\times$, so $P(F)$ is an $n$-row junta, and*
   $$
   \mathbb{E}_{F \sim \nu}\big[s_F(P(F))\big] \le \frac{n}{m} + \left(1 - \frac{n}{m}\right)\rho_\nu.
   $$
   *This bound is tight (attained by deterministic Prange $v_x = \min F_x$ on $\nu_{\mathrm{bal}}$) and caps the expected score at $0.55 - O(1/p)$ for $n/m = 1/10$.*

*Proof.*

**Part 1.** Fix the internal randomness $R$ and any coordinate $y \in \mathbb{F}_p^\times$. Because $F^{\oplus y}$ replaces $F_y$ with an independent draw $F'_y$, the output codeword $A(F^{\oplus y}; R)$ is independent of $F_y$, so $\mathbb{P}_{F, F'_y}(A(F^{\oplus y}; R)_y \in F_y) \le \rho_\nu$ (equal to $\rho_p$ for $\nu_{\mathrm{bal}}$, and equal to $\frac{1}{2}\mathbb{P}(A(F^{\oplus y}; R)_y \neq v^*) \le \frac{1}{2}$ for $\nu_{\mathrm{sign}}$). Pointwise,
$$
\mathbf{1}_{A(F; R)_y \in F_y} - \mathbf{1}_{A(F^{\oplus y}; R)_y \in F_y} \le \mathbf{1}_{A(F; R)_y \neq A(F^{\oplus y}; R)_y} \le \mathbf{1}_{A(F; R) \neq A(F^{\oplus y}; R)}.
$$
Taking expectation over $(F, F'_y, R)$ and averaging over $y \in \mathbb{F}_p^\times$ yields $\mathbb{E}[s_F(A(F; R))] \le \rho_\nu + \frac{1}{m}\sum_y I_y(A)$.

**Part 2.** Expand $f(F) = \sum_{|S| \le D} f_S(F_S)$ in the unique orthogonal Efron–Stein / Hoeffding decomposition over the $m$ independent coordinates of $\nu$ (where $\mathbb{E}[f_S(F_S) \mid F_{S \setminus \{i\}}] = 0$ for all $i \in S$, and $\mathbb{E}[\langle f_S, f_T \rangle] = 0$ for $S \neq T$). For each $y \in \mathbb{F}_p^\times$, $f(F) - f(F^{\oplus y}) = \sum_{S \ni y} (f_S(F_S) - f_S(F_S^{\oplus y}))$. Distinct $S \neq T$ containing $y$ remain orthogonal because any $i \in S \triangle T$ satisfies $i \neq y$ and conditioning on $F_{-i}$ annihilates the inner product; for $S = T \ni y$, conditioning on $F_{S \setminus \{y\}}$ yields $\mathbb{E}[\langle f_S(F_S), f_S(F_S^{\oplus y}) \rangle] = 0$. Therefore,
$$
\mathbb{E}\!\left[\|f(F) - f(F^{\oplus y})\|_F^2\right] = 2 \sum_{S \ni y} \mathbb{E}\!\left[\|f_S(F_S)\|_F^2\right],
$$
and summing over all $y \in \mathbb{F}_p^\times$ gives the exact identity
$$
\sum_{y \in \mathbb{F}_p^\times} \mathbb{E}\!\left[\|f(F) - f(F^{\oplus y})\|_F^2\right] = 2 \sum_{|S| \le D} |S|\,\mathbb{E}\!\left[\|f_S(F_S)\|_F^2\right] \le 2 D\,\mathbb{E}\!\left[\|f(F)\|_F^2\right] \le 2 C_0 D m.
$$
Let $G(F) := \{\|f(F) - X_{A(F)}\|_F \le \eta\sqrt{m}\}$, so $\mathbb{P}(\neg G(F)) = \mathbb{P}(\neg G(F^{\oplus y})) \le \epsilon$, and define $E_y := \{A(F) \neq A(F^{\oplus y})\} \cap G(F) \cap G(F^{\oplus y})$. Because $d(C) = m - n + 1$, any two distinct codewords $c_1 \neq c_2 \in C$ satisfy $\|X_{c_1} - X_{c_2}\|_F \ge \sqrt{2(m - n + 1)}$. By the triangle inequality, on $E_y$,
$$
\|f(F) - f(F^{\oplus y})\|_F \ge \sqrt{2(m - n + 1)} - 2\eta\sqrt{m} = \gamma\sqrt{m}.
$$
Hence $\gamma^2 m \sum_y \mathbb{P}(E_y) \le 2 C_0 D m$, giving $\frac{1}{m}\sum_y \mathbb{P}(E_y) \le \frac{2 C_0 D}{\gamma^2 m}$. Since $I_y(A) \le \mathbb{P}(E_y) + \mathbb{P}(\neg G(F)) + \mathbb{P}(\neg G(F^{\oplus y})) \le \mathbb{P}(E_y) + 2\epsilon$, Part 1 implies $\mathbb{E}[s_F(A(F))] \le \rho_\nu + \frac{2 C_0 D}{\gamma^2 m} + 2\epsilon$.

**Part 3 (Simplex Parallelogram Rigidity).** Let $h(F) = h_0 + \sum_{y \in \mathbb{F}_p^\times} h^{(y)}(F_y) \in \{e_0, \dots, e_{p-1}\}$ be one of the $n$ row-additive coordinate maps. Suppose for contradiction that $h$ depends non-trivially on two distinct rows $y_1 \neq y_2$, so there exist $a, a', b, b' \in \Omega$ with $\Delta_1 := h^{(y_1)}(a') - h^{(y_1)}(a) \neq 0$ and $\Delta_2 := h^{(y_2)}(b') - h^{(y_2)}(b) \neq 0$. Fixing all rows $y \notin \{y_1, y_2\}$ arbitrarily and setting $u_0 := h(F)|_{(a,b)}$, all four vectors $u_0$, $u_1 := u_0 + \Delta_1$, $u_2 := u_0 + \Delta_2$, and $u_3 := u_0 + \Delta_1 + \Delta_2$ must lie in $\{e_0, \dots, e_{p-1}\}$ and satisfy $u_0 + u_3 = u_1 + u_2$. By linear independence of $\{e_0, \dots, e_{p-1}\}$, the unordered pair $\{u_0, u_3\}$ must equal $\{u_1, u_2\}$, forcing $u_0 \in \{u_1, u_2\}$, which contradicts $\Delta_1 \neq 0$ and $\Delta_2 \neq 0$. Thus each of the $n$ output symbols depends on at most one row $y = \pi(j)$, so $P(F)$ depends on a subset $U \subseteq \mathbb{F}_p^\times$ of size $|U| \le n$. On all $m - |U|$ coordinates $y \notin U$, $P(F)$ is independent of $F_y$, so $\mathbb{P}(P(F)_y \in F_y) \le \rho_\nu$; on $U$, the hit probability is at most $1$. Averaging over $y$ gives $\mathbb{E}[s_F(P(F))] \le \frac{|U|}{m} + \left(1 - \frac{|U|}{m}\right)\rho_\nu \le \frac{n}{m} + \left(1 - \frac{n}{m}\right)\rho_\nu$. $\square$

---

## 5. Theorem 4: Exact Non-Asymptotic $K$-Tuple Overlap Gap Property ($K$-OGP) at the Prange Threshold $0.55$

Fix a subset $U \subseteq \mathbb{F}_p^\times$ of size $u = |U| \le \tau m$ ($\tau \in [0, 1)$), and let $F^{(1)}, \dots, F^{(K)}$ be $K$ instances drawn from $\nu \in \{\nu_{\mathrm{bal}}, \nu_{\mathrm{sign}}\}$ coupled to agree identically on $U$ ($F^{(1)}|_U = \dots = F^{(K)}|_U$) and be independent on $\bar{U} := \mathbb{F}_p^\times \setminus U$. Define the binary KL divergence $D_{\mathrm{KL}}(a \| b) := a \ln\frac{a}{b} + (1 - a)\ln\frac{1 - a}{1 - b}$, and for any two codewords $P_1, P_2 \in C$, define their normalized Hamming overlap $\mathrm{ov}(P_1, P_2) := \frac{1}{m}|\{y \in \mathbb{F}_p^\times : P_1(y) = P_2(y)\}|$.

**Theorem 4 (Sharp $K$-OGP and Exponential Output-Instability Barrier at $0.55$).** *Let $p \ge 5$ be an odd prime, $m = p - 1$, $1 \le n \le m - 1$, $R = n/m$, and $\nu \in \{\nu_{\mathrm{bal}}, \nu_{\mathrm{sign}}\}$.*

1. **(Non-asymptotic $K$-OGP threshold at $\frac{1+\tau}{2}$.)** *For any $\tau \in [0, 1)$, any $U \subseteq \mathbb{F}_p^\times$ with $|U| = u \le \tau m$, any target score $\alpha \in \left(\frac{1 + \tau}{2}, 1\right]$ with $\gamma := \frac{\alpha - \tau}{1 - \tau} > \frac{1}{2}$, and every integer $K \ge 1$,*
   $$
   \mathbb{P}\!\left(\exists P \in C :\; \forall j \in [K],\; s_{F^{(j)}}(P) \ge \alpha\right) \le \exp\!\Big(n \ln p - K (1 - \tau) m\,D_{\mathrm{KL}}(\gamma \| 1/2)\Big).
   $$
   *In particular, under a **fixed positive gap** $\alpha - \frac{1 + \tau}{2} \ge \delta_0 > 0$ (with $1 - \tau \ge c_0 > 0$ bounded away from $0$, so $(1-\tau)D_{\mathrm{KL}}(\gamma \| 1/2) \ge 2\delta_0^2/(1-\tau) \ge 2\delta_0^2 > 0$), choosing $K = \Theta_{\delta_0, c_0}(\log p)$ drives this probability below $\exp(-\Omega_{\delta_0, c_0}(m \log p))$.*
2. **(Exponential instability barrier under a fixed positive gap and high-probability success.)** *Let $A(F; R) \in C$ be **any** (even computationally unbounded) randomized algorithm satisfying $\mathbb{P}_{F, R}(s_F(A(F; R)) \ge \alpha) \ge 1 - \epsilon$ with $\alpha > \frac{1 + \tau}{2}$. Let $\eta(U)$ denote the coupled stability probability*
   $$
   \eta(U) := \mathbb{P}\!\left(\mathrm{ov}\big(A(F^{(1)}; R_1),\, A(F^{(2)}; R_2)\big) \ge R \;\Big|\; F^{(1)}|_U = F^{(2)}|_U\right),
   $$
   *where $(R_1, R_2)$ are either identical (shared seed $R_1 = R_2 = R$) or independent random seeds. Then*
   $$
   \eta(U) \le 2\epsilon + \exp\!\left(-\frac{1}{2}(1 - \tau) m\,D_{\mathrm{KL}}(\gamma \| 1/2)\right).
   $$
   *In particular, when $\alpha - \frac{1+\tau}{2} \ge \delta_0 > 0$ (fixed positive gap, with $1 - \tau \ge c_0 > 0$) and $A$ succeeds with high probability ($\epsilon = o(1)$, or $\epsilon = e^{-\Omega(p)}$ for exponentially small stability), the exponential term is $e^{-\Omega_{\delta_0}(m)}$ and $\eta(U) \le 2\epsilon + e^{-\Omega_{\delta_0}(m)} \to 0$. At $R = 1/10$ and $\alpha = 0.55 + \delta$ (fixed $\delta > 0$), for every subset $U$ of size $\le \tau m$ with $\tau \le 0.1 + 2\delta - 2\delta_0$ (fixed $\delta_0 \in (0, \delta]$, including every information set $S$ of size $n = 0.1 m$ where Prange has exact stability $\eta(S) = 1$), any high-probability algorithm ($\epsilon = o(1)$) achieving $0.55 + \delta$ must jump to a distinct codeword at Hamming distance $\ge 0.9 m$ with probability $\ge 1 - 2\epsilon - e^{-\Omega_{\delta_0}(p)}$.*
3. **(Corollary: Fixed-set or nonanticipative bounded-freedom adaptive Prange barrier up to $2^{o(p)}$ search.)** *Suppose an algorithm fixes a subset $S \subset \mathbb{F}_p^\times$ of size $n - k$ ($0 \le k \le n$) in advance—or more generally selects $S = \{x_1, \dots, x_{n-k}\}$ and values $v_S \in \prod_{x \in S} F_x$ **nonanticipatively** (at each step $j = 1, \dots, n - k$, $x_j \in \mathbb{F}_p^\times \setminus \{x_1, \dots, x_{j-1}\}$ is a measurable function of the transcript $\mathcal{T}_{j-1} = (x_1, F_{x_1}, \dots, x_{j-1}, F_{x_{j-1}})$ and independent randomness, and finally $v_S$ is a measurable function of $\mathcal{T}_{n-k}$)—and then maximizes $s_F(P)$ exhaustively over **all** $p^k$ polynomials $P \in \mathbb{F}_p[x]_{<n}$ satisfying $P|_S = v_S$. Then for every $t > 0$,*
   $$
   \mathbb{P}\!\left(\max_{P|_S = v_S} s_F(P) \ge \frac{n - k}{m} + \left(1 - \frac{n - k}{m}\right)\!\left(\frac{1}{2} + \sqrt{\frac{k \ln p + t}{2(m - n + k)}}\right)\right) \le e^{-t}.
   $$
   *Equivalently, with probability at least $1 - e^{-t}$,*
   $$
   \max_{P|_S = v_S} s_F(P) \le \frac{1 + R}{2} + \sqrt{\frac{k \ln p + t}{2(m - n + k)}}.
   $$
   *Hence for every $k = o(p / \ln p)$ (allowing exhaustive search over $p^k = 2^{o(p)}$ polynomials) and any $t = t(p) \to \infty$ with $t = o(p)$, the maximum achievable satisfaction fraction is at most $\frac{1 + R}{2} + O\!\left(\sqrt{\frac{k \ln p + t}{p}}\right) = \frac{1 + R}{2} + o(1)$ (i.e., $0.55 + o(1)$ as $R \to 0.1$) with probability $1 - e^{-t} = 1 - o(1)$. (Retaining $t$ in the error term is essential: at $k = 0$ on $\nu_{\mathrm{bal}}$, a fixed completion has $\operatorname{Bin}(m - n, r/p)$ off-set hits, so exceeding $\frac{1+R}{2}$ has probability $\to \frac{1}{2}$ rather than $o(1)$.)*

*Proof.*

**Part 1.** Fix any $P \in C$. For each $j \in [K]$, the event $s_{F^{(j)}}(P) \ge \alpha$ implies that $P$ satisfies at least $\alpha m - u$ constraints among the $m - u$ points of $\bar{U}$. Since $u \le \tau m$ and $\alpha \le 1$, we have $m - u \ge (1 - \tau) m$ and
$$
\gamma_{m, u} := \frac{\alpha m - u}{m - u} = 1 - \frac{(1 - \alpha) m}{m - u} \ge 1 - \frac{(1 - \alpha) m}{(1 - \tau) m} = \frac{\alpha - \tau}{1 - \tau} = \gamma > \frac{1}{2}.
$$
Conditioned on $F^{(1)}|_U$, the hits $\{\mathbf{1}_{P(y) \in F_y^{(j)}} : y \in \bar{U},\, j \in [K]\}$ are mutually independent Bernoulli variables with success probability at most $\frac{1}{2}$ (specifically $\rho_p = \frac{p-1}{2p} < \frac{1}{2}$ under $\nu_{\mathrm{bal}}$, and $\le \frac{1}{2}$ under $\nu_{\mathrm{sign}}$). By the Chernoff–Sanov binomial tail bound and the strict monotonicity of $b \mapsto D_{\mathrm{KL}}(\gamma_{m, u} \| b)$ on $(0, \gamma_{m, u})$ (since $\frac{\partial}{\partial b}D_{\mathrm{KL}}(\gamma \| b) = \frac{b - \gamma}{b(1-b)} < 0$):
$$
\mathbb{P}\!\left(\forall j \in [K],\; s_{F^{(j)}}(P) \ge \alpha\right) \le \exp\!\Big(-K(m - u)\,D_{\mathrm{KL}}(\gamma_{m, u} \| 1/2)\Big) \le \exp\!\Big(-K(1 - \tau) m\,D_{\mathrm{KL}}(\gamma \| 1/2)\Big).
$$
Taking a union bound over all $|C| = p^n$ codewords yields Part 1.

**Part 2.** Because $d(C) = m - n + 1$, any two distinct polynomials $P_1 \neq P_2 \in C$ agree on at most $n - 1$ points, so $\mathrm{ov}(P_1, P_2) \ge R = n/m \iff P_1 = P_2$. Let $\mathcal{W}$ denote the shared conditioning information: $\mathcal{W} = (F|_U, R)$ in the shared-seed case, or $\mathcal{W} = F|_U$ in the independent-seed case. Define the conditional good-output probabilities
$$
q_P(\mathcal{W}) := \mathbb{P}\big(A(F; R) = P \;\wedge\; s_F(P) \ge \alpha \;\big|\; \mathcal{W}\big), \qquad P \in C.
$$
Set $S(\mathcal{W}) := \sum_{P \in C} q_P(\mathcal{W}) \le 1$. By the union bound,
$$
\mathbb{E}_{\mathcal{W}}\!\left[\sum_{P \in C} q_P(\mathcal{W})^2\right] = \mathbb{P}\big(A(F^{(1)}) = A(F^{(2)}) \;\wedge\; s_{F^{(1)}}(A(F^{(1)})) \ge \alpha \;\wedge\; s_{F^{(2)}}(A(F^{(2)})) \ge \alpha\big) \ge \eta(U) - 2\epsilon.
$$
For any integer $K \ge 2$ and any sub-probability vector $(q_P)$ with $0 < S = \sum_P q_P \le 1$, let $Z$ take value $q_P / S$ with probability $q_P / S$; by convexity of $z \mapsto z^{K-1}$ on $[0, \infty)$ (Jensen's inequality),
$$
\sum_{P \in C} \left(\frac{q_P}{S}\right)^K = \mathbb{E}[Z^{K-1}] \ge (\mathbb{E}[Z])^{K-1} = \left(\sum_{P \in C} \left(\frac{q_P}{S}\right)^2\right)^{K-1} \implies \sum_{P \in C} q_P^K \ge \frac{1}{S^{K-2}}\left(\sum_{P \in C} q_P^2\right)^{K-1} \ge \left(\sum_{P \in C} q_P^2\right)^{K-1}
$$
(which also holds trivially when $S = 0$). Applying Jensen's inequality a second time over $\mathcal{W}$ gives
$$
\mathbb{P}\!\left(\exists P \in C : \forall j \in [K],\; s_{F^{(j)}}(P) \ge \alpha\right) \ge \mathbb{E}_{\mathcal{W}}\!\left[\sum_{P \in C} q_P(\mathcal{W})^K\right] \ge \left(\mathbb{E}_{\mathcal{W}}\!\left[\sum_{P \in C} q_P(\mathcal{W})^2\right]\right)^{K-1} \ge \big(\max(0, \eta(U) - 2\epsilon)\big)^{K-1}.
$$
Now choose $K := \max\!\left(2,\; \left\lceil \frac{2 n \ln p}{(1 - \tau) m\,D_{\mathrm{KL}}(\gamma \| 1/2)} \right\rceil\right)$. Then $n \ln p \le \frac{1}{2} K (1 - \tau) m\,D_{\mathrm{KL}}(\gamma \| 1/2)$, so Part 1 bounds the left-hand side by $\exp\!\left(-\frac{1}{2} K (1 - \tau) m\,D_{\mathrm{KL}}(\gamma \| 1/2)\right)$. Taking $(K - 1)$-th roots and using $\frac{K}{K - 1} > 1$ gives
$$
\eta(U) - 2\epsilon \le \exp\!\left(-\frac{K}{2(K - 1)}(1 - \tau) m\,D_{\mathrm{KL}}(\gamma \| 1/2)\right) \le \exp\!\left(-\frac{1}{2}(1 - \tau) m\,D_{\mathrm{KL}}(\gamma \| 1/2)\right).
$$

**Part 3.** Under the fixed-$S$ or nonanticipative selection hypothesis, the joint law of $(\mathcal{T}_{n-k}, \{F_y\}_{y \notin S})$ factors as $\big(\prod_{j=1}^{n-k} \mathbb{P}(x_j \mid \mathcal{T}_{j-1})\,\nu_{x_j}(F_{x_j})\big) \prod_{y \notin S} \nu_y(F_y)$ (by induction on $j$, since $x_j$ never depends on unobserved lists). Hence, conditioned on the full selected-set transcript $\mathcal{T}_{n-k}$ (which deterministically fixes $S$ and $v_S$), the remaining $N := m - n + k$ unobserved lists $\{F_y\}_{y \notin S}$ retain their exact original independent laws $\bigotimes_{y \notin S} \nu_y$. For each of the $p^k$ polynomials $P \in \mathbb{F}_p[x]_{<n}$ satisfying $P|_S = v_S$, the hit count on $\bar{S}$ is stochastically dominated by $\operatorname{Bin}(N, 1/2)$. By Hoeffding's inequality and a union bound over all $p^k$ extensions, $\mathbb{P}(\max_{P|_S = v_S} \sum_{y \notin S} \mathbf{1}_{P(y) \in F_y} \ge N(1/2 + \varepsilon) \mid \mathcal{T}_{n-k}) \le p^k e^{-2 N \varepsilon^2} = e^{-t}$ for $\varepsilon = \sqrt{\frac{k \ln p + t}{2 N}}$. Taking expectation over $\mathcal{T}_{n-k}$ and noting $\frac{n-k}{m} + (1 - \frac{n-k}{m})\frac{1}{2} = \frac{1 + R}{2} - \frac{k}{2m} \le \frac{1+R}{2}$ completes the proof.

*Remark 4.1 (Necessity of a Fixed Positive Gap in Theorem 4(1)–(2)).* Without a fixed positive gap between $\alpha$ and $\frac{1+\tau}{2}$, the logarithmic $K$ and exponential instability conclusions fail even when $\alpha > \frac{1+\tau}{2}$ strictly. Take $\alpha = 0.6$, $R = 0.1$, and $|U| = \frac{m}{5} - 1$ (so $\tau = \frac{1}{5} - \frac{1}{m}$ and $\alpha - \frac{1+\tau}{2} = \frac{1}{2m} > 0$). Then $\gamma = \frac{0.4 + 1/m}{0.8 + 1/m} = \frac{1}{2} + \Theta(1/m)$, so $(1-\tau)m\,D_{\mathrm{KL}}(\gamma \| 1/2) = \Theta(1/m) \to 0$ and the instability bound approaches $1$. Indeed, for large $p$ ($p^{0.1} \gg 2^{0.2}$), a random instance $F$ admits (with probability $\to 1$) a codeword $P_0 = P_0(F|_U) \in C$ satisfying all $|U| = \frac{m}{5} - 1$ lists in $U$, as well as a full solution $P_{\mathrm{full}}(F)$ achieving score $1$. The algorithm that checks whether $s_F(P_0) \ge 0.6$ and otherwise falls back to $P_{\mathrm{full}}(F)$ succeeds with probability $\to 1$ ($\epsilon \to 0$), yet since $P_0$ requires only $\frac{2}{5}m + 1 = \frac{|\bar{U}| + 1}{2}$ hits on the independent complement $\bar{U}$ of size $\frac{4}{5}m + 1$, $\mathbb{P}(s_F(P_0) \ge 0.6 \mid F|_U) \to \frac{1}{2}$, giving coupled collision probability $\eta(U) \ge \frac{1}{4} - o(1)$ bounded away from $0$. $\square$

---

## 6. Theorem 5: Algorithmic Delineation — Centroid Reed–Solomon Decoding on Structured Subclasses

While Theorems 2–4 explain the classical intractability of unstructured and sign-flipped scalar OPI, rich algebraic subclasses of balanced OPI admit **explicit $\mathrm{poly}(p)$-time classical algorithms** that strictly beat $0.55$ — and even beat DQI's $0.717945$.

For any balanced list $F_y \subset \mathbb{F}_p$ of size $r = (p-1)/2$, since $\gcd(r, p) = 1$, its **field centroid**
$$
\mu(F_y) := r^{-1} \sum_{v \in F_y} v \in \mathbb{F}_p
$$
is well-defined and translation-equivariant: $\mu(F_0 + a) = \mu(F_0) + a \pmod p$ for every $F_0 \subset \mathbb{F}_p$ of size $r$ and every $a \in \mathbb{F}_p$.

**Theorem 5 (Centroid Reed–Solomon Decoding and Sharp Structured/Unstructured Delineation).** *Let $p \ge 5$ be an odd prime, $m = p - 1$, $r = (p-1)/2$, and $1 \le n \le m - 1$ with $R = n/m$.*

1. **(Worst-case corrupted shifted-shape OPI beyond $0.55$ and DQI.)** *Suppose $F = (F_y)_{y \in \mathbb{F}_p^\times}$ satisfies $F_y = F_0 + P^*(y)$ on an unknown subset $T \subseteq \mathbb{F}_p^\times$ of size $|T| = \gamma m$ (for an unknown balanced template $F_0 \subset \mathbb{F}_p$ of size $r$ and an unknown polynomial $P^* \in \mathbb{F}_p[x]_{<n}$), while the lists $F_y$ for $y \notin T$ are **completely arbitrary (adversarial)**. Whenever*
   $$
   \gamma > \frac{1 + R}{2} \quad \left(\text{at } R = \frac{1}{10},\; \gamma > 0.55\right),
   $$
   *running Berlekamp–Welch unique Reed–Solomon decoding on the centroid vector $(\mu(F_y))_{y \in \mathbb{F}_p^\times}$ and testing all $p$ constant shifts of the recovered polynomial runs in $O(p^3)$ deterministic classical time and outputs a polynomial $P \in \mathbb{F}_p[x]_{<n}$ satisfying*
   $$
   s_F(P) \ge \gamma > 0.55.
   $$
   *In particular, whenever $\gamma \ge 0.72$, this deterministic classical algorithm strictly exceeds DQI's worst-case guarantee $\frac{1}{2} + \frac{\sqrt{19}}{20} \approx 0.717945$.*
2. **(Quadratic-residue / Legendre and interval subclasses, and list-decoding regime.)** *For quadratic residues $F_0 = \mathrm{QR}_p = \{u^2 : u \in \mathbb{F}_p^\times\}$ ($|\mathrm{QR}_p| = (p-1)/2$), $\mu(\mathrm{QR}_p) = 0$ for all odd primes $p \ge 5$, so $\mu(\mathrm{QR}_p + P^*(y)) = P^*(y)$ exactly. More generally, if $F_y = F_0 + P^*(y)$ on $|T| = \gamma m$ points with $\gamma > \sqrt{R}$ ($\sqrt{0.1} \approx 0.3163$) and the remaining $(1 - \gamma) m$ lists are independent uniform balanced lists, Guruswami–Sudan list decoding of $(\mu(F_y))$ followed by testing all $p$ constant shifts of each candidate runs in $\mathrm{poly}(p)$ time and achieves expected satisfaction at least $\gamma + (1 - \gamma)\rho_p = \frac{1 + \gamma}{2} - O(1/p) > 0.658$ (and exceeds DQI's $0.717945$ whenever $\gamma > \frac{\sqrt{19}}{10} \approx 0.4359$).*
3. **(Complete centroid-agreement breakdown on uniform random OPI $\nu_{\mathrm{bal}}$.)** *Under the uniform balanced distribution $\nu_{\mathrm{bal}}$, the centroids $\mu(F_y)$ are i.i.d. uniform over $\mathbb{F}_p$ (since $F_y \mapsto F_y + 1$ shifts $\mu(F_y) \mapsto \mu(F_y) + 1$ and preserves $\mathrm{Unif}\!\left(\binom{\mathbb{F}_p}{r}\right)$). Hence the maximum agreement of any degree-$<n$ polynomial with $(\mu(F_y))$ is at most $O(n)$ with probability $1 - e^{-\Omega(n \log p)}$ (specifically, for any $c > 1$, $\mathbb{P}(\exists Q \in C : |\{y : Q(y) = \mu(F_y)\}| \ge c n) \le p^n \binom{m}{c n} p^{-c n} \le \left(\frac{e m}{c n}\right)^{c n} p^{-(c - 1)n} \to 0$ as $p \to \infty$), falling far below both the unique-decoding threshold $\frac{1+R}{2} m$ and the Johnson list-decoding threshold $\sqrt{R}\,m$.*

*Remark (Boolean Sign-Flipped OPI: Equal-Centroid Counterexample and Constant-Shift Score Bound).* Unlike $\nu_{\mathrm{bal}}$, centroid agreement does **not** necessarily fail on Boolean sign-flipped OPI $\nu_{\mathrm{sign}}$: for any odd prime $p \ge 5$, the quadratic residues $F_{+1} = \mathrm{QR}_p$ and nonresidues $F_{-1} = \mathrm{NQR}_p = \mathbb{F}_p^\times \setminus \mathrm{QR}_p$ are valid disjoint balanced sign lists of size $(p-1)/2$ that both satisfy $\mu(\mathrm{QR}_p) = \mu(\mathrm{NQR}_p) = 0$. Consequently, **every** sign pattern $\sigma \in \{\pm 1\}^m$ produces the all-zero centroid vector $\mu(F_y) \equiv 0$, which has $100\%$ centroid agreement with the zero polynomial $Q^* \equiv 0$ (and Berlekamp–Welch recovers $Q^* \equiv 0$ with zero remainder). However, because $\mu(F_y) \equiv 0$ reveals nothing about $\sigma$, the centroid decoder followed by testing all $p$ constant shifts $P \equiv c$ ($c \in \mathbb{F}_p$) achieves exact OPI score
$$
\max_{c \in \mathbb{F}_p} s_F(c) = \frac{\max\big(\#\{y : \sigma_y = +1\},\; \#\{y : \sigma_y = -1\}\big)}{m},
$$
which under $\sigma \sim \mathrm{Unif}(\{\pm 1\}^m)$ satisfies $\mathbb{P}(\max_{c \in \mathbb{F}_p} s_F(c) \ge \frac{1}{2} + t) \le 2 e^{-2 m t^2}$ by Hoeffding's inequality — concentrating around $\frac{1}{2}$ and falling strictly below Prange's bound $R + (1-R)\frac{p-1}{2p}$ with probability $1 - e^{-\Omega(m)}$. The same exact constant-shift score bound holds for any disjoint balanced sign pair $(F_{+1}, F_{-1})$ with $\mu(F_{+1}) = \mu(F_{-1})$.

*Proof.*

**Part 1.** For every $y \in T$, $\mu(F_y) = \mu(F_0) + P^*(y) = Q^*(y)$, where $Q^*(x) := P^*(x) + \mu(F_0) \in \mathbb{F}_p[x]_{<n}$. Thus the received word $(\mu(F_y))_{y \in \mathbb{F}_p^\times}$ differs from the Reed–Solomon codeword $(Q^*(y))_{y \in \mathbb{F}_p^\times} \in C$ in at most $e := m - |T| = (1 - \gamma) m < \frac{m - n}{2} = \frac{d(C) - 1}{2}$ positions. Berlekamp–Welch decoding therefore recovers $Q^*$ uniquely in $O(m^3) = O(p^3)$ field operations. Picking any $v_0 \in F_0$ (unknown to the algorithm) corresponds to a constant shift $c_0 = \mu(F_0) - v_0 \in \mathbb{F}_p$ such that $P_{c_0}(y) := Q^*(y) - c_0 = P^*(y) + v_0 \in F_0 + P^*(y) = F_y$ for all $y \in T$. Evaluating $s_F(Q^* - c)$ over all $c \in \mathbb{F}_p$ takes $O(p^2)$ time and returns a polynomial with $s_F(P) \ge s_F(P_{c_0}) \ge |T|/m = \gamma$.

**Part 2.** For $p \ge 5$, choose a quadratic non-residue $g \in \mathbb{F}_p^\times \setminus \mathrm{QR}_p$ (or any $a^2 \neq 1$, which exists since $|\mathrm{QR}_p| = (p-1)/2 \ge 2$). Multiplying $\mathrm{QR}_p$ by $a^2 \in \mathrm{QR}_p \setminus \{1\}$ permutes $\mathrm{QR}_p$, so $a^2 \sum_{v \in \mathrm{QR}_p} v = \sum_{v \in \mathrm{QR}_p} v$, forcing $\sum_{v \in \mathrm{QR}_p} v = 0$ and $\mu(\mathrm{QR}_p) = 0$. In the list-decoding regime $\gamma > \sqrt{R}$, the Guruswami–Sudan algorithm returns in $\mathrm{poly}(p)$ time a polynomial-size list containing $Q^* = P^* + \mu(F_0)$. For each $v_0 \in F_0$, $P_{v_0}(x) := P^*(x) + v_0$ satisfies all $\gamma m$ coordinates in $T$ and hits each remaining independent uniform list $F_y$ ($y \notin T$) with probability $\rho_p$; thus the best constant shift among $Q^* - c$ ($c \in \mathbb{F}_p$) has expected score at least $\gamma + (1 - \gamma)\rho_p$.

**Part 3.** Under $\nu_{\mathrm{bal}}$, for each $y$, the cyclic shift bijection $F_y \mapsto F_y + 1$ preserves the uniform distribution over $\binom{\mathbb{F}_p}{r}$ and shifts $\mu(F_y) \mapsto \mu(F_y) + 1 \pmod p$, proving that $\mu(F_y) \sim \mathrm{Unif}(\mathbb{F}_p)$ independently across $y \in \mathbb{F}_p^\times$. For any fixed $Q \in C$ and integer $k \ge 1$, the probability that $Q(y) = \mu(F_y)$ on at least $k$ points is at most $\binom{m}{k} p^{-k}$. Taking a union bound over all $p^n$ polynomials $Q \in C$ with $k = \lceil c n \rceil$ ($c > 1$) yields
$$
\mathbb{P}\!\left(\exists Q \in C : |\{y : Q(y) = \mu(F_y)\}| \ge c n\right) \le p^n \binom{m}{\lceil c n \rceil} p^{-\lceil c n \rceil} \le \left(\frac{e}{c R}\right)^{\lceil c n \rceil} p^{-(c - 1)n} \to 0
$$
exponentially fast in $n \ln p$ as $p \to \infty$ (for $R = 1/10$ and $c = 2$, the bound is $(10 e / 2)^{2n} p^{-n} = (184.9 / p)^n \to 0$ for all $p > 185$). $\square$

---

## 7. Independent Computational Verification Summary

All five theorems are independently verified by the standalone zero-dependency script `submission/verify.py` (runnable under `python3 -B -I` in under 30 seconds), which performs:

1. **Theorem 1:** Exhaustive verification of $\max_{|F|=r,\,a \neq 0} |\phi_F(a)| = \beta_p$ over all $\binom{p}{(p-1)/2}$ balanced subsets for $p \in \{5, 7, 11, 13\}$; exact rational (`fractions.Fraction`) enumeration of all $r^n$ Prange draws for $p \in \{7, 11\}$ confirming the worst-case mean and pairwise covariance bounds; execution of the $O(nmp)$ deterministic FFT derandomizer on $p \in \{41, 61, 101\}$ across random, adversarial-interval, shifted-QR, and sign-flipped instances; negative controls verifying deterministic min-element Prange collapses to $s = 0.1000$ at $p = 101$ and the $\mathbb{F}_{2^4}$ trace-hyperplane counterexample achieves exact $0$ hit probability over all $8^n$ draws.
2. **Theorem 2:** Exact verification of Fourier character orthonormality on $C$ for $|\mathrm{supp}(\alpha)| \le \lfloor n/2 \rfloor$, explicit construction of a nonzero real $g^* \in I(C)$ of exact degree $\lceil (n+1)/2 \rceil$ (and negative control showing orthonormality fails at $\lceil (n+1)/2 \rceil$), exact full-weight-$n$ verification in coefficient space, and certified SoS integrality gaps for $p \in \{101, 211, 401, 521, 1009\}$.
3. **Theorem 3:** Exact enumeration over all $2^6 = 64$ Boolean Sign-Flipped instances at $p = 7, n = 2$ verifying the Influence-to-Score Law and exact Efron–Stein identity; numerical certification of the evaluation-space low-degree score bound $< 0.55$ at $(p, D) \in \{(1009, 9), (4001, 63), (10007, 100), (100003, 316)\}$; negative control verifying ball-overlap failure when $\eta \ge \sqrt{(1-R)/2}$.
4. **Theorem 4:** Certified outward-rounded computation of $D_{\mathrm{KL}}(\gamma \| \rho_p) > D_{\mathrm{KL}}(\gamma \| 1/2)$, $K(p, \delta)$, and exponential instability upper bounds $\eta_{\max}(p, \delta)$ at $\tau = 0.1$ across $p \in \{101, 211, 401, 521, 1009, 2003, 10007\}$; stress tests of the sub-probability Jensen inequality (plus negative control with $\sum q_i > 1$).
5. **Theorem 5:** Exact $\mathbb{F}_p$ Berlekamp–Welch centroid decoding on corrupted shifted-QR and shifted-interval OPI at $p \in \{61, 101\}$ with $\gamma \in \{0.58, 0.75\}$ achieving exact recovery and satisfaction scores strictly exceeding both $0.55$ and DQI's $0.717945$, paired with a uniform-random centroid breakdown check AND an explicit check of the equal-centroid sign-flipped $(\mathrm{QR}_p, \mathrm{NQR}_p)$ example (confirming $100\%$ centroid agreement with $Q \equiv 0$ alongside constant-shift OPI score concentrating near $0.50 < 0.55$).

---

## References

1. S. P. Jordan, N. Shutty, M. Wootters, A. Zalcman, A. Schmidhuber, R. King, S. V. Isakov, T. Khattar, and R. Babbush, *Optimization by Decoded Quantum Interferometry*, Nature **646**, 831–837 (2025), https://arxiv.org/abs/2408.08292.
2. Y. Sun and M. Wootters, *On Worst-Case Optimal Polynomial Intersection*, https://arxiv.org/abs/2604.09533 (2026).
3. S. Horinaga and T. Yamakawa, *Worst-Case Quantum Algorithm for Optimal Polynomial Intersection Beyond Decoded Quantum Interferometry*, https://arxiv.org/abs/2607.14650 (2026).
4. M. J. Kramer, E. Gil-Fuster, B. D. M. Jones, J. Eisert, and F. J. Schreiber, *A provable quantum advantage for approximate optimization via decoded quantum interferometry*, https://arxiv.org/abs/2610.02145 (2026).
5. P. Kammerlander, T. E. O'Brien, R. King, et al., *The Compendium of Super-Quadratic Computational Quantum Advantages*, https://arxiv.org/abs/2610.32595 (2026).
