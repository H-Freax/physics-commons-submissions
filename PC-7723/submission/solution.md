# Partial Resolution of PC-7723: Non-Oracle Quantum–Classical Separations for Polynomial-Size-Field OPI via Logarithmic-Genus Hyperelliptic Jacobians, and Structural Barriers for Scalar Prime Fields

**Problem:** [PC-7723](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7723) — *Quantum-classical running-time separation for scalar polynomial intersection over polynomial-size prime fields*  
**Claim:** Partial result (explicit non-oracle polynomial-field-size separations for **scalar OPI over quadratic extension fields $\mathbb{F}_{p^2}$** with $q = p^2 = \Theta(n^2)$ and for **2-folded OPI over linear-size prime fields $\mathbb{F}_p$** with $p = \Theta(n)$, together with four rigorous structural barrier theorems pinpointing the remaining obstruction to scalar $m=1$ prime-field OPI).

---

## 1. Executive Summary & Comparison to Prior Work

Scalar Optimal Polynomial Intersection (OPI) over a finite field $\mathbb{F}_q$ fixes $n$ distinct evaluation points $\alpha_1, \dots, \alpha_n \in \mathbb{F}_q$, a degree bound $k < n$ (rate $R = k/n$), and explicit acceptance lists $S_1, \dots, S_n \subset \mathbb{F}_q$. A candidate is a polynomial $Q \in \mathbb{F}_q[X]$ with $\deg Q < k$, scored by
$$s(Q) \;=\; \frac{1}{n}\big|\{i \in [n] : Q(\alpha_i) \in S_i\}\big|.$$
When $q = \mathrm{poly}(n)$, every list $S_i$ can be written out explicitly as a truth table of total size $n \cdot q = \mathrm{poly}(n)$ bits, eliminating membership oracles and rendering query lower bounds inapplicable.

Previously, the only proven quantum–classical separations for OPI and its folded variants required **both** a random membership oracle **and** superpolynomial alphabet size:

| Construction | Field / Alphabet | Folding $m$ | Oracle needed? | Classical hardness basis | Quantum solver |
| :--- | :--- | :---: | :---: | :--- | :--- |
| Yamakawa–Zhandry (2024) | $\Sigma = \mathbb{F}_q^{m+2}$, $\|\Sigma\| = \exp(\Theta(m\log m))$ | $m = \Theta(\sqrt{q})$ (growing) | Yes (ROM) | Unconditional query bound | YZ / QFT decoding |
| Sun–Wootters (`arXiv:2610.12357`, Thm 1.14/7.7) | Prime $\mathbb{F}_p$, $p = \exp(\Theta((\log n)^4\log\log n))$ | $m = 1$ (scalar) | Yes (membership oracle) | Unconditional query bound (via YZ) | YZ reduction |
| **Theorem 1 (this work)** | **Quadratic extension $\mathbb{F}_{p^2}$, $q = p^2 = \Theta(n^2)$** | **$m = 1$ (scalar)** | **None (explicit lists)** | **Hyperelliptic DLP at $h = \lfloor\frac{1}{150}\log_2 p\rfloor$** | **Shor + Weil-equidistributed $K$-tree + Riemann–Roch** |
| **Theorem 2 (this work)** | **Prime field $\mathbb{F}_p$, $p = \Theta(n)$** | **$m = 2$ (constant)** | **None (explicit lists)** | **Hyperelliptic DLP at $h = \lfloor\frac{1}{150}\log_2 p\rfloor$** | **Shor + Weil-equidistributed $K$-tree + Riemann–Roch** |
| PC-7723 target (remaining open case) | Prime field $\mathbb{F}_p$, $p = \mathrm{poly}(n)$ | $m = 1$ (scalar) | None (explicit lists) | Standard assumption or unconditional | Poly-time quantum |

### Main Results

1. **Theorem 1 (Scalar OPI over polynomial-size quadratic extension fields $\mathbb{F}_{p^2}$).**  
   Conditional on Assumption 2.3—namely (2.3a) the existence of an efficient parameter sampler $\mathsf{Gen}(p)$ producing genus $h = \lfloor \frac{1}{150}\log_2 p \rfloor$ hyperelliptic curves $C : Y^2 = F(X)$ over $\mathbb{F}_p$ with $F(0) \neq 0$ and a public prime-order subgroup $\langle G \rangle \subseteq \mathrm{Jac}(C)(\mathbb{F}_p)$ of known prime order $\ell$ and cofactor $f = |J|/\ell \le \frac{p}{24h}$, and (2.3b) polynomial-in-$p$ classical hardness of DLP on $\mathsf{Gen}(p)$ (where the best known classical algorithms—Pollard's $\rho$, Gaudry, Thériault, and Adleman–DeMarrais–Huang / Enge–Gaudry index calculus—require superpolynomial time $L_{p^h}[1/2] = p^{\Theta(\sqrt{\log\log p})} = n^{\omega(1)}$, and no $L[1/3]$ algorithm is known)—there is an explicit, non-oracle ensemble of **scalar** OPI instances over $\mathbb{F}_{p^2}$ ($q = p^2 = \Theta(n^2)$) with:
   - block length $n = \frac{p}{2}(1 - o(1))$,
   - degree bound $k = \Theta(n^{1/10}\log n)$ (rate $R = k/n = \Theta(n^{-9/10}\log n)$),
   - uniform list density $\rho = \frac{2(p-1)}{p^2} = \Theta(n^{-1})$,
   - satisfaction thresholds $s_Q = \frac{2k + h - 1}{n}$ and $s_C = \frac{2k + h - 1 - 1/2}{n}$ (so $s_Q > s_C$, with $s_Q$ attaining the exact algebraic maximum and exceeding the linear-algebra baseline $\frac{2k-1}{n}$ by $\frac{h}{n} = \Theta(\frac{\log n}{n})$),

   such that:
   - **(i) Quantum easiness (unconditional, zero heuristics):** A uniform polynomial-time quantum algorithm given only the explicit OPI instance $(p^2, k, \{\alpha_i\}, \{S_i\})$ recovers the curve and target divisor via rational reconstruction, computes Jacobian discrete logarithms via Shor/Cheung–Mosca, finds a distinct-support factor-base relation via an exact-independence half-width bucket-filtered $K$-tree (provably uniform via Bombieri–Weil + Pólya–Vinogradov character-sum bounds), and solves a $2k \times 2k$ Riemann–Roch linear system to output $Q \in \mathbb{F}_{p^2}[X]$ ($\deg Q < k$) with $s(Q) = s_Q$ with probability $1 - 2^{-\Omega(n)}$.
   - **(ii) Classical hardness (rigorous reduction):** Any randomized polynomial-time classical algorithm outputting $Q$ with $s(Q) \ge s_C$ with non-negligible probability yields a randomized polynomial-time classical algorithm solving the discrete logarithm problem in $\mathrm{Jac}(C)(\mathbb{F}_p)$ (via an unconditional random-self-reducibility span argument over any prime-order subgroup).

2. **Theorem 2 (2-Folded OPI over linear-size prime fields $\mathbb{F}_p$).**  
   Restricting evaluation points to $X_{\mathrm{QR}}^{(2)} = \{\alpha \in X_{\mathrm{QR}} \cap (\mathbb{F}_p^\times)^2 : u(\alpha) \neq 0\}$ (size $n^{(2)} = \frac{p}{4}(1 - o(1))$) and interleaving $(\tilde{A}, B)$ into a single prime-field polynomial $R(X) = \tilde{A}(X^2) + X B(X^2) \in \mathbb{F}_p[X]$ of degree $< 2k$ yields the exact same non-oracle quantum–classical separation for **2-folded OPI over prime fields $\mathbb{F}_p$ of linear size $p = \Theta(n)$**, reducing Yamakawa–Zhandry's growing folding parameter $m = \Theta(\sqrt{q})$ to the minimal constant $m = 2$ and eliminating the random oracle.

3. **Theorem 3 (Four Structural Barriers for Scalar Prime-Field OPI).**  
   We prove four rigorous obstructions explaining why the remaining single-step gap—from $\mathbb{F}_{p^2}$ (degree-2 extension) or 2-folded $\mathbb{F}_p$ to **scalar ($m=1$) prime-field $\mathbb{F}_p$**—defeats all standard approaches:
   - **(3a) Black-Box Meta-Obstruction for Post-Quantum Assumptions:** Under explicit non-rewinding black-box oracle-substitution hypotheses, any classical PPT black-box reduction breaking an assumption $\mathsf{A}$ from an explicit ($p = \mathrm{poly}(n)$) OPI ensemble whose query distribution is solved by a uniform QPT solver $\mathcal{Q}$ yields a uniform **quantum polynomial-time attack breaking $\mathsf{A}$ with the same inherited advantage** (ruling out such black-box reductions from average-case post-quantum assumptions like LWE or SIS unless those assumptions admit a QPT attack with that advantage).
   - **(3b) Constant-Degree & Riemann–Roch Scalar Collapse:** Any $k = O(1)$ scalar prime-field construction is trivially broken in $O(n p^k) = \mathrm{poly}(n)$ classical time; forcing $B(X) = \text{const}$ in our hyperelliptic construction yields projective subspace density $< p^{-(k-1)}$ (whose ratio with brute-force cost $p^{k+1}$ is only $p^2$), and under the actual split-divisor distribution $\mathrm{Unif}(\mathcal{S}_g(D))$ ($g = 2k + h$, $k \ge 2h$, $g \le p^{1/4}$), Weil's bound proves $\Pr[B = \text{const}] \le 4 p (2g)^h (4g^2/p)^k \le 4 \cdot 4^k p^{1 - k/3} = p^{-\Omega(k)}$.
   - **(3c) Genus-0 Cheng–Wan Exponent Mismatch ($\mathbb{F}_{p^h}^\times$ vs $\mathrm{Jac}(C)(\mathbb{F}_p)$ for the analyzed algorithms):** Comparing classical $L[1/3]$ NFS/FFS (for $\mathbb{F}_{p^h}^\times$), classical $L[1/2]$ Enge–Gaudry index calculus (for $\mathrm{Jac}(C)(\mathbb{F}_p)$), and quantum Shor + $K$-tree modular subset sum ($K \le n = \Theta(p)$): $K$-tree runs in $\mathrm{poly}(p)$ only for $h = O(\ln p)$, whereas $L_{p^h}[1/3] = p^{\omega(1)}$ requires $h = \omega((\ln p)^2 / (\ln\ln p)^2)$ (e.g., already achieved at $h = \lceil(\ln p)^2/\ln\ln p\rceil$), leaving an $\omega(\ln p/(\ln\ln p)^2)$ separation gap that closes upon moving from $L[1/3]$ ($\mathbb{F}_{p^h}^\times$) to $L[1/2]$ ($\mathrm{Jac}(C)(\mathbb{F}_p)$).
   - **(3d) Planted-PRG Circularity & Balanced Prime-Field Weil Self-Encoding:** Under the standard PRG-indistinguishability hypothesis given the public state $\mathsf{pub}$, planting a Shor-breakable PRG (e.g., Blum–Blum–Shub) into random OPI lists yields a hybrid reduction only to *Uniform-Planted OPI*, not to Factoring; on the positive algebraic side, we prove an exact balanced-list ($|S_a| = (p+1)/2$) quadratic self-encoding theorem over prime fields $\mathbb{F}_p$ via Weil's bound: $4 X^M Q(X) + 1 \in \mathrm{QR}_p \cup \{0\}$ forces $Q(X) = G(X) + X^M G(X)^2$ for every $Q$ beating $1/2 + \frac{k+M}{2\sqrt{p}}$.

All algebraic identities, Cantor Jacobian group arithmetic, the $F(0)=0$ quadratic-character obstruction and $X \mapsto X + c$ isomorphism transfer, Bombieri–Weil character-sum bounds, exact half-width $K$-tree uniformity and modular-subtraction box invariance, end-to-end Theorem 1 & Theorem 2 solvers, classical modulus-aware index-calculus DLP extraction over both a prime-order Jacobian ($M = 10243$) and a cofactor-$2$ subgroup ($\ell = 4937$, $|J| = 9874$) over $\mathbb{F}_{101}$, and Theorem 3b/3c/3d checks are verified computationally in `verify.py`.

---

## 2. Preliminaries and Cryptographic Assumption

### 2.1 Hyperelliptic Curves and Mumford Representation

Let $p > 2$ be a prime and let $h \ge 2$ be an integer (the genus). Let $F(X) \in \mathbb{F}_p[X]$ be a monic squarefree polynomial of odd degree $2h + 1$ with **$F(0) \neq 0$**. (As proved in Lemma 2.2 below, restricting to $F(0) \neq 0$ incurs zero cryptographic loss because every monic squarefree $F_0$ of degree $2h + 1 < p$ is $\mathbb{F}_p$-isomorphic via a deterministic translation $X \mapsto X + c$ to a curve with $F(0) \neq 0$.) The smooth projective hyperelliptic curve
$$C : \; Y^2 = F(X)$$
has genus $h$ and a single $\mathbb{F}_p$-rational point $\infty$ at infinity. The coordinate functions $X, Y \in \mathbb{F}_p(C)$ satisfy the discrete valuation orders
$$v_\infty(X) = -2, \qquad v_\infty(Y) = -(2h + 1).$$

Let $J := \mathrm{Jac}(C)(\mathbb{F}_p)$ denote the finite Abelian group of $\mathbb{F}_p$-rational degree-$0$ divisor classes on $C$. By the Hasse–Weil theorem,
$$(\sqrt{p} - 1)^{2h} \;\le\; |J| \;\le\; (\sqrt{p} + 1)^{2h}.$$
In particular, whenever $p \ge 100 h^2$, $|J| \le 2 p^h$. Moreover, because the $\ell$-torsion subgroup $J[\ell]$ of an abelian variety of dimension $h$ has $\mathbb{Z}/\ell\mathbb{Z}$-rank at most $2h$ for every prime $\ell$, the invariant-factor decomposition
$$J \;\cong\; \mathbb{Z}_{m_1} \times \mathbb{Z}_{m_2} \times \cdots \times \mathbb{Z}_{m_s} \qquad (m_1 \mid m_2 \mid \cdots \mid m_s,\; \prod_{j=1}^s m_j = |J|)$$
always has at most $s \le 2h$ cyclic factors.

Every class $D \in J$ has a unique **reduced Mumford representation** $D = \mathrm{div}(u, v)$ consisting of polynomials $u, v \in \mathbb{F}_p[X]$ such that:
1. $u$ is monic with $\deg u \le h$,
2. $\deg v < \deg u$, and
3. $u(X) \mid (v(X)^2 - F(X))$.

Group addition and negation in $J$ are computed in $O(h^2 \log^2 p)$ deterministic classical time by Cantor's algorithm, with $-D = (u, -v)$. Let
$$X_{\mathrm{QR}} := \big\{ \alpha \in \mathbb{F}_p : F(\alpha) \in (\mathbb{F}_p^\times)^2 \big\}.$$
For each $\alpha \in X_{\mathrm{QR}}$, fix the canonical square root $y_\alpha \in \{1, \dots, (p-1)/2\}$ with $y_\alpha^2 \equiv F(\alpha) \pmod p$, and denote the two $\mathbb{F}_p$-rational affine points above $\alpha$ by
$$P_\alpha^+ = (\alpha, +y_\alpha), \qquad P_\alpha^- = (\alpha, -y_\alpha).$$
In $J$, $[P_\alpha^- - \infty] = -[P_\alpha^+ - \infty]$. We say a divisor class $D = (u, v) \in J$ is **generic** if $\deg u = h$ and $\gcd(u, F) = 1$.

**Lemma 2.1 (Explicit Density of Generic Divisors in $J$ and in Small-Cofactor Subgroups).**  
*Let $h \ge 2$ and $p \ge 100 h^2$. Then the set $J_{\mathrm{non\text{-}gen}} \subset J$ of non-generic reduced divisors satisfies the elementary bound*
$$|J_{\mathrm{non\text{-}gen}}| \;\le\; (3h + 2)\, p^{h-1}.$$
*Consequently, for any subgroup $\langle G \rangle \subseteq J$ of order $\ell$ and cofactor $f := |J|/\ell$,*
$$\Pr_{D \leftarrow \langle G \rangle}[D \text{ is non-generic}] \;\le\; \frac{5 f h}{p}.$$
*In particular, whenever $f \le \frac{p}{24 h}$, a uniformly random element $D \leftarrow \langle G \rangle$ is generic with probability at least $\frac{19}{24} > \frac{1}{2}$ (and $1 - O(h/p)$ when $f = O(1)$).*

*Proof.* Every reduced Mumford divisor $D = (u, v) \in J$ corresponds uniquely to an effective $\mathbb{F}_p$-rational affine divisor $E_D$ of degree $d = \deg u \le h$ on $C$ containing no conjugate pair $P + \iota(P)$ and no $\infty$. Hence the number of reduced divisors of degree $d$ is bounded above by $N_d := |\mathrm{Sym}^d(C)(\mathbb{F}_p)|$, the number of all effective $\mathbb{F}_p$-divisors of degree $d$ on $C$.

By the Weil zeta function $Z_C(T) = \sum_{d=0}^\infty N_d T^d = \frac{L_C(T)}{(1 - T)(1 - p T)}$ with $L_C(T) = \prod_{j=1}^{2h}(1 - \omega_j T) = \sum_{j=0}^{2h} c_j T^j$ and $|\omega_j| = \sqrt{p}$, Vieta's formulas give $|c_j| \le \binom{2h}{j} p^{j/2}$. Expanding $\frac{1}{(1-T)(1-pT)} = \sum_{m=0}^\infty \frac{p^{m+1}-1}{p-1} T^m$ yields
$$N_d \;=\; \sum_{j=0}^{\min(d, 2h)} c_j \frac{p^{d - j + 1} - 1}{p - 1} \;\le\; \frac{p}{p-1}\, p^d \sum_{j=0}^{2h} \binom{2h}{j} p^{-j/2} \;=\; \frac{p}{p-1}\, p^d \left(1 + \frac{1}{\sqrt{p}}\right)^{2h}.$$
For $h \ge 2$ and $p \ge 100 h^2$ (so $p \ge 400$ and $2h/\sqrt{p} \le 0.2$), we have $\frac{p}{p-1}(1 + p^{-1/2})^{2h} \le \frac{400}{399} e^{0.2} < 1.225 < 1.25$, hence $N_d \le 1.25\, p^d$ for all $d \ge 0$.

Now decompose $J_{\mathrm{non\text{-}gen}}$ into two subsets:
1. **$\deg u \le h - 1$:** at most $\sum_{d=0}^{h-1} N_d \le 1.25 \frac{p^h - 1}{p - 1} \le 1.26\, p^{h-1}$ divisors.
2. **$\deg u = h$ and $\gcd(u, F) \neq 1$:** Factor $F = \prod_{i=1}^r q_i$ into distinct monic irreducibles over $\mathbb{F}_p$ of degrees $r_i = \deg q_i$ ($\sum_{i=1}^r r_i = 2h + 1$, so $r \le 2h + 1$). If $q_i \mid u$ (requiring $r_i \le h$), then $E_D = W_i + E'$ where $W_i = \mathrm{div}(q_i, 0)$ is the fixed degree-$r_i$ Weierstrass divisor and $E'$ is an effective $\mathbb{F}_p$-divisor of degree $h - r_i$. Summing over all $i$ with $r_i \le h$ gives at most
   $$\sum_{\substack{i=1 \\ r_i \le h}}^r N_{h - r_i} \;\le\; 1.25 \sum_{\substack{i=1 \\ r_i \le h}}^r p^{h - r_i} \;\le\; 1.25\,(2h + 1)\, p^{h-1}.$$

Combining both subsets gives $|J_{\mathrm{non\text{-}gen}}| \le (2.5 h + 2.51)\, p^{h-1} \le (3h + 2)\, p^{h-1}$ for all $h \ge 2$. Finally, by Hasse–Weil, $|J| \ge (\sqrt{p} - 1)^{2h} \ge p^h (1 - \frac{2h}{\sqrt{p}}) \ge 0.8\, p^h$, so for any subgroup $\langle G \rangle \subseteq J$ of order $\ell = |J|/f$:
$$\Pr_{D \leftarrow \langle G \rangle}[D \text{ is non-generic}] \;=\; \frac{|J_{\mathrm{non\text{-}gen}} \cap \langle G \rangle|}{\ell} \;\le\; \frac{f |J_{\mathrm{non\text{-}gen}}|}{|J|} \;\le\; \frac{f(3h + 2)}{0.8\, p} \;=\; \frac{f(3.75 h + 2.5)}{p} \;\le\; \frac{5 f h}{p},$$
using $2.5 \le 1.25 h$ for $h \ge 2$. Setting $f \le \frac{p}{24 h}$ yields $\Pr[D \text{ generic}] \ge 1 - \frac{5}{24} = \frac{19}{24} > \frac{1}{2}$. $\square$

### 2.2 The Logarithmic-Genus Hyperelliptic Discrete Logarithm Assumption and $F(0) \neq 0$ Transfer

**Lemma 2.2 (Exact DLP Transfer to $F(0) \neq 0$).**  
*Let $p > 2h + 1$ and let $F_0 \in \mathbb{F}_p[X]$ be any monic squarefree polynomial of degree $2h + 1$ (possibly with $F_0(0) = 0$). Deterministically testing $c = 0, 1, \dots, 2h + 1$ yields the smallest $c$ with $F_0(c) \neq 0$, and $F(X) := F_0(X + c)$ is monic squarefree of degree $2h + 1$ with $F(0) \neq 0$. Moreover, the affine translation $\tau_c : C_{F_0} \xrightarrow{\sim} C_F$, $(X, Y) \mapsto (X - c, Y)$, induces a deterministic $O(h^2 \log^2 p)$-computable group isomorphism*
$$\tau_{c,*} : \mathrm{Jac}(C_{F_0})(\mathbb{F}_p) \xrightarrow{\;\sim\;} \mathrm{Jac}(C_F)(\mathbb{F}_p), \qquad (u(X), v(X)) \longmapsto (u(X + c), v(X + c)),$$
*preserving group order, subgroup orders, and discrete logarithms identically ($\log_{\tau_{c,*}(G)}(\tau_{c,*}(T)) = \log_G(T)$).*

*Proof.* Since $\deg F_0 = 2h + 1 < p$, $F_0$ vanishes on at most $2h + 1$ elements of $\mathbb{F}_p$, so some $c \in \{0, 1, \dots, 2h + 1\}$ satisfies $F_0(c) \neq 0$. Setting $X' = X - c$ transforms $Y^2 = F_0(X)$ into $Y^2 = F_0(X' + c) = F(X')$ with $F(0) = F_0(c) \neq 0$, fixing $\infty$. On reduced Mumford pairs, $u(X) \mid (v(X)^2 - F_0(X))$ iff $u(X' + c) \mid (v(X' + c)^2 - F(X'))$, with $\deg u(X'+c) = \deg u(X)$ and $\deg v(X'+c) < \deg u(X'+c)$, and Taylor-shifting polynomials of degree $\le h$ over $\mathbb{F}_p$ takes $O(h^2 \log^2 p)$ operations. Because $\tau_{c,*}$ is a group isomorphism with explicit inverse $(u(X'), v(X')) \mapsto (u(X' - c), v(X' - c))$, DLP on $C_{F_0}$ reduces tightly (with zero loss in success probability) to DLP on $C_F$ with $F(0) \neq 0$. $\square$

**Assumption 2.3 (Efficient Logarithmic-Genus Curve Sampler & Polynomial-in-$p$ Hyperelliptic DLP — `LogGenus-HECC-DLP`).**  
Let $c_h = \frac{1}{150}$, and for each sufficiently large prime $p$ let $h = \lfloor c_h \log_2 p \rfloor$. Our ensemble separation theorems (Theorems 1 and 2) are stated conditional on the following two explicit premises:
- **(2.3a — Efficient Parameter Sampler Premise):** There exists a polynomial-time (in $p$) randomized classical parameter sampler $\mathsf{Gen}(p)$ outputting a public tuple $(p, F, G, \ell)$ such that:
  1. $F \in \mathbb{F}_p[X]$ is a monic squarefree polynomial of degree $2h + 1$ with **$F(0) \neq 0$** (incurring zero loss relative to arbitrary monic squarefree curves by Lemma 2.2);
  2. $G \in J = \mathrm{Jac}(C_F)(\mathbb{F}_p)$ generates a cyclic subgroup $\langle G \rangle \subseteq J$ of **known prime order $\ell$**; and
  3. the cofactor $f := |J|/\ell \in \mathbb{Z}_{\ge 1}$ satisfies $f \le \frac{p}{24 h}$ (note that the DLP solver $\mathcal{B}$ receives $(p, F, G, \ell)$ and does **not** need to know $f$ or $|J|$).
  *(Heuristic basis and why (2.3a) is stated explicitly as a premise: because $p = \mathrm{poly}(n)$ is polynomial in the security/block-length parameter, Kedlaya's $p$-adic cohomology algorithm computes the exact zeta function and Jacobian order $|J|$ of any candidate genus-$h$ curve $Y^2 = F(X)$ over $\mathbb{F}_p$ in deterministic time $\tilde{O}(p h^4) = \mathrm{poly}(p)$, after which dividing out small prime factors $\le p/(24h)$ and testing primality of the remaining cofactor $\ell$ via AKS/Miller–Rabin takes $\mathrm{poly}(p)$ time. Heuristically, random Jacobians of size $\approx p^h$ have prime or small-cofactor order with probability $\Omega(1/(h\log p))$, yielding a $\mathrm{poly}(p)$-time sampler; however, because unconditional prime-density lower bounds for $|\mathrm{Jac}(C)(\mathbb{F}_p)|$ at $h = \Theta(\log p)$ remain open in analytic number theory, we explicitly assume the existence of $\mathsf{Gen}(p)$ as Premise (2.3a).)*
- **(2.3b — Averaged Polynomial-in-$p$ DLP Hardness):** For every randomized classical algorithm $\mathcal{B}$ running in time $\mathrm{poly}(p)$ on **every** input tuple $(p, F, G, \ell, T)$,
  $$\Pr_{(p, F, G, \ell) \leftarrow \mathsf{Gen}(p),\; x \leftarrow \mathbb{Z}_\ell,\; \omega_{\mathcal{B}}}\big[\mathcal{B}(p, F, G, \ell, x \cdot G; \omega_{\mathcal{B}}) = x\big] \;=\; \mathrm{negl}(p).$$

*(Note that the explicit OPI instance $\mathcal{I}_1(p, F, D, k)$ or $\mathcal{I}_2(p, F, D, k)$ given to the quantum solver does **not** include $G$ or $\ell$: the quantum solver recovers $(F, u, v)$ purely from the explicit lists via Proposition 3.2 and computes the full Abelian group structure of $J$ via Cheung–Mosca / Shor using the explicit generating set certified by Corollary 4.2.)*

**Remark 2.4 (Automatic Coprime Cofactor and Status of Classical Attacks at $h = c_h \log_2 p$).**  
First, for all $h \ge 2$ and $p \ge 100 h^2$, Hasse–Weil gives $|J| \ge 0.8\, p^h$, so $f \le \frac{p}{24h}$ automatically forces
$$\ell \;=\; \frac{|J|}{f} \;\ge\; 19.2\, h p^{h-1} \;>\; \frac{p}{24h} \;\ge\; f.$$
Because $\ell$ is prime and $1 \le f < \ell$, **$\gcd(f, \ell) = 1$ holds automatically** (hence $J = \langle G \rangle \oplus H'$ with $|H'| = f$ coprime to $\ell$, and $\ell^2 \nmid |J|$).

Second, at $h = c_h \log_2 p$, the Jacobian size is $M = |J| = p^h(1 + o(1)) = 2^{c_h (\log_2 p)^2 + o(1)}$, and every known classical algorithm for DLP in $\mathrm{Jac}(C)(\mathbb{F}_p)$ over a **prime field $\mathbb{F}_p$** is superpolynomial in $p$:
- **Generic algorithms (Pollard's $\rho$, BSGS):** $\tilde{O}(\sqrt{M}) = p^{\frac{c_h}{2}\log_2 p} = p^{\omega(1)}$.
- **Small-genus index calculus (Gaudry 2000; Thériault 2003; Gaudry–Thomé–Thériault–Diem 2007):** requires degree-$1$ smoothness probability $\approx 1/h!$, costing $\Omega(h! \, p^{1-o(1)}) = p^{\Theta(\log\log p)} = p^{\omega(1)}$.
- **High-genus subexponential index calculus (Adleman–DeMarrais–Huang 1994; Enge–Gaudry 2002):** balances factor-base size $B \approx p^b/b$ against smoothness probability $\approx (h/b)^{-h/b}$, yielding optimal degree bound $b \approx \sqrt{\frac{h \log h}{\log p}} = \Theta(\sqrt{\log\log p})$ and total runtime
  $$L_M[1/2, c_0] \;=\; \exp\!\left((c_0 + o(1))\sqrt{\ln M \cdot \ln\ln M}\right) \;=\; p^{\Theta(\sqrt{\log\log p})} \;=\; p^{\omega(1)}.$$
- **No $L[1/3]$ or Weil-descent attack:** Enge–Gaudry–Thomé's (2011) $L[1/3]$ algorithm requires non-hyperelliptic $C_{a,b}$ curves of balanced degree $a \approx b \approx \sqrt{h}$ and does not apply to hyperelliptic curves ($a = 2$); Weil descent does not apply over prime fields $\mathbb{F}_p$.

---

## 3. Exact Algebraic Equivalence: Hyperelliptic Divisors and Polynomial Intersection

Fix a prime $p$, genus $h \ge 2$, monic squarefree $F \in \mathbb{F}_p[X]$ of degree $2h + 1$, a generic divisor $D = (u, v) \in J$ ($\deg u = h$, $\deg v < h$, $\gcd(u, F) = 1$), and an integer $k \ge 1$. Set
$$g_{\max} \;:=\; 2k + h - 1, \qquad E_D \;:=\; X_{\mathrm{QR}} \setminus \{\alpha \in \mathbb{F}_p : u(\alpha) = 0\}, \qquad n \;:=\; |E_D|.$$
For each $\alpha \in E_D$, define the two slopes
$$\lambda_\alpha^+ \;:=\; \frac{v(\alpha) + y_\alpha}{u(\alpha)} \in \mathbb{F}_p, \qquad \lambda_\alpha^- \;:=\; \frac{v(\alpha) - y_\alpha}{u(\alpha)} \in \mathbb{F}_p.$$
Since $y_\alpha \neq 0$ and $p > 2$, we have $\lambda_\alpha^+ \neq \lambda_\alpha^-$ for every $\alpha \in E_D$.

### 3.1 The Scalar $\mathbb{F}_{p^2}$ OPI Instance (Theorem 1)

Fix a quadratic non-residue $\delta \in \mathbb{F}_p^\times$ and represent $\mathbb{F}_{p^2} = \mathbb{F}_p[\theta]/(\theta^2 - \delta)$. Every polynomial $Q \in \mathbb{F}_{p^2}[X]$ of degree $< k$ decomposes uniquely as
$$Q(X) \;=\; \tilde{A}(X) + \theta B(X), \qquad \tilde{A}, B \in \mathbb{F}_p[X],\quad \deg \tilde{A} < k,\; \deg B < k.$$
Define the OPI instance $\mathcal{I}_1(p, F, D, k)$ over $\mathbb{F}_{p^2}$ with evaluation points $E_D \subset \mathbb{F}_p \subset \mathbb{F}_{p^2}$, degree bound $k$, and acceptance lists
$$S_\alpha \;:=\; \big\{ \tilde{a} + \theta b \in \mathbb{F}_{p^2} \;:\; b \in \mathbb{F}_p^\times,\; \tilde{a} \in \{\lambda_\alpha^+ b,\; \lambda_\alpha^- b\} \big\} \qquad (\alpha \in E_D).$$
Each list has exact size $|S_\alpha| = 2(p - 1)$, hence uniform density $\rho = \frac{2(p-1)}{p^2}$.

### 3.2 The 2-Folded $\mathbb{F}_p$ OPI Instance (Theorem 2)

Define the quadratic-residue evaluation set
$$E_D^{(2)} \;:=\; \big\{ \alpha \in E_D \cap (\mathbb{F}_p^\times)^2 \big\}, \qquad n^{(2)} \;:=\; |E_D^{(2)}|.$$
For each $\alpha \in E_D^{(2)}$, fix the canonical square root $\beta_\alpha \in \{1, \dots, (p-1)/2\}$ with $\beta_\alpha^2 = \alpha$. Every polynomial $R \in \mathbb{F}_p[X]$ of degree $< 2k$ decomposes uniquely into its even and odd parts
$$R(X) \;=\; \tilde{A}(X^2) + X B(X^2), \qquad \tilde{A}, B \in \mathbb{F}_p[X],\quad \deg \tilde{A} < k,\; \deg B < k,$$
and evaluating at the 2-folded pair $(\beta_\alpha, -\beta_\alpha)$ recovers $(\tilde{A}(\alpha), B(\alpha))$ bijectively via
$$\tilde{A}(\alpha) = \frac{R(\beta_\alpha) + R(-\beta_\alpha)}{2}, \qquad B(\alpha) = \frac{R(\beta_\alpha) - R(-\beta_\alpha)}{2\beta_\alpha}.$$
Define the 2-folded prime-field OPI instance $\mathcal{I}_2(p, F, D, k)$ over $\mathbb{F}_p$ with folded evaluation pairs $\{(\beta_\alpha, -\beta_\alpha) : \alpha \in E_D^{(2)}\}$, degree bound $2k$, and folded acceptance lists
$$S_\alpha^{(2)} \;:=\; \left\{ (r_+, r_-) \in \mathbb{F}_p^2 \;:\; r_+ \neq r_-,\; \frac{r_+ + r_-}{2} \in \left\{\lambda_\alpha^+ \frac{r_+ - r_-}{2\beta_\alpha},\; \lambda_\alpha^- \frac{r_+ - r_-}{2\beta_\alpha}\right\} \right\}.$$
Again $|S_\alpha^{(2)}| = 2(p - 1)$ out of $p^2$, and $(R(\beta_\alpha), R(-\beta_\alpha)) \in S_\alpha^{(2)} \iff Q(\alpha) \in S_\alpha$ for $Q = \tilde{A} + \theta B$.

### 3.3 Exact Algebraic Characterization and Recovery

**Proposition 3.1 (Exact Equivalence with Principal Divisors).**  
Let $E \subseteq E_D$ be any subset (either $E = E_D$ for $\mathcal{I}_1$ or $E = E_D^{(2)}$ for $\mathcal{I}_2$) with $|E| \ge g_{\max} = 2k + h - 1$. For any $Q = \tilde{A} + \theta B \in \mathbb{F}_{p^2}[X]$ with $\deg Q < k$, set $A(X) := u(X)\tilde{A}(X) - v(X) B(X) \in \mathbb{F}_p[X]$ and $\phi_Q(X, Y) := A(X) + B(X) Y \in \mathbb{F}_p(C)$. Then:
1. **Upper bound:** For every $Q$ with $\deg Q < k$,
   $$\big|\{\alpha \in E : Q(\alpha) \in S_\alpha\}\big| \;\le\; g_{\max} = 2k + h - 1.$$
2. **Soundness (OPI $\implies$ Jacobian relation):** If $Q(\alpha) \in S_\alpha$ for $g_{\max}$ distinct points $\alpha_1, \dots, \alpha_{g_{\max}} \in E$, define $\sigma_i = +1$ if $\tilde{A}(\alpha_i) = \lambda_{\alpha_i}^- B(\alpha_i)$ and $\sigma_i = -1$ if $\tilde{A}(\alpha_i) = \lambda_{\alpha_i}^+ B(\alpha_i)$. Then $\deg B = k - 1$, $\gcd(u, B) = 1$, and
   $$\mathrm{div}(\phi_Q) \;=\; D + \sum_{i=1}^{g_{\max}} \big(P_{\alpha_i}^{\sigma_i} - \infty\big), \qquad\text{so}\qquad D + \sum_{i=1}^{g_{\max}} \sigma_i [P_{\alpha_i}^+ - \infty] \;=\; 0 \quad \text{in } J.$$
3. **Completeness and Riemann–Roch uniqueness (Jacobian relation $\implies$ unique OPI solution):** Conversely, for **every** choice of $g_{\max}$ pairwise distinct points $\alpha_1, \dots, \alpha_{g_{\max}} \in E$ and signs $\sigma_1, \dots, \sigma_{g_{\max}} \in \{+1, -1\}$ satisfying $D + \sum_{i=1}^{g_{\max}} \sigma_i [P_{\alpha_i}^+ - \infty] = 0$ in $J$, the homogeneous linear system of $g_{\max}$ equations in the $2k$ coefficients of $(\tilde{A}, B)$
   $$u(\alpha_i)\tilde{A}(\alpha_i) + (\sigma_i y_{\alpha_i} - v(\alpha_i)) B(\alpha_i) \;=\; 0 \qquad (i = 1, \dots, g_{\max})$$
   has a **1-dimensional solution space** over $\mathbb{F}_p$. Every nonzero solution $(\tilde{A}, B)$ automatically satisfies $\deg B = k - 1$ and $B(\alpha_i) \neq 0$ for all $i = 1, \dots, g_{\max}$; hence $Q = \tilde{A} + \theta B$ (and $R(X) = \tilde{A}(X^2) + X B(X^2)$) satisfies **exactly** the $g_{\max}$ points $\{\alpha_1, \dots, \alpha_{g_{\max}}\}$ and attains $s(Q) = g_{\max}/|E|$.

*Proof.*
**(1) and (2):** If $B \equiv 0$, then $Q(\alpha) \notin S_\alpha$ for all $\alpha$ (since $b \in \mathbb{F}_p^\times$ is required in $S_\alpha$), giving $0$ hits. Assume $B \not\equiv 0$. Because $A \equiv -v B \pmod u$ and $u \mid (v^2 - F)$, the norm polynomial $N_Q(X) := A(X)^2 - B(X)^2 F(X)$ is divisible by $u(X)$. Moreover, $\deg(A^2) \le 2(h + k - 1)$ is even while $\deg(B^2 F) = 2\deg B + 2h + 1 \le 2k + 2h - 1$ is odd; hence the leading terms cannot cancel, $N_Q \not\equiv 0$, and the quotient
$$R_Q(X) \;:=\; \frac{A(X)^2 - B(X)^2 F(X)}{u(X)} \;\in\; \mathbb{F}_p[X]$$
is a nonzero polynomial of degree $\deg R_Q \le (2k + 2h - 1) - h = 2k + h - 1 = g_{\max}$. At every $\alpha \in E$ with $Q(\alpha) \in S_\alpha$, we have $B(\alpha) \neq 0$ and $u(\alpha)\tilde{A}(\alpha) - v(\alpha) B(\alpha) = \mp y_\alpha B(\alpha)$, i.e., $A(\alpha) \pm y_\alpha B(\alpha) = 0$, so $N_Q(\alpha) = 0$. Since $u(\alpha) \neq 0$, this forces $R_Q(\alpha) = 0$. Thus $Q$ can hit at most $\deg R_Q \le g_{\max}$ points, proving (1).

If $Q$ hits $g_{\max}$ distinct points $\alpha_1, \dots, \alpha_{g_{\max}} \in E$, then $\deg R_Q = g_{\max}$ (hence $\deg B = k - 1$ and $v_\infty(\phi_Q) = -(2k + 2h - 1)$) and $R_Q(X) = c \prod_{i=1}^{g_{\max}}(X - \alpha_i)$. Because $u(\alpha_i) \neq 0$, no root $\gamma$ of $u$ divides $R_Q$; hence $\gcd(u, B) = 1$ (otherwise $(X-\gamma)$ would divide both $B$ and $A = u\tilde{A} - v B$, forcing $(X-\gamma)^2 \mid N_Q$ and thus $(X-\gamma) \mid R_Q$). Since $\gcd(u, F) = 1$ and $A + B Y = u \tilde{A} + B(Y - v)$, the divisor of zeros of $\phi_Q$ satisfies $\mathrm{div}_0(\phi_Q) \ge D + \sum_{i=1}^{g_{\max}} P_{\alpha_i}^{\sigma_i}$. As the right-hand side has degree $h + g_{\max} = 2k + 2h - 1 = -v_\infty(\phi_Q)$, equality holds: $\mathrm{div}(\phi_Q) = D + \sum_{i=1}^{g_{\max}}(P_{\alpha_i}^{\sigma_i} - \infty)$, proving (2).

**(3):** Suppose $D + \sum_{i=1}^{g_{\max}}(P_{\alpha_i}^{\sigma_i} - \infty) = \mathrm{div}(\phi)$ is principal. The only pole of $\phi$ is at $\infty$, of order $h + g_{\max} = 2k + 2h - 1$. In the Riemann–Roch space $\mathcal{L}((2k + 2h - 1)\infty)$ of $C : Y^2 = F(X)$, every function has the unique form $\phi(X, Y) = A(X) + B(X) Y$ with $\deg A \le k + h - 1$ and $\deg B \le k - 1$. Because $\phi$ vanishes on $D = (u, v)$ and $\gcd(u, F) = 1$, we have $A + v B \equiv 0 \pmod u$, so $A = u \tilde{A} - v B$ for a unique $\tilde{A} \in \mathbb{F}_p[X]$ with $\deg \tilde{A} < k$. Hence $(\tilde{A}, B)$ is a nonzero solution to the $g_{\max}$ linear equations.

Conversely, let $(\tilde{A}, B) \neq (0, 0)$ be **any** nonzero solution to the linear system (with $\deg \tilde{A}, \deg B < k$), and set $\phi = (u\tilde{A} - v B) + B Y$. Clearly $\phi \not\equiv 0$ (since $Y \notin \mathbb{F}_p(X)$ and $u \not\equiv 0$), and $v_\infty(\phi) \ge -(2k + 2h - 1)$. Moreover $\mathrm{div}_0(\phi) \ge D + \sum_{i=1}^{g_{\max}} P_{\alpha_i}^{\sigma_i}$ (degree $2k + 2h - 1$). Therefore:
- If $B(\alpha_i) = 0$ for some $i$, then $A(\alpha_i) = 0$ as well, so $\phi$ also vanishes at the conjugate point $P_{\alpha_i}^{-\sigma_i} \notin \mathrm{supp}(D) \cup \{P_{\alpha_1}^{\sigma_1}, \dots, P_{\alpha_{g_{\max}}}^{\sigma_{g_{\max}}}\}$, giving $\ge 2k + 2h$ affine zeros—impossible since $-v_\infty(\phi) \le 2k + 2h - 1$.
- If $\deg B \le k - 2$, then $-v_\infty(\phi) \le 2k + 2h - 2 < 2k + 2h - 1$, again impossible.
- If the nullspace had dimension $\ge 2$, a nontrivial linear combination of two independent solutions would cancel the $X^{k-1}$ coefficient of $B$, yielding a nonzero solution with $\deg B \le k - 2$—impossible.

Thus the nullspace is 1-dimensional, $\deg B = k - 1$, and $B(\alpha_i) \neq 0$ for all $i$. $\square$

**Proposition 3.2 (Self-Contained Parameter Recovery from Explicit Lists).**  
*Whenever $n \ge 4h + 3$ (resp. $n^{(2)} \ge 4h + 3$), there is a deterministic $O(h^3 \log^2 p)$ classical algorithm that recovers the exact polynomials $(F, u, v)$ purely from the explicit OPI instance $\mathcal{I}_1$ (resp. $\mathcal{I}_2$).*

*Proof.* From $S_\alpha$ (taking $b = 1$) or $S_\alpha^{(2)}$ (taking $r_+ - r_- = 2\beta_\alpha$), read the unordered pair $\{\lambda_\alpha^+, \lambda_\alpha^-\}$ for each $\alpha \in E$. Then
$$\frac{\lambda_\alpha^+ + \lambda_\alpha^-}{2} = \frac{v(\alpha)}{u(\alpha)}, \qquad \left(\frac{\lambda_\alpha^+ - \lambda_\alpha^-}{2}\right)^2 = \frac{F(\alpha)}{u(\alpha)^2}.$$
Because $\gcd(u, F) = 1$, $F$ and $u^2$ are coprime monic polynomials of degrees $2h + 1$ and $2h$. The linear system $N(\alpha) - \left(\frac{\lambda_\alpha^+ - \lambda_\alpha^-}{2}\right)^2 D(\alpha) = 0$ over $4h + 3$ evaluation points in the $(2h+2) + (2h+1) = 4h + 3$ coefficients of $(N, D)$ has a 1-dimensional nullspace spanned by $(F, u^2)$ (since any other solution $(N', D')$ satisfies $N' u^2 - F D' = 0$ at $4h + 3 > 4h + 1$ points, forcing $N'/D' = F/u^2$, and coprimality plus $\deg D' \le 2h$ forces $(N', D') = c(F, u^2)$). Extracting the monic square root $u$ of $u^2$ (via $u = \gcd(u^2, (u^2)')$ or Tonelli–Shanks polynomial square root) recovers $u$, and interpolating $v(\alpha) = u(\alpha)\frac{\lambda_\alpha^+ + \lambda_\alpha^-}{2}$ on $h$ points recovers $v$. $\square$

---

## 4. Unconditional Quantum Polynomial-Time Solver (Zero Heuristics)

We now prove part **(i)** of Theorems 1 and 2: given only the explicit OPI instance $\mathcal{I}_1(p, F, D, k)$ (or $\mathcal{I}_2(p, F, D, k)$) with parameters chosen below, a uniform polynomial-time quantum algorithm outputs $Q \in \mathbb{F}_{p^2}[X]$ (or $R \in \mathbb{F}_p[X]$) achieving $s(Q) = g_{\max}/n$ (or $s(R) = g_{\max}/n^{(2)}$) with probability $1 - 2^{-\Omega(n)}$.

### 4.1 Parameter Schedule

For any sufficiently large prime $p$, fix:
- Genus: $h := \lfloor \frac{1}{150}\log_2 p \rfloor$.
- Tree depth & leaf count: $t := \lfloor \frac{1}{10}\log_2 p \rfloor$, $K := 2^t \in (\frac{1}{2}p^{1/10}, p^{1/10}]$.
- Leaf block sizes: $r_1 := 4h + ((h - 1) \bmod 2)$ and $r_i := 4h$ for $i = 2, \dots, K$, so
  $$g_{\max} := \sum_{i=1}^K r_i = 4h K + ((h - 1)\bmod 2) \equiv h - 1 \pmod 2.$$
- Degree bound: $k := \frac{g_{\max} - h + 1}{2} = \Theta(p^{1/10}\log p)$, so $g_{\max} = 2k + h - 1$ identically.
- Level-$\ell$ list sizes for $\ell = 0, 1, \dots, t - 1$: $L_\ell := 8^{t - \ell}\lceil p^{1/10}\rceil$, so $L_0 \le p^{2/5} + O(p^{3/10})$ and $K L_0 \le 2 p^{1/2}$.

### 4.2 Step 1: Parameter Recovery and Quantum Abelian Group Decomposition

1. Apply Proposition 3.2 to recover $(F, u, v)$ from the explicit acceptance lists in $O(h^3 \log^2 p)$ classical time.
2. Construct the explicit polynomial-size generating set $S_{\mathrm{gen}} := \{[P_\alpha^+ - \infty] : \alpha \in E\} \subset J$ ($|S_{\mathrm{gen}}| = |E| \le p/2$, each represented in reduced Mumford form $((X - \alpha), y_\alpha)$). By Corollary 4.2 below, for every sufficiently large $p$ and every nontrivial character $\chi \in \widehat{J} \setminus \{1\}$, the uniform distribution $\mu_1$ on $\{\pm [P_\alpha^+ - \infty] : \alpha \in U_1\}$ ($U_1 \subseteq E$) satisfies $|\hat{\mu}_1(\chi)| \le p^{-1/3} < 1$; since any proper subgroup $H \subsetneq J$ admits a nontrivial character $\chi$ with $\chi|_H \equiv 1$ (which would force $\hat{\mu}_1(\chi) = 1$), $S_{\mathrm{gen}}$ **unconditionally generates the entire Jacobian $J$**.
3. Using Cantor's algorithm as the group oracle and $S_{\mathrm{gen}}$ as the explicit generating set, run the Cheung–Mosca (2001) / Shor (1997) polynomial-time quantum algorithm for finite Abelian groups (with error probability $\le 1/8$) to compute:
   - the invariant-factor decomposition $J \cong \mathbb{Z}_{m_1} \times \cdots \times \mathbb{Z}_{m_s}$ ($s \le 2h$, $\prod_{j=1}^s m_j = |J| \le 2 p^h$) with explicit generators $G_1, \dots, G_s \in J$;
   - the exact coordinate vectors $\phi(D) \in \prod_{j=1}^s \mathbb{Z}_{m_j}$ and $\phi([P_\alpha^+ - \infty]) \in \prod_{j=1}^s \mathbb{Z}_{m_j}$ for every $\alpha \in E$ ($|E| \le p/2$).
   Total quantum time is $\mathrm{poly}(p, h) = \mathrm{poly}(n)$. (As detailed in Step 4, the Cheung–Mosca group-decomposition step is included inside the outer amplification loop because candidate OPI solutions are deterministically verifiable.)

### 4.3 Step 2: Unconditional Equidistribution of Disjoint Interval Block Sums

Partition $\mathbb{F}_p$ into $K$ disjoint contiguous intervals $I_1, \dots, I_K$ of equal length $\lfloor p/K \rfloor \ge \frac{1}{2}p^{9/10}$, and set $U_i := I_i \cap E$ (where $E = E_D$ for Theorem 1, or $E = E_D^{(2)}$ for Theorem 2). Let $\mu_i$ be the uniform probability distribution on the symmetric multiset
$$\{\sigma [P_\alpha^+ - \infty] : \alpha \in U_i,\; \sigma \in \{+1, -1\}\} \;\subset\; J.$$

**Lemma 4.1 (Bombieri–Weil + Pólya–Vinogradov Interval Equidistribution for $F(0) \neq 0$).**  
*Assume $F(0) \neq 0$. Then for every interval $I \subseteq \mathbb{F}_p$ and every nontrivial character $\chi \in \widehat{J} \setminus \{1\}$:*
$$\left| \sum_{\alpha \in I \cap X_{\mathrm{QR}}} \Big(\chi([P_\alpha^+ - \infty]) + \chi([P_\alpha^- - \infty])\Big) \right| \;\le\; (2h + 1)\sqrt{p}(1 + \ln p) + (2h + 1),$$
*and for the quadratic-residue subset $X_{\mathrm{QR}}^{(2)} = X_{\mathrm{QR}} \cap (\mathbb{F}_p^\times)^2$:*
$$\left| \sum_{\alpha \in I \cap X_{\mathrm{QR}}^{(2)}} \Big(\chi([P_\alpha^+ - \infty]) + \chi([P_\alpha^- - \infty])\Big) \right| \;\le\; (2h + 2)\sqrt{p}(1 + \ln p) + (2h + 2).$$
*(Remark on necessity of $F(0) \neq 0$: if $F(0) = 0$, then $\mathrm{div}(X) = 2((0, 0) - \infty)$, so $P \mapsto \chi_2(x(P))$ defines an unramified nontrivial $2$-torsion character $\chi_0 \in \widehat{J}[2]\setminus\{1\}$ that evaluates identically to $+1$ on every folded point $\alpha \in X_{\mathrm{QR}}^{(2)}$, violating cancellation on $X_{\mathrm{QR}}^{(2)}$. Restricting to $F(0) \neq 0$ via Lemma 2.2 completely eliminates this obstruction.)*

*Proof.* Expand the interval indicator $\mathbf{1}_I(\alpha) = \sum_{t \in \mathbb{F}_p} \widehat{\mathbf{1}_I}(t) \psi_t(\alpha)$ in additive characters $\psi_t(\alpha) = e^{2\pi i t \alpha / p}$. Since $P_\alpha^+, P_\alpha^-$ cover $C(\mathbb{F}_p) \setminus (\{\infty\} \cup \text{Weierstrass})$ (at most $2h + 1$ affine Weierstrass points and $\infty$),
$$\sum_{\alpha \in I \cap X_{\mathrm{QR}}} \big(\chi([P_\alpha^+ - \infty]) + \chi([P_\alpha^- - \infty])\big) = \sum_{t \in \mathbb{F}_p} \widehat{\mathbf{1}_I}(t) \sum_{P \in C(\mathbb{F}_p) \setminus \{\infty\}} \psi_t(x(P))\,\chi([P - \infty]) + E_W,$$
with $|E_W| \le 2h + 1$. For $t = 0$, Weil's bound for the unramified nontrivial character $\chi$ on the genus-$h$ curve $C$ gives $\left|\sum_{P \in C(\mathbb{F}_p)\setminus\{\infty\}} \chi([P - \infty])\right| \le (2h - 2)\sqrt{p} + 1 \le (2h + 1)\sqrt{p}$ (for $p \ge 3$). For $t \neq 0$, $\psi_t(x(P))$ is an Artin–Schreier character of Swan conductor $\mathrm{sw}_\infty = 2$ at $\infty$ (since $v_\infty(x) = -2$ is coprime to $p > 2$, contributing Artin conductor $1 + 2 = 3$) and unramified elsewhere; by Bombieri's theorem (1966, Thm. 6) / Perel'muter (1969), its $L$-function is a polynomial of degree $2h - 2 + 3 = 2h + 1$ whose reciprocal roots have absolute value $\sqrt{p}$, giving $\left|\sum_{P \in C(\mathbb{F}_p)\setminus\{\infty\}} \psi_t(x(P))\chi([P-\infty])\right| \le (2h + 1)\sqrt{p}$. Applying the Pólya–Vinogradov $L^1$ bound $\sum_{t \in \mathbb{F}_p} |\widehat{\mathbf{1}_I}(t)| \le 1 + \ln p$ yields the first inequality.

For $X_{\mathrm{QR}}^{(2)}$, write $\mathbf{1}_{(\mathbb{F}_p^\times)^2}(\alpha) = \frac{1 + \chi_2(\alpha)}{2} - \frac{1}{2}\mathbf{1}_{\alpha = 0}$ where $\chi_2(\alpha) = (\alpha/p)$ (with $\chi_2(0) = 0$). Because $F(0) \neq 0$, the function $X \in \mathbb{F}_p(C)$ has two distinct geometric zeros $P_0^+, P_0^- \in C(\overline{\mathbb{F}}_p)$ and divisor $\mathrm{div}(X) = P_0^+ + P_0^- - 2\infty$. Since $v_{P_0^\pm}(X) = 1$ is odd and $v_\infty(X) = -2$ is even (and $p > 2$), the Kummer character $\chi_2(x(P))$ is **tamely ramified** at $\{P_0^+, P_0^-\}$ (Artin conductor $1$ at each of the two points, Swan conductor $0$) and unramified at $\infty$. Consequently, for **every** $t \in \mathbb{F}_p$ and **every** $\chi \in \widehat{J}$ (including $\chi = 1$ and all $2$-torsion characters $\chi \in \widehat{J}[2]$), the product character $\psi_t(x(P))\chi_2(x(P))\chi([P - \infty])$ is ramified at $\{P_0^+, P_0^-\}$ and therefore **nontrivial** on $C$.
- At $t = 0$, the conductor has degree $2$, so $\deg L = 2h - 2 + 2 = 2h$, giving $\left|\sum_{P \in C(\mathbb{F}_p)\setminus\{\infty, P_0^\pm\}} \chi_2(x(P))\chi([P-\infty])\right| \le 2h\sqrt{p} + 1 \le (2h + 3)\sqrt{p}$.
- At $t \neq 0$, the conductor has degree $3$ at $\infty$ plus $2$ at $\{P_0^+, P_0^-\}$, so $\deg L = 2h - 2 + 5 = 2h + 3$, giving $\left|\sum_{P \in C(\mathbb{F}_p)\setminus\{\infty, P_0^\pm\}} \psi_t(x(P))\chi_2(x(P))\chi([P-\infty])\right| \le (2h + 3)\sqrt{p}$.

Averaging the untwisted bound $(2h + 1)\sqrt{p}(1 + \ln p) + (2h + 1)$ and the $\chi_2$-twisted bound $(2h + 3)\sqrt{p}(1 + \ln p) + (2h + 1)$, and adding at most $1$ for the excluded point $\alpha = 0$ (at most two points $P_0^\pm$ weighted by $1/2$), yields $(2h + 2)\sqrt{p}(1 + \ln p) + (2h + 2)$. $\square$

**Corollary 4.2 (Uniformity and Distinctness of Leaf Block Sums).**  
*Assume $F(0) \neq 0$. For each $i \in [K]$, $|U_i| \ge \frac{1}{5}p^{9/10}$ for all sufficiently large $p$, and $|\hat{\mu}_i(\chi)| \le p^{-1/3}$ for all $\chi \in \widehat{J} \setminus \{1\}$. Consequently, sampling $K L_0$ independent random leaf tuples $((\alpha_{i,j,1}, \sigma_{i,j,1}), \dots, (\alpha_{i,j,r_i}, \sigma_{i,j,r_i}))$ from $(U_i \times \{+1, -1\})^{r_i}$ produces leaf sums $Z_{i,j} = \sum_{m=1}^{r_i} \sigma_{i,j,m}[P_{\alpha_{i,j,m}}^+ - \infty] \in J$ such that:*
1. *(Statistical uniformity)* $\mathrm{TV}\big(\{Z_{i,j}\}_{i,j},\; U_J^{\otimes K L_0}\big) \le K L_0 \cdot p^{-5h/6} = p^{-\Omega(\log p)} = \mathrm{negl}(p)$.
2. *(All-distinct points)* With probability $1 - O(h^2 p^{-2/5})$, every single leaf $(i, j)$ consists of $r_i$ pairwise distinct points of $U_i$; because $U_1, \dots, U_K$ are pairwise disjoint, **any** selection of one leaf per list $i \in [K]$ yields $g_{\max}$ pairwise distinct evaluation points in $E$.

*Proof.* First, to confirm $|U_i| \ge \frac{1}{5}p^{9/10}$: since $F(0) \neq 0$, both $F(X)$ and $X F(X)$ are squarefree polynomials of degrees $2h + 1$ and $2h + 2$, so Weil + Pólya–Vinogradov gives $|I_i \cap X_{\mathrm{QR}}| = \frac{1}{2}|I_i| + O(h\sqrt{p}\ln p)$ and $|I_i \cap X_{\mathrm{QR}}^{(2)}| = \frac{1}{4}\sum_{\alpha \in I_i}(1 + \chi_2(\alpha))(1 + \chi_2(F(\alpha))) + O(h) = \frac{1}{4}|I_i| + O(h\sqrt{p}\ln p)$. Since $|I_i| \ge \lfloor p/K \rfloor \ge p^{9/10} - 1$ and $u$ has at most $h$ roots, $|U_i| \ge \frac{1}{5}p^{9/10}$ for all sufficiently large $p$. By Lemma 4.1 (and subtracting at most $h$ roots of $u$), $|\hat{\mu}_i(\chi)| \le \frac{(2h+2)\sqrt{p}(1+\ln p) + 4h + 2}{2|U_i|} = O(h p^{-2/5}\ln p) \le p^{-1/3}$ for large $p$. By Parseval's identity on $J$,
$$4\,\mathrm{TV}(\mu_i^{* r_i}, U_J)^2 \;\le\; |J| \cdot \|\mu_i^{* r_i} - U_J\|_2^2 \;=\; \sum_{\chi \neq 1} |\hat{\mu}_i(\chi)|^{2 r_i} \;\le\; 2 p^h \cdot p^{-8h/3} \;=\; 2 p^{-5h/3},$$
so $\mathrm{TV}(\mu_i^{* r_i}, U_J) \le p^{-5h/6}$. Summing over $K L_0 \le 2 p^{1/2}$ independent leaves gives (1). For (2), the probability that a single leaf repeats an element of $U_i$ is at most $\binom{r_i}{2}/|U_i| = O(h^2 p^{-9/10})$; a union bound over $K L_0 \le 2 p^{1/2}$ leaves gives $O(h^2 p^{-2/5})$. $\square$

### 4.4 Step 3: Exact-Independence Half-Width Bucket-Filtered $K$-Tree

Shift every element in list $i = 1$ by $+\phi(D)$ in $J$ (preserving exact uniformity on $J$). We now merge the $K = 2^t$ lists pairwise up a binary tree of depth $t$, always placing the branch containing list $1$ on the **left** so that $\phi(D)$ retains coefficient $+1$ throughout.

**Lemma 4.3 (Exact Half-Width Uniformity).**  
*Let $W \ge 2$ be an even integer, and let $u \sim \mathrm{Unif}(\{0, \dots, W/2 - 1\})$ and $v \sim \mathrm{Unif}(\{0, \dots, W - 1\})$ be independent. Then $\Pr[v - u \in \{0, \dots, W/2 - 1\}] = \frac{1}{2}$, and conditioned on this event, $v - u$ is **exactly** uniformly distributed on $\{0, \dots, W/2 - 1\}$.*

*Proof.* For every $d \in \{0, \dots, W/2 - 1\}$ and every $u \in \{0, \dots, W/2 - 1\}$, we have $u + d \in \{0, \dots, W - 1\}$, so
$$\Pr[v - u = d] \;=\; \sum_{u=0}^{W/2 - 1} \frac{1}{W/2} \cdot \Pr[v = u + d] \;=\; \sum_{u=0}^{W/2 - 1} \frac{2}{W} \cdot \frac{1}{W} \;=\; \frac{1}{W}.$$
Summing over the $W/2$ values of $d$ gives survival probability $\frac{W/2}{W} = \frac{1}{2}$, and the conditional probability of each $d$ is $\frac{1/W}{1/2} = \frac{2}{W}$. $\square$

**Proposition 4.4 (Exact-Independence $K$-Tree on Any Finite Abelian Group).**  
*On input $K = 2^t$ lists of $L_0 = 8^t\lceil p^{1/10}\rceil$ exact i.i.d. uniform elements of $\mathcal{B}_0 = \prod_{j=1}^s [0, m_j)$ with $\prod_{j=1}^s m_j \le 2 p^h$ ($h = \lfloor \frac{1}{150}\log_2 p\rfloor$, $t = \lfloor \frac{1}{10}\log_2 p\rfloor$), the disjoint-matching bucket-filtered $K$-tree outputs a tuple of $K$ leaves satisfying $\sum_{i=1}^K \epsilon_i Z_{i, j_i} + \phi(D) = 0$ in $J$ (with $\epsilon_1 = +1$, $\epsilon_i \in \{+1, -1\}$) in $O(K L_0 \log p) = \tilde{O}(p^{1/2})$ time with probability $1 - O(p^{-20})$.*

*Proof.* We maintain by induction on level $\ell \in \{0, \dots, t - 1\}$ an active index $j_\ell \in \{1, \dots, s + 1\}$ and a box $\mathcal{B}_\ell = \prod_{j=1}^s [0, R_{\ell, j})$ with the **prefix-active-full box invariant**:
- **(Killed prefix)** $R_{\ell, j} = 1$ (so every element satisfies $x_j = 0$) for all $j < j_\ell$;
- **(At most one active coordinate)** if $j_\ell \le s$, then $2 \le R_{\ell, j_\ell} \le m_{j_\ell}$;
- **(Untouched full-range suffix)** $R_{\ell, j} = m_j$ (the full cyclic factor $\mathbb{Z}_{m_j}$) for all $j > j_\ell$.

To eliminate any conditioning distortion from rare list-size underflows across tree levels, we analyze a **coupled shadow algorithm** that runs identically to the real $K$-tree except that whenever a merge node $(\ell, \nu)$ produces fewer than $L_{\ell+1}$ accepted pairs (event $\mathrm{FAIL}_{\ell,\nu}$), the shadow algorithm pads the missing entries with fresh independent $\mathrm{Unif}(\mathcal{B}_{\ell+1})$ dummy elements. We prove by induction on $\ell \in \{0, \dots, t - 1\}$ that in the shadow algorithm, all $2^{t-\ell}$ lists at level $\ell$ are **unconditionally mutually independent**, each consisting of $L_\ell = 8^{t-\ell}\lceil p^{1/10}\rceil$ i.i.d. **exact uniform** elements on $\mathcal{B}_\ell$, and that $\Pr[\mathrm{FAIL}_{\ell, \nu}] \le p^{-22}$ at every merge node. At $\ell = 0$, setting $R_{0, j} = m_j$ and $j_0 = \min\{j : m_j \ge 2\}$ (or $s + 1$ if $|J| = 1$) satisfies the invariant trivially.

At level $\ell \le t - 2$ (assuming $j_\ell \le s$, else $|\mathcal{B}_\ell| = 1$ already), set bucket budget $B_\ell := \lfloor L_\ell / (1000 \ln p) \rfloor$ (since $L_\ell \ge 8 p^{1/10}$, we have $B_\ell \ge p^{1/11} \ge 16$ and $B_\ell / 16 \ge p^{1/12}$ for all sufficiently large $p$). Scan coordinates $j = j_\ell, j_\ell + 1, \dots, s$ while tracking remaining budget $B'$ (initially $B_\ell$):
- If $R_{\ell, j} \le B'$: set $b_j = R_{\ell, j}$ (exact match), set $R_{\ell+1, j} = 1$, and update $B' \leftarrow \lfloor B' / R_{\ell, j}\rfloor$.
- Else if $B' \ge 16$: set $j^* := j$ (the unique boundary coordinate), set $b_{j^*} := \lfloor B'/16 \rfloor \ge 1$, set even width $W := 2\lfloor R_{\ell, j^*}/(2 b_{j^*})\rfloor$, set $R_{\ell+1, j^*} := W/2$, and stop scanning. (Since $R_{\ell, j^*} > B' \ge 16$ and $b_{j^*} \le B'/16 < R_{\ell, j^*}/16$, we automatically have $W \ge 16$, $2 \le R_{\ell+1, j^*} < R_{\ell, j^*} \le m_{j^*}$, and tail fraction $(R_{\ell, j^*} - b_{j^*} W)/R_{\ell, j^*} < 2 b_{j^*}/R_{\ell, j^*} < 1/8$.)
- Else ($B' < 16$): stop scanning with no boundary coordinate $j^*$. Because $B_\ell \ge 16$ initially, this branch can occur only at $j > j_\ell$, so every remaining coordinate $j' \ge j$ already satisfies $R_{\ell, j'} = m_{j'}$ by the induction hypothesis; keep $R_{\ell+1, j'} = m_{j'}$.

Let $j_{\mathrm{cut}}$ be $j^*$ if a boundary coordinate was selected, or the last exact-matched coordinate otherwise. Then the prefix-active-full invariant is preserved identically for $\mathcal{B}_{\ell+1}$ (with $j_{\ell+1} = j^*$ when $j^*$ exists, or the first unkilled index $> j_{\mathrm{cut}}$ otherwise), and every untouched coordinate $j > j_{\mathrm{cut}}$ has full group range $R_{\ell+1, j} = R_{\ell, j} = m_j$.

**Deterministic pairing and truncation rule for merging left list $(X^{(1)}, \dots, X^{(L_\ell)})$ and right list $(Y^{(1)}, \dots, Y^{(L_\ell)})$:**
1. *Tail, bucket, and right-filter labels:* For each $a \in [L_\ell]$ and $b \in [L_\ell]$:
   - If $j^*$ exists, define tail-membership indicators $T_L(a) := \mathbf{1}_{\{X^{(a)}_{j^*} < b_{j^*} W\}}$ and $T_R(b) := \mathbf{1}_{\{Y^{(b)}_{j^*} < b_{j^*} W\}}$, within-bucket residues $u_a := X^{(a)}_{j^*} \bmod W \in [0, W)$ and $v_b := Y^{(b)}_{j^*} \bmod W \in [0, W)$, right-filter indicator $F_R(b) := \mathbf{1}_{\{T_R(b) = 1 \text{ and } v_b \in [0, W/2)\}}$, and bucket labels $\beta_L(a) := ((X^{(a)}_j)_{j < j^*}, \lfloor X^{(a)}_{j^*} / W \rfloor)$ (for $T_L(a) = 1$) and $\beta_R(b) := ((Y^{(b)}_j)_{j < j^*}, \lfloor Y^{(b)}_{j^*} / W \rfloor)$ (for $T_R(b) = 1$).
   - If no $j^*$ exists, set $T_L(a) = T_R(b) = F_R(b) = 1$ and $\beta_L(a) := (X^{(a)}_j)_{j \le j_{\mathrm{cut}}}$, $\beta_R(b) := (Y^{(b)}_j)_{j \le j_{\mathrm{cut}}}$.
2. *Fixed bucket-and-index pairing:* For every bucket label $\beta \in \prod_{j \le j_{\mathrm{cut}}} [0, b_j)$ (enumerated in fixed lexicographic order; total $N_B = \prod_{j \le j_{\mathrm{cut}}} b_j \le B_\ell$ buckets), list the original indices $a_1(\beta) < a_2(\beta) < \cdots < a_{M_L(\beta)}(\beta)$ of non-tail left elements in bucket $\beta$, and the original indices $b_1(\beta) < b_2(\beta) < \cdots < b_{M_R(\beta)}(\beta)$ of right-filtered ($F_R = 1$) right elements in bucket $\beta$. Form the $P(\beta) := \min(M_L(\beta), M_R(\beta))$ disjoint pairs $\big(a_r(\beta), b_r(\beta)\big)$ for $r = 1, \dots, P(\beta)$. Order all $P_{\mathrm{tot}} := \sum_\beta P(\beta)$ formed pairs deterministically as $\big((a_1, b_1), \dots, (a_{P_{\mathrm{tot}}}, b_{P_{\mathrm{tot}}})\big)$ in lexicographic order of $(\beta, r)$.
3. *Accept/reject test and deterministic truncation:* For each formed pair $i \in \{1, \dots, P_{\mathrm{tot}}\}$, define the acceptance bit $A_i := \mathbf{1}_{\{u_{a_i} - v_{b_i} \in [0, W/2)\}}$ (or $A_i := 1$ if no $j^*$ exists). Keep the accepted pairs $\{i : A_i = 1\}$ in their **fixed lexicographic $(\beta, r)$ order**, and truncate to the first $L_{\ell+1}$ accepted pairs (in the shadow algorithm, padding with fresh i.i.d. $\mathrm{Unif}(\mathcal{B}_{\ell+1})$ elements if $\sum_{i=1}^{P_{\mathrm{tot}}} A_i < L_{\ell+1}$). For each kept accepted pair $(a, b)$ with $(x, y) = (X^{(a)}, Y^{(b)})$, form $z = x - y \in J$ coordinatewise by:
   $$z_j \;:=\; \begin{cases} 0 & \text{if } j \text{ is exact-matched } (x_j = y_j), \\ u_a - v_b \in [0, W/2) & \text{if } j = j^*, \\ (x_j - y_j) \bmod m_j \in [0, m_j) & \text{if } j > j_{\mathrm{cut}} \text{ (untouched full-range coordinate)}. \end{cases}$$
   Notice that $z_j \equiv x_j - y_j \pmod{m_j}$ in every coordinate (since $0 \le u_a - v_b < W/2 < m_{j^*}$), so $z = x - y$ holds identically in $J$, and $z \in \mathcal{B}_{\ell+1}$ always.

We now verify all three inductive properties:
1. **Box volume contraction:** Either $|\mathcal{B}_{\ell+1}| = 1$ (already exact $0$ in $J$), or $|\mathcal{B}_{\ell+1}| \le |\mathcal{B}_\ell| / (B_\ell / 16) \le |\mathcal{B}_\ell| \cdot p^{-1/12}$ for large $p$.
2. **Exact conditional independence and uniformity of survivors:** Let $\mathcal{H}_\ell := \sigma\big(\{T_L(a), T_R(b), F_R(b), \beta_L(a), \beta_R(b)\}_{a,b \in [L_\ell]}\big)$ be the $\sigma$-algebra of tail membership, bucket labels, and right-filter membership, and let $\mathcal{G}_\ell := \sigma\big(\mathcal{H}_\ell,\; \{A_i\}_{i=1}^{P_{\mathrm{tot}}}\big)$ add the pair accept/reject bits.
   - Because input elements are i.i.d. uniform on $\mathcal{B}_\ell$ and the coordinate decomposition is a direct product, **conditioned on $\mathcal{H}_\ell$**: the ordered list of disjoint pairs $\big((a_i, b_i)\big)_{i=1}^{P_{\mathrm{tot}}}$ is $\mathcal{H}_\ell$-measurable; the within-bucket residues $\{u_{a_i}, v_{b_i}\}_{i=1}^{P_{\mathrm{tot}}}$ are mutually independent with $u_{a_i} \sim \mathrm{Unif}([0, W))$ and $v_{b_i} \sim \mathrm{Unif}([0, W/2))$; and all untouched suffix coordinates $\{X^{(a_i)}_j, Y^{(b_i)}_j\}_{j > j_{\mathrm{cut}}}$ are i.i.d. uniform on $\prod_{j > j_{\mathrm{cut}}} \mathbb{Z}_{m_j}$, completely independent of $\{u_{a_i}, v_{b_i}\}$.
   - Consequently, by Lemma 4.3 (applied with $v = u_{a_i} \sim \mathrm{Unif}([0, W))$ and $u = v_{b_i} \sim \mathrm{Unif}([0, W/2))$), conditioned on $\mathcal{H}_\ell$ the acceptance bits $\{A_i\}_{i=1}^{P_{\mathrm{tot}}}$ are **i.i.d. $\mathrm{Ber}(1/2)$** (or deterministically $1$ when no $j^*$ exists) and independent of the untouched suffix coordinates.
   - Now condition on $\mathcal{G}_\ell$: the exact index sequence of the first $\min(L_{\ell+1}, \sum_i A_i)$ accepted pairs in lexicographic $(\beta, r)$ order is **$\mathcal{G}_\ell$-measurable**; by Lemma 4.3 and mutual independence across disjoint pairs, the boundary differences $\{u_{a_i} - v_{b_i} : A_i = 1\}$ are mutually independent and **exact uniform on $[0, W/2)$**; the untouched modular differences $\{(X^{(a_i)}_j - Y^{(b_i)}_j) \bmod m_j : A_i = 1, j > j_{\mathrm{cut}}\}$ are mutually independent, **exact uniform on $\prod_{j > j_{\mathrm{cut}}} \mathbb{Z}_{m_j}$**, and independent of $\{u_{a_i} - v_{b_i}\}$; and exact-matched coordinates are $0$. After padding any deficit in the shadow algorithm with fresh i.i.d. $\mathrm{Unif}(\mathcal{B}_{\ell+1})$ elements, the $L_{\ell+1}$ output elements are conditionally (given $\mathcal{G}_\ell$)—and hence **unconditionally**—i.i.d. exact uniform on $\mathcal{B}_{\ell+1}$, and independent across distinct level-$(\ell+1)$ nodes (since merges at the same level operate on disjoint subtrees).
3. **List-size survival across all levels:** In each bucket $\beta$, $M_L(\beta) \sim \mathrm{Bin}(L_\ell, p_L)$ with $p_L \ge \frac{7}{8 N_B}$ ($\mu_L \ge 875 \ln p$) and $M_R(\beta) \sim \mathrm{Bin}(L_\ell, p_R)$ with $p_R \ge \frac{7}{16 N_B}$ ($\mu_R \ge 437.5 \ln p$). By a multiplicative Chernoff bound ($\delta = 1/3$),
   $$\Pr\!\left[M_R(\beta) < \frac{7 L_\ell}{24 N_B}\right] \;\le\; \exp\!\left(-\frac{(1/3)^2}{2}\cdot 437.5 \ln p\right) \;<\; p^{-24}, \qquad \Pr\!\left[M_L(\beta) < \frac{7 L_\ell}{24 N_B}\right] \;<\; p^{-100}.$$
   By a union bound over all $N_B \le B_\ell \le p^{1/2}$ buckets, with probability $\ge 1 - 2 p^{-23.5}$ every bucket yields $P(\beta) \ge \frac{7 L_\ell}{24 N_B}$, so $P_{\mathrm{tot}} \ge \frac{7}{24} L_\ell$. Conditioned on $\mathcal{H}_\ell$ with $P_{\mathrm{tot}} \ge \frac{7}{24} L_\ell$, the count of accepted pairs is $\mathrm{Bin}(P_{\mathrm{tot}}, 1/2)$ with mean $\mu_{\mathrm{acc}} \ge \frac{7}{48} L_\ell$ (or deterministically $P_{\mathrm{tot}} > L_{\ell+1}$ when no $j^*$ exists). Since $L_{\ell+1} = \frac{1}{8} L_\ell = (1 - \frac{1}{7})\frac{7}{48} L_\ell$ and $L_\ell \ge 8 p^{1/10}$, a second multiplicative Chernoff bound ($\delta = 1/7$) gives
   $$\Pr\!\left[\sum_{i=1}^{P_{\mathrm{tot}}} A_i < L_{\ell+1} \;\middle|\; \mathcal{H}_\ell,\; P_{\mathrm{tot}} \ge \frac{7}{24} L_\ell\right] \;\le\; \exp\!\left(-\frac{(1/7)^2}{2}\cdot \frac{7}{6} p^{1/10}\right) \;=\; \exp\!\left(-\frac{1}{84} p^{1/10}\right) \;\ll\; p^{-24}.$$
   Hence $\Pr[\mathrm{FAIL}_{\ell, \nu}] \le p^{-22}$ for every merge node $(\ell, \nu)$.

Across levels $\ell = 0, \dots, t - 2$, the total volume contraction factor is at least $(p^{1/12})^{t - 1} = p^{\frac{1}{120}\log_2 p - O(1)} \gg 2 p^{\frac{1}{150}\log_2 p} \ge |J|$. Hence by level $t - 1$, $|\mathcal{B}_{t-1}| = 1$, meaning every element in the top two lists is already $0 \in J$; subtracting any element of the right top list from any element of the left top list gives $0 \in J$. By a union bound over all $K - 1 < p^{1/10}$ internal merge nodes, no $\mathrm{FAIL}_{\ell, \nu}$ occurs—so the real $K$-tree agrees identically with the shadow algorithm and succeeds—with probability at least $1 - p^{1/10} \cdot p^{-22} = 1 - O(p^{-20})$. $\square$

### 4.5 Step 4: Riemann–Roch Extraction and Full-Pipeline Success Amplification

Combining Step 1 (Cheung–Mosca group decomposition and discrete-log extraction on the generating set $S_{\mathrm{gen}}$ certified by Corollary 4.2, failing with probability $\le 1/8$), Corollary 4.2 (TV distance $\mathrm{negl}(p)$ and all-distinct leaf points with probability $1 - O(h^2 p^{-2/5})$), and Proposition 4.4 (failing with probability $O(p^{-20})$), a single end-to-end run of Steps 1–3 outputs $g_{\max}$ pairwise distinct points $\alpha_1, \dots, \alpha_{g_{\max}} \in E$ and signs $\sigma_1, \dots, \sigma_{g_{\max}} \in \{+1, -1\}$ satisfying $D + \sum_{i=1}^{g_{\max}} \sigma_i [P_{\alpha_i}^+ - \infty] = 0$ in $J$ with probability at least $1 - \frac{1}{8} - o(1) > \frac{3}{4}$. By Proposition 3.1(3), Gaussian elimination on the $g_{\max} \times 2k$ linear system over $\mathbb{F}_p$ (cost $O(k^3) = \tilde{O}(p^{3/10})$) deterministically outputs the unique (up to scaling) $(\tilde{A}, B)$, forming $Q = \tilde{A} + \theta B \in \mathbb{F}_{p^2}[X]$ (or $R = \tilde{A}(X^2) + X B(X^2) \in \mathbb{F}_p[X]$) with exact satisfaction ratio $g_{\max}/|E|$. Because any candidate output $Q$ (or $R$) is **deterministically verified** in $O(n k)$ classical time against the explicit lists $\{S_\alpha\}$ (checking $\deg Q < k$ and $s(Q) = g_{\max}/|E|$), repeating the **entire quantum pipeline (Steps 1–4, including Cheung–Mosca group decomposition)** independently $n$ times and returning the first verified solution amplifies the overall success probability to $1 - (1/4)^n = 1 - 2^{-\Omega(n)}$. $\square$

---

## 5. Classical Hardness Reduction to Logarithmic-Genus Hyperelliptic DLP

We now prove part **(ii)** of Theorems 1 and 2 under Assumption 2.3 (`LogGenus-HECC-DLP`).

**Theorem 5.1 (Modulus-Aware Classical Index-Calculus Reduction).**  
*Let $(p, F, G, \ell)$ be a public instance from $\mathsf{Gen}(p)$ (Assumption 2.3), so $h = \lfloor \frac{1}{150}\log_2 p\rfloor \ge 2$, $p \ge 100 h^2$, $F(0) \neq 0$, $G \in J = \mathrm{Jac}(C_F)(\mathbb{F}_p)$ has known prime order $\ell$, and the cofactor $f := |J|/\ell$ satisfies $f \le \frac{p}{24 h}$. Suppose a randomized polynomial-time classical algorithm $\mathcal{A}$ satisfies*
$$\varepsilon(p) \;:=\; \Pr_{D \leftarrow \langle G \rangle,\; \omega_{\mathcal{A}}}\Big[\, D \text{ is generic and } s\big(\mathcal{A}(\mathcal{I}(p, F, D, k); \omega_{\mathcal{A}})\big) \ge \frac{g_{\max} - 1/2}{|E_D|} \,\Big] \;\ge\; \varepsilon_0(p)$$
*for a known inverse-polynomial lower bound $\varepsilon_0(p) \ge p^{-c_1}$ (for either $\mathcal{I} = \mathcal{I}_1$ over $\mathbb{F}_{p^2}$ or $\mathcal{I} = \mathcal{I}_2$ over 2-folded $\mathbb{F}_p$; note that by Lemma 2.1, $\Pr_{D \leftarrow \langle G \rangle}[D \text{ is generic}] \ge \frac{19}{24}$, so any solver succeeding with non-negligible probability conditioned on generic $D \in \langle G \rangle$ also has non-negligible $\varepsilon(p)$). Then there exists a randomized polynomial-time classical algorithm $\mathcal{B}^{\mathcal{A}}(p, F, G, \ell, T)$—which requires **only** the known prime order $\ell$ and no knowledge of $f$ or $|J|$—that solves DLP in $\langle G \rangle$ with probability $\ge 1 - \mathrm{negl}(p)$.*

*Proof.* Because $s(Q) \cdot |E|$ is an integer, $s(Q) \ge (g_{\max} - 1/2)/|E|$ forces $s(Q) = g_{\max}/|E|$. By Proposition 3.1(2), whenever $\mathcal{A}$ succeeds on a generic $D \in \langle G \rangle$, we extract in deterministic $O(n k)$ classical time a vector $v(D) \in \mathbb{Z}^N$ supported on the factor base $\mathcal{FB} = \{[P_\alpha^+ - \infty] : \alpha \in X_{\mathrm{QR}}\}$ (size $N = |X_{\mathrm{QR}}| \le p$, with $v(D)_\alpha = -\sigma_\alpha$ on the $g_{\max}$ hit coordinates and $0$ elsewhere) satisfying
$$D \;=\; \sum_{\alpha \in X_{\mathrm{QR}}} v(D)_\alpha [P_\alpha^+ - \infty] \quad \text{in } J.$$

**Modulus-aware projection onto $\langle G \rangle$ (no knowledge of $f$ required).** By Remark 2.4, $f \le \frac{p}{24h}$ implies $1 \le f < \ell$, so $\gcd(f, \ell) = 1$ automatically. Hence the Sylow-$\ell$ subgroup of $J$ is $\langle G \rangle$, and $J$ splits canonically as the direct sum $J = \langle G \rangle \oplus H'$ with $|H'| = f$. Let $\pi_{\langle G \rangle} : J \to \langle G \rangle$ be the canonical projection homomorphism (algebraically $\pi_{\langle G \rangle}(X) = (f^{-1} \bmod \ell)\cdot(f X)$, which $\mathcal{B}$ never needs to evaluate), and let $e_\alpha \in \mathbb{F}_\ell$ be the (unknown) discrete log defined by $\pi_{\langle G \rangle}([P_\alpha^+ - \infty]) = e_\alpha G$. Because $\pi_{\langle G \rangle}$ fixes $\langle G \rangle$ pointwise, projecting any relation $a G = \sum_\alpha v_\alpha [P_\alpha^+ - \infty]$ in $J$ yields the exact linear identity modulo $\ell$:
$$\sum_{\alpha \in X_{\mathrm{QR}}} v_\alpha e_\alpha \;\equiv\; a \pmod \ell.$$
In particular, if $v_T \equiv \sum_{m=1}^{t^*} c_m v_m \pmod \ell$ for relations $a_m G = \sum_\alpha v_{m,\alpha}[P_\alpha^+ - \infty]$ and $(x^* + r) G = \sum_\alpha v_{T,\alpha}[P_\alpha^+ - \infty]$, taking the inner product with $(e_\alpha)$ immediately gives
$$x^* + r \;\equiv\; \sum_{\alpha} v_{T,\alpha} e_\alpha \;\equiv\; \sum_{m=1}^{t^*} c_m \sum_{\alpha} v_{m,\alpha} e_\alpha \;\equiv\; \sum_{m=1}^{t^*} c_m a_m \pmod \ell,$$
so $x^* \equiv \left(\sum_{m=1}^{t^*} c_m a_m - r\right) \bmod \ell$ using **only** the known prime modulus $\ell$.

**Base reduction $\mathcal{B}_0^{\mathcal{A}}(p, F, G, \ell, T)$ (with $2\times$ budget slack):**
1. **Random stopping index:** Sample $t^* \leftarrow \mathrm{Unif}(\{0, 1, \dots, 10 N - 1\})$.
2. **Relation collection:** Set budget $M_{\mathrm{rel}} := \lceil 20 N / \varepsilon_0(p) \rceil = \mathrm{poly}(p)$. Perform up to $M_{\mathrm{rel}}$ independent queries: sample $a_j \leftarrow \mathrm{Unif}(\mathbb{Z}_\ell)$, compute $D_j = a_j G$ via Cantor's algorithm, and if $D_j$ is generic, invoke $\mathcal{A}$ on $\mathcal{I}(p, F, D_j, k)$ with fresh randomness. Record each successful relation $(v_m, a_m) \in \mathbb{F}_\ell^N \times \mathbb{F}_\ell$ until $t^*$ relations have been collected. If fewer than $t^*$ relations are collected within $M_{\mathrm{rel}}$ queries, output `ABORT`.
3. **Target trials:** Let $W_{t^*} := \mathrm{span}_{\mathbb{F}_\ell}(v_1, \dots, v_{t^*}) \subseteq \mathbb{F}_\ell^N$, and set $K_{\mathrm{target}} := \lceil 4 / \varepsilon_0(p) \rceil = \mathrm{poly}(p)$. For $s = 1, \dots, K_{\mathrm{target}}$:
   - Sample $r_s \leftarrow \mathrm{Unif}(\mathbb{Z}_\ell)$ and set $D_{T,s} := T + r_s G = (x^* + r_s) G$.
   - If $D_{T,s}$ is generic, invoke $\mathcal{A}$ on $\mathcal{I}(p, F, D_{T,s}, k)$ with fresh randomness.
   - If $\mathcal{A}$ succeeds and outputs $v_{T,s}$, test via Gaussian elimination over $\mathbb{F}_\ell$ (cost $O(N^3 \log^2 \ell) = \mathrm{poly}(p)$) whether $v_{T,s} \in W_{t^*}$. If $v_{T,s} \equiv \sum_{m=1}^{t^*} c_m v_m \pmod \ell$, compute $\hat{x} := \left(\sum_{m=1}^{t^*} c_m a_m - r_s\right) \bmod \ell$, verify $\hat{x} G = T$ deterministically via Cantor's algorithm, and if valid, output $\hat{x}$ and halt.

**Joint probability analysis over span collection and target trials:**  
Couple Step 2 with an infinite sequence $(v_1, v_2, \dots)$ of i.i.d. relation vectors distributed as $v(D)$ conditioned on query success, and define $W_m := \mathrm{span}_{\mathbb{F}_\ell}(v_1, \dots, v_m)$ ($W_0 = \{0\}$) and
$$q_m \;:=\; \Pr_{D \leftarrow \langle G \rangle,\; \omega_{\mathcal{A}}}\big[\, v(D) \notin W_m \;\big|\; \text{query succeeds} \,\big] \;\in\; [0, 1].$$
Because each $v_{m+1}$ is independent of $W_m$ and increases $\dim_{\mathbb{F}_\ell}(W_m)$ by $1$ iff $v_{m+1} \notin W_m$, we have $\mathbb{E}[\dim_{\mathbb{F}_\ell}(W_{m+1}) - \dim_{\mathbb{F}_\ell}(W_m)] = \mathbb{E}[q_m]$. Summing over $m = 0, \dots, 10 N - 1$ and using $\dim_{\mathbb{F}_\ell}(W_{10 N}) \le N$ gives
$$\mathbb{E}_{t^*,\; W_{t^*}}[q_{t^*}] \;=\; \frac{1}{10 N} \sum_{m=0}^{10 N - 1} \mathbb{E}[q_m] \;=\; \frac{\mathbb{E}[\dim_{\mathbb{F}_\ell}(W_{10 N})]}{10 N} \;\le\; \frac{1}{10}.$$
By Markov's inequality, $\Pr_{t^*, W_{t^*}}[q_{t^*} > 1/2] \le \frac{1/10}{1/2} = \frac{1}{5}$. Independently, the number $S$ of successful queries among $M_{\mathrm{rel}} = \lceil 20 N / \varepsilon_0(p) \rceil$ i.i.d. $\mathrm{Ber}(\varepsilon(p))$ trials has mean $\mu = M_{\mathrm{rel}} \varepsilon(p) \ge 20 N > 2 t^*$. By a multiplicative Chernoff bound ($\delta = 1/2$),
$$\Pr[\text{ABORT}] \;=\; \Pr[S < t^*] \;\le\; \Pr\!\left[S \le \frac{\mu}{2}\right] \;\le\; e^{-\mu/8} \;\le\; e^{-2.5 N}.$$
Let $E_{\mathrm{good}} := \{\text{no ABORT} \land q_{t^*} \le 1/2\}$. By the union bound (for $N \ge 2$, where $e^{-2.5 N} < 1/20$), $\Pr[E_{\mathrm{good}}] \ge 1 - \frac{1}{5} - e^{-2.5 N} > \frac{3}{4}$.

Now condition on any realization $(t^*, W_{t^*}) \in E_{\mathrm{good}}$. Because $r_s \leftarrow \mathrm{Unif}(\mathbb{Z}_\ell)$, each target query $D_{T,s} = T + r_s G$ is identically distributed to a fresh uniform element of $\langle G \rangle$, independent of $W_{t^*}$ and of all other target trials. Thus each trial $s \in \{1, \dots, K_{\mathrm{target}}\}$ independently yields a valid relation $v_{T,s} \in W_{t^*}$ (which deterministically recovers $x^*$) with conditional probability $\varepsilon(p)(1 - q_{t^*}) \ge \varepsilon(p)/2 \ge \varepsilon_0(p)/2$. Across $K_{\mathrm{target}} = \lceil 4/\varepsilon_0(p) \rceil$ conditionally independent trials,
$$\Pr\big[\mathcal{B}_0^{\mathcal{A}} \text{ recovers } x^* \;\big|\; E_{\mathrm{good}}\big] \;\ge\; 1 - \left(1 - \frac{\varepsilon_0(p)}{2}\right)^{\lceil 4/\varepsilon_0(p) \rceil} \;\ge\; 1 - e^{-2} \;>\; \frac{4}{5}.$$
Therefore, a single execution of $\mathcal{B}_0^{\mathcal{A}}$ succeeds with unconditional probability strictly greater than $\frac{3}{4} \cdot \frac{4}{5} = \frac{3}{5}$.

**Outer amplification:** Repeating the **entire** base reduction $\mathcal{B}_0^{\mathcal{A}}$ (fresh $t^*$, fresh span $W_{t^*}$, and fresh target trials) independently $\lceil (\log_2 p)^2 \rceil$ times and returning the first verified $\hat{x}$ satisfying $\hat{x} G = T$ solves DLP in $\langle G \rangle$ with probability at least $1 - (2/5)^{\lceil (\log_2 p)^2 \rceil} = 1 - \mathrm{negl}(p)$ in total classical time $\mathrm{poly}(p, 1/\varepsilon_0(p)) = \mathrm{poly}(p)$. $\square$

**Corollary 5.2 (Averaged Ensemble Hardness Under Assumption 2.3).**  
*Assume Premise (2.3a) (efficient parameter sampler $\mathsf{Gen}(p)$) and Premise (2.3b) (averaged polynomial-in-$p$ DLP hardness on $\mathsf{Gen}(p)$). Then no randomized classical polynomial-time algorithm $\mathcal{A}$ satisfies*
$$\eta(p) \;:=\; \Pr_{\pi = (p, F, G, \ell) \leftarrow \mathsf{Gen}(p),\; D \leftarrow \langle G \rangle,\; \omega_{\mathcal{A}}}\Big[\, D \text{ is generic and } s\big(\mathcal{A}(\mathcal{I}(p, F, D, k); \omega_{\mathcal{A}})\big) \ge \frac{g_{\max} - 1/2}{|E_D|} \,\Big] \;\ge\; p^{-c_0}$$
*for any constant $c_0 > 0$ along an infinite sequence of primes $p$ (and hence the same holds conditioned on generic $D$, since $\Pr_{D \leftarrow \langle G \rangle}[D \text{ generic}] \ge \frac{19}{24}$ for every $\pi$ by Lemma 2.1).*

*Proof.* For each tuple $\pi = (p, F, G, \ell)$ in the support of $\mathsf{Gen}(p)$, let $\varepsilon_\pi := \Pr_{D \leftarrow \langle G \rangle, \omega_{\mathcal{A}}}[D \text{ generic and } \mathcal{A} \text{ succeeds on } \mathcal{I}(p, F, D, k)] \in [0, 1]$, so $\mathbb{E}_{\pi \leftarrow \mathsf{Gen}(p)}[\varepsilon_\pi] = \eta(p)$. Fix the **common inverse-polynomial threshold** $\varepsilon_0(p) := \frac{1}{2} p^{-c_0}$, and define the set of good parameter tuples $\mathcal{G}_{\mathrm{good}}(p) := \{\pi : \varepsilon_\pi \ge \varepsilon_0(p)\}$. On every prime $p$ with $\eta(p) \ge p^{-c_0}$, standard averaging gives
$$p^{-c_0} \;\le\; \eta(p) \;\le\; \Pr_{\pi \leftarrow \mathsf{Gen}(p)}[\pi \in \mathcal{G}_{\mathrm{good}}(p)] \cdot 1 + 1 \cdot \varepsilon_0(p) \implies \Pr_{\pi \leftarrow \mathsf{Gen}(p)}[\pi \in \mathcal{G}_{\mathrm{good}}(p)] \;\ge\; \frac{1}{2} p^{-c_0}.$$
Define $\mathcal{B}_{\mathrm{avg}}^{\mathcal{A}}(\pi, T)$ to execute a single run of the base reduction $\mathcal{B}_0^{\mathcal{A}}(\pi, T)$ from Theorem 5.1 with the **common fixed parameter** $\varepsilon_0(p) = \frac{1}{2} p^{-c_0}$ (so the query budgets $M_{\mathrm{rel}} = \lceil 20 N / \varepsilon_0(p) \rceil$ and $K_{\mathrm{target}} = \lceil 4 / \varepsilon_0(p) \rceil$ are fixed polynomials in $p$, enforcing a **uniform polynomial-in-$p$ time budget on every input tuple $\pi$**, simply aborting within that budget on tuples $\pi \notin \mathcal{G}_{\mathrm{good}}(p)$). On every good tuple $\pi \in \mathcal{G}_{\mathrm{good}}(p)$, Theorem 5.1 guarantees $\Pr_{x \leftarrow \mathbb{Z}_\ell}[\mathcal{B}_0^{\mathcal{A}}(\pi, x G) = x] > \frac{3}{5}$. Averaging over $\pi \leftarrow \mathsf{Gen}(p)$ and $x \leftarrow \mathbb{Z}_\ell$ yields
$$\Pr_{\pi \leftarrow \mathsf{Gen}(p),\; x \leftarrow \mathbb{Z}_\ell}\big[\mathcal{B}_{\mathrm{avg}}^{\mathcal{A}}(\pi, x G) = x\big] \;\ge\; \Pr[\pi \in \mathcal{G}_{\mathrm{good}}(p)] \cdot \frac{3}{5} \;\ge\; \frac{3}{10} p^{-c_0}$$
along an infinite sequence of primes $p$, contradicting Premise (2.3b). $\square$

**Remark 5.3 (Comparison with Classical Baselines).**  
Notice why standard classical attacks fail against $\mathcal{I}_1$ and $\mathcal{I}_2$:
- **Guruswami–Sudan list recovery:** requires agreement $> \sqrt{|S_\alpha| \cdot k \cdot n} = \sqrt{2(p-1) \cdot k \cdot n} = \Omega(n^{21/20} \sqrt{\log n}) \gg n$, failing completely.
- **Prange / linear-algebra interpolation:** choosing $2k - 1$ arbitrary points $\alpha_i \in E$ and signs $\sigma_i$ yields a $2k \times (2k-1)$ homogeneous linear system with a nonzero solution $(\tilde{A}, B)$ attaining $2k - 1$ hits. The remaining degree-$h$ factor $R_Q(X) / \prod_{i=1}^{2k-1}(X - \alpha_i)$ must split completely into $h$ distinct linear factors over $\mathbb{F}_p$ (every $\mathbb{F}_p$-root $r$ of $R_Q$ automatically satisfies $F(r) = (A(r)/B(r))^2 \in \mathrm{QR}_p$, hence lies in $X_{\mathrm{QR}}$ for $\mathcal{I}_1$, and independently lies in $(\mathbb{F}_p^\times)^2$ with probability $1/2$ for $\mathcal{I}_2$). Thus random linear-algebra trials hit $g_{\max} = 2k + h - 1$ with probability $\approx \frac{1}{h!} = p^{-\Theta(\log\log p)}$ for $\mathcal{I}_1$ and $\approx \frac{1}{h! 2^h}$ for $\mathcal{I}_2$—both negligible in $p = \Theta(n)$.

---

## 6. Theorem 3: Four Structural Barriers for Scalar ($m=1$) Prime-Field OPI

Theorems 1 and 2 eliminate both the membership oracle and the superpolynomial field size of Sun–Wootters (`arXiv:2610.12357`, Thm. 1.14/7.7) for **scalar OPI over $\mathbb{F}_{p^2}$** ($q = p^2 = \Theta(n^2)$) and **2-folded OPI over $\mathbb{F}_p$** ($p = \Theta(n)$). We now prove four rigorous structural theorems characterizing the remaining obstruction to **scalar ($m=1$) OPI over prime fields $\mathbb{F}_p$** with $p = \mathrm{poly}(n)$.

### 6.1 Barrier 3a: Black-Box Meta-Obstruction for Post-Quantum Assumptions

**Theorem 3a (Oracle-Substitution Meta-Obstruction under Non-Rewinding Black-Box Reductions).**  
*Let $\mathcal{E} = \{\mathcal{E}_n\}$ be any explicit ensemble of OPI instances over prime fields $\mathbb{F}_p$ with $p = \mathrm{poly}(n)$. Let $\mathcal{R}$ be a **non-rewinding classical black-box PPT oracle reduction** for a computational (search or decisional) assumption $\mathsf{A}$, meaning $\mathcal{R}$ interacts with an arbitrary randomized classical input-output oracle $\mathcal{O}$ solely by sending classical OPI instances $I$ and receiving classical candidate polynomials $Q = \mathcal{O}(I)$ (without inspecting, fixing, or rewinding $\mathcal{O}$'s internal randomness), and breaks $\mathsf{A}$ with advantage $\delta(n)$ whenever $\mathcal{O}$ satisfies an input-output OPI guarantee $\mathcal{G}$ on $\mathcal{R}$'s induced query distribution. Suppose there is a uniform polynomial-time quantum algorithm $\mathcal{Q}$ that satisfies that same guarantee $\mathcal{G}$ on $\mathcal{R}$'s query distribution (for instance, when each query of $\mathcal{R}$ is marginally distributed as $\mathcal{E}_n$ and $\mathcal{Q}$ achieves $s(\mathcal{Q}(I)) \ge s_Q > s_C$ on $\mathcal{E}_n$ with probability $1 - \mathrm{negl}(n)$). Then $\mathcal{R}^{\mathcal{Q}}$ is a uniform **quantum polynomial-time (QPT) attack** that breaks $\mathsf{A}$ with the same inherited advantage $\delta(n)$.*

*Proof.* Because $p = \mathrm{poly}(n)$, every instance $I$ queried by $\mathcal{R}$ is a classical bitstring of length $\mathrm{poly}(n)$, and every response $Q = \mathcal{Q}(I)$ is a classical polynomial of degree $< k$ (at most $k \lceil\log_2 p\rceil = \mathrm{poly}(n)$ bits). Because $\mathcal{R}$ is non-rewinding and purely black-box in the input-output behavior of $\mathcal{O}$, replacing each oracle query $I$ with an independent execution of $\mathcal{Q}(I)$ (measuring and returning the classical polynomial $Q$) produces a uniform polynomial-time quantum algorithm $\mathcal{R}^{\mathcal{Q}}$ whose oracle transcript satisfies $\mathcal{G}$ by hypothesis, hence breaks $\mathsf{A}$ with the exact same inherited breaking advantage $\delta(n)$. $\square$

**Scope and Consequence.** Within this standard non-rewinding black-box model (when $\mathcal{Q}$ solves $\mathcal{R}$'s query distribution), no classical reduction can prove (ii) of PC-7723 from a cryptographic assumption $\mathsf{A}$ such as **LWE**, **Ring-LWE**, or **SIS** without yielding a QPT attack breaking $\mathsf{A}$ with the same non-negligible advantage $\delta(n)$. *(Note: We restrict this conclusion strictly to a QPT attack with the inherited advantage $\delta(n)$; deducing worst-case complexity inclusions such as $\mathsf{A} \in \mathsf{BQP}$ or $\mathsf{NP} \subseteq \mathsf{BQP}$ would additionally require worst-case correctness and amplification hypotheses on $\mathcal{R}$.)* Bypassing this obstruction requires either a **non-black-box** reduction, a rewinding/randomness-fixing reduction, or a reduction whose queries lie outside the distribution solved by $\mathcal{Q}$ (analogous to the open problem of non-interactive classical-verification proofs of quantumness from LWE without random oracles). Consequently, **Shor-breakable (Abelian HSP)** assumptions are the natural class for standard black-box cryptographic resolutions of PC-7723.

### 6.2 Barrier 3b: Constant-Degree & Riemann–Roch Scalar Collapse

**Theorem 3b (Low-Degree and Constant-$B$ Collapse).**  
1. *(Constant-degree collapse)* If an explicit $p = \mathrm{poly}(n)$ scalar OPI ensemble admits solutions of degree $k = O(1)$ (such as the $k = 1$ constant-polynomial embedding of Sun–Wootters Section 7), exhaustive search over all $p^k = \mathrm{poly}(n)$ polynomials solves the ensemble deterministically in $O(n p^k) = \mathrm{poly}(n)$ classical time.
2. *(Riemann–Roch constant-$B$ barrier—projective density and actual split-divisor sampling)* In our hyperelliptic construction on $C: Y^2 = F(X)$ of genus $h \ge 2$ ($p \ge 100 h^2$, $F(0) \neq 0$, $D = (u, v)$ generic), attempting to collapse $(\tilde{A}, B) \in \mathbb{F}_p[X]^2$ to a **single** prime-field polynomial $\tilde{A} \in \mathbb{F}_p[X]$ ($\deg \tilde{A} \le k$) by restricting to constant $B \in \mathbb{F}_p^\times$ (i.e., $\phi(X, Y) = (u\tilde{A} - v c) + c Y \in \mathcal{L}(2(k+h)\infty - D)$, yielding $g = 2k + h$ split residual points and lists $S_\alpha \subset \mathbb{F}_p$ of size $2$) faces two quantitative obstructions:
   - *(Projective-space density and cost ratio)* The Riemann–Roch space $\mathcal{L}(2(k+h)\infty - D)$ has vector-space dimension $(k + 1) + k = 2k + 1$ (projective size $\frac{p^{2k+1}-1}{p-1}$), while the valid constant-$B$ lines ($B = c \in \mathbb{F}_p^\times$, normalized to $c = 1$ with arbitrary $\deg \tilde{A} \le k$) form a subset of exact size $p^{k+1}$ (codimension $k - 1$). Thus a uniform line in $\mathbb{P}\mathcal{L}(2(k+h)\infty - D)$ has constant $B \neq 0$ with exact probability $\frac{p^{k+1}(p-1)}{p^{2k+1}-1} < p^{-(k-1)}$. The **ratio** of classical exhaustive-search cost $p^{k+1}$ to this projective rejection-sampling cost $p^{k-1}$ is only $p^2$ (a polynomial factor), so $p^{k-1} = \mathrm{poly}(p) \iff k = O(1) \iff p^{k+1} = \mathrm{poly}(p)$.
   - *(Actual split-divisor sampling)* Let $\mathcal{S}_g(D)$ be the set of all unordered $g$-subsets $S = \{P_{\alpha_1}^{\sigma_1}, \dots, P_{\alpha_g}^{\sigma_g}\}$ of $\{P_\alpha^\pm : \alpha \in E_D\}$ with pairwise distinct $x$-coordinates $\alpha_i \in E_D$ satisfying $D + \sum_{i=1}^g [P_{\alpha_i}^{\sigma_i} - \infty] = 0$ in $J$, and let $\mathcal{S}_g^{\mathrm{const}}(D) \subseteq \mathcal{S}_g(D)$ be the subset arising from constant $B \in \mathbb{F}_p^\times$. Then $|\mathcal{S}_g^{\mathrm{const}}(D)| \le p^{k+1}$, while for all $g = 2k + h$ with $k \ge 2h$ and $g \le p^{1/4}$ (including our entire Section 4 parameter regime $k = \Theta(p^{1/10}\log p)$) and sufficiently large $p$,
     $$|\mathcal{S}_g(D)| \;\ge\; \frac{p^{2k}}{4 (2g)^{2k + h}}, \qquad\text{so}\qquad \Pr_{S \leftarrow \mathrm{Unif}(\mathcal{S}_g(D))}\big[S \in \mathcal{S}_g^{\mathrm{const}}(D)\big] \;\le\; 4 p (2g)^h \left(\frac{4 g^2}{p}\right)^k \;\le\; 4 \cdot 4^k \cdot p^{1 - k/3} \;=\; p^{-\Omega(k)}.$$

*Proof of the split-divisor bound.* Every $S \in \mathcal{S}_g^{\mathrm{const}}(D)$ is cut out (away from $D$) by $\phi = (u\tilde{A} - v) + Y$ for some $\tilde{A} \in \mathbb{F}_p[X]$ with $\deg \tilde{A} \le k$, so $|\mathcal{S}_g^{\mathrm{const}}(D)| \le p^{k+1}$. Conversely, let $T_{\mathrm{all}}(r)$ be the number of ordered $r$-tuples from $\{P_\alpha^\pm : \alpha \in E_D\}$ (size $2n \ge \frac{p}{2}$) summing to $-D$ in $J$. By Weil's full-curve character-sum bound (Lemma 4.1 with $I = \mathbb{F}_p, t = 0$), every nontrivial character $\chi \in \widehat{J} \setminus \{1\}$ satisfies $|\hat{\mu}(\chi)| \le \frac{(2h-2)\sqrt{p} + 4h + 2}{2n} \le p^{-1/3}$ for sufficiently large $p$. For $g = 2k + h \ge 5h$, Fourier inversion gives
$$\left|\frac{T_{\mathrm{all}}(g)}{(2n)^g / |J|} - 1\right| \;\le\; |J| \cdot p^{-g/3} \;\le\; 2 p^{h - 5h/3} \;=\; 2 p^{-2h/3} \;<\; \frac{1}{4},$$
and likewise $T_{\mathrm{all}}(g - 2) \le \frac{2(2n)^{g-2}}{|J|}$. The number of ordered $g$-tuples in $T_{\mathrm{all}}(g)$ with at least one repeated $x$-coordinate $\alpha_i = \alpha_j$ is at most $\binom{g}{2} \cdot 4n \cdot T_{\mathrm{all}}(g - 2) \le \frac{4 g^2}{n} \cdot \frac{(2n)^g}{|J|} < \frac{1}{4}\frac{(2n)^g}{|J|}$ (since $g \le p^{1/4}$). Thus at least $\frac{1}{2}\frac{(2n)^g}{|J|}$ ordered $g$-tuples have pairwise distinct $x$-coordinates. Dividing by $g! \le g^g$ and using $|J| \le 2 p^h$ and $2n \ge p/2$ yields
$$|\mathcal{S}_g(D)| \;\ge\; \frac{(2n)^g}{2 |J| g!} \;\ge\; \frac{1}{4 p^h}\left(\frac{p}{2g}\right)^{2k + h} \;=\; \frac{p^{2k}}{4 (2g)^{2k + h}}.$$
Dividing $|\mathcal{S}_g^{\mathrm{const}}(D)| \le p^{k+1}$ by $|\mathcal{S}_g(D)|$ gives $4 p (2g)^h (4g^2/p)^k$. Since $g \le p^{1/4}$ gives $4g^2/p \le 4 p^{-1/2}$ and $(2g)^h \le p^{h/3}$ (for large $p$), and $k \ge 2h$ gives $h/3 - k/2 \le -k/3$, this ratio is at most $4 \cdot 4^k \cdot p^{1 - k/3} = p^{-\Omega(k)}$. $\square$

### 6.3 Barrier 3c: Genus-0 Cheng–Wan Exponent Mismatch ($\mathbb{F}_{p^h}^\times$ vs $\mathrm{Jac}(C)(\mathbb{F}_p)$)

The Cheng–Wan reduction (`SIAM J. Comput. 2007`, `arXiv:0802.1220`, Thm. 2.1–2.2) **does** reduce Discrete Logarithm in $\mathbb{F}_{p^h}^\times$ to **scalar ($m = 1$) OPI over prime fields $\mathbb{F}_p$** ($n = p$, singleton lists $S_\alpha = \{f(\alpha)/h(\alpha) + \alpha^k\}$, degree bound $k = g - h$). Why does Shor + $K$-tree **fail** to give a separation for Cheng–Wan over $\mathbb{F}_{p^h}^\times$, whereas it **succeeds** for Theorems 1–2 over $\mathrm{Jac}(C)(\mathbb{F}_p)$?

**Theorem 3c (Asymptotic Exponent Gap Among the Analyzed Algorithms).**  
*Restricting the runtime comparison specifically to the three algorithm families analyzed here—quantum Shor + $K$-tree modular subset-sum post-processing (with $K \le n = \Theta(p)$), classical $L[1/3]$ Number/Function Field Sieve (for $\mathbb{F}_{p^h}^\times$), and classical $L[1/2]$ Enge–Gaudry index calculus (for $\mathrm{Jac}(C)(\mathbb{F}_p)$)—for a group of order $M = \Theta(p^h)$ with $n = \Theta(p)$ factor-base items:*
1. *A $K$-tree algorithm of depth $t \le \log_2 n$ requires list size $\exp(\Omega(\frac{h \ln p}{1 + t})) = \exp(\Omega(h))$ (and even with unconstrained $K$, runtime $\exp(\Omega(\sqrt{h \ln p}))$), so it runs in $\mathrm{poly}(p)$ time only when $\log_2 M = O((\log p)^2)$, i.e., $h = O(\ln p)$.*
2. *In $\mathbb{F}_{p^h}^\times$ (genus $0$), classical $L_{p^h}[1/3, c] = \exp\!\left((c + o(1))(h \ln p)^{1/3}(\ln(h\ln p))^{2/3}\right)$ algorithms satisfy*
   $$\frac{\ln L_{p^h}[1/3, c]}{\ln p} \;=\; (c + o(1)) \left(\frac{h (\ln(h \ln p))^2}{(\ln p)^2}\right)^{1/3}.$$
   *At $h = O(\ln p)$, this ratio is $O((\ln\ln p)^{2/3} / (\ln p)^{1/3}) \to 0$, so classical $L[1/3]$ solves $\mathbb{F}_{p^h}^\times$-DLP in sublinear time $p^{o(1)}$. Conversely, $L_{p^h}[1/3, c] = p^{\omega(1)}$ holds if and only if*
   $$h \;=\; \omega\!\left(\frac{(\ln p)^2}{(\ln\ln p)^2}\right)$$
   *(for example, $h = \lceil (\ln p)^2 / \ln\ln p \rceil$ already gives $\ln L_{p^h}[1/3, c] / \ln p = \Theta((\ln\ln p)^{1/3}) \to \infty$). Because $h = \omega((\ln p)^2/(\ln\ln p)^2)$ exceeds the $K$-tree polynomial-time ceiling $h = O(\ln p)$ by a super-constant factor $\omega(\ln p / (\ln\ln p)^2)$, the $K$-tree post-processor takes superpolynomial time $\exp(\Omega(h)) = p^{\omega(\ln p / (\ln\ln p)^2)}$ throughout the entire superpolynomial $L[1/3]$ regime.*
3. *In $\mathrm{Jac}(C)(\mathbb{F}_p)$ (hyperelliptic genus $h$), classical $L_{p^h}[1/2, c] = \exp\!\left((c + o(1))\sqrt{h \ln p \cdot \ln(h \ln p)}\right)$ index calculus satisfies at $h = c_h \log_2 p$:*
   $$\frac{\ln L_{p^h}[1/2, c]}{\ln p} \;=\; \Theta\!\left(\sqrt{c_h \ln\ln p}\right) \;\longrightarrow\; \infty,$$
   *giving superpolynomial classical runtime $p^{\Theta(\sqrt{\log\log p})}$ inside the exact $h = \Theta(\ln p)$ polynomial-time window of our $K$-tree algorithm.*

*(Note: Theorem 3c compares only these specific algorithm families and does not preclude other quantum post-processing algorithms beyond $K$-tree or future classical algorithmic breakthroughs.)*

### 6.4 Barrier 3d: Planted-PRG Circularity & Balanced Prime-Field Weil Self-Encoding

1. **Planted-PRG Circularity (under explicit PRG-indistinguishability hypotheses):** Let $G : \{0,1\}^\lambda \to \mathbb{F}_p^k$ be a Shor-breakable pseudorandom generator with public state $\mathsf{pub}$ (for example, Blum–Blum–Shub outputting bits prior to a published final state $\mathsf{pub} = (N, x_L)$, so Shor's algorithm factors $N$ and recovers the seed $s$ from $\mathsf{pub}$). Assume the **PRG-indistinguishability hypothesis given $\mathsf{pub}$**: under the underlying assumption (e.g., Factoring / Quadratic Residuosity), $(\mathsf{pub}, G(s))$ is computationally indistinguishable to classical PPT algorithms from $(\mathsf{pub}, U)$ where $U \leftarrow \mathrm{Unif}(\mathbb{F}_p^k)$ is independent of $\mathsf{pub}$. Let $\mathcal{E}_{\mathrm{PRG}}$ be the OPI ensemble that embeds $\mathsf{pub}$ in $o(n)$ coordinates (or publishes $\mathsf{pub}$ explicitly), sets $Q^* = G(s) \in \mathbb{F}_p[X]_{<k}$, and draws random lists $S_i \subset \mathbb{F}_p$ of density $\rho$ conditioned on $Q^*(\alpha_i) \in S_i$ on the remaining coordinates; let $\mathcal{E}_{\mathrm{unif\text{-}planted}}$ be the identical ensemble with $Q^* = U \leftarrow \mathrm{Unif}(\mathbb{F}_p[X]_{<k})$. By a standard single-step PRG hybrid, for every classical PPT solver $\mathcal{A}$,
   $$\Pr\big[\mathcal{A}(\mathcal{E}_{\mathrm{PRG}}) \text{ succeeds}\big] \;\le\; \Pr\big[\mathcal{A}(\mathcal{E}_{\mathrm{unif\text{-}planted}}) \text{ succeeds}\big] + \mathrm{negl}(n).$$
   Crucially, this hybrid removes only the PRG structure of $Q^*$ and still leaves a high-scoring planted polynomial $Q^*$ in $\mathcal{E}_{\mathrm{unif\text{-}planted}}$. Thus it does **not** reduce classical hardness of $\mathcal{E}_{\mathrm{PRG}}$ to Factoring alone; any classical hardness proof via this hybrid must additionally assume that *Uniform-Planted OPI* ($\mathcal{E}_{\mathrm{unif\text{-}planted}}$) is itself classically hard, which is circular with respect to PC-7723.
2. **Positive Prime-Field Algebraic Tool (Balanced Weil Self-Encoding):** Remarkably, even over **prime fields $\mathbb{F}_p$** with **balanced** lists $|S_a| = (p+1)/2$, Weil's character-sum bound enforces exact nonlinear polynomial identities:

**Proposition 3d (Balanced Prime-Field Quadratic Self-Encoding).**  
*Let $p > 2$ be prime, $M \ge 1$, $k = 3M - 1$, and define the balanced prime-field OPI instance on $\alpha \in \mathbb{F}_p$ by*
$$S_\alpha \;:=\; \big\{ y \in \mathbb{F}_p : 4 \alpha^M y + 1 \in \mathrm{QR}_p \cup \{0\} \big\},$$
*where $|S_\alpha| = (p+1)/2$ for every $\alpha \in \mathbb{F}_p^\times$ and $S_0 = \mathbb{F}_p$. Then:*
1. *For every $G \in \mathbb{F}_p[X]$ with $\deg G < M$, $Q(X) = G(X) + X^M G(X)^2$ has $\deg Q < k$ and attains $s(Q) = 1$.*
2. *Conversely, for every $Q \in \mathbb{F}_p[X]$ with $\deg Q < k$: if $s(Q) > \frac{1}{2} + \frac{k + M - 1}{2\sqrt{p}} + \frac{k + M}{p}$, then there exists a unique $G \in \mathbb{F}_p[X]$ with $\deg G < M$ such that $Q(X) = G(X) + X^M G(X)^2$.*

*Proof.* Set $P_Q(X) := 4 X^M Q(X) + 1$ ($\deg P_Q \le k + M - 1$). If $Q = G + X^M G^2$, then $P_Q(X) = (2 X^M G(X) + 1)^2$, so $P_Q(\alpha) \in \mathrm{QR}_p \cup \{0\}$ for all $\alpha \in \mathbb{F}_p$ ($s(Q) = 1$). Conversely, if $P_Q(X)$ is not of the form $c H(X)^2$ with $c \in \mathrm{QR}_p$, Weil's bound for the Legendre symbol $\chi_2$ gives $\left|\sum_{\alpha \in \mathbb{F}_p} \chi_2(P_Q(\alpha))\right| \le (\deg P_Q - 1)\sqrt{p}$ (and $P_Q$ has at most $\deg P_Q$ roots), whence
$$s(Q) \;\le\; \frac{1}{2} + \frac{\deg P_Q - 1}{2\sqrt{p}} + \frac{\deg P_Q}{p} \;\le\; \frac{1}{2} + \frac{k + M - 1}{2\sqrt{p}} + \frac{k + M}{p}.$$
Hence exceeding this threshold forces $4 X^M Q(X) + 1 = c H(X)^2$ ($c \in \mathrm{QR}_p$). Evaluating at $X = 0$ gives $c H(0)^2 = 1$, so absorbing $\sqrt{c}$ into $H$ and choosing sign gives $H(0) = 1$ and $(H(X) - 1)(H(X) + 1) = 4 X^M Q(X)$. Because $\gcd(H - 1, H + 1) = \gcd(H - 1, 2) = 1$ and $X \mid (H - 1)$, we have $X^M \mid (H - 1)$; writing $H(X) - 1 = 2 X^M G(X)$ yields $4 X^M Q(X) = 4 X^M(G(X) + X^M G(X)^2)$, so $Q(X) = G(X) + X^M G(X)^2$ with $\deg G < M$. $\square$

---

## 7. Computational Verification Summary

The standalone verification script `verify.py` (pure Python standard library, zero external dependencies, deterministic seeds, runs in $< 3\text{ s}$ under `python3 -u -B -I -W error verify.py`) executes 6 end-to-end checks:
1. **Jacobian Arithmetic, $F(0)=0$ Counterexample & Shift Isomorphism, and Bombieri–Weil Bounds (`C : Y^2 = X^5 + X + 19` over $\mathbb{F}_{101}$, $h = 2$):** Verifies prime Jacobian order $M = 10243$, Cantor associativity, exact Weil full-curve character-sum bound, Bombieri–Weil + Pólya–Vinogradov interval bounds on both $X_{\mathrm{QR}}$ and $X_{\mathrm{QR}}^{(2)}$, and explicitly reproduces the $F(0) = 0$ obstruction on $Y^2 = X^5 + X^2 + X$ over $\mathbb{F}_{101}$ (confirming $D_0 = ((0, 1), ())$ has exact order $2$, $\chi_0([P_\alpha^\pm - \infty]) = (\alpha/p) = +1$ identically on $X_{\mathrm{QR}}^{(2)}$, and the shift $X \mapsto X + 1$ maps to $F_{\mathrm{shift}}(0) = 3 \neq 0$).
2. **Exact Half-Width Uniformity, Modular-Subtraction Box Invariance, and Non-Cyclic Abelian $K$-Tree:** Exhaustively verifies Lemma 4.3 over all pairs $(u, v)$ for $W \in \{4, 10, 24, 60\}$, explicitly tests the modular-subtraction merge of $(1, 0)$ and $(1, 1)$ in box $(2, 2)$ with budget $2$ (confirming output $(0, 1) \in [0, 1) \times [0, 2)$ and exact uniformity over $\mathbb{Z}_2 \times \mathbb{Z}_2$), and executes the 2-level bucket-filtered $K$-tree on $\mathbb{Z}_{97} \times \mathbb{Z}_{101}$.
3. **Theorem 1 (Scalar OPI over $\mathbb{F}_{101^2}$, $q = 10201$, $n = 50$, $k = 6$, $g_{\max} = 13$):** Recovers $(F, u, v)$ purely from $\{S_\alpha\}$ via rational reconstruction, solves the relation via the 2-level $K$-tree, verifies Riemann–Roch uniqueness ($\dim(\text{nullspace}) = 1$, $\deg B = 5$, $B(\alpha_i) \neq 0$), achieves exact maximum score $13/50 = 0.26$, and verifies exact relation extraction back into $J$.
4. **Theorem 2 (2-Folded OPI over $\mathbb{F}_{101}$, $p = 101$, $n^{(2)} = 27$, $\deg R < 10$, $g_{\max} = 11$):** Solves directly over $E_D^{(2)}$, builds $R(X) = \tilde{A}(X^2) + X B(X^2) \in \mathbb{F}_{101}[X]$, achieves exact maximum score $11/27 = 0.4074$, verifies relation extraction, and compares genus-$3$ linear-algebra baseline rates.
5. **Modulus-Aware Classical Index-Calculus DLP Reduction (Theorem 5.1 & Lemma 2.1):** Recovers the exact secret discrete logarithm in both (a) the prime-order Jacobian $Y^2 = X^5 + X + 19$ ($M = 10243$, secret `7319`) and (b) the cofactor-$2$ curve $Y^2 = X^5 + X + 22$ over $\mathbb{F}_{101}$ ($|J| = 9874 = 2 \cdot 4937$, prime subgroup order $\ell = 4937$, using **only** $\ell = 4937$ without knowing $f = 2$ or $|J|$), and checks Lemma 2.1's generic-divisor density bound directly.
6. **Theorem 3b/3c/3d Verification:** Verifies balanced prime-field Weil self-encoding over $\mathbb{F}_{1009}$, verifies the Theorem 3c threshold counterexample $h = \lceil (\ln p)^2 / \ln\ln p \rceil$ gives $\ln L_{p^h}[1/3] / \ln p \to \infty$ (strictly increasing across $\log_2 p \in \{10^3, 10^4, 10^5, 10^6\}$) while $\ln L_{p^h}[1/3]/\ln p \to 0$ and $\ln L_{p^h}[1/2]/\ln p \to \infty$ along $h = \frac{1}{150}\log_2 p$, and checks the Theorem 3b split-divisor upper bound formula.

---

## 8. References

1. Y. Sun and M. Wootters, *Improved Local Leakage Resilience of Shamir Secret Sharing and Worst-Case Optimal Polynomial Intersection*, `arXiv:2610.12357` (v2, Nov. 2026).
2. S. P. Jordan, N. Shutty, M. Wootters, A. Zalcman, A. Schmidhuber, R. King, S. V. Isakov, T. Khattar, and R. Babbush, *Optimization by Decoded Quantum Interferometry*, `arXiv:2408.08292` (2024).
3. T. Yamakawa and M. Zhandry, *Verifiable Quantum Advantage without Structure*, FOCS 2022 / J. ACM 71(3) (2024).
4. Q. Cheng and D. Wan, *On the List and Bounded Distance Decodability of Reed–Solomon Codes*, SIAM J. Comput. 37(1):195–209 (2007).
5. Q. Cheng and D. Wan, *Complexity of Decoding Positive-Rate Reed–Solomon Codes*, `arXiv:0802.1220` (2008).
6. V. Lyubashevsky, *On Random High Density Subset Sums*, RANDOM 2005, LNCS 3624, pp. 378–389 (2005).
7. A. Enge and P. Gaudry, *A General Framework for Subexponential Discrete Logarithm Algorithms*, Acta Arith. 102(1):83–103 (2002).
8. A. Enge, P. Gaudry, and E. Thomé, *An $L(1/3)$ Discrete Logarithm Algorithm for Low Degree Curves*, J. Cryptology 24(1):24–41 (2011).
9. K. Cheung and M. Mosca, *Decomposing Finite Abelian Groups*, Quantum Inf. Comput. 1(3):26–32 (2001).
10. E. Bombieri, *On Exponential Sums in Finite Fields*, Amer. J. Math. 88(1):71–105 (1966).
11. D. Wan and J. Zhang, *NP-Hardness of Bounded Distance Decoding for Reed–Solomon Codes*, `arXiv:2609.29120` (Sept. 2026).
12. M. I. Franco Garrido and A. Chailloux, *Regev's Reduction as a Candidate Quantum Algorithm for the Discrete Logarithm Problem in Finite Abelian Groups*, `arXiv:2605.03972` (2026).
