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
   Under the Hyperelliptic Curve Discrete Logarithm Assumption for logarithmic genus $h = \lfloor \frac{1}{150}\log_2 p \rfloor$ over prime fields $\mathbb{F}_p$ (where the best known classical algorithms—Pollard's $\rho$, Gaudry, Thériault, and Adleman–DeMarrais–Huang / Enge–Gaudry index calculus—require superpolynomial time $L_{p^h}[1/2] = p^{\Theta(\sqrt{\log\log p})} = n^{\omega(1)}$, and no $L[1/3]$ algorithm is known), there is an explicit, non-oracle ensemble of **scalar** OPI instances over $\mathbb{F}_{p^2}$ ($q = p^2 = \Theta(n^2)$) with:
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
   - **(3a) Black-Box Meta-Obstruction for Post-Quantum Assumptions:** Any black-box classical reduction from an assumption $A$ to an explicit ($p = \mathrm{poly}(n)$) quantumly-solvable OPI ensemble places $A \in \mathsf{FBQP}$ (ruling out black-box reductions from LWE, SIS, or NP-hardness unless $\mathsf{LWE} \in \mathsf{BQP}$ or $\mathsf{NP} \subseteq \mathsf{BQP}$).
   - **(3b) Constant-Degree & Riemann–Roch Scalar Collapse:** Any $k = O(1)$ scalar prime-field construction is trivially broken in $O(n p^k) = \mathrm{poly}(n)$ classical time; forcing $B(X) = \text{const}$ in our hyperelliptic construction gives random-divisor hit probability $p^{-(k-1)}$, whose product with brute-force cost $p^k$ is identically $p$.
   - **(3c) Genus-0 Cheng–Wan Exponent Mismatch ($\mathbb{F}_{p^h}^\times$ vs $\mathrm{Jac}(C)(\mathbb{F}_p)$):** In the scalar prime-field Cheng–Wan reduction ($\mathbb{F}_{p^h}^\times$, $n = p$), classical NFS/FFS takes $L_{p^h}[1/3] = \exp(O((h\log p)^{1/3}(\log(h\log p))^{2/3}))$ (requiring $h = \omega((\log p)^2)$ for superpolynomial hardness), whereas Shor + $K$-tree modular subset sum runs in $\mathrm{poly}(p)$ only for $h = O(\log p)$—an exact $\log p$ separation gap closed precisely by moving from $L[1/3]$ ($\mathbb{F}_{p^h}^\times$) to $L[1/2]$ ($\mathrm{Jac}(C)(\mathbb{F}_p)$).
   - **(3d) Planted-PRG Circularity & Balanced Prime-Field Weil Self-Encoding:** Planting a Shor-breakable PRG (e.g., Blum–Blum–Shub) into random OPI lists reduces only to *Uniform Planted OPI*, not to Factoring; on the positive algebraic side, we prove an exact balanced-list ($|S_a| = (p+1)/2$) quadratic self-encoding theorem over prime fields $\mathbb{F}_p$ via Weil's bound: $4 X^M Q(X) + 1 \in \mathrm{QR}_p \cup \{0\}$ forces $Q(X) = G(X) + X^M G(X)^2$ for every $Q$ beating $1/2 + \frac{k+M}{2\sqrt{p}}$.

All algebraic identities, Cantor Jacobian group arithmetic, Bombieri–Weil character-sum bounds, exact half-width $K$-tree uniformity, end-to-end Theorem 1 & Theorem 2 solvers, classical index-calculus DLP extraction over a prime-order Jacobian ($M = 10243$ over $\mathbb{F}_{101}$), and Theorem 3d/3c checks are verified computationally in `verify.py`.

---

## 2. Preliminaries and Cryptographic Assumption

### 2.1 Hyperelliptic Curves and Mumford Representation

Let $p > 2$ be a prime and let $h \ge 2$ be an integer (the genus). Let $F(X) \in \mathbb{F}_p[X]$ be a monic squarefree polynomial of odd degree $2h + 1$. The smooth projective hyperelliptic curve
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

**Lemma 2.1 (Density of Generic Divisors).** *For $p \ge 100 h^2$, a uniformly random element $D \in J$ is generic with probability $1 - O(h/p)$.*

*Proof.* Every non-generic divisor either has $\deg u \le h - 1$ (at most $2 \sum_{d=0}^{h-1} p^d \le 4 p^{h-1}$ classes, since each monic $u$ of degree $d$ admits at most $2^d$ square roots $v \bmod u$—more precisely, the number of reduced divisors of degree $\le h - 1$ is bounded by $|W_{h-1}(\mathbb{F}_p)| = O(p^{h-1})$ by Lang–Weil) or contains at least one of the $\le 2h + 1$ Weierstrass points $(\gamma, 0)$ with $F(\gamma) = 0$ (each Weierstrass point contributes at most $O(p^{h-1})$ reduced divisors of degree $h$). Dividing by $|J| = p^h(1 + O(h/\sqrt{p}))$ yields $O(h/p)$. $\square$

### 2.2 The Logarithmic-Genus Hyperelliptic Discrete Logarithm Assumption

**Assumption 2.2 (Logarithmic-Genus Hyperelliptic DLP over Prime Fields — `LogGenus-HECC-DLP`).**  
Let $c_h = \frac{1}{150}$, and for each prime $p$ let $h = \lfloor c_h \log_2 p \rfloor$. Let $\mathcal{F}_p$ be an explicit family of monic squarefree polynomials $F \in \mathbb{F}_p[X]$ of degree $2h + 1$ such that $J = \mathrm{Jac}(C_F)(\mathbb{F}_p)$ possesses a large prime-order cyclic subgroup $\langle G \rangle \subseteq J$ of order $\ell \ge |J|^{1/2}$ (or more generally, let $F$ be sampled uniformly among monic squarefree degree-$(2h+1)$ polynomials and let $\ell$ be the largest prime divisor of $|J|$). Then for every randomized polynomial-time (in $p$) classical algorithm $\mathcal{B}$, given $(p, F, G, T)$ with $T = x \cdot G$ for uniformly random $x \leftarrow \mathbb{Z}_\ell$,
$$\Pr\big[\mathcal{B}(p, F, G, T) = x\big] \;=\; \mathrm{negl}(p).$$

**Remark 2.3 (Status of Classical Attacks at $h = c_h \log_2 p$).**  
At $h = c_h \log_2 p$, the Jacobian size is $M = |J| = p^h(1 + o(1)) = 2^{c_h (\log_2 p)^2 + o(1)}$. Every known classical algorithm for DLP in $\mathrm{Jac}(C)(\mathbb{F}_p)$ over a **prime field $\mathbb{F}_p$** is superpolynomial in $p$:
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
2. Using Cantor's algorithm as the group oracle for $J = \mathrm{Jac}(C_F)(\mathbb{F}_p)$, run the Cheung–Mosca (2001) / Shor (1997) polynomial-time quantum algorithm for finite Abelian groups to compute:
   - the invariant-factor decomposition $J \cong \mathbb{Z}_{m_1} \times \cdots \times \mathbb{Z}_{m_s}$ ($s \le 2h$, $\prod_{j=1}^s m_j = |J| \le 2 p^h$) with explicit generators $G_1, \dots, G_s \in J$;
   - the exact coordinate vectors $\phi(D) \in \prod_{j=1}^s \mathbb{Z}_{m_j}$ and $\phi([P_\alpha^+ - \infty]) \in \prod_{j=1}^s \mathbb{Z}_{m_j}$ for every $\alpha \in E$ ($|E| \le p/2$).
   Total quantum time is $\mathrm{poly}(p, h) = \mathrm{poly}(n)$.

### 4.3 Step 2: Unconditional Equidistribution of Disjoint Interval Block Sums

Partition $\mathbb{F}_p$ into $K$ disjoint contiguous intervals $I_1, \dots, I_K$ of equal length $\lfloor p/K \rfloor \ge \frac{1}{2}p^{9/10}$, and set $U_i := I_i \cap E$ (where $E = E_D$ for Theorem 1, or $E = E_D^{(2)}$ for Theorem 2). Let $\mu_i$ be the uniform probability distribution on the symmetric multiset
$$\{\sigma [P_\alpha^+ - \infty] : \alpha \in U_i,\; \sigma \in \{+1, -1\}\} \;\subset\; J.$$

**Lemma 4.1 (Bombieri–Weil + Pólya–Vinogradov Interval Equidistribution).**  
*For every interval $I \subseteq \mathbb{F}_p$ and every nontrivial character $\chi \in \widehat{J} \setminus \{1\}$:*
$$\left| \sum_{\alpha \in I \cap X_{\mathrm{QR}}} \Big(\chi([P_\alpha^+ - \infty]) + \chi([P_\alpha^- - \infty])\Big) \right| \;\le\; (2h + 2)\sqrt{p}(1 + \ln p) + (2h + 1),$$
*and for the quadratic-residue subset $X_{\mathrm{QR}}^{(2)} = X_{\mathrm{QR}} \cap (\mathbb{F}_p^\times)^2$:*
$$\left| \sum_{\alpha \in I \cap X_{\mathrm{QR}}^{(2)}} \Big(\chi([P_\alpha^+ - \infty]) + \chi([P_\alpha^- - \infty])\Big) \right| \;\le\; (2h + 4)\sqrt{p}(1 + \ln p) + (2h + 2).$$

*Proof.* Expand the interval indicator $\mathbf{1}_I(\alpha) = \sum_{t \in \mathbb{F}_p} \widehat{\mathbf{1}_I}(t) \psi_t(\alpha)$ in additive characters $\psi_t(\alpha) = e^{2\pi i t \alpha / p}$. Since $P_\alpha^+, P_\alpha^-$ cover $C(\mathbb{F}_p) \setminus (\{\infty\} \cup \text{Weierstrass})$ (at most $2h + 1$ affine Weierstrass points and $\infty$),
$$\sum_{\alpha \in I \cap X_{\mathrm{QR}}} \big(\chi([P_\alpha^+ - \infty]) + \chi([P_\alpha^- - \infty])\big) = \sum_{t \in \mathbb{F}_p} \widehat{\mathbf{1}_I}(t) \sum_{P \in C(\mathbb{F}_p) \setminus \{\infty\}} \psi_t(x(P))\,\chi([P - \infty]) + E_W,$$
with $|E_W| \le 2h + 1$. For $t = 0$, the Weil bound for unramified characters on the genus-$h$ curve $C$ gives $\left|\sum_{P \in C(\mathbb{F}_p)} \chi([P - \infty])\right| \le (2h - 2)\sqrt{p}$ (hence at most $(2h-2)\sqrt{p} + 1$ without $\infty$). For $t \neq 0$, $\psi_t(x(P))$ is an Artin–Schreier character of Swan conductor $2$ at $\infty$ (since $v_\infty(x) = -2$) and unramified elsewhere; by Bombieri's theorem (1966, Thm. 6) / Perel'muter (1969), its $L$-function is a polynomial of degree $\le 2h + 2$ whose reciprocal roots have absolute value $\sqrt{p}$, giving $\left|\sum_{P \in C(\mathbb{F}_p)\setminus\{\infty\}} \psi_t(x(P))\chi([P-\infty])\right| \le (2h + 2)\sqrt{p}$. Applying the Pólya–Vinogradov $L^1$ bound $\sum_{t \in \mathbb{F}_p} |\widehat{\mathbf{1}_I}(t)| \le 1 + \ln p$ yields the first inequality. For $X_{\mathrm{QR}}^{(2)}$, insert $\frac{1 + \chi_2(\alpha)}{2}$ where $\chi_2(\alpha) = (\alpha/p)$ is the quadratic character of $\mathbb{F}_p^\times$ (tame Kummer ramification at $0$ and $\infty$, increasing the conductor by at most $2$), yielding the second inequality. $\square$

**Corollary 4.2 (Uniformity and Distinctness of Leaf Block Sums).**  
*For each $i \in [K]$, $|U_i| \ge \frac{1}{5}p^{9/10}$ for all sufficiently large $p$, and $|\hat{\mu}_i(\chi)| \le p^{-1/3}$ for all $\chi \in \widehat{J} \setminus \{1\}$. Consequently, sampling $K L_0$ independent random leaf tuples $((\alpha_{i,j,1}, \sigma_{i,j,1}), \dots, (\alpha_{i,j,r_i}, \sigma_{i,j,r_i}))$ from $(U_i \times \{+1, -1\})^{r_i}$ produces leaf sums $Z_{i,j} = \sum_{m=1}^{r_i} \sigma_{i,j,m}[P_{\alpha_{i,j,m}}^+ - \infty] \in J$ such that:*
1. *(Statistical uniformity)* $\mathrm{TV}\big(\{Z_{i,j}\}_{i,j},\; U_J^{\otimes K L_0}\big) \le K L_0 \cdot p^{-5h/6} = p^{-\Omega(\log p)} = \mathrm{negl}(p)$.
2. *(All-distinct points)* With probability $1 - O(h^2 p^{-2/5})$, every single leaf $(i, j)$ consists of $r_i$ pairwise distinct points of $U_i$; because $U_1, \dots, U_K$ are pairwise disjoint, **any** selection of one leaf per list $i \in [K]$ yields $g_{\max}$ pairwise distinct evaluation points in $E$.

*Proof.* By Lemma 4.1 (and subtracting at most $h$ roots of $u$), $|\hat{\mu}_i(\chi)| \le \frac{(2h+4)\sqrt{p}(1+\ln p) + 3h + 2}{2|U_i|} = O(h p^{-2/5}\ln p) \le p^{-1/3}$ for large $p$. By Parseval's identity on $J$,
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
*On input $K = 2^t$ lists of $L_0 = 8^t\lceil p^{1/10}\rceil$ exact i.i.d. uniform elements of $\mathcal{B}_0 = \prod_{j=1}^s [0, m_j)$ with $\prod_{j=1}^s m_j \le 2 p^h$ ($h = \lfloor \frac{1}{150}\log_2 p\rfloor$, $t = \lfloor \frac{1}{10}\log_2 p\rfloor$), the disjoint-matching bucket-filtered $K$-tree outputs a tuple of $K$ leaves satisfying $\sum_{i=1}^K \epsilon_i Z_{i, j_i} + \phi(D) = 0$ in $J$ (with $\epsilon_1 = +1$, $\epsilon_i \in \{+1, -1\}$) in $O(K L_0 \log p) = \tilde{O}(p^{1/2})$ time with probability $1 - O(p^{-9})$.*

*Proof.* We maintain by induction on level $\ell \in \{0, \dots, t - 1\}$ that each of the $2^{t-\ell}$ lists consists of $L_\ell = 8^{t-\ell}\lceil p^{1/10}\rceil$ mutually independent elements, each exactly uniform on a box $\mathcal{B}_\ell = \prod_{j=1}^s [0, R_{\ell, j})$ with $|\mathcal{B}_\ell| = \prod_{j=1}^s R_{\ell, j}$.

At level $\ell \le t - 2$, set bucket budget $B_\ell := \lfloor L_\ell / (100 \ln p) \rfloor \ge p^{1/11}$ (for large $p$). Greedily assign bucket counts $b_j$ across coordinates $j = 1, \dots, s$ while tracking remaining budget $B'$ (initially $B_\ell$):
- If $R_{\ell, j} \le B'$: set $b_j = R_{\ell, j}$ (exact match $v_j = u_j \implies v_j - u_j = 0$, setting $R_{\ell+1, j} = 1$) and update $B' \leftarrow \lfloor B' / R_{\ell, j}\rfloor$.
- Else if $B' \ge 16$: set $b_j = \lfloor B'/16 \rfloor$ (the unique boundary coordinate $j^*$), set even width $W := 2\lfloor R_{\ell, j^*}/(2 b_{j^*})\rfloor$, set $R_{\ell+1, j^*} = W/2$, and stop assigning further coordinates.
- Else ($B' < 16$): stop assigning coordinates (so $\prod b_j \ge B_\ell / 16$ already).

In every case:
1. **Box volume contraction:** Either $|\mathcal{B}_{\ell+1}| = 1$ (already exact $0$ in $J$), or $|\mathcal{B}_{\ell+1}| \le |\mathcal{B}_\ell| / (B_\ell / 16) \le |\mathcal{B}_\ell| \cdot p^{-1/12}$ for large $p$.
2. **Exact independence and uniformity:** Discard elements with $x_{j^*} \ge b_{j^*} W$ (tail fraction $\le 2 b_{j^*} / R_{\ell, j^*} \le 1/8$). Filter the right list to $u_{j^*} \bmod W \in [0, W/2)$ (exact probability $1/2$). In each of the $N_B = \prod b_j \le B_\ell$ buckets, pair elements from the left list and filtered right list **disjointly one-to-one** (each element used at most once), and keep a pair $(x, y)$ iff $x_{j^*} - y_{j^*} \in [0, W/2)$ (or unconditionally if there is no boundary coordinate $j^*$). Because the paired elements are disjoint and mutually independent, Lemma 4.3 guarantees that all surviving differences $x - y$ are **mutually independent and exact uniform on $\mathcal{B}_{\ell+1}$**.
3. **List-size survival:** In each bucket, the number of left elements is $\mathrm{Bin}(L_\ell, \ge \frac{7}{8 N_B})$ and filtered right elements is $\mathrm{Bin}(L_\ell, \ge \frac{7}{16 N_B})$, both with mean $\ge 43 \ln p$. By a multiplicative Chernoff bound, with probability $1 - p^{-12}$ every bucket produces at least $\frac{L_\ell}{3 N_B}$ disjoint pairs, hence at least $\frac{L_\ell}{3}$ pairs across all buckets; after the independent $\mathrm{Ber}(1/2)$ acceptance of Lemma 4.3, a second Chernoff bound yields at least $\frac{L_\ell}{8} = L_{\ell+1}$ surviving elements with probability $1 - p^{-11}$. Truncate to the first $L_{\ell+1}$ elements.

Across levels $\ell = 0, \dots, t - 2$, the total volume contraction factor is at least $(p^{1/12})^{t - 1} = p^{\frac{1}{120}\log_2 p - O(1)} \gg 2 p^{\frac{1}{150}\log_2 p} \ge |J|$. Hence by level $t - 1$, $|\mathcal{B}_{t-1}| = 1$, meaning every element in the top two lists is already $0 \in J$; subtracting any element of the right top list from any element of the left top list gives $0 \in J$. A union bound over fewer than $K \le p^{1/10}$ merges bounds total failure probability by $O(p^{-9})$. $\square$

### 4.5 Step 4: Riemann–Roch Extraction and Success Amplification

Combining Corollary 4.2 and Proposition 4.4 gives, with probability $1 - O(h^2 p^{-2/5})$, $g_{\max}$ pairwise distinct points $\alpha_1, \dots, \alpha_{g_{\max}} \in E$ and signs $\sigma_1, \dots, \sigma_{g_{\max}} \in \{+1, -1\}$ such that $D + \sum_{i=1}^{g_{\max}} \sigma_i [P_{\alpha_i}^+ - \infty] = 0$ in $J$. By Proposition 3.1(3), Gaussian elimination on the $g_{\max} \times 2k$ linear system over $\mathbb{F}_p$ (cost $O(k^3) = \tilde{O}(p^{3/10})$) deterministically outputs the unique (up to scaling) $(\tilde{A}, B)$, forming $Q = \tilde{A} + \theta B \in \mathbb{F}_{p^2}[X]$ (or $R = \tilde{A}(X^2) + X B(X^2) \in \mathbb{F}_p[X]$) with exact satisfaction ratio $g_{\max}/|E|$. Repeating Step 2–3 independently $O(n)$ times amplifies the success probability to $1 - 2^{-\Omega(n)}$. $\square$

---

## 5. Classical Hardness Reduction to Logarithmic-Genus Hyperelliptic DLP

We now prove part **(ii)** of Theorems 1 and 2 under Assumption 2.2 (`LogGenus-HECC-DLP`).

**Theorem 5.1 (Classical Index-Calculus Reduction).**  
*Let $(p, F, G)$ be an instance of `LogGenus-HECC-DLP` where $G \in J = \mathrm{Jac}(C_F)(\mathbb{F}_p)$ generates a subgroup $\langle G \rangle$ of prime order $\ell$ (with $\ell \ge |J|^{1/2}$, or full cyclic prime order $\ell = |J|$). Suppose a randomized polynomial-time classical algorithm $\mathcal{A}$ satisfies*
$$\Pr_{D \leftarrow \langle G \rangle,\; \mathcal{A}}\Big[\, D \text{ is generic and } s\big(\mathcal{A}(\mathcal{I}(p, F, D, k))\big) \ge \frac{g_{\max} - 1/2}{|E_D|} \,\Big] \;\ge\; \varepsilon(p)$$
*for some non-negligible $\varepsilon(p) \ge p^{-c_1}$ (for either $\mathcal{I} = \mathcal{I}_1$ over $\mathbb{F}_{p^2}$ or $\mathcal{I} = \mathcal{I}_2$ over 2-folded $\mathbb{F}_p$). Then there exists a randomized polynomial-time classical algorithm $\mathcal{B}^{\mathcal{A}}$ that solves DLP in $\langle G \rangle$ with probability $\ge 1 - \mathrm{negl}(p)$.*

*Proof.* Because $s(Q) \cdot |E|$ is an integer, $s(Q) \ge (g_{\max} - 1/2)/|E|$ forces $s(Q) = g_{\max}/|E|$. By Proposition 3.1(2), whenever $\mathcal{A}$ succeeds on a generic $D \in \langle G \rangle$, we extract in deterministic $O(n k)$ classical time a vector $v(D) \in \mathbb{Z}^N$ supported on the factor base $\mathcal{FB} = \{[P_\alpha^+ - \infty] : \alpha \in X_{\mathrm{QR}}\}$ (size $N = |X_{\mathrm{QR}}| \le p$, with $v(D)_\alpha = -\sigma_\alpha$ on the $g_{\max}$ hit coordinates and $0$ elsewhere) satisfying
$$D \;=\; \sum_{\alpha \in X_{\mathrm{QR}}} v(D)_\alpha [P_\alpha^+ - \infty] \quad \text{in } J.$$
*(If $\langle G \rangle$ is a proper subgroup of $J$ of prime order $\ell$ with cofactor $f = |J|/\ell$ coprime to $\ell$, multiply the relation by $f \cdot (f^{-1} \bmod \ell)$ so every factor-base element projects into $\langle G \rangle$: $f D = \sum_\alpha v(D)_\alpha (f [P_\alpha^+ - \infty])$ in $\langle G \rangle \cong \mathbb{F}_\ell$, while $f D$ has discrete log $f \cdot \log_G(D) \bmod \ell$!)*

We reduce a challenge $T = x^* G$ ($x^* \in \mathbb{Z}_\ell$) as follows without assuming that $\mathcal{A}$'s relations span all of $\mathbb{F}_\ell^N$:
1. **Relation collection:** Set $M_{\text{rel}} := \lceil 10 N / \varepsilon(p) \rceil = \mathrm{poly}(p)$. Draw a random stopping index $t^* \leftarrow \{1, \dots, 10 N\}$. Repeatedly sample $a_j \leftarrow \mathbb{Z}_\ell$, compute $D_j = a_j G$ via Cantor's algorithm, and (if $D_j$ is generic) invoke $\mathcal{A}$ on $\mathcal{I}(p, F, D_j, k)$. Record each successful relation $(v_m, a_m) \in \mathbb{F}_\ell^N \times \mathbb{F}_\ell$ until $t^*$ successful relations have been collected (aborting if $M_{\text{rel}}$ calls fail to produce $t^*$ successes; by Chernoff, this aborts with probability $e^{-\Omega(N)}$).
2. **Rank-growth bound (adversary-agnostic):** Let $W_m := \mathrm{span}_{\mathbb{F}_\ell}(v_1, \dots, v_m) \subseteq \mathbb{F}_\ell^N$, and let $q_m := \Pr_{D \leftarrow \langle G \rangle, \mathcal{A}}[v(D) \notin W_m \mid \text{success}]$. Since each event $v_{m+1} \notin W_m$ strictly increases $\dim_{\mathbb{F}_\ell}(W_m) \le N$, we have
   $$\sum_{m=0}^{10 N - 1} \mathbb{E}[q_m] \;=\; \mathbb{E}\big[\dim_{\mathbb{F}_\ell}(W_{10 N})\big] \;\le\; N \implies \mathbb{E}[q_{t^*}] \;\le\; \frac{N}{10 N} \;=\; \frac{1}{10}.$$
3. **Target randomization and extraction:** Sample $r \leftarrow \mathbb{Z}_\ell$ and set $D_T := T + r G = (x^* + r) G$. Because $D_T$ is **identically distributed** to a fresh uniform element of $\langle G \rangle$, calling $\mathcal{A}$ on $\mathcal{I}(p, F, D_T, k)$ succeeds and outputs a vector $v_T \in W_{t^*}$ with probability at least $\varepsilon(p) \cdot (1 - \mathbb{E}[q_{t^*}]) \ge \frac{9}{10}\varepsilon(p)$. Gaussian elimination over $\mathbb{F}_\ell$ (cost $O(N^3 \log^2 \ell) = \mathrm{poly}(p)$) finds $c_1, \dots, c_{t^*} \in \mathbb{F}_\ell$ such that $v_T = \sum_{m=1}^{t^*} c_m v_m \pmod \ell$. Then
   $$f (x^* + r) \equiv \sum_{m=1}^{t^*} c_m f a_m \pmod \ell \implies x^* \equiv \left(\sum_{m=1}^{t^*} c_m a_m - r\right) \bmod \ell.$$
   Verify $x^* G = T$ deterministically via Cantor's algorithm, and repeat step 3 independently $O(p / \varepsilon(p))$ times to amplify success probability to $1 - \mathrm{negl}(p)$. $\square$

**Remark 5.2 (Comparison with Classical Baselines).**  
Notice why standard classical attacks fail against $\mathcal{I}_1$ and $\mathcal{I}_2$:
- **Guruswami–Sudan list recovery:** requires agreement $> \sqrt{|S_\alpha| \cdot k \cdot n} = \sqrt{2(p-1) \cdot k \cdot n} = \Omega(n^{21/20} \sqrt{\log n}) \gg n$, failing completely.
- **Prange / linear-algebra interpolation:** choosing $2k - 1$ arbitrary points $\alpha_i \in E$ and signs $\sigma_i$ yields a $2k \times (2k-1)$ homogeneous linear system with a nonzero solution $(\tilde{A}, B)$ attaining $2k - 1$ hits. The remaining degree-$h$ factor $R_Q(X) / \prod_{i=1}^{2k-1}(X - \alpha_i)$ must split completely into $h$ distinct linear factors over $\mathbb{F}_p$ (every $\mathbb{F}_p$-root $r$ of $R_Q$ automatically satisfies $F(r) = (A(r)/B(r))^2 \in \mathrm{QR}_p$, hence lies in $X_{\mathrm{QR}}$ for $\mathcal{I}_1$, and independently lies in $(\mathbb{F}_p^\times)^2$ with probability $1/2$ for $\mathcal{I}_2$). Thus random linear-algebra trials hit $g_{\max} = 2k + h - 1$ with probability $\approx \frac{1}{h!} = p^{-\Theta(\log\log p)}$ for $\mathcal{I}_1$ and $\approx \frac{1}{h! 2^h}$ for $\mathcal{I}_2$—both negligible in $p = \Theta(n)$.

---

## 6. Theorem 3: Four Structural Barriers for Scalar ($m=1$) Prime-Field OPI

Theorems 1 and 2 eliminate both the membership oracle and the superpolynomial field size of Sun–Wootters (`arXiv:2610.12357`, Thm. 1.14/7.7) for **scalar OPI over $\mathbb{F}_{p^2}$** ($q = p^2 = \Theta(n^2)$) and **2-folded OPI over $\mathbb{F}_p$** ($p = \Theta(n)$). We now prove four rigorous structural theorems characterizing the remaining obstruction to **scalar ($m=1$) OPI over prime fields $\mathbb{F}_p$** with $p = \mathrm{poly}(n)$.

### 6.1 Barrier 3a: Black-Box Meta-Obstruction for Post-Quantum Assumptions

**Theorem 3a (Black-Box Meta-Obstruction).**  
*Let $\mathcal{E} = \{\mathcal{E}_n\}$ be any explicit ensemble of OPI instances over prime fields $\mathbb{F}_p$ with $p = \mathrm{poly}(n)$ satisfying (i) of PC-7723 via a uniform polynomial-time quantum algorithm $\mathcal{Q}$. Suppose there is a black-box classical polynomial-time reduction $\mathcal{R}$ proving that any classical PPT solver $\mathcal{A}$ achieving $s(\mathcal{A}(I)) \ge s_C$ with non-negligible probability yields a PPT algorithm $\mathcal{R}^{\mathcal{A}}$ breaking a computational (search or decisional) assumption $\mathsf{A}$. Then $\mathsf{A}$ is broken in quantum polynomial time ($\mathsf{A} \in \mathsf{FBQP}$ / $\mathsf{BQP}$).*

*Proof.* Because $p = \mathrm{poly}(n)$, every instance $I$ queried by $\mathcal{R}$ is a classical bitstring of length $\mathrm{poly}(n)$, and every answer $Q = \mathcal{A}(I)$ is a classical polynomial of degree $< k$ (at most $k \lceil\log_2 p\rceil = \mathrm{poly}(n)$ bits). Since $\mathcal{R}$ treats $\mathcal{A}$ strictly as a classical input-output oracle (even with adaptive queries or rewinding—each call to a 1-round search solver on input $I$ simply runs it freshly), replacing the oracle $\mathcal{A}$ by the quantum polynomial-time algorithm $\mathcal{Q}$ produces a uniform polynomial-time quantum algorithm $\mathcal{R}^{\mathcal{Q}}$ whose oracle responses satisfy $s(\mathcal{Q}(I)) \ge s_Q > s_C$ with high probability, thereby breaking $\mathsf{A}$ in $\mathsf{FBQP}$ (or $\mathsf{BQP}$). $\square$

**Consequence.** No black-box classical reduction can prove (ii) of PC-7723 from **LWE**, **Ring-LWE**, **SIS**, or **NP-hardness** unless $\mathsf{LWE} \in \mathsf{BQP}$ or $\mathsf{NP} \subseteq \mathsf{BQP}$. Any non-black-box proof of PC-7723 from LWE would resolve the major open problem of non-interactive classical-verification proofs of quantumness from LWE without random oracles. Consequently, **Shor-breakable (Abelian HSP)** assumptions are the natural and essentially necessary class for black-box cryptographic resolutions of PC-7723.

### 6.2 Barrier 3b: Constant-Degree & Riemann–Roch Scalar Collapse

**Theorem 3b (Low-Degree and Constant-$B$ Collapse).**  
1. *(Constant-degree collapse)* If an explicit $p = \mathrm{poly}(n)$ scalar OPI ensemble admits solutions of degree $k = O(1)$ (such as the $k = 1$ constant-polynomial embedding of Sun–Wootters Section 7), exhaustive search over all $p^k = \mathrm{poly}(n)$ polynomials solves the ensemble deterministically in $O(n p^k) = \mathrm{poly}(n)$ classical time.
2. *(Riemann–Roch constant-$B$ barrier)* In our hyperelliptic construction on $C: Y^2 = F(X)$ of genus $h$, attempting to collapse $(\tilde{A}, B) \in \mathbb{F}_p[X]^2$ to a **single** prime-field polynomial $Q \in \mathbb{F}_p[X]$ ($\deg Q < k$) by restricting to monic functions $\phi(X, Y) = (v(X) + u(X)(X^k + Q(X))) - Y$ (i.e., $B \equiv 1$, yielding singleton/size-2 lists $S_\alpha \subset \mathbb{F}_p$) forces $g = 2k + h$ and pole order $2(k+h)$. By Riemann–Roch, $\mathcal{L}(2(k+h)\infty) / \langle D \rangle$ has dimension $2k + 1$, of which the subspace with $B = \text{const}$ has codimension $k - 1$. Thus a uniformly random principal divisor of degree $2k + 2h$ satisfies $B = \text{const}$ with probability at most $p^{-(k-1)}$. The product of this rejection-sampling cost $p^{k-1}$ and the classical brute-force cost $p^k$ is identically $p$: there is no choice of $k$ for which $p^{k-1} = \mathrm{poly}(p)$ while $p^k = p^{\omega(1)}$.

### 6.3 Barrier 3c: Genus-0 Cheng–Wan Exponent Mismatch ($\mathbb{F}_{p^h}^\times$ vs $\mathrm{Jac}(C)(\mathbb{F}_p)$)

The Cheng–Wan reduction (`SIAM J. Comput. 2007`, `arXiv:0802.1220`, Thm. 2.1–2.2) **does** reduce Discrete Logarithm in $\mathbb{F}_{p^h}^\times$ to **scalar ($m = 1$) OPI over prime fields $\mathbb{F}_p$** ($n = p$, singleton lists $S_\alpha = \{f(\alpha)/h(\alpha) + \alpha^k\}$, degree bound $k = g - h$). Why does Shor + $K$-tree **fail** to give a separation for Cheng–Wan over $\mathbb{F}_{p^h}^\times$, whereas it **succeeds** for Theorems 1–2 over $\mathrm{Jac}(C)(\mathbb{F}_p)$?

**Theorem 3c (Exact Asymptotic Exponent Gap).**  
*Consider solving factor-base relations $\sum_{i=1}^g L_{a_i} \equiv L_0 \pmod M$ over a group of order $M = \Theta(p^h)$ with $n = \Theta(p)$ items via a $K$-tree algorithm ($K \le n$):*
1. *A $K$-tree algorithm of depth $t \le \log_2 n$ runs in $\mathrm{poly}(n)$ time only when $\log_2 M = O((\log n)^2)$, i.e., $h = O(\log p)$.*
2. *In $\mathbb{F}_{p^h}^\times$ (genus $0$), classical Number/Function Field Sieve algorithms run in $L_{p^h}[1/3, c] = \exp\!\left(O((h \ln p)^{1/3}(\ln(h\ln p))^{2/3})\right)$. At $h = O(\log p)$,*
   $$\frac{\ln L_{p^h}[1/3]}{\ln p} \;=\; O\!\left(\frac{(\ln p)^{2/3}(\ln\ln p)^{2/3}}{\ln p}\right) \;=\; O\!\left(\frac{(\ln\ln p)^{2/3}}{(\ln p)^{1/3}}\right) \;\longrightarrow\; 0,$$
   *so classical NFS solves $\mathbb{F}_{p^h}^\times$-DLP in sublinear time $p^{o(1)}$! Conversely, making $L_{p^h}[1/3] = p^{\omega(1)}$ requires $h = \omega((\log p)^2)$, where $K$-tree takes $\exp(\Omega(h / \log p)) = p^{\omega(1)}$ time (and for every $h = (\log p)^\gamma$ with $\gamma > 1/2$, $K$-tree's exponent $\gamma$ strictly exceeds NFS's exponent $(\gamma+1)/3$).*
3. *In $\mathrm{Jac}(C)(\mathbb{F}_p)$ (hyperelliptic genus $h$), classical index calculus runs in $L_{p^h}[1/2, c] = \exp\!\left(\Theta(\sqrt{h \ln p \cdot \ln(h \ln p)})\right)$. At $h = c_h \log_2 p$,*
   $$\frac{\ln L_{p^h}[1/2]}{\ln p} \;=\; \Theta\!\left(\sqrt{c_h \ln\ln p}\right) \;\longrightarrow\; \infty,$$
   *giving superpolynomial classical hardness $p^{\Theta(\sqrt{\log\log p})}$ inside the exact $h = \Theta(\log p)$ polynomial-time window of our $K$-tree algorithm!*

### 6.4 Barrier 3d: Planted-PRG Circularity & Balanced Prime-Field Weil Self-Encoding

1. **Planted-PRG Circularity:** Sampling a planted polynomial $Q^* \in \mathbb{F}_p[X]$ ($\deg Q^* < k$) from a Shor-breakable PRG such as Blum–Blum–Shub $(N, x_L)$ (embedding $(N, x_L)$ in $o(n)$ coordinates and choosing $S_i \ni Q^*(\alpha_i)$ randomly on the remaining coordinates) allows Shor's algorithm to recover $Q^*$. However, replacing the BBS bitstream by uniform randomness via the Factoring assumption transitions only from *BBS-Planted OPI* to *Uniform-Planted OPI*—it does **not** eliminate the planted codeword $Q^*$. Thus any security proof requires additionally assuming that Uniform-Planted OPI itself is classically hard, violating the non-circularity requirement of PC-7723.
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

The standalone verification script `verify.py` (pure Python standard library, zero external dependencies, deterministic seeds, runs in $< 1\text{ s}$ under `python3 -B -I -W error verify.py`) executes 6 end-to-end checks:
1. **Jacobian Arithmetic & Bombieri–Weil Bounds (`C : Y^2 = X^5 + X + 19` over $\mathbb{F}_{101}$, $h = 2$):** Verifies prime Jacobian order $M = 10243$, Cantor associativity, exact Weil full-curve character-sum bound ($19.9188 \le 20.0998$), and Bombieri–Weil + Pólya–Vinogradov interval bound ($16.4133 \le 343.5876$).
2. **Exact Half-Width Uniformity & Non-Cyclic Abelian $K$-Tree:** Exhaustively verifies Lemma 4.3 over all pairs $(u, v)$ for $W \in \{4, 10, 24, 60\}$ (exact survival $1/2$, exact uniform counts) and executes the 2-level bucket-filtered $K$-tree on the non-cyclic group $\mathbb{Z}_{97} \times \mathbb{Z}_{101}$, finding $164$ exact zero solutions.
3. **Theorem 1 (Scalar OPI over $\mathbb{F}_{101^2}$, $q = 10201$, $n = 50$, $k = 6$, $g_{\max} = 13$):** Recovers $(F, u, v)$ purely from $\{S_\alpha\}$ via rational reconstruction, solves the relation via the 2-level $K$-tree, verifies Riemann–Roch uniqueness ($\dim(\text{nullspace}) = 1$, $\deg B = 5$, $B(\alpha_i) \neq 0$), achieves exact maximum score $13/50 = 0.26$, and verifies exact relation extraction back into $J$.
4. **Theorem 2 (2-Folded OPI over $\mathbb{F}_{101}$, $p = 101$, $n^{(2)} = 27$, $\deg R < 10$, $g_{\max} = 11$):** Solves directly over $E_D^{(2)}$, builds $R(X) = \tilde{A}(X^2) + X B(X^2) \in \mathbb{F}_{101}[X]$, achieves exact maximum score $11/27 = 0.4074$, verifies relation extraction, and compares genus-$3$ linear-algebra baseline rates ($0.125$ vs $0.0$, matching $\sim 1/h!$ vs $\sim 1/(h! 2^h)$).
5. **Classical Index-Calculus DLP Reduction (Theorem 5.1):** Collects $62$ OPI relations on random $D_j = a_j G$ in $\mathrm{Jac}(C)(\mathbb{F}_{101})$ ($M = 10243$), randomizes an unknown target $T = 7319 \cdot G$, solves the linear span over $\mathbb{F}_{10243}$, and recovers the exact secret discrete logarithm `7319`.
6. **Theorem 3d & 3c Verification:** Verifies balanced prime-field Weil self-encoding over $\mathbb{F}_{1009}$ ($|S_a| = 505$, valid $Q$ achieves $s = 1.0$, max random $Q$ achieves $0.5391 \le 0.6683$) and confirms numerically that $\ln L_M[1/3]/\ln p \to 0$ while $\ln L_M[1/2]/\ln p \to \infty$ along $h = \frac{1}{150}\log_2 p$.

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
