# Uniform Self-Similar Tribonacci Synthesis and Structural Optimality Barriers for Worst-Case Single-Qubit Solovay–Kitaev Compilation (PC-5149)

## 1. Executive Summary and Exact Scope

Let $A = A^{-1} \subset \mathrm{SU}(2)$ be a fixed finite inverse-closed set of single-qubit gates whose generated subgroup $\langle A \rangle$ is dense in $\mathrm{SU}(2)$. For $\varepsilon \in (0, 1/2)$, let $L_A(\varepsilon)$ denote the minimum word length such that every target $U \in \mathrm{SU}(2)$ admits an $A$-word $W$ of length $|W| \le L_A(\varepsilon)$ with operator-norm error $\|U - W\|_{\mathrm{op}} \le \varepsilon$. Setting $t := \log_2(1/\varepsilon)$, let $x_0 \approx 1.8392867552141611\dots$ be the unique real root of the Tribonacci polynomial
$$x^3 - x^2 - x - 1 = 0,$$
and define the Tribonacci exponent
$$\delta := \log_2(x_0) = 0.87914642160663817\dots, \qquad \kappa_0 := \frac{1}{\delta} = \log_{x_0}(2) = 1.13746695137824957\dots.$$

Prior to this work, Kuperberg (`arXiv:2306.13158`) established constructive compilation for any inverse-closed dense set in any connected semisimple Lie group with every exponent $\kappa > \log_\varphi(2) \approx 1.440420$, and Yehuda (`arXiv:2607.15811`, Corollary 7.1) lowered the single-qubit $\mathrm{SU}(2)$ threshold to every strict exponent $\kappa > \kappa_0 = \log_{x_0}(2) \approx 1.137467$ via a $\kappa$-dependent family of fixed conjugate-cancellation words $w_n(a,b) = u_n(a,bab^{-1})$ inside Kuperberg's Algorithms SB and ZB. Independently, Bouland, Shyaka, and Zhang (`arXiv:2610.03655`) derived the same Tribonacci exponent for Pauli-assisted self-correction in the inverse-free setting.

In this manuscript we establish three self-contained, rigorously certified results:

1. **Theorem 1 (Uniform Self-Similar Tribonacci Synthesis — Strictly Strengthening Yehuda 2026 Corollary 7.1):**
   We eliminate both the $+\eta$ exponent slack and the $\kappa$-dependence of the algorithm in Yehuda's single-qubit compilation bound. Using the direct conjugate-pair Tribonacci family $u_n(p, q)$ (without the $q = bab^{-1}$ substitution, saving a factor of $3$ in word length), exact boundary-cancellation lengths $|u_{4k}| = \frac{58}{15} 2^{4k} + \frac{2}{15}$, and a single **$K$-independent** self-similar multiscale step-building recursion (`SB*`) coupled by mutual induction with integer-rounded Kuperberg Zigzag Golf (`ZB`), we prove that there is a **single, uniform** classical polynomial-time algorithm (with fixed $K$-independent base threshold $t_{\mathrm{alg}} = 2^{24}$) which, for every inverse-closed dense $A \subset \mathrm{SU}(2)$ (algebraic or transcendental/non-Diophantine), every constant
   $$K > C_{\mathrm{Trib}} := \frac{58/15}{c_d^{\kappa_0}} = 2.48761848923865175\dots \qquad \left(c_d := \frac{x_0(x_0+1)^2}{x_0^2 + 2x_0 + 3} = 1.47367968927757020\dots\right)$$
   (e.g., $K = 2.5$ or $K = 3$), and every $U \in \mathrm{SU}(2)$, outputs an $A$-word $W$ satisfying
   $$\|U - W\|_{\mathrm{op}} \le \varepsilon, \qquad |W| \le C_{A, K} \cdot \big(\log_2(1/\varepsilon)\big)^{\kappa_0} \cdot K^{\log^*(\log_2(1/\varepsilon))},$$
   where $\log^*$ is the iterated base-$2$ logarithm ($\log^*(x) = 0$ for $x \le 1$, $\log^*(x) = 1 + \log^*(\log_2 x)$ for $x > 1$). Since $K^{\log^* t} = o(t^\eta)$ for every $\eta > 0$ — and indeed $K^{\log^* t} = o(\log^{(m)} t)$ for every fixed $m$-fold iterated logarithm — this strictly improves the worst-case asymptotic gate count of Yehuda (2026, Corollary 7.1) uniformly across all precisions with a single $(\varepsilon, K)$-independent algorithm. Executing all recursive calls at integer precisions and fixed working precision $P = O(t)$ bits yields a compressed straight-line program of size $O(t^{\gamma_{\mathrm{SLP}}})$ ($\gamma_{\mathrm{SLP}} = 1.063 > \alpha_{\mathrm{SLP}} \approx 1.062703$) in classical bit-operation time $\widetilde{O}(t^{1 + \gamma_{\mathrm{SLP}}}) \subset O(t^{2.064}) \subset \mathrm{poly}(\log(1/\varepsilon))$, and an explicit uncompressed gate sequence in additional time $O(|W|)$.

2. **Theorem 2 (Structural Optimality Barriers for Fixed-Frame Involutive and Short $\mathrm{SO}(3)$ Word Recursions):**
   We prove algebraically and corroborate computationally specific structural barriers explaining why lowering $c_{\mathrm{poly}}$ below $\kappa_0$ requires going beyond fixed-frame $V_4$ involutive self-products and length-$3$ conjugation cancellation:
   - *(Fixed-frame $V_4$ involutive self-product barrier, Proposition 4.1)* Every nontrivial involution $\phi \in \mathrm{Aut}(\mathfrak{su}(2)) \cong \mathrm{SO}(3)$ has spectrum $(+1, -1, -1)$ on $\mathbb{R}^3$. For any sequence of length-doubling self-products $u_{k+1} = u_k \phi_k(u_k)$ using half-turns $\phi_k \in \{R_x, R_y, R_z\}$ in a **fixed** orthonormal frame (so no inter-axis cancellation occurs), the sorted valuation triple $(s_1 \le s_2 \le s_3)$ is dominated by $(s_1, s_2, s_3) \mapsto (s_3, s_3 + s_1, s_3 + s_2)$ with Perron eigenvalue $x_0$. (We explicitly note a rotated-axis counterexample showing that the fixed-frame hypothesis is necessary.)
   - *(Length-$3$ $\mathrm{SO}(3)$ linear non-cancellation, Proposition 4.2)* No nontrivial length-$3$ conjugation word $\prod_{j=1}^3 V^{\epsilon_j R_j}$ with arbitrary continuous $R_1, R_2, R_3 \in \mathrm{SO}(3)$ can achieve cancellation order $\ge 2$, because $\epsilon_1 R_1 + \epsilon_2 R_2 + \epsilon_3 R_3 = 0$ has no solution in $\mathrm{SO}(3)$.
   - *($\tau$-conjugation invariance & finite computational checks, Proposition 4.3 and Section 4)* Any $\tau$-palindromic conjugator $u = P M \tau(P)^{-1}$ satisfies $u\tau(u) = P(M\tau(M))P^{-1}$ (preserving geodesic distance with no gain over $M$ alone). Exhaustive exact finite-series search in `verify.py` over all reduced words of length $L \le 5$ in $S(u) = V_4 \times \{\pm 1\}$ on the generic triple $(18, 15, 10)$ confirms single-step local optima $(18, 10, 33, 10)$ at $L = 2, 3, 4, 5$, and the $\iota_p$-twisted $6$-state tropical Elkasapy commutator recurrence collapses to Fibonacci ($\varphi \approx 1.618034$). (We explicitly note that single-step $L \le 5$ local optima do not by themselves imply lower bounds on arbitrary multi-step recursive schedules.)

3. **Certified End-to-End Non-Algebraic Benchmark:**
   We implement the constructive synthesis algorithm (`SB*` + `ZB`) directly in arbitrary-precision arithmetic on the transcendental universal gate set
   $$A_{\mathrm{trans}} = \Big\{ \exp\!\big(i\sqrt{2}\,Z\big),\; \exp\!\big(i\tfrac{\pi}{e}\,X\big) \Big\}^{\pm 1},$$
   to which Bourgain–Gamburd's algebraic spectral-gap theorem does not apply, synthesizing the verified target unitary $U_{\mathrm{target}} = \exp(-i(0.7 X + 0.5 Y + 0.3 Z))$ down to $t = 220$ bits ($\varepsilon = 2^{-220} \approx 5.93 \times 10^{-67}$, certified operator-norm error $8.595 \times 10^{-68}$ with $637{,}196$ uncompressed gates and $8{,}295$ straight-line-program operations) and certifying the step-builder `SB*` up to $t = 1000$ bits ($\varepsilon = 2^{-1000} \approx 9.33 \times 10^{-302}$, $986{,}048$ uncompressed gates and $385$ straight-line-program operations).

**Honest Statement of What Remains Open:**
This result is an **asymptotic refinement at the critical exponent $\kappa_0 = \log_{x_0}(2)$** together with structural barrier theorems and an end-to-end non-algebraic constructive benchmark. It does **not** lower the infimal exponents $c_{\mathrm{exist}}$ or $c_{\mathrm{poly}}$ strictly below $\log_{x_0}(2) \approx 1.13746695\dots$, nor does it resolve whether $c_{\mathrm{exist}} = 1$, $c_{\mathrm{poly}} = 1$, or whether linear length $O(\log(1/\varepsilon))$ holds for every non-algebraic (possibly Liouville / non-Diophantine) dense gate set in $\mathrm{SU}(2)$.

---

## 2. Quaternionic Geometry and Exact Analysis of Direct Conjugate-Pair Tribonacci Words

Identify $\mathrm{SU}(2) \cong \mathrm{Sp}(1) = \{q = r + x\mathbf{i} + y\mathbf{j} + z\mathbf{k} \in \mathbb{H} : r^2 + x^2 + y^2 + z^2 = 1\}$ via
$$U(r + x\mathbf{i} + y\mathbf{j} + z\mathbf{k}) = r I - i(x X + y Y + z Z),$$
where $X, Y, Z$ are the Pauli matrices. This is an isometric group isomorphism:
- For every $q_1, q_2 \in \mathrm{Sp}(1)$, the operator norm satisfies
  $$\|U(q_1) - U(q_2)\|_{\mathrm{op}} = |q_1 - q_2|_2 = 2\sin\!\left(\frac{d(q_1, q_2)}{2}\right),$$
  where $d(q_1, q_2) := \arccos(\langle q_1, q_2 \rangle_{\mathbb{R}^4}) \in [0, \pi]$ is the bi-invariant geodesic distance on $\mathrm{SU}(2)$ (equal to half the $\mathrm{SO}(3)$ rotation angle).
- Note that for all $q_1, q_2 \in \mathrm{Sp}(1)$, $\|U(q_1) - U(q_2)\|_{\mathrm{op}} \le d(q_1, q_2)$, so any word achieving $d(W, U) < 2^{-t}$ automatically achieves $\|U - W\|_{\mathrm{op}} < 2^{-t} = \varepsilon$.

### 2.1 Conjugate-Pair Normal Form and Direct Word Family

Let $p, q \in \mathrm{Sp}(1)$ be conjugate elements near $1$ with geodesic distance $\psi := d(p, 1) = d(q, 1) \in (0, \pi/2)$ and axis angle $\phi := \angle(p, q) \in (0, \pi)$. As in Yehuda (`arXiv:2607.15811`, Section 2), since $p$ and $q$ share the same real part $c = \cos\psi$ and equal imaginary norms $|\operatorname{Im} p| = |\operatorname{Im} q| = \sin\psi$, the vectors $S = (\operatorname{Im} p + \operatorname{Im} q)/2$ and $T = (\operatorname{Im} p - \operatorname{Im} q)/2$ are orthogonal. Choosing an orthonormal frame $(\mathbf{i}, \mathbf{j}, \mathbf{k})$ of $\operatorname{Im}\mathbb{H}$ with $\mathbf{i} \parallel S$, $\mathbf{j} \parallel T$, and $\mathbf{k} = \mathbf{i}\mathbf{j}$, we obtain the exact normal form
$$p = c + s\mathbf{i} + t\mathbf{j}, \qquad q = c + s\mathbf{i} - t\mathbf{j},$$
where
$$c = \cos\psi, \qquad s = \sin\psi \cos(\phi/2), \qquad t = \sin\psi \sin(\phi/2), \qquad s^2 + t^2 = \sin^2\psi.$$

Define the free-group involutions $\tau(p, q) = (q, p)$ and $\rho(p, q) = (q^{-1}, p^{-1})$ on $F_2 = \langle p, q \rangle$. In the normal-form frame, $\tau$ is realized identically by conjugation by $\mathbf{i}$ and $\rho$ by conjugation by $\mathbf{j}$: for any $u = r + X\mathbf{i} + Y\mathbf{j} + Z\mathbf{k}$,
$$\tau(u) = r + X\mathbf{i} - Y\mathbf{j} - Z\mathbf{k}, \qquad \rho(u) = r - X\mathbf{i} + Y\mathbf{j} - Z\mathbf{k}.$$
Hence
$$u\tau(u) = (r^2 - X^2 + Y^2 + Z^2) + (2rX)\mathbf{i} + (2XZ)\mathbf{j} - (2XY)\mathbf{k}, \tag{2.1}$$
$$u\rho(u) = (r^2 + X^2 - Y^2 + Z^2) - (2YZ)\mathbf{i} + (2rY)\mathbf{j} + (2XY)\mathbf{k}. \tag{2.2}$$

Set $u_0(p, q) := p^2 q^{-1} p^{-1}$ and define recursively
$$u_{n+1} := \begin{cases} u_n \tau(u_n), & n \text{ even}, \\ u_n \rho(u_n), & n \text{ odd}. \end{cases} \tag{2.3}$$
Direct quaternion expansion yields the exact seed components:
$$r_0 = 1 - 2t^2, \qquad X_0 = 8cst^2, \qquad Y_0 = 2ct(1 - 4s^2), \qquad Z_0 = 2st(3 - 4s^2 - 4t^2). \tag{2.4}$$

Unlike Yehuda's almost-law substitution $w_n(a, b) = u_n(a, bab^{-1})$ (which triples the word length to $\le 12 \cdot 2^n$), Kuperberg's conjugate-cancellation framework evaluates a word directly on a conjugate pair $(p, q) = (s_{t_1}, s_{t_1}^u)$, so we use $u_n(p, q)$ directly.

### 2.2 Exact Reduced Word Length of $u_n(p, q)$

**Lemma 2.1 (Exact Reduced Length with Periodic Boundary Cancellation).**
*Let $L_n := |u_n|_{p,q}$ denote the freely reduced word length of $u_n(p, q)$ in $F_2 = \langle p, q \rangle$. Then $L_0 = 4, L_1 = 8, L_2 = 16, L_3 = 32$, and for all $k \ge 1$ and $r \in \{0, 1, 2, 3\}$,*
$$L_{4k} = \frac{58}{15}\, 2^{4k} + \frac{2}{15}, \qquad L_{4k+r} = 2^r L_{4k}. \tag{2.5}$$
*In particular, $L_n = \frac{58}{15} 2^n + O(1)$ with exact asymptotic prefactor $c_L = \frac{58}{15} = 3.866666\dots < 4$.*

**Proof.** We track the first two and last two letters of the reduced word $u_n$ by induction on $n \ge 0$. Write $P = p^{-1}$, $Q = q^{-1}$. Note that $\tau$ swaps $p \leftrightarrow q, P \leftrightarrow Q$, while $\rho$ swaps $p \leftrightarrow Q, q \leftrightarrow P$.
- $n = 0$: $u_0 = ppQP$ (starts `pp`, ends `QP`, length $4$).
- $n \equiv 0 \pmod 4 \to n+1$: $u_n = pp\cdots QP$, $\tau(u_n) = qq\cdots PQ$. At the join `P|q` there is no cancellation, so $L_{n+1} = 2 L_n$, and $u_{n+1}$ starts `pp` and ends `PQ`.
- $n \equiv 1 \pmod 4 \to n+1$: $u_n = pp\cdots PQ$, $\rho(u_n) = QQ\cdots qp$. At the join `Q|Q` there is no cancellation, so $L_{n+1} = 2 L_n$, and $u_{n+1}$ starts `pp` and ends `qp`.
- $n \equiv 2 \pmod 4 \to n+1$: $u_n = pp\cdots qp$, $\tau(u_n) = qq\cdots pq$. At the join `p|q` there is no cancellation, so $L_{n+1} = 2 L_n$, and $u_{n+1}$ starts `pp` and ends `pq`.
- $n \equiv 3 \pmod 4 \to n+1$: $u_n = pp\cdots pq$, $\rho(u_n) = QQ\cdots QP$. At the join `pq|QQ`, **exactly one pair** `qQ` cancels (leaving `pQ`, which does not cancel further because the letter before `q` is `p` and the second letter of $\rho(u_n)$ is `Q`). Thus $L_{n+1} = 2 L_n - 2$, and $u_{n+1}$ starts `pp` and ends `QP`, closing the period-$4$ cycle!

Hence $L_{4k} = 16 L_{4k-4} - 2$ for all $k \ge 1$ with $L_0 = 4$. Solving the linear recurrence gives $L_{4k} - \frac{2}{15} = 16^k \left(4 - \frac{2}{15}\right) = \frac{58}{15} 2^{4k}$, proving (2.5). $\square$

### 2.3 Exact Leading Monomials, Binet Asymptotics, and Uniform Relative-Error Theorem

Write $u_n(p, q) = r_n + X_n\mathbf{i} + Y_n\mathbf{j} + Z_n\mathbf{k}$. Define the **idealized leading-monomial sequence** $(X_n^{(0)}, Y_n^{(0)}, Z_n^{(0)})$ by
$$X_0^{(0)} = 8st^2, \qquad Y_0^{(0)} = 2t, \qquad Z_0^{(0)} = 6st,$$
and for $n \ge 0$,
$$(X_{n+1}^{(0)}, Y_{n+1}^{(0)}, Z_{n+1}^{(0)}) = \begin{cases} (2 X_n^{(0)},\; 2 X_n^{(0)} Z_n^{(0)},\; -2 X_n^{(0)} Y_n^{(0)}), & n \text{ even}, \\ (-2 Y_n^{(0)} Z_n^{(0)},\; 2 Y_n^{(0)},\; 2 X_n^{(0)} Y_n^{(0)}), & n \text{ odd}. \end{cases} \tag{2.6}$$
Each idealized component is a single nonzero monomial $\pm 2^{\alpha} 3^{\beta} s^a t^b$. Let $(A_n, B_n, C_n)$ be the total degrees $a + b$ in $(s, t)$ of $(X_n^{(0)}, Y_n^{(0)}, Z_n^{(0)})$.

**Lemma 2.2 (Exact Degree & Exponent Recurrences and Binet Constant).**
*Define the Tribonacci sequence $d_{-1} = 1, d_0 = 1, d_1 = 3$ with $d_{m+3} = d_{m+2} + d_{m+1} + d_m$ for $m \ge -1$ (giving $d_0=1, d_1=3, d_2=5, d_3=9, d_4=17, d_5=31, \dots$). Then for all $k \ge 0$:*
$$(A_{2k}, B_{2k}, C_{2k}) = (d_{2k+1},\; d_{2k},\; d_{2k} + d_{2k-1}), \qquad (A_{2k+1}, B_{2k+1}, C_{2k+1}) = (d_{2k+1},\; d_{2k+2},\; d_{2k+1} + d_{2k}). \tag{2.7}$$
*Consequently:*
1. *For every $n \ge 0$, the minimum total degree is $d_n = \min(A_n, B_n, C_n)$, attained uniquely by $Y_n^{(0)}$ for even $n$ and $X_n^{(0)}$ for odd $n$, and the gap to the next-smallest component is exactly $d_{n-1}$.*
2. *The dominant monomial is $\pm 2^{\alpha_n} 3^{\beta_n} s^{a_n} t^{b_n}$ with $a_n + b_n = d_n$, where both $a_n$ and $b_n$ satisfy the Tribonacci recurrence with $a_0=0, a_1=1, a_2=2$ and $b_0=1, b_1=2, b_2=3$; hence*
   $$\lim_{n\to\infty} \frac{a_n}{d_n} = \frac{1}{1 + x_0} = 0.352201129\dots, \qquad \lim_{n\to\infty} \frac{b_n}{d_n} = \frac{x_0}{1 + x_0} = 0.647798871\dots.$$
3. *The exact generating function of $d_n$ is $\sum_{n=0}^\infty d_n z^n = \frac{(1+z)^2}{1 - z - z^2 - z^3}$, so*
   $$d_n = c_d x_0^n + O(|z_1|^{-n}), \qquad c_d = \frac{x_0(x_0+1)^2}{x_0^2 + 2x_0 + 3} = 1.47367968927757020\dots,$$
   *where $|z_1|^{-1} = x_0^{-1/2} \approx 0.73735 < 1$.*
4. *For every $n \ge 1$, the consecutive ratio satisfies $1 < \frac{d_{n+1}}{d_n} \le \frac{17}{9} < 2$.*
5. *The asymptotic Tribonacci length-to-degree constant is*
   $$C_{\mathrm{Trib}} := \lim_{n\to\infty} \frac{L_n}{d_n^{\kappa_0}} = \frac{58/15}{c_d^{\kappa_0}} = 2.48761848923865175\dots < 2.5,$$
   *and $\frac{L_n}{d_n^{\kappa_0}} < 2.50$ for all $n \ge 4$.*

**Proof.** At $k = 0$, $(A_0, B_0, C_0) = (3, 1, 2) = (d_1, d_0, d_0 + d_{-1})$. By (2.6), passing from $2k$ to $2k+1$ sends $(d_{2k+1}, d_{2k}, d_{2k}+d_{2k-1})$ to $(d_{2k+1}, d_{2k+1}+d_{2k}+d_{2k-1}, d_{2k+1}+d_{2k}) = (d_{2k+1}, d_{2k+2}, d_{2k+1}+d_{2k})$; passing from $2k+1$ to $2k+2$ sends it to $(d_{2k+2}+d_{2k+1}+d_{2k}, d_{2k+2}, d_{2k+2}+d_{2k+1}) = (d_{2k+3}, d_{2k+2}, d_{2k+2}+d_{2k+1})$. The same recurrence holds linearly for $(a_n, b_n)$, with generating functions $A(z) = \frac{z(1+z)}{1-z-z^2-z^3}$ and $B(z) = \frac{1+z}{1-z-z^2-z^3}$, yielding $\lim a_n/d_n = z_0 / (1+z_0) = 1/(1+x_0)$. Expanding $(1-z-z^2-z^3)(1 + 3z + 5z^2 + \dots) = 1 + 2z + z^2 = (1+z)^2$ gives $D(z)$ and the residue at $z_0 = 1/x_0$ gives $c_d$. The ratio bound $d_{n+1}/d_n \le 17/9$ holds directly for $1 \le n \le 6$ and by induction for $n \ge 7$ since $d_{n+1}/d_n = 1 + d_{n-1}/d_n + d_{n-2}/d_n \in [1.80, 1.88]$ once $d_{m+1}/d_m \in [1.80, 1.89]$ for the preceding two indices. Finally, Lemma 2.1 yields $L_n / d_n^{\kappa_0} = (58/15 + o(1)) 2^n / (c_d x_0^n)^{\kappa_0} \to (58/15)/c_d^{\kappa_0}$ since $x_0^{\kappa_0} = 2$. $\square$

Next we establish an explicit, uniform **relative-error theorem** showing that whenever $\psi$ is small enough that $10 d_{n+2} \psi^2 \le 1/4$, the dominant monomial gives the exact geodesic distance $d(u_n(p, q), 1)$ to within a tight multiplicative factor.

**Lemma 2.3 (Uniform Relative-Error Bound for $u_n(p, q)$).**
*Let $n \ge 1$, $\psi \in (0, 1/16)$, and $\phi \in (0, \pi)$. Suppose*
$$10\, d_{n+2}\, \psi^2 \le \frac{1}{4}. \tag{2.8}$$
*Write $X_m = X_m^{(0)}(1 + \epsilon_{X,m})$, $Y_m = Y_m^{(0)}(1 + \epsilon_{Y,m})$, $Z_m = Z_m^{(0)}(1 + \epsilon_{Z,m})$ for $0 \le m \le n$. Then for every $0 \le m \le n$:*
$$|\epsilon_{X,m}| \le 8 A_m \psi^2, \qquad |\epsilon_{Y,m}| \le 8 B_m \psi^2, \qquad |\epsilon_{Z,m}| \le 8 C_m \psi^2. \tag{2.9}$$
*Moreover, letting $M_n(\psi, \phi) := 2^{\alpha_n} 3^{\beta_n} (\sin\psi)^{d_n} (\cos(\phi/2))^{a_n} (\sin(\phi/2))^{b_n}$ denote the magnitude of the dominant monomial of $u_n(p, q)$, we have uniformly for all $\phi \in (0, \pi)$:*
$$\big|\, d(u_n(p, q), 1) - M_n(\psi, \phi)\, \big| \le \Big(10\, d_n\, \psi^2 + 2\,(4\psi)^{2 d_{n-1}}\Big)\, M_n(\psi, \phi). \tag{2.10}$$

**Proof.**
**Step 1 (Exact componentwise coefficient bound).** For any idealized monomial $W = \pm 2^{\alpha_W} 3^{\beta_W} s^{a_W} t^{b_W}$ of degree $D(W) = a_W + b_W$, write $\sigma(W) := \alpha_W + \beta_W \log_2 3$. At step $m \ge 0$, let $K_m$ be the component kept at step $m$ ($X_m^{(0)}$ for $m$ even, $Y_m^{(0)}$ for $m$ odd), $O_m$ the other axis ($Y_m^{(0)}$ for $m$ even, $X_m^{(0)}$ for $m$ odd), and $Z_m = Z_m^{(0)}$. We prove by induction on $m \ge 0$ that
$$\sigma(K_m) \le 2 D(K_m) - 2, \qquad \sigma(O_m) \le 2 D(O_m) - 1, \qquad \sigma(Z_m) \le 2 D(Z_m) - 1. \tag{2.11}$$
At $m = 0$: $\sigma(X_0^{(0)}) = 3 \le 2(3)-2 = 4$, $\sigma(Y_0^{(0)}) = 1 \le 2(1)-1 = 1$, and $\sigma(Z_0^{(0)}) = 1 + \log_2 3 < 2.59 \le 2(2)-1 = 3$. In step $m \to m+1$ via (2.6): $O_{m+1} = 2 K_m$ gives $\sigma(O_{m+1}) = \sigma(K_m) + 1 \le 2 D(O_{m+1}) - 1$; $K_{m+1} = 2 K_m Z_m$ gives $\sigma(K_{m+1}) = \sigma(K_m) + \sigma(Z_m) + 1 \le 2 D(K_{m+1}) - 2$; and $Z_{m+1} = 2 K_m O_m$ gives $\sigma(Z_{m+1}) = \sigma(K_m) + \sigma(O_m) + 1 \le 2 D(Z_{m+1}) - 2 < 2 D(Z_{m+1}) - 1$. Thus **every** component $W \in \{X_m^{(0)}, Y_m^{(0)}, Z_m^{(0)}\}$ satisfies $2^{\alpha_W} 3^{\beta_W} \le \frac{1}{2} \cdot 4^{D(W)}$ (in its **own** degree $D(W)$, e.g. at $m=1$, $Y_1^{(0)}$ has coeff $96 \le \frac{1}{2} 4^5 = 512$), and since $|s|, |t| \le \psi < 1/16$, $|W| \le \frac{1}{2}(4\psi)^{D(W)} \le \frac{1}{2}(4\psi)^{d_m}$.

**Step 2 (Closed logarithmic-error induction).** Check $m = 0$ from (2.4) using $s^2 + t^2 = \sin^2\psi \le \psi^2$ and $1 - \psi^2/2 \le c = \cos\psi \le 1$: $|\epsilon_{X,0}| = 1 - c \le \frac{1}{2}\psi^2$, $|\epsilon_{Y,0}| = |1 - c(1-4s^2)| \le 4.5\psi^2$, and $|\epsilon_{Z,0}| = \frac{4}{3}(s^2+t^2) \le \frac{4}{3}\psi^2$. Since $\psi < 1/16$, $|\epsilon_{W,0}| < 0.02$, so $E_{W,m} := |\ln(1+\epsilon_{W,m})|$ satisfies $E_{X,0} \le 0.6\psi^2$, $E_{Y,0} \le 5\psi^2$, $E_{Z,0} \le 1.5\psi^2$. At $m = 0$, $r_0 = 1 - 2t^2 \ge 1 - 2\psi^2$, so $|\ln r_0| \le 2.1\psi^2$.

For $m \to m+1$ (from (2.1)–(2.2) and (2.6)),
$$1 + \epsilon(O_{m+1}) = r_m (1 + \epsilon(K_m)), \qquad 1 + \epsilon(K_{m+1}) = (1 + \epsilon(K_m))(1 + \epsilon(Z_m)), \qquad 1 + \epsilon(Z_{m+1}) = (1 + \epsilon(K_m))(1 + \epsilon(O_m)).$$
At $m = 1$ ($K_1 = Y_1, O_1 = X_1, Z_1 = Z_1$ with degrees $5, 3, 4$): $E(O_1) \le (0.6 + 2.1)\psi^2 = 2.7\psi^2 \le 6(3)\psi^2$, $E(K_1) \le (0.6 + 1.5)\psi^2 = 2.1\psi^2 \le (6(5) - 1)\psi^2$, and $E(Z_1) \le (0.6 + 5.0)\psi^2 = 5.6\psi^2 \le (6(4) - 1)\psi^2$.

We now prove by induction on $1 \le m \le n$ that
$$E(O_m) \le 6 D(O_m)\psi^2, \qquad E(K_m) \le (6 D(K_m) - 1)\psi^2, \qquad E(Z_m) \le (6 D(Z_m) - 1)\psi^2.$$
Assuming this holds at $m \ge 1$: under (2.8), $6 \max(A_m, B_m, C_m)\psi^2 \le 6 d_{n+2}\psi^2 \le 0.15$, so $|1 + \epsilon_{W, m}| \le e^{0.15} < 1.17$. Using Step 1 and $d_m \ge 3$,
$$X_m^2 + Y_m^2 + Z_m^2 \le 3 \cdot (1.17)^2 \cdot \frac{1}{4}(4\psi)^{2 d_m} < 1.03 (4\psi)^6 < 0.065\,\psi^2,$$
so $r_m = \sqrt{1 - (X_m^2+Y_m^2+Z_m^2)} \ge 1 - 0.065\psi^2$ and $|\ln r_m| \le 0.07\psi^2 < \psi^2$. Therefore at $m + 1$:
- $E(O_{m+1}) \le E(K_m) + |\ln r_m| \le (6 D(K_m) - 1 + 1)\psi^2 = 6 D(O_{m+1})\psi^2$;
- $E(K_{m+1}) \le E(K_m) + E(Z_m) \le (6 D(K_{m+1}) - 2)\psi^2 < (6 D(K_{m+1}) - 1)\psi^2$;
- $E(Z_{m+1}) \le E(K_m) + E(O_m) \le (6 D(Z_{m+1}) - 1)\psi^2$,
closing the induction! Since $|e^u - 1| \le 1.1|u|$ for $|u| \le 0.15$, we obtain $|\epsilon_{W,m}| \le 6.6 D(W)\psi^2 \le 8 D(W)\psi^2$ for all $0 \le m \le n$, proving (2.9).

**Step 3 (Exact secondary-component ratio — independent of $\phi$).** By (2.6), at every step $n \ge 1$ the dominant component is $O_n = 2 K_{n-1}$, while the two secondary components are $K_n = 2 K_{n-1} Z_{n-1}$ and $Z_n = 2 K_{n-1} O_{n-1}$! Hence the exact idealized ratios cancel $2 K_{n-1}$ identically:
$$\left|\frac{K_n^{(0)}}{O_n^{(0)}}\right| = \big|Z_{n-1}^{(0)}\big| \le \frac{1}{2}(4\psi)^{d_{n-1}+d_{n-2}} < \frac{1}{2}(4\psi)^{d_{n-1}}, \qquad \left|\frac{Z_n^{(0)}}{O_n^{(0)}}\right| = \big|O_{n-1}^{(0)}\big| \le \frac{1}{2}(4\psi)^{d_{n-1}},$$
uniformly for **all** $\phi \in (0, \pi)$! Multiplying by $\frac{1 + |\epsilon_{\mathrm{sec}}|}{1 - |\epsilon_{\mathrm{dom}}|} \le \frac{1.17}{0.83} < 1.5$, each secondary component has magnitude at most $\frac{3}{4}(4\psi)^{d_{n-1}} M_n(\psi, \phi)$. Hence
$$\sqrt{X_n^2 + Y_n^2 + Z_n^2} = M_n (1 + \epsilon_{\mathrm{dom}})\sqrt{1 + \rho_{\mathrm{sec}}^2}, \qquad \rho_{\mathrm{sec}}^2 \le \frac{9}{8}(4\psi)^{2 d_{n-1}},$$
so $0 \le \sqrt{1 + \rho_{\mathrm{sec}}^2} - 1 \le (4\psi)^{2 d_{n-1}}$. Finally, for $x = \sqrt{X_n^2+Y_n^2+Z_n^2} \le 1.5 M_n \le (4\psi)^3 < 1/4$, $|\arcsin(x) - x| \le x^3 \le x \cdot (4\psi)^6 < x \cdot \psi^2$, and combining $(1 + 6.6 d_n \psi^2)(1 + (4\psi)^{2 d_{n-1}})(1 + \psi^2) - 1 \le 10 d_n \psi^2 + 2(4\psi)^{2 d_{n-1}}$ proves (2.10). $\square$

---

## 3. Uniform Self-Similar Algorithm (`SB*` + `ZB`) and Proof of Theorem 1

All recursive precision parameters in our algorithm are **positive integers** $t \in \mathbb{Z}_{\ge 1}$, and the algorithm uses a single fixed **$K$-independent** cutoff $t_{\mathrm{alg}} := 2^{24}$.

### 3.1 Terminating $K$-Independent Base Procedures (`SB_base` and `ZB_base` for $1 \le t \le t_{\mathrm{alg}}$)

Before specifying the asymptotic recursion for $t > t_{\mathrm{alg}} := 2^{24}$, we specify complete, terminating, **$K$-independent** base procedures `SB_base`$(t)$ and `ZB_base`$(U, t)$ valid for **every** fixed finite inverse-closed dense gate set $A = A^{-1} \subset \mathrm{SU}(2)$ and **every** integer precision $1 \le t \le t_{\mathrm{alg}}$.

**Precomputed finite $A$-data and numerical precision for annular seeds and covering words:**
Because $\langle A \rangle$ is dense in the compact group $\mathrm{SU}(2)$:
1. *(Covering net $\mathcal{N}_A$)* There exists a finite word length $R_0 = R_0(A)$ such that the finite set $\mathcal{N}_A \subseteq B_{R_0}(A)$ of $A$-words of length $\le R_0$ is a $2^{-11}$-net of $\mathrm{SU}(2)$ (for every $U \in \mathrm{SU}(2)$, there exists $w \in \mathcal{N}_A$ with $d(w, U) < 2^{-11}$). To select a covering word with exact error $< 2^{-10}$ during lookup, it suffices to store floating-point approximations of the words in $\mathcal{N}_A$ to $P_{\mathrm{net}}(A) := 32 + \lceil\log_2(16 R_0(A))\rceil$ bits (quaternion error $< 2^{-28}$): any $w \in \mathcal{N}_A$ minimizing computed distance satisfies $\tilde{d}(w, U) < 2^{-11} + 2^{-27}$, hence exact $d(w, U) < 2^{-10}$. Once a word $w \in \mathcal{N}_A$ is selected, its short $A$-word of length $\le R_0(A)$ is re-evaluated at the active top-level working precision $P(t)$.
2. *(Annular seed table $\mathcal{S}_A$)* For each integer $t \in \{1, 2, \dots, 10\}$, the open annulus $\{q \in \mathrm{SU}(2) : 2^{-t} + 2^{-t-4} < d(q, 1) < 2^{1-t} - 2^{-t-4}\}$ is nonempty, so there exists a fixed $A$-word $s_t \in \langle A \rangle$ of length $\le R_1(A)$ inside it. Certifying strict membership requires absolute quaternion error $< 2^{-16}$, so evaluating candidate words at $P_{\mathrm{seed}}(A) := 32 + \lceil\log_2(16 R_1(A))\rceil$ bits suffices. Each seed $s_t$ ($1 \le t \le 10$) is stored as its explicit $A$-word and re-evaluated at working precision $P(t)$ when invoked.

**Base step-builder `SB_base`$(t)$ for integer $1 \le t \le t_{\mathrm{alg}} = 2^{24}$:**
- If $1 \le t \le 10$: return the precomputed annular seed $s_t \in \mathcal{S}_A$ (satisfying $2^{-t} < d(s_t, 1) < 2^{1-t}$).
- If $11 \le t \le t_{\mathrm{alg}}$: set the strictly smaller integer $t_1 := \lfloor t/2 \rfloor \in [5, t - 6]$ and recursively compute $p := \mathrm{SB}_{\mathrm{base}}(t_1)$, so $2^{-t_1} < \psi := d(p, 1) < 2^{1-t_1} \le 2^{-4}$. Recall the **exact** $\mathrm{SU}(2)$ commutator distance identity for conjugate elements $p, q = p^u$ with axis angle $\phi = \angle(p, q)$ (verified symbolically in `verify.py`):
  $$1 - \operatorname{Re}([p, q]) = 2\sin^2\phi \sin^4\psi \iff d([p, q], 1) = 2\arcsin\!\bigl(\sin\phi \cdot \sin^2\psi\bigr). \tag{3.0}$$
  Targeting the midpoint $d_{\mathrm{target}} := \sqrt{2}\cdot 2^{-t}$, solve directly for $\sin\phi_{\mathrm{target}} := \sin(2^{-t-1/2}) / \sin^2\psi$ using the cancellation-free imaginary norm $\sin\psi = \|\operatorname{Im} p\|_2$. Because $2^{-t} \le 2^{-2t_1} \le 2^{1-t}$ and $\psi \le 2^{-4}$ implies $0.998\psi^2 < \sin^2\psi < \psi^2$, we have $\sin\phi_{\mathrm{target}} \in (0.088, 0.709)$, hence $\phi_{\mathrm{target}} = \arcsin(\sin\phi_{\mathrm{target}}) \in (0.088, 0.788)$ is strictly bounded away from $0$ and $\pi/2$. Let $g_{\phi_{\mathrm{target}}} \in \mathrm{SU}(2)$ rotate $\operatorname{Im} p$ by angle $\phi_{\mathrm{target}}$, and look up the nearest word $u \in \mathcal{N}_A$ (no recursive `ZB_base` call needed!), so $d(u, g_{\phi_{\mathrm{target}}}) < 2^{-10}$ and $|\phi_{\mathrm{act}} - \phi_{\mathrm{target}}| < 2^{-9}$. Thus $\sin\phi_{\mathrm{act}} / \sin\phi_{\mathrm{target}} \in [0.977, 1.023]$, and exact $s_t := [p, p^u] = p u p u^{-1} p^{-1} u p^{-1} u^{-1}$ satisfies $d(s_t, 1) \in [1.38\cdot 2^{-t}, 1.45\cdot 2^{-t}] \subset (2^{-t}, 2^{1-t})$. Since $t_1 = \lfloor t/2 \rfloor < t$, `SB_base` terminates in $\le \lceil \log_2 t \rceil \le 24$ steps for all $t \le t_{\mathrm{alg}}$.

**Base zigzag solver `ZB_base`$(U, t)$ for integer $1 \le t \le t_{\mathrm{alg}} = 2^{24}$:**
- If $1 \le t \le 10$: look up and return the nearest word $w \in \mathcal{N}_A$ (exact $d(w, U) < 2^{-10} \le 2^{-t}$).
- If $11 \le t \le t_{\mathrm{alg}}$: set exact integers $t' := \lfloor 2t/3 \rfloor$ and $t'' := \lceil t/3 \rceil + 4$. For every $t \ge 11$, both $t' < t$ and $t'' < t$ strictly decrease (at $t=11$: $t'=7, t''=8$), and $t' + t'' \ge t + 4$. Compute $w_{t'} = \mathrm{ZB}_{\mathrm{base}}(U, t')$ and $\tilde{e}_q = \tilde{w}_{t'}^{-1} \tilde{U}$. If $\tilde{d}(\tilde{e}_q, 1) < \frac{3}{4}\cdot 2^{-t}$, return $w_{t'}$; otherwise compute $s_{t'} = \mathrm{SB}_{\mathrm{base}}(t')$, solve $s_{t'}^{g_u} s_{t'}^{g_v} = e_q$ via the stable half-angle solver of Section 3.4, compute $u = \mathrm{ZB}_{\mathrm{base}}(\tilde{g}_u, t'')$ and $v = \mathrm{ZB}_{\mathrm{base}}(\tilde{g}_v, t'')$, and return $w_t = w_{t'} s_{t'}^u s_{t'}^v$. By the same error bound as below, $d(w_t, U) < 3\cdot 2^{2 - t' - t''} \le \frac{3}{4}\cdot 2^{-t} < 2^{-t}$, and strict decrease of $t', t''$ guarantees termination for all $t \le t_{\mathrm{alg}}$ with bounded word length and $O_A(1)$ SLP size.

We define `SB*`$(t) := \mathrm{SB}_{\mathrm{base}}(t)$ and `ZB`$(U, t) := \mathrm{ZB}_{\mathrm{base}}(U, t)$ for all $1 \le t \le t_{\mathrm{alg}}$. In particular, when the first recursive `ZB` call at $t = t_{\mathrm{alg}} + 1 = 2^{24} + 1$ requests `SB*`$(t')$ with $t' = 16{,}776{,}517 \le t_{\mathrm{alg}}$, it cleanly invokes `SB_base`$(16{,}776{,}517)$.

### 3.2 Integer-Rounded Kuperberg Zigzag Golf (`ZB`) with Slow-Growing Modulating Factors

Let $g : [1, \infty) \to [1, \infty)$ be any **non-decreasing** function. Fix $\alpha := \kappa_0 = \log_{x_0}(2)$, $\beta := 4^{1/(1-\kappa_0)} \approx 4.171855 \times 10^{-5}$, and $D := \frac{3}{(1-\beta)^{1-\kappa_0} - 1} \approx 523098.45$. Given target $U \in \mathrm{SU}(2)$ and integer precision $t \ge 1$:
- If $t \le t_{\mathrm{alg}} = 2^{24}$, return `ZB_base`$(U, t)$ from Section 3.1.
- If $t > t_{\mathrm{alg}}$, set the exact integer sub-precisions
  $$t' := \lfloor (1 - \beta) t \rfloor, \qquad t'' := \lceil \beta t + 4 \rceil.$$
  Note $t' \le (1-\beta)t < t - 700$, $t'' \le \beta t + 5 < t$, and $t' + t'' > ((1-\beta)t - 1) + (\beta t + 4) = t + 3$, so $t' + t'' \ge t + 4$. Compute $w_{t'} = \mathrm{ZB}(U, t')$ and $\tilde{e}_q = \tilde{w}_{t'}^{-1}\tilde{U}$. If the cancellation-free distance $\tilde{d}(\tilde{e}_q, 1) < \frac{3}{4} \cdot 2^{-t}$, return $w_{t'}$ immediately (early return). Otherwise compute $s = s_{t'} = \mathrm{SB}^*(t')$ (with $2^{-t'} < d(s, 1) < 2^{1-t'}$), solve $s^{g_u} s^{g_v} = e_q$ via the stable half-angle solver of Section 3.4 to obtain $\tilde{g}_u, \tilde{g}_v$ with $d(\tilde{g}_u, g_u), d(\tilde{g}_v, g_v) < 2^{-t-40}$, compute $u = \mathrm{ZB}(\tilde{g}_u, t'')$ and $v = \mathrm{ZB}(\tilde{g}_v, t'')$, and output $w_t = w_{t'} s^u s^v$. Since $d(u, g_u) \le d(u, \tilde{g}_u) + d(\tilde{g}_u, g_u) < \frac{3}{2}\cdot 2^{-t''}$ (and likewise for $v$), the triangle inequality and $d(s^u, s^{g_u}) \le 2 d(s, 1) d(u, g_u)$ yield
  $$d(w_t, U) = d(s^u s^v, e_q) \le 2 d(s, 1)\bigl(d(u, g_u) + d(v, g_v)\bigr) < 2 \cdot 2^{1 - t'} \cdot 3 \cdot 2^{-t''} = 3\cdot 2^{2 - t' - t''} \le \frac{3}{4}\cdot 2^{-t} < 2^{-t}.$$

**Lemma 3.1 (Integer-Rounded Modulated Zigzag Golf Closure).**
*For every integer $t > t_{\mathrm{alg}} = 2^{24}$ and every non-decreasing $g : [1, \infty) \to [1, \infty)$, if $\len(w_\tau) \le D N \tau^{\kappa_0} g(\tau)$ for all integers $\tau \in [1, t - 1]$ and $\len(s_{t'}) \le N (t')^{\kappa_0} g(t')$, then $\len(w_t) \le D N t^{\kappa_0} g(t)$.*

**Proof.** From $w_t = w_{t'} s_{t'}^u s_{t'}^v$, $t' \le (1-\beta)t$, $t'' \le \beta t + 5$, and $g(t'), g(t'') \le g(t)$,
$$\frac{\len(w_t)}{N t^{\kappa_0} g(t)} \le (D + 2)(1 - \beta)^{\kappa_0} + 4 D \left(\beta + \frac{5}{t}\right)^{\kappa_0}.$$
Using $4\beta^{\kappa_0} = \beta$ and $D(1 - \beta - (1-\beta)^{\kappa_0}) = 3(1-\beta)^{\kappa_0}$, the right-hand side equals
$$D - (1 - \beta)^{\kappa_0} + 4 D \left(\left(\beta + \frac{5}{t}\right)^{\kappa_0} - \beta^{\kappa_0}\right).$$
Direct outward-rounded interval verification in `verify.py` certifies that at $t = 2^{24}$, $4 D((\beta + 5/2^{24})^{\kappa_0} - \beta^{\kappa_0}) < 0.178 < 0.9999 < (1 - \beta)^{\kappa_0}$, and the expression is strictly decreasing in $t \ge 2^{24}$. Hence $\len(w_t) \le D N t^{\kappa_0} g(t)$. $\square$

### 3.3 Definite Self-Similar Tribonacci Step-Builder (`SB*`)

**Algorithm `SB*`$(t)$ (for integer $t > t_{\mathrm{alg}} = 2^{24}$; independent of $K$):**
1. **Exact-integer scale choice $n(t)$:** Set the **exact integer** $L_{\mathrm{int}}(t) := \lfloor \log_2 t \rfloor^2 = (t.\mathrm{bit\_length}() - 1)^2$, and let $n = n(t)$ be the **largest** integer $n \ge 4$ such that the exact integer inequality
   $$t \ge d_n \cdot \bigl(L_{\mathrm{int}}(t) + 1\bigr)$$
   holds. *(Well-defined, unique, and zero-rounding for all $t > 2^{24}$: $d_4 = 17$ and $t / (L_{\mathrm{int}}(t) + 1) > 2^{24} / 577 > 29000 > 17$, and $d_n \to \infty$ strictly monotonically. By maximality of $n$ and Lemma 2.2(4), $\frac{t}{d_n} \in \bigl[L_{\mathrm{int}}(t) + 1,\; \frac{17}{9}(L_{\mathrm{int}}(t) + 1)\bigr)$.)*
2. **Integer base precision $t_1$:** Compute $\widetilde{\mathrm{off}}(n) \approx \mathrm{off}(n) := c_{\mathrm{coeff}}(n) - c_{\min}(n) - \frac{1}{4}$ to error $< 2^{-100}$ (at working precision $P(t)$), where $c_{\mathrm{coeff}}(n) := \frac{\alpha_n + \beta_n\log_2 3}{d_n}$ and $c_{\min}(n) := -\frac{a_n}{d_n}\log_2\sqrt{\frac{a_n}{d_n}} - \frac{b_n}{d_n}\log_2\sqrt{\frac{b_n}{d_n}}$, and set the **integer**
   $$t_1 := \left\lfloor \frac{t}{d_n} + \widetilde{\mathrm{off}}(n) \right\rfloor.$$
   *(Robustness to floor boundary jumps: by Lemma 3.2 below, $\mathrm{off}(n) \in [0.25, 1.30]$, so $\widetilde{\mathrm{off}}(n) \in [0.249, 1.301]$ for all $n \ge 1$. Even if $\frac{t}{d_n} + \mathrm{off}(n)$ lies within $2^{-100}$ of an integer, $t_1 = \frac{t}{d_n} + c_{\mathrm{coeff}}(n) - c_{\min}(n) - \xi$ with $\xi \in [0.24, 1.26]$, $t_1 \ge L_{\mathrm{int}}(t) + 1 > 576$, and since $L_{\mathrm{int}}(t) \le (\log_2 t)^2$, $t_1 \le \frac{17}{9}((\log_2 t)^2 + 1) + 1.31 < 2(\log_2 t)^2 = h(t)$ for all $t > 2^{24}$.)*
3. **Recursive base step:** Recursively call `SB*`$(t_1)$ to obtain an $A$-word $p = s_{t_1}$ with $2^{-t_1} < \psi := d(p, 1) < 2^{1-t_1}$.
4. **Angle bisection on $[\pi/50, \phi^*]$:** Set $\phi^* := 2\arctan(\sqrt{b_n/a_n})$ and $\phi_{\mathrm{lo}} := \pi/50$. Evaluating the exact normal-form recurrence (2.1)–(2.2) on $(\tilde{\psi}, \phi)$ in $n = O(\log t)$ pure-product imaginary steps, perform $\lceil \log_2(2000\, d_n) \rceil$ bisection iterations on $[\phi_{\mathrm{lo}}, \phi^*]$ to obtain $\hat{\phi}$ within $\frac{1}{1000 d_n}$ of an angle $\phi_{\mathrm{target}}$ satisfying $-\log_2 d(u_n(p, p^{g_{\phi_{\mathrm{target}}}}), 1) = t - \frac{1}{2}$.
5. **Aimed conjugator:** Set the **integer** $t_2 := \lceil \log_2(250\, d_n) \rceil \le \log_2 t + 9$, form the rotation $g_{\hat{\phi}} \in \mathrm{SU}(2)$ by angle $\hat{\phi}$ about a unit axis orthogonal to $\operatorname{Im}(\tilde{p})$, and call `ZB`$(g_{\hat{\phi}}, t_2)$ to obtain an $A$-word $u$ with $d(u, g_{\hat{\phi}}) < 2^{-t_2}$.
6. **Boundary-cancelling SLP output and $V_4$-orbit evaluation:** Construct the SLP for the **freely reduced** word $u_n(p, p^u)$ via the interior-word $V_4$-orbit recursion of Section 3.4 (realizing every `qQ` boundary cancellation at $k \equiv 3 \pmod 4$ in $12n + 16$ SLP ops), and compute its quaternion value $\tilde{s}_t$ directly via $4n$ quaternion multiplications on the $V_4$-orbit $(\tilde{u}_k, \widetilde{\tau(u_k)}, \widetilde{\rho(u_k)}, \widetilde{\tau\rho(u_k)})$. Return $(s_t, \tilde{s}_t)$.

### 3.4 Proof of Correctness, Uniform Analytic Margins, Boundary-Cancelling SLP, Finite-Bit Arithmetic, and Runtime

**Lemma 3.2 (Uniform Analytic Margins and Correctness of `SB*`).**
*For every $n \ge 1$:*
1. $\frac{1}{3} \le \frac{a_n}{d_n} \le \frac{2}{5}$ and $\frac{3}{5} \le \frac{b_n}{d_n} \le \frac{2}{3}$.
2. $\mathrm{off}(n) := c_{\mathrm{coeff}}(n) - c_{\min}(n) - \frac{1}{4} \in [0.25, 1.30]$, hence $L_{\mathrm{int}}(t) < t_1 \le h(t) := 2(\log_2 t)^2$ for all $t > 2^{24}$ (robust to $\pm 2^{-100}$ rounding of $\mathrm{off}(n)$).
3. On $[\phi_{\mathrm{lo}}, \phi^*]$ ($\phi_{\mathrm{lo}} = \pi/50$), the normalized sweep width satisfies $c_{\phi_{\mathrm{lo}}}(n) - c_{\min}(n) \ge 2.51 > 2.25$, and the normalized derivative satisfies $\left|\frac{d}{d\phi}(d_n c_\phi(n))\right| \le 23.0\, d_n$.
*Consequently, for every integer $t > 2^{24}$, Algorithm `SB*`$(t)$ succeeds and outputs $s_t$ with $-\log_2 d(s_t, 1) \in (t - 0.80, t - 0.20) \subset (t - 1, t)$, i.e. $2^{-t} < d(s_t, 1) < 2^{1-t}$.*

**Proof.**
**(1)** For $n = 1, 2, 3$, $(a_n/d_n) = (1/3, 2/5, 1/3) \in [1/3, 2/5]$. Because $a_{n+3} = a_{n+2}+a_{n+1}+a_n$ and $d_{n+3} = d_{n+2}+d_{n+1}+d_n$ with $d_k > 0$, $a_{n+3}/d_{n+3}$ is a convex combination of the three preceding ratios, so $a_n/d_n \in [1/3, 2/5]$ for all $n \ge 1$ by induction.
**(2)** By (2.11), $c_{\mathrm{coeff}}(n) = \sigma(O_n)/d_n \le 2 - 1/d_n < 2$, and by induction from $m = 0$ ($\sigma(X_0^{(0)}) = 3 = D$, $\sigma(Y_0^{(0)}) = 1 = D$, $\sigma(Z_0^{(0)}) = 1 + \log_2 3 > 2 = D$, and every step multiplies by $2$) we have $\sigma(W) \ge D(W)$ for all components, giving $c_{\mathrm{coeff}}(n) \ge 1$. On $r \in [1/3, 2/5]$, $c_{\min}(r) = \frac{1}{2} H_2(r) \in [\frac{1}{2} H_2(1/3), \frac{1}{2}] \subset [0.459, 0.500]$. Hence $\mathrm{off}(n) \in [1 - 0.50 - 0.25, 2 - 0.459 - 0.25] \subset [0.25, 1.30]$. Combining with $\frac{t}{d_n} \in [L_{\mathrm{int}}(t)+1, \frac{17}{9}(L_{\mathrm{int}}(t)+1))$ and $L_{\mathrm{int}}(t) \le (\log_2 t)^2$ gives $L_{\mathrm{int}}(t) < t_1 \le \frac{17}{9}((\log_2 t)^2 + 1) + 1.31 \le 2(\log_2 t)^2 = h(t)$ for all $t > 2^{24}$.
**(3)** Write $W(r) := -r\log_2\cos(\frac{\pi}{100}) - (1-r)\log_2\sin(\frac{\pi}{100}) + \frac{1}{2}(r\log_2 r + (1-r)\log_2(1-r))$ for $r \in [1/3, 2/5]$. Since $W'(r) = \log_2\tan(\frac{\pi}{100}) + \frac{1}{2}\log_2\frac{r}{1-r} < -5.2 < 0$, $W$ is strictly decreasing on $[1/3, 2/5]$, so $c_{\pi/50}(n) - c_{\min}(n) = W(a_n/d_n) \ge W(2/5) > 2.510 > 2.25$ for every $n \ge 1$. Moreover, on $[\pi/50, \phi^*]$, $a_n\tan(\phi/2) - b_n\cot(\phi/2) \le 0$, so
$$\left|\frac{d}{d\phi}(d_n c_\phi(n))\right| = \frac{b_n\cot(\phi/2) - a_n\tan(\phi/2)}{2\ln 2} \le \frac{d_n}{2\ln 2}\cot\!\left(\frac{\pi}{100}\right) < 23.0\, d_n \qquad (\forall n \ge 1).$$

**Sweep and perturbation closure:** Since $t_1 > L_{\mathrm{int}}(t) \ge 576$, $\psi < 2^{1 - 576}$ while $d_{n+2} < 4 t$, so Lemma 2.3 applies for all $\phi \in (0, \pi)$ with $|\delta_{\mathrm{err}}| < 10^{-30}$. Write $t_1 = \frac{t}{d_n} + c_{\mathrm{coeff}}(n) - c_{\min}(n) - \xi$ with $\xi \in [0.24, 1.26]$ (allowing for the floor and $\pm 2^{-100}$ rounding of $\mathrm{off}(n)$). Since $t_1 - 1 < \log_2(1/\psi) < t_1$:
- At $\phi = \phi^*$: $-\log_2 d \le t - 0.24\, d_n + 10^{-30} < t - 4.0$ (since $d_n \ge 17$).
- At $\phi = \phi_{\mathrm{lo}} = \pi/50$: $-\log_2 d \ge t + (2.51 - 1 - 1.26) d_n - 10^{-30} = t + 0.25\, d_n - 10^{-30} > t + 4.2$.
By the Intermediate Value Theorem, there exists $\phi_{\mathrm{target}} \in (\pi/50, \phi^*)$ achieving $-\log_2 d = t - \frac{1}{2}$, at distance $\ge \frac{3.5}{23.0 d_n} > \frac{0.15}{d_n}$ from both endpoints. Bisection produces $|\hat{\phi} - \phi_{\mathrm{target}}| \le \frac{1}{1000 d_n}$ (with finite-bit distance evaluation error $< 2^{-t-45}$ inside bisection, well below the $0.001$-bit tolerance), and the aimed conjugator $u$ with $d(u, g_{\hat{\phi}}) < 2^{-t_2} \le \frac{1}{250 d_n}$ gives $|\phi_{\mathrm{act}} - \hat{\phi}| \le \frac{2}{250 d_n} = \frac{0.008}{d_n}$, so both $\hat{\phi}$ and $\phi_{\mathrm{act}}$ stay strictly inside $(\pi/50, \phi^*)$. By the Mean Value Theorem, the total deviation of $-\log_2 d(s_t, 1)$ from $t - \frac{1}{2}$ is at most
$$2|\delta_{\mathrm{err}}| + 23.0\, d_n\left(\frac{1}{1000 d_n} + \frac{2}{250 d_n}\right) < 0.001 + 0.023 + 0.184 = 0.208 < 0.30,$$
giving $-\log_2 d(s_t, 1) \in (t - 0.80, t - 0.20) \subset (t - 1, t)$. $\square$

**Lemma 3.3 (Iterated-Logarithm Bound for $h(x) = 2(\log_2 x)^2$).**
*Define $h(x) := 2(\log_2 x)^2$ for $x \ge 2$, and for any analysis threshold $t_0 \ge 2^{16}$ let $h_{t_0}^*(t)$ be the least integer $m \ge 0$ such that $h^{(m)}(t) \le t_0$. Then for every $t \ge 1$,*
$$h_{t_0}^*(t) \le h_{2^{16}}^*(t) \le \max\!\big(0,\; \log^*(t) - 3\big) \le \log^*(t). \tag{3.1}$$

**Proof.** Define the power-of-$2$ tower $\operatorname{tow}(0) = 1$, $\operatorname{tow}(m+1) = 2^{\operatorname{tow}(m)}$, so $\operatorname{tow}(4) = 2^{16} = 65536$, $\operatorname{tow}(5) = 2^{65536}$, and $\log^*(t) = m \iff t \in (\operatorname{tow}(m-1), \operatorname{tow}(m)]$.
For every real $y \ge 2^{19}$, $h(y^3) = 18(\log_2 y)^2 < (\log_2 y)^3$ since $\log_2 y \ge 19 > 18$. By induction on $m \ge 5$, $h^{(m-3)}(\operatorname{tow}(m)) \le 2^{16} \le t_0$:
- $m = 5$: $h(\operatorname{tow}(5)) = 2^{33}$, $h^{(2)}(\operatorname{tow}(5)) = 2\cdot 33^2 = 2178 \le 2^{16}$.
- $m = 6$: $h(\operatorname{tow}(6)) < (\operatorname{tow}(5))^3$, $h^{(2)}(\operatorname{tow}(6)) \le 18 \cdot 2^{32} < 2^{48} = (\operatorname{tow}(4))^3$, $h^{(3)}(\operatorname{tow}(6)) \le 2\cdot 48^2 = 4608 \le 2^{16}$.
- $m \ge 7$: $h(\operatorname{tow}(m)) < (\operatorname{tow}(m-1))^3$; applying $h(y^3) < (\log_2 y)^3$ $m - 5$ times yields $h^{(m-4)}(\operatorname{tow}(m)) \le 2^{48}$, and one final step gives $h^{(m-3)}(\operatorname{tow}(m)) \le 4608 \le 2^{16} \le t_0$.
Monotonicity of $h$ gives (3.1). $\square$

**Lemma 3.4 (Boundary-Cancelling Interior-Word SLP Realizing Exact Length $L_n = \frac{58}{15} 2^n + O(1)$).**
*For every $n \ge 0$, there is a straight-line program (SLP) of at most $12n + 16$ concatenation operations over the four leaf symbols $\{p, P, q, Q\}$ whose expanded string is **character-for-character identical** to the freely reduced word $u_n(p, q)$ of exact length $L_n$ (Lemma 2.1), containing at most $L_n/2$ occurrences of $\{q, Q\}$. Substituting $q \mapsto u p u^{-1}$ and $Q \mapsto u P u^{-1}$ adds at most $4$ SLP nodes and yields exact uncompressed gate length $\len(s_t) \le L_n \len(p) + L_n \len(u)$.*

**Proof.** By Lemma 2.1, write $u_k = p \cdot M_k \cdot \mathrm{tail}_k$, where $\mathrm{tail}_k = (P, Q, p, q)$ for $k \equiv 0, 1, 2, 3 \pmod 4$ and $M_k$ is the interior word of length $L_k - 2$ ($M_0 = p Q$). Maintain the $V_4$-orbit $(M_k, \tau(M_k), \rho(M_k), \tau\rho(M_k))$ as SLP nodes:
- $k \equiv 0 \pmod 4$: $M_{k+1} = M_k \cdot P \cdot q \cdot \tau(M_k)$;
- $k \equiv 1 \pmod 4$: $M_{k+1} = M_k \cdot Q \cdot Q \cdot \rho(M_k)$;
- $k \equiv 2 \pmod 4$: $M_{k+1} = M_k \cdot p \cdot q \cdot \tau(M_k)$;
- $k \equiv 3 \pmod 4$: the boundary pair `q|Q` cancels identically before concatenation, so $M_{k+1} = M_k \cdot \rho(M_k)$!
The three conjugate nodes $\tau(M_{k+1}), \rho(M_{k+1}), \tau\rho(M_{k+1})$ satisfy the corresponding $\tau$-, $\rho$-, and $\tau\rho$-images of these four rules (each taking $\le 3$ binary SLP concatenations per step, hence $\le 12n$ ops total), and finally $u_n = p \cdot M_n \cdot \mathrm{tail}_n$. By induction on $k$, the expanded string is identically the freely reduced word $u_n(p, q)$ of length $L_n$ (verified explicitly for $n = 0..12$ in `verify.py` Check 1). Moreover, $u_0 = ppQP$ has $\#q = 1 \le 2$; each $\tau$ or $\rho$ swaps $\#p \leftrightarrow \#q$, and the only cancellation at $k \equiv 3 \pmod 4$ deletes `qQ` (two $q$-letters), so $\#q(u_n) \le L_n/2$ for all $n \ge 0$, whence $\len(s_t) = L_n \len(p) + 2(\#q(u_n))\len(u) \le L_n \len(p) + L_n \len(u)$. $\square$

**Proof of Theorem 1 ($K$-Independent Length Induction, Finite-Bit Correctness, and Runtime Bounds).**

*Part I ($K$-independent word-length bound).* The complete algorithm (`SB*` + `ZB` with base procedures `SB_base` + `ZB_base` for $t \le t_{\mathrm{alg}} = 2^{24}$ and the boundary-cancelling SLP of Lemma 3.4) is **completely independent of $K$** and $\varepsilon$. Fix **any** constant $K > C_{\mathrm{Trib}} = \frac{58/15}{c_d^{\kappa_0}} \approx 2.487618$. Choose $\eta > 0$ such that $C_{\mathrm{Trib}}(1 + \eta)^3 \le K$, and choose an **analysis threshold** $t_0(K) \ge t_{\mathrm{alg}} = 2^{24}$ large enough that for all integers $t > t_0(K)$:
1. $L_{n(t)} / d_{n(t)}^{\kappa_0} \le C_{\mathrm{Trib}}(1 + \eta)$ (Lemma 2.2(5));
2. $t_1 \le \frac{t}{d_n} + 2 \le (1 + \eta)^{1/\kappa_0} \frac{t}{d_n}$ (since $t/d_n \ge L_{\mathrm{int}}(t) + 1 \to \infty$);
3. $D t_2^{\kappa_0} \le \eta\, t_1^{\kappa_0}$ (since $t_2 \le \log_2 t + 9$ while $t_1 > \lfloor\log_2 t\rfloor^2$).

Set $g_K(t) := K^{h_{t_0(K)}^*(t)} \le K^{\log^*(t)}$ (Lemma 3.3). Since the terminating base procedures (`SB_base`, `ZB_base`) and finite scales $t \le t_0(K)$ produce uniformly bounded word lengths over $\mathrm{SU}(2)$, define
$$N = N(A, K) := \max_{1 \le t \le t_0(K)} \max\!\left(\frac{\len(s_t)}{t^{\kappa_0}},\; \sup_{U \in \mathrm{SU}(2)} \frac{\len(w_t(U))}{D t^{\kappa_0}}\right) < \infty.$$
By strong induction on integers $t > t_0(K)$:
- For `SB*`$(t)$: by Lemma 3.4, $\len(s_t) \le L_n \len(p) + L_n \len(u)$, and since $t_2 < t_1 \le h(t) < t$,
  $$\len(s_t) \le L_n(1 + \eta) N t_1^{\kappa_0} g_K(t_1) \le \frac{L_n}{d_n^{\kappa_0}}(1 + \eta)^2 N t^{\kappa_0} g_K(h(t)) \le C_{\mathrm{Trib}}(1 + \eta)^3 N t^{\kappa_0} g_K(h(t)) \le K N t^{\kappa_0} g_K(h(t)) = N t^{\kappa_0} g_K(t).$$
- For `ZB`$(U, t)$: since $t' < t$, $\len(s_{t'}) \le N (t')^{\kappa_0} g_K(t')$, and Lemma 3.1 yields $\len(w_t(U)) \le D N t^{\kappa_0} g_K(t)$.

In particular, fixing the universal reference value $K_{\mathrm{ref}} = 3 > C_{\mathrm{Trib}}$ yields a $K$-independent upper bound $L_{\mathrm{unred}}(w_t) \le 2 |w_t| \le C_{\mathrm{len}}(A)\, t^2$ on the unreduced evaluation tree size of every word produced during `ZB`$(U, t)$ (for all $t \ge 1$).

*Part II (Finite-bit correctness in binary floating-point arithmetic at $P(t) = O(t)$ bits).*
*(Why fixed-point $P \approx t$ fails:)* At $t = 2^{24} + 1 = 16{,}777{,}217$ with $t' = \lfloor (1-\beta)t \rfloor = 16{,}776{,}517$, a fixed-point precision of $P \approx t + 464 = 16{,}777{,}681$ bits causes $\sin^2\psi \sim 2^{-2t'} = 2^{-33{,}553{,}034}$ to underflow to $0$, suffers catastrophic cancellation in $c^2 - e_0$, and loses relative precision in $\operatorname{Im}(e_q)$ when $d(e_q, 1) \sim 2^{-t}$.

Instead, execute the entire top-level call `ZB`$(U, t)$ in **binary floating-point arithmetic** with significand
$$P(t) := 2 t + 16\lceil \log_2 t \rceil + C_{\mathrm{prec}}(A) = O(t) \text{ bits}, \qquad C_{\mathrm{prec}}(A) := \lceil \log_2(128\, C_{\mathrm{len}}(A)) \rceil + 128,$$
and exponent range $[-16t, 16t]$ ($O(\log t)$ exponent bits), using the following stable primitives:
1. **Accumulated quaternion evaluation error:** Every generator $g \in A$ is computed to error $\le 2^{2-P}$. For any exact unit quaternions $A, B \in \mathrm{Sp}(1)$ approximated by $\tilde{A}, \tilde{B}$ with errors $\varepsilon_A, \varepsilon_B \le 1$, one floating-point quaternion multiplication gives $\|\operatorname{fl}(\tilde{A}\tilde{B}) - AB\|_2 \le \varepsilon_A + \varepsilon_B + \varepsilon_A \varepsilon_B + 32\cdot 2^{-P}$, so $1 + \varepsilon_{AB} \le (1 + \varepsilon_A)(1 + \varepsilon_B)(1 + 32\cdot 2^{-P})$. Because `SB*` evaluates $\tilde{s}_t$ via the $4n$-multiplication $V_4$-orbit recursion directly from $(\tilde{p}, \tilde{p}^{\tilde{u}})$ (no division by $\sin\psi$), and `ZB` multiplies $7$ unit factors per node, induction over the unreduced evaluation tree of size $L_{\mathrm{unred}} \le C_{\mathrm{len}}(A) t^2$ gives
   $$\|\tilde{w} - w\|_2 \le 128\, L_{\mathrm{unred}}\, 2^{-P(t)} \le 2^{-2t - 64}$$
   for **every** word $w$ evaluated anywhere in the recursion tree (independent of the $O(\log t)$ recursion depth)!
2. **Cancellation-free geodesic distance:** Compute $\tilde{d}(\tilde{q}, 1) := \operatorname{atan2}(\operatorname{hypot}(\tilde{x}, \tilde{y}, \tilde{z}),\; \tilde{r})$ (using scaled hypot so zero underflow/overflow). Since $\operatorname{atan2}(\|\operatorname{Im} q\|_2, r)$ is globally $2$-Lipschitz near $S^3$ and avoids $\arccos(1 - \varepsilon)$ cancellation, $|\tilde{d}(\tilde{q}, 1) - d(q, 1)| \le 2^{-2t - 60}$ uniformly on $\mathrm{SU}(2)$.
3. **Two-sided early-return decision:** In `ZB`$(U, \tau)$ ($\tau \le t$), test $\tilde{d}(\tilde{e}_q, 1) < \frac{3}{4} \cdot 2^{-\tau}$. If true, exact $d(w_{\tau'}, U) \le \frac{3}{4}\cdot 2^{-\tau} + 2^{-2t-60} < 2^{-\tau}$ (provably valid early return). If false, exact $d(e_q, 1) \ge \frac{3}{4}\cdot 2^{-\tau} - 2^{-2t-60} > 2^{-\tau-1}$, guaranteeing $|\operatorname{Im}(e_q)| = \sin\delta > 2^{-\tau-2} \ge 2^{-t-2}$ upon entering the zigzag solver.
4. **Cancellation-free half-angle zigzag solver (`solve_zigzag`):** Given $\tilde{s}, \tilde{e}$ with exact $\psi \in (2^{-\tau'}, 2^{1-\tau'})$ and $\delta \in (2^{-\tau-1}, 2^{-\tau'})$:
   - Compute $\tilde{v}_s = \operatorname{hypot}(\operatorname{Im}\tilde{s})$ and $\tilde{v}_e = \operatorname{hypot}(\operatorname{Im}\tilde{e})$. Because $\|\tilde{e} - e\|_2 \le 2^{-2t-60}$ while $\sin\delta > 2^{-t-2}$, both $\tilde{v}_s$ and $\tilde{v}_e$ have **relative error** $\le 2^{-t-55}$ (and never underflow in floating-point)! Hence unit axes $\tilde{n}_s = \operatorname{Im}\tilde{s}/\tilde{v}_s$ and $\tilde{e}_1 = \operatorname{Im}\tilde{e}/\tilde{v}_e$ have error $\le 2^{-t-53}$.
   - Eliminate $c^2 - e_0$ cancellation identically via $\cos^2\psi - \sin^2\psi\cos\alpha = \cos\delta \iff \cos(\alpha/2) = \sin(\delta/2)/\sin\psi$:
     $$\widetilde{\sin}(\delta/2) := \frac{\tilde{v}_e}{\sqrt{2(1 + \tilde{e}_0)}}, \qquad \widetilde{\cos}(\alpha/2) := \frac{\widetilde{\sin}(\delta/2)}{\tilde{v}_s}, \qquad \widetilde{\sin}(\alpha/2) := \sqrt{1 - \widetilde{\cos}(\alpha/2)^2}.$$
     Since $e_0 = \cos\delta \ge \frac{1}{2}$, $\sqrt{2(1+\tilde{e}_0)} \in [\sqrt{3}, 2]$ has condition number $O(1)$; since $0 < \delta < \psi < 2^{1-\tau'}$, exact $\cos(\alpha/2) \in (0, 0.55)$ and $\sin(\alpha/2) \in (0.83, 1)$ are strictly bounded away from $1$ and $0$, so $\widetilde{\cos}(\alpha/2), \widetilde{\sin}(\alpha/2)$ have error $\le 2^{-t-50}$!
   - Compute $\tilde{d}_g = \operatorname{hypot}(\tilde{s}_0, \tilde{v}_s \widetilde{\sin}(\alpha/2)) = 1 + O(2^{-2\tau'})$, $\cos\gamma = \tilde{s}_0/\tilde{d}_g$, $\sin\gamma = -\tilde{v}_s \widetilde{\sin}(\alpha/2)/\tilde{d}_g$ (no squaring before the numerator!), and form $\tilde{n}_u, \tilde{n}_v$.
   - In `rot_between`$(a, b)$, if $\langle a, b\rangle < 0$, pick a unit vector $w \perp a$ (via $a \times \hat{r}$ with $|\langle a, \hat{r}\rangle| \le 1/\sqrt{2}$), apply the exact half-turn $(0, w)$ mapping $a \mapsto -a$, and compute `rot_between`$(-a, b) \cdot (0, w)$, ensuring $1 + \langle -a, b\rangle \in [1, 2]$ (condition number $\le 2$, zero antipodal cancellation!).
   - Consequently $d(\tilde{g}_u, g_u), d(\tilde{g}_v, g_v) \le 2^{-t-40} \ll 2^{-\tau''-10}$, preserving the exact inductive invariant $d(w_\tau, U) < \frac{3}{4}\cdot 2^{-\tau} < 2^{-\tau}$ at every node!
5. **Bisection accuracy in `SB*`:** In Step 4 of `SB*`$(\tau)$, each normal-form update (2.1)–(2.2) updates imaginary coordinates by **pure products** ($2rX, 2XZ, -2XY$) in floating-point with magnitudes $\ge 2^{-4\tau} \ge 2^{-4t}$ (well inside exponent range $[-16t, 16t]$), so $-\log_2 \tilde{d}(u_n, 1)$ has additive error $< 2^{-t-45}$, ensuring bisection achieves $|\hat{\phi} - \phi_{\mathrm{target}}| \le \frac{1}{1000 d_n}$ with zero sign-flip ambiguity.

*Part III (SLP size and bit-operation runtime).*
By Lemma 3.4, the boundary-cancelling SLP sizes $\Delta(s_t)$ and $\Delta(w_t)$ satisfy
$$\Delta(s_t) \le \Delta(s_{t_1}) + \Delta(w_{t_2}) + 12n + 20, \qquad \Delta(w_t) \le \Delta(w_{t'}) + 2\Delta(w_{t''}) + \Delta(s_{t'}) + 6.$$
Let $\alpha_{\mathrm{SLP}} \approx 1.06270303$ be the unique positive root of $(1 - \beta)^\alpha + 2\beta^\alpha = 1$ (certified in `verify.py`). For any fixed $\gamma_{\mathrm{SLP}} > \alpha_{\mathrm{SLP}}$ (e.g. $\gamma_{\mathrm{SLP}} = 1.063 < \kappa_0$), $(1 - \beta)^{\gamma_{\mathrm{SLP}}} + 2\beta^{\gamma_{\mathrm{SLP}}} < 1$, so strong induction yields $\Delta(s_t) = O((\log t)^{\gamma_{\mathrm{SLP}}})$ and $\Delta(w_t) = O(t^{\gamma_{\mathrm{SLP}}}) = O(t^{1.063})$. Each `ZB` call performs $O(1)$ floating-point quaternion operations and each `SB*` call performs $O(n \log t) = O(\log^2 t)$ operations (from $\lceil\log_2(2000 d_n)\rceil$ bisection steps + $4n$ orbit multiplications), giving $O(t^{\gamma_{\mathrm{SLP}}} \log^2 t) = O(t^{1.064})$ arithmetic operations in total. At uniform floating-point working precision $P(t) = O(t)$ bits ($\widetilde{O}(t)$ bit operations per elementary/transcendental operation via fast multiplication and AGM/binary splitting, or $O(t^2 \log t)$ with schoolbook arithmetic), constructing the boundary-cancelling compressed SLP takes classical bit-operation time $\widetilde{O}(t^{1 + \gamma_{\mathrm{SLP}}}) = O(t^{2.064}) \subset \mathrm{poly}(\log(1/\varepsilon))$, and expanding the SLP into an explicit uncompressed gate sequence of length $\le C_{A, K} t^{\kappa_0} K^{\log^* t}$ takes additional time $O(|W|)$. $\square$

---

## 4. Structural Optimality Barriers for Fixed-Frame Involutive and Short $\mathrm{SO}(3)$ Word Recursions

To clarify why lowering the infimal exponent $c_{\mathrm{poly}}$ strictly below $\kappa_0 = \log_{x_0}(2)$ requires moving beyond fixed-frame $V_4$ involutive self-products and length-$3$ conjugation cancellation, we establish Theorem 2 (with explicit scope boundaries).

**Proposition 4.1 (Spectrum Barrier for Fixed-Frame $V_4$ Involutive Self-Products in $\mathrm{SU}(2)$).**
*Let $(\hat{e}_1, \hat{e}_2, \hat{e}_3)$ be a **fixed** orthonormal frame of $\mathfrak{su}(2) \cong \mathbb{R}^3$, and let $V_4^{\times} = \{R_{\hat{e}_1}, R_{\hat{e}_2}, R_{\hat{e}_3}\} \subset \mathrm{SO}(3)$ be the three coordinate-axis half-turns in this fixed frame (each having eigenvalues $(+1, -1, -1)$). For any formal power-series unit quaternion $u(h) = r + v_1\hat{e}_1 + v_2\hat{e}_2 + v_3\hat{e}_3 \in \mathrm{Sp}(1)$ with exact leading valuations $\nu(u) = (A, B, C)$ in this fixed frame (i.e. $v_1 \sim c_1 h^A, v_2 \sim c_2 h^B, v_3 \sim c_3 h^C$ with $c_1, c_2, c_3 \ne 0$), applying $\phi = R_{\hat{e}_1}$ yields*
$$\operatorname{Im}(u\phi(u)) = (2r v_1)\hat{e}_1 + (2 v_1 v_3)\hat{e}_2 - (2 v_1 v_2)\hat{e}_3 \implies \nu(u\phi(u)) = (A,\; A + C,\; A + B)$$
*(and symmetrically for $R_{\hat{e}_2}, R_{\hat{e}_3}$). Consequently, over any sequence of length-doubling steps $u_{k+1} = u_k \phi_k(u_k)$ with $\phi_k \in V_4^{\times}$ in a **fixed** orthonormal frame, the sorted valuation triple $(s_1 \le s_2 \le s_3)$ is bounded componentwise by the greedy recurrence $(s_1, s_2, s_3) \mapsto (s_3, s_3 + s_1, s_3 + s_2)$, whose transition matrix has characteristic polynomial $x^3 - x^2 - x - 1 = 0$ and Perron eigenvalue $x_0 = 1.8392867552\dots$; hence $\min \nu(u_k) = O(x_0^k)$ against word length $2^k$ (exponent $\ge \kappa_0 = \log_{x_0}(2)$).*

*Necessity of the fixed-frame restriction:* If the half-turn axis is allowed to rotate between steps (outside a fixed $V_4$ frame), linear combinations of equal-order components can cancel! For example, starting from a unit quaternion $u_0$ with $\operatorname{Im}(u_0) = (h^4, h, h + h^3)$, applying $R_{(1,0,0)}$ gives $\operatorname{Im}(u_1) = (2h^4 + O(h^6),\; 2h^5 + 2h^7,\; -2h^5)$ with valuations $(4, 5, 5)$, and then applying the rotated half-turn $R_{(0,1,1)/\sqrt{2}}$ cancels the $2h^5$ and $-2h^5$ terms along $(0,1,1)/\sqrt{2}$ to yield $\operatorname{Im}(u_2) = (0,\; 2h^7 + O(h^{11}),\; 2h^7 + O(h^{11}))$ of minimum order $7 > 5$. Thus Proposition 4.1 applies strictly to fixed-frame ($V_4$) involutive self-products (the framework of Yehuda 2026 and Pauli self-correction).

**Proof.** Any nontrivial involution $R \in \mathrm{SO}(3)$ has eigenvalues in $\{+1, -1\}$ with $\det R = +1$, hence uniquely $(+1, -1, -1)$ (a half-turn about its $+1$-eigenvector). In the fixed frame $(\hat{e}_1, \hat{e}_2, \hat{e}_3)$, $R_{\hat{e}_1}(u) = r + v_1\hat{e}_1 - v_2\hat{e}_2 - v_3\hat{e}_3$, yielding the exact single-monomial product formula with zero cancellation between distinct axes. Since $v_1 \mapsto 2r v_1$ preserves the valuation of the chosen axis and adds it to the other two, choosing the axis of largest valuation $s_3$ yields $(s_3, s_3 + s_1, s_3 + s_2)$, which dominates all other choices componentwise after sorting (as $s_1 \le s_2 \le s_3$ implies $(s_a, s_a + s_b, s_a + s_c) \le_{\mathrm{sort}} (s_3, s_3 + s_1, s_3 + s_2)$ componentwise for every permutation $(a, b, c)$ of $(1, 2, 3)$). The matrix $\begin{pmatrix} 0 & 0 & 1 \\ 1 & 0 & 1 \\ 0 & 1 & 1 \end{pmatrix}$ has characteristic polynomial $x^3 - x^2 - x - 1$ and Perron eigenvalue $x_0$. $\square$

**Proposition 4.2 (Impossibility of Length-$3$ Conjugation Cancellation in $\mathrm{SO}(3)$).**
*For any $R_1, R_2, R_3 \in \mathrm{SO}(3)$ and signs $\epsilon_1, \epsilon_2, \epsilon_3 \in \{+1, -1\}$, the linear operator $\epsilon_1 R_1 + \epsilon_2 R_2 + \epsilon_3 R_3$ is nonzero on $\mathbb{R}^3$. Consequently, no length-$3$ conjugation product $W(V) = V^{\epsilon_1 R_1} V^{\epsilon_2 R_2} V^{\epsilon_3 R_3}$ can achieve cancellation order $\ge 2$ on $\mathrm{SU}(2)$.*

**Proof.** Suppose $\epsilon_1 R_1 + \epsilon_2 R_2 + \epsilon_3 R_3 = 0$. Multiplying on the left by $-\epsilon_3 R_3^{-1}$ yields $\sigma_1 A + \sigma_2 B = I$ for $A, B \in \mathrm{SO}(3)$ and $\sigma_1, \sigma_2 \in \{\pm 1\}$.
- Case 1 ($\sigma_1 = +1$ or $\sigma_2 = +1$, say $\sigma_1 = +1$): Since $A \in \mathrm{SO}(3)$ always has an eigenvector $v \ne 0$ with $Av = v$, we obtain $\sigma_2 Bv = (I - A)v = 0$, contradicting that $B$ is orthogonal ($|Bv| = |v| > 0$).
- Case 2 ($\sigma_1 = \sigma_2 = -1$): Then $A + B = -I$, so $\operatorname{tr}(A) + \operatorname{tr}(B) = -3$. Since every $R \in \mathrm{SO}(3)$ satisfies $\operatorname{tr}(R) = 1 + 2\cos\theta \ge -1$, we have $\operatorname{tr}(A) + \operatorname{tr}(B) \ge -2 > -3$, contradiction. $\square$

**Proposition 4.3 ($\tau$-Palindromic Conjugation Invariance).**
*In $F_2 = \langle p, q \rangle$, if $u = P M \tau(P)^{-1}$, then $u \tau(u) = P(M \tau(M)) P^{-1}$ is conjugate to $M \tau(M)$ (hence has identical geodesic distance $d(u\tau(u), 1) = d(M\tau(M), 1)$ while being strictly longer whenever $P \ne 1$ and $u$ is freely reduced as written).*

*(Remark on $\sigma$-palindromic words: Unlike $\tau$-palindromic conjugation, a word of the form $u = A B \sigma(A)^{-1}$ with $\sigma = \tau\rho$ can genuinely increase component orders relative to $B$! For instance, taking $A = p$ and $B = q p^{-2} q^{-1}$ gives $u = p q p^{-2} q^{-1} p$ with component orders $(3, 3, 2)$ versus $(1, 1, 2)$ for $B$. Accordingly, we make no dominance claim for $\sigma$-palindromic words.)*

**Exact Finite Computational Checks (executed in `submission/verify.py`):**
- Exhaustive exact finite-series evaluation in `verify.py` over all reduced words of length $L \le 5$ in the $8$-element alphabet $S(u) = V_4 \times \{\pm 1\}$ applied to a generic asymmetric triple with valuations $(18, 15, 10)$ confirms single-step minimum-valuation optima $L = 2 \mapsto 18$, $L = 3 \mapsto 10$, $L = 4 \mapsto 33$, $L = 5 \mapsto 10$ (matching the $1$-step and $2$-step Tribonacci outputs $18$ and $18 + 15 = 33$, with no improvement at odd lengths $3, 5$). We explicitly restrict this claim to these verified single-step local optima at $L \le 5$ and do not assert that single-step local optima alone imply a lower bound on arbitrary multi-step recursive schedules.
- Exact verification in `verify.py` confirms that the $\iota_p$-twisted $6$-state tropical Elkasapy commutator recurrence $u_{n+2} = \iota_p([u_{n+1}^{-1}, u_n])$ (exploiting $\iota_p(p, q) = (p^{-1}, q)$, which swaps $\mathbf{i} \leftrightarrow -\mathbf{j}$ and $s \leftrightarrow t$) collapses asymptotically to Fibonacci growth $\varphi = 1.61803399\dots$ (exponent $\log_\varphi 2 = 1.440420\dots$).

---

## 5. Certified Constants and End-to-End Non-Algebraic Benchmark Results

All algebraic constants are certified with outward-rounded `mpmath.iv` interval arithmetic to $60$ decimal digits in `submission/verify.py`:
- Tribonacci root: $x_0 \in [1.8392867552141611325518525,\; 1.8392867552141611325518526]$.
- Almost-law exponent: $\delta = \log_2(x_0) \in [0.8791464216066381694970207,\; 0.8791464216066381694970208]$.
- Critical Solovay–Kitaev exponent: $\kappa_0 = \log_{x_0}(2) \in [1.1374669513782495745979291,\; 1.1374669513782495745979292]$.
- Binet coefficient: $c_d \in [1.4736796892775702037813217,\; 1.4736796892775702037813218]$.
- Exact asymptotic Tribonacci constant: $C_{\mathrm{Trib}} = (58/15)/c_d^{\kappa_0} \in [2.4876184892386517475737450,\; 2.4876184892386517475737451] < 2.5$.

On the concrete transcendental universal single-qubit gate set $A_{\mathrm{trans}} = \{ \exp(i\sqrt{2}\, Z),\; \exp(i\frac{\pi}{e}\, X) \}^{\pm 1}$ and the **verified target** $U_{\mathrm{target}} = \exp(-i(0.7 X + 0.5 Y + 0.3 Z))$ (using the $118{,}097$ reduced words of length $\le 10$ as a concrete base lookup table for this benchmark, **not** claiming a certified global covering radius $< 0.098$ over all of $\mathrm{SU}(2)$ — indeed, as confirmed in `verify.py`, the unit quaternion $(8, 3, 9, 0)/\sqrt{154}$ has geodesic distance $0.124308 > 0.12$ from every word of length $\le 10$ over $A_{\mathrm{trans}}$):
- Full end-to-end synthesis (`ZB` + `SB*`, using the cancellation-free half-angle `solve_zigzag` and antipodal-safe `rot_between`) certifies operator-norm error $\|U_{\mathrm{target}} - W\|_{\mathrm{op}} \le 2^{-t}$ across $t \in \{10, 20, 40, 80, 140, 220\}$ bits on this verified target, reaching $\|U_{\mathrm{target}} - W\|_{\mathrm{op}} = 8.595 \times 10^{-68} \le 2^{-220} \approx 5.93 \times 10^{-67}$ with $637{,}196$ uncompressed gates and $8{,}295$ straight-line-program operations.
- The direct self-similar step-builder `SB*`$(t)$ is verified up to $t = 1000$ bits ($\varepsilon = 2^{-1000} \approx 9.33 \times 10^{-302}$), reaching $-\log_2 d(s_{1000}, 1) = 999.4966 \in (999, 1000)$ with $986{,}048$ uncompressed gates and $385$ straight-line-program operations.

---

## 6. References

1. G. Kuperberg, *Breaking the cubic barrier in the Solovay–Kitaev algorithm*, `https://arxiv.org/abs/2306.13158` (2023).
2. G. Yehuda, *Improved Almost laws for $\mathrm{SO}(3)$*, `https://arxiv.org/abs/2607.15811` (2026).
3. A. Bouland, V. Shyaka, and C. Zhang, *Breaking the cubic barrier for the inverse-free Solovay–Kitaev algorithm*, `https://arxiv.org/abs/2610.03655` (2026).
4. J. Bourgain and A. Gamburd, *A spectral gap theorem in $\mathrm{SU}(d)$*, `https://arxiv.org/abs/1108.6264` (2011).
5. A. W. Harrow, B. Recht, and I. L. Chuang, *Efficient discrete approximations of quantum gates*, J. Math. Phys. 43, 4445 (2002).
6. C. M. Dawson and M. A. Nielsen, *The Solovay–Kitaev algorithm*, `https://arxiv.org/abs/quant-ph/0505030` (2005).
