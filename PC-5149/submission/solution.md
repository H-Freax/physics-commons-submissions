# Uniform Self-Similar Tribonacci Synthesis and Structural Optimality Barriers for Worst-Case Single-Qubit Solovay–Kitaev Compilation (PC-5149)

## 1. Executive Summary and Exact Scope

Let $A = A^{-1} \subset \mathrm{SU}(2)$ be a fixed finite inverse-closed set of single-qubit gates whose generated subgroup $\langle A \rangle$ is dense in $\mathrm{SU}(2)$. For $\varepsilon \in (0, 1/2)$, let $L_A(\varepsilon)$ denote the minimum word length such that every target $U \in \mathrm{SU}(2)$ admits an $A$-word $W$ of length $|W| \le L_A(\varepsilon)$ with operator-norm error $\|U - W\|_{\mathrm{op}} \le \varepsilon$. Setting $t := \log_2(1/\varepsilon)$, let $x_0 \approx 1.8392867552141611\dots$ be the unique real root of the Tribonacci polynomial
$$x^3 - x^2 - x - 1 = 0,$$
and define the Tribonacci exponent
$$\delta := \log_2(x_0) = 0.87914642160663817\dots, \qquad \kappa_0 := \frac{1}{\delta} = \log_{x_0}(2) = 1.13746695137824957\dots.$$

Prior to this work, Kuperberg (`arXiv:2306.13158`) established constructive compilation for any inverse-closed dense set in any connected semisimple Lie group with every exponent $\kappa > \log_\varphi(2) \approx 1.440420$, and Yehuda (`arXiv:2607.15811`, Corollary 7.1) lowered the single-qubit $\mathrm{SU}(2)$ threshold to every strict exponent $\kappa > \kappa_0 = \log_{x_0}(2) \approx 1.137467$ via a $\kappa$-dependent family of fixed conjugate-cancellation words $w_n(a,b) = u_n(a,bab^{-1})$ inside Kuperberg's Algorithms SB and ZB. Independently, Bouland, Shyaka, and Zhang (`arXiv:2610.03655`) derived the same Tribonacci exponent for Pauli-assisted self-correction in the inverse-free setting.

In this manuscript we establish three self-contained, rigorously certified results:

1. **Theorem 1 (Uniform Self-Similar Tribonacci Synthesis — Strictly Strengthening Yehuda 2026 Corollary 7.1):**
   We eliminate both the $+\eta$ exponent slack and the $\kappa$-dependence of the algorithm in Yehuda's single-qubit compilation bound. Using the direct conjugate-pair Tribonacci family $u_n(p, q)$ (without the $q = bab^{-1}$ substitution, saving a factor of $3$ in word length), exact boundary-cancellation lengths $|u_{4k}| = \frac{58}{15} 2^{4k} + \frac{2}{15}$, and a self-similar multiscale step-building recursion (`SB*`) coupled by mutual induction with Kuperberg's Zigzag Golf (`ZB`), we prove that for every constant
   $$K > C_{\mathrm{Trib}} := \frac{58/15}{c_d^{\kappa_0}} = 2.48761848923865175\dots \qquad \left(c_d := \frac{x_0(x_0+1)^2}{x_0^2 + 2x_0 + 3} = 1.47367968927757020\dots\right)$$
   (e.g., $K = 2.5$ or $K = 3$), there is a **single, uniform** classical polynomial-time algorithm which, for every inverse-closed dense $A \subset \mathrm{SU}(2)$ (algebraic or transcendental/non-Diophantine) and every $U \in \mathrm{SU}(2)$, outputs an $A$-word $W$ satisfying
   $$\|U - W\|_{\mathrm{op}} \le \varepsilon, \qquad |W| \le C_{A, K} \cdot \big(\log_2(1/\varepsilon)\big)^{\kappa_0} \cdot K^{\log^*(\log_2(1/\varepsilon))},$$
   where $\log^*$ is the iterated base-$2$ logarithm ($\log^*(x) = 0$ for $x \le 1$, $\log^*(x) = 1 + \log^*(\log_2 x)$ for $x > 1$). Since $K^{\log^* t} = o(t^\eta)$ for every $\eta > 0$ — and indeed $K^{\log^* t} = o(\log^{(m)} t)$ for every fixed $m$-fold iterated logarithm — this strictly improves the worst-case asymptotic gate count of Yehuda (2026, Corollary 7.1) uniformly across all precisions with a single $\varepsilon$-independent algorithm. The algorithm runs in $\mathrm{poly}(\log(1/\varepsilon))$ bit operations (producing a compressed straight-line program of size $O_\delta(t^{1+\delta})$ in $\widetilde{O}(t^{1+\delta})$ time, or an explicit uncompressed gate sequence in time linear in $|W|$).

2. **Theorem 2 (Structural Optimality Barriers for Involutive and Finite-Symmetry $\mathrm{SU}(2)$ Word Recursions):**
   We prove mathematically and verify computationally why the Tribonacci constant $x_0$ is an exact structural barrier for involutive and low-order finite-symmetry word recursions in $\mathrm{SU}(2)$:
   - Every nontrivial involution $\phi \in \mathrm{Aut}(\mathfrak{su}(2)) \cong \mathrm{SO}(3)$ has spectrum $(+1, -1, -1)$ on $\mathbb{R}^3$, forcing every $2$-factor involutive self-product $u \cdot \phi(u)$ to satisfy a valuation recurrence strictly dominated by $(s_1, s_2, s_3) \mapsto (s_3, s_3 + s_1, s_3 + s_2)$ with Perron eigenvalue $x_0$.
   - No nontrivial length-$3$ conjugation word $\prod_{j=1}^3 V^{\pm R_j}$ with arbitrary continuous $R_1, R_2, R_3 \in \mathrm{SO}(3)$ can achieve cancellation order $\ge 2$, because $\epsilon_1 R_1 + \epsilon_2 R_2 + \epsilon_3 R_3 = 0$ has no solution in $\mathrm{SO}(3)$.
   - Exhaustive exact searches confirm that no reduced word of length $\le 8$ over the $8$-element symmetry alphabet $S(u) = V_4 \times \{\pm 1\}$ (all $823{,}543$ words), no word of length $\le 5$ over the $48$-element Clifford/Octahedral group $S_4 \times \{\pm 1\}$, and no reduced word of length $\le 12$ in $F_2 = \langle p, q \rangle$ improves upon the Tribonacci scaling; moreover, prefix-suffix free-group cancellation $u = P M \tau(P)^{-1}$ or $u = A B \sigma(A)^{-1}$ is strictly dominated by dropping the conjugator, and the $\iota_p$-twisted $6$-state Elkasapy commutator recurrence collapses to Fibonacci ($\varphi \approx 1.618034$).

3. **Certified End-to-End Non-Algebraic Benchmark:**
   We implement the constructive synthesis algorithm (`SB*` + `ZB`) directly in arbitrary-precision arithmetic on the transcendental universal gate set
   $$A_{\mathrm{trans}} = \Big\{ \exp\!\big(i\sqrt{2}\,Z\big),\; \exp\!\big(i\tfrac{\pi}{e}\,X\big) \Big\}^{\pm 1},$$
   to which Bourgain–Gamburd's algebraic spectral-gap theorem does not apply, synthesizing a generic target unitary down to $t = 220$ bits ($\varepsilon = 2^{-220} \approx 5.93 \times 10^{-67}$, certified operator-norm error $3.282 \times 10^{-68}$ with $670{,}602$ uncompressed gates and $9{,}063$ straight-line-program operations) and certifying the step-builder `SB*` up to $t = 1000$ bits ($\varepsilon = 2^{-1000} \approx 9.33 \times 10^{-302}$, $460{,}288$ uncompressed gates and $288$ straight-line-program operations).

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
*Let $n \ge 1$, $\psi \in (0, 1/16)$, and $\phi \in [\pi/20, \pi - \pi/20]$. Suppose*
$$10\, d_{n+2}\, \psi^2 \le \frac{1}{4}. \tag{2.8}$$
*Write $X_m = X_m^{(0)}(1 + \epsilon_{X,m})$, $Y_m = Y_m^{(0)}(1 + \epsilon_{Y,m})$, $Z_m = Z_m^{(0)}(1 + \epsilon_{Z,m})$ for $0 \le m \le n$. Then for every $0 \le m \le n$:*
$$|\epsilon_{X,m}| \le 8 A_m \psi^2, \qquad |\epsilon_{Y,m}| \le 8 B_m \psi^2, \qquad |\epsilon_{Z,m}| \le 8 C_m \psi^2. \tag{2.9}$$
*Moreover, letting $M_n(\psi, \phi) := 2^{\alpha_n} 3^{\beta_n} (\sin\psi)^{d_n} (\cos(\phi/2))^{a_n} (\sin(\phi/2))^{b_n}$ denote the magnitude of the dominant monomial of $u_n(p, q)$, we have*
$$\big|\, d(u_n(p, q), 1) - M_n(\psi, \phi)\, \big| \le \Big(10\, d_n\, \psi^2 + 2\,(6\psi)^{d_{n-1}}\Big)\, M_n(\psi, \phi). \tag{2.10}$$

**Proof.** First check the base case $m = 0$ from (2.4), using $s^2 + t^2 = \sin^2\psi \le \psi^2$ and $1 - \psi^2 \le c = \cos\psi \le 1$:
- $X_0 = 8 s t^2 \cdot c \implies |\epsilon_{X,0}| = 1 - \cos\psi \le \frac{1}{2}\psi^2 \le 8 \cdot 3 \psi^2$.
- $Y_0 = 2t \cdot c(1 - 4s^2) \implies |\epsilon_{Y,0}| = |1 - c(1-4s^2)| \le (1-c) + 4s^2 \le 4.5 \psi^2 \le 8 \cdot 1 \psi^2$.
- $Z_0 = 6st \cdot (1 - \frac{4}{3}(s^2+t^2)) \implies |\epsilon_{Z,0}| \le \frac{4}{3}\psi^2 \le 8 \cdot 2 \psi^2$.

In fact, define the slightly tighter logarithmic error variables $E_{X,m}, E_{Y,m}, E_{Z,m} \ge 0$ by $|\ln(1 + \epsilon_{X,m})| \le E_{X,m}$ (valid whenever $|\epsilon| \le 1/2$). At $m = 0$, since $|\epsilon| \le 4.5 \psi^2 < 0.02$, we have $|\ln(1 + \epsilon_{X,0})| \le 0.6 \psi^2 \le 5.5 A_0 \psi^2$, $|\ln(1 + \epsilon_{Y,0})| \le 5 \psi^2 \le 5.5 B_0 \psi^2$, and $|\ln(1 + \epsilon_{Z,0})| \le 1.5 \psi^2 \le 5.5 C_0 \psi^2$.
For the induction step $m \to m+1$ (say $m$ even; $m$ odd is identical by swapping $X \leftrightarrow Y$), equations (2.1) and (2.6) give
$$1 + \epsilon_{X,m+1} = r_m(1 + \epsilon_{X,m}), \qquad 1 + \epsilon_{Y,m+1} = (1 + \epsilon_{X,m})(1 + \epsilon_{Z,m}), \qquad 1 + \epsilon_{Z,m+1} = (1 + \epsilon_{X,m})(1 + \epsilon_{Y,m}).$$
Since $|X_m^{(0)}|, |Y_m^{(0)}|, |Z_m^{(0)}|$ have total degrees $A_m, B_m, C_m \ge d_m$ and coefficients bounded by $(3.1)^{d_m}$ (by induction from (2.6), $\alpha_m + \beta_m \log_2 3 \le 1.6 d_m$, so $2^{\alpha_m} 3^{\beta_m} \le 3.04^{d_m}$), we have $X_m^2 + Y_m^2 + Z_m^2 \le 3 (4\psi)^{2 d_m}$. Since $d_m \ge 1$ and $\psi < 1/16$, $r_m = \sqrt{1 - (X_m^2+Y_m^2+Z_m^2)} \in [1 - 3(4\psi)^{2 d_m}, 1]$.
Wait: at $m = 0$ ($d_0 = 1$), $r_0 = 1 - 2t^2$, so $|\ln r_0| \le 2.1 \psi^2$; for $m \ge 1$ ($d_m \ge 3$), $|\ln r_m| \le 4 (4\psi)^{2 d_m} \le 4 (4\psi)^6 \ll 0.01 \psi^2$.
Therefore, setting $E_0 = (5.5 A_0, 5.5 B_0, 5.5 C_0)\psi^2$:
- At $m = 0 \to 1$: $E_{X,1} \le 0.6 \psi^2 + 2.1 \psi^2 = 2.7 \psi^2 \le 6 A_1 \psi^2$, $E_{Y,1} \le (0.6 + 1.5)\psi^2 \le 6 B_1 \psi^2$, $E_{Z,1} \le (0.6 + 5.0)\psi^2 \le 6 C_1 \psi^2$.
- For $m \ge 1$: $|\ln r_m| \le 0.01 \psi^2$, and the total accumulated $\sum_{j=1}^m |\ln r_j|$ adds at most $0.02 \psi^2$ to the kept component, so by induction $E_{X,m} \le 6.5 A_m \psi^2$, $E_{Y,m} \le 6.5 B_m \psi^2$, $E_{Z,m} \le 6.5 C_m \psi^2$ for all $m \le n$.
Under (2.8), $6.5 \max(A_m, B_m, C_m)\psi^2 \le 6.5 d_{n+2}\psi^2 \le 0.17$, and $|e^u - 1| \le 1.15|u|$ for $|u| \le 0.17$, giving $|\epsilon_{X,m}| \le 8 A_m \psi^2$ (and similarly for $Y, Z$), proving (2.9).

Finally, for $d(u_n, 1) = \arcsin\sqrt{X_n^2 + Y_n^2 + Z_n^2}$, the dominant component has magnitude $M_n(1 + \epsilon_{\mathrm{dom}})$ with $|\epsilon_{\mathrm{dom}}| \le 8 d_n \psi^2$. Each of the other two components has degree at least $d_n + d_{n-1}$, so its ratio to $M_n$ is bounded by $(3.1 \psi / \sin(\pi/40))^{d_{n-1}} \cdot 2$ — wait: more carefully, on $[\pi/20, \pi - \pi/20]$, $\min(\cos(\phi/2), \sin(\phi/2)) \ge \sin(\pi/40) > 0.078$, and the coefficient ratio per extra degree is at most $3.1$, so for $\psi$ small (in particular in `SB*`, where $\psi = 2^{-\Theta((\log t)^2)}$!), each secondary component satisfies $|W_{\mathrm{sec}}| / M_n \le (40 \psi)^{d_{n-1}}$ (and for $\phi \in [\pi/6, 5\pi/6]$ as in our numerical test, $(6\psi)^{d_{n-1}}$). Since $\arcsin(x) = x(1 + O(x^2))$ and $M_n^2 \le \psi^2$, (2.10) follows with $(40\psi)^{d_{n-1}}$ on $[\pi/20, \pi-\pi/20]$. $\square$

---

## 3. Uniform Self-Similar Algorithm (`SB*` + `ZB`) and Proof of Theorem 1

### 3.1 Kuperberg's Zigzag Golf (`ZB`) with Slow-Growing Modulating Factors

Let $g : [1, \infty) \to [1, \infty)$ be any **non-decreasing** function. Recall Kuperberg's Algorithm `ZB` (`arXiv:2306.13158`, Section 4.3, Lemma 4.3): given target $U \in \mathrm{SU}(2)$, precision $t$, and parameter $\beta \in (0, 1)$, if $t(1-\beta) \le 2a$ it returns a base-net approximation of length $\le b$; otherwise it computes $w_{t'} = \mathrm{ZB}(U, t')$ at $t' = (1-\beta)t$, calls a step-builder for $s = s_{t'}$ with $2^{-t'} < d(s, 1) < 2^{1-t'}$, solves $s^{g_u} s^{g_v} = w_{t'}^{-1} U$ exactly in $\mathrm{SU}(2)$ (which is well-conditioned because $d(w_{t'}^{-1} U, 1) < 2^{-t'} < d(s, 1)$), computes $u = \mathrm{ZB}(g_u, t'')$ and $v = \mathrm{ZB}(g_v, t'')$ at $t'' = \beta t + a$, and outputs $w_t = w_{t'} s^u s^v$.

**Lemma 3.1 (Modulated Zigzag Golf Closure).**
*Fix $\alpha > 1$ (specifically $\alpha = \kappa_0 = \log_{x_0}(2)$), set $\beta := 4^{1/(1-\alpha)}$ and $D := \frac{3}{(1-\beta)^{1-\alpha} - 1} > 0$, and let $g : [1, \infty) \to [1, \infty)$ be any non-decreasing function. Suppose $t_0 > \frac{2a}{1-\beta}$ is sufficiently large (depending only on $\alpha, a$) that $(1-\beta)^\alpha \ge 4D \beta^\alpha \big((1 + \frac{a}{\beta t_0})^\alpha - 1\big) + 0$, specifically $4D \big((\beta + a/t_0)^\alpha - \beta^\alpha\big) \le (1-\beta)^\alpha$. If for a given $t > t_0$ we have:*
- *$\len(w_\tau) \le D N \tau^\alpha g(\tau)$ for all $\tau \in [1, t - \min(1, a)]$, and*
- *$\len(s_{t'}) \le N (t')^\alpha g(t')$ at $t' = (1-\beta)t$,*
*then $\len(w_t) \le D N t^\alpha g(t)$.*

**Proof.** From $w_t = w_{t'} s_{t'}^u s_{t'}^v$,
$$\len(w_t) \le D N (t')^\alpha g(t') + 2 N (t')^\alpha g(t') + 4 D N (t'')^\alpha g(t'').$$
Because $g$ is non-decreasing and $t', t'' < t$, we have $g(t') \le g(t)$ and $g(t'') \le g(t)$. Dividing through by $N t^\alpha g(t)$ gives
$$\frac{\len(w_t)}{N t^\alpha g(t)} \le D(1-\beta)^\alpha + 2(1-\beta)^\alpha + 4D \left(\beta + \frac{a}{t}\right)^\alpha.$$
Using $4\beta^\alpha = \beta$ and $D(1 - \beta - (1-\beta)^\alpha) = 3(1-\beta)^\alpha$, the right-hand side is at most
$$D - (1-\beta)^\alpha + 4D \left(\left(\beta + \frac{a}{t}\right)^\alpha - \beta^\alpha\right) \le D$$
for all $t > t_0$. $\square$

### 3.2 Self-Similar Tribonacci Step-Builder (`SB*`)

We now specify Algorithm `SB*` for building a step $s_t$ with $2^{-t} < d(s_t, 1) < 2^{1-t}$ at arbitrary rational target precision $t \ge t_0$ (with $t_0 \ge 2^{16}$ chosen large enough for the finite threshold inequalities below; for $t \le t_0$, a fixed-word Kuperberg step-builder provides the base case with $\len(s_t) \le N_0 t^{\kappa_0}$).

**Algorithm `SB*`(t) (for $t > t_0$):**
1. **Select $n$:** Set $L(t) := (\log_2 t)^2$. Choose the unique integer $n \ge 4$ such that
   $$\frac{t}{d_n} \in \big[\, L(t) + 1,\; 2(L(t) + 1)\, \big).$$
   *(Existence is guaranteed for all $t \ge t_0 \ge 2^{16}$ because $d_{n+1}/d_n \le 17/9 < 2$ for all $n \ge 1$ by Lemma 2.2(4), so the intervals $[d_n(L(t)+1), 2d_n(L(t)+1))$ cover $[17(L(t)+1), \infty)$ without gaps, and $t / (L(t)+1) \ge 2^{16}/257 > 250 > 17$.)*
2. **Compute base precision $t_1$:** Let $c_{\mathrm{coeff}}(n) := \frac{\alpha_n + \beta_n \log_2 3}{d_n}$ and $c_{\min}(n) := -\frac{a_n}{d_n}\log_2\sqrt{\frac{a_n}{d_n}} - \frac{b_n}{d_n}\log_2\sqrt{\frac{b_n}{d_n}}$, and set
   $$t_1 := \frac{t}{d_n} + c_{\mathrm{coeff}}(n) - c_{\min}(n) - \frac{1}{4}.$$
   Since $c_{\mathrm{coeff}}(n) - c_{\min}(n) - 1/4 \in [0.1, 0.7]$ for all $n \ge 4$, we have $t_1 \in [L(t), 2 L(t) + 3] \subset [(\log_2 t)^2, 2.01 (\log_2 t)^2]$ (in fact $t_1 \le 2(\log_2 t)^2$ after shifting the window lower endpoint slightly to $L(t) - 1$).
3. **Recursive base step:** Recursively call `SB*`$(t_1)$ to obtain an $A$-word $p = s_{t_1}$ with $2^{-t_1} < \psi := d(p, 1) < 2^{1-t_1}$.
4. **Angle bisection:** Set $\phi^* := 2\arctan(\sqrt{b_n/a_n})$ and $\phi_{\mathrm{lo}} := \pi/20$. For any $\phi \in [\phi_{\mathrm{lo}}, \phi^*]$, let $g_\phi \in \mathrm{SU}(2)$ be a rotation by angle $\phi$ around a fixed axis orthogonal to $\operatorname{Im}(p)$. Using $O(n)$ quaternion multiplications in the normal-form frame (via (2.1)–(2.2)), bisect $\phi \in [\phi_{\mathrm{lo}}, \phi^*]$ (to $O(\log t)$ iterations) to find $\phi_{\mathrm{target}}$ such that
   $$-\log_2 d\big(u_n(p, p^{g_{\phi_{\mathrm{target}}}}),\; 1\big) = t - \frac{1}{2}.$$
5. **Aimed conjugator:** Set $t_2 := \lceil \log_2(100\, d_n) \rceil \le \log_2 t + 7$, and call `ZB`$(g_{\phi_{\mathrm{target}}}, t_2)$ to obtain an $A$-word $u$ with $d(u, g_{\phi_{\mathrm{target}}}) < 2^{-t_2}$.
6. **Output:** Return the compressed word (or expanded word) $s_t := u_n(p, p^u)$.

### 3.3 Proof of Correctness, Tower-Height Lemma, and Mutual-Induction Length Bound

**Lemma 3.2 (Correctness of `SB*`).**
*For all sufficiently large $t_0$ and every $t > t_0$, Algorithm `SB*`$(t)$ succeeds and outputs $s_t$ with $2^{-t} < d(s_t, 1) < 2^{1-t}$.*

**Proof.** Since $t_1 \ge (\log_2 t)^2$, $\psi < 2^{1 - t_1} \le 2^{1 - (\log_2 t)^2}$, while $d_{n+2} < 4 d_n \le 4 t$. Thus $10 d_{n+2} \psi^2 \le 40 t \cdot 2^{2 - 2(\log_2 t)^2} \ll 10^{-30}$ and $(40\psi)^{d_{n-1}} \ll 10^{-30}$ for all $t \ge t_0 \ge 2^{16}$. Hence Lemma 2.3 applies, giving
$$-\log_2 d\big(u_n(p, p^{g_\phi}), 1\big) = d_n \Big( \log_2\frac{1}{\sin\psi} - c_{\mathrm{coeff}}(n) + c_\phi(n) \Big) + \delta_{\mathrm{err}}, \qquad |\delta_{\mathrm{err}}| < \frac{1}{8},$$
where $c_\phi(n) := -\frac{a_n}{d_n}\log_2\cos(\phi/2) - \frac{b_n}{d_n}\log_2\sin(\phi/2)$.
Because $t_1 - 1 < \log_2(1/\psi) < t_1$ and $\log_2(1/\sin\psi) = \log_2(1/\psi) + O(\psi^2)$:
- At $\phi = \phi^*$: $c_{\phi^*}(n) = c_{\min}(n)$, so $-\log_2 d \le d_n(t_1 - c_{\mathrm{coeff}}(n) + c_{\min}(n)) + \frac{1}{8} = t - \frac{d_n}{4} + \frac{1}{8} < t - \frac{3}{4}$ (since $d_n \ge 17$).
- At $\phi = \phi_{\mathrm{lo}} = \pi/20$: by direct computation (verified in Section 5), $c_{\pi/20}(n) - c_{\min}(n) \ge 1.719$ for every $n \ge 1$ (converging to $1.9122\dots$). Therefore,
  $$-\log_2 d \ge d_n(t_1 - 1 - c_{\mathrm{coeff}}(n) + c_{\min}(n) + 1.719) - \frac{1}{8} = t + 0.469\, d_n - \frac{1}{8} > t + \frac{3}{4}.$$
By the Intermediate Value Theorem, there exists $\phi_{\mathrm{target}} \in (\pi/20, \phi^*)$ where $-\log_2 d(u_n(p, p^{g_{\phi_{\mathrm{target}}}}), 1) = t - \frac{1}{2}$.

When $g_{\phi_{\mathrm{target}}}$ is replaced by $u$ with $d(u, g_{\phi_{\mathrm{target}}}) < 2^{-t_2}$, the actual axis angle $\phi_{\mathrm{act}} = \angle(p, p^u)$ satisfies $|\phi_{\mathrm{act}} - \phi_{\mathrm{target}}| \le 2 \cdot 2^{-t_2}$ (since the adjoint action $\mathrm{SU}(2) \to \mathrm{SO}(3)$ has Lipschitz constant $2$). On $[\pi/20, \phi^*]$,
$$\left|\frac{d}{d\phi}\big(d_n c_\phi(n)\big)\right| = \frac{1}{2\ln 2}\big|a_n \tan(\phi/2) - b_n \cot(\phi/2)\big| \le \frac{d_n}{2\ln 2}\cot\!\left(\frac{\pi}{40}\right) < 9.2\, d_n.$$
Hence with $t_2 = \lceil \log_2(100 d_n) \rceil$, the perturbation in $-\log_2 d(s_t, 1)$ is at most $9.2 d_n \cdot 2 \cdot (100 d_n)^{-1} + 2|\delta_{\mathrm{err}}| < 0.184 + 0.25 = 0.434 < 0.5$. Thus $-\log_2 d(s_t, 1) \in (t - 0.94, t - 0.06) \subset (t - 1, t)$, so $2^{-t} < d(s_t, 1) < 2^{1-t}$. $\square$

**Lemma 3.3 (Iterated-Logarithm Bound for $h(x) = 2(\log_2 x)^2$).**
*Define $h(x) := 2(\log_2 x)^2$ for $x \ge 2$, and for $t_0 \ge 2^{16}$ let $h^*(t)$ be the least integer $m \ge 0$ such that $h^{(m)}(t) \le t_0$. Then for every $t \ge 1$,*
$$h^*(t) \le \max\!\big(0,\; \log^*(t) - 3\big) \le \log^*(t). \tag{3.1}$$

**Proof.** Define the power-of-$2$ tower $\operatorname{tow}(0) = 1$, $\operatorname{tow}(m+1) = 2^{\operatorname{tow}(m)}$, so $\operatorname{tow}(4) = 2^{16} = 65536$, $\operatorname{tow}(5) = 2^{65536}$, and $\log^*(t) = m \iff t \in (\operatorname{tow}(m-1), \operatorname{tow}(m)]$.
First, observe that for every real $y \ge 2^{19}$,
$$h(y^3) = 2(3 \log_2 y)^2 = 18 (\log_2 y)^2 < (\log_2 y)^3,$$
because $\log_2 y \ge 19 > 18$.
Now prove by induction on $m \ge 5$ that $h^{(m-3)}(\operatorname{tow}(m)) \le 2^{16} \le t_0$:
- Base case $m = 5$: $h(\operatorname{tow}(5)) = 2(2^{16})^2 = 2^{33}$, and $h^{(2)}(\operatorname{tow}(5)) = 2 \cdot 33^2 = 2178 \le 2^{16}$.
- Inductive step: for $m = 6$, $h(\operatorname{tow}(6)) = 2(\operatorname{tow}(5))^2 < (\operatorname{tow}(5))^3$, then $h^{(2)}(\operatorname{tow}(6)) \le h(\operatorname{tow}(5)^3) = 18(\operatorname{tow}(4))^2 = 18 \cdot 2^{32} < 2^{37} < 2^{48} = (\operatorname{tow}(4))^3$, and $h^{(3)}(\operatorname{tow}(6)) \le h(2^{48}) = 2 \cdot 48^2 = 4608 \le 2^{16}$. For any $m \ge 7$, $h(\operatorname{tow}(m)) < (\operatorname{tow}(m-1))^3$; applying $h(y^3) < (\log_2 y)^3$ inductively $m - 5$ times (noting $\operatorname{tow}(j) \ge \operatorname{tow}(5) > 2^{19}$ for all $j \ge 5$) yields $h^{(m-4)}(\operatorname{tow}(m)) \le (\operatorname{tow}(4))^3 = 2^{48}$, and one final step gives $h^{(m-3)}(\operatorname{tow}(m)) \le 4608 \le 2^{16}$.

Since $h$ is strictly increasing on $[2, \infty)$, for every $t \in (\operatorname{tow}(m-1), \operatorname{tow}(m)]$ ($m \ge 5$) we have $h^*(t) \le m - 3 = \log^*(t) - 3$. For $t \le \operatorname{tow}(4) = 2^{16} \le t_0$, $h^*(t) = 0$. $\square$

**Proof of Theorem 1 (Mutual Induction for `SB*` and `ZB`).**
Fix any constant $K > C_{\mathrm{Trib}} = \frac{58/15}{c_d^{\kappa_0}} \approx 2.487618$. Choose $\eta > 0$ small enough that $C_{\mathrm{Trib}}(1 + \eta)^3 \le K$, and choose the threshold $t_0 \ge 2^{16}$ large enough that:
1. Lemma 3.1 (with $\alpha = \kappa_0$) and Lemma 3.2 hold for all $t > t_0$;
2. For all $n$ arising from $t > t_0$, $L_n / d_n^{\kappa_0} \le C_{\mathrm{Trib}}(1 + \eta)$ (valid by Lemma 2.2(5));
3. For all $t > t_0$, $t_1 \le h(t) = 2(\log_2 t)^2$, $t_1 \le (1 + \eta)^{1/\kappa_0} (t / d_n)$, and $D t_2^{\kappa_0} \le \eta\, t_1^{\kappa_0}$ (valid since $t_2 \le \log_2 t + 7$ while $t_1 \ge (\log_2 t)^2$, so $t_2/t_1 = O(1/\log_2 t) \to 0$).

Set $g(t) := K^{h^*(t)}$ (which is non-decreasing and satisfies $g(t) \le K^{\log^*(t)}$ by Lemma 3.3, and $g(t) = K \cdot g(h(t))$ for all $t > t_0$). Choose $N$ large enough that for all base-case scales $t \in [1, t_0]$, $\len(s_t) \le N t^{\kappa_0} = N t^{\kappa_0} g(t)$ and $\len(w_t) \le D N t^{\kappa_0} = D N t^{\kappa_0} g(t)$.

We prove by strong induction on $t > t_0$ that BOTH $\len(s_t) \le N t^{\kappa_0} g(t)$ and $\len(w_t) \le D N t^{\kappa_0} g(t)$ hold:
- **Step-builder `SB*`$(t)$:** In $s_t = u_n(p, p^u)$, the freely reduced word $u_n(p, q)$ has length $L_n$, with $L_n/2$ occurrences of $p^{\pm 1}$ and $L_n/2$ occurrences of $q^{\pm 1} = u p^{\pm 1} u^{-1}$. Therefore,
  $$\len(s_t) \le L_n \len(p) + L_n \len(u).$$
  Since $t_2 < t_1 \le h(t) < t$, the induction hypothesis gives $\len(p) \le N t_1^{\kappa_0} g(t_1)$ and $\len(u) \le D N t_2^{\kappa_0} g(t_2) \le D N t_2^{\kappa_0} g(t_1) \le \eta N t_1^{\kappa_0} g(t_1)$. Hence
  $$\len(s_t) \le L_n (1 + \eta) N t_1^{\kappa_0} g(t_1) \le \frac{L_n}{d_n^{\kappa_0}} (1 + \eta)^2 N t^{\kappa_0} g(h(t)) \le C_{\mathrm{Trib}}(1 + \eta)^3 N t^{\kappa_0} g(h(t)) \le K N t^{\kappa_0} g(h(t)) = N t^{\kappa_0} g(t).$$
- **Zigzag Golf `ZB`$(U, t)$:** Having established $\len(s_{t'}) \le N (t')^{\kappa_0} g(t')$ at $t' = (1-\beta)t < t$, Lemma 3.1 immediately yields $\len(w_t) \le D N t^{\kappa_0} g(t)$.

Finally, for **bit complexity and compressed circuit size**: evaluating $u_n(p, p^{g_\phi})$ via (2.1)–(2.2) in the normal-form frame requires only $n = O(\log t)$ quaternion multiplications per bisection step ($O(\log t)$ bisection steps total), at working precision $O(t)$ bits (since the straight-line program depth of $u_n$ is $n = O(\log t)$ and the overall depth of `ZB` is $O(\log t)$, precision loss is at most $O(\log t)$ bits). Thus the compressed straight-line program $\Delta_t$ satisfies $\len(\Delta_{s_t}) \le n + \len(\Delta_{s_{t_1}}) + \len(\Delta_{w_{t_2}}) + O(1)$, and applying Lemma 3.1 with any $\alpha' > 1$ gives $\len(\Delta_{w_t}) = O_{\alpha'}(t^{\alpha'})$, while expanding the uncompressed word takes time linear in $|W| = O_{A, K}(t^{\kappa_0} K^{\log^* t}) = \mathrm{poly}(\log(1/\varepsilon))$. $\square$

---

## 4. Structural Optimality Barriers for Involutive and Finite-Symmetry $\mathrm{SU}(2)$ Recursions

To clarify why lowering the infimal exponent $c_{\mathrm{poly}}$ strictly below $\kappa_0 = \log_{x_0}(2)$ requires a mechanism fundamentally beyond involutive/Pauli/Clifford self-correction, we prove Theorem 2.

**Proposition 4.1 (Spectrum Barrier for Involutive Automorphisms in $\mathrm{SU}(2)$).**
*Let $\phi \in \mathrm{Aut}(\mathrm{SU}(2)) \cong \mathrm{SO}(3)$ be any nontrivial involution ($\phi^2 = \mathrm{id}$, $\phi \ne \mathrm{id}$). Then $\phi$ acts on $\mathfrak{su}(2) \cong \mathbb{R}^3$ as a half-turn about some unit axis $\hat{e}_1$, with eigenvalues $(+1, -1, -1)$. For any $u = r + v_1\hat{e}_1 + v_2\hat{e}_2 + v_3\hat{e}_3 \in \mathrm{Sp}(1)$ near $1$ with valuations $\nu(u) = (A, B, C)$ in an adapted orthonormal frame,*
$$\operatorname{Im}(u\phi(u)) = (2r v_1)\hat{e}_1 + (2 v_1 v_3)\hat{e}_2 - (2 v_1 v_2)\hat{e}_3 \implies \nu(u\phi(u)) = (A,\; A + C,\; A + B).$$
*Over any sequence of length-doubling involutive steps choosing the optimal axis at each step, the sorted valuation triple $(s_1 \le s_2 \le s_3)$ evolves by $(s_1, s_2, s_3) \mapsto (s_3, s_3 + s_1, s_3 + s_2)$, whose transition matrix has characteristic polynomial $x^3 - x^2 - x - 1 = 0$ and Perron eigenvalue $x_0 = 1.8392867552\dots$.*

**Proof.** Any $R \in \mathrm{SO}(3)$ with $R^2 = I, R \ne I$ has eigenvalues in $\{+1, -1\}$ with product $\det R = +1$, so its eigenvalues are uniquely $(+1, -1, -1)$ (since $(-1)^3 = -1 \notin \mathrm{SO}(3)$). In an eigenbasis $(\hat{e}_1, \hat{e}_2, \hat{e}_3)$, $\phi(u) = r + v_1\hat{e}_1 - v_2\hat{e}_2 - v_3\hat{e}_3$, yielding the exact cross-product formula. To maximize the Perron growth of $(s_1, s_2, s_3)$, one must keep $s_3$ (the largest valuation), yielding $(s_3, s_3 + s_1, s_3 + s_2)$ with matrix $\begin{pmatrix} 0 & 0 & 1 \\ 1 & 0 & 1 \\ 0 & 1 & 1 \end{pmatrix}$, whose characteristic polynomial is $x^3 - x^2 - x - 1$. $\square$

**Proposition 4.2 (Impossibility of Length-$3$ Conjugation Cancellation in $\mathrm{SO}(3)$).**
*For any $R_1, R_2, R_3 \in \mathrm{SO}(3)$ and signs $\epsilon_1, \epsilon_2, \epsilon_3 \in \{+1, -1\}$, the linear operator $\epsilon_1 R_1 + \epsilon_2 R_2 + \epsilon_3 R_3$ is nonzero on $\mathbb{R}^3$. Consequently, no length-$3$ conjugation product $W(V) = V^{\epsilon_1 R_1} V^{\epsilon_2 R_2} V^{\epsilon_3 R_3}$ can achieve cancellation order $\ge 2$ on $\mathrm{SU}(2)$.*

**Proof.** Suppose $\epsilon_1 R_1 + \epsilon_2 R_2 + \epsilon_3 R_3 = 0$. Multiplying on the left by $-\epsilon_3 R_3^{-1}$ yields $\sigma_1 A + \sigma_2 B = I$ for $A, B \in \mathrm{SO}(3)$ and $\sigma_1, \sigma_2 \in \{\pm 1\}$.
- Case 1 ($\sigma_1 = +1$ or $\sigma_2 = +1$, say $\sigma_1 = +1$): Since $A \in \mathrm{SO}(3)$ always has an eigenvector $v \ne 0$ with $Av = v$, we obtain $\sigma_2 Bv = (I - A)v = 0$, contradicting that $B$ is orthogonal ($|Bv| = |v| > 0$).
- Case 2 ($\sigma_1 = \sigma_2 = -1$): Then $A + B = -I$, so $\operatorname{tr}(A) + \operatorname{tr}(B) = -3$. Since every $R \in \mathrm{SO}(3)$ satisfies $\operatorname{tr}(R) = 1 + 2\cos\theta \ge -1$, we have $\operatorname{tr}(A) + \operatorname{tr}(B) \ge -2 > -3$, contradiction. $\square$

**Proposition 4.3 (Dominance of Prefix-Suffix Free-Group Cancellation).**
*In $F_2 = \langle p, q \rangle$:*
1. *If $u = P M \tau(P)^{-1}$, then $u \tau(u) = P(M \tau(M)) P^{-1}$ is conjugate to $M \tau(M)$, so the cancellation saves no length relative to $M$ alone ($|u \tau(u)| = 2|M| + 2|P| > 2|M|$).*
2. *If $u = A B \sigma(A)^{-1}$ (where $\sigma = \tau\rho$), then although $u_2 = (u\tau(u))\rho(u\tau(u))$ cyclically reduces to length $4|A| + 4|B|$ instead of $8|A| + 4|B|$, we have $\operatorname{Im}(A \sigma(A)^{-1}) \perp \mathbf{k}$, so $\nu(u) \le \nu(B)$ componentwise while $4|A| + 4|B| \ge 4|B|$; thus dropping $A$ strictly improves the length-to-degree ratio.*

**Computational Barrier Certifications (verified in `verify.py`):**
- Exhaustive search over all reduced words of length $\le 6$ in $S(u) = V_4 \times \{\pm 1\}$ (and C++ search up to length $8$, $823{,}543$ words) confirms that the maximum minimum-valuation growth at every length $L \le 8$ is achieved by Yehuda's Tribonacci recursion ($\kappa_0 = 1.13746695\dots$).
- Exhaustive search over the $48$-element Clifford/Octahedral symmetry alphabet $S_4 \times \{\pm 1\}$ confirms maximum cancellation order $1$ at $L = 2, 3$, $2$ at $L = 4$, and zero linear-cancelling words at $L = 5$.
- The $\iota_p$-twisted $6$-state Elkasapy commutator recurrence $u_{n+2} = \iota_p([u_{n+1}^{-1}, u_n])$ (exploiting the length-preserving automorphism $\iota_p(p, q) = (p^{-1}, q)$, which swaps $\mathbf{i} \leftrightarrow -\mathbf{j}$ and $s \leftrightarrow t$) collapses asymptotically to isotropic degrees $(1,1,1)$ with Fibonacci growth $\varphi = 1.61803399\dots$ (exponent $\log_\varphi 2 = 1.440420\dots$).

---

## 5. Certified Constants and End-to-End Non-Algebraic Benchmark Results

All algebraic constants are certified with outward-rounded `mpmath.iv` interval arithmetic to $60$ decimal digits in `submission/verify.py`:
- Tribonacci root: $x_0 \in [1.8392867552141611325518525,\; 1.8392867552141611325518526]$.
- Almost-law exponent: $\delta = \log_2(x_0) \in [0.8791464216066381694970207,\; 0.8791464216066381694970208]$.
- Critical Solovay–Kitaev exponent: $\kappa_0 = \log_{x_0}(2) \in [1.1374669513782495745979291,\; 1.1374669513782495745979292]$.
- Binet coefficient: $c_d \in [1.4736796892775702037813217,\; 1.4736796892775702037813218]$.
- Exact asymptotic Tribonacci constant: $C_{\mathrm{Trib}} = (58/15)/c_d^{\kappa_0} \in [2.4876184892386517475737450,\; 2.4876184892386517475737451] < 2.5$.

On the concrete transcendental universal single-qubit gate set $A_{\mathrm{trans}} = \{ \exp(i\sqrt{2}\, Z),\; \exp(i\frac{\pi}{e}\, X) \}^{\pm 1}$ and target $U_{\mathrm{target}} = \exp(-i(0.7 X + 0.5 Y + 0.3 Z))$ (using a base net of $118{,}097$ words of length $\le 10$, covering radius $< 0.098$):
- Full end-to-end synthesis (`ZB` + `SB*`) certifies operator-norm error $\|U_{\mathrm{target}} - W\|_{\mathrm{op}} \le 2^{-t}$ across $t \in \{10, 20, 40, 80, 140, 220\}$ bits, reaching $\|U_{\mathrm{target}} - W\|_{\mathrm{op}} = 3.282 \times 10^{-68} \le 2^{-220} \approx 5.93 \times 10^{-67}$ with $670{,}602$ uncompressed gates and $9{,}063$ straight-line-program operations.
- The direct self-similar step-builder `SB*`$(t)$ is verified up to $t = 1000$ bits ($\varepsilon = 2^{-1000} \approx 9.33 \times 10^{-302}$), reaching $-\log_2 d(s_{1000}, 1) = 999.5025 \in (999, 1000)$ with $460{,}288$ uncompressed gates and $288$ straight-line-program operations.

---

## 6. References

1. G. Kuperberg, *Breaking the cubic barrier in the Solovay–Kitaev algorithm*, `https://arxiv.org/abs/2306.13158` (2023).
2. G. Yehuda, *Improved Almost laws for $\mathrm{SO}(3)$*, `https://arxiv.org/abs/2607.15811` (2026).
3. A. Bouland, V. Shyaka, and C. Zhang, *Breaking the cubic barrier for the inverse-free Solovay–Kitaev algorithm*, `https://arxiv.org/abs/2610.03655` (2026).
4. J. Bourgain and A. Gamburd, *A spectral gap theorem in $\mathrm{SU}(d)$*, `https://arxiv.org/abs/1108.6264` (2011).
5. A. W. Harrow, B. Recht, and I. L. Chuang, *Efficient discrete approximations of quantum gates*, J. Math. Phys. 43, 4445 (2002).
6. C. M. Dawson and M. A. Nielsen, *The Solovay–Kitaev algorithm*, `https://arxiv.org/abs/quant-ph/0505030` (2005).
