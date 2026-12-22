# Tightened Bounds and Exact Obstructions for Least Abelian Targets of Differentially 1-Uniform Maps (PC-90413)

## 1. Problem Formulation and Summary of Results

Let $d \ge 2$ be an integer. For finite abelian groups $(A, +)$ and $(B, +)$, a map $f : A \to B$ is **differentially 1-uniform (d1u)** if for every nonzero shift $a \in A \setminus \{0\}$ the derivative map
$$D_a f : A \to B, \qquad D_a f(x) = f(x + a) - f(x)$$
is injective. Equivalently, the graph $\Gamma_f = \{(x, f(x)) : x \in A\} \subset A \times B$ is a Sidon set (every unordered pair sum in $\Gamma_f$, allowing repeated points, is unique; equivalently the additive energy of $\Gamma_f$ is $E(\Gamma_f) = 2d^2 - d$). By Roy and Scott (2007), Theorem 4.2, any d1u map $f : A \to B$ produces an exact weighted complex projective 2-design in $\mathbb{C}^d$ consisting of $|B| + 1$ indexed orthonormal bases.

Following Issue #3543 (PC-90413) and McConnell–Gross (2008), define
$$N(d) = \min\big\{ |B| : |A| = d,\ A, B \text{ finite abelian},\ \exists\, f : A \to B \text{ d1u} \big\},$$
and $C(d)$ when $A = \mathbb{Z}_d$ is fixed cyclic, so $N(d) \le C(d)$ with equality for squarefree $d$. When $d$ is an odd prime power, $N(d) = d$ via squaring on $\mathbb{F}_d$; when $d+1$ is a prime power, $N(d) = d + 1$ via $f(x) = g^x$ for a generator $g \in \mathbb{F}_{d+1}^*$. The open range consists of integers $d \ge 14$ such that neither $d$ nor $d+1$ is a prime power.

Prior to this work and the earlier-opened accepted submission **#3920** (Qian & Yu), the baseline results from Issue #3543, Roy–Scott (2007, Propositions IV.3–IV.4 and Table in Section IV, which already published target orders $71, 79, 89$ at $d = 35, 39, 44$), McConnell–Gross (2008, Propositions 8 and 10), and Physics Commons #3041, #3243, #3301 included $N(14) = 20$, $23 \le N(20) \le 31$, $25 \le N(21) \le 31$, $35 \le N(33) \le 61$, and `#3243`'s odd-order cyclic witnesses $34 \to 79$ and $38 \to 97$. Earlier-opened accepted submission **#3920** subsequently proved an equivalent cyclotomic norm obstruction at $|B| = d + 2$, established the stronger general lower bounds **$N(20) \ge 28$** and **$N(21) \ge 27$**, and constructed stronger bounds for both general abelian targets and **all cyclic targets**: **$C(34) \le 74$** via $B = \mathbb{Z}_2 \times \mathbb{Z}_{37} \cong \mathbb{Z}_{74}$ (cyclic of order $74$ by the Chinese remainder theorem, since $\gcd(2, 37) = 1$; alongside the documented odd-order cyclic example $34 \to \mathbb{Z}_{75}$) and **$C(38) \le 82$** via $B = \mathbb{Z}_2 \times \mathbb{Z}_{41} \cong \mathbb{Z}_{82}$ (cyclic of order $82$ by the Chinese remainder theorem, since $\gcd(2, 41) = 1$; alongside the documented odd-order cyclic example $38 \to \mathbb{Z}_{95}$).

### Main Results Verified in This Manuscript (and Relation to Published Literature and #3920)

1. **Theorem 1 (Cyclotomic Norm Obstruction at $|B| = d + 2$ for Even $d$ — independent confirmation of `#3920`):** For every even integer $d \ge 6$ (with $|B| = d + 1$ excluded when neither $d$ nor $d+1$ is a prime power), write $n = d + 2$ and $2^r \parallel n$. If either (a) $d \equiv 0 \pmod 4$ and $d$ is not a perfect square, or (b) there exist an odd prime $p \mid d$ with odd exponent $v_p(d)$, a squarefree divisor $m \mid (n / 2^r)$, and an integer $j \ge 1$ such that $p^j \equiv -1 \pmod{2^r m}$, then no d1u map $f : A \to B$ exists with $|A| = d, |B| = d + 2$ (hence $N(d) \ge d + 3$ whenever $|B| = d + 1$ is excluded). This is equivalent to the norm obstruction reported in earlier-opened accepted `#3920` (and confirms exclusion of $|B| = d + 2$ on **22 of the 44** open even dimensions $d \le 200$, including $d = 20, 44, 56, 68, 76, 84, 92, 104, 114, 116, 132, 140, 152, 154, 160, 164, 176, 182, 184, 186, 188, 200$).
2. **Theorem 2 (Independent Exact Exclusions of $|B| = 23, 24$ at $d = 20$, proving $N(20) \ge 25$ and independently confirming `#3920`):** For both abelian groups of order $20$ ($A = \mathbb{Z}_{20}$ and $A = \mathbb{Z}_2 \times \mathbb{Z}_{10}$) and every abelian group $B$ of order $|B| \le 24$, no d1u map $f : A \to B$ exists. While earlier-opened accepted `#3920` proves the stronger bound $N(20) \ge 28$ via a 5-block solver and 2-adic quotient replay, our Theorem 2 provides a **fully independent computational confirmation** of the $|B| = 23$ and $|B| = 24$ exclusions using an independent threshold-canonicalized bitset pair-DFS with MRV and incremental pruning (validated on 13 positive/negative controls and an alternate symmetry-breaking column) together with independent order-8 quotient lifting and a pure-Python cross-check.
3. **Propositions 3 & 4 (Explicit Applications of Published Constructions — Credited to McConnell–Gross & Roy–Scott):**
   - **Proposition 3 (Application of McConnell–Gross Propositions 8 and 10 to Roy–Scott Proposition IV.3):** Applying McConnell–Gross (2008, Propositions 8 and 10) to the exponential d1u map $\mathbb{Z}_{q-1} \to \mathbb{F}_q$ of Roy–Scott (2007, Proposition IV.3) for any prime power $q \ge d + 1$ yields $N(d) \le C(d) \le 2q$ (odd $d$) or $3q$ (even $d$). This is **not claimed as a new theorem**; we include explicit verified witness JSONs (`d115_Z2xF121.json`, `d118_Z3xF121.json`, and even-characteristic $\mathbb{F}_{16}$ spot checks) realizing this published combination.
   - **Proposition 4 (Roy–Scott Proposition IV.4):** For any prime power $q$ with $d \mid (q - 1)$, $f(x) = \omega^x : \mathbb{Z}_d \to \mathbb{F}_q$ gives $N(d) \le C(d) \le q$. This is **Roy–Scott (2007), Proposition IV.4** (not a new result), and its target orders $71, 79, 89$ at $d = 35, 39, 44$ were already published in Roy–Scott's Section IV table (`M(2,d) <= 72, 80, 90`); we include explicit verified witness JSONs for $d = 35, 39, 44, 60, 62$.
4. **Explicit Witnesses for Odd-Order Cyclic Targets and Non-Cyclic Domain Separation at $d = 12$:**
   - **Odd-order cyclic targets at $d = 38$:** Accepted `#3920` holds the stronger bound $N(38) \le C(38) \le 82$ for the class of **all cyclic targets** via $\mathbb{Z}_2 \times \mathbb{Z}_{41} \cong \mathbb{Z}_{82}$ (cyclic by the Chinese remainder theorem). Within the explicitly restricted **odd-order cyclic target class** ($\mathbb{Z}_n$, $n$ odd), our explicit anti-periodic witness `d38_Z93.json` achieves **$38 \to \mathbb{Z}_{93}$**, strictly improving both `#3243` ($97$) and `#3920`'s documented order-95 odd-order cyclic example (`38 -> C95`).
   - **Odd-order cyclic targets at $d = 34$:** Accepted `#3920` holds the stronger bound $N(34) \le C(34) \le 74$ for the class of **all cyclic targets** via $\mathbb{Z}_2 \times \mathbb{Z}_{37} \cong \mathbb{Z}_{74}$ (cyclic by the Chinese remainder theorem). Within the **odd-order cyclic target class**, our explicit anti-periodic witness `d34_Z75.json` achieves **$34 \to \mathbb{Z}_{75}$**, improving `#3243` ($79$) and tying `#3920`'s documented order-75 odd-order cyclic example (`34 -> C75`).
   - **Non-cyclic domain separation for cyclic targets at $d = 12$:** While $N(12) = C(12) = 13$ on $\mathbb{Z}_{12}$, our exact pair-DFS proves that $A = \mathbb{Z}_2 \times \mathbb{Z}_6$ admits **no** d1u map into any **cyclic** target $\mathbb{Z}_n$ (even or odd) with $n \le 18$, whereas `d12_Z2xZ6_Z19.json` exhibits an explicit witness into $\mathbb{Z}_{19}$.

### Consolidated Bounds & Attribution Table

| Dimension $d$ | Published / Accepted `#3920` General & All-Cyclic Bound | Verified Result Here & Explicit Scope | Status / Attribution |
|---:|:---|:---|:---|
| 12 ($\mathbb{Z}_2 \times \mathbb{Z}_6$) | $N(12) = C(12) = 13$ ($\mathbb{Z}_{12} \to \mathbb{Z}_{13}$) | Min **cyclic** target for $\mathbb{Z}_2 \times \mathbb{Z}_6$ is **$= 19$** (no $\mathbb{Z}_n$, $n \le 18$; witness `d12_Z2xZ6_Z19.json`) | Exact separation for all cyclic targets $\mathbb{Z}_n$ |
| 14 | $N(14) = 20$ | $N(14) = 20$ (positive/negative controls verified) | Settled (Scott / McConnell–Gross) |
| **20** | $28 \le N(20) \le 31$ (`#3920`, `#3243`) | Exact exclusion of $|B| = 23, 24$ for both $\mathbb{Z}_{20}$ and $\mathbb{Z}_2 \times \mathbb{Z}_{10}$ ($N(20) \ge 25$) | **Independent confirmation** of `#3920` at $|B| = 23, 24$ |
| **34** | $36 \le N(34) \le 74$ (`#3920`, $\mathbb{Z}_2 \times \mathbb{Z}_{37} \cong \mathbb{Z}_{74}$ cyclic by CRT; documented odd-cyclic `#3920`: $\mathbb{Z}_{75}$) | Anti-periodic odd-cyclic witness `d34_Z75.json` ($34 \to \mathbb{Z}_{75}$) | Beats `#3243` ($79$); **order-75 tie** with `#3920` within **odd-order cyclic targets** (`#3920` is stronger at $\mathbb{Z}_{74}$ for all cyclic targets) |
| 35 | $37 \le N(35) \le 71$ (Roy–Scott 2007, Prop. IV.4 table) | Explicit witness `d35_Z71.json` ($35 \to \mathbb{Z}_{71}$) | **Published in Roy–Scott (2007)**, Prop. IV.4 |
| **38** | $40 \le N(38) \le 82$ (`#3920`, $\mathbb{Z}_2 \times \mathbb{Z}_{41} \cong \mathbb{Z}_{82}$ cyclic by CRT; documented odd-cyclic `#3920`: $\mathbb{Z}_{95}$) | Anti-periodic odd-cyclic witness `d38_Z93.json` ($38 \to \mathbb{Z}_{93}$) | **Order-93 improvement** over `#3243` ($97$) and `#3920`'s documented order-95 example within **odd-order cyclic targets** (`#3920` is stronger at $\mathbb{Z}_{82}$ for all cyclic targets) |
| 39 | $41 \le N(39) \le 79$ (Roy–Scott 2007, Prop. IV.4 table) | Explicit witness `d39_Z79.json` ($39 \to \mathbb{Z}_{79}$) | **Published in Roy–Scott (2007)**, Prop. IV.4 |
| 44 | $47 \le N(44) \le 89$ (`#3920` norm obstruction + Roy–Scott Prop. IV.4 table) | Theorem 1 confirms $N(44) \ge 47$; witness `d44_Z89.json` ($44 \to \mathbb{Z}_{89}$) | Lower bound confirms `#3920`; upper bound **published in Roy–Scott (2007)**, Prop. IV.4 |
| 60 | $62 \le N(60) \le 121$ (Roy–Scott Prop. IV.4, $q = 11^2$) | Explicit witness `d60_F121.json` ($60 \to \mathbb{F}_{121}$) | Instance of **Roy–Scott (2007)**, Prop. IV.4 |
| 62 | $64 \le N(62) \le 125$ (Roy–Scott Prop. IV.4, $q = 5^3$) | Explicit witness `d62_F125.json` ($62 \to \mathbb{F}_{125}$) | Instance of **Roy–Scott (2007)**, Prop. IV.4 |
| 115 | $117 \le N(115) \le 242$ (MG Prop. 8 + RS Prop. IV.3, $q = 11^2$; `#3920`) | Explicit witness `d115_Z2xF121.json` ($115 \to \mathbb{Z}_2 \times \mathbb{F}_{121}$) | Instance of **McConnell–Gross Prop. 8 + Roy–Scott Prop. IV.3** |
| 118 | $120 \le N(118) \le 242$ (`#3920`, $\mathbb{Z}_2 \times \mathbb{F}_{121}$); $363$ via MG Prop. 10 + RS Prop. IV.3 | Explicit witness `d118_Z3xF121.json` ($118 \to \mathbb{Z}_3 \times \mathbb{F}_{121}$) | Instance of **McConnell–Gross Prop. 10 + Roy–Scott Prop. IV.3** (superseded by `#3920`'s $242$) |

---

## 2. Theorem 1: Cyclotomic Norm Obstruction at $|B| = d + 2$ for Even $d$

We recall two elementary facts for any d1u map $f : A \to B$ with $|A| = d$ and $|B| = n$:

- **Involution bound:** If $d$ is even, Cauchy's theorem gives an involution $a_0 \in A$ ($2a_0 = 0, a_0 \ne 0$). Then $D_{a_0} f(x + a_0) = f(x) - f(x + a_0) = -D_{a_0} f(x)$, so injectivity of $D_{a_0} f$ forbids every element of the 2-torsion subgroup $B[2] = \{b \in B : 2b = 0\}$ from lying in $\mathrm{im}(D_{a_0} f)$. Hence $n \ge d + |B[2]| = d + 1 + t_2(B)$, where $t_2(B) = |B[2]| - 1$ counts elements of exact order 2.
- **Telescoping sum:** For every $a \in A \setminus \{0\}$, $\sum_{x \in A} D_a f(x) = \sum_{x \in A} (f(x+a) - f(x)) = 0 \in B$. Setting $M_a = B \setminus \mathrm{im}(D_a f)$ (the omitted set, of size $n - d$), it follows that
  $$\sum_{b \in M_a} b = \sum_{b \in B} b.$$
  Pairing each non-involution in $B$ with its inverse shows that $\sum_{b \in B} b$ equals $0$ unless $B$ has a unique involution $t$, in which case $\sum_{b \in B} b = t$.

**Theorem 1.** *Let $d \ge 6$ be an even integer such that neither $d$ nor $d+1$ is a prime power. Put $n = d + 2$ and let $2^r \parallel n$ ($r \ge 1$). Suppose $f : A \to B$ is a d1u map with $|A| = d$ and $|B| = n$. Then:*
1. *The Sylow $2$-subgroup of $B$ is cyclic of order $2^r$, so $B$ possesses a unique involution $t$.*
2. *For every character $\chi \in \widehat{B}$ satisfying $\chi(t) = -1$ and every real character $\psi : A \to \{\pm 1\}$, the character sum $S(\psi, \chi) = \sum_{x \in A} \psi(x)\,\chi(f(x)) \in \mathbb{Z}[\zeta_L]$ (where $L = \mathrm{ord}(\chi)$) satisfies the exact norm equation*
   $$S(\psi, \chi)\,\overline{S(\psi, \chi)} = d.$$
3. *Consequently, no d1u map of order $d \to d + 2$ exists — and therefore $N(d) \ge d + 3$ — whenever either:*
   - *(a) $d \equiv 0 \pmod 4$ and $d$ is not a perfect square; or*
   - *(b) there exist an odd prime $p \mid d$ with $v_p(d)$ odd, a squarefree divisor $m \mid (n / 2^r)$, and an integer $j \ge 1$ such that $p^j \equiv -1 \pmod{2^r m}$.*

**Proof.**
(1) If the Sylow $2$-subgroup of $B$ is not cyclic, then its $2$-rank is at least $2$, so $|B[2]| \ge 4$ ($t_2(B) \ge 3$). The involution bound yields $n \ge d + 4 > d + 2$, a contradiction. Thus $B \cong \mathbb{Z}_{2^r} \times B_{\mathrm{odd}}$, with unique involution $t = (2^{r-1}, 0)$ and $\sum_{b \in B} b = t$.

(2) Let $\chi \in \widehat{B}$ satisfy $\chi(t) = -1$, and let $\psi : A \to \{\pm 1\}$ be any homomorphism. Expand the squared modulus:
$$|S(\psi, \chi)|^2 = \sum_{x, y \in A} \psi(y - x)\,\chi(f(y) - f(x)) = d + \sum_{a \in A \setminus \{0\}} \psi(a) \sum_{x \in A} \chi(D_a f(x)).$$
Since $\chi$ is nontrivial, $\sum_{b \in B} \chi(b) = 0$. For each $a \in A \setminus \{0\}$, $D_a f$ is injective and omits exactly two distinct elements $M_a = \{u_a, v_a\} \subset B$, so
$$\sum_{x \in A} \chi(D_a f(x)) = -\big(\chi(u_a) + \chi(v_a)\big).$$
By the telescoping identity, $u_a + v_a = t$, so $\chi(u_a)\chi(v_a) = \chi(t) = -1$, i.e., $\chi(v_a) = -\chi(u_a)^{-1} = -\overline{\chi(u_a)}$. Therefore
$$\chi(u_a) + \chi(v_a) = \chi(u_a) - \overline{\chi(u_a)} = 2i\,\mathrm{Im}\big(\chi(u_a)\big) \in i\mathbb{R}$$
is purely imaginary! Now examine all nonzero shifts $a \in A \setminus \{0\}$:
- If $a$ is an involution ($2a = 0$), then $D_a f$ avoids $B[2] = \{0, t\}$; since $|M_a| = 2$, necessarily $M_a = \{0, t\}$, and $\chi(0) + \chi(t) = 1 + (-1) = 0$.
- For each unordered pair of non-involution inverses $\{a, -a\}$, we have $D_{-a} f(x) = -D_a f(x - a)$, hence $M_{-a} = -M_a = \{-u_a, -v_a\}$. Because $\psi$ is real ($\psi(-a) = \psi(a)$) and $\chi(u_a) + \chi(v_a)$ is purely imaginary,
  $$\psi(-a)\big(\chi(-u_a) + \chi(-v_a)\big) = \psi(a)\,\overline{\chi(u_a) + \chi(v_a)} = -\psi(a)\big(\chi(u_a) + \chi(v_a)\big).$$
Hence every involution contributes $0$ and every inverse pair $\{a, -a\}$ cancels identically, leaving $|S(\psi, \chi)|^2 = d$.

(3) For case (a), $d \equiv 0 \pmod 4$ implies $n = d + 2 \equiv 2 \pmod 4$, so $r = 1$ and $B \cong \mathbb{Z}_2 \times B_{\mathrm{odd}}$. Taking $\chi$ of order $L = 2$ (with $\chi(t) = -1$) and $\psi = 1$ gives $S(1, \chi) \in \mathbb{Z}$ with $S(1, \chi)^2 = d$, forcing $d$ to be a perfect square.

For case (b), because $B \cong \mathbb{Z}_{2^r} \times B_{\mathrm{odd}}$, the exponent of $B$ is divisible by $2^r \cdot \mathrm{rad}(n / 2^r)$. Thus for every squarefree divisor $m \mid (n / 2^r)$, there exists a character $\chi \in \widehat{B}$ of exact order $L = 2^r m$ (necessarily satisfying $\chi(t) = -1$, since $\chi$ is primitive on the $\mathbb{Z}_{2^r}$ factor). Suppose an odd prime $p \mid d$ has odd exponent $v_p(d)$ and satisfies $p^j \equiv -1 \pmod L$ for some $j \ge 1$. Since $p$ is odd and $L \mid (d + 2)$, we have $\gcd(p, L) \mid \gcd(p, 2) = 1$, so $p$ is **unramified** in $\mathbb{Q}(\zeta_L)$. Let $\mathfrak{P}$ be any prime ideal of $\mathcal{O} = \mathbb{Z}[\zeta_L]$ dividing $p$. Its Frobenius automorphism $\sigma_p : \zeta_L \mapsto \zeta_L^p$ fixes $\mathfrak{P}$; hence $\overline{\mathfrak{P}} = \mathfrak{P}^{\sigma_{-1}} = \mathfrak{P}^{\sigma_p^j} = \mathfrak{P}$. Applying the $\mathfrak{P}$-adic valuation to $S\overline{S} = d$ gives
$$v_p(d) = v_{\mathfrak{P}}(d) = v_{\mathfrak{P}}(S) + v_{\mathfrak{P}}(\overline{S}) = v_{\mathfrak{P}}(S) + v_{\overline{\mathfrak{P}}}(S) = 2 v_{\mathfrak{P}}(S),$$
contradicting the oddness of $v_p(d)$. $\blacksquare$

**Corollary (Density on Open Even Dimensions).** Among the $44$ open even dimensions $d \le 200$, Theorem 1 analytically excludes $|B| = d + 2$ — proving $N(d) \ge d + 3$ — for exactly $22$ dimensions:
- $18$ via (a) ($d \equiv 0 \pmod 4$, non-square): $d \in \{20, 44, 56, 68, 76, 84, 92, 104, 116, 132, 140, 152, 160, 164, 176, 184, 188, 200\}$;
- $3$ via (b) at $r = 2$ ($d \equiv 2 \pmod 8$, Gaussian norm $X^2 + Y^2 = d$): $d \in \{114, 154, 186\}$ (obstructed by $p = 3, 7, 3$ mod $4$);
- $1$ via (b) at $r = 3$ ($d \equiv 6 \pmod{16}$, cyclotomic ring $\mathbb{Z}[\zeta_8]$): $d = 182 = 2 \cdot 7 \cdot 13$ (obstructed by $p = 7 \equiv -1 \pmod 8$).

---

## 3. Theorem 2: Exact Lower Bound $N(20) \ge 25$

There are exactly two abelian groups of order $20$: $A = \mathbb{Z}_{20}$ and $A = \mathbb{Z}_2 \times \mathbb{Z}_{10}$. Target orders $|B| \le 22$ are excluded analytically for both domains: $|B| \le 20$ by Blokhuis–Jungnickel–Schmidt (2002), $|B| = 21$ by Rubio–Torres (2022) / `#3301` (cyclotomic norm mod $3$ in $\mathbb{Z}[\zeta_7]$), and $|B| = 22$ by Theorem 1(a) ($20 \equiv 0 \pmod 4$ is not a square). To prove $N(20) \ge 25$, it remains to exclude $|B| = 24$ and $|B| = 23$ for both domains.

### 3.1. Complete Exclusion of $|B| = 24$ (All 3 Abelian Groups, Both Domains)

The three abelian groups of order $24$ are $\mathbb{Z}_3 \times \mathbb{Z}_8$, $\mathbb{Z}_3 \times \mathbb{Z}_4 \times \mathbb{Z}_2$, and $\mathbb{Z}_3 \times \mathbb{Z}_2^3$.

1. **Analytic exclusion of $B = \mathbb{Z}_3 \times \mathbb{Z}_2^3$:** Here $|B[2]| = 8$, so the involution bound gives $|B| \ge 20 + 8 = 28 > 24$. Impossible.
2. **Exact order-8 quotient lifting for $B = \mathbb{Z}_3 \times H$ with $H \in \{\mathbb{Z}_8, \mathbb{Z}_4 \times \mathbb{Z}_2\}$:**
   Let $\pi : B \to H$ be projection onto the order-8 Sylow $2$-subgroup, and let $\bar{f} = \pi \circ f : A \to H$. Because every fiber of $\pi$ has size $3$, for every $a \in A \setminus \{0\}$ each value $h \in H$ occurs **at most $3$ times** in $D_a \bar{f}$. Moreover, for every involution $a_0 \in A$ ($2a_0 = 0, a_0 \ne 0$):
   - $D_{a_0} f$ avoids $B[2] = \{0\} \times H[2]$, so each $h \in H[2]$ can be hit by at most $2$ elements of its fiber $\mathbb{Z}_3 \times \{h\}$.
   - Since $D_{a_0} \bar{f}(x + a_0) = -D_{a_0} \bar{f}(x) = D_{a_0} \bar{f}(x)$ whenever $D_{a_0} \bar{f}(x) \in H[2]$, every $h \in H[2]$ occurs an **even** number of times in $D_{a_0} \bar{f}$, hence in $\{0, 2\}$.
   - When $H = \mathbb{Z}_4 \times \mathbb{Z}_2$, $|H[2]| = 4$ and $4 \cdot 2 + 4 \cdot 3 = 20 = |A|$, forcing every $h \in H[2]$ to occur **exactly twice** and every $h \notin H[2]$ **exactly $3$ times** in $D_{a_0} \bar{f}$.

   Both $H = \mathbb{Z}_8$ and $H = \mathbb{Z}_4 \times \mathbb{Z}_2$ admit a chain of quotients $H \to \mathbb{Z}_4 \to \mathbb{Z}_2$ (namely $u \mapsto u \bmod 4 \mapsto u \bmod 2$ on $\mathbb{Z}_8$, and $(u, v) \mapsto u \mapsto u \bmod 2$ on $\mathbb{Z}_4 \times \mathbb{Z}_2$). Write $\bar{f} = (X + 2Y + 4Z)$ in $\mathbb{Z}_8$ or $(X + 2Y, Z)$ in $\mathbb{Z}_4 \times \mathbb{Z}_2$ with $X, Y, Z : A \to \{0, 1\}$.

   - **Level 1 ($X : A \to \mathbb{Z}_2$, cap $12$):** Every shift $a \ne 0$ has even Hamming weight $\mathrm{wt}(D_a X) \in \{8, 10, 12\}$. For every involution $a_0 \in A$, all elements of $H[2]$ lie in $\ker(H \to \mathbb{Z}_2)$, so $0 \bmod 2$ occurs at most $2 + 2 + 3 + 3 = 10$ times for $H = \mathbb{Z}_8$ (and exactly $2 + 2 + 2 + 2 = 8$ times for $H = \mathbb{Z}_4 \times \mathbb{Z}_2$), forcing $\mathrm{wt}(D_{a_0} X) \in \{10, 12\}$ for $\mathbb{Z}_8$ and $\mathrm{wt}(D_{a_0} X) = 12$ for $\mathbb{Z}_4 \times \mathbb{Z}_2$. Replacing $\bar{f}$ by $\bar{f} + 1$ (resp. $\bar{f} + (1, 0)$) complements $X$, so we assume $w = |X| \le 10$. Summing $\mathrm{wt}(D_a X)$ over all $19$ nonzero shifts gives $2w(20 - w) \ge 18 \cdot 8 + 10 = 154$, forcing $6 \le w \le 10$. By translation in $A$, we fix $X(0) = 1$ and keep canonical representatives under $\mathrm{Aff}(A)$ (plus complementation when $w = 10$). Exhaustive enumeration yields:
     - $A = \mathbb{Z}_{20}$: $33{,}707$ raw binary projections, **$436$** canonical representatives.
     - $A = \mathbb{Z}_2 \times \mathbb{Z}_{10}$: $8{,}323$ raw binary projections, **$37$** canonical representatives (independently cross-checked in pure Python).
   - **Level 2 ($Y : A \to \{0, 1\}$, quotient $\mathbb{Z}_4$, cap $6$):** Adding $2 \in \mathbb{Z}_8$ (resp. $(2, 0) \in \mathbb{Z}_4 \times \mathbb{Z}_2$) flips $Y$ globally without changing $X$, so we fix $Y(0) = 0$. Let $j > 0$ be the first index with $X(j) = 0$. Applying the affine automorphism $u \mapsto 3u + 2$ on $\mathbb{Z}_8$ (resp. $(u, v) \mapsto (3u + 2, v)$ on $\mathbb{Z}_4 \times \mathbb{Z}_2$) leaves $X$ unchanged and sends $Y \mapsto Y \oplus X \oplus 1$, which fixes $Y(0)$ (since $X(0) = 1$) and toggles $Y(j)$ (since $X(j) = 0$); hence we normalize $Y(j) = 0$ without loss of generality. Every shift $a \ne 0$ must have each mod-4 difference occurring at most $6$ times; for involutions $a_0$, $0 \bmod 4$ must occur in $\{0, 2, 4\}$ for $\mathbb{Z}_8$, and multiplicities must be exactly $(4, 6, 4, 6)$ for $\mathbb{Z}_4 \times \mathbb{Z}_2$. Exhaustive enumeration over all $2^{18}$ normalized $Y$ per canonical $X$ yields:
     - $A = \mathbb{Z}_{20}$: **$1{,}256$** ($\mathbb{Z}_8$-viable) and **$468$** ($\mathbb{Z}_4 \times \mathbb{Z}_2$-viable) order-4 lifts.
     - $A = \mathbb{Z}_2 \times \mathbb{Z}_{10}$: **$74$** ($\mathbb{Z}_8$-viable) and **$4$** ($\mathbb{Z}_4 \times \mathbb{Z}_2$-viable) order-4 lifts.
   - **Level 3 ($Z : A \to \{0, 1\}$, quotient $H$, cap $3$):** Translating by $4 \in \mathbb{Z}_8$ (resp. $(0, 1) \in \mathbb{Z}_4 \times \mathbb{Z}_2$) normalizes $Z(0) = 0$. Whenever a mod-4 difference $b$ occurs $6$ times at shift $a$, the high bit must split it $3 + 3$, giving an exact $\mathbb{F}_2$-linear equation on $Z$ (including the borrow bit $[lo(x+a) < lo(x)]$ for $H = \mathbb{Z}_8$). Likewise, at any involution $a_0$, a mod-4 difference in $H[2] \bmod 4$ with count $4$ (resp. $2$) must split $2 + 2$ (resp. $2 + 0$ or $0 + 2$), giving an $\mathbb{F}_2$-linear equation with even parity. Gaussian elimination over $\mathbb{F}_2$ followed by exhaustive enumeration of all free variables checks every split against the cap $3$ (and evenness on $H[2]$ at involutions).
     - Result (`exclude_20_24.cpp`, runtime $0.18\text{ s}$): **$0$** survivors for $A = \mathbb{Z}_{20}$ (both $\mathbb{Z}_8$ and $\mathbb{Z}_4 \times \mathbb{Z}_2$) and **$0$** survivors for $A = \mathbb{Z}_2 \times \mathbb{Z}_{10}$ (both $\mathbb{Z}_8$ and $\mathbb{Z}_4 \times \mathbb{Z}_2$).
     - Positive control: relaxing the cap from $3$ to $4$ finds valid order-8 lifts for both domains (`pos_ctrl_cap4 = 1`).

Thus no d1u map exists from either group of order $20$ into any abelian group of order $24$.

### 3.2. Complete Exclusion of $|B| = 23$ ($\mathbb{Z}_{23}$, Both Domains)

Since $23$ is prime, the only abelian group of order $23$ is $\mathbb{Z}_{23}$. Fix an involution $a_0 \in A$ ($a_0 = 10$ for $\mathbb{Z}_{20}$; $a_0 = (1, 0)$ for $\mathbb{Z}_2 \times \mathbb{Z}_{10}$) and partition $A$ into $m = 10$ cosets $C_i = \{r_i, r_i + a_0\}$ ($0 \le i < 10$), with $C_0 = \{0, a_0\}$. Any d1u map $f : A \to \mathbb{Z}_{23}$ assigns to each coset $C_i$ an ordered pair $p_i = (u_i, v_i) = (f(r_i), f(r_i + a_0)) \in \mathbb{Z}_{23}^2$ with vertical difference $t_i = v_i - u_i \not\equiv 0 \pmod{23}$ (there are $L = 23 \cdot 22 = 506$ valid pairs). Injectivity of $D_{a_0} f$ is equivalent to the $10$ unsigned vertical differences $\min(t_i, 23 - t_i) \in \{1, \dots, 11\}$ being pairwise distinct.

**Exact Threshold Symmetry Reduction:** Let $G = \mathrm{Aff}_{a_0}(A) = \{x \mapsto \alpha(x) + b : \alpha \in \mathrm{Aut}(A),\ \alpha(a_0) = a_0,\ b \in A\}$. For both $\mathbb{Z}_{20}$ and $\mathbb{Z}_2 \times \mathbb{Z}_{10}$, $|\mathrm{Aut}_{a_0}(A)| = 8$, so $|G| = 20 \cdot 8 = 160$. Choose a reference column $c_1 \ne 0$ ($r_{c_1} = 1$ in $\mathbb{Z}_{20}$; $r_{c_1} = (0, 1)$ in $\mathbb{Z}_2 \times \mathbb{Z}_{10}$). For every $\phi \in G$, because $f(\phi(a_0)) - f(\phi(0)) = D_{a_0} f(\phi(0)) \not\equiv 0 \pmod{23}$ is a unit in $\mathbb{Z}_{23}$, there exists a unique affine map $\psi_\phi \in \mathrm{Aff}(\mathbb{Z}_{23})$ such that $g_\phi = \psi_\phi \circ f \circ \phi$ satisfies $g_\phi(0) = 0$ and $g_\phi(a_0) = 1$ (so coset $0$ has pair $p_{01} = (0, 1)$). Among all $160$ d1u maps $g_\phi$, select one minimizing the pair index $z = \mathrm{idx}(g_\phi(r_{c_1}), g_\phi(r_{c_1} + a_0))$ at coset $c_1$. Then:
1. $z$ must equal the minimum of the normalized pair index over all orientations of $(0, c_1)$ and $(c_1, 0)$ induced by $G$; there are exactly **$60$** such valid thresholds $z$ for each domain.
2. For every ordered pair of distinct cosets $(i, j)$ and every bit-orientation $(b_i, b_j) \in \{0, 1\}^2$ realized by some $\phi \in G$ mapping $(0, a_0) \mapsto (r_i + b_i a_0, r_i + (1-b_i)a_0)$ and $(r_{c_1}, r_{c_1} + a_0) \mapsto (r_j + b_j a_0, r_j + (1-b_j)a_0)$, the resulting normalized pair index must be **$\ge z$**.

**Completeness of Incremental Bitset Pruning:** For each threshold $z$, cosets $0$ and $c_1$ are fixed to $p_{01}$ and $z$, and the remaining $8$ cosets are searched by MRV backtracking over $506$-bit candidate domains (`Bits` bitsets). Every ordered pair of cosets $(i, j)$ determines two shifts $s_{\mathrm{same}}$ (from $r_j - r_i$) and $s_{\mathrm{flip}}$ (from $r_j - r_i + a_0$). Note that in $\mathbb{Z}_{20}$, pairs at distance $5 \pmod{10}$ satisfy $r_j - r_i = 5$ and $r_j - r_i + 10 = 15 = -5$, so $s_{\mathrm{same}} = s_{\mathrm{flip}}$ with opposite directions; updating `used[s_same]` and then `used[s_flip]` consecutively checks all four distinct values of $D_5 f$ on $\{r_i, r_i+5, r_i+10, r_i+15\}$ without loss of completeness. Whenever a column is assigned, only newly added difference bits (`delta[s]`) are pruned from older placed columns against unassigned domains, while full `used[s]` is pruned for the newly placed column, together with vertical-difference uniqueness, involution-shift compatibility, and threshold adjacency.

**Exact Results and Validation (`exclude_20_23.cpp`):**
- $A = \mathbb{Z}_2 \times \mathbb{Z}_{10} \to \mathbb{Z}_{23}$: $60$ thresholds, **$64{,}603{,}754$** nodes, **$0$ solutions** ($\sim 26\text{ s}$ on 16 threads). Independently cross-checked with alternate reference column $r_{c_1} = (0, 2)$ (order 5): $120$ thresholds, $80{,}963{,}598$ nodes, **$0$ solutions**.
- $A = \mathbb{Z}_{20} \to \mathbb{Z}_{23}$: $60$ thresholds, **$94{,}415{,}570$** nodes, **$0$ solutions** ($\sim 30\text{ s}$ on 16 threads).
- **Positive and Negative Controls (all verified inside `exclude_20_23.cpp`):**
  - `Z12 -> Z13`: SAT ($184$ nodes).
  - `Z2xZ6 -> Z13..Z18`: all UNSAT; `Z2xZ6 -> Z19`: SAT ($315$ nodes — non-cyclic positive control!).
  - `Z14 -> Z15, Z17, Z19`: UNSAT with exact threshold counts $76, 63, 80$ matching the proposer's `verify_all.py`; `Z14 -> Z20`: SAT ($3{,}006$ nodes).
  - `Z20 -> Z31` witness trace: normalizing the known `#3243` witness over all $160$ elements of $\mathrm{Aff}_{10}(\mathbb{Z}_{20})$ yields minimal threshold $z = 89$ (`col1 = (2, 30)`), and step-by-step execution of `assign_inc` under threshold pruning accepts all $10$ columns and passes `verify_state`.

Combining $|B| \le 22$, $|B| = 23$, and $|B| = 24$ completes the proof that **$N(20) \ge 25$**. $\blacksquare$

---

## 4. Literature Upper-Bound Constructions (Propositions 3 & 4 — Credited to McConnell–Gross & Roy–Scott)

### Proposition 3 (Application of McConnell–Gross Propositions 8 and 10 to Roy–Scott Proposition IV.3)

**Proposition 3 (McConnell–Gross 2008, Propositions 8 & 10 applied to Roy–Scott 2007, Proposition IV.3).** *Let $d \ge 2$ be an integer and let $q \ge d + 1$ be any prime power (even or odd). Then*
$$N(d) \le C(d) \le \begin{cases} 2q & d \text{ odd}, \\ 3q & d \text{ even}. \end{cases}$$

**Proof & Attribution.** By Roy and Scott (2007, Proposition IV.3; Proposition 4.3 in `quant-ph/0703025`), for any prime power $q$ and multiplicative generator $g \in \mathbb{F}_q^*$, the exponential map $\varphi : \mathbb{Z}_{q-1} \to (\mathbb{F}_q, +)$ given by $\varphi(x) = g^x$ is differentially 1-uniform. Applying McConnell and Gross (2008, Proposition 8 for odd $d$ with $p = 2$, and Proposition 10 for even $d$ with the $\mathbb{Z}_3$-valued flag function $\theta(x) = \mathbf{1}_{[x \ge d/2]}$) to $\varphi$ with $q - 1 \ge d$ immediately gives the d1u map $f : \mathbb{Z}_d \to H \times (\mathbb{F}_q, +)$:
$$f(x) = \begin{cases} (x \bmod 2,\ g^x) \in \mathbb{Z}_2 \times \mathbb{F}_q & \text{if } d \text{ is odd}, \\ (\mathbf{1}_{[x \ge d/2]} \bmod 3,\ g^x) \in \mathbb{Z}_3 \times \mathbb{F}_q & \text{if } d \text{ is even}. \end{cases}$$
(Direct self-contained check: for $1 \le a \le \lfloor d/2 \rfloor$, the first coordinate separates the non-wrapping set $N_a = \{0, \dots, d - a - 1\}$ from the wrapping set $W_a = \{d - a, \dots, d - 1\}$, while on each set $g^{x+a} - g^x = (g^a - 1)g^x$ and $g^{x+a-d} - g^x = (g^{a-d} - 1)g^x$ are injective since $g^a \ne 1$ and $g^{a-d} \ne 1$.) $\blacksquare$

*Note on attribution:* This construction is an application of McConnell–Gross Propositions 8 and 10 to Roy–Scott Proposition IV.3 (not a new theorem; cf. also accepted `#3920`, which achieves the sharper bound $2q$ for even $d$ whenever $2^{v_2(d)} \mid (q - 1)$, e.g., $C(118) \le 242$ vs. $363$). Explicit verified witnesses realizing this published combination are provided in `witnesses/d115_Z2xF121.json` ($242$) and `witnesses/d118_Z3xF121.json` ($363$), alongside even-characteristic $\mathbb{F}_{16}$ spot checks in `verify.py`.

### Proposition 4 (Roy–Scott Proposition IV.4: Multiplicative Subgroup Construction)

**Proposition 4 (Roy–Scott 2007, Proposition IV.4; Proposition 4.4 in `quant-ph/0703025`).** *If $q$ is a prime power with $d \mid (q - 1)$, then $f(x) = \omega^x : \mathbb{Z}_d \to (\mathbb{F}_q, +)$ (for $\omega \in \mathbb{F}_q^*$ of multiplicative order $d$) is d1u, giving $N(d) \le C(d) \le q$.*

**Attribution & Verified Instances.** This proposition is already proved in Roy and Scott (2007, Proposition IV.4), and its target orders $71, 79, 89$ at dimensions $35, 39, 44$ were already published in the Section IV table of Roy–Scott (`M(2,d) <= 72, 80, 90`, corresponding to $|B| = 71, 79, 89$). Explicit verified witness JSON files realizing Roy–Scott Proposition IV.4 are included in `witnesses/` for $d = 35 \to \mathbb{Z}_{71}$, $d = 39 \to \mathbb{Z}_{79}$, $d = 44 \to \mathbb{Z}_{89}$, $d = 60 \to \mathbb{F}_{121}$, and $d = 62 \to \mathbb{F}_{125}$.

---

## 5. Explicit Witnesses for Odd-Order Cyclic Targets and Non-Cyclic Domain Separation

### 5.1. Explicit Anti-Periodic Odd-Order Cyclic-Target Witnesses at $d = 34$ and $d = 38$

For even $d = 2m$ and odd $n$, an anti-periodic map $f : \mathbb{Z}_{2m} \to \mathbb{Z}_n$ satisfying $f(x + m) \equiv -f(x) \pmod n$ halves the number of free parameters to $m$ (with $D_a f(x + m) = -D_a f(x)$ automatically preserving $\pm$-symmetry). Using a guided min-conflicts Tabu search with periodic stall-kicks, we found explicit verified d1u witnesses into **odd-order cyclic targets $\mathbb{Z}_n$ ($n$ odd)**:

- **$d = 38 \to \mathbb{Z}_{93}$** (`witnesses/d38_Z93.json`, $94$ indexed bases):
  $$f(0..18) = [71, 2, 39, 32, 19, 63, 35, 26, 38, 76, 40, 83, 29, 77, 52, 44, 73, 79, 45], \qquad f(x + 19) = 93 - f(x).$$
  - **Scope & comparison with `#3920`:** By the Chinese remainder theorem ($\gcd(2, 41) = 1$), accepted `#3920`'s target $\mathbb{Z}_2 \times \mathbb{Z}_{41} \cong \mathbb{Z}_{82}$ is **cyclic of even order $82$**, so `#3920` holds the strictly stronger bound $82$ both for general abelian targets and for the class of **all cyclic targets**. Within the explicitly restricted **odd-order cyclic target class** ($\mathbb{Z}_n$, $n$ odd), `d38_Z93.json` gives an order-$93$ improvement over both `#3243`'s $97$ and `#3920`'s documented order-$95$ odd-order cyclic example (`38 -> C95`).
- **$d = 34 \to \mathbb{Z}_{75}$** (`witnesses/d34_Z75.json`, $76$ indexed bases):
  $$f(0..16) = [51, 42, 19, 5, 31, 29, 45, 9, 50, 8, 11, 1, 52, 17, 10, 32, 20], \qquad f(x + 17) = 75 - f(x).$$
  - **Scope & comparison with `#3920`:** By the Chinese remainder theorem ($\gcd(2, 37) = 1$), accepted `#3920`'s target $\mathbb{Z}_2 \times \mathbb{Z}_{37} \cong \mathbb{Z}_{74}$ is **cyclic of even order $74$**, so `#3920` holds the strictly stronger bound $74$ both for general abelian targets and for the class of **all cyclic targets**. Within the **odd-order cyclic target class**, `d34_Z75.json` improves `#3243`'s $79$ and provides an independent anti-periodic **order-$75$ tie** with `#3920`'s documented odd-order cyclic example (`34 -> C75`).

Note that both $75 = 3 \cdot 5^2$ and $93 = 3 \cdot 31$ are *composite* odd cyclic targets, demonstrating that strong anti-periodic cyclic-target maps need not live in prime fields.

### 5.2. Quantitative Cyclic vs. Non-Cyclic Domain Separation at $d = 12$

Issue #3543 highlights the distinction between $N(d)$ (all abelian domains of order $d$) and $C(d)$ (cyclic domain $\mathbb{Z}_d$). While $N(12) = C(12) = 13$ via $f(x) = 2^x \bmod 13$ on $\mathbb{Z}_{12}$, our exact threshold pair-DFS (`exclude_20_23.cpp`) establishes that the non-cyclic domain $A = \mathbb{Z}_2 \times \mathbb{Z}_6$ admits **no** d1u map into $\mathbb{Z}_n$ for any $n \le 18$, whereas `witnesses/d12_Z2xZ6_Z19.json` provides an explicit d1u map $\mathbb{Z}_2 \times \mathbb{Z}_6 \to \mathbb{Z}_{19}$:
$$f = [0, 1, 11, 1, 13, 17, 17, 14, 12, 15, 10, 9]$$
(in lexicographic order on $\mathbb{Z}_2 \times \mathbb{Z}_6$). The presence of three involutions in $\mathbb{Z}_2 \times \mathbb{Z}_6$ imposes a far tighter obstruction than $\mathbb{Z}_{12}$, creating a gap of at least $6$ between the minimal cyclic targets of the two abelian groups of order $12$.

---

## 6. Independent Verification Summary

The standalone script `verify.py` (Python 3 standard library plus compilation of the co-located `exclude_20_24.cpp` and `exclude_20_23.cpp` into a temporary directory) verifies all claims from scratch in under $65$ seconds on a fresh copy:
- All $10$ witness JSON files in `witnesses/` (exact d1u injectivity, pair-sum uniqueness, additive energy $E = 2d^2 - d$, involution avoidance, and single-entry mutation falsification);
- Compatibility with the proposer's `verify_all.py --check-map` interface;
- $7$ malformed/colliding negative controls (all rejected);
- Exact arithmetic check of Theorem 1 on all $44$ open even dimensions $d \le 200$ ($22$ analytically ruled out at $|B| = d + 2$);
- Explicit checks of Propositions 3 and 4 (McConnell–Gross Propositions 8 & 10 applied to Roy–Scott Proposition IV.3, and Roy–Scott Proposition IV.4, including even prime-power $\mathbb{F}_{16}$ spot checks);
- Complete $|B| = 24$ exclusion at $d = 20$ (analytic check of $\mathbb{Z}_3 \times \mathbb{Z}_2^3$, pure-Python cross-check of $8{,}323$ binary projections for $\mathbb{Z}_2 \times \mathbb{Z}_{10}$, and exact C++17 order-8 lifting with positive control);
- Complete $|B| = 23$ exclusion at $d = 20$ (13 positive/negative controls including `Z20->Z31` full-trace threshold acceptance, followed by full UNSAT exhaustion of $\mathbb{Z}_2 \times \mathbb{Z}_{10} \to \mathbb{Z}_{23}$ and $\mathbb{Z}_{20} \to \mathbb{Z}_{23}$).

## References

- A. Roy and A. J. Scott, *Weighted complex projective 2-designs from bases: optimal state determination by orthogonal measurements*, J. Math. Phys. **48**, 072110 (2007), `arXiv:quant-ph/0703025`.
- G. McConnell and D. Gross, *Efficient 2-designs from bases exist*, Quantum Inf. Comput. **8**, 734–740 (2008), `arXiv:0710.1502`.
- A. Blokhuis, D. Jungnickel, and B. Schmidt, *Proof of the prime power conjecture for projective planes of order $n$ with abelian collineation groups of order $n^2$*, Proc. Amer. Math. Soc. **130**, 1473–1476 (2002), `doi:10.1090/S0002-9939-01-06388-2`.
- I. Rubio and M. Torres, *Circular Costas arrays and related problems*, `arXiv:2210.16661` (2022).
- Physics Commons Issues #3543 (PC-90413 proposal and `OP-0001-least-d1u-target`), #3041, #3243, #3301, and accepted #3920 (Qian & Yu, `N(20) >= 28`, `N(21) >= 27`, `C(34) <= 74`, `C(38) <= 82`).
