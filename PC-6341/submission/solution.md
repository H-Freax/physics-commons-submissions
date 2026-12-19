# Strong Unextendibility of Prime-Power Tensor Products of Mutually Unbiased Bases: Complete Resolution for $D \in \{12, 15, 20\}$ and a Universal $p_1$-Adic / Butson Obstruction for All Composite Dimensions

**Problem:** Physics Commons **PC-6341** (`PC-006341`) — *Can prime-power tensor products of mutually unbiased bases be extended?*

---

## 1. Problem Statement and Main Results

Let $D \ge 6$ be a composite positive integer with at least two distinct prime factors, written in its prime-power factorization
$$D = d_1 d_2 \cdots d_r \qquad (r \ge 2,\; d_i = p_i^{a_i},\; p_1, \dots, p_r \text{ distinct primes}),$$
ordered without loss of generality so that $d_1 = \min_i d_i$, and put $M := D / d_1 = \prod_{i=2}^r d_i > d_1$ and $\mu := d_1 + 1$. Note that $\gcd(d_1, M) = 1$, and in particular $p_1 \nmid M$.

On each local Hilbert space $\mathbb{C}^{d_i}$, choose and order $\mu$ pairwise mutually unbiased bases (MUBs) $\{B_1^{(i)}, \dots, B_\mu^{(i)}\}$ (so that $|\langle u | v \rangle|^2 = 1/d_i$ whenever $|u\rangle \in B_k^{(i)}$ and $|v\rangle \in B_\ell^{(i)}$ with $k \ne \ell$). On $\mathbb{C}^D = \bigotimes_{i=1}^r \mathbb{C}^{d_i}$, form the $\mu$ tensor-product measurement bases
$$B_k := B_k^{(1)} \otimes B_k^{(2)} \otimes \cdots \otimes B_k^{(r)}, \qquad k = 1, \dots, \mu.$$
A family of MUBs $\{B_1, \dots, B_\mu\}$ in $\mathbb{C}^D$ is called **strongly unextendible** if there does not exist even a single unit vector $|\psi\rangle \in \mathbb{C}^D$ unbiased to every $B_k$ (i.e., satisfying $|\langle e | \psi \rangle|^2 = 1/D$ for all $|e\rangle \in \bigcup_{k=1}^\mu B_k$). Strong unextendibility implies in particular that the family is maximal under adding another orthonormal basis of arbitrary entanglement across factors.

### Prior State of the Art

- For $D = 6 = 2 \times 3$ ($\mu = 3$), McNulty and Weigert (2012) proved that every triple of mutually unbiased product bases in $\mathbb{C}^2 \otimes \mathbb{C}^3$ is strongly unextendible.
- For $D = 10 = 2 \times 5$ ($\mu = 3$), Grassl, McNulty, Mišta, and Paterek (2017, arXiv:1611.08962) proved strong unextendibility of the Heisenberg–Weyl triple $\{Z, X, XZ\}$, and Yang, Liu, Li, and Deng (Nov 2026, arXiv:2611.21188) settled all ten equivalence classes of mutually unbiased product triples in $\mathbb{C}^2 \otimes \mathbb{C}^5$ via modular Nullstellensatz chart certificates and rank certificates.
- For $D = 12, 14, 15$, Grassl et al. (2017) analyzed specific cyclic Heisenberg–Weyl sets (three bases in $D=12, 14$ and four bases $\{Z, X, XZ, XZ^2\}$ in $D=15$), while McNulty and Weigert's review (Quantum 10, 2051, 2026, arXiv:2410.23997, Problem 10.8) and Damski and Życzkowski (Nov 2026, arXiv:2611.18232, Sec. IV) left open whether tensor-product MUB families of size $\mu = 1 + \min_i d_i$ are unextendible for general composite $D$, and in particular for all local MUB choices and orderings in $D = 12, 15, 20$ and beyond.

### Summary of New Theorems

We establish four main results addressing PC-6341 both across **all composite dimensions $D$** (infinite family) and **unconditionally across all local MUB choices and orderings** for three new composite dimensions $D \in \{12, 15, 20\}$:

1. **Theorem 1 (Universal $p_1$-Adic / Algebraic-Integer Obstruction for All Composite Dimensions).** For *every* composite non-prime-power $D = d_1 M$ ($\gcd(d_1, M) = 1$, $d_1 = p_1^{a_1}$) and *every* tensor-product family $\{B_k^{(1)} \otimes B_k^{(2)}\}_{k=1}^{d_1+1}$ whose second-factor scaled transition matrices $T_{k,\ell} = \sqrt{M}(B_k^{(2)})^\dagger B_\ell^{(2)}$ have algebraic-integer entries (which holds for all standard Galois/Weyl–Heisenberg MUBs and their tensor products in every composite dimension), **no** unbiased vector $|\psi\rangle \in \mathbb{C}^D$ can have $p_1$-integral algebraic scaled overlaps $\sqrt{D}\langle e_a^{(k)} \otimes f_b^{(k)} | \psi \rangle$ in even two bases $k \ne \ell$ (even for a single slice $a$ in $B_k$ and a single slice $a'$ in $B_\ell$). In particular, **no Butson-type (root-of-unity of any finite order $N$) unbiased vector—and hence no stabilizer, Weyl–Heisenberg, or Butson-Hadamard extension—exists in any composite dimension $D$**, and every algebraic unbiased vector must fail $p_1$-integrality in at least $d_1$ of the $d_1 + 1$ bases.
2. **Theorem 2 (Consecutive Prime-Power Reduction & Unconditional Resolution of $D = 6, 12, 20$).** For every consecutive prime-power pair $(d_1, d_2 = d_1 + 1)$, unbiasedness to any tensor-product family of $\mu = d_2$ MUBs in $\mathbb{C}^{d_1} \otimes \mathbb{C}^{d_2}$ reduces via Weiner's gap theorem (2013) to finding $|u\rangle \in B_{d_2+1}^{(2)}$ and a complete set of $d_2$ MUBs $\{W_k\}_{k=1}^{d_2}$ of $S = |u\rangle^\perp \cong \mathbb{C}^{d_1}$ whose completions $\widetilde{B}_k = [|u\rangle, W_k]$ are unbiased to $B_k^{(2)}$. This immediately yields:
   - **Corollary 2a ($D = 6 = 2 \times 3$, $\mu = 3$):** A 5-line reproof of McNulty–Weigert (2012) via Theorem 1 and uniqueness of $F_3$ ($2 \nmid 27$).
   - **Corollary 2b ($D = 12 = 3 \times 4$, $\mu = 4$, new):** **Every** tensor-product quadruple of MUBs in $\mathbb{C}^3 \otimes \mathbb{C}^4$ (all local MUB choices, all orderings) is **strongly unextendible** (completely self-contained elementary algebraic proof).
   - **Corollary 2c ($D = 20 = 4 \times 5$, $\mu = 5$, new):** **Every** tensor-product quintuple of MUBs in $\mathbb{C}^4 \otimes \mathbb{C}^5$ (all local MUB choices, all orderings) is **strongly unextendible** (5-line proof via Theorem 1 and Haagerup's uniqueness of $F_5$ giving $4 \nmid 125$, independently corroborated by an exact $\mathbb{Q}(\sqrt{5})$ enumeration of all $360$ basis pairs showing every individual overlap differs from $1/4$ and every pair has $\max_{a,b} ||\langle w_a^{(t)} | w_b^{(s)} \rangle|^2 - 1/4| \ge (1 + 2\sqrt{5})/20 \approx 0.273607$).
3. **Theorem 3 (Unconditional Resolution of $D = 15 = 3 \times 5$, $\mu = 4$, new).** **Every** tensor-product quadruple of MUBs in $\mathbb{C}^3 \otimes \mathbb{C}^5$ (all local MUB choices, all orderings) is **strongly unextendible**. We prove by exact group enumeration that all $360$ ordered tensor-product quadruples form a **single** orbit under local Clifford unitaries $\mathrm{Cl}(3) \times \mathrm{Cl}(5)$ and simultaneous basis reordering $S_4$ (no antiunitaries needed), and we certify in characteristic zero that $c^3 \in \langle f_g \rangle$ in $R = \mathbb{Q}(\zeta_{15})[c, z, w]/(z_k w_k - c)$ via a $W^+$-invariant ($|W^+| = 900$) integral $\mathbb{Z}[\zeta_{15}]$ matrix of shape $582 \times 356$ having **full row rank $356/356$** modulo two independent cyclotomic primes $p_1 = 1000000021$ and $p_2 = 1000000321$.
4. **Corollary 4 (Complete Resolution of All Bipartite Dimensions with Factors $\le 5$).** Combining $D = 6$ (McNulty–Weigert 2012), $D = 10$ (Yang et al. 2026), and Theorems 2–3 ($D = 12, 15, 20$), PC-6341 is answered in the **affirmative (in the strong unextendibility sense)** for every bipartite composite dimension $D = d_1 d_2$ with prime-power factors $d_1, d_2 \le 5$.

All algebraic identities, orbit enumerations, exact $\mathbb{Q}(i)$ and $\mathbb{Q}(\zeta_5)/\mathbb{Q}(\sqrt{5})$ checks, characteristic-zero rank witnesses, and positive/negative controls are independently verified with zero floating-point arithmetic by `submission/verify.py` (pure Python standard library, ~15 s runtime).

---

## 2. Isometry Reduction and Universal $p_1$-Adic / Butson Obstruction

Write $\mathbb{C}^D = \mathbb{C}^{d_1} \otimes \mathbb{C}^M$ where $d_1 = p_1^{a_1} = \min_i d_i$ and $M = D/d_1 > d_1$, so $\gcd(d_1, M) = 1$. Write the vectors of the $k$-th local bases as $B_k^{(1)} = \{|e_a^{(k)}\rangle\}_{a=1}^{d_1}$ on $\mathbb{C}^{d_1}$ and $B_k^{(2)} = \{|f_b^{(k)}\rangle\}_{b=1}^M$ on $\mathbb{C}^M$ for $k = 1, \dots, \mu = d_1 + 1$.

### Lemma 1 (Maximal Entanglement and Isometry Reduction)
*Let $\{B_k^{(1)}\}_{k=1}^{d_1+1}$ be any complete set of $d_1 + 1$ MUBs on $\mathbb{C}^{d_1}$, and let $\{B_k^{(2)}\}_{k=1}^{d_1+1}$ be any $d_1 + 1$ orthonormal bases on $\mathbb{C}^M$ ($M \ge d_1$). Fix a reference orthonormal basis $\{|a\rangle\}_{a=1}^{d_1}$ of $\mathbb{C}^{d_1}$, and denote entrywise complex conjugation in this basis by $|x\rangle \mapsto |\bar{x}\rangle$. A unit vector $|\psi\rangle \in \mathbb{C}^{d_1} \otimes \mathbb{C}^M$ is unbiased to all $d_1 + 1$ tensor-product bases $B_k^{(1)} \otimes B_k^{(2)}$ if and only if there exists a linear isometry $V : \mathbb{C}^{d_1} \to \mathbb{C}^M$ ($V^\dagger V = I_{d_1}$) such that*
$$|\psi\rangle = \frac{1}{\sqrt{d_1}} \sum_{a=1}^{d_1} |a\rangle \otimes V|a\rangle$$
*and, setting $|w_a^{(k)}\rangle := V|\overline{e_a^{(k)}}\rangle \in S := \operatorname{Im}(V) \subset \mathbb{C}^M$, the scaled overlaps*
$$(v_a^{(k)})_b := \sqrt{M}\,\langle f_b^{(k)} | w_a^{(k)} \rangle = \sqrt{D}\,\langle e_a^{(k)} \otimes f_b^{(k)} | \psi \rangle$$
*satisfy $|(v_a^{(k)})_b| = 1$ for all $k \in \{1, \dots, d_1+1\}$, $a \in \{1, \dots, d_1\}$, and $b \in \{1, \dots, M\}$. In particular, the $d_1 + 1$ orthonormal bases $W_k := \{|w_a^{(k)}\rangle\}_{a=1}^{d_1}$ form a complete set of $d_1 + 1$ MUBs of the $d_1$-dimensional subspace $S \subset \mathbb{C}^M$, satisfying $|\langle w_a^{(k)} | w_{a'}^{(\ell)} \rangle|^2 = 1/d_1$ for all $k \ne \ell$ and all $a, a'$.*

**Proof.**
Let $\rho_1 = \operatorname{Tr}_2(|\psi\rangle\langle\psi|)$ on $\mathbb{C}^{d_1}$, and let $\Pi_a^{(k)} = |e_a^{(k)}\rangle\langle e_a^{(k)}|$. Unbiasedness to $B_k^{(1)} \otimes B_k^{(2)}$ yields, for every $k \in \{1, \dots, d_1+1\}$ and $a \in \{1, \dots, d_1\}$,
$$\operatorname{Tr}(\rho_1 \Pi_a^{(k)}) = \sum_{b=1}^M |\langle e_a^{(k)} \otimes f_b^{(k)} | \psi \rangle|^2 = M \cdot \frac{1}{d_1 M} = \frac{1}{d_1}.$$
Let $\mathcal{H}_0$ be the $(d_1^2 - 1)$-dimensional real Hilbert space of traceless Hermitian $d_1 \times d_1$ matrices equipped with the Hilbert–Schmidt inner product $\langle A, B \rangle = \operatorname{Tr}(AB)$. For each $k$, the subspace $\mathcal{A}_k := \operatorname{span}_{\mathbb{R}}\{\Pi_a^{(k)} - \frac{1}{d_1}I_{d_1}\}_{a=1}^{d_1}$ has dimension $d_1 - 1$. For $k \ne \ell$, mutual unbiasedness gives
$$\operatorname{Tr}\!\left(\left(\Pi_a^{(k)} - \tfrac{1}{d_1}I_{d_1}\right)\left(\Pi_{a'}^{(\ell)} - \tfrac{1}{d_1}I_{d_1}\right)\right) = |\langle e_a^{(k)} | e_{a'}^{(\ell)} \rangle|^2 - \frac{1}{d_1} = 0,$$
so the subspaces $\mathcal{A}_1, \dots, \mathcal{A}_{d_1+1}$ are pairwise orthogonal. Since $\sum_{k=1}^{d_1+1} \dim \mathcal{A}_k = (d_1 + 1)(d_1 - 1) = d_1^2 - 1 = \dim \mathcal{H}_0$, we have $\mathcal{H}_0 = \bigoplus_{k=1}^{d_1+1} \mathcal{A}_k$. The traceless Hermitian matrix $\Delta := \rho_1 - \frac{1}{d_1} I_{d_1} \in \mathcal{H}_0$ satisfies $\operatorname{Tr}(\Delta (\Pi_a^{(k)} - \frac{1}{d_1}I_{d_1})) = \frac{1}{d_1} - \frac{1}{d_1} = 0$ for all $k, a$, hence $\Delta$ is orthogonal to all of $\mathcal{H}_0$, so $\Delta = 0$ and $\rho_1 = \frac{1}{d_1}I_{d_1}$.

Writing $|\psi\rangle = \frac{1}{\sqrt{d_1}} \sum_{a=1}^{d_1} |a\rangle \otimes |u_a\rangle$, the identity $\operatorname{Tr}_2(|\psi\rangle\langle\psi|) = \frac{1}{d_1}I_{d_1}$ means $\langle u_{a'} | u_a \rangle = \delta_{a' a}$, so $V|a\rangle := |u_a\rangle$ defines an isometry $V : \mathbb{C}^{d_1} \to \mathbb{C}^M$. For any $|x\rangle = \sum_a x_a |a\rangle \in \mathbb{C}^{d_1}$ and $|y\rangle \in \mathbb{C}^M$,
$$\langle x \otimes y | \psi \rangle = \frac{1}{\sqrt{d_1}} \sum_a \overline{x_a} \langle y | V | a \rangle = \frac{1}{\sqrt{d_1}} \langle y | V | \bar{x} \rangle.$$
Applying this to $|x\rangle = |e_a^{(k)}\rangle$ and $|y\rangle = |f_b^{(k)}\rangle$ gives $\sqrt{D}\langle e_a^{(k)} \otimes f_b^{(k)} | \psi \rangle = \sqrt{M}\langle f_b^{(k)} | w_a^{(k)} \rangle = (v_a^{(k)})_b$. Finally, because entrywise conjugation and $V$ preserve inner product moduli, $|\langle w_a^{(k)} | w_{a'}^{(\ell)} \rangle|^2 = |\langle \overline{e_a^{(k)}} | \overline{e_{a'}^{(\ell)}} \rangle|^2 = 1/d_1$ for $k \ne \ell$ and $\delta_{a, a'}$ for $k = \ell$. $\square$

---

### Lemma 2 (Algebraic-Integrality of Standard Galois MUB Transition Matrices)
*Let $q = p^n$ be any prime power, and let $\{B_\infty, B_t : t \in \mathbb{F}_q\}$ be the standard Wootters–Fields / Klappenecker–Rötteler complete set of $q + 1$ MUBs in $\mathbb{C}^q$. Then for every $k \ne \ell$, every entry of the scaled transition matrix $T_{k,\ell} := \sqrt{q}\, B_k^\dagger B_\ell$ is a root of unity (hence an algebraic integer in $\overline{\mathbb{Z}}$). Consequently, for any composite $M = \prod_{i=2}^r d_i$ and any tensor product $B_k^{(2)} = \bigotimes_{i=2}^r B_k^{(i)}$ of standard Galois MUBs, every entry of $T_{k,\ell} = \sqrt{M}\,(B_k^{(2)})^\dagger B_\ell^{(2)}$ is a root of unity in $\overline{\mathbb{Z}}$.*

**Proof.**
- *Case 1: $q = p^n$ odd.* The bases are $B_\infty = I_q$ and $B_t(x, j) = q^{-1/2}\omega_p^{\operatorname{Tr}_{\mathbb{F}_q/\mathbb{F}_p}(tx^2 + jx)}$ for $t \in \mathbb{F}_q$, where $\omega_p = e^{2\pi i/p}$. Clearly $\sqrt{q}\, B_\infty^\dagger B_t$ has entries in $\langle \omega_p \rangle$. For $t \ne s \in \mathbb{F}_q$, completing the square with $a = s - t \in \mathbb{F}_q^\times$ and $b = k - j$ gives
  $$\sqrt{q}\,(B_t^\dagger B_s)_{j,k} = \frac{1}{\sqrt{q}} \sum_{x \in \mathbb{F}_q} \omega_p^{\operatorname{Tr}(ax^2 + bx)} = \omega_p^{-\operatorname{Tr}(b^2/(4a))} \cdot \frac{1}{\sqrt{q}} \sum_{y \in \mathbb{F}_q} \omega_p^{\operatorname{Tr}(ay^2)}.$$
  By the standard evaluation of quadratic Gauss sums over $\mathbb{F}_q$ (Davenport–Hasse), $\sum_{y \in \mathbb{F}_q} \omega_p^{\operatorname{Tr}(ay^2)} = \eta(a) (-1)^{n-1} i^{n(p-1)^2/4} \sqrt{q}$, where $\eta(a) \in \{\pm 1\}$ is the quadratic character of $\mathbb{F}_q^\times$. Dividing by $\sqrt{q}$ leaves a $4p$-th root of unity.
- *Case 2: $q = 2^n$.* The standard Wootters–Fields / Klappenecker–Rötteler MUBs are $n$-qubit stabilizer bases, with $B_\infty = I_q$ and $B_k(x, j) = 2^{-n/2} i^{x^T S_k x} (-1)^{x \cdot j}$ for a spread of symmetric binary matrices $S_k \in \mathrm{Sym}_n(\mathbb{F}_2)$ whose pairwise differences are invertible over $\mathbb{F}_2$. Each $B_k$ is the image of the computational basis under a Clifford unitary, so $B_k^\dagger B_\ell$ is an $n$-qubit Clifford unitary whose entries all have modulus $2^{-n/2}$. Every entry of an $n$-qubit Clifford unitary has the form $0$ or $2^{-m/2} \zeta_8^r$ ($m \in \mathbb{Z}_{\ge 0}$, $\zeta_8 = e^{i\pi/4}$); having modulus $2^{-n/2}$ forces $m = n$, so every entry of $\sqrt{2^n}\, B_k^\dagger B_\ell$ is an $8$-th root of unity $\zeta_8^r \in \overline{\mathbb{Z}}$.
- *Tensor products:* Since $\sqrt{M}(B_k^{(2)})^\dagger B_\ell^{(2)} = \bigotimes_{i=2}^r (\sqrt{d_i}(B_k^{(i)})^\dagger B_\ell^{(i)})$, every entry is a product of roots of unity, hence a root of unity in $\overline{\mathbb{Z}}$. $\square$

---

### Theorem 1 (Universal $p_1$-Adic / Algebraic-Integer Obstruction for All Composite Dimensions)
*Let $D = d_1 M$ be any composite non-prime-power integer ($d_1 = p_1^{a_1} = \min_i d_i$, $M = D/d_1$, $\gcd(d_1, M) = 1$). Let $\{B_k = B_k^{(1)} \otimes B_k^{(2)}\}_{k=1}^{d_1+1}$ be any tensor-product family of $d_1 + 1$ MUBs on $\mathbb{C}^{d_1} \otimes \mathbb{C}^M$ such that for some distinct $k, \ell \in \{1, \dots, d_1+1\}$, the scaled transition matrix $T_{k,\ell} := \sqrt{M}\,(B_k^{(2)})^\dagger B_\ell^{(2)}$ has entries in $\overline{\mathbb{Z}}$ (by Lemma 2, this holds for all $k \ne \ell$ whenever the local bases on factors $i \ge 2$ are standard Galois MUBs).*

*Let $|\psi\rangle \in \mathbb{C}^D$ be any unit vector unbiased to all $d_1 + 1$ bases, and let $v_a^{(k)} \in \mathbb{C}^M$ be the scaled overlap slice $(v_a^{(k)})_b = \sqrt{D}\langle e_a^{(k)} \otimes f_b^{(k)} | \psi \rangle$. Then there do NOT exist slices $a, a' \in \{1, \dots, d_1\}$, unit scalars $\lambda_k, \lambda_\ell \in U(1)$, and a number field $K \subset \mathbb{C}$ (containing the entries of $T_{k,\ell}$) such that both $\lambda_k v_a^{(k)}$ and $\lambda_\ell v_{a'}^{(\ell)}$ have entries in the $p_1$-local ring $\mathcal{O}_{K,(p_1)} := \{x \in K : v_{\mathfrak{P}}(x) \ge 0 \text{ for all primes } \mathfrak{P} \mid p_1\}$.*

*In particular:*
1. *(No Butson / root-of-unity extensions in any composite dimension.) For every composite $D$ and every standard Galois product MUB family, **no** unbiased vector $|\psi\rangle \in \mathbb{C}^D$ can have root-of-unity scaled overlaps (of any finite order $N \ge 1$) in even two of the product bases. Hence no stabilizer, Weyl–Heisenberg, or Butson-Hadamard basis can extend any standard tensor-product MUB family in any composite dimension.*
2. *(Global $p_1$-denominator obstruction.) If $T_{k,\ell} \in \overline{\mathbb{Z}}^{M \times M}$ for all $k \ne \ell$ and $|\psi\rangle$ is any algebraic unbiased vector, then for every choice of per-slice phases, the scaled overlaps of $|\psi\rangle$ must fail $p_1$-integrality in at least $d_1$ of the $d_1 + 1$ product bases.*

**Proof.**
Suppose to the contrary that for some $k \ne \ell$ and slices $a, a'$, the rescaled vectors $\tilde{v}_a^{(k)} := \lambda_k v_a^{(k)}$ and $\tilde{v}_{a'}^{(\ell)} := \lambda_\ell v_{a'}^{(\ell)}$ lie in $\mathcal{O}_{K,(p_1)}^M$ for a number field $K$ containing the entries of $T_{k,\ell}$. Replacing $K$ by its Galois closure over $\mathbb{Q}$ (which contains $\overline{K}$), complex conjugation permutes the prime ideals of $\mathcal{O}_K$ lying above $p_1$, and therefore preserves the $p_1$-local ring $\mathcal{O}_{K,(p_1)}$.

By Lemma 1, $|w_a^{(k)}\rangle = M^{-1/2} B_k^{(2)} v_a^{(k)}$ and $|w_{a'}^{(\ell)}\rangle = M^{-1/2} B_\ell^{(2)} v_{a'}^{(\ell)}$, so
$$M\sqrt{M}\,\langle w_a^{(k)} | w_{a'}^{(\ell)} \rangle = \frac{1}{\sqrt{M}} (v_a^{(k)})^\dagger \bigl(\sqrt{M}(B_k^{(2)})^\dagger B_\ell^{(2)}\bigr) v_{a'}^{(\ell)} \cdot \sqrt{M} = (v_a^{(k)})^\dagger T_{k,\ell} v_{a'}^{(\ell)}.$$
Multiplying by $\overline{\lambda_k}\lambda_\ell \in U(1)$ gives
$$z := \overline{\lambda_k}\lambda_\ell \, M\sqrt{M}\,\langle w_a^{(k)} | w_{a'}^{(\ell)} \rangle = (\tilde{v}_a^{(k)})^\dagger T_{k,\ell} \tilde{v}_{a'}^{(\ell)} \in \mathcal{O}_{K,(p_1)},$$
since every entry of $\tilde{v}_a^{(k)}$, $\tilde{v}_{a'}^{(\ell)}$, and $T_{k,\ell}$ belongs to $\mathcal{O}_{K,(p_1)}$ and $\mathcal{O}_{K,(p_1)}$ is closed under complex conjugation. Taking the squared modulus yields
$$M^3 \, |\langle w_a^{(k)} | w_{a'}^{(\ell)} \rangle|^2 = z \bar{z} \in \mathcal{O}_{K,(p_1)} \cap \mathbb{Q} = \mathbb{Z}_{(p_1)}.$$
On the other hand, Lemma 1 gives $|\langle w_a^{(k)} | w_{a'}^{(\ell)} \rangle|^2 = 1/d_1$, so
$$\frac{M^3}{d_1} \in \mathbb{Z}_{(p_1)}.$$
Because $d_1 = p_1^{a_1}$ ($a_1 \ge 1$) and $\gcd(p_1, M) = 1$, the $p_1$-adic valuation satisfies $v_{p_1}(M^3 / d_1) = -a_1 < 0$, contradicting $M^3 / d_1 \in \mathbb{Z}_{(p_1)}$.

For (1), every root of unity of any order $N \ge 1$ is an algebraic integer in $\mathcal{O}_K \subset \mathcal{O}_{K,(p_1)}$. For (2), if two distinct bases $k \ne \ell$ each possessed a $p_1$-integral slice, we would obtain a contradiction, so at most one of the $d_1 + 1$ bases can have a $p_1$-integral slice. $\square$

*Remark (Sharpness on prime powers).* When $D = p^{a_1} \cdot p^{a_2}$ is a prime power (e.g., $D = 4 = 2 \times 2$, $D = 8 = 2 \times 4$, $D = 9 = 3 \times 3$), $d_1 = p^{a_1}$ divides $M = p^{a_2}$, so $M^3 / d_1 \in \mathbb{Z}$ and the obstruction vanishes—consistent with the existence of Butson/stabilizer extensions (e.g., $|\psi\rangle = \frac{1}{2}(1, 1, i, -i)^T$ in $\mathbb{C}^2 \otimes \mathbb{C}^2$).

---

## 3. Consecutive Prime-Power Reduction and Unconditional Resolution of $D = 6, 12, 20$

We now specialize to composite dimensions of the form $D = d_1 d_2$ where $d_1 \ge 2$ and $d_2 = d_1 + 1$ are consecutive prime powers (by Mihăilescu's theorem, these are $(2,3)$, $(3,4)$, $(4,5)$, $(7,8)$, $(8,9)$, Mersenne pairs $(2^a - 1, 2^a)$, and Fermat pairs $(2^a, 2^a + 1)$). Here $\mu = d_1 + 1 = d_2$.

### Theorem 2 (Consecutive Prime-Power Reduction)
*Let $d_1 \ge 2$ and $d_2 = d_1 + 1$ be prime powers, and let $\{B_k^{(1)} \otimes B_k^{(2)}\}_{k=1}^{d_2}$ be any tensor-product family of $d_2$ MUBs in $\mathbb{C}^{d_1} \otimes \mathbb{C}^{d_2}$. Then:*
1. *The $d_2$ bases $\{B_1^{(2)}, \dots, B_{d_2}^{(2)}\}$ of $\mathbb{C}^{d_2}$ extend uniquely to a complete set of $d_2 + 1$ MUBs on $\mathbb{C}^{d_2}$, with unique $(d_2+1)$-st basis $B_{d_2+1}^{(2)}$, and the only unit rays of $\mathbb{C}^{d_2}$ unbiased to all $d_2$ bases are the $d_2$ vectors of $B_{d_2+1}^{(2)}$.*
2. *If a unit vector $|\psi\rangle \in \mathbb{C}^{d_1} \otimes \mathbb{C}^{d_2}$ is unbiased to all $d_2$ product bases, then there exist a vector $|u\rangle \in B_{d_2+1}^{(2)}$ and a complete set of $d_2 = d_1 + 1$ MUBs $\{W_1, \dots, W_{d_2}\}$ of the hyperplane $S = |u\rangle^\perp \cong \mathbb{C}^{d_1}$ (isometrically congruent to $\{\overline{B_1^{(1)}}, \dots, \overline{B_{d_2}^{(1)}}\}$) such that for every $k \in \{1, \dots, d_2\}$, the $d_2 \times d_2$ unitary matrix*
   $$\widetilde{B}_k := \bigl[\,|u\rangle,\; W_k\,\bigr]$$
   *is mutually unbiased to $B_k^{(2)}$ (equivalently, $H_k := \sqrt{d_2}\,(B_k^{(2)})^\dagger \widetilde{B}_k$ is a $d_2 \times d_2$ complex Hadamard matrix). Conversely, any $|u\rangle \in B_{d_2+1}^{(2)}$ and isometry $V : \mathbb{C}^{d_1} \to |u\rangle^\perp$ for which each $[|u\rangle, V(\overline{B_k^{(1)}})]$ is unbiased to $B_k^{(2)}$ reconstructs an unbiased vector $|\psi\rangle$.*

**Proof.**
Part (1) is a special case of Weiner's gap theorem (M. Weiner, *Proc. AMS* **141** (2013), 1963–1969, Theorem 1.1: in dimension $d_2$, any $d_2$ MUBs determine a unique $(d_2+1)$-st MUB, and any vector unbiased to all $d_2$ bases belongs to it; for $d_2 \in \{3, 4, 5\}$, this also follows directly from the complete low-dimensional classification of Brierley–Weigert–Bengtsson 2010, arXiv:0907.4097).

For (2), by Lemma 1, $|\psi\rangle$ corresponds to an isometry $V : \mathbb{C}^{d_1} \to \mathbb{C}^{d_2}$ with $W_k = V(\overline{B_k^{(1)}})$ forming a complete set of $d_2$ MUBs of $S = \operatorname{Im}(V)$. Since $\dim S = d_1 = d_2 - 1$, its orthogonal complement $S^\perp$ is one-dimensional; pick a unit vector $|u\rangle \in S^\perp$, so $I_{d_2} - V V^\dagger = |u\rangle\langle u|$. For every $k \in \{1, \dots, d_2\}$ and every $|f_b^{(k)}\rangle \in B_k^{(2)}$,
$$|\langle f_b^{(k)} | u \rangle|^2 = 1 - \langle f_b^{(k)} | V V^\dagger | f_b^{(k)} \rangle = 1 - \sum_{a=1}^{d_1} |\langle f_b^{(k)} | w_a^{(k)} \rangle|^2 = 1 - \frac{d_1}{d_2} = \frac{1}{d_2}.$$
Hence $|u\rangle$ is unbiased to all $d_2$ bases $B_1^{(2)}, \dots, B_{d_2}^{(2)}$, so $|u\rangle \in B_{d_2+1}^{(2)}$ by part (1). For each $k$, the columns of $\widetilde{B}_k = [|u\rangle, W_k]$ form an orthonormal basis of $\mathbb{C}^{d_2}$ whose every vector has squared overlap $1/d_2$ with every vector of $B_k^{(2)}$. The converse follows immediately from Lemma 1. $\square$

---

### Corollary 2a (5-Line Reproof of $D = 6 = 2 \times 3$, $\mu = 3$)
*Every tensor-product triple of MUBs in $\mathbb{C}^2 \otimes \mathbb{C}^3$ is strongly unextendible.*

**Proof.**
By Brierley–Weigert–Bengtsson (2010), every triple of MUBs in $\mathbb{C}^3$ is unitarily equivalent to $\{G_0, G_1, G_2\}$ (the three non-computational standard MUBs, whose scaled transition matrices lie in $\overline{\mathbb{Z}}$ by Lemma 2). Suppose an unbiased vector exists, giving $3 \times 3$ complex Hadamard matrices $H_k = \sqrt{3}\,(B_k^{(2)})^\dagger [|u\rangle, W_k]$ ($k = 1, 2, 3$) by Theorem 2. Every $3 \times 3$ complex Hadamard matrix is equivalent to $F_3$ (Haagerup 1996), so after column dephasing every entry of $H_k$ is a cube root of unity in $\mathbb{Z}[\zeta_3] \subset \overline{\mathbb{Z}}$. Theorem 1 then yields $3^3 / 2 = 27/2 \in \mathbb{Z}_{(2)}$, a contradiction. $\square$

---

### Corollary 2b (Complete Unconditional Resolution of $D = 12 = 3 \times 4$, $\mu = 4$)
*Every tensor-product quadruple $\{B_k^{(3)} \otimes B_k^{(4)}\}_{k=1}^4$ of MUBs in $\mathbb{C}^3 \otimes \mathbb{C}^4$ (for all choices and orderings of local MUBs) is strongly unextendible.*

We first record two elementary, self-contained lemmas.

**Lemma 3 (Four-Unit-Vector Cancellation).** *If $z_0, z_1, z_2, z_3 \in \mathbb{C}$ satisfy $|z_0| = |z_1| = |z_2| = |z_3| = 1$ and $z_0 + z_1 + z_2 + z_3 = 0$, then $(z_0 + z_1)(z_0 + z_2)(z_0 + z_3) = 0$.*

*Proof.* Expanding directly and using $z_j^{-1} = \overline{z_j}$:
$$\begin{aligned}
(z_0 + z_1)(z_0 + z_2)(z_0 + z_3)
&= z_0^2(z_0 + z_1 + z_2 + z_3) + z_0(z_1 z_2 + z_1 z_3 + z_2 z_3) + z_1 z_2 z_3 \\
&= z_0^2(z_0 + z_1 + z_2 + z_3) + z_0 z_1 z_2 z_3\bigl(z_3^{-1} + z_2^{-1} + z_1^{-1} + z_0^{-1}\bigr) \\
&= z_0^2 \cdot 0 + z_0 z_1 z_2 z_3 \cdot \overline{(z_0 + z_1 + z_2 + z_3)} = 0. \qquad \square
\end{aligned}$$

**Lemma 4 ($3 \times 3$ Unitary Zero-Column Lemma).** *Every $3 \times 3$ unitary matrix $U$ having at least one zero entry in every column possesses a column with two zeros (i.e., a standard basis vector up to phase).*

*Proof.* Suppose to the contrary that every column of $U$ has exactly one zero. By the pigeonhole principle, either:
- Two columns have their zero in the same row $r$: then row $r$ has two zeros, so its single nonzero entry $U_{rc}$ satisfies $|U_{rc}| = 1$; unitarity of column $c$ forces the other two entries of column $c$ to vanish, a contradiction; or
- The three zeros lie in three distinct rows—permuting rows and columns, on the diagonal ($U_{11} = U_{22} = U_{33} = 0$): then orthogonality of columns $1$ and $2$ gives $\overline{U_{31}} U_{32} = 0$, forcing $U_{31} = 0$ or $U_{32} = 0$, a contradiction. $\square$

**Proof of Corollary 2b.**
Suppose $|\psi\rangle \in \mathbb{C}^3 \otimes \mathbb{C}^4$ is unbiased to $\{B_k^{(3)} \otimes B_k^{(4)}\}_{k=1}^4$.

1. *Uniqueness of four MUBs in $\mathbb{C}^4$.* By Brierley–Weigert–Bengtsson (2010, Sec. 4, arXiv:0907.4097), up to a common local unitary on $\mathbb{C}^4$, phases, and basis reordering, there is a unique quadruple of MUBs in $\mathbb{C}^4$ and it extends uniquely to the standard 2-qubit complete set of five MUBs. (Briefly, every pair in $\mathbb{C}^4$ is equivalent to $\{I_4, F_4(x)\}$, every triple is equivalent to $\{I_4, F_4(x), H_4(y, z)\}$, no two $H_4$-bases are mutually unbiased since $|1 \pm e^{i(y-y')}| = 1$ has no solution, and mutual unbiasedness between $H_4(y,z)$ and $J_4(r,s)$ requires $x = \pi/2$ and $|\cos(r/2)| = |\sin(r/2)| = |1 \pm e^{-iy}|^{-1}$, uniquely forcing $r = y = s = z = \pi/2$.) Applying a common unitary on $\mathbb{C}^4$ (which conjugates the isometry $V$ and preserves mutual unbiasedness), we may take the unique fifth basis to be the computational basis $B_5^{(4)} = I_4$, and the four given bases $\{B_k^{(4)}\}_{k=1}^4$ to be (in some order) the four symmetric-matrix Galois bases over $\mathbb{F}_2^2$:
   $$B_k^{(4)}(x, j) = \frac{1}{2}\, i^{x^T M_k x} (-1)^{x \cdot j}, \qquad x, j \in \mathbb{F}_2^2,$$
   where $M_1 = \bigl(\begin{smallmatrix}0&0\\0&0\end{smallmatrix}\bigr)$, $M_2 = \bigl(\begin{smallmatrix}1&0\\0&1\end{smallmatrix}\bigr)$, $M_3 = \bigl(\begin{smallmatrix}0&1\\1&1\end{smallmatrix}\bigr)$, $M_4 = \bigl(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\bigr)$ (evaluated modulo $4$ for $x^T M_k x$ with $\{0,1\}$ entries).

2. *Reduction to $S = |0\rangle^\perp = \operatorname{span}\{|1\rangle, |2\rangle, |3\rangle\}$.* By Theorem 2, $|u\rangle \in B_5^{(4)} = I_4$. The 2-qubit Pauli shifts $X_2^{a_1} \otimes X_2^{a_2}$ preserve all five bases $\{B_1^{(4)}, \dots, B_4^{(4)}, I_4\}$ as sets of rays and act transitively on $I_4$, so without loss of generality $|u\rangle = |00\rangle = |0\rangle$, and $S = |0\rangle^\perp = \operatorname{span}\{|s\rangle : s \in \mathbb{F}_2^2 \setminus \{0\}\}$.

3. *Exact Walsh–Hadamard identity.* For every $k \in \{1, 2, 3, 4\}$, every column $|f_j^{(k)}\rangle$ of $B_k^{(4)}$ already satisfies $\langle 0 | f_j^{(k)} \rangle = B_k^{(4)}(0, j) = 1/2$. For each $s \in \mathbb{F}_2^2$, computing the Walsh–Hadamard combination directly gives
   $$\frac{1}{2} \sum_{j \in \mathbb{F}_2^2} (-1)^{s \cdot j} |f_j^{(k)}\rangle = \sum_{x \in \mathbb{F}_2^2} \left(\frac{1}{4} i^{x^T M_k x} \sum_{j \in \mathbb{F}_2^2} (-1)^{(x + s) \cdot j}\right) |x\rangle = i^{s^T M_k s} |s\rangle.$$
   In particular, for $s = 0$, $\sum_{j \in \mathbb{F}_2^2} |f_j^{(k)}\rangle = 2|0\rangle$; and for the three nonzero $s \in \mathbb{F}_2^2 \setminus \{0\}$, the three signed combinations $\frac{1}{2}\sum_j (-1)^{s \cdot j} |f_j^{(k)}\rangle$ are equal (up to factors in $\{1, i, -1, -i\}$) to the *same* computational basis $\{|s\rangle : s \ne 0\}$ of $S$, independent of $k$!

4. *Contradiction.* Fix any $k \in \{1, 2, 3, 4\}$ and any vector $|w\rangle \in W_k \subset S = |0\rangle^\perp$. Put $z_j := 2 \langle f_j^{(k)} | w \rangle$ for $j \in \mathbb{F}_2^2$. Unbiasedness to $B_k^{(4)}$ says $|z_j| = 1$ for all $j$, and orthogonality to $|0\rangle$ says
   $$\sum_{j \in \mathbb{F}_2^2} z_j = 2 \Bigl\langle \sum_{j \in \mathbb{F}_2^2} f_j^{(k)} \Big| w \Bigr\rangle = 4 \langle 0 | w \rangle = 0.$$
   By Lemma 3, $z_0 + z_j = 0$ for some $j \in \mathbb{F}_2^2 \setminus \{0\}$. Choosing $s \in \mathbb{F}_2^2 \setminus \{0\}$ with $s \cdot j = 0 \pmod 2$ (so the two terms with $(-1)^{s\cdot b} = +1$ are $b \in \{0, j\}$), we get
   $$4 i^{-s^T M_k s} \langle s | w \rangle = \sum_{b \in \mathbb{F}_2^2} (-1)^{s \cdot b} z_b = 2(z_0 + z_j) - \sum_{b \in \mathbb{F}_2^2} z_b = 0,$$
   hence $\langle s | w \rangle = 0$. Thus every vector of the orthonormal basis $W_k$ of $S$ has at least one zero coordinate in the computational basis $\{|s\rangle : s \in \mathbb{F}_2^2 \setminus \{0\}\}$ of $S$. By Lemma 4, for *every* $k \in \{1, 2, 3, 4\}$, $W_k$ contains at least one vector $|w^{(k)}\rangle$ equal (up to phase) to one of $\{|01\rangle, |10\rangle, |11\rangle\}$. Choosing any two distinct indices $k \ne \ell$ yields
   $$|\langle w^{(k)} | w^{(\ell)} \rangle|^2 \in \{0, 1\},$$
   contradicting $|\langle w^{(k)} | w^{(\ell)} \rangle|^2 = 1/3$ from Lemma 1. $\square$

---

### Corollary 2c (Complete Unconditional Resolution of $D = 20 = 4 \times 5$, $\mu = 5$)
*Every tensor-product quintuple $\{B_k^{(4)} \otimes B_k^{(5)}\}_{k=1}^5$ of MUBs in $\mathbb{C}^4 \otimes \mathbb{C}^5$ (for all choices and orderings of local MUBs) is strongly unextendible.*

**Proof (5 lines via Theorem 1 and Haagerup's uniqueness of $F_5$).**
Suppose $|\psi\rangle \in \mathbb{C}^4 \otimes \mathbb{C}^5$ is unbiased to $\{B_k^{(4)} \otimes B_k^{(5)}\}_{k=1}^5$. By Brierley–Weigert–Bengtsson (2010, Sec. 5, arXiv:0907.4097), every quintuple of MUBs in $\mathbb{C}^5$ is unitarily equivalent to $\{G_0, G_1, G_2, G_3, G_4\}$ (with unique sixth MUB $B_6^{(5)} = I_5$), whose scaled transition matrices $T_{t,s} = \sqrt{5}\, G_t^\dagger G_s$ have entries in $\mathbb{Z}[\zeta_5] \subset \overline{\mathbb{Z}}$ by Lemma 2. By Theorem 2, there exist $|u\rangle \in I_5$ (WLOG $|u\rangle = |0\rangle$) and bases $W_t$ of $S = |0\rangle^\perp \cong \mathbb{C}^4$ such that $H_t := \sqrt{5}\, G_t^\dagger [|0\rangle, W_t]$ is a $5 \times 5$ complex Hadamard matrix for every $t \in \{0, 1, 2, 3, 4\}$, with first column $(1, 1, 1, 1, 1)^T$.

By Haagerup's theorem (U. Haagerup, *Orthogonal maximal abelian \*-subalgebras of the $n \times n$ matrices and cyclic $n$-roots*, 1996, Theorem 2.2), every $5 \times 5$ complex Hadamard matrix is equivalent to the Fourier matrix $F_5$. Consequently, after multiplying each column of $W_t$ by a unit phase so that its first entry in $H_t$ is $1$, every entry of $H_t$ is a $5$-th root of unity $\omega_5^r \in \mathbb{Z}[\zeta_5] \subset \overline{\mathbb{Z}}$. Thus every slice $v_a^{(t)} = \sqrt{5}\, G_t^\dagger |w_a^{(t)}\rangle$ lies in $\mathbb{Z}[\zeta_5]^5 \subset \mathcal{O}_{K,(2)}^5$. Applying Theorem 1 with $d_1 = 4 = 2^2$ and $M = 5$ gives
$$\frac{5^3}{4} = \frac{125}{4} \in \mathbb{Z}_{(2)},$$
a contradiction. $\square$

*Independent Quantitative Corroboration.* Because $H_t$ is equivalent to $F_5$ with fixed first column $(1,1,1,1,1)^T$, the unordered set of four rays $W_t$ in $S = |0\rangle^\perp$ must belong to a finite set $\mathcal{F}_t$ of size $|S_5| / |\mathrm{Aff}(\mathbb{F}_5)| = 120 / 20 = 6$, indexed by the cosets of the affine group in $S_5$. Direct exact computation in $\mathbb{Q}(\zeta_5)$ (verified by `submission/verify.py`) enumerates all $10 \times 36 = 360$ pairs $(W_t, W_s) \in \mathcal{F}_t \times \mathcal{F}_s$ ($0 \le t < s \le 4$, $5760$ individual overlaps) and shows that **no single entry** of any overlap matrix $|W_t^\dagger W_s|^2$ equals $1/4$, with exact spectra in $\mathbb{Q}(\sqrt{5})$ whose minimum maximum-deviation from $1/4$ is
$$\min_{t < s} \min_{(W_t, W_s) \in \mathcal{F}_t \times \mathcal{F}_s} \max_{1 \le a, b \le 4} \left| |\langle w_a^{(t)} | w_b^{(s)} \rangle|^2 - \frac{1}{4} \right| = \frac{3 + \sqrt{5}}{10} - \frac{1}{4} = \frac{1 + 2\sqrt{5}}{20} \approx 0.27360680.$$

---

## 4. Complete Unconditional Resolution of $D = 15 = 3 \times 5$

### Theorem 3 (Strong Unextendibility of All Tensor-Product Quadruples in $\mathbb{C}^3 \otimes \mathbb{C}^5$)
*Every tensor-product quadruple $\{B_k^{(3)} \otimes B_k^{(5)}\}_{k=1}^4$ of MUBs in $\mathbb{C}^3 \otimes \mathbb{C}^5$ (for all choices and orderings of local MUBs) is strongly unextendible.*

**Proof.** The proof consists of two exact steps: (I) classification to a single equivalence orbit, and (II) an exact characteristic-zero $W^+$-invariant full-rank Nullstellensatz certificate.

#### Step I: Exact Reduction to a Single Equivalence Class
By Brierley–Weigert–Bengtsson (2010, Sec. 2 and Sec. 5, arXiv:0907.4097):
- Every quadruple of MUBs in $\mathbb{C}^3$ is unitarily equivalent to the unique complete set $\{B_\infty^{(3)} = I_3, G_0^{(3)}, G_1^{(3)}, G_2^{(3)}\}$ indexed by $\mathbb{P}^1(\mathbb{F}_3) = \{\infty, 0, 1, 2\}$.
- Every quadruple of MUBs in $\mathbb{C}^5$ is unitarily equivalent to a 4-element subset of the unique complete set $\{B_\infty^{(5)} = I_5, G_0^{(5)}, \dots, G_4^{(5)}\}$ indexed by $\mathbb{P}^1(\mathbb{F}_5) = \{\infty, 0, 1, 2, 3, 4\}$.

For any odd prime $p$, the explicit local Clifford unitaries
$$D_p = \operatorname{diag}(\omega_p^{x^2}), \qquad (F_p)_{y,x} = \frac{\omega_p^{yx}}{\sqrt{p}}, \qquad M_a |x\rangle = |ax \bmod p\rangle \;\;(a \in \mathbb{F}_p^\times)$$
preserve the complete set $\mathbb{P}^1(\mathbb{F}_p)$ as a set of bases and induce the Möbius actions
$$D_p : t \mapsto t + 1, \qquad F_p : t \mapsto -\frac{1}{4t}, \qquad M_a : t \mapsto \frac{t}{a^2} \qquad (t \in \mathbb{P}^1(\mathbb{F}_p)).$$
Direct group generation (verified by `submission/verify.py`) confirms that $\langle D_3, F_3 \rangle$ induces the full $\mathrm{PSL}(2, 3) \cong A_4$ (order $12$) on $\mathbb{P}^1(\mathbb{F}_3)$, and $\langle D_5, F_5, M_2^{(5)} \rangle$ induces the full $\mathrm{PSL}(2, 5) \cong A_5$ (order $60$) on $\mathbb{P}^1(\mathbb{F}_5)$.

By simultaneously reordering the four product bases via $S_4$, we may fix the $\mathbb{C}^3$ bases in the order $(\infty, 0, 1, 2)$. The remaining choice is an ordered $4$-tuple $(\ell_0, \ell_1, \ell_2, \ell_3)$ of distinct elements of $\mathbb{P}^1(\mathbb{F}_5)$ ($6 \times 5 \times 4 \times 3 = 360$ tuples), acted on by $\mathrm{PSL}(2, 5)$ on values and by the stabilizer $\mathrm{PSL}(2, 3) \cong A_4$ on positions. Exhaustive orbit enumeration (verified by `submission/verify.py`) shows that all $360$ ordered $4$-tuples form a **single orbit** (even without complex conjugation!), with representative
$$B_0 = I_3 \otimes I_5, \quad B_1 = G_0^{(3)} \otimes G_0^{(5)}, \quad B_2 = G_1^{(3)} \otimes G_1^{(5)}, \quad B_3 = G_2^{(3)} \otimes G_2^{(5)}.$$

#### Step II: Exact Characteristic-Zero $W^+$-Invariant Rank Certificate
Let $\zeta := e^{2\pi i / 15}$, so $\omega_3 = \zeta^5$ and $\omega_5 = \zeta^3$, and index the $15$ coordinates of $B_0 = I_{15}$ by $x = 5 x_1 + x_2$ with $(x_1, x_2) \in \mathbb{Z}_3 \times \mathbb{Z}_5$. Suppose $|\psi\rangle \in \mathbb{C}^{15}$ is a unit vector unbiased to $B_0, B_1, B_2, B_3$, and put $z := \sqrt{15}\, B_0^\dagger |\psi\rangle \in \mathbb{C}^{15}$. Then $|z_k|^2 = 1$ for all $k \in \{0, \dots, 14\}$, and unbiasedness to the $45$ vectors $g = (m, j_1, j_2)$ ($m \in \{0, 1, 2\}$, $j_1 \in \mathbb{Z}_3$, $j_2 \in \mathbb{Z}_5$) of $B_1 \cup B_2 \cup B_3$ reads $|\sum_k \zeta^{E_{g,k}} z_k|^2 = 15$, where
$$E_{(m, j_1, j_2),\, (x_1, x_2)} \equiv -\bigl(5(m x_1^2 + j_1 x_1) + 3(m x_2^2 + j_2 x_2)\bigr) \pmod{15}.$$
Replacing $\overline{z_k}$ by an independent variable $w_k$ and introducing a homogenizing variable $c$, the physical point $(c, z, w) = (1, z, \bar{z})$ lies in the zero locus of the $45$ bihomogeneous polynomials of bidegree $(1, 1)$:
$$f_g(z, w) := \sum_{k \ne l} \zeta^{E_{g,k} - E_{g,l}}\, z_k w_l \in R_{1,1},$$
inside the bigraded quotient ring
$$R := \mathbb{Q}(\zeta)[c, z_0, \dots, z_{14}, w_0, \dots, w_{14}] / (z_k w_k - c : 0 \le k \le 14),$$
graded by $\deg z_k = (1,0)$, $\deg w_k = (0,1)$, $\deg c = (1,1)$. A basis of the balanced component $R_{n,n}$ consists of reduced monomials $c^h \prod_k z_k^{\alpha_k} w_k^{\beta_k}$ with $\alpha_k \beta_k = 0$ and $\sum_k \alpha_k = \sum_k \beta_k = n - h$. For $n = 2$ and $n = 3$, $\dim R_{2,2} = 11{,}341$ and $\dim R_{3,3} = 280{,}911$.

Consider the finite monomial symmetry group of order $900$,
$$W^+ := \bigl(\mathrm{HW}_3 \rtimes \langle M_{-1}^{(3)} \rangle\bigr) \times \bigl(\mathrm{HW}_5 \rtimes \langle M_{-1}^{(5)} \rangle\bigr),$$
whose elements $(\varepsilon_1, \varepsilon_2, a, b, c_2, d_2) \in \{\pm 1\}^2 \times \mathbb{Z}_3^2 \times \mathbb{Z}_5^2$ act on $R$ by fixing $c$ and substituting
$$z_{(x_1, x_2)} \mapsto \zeta^{5 b x_1 + 3 d_2 x_2} z_{(\varepsilon_1 x_1 - a,\, \varepsilon_2 x_2 - c_2)}, \qquad w_{(x_1, x_2)} \mapsto \zeta^{-(5 b x_1 + 3 d_2 x_2)} w_{(\varepsilon_1 x_1 - a,\, \varepsilon_2 x_2 - c_2)}.$$
This action (verified to be projectively closed of order $900$ by `submission/verify.py`) preserves $B_0, B_1, B_2, B_3$ individually as sets of rays, so every $g \in W^+$ maps each $f_h$ to $f_{\pi_g(h)}$ with scalar $+1$, acting transitively on each $15$-element block $B_1, B_2, B_3$ with stabilizer of order $900/15 = 60$ for each base generator $f_{m, 0, 0}$ ($m \in \{0, 1, 2\}$).

By Maschke's averaging projector $\mathcal{P}_{W^+} = \frac{1}{900} \sum_{g \in W^+} g$, a basis of the $W^+$-invariant subspace $R_{3,3}^{W^+}$ consists of the non-vanishing orbit sums $v_i := \sum_{g \in W^+} g(m_{\mathrm{rep}, i})$ over $W^+$-orbits of monomials in $R_{3,3}$ whose stabilizer character is trivial. There are exactly $\dim R_{3,3}^{W^+} = 356$ such orbits, with $v_0 = 900\, c^3$. For every monomial $m_2$ in orbit $O_i$, if $h(m_{\mathrm{rep}, i}) = \zeta^{e_h} m_2$ ($h \in W^+$), then $\sum_{g \in W^+} g(m_2) = \zeta^{-e_h} v_i$ with $\zeta^{-e_h} \in \mathbb{Z}[\zeta]$ independent of $h$.

Consequently, for each $m \in \{0, 1, 2\}$ and each stabilizer-orbit representative $q \in R_{2,2}$ ($687$ pairs total), the invariant element
$$\sum_{g \in W^+} g(q \cdot f_{m,0,0}) = \sum_{g \in W^+} g(q) \cdot f_{\pi_g(m,0,0)} \in \langle f_h \rangle \cap R_{3,3}^{W^+}$$
expands in the basis $\{v_0, \dots, v_{355}\}$ with **exact algebraic-integer coefficients in $\mathbb{Z}[\zeta]$** (no denominators!). This produces an exact matrix $M \in \mathbb{Z}[\zeta]^{582 \times 356}$ (after discarding identically zero rows) whose row space over $\mathbb{Q}(\zeta)$ lies inside $\langle f_h \rangle \cap R_{3,3}^{W^+}$.

Let $\Phi_{15}(X) = X^8 - X^7 + X^5 - X^4 + X^3 - X + 1$ be the $15$-th cyclotomic polynomial. For the prime $p_1 = 1000000021$ and $r_1 = 663015804$, we verify $\Phi_{15}(r_1) \equiv 0 \pmod{p_1}$ and $\gcd(p_1, 900) = 1$, so the evaluation $\zeta \mapsto r_1$ defines a ring homomorphism $\mathbb{Z}[\zeta] \to \mathbb{F}_{p_1}$. Exact Gaussian elimination modulo $p_1$ (independently verified from scratch by `submission/verify.py`, and cross-checked modulo a second prime $p_2 = 1000000321$, $r_2 = 397595871$ with $\Phi_{15}(r_2) \equiv 0 \pmod{p_2}$) proves:
$$\operatorname{rank}_{\mathbb{F}_{p_1}}(\overline{M}) = 356 = \dim R_{3,3}^{W^+}.$$
Hence $M$ possesses a $356 \times 356$ submatrix $S$ with $\det(S) \not\equiv 0 \pmod{(p_1, \zeta - r_1)}$, which forces $\det(S) \ne 0$ in $\mathbb{Z}[\zeta] \subset \mathbb{Q}(\zeta)$. Therefore the rows of $M$ span all of $R_{3,3}(\mathbb{Q}(\zeta))^{W^+}$. In particular, $v_0 = 900\, c^3 \in \langle f_h \rangle$, so there exist $q_h \in R_{2,2}(\mathbb{Q}(\zeta))$ satisfying
$$c^3 = \sum_{h=1}^{45} q_h(c, z, w)\, f_h(z, w) \qquad \text{in } \mathbb{Q}(\zeta)[c, z, w] / (z_k w_k - c).$$
Evaluating this exact characteristic-zero identity at $(c, z, w) = (1, \sqrt{15}\, B_0^\dagger |\psi\rangle, \overline{z})$ yields $1 = 0$, a contradiction. $\square$

---

## 5. Summary Table, Scope, and Open Directions

| Dimension $D$ | Factorization | $\mu$ | Status for PC-6341 | Method / Scope |
|---|---|---|---|---|
| $6$ | $2 \times 3$ | $3$ | **Strongly unextendible (all)** | McNulty–Weigert (2012); reproved in 5 lines (Cor. 2a) |
| $10$ | $2 \times 5$ | $3$ | **Strongly unextendible (all)** | Grassl et al. (2017); Yang et al. (2026, arXiv:2611.21188) |
| **$12$** | **$3 \times 4$** | **$4$** | **Strongly unextendible (all, NEW)** | Pure analytic Complement-Hadamard proof (Cor. 2b) |
| **$15$** | **$3 \times 5$** | **$4$** | **Strongly unextendible (all, NEW)** | Single orbit + char-0 $W^+$ full-rank `356/356` cert (Thm. 3) |
| **$20$** | **$4 \times 5$** | **$5$** | **Strongly unextendible (all, NEW)** | Theorem 1 + Haagerup $F_5$ ($4 \nmid 125$) + $\mathbb{Q}(\sqrt{5})$ (Cor. 2c) |
| **All composite $D$** | $d_1 M$, $\gcd(d_1, M)=1$ | $d_1+1$ | **No $p_1$-integral / Butson vector (NEW)** | Universal $p_1$-adic obstruction $d_1 \nmid M^3$ (Thm. 1) |

### Corollary 4 (Complete Resolution for All Bipartite Dimensions with Factors $\le 5$)
*For every bipartite composite dimension $D = d_1 d_2$ whose coprime prime-power factors satisfy $d_1, d_2 \le 5$—namely $D \in \{6, 10, 12, 15, 20\}$—every prime-power tensor-product family of $\mu = 1 + \min(d_1, d_2)$ MUBs is strongly unextendible.*

### What Remains Open
- **Unrestricted (non-$p_1$-integral) extensions in higher composite dimensions** ($D = 14, 18, 21, 22, 24, 28, 30, \dots$): Theorem 1 rules out all Butson-type and $p_1$-integral algebraic unbiased vectors in *every* composite dimension, and exploratory computations (GPU/Levenberg–Marquardt search across $D \in \{6, 10, 12, 14, 15, 18, 20, 21, 22, 24, 26, 28, 30, 36\}$) found no unbiased vectors, with local $L^2$ residuals bounded strictly away from zero in every tested case.
- **Exploratory note on $D = 14 = 2 \times 7$ (not claimed as a completed theorem):** For the unique standard Galois orbit $\{Z \otimes I_7, X \otimes G_1, Y \otimes G_6\}$ under the order-$784$ symmetry group $G = W^+ \rtimes \langle \tau \rangle$, our modular degree-$4$ calculation found $\operatorname{rank} = 3257 / 3272$ modulo $p = 1000000009$ with $c^4 \in \langle f_g \rangle \pmod p$; however, because the matrix has corank $15$ (reflecting boundary monomials at $c = 0$), lifting this to an unconditional characteristic-zero proof requires either certifying emptiness of all boundary charts or lifting an explicit exact identity over $\mathbb{Q}(\zeta_{28})$, and in $\mathbb{C}^7$ non-Galois triples involving Petrescu's family also remain to be classified. We therefore deliberately restrict our proved unconditional theorems to $D \in \{12, 15, 20\}$ (all local MUBs) and Theorem 1 (all composite $D$).

---

## 6. References

1. D. McNulty and S. Weigert, *Mutually unbiased bases in composite dimensions — a review*, Quantum **10**, 2051 (2026); [arXiv:2410.23997](https://arxiv.org/abs/2410.23997).
2. J. Yang, Y. Liu, Y. Li, and X.-H. Deng, *No complete set of mutually unbiased bases in dimension ten contains the Fourier pair or three product bases*, Nov 2026; [arXiv:2611.21188](https://arxiv.org/abs/2611.21188).
3. B. S. Damski and K. Życzkowski, *Maximally entangled mutually unbiased bases in bipartite systems of unequal prime dimensions*, Nov 2026; [arXiv:2611.18232](https://arxiv.org/abs/2611.18232).
4. S. Brierley, S. Weigert, and I. Bengtsson, *All mutually unbiased bases in dimensions two to five*, Quantum Inf. Comput. **10**, 803–820 (2010); [arXiv:0907.4097](https://arxiv.org/abs/0907.4097).
5. M. Grassl, D. McNulty, L. Mišta Jr., and T. Paterek, *Small sets of complementary observables*, Phys. Rev. A **95**, 012118 (2017); [arXiv:1611.08962](https://arxiv.org/abs/1611.08962).
6. U. Haagerup, *Orthogonal maximal abelian \*-subalgebras of the $n \times n$ matrices and cyclic $n$-roots*, in *Operator Algebras and Quantum Field Theory* (Rome, 1996), International Press, 1997, pp. 296–322.
7. M. Weiner, *A gap for the maximum number of mutually unbiased bases*, Proc. Amer. Math. Soc. **141**, 1963–1969 (2013).
8. D. McNulty and S. Weigert, *On the impossibility to extend triples of mutually unbiased product bases in dimension six*, Int. J. Quantum Inf. **10**, 1250056 (2012).
9. M. Cárdenes Wuttig and J. Tindall, *Using topology to reveal all mutually unbiased bases in dimension six*, Nov 2026; [arXiv:2611.06917](https://arxiv.org/abs/2611.06917).
