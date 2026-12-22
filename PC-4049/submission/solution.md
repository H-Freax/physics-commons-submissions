# Full Solution to PC-4049: Refutation of the Necessity of the Osterwalder–Schrader Linear Growth Condition for Wightman Theories

**Problem.** PC-4049 (*Necessity of the Osterwalder–Schrader linear growth condition for Wightman theories*, https://openrsi.foundation/openrsi-physics/#commons/p/PC-4049).

**Answer.** **No.** The Osterwalder–Schrader linear growth condition $(E0')$ is **not** necessary for a relativistic scalar Wightman quantum field theory. We exhibit an explicit, elementary, massive Hermitian scalar Wightman quantum field theory in $d = 2$ spacetime dimensions whose Schwinger functions are real-analytic on non-coincident configurations, locally integrable on all of $\mathbb{R}^{2n}$, and satisfy all Osterwalder–Schrader axioms $(E0)$–$(E4)$ with a strict mass gap $M_{\mathrm{gap}} \ge 2e > 0$ (hence exponential clustering), yet **violate the linear growth condition $(E0')$** for every $s \in \mathbb{N}$ and every $\alpha, \beta > 0$—and in fact violate every standard equivalent Schwartz-seminorm formulation of $(E0')$ by a super-factorial factor $\exp\bigl(\frac{1}{4(s+2)} n (\ln n)^2 - O_{s,\beta}(n \ln n)\bigr) \to +\infty$.

We also establish two structural companion results:
1. **Generalized free fields always obey $(E0')$** in every dimension $d \ge 2$ for arbitrary tempered Källén–Lehmann measures (so Gaussian theories cannot produce a counterexample).
2. **Sharp dimensional threshold ($d = 2$ vs. $d \ge 3$):** in $d \ge 3$, no infinite tower of independent free-field Wick powers $\sum_k c_k :\!\phi_k^{N_k}\!:$ with $N_k \to \infty$ can define a tempered two-point Wightman distribution, showing why the logarithmic one-particle UV phase space of $d = 2$ is essential to the Wick-tower mechanism.

---

## 1. Precise Formulation of the Axioms and Linear Growth Condition

Let $d \ge 2$. Following Osterwalder–Schrader [OS73, OS75], Zinoviev [Zin95], Kravchuk–Qiao–Rychkov [KQR21, Sec. 9.2.2], and Adamo–Moriwaki–Tanimoto [AMT24, Sec. 2.5], let ${}^0\mathcal{S}(\mathbb{R}^{nd})$ (also denoted $\mathcal{S}_{\neq}(\mathbb{R}^{nd})$ or $\mathcal{S}(\mathbb{R}_0^{nd})$) be the closed subspace of the Schwartz space $\mathcal{S}(\mathbb{R}^{nd})$ consisting of test functions $f(x_1, \dots, x_n)$ that vanish together with all partial derivatives on every diagonal $\{x_i = x_j\}$ ($1 \le i < j \le n$). Equip $\mathcal{S}(\mathbb{R}^{nd})$ with the standard Schwartz seminorms
$$
|f|_p := \sup_{\substack{x \in \mathbb{R}^{nd} \\ |\gamma| \le p}} (1 + |x|^2)^{p/2} |\partial^\gamma f(x)|, \qquad p \in \mathbb{Z}_{\ge 0},
$$
where $|x|^2 = \sum_{j=1}^n |x_j|^2$ is the Euclidean squared norm on $\mathbb{R}^{nd}$ and $\gamma \in \mathbb{Z}_{\ge 0}^{nd}$ is a multi-index of order $|\gamma| = \sum \gamma_a$.

**Definition 1.1 (Osterwalder–Schrader Linear Growth Condition $(E0')$).** A sequence of Euclidean Schwinger distributions $\{S_n\}_{n \ge 0}$ ($S_0 = 1$, $S_n \in ({}^0\mathcal{S})'(\mathbb{R}^{nd})$) satisfies the *linear growth condition* $(E0')$ if there exist an integer $s \in \mathbb{N}$ and constants $\alpha, \beta > 0$ (equivalently a sequence $\sigma_n \le \alpha (n!)^\beta$) such that
$$
|S_n(f)| \le \alpha (n!)^\beta \, |f|_{n s} \qquad \forall\, n \ge 1, \quad \forall\, f \in {}^0\mathcal{S}(\mathbb{R}^{nd}).
\tag{1.1}
$$

*(Remark on norm variants.)* In Section 5.4 we verify that our counterexample violates not only (1.1), but also the summed-multi-index sup norm, $L^1$/$L^2$-Sobolev Schwartz norms, harmonic-oscillator norms $\|(H_{\mathrm{osc}})^{ns} f\|_{L^2}$, the stronger product-form bound $(E0'')$ reviewed in [KQR21, Sec. 9.2.2], and the pointwise real-analytic growth bound `(LG)` of [Sch98].

---

## 2. The Counterexample: Infinite Massive Wick-Power Tower in $d = 2$

Work on two-dimensional Minkowski spacetime $\mathbb{R}^{1,1}$ with metric $x \cdot y = x^0 y^0 - x^1 y^1$, forward lightcone $V_+ = \{p \in \mathbb{R}^2 : p^0 > |p^1|\}$, and closed forward lightcone $\overline{V_+}$.

### 2.1. Definition of the Model

Choose the strictly increasing sequence of masses and positive couplings:
$$
m_k := e^{k^2}, \qquad N_k := 2k, \qquad c_k := \frac{1}{\sqrt{(2k)!}} \qquad (k = 1, 2, 3, \dots).
\tag{2.1}
$$
Let $\{\phi_k\}_{k=1}^\infty$ be countably many independent real free massive scalar fields on $\mathbb{R}^{1,1}$ of masses $m_k$, with free two-point Wightman function
$$
\Delta_+(x; m_k) := \int_{\mathbb{R}} \frac{dp}{4\pi \omega_{m_k}(p)} \, e^{-i(\omega_{m_k}(p) x^0 - p x^1)}, \qquad \omega_m(p) := \sqrt{p^2 + m^2}.
\tag{2.2}
$$
For each finite cutoff $K \in \mathbb{N}$, define the Hermitian scalar field on the finite tensor-product Fock space $\mathcal{H}_K := \bigotimes_{k=1}^K \mathcal{F}(\phi_k)$ with vacuum $\Omega_K := \bigotimes_{k=1}^K \Omega_k$:
$$
\Phi^{(\le K)}(x) := \sum_{k=1}^K c_k \, :\!\phi_k(x)^{2k}\!:,
\tag{2.3}
$$
where $:\!\phi_k(x)^{2k}\!:$ denotes the standard Wick-ordered $2k$-th power of the free massive scalar field $\phi_k$ on $\mathcal{F}(\phi_k)$. Let $W_n^{(\le K)} \in \mathcal{S}'(\mathbb{R}^{2n})$ be its $n$-point Wightman distribution:
$$
W_0^{(\le K)} := 1, \qquad W_n^{(\le K)}(x_1, \dots, x_n) := \langle \Omega_K | \Phi^{(\le K)}(x_1) \cdots \Phi^{(\le K)}(x_n) | \Omega_K \rangle.
$$

Because $\langle \Omega_k | :\!\phi_k(x)^{2k}\!: | \Omega_k \rangle = 0$ and fields with distinct $k \neq \ell$ act on distinct tensor factors (hence commute everywhere and factorize in vacuum expectation values), $W_1^{(\le K)} = 0$, and for every $n \ge 2$,
$$
W_n^{(\le K)}(x_1, \dots, x_n) = \sum_{\pi \in \Pi_{\ge 2}(n)} \sum_{\substack{\kappa : \pi \to \{1, \dots, K\} \\ \kappa \text{ injective}}} \prod_{B \in \pi} W_{|B|}^{(\kappa(B))}(x_B),
\tag{2.4}
$$
where:
- $\Pi_{\ge 2}(n)$ is the finite set of all partitions $\pi = \{B_1, \dots, B_r\}$ of $\{1, \dots, n\}$ into blocks of size $|B_i| \ge 2$;
- for a block $B = \{i_1 < i_2 < \dots < i_m\}$, $x_B := (x_{i_1}, \dots, x_{i_m})$ preserves the original operator ordering;
- $W_m^{(k)}(y_1, \dots, y_m) := c_k^m \langle \Omega_k | :\!\phi_k(y_1)^{2k}\!: \cdots :\!\phi_k(y_m)^{2k}\!: | \Omega_k \rangle \in \mathcal{S}'(\mathbb{R}^{2m})$.

By Wick's theorem, for every $m \ge 2$ and $k \ge 1$,
$$
W_m^{(k)}(y_1, \dots, y_m) = c_k^m \sum_{G \in \mathcal{G}(m, 2k)} \prod_{e = (i_e, j_e) \in E(G)} \Delta_+(y_{i_e} - y_{j_e}; m_k),
\tag{2.5}
$$
where $\mathcal{G}(m, 2k)$ is the finite set of all loopless perfect matchings of $2mk$ labelled half-edges partitioned into $m$ vertices of degree $2k$ (no self-loops by normal ordering), and each edge $e \in E(G)$ is oriented with $1 \le i_e < j_e \le m$. Every $G \in \mathcal{G}(m, 2k)$ has $|E(G)| = mk$ edges, and
$$
|\mathcal{G}(m, 2k)| \le (2mk - 1)!! = \frac{(2mk)!}{2^{mk} (mk)!}.
\tag{2.6}
$$

---

## 3. Main Theorem

**Theorem 3.1 (Counterexample to the Necessity of Linear Growth).** *For the parameters (2.1) in $d = 2$:*
1. *(Existence and Temperedness)* For every $n \ge 1$, the limit $W_n := \lim_{K \to \infty} W_n^{(\le K)}$ exists in $\mathcal{S}'(\mathbb{R}^{2n})$ via an absolutely convergent series bounded in the fixed Schwartz seminorm $|F|_{2n+2}$.
2. *(Wightman Axioms with Mass Gap)* The sequence $\{W_n\}_{n \ge 0}$ ($W_0 = 1$, $W_1 = 0$) satisfies all Wightman axioms: temperedness, $\mathcal{P}_+^\uparrow(1,1)$-invariance (and parity), spectral condition with strict mass gap $M_{\mathrm{gap}} \ge 2 m_1 = 2e > 0$, Hermiticity, local commutativity, Wightman positivity, and cluster decomposition. By Wightman's Reconstruction Theorem, it defines a genuine relativistic scalar Wightman quantum field theory on a separable Hilbert space $\mathcal{H}$ with unique vacuum $\Omega$ and invariant dense domain $\mathcal{D}$ (realized concretely inside $\bigotimes_{k=1}^\infty (\mathcal{F}(\phi_k), \Omega_k)$).
3. *(Euclidean Continuation)* For every $n \ge 2$, the analytic continuation of $W_n$ to the forward tube restricts on non-coincident Euclidean configurations $\mathbb{R}^{2n}_{\neq}$ to the real-analytic, strictly positive, $E(2)$-invariant, permutation-symmetric Schwinger function
$$
S_n(x_1, \dots, x_n) = \sum_{\pi \in \Pi_{\ge 2}(n)} \sum_{\substack{\kappa : \pi \to \mathbb{N} \\ \kappa \text{ injective}}} \prod_{B \in \pi} S_{|B|}^{(\kappa(B))}(x_B),
\tag{3.1}
$$
where
$$
S_m^{(k)}(y_1, \dots, y_m) = c_k^m \sum_{G \in \mathcal{G}(m, 2k)} \prod_{e = (i_e, j_e) \in E(G)} G_{m_k}(y_{i_e} - y_{j_e}), \qquad G_m(z) := \frac{1}{2\pi} K_0(m |z|).
\tag{3.2}
$$
Moreover, for every $n \ge 2$ and every $\varepsilon > 0$, $S_n(x) = O_{n,\varepsilon}\!\bigl((\min_{i<j}|x_i - x_j|)^{-\varepsilon}\bigr)$, so $S_n \in L^1_{\mathrm{loc}}(\mathbb{R}^{2n}) \cap \mathcal{S}'(\mathbb{R}^{2n})$ satisfies all Osterwalder–Schrader axioms $(E0)$–$(E4)$.
4. *(Violation of Linear Growth)* For every integer $s \ge 1$ and every pair of constants $\alpha, \beta > 0$, there exists an explicit sequence of admissible non-negative product test functions $f_n \in C_c^\infty(\mathbb{R}^{2n}_{\neq}) \subset {}^0\mathcal{S}(\mathbb{R}^{2n})$ (for even $n = 2r$) such that
$$
\ln\!\left(\frac{S_n(f_n)}{\alpha (n!)^\beta \, |f_n|_{n s}}\right) \ge \frac{1}{4(s+2)} \, n (\ln n)^2 - O_{s,\beta}(n \ln n) \longrightarrow +\infty \qquad \text{as } n \to \infty.
\tag{3.3}
$$
In particular, $\{S_n\}_{n \ge 0}$ violates the Osterwalder–Schrader linear growth condition $(E0')$.

---

## 4. Proof of Parts 1–3: Temperedness, Wightman Axioms, and Euclidean Continuation

### 4.1. Key $d = 2$ Logarithmic Phase-Space Lemma

**Lemma 4.1 (Uniform-Order Momentum-Space Majorant).** *For every integer $m \ge 2$, every $k \ge 1$, and every $G \in \mathcal{G}(m, 2k)$, let $q_r(\mathbf{p}) := \sum_{e \in E(G) : i_e \le r < j_e} (\omega_{m_k}(p_e), p_e) \in \overline{V_+}$ ($r = 1, \dots, m-1$) for $\mathbf{p} = (p_e)_{e \in E(G)} \in \mathbb{R}^{mk}$, and let $Q(\mathbf{p}) := \sum_{r=1}^{m-1} q_r^0(\mathbf{p})$. Then:*
1. $Q(\mathbf{p}) \ge m k \, m_k$ *and* $|p_e| \le \omega_{m_k}(p_e) \le Q(\mathbf{p})$ *for all $e \in E(G)$.*
2. *The cumulative phase-space integral satisfies*
$$
V_{m,k}(\Lambda) := \int_{Q(\mathbf{p}) \le \Lambda} \prod_{e=1}^{mk} \frac{dp_e}{4\pi \omega_{m_k}(p_e)} \le \left(\frac{mk}{2\pi e}\right)^{mk} \frac{3\Lambda}{m_k} \qquad \forall\, \Lambda \ge m_k.
\tag{4.1}
$$
3. *Consequently,*
$$
\int_{\mathbb{R}^{mk}} \frac{1}{(1 + |q(\mathbf{p})|^2)^{3/2}} \prod_{e=1}^{mk} \frac{dp_e}{4\pi \omega_{m_k}(p_e)} \le \frac{9}{2} (m - 1)^{3/2} \left(\frac{mk}{2\pi e}\right)^{mk} \frac{1}{(mk)^2 m_k^3}.
\tag{4.2}
$$

*Proof.*
(1) Counting how many cuts each edge $e = (i_e, j_e)$ ($1 \le i_e < j_e \le m$) crosses gives
$$
Q(\mathbf{p}) = \sum_{e \in E(G)} (j_e - i_e) \, \omega_{m_k}(p_e) \ge \sum_{e \in E(G)} \omega_{m_k}(p_e) \ge |E(G)| \, m_k = mk \, m_k.
$$
Since $j_e - i_e \ge 1$, every single edge satisfies $|p_e| \le \omega_{m_k}(p_e) \le Q(\mathbf{p})$.

(2) Because $Q(\mathbf{p}) \le \Lambda$ implies $|p_e| \le \Lambda$ for each $e = 1, \dots, mk$, the integral over the cube $[-\Lambda, \Lambda]^{mk}$ gives
$$
V_{m,k}(\Lambda) \le \left(\int_{-\Lambda}^{\Lambda} \frac{dp}{4\pi \sqrt{p^2 + m_k^2}}\right)^{mk} = \left(\frac{\operatorname{arsinh}(\Lambda / m_k)}{2\pi}\right)^{mk}.
$$
For every $u \ge 1$ and every integer $E \ge 1$:
- $u + \sqrt{u^2 + 1} \le (1 + \sqrt{2}) u < 3u$, hence $\operatorname{arsinh}(u) = \ln(u + \sqrt{u^2 + 1}) \le \ln(3u)$;
- since $\ln t \le t/e$ for all $t > 0$ (the minimum of $t/e - \ln t$ occurs at $t = e$), setting $t = (3u)^{1/E}$ gives $\ln(3u) = E \ln t \le \frac{E}{e} (3u)^{1/E}$.

Setting $u = \Lambda / m_k \ge 1$ and $E = mk$ and raising to the $E$-th power yields
$$
\left(\frac{\operatorname{arsinh}(\Lambda / m_k)}{2\pi}\right)^{mk} \le \left(\frac{mk}{2\pi e}\right)^{mk} \frac{3\Lambda}{m_k},
$$
which is (4.1). Crucially, the power of $\Lambda$ on the right-hand side is **$\Lambda^1$, independent of both $m$ and $k$**.

(3) By Cauchy–Schwarz, $|q(\mathbf{p})|^2 \ge \sum_{r=1}^{m-1} (q_r^0(\mathbf{p}))^2 \ge \frac{1}{m-1} Q(\mathbf{p})^2$, so $(1 + |q(\mathbf{p})|^2)^{-3/2} \le (m-1)^{3/2} Q(\mathbf{p})^{-3}$. By Fubini's theorem ($Q^{-3} = \int_Q^\infty 3 \Lambda^{-4} d\Lambda$) and the support lower bound $Q(\mathbf{p}) \ge \Lambda_0 := mk \, m_k \ge m_k$,
$$
\int_{\mathbb{R}^{mk}} Q(\mathbf{p})^{-3} \prod_{e=1}^{mk} \frac{dp_e}{4\pi \omega_{m_k}(p_e)}
= 3 \int_{\Lambda_0}^{\infty} \Lambda^{-4} V_{m,k}(\Lambda) \, d\Lambda
\le 9 \left(\frac{mk}{2\pi e}\right)^{mk} \frac{1}{m_k} \int_{m k m_k}^{\infty} \Lambda^{-3} \, d\Lambda
= \frac{9}{2} \left(\frac{mk}{2\pi e}\right)^{mk} \frac{1}{(mk)^2 m_k^3}.
$$
Multiplying by $(m-1)^{3/2}$ gives (4.2). $\square$

### 4.2. Absolute Convergence of $W_n^{(\le K)}$ in $\mathcal{S}'(\mathbb{R}^{2n})$ (Proof of Part 1)

Define for $m \ge 2$ and $k \ge 1$:
$$
M(m, k) := c_k^m \, (2mk - 1)!! \cdot \frac{9}{2} (m-1)^{3/2} \left(\frac{mk}{2\pi e}\right)^{mk} \frac{1}{(mk)^2 m_k^3}.
\tag{4.3}
$$
Using $c_k^m \le 1$, $(2mk - 1)!! \le (2mk)^{mk}$, $\frac{mk}{2\pi e} \le mk$, and $m_k = e^{k^2}$, we obtain
$$
M(m, k) \le \frac{9}{2} (m-1)^{3/2} \exp\!\Bigl(2 m k \ln(mk) + mk \ln 2 - 3 k^2\Bigr).
$$
For every **fixed** $m \ge 2$, as $k \to \infty$, $2mk \ln(mk) = O_m(k \ln k) \ll 3k^2$, so
$$
\Sigma_m := \sum_{k=1}^\infty M(m, k) < \infty \qquad \forall\, m \ge 2.
\tag{4.4}
$$

Now fix $n \ge 2$, a partition $\pi = \{B_1, \dots, B_r\} \in \Pi_{\ge 2}(n)$ with block sizes $m_i = |B_i| \ge 2$ ($\sum_{i=1}^r m_i = n$, $1 \le r \le n/2$), and an arbitrary test function $F \in \mathcal{S}(\mathbb{R}^{2n})$. For each block $B_i = \{j_{i,1} < \dots < j_{i,m_i}\}$, introduce the unit-Jacobian linear change of variables $\mathcal{L}_\pi : (Y, \xi) \mapsto x$ by
$$
x_{j_{i,m_i}} = Y^{(i)}, \qquad x_{j_{i,a}} = Y^{(i)} + \sum_{b=a}^{m_i - 1} \xi_b^{(i)} \quad (a = 1, \dots, m_i - 1).
$$
Set $H_\pi(Y, \xi) := F(\mathcal{L}_\pi(Y, \xi))$ and define its partial Minkowski Fourier transform
$$
\widehat{\widetilde{F}}_\pi(q^{(1)}, \dots, q^{(r)}) := \int_{\mathbb{R}^{2n}} H_\pi(Y, \xi) \exp\!\left(-i \sum_{i=1}^r \sum_{b=1}^{m_i - 1} q_b^{(i)} \cdot \xi_b^{(i)}\right) d^{2r}Y \, d^{2(n-r)}\xi.
$$
For any choice of distinct indices $\kappa = (k_1, \dots, k_r)$ and multigraphs $G_i \in \mathcal{G}(m_i, 2k_i)$, substituting (2.2) into (2.5) gives
$$
\left(\bigotimes_{i=1}^r I_{G_i}\right)(F) = \int \widehat{\widetilde{F}}_\pi\!\bigl(q^{(1)}(\mathbf{p}^{(1)}), \dots, q^{(r)}(\mathbf{p}^{(r)})\bigr) \prod_{i=1}^r \prod_{e \in E(G_i)} \frac{dp_e}{4\pi \omega_{m_{k_i}}(p_e)}.
\tag{4.5}
$$
Apply the Euclidean differential operator $L_\pi := \prod_{i=1}^r (1 - \Delta_{\xi^{(i)}})^2$ (order $4r \le 2n$) via integration by parts. Since $-(\partial_{\xi^0}^2 + \partial_{\xi^1}^2) e^{-i(q^0 \xi^0 - q^1 \xi^1)} = ((q^0)^2 + (q^1)^2) e^{-i(q^0 \xi^0 - q^1 \xi^1)}$, we obtain
$$
\sup_{q \in \mathbb{R}^{2(n-r)}} \left(\prod_{i=1}^r (1 + |q^{(i)}|^2)^{3/2}\right) |\widehat{\widetilde{F}}_\pi(q)| \le \int_{\mathbb{R}^{2n}} |L_\pi H_\pi(Y, \xi)| \, d^{2r}Y \, d^{2(n-r)}\xi \le C_\pi |F|_{2n + 2},
\tag{4.6}
$$
where we changed variables back to $x = \mathcal{L}_\pi(Y, \xi)$ (Jacobian $1$), used that each $\xi$-derivative is a linear combination of at most $n$ $x$-derivatives (total order $4r \le 2n < 2n+2$), and used $\int_{\mathbb{R}^{2n}} (1 + |x|^2)^{-(n+1)} d^{2n}x = \pi^n / n! < \infty$.

Combining (4.5), (4.6), and Lemma 4.1 (applied independently to each block $i = 1, \dots, r$) yields
$$
\left|\left(\bigotimes_{i=1}^r W_{m_i}^{(k_i)}\right)(F)\right| \le C_\pi |F|_{2n + 2} \prod_{i=1}^r M(m_i, k_i).
\tag{4.7}
$$
Summing over the finite set $\Pi_{\ge 2}(n)$ and all injective maps $\kappa : \pi \to \mathbb{N}$ gives the absolute convergence bound
$$
\sum_{\pi \in \Pi_{\ge 2}(n)} \sum_{\kappa \text{ injective}} \left|\left(\bigotimes_{B \in \pi} W_{|B|}^{(\kappa(B))}\right)(F)\right|
\le \left(\sum_{\pi \in \Pi_{\ge 2}(n)} C_\pi \prod_{B \in \pi} \Sigma_{|B|}\right) |F|_{2n + 2} < \infty.
\tag{4.8}
$$
Hence $W_n^{(\le K)} \to W_n$ in the strong dual topology on $\mathcal{S}'(\mathbb{R}^{2n})$ (uniformly on sets bounded in $|\cdot|_{2n+2}$). This proves Part 1. $\square$

### 4.3. Verification of All Wightman Axioms (Proof of Part 2)

For each finite $K \ge 1$, the finite sum $\Phi^{(\le K)} = \sum_{k=1}^K c_k :\!\phi_k^{2k}\!:$ is a well-defined Hermitian local Poincaré-covariant Wightman scalar field on the finite Fock space $\mathcal{H}_K = \bigotimes_{k=1}^K \mathcal{F}(\phi_k)$ with invariant finite-particle Schwartz domain $\mathcal{D}_K$. Consequently, $\{W_n^{(\le K)}\}_{n=0}^\infty$ satisfies:
- **Poincaré invariance (W1):** $W_n^{(\le K)}(f_{(a,\Lambda)}) = W_n^{(\le K)}(f)$ for all $(a, \Lambda) \in \mathcal{P}_+^\uparrow(1,1)$ (and parity). Passing to $K \to \infty$ preserves invariance by continuity of $f \mapsto f_{(a,\Lambda)}$ on $\mathcal{S}(\mathbb{R}^{2n})$.
- **Spectral condition and strict mass gap (W2):** In any term of (2.4)–(2.5), the momentum $q_r$ crossing the cut between $\{1, \dots, r\}$ and $\{r+1, \dots, n\}$ is the sum of on-shell momenta of edges crossing that cut. Because every vertex has even degree $2k$, the number of edges crossing any cut between $S$ and $B \setminus S$ inside a block $B$ is $2k|S| - 2|E(S)|$, which is **even**. Hence either $q_r = 0$, or at least two edges of mass $\ge m_1 = e$ cross the cut, giving $q_r \in \overline{V_+}$ with $q_r^2 \ge (2m_1)^2 = 4e^2$. Since $K_{\mathrm{spec}} := (\{0\} \cup \{q \in \overline{V_+} : q^2 \ge 4e^2\})^{n-1}$ is closed and independent of $K$, $\operatorname{supp}(\widehat{\widetilde{W}}_n) \subset K_{\mathrm{spec}} \subset \overline{V_+}^{n-1}$.
- **Hermiticity (W3):** $W_n^{(\le K)}(f^*) = \overline{W_n^{(\le K)}(f)}$ passes to $K \to \infty$.
- **Local commutativity (W4):** For $f \in \mathcal{S}(\mathbb{R}^{2n})$ supported where $(x_j - x_{j+1})^2 < 0$, $W_n^{(\le K)}(f) = W_n^{(\le K)}(f^{(j,j+1)})$ passes to $K \to \infty$.
- **Wightman positivity (W5):** For any finite tuple $(f_0, f_1, \dots, f_M)$ ($f_0 \in \mathbb{C}$, $f_j \in \mathcal{S}(\mathbb{R}^{2j})$),
$$
\sum_{j,\ell=0}^M W_{j+\ell}(f_j^* \otimes f_\ell) = \lim_{K \to \infty} \sum_{j,\ell=0}^M W_{j+\ell}^{(\le K)}(f_j^* \otimes f_\ell) \ge 0.
$$
- **Cluster decomposition (W6):** Let $a = (0, 1) \in \mathbb{R}^{1,1}$ (spacelike), $f \in \mathcal{S}(\mathbb{R}^{2m})$, $g \in \mathcal{S}(\mathbb{R}^{2n})$, and $F_\lambda := f \otimes g_{\lambda a}$ where $g_{\lambda a}(y_1, \dots, y_n) = g(y_1 - \lambda a, \dots, y_n - \lambda a)$. In the Fourier representation (4.5) of any term $(\pi, \kappa, \{G_i\})$ in $W_{m+n}(F_\lambda)$, translating the last $n$ coordinates by $\lambda a$ multiplies the integrand solely by the unit-modulus phase $\exp(i \lambda \sum_{e \text{ crossing}} p_e^1)$, where the sum runs over edges connecting $\{1, \dots, m\}$ to $\{m+1, \dots, m+n\}$.
  - Because $|\exp(i \lambda \cdots)| = 1$, the entire series over $(\pi, \kappa, \{G_i\})$ is dominated **uniformly in $\lambda \in \mathbb{R}$** by the convergent majorant (4.8).
  - For any fixed term containing at least one crossing edge, the integral (4.5) is absolutely integrable over $\mathbf{p}$ by Lemma 4.1, so the Riemann–Lebesgue lemma sends it to $0$ as $\lambda \to \infty$.
  - For any term with **no** crossing edges, the value is independent of $\lambda$. Summing all non-crossing terms (including those where the same sector index $k$ appears on both sides of the cut $\{1,\dots,m\} \mid \{m+1,\dots,m+n\}$, which come from merged blocks $B \cup C$ with no edges between $B$ and $C$) removes the disjointness constraint between the indices used on $\{1, \dots, m\}$ and $\{m+1, \dots, m+n\}$, yielding precisely $W_m(f) W_n(g)$.

  By the discrete Dominated Convergence Theorem, $\lim_{\lambda \to \infty} W_{m+n}(f \otimes g_{\lambda a}) = W_m(f) W_n(g)$.

By the Wightman Reconstruction Theorem [SW64], $\{W_n\}_{n \ge 0}$ defines a relativistic Hermitian scalar Wightman theory on a separable Hilbert space $\mathcal{H}$ with unique vacuum $\Omega$ and mass gap $M_{\mathrm{gap}} \ge 2e$. (Equivalently, the partial sums $\Phi^{(\le K)}(f_1)\cdots \Phi^{(\le K)}(f_n)\Omega$ are Cauchy in the separable incomplete tensor product $\bigotimes_{k=1}^\infty (\mathcal{F}(\phi_k), \Omega_k)$ by (4.8), giving an explicit Fock-space realization.) $\square$

### 4.4. Exact Euclidean Continuation and Local Integrability (Proof of Part 3)

In difference coordinates $\zeta_r \in \mathbb{C}^2$ ($r = 1, \dots, n-1$), consider the forward tube $\mathcal{T}_{n-1} := \{\zeta \in (\mathbb{C}^2)^{n-1} : -\operatorname{Im}(\zeta_r) \in V_+ \text{ for all } r\}$. On any compact subset $\mathcal{K} \subset \mathcal{T}_{n-1}$, there exists $\eta > 0$ such that $-\operatorname{Im}(\zeta_r^0) - |\operatorname{Im}(\zeta_r^1)| \ge \eta$ for all $\zeta \in \mathcal{K}$ and all $r$. For every $u > 0$, using $\cosh t \ge 1 + t^2/2$,
$$
K_0(u) = \int_0^\infty e^{-u \cosh t} \, dt \le e^{-u} \int_0^\infty e^{-u t^2 / 2} \, dt = \sqrt{\frac{\pi}{2u}} \, e^{-u}.
\tag{4.9}
$$
Hence for every edge $e = (i_e, j_e)$ ($i_e < j_e$) and $\zeta_{i_e, j_e} = \sum_{r=i_e}^{j_e - 1} \zeta_r$,
$$
|\Delta_+(\zeta_{i_e, j_e}; m_k)| \le \int_{\mathbb{R}} \frac{dp}{4\pi \omega_{m_k}(p)} \, e^{-\eta \omega_{m_k}(p)} = \frac{1}{2\pi} K_0(m_k \eta) \le \frac{1}{\sqrt{8\pi m_k \eta}} \, e^{-m_k \eta}.
$$
Thus on $\mathcal{K}$, $|W_m^{(k)}(\zeta)| \le (2mk)^{mk} (8\pi m_k \eta)^{-mk/2} e^{-mk \, m_k \eta}$, whose sum over $k$ converges uniformly and super-exponentially fast. By Weierstrass's theorem, $\mathcal{W}_n(\zeta) = \lim_{K \to \infty} \mathcal{W}_n^{(\le K)}(\zeta)$ is holomorphic on $\mathcal{T}_{n-1}$. Moreover, for any $F \in \mathcal{S}(\mathbb{R}^{2n})$ and $\varepsilon \in V_+^{n-1}$, replacing $\xi$ by $\xi - i\varepsilon$ multiplies the momentum-space integrand (4.5) by $\exp(-\sum_r q_r \cdot \varepsilon_r) \in (0, 1]$, so Dominated Convergence against (4.8) yields $\lim_{\varepsilon \to 0} \int \mathcal{W}_n(\xi - i\varepsilon)\widetilde{F}(\xi) d\xi = W_n(F)$. Thus $\mathcal{W}_n$ is the unique analytic continuation of $W_n$ to $\mathcal{T}_{n-1}$.

At ordered Euclidean points $x_j = (\tau_j, x_j^1)$ with $\tau_1 > \tau_2 > \dots > \tau_n$, setting $\zeta_r = (-i(\tau_r - \tau_{r+1}), x_r^1 - x_{r+1}^1) \in \mathcal{T}_{n-1}$ gives
$$
\Delta_+(-i\tau, x^1; m_k) = \int_{\mathbb{R}} \frac{dp}{4\pi \omega_{m_k}(p)} \, e^{-\omega_{m_k}(p)\tau + i p x^1} = \frac{1}{2\pi} K_0\!\left(m_k \sqrt{\tau^2 + (x^1)^2}\right) = G_{m_k}(\tau, x^1).
$$
Since $G_{m_k}(z)$ is real-analytic, symmetric, and $O(2)$-invariant on $\mathbb{R}^2 \setminus \{0\}$ and decays as (4.9), the series (3.1)–(3.2) converges uniformly on every compact subset of $\mathbb{R}^{2n}_{\neq}$ (and on a complex neighborhood thereof) to the unique real-analytic, strictly positive, symmetric, $E(2)$-invariant Schwinger function $S_n$.

*Local integrability.* Fix $n \ge 2$, $\varepsilon > 0$, and let $\delta := \min_{i < j} |x_i - x_j| \in (0, 1/e)$. Using the elementary bound $\frac{1}{2\pi} K_0(u) \le C_0 (1 + \ln_+(1/u)) e^{-u/2}$:
- For $k$ with $m_k \delta \le 1$ (so $k \le \sqrt{\ln(1/\delta)}$), each $S_m^{(k)}(x)$ is bounded by $(2mk)^{mk} (C_0(1 + \ln(1/\delta)))^{mk} = \exp\bigl(O_m(\sqrt{\ln(1/\delta)} \ln\ln(1/\delta))\bigr) = O_{m,\varepsilon}(\delta^{-\varepsilon/n})$.
- For $k$ with $m_k \delta > 1$: split at $m_k \delta = 4 \ln(2mk) + 4$. For $m_k \delta \le 4\ln(2mk)+4$, we still have $k^2 \le \ln(1/\delta) + O_m(\ln\ln(1/\delta))$, so $k = O_m(\sqrt{\ln(1/\delta)})$ and $S_m^{(k)}(x) \le (2mk)^{mk} = O_{m,\varepsilon}(\delta^{-\varepsilon/n})$; for $m_k \delta > 4\ln(2mk) + 4$, $e^{-m_k \delta / 2} \le (2mk)^{-2} e^{-2}$, making the tail $O_m(1)$.

Multiplying across the blocks of each partition $\pi \in \Pi_{\ge 2}(n)$ gives $0 < S_n(x) \le C_{n,\varepsilon} \delta^{-\varepsilon}$ for every $\varepsilon > 0$. Taking $\varepsilon < 2$, $\delta^{-\varepsilon} \le \sum_{i<j} |x_i - x_j|^{-\varepsilon} \in L^1_{\mathrm{loc}}(\mathbb{R}^{2n})$, so $S_n \in L^1_{\mathrm{loc}}(\mathbb{R}^{2n}) \cap \mathcal{S}'(\mathbb{R}^{2n})$. All OS axioms $(E0)$–$(E4)$ follow both directly from the Wightman–to–OS theorem [OS73, OS75] and directly from the finite-$K$ limit. $\square$

---

## 5. Proof of Part 4: Violation of the Linear Growth Condition $(E0')$

Suppose for contradiction that $\{S_n\}_{n \ge 0}$ satisfies (1.1) for some integer $s \ge 1$ and constants $\alpha, \beta > 0$.

### 5.1. Explicit Gevrey-2 Bump Function with Proved Derivative Bounds

Define the standard 1D $C_c^\infty([-1, 1])$ bump function
$$
\eta(t) := \begin{cases} \exp\!\left(-\dfrac{1}{1 - t^2}\right), & |t| < 1, \\ 0, & |t| \ge 1, \end{cases}
\qquad I_\eta := \int_{-1}^{1} \eta(t) \, dt.
$$
For $|t| \le 1/2$, $\eta(t) \ge e^{-4/3} > 1/4$, so $I_\eta > 1/4$ (numerically $I_\eta \approx 0.4439938$).

**Lemma 5.1 (Explicit Gevrey-2 Bound).** *For every integer $m \ge 0$ and every $t \in \mathbb{R}$,*
$$
|\eta^{(m)}(t)| \le 18^m \, (m!)^2.
\tag{5.1}
$$

*Proof.* For $|t| \ge 1$, $\eta^{(m)}(t) = 0$. Fix $t \in (-1, 1)$ and set $d(t) := 1 - |t| = \min(1-t, 1+t) \in (0, 1]$ and $R := d(t)/2$. The function $h(z) := \exp(-1/(1-z^2)) = \exp(-\frac{1}{2(1-z)} - \frac{1}{2(1+z)})$ is holomorphic on the closed disk $\overline{D}(t, R)$. For any $z = t + R e^{i\theta} \in \partial D(t, R)$, since $R \le (1-t)/2$:
$$
\operatorname{Re}(1 - z) = (1 - t) - R\cos\theta \ge \frac{1 - t}{2}, \qquad |1 - z| \le (1 - t) + R \le \frac{3}{2}(1 - t),
$$
whence $\operatorname{Re}\!\left(\frac{1}{1-z}\right) = \frac{\operatorname{Re}(1-z)}{|1-z|^2} \ge \frac{2}{9(1-t)}$. Symmetrically, $\operatorname{Re}\!\left(\frac{1}{1+z}\right) \ge \frac{2}{9(1+t)}$. Averaging gives
$$
\operatorname{Re}\!\left(\frac{1}{1 - z^2}\right) \ge \frac{1}{9(1-t)} + \frac{1}{9(1+t)} \ge \frac{1}{9 d(t)}, \qquad |h(z)| \le \exp\!\left(-\frac{1}{9 d(t)}\right).
$$
By Cauchy's integral formula on $\partial D(t, R)$, setting $u := \frac{1}{9 d(t)} > 0$,
$$
|\eta^{(m)}(t)| \le \frac{m!}{R^m} \max_{\partial D(t, R)} |h| \le m! \left(\frac{2}{d(t)}\right)^m e^{-1/(9 d(t))} = 18^m \, m! \, u^m e^{-u}.
$$
Since $\sup_{u > 0} u^m e^{-u} = m^m e^{-m} \le m!$ (as $e^m = \sum_{j=0}^\infty m^j/j! \ge m^m/m!$), we obtain (5.1). $\square$

Define the 2D unit-integral bump $\psi_0(x^0, x^1) := I_\eta^{-2} \eta(x^0) \eta(x^1) \in C_c^\infty([-1, 1]^2)$. Since $I_\eta^{-2} < 16$ and $\alpha_0! \alpha_1! \le (|\alpha|)!$, Lemma 5.1 gives, for every multi-index $\alpha = (\alpha_0, \alpha_1) \in \mathbb{Z}_{\ge 0}^2$,
$$
\|\partial^\alpha \psi_0\|_{L^\infty(\mathbb{R}^2)} \le 16 \cdot 18^{|\alpha|} \, (|\alpha|!)^2.
\tag{5.2}
$$

### 5.2. Construction of Admissible Test Functions $f_{n,k}$ and Schwartz-Norm Upper Bound

For any even integer $n = 2r \ge 4$ and any integer $k \ge 1$, set
$$
L_k := \frac{1}{\sqrt{2} \, m_k}, \qquad q := \lceil \sqrt{n} \rceil \le 2\sqrt{n}, \qquad h := \frac{L_k}{q}, \qquad \rho_{n,k} := \frac{h}{4} = \frac{1}{4\sqrt{2} \, q \, m_k}.
$$
Subdivide the square $[0, L_k]^2$ into $q^2 \ge n$ congruent sub-squares of side $h$, and let $a_1, \dots, a_n \in [0, L_k]^2$ be the centers of the first $n$ sub-squares. Define
$$
\psi_j(x) := \rho_{n,k}^{-2} \, \psi_0\!\left(\frac{x - a_j}{\rho_{n,k}}\right) \quad (j = 1, \dots, n), \qquad f_{n,k}(x_1, \dots, x_n) := \prod_{j=1}^n \psi_j(x_j).
\tag{5.3}
$$
Observe that:
1. $f_{n,k} \ge 0$ and $\int_{\mathbb{R}^{2n}} f_{n,k}(x) \, d^{2n}x = 1$;
2. $\operatorname{supp}(\psi_j) = a_j + [-\rho_{n,k}, \rho_{n,k}]^2$ are pairwise disjoint (separated by Euclidean distance at least $h/2 = 2\rho_{n,k} > 0$), so $f_{n,k} \in C_c^\infty(\mathbb{R}^{2n}_{\neq}) \subset {}^0\mathcal{S}(\mathbb{R}^{2n})$;
3. every $x_j \in \operatorname{supp}(\psi_j)$ lies in $[0, L_k]^2$ (diameter $\sqrt{2} L_k = 1/m_k$), so $|x_i - x_j| \le 1/m_k$ for all $1 \le i, j \le n$, and $|x|^2 = \sum_{j=1}^n |x_j|^2 \le 2n L_k^2 = n / m_k^2$.

Whenever $2k^2 \ge \ln n$, we have $m_k^2 = e^{2k^2} \ge n$, hence $1 + |x|^2 \le 2$ on $\operatorname{supp}(f_{n,k})$. For any multi-index $\gamma = (\gamma^{(1)}, \dots, \gamma^{(n)}) \in (\mathbb{Z}_{\ge 0}^2)^n$ with $|\gamma| = \sum_{j=1}^n |\gamma^{(j)}| \le ns$, (5.2) and $\rho_{n,k} < 1$ give
$$
|\partial^\gamma f_{n,k}(x)| \le \prod_{j=1}^n \left(16 \, \rho_{n,k}^{-2 - |\gamma^{(j)}|} \, 18^{|\gamma^{(j)}|} \, (|\gamma^{(j)}|!)^2\right) \le 16^n \, 18^{ns} \, \rho_{n,k}^{-n(s+2)} \, ((ns)!)^2.
$$
Using $(1 + |x|^2)^{ns/2} \le 2^{ns/2}$, $\rho_{n,k}^{-1} \le 8\sqrt{2} \, \sqrt{n} \, m_k$, and $((ns)!)^2 \le (ns)^{2ns} = s^{2ns} n^{2sn}$, we obtain
$$
|f_{n,k}|_{ns} \le B_s^n \, n^{\left(\frac{5s}{2} + 1\right) n} \, m_k^{n(s+2)}, \qquad B_s := 16 (18\sqrt{2})^s (8\sqrt{2})^{s+2} s^{2s}.
\tag{5.4}
$$
Since $n! \le n^n$ and $m_k = e^{k^2}$,
$$
\ln\!\bigl(\alpha (n!)^\beta \, |f_{n,k}|_{ns}\bigr) \le \ln \alpha + n \ln B_s + \left(\beta + \frac{5s}{2} + 1\right) n \ln n + (s + 2) n k^2.
\tag{5.5}
$$

### 5.3. Strict Positivity Lower Bound on $S_n(f_{n,k})$ and Contradiction

Since every term in (3.1)–(3.2) is strictly positive on $\mathbb{R}^{2n}_{\neq}$ and $f_{n,k} \ge 0$, retaining only the single-block partition $\pi = \{\{1, \dots, n\}\}$ and the single sector $k$ yields
$$
S_n(f_{n,k}) \ge \int_{\mathbb{R}^{2n}} S_n^{(k)}(x_1, \dots, x_n) \, f_{n,k}(x_1, \dots, x_n) \, d^{2n}x.
$$
On $\operatorname{supp}(f_{n,k})$, every pair satisfies $0 < |x_i - x_j| \le 1/m_k$. Because $K_0$ is strictly decreasing on $(0, \infty)$,
$$
G_{m_k}(x_i - x_j) = \frac{1}{2\pi} K_0(m_k |x_i - x_j|) \ge \frac{1}{2\pi} K_0(1) =: \kappa_0 \approx 0.0670081 > 0.067.
$$
To lower-bound $|\mathcal{G}(2r, 2k)|$ ($n = 2r$), split the $2r$ vertices into $L = \{1, \dots, r\}$ and $R = \{r+1, \dots, 2r\}$: any bijection between the $2rk$ labelled half-edges of $L$ and the $2rk$ labelled half-edges of $R$ defines a distinct loopless multigraph in $\mathcal{G}(2r, 2k)$, so
$$
|\mathcal{G}(2r, 2k)| \ge (2rk)! = (nk)!.
\tag{5.6}
$$
Since every $G \in \mathcal{G}(n, 2k)$ has $nk$ edges and $\int f_{n,k} = 1$,
$$
S_n(f_{n,k}) \ge c_k^n \, (nk)! \, \kappa_0^{nk} = \frac{(2rk)!}{((2k)!)^r} \, \kappa_0^{nk}.
\tag{5.7}
$$
Applying the elementary inequalities $(M/e)^M \le M! \le e M (M/e)^M$ (valid for all $M \ge 1$: the lower bound from $e^M \ge M^M/M!$, the upper bound from $\ln M! = \sum_{j=2}^M \ln j \le \int_1^M \ln x \, dx + \ln M$) gives
$$
\frac{(2rk)!}{((2k)!)^r} \ge \frac{(2rk/e)^{2rk}}{(2ek \cdot (2k/e)^{2k})^r} = \frac{r^{2rk}}{(2ek)^r} = \frac{(n/2)^{nk}}{(2ek)^{n/2}},
$$
and therefore
$$
\ln S_n(f_{n,k}) \ge nk \ln n - nk \ln\!\left(\frac{2}{\kappa_0}\right) - \frac{n}{2} \ln(2ek).
\tag{5.8}
$$

Subtracting (5.5) from (5.8) yields, for every even $n \ge 4$ and $k \ge 1$ with $2k^2 \ge \ln n$,
$$
\ln\!\left(\frac{S_n(f_{n,k})}{\alpha (n!)^\beta \, |f_{n,k}|_{ns}}\right)
\ge n\bigl[k \ln n - (s+2) k^2\bigr] - nk \ln\!\left(\frac{2}{\kappa_0}\right) - \frac{n}{2} \ln(2ek) - \left(\beta + \frac{5s}{2} + 1\right) n \ln n - n \ln B_s - \ln \alpha.
\tag{5.9}
$$
Now set
$$
k = k(n) := \left\lfloor \frac{\ln n}{2(s+2)} \right\rfloor.
$$
For all even $n$ with $\ln n \ge 4(s+2)^2$, we have $k(n) \ge 1$ and $2 k(n)^2 \ge \ln n$. Writing $k(n) = \frac{\ln n}{2(s+2)} - \theta$ with $\theta \in [0, 1)$,
$$
k(n) \ln n - (s+2) k(n)^2 = \frac{(\ln n)^2}{4(s+2)} - (s+2) \theta^2 \ge \frac{(\ln n)^2}{4(s+2)} - (s+2).
$$
Every negative term in (5.9) is $O_{s,\beta}(n \ln n)$, so
$$
\ln\!\left(\frac{S_n(f_{n,k(n)})}{\alpha (n!)^\beta \, |f_{n,k(n)}|_{ns}}\right)
\ge \frac{1}{4(s+2)} \, n (\ln n)^2 - O_{s,\beta}(n \ln n) \longrightarrow +\infty \qquad (n = 2r \to \infty).
$$
This contradicts (1.1), completing the proof of Theorem 3.1. $\square$

### 5.4. Robustness Against All Equivalent Formulations of $(E0')$

Because $\operatorname{supp}(f_{n,k}) \subset [0, L_k]^{2n}$ has Lebesgue volume $L_k^{2n} \le 1$, $|x| \le 1$ (for $2k^2 \ge \ln n$), and $f_{n,k} = \bigotimes_{j=1}^n \psi_j$ is already a product test function, the same $\frac{1}{4(s+2)} n (\ln n)^2$ divergence refutes every variant of $(E0')$ in the literature:
- **Summed sup norm** $|f|_{ns}^{\mathrm{sum}} = \sum_{|\gamma| \le ns} \sup_x (1+|x|^2)^{ns/2} |\partial^\gamma f(x)| \le \binom{2n+ns}{ns} |f|_{ns} \le 2^{(s+2)n} |f|_{ns}$ (adds only $O_s(n)$ to $\ln |f|_{ns}$).
- **$L^1$ and $L^2$ Sobolev Schwartz norms** $\|f\|_{1,ns} \le \|f\|_{2,ns} \le 2^{(s+2)n} |f|_{ns}$ (since $\operatorname{vol}(\operatorname{supp} f_{n,k}) \le 1$).
- **Harmonic-oscillator norms** $\|(H_{\mathrm{osc}})^{ns} f_{n,k}\|_{L^2}$: expanding $(\sum_{j=1}^n H_j + 1)^{ns} \prod_{j=1}^n \psi_j$ gives at most $(n+1)^{ns} \max_{\sum m_j \le ns} \prod_j \|H_j^{m_j} \psi_j\|_{L^2}$, whose logarithm is $O_s(n \ln n) + (2s+2) n k^2$; setting $k(n) = \lfloor \frac{\ln n}{4(s+1)} \rfloor$ yields margin $\ge \frac{1}{8(s+1)} n (\ln n)^2 - O_{s,\beta}(n \ln n) \to +\infty$.
- **Product-form bound $(E0'')$** [KQR21, Sec. 9.2.2]: $\prod_{j=1}^n |\psi_j|_r \le |f_{n,k}|_{nr}$, so $(E0'')$ fails even more strongly.
- **Pointwise real-analytic growth bound `(LG)`** [Sch98]: evaluating $S_n(a_1, \dots, a_n)$ at the grid centers (where $|a_i - a_j| \ge h = (\sqrt{2} q m_k)^{-1}$) violates $|S_n(x)| \le \alpha' (n!)^{\beta'} (1 + \sum|x_j| + \sum_{i<j}|x_i - x_j|^{-1})^{n s'}$ by the identical $\exp(\Omega_{s'}(n (\ln n)^2))$ margin.

*(Remark on stronger growth violations.)* Replacing $m_k = e^{k^2}$ by $m_k = \exp(k (\ln(k+2))^2)$ still satisfies $\ln m_k \gg k \ln k$ (preserving Part 1–3 verbatim) while pushing the violation of $(E0')$ to $\exp\bigl(n \ln n \cdot \exp(c_s \sqrt{\ln n})\bigr)$, which beats $\exp(n (\ln n)^M)$ for every fixed $M > 0$.

### 5.5. Comparison with Jaffe (1965) and Smirnov–Soloviev (`arXiv:math-ph/0010001v3`): Massive 2D Single-Field Wick Entire Series vs. the Independent-Mass Tower

To place Theorem 3.1 in exact historical and structural context, we compare it with the classical class of normally ordered entire functions of a **single** massive free scalar field $\phi$ of mass $m > 0$ in $d = 2$,
$$
\varphi(x) = \sum_{k=0}^\infty d_k :\!\phi(x)^k\!:
\tag{5.10}
$$
analyzed by Jaffe [Jaf65] and Smirnov–Soloviev [SS01, Section 1 and Eq. (12)]. As recalled in [SS01, Section 1], Jaffe [Jaf65] proved that in $d = 2$, normally ordered entire functions of exponential type of a massive free scalar field $\phi$ are well-defined operator-valued tempered distributions in the Borchers class of $\phi$, satisfying all Wightman axioms (with strict mass gap and cluster decomposition). By Wick's theorem, as recorded in [SS01, Eq. (12)], the $n$-point vacuum expectation value of (5.10) is given by the multi-index series
$$
\langle \Psi_0, \varphi(x_1) \cdots \varphi(x_n) \Psi_0 \rangle = \sum_{K} D_K \, W^K, \qquad
W^K := \prod_{1 \le j < \ell \le n} w(x_j - x_\ell)^{k_{j\ell}}, \qquad
D_K := \frac{\kappa!}{K!} \prod_{j=1}^n d_{\kappa_j},
\tag{5.11}
$$
where $K = (k_{j\ell})_{1 \le j < \ell \le n} \in \mathbb{Z}_{\ge 0}^{\binom{n}{2}}$, $\kappa_j := \sum_{\ell \neq j} k_{j\ell}$ is the total number of contractions incident to vertex $j$, $\kappa! := \prod_{j=1}^n \kappa_j!$, and $K! := \prod_{1 \le j < \ell \le n} k_{j\ell}!$.

**Proposition 5.2 (Violation of $(E0')$ and Sub-Polynomial Singularities for the Single-Field Wick Series $d_{2k} = 1/((2k)!)^2$).**
*Let $\phi$ be a single real massive free scalar field of mass $m > 0$ in $d = 2$, and define the even Wick entire series*
$$
\varphi_{\mathrm{Wick}}(x) := \sum_{k=1}^\infty d_{2k} :\!\phi(x)^{2k}\!:, \qquad d_{2k} := \frac{1}{((2k)!)^2} \quad (d_0 = d_{2k+1} = 0).
\tag{5.12}
$$
*Then:*
1. *(Wightman axioms & sub-polynomial Euclidean singularities)* $\varphi_{\mathrm{Wick}}$ *is an entire function of order $\rho = \frac{1}{2} < 1$ (minimal exponential type), hence defines a tempered massive Hermitian scalar Wightman field in $d = 2$ by Jaffe [Jaf65] (and directly by Lemma 4.1). Its Euclidean Schwinger functions*
   $$
   S_n^{\mathrm{Wick}}(x_1, \dots, x_n) = \sum_{\substack{K \in \mathbb{Z}_{\ge 0}^{\binom{n}{2}} \\ \text{all } \kappa_j \ge 2 \text{ even}}} \frac{1}{K!\,\kappa!} \prod_{1 \le j < \ell \le n} G_m(x_j - x_\ell)^{k_{j\ell}}
   \tag{5.13}
   $$
   *are real-analytic on $\mathbb{R}^{2n}_{\neq}$ and have sub-polynomial diagonal singularities:*
   $$
   0 < S_n^{\mathrm{Wick}}(x_1, \dots, x_n) \le I_0\!\left(2\sqrt{M_m(\delta)}\right)^{\binom{n}{2}} \le \exp\!\left(2\binom{n}{2}\sqrt{M_m(\delta)}\right) = O_{n,\varepsilon}(\delta^{-\varepsilon}) \qquad \forall\, \varepsilon > 0,
   \tag{5.14}
   $$
   *where $\delta := \min_{j < \ell} |x_j - x_\ell|$ and $M_m(\delta) := \frac{1}{2\pi} K_0(m\delta) = O_m(1 + \ln_+(1/\delta))$. In particular, $S_n^{\mathrm{Wick}} \in L^1_{\mathrm{loc}}(\mathbb{R}^{2n}) \cap \mathcal{S}'(\mathbb{R}^{2n})$ satisfies $(E0)$–$(E4)$.*
2. *(Violation of $(E0')$ via positive bipartite contractions)* *For every integer $s \ge 1$ and constants $\alpha, \beta > 0$, placing $n = 2r$ disjoint bumps $f_n = \bigotimes_{j=1}^n \psi_j \in C_c^\infty(\mathbb{R}^{2n}_{\neq})$ (as in Section 5.2 with fixed box side $L := 1/(\sqrt{2} m)$ independent of $k$, so $\ln(\alpha (n!)^\beta |f_n|_{ns}) = O_{s,\beta,m}(n \ln n)$) yields*
   $$
   S_n^{\mathrm{Wick}}(f_n) \ge \frac{(nk)!}{((2k)!)^{2n}} \, \kappa_0^{nk} \qquad \forall\, k \ge 1,
   \tag{5.15}
   $$
   *and choosing $k = k(n) := \lfloor (\frac{e^2 \kappa_0}{16} n)^{1/3} \rfloor$ gives*
   $$
   \ln\!\left(\frac{S_n^{\mathrm{Wick}}(f_n)}{\alpha (n!)^\beta \, |f_n|_{ns}}\right) \ge c_0 \, n^{4/3} - O_{s,\beta,m}(n \ln n) \longrightarrow +\infty, \qquad c_0 := \left(\frac{e^2 \kappa_0}{16}\right)^{1/3} \approx 0.3139 > 0.
   \tag{5.16}
   $$

*Proof.*
(1) Substituting $d_{\kappa_j} = (\kappa_j!)^{-2}$ into (5.11) gives $D_K = \frac{\kappa!}{K!} (\kappa!)^{-2} = (K!\,\kappa!)^{-1}$. For every vertex $j$, supermultiplicativity of factorials yields $\kappa_j! = (\sum_{\ell \neq j} k_{j\ell})! \ge \prod_{\ell \neq j} k_{j\ell}!$, and taking the product over $j = 1, \dots, n$ gives $\kappa! \ge (K!)^2 \ge K!$. Hence $(K!\,\kappa!)^{-1} \le (K!)^{-3} \le (K!)^{-2}$. Dropping the parity constraint on $\kappa_j$ and bounding every $G_m(x_j - x_\ell) \le M_m(\delta)$ yields
$$
S_n^{\mathrm{Wick}}(x) \le \sum_{K \in \mathbb{Z}_{\ge 0}^{\binom{n}{2}}} \prod_{1 \le j < \ell \le n} \frac{M_m(\delta)^{k_{j\ell}}}{(k_{j\ell}!)^2} = \left(\sum_{k=0}^\infty \frac{M_m(\delta)^k}{(k!)^2}\right)^{\binom{n}{2}} = I_0\!\left(2\sqrt{M_m(\delta)}\right)^{\binom{n}{2}} \le \exp\!\left(2\binom{n}{2}\sqrt{M_m(\delta)}\right),
$$
since $I_0(u) = \sum_{k=0}^\infty \frac{(u/2)^{2k}}{(k!)^2} \le \sum_{k=0}^\infty \frac{u^k}{k!} = e^u$. Because $\sqrt{M_m(\delta)} = O_m(\sqrt{1 + \ln_+(1/\delta)}) \ll \varepsilon \ln(1/\delta)$ as $\delta \downarrow 0$, (5.14) follows. (Temperedness of $W_n^{\mathrm{Wick}}$ also follows directly from Lemma 4.1: for fixed $n$ and total edge count $E = \frac{1}{2}\sum_{j=1}^n \kappa_j$, convexity of $x \mapsto x\ln x$ gives $\prod_{j=1}^n \kappa_j! \ge ((2E/n)!)^n$, so $(\kappa!)^{-2} \le C_n^E (2E)^{-4E}$, overwhelming the multigraph and phase-space factors $(2E-1)!! (E/(2\pi e))^E \le C^E (2E)^{2E}$ super-exponentially.)

(2) Every term of (5.13) is strictly positive on $\mathbb{R}^{2n}_{\neq}$. For $n = 2r$ and any $k \ge 1$, restrict the sum in (5.13) to bipartite matrices $K$ between $L = \{1, \dots, r\}$ and $R = \{r+1, \dots, 2r\}$ (i.e. $k_{ii'} = k_{r+j,r+j'} = 0$) whose row and column sums are all equal to $2k$. Grouping the $(2rk)! = (nk)!$ bijections between the $2rk$ labelled half-edges of $L$ and the $2rk$ labelled half-edges of $R$ by their $r \times r$ contingency matrix $K = (k_{i, r+j})$ yields the exact identity
$$
\sum_{\substack{K \text{ bipartite} \\ \kappa_v = 2k \;\forall v}} \frac{\kappa!}{K!} = (2rk)! = (nk)!,
\tag{5.17}
$$
because each matrix $K$ arises from $\prod_{i=1}^r \frac{(2k)!}{\prod_j k_{i,r+j}!} \cdot \prod_{j=1}^r \frac{(2k)!}{\prod_i k_{i,r+j}!} \cdot \prod_{i,j} k_{i,r+j}! = \frac{((2k)!)^{2r}}{K!} = \frac{\kappa!}{K!}$ half-edge bijections. Since $G_m(x_i - x_j) \ge \kappa_0 = \frac{1}{2\pi} K_0(1)$ on $[0, 1/(\sqrt{2}m)]^2$ and $\prod_{v=1}^n d_{2k} = ((2k)!)^{-2n}$, we obtain (5.15). Using $(nk)! \ge (nk/e)^{nk}$ and $(2k)! \le 2ek(2k/e)^{2k}$ gives
$$
\ln S_n^{\mathrm{Wick}}(f_n) \ge nk \ln\!\left(\frac{e^3 \kappa_0 \, n}{16 k^3}\right) - 2n \ln(2ek).
$$
For $k(n) := \lfloor (\frac{e^2 \kappa_0}{16} n)^{1/3} \rfloor$ (valid for all sufficiently large even $n$), $\frac{e^3 \kappa_0 n}{16 k(n)^3} \ge e$, yielding $\ln S_n^{\mathrm{Wick}}(f_n) \ge n k(n) - 2n \ln(2e k(n)) \ge c_0 n^{4/3} - O(n \ln n)$. Because the box side $L = 1/(\sqrt{2}m)$ is independent of $k$, the exact estimate (5.4)–(5.5) with $m_k$ replaced by $m$ gives $\ln(\alpha (n!)^\beta |f_n|_{ns}) = O_{s,\beta,m}(n \ln n)$, proving (5.16). $\square$

**Precise new contribution of Theorem 3.1 relative to [Jaf65, SS01].** Proposition 5.2 shows that the bare failure of $(E0')$ in $d = 2$ (with sub-polynomial fixed-order Euclidean singularities) already occurs inside Jaffe's massive 2D single-field Wick entire-field class via Smirnov–Soloviev's expansion (5.11)—a consequence that had not been explicitly noted in the OS-equivalence reviews [Zin95, Sch98, Sum12, KQR21, AMT24]. Theorem 3.1's independent-mass Wick-power tower $\Phi = \sum_{k=1}^\infty ((2k)!)^{-1/2} :\!\phi_k^{2k}\!:$ with $m_k = e^{k^2}$ contributes three distinct structural advances beyond the single-field Wick entire class:

| Feature | Single-field Wick entire series [Jaf65, SS01] ($d_{2k} = ((2k)!)^{-2}$, fixed mass $m$) | Independent-mass Wick-power tower (Theorem 3.1, $c_k = ((2k)!)^{-1/2}$, $m_k = e^{k^2}$) |
| :--- | :--- | :--- |
| Cross-degree contractions | Present (all mixed-degree $\kappa_1, \dots, \kappa_n$ interact via $W^K$) | **Absent** (exact partition decomposition (2.4) over decoupled sectors $\mathcal{F}(\phi_k)$) |
| Coefficient decay required for temperedness | Rapid decay ($d_{2k} \ll ((2k)!)^{-1}$; $c_k = ((2k)!)^{-1/2}$ is *not* tempered for a single field) | Slow decay $c_k = ((2k)!)^{-1/2}$ stabilized purely by super-exponential mass separation $m_k = e^{k^2}$ |
| Scale structure & $(E0')$-violation tuning | Fixed UV scale $1/m$; fixed-box violation $\exp(\Omega(n^{4/3}))$ for $d_{2k} = ((2k)!)^{-2}$ | Decoupled UV scales $1/m_k$ allow dialing the $(E0')$-violation smoothly down to $\exp\bigl(\frac{1}{4(s+2)} n (\ln n)^2\bigr)$ (or $\exp(n (\ln n)^{1+\eta})$ for $m_k = \exp(k^{1+1/\eta})$), probing the sharp boundary of $(E0')$ |
| Hilbert-space / spectral structure | Single-field Borchers class on $\mathcal{F}(\phi)$, single mass threshold $2m$ | Infinite tensor product $\bigotimes_{k=1}^\infty (\mathcal{F}(\phi_k), \Omega_k)$ with decoupled mass thresholds $2m_k$ |

Together, Theorem 3.1 and Proposition 5.2 give a complete, transparent account of how $d = 2$ logarithmic phase space breaks $(E0')$ both via single-field Wick entire functions and via decoupled multi-mass Wick towers.

---

## 6. Companion Results and Structural Negative Controls

### 6.1. Generalized Free Fields Always Satisfy Linear Growth in Every $d \ge 2$

**Proposition 6.1.** *Let $\phi$ be any real generalized free scalar Wightman field on $\mathbb{R}^{1,d-1}$ ($d \ge 2$) with tempered Källén–Lehmann measure $\rho$ on $[0, \infty)$. Then its Schwinger functions $\{S_n\}_{n \ge 0}$ satisfy the Osterwalder–Schrader linear growth condition $(E0')$.*

*Proof.* Since $W_2 \in \mathcal{S}'(\mathbb{R}^{2d})$ is tempered, $\int_0^\infty (1+m^2)^{-M} d\rho(m^2) < \infty$ for some $M \in \mathbb{N}$ (and in $d = 2$, $\rho(\{0\}) = 0$ and $\int_{(0,1)} |\ln m| \, d\rho(m^2) < \infty$). For $x \in \mathbb{R}^d \setminus \{0\}$, $S_2(x) = c_0 + \int_0^\infty G_m^{(d)}(x) d\rho(m^2)$, where $G_m^{(d)}(x) = (2\pi)^{-d/2} (m/|x|)^{(d-2)/2} K_{(d-2)/2}(m|x|)$ satisfies $G_m^{(d)}(x) \le C_d (|x|^{-(d-2)} + \ln_+(1/(m|x|)) + 1) e^{-m|x|/2}$ for $m \ge 1$ and $G_m^{(d)}(x) \le C_d |x|^{-(d-2)}$ ($d \ge 3$) or $C_2(1 + |\ln m|)(1 + |x|^{-1})$ ($d = 2$) for $m \in (0, 1)$. Using $m^{2M} e^{-m|x|/2} \le (4M/e)^{2M} |x|^{-2M}$, there exist $A > 0$ and an integer $r \ge 1$ such that
$$
0 \le S_2(x) \le A (1 + |x|^{-r}) \qquad \forall\, x \in \mathbb{R}^d \setminus \{0\}.
$$
Now let $f \in {}^0\mathcal{S}(\mathbb{R}^{2nd})$. By Wick's theorem, $S_{2n}(x) = \sum_{P} \prod_{j=1}^n S_2(x_{i_j} - x_{l_j})$ summed over all $(2n-1)!!$ pairings $P = \{(i_1, l_1), \dots, (i_n, l_n)\}$ ($S_{2n+1} = 0$). Fix a pairing $P$ and change variables to $u_j = x_{i_j} - x_{l_j}$, $v_j = x_{l_j}$ ($j = 1, \dots, n$, Jacobian $1$), so $x_{i_j} = v_j + u_j$, $x_{l_j} = v_j$, and let $g(u, v) := f(x(u, v))$. Note that $\partial_{u_j}^{\alpha_j} g(u, v) = (\partial_{x_{i_j}}^{\alpha_j} f)(x(u, v))$. For $J := \{j \in \{1, \dots, n\} : |u_j| < 1\}$, iterating the $r$-th order integral radial Taylor remainder along $\tau_j \mapsto \tau_j u_j$ independently for each $j \in J$ (using that $g$ vanishes with all derivatives whenever $u_j = 0$, together with $\sum_{|\alpha_j| = r} \frac{r!}{\alpha_j!} |u_j^{\alpha_j}| = (\sum_{a=1}^d |u_{j,a}|)^r \le d^{r/2} |u_j|^r$ and $\int_0^1 \frac{(1-\tau)^{r-1}}{(r-1)!}\,d\tau = \frac{1}{r!}$) gives
$$
|g(u, v)| \le \left(\prod_{j \in J} \frac{d^{r/2}}{r!} |u_j|^r\right) \sup_{t \in [0,1]^J} \sup_{|\alpha_j| = r} \left|\left(\prod_{j \in J} \partial_{x_{i_j}}^{\alpha_j}\right) f(x(t \odot u, v))\right|,
$$
where $(t \odot u)_j := t_j u_j$ for $j \in J$ and $(t \odot u)_j := u_j$ (i.e. $t_j = 1$) for $j \notin J$.

To compare weights cleanly across all $n$ pairs, we bound each pair individually and take their product (note that one may *not* naively sum the pair inequality into $1 + |x(u,v)|^2 \le 3(1 + |x(t\odot u, v)|^2)$, which fails already for $n = 4$ pairs with $v_j = (0, j/100)$, $u_j = (0.9, 0)$, $t_j = 0.1$, where $1 + |x(u,v)|^2 = 4.246 > 3.1152 = 3(1 + |x(t\odot u, v)|^2)$). For each $j \in J$ ($|u_j| < 1$) and $t_j \in [0, 1]$, we have $|v_j + u_j|^2 + |v_j|^2 \le 2|v_j|^2 + 2|u_j|^2 + |v_j|^2 < 3|v_j|^2 + 2$, whence
$$
1 + |x_{i_j}|^2 + |x_{l_j}|^2 = 1 + |v_j + u_j|^2 + |v_j|^2 \le 3(1 + |v_j|^2) \le 3\bigl(1 + |v_j + t_j u_j|^2 + |v_j|^2\bigr);
$$
for $j \notin J$ ($t_j = 1$), the same inequality holds trivially with factor $1 \le 3$. Taking the product over $j = 1, \dots, n$, raising to the power $d + 1$, and applying the arithmetic-geometric mean inequality to the $n$ quantities $a_j := 1 + |v_j + t_j u_j|^2 + |v_j|^2 \ge 1$ (whose sum is $n + |x(t \odot u, v)|^2$) yields
$$
\prod_{j=1}^n \bigl(1 + |x_{i_j}|^2 + |x_{l_j}|^2\bigr)^{d+1}
\le 3^{n(d+1)} \prod_{j=1}^n \bigl(1 + |v_j + t_j u_j|^2 + |v_j|^2\bigr)^{d+1}
\le 3^{n(d+1)} \left(1 + \frac{|x(t \odot u, v)|^2}{n}\right)^{n(d+1)}
\le 3^{n(d+1)} \bigl(1 + |x(t \odot u, v)|^2\bigr)^{n(d+1)}.
$$
Set $s := r + d + 1$, so the total derivative order satisfies $|J| r \le n r \le 2 n s$ and the Schwartz weight exponent satisfies $ns \ge n(d+1)$. Inverting the product bound gives
$$
\bigl(1 + |x(t \odot u, v)|^2\bigr)^{-ns} \le \bigl(1 + |x(t \odot u, v)|^2\bigr)^{-n(d+1)} \le 3^{n(d+1)} \prod_{j=1}^n \bigl(1 + |x_{i_j}|^2 + |x_{l_j}|^2\bigr)^{-(d+1)}.
$$
Multiplying by $\prod_{j=1}^n (1 + |u_j|^{-r}) \prod_{j \in J} |u_j|^r \le 2^n$ cancels every singularity $|u_j|^{-r}$, and integrating over $\mathbb{R}^{2nd}$ (using $\int_{\mathbb{R}^{2d}} (1 + |z|^2)^{-(d+1)} d^{2d}z = \pi^d / d!$) yields
$$
|S_{2n}(f)| \le (2n-1)!! \left(2 A \, 3^{d+1} \frac{d^{r/2}}{r!} \frac{\pi^d}{d!}\right)^n |f|_{2n \cdot s}.
$$
Since $(2n-1)!! \, C^n \le \alpha ((2n)!)^1$, $(E0')$ holds. $\square$

### 6.2. Why the Wick-Power Tower Requires $d = 2$ (Sharp Dimensional Obstruction)

**Proposition 6.2.** *In spacetime dimension $d \ge 3$, for any sequences $c_k > 0$, $m_k > 0$, and integers $N_k \to \infty$, the infinite sum $W_2 = \sum_{k=1}^\infty c_k^2 N_k! \, (\Delta_+(\cdot; m_k))^{N_k}$ cannot define a tempered distribution in $\mathcal{S}'(\mathbb{R}^{2d})$.*

*Proof.* In momentum space, $\widehat{W_2}(P) = \sum_{k=1}^\infty c_k^2 N_k! \, \Omega_{N_k}^{(d)}(P^2; m_k)$ is a sum of non-negative Lorentz-invariant measures on $\overline{V_+}$. For each fixed $k$ and $\Lambda \ge 2 N_k m_k$, restricting each of the $N_k$ spatial momenta to $|p_j| \le \Lambda / (2 N_k)$ ensures $\sum_{j=1}^{N_k} \sqrt{|p_j|^2 + m_k^2} \le \Lambda$, yielding
$$
\int_{P^0 \le \Lambda} \Omega_{N_k}^{(d)}(P^2; m_k) \, d^dP \ge \left(\int_{|p| \le \Lambda/(2N_k)} \frac{d^{d-1}p}{(2\pi)^{d-1} \, 2\sqrt{|p|^2 + m_k^2}}\right)^{N_k} \ge c_{d, N_k} \, \Lambda^{(d-2) N_k}.
$$
Because every term in $\widehat{W_2}$ is non-negative and $c_k > 0$, for any fixed polynomial degree $M$ choosing a single $k$ with $(d-2) N_k > M$ gives $\int_{P^0 \le \Lambda} \widehat{W_2}(P) \, d^dP \gg \Lambda^M$ as $\Lambda \to \infty$, contradicting the polynomial boundedness of any positive tempered measure. $\square$

*(Scope note.)* Theorem 3.1 completely settles PC-4049 in the negative by exhibiting a genuine relativistic Wightman QFT (in $d = 2$) whose Schwinger functions violate $(E0')$. Whether a separate non-Wick-tower counterexample exists specifically in $d \ge 3$ remains an interesting follow-up question beyond PC-4049, as any such construction in $d \ge 3$ must keep UV scaling dimensions uniformly bounded across sectors (unlike free-field Wick powers).

---

## 7. Numerical Verification

The accompanying standalone pure-Python 3 verification script `verify.py` independently verifies every quantitative ingredient of the proof (`python3 -u -B -I -W error verify.py`, runtime $< 1$ s):
1. $K_0(1) = 0.4210244382407082$ (integral vs. Frobenius series agreement $1.7 \times 10^{-16}$), $\kappa_0 = 0.0670081205 > 0.067$, monotonicity, and $K_0(u) \le \sqrt{\pi/(2u)} e^{-u}$;
2. exact loopless multigraph enumeration $|\mathcal{G}(m, 2k)|$ via inclusion-exclusion matching $(2rk)! \le |\mathcal{G}(2r, 2k)| \le (2mk-1)!!$ for small $(m, k)$ and elementary factorial bounds up to $M = 500$;
3. Gevrey-2 bump constant $I_\eta = 0.4439938162 > 1/4$, Cauchy real-part bound $\operatorname{Re}(1/(1-z^2)) \ge \frac{1}{9(1-|t|)}$ on $|z-t| = (1-|t|)/2$, and exact ODE derivative verification $\|\eta^{(m)}\|_\infty \le 18^m (m!)^2$ for $m \le 16$;
4. $\operatorname{arsinh}(u) \le \ln(3u) \le (E/e)(3u)^{1/E}$ and super-exponential convergence of $\sum_{k=1}^\infty M(m, k)$ for $m = 2, 3, 4, 5, 6, 8, 10$;
5. explicit positive log-violation margins (including finite integer witness $n = 2^{91}, k = 10$ for $(s, \alpha, \beta) = (1, 10^{10}, 1)$ with exact log-margin $+8.77 \times 10^{27}$) and asymptotic convergence of the coefficient to $1/(4(s+2))$;
6. both negative controls, including explicit reproduction of the 4-pair counterexample ($v_j = (0, j/100), u_j = (0.9, 0), t_j = 0.1$) to the old summed weight inequality ($4.246 > 3.1152$) together with verification of the repaired Proposition 6.1 product-weight estimate across multi-pair configurations, and Proposition 6.2 phase-space UV exponent $0.11$ in $d=2$ vs. $1.00$ in $d=3$ and $2.00$ in $d=4$;
7. Proposition 5.2 verification for the Jaffe / Smirnov–Soloviev single-field massive 2D Wick entire series $d_{2k} = 1/((2k)!)^2$: exact bipartite combinatorial identity $\sum_K \kappa!/K! = (2rk)!$, factorial bound $\kappa! \ge (K!)^2$, sub-polynomial singularity bound $I_0(2\sqrt{M_m(\delta)})^{\binom{n}{2}}$, and asymptotic $\Omega(n^{4/3})$ $(E0')$-violation margin converging to $c_0 = (e^2 \kappa_0 / 16)^{1/3} \approx 0.3139$.

---

## References

*Directly opened primary arXiv sources:*
- **[SS01]** A. G. Smirnov and M. A. Soloviev, *Test function space for Wick power series*, Theor. Math. Phys. **127** (2001), 632–645, https://arxiv.org/abs/math-ph/0010001v3 (Section 1 and Eq. (12)).
- **[Zin95]** Yu. M. Zinoviev, *Equivalence of the Euclidean and Wightman field theories*, Comm. Math. Phys. **174** (1995), 1–28, https://arxiv.org/abs/hep-th/9408009.
- **[Sch98]** A. U. Schmidt, *Euclidean reconstruction in quantum field theory: between tempered distributions and Fourier hyperfunctions*, https://arxiv.org/abs/math-ph/9811002.
- **[Sum12]** S. J. Summers, *A perspective on constructive quantum field theory*, https://arxiv.org/abs/1203.3991.
- **[KQR21]** P. Kravchuk, J. Qiao, and S. Rychkov, *Distributions in CFT. Part II. Minkowski space*, JHEP **08** (2021) 094, https://arxiv.org/abs/2104.02090 (Sec. 9.2.2).
- **[AMT24]** M. S. Adamo, Y. Moriwaki, and Y. Tanimoto, *Osterwalder–Schrader axioms for unitary full vertex operator algebras*, https://arxiv.org/abs/2407.18222 (Sec. 2.5).

*Foundational works referenced via the primary sources above:*
- **[Jaf65]** A. Jaffe, *Entire functions of the free field*, Ann. Phys. **32** (1965), 127–156 (cited via [SS01, Section 1 & Ref. 1]).
- **[OS73]** K. Osterwalder and R. Schrader, *Axioms for Euclidean Green's functions*, Comm. Math. Phys. **31** (1973), 83–112.
- **[OS75]** K. Osterwalder and R. Schrader, *Axioms for Euclidean Green's functions. II*, Comm. Math. Phys. **42** (1975), 281–305.
- **[SW64]** R. F. Streater and A. S. Wightman, *PCT, Spin and Statistics, and All That*, Benjamin, 1964.
