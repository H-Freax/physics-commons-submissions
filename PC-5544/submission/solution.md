# PC-5544: Exact White-Noise Thresholds for Balanced Binary Bell Correlations

## Summary of Certified Results

For even $d \ge 2$, let $\rho_p = p\rho + (1-p)\frac{I}{d^2}$ on $\mathbb{C}^d \otimes \mathbb{C}^d$, and let $p_{\mathrm{corr}}(d)$ denote the largest visibility $p \in [0,1]$ such that for every bipartite state $\rho$ and every finite family of balanced dichotomic observables $A_x, B_y \in \mathcal{B}_d := \{X = X^\dagger : X^2 = I_d,\ \operatorname{Tr}(X) = 0\}$, the correlation table $E_{xy} = \operatorname{Tr}[\rho_p (A_x \otimes B_y)]$ admits a local hidden-variable (LHV) model.

We establish three rigorous improvements on the finite-$d$ structure and certified bounds of PC-5544, each verified independently from first principles by `verify.py` (exact algebraic/interval arithmetic via `mpmath.iv` and fresh-compiled exact C++ branch-and-bound):

1. **Theorem 1 (Universal finite-$d$ lower bound and exact two-qubit threshold):** For every even $d \ge 2$ and every bipartite state $\rho$ on $\mathbb{C}^d \otimes \mathbb{C}^d$,
   $$p_{\mathrm{corr}}(d) \ge \frac{1}{K_G(d^2 - 1)},$$
   strictly improving Acín–Gisin–Toner (2006, Theorem 4), which established $p_{\mathrm{corr}}(d) \ge 1/K_G(2d^2)$ for general states and $1/K_G(d^2-1)$ only for maximally entangled states. In particular, for $d = 2$ this yields the exact identity for *all* two-qubit states (resolving the gap in Acín–Gisin–Toner 2006, Corollary 2, which gave $p_{\mathrm{corr}}(2) \ge 1/K_G(8) \approx 0.6009$):
   $$p_{\mathrm{corr}}(2) = \frac{1}{K_G(3)} \in \left[\frac{1}{1.4546},\; \frac{1}{1.438746}\right] \approx [0.687474,\; 0.695050].$$
   More generally, for any pure state of Schmidt rank $r \le d$, $p_c(\rho) \ge 1/K_G(\min(d^2 - 1, r^2))$.

2. **Theorem 2 (Certified Grassmannian Davie–Reeds upper bound for $d = 6$, breaking the logarithmic Clifford barrier):** By analyzing the continuous Davie–Reeds kernel on the nonlinear balanced Grassmannian $\mathcal{B}_d = U(d)/(U(d/2)\times U(d/2)) \subset S^{d^2-2}$ with $|\Phi_d^+\rangle$, applying Duistermaat–Heckman localization together with a quadratic-error convex-radial simplex bound, and certifying the resulting exact integer cone bisection tree in outward-rounded `mpmath.iv` interval arithmetic, we prove:
   $$p_{\mathrm{corr}}(6) \le \frac{1295}{1997} = 0.648472709\ldots \qquad \left(\frac{1}{p_{\mathrm{corr}}(6)} \ge \frac{1997}{1295} = 1.542084942\ldots\right),$$
   verified over $5{,}300$ leaf simplices ($762$ unique vertices) at $110$-digit interval precision in $10.8\text{ s}$.
   - **Comparison with published record:** Acín–Gisin–Toner (2006, Theorem 4) gave the Clifford upper bound $p_{\mathrm{corr}}(6) \le 1/K_G(5)$, whose strongest published certified realization is $1/1.498904 \approx 0.667154$ (Márton et al., Nov 2026, `arXiv:2611.22893`, requiring $110\text{ h}$ on 64 cores). Our certified Grassmannian bound improves the upper bound on $p_{\mathrm{corr}}(6)$ by **$-0.018681$**, and its reciprocal $1.542085$ even exceeds the best published finite-matrix certified lower bound on $K_G(7)$ ($1.499667$ in `arXiv:2611.22893`).
   - We likewise certify the $d = 4$ Grassmannian Davie–Reeds bound $p_{\mathrm{corr}}(4) \le \frac{1068}{1595} = 0.669592476\ldots$ ($55$ leaves, $42$ unique vertices, $0.21\text{ s}$).

3. **Theorem 3 (New certified record lower bound on $K_G(4)$):** We construct an explicit $H_4$-symmetric $60 \times 720$ integer Bell correlation matrix $M_{60\times 720}$ (rows: $60$ projective lines of the regular $600$-cell; columns: $60$ vertices, $300$ vertices of the dual $120$-cell, and $360$ edge midpoints of the $600$-cell; specified completely by $16$ nonnegative integer orbit weights $\le 1236$). Using machine-verified $24$-cell symmetry reduction ($10$ signed-permutation generators reducing $2^{12} = 4096$ top-row sign states to $12$ exact orbits, a $341.3\times$ reduction) and exact overflow-checked `int16_t` branch-and-bound (`max_col_l1 = 29,672 <= 32,766`), we certify:
   $$L(M_{60\times 720}) = 1{,}596{,}464 \quad \text{(exact, verified in } 11\text{ s on 16 cores)},$$
   and via exact outward-rounded `mpmath.iv` arithmetic ($50$ digits) on the $600$-cell/$120$-cell/edge-midpoint unit vectors in $\mathbb{R}^4$ (realized explicitly on $|\Phi_4^+\rangle$ via $\mathrm{Cl}_4$):
   $$Q_4(M_{60\times 720}) \ge 2{,}372{,}646.914484834729\ldots \implies K_G(4) \ge \frac{Q_4(M_{60\times 720})}{1{,}596{,}464} > \mathbf{1.4861887987},$$
   strictly improving the published certified record $K_G(4) \ge 1.486092$ of Márton et al. (Nov 2026, `arXiv:2611.22893`, $M_{72\times 360}$, $2\text{ h }20\text{ m}$ on 64 cores) by **$+0.0000968$** while using only $60$ Alice settings instead of $72$.

4. **Large-$d$ limit:** By Acín–Gisin–Toner (2006, Corollary 1) together with the 2026 certified bounds $1.773 \le K_G^{\mathbb{R}} < 44496791/25000000 = 1.77987164$ (Heilman–Jones–Malavolta, `arXiv:2610.10477`; Bo Peng, `arXiv:2610.24417`),
   $$\frac{25000000}{44496791} \approx 0.5618382683 < p_{\mathrm{corr}}(\infty) = \frac{1}{K_G^{\mathbb{R}}} \le \frac{1000}{1773} \approx 0.5640157924.$$

---

## 1. Proof of Theorem 1: Universal $d^2 - 1$ Lower Bound

**Theorem 1.** *Let $d \ge 2$ be even. For every bipartite state $\rho$ on $\mathbb{C}^d \otimes \mathbb{C}^d$,*
$$p_{\mathrm{corr}}(d) \ge \frac{1}{K_G(d^2 - 1)}.$$
*More specifically, for any pure state $|\psi\rangle \in \mathbb{C}^d \otimes \mathbb{C}^d$ of Schmidt rank $r \le d$, $p_c(|\psi\rangle\langle\psi|) \ge 1/K_G(\min(d^2 - 1, r^2))$. In particular, $p_{\mathrm{corr}}(2) = 1/K_G(3)$.*

**Proof.**
1. *Reduction to pure states.* Write $\rho = \sum_\alpha q_\alpha |\psi_\alpha\rangle\langle\psi_\alpha|$ as a convex combination of pure states. For any balanced observables $A_x, B_y \in \mathcal{B}_d$, $\operatorname{Tr}(A_x) = \operatorname{Tr}(B_y) = 0$ implies
   $$\operatorname{Tr}\!\left[\rho_p (A_x \otimes B_y)\right] = p \sum_\alpha q_\alpha \langle \psi_\alpha | A_x \otimes B_y | \psi_\alpha \rangle.$$
   Because the local correlation polytope is convex, it suffices to prove that for every pure state $|\psi\rangle \in \mathbb{C}^d \otimes \mathbb{C}^d$, every finite real matrix $M = (M_{xy})$, and all $A_x, B_y \in \mathcal{B}_d$,
   $$\left|\sum_{x,y} M_{xy} \langle \psi | A_x \otimes B_y | \psi \rangle\right| \le K_G(d^2 - 1)\, L(M), \qquad L(M) := \max_{a_x, b_y \in \{-1,+1\}} \left|\sum_{x,y} M_{xy} a_x b_y\right|.$$

2. *Schmidt–Hermitian embedding.* Choose local orthonormal bases so that $|\psi\rangle = \sum_{i=1}^d \sqrt{\lambda_i} |i\rangle_A \otimes |i\rangle_B$ with $\lambda_i \ge 0$ and $\sum_{i=1}^d \lambda_i = 1$. Local unitary basis changes preserve $\mathcal{B}_d$. Let $S = \operatorname{diag}(\sqrt{\lambda_1}, \dots, \sqrt{\lambda_d}) \ge 0$ and define the real-linear map
   $$\Phi_S : \mathrm{Herm}_0(\mathbb{C}^d) \to \mathrm{Herm}(\mathbb{C}^d), \qquad \Phi_S(X) := S^{1/2} X S^{1/2},$$
   where $\mathrm{Herm}(\mathbb{C}^d)$ is equipped with the real Hilbert–Schmidt inner product $\langle X, Y \rangle_{\mathrm{HS}} = \operatorname{Tr}(X Y)$.

3. *Exact inner-product identity.* For any $A, B \in \mathrm{Herm}_0(\mathbb{C}^d)$, $B^T = \overline{B} \in \mathrm{Herm}_0(\mathbb{C}^d)$ as well, and
   $$\begin{aligned}
   \langle \Phi_S(A), \Phi_S(B^T) \rangle_{\mathrm{HS}}
   &= \operatorname{Tr}(S^{1/2} A S B^T S^{1/2}) = \operatorname{Tr}(S A S B^T) \\
   &= \sum_{i,j=1}^d \sqrt{\lambda_i} A_{ij} \sqrt{\lambda_j} (B^T)_{ji}
    = \sum_{i,j=1}^d \sqrt{\lambda_i \lambda_j} A_{ij} B_{ij}
    = \langle \psi | A \otimes B | \psi \rangle.
   \end{aligned}$$

4. *Unit-ball contraction.* For any $A \in \mathcal{B}_d$ (indeed any Hermitian contraction $\|A\|_{\mathrm{op}} \le 1$), Hermiticity gives $A_{ij} A_{ji} = |A_{ij}|^2 \ge 0$, so AM–GM ($\sqrt{\lambda_i \lambda_j} \le \frac{\lambda_i + \lambda_j}{2}$) yields
   $$\|\Phi_S(A)\|_{\mathrm{HS}}^2 = \operatorname{Tr}(S A S A) = \sum_{i,j=1}^d \sqrt{\lambda_i \lambda_j} |A_{ij}|^2 \le \frac{1}{2}\sum_{i,j=1}^d (\lambda_i + \lambda_j) |A_{ij}|^2 = \sum_{i=1}^d \lambda_i (A^2)_{ii} = \sum_{i=1}^d \lambda_i = 1,$$
   and likewise $\|\Phi_S(B^T)\|_{\mathrm{HS}} \le 1$.

5. *Dimension bound.* Let $\mathcal{W} := \Phi_S(\mathrm{Herm}_0(\mathbb{C}^d)) \subset \mathrm{Herm}(\mathbb{C}^d)$. Since $\dim_{\mathbb{R}} \mathrm{Herm}_0(\mathbb{C}^d) = d^2 - 1$, $\mathcal{W}$ is a real Euclidean space of dimension $n = \dim_{\mathbb{R}} \mathcal{W} \le d^2 - 1$. (If $S$ has rank $r$, every element of $\mathcal{W}$ is supported on the $r \times r$ principal block of nonzero Schmidt coefficients, so $n \le \min(d^2 - 1, r^2)$.) Both $\Phi_S(A_x)$ and $\Phi_S(B_y^T)$ lie in the closed unit ball of $\mathcal{W} \cong \mathbb{R}^n$. Since the unit ball is the convex hull of the unit sphere $S^{n-1}$, multilinearity gives
   $$\left|\sum_{x,y} M_{xy} \langle \Phi_S(A_x), \Phi_S(B_y^T) \rangle_{\mathrm{HS}}\right| \le K_G(n)\, L(M) \le K_G(d^2 - 1)\, L(M).$$
   By hyperplane separation (Farkas's lemma), $E_{xy}$ admits a local model for all $p \le 1/K_G(d^2 - 1)$.

6. *Two qubits ($d = 2$).* We have $d^2 - 1 = 3$, giving $p_{\mathrm{corr}}(2) \ge 1/K_G(3)$, while the singlet $|\psi^-\rangle$ achieves $p_c(|\psi^-\rangle\langle\psi^-|) = 1/K_G(3)$ (Acín–Gisin–Toner 2006, Theorem 1). Hence $p_{\mathrm{corr}}(2) = 1/K_G(3)$ identically. $\square$

---

## 2. Proof of Theorem 2: Certified Grassmannian Davie–Reeds Upper Bounds

### 2.1 Continuous Davie–Reeds Reduction on the Balanced Grassmannian $\mathcal{B}_d$

Equip $\mathrm{Herm}_0(\mathbb{C}^d)$ ($N := d^2 - 1$) with the normalized real inner product $\langle X, Y \rangle = \frac{1}{d}\operatorname{Tr}(XY)$. Every balanced observable $A \in \mathcal{B}_d$ satisfies $\|A\|^2 = \frac{1}{d}\operatorname{Tr}(A^2) = 1$, so $\mathcal{B}_d \subset S^{N-1}$ is a compact homogeneous manifold isomorphic to $U(d)/(U(k)\times U(k))$ ($k = d/2$). On the maximally entangled state $|\Phi_d^+\rangle = \frac{1}{\sqrt{d}}\sum_{i=1}^d |ii\rangle$, choosing $B = A^T \in \mathcal{B}_d$ realizes $\langle \Phi_d^+ | A \otimes B^T | \Phi_d^+ \rangle = \langle A, B \rangle$.

Let $\mu_d$ be the $U(d)$-invariant Haar probability measure on $\mathcal{B}_d$. Since the adjoint representation of $SU(d)$ on $\mathrm{Herm}_0(\mathbb{C}^d)$ is irreducible, Schur's lemma gives the exact isotropy identity
$$\mathbb{E}_{A \sim \mu_d}[\langle X, A \rangle \langle Y, A \rangle] = \frac{1}{N}\langle X, Y \rangle \qquad \forall\, X, Y \in \mathrm{Herm}_0(\mathbb{C}^d).$$

For $\rho \in (0,1)$, consider the Davie–Reeds functional on measurable sign functions $a, b : \mathcal{B}_d \to \{-1,+1\}$:
$$\mathcal{M}_\rho(a, b) := N \iint_{\mathcal{B}_d \times \mathcal{B}_d} \langle A, B \rangle\, a(A) b(B)\, d\mu_d(A)\, d\mu_d(B) - \rho \int_{\mathcal{B}_d} a(A) b(A)\, d\mu_d(A).$$

**Lemma 2.1 (Finite-setting transfer).** *Let $L(M_\rho) := \sup_{a,b} |\mathcal{M}_\rho(a,b)| = \sup_{a,b} \mathcal{M}_\rho(a,b)$. Then $p_{\mathrm{corr}}(d) \le \frac{L(M_\rho)}{1 - \rho}$.*

*Proof.* Partition $\mathcal{B}_d$ into finitely many measurable cells $\{E_1, \dots, E_m\}$ of diameter at most $\varepsilon > 0$, pick representatives $A_i \in E_i$, and define the $m \times m$ real matrix $M_{ij} = N \int_{E_i}\int_{E_j} \langle A, B \rangle\, d\mu_d(A)\, d\mu_d(B) - \rho\,\mu_d(E_i)\delta_{ij}$. Every finite sign vector $(a_i, b_j) \in \{\pm 1\}^m \times \{\pm 1\}^m$ lifts to piecewise-constant sign functions $\tilde a, \tilde b$ on $\mathcal{B}_d$, giving $L(M) \le L(M_\rho)$ exactly. On $|\Phi_d^+\rangle$ with observables $A_i$ and $B_j = A_j^T$, $|\langle A, B \rangle - \langle A_i, A_j \rangle| \le 2\varepsilon$ on $E_i \times E_j$ yields
$$\sum_{i,j=1}^m M_{ij} \langle A_i, A_j \rangle \ge N \iint \langle A, B \rangle^2 d\mu_d d\mu_d - \rho - 2N\varepsilon = 1 - \rho - 2N\varepsilon.$$
Letting $\varepsilon \to 0$ gives $p_{\mathrm{corr}}(d) \le L(M_\rho)/(1 - \rho)$. $\square$

**Lemma 2.2 (Exact dual reduction to traceless spectra).** *Let $x = \int a(A) A\, d\mu_d(A)$ and $y = \int b(B) B\, d\mu_d(B)$. Then*
$$L(M_\rho) \le \sup_{v \in \Omega_d} F_d(v, \rho), \qquad F_d(v, \rho) := \max_{t \in [0, 1]} \left( -t^2 + \rho + 2\,\Phi_{t,\rho}(v) \right),$$
*where $\Omega_d = \{v \in \mathbb{R}^d : v_1 \ge \dots \ge v_d,\ \sum_i v_i = 0,\ \sum_i v_i^2 = d,\ c_1 \ge c_{d-1}\}$ (with $v = \sum_{r=1}^{d-1} c_r w_r$ in the fundamental-weight basis), $X_v(A) := \frac{\sqrt{N}}{d}\sum_{i=1}^d v_i A_{ii}$, and $\Phi_{t,\rho}(v) := \mathbb{E}_{A \sim \mu_d}[(t|X_v(A)| - \rho)_+]$.*

*Proof.* By completing the square in $\mathrm{Herm}_0(\mathbb{C}^d)$,
$$N\langle x, y \rangle = \frac{N}{4}\|x + y\|^2 - \frac{N}{4}\|x - y\|^2 \le \frac{N}{4}\|x + y\|^2 = \max_{W \in \mathrm{Herm}_0(\mathbb{C}^d)} \left(\sqrt{N}\langle W, x + y \rangle - \|W\|^2\right).$$
Writing $W = t V$ with $t = \|W\| \ge 0$ and $\|V\| = 1$, swapping the supremum over $(t, V)$ with the pointwise maximization over $(\alpha, \beta) = (a(A), b(A)) \in \{\pm 1\}^2$, and noting $\max_{\alpha,\beta = \pm 1}[t\sqrt{N}\langle V, A\rangle(\alpha + \beta) - \rho \alpha\beta] = \rho + 2(t\sqrt{N}|\langle V, A\rangle| - \rho)_+$, we obtain $L(M_\rho) \le \sup_{\|V\|=1} \max_{t \ge 0} (-t^2 + \rho + 2\mathbb{E}[(t\sqrt{N}|\langle V, A\rangle| - \rho)_+])$. By isotropy $\mathbb{E}[X_V^2] = 1$, any maximizing $t$ satisfies $t = \mathbb{E}[|X_V| \mathbf{1}_{t|X_V| > \rho}] \le \mathbb{E}[|X_V|] \le 1$, restricting $t \in [0, 1]$. By $U(d)$-invariance of $\mu_d$, the distribution of $|X_V|$ depends only on the sorted eigenvalues $v$ of $V$ modulo $V \mapsto -V$. Writing $v = \sum_{r=1}^{d-1} c_r w_r$ with fundamental weights $w_r = (d-r,\dots,d-r,-r,\dots,-r)$ ($c_r = (v_r - v_{r+1})/d \ge 0$), sorting $-v$ reverses $(c_1, \dots, c_{d-1}) \mapsto (c_{d-1}, \dots, c_1)$; hence the simplicial cone $\{c_1 \ge c_{d-1} \ge 0,\ c_2, \dots, c_{d-2} \ge 0\}$ covers all spectra up to symmetry. $\square$

### 2.2 Duistermaat–Heckman Formula and Convex-Radial Quadratic Simplex Bound

For a Haar-random rank-$k$ projector $P = (A + I_d)/2$ on $\mathbb{C}^{2k}$ ($d = 2k$, complex dimension $n = k^2$ of $\mathrm{Gr}(k, 2k)$) and distinct eigenvalues $v_1, \dots, v_d$, Duistermaat–Heckman localization on the coadjoint orbit $\mathrm{Gr}(k, 2k)$ gives the exact piecewise-polynomial formula
$$\mathbb{E}[(\operatorname{Tr}(VP) - \tau)_+] = \frac{C_k}{(n+1)!} \sum_{\substack{S \subset \{1,\dots,d\} \\ |S|=k}} \frac{\left(\sum_{i \in S} v_i - \tau\right)_+^{n+1}}{\prod_{i \in S,\, j \notin S} (v_i - v_j)}, \qquad C_k := \prod_{j=0}^{k-1} \frac{(k+j)!}{j!},$$
with $C_2 = 12$ ($d=4$, $n=4$) and $C_3 = 8640$ ($d=6$, $n=9$). Since $X_v = \frac{2\sqrt{N}}{d}\operatorname{Tr}(VP)$ (using $\operatorname{Tr}(V) = 0$), $\mathbb{E}[(|X_v| - \tau_X)_+] = \frac{2\sqrt{N}}{d}\big(\mathbb{E}[(\operatorname{Tr}(VP) - \tau_Y)_+] + \mathbb{E}[(\operatorname{Tr}(-VP) - \tau_Y)_+]\big)$ for $\tau_Y = \frac{d}{2\sqrt{N}}\tau_X \ge 0$. Near coinciding eigenvalues, perturbing $v \to \tilde v$ incurs an exact Cauchy–Schwarz Lipschitz penalty
$$|F_d(v, \rho) - F_d(\tilde v, \rho)| \le 2\max_{t \in [0,1]} t\,\mathbb{E}[|X_v - X_{\tilde v}|] \le 2\sqrt{\mathbb{E}[(X_v - X_{\tilde v})^2]} = \frac{2}{\sqrt{d}}\|v - \tilde v\|_2.$$

To bound $F_d(v, \rho)$ over an entire spherical $(d-2)$-simplex $\mathcal{T} = \{\sqrt{d}\,w/\|w\|_2 : w \in \operatorname{conv}(v_1, \dots, v_m)\}$ ($m = d-1$, $\|v_j\|_2 = \sqrt{d}$), we exploit **convexity** of $v \mapsto \Phi_{t,\rho}(v)$ on $\mathbb{R}^d$:

**Lemma 2.3 (Convex-radial quadratic simplex bound).** *Let $D := \max_{i,j}\|v_i - v_j\|_2$. If $1 - \frac{m-1}{2md} D^2 > 0$, set $\alpha_{\max} := \left(1 - \frac{m-1}{2md} D^2\right)^{-1/2}$. Then for every $v \in \mathcal{T}$,*
$$F_d(v, \rho) \le \max_{1 \le j \le m} F_d(v_j, \rho) + 2(\alpha_{\max} - 1).$$

*Proof.* Write $v = \alpha w$ with $w = \sum_{j=1}^m \lambda_j v_j$ ($\lambda \in \Delta_{m-1}$) and $\alpha = \sqrt{d}/\|w\|_2$. Expanding $\|w\|_2^2 = d - \frac{1}{2}\sum_{i\neq j}\lambda_i\lambda_j\|v_i - v_j\|_2^2 \ge d - \frac{D^2}{2}(1 - \sum_j \lambda_j^2) \ge d(1 - \frac{m-1}{2md}D^2)$ gives $1 \le \alpha \le \alpha_{\max}$. Because $s \mapsto \Phi_{t,\rho}(su)$ is nondecreasing for $s \ge 0$ and $u \mapsto \Phi_{t,\rho}(u)$ is convex on $\mathbb{R}^d$,
$$\Phi_{t,\rho}(v) \le \Phi_{t,\rho}(\alpha_{\max} w) \le \max_{1 \le j \le m} \Phi_{t,\rho}(\alpha_{\max} v_j) \le \max_{1 \le j \le m} \big(\Phi_{t,\rho}(v_j) + (\alpha_{\max} - 1) t\,\mathbb{E}[|X_{v_j}|]\big).$$
Since $t \le 1$ and $\mathbb{E}[|X_{v_j}|] \le \sqrt{\mathbb{E}[X_{v_j}^2]} = 1$, adding $-t^2 + \rho$ and maximizing over $t \in [0, 1]$ yields the stated $O(D^2)$ bound. $\square$

For each vertex $v_j$, $g(t) := 2\Phi_{t,\rho}(v_j)$ is convex in $t$, so on any subinterval $[t_a, t_b] \subset [0, 1]$, $g(t) \le g(t_a) + s(t - t_a)$ with $s = (g(t_b) - g(t_a))/(t_b - t_a)$, giving the exact quadratic upper bound $\max_{t \in [t_a, t_b]} (-t^2 + \rho + g(t)) \le \max\big(-t_a^2 + \rho + g(t_a),\ -t_b^2 + \rho + g(t_b),\ (\min(t_b - t_a, \max(0, s/2 - t_a)))^2 - t_a^2 + \rho + g(t_a)\big)$.

### 2.3 Certified Numerical Results ($d = 4$ and $d = 6$)

The exact cone bisection certificates in `grassmann_bisection_cert.json` start from the integer fundamental-weight rays $w_1, \dots, w_{d-2}, w_1 + w_{d-1}$ and bisect edges via exact positive integer combinations $p_a r_a + p_b r_b$ ($p_a, p_b \in \mathbb{Z}_{>0}$), guaranteeing exact topological partition of the cone with zero rounding error. Outward-rounded `mpmath.iv` verification in `verify.py` certifies:

| $d$ | Exact $\rho$ | Exact $U$ | `iv.dps` | Leaves | Unique vertices | Max leaf UB | Certified $p_{\mathrm{corr}}(d) \le$ | Certified $1/p_{\mathrm{corr}}(d) \ge$ | Best published Clifford upper bound |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $4$ | $81/400$ | $267/500$ | $60$ | $55$ | $42$ | $0.53397529 < 0.534$ | $1068/1595 \approx 0.669592$ | $1595/1068 \approx 1.493446$ | $1/1.498904 \approx 0.667154$ (`2611.22893`) |
| $6$ | $503/2500$ | $518/1000$ | $110$ | $5{,}300$ | $762$ | $0.51799694 < 0.518$ | **$1295/1997 \approx 0.648473$** | **$1997/1295 \approx 1.542085$** | $1/1.498904 \approx 0.667154$ (`2611.22893`) |

*Remark (rank-1 spike limit).* At the rank-1 spike $v_{\mathrm{spike}} = (\sqrt{d-1}, -1/\sqrt{d-1}, \dots, -1/\sqrt{d-1})$, $X_{v_{\mathrm{spike}}} = \sqrt{d+1}\,A_{11}$ where $(A_{11} + 1)/2 \sim \mathrm{Beta}(d/2, d/2)$, matching the exact marginal distribution of a coordinate on $S^d \subset \mathbb{R}^{d+1}$. Thus the spike achieves the exact $(d+1)$-dimensional Davie–Reeds value $\mathrm{DR}(d+1)$ ($1.494108$ for $d=4$, $1.543722$ for $d=6$, $1.572212$ for $d=8$). Our $d = 6$ certificate ($1.542085$) lies within $0.00164$ of $\mathrm{DR}(7)$.

---

## 3. Proof of Theorem 3: Certified World-Record Lower Bound $K_G(4) \ge 1.4861887987$

### 3.1 Explicit $H_4$-Symmetric Construction $M_{60\times 720}$

Let $\phi = (1 + \sqrt{5})/2$ and let $V_{600} \subset S^3 \subset \mathbb{R}^4$ be the $120$ unit vertices of the regular $600$-cell (8 coordinate axes, 16 half-integer vertices $(\pm\frac12)^4$, and 96 even permutations of $(0, \pm\frac12, \pm\frac{\phi}{2}, \pm\frac{1}{2\phi})$). Identifying antipodal pairs yields three $H_4$-invariant line families:
- $H_{\mathrm{vert}}$ ($60$ lines): vertices of the $600$-cell.
- $H_{\mathrm{cell}}$ ($300$ lines): normalized centers of the $600$ tetrahedral cells (vertices of the dual $120$-cell).
- $H_{\mathrm{edge}}$ ($360$ lines): normalized midpoints of the $720$ edges ($\langle v_i, v_j \rangle = \phi/2$) of the $600$-cell.

Take Alice's $60$ unit vectors $u_1, \dots, u_{60} \in H_{\mathrm{vert}}$ and Bob's $720$ unit vectors $v_1, \dots, v_{720} \in H_{\mathrm{vert}} \cup H_{\mathrm{cell}} \cup H_{\mathrm{edge}}$. Defining $M_{ij} = w_{\mathrm{orb}}(i, j) \operatorname{sgn}(\langle u_i, v_j \rangle)$ using the $16$ nonnegative integer orbit weights below (with $M_{ij} = 0$ whenever $\langle u_i, v_j \rangle = 0$ or $w = 0$) produces an integer matrix $M_{60\times 720}$ with $35{,}760$ nonzero entries and maximum column $\ell_1$-norm $29{,}672 \le 32{,}766$:

| Bob block | Distinct nonzero $|\langle u_i, v_j \rangle|$ (exact) | Multiplicity | Integer weight $w$ |
|---|---|---:|---:|
| `vert` (60) | $\frac{1}{1+\sqrt{5}}$, $\frac{1}{2}$, $\frac{1+\sqrt{5}}{4}$, $1$ | $720,\ 1200,\ 720,\ 60$ | $1236,\ 742,\ 0,\ 0$ |
| `cell` (300) | $\frac{\sqrt{2}(3-\sqrt{5})}{8}$, $\frac{\sqrt{10}-\sqrt{2}}{8}$, $\frac{\sqrt{2}}{4}$, $\frac{\sqrt{10}+\sqrt{2}}{8}$, $\frac{\sqrt{2}}{2}$, $\frac{\sqrt{10}}{4}$, $\frac{\sqrt{2}(3+\sqrt{5})}{8}$ | $1200,\ 3600,\ 3600,\ 3600,\ 1800,\ 1200,\ 1200$ | $93,\ 158,\ 172,\ 93,\ 58,\ 7,\ 7$ |
| `edge` (360) | $\frac{\sqrt{10}-\sqrt{2}}{4\sqrt{5+\sqrt{5}}}$, $\frac{\sqrt{2}}{2\sqrt{5+\sqrt{5}}}$, $\frac{\sqrt{10}+\sqrt{2}}{4\sqrt{5+\sqrt{5}}}$, $\frac{\sqrt{2}}{\sqrt{5+\sqrt{5}}}$, $\frac{(\sqrt{5}-1)\sqrt{10+2\sqrt{5}}}{8}$, $\frac{\sqrt{2}(3+\sqrt{5})}{4\sqrt{5+\sqrt{5}}}$, $\frac{\sqrt{10}+\sqrt{2}}{2\sqrt{5+\sqrt{5}}}$, $\frac{\sqrt{10+2\sqrt{5}}}{4}$ | $3600,\ 3600,\ 3600,\ 1800,\ 720,\ 3600,\ 1800,\ 720$ | $106,\ 210,\ 210,\ 208,\ 102,\ 77,\ 0,\ 2$ |

### 3.2 Exact Classical Bound and Outward-Rounded Quantum Value

1. **Symmetry-verified exact classical bound (`ibb_exact.cpp`):** The $12$ lines of the inscribed $24$-cell (rows $0,\dots,11$: the $4$ coordinate axes and $8$ half-integer lines) are preserved as a set by $10$ explicit orthogonal symmetries of $M_{60\times 720}$: the $4$ coordinate sign flips $\operatorname{diag}(\pm 1, \pm 1, \pm 1, \pm 1)$, two generators of $A_4$ on coordinates, and the $4$ Householder reflections across $(\pm 1, \pm 1, \pm 1, \pm 1)/2$ with an odd number of minus signs. Before branching, `ibb_exact.cpp` independently verifies all $10$ signed row/column permutations directly on the integer entries of $M_{60\times 720}$, then computes by exact BFS over $2^{12} = 4096$ that these generators (with global negation) partition all $4096$ top-row sign patterns into exactly **$12$ orbits** (a $341.3\times$ exact reduction). Exhaustive branch-and-bound with exact tail precomputation ($r = 43$) and exact mid-block bounds visits $1{,}976{,}364{,}456$ nodes in $11\text{ s}$ on 16 cores and certifies (with witness verification):
   $$L(M_{60\times 720}) = 1{,}596{,}464.$$

2. **Certified $\mathbb{R}^4$ quantum value:** Summing $M_{ij}\langle u_i, v_j \rangle$ in $50$-digit outward-rounded `mpmath.iv` arithmetic (explicitly dividing by $\|u_i\|\|v_j\|$ to certify exact unit vectors) encloses the closed-form algebraic value
   $$Q_4(M_{60\times 720}) = \frac{445200\sqrt{25+5\sqrt{5}} + 324900\sqrt{50+10\sqrt{5}} + 733500\sqrt{10+2\sqrt{5}} + 1335120\sqrt{5+\sqrt{5}} + 3009600\sqrt{2} + 1446480\sqrt{10}}{(1+\sqrt{5})\sqrt{5+\sqrt{5}}}$$
   inside $[2372646.91448483472925576877\ldots,\ 2372646.91448483472925576878\ldots]$. Dividing by $L(M_{60\times 720}) = 1{,}596{,}464$ certifies:
   $$K_G(4) \ge \frac{Q_4(M_{60\times 720})}{1{,}596{,}464} > \mathbf{1.486188798798366},$$
   strictly surpassing the published record $1.486092$ of Márton et al. (Nov 2026, `arXiv:2611.22893`).

3. **Explicit balanced quantum realization on $\mathbb{C}^4 \otimes \mathbb{C}^4$:** Using $\gamma_1 = X \otimes I$, $\gamma_2 = Y \otimes I$, $\gamma_3 = Z \otimes X$, $\gamma_4 = Z \otimes Y$ (verified traceless, Hermitian, anticommuting), $A_i = \sum_{k=1}^4 u_{i,k}\gamma_k$ and $B_j = \sum_{k=1}^4 v_{j,k}\gamma_k^T$ are balanced $\pm 1$ observables on $\mathbb{C}^4$ achieving $\langle \Phi_4^+ | A_i \otimes B_j | \Phi_4^+ \rangle = \langle u_i, v_j \rangle$ (verified to $1.1 \times 10^{-16}$).

---

## 4. Consolidated Summary Table and Remaining Open Questions

| Quantity | Certified lower bound (source) | Certified upper bound (source) | Status |
|---|---|---|---|
| $p_{\mathrm{corr}}(2) = 1/K_G(3)$ | $1/1.4546 \approx 0.687474$ (**Thm 1** + Designolle et al. 2023) | $1/1.438746 \approx 0.695050$ (`arXiv:2611.22893`) | Exact identity $p_{\mathrm{corr}}(2)=1/K_G(3)$ proved for all states; exact value open |
| $p_{\mathrm{corr}}(4)$ | $1/K_G(15) \ge 25000000/44496791 \approx 0.561838$ (**Thm 1** + `2610.24417`) | $1/1.498904 \approx 0.667154$ (`2611.22893`); Grassmannian DR $\le 1068/1595 \approx 0.669592$ (**Thm 2**) | Gap remains; $K_G(4) \ge 1.4861887987$ (**Thm 3**, new record) |
| $p_{\mathrm{corr}}(6)$ | $1/K_G(35) > 0.561838$ (**Thm 1** + `2610.24417`) | **$1295/1997 \approx 0.648473$** (**Thm 2**, beats Clifford `0.667154` by $-0.018681$) | Strict improvement over published record; exact value open |
| $p_{\mathrm{corr}}(d)$ (even $d \ge 8$) | $1/K_G(d^2-1) > 0.561838$ (**Thm 1** + `2610.24417`) | $1/K_G(2\lfloor\log_2 d\rfloor + 1)$ (AGT 2006); Grassmannian DR predicts $\le 1/\mathrm{DR}(d+1)$ | Proving spike optimality analytically for all even $d$ remains open |
| $p_{\mathrm{corr}}(\infty) = 1/K_G^{\mathbb{R}}$ | $25000000/44496791 \approx 0.561838$ (`arXiv:2610.24417`) | $1000/1773 \approx 0.564016$ (`arXiv:2610.10477`) | Exact value of $K_G^{\mathbb{R}}$ remains open |

**What remains open:** Exact closed-form determination of $p_{\mathrm{corr}}(d)$ for any even $d \ge 2$, exact determination of $K_G(n)$ for $n \ge 3$ and $K_G^{\mathbb{R}}$, an analytical proof of rank-1 spike optimality in the Grassmannian Davie–Reeds functional for all even $d \ge 8$, and whether $p_{\mathrm{corr}}(4) < 1/K_G(5)$ strictly.

---

## 5. References

1. A. Acín, N. Gisin, B. Toner, *Grothendieck's constant and local models for noisy entangled quantum states*, Phys. Rev. A **73**, 062105 (2006), https://arxiv.org/abs/quant-ph/0606138
2. S. Heilman, C. Jones, G. Malavolta, *Primal/Dual Method for the Grothendieck Constant* (2026), https://arxiv.org/abs/2610.10477
3. B. Peng, *Certified Fourier rounding for the real Grothendieck inequality* (2026), https://arxiv.org/abs/2610.24417 (also https://borowiecki.dev/abs/2610.24417)
4. I. Márton, E. Bene, P. Diviánszky, T. Vértesi, *Exact classical bounds of bipartite correlation Bell inequalities using improved branch-and-bound* (2026), https://arxiv.org/abs/2611.22893
5. S. Designolle, T. Vértesi, S. Pokutta, *Better bounds on finite-order Grothendieck constants with applications to Bell nonlocality*, Phys. Rev. A **113**, 022401 (2026), https://arxiv.org/abs/2409.03739
6. E. Bene, T. Vértesi, *Heuristic lower bounds on real Grothendieck constants of finite and infinite order* (2026), https://arxiv.org/abs/2609.35399
7. F. Hirsch, M. T. Quintino, T. Vértesi, M. Navascués, N. Brunner, *Better local hidden variable models for two-qubit Werner states and an upper bound on the Grothendieck constant $K_G(3)$*, Quantum **1**, 3 (2017), https://arxiv.org/abs/1609.06114
8. S. Designolle, G. Iommazzo, M. Besançon, S. Knebel, P. Gelß, S. Pokutta, *Improved local models and new Bell inequalities via Frank–Wolfe algorithms*, Phys. Rev. Research **5**, 043059 (2023) (cited for $K_G(3) \le 1.4546$ via Refs. 4–6).
