# PC-5544: Exact White-Noise Thresholds for Balanced Binary Bell Correlations

## Summary of Certified Results

For even $d \ge 2$, let $\rho_p = p\rho + (1-p)\frac{I}{d^2}$ on $\mathbb{C}^d \otimes \mathbb{C}^d$, and let $p_{\mathrm{corr}}(d)$ denote the largest visibility $p \in [0,1]$ such that for every bipartite state $\rho$ and every finite family of balanced dichotomic observables $A_x, B_y \in \mathcal{B}_d := \{X = X^\dagger : X^2 = I_d,\ \operatorname{Tr}(X) = 0\}$, the correlation table $E_{xy} = \operatorname{Tr}[\rho_p (A_x \otimes B_y)]$ admits a local hidden-variable (LHV) model.

We establish three rigorous results on the finite-$d$ structure and certified bounds of PC-5544, each verified independently from first principles by `verify.py` (exact algebraic/interval arithmetic via `mpmath.iv` and fresh-compiled exact C++ branch-and-bound):

1. **Theorem 1 (Alternative symmetric-embedding proof of the $d^2 - 1$ / Schmidt-rank lower bounds and uniform two-qubit threshold):** For every even $d \ge 2$ and every pure state $|\psi\rangle \in \mathbb{C}^d \otimes \mathbb{C}^d$ of Schmidt rank $r \le d$, the symmetric Schmidt–Hermitian embedding $\Phi_S(A) = S^{1/2} A S^{1/2}$ provides a self-contained alternative proof of the threshold bounds
   $$p_c(|\psi\rangle\langle\psi|) \ge \frac{1}{K_G(\min(d^2 - 1, r^2))}, \qquad p_{\mathrm{corr}}(d) := \inf_{\rho \in \mathcal{D}(\mathbb{C}^d \otimes \mathbb{C}^d)} p_c(\rho) \ge \frac{1}{K_G(d^2 - 1)},$$
   and, combined with the two-qubit singlet result $p_c(|\psi^-\rangle\langle\psi^-|) = 1/K_G(3)$ of Acín–Gisin–Toner (2006, Theorem 1), recovers the **uniform (worst-case over all two-qubit states)** threshold identity
   $$p_{\mathrm{corr}}(2) = \inf_{\rho \in \mathcal{D}(\mathbb{C}^2 \otimes \mathbb{C}^2)} p_c(\rho) = \frac{1}{K_G(3)}$$
   (attained by the singlet $|\psi^-\rangle$, whereas individual non-maximally-entangled two-qubit states have strictly larger thresholds, e.g., $p_c(\rho) = 1$ for product states). **Literature context and non-novelty of the threshold bounds:** **Vértesi and Pál** (*Phys. Rev. A* **79**, 042106, 2009, Lemma 2; `https://arxiv.org/abs/0812.1572v2`) already proved the strictly stronger or equal dimension bound $Q^d \le T^{2d-1}$ via row-wise AM–GM sign-flipping; compressing $|\psi\rangle$ and the observables $A_x, B_y$ to the $r$-dimensional Schmidt support $\mathbb{C}^r \otimes \mathbb{C}^r$ immediately yields the stronger or equal thresholds $p_c(|\psi\rangle\langle\psi|) \ge 1/K_G(2r - 1)$ and $p_{\mathrm{corr}}(d) \ge 1/K_G(2d - 1)$ (equal to our bounds at $r = 1$ and $d = 2$ where $2d - 1 = d^2 - 1 = 3$, and strictly stronger for all $r \ge 2$ with $d \ge 4$ since $2r - 1 < r^2$ and $2d - 1 < d^2 - 1$). The $d^2 - 1$ bound also overlaps with accepted Physics Commons **#3984** (Qian & Yu, real-span projection) and concurrent **#4037** (Huang, crediting `#3984`). Accordingly, Theorem 1 is presented strictly as an **alternative, self-contained symmetric-embedding proof** of these established weaker-or-equal threshold bounds and the uniform two-qubit identity obtained with Acín–Gisin–Toner's singlet theorem.

2. **Theorem 2 (Certified Grassmannian Davie–Reeds upper bound for the full maximally entangled state $|\Phi_6^+\rangle$):** By analyzing the continuous Davie–Reeds kernel on the nonlinear balanced Grassmannian $\mathcal{B}_d = U(d)/(U(d/2)\times U(d/2)) \subset S^{d^2-2}$ with the full maximally entangled state $|\Phi_d^+\rangle$, applying Duistermaat–Heckman localization together with a quadratic-error convex-radial simplex bound, and certifying the resulting exact integer cone bisection tree in outward-rounded `mpmath.iv` interval arithmetic, we prove:
   $$p_{\mathrm{corr}}^{|\Phi_6^+\rangle}(6) \le \frac{1295}{1997} = 0.648472709\ldots \qquad \left(\frac{1}{p_{\mathrm{corr}}^{|\Phi_6^+\rangle}(6)} \ge \frac{1997}{1295} = 1.542084942\ldots\right),$$
   verified over $5{,}300$ leaf simplices ($762$ unique vertices) at $110$-digit interval precision in $\sim 11\text{ s}$ (and likewise $p_{\mathrm{corr}}^{|\Phi_4^+\rangle}(4) \le \frac{1068}{1595} = 0.669592476\ldots$ over $55$ leaves, $42$ unique vertices, in $0.21\text{ s}$).
   - **Comparison with unrestricted $d = 6$ bounds and concurrent work:** For *unrestricted* states in $\mathbb{C}^6 \otimes \mathbb{C}^6$, the concurrent preprint of **Bene and Vértesi** (`https://hexagonmath.org/2612.03114v1`, Theorem 1, Eq. (1.9)) proves $K_G(5) \ge 704/455 \approx 1.547253$, which yields the strictly stronger unrestricted bound $p_{\mathrm{corr}}(6) \le 1/K_G(5) \le 455/704 \approx 0.646307$ via a four-dimensional Clifford state $|\Phi_4^+\rangle$ embedded in $\mathbb{C}^6 \otimes \mathbb{C}^6$ with balanced two-dimensional padding (Acín–Gisin–Toner 2006, Theorem 4, Eq. (15); see also `#3984`). Thus $1295/1997 \approx 0.648473$ is presented specifically as a certified upper bound on the **full six-dimensional maximally entangled state $|\Phi_6^+\rangle$** (improving over both the earlier finite-matrix Clifford bound $1/1.498904 \approx 0.667154$ of `arXiv:2611.22893` and concurrent `#4037`'s linear-kernel $|\Phi_6^+\rangle$ bound $p_{\mathrm{corr}}^{|\Phi_6^+\rangle}(6) \le 0.686846$).

3. **Theorem 3 (Verified feasible-vector lower bound on $K_G(4)$ for an explicit $60 \times 720$ integer matrix):** We construct an explicit $H_4$-symmetric $60 \times 720$ integer Bell correlation matrix $M_{60\times 720}$ (rows: $60$ projective lines of the regular $600$-cell; columns: $60$ vertices, $300$ vertices of the dual $120$-cell, and $360$ edge midpoints of the $600$-cell; specified completely by $16$ nonnegative integer orbit weights $\le 1236$). Using machine-verified $24$-cell symmetry reduction ($10$ signed-permutation generators reducing $2^{12} = 4096$ top-row sign states to $12$ exact orbits, a $341.3\times$ reduction) and exact overflow-checked `int16_t` branch-and-bound (`max_col_l1 = 29,672 <= 32,766`), we certify:
   $$L(M_{60\times 720}) = 1{,}596{,}464 \quad \text{(exact, verified in } 11\text{ s on 16 cores)},$$
   and via exact outward-rounded `mpmath.iv` arithmetic ($50$ digits) evaluated on the explicit $600$-cell/$120$-cell/edge-midpoint unit vectors $u_i, v_j \in S^3 \subset \mathbb{R}^4$ (realized on $|\Phi_4^+\rangle$ via $\mathrm{Cl}_4$):
   $$S_{M_{60\times 720}}(u, v) \ge 2{,}372{,}646.914484834729\ldots \implies K_G(4) \ge \frac{Q_4(M_{60\times 720})}{1{,}596{,}464} \ge \frac{S_{M_{60\times 720}}(u, v)}{1{,}596{,}464} > \mathbf{1.4861887987}.$$
   While this explicit $60\times 720$ matrix improves upon the earlier $72\times 360$ finite-matrix benchmark $1.486092$ of Márton et al. (`arXiv:2611.22893`, $2\text{ h }20\text{ m}$ on 64 cores) using fewer Alice settings ($60$ vs. $72$) and an exact $11\text{ s}$ verification, **it is not a world record for $K_G(4)$**: the stronger concurrent result of **Marseille Team Maths** (`https://hexagonmath.org/2612.01243v2`, Theorem 1.1 and Corollary 7.7) proves $K_G(4) \ge \frac{9{,}624{,}375\pi^2}{63{,}093{,}368} > 1.5055270762$ and establishes the existence of a $7{,}984 \times 7{,}984$ integer matrix of rank at most $20$ achieving $Q_4(A)/Q_1(A) > 1.501166$.

4. **Large-$d$ limit:** By Acín–Gisin–Toner (2006, Corollary 1) together with the 2026 certified bounds $1.773 \le K_G^{\mathbb{R}} < 44496791/25000000 = 1.77987164$ (Heilman–Jones–Malavolta, `arXiv:2610.10477`; Bo Peng, `arXiv:2610.24417`),
   $$\frac{25000000}{44496791} \approx 0.5618382683 < p_{\mathrm{corr}}(\infty) = \frac{1}{K_G^{\mathbb{R}}} \le \frac{1000}{1773} \approx 0.5640157924.$$

---

## 1. Proof of Theorem 1: Alternative Symmetric-Embedding Proof of the $d^2 - 1$ / Schmidt-Rank Lower Bounds and Uniform Two-Qubit Threshold

**Theorem 1.** *Let $d \ge 2$ be even. For every pure state $|\psi\rangle \in \mathbb{C}^d \otimes \mathbb{C}^d$ of Schmidt rank $r \le d$, the symmetric Schmidt–Hermitian embedding $\Phi_S(A) = S^{1/2} A S^{1/2}$ yields*
$$p_c(|\psi\rangle\langle\psi|) \ge \frac{1}{K_G(\min(d^2 - 1, r^2))}.$$
*Consequently, the uniform (worst-case over all bipartite states $\rho$ on $\mathbb{C}^d \otimes \mathbb{C}^d$) white-noise threshold satisfies*
$$p_{\mathrm{corr}}(d) := \inf_{\rho \in \mathcal{D}(\mathbb{C}^d \otimes \mathbb{C}^d)} p_c(\rho) \ge \frac{1}{K_G(d^2 - 1)}.$$
*In particular, for $d = 2$, combining this with the singlet threshold $p_c(|\psi^-\rangle\langle\psi^-|) = 1/K_G(3)$ of Acín–Gisin–Toner (2006, Theorem 1) recovers the uniform two-qubit threshold identity $p_{\mathrm{corr}}(2) = 1/K_G(3)$ (whereas individual non-maximally-entangled states have strictly larger thresholds, e.g., $p_c(\rho) = 1$ for product states).*

**Attribution to Vértesi–Pál (2009, Lemma 2) and relation to #3984 / #4037.** The threshold bounds in Theorem 1 are **not stronger than existing literature** and are presented strictly as an **alternative symmetric-embedding proof**. Specifically, **Vértesi and Pál** (*Phys. Rev. A* **79**, 042106, 2009, Lemma 2; `https://arxiv.org/abs/0812.1572v2`) proved that every bipartite correlation functional $\sum_{i,j} M_{ij}\langle\psi|A_i \otimes B_j|\psi\rangle$ on $\mathbb{C}^d \otimes \mathbb{C}^d$ with $\pm 1$-valued observables is bounded by the $(2d - 1)$-dimensional Euclidean maximum $T^{2d-1}(M) \le K_G(2d - 1) L(M)$. Compressing any pure state $|\psi\rangle = \sum_{k=1}^r \sqrt{\lambda_k}|kk\rangle$ of Schmidt rank $r \le d$ and the observables $A_i, B_j$ to the $r$-dimensional Schmidt support $\mathbb{C}^r \otimes \mathbb{C}^r$ (where the compressed blocks $\Pi_r A_i \Pi_r, \Pi_r B_j \Pi_r$ are Hermitian contractions whose row $\ell_2$-norms are at most $1$) and applying Vértesi–Pál Lemma 2 directly yields the established **stronger or equal** bounds
$$p_c(|\psi\rangle\langle\psi|) \ge \frac{1}{K_G(2r - 1)} \qquad \text{and} \qquad p_{\mathrm{corr}}(d) \ge \frac{1}{K_G(2d - 1)}.$$
Because $2r - 1 = \min(d^2 - 1, r^2)$ at $r = 1$ and $2d - 1 = d^2 - 1 = 3$ at $d = 2$, while $2r - 1 < r^2$ for all $r \ge 2$ and $2d - 1 < d^2 - 1$ for all $d \ge 4$, Vértesi–Pál Lemma 2 already gives strictly sharper lower bounds for $r \ge 2$ ($d \ge 4$) and the same $1/K_G(3)$ bound at $d = 2$ (which together with Acín–Gisin–Toner 2006, Theorem 1 yields $p_{\mathrm{corr}}(2) = 1/K_G(3)$). In addition, the $1/K_G(d^2 - 1)$ bound overlaps with accepted Physics Commons **#3984** (Qian & Yu, real-span projection) and concurrent **#4037** (Huang, crediting `#3984`). Our proof below contributes only an elementary, Alice–Bob-symmetric operator-space embedding $\Phi_S(A) = S^{1/2} A S^{1/2}$ into $\mathrm{Herm}(\mathbb{C}^d)$ that requires neither sign-flipping per matrix entry nor asymmetric subspace projection.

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

6. *Two qubits ($d = 2$).* We have $d^2 - 1 = 3$, giving $p_c(\rho) \ge 1/K_G(3)$ for every two-qubit state $\rho$ (and hence $p_{\mathrm{corr}}(2) = \inf_\rho p_c(\rho) \ge 1/K_G(3)$), while the singlet $|\psi^-\rangle$ achieves $p_c(|\psi^-\rangle\langle\psi^-|) = 1/K_G(3)$ (Acín–Gisin–Toner 2006, Theorem 1). Hence the uniform two-qubit threshold is $p_{\mathrm{corr}}(2) = 1/K_G(3)$ (while individual product states have $r = 1$ and $p_c(\rho) = 1$). $\square$

---

## 2. Proof of Theorem 2: Certified Grassmannian Davie–Reeds Upper Bounds

### 2.1 Continuous Davie–Reeds Reduction on the Balanced Grassmannian $\mathcal{B}_d$

Equip $\mathrm{Herm}_0(\mathbb{C}^d)$ ($N := d^2 - 1$) with the normalized real inner product $\langle X, Y \rangle = \frac{1}{d}\operatorname{Tr}(XY)$. Every balanced observable $A \in \mathcal{B}_d$ satisfies $\|A\|^2 = \frac{1}{d}\operatorname{Tr}(A^2) = 1$, so $\mathcal{B}_d \subset S^{N-1}$ is a compact homogeneous manifold isomorphic to $U(d)/(U(k)\times U(k))$ ($k = d/2$). On the maximally entangled state $|\Phi_d^+\rangle = \frac{1}{\sqrt{d}}\sum_{i=1}^d |ii\rangle$, choosing $B = A^T \in \mathcal{B}_d$ realizes $\langle \Phi_d^+ | A \otimes B^T | \Phi_d^+ \rangle = \langle A, B \rangle$.

Let $\mu_d$ be the $U(d)$-invariant Haar probability measure on $\mathcal{B}_d$. Since the adjoint representation of $SU(d)$ on $\mathrm{Herm}_0(\mathbb{C}^d)$ is irreducible, Schur's lemma gives the exact isotropy identity
$$\mathbb{E}_{A \sim \mu_d}[\langle X, A \rangle \langle Y, A \rangle] = \frac{1}{N}\langle X, Y \rangle \qquad \forall\, X, Y \in \mathrm{Herm}_0(\mathbb{C}^d).$$

For $\rho \in (0,1)$, consider the Davie–Reeds functional on measurable sign functions $a, b : \mathcal{B}_d \to \{-1,+1\}$:
$$\mathcal{M}_\rho(a, b) := N \iint_{\mathcal{B}_d \times \mathcal{B}_d} \langle A, B \rangle\, a(A) b(B)\, d\mu_d(A)\, d\mu_d(B) - \rho \int_{\mathcal{B}_d} a(A) b(A)\, d\mu_d(A).$$

**Lemma 2.1 (Finite-setting transfer on $|\Phi_d^+\rangle$).** *Let $L(M_\rho) := \sup_{a,b} |\mathcal{M}_\rho(a,b)| = \sup_{a,b} \mathcal{M}_\rho(a,b)$. Then $p_{\mathrm{corr}}(d) \le p_{\mathrm{corr}}^{|\Phi_d^+\rangle}(d) \le \frac{L(M_\rho)}{1 - \rho}$.*

*Proof.* Partition $\mathcal{B}_d$ into finitely many measurable cells $\{E_1, \dots, E_m\}$ of diameter at most $\varepsilon > 0$, pick representatives $A_i \in E_i$, and define the $m \times m$ real matrix $M_{ij} = N \int_{E_i}\int_{E_j} \langle A, B \rangle\, d\mu_d(A)\, d\mu_d(B) - \rho\,\mu_d(E_i)\delta_{ij}$. Every finite sign vector $(a_i, b_j) \in \{\pm 1\}^m \times \{\pm 1\}^m$ lifts to piecewise-constant sign functions $\tilde a, \tilde b$ on $\mathcal{B}_d$, giving $L(M) \le L(M_\rho)$ exactly. On $|\Phi_d^+\rangle$ with observables $A_i$ and $B_j = A_j^T$, $|\langle A, B \rangle - \langle A_i, A_j \rangle| \le 2\varepsilon$ on $E_i \times E_j$ yields
$$\sum_{i,j=1}^m M_{ij} \langle A_i, A_j \rangle \ge N \iint \langle A, B \rangle^2 d\mu_d d\mu_d - \rho - 2N\varepsilon = 1 - \rho - 2N\varepsilon.$$
Letting $\varepsilon \to 0$ gives $p_{\mathrm{corr}}(d) \le p_{\mathrm{corr}}^{|\Phi_d^+\rangle}(d) \le L(M_\rho)/(1 - \rho)$. $\square$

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

| $d$ | Exact $\rho$ | Exact $U$ | `iv.dps` | Leaves | Unique vertices | Max leaf UB | Certified $p_{\mathrm{corr}}^{|\Phi_d^+\rangle}(d) \le$ | Certified $1/p_{\mathrm{corr}}^{|\Phi_d^+\rangle}(d) \ge$ | Unrestricted $1/K_G(5)$ bound (Bene–Vértesi `2612.03114v1`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $4$ | $81/400$ | $267/500$ | $60$ | $55$ | $42$ | $0.53397529 < 0.534$ | $1068/1595 \approx 0.669592$ | $1595/1068 \approx 1.493446$ | $455/704 \approx 0.646307$ (via $\mathrm{Cl}_5$ on $|\Phi_4^+\rangle$) |
| $6$ | $503/2500$ | $518/1000$ | $110$ | $5{,}300$ | $762$ | $0.51799694 < 0.518$ | **$1295/1997 \approx 0.648473$** | **$1997/1295 \approx 1.542085$** | $455/704 \approx 0.646307$ (via 4D Clifford state + 2D balanced padding) |

*Comparison with unrestricted $d = 6$ bounds.* Because Bene and Vértesi (`https://hexagonmath.org/2612.03114v1`, Theorem 1, Eq. (1.9)) prove $K_G(5) \ge 704/455 \approx 1.547253$, embedding the four-dimensional Clifford state $|\Phi_4^+\rangle$ in $\mathbb{C}^6 \otimes \mathbb{C}^6$ with balanced two-dimensional padding gives the strictly tighter unrestricted bound $p_{\mathrm{corr}}(6) \le 455/704 \approx 0.646307$. Our certified Grassmannian Davie–Reeds bound $1295/1997 \approx 0.648473$ is specifically an upper bound for the **full six-dimensional maximally entangled state $|\Phi_6^+\rangle$** (improving substantially over concurrent `#4037`'s linear-kernel $|\Phi_6^+\rangle$ bound $p_{\mathrm{corr}}^{|\Phi_6^+\rangle}(6) \le 0.686846$ and over the earlier finite-matrix Clifford bound $1/1.498904 \approx 0.667154$ of `arXiv:2611.22893`).

*Remark (rank-1 spike limit).* At the rank-1 spike $v_{\mathrm{spike}} = (\sqrt{d-1}, -1/\sqrt{d-1}, \dots, -1/\sqrt{d-1})$, $X_{v_{\mathrm{spike}}} = \sqrt{d+1}\,A_{11}$ where $(A_{11} + 1)/2 \sim \mathrm{Beta}(d/2, d/2)$, matching the exact marginal distribution of a coordinate on $S^d \subset \mathbb{R}^{d+1}$. Thus the spike achieves the exact $(d+1)$-dimensional Davie–Reeds value $\mathrm{DR}(d+1)$ ($1.494108$ for $d=4$, $1.543722$ for $d=6$, $1.572212$ for $d=8$). Our $d = 6$ certificate ($1.542085$) lies within $0.00164$ of $\mathrm{DR}(7)$.

---

## 3. Proof of Theorem 3: Verified Feasible-Vector Lower Bound $K_G(4) \ge 1.4861887987$ on an Explicit $60 \times 720$ Matrix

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

2. **Certified $\mathbb{R}^4$ feasible-vector score:** Summing $M_{ij}\langle u_i, v_j \rangle$ in $50$-digit outward-rounded `mpmath.iv` arithmetic (explicitly dividing by $\|u_i\|\|v_j\|$ to certify exact unit vectors $u_i, v_j \in S^3$) encloses the closed-form algebraic score
   $$S_{M_{60\times 720}}(u, v) = \frac{445200\sqrt{25+5\sqrt{5}} + 324900\sqrt{50+10\sqrt{5}} + 733500\sqrt{10+2\sqrt{5}} + 1335120\sqrt{5+\sqrt{5}} + 3009600\sqrt{2} + 1446480\sqrt{10}}{(1+\sqrt{5})\sqrt{5+\sqrt{5}}}$$
   inside $[2372646.91448483472925576877\ldots,\ 2372646.91448483472925576878\ldots]$. Dividing by $L(M_{60\times 720}) = 1{,}596{,}464$ certifies the feasible-vector lower bound:
   $$K_G(4) \ge \frac{Q_4(M_{60\times 720})}{1{,}596{,}464} \ge \frac{S_{M_{60\times 720}}(u, v)}{1{,}596{,}464} > \mathbf{1.486188798798366}.$$
   This improves upon the earlier explicit $72 \times 360$ matrix benchmark $1.486092$ of Márton et al. (`arXiv:2611.22893`) using $60$ Alice settings instead of $72$ and an exact $11\text{ s}$ verification, while remaining strictly below the stronger concurrent bounds of **Marseille Team Maths** (`https://hexagonmath.org/2612.01243v2`, Theorem 1.1 and Corollary 7.7), who prove $K_G(4) \ge \frac{9{,}624{,}375\pi^2}{63{,}093{,}368} > 1.5055270762$ and prove the existence of a $7{,}984 \times 7{,}984$ integer matrix of rank at most $20$ achieving $Q_4(A)/Q_1(A) > 1.501166$.

3. **Explicit balanced quantum realization on $\mathbb{C}^4 \otimes \mathbb{C}^4$:** Using $\gamma_1 = X \otimes I$, $\gamma_2 = Y \otimes I$, $\gamma_3 = Z \otimes X$, $\gamma_4 = Z \otimes Y$ (verified traceless, Hermitian, anticommuting), $A_i = \sum_{k=1}^4 u_{i,k}\gamma_k$ and $B_j = \sum_{k=1}^4 v_{j,k}\gamma_k^T$ are balanced $\pm 1$ observables on $\mathbb{C}^4$ achieving $\langle \Phi_4^+ | A_i \otimes B_j | \Phi_4^+ \rangle = \langle u_i, v_j \rangle$ (verified to $1.1 \times 10^{-16}$).

---

## 4. Consolidated Summary Table and Remaining Open Questions

| Quantity | Certified lower bound (source) | Certified upper bound (source) | Status |
|---|---|---|---|
| $p_{\mathrm{corr}}(2) = 1/K_G(3)$ (uniform over states) | $1/1.4452157419 \approx 0.691938$ (Vértesi–Pál 2009 Lem. 2 / `#3984` / alt. proof **Thm 1** + Marseille `2612.01243v2` Thm 1.1; earlier $1/1.4546$ via Designolle et al. 2023) | $1/1.44063581809 \approx 0.694138$ (Marseille `2612.01243v2` Thm 1.1; earlier $1/1.438746$ via `2611.22893`) | Uniform identity $p_{\mathrm{corr}}(2)=1/K_G(3)$ established with AGT 2006 singlet theorem (individual product states have threshold $1$); exact value open |
| $p_{\mathrm{corr}}(4)$ | $1/K_G(7)$ (Vértesi–Pál 2009 Lem. 2; alt. weaker $1/K_G(15)$ in **Thm 1** / `#3984`); universal $\ge 25000000/44496791 \approx 0.561838$ (`2610.24417`) | $455/704 \approx 0.646307$ (Bene–Vértesi `2612.03114v1` Thm 1, Eq. (1.9)); Grassmannian DR on $|\Phi_4^+\rangle$: $\le 1068/1595 \approx 0.669592$ (**Thm 2**) | Gap remains; explicit $M_{60\times 720}$ gives feasible-vector $K_G(4) \ge 1.4861887987$ (**Thm 3**; concurrent Marseille `2612.01243v2` gives $K_G(4) > 1.5055270762$) |
| $p_{\mathrm{corr}}(6)$ | $1/K_G(11)$ (Vértesi–Pál 2009 Lem. 2; alt. weaker $1/K_G(35)$ in **Thm 1** / `#3984`); universal $> 0.561838$ (`2610.24417`) | Unrestricted: $455/704 \approx 0.646307$ (Bene–Vértesi `2612.03114v1` via 4D Clifford + 2D padding); full $|\Phi_6^+\rangle$: **$1295/1997 \approx 0.648473$** (**Thm 2**) | Exact values of $p_{\mathrm{corr}}(6)$ and $p_{\mathrm{corr}}^{|\Phi_6^+\rangle}(6)$ remain open |
| $p_{\mathrm{corr}}(d)$ (even $d \ge 8$) | $1/K_G(2d - 1)$ and $1/K_G(2r - 1)$ for Schmidt rank $r$ (Vértesi–Pál 2009 Lem. 2; alt. weaker $1/K_G(d^2 - 1)$ and $1/K_G(\min(d^2-1, r^2))$ in **Thm 1**); universal $> 0.561838$ (`2610.24417`) | $1/K_G(2\lfloor\log_2 d\rfloor + 1)$ (AGT 2006, Thm 4, Eq. (15)); Grassmannian DR on $|\Phi_d^+\rangle$ predicts $\le 1/\mathrm{DR}(d+1)$ | Proving spike optimality analytically for all even $d$ remains open |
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
9. Marseille Team Maths, *The real Grothendieck constant of order four exceeds $3/2$* (2026), https://hexagonmath.org/2612.01243v2 (Theorem 1.1 and Corollary 7.7).
10. E. Bene, T. Vértesi, *The exact hemispherical threshold for cubic Grothendieck kernels* (2026), https://hexagonmath.org/2612.03114v1 (Theorem 1, Eq. (1.9)).
11. Q. Qian, H.-M. Yu, Physics Commons accepted submission #3984 on PC-5544, https://github.com/OpenRSI-Foundation/physics-commons/issues/3984.
12. X. Huang, Physics Commons concurrent submission #4037 on PC-5544, https://github.com/OpenRSI-Foundation/physics-commons/issues/4037.
13. T. Vértesi, K. F. Pál, *Bounding the dimension of bipartite quantum systems*, Phys. Rev. A **79**, 042106 (2009), https://arxiv.org/abs/0812.1572v2 (Lemma 2: $Q^d \le T^{2d-1}$, yielding $p_c(\psi) \ge 1/K_G(2r - 1)$ via Schmidt-support compression and $p_{\mathrm{corr}}(d) \ge 1/K_G(2d - 1)$).
