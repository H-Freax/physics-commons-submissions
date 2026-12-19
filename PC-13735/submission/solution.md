# Quantization and Structural Theory of Levin–Wen Topological Entropy at Mixed-State Fixed Points (PC-13735)

## Executive Summary

We investigate **PC-13735**, which asks whether the mixed-state entanglement-bootstrap axioms **P0**, **M0**, and **M1** of Yang, Shi, and Lee (*Phys. Rev. X* **16**, 041002 (2026); `arXiv:2506.04221`) restrict the Levin–Wen topological entropy $\gamma_{\mathrm{LW}} = \frac{1}{2} I(A : C \mid B)_\sigma$ to discrete values for all two-dimensional finite-dimensional bosonic mixed-state fixed points.

We establish six rigorous structural and quantization theorems derived strictly from **P0**, **M0**, and **M1** (without assuming local purity **A0**, translation invariance, or any global symmetry):

1. **Theorem 1 (Mixed-State Annulus Simplex Theorem):** For every contractible thick annulus $X$ embedded in a disk, the information convex set $\Sigma(X \mid \sigma)$ is a **finite simplex** with pairwise orthogonal extreme points $\{\rho_a\}_{a \in \mathcal{C}}$ ($\mathrm{Tr}(\rho_a \rho_b) = 0$ for $a \neq b$, $|\mathcal{C}| \le \dim\mathcal{H}_X < \infty$), containing the vacuum reduction $\rho_1 = \sigma_X$ as an extreme point. This resolves the companion open problem on the annulus simplex theorem stated in Sec. II.E of Yang–Shi–Lee (`arXiv:2506.04221`).
2. **Theorem 2 (Exact Sector-Weight Formula and Universal Mass Gap):** Writing $\Delta_a := S(\rho_a) - S(\sigma_X) \ge 0$ and $w_a := e^{\Delta_a} \ge 1$ ($w_1 = 1$), the Levin–Wen topological entropy satisfies
   $$e^{2\gamma_{\mathrm{LW}}} = \sum_{a \in \mathcal{C}} w_a \ge |\mathcal{C}|.$$
   Consequently, for **every** mixed-state fixed point (pure, mixed, or classical, with arbitrary finite site Hilbert-space dimensions), the open interval $\big(0, \frac{1}{2}\log 2\big)$ is strictly forbidden:
   $$\gamma_{\mathrm{LW}} \in \{0\} \cup \left[\frac{1}{2}\log 2, \infty\right),$$
   and any fixed point with $|\mathcal{C}| \ge k$ annulus sectors satisfies $\gamma_{\mathrm{LW}} \ge \frac{1}{2}\log k$.
3. **Theorem 3 (Koashi–Imoto $C^*$-Algebra Structure of All Information Convex Sets):** For every finite embedded region $\Omega$, $\Sigma(\Omega \mid \sigma)$ coincides with the fixed-point state space of the local Petz recovery channels on $\mathcal{K}_\Omega := \mathrm{supp}(\rho^\star_\Omega)$ and admits the exact decomposition
   $$\mathcal{K}_\Omega = \bigoplus_{j=1}^m \left(\mathcal{H}_{A_j} \otimes \mathcal{H}_{B_j}\right), \qquad \Sigma(\Omega \mid \sigma) = \left\{\bigoplus_{j=1}^m p_j\left(\tau_{A_j} \otimes \omega_{B_j}\right) \;\middle|\; \tau_{A_j} \in \mathcal{D}(\mathcal{H}_{A_j})\right\}.$$
4. **Theorem 4 (Mixed-State Merging Lemma, Pair-of-Pants Decomposition, and Commutative Hypergroup Structure):** Using only the Hayden–Jozsa–Petz–Winter (HJPW) structure theorem and Petz recovery maps (no **A0**), states in $\Sigma(AB)$ and $\Sigma(BC)$ agreeing on a thick overlap $B$ (disk or annulus) merge uniquely into a Markov state in $\Sigma(ABC)$. On a contractible pair of pants $Y$, $\Sigma(Y) = \bigoplus_{a,b,c \in \mathcal{C}} \Sigma_{ab}^c(Y)$ orthogonally, each sector $a$ has a unique anti-sector $\bar{a}$ with $w_{\bar{a}} = w_a$ and $\Sigma_{a\bar{a}}^1(Y) = \{\rho_{a\bar{a}}^1\}$, and the weights $W_{ab}^c := \max_{\rho \in \Sigma_{ab}^c(Y)} e^{S(\rho) - S(\sigma_Y)}$ obey all three merging sum rules ($w_a w_b = \sum_c W_{ab}^c$, $w_a w_c = \sum_b W_{ab}^c$, $w_b w_c = \sum_a W_{ab}^c$), cyclic/braiding symmetry, and four-punctured-sphere associativity. Thus $(\mathcal{C}, *, 1, \bar{\cdot}, w)$ with $P_{ab}^c := W_{ab}^c/(w_a w_b)$ forms a **finite commutative hypergroup** with Haar weights $w_a \ge 1$ and total mass $e^{2\gamma_{\mathrm{LW}}}$. Importantly, we show that the 1-parameter family of 2-element commutative hypergroups $H_w$ ($w_1 = 1$, $w_a = w \ge 1$, $W_{aa}^1 = w$, $W_{aa}^a = w^2 - w$) satisfies all of these sphere/pants sum rules for every continuous $w \ge 1$, demonstrating that pair-of-pants merging identities alone cannot establish quantization above $\frac{1}{2}\log 2$.
5. **Theorem 5 (Complete Exact Quantization for All Classical and Single-Block Quantum Mixed-State Fixed Points):** By analyzing the figure-eight partition $Y = L M R B$ ($B = B_1 \cup B_2$), where $I(L : R \mid MB)_\sigma = 0$ and $\sigma_{X_i} = \lambda \Pi_{X_i} \rho^\star_{X_i}$ ($\lambda = e^{2\gamma_{\mathrm{LW}}}$), we prove:
   - **(a) All Classical Fixed Points:** For every classical probability distribution $P(\mathbf{x})$ (diagonal density matrix) on a 2D finite-alphabet lattice satisfying **P0**, **M0**, and **M1**, the conditional vacuum support induces an exact partition of $\mathrm{supp}(\mu_M)$ into $N$ pairwise disjoint equivalence classes each of measure $1/\lambda$, forcing
     $$w_a \in \mathbb{Z}_{\ge 1} \quad (\forall a \in \mathcal{C}), \qquad e^{2\gamma_{\mathrm{LW}}} = N \in \mathbb{Z}_{\ge 1}, \qquad \gamma_{\mathrm{LW}} = \frac{1}{2}\log N,$$
     together with integer fusion coefficients $N_{ab}^c := W_{ab}^c / w_c \in \mathbb{Z}_{\ge 0}$.
   - **(b) Single-Block / Conditionally-Separable Quantum Fixed Points:** For every quantum mixed-state fixed point whose figure-eight vacuum satisfies a single-block HJPW factorization on $B$ (equivalently, $\sigma_{LRB}$ is block-separable across $L \mid R$ in the $\rho^\star_B$ decomposition), the vacuum projector decomposes as $\Pi_{LR} = \bigoplus_{r=1}^N E_r \otimes F_r$ with $\mathrm{Tr}(E_r \tau_L) = \mathrm{Tr}(F_r \tau_R) = 1/\lambda$, again forcing $\lambda = N \in \mathbb{Z}_{\ge 1}$ and $\gamma_{\mathrm{LW}} = \frac{1}{2}\log N$.
6. **Theorem 6 (Canonical Purification Local Purity Theorem and Multi-Block Frontier):** For every mixed state $\sigma$ obeying **P0** and **M0** above scale $l_0$, its canonical purification $|\sqrt{\sigma}\rangle \in \mathcal{H}_\Lambda \otimes \mathcal{H}_{\Lambda'}$ satisfies the pure-state local purity axiom **A0** ($I(UU' : EE')_{|\sqrt{\sigma}\rangle} = 0$) **exactly** above scale $3 l_0$, with entanglement entropy localized on the boundary collar via the reflected entropy $S(R R')_{|\sqrt{\sigma}\rangle} = S_R(B_{\mathrm{in}} : B_{\mathrm{out}})_{\sigma_{B_{\mathrm{in}} B_{\mathrm{out}}}}$. Conversely, we exhibit an explicit 8-party local Markov model proving that **A1** of $|\sqrt{\sigma}\rangle$ does not automatically follow from single-layer **P0**, **M0**, **M1** (though it holds at doubled buffer scale $2 l_0$ on nilpotent zero-correlation-length Markov chains). Finally, we audit candidate continuous deformations (biased-plaquette $\mathbb{Z}_2$ loop gas, finite-$T_m$ toric code, partial Pauli dephasing, heralded dephasing, and $H_w$ 2D state sums), showing quantitatively how each violates **P0**, **M0**, or **M1** away from discrete fixed points.

**Honest scope and open frontier:** While our results completely settle quantization for all classical fixed points ($\gamma_{\mathrm{LW}} = \frac{1}{2}\log N$), settle the annulus simplex theorem and $C^*$-algebra structure for all quantum mixed states, and prove the universal mass gap $\gamma_{\mathrm{LW}} \notin (0, \frac{1}{2}\log 2)$ for all quantum mixed states, the full discreteness of $\gamma_{\mathrm{LW}}$ above $\frac{1}{2}\log 2$ for **general non-pure, non-classical** quantum mixed-state fixed points (where the HJPW decomposition of $M B$ on the figure-eight entangles $M$ and $B$ across multiple blocks) remains open.

---

## 1. Setup, Axioms, and Preliminary Properties

Consider a two-dimensional bosonic lattice $\Lambda$ with finite-dimensional site Hilbert spaces $\mathcal{H}_x$ ($\dim \mathcal{H}_x < \infty$) and a global density matrix $\sigma$ satisfying the mixed-state entanglement-bootstrap axioms **P0**, **M0**, and **M1** of Yang–Shi–Lee (`arXiv:2506.04221`, Sec. II.A) above a fixed coarse-graining length scale $l_0$:

- **P0 (Local recoverability):** For any disk $U$, collar $V$ around $U$, and global complement $E = (UV)^c$,
  $$I(U : E \mid V)_\sigma := S(UV)_\sigma + S(VE)_\sigma - S(V)_\sigma - S(UVE)_\sigma = 0.$$
- **M0 (No long-range correlation):** For any local patch containing $U$ and collar $V$, with $W$ the exterior of $V$ in the patch,
  $$I(U : W)_\sigma := S(U)_\sigma + S(W)_\sigma - S(UW)_\sigma = 0.$$
- **M1 (Spatial uniformity):** Splitting the collar $V$ into two touching arcs $V_1$ and $V_2$ and tracing out $V_2$,
  $$I(U : W \mid V_1)_\sigma = 0.$$

By Proposition 1 of Appendix A.1 in `arXiv:2506.04221`, **P0** combined with **M0** and **M1** implies their global versions **M0\*** ($I(U : E)_\sigma = 0$) and **M1\*** ($I(U : E \mid V_1)_\sigma = 0$).

For any finite embedded region $\Omega \subseteq \Lambda$ (possibly with entanglement boundary), the **information convex set** $\Sigma(\Omega \mid \sigma)$ (`arXiv:2506.04221`, Def. 2) is the set of density matrices $\rho_\Omega \in \mathcal{D}(\mathcal{H}_\Omega)$ satisfying:
1. *(Local indistinguishability)* $\rho_b = \sigma_b$ for every bounded-radius ball $b \subset \Omega$;
2. *(Bulk and boundary local recoverability)* $I(E' : C \mid B)_\rho = 0$ for every bulk and boundary **P0** partition $(C, B, E')$ of $\Omega$, equivalently $(\mathrm{Id}_{E'} \otimes \mathcal{E}^\sigma_{B \to BC})(\rho_{E' B}) = \rho_{E' BC}$, where $\mathcal{E}^\sigma_{B \to BC}(X) := \sigma_{BC}^{1/2}(\sigma_B^{-1/2} X \sigma_B^{-1/2} \otimes I_C)\sigma_{BC}^{1/2}$ is the reference Petz recovery channel.

By Appendix B of `arXiv:2506.04221`, **P0**, **M0**, and **M1** yield:
- $\Sigma(D \mid \sigma) = \{\sigma_D\}$ for every disk $D$ (Lemma 3);
- The **Isomorphism Theorem**: if $\Omega \sim \Omega'$ by smooth boundary deformations, then $\Sigma(\Omega \mid \sigma) \cong \Sigma(\Omega' \mid \sigma)$ via compositions of partial traces and local Petz maps $\mathcal{E}^\sigma$, preserving convex combinations, trace distance, Uhlmann fidelity, relative entropy, and von Neumann entropy differences;
- For a contractible thick annulus $X = A B_1 C B_2$ ($B = B_1 \cup B_2$) embedded in a disk, the vacuum reduction $\sigma_X$ is an extreme point achieving the global minimum of $S(\cdot)$ on $\Sigma(X \mid \sigma)$ (Lemma 5), and the memory capacity satisfies (Prop. 6):
  $$\mathcal{Q}(X \mid \sigma) := \max_{\rho, \lambda \in \Sigma(X \mid \sigma)} [S(\rho) - S(\lambda)] = S(\rho^\star_X) - S(\sigma_X) = 2\gamma_{\mathrm{LW}},$$
  where $\rho^\star_X \in \Sigma(X \mid \sigma)$ is the unique maximum-entropy state, satisfying $I(A : C \mid B)_{\rho^\star} = 0$.

---

## 2. Theorem 1: Mixed-State Annulus Simplex Theorem

**Theorem 1.** *Let $\sigma$ satisfy **P0**, **M0**, and **M1** above scale $l_0$, and let $X$ be a contractible thick annulus embedded in a disk. Then $\Sigma(X \mid \sigma)$ is a finite simplex whose extreme points $\{\rho_a\}_{a \in \mathcal{C}}$ ($|\mathcal{C}| \le \dim\mathcal{H}_X < \infty$) are pairwise orthogonal ($\mathrm{Tr}(\rho_a \rho_b) = 0$ for $a \neq b$), with $\rho_1 := \sigma_X \in \mathrm{ext}(\Sigma(X \mid \sigma))$.*

### Proof

By the Isomorphism Theorem, we may thicken $X$ (without changing the convex/metric/entropic isomorphism class of $\Sigma(X \mid \sigma)$) so that $X$ decomposes into three disjoint concentric annuli: an inner annulus $X_1$, a thick middle buffer annulus $X_m$ (width $\ge 2 l_0$), and an outer annulus $X_2$. Denote the restriction channels $\Phi_1 := \mathrm{Tr}_{X_m X_2} : \Sigma(X) \to \Sigma(X_1)$ and $\Phi_2 := \mathrm{Tr}_{X_1 X_m} : \Sigma(X) \to \Sigma(X_2)$. By the Isomorphism Theorem, $\Phi_1$ and $\Phi_2$ are affine bijections with CPTP inverses $\Psi_1 : \Sigma(X_1) \to \Sigma(X)$ and $\Psi_2 : \Sigma(X_2) \to \Sigma(X)$.

**Step 1 (Concentric Steering Lemma).** Let $\rho \in \Sigma(X)$ and let $M_{X_1} \ge 0$ be any positive semidefinite operator on $\mathcal{H}_{X_1}$ with $p := \mathrm{Tr}(M_{X_1} \rho_{X_1}) > 0$. Define the steered density matrix on $X_2$:
$$\tilde{\rho}_{X_2}(M) := \frac{1}{p} \mathrm{Tr}_{X_1}\!\Big((M_{X_1} \otimes I_{X_2}) \rho_{X_1 X_2}\Big), \qquad \rho_{X_1 X_2} := \mathrm{Tr}_{X_m}(\rho).$$
We prove that $\tilde{\rho}_{X_2}(M) \in \Sigma(X_2 \mid \sigma)$:
1. *Local indistinguishability:* Let $b \subset X_2$ be any bounded-radius disk. Because $X_m$ separates $X_1$ from $X_2$, the disk $b$ is separated from $X_1$ by a collar inside $X$. Since $\rho \in \Sigma(X)$ inherits **M0\*** (Appendix B, Fig. 12 of `arXiv:2506.04221`), we have $I(b : X_1)_\rho = 0$, hence $\rho_{b \cup X_1} = \rho_b \otimes \rho_{X_1} = \sigma_b \otimes \rho_{X_1}$. Therefore,
   $$\tilde{\rho}_b(M) = \frac{1}{p} \mathrm{Tr}_{X_1}\!\Big((M_{X_1} \otimes I_b)(\sigma_b \otimes \rho_{X_1})\Big) = \sigma_b.$$
2. *Bulk and boundary local recoverability:* Let $(C, B, E')$ be any bulk or boundary **P0** partition of $X_2$ (with $E' = X_2 \setminus (BC)$).
   - If $(C, B)$ lies in the bulk or at the outer boundary of $X_2$, then $(C, B)$ is directly a bulk or boundary **P0** configuration of $X$, so $I(X_1 X_m E' : C \mid B)_\rho = 0$. By strong subadditivity (SSA), $I(X_1 E' : C \mid B)_{\rho_{X_1 X_2}} = 0$.
   - If $(C, B)$ lies at the inner boundary of $X_2$ (so $C$ is a half-disk touching $\partial_{\mathrm{in}} X_2$ and $B \subset X_2$ is a semicircular collar around $C$), let $D \subset X_m$ be the complementary semicircular collar inside $X_m$ such that $B \cup D$ is a full annular collar around $C$ in $X$ (disjoint from $X_1$ since $X_m$ has width $\ge 2 l_0$). By **M1\*** for $\rho \in \Sigma(X)$ (Appendix B, Fig. 12 right panel of `arXiv:2506.04221`), $I(X \setminus (BCD) : C \mid B)_\rho = 0$. Since $X_1 E' \subseteq X \setminus (BCD)$, SSA again gives $I(X_1 E' : C \mid B)_{\rho_{X_1 X_2}} = 0$.
   In all cases, the Petz recovery map $\mathcal{E}^\sigma_{B \to BC}$ satisfies $(\mathrm{Id}_{X_1 E'} \otimes \mathcal{E}^\sigma_{B \to BC})(\rho_{X_1 E' B}) = \rho_{X_1 E' BC}$. Multiplying by $M_{X_1} \otimes I_{E' BC}$ and taking $\frac{1}{p}\mathrm{Tr}_{X_1}$ commutes with $\mathrm{Id}_{E'} \otimes \mathcal{E}^\sigma_{B \to BC}$, yielding
   $$\big(\mathrm{Id}_{E'} \otimes \mathcal{E}^\sigma_{B \to BC}\big)\big(\tilde{\rho}_{E' B}(M)\big) = \tilde{\rho}_{E' BC}(M),$$
   so $I(E' : C \mid B)_{\tilde{\rho}(M)} = 0$. Hence $\tilde{\rho}_{X_2}(M) \in \Sigma(X_2 \mid \sigma)$.

**Step 2 (Factorization of Extreme Points).** Let $\rho \in \mathrm{ext}(\Sigma(X \mid \sigma))$. Since $\Phi_2$ is an affine isomorphism, $\rho_{X_2} \in \mathrm{ext}(\Sigma(X_2 \mid \sigma))$. For any operator $0 \le M_{X_1} \le I_{X_1}$ with $0 < p = \mathrm{Tr}(M_{X_1}\rho_{X_1}) < 1$, we have the convex decomposition
$$\rho_{X_2} = p \, \tilde{\rho}_{X_2}(M) + (1 - p) \, \tilde{\rho}_{X_2}(I_{X_1} - M)$$
with both summands in $\Sigma(X_2 \mid \sigma)$ by Step 1. Extremality of $\rho_{X_2}$ forces $\tilde{\rho}_{X_2}(M) = \rho_{X_2}$, so $\mathrm{Tr}_{X_1}((M_{X_1} \otimes I_{X_2})\rho_{X_1 X_2}) = \mathrm{Tr}(M_{X_1}\rho_{X_1})\rho_{X_2}$ for all $0 \le M_{X_1} \le I_{X_1}$. By linearity over $\mathcal{B}(\mathcal{H}_{X_1})$,
$$\rho_{X_1 X_2} = \rho_{X_1} \otimes \rho_{X_2}.$$

**Step 3 (Pairwise Orthogonality via Uhlmann Fidelity).** Let $\rho, \lambda \in \mathrm{ext}(\Sigma(X \mid \sigma))$, and let $F(\alpha, \beta) := \|\sqrt{\alpha}\sqrt{\beta}\|_1$ be the Uhlmann fidelity. The partial trace $\mathrm{Tr}_{X_m} : \Sigma(X) \to \mathrm{Tr}_{X_m}(\Sigma(X))$ is CPTP-invertible on $\Sigma(X)$ because $\Psi_1 \circ \mathrm{Tr}_{X_2} \circ \mathrm{Tr}_{X_m} = \Psi_1 \circ \Phi_1 = \mathrm{Id}_{\Sigma(X)}$. By monotonicity of $F$ under CPTP maps in both directions,
$$F(\rho_X, \lambda_X) = F(\rho_{X_1}, \lambda_{X_1}) = F(\rho_{X_2}, \lambda_{X_2}) = F(\rho_{X_1 X_2}, \lambda_{X_1 X_2}).$$
Substituting Step 2 and using multiplicativity of $F$ on tensor products gives
$$F(\rho_X, \lambda_X) = F(\rho_{X_1} \otimes \rho_{X_2}, \, \lambda_{X_1} \otimes \lambda_{X_2}) = F(\rho_{X_1}, \lambda_{X_1}) F(\rho_{X_2}, \lambda_{X_2}) = F(\rho_X, \lambda_X)^2.$$
Thus $F(\rho_X, \lambda_X) \in \{0, 1\}$. If $\rho \neq \lambda$, then $F(\rho_X, \lambda_X) = 0$, hence $\mathrm{Tr}(\rho_X \lambda_X) = 0$.

**Step 4 (Finite Simplex).** Because $\dim\mathcal{H}_X < \infty$, any family of pairwise orthogonal density matrices on $\mathcal{H}_X$ has cardinality $|\mathcal{C}| \le \dim\mathcal{H}_X < \infty$. Since $\Sigma(X \mid \sigma)$ is compact and convex, the Krein–Milman theorem gives $\Sigma(X \mid \sigma) = \mathrm{conv}\{\rho_a\}_{a \in \mathcal{C}}$, and pairwise orthogonality makes the convex weights unique. Finally, $\rho_1 = \sigma_X \in \mathrm{ext}(\Sigma(X \mid \sigma))$ by Lemma 5 of `arXiv:2506.04221`. $\blacksquare$

---

## 3. Theorem 2: Exact Sector-Weight Formula and Universal Mass Gap

**Theorem 2.** *Under **P0**, **M0**, and **M1**, define $\Delta_a := S(\rho_a) - S(\sigma_X)$ and $w_a := e^{\Delta_a}$ for each $a \in \mathcal{C}$. Then $w_1 = 1$, $w_a \ge 1$ for all $a \in \mathcal{C}$, the unique maximum-entropy state of $\Sigma(X \mid \sigma)$ is*
$$\rho^\star_X = \sum_{a \in \mathcal{C}} p_a^\star \rho_a, \qquad p_a^\star = \frac{w_a}{\lambda}, \qquad \lambda := \sum_{a \in \mathcal{C}} w_a = e^{2\gamma_{\mathrm{LW}}}.$$
*In particular, for every mixed-state fixed point:*
$$\gamma_{\mathrm{LW}} = \frac{1}{2}\log\!\left(\sum_{a \in \mathcal{C}} w_a\right) \in \{0\} \cup \left[\frac{1}{2}\log 2, \, \infty\right),$$
*and more generally $\gamma_{\mathrm{LW}} \ge \frac{1}{2}\log |\mathcal{C}|$.*

### Proof

By Lemma 5 of `arXiv:2506.04221`, $\sigma_X$ minimizes $S(\cdot)$ on $\Sigma(X \mid \sigma)$, so $\Delta_a \ge 0$ and $w_a = e^{\Delta_a} \ge 1$ for all $a \in \mathcal{C}$, with $w_1 = e^0 = 1$. For any state $\rho = \sum_{a \in \mathcal{C}} p_a \rho_a \in \Sigma(X \mid \sigma)$, pairwise orthogonality of $\{\rho_a\}$ (Theorem 1) yields the exact entropy formula
$$S(\rho) - S(\sigma_X) = \sum_{a \in \mathcal{C}} p_a \Delta_a - \sum_{a \in \mathcal{C}} p_a \log p_a = \log\lambda - D_{\mathrm{KL}}(p \,\|\, p^\star),$$
where $\lambda := \sum_{a \in \mathcal{C}} w_a$ and $p_a^\star := w_a / \lambda$. By non-negativity of KL divergence, the maximum over all probability distributions $p$ is uniquely achieved at $p = p^\star$, giving $\mathcal{Q}(X \mid \sigma) = S(\rho^\star_X) - S(\sigma_X) = \log\lambda$. By Proposition 6 of `arXiv:2506.04221`, $\mathcal{Q}(X \mid \sigma) = 2\gamma_{\mathrm{LW}}$, hence $e^{2\gamma_{\mathrm{LW}}} = \lambda = \sum_{a \in \mathcal{C}} w_a$.

Finally, if $|\mathcal{C}| = 1$, then $\lambda = w_1 = 1$ and $\gamma_{\mathrm{LW}} = 0$. If $|\mathcal{C}| \ge 2$, then $\lambda = 1 + \sum_{a \neq 1} w_a \ge |\mathcal{C}| \ge 2$, so $\gamma_{\mathrm{LW}} = \frac{1}{2}\log\lambda \ge \frac{1}{2}\log|\mathcal{C}| \ge \frac{1}{2}\log 2$. Thus no mixed-state fixed point obeying **P0**, **M0**, and **M1** can have $0 < \gamma_{\mathrm{LW}} < \frac{1}{2}\log 2$. $\blacksquare$

**Corollary 2.1 (Vacuum Support Projector Identity).** *Let $\Pi_a$ denote the orthogonal projector onto $\mathrm{supp}(\rho_a) \subseteq \mathcal{H}_X$. Then the projectors $\{\Pi_a\}_{a \in \mathcal{C}}$ are pairwise orthogonal, commute with $\rho^\star_X$, and satisfy*
$$\Pi_a \rho^\star_X = \rho^\star_X \Pi_a = p_a^\star \rho_a = \frac{w_a}{\lambda}\rho_a \quad (\forall a \in \mathcal{C}), \qquad \Pi_1 \rho^\star_X = \rho^\star_X \Pi_1 = \frac{1}{\lambda}\sigma_X.$$
*Proof:* Immediate from $\rho^\star_X = \sum_{b \in \mathcal{C}} p_b^\star \rho_b$ and $\Pi_a \rho_b = \delta_{ab} \rho_a$. $\blacksquare$

---

## 4. Theorem 3: Koashi–Imoto $C^*$-Algebra Structure of All Information Convex Sets

**Theorem 3.** *Let $\Omega \subseteq \Lambda$ be any finite embedded region, let $\rho^\star_\Omega \in \Sigma(\Omega \mid \sigma)$ be its unique maximum-entropy state, and set $\mathcal{K}_\Omega := \mathrm{supp}(\rho^\star_\Omega) \subseteq \mathcal{H}_\Omega$. Then $\Sigma(\Omega \mid \sigma)$ coincides with the set of density matrices supported in $\mathcal{K}_\Omega$ that are fixed by all local bulk and boundary Petz recovery channels $\Phi_i := (\mathrm{Id}_{E_i} \otimes \mathcal{E}^\sigma_{B_i \to B_i C_i}) \circ \mathrm{Tr}_{C_i}$. Consequently, there is a finite orthogonal decomposition*
$$\mathcal{K}_\Omega = \bigoplus_{j=1}^m \left(\mathcal{H}_{A_j} \otimes \mathcal{H}_{B_j}\right)$$
*and fixed full-rank density matrices $\omega_{B_j} \in \mathcal{D}(\mathcal{H}_{B_j})$ such that*
$$\Sigma(\Omega \mid \sigma) = \left\{ \bigoplus_{j=1}^m p_j \left(\tau_{A_j} \otimes \omega_{B_j}\right) \;\middle|\; p_j \ge 0, \ \sum_{j=1}^m p_j = 1, \ \tau_{A_j} \in \mathcal{D}(\mathcal{H}_{A_j}) \right\}.$$

### Proof

Let $\{\Phi_i\}_{i=1}^r$ be the finite list of local bulk and boundary Petz recovery channels on $\Omega$ appearing in Def. 2 of `arXiv:2506.04221`, and set $\overline{\Phi} := \frac{1}{r}\sum_{i=1}^r \Phi_i$. Every $\rho \in \Sigma(\Omega \mid \sigma)$ satisfies $\Phi_i(\rho) = \rho$ for all $i$, and $\mathrm{supp}(\rho) \subseteq \mathcal{K}_\Omega$ (otherwise $(1-t)\rho^\star_\Omega + t\rho$ would have infinite right derivative of von Neumann entropy at $t = 0^+$, contradicting maximality of $S(\rho^\star_\Omega)$). Thus $\Sigma(\Omega \mid \sigma) \subseteq \mathcal{D}(\mathcal{F}(\overline{\Phi}))$, where $\mathcal{F}(\overline{\Phi}) := \{X \in \mathcal{B}(\mathcal{K}_\Omega) : \overline{\Phi}(X) = X\}$.

Because $\rho^\star_\Omega > 0$ on $\mathcal{K}_\Omega$ is a faithful fixed state of every $\Phi_i$, the Petz dual $\Phi_i^*$ (adjoint with respect to the GNS inner product $\langle X, Y \rangle_{\rho^\star} := \mathrm{Tr}(\rho^\star_\Omega X^\dagger Y)$) is a unital completely positive contraction for every $i$. By strict convexity of the Hilbert-space norm $\|\cdot\|_{\rho^\star}$, $\overline{\Phi}^*(X) = X \iff \Phi_i^*(X) = X$ for all $i$, and taking the GNS adjoint implies $\mathcal{F}(\overline{\Phi}) = \bigcap_{i=1}^r \mathcal{F}(\Phi_i)$. Applying the Koashi–Imoto / Blume-Kohout–Ng–Poulin–Viola structure theorem for fixed points of CPTP maps with a faithful fixed state $\rho^\star_\Omega > 0$ yields the decomposition $\mathcal{K}_\Omega = \bigoplus_{j=1}^m (\mathcal{H}_{A_j} \otimes \mathcal{H}_{B_j})$ and $\mathcal{F}(\overline{\Phi}) = \bigoplus_{j=1}^m (\mathcal{B}(\mathcal{H}_{A_j}) \otimes \omega_{B_j})$.

It remains to prove the reverse inclusion $\mathcal{D}(\mathcal{F}(\overline{\Phi})) \subseteq \Sigma(\Omega \mid \sigma)$, i.e., that every $\rho \in \mathcal{D}(\mathcal{F}(\overline{\Phi}))$ automatically satisfies $\rho_b = \sigma_b$ for every bounded-radius ball $b \subset \Omega$. By Lemma 3 of `arXiv:2506.04221` (disk Markov gluing from **M1**), it suffices to show $\rho_{C_0} = \sigma_{C_0}$ for every sufficiently small bulk or boundary ball $C_0 \subset \Omega$. Choose a concentric buffer $B_0$ around $C_0$ (setting $C := C_0 \cup B_0$) and a collar $B$ around $C$ (semicircular if $C_0$ touches $\partial\Omega$), so that $(C, B)$ is a valid local **P0** region in $\Omega$ and $C_0$ is separated from $B$ by $B_0$. Then:
1. By **M0** on $\sigma$ (since $B_0$ separates $C_0$ from $B$ inside the disk $C_0 B_0 B$), $\sigma_{B C_0} = \sigma_B \otimes \sigma_{C_0}$.
2. Because $\rho \in \mathcal{D}(\mathcal{F}(\overline{\Phi}))$ is fixed by $\mathcal{E}^\sigma_{B \to B B_0 C_0} \circ \mathrm{Tr}_{B_0 C_0}$ and $\mathrm{supp}(\rho_B) \subseteq \mathrm{supp}(\rho^\star_B) = \mathrm{supp}(\sigma_B)$, define the CPTP map $\mathcal{M} := \mathrm{Tr}_{B_0} \circ \mathcal{E}^\sigma_{B \to B B_0 C_0} : \mathcal{B}(\mathrm{supp}(\sigma_B)) \to \mathcal{B}(\mathrm{supp}(\sigma_B) \otimes \mathcal{H}_{C_0})$ and $\Psi := \mathrm{Tr}_{C_0} \circ \mathcal{M}$. Both $\sigma_B > 0$ and $\rho_B$ are fixed points of $\Psi$, with $\mathcal{M}(\sigma_B) = \sigma_B \otimes \sigma_{C_0}$ and $\mathcal{M}(\rho_B) = \rho_{B C_0}$.
3. By Koashi–Imoto applied to $\Psi$ on $\mathrm{supp}(\sigma_B)$, its fixed-point space has the form $\mathcal{F}(\Psi) = \bigoplus_k \mathcal{B}(\mathcal{H}_{L_k}) \otimes \nu_{R_k}$, containing both $\sigma_B = \bigoplus_k q_k \tau_{L_k} \otimes \nu_{R_k}$ (with $\tau_{L_k} > 0$) and $\rho_B$. On each block $k$, the CPTP map $\tilde{\mathcal{M}}_k(X) := \mathrm{Tr}_{R_k}(\mathcal{M}(X \otimes \nu_{R_k})) : \mathcal{B}(\mathcal{H}_{L_k}) \to \mathcal{B}(\mathcal{H}_{L_k} \otimes \mathcal{H}_{C_0})$ satisfies $\mathrm{Tr}_{C_0} \circ \tilde{\mathcal{M}}_k = \mathrm{Id}_{\mathcal{B}(\mathcal{H}_{L_k})}$. By the No-Information-Without-Disturbance theorem (any isometric Stinespring dilation of the identity channel is trivial on the environment), there exists a fixed state $\gamma_{C_0}^{(k)}$ such that $\tilde{\mathcal{M}}_k(X) = X \otimes \gamma_{C_0}^{(k)}$ for all $X \in \mathcal{B}(\mathcal{H}_{L_k})$. Evaluating on $\sigma_B = \bigoplus_k q_k \tau_{L_k} \otimes \nu_{R_k}$ and comparing orthogonal blocks in $\mathcal{M}(\sigma_B) = \sigma_B \otimes \sigma_{C_0}$ forces $\gamma_{C_0}^{(k)} = \sigma_{C_0}$ for every $k$.
4. Hence $\rho_{C_0} = \mathrm{Tr}_B(\mathcal{M}(\rho_B)) = \sum_k \mathrm{Tr}_{L_k}(\rho_{L_k}) \sigma_{C_0} = \sigma_{C_0}$.

Therefore $\mathcal{D}(\mathcal{F}(\overline{\Phi})) = \Sigma(\Omega \mid \sigma)$. $\blacksquare$

---

## 5. Theorem 4: Mixed-State Merging Lemma, Pair-of-Pants Fusion Decomposition, and Commutative Hypergroup Structure

### 5.1 Mixed-State Merging Lemma (Without Local Purity A0)

**Lemma 4.1 (Mixed-State Merging).** *Let $AB$ and $BC$ be embedded regions overlapping on a thick region $B = B_L \cup B_R$ (either a thick disk or a thick annulus, with $B_L$ adjacent to $A$ and $B_R$ adjacent to $C$) such that every bounded-radius ball in $ABC$ lies inside $AB$ or $BC$. Suppose $\rho_{AB} \in \Sigma(AB \mid \sigma)$ and $\lambda_{BC} \in \Sigma(BC \mid \sigma)$ agree on $B$: $\rho_B = \lambda_B$. Then there exists a unique quantum Markov state $\tau_{ABC} \in \Sigma(ABC \mid \sigma)$ satisfying*
$$\tau_{AB} = \rho_{AB}, \qquad \tau_{BC} = \lambda_{BC}, \qquad I(A : C \mid B)_\tau = 0,$$
*and its von Neumann entropy is $S(\tau_{ABC}) = S(\rho_{AB}) + S(\lambda_{BC}) - S(\rho_B)$.*

*Proof.* By boundary **P0** for $\rho_{AB} \in \Sigma(AB)$ along $B_R$ and for $\lambda_{BC} \in \Sigma(BC)$ along $B_L$, we have $I(A : B_R \mid B_L)_\rho = 0$ and $I(B_L : C \mid B_R)_\lambda = 0$. Applying the HJPW structure theorem to $I(B_L : C \mid B_R)_\lambda = 0$ decomposes $\mathrm{supp}(\lambda_{B_R}) = \bigoplus_k \mathcal{H}_{B_{R,1}^k} \otimes \mathcal{H}_{B_{R,2}^k}$ such that
$$\lambda_{B_L B_R C} = \bigoplus_k q_k \, \omega^{(k)}_{B_L B_{R,1}^k} \otimes \zeta^{(k)}_{B_{R,2}^k C}.$$
Tracing out $C$ gives $\rho_{B_L B_R} = \lambda_{B_L B_R} = \bigoplus_k q_k \, \omega^{(k)}_{B_L B_{R,1}^k} \otimes \zeta^{(k)}_{B_{R,2}^k}$. Since $I(A : B_R \mid B_L)_\rho = 0$, the Petz map $\mathcal{E}^{\rho}_{B_L \to A B_L}$ acts solely on $B_L$ and maps $\omega^{(k)}_{B_L B_{R,1}^k}$ to $\eta^{(k)}_{A B_L B_{R,1}^k}$ without disturbing the orthogonal blocks $k$ or the tensor factor $\zeta^{(k)}_{B_{R,2}^k}$, giving
$$\rho_{A B_L B_R} = \bigoplus_k q_k \, \eta^{(k)}_{A B_L B_{R,1}^k} \otimes \zeta^{(k)}_{B_{R,2}^k}.$$
Define $\tau_{ABC} := (\mathrm{Id}_{A B_L} \otimes \mathcal{E}^\lambda_{B_R \to B_R C})(\rho_{A B_L B_R})$. Because $\mathcal{E}^\lambda_{B_R \to B_R C}$ acts block-by-block as $\mathrm{Id}_{B_{R,1}^k} \otimes \mathcal{E}^{\zeta^{(k)}}_{B_{R,2}^k \to B_{R,2}^k C}$, we obtain
$$\tau_{ABC} = \bigoplus_k q_k \, \eta^{(k)}_{A B_L B_{R,1}^k} \otimes \zeta^{(k)}_{B_{R,2}^k C}.$$
Directly from this explicit block form: $\mathrm{Tr}_C(\tau_{ABC}) = \rho_{AB}$, $\mathrm{Tr}_A(\tau_{ABC}) = \lambda_{BC}$, and $I(A : C \mid B_L B_R)_\tau = 0$. Every local disk $b \subset ABC$ lies inside $AB$ or $BC$, so $\tau_b = \sigma_b$; likewise every local bulk/boundary **P0** Petz recovery map acts inside $AB$ or $BC$ and commutes with the opposite Petz extension, so $\tau_{ABC} \in \Sigma(ABC \mid \sigma)$. Uniqueness follows from Petz recovery: any state $\tilde{\tau}$ with $\tilde{\tau}_{AB} = \rho_{AB}$, $\tilde{\tau}_{BC} = \lambda_{BC}$, and $I(A : C \mid B)_{\tilde{\tau}} = 0$ must equal $(\mathrm{Id}_A \otimes \mathcal{E}^\lambda_{B \to BC})(\rho_{AB}) = \tau_{ABC}$. $\blacksquare$

### 5.2 Pair-of-Pants Fusion Decomposition and Finite Commutative Hypergroup

Let $Y$ be a contractible pair of pants (a disk $D$ with two interior holes $H_1, H_2$ removed), with three thin boundary annuli $X_1$ (around $H_1$), $X_2$ (around $H_2$), and $X_3$ (along $\partial D$).

**Theorem 4.** *Under **P0**, **M0**, and **M1**:*
1. *(Orthogonal sector decomposition)* $\Sigma(Y \mid \sigma)$ decomposes as a convex hull of pairwise orthogonal compact convex sets
   $$\Sigma(Y \mid \sigma) = \bigoplus_{a, b, c \in \mathcal{C}} \Sigma_{ab}^c(Y), \qquad \Sigma_{ab}^c(Y) := \big\{\rho \in \Sigma(Y \mid \sigma) : \rho_{X_1} = \rho_a^{(1)}, \ \rho_{X_2} = \rho_b^{(2)}, \ \rho_{X_3} = \rho_c^{(3)}\big\},$$
   where each nonempty $\Sigma_{ab}^c(Y)$ has the Koashi–Imoto form $\bigoplus_{\alpha=1}^{m_{ab}^c} \mathcal{D}(\mathbb{C}^{n_\alpha}) \otimes \omega_{B_\alpha}$ (Theorem 3).
2. *(Vacuum and anti-sectors)* For every $a, b, c \in \mathcal{C}$: $\Sigma_{1, b}^c(Y) \neq \emptyset \iff b = c$ (with unique state of entropy excess $\Delta_b$), and similarly for $\Sigma_{a, 1}^c(Y)$. Moreover, there is an involution $a \mapsto \bar{a}$ on $\mathcal{C}$ ($\bar{1} = 1$, $\overline{\bar{a}} = a$) such that $\Sigma_{ab}^1(Y) \neq \emptyset \iff b = \bar{a}$, with $\Sigma_{a\bar{a}}^1(Y) = \{\rho_{a\bar{a}}^1\}$ a singleton of entropy excess $\Delta_a = \Delta_{\bar{a}}$ (hence $w_{\bar{a}} = w_a$).
3. *(Exact merging sum rules and commutative hypergroup)* Define $W_{ab}^c := \max_{\rho \in \Sigma_{ab}^c(Y)} e^{S(\rho) - S(\sigma_Y)}$ if $\Sigma_{ab}^c(Y) \neq \emptyset$, and $W_{ab}^c := 0$ otherwise. Then
   $$w_a w_b = \sum_{c \in \mathcal{C}} W_{ab}^c, \qquad w_a w_c = \sum_{b \in \mathcal{C}} W_{ab}^c, \qquad w_b w_c = \sum_{a \in \mathcal{C}} W_{ab}^c,$$
   $$W_{1, b}^c = \delta_{bc} w_b, \qquad W_{a, 1}^c = \delta_{ac} w_a, \qquad W_{ab}^1 = \delta_{b\bar{a}} w_a, \qquad W_{ab}^c = W_{ba}^c = W_{b\bar{c}}^{\bar{a}},$$
   and four-punctured-sphere associativity holds:
   $$\sum_{c \in \mathcal{C}} \frac{W_{ab}^c W_{cd}^e}{w_c} = \sum_{f \in \mathcal{C}} \frac{W_{bd}^f W_{af}^e}{w_f}.$$
   In particular, defining $P_{ab}^c := W_{ab}^c / (w_a w_b)$ endows $\mathcal{C}$ with the structure of a **finite commutative hypergroup** $(\mathcal{C}, *, 1, \bar{\cdot}, w)$ with Haar weights $w_a \ge 1$ and total mass $\sum_{a \in \mathcal{C}} w_a = e^{2\gamma_{\mathrm{LW}}}$.

### Proof

*(1) Orthogonality across boundary sectors:* Thicken each boundary annulus $X_i$ into two concentric annuli $X_{i,\mathrm{in}} \cup X_{i,\mathrm{out}}$ inside $Y$. For any $\rho \in \Sigma(Y)$, Theorem 1 and Step 2 of its proof imply $\rho_{X_{i,\mathrm{in}} X_{i,\mathrm{out}}} = \sum_{a \in \mathcal{C}} p_a \rho_a^{\mathrm{in}} \otimes \rho_a^{\mathrm{out}}$ with mutually orthogonal support projectors $\{P_a^{\mathrm{in}}\}$ and $\{P_a^{\mathrm{out}}\}$. By positivity of $\rho_Y$, $(P_a^{\mathrm{in}} \otimes P_b^{\mathrm{out}} \otimes I)\sqrt{\rho_Y} = 0$ for $a \neq b$; tracing out $X_{i,\mathrm{out}}$ kills cross terms $a \neq a'$ since $P_a^{\mathrm{out}} P_{a'}^{\mathrm{out}} = 0$, leaving $\rho_{Y \setminus X_{i,\mathrm{out}}}$ strictly block-diagonal in $\{P_a^{\mathrm{in}}\}$. Applying the Isomorphism Theorem to shrink $Y \to Y \setminus \bigcup_{i=1}^3 X_{i,\mathrm{out}}$ gives $\Sigma(Y) = \bigoplus_{a,b,c} \Sigma_{ab}^c(Y)$.

*(2) Vacuum and anti-sectors:* If $\rho \in \Sigma_{1, b}^c(Y)$, then $\rho_{X_1} = \sigma_{X_1}$, so applying the local Petz map $\mathcal{E}^\sigma$ fills in hole $H_1$ reversibly (preserving entropy differences relative to $\sigma$), converting $Y$ into an annulus with boundaries $X_2$ and $X_3$. Thus $b = c$ and $\Sigma_{1, b}^b(Y) \cong \{\rho_b\}$ has entropy excess $\Delta_b$. Similarly, if $\rho \in \Sigma_{ab}^1(Y)$, then $\rho_{X_3} = \sigma_{X_3}$, so applying $\mathcal{E}^\sigma_{X_3 \to X_3 E}$ extends $\rho$ reversibly to the exterior $E$ of the disk $D$ (equivalently on the two-punctured sphere $Z = S^2 \setminus (H_1 \cup H_2)$, which is an annulus connecting $X_1$ and $X_2$; on a planar lattice, embed $Y$ inside a larger disk $D'$ and apply the boundary-capping isomorphism between $D' \setminus (H_1 \cup H_2)$ with vacuum outer boundary and an annulus connecting $X_1$ to $X_2$). By the Isomorphism Theorem, $\Sigma(Z) \cong \Sigma(X_1) \cong \Sigma(X_2)$, so each extreme point $\rho_a \in \Sigma(X_1)$ corresponds to a unique extreme point $\rho_{\bar{a}} \in \Sigma(X_2)$ with the same entropy excess $\Delta_{\bar{a}} = \Delta_a$, and $\Sigma_{a\bar{a}}^1(Y)$ is a singleton with entropy excess $\Delta_a$.

*(3) Merging sum rules and hypergroup axioms:* Write $Y = A B C$ where $AB \sim X_1$, $BC \sim X_2$, and $B = AB \cap BC$ is a thick overlap disk between $H_1$ and $H_2$. For the vacuum $\sigma_Y$, filling in $H_1$ and $H_2$ gives a disk $D = (A \cup H_1) \cup B \cup (C \cup H_2)$ in which $B$ separates $A \cup H_1$ from $C \cup H_2$; by **M1** on a disk (Lemma 3 of `arXiv:2506.04221`), $I(A \cup H_1 : C \cup H_2 \mid B)_\sigma = 0$, and by SSA $I(A : C \mid B)_\sigma = 0$, so $S(\sigma_Y) = S(\sigma_{AB}) + S(\sigma_{BC}) - S(\sigma_B)$.

For any $a, b \in \mathcal{C}$, apply Lemma 4.1 to merge $\rho_a \in \Sigma(AB)$ and $\rho_b \in \Sigma(BC)$ (which both restrict to $\sigma_B$ on $B$) into $\tau_{ab} \in \Sigma(Y)$. Its entropy excess is
$$S(\tau_{ab}) - S(\sigma_Y) = \big(S(\rho_a) - S(\sigma_{AB})\big) + \big(S(\rho_b) - S(\sigma_{BC})\big) = \Delta_a + \Delta_b.$$
For any other state $\rho \in \bigoplus_{c} \Sigma_{ab}^c(Y)$, $\rho_{AB} = \rho_a$ and $\rho_{BC} = \rho_b$, so $S(\rho) = S(\rho_a) + S(\rho_b) - S(\sigma_B) - I(A : C \mid B)_\rho \le S(\tau_{ab})$. Thus $\tau_{ab}$ is the unique maximum-entropy state of $\bigoplus_{c} \Sigma_{ab}^c(Y)$. Writing $\tau_{ab} = \sum_c p_c \tau_{ab}^c$ across the orthogonal blocks $\Sigma_{ab}^c(Y)$ and maximizing $\sum_c p_c [S(\tau_{ab}^c) - S(\sigma_Y)] - \sum_c p_c \log p_c$ over $\{p_c\}$ and $\tau_{ab}^c \in \Sigma_{ab}^c(Y)$ yields
$$e^{\Delta_a + \Delta_b} = w_a w_b = \sum_{c \in \mathcal{C}} W_{ab}^c.$$
Decomposing $Y$ instead as the union of $X_1 \cup B'$ and $X_3 \cup B'$ along a thick disk strip $B'$ connecting $\partial H_1$ to $\partial D$ (avoiding $H_2$) yields $w_a w_c = \sum_b W_{ab}^c$, and symmetrically $w_b w_c = \sum_a W_{ab}^c$. Smoothly exchanging $H_1$ and $H_2$ inside $D$ via the Isomorphism Theorem gives $W_{ab}^c = W_{ba}^c$; merging $\Sigma_{ab}^c(Y)$ along $X_3$ with $\rho_{c\bar{c}}^1$ and capping the vacuum outer boundary gives $W_{ab}^c = W_{b\bar{c}}^{\bar{a}}$. Finally, on a 3-hole disk $P_3$ with holes $(a, b, d)$ and outer boundary $e$, merging $\tau_{ab}^c$ with $\tau_{cd}^e$ along the shared annulus $Z_{12}$ (Lemma 4.1) gives max-entropy weight $W_{ab}^c W_{cd}^e / w_c$ in intermediate sector $c$; summing over $c$ and equating with the crossed channel $(b, d) \to f$, $(a, f) \to e$ yields four-punctured-sphere associativity. $\blacksquare$

**Remark 4.2 (Continuous 2-Element Commutative Hypergroup Obstruction).** Consider $\mathcal{C} = \{1, a\}$ with $w_1 = 1$, $w_a = w \in [1, \infty)$ (an arbitrary real parameter), $W_{11}^1 = 1$, $W_{1a}^a = W_{a1}^a = W_{aa}^1 = w$, and $W_{aa}^a = w^2 - w$. This defines the continuous 1-parameter family of 2-element commutative hypergroups $H_w$ ($a * a = \frac{1}{w} \cdot 1 + (1 - \frac{1}{w}) \cdot a$), which satisfies every equation of Theorem 4 for all real $w \ge 1$ (realizing dephased $\mathbb{Z}_2$ at $w = 1$ and pure Fibonacci anyons at $w = \phi^2$). Thus annulus and sphere/pants merging sum rules alone cannot rule out continuous $w$. To break continuous $w$ (and achieve quantization), one must exploit the **microscopic** quantum/classical Markov structure inside the annulus and figure-eight, which we carry out next.

---

## 6. Theorem 5: Complete Exact Quantization for Classical and Single-Block Quantum Mixed-State Fixed Points

### 6.1 The Figure-Eight Partition $Y = L M R B$

Embed a figure-eight (pair of pants) $Y = L M R B$ inside a disk $D$ with two holes $H_1$ and $H_2$:
- $B = B_1 \cup B_2$ consists of two disjoint thick buffer disks (top and bottom);
- $L$, $M$, and $R$ are three disjoint thick arcs connecting $B_1$ to $B_2$ (left of $H_1$, between $H_1$ and $H_2$, and right of $H_2$, respectively).

Then $X_1 := L M B$ (around $H_1$), $X_2 := M R B$ (around $H_2$), and $X_3 := L R B$ (around $H_1 \cup H_2$) are three contractible Levin–Wen annuli, each sharing the same buffer $B = B_1 \cup B_2$. By **M1** on the disk $D = (L \cup H_1) \cup (M B) \cup (R \cup H_2)$ (where the vertical strip $M B$ separates the left disk $L \cup H_1$ from the right disk $R \cup H_2$) and SSA (tracing out $H_1$ and $H_2$), the vacuum state $\sigma_Y$ satisfies
$$I(L : R \mid M B)_\sigma = 0.$$
Simultaneously, by Theorem 2 and Corollary 2.1, on each of the three annuli $X_1, X_2, X_3$ we have
$$\sigma_{LMB} = \lambda \, \Pi_{LM} \rho^\star_{LMB}, \qquad \sigma_{MRB} = \lambda \, \Pi_{MR} \rho^\star_{MRB}, \qquad \sigma_{LRB} = \lambda \, \Pi_{LR} \rho^\star_{LRB},$$
where $\lambda = e^{2\gamma_{\mathrm{LW}}}$, each $\Pi_{XY}$ is the support projector of $\sigma_{XYB}$ commuting with $\rho^\star_{XYB}$, and $I(L : M \mid B)_{\rho^\star_{LMB}} = I(M : R \mid B)_{\rho^\star_{MRB}} = I(L : R \mid B)_{\rho^\star_{LRB}} = 0$.

### 6.2 Theorem 5(a): Exact Integer Quantization for All Classical Fixed Points

**Theorem 5(a).** *Let $\sigma = \sum_{\mathbf{x}} P(\mathbf{x}) |\mathbf{x}\rangle\langle\mathbf{x}|$ be any classical probability distribution on a 2D finite-alphabet lattice satisfying **P0**, **M0**, and **M1** above a fixed length scale $l_0$. Then there exists a positive integer $N \in \mathbb{Z}_{\ge 1}$ such that*
$$e^{2\gamma_{\mathrm{LW}}} = N, \qquad \gamma_{\mathrm{LW}} = \frac{1}{2}\log N,$$
*every annulus sector weight is a positive integer $w_a \in \mathbb{Z}_{\ge 1}$ with $\sum_{a \in \mathcal{C}} w_a = N$, and the pair-of-pants fusion coefficients $N_{ab}^c := W_{ab}^c / w_c \in \mathbb{Z}_{\ge 0}$ are non-negative integers.*

### Proof

Fix any configuration $x_B = (x_{B_1}, x_{B_2}) \in \mathrm{supp}(P_B)$ and write the conditional marginals $\mu_L(x_L) := P(x_L \mid x_B)$, $\mu_M(x_M) := P(x_M \mid x_B)$, and $\mu_R(x_R) := P(x_R \mid x_B)$.

**Step 1 (Constant-ratio conditional distributions on each annulus).** On $X_1 = L M B$, $I(L : M \mid B)_{P^\star} = 0$ gives $P^\star(x_L, x_M, x_B) = P(x_B)\mu_L(x_L)\mu_M(x_M)$. By Corollary 2.1, the extreme-point distributions $\{P_a\}_{a \in \mathcal{C}}$ have pairwise disjoint supports $\Omega_a \subseteq \mathrm{supp}(P^\star_{LMB})$ and $P^\star = \sum_a (w_a/\lambda) P_a$. Restricting to $(x_L, x_M, x_B) \in \Omega_a$ and dividing by $P(x_B) > 0$ yields, for every $a \in \mathcal{C}$,
$$P_a(x_L, x_M \mid x_B) = \frac{\lambda}{w_a} \, \mu_L(x_L) \mu_M(x_M) \, \mathbf{1}_{(x_L, x_M) \in S_{LM}^{(a)}},$$
where $S_{LM}^{(a)} := \{(x_L, x_M) : (x_L, x_M, x_B) \in \Omega_a\}$. In particular, for the vacuum $a = 1$ ($w_1 = 1$), writing $S_{LM} := S_{LM}^{(1)}$, $S_{MR} := S_{MR}^{(1)}$, and $S_{LR} := S_{LR}^{(1)}$:
$$P(x_L, x_M \mid x_B) = \lambda \, \mu_L(x_L)\mu_M(x_M)\mathbf{1}_{(x_L, x_M) \in S_{LM}},$$
and analogously on $X_2$ and $X_3$. Summing $P_a(x_L, x_M \mid x_B)$ over $x_M$ (using $\sum_{x_M} P_a(x_L, x_M \mid x_B) = \mu_L(x_L)$ since $P_a$ agrees with $P$ on the disk $LB$) gives, for every $x_L \in \mathrm{supp}(\mu_L)$,
$$\mu_M\!\big(A^{(a)}(x_L)\big) = \frac{w_a}{\lambda}, \qquad A^{(a)}(x_L) := \{x_M \in \mathrm{supp}(\mu_M) : (x_L, x_M) \in S_{LM}^{(a)}\}.$$
In particular, setting $A(x_L) := A^{(1)}(x_L)$ and $B(x_R) := \{x_M \in \mathrm{supp}(\mu_M) : (x_M, x_R) \in S_{MR}\}$, we have $\mu_M(A(x_L)) = \mu_M(B(x_R)) = 1/\lambda$ for all $x_L \in \mathrm{supp}(\mu_L)$ and $x_R \in \mathrm{supp}(\mu_R)$.

**Step 2 (Figure-eight composition identity).** Because $I(L : R \mid M B)_P = 0$, for every $(x_L, x_M, x_R)$ with $x_M \in \mathrm{supp}(\mu_M)$,
$$P(x_L, x_M, x_R \mid x_B) = \frac{P(x_L, x_M \mid x_B) P(x_M, x_R \mid x_B)}{\mu_M(x_M)} = \lambda^2 \mu_L(x_L) \mu_M(x_M) \mu_R(x_R) \mathbf{1}_{(x_L, x_M) \in S_{LM}} \mathbf{1}_{(x_M, x_R) \in S_{MR}}.$$
Summing over $x_M$ produces $P(x_L, x_R \mid x_B) = \lambda \mu_L(x_L)\mu_R(x_R)\mathbf{1}_{(x_L, x_R) \in S_{LR}}$. Dividing by $\lambda \mu_L(x_L)\mu_R(x_R) > 0$ yields the exact figure-eight kernel identity:
$$\mathbf{1}_{(x_L, x_R) \in S_{LR}} = \lambda \sum_{x_M \in \mathrm{supp}(\mu_M)} \mu_M(x_M) \mathbf{1}_{(x_L, x_M) \in S_{LM}} \mathbf{1}_{(x_M, x_R) \in S_{MR}} = \lambda \, \mu_M\!\big(A(x_L) \cap B(x_R)\big).$$
Hence for every $x_L \in \mathrm{supp}(\mu_L)$ and $x_R \in \mathrm{supp}(\mu_R)$,
$$\mu_M\!\big(A(x_L) \cap B(x_R)\big) \in \left\{0, \, \frac{1}{\lambda}\right\}.$$

**Step 3 (Exact equipartition into $N$ equivalence classes).** Since $\mu_M(A(x_L)) = \mu_M(B(x_R)) = 1/\lambda$ and $\mu_M > 0$ on $\mathrm{supp}(\mu_M)$, whenever $A(x_L) \cap B(x_R) \neq \emptyset$ we must have $A(x_L) = B(x_R)$. Every $x_M \in \mathrm{supp}(\mu_M)$ belongs to at least one $A(x_L)$ and at least one $B(x_R)$ (since $\mu_M(x_M) = \sum_{x_L} P(x_L, x_M \mid x_B) > 0$). If $A(x_L) \cap A(x_L') \neq \emptyset$, pick $x_M \in A(x_L) \cap A(x_L')$ and $x_R$ with $x_M \in B(x_R)$; then $A(x_L) = B(x_R) = A(x_L')$. Thus the distinct sets $\{C_1, \dots, C_N\} := \{A(x_L) : x_L \in \mathrm{supp}(\mu_L)\}$ form a **partition of $\mathrm{supp}(\mu_M)$ into $N \in \mathbb{Z}_{\ge 1}$ pairwise disjoint equivalence classes**, each of $\mu_M$-measure $1/\lambda$. Summing their measures gives
$$1 = \mu_M(\mathrm{supp}(\mu_M)) = \sum_{r=1}^N \mu_M(C_r) = \frac{N}{\lambda} \quad \Longrightarrow \quad \lambda = N \in \mathbb{Z}_{\ge 1}, \qquad \gamma_{\mathrm{LW}} = \frac{1}{2}\log N.$$

**Step 4 (Integrality of $w_a$ and $N_{ab}^c$).** For any sector $a \in \mathcal{C}$, merge $P_a \in \Sigma(X_1)$ with $P_1 \in \Sigma(X_2)$ along $M B$ (Lemma 4.1). By Theorem 4(2), the merged state $\tau_{a,1}$ has outer annulus $X_3$ in sector $a$ and satisfies $I(L : R \mid M B)_{\tau_{a,1}} = 0$. Repeating Step 2 for $\tau_{a,1}$ gives
$$\frac{N}{w_a}\mathbf{1}_{(x_L, x_R) \in S_{LR}^{(a)}} = \frac{N^2}{w_a} \mu_M\!\big(A^{(a)}(x_L) \cap B(x_R)\big) \implies \mu_M\!\big(A^{(a)}(x_L) \cap C_r\big) \in \left\{0, \, \frac{1}{N}\right\}.$$
Hence each $A^{(a)}(x_L)$ is a disjoint union of $k_a \in \mathbb{Z}_{\ge 1}$ classes $C_r$, so $w_a / N = \mu_M(A^{(a)}(x_L)) = k_a / N \implies w_a = k_a \in \mathbb{Z}_{\ge 1}$. Finally, merging $P_a$ on $X_1$ with $P_b$ on $X_2$ yields $\tau_{ab}(x_L, x_M, x_R \mid x_B) = \frac{N^2}{w_a w_b}\mu_L(x_L)\mu_M(x_M)\mu_R(x_R)\mathbf{1}_{(x_L,x_M)\in S_{LM}^{(a)}}\mathbf{1}_{(x_M,x_R)\in S_{MR}^{(b)}}$. For any $(x_L, x_R) \in S_{LR}^{(c)}$, the number of classes $C_r \subseteq A^{(a)}(x_L) \cap B^{(b)}(x_R)$ is an integer $N_{ab}^c \in \mathbb{Z}_{\ge 0}$, and integrating over $(x_L, x_R) \in S_{LR}^{(c)}$ gives $p_{ab}^c = \frac{W_{ab}^c}{w_a w_b} = \frac{N_{ab}^c w_c}{w_a w_b}$, hence $W_{ab}^c = N_{ab}^c w_c$. $\blacksquare$

### 6.3 Theorem 5(b): Single-Block Quantum Figure-Eight Quantization

**Theorem 5(b).** *Let $\sigma$ be a quantum mixed-state fixed point obeying **P0**, **M0**, and **M1** such that on the figure-eight $Y = L M R B$ the max-entropy state $\rho^\star_Y$ admits a single-block factorization $\rho^\star_{LMRB} = \tau_L \otimes \tau_M \otimes \tau_R$ (with $B$ absorbed into $L, M, R$, or equivalently inside any single $\alpha$-block in which the HJPW decomposition of $I(L : R \mid M B)_\sigma = 0$ respects the tensor cut between $M$ and $B$). Then there exist pairwise orthogonal projectors $\{E_r\}_{r=1}^N$ on $\mathrm{supp}(\tau_L)$ and $\{F_r\}_{r=1}^N$ on $\mathrm{supp}(\tau_R)$ with $\sum_{r=1}^N E_r = I_L$, $\sum_{r=1}^N F_r = I_R$, $\mathrm{Tr}(E_r \tau_L) = \mathrm{Tr}(F_r \tau_R) = 1/\lambda$, and*
$$\Pi_{LR} = \bigoplus_{r=1}^N E_r \otimes F_r, \qquad \lambda = e^{2\gamma_{\mathrm{LW}}} = N \in \mathbb{Z}_{\ge 1}, \qquad \gamma_{\mathrm{LW}} = \frac{1}{2}\log N.$$

### Proof

Apply HJPW to $I(L : R \mid M)_\sigma = 0$: $\mathrm{supp}(\tau_M) = \bigoplus_k \mathcal{H}_{M_L^k} \otimes \mathcal{H}_{M_R^k}$ and $\sigma_{LMR} = \bigoplus_k q_k \, \eta^{(k)}_{L M_L^k} \otimes \zeta^{(k)}_{M_R^k R}$, with $\tau_M = \bigoplus_k q_k \, \eta^{(k)}_{M_L^k} \otimes \zeta^{(k)}_{M_R^k}$. Comparing $\sigma_{LM} = \bigoplus_k q_k \, \eta^{(k)}_{L M_L^k} \otimes \zeta^{(k)}_{M_R^k}$ with $\sigma_{LM} = \lambda \Pi_{LM}(\tau_L \otimes \tau_M)$ forces $\Pi_{LM} = \bigoplus_k P^{(k)}_{L M_L^k} \otimes I_{M_R^k}$ and $\eta^{(k)}_{L M_L^k} = \lambda P^{(k)}_{L M_L^k}(\tau_L \otimes \eta^{(k)}_{M_L^k})$. Defining $A_k := \mathrm{Tr}_{M_L^k}(P^{(k)}_{L M_L^k}(I_L \otimes \eta^{(k)}_{M_L^k}))$ gives $0 \le A_k \le I_L$, $[A_k, \tau_L] = 0$, $\eta^{(k)}_L = \lambda A_k \tau_L$, and $\mathrm{Tr}(A_k \tau_L) = 1/\lambda$. Symmetrically, $B_k := \mathrm{Tr}_{M_R^k}(Q^{(k)}_{M_R^k R}(\zeta^{(k)}_{M_R^k} \otimes I_R))$ satisfies $0 \le B_k \le I_R$, $[B_k, \tau_R] = 0$, $\zeta^{(k)}_R = \lambda B_k \tau_R$, and $\mathrm{Tr}(B_k \tau_R) = 1/\lambda$.

Tracing out $M$ from $\sigma_{LMR}$ and equating to $\sigma_{LR} = \lambda \Pi_{LR}(\tau_L \otimes \tau_R)$ gives
$$\lambda \Pi_{LR}(\tau_L \otimes \tau_R) = \sum_k q_k \, \eta^{(k)}_L \otimes \zeta^{(k)}_R = \lambda^2 \left(\sum_k q_k \, A_k \otimes B_k\right)(\tau_L \otimes \tau_R).$$
Multiplying on the right by $\lambda^{-1}(\tau_L \otimes \tau_R)^{-1}$ on $\mathrm{supp}(\tau_L) \otimes \mathrm{supp}(\tau_R)$ yields the exact separable-projector identity
$$\Pi_{LR} = \lambda \sum_k q_k \, A_k \otimes B_k.$$
Let $E_k := \mathrm{supp}(A_k)$ and $F_k := \mathrm{supp}(B_k)$. Since $q_k > 0$ and $\Pi_{LR}$ is a projector, $E_k \otimes F_k \le \Pi_{LR}$. On the one hand, $B_k \le F_k \implies \mathrm{Tr}(F_k \tau_R) \ge \mathrm{Tr}(B_k \tau_R) = 1/\lambda$. On the other hand, multiplying $E_k \otimes F_k \le \Pi_{LR}$ by $I_L \otimes \tau_R$ and taking $\mathrm{Tr}_R$ gives
$$\mathrm{Tr}(F_k \tau_R) \, E_k \le \mathrm{Tr}_R\!\big(\Pi_{LR}(I_L \otimes \tau_R)\big) = \frac{1}{\lambda} I_L \quad \Longrightarrow \quad \mathrm{Tr}(F_k \tau_R) \le \frac{1}{\lambda}.$$
Hence $\mathrm{Tr}((F_k - B_k)\tau_R) = 0$; since $\tau_R > 0$ and $F_k \ge B_k$, we conclude $B_k = F_k$, and symmetrically $A_k = E_k$. Moreover, $(E_k \otimes (I_R - F_k))\Pi_{LR}(E_k \otimes (I_R - F_k))$ vanishes upon multiplying by $I_L \otimes \tau_R$ and tracing out $R$ ($\frac{1}{\lambda}E_k - \frac{1}{\lambda}E_k = 0$), so $(E_k \otimes (I_R - F_k))\Pi_{LR} = 0$. Since $E_{k'} \otimes F_{k'} \le \Pi_{LR}$, whenever $E_k E_{k'} \neq 0$ we get $(I_R - F_k)F_{k'} = 0 \implies F_{k'} \le F_k$, and equal $\tau_R$-traces force $F_{k'} = F_k$ (and symmetrically $E_{k'} = E_k$). Therefore the distinct projectors $\{E_r\}_{r=1}^N$ are pairwise orthogonal, sum to $I_L$ (since $\sum_k q_k E_k = \frac{1}{\lambda} I_L$ has full support), and taking $\mathrm{Tr}(\cdot\,\tau_L)$ yields $1 = \sum_{r=1}^N \frac{1}{\lambda} = N/\lambda$, so $\lambda = N \in \mathbb{Z}_{\ge 1}$. $\blacksquare$

*(Note why pure non-Abelian states such as Fibonacci with $\lambda = 1 + \phi^2 \notin \mathbb{Z}$ evade Theorem 5(b): in pure topological order, the HJPW decomposition of $M B$ for $I(L : R \mid MB)_\sigma = 0$ genuinely entangles $M$ with $B$ across multiple blocks $\alpha$, so $\sigma_{LRB}$ is entangled rather than separable across $L \mid R$.)*

---

## 7. Theorem 6: Canonical Purification Local Purity and Obstruction Audit

### 7.1 Theorem 6: Exact A0 for the Canonical Purification $|\sqrt{\sigma}\rangle$

**Theorem 6.** *Let $\sigma$ satisfy **P0** and **M0** above length scale $l_0$, and let $|\sqrt{\sigma}\rangle \in \mathcal{H}_\Lambda \otimes \mathcal{H}_{\Lambda'}$ be its canonical purification on the doubled lattice $\Lambda \otimes \Lambda'$. Then:*
1. *(Exact local purity **A0**)* For every disk $U$, thick collar $V = V_{\mathrm{in}} \cup V_{\mathrm{mid}} \cup V_{\mathrm{out}}$ (each layer of width $\ge l_0$), and complement $E = (UV)^c$,
   $$I(U U' : E E')_{|\sqrt{\sigma}\rangle} = 0,$$
   i.e., $|\sqrt{\sigma}\rangle$ satisfies the pure-state bootstrap axiom **A0** exactly above scale $3 l_0$.
2. *(Boundary localization via reflected entropy)* For every region $R = R_{\mathrm{in}} \cup B_{\mathrm{in}}$ with complement $R^c = B_{\mathrm{out}} \cup R^c_{\mathrm{out}}$ such that $I(R_{\mathrm{in}} : R^c \mid B_{\mathrm{in}})_\sigma = I(R^c_{\mathrm{out}} : R \mid B_{\mathrm{out}})_\sigma = 0$,
   $$S(R R')_{|\sqrt{\sigma}\rangle} = S_R(B_{\mathrm{in}} : B_{\mathrm{out}})_{\sigma_{B_{\mathrm{in}} B_{\mathrm{out}}}}.$$

### Proof

*(1)* Applying HJPW to **P0** on $V_{\mathrm{in}}$ ($I(U : V_{\mathrm{mid}} V_{\mathrm{out}} E \mid V_{\mathrm{in}})_\sigma = 0$) yields orthogonal projectors $\{P_i\}$ on $V_{\mathrm{in}}$ and $\mathcal{H}_{V_{\mathrm{in}}} = \bigoplus_i \mathcal{H}_{V_{\mathrm{in}, L}^i} \otimes \mathcal{H}_{V_{\mathrm{in}, R}^i}$. Independently, applying HJPW to **P0** on $V_{\mathrm{out}}$ ($I(U V_{\mathrm{in}} V_{\mathrm{mid}} : E \mid V_{\mathrm{out}})_\sigma = 0$) yields orthogonal projectors $\{Q_k\}$ on $V_{\mathrm{out}}$ and $\mathcal{H}_{V_{\mathrm{out}}} = \bigoplus_k \mathcal{H}_{V_{\mathrm{out}, L}^k} \otimes \mathcal{H}_{V_{\mathrm{out}, R}^k}$. Because $V_{\mathrm{in}}$ and $V_{\mathrm{out}}$ are disjoint, $[P_i, Q_k] = 0$, and combining both factorizations gives
$$\sigma = \bigoplus_{i, k} r_{ik} \, \sigma^{(i)}_{U V_{\mathrm{in}, L}^i} \otimes \omega^{(i,k)}_{V_{\mathrm{in}, R}^i V_{\mathrm{mid}} V_{\mathrm{out}, L}^k} \otimes \tilde{\sigma}^{(k)}_{V_{\mathrm{out}, R}^k E},$$
with $r_{ik} = \mathrm{Tr}((P_i \otimes Q_k)\sigma_{V_{\mathrm{in}} V_{\mathrm{out}}})$. Because $V_{\mathrm{mid}}$ separates the disk $U V_{\mathrm{in}}$ from $V_{\mathrm{out}} E$, **M0\*** gives $\sigma_{V_{\mathrm{in}} V_{\mathrm{out}}} = \sigma_{V_{\mathrm{in}}} \otimes \sigma_{V_{\mathrm{out}}}$, hence $r_{ik} = p_i q_k$. Taking the matrix square root block-by-block, vectorizing into $|\sqrt{\sigma}\rangle$, and tracing out $V V'$ kills all cross terms $(i,k) \neq (i',k')$ (which live in orthogonal subspaces of $V_{\mathrm{in}} V_{\mathrm{in}}' \otimes V_{\mathrm{out}} V_{\mathrm{out}}'$), yielding
$$\mathrm{Tr}_{VV'}\!\big(|\sqrt{\sigma}\rangle\langle\sqrt{\sigma}|\big) = \left(\sum_i p_i \, \tau^{(i)}_{UU'}\right) \otimes \left(\sum_k q_k \, \tilde{\tau}^{(k)}_{EE'}\right),$$
so $I(U U' : E E')_{|\sqrt{\sigma}\rangle} = 0$.

*(2)* Applying the exact same disjoint HJPW decomposition on $B_{\mathrm{in}}$ and $B_{\mathrm{out}}$ gives
$$|\sqrt{\sigma}\rangle = \sum_{i, k} \sqrt{r_{ik}} \, \big|\sqrt{\alpha^{(i)}}\big\rangle_{R_{\mathrm{in}} R_{\mathrm{in}}' B_{\mathrm{in}, L}^i (B_{\mathrm{in}, L}^i)'} \otimes \big|\sqrt{\omega^{(i,k)}}\big\rangle_{B_{\mathrm{in}, R}^i (B_{\mathrm{in}, R}^i)' B_{\mathrm{out}, L}^k (B_{\mathrm{out}, L}^k)'} \otimes \big|\sqrt{\gamma^{(k)}}\big\rangle_{B_{\mathrm{out}, R}^k (B_{\mathrm{out}, R}^k)' R^c_{\mathrm{out}} (R^c_{\mathrm{out}})'}.$$
Comparing with $|\sqrt{\sigma_{B_{\mathrm{in}} B_{\mathrm{out}}}}\rangle$, the two pure states are related by local isometries on $R R'$ (mapping $|\sqrt{\alpha^{(i)}_{B_{\mathrm{in}, L}^i}}\rangle \mapsto |\sqrt{\alpha^{(i)}}\rangle$ in each orthogonal $i$-sector) and on $R^c (R^c)'$ (mapping $|\sqrt{\gamma^{(k)}_{B_{\mathrm{out}, R}^k}}\rangle \mapsto |\sqrt{\gamma^{(k)}}\rangle$ in each orthogonal $k$-sector). Hence their Schmidt spectra across $R R' \mid R^c (R^c)'$ are identical, proving $S(R R')_{|\sqrt{\sigma}\rangle} = S_R(B_{\mathrm{in}} : B_{\mathrm{out}})_{\sigma_{B_{\mathrm{in}} B_{\mathrm{out}}}}$. $\blacksquare$

**Subtlety regarding A1 for $|\sqrt{\sigma}\rangle$:** While **A0** holds universally above scale $3 l_0$, and both **A0** and **A1** hold for all stabilizer mixed states (where $S(RR')_{|\sqrt{\sigma}\rangle} = I(R : R^c)_\sigma$ identically, giving $\gamma_{\mathrm{LW}}(|\sqrt{\sigma}\rangle) = 2\gamma_{\mathrm{LW}}(\sigma)$) as well as for nilpotent zero-correlation-length Markov chains ($T^2 = \mathbf{1}\pi^T$) at buffer width $2 l_0$ (verified in `verify.py`, Check 6), our explicit 8-party local collar state in `verify.py` (Check 6(c)) satisfies **P0**, **M0**, and **M1** on the single collar with $\mathbf{A0}(|\sqrt{\sigma}\rangle) = 0$ yet $\mathbf{A1}(|\sqrt{\sigma}\rangle) \approx 6.44 \times 10^{-8} > 0$. Thus lifting **M1** of $\sigma$ to **A1** of $|\sqrt{\sigma}\rangle$ (if true at coarse-grained scale on a 2D lattice) requires multi-scale 2D uniformity beyond single-collar **P0**, **M0**, **M1**.

### 7.2 Quantitative Obstruction Audit of Candidate Continuous Deformations

To ensure no elementary continuous counterexample was overlooked, we analyzed six natural continuous families and verified quantitatively (in `verify.py`, Check 4 & Check 7) why each fails either to preserve the axioms or to vary $\gamma_{\mathrm{LW}}$:

| Candidate Continuous Family | Parameter | Axioms Preserved | Exact Mechanism / Verdict |
| :--- | :---: | :---: | :--- |
| Global convex mixture $p\sigma_1 + (1-p)\sigma_2$ | $p \in (0,1)$ | **P0**, **M1** | Violates **M0** ($I(U:W) > 0$) if $\sigma_1|_D \neq \sigma_2|_D$; identical $\gamma_{\mathrm{LW}}$ if $\sigma_1|_D = \sigma_2|_D$. |
| Biased-plaquette $\mathbb{Z}_2$ loop gas ($x_e = s_{f_1} \oplus s_{f_2}$, $s_f \sim \mathrm{Bern}(p)$) | $p \in (0, \frac{1}{2})$ | **M0** | Violates **P0**: $U$ and $E$ both learn the hidden global spin flip of $V$. On a $4\times 4$ planar grid, $I(U:E\mid V) = 0$ at $p = \frac{1}{2}$ vs $+1.46 \times 10^{-3}$ at $p = 0.3$. |
| Finite-$T_m$ toric code $\Pi_A \prod_f (I + t B_f)/2$ | $t \in (0,1)$ | **P0** | Violates **M0**: $\langle W_Z(\partial U) W_Z(\partial(UV))\rangle = t^{|V|} \neq t^{|U|} t^{|U|+|V|}$, giving $I(U:W) \ge I(W_Z(\partial U) : W_Z(\partial(UV))) > 0$ for all $0 < t < 1$. |
| Partial edge $Z$-dephasing $\mathcal{E}_p^{\otimes E}(|\psi_{\mathrm{TC}}\rangle\langle\psi_{\mathrm{TC}}|)$ | $p \in (0, \frac{1}{2})$ | **M0** | Violates **P0**: finite 2D Ising correlation length $\xi(p) > 0 \implies I(U:E\mid V) > 0$. |
| Continuous 2-element hypergroup $H_w$ 2D state sum | $w > 1$ | **P0**, 2-2 move | Violates **M0** & **M1** (fails 3-1 Pachner move): normalized eigenvalues $\theta_1 = \sqrt{1+w} \neq \theta_2 = \sqrt{(1+w)/w}$ yield ratio $B_{31}(0,1,1)/W(0,1,1) = w + w^{-1} \neq 2 = B_{31}(0,0,0)/W(0,0,0)$, causing area-law suppression $(1/w)^{|V|}$. |
| Non-flat 3-state local edge splitting $\sigma_{\mathrm{split}}(p)$ of $\rho^m(\mathbb{Z}_2)$ | $p \in (0, \frac{1}{2})$ | **P0**, **M0**, **M1** | Obeys all axioms with continuous non-flat marginals $\mu = (p, \frac{1}{2}-p, \frac{1}{2})$, yet Theorem 5(a) forces 2 equivalence classes of exact measure $\frac{1}{2}$ and constant $\gamma_{\mathrm{LW}}(p) = \frac{1}{2}\log 2$. |

---

## 8. Computational Verification Summary

All theorems, algebraic sum rules, non-flat classical/quantum figure-eight models, canonical-purification tests, and deformation obstructions are verified in the standalone script `verify.py` (executed cleanly under `-B -I -W error` in `< 0.3 s`, 7/7 checks passing at machine precision $\le 10^{-11}$):
- **Check 1:** Exact verification of Theorems 1 & 2 across 10 benchmark fixed points (trivial, dephased $\mathbb{Z}_2$/$\mathbb{Z}_3$, fermionic $\rho^f$, pure $\mathbb{Z}_2$/Ising/Fibonacci, classical $S_3$/$A_4$, quantum $\mathrm{Rep}(S_3)$) plus Uhlmann fidelity idempotence $F^2 = F$.
- **Check 2:** Exact verification of Theorem 3 (Koashi–Imoto fixed-point structure, disk-marginal invariance, and max-entropy cross-entropy identity $-\mathrm{Tr}(\rho\log\rho^\star) = S(\rho^\star)$).
- **Check 3:** Exact verification of Theorem 4 (all three pair-of-pants sum rules, anti-sectors, cyclic symmetry, integrality of $N_{ab}^c$, and 4-punctured-sphere associativity for $S_3$, $A_4$, Fibonacci, and the continuous 2-element hypergroup $H_w$ for 7 real values of $w \ge 1$).
- **Check 4:** Exact verification of Theorem 5(a) on $S_3$ ($N = 6$) and the continuous-parameter non-flat 3-state edge splitting $\sigma_{\mathrm{split}}(p)$ ($p \in \{0.05, 0.13, 0.25, 0.37, 0.48\}$, confirming $I(L:R\mid M) = 0$ and $\gamma_{\mathrm{LW}}(p) = \frac{1}{2}\log 2$ to $10^{-16}$).
- **Check 5:** Exact verification of Theorem 5(b) on random non-flat, non-commuting single-block quantum figure-eight states for $N \in \{2, 3, 4\}$.
- **Check 6:** Exact verification of Theorem 6 (nilpotent zero-correlation-length Markov chain $T^2 = \mathbf{1}\pi^T$ showing doubled **A0** and **A1** vanish at scale $2 l_0$, plus 8-party single-layer collar showing $\mathbf{A0}(|\sqrt{\sigma}\rangle) = 0$ while $\mathbf{A1}(|\sqrt{\sigma}\rangle) > 0$).
- **Check 7:** Quantitative obstruction audit of biased-plaquette $\mathbb{Z}_2$ loop gas ($4\times 4$ planar grid), finite-$T_m$ toric code, and continuous $H_w$ 3-1 Pachner failure.

---

## References

1. T.-H. Yang, B. Shi, and J. Y. Lee, *Topological Mixed States: Phases of Matter from Axiomatic Approaches*, Phys. Rev. X **16**, 041002 (2026); `https://arxiv.org/abs/2506.04221`, `doi:10.1103/3bpt-f9pd`.
2. S. Sang, L. A. Lessa, R. S. K. Mong, T. Grover, C. Wang, and T. H. Hsieh, *Mixed-State Phases from Local Reversibility*, Phys. Rev. X **16** (2026); `https://arxiv.org/abs/2507.02292`, `doi:10.1103/1kr5-jlcb`.
3. T. H. Hsieh, I. H. Kim, S. Sang, and Z. Song, *A Mixed-state Topological Invariant* (2026); `https://arxiv.org/abs/2612.00971`.
4. B. Shi, K. Kato, and I. H. Kim, *Fusion rules from entanglement*, Ann. Phys. **418**, 168164 (2020); `https://arxiv.org/abs/1906.09376`.
5. P. Hayden, R. Jozsa, D. Petz, and A. Winter, *Structure of states which satisfy strong subadditivity of quantum entropy with equality*, Commun. Math. Phys. **246**, 359–374 (2004).
6. M. Koashi and N. Imoto, *Operations that do not disturb partially known quantum states*, Phys. Rev. A **66**, 022318 (2002).
7. R. Blume-Kohout, H. K. Ng, D. Poulin, and L. Viola, *Information-preserving structures: A general framework for quantum zero-error information*, Phys. Rev. A **82**, 062306 (2010).
8. S. Dutta and T. Faulkner, *A canonical purification for the entanglement wedge cross-section*, JHEP **03**, 178 (2021).
