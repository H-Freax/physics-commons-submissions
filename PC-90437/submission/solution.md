# Analytic Advances, Unconditional All-Dimensions Bounds, Exact Order-3 Rényi Identities, and Structural Reductions for PC-90437 (Hirche–Reeb Conjecture VII.2)

## 0. Problem Statement and Scope of Contribution

Consider two independent binary-input classical–quantum (CQ) states with uniform bits $X_1, X_2 \in \{0, 1\}$ and finite-dimensional quantum side-information registers $B_1 \cong \mathbb{C}^{d_1}$, $B_2 \cong \mathbb{C}^{d_2}$ ($d_1, d_2 \ge 1$):
$$\rho_{X_i B_i} := \frac{1}{2}\sum_{x=0}^{1} |x\rangle\langle x|_{X_i} \otimes \rho_x^{(i)}, \qquad \rho_0^{(i)}, \rho_1^{(i)} \in \mathcal{D}(\mathbb{C}^{d_i}), \qquad \rho_{X_1 B_1 X_2 B_2} := \rho_{X_1 B_1} \otimes \rho_{X_2 B_2}.$$
With parity $Z := X_1 \oplus X_2$, the check-node CQ state is
$$\rho_{Z B_1 B_2} = \frac{1}{2}|0\rangle\langle 0|_Z \otimes \sigma_0 + \frac{1}{2}|1\rangle\langle 1|_Z \otimes \sigma_1, \qquad \sigma_z := \frac{1}{2}\!\left(\rho_0^{(1)} \otimes \rho_z^{(2)} + \rho_1^{(1)} \otimes \rho_{1\oplus z}^{(2)}\right).$$
Writing $\bar{\rho}_i := \frac{1}{2}(\rho_0^{(i)} + \rho_1^{(i)})$ and $\Delta_i := \frac{1}{2}(\rho_0^{(i)} - \rho_1^{(i)})$, we have $\rho_0^{(i)} = \bar{\rho}_i + \Delta_i$, $\rho_1^{(i)} = \bar{\rho}_i - \Delta_i$, and under check-node combining ($W_1 \boxast W_2$):
$$\bar{\sigma} = \frac{\sigma_0 + \sigma_1}{2} = \bar{\rho}_1 \otimes \bar{\rho}_2, \qquad \Delta_{12} = \frac{\sigma_0 - \sigma_1}{2} = \Delta_1 \otimes \Delta_2.$$
All entropies are measured in base-$2$ bits: $S(\rho) := -\operatorname{Tr}(\rho \log_2 \rho)$, $s_i := H(X_i \mid B_i) = 1 - I(X_i : B_i) \in [0, 1]$. Hirche and Reeb (IEEE Trans. Inf. Theory 64(7), 4739–4757, 2018, Conjecture VII.2; `arXiv:1706.09752v2`) conjectured:
$$H(X_1 \oplus X_2 \mid B_1 B_2) \le s_1 + s_2 - s_1 s_2 \quad \Longleftrightarrow \quad I(X_1 \oplus X_2 : B_1 B_2) \ge I(X_1 : B_1)\, I(X_2 : B_2).$$

### Summary of What Is Proved vs. What Remains Open

This submission establishes a **partial result and substantial improvement of the published record** for PC-90437 beyond Hirche–Reeb (2018), Briët–Harremoës (2009) / Liu (2023), Hirche–Guan–Tomamichel (2023), and Henry (Nov. 2026), while crediting prior overlapping ingredients and honestly delineating the remaining open core:

1. **Theorem 1 (Resolvent-Moment Representation, Quantitative Contractivity Monotonicity, Power Lower Bound, and Contractivity-Refined Holevo–BKM Sandwich — all $d \ge 1$):** Building on the resolvent-moment expansion and moment sandwich (also appearing in Henry, Nov. 2026, Eqs. (29)–(33)), we give self-contained proofs of $I(X : B) = \sum_{m=1}^{\infty} w_m M_{2m}(\bar{\rho}, \Delta)$ with $w_m = \frac{1}{2m(2m-1)\ln 2}$, $\sum_m w_m = 1$, the quantitative monotonicity $M_{2m+2} \le \kappa^2 M_{2m} \le M_{2m}$ (via a five-line double integration by parts), the power lower bound $M_{2m} \ge M_2^m$ (via Chebyshev and noncommutative Hölder inequalities), and the sharp universal sandwich
   $$1 - h_2\!\left(\frac{1 - \sqrt{M_2(\bar{\rho}, \Delta)}}{2}\right) \le I(X : B) \le c(\kappa)\, M_2(\bar{\rho}, \Delta) \le M_2(\bar{\rho}, \Delta),$$
   where $\kappa := \|\bar{\rho}^{-1/2} \Delta \bar{\rho}^{-1/2}\|_\infty \in [0, 1]$ and $c(\kappa) := \frac{1 - h_2((1-\kappa)/2)}{\kappa^2} \in [\frac{1}{2\ln 2}, 1]$. The explicit contractivity refinement $I(X:B) \le c(\kappa) M_2$ and the double-IBP / Chebyshev–Hölder proofs enable the new applications in Theorems 3–5.
2. **Theorem 2 (Universal Supermultiplicativity of the BKM Resolvent Moment $M_2$ — all $d_1, d_2 \ge 1$):** Provides an elementary four-line Weierstrass-product proof of $M_2(A \otimes B, X \otimes Y) \ge M_2(A, X) M_2(B, Y)$ for every $A \succ 0, B \succ 0$ and arbitrary Hermitian $X, Y$ (an alternative proof of the $M_2$ tensor inequality already established in Henry, Nov. 2026, Proposition 2.2).
3. **Theorem 3 (Improved Unconditional All-Dimensions Upper Bound for PC-90437):** As a new application of Theorems 1–2 and channel duality, proves unconditionally for **every** pair of finite dimensions $d_1, d_2 \ge 1$ and arbitrary noncommuting, rank-deficient density matrices:
   $$H(X_1 \oplus X_2 \mid B_1 B_2) \le \min\!\left\{ s_1 + s_2,\; h_2\!\left(\frac{1 - \sqrt{(1-s_1)(1-s_2)}}{2}\right),\; s_1 + s_2 - 1 + h_2\!\left(\frac{1 - \sqrt{s_1 s_2}}{2}\right) \right\}.$$
   At the symmetric benchmark $s_1 = s_2 = 0.5$ bits, the trace-distance/Holevo inequalities of Briët–Harremoës (2009, Theorem 14) and Liu (`arXiv:2303.01952`, Sec. 2.2) already imply an unrestricted bound $h_2(3/8) \approx 0.9544340029$ bits (improving on trivial strong subadditivity, $1.000000$ bits). Theorem 3 strictly improves both bounds across all finite dimensions to $h_2(1/4) \approx 0.8112781245$ bits, closing **$75.49\%$ of the $0.25$-bit gap relative to SSA** and **$70.03\%$ of the $0.204434$-bit gap relative to the Briët–Harremoës/Liu trace-distance bound**.
4. **Theorem 4 (Sharp Conjecture VII.2 in Arbitrary-Dimension Noncommuting Contractivity and Dual Regimes — new application beyond Henry Nov. 2026):** Proves $H(X_1 \oplus X_2 \mid B_1 B_2) \le s_1 + s_2 - s_1 s_2$ unconditionally in **all** finite dimensions $d_1, d_2 \ge 1$ for arbitrary noncommuting higher-rank signals whenever the entropy-dependent contractivity condition $c(\kappa_1) c(\kappa_2) \le c(\min(1, \sqrt{I_1 I_2 / (c(\kappa_1) c(\kappa_2))}))$ holds—in particular whenever the entropy-free product condition $c(\kappa_1) c(\kappa_2) \le \frac{1}{2\ln 2}$ holds (e.g., $\kappa_1, \kappa_2 \le \kappa_* \approx 0.8442728251$, allowing eigenvalue ratios up to $11.843$ between $\rho_0^{(i)}$ and $\rho_1^{(i)}$)—or whenever the corresponding dual condition holds for $(\kappa_1^\perp, \kappa_2^\perp, s_1, s_2)$.
5. **Theorem 5 (Sharp Conjecture VII.2 for Classical / Dual-Classical / Mixed-Direct-Sum $\times$ Arbitrary Finite-Dimensional Noncommuting $W_2$ — strictly beyond Hirche–Reeb 2018 and Henry Nov. 2026):** Proves Conjecture VII.2 whenever $W_1$ is any direct sum of commuting and dual-classical (e.g., pure-state) blocks and $W_2$ is an **arbitrary** noncommuting channel in **any** finite dimension $d_2 \ge 1$.
6. **Theorem 6 (Exact Order-$\alpha = 3$ Sandwiched Rényi Check-Node and Order-$\alpha = 1/3$ Petz Rényi Variable-Node Identities):** Gives an independent four-line matrix-algebra proof of the exact $\alpha = 3$ check-node equality (matching the Lean-4 formalized proof in the trureturing dossier `hirche-guan-tomamichel-2023-renyi-order-three-equality` resolving the remark in `arXiv:2305.02589`, Section V, p. 11) together with a direct matrix-cube proof of its $\alpha = 1/3$ variable-node counterpart (which also follows from $\alpha = 3$ via the 2023 channel duality of Hirche–Guan–Tomamichel; no priority is claimed over the trureturing dossier or the 2023 duality consequence).
7. **Theorem 7 (Structural Reductions, Exact Obstruction to Dirichlet Schur-Convexity at $d \ge 3$, Exact Near-BEC Perturbation Formula, and Reproducible Numerical Evidence):**
   - Exhibits an **exact rational** physical qutrit ($d = 3$) counterexample proving that the symmetrized Dirichlet kernel $\overline{\Phi}_4(\bar{\rho}, \Delta; u)$ fails Schur-convexity (and even becomes strictly negative) in $d = 3$, certifying why the Dirichlet-majorization method of Henry (`doi:10.5281/zenodo.23925454`, Nov. 2026) cannot extend beyond rank-one-block and qubit ensembles.
   - Reduces the unrestricted conjecture to Universal Even-Order Resolvent-Moment Supermultiplicativity $M_{2m}(A \otimes B, X \otimes Y) \ge M_{2m}(A, X) M_{2m}(B, Y)$ ($m \ge 2$), and further to a stronger Pointwise Mellin-Convolution Conjecture (for which we prove the exact operator identity $\int_0^\infty M_L(t)^{-p} \frac{dt}{t} = \int_0^\infty M_R(t)^{-p} \frac{dt}{t}$ for all $p > 0$ and the exact $p = \infty$ inequality $\sup_t \|L(t)\|_\infty \ge \sup_t \|R(t)\|_\infty$).
   - Derives the exact closed-form $O(\eta^2)$ Holevo shift and proves the exact bilinear coherence factorization $I(W_1(\eta)\boxast W_2(\eta)) - I(W_1(\eta))I(W_2(\eta)) = K(\epsilon_1, \epsilon_2)(|b_{0,1}|^2+|b_{1,1}|^2)(|b_{0,2}|^2+|b_{1,2}|^2)\eta^4 + O(\eta^6)$ with explicit integral formula for $K(\epsilon_1, \epsilon_2)$ around $\mathrm{BEC}(\epsilon_1) \times \mathrm{BEC}(\epsilon_2)$ (identifying $\operatorname{rank}\Delta(\eta)=3$ iff $|b_0|\ne|b_1|$ and $\operatorname{rank}\Delta(\eta)=2$ when $|b_0|=|b_1|\ne 0$), and verifies $K(\epsilon_1, \epsilon_2) > 0$ numerically across specified parameter grids in `verify.py`.

**What remains open:** Proving supermultiplicativity of the higher even-order resolvent moments $M_{2m}(A \otimes B, X \otimes Y) \ge M_{2m}(A, X) M_{2m}(B, Y)$ for $m \ge 2$, or establishing Conjecture VII.2 directly in the uncovered noncommuting regime—namely, pairs $(W_1, W_2)$ failing **both** the primal entropy-dependent condition $c(\kappa_1) c(\kappa_2) \le c(\min(1, \sqrt{I_1 I_2 / (c(\kappa_1)c(\kappa_2))}))$ **and** the dual entropy-dependent condition $c(\kappa_1^\perp) c(\kappa_2^\perp) \le c(\min(1, \sqrt{s_1 s_2 / (c(\kappa_1^\perp)c(\kappa_2^\perp))}))$ (which includes asymmetric pairs with one $\kappa_i < \kappa_*$ and the other close to $1$, as well as high-contractivity pairs $\kappa_1, \kappa_2 > \kappa_*$) where neither side is commuting, dual-classical, or covered by Henry's rank-one-block/qubit/gauge-balanced classes.

---

## 1. Theorem 1: Resolvent-Moment Expansion, Monotonicity, Power Lower Bound, and Sharp Holevo–BKM Sandwich

**Support Reduction (WLOG $\bar{\rho} \succ 0$).** For any $\rho_0, \rho_1 \in \mathcal{D}(\mathbb{C}^d)$, $\rho_0, \rho_1 \succeq 0$ implies $\ker(\bar{\rho}) = \ker(\rho_0) \cap \ker(\rho_1) \subseteq \ker(\Delta)$. Restricting all operators to $\mathcal{H}_{\mathrm{supp}} := \operatorname{supp}(\bar{\rho})$ leaves $S(\bar{\rho})$, $S(\rho_0)$, $S(\rho_1)$, $I(X : B)$, and every resolvent trace invariant. Henceforth we assume $\bar{\rho} \succ 0$ on $\mathbb{C}^d$ (with $\operatorname{Tr}\bar{\rho} = 1$, $\operatorname{Tr}\Delta = 0$, $-\bar{\rho} \preceq \Delta \preceq \bar{\rho}$).

Define the **contractivity parameter**
$$\kappa := \left\|\bar{\rho}^{-1/2} \Delta \bar{\rho}^{-1/2}\right\|_\infty \in [0, 1],$$
so that $-\kappa \bar{\rho} \preceq \Delta \preceq \kappa \bar{\rho}$. For $s > 0$, set
$$R_s := (sI + \bar{\rho})^{-1} \succ 0, \qquad A_s := R_s^{1/2} \Delta R_s^{1/2}, \qquad D_s := \bar{\rho} R_s = R_s^{1/2} \bar{\rho} R_s^{1/2} \succ 0.$$
Notice that $-\kappa D_s \preceq A_s \preceq \kappa D_s$ and $0 \prec D_s \prec I$ for every $s > 0$. For every integer $m \ge 1$, define the **$2m$-th normalized resolvent moment**
$$M_{2m}(\bar{\rho}, \Delta) := (2m - 1) \int_0^\infty \operatorname{Tr}\!\left(A_s^{2m}\right) ds = (2m - 1) \int_0^\infty \operatorname{Tr}\!\left(\left[(sI + \bar{\rho})^{-1} \Delta\right]^{2m}\right) ds \ge 0.$$

> **Theorem 1.** Let $\rho_0, \rho_1 \in \mathcal{D}(\mathbb{C}^d)$ ($d \ge 1$) with $\bar{\rho} = \frac{\rho_0+\rho_1}{2} \succ 0$, $\Delta = \frac{\rho_0-\rho_1}{2}$, and $\kappa = \|\bar{\rho}^{-1/2}\Delta\bar{\rho}^{-1/2}\|_\infty \in [0, 1]$. Then:
> 1. *(Exact positive moment expansion)* With $w_m := \frac{1}{2m(2m-1)\ln 2} > 0$ ($\sum_{m=1}^\infty w_m = 1$),
>    $$I(X : B) = \sum_{m=1}^\infty w_m\, M_{2m}(\bar{\rho}, \Delta).$$
> 2. *(Double-IBP identities & quantitative monotonicity)* For every integer $m \ge 1$,
>    $$M_{2m}(\bar{\rho}, \Delta) = 2m \int_0^\infty \operatorname{Tr}\!\left(D_s A_s^{2m}\right) ds = \int_0^\infty \sum_{j=0}^{2m} \operatorname{Tr}\!\left(D_s A_s^j D_s A_s^{2m-j}\right) ds,$$
>    and consequently
>    $$M_{2m+2}(\bar{\rho}, \Delta) \le \kappa^2 M_{2m}(\bar{\rho}, \Delta) \le M_{2m}(\bar{\rho}, \Delta), \qquad M_{2m}(\bar{\rho}, \Delta) \le \kappa^{2m-2} M_2(\bar{\rho}, \Delta) \le M_2(\bar{\rho}, \Delta).$$
> 3. *(Power-law lower bound)* For every integer $m \ge 1$,
>    $$M_{2m}(\bar{\rho}, \Delta) \ge \big(M_2(\bar{\rho}, \Delta)\big)^m.$$
> 4. *(Sharp universal Holevo–BKM sandwich)* Let $c(\kappa) := \frac{1 - h_2((1-\kappa)/2)}{\kappa^2}$ for $\kappa \in (0, 1]$ and $c(0) := \frac{1}{2\ln 2}$. Then
>    $$1 - h_2\!\left(\frac{1 - \sqrt{M_2(\bar{\rho}, \Delta)}}{2}\right) \le I(X : B) \le c(\kappa)\, M_2(\bar{\rho}, \Delta) \le M_2(\bar{\rho}, \Delta).$$
>    Both outer bounds are sharp: $\mathrm{BSC}(p)$ saturates the lower bound and $\mathrm{BEC}(\epsilon)$ saturates $I(X : B) \le M_2(\bar{\rho}, \Delta)$.

### Proof of Theorem 1

**(1) Exact positive moment expansion.** For $t \in [0, 1)$, set $g(t) := (\ln 2)\big[S(\bar{\rho}) - \frac{1}{2}(S(\bar{\rho}+t\Delta) + S(\bar{\rho}-t\Delta))\big]$. Clearly $g(0) = g'(0) = 0$. Using the Fréchet derivative of $X \mapsto \operatorname{Tr}(X \ln X)$ together with $\ln X = \int_0^\infty \left((s+1)^{-1} - (sI+X)^{-1}\right) ds$,
$$\frac{d^2}{dt^2} \operatorname{Tr}\!\left((\bar{\rho}+t\Delta)\ln(\bar{\rho}+t\Delta)\right) = \int_0^\infty \operatorname{Tr}\!\left(\Delta (sI+\bar{\rho}+t\Delta)^{-1} \Delta (sI+\bar{\rho}+t\Delta)^{-1}\right) ds.$$
Since $(sI+\bar{\rho}+t\Delta)^{-1} = R_s^{1/2}(I + t A_s)^{-1} R_s^{1/2}$ and $\|A_s\|_\infty \le \|D_s\|_\infty < 1$ for all $s > 0$, cyclicity of trace yields
$$\operatorname{Tr}\!\left(\Delta (sI+\bar{\rho}+t\Delta)^{-1} \Delta (sI+\bar{\rho}+t\Delta)^{-1}\right) = \operatorname{Tr}\!\left(A_s^2 (I + t A_s)^{-2}\right) = \sum_{n=0}^\infty (n+1)(-t)^n \operatorname{Tr}\!\left(A_s^{n+2}\right),$$
where convergence is absolute for all $t \in [0, 1)$ and $s > 0$. Symmetrizing $+t$ and $-t$ kills odd powers:
$$g''(t) = \int_0^\infty \sum_{m=1}^\infty (2m - 1) t^{2m - 2} \operatorname{Tr}\!\left(A_s^{2m}\right) ds = \sum_{m=1}^\infty M_{2m}(\bar{\rho}, \Delta)\, t^{2m-2},$$
where Tonelli's theorem justifies interchanging the sum and integral since $\operatorname{Tr}(A_s^{2m}) \ge 0$ for every $m, s$. Integrating twice over $t$ via $g(t) = \int_0^t (t - u) g''(u)\, du$ gives
$$g(t) = \sum_{m=1}^\infty \frac{M_{2m}(\bar{\rho}, \Delta)}{2m(2m-1)}\, t^{2m} \qquad (0 \le t < 1).$$
Because every term is nonnegative and $g(t)$ is continuous on $[0, 1]$ (as eigenvalues of $\bar{\rho} \pm t\Delta$ vary continuously and $x \mapsto x \ln x$ is continuous on $[0, 1]$), the monotone convergence theorem as $t \uparrow 1$ yields
$$I(X : B) = \frac{g(1)}{\ln 2} = \sum_{m=1}^\infty w_m\, M_{2m}(\bar{\rho}, \Delta), \qquad \sum_{m=1}^\infty w_m = \frac{1}{\ln 2}\sum_{m=1}^\infty \left(\frac{1}{2m-1} - \frac{1}{2m}\right) = 1.$$

**(2) Double-IBP identities and quantitative monotonicity.** Since $\frac{d}{ds} R_s = -R_s^2$,
$$\frac{d}{ds}\left[s \operatorname{Tr}\!\left((R_s \Delta)^{2m}\right)\right] = \operatorname{Tr}\!\left((R_s \Delta)^{2m}\right) - 2m\, s \operatorname{Tr}\!\left(R_s^2 \Delta (R_s \Delta)^{2m-1}\right).$$
Because $\bar{\rho} \succ 0$ and $2m \ge 2$, the boundary term $s \operatorname{Tr}((R_s\Delta)^{2m})$ vanishes at $s = 0$ and decays as $O(s^{1-2m}) \to 0$ as $s \to \infty$. Substituting $s R_s = I - D_s$ into the integrated equation $0 = \int_0^\infty \frac{d}{ds}[\cdots] ds$ gives
$$\int_0^\infty \operatorname{Tr}(A_s^{2m})\, ds = 2m \int_0^\infty \operatorname{Tr}\!\left((I - D_s) A_s^{2m}\right) ds \implies (2m - 1) \int_0^\infty \operatorname{Tr}(A_s^{2m})\, ds = 2m \int_0^\infty \operatorname{Tr}(D_s A_s^{2m})\, ds,$$
establishing the first identity $M_{2m} = 2m \int_0^\infty \operatorname{Tr}(D_s A_s^{2m})\, ds$. Next, using $\frac{d}{ds}(\bar{\rho} R_s) = -\bar{\rho} R_s^2 = -D_s R_s$,
$$\frac{d}{ds}\operatorname{Tr}\!\left(\bar{\rho} R_s (R_s \Delta)^{2m}\right) = -\sum_{j=0}^{2m} \operatorname{Tr}\!\left(\bar{\rho} R_s (R_s \Delta)^j R_s (R_s \Delta)^{2m-j}\right).$$
Integrating $\frac{d}{ds}\big[s \operatorname{Tr}(D_s A_s^{2m})\big]$ over $(0, \infty)$ (boundary terms vanish since $s\operatorname{Tr}(D_s A_s^{2m}) = O(s^{-2m})$ at $\infty$ and $O(s)$ at $0$) and substituting $s R_s = I - D_s$ at the bare $R_s$ factor gives
$$0 = \int_0^\infty \operatorname{Tr}(D_s A_s^{2m})\, ds - (2m + 1)\int_0^\infty \operatorname{Tr}(D_s A_s^{2m})\, ds + \int_0^\infty \sum_{j=0}^{2m} \operatorname{Tr}\!\left(D_s A_s^j D_s A_s^{2m-j}\right) ds,$$
whence $M_{2m} = 2m \int_0^\infty \operatorname{Tr}(D_s A_s^{2m})\, ds = \int_0^\infty \sum_{j=0}^{2m} \operatorname{Tr}(D_s A_s^j D_s A_s^{2m-j})\, ds$.

Now fix $s > 0$ and expand in an orthonormal eigenbasis $\{|a\rangle\}$ of the Hermitian matrix $A_s = \sum_a \alpha_a |a\rangle\langle a|$:
$$\sum_{j=0}^{2m} \operatorname{Tr}\!\left(D_s A_s^j D_s A_s^{2m-j}\right) = \sum_{a, b} |(D_s)_{ab}|^2 \sum_{j=0}^{2m} \alpha_a^j \alpha_b^{2m-j}.$$
For every pair of real numbers $\alpha_a, \alpha_b \in \mathbb{R}$,
$$\sum_{j=0}^{2m} \alpha_a^j \alpha_b^{2m-j} = \begin{cases} \dfrac{\alpha_a^{2m+1} - \alpha_b^{2m+1}}{\alpha_a - \alpha_b} \ge 0 & (\alpha_a \ne \alpha_b), \\[8pt] (2m + 1)\alpha_a^{2m} \ge 0 & (\alpha_a = \alpha_b), \end{cases}$$
because $x \mapsto x^{2m+1}$ is strictly increasing on $\mathbb{R}$. Dropping all nonnegative off-diagonal terms ($a \ne b$) and using $-\kappa D_s \preceq A_s \preceq \kappa D_s \implies \kappa (D_s)_{aa} \ge |\alpha_a|$ (for $\kappa = 0$, $\Delta = 0$ and $M_{2m} = 0$ trivially):
$$\kappa^2 \sum_{j=0}^{2m} \operatorname{Tr}\!\left(D_s A_s^j D_s A_s^{2m-j}\right) \ge (2m + 1)\sum_a \big(\kappa (D_s)_{aa}\big)^2 \alpha_a^{2m} \ge (2m + 1)\sum_a \alpha_a^{2m+2} = (2m + 1)\operatorname{Tr}(A_s^{2m+2}).$$
Integrating over $s \in (0, \infty)$ yields $M_{2m+2}(\bar{\rho}, \Delta) \le \kappa^2 M_{2m}(\bar{\rho}, \Delta)$.

**(3) Power-law lower bound.** For $m = 1$ the bound is an equality; fix $m \ge 2$ and set $r := 2m - 2 \ge 2$. First, we prove
$$M_2(\bar{\rho}, \Delta) \le (r + 1) \int_0^\infty \operatorname{Tr}\!\left(D_s^r A_s^2\right) ds.$$
In an eigenbasis $\bar{\rho} = \sum_i \lambda_i |i\rangle\langle i|$,
$$(r + 1) \int_0^\infty \operatorname{Tr}\!\left(D_s^r A_s^2\right) ds = \sum_{i, j} |\Delta_{ij}|^2 \, \frac{r + 1}{2} \int_0^\infty \left[\frac{\lambda_i^r}{(s+\lambda_i)^{r+1}(s+\lambda_j)} + \frac{\lambda_j^r}{(s+\lambda_j)^{r+1}(s+\lambda_i)}\right] ds.$$
For any $a, b > 0$, substituting $u = \frac{a}{s+a} \in (0, 1)$ in the first term and $u = \frac{b}{s+b}$ in the second gives
$$\frac{r+1}{2} \int_0^\infty \left[\frac{a^r}{(s+a)^{r+1}(s+b)} + \frac{b^r}{(s+b)^{r+1}(s+a)}\right] ds = \frac{1}{2} \int_0^1 p_r(u)\, h_{a,b}(u)\, du,$$
where $p_r(u) := \frac{r+1}{2}(u^r + (1-u)^r)$ is a probability density on $[0, 1]$ and $h_{a,b}(u) := \frac{1}{(1-u)a + ub} + \frac{1}{ua + (1-u)b} = \frac{a+b}{ab + u(1-u)(a-b)^2}$. Both $p_r(u)$ and $h_{a,b}(u)$ are symmetric about $u = \frac{1}{2}$ and non-decreasing in $|u - \frac{1}{2}|$ (since $r \ge 1$). By Chebyshev's integral inequality on $[0, \frac{1}{2}]$,
$$\frac{1}{2}\int_0^1 p_r(u)\, h_{a,b}(u)\, du \ge \frac{1}{2}\left(\int_0^1 p_r(u)\, du\right)\left(\int_0^1 h_{a,b}(u)\, du\right) = \int_0^1 \frac{du}{(1-u)a + ub} = \int_0^\infty \frac{ds}{(s+a)(s+b)}.$$
Summing over $(i, j)$ weighted by $|\Delta_{ij}|^2 \ge 0$ gives $M_2(\bar{\rho}, \Delta) \le (2m - 1)\int_0^\infty \operatorname{Tr}(D_s^{2m-2} A_s^2)\, ds$.

Next, apply Schatten Hölder's inequality at each $s > 0$ with conjugate exponents $q = \frac{m}{m-1}$ and $p = m$ (noting $(2m - 2)q = 2m$), followed by scalar Hölder's inequality over $s \in (0, \infty)$:
$$\int_0^\infty \operatorname{Tr}\!\left(D_s^{2m-2} A_s^2\right) ds \le \left(\int_0^\infty \operatorname{Tr}\!\left(D_s^{2m}\right) ds\right)^{\frac{m-1}{m}} \left(\int_0^\infty \operatorname{Tr}\!\left(A_s^{2m}\right) ds\right)^{\frac{1}{m}}.$$
Evaluating the first integral explicitly using $\sum_i \lambda_i = \operatorname{Tr}\bar{\rho} = 1$:
$$\int_0^\infty \operatorname{Tr}\!\left(D_s^{2m}\right) ds = \sum_i \int_0^\infty \frac{\lambda_i^{2m}}{(s + \lambda_i)^{2m}} ds = \sum_i \frac{\lambda_i}{2m - 1} = \frac{1}{2m - 1}.$$
Therefore,
$$M_2(\bar{\rho}, \Delta) \le (2m - 1) \left(\frac{1}{2m - 1}\right)^{\frac{m-1}{m}} \left(\frac{M_{2m}(\bar{\rho}, \Delta)}{2m - 1}\right)^{\frac{1}{m}} = \big(M_{2m}(\bar{\rho}, \Delta)\big)^{1/m},$$
i.e. $M_{2m}(\bar{\rho}, \Delta) \ge M_2(\bar{\rho}, \Delta)^m$.

**(4) Sharp Holevo–BKM sandwich.** Recall the Taylor expansion $1 - h_2\!\left(\frac{1-x}{2}\right) = \sum_{m=1}^\infty w_m x^{2m}$ for $x \in [0, 1]$. Substituting $M_2^m \le M_{2m} \le \kappa^{2m-2} M_2$ into part (1):
- Lower bound: $I(X : B) = \sum_{m=1}^\infty w_m M_{2m} \ge \sum_{m=1}^\infty w_m (\sqrt{M_2})^{2m} = 1 - h_2\!\left(\frac{1 - \sqrt{M_2}}{2}\right)$.
- Upper bound: $I(X : B) \le M_2 \sum_{m=1}^\infty w_m \kappa^{2m-2} = c(\kappa) M_2 \le M_2$.
For $\mathrm{BSC}(p)$ with $\delta = 1 - 2p$, $M_{2m} = \delta^{2m} = M_2^m$, saturating the lower bound. For $\mathrm{BEC}(\epsilon)$, $M_{2m} = 1 - \epsilon = I$ for all $m$, saturating $I \le M_2$. $\blacksquare$

---

## 2. Theorem 2: Universal Supermultiplicativity of the BKM Resolvent Moment $M_2$

> **Theorem 2.** For every pair of finite dimensions $d_1, d_2 \ge 1$, every pair of positive definite matrices $A \in \mathbb{C}^{d_1 \times d_1}$, $B \in \mathbb{C}^{d_2 \times d_2}$, and every pair of Hermitian matrices $X \in \mathbb{C}^{d_1 \times d_1}$, $Y \in \mathbb{C}^{d_2 \times d_2}$,
> $$M_2(A \otimes B, X \otimes Y) \ge M_2(A, X)\, M_2(B, Y),$$
> where $M_2(A, X) = \int_0^\infty \operatorname{Tr}\!\left((sI + A)^{-1} X (sI + A)^{-1} X\right) ds$. Equality holds whenever $[A, X] = 0$ or $[B, Y] = 0$.

### Proof of Theorem 2

Diagonalize $A = \sum_i \lambda_i |i\rangle\langle i|$ and $B = \sum_a \mu_a |a\rangle\langle a|$ with $\lambda_i, \mu_a > 0$. Using $\int_0^\infty \frac{ds}{(s+\alpha)(s+\beta)} = \frac{\ln(\alpha/\beta)}{\alpha-\beta} = \frac{1}{\sqrt{\alpha\beta}} F_2\!\left(\frac{1}{2}\ln\frac{\alpha}{\beta}\right)$ where $F_2(t) := \frac{t}{\sinh t}$ ($F_2(0) := 1$), we obtain
$$M_2(A, X) = \sum_{i, j} \frac{|X_{ij}|^2}{\sqrt{\lambda_i \lambda_j}} F_2(x_{ij}), \qquad M_2(B, Y) = \sum_{a, b} \frac{|Y_{ab}|^2}{\sqrt{\mu_a \mu_b}} F_2(y_{ab}),$$
where $x_{ij} := \frac{1}{2}\ln(\lambda_i/\lambda_j)$ and $y_{ab} := \frac{1}{2}\ln(\mu_a/\mu_b)$, and likewise
$$M_2(A \otimes B, X \otimes Y) = \sum_{i, j, a, b} \frac{|X_{ij}|^2 |Y_{ab}|^2}{\sqrt{\lambda_i \lambda_j \mu_a \mu_b}} F_2(x_{ij} + y_{ab}).$$
Because $X = X^\dagger$ implies $|X_{ij}|^2 = |X_{ji}|^2$ while $x_{ji} = -x_{ij}$, symmetrizing over $(i, j) \leftrightarrow (j, i)$ yields
$$M_2(A \otimes B, X \otimes Y) - M_2(A, X) M_2(B, Y) = \sum_{i, j, a, b} \frac{|X_{ij}|^2 |Y_{ab}|^2}{\sqrt{\lambda_i \lambda_j \mu_a \mu_b}} \left[\frac{F_2(x_{ij} + y_{ab}) + F_2(x_{ij} - y_{ab})}{2} - F_2(x_{ij}) F_2(y_{ab})\right].$$
It therefore suffices to prove that for all $x, y \in \mathbb{R}$,
$$\frac{F_2(x + y) + F_2(x - y)}{2} \ge \sqrt{F_2(x + y) F_2(x - y)} \ge F_2(x) F_2(y).$$
By the Weierstrass infinite product $\frac{\sinh t}{t} = \prod_{n=1}^\infty \left(1 + \frac{t^2}{\pi^2 n^2}\right)$, define $g(u) := \ln F_2(\sqrt{u}) = -\sum_{n=1}^\infty \ln\!\left(1 + \frac{u}{\pi^2 n^2}\right)$ for $u \ge 0$. Term-by-term differentiation gives $g''(u) = \sum_{n=1}^\infty \frac{1}{(\pi^2 n^2 + u)^2} > 0$, so $g$ is strictly convex on $[0, \infty)$ with $g(0) = 0$. Every convex function on $[0, \infty)$ with $g(0) = 0$ is superadditive ($g(u + v) \ge g(u) + g(v)$). Applying midpoint convexity followed by superadditivity:
$$\frac{g((x+y)^2) + g((x-y)^2)}{2} \ge g\!\left(\frac{(x+y)^2 + (x-y)^2}{2}\right) = g(x^2 + y^2) \ge g(x^2) + g(y^2).$$
Exponentiating yields $\sqrt{F_2(x+y) F_2(x-y)} \ge F_2(x) F_2(y)$, and AM–GM completes the proof. When $[A, X] = 0$, every nonzero $|X_{ij}|^2$ has $\lambda_i = \lambda_j$, so $x_{ij} = 0$ and every bracket vanishes identically. $\blacksquare$

**Attribution Note (Theorems 1–2 vs. Henry, Nov. 2026).** The resolvent-moment expansion, moment sandwich, and universal $M_2$ tensor-product inequality already appear in Henry (`doi:10.5281/zenodo.23925454`, Nov. 2026, Eqs. (29)–(33) and Proposition 2.2). Our contributions in Sections 1–2 are self-contained alternative proofs (the five-line double-IBP proof of the quantitative $\kappa^2$-decay $M_{2m+2} \le \kappa^2 M_{2m}$ yielding the explicit contractivity factor $c(\kappa)$ in $I(X:B) \le c(\kappa) M_2$, the Chebyshev + Schatten Hölder proof of $M_{2m} \ge M_2^m$, and the four-line Weierstrass infinite-product proof of Theorem 2), which then power our new applications in Theorems 3–5.

---

## 3. Theorem 3: Improved Unconditional All-Dimensions Upper Bound for PC-90437

> **Theorem 3.** For every pair of finite dimensions $d_1, d_2 \ge 1$ and arbitrary (possibly noncommuting and rank-deficient) density matrices $\rho_0^{(i)}, \rho_1^{(i)} \in \mathcal{D}(\mathbb{C}^{d_i})$ with $s_i = H(X_i \mid B_i)$,
> $$H(X_1 \oplus X_2 \mid B_1 B_2) \le \min\!\left\{ s_1 + s_2,\; h_2\!\left(\frac{1 - \sqrt{(1 - s_1)(1 - s_2)}}{2}\right),\; s_1 + s_2 - 1 + h_2\!\left(\frac{1 - \sqrt{s_1 s_2}}{2}\right) \right\},$$
> and equivalently $H(X_2 \mid X_1 \oplus X_2, B_1 B_2) \ge \max\!\left\{0,\; s_1 + s_2 - h_2\!\left(\frac{1-\sqrt{(1-s_1)(1-s_2)}}{2}\right),\; 1 - h_2\!\left(\frac{1-\sqrt{s_1 s_2}}{2}\right)\right\}$.

### Proof of Theorem 3

The first branch $H(X_1 \oplus X_2 \mid B_1 B_2) \le s_1 + s_2$ is the standard chain-rule / strong-subadditivity bound.

For the second branch, recall $\bar{\sigma} = \bar{\rho}_1 \otimes \bar{\rho}_2$ and $\Delta_{12} = \Delta_1 \otimes \Delta_2$. Applying Theorem 1(4) to $W_1 \boxast W_2$, then Theorem 2, then Theorem 1(4) to $W_1$ and $W_2$ (using that $u \mapsto 1 - h_2(\frac{1-\sqrt{u}}{2})$ is increasing on $[0, 1]$):
$$I(W_1 \boxast W_2) \ge 1 - h_2\!\left(\frac{1 - \sqrt{M_2(W_1 \boxast W_2)}}{2}\right) \ge 1 - h_2\!\left(\frac{1 - \sqrt{M_2(W_1) M_2(W_2)}}{2}\right) \ge 1 - h_2\!\left(\frac{1 - \sqrt{I(W_1) I(W_2)}}{2}\right).$$
Since $I(W_i) = 1 - s_i$ and $H(W_1 \boxast W_2) = 1 - I(W_1 \boxast W_2)$, this yields
$$H(X_1 \oplus X_2 \mid B_1 B_2) \le h_2\!\left(\frac{1 - \sqrt{(1 - s_1)(1 - s_2)}}{2}\right).$$

For the third (dual) branch, let $W_1^\perp, W_2^\perp$ denote the dual binary-input CQ channels of Hirche–Reeb (`arXiv:1706.09752v2`, Section IV.A, Lemma IV.1), which satisfy $H(W_i^\perp) = 1 - H(W_i) = 1 - s_i$, $H(W_1^\perp \boxast W_2^\perp) = H((W_1 \varoast W_2)^\perp) = 1 - H(W_1 \varoast W_2)$, and the polar conservation identity $H(W_1 \boxast W_2) + H(W_1 \varoast W_2) = s_1 + s_2$, whence
$$H(W_1^\perp \boxast W_2^\perp) = 1 - s_1 - s_2 + H(W_1 \boxast W_2).$$
Applying the second branch to the dual channels $(W_1^\perp, W_2^\perp)$ gives
$$1 - s_1 - s_2 + H(W_1 \boxast W_2) \le h_2\!\left(\frac{1 - \sqrt{(1 - (1-s_1))(1 - (1-s_2))}}{2}\right) = h_2\!\left(\frac{1 - \sqrt{s_1 s_2}}{2}\right),$$
which rearranges to $H(X_1 \oplus X_2 \mid B_1 B_2) \le s_1 + s_2 - 1 + h_2\!\left(\frac{1 - \sqrt{s_1 s_2}}{2}\right)$. $\blacksquare$

**Quantitative Benchmark & Literature Comparison.** Recall that the trace-distance / quantum Jensen–Shannon inequalities of Briët and Harremoës (Phys. Rev. A 79, 052311, 2009, Theorem 14; `arXiv:0806.4472`) and Liu (Comput. Complex. 34, 2025, `arXiv:2303.01952`, Sec. 2.2) state $1 - h_2\!\left(\frac{1 - T}{2}\right) \le I(X : B) \le T$ where $T = \frac{1}{2}\|\rho_0 - \rho_1\|_1 = \|\Delta\|_1$. Together with exact multiplicativity $T(W_1 \boxast W_2) = \|\Delta_1 \otimes \Delta_2\|_1 = T(W_1) T(W_2)$, they already imply the unrestricted all-dimensions bound
$$H(X_1 \oplus X_2 \mid B_1 B_2) \le h_2\!\left(\frac{1 - (1 - s_1)(1 - s_2)}{2}\right)$$
(and its dual branch $s_1 + s_2 - 1 + h_2(\frac{1 - s_1 s_2}{2})$). Because $\sqrt{u} > u$ for every $u \in (0, 1)$, Theorem 3 strictly improves this trace-distance bound throughout the open unit square $(0, 1)^2$. At the symmetric benchmark $s_1 = s_2 = \frac{1}{2}$:
- Trivial strong subadditivity (SSA): $1.000000$ bits (gap $0.250000$ bits above BEC $0.750000$ bits).
- Prior unrestricted trace-distance/Holevo bound (Briët–Harremoës 2009 Thm. 14 / Liu `arXiv:2303.01952` Sec. 2.2): $h_2\!\left(\frac{3}{8}\right) \approx 0.9544340029$ bits (gap $0.2044340029$ bits above BEC).
- **Theorem 3:** $h_2\!\left(\frac{1}{4}\right) = \frac{3}{4}\log_2\!\frac{4}{3} + \frac{1}{4}\log_2 4 = 2 - \frac{3}{4}\log_2 3 \approx 0.8112781245$ bits (remaining gap $0.0612781245$ bits): this closes **$75.49\%$ of the $0.25$-bit gap relative to SSA**, and lowers the Briët–Harremoës/Liu bound by $0.1431558784$ bits (**$70.03\%$ of the remaining gap above BEC**).
- On all four boundary edges of $[0, 1]^2$, the bound is exact: $s_1 = 0$ gives $s_2$ (via Branch 3), $s_2 = 0$ gives $s_1$ (via Branch 3), and $s_1 = 1$ or $s_2 = 1$ gives $1$ (via Branch 2).

---

## 4. Theorem 4: Sharp Conjecture VII.2 in the Arbitrary-Dimension Noncommuting Contractivity & Dual Regimes

> **Theorem 4.** Let $W_1, W_2$ be arbitrary finite-dimensional (possibly noncommuting, arbitrary signal rank) binary CQ ensembles in dimensions $d_1, d_2 \ge 1$ with contractivity parameters $\kappa_i = \|\bar{\rho}_i^{-1/2} \Delta_i \bar{\rho}_i^{-1/2}\|_\infty \in [0, 1]$ and Holevo informations $I_i = 1 - s_i$. Let $c(\kappa) := \frac{1 - h_2((1-\kappa)/2)}{\kappa^2} \in [\frac{1}{2\ln 2}, 1]$.
> 1. Whenever
>    $$c(\kappa_1)\, c(\kappa_2) \le c\!\left(\min\!\left(1,\, \sqrt{\frac{I_1 I_2}{c(\kappa_1) c(\kappa_2)}}\right)\right),$$
>    and in particular **unconditionally** (for all $I_1, I_2$) whenever
>    $$c(\kappa_1)\, c(\kappa_2) \le \frac{1}{2\ln 2} \approx 0.7213475204$$
>    (for instance whenever $\kappa_1, \kappa_2 \le \kappa_* \approx 0.8442728251$, i.e. $\rho_0^{(i)} \preceq 11.84297\,\rho_1^{(i)}$ and $\rho_1^{(i)} \preceq 11.84297\,\rho_0^{(i)}$), Hirche–Reeb Conjecture VII.2 holds:
>    $$H(X_1 \oplus X_2 \mid B_1 B_2) \le s_1 + s_2 - s_1 s_2.$$
> 2. By channel duality $W_i \mapsto W_i^\perp$ (which satisfies $I(W_i^\perp) = 1 - I_i = s_i$), Conjecture VII.2 also holds whenever the dual contractivity parameters $\kappa_i^\perp := \kappa(W_i^\perp)$ satisfy the dual entropy-dependent condition
>    $$c(\kappa_1^\perp)\, c(\kappa_2^\perp) \le c\!\left(\min\!\left(1,\, \sqrt{\frac{s_1 s_2}{c(\kappa_1^\perp) c(\kappa_2^\perp)}}\right)\right),$$
>    and in particular unconditionally whenever $c(\kappa_1^\perp) c(\kappa_2^\perp) \le \frac{1}{2\ln 2}$.

### Proof of Theorem 4

By Theorem 1(4), $M_2(W_i) \ge \frac{I_i}{c(\kappa_i)}$. By Theorem 2, $M_2(W_1 \boxast W_2) \ge M_2(W_1) M_2(W_2) \ge \frac{I_1 I_2}{c(\kappa_1) c(\kappa_2)} =: m_*$. Note that $1 - h_2\!\left(\frac{1-\sqrt{u}}{2}\right) = u\, c(\sqrt{u})$ for all $u \in (0, 1]$, and $u \mapsto u\, c(\sqrt{u})$ is strictly increasing on $[0, 1]$ while $x \mapsto c(x)$ is strictly increasing on $[0, 1]$ with minimum $c(0) = \frac{1}{2\ln 2}$. Applying Theorem 1(4) to $W_1 \boxast W_2$ (noting $M_2(W_1 \boxast W_2) \le 1$, so $m_* \le 1$ automatically; if $I_1 I_2 = 0$ the conjecture is trivial):
$$I(W_1 \boxast W_2) \ge m_* \, c(\sqrt{m_*}) = I_1 I_2 \cdot \frac{c(\sqrt{m_*})}{c(\kappa_1) c(\kappa_2)} \ge I_1 I_2$$
whenever $c(\kappa_1) c(\kappa_2) \le c(\sqrt{m_*})$, and unconditionally whenever $c(\kappa_1) c(\kappa_2) \le \frac{1}{2\ln 2} = c(0) \le c(\sqrt{m_*})$. The symmetric threshold $\kappa_*$ is the unique root in $(0, 1)$ of $c(\kappa_*) = (2\ln 2)^{-1/2} \approx 0.8493218003$, giving $\kappa_* \approx 0.8442728251$ and maximum eigenvalue ratio $\frac{1+\kappa_*}{1-\kappa_*} \approx 11.84297$.

Part (2) follows immediately from applying Part (1) to $(W_1^\perp, W_2^\perp)$ and using the exact self-duality of the BEC bound (Hirche–Reeb 2018, Remark VII.4): $H(W_1^\perp \boxast W_2^\perp) \le (1-s_1) + (1-s_2) - (1-s_1)(1-s_2) = 1 - s_1 s_2 \iff 1 - s_1 - s_2 + H(W_1 \boxast W_2) \le 1 - s_1 s_2 \iff H(W_1 \boxast W_2) \le s_1 + s_2 - s_1 s_2$. $\blacksquare$

**Exact Characterization of the Dual Parameter $\kappa^\perp$ and the Uncovered Regime.** Writing the spectral decompositions $\rho_0 = U_0 \Lambda_0 U_0^\dagger$ ($\Lambda_0 \succ 0$ on $\operatorname{supp}\rho_0$) and $\rho_1 = U_1 \Lambda_1 U_1^\dagger$ ($\Lambda_1 \succ 0$ on $\operatorname{supp}\rho_1$), the dual channel states $\sigma_\pm^\perp$ of the Stinespring complementary channel have average $\bar{\sigma}^\perp = \frac{1}{2}(\Lambda_0 \oplus \Lambda_1)$ and signal $\Delta^\perp = \frac{1}{2}\begin{pmatrix} 0 & \Lambda_0^{1/2} U_0^\dagger U_1 \Lambda_1^{1/2} \\ \Lambda_1^{1/2} U_1^\dagger U_0 \Lambda_0^{1/2} & 0 \end{pmatrix}$, whence
$$\kappa^\perp = \left\|(\bar{\sigma}^\perp)^{-1/2}\Delta^\perp(\bar{\sigma}^\perp)^{-1/2}\right\|_\infty = \|U_0^\dagger U_1\|_\infty = \|P_{\operatorname{supp}(\rho_0)} P_{\operatorname{supp}(\rho_1)}\|_\infty.$$
Consequently, $\kappa^\perp < 1$ requires $\operatorname{supp}(\rho_0) \cap \operatorname{supp}(\rho_1) = \{0\}$ (so Part (2) covers rank-deficient ensembles with disjoint supports and small principal-angle overlap, e.g., nearly orthogonal low-rank states), whereas every full-rank pair has $\kappa^\perp = 1$ identically.

Accordingly, the exact regime left uncovered by Theorem 4 consists of all pairs $(W_1, W_2)$ failing **both** the primal entropy-dependent inequality $c(\kappa_1)c(\kappa_2) \le c(\min(1, \sqrt{I_1 I_2/(c(\kappa_1)c(\kappa_2))}))$ **and** its dual counterpart $c(\kappa_1^\perp)c(\kappa_2^\perp) \le c(\min(1, \sqrt{s_1 s_2/(c(\kappa_1^\perp)c(\kappa_2^\perp))}))$. In particular, having one contractivity parameter below $\kappa_*$ does **not** guarantee coverage: for example, the full-rank noncommuting qubit pair with $\bar{\rho}_i = \operatorname{diag}(1/5, 4/5)$ and $\Delta_i = (2/5)\kappa_i \sigma_x$ at $\kappa_1 = 0.80 < \kappa_*$ and $\kappa_2 = 0.99$ has $c(\kappa_1) c(\kappa_2) \approx 0.808095 > c(\sqrt{m_*}) \approx 0.767862 > \frac{1}{2\ln 2}$ and $\kappa_1^\perp = \kappa_2^\perp = 1$ (hence $c(\kappa_1^\perp)c(\kappa_2^\perp) = 1 > c(\sqrt{s_1 s_2})$), failing both criteria of Theorem 4 (and perturbing a direct sum with a third level produces full-rank qutrit pairs outside both Theorem 4 and Henry's classes).

**Comparison to Henry (Nov. 2026).** Henry (`doi:10.5281/zenodo.23925454`) requires one side to decompose into signed rank-one signal blocks and the other to act on a qubit ($d = 2$) or gauge-balanced blocks. Theorem 4 imposes **no dimension restriction**, **no rank-one restriction**, **no qubit restriction**, and **no gauge-balance / spectral-symmetry restriction** on either register whenever the primal or dual contractivity criterion holds.

---

## 5. Theorem 5: Sharp Conjecture VII.2 for Mixed Classical / Dual-Classical Direct Sums $\times$ Arbitrary Noncommuting $W_2$

> **Theorem 5.** Let $W_1 = \bigoplus_k p_k W_1^{(k)}$ ($p_k > 0$, $\sum_k p_k = 1$) be any block-diagonal direct sum of binary-input CQ channels in which each block $W_1^{(k)}$ is either commuting ($[\rho_0^{(1,k)}, \rho_1^{(1,k)}] = 0$) or dual to a commuting channel (in particular, any pure-state binary CQ channel $(|\psi_0\rangle\langle\psi_0|, |\psi_1\rangle\langle\psi_1|)$). Let $W_2$ be **any** arbitrary finite-dimensional (possibly noncommuting, rank-deficient) binary CQ channel on $\mathbb{C}^{d_2}$ ($d_2 \ge 1$). Then
> $$H(X_1 \oplus X_2 \mid B_1 B_2) \le s_1 + s_2 - s_1 s_2.$$

### Proof of Theorem 5

Fixing $W_2$, the functional $F_{W_2}(W_1) := H(W_1 \boxast W_2) - (1 - s_2) H(W_1) - s_2$ is affine under orthogonal direct sums:
$$F_{W_2}\!\left(\bigoplus_k p_k W_1^{(k)}\right) = \sum_k p_k F_{W_2}\!\left(W_1^{(k)}\right).$$
Thus it suffices to prove $F_{W_2}(W_1) \le 0$ for a single block $W_1$.

- **Case 1 ($W_1$ commuting, $[\bar{\rho}_1, \Delta_1] = 0$).** Diagonalizing $\bar{\rho}_1 = \sum_i \lambda_i |i\rangle\langle i|$ and $\Delta_1 = \sum_i \delta_i |i\rangle\langle i|$ simultaneously yields $\bar{\rho}_1 \otimes \bar{\rho}_2 = \bigoplus_i (\lambda_i \bar{\rho}_2)$ and $\Delta_1 \otimes \Delta_2 = \bigoplus_i (\delta_i \Delta_2)$. By the exact homogeneity $M_{2m}(\lambda A, \delta X) = \frac{\delta^{2m}}{\lambda^{2m-1}} M_{2m}(A, X)$, every even resolvent moment factorizes **identically**:
  $$M_{2m}(W_1 \boxast W_2) = \sum_i \frac{\delta_i^{2m}}{\lambda_i^{2m-1}} M_{2m}(W_2) = M_{2m}(W_1)\, M_{2m}(W_2) \qquad (\forall m \ge 1).$$
  By Theorem 1(2), both sequences $m \mapsto M_{2m}(W_1)$ and $m \mapsto M_{2m}(W_2)$ are non-increasing on $\mathbb{N}$. Since $\{w_m\}_{m \ge 1}$ is a probability distribution, Chebyshev's sum inequality gives
  $$I(W_1 \boxast W_2) = \sum_{m=1}^\infty w_m M_{2m}(W_1) M_{2m}(W_2) \ge \left(\sum_{m=1}^\infty w_m M_{2m}(W_1)\right)\left(\sum_{m=1}^\infty w_m M_{2m}(W_2)\right) = I(W_1) I(W_2).$$

- **Case 2 ($W_1$ dual to a commuting channel).** Then $W_1^\perp$ commutes while $W_2^\perp$ is a finite-dimensional binary CQ channel. Applying Case 1 to $(W_1^\perp, W_2^\perp)$ yields $H(W_1^\perp \boxast W_2^\perp) \le (1-s_1) + (1-s_2) - (1-s_1)(1-s_2) = 1 - s_1 s_2$, which by self-duality ($H(W_1^\perp \boxast W_2^\perp) = 1 - s_1 - s_2 + H(W_1 \boxast W_2)$) is equivalent to $H(W_1 \boxast W_2) \le s_1 + s_2 - s_1 s_2$. $\blacksquare$

**Comparison to Prior Literature.** Hirche–Reeb (2018, Remark VII.3) established Conjecture VII.2 only when *both* channels are classical or *both* are dual-classical. Henry (Nov. 2026) required the noncommuting side to be a qubit ($d_2 = 2$) or gauge-balanced. Theorem 5 proves the sharp inequality for any pure-state/dual-classical/classical mixture on $B_1$ paired with a completely unrestricted noncommuting qudit $B_2$ of arbitrary dimension $d_2 \ge 1$.

---

## 6. Theorem 6: Exact Order-$\alpha = 3$ Sandwiched Rényi and Order-$\alpha = 1/3$ Petz Rényi Combining Identities

Hirche, Guan, and Tomamichel (ISIT 2023; `arXiv:2305.02589`, Propositions V.3–V.4) proved exact combining equalities for $\widetilde{H}_2^\downarrow(X_1 \oplus X_2 \mid B_1 B_2)$ and $\widebar{H}_{1/2}^\uparrow(X_2 \mid X_1 \oplus X_2, B_1 B_2)$, and remarked (Section V, p. 11) that an exact equality should also hold at $\alpha = 3$ *"however calculating it explicitly seems more difficult."*

**Attribution & Priority Qualification.** A matching order-$\alpha = 3$ sandwiched Rényi check-node equality proof using the same trace-cyclicity factorization $K = (1 + 3t)/4$ was already recorded and formalized in Lean 4 in the trureturing dossier (`https://www.trureturing.org/research/hirche-guan-tomamichel-2023-renyi-order-three-equality/`, `D5/S3/Quantum/Information/RenyiInformationCombiningOrderThree.result`, release `eacfac41fe16`). Furthermore, the order-$\alpha = 1/3$ Petz Rényi variable-node equality in Part (2) follows directly from Part (1) via the channel duality of Hirche–Guan–Tomamichel (`arXiv:2305.02589`, 2023, Sec. II–V) pairing $\widetilde{H}_\alpha^\downarrow(W_1 \boxast W_2)$ with $\widebar{H}_{1/\alpha}^\uparrow(W_1^\perp \varoast W_2^\perp)$. We therefore do **not** claim priority for Theorem 6; we include our independent four-line matrix-algebra proof of Part (1) and a direct matrix-cube proof of Part (2) (avoiding the Stinespring dilation step) for completeness and self-contained verification.

Recall for uniform binary CQ states (measured in base-$2$ bits):
$$\widetilde{H}_\alpha^\downarrow(X \mid B) := \frac{1}{1 - \alpha}\log_2 Q_\alpha(W), \qquad Q_\alpha(W) := 2^{-\alpha}\!\left[\operatorname{Tr}\!\left(\left(\bar{\rho}^{\frac{1-\alpha}{2\alpha}} \rho_0 \bar{\rho}^{\frac{1-\alpha}{2\alpha}}\right)^\alpha\right) + \operatorname{Tr}\!\left(\left(\bar{\rho}^{\frac{1-\alpha}{2\alpha}} \rho_1 \bar{\rho}^{\frac{1-\alpha}{2\alpha}}\right)^\alpha\right)\right],$$
$$\widebar{H}_\alpha^\uparrow(X \mid B) := \frac{\alpha}{1 - \alpha}\log_2 \operatorname{Tr}\!\left[\left(2^{-\alpha}(\rho_0^\alpha + \rho_1^\alpha)\right)^{1/\alpha}\right].$$

> **Theorem 6.** For every pair of finite dimensions $d_1, d_2 \ge 1$ and arbitrary (possibly noncommuting, rank-deficient) density matrices $\rho_0^{(i)}, \rho_1^{(i)} \in \mathcal{D}(\mathbb{C}^{d_i})$:
> 1. *(Exact order-3 sandwiched Rényi check-node identity)*
>    $$\widetilde{H}_3^\downarrow(X_1 \oplus X_2 \mid B_1 B_2) = -\frac{1}{2}\log_2\!\left[\frac{1}{4} + \frac{1}{12}\left(4 \cdot 2^{-2\widetilde{H}_3^\downarrow(X_1 \mid B_1)} - 1\right)\left(4 \cdot 2^{-2\widetilde{H}_3^\downarrow(X_2 \mid B_2)} - 1\right)\right].$$
> 2. *(Exact order-$1/3$ Petz Rényi variable-node identity)*
>    $$\widebar{H}_{1/3}^\uparrow(X_2 \mid X_1 \oplus X_2, B_1 B_2) = \frac{1}{2}\log_2\!\left[1 + \frac{1}{3}\left(2^{2\widebar{H}_{1/3}^\uparrow(X_1 \mid B_1)} - 1\right)\left(2^{2\widebar{H}_{1/3}^\uparrow(X_2 \mid B_2)} - 1\right)\right].$$
> Both identities coincide identically with $\mathrm{BEC}(\epsilon_1) \boxast \mathrm{BEC}(\epsilon_2)$ and $\mathrm{BEC}(\epsilon_1) \varoast \mathrm{BEC}(\epsilon_2)$.

### Proof of Theorem 6

**(1) $\alpha = 3$.** Restricting to $\operatorname{supp}(\bar{\rho})$ where $\bar{\rho} \succ 0$, we have $\frac{1-3}{2\cdot 3} = -\frac{1}{3}$. Set $A := \bar{\rho}^{1/3}$ and $B := \bar{\rho}^{-1/3}\Delta\bar{\rho}^{-1/3}$, so that $\bar{\rho}^{-1/3}\rho_0\bar{\rho}^{-1/3} = A + B$ and $\bar{\rho}^{-1/3}\rho_1\bar{\rho}^{-1/3} = A - B$. Expanding the cubes and using cyclicity of trace:
$$\operatorname{Tr}\!\left((A + B)^3 + (A - B)^3\right) = 2\operatorname{Tr}(A^3) + 2\operatorname{Tr}(AB^2 + BAB + B^2 A) = 2\operatorname{Tr}(\bar{\rho}) + 6\operatorname{Tr}(A B^2) = 2 + 6\operatorname{Tr}\!\left(\Delta \bar{\rho}^{-2/3} \Delta \bar{\rho}^{-1/3}\right).$$
Hence $Q_3(W) = \frac{1}{4} + \frac{3}{4} T_3(W)$ where $T_3(W) := \operatorname{Tr}(\Delta \bar{\rho}^{-2/3} \Delta \bar{\rho}^{-1/3}) = \frac{4 Q_3(W) - 1}{3} = \frac{4 \cdot 2^{-2\widetilde{H}_3^\downarrow(W)} - 1}{3}$. Under check-node combining, $(\bar{\sigma}, \Delta_{12}) = (\bar{\rho}_1 \otimes \bar{\rho}_2, \Delta_1 \otimes \Delta_2)$, so
$$T_3(W_1 \boxast W_2) = \operatorname{Tr}\!\left((\Delta_1 \otimes \Delta_2)(\bar{\rho}_1 \otimes \bar{\rho}_2)^{-2/3}(\Delta_1 \otimes \Delta_2)(\bar{\rho}_1 \otimes \bar{\rho}_2)^{-1/3}\right) = T_3(W_1)\, T_3(W_2).$$
Substituting $Q_3(W_1 \boxast W_2) = \frac{1}{4} + \frac{3}{4} T_3(W_1) T_3(W_2)$ into $\widetilde{H}_3^\downarrow = -\frac{1}{2}\log_2 Q_3$ yields (1).

**(2) $\alpha = 1/3$.** Set $U_i := (\rho_0^{(i)})^{1/3}$ and $V_i := (\rho_1^{(i)})^{1/3}$. Then $\widebar{H}_{1/3}^\uparrow(W_i) = \frac{1}{2}\log_2 R_{1/3}(W_i)$ where
$$R_{1/3}(W_i) := \frac{1}{2}\operatorname{Tr}\!\left((U_i + V_i)^3\right) = \frac{1}{2}\Big[\operatorname{Tr}(U_i^3) + \operatorname{Tr}(V_i^3) + 3\operatorname{Tr}(U_i^2 V_i) + 3\operatorname{Tr}(U_i V_i^2)\Big] = 1 + \frac{3}{2} S_i,$$
with $S_i := \operatorname{Tr}(U_i^2 V_i + U_i V_i^2) = \frac{2}{3}(2^{2\widebar{H}_{1/3}^\uparrow(W_i)} - 1)$. For the variable node $W_1 \varoast W_2$, conditioning on $Z = 0$ pairs $(\rho_0^{(1)}\otimes\rho_0^{(2)}, \rho_1^{(1)}\otimes\rho_1^{(2)})$ while $Z = 1$ pairs $(\rho_1^{(1)}\otimes\rho_0^{(2)}, \rho_0^{(1)}\otimes\rho_1^{(2)})$, each with weight $\frac{1}{2}$:
$$R_{1/3}(W_1 \varoast W_2) = \frac{1}{4}\operatorname{Tr}\!\left((U_1 \otimes U_2 + V_1 \otimes V_2)^3\right) + \frac{1}{4}\operatorname{Tr}\!\left((V_1 \otimes U_2 + U_1 \otimes V_2)^3\right).$$
Expanding both cubes via cyclicity of trace:
- $\operatorname{Tr}\!\left((U_1 \otimes U_2 + V_1 \otimes V_2)^3\right) = 2 + 3\big[\operatorname{Tr}(U_1^2 V_1)\operatorname{Tr}(U_2^2 V_2) + \operatorname{Tr}(U_1 V_1^2)\operatorname{Tr}(U_2 V_2^2)\big]$,
- $\operatorname{Tr}\!\left((V_1 \otimes U_2 + U_1 \otimes V_2)^3\right) = 2 + 3\big[\operatorname{Tr}(V_1^2 U_1)\operatorname{Tr}(U_2^2 V_2) + \operatorname{Tr}(V_1 U_1^2)\operatorname{Tr}(U_2 V_2^2)\big]$.
Adding and dividing by $4$ factorizes the cross terms cleanly:
$$R_{1/3}(W_1 \varoast W_2) = 1 + \frac{3}{4} S_1 S_2 = 1 + \frac{1}{3}\left(2^{2\widebar{H}_{1/3}^\uparrow(W_1)} - 1\right)\left(2^{2\widebar{H}_{1/3}^\uparrow(W_2)} - 1\right).$$
Taking $\frac{1}{2}\log_2$ yields (2). $\blacksquare$

---

## 7. Theorem 7: Structural Reductions, Exact Obstruction to Henry's Dirichlet Method at $d \ge 3$, Near-BEC Perturbation Analysis, and Adversarial GPU Evidence

### 7.1 Exact Obstruction to Higher-Dimensional Dirichlet Schur-Convexity

Henry (`doi:10.5281/zenodo.23925454`, Nov. 2026) established Conjecture VII.2 for `(rank-one-block) x (qubit)` ensembles via the Dirichlet simplex representation of $M_{2m}$. Indeed, by the change of variables $\tau_k = \lambda_{i_k} t_k$ in the Laplace expansion of $(sI + A_1 \otimes A_2)^{-1}$, one obtains for **arbitrary** finite dimensions $d_1, d_2 \ge 1$ the exact factorization
$$M_{2m}(A_1 \otimes A_2, X_1 \otimes X_2) = \mathbb{E}_{u \sim \mathrm{Dir}(1^{2m})}\!\left[\Psi_{2m}(A_1, X_1; u)\, \Phi_{2m}(A_2, X_2; u)\right],$$
where, in the eigenbases $A_1 = \operatorname{diag}(\lambda_i)$ and $A_2 = \operatorname{diag}(\mu_j)$,
$$\Phi_{2m}(A_2, X_2; u) := \sum_{j_1, \dots, j_{2m}} \frac{(X_2)_{j_1 j_2}\cdots (X_2)_{j_{2m} j_1}}{\left(\sum_{k=1}^{2m} u_k \mu_{j_k}\right)^{2m-1}}, \qquad \Psi_{2m}(A_1, X_1; u) := \sum_{i_1, \dots, i_{2m}} \frac{(X_1)_{i_1 i_2}\cdots (X_1)_{i_{2m} i_1}}{\left(\prod_{k=1}^{2m}\lambda_{i_k}\right)\left(\sum_{k=1}^{2m} u_k / \lambda_{i_k}\right)}.$$
Let $\overline{\Phi}_{2m}(A, X; u) := \frac{1}{(2m)!} \sum_{\pi \in S_{2m}} \Phi_{2m}(A, X; u_\pi)$ be the symmetrized kernel. Henry's key analytic ingredient is that $u \mapsto \overline{\Phi}_{2m}(\bar{\rho}, \Delta; u)$ is Schur-convex on $\Delta_{2m-1}$ for qubits ($d = 2$) with traceless $\Delta$.

> **Proposition 7.1 (Exact Rational Obstruction at $d = 3$).** The symmetrized Dirichlet kernel $\overline{\Phi}_4(\bar{\rho}, \Delta; u)$ **fails Schur-convexity—and even fails nonnegativity—for valid full-rank physical qutrit ($d = 3$) binary CQ ensembles**. Explicitly, let
> $$\bar{\rho} = \operatorname{diag}\!\left(\frac{1}{250},\, \frac{57}{125},\, \frac{27}{50}\right), \qquad \Delta = \begin{pmatrix} -\frac{1}{500} & -\frac{3}{500} & \frac{1}{40} \\[4pt] -\frac{3}{500} & -\frac{17}{50} & -\frac{2}{25} \\[4pt] \frac{1}{40} & -\frac{2}{25} & \frac{171}{500} \end{pmatrix}.$$
> Then $\operatorname{Tr}\bar{\rho} = 1$, $\operatorname{Tr}\Delta = 0$, and both $\rho_0 = \bar{\rho} + \Delta$ and $\rho_1 = \bar{\rho} - \Delta$ are strictly positive definite (certified via Sylvester's criterion in exact rational arithmetic; $\lambda_{\min}(\rho_0) \approx 1.161 \times 10^{-3} > 0$, $\lambda_{\min}(\rho_1) \approx 2.458 \times 10^{-3} > 0$). For the strictly interior majorization pair
> $$u_{\mathrm{maj}} = \left(\frac{1}{1000},\, \frac{11}{20},\, \frac{1}{1000},\, \frac{112}{250}\right) \succ \left(\frac{551}{2000},\, \frac{551}{2000},\, \frac{1}{1000},\, \frac{112}{250}\right) = u_{\mathrm{min}},$$
> exact rational evaluation yields
> $$\overline{\Phi}_4(\bar{\rho}, \Delta; u_{\mathrm{maj}}) \approx -0.861155 < 0 < +0.288090 \approx \overline{\Phi}_4(\bar{\rho}, \Delta; u_{\mathrm{min}}).$$

Moreover, numerical tests show that $\overline{\Psi}_4$ fails Schur-convexity even for physical qubits ($d = 2$) and permutation alignment $\frac{1}{24}\sum_\pi \Psi_4(u_\pi)\Phi_4(u_\pi) \ge \overline{\Psi}_4(u)\overline{\Phi}_4(u)$ fails in $d = 3$. This rigorously pinpoints why a general proof of Conjecture VII.2 must operate on the **manifestly nonnegative single-parameter resolvent $s$-integral** rather than splitting into $2m$ Dirichlet coordinates.

### 7.2 Exact Structural Reduction of the Full Unrestricted Conjecture

By Theorem 1(1)–(2) and Chebyshev's sum inequality, **the full unrestricted Hirche–Reeb Conjecture VII.2 follows immediately from**:

> **Conjecture 7.2 (Universal Resolvent-Moment Supermultiplicativity, UMI).** For all $d_1, d_2 \ge 1$, $A \succ 0, B \succ 0$, Hermitian $X, Y$, and all $p > 1$ (in particular all even integers $p = 2m \ge 2$),
> $$M_p(A \otimes B, X \otimes Y) \ge M_p(A, X)\, M_p(B, Y), \qquad M_p(A, X) := (p - 1)\int_0^\infty \left\|(sI + A)^{-1/2} X (sI + A)^{-1/2}\right\|_p^p ds.$$

We proved UMI at $p = 2$ (Theorem 2; see also Henry Nov. 2026, Prop. 2.2), and `submission/verify.py` reproduces deterministic checks of $M_{2m}(A\otimes B, X\otimes Y) \ge M_{2m}(A, X) M_{2m}(B, Y)$ at $m = 2, 3$ across noncommuting Hermitian test pairs up to $d = (3, 3)$ with zero violations (broader exploratory tests logged in `log.md` during the initial session—whose exploratory scripts are not archived in this repository—also observed zero violations in the tested samples). Remarkably, the same structure motivates power-weighted moments $M_{p,\alpha}(A, X) := \frac{1}{B(\alpha, p-\alpha)}\int_0^\infty s^{\alpha-1}\|(sI+A)^{-1/2} X (sI+A)^{-1/2}\|_p^p ds$ for $\alpha \in (0, p)$, which via Mellin inversion motivates the stronger pointwise convolution inequality at $s = 1$:

> **Proposition 7.3 (Level-3 Mellin-Convolution Reduction & Proof at $p = \infty$).** Define for $t > 0$:
> $$M_L(t) := (1 + t^{-1})(tI + A \otimes B), \qquad M_R(t) := (tI + A) \otimes (t^{-1}I + B),$$
> $$L(t) := M_L(t)^{-1/2}(X \otimes Y)M_L(t)^{-1/2}, \qquad R(t) := M_R(t)^{-1/2}(X \otimes Y)M_R(t)^{-1/2}.$$
> 1. *(Exact operator identity)* For every real $p > 0$, $\int_0^\infty M_L(t)^{-p} \frac{dt}{t} = \int_0^\infty M_R(t)^{-p} \frac{dt}{t}$ (in particular $\int_0^\infty M_L(t)^{-1}\frac{dt}{t} = \int_0^\infty M_R(t)^{-1}\frac{dt}{t} = \frac{\ln(A \otimes B)}{A \otimes B - I}$), because in the eigenbasis $|i, a\rangle$ of $A \otimes B$, $M_R(t)_{ia} = M_L(\mu_a t)_{ia}$ is a multiplicative time-shift by $\mu_a$.
> 2. *(Implication)* If $\int_0^\infty \|L(t)\|_p^p \frac{dt}{t} \ge \int_0^\infty \|R(t)\|_p^p \frac{dt}{t}$ holds for all $A, B \succ 0$ and Hermitian $X, Y$, then replacing $B \mapsto B/s$, multiplying by $s^{\alpha-1}$, and integrating over $s \in (0, \infty)$ proves $M_{p,\alpha}(A \otimes B, X \otimes Y) \ge M_{p,\alpha}(A, X) M_{p,\alpha}(B, Y)$ for every $\alpha \in (0, p)$ (hence UMI at $\alpha = 1$, hence Conjecture VII.2!).
> 3. *(Exact proof at $p = \infty$)* For every $A, B \succ 0$ and Hermitian $X, Y$,
>    $$\sup_{t > 0} \|L(t)\|_\infty \ge \sup_{t > 0} \|R(t)\|_\infty.$$
>    *Proof:* For Hermitian $H$ and $M \succ 0$, $\|M^{-1/2} H M^{-1/2}\|_\infty = \sup_{\|v\|=1} \frac{|\langle v|H|v\rangle|}{\langle v|M|v\rangle}$. Optimizing over $t > 0$ by AM–GM gives $\inf_{t>0}(1+t^{-1})(t+c) = (1+\sqrt{c})^2$ and $\inf_{t>0}(t+a)(t^{-1}+b) = (1+\sqrt{ab})^2$, hence
>    $$\sup_{t>0}\|R(t)\|_\infty = \sup_{\|u\|=\|w\|=1} \frac{|\langle u \otimes w | X \otimes Y | u \otimes w\rangle|}{\big(1 + \sqrt{\langle u \otimes w | A \otimes B | u \otimes w\rangle}\big)^2} \le \sup_{\|v\|=1} \frac{|\langle v | X \otimes Y | v\rangle|}{\big(1 + \sqrt{\langle v | A \otimes B | v\rangle}\big)^2} = \sup_{t>0}\|L(t)\|_\infty. \quad \blacksquare$$

Reproducible checks of $\int_0^\infty \|L(t)\|_p^p \frac{dt}{t} \ge \int_0^\infty \|R(t)\|_p^p \frac{dt}{t}$ at $p = 2, 4$ on deterministic noncommuting $(2, 2)$ and $(2, 3)$ pairs are included in `submission/verify.py` (zero violations in the tested sample).

### 7.3 Exact Near-BEC Coherence Perturbation Formula & Reproducible Numerical Scope

Consider the noncommuting signal-erasure coherence deformation of $\mathrm{BEC}(\epsilon)$ in $\mathbb{C}^3$ with $\epsilon \in (0, 1)$, $b_0, b_1 \in \mathbb{C}$, and $|\eta|$ small enough that $\rho_0(\eta), \rho_1(\eta) \succeq 0$ (i.e., $|\eta|\max(|b_0|, |b_1|) \le \sqrt{\epsilon(1-\epsilon)}$):
$$\rho_0(\eta) = \begin{pmatrix} 1-\epsilon & 0 & \eta b_0 \\ 0 & 0 & 0 \\ \eta b_0^* & 0 & \epsilon \end{pmatrix}, \qquad \rho_1(\eta) = \begin{pmatrix} 0 & 0 & 0 \\ 0 & 1-\epsilon & \eta b_1 \\ 0 & \eta b_1^* & \epsilon \end{pmatrix}.$$
**Signal rank.** Direct determinant evaluation gives $\det(2\Delta(\eta)) = (1 - \epsilon)\eta^2(|b_0|^2 - |b_1|^2)$. Thus, for $\eta \ne 0$ and $\epsilon \in (0, 1)$:
- When $|b_0| \ne |b_1|$, $\operatorname{rank}(\Delta(\eta)) = 3$ (a full-rank noncommuting qutrit signal).
- When $|b_0| = |b_1| > 0$ (such as $b_0 = b_1 = 1$), $\det(\Delta(\eta)) = 0$ and $\operatorname{rank}(\Delta(\eta)) = 2$ (still outside rank-one-block and qubit classes, since $\Delta(\eta)$ couples the $2\times 2$ signal subspace to the erasure level $|2\rangle$ irreducibly).

**Exact $O(\eta^2)$ Holevo shift and exact $O(\eta^4)$ bilinear coherence dependence.** By diagonal unitary gauge freedom $U = \operatorname{diag}(e^{-i\arg b_0}, e^{-i\arg b_1}, 1)$, all eigenvalues of $\rho_0(\eta), \rho_1(\eta), \bar{\rho}(\eta)$ depend only on $|b_0|^2$ and $|b_1|^2$. Second-order eigenvalue perturbation on the $2 \times 2$ nonzero blocks gives
$$I(W(\eta)) = (1 - \epsilon) + \alpha(\epsilon)\big(|b_0|^2 + |b_1|^2\big)\,\eta^2 + O(\eta^4), \qquad \alpha(\epsilon) := \frac{1}{2 \ln 2} \left(\frac{1}{L(1 - \epsilon, \epsilon)} - \frac{1}{2 L(\frac{1-\epsilon}{2}, \epsilon)}\right),$$
where $L(p, q) = \frac{p-q}{\ln(p/q)}$ is the logarithmic mean ($L(p,p) = p$).

Now pair two deformed channels $W_1(\eta)$ (parameters $\epsilon_1, b_{0,1}, b_{1,1}$) and $W_2(\eta)$ (parameters $\epsilon_2, b_{0,2}, b_{1,2}$). Let $G(\eta) := I(W_1(\eta) \boxast W_2(\eta)) - I(W_1(\eta)) I(W_2(\eta))$.
1. Because every nonzero eigenvalue of $\bar{\rho}_i, \rho_x^{(i)}, \sigma_z$ is strictly positive at $\eta = 0$, $G$ is real-analytic in the four squared moduli $(|b_{0,1}|^2, |b_{1,1}|^2, |b_{0,2}|^2, |b_{1,2}|^2)$ near the origin (by diagonal unitary gauge invariance).
2. Whenever $b_{0,1} = b_{1,1} = 0$ or $b_{0,2} = b_{1,2} = 0$, one factor is a classical $\mathrm{BEC}(\epsilon_i)$, for which $I(W_1 \boxast W_2) = I(W_1) I(W_2)$ holds identically to all orders in $\eta$. Hence every term in the Taylor expansion of $G$ vanishes unless it contains at least one factor from $\{|b_{0,1}|^2, |b_{1,1}|^2\}$ and at least one from $\{|b_{0,2}|^2, |b_{1,2}|^2\}$; in particular, the expansion starts at $O(\eta^4)$ as a bilinear form $\eta^4 \sum_{x,y \in \{0,1\}} K_{xy}(\epsilon_1, \epsilon_2)|b_{x,1}|^2 |b_{y,2}|^2 + O(\eta^6)$.
3. Swapping the input bit $0 \leftrightarrow 1$ together with $|0\rangle \leftrightarrow |1\rangle$ on channel $1$ swaps $b_{0,1} \leftrightarrow b_{1,1}$ while preserving $I(W_1)$ and swapping $\sigma_0 \leftrightarrow \sigma_1$ (hence preserving $I(W_1 \boxast W_2)$), and identically on channel $2$. Therefore $K_{00} = K_{10} = K_{01} = K_{11} =: K(\epsilon_1, \epsilon_2)$, proving the exact coherence factorization
   $$I(W_1(\eta) \boxast W_2(\eta)) - I(W_1(\eta)) I(W_2(\eta)) = K(\epsilon_1, \epsilon_2)\,\big(|b_{0,1}|^2 + |b_{1,1}|^2\big)\big(|b_{0,2}|^2 + |b_{1,2}|^2\big)\,\eta^4 + O(\eta^6).$$
4. Evaluating the exact bilinear coefficient at $(b_{0,1}, b_{1,1}, b_{0,2}, b_{1,2}) = (1, 0, 1, 0)$ (so $S(\bar{\rho}_1 \otimes \bar{\rho}_2) = S(\bar{\rho}_1) + S(\bar{\rho}_2)$ contributes zero cross-term, while $\sigma_0$ reduces to a $4\times 4$ active block $D_0 + \eta_1 V_1 + \eta_2 V_2 + \eta_1\eta_2 W$ on $\{|00\rangle, |02\rangle, |20\rangle, |22\rangle\}$ and $\sigma_1$ reduces to a $3\times 3$ star block on $\{|02\rangle, |20\rangle, |22\rangle\}$) via the resolvent expansion $\operatorname{Tr}(M \ln M) = \operatorname{Tr}(D\ln D) + \sum_{k\ge 2}\frac{(-1)^k}{k}\int_0^\infty \operatorname{Tr}((R_s A)^k)\,ds$ yields the explicit closed integral formula
   $$K(\epsilon_1, \epsilon_2) = \frac{1}{2\ln 2}\int_0^\infty \left[\frac{1}{2}\operatorname{Tr}(R W R W) - 2\operatorname{Tr}(R V_1 R V_2 R W) + \operatorname{Tr}(R V_1 R V_1 R V_2 R V_2) + \frac{1}{2}\operatorname{Tr}(R V_1 R V_2 R V_1 R V_2) + \frac{\epsilon_1^2 \epsilon_2^2}{16} r_1 r_2 r_3^2\right] ds - \alpha(\epsilon_1)\alpha(\epsilon_2),$$
   where $p_i = 1-\epsilon_i$, $q_i = \epsilon_i$, $R = \operatorname{diag}(r_0, r_1, r_2, r_3)$ with $r_k = (s + d_k)^{-1}$ and $(d_0, d_1, d_2, d_3) = (\frac{p_1 p_2}{2}, \frac{p_1 q_2}{2}, \frac{q_1 p_2}{2}, q_1 q_2)$, and the nonzero symmetric entries are $(V_1)_{02} = \frac{p_2}{2}$, $(V_1)_{13} = \frac{q_2}{2}$, $(V_2)_{01} = \frac{p_1}{2}$, $(V_2)_{23} = \frac{q_1}{2}$, $(W)_{03} = (W)_{12} = \frac{1}{2}$.

**Scope of positivity observation.** While we do not supply an analytic sign proof of $K(\epsilon_1, \epsilon_2) > 0$ for all $(\epsilon_1, \epsilon_2) \in (0, 1)^2$, `submission/verify.py` verifies both the exact coherence factorization (comparing rank-2 symmetric $b=(1,1,1,1)$ against rank-3 asymmetric $b=(1, 1/2, 1, 0)$ and $b=(1, 0, 1, 0)$, all matching $K(0.3, 0.5) \approx +0.04929921$) and strict positivity $K(\epsilon_1, \epsilon_2) > 0$ numerically across the $7 \times 7$ parameter grid $\{0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9\}^2$ (minimum grid value $K(0.05, 0.05) \approx +9.485 \times 10^{-3} > 0$).

**Qualification of exploratory numerical evidence.** During initial research (summarized in `log.md`), exploratory float64 GPU gradient-ascent runs up to $d = (6, 6)$ and exploratory higher-moment tests observed no violations of Conjecture VII.2 or UMI in the tested samples; because those exploratory GPU scripts are not archived in this repository, we treat them strictly as unreproduced exploratory observations limited to the tested samples and rely exclusively on our analytic proofs (Theorems 1–6, Propositions 7.1 & 7.3, and the exact coherence factorization above) together with the self-contained deterministic checks reproduced by `submission/verify.py`. The unrestricted conjecture in the uncovered regime remains open.

---

## 8. Primary Sources Opened and Verified

1. C. Hirche and D. Reeb, *Bounds on Information Combining With Quantum Side Information*, IEEE Trans. Inf. Theory 64(7), 4739–4757 (2018), `arXiv:1706.09752v2` (`https://arxiv.org/abs/1706.09752`, `https://doi.org/10.1109/TIT.2018.2842180`).
2. J. Briët and P. Harremoës, *Properties of Classical and Quantum Jensen-Shannon Divergence*, Phys. Rev. A 79, 052311 (2009), `arXiv:0806.4472` (`https://arxiv.org/abs/0806.4472`, `https://doi.org/10.1103/PhysRevA.79.052311`), Theorem 14.
3. Y. Liu, *Quantum State Testing Beyond the Polarizing Regime and Quantum Triangular Discrimination*, Comput. Complex. 34 (2025), `arXiv:2303.01952` (`https://arxiv.org/abs/2303.01952`), Section 2.2.
4. C. Hirche, *Rényi Bounds on Information Combining*, IEEE ISIT 2020, pp. 2297–2302, `arXiv:2004.14408v1` (`https://arxiv.org/abs/2004.14408`).
5. C. Hirche, X. Guan, and M. Tomamichel, *Chain Rules for Rényi Information Combining*, IEEE ISIT 2023, pp. 204–209, `arXiv:2305.02589v1` (`https://arxiv.org/abs/2305.02589`).
6. trureturing Problem Dossier, *Order-three Rényi information-combining equality*, `D5/S3/Quantum/Information/RenyiInformationCombiningOrderThree.result` (release `eacfac41fe16`), `https://www.trureturing.org/research/hirche-guan-tomamichel-2023-renyi-order-three-equality/`.
7. C. Hirche, *Rényi partial orders for BISO channels*, `arXiv:2508.19951v1` (`https://arxiv.org/abs/2508.19951`).
8. K. Henry, *A Sharp Quantum Information-Combining Bound for Rank-One-Block and Qubit Side Information*, Zenodo preprint (Nov. 4, 2026), `doi:10.5281/zenodo.23925454` (metadata and full abstract verified via DataCite API `https://api.datacite.org/dois/10.5281/zenodo.23925454`; Eqs. (29)–(33) and Prop. 2.2 credited for the resolvent-moment sandwich and $M_2$ tensor inequality).
9. OpenRSI-Foundation/physics-commons Issue `#3561` (accepted as `PC-90437`) and proposer calibration script `verify.py` (`https://github.com/QingyunQian/OpenProblemHunter/tree/35ad7a6e1860c4c69c4143529eefa64ba904f279/proposals/quantum-erasure-upper-bound-information-combining`).
