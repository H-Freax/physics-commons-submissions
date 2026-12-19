# Independent Mathematical Audit of `arXiv:2607.27449v4` (Theorem 4) Resolving PC-6350

## 1. Executive Summary & Status Assessment

**Physics Commons problem:** `PC-6350` (`PC-006350`) — *Exact onset of positive quantum capacity for a bosonic thermal attenuator* (`https://openrsi.foundation/openrsi-physics/#commons/p/PC-6350`).

**Problem statement:** For each finite bath occupation $\nu > 0$, determine the exact critical transmissivity
$$\eta_0(\nu) := \inf\{\eta \in [0, 1] : Q(\Phi_{\eta,\nu}) > 0\},$$
where $\Phi_{\eta,\nu}$ is the single-mode bosonic thermal attenuator mixing the signal mode on a beam splitter of transmissivity $\eta$ with a thermal mode of mean photon number $\nu$, and $Q(\Phi_{\eta,\nu})$ is its unassisted, energy-unconstrained quantum capacity.

**Audit finding:** **PC-6350 is completely and rigorously resolved** by **Theorem 4** of the v4 revision of a preprint already listed in PC-6350's own source list:

> F. A. Mele, G. Catalano, M. Fanizza, V. Giovannetti, and L. Lami,
> *Bosonic Quantum Communication beyond the Thermal Threshold*,
> `arXiv:2607.27449v4`, revised **16 December 2026** (09:39:46 UTC), 48 pp.

Specifically, Theorem 4 (p. 3, Eq. (16)) and its complete proof in Supplemental Material Section III.1 (pp. 28–31, Eqs. (S103)–(S129), Lemma S9 and Lemma S10) prove that for every $\nu \ge 0$,
$$Q(\Phi_{\eta,\nu}) > 0 \iff I_{\mathrm{c}}(\Phi_{\eta,\nu}) > 0 \iff \eta > \eta_{\rm AD}(\nu) := \frac{2\nu + 1}{2\nu + 2} = \frac{\nu + \tfrac{1}{2}}{\nu + 1},$$
establishing the exact critical transmissivity
$$\eta_0(\nu) = \frac{2\nu + 1}{2\nu + 2} \qquad \text{for all } \nu \ge 0.$$
More generally, Eq. (S128) (p. 31) proves that any single-mode bosonic Gaussian channel $\mathcal{N}$ has positive quantum capacity (and positive single-letter coherent information) if and only if it is not antidegradable ($\det X > \sqrt{\det Y}$).

**Why PC-6350's status is currently out of date:**
- PC-6350 was checked on **2026-12-05** (and its secondary reference, QIQCOP Zoo `op_2beed65d248be57a`, was last edited on **2026-11-23**).
- The version history of `arXiv:2607.27449` on arXiv is:
  - `v1` (29 Jul 2026, 20:30:47 UTC): certified Fock-comb lower bounds at $\nu=1$ down to $\eta = 0.7841 < \eta_{\rm G}(1) = 0.8$; did not determine $\eta_0(\nu)$.
  - `v2` (19 Nov 2026, 04:37:36 UTC): added Gaussian additivity/superadditivity, non-Gaussian advantage beyond $\eta_{\rm G}(\nu)$ at every $\nu > 0$, and weak-loss expansion; did not reach $\eta_{\rm AD}(\nu)$.
  - `v3` (14 Dec 2026, 17:57:13 UTC): added exact quantum capacity at low noise (Theorems 1–2).
  - **`v4` (16 Dec 2026, 09:39:46 UTC)**: added Theorem 4 and Supplemental Material Section III.1 proving $Q(\mathcal{N}) > 0 \iff \mathcal{N}$ is not antidegradable.
- Consequently, PC-6350's status should be updated from `partially_resolved` to `solved` (with `recently_solved: true`), citing `arXiv:2607.27449v4` (16 Dec 2026).

---

## 2. Exact Locator Map in `arXiv:2607.27449v4` (48-page PDF)

*Numbering note:* In the compiled v4 PDF/HTML of `arXiv:2607.27449v4`, Supplemental Material theorems, propositions, lemmas, and corollaries share a single counter `S1, S2, ...`, so the two key lemmas of Section III.1 (`\label{quadrature_bound_lemma}` and `\label{real_scales_lemma}`) are numbered **Lemma S9** and **Lemma S10** (they are the 6th and 7th lemma/theorem environments if one counts only `theorem`/`lemma` blocks without propositions/corollaries). All locators below match the compiled 48-page v4 PDF and LaTeX source verbatim.

| Component | Exact Locator in `arXiv:2607.27449v4` | LaTeX Label | Audit Status |
|---|---|---|---|
| Channel definition $\Phi_{\eta,\nu}$ | Main text, p. 1, Eq. (3) | `channel` | Verified |
| Thermal & antidegradability thresholds $\eta_{\rm G}(\nu), \eta_{\rm AD}(\nu)$ | Main text, p. 1, Eqs. (4)–(6) | `thermal_input_lower_bound`, `gaussian_threshold`, `antidegradability_threshold` | Verified |
| **Theorem 4** (main positivity theorem) | Main text, p. 3, Eqs. (16)–(18) | `analytic_thm`, `thermal_positive_exact`, `thermal_advantage`, `homodyne_balance` | Verified (airtight) |
| CP condition & symplectic normal form | SM Sec. I.1, p. 10, Eqs. (S3)–(S4) | `gaussian_one_mode_cp`, `gaussian_normalising_matrices` | Verified |
| Reduction to two noisy quadratures | SM Sec. III.1, p. 28, Eqs. (S103)–(S105) | `two_extension_condition`, `quadrature_rescaling`, `quadrature_laws` | Verified |
| Half-line encoding & entropic uncertainty | SM Sec. III.1, p. 28, Eqs. (S106)–(S109) | `half_line_states`, `two_bit_purification`, `quadrature_uncertainty`, `dephasing_proof` | Verified |
| Weighted Fourier definitions | SM Sec. III.1, p. 29, Eq. (S110) | `weighted_norm` | Verified |
| **Lemma S9** (quadratic coherent-info bound) | SM Sec. III.1, p. 29, Eqs. (S111)–(S119) | `quadrature_bound_lemma`, `quadratic_lower_bound` | Verified (airtight) |
| **Lemma S10** (simultaneous real-dilation approx.) | SM Sec. III.1, pp. 29–30, Eqs. (S120)–(S125) | `real_scales_lemma`, `simultaneous_approximation`, `orthogonality_function` | Verified (airtight) |
| Conclusion, finite energy, coding theorem & threshold | SM Sec. III.1, pp. 30–31, Eqs. (S126)–(S129) | `strict_positive_limit`, `one_mode_positive_exact` | Verified (airtight) |

---

## 3. Step-by-Step Independent Mathematical Audit

### Step 3.1. Conventions, Complete Positivity, and Antidegradability Equivalence (p. 1, p. 10, p. 28)

1. **Quadrature conventions (p. 28):** Canonical operators satisfy $[\hat{q}, \hat{p}] = i$, with covariance matrix $V_{jk} = \langle\{\Delta \hat{R}_j, \Delta \hat{R}_k\}\rangle$ for $\hat{\mathbf{R}} = (\hat{q}, \hat{p})^{\mathsf T}$. In these units the vacuum has covariance matrix $I_2$ and quadrature variances $\operatorname{Var}(\hat{q}) = \operatorname{Var}(\hat{p}) = 1/2$.
2. **Thermal attenuator action (p. 1, Eq. (3)):** $\hat{b} = \sqrt{\eta}\,\hat{a} + \sqrt{1-\eta}\,\hat{e}$ with $\operatorname{Tr}[\hat{e}^\dagger \hat{e}\,\tau_\nu] = \nu$ induces the Gaussian covariance action $V \mapsto X V X^{\mathsf T} + Y$ with
   $$X = \sqrt{\eta}\, I_2, \qquad Y = (1-\eta)(2\nu+1)\, I_2, \qquad \gamma := \det X = \eta, \qquad c := \sqrt{\det Y} = (1-\eta)(2\nu+1).$$
   The quadrature variance of $\tau_\nu$ is $\nu + 1/2 = (2\nu+1)/2$, matching $Y = (1-\eta)(2\nu+1) I_2$ under $V_{jj} = 2\operatorname{Var}(\hat{R}_j)$.
3. **Complete positivity (SM Sec. I.1, p. 10, Eq. (S3)):** For a single-mode Gaussian channel $V \mapsto X V X^{\mathsf T} + Y$, the CP condition $Y + i\Omega - i X\Omega X^{\mathsf T} \ge 0$ reduces (using $X\Omega X^{\mathsf T} = (\det X)\Omega$ in two dimensions) to $Y \ge 0$ and $\det Y \ge (1 - \det X)^2$, i.e., $c \ge |1 - \gamma|$.
4. **Antidegradability criterion (p. 28, Eq. (S103)):** A channel is antidegradable iff it is 2-extendible (admits a broadcast extension with two identical marginals equal to the channel). We cross-checked the cited reference Lami, Khatri, Adesso, and Wilde, *Phys. Rev. Lett.* **123**, 050501 (2019) (`arXiv:1904.02692`, `\label{eq:single-mode-k-ext-condition}`, Eq. (11) in the published PRL): a single-mode Gaussian channel is $k$-extendible iff
   $$\sqrt{\det Y} \ge 1 - \frac{1}{k} + \left|\det X - \frac{1}{k}\right|.$$
   Setting $k = 2$ gives $c \ge \tfrac{1}{2} + |\gamma - \tfrac{1}{2}| = \max\{\gamma, 1 - \gamma\}$ (Eq. (S103)).
   - If $\gamma \le 0$: $\max\{\gamma, 1-\gamma\} = 1 - \gamma = |1-\gamma| \le c$, so every channel with $\det X \le 0$ is antidegradable (also verified directly by explicit broadcast construction in SM Sec. I.1, p. 10).
   - If $\gamma > 0$: since CP already enforces $c \ge |1-\gamma| \ge 1-\gamma$, Eq. (S103) simplifies to $c \ge \gamma$.
   - For antidegradable channels, no-cloning forces $Q(\mathcal{N}) = 0$, and since pure inputs give $I_{\mathrm{c}} = 0$, $0 \le I_{\mathrm{c}}(\mathcal{N}) \le Q(\mathcal{N}) = 0$.
   - For the thermal attenuator ($\gamma = \eta$, $c = (1-\eta)(2\nu+1)$):
     $$c < \gamma \iff (1-\eta)(2\nu+1) < \eta \iff \eta > \frac{2\nu+1}{2\nu+2} = \eta_{\rm AD}(\nu) \quad \text{(Eq. (S129), p. 31)}.$$
   **Check result:** Algebraically exact; independently verified over exact rationals in `verify.py` (Suite 1).

### Step 3.2. Symplectic Reduction to Two Noisy Quadratures (p. 10, p. 28)

Suppose $c < \gamma$ (hence $\gamma > 0$).
1. **Singular-$Y$ regularization (p. 28):** If $Y \ge 0$ is singular ($\det Y = 0$), composing with small classical Gaussian noise replaces $Y$ by $Y + \epsilon I_2 > 0$ while maintaining $\sqrt{\det(Y+\epsilon I_2)} < \gamma$ for sufficiently small $\epsilon > 0$. By data processing for coherent information, any state with positive coherent information for the noisier channel also has positive coherent information for $\mathcal{N}$. Hence assuming $Y > 0$ is without loss of generality.
2. **Symplectic normal form (p. 10, Eq. (S4)):** For $\gamma > 0$ and $Y > 0$, define
   $$S_{\rm out} := \sqrt{c}\, Y^{-1/2}, \qquad S_{\rm in} := \sqrt{\gamma}\,(S_{\rm out} X)^{-1}.$$
   Checking determinants: $\det S_{\rm out} = c (\det Y)^{-1/2} = c / c = 1$, and $\det S_{\rm in} = \gamma / (\det S_{\rm out} \det X) = \gamma / \gamma = 1$. In 2D, $\det S = 1 \iff S \in \mathrm{Sp}(2, \mathbb{R})$. Direct multiplication gives
   $$S_{\rm out} X S_{\rm in} = \sqrt{\gamma}\, I_2, \qquad S_{\rm out} Y S_{\rm out}^{\mathsf T} = c\, Y^{-1/2} Y Y^{-1/2} = c\, I_2.$$
   Removing output displacement and conjugating by the corresponding Gaussian unitaries leaves coherent information invariant, preserves orthogonality, and maps finite-energy states to finite-energy states (since quadratic Bogoliubov transformations map bounded second moments to bounded second moments). Verified numerically to $2.22 \times 10^{-16}$ in `verify.py` (Suite 1).
3. **Rescaled homodyne statistics (p. 28, Eqs. (S104)–(S105)):** For the normalized channel $X = \sqrt{\gamma} I_2, Y = c I_2$, the characteristic function of either output quadrature obeys $\chi_{\rm out}(t/\sqrt{\gamma}) = \chi_{\rm in}(t)\exp(-c t^2/(4\gamma))$. Since a zero-mean Gaussian $G$ with variance $\sigma^2$ has characteristic function $\exp(-\sigma^2 t^2/2)$, identifying $\sigma^2/2 = c/(4\gamma)$ yields
   $$Y_q = q_{\rm in} + G_q, \qquad Y_p = p_{\rm in} + G_p, \qquad \operatorname{Var}(G_q) = \operatorname{Var}(G_p) = \frac{u}{2}, \qquad u := \frac{c}{\gamma} < 1.$$
   The Gaussian noise density is therefore $p_G(z) = \frac{1}{\sqrt{2\pi(u/2)}} e^{-z^2/(2(u/2))} = \frac{e^{-z^2/u}}{\sqrt{\pi u}}$, matching Eq. (S112) exactly.

### Step 3.3. Half-Line Encoding and Entropic Uncertainty Relation in Infinite Dimension (p. 3, p. 28)

Given a real $f \in L^1(\mathbb{R}) \cap L^2(\mathbb{R})$ supported on $q > 0$ with $M := \int_0^\infty f(q)^2\,dq > 0$ and finite mean photon number:
1. **Orthogonality and dual purification (Eqs. (S106)–(S107)):** $\psi_0(q) = f(q)/\sqrt{M}$ and $\psi_1(q) = f(-q)/\sqrt{M}$ have disjoint supports up to the null set $\{0\}$, so $\langle\psi_0|\psi_1\rangle = 0$. Defining $|\psi_\pm\rangle = (|\psi_0\rangle \pm |\psi_1\rangle)/\sqrt{2}$, the purification $|\Psi\rangle_{RA} = \frac{1}{\sqrt{2}}(|0\rangle_R|\psi_0\rangle_A + |1\rangle_R|\psi_1\rangle_A) = \frac{1}{\sqrt{2}}(|+\rangle_R|\psi_+\rangle_A + |-\rangle_R|\psi_-\rangle_A)$ is exact.
2. **Relative-entropy derivation of Eq. (S108) via Eq. (S109):** Let $\sigma = (\mathrm{id}_R \otimes \mathcal{N})(|\Psi\rangle\langle\Psi|)$ and let $\Delta_Z, \Delta_X$ be projective dephasing channels on qubit $R$ in the $\{|0\rangle, |1\rangle\}$ and $\{|+\rangle, |-\rangle\}$ bases.
   - *Finite-entropy rigor in infinite dimensions:* Because $\rho_A$ has finite mean photon number, the Gaussian channel output $\sigma_B = \mathcal{N}(\rho_A)$ has finite mean photon number, so $S(\sigma_B) < \infty$. Since $\dim R = 2$, Araki–Lieb / subadditivity gives $S(\sigma_{RB}) \le S(\sigma_B) + 1 < \infty$ and similarly $S(\Delta_Z \sigma_{RB}), S(\Delta_X \sigma_{RB}) < \infty$.
   - *Pinching identity:* For any trace-class state $\sigma$ with $S(\sigma) < \infty$ and orthogonal projective pinching $\Delta_Z(\sigma) = \sum_z P_z \sigma P_z$ with $S(\Delta_Z\sigma) < \infty$, Umegaki's relative entropy satisfies $D(\sigma \| \Delta_Z \sigma) = S(\Delta_Z \sigma) - S(\sigma) = H(Z_R|B) - S(R|B)$.
   - *Data processing of Umegaki relative entropy:* Holds unconditionally in infinite-dimensional Hilbert spaces (Lindblad 1975). Applying $\Delta_X$ gives $D(\sigma\|\Delta_Z\sigma) \ge D(\Delta_X\sigma \| \Delta_X\Delta_Z\sigma)$. Since $\Delta_X\Delta_Z(\omega_{RB}) = \frac{I_R}{2}\otimes \omega_B$, direct expansion gives
     $$D\!\left(\Delta_X\sigma \,\Big\|\, \frac{I_R}{2}\otimes \sigma_B\right) = 1 + S(\sigma_B) - S(\Delta_X\sigma) = 1 - H(X_R|B).$$
   - Rearranging yields $I_{\mathrm{c}}(\rho_A, \mathcal{N}) = -S(R|B) \ge 1 - H(Z_R|B) - H(X_R|B)$.
   - *Data processing to continuous homodyne measurements:* Applying the homodyne POVMs $Y_q$ and $Y_p$ on $B$ (justified rigorously via finite binning and monotone convergence of classical mutual information) yields $H(Z_R|B) \le H(Z_R|Y_q)$ and $1 - H(X_R|B) = I(X_R : B) \ge I(X_R : Y_p)$, establishing Eq. (18) and Eq. (S108):
     $$I_{\mathrm{c}}(\rho_A, \mathcal{N}) \ge I(X_R : Y_p) - H(Z_R | Y_q).$$
   **Check result:** 100% rigorous in infinite dimensions with no hidden finite-dimensional assumption.

### Step 3.4. Audit of Lemma S9 (`quadrature_bound_lemma`, p. 29, Eqs. (S110)–(S119))

Fix $u < w < 1$, $\delta := w - u > 0$, $a := \sqrt{\delta/w}$, and $C := (a + u/(4\delta))/\ln 2$.

1. **Gaussian convolution (Eq. (S112)):** Completing the square in $-\frac{(t+z)^2}{\delta} - \frac{z^2}{u} = -\frac{\delta+u}{\delta u}\left(z + \frac{u}{\delta+u} t\right)^2 - \frac{t^2}{\delta+u}$ with $\delta + u = w$ gives
   $$\mathbb{E}\,W(t+G) = \frac{1}{\sqrt{\pi u}}\sqrt{\frac{\pi\delta u}{w}}\,e^{-t^2/w} = \sqrt{\frac{\delta}{w}}\,e^{-t^2/w} = a\,e^{-t^2/w}.$$
   Verified to $3.33 \times 10^{-16}$ in `verify.py` (Suite 2).
2. **Variational cross-entropy bound (Eq. (S113)):** For any binary $L$ and real $Y$ with any valid conditional probability distribution $P(\cdot|y)$, $\mathbb{E}[-\log_2 P(L|Y)] - H(L|Y) = \mathbb{E}_Y[D_{\rm KL}(P_{\rm true}(\cdot|Y) \| P(\cdot|Y))] \ge 0$. Exact.
3. **Position error bound (Eqs. (S114)–(S116)):** With $y_\pm = \max\{\pm y, 0\}$ and $P(0|y) = W(y_-)/(W(y_-) + W(y_+))$:
   - For $y \ge 0$: $y_- = 0, y_+ = y \implies -\ln P(0|y) = \ln(1 + W(y)) = \ln(1 + W(y)) + y_-^2/\delta$.
   - For $y < 0$: $y_- = -y, y_+ = 0 \implies -\ln P(0|y) = \ln(1 + W(y)) - \ln W(y) = \ln(1 + W(y)) + y_-^2/\delta$.
   Using $\ln(1 + x) \le x$ gives Eq. (S114). Next, for $q > 0$, substituting $t = -(q+z)$ for $z < -q$ yields
   $$\mathbb{E}\,(q+G)_-^2 = \int_0^\infty t^2 \frac{e^{-(t+q)^2/u}}{\sqrt{\pi u}}\,dt \le e^{-q^2/u}\int_0^\infty t^2 \frac{e^{-t^2/u}}{\sqrt{\pi u}}\,dt = \frac{u}{4}\,e^{-q^2/u} \le \frac{u}{4}\,e^{-q^2/w},$$
   using $(t+q)^2 \ge t^2 + q^2$ for $t, q \ge 0$, $\int_0^\infty t^2 e^{-t^2/u} dt = \frac{\sqrt{\pi}}{4} u^{3/2}$, and $u < w$. Averaging with density $f(q)^2/M$ (and invoking $q \mapsto -q$ reflection symmetry for $Z_R = 1$) gives $M H(Z_R|Y_q) \le C\|f\|_w^2$ (Eq. (S116)). Verified to $1.39 \times 10^{-16}$ in `verify.py` (Suite 2).
4. **Momentum mutual-information bound (Eqs. (S117)–(S119)):** Under $[\hat{q},\hat{p}] = i$, $\langle p|q\rangle = e^{-ipq}/\sqrt{2\pi}$, so $\langle p|\psi_0\rangle = F(p)/\sqrt{2\pi M}$ and $\langle p|\psi_1\rangle = \overline{F(p)}/\sqrt{2\pi M}$ (since $f$ is real). Hence
   $$\langle p|\psi_+\rangle = \frac{\operatorname{Re} F(p)}{\sqrt{\pi M}}, \qquad \langle p|\psi_-\rangle = \frac{i\,\operatorname{Im} F(p)}{\sqrt{\pi M}} \quad \text{(Eq. (S117))}.$$
   With $P(\pm|y) = \frac{1}{2}(1 \pm W(y)/2) \in [1/4, 3/4]$ (valid probabilities since $W(y) \in (0, 1]$), concavity of $\log_2$ on the convex combination $1 \pm W(y)/2 = (1 - W(y))\cdot 1 + W(y)\cdot(1 \pm \frac{1}{2})$ gives
   $$\log_2(2 P(\pm|y)) \ge W(y)\log_2(1 \pm \tfrac{1}{2}) \quad \text{(Eq. (S118))}.$$
   Using $I(X_R : Y_p) = 1 - H(X_R|Y_p) \ge \mathbb{E}[\log_2(2 P(X_R|Y_p))]$, averaging over equal priors $1/2$ for $\pm$, and applying Eq. (S112) gives
   $$M I(X_R : Y_p) \ge \frac{a}{2\pi}\left[\log_2(3/2)\|\operatorname{Re} F\|_w^2 - \|\operatorname{Im} F\|_w^2\right] \quad \text{(Eq. (S119))}.$$
   Combining Eqs. (S108), (S116), and (S119) yields Lemma S9, Eq. (S111):
   $$M I_{\mathrm{c}}(\rho_A, \mathcal{N}) \ge \frac{a}{2\pi}\left[\log_2(3/2)\|\operatorname{Re} F\|_w^2 - \|\operatorname{Im} F\|_w^2\right] - C\|f\|_w^2.$$
   **Check result:** Every factor of $2$, $\pi$, and $\ln 2$ is exact.

### Step 3.5. Audit of Lemma S10 (`real_scales_lemma`, pp. 29–30, Eqs. (S120)–(S125))

For $r > 0$, define $f_r(q) = r^2 q e^{-r^2 q^2/2}\mathbf{1}_{\{q>0\}}$.

1. **Reciprocal dilation structure (Eq. (S121)):** Setting $t = rq$ in $F_r(p) = \int_0^\infty r^2 q e^{-r^2 q^2/2} e^{-ipq}\,dq$ gives $F_r(p) = \int_0^\infty t e^{-t^2/2} e^{-i(p/r)t}\,dt = b_p(1/r)$, while $f_r(q) = a_q(r)$ with $a_q(z) = z^2 q e^{-z^2 q^2/2}\mathbf{1}_{\{q>0\}}$ and $b_p(z) = \int_0^\infty t e^{-t^2/2} e^{-izpt}\,dt$.
2. **Entireness and unit-circle average (Eq. (S122)):** For fixed $q > 0$, $a_q(z)$ is clearly entire with $a_q(0) = 0$. For fixed $p \in \mathbb{R}$, $|t e^{-t^2/2} e^{-izpt}| \le t e^{-t^2/2 + |z||p|t}$, uniformly integrable on every compact $z$-disk, so $b_p(z)$ is entire with $b_p(0) = \int_0^\infty t e^{-t^2/2}\,dt = 1$. By Cauchy's mean-value theorem / uniform convergence of Taylor series on $|z| = 1$,
   $$\frac{1}{2\pi}\int_0^{2\pi}\big(a_q(e^{i\theta}),\, b_p(e^{-i\theta})\big)\,d\theta = \big(a_q(0),\, b_p(0)\big) = (0, 1).$$
   Verified directly by numerical quadrature to $(3.04\times 10^{-16}, 4.24\times 10^{-14})$ in `verify.py` (Suite 3).
3. **Real Hilbert space & orthogonal complement (p. 30):** Consider the real Hilbert space $\mathcal{H}_w$ of pairs $(g, h)$ with $g: (0,\infty) \to \mathbb{R}$, $h: \mathbb{R} \to \mathbb{C}$ satisfying $h(-p) = \overline{h(p)}$, and squared norm $\|g\|_w^2 + \|h\|_w^2 < \infty$. Under $p \mapsto -p$, $\int_{\mathbb{R}} \overline{h_1(p)} h_2(p) e^{-p^2/w}\,dp$ equals its own complex conjugate and is therefore real-valued, confirming $\mathcal{H}_w$ is a genuine real Hilbert space. Clearly $(0, 1) \in \mathcal{H}_w$ and $(f_r, F_r) \in \mathcal{H}_w$ for all $r > 0$.
4. **Holomorphicity on the annulus $\sqrt{w} < |z| < 1/\sqrt{w}$ (Eqs. (S123)–(S124)):** Let $(g, h) \in \mathcal{H}_w$ be orthogonal to all $(f_r, F_r)$ for $r \in (\sqrt{w}, 1/\sqrt{w})$, and define
   $$K(z) := \int_0^\infty g(q) a_q(z) e^{-q^2/w}\,dq + \int_{\mathbb{R}} \overline{h(p)} b_p(1/z) e^{-p^2/w}\,dp.$$
   On any compact sub-annulus $\max\{|z|, 1/|z|\} \le s < 1/\sqrt{w}$:
   - $\operatorname{Re}(-z^2) \le |z|^2 \le s^2 \implies |a_q(z)| \le s^2 q e^{s^2 q^2/2}$.
   - $\operatorname{Re}(-i p t/z) \le s|p|t \implies |b_p(1/z)| \le e^{s^2 p^2/2}\int_0^\infty t e^{-(t - s|p|)^2/2}\,dt = e^{s^2 p^2/2}\int_{-s|p|}^\infty (v + s|p|) e^{-v^2/2}\,dv \le (1 + \sqrt{2\pi}\, s|p|) e^{s^2 p^2/2}$ (since $\int_{-s|p|}^\infty v e^{-v^2/2}\,dv = e^{-s^2 p^2/2} \le 1$).
   - Because $s^2 < 1/w$, both envelopes satisfy $\int_0^\infty |a_q(z)|^2 e^{-q^2/w}\,dq \le s^4 \int_0^\infty q^2 e^{(s^2 - 1/w)q^2}\,dq < \infty$ and $\int_{\mathbb{R}} |b_p(1/z)|^2 e^{-p^2/w}\,dp \le \int_{\mathbb{R}} (1+\sqrt{2\pi}s|p|)^2 e^{(s^2-1/w)p^2}\,dp < \infty$.
   - By Cauchy–Schwarz against $(g, h) \in \mathcal{H}_w$, both integrands are dominated by $L^1$ functions uniformly on compact subsets of the annulus. By Fubini + Morera's theorem, $K(z)$ is holomorphic on the connected open annulus $\mathcal{A}_w := \{z \in \mathbb{C} : \sqrt{w} < |z| < 1/\sqrt{w}\}$.
5. **Identity theorem & sharp role of $w < 1$ (Eq. (S125)):** Since $K(r) = \langle (g, h), (f_r, F_r) \rangle_w = 0$ on the open real interval $(\sqrt{w}, 1/\sqrt{w}) \subset \mathcal{A}_w$, the identity theorem implies $K(z) \equiv 0$ throughout $\mathcal{A}_w$. **Precisely because $w < 1$**, we have $\sqrt{w} < 1 < 1/\sqrt{w}$, so the unit circle $|z| = 1$ is a compact subset of $\mathcal{A}_w$. Exchanging the circle average with the integrals by Fubini (justified by the uniform $L^1$ domination on $|z| = 1$) and invoking Eq. (S122) gives
   $$0 = \frac{1}{2\pi}\int_0^{2\pi} K(e^{i\theta})\,d\theta = \int_{\mathbb{R}} \overline{h(p)} e^{-p^2/w}\,dp = \langle (g, h), (0, 1) \rangle_w.$$
   Hence $(0, 1)$ lies in the closed real linear span of $\{(f_r, F_r) : \sqrt{w} < r < 1/\sqrt{w}\}$, proving Lemma S10 (Eq. (S120)).
   **Check result:** Completely airtight; no subtle gap in Fubini, Morera, or domain of holomorphicity.

### Step 3.6. Audit of Conclusion, Finite Energy, Coding Theorem, and Separation (pp. 30–31, Eqs. (S126)–(S129))

1. **Strict positivity of Lemma S9 bound (Eq. (S126)):** Fix any $u < w < 1$. As $\|f\|_w^2 + \|F - 1\|_w^2 \to 0$, we have $\|f\|_w^2 \to 0$, $\|\operatorname{Im} F\|_w^2 \to 0$, and $\|\operatorname{Re} F\|_w^2 \to \|1\|_w^2 = \sqrt{\pi w}$, so the RHS of Eq. (S111) converges to
   $$\frac{a}{2\pi}\log_2(3/2)\sqrt{\pi w} = \frac{\sqrt{w - u}}{2\sqrt{\pi}}\log_2(3/2) > 0.$$
   Thus there exists a finite real linear combination $f = \sum_{j=1}^n \lambda_j f_{r_j}$ for which the RHS of Eq. (S111) is strictly positive.
2. **Non-vanishing normalization $0 < M < \infty$:** Since $f$ is a finite linear combination of $f_{r_j} \in L^2(\mathbb{R})$, $M = \int_0^\infty f(q)^2\,dq < \infty$. If $M = 0$, then $f = 0$ a.e. and $F \equiv 0$, so $\|F - 1\|_w^2 = \sqrt{\pi w}$, impossible for $\epsilon < \sqrt{\pi w}$. Hence $0 < M < \infty$.
3. **Finite mean photon number (Eq. (S127)):** Each basis function $f_r(q) = r^2 q e^{-r^2 q^2/2}\mathbf{1}_{\{q>0\}}$ satisfies $f_r(0^+) = 0 = f_r(0^-)$, so $f$ is continuous across $q = 0$ with no Dirac-delta jump in its distributional derivative. Its classical derivative on $(0,\infty)$ is $f_r'(q) = r^2(1 - r^2 q^2)e^{-r^2 q^2/2} \in L^2(0,\infty)$, so $f \in H^1(\mathbb{R})$ and $qf \in L^2(\mathbb{R})$. Under $\hat{n} = \frac{1}{2}(\hat{q}^2 + \hat{p}^2 - 1)$,
   $$\langle \hat{n}\rangle_{\psi_j} = \frac{1}{2M}\int_0^\infty \big(q^2 f(q)^2 + |f'(q)|^2\big)\,dq - \frac{1}{2} < \infty, \qquad j = 0, 1.$$
4. **From $I_{\mathrm{c}}(\rho_A, \mathcal{N}) > 0$ to $Q(\mathcal{N}) > 0$ (Eq. (S128)):** By the energy-constrained quantum capacity coding theorem of Wilde and Qi (*IEEE Trans. Inf. Theory* **64**, 7802 (2018), Theorem 5), since $\hat{n}$ is a Gibbs observable and $\langle\hat{n}\rangle_{\rho_A} < \infty$ bounds the output mean photon number and entropy, $Q(\mathcal{N}) \ge I_{\mathrm{c}}(\rho_A, \mathcal{N}) > 0$. Since $\rho_A$ has rank 2 whereas every mixed single-mode Gaussian state is unitarily equivalent to an infinite-rank thermal state, $\rho_A$ is strictly non-Gaussian.
5. **Strict gap $\eta_{\rm AD}(\nu) < \eta_{\rm G}(\nu)$ for all $\nu > 0$:** For $\nu > 0$, $\tau_\nu$ is non-uniform, so its von Neumann entropy $g(\nu)$ strictly exceeds its Rényi-2 entropy $-\log_2\operatorname{Tr}[\tau_\nu^2] = \log_2(2\nu+1)$ (directly verified via $h(\nu) = (\nu+1)\ln(\nu+1) - \nu\ln\nu - \ln(2\nu+1)$, $h(0)=0$, $h'(\nu) = \ln\frac{1+t}{1-t} - 2t > 0$ with $t = \frac{1}{2\nu+1} \in (0,1)$). Thus $2^{g(\nu)} > 2\nu+1 \implies \eta_{\rm G}(\nu) = \frac{2^{g(\nu)}}{1+2^{g(\nu)}} > \frac{2\nu+1}{2\nu+2} = \eta_{\rm AD}(\nu)$.

---

## 4. Independent Constructive Verification (`submission/verify.py`)

Because Lemma S10 in `arXiv:2607.27449v4` is proved non-constructively (via orthogonal complement), we additionally derived **exact closed-form elementary Gram-matrix identities** for the basis $f_r(q) = r^2 q e^{-r^2 q^2/2}\mathbf{1}_{\{q>0\}}$ and implemented a pure-stdlib outward-rounded `Decimal` interval verifier in `submission/verify.py`:

$$\langle f_r, f_s \rangle_w = \frac{\sqrt{\pi}}{4}\frac{r^2 s^2}{\big(\beta + 1/w\big)^{3/2}}, \qquad \langle f_r, f_s \rangle_{L^2} = \frac{\sqrt{\pi}}{4}\frac{r^2 s^2}{\beta^{3/2}}, \qquad \beta := \frac{r^2 + s^2}{2},$$
$$\int_0^\infty \big(q^2 f_r f_s + f_r' f_s'\big)\,dq = \frac{3\sqrt{\pi}}{8}\frac{r^2 s^2(1 + r^2 s^2)}{\beta^{5/2}}, \qquad \langle F_r, 1 \rangle_w = \sqrt{\pi w}\,\frac{r^2}{r^2 + w/2},$$
$$\langle \operatorname{Re} F_r, \operatorname{Re} F_s \rangle_w = \sqrt{\pi w}\,r^2 s^2\left[\frac{1}{\Delta} + \frac{(w/2)\arcsin\kappa}{\Delta^{3/2}}\right], \qquad \langle \operatorname{Im} F_r, \operatorname{Im} F_s \rangle_w = \frac{(\pi w)^{3/2}}{4}\frac{r^2 s^2}{\Delta^{3/2}},$$
where $\Delta := r^2 s^2 + \frac{w}{2}(r^2 + s^2)$ and $\kappa := \frac{w/2}{\sqrt{(r^2 + w/2)(s^2 + w/2)}} \in (0, 1/3)$ whenever $r, s > \sqrt{w}$.

Using outward-rounded `Decimal` interval arithmetic (pure Python stdlib, `ROUND_FLOOR`/`ROUND_CEILING` on `+`, `-`, `*`, `/`, `sqrt` only, with exact remainder bounds on Machin's $\pi$, $\ln 2$, $\ln(3/2)$, and $\arcsin\kappa$), `submission/verify.py` independently certifies:

1. **Exact threshold & normal-form algebra (Suite 1):** Exact rational verification of $\eta_{\rm AD}(\nu) = (2\nu+1)/(2\nu+2)$, canonical specializations ($\Phi_{\eta,\nu}$, $\mathcal{A}_{\kappa,\nu}$, $\mathcal{N}_\xi$), Rényi-2 separation $\eta_{\rm AD}(\nu) < \eta_{\rm G}(\nu)$, and symplectic reduction Eq. (S4) to $2.22\times 10^{-16}$.
2. **Lemma S9 step-by-step & Gram verification (Suite 2):** Direct high-order quadrature verification of Eqs. (S112), (S114), (S115), (S118) and all six closed-form Gram identities to $\le 8.88\times 10^{-16}$.
3. **Lemma S10 circle average & constructive convergence (Suite 3):** Unit-circle average Eq. (S122) verified to $(3.04\times 10^{-16}, 4.24\times 10^{-14})$; constructive normal-equation solution at $w = 1/4 < 1$ inside $(\sqrt{w}, 1/\sqrt{w})$ gives monotone decay $\|f^{(n)}\|_w^2 + \|F^{(n)} - 1\|_w^2 = 0.105718, 0.027525, 0.007869, 0.002366$ for $n = 4, 8, 12, 16$, contrasted with $w = 6/5 > 1$ (unit circle outside annulus) where the error remains $> 0.723$.
4. **Constructive interval-certified positive-rate witnesses (Suite 4):** Explicit finite real linear combinations $f = \sum_{j=1}^n \lambda_j f_{r_j}$ with rational $r_j \in (\sqrt{w}, 1/\sqrt{w})$ rigorously certifying $M > 0$, $\langle\hat{n}\rangle < \infty$, and $I_{\mathrm{c}}(\rho_A, \mathcal{N}) > 0$ directly via Lemma S9:
   - `W1` ($u = 1/5, w = 1/2, n = 10$): $I_{\mathrm{c}} \ge 9.781941 \times 10^{-5} > 0$, $\langle\hat{n}\rangle \in [11.092306, 11.092306]$.
   - `W2` ($u = 2/5, w = 17/25, n = 28$): $I_{\mathrm{c}} \ge 5.824882 \times 10^{-12} > 0$, $\langle\hat{n}\rangle \in [34.680505, 34.680505]$.
5. **Negative & mutation controls (Suite 5):** Rejects antidegradable inputs ($u \ge 1$) and strictly rejects a $10^{-3}$-perturbed witness (`RHS_hi = -1.154731e-7 < 0`).

---

## 5. Scope and Remaining Neighboring Open Questions

While **PC-6350** itself—determining the exact unconstrained positivity threshold $\eta_0(\nu) = (2\nu+1)/(2\nu+2)$ for every finite $\nu > 0$—is completely resolved by Theorem 4 of `arXiv:2607.27449v4`, the following related questions remain open and are distinct from PC-6350:
- Determining the exact numerical value of $Q(\Phi_{\eta,\nu})$ in the intermediate regime $\eta_{\rm AD}(\nu) < \eta < \eta_{\rm SL}(\nu)$ (where $\eta_{\rm SL}(\nu)$ is the low-noise exact-capacity threshold of Theorem 1 in `arXiv:2607.27449v4`).
- Obtaining an explicit, constructive quantitative lower bound $Q(\Phi_{\eta,\nu}) \ge R(\eta, \nu) > 0$ with controlled mean photon number as $\eta \downarrow \eta_{\rm AD}(\nu)$ (Lemma S10 is non-constructive, and explicit finite-support Fock-comb / squeezed-cat certifications currently reach $\eta = 0.7841$ at $\nu = 1$ in `arXiv:2607.27449v4` and $\sigma^2 = 159/400$ for additive Gaussian noise in `arXiv:2612.04887`).
- Determining the **energy-constrained** positivity threshold $\eta_0(\nu, E)$ for fixed input mean photon number $E < \infty$.

---

## 6. References Opened and Verified

1. F. A. Mele, G. Catalano, M. Fanizza, V. Giovannetti, and L. Lami, *Bosonic Quantum Communication beyond the Thermal Threshold*, `https://arxiv.org/abs/2607.27449` (v1: 29 Jul 2026; v2: 19 Nov 2026; v3: 14 Dec 2026; **v4: 16 Dec 2026**; opened v1–v4 arXiv metadata, v4 LaTeX source, v4 HTML, and v4 48-page PDF).
2. L. Lami, S. Khatri, G. Adesso, and M. M. Wilde, *Extendibility of Bosonic Gaussian States*, Phys. Rev. Lett. **123**, 050501 (2019), `https://arxiv.org/abs/1904.02692` (opened LaTeX source).
3. M. Lin, *Tighter bounds on the quantum capacity of the additive Gaussian noise channel*, `https://arxiv.org/abs/2612.04887` (3 Dec 2026; opened arXiv metadata and LaTeX source).
4. R. G. Ahmed, S. Bhalerao, S. Lee, F. Leditzky, D. Leung, L. Schaeffer, and G. Smith, *A depolarizing choir sings in Gaussian harmony*, `https://arxiv.org/abs/2609.39747` (30 Sep 2026, revised 17 Nov 2026; opened arXiv metadata and LaTeX source).
5. QIQCOP Zoo, *Positivity threshold for thermal-attenuator quantum capacity*, `https://qiqc-op.com/problem/op_2beed65d248be57a/` (last edited 23 Nov 2026; opened live page).
6. OpenRSI Physics Commons, `PC-6350` (`PC-006350`), `https://openrsi.foundation/openrsi-physics/#commons/p/PC-6350` (checked in repository `problems/index.json` and `problems/index.csv`).
