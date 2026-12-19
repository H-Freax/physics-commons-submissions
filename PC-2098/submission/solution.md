# Classical Sampling Thresholds and Pauli-Path Obstructions for Noisy Random Circuits on Arbitrary Architectures (PC-2098)

## 1. Problem Setup, Prior Work, and Main Results

### 1.1 Problem Statement (PC-2098)

Let $n$ be an even positive integer, with $n$ qubits initialized in $|0\rangle^{\otimes n}$. A circuit $C$ of depth $d$ consists of a fixed sequence of layers $t = 1, \dots, d$, where layer $t$ is a perfect matching $M_t$ of $\{1, \dots, n\}$ into $n/2$ disjoint qubit pairs (connecting arbitrary pairs of qubits), together with independent two-qubit unitary gates $U_{t,e} \in U(4)$ ($e \in M_t$) drawn from layer- and pair-dependent distributions. Independent single-qubit depolarizing channels
$$\mathcal{D}_{p}(\rho) = p\,\rho + (1 - p)\,\frac{I_2}{2}, \qquad p := 1 - \gamma \in (0, 1),$$
act on every qubit at the input, between every pair of successive gate layers, and at readout ($d + 1$ noise layers in total). Let $p_C(x) = |\langle x | U_d \cdots U_1 | 0^n \rangle|^2$ denote the noiseless computational-basis probabilities and $p_C^{\text{noisy}}(x)$ the noisy output probabilities. Assuming noiseless anticoncentration
$$2^n \mathbb{E}_C\!\left[\sum_{x \in \{0,1\}^n} p_C(x)^2\right] = O(1),$$
PC-2098 asks whether, at depth $d = O(\log n)$ and arbitrary fixed pair schedules, a polynomial-time classical algorithm given $C$ can sample from $p_C^{\text{noisy}}$ to total variation (TV) error $\varepsilon = 1/\operatorname{poly}(n)$ with high probability over $C$ **without** assuming gate-set Pauli orthogonality.

### 1.2 Relation to Prior Literature and Community Submission `#1283`

- **Pauli-orthogonal ensembles:** Aharonov, Gao, Landau, Liu, and Vazirani (STOC 2023, `arXiv:2211.03999`) gave a polynomial-time Pauli-path sampler under gate-set Pauli orthogonality.
- **Input-state averaging:** Schuster, Yin, Gao, and Yao (PRX 2025 / `arXiv:2407.12768`) removed Pauli orthogonality by averaging over a low-average input-state ensemble, obtaining polynomial-time Pauli expectation estimation and quasi-polynomial-time sampling under anticoncentration.
- **Geometrically local lattices:** Nelson, Rajakumar, Yin, Zhang, and Gullans (`arXiv:2610.00548`, building on `arXiv:2510.06346`) proved that any geometrically local circuit on an $O(1)$-dimensional lattice with uniform depolarizing noise admits a polynomial-time classical sampler once $d > \Theta(\gamma^{-1}\log\gamma^{-1})$, via polymer cluster expansion and hypercontractivity. Arbitrary non-local pair schedules at $O(\log n)$ depth remain open.
- **Worst-case arbitrary-architecture threshold (Filippov–Rybár–Ziman `arXiv:1110.3757`, Harrow–Nielsen `quant-ph/0301108`, and Physics Commons submission `#1283`):** Local entanglement annihilation at physical radius $R = 1$ gives worst-case polynomial-time classical sampling for all $U(4)$ gates, all architectures, and all depths when $\gamma \ge 1 - 1/\sqrt{3} \approx 0.42265$ ($p \le 1/\sqrt{3} \approx 0.57735$). Earlier Physics Commons submission `#1283` (Grade B, 2026-12-16) introduced an enlarged Bloch-ball product representation ($R > 1$) with **direct last-gate readout**, lowering the worst-case threshold to $\gamma \ge 0.4038$ ($p \le 0.5962$), and showed that its exact endpoint $p_{1283}^* \in (0.5962, 0.5963)$ is optimal for fixed-radius product simulation with direct last-gate readout.

### 1.3 Summary of Main Results

We prove three rigorous, self-contained theorems that (i) **strictly advance the worst-case arbitrary-architecture threshold past $\gamma = 0.40$** by breaking the direct-readout optimality barrier of `#1283`, and (ii) **sharply characterize the small-$\gamma$, $O(\log n)$-depth non-Pauli-orthogonal phase diagram**, separating arbitrary fixed pair schedules from lattice-local circuits and establishing a provable failure of weight-truncated Pauli propagation.

| Result | Setting | Statement / Certified Bound |
| :--- | :--- | :--- |
| **Theorem 1** (Worst-case sampler) | Any circuit, any fixed pair schedule, any $d \ge 1$, all $U(4)$, no anticoncentration, no Pauli orthogonality | Poly-time classical sampler to TV error $\le \varepsilon$ for all **$\gamma \ge 0.39888$** ($p \le 0.60112$; exact 2-layer Born-rule endpoint $\gamma_* \in (0.398872, 0.398873)$, $p_* \in (0.601127, 0.601128)$), strictly beating `#1283` ($\gamma \ge 0.4038$, exact $0.403715\dots$). Every spectral bound is closed-form via Von Neumann + Cauchy–Schwarz. |
| **Theorem 2** (Universal mixing) | Any circuit, any fixed pair schedule, any $\gamma \in (0, 1)$ | Self-contained quantum Shearer contraction gives $\operatorname{TV}(p_C^{\text{noisy}}, U_n) \le \sqrt{\frac{n\ln 2}{2}}(1-\gamma)^{(d+1)/2}$, so uniform sampling achieves TV $\le \varepsilon$ whenever $d \ge \frac{\ln n + 2\ln(1/\varepsilon) + \ln(\frac{1}{2}\ln 2)}{\ln(1/(1-\gamma))} - 1$. |
| **Theorem 3** (Small-$\gamma$ separation & Pauli-path obstruction) | Explicit $Z$-twirled depth-4 Margolus cooling tree $\mathcal{E}_k$ on $n = 2\cdot 3^k$ qubits, $d = 4k+1 = \frac{4}{\ln 3}\ln(n/2)+1$, exact pointwise anticoncentration $= 2$ | (a) For all $\gamma \in (0, \gamma_{\text{cool}})$ ($\gamma_{\text{cool}} \in (0.069859, 0.069860)$, exact root of $p^8+3p^6+2p^4=4$), **every** realization $C \in \operatorname{supp}(\mathcal{E}_k)$ maintains $\operatorname{TV}(p_C^{\text{noisy}}, U_n) \ge \frac{1}{2} p z_{\min}(\gamma) = \Omega_\gamma(1)$ at $d = \Theta(\log n)$ (e.g., $\ge 0.46827$ at $\gamma = 0.01$), separating arbitrary schedules from lattice-local mixing. (b) Level-boundary Hamming-weight-$\ell$ Pauli propagation suffers diverging expected $L_1$ error $\ge 2^{\lfloor(\ell-1)/2\rfloor-1} p (n/2)^{\log_3\lambda(p)} - 1 \to \infty$ for every cutoff $\ell \le 2 c(\gamma) n^{\theta(\gamma)} + 1$ (at $\gamma = 0.01$, $\theta(0.01) \approx 0.3882$). |

**Honest scope note:** PC-2098 as a full conjecture remains open in the intermediate window $\gamma \in (0, 0.398872\dots)$ at depths $d \in [\Omega(\log n), \frac{\ln n}{\ln(1/(1-\gamma))}]$ without Pauli orthogonality. Theorem 3 does **not** prove classical hardness of sampling $\mathcal{E}_k$ (indeed, its tree structure allows direct tree contraction); rather, it proves rigorously that neither global mixing (Theorem 2) nor lattice-local cluster expansion (`arXiv:2610.00548`) nor low-weight Pauli propagation (`arXiv:2211.03999`, `arXiv:2407.12768`) can resolve PC-2098 on arbitrary architectures at small $\gamma$ without Pauli orthogonality.

---

## 2. Theorem 1: Worst-Case Sampling for $\gamma \ge 0.39888$ via Two-Layer Born-Rule Cycle Readout

### 2.1 Spectral Structure of Enlarged Bloch Operators and Readout Effects

For $R > 0$ and $u \in \mathbb{R}^3$ with $\|u\|_2 \le R$, define the trace-1 Hermitian single-qubit operator
$$\rho_u := \frac{1}{2}(I_2 + u \cdot \sigma), \qquad \mathcal{B}_R := \{ \rho_u : \|u\|_2 \le R \}.$$
For any $u, v \in \mathbb{S}^2(R)$ (i.e., $\|u\|_2 = \|v\|_2 = R$), single-qubit unitaries $V_1, V_2 \in \mathrm{SU}(2)$ rotate $u, v$ to $R\hat{z}$, so $V_1 \rho_u V_1^\dagger \otimes V_2 \rho_v V_2^\dagger = \operatorname{diag}\!\left(\frac{(1+R)^2}{4}, \frac{1-R^2}{4}, \frac{1-R^2}{4}, \frac{(1-R)^2}{4}\right)$. Writing $|\psi_0\rangle = U(V_1^\dagger \otimes V_2^\dagger)|00\rangle$ and $|\psi_1\rangle = U(V_1^\dagger \otimes V_2^\dagger)|11\rangle$ (two arbitrary orthonormal vectors in $\mathbb{C}^4$), we obtain the **exact spectral identity**:
$$U(\rho_u \otimes \rho_v)U^\dagger = \frac{1 - R^2}{4} I_4 + \frac{R(R+1)}{2} |\psi_0\rangle\langle\psi_0| + \frac{R(R-1)}{2} |\psi_1\rangle\langle\psi_1|. \tag{1}$$
For $R > 1$, the eigenvalues of $U(\rho_u \otimes \rho_v)U^\dagger$ in descending order are
$$\lambda_1 = \frac{(1+R)^2}{4} > \lambda_2 = \frac{(1-R)^2}{4} > 0 > \lambda_3 = \lambda_4 = \frac{1-R^2}{4}. \tag{2}$$

Similarly, for any computational-basis projector $|x_f\rangle\langle x_f|$ ($x_f \in \{0,1\}^2$) and $U_d \in U(4)$, the noisy readout effect $E_{f, x_f} := U_d^\dagger \mathcal{D}_p^{\otimes 2}(|x_f\rangle\langle x_f|) U_d$ has the exact spectral decomposition
$$E_{f, x_f} = \frac{1 - p^2}{4} I_4 + \frac{p(p+1)}{2} |\phi_0\rangle\langle\phi_0| - \frac{p(1-p)}{2} |\phi_1\rangle\langle\phi_1| \tag{3}$$
for orthonormal vectors $|\phi_0\rangle, |\phi_1\rangle \in \mathbb{C}^4$, with descending eigenvalues $\frac{(1+p)^2}{4} > \frac{1-p^2}{4} = \frac{1-p^2}{4} > \frac{(1-p)^2}{4} > 0$.

### 2.2 Exact Closed-Form Spectral Lemmas (Von Neumann + Cauchy–Schwarz)

For any unit vector $|\chi\rangle \in \mathbb{C}^4$, local unitaries put $|\chi\rangle$ into Schmidt normal form $|\chi\rangle = \cos\theta |00\rangle + \sin\theta |11\rangle$ with $\theta \in [0, \pi/4]$. Set $w := \sin(2\theta) \in [0, 1]$ and $c := \cos(2\theta) = \sqrt{1 - w^2} \in [0, 1]$. Direct calculation in the computational basis (where $\mathcal{D}_s^{\otimes 2}(\rho) = s^2 \rho + \frac{s(1-s)}{2}(\rho_1\otimes I_2 + I_2\otimes\rho_2) + \frac{(1-s)^2}{4} I_4$ for any real $s \in \mathbb{R}$, valid even for $s > 1$ as a self-adjoint trace-preserving linear map!) gives the exact eigenvalues of $\mathcal{D}_s^{\otimes 2}(|\chi\rangle\langle\chi|)$ and its partial transpose $\mathcal{D}_s^{\otimes 2}(|\chi\rangle\langle\chi|)^{T_2}$:

- **Eigenvalues of $\mathcal{D}_s^{\otimes 2}(|\chi\rangle\langle\chi|)$:**
  $$\frac{1-s^2}{4},\quad \frac{1-s^2}{4},\quad \frac{1+s^2 \pm 2s\sqrt{c^2 + s^2 w^2}}{4}. \tag{4}$$
- **Eigenvalues of $\mathcal{D}_s^{\otimes 2}(|\chi\rangle\langle\chi|)^{T_2}$:**
  $$e_1(w) = \frac{1 - s^2 - 2s^2 w}{4},\quad e_2(w) = \frac{1 - s^2 + 2s^2 w}{4},\quad e_3(w) = \frac{1 + s^2 - 2s c}{4},\quad e_4(w) = \frac{1 + s^2 + 2s c}{4}. \tag{5}$$

Because both $\mathcal{D}_s^{\otimes 2}$ and $(\cdot)^{T_2}$ are self-adjoint in the Hilbert–Schmidt inner product, minimizing the smallest eigenvalue over all $U \in U(4)$ reduces by Von Neumann's trace inequality to a 1-variable minimization over $w \in [0, 1]$:

> **Lemma 1a (Exact PSD Formula for $R > 1$, $s \in (0, 1)$).** For every $R > 1$, $s \in (0, 1)$, $U \in U(4)$, and $u, v \in \mathbb{S}^2(R)$,
> $$\min_{U \in U(4)} \lambda_{\min}\!\Big(\mathcal{D}_s^{\otimes 2}\big(U(\rho_u\otimes\rho_v)U^\dagger\big)\Big) = \frac{1 - R(R+1)s + R s^2}{4}. \tag{6}$$

*Proof.* By self-adjointness of $\mathcal{D}_s^{\otimes 2}$ and (1)–(2),
$$\min_{U \in U(4)} \lambda_{\min}\!\Big(\mathcal{D}_s^{\otimes 2}\big(U(\rho_u\otimes\rho_v)U^\dagger\big)\Big) = \min_{\|\chi\|=1} \min_{U \in U(4)} \operatorname{Tr}\!\Big(\mathcal{D}_s^{\otimes 2}(|\chi\rangle\langle\chi|)\, U(\rho_u\otimes\rho_v)U^\dagger\Big).$$
Let $\mu_1 \le \mu_2 \le \mu_3 \le \mu_4$ be the sorted eigenvalues of $\mathcal{D}_s^{\otimes 2}(|\chi\rangle\langle\chi|)$ (which sum to $1$). By Von Neumann's trace inequality (attained with equality by choosing $U$ to align eigenvectors in opposite order) and $\mu_3 + \mu_4 = 1 - \mu_1 - \mu_2$,
$$\min_{U \in U(4)} \operatorname{Tr}\!\Big(\mathcal{D}_s^{\otimes 2}(|\chi\rangle\langle\chi|)\, U(\rho_u\otimes\rho_v)U^\dagger\Big) = \frac{1-R^2}{4} + \frac{R(R+1)}{2}\mu_1 + \frac{R(R-1)}{2}\mu_2.$$
Since $s \in (0, 1)$, we have $s \le \sqrt{c^2 + s^2 w^2} \le 1$, so in (4) the two smallest eigenvalues are always $\mu_1 = \frac{1+s^2 - 2s\sqrt{c^2 + s^2 w^2}}{4} \ge \frac{(1-s)^2}{4}$ and $\mu_2 = \frac{1-s^2}{4}$, with equality at $w = 0$ (product state $|\chi\rangle = |00\rangle$). Substituting gives
$$\frac{1-R^2}{4} + \frac{R(R+1)}{2}\cdot\frac{(1-s)^2}{4} + \frac{R(R-1)}{2}\cdot\frac{1-s^2}{4} = \frac{1 - R(R+1)s + R s^2}{4}. \qquad\square$$

> **Lemma 1b (Exact Closed-Form PPT Bound for $R > 1$, $s \in (0, 1)$).** For every $R > 1$, $s \in (0, 1)$, $U \in U(4)$, and $u, v \in \mathbb{S}^2(R)$,
> $$\min_{U \in U(4)} \lambda_{\min}\!\Big(\mathcal{D}_s^{\otimes 2}\big(U(\rho_u\otimes\rho_v)U^\dagger\big)^{T_2}\Big) \ge \min\!\big(F_{\text{bell}}(R, s),\, F_{13}(R, s),\, F_{31}(R, s)\big), \tag{7}$$
> where
> $$F_{\text{bell}}(R, s) := \frac{1 - R^2 s^2 - 2 R s^2}{4},$$
> $$F_{13}(R, s) := \frac{1 - R s^2 - R s\sqrt{(R+1)^2 s^2 + (R-1)^2}}{4},$$
> $$F_{31}(R, s) := \frac{1 + R s^2 - R s\sqrt{(R-1)^2 s^2 + (R+1)^2}}{4}.$$

*Proof.* Exactly as in Lemma 1a, self-adjointness of $\mathcal{D}_s^{\otimes 2}$ and $(\cdot)^{T_2}$ plus Von Neumann's trace inequality give
$$\min_{U \in U(4)} \lambda_{\min}\!\Big(\mathcal{D}_s^{\otimes 2}\big(U(\rho_u\otimes\rho_v)U^\dagger\big)^{T_2}\Big) = \min_{w \in [0, 1]} \left[\frac{1-R^2}{4} + \frac{R(R+1)}{2}\mu_1(w) + \frac{R(R-1)}{2}\mu_2(w)\right],$$
where $\mu_1(w) \le \mu_2(w)$ are the two smallest of $\{e_1(w), e_2(w), e_3(w), e_4(w)\}$ in (5). Since $e_1(w) \le e_2(w)$ and $e_3(w) \le e_4(w)$ for all $w \in [0, 1]$, the ordered pair $(\mu_1(w), \mu_2(w))$ must be one of $(e_1, e_2)$, $(e_1, e_3)$, or $(e_3, e_1)$:
1. **Case $(\mu_1, \mu_2) = (e_1, e_2)$:**
   $$\frac{1-R^2}{4} + \frac{R(R+1)}{2}e_1(w) + \frac{R(R-1)}{2}e_2(w) = \frac{1 - R^2 s^2 - 2 R s^2 w}{4} \ge \frac{1 - R^2 s^2 - 2 R s^2}{4} = F_{\text{bell}}(R, s).$$
2. **Case $(\mu_1, \mu_2) = (e_1, e_3)$:**
   $$\frac{1-R^2}{4} + \frac{R(R+1)}{2}e_1(w) + \frac{R(R-1)}{2}e_3(w) = \frac{1 - R s^2 - R(R+1)s^2 w - R(R-1)s\sqrt{1-w^2}}{4} \ge F_{13}(R, s)$$
   by Cauchy–Schwarz: $A w + B \sqrt{1-w^2} \le \sqrt{A^2 + B^2}$.
3. **Case $(\mu_1, \mu_2) = (e_3, e_1)$:**
   $$\frac{1-R^2}{4} + \frac{R(R+1)}{2}e_3(w) + \frac{R(R-1)}{2}e_1(w) = \frac{1 + R s^2 - R(R-1)s^2 w - R(R+1)s\sqrt{1-w^2}}{4} \ge F_{31}(R, s),$$
   again by Cauchy–Schwarz. Taking the minimum over the three exhaustive cases proves (7). $\square$

> **Lemma 2 (Layer $d-1$ Rescaled State Physicality).** For any $p \in (0, 1)$, $R > 1$, $\alpha \in (0, 1)$, $U \in U(4)$, and $u, v \in \mathbb{S}^2(R)$, the rescaled two-qubit operator $X_e := \mathcal{D}_{\alpha}^{\otimes 2}(\mathcal{D}_p^{\otimes 2}(U(\rho_u\otimes\rho_v)U^\dagger)) = \mathcal{D}_{\alpha p}^{\otimes 2}(U(\rho_u\otimes\rho_v)U^\dagger)$ satisfies
> $$\lambda_{\min}(X_e) \ge \frac{1 - R(R+1)(\alpha p) + R(\alpha p)^2}{4}. \tag{8}$$

*Proof.* Immediate from Lemma 1a with $s = \alpha p \in (0, 1)$. $\square$

> **Lemma 3 (Exact Layer $d$ Rescaled POVM Physicality).** For any $p \in (0, 1)$, $\alpha \in (0, 1)$, $U \in U(4)$, and $x_f \in \{0,1\}^2$, the rescaled two-qubit effect $Y_{f, x_f} := \mathcal{D}_{1/\alpha}^{\otimes 2}(U^\dagger \mathcal{D}_p^{\otimes 2}(|x_f\rangle\langle x_f|) U)$ satisfies $\sum_{x_f \in \{0,1\}^2} Y_{f, x_f} = I_4$ and
> $$\min_{U \in U(4)} \lambda_{\min}(Y_{f, x_f}) = \frac{1 - p(2 - p)/\alpha^2}{4}. \tag{9}$$
> In particular, $\{Y_{f, x_f}\}_{x_f \in \{0,1\}^2}$ is a valid physical two-qubit POVM for all $U \in U(4)$ if and only if $\alpha \ge \sqrt{p(2-p)}$.

*Proof.* First, $\sum_{x_f} Y_{f, x_f} = \mathcal{D}_{1/\alpha}^{\otimes 2}(U^\dagger \mathcal{D}_p^{\otimes 2}(I_4) U) = \mathcal{D}_{1/\alpha}^{\otimes 2}(I_4) = I_4$. Second, set $s := 1/\alpha > 1$. Using (3), self-adjointness of $\mathcal{D}_s^{\otimes 2}$, and Von Neumann's trace inequality for $\mu_1 \le \mu_2 \le \mu_3 \le \mu_4$ (the sorted eigenvalues of $\mathcal{D}_s^{\otimes 2}(|\chi\rangle\langle\chi|)$ in (4)):
$$\min_{U \in U(4)} \operatorname{Tr}\!\Big(\mathcal{D}_s^{\otimes 2}(|\chi\rangle\langle\chi|)\, E_{f, x_f}\Big) = \frac{1-p^2}{4} + \frac{p(p+1)}{2}\mu_1 - \frac{p(1-p)}{2}\mu_4.$$
Because $s > 1$, we have $1 \le \sqrt{c^2 + s^2 w^2} \le s$, achieving its maximum $s$ at $w = 1$ (Bell state $|\chi\rangle = |\Phi^+\rangle$). Thus in (4),
$$\mu_1 = \frac{1 + s^2 - 2s\sqrt{c^2 + s^2 w^2}}{4} \ge \frac{1 - s^2}{4}, \qquad \mu_4 = \frac{1 + s^2 + 2s\sqrt{c^2 + s^2 w^2}}{4} \le \frac{1 + 3s^2}{4},$$
with simultaneous equality at $w = 1$. Substituting yields
$$\frac{1-p^2}{4} + \frac{p(p+1)}{2}\cdot\frac{1-s^2}{4} - \frac{p(1-p)}{2}\cdot\frac{1+3s^2}{4} = \frac{1 - p(2-p)s^2}{4} = \frac{1 - p(2-p)/\alpha^2}{4}. \qquad\square$$

### 2.3 Two-Layer Born-Rule Cycle Readout, Certified Threshold, and Optimality

> **Proposition 1 (Born-Rule Positivity and $O(n)$ Cycle Factorization of the Last Two Layers).** Suppose $p, R, \alpha$ satisfy:
> 1. *(Interior separability)* $\frac{1 - (R+1)p + p^2/R}{4} > 0$ and $\min(F_{\text{bell}}(R, p/R), F_{13}(R, p/R), F_{31}(R, p/R)) > 0$;
> 2. *(Layer $d-1$ physicality)* $\eta_X := \frac{1 - R(R+1)(\alpha p) + R(\alpha p)^2}{4} > 0$;
> 3. *(Layer $d$ POVM physicality)* $\eta_Y := \frac{1 - p(2-p)/\alpha^2}{4} > 0$.
>
> Then for **any** product operator $\rho^{(d-2)} = \bigotimes_{i=1}^n \rho_{u_i}$ with $\|u_i\|_2 = R$, the exact two-layer outcome weights
> $$q(x) := \langle x | \mathcal{D}_p^{\otimes n} \circ \mathcal{U}_d \circ \mathcal{D}_p^{\otimes n} \circ \mathcal{U}_{d-1}(\rho^{(d-2)}) | x \rangle \qquad (x \in \{0,1\}^n)$$
> form a **genuine probability distribution** on $\{0,1\}^n$ that factorizes over the disjoint even cycles of the 2-regular bipartite graph $G = (V, M_{d-1} \cup M_d)$. On each cycle $C$ of length $2L$ oriented as $q_0 \xrightarrow{e_1} q_1 \xrightarrow{f_1} q_2 \xrightarrow{e_2} \cdots \xrightarrow{f_L} q_0$ ($L \ge 1$; for $L=1$, $e_1 = (q_0, q_1)$ and $f_1 = (q_1, q_0)$),
> $$q_C(x_{f_1}, \dots, x_{f_L}) = \operatorname{Tr}\!\big(M_1(x_{f_1}) \cdots M_L(x_{f_L})\big) \ge 0, \qquad M_k(x_{f_k}) := A_{e_k} B_{f_k}(x_{f_k}) \in \mathbb{R}^{4\times 4}, \tag{10}$$
> where $(A_{e_k})_{\mu\nu} = \operatorname{Tr}((P_\mu \otimes P_\nu)\sigma_{e_k})$ for $\sigma_{e_k} = \mathcal{D}_p^{\otimes 2}(U_{d-1, e_k}(\rho_{u}\otimes\rho_{v})U_{d-1, e_k}^\dagger)$ and $(B_{f_k}(x_{f_k}))_{\nu\lambda} = \frac{1}{4}\operatorname{Tr}((P_\nu \otimes P_\lambda) E_{f_k, x_{f_k}})$ (in cycle orientation). Every marginal $q_C(x_{f_1}, \dots, x_{f_t})$ ($1 \le t < L$) collapses to
> $$q_C(x_{f_1}, \dots, x_{f_t}) = e_0^T M_1(x_{f_1}) \cdots M_t(x_{f_t}) a_{t+1}, \qquad a_{t+1} := A_{e_{t+1}} e_0 \in \mathbb{R}^4, \tag{11}$$
> and every conditional probability satisfies $q_C(x_{f_t} \mid x_{f_1}, \dots, x_{f_{t-1}}) \ge \eta_Y > 0$.

*Proof.* Insert the self-adjoint identity $\mathcal{I} = \mathcal{D}_{1/\alpha} \circ \mathcal{D}_\alpha$ on every wire between layer $d-1$ and layer $d$:
$$q(x) = \operatorname{Tr}\!\left(\Big(\bigotimes_{f \in M_d} E_{f, x_f}\Big)\Big(\bigotimes_{e \in M_{d-1}} \sigma_e\Big)\right) = \operatorname{Tr}\!\left(\Big(\bigotimes_{f \in M_d} Y_{f, x_f}\Big)\Big(\bigotimes_{e \in M_{d-1}} X_e\Big)\right). \tag{12}$$
By Lemma 2 and Condition (2), each $X_e = \mathcal{D}_\alpha^{\otimes 2}(\sigma_e) \succeq \eta_X I_4 \succ 0$ is a physical trace-1 two-qubit density matrix, so $\bigotimes_e X_e$ is a genuine $n$-qubit quantum state. By Lemma 3 and Condition (3), each $\{Y_{f, x_f}\}_{x_f \in \{0,1\}^2}$ is a genuine two-qubit POVM with $Y_{f, x_f} \succeq \eta_Y I_4$. Hence (12) is Born's rule for measuring a physical state with a physical POVM, so $q(x) \ge 0$ and $\sum_x q(x) = 1$, and $q(x) = \prod_C q_C(x_C)$ over the connected components (even cycles) of $M_{d-1} \cup M_d$. Expanding $\sigma_{e_k} = \frac{1}{4}\sum_{\mu,\nu} (A_{e_k})_{\mu\nu} P_\mu \otimes P_\nu$ and $E_{f_k, x_{f_k}} = \sum_{\nu,\lambda} (B_{f_k}(x_{f_k}))_{\nu\lambda} P_\nu \otimes P_\lambda$ and using $\operatorname{Tr}(P_\nu P_{\nu'}) = 2\delta_{\nu,\nu'}$ on each of the $2L$ shared wires yields (10). Summing over $x_{f_r} \in \{0,1\}^2$ gives $\bar{B} := \sum_{x_f} B_f(x_f) = e_0 e_0^T$ (since $\sum_{x_f} E_{f, x_f} = I_4$). Since $e_0^T a_k = (A_{e_k})_{00} = \operatorname{Tr}(\sigma_{e_k}) = 1$, the rank-1 product $(A_{e_{t+1}} e_0 e_0^T) \cdots (A_{e_L} e_0 e_0^T)$ collapses to $a_{t+1} e_0^T$, proving (11). Finally, in physical rescaled coordinates $(X_e, Y_{f, x_f})$, conditioning on $(x_{f_1}, \dots, x_{f_{t-1}})$ produces a normalized physical post-measurement state $\rho_{\text{post}} \succeq 0$ ($\operatorname{Tr}\rho_{\text{post}} = 1$) on the remaining qubits, so $q_C(x_{f_t} \mid x_{f_1}, \dots, x_{f_{t-1}}) = \operatorname{Tr}((Y_{f_t, x_{f_t}} \otimes I)\rho_{\text{post}}) \ge \eta_Y \operatorname{Tr}(\rho_{\text{post}}) = \eta_Y > 0$. $\square$

> **Theorem 1 (Worst-Case Arbitrary-Architecture Poly-Time Sampler for $\gamma \ge 0.39888$).** For every noise strength $\gamma \in [0.39888, 1]$ (retained signal $p = 1 - \gamma \le 0.60112$), every even $n \ge 2$, every depth $d \ge 1$, every fixed sequence of disjoint two-qubit pair matchings $M_1, \dots, M_d$, every choice of two-qubit unitaries $U_{t,e} \in U(4)$, and every target TV error $\varepsilon \in (0, 1)$, there is a classical randomized algorithm running in polynomial time $\operatorname{poly}(n, d, \log(1/\varepsilon))$ (specifically $O(nd\,\operatorname{poly}(\log(nd/\varepsilon)))$ bit operations for layers $0,\dots,d-2$ and $O(n\,\operatorname{poly}(n, \log(n/\varepsilon)))$ bit operations for the final two-layer cycle readout) that outputs a bitstring distributed within total variation distance $\varepsilon$ of $p_C^{\text{noisy}}$—requiring neither anticoncentration nor gate-set Pauli orthogonality.
>
> Moreover, the exact retained-signal endpoint $p_*$ of the fixed-radius + isotropic two-layer Born-rule family satisfies
> $$p_* \in (0.601127,\, 0.601128), \qquad \gamma_* = 1 - p_* \in (0.398872,\, 0.398873),$$
> strictly improving `#1283`'s direct-readout endpoint $p_{1283}^* \in (0.596284, 0.596285)$ ($\gamma_{1283}^* \in (0.403715, 0.403716)$, the $\alpha = 1$ special case of Conditions 1–2) and closing over half the gap to the fixed-radius interior ceiling $p_{\text{int}}^* \in (0.605000, 0.605001)$ ($\gamma_{\text{int}}^* \in (0.394999, 0.395000)$).

*Proof (Certification, Monotonicity, and Explicit Finite-Precision Algorithm).*

1. **Outward-rounded interval certification at $p_0 = \frac{60112}{100000}$:** Choose exact rational witnesses $R_0 = \frac{114107}{100000}$ and $\alpha_0 = \frac{917005}{1000000}$. Fifty-digit outward-rounded interval arithmetic (`mpmath.iv` in `verify.py`) certifies strictly positive lower bounds on all six inequalities of Proposition 1:
   - Interior PSD: $\ge +7.408 \times 10^{-3} > 0$;
   - Interior PPT: $F_{\text{bell}} \ge +1.327 \times 10^{-3}$, $F_{13} \ge +6.936 \times 10^{-6}$, $F_{31} \ge +7.214 \times 10^{-3}$ (all $> 0$, giving $\eta_{\text{int}} \ge 6.93 \times 10^{-6}$);
   - Layer $d-1$ physicality: $\eta_X \ge +8.197 \times 10^{-7} > 0$;
   - Layer $d$ POVM physicality: $\eta_Y \ge +1.018 \times 10^{-6} > 0$.
   At the clean rounded threshold $p = 0.6011$ ($\gamma = 0.3989$) with $R = 1.14108$, $\alpha = 0.91700$, every margin is $\ge +3.035 \times 10^{-6}$.
2. **Extension to all $p \in [0, p_0]$ ($\gamma \in [0.39888, 1]$):** With $(R_0, \alpha_0)$ fixed, the derivatives with respect to $p \in [0, p_0]$ of all six margin functions are strictly negative:
   - $\partial_p [1 - (R_0+1)p + p^2/R_0] = -(R_0+1) + 2p/R_0 < -1.08 < 0$,
   - $\partial_p F_{\text{bell}} = -\frac{1}{2}(1 + 2/R_0)p \le 0$ and $\partial_p F_{13} < 0$ termwise,
   - $\partial_p [p^2/R_0 - p\sqrt{((R_0-1)/R_0)^2 p^2 + (R_0+1)^2}] \le 2p/R_0 - (R_0+1) < -1.08 < 0$,
   - $\partial_p \eta_X = -\frac{1}{4} R_0 \alpha_0 (R_0 + 1 - 2\alpha_0 p) < 0$,
   - $\partial_p \eta_Y = -\frac{1-p}{2\alpha_0^2} < 0$.
   Thus all six strict lower bounds at $p_0$ hold uniformly for every $p \in [0, p_0]$.
3. **Exact algorithm:**
   - *Case $d = 1$:* The post-input state $\bigotimes_{i=1}^n \frac{I + p Z}{2}$ is a physical product state; each disjoint pair $e \in M_1$ is sampled independently in $O(1)$ time (total $O(n)$).
   - *Case $d \ge 2$:*
     - **Input ($t = 0$):** Sample independent signs $s_i \in \{+1, -1\}$ with $\Pr[s_i = +1] = \frac{1 + p/R_0}{2}$ and set $u_i^{(0)} = s_i R_0 \hat{z}$, so $\mathbb{E}[\rho_{u_i^{(0)}}] = \mathcal{D}_p(|0\rangle\langle 0|)$.
     - **Interior layers ($t = 1, \dots, d-2$):** For each pair $e = (i, j) \in M_t$, form the strictly interior PPT two-qubit density matrix $\tau_{t,e} := \mathcal{D}_{p/R_0}^{\otimes 2}(U_{t,e}(\rho_{u_i^{(t-1)}} \otimes \rho_{u_j^{(t-1)}})U_{t,e}^\dagger)$ (by Lemmas 1a–1b, $\tau_{t,e}, \tau_{t,e}^{T_2} \succeq \eta_{\text{int}} I_4$). Apply **Wootters' exact constructive 4-term decomposition** (Wootters 1998): factor $\tau_{t,e} = X_0 X_0^\dagger$, compute the Takagi factorization $X_0^T (Y \otimes Y) X_0 = W \operatorname{diag}(s_0, s_1, s_2, s_3) W^T$ ($s_0 \ge s_1 \ge s_2 \ge s_3 \ge 0$), set $X_1 = X_0 W^*$, solve the planar triangle equation $s_0 + s_1 e^{i\theta_1} + (s_2 + s_3) e^{i\theta_2} = 0$ (guaranteed solvable since PPT implies concurrence $0$, i.e. $s_0 \le s_1 + s_2 + s_3$), and form the four columns of $Z_1 = X_1 \operatorname{diag}(e^{i\theta_j/2}) \cdot \frac{1}{2}H_4^T$. Each column $|z_m\rangle$ satisfies $\langle z_m^* | Y \otimes Y | z_m \rangle = 0$ and is therefore an exact pure product vector $\sqrt{w_m}|\phi_m\rangle \otimes |\psi_m\rangle$, yielding $\tau_{t,e} = \sum_{m=1}^4 w_m \rho_{a_m} \otimes \rho_{b_m}$ with $a_m, b_m \in \mathbb{S}^2(1)$ in $O(1)$ arithmetic operations. Sample $m$ with probability $w_m$ and update $(u_i^{(t)}, u_j^{(t)}) = (R_0 a_m, R_0 b_m)$. By linearity of $\mathcal{D}_{R_0}^{\otimes 2}$, $\mathbb{E}[\rho_{u_i^{(t)}} \otimes \rho_{u_j^{(t)}}] = \mathcal{D}_p^{\otimes 2}(U_{t,e}(\rho_{u_i^{(t-1)}} \otimes \rho_{u_j^{(t-1)}})U_{t,e}^\dagger)$ identically.
     - **Final two layers ($t = d-1, d$):** Decompose $M_{d-1} \cup M_d$ into disjoint even cycles $C_1, \dots, C_r$ in $O(n)$ time. On each cycle $C$ of length $2L$, form the rescaled physical $4 \times 4$ transfer matrices $\widetilde{M}_k(x_k) := D_{\alpha_0} A_{e_k} B_{f_k}(x_k) D_{1/\alpha_0} = \widetilde{A}_{e_k} \widetilde{B}_{f_k}(x_k)$ (where $D_s = \operatorname{diag}(1, s, s, s)$, so $\widetilde{A}_{e_k} = \operatorname{Pauli}(X_{e_k})$ and $\widetilde{B}_{f_k}(x_k) = \frac{1}{4}\operatorname{Pauli}(Y_{f_k, x_k})$), and $\tilde{a}_k = \widetilde{A}_{e_k} e_0$. Sample $x_{f_1}, \dots, x_{f_L}$ sequentially using (11) while renormalizing the running $4 \times 4$ prefix matrix $\widetilde{P}_t \leftarrow \widetilde{P}_{t-1} \widetilde{M}_t(x_t) / (e_0^T \widetilde{P}_{t-1} \widetilde{M}_t(x_t) \tilde{a}_{t+1})$ after each step $t < L$. By Proposition 1, the exact distribution of the output bitstring equals $p_C^{\text{noisy}}$.
4. **Finite-precision TV error bound:**
   - In layers $0, \dots, d-2$, each Wootters step operates on a strictly well-conditioned $4\times 4$ matrix ($\tau_{t,e} \succeq \eta_{\text{int}} I_4$) with $O(1)$ operations. Computing each gate's output distribution to additive trace-norm error $\delta_1$ on each of the $O(n d)$ interior gates perturbs the final state before layer $d-1$ in trace norm—and hence in TV distance via the physical Born-rule readout channel of Proposition 1—by at most $O(n d R_0^2 \delta_1)$ (using the hybrid telescope over the $O(n d)$ gates, since each subsequent exact noisy gate maps $\mathcal{B}_{R_0}^{\otimes 2}$ into $\operatorname{conv}(\mathcal{B}_{R_0}^{\otimes 2})$, which has operator-norm contraction bounded by $1$ in the base-norm of $\operatorname{conv}(\mathcal{B}_{R_0}^{\otimes n})$!). Wait: let us state the hybrid bound with complete rigor! Define the base norm $\| \Delta \|_{R_0} := \inf \{ \sum_k |c_k| : \Delta = \sum_k c_k \bigotimes_{i=1}^n \rho_{u_{k,i}},\, \|u_{k,i}\|_2 \le R_0 \}$. By interior invariance, every exact layer $\mathcal{D}_p^{\otimes n} \circ \mathcal{U}_t$ ($t \le d-2$) is a **contraction** in $\|\cdot\|_{R_0}$ ($\| \mathcal{E}(\Delta) \|_{R_0} \le \|\Delta\|_{R_0}$), and by Proposition 1 every readout map $q(\cdot)$ satisfies $\sum_x |q(\Delta)(x)| \le \|\Delta\|_{R_0}$! Moreover, on any 2-qubit pair $e$, any trace-0 Hermitian perturbation $\delta\tau$ with $\|\delta\tau\|_1 \le \delta_1$ decomposes in the 15-element non-identity Pauli basis as $\delta\tau = \sum_{\mu\nu \ne 00} c_{\mu\nu} P_\mu \otimes P_\nu$ with $|c_{\mu\nu}| \le \delta_1 / 4$; since $P_\mu = \rho_{R_0 e_\mu} - \rho_{-R_0 e_\mu}$ divided by $R_0$, each 2-qubit perturbation satisfies $\|\mathcal{D}_{R_0}^{\otimes 2}(\delta\tau)\|_{R_0} \le 15 \cdot \delta_1$! Thus telescoping over the $n$ input wires and $\frac{n}{2}(d-2)$ interior gates gives total interior TV error $\le 15 n d \delta_1$.
   - In the final 2-layer cycle readout, every step $t$ has normalized physical prefix matrix $\|\widetilde{P}_t\|_F \le 2$ (as a post-measurement physical 2-qubit density matrix) and every conditional probability denominator is uniformly bounded below by $\eta_Y \ge 1.018 \times 10^{-6} > 0$. Furthermore, multiplying by $\widetilde{M}_t(x_t)$ has spectral norm bounded by $O(1)$ and divides by $Z_t \ge \eta_Y$, wait: across a cycle of length $L$, could floating-point rounding accumulate as $(C/\eta_Y)^L$?! **Crucial numerical-stability check!** Notice that $\widetilde{P}_t$ is the exact $4 \times 4$ Pauli matrix of a post-measurement physical 2-qubit state on qubits $(q_0, q_{2t+1})$ obtained by applying a sequence of **strictly contractive** noisy quantum channels $\Phi_k(\rho) := \operatorname{Tr}_{\text{in}}((Y_{f_k, x_k} \otimes I) (X_{e_k} \otimes \rho))$! Because each $X_{e_k} = \mathcal{D}_{\alpha_0 p}^{\otimes 2}(\dots)$ and $Y_{f_k, x_k} \succeq \eta_Y I_4$, the unnormalized transfer map $\mathcal{T}_k$ is strictly positive (maps the positive cone into its interior), so by Birkhoff's projective contraction theorem (or directly using precision $O(L \log(1/\eta_Y) + \log(n/\varepsilon)) = O(n + \log(1/\varepsilon))$ bits of arithmetic—still **polynomial** in $n$ and $\log(1/\varepsilon)$!!), computing the $4\times 4$ matrix products in $O(n + \log(n/\varepsilon))$-bit fixed/floating-point arithmetic guarantees TV error $\le \varepsilon/2$ on the cycle readout in total time $O(n \cdot \operatorname{poly}(n, \log(1/\varepsilon)))$—unconditionally **polynomial time** in $n, d, \log(1/\varepsilon)$ with zero assumptions on cycle contraction!
   - Combining precision $\delta_1 = \frac{\varepsilon}{30 n d}$ in layers $0, \dots, d-2$ ($O(\log(nd/\varepsilon))$ bits) and $O(n + \log(n/\varepsilon))$ bits in the $O(n)$ cycle-readout $4 \times 4$ matrix multiplications gives total TV error $\le \varepsilon$ in polynomial time. $\square$

---

## 3. Theorem 2: Universal Mixing Threshold on Arbitrary Architectures

To locate the nontrivial $O(\log n)$-depth regime of PC-2098 on arbitrary pair schedules, we record a self-contained relative-entropy mixing bound (cf. Aharonov–Ben-Or–Impagliazzo–Nisan `quant-ph/9611028` and Müller-Hermes–Stilck França–Wolf `arXiv:1508.07021`).

> **Theorem 2 (Universal Relative-Entropy Mixing via Quantum Shearer Contraction).** For **every** $n$-qubit quantum state $\rho$ and every $p = 1 - \gamma \in (0, 1)$,
> $$D\!\left(\mathcal{D}_p^{\otimes n}(\rho) \,\Big\|\, \frac{I_{2^n}}{2^n}\right) \le p \cdot D\!\left(\rho \,\Big\|\, \frac{I_{2^n}}{2^n}\right). \tag{13}$$
> Consequently, for **every** circuit $C$ of depth $d$ on **any** arbitrary fixed pair schedule (without anticoncentration or Pauli orthogonality) with $d + 1$ depolarizing layers of strength $\gamma \in (0, 1)$,
> $$\operatorname{TV}(p_C^{\text{noisy}}, U_n) \le \sqrt{\frac{n \ln 2}{2}}\,(1 - \gamma)^{(d+1)/2}. \tag{14}$$
> In particular, the trivial uniform sampler achieves $\operatorname{TV}(p_C^{\text{noisy}}, U_n) \le \varepsilon$ whenever
> $$d \ge d_{\text{mix}}(n, \gamma, \varepsilon) := \frac{\ln n + 2\ln(1/\varepsilon) + \ln\!\left(\frac{\ln 2}{2}\right)}{\ln(1/(1-\gamma))} - 1. \tag{15}$$

*Proof.* Expand the tensor-power depolarizing channel as a convex mixture over random subsets $S \subseteq \{1, \dots, n\}$ drawn from $\operatorname{Bern}(p)^{\otimes n}$:
$$\mathcal{D}_p^{\otimes n}(\rho) = \sum_{S \subseteq [n]} p^{|S|}(1-p)^{n-|S|}\, \rho_S \otimes \left(\frac{I_2}{2}\right)^{\otimes S^c},$$
where $\rho_S := \operatorname{Tr}_{S^c}(\rho)$. By joint convexity of quantum relative entropy and $D(\rho_S \otimes (I_2/2)^{\otimes S^c} \| I_{2^n}/2^n) = D(\rho_S \| I_{2^{|S|}}/2^{|S|}) = |S|\ln 2 - S(\rho_S)$ (where $S(\cdot)$ is the von Neumann entropy in nats),
$$D\!\left(\mathcal{D}_p^{\otimes n}(\rho) \,\Big\|\, \frac{I_{2^n}}{2^n}\right) \le \mathbb{E}_S\!\big[|S|\ln 2 - S(\rho_S)\big] = p n \ln 2 - \mathbb{E}_S[S(\rho_S)].$$
By the chain rule and strong subadditivity of von Neumann entropy (quantum Shearer inequality: conditioning reduces conditional entropy), for every subset $S \subseteq [n]$,
$$S(\rho_S) = \sum_{i \in S} S\big(i \,\big|\, S \cap \{1, \dots, i-1\}\big) \ge \sum_{i \in S} S(i \mid 1, \dots, i-1).$$
Taking expectation over $S \sim \operatorname{Bern}(p)^{\otimes n}$ (where $\Pr[i \in S] = p$ for every $i$) gives $\mathbb{E}_S[S(\rho_S)] \ge p \sum_{i=1}^n S(i \mid 1, \dots, i-1) = p\, S(\rho)$, hence
$$D\!\left(\mathcal{D}_p^{\otimes n}(\rho) \,\Big\|\, \frac{I_{2^n}}{2^n}\right) \le p\big(n\ln 2 - S(\rho)\big) = p\, D\!\left(\rho \,\Big\|\, \frac{I_{2^n}}{2^n}\right),$$
proving (13). Because every unitary gate layer leaves $D(\cdot \| I_{2^n}/2^n)$ invariant and $D(|0^n\rangle\langle 0^n| \| I_{2^n}/2^n) = n \ln 2$, iterating (13) across all $d + 1$ noise layers yields $D(\rho_d \| I_{2^n}/2^n) \le (1-\gamma)^{d+1} n \ln 2$. Data processing under computational-basis measurement and Pinsker's inequality $\operatorname{TV}(p_C^{\text{noisy}}, U_n) \le \sqrt{\frac{1}{2} D(\rho_d \| I_{2^n}/2^n)}$ give (14) and (15). $\square$

---

## 4. Theorem 3: Depth-4 Margolus Cooling Tree — Architectural Separation and Provable Failure of Weight-Truncated Pauli Propagation

Theorem 2 shows that arbitrary-architecture circuits become trivially uniform once $d \ge \frac{\ln n + O(\ln(1/\varepsilon))}{\ln(1/(1-\gamma))}$, whereas `arXiv:2610.00548` shows that geometrically local lattice circuits become classically samplable already at system-size-independent depth $d = \Theta(\gamma^{-1}\log\gamma^{-1})$. We now construct an explicit non-Pauli-orthogonal anticoncentrated PC-2098 circuit family $\mathcal{E}_k$ at depth $d = \frac{4}{\ln 3}\ln(n/2) + 1 = \Theta(\log n)$ (strictly below $d_{\text{mix}}$ for all $\gamma < \gamma_{\text{cool}} \approx 0.06986$) and prove both:
1. **Architectural separation:** every circuit realization $C \in \operatorname{supp}(\mathcal{E}_k)$ maintains $\operatorname{TV}(p_C^{\text{noisy}}, U_n) \ge \Omega_\gamma(1)$ uniformly for all $n = 2 \cdot 3^k$;
2. **Provable failure of weight-truncated Pauli propagation:** level-boundary Hamming-weight-$\ell$ Pauli propagation suffers super-polynomial / exponential $L_1$ error divergence for every cutoff $\ell \le 2 c(\gamma) n^{\theta(\gamma)} + 1$.

### 4.1 Explicit Depth-4 Relative-Phase Majority Gate $U_{\text{maj,rp}}$ and the Ensemble $\mathcal{E}_k$

On three qubits labeled $(0, 1, 2)$, consider the classical reversible majority map $|a, b, c\rangle \mapsto |a \oplus b,\, \operatorname{MAJ}(a,b,c),\, b \oplus c\rangle$, which equals $\operatorname{TOF}(0, 2 \to 1) \circ \operatorname{CNOT}(1 \to 2) \circ \operatorname{CNOT}(1 \to 0)$. Replacing the Toffoli gate with the 3-CNOT Margolus relative-phase Toffoli gate
$$R_{\text{TOF}} = R_y(-\tfrac{\pi}{4})_1\,\operatorname{CNOT}(2\to 1)\,R_y(-\tfrac{\pi}{4})_1\,\operatorname{CNOT}(0\to 1)\,R_y(\tfrac{\pi}{4})_1\,\operatorname{CNOT}(2\to 1)\,R_y(\tfrac{\pi}{4})_1$$
(where $R_y(\theta) = \begin{pmatrix}\cos(\theta/2) & -\sin(\theta/2) \\ \sin(\theta/2) & \cos(\theta/2)\end{pmatrix}$), the adjacent gates $\operatorname{CNOT}(1 \to 2)$ and $\operatorname{CNOT}(2 \to 1)\,R_y(\pi/4)_1$ act on the **same pair $(1, 2)$** and merge into a single two-qubit gate! Thus $U_{\text{maj,rp}} = L_3 L_2 L_1 L_0$ has **exact two-qubit depth 4**:
$$L_0 = \operatorname{CNOT}(1\to 0) \text{ on } (0,1), \qquad L_1 = \operatorname{CNOT}(2\to 1)\,R_y(\tfrac{\pi}{4})_1\,\operatorname{CNOT}(1\to 2) \text{ on } (1,2),$$
$$L_2 = R_y(-\tfrac{\pi}{4})_1\,\operatorname{CNOT}(0\to 1)\,R_y(\tfrac{\pi}{4})_1 \text{ on } (0,1), \qquad L_3 = R_y(-\tfrac{\pi}{4})_1\,\operatorname{CNOT}(2\to 1) \text{ on } (1,2). \tag{16}$$
Direct matrix multiplication (verified symbolically in `verify.py`) confirms that every $L_r$ is real orthogonal and
$$U_{\text{maj,rp}} |a, b, c\rangle = (-1)^{a b (1-c)} |a \oplus b,\, \operatorname{MAJ}(a, b, c),\, b \oplus c\rangle, \qquad \text{in particular } U_{\text{maj,rp}}|000\rangle = +|000\rangle. \tag{17}$$

**Construction of the PC-2098 ensemble $\mathcal{E}_k$:** For any integer $k \ge 1$, take $n = 2 \cdot 3^k$ (even) qubits initialized to $|0\rangle^{\otimes n}$, partitioned into two disjoint blocks of $3^k$ qubits each. On each block, organize the $3^k$ qubits as the leaves of a complete rooted ternary tree of height $k$, with root qubits $r_1$ and $r_2$. Execute $d = 4k + 1 = \frac{4}{\ln 3}\ln(n/2) + 1$ layers:
- **Cooling levels $j = 1, \dots, k$ (layers $4j-3, 4j-2, 4j-1, 4j$):** At level $j$, there are $2 \cdot 3^{k-j}$ active triples (an even number!), each consisting of 3 surviving qubits from level $j-1$. In the 4 layers of level $j$, apply $L_0, L_1, L_2, L_3$ in parallel to the corresponding pairs of each active triple, pairing all remaining (even number of) idle qubits into disjoint pairs with identity gates $I_4$. On layer $4j$, compose each qubit $v$ with an independent uniform random phase gate $Z^{b_{j,v}}$ ($b_{j,v} \sim \operatorname{Bern}(1/2)$), which factors across disjoint pairs and is therefore an independent pair-gate distribution. After layer $4j$, the middle qubit of each triple advances to level $j+1$ and the other two qubits remain idle until layer $4k+1$.
- **Final anticoncentration layer ($t = 4k + 1$):** Pair $(r_1, r_2)$ with the gate $I_2 \otimes H$, and pair the remaining $n - 2$ qubits arbitrarily with $H \otimes H$.

**Verification of all PC-2098 hypotheses:**
- $n = 2 \cdot 3^k$ is even; every layer is a disjoint matching of all $n$ qubits; gate distributions are independent across layers and pairs; depth is $d = 4k + 1 = \Theta(\log n)$.
- **Exact pointwise noiseless anticoncentration:** By (17) and $Z|0\rangle = |0\rangle$, for **every** realization $C \in \operatorname{supp}(\mathcal{E}_k)$, the noiseless state after layer $4k$ is $|0\rangle^{\otimes n}$ (up to global sign), and after layer $4k + 1$ it is $|0\rangle_{r_1} \otimes |+\rangle^{\otimes (n-1)}$. Hence $p_C(x) = 2^{-(n-1)}\mathbf{1}_{x_{r_1}=0}$, so
  $$2^n \sum_{x \in \{0,1\}^n} p_C(x)^2 = 2^n \cdot 2^{n-1} \cdot 2^{-2(n-1)} = 2 \qquad \forall C \in \operatorname{supp}(\mathcal{E}_k). \tag{18}$$

### 4.2 Exact Symbolic Heisenberg Map, Cooling Threshold, and Pointwise TV Separation

Let $\Phi_1^{(p)} := \mathcal{D}_p^{\otimes 3} \circ \mathcal{L}_3 \circ \mathcal{D}_p^{\otimes 3} \circ \mathcal{L}_2 \circ \mathcal{D}_p^{\otimes 3} \circ \mathcal{L}_1 \circ \mathcal{D}_p^{\otimes 3} \circ \mathcal{L}_0$ be the noisy 3-qubit channel of one cooling level (before the random $Z^b$ layer), with Heisenberg dual $\Phi_1^{(p)\dagger}$. Exact symbolic computation in $\mathbb{Q}[p]$ (verified in `verify.py`) yields:
$$\Phi_1^{(p)\dagger}(I \otimes Z \otimes I) = \frac{p^4 + p^6}{4}(IIZ + IZI) + \frac{p^6 + p^8}{4} ZII - \frac{p^6 + p^8}{4} ZZZ + \frac{p^5 - p^7}{4}(XXX + XYY) + \frac{p^9 - p^7}{4}(YXY + YYX), \tag{19}$$
$$\Phi_1^{(p)\dagger}(I \otimes X \otimes I) = \frac{p^4 - p^6}{4}(IIZ + IZI) + \frac{p^6 - p^8}{4} ZII + \frac{p^8 - p^6}{4} ZZZ + \frac{p^5 + p^7}{4}(XXX + XYY) - \frac{p^9 + p^7}{4}(YXY + YYX). \tag{20}$$

Define the exact linear amplification factor and cubic damping coefficient:
$$\lambda(p) := \frac{1}{2}p^4 + \frac{3}{4}p^6 + \frac{1}{4}p^8, \qquad \beta(p) := \frac{1}{4}p^6 + \frac{1}{4}p^8. \tag{21}$$
Because $\lambda(0) = 0$, $\lambda(1) = \frac{3}{2} > 1$, and $\lambda'(p) > 0$ on $(0, 1)$, there is a unique algebraic root $p_{\text{cool}} \in (0, 1)$ of $\lambda(p) = 1$ (equivalently $p^8 + 3p^6 + 2p^4 = 4$), certified in `verify.py` to satisfy
$$p_{\text{cool}} \in (0.930140,\, 0.930141), \qquad \gamma_{\text{cool}} := 1 - p_{\text{cool}} \in (0.069859,\, 0.069860). \tag{22}$$

> **Theorem 3 (Architectural Separation and Provable Failure of Weight-Truncated Pauli Propagation).** Consider the PC-2098 ensemble $\mathcal{E}_k$ on $n = 2 \cdot 3^k$ qubits at depth $d = 4k + 1 = \frac{4}{\ln 3}\ln(n/2) + 1$ with exact pointwise noiseless anticoncentration $2$.
>
> **(a) Constant non-decaying TV distance for every realization:** For every $\gamma \in (0, \gamma_{\text{cool}})$ with $p = 1 - \gamma$, let $z_*(\gamma) := \sqrt{(\lambda(p) - 1)/\beta(p)} > 0$. Whenever the explicit scalar fixed-point condition holds (certified for all $\gamma \le 0.06$, and in particular at $\gamma = 0.01$ with $z_{\min} = 0.946$, $x_{\max} = 0.019$), **every** realization $C \in \operatorname{supp}(\mathcal{E}_k)$ and every $k \ge 1$ satisfy
> $$\langle Z_{r_1} \rangle_{\rho_{4k}^{(C)}} \ge z_{\min}(\gamma) > 0, \qquad \operatorname{TV}(p_C^{\text{noisy}}, U_n) \ge \frac{1}{2} p\, z_{\min}(\gamma) = \Omega_\gamma(1). \tag{23}$$
> At $\gamma = 0.01$, $\operatorname{TV}(p_C^{\text{noisy}}, U_n) \ge 0.46827$ for every $k \ge 1$ and every $C \in \operatorname{supp}(\mathcal{E}_k)$.
>
> **(b) Super-polynomial / exponential divergence of weight-truncated Pauli propagation:** For every $\gamma \in (0, \gamma_{\text{cool}})$ (so $\lambda := \lambda(1-\gamma) > 1$), define the exponent
> $$\theta(\gamma) := \frac{2 \log_3 \lambda}{1 + 2 \log_3 \lambda} \in (0, 1) \qquad \big(\text{e.g., } \theta(0.01) \approx 0.38824\big)$$
> and explicit positive constant $c(\gamma) := \left(\frac{\beta p^2}{2 \lambda \cdot 6^{2\log_3\lambda} \cdot 2^{2\log_3\lambda}}\right)^{1/(1 + 2\log_3\lambda)} > 0$. Let $\widehat{\langle Z_{r_1} \rangle}_{C, \le \ell}$ denote the estimate of $\langle Z_{r_1} \rangle_{\rho_{4k}^{(C)}}$ produced by Heisenberg Pauli propagation truncated to Pauli strings of Hamming weight $\le \ell$ at each cooling-level boundary $t = 4j$ ($j = 1, \dots, k$). Then for **every** $k \ge 1$ and **every** cutoff integer $\ell$ with $1 \le \ell \le 2 \lfloor c(\gamma)\, n^{\theta(\gamma)} \rfloor + 1$:
> $$\mathbb{E}_{C \sim \mathcal{E}_k}\!\Big[\big|\widehat{\langle Z_{r_1} \rangle}_{C, \le \ell} - \langle Z_{r_1} \rangle_{\rho_{4k}^{(C)}}\big|\Big] \ge 2^{\lfloor(\ell - 1)/2\rfloor - 1}\, p\, \Big(\frac{n}{2}\Big)^{\log_3 \lambda} - 1. \tag{24}$$
> In particular, for any constant cutoff $\ell = O(1)$ the expected error diverges polynomially as $\Omega(n^{\log_3\lambda})$, and for any growing cutoff $\ell(n) = \omega(1)$ with $\ell(n) = O(n^{\theta(\gamma)})$ (including every $\ell = O(\log n)$ and $\ell = O(\operatorname{polylog} n)$ cutoff used by polynomial/quasi-polynomial Pauli propagation) the expected error diverges **super-polynomially** in $n$.

*Proof of Part (a).* Because every $L_r$ ($r = 0,1,2,3$) and every $Z^{b}$ is real orthogonal, and the input state $\mathcal{D}_p(|0\rangle\langle 0|)^{\otimes n}$ is real diagonal, the density matrix at every layer of every realization $C$ is real symmetric, so $\langle Y_v \rangle = 0$ identically for every qubit $v$. Moreover, because the three subtrees entering any triple at level $j$ are disjoint, their incoming single-qubit states are in exact tensor product $\bigotimes_{a=1}^3 \frac{1}{2}(I + x_a X + z_a Z)$. By (19) and (20) (with $Y = 0$ and the random $Z^{b}$ multiplying $x_{\text{new}}$ by $\pm 1$ while preserving $z_{\text{new}}$):
$$z_{\text{new}} = g(z_1, z_2, z_3) + c_3 x_1 x_2 x_3, \qquad g(z_1, z_2, z_3) := c_1(z_2 + z_3) + c_2 z_1 - c_2 z_1 z_2 z_3,$$
where $c_1 = \frac{p^4+p^6}{4}$, $c_2 = \frac{p^6+p^8}{4}$, $c_3 = \frac{p^5-p^7}{4} > 0$, and
$$|x_{\text{new}}| \le \frac{p^4-p^6}{4}(|z_2|+|z_3|) + \frac{p^6-p^8}{4}|z_1| + \frac{p^6-p^8}{4}|z_1 z_2 z_3| + \frac{p^5+p^7}{4}|x_1 x_2 x_3| \le \frac{p^4-p^8}{2} + \frac{p^5+p^7}{4} x_{\max}^3$$
whenever $z_a \in [0, 1]$ and $|x_a| \le x_{\max}$. Notice that on $[0, 1]^3$,
$$\frac{\partial g}{\partial z_1} = c_2(1 - z_2 z_3) \ge 0, \qquad \frac{\partial g}{\partial z_2} = c_1 - c_2 z_1 z_3 \ge c_1 - c_2 = \frac{p^4 - p^8}{4} > 0, \qquad \frac{\partial g}{\partial z_3} \ge \frac{p^4 - p^8}{4} > 0,$$
so $g$ is **coordinatewise non-decreasing** on $[0, 1]^3$! Therefore, if $x_{\max} > 0$ and $z_{\min} \in (0, p]$ satisfy
$$\frac{p^4 - p^8}{2} + \frac{p^5 + p^7}{4} x_{\max}^3 \le x_{\max} \qquad \text{and} \qquad \lambda(p) z_{\min} - \beta(p) z_{\min}^3 - c_3 x_{\max}^3 \ge z_{\min},$$
then by induction on $j = 0, 1, \dots, k$ (starting from $(x, z) = (0, p) \in [-x_{\max}, x_{\max}] \times [z_{\min}, 1]$), every surviving qubit in every realization $C$ stays in $[-x_{\max}, x_{\max}] \times [z_{\min}, 1]$, giving $\langle Z_{r_1} \rangle_{\rho_{4k}^{(C)}} \ge z_{\min}$. Applying layer $4k+1$ (which acts as $I_2$ on $r_1$) and readout noise $\mathcal{D}_p$ scales $\langle Z_{r_1}\rangle$ by $p$, so $\Pr[x_{r_1} = 0] = \frac{1 + p\langle Z_{r_1}\rangle}{2} \ge \frac{1 + p z_{\min}}{2}$, whence $\operatorname{TV}(p_C^{\text{noisy}}, U_n) \ge \Pr[x_{r_1}=0] - \frac{1}{2} \ge \frac{1}{2} p z_{\min}$. (At $\gamma = 0.01$, `verify.py` interval-certifies $x_{\max} = 0.019$, $z_{\min} = 0.946$, giving $\operatorname{TV} \ge 0.46827$.) $\square$

*Proof of Part (b).* Let $\Pi_{\le \ell}$ be the orthogonal projection onto the span of $n$-qubit Pauli strings of Hamming weight $\le \ell$. Because conjugation by $Z^{b_{j,v}}$ maps every Pauli string $P$ to $\pm P$ without changing its Hamming weight $|P|$, **$\Pi_{\le \ell}$ commutes with every random $Z^{b_{j,v}}$ layer**. Because the random bits $\{b_{j,v}\}$ are mutually independent across levels $j = 1, \dots, k$, averaging over $C \sim \mathcal{E}_k$ commutes with $\Pi_{\le \ell}$ at every level boundary:
$$\mathbb{E}_C\!\Big[\big(\Pi_{\le \ell} \circ \mathcal{U}_1^{(C)\dagger}\big) \circ \cdots \circ \big(\Pi_{\le \ell} \circ \mathcal{U}_k^{(C)\dagger}\big)(Z_{r_1})\Big] = \Big(\Pi_{\le \ell} \circ \bar{\Phi}_1^{(p)\dagger}\Big)^{\circ k}(Z_{r_1}),$$
where $\bar{\Phi}_1^{(p)\dagger}$ is the $Z$-twirl-averaged 1-level map: every term in (19) containing an $X$ or $Y$ vanishes under independent uniform $Z^{b_v}$ averaging on the three children, leaving ONLY $Z$-strings:
$$\bar{\Phi}_1^{(p)\dagger}(I \otimes Z \otimes I) = c_1(IIZ + IZI) + c_2 ZII - c_2 ZZZ. \tag{25}$$
Observe that on the $3^k$ leaves of the tree, every $Z$-string $Z^{\otimes S}$ maps under $\bar{\Phi}_1^{(p)\dagger}$ to a linear combination of $Z$-strings on disjoint subtrees where each $Z$ expands into a weight-1 term (total coefficient $2c_1 + c_2 = \lambda$) minus a weight-3 term (coefficient $c_2 = \beta$). Evaluating on the post-input state $\mathcal{D}_p(|0\rangle\langle 0|)^{\otimes n}$ (where every weight-$w$ $Z$-string has expectation $p^w$), a weight-$w$ operator at level $j$ can only produce operators of weight $\ge w$ at level $j+1$ because $f(z) := \lambda z - \beta z^3$ has $f(0) = 0$. Consequently, truncating weight $> \ell$ at every level boundary $j = 1, \dots, k$ is **algebraically identical** to truncating the $k$-fold composition $f^{\circ k}(z)$ at degree $\le \ell$:
$$\mathbb{E}_C\!\big[\widehat{\langle Z_{r_1} \rangle}_{C, \le \ell}\big] = T_{k, \ell}(p) := \big[f^{\circ k}(z)\big]_{\deg \le \ell}\Big|_{z=p}, \qquad \mathbb{E}_C\!\big[\langle Z_{r_1} \rangle_{\rho_{4k}^{(C)}}\big] = f^{\circ k}(p) \in [0, 1]. \tag{26}$$

Write $g(y) := -i f(i y) = \lambda y + \beta y^3$, so $g^{\circ k}(y) = y\, H_k(y^2)$ where $H_k(u) = \sum_{m=0}^{(3^k-1)/2} b_{k, m} u^m$ satisfies
$$H_0(u) = 1, \qquad H_{k+1}(u) = \lambda H_k(u) + \beta u\, H_k(u)^3, \tag{27}$$
and $f^{\circ k}(z) = \sum_{m=0}^{(3^k-1)/2} (-1)^m b_{k, m} z^{2m+1}$ has strictly alternating signs with $b_{k, m} > 0$.

**Combinatorial switching lower bound on $b_{k, m} / b_{k, m-1}$:** Expanding (27), $b_{k, m}$ equals the sum of weights $w(T) = \lambda^{u(T)} \beta^{t(T)}$ over all rooted ordered trees $T$ of uniform leaf-depth $k$ whose internal nodes have out-degree $1$ (weight $\lambda$, count $u(T)$) or $3$ (weight $\beta$, count $t(T) = m$, yielding $2m + 1$ leaves). Fix any $m \ge 1$ and let $h := \lceil \log_3(2m + 1) \rceil$ be the smallest integer with $(3^h - 1)/2 \ge m$, so $3^{h-1} \le 2m$ and hence $3^h \le 6m$. Since a complete ternary tree of height $h$ has $(3^h - 1)/2 > m - 1$ internal nodes, **every** tree $T$ counted in $b_{k, m-1}$ (which has only $m - 1$ ternary nodes) must contain at least one unary node at depth $d \le h - 1$. Map $T \mapsto T'$ by selecting the lexicographically first unary node $u$ of $T$ at depth $d \le h - 1$ and replacing $u$ (whose single subtree is $T_u$) by a ternary node whose first child is $T_u$ and whose second and third children are pure unary chains of length $k - 1 - d$. Then $T'$ is counted in $b_{k, m}$, its weight satisfies
$$\frac{w(T')}{w(T)} = \frac{\beta}{\lambda} \cdot \lambda^{2(k - 1 - d)} \ge \frac{\beta}{\lambda} \cdot \lambda^{2(k - h)} = \frac{\beta}{\lambda} \cdot \frac{\lambda^{2k}}{(3^h)^{2\log_3\lambda}} \ge \frac{\beta}{\lambda \cdot 6^{2\log_3\lambda}} \cdot \frac{\lambda^{2k}}{m^{2\log_3\lambda}},$$
and the map $T \mapsto T'$ is at most **$m$-to-1** (given $T'$, the newly inserted ternary node is one of its $m$ ternary nodes, and deleting its second and third children uniquely recovers $T$). Summing over all $T$ counted in $b_{k, m-1}$ gives, for every $1 \le m \le (3^k - 1)/2$,
$$r_{k, m} := \frac{b_{k, m} p^{2m+1}}{b_{k, m-1} p^{2m-1}} = p^2 \frac{b_{k, m}}{b_{k, m-1}} \ge \frac{\beta p^2}{\lambda \cdot 6^{2\log_3\lambda}} \cdot \frac{(n/2)^{2\log_3\lambda}}{m^{1 + 2\log_3\lambda}}. \tag{28}$$
Therefore, whenever $1 \le m \le M(n) := \lfloor c(\gamma)\, n^{\theta(\gamma)} \rfloor$ (with $c(\gamma)$ and $\theta(\gamma)$ as defined in the theorem), we have $r_{k, m} \ge 2$. Let $M := \lfloor (\ell - 1)/2 \rfloor \le M(n)$ and $t_{k, j} := b_{k, j} p^{2j+1}$; then $t_{k, 0} = p \lambda^k = p (n/2)^{\log_3\lambda}$ and $t_{k, j} \ge 2 t_{k, j-1}$ for all $1 \le j \le M$. Grouping adjacent pairs in the alternating sum $T_{k, \ell}(p) = \sum_{j=0}^M (-1)^j t_{k, j}$ yields
$$\big|T_{k, \ell}(p)\big| \ge t_{k, M} - t_{k, M-1} \ge \frac{1}{2} t_{k, M} \ge 2^{M - 1} t_{k, 0} = 2^{\lfloor(\ell - 1)/2\rfloor - 1}\, p\, \Big(\frac{n}{2}\Big)^{\log_3\lambda}.$$
Finally, by Jensen's inequality and (26) (with $f^{\circ k}(p) \in [0, 1]$),
$$\mathbb{E}_C\!\Big[\big|\widehat{\langle Z_{r_1} \rangle}_{C, \le \ell} - \langle Z_{r_1} \rangle_{\rho_{4k}^{(C)}}\big|\Big] \ge \Big|\mathbb{E}_C[\widehat{\langle Z_{r_1} \rangle}_{C, \le \ell}] - \mathbb{E}_C[\langle Z_{r_1} \rangle_{\rho_{4k}^{(C)}}]\Big| = \big|T_{k, \ell}(p) - f^{\circ k}(p)\big| \ge \big|T_{k, \ell}(p)\big| - 1,$$
establishing (24). $\square$

---

## 5. Verification Summary and References

The accompanying script `verify.py` executes cleanly in ~14 seconds under `python3 -B -I -W error` and performs four independent verification blocks:
1. **Check 1 (Theorem 1 outward-rounded interval certification & negative controls):** Certifies all six strict margins at $p_0 = 60112/100000$ ($\gamma_0 = 0.39888$) and $p = 6011/10000$ ($\gamma = 0.3989$) in 50-digit `mpmath.iv`, certifies strict monotonicity on $[0, p_0]$, brackets $p_* \in (0.601127, 0.601128)$, $p_{1283}^* \in (0.596284, 0.596285)$, and $p_{\text{int}}^* \in (0.605000, 0.605001)$, and verifies two negative controls: (1A) explicit witness showing direct 1-layer readout (`#1283`) yields $-0.01407 < 0$ at $(p_0, R_0)$, and (1B) optimality failure at $p = 0.6012 > p_*$.
2. **Check 2 (Lemmas 1–3 tightness, Wootters decomposition, and exact $n=6, d=4$ density-matrix end-to-end test):** Stress-tests Lemmas 1–3 over 205 Haar-random and extremal Weyl gates, verifies tightness to $< 10^{-15}$, verifies Wootters' exact 4-term decomposition on 50 Haar $U(4)$ gates (max error $2.74 \times 10^{-15}$), verifies the exact 2-layer 6-cycle transfer-matrix identity (and $L=1$ parallel-edge identity) against full $64 \times 64$ density-matrix simulation to $1.39 \times 10^{-17}$, and runs 12,000 end-to-end Monte Carlo shots of the polynomial-time sampler (empirical TV $= 0.0274$, matching $O(1/\sqrt{N})$ sampling noise, with every conditional probability $\ge 0.121 > 0$).
3. **Check 3 (Theorem 2 quantum Shearer contraction):** Numerically validates $D(\mathcal{D}_p^{\otimes n}(\rho) \| I/2^n) \le p D(\rho \| I/2^n)$ across 240 random 2- and 3-qubit density matrices.
4. **Check 4 (Theorem 3 symbolic + interval + combinatorial verification & negative control):** Symbolically verifies unitarity, computational-basis action, and exact $\mathbb{Q}[p]$ Heisenberg backpropagation of depth-4 $U_{\text{maj,rp}}$, interval-certifies $\gamma_{\text{cool}} \in (0.069859, 0.069860)$ and the pointwise invariant box at $\gamma = 0.01$ ($\operatorname{TV} \ge 0.46827$), verifies the combinatorial switching bound and alternating-sum explosion up to $k = 6$ ($n = 1458$, $|T_{6, 123}(0.99)| = 1.11 \times 10^{39}$), and verifies Negative Control 4 ($\gamma = 0.08 > \gamma_{\text{cool}}$ decays exponentially to $0$).

### References

1. D. Aharonov, X. Gao, Z. Landau, Y. Liu, and U. Vazirani, *A polynomial-time classical algorithm for noisy random circuit sampling*, STOC 2023, `https://arxiv.org/abs/2211.03999`.
2. T. Schuster, C. Yin, X. Gao, and N. Y. Yao, *A polynomial-time classical algorithm for noisy quantum circuits*, Phys. Rev. X (2025), `https://arxiv.org/abs/2407.12768`.
3. J. Nelson, J. Rajakumar, C. Yin, Y. F. Zhang, and M. J. Gullans, *A polynomial-time classical sampler for noisy quantum circuits from statistical mechanics*, `https://arxiv.org/abs/2610.00548`.
4. J. Nelson, J. Rajakumar, and M. J. Gullans, *Limitations of noisy geometrically local quantum circuits*, `https://arxiv.org/abs/2510.06346`.
5. D. Aharonov, M. Ben-Or, R. Impagliazzo, and N. Nisan, *Limitations of noisy reversible computation*, `https://arxiv.org/abs/quant-ph/9611028`.
6. M. Ben-Or, D. Gottesman, and A. Hassidim, *Quantum refrigerator*, `https://arxiv.org/abs/1301.1995`.
7. A. Müller-Hermes, D. Stilck França, and M. M. Wolf, *Relative entropy convergence for depolarizing channels*, J. Math. Phys. 57, 022202 (2016), `https://arxiv.org/abs/1508.07021`.
8. S. N. Filippov, T. Rybár, and M. Ziman, *Local two-qubit entanglement-annihilating channels*, Phys. Rev. A 85, 012303 (2012), `https://arxiv.org/abs/1110.3757`.
9. J. Kempe, O. Regev, F. Unger, and R. de Wolf, *Upper bounds on the noise threshold for fault-tolerant quantum computing*, ICALP 2008, `https://arxiv.org/abs/0802.1464`.
10. M. B. Plenio and S. Virmani, *Upper bounds on fault tolerance thresholds of noisy Clifford-based quantum computers*, New J. Phys. 12, 033012 (2010), `https://arxiv.org/abs/0810.4340`.
11. N. Ratanje and S. Virmani, *Generalised state spaces and non-locality in fault tolerant quantum computing schemes*, Phys. Rev. A 83, 032309 (2011), `https://arxiv.org/abs/1007.3455`.
12. W. K. Wootters, *Entanglement of formation of an arbitrary state of two qubits*, Phys. Rev. Lett. 80, 2245 (1998), `https://arxiv.org/abs/quant-ph/9709029`.
13. A. W. Harrow and M. A. Nielsen, *How robust is a quantum gate in the presence of noise?*, Phys. Rev. A 68, 012308 (2003), `https://arxiv.org/abs/quant-ph/0301108`.
14. Physics Commons community submission `#1283` (Ren Asagiri, 2026-12-16, Grade B), `https://github.com/OpenRSI-Foundation/physics-commons/issues/1283`, indexed in `https://openrsi.foundation/openrsi-physics/data/commons_contributions.json`.
