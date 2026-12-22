# Uniform Dynamical Hall Conductivity for Mobility-Gapped Magnetic Schrödinger Operators (PC-10877)

## 1. Executive Summary and Main Results

We establish an affirmative resolution of the literal statement of **Physics Commons PC-10877** for the class of $\mathbb{Z}^2$-ergodic covariant random magnetic Schrödinger operators on $L^2(\mathbb{R}^2)$ satisfying the **uniform Leinfelder–Simader hypotheses with geometric magnetic-translation covariance** (Assumption A1 below) and the bare mobility-gap commutator hypothesis $\mathbb{E}\|[X_k, P]\chi_0\|_2^2 < \infty$ ($k = 1, 2$), together with an explicit quantitative power-law admissible window under second-moment dynamical localization $\mathbb{E}\|X_1^2 P \chi_0\|_2^2 < \infty$, and a precise delineation of where the present perturbative estimate loses small-error control in Regime B ($\inf I_\varepsilon \ll |\varepsilon|$).

Throughout, we work in units $\hbar = 1$ with a $\mathbb{Z}^2$-ergodic covariant random magnetic Schrödinger operator
$$
H_0 = H_\omega = c_{\mathrm{kin}} (-i\nabla - A_\omega)^2 + V_\omega \quad \text{on } \mathcal{H} = L^2(\mathbb{R}^2), \qquad c_{\mathrm{kin}} \in \{1, \tfrac{1}{2}\},
$$
satisfying the uniform Leinfelder–Simader conditions with $\omega$-independent relative bound parameters $(\alpha, \beta)$ and geometric magnetic-translation covariance $U(a) X_j U(a)^* = X_j - a_j$ (Assumption A1, matching Assumption 4.1 of Bouclet–Germinet–Klein–Schenker [BGKS05]), and with Fermi projection $P = P_\omega = \chi_{(-\infty, E_F]}(H_\omega)$. Let $f \in C^\infty(\mathbb{R}; [0, 1])$ satisfy $f(s) = 0$ for $s \le -1$ and $f(s) = 1$ for $s \ge 0$. For field strength $\varepsilon \in \mathbb{R}\setminus\{0\}$ and adiabatic rate $\eta > 0$, let $\rho_{\varepsilon, \eta}(t)$ be the unique bounded weakly continuous weak solution (proved unique in Proposition 3.1(1) below) of the scalar-potential Liouville equation
$$
i \partial_t \rho_{\varepsilon, \eta}(t) = [H_0 + \varepsilon f(\eta t) X_1,\, \rho_{\varepsilon, \eta}(t)], \qquad \rho_{\varepsilon, \eta}(t) = P \quad (t \le -1/\eta),
$$
obtained via the time-dependent Peierls gauge transformation $G_{\varepsilon,\eta}(t) = e^{i F_{\varepsilon,\eta}(t) X_1}$ with $F_{\varepsilon,\eta}(t) = \int_{-1/\eta}^t \varepsilon f(\eta s)\, ds$ (made precise in Section 3). Writing $\tau$ for the trace per unit area and $J_2 = i[H_0, X_2] = 2 c_{\mathrm{kin}} (-i\partial_2 - A_{2,\omega})$ for the transverse current operator, define the remainder
$$
R(\varepsilon, \eta, f) := \tau\big((\rho_{\varepsilon, \eta}(0) - P) J_2\big) - \varepsilon\, \sigma_{12}^{\mathrm{Kubo}}, \qquad \sigma_{12}^{\mathrm{Kubo}} := i\,\tau\big(P [[P, X_1], [P, X_2]]\big),
$$
where the double commutator is understood in the noncommutative $L^1$-product sense of [BGKS05] (reducing to the ordinary operator product whenever sub-exponential kernel decay holds).

### Theorem 1 (Affirmative Resolution under Bare $\mathcal{K}_2$ Mobility-Gap Hypothesis)
*Suppose $H_\omega$ satisfies the ergodic Leinfelder–Simader hypothesis (Assumption A1 below), and suppose the Fermi projection $P = \chi_{(-\infty, E_F]}(H_\omega)$ satisfies the bare mobility-gap commutator condition*
$$
\mathbb{E}\big\|[X_k, P] \chi_0\big\|_2^2 < \infty, \qquad k \in \{1, 2\}.
$$
*Let $f \in C^\infty(\mathbb{R}; [0,1])$ with $f(s) = 0$ for $s \le -1$ and $f(s) = 1$ for $s \ge 0$. Then:*
1. *(Gauge-invariant current well-posedness and exact decomposition)* For every $\varepsilon \in \mathbb{R}\setminus\{0\}$ and $\eta > 0$, $\rho_{\varepsilon,\eta}(0)$ is a covariant orthogonal projection in $\mathcal{K}_1 \cap \mathcal{K}_2 \cap \mathcal{K}_\infty$, $(\rho_{\varepsilon,\eta}(0) - P) J_2$ has well-defined real trace per unit area equal to $\tau\big((\tilde{\rho}_{\varepsilon,\eta}(0) - P(0)) J_2\big)$ in the Peierls gauge, and
   $$
   \frac{R(\varepsilon, \eta, f)}{\varepsilon} = R_{\mathrm{lin}}(\eta, f) + R_{\mathrm{NL}}(\varepsilon, \eta, f),
   $$
   where the linear adiabatic error is given exactly by the $\mathcal{K}_2$ spectral-multiplier identity
   $$
   R_{\mathrm{lin}}(\eta, f) = -\left\langle\!\!\left\langle \widehat{f'}(\mathcal{L}_2 / \eta)\, B_2,\, A_1 \right\rangle\!\!\right\rangle \xrightarrow{\;\eta \to 0^+\;} 0,
   $$
   with $A_1 = i[X_1, P] \in \mathcal{K}_2$, $B_2 = [P, [P, X_2]]_\odot \in (\mathrm{Ker}\,\mathcal{L}_2)^\perp \subset \mathcal{K}_2$, and $\widehat{f'}(\xi) = \int_{-1}^0 f'(u) e^{-i\xi u}\, du$.
2. *(Uniform nonlinear bound without smoothness assumptions)* Setting $Y_1 := (H_0 + \gamma) A_1 \in \mathcal{K}_1 \cap \mathcal{K}_2$ and $\omega_1(\delta) := \sup_{|a|\le\delta} \tnorm{e^{iaX_1} Y_1 e^{-iaX_1} - Y_1}_1$ (which satisfies $\lim_{\delta\to 0^+}\omega_1(\delta) = 0$), there exist finite $\omega$-independent constants $C_1, C_2, C_3 > 0$ depending only on $(c_{\mathrm{kin}}, \alpha, \beta, E_F, \tnorm{Y_1}_1, \tnorm{(H_0+\gamma)Y_1^\ddagger}_1)$ such that for all $0 < \eta \le 1$ and $0 < |\varepsilon| \le \eta$,
   $$
   \big|R_{\mathrm{NL}}(\varepsilon, \eta, f)\big| \le \frac{C_1}{\eta}\,\omega_1\!\left(\frac{|\varepsilon|}{\eta}\right) + C_2 \frac{|\varepsilon|}{\eta^2} + \frac{C_3}{2} \frac{|\varepsilon|}{\eta^3}.
   $$
3. *(Existence of an admissible uniform interval $I_\varepsilon$)* There exists an explicit non-degenerate interval $I_\varepsilon = [\eta_-(\varepsilon), \eta_+(\varepsilon)] \subset (0, 1]$ with $\lim_{\varepsilon\to 0} \eta_+(\varepsilon) = 0$ (and arbitrarily wide aspect ratio $\eta_+(\varepsilon)/\eta_-(\varepsilon) \to \infty$) such that
   $$
   \lim_{\varepsilon \to 0} \sup_{\eta \in I_\varepsilon} \frac{|R(\varepsilon, \eta, f)|}{|\varepsilon|} = 0.
   $$
   Moreover, $\sigma_{12}^{\mathrm{Kubo}}$ is independent of the kinetic normalization $c_{\mathrm{kin}} \in \{1, \frac{1}{2}\}$.

### Theorem 2 (Explicit Power-Law Admissible Windows under Second-Moment Localization)
*If, in addition to the hypotheses of Theorem 1, $P$ satisfies the second-moment dynamical localization bound*
$$
\mathbb{E}\big\|X_1^2 P \chi_0\big\|_2^2 < \infty
$$
*(which holds throughout every mobility gap established by multiscale analysis or the fractional moment method, where $\mathbb{E}\|\chi_x P \chi_y\|_2^2 \le C e^{-|x-y|^\zeta}$), then $[X_1, Y_1] \in \mathcal{K}_1$, $\omega_1(\delta) \le \delta\,\tnorm{[X_1, Y_1]}_1$, and there is a finite constant $C_{\mathrm{NL}} > 0$ such that for all $0 < \eta \le 1$ and $0 < |\varepsilon| \le \eta$,*
$$
\big|R_{\mathrm{NL}}(\varepsilon, \eta, f)\big| \le C_{\mathrm{NL}}\, \frac{|\varepsilon|}{\eta^3}.
$$
*Consequently, every power-law interval $I_\varepsilon = [\eta_-(\varepsilon), \eta_+(\varepsilon)] \subset (0, 1]$ satisfying $\eta_+(\varepsilon) \to 0$ and $|\varepsilon| / \eta_-(\varepsilon)^3 \to 0$ as $\varepsilon \to 0$ — in particular, $I_\varepsilon = [c_1 |\varepsilon|^{\alpha_1},\, c_2 |\varepsilon|^{\alpha_2}]$ for any $0 < \alpha_2 < \alpha_1 < 1/3$ and $c_1, c_2 > 0$ — is admissible:*
$$
\lim_{\varepsilon \to 0} \sup_{\eta \in I_\varepsilon} \frac{|R(\varepsilon, \eta, f)|}{|\varepsilon|} = 0.
$$

### Corollary 3 (Quantitative Total Error Rates)
*Under the hypotheses of Theorem 2:*
1. *(Spectral gap $g = \mathrm{dist}(E_F, \sigma(H_0)) > 0$)* Since $\mathrm{spec}(\mathcal{L}_2|_{P\mathcal{K}_2 P^\perp \oplus P^\perp \mathcal{K}_2 P}) \subset (-\infty, -g] \cup [g, \infty)$ and $\widehat{f'} \in \mathcal{S}(\mathbb{R})$, for every $N \in \mathbb{N}$ there exists $C_N(f, g)$ such that
   $$
   \frac{|R(\varepsilon, \eta, f)|}{|\varepsilon|} \le C_N(f, g)\,\eta^N + C_{\mathrm{NL}}\,\frac{|\varepsilon|}{\eta^3}.
   $$
2. *(Mobility gap with Mott-type conductivity measure [KLM07])* If the spectral measure $\mu_{B_2}$ of $\mathcal{L}_2$ at $B_2$ satisfies the Mott low-frequency bound $\mu_{B_2}((-\nu, \nu)) \le C_{\mathrm{M}}\, \nu^2 (\log(1/\nu))^\kappa$ for small $\nu > 0$ (proved for Anderson-type models in $d$ dimensions with $\kappa = d + 2$ in [KLM07]), then
   $$
   \frac{|R(\varepsilon, \eta, f)|}{|\varepsilon|} \le C'_{\mathrm{M}}\, \eta\,\big(\log(1/\eta)\big)^{\kappa/2} + C_{\mathrm{NL}}\,\frac{|\varepsilon|}{\eta^3}
   $$
   (and $\le C''_{\mathrm{M}}\, \eta^2 (\log(1/\eta))^\kappa + C_{\mathrm{NL}} |\varepsilon|/\eta^3$ when the cross-measure $\langle\langle E_{\mathcal{L}_2}(\cdot) B_2, A_1 \rangle\rangle$ satisfies the same Mott scaling), yielding explicit polynomial convergence rates along $I_\varepsilon = [c_1 |\varepsilon|^{\alpha_1}, c_2 |\varepsilon|^{\alpha_2}]$ with $0 < \alpha_2 < \alpha_1 < 1/3$.

### Crucial Remark on Scaling Regimes (Regime A vs. Regime B)
A transparent mathematical-physics distinction must be highlighted:
- **Regime A (Perturbative weak-field-before-adiabatic diagonal window, $|\varepsilon|^{1/3} \ll \eta \ll 1$):** Theorems 1 and 2 establish uniform convergence over explicit non-degenerate intervals $I_\varepsilon \subset (0, \infty)$ with $\sup I_\varepsilon \to 0$ lying in Regime A, where both the accumulated Peierls shift $|F_{\varepsilon,\eta}(0)| = O(|\varepsilon|/\eta)$ and the propagator deviation $\|(U(0,s) - U^{(0)}(-s))(H_0+\gamma)^{-1}\| = O(|\varepsilon|/\eta^2)$ vanish as $\varepsilon \to 0$. Within the uniform Leinfelder–Simader class of Assumption A1, this resolves the literal mathematical quantifier of PC-10877, while simultaneously closing four substantive technical gaps beyond the fixed-$\eta$, exponential-switch, vector-potential-gauge framework of [BGKS05]: (i) compactly supported smooth switches $f(\eta t)$, (ii) rigorous scalar-gauge-to-Peierls-gauge weak-solution existence, uniqueness, and transverse-current invariance via $[G_{\varepsilon,\eta}(t), J_2] = 0$, (iii) the no-smoothness double-energy regularity identity $(H_0+\gamma)Y_1^\ddagger \in \mathcal{K}_1$ (Lemma 5.1), and (iv) uniform quantitative bounds over a joint $(\varepsilon, \eta)$ window $I_\varepsilon$ with $\sup I_\varepsilon \to 0$.
- **Regime B (Adiabatic-before-weak-field window, $\inf I_\varepsilon \ll |\varepsilon|$):** In physical transport experiments [HT21, DREF23], one often considers switching slower than the field strength ($\eta \ll |\varepsilon|$, such as $\eta \in [|\varepsilon|^m, |\varepsilon|^{1/m}]$ for spectrally gapped lattice models [HT21, Theorem 3.3], or $\eta = e^{-|\varepsilon|^{-p}}$ for discrete mobility-gapped *conductance* with a bounded switch $\Lambda_2$ [DREF23, Theorem 1.1]). In Regime B, our present Duhamel estimate loses small-error control because $|F_{\varepsilon,\eta}(0)| \sim |\varepsilon|/\eta \gg 1$, the nonlinear bound $|\varepsilon|/\eta^3$ diverges, and the Duhamel propagator deviation $\|U(0,-1/\eta) - U^{(0)}(1/\eta)\|$ saturates at $O(1)$ (verified numerically in Test 6 of `verify.py`). Thus extending admissible windows $I_\varepsilon$ into Regime B ($\inf I_\varepsilon \ll |\varepsilon|$) for continuum bulk *conductivity* with unbounded linear potential $\varepsilon X_1$ lies beyond the reach of the present perturbative Duhamel estimate and remains open (we do not claim a counterexample or necessity theorem regarding which hypotheses are minimally required in Regime B; cf. [DREF23, Remark 1.2(iv)]).

---

## 2. Precise Mathematical Setting and Operator Spaces

We adopt the exact operator-algebraic framework of Bouclet–Germinet–Klein–Schenker [BGKS05, Sections 2–4], generalized cleanly to both kinetic normalizations $c_{\mathrm{kin}} \in \{1, \frac{1}{2}\}$.

### Assumption A1 (Uniform Ergodo-Covariant Leinfelder–Simader Magnetic Schrödinger Operator)
Let $(\Omega, \mathbb{P})$ be a probability space equipped with an ergodic action $\{\tau(a) : a \in \mathbb{Z}^2\}$ of measure-preserving transformations, and let $\{U(a) : a \in \mathbb{Z}^2\}$ be a unitary projective representation of $\mathbb{Z}^2$ on $\mathcal{H} = L^2(\mathbb{R}^2)$ (e.g., magnetic translations $(U(a)\psi)(x) = e^{i\phi_a(x)}\psi(x-a)$) satisfying **geometric magnetic-translation covariance**:
$$
U(a) X_j U(a)^* = X_j - a_j \quad \text{on } \mathcal{D}(X_j) \qquad \forall j \in \{1, 2\},\; a = (a_1, a_2) \in \mathbb{Z}^2
$$
(equivalently $U(a) g(X) U(a)^* = g(X - a)$ for every bounded Borel function $g : \mathbb{R}^2 \to \mathbb{C}$, which in particular implies $U(a)\chi_b U(a)^* = \chi_{b+a}$ for the unit-square indicators $\chi_b$). Assume $\omega \mapsto H_\omega = c_{\mathrm{kin}}(-i\nabla - A_\omega)^2 + V_\omega$ is measurable and covariant:
$$
U(a) H_\omega U(a)^* = H_{\tau(a)\omega} \qquad \forall a \in \mathbb{Z}^2,\ \mathbb{P}\text{-a.s.},
$$
and for $\mathbb{P}$-a.e. $\omega$:
1. $A_\omega \in L^4_{\mathrm{loc}}(\mathbb{R}^2; \mathbb{R}^2)$ with $\nabla \cdot A_\omega \in L^2_{\mathrm{loc}}(\mathbb{R}^2)$;
2. $V_\omega = V_{\omega,+} - V_{\omega,-}$ with $V_{\omega,\pm} \in L^2_{\mathrm{loc}}(\mathbb{R}^2)$, $V_{\omega,\pm} \ge 0$, and $V_{\omega,-}$ is relatively bounded with respect to $-c_{\mathrm{kin}} \Delta$ with $\omega$-independent constants $0 \le \alpha < 1$ and $\beta \ge 0$:
   $$
   \|V_{\omega,-}\psi\| \le \alpha\, c_{\mathrm{kin}} \|\Delta \psi\| + \beta \|\psi\| \qquad \forall \psi \in \mathcal{D}(\Delta).
   $$

By Leinfelder–Simader [BGKS05, Section 2.1], $H_\omega$ is essentially self-adjoint on $C_c^\infty(\mathbb{R}^2)$ with $\omega$-independent lower bound $H_\omega \ge -\frac{\beta}{1-\alpha}$. Setting
$$
\gamma := \frac{\beta}{1-\alpha} + 1,
$$
we have $H_\omega + \gamma \ge 1$ almost surely. Let $\mathcal{D} := \mathcal{D}(H_\omega)$ and let $D_{j,\omega} := \overline{(-i\partial_j - A_{j,\omega})|_{C_c^\infty(\mathbb{R}^2)}}$ ($j = 1, 2$). Then the velocity/current operator is
$$
J_j = J_{j,\omega} := i[H_\omega, X_j] = 2 c_{\mathrm{kin}} D_{j,\omega}
$$
on $C_c^\infty(\mathbb{R}^2)$ (verified: $[(-i\partial_j)^2, x_j] = -2i(-i\partial_j) \implies i[c_{\mathrm{kin}}(-i\partial_j - A_j)^2, x_j] = 2 c_{\mathrm{kin}}(-i\partial_j - A_j)$), and by the diamagnetic relative-bound estimate [BGKS05, Eq. (2.52)] there exists a finite $\omega$-independent constant $C_{\alpha,\beta} > 0$ such that
$$
\big\|D_{j,\omega} (H_\omega + \gamma)^{-1}\big\| \le C_{\alpha,\beta}, \qquad \big\|J_{j,\omega} (H_\omega + \gamma)^{-1}\big\| \le 2 c_{\mathrm{kin}} C_{\alpha,\beta} =: C_J.
$$

### Spaces of Measurable Covariant Operators and Trace per Unit Area
Following [BGKS05, Section 3], let $\mathcal{H}_c \subset L^2(\mathbb{R}^2)$ denote compactly supported $L^2$ functions, and let $\mathcal{K}_{mc}$ be the space of measurable covariant maps $\omega \mapsto Y_\omega : \mathcal{H}_c \to \mathcal{H}$. Define:
- $\mathcal{K}_\infty = \{Y_\omega \in \mathcal{K}_{mc} : \tnorm{Y_\omega}_\infty := \|\|Y_\omega\|\|_{L^\infty(\Omega,\mathbb{P})} < \infty\}$, a von Neumann algebra;
- $\mathcal{K}_2 = \{Y_\omega \in \mathcal{K}_{mc} : \tnorm{Y_\omega}_2 := (\mathbb{E}\|Y_\omega \chi_0\|_2^2)^{1/2} < \infty\}$, a Hilbert space with inner product $\langle\langle Y_\omega, Z_\omega \rangle\rangle := \mathbb{E}\,\mathrm{tr}\{(Y_\omega \chi_0)^* (Z_\omega \chi_0)\}$;
- $\mathcal{K}_1 = \{Y_\omega \in \mathcal{K}_{mc,\mathrm{lb}} : \tnorm{Y_\omega}_1 := \mathbb{E}\,\mathrm{tr}\{\chi_0 |Y_\omega| \chi_0\} < \infty\}$, with Banach completion $\overline{\mathcal{K}_1} = L^1(\mathcal{K}_\infty, \tau)$.

Key algebraic structures established in [BGKS05, Sections 3–4]:
- **Isometric conjugation:** $Y_\omega^\ddagger := (Y_\omega^*)|_{\mathcal{H}_c}$ is an antilinear isometry on $\mathcal{K}_1, \mathcal{K}_2, \mathcal{K}_\infty$.
- **$\mathcal{K}_\infty$-bimodule actions:** For $B_\omega \in \mathcal{K}_\infty$ and $Y_\omega \in \mathcal{K}_i$ ($i=1,2$), $B_\omega \odot_L Y_\omega = B_\omega Y_\omega$ and $Y_\omega \odot_R B_\omega = (B_\omega^* \odot_L Y_\omega^\ddagger)^\ddagger$, with $\tnorm{B \odot_L Y}_i \le \tnorm{B}_\infty \tnorm{Y}_i$ and $\tnorm{Y \odot_R B}_i \le \tnorm{Y}_i \tnorm{B}_\infty$.
- **Product $\diamond : \mathcal{K}_2 \times \mathcal{K}_2 \to \overline{\mathcal{K}_1}$:** Satisfies $\tnorm{Y \diamond Z}_1 \le \tnorm{Y}_2 \tnorm{Z}_2$ and $\tau(Y \diamond Z) = \langle\langle Y^\ddagger, Z \rangle\rangle$.
- **Trace per unit area $\tau$:** Defined on $\mathcal{K}_1$ by $\tau(Y_\omega) = \mathbb{E}\,\mathrm{tr}\{\chi_0 Y_\omega \chi_0\}$, bounded by $|\tau(Y_\omega)| \le \tnorm{Y_\omega}_1$, hence continuous on $\overline{\mathcal{K}_1}$, and central: $\tau(Y \diamond Z) = \tau(Z \diamond Y)$ for $Y, Z \in \mathcal{K}_2$, and $\tau(Y \odot_R B) = \tau(B \odot_L Y)$ for $Y \in \overline{\mathcal{K}_1}, B \in \mathcal{K}_\infty$.
- **Dominated convergence in $\mathcal{K}_1$ ([BGKS05, Lemma 3.17 (`stK1`)]):** If $B_{n,\omega} \in \mathcal{K}_\infty$ satisfies $\sup_n \tnorm{B_{n,\omega}}_\infty < \infty$ and $B_{n,\omega} \to B_\omega$ strongly $\mathbb{P}$-a.s., then $B_{n,\omega} \odot_L Y_\omega \to B_\omega \odot_L Y_\omega$ in $\mathcal{K}_1$ for every $Y_\omega \in \mathcal{K}_1$; similarly $Y_\omega \odot_R B_{n,\omega} \to Y_\omega \odot_R B_\omega$ in $\mathcal{K}_1$ whenever $B_{n,\omega}^* \to B_\omega^*$ strongly $\mathbb{P}$-a.s.
- **Unperturbed Liouvillian:** The unitary group $\mathcal{U}^{(0)}(t)(Y_\omega) := e^{-itH_\omega} \odot_L Y_\omega \odot_R e^{itH_\omega}$ is strongly continuous on $\overline{\mathcal{K}_1}$ and unitary on $\mathcal{K}_2$, with self-adjoint generator $\mathcal{L}_2$ on $\mathcal{K}_2$ acting on the core $\mathcal{D}_2^{(0)} = \{Y \in \mathcal{K}_2 : H_\omega Y, H_\omega Y^\ddagger \in \mathcal{K}_2\}$ as $\mathcal{L}_2(Y) = [H_\omega, Y]_\ddagger := H_\omega Y - (H_\omega Y^\ddagger)^\ddagger$.

### Assumption A2 (Bare Mobility-Gap Commutator Condition)
For $P = P_\omega = \chi_{(-\infty, E_F]}(H_\omega)$, assume $[X_k, P] \in \mathcal{K}_2$ for $k = 1, 2$, i.e.,
$$
\mathbb{E}\big\|[X_k, P] \chi_0\big\|_2^2 < \infty, \qquad k \in \{1, 2\}.
$$
By [BGKS05, Proposition 4.2(iv)], this automatically implies $P \in \mathcal{K}_1^{(0)} \cap \mathcal{K}_2^{(0)}$ and $[X_k, P] \in \mathcal{K}_1 \cap \mathcal{K}_2$. Moreover, choosing any $g \in C_c^\infty(\mathbb{R})$ with $g \equiv 1$ on $[-\gamma, E_F]$, we have $P = g(H_\omega) P$, so Assumption 5.1(b) of [BGKS05] holds.

---

## 3. Gauge Equivalence, Transverse Current Invariance, and Exact Integral Representation

For a smooth switch $f \in C^\infty(\mathbb{R}; [0, 1])$ with $f(s) = 0$ for $s \le -1$ and $f(s) = 1$ for $s \ge 0$, define the integrated switching profile
$$
\Phi(u) := \int_{-1}^u f(v)\, dv \in [0, 1] \qquad (u \in [-1, 0]),
$$
and for $\varepsilon \in \mathbb{R}\setminus\{0\}$, $\eta > 0$, define the time-dependent Peierls vector-potential shift
$$
F(t) = F_{\varepsilon,\eta}(t) := \int_{-1/\eta}^t \varepsilon f(\eta s)\, ds = \frac{\varepsilon}{\eta}\,\Phi(\eta t) \qquad (t \in [-1/\eta, 0]),
$$
with $F(t) = 0$ for $t \le -1/\eta$ and $F'(t) = \varepsilon f(\eta t)$. Notice that
$$
\sup_{t \in [-1/\eta, 0]} |F_{\varepsilon,\eta}(t)| = \frac{|\varepsilon|}{\eta}\,\Phi(0) \le \frac{|\varepsilon|}{\eta}.
$$
Introduce the unitary gauge multiplication operator $G(t) = G_{\varepsilon,\eta}(t) := e^{i F(t) X_1}$ on $L^2(\mathbb{R}^2)$, and the Peierls-gauge Hamiltonian
$$
H(t) = H_{\varepsilon,\eta}(t) := G(t) H_0 G(t)^* = c_{\mathrm{kin}}(-i\nabla_1 - A_{1,\omega} - F(t))^2 + c_{\mathrm{kin}}(-i\nabla_2 - A_{2,\omega})^2 + V_\omega.
$$
By [BGKS05, Proposition 2.2 and Lemma 2.3], $H(t)$ is essentially self-adjoint on $C_c^\infty(\mathbb{R}^2)$ with $t$-independent domain $\mathcal{D}(H(t)) = \mathcal{D} = \mathcal{D}(H_0)$, satisfies $H(t) + \gamma \ge 1$ for all $t$, and obeys on $\mathcal{D}$:
$$
H(t) = H_0 - 2 c_{\mathrm{kin}} F(t) D_{1,\omega} + c_{\mathrm{kin}} F(t)^2.
$$
By [BGKS05, Theorem 2.4] (Yosida's evolution theorem), $H(t)$ generates a unique covariant unitary propagator $U(t, s) = U_{\varepsilon,\eta}(t, s) \in \mathcal{K}_\infty$ preserving $\mathcal{D}$ with $i\partial_t U(t,s)\psi = H(t)U(t,s)\psi$ and $i\partial_s U(t,s)\psi = -U(t,s)H(s)\psi$ for all $\psi \in \mathcal{D}$, and $W(t,s) := (H(t)+\gamma) U(t,s) (H(s)+\gamma)^{-1} \in \mathcal{K}_\infty$ satisfies
$$
\|W(t,s)\| \le \exp\!\left(\int_{\min(s,t)}^{\max(s,t)} \|C(u)\|\, du\right),
$$
where $C(u) = 2 c_{\mathrm{kin}} \varepsilon f(\eta u)\, G(u) D_{1,\omega} (H_0 + \gamma)^{-1} G(u)^*$, hence $\|C(u)\| \le 2 c_{\mathrm{kin}} C_{\alpha,\beta} |\varepsilon| f(\eta u)$.

### Proposition 3.1 (Gauge Equivalence, Scalar Weak-Solution Uniqueness, Covariance, and Exact Transverse-Current Representation)
*Under Assumptions A1 and A2, let $\tilde{\rho}_{\varepsilon,\eta}(t) := \mathcal{U}(t, -1/\eta)(P) = U(t, -1/\eta) \odot_L P \odot_R U(-1/\eta, t)$ for $t \in [-1/\eta, 0]$, and set $\rho_{\varepsilon,\eta}(t) := G(t)^* \tilde{\rho}_{\varepsilon,\eta}(t) G(t)$ and $P(t) := G(t) P G(t)^* = \chi_{(-\infty, E_F]}(H(t))$. Then:*
1. *(Weak-solution existence, uniqueness, and gauge equivalence)* $\rho_{\varepsilon,\eta}(-1/\eta) = P$, and $\rho_{\varepsilon,\eta}$ is the **unique** bounded weakly continuous operator-valued function $t \mapsto \rho(t) \in \mathcal{B}(L^2(\mathbb{R}^2))$ on $[-1/\eta, 0]$ (with $t \mapsto \langle \phi, \rho(t)\psi\rangle$ continuously differentiable for all $\phi, \psi \in C_c^\infty(\mathbb{R}^2)$) satisfying $\rho(-1/\eta) = P$ and the weak scalar-potential Liouville equation
   $$
   i\partial_t \langle \phi, \rho(t) \psi \rangle = \langle (H_0 + \varepsilon f(\eta t) X_1)\phi,\, \rho(t)\psi \rangle - \langle \phi,\, \rho(t) (H_0 + \varepsilon f(\eta t) X_1)\psi \rangle \qquad \forall \phi, \psi \in C_c^\infty(\mathbb{R}^2).
   $$
2. *(Covariance and transverse-current invariance)* $\rho_{\varepsilon,\eta}(t) \in \mathcal{K}_1 \cap \mathcal{K}_2 \cap \mathcal{K}_\infty$ is a covariant orthogonal projection, $G(t)$ commutes strongly with $J_2 = 2 c_{\mathrm{kin}} D_{2,\omega}$ on $\mathcal{D}$, $J_2 \rho_{\varepsilon,\eta}(0) \in \mathcal{K}_1$, and
   $$
   \tau\big((\rho_{\varepsilon,\eta}(0) - P) J_2\big) = \tau\big(J_2(\tilde{\rho}_{\varepsilon,\eta}(0) - P(0))\big).
   $$
3. *(Exact finite-time integral representation)* In $\mathcal{K}_1 \cap \mathcal{K}_2$,
   $$
   \tilde{\rho}_{\varepsilon,\eta}(0) - P(0) = -i\varepsilon \int_{-1/\eta}^0 f(\eta s)\,\mathcal{U}(0, s)\big([X_1, P(s)]\big)\, ds,
   $$
   and consequently, writing $A_1 := i[X_1, P] \in \mathcal{K}_1 \cap \mathcal{K}_2$ and $A_1(s) := i[X_1, P(s)] = \mathcal{G}(s)(A_1)$ with $\mathcal{G}(s)(Y) := G(s) Y G(s)^*$,
   $$
   \frac{1}{\varepsilon}\,\tau\big((\rho_{\varepsilon,\eta}(0) - P) J_2\big) = -\int_{-1/\eta}^0 f(\eta s)\,\tau\Big(J_2\,\mathcal{U}(0, s)\big(A_1(s)\big)\Big)\, ds.
   $$

**Proof.**
*(1)* **Existence:** For $\phi \in C_c^\infty(\mathbb{R}^2)$, $G(t)\phi \in C_c^\infty(\mathbb{R}^2) \subset \mathcal{D}$ with $i\partial_t (G(t)\phi) = -F'(t) X_1 G(t)\phi = -\varepsilon f(\eta t) G(t) X_1 \phi$ and $H(t) G(t)\phi = G(t) H_0 \phi$. Since $i\partial_t \tilde{\rho}_{\varepsilon,\eta}(t) = [H(t), \tilde{\rho}_{\varepsilon,\eta}(t)]_\ddagger$ in $\mathcal{K}_1 \cap \mathcal{K}_2$ ([BGKS05, Proposition 4.9]), differentiating $\langle \phi, \rho_{\varepsilon,\eta}(t)\psi\rangle = \langle G(t)\phi, \tilde{\rho}_{\varepsilon,\eta}(t) G(t)\psi\rangle$ gives the stated weak Liouville identity immediately; at $t = -1/\eta$, $F(-1/\eta) = 0$ so $G(-1/\eta) = I$ and $\rho_{\varepsilon,\eta}(-1/\eta) = P$.

**Uniqueness in the bounded weakly continuous class:** Suppose $\rho_1, \rho_2 : [-1/\eta, 0] \to \mathcal{B}(L^2(\mathbb{R}^2))$ are any two solutions in this class, and set $\Delta(t) := \rho_1(t) - \rho_2(t)$ (so $\Delta(-1/\eta) = 0$ and $M_\Delta := \sup_{t \in [-1/\eta, 0]} \|\Delta(t)\| < \infty$) and $\widetilde{\Delta}(t) := G(t)\Delta(t)G(t)^*$.
- For any $\tilde{\phi}, \tilde{\psi} \in C_c^\infty(\mathbb{R}^2)$, the vectors $\phi(t) := G(t)^*\tilde{\phi}$ and $\psi(t) := G(t)^*\tilde{\psi}$ belong to $C_c^\infty(\mathbb{R}^2)$ with $i\partial_t \phi(t) = +\varepsilon f(\eta t) X_1 \phi(t)$ strongly in $L^2(\mathbb{R}^2)$ and $H_0 \phi(t) = G(t)^* H(t)\tilde{\phi}$. Differentiating $\langle \tilde{\phi}, \widetilde{\Delta}(t)\tilde{\psi}\rangle = \langle \phi(t), \Delta(t)\psi(t)\rangle$ via the weak scalar Liouville equation cancels the $\pm \varepsilon f(\eta t) X_1$ terms and gives
  $$
  i\partial_t \langle \tilde{\phi}, \widetilde{\Delta}(t)\tilde{\psi}\rangle = \langle H(t)\tilde{\phi}, \widetilde{\Delta}(t)\tilde{\psi}\rangle - \langle \tilde{\phi}, \widetilde{\Delta}(t) H(t)\tilde{\psi}\rangle \qquad \forall \tilde{\phi}, \tilde{\psi} \in C_c^\infty(\mathbb{R}^2).
  $$
- Because $C_c^\infty(\mathbb{R}^2)$ is a core for $H_0$ (Assumption A1, Leinfelder–Simader) and $\|(H(s) - H_0)(H_0 + \gamma)^{-1}\|$ is uniformly bounded on $[-1/\eta, 0]$ (since $H(s) = H_0 - 2c_{\mathrm{kin}} F(s) D_{1,\omega} + c_{\mathrm{kin}} F(s)^2$ and $|F(s)| \le |\varepsilon|/\eta$), for any $u, v \in \mathcal{D} = \mathcal{D}(H_0)$ there exist sequences $\tilde{\phi}_n, \tilde{\psi}_n \in C_c^\infty(\mathbb{R}^2)$ converging to $u, v$ in the $H_0$-graph norm, hence $H(s)\tilde{\phi}_n \to H(s)u$ and $H(s)\tilde{\psi}_n \to H(s)v$ in $L^2(\mathbb{R}^2)$ uniformly for $s \in [-1/\eta, 0]$. Integrating the weak Peierls Liouville equation over $[t_1, t_2] \subset [-1/\eta, 0]$ and letting $n \to \infty$ (using $\|\widetilde{\Delta}(s)\| \le M_\Delta$) yields
  $$
  i\bigl(\langle u, \widetilde{\Delta}(t_2) v\rangle - \langle u, \widetilde{\Delta}(t_1) v\rangle\bigr) = \int_{t_1}^{t_2}\bigl(\langle H(s)u, \widetilde{\Delta}(s)v\rangle - \langle u, \widetilde{\Delta}(s)H(s)v\rangle\bigr)\, ds \qquad \forall u, v \in \mathcal{D},
  $$
  so $s \mapsto \langle u, \widetilde{\Delta}(s) v\rangle$ is $C^1$ on $[-1/\eta, 0]$ for all $u, v \in \mathcal{D}$.
- Now fix arbitrary $u_0, v_0 \in \mathcal{D}$ and set $u(s) := U(s, -1/\eta) u_0$ and $v(s) := U(s, -1/\eta) v_0$. Because the Peierls propagator $U(s, -1/\eta)$ preserves the common domain $\mathcal{D}$ ([BGKS05, Theorem 2.4]), $u, v \in C^1([-1/\eta, 0]; L^2(\mathbb{R}^2)) \cap C([-1/\eta, 0]; \mathcal{D})$ with $i\partial_s u(s) = H(s) u(s)$ and $i\partial_s v(s) = H(s) v(s)$ strongly in $L^2(\mathbb{R}^2)$. Consider $g(s) := \langle u(s), \widetilde{\Delta}(s) v(s)\rangle$. For $s, s+h \in [-1/\eta, 0]$,
  $$
  \frac{g(s+h) - g(s)}{h} = \left\langle \frac{u(s+h)-u(s)}{h},\, \widetilde{\Delta}(s+h)v(s+h)\right\rangle + \left\langle u(s),\, \frac{\widetilde{\Delta}(s+h)-\widetilde{\Delta}(s)}{h}v(s)\right\rangle + \left\langle \widetilde{\Delta}(s+h)^* u(s),\, \frac{v(s+h)-v(s)}{h}\right\rangle.
  $$
  As $h \to 0$, the difference quotients of $u$ and $v$ converge strongly in $L^2(\mathbb{R}^2)$ to $-i H(s)u(s)$ and $-i H(s)v(s)$, while $\widetilde{\Delta}(s+h)v(s+h) \rightharpoonup \widetilde{\Delta}(s)v(s)$ and $\widetilde{\Delta}(s+h)^* u(s) \rightharpoonup \widetilde{\Delta}(s)^* u(s)$ weakly (by weak continuity and uniform boundedness of $\widetilde{\Delta}$ together with strong continuity of $v$). Pairing strong with weak convergence and substituting the middle-term derivative from the $\mathcal{D}$-extended Peierls equation gives
  $$
  g'(s) = i\langle H(s)u(s), \widetilde{\Delta}(s)v(s)\rangle + \bigl(-i\langle H(s)u(s), \widetilde{\Delta}(s)v(s)\rangle + i\langle u(s), \widetilde{\Delta}(s)H(s)v(s)\rangle\bigr) - i\langle u(s), \widetilde{\Delta}(s)H(s)v(s)\rangle = 0.
  $$
  Hence $\langle U(t, -1/\eta)u_0,\, \widetilde{\Delta}(t)\, U(t, -1/\eta)v_0\rangle = g(t) = g(-1/\eta) = \langle u_0, \widetilde{\Delta}(-1/\eta)v_0\rangle = 0$ for all $t \in [-1/\eta, 0]$ and all $u_0, v_0 \in \mathcal{D}$. Since $U(t, -1/\eta)$ is unitary and maps $\mathcal{D}$ onto the dense subspace $\mathcal{D} \subset L^2(\mathbb{R}^2)$, $\widetilde{\Delta}(t) = 0$ and therefore $\rho_1(t) = \rho_2(t)$ for all $t \in [-1/\eta, 0]$.

*(2)* By geometric magnetic-translation covariance in Assumption A1 ($U(a) X_1 U(a)^* = X_1 - a_1$), for every $a = (a_1, a_2) \in \mathbb{Z}^2$ we have $U(a) G(t) U(a)^* = e^{i F(t)(X_1 - a_1)} = e^{-i F(t) a_1} G(t)$. The scalar phases $e^{\pm i F(t) a_1}$ cancel identically under conjugation:
$$
U(a) \big(G(t)^* \tilde{\rho}_{\varepsilon,\eta}(t) G(t)\big) U(a)^* = G(t)^* \tilde{\rho}_{\varepsilon,\eta,\tau(a)\omega}(t) G(t),
$$
so $\rho_{\varepsilon,\eta}(t)$ is covariant, and since $G(t)$ commutes with $\chi_0$, $\mathcal{G}(t)^*$ is an isometry on $\mathcal{K}_1, \mathcal{K}_2, \mathcal{K}_\infty$. Because $G(t) = e^{i F(t) X_1}$ depends only on $x_1$, it commutes with $-i\partial_2$ and $A_{2,\omega}(x)$, so $G(t) D_{2,\omega} G(t)^* = D_{2,\omega}$ on $\mathcal{D}$ ([BGKS05, Lemma 2.3] with $F_2(t) \equiv 0$). Since $(H(0)+\gamma)\tilde{\rho}_{\varepsilon,\eta}(0) = W(0, -1/\eta) \odot_L (H_0+\gamma) P \odot_R U(-1/\eta, 0) \in \mathcal{K}_1$, we have $J_2 \tilde{\rho}_{\varepsilon,\eta}(0) = (J_2 (H(0)+\gamma)^{-1}) \odot_L (H(0)+\gamma)\tilde{\rho}_{\varepsilon,\eta}(0) \in \mathcal{K}_1$, and hence $J_2 \rho_{\varepsilon,\eta}(0) = G(0)^* (J_2 \tilde{\rho}_{\varepsilon,\eta}(0)) G(0) \in \mathcal{K}_1$. By cyclicity/gauge invariance of $\tau$ and vanishing of the equilibrium current $\tau(J_2 P) = 0$ ([BGKS05, Lemma 5.4]),
$$
\tau(J_2 P(0)) = \tau(G(0) J_2 P G(0)^*) = \tau(J_2 P) = 0,
$$
and since $\rho_{\varepsilon,\eta}(0), P$ are self-adjoint projections and $J_2$ is essentially self-adjoint on $\mathcal{D}$, $\tau((\rho_{\varepsilon,\eta}(0)-P)J_2) = \tau(J_2(\rho_{\varepsilon,\eta}(0)-P)) = \tau(J_2(\tilde{\rho}_{\varepsilon,\eta}(0)-P(0)))$.

*(3)* By [BGKS05, Proposition 4.8 and Lemma 4.13], $s \mapsto \mathcal{U}(0, s)(P(s))$ is $C^1$ in $\mathcal{K}_1 \cap \mathcal{K}_2$ on $[-1/\eta, 0]$, with
$$
i\partial_s\big(\mathcal{U}(0, s)(P(s))\big) = -\mathcal{U}(0, s)\big([H(s), P(s)]_\ddagger\big) - \varepsilon f(\eta s)\,\mathcal{U}(0, s)\big([X_1, P(s)]\big) = -\varepsilon f(\eta s)\,\mathcal{U}(0, s)\big([X_1, P(s)]\big),
$$
since $[H(s), P(s)]_\ddagger = 0$ and $\partial_s P(s) = i F'(s)[X_1, P(s)] = i\varepsilon f(\eta s)[X_1, P(s)]$. Integrating $s$ from $-1/\eta$ to $0$ (using $P(-1/\eta) = P$ and $\mathcal{U}(0,0) = I$) yields
$$
i\big(P(0) - \tilde{\rho}_{\varepsilon,\eta}(0)\big) = -\varepsilon \int_{-1/\eta}^0 f(\eta s)\,\mathcal{U}(0, s)\big([X_1, P(s)]\big)\, ds,
$$
i.e., $\tilde{\rho}_{\varepsilon,\eta}(0) - P(0) = -\varepsilon \int_{-1/\eta}^0 f(\eta s)\,\mathcal{U}(0,s)(A_1(s))\, ds$. By [BGKS05, Lemma 5.3(ii)], $(H_0+\gamma) A_1 \in \mathcal{K}_1$, so $(H(0)+\gamma)\mathcal{U}(0, s)(A_1(s)) = W(0, s) \odot_L \mathcal{G}(s)((H_0+\gamma)A_1) \odot_R U(s, 0)$ is continuous and uniformly bounded in $\mathcal{K}_1$ on $[-1/\eta, 0]$. Left-multiplying the Bochner integral by the bounded operator $J_2(H(0)+\gamma)^{-1} \in \mathcal{K}_\infty$ and applying $\tau$ gives the exact transverse-current identity. $\blacksquare$

---

## 4. Exact Linear Adiabatic Error for Smooth Compactly Supported Switches

Define the finite-$\eta$ linear response coefficient for the switching profile $f$:
$$
\sigma_{12}(\eta, f) := -\int_{-1/\eta}^0 f(\eta s)\,\tau\Big(J_2\,\mathcal{U}^{(0)}(-s)(A_1)\Big)\, ds,
$$
and decompose
$$
\frac{R(\varepsilon, \eta, f)}{\varepsilon} = R_{\mathrm{lin}}(\eta, f) + R_{\mathrm{NL}}(\varepsilon, \eta, f),
$$
where $R_{\mathrm{lin}}(\eta, f) := \sigma_{12}(\eta, f) - \sigma_{12}^{\mathrm{Kubo}}$ and $R_{\mathrm{NL}}(\varepsilon, \eta, f) := \frac{1}{\varepsilon}\tau((\rho_{\varepsilon,\eta}(0)-P)J_2) - \sigma_{12}(\eta, f)$.

### Proposition 4.1 (Spectral-Multiplier Formula for $R_{\mathrm{lin}}(\eta, f)$)
*Under Assumptions A1 and A2, let $A_k := i[X_k, P] \in \mathcal{K}_1 \cap \mathcal{K}_2$ (symmetric: $A_k^\ddagger = A_k$) and $B_2 := i[P, A_2]_\odot = [P, [P, X_2]]_\odot \in \mathcal{K}_2$ (symmetric: $B_2^\ddagger = B_2$). Then:*
1. $B_2 \in \mathcal{D}(\mathcal{L}_2) \cap (\mathrm{Ker}\,\mathcal{L}_2)^\perp$, and for every $s \in \mathbb{R}$,
   $$
   -\tau\Big(J_2\,\mathcal{U}^{(0)}(-s)(A_1)\Big) = \frac{d}{ds}\left\langle\!\!\left\langle e^{-i s \mathcal{L}_2} B_2,\, A_1 \right\rangle\!\!\right\rangle.
   $$
2. $\langle\langle B_2, A_1 \rangle\rangle = i\,\tau\big(P \odot_L [[P, X_1], [P, X_2]]_\diamond\big) = \sigma_{12}^{\mathrm{Kubo}}$.
3. For every $\eta > 0$ and every $f \in C^\infty(\mathbb{R}; [0,1])$ with $f(s)=0$ ($s\le -1$) and $f(s)=1$ ($s\ge 0$),
   $$
   R_{\mathrm{lin}}(\eta, f) = \sigma_{12}(\eta, f) - \sigma_{12}^{\mathrm{Kubo}} = -\left\langle\!\!\left\langle \widehat{f'}(\mathcal{L}_2 / \eta)\, B_2,\, A_1 \right\rangle\!\!\right\rangle, \qquad \widehat{f'}(\xi) := \int_{-1}^0 f'(u) e^{-i\xi u}\, du.
   $$
4. Consequently, $\lim_{\eta \to 0^+} R_{\mathrm{lin}}(\eta, f) = 0$.

**Proof.**
*(1)* By [BGKS05, Lemma 5.6], $[P, [P, A_1]_\odot]_\odot = A_1$. Introducing smooth cutoffs $f_n \in C_c^\infty(\mathbb{R})$ with $|f_n| \le 1$, $f_n = 1$ on $[-n, n]$, centrality of $\tau$ and the commutator identity $\tau(C \odot_L [P, D]_\odot) = \tau([C, P] \odot_L D)$ ([BGKS05, Eq. (5.77)–(5.79)]) yield
$$
\tau\big(J_2\,\mathcal{U}^{(0)}(-s)(A_1)\big) = \lim_{n\to\infty} \tau\Big(\mathcal{U}^{(0)}(s)\big([P, [P, J_2 f_n(H_0)]]\big) \odot_L A_1\Big).
$$
From [BGKS05, Lemma 5.3(ii)] (`Hcom`), on $\mathcal{H}_c$ we have $H_0 [X_2, P] = [X_2, H_0 P] - i J_2 P$, hence multiplying by $i$ gives $H_0 A_2 = i[X_2, H_0 P] + J_2 P \in \mathcal{K}_1 \cap \mathcal{K}_2$. Taking $\ddagger$ (using $(i[X_2, H_0 P])^\ddagger = i[X_2, H_0 P]$) and subtracting gives
$$
[H_0, A_2]_\ddagger = J_2 P - (J_2 P)^\ddagger,
$$
so multiplying on the right by $f_n(H_0)$ yields $[H_0, A_2]_\ddagger \odot_R f_n(H_0) = J_2 f_n(H_0) P - P J_2 f_n(H_0) = -[P, J_2 f_n(H_0)]$. Passing to the limit $n \to \infty$ in $\mathcal{K}_2$ and using $[P, [H_0, A_2]_\ddagger]_\odot = [H_0, [P, A_2]_\odot]_\ddagger$ ([BGKS05, Eq. (5.85)]) together with $[P, A_2]_\odot = -i B_2$, we obtain
$$
[P, [P, J_2]] = -[P, [H_0, A_2]_\ddagger]_\odot = -[H_0, -i B_2]_\ddagger = i \mathcal{L}_2(B_2) \in \mathcal{K}_2.
$$
Since $i \mathcal{L}_2(B_2)$ is symmetric in $\mathcal{K}_2$ (as $\mathcal{L}_2$ is self-adjoint and $([H_0, B_2]_\ddagger)^\ddagger = -[H_0, B_2]_\ddagger$), $\tau\big(\mathcal{U}^{(0)}(s)(i\mathcal{L}_2 B_2) \diamond A_1\big) = \langle\langle e^{-is\mathcal{L}_2}(i\mathcal{L}_2 B_2), A_1\rangle\rangle$. Because $\frac{d}{ds}(e^{-is\mathcal{L}_2} B_2) = -i\mathcal{L}_2 e^{-is\mathcal{L}_2} B_2$, we get
$$
-\tau\Big(J_2\,\mathcal{U}^{(0)}(-s)(A_1)\Big) = -\left\langle\!\!\left\langle i\mathcal{L}_2 e^{-is\mathcal{L}_2} B_2,\, A_1 \right\rangle\!\!\right\rangle = \frac{d}{ds}\left\langle\!\!\left\langle e^{-is\mathcal{L}_2} B_2,\, A_1 \right\rangle\!\!\right\rangle.
$$
To see $B_2 \in (\mathrm{Ker}\,\mathcal{L}_2)^\perp$: if $C \in \mathrm{Ker}\,\mathcal{L}_2$, then $e^{-itH_0} \odot_L C = C \odot_R e^{-itH_0}$ for all $t \in \mathbb{R}$, hence $[C, g(H_0)]_\odot = 0$ for all $g \in \mathcal{S}(\mathbb{R})$ and by strong approximation $[C, P]_\odot = 0$. Therefore $\langle\langle C, B_2 \rangle\rangle = \langle\langle C, i[P, A_2]_\odot \rangle\rangle = i\langle\langle [P, C]_\odot, A_2 \rangle\rangle = 0$.

*(2)* Since $B_2^\ddagger = B_2 = [P, [P, X_2]]_\odot = -i[P, [P, X_2]]_\odot \cdot i$ and $A_1 = i[X_1, P] = -i[P, X_1]$,
$$
\langle\langle B_2, A_1 \rangle\rangle = \tau(B_2 \diamond A_1) = -i\,\tau\big([P, [P, X_2]]_\odot \diamond [P, X_1]\big).
$$
By [BGKS05, Lemma 4.5] ($\tau([P, C]_\odot \diamond D) = \tau(P \odot_L [C, D]_\diamond)$),
$$
\langle\langle B_2, A_1 \rangle\rangle = -i\,\tau\big(P \odot_L [[P, X_2], [P, X_1]]_\diamond\big) = i\,\tau\big(P \odot_L [[P, X_1], [P, X_2]]_\diamond\big) = \sigma_{12}^{\mathrm{Kubo}}.
$$

*(3)* Integrating by parts on $[-1/\eta, 0]$ using $f(0) = 1$, $f(-1) = 0$, and the change of variables $u = \eta s \in [-1, 0]$:
$$
\sigma_{12}(\eta, f) = \int_{-1/\eta}^0 f(\eta s)\,\frac{d}{ds}\langle\langle e^{-is\mathcal{L}_2} B_2, A_1\rangle\rangle\, ds = \langle\langle B_2, A_1 \rangle\rangle - \int_{-1}^0 f'(u)\,\langle\langle e^{-i(u/\eta)\mathcal{L}_2} B_2, A_1\rangle\rangle\, du.
$$
Since $f'(u) \in \mathbb{R}$ and the inner product is conjugate-linear in the first argument, bringing the real scalar $f'(u)$ inside the first slot gives $\int_{-1}^0 f'(u) e^{-i(u/\eta)\mathcal{L}_2}\, du = \widehat{f'}(\mathcal{L}_2/\eta)$, yielding $R_{\mathrm{lin}}(\eta, f) = -\langle\langle \widehat{f'}(\mathcal{L}_2/\eta) B_2, A_1\rangle\rangle$.

*(4)* Since $f' \in C_c^\infty((-1,0))$, its Fourier transform $\widehat{f'}$ belongs to the Schwartz space $\mathcal{S}(\mathbb{R})$, with $|\widehat{f'}(\xi)| \le \|f'\|_{L^1}$ for all $\xi \in \mathbb{R}$ and $\lim_{|\xi|\to\infty} \widehat{f'}(\xi) = 0$. By the spectral theorem for the self-adjoint operator $\mathcal{L}_2$ on $\mathcal{K}_2$ and dominated convergence,
$$
\tnorm{\widehat{f'}(\mathcal{L}_2/\eta) B_2}_2^2 = \int_{\mathbb{R}\setminus\{0\}} \big|\widehat{f'}(\lambda / \eta)\big|^2\, d\mu_{B_2}(\lambda) \xrightarrow{\;\eta \to 0^+\;} 0,
$$
where the point $\lambda = 0$ has zero mass because $B_2 \in (\mathrm{Ker}\,\mathcal{L}_2)^\perp$. Cauchy–Schwarz gives $|R_{\mathrm{lin}}(\eta, f)| \le \tnorm{\widehat{f'}(\mathcal{L}_2/\eta) B_2}_2 \tnorm{A_1}_2 \to 0$. $\blacksquare$

---

## 5. Double-Energy Regularity, Duhamel Propagator Bound, and Nonlinear Remainder Estimate

A core technical obstacle on continuum $L^2(\mathbb{R}^2)$ is that $J_1, J_2$, and $H_0$ are unbounded operators, while $V_\omega$ and $A_\omega$ satisfy only the Leinfelder–Simader integrability conditions with *no* differentiability assumptions. The following lemma establishes the crucial higher-energy $\mathcal{K}_1$ regularity of $Y_1^\ddagger = ((H_0+\gamma) i[X_1, P])^\ddagger$ *without differentiating $V_\omega$ or $A_\omega$*.

### Lemma 5.1 (No-Smoothness Double-Energy Regularity of $Y_1^\ddagger$)
*Under Assumptions A1 and A2, let $A_1 := i[X_1, P] \in \mathcal{K}_1 \cap \mathcal{K}_2$ and $Y_1 := (H_0 + \gamma) A_1 \in \mathcal{K}_1 \cap \mathcal{K}_2$. Then $Y_1^\ddagger \mathcal{H}_c \subset \mathcal{D}(H_0)$ and $(H_0 + \gamma) Y_1^\ddagger \in \mathcal{K}_1 \cap \mathcal{K}_2$, with the exact identity on $\mathcal{H}_c$:*
$$
(H_0 + \gamma) Y_1^\ddagger = i\big[X_1, (H_0 + \gamma)^2 P\big] + J_1 (H_0 + \gamma) P + \big((H_0 + \gamma) P\big) \odot_L (J_1 P)^\ddagger.
$$

**Proof.**
By [BGKS05, Lemma 5.3(ii)], on $\mathcal{H}_c$ we have $H_0 [X_1, P] = [X_1, H_0 P] - i J_1 P$. Adding $\gamma [X_1, P]$ and multiplying by $i$ gives
$$
Y_1 = (H_0 + \gamma) i[X_1, P] = i\big[X_1, (H_0 + \gamma) P\big] + J_1 P \in \mathcal{K}_1 \cap \mathcal{K}_2.
$$
Pick $g \in C_c^\infty(\mathbb{R})$ with $g \equiv 1$ on $[-\gamma, E_F]$, and set $g_1(E) := (E + \gamma) g(E) \in C_c^\infty(\mathbb{R}) \subset \mathcal{S}(\mathbb{R})$. Then $S := (H_0 + \gamma) P = g_1(H_0) P \in \mathcal{K}_\infty \cap \mathcal{K}_1 \cap \mathcal{K}_2$ is bounded, self-adjoint, non-negative, and satisfies Assumption 5.1(b) of [BGKS05] with the same $h(H_0) = P$. In particular, $S \mathcal{H}_c \subset \mathcal{D}(X_1)$ and $i[X_1, S]$ is symmetric on $\mathcal{H}_c$: $(i[X_1, S])^\ddagger = i[X_1, S]$.

For the second term, since $P^2 = P$, we have $J_1 P = (J_1 P) \odot_R P$ in $\mathcal{K}_1 \cap \mathcal{K}_2$. Taking $\ddagger$ yields
$$
(J_1 P)^\ddagger = P^\ddagger \odot_L (J_1 P)^\ddagger = P \odot_L (J_1 P)^\ddagger.
$$
Therefore, taking $\ddagger$ of $Y_1$ gives
$$
Y_1^\ddagger = i[X_1, S] + P \odot_L (J_1 P)^\ddagger.
$$
Now apply $(H_0 + \gamma)$ on the left to both terms:
1. Applying [BGKS05, Lemma 5.3(i)–(ii)] to the equilibrium operator $S = g_1(H_0) P$ (which satisfies $S \ge 0$ and Assumption 5.1(b) of [BGKS05]) yields $i[X_1, S]\mathcal{H}_c \subset \mathcal{D}(H_0)$ and
   $$
   (H_0 + \gamma) i[X_1, S] = i\big[X_1, (H_0 + \gamma) S\big] + J_1 S = i\big[X_1, (H_0 + \gamma)^2 P\big] + J_1 (H_0 + \gamma) P \in \mathcal{K}_1 \cap \mathcal{K}_2.
   $$
2. For the second term, since $\mathrm{Ran}(P) \subset \mathcal{D}(H_0)$ and $(H_0 + \gamma) P \in \mathcal{K}_\infty$ with $\tnorm{(H_0 + \gamma) P}_\infty \le E_F + \gamma$, we have $\big(P \odot_L (J_1 P)^\ddagger\big)\mathcal{H}_c \subset \mathcal{D}(H_0)$ and
   $$
   (H_0 + \gamma)\big(P \odot_L (J_1 P)^\ddagger\big) = \big((H_0 + \gamma) P\big) \odot_L (J_1 P)^\ddagger \in \mathcal{K}_1 \cap \mathcal{K}_2.
   $$
Summing both pieces proves $Y_1^\ddagger \mathcal{H}_c \subset \mathcal{D}(H_0)$ and the claimed identity in $\mathcal{K}_1 \cap \mathcal{K}_2$. $\blacksquare$

### Lemma 5.2 (Uniform Propagator and Duhamel Bounds)
*Under Assumption A1, suppose $0 < \eta \le 1$ and $0 < |\varepsilon| \le \eta$. Define the $\omega$-independent constants:*
$$
M_W := e^{2 c_{\mathrm{kin}} C_{\alpha,\beta}}, \qquad C_C := c_{\mathrm{kin}}(2 C_{\alpha,\beta} + 1), \qquad C_D := c_{\mathrm{kin}}(2 C_{\alpha,\beta} + 3)(1 + C_C) M_W.
$$
*Then for all $s, t \in [-1/\eta, 0]$ and $\mathbb{P}$-a.e. $\omega$:*
1. $\|W(t, s)\| = \|(H(t)+\gamma) U(t,s) (H(s)+\gamma)^{-1}\| \le M_W$;
2. $\|(H(s) - H_0)(H_0 + \gamma)^{-1}\| \le C_C \frac{|\varepsilon|}{\eta}$ and $\|(H(s)+\gamma)(H_0+\gamma)^{-1}\| \le 1 + C_C$;
3. $\big\|\big(U(0, s) - U^{(0)}(-s)\big)(H_0 + \gamma)^{-1}\big\| \le C_D \frac{|\varepsilon|}{\eta} |s| \le C_D \frac{|\varepsilon|}{\eta^2}$.

**Proof.**
*(1)* From Section 3, $\|C(u)\| \le 2 c_{\mathrm{kin}} C_{\alpha,\beta} |\varepsilon| f(\eta u)$, so for $s, t \in [-1/\eta, 0]$,
$$
\int_{\min(s,t)}^{\max(s,t)} \|C(u)\|\, du \le 2 c_{\mathrm{kin}} C_{\alpha,\beta} |\varepsilon| \int_{-1/\eta}^0 f(\eta u)\, du = 2 c_{\mathrm{kin}} C_{\alpha,\beta} \frac{|\varepsilon|}{\eta} \Phi(0) \le 2 c_{\mathrm{kin}} C_{\alpha,\beta},
$$
since $\Phi(0) \le 1$ and $|\varepsilon|/\eta \le 1$. Thus $\|W(t,s)\| \le M_W$.

*(2)* Since $H(s) - H_0 = -2 c_{\mathrm{kin}} F(s) D_{1,\omega} + c_{\mathrm{kin}} F(s)^2$ on $\mathcal{D}$ with $|F(s)| \le |\varepsilon|/\eta \le 1$ and $\|(H_0+\gamma)^{-1}\| \le 1$,
$$
\|(H(s) - H_0)(H_0 + \gamma)^{-1}\| \le |F(s)|\big(2 c_{\mathrm{kin}} C_{\alpha,\beta} + c_{\mathrm{kin}} |F(s)|\big) \le C_C \frac{|\varepsilon|}{\eta}.
$$
Adding $I$ gives $\|(H(s)+\gamma)(H_0+\gamma)^{-1}\| \le 1 + C_C$.

*(3)* By the Duhamel formula ([BGKS05, Lemma 2.5]), for every $\phi \in L^2(\mathbb{R}^2)$, setting $\psi := (H_0+\gamma)^{-1}\phi \in \mathcal{D}$,
$$
\big(U(0, s) - U^{(0)}(-s)\big)\psi = i \int_s^0 U^{(0)}(-r)\big(2 c_{\mathrm{kin}} F(r) D_{1,\omega} - c_{\mathrm{kin}} F(r)^2\big) U(r, s) \psi\, dr.
$$
By [BGKS05, Eq. (2.52)], $D_{1,\omega}(H(r)+\gamma)^{-1} = G(r) D_{1,\omega}(H_0+\gamma)^{-1} G(r)^* + F(r)(H(r)+\gamma)^{-1}$, so $\|D_{1,\omega}(H(r)+\gamma)^{-1}\| \le C_{\alpha,\beta} + |F(r)| \le C_{\alpha,\beta} + 1$. Inserting $(H(r)+\gamma)^{-1}(H(r)+\gamma)$ and $(H(s)+\gamma)^{-1}(H(s)+\gamma)$ into the integrand yields
$$
\big\|\big(U(0, s) - U^{(0)}(-s)\big)(H_0 + \gamma)^{-1}\big\| \le \int_s^0 |F(r)| c_{\mathrm{kin}}(2 C_{\alpha,\beta} + 3) \|W(r, s)\| \|(H(s)+\gamma)(H_0+\gamma)^{-1}\|\, dr \le C_D \frac{|\varepsilon|}{\eta} |s|,
$$
and $|s| \le 1/\eta$ on $[-1/\eta, 0]$. $\blacksquare$

### Proposition 5.3 (Four-Step Telescope Estimate on $R_{\mathrm{NL}}(\varepsilon, \eta, f)$)
*Under Assumptions A1 and A2, let $Y_1 := (H_0 + \gamma) A_1 \in \mathcal{K}_1 \cap \mathcal{K}_2$, and define the $\mathcal{K}_1$-modulus of gauge continuity*
$$
\omega_1(\delta) := \sup_{|a| \le \delta} \tnorm{e^{i a X_1} Y_1 e^{-i a X_1} - Y_1}_1 \qquad (\delta > 0).
$$
*Then:*
1. $\lim_{\delta \to 0^+} \omega_1(\delta) = 0$.
2. For all $0 < \eta \le 1$ and $0 < |\varepsilon| \le \eta$,
   $$
   \big|R_{\mathrm{NL}}(\varepsilon, \eta, f)\big| \le \frac{C_1}{\eta}\,\omega_1\!\left(\frac{|\varepsilon|}{\eta}\right) + C_2 \frac{|\varepsilon|}{\eta^2} + \frac{C_3}{2} \frac{|\varepsilon|}{\eta^3},
   $$
   with explicit $\omega$-independent constants
   $$
   C_1 := C_J M_W, \qquad C_2 := C_J M_W C_C \tnorm{Y_1}_1, \qquad C_3 := C_J C_D \big(M_W(1 + C_C) + 1\big)\tnorm{(H_0 + \gamma) Y_1^\ddagger}_1.
   $$
3. *(Second-moment sharpening)* If in addition $\mathbb{E}\|X_1^2 P \chi_0\|_2^2 < \infty$, then $[X_1, Y_1] \in \mathcal{K}_1$, $\omega_1(\delta) \le \delta\,\tnorm{[X_1, Y_1]}_1$, and
   $$
   \big|R_{\mathrm{NL}}(\varepsilon, \eta, f)\big| \le C_{\mathrm{NL}} \frac{|\varepsilon|}{\eta^3}, \qquad C_{\mathrm{NL}} := C_1 \tnorm{[X_1, Y_1]}_1 + C_2 + \tfrac{1}{2} C_3.
   $$

**Proof.**
*(1)* By [BGKS05, Lemma 4.13], the isometric group $a \mapsto \mathcal{G}_a(Y) := e^{i a X_1} Y e^{-i a X_1}$ is strongly continuous on $\overline{\mathcal{K}_1}$ (and leaves $\mathcal{K}_1$ invariant), so $\lim_{\delta\to 0^+} \omega_1(\delta) = 0$.

*(2)* Write $R_{\mathrm{NL}}(\varepsilon, \eta, f) = -\int_{-1/\eta}^0 f(\eta s)\, \Delta(s)\, ds$, where
$$
\Delta(s) := T_1(s) - T_5(s), \qquad T_1(s) := \tau\big(J_2\,\mathcal{U}(0, s)(A_1(s))\big), \qquad T_5(s) := \tau\big(J_2\,\mathcal{U}^{(0)}(-s)(A_1)\big).
$$
Recall $A_1(s) = \mathcal{G}(s)(A_1)$ and $(H(s)+\gamma)A_1(s) = \mathcal{G}(s)(Y_1)$, and $J_2(H(0)+\gamma)^{-1} = \mathcal{G}(0)(J_2(H_0+\gamma)^{-1}) \in \mathcal{K}_\infty$ has norm $C_J$. Define intermediate traces for $s \in [-1/\eta, 0]$:
$$
\begin{aligned}
T_1(s) &= \tau\Big(\big[J_2(H(0)+\gamma)^{-1}\big]\, W(0, s) \odot_L \mathcal{G}(s)(Y_1) \odot_R U(s, 0)\Big), \\
T_2(s) &= \tau\Big(\big[J_2(H(0)+\gamma)^{-1}\big]\, W(0, s) \odot_L Y_1 \odot_R U(s, 0)\Big) = \tau\Big(J_2 U(0, s)(H(s)+\gamma)^{-1} \odot_L Y_1 \odot_R U(s, 0)\Big), \\
T_3(s) &= \tau\Big(J_2 U(0, s)(H_0+\gamma)^{-1} \odot_L Y_1 \odot_R U(s, 0)\Big), \\
T_4(s) &= \tau\Big(J_2 U(0, s)(H_0+\gamma)^{-1} \odot_L Y_1 \odot_R U^{(0)}(s)\Big).
\end{aligned}
$$
We bound each telescope difference using $|\tau(\cdot)| \le \tnorm{\cdot}_1$ and Lemma 5.2:

- **Step 1 ($T_1 - T_2$):** Since $|F(s)| \le |\varepsilon|/\eta$,
  $$
  |T_1(s) - T_2(s)| \le C_J M_W \tnorm{\mathcal{G}(s)(Y_1) - Y_1}_1 \le C_1\,\omega_1\!\left(\frac{|\varepsilon|}{\eta}\right).
  $$

- **Step 2 ($T_2 - T_3$):** By the resolvent identity $(H(s)+\gamma)^{-1} - (H_0+\gamma)^{-1} = -(H(s)+\gamma)^{-1}(H(s)-H_0)(H_0+\gamma)^{-1}$,
  $$
  J_2 U(0, s)\big((H(s)+\gamma)^{-1} - (H_0+\gamma)^{-1}\big) = -\big[J_2(H(0)+\gamma)^{-1}\big] W(0, s) \big[(H(s)-H_0)(H_0+\gamma)^{-1}\big],
  $$
  so Lemma 5.2(1)–(2) gives
  $$
  |T_2(s) - T_3(s)| \le C_J M_W C_C \tnorm{Y_1}_1 \frac{|\varepsilon|}{\eta} = C_2 \frac{|\varepsilon|}{\eta}.
  $$

- **Step 3 ($T_3 - T_4$):** Note $\tnorm{J_2 U(0,s)(H_0+\gamma)^{-1}}_\infty = \tnorm{[J_2(H(0)+\gamma)^{-1}] W(0,s)[(H(s)+\gamma)(H_0+\gamma)^{-1}]}_\infty \le C_J M_W (1 + C_C)$. For any $B \in \mathcal{K}_\infty$, Lemma 5.1 implies
  $$
  Y_1 \odot_R B = \big(B^* \odot_L Y_1^\ddagger\big)^\ddagger = \Big(\big(B^*(H_0+\gamma)^{-1}\big) \odot_L \big((H_0+\gamma)Y_1^\ddagger\big)\Big)^\ddagger.
  $$
  Setting $B := U(s, 0) - U^{(0)}(s)$ (so $B^* = U(0, s) - U^{(0)}(-s)$) and applying Lemma 5.2(3),
  $$
  |T_3(s) - T_4(s)| \le C_J M_W (1 + C_C) \tnorm{(H_0+\gamma) Y_1^\ddagger}_1 \cdot C_D \frac{|\varepsilon|}{\eta} |s|.
  $$

- **Step 4 ($T_4 - T_5$):** We rewrite $T_4(s)$ and $T_5(s)$ following [BGKS05, Eq. (5.64)–(5.68)]. Pick $f_n \in C_c^\infty(\mathbb{R})$ with $|f_n|\le 1$ and $f_n \equiv 1$ on $[-n, n]$. Since $J_2 f_n(H_0) U(0,s)(H_0+\gamma)^{-1} = [J_2(H_0+\gamma)^{-1}] f_n(H_0) [(H_0+\gamma) U(0,s)(H_0+\gamma)^{-1}] \to J_2 U(0,s)(H_0+\gamma)^{-1}$ strongly with uniformly bounded norm, [BGKS05, Lemma 3.17 (`stK1`)] and centrality of $\tau$ give
  $$
  \begin{aligned}
  T_4(s) &= \lim_{n\to\infty} \tau\Big(\big(J_2 f_n(H_0) U(0,s)\big) \odot_L A_1 \odot_R U^{(0)}(s)\Big) \\
  &= \lim_{n\to\infty} \tau\Big(U(0,s) \odot_L A_1 \odot_R \big(U^{(0)}(s) J_2 f_n(H_0)\big)\Big) \\
  &= \lim_{n\to\infty} \tau\Big(U(0,s) \odot_L Y_1^\ddagger \odot_R \big(U^{(0)}(s) Z_J f_n(H_0)\big)\Big) = \tau\Big(U(0,s) \odot_L Y_1^\ddagger \odot_R \big(U^{(0)}(s) Z_J\big)\Big),
  \end{aligned}
  $$
  where $Z_J := (J_2(H_0+\gamma)^{-1})^* \in \mathcal{K}_\infty$ ($\tnorm{Z_J}_\infty = C_J$), using $A_1 \odot_R C = Y_1^\ddagger \odot_R ((H_0+\gamma)^{-1} C)$ (verified by taking $\ddagger$, since $A_1^\ddagger = A_1$ and $(H_0+\gamma)A_1 = Y_1$), commutativity of $(H_0+\gamma)^{-1}$ with $U^{(0)}(s)$, and strong convergence $(U^{(0)}(s) Z_J f_n(H_0))^* = f_n(H_0) J_2 (H_0+\gamma)^{-1} U^{(0)}(-s) \to J_2(H_0+\gamma)^{-1} U^{(0)}(-s)$. The identical calculation with $U^{(0)}(-s)$ in place of $U(0,s)$ gives $T_5(s) = \tau(U^{(0)}(-s) \odot_L Y_1^\ddagger \odot_R (U^{(0)}(s) Z_J))$. Subtracting and applying Lemma 5.1 and Lemma 5.2(3),
  $$
  \begin{aligned}
  |T_4(s) - T_5(s)| &= \Big|\tau\Big(\big[(U(0,s) - U^{(0)}(-s))(H_0+\gamma)^{-1}\big] \odot_L \big((H_0+\gamma) Y_1^\ddagger\big) \odot_R \big(U^{(0)}(s) Z_J\big)\Big)\Big| \\
  &\le C_J \tnorm{(H_0+\gamma) Y_1^\ddagger}_1 \cdot C_D \frac{|\varepsilon|}{\eta} |s|.
  \end{aligned}
  $$

Summing Steps 1–4 yields
$$
|\Delta(s)| \le C_1\,\omega_1\!\left(\frac{|\varepsilon|}{\eta}\right) + C_2 \frac{|\varepsilon|}{\eta} + C_3 \frac{|\varepsilon|}{\eta} |s| \qquad \forall s \in [-1/\eta, 0].
$$
Integrating against $f(\eta s) \in [0, 1]$ on $[-1/\eta, 0]$ (using $\int_{-1/\eta}^0 ds = 1/\eta$ and $\int_{-1/\eta}^0 |s|\, ds = 1/(2\eta^2)$) gives the claimed bound in (2).

*(3)* Suppose $\mathbb{E}\|X_1^2 P \chi_0\|_2^2 < \infty$. Since $X_1^2 \chi_0$ is bounded and $[X_1, P] \in \mathcal{K}_2$, the identity $[X_1, [X_1, P]]\chi_0 = X_1^2 P\chi_0 - 2 X_1 P (X_1\chi_0) + P (X_1^2\chi_0)$ implies $[X_1, [X_1, P]] \in \mathcal{K}_2$. Writing $Y_1 = i[X_1, g_1(H_0) P] + J_1 P$ with $g_1(E) = (E+\gamma)g(E) \in \mathcal{S}(\mathbb{R})$, compute $[X_1, Y_1]$ on $\mathcal{H}_c$:
- For $J_1 P = 2 c_{\mathrm{kin}} D_{1,\omega} P$: since $[X_1, D_{1,\omega}] = i$ on $C_c^\infty(\mathbb{R}^2)$,
  $$
  [X_1, J_1 P] = 2 i c_{\mathrm{kin}} P + \big(J_1 (H_0+\gamma)^{-1}\big) \odot_L \big((H_0+\gamma)[X_1, P]\big) \in \mathcal{K}_1.
  $$
- For $i[X_1, g_1(H_0) P]$: by the Leibniz rule on $\mathcal{H}_c$,
  $$
  [X_1, [X_1, g_1(H_0) P]] = [X_1, [X_1, g_1(H_0)]] \diamond P + 2 [X_1, g_1(H_0)] \diamond [X_1, P] + g_1(H_0) \diamond [X_1, [X_1, P]].
  $$
  By the rapid spatial decay estimate [BGKS05, Eq. (4.7)] ($\|\chi_x g_1(H_0) \chi_0\|_2^2 \le C_k \langle x \rangle^{-k + 2\nu}$ for all $k \ge 1$), both $[X_1, g_1(H_0)]$ and $[X_1, [X_1, g_1(H_0)]]$ lie in $\mathcal{K}_2$, and $P, [X_1, P], [X_1, [X_1, P]], g_1(H_0) \in \mathcal{K}_2$. Hence all three $\diamond$-products belong to $\overline{\mathcal{K}_1}$ (and define a covariant operator on $\mathcal{H}_c$, hence lie in $\mathcal{K}_1$).

Thus $[X_1, Y_1] \in \mathcal{K}_1$. By [BGKS05, Lemma 4.13], $a \mapsto \mathcal{G}_a(Y_1)$ is $C^1$ in $\mathcal{K}_1$ with derivative $i\mathcal{G}_a([X_1, Y_1])$, so $\tnorm{\mathcal{G}_a(Y_1) - Y_1}_1 \le |a|\tnorm{[X_1, Y_1]}_1$, giving $\omega_1(\delta) \le \delta\tnorm{[X_1, Y_1]}_1$. Substituting into (2) and noting $\frac{1}{\eta^2} \le \frac{1}{\eta^3}$ for $0 < \eta \le 1$ yields $|R_{\mathrm{NL}}(\varepsilon, \eta, f)| \le C_{\mathrm{NL}} |\varepsilon|/\eta^3$. $\blacksquare$

---

## 6. Proofs of Theorems 1, 2, and Corollary 3

**Proof of Theorem 1.**
Parts (1) and (2) follow immediately from Propositions 3.1, 4.1, and 5.3(1)–(2). For Part (3), define the non-decreasing modulus $\widetilde{\omega}(\lambda) := \omega_1(\lambda)$ for $\lambda \in (0, 1]$, which satisfies $\lim_{\lambda\to 0^+}\widetilde{\omega}(\lambda) = 0$. For each integer $n \ge 2$, choose $\delta_n \in (0, 1]$ strictly decreasing to $0$ such that
$$
\widetilde{\omega}(\lambda) \le \frac{1}{n^2} \qquad \text{whenever } 0 < \lambda \le \delta_n,
$$
and set $\varepsilon_n := \min\!\left(\frac{\delta_n}{n},\, \frac{1}{n^4}\right)$ (strictly decreasing to $0$). For every $\varepsilon \neq 0$ with $|\varepsilon| \in (\varepsilon_{n+1}, \varepsilon_n]$ ($n \ge 2$), define the non-degenerate interval
$$
I_\varepsilon := \left[\frac{1}{n},\, \frac{1}{\sqrt{n}}\right] \subset (0, 1].
$$
(For $|\varepsilon| > \varepsilon_2$, set $I_\varepsilon$ arbitrarily in $(0,1]$.) Then as $\varepsilon \to 0$, $n = n(\varepsilon) \to \infty$, so:
- $\sup I_\varepsilon = n^{-1/2} \to 0$ (and $\sup I_\varepsilon / \inf I_\varepsilon = \sqrt{n} \to \infty$);
- For every $\eta \in I_\varepsilon$, $\eta \ge 1/n$, hence $|\varepsilon|/\eta \le n \varepsilon_n \le \delta_n \le 1$ and $|\varepsilon|/\eta^3 \le n^3 \varepsilon_n \le 1/n$;
- By Proposition 5.3(2),
  $$
  \sup_{\eta \in I_\varepsilon} \big|R_{\mathrm{NL}}(\varepsilon, \eta, f)\big| \le C_1\, n \cdot \frac{1}{n^2} + \left(C_2 + \frac{C_3}{2}\right)\frac{1}{n} = \frac{C_1 + C_2 + C_3/2}{n} \xrightarrow{\;\varepsilon\to 0\;} 0;
  $$
- By Proposition 4.1(4),
  $$
  \sup_{\eta \in I_\varepsilon} \big|R_{\mathrm{lin}}(\eta, f)\big| \le \sup_{0 < \eta \le n^{-1/2}} \big|R_{\mathrm{lin}}(\eta, f)\big| \xrightarrow{\;\varepsilon\to 0\;} 0.
  $$
Therefore $\lim_{\varepsilon\to 0} \sup_{\eta \in I_\varepsilon} |R(\varepsilon, \eta, f)|/|\varepsilon| = 0$. Finally, $\sigma_{12}^{\mathrm{Kubo}} = i\tau(P[[P, X_1], [P, X_2]])$ depends only on the projection $P$, which is invariant under rescaling $(H_0, E_F) \mapsto (c_{\mathrm{kin}}^{-1} H_0, c_{\mathrm{kin}}^{-1} E_F)$. $\blacksquare$

**Proof of Theorem 2.**
Immediate from Proposition 5.3(3) and Proposition 4.1(4): for any $I_\varepsilon = [\eta_-(\varepsilon), \eta_+(\varepsilon)] \subset (0, 1]$ with $\eta_+(\varepsilon) \to 0$ and $|\varepsilon|/\eta_-(\varepsilon)^3 \to 0$, once $|\varepsilon| \le \eta_-(\varepsilon)$ we have
$$
\sup_{\eta \in I_\varepsilon} \frac{|R(\varepsilon, \eta, f)|}{|\varepsilon|} \le \sup_{0 < \eta \le \eta_+(\varepsilon)} \big|R_{\mathrm{lin}}(\eta, f)\big| + C_{\mathrm{NL}}\,\frac{|\varepsilon|}{\eta_-(\varepsilon)^3} \xrightarrow{\;\varepsilon \to 0\;} 0. \qquad \blacksquare
$$

**Proof of Corollary 3.**
*(1)* Since $B_2 = [P, [P, X_2]]_\odot = P X_2 P^\perp + P^\perp X_2 P$ lies strictly in the off-diagonal subspace $P\mathcal{K}_2 P^\perp \oplus P^\perp \mathcal{K}_2 P$, when $\mathrm{dist}(E_F, \sigma(H_0)) = g > 0$ the spectral measure $\mu_{B_2}$ is supported in $(-\infty, -g] \cup [g, \infty)$. Since $f' \in C_c^\infty((-1,0))$, repeated integration by parts gives $|\widehat{f'}(\xi)| \le \|f^{(N+1)}\|_{L^1} |\xi|^{-N}$ for every $N \in \mathbb{N}$, hence $\tnorm{\widehat{f'}(\mathcal{L}_2/\eta) B_2}_2 \le \|f^{(N+1)}\|_{L^1} g^{-N} \eta^N \tnorm{B_2}_2$.

*(2)* Split the integral $\int_{\mathbb{R}} |\widehat{f'}(\lambda/\eta)|^2 d\mu_{B_2}(\lambda)$ into $|\lambda| \le \eta \log(1/\eta)$ and $|\lambda| > \eta \log(1/\eta)$ (or dyadic annuli $2^k \eta \le |\lambda| < 2^{k+1}\eta$, $k \ge 0$). On $|\lambda| \le \eta$, $|\widehat{f'}(\lambda/\eta)| \le \|f'\|_{L^1}$ and $\mu_{B_2}((-\eta, \eta)) \le C_{\mathrm{M}} \eta^2 (\log(1/\eta))^\kappa$. On each dyadic annulus $2^k \eta \le |\lambda| < 2^{k+1}\eta$ ($k \ge 0$), using $|\widehat{f'}(\xi)| \le C_2 (1+|\xi|)^{-2}$ yields
$$
\int_{2^k \eta \le |\lambda| < 2^{k+1}\eta} |\widehat{f'}(\lambda/\eta)|^2\, d\mu_{B_2}(\lambda) \le C_2^2\, 2^{-4k}\, \mu_{B_2}\big((-2^{k+1}\eta, 2^{k+1}\eta)\big) \le C\, 2^{-2k}\, \eta^2 \big(\log(1/\eta)\big)^\kappa
$$
for small $\eta$ (bounding the high-frequency tail $|\lambda| \ge \nu_0$ by $O(\eta^4)$). Summing over $k \ge 0$ gives $\tnorm{\widehat{f'}(\mathcal{L}_2/\eta) B_2}_2 \le C'_{\mathrm{M}} \eta (\log(1/\eta))^{\kappa/2}$, and Cauchy–Schwarz finishes the bound. $\blacksquare$

---

## 7. Clean-Landau Benchmark and Structural Boundary Between Regimes A and B

### 7.1 Exact Closed-Form Continuum Benchmark ($V_\omega \equiv 0$, Constant $B > 0$)
For the clean continuum Landau Hamiltonian $H_0 = c_{\mathrm{kin}}(\pi_1^2 + \pi_2^2)$ on $L^2(\mathbb{R}^2)$ with $[\pi_1, \pi_2] = i B$ ($B > 0$, cyclotron frequency $\omega_c = 2 c_{\mathrm{kin}} B$), the Heisenberg equations under $H_0 + \varepsilon f(\eta t) X_1$ are exactly linear:
$$
\dot{\pi}_1 = \omega_c \pi_2 - \varepsilon f(\eta t), \qquad \dot{\pi}_2 = -\omega_c \pi_1.
$$
Setting $\Pi(t) = \pi_1(t) + i \pi_2(t)$ gives $\dot{\Pi} = -i \omega_c \Pi - \varepsilon f(\eta t)$, whose exact solution at $t = 0$ is
$$
\Pi(0) = e^{-i\omega_c/\eta} \Pi(-1/\eta) - \varepsilon \int_{-1/\eta}^0 e^{i\omega_c s} f(\eta s)\, ds = e^{-i\omega_c/\eta} \Pi(-1/\eta) + \frac{i\varepsilon}{\omega_c}\Big(1 - \widehat{f'}(-\omega_c/\eta)\Big).
$$
Taking the imaginary part and multiplying by $2 c_{\mathrm{kin}}$ and the Landau-level density $\nu \frac{B}{2\pi}$ ($\nu \in \mathbb{N}$ filled Landau levels) yields the exact closed-form transverse current density for *all* $\varepsilon \in \mathbb{R}$ and *all* $\eta > 0$:
$$
\tau\big((\rho_{\varepsilon,\eta}(0) - P) J_2\big) = \varepsilon\,\frac{\nu}{2\pi}\Big(1 - \mathrm{Re}\,\widehat{f'}(-\omega_c/\eta)\Big),
$$
with $R_{\mathrm{NL}} \equiv 0$, $\sigma_{12}^{\mathrm{Kubo}} = \frac{\nu}{2\pi}$ (independent of $c_{\mathrm{kin}}$), and $R_{\mathrm{lin}}(\eta, f) = -\frac{\nu}{2\pi}\mathrm{Re}\,\widehat{f'}(-\omega_c/\eta) = O((\eta/\omega_c)^\infty)$.

### 7.2 Why the Present Estimate Loses Small-Error Control in Regime B ($\inf I_\varepsilon \ll |\varepsilon|$)
In Theorems 1 and 2, the admissible interval $I_\varepsilon = [\eta_-(\varepsilon), \eta_+(\varepsilon)]$ satisfies $\eta_-(\varepsilon) \gg |\varepsilon|^{1/3}$ (Regime A). The present perturbative Duhamel estimate loses small-error control before reaching Regime B ($\eta \ll |\varepsilon|$) for two structural reasons:
1. **Saturation of the Duhamel propagator bound:** Over the switching interval $[-1/\eta, 0]$, the Peierls vector-potential shift has magnitude $|F(0)| = \Phi(0) |\varepsilon|/\eta$, so the Duhamel phase integral scales as $\int_{-1/\eta}^0 |F(r)|\, dr \sim |\varepsilon|/\eta^2$, and the integrated nonlinear bound in Proposition 5.3 scales as $|\varepsilon|/\eta^3$. Thus the present estimate ceases to yield $o(1)$ error once $\eta \lesssim |\varepsilon|^{1/3}$, and as soon as $\eta \lesssim |\varepsilon|^{1/2}$ the unperturbed-vs.-perturbed propagator difference $\|(U(0,-1/\eta) - U^{(0)}(1/\eta))(H_0+\gamma)^{-1}\|$ reaches $O(1)$ (verified numerically in Test 6(C) of `verify.py`); in Regime B ($\eta \ll |\varepsilon|$), $|F(0)| \gg 1$ sweeps through many magnetic flux lengths / Brillouin zones.
2. **Open status of Regime B for continuum bulk conductivity:** Because the present Duhamel expansion treats $H(t) - H_0$ directly around the unperturbed evolution $U^{(0)}$, it cannot track non-perturbative adiabatic evolution across Regime B ($\eta \ll |\varepsilon|$). In the discrete lattice conductance setting with a bounded switch potential $\Lambda_2$, [DREF23] overcomes this non-perturbative barrier using stronger statistical localization inputs (Wegner, Minami, and fractional-moment estimates) to control resonant eigenstate hybridizations, while explicitly noting in Remark 1.2(iv) that the unbounded linear-potential bulk conductivity extension remains open. We emphasize that we do **not** establish a counterexample or necessity theorem showing that bare $\mathbb{E}\|[X_k, P]\chi_0\|_2^2 < \infty$ is insufficient in Regime B or that Wegner/Minami/fractional-moment bounds are strictly necessary for the continuum Hall-current limit; establishing (or refuting) Regime B convergence under bare or strengthened hypotheses remains open.
3. **Relation to the literature:**
   - [BGKS05] proved the iterated limit $\lim_{\eta\to 0^+}\lim_{\varepsilon\to 0} \varepsilon^{-1} J_2(\eta, \varepsilon) = \sigma_{12}^{\mathrm{Kubo}}$ for exponential switching $e^{\eta t_-}$ in the Peierls gauge at fixed $\eta$. Theorems 1–2 upgrade this to a uniform joint limit over a non-degenerate interval $I_\varepsilon$ with $\sup I_\varepsilon \to 0$, for arbitrary smooth compactly supported switches $f(\eta t)$, in the scalar-potential gauge.
   - [HT21] (and [WMMMT25]) proved Regime B intervals $I_\varepsilon = [|\varepsilon|^m, |\varepsilon|^{1/m}]$ for *spectrally gapped* interacting lattice systems using NEASSs; [MM21] treated spectrally gapped periodic continuum systems.
   - [DREF23] proved a Regime B joint limit $\eta = e^{-|\varepsilon|^{-p}} \ll |\varepsilon|$ for *time-averaged discrete lattice Hall conductance* with a bounded switch potential $\Lambda_2$ under finite-range disorder and fractional-moment localization, explicitly noting in Remark 1.2(iv) that the unbounded linear-potential bulk *conductivity* extension in Regime B remains open.

---

## 8. Computational Verification Summary

The standalone verification script `verify.py` executes 6 independent test suites (passing cleanly in ~66 s under `python3 -B -I -W error`):

| Test | System & Check | Key Quantitative Result |
| :--- | :--- | :--- |
| **Test 1** | $4\times 4$ disordered magnetic patch ($X_1, X_2$ exact) | $\|[P,[P,A_1]]-A_1\| = 2.89\times 10^{-14}$; $\|[H_0, i[X_2,P]] + [P, J_2]\| = 1.82\times 10^{-14}$; $\|[G(0), J_2]\| = 0$; scalar vs. Peierls gauge $|\Delta \rho| = 1.59\times 10^{-10}$, $|\Delta J_2| = 1.18\times 10^{-10}$; integral identity error $2.00\times 10^{-10}$; Fourier-multiplier error $1.16\times 10^{-12}$. |
| **Test 2** | Clean continuum Landau Hamiltonian ($c_{\mathrm{kin}} \in \{0.5, 1.0\}$, $\nu \in \{1, 2\}$) | Matches closed-form $\frac{\nu}{2\pi}(1-\mathrm{Re}\,\widehat{f'}(-2c_{\mathrm{kin}}B/\eta))$ to $2.4\times 10^{-9}$–$1.0\times 10^{-7}$; $|R_{\mathrm{lin}}|$ decays super-polynomially from $1.66\times 10^{-1}$ down to $3.92\times 10^{-9}$. |
| **Test 3** | Disordered 2D Hofstadter torus ($L=9$, $\phi=2\pi/3$, $W=2.6$, closed gap) | Clean gap $1.922$ collapses to $\min|E_n-E_F|=0.0972$ (mean IPR $4.8\times$ localized); along $I_\varepsilon = [0.50|\varepsilon|^{1/4}, 0.40|\varepsilon|^{1/5}]$, $\sup_{\eta\in I_\varepsilon}|R|/|\varepsilon|$ drops $264\times$ ($4.78\times 10^{-3} \to 1.81\times 10^{-5}$, $\sup|R_{\mathrm{NL}}| = 3.07\times 10^{-6}$); fixed-$\eta$ halving ratios of $|R_{\mathrm{NL}}|$ are $2.04, 2.09, 2.21$ (exact $O(|\varepsilon|)$ scaling). |
| **Test 4 & 5** | Continuum disordered random Landau torus ($N_\Phi=10$, $M=4$ LLs, ortho err $6.66\times 10^{-16}$) | $\sigma_{12}^{\mathrm{Kubo}} = 0.158404$ vs. $1/(2\pi)=0.159155$; Duhamel bound $\|(U-U^{(0)})(H_0+\gamma)^{-1}\| \le C_D |\varepsilon|/\eta^2$ and $\|W(0,-1/\eta)\| = 1.0010 \le M_W = 1.0015$ verified ($\varepsilon/2$ ratio $2.000$); along $I_\varepsilon$, $\sup|R|/|\varepsilon|$ drops $120\times$ ($1.32\times 10^{-2} \to 1.10\times 10^{-4}$, $\sup|R_{\mathrm{NL}}| = 3.23\times 10^{-6}$); ultra-narrow gap ($\Delta E = 0.0270$) $|R_{\mathrm{lin}}|$ drops $10^5\times$ ($2.37\times 10^{-2} \to 2.18\times 10^{-7}$). |
| **Test 6** | Negative controls & Regime B crossover | (A) Metallic $E_F=0.05$: longitudinal response diverges as $1/\eta$ ($0.277 \to 0.526 \to 1.058$). (B) Non-adiabatic $\eta=2.0$: $|R|/|\varepsilon| = 0.1171$ stays $O(1)$. (C) Regime B diagnostic ($\varepsilon=0.02$): $\|U-U^{(0)}\|$ crosses from $0.0170$ (Regime A, $\varepsilon/\eta^2=0.08$) to $2.0000$ (Regime B, $\varepsilon/\eta^2=200$). |

---

## 9. References

1. **[BGKS05]** J.-M. Bouclet, F. Germinet, A. Klein, and J. H. Schenker, *Linear response theory for magnetic Schrödinger operators in disordered media*, J. Funct. Anal. **226** (2005), 301–372, [arXiv:math-ph/0408028](https://arxiv.org/abs/math-ph/0408028).
2. **[KLM07]** A. Klein, O. Lenoble, and P. Müller, *On Mott's formula for the ac-conductivity in the Anderson model*, Ann. of Math. **166** (2007), 549–577, [arXiv:math-ph/0508007](https://arxiv.org/abs/math-ph/0508007).
3. **[HT21]** J. Henheik and S. Teufel, *Justifying Kubo's formula for gapped systems at zero temperature: a brief review and some new results*, Rev. Math. Phys. **33** (2021), 2060004, [arXiv:2002.08669](https://arxiv.org/abs/2002.08669).
4. **[MM21]** G. Marcelli and D. Monaco, *Purely linear response of the quantum Hall current to space-adiabatic perturbations*, Lett. Math. Phys. **112** (2022), 91, DOI: [10.1007/s11005-022-01574-7](https://doi.org/10.1007/s11005-022-01574-7), [arXiv:2112.03071](https://arxiv.org/abs/2112.03071).
5. **[DREF23]** W. De Roeck, A. Elgart, and M. Fraas, *Derivation of Kubo's formula for disordered systems at zero temperature*, Invent. Math. **235** (2024; online 2023), 489–568, DOI: [10.1007/s00222-023-01227-z](https://doi.org/10.1007/s00222-023-01227-z), [arXiv:2203.03786](https://arxiv.org/abs/2203.03786).
6. **[WMMMT25]** M. Wesle, G. Marcelli, T. Miyao, D. Monaco, and S. Teufel, *Near linearity of the macroscopic Hall current response in infinitely extended gapped fermion systems*, Commun. Math. Phys. **406** (2025), 199, [arXiv:2411.06967](https://arxiv.org/abs/2411.06967).
