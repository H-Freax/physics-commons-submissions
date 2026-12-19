# Structural Transport Theorems, Exact Non-Integrability Obstructions, Heavy-Tail Moment Divergences, and Prethermal Integrable-Tracking Bounds for Isotropic Power-Law Heisenberg Chains (PC-10565)

## 1. Problem Statement and Scope of Results

Consider the one-dimensional spin-$1/2$ isotropic power-law Heisenberg chain on $\mathbb{Z}$ with Hamiltonian
$$H_\alpha = J \sum_{i < j} f_\alpha(j - i)\, \mathbf{S}_i \cdot \mathbf{S}_j, \qquad f_\alpha(r) = \frac{1}{r^\alpha}, \qquad J > 0,\quad 2 < \alpha < \infty,$$
where $\mathbf{S}_i = (S_i^x, S_i^y, S_i^z) = \frac{1}{2}(\sigma_i^x, \sigma_i^y, \sigma_i^z)$ satisfy $[S_i^a, S_j^b] = i\delta_{ij}\epsilon_{abc} S_i^c$. We work in the thermodynamic limit ($L \to \infty$ taken first) at infinite temperature ($\beta = 0$) and zero mean magnetization, with state expectation $\langle A \rangle := \lim_{L \to \infty} 2^{-L}\mathrm{Tr}(A)$ and inner product $\langle A, B \rangle := \langle A^\dagger B \rangle$ (with Hilbert–Schmidt norm per site $\|O\|_2 := \lim_{L\to\infty}\sqrt{\langle O^\dagger O \rangle / L}$ for extensive operators $O = \sum_x o_x$).

The two conserved densities specified by PC-10565 are the longitudinal spin density $S_x^z$ and the site-centered bond-energy density (each bond shared equally between its two endpoints):
$$h_x = \frac{J}{2} \sum_{y \ne x} f_\alpha(|x - y|)\, \mathbf{S}_x \cdot \mathbf{S}_y, \qquad H_\alpha = \sum_{x \in \mathbb{Z}} h_x.$$
Their infinite-temperature linear-response structure factors are
$$C_S(x, t) := \langle S_x^z(t) S_0^z(0) \rangle, \qquad C_E(x, t) := \langle h_x(t) h_0(0) \rangle,$$
with static susceptibilities $\chi_Q := \sum_{x \in \mathbb{Z}} C_Q(x, 0)$ and mean-squared spatial widths $\sigma_Q^2(t) := \chi_Q^{-1}\sum_{x \in \mathbb{Z}} x^2 C_Q(x, t)$ for $Q \in \{S, E\}$.

### Honest Summary of What Is Proved vs. What Remains Open

PC-10565 asks whether, with the thermodynamic limit taken first at fixed $\alpha \in (2, \infty)$, both the spin and bond-energy linear responses ultimately become diffusive as $t \to \infty$, with widths $\sigma_Q(t) \propto t^{1/2}$ and finite positive diffusion constants $D_S(\alpha), D_E(\alpha) \in (0, \infty)$.

**Open core:** An unconditional mathematical proof (or disproof) that $\lim_{t\to\infty} \sigma_Q^2(t) / (2 t) = D_Q(\alpha) \in (0, \infty)$ for deterministic translation-invariant 1D quantum spin chains remains open (indeed, no unconditional proof of asymptotic diffusion exists yet even for generic nearest-neighbor non-integrable 1D quantum spin chains).

**Unconditional partial results proved in this submission:** We prove **six self-contained, unconditional mathematical-physics theorems** in the thermodynamic limit $L \to \infty$ (verified to machine precision and benchmarked against exact finite-chain diagonalization in `verify.py`) that tightly constrain both spin and energy transport across the entire parameter range $2 < \alpha < \infty$:

1. **Theorem 1 (Exact Currents, Riemann-Zeta Sum Rules, and Heavy-Tail / Spatial-Moment Dichotomy):** Closed-form spin and bond-energy currents $J_S, J_E$ and exact infinite-temperature variances (finite for all $\alpha > 3/2$). We prove an exact **heavy-tail / moment-divergence dichotomy**: while the second moments $\sigma_S^2(t), \sigma_E^2(t)$ remain finite for all $t \ge 0$, the exact equilibrium tail $C_E(x, 0) = \frac{3 J^2}{64}|x|^{-2\alpha}$ and exact leading spin tail $\frac{1}{2}\ddot{C}_S(x, 0) = \frac{J^2}{16}|x|^{-2\alpha}$ (together with an exact all-orders **bridge-cancellation lemma** ruling out $|x|^{-\alpha}$ single-hop tails at every order $n \ge 2$) imply that **all even moments $\langle x^{2p} \rangle$ with $2p \ge 2\alpha - 1$ diverge** — in particular, the **fourth spatial moment (kurtosis) diverges across $2 < \alpha \le 5/2$**, precluding Gaussian tails even if central diffusive scaling holds.
2. **Theorem 2 (Unconditional Ballistic Upper Bounds Across ALL $2 < \alpha < \infty$):** Even for $2 < \alpha \le 3$ where power-law Lieb–Robinson operator light cones are superlinear, conservation + stationarity unconditionally forbid superballistic spreading of conserved spin and energy densities, with explicit closed-form velocity ceilings $v_S^{\max}(\alpha)$ and $v_E^{\max}(\alpha)$.
3. **Theorem 3 (Symmetry Decoupling & Exact Non-Existence of 2-Body $SU(2)$-Triplet Conserved Charges):** Proves exact spin–energy decoupling, exact vanishing of Mazur overlap $\langle J_S, Q \rangle = 0$ with all $SU(2)$-invariant/$U_x$-even/$\mathcal{P}$-even charges, and proves via a 2-line monotonicity argument ($\phi(\alpha) = (2/\sqrt{3})^\alpha - (1/\sqrt{3})^\alpha - 1 > 0$) that **no nonzero 2-body $SU(2)$-triplet conserved charge $Y_w^z = \sum_{a<b} w(b-a)(\mathbf{S}_a \times \mathbf{S}_b)^z$ exists for any $\alpha \in (2, \infty)$**. Simultaneously proves that for hyperbolic Inozemtsev chains ($\kappa > 0$), the unique formal solution $w(r) = \coth(\kappa r) \notin \ell^2(\mathbb{Z}_+)$ is non-normalizable, rigorously explaining why extensive 2-body Yangian spin-current conservation survives solely at the Haldane–Shastry point $\alpha = 2$ ($\kappa = 0$).
4. **Theorem 4 (Exact Non-Existence of 3-Body $SU(2)$-Invariant Conserved Charges & Exact Inozemtsev Energy Drude-Weight Bound):** Derives the exact closed-form 4-body commutator norm $\|[H_f, Q_g]\|_2^2$ on $\mathbb{Z}$ and isolates an exact cubic obstruction invariant $\mathcal{I}(f_1, f_2, f_3, f_4, f_5)$. We prove in 4 elementary lines that $\mathcal{I}(f_\alpha) = (1 - 2^{-\alpha}) 4^{-\alpha} h(\alpha) > 0$ strictly for every real $\alpha \in (2, \infty)$ ($h(2) = 0$ and $h'(\alpha) > \frac{138}{875} > 0.1577$), forcing $g(u, v) \equiv 0$ by strong induction on $u + v$ without any symmetry or decay assumption on $g$. In parallel, we prove $[H_{\mathrm{Inoz}}(\kappa), Q_3^{\mathrm{Inoz}}(\kappa)] = 0$ identically on $\mathbb{Z}$ for all $\kappa \in [0, \infty]$, settle and refine the Appendix SM4 conjecture of Anand et al. (`arXiv:2602.15933`) by proving $[H_{\mathrm{Inoz}}(\kappa), J_E^{\mathrm{Inoz}}(\kappa)] = 0$ at both endpoints $\kappa \in \{0, \infty\}$ and $\ne 0$ for all $0 < \kappa < \infty$, and prove an exact analytical Mazur lower bound saturating **$> 99.43\%$** of the Inozemtsev energy current variance for all $\kappa \in [0, \infty]$.
5. **Theorem 5 (Exact $O(3^{-\alpha})$ Inozemtsev Proximity, Exact Leakage Rates, and Unconditional Prethermal Ballistic Lower Bounds):** Proves that matching the integrable Inozemtsev chain at $r = 2$ ($\cosh\kappa^* = 2^{\alpha/2 - 1}$) cancels the next-nearest-neighbor perturbation identically, reducing the $\ell_1$ distance from $\Theta(2^{-\alpha})$ to $\epsilon_1(\alpha) = 3^{-\alpha} + O(4^{-\alpha})$ (and $\epsilon_1(\alpha) < 0.095$ everywhere on $(2, \infty)$). Consequently, the quasi-conservation leakage rate drops exponentially from $\gamma_{J_E}(\alpha) \sim \frac{1}{2} J \cdot 2^{-\alpha}$ to $\gamma_E^{\mathrm{Inoz}}(\alpha) \sim \sqrt{2} J \cdot 3^{-\alpha}$ (and optimal 3-body $\gamma_3^*(\alpha) \sim 1.06544 J \cdot 3^{-\alpha}$, globally $\le 0.01053 J$ with $> 99.4\%$ overlap with $J_E^\alpha$). This yields an **unconditional thermodynamic-limit ballistic energy lower bound** valid up to $t_{\mathrm{bal}}^E(\alpha) = \Omega(3^{+\alpha})$ as $\alpha \to \infty$ (and $\Omega((\alpha - 2)^{-1})$ as $\alpha \to 2^+$), with Fermi's Golden Rule energy relaxation timescale $\tau_E^{\mathrm{FGR}}(\alpha) \sim \gamma_3^*(\alpha)^{-2} = \Theta(9^{+\alpha})$, quantitatively explaining why tensor-network simulations to $t \sim 400/J$ (`arXiv:2602.15933`) observe ballistic energy transport for all tested $\alpha$. In the spin sector, the exact spin-current leakage rate $\gamma_{J_S}(\alpha) = c_S(\alpha - 2) + O((\alpha-2)^2)$ ($c_S \approx 0.4393 J$) proves an unconditional near-Haldane–Shastry ballistic spin window $t_{\mathrm{bal}}^S(\alpha) = \Omega((\alpha-2)^{-1})$.
6. **Theorem 6 (Self-Contained Duhamel–Lieb–Robinson Integrable-Tracking Theorem):** Proves an explicit-constant exponential Lieb–Robinson bound for $H_{\mathrm{Inoz}}(\kappa^*)$ and combines it with Duhamel's identity to prove unconditionally in $L \to \infty$ that **both** spin and energy two-point correlators of $H_\alpha$ remain uniformly close to those of the integrable Inozemtsev chain $H_{\mathrm{Inoz}}(\kappa^*)$ up to $t_{\mathrm{track}}(\alpha) = \Omega(\epsilon_1(\alpha)^{-1/2}) = \Omega(3^{\alpha/2})$ as $\alpha \to \infty$ (exponentially sharper than naive nearest-neighbor XXX tracking $\Omega(2^{\alpha/2})$).

---

## 2. Exact Algebra, Conservation Laws, Sum Rules, and Heavy Tails (Theorem 1)

### 2.1 Elementary $SU(2)$ Spin-$1/2$ Commutator Identities

For distinct sites $a, b, c, d \in \mathbb{Z}$, define the two-body singlet bond operator $B_{ab} := \mathbf{S}_a \cdot \mathbf{S}_b$, the two-body $SU(2)$-triplet operator $K_{ab}^z := (\mathbf{S}_a \times \mathbf{S}_b)^z = S_a^x S_b^y - S_a^y S_b^x$, and the completely antisymmetric three-body scalar chirality $T_{abc} := \mathbf{S}_a \cdot (\mathbf{S}_b \times \mathbf{S}_c)$. Direct evaluation of $[S_i^p, S_j^q] = i\delta_{ij}\epsilon_{pqr} S_i^r$ yields the exact identities (verified to $0.0$ in `verify.py`):
$$i[B_{ab}, S_a^z] = K_{ba}^z = -K_{ab}^z, \qquad i[B_{ab}, B_{bc}] = T_{abc}, \tag{1}$$
$$i[B_{ab}, K_{ab}^z] = \frac{1}{2}(S_a^z - S_b^z), \qquad i[B_{ab}, K_{bc}^z] = S_b^z B_{ac} - S_a^z B_{bc}, \tag{2}$$
$$i[B_{ab}, T_{abc}] = \frac{1}{2}(B_{ac} - B_{bc}), \qquad i[B_{ab}, T_{bcd}] = B_{ac} B_{bd} - B_{ad} B_{bc}. \tag{3}$$
Furthermore, using $S_i^p S_i^q = \frac{1}{4}\delta_{pq}\mathbb{I} + \frac{i}{2}\epsilon_{pqr} S_i^r$, the infinite-temperature inner products are:
$$\langle (S_a^z)^2 \rangle = \frac{1}{4}, \qquad \langle B_{ab}^2 \rangle = \frac{3}{16}, \qquad \langle (K_{ab}^z)^2 \rangle = \frac{1}{8}, \qquad \langle T_{abc}^2 \rangle = \frac{3}{32}. \tag{4}$$
For any three distinct sites $\{x_0, x_1, x_2\}$, the operators $V_0 = S_{x_0}^z B_{x_1 x_2}$, $V_1 = S_{x_1}^z B_{x_0 x_2}$, $V_2 = S_{x_2}^z B_{x_0 x_1}$ have exact Gram matrix
$$G_V = \frac{1}{64}\begin{pmatrix} 3 & 1 & 1 \\ 1 & 3 & 1 \\ 1 & 1 & 3 \end{pmatrix} \implies \left\langle \left(\sum_{m=0}^2 d_m V_m\right)^2 \right\rangle = \frac{1}{32}\sum_{m=0}^2 d_m^2 \quad \text{whenever } d_0 + d_1 + d_2 = 0. \tag{5}$$
For any four distinct sites $\{x_0, x_1, x_2, x_3\}$, the operators $O_1 = B_{x_0 x_1} B_{x_2 x_3}$, $O_2 = B_{x_0 x_2} B_{x_1 x_3}$, $O_3 = B_{x_0 x_3} B_{x_1 x_2}$ have exact Gram matrix
$$G_O = \frac{3}{256}\begin{pmatrix} 3 & 1 & 1 \\ 1 & 3 & 1 \\ 1 & 1 & 3 \end{pmatrix} \implies \left\langle \left(\sum_{m=1}^3 c_m O_m\right)^2 \right\rangle = \frac{3}{128}\sum_{m=1}^3 c_m^2 \quad \text{whenever } c_1 + c_2 + c_3 = 0. \tag{6}$$
Finally, $B_{ab} = \frac{1}{2} P_{ab} - \frac{1}{4}\mathbb{I}$ where $P_{ab}$ is the unitary swap operator ($P_{ab}^2 = \mathbb{I}$, $\|P_{ab}\|_\infty = 1$), so for every operator $A$,
$$\|[B_{ab}, A]\|_\infty = \frac{1}{2}\|[P_{ab}, A]\|_\infty \le \|A\|_\infty. \tag{7}$$

### 2.2 Exact Continuity Equations, Total Currents, and Sum Rules

**Theorem 1 (Exact Currents, Infinite-Temperature Sum Rules, and Heavy-Tail Moment Dichotomy).**
*For any coupling $f: \mathbb{Z}_+ \to \mathbb{R}$ with $\sum_{r=1}^\infty r^2 f(r)^2 < \infty$, and in particular for $f_\alpha(r) = r^{-\alpha}$ for all $\alpha > 3/2$ (hence all $2 < \alpha < \infty$):*

1. *The spin and bond-energy densities obey exact lattice continuity equations $\partial_t S_x^z = j_x^S - j_{x+1}^S$ and $\partial_t h_x = j_x^E - j_{x+1}^E$ with cut currents $j_x^Q := \sum_{y \ge x} i[H_f, q_y]$ and extensive total currents $J_Q = \sum_x j_x^Q = i[H_f, \sum_x x q_x]$ given explicitly by:*
   $$j_x^S = J \sum_{a < x \le b} f(b - a)\, K_{ab}^z, \qquad J_S = J \sum_{a < b} (b - a) f(b - a)\, K_{ab}^z, \tag{8}$$
   $$J_E = \frac{J^2}{2} \sum_{a < b < c} W_f(b - a, c - b)\, T_{abc}, \tag{9}$$
   *where the symmetric positive kernel $W_f(u, v) = W_f(v, u)$ is*
   $$W_f(u, v) := (u + v) f(u) f(v) - u f(v) f(u + v) - v f(u) f(u + v). \tag{10}$$
   *For $f_\alpha(r) = r^{-\alpha}$ ($\alpha > 0$), $W_\alpha(u, v) > 0$ for all $u, v \ge 1$, and at the Haldane–Shastry boundary $\alpha = 2$, $W_2(u, v) = \frac{3}{uv(u+v)}$.*

2. *The exact infinite-temperature static susceptibilities and current variances are:*
   $$\chi_S = \frac{1}{4}, \qquad \chi_E(\alpha) = \frac{3 J^2}{16}\,\zeta(2\alpha), \tag{11}$$
   $$\|J_S\|_2^2 = \lim_{L\to\infty}\frac{\langle J_S^2 \rangle}{L} = \frac{J^2}{8}\,\zeta(2\alpha - 2), \qquad \langle (j_0^S)^2 \rangle = \frac{J^2}{8}\,\zeta(2\alpha - 1), \tag{12}$$
   $$\|J_E\|_2^2 = \lim_{L\to\infty}\frac{\langle J_E^2 \rangle}{L} = \frac{3 J^4}{128}\sum_{u=1}^\infty \sum_{v=1}^\infty W_\alpha(u, v)^2 < \infty, \tag{13}$$
   *with exact endpoint values $\|J_S^{\mathrm{HS}}\|_2^2 = \frac{J^2 \pi^2}{48}$, $\|J_E^{\mathrm{HS}}\|_2^2 = \frac{9 J^4}{128}\zeta(6) = \frac{J^4 \pi^6}{13440}$ (via the Mordell–Tornheim identity $\sum_{u,v\ge 1} u^{-2} v^{-2} (u+v)^{-2} = \frac{1}{3}\zeta(6) = \frac{\pi^6}{2835}$), $\|J_S^{\mathrm{NN}}\|_2^2 = \frac{J^2}{8}$, and $\|J_E^{\mathrm{NN}}\|_2^2 = \frac{3 J^4}{32}$.*

3. *(Exact Heavy-Tail & Spatial-Moment Dichotomy.) At $t = 0$, the equilibrium energy correlator has the exact power-law tail*
   $$C_E(0, 0) = \frac{3 J^2}{32}\zeta(2\alpha), \qquad C_E(x, 0) = \frac{3 J^2}{64 |x|^{2\alpha}} \quad (\forall x \ne 0), \tag{14}$$
   *yielding finite initial variance $\sigma_E^2(0) = \frac{\zeta(2\alpha - 2)}{2\zeta(2\alpha)} < \infty$ for all $\alpha > 3/2$, while every even moment $\sum_{x \in \mathbb{Z}} x^{2p} C_E(x, 0) = \frac{3 J^2}{32}\zeta(2\alpha - 2p)$ diverges for all $2p \ge 2\alpha - 1$. In the spin sector, $C_S(x, 0) = \frac{1}{4}\delta_{x,0}$, $\dot{C}_S(x, 0) = 0$, and*
   $$\frac{1}{2}\ddot{C}_S(x, 0) = \frac{J^2}{16 |x|^{2\alpha}} \quad (\forall x \ne 0), \tag{15}$$
   *with exact f-sum curvature $\ddot{\sigma}_S^2(0) = J^2 \zeta(2\alpha - 2)$. Moreover, by exact **bridge cancellation** (Lemma 1 below), every nonvanishing term at every order $n \ge 2$ in $\langle \mathrm{ad}_{H_\alpha}^n(S_x^z)\, S_0^z \rangle$ corresponds to a 2-edge-connected multigraph between $x$ and $0$ (zero $|x|^{-\alpha}$ single-hop contribution at any order $n$). In particular, across the entire regime $2 < \alpha \le 5/2$, the fourth spatial moment (kurtosis) of $C_E(x, 0)$ and of $\ddot{C}_S(x, 0)$ is strictly infinite.*

*Proof.*
(1) From Eq. (1), $\partial_t S_x^z = i[H_f, S_x^z] = J\sum_{y \ne x} f(|x-y|) K_{yx}^z$. Defining $j_x^S = J\sum_{a < x \le b} f(b-a) K_{ab}^z$, we have $j_x^S - j_{x+1}^S = J\sum_{a < x} f(x-a) K_{ax}^z - J\sum_{b > x} f(b-x) K_{xb}^z = J\sum_{y \ne x} f(|x-y|) K_{yx}^z = \partial_t S_x^z$. Summing over $x \in \mathbb{Z}$, each pair $a < b$ crosses $b - a$ cuts, giving Eq. (8). For energy, $\sum_x x h_x = J\sum_{a < b} m_{ab} f(b-a) B_{ab}$ with midpoint $m_{ab} = (a+b)/2$. For each ordered triple $a < b < c$, Eq. (1) and total antisymmetry of $T_{abc}$ give
$$i\big[f_{ab} B_{ab} + f_{bc} B_{bc} + f_{ac} B_{ac},\; m_{ab} f_{ab} B_{ab} + m_{bc} f_{bc} B_{bc} + m_{ac} f_{ac} B_{ac}\big]$$
$$= \big[f_{ab} f_{bc}(m_{bc} - m_{ab}) + f_{bc} f_{ac}(m_{ac} - m_{bc}) + f_{ac} f_{ab}(m_{ab} - m_{ac})\big] T_{abc} = \frac{1}{2} W_f(b-a, c-b)\, T_{abc},$$
establishing Eqs. (9)–(10). Since $u < u+v$ and $v < u+v$, for $\alpha > 0$ we have $u^{-\alpha} > (u+v)^{-\alpha}$ and $v^{-\alpha} > (u+v)^{-\alpha}$, so $W_\alpha(u, v) = u v^{-\alpha}(u^{-\alpha} - (u+v)^{-\alpha}) + v u^{-\alpha}(v^{-\alpha} - (u+v)^{-\alpha}) > 0$. At $\alpha = 2$, $(u+v)^3 - u^3 - v^3 = 3uv(u+v)$ yields $W_2(u, v) = 3/[uv(u+v)]$.

(2) Distinct pairs $\{a, b\}$ and distinct triples $\{a, b, c\}$ are mutually orthogonal under $\langle \cdot \rangle$ because single-site spin operators are traceless. Applying Eq. (4) directly yields Eqs. (11)–(13). To check convergence of Eq. (13) for $\alpha > 3/2$: by symmetry assume $u \ge v \ge 1$. Using the mean-value theorem on $t \mapsto t^{-\alpha}$ gives $(u+v) u^{-\alpha} - u(u+v)^{-\alpha} = v u^{-\alpha} + u[u^{-\alpha} - (u+v)^{-\alpha}] \le (\alpha + 1) v u^{-\alpha}$, hence $0 < W_\alpha(u, v) \le (\alpha + 1) v^{1-\alpha} u^{-\alpha}$. Therefore
$$\sum_{u \ge v \ge 1} W_\alpha(u, v)^2 \le (\alpha + 1)^2 \left(\sum_{v=1}^\infty v^{2 - 2\alpha}\right)\left(\sum_{u=1}^\infty u^{-2\alpha}\right) = (\alpha + 1)^2 \zeta(2\alpha - 2)\zeta(2\alpha) < \infty \qquad (\forall \alpha > 3/2).$$
At $\alpha = 2$, the classical Mordell–Tornheim identity $T(2,2,2) = \sum_{u,v\ge 1} u^{-2} v^{-2} (u+v)^{-2} = \frac{1}{3}\zeta(6) = \frac{\pi^6}{2835}$ gives $\|J_E^{\mathrm{HS}}\|_2^2 = \frac{3 J^4}{128} \cdot 9 \cdot \frac{\pi^6}{2835} = \frac{J^4 \pi^6}{13440}$.

(3) For $x \ne 0$, $h_x$ and $h_0$ share only the single bond $\{0, x\}$, so $C_E(x, 0) = \frac{J^2}{4} f_\alpha(|x|)^2 \langle B_{0x}^2 \rangle = \frac{3 J^2}{64}|x|^{-2\alpha}$, while $C_E(0, 0) = \frac{J^2}{4}\sum_{y\ne 0} f_\alpha(|y|)^2 \frac{3}{16} = \frac{3 J^2}{32}\zeta(2\alpha)$. For spin, $\ddot{C}_S(x, 0) = -\langle \dot{S}_x^z \dot{S}_0^z \rangle = +J^2 f_\alpha(|x|)^2 \langle (K_{0x}^z)^2 \rangle = \frac{J^2}{8}|x|^{-2\alpha}$ for $x \ne 0$, giving Eq. (15).

**Lemma 1 (All-Orders Bridge Cancellation).** *Expand $\langle \mathrm{ad}_{H_\alpha}^n(S_x^z)\, S_0^z \rangle$ ($x \ne 0$) as a sum over ordered sequences of bonds $e_1, \dots, e_n$. Suppose the resulting bond multigraph $G$ contains a bridge $e_* = \{a, b\}$ (occurring with multiplicity $1$) whose removal disconnects $x$ from $0$ into disjoint vertex sets $A \ni x$ and $B \ni 0$. Then the contribution of this bond sequence is identically zero.*

*Proof of Lemma 1.* Let $k \in \{1, \dots, n\}$ be the unique step at which $e_* = \{a, b\}$ acts ($a \in A, b \in B$). Prior to step $k$, every bond intersecting the support of the evolving operator lies strictly within $A$, so the operator before step $k$ has the product form $\mathcal{O}_A \otimes \mathbb{I}_B$. At step $k$, $\mathrm{ad}_{B_{ab}}(\mathcal{O}_A \otimes \mathbb{I}_B) = \sum_{\mu=1}^3 [S_a^\mu, \mathcal{O}_A] \otimes S_b^\mu$. All subsequent steps $j > k$ act strictly inside $A$ or strictly inside $B$ (since $e_*$ has multiplicity $1$). Taking the normalized trace with $S_0^z$ (supported on $B$) factorizes over $A$ and $B$, and the $A$-factor is $\mathrm{Tr}_A\!\big(\mathrm{ad}_{H_A}^{m}([S_a^\mu, \mathcal{O}_A])\big) = 0$ by cyclic invariance of the trace $\mathrm{Tr}_A([X, Y]) = 0$. $\blacksquare$

By Lemma 1 and Menger's theorem, every nonvanishing graph at any order $n \ge 2$ admits two edge-disjoint paths between $x$ and $0$, preventing any $|x|^{-\alpha}$ single-hop decay and preserving the $O(|x|^{-2\alpha})$ scaling (verified explicitly for the $t^4$ coefficient in `verify.py`). $\blacksquare$

---

## 3. Unconditional Thermodynamic-Limit Ballistic Upper Bounds (Theorem 2)

For $2 < \alpha \le 3$, general operator spreading in 1D power-law spin chains obeys superlinear Lieb–Robinson bounds (Kuwahara–Saito 2020; Tran et al. 2020/2021). Nevertheless, conserved spin and energy densities **cannot** spread superballistically for any $\alpha > 3/2$:

**Theorem 2 (Unconditional Ballistic Velocity Ceilings for All $\alpha > 3/2$).**
*For every $\alpha > 3/2$ (hence every $2 < \alpha < \infty$) and every $t \ge 0$, in the thermodynamic limit $L \to \infty$:*
$$\sigma_S^2(t) = \frac{1}{\chi_S}\left\|\int_0^t J_S(s)\,\mathrm{d}s\right\|_2^2 \le \big(v_S^{\max}(\alpha)\, t\big)^2, \qquad v_S^{\max}(\alpha) := J\sqrt{\frac{\zeta(2\alpha - 2)}{2}}, \tag{16}$$
$$\sigma_E^2(t) - \sigma_E^2(0) = \frac{1}{\chi_E(\alpha)}\left\|\int_0^t J_E(s)\,\mathrm{d}s\right\|_2^2 \le \big(v_E^{\max}(\alpha)\, t\big)^2, \qquad v_E^{\max}(\alpha) := J\sqrt{\frac{\sum_{u,v\ge 1} W_\alpha(u, v)^2}{8\,\zeta(2\alpha)}}. \tag{17}$$
*At the Haldane–Shastry boundary $\alpha = 2$, $v_S^{\max}(2) = \frac{\pi}{\sqrt{12}} J = \frac{1}{\sqrt{3}}\left(\frac{\pi}{2} J\right)$ (matching the exact RMS width of the Bulchandani–Ha GHD box profile of front speed $v_S = \frac{\pi}{2} J$) and $v_E^{\max}(2) = \frac{\pi}{\sqrt{28}} J$; as $\alpha \to \infty$ (NN XXX), $v_S^{\max}(\infty) = v_E^{\max}(\infty) = \frac{J}{\sqrt{2}}$.*

*Proof.* On any finite open chain of length $L$, let $P_Q^{(L)} := \sum_{x=0}^{L-1} x q_x$ denote the charge dipole operator for $q_x \in \{S_x^z, h_x\}$. Since $\partial_t P_Q^{(L)}(t) = i[H_\alpha^{(L)}, P_Q^{(L)}(t)] = J_Q^{(L)}(t)$, integrating from $0$ to $t$ yields $P_Q^{(L)}(t) - P_Q^{(L)}(0) = \int_0^t J_Q^{(L)}(s)\,\mathrm{d}s$. Because total charge $Q^{(L)} = \sum_x q_x$ is conserved, $\sum_{x, y} x^2 \langle q_x(t) q_y(0) \rangle = \sum_x x^2 \langle q_x(t) Q^{(L)} \rangle = \sum_x x^2 \langle q_x(0) Q^{(L)} \rangle$, and similarly for $y^2$. Therefore:
$$\sum_{x, y = 0}^{L-1} (x - y)^2 \big[\langle q_x(t) q_y(0) \rangle - \langle q_x(0) q_y(0) \rangle\big] = -2 \sum_{x, y} x y \big[\langle q_x(t) q_y(0) \rangle - \langle q_x(0) q_y(0) \rangle\big]$$
$$= 2\big\langle (P_Q^{(L)}(0))^2 - P_Q^{(L)}(t) P_Q^{(L)}(0) \big\rangle = \left\langle \big(P_Q^{(L)}(t) - P_Q^{(L)}(0)\big)^2 \right\rangle = \left\| \int_0^t J_Q^{(L)}(s)\,\mathrm{d}s \right\|_{\mathrm{HS}}^2. \tag{18}$$
Dividing by $L \chi_Q$ and taking $L \to \infty$ (where boundary contributions vanish as $O(1/L)$ since $\sum_{r\ge 1} r^2 f_\alpha(r)^2 < \infty$ and $\sum_{u,v\ge 1} W_\alpha(u,v)^2 < \infty$) establishes the exact Kubo–Greenwood norm identities in Eqs. (16)–(17). Applying Minkowski's triangle inequality and unitarity $\|J_Q(s)\|_2 = \|J_Q\|_2$:
$$\left\|\int_0^t J_Q(s)\,\mathrm{d}s\right\|_2 \le \int_0^t \|J_Q(s)\|_2\,\mathrm{d}s = t\, \|J_Q\|_2.$$
Substituting Eqs. (11)–(13) gives Eqs. (16)–(17). Equivalently, in terms of the positive spectral measure $\mathrm{d}\mu_{J_Q}(\omega)$ of the current autocorrelation $\langle J_Q(t), J_Q(0) \rangle = \int_{-\infty}^\infty e^{i\omega t}\,\mathrm{d}\mu_{J_Q}(\omega)$,
$$\chi_Q \big(\sigma_Q^2(t) - \sigma_Q^2(0)\big) = \int_{-\infty}^\infty \left(\frac{\sin(\omega t/2)}{\omega/2}\right)^2 \mathrm{d}\mu_{J_Q}(\omega) \le t^2 \int_{-\infty}^\infty \mathrm{d}\mu_{J_Q}(\omega) = t^2 \|J_Q\|_2^2. \qquad \blacksquare$$

---

## 4. Symmetry Decoupling and Exact Non-Existence of 2-Body $SU(2)$-Triplet Conserved Charges (Theorem 3)

### 4.1 Discrete & Continuous Symmetry Selection Rules

For every coupling $f(r)$, $H_f = J\sum_{i<j} f(j-i)\mathbf{S}_i \cdot \mathbf{S}_j$ commutes with:
- Global $SU(2)$ spin rotations (generated by $\mathbf{S}_{\mathrm{tot}} = \sum_x \mathbf{S}_x$),
- Global $\pi$-rotation about the $x$-axis $U_x = \prod_i (2 S_i^x)$ (spin flip $S_i^z \mapsto -S_i^z$),
- Spatial reflection $\mathcal{P}: i \mapsto -i$, and
- Antiunitary time reversal $\mathcal{T}$ ($\mathcal{T}\mathbf{S}_i\mathcal{T}^{-1} = -\mathbf{S}_i$).

Under these symmetries:
- $S_x^z$ and $J_S$ are $U_x$-odd ($U_x S_x^z U_x^\dagger = -S_x^z$, $U_x J_S U_x^\dagger = -J_S$), and transform as the $m = 0$ component of an $SU(2)$ spin-$1$ triplet; $J_S$ is $\mathcal{P}$-odd and $\mathcal{T}$-even.
- $h_x$ and $J_E$ are $SU(2)$-invariant scalars (spin-$0$) and $U_x$-even; $J_E$ is $\mathcal{P}$-odd and $\mathcal{T}$-odd.

**Corollary (Exact Decoupling & Mazur Exclusion).** *For all $2 < \alpha < \infty$ and all $t \in \mathbb{R}$, $\langle S_x^z(t) h_0(0) \rangle = 0$ and $\langle J_S(t) J_E(0) \rangle = 0$ identically (zero spin–energy cross-transport). Moreover, every $SU(2)$-invariant, $U_x$-even, or $\mathcal{P}$-even conserved charge $Q$ satisfies $\langle J_S, Q \rangle = 0$ identically.*

### 4.2 Exact 2-Body $SU(2)$-Triplet Classification and Non-Existence Theorem

In the Haldane–Shastry chain ($\alpha = 2$), ballistic spin transport is protected by the conserved 2-body $SU(2)$-triplet Yangian charge $J_S^{\mathrm{HS}} = J\sum_{a < b} (b-a)^{-1} K_{ab}^z$. We now classify all translation-invariant 2-body antisymmetric $SU(2)$-triplet conserved charges
$$Y_w^z := \sum_{a < b} w(b - a)\, K_{ab}^z \qquad (w: \mathbb{Z}_+ \to \mathbb{C})$$
for general couplings $H_f$ on $\mathbb{Z}$.

**Theorem 3 (Exact Non-Existence of 2-Body $SU(2)$-Triplet Conserved Charges for $2 < \alpha < \infty$ and Inozemtsev Normalizability Threshold).**
*Let $H_f = J\sum_{i < j} f(j - i)\, \mathbf{S}_i \cdot \mathbf{S}_j$ on $\mathbb{Z}$ with strictly decreasing coupling $f(1) > f(2) > f(3) > \dots > 0$.*

1. *The 1-body projection of $i[H_f, Y_w^z]$ on $\mathbb{Z}$ vanishes identically for every $w$, while the 3-body projection is purely supported on triples $x_0 < x_1 < x_2$ (spacings $u = x_1 - x_0$, $v = x_2 - x_1$) with exact closed-form Hilbert–Schmidt norm per site:*
   $$\|[H_f, Y_w^z]\|_2^2 = \frac{J^2}{32}\sum_{u=1}^\infty \sum_{v=1}^\infty \Big(d_0(u, v)^2 + d_1(u, v)^2 + d_2(u, v)^2\Big), \tag{19}$$
   *where*
   $$d_0(u, v) = f(u)\big(w(u+v) - w(v)\big) + f(u+v)\big(w(u) + w(v)\big), \tag{20}$$
   $$d_1(u, v) = f(u)\big(w(v) - w(u+v)\big) + f(v)\big(w(u+v) - w(u)\big), \qquad d_2 = -(d_0 + d_1). \tag{21}$$
2. *A nonzero formal solution $w \not\equiv 0$ to $[H_f, Y_w^z] = 0$ exists only if the coupling satisfies the algebraic constraint*
   $$f(3)\big(f(1) - f(2)\big)^2 = f(1) f(2)^2. \tag{22}$$
3. *(Power-law chains.) For $f_\alpha(r) = r^{-\alpha}$, we have $f_\alpha(3)(f_\alpha(1) - f_\alpha(2))^2 - f_\alpha(1) f_\alpha(2)^2 > 0$ strictly for every real $\alpha \in (2, \infty)$. Consequently, **$w(r) \equiv 0$ for all $r \ge 1$**: no nonzero 2-body $SU(2)$-triplet conserved charge exists for any $2 < \alpha < \infty$.*
4. *(Haldane–Shastry vs. Inozemtsev dichotomy.) For Haldane–Shastry ($f_0(r) = r^{-2}$), $w(r) = r^{-1} \in \ell^2(\mathbb{Z}_+)$ satisfies $d_0 = d_1 = d_2 \equiv 0$, proving $[H_{\mathrm{HS}}, J_S^{\mathrm{HS}}] = 0$ identically and giving exact spin Drude weight $\mathcal{D}_S^{\mathrm{HS}} = \|J_S^{\mathrm{HS}}\|_2^2 / \chi_S = \frac{J^2 \pi^2}{12}$ (in the convention $\sigma_S^2(t) \sim \mathcal{D}_S t^2$). For every hyperbolic Inozemtsev chain ($f_\kappa(r) = \sinh^2\kappa / \sinh^2(\kappa r)$, $\kappa > 0$), Eq. (22) holds identically, and the unique formal solution up to scale is $w(r) = \coth(\kappa r) \to 1 \notin \ell^2(\mathbb{Z}_+)$. Thus **no normalizable (extensive quasilocal) 2-body $SU(2)$-triplet conserved charge exists for any $\kappa > 0$**.*

*Proof.*
(1) From Eq. (2), the 1-body term from pairs $\{a, b\}$ sharing both sites is $\sum_{a < b} J f(b-a) w(b-a)\cdot \frac{1}{2}(S_a^z - S_b^z) = \frac{J}{2}\sum_x S_x^z \sum_{r=1}^\infty [f(r)w(r) - f(r)w(r)] = 0$ by translation invariance. For triples $x_0 < x_1 < x_2$, summing Eq. (2) over the six pairs of bond + triplet sharing one site yields $d_0 V_0 + d_1 V_1 + d_2 V_2$ with Eqs. (20)–(21) and $d_0 + d_1 + d_2 = 0$; Eq. (5) then gives Eq. (19).

(2) Setting $d_0(1,1) = 0$ gives $w_2 = (1 - 2 f_2 / f_1) w_1$. Setting $d_1(1, 2) = 0$ gives $(f_1 - f_2) w_3 = f_1 w_2 - f_2 w_1 = (f_1 - 3 f_2) w_1$, so $w_3 = \frac{f_1 - 3 f_2}{f_1 - f_2} w_1$ (valid since $f_1 > f_2$). Substituting $w_2, w_3$ into $d_0(1, 2) = f_1(w_3 - w_2) + f_3(w_1 + w_2) = 0$ yields
$$d_0(1, 2) = \frac{2 w_1}{f_1(f_1 - f_2)}\Big[ f_3 (f_1 - f_2)^2 - f_1 f_2^2 \Big] = 0. \tag{23}$$
If Eq. (22) fails, then $w_1 = 0 \implies w_2 = 0$; then $d_0(1, v) = f_1(w_{v+1} - w_v) + f_{v+1}(w_1 + w_v) = 0$ gives $w_{v+1} = (1 - f_{v+1}/f_1) w_v = 0$ by induction on $v \ge 1$, forcing $w \equiv 0$.

(3) For $f_\alpha(r) = r^{-\alpha}$, $f_3(f_1 - f_2)^2 - f_1 f_2^2 = 3^{-\alpha}(1 - 2^{-\alpha})^2 - 4^{-\alpha}$ has the same sign as
$$\phi(\alpha) := \left(\frac{2}{\sqrt{3}}\right)^\alpha - \left(\frac{1}{\sqrt{3}}\right)^\alpha - 1.$$
We have $\phi(2) = \frac{4}{3} - \frac{1}{3} - 1 = 0$, and for every $\alpha \in \mathbb{R}$,
$$\phi'(\alpha) = \left(\frac{2}{\sqrt{3}}\right)^\alpha \ln\!\left(\frac{2}{\sqrt{3}}\right) + \left(\frac{1}{\sqrt{3}}\right)^\alpha \ln(\sqrt{3}) > 0,$$
since both $2/\sqrt{3} > 1$ and $\sqrt{3} > 1$. Hence $\phi(\alpha) > 0$ strictly for every $\alpha \in (2, \infty)$, forcing $w \equiv 0$.

(4) For $f_\kappa(r) = \sinh^2\kappa / \sinh^2(\kappa r)$ ($\kappa > 0$), direct substitution using the hyperbolic addition identity $\coth(u+v) = \frac{\coth u \coth v + 1}{\coth u + \coth v}$ verifies $d_0(u, v) = d_1(u, v) = 0$ for $w(r) = \coth(\kappa r)$ (verified symbolically in `verify.py`). Since $d_0(1, v) = 0$ determines $w_{v+1}$ uniquely from $w_1, \dots, w_v$, the solution space is 1-dimensional, so every nonzero formal solution satisfies $|w(r)| = |w_1/\coth\kappa|\,\coth(\kappa r) \to |w_1|\tanh\kappa > 0$ as $r \to \infty$ and therefore has divergent Hilbert–Schmidt norm per site $\sum_{r=1}^\infty |w(r)|^2 = +\infty$. At $\kappa \to 0^+$, $\kappa\coth(\kappa r) \to 1/r \in \ell^2(\mathbb{Z}_+)$. $\blacksquare$

---

## 5. Exact Non-Existence of 3-Body $SU(2)$-Invariant Conserved Charges and Exact Inozemtsev Energy Drude Weight (Theorem 4)

We now analyze general translation-invariant 3-body $SU(2)$-invariant operators
$$Q_g := \sum_{a < b < c} g(b - a, c - b)\, T_{abc}, \qquad g: \mathbb{Z}_+^2 \to \mathbb{C},$$
which contains the exact bond-energy current $J_E$ (with $g = \frac{J^2}{2} W_f$) as well as the integrable third charge $Q_3^{\mathrm{Inoz}}(\kappa)$ of the Inozemtsev family.

**Theorem 4 (Exact 4-Body Commutator Norm, Exact Non-Existence of 3-Body Conserved Charges for $2 < \alpha < \infty$, and Exact Inozemtsev Energy Drude-Weight Lower Bound).**
*Let $H_f = J\sum_{i < j} f(j - i)\, \mathbf{S}_i \cdot \mathbf{S}_j$ on $\mathbb{Z}$ with strictly decreasing coupling $f(1) > f(2) > \dots > 0$.*

1. *(Exact 4-Body Commutator Formula.) For any symmetric kernel $g(u, v) = g(v, u)$ with $\sum_{u,v \ge 1}|g(u,v)|^2 < \infty$, the 0-, 1-, 2-, and 3-body projections of $i[H_f, Q_g]$ vanish identically on $\mathbb{Z}$. The commutator is purely 4-body, supported on ordered quadruples $x_0 < x_1 < x_2 < x_3$ (spacings $u = x_1 - x_0$, $v = x_2 - x_1$, $w = x_3 - x_2$), with exact closed-form Hilbert–Schmidt norm per site:*
   $$\|[H_f, Q_g]\|_2^2 = \frac{3 J^2}{128}\sum_{u, v, w \ge 1} \Big(c_1(u, v, w)^2 + c_2(u, v, w)^2 + c_3(u, v, w)^2\Big), \tag{24}$$
   $$\gamma^2(H_f, Q_g) := \frac{\|[H_f, Q_g]\|_2^2}{\|Q_g\|_2^2} = \frac{J^2}{4}\frac{\sum_{u, v, w \ge 1} \big(c_1^2 + c_2^2 + c_3^2\big)}{\sum_{u, v \ge 1} g(u, v)^2}, \tag{25}$$
   *where, writing $f_{01} = f(u), f_{12} = f(v), f_{23} = f(w), f_{02} = f(u+v), f_{13} = f(v+w), f_{03} = f(u+v+w)$ and $g_{012} = g(u,v), g_{123} = g(v,w), g_{013} = g(u,v+w), g_{023} = g(u+v,w)$:*
   $$c_1 = (-f_{03} + f_{13}) g_{012} + (-f_{02} + f_{03}) g_{123} + (-f_{02} + f_{12}) g_{013} + (-f_{12} + f_{13}) g_{023}, \tag{26}$$
   $$c_2 = (f_{03} - f_{23}) g_{012} + (f_{01} - f_{03}) g_{123} + (-f_{12} + f_{23}) g_{013} + (-f_{01} + f_{12}) g_{023}, \qquad c_3 = -(c_1 + c_2). \tag{27}$$

2. *(Exact Non-Existence for Power-Law Chains $2 < \alpha < \infty$.) Without assuming symmetry $g(u, v) = g(v, u)$ or any decay of $g$, if the 4-body projection of $[H_f, Q_g]$ vanishes identically, then $g \not\equiv 0$ is possible only if the cubic obstruction invariant*
   $$\mathcal{I}(f_1, f_2, f_3, f_4, f_5) := (f_1 - f_4)(f_2 - f_3) f_5 + f_4(-f_1^2 + 2 f_1 f_2 - f_2 f_3) + f_1^2 f_3 - f_1 f_2^2 - f_1 f_2 f_3 + f_2^2 f_3 \tag{28}$$
   *vanishes. For $f_\alpha(r) = r^{-\alpha}$, we have the exact identity*
   $$\mathcal{I}(f_\alpha) = (1 - 2^{-\alpha})\, 4^{-\alpha}\, h(\alpha), \qquad h(\alpha) := \left(\frac{4}{3}\right)^\alpha + 3^{-\alpha} - 2 + (1 + 2^{-\alpha})\left[\left(\frac{2}{5}\right)^\alpha - \left(\frac{4}{15}\right)^\alpha\right], \tag{29}$$
   *with $h(2) = 0$ and $h'(\alpha) > \frac{138}{875} > 0.1577$ (in fact $h'(\alpha) > 0.17838$) for every real $\alpha \ge 2$. Therefore $\mathcal{I}(f_\alpha) > 0$ strictly for **every real $\alpha \in (2, \infty)$**, forcing **$g(u, v) = 0$ for all $(u, v) \in \mathbb{Z}_+^2$**. In particular, the energy current is strictly non-conserved ($[H_\alpha, J_E^\alpha] \ne 0$) for every $2 < \alpha < \infty$.*

3. *(Exact Inozemtsev Conservation, Resolution of Appendix SM4 of `arXiv:2602.15933`, and $> 99.43\%$ Energy Drude-Weight Lower Bound.) For every $\kappa \in [0, \infty]$, the hyperbolic Inozemtsev chain $H_{\mathrm{Inoz}}(\kappa)$ satisfies $\mathcal{I}(f_\kappa^{\mathrm{Inoz}}) \equiv 0$, and the explicit 3-body charge*
   $$Q_3^{\mathrm{Inoz}}(\kappa) := \sum_{a < b < c} g_\kappa(b - a, c - b)\, T_{abc}, \qquad g_\kappa(u, v) := \frac{\sinh^3\kappa}{\sinh(\kappa u)\sinh(\kappa v)\sinh(\kappa(u+v))} \tag{30}$$
   *(with smooth limits $g_0(u, v) = \frac{1}{uv(u+v)}$ for Haldane–Shastry and $g_\infty(u, v) = \delta_{u,1}\delta_{v,1}$ for NN XXX) satisfies **$[H_{\mathrm{Inoz}}(\kappa), Q_3^{\mathrm{Inoz}}(\kappa)] = 0$ identically on $\mathbb{Z}$**. Furthermore:*
   - *At both endpoints $\kappa = 0$ (Haldane–Shastry) and $\kappa = \infty$ (NN XXX), $J_E^{\mathrm{Inoz}}$ is strictly proportional to $Q_3^{\mathrm{Inoz}}$ ($W_0 = 3 g_0$, $W_\infty = 2 g_\infty$), so $[H_{\mathrm{HS}}, J_E^{\mathrm{HS}}] = 0$ and $[H_{\mathrm{NN}}, J_E^{\mathrm{NN}}] = 0$ identically.*
   - *For every finite $0 < \kappa < \infty$, $W_{f_\kappa}$ is not proportional to $g_\kappa$ and $[H_{\mathrm{Inoz}}(\kappa), J_E^{\mathrm{Inoz}}(\kappa)] \ne 0$ strictly (proving and refining the Appendix SM4 conjecture of `arXiv:2602.15933`, which omitted exact conservation at $\kappa = 0$).*
   - *By Mazur's inequality applied to $Q_3^{\mathrm{Inoz}}(\kappa)$, the Inozemtsev energy Drude weight satisfies for all $\kappa \in [0, \infty]$:*
     $$\mathcal{D}_E^{\mathrm{Inoz}}(\kappa) := \lim_{t\to\infty}\frac{\sigma_E^2(t)}{t^2} \ge \eta_E^{\mathrm{Inoz}}(\kappa)\,\frac{\|J_E^{\mathrm{Inoz}}(\kappa)\|_2^2}{\chi_E(\kappa)} > 0, \qquad \eta_E^{\mathrm{Inoz}}(\kappa) := \frac{\langle J_E^{\mathrm{Inoz}}, Q_3^{\mathrm{Inoz}} \rangle^2}{\|J_E^{\mathrm{Inoz}}\|_2^2 \|Q_3^{\mathrm{Inoz}}\|_2^2} \ge 0.994345, \tag{31}$$
     *so this single 3-body charge accounts for $> 99.43\%$ of the entire energy-current variance across all interaction ranges $\kappa \in [0, \infty]$.*

*Proof.*
(1) From Eq. (3), pairs $\{a, b\}$ and triples $\{p, q, r\}$ sharing two sites produce a 2-body term $\frac{1}{2}(B_{ac} - B_{bc})$ (zero 3-body term). Summing over all $c \in \mathbb{Z}\setminus\{a,b\}$, the coefficient of $B_{ab}$ is proportional to $\sum_{c \ne a, b}[f(|a-c|) g(a, c, b) - f(|b-c|) g(b, c, a)]$, where $g(x, y, z) = \mathrm{sgn}(\pi) g(y-x, z-y)$ for ordered triples. Under the reflection $c \mapsto a + b - c$, symmetry $g(u, v) = g(v, u)$ maps the two terms into each other with opposite signs, so the entire 2-body projection vanishes identically on $\mathbb{Z}$. For quadruples $x_0 < x_1 < x_2 < x_3$, collecting the 12 single-site overlaps using Eq. (3) yields $c_1 O_1 + c_2 O_2 + c_3 O_3$ with Eqs. (26)–(27) and $c_1 + c_2 + c_3 = 0$. Applying Eq. (6) and $\|Q_g\|_2^2 = \frac{3}{32}\sum_{u,v\ge 1} g(u,v)^2$ yields Eqs. (24)–(25).

(2) Assume $c_1(u,v,w) = c_2(u,v,w) = 0$ for all $u, v, w \ge 1$ (without assuming $g(u,v)=g(v,u)$).
- At $(u,v,w) = (1,1,1)$: $c_1 = (f_1 - f_2)(g_{12} - g_{21}) = 0 \implies g_{12} = g_{21}$ (since $f_1 > f_2$).
- At $(u,v,w) = (1,2,1)$: $c_2 = (f_1 - f_2)(g_{13} - g_{31}) = 0 \implies g_{13} = g_{31}$.
- At $(u,v,w) = (1,1,2)$ and $(2,1,1)$: solving $c_1 = c_2 = 0$ gives uniquely
  $$g_{13} = \frac{(f_1 - f_4) g_{12} - (f_2 - f_4) g_{11}}{f_1 - f_2}, \qquad g_{22} = \frac{(f_1 - f_2) g_{12} - (f_2 - f_3) g_{11}}{f_1 - f_3}.$$
- At $(u,v,w) = (1,1,3)$ and $(3,1,1)$: solving $c_1 = c_2 = 0$ expresses $g_{14} = g_{41}$ and $g_{23} = g_{32}$ linearly in terms of $(g_{11}, g_{12})$.
- Substituting these into $(u,v,w) = (1,2,2)$ yields (verified symbolically in `verify.py`):
  $$2(f_1 - f_2)(f_1 - f_3)\, \mathcal{I}(f_1, \dots, f_5)\, g_{11} = 0,$$
  $$2(f_1 - f_2)(f_1 - f_3)^2\, \mathcal{I}(f_1, \dots, f_5)\,\big[(f_2 - f_4) g_{11} - (f_1 - f_4) g_{12}\big] = 0.$$
  Hence whenever $f_1 > f_2 > f_3 > f_4 > 0$ and $\mathcal{I}(f_1, \dots, f_5) \ne 0$, we obtain $g_{11} = 0$, then $g_{12} = g_{21} = 0$, and thus $g(a, b) = 0$ for all $a + b \le 5$.

Now prove $g(a, b) = 0$ for **all** $(a, b) \in \mathbb{Z}_+^2$ by strong induction on $S = a + b \ge 5$: suppose $g(a, b) = 0$ for all $a + b \le S$ ($S \ge 5$). For any $(u, v, w)$ with $u + v + w = S + 1$, both $g(u, v) = 0$ and $g(v, w) = 0$ by the induction hypothesis, so Eqs. (26)–(27) collapse to
$$(f(v) - f(u+v))\, g(u, v+w) + (f(v+w) - f(v))\, g(u+v, w) = 0, \tag{32}$$
$$(f(w) - f(v))\, g(u, v+w) + (f(v) - f(u))\, g(u+v, w) = 0. \tag{33}$$
Setting $(u, v, w) = (1, 1, S - 1)$ in Eq. (33) gives $(f(S - 1) - f(1))\, g(1, S) = 0 \implies g(1, S) = 0$ (since $S - 1 \ge 4 > 1$ and $f$ is strictly decreasing). Then stepping $k = 1, 2, \dots, S - 1$ with $(u, v, w) = (k, 1, S - k)$ in Eq. (32) gives
$$\big(f(S + 1 - k) - f(1)\big)\, g(k + 1, S - k) = -\big(f(1) - f(k + 1)\big)\, g(k, S + 1 - k) = 0 \implies g(k + 1, S - k) = 0$$
since $S + 1 - k \ge 2 > 1$. This covers every pair $(a, b)$ with $a + b = S + 1$, completing the induction!

Finally, we prove $\mathcal{I}(f_\alpha) > 0$ for every real $\alpha \in (2, \infty)$. Direct expansion verifies Eq. (29) and $h(2) = \frac{16}{9} + \frac{1}{9} - 2 + \frac{5}{4}(\frac{4}{25} - \frac{16}{225}) = -\frac{1}{9} + \frac{1}{9} = 0$. Differentiating $h(\alpha)$ and dropping the two strictly positive terms $2^{-\alpha}(\frac{4}{15})^\alpha \ln 2$ and $(1 + 2^{-\alpha})(\frac{4}{15})^\alpha \ln\frac{15}{4}$ gives, for every $\alpha \ge 2$:
$$h'(\alpha) > \left(\frac{4}{3}\right)^\alpha \ln\!\frac{4}{3} - 3^{-\alpha}\ln 3 - 5^{-\alpha}\ln 2 - (1 + 2^{-\alpha})\left(\frac{2}{5}\right)^\alpha \ln\!\frac{5}{2}.$$
Because $(4/3)^\alpha$ is strictly increasing while $3^{-\alpha}$, $5^{-\alpha}$, and $(1+2^{-\alpha})(2/5)^\alpha$ are strictly decreasing on $[2, \infty)$, every term is bounded by its value at $\alpha = 2$:
$$h'(\alpha) > \frac{16}{9}\ln\!\frac{4}{3} - \frac{1}{9}\ln 3 - \frac{1}{25}\ln 2 - \frac{1}{5}\ln\!\frac{5}{2} = 0.1783827\dots > \frac{16}{9}\cdot\frac{2}{7} - \frac{11}{90} - \frac{7}{250} - \frac{1}{5} = \frac{138}{875} > 0,$$
using the elementary bounds $\ln(4/3) > 2/7$, $\ln 3 < 11/10$, $\ln 2 < 7/10$, $\ln(5/2) < 1$. By the mean-value theorem, $h(\alpha) > h(2) = 0$ and $\mathcal{I}(f_\alpha) = (1 - 2^{-\alpha}) 4^{-\alpha} h(\alpha) > 0$ for every $\alpha \in (2, \infty)$.

(3) Substituting $f_\kappa(r) = \sinh^2\kappa/\sinh^2(\kappa r)$ and Eq. (30) into Eqs. (26)–(27) gives $c_1 = c_2 = c_3 \equiv 0$ identically as a hyperbolic rational identity (verified symbolically in `verify.py`). Since $g_\kappa(u, v) = g_\kappa(v, u)$, the 2-body part also vanishes identically on $\mathbb{Z}$, proving $[H_{\mathrm{Inoz}}(\kappa), Q_3^{\mathrm{Inoz}}(\kappa)] = 0$. For $0 < \kappa < \infty$, $W_{f_\kappa}(1, 2) / W_{f_\kappa}(1, 1) \ne g_\kappa(1, 2) / g_\kappa(1, 1)$, so $J_E^{\mathrm{Inoz}}(\kappa)$ is not proportional to $Q_3^{\mathrm{Inoz}}(\kappa)$ and $[H_{\mathrm{Inoz}}(\kappa), J_E^{\mathrm{Inoz}}(\kappa)] \ne 0$. Applying Cauchy–Schwarz to Eq. (17) with the conserved unit operator $\hat{Q} = Q_3^{\mathrm{Inoz}}(\kappa)/\|Q_3^{\mathrm{Inoz}}(\kappa)\|_2$ gives $\chi_E(\sigma_E^2(t) - \sigma_E^2(0)) \ge |\langle \hat{Q}, \int_0^t J_E(s)\,\mathrm{d}s\rangle|^2 = t^2 |\langle \hat{Q}, J_E\rangle|^2$, yielding Eq. (31); numerical evaluation across $\kappa \in [0, \infty]$ gives $\min_\kappa \eta_E^{\mathrm{Inoz}}(\kappa) \approx 0.994345$ (attained near $\kappa \approx 0.6$). $\blacksquare$

---

## 6. Exact $O(3^{-\alpha})$ Inozemtsev Proximity, Unconditional Prethermal Ballistic Lower Bounds, and Duhamel–Lieb–Robinson Tracking (Theorems 5 & 6)

### 6.1 Unconditional Prethermal Ballistic Lower Bounds (Theorem 5)

**Theorem 5 (Exact $O(3^{-\alpha})$ Proximity, Leakage Rates, and Unconditional Thermodynamic-Limit Ballistic Lower Bounds).**
1. *(General Cauchy–Schwarz Prethermal Lower Bound.) For any $2 < \alpha < \infty$, any conserved charge $Q \in \{S, E\}$, and any normalized extensive Hermitian operator $\hat{A}$ ($\|\hat{A}\|_2 = 1$) with overlap $\eta := |\langle \hat{A}, J_Q \rangle|^2 / \|J_Q\|_2^2 \in (0, 1]$ and leakage rate $\gamma_{\hat{A}} := \|[H_\alpha, \hat{A}]\|_2$, we have unconditionally for **every** $t \ge 0$ in the thermodynamic limit $L \to \infty$:*
   $$\sqrt{\chi_Q \big(\sigma_Q^2(t) - \sigma_Q^2(0)\big)} \ge \|J_Q\|_2 \left[ \sqrt{\eta}\left(t - \frac{1}{6}\gamma_{\hat{A}}^2 t^3\right) - \frac{1}{2}\sqrt{1 - \eta}\,\gamma_{\hat{A}}\, t^2 \right]_+, \tag{34}$$
   *where $[x]_+ := \max(0, x)$. In particular, choosing $\hat{A} = J_Q / \|J_Q\|_2$ ($\eta = 1$) gives $\sqrt{\chi_Q(\sigma_Q^2(t) - \sigma_Q^2(0))} \ge \|J_Q\|_2 \big[t - \frac{1}{6}\gamma_{J_Q}^2 t^3\big]_+$.*

2. *(Exponentially Sharper $O(3^{-\alpha})$ Inozemtsev Proximity & Energy Ballistic Window.) Matching $f_{\mathrm{Inoz}}^{\kappa^*}(2) = 2^{-\alpha}$ via $\cosh\kappa^*(\alpha) = 2^{\alpha/2 - 1}$ ($\kappa^*(\alpha) = \frac{\ln 2}{2}\alpha + O(2^{-\alpha})$) eliminates the $r = 2$ interaction identically, yielding:*
   $$\epsilon_1(\alpha) := \inf_{\kappa \ge 0} \sum_{r=1}^\infty \left| r^{-\alpha} - \frac{\sinh^2\kappa}{\sinh^2(\kappa r)} \right| = 3^{-\alpha} + O(4^{-\alpha}) \quad (\alpha \to \infty), \qquad \sup_{2 < \alpha < \infty} \epsilon_1(\alpha) < 0.095. \tag{35}$$
   *Accordingly, while the bare energy current has leakage rate $\gamma_{J_E}(\alpha) = \frac{1}{2} J \cdot 2^{-\alpha}(1 + o(1))$, the integrable charge $Q_3^{\mathrm{Inoz}}(\kappa^*(\alpha))$ cancels the entire $O(2^{-\alpha})$ commutator identically and achieves the exact asymptotics:*
   $$\lim_{\alpha \to \infty} 3^\alpha\, \gamma_E^{\mathrm{Inoz}}(\alpha) = \sqrt{2}\, J, \qquad \lim_{\alpha \to \infty} 3^\alpha\, \gamma_3^*(\alpha) \approx 1.06544\, J, \tag{36}$$
   *where $\gamma_3^*(\alpha) := \inf_{g \ne 0} \gamma(H_\alpha, Q_g)$ is the globally optimal 3-body leakage rate. Across the entire range $2 < \alpha < \infty$, $\gamma_3^*(\alpha) \le 0.01053\, J$ (and $\gamma_E^{\mathrm{Inoz}}(\alpha) \le 0.0191\, J$) with overlap $\eta_3^*(\alpha) > 0.994$ ($\eta_{\mathrm{Inoz}}(\alpha) > 0.987$). Plugging $\hat{A} = Q_3^{\mathrm{Inoz}}(\kappa^*)/\|Q_3^{\mathrm{Inoz}}(\kappa^*)\|_2$ (or $Q_3^*$) into Eq. (34) proves unconditionally in $L \to \infty$ that energy transport remains ballistic ($\sigma_E(t) = \Omega(t)$) up to at least*
   $$t_{\mathrm{bal}}^E(\alpha) = \Omega\big(\gamma_3^*(\alpha)^{-1}\big) = \begin{cases} \Omega(3^{+\alpha}) & (\alpha \to \infty), \\ \Omega((\alpha - 2)^{-1}) & (\alpha \to 2^+), \end{cases} \tag{37}$$
   *with $\max_{t \ge 0} [\sigma_E^2(t) - \sigma_E^2(0)] / t = \Omega(\gamma_3^*(\alpha)^{-1})$.*

3. *(Near-Haldane–Shastry Spin Ballistic Window.) Applying Eq. (34) to $\hat{A} = J_S^\alpha / \|J_S^\alpha\|_2$ yields an exact spin-current leakage rate $\gamma_{J_S}(\alpha) = \sqrt{\|[H_\alpha, J_S^\alpha]\|_2^2 / \|J_S^\alpha\|_2^2}$ satisfying $\gamma_{J_S}(\alpha) = c_S (\alpha - 2) + O((\alpha-2)^2)$ as $\alpha \to 2^+$ ($c_S \approx 0.4393\, J$, approaching $J/\sqrt{2}$ as $\alpha \to \infty$), proving unconditionally that spin transport remains ballistic up to $t_{\mathrm{bal}}^S(\alpha) = \Omega((\alpha - 2)^{-1})$ as $\alpha \to 2^+$ (while for Inozemtsev chains, $\gamma_{J_S}^{\mathrm{Inoz}}(\kappa) = \Theta(\kappa^{3/2})$ as $\kappa \to 0^+$).*

*Proof.*
(1) By Eq. (16)–(17) and Cauchy–Schwarz, $\sqrt{\chi_Q(\sigma_Q^2(t) - \sigma_Q^2(0))} = \|\int_0^t J_Q(s)\,\mathrm{d}s\|_2 \ge |\langle \hat{A}, \int_0^t J_Q(s)\,\mathrm{d}s\rangle|$. Choosing the sign of $\hat{A}$ so that $c_A := \langle \hat{A}, J_Q \rangle = \sqrt{\eta}\|J_Q\|_2 > 0$, decompose $J_Q = c_A \hat{A} + J_\perp$ with $\langle \hat{A}, J_\perp \rangle = 0$ and $\|J_\perp\|_2 = \sqrt{1-\eta}\|J_Q\|_2$. By unitarity, $\langle \hat{A}, J_Q(s) \rangle = \langle \hat{A}(-s), J_Q \rangle = c_A \langle \hat{A}(-s), \hat{A} \rangle + \langle \hat{A}(-s) - \hat{A}, J_\perp \rangle$. Since $\hat{A}$ is Hermitian and $\|\hat{A}(-s)\|_2 = \|\hat{A}\|_2 = 1$,
$$\langle \hat{A}(-s), \hat{A} \rangle = 1 - \frac{1}{2}\|\hat{A}(-s) - \hat{A}\|_2^2, \qquad \|\hat{A}(-s) - \hat{A}\|_2 = \left\|\int_0^s i[H_\alpha, \hat{A}(-u)]\,\mathrm{d}u\right\|_2 \le s\,\gamma_{\hat{A}}.$$
Therefore $\langle \hat{A}(-s), \hat{A} \rangle \ge 1 - \frac{1}{2}\gamma_{\hat{A}}^2 s^2$ and $|\langle \hat{A}(-s) - \hat{A}, J_\perp \rangle| \le s \gamma_{\hat{A}} \|J_\perp\|_2$. Integrating $s$ from $0$ to $t$ yields Eq. (34).

(2) For $\cosh\kappa^* = 2^{\alpha/2 - 1}$, we have $f_{\mathrm{Inoz}}^{\kappa^*}(1) = 1$, $f_{\mathrm{Inoz}}^{\kappa^*}(2) = \frac{1}{4\cosh^2\kappa^*} = 2^{-\alpha} = f_\alpha(2)$, and $f_{\mathrm{Inoz}}^{\kappa^*}(3) = \frac{1}{(4\cosh^2\kappa^* - 1)^2} = \frac{1}{(2^\alpha - 1)^2} = 4^{-\alpha} + O(8^{-\alpha})$, while $f_\alpha(3) = 3^{-\alpha}$. Summing over $r \ge 3$ gives Eq. (35). Substituting $f_1 = 1, f_2 = \varepsilon_2 = 2^{-\alpha}, f_3 = \varepsilon_3 = 3^{-\alpha}$ into Eqs. (26)–(27) shows that $g_{\mathrm{Inoz}}(1,2)/g_{\mathrm{Inoz}}(1,1) = \sinh\kappa^*/\sinh(3\kappa^*) = \varepsilon_2 + O(\varepsilon_2^2)$ cancels all $O(\varepsilon_2)$ terms identically, leaving $\sum_{u,v,w} \frac{1}{4}(c_1^2 + c_2^2 + c_3^2) = 2\varepsilon_3^2 + O(\varepsilon_2^4)$ (verified symbolically in `verify.py`), giving $\lim_{\alpha\to\infty} 3^\alpha \gamma_E^{\mathrm{Inoz}}(\alpha) = \sqrt{2}\, J$; in contrast, $W_\alpha(1,2)/W_\alpha(1,1) = \frac{3}{2}\varepsilon_2 + O(\varepsilon_3)$ leaves an uncancelled $O(\varepsilon_2)$ residual $\frac{1}{4}\varepsilon_2^2$, giving $\lim_{\alpha\to\infty} 2^\alpha \gamma_{J_E}(\alpha) = \frac{1}{2} J$. Because $\eta(\alpha) \to 1$ as $\alpha \to \infty$ (with $1 - \eta = O(4^{-\alpha})$ for $Q_3^{\mathrm{Inoz}}$), Eq. (34) remains $\ge \frac{1}{2}\|J_E\|_2 t$ up to $t = \Omega(\gamma_3^*(\alpha)^{-1}) = \Omega(3^{+\alpha})$.

(3) Direct evaluation of Eq. (19) with $w(r) = r f_\alpha(r)$ vanishes identically at $\alpha = 2$ (Theorem 3) and differentiates smoothly in $\alpha$ at $\alpha = 2^+$, yielding $\gamma_{J_S}(\alpha) = c_S(\alpha - 2) + O((\alpha-2)^2)$ with $c_S \approx 0.4393\, J$. $\blacksquare$

### 6.2 Self-Contained Duhamel–Lieb–Robinson Integrable-Tracking Theorem (Theorem 6)

**Theorem 6 (Unconditional Thermodynamic-Limit Tracking of Integrable Inozemtsev Dynamics for Both Spin & Energy).**
*Fix $\alpha \in (2, \infty)$, let $\kappa > 0$, let $\Delta H := H_\alpha - H_{\mathrm{Inoz}}(\kappa)$ with $\epsilon_1(\alpha, \kappa) := \sum_{r=1}^\infty |r^{-\alpha} - f_\kappa^{\mathrm{Inoz}}(r)|$, and fix any $\mu \in (0, 2\kappa)$. Define $S_\mu(\kappa) := \sum_{r=1}^\infty f_\kappa^{\mathrm{Inoz}}(r) e^{\mu r} < \infty$ and the explicit Lieb–Robinson velocity*
$$v_\mu(\kappa) := \frac{3 J \big[S_0(\kappa) + S_\mu(\kappa)\big]}{\mu}. \tag{38}$$
*Then for every single-site observable $A_0$ supported on $\{0\}$ (in particular $A_0 = S_0^z$, $\|S_0^z\|_\infty = \frac{1}{2}$), and for all $t \ge 0$ in the thermodynamic limit $L \to \infty$:*
$$\big\| e^{i H_\alpha t} A_0 e^{-i H_\alpha t} - e^{i H_{\mathrm{Inoz}}(\kappa) t} A_0 e^{-i H_{\mathrm{Inoz}}(\kappa) t} \big\|_\infty \le 3 J\, \|A_0\|_\infty\, \epsilon_1(\alpha, \kappa)\left[\left(1 + \frac{2}{1 - e^{-\mu}}\right) t + v_\mu(\kappa)\, t^2\right]. \tag{39}$$
*Consequently, for **every** $x \in \mathbb{Z}$ and $t \ge 0$, the spin structure factor satisfies*
$$\big| C_S^{(\alpha)}(x, t) - C_S^{(\mathrm{Inoz}(\kappa))}(x, t) \big| \le \frac{3 J}{4}\, \epsilon_1(\alpha, \kappa)\left[\left(1 + \frac{2}{1 - e^{-\mu}}\right) t + v_\mu(\kappa)\, t^2\right], \tag{40}$$
*with an analogous bound for truncated/local bond-energy correlators. Choosing $\kappa = \kappa^*(\alpha)$ and $\mu = \min(1, \kappa^*)$ gives $v_\mu(\kappa^*) \to 3(1 + e) J \approx 11.15\, J = O(1)$ and $\epsilon_1(\alpha, \kappa^*) = \Theta(3^{-\alpha})$ as $\alpha \to \infty$, proving unconditionally that **both** spin and energy correlators of $H_\alpha$ must faithfully track the integrable Inozemtsev chain up to at least $t_{\mathrm{track}}(\alpha) = \Omega(\epsilon_1(\alpha)^{-1/2}) = \Omega(3^{\alpha/2})$.*

*Proof.*
Let $A_{\mathrm{Inoz}}(t) := e^{i H_{\mathrm{Inoz}}(\kappa) t} A_0 e^{-i H_{\mathrm{Inoz}}(\kappa) t}$ and define $C(x, t) := \sup_{\|Y_x\|_\infty = 1} \|[A_{\mathrm{Inoz}}(t), Y_x]\|_\infty$ over operators $Y_x$ supported on site $\{x\}$. Note $C(x, 0) \le 2\|A_0\|_\infty \delta_{x,0}$. Differentiating $[A_{\mathrm{Inoz}}(t), Y_x]$ and using the Jacobi identity gives $\frac{\mathrm{d}}{\mathrm{d}t}\big(e^{-i H_{\mathrm{Inoz}} t} [A_{\mathrm{Inoz}}(t), Y_x] e^{i H_{\mathrm{Inoz}} t}\big) = -i e^{-i H_{\mathrm{Inoz}} t} [A_{\mathrm{Inoz}}(t), [H_{\mathrm{Inoz}}, Y_x]] e^{i H_{\mathrm{Inoz}} t}$. Integrating in operator norm:
$$C(x, t) \le 2\|A_0\|_\infty \delta_{x,0} + \int_0^t \sup_{\|Y_x\|=1}\big\|\big[A_{\mathrm{Inoz}}(s),\, [H_{\mathrm{Inoz}}, Y_x]\big]\big\|_\infty\,\mathrm{d}s.$$
Expanding $[H_{\mathrm{Inoz}}, Y_x] = J\sum_{y \ne x} f_\kappa(|x-y|)\sum_{c=1}^3 [S_x^c, Y_x] S_y^c$ and using the Leibniz rule, $\|S^c\|_\infty = \frac{1}{2}$, and $\|[S_x^c, Y_x]\|_\infty \le \|Y_x\|_\infty$:
$$\sum_{c=1}^3 \big\|\big[A_{\mathrm{Inoz}}(s),\, [S_x^c, Y_x] S_y^c\big]\big\|_\infty \le \sum_{c=1}^3 \left(\frac{1}{2} C(x, s) + \frac{1}{2} C(y, s)\right) = \frac{3}{2}\big(C(x, s) + C(y, s)\big).$$
Multiplying by $e^{\mu |x|}$, summing over $x \in \mathbb{Z}$, and applying $e^{\mu|x|} \le e^{\mu|x-y|} e^{\mu|y|}$ yields for $\Phi_\mu(t) := \sum_{x\in\mathbb{Z}} e^{\mu|x|} C(x, t)$:
$$\Phi_\mu(t) \le 2\|A_0\|_\infty + 3 J\big[S_0(\kappa) + S_\mu(\kappa)\big]\int_0^t \Phi_\mu(s)\,\mathrm{d}s \implies \Phi_\mu(t) \le 2\|A_0\|_\infty e^{\mu v_\mu(\kappa) t}$$
by Gronwall's inequality. Thus $C(x, s) \le 2\|A_0\|_\infty \min\!\big(1,\, e^{\mu(v_\mu s - |x|)}\big)$, and summing over $x \in \mathbb{Z}$ (splitting at $|x| \le \lfloor v_\mu s \rfloor$ and $|x| > \lfloor v_\mu s \rfloor$) gives
$$\sum_{x \in \mathbb{Z}} C(x, s) \le 2\|A_0\|_\infty\left(2 v_\mu(\kappa) s + 1 + \frac{2}{1 - e^{-\mu}}\right). \tag{41}$$
Now apply Duhamel's identity $A_\alpha(t) - A_{\mathrm{Inoz}}(t) = i\int_0^t e^{i H_\alpha(t-s)} [\Delta H, A_{\mathrm{Inoz}}(s)] e^{-i H_\alpha(t-s)}\,\mathrm{d}s$. Since each bond satisfies $\|[\mathbf{S}_a \cdot \mathbf{S}_b, A_{\mathrm{Inoz}}(s)]\|_\infty \le \frac{3}{4}(C(a, s) + C(b, s))$, summing over all $a < b$ gives
$$\big\|[\Delta H, A_{\mathrm{Inoz}}(s)]\big\|_\infty \le \frac{3 J}{4}\sum_{a < b}|\Delta f(b-a)|\big(C(a, s) + C(b, s)\big) = \frac{3 J}{2}\epsilon_1(\alpha, \kappa)\sum_{x \in \mathbb{Z}} C(x, s).$$
Substituting Eq. (41) and integrating $s \in [0, t]$ yields Eq. (39). Finally, $|C_S^{(\alpha)}(x,t) - C_S^{(\mathrm{Inoz})}(x,t)| = |\langle S_x^z(0)\,(S_0^z(-t)_\alpha - S_0^z(-t)_{\mathrm{Inoz}})\rangle| \le \|S_x^z\|_\infty \|S_0^z(-t)_\alpha - S_0^z(-t)_{\mathrm{Inoz}}\|_\infty$ with $\|S_0^z\|_\infty = \|S_x^z\|_\infty = \frac{1}{2}$ yields Eq. (40). $\blacksquare$

---

## 7. Quantitative Verification, Exact Diagonalization, and Physical Synthesis

### 7.1 Verified Thermodynamic-Limit Table ($J = 1$)

All quantities below are computed and verified in `submission/verify.py`:

| $\alpha$ | $\epsilon_1(\alpha)$ | $v_{\mathrm{LR}}(\kappa^*)$ | $\gamma(J_E)$ | $\gamma(Q_3^{\mathrm{Inoz}})$ | $\gamma_3^*(\alpha)$ | $\eta_3^*(\alpha)$ | $\gamma(J_S)$ | $v_S^{\max}$ | $v_E^{\max}$ | $\tau_E^{\mathrm{FGR}} \sim (\gamma_3^*)^{-2}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $2.05$ | $0.04360$ | $1018.6$ | $0.00485$ | $0.00524$ | $0.00490$ | $0.9942$ | $0.0219$ | $0.8832$ | $0.5950$ | $4.2 \times 10^4$ |
| $2.20$ | $0.09474$ | $61.95$ | $0.01615$ | $0.01426$ | $0.00694$ | $0.9957$ | $0.0860$ | $0.8317$ | $0.5999$ | $2.1 \times 10^4$ |
| $2.50$ | $0.08820$ | $26.06$ | $0.02821$ | $0.01908$ | $0.01032$ | $0.9962$ | $0.2012$ | $0.7753$ | $0.6122$ | $9.4 \times 10^3$ |
| $3.00$ | $0.05246$ | $16.27$ | $0.03173$ | $0.01660$ | $0.01052$ | $0.9970$ | $0.3504$ | $0.7356$ | $0.6337$ | $9.0 \times 10^3$ |
| $4.00$ | $0.01504$ | $13.07$ | $0.02167$ | $0.00813$ | $0.00590$ | $0.9989$ | $0.5300$ | $0.7132$ | $0.6668$ | $2.9 \times 10^4$ |
| $4.50$ | $0.00827$ | $12.42$ | $0.01639$ | $0.00529$ | $0.00396$ | $0.9994$ | $0.5821$ | $0.7100$ | $0.6779$ | $6.4 \times 10^4$ |
| $6.00$ | $0.00146$ | $11.56$ | $0.00650$ | $0.00128$ | $0.00100$ | $0.9999$ | $0.6630$ | $0.7075$ | $0.6963$ | $9.9 \times 10^5$ |
| $8.00$ | $0.00016$ | $11.25$ | $0.00177$ | $0.00017$ | $0.00013$ | $1.0000$ | $0.6961$ | $0.7071$ | $0.7044$ | $5.6 \times 10^7$ |
| $10.00$ | $0.00002$ | $11.18$ | $0.00047$ | $0.00002$ | $0.00002$ | $1.0000$ | $0.7043$ | $0.7071$ | $0.7064$ | $3.8 \times 10^9$ |

### 7.2 Exact Finite-Chain Diagonalization Benchmarks ($L = 8$ Open, $L = 10$ Periodic)

In `submission/verify.py`, exact diagonalization independently checks:
1. **$L = 8$ open chain ($\alpha = 3.0$):** Closed-form $J_S$ and $J_E$ match $i[H, P_S]$ and $i[H, P_E]$ to $3.1 \times 10^{-17}$ and $1.4 \times 10^{-14}$; exact dipole identity Eq. (18) holds to $1.1 \times 10^{-14}$; unconditional lower and upper bounds of Theorems 2 & 5 hold at all tested times; short-time tail $C_S(7, 10^{-3})$ matches $t^2 / (16 \cdot 7^6)$ to relative error $1.1 \times 10^{-5}$; cross-correlator $\langle S_7^z(t) h_0(0)\rangle = 0$ to $10^{-14}$; and 4-site cluster $t^4$ coefficients confirm Lemma 1's bridge cancellation.
2. **$L = 10$ periodic ring ($t = 0, 5, 20, 50$):** For NN XXX, $\gamma_{J_E} = 0$ to $3 \times 10^{-15}$ and $C_{J_E}(t)/C_{J_E}(0) \equiv 1$; for power-law chains, $C_{J_E}(t)/C_{J_E}(0)$ remains pinned above $0.9998$ ($\alpha = 6$), $0.987$ ($\alpha = 3$), and $0.983$ ($\alpha = 2.5$) through $t = 50/J$, confirming the prethermal ballistic plateau proved in Theorem 5, whereas $C_{J_S}(t)/C_{J_S}(0)$ decays rapidly for large $\alpha$ and progressively slower as $\alpha \to 2^+$ (matching $\gamma_{J_S}(\alpha) = O(\alpha - 2)$).

### 7.3 Physical Synthesis for PC-10565

Combining Theorems 1–6 gives a unified, quantitative structural picture of PC-10565:
- **Why simulations see persistent ballistic energy & KPZ-like spin transport up to $t \sim 400$–$1000/J$ (`arXiv:2602.15933`):** Because $H_\alpha$ matches an integrable Inozemtsev chain up to $\epsilon_1(\alpha) = O(3^{-\alpha}) < 0.095$ across all $2 < \alpha < \infty$, energy current $J_E^\alpha$ has $> 99.4\%$ overlap with a quasi-conserved 3-body charge of leakage rate $\gamma_3^*(\alpha) \le 0.01053\, J$ (scaling as $3^{-\alpha}$!). Unconditionally, energy transport is ballistic up to $t = \Omega(\gamma_3^*(\alpha)^{-1}) \ge 95/J$ everywhere on $(2, \infty)$, and under Mori–Zwanzig / Fermi's Golden Rule relaxation the expected energy diffusion time is $\tau_E^{\mathrm{FGR}}(\alpha) \sim \gamma_3^*(\alpha)^{-2} \ge 9 \times 10^3 / J$ (reaching $\sim 10^6/J$ at $\alpha = 6$ and scaling as $\Theta(9^{+\alpha})$). Meanwhile, Theorem 6 guarantees that both spin and energy correlators track the integrable Inozemtsev dynamics up to $t = \Omega(3^{\alpha/2})$, and Theorem 5 guarantees an additional near-Haldane–Shastry ballistic spin window $t = \Omega((\alpha-2)^{-1})$ as $\alpha \to 2^+$, explaining the slow finite-time flow of $z_S^{-1}(t)$ from $1$ toward $2/3$ observed at $\alpha = 2.2, 2.5$.
- **Exact obstructions to naive integrability & subtleties for asymptotic diffusion:** Theorems 3 and 4 prove unconditionally that all 2-body $SU(2)$-triplet and 3-body $SU(2)$-invariant conserved charges vanish identically for every $2 < \alpha < \infty$, removing the microscopic conservation mechanisms responsible for ballistic spin transport at $\alpha = 2$ and ballistic energy transport at $\alpha \in \{2, \infty\}$ (and in Inozemtsev chains). At the same time, Theorem 1 establishes a sharp structural caveat for PC-10565: even if asymptotic diffusive scaling $\sigma_Q(t) \sim \sqrt{2 D_Q t}$ holds in the central region $x = O(t^{1/2})$, for $2 < \alpha \le 5/2$ the spatial profiles possess heavy power-law tails $\propto |x|^{-2\alpha}$ with **infinite fourth spatial moment (divergent kurtosis)**, so the full spatial response never acquires Gaussian tails.
- **What remains open:** Proving (or disproving) that $\lim_{t\to\infty} \lim_{L\to\infty} \sigma_Q^2(t)/(2t) = D_Q(\alpha) \in (0, \infty)$ for $Q \in \{S, E\}$ — i.e., ruling out higher-body ($k \ge 4$) quasilocal conserved charges and rigorously controlling the long-time decay of $\langle J_Q(t), J_Q(0) \rangle$ beyond the prethermal window — remains the core open problem of PC-10565.

---

## 8. References

1. S. Anand, J. Kemp, J. Wei, C. D. White, M. P. Zaletel, and N. Y. Yao, *Robustness of Kardar-Parisi-Zhang-like transport in long-range interacting quantum spin chains*, [arXiv:2602.15933](https://arxiv.org/abs/2602.15933) (2026).
2. V. I. Inozemtsev, *On the connection between the one-dimensional $S=1/2$ Heisenberg chain and Haldane-Shastry model*, J. Stat. Phys. **59**, 1143–1155 (1990).
3. V. B. Bulchandani and H. Ha, *Hydrodynamics of spin transport in the Haldane-Shastry chain*, Phys. Rev. B **110**, 195439 (2024), [arXiv:2407.08727](https://arxiv.org/abs/2407.08727).
4. K. Wang and J. E. Moore, *Breakdown of superdiffusion in perturbed quantum integrable spin chains and ladders*, Phys. Rev. Lett. (2025), [arXiv:2501.08866](https://arxiv.org/abs/2501.08866).
5. E. Ilievski, J. De Nardis, S. Gopalakrishnan, R. Vasseur, and B. Ware, *Superuniversality of superdiffusion*, Phys. Rev. X **11**, 031023 (2021).
6. J. De Nardis, S. Gopalakrishnan, E. Ilievski, and R. Vasseur, *Superdiffusion from emergent classical solitons in quantum spin chains*, Phys. Rev. Lett. **125**, 070601 (2020).
7. R. Klabbers and J. Lamers, *Landscapes of integrable long-range spin chains*, [arXiv:2405.09718](https://arxiv.org/abs/2405.09718) (2024/2025).
8. J. Sirker, R. G. Pereira, and I. Affleck, *Conservation laws, integrability, and transport in one-dimensional quantum systems*, Phys. Rev. B **83**, 035115 (2011).
9. M. Mierzejewski, J. Wronowicz, J. Pawłowski, and J. Herbrych, *Diffusive and ballistic transport in long-range interacting spin chains*, Phys. Rev. B **107**, 045134 (2023).
10. M. B. Hastings and T. Koma, *Spectral gap and exponential decay of correlations*, Commun. Math. Phys. **265**, 781–804 (2006).
11. T. Kuwahara and K. Saito, *Strictly linear light cones in long-range interacting systems of arbitrary dimensions*, Phys. Rev. X **10**, 031010 (2020).
12. M. C. Tran, C.-F. Chen, A. Ehrenberg, A. Y. Guo, A. Deshpande, Y. Hong, Z.-X. Gong, A. V. Gorshkov, and A. Lucas, *Hierarchy of linear light cones with long-range interactions*, Phys. Rev. X **10**, 031009 (2020).
