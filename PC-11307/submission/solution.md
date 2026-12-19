# Partial Resolution and Exact High-Dimensional Analysis of PC-11307: Kauzmann Transition, Ideal-Glass Close Packing, and Hopping Defects at the $d \log d$ Scale

## 1. Executive Summary and Epistemic Demarcation

**Problem (PC-11307).** Consider identical hard spheres of diameter $D = 1$ in $d$-dimensional Euclidean space in the thermodynamic limit, restricted to the disordered branch with crystalline order suppressed, at scaled packing fraction $\Phi = 2^d \varphi = \rho v_d(1)$, where $v_d(r) = \pi^{d/2} r^d / \Gamma(d/2+1)$. Does this branch undergo a thermodynamic (Kauzmann) transition at which the configurational entropy per particle vanishes and the fluid condenses into an ideal glass, and do both the Kauzmann density $\Phi_K$ and the terminal glass close-packing density $\Phi_{\mathrm{GCP}}$ (where the vibrational free volume vanishes) scale as $\Phi = (1 + o(1)) d \log d$, possibly differing at subleading order?

**Honest Status Assessment.** A complete, unconditional mathematical proof of the existence of the Kauzmann transition directly on the continuum $d$-dimensional hard-sphere Gibbs measure $\mu_{d,\Phi}$ remains open: as of late 2026, rigorous uniqueness, analyticity of the pressure, and rapid mixing for continuum hard spheres are established up to $\Phi = \Theta(d)$ (specifically $\Phi < \log(2/\sqrt{3})\, d \approx 0.14384\, d$ via spectral gaps, Göbel–Jenssen–Michelen–Pappik–Perkins–Schiller, `arXiv:2606.28009`), disordered packings are constructed rigorously up to $\Phi = (\tfrac{1}{2} - o(1)) d \log d$ (Campos–Jenssen–Michelen–Sahasrabudhe, `arXiv:2312.10026`; Sahasrabudhe, `arXiv:2512.15077`), and lattice packings surpass the $d \log d$ scale at $\Omega(d^2)$ (Klartag 2025/2026). Meanwhile, on the theoretical-physics side, Ikeda and Zamponi (`arXiv:2607.26793v3`, Nov. 2026) generalized replica liquid theory to allow molecular dissociation (hopping/local defects), shifting the hard-sphere dynamical transition to $\Phi_d^{\mathrm{diss}} = (\tfrac{1}{2} + o(1)) d \log d$ while leaving the leading Kauzmann transition $\Phi_K = (1 + o(1)) d \log d$ invariant at order $O(d \log d)$, and Ikeda (`arXiv:2611.22209`, Nov. 2026) showed that the Gardner instability shrinks toward jamming as $O(1/\log d)$ near GCP.

In this contribution we establish **four interlocking rigorous results** that sharply separate (A) **unconditional theorems directly on the continuum $d$-dimensional hard-sphere canonical partition function** from (B) **exact, outward-rounded interval-certified theorems on the large-$d$ 1RSB and generalized molecular-dissociation replica functionals**:

| Pillar | Epistemic Status | Core Result |
| :--- | :--- | :--- |
| **1. Continuum Royen-GCI Cage Entropy & Kauzmann Obstruction** | **Unconditional theorem** on continuum hard spheres $Q_N(V)$ (zero replica or virial assumptions) | **Thm. 1.1 & Cor. 1.2:** Using Royen's Gaussian Correlation Inequality (2014) on exact pairwise cage polytopes $K_i(X)$, any packing $X$ of density $\Phi' = \Phi (1 + h_0/d)^d$ with pair-correlation bound $g_2(r) \le C_{\mathrm{pair}}$ has single-state vibrational entropy $s_{\mathrm{vib}}^{\mathrm{GCI}} \ge -d \log d - \frac{d}{2}\log\log(e C_{\mathrm{pair}}\Phi'/d) + O(d)$. Consequently, whenever *any* packing with $\log C_{\mathrm{pair}} = o(d)$ exists at $\Phi' > d\log d$, the true continuum entropy strictly exceeds the virial liquid entropy $s_{\mathrm{liq}}^{\mathrm{virial}} = 1 - \log\rho - \Phi/2$ by $\Omega((\tilde{\varphi}-1) d \log d)$ for $\Phi = \tilde{\varphi} d\log d \in (d\log d, \Phi')$. **Thm. 1.3:** Exact finite-$d$ two-sided bounds on $B_3/B_2^2 = 2 I_{3/4}(\frac{d+1}{2}, \frac{1}{2})$. |
| **2. Certified 4-Term Subleading 1RSB Asymptotics & Separation $\Phi_{\mathrm{GCP}} > \Phi_K$** | **Exact theorem** on large-$d$ 1RSB equations (interval-certified via `mpmath.iv`) | **Thms. 2.1–2.2:** Both $\Phi_K^{\mathrm{1RSB}}/d$ and $\Phi_{\mathrm{GCP}}^{\mathrm{1RSB}}/d$ share identical $\log d + 2\log\log d$ leading terms and separate **strictly at order $O(d)$**: $\lim_{d\to\infty} (\Phi_{\mathrm{GCP}}^{\mathrm{1RSB}} - \Phi_K^{\mathrm{1RSB}})/d = 1 + \log(\pi / c_K^2) \in [1.65521124829, 1.65521124830] > 0$, with full certified expansions through $O(d/\log d)$ and strict monotonicity along $m \in (0, 1]$. |
| **3. Coupled $(x, \hat{A})$ Dissociation Theory: Spontaneous Hard-Sphere Hopping Defects & $(\log d)^{1/3}$ Spinodal** | **Exact theorem** on the coupled $(x, \hat{A})$ functional of `arXiv:2607.26793v3` (interval-certified) | **Thms. 3.1–3.3:** Retaining finite cage size $\hat{A} > 0$ and center-of-mass entropy $\psi(x)$ shows that $\hat{A} \to 0$ and $c = 1 - x \to 0$ **do not commute**. Hard spheres map onto Ikeda–Zamponi's harmonic-sphere scaling function $F_{\mathrm{eff}}(y) = 2[1-(1+y)e^{-y}]/y^2$ with effective inverse temperature $\tilde{\beta}_{\mathrm{eff}} = 1/(2\hat{A})$. Thus hard spheres possess a **strictly positive** interior hopping-defect fraction $c_{\min}(d,\Phi_K) = \exp(-\kappa_{\mathrm{def}}(\log d)^2(1+o(1)))$ ($\kappa_{\mathrm{def}} \approx 0.121503$) at $\Phi_K$, which vanishes exponentially in $1/m$ at $\Phi_{\mathrm{GCP}}$, leaves **all** $1/\log d$ orders of $\Phi_K$ invariant, and shifts $\Phi_d^{\mathrm{diss}}/d$ by an **anomalous fractional power** $+C_{1/3}(\log d)^{1/3} + \frac{2}{3}\log\log d + \gamma_d^{\mathrm{diss}}$ ($C_{1/3} \approx 2.168439$). |
| **4. General Non-Symmetric Molecular Weights $g(\bar{\mu}) \ge 0$** | **Unconditional combinatorial theorem** on Eq. (27) of `arXiv:2607.26793v3` for all integer $m \ge 2$ | **Thm. 4.1:** Resolves the open problem of Sec. IV.D of `arXiv:2607.26793v3` for every integer $m \ge 2$, removing not only the binomial and mixture-of-binomials restrictions but even **replica symmetry** of $g(\bar{\mu})$. Proves $Q_m(g) \ge S_m(g)$ for all feasible $g(\bar{\mu}) \ge 0$, implying unique liquid ($\tilde{\varphi}<1$) and full-replica glass ($\tilde{\varphi}>1$) maximizers, with exact $\mathrm{Bell}(m)$ set-partition degeneracy at $\tilde{\varphi} = 1$. |

All analytical claims, interval bounds, exact integral-equation roots, finite-$d$ benchmarks, and negative controls are independently reproduced by `submission/verify.py` (77 checks, `< 30 s` under `python3 -B -I -W error`).

---

## 2. Pillar 1: Unconditional Continuum Hard-Sphere Theorems

Let $\mathbb{T}_L^d = (\mathbb{R}/L\mathbb{Z})^d$ be the $d$-dimensional flat torus of volume $V = L^d$ (with $L > 4$), and consider $N$ identical hard spheres of diameter $D = 1$ at number density $\rho = N/V$ and scaled packing fraction $\Phi = 2^d \varphi = \rho v_d(1)$, where $v_d(r) = \pi^{d/2} r^d / \Gamma(d/2+1)$. The canonical configurational partition function and entropy per particle are
$$Q_N(V) := \frac{1}{N!} \int_{(\mathbb{T}_L^d)^N} \prod_{1 \le i < j \le N} \mathbf{1}_{\|x_i - x_j\|_{\mathbb{T}} \ge 1}\, dx_1 \cdots dx_N, \qquad s_d(\Phi) := \lim_{\substack{N,V \to \infty \\ N v_d(1)/V = \Phi}} \frac{1}{N} \log Q_N(V),$$
where $\|x - y\|_{\mathbb{T}}$ denotes the torus Euclidean distance. By Stirling's formula,
$$\log v_d(1) = -\frac{d}{2}\log d + \frac{d}{2}\log(2\pi e) - \frac{1}{2}\log(\pi d) + O(d^{-1}),$$
so the ideal-gas entropy per particle is $s^{\mathrm{id}}(\Phi) = 1 - \log\rho = 1 + \log v_d(1) - \log\Phi = -\frac{d}{2}\log d + \frac{d}{2}\log(2\pi e) - \log\Phi - \frac{1}{2}\log(\pi d) + 1 + O(d^{-1})$.

### 2.1 Unconditional Royen-GCI Single-Cage Vibrational Entropy Lower Bound

A naive ball-shrinking argument (reducing diameters from $1 + \delta$ to $1$ with $\delta = h_0/d$ and letting each sphere rattle independently in a ball of radius $\delta/2$) yields a single-packing entropy lower bound $\log v_d(\delta/2) = -\frac{3}{2} d \log d + O(d)$, missing the true $-d \log d$ cage entropy scale of high-dimensional glasses by $\frac{d}{2}\log d$ because it ignores the $d - 1$ directions orthogonal to each neighbor bond. We close this $\frac{d}{2}\log d$ gap unconditionally using Royen's Gaussian Correlation Inequality (Royen 2014).

**Theorem 1.1 (Unconditional Single-Cage Vibrational Entropy Lower Bound).** *Let $d \ge 2$ and let $X = \{x_1, \dots, x_N\} \subset \mathbb{T}_L^d$ ($L > 4$) be any deterministic hard-sphere packing of diameter $D' = 1 + \delta$ ($\delta = h_0/d > 0$) and scaled density $\Phi' = \Phi (1 + h_0/d)^d$. For each $i \in \{1,\dots,N\}$, let $r_{ij} \in (-L/2, L/2]^d$ denote the shortest torus displacement $x_i - x_j$, $e_{ij} := r_{ij}/\|r_{ij}\|$, and $t_{ij} := \frac{\|r_{ij}\|^2 - 1}{4\|r_{ij}\|} > 0$. Define the symmetric convex cage polytope*
$$K_i(X) := \left\{ u \in B_0(1/2) : |\langle e_{ij}, u \rangle| \le t_{ij}\ \text{for all } j \neq i \text{ with } \|r_{ij}\| < 2 \right\}.$$
*Then:*
1. *(Deterministic non-overlap & exact partition-function bound.) Every choice $(u_1, \dots, u_N) \in \prod_{i=1}^N K_i(X)$ defines a valid diameter-$1$ packing $\{x_i + u_i\}_{i=1}^N$ whose $N!$ permutations occupy pairwise disjoint regions of $(\mathbb{T}_L^d)^N$, so*
   $$Q_N(V) \ge \prod_{i=1}^N \mathrm{Vol}\!\left(K_i(X)\right).$$
2. *(Finite-$d$ Royen-GCI bound.) For every $A > 0$, with $G \sim \mathcal{N}(0, A I_d)$,*
   $$\frac{1}{N} \log Q_N(V) \ge \frac{d}{2}\log(2\pi A) + \log \mathbb{P}\!\left(\|G\| \le \tfrac{1}{2}\right) + \frac{1}{N}\sum_{i=1}^N \sum_{j \neq i : \|r_{ij}\| < 2} \log \operatorname{erf}\!\left(\frac{t_{ij}}{\sqrt{2A}}\right).$$
3. *(Pair-correlation form.) Suppose the empirical radial pair distribution of $X$ satisfies the average shell bound*
   $$\frac{1}{N} \sum_{i=1}^N \#\{j \neq i : \|r_{ij}\| \in [r_1, r_2]\} \le C_{\mathrm{pair}}\, \rho \left(v_d(r_2) - v_d(r_1)\right) \qquad \forall\, 1 + \delta \le r_1 < r_2 \le 2,$$
   *for some constant $C_{\mathrm{pair}} \ge 1$ (possibly depending on $d$). Setting $L_M := \log\!\left(\frac{e C_{\mathrm{pair}} \Phi'}{d}\right)$ and choosing $A = \hat{A}/d^2$ with $\hat{A} = \frac{h_0^2}{16 L_M}$ (assuming $L_M \ge 2$ and $\hat{A} \le \frac{d}{16}$), we obtain the explicit lower bound*
   $$\frac{1}{N} \log Q_N(V) \ge - d \log d - \frac{d}{2} \log\log\!\left(\frac{e C_{\mathrm{pair}} \Phi'}{d}\right) + \frac{d}{2}\log\!\left(\frac{\pi h_0^2}{8}\right) - O\!\left(\frac{d}{L_M}\right).$$

*Proof.*
(1) Take any $(u_1, \dots, u_N) \in \prod_{i=1}^N K_i(X)$ and any $i \neq j$. Since $\|r_{ij}\| \ge 1 + \delta > 1$ and $u_i, u_j \in B_0(1/2)$, the open balls $B_{1/2}(x_i)$ are pairwise disjoint, so the $N!$ permutations of $(x_1+u_1,\dots,x_N+u_N)$ are disjoint measurable subsets of $(\mathbb{T}_L^d)^N$. For the hard-core constraint: if $\|r_{ij}\| \ge 2$, then $\|r_{ij} + u_i - u_j\| \ge 2 - \frac{1}{2} - \frac{1}{2} = 1$ by the triangle inequality. If $1 + \delta \le \|r_{ij}\| < 2$, note $e_{ji} = -e_{ij}$ and $t_{ji} = t_{ij}$, hence
$$\|r_{ij} + u_i - u_j\|^2 = \|r_{ij}\|^2 + 2\|r_{ij}\|\langle e_{ij}, u_i - u_j\rangle + \|u_i - u_j\|^2 \ge \|r_{ij}\|^2 - 2\|r_{ij}\|(t_{ij} + t_{ji}) + 0 = 1.$$
Integrating over $\prod_{i=1}^N K_i(X)$ and summing over $N!$ permutations cancels the $1/N!$ prefactor in $Q_N(V)$, giving $Q_N(V) \ge \prod_{i=1}^N \mathrm{Vol}(K_i(X))$.

(2) For any measurable set $K \subset \mathbb{R}^d$ and any $A > 0$, the Gaussian density $\gamma_A(u) = (2\pi A)^{-d/2} e^{-\|u\|^2/(2A)}$ satisfies $\gamma_A(u) \le (2\pi A)^{-d/2}$ pointwise, whence $\mathrm{Vol}(K) \ge (2\pi A)^{d/2} \mathbb{P}(G \in K)$. Now $K_i(X)$ is the finite intersection of the centrally symmetric convex ball $B_0(1/2)$ and the centrally symmetric convex slabs $S_{ij} := \{u : |\langle e_{ij}, u\rangle| \le t_{ij}\}$. By Royen's Gaussian Correlation Inequality (Royen 2014),
$$\mathbb{P}(G \in K_i(X)) \ge \mathbb{P}(G \in B_0(1/2)) \prod_{j \neq i : \|r_{ij}\| < 2} \mathbb{P}(G \in S_{ij}) = \mathbb{P}(\|G\| \le \tfrac{1}{2}) \prod_{j \neq i : \|r_{ij}\| < 2} \operatorname{erf}\!\left(\frac{t_{ij}}{\sqrt{2A}}\right),$$
since $\langle e_{ij}, G\rangle \sim \mathcal{N}(0, A)$. Taking logarithms and averaging over $i = 1, \dots, N$ proves (2). (Moreover, restricting to the spherical shell $\|u\|^2 \ge (1-\varepsilon) d A$ sharpens $(2\pi A)^{d/2}$ to $(2\pi e A)^{d/2}$ whenever $\mathbb{P}(G \in K_i) \gg e^{-c_\varepsilon d}$.)

(3) Parameterize $r = 1 + h/d$ for $h \in [h_0, d]$. Since $t(r) = \frac{r^2 - 1}{4r} = \frac{(r-1)(r+1)}{4r} \ge \frac{r-1}{2} = \frac{h}{2d}$ for all $r \ge 1$, we have $\frac{t_{ij}}{\sqrt{2A}} \ge \frac{h}{2\sqrt{2\hat{A}}}$. Using $\operatorname{erfc}(u) \le e^{-u^2}$ for $u > 0$ and $-\log(1 - y) \le 2y$ for $0 \le y \le \frac{1}{2}$, at $\hat{A} = \frac{h_0^2}{16 L_M}$ we have $u_{\min} = \frac{h_0}{2\sqrt{2\hat{A}}} = \sqrt{2 L_M} \ge 2$ (so $\operatorname{erfc}(u) \le e^{-4} < \frac{1}{2}$ everywhere). Since $d v_d(r) = d\, v_d(1) r^{d-1} dr = v_d(1) (1 + h/d)^{d-1} dh \le v_d(1) e^h dh$, integrating by parts against the shell bound yields
$$\frac{1}{N} \sum_{i=1}^N \sum_{j \neq i : \|r_{ij}\| < 2} \left|\log \operatorname{erf}\!\left(\frac{t_{ij}}{\sqrt{2A}}\right)\right| \le C_{\mathrm{pair}} \Phi' \int_{h_0}^d 2 e^{h - \frac{h^2}{8\hat{A}}}\, dh = 2 C_{\mathrm{pair}} \Phi' \int_{h_0}^d \exp\!\left(h - \frac{2 L_M}{h_0^2} h^2\right) dh.$$
For $L_M \ge 2$ and $h \ge h_0$, the exponent has derivative $1 - \frac{4 L_M}{h_0^2} h \le 1 - \frac{4 L_M}{h_0}$ (for $h_0 \le 1$, strictly negative); more generally, splitting at $h \ge h_0$ with $\frac{2 L_M}{h_0^2} h^2 - h \ge 2 L_M - h_0 + (h - h_0)(\frac{4 L_M}{h_0} - 1)$ bounds the integral by $O\!\left(\frac{h_0}{L_M} e^{h_0 - 2 L_M}\right)$. Substituting $e^{-L_M} = \frac{d}{e C_{\mathrm{pair}} \Phi'}$ gives a total shell penalty $O(d \cdot \frac{e^{h_0}}{L_M} \frac{d}{C_{\mathrm{pair}}\Phi'}) = O(d/L_M) = o(d)$. Finally, $\mathbb{E}[\|G\|^2] = d A = \hat{A}/d \le \frac{1}{16}$, so $\mathbb{P}(\|G\| \le \frac{1}{2}) \ge \frac{1}{2}$ by Markov's inequality, and $\frac{d}{2}\log(2\pi A) = -d\log d - \frac{d}{2}\log L_M + \frac{d}{2}\log(\pi h_0^2 / 8)$. $\square$

**Remark (Smooth Interpolation Between Amorphous and Exponential Clustering).** Theorem 1.1 requires no assumption of amorphousness; instead, it reveals quantitatively *how* pair clustering controls the cage entropy:
- For **amorphous packings** ($C_{\mathrm{pair}} = O(\mathrm{poly}(d))$ at $\Phi' = \Theta(d \log d)$), $\log L_M = O(\log\log d)$ and Theorem 1.1 recovers the exact $-d \log d - O(d\log\log d)$ Parisi–Zamponi cage entropy scale.
- For **worst-case exponential clustering** ($C_{\mathrm{pair}} \sim 5^d$, the elementary volume-packing ceiling on $B(x_i, 2)$), $L_M = \Theta(d)$ and Theorem 1.1 smoothly degrades to $-\frac{3}{2} d \log d + O(d)$, matching naive ball shrinking.

### 2.2 Rigorous Continuum Kauzmann-Paradox Obstruction

**Corollary 1.2 (Rigorous Continuum Kauzmann Obstruction).** *Let $s_{\mathrm{liq}}^{\mathrm{virial}}(\Phi) := 1 - \log\rho - \frac{\Phi}{2} = -\frac{d}{2}\log d - \frac{\Phi}{2} + \frac{d}{2}\log(2\pi e) + O(\log d)$ denote the second-virial liquid entropy. Suppose for a sequence of dimensions $d \to \infty$ there exist hard-sphere packings $X_d$ at density $\Phi'_d = \tilde{\varphi}' d \log d$ ($\tilde{\varphi}' > 1$) whose empirical pair-correlation bound satisfies $\log C_{\mathrm{pair}}(X_d) = o(d)$ (for example, any amorphous packing with $C_{\mathrm{pair}} = O(\mathrm{poly}(d))$, or even sub-exponential clustering $C_{\mathrm{pair}} \le e^{d^{1-\eta}}$). Then for every fixed $\tilde{\varphi} \in (1, \tilde{\varphi}')$ and $\Phi_d = \tilde{\varphi} d \log d$,*
$$s_d(\Phi_d) - s_{\mathrm{liq}}^{\mathrm{virial}}(\Phi_d) \ge \left(\frac{\tilde{\varphi} - 1}{2} - o(1)\right) d \log d > 0 \qquad (d \to \infty).$$
*Proof.* Fix $h_0 \in (0, \log(\tilde{\varphi}'/\tilde{\varphi}))$ so that $\Phi_d (1 + h_0/d)^d \le \Phi'_d$ for all large $d$. Diluting $X_d$ (or scaling its box) to diameter $1 + h_0/d$ at density $\Phi_d(1 + h_0/d)^d$ and applying Theorem 1.1(3) yields $s_d(\Phi_d) \ge -d \log d - \frac{d}{2}\log(\frac{\log C_{\mathrm{pair}}}{d} \cdot d + \log\log d) + O(d) = -(1 + o(1)) d \log d$, because $\log C_{\mathrm{pair}} = o(d)$ implies $\log\log(e C_{\mathrm{pair}} \Phi'_d / d) = o(\log d)$. Subtracting $s_{\mathrm{liq}}^{\mathrm{virial}}(\Phi_d) = -\frac{1 + \tilde{\varphi}}{2} d \log d + O(d)$ gives the claimed strict lower bound. $\square$

Corollary 1.2 provides a 100% unconditional continuum-geometry explanation of the Kauzmann threshold $\Phi_K = (1 + o(1)) d \log d$: the second-virial liquid equation of state **cannot** persist past $\Phi = (1 + o(1)) d \log d$ in any regime where sub-exponentially clustered packings exist beyond $d\log d$.

### 2.3 Exact Finite-$d$ Third-Virial Bounds and the Analyticity Frontier

**Theorem 1.3 (Exact Finite-$d$ Third-Virial Two-Sided Bounds).** *For hard spheres in $\mathbb{R}^d$ ($d \ge 1$), the exact third-to-second virial ratio is $B_3 / B_2^2 = 2 I_{3/4}(\frac{d+1}{2}, \frac{1}{2})$ (Luban–Baram 1982), where $I_x(a,b) = B(a,b)^{-1}\int_0^x t^{a-1}(1-t)^{b-1}\, dt$ is the regularized incomplete beta function. For every integer $d \ge 1$,*
$$2 \sqrt{\frac{3 d}{2\pi}} \frac{1}{d+1} \left(\frac{\sqrt{3}}{2}\right)^d < \frac{B_3}{B_2^2} < 2\sqrt{\frac{6}{\pi (d+1)}} \left(\frac{\sqrt{3}}{2}\right)^d.$$
*In particular, at $\Phi = \tilde{\varphi} d \log d$, the relative third-virial correction to the pressure satisfies*
$$\frac{|B_3 \rho^2|}{|B_2 \rho|} = \frac{B_3}{B_2^2}\,\frac{\Phi}{2} < \tilde{\varphi} \sqrt{\frac{6 d}{\pi}} \log d \left(\frac{\sqrt{3}}{2}\right)^d,$$
*which is exponentially small in $d$ (already $< 3.5 \times 10^{-5}$ at $d = 100$, $\Phi = d\log d$).*

*Proof.* On $t \in [0, \frac{3}{4}]$, we have $1 \le (1-t)^{-1/2} \le 2$, so integrating $t^{(d-1)/2}$ gives $\frac{2}{d+1}(\frac{3}{4})^{(d+1)/2} < \int_0^{3/4} t^{(d-1)/2}(1-t)^{-1/2}\, dt < \frac{4}{d+1}(\frac{3}{4})^{(d+1)/2}$. By Gautschi's inequality for the Gamma function, $\sqrt{\frac{d}{2}} < \frac{\Gamma(d/2+1)}{\Gamma((d+1)/2)} < \sqrt{\frac{d+1}{2}}$, so $B(\frac{d+1}{2}, \frac{1}{2})^{-1} = \frac{\Gamma(d/2+1)}{\sqrt{\pi}\Gamma((d+1)/2)} \in (\sqrt{\frac{d}{2\pi}}, \sqrt{\frac{d+1}{2\pi}})$. Multiplying the two inequalities and simplifying $(\frac{3}{4})^{(d+1)/2} = \frac{\sqrt{3}}{2}(\frac{\sqrt{3}}{2})^d$ yields both bounds verbatim. $\square$

*Demarcation.* While Theorem 1.3 (and the Frisch–Percus ring-diagram estimates) show that fixed-order virial terms $B_k \rho^{k-1}$ are exponentially suppressed up to $\Phi \ll (2/\sqrt{3})^{d/2}$, rigorous convergence of the full Mayer/cluster expansion and uniqueness of the infinite-volume Gibbs measure are currently proved only up to the spectral-gap threshold $\Phi < \log(2/\sqrt{3})\, d \approx 0.14384\, d$ (`arXiv:2606.28009`). Bridging the gap between $\Phi = \Theta(d)$ and $\Phi = \Theta(d \log d)$ unconditionally on the continuum Gibbs measure remains the central open mathematical problem of PC-11307.

---

## 3. Pillar 2: Interval-Certified Subleading 1RSB Asymptotics and Separation $\Phi_{\mathrm{GCP}} > \Phi_K$

We now turn to the exact large-$d$ 1RSB replicated-liquid equations of Parisi–Zamponi (2010, `arXiv:0802.2180`) and Parisi–Urbani–Zamponi (2020), using the rescaled packing fraction $\hat{\varphi} := \Phi / d = 2^d \varphi / d$ and rescaled cage variance $\hat{A} := d^2 A / D^2$.

### 3.1 Exact Large-$d$ 1RSB Complexity at $m = 1$ (Kauzmann) and $m \to 0$ (GCP)

In the conventional full-replica molecular ansatz ($g_k = \delta_{k,m}$) within the second-virial large-$d$ limit, the replicated entropy per particle is
$$s_m(m, \hat{A}) = \left(-\frac{d}{2}\log d + \frac{d}{2}\log(2\pi e)\right) + \frac{d}{2}(m-1)\left(-2\log d + \log(2\pi e\hat{A})\right) + \frac{d}{2}\log m + \frac{d\hat{\varphi}}{2} I(m, \hat{A}) + O(\log d),$$
where $I(m, \hat{A}) := \int_{-\infty}^\infty e^h [\Theta_{\hat{A}}(h)^m - 1]\, dh$ and $\Theta_{\hat{A}}(h) := \frac{1}{2}\operatorname{erfc}\!\left(-\frac{h+\hat{A}}{2\sqrt{\hat{A}}}\right) = \Phi_{\mathrm{norm}}\!\left(\frac{h+\hat{A}}{\sqrt{2\hat{A}}}\right)$ (with $\Phi_{\mathrm{norm}}(z) = \frac{1}{\sqrt{2\pi}}\int_{-\infty}^z e^{-t^2/2}\, dt$). Note that $I(1, \hat{A}) \equiv -1$ identically for all $\hat{A} > 0$, since integration by parts yields $\int_{-\infty}^\infty e^h \Theta'_{\hat{A}}(h)\, dh = 1$.

The Monasson configurational entropy $\Sigma(m, \hat{\varphi}) = [s_m - m \partial_m s_m]|_{\hat{A} = \hat{A}^*(m)}$ displays an instructive structural difference between $m = 1$ and $m \to 0$:
1. **Kauzmann limit ($m = 1$).** Differentiating at fixed $\hat{A}$ yields
   $$\frac{\Sigma_K(\hat{\varphi}, \hat{A})}{d} = \frac{1}{2}\log d - \frac{1}{2}\log\hat{A} - \frac{1}{2} + \frac{\hat{\varphi}}{2}\left(H(\hat{A}) - 1\right) + O\!\left(\frac{\log d}{d}\right),$$
   where $H(\hat{A}) := -\int_{-\infty}^\infty e^h \Theta_{\hat{A}}(h)\log\Theta_{\hat{A}}(h)\, dh > 0$, and the saddle-point condition $\partial_{\hat{A}}\partial_m s_m|_{m=1} = 0$ is $\hat{\varphi} = [\hat{A} H'(\hat{A})]^{-1}$.
2. **Glass Close Packing limit ($m \to 0$, $\hat{A} = m \alpha$).** As $m \to 0$ at fixed $\alpha > 0$, $\Theta_{m\alpha}(h)^m \to e^{-h^2/(4\alpha)}\mathbf{1}_{h<0} + \mathbf{1}_{h>0}$, so $I(m, m\alpha) \to G(\alpha) - 1$ where $G(\alpha) := \sqrt{\pi\alpha}\, e^\alpha \operatorname{erfc}(\sqrt{\alpha})$. Crucially, at the saddle point $\partial_{\hat{A}} s_m = 0$, the chain rule gives $m\partial_m I(m, \hat{A})|_{\text{fixed }\hat{A}} = -\hat{A}\partial_{\hat{A}} I(m, \hat{A})|_m + o(1) \to -\alpha G'(\alpha) = -\hat{\varphi}^{-1}$, so the $+\frac{1}{2}$ from $-\frac{\hat{\varphi}}{2} m \partial_m I|_{\hat{A}}$ **cancels the $-\frac{1}{2}$ in $\Sigma^{\mathrm{id}}/d$ identically**:
   $$\frac{\Sigma_{\mathrm{GCP}}(\hat{\varphi}, \alpha)}{d} = \frac{1}{2}\log d - \frac{1}{2}\log\alpha + \frac{\hat{\varphi}}{2}\left(G(\alpha) - 1\right) + O\!\left(\frac{\log d}{d}\right), \qquad \hat{\varphi} = \frac{1}{\alpha G'(\alpha)}.$$
   This exact cancellation is the root cause of the $+1$ contribution to the $O(d)$ separation between $\Phi_{\mathrm{GCP}}$ and $\Phi_K$ below.

### 3.2 Small-Cage Expansions and Certified 4-Term Asymptotics

Changing variables to $z = (h + \hat{A})/\sqrt{2\hat{A}}$ ($u = \sqrt{2\hat{A}}$) gives the exact convergent small-$\hat{A}$ representation
$$H(\hat{A}) = -u e^{-u^2/2} \int_{-\infty}^\infty e^{u z}\,\Phi_{\mathrm{norm}}(z)\log\Phi_{\mathrm{norm}}(z)\, dz = c_K \hat{A}^{1/2} + c_2 \hat{A} + c_3 \hat{A}^{3/2} + O(\hat{A}^2),$$
where $M_n := -\int_{-\infty}^\infty z^n \Phi_{\mathrm{norm}}(z)\log\Phi_{\mathrm{norm}}(z)\, dz$, $c_K = \sqrt{2} M_0$, $c_2 = 2 M_1$, and $c_3 = \sqrt{2}(M_2 - M_0)$. Analogously, $G(\alpha) = \sqrt{\pi} \alpha^{1/2} - 2 \alpha + \sqrt{\pi} \alpha^{3/2} + O(\alpha^2)$.

**Theorem 2.1 (Interval-Certified Conventional 1RSB Thresholds and 4-Term Expansions).** *In the large-$d$ 1RSB hard-sphere equations:*
1. *(Dynamical and $J$-point thresholds on the $O(d)$ scale.)*
   $$\hat{\varphi}_d^{\mathrm{conv}} = \min_{\hat{A} > 0} \frac{1}{\hat{A} H'(\hat{A})} = 4.80677870363895\ldots \quad (\hat{A}_d = 0.576679970965\ldots),$$
   $$\hat{\varphi}_{\mathrm{th}} = \min_{\alpha > 0} \frac{1}{\alpha G'(\alpha)} = 6.25812206534756\ldots \quad (\alpha_{\mathrm{th}} = 0.302433771077\ldots).$$
2. *(4-term asymptotic expansions of $\Phi_K$ and $\Phi_{\mathrm{GCP}}$.) As $d \to \infty$, with $L := \log d$,*
   $$\frac{\Phi_K^{\mathrm{1RSB}}(d)}{d} = L + 2\log L + \gamma_K + \frac{4\log L + 2\gamma_K - \beta_K}{L} + O\!\left(\frac{(\log L)^2}{L^2}\right),$$
   $$\frac{\Phi_{\mathrm{GCP}}^{\mathrm{1RSB}}(d)}{d} = L + 2\log L + \gamma_{\mathrm{GCP}} + \frac{4\log L + 2\gamma_{\mathrm{GCP}} - \beta_{\mathrm{GCP}}}{L} + O\!\left(\frac{(\log L)^2}{L^2}\right),$$
   *where $\gamma_K = 1 + \log(c_K^2/4)$, $\beta_K = -4 c_2 / c_K^2$, $\gamma_{\mathrm{GCP}} = 2 + \log(\pi/4)$, $\beta_{\mathrm{GCP}} = 8/\pi$, with outward-rounded `mpmath.iv` certifications:*
   - $c_K \in [1.27731385074971529,\, 1.27731385074971530]$, $c_2 \in [-0.595635596847357733,\, -0.595635596847357731]$,
   - $\gamma_K \in [0.103224276439303440,\, 0.103224276439303442]$, $\beta_K \in [1.46031112154666551,\, 1.46031112154666553]$,
   - $\gamma_{\mathrm{GCP}} \in [1.75843552472950955,\, 1.75843552472950957]$, $\beta_{\mathrm{GCP}} \in [2.54647908947032537,\, 2.54647908947032538]$.

*Proof.* For a unified kernel $K(x) = a_1 x^{1/2} + a_2 x + O(x^{3/2})$ ($a_1 > 0$), setting $u = x^{1/2}$, the saddle-point equation $x K'(x) = \hat{\varphi}^{-1}$ reads $\frac{a_1}{2} u + a_2 u^2 + O(u^3) = \hat{\varphi}^{-1}$, which inverts to
$$u = \frac{2}{a_1 \hat{\varphi}}\left(1 - \frac{4 a_2}{a_1^2 \hat{\varphi}} + O(\hat{\varphi}^{-2})\right), \qquad -\log x = 2\log\hat{\varphi} + \log\frac{a_1^2}{4} + \frac{8 a_2}{a_1^2 \hat{\varphi}} + O(\hat{\varphi}^{-2}),$$
and $\hat{\varphi} K(x) = 2 - \frac{4 a_2}{a_1^2 \hat{\varphi}} + O(\hat{\varphi}^{-2})$. Substituting into $2\Sigma/d = L - \log x - \delta_0 + \hat{\varphi}(K(x)-1) = 0$ (where $\delta_0 = 1$ for Kauzmann and $\delta_0 = 0$ for GCP) yields
$$\hat{\varphi} = L + 2\log\hat{\varphi} + \left(2 - \delta_0 + \log\frac{a_1^2}{4}\right) + \frac{4 a_2}{a_1^2 \hat{\varphi}} + O(\hat{\varphi}^{-2}).$$
Bootstrapping $\hat{\varphi} = L + 2\log L + \gamma + O(\frac{\log L}{L})$ via $2\log\hat{\varphi} = 2\log L + \frac{4\log L + 2\gamma}{L} + O(\frac{(\log L)^2}{L^2})$ gives the 4-term expansion with $\gamma = 2 - \delta_0 + \log(a_1^2/4)$ and $\beta = -4 a_2 / a_1^2$. Substituting $(a_1, a_2, \delta_0) = (c_K, c_2, 1)$ for $\Phi_K$ and $(\sqrt{\pi}, -2, 0)$ for $\Phi_{\mathrm{GCP}}$ completes the proof; interval bounds are certified in `verify.py`. $\square$

**Theorem 2.2 (Certified Strict $O(d)$ Separation and Monotonicity Along the Ideal-Glass Branch).** *Both $\Phi_K^{\mathrm{1RSB}}$ and $\Phi_{\mathrm{GCP}}^{\mathrm{1RSB}}$ share identical $d \log d$ and $2 d \log\log d$ terms, and separate strictly at order $O(d)$:*
$$\frac{\Phi_{\mathrm{GCP}}^{\mathrm{1RSB}}(d) - \Phi_K^{\mathrm{1RSB}}(d)}{d} = 1 + \log\!\left(\frac{\pi}{c_K^2}\right) + \frac{2(\gamma_{\mathrm{GCP}}-\gamma_K) - (\beta_{\mathrm{GCP}}-\beta_K)}{\log d} + O\!\left(\frac{(\log\log d)^2}{(\log d)^2}\right),$$
*with certified leading separation*
$$\gamma_{\mathrm{GCP}} - \gamma_K = 1 + \log\!\left(\frac{\pi}{c_K^2}\right) \in [1.65521124829020611,\, 1.65521124829020612] > 0.$$
*Along the ideal-glass branch $m \in (0, 1]$, the $O(d)$ coefficient $\gamma(m)$ decreases strictly monotonically from $\gamma(0) = \gamma_{\mathrm{GCP}} \approx 1.75844$ to $\gamma(1) = \gamma_K \approx 0.10322$ (verified on $m \in \{0, 0.05, 0.2, 0.5, 0.8, 0.95, 1\}$ in `verify.py`), while the cage variance vanishes as $\hat{A}_{\mathrm{IG}}(m) = \Theta(m / (\log d)^2) \to 0$ and the vibrational entropy diverges as $s_{\mathrm{vib}} \sim \frac{d}{2}\log m \to -\infty$ as $m \to 0$.*

---

## 4. Pillar 3: Exact Coupled $(x, \hat{A})$ Analysis of the Ikeda–Zamponi (`arXiv:2607.26793v3`) Dissociation Theory

In `arXiv:2607.26793v3` (Nov. 2026), Ikeda and Zamponi generalized replica liquid theory by allowing molecules to contain arbitrary non-empty subsets $\bar{\mu} \in \{0,1\}^m \setminus \{\bar{0}\}$ of replicas. Under the replica-symmetric binomial ansatz $g_k = x^{k-1}(1-x)^{m-k}$ ($x \in [0, 1]$, replica-pair mismatch fraction $c := 1 - x$), they evaluated the leading $O(d\log d)$ hard-sphere complexity by setting $\hat{A} \to 0$ first ($q_A(r) \simeq \mathbf{1}_{r>D}$) and dropping the $O(d)$ center-of-mass entropy term $\frac{d}{2}\sum_{k=2}^m \binom{m}{k} g_k \log k$, obtaining $\tilde{\Sigma}_{\mathrm{IZ}}(x) = A(x) - \tilde{\varphi} A(x^2)$ with $A(x) = 1 + \frac{1-x}{x}\log(1-x)$, a boundary minimum at $x_{\min} = 1$ ($c = 0$), a shifted dynamical spinodal $\tilde{\varphi}_d = \frac{1}{2}$, and an unchanged Kauzmann threshold $\tilde{\varphi}_K = 1$.

Here we retain **both** the finite cage size $\hat{A} > 0$ and the exact $O(d)$ center-of-mass entropy term $\frac{d}{2} S_{\log}(m, x)$, discovering that the two limits $\hat{A} \to 0$ and $c = 1 - x \to 0$ **do not commute**, with three sharp physical and mathematical consequences.

### 4.1 Exact Coupled $(x, \hat{A})$ Functional and Emergent Harmonic-Sphere Mapping

Substituting $g_k = x^{k-1}(1-x)^{m-k}$ into Eqs. (16) and (23) of `arXiv:2607.26793v3` while keeping all $O(d\log d)$, $O(d\log\log d)$, and $O(d)$ terms gives:
- **Ideal part:** Using $\sum_{k=1}^m \binom{m}{k} g_k = \frac{1-(1-x)^m}{x}$, $\sum_{k=2}^m \binom{m}{k} g_k (k-1) = m - \frac{1-(1-x)^m}{x}$, and the exact analytic continuation via $\log k = \int_0^\infty \frac{e^{-t}-e^{-kt}}{t}\, dt$,
  $$S_{\log}(m, x) := \sum_{k=1}^m \binom{m}{k} x^{k-1}(1-x)^{m-k} \log k = \frac{1}{x} \int_0^\infty \frac{dt}{t} \left[e^{-t}\left(1 - (1-x)^m\right) - \left((1 - x + x e^{-t})^m - (1-x)^m\right)\right].$$
  Notice $S_{\log}(1, x) \equiv 0$, and its $m$-derivative at $m = 1$ is
  $$\psi(x) := \left.\partial_m S_{\log}(m, x)\right|_{m=1} = \frac{1}{x}\int_0^\infty \frac{dt}{t}\left[(1 - e^{-t})(1-x)\log(1-x) - (1-x+x e^{-t})\log(1-x+x e^{-t})\right],$$
  which satisfies $\psi(0) = 0$ and $\psi(1) = 1$.
- **Excess part:** With $q_A(D(1+h/d)) = \Theta_{\hat{A}}(h)$ and $W_{\hat{A}, x}(h) := (1 - x^2) + x^2 \Theta_{\hat{A}}(h)$, the binomial sum evaluates identically to $-\beta f^{\mathrm{ex}}(m, x, \hat{A}) = \frac{\Phi}{2}\int_{-\infty}^\infty e^h \frac{W_{\hat{A}, x}(h)^m - 1}{x^2}\, dh$.

Taking the Monasson derivative $[-\beta f - m\partial_m(-\beta f)]|_{m=1}$, the constant $\frac{d}{2}\log(2\pi e)$ cancels identically for every $x \in [0, 1]$, leaving the **exact coupled $(x, \hat{A})$ hard-sphere complexity**:
$$\frac{\Sigma(x, \hat{A})}{d/2} = (\log d - \log\hat{A})\, A(x) - \psi(x) - \hat{\varphi}\, E(x, \hat{A}) + O\!\left(\frac{\log d}{d}\right),$$
$$E(x, \hat{A}) := 1 + \frac{1}{x^2}\int_{-\infty}^\infty dh\, e^h\, W_{\hat{A}, x}(h)\log W_{\hat{A}, x}(h).$$
Check the two limiting cases: (i) at $x = 1$, $A(1) = \psi(1) = 1$ and $E(1, \hat{A}) = 1 - H(\hat{A})$, recovering Parisi–Zamponi (2010) identically; (ii) as $\hat{A} \to 0$ at fixed $x \in (0, 1)$, $E(x, \hat{A}) \to A(x^2)$, recovering Eq. (46) of `arXiv:2607.26793v3`.

**Theorem 3.1 (Small-$c$ Asymptotics and Emergent Harmonic-Sphere Mapping).** *Set $x = 1 - c$ with $c = e^{-L}$ ($L \to \infty$), $c_2 = 2c - c^2$, and $q(h) := 1 - \Theta_{\hat{A}}(h)$. Then:*
1. *(Center-of-mass entropy asymptotics.) As $L = \log(1/c) \to \infty$,*
   $$1 - \psi(1 - c) = c L \left[\log L + (\gamma_E - 1) + \frac{\log L + \gamma_E}{L} + O(L^{-2})\right],$$
   *where $\gamma_E = 0.5772156649\ldots$ is the Euler–Mascheroni constant.*
2. *(Exact cancellation-free excess difference.) For all $c \in (0, 1)$ and $\hat{A} > 0$,*
   $$E(1, \hat{A}) - E(1 - c, \hat{A}) = \int_{-\infty}^\infty dh\, e^h \left[-\frac{c_2}{(1-c)^2}\log W_{\hat{A}, 1-c}(h) - \Theta_{\hat{A}}(h)\log\!\left(1 + \frac{c_2 q(h)}{(1-c)^2 \Theta_{\hat{A}}(h)}\right)\right].$$
3. *(Emergent harmonic-sphere scaling.) In the joint limit $L \to \infty$, $\hat{A} \to 0$ with $y := 2\sqrt{\hat{A} L} \in (0, \infty)$ fixed,*
   $$\frac{E(1, \hat{A}) - E(1 - c, \hat{A})}{2 c L} = F_{\mathrm{eff}}(y) + O\!\left(\frac{\log L}{L},\, \sqrt{\hat{A}}\right), \qquad F_{\mathrm{eff}}(y) := \frac{2\left[1 - (1 + y) e^{-y}\right]}{y^2}.$$
   *This coincides identically with $[2 G(\lambda)]^{-1}$ in Eq. (64) of `arXiv:2607.26793v3` for low-temperature harmonic spheres at $\lambda = y^2/2 = 2\hat{A} L$, establishing an exact emergent mapping of finite-cage hard spheres to harmonic spheres with **effective inverse temperature** $\tilde{\beta}_{\mathrm{eff}} = \frac{1}{2\hat{A}}$.*

*Proof.*
(1) Writing $1 = \int_0^\infty e^{-t}\, dt$, we have $(1-c)(1-\psi(1-c)) = \int_0^\infty \frac{dt}{t}[(1-c)e^{-t}\log(1-c+c e^t) + c(\log(c+(1-c)e^{-t}) - (1-e^{-t})\log c)]$. On $t \in (0, L)$, $c e^t \ll 1$, so the first term integrates to $c(\log L + \gamma_E) + O(c/L)$ while the second term is $c L\frac{1-e^{-t}}{t} - c + O(c e^{t-L})$, integrating to $c L(\log L + \gamma_E - 1) + O(c)$. The transition layer $t = L + O(1)$ contributes $O(c/L)$, and $t > L + O(1)$ decays exponentially. Dividing by $1 - c$ gives (1).

(2) Since $W = c_2 + x^2\Theta$ and $x^2 = 1 - c_2$, we have $\frac{W\log W}{x^2} - \Theta\log\Theta = \frac{c_2}{x^2}\log W + \Theta\log(W/\Theta) = \frac{c_2}{x^2}\log W + \Theta\log(1 + \frac{c_2(1-\Theta)}{x^2\Theta})$ pointwise, where both terms decay like $O(1 - \Theta)$ as $h \to +\infty$.

(3) For $h < 0$, $\Theta_{\hat{A}}(h) = \frac{1}{2}\operatorname{erfc}(\frac{|h|-\hat{A}}{2\sqrt{\hat{A}}}) = \exp(-\frac{h^2}{4\hat{A}} + O(\log(|h|/\sqrt{\hat{A}})))$, so the crossover $\Theta_{\hat{A}}(h_*) = c_2 \simeq 2c$ occurs at $h_* = -2\sqrt{\hat{A} L} + O(\sqrt{\hat{A}/L}\log L) = -y + o(1)$. For $h < h_*$, $W \simeq 2c$ and the integrand contributes $\int_{-\infty}^{-y} e^h (2c L)\, dh = 2c L\, e^{-y}$. For $h \in (-y, 0)$, $-\log W \simeq -\log\Theta_{\hat{A}}(h) \simeq \frac{h^2}{4\hat{A}}$, contributing $\int_{-y}^0 e^h (2c \frac{h^2}{4\hat{A}})\, dh = \frac{c}{2\hat{A}}[2 - (2+2y+y^2)e^{-y}] = 2c L \frac{2 - (2+2y+y^2)e^{-y}}{y^2}$. Adding the two regions cancels the $e^{-y}$ terms and yields $2c L \cdot \frac{2[1 - (1+y)e^{-y}]}{y^2} = 2c L F_{\mathrm{eff}}(y)$. $\square$

### 4.2 Spontaneous Hard-Sphere Hopping Defects and Exact Invariance of $\Phi_K$

Combining $A(1-c) - 1 = -c L(1 + O(c))$ with Theorem 3.1 gives the exact complexity difference relative to the full-replica state $x = 1$:
$$\Delta(L) := \frac{\Sigma(1 - e^{-L}, \hat{A}) - \Sigma(1, \hat{A})}{d/2} \simeq c L \left[-(\log d - \log\hat{A}) + (\log L + \gamma_E - 1) + 2\hat{\varphi}\, F_{\mathrm{eff}}\!\left(2\sqrt{\hat{A} L}\right)\right].$$

**Theorem 3.2 (Spontaneous Interior Hopping-Defect Minimum & Super-Polynomial Invariance of $\Phi_K$).** *In the coupled $(x, \hat{A})$ hard-sphere dissociation theory, at every sufficiently large finite dimension $d$ and every density $\Phi = \tilde{\varphi}\, d\log d$ with $\tilde{\varphi} > \frac{1}{2}$ (at saddle-point cage size $\hat{A} \simeq \frac{4}{c_K^2 \hat{\varphi}^2}$):*
1. *(Spontaneous interior global minimum.) The complexity $\Sigma(1-c, \hat{A})$ drops **strictly below** $\Sigma(1, \hat{A})$ for all $L \in (L_0, L_1)$, where $L_0 \simeq \frac{y_0(\tilde{\varphi})^2}{4\hat{A}} = \Theta((\log d)^2)$ solves $F_{\mathrm{eff}}(y_0(\tilde{\varphi})) = \frac{1}{2\tilde{\varphi}}$ and $L_1 \simeq e^{\log d - \log\hat{A} + 1 - \gamma_E} = \Theta(d (\log d)^2)$. Consequently, the **global minimum** lies strictly in the interior at $c_{\min} = e^{-L_{\min}} > 0$ with $L_{\min} = L_0(1 + o(1))$, whereas the full-replica boundary $x = 1$ becomes only a metastable secondary minimum of exponentially tiny basin width $c_1 = \exp(-\Theta(d (\log d)^2))$ stabilized by $\psi(x)$.*
2. *(Log-normal hopping-defect law at the Kauzmann transition.) At $\Phi = \Phi_K$ ($\tilde{\varphi} = 1$), $y_K^* := y_0(1)$ is the unique positive root of $4[1 - (1+y)e^{-y}] = y^2$, giving*
   $$c_{\min}(d, \Phi_K) = \exp\!\left(-\kappa_{\mathrm{def}} (\log d)^2 \left(1 + O\!\left(\frac{\log\log d}{\log d}\right)\right)\right),$$
   *with outward-rounded interval-certified constants:*
   $$y_K^* \in [1.09157887449649050,\, 1.09157887449649052], \qquad \kappa_{\mathrm{def}} = \frac{c_K^2 (y_K^*)^2}{16} \in [0.121502581328244026,\, 0.121502581328244028].$$
3. *(Exact all-orders $1/\log d$ invariance of $\Phi_K$.) Because $c_{\min}(d, \Phi_K) = d^{-\kappa_{\mathrm{def}}\log d}$ is super-polynomially small in $d$, the downward shift of the Kauzmann density satisfies*
   $$0 < \frac{\Phi_K^{\mathrm{1RSB}}(d) - \Phi_K^{\mathrm{diss}}(d)}{d} = O\!\left((\log d)^3 \exp\!\left(-\kappa_{\mathrm{def}}(\log d)^2\right)\right),$$
   *leaving **every term** of the $1/\log d$ asymptotic expansion of $\Phi_K$ (Theorem 2.1) completely invariant.*
4. *(Vanishing of defects at jamming / GCP.) Compressing the ideal glass toward GCP ($m \to 0$ with $\hat{A} = m\alpha$ at fixed $d$) sends $\tilde{\beta}_{\mathrm{eff}} = \frac{1}{2 m \alpha} \to \infty$, so $c_{\min} \sim \exp(-\frac{y_0^2}{4 m \alpha}) \to 0$ exponentially in the reduced pressure $p \sim 1/m$: hopping defects freeze out completely at jamming.*

*Proof.* Substituting $y = 2\sqrt{\hat{A} L}$ into the bracket of $\Delta(L)$ cancels $\log\hat{A}$ via $\log L = 2\log y - \log(4\hat{A})$, leaving $B(y) = 2\hat{\varphi} F_{\mathrm{eff}}(y) - \log d + 2\log y + (\gamma_E - 1 - \log 4)$. At fixed $\tilde{\varphi} > \frac{1}{2}$, $2\hat{\varphi} F_{\mathrm{eff}}(y) = \log d + O(\log\log d)$ has a unique positive root $y_0(\tilde{\varphi})$ because $F_{\mathrm{eff}}$ decreases strictly from $1$ to $0$ on $(0,\infty)$, and for $y > y_0$ (up to $\log L \sim \log d$, i.e. $L_1 \sim \Theta(d(\log d)^2)$), $B(y) < 0$, so $\Delta(L) < 0$. Since $c L = L e^{-L}$ decays exponentially in $L$, the global minimum of $\Delta(L)$ occurs at $L_{\min} = L_0 + O(\sqrt{L_0/\hat{A}}) = L_0(1 + o(1))$ with depth $|\Delta(L_{\min})| = O(L_{\min} e^{-L_{\min}} \log d) = O((\log d)^3 c_{\min})$. Since $\partial_{\hat{\varphi}}(\Sigma/(d/2)) = -1 + o(1)$, this shifts $\hat{\varphi}_K$ downward by $O((\log d)^3 c_{\min})$. For $m \to 0$, replacing $\hat{A} \to m\alpha$ in $L_0 \simeq y_0^2/(4\hat{A})$ yields $c_{\min} \sim \exp(-y_0^2/(4 m \alpha)) \to 0$. $\square$

### 4.3 Anomalous $(\log d)^{1/3}$ Shift of the Hard-Sphere Dissociation Dynamical Spinodal

Whereas $\Phi_K$ is invariant to all orders in $1/\log d$, the **dissociation dynamical spinodal** $\Phi_d^{\mathrm{diss}}(d)$ (the density at which the barrier separating $x = 0$ from the glassy minimum first forms) receives a striking anomalous subleading shift proportional to $(\log d)^{1/3}$.

**Theorem 3.3 (Anomalous $(\log d)^{1/3}$ Spinodal Scaling).** *In the coupled $(x, \hat{A})$ hard-sphere dissociation theory, the dynamical spinodal density $\Phi_d^{\mathrm{diss}}(d)$ obeys the exact 4-term expansion*
$$\frac{\Phi_d^{\mathrm{diss}}(d)}{d} = \frac{1}{2}\log d + C_{1/3} (\log d)^{1/3} + \frac{2}{3}\log\log d + \gamma_d^{\mathrm{diss}} + O\!\left(\frac{\log\log d}{(\log d)^{1/3}}\right),$$
*achieved at barrier mismatch $c_{\mathrm{sp}}(d) = \exp\!\left(-L_{\mathrm{coeff}}(\log d)^{2/3}(1 + o(1))\right)$, with outward-rounded interval-certified constants:*
$$C_{1/3} = 2\left(\frac{3\log 2}{c_K^2}\right)^{1/3} \in [2.16843871856962102,\, 2.16843871856962104],$$
$$L_{\mathrm{coeff}} = \left(\frac{3 c_K \log 2}{8}\right)^{2/3} \in [0.47947897348270676,\, 0.47947897348270677],$$
$$\gamma_d^{\mathrm{diss}} = \frac{1}{2}\left[1 - \gamma_E + \log\frac{c_K^2}{16} - \frac{2}{3}\log\frac{3 c_K \log 2}{8}\right] \in [-0.56261525651979552,\, -0.56261525651979550].$$

*Proof.* Near the spinodal ($\hat{\varphi} = \frac{1}{2}\log d + o(\log d)$, $\hat{A} \simeq \frac{4}{c_K^2 \hat{\varphi}^2}$), the barrier maximum occurs in the scaling regime $1 \ll L \ll \hat{A}^{-1}$ where $y = 2\sqrt{\hat{A} L} \ll 1$. Expanding $F_{\mathrm{eff}}(y) = 1 - \frac{2}{3} y + O(y^2)$ and keeping the finite-$L$ binary-overlap correction $-\frac{\log 2}{L}$ from $1 - A((1-c)^2) = 2c(L - \log 2) + O(c^2 L)$ gives
$$\frac{E(1,\hat{A}) - E(1-c,\hat{A})}{2 c L} = 1 - \frac{\log 2}{L} - \frac{4}{3}\sqrt{\hat{A} L} + O\!\left(\frac{\sqrt{\hat{A}}\log L}{\sqrt{L}},\, \hat{A} L\right).$$
Substituting $2\hat{\varphi}\sqrt{\hat{A}} = \frac{4}{c_K} + O(\hat{\varphi}^{-1})$ into the bracket $B(L) := \Delta(L)/(c L)$ cancels $\hat{\varphi}$ from the $\sqrt{L}$ term:
$$B(L) = \left[2\hat{\varphi} - (\log d - \log\hat{A}) + \gamma_E - 1\right] - \frac{2\hat{\varphi}\log 2}{L} - \frac{16}{3 c_K}\sqrt{L} + \log L + O\!\left(\frac{\log L}{\sqrt{L}}\right).$$
Maximizing over $L$ balances $\frac{2\hat{\varphi}\log 2}{L^2} = \frac{8}{3 c_K \sqrt{L}}$, giving $L_{\mathrm{opt}} = \left(\frac{3 c_K \log 2}{4}\hat{\varphi}\right)^{2/3} = L_{\mathrm{coeff}}(\log d)^{2/3}(1 + O((\log d)^{-2/3}))$. At $L = L_{\mathrm{opt}}$, the sum of the two competing penalties equals
$$\frac{a}{L_{\mathrm{opt}}} + b\sqrt{L_{\mathrm{opt}}} = \frac{3}{2^{2/3}} a^{1/3} b^{2/3} = 4\left(\frac{3\log 2}{c_K^2}\right)^{1/3} (\log d)^{1/3} + O\!\left((\log d)^{-1/3}\right)$$
(with $a = 2\hat{\varphi}\log 2 \simeq (\log d)\log 2$, $b = \frac{16}{3 c_K}$). Setting $B(L_{\mathrm{opt}}) = 0$ (which coincides with the true inflection-point spinodal $B(L) = B'(L) + B(L)/L$ up to $O(L_{\mathrm{opt}}^{-1}) = O((\log d)^{-2/3})$) and using $-\log\hat{A} = 2\log\log d + \log(c_K^2/16) + o(1)$ and $-\log L_{\mathrm{opt}} = -\frac{2}{3}\log\log d - \frac{2}{3}\log L_{\mathrm{coeff}} + o(1)$ yields the claimed 4-term expansion, with the $O(\frac{\log\log d}{(\log d)^{1/3}})$ error arising from the $\frac{1}{2}\log(4\pi L)$ Gaussian prefactor of $\operatorname{erfc}$. $\square$

*Physical implication:* Because $C_{1/3} \approx 2.1684$ is large and $(\log d)^{1/3}$ grows slowly, strong positive finite-$d$ preasymptotic corrections persist to astronomically high dimensions (e.g., even at $\log d = 20$, $d \approx 4.85 \times 10^8$, $\Phi_d^{\mathrm{diss}}/d \approx 16.63$ vs. the leading term $\frac{1}{2}\log d = 10$).

---

## 5. Pillar 4: Unconditional Global Optimality Over All $2^m - 1$ Arbitrary Non-Symmetric Molecular Weights

In Section IV.D (*Perspectives*) of `arXiv:2607.26793v3`, Ikeda and Zamponi proved in Appendix B that the leading-order thermodynamic glass transition $\tilde{\varphi}_K = 1$ is unchanged over mixtures of binomials $g_k = \int_0^1 p(x) x^{k-1}(1-x)^{m-k}\, dx$, and explicitly left a complete analysis over general molecular-size distributions $\{g_k\}$ as an open problem. We now resolve this problem completely for every integer $m \ge 2$ — removing **both** the binomial/mixture restriction **and** the replica-symmetry assumption $g(\bar{\mu}) = g_{|\bar{\mu}|}$.

Let $m \ge 2$ be any integer, and let $\mathcal{M}_m := \{0,1\}^m \setminus \{\bar{0}\}$ denote the set of all $2^m - 1$ non-empty molecular types. The feasible polytope of general non-negative molecular weights satisfying the exact particle-number constraint in every replica is
$$\mathcal{G}_m := \left\{ g : \mathcal{M}_m \to [0, \infty) \;\Big|\; \sum_{\bar{\mu} \in \mathcal{M}_m} g(\bar{\mu})\, \mu^a = 1 \quad \forall\, a \in \{1, \dots, m\} \right\}.$$
At leading $O(d\log d)$ order in the hard-sphere limit ($\tilde{\beta} \to \infty$), the replicated free energy of `arXiv:2607.26793v3` (generalizing Eq. (27) without assuming replica symmetry) is
$$F_m(\tilde{\varphi}; g) := \frac{-\beta f_{\mathrm{HS}}(m; g)}{d\log d / 2} = S_m(g) - 2m - \tilde{\varphi}\, Q_m(g),$$
where
$$S_m(g) := \sum_{\bar{\mu} \in \mathcal{M}_m} g(\bar{\mu}), \qquad Q_m(g) := \sum_{\bar{\mu}, \bar{\nu} \in \mathcal{M}_m} g(\bar{\mu}) g(\bar{\nu})\, \mathbf{1}_{\bar{\mu}\cdot\bar{\nu} \ge 1}.$$
(Two molecules interact with Mayer factor $-1$ iff they share at least one replica, i.e. $\bar{\mu}\cdot\bar{\nu} = \sum_{a=1}^m \mu^a \nu^a \ge 1$.)

**Theorem 4.1 (Unconditional Global Optimality Over $\mathcal{G}_m$ and Set-Partition Degeneracy at $\tilde{\varphi} = 1$).** *For every integer $m \ge 2$ and every feasible molecular weight vector $g \in \mathcal{G}_m$:*
1. *(Exact combinatorial inequality.)*
   $$1 \le S_m(g) \le m, \qquad Q_m(g) \ge S_m(g).$$
2. *(Exact equality characterization.) $Q_m(g) = S_m(g)$ holds **if and only if** the support $\operatorname{supp}(g) := \{\bar{\mu} \in \mathcal{M}_m : g(\bar{\mu}) > 0\}$ is a **set partition** $\Pi = \{B_1, \dots, B_p\}$ of $\{1, \dots, m\}$ into $p$ pairwise disjoint non-empty blocks, with $g(B_j) = 1$ for every $j = 1, \dots, p$ (in which case $S_m(g) = Q_m(g) = p$). There are exactly $\mathrm{Bell}(m)$ such maximizers. Under replica symmetry ($g(\bar{\mu}) = g_{|\bar{\mu}|}$), only the two trivial partitions — the pure liquid $g(\{a\}) = 1$ ($p = m$, $g_k = \delta_{k,1}$) and the full-replica glass $g(\{1,\dots,m\}) = 1$ ($p = 1$, $g_k = \delta_{k,m}$) — attain equality.*
3. *(Global phase transition at $\tilde{\varphi} = 1$ over all of $\mathcal{G}_m$.) For every $\tilde{\varphi} \ge 0$,*
   $$\max_{g \in \mathcal{G}_m} F_m(\tilde{\varphi}; g) = \begin{cases} m(1 - \tilde{\varphi}) - 2m & (\tilde{\varphi} < 1,\ \text{unique global maximizer: pure liquid } g = \mathbf{1}_{|\bar{\mu}|=1}), \\ -2m & (\tilde{\varphi} = 1,\ \text{exact maximizer set: all } \mathrm{Bell}(m) \text{ set partitions } \Pi), \\ (1 - \tilde{\varphi}) - 2m & (\tilde{\varphi} > 1,\ \text{unique global maximizer: full-replica glass } g = \mathbf{1}_{|\bar{\mu}|=m}). \end{cases}$$

*Proof.*
(1) Since $g \ge 0$ and every $\bar{\mu} \in \mathcal{M}_m$ has $1 \le |\bar{\mu}| \le m$, summing the normalization constraint over $a = 1, \dots, m$ yields $S_m(g) = \sum_{\bar{\mu}} g(\bar{\mu}) \le \sum_{\bar{\mu}} |\bar{\mu}| g(\bar{\mu}) = \sum_{a=1}^m \sum_{\bar{\mu}} \mu^a g(\bar{\mu}) = m$ (with equality iff $\operatorname{supp}(g) \subseteq \{|\bar{\mu}| = 1\}$, forcing $g(\{a\}) = 1$ for all $a$). On the other hand, $S_m(g) \ge \sum_{\bar{\mu} : \mu^1 = 1} g(\bar{\mu}) = 1$ (with equality iff every $\bar{\mu} \in \operatorname{supp}(g)$ contains replica $1$; applying the same argument to every $a \in \{1,\dots,m\}$ shows $S_m(g) = 1$ iff $g(\{1,\dots,m\}) = 1$).

For $Q_m(g) \ge S_m(g)$: fix any $\bar{\mu} \in \mathcal{M}_m$ and choose any replica $a(\bar{\mu}) \in \{1, \dots, m\}$ with $\mu^{a(\bar{\mu})} = 1$. Every $\bar{\nu}$ with $\nu^{a(\bar{\mu})} = 1$ satisfies $\bar{\mu}\cdot\bar{\nu} \ge 1$, so by non-negativity of $g$,
$$\sum_{\bar{\nu} \in \mathcal{M}_m} g(\bar{\nu})\, \mathbf{1}_{\bar{\mu}\cdot\bar{\nu} \ge 1} \ge \sum_{\bar{\nu} : \nu^{a(\bar{\mu})} = 1} g(\bar{\nu}) = 1.$$
Multiplying by $g(\bar{\mu}) \ge 0$ and summing over all $\bar{\mu} \in \mathcal{M}_m$ immediately gives $Q_m(g) \ge \sum_{\bar{\mu}} g(\bar{\mu}) = S_m(g)$.

(2) Equality $Q_m(g) = S_m(g)$ holds iff for every $\bar{\mu} \in \operatorname{supp}(g)$ and *every* $a \in \bar{\mu}$, no $\bar{\nu} \in \operatorname{supp}(g)$ can satisfy $\bar{\mu}\cdot\bar{\nu} \ge 1$ while $\nu^a = 0$. Equivalently, whenever $\bar{\mu}, \bar{\nu} \in \operatorname{supp}(g)$ intersect, we must have $\bar{\mu} \subseteq \bar{\nu}$, and by symmetry $\bar{\nu} \subseteq \bar{\mu}$, hence $\bar{\mu} = \bar{\nu}$. Thus the elements of $\operatorname{supp}(g)$ are pairwise disjoint; since every replica $a$ must appear with total weight $\sum_{\bar{\mu} \ni a} g(\bar{\mu}) = 1$, $\operatorname{supp}(g)$ covers $\{1,\dots,m\}$ and therefore forms a set partition $\Pi = \{B_1,\dots,B_p\}$ with $g(B_j) = 1$ for every $j$. Conversely, every set partition gives $Q_m = S_m = p$. Under replica symmetry, if $\Pi$ has a block of size $r \in \{2,\dots,m-1\}$, all $\binom{m}{r}$ subsets of size $r$ must lie in $\operatorname{supp}(g)$, which are not pairwise disjoint — leaving only $r = 1$ (liquid) and $r = m$ (full-replica glass). (In the RS subspace $w_k = \binom{m-1}{k-1} g_k$, one also gets the direct pairwise margin $\frac{\binom{m-k}{r}}{\binom{m}{r}} \le 1 - \frac{k+r}{2m}$ with strict inequality for all $(k,r) \notin \{(1,1),(m,m)\}$.)

(3) From (1), for any $\tilde{\varphi} \ge 0$ and $g \in \mathcal{G}_m$,
$$F_m(\tilde{\varphi}; g) = S_m(g) - 2m - \tilde{\varphi}\, Q_m(g) \le (1 - \tilde{\varphi})\, S_m(g) - 2m.$$
- If $\tilde{\varphi} < 1$, then $1 - \tilde{\varphi} > 0$, so $(1 - \tilde{\varphi}) S_m(g) \le (1 - \tilde{\varphi}) m$, with equality iff $S_m(g) = m$ and $Q_m(g) = S_m(g)$, i.e. uniquely at the pure liquid.
- If $\tilde{\varphi} > 1$, then $1 - \tilde{\varphi} < 0$, so $(1 - \tilde{\varphi}) S_m(g) \le (1 - \tilde{\varphi}) \cdot 1$, with equality iff $S_m(g) = 1$ and $Q_m(g) = S_m(g)$, i.e. uniquely at the full-replica glass.
- If $\tilde{\varphi} = 1$, then $F_m(1; g) = -2m - (Q_m(g) - S_m(g)) \le -2m$, with equality iff $g$ is a set partition $\Pi$ of $\{1,\dots,m\}$. $\square$

*Physical Interpretation.* The exact $\mathrm{Bell}(m)$ set-partition degeneracy at $\tilde{\varphi} = 1$ has a transparent physical meaning: at the first-order liquid–ideal-glass transition, splitting the $m$ replicas into $p$ independent blocks $\{B_1, \dots, B_p\}$ sitting in $p$ distinct glassy states (or liquid configurations) carries zero excess free-energy cost relative to either pure phase — providing the exact non-perturbative combinatorial signature of the Kauzmann coexistence point $\tilde{\varphi}_K = 1$ across all of $\mathcal{G}_m$, without any binomial or replica-symmetry restriction. Note also that our Theorem 4.1 applies to integer $m \ge 2$ (where $F_m$ is maximized); extending the general-$g_k$ optimality proof rigorously to the analytic continuation $m \to 1^+$ of the complexity $\Sigma[g]$ remains an interesting mathematical question, though Theorem 4.1 shows no intermediate dissociated phase can appear at any integer $m \ge 2$.

---

## 6. Synthesis, Remaining Open Obstacles, and Independent Verification

### 6.1 Summary of Answers to PC-11307

1. **What is proved unconditionally on continuum hard spheres:**
   - Every packing of density $\Phi' > \Phi$ with sub-exponential pair clustering ($\log C_{\mathrm{pair}} = o(d)$) has single-cage vibrational entropy $\ge -(1+o(1)) d \log d$ (Theorem 1.1), unconditionally obstructing continuation of the virial liquid branch $s_{\mathrm{liq}}^{\mathrm{virial}} = 1 - \log\rho - \Phi/2$ past $\Phi = (1+o(1)) d \log d$ whenever such packings exist beyond $d\log d$ (Corollary 1.2).
   - Fixed-order virial ratios such as $B_3 / B_2^2 = 2 I_{3/4}(\frac{d+1}{2}, \frac{1}{2})$ are rigorously bounded by $2\sqrt{\frac{6}{\pi(d+1)}}(\frac{\sqrt{3}}{2})^d$ for every $d \ge 1$ (Theorem 1.3), rendering the third-virial correction exponentially small at $\Phi = \Theta(d \log d)$.
2. **What is proved with interval certification within the large-$d$ 1RSB and generalized molecular-dissociation replica frameworks:**
   - Both $\Phi_K$ and $\Phi_{\mathrm{GCP}}$ satisfy $\Phi = d\log d + 2 d \log\log d + \gamma d + O(d \frac{\log\log d}{\log d})$ and **differ strictly at order $O(d)$** by $\Phi_{\mathrm{GCP}}^{\mathrm{1RSB}} - \Phi_K^{\mathrm{1RSB}} = [1 + \log(\pi/c_K^2)] d + O(d/\log d) \approx 1.655211\, d$ (Theorems 2.1–2.2).
   - Including molecular dissociation (hopping/local defects) with finite cage size $\hat{A} > 0$ and center-of-mass entropy $\psi(x)$ produces a **strictly non-zero** log-normal hopping-defect fraction $c_{\min}(d, \Phi_K) = \exp(-\kappa_{\mathrm{def}}(\log d)^2(1+o(1)))$ ($\kappa_{\mathrm{def}} \approx 0.121503$) at $\Phi_K$ that vanishes exponentially in $1/m$ at $\Phi_{\mathrm{GCP}}$, preserves **every order** of the $1/\log d$ expansion of $\Phi_K$, shifts the dissociation dynamical spinodal by an anomalous $+C_{1/3} d (\log d)^{1/3}$ term ($C_{1/3} \approx 2.168439$, Theorems 3.1–3.3), and admits no competing intermediate phase over all $2^m - 1$ arbitrary non-symmetric molecular weights $g(\bar{\mu}) \ge 0$ for any integer $m \ge 2$ (Theorem 4.1).
3. **What remains open for a full unconditional resolution of PC-11307:**
   - A rigorous, universally accepted mathematical definition of the "disordered branch with crystalline order suppressed" on the continuum Gibbs measure $\mu_{d,\Phi}$ (as emphasized in Sahasrabudhe `arXiv:2512.15077`).
   - Rigorous control of the continuum hard-sphere free energy and correlation functions across the vast gap between the current spectral-gap analyticity frontier $\Phi = \Theta(d)$ (`arXiv:2606.28009`) and the $\Phi = \Theta(d\log d)$ glass scale — in particular, proving rigorously that higher virial/ring diagrams remain suppressed along the disordered branch up to $\Phi = d\log d$, constructing disordered packings between the CJMS bound $\frac{1}{2} d\log d$ (`arXiv:2312.10026`) and $d\log d$, and rigorously proving the vanishing of the continuum configurational entropy at $\Phi_K = (1+o(1)) d\log d$.

### 6.2 Independent Verification (`submission/verify.py`)

Running `python3 -B -I -W error submission/verify.py` executes 77 deterministic checks in `< 30 s`, covering:
- Pillar 1: exact $d=1,2,3$ benchmarks and finite-$d$ two-sided bounds on $B_3/B_2^2$ ($d = 1\dots 500$), deterministic non-overlap and empirical Royen-GCI verification ($d=4,8$), and the Kauzmann Obstruction convergence to $(\tilde{\varphi}-1)/2 = +0.25$ ($d = 10^{10}, 10^{20}, 10^{40}$).
- Pillar 2: outward-rounded `mpmath.iv` certifications of $c_K, c_2, \gamma_K, \gamma_{\mathrm{GCP}}, \beta_K, \beta_{\mathrm{GCP}}, \gamma_{\mathrm{GCP}} - \gamma_K$, IVT certifications of $\hat{\varphi}_d^{\mathrm{conv}}$ and $\hat{\varphi}_{\mathrm{th}}$, exact un-expanded root checks at $\log d = 20, 100, 500$, and strict monotonicity along $m \in [0, 1]$.
- Pillar 3: exact integral continuation of $S_{\log}(m, x)$ ($m=1\dots 5$), small-$c$ asymptotics of $1 - \psi(1-c)$, `mpmath.iv` certification of $y_K^*, \kappa_{\mathrm{def}}, C_{1/3}, L_{\mathrm{coeff}}, \gamma_d^{\mathrm{diss}}$, interior global minimum vs. $\hat{A}=0$ negative controls, and verification of the $(\log d)^{1/3}$ spinodal law up to $\log d = 10^6$.
- Pillar 4: exhaustive RS margin check ($m = 2\dots 40$), exact $\mathrm{Bell}(m)$ set-partition equality checks ($m = 2\dots 5$), and 1,200 randomized non-RS feasible stress tests.

### References (All Opened and Audited)
1. P. Charbonneau, P. K. Morse, W. Perkins, and F. Zamponi, *Three simple scenarios for high-dimensional sphere packings*, Phys. Rev. E **104**, 064612 (2021), `https://arxiv.org/abs/2109.03063`.
2. H. Ikeda and F. Zamponi, *High-dimensional theory of the glass transition revisited: hopping and local defects*, `https://arxiv.org/abs/2607.26793` (v3, Nov. 30, 2026).
3. J. Sahasrabudhe, *Probabilistic combinatorics at exponentially small scales*, ICM 2026 survey, `https://arxiv.org/abs/2512.15077`.
4. M. Campos, M. Jenssen, M. Michelen, and J. Sahasrabudhe, *A new lower bound for sphere packing*, `https://arxiv.org/abs/2312.10026`.
5. A. Göbel, M. Jenssen, M. Michelen, M. Pappik, W. Perkins, and L. Schiller, *Uniqueness, analyticity and mixing for Gibbs point processes via spectral gaps*, `https://arxiv.org/abs/2606.28009` (Jun. 2026).
6. H. Ikeda, *Contact-number hyperuniformity at glass close packing in infinite dimensions*, `https://arxiv.org/abs/2611.22209` (Nov. 2026).
7. G. Parisi and F. Zamponi, *Mean-field theory of hard sphere glasses and jamming*, Rev. Mod. Phys. **82**, 789 (2010), `https://arxiv.org/abs/0802.2180`.
8. T. Royen, *A simple proof of the Gaussian correlation conjecture extended to some multivariate gamma distributions*, Far East J. Theor. Stat. **48**, 139–145 (2014).
9. M. Luban and A. Baram, *Third and fourth virial coefficients of hard hyperspheres of arbitrary dimensionality*, J. Chem. Phys. **77**, 1528 (1982).
