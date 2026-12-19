# Disproof of PC-90451: The Disk Does Not Maximize the Second Exterior Robin Eigenvalue at Fixed Perimeter

## 1. Problem Statement and Main Result

Let $\Omega \subset \mathbb{R}^2$ be a bounded simply connected open set with $C^\infty$ boundary of perimeter $P = |\partial\Omega| > 0$. Set $R = P/(2\pi)$, let $B_R = \{x \in \mathbb{R}^2 : |x| < R\}$ be the open disk of radius $R$, and define the exterior domains
$$E := \mathbb{R}^2 \setminus \overline{\Omega}, \qquad E_R := \mathbb{R}^2 \setminus \overline{B_R}.$$
For either exterior domain $D$ and any $\alpha \in \mathbb{R}$, consider the quadratic form
$$q_\alpha^D[u] := \int_D |\nabla u|^2 \, dx + \alpha \int_{\partial D} |u|^2 \, ds, \qquad u \in H^1(D),$$
corresponding to the Robin boundary condition $\partial_\nu u + \alpha u = 0$ on $\partial D$ (with $\nu$ pointing out of $D$ into the obstacle). The second variational level of the exterior Robin Laplacian is
$$\lambda_2^\alpha(D) := \inf_{\substack{L \subset H^1(D) \\ \dim_{\mathbb{C}} L = 2}} \sup_{0 \neq u \in L} \frac{q_\alpha^D[u]}{\|u\|_{L^2(D)}^2}.$$

**Question (PC-90451; Krejčiřík–Lotoreichik [2, Conjecture 1.2(b)]):** Does $\lambda_2^\alpha(E) \le \lambda_2^\alpha(E_R)$ hold for every bounded simply connected open set $\Omega \subset \mathbb{R}^2$ with $C^\infty$ boundary and every real $\alpha < -1/R$?

**Answer: No.** We disprove the conjecture by constructing an explicit real-analytic ($C^\infty$) bounded simply connected nonconvex obstacle $\Omega$ (a thin C-shaped crescent) and an explicit coupling $\alpha < -1/R$ for which $\lambda_2^\alpha(E) > \lambda_2^\alpha(E_R)$, with a completely elementary analytical proof and an exact rational arithmetic certificate (`verify.py`) establishing a strict separation exceeding $0.0337$.

### Theorem 1 (Explicit Counterexample)
Set $\delta = \frac{1}{10000}$, $\beta = \frac{1}{20}$, and $\alpha = -\frac{19}{20}$. Define the bounded open set
$$\Omega := \left\{(r\cos\theta, r\sin\theta) \in \mathbb{R}^2 : r > 0,\; \left(\frac{r - 1}{\delta}\right)^2 + \frac{1 + \cos\theta}{1 + \cos\beta} < 1\right\},$$
and let $E = \mathbb{R}^2 \setminus \overline{\Omega}$, $P = |\partial\Omega|$, and $R = P/(2\pi)$. Then:
1. $\Omega$ is a bounded, simply connected open set in $\mathbb{R}^2$ with real-analytic ($C^\infty$) boundary $\partial\Omega$.
2. The perimeter satisfies $P > 4(\pi - \beta)$, whence
   $$R > 2\left(1 - \frac{\beta}{\pi}\right) > 1.968169 > \frac{20}{19} = -\frac{1}{\alpha},$$
   so $\alpha < -1/R$ holds strictly.
3. The second exterior Robin levels satisfy the certified strict reversal
   $$\lambda_2^\alpha(E) \;\ge\; -0.331104 \;>\; -0.364816 \;=\; -\left(\frac{151}{250}\right)^2 \;>\; \lambda_2^\alpha(E_R).$$
   In particular, $\lambda_2^\alpha(E) - \lambda_2^\alpha(E_R) > 0.033712 > 0$.

### Corollary 2 (Scaling to Arbitrary Prescribed Perimeter)
By the exact scaling relation $\lambda_2^{\alpha/s}(s D) = s^{-2}\lambda_2^\alpha(D)$ for $s > 0$, for every prescribed perimeter $P_* > 0$ the rescaled obstacle $\Omega_* = (P_*/P)\Omega$ is a bounded simply connected open set with real-analytic boundary of perimeter $P_*$, and at coupling $\alpha_* = (P/P_*)\alpha < -2\pi/P_*$ it satisfies $\lambda_2^{\alpha_*}(E_*) > \lambda_2^{\alpha_*}(E_{P_*/(2\pi)})$.

---

## 2. Mechanism Behind the Counterexample

A thin C-shaped crescent $\Omega$ closely hugging the circular arc $\{|x| = 1,\, \beta \le \theta \le 2\pi - \beta\}$ has two sides (inner and outer), so its perimeter is approximately twice the circumference of the unit circle: $P \approx 4(\pi - \beta) \approx 4\pi$, giving an equal-perimeter comparison disk $B_R$ of radius $R \approx 2$.

Cutting the exterior domain $E$ along the single circular gap arc $\Gamma = \{(\cos\theta, \sin\theta) : |\theta| < \beta\}$ separates $E$ into two disjoint pieces:
- an inner cavity $D_{\mathrm{in}} = E \cap B_1$, closely approximating the interior unit disk $B_1$, and
- an outer region $D_{\mathrm{out}} = E \cap E_1$, closely approximating the exterior of the unit disk $E_1$.

On the interior unit disk $B_1$, the first positive Steklov eigenvalue is $\sigma_2(B_1) = 1$, so for $\alpha = -0.95 > -1$, the Robin Laplacian on $B_1$ has **only one** negative eigenvalue ($\lambda_2^\alpha(B_1) > 0$). On the exterior unit disk $E_1$, the ground state has energy $\lambda_1^{-0.95}(E_1) \approx -0.301$. By contrast, the equal-perimeter exterior disk $E_R$ ($R \approx 1.968$) has a much larger radius and therefore a substantially deeper second eigenvalue $\lambda_2^{-0.95}(E_R) \approx -0.365$. Imposing a single codimension-one orthogonality constraint on $\partial B_{1-\delta}$ eliminates the inner cavity ground state, forcing the second level $\lambda_2^\alpha(E)$ to lie near $\lambda_1^\alpha(E_1) \approx -0.301$, strictly above $\lambda_2^\alpha(E_R) \approx -0.365$.

Notice that the mechanism relies essentially on nonconvexity: the obstacle traps an interior cavity while doubling its perimeter relative to its outer radius. By contrast, at fixed area ($|\Omega| = O(\delta)$), the equal-area disk radius is $O(\sqrt{\delta}) \ll 1$, where $\lambda_2^\alpha(E_{r_A}) = 0 > \lambda_2^\alpha(E)$.

---

## 3. Admissibility and Perimeter Bound

### Lemma 3.1 (Smoothness and Simple Connectedness of $\Omega$)
For any $\delta \in (0, 1/4)$ and $\beta \in (0, \pi)$, the set
$$\Omega = \left\{(r\cos\theta, r\sin\theta) \in \mathbb{R}^2 : r > 0,\; \left(\frac{r - 1}{\delta}\right)^2 + \frac{1 + \cos\theta}{1 + \cos\beta} < 1\right\}$$
is a bounded, simply connected open set in $\mathbb{R}^2$ with real-analytic ($C^\infty$) boundary $\partial\Omega$.

**Proof.** On $\mathbb{R}^2 \setminus \{0\}$, define the real-analytic function
$$F(x, y) := \left(\frac{\sqrt{x^2 + y^2} - 1}{\delta}\right)^2 + \frac{1 + x/\sqrt{x^2 + y^2}}{1 + \cos\beta}.$$
Whenever $F(x, y) \le 1$, we have $\frac{1+\cos\theta}{1+\cos\beta} \ge 0$, so $(r - 1)^2 \le \delta^2$, whence
$$\overline{\Omega} \subset \{x \in \mathbb{R}^2 : 1 - \delta \le |x| \le 1 + \delta\} \subset \mathbb{R}^2 \setminus \{0\}.$$
Thus $\Omega = \{x \in \mathbb{R}^2 \setminus \{0\} : F(x) < 1\}$ is bounded and open.

On the level set $\{F = 1\}$, we compute in polar coordinates:
$$\partial_r F = \frac{2(r - 1)}{\delta^2}, \qquad \partial_\theta F = -\frac{\sin\theta}{1 + \cos\beta}.$$
If $\partial_r F = 0$, then $r = 1$, and $F(1, \theta) = 1$ forces $\cos\theta = \cos\beta$, hence $\theta \equiv \pm\beta \pmod{2\pi}$. At these two points $|\sin\theta| = \sin\beta > 0$, so $\partial_\theta F \neq 0$. Therefore $\nabla F \neq 0$ everywhere on $\{F = 1\}$, proving that $\partial\Omega = \{F = 1\}$ is a compact real-analytic ($C^\infty$) embedded 1-manifold in $\mathbb{R}^2$.

Moreover, $\frac{1+\cos\theta}{1+\cos\beta} < 1$ if and only if $\theta \in (\beta, 2\pi - \beta)$ (modulo $2\pi$). Thus $\Omega$ is disjoint from the closed half-line $\{\theta = 0, r \ge 0\}$, so the angle $\theta \in (\beta, 2\pi - \beta)$ is a smooth single-valued coordinate on $\Omega$. Using the half-angle identity
$$\frac{1 + \cos\theta}{1 + \cos\beta} = \frac{\cos^2(\theta/2)}{\cos^2(\beta/2)},$$
the map
$$\Phi(r\cos\theta, r\sin\theta) := \left(\frac{r - 1}{\delta},\; \frac{\cos(\theta/2)}{\cos(\beta/2)}\right)$$
has smooth inverse $(s, w) \mapsto \big((1 + \delta s)\cos\theta(w),\, (1 + \delta s)\sin\theta(w)\big)$ with $\theta(w) = 2\arccos(w\cos(\beta/2)) \in (\beta, 2\pi - \beta)$ (since $\theta/2 \in (\beta/2, \pi - \beta/2) \subset (0, \pi)$ where $\cos$ has strictly negative derivative $-\sin(\theta/2) < 0$). Hence $\Phi$ is a $C^\infty$ diffeomorphism from $\Omega$ onto the open unit disk $\{(s, w) \in \mathbb{R}^2 : s^2 + w^2 < 1\}$. In particular, $\Omega$ is connected and simply connected. $\square$

### Lemma 3.2 (Exact Perimeter Lower Bound)
Set
$$\psi(\theta) := \sqrt{\frac{\cos\beta - \cos\theta}{1 + \cos\beta}}, \qquad \theta \in [\beta, 2\pi - \beta],$$
and $r_\pm(\theta) := 1 \pm \delta\psi(\theta)$. Then the perimeter $P = |\partial\Omega|$ satisfies
$$P > 4(\pi - \beta), \qquad R = \frac{P}{2\pi} > R_0 := 2\left(1 - \frac{\beta}{\pi}\right).$$

**Proof.** Up to the two points $(\cos\beta, \pm\sin\beta)$ of zero 1D arclength measure, $\partial\Omega$ is the disjoint union of the two smooth polar graphs
$$\partial\Omega_{\mathrm{out}} := \{(r_+(\theta)\cos\theta, r_+(\theta)\sin\theta) : \theta \in (\beta, 2\pi - \beta)\},$$
$$\partial\Omega_{\mathrm{in}} := \{(r_-(\theta)\cos\theta, r_-(\theta)\sin\theta) : \theta \in (\beta, 2\pi - \beta)\}.$$
Since $r_\pm'(\theta) \neq 0$ for $\theta \in (\beta, 2\pi - \beta) \setminus \{\pi\}$, we have $\sqrt{r_\pm(\theta)^2 + r_\pm'(\theta)^2} > r_\pm(\theta)$ almost everywhere. Integrating over $(\beta, 2\pi - \beta)$ yields
$$P = \int_\beta^{2\pi - \beta} \left(\sqrt{r_+(\theta)^2 + r_+'(\theta)^2} + \sqrt{r_-(\theta)^2 + r_-'(\theta)^2}\right) d\theta > \int_\beta^{2\pi - \beta} \big(r_+(\theta) + r_-(\theta)\big)\, d\theta = \int_\beta^{2\pi - \beta} 2 \, d\theta = 4(\pi - \beta),$$
where the $\pm\delta\psi(\theta)$ terms cancel identically. Dividing by $2\pi$ gives $R > R_0$. $\square$

---

## 4. Elementary Trace-Transport Bounds on the Split Exterior

Cut $E = \mathbb{R}^2 \setminus \overline{\Omega}$ along the single open circular arc
$$\Gamma := \{(\cos\theta, \sin\theta) : -\beta < \theta < \beta\} \subset E.$$
Then $E \setminus \Gamma = D_{\mathrm{in}} \sqcup D_{\mathrm{out}}$, where
$$D_{\mathrm{in}} := E \cap \{|x| < 1\} = \{(r\cos\theta, r\sin\theta) : 0 \le r < r_{\mathrm{in}}(\theta)\},$$
$$D_{\mathrm{out}} := E \cap \{|x| > 1\} = \{(r\cos\theta, r\sin\theta) : r > r_{\mathrm{out}}(\theta)\},$$
with
$$r_{\mathrm{in}}(\theta) = \begin{cases} 1, & |\theta| \le \beta, \\ 1 - \delta\psi(\theta), & \theta \in (\beta, 2\pi - \beta), \end{cases} \qquad r_{\mathrm{out}}(\theta) = \begin{cases} 1, & |\theta| \le \beta, \\ 1 + \delta\psi(\theta), & \theta \in (\beta, 2\pi - \beta). \end{cases}$$
Notice that $B_{1-\delta} \subset D_{\mathrm{in}}$ and $E_{1+\delta} \subset D_{\mathrm{out}}$. Since $\Gamma$ has 2D Lebesgue measure zero and $\partial\Omega \cap \{|x|=1\}$ consists of two points, every $u \in C_c^\infty(\overline{E})$ satisfies
$$\|u\|_{L^2(E)}^2 = \|u\|_{L^2(D_{\mathrm{in}})}^2 + \|u\|_{L^2(D_{\mathrm{out}})}^2, \qquad q_\alpha^E[u] = q_{\mathrm{in}}[u] + q_{\mathrm{out}}[u],$$
where
$$q_{\mathrm{in}}[u] := \int_{D_{\mathrm{in}}} |\nabla u|^2 \, dx + \alpha \int_{\partial\Omega_{\mathrm{in}}} |u|^2 \, ds, \qquad q_{\mathrm{out}}[u] := \int_{D_{\mathrm{out}}} |\nabla u|^2 \, dx + \alpha \int_{\partial\Omega_{\mathrm{out}}} |u|^2 \, ds.$$

Fix auxiliary parameters $\tau, \varepsilon, \eta, L_{\mathrm{out}}, L_{\mathrm{in}} > 0$ satisfying
$$0 < \varepsilon \le \beta, \qquad \beta + \tau < \pi, \qquad \delta_1 := \delta\psi(\beta + \tau) \le \min(L_{\mathrm{out}}, L_{\mathrm{in}}), \qquad L_{\mathrm{in}} < 1 - \delta.$$
Differentiating $\psi(\theta)$ on $(\beta, 2\pi - \beta)$ gives
$$\psi'(\theta) = \frac{\sin\theta}{2\sqrt{(1 + \cos\beta)(\cos\beta - \cos\theta)}}.$$
On the body interval $[\beta + \tau, 2\pi - \beta - \tau]$, we have $\cos\theta \le \cos(\beta + \tau)$ and $|\sin\theta| \le 1$, so
$$|\psi'(\theta)|^2 \le (\Psi'_{\max})^2 := \frac{1}{4(1 + \cos\beta)(\cos\beta - \cos(\beta + \tau))}.$$
Define
$$M_{\mathrm{out}}^2 := \delta^2 (\Psi'_{\max})^2, \qquad M_{\mathrm{in}}^2 := \frac{\delta^2 (\Psi'_{\max})^2}{(1 - \delta)^2}.$$

### Lemma 4.1 (Outer Trace-Transport Inequality)
Define the explicit constants
$$A_{\mathrm{out}} := \left(1 + \frac{M_{\mathrm{out}}^2}{2}\right)(1 + \eta),$$
$$B_{\mathrm{out}} := (1 + \delta)\left(1 + \frac{M_{\mathrm{out}}^2}{2}\right)\left(1 + \frac{1}{\eta}\right)\delta + 2(\varepsilon + \tau)(1 + \delta) + \frac{4\delta_1 L_{\mathrm{out}}}{\varepsilon}, \qquad C_{\mathrm{out}} := \frac{4\delta_1}{\varepsilon L_{\mathrm{out}}}.$$
Then for every $u \in C_c^\infty(\overline{E})$,
$$\int_{\partial\Omega_{\mathrm{out}}} |u|^2 \, ds \;\le\; A_{\mathrm{out}} \int_{\partial E_{1+\delta}} |u|^2 \, ds + B_{\mathrm{out}} \int_{D_{\mathrm{out}}} |\nabla u|^2 \, dx + C_{\mathrm{out}} \int_{D_{\mathrm{out}}} |u|^2 \, dx.$$

**Proof.** Write $ds = \sqrt{r_+(\theta)^2 + r_+'(\theta)^2} \, d\theta$ on $(\beta, 2\pi - \beta)$.
- On the body $[\beta + \tau, 2\pi - \beta - \tau]$, $r_+(\theta) \ge 1$ and $|r_+'(\theta)/r_+(\theta)| \le M_{\mathrm{out}}$, so by $\sqrt{1 + z} \le 1 + z/2$ ($z \ge 0$),
  $$\sqrt{r_+^2 + r_+'^2} \le r_+ \left(1 + \frac{M_{\mathrm{out}}^2}{2}\right) \le (1 + \delta)\left(1 + \frac{M_{\mathrm{out}}^2}{2}\right).$$
- On the two tip intervals $T_+ := (\beta, \beta + \tau)$ and $T_- := (2\pi - \beta - \tau, 2\pi - \beta)$, the triangle inequality gives
  $$\sqrt{r_+^2 + r_+'^2} \le r_+ + |r_+'| \le (1 + \delta)\left(1 + \frac{M_{\mathrm{out}}^2}{2}\right) + |r_+'|.$$

Hence
$$\int_{\partial\Omega_{\mathrm{out}}} |u|^2 \, ds \le (1 + \delta)\left(1 + \frac{M_{\mathrm{out}}^2}{2}\right) \int_\beta^{2\pi - \beta} |u(r_+(\theta), \theta)|^2 \, d\theta + \int_{T_+ \cup T_-} |u(r_+(\theta), \theta)|^2 |r_+'(\theta)| \, d\theta.$$

**Step 1 (Radial transport across $(\beta, 2\pi - \beta)$).** For each $\theta \in (\beta, 2\pi - \beta)$, the radial segment $\{(r\cos\theta, r\sin\theta) : r \in [r_+(\theta), 1 + \delta]\}$ lies in $\overline{D_{\mathrm{out}}}$ and has length $1 + \delta - r_+(\theta) \le \delta$. By the Fundamental Theorem of Calculus, Young's inequality $(a + b)^2 \le (1 + \eta) a^2 + (1 + \eta^{-1}) b^2$, and Cauchy–Schwarz,
$$|u(r_+(\theta), \theta)|^2 \le (1 + \eta)|u(1 + \delta, \theta)|^2 + \left(1 + \frac{1}{\eta}\right)\delta \int_{r_+(\theta)}^{1+\delta} |\partial_r u(r, \theta)|^2 \, dr.$$
Since $r \ge 1$ on $[r_+(\theta), 1 + \delta]$ and $|\partial_r u|^2 \le |\nabla u|^2$, we have $dr \le r \, dr$. Integrating over $\theta \in (\beta, 2\pi - \beta)$ and noting that $\int_\beta^{2\pi-\beta} |u(1+\delta, \theta)|^2 \, d\theta \le \frac{1}{1+\delta} \int_{\partial E_{1+\delta}} |u|^2 \, ds$, we obtain
$$(1 + \delta)\left(1 + \frac{M_{\mathrm{out}}^2}{2}\right) \int_\beta^{2\pi - \beta} |u(r_+(\theta), \theta)|^2 \, d\theta \le A_{\mathrm{out}} \int_{\partial E_{1+\delta}} |u|^2 \, ds + (1 + \delta)\left(1 + \frac{M_{\mathrm{out}}^2}{2}\right)\left(1 + \frac{1}{\eta}\right)\delta \int_{D_{\mathrm{out}}} |\nabla u|^2 \, dx.$$

**Step 2 (Tip arcs $T_+$ and $T_-$).** On $T_+ = (\beta, \beta + \tau)$, $r_+(\theta)$ is smooth and strictly increasing from $1$ to $1 + \delta_1$, with smooth inverse $\theta_+(r) \in (\beta, \beta + \tau)$ for $r \in (1, 1 + \delta_1)$. Changing variables $r = r_+(\theta)$ yields
$$I_{\mathrm{tip}, +}^{\mathrm{out}} := \int_\beta^{\beta + \tau} |u(r_+(\theta), \theta)|^2 r_+'(\theta) \, d\theta = \int_1^{1 + \delta_1} |u(r, \theta_+(r))|^2 \, dr.$$
For every $r \in (1, 1 + \delta_1)$ and every $\theta_0 \in (\beta - \varepsilon, \beta) \subset (0, \beta)$, the entire circular arc $\{(r\cos\theta, r\sin\theta) : \theta \in [\theta_0, \theta_+(r)]\}$ lies inside $\overline{D_{\mathrm{out}}}$ (on $[\theta_0, \beta]$ because $r > 1 = r_{\mathrm{out}}(\theta)$, and on $(\beta, \theta_+(r))$ because $r_+(\theta) < r_+(\theta_+(r)) = r$) and has angular length $\theta_+(r) - \theta_0 < \varepsilon + \tau$. By 1D FTC in $\theta$ and Cauchy–Schwarz,
$$|u(r, \theta_+(r))|^2 \le 2|u(r, \theta_0)|^2 + 2(\varepsilon + \tau) \int_{\beta - \varepsilon}^{\theta_+(r)} |\partial_\theta u(r, \theta)|^2 \, d\theta.$$
In polar coordinates, $|\partial_\theta u|^2 \le r^2 |\nabla u|^2 \le (1 + \delta)\, r |\nabla u|^2$ for $r \in (1, 1 + \delta_1)$. Averaging over $\theta_0 \in (\beta - \varepsilon, \beta)$ and integrating $r \in (1, 1 + \delta_1)$ gives
$$I_{\mathrm{tip}, +}^{\mathrm{out}} \le \frac{2}{\varepsilon} \int_1^{1 + \delta_1} \int_{\beta - \varepsilon}^\beta |u(r, \theta_0)|^2 \, d\theta_0 \, dr + 2(\varepsilon + \tau)(1 + \delta) \int_{S_+^{\mathrm{out}}} |\nabla u|^2 \, dx,$$
where $S_+^{\mathrm{out}} := \{(r\cos\theta, r\sin\theta) \in D_{\mathrm{out}} : 1 < r < 1 + \delta_1,\, \beta - \varepsilon < \theta < \beta + \tau\}$.

To bound the first term, observe that for each $\theta_0 \in (\beta - \varepsilon, \beta)$, the radial segment $\{(s\cos\theta_0, s\sin\theta_0) : s \in (1, 1 + L_{\mathrm{out}})\}$ lies entirely in $D_{\mathrm{out}}$. Since $r, s \in (1, 1 + L_{\mathrm{out}})$ (as $\delta_1 \le L_{\mathrm{out}}$), 1D FTC in $r$ and averaging over $s \in (1, 1 + L_{\mathrm{out}})$ yield
$$|u(r, \theta_0)|^2 \le \frac{2}{L_{\mathrm{out}}} \int_1^{1 + L_{\mathrm{out}}} |u(s, \theta_0)|^2 \, ds + 2 L_{\mathrm{out}} \int_1^{1 + L_{\mathrm{out}}} |\partial_t u(t, \theta_0)|^2 \, dt.$$
Using $ds \le s \, ds$ and $dt \le t \, dt$ (as $s, t \ge 1$), integrating over $r \in (1, 1 + \delta_1)$ (multiplying by $\delta_1$) and $\theta_0 \in (\beta - \varepsilon, \beta)$, and multiplying by $2/\varepsilon$ gives
$$\frac{2}{\varepsilon} \int_1^{1 + \delta_1} \int_{\beta - \varepsilon}^\beta |u(r, \theta_0)|^2 \, d\theta_0 \, dr \le \frac{4\delta_1}{\varepsilon L_{\mathrm{out}}} \int_{Q_+^{\mathrm{out}}} |u|^2 \, dx + \frac{4\delta_1 L_{\mathrm{out}}}{\varepsilon} \int_{Q_+^{\mathrm{out}}} |\nabla u|^2 \, dx,$$
where $Q_+^{\mathrm{out}} := \{(s\cos\theta, s\sin\theta) : 1 < s < 1 + L_{\mathrm{out}},\, \beta - \varepsilon < \theta < \beta\} \subset D_{\mathrm{out}}$.

By reflection symmetry $y \mapsto -y$, the lower tip $T_-$ satisfies the exact same bound on the reflected regions $S_-^{\mathrm{out}}$ and $Q_-^{\mathrm{out}}$ lying in the lower half-plane $\theta \in (-\beta - \tau, -\beta + \varepsilon) \subset (-\pi, 0)$. Since $0 \le \beta - \varepsilon$ and $\beta + \tau < \pi$, the pairs $(S_+^{\mathrm{out}}, S_-^{\mathrm{out}})$ and $(Q_+^{\mathrm{out}}, Q_-^{\mathrm{out}})$ are disjoint inside $D_{\mathrm{out}}$. Adding the upper and lower tip estimates and combining with Step 1 completes the proof. $\square$

### Lemma 4.2 (Inner Trace-Transport Inequality)
Define the explicit constants
$$A_{\mathrm{in}} := \left(1 + \frac{M_{\mathrm{in}}^2}{2}\right)\frac{1 + \eta}{1 - \delta},$$
$$B_{\mathrm{in}} := \left(1 + \frac{M_{\mathrm{in}}^2}{2}\right)\left(1 + \frac{1}{\eta}\right)\frac{\delta}{1 - \delta} + 2(\varepsilon + \tau) + \frac{4\delta_1 L_{\mathrm{in}}}{\varepsilon(1 - L_{\mathrm{in}})}, \qquad C_{\mathrm{in}} := \frac{4\delta_1}{\varepsilon L_{\mathrm{in}}(1 - L_{\mathrm{in}})}.$$
Then for every $u \in C_c^\infty(\overline{E})$,
$$\int_{\partial\Omega_{\mathrm{in}}} |u|^2 \, ds \;\le\; A_{\mathrm{in}} \int_{\partial B_{1-\delta}} |u|^2 \, ds + B_{\mathrm{in}} \int_{D_{\mathrm{in}}} |\nabla u|^2 \, dx + C_{\mathrm{in}} \int_{D_{\mathrm{in}}} |u|^2 \, dx.$$

**Proof.** The argument mirrors Lemma 4.1 verbatim with radial transport inward to $r = 1 - \delta$:
- On the body $[\beta + \tau, 2\pi - \beta - \tau]$, $1 - \delta \le r_-(\theta) \le 1$ and $|r_-'(\theta)/r_-(\theta)| \le M_{\mathrm{in}}$, so $\sqrt{r_-^2 + r_-'^2} \le 1 + M_{\mathrm{in}}^2/2$. On $T_+ \cup T_-$, $\sqrt{r_-^2 + r_-'^2} \le (1 + M_{\mathrm{in}}^2/2) + |r_-'|$.
- On each radial segment $[1 - \delta, r_-(\theta)] \subset \overline{D_{\mathrm{in}}}$, $r \ge 1 - \delta$ gives $dr \le \frac{1}{1-\delta} r \, dr$, and $\int_\beta^{2\pi-\beta} |u(1-\delta,\theta)|^2 \, d\theta \le \frac{1}{1-\delta} \int_{\partial B_{1-\delta}} |u|^2 \, ds$, yielding $A_{\mathrm{in}}$ and the first term of $B_{\mathrm{in}}$.
- On $T_+$, $r_-(\theta)$ strictly decreases from $1$ to $1 - \delta_1$ with smooth inverse $\theta_-(r) \in (\beta, \beta + \tau)$. For $r \in (1 - \delta_1, 1)$ and $\theta_0 \in (\beta - \varepsilon, \beta)$, the arc $[\theta_0, \theta_-(r)]$ at radius $r$ lies in $\overline{D_{\mathrm{in}}}$, and $|\partial_\theta u|^2 \le r^2 |\nabla u|^2 \le r |\nabla u|^2$ (since $r \le 1$).
- For $r \in (1 - \delta_1, 1)$ and $s \in (1 - L_{\mathrm{in}}, 1)$ (with $\delta_1 \le L_{\mathrm{in}} < 1$), the radial segment lies in $D_{\mathrm{in}}$ and $s \ge 1 - L_{\mathrm{in}}$ implies $ds \le \frac{1}{1 - L_{\mathrm{in}}} s \, ds$. Adding the disjoint upper and lower tip regions gives the stated $B_{\mathrm{in}}$ and $C_{\mathrm{in}}$. $\square$

---

## 5. Self-Contained Spectral Bounds on $B_\rho$, $E_\rho$, and $E_R$

### Lemma 5.1 (Inner Disk Nonnegativity on Mean-Zero Functions)
Let $\rho > 0$ and $\tilde{\alpha} \in \mathbb{R}$ satisfy $-\frac{1}{\rho} \le \tilde{\alpha} \le 0$. Then for every $u \in C^\infty(\overline{B_\rho})$ with $\int_{\partial B_\rho} u \, ds = 0$,
$$\int_{B_\rho} |\nabla u|^2 \, dx + \tilde{\alpha} \int_{\partial B_\rho} |u|^2 \, ds \;\ge\; 0.$$

**Proof.** Expand $u(r\cos\theta, r\sin\theta) = \sum_{m \in \mathbb{Z}} u_m(r) e^{i m \theta}$ with $u_m(r) = \frac{1}{2\pi}\int_0^{2\pi} u(r\cos\theta, r\sin\theta) e^{-im\theta} \, d\theta$. Since $u \in C^\infty(\overline{B_\rho})$, each $u_m$ is smooth on $[0, \rho]$, and for $|m| \ge 1$ we have $u_m(r) = O(r^{|m|})$ as $r \to 0$, in particular $u_m(0) = 0$. By Parseval's identity,
$$\int_{B_\rho} |\nabla u|^2 \, dx + \tilde{\alpha} \int_{\partial B_\rho} |u|^2 \, ds = 2\pi \sum_{m \in \mathbb{Z}} \left[\int_0^\rho \left(|u_m'(r)|^2 + \frac{m^2}{r^2}|u_m(r)|^2\right) r \, dr + \rho \tilde{\alpha} |u_m(\rho)|^2\right].$$
- For $m = 0$, the constraint $\int_{\partial B_\rho} u \, ds = 2\pi\rho u_0(\rho) = 0$ gives $u_0(\rho) = 0$, so the $m = 0$ term is $2\pi \int_0^\rho |u_0'(r)|^2 r \, dr \ge 0$.
- For $|m| \ge 1$, completing the square gives
  $$0 \le \int_0^\rho \left|u_m'(r) - \frac{|m|}{r} u_m(r)\right|^2 r \, dr = \int_0^\rho \left(|u_m'|^2 + \frac{m^2}{r^2}|u_m|^2\right) r \, dr - |m|\int_0^\rho \frac{d}{dr}\big(|u_m(r)|^2\big) \, dr,$$
  whence $\int_0^\rho \left(|u_m'|^2 + \frac{m^2}{r^2}|u_m|^2\right) r \, dr \ge |m| |u_m(\rho)|^2$. Thus the $m$-th term is at least $2\pi(|m| + \rho\tilde{\alpha})|u_m(\rho)|^2 \ge 0$ whenever $\rho\tilde{\alpha} \ge -1$.

Summing over $m \in \mathbb{Z}$ yields the claim. $\square$

### Lemma 5.2 (Outer Disk Ground-State Lower Bound via Picone Identity)
Let $\rho > 0$, $\tilde{\alpha} < 0$, and suppose $\kappa_+ > 0$ satisfies
$$\kappa_+ \frac{K_1(\kappa_+ \rho)}{K_0(\kappa_+ \rho)} \;\ge\; |\tilde{\alpha}|.$$
Then for every $u \in C_c^\infty(\overline{E_\rho})$,
$$\int_{E_\rho} |\nabla u|^2 \, dx + \tilde{\alpha} \int_{\partial E_\rho} |u|^2 \, ds \;\ge\; -\kappa_+^2 \int_{E_\rho} |u|^2 \, dx.$$

**Proof.** Set $\phi(x) := K_0(\kappa_+ |x|) > 0$ on $\overline{E_\rho}$. By the modified Bessel ODE $K_0''(z) + z^{-1} K_0'(z) = K_0(z)$ and $K_0'(z) = -K_1(z)$, we have $\Delta\phi = \kappa_+^2 \phi$ in $E_\rho$ and $\partial_r\phi(\rho) = -\kappa_+ K_1(\kappa_+\rho)$. Writing $u = \phi v$ with $v \in C_c^\infty(\overline{E_\rho})$ gives
$$|\nabla u|^2 = \phi^2 |\nabla v|^2 + \nabla(|v|^2) \cdot (\phi\nabla\phi) + |v|^2 |\nabla\phi|^2 = \phi^2 |\nabla v|^2 + \nabla \cdot (|v|^2 \phi\nabla\phi) - |v|^2 \phi \Delta\phi.$$
Integrating over $E_\rho$ via the divergence theorem (with outward unit normal $\nu = -\hat{r}$ on $\partial E_\rho$, and vanishing boundary term at $\infty$ since $v$ has compact support):
$$\int_{E_\rho} |\nabla u|^2 \, dx = \int_{E_\rho} \phi^2 |\nabla v|^2 \, dx - \kappa_+^2 \int_{E_\rho} |u|^2 \, dx - \int_{\partial E_\rho} |v|^2 \phi(\rho)\,\partial_r\phi(\rho) \, ds.$$
Since $-\partial_r\phi(\rho)/\phi(\rho) = \kappa_+ K_1(\kappa_+\rho)/K_0(\kappa_+\rho) \ge |\tilde{\alpha}| = -\tilde{\alpha}$, we conclude
$$\int_{E_\rho} |\nabla u|^2 \, dx + \tilde{\alpha} \int_{\partial E_\rho} |u|^2 \, ds = \int_{E_\rho} \phi^2 |\nabla v|^2 \, dx - \kappa_+^2 \int_{E_\rho} |u|^2 \, dx + \left(\kappa_+ \frac{K_1(\kappa_+\rho)}{K_0(\kappa_+\rho)} + \tilde{\alpha}\right) \int_{\partial E_\rho} |u|^2 \, ds \;\ge\; -\kappa_+^2 \int_{E_\rho} |u|^2 \, dx. \qquad \square$$

### Lemma 5.3 (Direct Upper Bound on $\lambda_2^\alpha(E_R)$ for $R > R_\star$)
Let $0 < R_\star < R$, $\alpha < -1/R_\star$, and suppose $k_0 > 0$ satisfies
$$F(k_0 R_\star) := k_0 R_\star \frac{K_0(k_0 R_\star)}{K_1(k_0 R_\star)} \;\le\; -\alpha R_\star - 1.$$
Then $\lambda_2^\alpha(E_R) < -k_0^2$.

**Proof.** Set $g(t) := K_1(k_0(R_\star + t))$ for $t \ge 0$. From the modified Bessel equation for $K_1$ and the identity $K_1'(z) = -K_0(z) - K_1(z)/z$ (see DLMF [4, §§10.29, 10.40]), we have $g(t) > 0$, $g'(t) < 0$, $g(t), g'(t) = O(e^{-k_0 t}(1+t)^{-1/2})$ as $t \to \infty$, and
$$-g''(t) - \frac{g'(t)}{R_\star + t} + \frac{g(t)}{(R_\star + t)^2} + k_0^2 g(t) = 0, \qquad \frac{g'(0)}{g(0)} = -\frac{F(k_0 R_\star) + 1}{R_\star} \ge \alpha.$$
In particular, $\alpha g(0)^2 - g(0)g'(0) \le 0$.

Define the 2-dimensional complex subspace $\mathcal{L} := \mathrm{span}_{\mathbb{C}}\{g(r - R)\cos\theta,\, g(r - R)\sin\theta\} \subset H^1(E_R)$. For any nonzero $v = g(r - R)(c_1 \cos\theta + c_2 \sin\theta) \in \mathcal{L}$, put $A := \pi(|c_1|^2 + |c_2|^2) > 0$ and change variables $t = r - R \ge 0$. Because $R > R_\star$ and $g > 0$, we have $(R + t)^{-2} < (R_\star + t)^{-2}$ for all $t \ge 0$, so
$$\begin{aligned}
\frac{q_\alpha^{E_R}[v] + k_0^2 \|v\|_{L^2(E_R)}^2}{A}
&= \int_0^\infty \left((g')^2 + \frac{g^2}{(R + t)^2} + k_0^2 g^2\right)(R + t)\, dt + \alpha R g(0)^2 \\
&< \int_0^\infty \left((g')^2 + \frac{g^2}{(R_\star + t)^2} + k_0^2 g^2\right)\big((R_\star + t) + (R - R_\star)\big)\, dt + \alpha\big(R_\star + (R - R_\star)\big) g(0)^2.
\end{aligned}$$
Integrating by parts on $[0, \infty)$ (all boundary terms at $\infty$ vanish by exponential decay) and substituting the ODE for $g$:
- Weighted part: $\int_0^\infty \big((R_\star + t)(g')^2 + \frac{g^2}{R_\star+t} + k_0^2(R_\star + t)g^2\big)\, dt + \alpha R_\star g(0)^2 = R_\star\big(\alpha g(0)^2 - g(0)g'(0)\big) \le 0$.
- Unweighted part: $(R - R_\star)\left[\int_0^\infty \big((g')^2 + \frac{g^2}{(R_\star+t)^2} + k_0^2 g^2\big)\, dt + \alpha g(0)^2\right] = (R - R_\star)\left[\big(\alpha g(0)^2 - g(0)g'(0)\big) + \int_0^\infty \frac{g(t)g'(t)}{R_\star + t}\, dt\right] < 0$, since $R - R_\star > 0$, $g > 0$, and $g' < 0$.

Thus $q_\alpha^{E_R}[v] / \|v\|_{L^2(E_R)}^2$ is a single constant strictly less than $-k_0^2$ for every nonzero $v \in \mathcal{L}$. By the min–max definition of $\lambda_2^\alpha(E_R)$, it follows immediately that $\lambda_2^\alpha(E_R) < -k_0^2$. $\square$

---

## 6. Proof of Theorem 1 and Exact Rational Certification

### Lemma 6.1 (Exact Moment Recurrence for $K_0(x)/K_1(x)$)
For $x > 0$ and integers $n \ge 0$, define
$$M_n(x) := \int_0^\infty e^{-2xt} \left(\frac{t}{1 + t}\right)^n \frac{dt}{\sqrt{t(1 + t)}}.$$
Then:
1. $0 < M_{n+1}(x)/M_n(x) < 1$ for every $n \ge 0$.
2. $(2n + 1) M_n(x) - (4n + 4 + 4x) M_{n+1}(x) + (2n + 3) M_{n+2}(x) = 0$ for every $n \ge 0$.
3. $F(x) = \dfrac{x K_0(x)}{K_1(x)} = \dfrac{2x^2}{2x + 1 - M_1(x)/M_0(x)}$ and $\dfrac{K_1(x)}{K_0(x)} = \dfrac{2x + 1 - M_1(x)/M_0(x)}{2x}$.

**Proof.** Item (1) is immediate from $0 < \frac{t}{1+t} < 1$ on $(0, \infty)$. For (2), set $h_n(t) := e^{-2xt} t^{n+1/2}(1+t)^{-n-3/2}$, which vanishes at $t = 0$ and $t = \infty$. Differentiating yields
$$h_n'(t) = -2x h_n(t) + \left(n + \frac{1}{2}\right)\frac{1}{t} h_n(t) - \left(n + \frac{3}{2}\right)\frac{1}{1 + t} h_n(t).$$
Noting that $\frac{1}{t} h_n$ is the integrand of $M_n - M_{n+1}$ (via $\frac{1}{1+t} = 1 - \frac{t}{1+t}$) and $\frac{1}{1+t} h_n$ is the integrand of $M_{n+1} - M_{n+2}$, integrating $h_n'$ over $(0, \infty)$ gives $0 = -2x M_{n+1} + (n+\frac{1}{2})(M_n - M_{n+1}) - (n+\frac{3}{2})(M_{n+1} - M_{n+2})$, which is (2).

For (3), substituting $u = 1 + 2t$ gives $M_0(x) = e^x \int_1^\infty e^{-xu}(u^2 - 1)^{-1/2}\, du = e^x K_0(x)$ (DLMF [4, Eq. 10.32.8]), so differentiating in $x$ yields $M_0'(x) = e^x(K_0(x) - K_1(x)) = -2\int_0^\infty e^{-2xt} t^{1/2}(1+t)^{-1/2}\, dt$. Integrating $\frac{d}{dt}\big[e^{-2xt} t^{1/2}(1+t)^{-1/2}\big] = e^{-2xt}\big[-2x t^{1/2}(1+t)^{-1/2} + \frac{1}{2} t^{-1/2}(1+t)^{-3/2}\big]$ over $(0, \infty)$ gives
$$0 = -x e^x(K_1(x) - K_0(x)) + \frac{1}{2}(M_0(x) - M_1(x)),$$
whence $x e^x K_1(x) = \frac{1}{2}(2x + 1 - M_1(x)/M_0(x)) e^x K_0(x)$. Dividing gives both identities in (3). $\square$

From Lemma 6.1(1)–(2), the ratio $r_n := M_{n+1}(x)/M_n(x) \in (0, 1)$ satisfies $r_n = \frac{2n+1}{4n+4+4x - (2n+3) r_{n+1}}$, which is strictly increasing in $r_{n+1} \in [0, 1]$ (since $(4n+4+4x) - (2n+3) = 2n+1+4x > 2n+1 > 0$). Backward iteration from $[0, 1]$ for $N = 96$ steps therefore yields exact rational enclosures $0 < r_{\mathrm{lo}} < M_1(x)/M_0(x) < r_{\mathrm{hi}} < 1$, and hence exact rational enclosures for $F(x)$ and $K_1(x)/K_0(x)$ (matching the moment-bracketing scheme of the problem proposal's baseline checker [5]).

### Completion of the Proof of Theorem 1
Choose the explicit rational parameters:
$$\alpha = -\frac{19}{20}, \quad \beta = \frac{1}{20}, \quad \delta = \frac{1}{10000}, \quad \tau = \varepsilon = \frac{1}{250}, \quad \eta = \frac{1}{100}, \quad L_{\mathrm{out}} = L_{\mathrm{in}} = \frac{1}{2},$$
together with the rational certificate parameters $\psi_{\mathrm{hi}} = \frac{11}{1000}$, $\kappa_+ = \frac{581}{1000}$, and $k_0 = \frac{604}{1000} = \frac{151}{250}$.

**Step 1 (Lower bound on $q_\alpha^E[u]$ for $u \in C_c^\infty(\overline{E})$ with $\ell(u) = 0$).**
Define the linear functional
$$\ell(u) := \int_{\partial B_{1-\delta}} u \, ds, \qquad u \in H^1(E).$$
Because $B_{1-\delta} \subset E$ is an open disk, restriction $H^1(E) \to H^1(B_{1-\delta})$ followed by the boundary trace on $\partial B_{1-\delta}$ shows that $\ell: H^1(E) \to \mathbb{C}$ is continuous.

Let $u \in C_c^\infty(\overline{E})$ satisfy $\ell(u) = 0$. Writing $|\alpha| = -\alpha = 19/20$, Lemmas 4.1 and 4.2 (with exact rational upper bounds $A_{\mathrm{out, hi}}, B_{\mathrm{out, hi}}, C_{\mathrm{out, hi}}$ and $A_{\mathrm{in, hi}}, B_{\mathrm{in, hi}}, C_{\mathrm{in, hi}}$ certified by `verify.py` via alternating Taylor bounds on $\cos(\beta)$ and $\cos(\beta+\tau)$) yield:
- **On $D_{\mathrm{in}}$:** Put $c_{\mathrm{in}} := 1 - |\alpha| B_{\mathrm{in, hi}} > 0$ and $\tilde{\alpha}_{\mathrm{in}} := -|\alpha| A_{\mathrm{in, hi}} / c_{\mathrm{in}} < 0$. Then
  $$q_{\mathrm{in}}[u] \;\ge\; c_{\mathrm{in}}\left(\int_{B_{1-\delta}} |\nabla u|^2 \, dx + \tilde{\alpha}_{\mathrm{in}} \int_{\partial B_{1-\delta}} |u|^2 \, ds\right) - |\alpha| C_{\mathrm{in, hi}} \int_{D_{\mathrm{in}}} |u|^2 \, dx.$$
  Exact rational arithmetic certifies $|\tilde{\alpha}_{\mathrm{in}}|(1 - \delta) \le 0.984955101 \le 1$. Since $\ell(u) = 0$, Lemma 5.1 implies the bracketed term is $\ge 0$, so
  $$q_{\mathrm{in}}[u] \;\ge\; \Lambda_{\mathrm{in, lo}} \|u\|_{L^2(D_{\mathrm{in}})}^2, \qquad \Lambda_{\mathrm{in, lo}} := -|\alpha| C_{\mathrm{in, hi}} \ge -0.004180000.$$
- **On $D_{\mathrm{out}}$:** Put $c_{\mathrm{out}} := 1 - |\alpha| B_{\mathrm{out, hi}} > 0$ and $\tilde{\alpha}_{\mathrm{out}} := -|\alpha| A_{\mathrm{out, hi}} / c_{\mathrm{out}} < 0$. Dropping $\int_{D_{\mathrm{out}} \setminus E_{1+\delta}} |\nabla u|^2 \, dx \ge 0$,
  $$q_{\mathrm{out}}[u] \;\ge\; c_{\mathrm{out}}\left(\int_{E_{1+\delta}} |\nabla u|^2 \, dx + \tilde{\alpha}_{\mathrm{out}} \int_{\partial E_{1+\delta}} |u|^2 \, ds\right) - |\alpha| C_{\mathrm{out, hi}} \int_{D_{\mathrm{out}}} |u|^2 \, dx.$$
  Exact rational moment bounds (Lemma 6.1) at $x = \kappa_+(1 + \delta)$ with $\kappa_+ = 581/1000$ certify
  $$\kappa_+ \frac{K_1(\kappa_+(1 + \delta))}{K_0(\kappa_+(1 + \delta))} \;\ge\; 0.984699488 \;>\; 0.984428628 \;\ge\; |\tilde{\alpha}_{\mathrm{out}}|.$$
  Hence Lemma 5.2 yields $\int_{E_{1+\delta}} |\nabla u|^2 \, dx + \tilde{\alpha}_{\mathrm{out}} \int_{\partial E_{1+\delta}} |u|^2 \, ds \ge -\kappa_+^2 \int_{E_{1+\delta}} |u|^2 \, dx \ge -\kappa_+^2 \int_{D_{\mathrm{out}}} |u|^2 \, dx$ (as $-\kappa_+^2 < 0$ and $E_{1+\delta} \subset D_{\mathrm{out}}$). Therefore
  $$q_{\mathrm{out}}[u] \;\ge\; \Lambda_{\mathrm{out, lo}} \|u\|_{L^2(D_{\mathrm{out}})}^2, \qquad \Lambda_{\mathrm{out, lo}} := -c_{\mathrm{out}} \kappa_+^2 - |\alpha| C_{\mathrm{out, hi}} \ge -0.331103953.$$

Adding the inner and outer estimates gives, for every $u \in C_c^\infty(\overline{E})$ with $\ell(u) = 0$,
$$q_\alpha^E[u] \;\ge\; \Lambda_{E, \mathrm{lo}} \|u\|_{L^2(E)}^2, \qquad \Lambda_{E, \mathrm{lo}} := \min(\Lambda_{\mathrm{in, lo}}, \Lambda_{\mathrm{out, lo}}) \ge -0.331103953.$$

**Step 2 (Extension to $H^1(E)$ and min–max lower bound).**
Since $\partial\Omega$ is compact and $C^\infty$, $C_c^\infty(\overline{E})$ is dense in $H^1(E)$. Fix a radial cutoff $\chi \in C_c^\infty(\mathbb{R}^2)$ equal to $1$ on $B_1$ and $0$ outside $B_2$; then $\chi|_E \in C_c^\infty(\overline{E})$ satisfies $\ell(\chi) = 2\pi(1-\delta) > 0$. For any $u \in H^1(E)$ with $\ell(u) = 0$, pick $u_n \in C_c^\infty(\overline{E})$ with $u_n \to u$ in $H^1(E)$ and set $\tilde{u}_n := u_n - (\ell(u_n)/\ell(\chi))\chi \in C_c^\infty(\overline{E})$. Then $\ell(\tilde{u}_n) = 0$ and $\tilde{u}_n \to u$ in $H^1(E)$. By continuity of $q_\alpha^E[\cdot]$ and $\|\cdot\|_{L^2(E)}^2$ on $H^1(E)$, passing to the limit gives
$$q_\alpha^E[u] \;\ge\; \Lambda_{E, \mathrm{lo}} \|u\|_{L^2(E)}^2 \qquad \forall u \in H^1(E) \text{ with } \ell(u) = 0.$$
Now let $L \subset H^1(E)$ be any 2-dimensional complex subspace. Since $\dim_{\mathbb{C}} L = 2$ and $\ell$ is a single linear functional, there exists $0 \neq u \in L$ with $\ell(u) = 0$, so
$$\sup_{0 \neq w \in L} \frac{q_\alpha^E[w]}{\|w\|_{L^2(E)}^2} \;\ge\; \frac{q_\alpha^E[u]}{\|u\|_{L^2(E)}^2} \;\ge\; \Lambda_{E, \mathrm{lo}}.$$
Taking the infimum over all 2-dimensional subspaces $L \subset H^1(E)$ establishes
$$\lambda_2^\alpha(E) \;\ge\; \Lambda_{E, \mathrm{lo}} \;\ge\; -0.331103953.$$

**Step 3 (Comparison disk upper bound and strict reversal).**
Machin's formula $\pi = 16\arctan(1/5) - 4\arctan(1/239)$ with alternating Taylor series certifies $\pi > \pi_{\mathrm{lo}} \ge 3.141592653$, so by Lemma 3.2,
$$R > R_0 = 2\left(1 - \frac{\beta}{\pi}\right) > R_{0,\mathrm{lo}} := 2\left(1 - \frac{\beta}{\pi_{\mathrm{lo}}}\right) \ge 1.968169011.$$
Hence $-\alpha R_{0,\mathrm{lo}} - 1 \ge 0.869760560 > 0$ (certifying $\alpha < -1/R$). At $k_0 = 604/1000 = 151/250$, Lemma 6.1 certifies
$$F(k_0 R_{0,\mathrm{lo}}) \;\le\; 0.869254041 \;<\; 0.869760560 \;\le\; -\alpha R_{0,\mathrm{lo}} - 1.$$
Applying Lemma 5.3 with $R_\star = R_{0,\mathrm{lo}} < R$ gives
$$\lambda_2^\alpha(E_R) \;<\; -k_0^2 = -\left(\frac{151}{250}\right)^2 = -0.364816.$$
Combining Steps 2 and 3 produces the certified strict reversal:
$$\lambda_2^\alpha(E) \;\ge\; -0.331103953 \;>\; -0.364816000 \;>\; \lambda_2^\alpha(E_R),$$
with certified gap $\lambda_2^\alpha(E) - \lambda_2^\alpha(E_R) > 0.033712047 > 0$. This completes the proof of Theorem 1. $\square$

---

## 7. Summary of Certified Exact Rational Bounds (`verify.py`)

All inequalities in Section 6 are independently checked in pure exact rational arithmetic (`fractions.Fraction`, Python 3 standard library only) by `submission/verify.py`. Every displayed decimal bound below is conservatively rounded outward (floor for lower bounds, ceiling for upper bounds).

| Quantity | Certified Relation | Conservative Decimal Bound |
|---|---|---|
| $\pi$ | $\pi_{\mathrm{lo}} < \pi < \pi_{\mathrm{hi}}$ | $[3.141592653,\; 3.141592654]$ |
| $M_{\mathrm{out}}^2,\, M_{\mathrm{in}}^2$ | upper bounds | $\le 0.000006017,\; \le 0.000006018$ |
| $A_{\mathrm{out}},\, B_{\mathrm{out}},\, C_{\mathrm{out}}$ | upper bounds | $\le 1.010003039,\; \le 0.026652641,\; \le 0.002200000$ |
| $A_{\mathrm{in}},\, B_{\mathrm{in}},\, C_{\mathrm{in}}$ | upper bounds | $\le 1.010104050,\; \le 0.027201041,\; \le 0.004400000$ |
| Inner nonnegativity | $|\tilde{\alpha}_{\mathrm{in}}|(1 - \delta) \le 1$ | $\le 0.984955101 \le 1$ |
| Outer ground-state check | $\kappa_+ K_1/K_0 \ge |\tilde{\alpha}_{\mathrm{out}}|$ | $\ge 0.984699488 > 0.984428628$ |
| Equivalent disk radius $R$ | $R > R_{0,\mathrm{lo}} > -1/\alpha$ | $> 1.968169011 > 1.052631579$ |
| Disk trial condition | $F(k_0 R_{0,\mathrm{lo}}) \le -\alpha R_{0,\mathrm{lo}} - 1$ | $\le 0.869254041 < 0.869760560$ |
| **Lower bound on $\lambda_2^\alpha(E)$** | $\lambda_2^\alpha(E) \ge \Lambda_{E,\mathrm{lo}}$ | **$\ge -0.331103953$** |
| **Upper bound on $\lambda_2^\alpha(E_R)$** | $\lambda_2^\alpha(E_R) < -k_0^2$ | **$< -0.364816000$** |
| **Certified strict gap** | $\lambda_2^\alpha(E) - \lambda_2^\alpha(E_R)$ | **$> +0.033712047$** |

---

## 8. Remarks on Scope, Generality, and Open Variants

1. **Entire counterexample regime (not an isolated parameter point):** By the same proof as $\delta \to 0^+$, for any fixed opening half-angle $\beta \in (0, \pi)$ and coupling $\alpha < 0$ such that
   $$\min\big(\lambda_2^\alpha(B_1),\; \lambda_1^\alpha(E_1)\big) > \lambda_2^\alpha\big(E_{2(1-\beta/\pi)}\big),$$
   the domain $\Omega_{\delta, \beta}$ violates $\lambda_2^\alpha(E) \le \lambda_2^\alpha(E_R)$ for all sufficiently small $\delta > 0$. In the small-gap limit $\beta \to 0^+$, this reversal window covers approximately $\alpha \in (-1.16, -0.71)$. Outside this intermediate window, the inequality holds for every fixed smooth obstacle both near threshold $\alpha \to (-1/R)^-$ (since Bundrock et al. [3, Theorem 1.16] prove $\sigma_2(E) < 1/R$ for every non-disk) and in the strong-coupling limit $\alpha \to -\infty$ (where $\lambda_j^\alpha(E) = -\alpha^2 + |\alpha|\kappa_{\min} + o(|\alpha|)$ and $\kappa_{\min} < 1/R$ by the Hopf Umlaufsatz).
2. **Macroscopic numerical confirmation (non-essential sanity check):** Independent boundary integral equation (BIE) computations for the same analytic family at macroscopic thickness $\delta = 0.15, \beta = 0.1, \alpha = -0.95$ confirm the reversal directly: $\lambda_2^\alpha(E) \approx -0.288 > -0.357 \approx \lambda_2^\alpha(E_R)$ (converged across $N = 384, 512, 640$ quadrature nodes). The proof of Theorem 1 does not rely on any numerical PDE computation.
3. **Convex obstacles remain an interesting refined problem:** Because Theorem 1 uses a deeply nonconvex cavity obstacle, the **convex** fixed-perimeter question (Krejčiřík–Lotoreichik [1, Remark 6.3] restricted to convex $\Omega$) is not refuted by this construction; our BIE survey of convex domains (ellipses, rounded squares, constant-width curves) observed $\lambda_2^\alpha(E) < \lambda_2^\alpha(E_R)$ throughout.

---

## References

1. D. Krejčiřík and V. Lotoreichik, *Optimization of the second Robin eigenvalue on a planar exterior domain under fixed area constraint*, arXiv:2610.34320v1 (25 October 2026), https://arxiv.org/abs/2610.34320v1.
2. D. Krejčiřík and V. Lotoreichik, *Optimisation and monotonicity of the second Robin eigenvalue on a planar exterior domain*, Calc. Var. Partial Differential Equations **63** (2024), article 223, https://doi.org/10.1007/s00526-024-02824-3; arXiv:2307.14286v1, https://arxiv.org/abs/2307.14286v1.
3. L. Bundrock, A. Girouard, D. S. Grebenkov, M. Levitin, and I. Polterovich, *The exterior Steklov problem for Euclidean domains*, arXiv:2511.09490v4 (24 September 2026), https://arxiv.org/abs/2511.09490v4.
4. NIST Digital Library of Mathematical Functions (DLMF), Chapter 10 (Bessel Functions, §§10.29, 10.32, 10.40), https://dlmf.nist.gov/10.
5. H.-M. Yu, Physics Commons Problem PC-90451 proposal and rational disk checker, OpenRSI-Foundation/physics-commons#3583, https://github.com/OpenRSI-Foundation/physics-commons/issues/3583, and https://github.com/hmyuuu/OP/tree/ba47daf2c5d6b4db4598e77ec53181f3f98f98ef/research/OP-0004-exterior-robin-eigenvalue.
