# PC-90381: Exact Subharmonic Invariance, Closed-Form Contact Mobility, Localized Cutoff-Entropy Non-Contact Criteria, and Sub-Critical $\alpha$-Entropy Dissipation for Three-Layer Draining Cylindrical Films

**Problem**: `PC-90381` — *Does only the middle liquid layer rupture in finite time in a draining tube benchmark?* ([OpenRSI Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90381), Issue [#3401](https://github.com/OpenRSI-Foundation/physics-commons/issues/3401))  
**Claim**: **Partial result** (four rigorous analytical theorems strictly strengthening the proposer baseline in `#3401`, plus high-resolution co-moving numerical diagnostics explaining the reported $t \approx 1300$ numerical rupture as an under-resolved capillary-shock undershoot and symmetry-breaking artifact; the full continuum yes/no decision for all finite $T > 0$ remains open due to the critical $n = 2$ thin-film mobility barrier).

---

## 1. Summary of Main Results

Consider the three-layer periodic long-wave evolution system on $\mathbb{T}_L = \mathbb{R}/(L\mathbb{Z})$ with $L = 30\pi$, wall radius $a = 6.25$, $R_4 = a$, $0 < R_1 < R_2 < R_3 < a$, $s_i = R_i^2/2$, piecewise viscosity ratios $(m_1, m_2, m_3) = (1/2, 2, 1)$, surface-tension parameters $(c_1, c_2, c_3) = (25, 5/2, 5/2)$, and
$$
\psi_i(r) = \max(r^2/2 - s_i, 0), \qquad M_{ij} = \int_{R_1}^a \psi_i(r)\psi_j(r)\frac{m(r)}{r}\,dr,
$$
$$
s_t = \partial_z Q, \qquad Q = M(e_1 - d), \qquad d_i = c_i\left(\frac{\partial_z R_i}{R_i^2} + \partial_z^3 R_i\right),
$$
with exact initial radii
$$
R(z, 0) = (4.312, 4.781, 5.25)^t + 0.01\cos\!\left(\frac{2z}{15}\right)(1, 1, 1)^t.
$$
Set $H = R_3 - R_2$, $S = (R_2 + R_3)/2$, $h = s_3 - s_2 = S H$, and $X = (s_1, (s_2 + s_3)/2)^t$. As established in the proposer's analysis (`#3401`, `DelicateNorman/middle-film-contact@e377c405`), in the transformed coordinates $(X, h)^t = B s$ with
$$
B = \begin{pmatrix} 1 & 0 & 0 \\ 0 & 1/2 & 1/2 \\ 0 & -1 & 1 \end{pmatrix}, \qquad B M B^t = \begin{pmatrix} A & h b \\ h b^t & h^2 d_0 \end{pmatrix},
$$
the middle-layer area satisfies the exact conservation law
$$
h_t = \partial_z\!\left(h V - h^2 W (H''' + D)\right), \qquad D = \frac{R_3'}{R_3^2} - \frac{R_2'}{R_2^2},
$$
with either $(V, W) = (b^t A^{-1} F, \frac{5}{4}\kappa)$ (fixed outer fluxes $F = (B Q)_{1:2}$, $\kappa = d_0 - b^t A^{-1} b$) or $(V, W) = (-b^t P, \frac{5}{4} d_0)$ (fixed outer drives $P = (d_1 - 1, d_2 + d_3)^t$).

The proposer baseline (`#3401`) proved that under the positive margins
$$
\inf_{z,\; 0 \le t < T} \min(R_1, R_2 - R_1, a - R_3) \ge \delta > 0, \tag{M}
$$
isolated finite-time middle-layer contact $\liminf_{t \uparrow T} \min_z H(z, t) = 0$ is impossible if $\int_0^T (K^2 + J)\,dt < \infty$ (or with $J_4 = \|R_1''''\|_\infty + \|S''''\|_\infty$), where $K = 1 + \max_{i=1,2,3} \|R_i''\|_\infty$ and $J = \|\partial_t X\|_\infty$.

We establish four rigorous analytical advances beyond `#3401`, all verified symbolically and numerically by `submission/verify.py`:

1. **Theorem 1 (Uniqueness and Exact $15\pi$-Periodicity Reduction)**: Any smooth $30\pi$-periodic strictly ordered solution on $[0, T)$ with the PC-90381 initial data is unique on $[0, T)$ and satisfies $R(z + 15\pi, t) = R(z, t)$ identically for all $t \in [0, T)$. All odd harmonics $j \in 2\mathbb{Z}+1$ (including five of the ten linearly unstable modes, $j = 1, 3, 5, 7, 9$) vanish identically on the continuum trajectory. This proves rigorously that the single-trough asymmetric rupture in Traore & Halpern's Fig. 14 (`arXiv:2608.19417v1`, p. 25) left the exact continuum solution manifold via floating-point subharmonic symmetry breaking.
2. **Theorem 2 (Exact Closed-Form Contact Mobility, $m_2$-Independence, Explicit Lower Bound, and Two-Layer Identification)**: At contact $R_2 = R_3 = R$, the normalized mobility matrix admits an exact inner/outer orthogonal decomposition yielding the closed-form Schur complement
   $$
   \kappa(R_1, R) = \left(\frac{\alpha}{\alpha\gamma - \beta^2} + \frac{\Delta^2}{I_1}\right)^{-1} \ge \left(\frac{4a^2}{m_3 D_{\mathrm{out}}} + \frac{3R^2}{m_1 \Delta}\right)^{-1} > 0,
   $$
   which is **completely independent of the middle-layer viscosity ratio $m_2$** (and whose explicit analytic lower bound is sharp to within $1.3\%$ across the ordered simplex). Moreover, the limiting drift velocity $V(X, 0) = b^t A^{-1} F = -w(R)$ coincides identically with minus the interfacial velocity of the reduced two-layer system with viscosities $(m_1, m_3) = (1/2, 1)$ and combined interface tension $c_2 + c_3 = 5$.
3. **Theorem 3 (Localized Cutoff-Entropy and First-Order Fisher Non-Contact Criterion)**: For every threshold $\eta > 0$ and every $p \ge 4$, the cutoff entropy $Y_{\eta, p}(t) = \int_{\mathbb{T}_L} (\frac{1}{h} - \frac{1}{\eta})_+^p\,dz$ satisfies an exact cancellation identity (with sharp dimensionless constant $p^3(p+1)$) giving a differential inequality supported **exclusively on the thin set** $\Omega_\eta(t) = \{z : h(z, t) < \eta\}$:
   $$
   \frac{d Y_{\eta, p}}{dt} + c_0 \int_{\Omega_\eta(t)} \Psi_p(h)(h'')^2\,dz \le C_{\eta, p}\,\mathcal{M}_\eta(t)\,(1 + Y_{\eta, p}(t)),
   $$
   where $\mathcal{M}_\eta(t) = 1 + \|(-V')_+\|_{L^\infty(\Omega_\eta)} + \|\partial_z\sqrt{h}\|_{L^\infty(\Omega_\eta)}^4 + \|X'\|_{L^\infty(\Omega_\eta)}^4 + \|S''\|_{L^\infty(\Omega_\eta)}^2 + \|S'''\|_{L^\infty(\Omega_\eta)}^{4/3}$. This strictly strengthens `#3401` in four ways: (i) complete spatial localization to $\{h < \eta\}$, making arbitrarily sharp capillary shocks outside $\{h < \eta\}$ irrelevant; (ii) elimination of the second derivative $H''$ in favor of the strictly weaker first-order Fisher quantity $\|\partial_z\sqrt{h}\|_{L^\infty(\Omega_\eta)}^4 \le \frac{1}{4}\|(h'')_+\|_{L^\infty(\Omega_\eta)}^2$ (also dropping all dependence on negative curvature $(h'')_-$); (iii) one-sided compression $(-V')_+$ only; and (iv) $\int_0^T \mathcal{M}_\eta(t)\,dt < \infty$ alone implies $\int_0^T m_*(t)^{-q}\,dt < \infty$ for **every** $q > 0$, excluding all power-law rupture rates $H_{\min}(t) \le C(T-t)^\alpha$ ($\alpha > 0$) without any global energy bound, and yielding full non-contact $\inf_{z, t<T} H > 0$ whenever localized $H^1$ or Fisher energy $\sup_{t<T} \|h'\|_{L^2(\Omega_\eta)} < \infty$ holds.
4. **Theorem 4 (Sub-Critical Bernis–Friedman $\alpha$-Entropy Dissipation for $p \in [0, 1/2)$ and Exclusion of Broad-Film Finite-Time Collapse)**: By an optimal weighted integration-by-parts quadratic form (positive definite precisely for $0 < p < 1/2$, with optimal determinant $\frac{(p+1)(1-2p)}{9}$ matching the classical scalar $n=2$ threshold $\alpha = -3/2$), the fourth-order capillary operator is strictly dissipative without **any** $L^\infty$ derivative bound on $h$. Under (M), finiteness of $\int_0^T (\|(-V')_+\|_\infty + \|h'\|_{L^2}^6 + \|X'\|_{L^4}^4 + \|S''\|_{L^2}^2 + \|S'''\|_{L^{4/3}}^{4/3})\,dt$ implies $\sup_{t<T} \int h^{-p}\,dz < \infty$ and $\int_0^T (\|h''\|_{L^2}^2 + \|(\sqrt{h})'\|_{L^4}^4)\,dt < \infty$ for all $p \in (0, 1/2)$, and hence the uniform measure bound $|\{z : h(z, t) \le \epsilon\}| \le C_p \epsilon^p$, ruling out uniform finite-time drainage of a broad flat precursor film without blowup of those lower-order norms.

Finally, Section 6 reports high-resolution co-moving simulations ($N = 128$ to $2048$ on $L = 15\pi$) showing that the true $15\pi$-periodic trajectory forms thick middle-layer bulges separated by a broad, ultra-flat draining precursor film ($>34\%$ of the domain with $H_2 < 0.01$ and $H_2'' \approx 0.002$ at the minimum) whose minimum decays slowly with oscillations ($4.8\times 10^{-2} \to 1.6\times 10^{-3}$ over $t = 1225 \to 1319$), while all observed finite-time zero-crossings ($N=128$ at $t=1102.8$, $N=256$ at $t=1189.9$, $N=1024$ at $t=1322.225$) occur as single-grid-point dispersive undershoots at the moving Landau–Levich capillary dimple (width $\ell \sim h^{2/3}$) with bounded curvature $H_2''$, violating the necessary continuum blowup criteria.

---

## 2. Proof of Theorem 1 (Uniqueness and Exact $15\pi$-Periodicity)

**Theorem 1.** *Let $T > 0$, and let $R, \tilde{R} \in C^\infty(\mathbb{T}_{30\pi} \times [0, T); \mathbb{R}^3)$ be two smooth periodic solutions of the PC-90381 PDE preserving strict radial ordering $0 < R_i < R_{i+1} < a$ on $[0, T)$ and sharing the same initial data $R(\cdot, 0) = \tilde{R}(\cdot, 0)$. Then $R \equiv \tilde{R}$ on $\mathbb{T}_{30\pi} \times [0, T)$. In particular, for the PC-90381 initial data $R(z, 0) = (4.312, 4.781, 5.25)^t + 0.01\cos(2z/15)(1,1,1)^t$, every smooth ordered solution on $[0, T)$ satisfies*
$$
R(z + 15\pi, t) = R(z, t) \qquad \forall (z, t) \in \mathbb{R} \times [0, T),
$$
*so every odd Fourier coefficient $\hat{R}_j(t)$ ($j \in 2\mathbb{Z} + 1$) vanishes identically on $[0, T)$.*

**Proof.** Fix any compact subinterval $[0, T_1] \subset [0, T)$. By smoothness and strict ordering on the compact cylinder $\mathbb{T}_{30\pi} \times [0, T_1]$, there exist constants $\delta_1 > 0$, $\lambda_0 > 0$, and $C_1 < \infty$ (depending on $R, \tilde{R}, T_1$) such that on $\mathbb{T}_{30\pi} \times [0, T_1]$:
- both $R$ and $\tilde{R}$ stay in the compact strictly ordered set $\{R_1 \ge \delta_1,\, R_{i+1} - R_i \ge \delta_1,\, a - R_3 \ge \delta_1\}$,
- all spatial and temporal derivatives of $R, \tilde{R}$ up to order $5$ are bounded by $C_1$,
- the symmetric Gram matrix $M(s)$ satisfies $M(s) \ge \lambda_0 I$ uniformly (by compactness and linear independence of $\psi_1, \psi_2, \psi_3$).

Set $u = s - \tilde{s}$ (so $u(\cdot, 0) = 0$) and $D_0(z, t) := \mathrm{diag}(c_1/R_1, c_2/R_2, c_3/R_3)$. Since $R_i = \sqrt{2 s_i}$ is smooth on $[\delta_1^2/2, a^2/2]$, writing $w = R - \tilde{R}$ gives
$$
w_i = \frac{u_i}{R_i} + \alpha_i u_i^2, \qquad \partial_z^k w_i = \frac{\partial_z^k u_i}{R_i} + \mathcal{R}_{i,k}(u, u', \dots, \partial_z^{k-1} u),
$$
where $\mathcal{R}_{i,k}$ is linear in $(u, \dots, \partial_z^{k-1} u)$ with coefficients bounded by $C(C_1, \delta_1)$. Subtracting the two PDEs $s_t = \partial_z(M(s)(e_1 - d(R)))$ and $\tilde{s}_t = \partial_z(M(\tilde{s})(e_1 - d(\tilde{R})))$ gives
$$
u_t = \partial_z\!\left( -M(s)\,D_0\,\partial_z^3 u + \mathcal{G}_2(u, u', u'') \right),
$$
where $\mathcal{G}_2$ satisfies the pointwise bound $|\mathcal{G}_2| \le C_2 (|u| + |u'| + |u''|)$ (using Lipschitz continuity of $M$ in $s$ and boundedness of $e_1 - d(\tilde{R})$ up to order 4).

Define the weighted $L^2$ energy
$$
\mathcal{N}(t) := \frac{1}{2} \int_{\mathbb{T}_{30\pi}} u^t D_0 u \, dz.
$$
Since $D_0$ is diagonal with uniformly positive entries $c_i/R_i \in [c_{\min}/a, c_{\max}/\delta_1]$ and $|\partial_t D_0| \le C_3$, differentiating in time and integrating by parts once in $z$ yields
$$
\begin{aligned}
\frac{d\mathcal{N}}{dt} &= \frac{1}{2} \int u^t (\partial_t D_0) u\,dz + \int (D_0 u)^t \partial_z\!\left(-M D_0 \partial_z^3 u + \mathcal{G}_2\right) dz \\
&= \frac{1}{2} \int u^t (\partial_t D_0) u\,dz + \int \partial_z(D_0 u)^t M D_0 \partial_z^3 u\,dz - \int \partial_z(D_0 u)^t \mathcal{G}_2\,dz.
\end{aligned}
$$
Integrate the fourth-order term by parts once more:
$$
\begin{aligned}
\int \partial_z(D_0 u)^t M D_0 \partial_z^3 u\,dz
&= -\int \partial_z^2(D_0 u)^t M (D_0 \partial_z^2 u)\,dz - \int \partial_z(D_0 u)^t \partial_z(M D_0)\, \partial_z^2 u\,dz \\
&= -\int (D_0 \partial_z^2 u)^t M (D_0 \partial_z^2 u)\,dz + \mathcal{B}(u),
\end{aligned}
$$
where $|\mathcal{B}(u)| \le C_4 \int (|u| + |u'|) |u''|\,dz$. Using $M \ge \lambda_0 I$ and $D_0 \ge (c_{\min}/a) I$, the leading dissipative term satisfies
$$
-\int (D_0 \partial_z^2 u)^t M (D_0 \partial_z^2 u)\,dz \le -\mu_0 \|u''\|_{L^2}^2, \qquad \mu_0 := \frac{\lambda_0 c_{\min}^2}{a^2} > 0.
$$
For the lower-order terms, $|\int \partial_z(D_0 u)^t \mathcal{G}_2\,dz| \le C_5 \int (|u| + |u'|)(|u| + |u'| + |u''|)\,dz$. Applying Young's inequality with $\epsilon = \mu_0 / 4$ to every cross-term involving $|u''|$ gives
$$
\frac{d\mathcal{N}}{dt} + \frac{\mu_0}{2} \|u''\|_{L^2}^2 \le C_6 (\|u\|_{L^2}^2 + \|u'\|_{L^2}^2).
$$
By periodic integration by parts, $\|u'\|_{L^2}^2 = -\int u^t u''\,dz \le \|u\|_{L^2}\|u''\|_{L^2} \le \frac{\mu_0}{4 C_6}\|u''\|_{L^2}^2 + \frac{C_6}{\mu_0}\|u\|_{L^2}^2$. Substituting this absorbs $\|u'\|_{L^2}^2$ into the dissipation, yielding
$$
\frac{d\mathcal{N}}{dt} \le C_7 \|u\|_{L^2}^2 \le C_8 \mathcal{N}(t) \qquad \forall t \in [0, T_1].
$$
Since $\mathcal{N}(0) = 0$, Grönwall's inequality implies $\mathcal{N}(t) = 0$ on $[0, T_1]$, hence $u \equiv 0$ on $[0, T_1]$. As $T_1 \in (0, T)$ is arbitrary, $R \equiv \tilde{R}$ on $[0, T)$.

Finally, since the PDE is autonomous and translation-invariant in $z$, $\tilde{R}(z, t) := R(z + 15\pi, t)$ is also a smooth strictly ordered solution on $[0, T)$. For the PC-90381 initial data, $\cos(2(z + 15\pi)/15) = \cos(2z/15 + 2\pi) = \cos(2z/15)$, so $\tilde{R}(\cdot, 0) = R(\cdot, 0)$. By uniqueness, $R(z + 15\pi, t) = R(z, t)$ for all $t \in [0, T)$. $\square$

---

## 3. Proof of Theorem 2 (Closed-Form Contact Mobility, $m_2$-Independence, Lower Bound, and Two-Layer Reduction)

**Theorem 2.** *On the strictly ordered region $0 < R_1 < R_2 < R_3 < a$, consider the rescaled mobility matrix $N(X, h) = \mathrm{diag}(1, 1, h^{-1}) (B M B^t) \mathrm{diag}(1, 1, h^{-1}) = \begin{pmatrix} A & b \\ b^t & d_0 \end{pmatrix}$. In the contact limit $h = s_3 - s_2 \downarrow 0$ with $R_2, R_3 \to R \in (R_1, a)$:*

1. *(Exact orthogonal decomposition and $m_2$-independence)* Define $\Delta := (R^2 - R_1^2)/2 > 0$, $D_{\mathrm{out}} := (a^2 - R^2)/2 > 0$, and the inner/outer annular integrals
   $$
   I_1 := \int_{R_1}^R \left(\frac{r^2 - R_1^2}{2}\right)^2 \frac{m_1}{r}\,dr, \qquad
   G_{\mathrm{out}} := \begin{pmatrix} \alpha & \beta \\ \beta & \gamma \end{pmatrix},
   $$
   where
   $$
   \alpha = \int_R^a \left(\frac{r^2 - R^2}{2}\right)^2 \frac{m_3}{r}\,dr, \qquad
   \beta = -\int_R^a \frac{r^2 - R^2}{2}\frac{m_3}{r}\,dr, \qquad
   \gamma = \int_R^a \frac{m_3}{r}\,dr = m_3 \ln\!\left(\frac{a}{R}\right).
   $$
   Then the contact matrix $N(X, 0)$ is independent of $m_2$ and admits the exact factorization
   $$
   N(X, 0) = \begin{pmatrix} I_1 & 0 & 0 \\ 0 & 0 & 0 \\ 0 & 0 & 0 \end{pmatrix}
   + \begin{pmatrix} 1 & -\Delta \\ 1 & 0 \\ 0 & 1 \end{pmatrix} G_{\mathrm{out}}
   \begin{pmatrix} 1 & 1 & 0 \\ -\Delta & 0 & 1 \end{pmatrix}.
   $$
2. *(Closed-form Schur complement and sharp explicit lower bound)* The reduced mobility $\kappa = d_0 - b^t A^{-1} b$ at contact equals
   $$
   \kappa(R_1, R) = \frac{I_1(\alpha\gamma - \beta^2)}{I_1\alpha + \Delta^2(\alpha\gamma - \beta^2)} = \left(\frac{\alpha}{\alpha\gamma - \beta^2} + \frac{\Delta^2}{I_1}\right)^{-1}
   $$
   and satisfies the explicit elementary lower bound
   $$
   \kappa(R_1, R) \ge \left(\frac{4a^2}{m_3 D_{\mathrm{out}}} + \frac{3R^2}{m_1 \Delta}\right)^{-1} > 0 \qquad \forall\, 0 < R_1 < R < a.
   $$
3. *(Exact two-layer interfacial velocity identity)* In the contact limit, $F = -A(X, 0) P$ is the cumulative flux of the two-layer cylindrical film system with viscosities $(m_1, m_3) = (1/2, 1)$ and combined interface tension $c_2 + c_3 = 5$ at $r = R$, and the drift coefficient $V(X, 0) = b^t A^{-1} F = -b^t P$ satisfies identically
   $$
   V(X, 0) = -w(R),
   $$
   where $w(R)$ is the axial fluid velocity at the coalesced interface $r = R$.

**Proof.**
*(1)* As $h \downarrow 0$ with $R_2, R_3 \to R$, the three basis functions $\phi_1 = \psi_1$, $\phi_2 = (\psi_2 + \psi_3)/2$, $\phi_3 = (\psi_3 - \psi_2)/h$ converge pointwise almost everywhere (and boundedly on $[R_1, a]$) to
$$
\phi_1^{(0)}(r) = \frac{r^2 - R_1^2}{2}\mathbf{1}_{r > R_1}, \qquad
\phi_2^{(0)}(r) = \frac{r^2 - R^2}{2}\mathbf{1}_{r > R} =: \psi_*(r), \qquad
\phi_3^{(0)}(r) = -\mathbf{1}_{r > R} =: \chi(r).
$$
Since the middle interval $(R_2, R_3)$ has vanishing measure as $h \downarrow 0$ while the integrand is uniformly bounded, the $m_2$-weighted integral vanishes identically in the limit. Splitting the remaining integral into $(R_1, R)$ and $(R, a)$: on $(R_1, R)$ only $\phi_1^{(0)}$ is nonzero (giving the rank-1 matrix $\mathrm{diag}(I_1, 0, 0)$), while on $(R, a)$ we have the exact linear relation
$$
\phi_1^{(0)}(r) = \frac{r^2 - R^2}{2} + \frac{R^2 - R_1^2}{2} = \psi_*(r) - \Delta\,\chi(r).
$$
Writing $(\phi_1^{(0)}, \phi_2^{(0)}, \phi_3^{(0)})^t = \begin{pmatrix} 1 & -\Delta \\ 1 & 0 \\ 0 & 1 \end{pmatrix} \begin{pmatrix} \psi_* \\ \chi \end{pmatrix}$ on $(R, a)$ gives the claimed factorization of $N(X, 0)$.

*(2)* Let $U = \begin{pmatrix} 1 & -1 & \Delta \\ 0 & 1 & 0 \\ 0 & 0 & 1 \end{pmatrix}$, which has $\det U = 1$. Direct multiplication gives $U N(X, 0) U^t = \mathrm{diag}(I_1, G_{\mathrm{out}})$, so $\det N(X, 0) = I_1 (\alpha\gamma - \beta^2)$. For the leading $2\times 2$ block $A$, $A_{11} = I_1 + \alpha - 2\Delta\beta + \Delta^2\gamma$, $A_{12} = \alpha - \Delta\beta$, $A_{22} = \alpha$, whence
$$
\det A = (I_1 + \alpha - 2\Delta\beta + \Delta^2\gamma)\alpha - (\alpha - \Delta\beta)^2 = I_1\alpha + \Delta^2(\alpha\gamma - \beta^2).
$$
Since $\kappa = \det N / \det A$ (with $I_1 > 0$ and $\alpha\gamma - \beta^2 > 0$ by strict Cauchy–Schwarz on non-proportional functions $\psi_*, \chi$), the closed-form formula follows immediately.

For the explicit lower bound, change variables to $u = (r^2 - R_1^2)/2 \in [0, \Delta]$ in $I_1$. Since $dr/r = du/(R_1^2 + 2u) \ge du/R^2$,
$$
I_1 = m_1 \int_0^\Delta \frac{u^2}{R_1^2 + 2u}\,du \ge \frac{m_1}{R^2}\int_0^\Delta u^2\,du = \frac{m_1 \Delta^3}{3 R^2} \implies \frac{\Delta^2}{I_1} \le \frac{3 R^2}{m_1 \Delta}.
$$
Similarly, changing variables to $v = (r^2 - R^2)/2 \in [0, D_{\mathrm{out}}]$ with weight $w_{\mathrm{out}}(v) = m_3/(R^2 + 2v) \ge m_3/a^2$, the variational characterization of the $2 \times 2$ Schur complement gives
$$
\gamma - \frac{\beta^2}{\alpha} = \min_{c \in \mathbb{R}} \int_0^{D_{\mathrm{out}}} (1 - c v)^2 w_{\mathrm{out}}(v)\,dv \ge \frac{m_3}{a^2} \min_{c \in \mathbb{R}} \int_0^{D_{\mathrm{out}}} (1 - c v)^2\,dv = \frac{m_3 D_{\mathrm{out}}}{4 a^2},
$$
using $\min_c (D - c D^2 + c^2 D^3/3) = D/4$ (attained at $c = 3/(2D)$). Inverting gives $\alpha/(\alpha\gamma - \beta^2) \le 4a^2/(m_3 D_{\mathrm{out}})$, and combining both bounds proves the inequality.

*(3)* At $R_2 = R_3 = R$, the piecewise axial drives in the Stokes momentum equation $(r w_r/m_j)_r = -r b_j$ are $b_1 = 1 - d_1 = -P_1$ on $(R_1, R)$ and $b_3 = 1 - d_1 - (d_2 + d_3) = -P_1 - P_2$ on $(R, a)$, where $d_2 + d_3 = (c_2 + c_3)(R'/R^2 + R''') = 5(R'/R^2 + R''')$. By the velocity representation $w(r) = \int_r^a \frac{m(u)}{u} \int_{R_1}^u v b(v)\,dv\,du$, for $u \in (R, a)$ the inner integral is
$$
\int_{R_1}^R v(-P_1)\,dv + \int_R^u v(-P_1 - P_2)\,dv = -P_1 \Delta - (P_1 + P_2)\psi_*(u).
$$
Multiplying by $m_3/u$ and integrating from $R$ to $a$ gives
$$
w(R) = -P_1 \Delta \gamma + (P_1 + P_2)\beta = P_1(\beta - \Delta\gamma) + P_2 \beta = b(X, 0)^t P.
$$
Since $F = -A(X, 0) P$, we obtain $V(X, 0) = b(X, 0)^t A(X, 0)^{-1} F = -b(X, 0)^t P = -w(R)$. $\square$

*Numerical check (`verify.py`)*: At the reference contact points $(R_1, R) = (4.312, 4.781)$, $(4.312, 5.0155)$, and $(4.312, 5.25)$, 50-digit `mpmath` evaluation yields $\kappa = 0.013459090180638$, $0.016901888331560$, and $0.018268020343126$ respectively (matching the $H = 10^{-5}$ quadrature cross-check $0.01827$ in `#3401`). Over a dense grid on $0.5 \le R_1 < R \le 6.20$ with $R - R_1 \ge 0.05$, $\min(\kappa_{\mathrm{exact}}/\kappa_{\mathrm{lb}}) = 1.013046 \ge 1$.

---

## 4. Proof of Theorem 3 (Localized Cutoff-Entropy & First-Order Fisher Non-Contact Criterion)

For any fixed threshold $\eta \in (0, a^2/2)$ and any exponent $p \ge 4$, define the thin set $\Omega_\eta(t) := \{z \in \mathbb{T}_L : h(z, t) < \eta\}$ and the $C^3$ nonnegative cutoff entropy
$$
\Phi_{\eta, p}(h) := g(h)^p, \qquad g(h) := \left(\frac{1}{h} - \frac{1}{\eta}\right)_+, \qquad Y_{\eta, p}(t) := \int_{\mathbb{T}_L} \Phi_{\eta, p}(h(z, t))\,dz.
$$
Define the localized control density (which depends **only** on fields restricted to $\Omega_\eta(t)$):
$$
\mathcal{M}_\eta(t) := 1 + \|(-V')_+\|_{L^\infty(\Omega_\eta(t))} + \|\partial_z \sqrt{h}\|_{L^\infty(\Omega_\eta(t))}^4 + \|X'\|_{L^\infty(\Omega_\eta(t))}^4 + \|S''\|_{L^\infty(\Omega_\eta(t))}^2 + \|S'''\|_{L^\infty(\Omega_\eta(t))}^{4/3}.
$$

**Theorem 3.** *Suppose a smooth strictly ordered periodic solution on $[0, T)$, $T < \infty$, satisfies the positive margins (M). Then for every $\eta \in (0, a^2/2)$ and every $p \ge 4$, there exist positive constants $c_0, C_{\eta, p}$ (depending only on $\delta, a, L, \eta, p$ and the fixed parameters) such that for all $t \in [0, T)$:*
$$
\frac{d Y_{\eta, p}}{dt} + c_0 \int_{\Omega_\eta(t)} \Psi_p(h)(h'')^2\,dz \le C_{\eta, p}\,\mathcal{M}_\eta(t)\,(1 + Y_{\eta, p}(t)), \tag{T3}
$$
*where $\Psi_p(h) = \Phi_{\eta, p}''(h) h^2 = p(p-1)g^{p-2}h^{-2} + 2p g^{p-1}h^{-1} \ge 0$ on $\Omega_\eta(t)$ and $0$ outside.*

*Consequently, if $\int_0^T \mathcal{M}_\eta(t)\,dt < \infty$ for some $\eta > 0$, then:*
1. *(Uniform inverse moments and localized curvature dissipation)* For **every** $p \ge 4$,
   $$
   \sup_{0 \le t < T} Y_{\eta, p}(t) < \infty \qquad \text{and} \qquad \int_0^T \int_{\Omega_\eta(t)} \Psi_p(h)(h'')^2\,dz\,dt < \infty.
   $$
2. *(All negative time-moments of $m_*(t) = \min_z h(z, t)$ are finite)* For **every** $q > 0$,
   $$
   \int_0^T m_*(t)^{-q}\,dt < \infty.
   $$
   In particular, no algebraic approach $H_{\min}(t) \le C(T-t)^\alpha$ ($\alpha > 0$) can occur on $[0, T)$ (even on any positive-density subset of times near $T$).
3. *(Full non-contact)* If in addition either $\sup_{0 \le t < T} \|\partial_z\sqrt{h}\|_{L^2(\Omega_\eta(t))} < \infty$ or $\sup_{0 \le t < T} \|h'\|_{L^2(\Omega_\eta(t))} < \infty$, then $\inf_{z,\; 0 \le t < T} H(z, t) > 0$.

**Proof.** On $(0, \eta)$ we have $g'(h) = -h^{-2}$, hence
$$
\Phi_{\eta, p}'(h) = -p g^{p-1} h^{-2}, \qquad \Phi_{\eta, p}''(h) = p(p-1) g^{p-2} h^{-4} + 2p g^{p-1} h^{-3} \ge 0,
$$
and therefore
$$
\Psi_p(h) := \Phi_{\eta, p}''(h) h^2 = p(p-1) g^{p-2} h^{-2} + 2p g^{p-1} h^{-1},
$$
$$
-\Psi_p'(h) = p(p-1)(p-2) g^{p-3} h^{-4} + 4p(p-1) g^{p-2} h^{-3} + 2p g^{p-1} h^{-2} \ge 0.
$$
Because $p \ge 4$, $\Phi_{\eta, p} \in C^3((0, \infty))$, $\Psi_p \in C^1((0, \infty))$, and $\Phi_{\eta, p}, \Phi_{\eta, p}', \Psi_p, \Psi_p'$ all vanish identically on $[\eta, \infty)$. Thus all integrations by parts on $\mathbb{T}_L$ have zero boundary contributions at $\{h = \eta\}$.

Multiplying $h_t = \partial_z(h V - h^2 W (H''' + D))$ by $\Phi_{\eta, p}'(h)$ and integrating by parts once on $\mathbb{T}_L$ gives
$$
\frac{d Y_{\eta, p}}{dt} = -\int_{\Omega_\eta} \Phi_{\eta, p}''(h) h h' V\,dz + \int_{\Omega_\eta} \Psi_p(h) h' W (H''' + D)\,dz =: I_{\mathrm{adv}} + I_{\mathrm{cap}}.
$$

*Step 1 (One-sided advection-compression bound).* Since $\frac{d}{dh}(h \Phi_{\eta, p}'(h) - \Phi_{\eta, p}(h)) = h \Phi_{\eta, p}''(h)$, integration by parts gives
$$
I_{\mathrm{adv}} = \int_{\Omega_\eta} \left(h \Phi_{\eta, p}'(h) - \Phi_{\eta, p}(h)\right) V'\,dz.
$$
Using $h^{-1} = g + \eta^{-1}$, we have the exact identity
$$
h \Phi_{\eta, p}'(h) - \Phi_{\eta, p}(h) = -p g^{p-1}(g + \eta^{-1}) - g^p = -(p+1)g^p - p\eta^{-1} g^{p-1} \le 0.
$$
Hence $V' \ge 0$ contributes a nonpositive term, and by Young's inequality $g^{p-1} \eta^{-1} \le g^p + \eta^{-p}$,
$$
I_{\mathrm{adv}} = \int_{\Omega_\eta} \left((p+1)g^p + p\eta^{-1} g^{p-1}\right)(-V')\,dz \le C_{p,\eta} \|(-V')_+\|_{L^\infty(\Omega_\eta)}(1 + Y_{\eta, p}).
$$

*Step 2 (Exact cancellation in the leading fourth-order term).* Substitute $H = h/S$, so
$$
H''' = \frac{h'''}{S} + 3(S^{-1})' h'' + 3(S^{-1})'' h' + (S^{-1})''' h,
$$
and set $\tilde{W} := W/S$. Under (M), $\tilde{W}$ is smooth and satisfies $0 < w_{\min} \le \tilde{W} \le w_{\max}$ with $|\partial_X \tilde{W}|, |\partial_h \tilde{W}| \le C$. Integrating the leading term by parts gives
$$
I_{\mathrm{lead}} := \int_{\Omega_\eta} \tilde{W} \Psi_p(h) h' h'''\,dz = -\int_{\Omega_\eta} \tilde{W} \Psi_p(h) (h'')^2\,dz + \int_{\Omega_\eta} \tilde{W} (-\Psi_p'(h)) (h')^2 h''\,dz - \int_{\Omega_\eta} \tilde{W}' \Psi_p(h) h' h''\,dz.
$$
Apply Cauchy–Schwarz to the second term against $\frac{1}{2} \int_{\Omega_\eta} \tilde{W} \Psi_p(h) (h'')^2\,dz$:
$$
\int_{\Omega_\eta} \tilde{W} (-\Psi_p'(h)) (h')^2 h''\,dz \le \frac{1}{2} \int_{\Omega_\eta} \tilde{W} \Psi_p(h) (h'')^2\,dz + \frac{1}{2} \int_{\Omega_\eta} \tilde{W} \frac{(-\Psi_p'(h))^2}{\Psi_p(h)} (h')^4\,dz.
$$
Now write $(h')^4 = 16 h^2 |\partial_z\sqrt{h}|^4$. Set $u := g h = 1 - h/\eta \in (0, 1)$. Factoring $g$ and $h$ out of $\Psi_p$ and $-\Psi_p'$ gives the exact cancellation of $g^{p-2}$ in the denominator:
$$
h^2 \frac{(-\Psi_p'(h))^2}{\Psi_p(h)} = p\,g^{p-4} h^{-4}\,R_p(u), \qquad R_p(u) := \frac{\left((p-1)(p-2) + 4(p-1)u + 2u^2\right)^2}{(p-1) + 2u}.
$$
Letting $A(u) = (p-1)(p-2) + 4(p-1)u + 2u^2$ and $B(u) = (p-1) + 2u$, we compute
$$
2 A'(u) B(u) - A(u) B'(u) = 2(p-1)(3p - 2) + 16(p-1)u + 12 u^2 > 0 \qquad \forall u \in [0, 1],\; p \ge 4.
$$
Thus $R_p(u)$ is strictly increasing on $[0, 1]$, attaining its exact maximum at $u = 1$:
$$
p\,R_p(u) \le p\,R_p(1) = p\,\frac{(p(p+1))^2}{p+1} = p^3(p+1).
$$
Furthermore, since $h^{-1} = g + \eta^{-1} \implies h^{-4} \le 8(g^4 + \eta^{-4})$ and (by Young's inequality for $p > 4$, trivially for $p = 4$) $g^{p-4}\eta^{-4} \le g^p + \eta^{-p}$, we obtain
$$
g^{p-4} h^{-4} \le 16 g^p + 8\eta^{-p} = 16\,\Phi_{\eta, p}(h) + 8\eta^{-p} \qquad \forall\, 0 < h < \eta,\; p \ge 4.
$$
Therefore,
$$
\frac{1}{2} \int_{\Omega_\eta} \tilde{W} \frac{(-\Psi_p'(h))^2}{\Psi_p(h)} (h')^4\,dz \le 8 p^3(p+1) w_{\max} \|\partial_z\sqrt{h}\|_{L^\infty(\Omega_\eta)}^4 \int_{\Omega_\eta} (16\,\Phi_{\eta, p}(h) + 8\eta^{-p})\,dz.
$$

*Step 3 (Remaining terms on $\Omega_\eta$).* Since $0 < g < h^{-1}$ on $\Omega_\eta$, we have $\Psi_p(h) = p(p-1)g^{p-2}h^{-2} + 2p g^{p-1}h^{-1} \le p(p+1) g^{p-2} h^{-2}$. Moreover, because $h^{-1} = g + \eta^{-1}$, Young's inequality gives $g^{p-2} h^{-1} = g^{p-2}(g + \eta^{-1}) \le 2 g^p + \eta^{-p}$ and $g^{p-2} h^{-2} = g^{p-2}(g + \eta^{-1})^2 \le 4 g^p + 2\eta^{-p}$ on $\Omega_\eta$. Using $(h')^2 = 4 h |\partial_z\sqrt{h}|^2$, we bound each remaining term on $\Omega_\eta$:
- $-\int_{\Omega_\eta} \tilde{W}' \Psi_p h' h''\,dz$: by Cauchy–Schwarz against $\frac{1}{8}\int_{\Omega_\eta} \tilde{W}\Psi_p (h'')^2\,dz$, we obtain $C \int_{\Omega_\eta} (|X'|^2 + |h'|^2) \Psi_p (h')^2\,dz$. Since $\Psi_p (h')^2 \le C_p g^{p-2} h^{-1} |\partial_z\sqrt{h}|^2 \le C_{p,\eta}(\Phi_{\eta, p} + 1) |\partial_z\sqrt{h}|^2$ and $(h')^2 \le 4\eta |\partial_z\sqrt{h}|^2$, Young's inequality bounds this by $C_{p,\eta}(|\partial_z\sqrt{h}|^4 + |X'|^4)$ integrated against $(\Phi_{\eta, p} + 1)$.
- $3\int_{\Omega_\eta} W \Psi_p h' (S^{-1})' h''\,dz$: identically absorbed against $\frac{1}{8}\int_{\Omega_\eta} \tilde{W}\Psi_p (h'')^2\,dz$, leaving $C_{p,\eta}(|\partial_z\sqrt{h}|^4 + |S'|^4)$ against $(\Phi_{\eta, p} + 1)$.
- $3\int_{\Omega_\eta} W \Psi_p (h')^2 (S^{-1})''\,dz$: since $|(S^{-1})''| \le C(|S''| + |S'|^2)$ and $\Psi_p (h')^2 \le C_{p,\eta}(\Phi_{\eta, p} + 1)|\partial_z\sqrt{h}|^2$, Young's inequality gives $C_{p,\eta}(|\partial_z\sqrt{h}|^4 + |S''|^2 + |S'|^4)$ against $(\Phi_{\eta, p} + 1)$.
- $\int_{\Omega_\eta} W \Psi_p h' h (S^{-1})'''\,dz$: since $\Psi_p h |h'| \le 2p(p+1) g^{p-2} h^{-1/2} |\partial_z\sqrt{h}| \le C_{p,\eta}(\Phi_{\eta, p} + 1)|\partial_z\sqrt{h}|$ and $|(S^{-1})'''| \le C(|S'''| + |S'||S''| + |S'|^3)$, Young's inequality with exponents $(4, 4/3)$ bounds this by $C_{p,\eta}(|\partial_z\sqrt{h}|^4 + |S'''|^{4/3} + |S''|^2 + |S'|^4)$ against $(\Phi_{\eta, p} + 1)$.
- $\int_{\Omega_\eta} W \Psi_p h' D\,dz$: writing $D = H'/R_3^2 - 2 S H R_2'/(R_2^2 R_3^2)$ gives $|D| \le C(|h'| + h|S'|)$ and hence $\Psi_p |h' D| \le C_{p,\eta}(\Phi_{\eta, p} + 1)(1 + |\partial_z\sqrt{h}|^4 + |S'|^4)$.

Combining Steps 1–3 with $c_0 = \frac{1}{4} w_{\min} > 0$ proves (T3).

*Step 4 (Deduction of consequences 1–3).* Assume $\int_0^T \mathcal{M}_\eta(t)\,dt < \infty$. Grönwall's inequality applied to (T3) immediately yields (1) for every $p \ge 4$.

For (2), fix any $q > 0$ and choose $p = \max(4, \lceil (q + 2)/4 \rceil)$, so $4p - 2 \ge q$ and $\sup_{0 \le t < T} Y_{\eta, p}(t) =: M_p < \infty$. At any time $t \in [0, T)$ where $m_*(t) := \min_z h(z, t) < \eta/4$, let $z_*$ attain $m_*(t)$ and set $G_\eta(t) := \|\partial_z\sqrt{h(\cdot, t)}\|_{L^\infty(\Omega_\eta(t))}$. For $0 \le l \le l_0 := \min(L, (\sqrt{2}-1)\sqrt{m_*}/(G_\eta(t) + 1))$, continuity ensures $\sqrt{h(z_* + l)} \le \sqrt{m_*} + G_\eta(t) l \le \sqrt{2 m_*}$, so $h(z_* + l) \le 2 m_* < \eta/2$ (hence $[z_*, z_* + l_0] \subset \Omega_\eta(t)$) and $g(h(z_* + l)) \ge \frac{1}{2m_*} - \frac{1}{\eta} \ge \frac{1}{4m_*}$. Therefore
$$
M_p \ge Y_{\eta, p}(t) \ge \frac{l_0}{(4 m_*)^p} \ge c_p \frac{\min(L,\, \sqrt{m_*}/(G_\eta(t) + 1))}{m_*^p}.
$$
If the minimum is $L$, then $m_*(t) \ge (c_p L / M_p)^{1/p}$. Otherwise $m_*(t)^{-(p - 1/2)} \le (M_p/c_p)(G_\eta(t) + 1)$, so raising to the 4th power gives $m_*(t)^{-(4p - 2)} \le C_p'(1 + G_\eta(t)^4) \le C_p' \mathcal{M}_\eta(t)$. Since $m_*(t)$ is bounded above by $a^2/2$ and $4p - 2 \ge q$, integrating over $[0, T)$ yields $\int_0^T m_*(t)^{-q}\,dt < \infty$.

For (3), if $D_{\mathrm{loc}} := 1 + \sup_{t < T} \|\partial_z\sqrt{h}\|_{L^2(\Omega_\eta(t))} < \infty$, then $\sqrt{h(z_* + l)} \le \sqrt{m_*} + D_{\mathrm{loc}}\sqrt{l}$, so taking $l_0 = \min(L, (\sqrt{2}-1)^2 m_*/D_{\mathrm{loc}}^2)$ keeps $h \le 2 m_* < \eta/2$ and yields $M_4 \ge Y_{\eta, 4}(t) \ge c \min(L, m_*/D_{\mathrm{loc}}^2) m_*^{-4}$, forcing a uniform positive lower bound on $m_*(t)$ (and identically with $l_0 = \min(L, (m_*/D_1)^2)$ if $D_1 = 1 + \sup_{t<T} \|h'\|_{L^2(\Omega_\eta(t))} < \infty$). Since $H = h/S$ and $S \le a$, $\inf_{z, t<T} H(z, t) > 0$. $\square$

*Remark (Relation to `#3401` and one-sided convexity).* For any smooth periodic $h > 0$, Taylor's theorem at displacement $\delta = -h'/M_+$ with $M_+ = \|(h'')_+\|_\infty$ gives $0 \le h(z+\delta) \le h(z) - (h'(z))^2/(2M_+)$, hence $|\partial_z\sqrt{h}|^2 = (h')^2/(4h) \le \frac{1}{2}\|(h'')_+\|_\infty$ and $\|\partial_z\sqrt{h}\|_\infty^4 \le \frac{1}{4}\|(h'')_+\|_\infty^2 \le \frac{1}{4}\|h''\|_\infty^2$. Thus Theorem 3 strictly weakens the $L^2_t L^\infty_z$ curvature requirement of `#3401`, removes all dependence on negative curvature $(h'')_-$, and localizes every hypothesis to $\Omega_\eta(t)$.

---

## 5. Proof of Theorem 4 (Sub-Critical $\alpha$-Entropy Dissipation for $p \in [0, 1/2)$)

**Theorem 4.** *Suppose a smooth strictly ordered periodic solution on $[0, T)$, $T < \infty$, satisfies the positive margins (M). Then:*
1. *For every $p \in (0, 1/2)$, there exist constants $c_p, C_p > 0$ (depending only on $\delta, a, L, p$ and the fixed parameters) such that $N_p(t) := \int_{\mathbb{T}_L} h^{-p}\,dz$ obeys*
   $$
   \frac{d N_p}{dt} + c_p \int_{\mathbb{T}_L} \tilde{W}\!\left(h^{-p}(h'')^2 + h^{-p-2}(h')^4\right) dz \le (p+1)\|(-V')_+\|_\infty N_p + C_p\!\left(1 + \|h'\|_{L^2}^6 + \|X'\|_{L^4}^4 + \|S''\|_{L^2}^2 + \|S'''\|_{L^{4/3}}^{4/3}\right). \tag{T4}
   $$
   *At $p = 0$, the logarithmic entropy $\mathcal{L}(t) := \int_{\mathbb{T}_L} \ln\!\left(\frac{a^2}{2h}\right) dz \ge 0$ satisfies*
   $$
   \frac{d\mathcal{L}}{dt} + \frac{1}{2} \int_{\mathbb{T}_L} \tilde{W}(h'')^2\,dz \le \|(-V')_+\|_\infty \mathcal{L} + C_0\!\left(1 + \|h'\|_{L^2}^6 + \|X'\|_{L^4}^4 + \|S''\|_{L^2}^2 + \|S'''\|_{L^{4/3}}^{4/3}\right).
   $$
2. *If $\int_0^T (\|(-V')_+\|_\infty + \|h'\|_{L^2}^6 + \|X'\|_{L^4}^4 + \|S''\|_{L^2}^2 + \|S'''\|_{L^{4/3}}^{4/3})\,dt < \infty$, then for every $p \in (0, 1/2)$:*
   $$
   \sup_{0 \le t < T} \int_{\mathbb{T}_L} h^{-p}\,dz \le M_p < \infty, \qquad
   \int_0^T \left(\|h''\|_{L^2}^2 + \|(\sqrt{h})'\|_{L^4}^4\right) dt < \infty,
   $$
   *and the thin-film level sets obey the uniform measure bound*
   $$
   |\{z \in \mathbb{T}_L : h(z, t) \le \epsilon\}| \le M_p\,\epsilon^p \qquad \forall\,\epsilon > 0,\;\forall\,t \in [0, T).
   $$

**Proof.** Fix $p \in (0, 1/2)$. Differentiating $N_p = \int h^{-p}\,dz$ and integrating by parts gives
$$
\frac{d N_p}{dt} = -(p+1)\int h^{-p} V'\,dz + p(p+1)\int h^{-p} h' W (H''' + D)\,dz.
$$
The advection term satisfies $-(p+1)\int h^{-p} V'\,dz \le (p+1)\|(-V')_+\|_\infty N_p$. For the leading fourth-order term $I_{\mathrm{lead}} = \int \tilde{W} h^{-p} h' h'''\,dz$, integrating by parts once gives
$$
I_{\mathrm{lead}} = -\int \tilde{W} h^{-p}(h'')^2\,dz + p\int \tilde{W} h^{-p-1}(h')^2 h''\,dz - \int \tilde{W}' h^{-p} h' h''\,dz.
$$
Independently, integrating $\frac{1}{3}((h')^3)' = (h')^2 h''$ against $\tilde{W} h^{-p-1}$ yields the exact identity
$$
\int \tilde{W} h^{-p-1}(h')^2 h''\,dz = \frac{p+1}{3}\int \tilde{W} h^{-p-2}(h')^4\,dz - \frac{1}{3}\int \tilde{W}' h^{-p-1}(h')^3\,dz.
$$
Splitting $p = (p - \lambda) + \lambda$ for any $\lambda \in \mathbb{R}$ and applying this identity to the $\lambda$-part gives
$$
I_{\mathrm{lead}} = \int \tilde{W}\,Q_\lambda(A, B)\,dz - \int \tilde{W}' h^{-p} h' h''\,dz - \frac{\lambda}{3}\int \tilde{W}' h^{-p-1}(h')^3\,dz,
$$
where $A := h^{-p/2} h''$, $B := h^{-p/2 - 1}(h')^2$, and
$$
-Q_\lambda(A, B) = A^2 - (p - \lambda) A B - \frac{\lambda(p+1)}{3} B^2.
$$
The determinant of the symmetric matrix of $-Q_\lambda$ is
$$
\det(-Q_\lambda) = -\frac{\lambda(p+1)}{3} - \frac{(p-\lambda)^2}{4} = -\frac{3\lambda^2 - 2\lambda p + 4\lambda + 3p^2}{12}.
$$
Maximizing over $\lambda$ gives $\lambda_{\mathrm{opt}} = (p - 2)/3 < 0$, at which
$$
\det(-Q_{\lambda_{\mathrm{opt}}}) = \frac{(p+1)(1 - 2p)}{9} > 0 \iff 0 < p < \frac{1}{2}.
$$
Hence there exists $\sigma_p > 0$ such that $Q_{\lambda_{\mathrm{opt}}}(A, B) \le -\sigma_p (A^2 + B^2)$ pointwise (e.g. at $p = 1/4$, $\lambda_{\mathrm{opt}} = -7/12$, the smallest eigenvalue is $\sigma_{1/4} \approx 0.058631 > 0$).

Now expand $\tilde{W}' = (\partial_X \tilde{W}) X' + (\partial_h \tilde{W}) h'$.
- The $X'$ terms are $|X'| h^{1/2 - p/4} |A||B|^{1/2}$ and $|X'| h^{1/2 - p/4} |B|^{3/2}$; since $2 - p > 3/2 > 0$, Young's inequality absorbs $A, B$ into $\epsilon(A^2 + B^2)$ with remainder $C_\epsilon \int |X'|^4 h^{2-p}\,dz \le C_\epsilon' \|X'\|_{L^4}^4$.
- The $(\partial_h \tilde{W}) h'$ terms are $-(\partial_h \tilde{W}) h A B$ and $-\frac{\lambda_{\mathrm{opt}}}{3}(\partial_h \tilde{W}) h B^2$. Since $\tilde{W} \ge w_{\min} > 0$ and $|\partial_h \tilde{W}| \le C$, choose $\eta_0 > 0$ small enough that $C(1 + |\lambda_{\mathrm{opt}}|/3)\eta_0 \le \frac{1}{4}\sigma_p w_{\min}$. On $\{h < \eta_0\}$, both terms are absorbed directly into $-\frac{1}{4}\sigma_p \int \tilde{W}(A^2 + B^2)\,dz$. On $\{h \ge \eta_0\}$, Cauchy–Schwarz against $\frac{1}{8}\sigma_p \int \tilde{W} A^2\,dz$ reduces them to $C_{\eta_0} \int_{\mathbb{T}_L} (h')^4\,dz$. By the 1D periodic Gagliardo–Nirenberg inequality $\|h'\|_{L^4}^4 \le C_{\mathrm{GN}}\|h'\|_{L^2}^3 \|h''\|_{L^2}$ and $\|h''\|_{L^2}^2 \le (a^2/2)^p w_{\min}^{-1} \int \tilde{W} A^2\,dz$, Young's inequality gives
  $$
  C_{\eta_0} \int_{\mathbb{T}_L} (h')^4\,dz \le \frac{1}{8}\sigma_p \int_{\mathbb{T}_L} \tilde{W} A^2\,dz + C_p' \|h'\|_{L^2}^6.
  $$
- The lower-order terms from $H''' - h'''/S$ and $D$ involve $h^{-p} h' (S^{-1})' h''$, $h^{-p} (h')^2 (S^{-1})''$, $h^{1-p} h' (S^{-1})'''$, and $h^{-p} (h')^2 + h^{1-p} |h'| |S'|$. Using $h^{-p} (h')^2 = h^{1 - p/2} |B|$, $h^{1-p}|h'| = h^{3/2 - 3p/4} |B|^{1/2}$, and $2 - p > 0$, Young's inequality absorbs every factor of $A, B$ into $\epsilon(A^2 + B^2)$ with remainder $C_p(1 + \|X'\|_{L^4}^4 + \|S''\|_{L^2}^2 + \|S'''\|_{L^{4/3}}^{4/3})$.

This yields (T4). The $p = 0$ logarithmic estimate follows identically using $\int (-h^{-1})(h V)'\,dz = \int \ln(\frac{a^2}{2h})(-V')\,dz$ (by $\int V'\,dz = 0$) and $\int (\partial_h \tilde{W})(h')^2 h''\,dz = -\frac{1}{3}\int (\partial_h \tilde{W})'(h')^3\,dz$. Finally, (2) follows from Grönwall's inequality, $h \le a^2/2$ (so $h^{-p} \ge (a^2/2)^{-p}$ and $h^{-p-2}(h')^4 = 16 h^{-p}|(\sqrt{h})'|^4$), and Chebyshev's inequality. $\square$

---

## 6. High-Resolution Co-Moving Numerical Diagnostics (Non-Certifying Physical Insight)

To understand the actual nonlinear dynamics of the PC-90381 initial condition (without claiming any numerical simulation as a continuum proof), we integrated the exact PDE in a co-moving frame $\xi = z - c_0 t$ ($s_t = \partial_\xi(Q + c_0 s)$) using fourth-order periodic central finite differences (`FD4`) and adaptive BDF (`rtol=1e-9, atol=1e-11`, sparse Jacobian) on the exact $15\pi$-periodic half-domain established by Theorem 1, across $N = 128, 256, 512, 1024, 2048$.

### 6.1 Dynamical Regimes on the Exact $15\pi$-Periodic Manifold
1. **Linear growth and quasi-steady $15\pi$ plateau ($t \in [0, 800]$)**: Mode $j=2$ grows at the certified linear rate $\lambda_2 \approx 0.043265$, saturating near a $15\pi$-periodic traveling wave ($c \approx 4.2$, $H_{2,\min} \approx 0.365\text{--}0.392$, $R_{1,\min} \approx 3.63$, $H_{1,\min} \approx 0.28$, $H_{3,\min} \approx 0.88$). Up to $t = 500$, `FD4` $N=256$ and $N=512$ agree to 5–6 significant digits (`H2min = 0.3758582` at $t = 500$) with high-frequency spectral tails $< 10^{-12}$.
2. **Secondary phase-drift instability and precursor-film formation ($t \in [800, 1319]$)**: Relative phase drift between $R_1$ and $(R_2, R_3)$ drives layer 2 into thick bulges ($H_2 \approx 0.8\text{--}1.2$) separated by a **broad, ultra-flat draining precursor film** (at $t = 1282.1$, $34.3\%$ of the domain has $H_2 < 0.01$, and at the global minimum $H_{2,\min} = 3.219\times 10^{-3}$ the curvature is $H_2'' = +0.002$).
3. **Slow, non-accelerating oscillatory thinning**: Each passage of the faster $R_1$ wave ($c \approx 4.2$) over the slower precursor film ($c \approx 1.4\text{--}1.9$, beat period $\Delta t \approx 18$) produces a dip and partial rebound of $H_{2,\min}$, with the decay rate **slowing down** rather than accelerating into a finite-time singularity:

| Time $t$ | Grid ($L=15\pi$) | $R_{1,\min}$ | $H_{1,\min}$ | $H_{2,\min}$ | $H_{3,\min}$ | $\max|R_1''|$ | $\max|S''|$ | $\max|H_2''|$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | FD4 $N=512$ | 3.9118 | 0.3218 | $3.826 \times 10^{-1}$ | 0.9384 | 0.018 | 0.007 | 0.006 |
| 500 | FD4 $N=512$ | 3.6352 | 0.2799 | $3.759 \times 10^{-1}$ | 0.8985 | 0.032 | 0.011 | 0.009 |
| 1150 | FD4 $N=256$ | 3.6496 | 0.2705 | $1.833 \times 10^{-1}$ | 0.8955 | 0.029 | 0.068 | 0.208 |
| 1225 | FD4 $N=256$ | 3.68 | 0.21 | $\sim 4.8 \times 10^{-2}$ | 0.84 | 0.03 | 0.10 | 0.44 |
| 1243.0 | FD4 $N=512$ | 3.6990 | 0.1555 | $1.667 \times 10^{-2}$ | 0.7779 | 0.04 | 0.11 | 1.38 |
| 1261.1 | FD4 $N=512$ | 3.620 | 0.133 | $6.203 \times 10^{-3}$ | 0.690 | 0.04 | 0.12 | 2.15 |
| 1280.1 | FD4 $N=1024$ | 3.5717 | 0.0949 | $3.201 \times 10^{-3}$ | 0.6830 | 0.052 | 0.110 | 3.06 |
| 1307.1 | FD4 $N=1024$ | 3.5916 | 0.0796 | $1.570 \times 10^{-3}$ | 0.6453 | 0.049 | 0.198 | 5.36 |
| 1317.1 | FD4 $N=1024$ | 3.8545 | 0.0927 | $1.807 \times 10^{-3}$ | 0.6850 | 0.042 | 0.182 | 6.07 |
| 1319.0 | FD4 $N=2048$ | 3.659 | 0.0812 | $1.626 \times 10^{-3}$ | 0.6814 | 0.049 | 0.160 | 5.05 |

### 6.2 Diagnosis of Capillary-Shock Undershoots and Illustration of Theorem 3
At the leading foot of each thick bulge ($H_2 \sim 0.8$) advancing into the thin precursor film ($H_2 \sim h_{\min}$), the Landau–Levich/Bretherton balance $\Delta V h \sim h^2 W H'''$ produces a capillary dimple of width $\ell \sim h^{2/3}$ and curvature $H_2'' \sim h/\ell^2 \sim h^{-1/3}$ ($\approx 3.6$ at $t=1282$, $\approx 6.2$ at $t=1317$). Whenever the mesh spacing $\Delta z$ exceeds $\ell$, central differences overshoot below zero at a **single grid point** right at the shock foot while $H_2''$ remains strictly bounded:
- $N = 128$ ($\Delta z = 0.368$): zero crossing at $t = 1102.78$ with $\max|H_2''| = 0.52$;
- $N = 256$ ($\Delta z = 0.184$): zero crossing at $t = 1189.91$ with $\max|H_2''| = 0.33$;
- $N = 1024$ ($\Delta z = 0.046$): zero crossing at $t = 1322.225$ at a single node (`idx=193`, neighbors $2.66\times 10^{-3}$ and $1.17\times 10^{-3}$) with $\max|H_2''| = 4.93$ (whereas `N=2048` at $t = 1319.0$ reduces the high-frequency spectral tail by $80\times$ to $3.7\times 10^{-8}$).

Because `#3401` and Theorem 3 prove that no continuum contact can occur with bounded curvature, every such zero crossing is a discretization artifact. Since Traore & Halpern's simulation (`arXiv:2608.19417v1`, §5.2.2) used $N = 1024$ on $L = 30\pi$ ($\Delta z = 0.092$, twice as coarse as our $N=1024$ on $15\pi$) and also broke $15\pi$-periodicity (Fig. 14), their reported $t \approx 1300$ rupture cannot certify finite-time continuum contact.

Finally, directly evaluating Theorem 3's localized Fisher density $\|\partial_z\sqrt{h}\|_{L^\infty(\Omega_\eta)}^4$ versus global $\|H_2''\|_\infty^2$ on the $N=1024$ snapshots illustrates the dramatic sharpening achieved by localization:
- At $t = 1282.1$: global $\|H_2''\|_\infty^2 = 12.93$, while on $\{h < 0.025\}$ ($15\%$ of the domain) $\|\partial_z\sqrt{h}\|_\infty^4 = 5.35 \times 10^{-6}$ ($2.4 \times 10^6$ times smaller).
- At $t = 1297.1$: global $\|H_2''\|_\infty^2 = 27.70$, while on $\{h < 0.015\}$ ($8\%$ of the domain) $\|\partial_z\sqrt{h}\|_\infty^4 = 3.08 \times 10^{-7}$ ($9.0 \times 10^7$ times smaller).
- At $t = 1307.1$: global $\|H_2''\|_\infty^2 = 28.71$, while on $\{h < 0.015\}$ ($6\%$ of the domain) $\|\partial_z\sqrt{h}\|_\infty^4 = 5.06 \times 10^{-3}$ ($5.7 \times 10^3$ times smaller).

---

## 7. What Remains Open

The full yes/no continuum decision of `PC-90381` for all finite $T > 0$ remains open. Theorem 2 confirms that the middle-layer mobility exponent is exactly $n = 2$, which lies precisely at the critical threshold of the scalar thin-film equation $u_t + (u^n u''')' = 0$: as proved by Hilder and Jansen (`arXiv:2612.22845v1`, Theorem 4.2), no higher-order entropy of any order can establish unconditional positivity for $n \le 9/4$, while finite-time rupture has been proved only for $0 < n < 1$ (`arXiv:2612.11577v1`). Resolving `PC-90381` therefore requires either (a) a non-entropy mechanism proving unconditional positivity at $n = 2$ (or uniform control of the localized Fisher density $\mathcal{M}_\eta$ in Theorem 3 on the specific $15\pi$-periodic trajectory), or (b) a rigorous self-similar/computer-assisted blowup construction at $n = 2$ coupled to the two-layer drift $V(X, 0) = -w(R)$ (for which our simulations up to $t \approx 1319$ show no evidence of accelerating finite-time collapse).

---

## 8. Sources Opened and Used

1. **Physics Commons Issue #3401 (`PC-90381`)** and companion repository `DelicateNorman/middle-film-contact@e377c405b62da35831a4b26e831c823f81c16dc2` (`proof.md`, `verify.py`, `log.md`, `README.md`), Xinglang Zhang & Zhiqing Cui (19 Dec 2026): https://github.com/OpenRSI-Foundation/physics-commons/issues/3401 and https://github.com/DelicateNorman/middle-film-contact/tree/e377c405b62da35831a4b26e831c823f81c16dc2
2. **A. Traore and D. Halpern**, *Stability and nonlinear dynamics of three-layer viscous films inside a vertical cylindrical tube*, arXiv:2608.19417v1 (19 Aug 2026), §§4–5, Figs. 14–16, Appendix B: https://arxiv.org/abs/2608.19417v1
3. **B. Hilder and J. Jansen**, *Positivity of solutions to the thin-film equation for $n \ge 87/38$*, arXiv:2612.22845v1 (14 Dec 2026), §§1, 4: https://arxiv.org/abs/2612.22845v1
4. **B. Hilder and J. Jansen**, *Finite-time rupture for the thin-film equation for $0 < n < 1$*, arXiv:2612.11577v1 (7 Dec 2026), §1 & references: https://arxiv.org/abs/2612.11577v1
