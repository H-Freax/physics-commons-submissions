# PC-90381: Exact Subharmonic Invariance, Closed-Form Contact Mobility, Localized Cutoff-Entropy Non-Contact Criteria, and Sub-Critical $\alpha$-Entropy Dissipation for Three-Layer Draining Cylindrical Films

**Problem**: `PC-90381` — *Does only the middle liquid layer rupture in finite time in a draining tube benchmark?* ([OpenRSI Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90381), Issue [#3401](https://github.com/OpenRSI-Foundation/physics-commons/issues/3401))  
**Claim**: **Partial result** (four rigorous analytical theorems complementing the proposer baseline in `#3401` and accepted concurrent submission `#3584`, plus a self-contained reproducible fourth-order co-moving finite-difference verification on $t \in [0, 200]$ corroborating $15\pi$-periodicity preservation, area conservation, and mesh convergence; the full continuum yes/no decision for all finite $T > 0$ remains open due to the critical $n = 2$ thin-film mobility barrier).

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

We establish four rigorous analytical advances complementing `#3401` and accepted concurrent submission `#3584`, all verified symbolically and numerically by `submission/verify.py`:

1. **Theorem 1 (Uniqueness and Exact $15\pi$-Periodicity Reduction)**: Any smooth $30\pi$-periodic strictly ordered solution on $[0, T)$ with the PC-90381 initial data is unique on $[0, T)$ and satisfies $R(z + 15\pi, t) = R(z, t)$ identically for all $t \in [0, T)$. All odd harmonics $j \in 2\mathbb{Z}+1$ (including five of the ten linearly unstable modes, $j = 1, 3, 5, 7, 9$) vanish identically on any smooth strictly ordered continuum trajectory. Under the continuum hypotheses that the exact PC-90381 PDE admits a smooth strictly ordered solution up to the simulation time and that the numerical scheme targets the same PDE and $15\pi$-periodic initial data (see Section 6.2), any single-trough asymmetric profile such as Traore & Halpern's Fig. 14 (`arXiv:2608.19417v1`, p. 25) must have departed from the exact continuum manifold via symmetry breaking (or reflects a different equation/perturbation).
2. **Theorem 2 (Exact Closed-Form Contact Mobility, $m_2$-Independence, Global Two-Sided Analytic Equivalence, and Two-Layer Identification)**: At contact $R_2 = R_3 = R$, the normalized mobility matrix admits an exact inner/outer orthogonal decomposition yielding the closed-form Schur complement
   $$
   \kappa(R_1, R) = \left(\frac{\alpha}{\alpha\gamma - \beta^2} + \frac{\Delta^2}{I_1}\right)^{-1},
   $$
   which is **completely independent of the middle-layer viscosity ratio $m_2$**, and satisfies the exact global two-sided equivalence across the entire open ordered simplex $0 < R_1 < R < a$:
   $$
   \kappa_{\mathrm{lb}}(R_1, R) < \kappa(R_1, R) < \left(\frac{3}{2} + \frac{2 m_1}{m_3}\right)\kappa_{\mathrm{lb}}(R_1, R) = \frac{5}{2}\,\kappa_{\mathrm{lb}}(R_1, R), \qquad \kappa_{\mathrm{lb}}(R_1, R) := \left(\frac{4a^2}{m_3 D_{\mathrm{out}}} + \frac{3R^2}{m_1 \Delta}\right)^{-1},
   $$
   with sharp global infimum $1$ (attained as $R_1 \uparrow R \uparrow a$) and sharp global supremum $\frac{5}{2}$ (attained as $R_1/R \to 0^+, R/a \to 0^+$). At $(R_1, R) = (1.5625, 3.125)$, $\kappa/\kappa_{\mathrm{lb}} = 1.606014$; at the benchmark reference contact radii $(4.312, 4.781\text{--}5.25)$, $\kappa/\kappa_{\mathrm{lb}} \in [1.1252, 1.1701]$; and on the benchmark compact box ($R_1 \in [3.5, 4.7]$, $R \in [4.75, 5.6]$, $R - R_1 \ge 0.05$, containing the reproduced Section 6.1 trajectory), $\kappa/\kappa_{\mathrm{lb}} \in [1.0158, 1.2658]$. Moreover, for every $h > 0$, the outer flux and fixed-flux drift satisfy the exact coupling identities $F = -A(X, h) P - \frac{5}{4} h(H''' + D) b(X, h)$ and $V_{\mathrm{flux}} = b^t A^{-1} F = -b^t P - \frac{5}{4} h(H''' + D)(b^t A^{-1} b)$. Evaluated algebraically at a smoothly coalesced interface $R_2 = R_3 = R$ ($h = 0$) with two-layer drives $P^{(0)}$, the reduced two-layer system with viscosities $(m_1, m_3) = (1/2, 1)$ and combined interface tension $c_2 + c_3 = 5$ has cumulative flux $F^{(0)} = -A(X_0, 0) P^{(0)}$ and interfacial velocity $w(R) = b(X_0, 0)^t P^{(0)}$, giving $-b(X_0, 0)^t P^{(0)} = b(X_0, 0)^t A(X_0, 0)^{-1} F^{(0)} = -w(R)$. In a contact limit $h \downarrow 0$ with $(R_1, R_2, R_3) \to (R_1^{(0)}, R^{(0)}, R^{(0)})$, $V_{\mathrm{drive}} = -b^t P \to -w(R^{(0)})$ holds under convergence to compatible two-layer drives $P \to P^{(0)}$ (H1), whereas $F \to F^{(0)}$ and $V_{\mathrm{flux}} \to -w(R^{(0)})$ hold if and only if $h(H''' + D) \to 0$ (H2) also holds (since $b(X_0, 0)^t A(X_0, 0)^{-1} b(X_0, 0) = \gamma - \kappa > 0$).
3. **Theorem 3 (Localized Cutoff-Entropy and First-Order Fisher Non-Contact Criterion)**: For every threshold $\eta > 0$ and every $p \ge 4$, the cutoff entropy $Y_{\eta, p}(t) = \int_{\mathbb{T}_L} (\frac{1}{h} - \frac{1}{\eta})_+^p\,dz$ satisfies an exact cancellation identity (with sharp dimensionless constant $p^3(p+1)$) giving a differential inequality supported **exclusively on the thin set** $\Omega_\eta(t) = \{z : h(z, t) < \eta\}$:
   $$
   \frac{d Y_{\eta, p}}{dt} + c_0 \int_{\Omega_\eta(t)} \Psi_p(h)(h'')^2\,dz \le C_{\eta, p}\,\mathcal{M}_\eta(t)\,(1 + Y_{\eta, p}(t)),
   $$
   where $\mathcal{M}_\eta(t) = 1 + \|(-V')_+\|_{L^\infty(\Omega_\eta)} + \|\partial_z\sqrt{h}\|_{L^\infty(\Omega_\eta)}^4 + \|X'\|_{L^\infty(\Omega_\eta)}^4 + \|S''\|_{L^\infty(\Omega_\eta)}^2 + \|S'''\|_{L^\infty(\Omega_\eta)}^{4/3}$. Section 4.1 gives an explicit apples-to-apples comparison with `#3401` and `#3584`: Theorem 3 is not a blanket strict strengthening of either result, because `#3401` Version 1 avoids $S'''$ and both versions of `#3401` (as well as `#3584`) yield full intermittent non-contact $\inf H > 0$ without an extra localized $H^1$/Fisher energy assumption (via global energy/dissipation functionals), and `#3584` eliminates $V', S'', S'''$ entirely with a quantitative logarithmic obstruction. Conversely, Theorem 3 spatially localizes all hypotheses strictly to $\Omega_\eta(t) = \{h < \eta\}$—localizing `#3584`'s gap-weighted slope $\|H'/\sqrt{H}\|_\infty$ via $2\partial_z\sqrt{h} = \sqrt{S}(H'/\sqrt{H}) + (S'/\sqrt{S})\sqrt{H}$—uses only the one-sided compressive part $(-V')_+$, eliminates $H''$ in favor of $\|\partial_z\sqrt{h}\|_{L^\infty(\Omega_\eta)}^4$, and from $\int_0^T \mathcal{M}_\eta(t)\,dt < \infty$ alone yields $\int_0^T m_*(t)^{-q}\,dt < \infty$ for every $q > 0$ (excluding continuous power-law thinning $H_{\min}(t) \le C(T-t)^\alpha$ without any global energy bound), plus full pointwise non-contact $\inf_{z, t<T} H > 0$ whenever localized $H^1$ or Fisher energy $\sup_{t<T} (\|h'\|_{L^2(\Omega_\eta)} \text{ or } \|\partial_z\sqrt{h}\|_{L^2(\Omega_\eta)}) < \infty$ holds.
4. **Theorem 4 (Sub-Critical Bernis–Friedman $\alpha$-Entropy Dissipation for $p \in [0, 1/2)$ and Exclusion of Broad-Film Finite-Time Collapse)**: By an optimal weighted integration-by-parts quadratic form (positive definite precisely for $0 < p < 1/2$, with optimal determinant $\frac{(p+1)(1-2p)}{9}$ matching the classical scalar $n=2$ threshold $\alpha = -3/2$), the fourth-order capillary operator is strictly dissipative without **any** $L^\infty$ derivative bound on $h$. Under (M), finiteness of $\int_0^T (\|(-V')_+\|_\infty + \|h'\|_{L^2}^6 + \|X'\|_{L^4}^4 + \|S''\|_{L^2}^2 + \|S'''\|_{L^{4/3}}^{4/3})\,dt$ implies $\sup_{t<T} \int h^{-p}\,dz < \infty$ and $\int_0^T (\|h''\|_{L^2}^2 + \|(\sqrt{h})'\|_{L^4}^4)\,dt < \infty$ for all $p \in (0, 1/2)$, and hence the uniform measure bound $|\{z : h(z, t) \le \epsilon\}| \le C_p \epsilon^p$, ruling out uniform finite-time drainage of a broad flat precursor film without blowup of those lower-order norms.

Finally, Section 6.1 documents the self-contained fourth-order co-moving finite-difference (`FD4`) BDF verification executed directly by `submission/verify.py` on $t \in [0, 200]$ (reproducing the linear mode-$2$ growth rate $\lambda_2 = 0.04326505$, area conservation to $4.30 \times 10^{-13}$, mesh convergence between $N=128$ and $N=256$ on $L=15\pi$ to $1.17 \times 10^{-6}$, and $15\pi$-periodicity preservation on $L=30\pi$ to $3.07 \times 10^{-9}$). Numerical claims in this submission are strictly restricted to this reproducible $t \in [0, 200]$ suite; Section 6.2 enumerates explicitly all continuum hypotheses required to invoke Theorems 1–4 when interpreting any finite-grid simulation.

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
2. *(Closed-form Schur complement and sharp global two-sided equivalence)* The reduced mobility $\kappa = d_0 - b^t A^{-1} b$ at contact equals
   $$
   \kappa(R_1, R) = \frac{I_1(\alpha\gamma - \beta^2)}{I_1\alpha + \Delta^2(\alpha\gamma - \beta^2)} = \left(\frac{\alpha}{\alpha\gamma - \beta^2} + \frac{\Delta^2}{I_1}\right)^{-1}.
   $$
   Defining the explicit elementary lower bound
   $$
   \kappa_{\mathrm{lb}}(R_1, R) := \left(\frac{4a^2}{m_3 D_{\mathrm{out}}} + \frac{3R^2}{m_1 \Delta}\right)^{-1} > 0,
   $$
   the ratio $\kappa(R_1, R)/\kappa_{\mathrm{lb}}(R_1, R)$ satisfies the strict, sharp global two-sided bound across the entire open ordered simplex $0 < R_1 < R < a$:
   $$
   1 < \frac{\kappa(R_1, R)}{\kappa_{\mathrm{lb}}(R_1, R)} < \frac{3}{2} + \frac{2 m_1}{m_3} \qquad \left(= \frac{5}{2} \text{ for } m_1 = \tfrac{1}{2},\; m_3 = 1\right),
   $$
   with exact infimum $1$ (attained as $R_1 \uparrow R \uparrow a$) and exact supremum $\frac{3}{2} + \frac{2 m_1}{m_3}$ (attained as $R_1/R \to 0^+$ and $R/a \to 0^+$).
3. *(Pre-limit flux/drift coupling, algebraic two-layer evaluation at a coalesced interface, and explicit contact-limit hypotheses)*
   - *(a) Pre-limit identities for $h > 0$*: On the strictly ordered region $0 < R_1 < R_2 < R_3 < a$, with outer drives $P = (d_1 - 1,\, d_2 + d_3)^t$, middle-layer pressure jump $p = (d_3 - d_2)/2 = \frac{5}{4}(H''' + D)$, and outer flux $F = (B Q)_{1:2}$, the fixed-drive drift $V_{\mathrm{drive}} := -b(X, h)^t P$ and fixed-flux drift $V_{\mathrm{flux}} := b(X, h)^t A(X, h)^{-1} F$ satisfy the exact identities
     $$
     F = -A(X, h) P - \frac{5}{4}\, h(H''' + D)\, b(X, h),
     $$
     $$
     V_{\mathrm{flux}} = -b(X, h)^t P - \frac{5}{4}\, h(H''' + D)\,\left(b(X, h)^t A(X, h)^{-1} b(X, h)\right).
     $$
   - *(b) Algebraic evaluation at a smoothly coalesced interface ($h = 0$)*: For any smooth two-layer radial profile $(R_1, R)$ with $0 < R_1 < R < a$, $X_0 = (R_1^2/2, R^2/2)^t$, viscosities $(m_1, m_3) = (1/2, 1)$, and combined interface tension $c_2 + c_3 = 5$ at $r = R$, define the compatible two-layer drive vector
     $$
     P^{(0)} := \begin{pmatrix} c_1\!\left(\frac{R_1'}{R_1^2} + R_1'''\right) - 1 \\ (c_2 + c_3)\!\left(\frac{R'}{R^2} + R'''\right) \end{pmatrix}.
     $$
     Then the reduced two-layer Stokes flow with piecewise drives $b_1 = -P_1^{(0)}$ on $(R_1, R)$ and $b_3 = -(P_1^{(0)} + P_2^{(0)})$ on $(R, a)$ has cumulative volumetric fluxes $F^{(0)} = (\int_{R_1}^a r w\,dr,\, \int_R^a r w\,dr)^t = -A(X_0, 0) P^{(0)}$ and interfacial axial velocity $w(R) = b(X_0, 0)^t P^{(0)}$, whence the algebraic evaluation at $h = 0$ satisfies identically
     $$
     -b(X_0, 0)^t P^{(0)} = b(X_0, 0)^t A(X_0, 0)^{-1} F^{(0)} = -w(R).
     $$
   - *(c) Contact limit $h \downarrow 0$*: Along any family (or trajectory limit) of smooth strictly ordered three-layer states with $(R_1, R_2, R_3) \to (R_1^{(0)}, R^{(0)}, R^{(0)})$ where $0 < R_1^{(0)} < R^{(0)} < a$ ($X \to X_0$, $h \downarrow 0$):
     - If the outer drives converge to the compatible two-layer drives of a smooth coalesced profile $(R_1^{(0)}, R^{(0)})$,
       $$
       P = (d_1 - 1,\, d_2 + d_3)^t \longrightarrow P^{(0)}, \tag{H1}
       $$
       then $V_{\mathrm{drive}} = -b(X, h)^t P \to -w(R^{(0)})$. (Since $R_2''' + R_3''' = 2 S'''$ and $R_2'/R_2^2 + R_3'/R_3^2 = (2 S'(S^2 + H^2/4) - H S H')/(S^2 - H^2/4)^2$, (H1) holds whenever $R_1', R_1''', S', S'''$ converge to $(R_1^{(0)})', (R_1^{(0)})''', (R^{(0)})', (R^{(0)})'''$ and $H H' \to 0$.)
     - If in addition the middle-layer pressure-jump coupling vanishes,
       $$
       h(H''' + D) \longrightarrow 0, \tag{H2}
       $$
       then the outer flux and fixed-flux drift velocity both reduce to the two-layer values:
       $$
       F \longrightarrow F^{(0)} = -A(X_0, 0) P^{(0)}, \qquad V_{\mathrm{flux}} = b(X, h)^t A(X, h)^{-1} F \longrightarrow -w(R^{(0)}).
       $$
       Moreover, because $b(X_0, 0)^t A(X_0, 0)^{-1} b(X_0, 0) = \gamma - \kappa(R_1^{(0)}, R^{(0)}) = \frac{I_1 \beta^2 + \Delta^2\gamma(\alpha\gamma - \beta^2)}{I_1\alpha + \Delta^2(\alpha\gamma - \beta^2)} > 0$ on the entire open simplex $0 < R_1^{(0)} < R^{(0)} < a$, once (H1) holds, condition (H2) is **both necessary and sufficient** for $F \to F^{(0)}$ and for $V_{\mathrm{flux}} \to -w(R^{(0)})$.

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

For the two-sided comparison with $\kappa_{\mathrm{lb}}$, write $\kappa^{-1} = T_{\mathrm{out}} + T_{\mathrm{in}}$ and $\kappa_{\mathrm{lb}}^{-1} = L_{\mathrm{out}} + L_{\mathrm{in}}$, where $T_{\mathrm{out}} = \alpha/(\alpha\gamma - \beta^2)$, $T_{\mathrm{in}} = \Delta^2/I_1$, $L_{\mathrm{out}} = 4a^2/(m_3 D_{\mathrm{out}})$, and $L_{\mathrm{in}} = 3R^2/(m_1 \Delta)$. In the inner annulus, set $x := (R_1/R)^2 \in (0, 1)$ and $u = \Delta s$ ($s \in [0, 1]$), so $R_1^2 + 2u = R^2(x + (1-x)s)$ and
$$
I_1 = m_1 \int_0^\Delta \frac{u^2}{R_1^2 + 2u}\,du = \frac{m_1 \Delta^3}{R^2}\int_0^1 \frac{s^2}{x + (1-x)s}\,ds.
$$
For all $x, s \in (0, 1)$, we have $s < x + (1-x)s < 1$ (since $x(1-s) > 0$) and $(1-x)s < x + (1-x)s$. Integrating each inequality yields:
- $I_1 > \frac{m_1 \Delta^3}{3 R^2} \implies T_{\mathrm{in}} < L_{\mathrm{in}}$;
- $I_1 < \frac{m_1 \Delta^3}{R^2}\int_0^1 s\,ds = \frac{m_1 \Delta^3}{2 R^2} \implies L_{\mathrm{in}} < \frac{3}{2} T_{\mathrm{in}}$;
- $I_1 < \frac{m_1 \Delta^3}{R^2(1-x)}\int_0^1 s\,ds = \frac{m_1 \Delta^2}{4}$ (using $\Delta = \frac{1}{2}R^2(1-x)$), hence $T_{\mathrm{in}} = \frac{\Delta^2}{I_1} > \frac{4}{m_1}$.

For the outer annulus, changing variables to $v = (r^2 - R^2)/2 \in [0, D_{\mathrm{out}}]$ with weight $w_{\mathrm{out}}(v) = m_3/(R^2 + 2v) \in (m_3/a^2, m_3/R^2)$ on $(0, D_{\mathrm{out}})$, the variational characterization of the $2 \times 2$ Schur complement gives
$$
\gamma - \frac{\beta^2}{\alpha} = \min_{c \in \mathbb{R}} \int_0^{D_{\mathrm{out}}} (1 - c v)^2 w_{\mathrm{out}}(v)\,dv.
$$
Using $w_{\mathrm{out}}(v) > m_3/a^2$ on $[0, D_{\mathrm{out}})$ and $\min_c \int_0^{D_{\mathrm{out}}} (1 - c v)^2\,dv = D_{\mathrm{out}}/4$ (attained at $c = 3/(2 D_{\mathrm{out}})$) gives $\gamma - \beta^2/\alpha > m_3 D_{\mathrm{out}}/(4 a^2)$, hence $T_{\mathrm{out}} < L_{\mathrm{out}}$. Conversely, evaluating the minimum at the trial value $c = 3/(2 D_{\mathrm{out}})$ and using $w_{\mathrm{out}}(v) < m_3/R^2$ on $(0, D_{\mathrm{out}}]$ gives $\gamma - \beta^2/\alpha < m_3 D_{\mathrm{out}}/(4 R^2)$, so
$$
T_{\mathrm{out}} > \frac{4 R^2}{m_3 D_{\mathrm{out}}} = \frac{4(a^2 - 2 D_{\mathrm{out}})}{m_3 D_{\mathrm{out}}} = L_{\mathrm{out}} - \frac{8}{m_3} \implies L_{\mathrm{out}} < T_{\mathrm{out}} + \frac{8}{m_3}.
$$
Combining the inequalities and using $\frac{8}{m_3} < \frac{2 m_1}{m_3} T_{\mathrm{in}}$ yields, for all $0 < R_1 < R < a$,
$$
T_{\mathrm{out}} + T_{\mathrm{in}} < L_{\mathrm{out}} + L_{\mathrm{in}} < T_{\mathrm{out}} + \left(\frac{3}{2} + \frac{2 m_1}{m_3}\right) T_{\mathrm{in}} < \left(\frac{3}{2} + \frac{2 m_1}{m_3}\right)(T_{\mathrm{out}} + T_{\mathrm{in}}),
$$
proving $1 < \kappa/\kappa_{\mathrm{lb}} < \frac{3}{2} + \frac{2 m_1}{m_3}$. Both endpoints are sharp: as $R_1 \uparrow R \uparrow a$ ($x, y := (R/a)^2 \to 1^-$), $L_{\mathrm{in}}/T_{\mathrm{in}} \to 1$ and $L_{\mathrm{out}}/T_{\mathrm{out}} \to 1$, so $\kappa/\kappa_{\mathrm{lb}} \to 1^+$; as $x \to 0^+$ and $y \to 0^+$, $\gamma - \beta^2/\alpha \sim \frac{1}{2}m_3\ln(1/y) \to \infty$ gives $T_{\mathrm{out}} \to 0$, while $L_{\mathrm{out}} \to 8/m_3$, $L_{\mathrm{in}} \to 6/m_1$, and $T_{\mathrm{in}} \to 4/m_1$, so $\kappa/\kappa_{\mathrm{lb}} \to (8/m_3 + 6/m_1)/(4/m_1) = \frac{3}{2} + \frac{2 m_1}{m_3}$.

*(3)* For *(a)*, since $B^{-t} = \begin{pmatrix} 1 & 0 & 0 \\ 0 & 1 & 1 \\ 0 & -1/2 & 1/2 \end{pmatrix}$ and $c_2 = c_3 = 5/2$, we have
$$
B^{-t}(d - e_1) = \begin{pmatrix} d_1 - 1 \\ d_2 + d_3 \\ (d_3 - d_2)/2 \end{pmatrix} = \begin{pmatrix} P \\ p \end{pmatrix}, \qquad p = \frac{5}{4}(H''' + D).
$$
Expanding the transformed flux relation $B Q = -(B M B^t) B^{-t}(d - e_1)$ using $B M B^t = \begin{pmatrix} A & h b \\ h b^t & h^2 d_0 \end{pmatrix}$ yields $F = (B Q)_{1:2} = -A(X, h) P - h b(X, h) p = -A(X, h) P - \frac{5}{4} h(H''' + D) b(X, h)$. Left-multiplying by $b(X, h)^t A(X, h)^{-1}$ gives immediately
$$
V_{\mathrm{flux}} = b(X, h)^t A(X, h)^{-1} F = -b(X, h)^t P - \frac{5}{4}\, h(H''' + D)\,\left(b(X, h)^t A(X, h)^{-1} b(X, h)\right).
$$

For *(b)*, at a smoothly coalesced interface $R_2 = R_3 = R \in (R_1, a)$ ($X_0 = (R_1^2/2, R^2/2)^t$), the piecewise axial drives in the two-layer Stokes momentum equation $(r w_r/m_j)_r = -r b_j$ ($w_r(R_1) = 0$, $w(a) = 0$) are $b_1 = -P_1^{(0)}$ on $(R_1, R)$ and $b_3 = -(P_1^{(0)} + P_2^{(0)})$ on $(R, a)$. Integrating $(r w_r/m_j)_r = -r b_j$ from $R_1$ to $u$ yields $\int_{R_1}^u v b(v)\,dv = -P_1^{(0)} \phi_1^{(0)}(u) - P_2^{(0)} \phi_2^{(0)}(u)$ for all $u \in (R_1, a)$, since on $(R, a)$ we have $\phi_1^{(0)}(u) = \Delta + \psi_*(u)$ and $\phi_2^{(0)}(u) = \psi_*(u)$, giving
$$
\int_{R_1}^R v(-P_1^{(0)})\,dv + \int_R^u v(-P_1^{(0)} - P_2^{(0)})\,dv = -P_1^{(0)} \Delta - (P_1^{(0)} + P_2^{(0)})\psi_*(u).
$$
From the velocity representation $w(r) = \int_r^a \frac{m(u)}{u} \int_{R_1}^u v b(v)\,dv\,du$, applying Fubini's theorem to $F_1^{(0)} = \int_{R_1}^a r w(r)\,dr$ and $F_2^{(0)} = \int_R^a r w(r)\,dr$ yields
$$
F_i^{(0)} = \int_{R_1}^a \phi_i^{(0)}(u)\frac{m(u)}{u}\left(-P_1^{(0)}\phi_1^{(0)}(u) - P_2^{(0)}\phi_2^{(0)}(u)\right) du = -\sum_{j=1}^2 A_{ij}(X_0, 0) P_j^{(0)} \qquad (i = 1, 2),
$$
so $F^{(0)} = -A(X_0, 0) P^{(0)}$. Evaluating $w(r)$ at $r = R$ gives
$$
w(R) = \int_R^a \frac{m_3}{u}\left(-P_1^{(0)} \Delta - (P_1^{(0)} + P_2^{(0)})\psi_*(u)\right) du = -P_1^{(0)} \Delta \gamma + (P_1^{(0)} + P_2^{(0)})\beta = b(X_0, 0)^t P^{(0)}.
$$
Combining $F^{(0)} = -A(X_0, 0) P^{(0)}$ and $w(R) = b(X_0, 0)^t P^{(0)}$ yields $-b(X_0, 0)^t P^{(0)} = b(X_0, 0)^t A(X_0, 0)^{-1} F^{(0)} = -w(R)$ identically.

For *(c)*, as $(R_1, R_2, R_3) \to (R_1^{(0)}, R^{(0)}, R^{(0)})$ with $0 < R_1^{(0)} < R^{(0)} < a$, part (1) gives $A(X, h) \to A(X_0, 0)$ (symmetric positive definite) and $b(X, h) \to b(X_0, 0)$ smoothly. Hence under (H1) ($P \to P^{(0)}$), $V_{\mathrm{drive}} = -b(X, h)^t P \to -b(X_0, 0)^t P^{(0)} = -w(R^{(0)})$ immediately (and substituting $R_2 = S - H/2$, $R_3 = S + H/2$ gives the exact identities $R_2''' + R_3''' = 2 S'''$ and $R_2'/R_2^2 + R_3'/R_3^2 = (2 S'(S^2 + H^2/4) - H S H')/(S^2 - H^2/4)^2$). From the pre-limit identities in *(a)*, under both (H1) and (H2) ($h(H''' + D) \to 0$) we obtain $F \to -A(X_0, 0) P^{(0)} = F^{(0)}$ and $V_{\mathrm{flux}} \to -b(X_0, 0)^t P^{(0)} = -w(R^{(0)})$. Conversely, since $d_0(X_0, 0) = \gamma$, the Schur-complement identity gives
$$
b(X_0, 0)^t A(X_0, 0)^{-1} b(X_0, 0) = \gamma - \kappa(R_1^{(0)}, R^{(0)}) = \frac{I_1 \beta^2 + \Delta^2\gamma(\alpha\gamma - \beta^2)}{I_1\alpha + \Delta^2(\alpha\gamma - \beta^2)} > 0
$$
(strictly positive because $I_1 > 0$, $\beta = -\int_{R^{(0)}}^a \psi_*(u)\frac{m_3}{u}\,du < 0$, $\gamma > 0$, $\Delta > 0$, and $\alpha\gamma - \beta^2 > 0$). Thus $b(X_0, 0) \neq 0$ and $b(X_0, 0)^t A(X_0, 0)^{-1} b(X_0, 0) > 0$, so once (H1) holds, (H2) is both necessary and sufficient for $F \to F^{(0)}$ and for $V_{\mathrm{flux}} \to -w(R^{(0)})$. $\square$

*Numerical check (`verify.py`, 50-digit `mpmath`)*:
- At the reference contact points $(R_1, R) = (4.312, 4.781)$, $(4.312, 5.0155)$, and $(4.312, 5.25)$: $\kappa = 0.013459090180638$ ($\kappa/\kappa_{\mathrm{lb}} = 1.125229$), $0.016901888331560$ ($\kappa/\kappa_{\mathrm{lb}} = 1.157317$), and $0.018268020343126$ ($\kappa/\kappa_{\mathrm{lb}} = 1.170072$), matching the $H = 10^{-5}$ quadrature cross-check $0.01827$ in `#3401`.
- At $(R_1, R) = (1.5625, 3.125)$ (where $x = (R_1/R)^2 = 1/4$ and $y = (R/a)^2 = 1/4$): $\kappa = 0.0602255147482435$, $\kappa_{\mathrm{lb}} = 3/80 = 0.0375$, and $\kappa/\kappa_{\mathrm{lb}} = 1.6060137266$.
- On the benchmark compact box ($R_1 \in [3.5, 4.7]$, $R \in [4.75, 5.6]$, $R - R_1 \ge 0.05$, which contains the reproduced Section 6.1 trajectory): $\kappa/\kappa_{\mathrm{lb}} \in [1.015836, 1.265832]$ (within $26.6\%$, $\min\kappa = 1.716068 \times 10^{-3}$); on the wider compact grid ($0.5 \le R_1 < R \le 6.20$, $R - R_1 \ge 0.05$): $\kappa/\kappa_{\mathrm{lb}} \in [1.013046, 1.968065]$ (note that $1.013046$ is the *minimum* ratio on that grid, attained near the thin-gap corner $(5.5, 5.55)$, not the maximum).
- Over the full simplex boundary scan ($x, y \in [10^{-12}, 1 - 10^{-4}]$): $1 < \kappa/\kappa_{\mathrm{lb}} < 2.5$ everywhere, approaching $1.000045$ at $(x, y) = (0.9999, 0.9999)$ and $2.475851$ at $(x, y) = (10^{-12}, 10^{-12})$ (and $2.485892$ at $(10^{-12}, 10^{-20})$), confirming the sharp analytic supremum $5/2$.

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

*Step 3 (Remaining terms on $\Omega_\eta$).* First note that since $X_2 = (R_2^2 + R_3^2)/4 = S^2/2 + h^2/(8 S^2)$ and $S^2 - H^2/4 = R_2 R_3 \ge \delta^2$, differentiating gives $X_2' = (R_2 R_3 / S) S' + h h' / (4 S^2)$, whence $|S'| \le C(|X'| + h|h'|) \le C(|X'| + \eta^{3/2}|\partial_z\sqrt{h}|)$ on $\Omega_\eta$. Moreover, since $0 < g < h^{-1}$ on $\Omega_\eta$, we have $\Psi_p(h) = p(p-1)g^{p-2}h^{-2} + 2p g^{p-1}h^{-1} \le p(p+1) g^{p-2} h^{-2}$, and because $h^{-1} = g + \eta^{-1}$, Young's inequality gives $g^{p-2} h^{-1} = g^{p-2}(g + \eta^{-1}) \le 2 g^p + \eta^{-p}$ and $g^{p-2} h^{-2} = g^{p-2}(g + \eta^{-1})^2 \le 4 g^p + 2\eta^{-p}$ on $\Omega_\eta$. Using $(h')^2 = 4 h |\partial_z\sqrt{h}|^2$, we bound each remaining term on $\Omega_\eta$:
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

### 4.1 Exact Comparison with Issue `#3401` (§§4–9) and Accepted Concurrent Issue `#3584`

Because `#3401`, `#3584`, and Theorem 3 rely on different combinations of global vs. localized norms and yield different conclusions under their minimal hypotheses, Theorem 3 should **not** be described as a blanket strict strengthening of either `#3401` or `#3584`. The exact apples-to-apples relationship is summarized below (all results assume a smooth strictly ordered periodic solution on $[0, T)$, $T < \infty$, obeying the uniform margins (M)):

| Criterion | Spatial domain of norms | Quantities controlled in time | Extra energy hypothesis for $\inf H > 0$? | Contact scenarios excluded |
|---|---|---|---|---|
| **`#3401` (§5–§8, Version 1)** | Global ($\mathbb{T}_{30\pi}$) | $\int_0^T (K^2 + \|\partial_t X\|_\infty)\,dt < \infty$, $K = 1 + \max_i \|R_i''\|_\infty$ | **None** (global $\int K^2\,dt < \infty$ bounds $\sup E$ in §6) | All contact, including arbitrary intermittent sequences ($\liminf_{t\uparrow T}\min_z H = 0$) |
| **`#3401` (§5–§9, Version 2)** | Global ($\mathbb{T}_{30\pi}$) | $\int_0^T (K^2 + \|R_1''''\|_\infty + \|S''''\|_\infty)\,dt < \infty$ | **None** (same global energy $E$) | All intermittent contact; §9 also proves $\log^+(1/\min H) \le C_0 + C_1\int_0^t (K^2 + J_4)\,ds$ (logarithmic lower bound along algebraic sequences) |
| **`#3584` (§§1–8, accepted)** | Global ($\mathbb{T}_{30\pi}$) | $\lambda(t) = 1 + \|Y'\|_\infty + \|H'/\sqrt{H}\|_\infty$, $I(t) = \int_0^t \lambda^4\,ds$ (and log-improved $\mathcal{J}(t)$ in §8) | **None** (global dissipation $\mathcal{E}$ bounds $A_0, \|h'\|_2, \|V_0'\|_\infty$) | All intermittent contact; proves quantitative $\limsup_{t\uparrow T} I(t)/\log(1/(T-t)) \ge \eta_* > 0$ and $\mathcal{J}(T-) = \infty$ |
| **Theorem 3 (this work)** | **Localized** to $\Omega_\eta(t) = \{h < \eta\}$ | $\int_0^T \mathcal{M}_\eta(t)\,dt < \infty$, with $\|(-V')_+\|, \|\partial_z\sqrt{h}\|^4, \|X'\|^4, \|S''\|^2, \|S'''\|^{4/3}$ on $\Omega_\eta$ | **Yes** for full $\inf H > 0$: needs $\sup_{t<T} \|\partial_z\sqrt{h}\|_{L^2(\Omega_\eta)}$ or $\|h'\|_{L^2(\Omega_\eta)} < \infty$ | Without extra energy: $\int_0^T m_*^{-q}\,dt < \infty$ $\forall q > 0$ (rules out continuous/positive-density power-law thinning $H_{\min}(t) \le C(T-t)^\alpha$). With localized $H^1$/Fisher bound: all intermittent contact ($\inf H > 0$) |

**1. Exact comparison with `#3401` (§§4–9).**
- *Where Theorem 3 relaxes or localizes `#3401`*:
  - For any smooth periodic $h > 0$, Taylor's theorem at displacement $\delta = -h'/M_+$ with $M_+ = \|(h'')_+\|_\infty$ gives $0 \le h(z+\delta) \le h(z) - (h'(z))^2/(2M_+)$, hence $|\partial_z\sqrt{h}|^2 = (h')^2/(4h) \le \frac{1}{2}\|(h'')_+\|_\infty$ and $\|\partial_z\sqrt{h}\|_\infty^4 \le \frac{1}{4}\|(h'')_+\|_\infty^2 \le \frac{1}{4}\|h''\|_\infty^2$. Thus Theorem 3 replaces the second-order gap curvature $\|H''\|_\infty^2$ by the first-order Fisher quantity $\|\partial_z\sqrt{h}\|_{L^\infty(\Omega_\eta)}^4$ (dropping dependence on negative curvature $(h'')_-$), replaces two-sided $\|V'\|_\infty$ by one-sided compression $\|(-V')_+\|_{L^\infty(\Omega_\eta)}$, and restricts every norm in $\mathcal{M}_\eta$ exclusively to $\Omega_\eta(t) = \{h < \eta\}$ (so steep shocks or large curvatures outside $\{h < \eta\}$ do not enter (T3)).
  - Relative to `#3401` Version 2 ($\int_0^T (K^2 + J_4)\,dt < \infty$), every term of $\mathcal{M}_\eta$ is bounded by $C(K^2 + J_4)$ (using `#3401` §7 for $\|V'\|_\infty \le C(K^2 + J_4)$ and interpolation $\|S'''\|_\infty^{4/3} \le C(\|S''\|_\infty^{1/2}\|S''''\|_\infty^{1/2})^{4/3} \le C(K^2 + J_4)$).
- *Where `#3401`'s hypotheses or conclusions differ from Theorem 3*:
  - Relative to `#3401` Version 1 ($\int_0^T (K^2 + \|\partial_t X\|_\infty)\,dt < \infty$), `#3401` uses the global spatial energy $E$ (§6) and the flux representation $V = b^t A^{-1} F$ (§7) to control $\|V'\|_\infty$ from $\|\partial_t X\|_\infty$ and integrates $H'''$ directly onto $H''$ in §8, so Version 1 **does not** assume $\|S'''\|_{L^\infty(\Omega_\eta)}^{4/3} \in L^1(0, T)$ and does not require a direct hypothesis on $V'$.
  - Under $\int_0^T \mathcal{M}_\eta\,dt < \infty$ **alone**, Theorem 3 yields $\int_0^T m_*(t)^{-q}\,dt < \infty$ for every $q > 0$ (which excludes power-law approaches on $[0, T)$ or on any positive-density time set near $T$, but does not by itself exclude intermittent contact along a sparse sequence $t_k \uparrow T$). To match `#3401`'s conclusion of full uniform non-contact $\inf_{z,\,t<T} H > 0$ against arbitrary sequences, Theorem 3(3) additionally requires $\sup_{t<T} \|\partial_z\sqrt{h}\|_{L^2(\Omega_\eta)} < \infty$ or $\sup_{t<T} \|h'\|_{L^2(\Omega_\eta)} < \infty$ (which in `#3401` came automatically from global $\int_0^T K^2\,dt < \infty$ via the global energy $E$).
  - Finally, `#3401` §9 proves the quantitative single-logarithm bound (9) along arbitrary algebraic-approach sequences even when the integral diverges, whereas Theorem 3(2) is an $L^1(0, T)$ integrability obstruction (though adding a uniform bound on $D_{\mathrm{loc}}$ or $D_1$ in Theorem 3(3) likewise yields $3\log^+(1/m_*(t)) \le C_0 + 2\log D_{\mathrm{loc}} + C_1\int_0^t \mathcal{M}_\eta(s)\,ds$ directly from (T3) at $p = 4$).

**2. How Theorem 3's cutoff localizes the gap-weighted slope in accepted concurrent Issue `#3584`.**
- In `#3584`, the global first-derivative quantity is $\lambda(t) = 1 + \|Y'\|_{L^\infty(\mathbb{T}_L)} + \|H'/\sqrt{H}\|_{L^\infty(\mathbb{T}_L)}$, where $Y = (R_1, S)^t$ and $H'/\sqrt{H} = 2\partial_z\sqrt{H}$. Because $h = S H$, we have the exact identity (verified symbolically in `verify.py`)
  $$
  2\,\partial_z\sqrt{h} = \frac{h'}{\sqrt{h}} = \sqrt{S}\,\frac{H'}{\sqrt{H}} + \frac{S'}{\sqrt{S}}\,\sqrt{H}.
  $$
  Combined with $X_1' = R_1 R_1'$ and $X_2' = (R_2 R_3 / S) S' + h h'/(4 S^2)$, under the uniform margins (M) we obtain the exact pointwise equivalence on $\Omega_\eta(t) = \{h < \eta\}$:
  $$
  \|\partial_z\sqrt{h}\|_{L^\infty(\Omega_\eta)} + \|X'\|_{L^\infty(\Omega_\eta)} \;\asymp\; \|H'/\sqrt{H}\|_{L^\infty(\Omega_\eta)} + \|Y'\|_{L^\infty(\Omega_\eta)}
  $$
  (with constants depending only on $\delta, a, \eta$).
- **Localization mechanism**: `#3584` works globally on $\mathbb{T}_L$ via the global dissipation functional $\mathcal{E} = 1 + \frac{1}{2}\int_{\mathbb{T}_L} (d-e_1)^t M(d-e_1)\,dz$ and the un-cut-off inverse moment $N_4 = \int_{\mathbb{T}_L} h^{-4}\,dz$, so its norms $\|Y'\|_\infty$ and $\|H'/\sqrt{H}\|_\infty$ must be controlled globally on $\mathbb{T}_L$—including on thick-film regions and steep capillary ridges where $h \ge \eta$. By contrast, Theorem 3 multiplies the scalar middle-layer conservation law by $\Phi_{\eta, p}'(h)$ where $\Phi_{\eta, p}(h) = (h^{-1} - \eta^{-1})_+^p$ ($p \ge 4$). Because $\Phi_{\eta, p}, \Phi_{\eta, p}', \Psi_p$, and $\Psi_p'$ all vanish identically on $\{h \ge \eta\}$, every integration by parts has zero boundary terms at $\{h = \eta\}$ and is supported strictly inside $\Omega_\eta(t)$. The exact cancellation $h^2(-\Psi_p')^2/\Psi_p = p g^{p-4} h^{-4} R_p(u)$ with $p R_p(u) \le p^3(p+1)$ then absorbs the nonlinear gradient term against $-\int_{\Omega_\eta} \tilde{W}\Psi_p (h'')^2\,dz$ using only $\|\partial_z\sqrt{h}\|_{L^\infty(\Omega_\eta)}^4$—the exact localization of `#3584`'s $\|H'/\sqrt{H}\|_\infty^4$ to the thin-gap set $\Omega_\eta(t)$.
- **Exact tradeoff between `#3584` and Theorem 3**: Neither criterion implies the other. `#3584` is strictly stronger in derivative order and quantitative growth rate: it uses **only** first spatial derivatives ($\|Y'\|_\infty$ and $\|H'/\sqrt{H}\|_\infty$), eliminates $V', S'', S'''$ and any auxiliary $H^1$/Fisher energy bound completely, and proves the quantitative logarithmic obstruction $\limsup_{t\uparrow T} I(t)/\log(1/(T-t)) \ge \eta_* > 0$ (and $\mathcal{J}(T-) = \infty$) against arbitrary intermittent contact. Theorem 3 trades those global dissipation cancellations for **complete spatial localization** to $\{h < \eta\}$, **one-sided** drift compression $\|(-V')_+\|_{L^\infty(\Omega_\eta)}$, and direct control of all higher localized inverse moments $Y_{\eta, p}$ and localized weighted curvature dissipation $\int_0^T \int_{\Omega_\eta} \Psi_p(h)(h'')^2\,dz\,dt < \infty$ ($p \ge 4$) without invoking any global dissipation functional.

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

## 6. Reproducible Co-Moving Finite-Difference Verification and Continuum Interpretation

To ensure that every numerical figure reported in this submission is 100% independently reproducible from the accompanying script `submission/verify.py` (with full discretization, parameters, and outputs recorded in `check_output.txt`), we restrict all numerical claims in this section strictly to the self-contained fourth-order co-moving finite-difference (`FD4`) verification over $t \in [0, 200]$. We make **no** numerical claims regarding late-time thinning, zero-crossings, or finite-time contact beyond $t = 200$.

### 6.1 Explicit FD4 Discretization, Parameters, and Reproduced $t \in [0, 200]$ Diagnostics
We discretize the periodic PC-90381 PDE $s_t = \partial_z Q$ ($s_i = R_i^2/2$, $Q = M(R)(e_1 - d(R))$) in the fixed co-moving frame $\xi = z - c_0 t$ with constant shift speed $c_0 = 4.2$,
$$
s_t = \partial_\xi(Q + c_0 s),
$$
on a uniform periodic grid $\xi_j = j\Delta z$ ($j = 0, \dots, N-1$, $\Delta z = L/N$) with **no** grid restarts, **no** frame-speed switches, and **no** numerical filtering. Spatial derivatives are approximated by the standard periodic fourth-order central finite-difference stencils:
$$
(D_1^{(4)} f)_j = \frac{-f_{j+2} + 8 f_{j+1} - 8 f_{j-1} + f_{j-2}}{12\,\Delta z},
$$
$$
(D_2^{(4)} f)_j = \frac{-f_{j+2} + 16 f_{j+1} - 30 f_j + 16 f_{j-1} - f_{j-2}}{12\,\Delta z^2},
$$
$$
(D_3^{(4)} f)_j = \frac{-\tfrac{1}{8} f_{j+3} + f_{j+2} - \tfrac{13}{8} f_{j+1} + \tfrac{13}{8} f_{j-1} - f_{j-2} + \tfrac{1}{8} f_{j-3}}{\Delta z^3},
$$
where $d_i = c_i(D_1^{(4)} R_i / R_i^2 + D_3^{(4)} R_i)$, $Q = M(R)(e_1 - d)$, and $s_t = D_1^{(4)}(Q + c_0 s)$ (and $D_2^{(4)}$ is used strictly to compute the post-processed discrete curvature diagnostics $\max|R_1''|, \max|S''|, \max|H_2''|$). Time integration uses `scipy.integrate.solve_ivp(..., method="BDF", rtol=1e-9, atol=1e-11)` with the exact periodic sparse Jacobian pattern of stencil half-width $5$ (connecting each node $j$ to $(j + \mathrm{off}) \bmod N$ for $\mathrm{off} \in \{-5, \dots, 5\}$ across all 3 components).

Running `python3 -B -I -W error submission/verify.py` (Suite 6) directly reproduces the following quantities (saved verbatim in `check_output.txt`):
1. **Linearized mode-$2$ dispersion check**: Linearizing $s_t = \partial_z Q$ about the uniform state $\bar{R} = (4.312, 4.781, 5.25)$ at wavenumber $k_2 = 2/15$ ($j = 2$ on $L = 30\pi$) gives dominant growth rate $\lambda_2 = 0.04326505$ and linear phase speed $c_{\mathrm{lin}} = -\mathrm{Im}(\sigma_2)/k_2 = 3.859255$, matching the certified linear growth rate in `#3401`.
2. **Nonlinear $t \in [0, 200]$ trajectory diagnostics (`FD4`, $N = 256$ on $L = 15\pi$)**:

| Time $t$ | $R_1$ range | $S = \frac{R_2+R_3}{2}$ range | $H_{1,\min}$ | $H_{2,\min}$ | $H_{3,\min}$ | $\max|R_1''|$ | $\max|S''|$ | $\max|H_2''|$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | $[4.3020,\, 4.3220]$ | $[5.0055,\, 5.0255]$ | 0.4690 | 0.4690000 | 0.9900 | 0.0002 | 0.0002 | 0.0000 |
| 100 | $[3.9118,\, 4.6070]$ | $[4.9223,\, 5.1202]$ | 0.3218 | 0.3826015 | 0.9384 | 0.0177 | 0.0066 | 0.0055 |
| 200 | $[3.6810,\, 4.6764]$ | $[4.8678,\, 5.1504]$ | 0.2908 | 0.3662777 | 0.9165 | 0.0295 | 0.0115 | 0.0089 |

3. **Mesh convergence, $15\pi$-periodicity preservation (Theorem 1 cross-check), and area conservation**:
   - At $t = 100$: $H_{2,\min} = 0.3826018$ (`FD4` $N = 128$, $L = 15\pi$) vs. $0.3826015$ (`FD4` $N = 256$, $L = 15\pi$), difference $2.75 \times 10^{-7}$.
   - At $t = 200$: $H_{2,\min} = 0.3662788$ (`FD4` $N = 128$, $L = 15\pi$), $0.3662777$ (`FD4` $N = 256$, $L = 15\pi$), and $0.3662787$ (`FD4` $N = 256$, $L = 30\pi$, identical mesh spacing $\Delta z = 15\pi/128$), giving $|H_{2,\min}(N=128) - H_{2,\min}(N=256)| = 1.17 \times 10^{-6}$.
   - On the full $L = 30\pi$ domain (`FD4` $N = 256$), the half-domain symmetry discrepancy $\max_{i,j}|R_i(\xi_j) - R_i(\xi_j + 15\pi)|$ remains $1.31 \times 10^{-9}$ at $t = 100$ and $3.07 \times 10^{-9}$ at $t = 200$, numerically corroborating Theorem 1 on $[0, 200]$.
   - Across all three runs, the discrete area-conservation error $\max_i |\langle s_i(t)\rangle - \langle s_i(0)\rangle|$ stays bounded by $4.30 \times 10^{-13}$.

### 6.2 Continuum Hypotheses Required to Invoke Theorems 1–4 when Interpreting Simulations
To avoid any conflation of finite-grid computations with continuum proofs, we state explicitly the continuum hypotheses required to apply each analytical theorem when interpreting either the Section 6.1 verification runs or external simulations such as Traore & Halpern's Fig. 14 (`arXiv:2608.19417v1`, p. 25):
1. **To apply Theorem 1 (Symmetry & $15\pi$-Periodicity)**: One must assume (a) that the exact continuum PC-90381 PDE admits a smooth, strictly ordered $30\pi$-periodic solution $R \in C^\infty(\mathbb{T}_{30\pi} \times [0, T); \mathbb{R}^3)$ over the time interval $[0, T)$ of the simulation (with no prior contact or loss of smoothness), (b) that the discrete code solves the exact same PDE with the nonlinear pressure-jump sign convention fixed in `#3401` §2 (recall `#3401` notes the sign discrepancy in Eqs. (4.40)–(4.41) of `arXiv:2608.19417v1` and makes no claim about the authors' code), and (c) that the initial data are exact $15\pi$-periodic data with zero odd-harmonic perturbation. Only under (a)–(c) does any nonzero odd harmonic at $t < T$ (such as the single-trough asymmetry in Fig. 14) certify departure from the exact continuum trajectory.
2. **To apply Theorem 2 (Contact mobility $\kappa(R_1, R)$ & two-layer velocity reduction)**:
   - For the contact mobility factorization, closed-form Schur complement $\kappa(R_1, R)$, and global two-sided equivalence $1 < \kappa/\kappa_{\mathrm{lb}} < 5/2$ (parts 1–2), one must assume strict radial ordering $0 < R_1 < R_2 < R_3 < a$ and uniform positive core/wall margins $R_1, R_2 - R_1, a - R_3 \ge \delta > 0$ so that $(R_1, R)$ stays in a compact subset of the open ordered simplex.
   - For the **two-layer velocity reduction** (part 3): at a smoothly coalesced interface $h = 0$ with two-layer drives $P^{(0)}$, $-b(X_0, 0)^t P^{(0)} = b(X_0, 0)^t A(X_0, 0)^{-1} F^{(0)} = -w(R)$ is an exact algebraic identity. To apply this reduction in a **contact limit** $h \downarrow 0$ along a three-layer trajectory with $(R_1, R_2, R_3) \to (R_1^{(0)}, R^{(0)}, R^{(0)})$, one must additionally verify:
     - **(H1)** convergence to compatible two-layer drives $P = (d_1 - 1, d_2 + d_3)^t \to P^{(0)}$ (sufficient for the fixed-drive velocity $V_{\mathrm{drive}} = -b^t P \to -w(R^{(0)})$), and
     - **(H2)** vanishing of the middle-layer pressure-jump coupling $h(H''' + D) \to 0$ (both necessary and sufficient, given (H1), for the outer flux $F \to F^{(0)} = -A(X_0, 0) P^{(0)}$ and fixed-flux drift velocity $V_{\mathrm{flux}} = b^t A^{-1} F \to -w(R^{(0)})$).
     In any near-contact regime where $H'''$ diverges at rate $\gtrsim h^{-1}$, (H2) can fail and $V_{\mathrm{flux}}$ retains the nonzero correction $-\frac{5}{4} h(H''' + D)(b^t A^{-1} b)$.
3. **To apply the continuum non-contact criteria (`#3401`, `#3584`, and Theorem 3)**: Boundedness of discrete finite-difference quotients on a finite mesh does **not** verify any continuum hypothesis. To rule out continuum contact on $[0, T)$ one must have a smooth strictly ordered continuum solution satisfying the uniform margins (M) together with the full continuum integrability hypothesis of the chosen criterion:
   - for `#3401`: $\int_0^T (K^2 + \|\partial_t X\|_\infty)\,dt < \infty$ (Version 1) or $\int_0^T (K^2 + \|R_1''''\|_\infty + \|S''''\|_\infty)\,dt < \infty$ (Version 2);
   - for `#3584`: sub-logarithmic growth (in particular finiteness) of $\int_0^t (1 + \|Y'\|_\infty + \|H'/\sqrt{H}\|_\infty)^4\,ds$ (or finiteness of $\mathcal{J}(T-)$);
   - for Theorem 3: continuum integrability $\int_0^T \mathcal{M}_\eta(t)\,dt < \infty$ of **all** localized terms on $\Omega_\eta(t) = \{h < \eta\}$ ($\|(-V')_+\|$, $\|\partial_z\sqrt{h}\|^4$, $\|X'\|^4$, $\|S''\|^2$, $\|S'''\|^{4/3}$) to rule out continuous power-law thinning via $\int_0^T m_*^{-q}\,dt < \infty$, **plus** uniform localized gradient control $\sup_{t<T} \|\partial_z\sqrt{h}\|_{L^2(\Omega_\eta)} < \infty$ or $\sup_{t<T} \|h'\|_{L^2(\Omega_\eta)} < \infty$ to conclude full pointwise non-contact $\inf_{z,\,t<T} H > 0$.
4. **To apply Theorem 4 (Sub-critical $\alpha$-entropy measure bound)**: One must assume a smooth strictly ordered continuum solution on $[0, T)$ obeying (M) and continuum time-integrability of $\|(-V')_+\|_\infty + \|h'\|_{L^2}^6 + \|X'\|_{L^4}^4 + \|S''\|_{L^2}^2 + \|S'''\|_{L^{4/3}}^{4/3}$.

Because no finite-grid simulation certifies these continuum hypotheses, the continuum yes/no question of `PC-90381` remains open.

---

## 7. What Remains Open

The full yes/no continuum decision of `PC-90381` for all finite $T > 0$ remains open. Theorem 2 confirms that the middle-layer mobility exponent is exactly $n = 2$, which lies precisely at the critical threshold of the scalar thin-film equation $u_t + (u^n u''')' = 0$: as proved by Hilder and Jansen (`arXiv:2612.22845v1`, Theorem 4.2), no higher-order entropy of any order can establish unconditional positivity for $n \le 9/4$, while finite-time rupture has been proved only for $0 < n < 1$ (`arXiv:2612.11577v1`). Resolving `PC-90381` therefore requires either (a) a non-entropy mechanism proving unconditional positivity at $n = 2$ (or uniform control of the localized Fisher density $\mathcal{M}_\eta$ in Theorem 3 on the specific $15\pi$-periodic trajectory), or (b) a rigorous self-similar/computer-assisted blowup construction at $n = 2$ accounting for the full three-layer drift coupling $V_{\mathrm{flux}} = b^t A^{-1} F = -b^t P - \frac{5}{4}h(H''' + D)(b^t A^{-1} b)$ (which by Theorem 2(3) reduces to the coalesced two-layer interfacial velocity $-w(R)$ only where compatible two-layer drives (H1) hold and—in the fixed-flux formulation—where $h(H''' + D) \to 0$ (H2), a condition that need not hold inside a singular blowup core).

---

## 8. Sources Opened and Used

1. **Physics Commons Issue #3401 (`PC-90381`)** and companion repository `DelicateNorman/middle-film-contact@e377c405b62da35831a4b26e831c823f81c16dc2` (`proof.md`, `verify.py`, `log.md`, `README.md`), Xinglang Zhang & Zhiqing Cui (19 Dec 2026): https://github.com/OpenRSI-Foundation/physics-commons/issues/3401 and https://github.com/DelicateNorman/middle-film-contact/tree/e377c405b62da35831a4b26e831c823f81c16dc2
2. **Physics Commons Issue #3584 (`PC-90381`, accepted partial result)** and companion repository `hmyuuu/OP@2c144282b27d8086c89bda034bc06792e103654f` (`problems/PC-090381-draining-tube-rupture-criterion/proof.md`), Huai-Ming Yu & Qingyun Qian (19 Dec 2026): https://github.com/OpenRSI-Foundation/physics-commons/issues/3584 and https://github.com/hmyuuu/OP/tree/2c144282b27d8086c89bda034bc06792e103654f/problems/PC-090381-draining-tube-rupture-criterion
3. **A. Traore and D. Halpern**, *Stability and nonlinear dynamics of three-layer viscous films inside a vertical cylindrical tube*, arXiv:2608.19417v1 (19 Aug 2026), §§4–5, Figs. 14–16, Appendix B: https://arxiv.org/abs/2608.19417v1
4. **B. Hilder and J. Jansen**, *Positivity of solutions to the thin-film equation for $n \ge 87/38$*, arXiv:2612.22845v1 (14 Dec 2026), §§1, 4: https://arxiv.org/abs/2612.22845v1
5. **B. Hilder and J. Jansen**, *Finite-time rupture for the thin-film equation for $0 < n < 1$*, arXiv:2612.11577v1 (7 Dec 2026), §1 & references: https://arxiv.org/abs/2612.11577v1
