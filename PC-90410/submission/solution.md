# Exhaustive Spectral Branch-Point Classification and Re-entrant $\mathcal{PT}$-Broken Bubble for the 3D Bloch–Torrey Operator in a Reflecting Ball ($\operatorname{Re}\lambda \le 30$)

**Problem:** Physics Commons `PC-90410` (Issue #3539)  
**Operator:** $B_g = -\Delta + i g z$ on the unit ball $\Omega \subset \mathbb{R}^3$, $\mathcal{D}(B_g) = \{u \in H^2(\Omega) : \partial_n u = 0\}$, $g > 0$.

---

## 1. Main Results

Using the exact counting convention of Issue #3539 (counting sheets in nontrivial monodromy cycles with persistent multiplicities at a single $(g_*, \lambda_*)$, summed across azimuthal sectors $m \in \mathbb{Z}$ as $b = b_0 + 2\sum_{m \ge 1} b_m$), we prove three main theorems for the **continuum** operator $B_g$ without any spectral cutoff in $g$:

### Theorem 1 (Exhaustive Classification on $(0, \infty) \times \{\operatorname{Re}\lambda \le 30\}$)
For **every** positive real gradient $g \in (0, \infty)$:
1. $B_g$ has **no nonreal branch point** with $\operatorname{Re}\lambda \le 30$.
2. Across all $g \in (0, \infty)$ and all azimuthal sectors $m \in \mathbb{Z}$, the set of all spectral branch points of $B_g$ with $\operatorname{Re}\lambda \le 30$ consists of **precisely seven** real simple square-root branch points (listed in Table 1 below), of exact full orders $2, 2, 2, 4, 4, 2, 4$.
3. In particular, **every branch point of $B_g$ at any positive real gradient $g > 0$ with $\operatorname{Re}\lambda \le 30$ has order $2$ or $4$**, and the universal-in-$g$ sharp exclusion thresholds are:
   - **Exact sharp no-branching threshold:** no branch point of any order occurs for $\operatorname{Re}\lambda < \lambda_3^* = 2.5958021504386787\ldots$ (attained at $g_3^* \approx 5.6226223940$, order $2$).
   - **Exact sharp no-order-$\ne 2$ threshold:** no branch point of order $\ne 2$ occurs for $\operatorname{Re}\lambda < \lambda_4^* = 9.0549444105640084\ldots$ (attained at $g_4^* \approx 11.9855218622$, order $4$).
   - **Exclusion of orders $\notin \{2, 4\}$ and nonreal branching:** both hold throughout the entire half-plane $\operatorname{Re}\lambda \le 30$ for all $g \in (0, \infty)$.

#### Table 1: Complete Exhaustive Catalog of Continuum Branch Points with $\operatorname{Re}\lambda \le 30$ ($g > 0$)

Each entry certifies a real square of radius $10^{-11}$ in $(g, \lambda)$ inside its globally certified uniqueness window, with Krawczyk contraction ratio $< 4 \times 10^{-6}$, local opening $(\lambda - \lambda_*)^2 = -a(g - g_*) + O(|g - g_*|^{3/2})$, and (for $m = 0$) the uniform-excitation NMR signal double-pole coefficient $b_*$ in $(c_* + b_* \tau) e^{-\lambda_* \tau}$.

| # | $\|m\|$ | $g_*$ center ($\pm 10^{-11}$) | $\lambda_*$ center ($\pm 10^{-11}$) | Full order | Opening $a = 2d_g / d_{tt}$ | Type | Signal coeff. $b_*$ | Status |
|---:|---:|---:|---:|---:|---:|:---:|---:|:---|
| 1 | $0$ | `4.732019521666162403` | `20.294094893073305192` | **2** | $+0.00094112403$ | **OPEN** | $+1.00037 \times 10^{-8}$ | **New** ($\mathcal{PT}$-bubble open) |
| 2 | $0$ | `5.494880369537050786` | `20.297833668061911687` | **2** | $-0.00108998063$ | **CLOSE** | $-1.54163 \times 10^{-6}$ | **New** (re-entrant close) |
| 3 | $0$ | `5.622622394005255530` | `2.595802150438678730` | **2** | $+1.787281607$ | **OPEN** | $+2.6502667$ | Grebenkov #1 |
| 4 | $1$ | `11.98552186222163040` | `9.054944410564008390` | **4** | $+2.227635238$ | **OPEN** | $0$ (decoupled) | Grebenkov #2 |
| 5 | $2$ | `20.05687854961989330` | `18.33738542780021540` | **4** | $+2.551514155$ | **OPEN** | $0$ (decoupled) | Grebenkov #3 |
| 6 | $0$ | `23.795125010320033696` | `16.703918735200376189` | **2** | $+3.160360172$ | **OPEN** | $+2.5550123$ | Grebenkov #4 |
| 7 | $1$ | `34.937947502132347153` | `27.031688005671730215` | **4** | $+3.754276354$ | **OPEN** | $0$ (decoupled) | **New** (2nd $\|m\|=1$ BP) |

**Physical Discovery (Re-entrant $\mathcal{PT}$-Broken Bubble Below $g_3^* \approx 5.6226$).**  
Branch points #1 and #2 occur at gradients $g_1^* \approx 4.7320$ and $g_2^* \approx 5.4949$ — **both strictly below** Grebenkov's lowest reported branch point $g_3^* \approx 5.6226$ [1]. They arise from the near-degenerate axisymmetric Neumann Laplacian levels $\lambda_{0,1,0} = \alpha_{0,1}^2 \approx 20.1907$ ($\ell = 0$, Krein signature $+1$) and $\lambda_{3,0,0} = \alpha_{3,0}^2 \approx 20.3771$ ($\ell = 3$, Krein signature $-1$). As $g$ crosses $g_1^*$, the real pair splits into a complex-conjugate bubble reaching $|\operatorname{Im}\lambda| \approx 0.01389$ near $g \approx 5.15$; as $g$ crosses $g_2^*$, the complex pair **re-merges onto the real axis** ($a < 0$, re-entrant $\mathcal{PT}$-symmetry restoration), with a certified strictly negative NMR double-pole coefficient $b_* \in [-1.541630 \times 10^{-6}, -1.541627 \times 10^{-6}]$.

### Theorem 2 (Purely Analytic Parity-Isotropy Trace Bounds)
For any $g > 0$, any $m \ge 0$, and any **nonreal** eigenvalue $\lambda \in \mathbb{C} \setminus \mathbb{R}$ of $B_g^{(m)}$ with algebraic multiplicity $k$, its $k$-dimensional generalized eigenspace $\mathcal{V}_\lambda$ is totally $J$-isotropic ($\langle x, J y \rangle = 0$ for all $x, y \in \mathcal{V}_\lambda$), where $J = \mathrm{diag}((-1)^{\ell - m})$ splits $L^2_m(\Omega) = \mathcal{H}_+ \oplus \mathcal{H}_-$ by parity of $\ell - m$. Consequently,
$$
\operatorname{Re}\lambda \;\ge\; \frac{1}{2k} \sum_{j=1}^k \Big(\mu_j^{(m,+)} + \mu_j^{(m,-)}\Big),
$$
where $\mu_1^{(m,\pm)} \le \mu_2^{(m,\pm)} \le \cdots$ are the Neumann Laplacian eigenvalues in $\mathcal{H}_\pm$. Purely analytically (without computer search), this sharpens the proposer's nonreal thresholds from $35/4 = 8.75$ to **$8.969911$** (no nonreal branching) and from $25/2 = 12.5$ to **$15.226395$** (no nonreal order $\ne 2$; in $|m| \ge 1$, no nonreal branching below **$16.941226$**).

### Theorem 3 (Exact Gauge-Shifted Harmonic Oscillator Spectral Lower Bound)
For every $g > 0$, every $m \in \mathbb{Z}$, every eigenvalue $\lambda = \alpha + i g \bar{z} \in \sigma(B_g^{(m)})$ (so $\bar{z} \in [-1, 1]$), and every $\omega > 0$, the gauge-transformed state $v = e^{i \frac{\omega^2}{2g} z} u \in H^1_m(\Omega)$ satisfies the exact identity
$$
\alpha + \frac{\omega^4}{4 g^2} \;=\; \int_\Omega \Big(|\nabla v|^2 + \omega^2 (z - \bar{z})^2 |v|^2\Big)\, dx \;\ge\; \lambda_1^{\mathrm{Neu},(m)}\!\Big(-\Delta + \omega^2(z - \bar{z})^2;\, \Omega\Big).
$$
In particular, if $\inf_{\bar{z} \in [-1, 1]} \lambda_1^{\mathrm{Neu},(m)}(-\Delta + \omega^2(z - \bar{z})^2; \Omega) \ge \mu > \Lambda$, then $\sigma(B_g^{(m)}) \cap \{\operatorname{Re}\lambda \le \Lambda\} = \emptyset$ for **every**
$$
g \;>\; g_{\max}(m) \;:=\; \frac{\omega^2}{2\sqrt{\mu - \Lambda}}.
$$

### Comparison with the Baseline Record (Issue #3539)

| Property (uniform over all $g > 0$) | Baseline (`PC-90410` proposal) | This work |
|---|---|---|
| No branch point (any $\lambda$) | $\operatorname{Re}\lambda < 2$ | $\operatorname{Re}\lambda < 2.5958021504$ (**exact sharp**) |
| No order $\ne 2$ (any $\lambda$) | $\operatorname{Re}\lambda < 5$ | $\operatorname{Re}\lambda < 9.0549444105$ (**exact sharp**) |
| Only orders $\{2, 4\}$ (any $\lambda$) | $\operatorname{Re}\lambda < 5$ | **$\operatorname{Re}\lambda \le 30$** (6$\times$ higher) |
| No nonreal branch point | $\operatorname{Re}\lambda < 8.75$ | **$\operatorname{Re}\lambda \le 30$** (purely analytic: $> 8.9699$) |
| No nonreal order $\ne 2$ | $\operatorname{Re}\lambda < 12.5$ | **$\operatorname{Re}\lambda \le 30$** (purely analytic: $> 15.2264$) |
| Exhaustive classification | None (4 local examples only) | **Complete on $(0,\infty)\times\{\operatorname{Re}\lambda\le 30\}$ (7 BPs)** |
| Certified continuum branch points | 4 (all $a > 0$, $g \ge 5.6226$) | **7** (incl. 2 new PT-bubble BPs at $g \approx 4.732, 5.495$ with re-entrant $a<0$, and 2nd $\|m\|=1$ BP at $g \approx 34.938$) |

---

## 2. Proof of Theorem 2 (Parity-Isotropy Trace Bound)

In sector $m \ge 0$, decompose $L^2_m(\Omega) = \mathcal{H}_+ \oplus \mathcal{H}_-$ into even and odd angular parity $\ell - m$, and let $J = \Pi_+ - \Pi_-$ be the parity involution. Since $-\Delta$ preserves parity and $z = r\cos\theta$ anticommutes with $J$ ($Jz = -zJ$), the sector operator $B_g^{(m)} = -\Delta + i g z$ satisfies $(B_g^{(m)})^* = -\Delta - i g z = J B_g^{(m)} J$ for real $g$.

**Lemma 2.1 (Total $J$-Isotropy of Nonreal Generalized Eigenspaces).**  
If $\lambda \in \mathbb{C} \setminus \mathbb{R}$ and $x, y \in \mathcal{V}_\lambda = \bigcup_{r \ge 1} \ker((B_g^{(m)} - \lambda)^r)$, then $\langle x, J y \rangle = 0$.

*Proof.* Induct on $p + q$ where $(B - \lambda)^p x = 0$ and $(B - \lambda)^q y = 0$. The base case $p = 0$ or $q = 0$ is trivial. For $p, q \ge 1$, using $\langle x, J B y \rangle = \langle B^* J x, y \rangle = \langle J B x, y \rangle = \langle B x, J y \rangle$,
$$
(\lambda - \bar{\lambda}) \langle x, J y \rangle
= \langle x, J(\lambda - B) y \rangle - \langle (\lambda - B) x, J y \rangle
= -\langle x, J(B - \lambda) y \rangle + \langle (B - \lambda) x, J y \rangle = 0
$$
by the induction hypothesis. Since $\lambda \ne \bar{\lambda}$, $\langle x, J y \rangle = 0$. $\square$

For every $x \in \mathcal{V}_\lambda$, $\langle x, J x \rangle = \|\Pi_+ x\|^2 - \|\Pi_- x\|^2 = 0$, so $\|\Pi_+ x\|^2 = \|\Pi_- x\|^2 = \frac{1}{2}\|x\|^2$. By polarization, $V_\pm := \sqrt{2}\,\Pi_\pm|_{\mathcal{V}_\lambda} : \mathcal{V}_\lambda \to \mathcal{H}_\pm$ are linear isometries. Taking an orthonormal basis $\{e_1, \dots, e_k\}$ of $\mathcal{V}_\lambda$ and using skew-adjointness of $i g z$,
$$
k \operatorname{Re}\lambda = \operatorname{Re}\operatorname{tr}\!\big(B_g^{(m)}|_{\mathcal{V}_\lambda}\big)
= \sum_{j=1}^k \langle e_j, (-\Delta) e_j \rangle
= \frac{1}{2}\sum_{j=1}^k \Big(\langle V_+ e_j, A_+ V_+ e_j \rangle + \langle V_- e_j, A_- V_- e_j \rangle\Big)
\ge \frac{1}{2}\sum_{j=1}^k \Big(\mu_j^{(m,+)} + \mu_j^{(m,-)}\Big)
$$
by the Ky Fan / min-max variational principle applied separately on $\mathcal{H}_+$ and $\mathcal{H}_-$. $\square$

Using the Sturm-bracketed Neumann eigenvalues in `verify.py` (Stage 1):
- For $m = 0$: $\mu^{(0,+)} = (0, \alpha_{2,0}^2, \alpha_{0,1}^2, \dots) \approx (0, 11.1696, 20.1907, \dots)$ and $\mu^{(0,-)} = (\alpha_{1,0}^2, \alpha_{3,0}^2, \alpha_{1,1}^2, \dots) \approx (4.3330, 20.3771, 35.2880, \dots)$.
  - $k = 2$: $\operatorname{Re}\lambda \ge (0 + \alpha_{2,0}^2 + \alpha_{1,0}^2 + \alpha_{3,0}^2)/4 > 8.969911$.
  - $k = 3$: $\operatorname{Re}\lambda \ge (0 + \alpha_{2,0}^2 + \alpha_{0,1}^2 + \alpha_{1,0}^2 + \alpha_{3,0}^2 + \alpha_{1,1}^2)/6 > 15.226395$.
- For $m = 1$, $k = 2$: $\operatorname{Re}\lambda \ge (\alpha_{1,0}^2 + \alpha_{3,0}^2 + \alpha_{2,0}^2 + \alpha_{4,0}^2)/4 > 16.941226$.

---

## 3. Proof of Theorem 3 (Gauge-Shifted Harmonic Oscillator Bound) and Woodbury Reduction

Let $u \in \mathcal{D}(B_g^{(m)})$ with $\|u\|_{L^2(\Omega)} = 1$ satisfy $(-\Delta + i g z) u = (\alpha + i\beta) u$, where $\alpha, \beta \in \mathbb{R}$ and $g > 0$. Taking the inner product with $u$ gives $\|\nabla u\|^2 = \alpha$ and $g \langle z u, u \rangle = \beta$, so $\bar{z} := \beta / g \in [-1, 1]$ and $\tilde{z} := z - \bar{z}$ satisfies $\langle \tilde{z} u, u \rangle = 0$.

Testing $(-\Delta + i g \tilde{z} - \alpha) u = 0$ against $\tilde{z} u$ and integrating by parts (using $\partial_n u = 0$ on $\partial\Omega$):
$$
\int_\Omega \tilde{z} |\nabla u|^2\, dx + \int_\Omega (\partial_z u) \bar{u}\, dx + i g \int_\Omega \tilde{z}^2 |u|^2\, dx = 0.
$$
Taking the imaginary part yields the exact identity
$$
\operatorname{Im} \int_\Omega (\partial_z u) \bar{u}\, dx + g \int_\Omega \tilde{z}^2 |u|^2\, dx = 0.
$$
Now let $\gamma > 0$ and define $v := e^{i \frac{\gamma}{2} z} u \in H^1_m(\Omega)$. Since $e^{i \frac{\gamma}{2} z}$ is independent of $\phi$ and has unit modulus, $v$ stays in azimuthal sector $m$, $|v| = |u|$, $|\nabla_\perp v| = |\nabla_\perp u|$, and
$$
\int_\Omega |\partial_z v|^2\, dx = \int_\Omega \left|\partial_z u + i \frac{\gamma}{2} u\right|^2 dx = \int_\Omega |\partial_z u|^2\, dx + \frac{\gamma^2}{4} \|u\|^2 + \gamma \operatorname{Im}\int_\Omega (\partial_z u)\bar{u}\, dx.
$$
Substituting $\operatorname{Im}\int_\Omega (\partial_z u)\bar{u}\, dx = -g \int_\Omega \tilde{z}^2 |v|^2\, dx$ and setting $\omega := \sqrt{\gamma g}$ (so $\gamma = \omega^2 / g$) gives
$$
\alpha + \frac{\omega^4}{4 g^2} = \int_\Omega \Big(|\nabla v|^2 + \omega^2 (z - \bar{z})^2 |v|^2\Big)\, dx \;\ge\; \lambda_1^{\mathrm{Neu},(m)}\!\Big(-\Delta + \omega^2(z - \bar{z})^2;\, \Omega\Big).
$$
This proves Theorem 3. $\square$

### Exact Self-Adjoint Woodbury Reduction (Finite-Dimensional Lower Bound)
Let $P$ be the orthogonal projection in $L^2_m(\Omega)$ onto all Neumann Laplacian eigenmodes with eigenvalue $< M_{\mathrm{cut}}$, and $Q = I - P$, so $A_{QQ} \ge M_{\mathrm{cut}} Q$. Let $W = \omega(z - \bar{z})$, $W_{PP} = P W P$, and $\Delta_Z := P z Q z P = P z^2 P - (P z P)^2 \succeq 0$. For any $x = x_P + x_Q \in H^1_m(\Omega)$ and any $\mu < M_{\mathrm{cut}}$, dropping $\|Q W x\|^2 \ge 0$ and minimizing over $x_Q$ via the Woodbury identity gives:
$$
\langle x, (A + W^2 - \mu) x \rangle
\ge \langle x_P, (A_{PP} - \mu) x_P \rangle + \min_{x_Q}\Big((M_{\mathrm{cut}} - \mu)\|x_Q\|^2 + \|W_{PP} x_P + P W Q x_Q\|^2\Big)
$$
$$
= \left\langle x_P,\; \left(A_{PP} - \mu I_P + W_{PP}\!\left(I_P + \frac{\omega^2}{M_{\mathrm{cut}} - \mu} \Delta_Z\right)^{-1}\! W_{PP}\right) x_P \right\rangle.
$$
By $z \mapsto -z$ symmetry it suffices to certify positivity for $\bar{z} \in [0, 1]$. On each subinterval $[\bar{z}_0 - h, \bar{z}_0 + h]$, writing $W_{PP}(\bar{z}) = W_{PP}(\bar{z}_0) - \omega(\bar{z} - \bar{z}_0) I_P$ and using $0 \preceq K := (I_P + \frac{\omega^2}{M_{\mathrm{cut}}-\mu}\Delta_Z)^{-1} \preceq I_P$ gives for any $\eta \in (0, 1)$:
$$
W_{PP}(\bar{z})^T K W_{PP}(\bar{z}) \;\succeq\; (1 - \eta) W_{PP}(\bar{z}_0)^T K W_{PP}(\bar{z}_0) - (\eta^{-1} - 1)\omega^2 h^2 I_P.
$$
In Stage 2 of `verify.py`, we certify this positive-definiteness across all $\bar{z} \in [0, 1]$, establishing for $\Lambda = 30$:
- $m = 0$: $\mu \ge 38.5$ at $\omega = 55$ $\implies$ empty $\{\operatorname{Re}\lambda \le 30\}$ for all $g > 518.783$;
- $m = 1$: $\mu \ge 34.0$ at $\omega = 35$ $\implies$ empty $\{\operatorname{Re}\lambda \le 30\}$ for all $g > 306.250$;
- $m = 2$: $\mu \ge 41.0$ at $\omega = 35$ $\implies$ empty $\{\operatorname{Re}\lambda \le 30\}$ for all $g > 184.676$;
- $m = 3$: $\mu \ge 49.0$ at $\omega = 35$ $\implies$ empty $\{\operatorname{Re}\lambda \le 30\}$ for all $g > 140.517$;
- $|m| \ge 4$: $\lambda_{4,0} > 31.885 > 30$ $\implies$ empty $\{\operatorname{Re}\lambda \le 30\}$ for all $g > 0$.

---

## 4. Exact Sturm-Complete Basis and Closed-Form Matrix Elements

For $\ell \ge 1$, $u(x) = x j_\ell(x)$ solves $u'' + (1 - \ell(\ell+1)/x^2) u = 0$. Setting $w(x) = x u'(x) - u(x) = x^2 j'_\ell(x)$ gives $w(0) = 0$ and $w'(x) = x(\ell(\ell+1)/x^2 - 1) u(x)$, so $j_\ell(x) > 0$ and $j'_\ell(x) > 0$ on $(0, \sqrt{\ell(\ell+1)}]$. For $x > \sqrt{\ell(\ell+1)}$, $0 < 1 - \ell(\ell+1)/x^2 < 1$, so by Sturm comparison against $v'' + v = 0$, consecutive zeros of $j_\ell$ are strictly more than $\pi$ apart, and $j'_\ell$ has at most one zero between consecutive zeros of $j_\ell$. Verifying sign changes of $j'_\ell$ and single sign-changes of $j_\ell$ on meshes of step $< \pi$ in `mpmath.iv` guarantees complete enumeration of all $\alpha_{\ell, k}^2 < M_{\mathrm{cut}}$ with a certified lower bound $\ge M_{\mathrm{cut}}$ on all omitted eigenvalues.

Normalizing the radial Neumann eigenfunctions by $\phi_{\ell, \alpha}(r) = c_{\ell, \alpha} j_\ell(\alpha r) / j_\ell(\alpha)$ with $c_{\ell, \alpha} = \sqrt{2\alpha^2 / (\alpha^2 - \ell(\ell+1))}$ ($\alpha > 0$) and $c_{0,0} = \sqrt{3}$, exact Lommel-type antiderivatives yield purely algebraic formulas for all radial matrix elements of $r$ and $r^2$ (evaluated in 35-digit `mpmath.iv`, requiring zero numerical quadrature):
$$
\int_0^1 r^3 \phi_{\ell, a} \phi_{\ell+1, b}\, dr = c_{\ell, a} c_{\ell+1, b}\, \frac{a^2 + b^2 - 2\ell^2 - 4\ell}{(a^2 - b^2)^2},
$$
$$
\int_0^1 r^4 \phi_{\ell, a} \phi_{\ell, b}\, dr = c_{\ell, a} c_{\ell, b}\, \frac{2(a^2 + b^2 - 2\ell^2 - 2\ell)}{(a^2 - b^2)^2} \quad (a \ne b),
$$
$$
\int_0^1 r^4 \phi_{\ell, a}^2\, dr = c_{\ell, a}^2\, \frac{2a^4 + 2a^2\ell(\ell+1) - a^2 - 4\ell^4 - 8\ell^3 - \ell^2 + 3\ell}{12 a^4} \quad (a > 0;\; 3/5 \text{ at } a = 0),
$$
$$
\int_0^1 r^4 \phi_{\ell, a} \phi_{\ell+2, b}\, dr = c_{\ell, a} c_{\ell+2, b}\, \frac{2\big(a^4 - 2a^2(\ell^2 + 5\ell + 6) - b^4 + 2b^2\ell(\ell+1) + 8\ell^3 + 36\ell^2 + 36\ell\big)}{(a^2 - b^2)^3}.
$$
Combined with the exact spherical harmonic coupling coefficients $a_\ell = \sqrt{((\ell+1)^2 - m^2)/((2\ell+1)(2\ell+3))}$, these yield rigorous interval enclosures of $A_{PP}, Z_1 = P z P, Z_2 = P z^2 P$, and $\Delta_Z = Z_2 - Z_1^2$ (with verified upper-bound factor $\Delta_Z \preceq D_{\mathrm{up}}^T D_{\mathrm{up}}$).

---

## 5. Energy-Weighted Lyapunov–Schur Global Covering and Window Uniqueness

### 5.1 Half-Plane Exclusion Away from Branch Points
On $\mathcal{H} = \operatorname{Ran}(P) \oplus \operatorname{Ran}(Q)$, $T(\lambda, g) = B_g^{(m)} - \lambda$ has exact Schur complement
$$
S(\lambda, g) = T_{PP}(\lambda, g) + g^2 Z_{PQ} T_{QQ}(\lambda, g)^{-1} Z_{QP}, \qquad \|T_{QQ}(\lambda, g)^{-1}\| \le \frac{1}{M_{\mathrm{cut}} - \operatorname{Re}\lambda - |\operatorname{Im} g|}.
$$
At each center $g_0$, we construct an explicit witness similarity $U = [U_{\mathrm{low}}, U_{\mathrm{high}}]$ (with verified approximate inverse $V$, $\|U^{-1} - V\|_F \le \varepsilon_V$) block-diagonalizing $B_{g_0, P}$ up to residual $E = U^{-1} B_{g_0, P} U - D_0$, where $D_0 = \operatorname{diag}(\mu_1, \dots, \mu_K, H_{\mathrm{high}})$ and all disks $D(\mu_j, r_j)$ are pairwise disjoint and contained in $\{\operatorname{Re}\lambda \le \Lambda_{\mathrm{eff}}\}$ ($\Lambda_{\mathrm{eff}} \ge 30$). Certifying positive-definiteness of $S_H = \operatorname{Re}(H_{\mathrm{high}} - \Lambda_{\mathrm{eff}} I)$ via a witness $C_S$ with $\|I - C_S^H S_H C_S\|_F \le \varepsilon_S < 1$ gives
$$
\big\|C_S^{-1} (H_{\mathrm{high}} - \lambda)^{-1} C_S^{-H}\big\|_2 \le \frac{1}{1 - \varepsilon_S} \qquad \forall\, \operatorname{Re}\lambda \le \Lambda_{\mathrm{eff}}
$$
(uniformly for all $\operatorname{Im}\lambda \in \mathbb{R}$!). Setting $L_R = \operatorname{diag}(r_1^{-1/2}, \dots, r_K^{-1/2}, C_S)$ and $L_L = L_R^H$, we have $\|L_L^{-1}(D_0 - \lambda)^{-1} L_R^{-1}\|_2 \le (1-\varepsilon_S)^{-1}$ on $\Omega_{\mathrm{ext}} = \{\operatorname{Re}\lambda \le \Lambda_{\mathrm{eff}}\} \setminus \bigcup_j D(\mu_j, r_j)$. Since $Z_{QP} = \mathcal{U} \Delta_Z^{1/2}$ with $\|\mathcal{U}\| \le 1$ and $\Delta_Z \preceq D_{\mathrm{up}}^T D_{\mathrm{up}}$, whenever
$$
\rho := \frac{1}{1 - \varepsilon_S}\!\left(\|L_L E L_R\|_2 + \delta \|L_L U^{-1} Z_1 U L_R\|_2 + \frac{(g_0 + \delta)^2}{M_{\mathrm{cut}} - \Lambda_{\mathrm{eff}}} \|L_L U^{-1} D_{\mathrm{up}}^T\|_2 \|D_{\mathrm{up}} U L_R\|_2\right) < 1,
$$
homotopy invariance of the continuum spectral projection proves that for **all** $g \in [g_0 - \delta, g_0 + \delta]$, every continuum eigenvalue of $B_g^{(m)}$ in $\{\operatorname{Re}\lambda \le 30\}$ lies in one of the disjoint multiplicity-$1$ disks $D(\mu_j, r_j)$ (or none if $K = 0$). Hence **no branch point** exists in $[g_0 - \delta, g_0 + \delta] \times \{\operatorname{Re}\lambda \le 30\}$.

*Numerical rigor in `verify.py` (Stages 2–3):*
- All Hermitian eigenvalue bounds (in `rig_norm_2` and the $D_{\mathrm{up}}^T D_{\mathrm{up}} - \Delta_Z \succ 0$ certification) explicitly symmetrize the computed matrix to a strictly Hermitian IEEE-754 float64 matrix $H_{\mathrm{sym}}$, include the exact symmetrization rounding error $e_{\mathrm{sym}}$, apply outward-rounded sign-independent Gershgorin row bounds to $H_{\mathrm{sym}}$, and add $\pm (e_H + e_{\mathrm{sym}})$ via Weyl's inequality.
- In `cover_sector`, every certified step $[g_0 - \delta, g_0 + \delta]$ is shrunk inward by $1\text{ ulp}$ at both ends (`left_cert = nextafter(g0 - delta, +inf)`, `right_cert = nextafter(g0 + delta, -inf)`) and required to satisfy **exact zero-gap overlap** `left_cert <= x` with the previous verified right endpoint `x` (zero gap tolerance).

### 5.2 Unique Simple Square-Root Branching Inside Each of the 7 Windows
Inside each window $[g_* - \delta_*, g_* + \delta_*]$, replacing two $1 \times 1$ blocks by a single balanced $2 \times 2$ Schur block inside $D(\lambda_*, R_{\mathrm{pair}})$ and checking $\rho < 1$ on the **complex** disk $|g - g_*| \le \delta_{\mathbb{C}}$ ($\delta_{\mathbb{C}} > \delta_*$) proves:
1. All other continuum eigenvalues in $\{\operatorname{Re}\lambda \le 30\}$ remain simple;
2. Exactly two continuum eigenvalues $\lambda_1(g), \lambda_2(g)$ lie inside $D(\lambda_*, R_{\mathrm{pair}})$ for all $|g - g_*| \le \delta_{\mathbb{C}}$.

Hence the discriminant $\Delta(g) := (\lambda_1(g) - \lambda_2(g))^2$ is analytic on $|g - g_*| \le \delta_{\mathbb{C}}$, real-valued for real $g$, and satisfies $|\Delta(g)| \le 4 R_{\mathrm{pair}}^2$ there. By Cauchy's inequality,
$$
|\Delta''(g)| \;\le\; \frac{8 R_{\mathrm{pair}}^2 \delta_{\mathbb{C}}}{(\delta_{\mathbb{C}} - \delta_*)^3} \qquad \forall\, g \in [g_* - \delta_*, g_* + \delta_*].
$$
At the exact window endpoints $g_L = g_* - \delta_*$ and $g_R = g_* + \delta_*$, writing the exact left invariant factor $V_2^{\mathrm{ex}} = (V_{2g} U_{2g})^{-1} V_{2g} = (I_2 + \Delta_2) V_{2g}$ with $\|\Delta_2\|_2 \le \|\Delta_2\|_F \le q := \varepsilon_{\mathrm{id}2}/(1 - \varepsilon_{\mathrm{id}2})$, the exact left decoupling residual satisfies
$$
\|R_l^{\mathrm{ex}}\|_F = \|(V_{2g} B_P - T_{11g} V_{2g}) + \Delta_2 (V_{2g} B_P) - T_{11g} \Delta_2 V_{2g}\|_F \le \|R_l\|_F + q\big(\|V_{2g} B_P\|_F + \|T_{11g}\|_2 \|V_{2g}\|_F\big).
$$
Combined with the exact rank-2 Weinstein–Aronszajn factorization $I + g^2(R_{\mathrm{pair}} + R_{\mathrm{ext}})Z_{PQ} T_{QQ}^{-1} Z_{QP} = M_{\mathrm{ext}}(I + M_{\mathrm{ext}}^{-1} g^2 R_{\mathrm{pair}} Z_{PQ} T_{QQ}^{-1} Z_{QP})$ (where $\log\det M_{\mathrm{ext}}$ is analytic on $\overline{D(\lambda_*, R_{\mathrm{pair}})}$ and integrates to zero on $\partial D$), we obtain a tight rigorous bound on $|\Delta(g) - D_2(g)|$ at $g_L, g_R$, certify a strict sign change across $[g_L, g_R]$, and certify $|\frac{\Delta(g_R) - \Delta(g_L)}{g_R - g_L}| > (g_R - g_L) \sup |\Delta''|$ with outward-rounded scalar arithmetic. Thus $\Delta'(g)$ has constant nonzero sign on $[g_L, g_R]$, proving existence and uniqueness of a **single simple zero** $g_{\mathrm{true}} \in (g_L, g_R)$ — automatically a simple square-root branch point ($b_m = 2$).

Because the seven certified $g$-windows across $m = 0, 1, 2$ are pairwise disjoint, no two distinct sector magnitudes $|m_1| \ne |m_2|$ can branch at the same gradient in $\{\operatorname{Re}\lambda \le 30\}$.

---

## 6. High-Precision ($10^{-11}$) Continuum Certificates and Complement Bound $\ge 31.8$

To sharpen all 7 locations to radius $10^{-11}$ and certify the uniform-excitation NMR signal double-pole coefficients $b_*$, we extend the polynomial-witness Schur determinant reduction of Issue #3539 from complement energy $20$ to **$31.8 = 159/5$** by choosing orthonormal columns $E$:
- $m = 0$ ($k = 5$): $\sqrt{3}$, $\frac{\sqrt{7}}{2}(5r^2 - 3)$ in $\ell = 0$, plus $\sqrt{2\ell+3}\,r^\ell Y_\ell^0$ for $\ell = 1, 2, 3$;
- $m = 1$ ($k = 3$): $\sqrt{2\ell+3}\,r^\ell Y_\ell^1$ for $\ell = 1, 2, 3$;
- $m = 2$ ($k = 2$): $\sqrt{2\ell+3}\,r^\ell Y_\ell^2$ for $\ell = 2, 3$.

The complement Neumann energy on $E^\perp$ is certified $\ge 159/5 = 31.8$ in Stage 1 of `verify.py` via:
1. Exact rational degree-9 Bernstein polynomial for $(\ell = 4, L = 159/5 = 31.8)$ (covering all $\ell \ge 4$ by monotonicity);
2. Exact rational degree-9 Bernstein polynomial for the $\ell = 2$ Dirichlet problem at $L = 32$ (covering $\ell = 1, 2, 3$ orthogonal to $r^\ell$ via $w = r^\ell v'$);
3. For $\ell = 0$ orthogonal to $\{1, r^2\}$, Cauchy–Schwarz against the second radial mode $\phi_{0,1}$ ($\langle \phi_{0,1}, r^2 \rangle = 2\sqrt{2}/\alpha_{0,1}^2$, $\|r^2 - \langle\phi_{0,0}, r^2\rangle\phi_{0,0}\|^2 = 4/175$) gives energy $\ge \lambda_{0,1}(1-\theta) + \lambda_{0,2}\theta > 54.09 > 31.8$.

In Stage 4 of `verify.py` (60-digit `mpmath.iv`), all scalar reductions in `rig_solve_linear_iv`, all interval spread additions `val + [-eij, +eij]` in `poly_jets`, the exact rational complement lower bound $159/5$, and the Krawczyk contraction test are evaluated strictly inside outward-rounded `mpmath.iv` arithmetic without float64 downward conversion or round-to-nearest `mp.mpf` endpoint construction. Krawczyk contraction certifies all 7 branch points to radius $10^{-11}$ (ratios $3.9 \times 10^{-8}$ to $3.2 \times 10^{-6}$, residuals $< 10^{-21}$), verifies strict outward-interval nesting inside their Stage-3 global uniqueness boxes, and certifies nonzero opening coefficients $a$ and (for $m = 0$) nonzero NMR double-pole coefficients $b_*$.

---

## 7. What Remains Open

The global question for arbitrarily large spectral height $\operatorname{Re}\lambda > 30$ remains open: our method proves exhaustive order-$\{2,4\}$ classification on $(0, \infty) \times \{\operatorname{Re}\lambda \le 30\}$ (and can be pushed further in $\operatorname{Re}\lambda$ with higher $M_{\mathrm{cut}}$), whereas ruling out accidental codimension-$\ge 2$ degeneracies (triple collisions, nonreal branch points, or cross-sector coincidences) across all $\operatorname{Re}\lambda \in (30, \infty)$ remains open.

---

## References

1. D. S. Grebenkov, *Spectral properties of the Bloch–Torrey operator in three dimensions*, J. Phys. A: Math. Theor. **57**, 125201 (2024), [arXiv:2312.04200v2](https://arxiv.org/abs/2312.04200v2), [DOI:10.1088/1751-8121/ad2d6d](https://doi.org/10.1088/1751-8121/ad2d6d).
2. N. Moutal and D. S. Grebenkov, *Spectral branch points of the Bloch–Torrey operator*, J. Phys. A: Math. Theor. **55**, 455201 (2022), [arXiv:2206.09721v2](https://arxiv.org/abs/2206.09721v2), [DOI:10.1088/1751-8121/ac9ff9](https://doi.org/10.1088/1751-8121/ac9ff9).
3. X. Zhang and Z. Cui, *Physics Commons Issue #3539 (`PC-90410`)* and companion note `spherical-pore-branches` (commit `fd2847295aa71b19f5a33cc00c81a3a7e55d6314`), [Issue #3539](https://github.com/OpenRSI-Foundation/physics-commons/issues/3539).
