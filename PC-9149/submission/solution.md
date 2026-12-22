# Sharp Universal Lieb–Oxford Bounds for Riesz Interactions (PC-9149)

## 1. Problem Statement and Exact Normalization

Fix an integer dimension $d \ge 2$ and a Riesz exponent $0 < s < d$. For a probability density $\rho \in L^1(\mathbb{R}^d) \cap L^{1+s/d}(\mathbb{R}^d)$ with $\int_{\mathbb{R}^d} \rho(x)\,dx = 1$ and $N \ge 2$, let
$$F_N(\rho) := \inf_{\gamma_N \in \mathcal{P}_{\mathrm{sym}}^N(\mathbb{R}^d),\;\gamma_N \mapsto \rho} \int_{(\mathbb{R}^d)^N} \sum_{1 \le i \neq j \le N} \frac{1}{|x_i - x_j|^s}\,d\gamma_N(x_1,\dots,x_N)$$
be the optimal-transport $N$-body Riesz energy with ordered-pair sum $\sum_{i \neq j}$, and let
$$E_{\mathrm{ind}}(N, \rho) := F_N(\rho) - N^2 \iint_{\mathbb{R}^d \times \mathbb{R}^d} \frac{\rho(x)\rho(y)}{|x - y|^s}\,dx\,dy$$
be the indirect Riesz energy. Problem **PC-9149** asks for the smallest universal constant $C_{\mathrm{LO}}(s, d)$ such that
$$E_{\mathrm{ind}}(N, \rho) \ge -C_{\mathrm{LO}}(s, d)\, N^{1 + s/d} \int_{\mathbb{R}^d} \rho(x)^{1 + s/d}\,dx$$
for every $N \ge 2$ and every $\rho \in L^1(\mathbb{R}^d) \cap L^{1+s/d}(\mathbb{R}^d)$ with $\int \rho = 1$.

### Exact Normalization Conversion Against the Literature
Setting $n(x) := N\rho(x)$ (total density with $\int_{\mathbb{R}^d} n = N$), we have
$$N^{1+s/d}\int_{\mathbb{R}^d} \rho(x)^{1+s/d}\,dx = \int_{\mathbb{R}^d} n(x)^{1+s/d}\,dx,$$
while the ordered-pair sum and full mean-field energy are exactly twice the standard physics / DFT unordered-pair indirect energy $\mathcal{E}_{\mathrm{ind}}^{\mathrm{unord}}[n] = \inf_{\mathbb{P} \mapsto n} \mathbb{E}_{\mathbb{P}}\!\left[\sum_{1 \le i < j \le N} |x_i - x_j|^{-s}\right] - \frac{1}{2} \iint |x-y|^{-s} n(x)n(y)\,dx\,dy$. Therefore, throughout this document:
$$C_{\mathrm{LO}}(s, d) = 2\,c_{\mathrm{LO}}(s, d),$$
where $C_{\mathrm{LO}}(s, d)$ is PC-9149's ordered-pair constant (matching Cotar–Petrache, *Adv. Math.* 2019, `arXiv:1706.06008`, Eq. (1.7)) and $c_{\mathrm{LO}}(s, d)$ is the standard unordered-pair constant (matching Lieb–Solovej–Yngvason 1995, Lundholm–Nam–Portmann 2016 `arXiv:1501.04570`, Lewin–Lieb–Seiringer 2022 `arXiv:2203.12473`, Rosenzweig 2026 `arXiv:2608.17155`, and Ye Li 2026 *Phys. Rev. A* 114, 062811). By Rosenzweig (`arXiv:2608.17155`), the fixed-particle constants satisfy $\Lambda_1(s,d) < \Lambda_2(s,d) < \cdots \uparrow c_{\mathrm{LO}}(s, d)$, so $\sup_{N \ge 2} = \sup_{N \ge 1}$; our upper bounds hold for every $N \ge 1$ (and indeed for arbitrary grand-canonical particle numbers).

---

## 2. Summary of Main Results

We establish **three** rigorous, complementary results (all computer-assisted constants certified in outward-rounded IEEE-754 interval arithmetic and 30-digit `mpmath.iv` by the standalone verifier `verify.py` in ~44 seconds):

1. **Theorem 1 (Universal Closed-Form Analytic Upper Bound for ALL $d \ge 2$ and ALL $0 < s < d$ — Zero Hardy–Littlewood Maximal Function)**:
   Using an elementary Onsager truncation inside the Fefferman–de la Llave Hilbert space $H_{\mathrm{FdlL}}$, we prove for **every** $d \ge 2$ and **every** $0 < s < d$:
   $$C_{\mathrm{LO}}(s, d) \le \frac{d}{s^{s/d}(d - s)^{(d-s)/d}}\, A_{\mathrm{FdlL}}(s, d)^{1 - s/d} \left( |\mathbb{S}^{d-1}|\,\frac{d}{s(d-s)}\,(2 M_{d,s})^{1 - s/d} \right)^{s/d},$$
   where
   $$A_{\mathrm{FdlL}}(s, d) = \frac{\sqrt{\pi}}{2^s} \frac{\Gamma\!\left(\frac{d+s}{2} + 1\right)}{\Gamma\!\left(\frac{d}{2} + 1\right)\Gamma\!\left(\frac{s+1}{2}\right)}, \qquad M_{d,s} = \max_{m \in [0, 2]} m^d\,\phi_{d,s}(m) \le 2^d.$$
   This completely eliminates the Vitali-covering / Hardy–Littlewood maximal-function constant $M_{\mathrm{HL}}(s, d) \sim C^d s^{-1}$ of Lundholm–Nam–Portmann (`arXiv:1501.04570`, Lemma 16) and Cotar–Petrache (`arXiv:1706.06008`, Appendix A). For 2D Coulomb ($d = 2, s = 1$), Theorem 1 alone yields $C_{\mathrm{LO}}(1, 2) \le 6.086398$ ($c_{\mathrm{LO}}(1, 2) \le 3.043199$) in five elementary lines—already **158× sharper** than the Lieb–Solovej–Yngvason (1995) gradient-free bound $384\sqrt{2\pi} \approx 962.545$ ($481.2725$ unordered).

2. **Theorem 2 (Exact Higher-Dimensional Isometric Embedding $\mathbb{R}^d \hookrightarrow \mathbb{R}^{s+2}$ + Convex Multi-Channel SDP + Outward-Rounded Interval Certification)**:
   Whenever $s \in \mathbb{Z}_{\ge 1}$ and $D := s + 2 \ge d$, we embed $\mathbb{R}^d \hookrightarrow \mathbb{R}^D$ isometrically so that $|x - y|^{-s} = |\tilde{x} - \tilde{y}|^{-(D-2)}$ becomes the **exact Newtonian / harmonic potential** of $\mathbb{R}^D$! Smearing each point by a $D$-dimensional radial probability measure $\mu$ scaled by the $d$-dimensional length $n(x)^{-1/d}$ restores **exact Newton's theorem** even when $|x|^{-s}$ is subharmonic in $\mathbb{R}^d$ (such as 2D Coulomb $d=2, s=1 \implies D=3$ and 3D inverse-square $d=3, s=2 \implies D=4$). Moreover, rewriting the auxiliary signed measure $\nu = \mu + w$ ($\int dw = 0$) collapses $(\nu, \sigma_1, \dots, \sigma_L)$ into a single positive semidefinite neutral-channel matrix $Q = \sum_\ell v_\ell v_\ell^T \succeq 0$ ($Q\mathbf{1} = 0$), yielding a globally convex SDP in $(Q, f)$ for fixed $\mu$ and exact $C^{1,1}$ corner-plus-curvature interval certification over all five regions of $[0, \infty)^2$.

3. **Theorem 3 (Generalized Fefferman–de la Llave Multi-Band Hilbert-Space Optimization + Interval Certification for Non-Integer Riesz Exponents)**:
   For arbitrary non-integer $0 < s < d$, replacing the sharp cutoff $\mathbf{1}_{R \ge \ell}$ by a monotone multi-band profile $0 \le w(R/\ell) \le 1$ ($w(t)=1$ for $t \ge t_K$) preserves global monotonicity of the dimensionless error kernel and exact compact support on $[0, 2t_K]^2$, enabling fast `mpmath.iv`-backed certification across $(2, 1/2)$, $(2, 3/2)$, $(3, 1/2)$, $(3, 3/2)$, and $(3, 5/2)$.

### Complete Certified Two-Sided Brackets (PC-9149 Ordered-Pair Normalization $C_{\mathrm{LO}}(s, d) = 2 c_{\mathrm{LO}}(s, d)$)

All reported upper bounds are outward-rounded **upward** (ceiling) and all reported lower bounds are outward-rounded **downward** (floor) from verified `mpmath.iv` enclosures.

| Case $(d, s)$ | Method | Certified Lower Bound $L(s, d)$ | Certified Upper Bound $U(s, d)$ | Unordered Upper $U/2$ | Relative Gap $(U-L)/L$ | Prior Literature / Physics Commons Context (ordered) |
|---|---|---:|---:|---:|---:|---|
| **2D Coulomb $(2, 1)$** | Thm. 2 ($D=3$ embedding, $K_{3,1}$ + SDP) | $3.921031578$ ($A_2$) | **$4.39511037$** | **$2.19755519$** | **12.1%** | $384\sqrt{2\pi} \approx 962.5450$ (LSY 1995); accepted **#1289 (PC-4728 Thm. 1)** proves stronger $4.27676264$ ($2.13838132$ unordered) — independent alternative bound |
| **3D Inverse-Square $(3, 2)$** | Thm. 2 ($D=4$ embedding, $K_{4,2}$) | $9.073805886$ (BCC) | **$9.67175568$** | **$4.83587784$** | **6.6%** | Non-explicit HL maximal bound (LNP 2016) |
| **3D Coulomb $(3, 1)$** | Thm. 2 ($D=3$, $K_{3,1}$ + SDP) | $2.888461503$ (BCC) | **$3.13200831$** | **$1.56600416$** | **8.4%** | $3.1530$ (LLS 2022); $3.0684$ (Ye Li, PRA Dec 2026) |
| **2D Riesz $(2, 1/2)$** | Thm. 3 (FdlL multi-band) | $1.929351485$ ($A_2$) | **$2.50941552$** | **$1.25470776$** | **30.1%** | Non-explicit HL maximal bound (LNP 2016) |
| **2D Riesz $(2, 3/2)$** | Thm. 3 (FdlL multi-band) | $10.117741276$ ($A_2$) | **$11.62363929$** | **$5.81181965$** | **14.9%** | Non-explicit HL maximal bound (LNP 2016) |
| **3D Riesz $(3, 1/2)$** | Thm. 3 (FdlL multi-band) | $1.721376803$ (BCC) | **$2.25968922$** | **$1.12984461$** | **31.3%** | Non-explicit HL maximal bound (LNP 2016) |
| **3D Riesz $(3, 3/2)$** | Thm. 3 (FdlL multi-band) | $4.920601616$ (BCC) | **$6.31805629$** | **$3.15902815$** | **28.4%** | Non-explicit HL maximal bound (LNP 2016) |
| **3D Riesz $(3, 5/2)$** | Thm. 3 (FdlL multi-band) | $21.629783251$ (BCC) | **$25.59016649$** | **$12.79508325$** | **18.3%** | Non-explicit HL maximal bound (LNP 2016) |

*Note on lower bounds*: By Lewin, Lieb, and Seiringer (*Floating Wigner crystal with no boundary charge fluctuations*, *Phys. Rev. B* **100**, 035127, 2019, `arXiv:1905.09138`, Section VI, Theorem 2), $e_{\mathrm{Jel}}(d, s) \le e_{\mathrm{UEG}}(d, s) \le e_{\mathrm{per}}(d, s)$ holds for all $\max(0, d - 4) < s < d$ (with equality $e_{\mathrm{Jel}} = e_{\mathrm{UEG}} = e_{\mathrm{per}}$ for $0 < s < d$ in $d = 1, 2$ and for $d - 2 \le s < d$ in $d \ge 3$; see also Cotar–Petrache `arXiv:1706.06008`, `arXiv:1707.07664`). In particular, all eight cases in the table above—including $(d = 3, s = 1/2)$, since $\max(0, 3 - 4) = 0 < 1/2 < 3$—satisfy $C_{\mathrm{LO}}(s, d) \ge C_{\mathrm{UEG}}(s, d) \ge -2 e_{\mathrm{per}}(d, s) \ge -\zeta_{\mathcal{L}}(s)$ for any unit-covolume lattice $\mathcal{L} \subset \mathbb{R}^d$ via the periodic lattice trial configuration. Thus our certified Ewald floor $1.721376803$ for BCC is already a **rigorous lower bound** on $C_{\mathrm{LO}}(1/2, 3)$ (strictly strengthening the elementary $N = 1$ uniform-ball bound $1.343161364$). Every Ewald Epstein zeta value above is certified in 70-digit `mpmath.iv` using a validated positive-term Kummer power series for $\Gamma(a, x)$ (zero point evaluations of `mp.gammainc`) and a proved sphere-packing lattice tail bound propagated outward.

*Note on 2D Coulomb and accepted Physics Commons submissions #1289 and #3845*:
- **Accepted #1289 (`PC-4728`, Theorem 1)** establishes the stronger 2D Coulomb pure-local upper bound $C_2 \le 2.13838132$ in unordered-pair normalization, corresponding to **$C_{\mathrm{LO}}(1, 2) \le 4.27676264$** in PC-9149's ordered-pair normalization. Accordingly, we do **not** claim $4.39511037$ as the 2D Coulomb record; rather, our 3D isometric-embedding SDP certificate $C_{\mathrm{LO}}(1, 2) \le 4.39511037$ ($c_{\mathrm{LO}}(1, 2) \le 2.19755519$) is presented as an **independent alternative bound** (219× tighter than the published Lieb–Solovej–Yngvason 1995 bound $384\sqrt{2\pi} \approx 962.5450$, and 2.69× tighter than Benguria–Gallegos–Tušek 2012's gradient-penalized $C \approx 11.809$ while requiring no gradient term).
- **Accepted #3845 (`PC-9149`)** by Xiao Huang proves the sharp Riesz **endpoint asymptotics** ($C_{\mathrm{LO}}(s, d) = 1 + O_d(s)$ as $s \to 0^+$ and $C_{\mathrm{LO}}(s, d) = |\mathbb{S}^{d-1}|/(d - s) + O_d(1)$ as $s \to d^-$) together with a logarithmic **entropy bound** at $s \to 0^+$. Our work complements #3845 by supplying a universal maximal-function-free closed-form bound across all interior $0 < s < d$ (Theorem 1) and explicit interval-certified two-sided brackets at fixed interior integer and non-integer Riesz exponents (Theorems 2 and 3).

*Note on 3D Coulomb*: For the extensively studied case $(d = 3, s = 1)$, Ye Li (*Phys. Rev. A* 114, 062811, Dec. 10, 2026) holds the published record $c_{\mathrm{LO}}(1, 3) \le 1.5342$ ($C_{\mathrm{LO}}(1, 3) \le 3.0684$). Our certified 12-shell 3D Coulomb bound $C_{\mathrm{LO}}(1, 3) \le 3.13200831$ ($c_{\mathrm{LO}} \le 1.56600416$) strictly improves on Lewin–Lieb–Seiringer (2022, `arXiv:2203.12473`, $1.5765$ / $3.1530$) with full zero-gap interval certification over $[0, \infty)^2$ in ~4–9 seconds, while leaving Ye Li's 3D Coulomb record intact.

---

## 3. Proof of Theorem 1: Universal Analytic Bound for All $d \ge 2$ and $0 < s < d$

### Step 3.1: Fefferman–de la Llave Hilbert Space
Let $B_R(u) = \{x \in \mathbb{R}^d : |x - u| \le R\}$, $\omega_k := |B_1^k| = \pi^{k/2}/\Gamma(k/2+1)$, and $|\mathbb{S}^{d-1}| = 2\pi^{d/2}/\Gamma(d/2)$. By the Fefferman–de la Llave identity for homogeneous potentials (Lieb–Loss *Analysis*, Thm. 9.8; Lundholm–Nam–Portmann `arXiv:1501.04570`, App. A):
$$\frac{1}{|x - y|^s} = c_{d,s} \int_0^\infty \frac{dR}{R^{d+s+1}} \int_{\mathbb{R}^d} \mathbf{1}_{B_R(u)}(x)\,\mathbf{1}_{B_R(u)}(y)\,du,$$
where $h_d(u) := |B_1(0) \cap B_1(u e_1)| = 2\omega_{d-1}\int_{u/2}^1 (1 - t^2)^{(d-1)/2}\,dt$ for $0 \le u \le 2$, and
$$c_{d,s}^{-1} = \int_0^2 u^{s-1} h_d(u)\,du = \frac{2\omega_{d-1}}{s} \int_0^1 (2t)^s (1 - t^2)^{(d-1)/2}\,dt = \frac{2^s \pi^{(d-1)/2}}{s} \frac{\Gamma\!\left(\frac{s+1}{2}\right)}{\Gamma\!\left(\frac{d+s}{2} + 1\right)}.$$
Define the Hilbert space
$$H_{\mathrm{FdlL}} := L^2\!\left(\mathbb{R}^d \times (0, \infty),\; c_{d,s}\,du\,\frac{dR}{R^{d+s+1}}\right).$$

### Step 3.2: Scale-Cutoff Onsager Lower Bound (No Maximal Function)
Given any density $n = N\rho \in L^1(\mathbb{R}^d) \cap L^{1+s/d}(\mathbb{R}^d)$ and a dilation parameter $t > 0$, set the local length scale $\ell(x) := t^{-1} n(x)^{-1/d}$ (for $n(x) > 0$) and assign to each point $x \in \mathbb{R}^d$ the vector $v_x \in H_{\mathrm{FdlL}}$ defined by
$$v_x(u, R) := w\!\left(\frac{R}{\ell(x)}\right) \mathbf{1}_{|x - u| \le R},$$
where $w : (0, \infty) \to [0, 1]$ is any measurable profile with $w(r) = 0$ for small $r$ and $w(r) = 1$ for $r \ge t_K$. For Theorem 1, take the sharp step cutoff $w(r) = \mathbf{1}_{r \ge 1}$.

1. **Pointwise pair lower bound (valid for ALL $0 < s < d$, no superharmonicity needed)**: Because $0 \le w \le 1$, for all $x_i \neq x_j$:
   $$\langle v_{x_i}, v_{x_j} \rangle_{H_{\mathrm{FdlL}}} = c_{d,s}\int_0^\infty w(R/\ell(x_i))\,w(R/\ell(x_j))\,|B_R(x_i) \cap B_R(x_j)|\,\frac{dR}{R^{d+s+1}} \le \frac{1}{|x_i - x_j|^s}.$$
2. **Self-energy**:
   $$\|v_x\|_{H_{\mathrm{FdlL}}}^2 = c_{d,s}\omega_d \int_{\ell(x)}^\infty \frac{dR}{R^{s+1}} = \frac{c_{d,s}\omega_d}{s}\,\ell(x)^{-s} = t^s A_{\mathrm{FdlL}}(s, d)\,n(x)^{s/d},$$
   where cancellation of $s$ and $\pi^{(d-1)/2}$ yields the closed form
   $$A_{\mathrm{FdlL}}(s, d) = \frac{c_{d,s}\omega_d}{s} = \frac{\sqrt{\pi}}{2^s} \frac{\Gamma\!\left(\frac{d+s}{2} + 1\right)}{\Gamma\!\left(\frac{d}{2} + 1\right)\Gamma\!\left(\frac{s+1}{2}\right)}.$$
3. **Onsager expansion in $H_{\mathrm{FdlL}}$**: Let $F := \sum_{i=1}^N v_{x_i}$ and $\eta := \int_{\mathbb{R}^d} n(x) v_x\,dx \in H_{\mathrm{FdlL}}$. Since $\|F - \eta\|_{H_{\mathrm{FdlL}}}^2 \ge 0$,
   $$\sum_{i \neq j} |x_i - x_j|^{-s} \ge \|F\|^2 - \sum_{i=1}^N \|v_{x_i}\|^2 \ge -\|\eta\|^2 + 2\langle F, \eta \rangle - \sum_{i=1}^N \|v_{x_i}\|^2.$$
   Taking expectation against any symmetric $N$-particle law $\gamma_N$ with one-particle marginal $n = N\rho$ gives $\mathbb{E}[2\langle F, \eta\rangle] = 2\|\eta\|^2$, so subtracting the direct energy $\iint n(x)n(y)|x-y|^{-s}\,dx\,dy$ yields
   $$E_{\mathrm{ind}}(N, \rho) \ge -\iint_{\mathbb{R}^d \times \mathbb{R}^d} n(x)n(y)\Big(|x-y|^{-s} - \langle v_x, v_y \rangle_{H_{\mathrm{FdlL}}}\Big)\,dx\,dy - t^s A_{\mathrm{FdlL}}(s, d) \int_{\mathbb{R}^d} n^{1+s/d}\,dx.$$

### Step 3.3: Dimensionless Reduction and Exact Closed-Form Control Function
Set $a := t\,n(x)^{1/d}|x-y|$ and $b := t\,n(y)^{1/d}|x-y|$. For $w(r) = \mathbf{1}_{r \ge 1}$, substituting $u = |x-y|/R$ gives
$$|x - y|^{-s} - \langle v_x, v_y \rangle_{H_{\mathrm{FdlL}}} = |x - y|^{-s}\,\phi_{d,s}(\min(a, b)), \qquad \phi_{d,s}(m) := c_{d,s}\int_{\min(m, 2)}^2 u^{s-1} h_d(u)\,du \in [0, 1],$$
which vanishes identically for $m \ge 2$. Thus $n(x)n(y)(|x-y|^{-s} - \langle v_x, v_y\rangle) = t^{-2d}|x-y|^{-(2d+s)}\Psi(a, b)$ with
$$\Psi(a, b) := a^d b^d\,\phi_{d,s}(\min(a, b)).$$
For any measurable $f : [0, \infty) \to [0, \infty)$ satisfying $\Psi(a, b) \le f(a) + f(b)$ for all $a, b \ge 0$, the change of variables $w = t\,n(x)^{1/d}(y - x)$ gives
$$t^{-2d}\iint_{\mathbb{R}^d \times \mathbb{R}^d} \frac{f(a) + f(b)}{|x-y|^{2d+s}}\,dx\,dy = 2\,t^{-(d-s)}\,J_{d,s}[f] \int_{\mathbb{R}^d} n(x)^{1+s/d}\,dx, \qquad J_{d,s}[f] := |\mathbb{S}^{d-1}|\int_0^\infty \frac{f(r)}{r^{d+s+1}}\,dr.$$
Now let $M_{d,s} := \max_{m \in [0, 2]} m^d \phi_{d,s}(m)$ and define the explicit two-piece control function (with $r_* := (2 M_{d,s})^{1/d}$):
$$f(r) := \begin{cases} \dfrac{1}{2} r^{2d}, & 0 \le r \le r_*, \\[5pt] M_{d,s}\,r^d, & r > r_*. \end{cases}$$
For any $0 \le a \le b$:
- If $b \le r_*$, then $\Psi(a, b) \le a^d b^d \le \frac{1}{2}(a^{2d} + b^{2d}) = f(a) + f(b)$.
- If $b > r_*$, then $\Psi(a, b) = (a^d \phi_{d,s}(a))\,b^d \le M_{d,s} b^d = f(b) \le f(a) + f(b)$.

Computing $J_{d,s}[f]$ in closed form gives
$$J_{d,s}[f] = |\mathbb{S}^{d-1}|\left(\frac{r_*^{d-s}}{2(d-s)} + \frac{M_{d,s} r_*^{-s}}{s}\right) = |\mathbb{S}^{d-1}|\,\frac{d}{2 s(d-s)}\,(2 M_{d,s})^{1 - s/d}.$$
Finally, minimizing $t^s A_{\mathrm{FdlL}} + t^{-(d-s)}\cdot 2 J_{d,s}[f]$ over $t > 0$ yields Theorem 1:
$$C_{\mathrm{LO}}(s, d) \le \frac{d}{s^{s/d}(d-s)^{(d-s)/d}}\,A_{\mathrm{FdlL}}(s, d)^{1-s/d}\big(2 J_{d,s}[f]\big)^{s/d}. \qquad \square$$

Selected certified evaluations of Theorem 1 from `verify.py` (using 30-digit `mpmath.iv` Riemann enclosures of $M_{d,s}$ with outward-rounded decimal ceilings):
- $(d=2, s=1)$: $C_{\mathrm{LO}} \le 6.086398$ ($c_{\mathrm{LO}} \le 3.043199$)
- $(d=3, s=1)$: $C_{\mathrm{LO}} \le 4.658821$ ($c_{\mathrm{LO}} \le 2.329411$)
- $(d=4, s=1)$: $C_{\mathrm{LO}} \le 4.082457$ ($c_{\mathrm{LO}} \le 2.041229$)
- $(d=8, s=1)$: $C_{\mathrm{LO}} \le 3.320198$ ($c_{\mathrm{LO}} \le 1.660099$) — demonstrating complete elimination of the exponential $C^d$ Vitali-covering blowup.

---

## 4. Proof of Theorem 2: Isometric Embedding $\mathbb{R}^d \hookrightarrow \mathbb{R}^{s+2}$ & Multi-Channel SDP

Let $s \in \mathbb{Z}_{\ge 1}$ with $0 < s < d$ and $D := s + 2 \ge d$ (covering $(d=2, s=1) \implies D=3$, $(d=3, s=1) \implies D=3$, and $(d=3, s=2) \implies D=4$). Embed $\mathbb{R}^d \hookrightarrow \mathbb{R}^D$ via $x \mapsto \tilde{x} := (x, 0) \in \mathbb{R}^d \times \mathbb{R}^{D-d}$, so $|\tilde{x} - \tilde{y}|_{\mathbb{R}^D} = |x - y|_{\mathbb{R}^d}$.

### Step 4.1: Exact Higher-Dimensional Newton's Theorem & Positive Definiteness
Because $s = D - 2$, the Riesz kernel $|X - Y|^{-s}$ on $\mathbb{R}^D$ is the **exact harmonic Newtonian kernel** of $\mathbb{R}^D$ ($\Delta_D |X|^{-(D-2)} = -c_D \delta_0$). Define the ordered bilinear form $I_s(\alpha, \beta) := \iint_{\mathbb{R}^D \times \mathbb{R}^D} |X - Y|^{-s}\,d\alpha(X)\,d\beta(Y)$, which is positive semidefinite on finite signed measures of finite energy because $\widehat{|X|^{-s}}(\xi) = c_{D,s}|\xi|^{s-D} > 0$.

Fix strictly positive shell radii $0 < r_0 < r_1 < \dots < r_{K-1}$ and let $\sigma_r$ denote the normalized uniform surface measure on the $(D-1)$-sphere $r\mathbb{S}^{D-1} \subset \mathbb{R}^D$. Choose:
- A smearing probability measure $\mu = \sum_{k=0}^{n_\mu - 1} p_k \sigma_{r_k}$ ($p_k \ge 0$, $\sum p_k = 1$), with finite self-energy $I_s(\mu, \mu) = \sum_{k,l} p_k p_l \max(r_k, r_l)^{-s}$.
- An auxiliary signed radial measure $\nu = \mu + v^{(0)}$ with $\int d\nu = 1$ (so $v^{(0)}$ is neutral) and $L$ additional neutral radial channels $v^{(1)}, \dots, v^{(L)}$ supported on $\{\sigma_{r_k}\}$ with $\sum_{k=0}^{K-1} v^{(\ell)}_k = 0$.

For each $x \in \mathbb{R}^d$, rescale any radial measure $\tau$ on $\mathbb{R}^D$ around $\tilde{x} = (x, 0)$ by the $d$-dimensional length $t^{-1} n(x)^{-1/d}$: $d\tau_x(Y) := d\tau(t\,n(x)^{1/d}(Y - \tilde{x}))$.
1. By **Newton's theorem in $\mathbb{R}^D$**, $I_s(\mu_{x_i}, \mu_{x_j}) \le |\tilde{x}_i - \tilde{x}_j|^{-s} = |x_i - x_j|^{-s}$ for all $x_i \neq x_j \in \mathbb{R}^d$.
2. By scaling, $I_s(\mu_x, \mu_x) = t^s n(x)^{s/d} I_s(\mu, \mu)$.
3. Defining $f := \sum_{i=1}^N \mu_{x_i}$, $\eta := \int_{\mathbb{R}^d} n(x)\nu_x\,dx$, and $\zeta_\ell := \int_{\mathbb{R}^d} n(x) v^{(\ell)}_x\,dx$, the non-negativity $I_s(f - \eta, f - \eta) \ge 0$ and $\sum_{\ell=1}^L I_s(\zeta_\ell, \zeta_\ell) \ge 0$ together with the algebraic identity
   $$I_s(\nu_x, \nu_y) - I_s(\mu_x, \nu_y) - I_s(\nu_x, \mu_y) = -I_s(\mu_x, \mu_y) + I_s(v^{(0)}_x, v^{(0)}_y)$$
   yields, after setting $Q := \sum_{\ell=0}^L v^{(\ell)} (v^{(\ell)})^T \succeq 0$ (which automatically satisfies $Q\mathbf{1} = 0$):
   $$E_{\mathrm{ind}}(N, \rho) \ge -\iint_{\mathbb{R}^d \times \mathbb{R}^d} \frac{t^{-2d}\,\Psi_{\mu, Q}(a, b)}{|x-y|^{2d+s}}\,dx\,dy - t^s I_s(\mu, \mu) \int_{\mathbb{R}^d} n(x)^{1+s/d}\,dx,$$
   where $a = t\,n(x)^{1/d}|x-y|$, $b = t\,n(y)^{1/d}|x-y|$, $M_{\mathrm{eff}} := Q - p p^T$, and
   $$\Psi_{\mu, Q}(a, b) := a^d b^d \left[ 1 + \sum_{k,l=0}^{K-1} (M_{\mathrm{eff}})_{kl}\, K_{D,s}\!\left(\frac{r_k}{a}, \frac{r_l}{b}\right) \right].$$

### Step 4.2: Exact Closed-Form Shell–Shell Kernels $K_{3,1}$ and $K_{4,2}$ and Global $C^{1,1}$ Curvature
For two uniform spheres of radii $r_1, r_2 \ge 0$ centered at distance $1$ in $\mathbb{R}^D$ ($s = D - 2$):
- **Case $D = 3, s = 1$** (2D Coulomb & 3D Coulomb):
  $$K_{3,1}(r_1, r_2) = \begin{cases} 1, & r_1 + r_2 \le 1, \\ 1/r_1, & r_1 \ge 1 + r_2, \\ 1/r_2, & r_2 \ge 1 + r_1, \\ 1 - \dfrac{(r_1 + r_2 - 1)^2}{4 r_1 r_2}, & |r_1 - r_2| < 1 < r_1 + r_2. \end{cases}$$
  Notice $K_{3,1}$ is globally coordinate-wise non-increasing on $[0, \infty)^2$ and globally $C^{1,1}$ on $(0, \infty)^2$. On the intersecting branch, $a^d K_{3,1}(r_k/a, v)$ is a polynomial in $a$ of degree $d + 1$:
  $$a^d K_{3,1}(r_k/a, v) = \frac{v+1}{2v} a^d - \frac{r_k}{4v} a^{d-1} - \frac{(v-1)^2}{4 r_k v} a^{d+1},$$
  giving exact elementary bounds on $\partial_{aa}(a^d K_{3,1}(r_k/a, r_l/b))$ across all four branches with no $1/a$ singularity.

- **Case $D = 4, s = 2$** (3D inverse-square):
  $$K_{4,2}(r_1, r_2) = \frac{2}{\pi}\int_{-1}^1 \frac{\sqrt{1 - t^2}}{\max(1 + r_1^2 + 2 r_1 t,\; r_2^2)}\,dt.$$
  On the disjoint/nested branches $K_{4,2} = 1$, $1/r_1^2$, or $1/r_2^2$; on $|r_1 - r_2| < 1 < r_1 + r_2$, setting $t_0 := (r_2^2 - 1 - r_1^2)/(2 r_1)$, $A := 1 + r_1^2$, $B := 2 r_1$, $C := |1 - r_1^2|$, and $u_0 := (B + A t_0)/r_2^2$:
  $$K_{4,2}(r_1, r_2) = \frac{t_0\sqrt{1-t_0^2} + \arcsin t_0 + \frac{\pi}{2}}{\pi r_2^2} + \frac{1}{2}\min\!\left(1, \frac{1}{r_1^2}\right) - \frac{2}{\pi}\left[\frac{\sqrt{1-t_0^2}}{B} + \frac{A}{B^2}\arcsin t_0 - \frac{C}{B^2}\arcsin u_0\right].$$
  By superharmonicity of $V_{r_2}(Z) = \min(|Z|^{-2}, r_2^{-2})$ in $\mathbb{R}^4$, $K_{4,2}$ is globally non-increasing in $(r_1, r_2)$. Applying Gauss's divergence theorem in $\mathbb{R}^4$ yields the exact second-order radial PDE on the intersecting branch ($s_0 := (r_1^2 - 1 - r_2^2)/(2 r_2)$):
  $$\frac{\partial K_{4,2}}{\partial r_1} = -\frac{2}{\pi r_1^3}\left(s_0\sqrt{1 - s_0^2} + \arcsin s_0 + \frac{\pi}{2}\right), \qquad \frac{\partial^2 K_{4,2}}{\partial r_1^2} + \frac{3}{r_1}\frac{\partial K_{4,2}}{\partial r_1} = -\frac{4\sqrt{1 - t_0^2}}{\pi r_1 r_2^2}.$$
  By the chain rule, the $-3/u$ term cancels cleanly in $\partial_{aa}[a^3 K_{4,2}(r_k/a, r_l/b)]$:
  $$\frac{\partial^2}{\partial a^2}\!\Big[a^3 K_{4,2}(u, v)\Big] = 6a\,K_{4,2}(u, v) - 7 r_k \frac{\partial K_{4,2}}{\partial u}(u, v) - \frac{4 r_k}{\pi v^2}\sqrt{1 - t_0^2}.$$

### Step 4.3: Control Function Parameterization and Exhaustive 5-Region Certification over $[0, \infty)^2$
We parameterize $f(r) \ge 0$ on exact binary-rational IEEE-754 knots $0 < x_0 < x_1 < \dots < x_{M-1}$ (using the **identical** zero-width knot values in both the float64 box coverage and the 30-digit `mpmath.iv` coefficient/integral evaluation!) as piecewise linear in $u = r^d$ for $g(r) = f(r)/r^d$:
$$f(r) = \begin{cases} c_0 r^{2d}, & 0 \le r < x_0, \\ \alpha_i r^d + \beta_i r^{2d}, & x_i \le r \le x_{i+1}\quad (0 \le i \le M-2), \\ g_{M-1} r^d, & r > x_{M-1}. \end{cases}$$
Every segment integral $\int_{x_i}^{x_{i+1}} f(r) r^{-(d+s+1)}\,dr$ is an exact elementary power law (no logarithms even at $s = 1$), evaluated in 30-digit `mpmath.iv`. All `mpmath.iv` $\to$ float64 endpoint conversions are directed strictly outward (`iv_to_float_lo` / `iv_to_float_hi`), all $K^2$ kernel sums use exact IEEE-754 outward-rounded pairwise tree reductions (`sum_up_flat` / `sum_dn_flat`, eliminating ad-hoc summation cushions), and all enclosures explicitly reject nonfinite (`NaN`/`Inf`) values. By symmetry $a \le b$, the verifier proves $\Psi_{\mu, Q}(a, b) \le f(a) + f(b)$ exhaustively across five regions covering all of $\{0 \le a \le b < \infty\}$:
1. **Origin corner $[0, x_0]^2$**: Since $0 \le K_{D,s}(r_k/a, r_l/b) \le (x_0 / r_{\min})^s$, checking $\frac{1}{2}\big(1 + (x_0/r_{\min})^s \sum_{k,l}(M_+)_{kl}\big) \le c_0$ in `mpmath.iv` proves $\Psi \le 2c_0 a^d b^d \le c_0(a^{2d} + b^{2d}) = f(a) + f(b)$.
2. **Small-$a$ strip $[0, x_0] \times [x_0, x_{M-1}]$**: Since $\Psi(a, b) \le 2 c_0 a^d b^d$ and $\max_{a \in [0, x_0]} (2c_0 a^d b^d - c_0 a^{2d}) = 2 c_0 x_0^d b^d - c_0 x_0^{2d}$, verifying the exact 1D quadratic minimum $(\alpha_i - 2c_0 x_0^d) u + \beta_i u^2 + c_0 x_0^{2d} \ge 0$ on every $[x_i^d, x_{i+1}^d]$ certifies the entire strip.
3. **Main compact triangle $x_0 \le a \le b \le x_{M-1}$**: Every disjoint box ($R_Q/a_0 + R_Q/b_0 \le 1$) passes immediately via Newton's theorem ($\Psi \equiv 0$). Remaining boxes are filtered by the 0th-order monotone check and certified via the 2D $C^{1,1}$ corner-plus-curvature lemma:
   $$\max_{B} H(a, b) \le \max_{\text{4 corners of } B} H + \frac{L_a}{8}(a_1 - a_0)^2 + \frac{L_b}{8}(b_1 - b_0)^2 \le 0,$$
   with 2-way adaptive splitting along the axis of larger curvature remainder.
4. **Tail strip $[0, b_{\mathrm{cut}}] \times [x_{M-1}, \infty)$** ($b_{\mathrm{cut}} := R_Q / (1 - R_Q/x_{M-1})$): Substituting $v = 1/b \in [0, 1/x_{M-1}]$ turns the unbounded strip into a compact rectangle, certified via outward-rounded 2D branch-and-bound all the way down to $v = 0$ ($b = +\infty$).
5. **Disjoint far-field $b_{\mathrm{cut}} \le a \le b$, $b \ge x_{M-1}$**: Here $R_Q/a + R_Q/b \le 1$, so by Newton's theorem in $\mathbb{R}^D$, $K_{D,s}(r_k/a, r_l/b) = 1$ for all $k, l$, hence $\Psi_{\mu, Q}(a, b) = a^d b^d(1 - 1 + \mathbf{1}^T Q \mathbf{1}) = 0 \le f(a) + f(b)$ identically.

---

## 5. Proof of Theorem 3: Generalized Fefferman–de la Llave Multi-Band Certification

For non-integer $s \in (0, d)$, fix scale edges $0 < t_0 < t_1 < \dots < t_K$ and a non-decreasing step weight $0 \le w_1 \le \dots \le w_K \le 1$ ($w = 0$ on $[0, t_0)$, $w = w_k$ on $[t_{k-1}, t_k)$, $w = 1$ on $[t_K, \infty)$). Defining $v_x(u, R) = w(R/\ell(x))\mathbf{1}_{|x-u| \le R}$ and $\eta = \int n(x) v_x\,dx$ in $H_{\mathrm{FdlL}}$ yields:
- Exact self-energy:
  $$A(w) = \frac{c_{d,s}\omega_d}{s}\left[t_K^{-s} + \sum_{k=1}^K w_k^2\big(t_{k-1}^{-s} - t_k^{-s}\big)\right].$$
- Dimensionless error kernel $\Psi_w(a, b) = a^d b^d\,\mathrm{br}_w(a, b)$, where
  $$\mathrm{br}_w(a, b) = c_{d,s}\int_0^2 \Big(1 - w(a/u)\,w(b/u)\Big) u^{s-1} h_d(u)\,du \in [0, 1].$$
Because $w$ is non-decreasing, $\mathrm{br}_w(a, b)$ is **globally non-increasing in both $a$ and $b$** (eliminating wrapping error on boxes: $\max_B \mathrm{br}_w = \mathrm{br}_w(a_0, b_0)$!). Moreover:
- On $[0, x_0]^2$, $\mathrm{br}_w \le 1 \implies \Psi_w(a, b) \le a^d b^d \le \frac{1}{2}(a^{2d} + b^{2d})$ holds analytically with $c_0 = 1/2$.
- For $b \ge 2 t_K$, $w(b/u) = 1$ on all of $u \in (0, 2]$, so $\mathrm{br}_w(a, b) = q_1(a)$ is strictly independent of $b$, reducing Region 4 to a 1D check $a^d q_1(a) \le g_{M-1}$ on $[0, 2 t_K]$, and $\Psi_w(a, b) \equiv 0$ on $[2 t_K, \infty)^2$ (Region 5).
- For $\phi_{d,s}(u)$, `verify.py` constructs a 30-digit `mpmath.iv`-certified lookup table on a quadratically spaced grid $x_k = (k/N)^2$ (exact closed form for $d = 3$; exact concavity secant/midpoint-tangent quadrature of $\sqrt{1 - t^2}$ for $d = 2$) with exact Lipschitz cell bounds, and certifies Region 3 via the union of three sufficient conditions (including AM–GM $\mathrm{br}_w(a_0, b_0) \le 2\sqrt{\gamma_a\gamma_b}$, which eliminates diagonal subdivision near $a = b$).

---

## 6. Certified Lower Bounds

1. **Validated Ewald Epstein Zeta Lattice Lower Bounds ($\max(0, d - 4) < s < d$, covering all eight cases)**:
   For a unit-covolume lattice $\mathcal{L} \subset \mathbb{R}^d$ with dual $\mathcal{L}^*$, the Mellin–Poisson Ewald identity gives
   $$-\zeta_{\mathcal{L}}(s) = \frac{\pi^{s/2}}{\Gamma(s/2)}\left[\frac{2}{s} + \frac{2}{d-s} - \sum_{v \in \mathcal{L}\setminus\{0\}} (\pi|v|^2)^{-s/2}\Gamma\!\left(\frac{s}{2}, \pi|v|^2\right) - \sum_{k \in \mathcal{L}^*\setminus\{0\}} (\pi|k|^2)^{-(d-s)/2}\Gamma\!\left(\frac{d-s}{2}, \pi|k|^2\right)\right].$$
   In `verify.py`, every retained term $\Gamma(a, x)$ ($0 < a \le 2$, $x > 0$) is enclosed directly in 70-digit `mpmath.iv` without point evaluations of `mp.gammainc`: using monotonicity in $x > 0$ and the all-positive-term Kummer power series
   $$\gamma(a, x) = x^a e^{-x}\sum_{n=0}^{\infty}\frac{x^n}{(a)_{n+1}}, \qquad 0 \le \sum_{n=N}^{\infty}\frac{x^n}{(a)_{n+1}} \le \frac{x^N / (a)_{N+1}}{1 - x/(a + N + 1)}\quad (N > x),$$
   subtracted from `iv.gamma(a)`. Every omitted shell $R + m < |v| \le R + m + 1$ ($m \ge 0$) is bounded using exact sphere packing ($\# \le ((R + m + 2)/\rho_{\mathcal{L}})^d$ for verified packing radius $\rho_{\mathcal{L}} \ge 1/2$) and the proved inequality $x^{-a}\Gamma(a, x) \le (2/x)e^{-x}$ ($0 < a \le 2$, $x \ge 10$), with all shell tails and final lower endpoints propagated strictly outward in `mpmath.iv`. By Lewin–Lieb–Seiringer (*Phys. Rev. B* **100**, 035127, 2019, `arXiv:1905.09138`, Section VI, Theorem 2), $e_{\mathrm{UEG}}(d, s) \le e_{\mathrm{per}}(d, s)$ holds for all $\max(0, d - 4) < s < d$ (with equality $e_{\mathrm{Jel}} = e_{\mathrm{UEG}} = e_{\mathrm{per}}$ for $0 < s < d$ in $d = 1, 2$ and $d - 2 \le s < d$ in $d \ge 3$, see also Cotar–Petrache `arXiv:1706.06008`, `arXiv:1707.07664`). Consequently, testing the periodic lattice $\mathcal{L}$ in $e_{\mathrm{per}}(d, s)$ makes every certified Ewald lower bound on $-\zeta_{\mathcal{L}}(s)$—including $C_{\mathrm{LO}}(1/2, 3) \ge -\zeta_{\mathrm{BCC}}(1/2) \ge 1.721376803$ at $(d = 3, s = 1/2)$—a **rigorous lower bound** on $C_{\mathrm{LO}}(s, d)$.
2. **Auxiliary $N = 1$ Uniform-Ball Sanity Check for $(d = 3, s = 1/2)$**:
   Testing $\rho = |B_1|^{-1}\mathbf{1}_{B_1}$ in $\Lambda_1^{\mathrm{ord}}(s, 3) < C_{\mathrm{LO}}(s, 3)$ yields the elementary $N = 1$ bound
   $$C_{\mathrm{LO}}(s, 3) \ge \frac{1}{|B_1|^{2 - s/3}}\iint_{B_1 \times B_1} \frac{dx\,dy}{|x-y|^s} = \frac{\frac{16\pi^2}{3}\,2^{3-s}\left(\frac{1}{3-s} - \frac{3}{2(4-s)} + \frac{1}{2(6-s)}\right)}{(4\pi/3)^{2 - s/3}},$$
   giving $1.343161364 < 1.721376803$ (strictly below the rigorous periodic-BCC bound above).

---

## 7. What Is Proved vs. What Remains Open

- **Proved and independently interval-certified**:
  1. The universal closed-form maximal-function-free upper bound (Theorem 1) for all $d \ge 2$ and all $0 < s < d$.
  2. Certified tight upper bounds on $C_{\mathrm{LO}}(s, d)$ for 3D inverse-square $(3, 2)$ ($C_{\mathrm{LO}} \le 9.67175568$, within 6.6% of BCC) and five non-integer Riesz exponents $(2, 1/2), (2, 3/2), (3, 1/2), (3, 3/2), (3, 5/2)$, together with an independent alternative 2D Coulomb bound $C_{\mathrm{LO}}(1, 2) \le 4.39511037$ (219× tighter than LSY 1995, while acknowledging accepted #1289 / PC-4728 Theorem 1's stronger $4.27676264$) and an independent interval-certified 3D Coulomb bound $C_{\mathrm{LO}}(1, 3) \le 3.13200831$ (beating Lewin–Lieb–Seiringer 2022, while noting Ye Li's PRA 2026 record $3.0684$).
  3. Validated 70-digit `mpmath.iv` Ewald lattice lower bounds producing explicit outward-rounded two-sided brackets $[L(s, d), U(s, d)]$ for all eight cases (including the rigorous periodic-BCC floor $C_{\mathrm{LO}}(1/2, 3) \ge 1.721376803$ via Lewin–Lieb–Seiringer `arXiv:1905.09138`, Section VI, Theorem 2).
- **Open**: Determining the exact sharp value of $C_{\mathrm{LO}}(s, d)$ for any $(d, s)$ (in particular proving or disproving whether $C_{\mathrm{LO}}(s, d) = C_{\mathrm{UEG}}(s, d)$ and closing the remaining 6.6%–31.3% gaps between our upper bounds and the lattice lower bounds), proving the lattice comparison $e_{\mathrm{UEG}}(d, s) \le e_{\mathrm{per}}(d, s)$ (and hence $C_{\mathrm{UEG}}(s, d) \ge -\zeta_{\mathcal{L}}(s)$) in the remaining long-range regime $0 < s \le d - 4$ (for $d \ge 5$, beyond the range $\max(0, d - 4) < s < d$ established in Lewin–Lieb–Seiringer `arXiv:1905.09138`, Section VI, Theorem 2), and proving full equality $e_{\mathrm{Jel}}(d, s) = e_{\mathrm{UEG}}(d, s) = e_{\mathrm{per}}(d, s)$ for $0 < s < d - 2$ in $d \ge 3$.

---

## 8. Sources Used

- Physics Commons Issue #1289 (`PC-4728`, accepted), Q. Qian, *Rigorous 2D Lieb–Oxford pure-local bound $C_2 \le 2.13838132$* ($C_{\mathrm{LO}}(1, 2) \le 4.27676264$ ordered), https://github.com/OpenRSI-Foundation/physics-commons/issues/1289
- Physics Commons Issue #3845 (`PC-9149`, accepted), X. Huang, *Endpoint asymptotics of the Riesz Lieb–Oxford constant and an entropy bound at zero*, https://github.com/OpenRSI-Foundation/physics-commons/issues/3845

- C. Cotar and M. Petrache, *Next-order asymptotic expansion for N-marginal optimal transport with Coulomb and Riesz costs*, Adv. Math. 344 (2019), 137–233, https://arxiv.org/abs/1706.06008
- C. Cotar and M. Petrache, *Equality of the Jellium and Uniform Electron Gas next-order asymptotic terms for Coulomb and Riesz potentials*, https://arxiv.org/abs/1707.07664
- D. Lundholm, P. T. Nam, and F. Portmann, *Fractional Hardy–Lieb–Thirring and related inequalities for interacting systems*, Arch. Ration. Mech. Anal. 219 (2016), 1343–1382, https://arxiv.org/abs/1501.04570
- R. D. Benguria, P. Gallegos, and M. Tušek, *A New Estimate on the Two-Dimensional Indirect Coulomb Energy*, Ann. Henri Poincaré 13 (2012), 1733–1744, https://arxiv.org/abs/1106.5772
- M. Lewin, E. H. Lieb, and R. Seiringer, *Floating Wigner crystal with no boundary charge fluctuations*, Phys. Rev. B 100, 035127 (2019), https://arxiv.org/abs/1905.09138 (Section VI, Theorem 2: $e_{\mathrm{Jel}}(d, s) \le e_{\mathrm{UEG}}(d, s) \le e_{\mathrm{per}}(d, s)$ for $\max(0, d - 4) < s < d$)
- M. Lewin, E. H. Lieb, and R. Seiringer, *Improved Lieb–Oxford bound on the indirect and exchange energies*, Lett. Math. Phys. 112, 92 (2022), https://arxiv.org/abs/2203.12473
- M. Seidl, T. Benyahia, D. P. Kooi, and P. Gori-Giorgi, *The Lieb–Oxford bound and the optimal transport limit of DFT*, https://arxiv.org/abs/2202.10800
- M. Rosenzweig, *Fixed-particle-number optimizers for the Lieb–Oxford inequality*, https://arxiv.org/abs/2608.17155
- Y. Li, *Improvement on the Lieb–Oxford bound*, Phys. Rev. A 114, 062811 (2026), https://doi.org/10.1103/mqsm-pwgn (cited and summarized in Y. Li, *Nearly Tight Lieb–Oxford Bound on the Exchange Energy*, https://arxiv.org/abs/2612.19596)
