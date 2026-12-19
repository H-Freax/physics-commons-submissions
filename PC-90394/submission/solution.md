# Global Two-Plane Confinement and a 71× Improved Universal Lower Bound for Multi-Orbital Range-One Chern Bands (PC-90394)

## 1. Problem Setup and Main Results

Let $H(x,y) = \sum_{a,b=-1}^1 H_{ab} e^{i(ax+by)}$ ($H_{-a,-b} = H_{ab}^*$) be an $N \times N$ Hermitian range-one trigonometric polynomial on the torus $\mathbb{T}^2 = (\mathbb{R}/2\pi\mathbb{Z})^2$ ($2 \le N < \infty$). List its eigenvalues in descending order $\lambda_1(x,y) \ge \lambda_2(x,y) \ge \cdots \ge \lambda_N(x,y)$ and define
$$
E(H) = \max_{(x,y)\in\mathbb{T}^2} \max\big\{|\lambda_1(x,y) - 1|,\; |\lambda_2(x,y)|,\; \ldots,\; |\lambda_N(x,y)|\big\}.
$$
Whenever $E = E(H) < 1/2$, the spectral projection $P(x,y) = v(x,y) v(x,y)^\dagger$ onto the unique top eigenline is smooth, with integer Chern number
$$
C(P) = \frac{1}{2\pi i} \int_{[0,2\pi]^2} \operatorname{tr}\big(P[\partial_x P, \partial_y P]\big)\,dx\,dy \in \mathbb{Z}.
$$
Let $\langle \cdot \rangle = \frac{1}{(2\pi)^2}\int_{[0,2\pi]^2} (\cdot)\,dx\,dy$ denote the normalized torus average, and let
$$
L(P) = \min_{\operatorname{rank}\Pi = 2} \langle \operatorname{tr}((I-\Pi)P)\rangle = 1 - \mu_1(\langle P\rangle) - \mu_2(\langle P\rangle)
$$
be the optimal mean orbital leakage outside any constant two-dimensional orbital subspace, where $\mu_1 \ge \mu_2 \ge \cdots \ge \mu_N$ are the eigenvalues of $\langle P\rangle$. The sharp two-orbital benchmark (PC-90377, issue #3404) is
$$
\varepsilon_* = \frac{49 - 20\sqrt{6}}{2} = 0.0051025721682190\ldots
$$

In the PC-90394 proposal (#3408), Zhang and Cui proved a local obstruction $L(P) < \delta \implies E(H) \ge \varepsilon_* + L(P)/57$ (with no numerical value of $\delta$) and proved 3-dimensional confinement along two isolated circles, explicitly noting that obtaining a global constant two-plane on the full torus remained open and that the strongest known universal finite-$N$ lower bound was the area bound $E(H) \ge \exp(-1 - 2\sqrt{2}\pi)/4 \approx 1.27235 \times 10^{-5}$ (#3366).

Here we prove four completely dimension-free ($N$-independent) global theorems valid for **every** finite $N \ge 2$ and **every** nonzero Chern number $C(P) \neq 0$ (not merely $C = 1$):

- **Theorem 1 (Antipodal Large Cut Theorem).** Define the $x$- and $y$-even half-period averages
  $$
  A(y) := \frac{1}{2}\big(H(x,y) + H(x+\pi,y)\big), \qquad B(x) := \frac{1}{2}\big(H(x,y) + H(x,y+\pi)\big),
  $$
  which depend only on $y$ and only on $x$, respectively. Whenever $E < 1/4$ and $C(P) \neq 0$,
  $$
  \min_{y \in [0,2\pi]} \lambda_2\big(A(y)\big) \le E \qquad\text{and}\qquad \min_{x \in [0,2\pi]} \lambda_2\big(B(x)\big) \le E.
  $$
- **Theorem 2 (Exact 4th-Eigenvalue Bound and Global 3-Plane Confinement).** Whenever $E < 1/4$ and $C(P) \neq 0$, the constant Fourier mode $H_{00} = \langle H\rangle$ satisfies $\lambda_4(H_{00}) \le E$ (for all $N \ge 4$). Moreover, there exists an explicit constant subspace $\Pi_3$ of dimension at most $3$ such that $(I-\Pi_3) H_{00} (I-\Pi_3) \preceq E(I-\Pi_3)$ and, **pointwise on the entire torus**,
  $$
  \max_{(x,y)\in\mathbb{T}^2} \operatorname{tr}\big((I-\Pi_3) P(x,y)\big) \le 8 E.
  $$
- **Theorem 3 (Global Linear Leakage Bound and Pointwise 2-Plane Confinement).** Whenever $E < 1/4$ and $C(P) \neq 0$,
  $$
  L(P) \le 8 E - 8 E^2.
  $$
  In particular, every competitor with $E(H) \le \varepsilon_*$ must satisfy $L(P) \le 8\varepsilon_* - 8\varepsilon_*^2 = 0.04061229\ldots$. Furthermore, there exists an explicit constant rank-2 orthogonal projection $\Pi_2$ such that, **pointwise on the entire torus**,
  $$
  \max_{(x,y)\in\mathbb{T}^2} \operatorname{tr}\big((I-\Pi_2) P(x,y)\big) \le \ell_*(E) := \min\left(24 E - 32 E^2,\;\; 4\left(\sqrt{2E} + \frac{E}{1-3E}\right)^2 + 10 E\right).
  $$
  For $E \le \varepsilon_*$, this gives $\max_{x,y} \operatorname{tr}((I-\Pi_2)P(x,y)) \le 0.096142$.
- **Theorem 4 (Unconditional Universal Lower Bound for All Finite $N$).** Compressing $H$ to the constant 2-plane $\Pi_2$ of Theorem 3, removing its trace, and rescaling produces a valid two-orbital range-one model $\widehat{A}$ with $C(\widehat{A}) = C(H) \neq 0$ and
  $$
  E(\widehat{A}) \le \frac{E + \frac{1}{4}\ell_*(E)}{1 - \frac{1}{2}\ell_*(E)} \qquad (\text{whenever } E + \ell_*(E) < 1/2).
  $$
  Combining this with the accepted two-orbital lower bound $E(\widehat{A}) \ge \varepsilon_*$ (PC-90377, #3404) yields the unconditional, dimension-free lower bound valid for **all** $2 \le N < \infty$ and **all** $C \neq 0$:
  $$
  E(H) \ge E_{\mathrm{lb}} = 0.0009058238732677\ldots > \frac{4529}{5000000} = 0.0009058.
  $$
  This improves the best known universal finite-$N$ lower bound (#3366, $\approx 1.27235\times 10^{-5}$) by a factor of **$71.19\times$**, narrowing the gap to $\varepsilon_*$ to a factor of **$5.63$** (and the purely algebraic variant without Davis–Kahan already yields $E(H) \ge 0.000723216\ldots$, a $56.84\times$ improvement).

**Scope and Honesty.** This does **not** settle the full PC-90394 question at the sharp constant $\varepsilon_*$: the remaining open window is $E(H) \in [0.0009058, \varepsilon_*)$ with $L(P) \in [\delta, 0.0406123]$. Our 104-run parallel analytical-gradient L-BFGS-B search across $N = 3, 4, 5, 6$ (Hofstadter and random Chern=1 initializations, unconstrained and $L$-constrained) finds zero models below $\varepsilon_*$, confirms that all unconstrained $C=+1$ runs collapse to $L \to 0, E \to \varepsilon_*$, and reveals that the constrained frontier $E(L)$ saturates Theorem 1 ($\min_y \lambda_2(A(y))/E \in [0.965, 0.998]$) and collapses to an $N$-independent curve for $N \ge 4$ with $L/E \approx 4.13$ (within a factor of $1.93$ of Theorem 3's $L/E \le 8 - 8E$).

---

## 2. Preliminary Identities for Range-One Hamiltonians

Because $H(x,y) = \sum_{a,b \in \{-1,0,1\}} H_{ab} e^{i(ax+by)}$ has frequencies restricted to $\{-1,0,1\}^2$, summing over half-period shifts cancels all odd harmonics:
1. $A(y) := \frac{1}{2}(H(x,y) + H(x+\pi,y)) = \sum_{b=-1}^1 H_{0b} e^{iby}$ is independent of $x$.
2. $B(x) := \frac{1}{2}(H(x,y) + H(x,y+\pi)) = \sum_{a=-1}^1 H_{a0} e^{iax}$ is independent of $y$.
3. For every $(x,y) \in \mathbb{T}^2$,
   $$
   \frac{1}{4}\big(H(x,y) + H(x+\pi,y) + H(x,y+\pi) + H(x+\pi,y+\pi)\big) = H_{00} = \langle H\rangle,
   $$
   and equivalently $A(y) + A(y+\pi) = B(x) + B(x+\pi) = 2 H_{00}$.
4. By definition of $E = E(H)$, $\|H(x,y) - P(x,y)\| \le E$ everywhere on $\mathbb{T}^2$, so
   $$
   P(x,y) - E I \preceq H(x,y) \preceq P(x,y) + E I \qquad \forall (x,y)\in\mathbb{T}^2,
   $$
   and in particular $H(x,y) \succeq -E I$ everywhere and $\|\langle P\rangle - H_{00}\| = \|\langle P - H\rangle\| \le E$.

For any two unit vectors $u, w \in \mathbb{C}^N$ with $c = |\langle u, w\rangle| \in [0,1]$, the rank-$\le 2$ Hermitian operators $\frac{1}{2}(uu^\dagger + ww^\dagger)$ and $uu^\dagger - ww^\dagger$ have nonzero eigenvalues (within $\operatorname{span}\{u,w\}$):
- $\lambda_1\big(\frac{1}{2}(uu^\dagger + ww^\dagger)\big) = \frac{1+c}{2}$, $\lambda_2\big(\frac{1}{2}(uu^\dagger + ww^\dagger)\big) = \frac{1-c}{2}$, and $\lambda_k = 0$ for $k \ge 3$;
- $\lambda_{\pm}(uu^\dagger - ww^\dagger) = \pm\sqrt{1 - c^2} = \pm \sin\angle(u, w)$, and all other eigenvalues $0$.

In particular, $\|uu^\dagger - ww^\dagger\| = \sin\angle(u,w) = \sqrt{1 - |\langle u, w\rangle|^2}$.

---

## 3. Proof of Theorem 1 (Antipodal Large Cut Theorem)

*Proof.* By symmetry between $x$ and $y$, it suffices to prove $\min_y \lambda_2(A(y)) \le E$. Suppose for contradiction that
$$
\lambda_2\big(A(y)\big) > E \qquad \forall y \in [0, 2\pi].
$$
For every $(x,y) \in \mathbb{T}^2$, put $S(x,y) := \frac{1}{2}\big(P(x,y) + P(x+\pi,y)\big)$ and $\Delta(x,y) := A(y) - S(x,y)$. Since $\|H - P\| \le E$, we have $\|\Delta(x,y)\| \le E$ everywhere.

Let $c(x,y) := |\langle v(x,y), v(x+\pi,y)\rangle| \in [0,1]$. By Weyl's inequality,
$$
\frac{1 - c(x,y)}{2} = \lambda_2\big(S(x,y)\big) \ge \lambda_2\big(A(y)\big) - E > 0 \qquad \forall (x,y)\in\mathbb{T}^2.
$$
Hence $c(x,y) < 1$ everywhere, so $P(x,y)$ and $P(x+\pi,y)$ never coincide. Consequently, the antipodal difference $D_x(x,y) := P(x,y) - P(x+\pi,y)$ has two simple nonzero eigenvalues $\pm s(x,y)$ with $s(x,y) = \sqrt{1 - c(x,y)^2} > 0$ everywhere on $\mathbb{T}^2$. Let $Q_+(x,y)$ and $Q_-(x,y)$ be the corresponding smooth rank-1 eigenprojections.

1. **Bundle isomorphism $Q_+ \cong P$.** At any $(x,y)$, write $c = \cos\theta$ with $\theta \in (0,\pi/2]$; in an orthonormal basis of $\operatorname{span}\{v(x,y), v(x+\pi,y)\}$ where $v(x,y) = (\cos\frac{\theta}{2}, \sin\frac{\theta}{2})^T$ and $v(x+\pi,y) = (\cos\frac{\theta}{2}, -\sin\frac{\theta}{2})^T$ (up to a phase), one has $D_x = \sin\theta \begin{pmatrix}0&1\\1&0\end{pmatrix}$, whose $+s$ unit eigenvector is $q_+ = \frac{1}{\sqrt{2}}(1,1)^T$. Therefore
   $$
   \operatorname{tr}\big(P(x,y) Q_+(x,y)\big) = |\langle v(x,y), q_+\rangle|^2 = \frac{1 + \sin\theta}{2} > \frac{1}{2} > 0
   $$
   everywhere on $\mathbb{T}^2$. Thus $v \mapsto Q_+ v / \|Q_+ v\|$ is a global smooth isomorphism between the eigenline bundles $P$ and $Q_+$, giving $c_1(Q_+) = C(P)$.

2. **Chern number of the rank-2 span bundle $R = Q_+ + Q_-$.** Under the orientation-preserving shift $\tau_x(x,y) = (x+\pi, y)$, we have $D_x \circ \tau_x = -D_x$, hence $Q_- = Q_+ \circ \tau_x$. Pullback by $\tau_x$ preserves the first Chern number, so $c_1(Q_-) = c_1(Q_+) = C(P)$. Since $Q_+ Q_- = 0$, the rank-2 orthogonal projection $R(x,y) := Q_+(x,y) + Q_-(x,y)$ (which is the spectral projection onto the two nonzero eigenvalues of $S(x,y)$) satisfies
   $$
   c_1(R) = c_1(Q_+) + c_1(Q_-) = 2 C(P).
   $$
   If $N = 2$, then $R(x,y) \equiv I_2$ is the trivial rank-2 bundle, so $2C(P) = c_1(I_2) = 0$, contradicting $C(P) \neq 0$.

3. **Spectral homotopy for $N \ge 3$.** Consider the linear homotopy of Hermitian matrices on $\mathbb{T}^2 \times [0,1]$,
   $$
   M_t(x,y) := (1 - t)\,S(x,y) + t\,A(y), \qquad t \in [0,1].
   $$
   Writing $M_t = A(y) - (1-t)\Delta(x,y)$ and $M_t = S(x,y) + t\Delta(x,y)$ with $\|\Delta\| \le E$ and $\lambda_3(S) = 0$, Weyl's inequality gives, for every $(x,y) \in \mathbb{T}^2$ and every $t \in [0,1]$,
   $$
   \lambda_2\big(M_t(x,y)\big) \ge \lambda_2\big(A(y)\big) - (1-t)E, \qquad \lambda_3\big(M_t(x,y)\big) \le t E.
   $$
   Subtracting yields a strictly positive spectral gap throughout the homotopy:
   $$
   \lambda_2\big(M_t(x,y)\big) - \lambda_3\big(M_t(x,y)\big) \ge \lambda_2\big(A(y)\big) - E > 0 \qquad \forall (x,y,t) \in \mathbb{T}^2 \times [0,1].
   $$
   Hence the rank-2 spectral projection $\Pi_t(x,y)$ onto the top two eigenvalues of $M_t(x,y)$ is smooth on $\mathbb{T}^2 \times [0,1]$, interpolating between $\Pi_0 = R$ and $\Pi_1(x,y) = \Pi_A(y)$ (the top-2 spectral projection of $A(y)$). Because $\Pi_A(y)$ is independent of $x$, $\partial_x \Pi_A \equiv 0$, so $c_1(\Pi_A) = 0$. By homotopy invariance of the first Chern number,
   $$
   2 C(P) = c_1(R) = c_1(\Pi_A) = 0 \implies C(P) = 0,
   $$
   contradicting $C(P) \neq 0$. Thus $\min_y \lambda_2(A(y)) \le E$. $\square$

---

## 4. Proof of Theorem 2 (Exact 4th-Eigenvalue Bound and Global 3-Plane Confinement)

*Proof.* Let $y_* \in [0,2\pi]$ attain $\lambda_2(A(y_*)) \le E$ by Theorem 1. At $y_* + \pi$, since $\|A(y_*+\pi) - S(x, y_*+\pi)\| \le E$ and $\operatorname{rank} S \le 2$, Weyl's inequality gives $\lambda_3(A(y_*+\pi)) \le E$.

1. **4th eigenvalue of $H_{00}$.** For $N \ge 4$, using $2 H_{00} = A(y_*) + A(y_* + \pi)$ and Weyl's inequality $\lambda_{i+j-1}(X+Y) \le \lambda_i(X) + \lambda_j(Y)$ with $(i,j) = (2,3)$,
   $$
   2 \lambda_4(H_{00}) = \lambda_4\big(A(y_*) + A(y_*+\pi)\big) \le \lambda_2\big(A(y_*)\big) + \lambda_3\big(A(y_*+\pi)\big) \le E + E = 2E,
   $$
   so $\lambda_4(H_{00}) \le E$.

2. **Global 3-plane confinement.** Let $u_*$ be a top unit eigenvector of $A(y_*)$ (unique since $\lambda_1(A(y_*)) \ge 1 - 3E > E$ for $E < 1/4$: indeed $\lambda_1(S) + \lambda_2(S) = 1 \implies \lambda_1(A(y_*)) + \lambda_2(A(y_*)) \ge 1 - 2E$). Let $\Pi_{\mathrm{opp}}$ be the orthogonal projection onto the top two eigenvectors of $A(y_*+\pi)$, and let $\Pi_3$ be the orthogonal projection onto $\operatorname{span}(\operatorname{Ran}\Pi_{\mathrm{opp}}, u_*)$ (dimension $\le 3$). Then $(I-\Pi_3) u_* = 0$ and $(I-\Pi_3)\Pi_{\mathrm{opp}} = 0$, so
   $$
   (I-\Pi_3) A(y_*) (I-\Pi_3) \preceq \lambda_2(A(y_*))(I-\Pi_3) \preceq E(I-\Pi_3),
   $$
   $$
   (I-\Pi_3) A(y_*+\pi) (I-\Pi_3) \preceq \lambda_3(A(y_*+\pi))(I-\Pi_3) \preceq E(I-\Pi_3).
   $$
   Averaging gives $(I-\Pi_3) H_{00} (I-\Pi_3) \preceq E(I-\Pi_3)$.

   Now fix any $(x,y) \in \mathbb{T}^2$ and let $w = (I-\Pi_3)v(x,y)$. If $w = 0$, $\operatorname{tr}((I-\Pi_3)P(x,y)) = 0 \le 8E$. Otherwise put $u = w/\|w\| \in \operatorname{Ran}(I-\Pi_3)$. Since $H(x+\sigma_1, y+\sigma_2) \succeq -E I$ for the three nonzero shifts $(\sigma_1,\sigma_2) \in \{0,\pi\}^2 \setminus \{(0,0)\}$,
   $$
   H(x,y) = 4 H_{00} - \sum_{\sigma \neq (0,0)} H(x+\sigma_1, y+\sigma_2) \preceq 4 H_{00} + 3 E I.
   $$
   On the other hand, $H(x,y) \succeq P(x,y) - E I$, so
   $$
   \|w\|^2 - E = u^\dagger(P(x,y) - E I) u \le u^\dagger H(x,y) u \le u^\dagger (4 H_{00}) u + 3E \le 4 E + 3 E = 7 E.
   $$
   Hence $\operatorname{tr}((I-\Pi_3) P(x,y)) = \|w\|^2 \le 8 E$ for every $(x,y) \in \mathbb{T}^2$. $\square$

---

## 5. Proof of Theorem 3 (Global Linear Leakage Bound and Pointwise 2-Plane Confinement)

*Proof.* By Theorem 1, choose $y_*, x_* \in [0, 2\pi]$ such that $\lambda_2(A(y_*)) \le E$ and $\lambda_2(B(x_*)) \le E$. Define the four corner Hamiltonians and top unit eigenvectors:
$$
H_1 = H(x_*, y_*),\quad H_2 = H(x_*+\pi, y_*),\quad H_3 = H(x_*, y_*+\pi),\quad H_4 = H(x_*+\pi, y_*+\pi),
$$
with top unit eigenvectors $v_1, v_2, v_3, v_4$ and rank-1 projectors $P_j = v_j v_j^\dagger$ ($j=1,2,3,4$).

**Step 1: Antipodal overlaps on the two large cuts.**
Let $c_x = |\langle v_1, v_2\rangle|$ and $c_y = |\langle v_1, v_3\rangle|$. Since $A(y_*) = \frac{1}{2}(H_1 + H_2)$ is within operator norm $E$ of $\frac{1}{2}(P_1 + P_2)$, Weyl's inequality gives
$$
\frac{1 - c_x}{2} = \lambda_2\left(\frac{P_1 + P_2}{2}\right) \le \lambda_2(A(y_*)) + E \le 2E \implies c_x \ge 1 - 4E,
$$
and hence
$$
1 - c_x^2 = (1 - c_x)(1 + c_x) \le 4E(2 - 4E) = 8E - 16E^2.
$$
Identically, from $B(x_*) = \frac{1}{2}(H_1 + H_3)$, we obtain $c_y \ge 1 - 4E$ and $1 - c_y^2 \le 8E - 16E^2$.

**Step 2: Optimal mean leakage bound $L(P) \le 8E - 8E^2$.**
Let $\Pi_2$ be any constant rank-2 orthogonal projection whose range contains $\{v_1, v_4\}$ (extending arbitrarily if $v_1 \parallel v_4$), and set $M_0 := \frac{1}{4}(P_1 + P_2 + P_3 + P_4)$. Since $(I-\Pi_2) v_1 = (I-\Pi_2) v_4 = 0$ and $v_1 \in \operatorname{Ran}(\Pi_2)$,
$$
\|(I-\Pi_2) v_2\|^2 \le 1 - |\langle v_1, v_2\rangle|^2 = 1 - c_x^2 \le 8E - 16E^2,
$$
$$
\|(I-\Pi_2) v_3\|^2 \le 1 - |\langle v_1, v_3\rangle|^2 = 1 - c_y^2 \le 8E - 16E^2.
$$
Therefore
$$
\operatorname{tr}\big((I-\Pi_2) M_0\big) = \frac{1}{4}\big(\|(I-\Pi_2) v_2\|^2 + \|(I-\Pi_2) v_3\|^2\big) \le 4E - 8E^2.
$$
Since $\operatorname{tr}(M_0) = 1$, Ky Fan's variational principle yields
$$
\lambda_1(M_0) + \lambda_2(M_0) \ge \operatorname{tr}(\Pi_2 M_0) = 1 - \operatorname{tr}((I-\Pi_2)M_0) \ge 1 - 4E + 8E^2.
$$
Now $H_{00} = \frac{1}{4}(H_1+H_2+H_3+H_4)$ satisfies $\|H_{00} - M_0\| \le E$, and $\|\langle P\rangle - H_{00}\| \le E$, so $\|\langle P\rangle - M_0\| \le 2E$. By Weyl's inequality applied to the top two eigenvalues,
$$
\mu_1(\langle P\rangle) + \mu_2(\langle P\rangle) \ge \lambda_1(M_0) + \lambda_2(M_0) - 4E \ge 1 - 8E + 8E^2.
$$
Hence $L(P) = 1 - \mu_1(\langle P\rangle) - \mu_2(\langle P\rangle) \le 8E - 8E^2$.

**Step 3: Pointwise 2-plane confinement (algebraic bound $24E - 32E^2$).**
Let $u \in \operatorname{Ran}(I-\Pi_2)$ be any unit vector. Since $u \perp v_1$ and $u \perp v_4$, we have $u^\dagger H_1 u \le E$, $u^\dagger H_4 u \le E$, and for $j \in \{2,3\}$, $H_j \preceq P_j + E I$ gives $u^\dagger H_j u \le |\langle u, v_j\rangle|^2 + E \le \|(I-\Pi_2) v_j\|^2 + E \le 9E - 16E^2$. Summing over $j=1,2,3,4$ yields
$$
u^\dagger (4 H_{00}) u = \sum_{j=1}^4 u^\dagger H_j u \le 20E - 32E^2.
$$
As in Theorem 2, for any $(x,y) \in \mathbb{T}^2$ with $w = (I-\Pi_2)v(x,y) \neq 0$ and $u = w/\|w\|$,
$$
\|w\|^2 - E \le u^\dagger H(x,y) u \le u^\dagger (4 H_{00}) u + 3E \le 23E - 32E^2,
$$
so $\operatorname{tr}((I-\Pi_2) P(x,y)) = \|w\|^2 \le 24E - 32E^2$.

**Step 4: Sharpened pointwise bound via elementary Davis–Kahan.**
Observe the exact identity
$$
4 H_{00} = 2 A(y_*) + 2 B(x_*) - H_1 + H_4.
$$
Let $u_*$ and $v_*$ be the top unit eigenvectors of $A(y_*)$ and $B(x_*)$, respectively. Since $\lambda_1(2A(y_*)) \le 2 + 2E$ and $\lambda_2(2A(y_*)) \le 2E$, we have
$$
2 A(y_*) \preceq (2 + 2E) u_* u_*^\dagger + 2E (I - u_* u_*^\dagger) = 2 u_* u_*^\dagger + 2E I,
$$
and likewise $2 B(x_*) \preceq 2 v_* v_*^\dagger + 2E I$. For any unit vector $u \perp \Pi_2 = \operatorname{span}\{v_1, v_4\}$, we have $u \perp v_1$ (so $-u^\dagger H_1 u \le E$ since $H_1 \succeq -EI$), $u \perp v_4$ (so $u^\dagger H_4 u \le E$), and $|\langle u, u_*\rangle| \le \|(I - P_1) u_*\| = \sin\angle(v_1, u_*)$, $|\langle u, v_*\rangle| \le \sin\angle(v_1, v_*)$. Therefore
$$
u^\dagger (4 H_{00}) u \le 2\sin^2\angle(v_1, u_*) + 2\sin^2\angle(v_1, v_*) + 6E.
$$
To bound $\sin\angle(v_1, u_*)$, let $q_x$ be the top unit eigenvector of $X = \frac{1}{2}(P_1 + P_2)$ (taking $q_x = v_1$ if $c_x = 1$). Then $|\langle v_1, q_x\rangle|^2 = \frac{1+c_x}{2}$, so
$$
\sin\angle(v_1, q_x) = \sqrt{\frac{1 - c_x}{2}} \le \sqrt{2E}.
$$
Setting $Y = A(y_*)$ and $Q_{u_*} = I - u_* u_*^\dagger$, we have $\|X - Y\| \le E$, $\lambda_1(X) = \frac{1+c_x}{2} \ge 1 - 2E$, and $Q_{u_*} Y Q_{u_*} \preceq \lambda_2(Y) Q_{u_*} \preceq E Q_{u_*}$. From $Q_{u_*}(\lambda_1(X) I - Y) Q_{u_*} q_x = Q_{u_*}(X - Y) q_x$,
$$
(1 - 3E)\,\sin\angle(q_x, u_*) \le (\lambda_1(X) - \lambda_2(Y))\|Q_{u_*} q_x\| \le \|X - Y\| \le E \implies \sin\angle(q_x, u_*) \le \frac{E}{1-3E}.
$$
By the operator-norm triangle inequality on rank-1 projections,
$$
\sin\angle(v_1, u_*) = \|P_{v_1} - P_{u_*}\| \le \|P_{v_1} - P_{q_x}\| + \|P_{q_x} - P_{u_*}\| \le \sqrt{2E} + \frac{E}{1 - 3E}.
$$
The same bound holds for $\sin\angle(v_1, v_*)$. Combining with $\ell(x,y) \le u^\dagger(4 H_{00})u + 4E$ yields
$$
\max_{(x,y)\in\mathbb{T}^2} \operatorname{tr}\big((I-\Pi_2) P(x,y)\big) \le 4\left(\sqrt{2E} + \frac{E}{1-3E}\right)^2 + 10E. \qquad \square
$$

---

## 6. Proof of Theorem 4 (Unconditional Universal Lower Bound for All Finite $N$)

*Proof.* Assume $E = E(H) < 1/4$ and $E + \ell_*(E) < 1/2$ (otherwise $E > 0.024 \gg E_{\mathrm{lb}}$ automatically). Let $\Pi_2$ be the constant rank-2 orthogonal projection from Theorem 3, identify $\operatorname{Ran}(\Pi_2) \cong \mathbb{C}^2$, and define the $2\times 2$ range-one compression
$$
A(x,y) := \Pi_2 H(x,y) \Pi_2
$$
with eigenvalues $a_+(x,y) \ge a_-(x,y)$. Put $\ell(x,y) := \operatorname{tr}((I-\Pi_2) P(x,y)) \le \ell_*(E)$.

1. **Preservation of Chern number.** Since $\ell(x,y) \le \ell_*(E) < 1$, the projected vector $w(x,y) = \Pi_2 v(x,y)$ is nowhere zero, so the rank-1 projection $R(x,y) = w(x,y) w(x,y)^\dagger / \|w(x,y)\|^2$ on $\mathbb{C}^2$ is bundle-isomorphic to $P$ and satisfies $c_1(R) = C(P)$. Since $\Pi_2 P(x,y) \Pi_2 = (1 - \ell(x,y)) R(x,y)$,
   $$
   \|A(x,y) - R(x,y)\| \le \|\Pi_2(H - P)\Pi_2\| + \ell(x,y) \le E + \ell_*(E) < \frac{1}{2}.
   $$
   Along the linear homotopy $K_t = (1-t) R + t A$ ($t \in [0,1]$), Weyl's inequality gives $\lambda_1(K_t) - \lambda_2(K_t) \ge 1 - 2(E + \ell_*(E)) > 0$ everywhere on $\mathbb{T}^2$. Thus the top eigenline projection $P_A$ of $A$ satisfies $c_1(P_A) = c_1(R) = C(P) \neq 0$.

2. **Eigenvalue bounds and traceless rescaling.** By Cauchy interlacing on $H(x,y)$:
   $$
   a_+(x,y) \le \lambda_1(x,y) \le 1 + E, \qquad -E \le \lambda_N(x,y) \le a_-(x,y) \le \lambda_2(x,y) \le E.
   $$
   Testing $A(x,y)$ on the unit vector $w(x,y)/\|w(x,y)\|$ (whose squared overlap with $v(x,y)$ is $1 - \ell(x,y)$) gives
   $$
   a_+(x,y) \ge (1 - E)(1 - \ell(x,y)) - E \ell(x,y) = 1 - E - \ell(x,y) \ge 1 - E - \ell_*(E).
   $$
   Now define the traceless-rescaled two-orbital range-one Hermitian trigonometric polynomial
   $$
   \widehat{A}(x,y) := \frac{1}{2} I_2 + \frac{2}{2 - \ell_*(E)} \left(A(x,y) - \frac{1}{2}\operatorname{tr}(A(x,y))\,I_2\right).
   $$
   Because $\operatorname{tr}(A(x,y))$ has frequencies in $\{-1,0,1\}^2$, $\widehat{A}(x,y)$ is strictly range-one; subtracting a scalar multiple of $I_2$ and multiplying by $\frac{2}{2-\ell_*(E)} > 0$ leaves all eigenvectors unchanged, so $C(\widehat{A}) = C(P) \neq 0$. Its eigenvalues are $\frac{1}{2} \pm \frac{a_+(x,y) - a_-(x,y)}{2 - \ell_*(E)}$, where
   $$
   1 - 2E - \ell_*(E) \le a_+(x,y) - a_-(x,y) \le 1 + 2E.
   $$
   Dividing by $2 - \ell_*(E)$ gives
   $$
   \frac{1}{2} - \frac{E + \frac{1}{4}\ell_*(E)}{1 - \frac{1}{2}\ell_*(E)} \le \frac{a_+(x,y) - a_-(x,y)}{2 - \ell_*(E)} \le \frac{1}{2} + \frac{E + \frac{1}{4}\ell_*(E)}{1 - \frac{1}{2}\ell_*(E)},
   $$
   and hence
   $$
   E(\widehat{A}) \le \frac{E + \frac{1}{4}\ell_*(E)}{1 - \frac{1}{2}\ell_*(E)}.
   $$

3. **Application of the sharp two-orbital bound (PC-90377, #3404).** Every two-orbital range-one model with $C(\widehat{A}) \neq 0$ satisfies $E(\widehat{A}) \ge \varepsilon_* = (49 - 20\sqrt{6})/2$. Thus
   $$
   \frac{E + \frac{1}{4}\ell_*(E)}{1 - \frac{1}{2}\ell_*(E)} \ge \varepsilon_*.
   $$
   Both $\ell_{\mathrm{DK}}(E) = 4(\sqrt{2E} + \frac{E}{1-3E})^2 + 10E$ and $\ell_{\mathrm{alg}}(E) = 24E - 32E^2$ are strictly increasing on $(0, 1/4)$, as is $\eta(E) = \frac{E + \frac{1}{4}\ell(E)}{1 - \frac{1}{2}\ell(E)}$. Solving $\eta(E) = \varepsilon_*$ yields
   $$
   E_{\mathrm{lb}} = 0.000905823873267759\ldots \quad (\text{and } E_{\mathrm{lb,alg}} = 0.000723216575779896\ldots).
   $$
   Exact rational arithmetic (`verify.py`) certifies that at $E_0 = 4529/5000000 = 0.0009058$ (with rational upper bound $u = 425629/10^7 \ge \sqrt{2 E_0}$), $(49 - 2\eta(E_0))^2 > 2400$, proving $E(H) > 0.0009058$ rigorously without floating-point error. $\square$

---

## 7. Numerical Search and Empirical Frontier ($N = 3, 4, 5, 6$)

To test whether any multi-orbital model beats $\varepsilon_*$ and to measure the tightness of Theorems 1–3, we ran 104 parallel analytical-gradient L-BFGS-B minimax optimizations across $N = 3, 4, 5, 6$ starting from both pure nearest-neighbor Hofstadter models ($1\times 3$, $1\times 4$, $1\times 5$, $2\times 3$) and 76 independent random range-one Chern=1 initializations (24 each for $N=3,4$, 16 for $N=5$, 12 for $N=6$), both unconstrained and with lower-bound penalties on $L(P)$:

- **Unconstrained search**: Zero models achieved $E(H) < \varepsilon_*$. Every trajectory remaining in the $C = +1$ sector collapsed monotonically to $L(P) \to 0$ and $E(H) \to \varepsilon_*$ (best grid values on $64\times 64$: $E = 0.005133$ for $N=3,5$, $0.005144$ for $N=4$, $0.005147$ for $N=6$, all with $L < 8\times 10^{-4}$; polishing $N=3$ at $\beta = 3\times 10^4$ reaches $E = 0.0051236, L = 0.000447$).
- **Constrained frontier $E(L)$**:
  - For $N = 4, 5, 6$, the constrained optima collapse to the **same** dimension-independent frontier:
    - $L = 0.1400 \implies E = 0.03385$ ($L/E = 4.136$),
    - $L = 0.1877 \implies E = 0.04547$ ($L/E = 4.127$),
    - $L = 0.2348 \implies E = 0.05746$ ($L/E = 4.086$),
    directly explained by Theorem 2 ($\lambda_4(H_{00}) \le E$, confining the active spectrum to 3–4 orbitals).
  - Across the entire $E(L)$ curve for $N = 3, 4$, $\min_y \lambda_2(A(y))/E \in [0.965, 0.998]$, confirming near-exact saturation of Theorem 1.
  - A negative control — the exact flat ($E = 0$) range-one $N = 4$ projector $P(x,y) = v(x,y)v(x,y)^\dagger$ with $v(x,y) = \frac{1}{2}(1, e^{ix}, e^{iy}, e^{i(x+y)})^T$ — has $C = 0$, $L(P) = 1/2$, and $\min_y \lambda_2(A(y)) = 1/2 \gg E$, verifying that $C \neq 0$ is strictly necessary in Theorems 1–3.

---

## 8. Sources Used

1. PC-90394 proposal and companion note: Xinglang Zhang and Zhiqing Cui, *Can extra orbitals improve the two-orbital flatness benchmark for a single Chern band?*, OpenRSI Physics Commons issue #3408 (https://github.com/OpenRSI-Foundation/physics-commons/issues/3408) and repository `DelicateNorman/chern-spectator-orbitals` (https://github.com/DelicateNorman/chern-spectator-orbitals/tree/9e89bf739d983a9e8ed1e061ef833299a873ca69).
2. PC-90377 accepted solution: Xinglang Zhang, *Sharp two-orbital Chern flatness without symmetry and classification of all minimizers*, OpenRSI Physics Commons issue #3404 (https://github.com/OpenRSI-Foundation/physics-commons/issues/3404) and repository `DelicateNorman/chern-two-orbitals` (https://github.com/DelicateNorman/chern-two-orbitals/tree/25b28ae1bc18de57714ba98d19e228450ecaf607).
3. Universal area lower bound benchmark: OpenRSI Physics Commons issue #3366 (https://github.com/OpenRSI-Foundation/physics-commons/issues/3366).
