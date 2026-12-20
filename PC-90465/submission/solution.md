# Sharp Matrix-Autocorrelation Bounds and a Dual Barrier for Hidden Gravitational Inertia (PC-90465)

## 1. Problem Statement and Summary of Results

We address **PC-90465** (Physics Commons Issue #3640): in Newtonian gravity, let $K \subset \mathbb{R}^3$ be a compact convex body of constant unit density and volume $M = 4\pi/3$ satisfying $\frac{1}{2} B \subset K \subset 2 B$ (where $B$ is the closed unit ball centered at the origin) whose exterior gravitational multipoles through degree $N \ge 2$ coincide with those of $B$, i.e., $\int_K P(x)\,dx = 0$ for every real homogeneous harmonic polynomial $P$ of degree $1, \dots, N$. Writing $I(K) = \frac{2}{3}\int_K |x|^2\,dx$ and $I(B) = 2M/5$, let $D_N = \sup_K [I(K)/I(B) - 1]$. The open question asks to prove or disprove
$$
\lim_{N\to\infty} N^4 D_N = \frac{172\pi^4}{729} \approx 22.98266620.
$$

In §§3–9 of the pinned reference note (*Inertia hidden from a finite gravity field expansion*, `DelicateNorman/hidden-gravity-inertia`, commit `281416cf854be0c9d44f23e06095d040ba63c6e4`), the proposers proved that the limit exists and satisfies the exact planar variational reduction
$$
\lim_{N\to\infty} N^4 D_N = 5 V,
$$
where $V = \sup \langle f^2 \rangle$ over all full-rank period lattices $\Lambda \subset \mathbb{R}^2$ and all smooth real $\Lambda$-periodic functions $f : \mathbb{R}^2/\Lambda \to \mathbb{R}$ satisfying
$$
H(x) := I_2 + \nabla^2 f(x) \succeq 0 \quad \forall x \in \mathbb{R}^2, \qquad
\hat{f}(k) = 0 \quad \forall k \in \Lambda^* \text{ with } |k| < 1
$$
(including $k = 0$, with Fourier convention $f(x) = \sum_{k \in \Lambda^*} \hat{f}(k) e^{i k \cdot x}$ and cell mean $\langle \cdot \rangle$). Prior to this work, the best known bounds were
$$
\frac{172\pi^4}{3645} \approx 4.59653324 \le V \le \frac{208}{21} \approx 9.90476190,
\qquad
\frac{172\pi^4}{729} \approx 22.98266620 \le \lim_{N\to\infty} N^4 D_N \le \frac{1040}{21} \approx 49.52380952.
$$

In this paper, we introduce a **2-point matrix-autocorrelation harmonic-analysis framework** exploiting the full $O(2)$-invariant positive-semidefinite bilinear cone on $H(x) \otimes H(x+h)$, together with the rank-one spectral structure $\widehat{H}(k) = -k k^T \hat{f}(k)$ ($k \neq 0$) versus the isotropic mean $\widehat{H}(0) = I_2$. We establish three rigorously certified theorems:

1. **Proposition 1 (4-Term Purely Algebraic Bound, Exact Sturm Proof over $\mathbb{Q}$).** Using four explicit single-scale exponential terms $r^{n-1} e^{-2r}$ on two integer-parameter rays, the positivity condition reduces (after exact polynomial GCD cancellation) to a single degree-15 polynomial over $\mathbb{Q}$ divided by $X^{13}$, certified with zero floating-point arithmetic by exact Sturm root counting:
   $$
   V \le \frac{66383}{10000} = 6.6383, \qquad
   \lim_{N\to\infty} N^4 D_N = 5 V \le \frac{66383}{2000} = 33.1915.
   $$

2. **Theorem 1 (Sharp Certified General Upper Bound).** Using an explicit 36-term rational-weighted combination of exponential ($r^{n-1} e^{-4r}$) and Gaussian-Laguerre ($r^{2k} e^{-a r^2}$, $a \in \{2, 4, 8\}$) kernels, certified for all $s \in [1, \infty)$ by an exact Sturm tail proof on $[80, \infty)$, a monotonic Laguerre tail bound ($< 10^{-21}$), and 8th-order Bessel-Taylor outward-rounded interval arithmetic (`mpmath.iv`) on $[1, 80]$:
   $$
   V \le \frac{54642673721}{10000000000} = 5.4642673721, \qquad
   \lim_{N\to\infty} N^4 D_N = 5 V \le \frac{54642673721}{2000000000} = 27.3213368605.
   $$
   This improves the published upper bound on $\lim_{N\to\infty} N^4 D_N$ from $\frac{1040}{21} \approx 49.5238$ to $27.3213$, **eliminating $83.65\%$ of the open gap** above the conjectured triangular value $\frac{172\pi^4}{729} \approx 22.9827$ (and approaching within $0.13\%$ of the numerical 2-point LP limit $V_{\mathrm{2pt}} \approx 5.45734$).

3. **Theorem 2 (Exact Dual Barrier for All 2-Point Bilinear Bounds).** Let $V_{\mathrm{2pt}}$ denote the infimum of upper bounds on $V$ provable from any $O(2)$-invariant nonnegative bilinear form in $H(x)$ and $H(x+h)$. By exhibiting an explicit 8-atom rational radial spectral measure $\nu$ certified on $[0, \infty)$ via a self-contained Bessel-ODE Lyapunov tail bound on $[117, \infty)$ and 4th-order Bessel-Taylor interval arithmetic on $[0, 117]$, we prove
   $$
   V_{\mathrm{2pt}} \ge \frac{275588002392436008484186990129574368091205793644597991661056103882937}{53475496229407972077113318491842690387501578389528800597145718560000} \approx 5.1535380094
   $$
   ($5 V_{\mathrm{2pt}} \ge 25.7676900472 > \frac{172\pi^4}{729}$). Consequently, **no 2-point bilinear matrix-autocorrelation proof can prove the full triangular conjecture $V = \frac{172\pi^4}{3645}$**: closing the remaining $16.35\%$ gap requires higher-order (3-point/phase-sensitive or nonlinear convexity) constraints.

We also audit the proposer's 3D-to-2D limit reduction (§§3–9 of the reference note), confirm its validity, and document an extensive Prong A counterexample search (direct spectrahedron maximization, Legendre-Moreau envelope optimization on the triangular torus, and multi-site power diagrams with explicit low-frequency cancellation on 14 supercell tori), none of which exceeded $V_\triangle = \frac{172\pi^4}{3645}$. All rigorous checks are reproduced deterministically by `submission/verify.py` (Python standard library + `mpmath` only, zero warnings under `python3 -B -I -W error`).

---

## 2. The $O(2)$-Invariant PSD Bilinear Cone and Bessel–Hankel Reduction

Let $f : \mathbb{R}^2/\Lambda \to \mathbb{R}$ be smooth, real, $\Lambda$-periodic, with $\hat{f}(k) = 0$ for all $|k| < 1$ and $H(x) := I_2 + \nabla^2 f(x) \succeq 0$ everywhere. Its Fourier coefficients are
$$
\widehat{H}(0) = I_2, \qquad \widehat{H}(k) = -k k^T \hat{f}(k) \quad (k \in \Lambda^* \setminus \{0\}).
$$

### 2.1 Complete Characterization of the $O(2)$-Invariant Bilinear Cone $\mathcal{K}$

Fix a nonzero displacement vector $h = r u \in \mathbb{R}^2$ ($r = |h| > 0$, $u \in S^1$) and let $u_\perp \in S^1$ be orthogonal to $u$. Writing any two symmetric $2\times 2$ matrices $A, B$ in the orthonormal frame $(u, u_\perp)$ as
$$
A = \begin{pmatrix} a_{11} & a_{12} \\ a_{12} & a_{22} \end{pmatrix}, \qquad
B = \begin{pmatrix} b_{11} & b_{12} \\ b_{12} & b_{22} \end{pmatrix},
$$
every bilinear form $Q(A, B)$ invariant under $O(2)$ rotations and reflections fixing $u$ and symmetric under $A \leftrightarrow B$ has the form
$$
Q_c(A, B) = c_1 a_{11} b_{11} + c_2 a_{22} b_{22} + c_3 (a_{11} b_{22} + a_{22} b_{11}) + 2 c_4 a_{12} b_{12}.
$$

**Lemma 2.1 (Cone Characterization).** *$Q_c(A, B) \ge 0$ for all symmetric $2\times 2$ positive-semidefinite matrices $A, B \succeq 0$ if and only if*
$$
(c_1, c_2, c_3, c_4) \in \mathcal{K} := \big\{ (c_1, c_2, c_3, c_4) \in \mathbb{R}^4 : c_1 \ge 0,\ c_2 \ge 0,\ c_3 \ge 0,\ |c_4| \le c_3 + \sqrt{c_1 c_2} \big\}.
$$

*Proof.* Every $2\times 2$ PSD matrix is a nonnegative sum of rank-one matrices $v v^T$, so $Q_c(A, B) \ge 0$ for all $A, B \succeq 0$ if and only if $Q_c(v v^T, w w^T) \ge 0$ for all $v = (v_1, v_2), w = (w_1, w_2) \in \mathbb{R}^2$. Evaluating gives
$$
Q_c(v v^T, w w^T) = c_1 v_1^2 w_1^2 + c_2 v_2^2 w_2^2 + c_3 (v_1^2 w_2^2 + v_2^2 w_1^2) + 2 c_4 v_1 v_2 w_1 w_2.
$$
*Necessity.* Taking $(v_1, v_2) = (1, 0), (w_1, w_2) = (1, 0)$ yields $c_1 \ge 0$; $(0, 1), (0, 1)$ yields $c_2 \ge 0$; $(1, 0), (0, 1)$ yields $c_3 \ge 0$. For $c_1, c_2 > 0$, taking $v = (1, \rho)$ and $w = (1, \pm \rho)$ with $\rho = (c_1/c_2)^{1/4}$ gives $2\rho^2 (\sqrt{c_1 c_2} + c_3 \pm c_4) \ge 0$, hence $|c_4| \le c_3 + \sqrt{c_1 c_2}$. If $c_1 c_2 = 0$, sending $\rho \to 0$ or $\rho \to \infty$ gives $|c_4| \le c_3$.

*Sufficiency.* If $(c_1, c_2, c_3, c_4) \in \mathcal{K}$, AM–GM yields $c_1 v_1^2 w_1^2 + c_2 v_2^2 w_2^2 \ge 2\sqrt{c_1 c_2} |v_1 v_2 w_1 w_2|$ and $c_3(v_1^2 w_2^2 + v_2^2 w_1^2) \ge 2 c_3 |v_1 v_2 w_1 w_2|$, whence
$$
Q_c(v v^T, w w^T) \ge 2\big(\sqrt{c_1 c_2} + c_3 - |c_4|\big) |v_1 v_2 w_1 w_2| \ge 0. \qquad \square
$$

Every extreme ray of $\mathcal{K}$ takes one of two forms:
1. **Conjugation rays $S(\alpha, \beta)$** ($c_1 = \alpha^2, c_2 = \beta^2, c_3 = 0, c_4 = \alpha\beta$ for $(\alpha, \beta) \in \mathbb{R}^2 \setminus \{0\}$). Defining the symmetric matrix $D(h) := \alpha u u^T + \beta u_\perp u_\perp^T$, we have the one-line Frobenius-norm identity
   $$
   Q_{(\alpha^2, \beta^2, 0, \alpha\beta)}(A, B) = \mathrm{Tr}\big(D(h) A D(h) B\big) = \big\| B^{1/2} D(h) A^{1/2} \big\|_F^2 \ge 0.
   $$
2. **Reflection / cofactor rays $R_\pm$** ($c_1 = c_2 = 0, c_3 = 1/2, c_4 = \pm 1/2$). Note $R_-$ gives $\frac{1}{2}\mathrm{Tr}(\mathrm{cof}(A) B)$, which vanishes identically on rank-one matrices $A = B = k k^T$, whereas $R_+$ gives $\frac{1}{2}(a_{11}b_{22} + a_{22}b_{11} + 2 a_{12}b_{12}) \ge 0$.

### 2.2 Exact Bessel–Hankel Fourier Symbol

For any integrable radial weights $c_i : (0, \infty) \to \mathbb{R}$ with $(c_1(r), c_2(r), c_3(r), c_4(r)) \in \mathcal{K}$ for all $r > 0$, positivity of $H(x) \succeq 0$ and $H(x+h) \succeq 0$ gives
$$
0 \le \int_{\mathbb{R}^2} \big\langle Q_{c(|h|)}\big(H(x), H(x+h)\big) \big\rangle \, dh.
$$
By Parseval's identity over $\mathbb{R}^2/\Lambda$, since $\widehat{H}(0) = I_2$ and $\widehat{H}(k) = -k k^T \hat{f}(k)$ for $k \neq 0$ (with $\hat{f}(-k) = \overline{\hat{f}(k)}$ because $f$ is real):
- The **$k = 0$ contribution** has $A = B = I_2$ ($a_{11}=a_{22}=b_{11}=b_{22}=1$, $a_{12}=b_{12}=0$), contributing
  $$
  \mathcal{C}_0(c) := \int_0^\infty 2\pi r \, \big(c_1(r) + c_2(r) + 2 c_3(r)\big) \, dr.
  $$
  Crucially, **$c_4(r)$ drops out completely from $\mathcal{C}_0(c)$**.
- Each **nonzero mode $k \in \Lambda^*$** with $s = |k| \ge 1$ and angle $\phi$ relative to $h = r u$ has $k = s(\cos\phi\, u + \sin\phi\, u_\perp)$, hence $a_{11}b_{11} = s^4 \cos^4\phi$, $a_{22}b_{22} = s^4 \sin^4\phi$, $a_{11}b_{22} + a_{22}b_{11} = 2 s^4 \cos^2\phi\sin^2\phi$, and $2 a_{12}b_{12} = 2 s^4 \cos^2\phi\sin^2\phi$ (the $c_3$ and $c_4$ terms coincide on rank-one matrices!). Using the elementary trigonometric identities
  $$
  \cos^4\phi = \frac{3}{8} + \frac{1}{2}\cos 2\phi + \frac{1}{8}\cos 4\phi, \quad
  \sin^4\phi = \frac{3}{8} - \frac{1}{2}\cos 2\phi + \frac{1}{8}\cos 4\phi, \quad
  2\cos^2\phi\sin^2\phi = \frac{1}{4} - \frac{1}{4}\cos 4\phi
  $$
  together with the exact Bessel integral $\frac{1}{2\pi}\int_0^{2\pi} e^{i z \cos\phi} \cos(2m\phi)\,d\phi = (-1)^m J_{2m}(z)$ ($m \in \mathbb{Z}_{\ge 0}$), the $k$-mode multiplier is $s^4 |\hat{f}(k)|^2 \Phi(s)$, where
  $$
  \Phi(s) = \int_0^\infty 2\pi r \Big[ \Big(\frac{3(c_1+c_2)+2(c_3+c_4)}{8}\Big) J_0(sr) - \frac{c_1 - c_2}{2} J_2(sr) + \Big(\frac{c_1+c_2-2(c_3+c_4)}{8}\Big) J_4(sr) \Big] dr.
  $$

In particular, for a normalized conjugation ray $D = \mathrm{diag}(\alpha, \beta) / \sqrt{\alpha^2 + \beta^2}$ (which has $c_1 + c_2 + 2c_3 = 1$), setting
$$
c_0(\alpha, \beta) := \frac{3(\alpha^2+\beta^2) + 2\alpha\beta}{8(\alpha^2+\beta^2)}, \qquad
c_2(\alpha, \beta) := -\frac{\alpha^2 - \beta^2}{2(\alpha^2+\beta^2)}, \qquad
c_4(\alpha, \beta) := \frac{\alpha^2+\beta^2 - 2\alpha\beta}{8(\alpha^2+\beta^2)},
$$
the kernel is $K_{\alpha,\beta}(z) = c_0 J_0(z) + c_2 J_2(z) + c_4 J_4(z)$. Note that $|c_0| + |c_2| + |c_4| \le 1$ for all $(\alpha, \beta) \neq (0, 0)$.

**Proposition 2.2 (Master Variational Bound).** *If $c(r) \in \mathcal{K}$ for all $r > 0$ with $\mathcal{C}_0(c) < \infty$ and $\Phi(s) \le -s^{-4}$ for every $s \ge 1$, then every admissible planar function $f$ satisfies*
$$
\langle f^2 \rangle = \sum_{|k| \ge 1} |\hat{f}(k)|^2 \le -\sum_{|k| \ge 1} |k|^4 |\hat{f}(k)|^2 \Phi(|k|) \le \mathcal{C}_0(c),
$$
*and consequently $V \le \mathcal{C}_0(c)$ and $\lim_{N\to\infty} N^4 D_N = 5 V \le 5\,\mathcal{C}_0(c)$.*

*Remark.* Purely scalar trace autocorrelation $\mathrm{Tr}(H(x))\mathrm{Tr}(H(x+h))$ ($c_1=c_2=c_3=1/4, c_4=0$) yields only $V \le 51.27$, and matrix trace $\mathrm{Tr}(H(x)H(x+h))$ ($c_1=c_2=c_4=1/2, c_3=0$) yields only $V \le 25.64$. The decisive improvement comes from the negative $-J_2(sr)$ channel when $\alpha > \beta \ge 0$, which captures directional longitudinal curvature correlation along the displacement vector $h$: the pure longitudinal ray $(\alpha, \beta) = (1, 0)$ alone reaches $V \approx 5.751$, while mixing rays near $\beta/\alpha \in [0, 1/3]$ reaches $V \approx 5.4573$.

---

## 3. Closed-Form Hankel Families and Global Derivative Bounds

We assemble our upper-bound witnesses as finite nonnegative combinations of normalized radial densities $w(r) \ge 0$ ($\int_0^\infty 2\pi r \, w(r)\,dr = 1$) from two elementary analytic families:

### 3.1 Exponential Family $r^{n-1} e^{-a r}$ ($n \in \mathbb{Z}_{\ge 1}$, $a > 0$)

Let $w_{n,a}^{\mathrm{exp}}(r) := \frac{a^{n+1}}{2\pi\, n!} r^{n-1} e^{-a r} \ge 0$, which satisfies $\int_0^\infty 2\pi r\, w_{n,a}^{\mathrm{exp}}(r)\,dr = 1$. Recall the exact Laplace–Bessel identity for integer $\nu \ge 0$ and $a > 0$:
$$
L_\nu(a, s) := \int_0^\infty e^{-a r} J_\nu(s r)\,dr = \frac{s^\nu}{\sqrt{a^2 + s^2}\big(a + \sqrt{a^2 + s^2}\big)^\nu}.
$$
Setting $u = s/a$ and $X = \sqrt{1 + u^2} > 1$ (so $u^2 = X^2 - 1$), differentiating $n$ times with respect to $-a$ yields the normalized Hankel transform
$$
H_{\nu, n}^{\mathrm{exp}}(X) := \int_0^\infty 2\pi r \, w_{n,a}^{\mathrm{exp}}(r)\, J_\nu(sr)\,dr = \frac{a^{n+1}}{n!} \left(-\frac{\partial}{\partial a}\right)^n L_\nu(a, s) = [t^n]\, \frac{u^\nu}{\sqrt{(1-t)^2 + u^2}\big(1 - t + \sqrt{(1-t)^2 + u^2}\big)^\nu},
$$
where $[t^n]$ extracts the $t^n$ Taylor coefficient at $t = 0$. Crucially, **$H_{\nu, n}^{\mathrm{exp}}(X)$ is an exact rational function of $X = \sqrt{1 + (s/a)^2}$ alone**, with rational coefficients computable by exact polynomial jet arithmetic over $\mathbb{Q}$. Moreover, for $n = 2$, $H_{0,2}^{\mathrm{exp}}(X) \sim -u^{-3}$, $H_{2,2}^{\mathrm{exp}}(X) \sim +3 u^{-3}$, $H_{4,2}^{\mathrm{exp}}(X) \sim +15 u^{-3}$ as $s \to \infty$, giving $s^4 \Phi_{\mathrm{exp}}(s) \sim -C s \to -\infty$ whenever the $n=2$ rays satisfy $3(\alpha^2-\beta^2) + 8\alpha\beta > 3(\alpha^2+\beta^2)$ (e.g., $(\alpha,\beta) = (12, 1)$).

### 3.2 Gaussian-Laguerre Family $r^{2k} e^{-a r^2}$ ($k \in \mathbb{Z}_{\ge 2}$, $a > 0$)

Let $w_{k,a}^{\mathrm{lag}}(r) := \frac{a^{k+1}}{\pi\, k!} r^{2k} e^{-a r^2} \ge 0$, which satisfies $\int_0^\infty 2\pi r\, w_{k,a}^{\mathrm{lag}}(r)\,dr = 1$. Setting $u = s^2/(4a)$, the standard Weber–Laguerre Hankel integral $\int_0^\infty r^{2m+\nu+1} e^{-a r^2} J_\nu(sr)\,dr = \frac{m!}{2 a^{m+\nu+1}} (s/2)^\nu e^{-u} L_m^{(\nu)}(u)$ yields exact closed-form expressions for $\nu \in \{0, 2, 4\}$:
$$
H_{0,k}^{\mathrm{lag}}(u) = e^{-u} L_k^{(0)}(u), \qquad
H_{2,k}^{\mathrm{lag}}(u) = \frac{u}{k} e^{-u} L_{k-1}^{(2)}(u), \qquad
H_{4,k}^{\mathrm{lag}}(u) = \frac{u^2}{k(k-1)} e^{-u} L_{k-2}^{(4)}(u),
$$
where $L_n^{(\alpha)}(u) = \sum_{j=0}^n (-1)^j \binom{n+\alpha}{n-j} \frac{u^j}{j!}$. Grouping all active Laguerre terms sharing a common scale $a$ collapses their combined contribution into a single exact rational polynomial $P_a(u)$ multiplying $e^{-u}$.

### 3.3 Elementary Global Derivative Bounds

**Lemma 3.1.** *For every integer $\nu \in \mathbb{Z}$, integer $p \ge 0$, and real $z \in \mathbb{R}$, $|J_\nu^{(p)}(z)| \le 1$.*

*Proof.* By the integral representation $J_m(z) = \frac{1}{2\pi}\int_{-\pi}^{\pi} e^{i(z\sin\theta - m\theta)}\,d\theta$, $|J_m(z)| \le 1$ for all $m \in \mathbb{Z}, z \in \mathbb{R}$. Since $J_\nu'(z) = \frac{1}{2}(J_{\nu-1}(z) - J_{\nu+1}(z))$, induction on $p$ gives $J_\nu^{(p)}(z) = 2^{-p} \sum_{j=0}^p (-1)^j \binom{p}{j} J_{\nu - p + 2j}(z)$, whose coefficient absolute-value sum is $2^{-p}\sum_{j=0}^p \binom{p}{j} = 1$. $\square$

Differentiating under the integral sign immediately yields exact global uniform bounds on the 8th derivative in $s$:
$$
\left|\frac{d^8}{ds^8} H_{\nu,n}^{\mathrm{exp}}\right| \le \frac{(n+8)!}{n!\, a^8}, \qquad
\left|\frac{d^8}{ds^8} H_{\nu,k}^{\mathrm{lag}}\right| \le \frac{(k+4)(k+3)(k+2)(k+1)}{a^4}.
$$

---

## 4. Proof of Proposition 1 (4-Term Purely Algebraic Bound via Exact Sturm's Theorem)

Take the four-term single-scale ($a = 2$) witness with exact rational weights:

| Term | Radial density $w(r)$ | Ray $(\alpha, \beta)$ | Exact weight $w_j$ |
| :--- | :--- | :--- | :--- |
| 1 | $w_{1,2}^{\mathrm{exp}}(r)$ ($\propto e^{-2r}$) | $(1, 0)$ | $173 / 10000$ |
| 2 | $w_{3,2}^{\mathrm{exp}}(r)$ ($\propto r^2 e^{-2r}$) | $(6, 1)$ | $1062 / 1000$ |
| 3 | $w_{4,2}^{\mathrm{exp}}(r)$ ($\propto r^3 e^{-2r}$) | $(6, 1)$ | $244 / 1000$ |
| 4 | $w_{6,2}^{\mathrm{exp}}(r)$ ($\propto r^5 e^{-2r}$) | $(6, 1)$ | $5315 / 1000$ |

The total zero-mode cost is
$$
\mathcal{C}_0 = \frac{173}{10000} + \frac{1062}{1000} + \frac{244}{1000} + \frac{5315}{1000} = \frac{66383}{10000} = 6.6383.
$$
Setting $X = \sqrt{1 + s^2/4}$, the range $s \ge 1$ corresponds to $X \ge \frac{\sqrt{5}}{2} > \frac{559}{500}$ (since $(\frac{559}{500})^2 = \frac{312481}{250000} < \frac{5}{4}$). Exact rational simplification gives
$$
-\big(s^4 \Phi_A(s) + 1\big) = -\big(16(X^2 - 1)^2 \Phi_A(X) + 1\big) = \frac{P_{15}(X)}{X^{13}},
$$
where after exact GCD reduction the denominator is $X^{13} > 0$ on $[559/500, \infty)$ and $P_{15}(X) \in \mathbb{Q}[X]$ has degree $15$, positive leading coefficient, and $P_{15}(559/500) > 0$. Applying exact rational Sturm's theorem (`verify.py`, `verify_certificate_A`) shows that $P_{15}(X)$ has **exactly $0$ real roots** on $(559/500, \infty)$. Therefore $s^4 \Phi_A(s) < -1$ for all $s \ge 1$, proving
$$
V \le \frac{66383}{10000} = 6.6383, \qquad \lim_{N\to\infty} N^4 D_N = 5 V \le \frac{66383}{2000} = 33.1915. \qquad \square
$$

---

## 5. Proof of Theorem 1 (Sharp Certified Bound $V \le 5.4642673721$)

Consider the 36-term witness consisting of 4 exponential terms at scale $a = 4$ and 32 Gaussian-Laguerre terms across scales $a \in \{2, 4, 8\}$ (maximum degree $k \le 55$). Each term has exact positive rational weight $w_j = m_j \cdot \frac{10001}{10^{10}}$ with integer numerators $m_j$ listed below:

| # | Family | Deg ($n$ or $k$) | Scale $a$ | Ray $(\alpha,\beta)$ | $m_j$ ($w_j = m_j \cdot 10001/10^{10}$) | # | Family | Deg | Scale $a$ | Ray $(\alpha,\beta)$ | $m_j$ |
| :- | :--- | :-: | :-: | :-: | --: | :- | :--- | :-: | :-: | :-: | --: |
| 1 | exp | 2 | 4 | $(1,0)$ | 16379 | 19 | lag | 6 | 8 | $(12,1)$ | 17181 |
| 2 | exp | 2 | 4 | $(12,1)$ | 595 | 20 | lag | 7 | 8 | $(12,1)$ | 52104 |
| 3 | exp | 3 | 4 | $(12,1)$ | 60069 | 21 | lag | 10 | 8 | $(12,1)$ | 82323 |
| 4 | exp | 4 | 4 | $(12,1)$ | 95375 | 22 | lag | 11 | 8 | $(12,1)$ | 27307 |
| 5 | lag | 27 | 2 | $(9,2)$ | 890499 | 23 | lag | 14 | 8 | $(12,1)$ | 99144 |
| 6 | lag | 35 | 2 | $(4,1)$ | 269322 | 24 | lag | 15 | 8 | $(12,1)$ | 55315 |
| 7 | lag | 36 | 2 | $(4,1)$ | 290006 | 25 | lag | 19 | 8 | $(12,1)$ | 185734 |
| 8 | lag | 44 | 2 | $(7,2)$ | 118240 | 26 | lag | 24 | 8 | $(8,1)$ | 210083 |
| 9 | lag | 45 | 2 | $(7,2)$ | 200072 | 27 | lag | 28 | 8 | $(8,1)$ | 450 |
| 10 | lag | 55 | 2 | $(7,2)$ | 120635 | 28 | lag | 29 | 8 | $(8,1)$ | 211272 |
| 11 | lag | 30 | 4 | $(6,1)$ | 230237 | 29 | lag | 34 | 8 | $(8,1)$ | 185356 |
| 12 | lag | 31 | 4 | $(6,1)$ | 496808 | 30 | lag | 35 | 8 | $(8,1)$ | 63790 |
| 13 | lag | 39 | 4 | $(5,1)$ | 522184 | 31 | lag | 40 | 8 | $(8,1)$ | 143356 |
| 14 | lag | 46 | 4 | $(5,1)$ | 131941 | 32 | lag | 41 | 8 | $(8,1)$ | 143909 |
| 15 | lag | 47 | 4 | $(5,1)$ | 112244 | 33 | lag | 47 | 8 | $(6,1)$ | 177508 |
| 16 | lag | 55 | 4 | $(9,2)$ | 16290 | 34 | lag | 48 | 8 | $(6,1)$ | 73779 |
| 17 | lag | 2 | 8 | $(1,0)$ | 9562 | 35 | lag | 52 | 8 | $(6,1)$ | 38778 |
| 18 | lag | 4 | 8 | $(12,1)$ | 30026 | 36 | lag | 55 | 8 | $(6,1)$ | 85848 |

The exact rational sum of weights is $\sum_{j=1}^{36} m_j = 5463721$, giving
$$
V_B := \mathcal{C}_0 = \frac{5463721 \times 10001}{10^{10}} = \frac{54642673721}{10000000000} = 5.4642673721, \qquad
5 V_B = \frac{54642673721}{2000000000} = 27.3213368605.
$$

We certify $G(s) := \Phi_B(s) + s^{-4} < 0$ for every $s \in [1, \infty)$ by splitting $[1, \infty) = [1, 80] \cup [80, \infty)$:

1. **Exact Analytic Tail Certification on $[80, \infty)$.**
   - *Exponential part:* With $X = \sqrt{1 + s^2/16}$, $s \ge 80$ implies $X \ge \sqrt{401} > 20$. Writing $-\big(256(X^2-1)^2 \Phi_{\mathrm{exp}}(X) + \frac{1001}{1000}\big)$ as a reduced rational function in $\mathbb{Q}(X)$, exact Sturm root counting over $\mathbb{Q}$ confirms that both numerator and denominator are strictly positive on $[20, \infty)$ (`0` real roots). Hence $s^4 \Phi_{\mathrm{exp}}(s) < -1.001$ for all $s \ge 80$.
   - *Laguerre part:* For each scale $a \in \{2, 4, 8\}$, let $P_a(u) = \sum_{j=0}^{55} c_{a,j} u^j$ be the combined exact polynomial. For $s \ge 80$, $u = s^2/(4a) \ge u_{\min}(a) := 1600/a \ge 200 > 57$. Since $u^{j+2} e^{-u}$ is strictly decreasing on $[j+2, \infty)$,
     $$
     \big| s^4 \Phi_{\mathrm{lag}}(s) \big| \le \sum_{a \in \{2, 4, 8\}} 16 a^2 e^{-u_{\min}(a)} \sum_{j=0}^{55} |c_{a,j}| \, u_{\min}(a)^{j+2} < 3 \times 10^{-22} < 10^{-3} \qquad \forall s \ge 80.
     $$
   Combining both bounds gives $s^4 \Phi_B(s) < -1.001 + 10^{-3} = -1$ strictly for every $s \ge 80$.

2. **Rigorous Interval Certification on $[1, 80]$.**
   On each subinterval $[s_L, s_R] \subset [1, 80]$ with midpoint $s_m = (s_L + s_R)/2$ and half-width $\delta = (s_R - s_L)/2$, we compute the exact degree-7 Taylor jet of $G(s_m + h) = \Phi_{\mathrm{exp}}(s_m + h) + \Phi_{\mathrm{lag}}(s_m + h) + (s_m + h)^{-4}$ at the point $s_m$ in 40-digit outward-rounded interval arithmetic (`mpmath.iv`), and add the rigorous 8th-order Lagrange remainder bounded globally via Lemma 3.1:
   $$
   \big|G^{(8)}(s)\big| \le M_{8,\mathrm{exp}} + \sum_{a \text{ active}} M_{8,a} + \frac{11!/3!}{s_L^{12}} \qquad \forall s \in [s_L, s_R]
   $$
   (for any Laguerre scale with $u_L = s_L^2/(4a) \ge 150$, we instead use the direct monotonic bound $e^{-u_L}\sum |c_{a,j}| u_L^j$). Adaptive bisection (`verify.py`, `verify_certificate_B`) certifies $G(s) < 0$ across all of $[1, 80]$ in $932$ interval evaluations, with certified maximum $\sup_{s \in [1, 80]} (s^4 \Phi_B(s) + 1) \le -1.15 \times 10^{-7} < 0$.

By Proposition 2.2, $V \le V_B = 5.4642673721$ and $\lim_{N\to\infty} N^4 D_N = 5V \le 27.3213368605$. $\square$

---

## 6. Proof of Theorem 2 (Dual Barrier for All 2-Point Bilinear Bounds)

Let $\mathcal{K}$ be the cone of Lemma 2.1, and consider ANY radial kernel $c : (0, \infty) \to \mathcal{K}$ satisfying $\mathcal{C}_0(c) < \infty$ and $\Phi_c(s) \le -s^{-4}$ for all $s \ge 1$. For any finite nonnegative measure $\nu = \sum_{m=1}^M \nu_m \delta_{s_m}$ with $\nu_m > 0$ and $s_m \ge 1$, Fubini's theorem yields
$$
\sum_{m=1}^M \frac{\nu_m}{s_m^4} \le -\sum_{m=1}^M \nu_m \Phi_c(s_m)
= \mathcal{C}_0(c) - \int_0^\infty 2\pi r \, \Big[ (c_1+c_2+2c_3) + \sum_{m=1}^M \nu_m \langle c(r), \mathbf{K}(s_m r) \rangle \Big] dr.
$$
Writing $A_\nu(r) := \sum_{m=1}^M \nu_m J_\nu(s_m r)$ for $\nu \in \{0, 2, 4\}$, the bracketed integrand is nonnegative for EVERY $c(r) \in \mathcal{K}$ if and only if it is nonnegative on every normalized extreme ray of $\mathcal{K}$, namely:
$$
\sigma_{\mathrm{circ}}(r) := 1 + \frac{3}{8} A_0(r) + \frac{1}{8} A_4(r) - \sqrt{\left(\frac{A_2(r)}{2}\right)^2 + \left(\frac{A_0(r) - A_4(r)}{8}\right)^2} \ge 0,
\qquad
\sigma_{R_+}(r) := 1 + \frac{1}{4}\big(A_0(r) - A_4(r)\big) \ge 0.
$$
Thus, whenever $\sigma_{\mathrm{circ}}(r) \ge 0$ and $\sigma_{R_+}(r) \ge 0$ hold for all $r \ge 0$, every admissible 2-point bilinear kernel satisfies $\mathcal{C}_0(c) \ge \sum_{m=1}^M \nu_m / s_m^4$.

### 6.1 Elementary Bessel-ODE Lyapunov Tail Lemma

**Lemma 6.1.** *Set $y_\nu(z) := \sqrt{z}\, J_\nu(z)$. Then for all $z \ge z_0 > \sqrt{\max(0, \nu^2 - 1/4)}$,*
$$
|J_\nu(z)| \le \frac{C_\nu(z_0)}{\sqrt{z}},
$$
*where $C_0(z_0) := \sqrt{(1 + \frac{1}{4 z_0^2}) y_0(z_0)^2 + y_0'(z_0)^2}$ and $C_\nu(z_0) := \sqrt{y_\nu(z_0)^2 + y_\nu'(z_0)^2 / (1 - \frac{\nu^2 - 1/4}{z_0^2})}$ for $\nu \in \{2, 4\}$.*

*Proof.* From Bessel's equation, $y_\nu$ satisfies the Sturm–Liouville ODE $y_\nu'' + (1 - \frac{\nu^2 - 1/4}{z^2}) y_\nu = 0$.
- For $\nu \in \{2, 4\}$, $\kappa_\nu := \nu^2 - \frac{1}{4} > 0$. Setting $E_\nu(z) := y_\nu(z)^2 + y_\nu'(z)^2 / (1 - \kappa_\nu/z^2)$ on $z > \sqrt{\kappa_\nu}$, differentiation gives
  $$
  E_\nu'(z) = -\frac{2 \kappa_\nu}{z^3 (1 - \kappa_\nu/z^2)^2} y_\nu'(z)^2 \le 0,
  $$
  so $z J_\nu(z)^2 = y_\nu(z)^2 \le E_\nu(z) \le E_\nu(z_0) = C_\nu(z_0)^2$ for all $z \ge z_0$.
- For $\nu = 0$, $\tilde{E}_0(z) := (1 + \frac{1}{4 z^2}) y_0(z)^2 + y_0'(z)^2$ satisfies $\tilde{E}_0'(z) = -\frac{1}{2 z^3} y_0(z)^2 \le 0$, so $z J_0(z)^2 \le \tilde{E}_0(z) \le \tilde{E}_0(z_0) = C_0(z_0)^2$ for all $z \ge z_0$. $\square$

### 6.2 Explicit 8-Atom Rational Dual Measure and Certification

Take the 8-atom rational measure $\nu = \sum_{m=1}^8 \nu_m \delta_{s_m}$:

| $m$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| $s_m$ | $1$ | $\frac{199}{100}$ | $\frac{149}{50}$ | $\frac{397}{100}$ | $\frac{124}{25}$ | $\frac{119}{20}$ | $\frac{347}{50}$ | $\frac{793}{100}$ |
| $\nu_m$ | $\frac{24051}{5000}$ | $\frac{4389}{1000}$ | $\frac{37079}{10000}$ | $\frac{3629}{1250}$ | $\frac{257}{125}$ | $\frac{1287}{1000}$ | $\frac{6549}{10000}$ | $\frac{1159}{5000}$ |

Its exact rational dual objective is
$$
V_{\mathrm{dual}} = \sum_{m=1}^8 \frac{\nu_m}{s_m^4} \approx 5.1535380094, \qquad 5 V_{\mathrm{dual}} \approx 25.7676900472 > \frac{172\pi^4}{729} \approx 22.98266620.
$$

1. **Tail Certification on $[117, \infty)$.** Evaluating $C_0(25), C_2(25), C_4(25)$ via outward-rounded `mpmath.iv` gives $C_{\max} := \max(C_0(25), C_2(25), C_4(25)) \le 0.802792$. Since $s_m \ge 1$ for all $m$, every $r \ge R_0 := 117 > 25$ satisfies $s_m r \ge 25$ and hence
   $$
   \max_{\nu \in \{0, 2, 4\}} |A_\nu(r)| \le \frac{C_{\max}}{\sqrt{r}} \sum_{m=1}^8 \frac{\nu_m}{\sqrt{s_m}} \le \frac{C_{\max}}{\sqrt{117}} \sum_{m=1}^8 \frac{\nu_m}{\sqrt{s_m}} < 0.988 < 1.
   $$
   Because $|c_0| + |c_2| + |c_4| \le 1$ on every normalized extreme ray of $\mathcal{K}$, this immediately forces $\sigma_{\mathrm{circ}}(r) > 0$ and $\sigma_{R_+}(r) > 0$ for all $r \ge 117$.

2. **Interval Certification on $[0, 117]$.** Using rigorous interval enclosures of $J_0, \dots, J_7$ (alternating power series for $z \le 22$; Hankel asymptotic series with Watson's §7.31 exact remainder bound for $z > 22$) and 4th-order Bessel-Taylor enclosures with global bound $|A_\nu^{(4)}(r)| \le \sum_{m=1}^8 \nu_m s_m^4 \approx 6380.49$ (Lemma 3.1), adaptive bisection (`verify.py`, `verify_certificate_C`) certifies $\sigma_{\mathrm{circ}}(r) \ge 7.6 \times 10^{-6} > 0$ and $\sigma_{R_+}(r) \ge 0.302 > 0$ for every $r \in [0, 117]$ in $1240$ interval evaluations.

Hence $V_{\mathrm{2pt}} \ge V_{\mathrm{dual}} > 5.153538$. $\square$

*Remark.* Numerically, refining the dual discretization to 40+ frequencies yields $V_{\mathrm{2pt}} \approx 5.45734$ ($5 V_{\mathrm{2pt}} \approx 27.2867$), placing our certified Theorem 1 bound $V_B = 5.46427$ within $0.13\%$ of the exact limit of the entire 2-point bilinear method. In contrast, the analogous 1D 2-point Fourier LP ($f'' \ge -1$, $\hat{f}(k) = 0$ for $|k| < 1$) is sharp at the single-period sawtooth $V_{1\mathrm{D}} = \pi^4/45 \approx 2.16465$.

---

## 7. Reduction Audit and Exploratory Counterexample Search

### 7.1 Audit of the 3D-to-2D Reduction

We audited §§3–9 of the pinned reference note (`DelicateNorman/hidden-gravity-inertia`, commit `281416c`) line by line:
- Polar support convexity $\nabla_S^2 h + h I_2 \succeq 0$ and Kuran-type exterior potential rigidity (§3) establish uniform convergence $\|h - 1\|_\infty \to 0$.
- The exact nonlinear multipole map $\mathcal{R}_m$ and $L^\infty$ projection norm $A_m = O(\sqrt{(m+1)\log(m+2)})$ (§4), combined with the geodesic Lipschitz bound $\mathrm{Lip}(f) \le 2\sqrt{\delta}$ and sixth-power Fejér/Jackson zonal kernel (§5), rigorously yield $\|f\|_\infty = O(N^{-2})$, $\mathrm{Lip}(f) = O(N^{-1})$, $\|S_N f\|_\infty = o(N^{-2})$, and $N^4[I(K)/I(B) - 1] = 5\langle (N^2 f)^2 \rangle_S + o(1)$.
- Local north-pole blowup with Chebyshev-truncated test functions (§6) and $SO(3)$-averaged square periodization with low-pass subtraction (§7) yield $\limsup_{N\to\infty} N^4 D_N \le 5 V$, while patch transplantation, angular integration by parts, and Banach contraction for $z = \mathcal{R}_N(w_N + z)$ (§§8–9) yield $\liminf_{N\to\infty} N^4 D_N \ge 5 V$.

We found no mathematical gap in §§3–9; hence our planar upper bounds $V \le V_A$ and $V \le V_B$ rigorously imply $\lim_{N\to\infty} N^4 D_N \le 5 V_A$ and $\lim_{N\to\infty} N^4 D_N \le 5 V_B$.

### 7.2 Counterexample Search (Prong A, Negative Result)

To test whether the triangular conjecture $V = V_\triangle = \frac{172\pi^4}{3645} \approx 4.59653324$ could be disproved by non-single-site profiles or larger-torus cancellations, we ran three independent computational searches:
1. **Direct spectrahedron / Fourier quotient optimization** across 15 lattices and supercells (primitive triangular/square, $2\times 2$, $3\times 3$, $\sqrt{3}\times\sqrt{3}$, $2\times 1$, $1.5\times 1.5$, pentagonal and octagonal approximants). No configuration exceeded $V_\triangle$.
2. **Exact Legendre–Moreau envelope optimization** on the primitive triangular torus $\mathbb{R}^2/\Lambda_\triangle$: every $\Lambda$-periodic function satisfying $\nabla^2 f + I_2 \succeq 0$ has the exact representation $f(x) = \sup_{y \in \mathbb{R}^2/\Lambda} [\psi(y) - \frac{1}{2}\operatorname{dist}_\Lambda(x-y)^2]$. Across 20 random initializations on a $32\times 32$ grid (plus flat-top and flat-bottom perturbations on a $64\times 64$ grid), every run converged to the exact single-site Voronoi profile (ratio $1.00000000$).
3. **Multi-site weighted power diagrams on 14 larger tori** ($2\times 2$, $\sqrt{3}\times\sqrt{3}$, $2\times 1$, $1.5\times 1.5$ triangular and square supercells with $2$–$6$ sites) with explicit quadratic penalty enforcing $\hat{f}(k) = 0$ on all forbidden modes $0 < |k| < 1$. Whenever low-frequency energy vanished, the best achieved variance remained $\le V_\triangle$ (peak $0.9998\, V_\triangle$, collapsing back to the triangular lattice).

---

## 8. Scope and Honesty Statement

- **What is rigorously proved:**
  1. The general planar and three-dimensional upper bounds $V \le \frac{66383}{10000} = 6.6383$ ($5V \le 33.1915$, exact Sturm proof over $\mathbb{Q}$) and $V \le \frac{54642673721}{10000000000} = 5.4642673721$ ($\lim_{N\to\infty} N^4 D_N \le \frac{54642673721}{2000000000} = 27.3213368605$, Sturm tail + outward-rounded `mpmath.iv`), cutting the open gap above $\frac{172\pi^4}{729}$ by $83.65\%$.
  2. The dual barrier $V_{\mathrm{2pt}} > 5.153538$ ($5 V_{\mathrm{2pt}} > 25.76769$), proving rigorously that no 2-point bilinear matrix-autocorrelation argument can reach $\frac{172\pi^4}{729}$.
- **What remains open:** Whether $\lim_{N\to\infty} N^4 D_N$ equals $\frac{172\pi^4}{729} \approx 22.9827$ or lies strictly in $(22.9827, 27.3213]$. Theorem 2 shows that resolving the remaining gap requires going beyond 2-point bilinear correlations in $H(x) \otimes H(x+h)$ (for instance, incorporating 3-point phase coherence or nonlinear convexity / Monge–Ampère constraints).

---

## References

1. OpenRSI Foundation / Physics Commons Issue #3640 (PC-90465): *How much extra inertia can a convex body hide from its first N gravity multipoles?* (`https://github.com/OpenRSI-Foundation/physics-commons/issues/3640`).
2. X. Zhang and Z. Cui, *Inertia hidden from a finite gravity field expansion*, pinned commit `281416cf854be0c9d44f23e06095d040ba63c6e4` (`https://github.com/DelicateNorman/hidden-gravity-inertia/tree/281416cf854be0c9d44f23e06095d040ba63c6e4`).
3. G. N. Watson, *A Treatise on the Theory of Bessel Functions*, 2nd ed., Cambridge University Press (1944), §7.31 (exact remainder bounds for Hankel's asymptotic expansion of $J_\nu(z)$ for real $z > 0$).
