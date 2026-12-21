# Uniform Spectral Gap, Explicit Power-Law Convergence Rate, and Full-Measure Lower Bounds for the Brightest Partial-Coherence Rudin–Shapiro Speckle (PC-90414)

## 1. Problem Statement, Baseline Audit, and Main Results

Let $(s_j)_{j \ge 0}$ be the Rudin–Shapiro sign sequence defined by $s_0 = 1$, $s_{2j} = s_j$, and $s_{2j+1} = (-1)^j s_j$. For integer $m \ge 1$, coherence length $K = 2^m$ (more generally $K = 2^m / \lambda$ with $\lambda > 0$, setting $h = \lambda 2^{-m}$), and aperture size $N = 4^m$, the ensemble mean far-field intensity under exponential mutual coherence is
$$I_m(q) = \frac{1}{N} \sum_{j, l = 0}^{N-1} s_j s_l e^{-|j-l|/K} e^{i(j-l)q}, \qquad B_m(\lambda) = N h \left( \max_{q \in [0, 2\pi]} I_m(q) - 1 \right).$$
Problem PC-90414 (Issue #3660, for $\lambda = 1$, where $B_m = B_m(1)$) asks whether there exists $C \in \mathbb{R}$ such that
$$C - B_m = K^{-1/2 + o(1)} \qquad (m \to \infty).$$

### Baseline established by the proposers
In the proposer's note (`proof.md`, commit `ac2d35784815c223926e12310d623bf333b7f130`), Xinglang Zhang and Zhiqing Cui proved for $\lambda \in \{1, 6/5\}$:
1. $B_m(\lambda) \to C_\lambda$ with certified brackets $2.084698861269 < C_1 < 2.084698861270$ and $2.084677094518 < C_{6/5} < 2.084677094519$, and eventual lower bound $C_\lambda - B_m(\lambda) \ge c K^{-1}$.
2. A two-sided reduction (§§3–11 of `proof.md`): for $p = m \bmod 2$,
   $$C_\lambda - B_m(\lambda) \asymp L_m(\lambda) := \min_{0 \le r \le m-7} \big( 2^r h + d_{p, r}(\lambda) \big),$$
   where $\mathcal{Q}_r = \{2\pi j / 2^r : 0 \le j < 2^r\}$, $U(q) = \frac{1}{\sqrt{2}} \begin{pmatrix} 1 & 1 \\ 1 & -1 \end{pmatrix} \operatorname{diag}(1, e^{iq})$, $A_r(q) = U(q) U(2q) \cdots U(2^{r-1}q)$, $D_q(x, y) = 2|\operatorname{Re}(e^{iq} xy)|$, and
   $$d_{p, r}(\lambda) := C_\lambda - \max_{q \in \mathcal{Q}_r} D_q\big( A_r(q) w_{(p-r)\bmod 2}(\lambda) \big).$$
   Here $w_0(\lambda) = (u_0(\lambda), v_0(\lambda))^T = \lim_{k \to \infty} V_{\lambda 2^{-2k}}(0)$ and $w_1(\lambda) = W w_0(\lambda)$ are the even/odd limiting real vectors of squared norm $C_\lambda$.
3. By §12 of `proof.md`, $C_1 - B_m = K^{-1/2 + o(1)}$ is equivalent to $d_{p, r}(1) = 2^{-r + o(r)}$ for both parities $p \in \{0, 1\}$. Qualitative convergence $d_{p, r} \to 0$ followed from Rodgers's theorem [2] that the finite-dimensional transfer operator $S_\ell$ on each integer-spin representation $\ell \ge 1$ of $\mathrm{SO}(3)$ has spectral radius $\rho(S_\ell) < 1$, which gave **no quantitative convergence rate** for $d_{p, r} \to 0$ or $C - B_m \to 0$.

### Summary of new results proved in this submission
We audit the proposer's reduction and resolve the quantitative upper-bound half of the open problem at the power-law level, establish a certified full-measure lower bound strictly beating $c/K$, and extend the certified discrete landscape through depth $r = 32$:

- **Theorem 1 (Exact $\mathrm{SO}(3)$ Martingale Covariance & Non-Integrability).** Rewriting $d_{p, r}$ as an exact spherical-pole approximation problem on $S^2$ driven by the $\mathrm{SO}(3)$ cocycle $R(q) = R_W R_z(q)$, the $n$-step target-frame angular velocity vectors $\mathbf{W}_n(\theta_a) = (\frac{d}{d\theta} g_n(\theta_a)) g_n(\theta_a)^{-1}$ form a binary-filtration martingale sum with constant mean $\frac{1}{2} e_1$ and exact covariance matrix $\Sigma_n^{\text{all}}(\theta)$ satisfying
  $$\Sigma_n^{\text{all}}(\theta) \succeq \Sigma_4^{\text{all}}(\theta) \succeq \frac{1}{512} I_3 \qquad (\forall n \ge 4, \ \forall \theta \in [0, 2\pi]).$$
  The threshold $n \ge 4$ is sharp: $\det \Sigma_3^{\text{all}}(\pi) = 0$.

- **Theorem 2 (Uniform Exponential Spectral Gap for Rodgers's Transfer Operators).** There exist explicit absolute constants $C_0 \le 4.334446$ and $\rho \in (0, 1)$ with $\log_2(1/\rho) \ge 1.841472 \times 10^{-11}$ such that for **every** integer spin $\ell \ge 1$, **every** depth $r \ge 0$, and **every** constant vector $v \in V_\ell = \mathbb{C}^{2\ell+1}$,
  $$\left\| \frac{1}{2^r} \sum_{q \in \mathcal{Q}_r} T^\ell(2^{r-1}q) \cdots T^\ell(q) v \right\|_2 = \big\| (S_\ell^r v)(1) \big\|_2 \le C_0 \sqrt{\ell} \, \rho^r \, \|v\|_2.$$
  This upgrades Rodgers's qualitative $\rho(S_\ell) < 1$ to a uniform quantitative exponential decay rate across all irreducible representations of $\mathrm{SO}(3)$, with a completely self-contained, elementary proof (no external Dolgopyat or Bourgain–Gamburd black boxes).

- **Theorem 3 (First Unconditional Power-Law Convergence Rate for $B_m \to C$).** For every unit vector $\hat{u} \in S^2$ (hence both parities $p \in \{0, 1\}$ and every $\lambda > 0$),
  $$d_{p, r}(\lambda) \le C_1(\lambda) \, 2^{-\beta r}, \qquad \beta := \frac{4}{5} \log_2(1/\rho) \ge 1.473178 \times 10^{-11}.$$
  Consequently, for $\lambda = 1$ (and identically for $\lambda = 6/5$ and every $\lambda \in \Lambda_0 = [1 - 10^{-6}, 1 + 10^{-6}]$), there exists $C_2 > 0$ such that for all sufficiently large $m$,
  $$c K^{-1} \le C - B_m \le C_2 K^{-\gamma}, \qquad \gamma := \frac{\beta}{1 + \beta} \ge 1.473178 \times 10^{-11}.$$

- **Theorem 4 (Full-Measure Lower Bounds Strictly Beating $c/K$).**
  1. For Lebesgue-almost-every target direction $\hat{u} \in S^2$, $d_{p, r}(\hat{u}) \ge 2^{-r} r^{-2} = 2^{-r - o(r)}$ for all sufficiently large $r$.
  2. The proposer's anchor reduction holds uniformly on the certified neighborhood $\Lambda_0 = [1 - 10^{-6}, 1 + 10^{-6}] \ni 1$, and $\lambda \mapsto 2\theta_0(\lambda)$ is real-analytic and non-constant. Combining Theorem 2 with an equatorial fourth-power Chebyshev band kernel shows that for Lebesgue-almost-every $\lambda \in \Lambda_0$,
     $$d_{p, r}(\lambda) \ge 2^{-(2 - 2\delta_0) r} r^{-4} \quad \text{eventually}, \qquad C_\lambda - B_m(\lambda) \ge K^{-\frac{2 - 2\delta_0}{3 - 2\delta_0} - o(1)} \gg K^{-2/3 - o(1)} \gg K^{-1},$$
     where $\delta_0 := \frac{2}{5} \log_2(1/\rho) \ge 7.365891 \times 10^{-12}$.

- **Deep-Depth Certification ($r \le 32$) and Spectral Evidence.** Exploiting the $\mathrm{SO}(3)$ recursion, we exhaustively search $\mathcal{Q}_r$ through $r = 32$ ($2^{32}$ dyadic angles, $1024\times$ beyond the proposer's $r = 22$ numerical audit) and interval-certify all new record witnesses in 200-bit `mpmath.iv` arithmetic, obtaining $d_{0, 32} \le 4.479376161 \times 10^{-10}$ ($-\log_2 d_{0,32}/32 = 0.9705$) and $d_{1, 31} \le 1.073602693 \times 10^{-10}$ ($-\log_2 d_{1,31}/31 = 1.0683$). We also identify the geometric origin of the $r = 3 \dots 16$ plateau ($2\theta_0(1) \approx \pi/4$ to $7.2 \times 10^{-3}$ rad) and numerically observe $\rho(S_\ell) \to 1/\sqrt{2}$ and $\|S_\ell^r e_0\|_{L^2} \approx 2^{-(r-2)/2}$ up to $\ell = 256$.

- **Honest Scope (What Remains Open).** This is a **partial result**: closing the gap between our certified $\gamma \ge 1.473 \times 10^{-11}$ and the conjectured $\gamma = 1/2$, and establishing a pointwise Diophantine lower bound $d_{p, r}(1) \ge 2^{-r - o(r)}$ at the single transcendental point $\lambda = 1$, remain open (§8).

---

## 2. Exact $\mathrm{SO}(3)$ Spherical-Pole Reduction and Reversal Identity

### 2.1 From $\mathrm{SU}(2)$ to $\mathrm{SO}(3)$ on $S^2$
Following §8 of `proof.md`, set $S(q) = i e^{-iq/2} U(q) = (i W) e^{-i(q/2)\sigma_3} \in \mathrm{SU}(2)$, where $\sigma_1, \sigma_2, \sigma_3$ are the Pauli matrices and $W = \frac{1}{\sqrt{2}}(\sigma_1 + \sigma_3)$. For any $q \in \mathcal{Q}_r$, the product $S(q) S(2q) \cdots S(2^{r-1} q)$ equals $A_r(q)$ times $i^r e^{-i(2^r - 1)q/2}$, whose square is $(-1)^r e^{iq}$. Hence, setting $\psi = (x, y)^T = S(q)\cdots S(2^{r-1}q) w$ for a real vector $w = (w_1, w_2)^T \in \mathbb{R}^2$ of squared norm $C$, we have $D_q(A_r(q) w) = 2 |\operatorname{Re}(x y)|$.

Identify any $\psi = (x, y)^T \in \mathbb{C}^2$ with the matrix
$$M(\psi) := \begin{pmatrix} x & -\bar{y} \\ y & \bar{x} \end{pmatrix} \in \sqrt{C} \cdot \mathrm{SU}(2).$$
Because $\mathrm{SU}(2)$ is closed under multiplication, $M(g \psi) = g M(\psi)$ for every $g \in \mathrm{SU}(2)$. Direct matrix multiplication gives
$$M(\psi) \sigma_1 M(\psi)^\dagger = \begin{pmatrix} -2\operatorname{Re}(xy) & x^2 - \bar{y}^2 \\ \bar{x}^2 - y^2 & 2\operatorname{Re}(xy) \end{pmatrix},$$
and hence
$$\frac{2\operatorname{Re}(xy)}{C} = -\frac{1}{2} \operatorname{Tr}\!\left( \frac{M(\psi)}{\sqrt{C}} \sigma_1 \frac{M(\psi)^\dagger}{\sqrt{C}} \sigma_3 \right).$$
Let $\Phi: \mathrm{SU}(2) \to \mathrm{SO}(3)$ be the standard double cover defined by $\Phi(g)_{ab} = \frac{1}{2}\operatorname{Tr}(g \sigma_b g^\dagger \sigma_a)$ ($a, b \in \{1, 2, 3\}$). Then $\Phi(g M(w)/\sqrt{C}) = \Phi(g) \Phi(M(w)/\sqrt{C})$. Setting $\hat{u}_w := \Phi(M(w)/\sqrt{C}) e_1 \in S^2$, direct computation on $M(w) = \begin{pmatrix} w_1 & -w_2 \\ w_2 & w_1 \end{pmatrix}$ yields
$$\hat{u}_w = \frac{1}{C} \begin{pmatrix} w_1^2 - w_2^2 \\ 0 \\ -2 w_1 w_2 \end{pmatrix} = \begin{pmatrix} \cos 2\theta_w \\ 0 \\ -\sin 2\theta_w \end{pmatrix}, \qquad \theta_w := \arctan(w_2 / w_1).$$
For $i W = \frac{i}{\sqrt{2}}(\sigma_1 + \sigma_3)$ and $e^{-i(q/2)\sigma_3}$, we obtain
$$R_W := \Phi(i W) = \begin{pmatrix} 0 & 0 & 1 \\ 0 & -1 & 0 \\ 1 & 0 & 0 \end{pmatrix}, \qquad R_z(q) := \Phi(e^{-i(q/2)\sigma_3}) = \begin{pmatrix} \cos q & -\sin q & 0 \\ \sin q & \cos q & 0 \\ 0 & 0 & 1 \end{pmatrix},$$
and therefore
$$R(q) := \Phi(S(q)) = R_W R_z(q) = \begin{pmatrix} 0 & 0 & 1 \\ -\sin q & -\cos q & 0 \\ \cos q & -\sin q & 0 \end{pmatrix} \in \mathrm{SO}(3).$$
Moreover, for $w_1 = W w_0 = \frac{1}{\sqrt{2}}(u_0 + v_0, u_0 - v_0)^T$, we have $w_{1,1}^2 - w_{1,2}^2 = 2 u_0 v_0$ and $-2 w_{1,1} w_{1,2} = -(u_0^2 - v_0^2)$, so $\hat{u}_1 = - R_W \hat{u}_0$. Thus the discrete minimization problem in §8 of `proof.md` is **identically equivalent** to
$$d_{p, r}(\lambda) = C_\lambda \cdot \min_{q \in \mathcal{Q}_r} \Big( 1 - \big| \langle e_3, \, R(q) R(2q) \cdots R(2^{r-1}q) \hat{u}_{(p-r)\bmod 2}(\lambda) \rangle \big| \Big). \tag{2.1}$$

### 2.2 Reversal identity and geometric explanation of the $r = 3 \dots 16$ plateau
Let $Q := \begin{pmatrix} 0 & 0 & 1 \\ 0 & 1 & 0 \\ 1 & 0 & 0 \end{pmatrix}$. Then $Q^2 = I$, $Q^T = Q$, and direct entrywise inspection verifies
$$Q R(q)^T Q = R(q) \qquad (\forall q \in \mathbb{R}). \tag{2.2}$$
Applying (2.2) to the $r$-fold product gives $R(q) R(2q) \cdots R(2^{r-1}q) = Q \big( R(2^{r-1}q) \cdots R(q) \big)^T Q$. Since $Q e_3 = e_1$,
$$\langle e_3, \, R(q) R(2q) \cdots R(2^{r-1}q) \hat{u} \rangle = \langle R(2^{r-1}q) \cdots R(q) e_1, \, Q \hat{u} \rangle. \tag{2.3}$$
Note also the geometric origin of the long plateau $d_{0, r} = d_{1, r} \approx 5.43775324 \times 10^{-5}$ for $3 \le r \le 16$: at $\lambda = 1$, $2\theta_0(1) = 2\arctan(v_0/u_0) \approx 0.778201$ rad lies within $\Delta\theta = \pi/4 - 2\theta_0(1) \approx 0.007197$ rad of $\pi/4$. At $r = 3$, the exact rotation $R(\pi/4) R(\pi/2) R(\pi)$ maps $(\cos\frac{\pi}{4}, 0, -\sin\frac{\pi}{4})^T$ exactly to $\pm e_3$, producing $C_1(1 - \cos\Delta\theta) \approx 5.43775 \times 10^{-5}$ already at depth 3; because typical $2^r$-sample distances only drop below $5.4 \times 10^{-5}$ once $2^{-r} \lesssim 2^{-15}$, this accidental depth-3 near-hit dominates until $r = 17$.

---

## 3. Theorem 1: Martingale Orthogonality and Exact Non-Integrability of the $\mathrm{SO}(3)$ Cocycle

For $n \ge 1$ and $\phi \in \mathbb{R}$, define the reversed $n$-step cocycle
$$g_n(\phi) := R(2^{n-1}\phi) \cdots R(2\phi) R(\phi) \in \mathrm{SO}(3),$$
and for $\theta \in [0, 2\pi]$ and branch index $a \in \{0, 1, \dots, 2^n - 1\}$, write $\theta_a := (\theta + 2\pi a) / 2^n$. Let $\hat{L}_1, \hat{L}_2, \hat{L}_3 \in \mathfrak{so}(3)$ be the standard infinitesimal rotation generators $\hat{L}_k \mathbf{x} = e_k \times \mathbf{x}$, so that $R'(\alpha) = R_W R_z'(\alpha) = R(\alpha) \hat{L}_3$. Differentiating $g_n(\theta_a)$ with respect to $\theta$ (using $d\theta_a / d\theta = 2^{-n}$) and trivializing on the right yields
$$\left( \frac{d}{d\theta} g_n(\theta_a) \right) g_n(\theta_a)^{-1} = \sum_{k=0}^{n-1} 2^{k-n} \big( R(2^{n-1}\theta_a) \cdots R(2^k\theta_a) \big) \hat{L}_3 \big( R(2^{n-1}\theta_a) \cdots R(2^k\theta_a) \big)^{-1}.$$
Because $M \hat{L}_3 M^{-1}$ is the cross-product operator of the vector $M e_3$ for any $M \in \mathrm{SO}(3)$, the corresponding target-frame angular velocity vector $\mathbf{W}_n(\theta_a) \in \mathbb{R}^3$ is
$$\mathbf{W}_n(\theta_a) = \sum_{k=0}^{n-1} 2^{k-n} \mathbf{u}_k(\theta_a), \qquad \mathbf{u}_k(\phi) := R(2^{n-1}\phi) \cdots R(2^k\phi) e_3 \in S^2. \tag{3.1}$$
Since $R(\alpha) e_3 = R_W e_3 = e_1$ is independent of $\alpha$, we have:
- For $k = n - 1$: $\mathbf{u}_{n-1}(\theta_a) = e_1$ (constant!).
- For $k = n - j$ ($2 \le j \le n$): $\mathbf{u}_{n-j}(\theta_a) = R(2^{n-1}\theta_a) \cdots R(2^{n-j+1}\theta_a) e_1$.

Define the branch mean $\overline{\mathbf{W}}_n(\theta) := 2^{-n} \sum_{a=0}^{2^n-1} \mathbf{W}_n(\theta_a)$ and the $3 \times 3$ covariance matrix
$$\Sigma_n^{\text{all}}(\theta) := \frac{1}{2^n} \sum_{a=0}^{2^n-1} \big( \mathbf{W}_n(\theta_a) - \overline{\mathbf{W}}_n(\theta) \big) \big( \mathbf{W}_n(\theta_a) - \overline{\mathbf{W}}_n(\theta) \big)^T.$$

**Theorem 1 (Exact Martingale Covariance & Non-Integrability).**
*For every $n \ge 1$ and every $\theta \in [0, 2\pi]$:*
1. *(Exact mean and derivative bounds)* $\overline{\mathbf{W}}_n(\theta) = \frac{1}{2} e_1$, $\|\mathbf{W}_n(\theta_a) - \frac{1}{2} e_1\| < \frac{1}{2}$, $\|\mathbf{W}_n(\theta_a)\| < 1$, and $\left\| \frac{d}{d\theta} \mathbf{W}_n(\theta_a) \right\| < \frac{1}{3}$.
2. *(Martingale orthogonality & Loewner monotonicity)*
   $$\Sigma_n^{\text{all}}(\theta) = \sum_{j=2}^{n} 4^{-j} C_j(\theta), \qquad C_j(\theta) := \frac{1}{2^{j-1}} \sum_{a=0}^{2^{j-1}-1} \mathbf{u}_{n-j}(\theta_a) \mathbf{u}_{n-j}(\theta_a)^T \succeq 0.$$
   In particular, $\Sigma_n^{\text{all}}(\theta) \succeq \Sigma_4^{\text{all}}(\theta)$ in the Loewner order for all $n \ge 4$.
3. *(Uniform strict positivity)* For all $n \ge 4$ and all $\theta \in [0, 2\pi]$,
   $$\Sigma_n^{\text{all}}(\theta) \succeq \Sigma_4^{\text{all}}(\theta) \succeq \frac{1}{512} I_3,$$
   with equality of the minimal eigenvalue $\lambda_{\min}(\Sigma_4^{\text{all}}(\pi)) = 1/512$. Moreover, $n \ge 4$ is sharp: $\det \Sigma_3^{\text{all}}(\pi) = 0$.

*Proof.*
**(1)–(2) Martingale structure.** For $j \ge 2$, the angles $2^{n-1}\theta_a, \dots, 2^{n-j+1}\theta_a$ are $(\theta + 2\pi a)/2, \dots, (\theta + 2\pi a)/2^{j-1}$, which depend only on $a \bmod 2^{j-1}$. Shifting $a \mapsto a + 2^{j-2} \pmod{2^n}$ leaves all angles $2^{n-1}\theta_a, \dots, 2^{n-j+2}\theta_a$ unchanged modulo $2\pi$, while shifting the rightmost angle $2^{n-j+1}\theta_a$ by $\pi$. Since $R(\alpha + \pi) e_1 = (0, \sin\alpha, -\cos\alpha)^T = -R(\alpha) e_1$, this shift negates $\mathbf{u}_{n-j}(\theta_a)$ while leaving every $\mathbf{u}_{n-i}(\theta_a)$ with $i < j$ invariant. Consequently:
- $2^{-n} \sum_{a=0}^{2^n-1} \mathbf{u}_{n-j}(\theta_a) = \mathbf{0}$ for every $j \ge 2$, giving $\overline{\mathbf{W}}_n(\theta) = \frac{1}{2} e_1$;
- $2^{-n} \sum_{a=0}^{2^n-1} \mathbf{u}_{n-j}(\theta_a) \mathbf{u}_{n-i}(\theta_a)^T = 0$ whenever $2 \le i < j \le n$.

Expanding $\Sigma_n^{\text{all}}(\theta)$ therefore drops all cross-terms and produces the exact positive-semidefinite sum $\sum_{j=2}^n 4^{-j} C_j(\theta)$, proving $\Sigma_n^{\text{all}}(\theta) \succeq \Sigma_4^{\text{all}}(\theta)$ for all $n \ge 4$.

For the norm and derivative bounds: $\|\mathbf{W}_n(\theta_a) - \frac{1}{2}e_1\| \le \sum_{j=2}^n 2^{-j} < \frac{1}{2}$, hence $\|\mathbf{W}_n(\theta_a)\| < 1$. In $\mathbf{u}_{n-j}(\theta_a)$, the product of $j-1$ rotation matrices has angular speeds $2^{-1}, 2^{-2}, \dots, 2^{-(j-1)}$ with respect to $\theta$, and $\|R'(\alpha)\|_{\mathrm{op}} = 1$; since $\mathbf{u}_{n-1} = e_1$ is constant,
$$\left\| \frac{d}{d\theta} \mathbf{W}_n(\theta_a) \right\| \le \sum_{j=2}^{n} 2^{-j} \sum_{s=1}^{j-1} 2^{-s} = \sum_{j=2}^{n} 2^{-j}(1 - 2^{1-j}) < \frac{1}{2} - 2 \cdot \frac{1/16}{1 - 1/4} = \frac{1}{2} - \frac{1}{6} = \frac{1}{3}.$$

**(3) Exact evaluation of $\Sigma_4^{\text{all}}(\theta)$ and Sylvester's criterion.** Introduce the right-handed orthonormal frame $F(\theta) = [\mathbf{f}_1, \mathbf{f}_2(\theta), \mathbf{f}_3(\theta)] \in \mathrm{SO}(3)$ where
$$\mathbf{f}_1 = (1, 0, 0)^T, \qquad \mathbf{f}_2(\theta) = (0, -\sin\tfrac{\theta}{2}, \cos\tfrac{\theta}{2})^T, \qquad \mathbf{f}_3(\theta) = (0, \cos\tfrac{\theta}{2}, \sin\tfrac{\theta}{2})^T.$$
Write $c = \cos(\theta/2)$ and $s = \sin(\theta/2)$.
- **$j = 2$** ($4^{-2} = 1/16$): $\mathbf{u}_{n-2}(\theta_a) = R(\frac{\theta}{2} + \pi a) e_1 = (-1)^a \mathbf{f}_2(\theta)$, so $F(\theta)^T C_2(\theta) F(\theta) = \operatorname{diag}(0, 1, 0)$.
- **$j = 3$** ($4^{-3} = 1/64$): Writing $\alpha_a = \frac{\theta}{4} + \frac{\pi}{2} a$, direct multiplication yields $R(\frac{\theta}{2} + \pi a) R(\alpha_a) e_1 = \cos(\alpha_a)\mathbf{f}_1 + (-1)^a \sin(\alpha_a)\mathbf{f}_3$. Averaging over $a \in \{0, 1, 2, 3\}$ gives $\frac{1}{4}\sum \cos^2 \alpha_a = \frac{1}{2}$, $\frac{1}{4}\sum \sin^2 \alpha_a = \frac{1}{2}$, and $\frac{1}{4}\sum (-1)^a \cos\alpha_a \sin\alpha_a = \frac{1}{8}\sum (-1)^a \sin(\frac{\theta}{2} + \pi a) = \frac{1}{2} s$, so
  $$F(\theta)^T C_3(\theta) F(\theta) = \begin{pmatrix} 1/2 & 0 & s/2 \\ 0 & 0 & 0 \\ s/2 & 0 & 1/2 \end{pmatrix}.$$
  Notice immediately that $F(\pi)^T \Sigma_3^{\text{all}}(\pi) F(\pi) = \frac{1}{16} \operatorname{diag}(0, 1, 0) + \frac{1}{128} \begin{pmatrix} 1 & 0 & 1 \\ 0 & 0 & 0 \\ 1 & 0 & 1 \end{pmatrix}$ is singular (null vector $\mathbf{f}_1 - \mathbf{f}_3$), proving sharpness of $n \ge 4$.
- **$j = 4$** ($4^{-4} = 1/256$): Writing $\gamma_a = \frac{\theta}{8} + \frac{\pi}{4} a$ ($a = 0, \dots, 7$), we compute $R(\alpha_a) R(\gamma_a) e_1 = (\cos\gamma_a, \cos\alpha_a\sin\gamma_a, \sin\alpha_a\sin\gamma_a)^T$ and apply $R(\frac{\theta}{2} + \pi a)$, yielding in the basis $(\mathbf{f}_1, \mathbf{f}_2, \mathbf{f}_3)$:
  $$F(\theta)^T \mathbf{u}_{n-4}(\theta_a) = \begin{pmatrix} \sin\alpha_a \sin\gamma_a \\ (-1)^a \cos\gamma_a \\ -(-1)^a \cos\alpha_a \sin\gamma_a \end{pmatrix}.$$
  Averaging the outer products over $a = 0, \dots, 7$ using elementary root-of-unity orthogonality ($\frac{1}{8}\sum_{a=0}^7 e^{i k \pi a / 4} = \mathbf{1}_{8 \mid k}$) gives:
  - $(1,1)$ entry: $\frac{1}{8}\sum \sin^2\alpha_a \sin^2\gamma_a = \frac{1}{4}$;
  - $(2,2)$ entry: $\frac{1}{8}\sum \cos^2\gamma_a = \frac{1}{2}$;
  - $(3,3)$ entry: $\frac{1}{8}\sum \cos^2\alpha_a \sin^2\gamma_a = \frac{1}{4}$;
  - $(1,2)$ entry: using $2\gamma_a = \alpha_a$ so $\sin\gamma_a \cos\gamma_a = \frac{1}{2}\sin\alpha_a$, we obtain $\frac{1}{8}\sum (-1)^a \sin\alpha_a \sin\gamma_a \cos\gamma_a = \frac{1}{16}\sum (-1)^a \sin^2\alpha_a = \frac{1}{32}\sum (-1)^a (1 - \cos(\frac{\theta}{2} + \pi a)) = -\frac{1}{4} c$;
  - $(1,3)$ entry: $-\frac{1}{8}\sum (-1)^a \sin\alpha_a \cos\alpha_a \sin^2\gamma_a = -\frac{1}{16}\sum (-1)^a \sin(\frac{\theta}{2} + \pi a) \cdot \frac{1 - \cos\alpha_a}{2} = -\frac{1}{4} s$;
  - $(2,3)$ entry: $-\frac{1}{8}\sum \cos\alpha_a \sin\gamma_a \cos\gamma_a = -\frac{1}{16}\sum \cos\alpha_a \sin\alpha_a = 0$.

  Hence
  $$F(\theta)^T C_4(\theta) F(\theta) = \begin{pmatrix} 1/4 & -c/4 & -s/4 \\ -c/4 & 1/2 & 0 \\ -s/4 & 0 & 1/4 \end{pmatrix}.$$

Combining $1024\,\Sigma_4^{\text{all}} = 64 C_2 + 16 C_3 + 4 C_4$ in the orthonormal frame $F(\theta)$ gives the exact identity
$$1024 \, F(\theta)^T \Sigma_4^{\text{all}}(\theta) F(\theta) = \begin{pmatrix} 9 & -c & 7s \\ -c & 66 & 0 \\ 7s & 0 & 9 \end{pmatrix}. \tag{3.2}$$
Subtract $2 I_3$ and apply Sylvester's criterion to $M(\theta) := 1024\, F(\theta)^T \Sigma_4^{\text{all}}(\theta) F(\theta) - 2 I_3 = \begin{pmatrix} 7 & -c & 7s \\ -c & 64 & 0 \\ 7s & 0 & 7 \end{pmatrix}$:
$$D_1 = 7 > 0, \qquad D_2 = 7 \cdot 64 - c^2 = 448 - c^2 \ge 447 > 0,$$
$$D_3 = \det M(\theta) = 7(448 - c^2) - 49 \cdot 64 s^2 = 3136(1 - s^2) - 7 c^2 = 3129 c^2 \ge 0.$$
Thus $M(\theta) \succeq 0$ for all $\theta \in [0, 2\pi]$, i.e., $\Sigma_4^{\text{all}}(\theta) \succeq \frac{2}{1024} I_3 = \frac{1}{512} I_3$. $\square$

---

## 4. Theorem 2: Self-Contained Uniform Exponential Spectral Gap for Rodgers's Transfer Operators

### 4.1 Transfer operator and exact Casimir lower bound
For each integer spin $\ell \ge 1$, let $(\pi_\ell, V_\ell)$ be the $(2\ell+1)$-dimensional unitary irreducible representation of $\mathrm{SO}(3)$ realized on the space $\mathcal{H}_\ell(S^2)$ of degree-$\ell$ spherical harmonics with inner product $\langle \cdot, \cdot \rangle$ and norm $\|\cdot\|$. Let $J_k := -i \, d\pi_\ell(\hat{L}_k)$ ($k = 1, 2, 3$) be the Hermitian angular-momentum generators on $V_\ell$. They satisfy:
- $\|\mathbf{w} \cdot \mathbf{J}\|_{\mathrm{op}} = \ell \|\mathbf{w}\|$ for every $\mathbf{w} \in \mathbb{R}^3$;
- the Casimir identity $J_1^2 + J_2^2 + J_3^2 = \ell(\ell+1) I_{V_\ell}$.

Define the twisted transfer operator $\mathcal{L}_\ell$ on $C^1(S^1, V_\ell)$ and the unweighted scalar operator $\mathcal{L}_0$ on $C^1(S^1, \mathbb{R})$ by
$$(\mathcal{L}_\ell f)(\theta) := \frac{1}{2} \sum_{\sigma \in \{0, 1\}} \pi_\ell\big(R(\tfrac{\theta}{2} + \pi \sigma)\big) f(\tfrac{\theta}{2} + \pi \sigma), \qquad (\mathcal{L}_0 u)(\theta) := \frac{1}{2} \sum_{\sigma \in \{0, 1\}} u(\tfrac{\theta}{2} + \pi \sigma).$$
By induction on $r \ge 1$,
$$(\mathcal{L}_\ell^r f)(\theta) = \frac{1}{2^r} \sum_{a=0}^{2^r-1} \pi_\ell\big(g_r(\theta_a)\big) f(\theta_a), \qquad \theta_a = \frac{\theta + 2\pi a}{2^r}.$$
On the finite-dimensional polynomial subspace $(P_\ell)^{2\ell+1}$, $\mathcal{L}_\ell$ coincides with Rodgers's operator $S_\ell$ (with $\omega = e^{i\theta}$), and evaluating at $\theta = 0$ ($\omega = 1$) on a constant vector $v \in V_\ell$ gives
$$(\mathcal{L}_\ell^r v)(0) = (S_\ell^r v)(1) = \frac{1}{2^r} \sum_{q \in \mathcal{Q}_r} T^\ell(2^{r-1}q) \cdots T^\ell(q) v. \tag{4.1}$$

**Lemma 4.1 (Noncommutative Casimir lower bound).** *For any real symmetric $3\times 3$ matrix $\Sigma \succeq \kappa^2 I_3$ and any $v \in V_\ell$,*
$$\langle v, \, \mathbf{J}^T \Sigma \mathbf{J} \, v \rangle \ge \kappa^2 \ell(\ell + 1) \|v\|^2.$$
*Proof.* Diagonalize the positive semidefinite real symmetric matrix $\Sigma - \kappa^2 I_3 = \sum_{r=1}^3 \lambda_r \mathbf{e}_r \mathbf{e}_r^T$ with $\lambda_r \ge 0$ and $\mathbf{e}_r \in \mathbb{R}^3$. Because each $\mathbf{e}_r \cdot \mathbf{J}$ is Hermitian, $\mathbf{J}^T (\Sigma - \kappa^2 I_3) \mathbf{J} = \sum_{r=1}^3 \lambda_r (\mathbf{e}_r \cdot \mathbf{J})^2 \succeq 0$. Hence $\langle v, \mathbf{J}^T \Sigma \mathbf{J} v \rangle \ge \kappa^2 \langle v, (J_1^2 + J_2^2 + J_3^2) v \rangle = \kappa^2 \ell(\ell+1) \|v\|^2$. $\square$

### 4.2 Unified Dolgopyat cone contraction in $L^2(S^1)$
Fix rational parameters
$$n = 16, \qquad A = \frac{11}{10}, \qquad c_{\mathrm{bar}} = \frac{199}{200}, \qquad \delta = \frac{3}{50}, \qquad \tau = \frac{1}{50}, \qquad \kappa = \frac{1}{16\sqrt{2}}.$$
For any integer $\ell \ge 1$, define the Dolgopyat cone
$$\mathcal{K}_\ell(A) := \Big\{ (f, u) \in C^1(S^1, V_\ell) \times C^1(S^1, (0, \infty)) : \|f(\theta)\| \le u(\theta), \ \|f'(\theta)\| \le A\ell u(\theta), \ |u'(\theta)| \le A\ell u(\theta) \ \forall \theta \in S^1 \Big\}.$$

**Proposition 4.2 (Uniform $L^2$ cone contraction).** *With the explicit parameters above, there exists an explicit constant $\gamma_{\mathrm{step}} \ge 4.084517 \times 10^{-10}$ (independent of $\ell$) such that for every integer $\ell \ge 1$ and every $(f, u) \in \mathcal{K}_\ell(A)$, there exists $\chi \in C^1(S^1, [1-\eta, 1])$ such that $(f_1, u_1) := (\mathcal{L}_\ell^n f, \, \chi \cdot \mathcal{L}_0^n u) \in \mathcal{K}_\ell(A)$ and*
$$\int_{S^1} u_1(\theta)^2 \frac{d\theta}{2\pi} \le (1 - \gamma_{\mathrm{step}}) \int_{S^1} u(\theta)^2 \frac{d\theta}{2\pi}.$$

*Proof.*
Partition $S^1 = \mathbb{R}/2\pi\mathbb{Z}$ into $K := \lceil 2\pi \ell / \delta \rceil$ equal intervals $I_1, \dots, I_K$ of length $h = 2\pi / K$. For every $\ell \ge 1$,
$$h_{\mathrm{lo}} := \frac{\delta}{1 + \delta/(2\pi)} \le h \ell \le \delta =: h_{\mathrm{hi}}.$$
Write $\mathbb{E}_a[\cdot] := 2^{-n} \sum_{a=0}^{2^n-1}[\cdot]$, $\|X\|_a := (\mathbb{E}_a \|X_a\|^2)^{1/2}$, $v_a(\theta) := \pi_\ell(g_n(\theta_a)) f(\theta_a)$, $\bar{v}(\theta) := (\mathcal{L}_\ell^n f)(\theta) = \mathbb{E}_a[v_a(\theta)]$, and $r_a(\theta) := v_a(\theta) - \bar{v}(\theta)$.

**Step 1: Exact derivative formulas and envelope stability.**
From Theorem 1 and $\frac{d}{d\theta}\pi_\ell(g_n(\theta_a)) = i(\mathbf{W}_n(\theta_a)\cdot\mathbf{J})\pi_\ell(g_n(\theta_a))$,
$$v_a'(\theta) = i (\mathbf{W}_n(\theta_a)\cdot\mathbf{J}) v_a(\theta) + e_a(\theta), \qquad e_a(\theta) := 2^{-n} \pi_\ell(g_n(\theta_a)) f'(\theta_a). \tag{4.2}$$
Decompose $\mathbf{W}_n(\theta_a) = \frac{1}{2} e_1 + \widetilde{\mathbf{W}}_n(\theta_a)$, where $\mathbb{E}_a[\widetilde{\mathbf{W}}_n(\theta_a)] = \mathbf{0}$ and $\|\widetilde{\mathbf{W}}_n(\theta_a)\| < \frac{1}{2}$ by Theorem 1(1). Taking $\mathbb{E}_a$ of (4.2) and using $\mathbb{E}_a[r_a] = 0$ and $\mathbb{E}_a[\widetilde{\mathbf{W}}_n] = \mathbf{0}$, two cross-terms vanish identically:
$$\bar{v}'(\theta) = i\big(\tfrac{1}{2} J_1\big) \bar{v}(\theta) + \mathbb{E}_a\big[ i(\widetilde{\mathbf{W}}_n(\theta_a)\cdot\mathbf{J}) r_a(\theta) \big] + \mathbb{E}_a[e_a(\theta)]. \tag{4.3}$$
Fix one interval $I = [\theta_0, \theta_1]$ ($\theta_1 = \theta_0 + h$) and set $M_2 := \big((\mathcal{L}_0^n u^2)(\theta_0)\big)^{1/2} > 0$. Because $|u'(\phi)| \le A \ell u(\phi)$ and $d\theta_a/d\theta = 2^{-n}$, Gronwall's inequality implies that for every $\theta \in I$ and every $a$, $E_u^{-1} u(\theta_{0,a}) \le u(\theta_a) \le E_u u(\theta_{0,a})$ where $E_u := \exp(2^{-n} A \delta)$. In particular, on all of $I$:
$$E_u^{-2} M_2^2 \le (\mathcal{L}_0^n u^2)(\theta) \le E_u^2 M_2^2, \qquad \|v(\theta)\|_a \le E_u M_2, \qquad \|e(\theta)\|_a \le 2^{-n} A \ell E_u M_2.$$

**Step 2: Uniform lower bound on the Hilbert variance deficit $Q(\theta)$.**
Define the nonnegative $C^1$ deficit
$$Q(\theta) := (\mathcal{L}_0^n u^2)(\theta) - \|\bar{v}(\theta)\|^2 = \big[(\mathcal{L}_0^n u^2)(\theta) - (\mathcal{L}_0^n \|f\|^2)(\theta)\big] + \|r(\theta)\|_a^2 \ge \|r(\theta)\|_a^2,$$
and let $S := \sup_{\theta \in I} \sqrt{Q(\theta)}$.
- If $\|\bar{v}(\theta_0)\| \le c_{\mathrm{bar}} M_2$, then $S \ge \sqrt{Q(\theta_0)} \ge \sqrt{1 - c_{\mathrm{bar}}^2}\, M_2 =: S_0 M_2$.
- Otherwise $\|\bar{v}(\theta_0)\| > c_{\mathrm{bar}} M_2$. Integrating $r_a'(\theta) = v_a'(\theta) - \bar{v}'(\theta)$ over $[\theta_0, \theta_1]$ gives $r_a(\theta_1) - r_a(\theta_0) = \int_{\theta_0}^{\theta_1} \Pi_\perp\big(i(\mathbf{W}_n(\theta_a)\cdot\mathbf{J}) v_a(\theta) + e_a(\theta)\big) d\theta$, where $\Pi_\perp(X)_a := X_a - \mathbb{E}_b[X_b]$ is an orthogonal projection in $\|\cdot\|_a$. Splitting $(\mathbf{W}_n(\theta_a)\cdot\mathbf{J}) v_a(\theta)$ at $(\theta_0, \bar{v}(\theta_0))$ into four terms:
  1. *Main term:* $i(\widetilde{\mathbf{W}}_n(\theta_{0,a})\cdot\mathbf{J})\bar{v}(\theta_0)$ (already mean-zero in $a$). By Theorem 1(3) and Lemma 4.1, its $\|\cdot\|_a$-norm is $\langle \bar{v}(\theta_0), \mathbf{J}^T \Sigma_n^{\text{all}}(\theta_0) \mathbf{J} \bar{v}(\theta_0)\rangle^{1/2} \ge \kappa \sqrt{\ell(\ell+1)}\,\|\bar{v}(\theta_0)\| > \kappa c_{\mathrm{bar}} \ell M_2$. Integrating over $[\theta_0, \theta_1]$ yields $\ge \kappa c_{\mathrm{bar}} (h\ell) M_2$.
  2. *$\mathbf{W}_n$-variation:* By Theorem 1(1), $\|\mathbf{W}_n(\theta_a) - \mathbf{W}_n(\theta_{0,a})\| \le \frac{1}{3}(\theta - \theta_0)$, so its integral in $\|\cdot\|_a$ is at most $\frac{1}{3} \cdot \frac{h^2}{2} \cdot \ell E_u M_2 \le \frac{1}{6} \delta E_u (h\ell) M_2$ (using $\ell \ge 1$).
  3. *$\bar{v}$-variation:* From (4.3), $\|\bar{v}'(\theta)\| \le (\frac{1}{2} + 2^{-n} A)\ell E_u M_2 + \frac{1}{2}\ell S$. Since $\Pi_\perp$ annihilates $\frac{1}{2}e_1$ and $\|\widetilde{\mathbf{W}}_n\| < \frac{1}{2}$, integrating $\|\Pi_\perp(i(\mathbf{W}_n(\theta_{0,a})\cdot\mathbf{J})(\bar{v}(\theta)-\bar{v}(\theta_0)))\|_a$ over $[\theta_0, \theta_1]$ gives at most $\frac{1}{2}\ell \cdot \frac{h^2}{2} \cdot [(\frac{1}{2} + 2^{-n} A)\ell E_u M_2 + \frac{1}{2}\ell S] \le \frac{1}{8}(1 + 2\cdot 2^{-n} A)\delta E_u (h\ell) M_2 + \frac{1}{8}\delta(h\ell) S$.
  4. *$r_a$ and $e_a$ terms:* Using $\|\mathbf{W}_n\| \le 1$, these integrate to at most $(h\ell) S + 2^{-n} A E_u (h\ell) M_2$.

  Since $\|r(\theta_1) - r(\theta_0)\|_a \le 2 S$, the triangle inequality in $\|\cdot\|_a$ gives
  $$\big(2 + (1 + \tfrac{\delta}{8}) h_{\mathrm{hi}}\big) S \ge \underbrace{\Big(\kappa c_{\mathrm{bar}} - 2^{-n} A E_u - \tfrac{1}{6}\delta E_u - \tfrac{1}{8}(1 + 2\cdot 2^{-n} A)\delta E_u\Big)}_{=:\, \mathrm{net} \,>\, 0} h_{\mathrm{lo}} M_2.$$
  Thus in both cases $S \ge \epsilon_0 M_2$ where $\epsilon_0 := \min\big(S_0, \frac{\mathrm{net}\, h_{\mathrm{lo}}}{2 + (1 + \delta/8)h_{\mathrm{hi}}}\big) \ge 7.631120 \times 10^{-4}$.

**Step 3: Skew-Hermitian energy-derivative cancellation and local pinching.**
Let $\theta_* \in I$ attain $Q(\theta_*) = S^2 \ge \epsilon_0^2 M_2^2$. Split $Q(\theta) = D_u(\theta) + P(\theta)$, where $D_u(\theta) := (\mathcal{L}_0^n u^2)(\theta) - (\mathcal{L}_0^n u)(\theta)^2 \ge 0$ and $P(\theta) := (\mathcal{L}_0^n u)(\theta)^2 - \|\bar{v}(\theta)\|^2 \ge 0$.

- **Subcase (i): $D_u(\theta_*) \ge \frac{1}{2} S^2$.** Set $\chi \equiv 1$ on $I$. Since $|D_u'(\theta)| \le 4 \cdot 2^{-n} A \ell E_u^2 M_2^2$, we have $D_u(\theta) \ge \frac{1}{4} S^2 \ge \frac{1}{4}\epsilon_0^2 M_2^2$ on a subinterval $J_i \subset I$ of length at least $J_{i,\ell}/\ell := \min(h_{\mathrm{lo}}, \epsilon_0^2 / (16 \cdot 2^{-n} A E_u^2)) / \ell$. Hence
  $$\int_I u_1^2 = \int_I (\mathcal{L}_0^n u)^2 = \int_I \mathcal{L}_0^n(u^2) - \int_I D_u \le (1 - \gamma_i) \int_I \mathcal{L}_0^n(u^2), \qquad \gamma_i := \frac{J_{i,\ell}}{h_{\mathrm{hi}}} \cdot \frac{\epsilon_0^2}{4 E_u^2}.$$

- **Subcase (ii): $P(\theta_*) \ge \frac{1}{2} S^2$.** Take the derivative of $\|\bar{v}(\theta)\|^2$ using (4.3). Because $J_1$ is Hermitian, the leading $O(\ell M_2^2)$ term vanishes identically:
  $$\operatorname{Re}\big\langle \bar{v}(\theta), \, i(\tfrac{1}{2} J_1)\bar{v}(\theta) \big\rangle = 0.$$
  Consequently, on all of $I$,
  $$\Big|\frac{d}{d\theta}\|\bar{v}(\theta)\|^2\Big| \le 2\|\bar{v}(\theta)\| \big(\tfrac{1}{2}\ell \|r(\theta)\|_a + 2^{-n} A \ell E_u M_2\big) \le \big(E_u S + 2\cdot 2^{-n} A E_u^2 M_2\big)\ell M_2.$$
  Adding $|((\mathcal{L}_0^n u)^2)'| \le 2\cdot 2^{-n} A \ell E_u^2 M_2^2$ yields
  $$|P'(\theta)| \le \big(E_u S + 4\cdot 2^{-n} A E_u^2 M_2\big)\ell M_2 \qquad (\forall \theta \in I).$$
  Hence $P(\theta) \ge \frac{1}{4} S^2$ on a subinterval $J = [a_J, b_J] \subset I$ whose length is at least
  $$|J| \ge \min\!\left(h, \, \frac{S^2 / 4}{(E_u S + 4\cdot 2^{-n} A E_u^2 M_2)\ell M_2}\right) \ge \frac{J_{\mathrm{ell}}}{\ell}, \qquad J_{\mathrm{ell}} := \min\!\left(h_{\mathrm{lo}}, \, \frac{\epsilon_0}{4 E_u (1 + 4\cdot 2^{-n} A E_u / \epsilon_0)}\right).$$
  On $J$, $\|\bar{v}(\theta)\|^2 \le (\mathcal{L}_0^n u)(\theta)^2 - \frac{1}{4}\epsilon_0^2 M_2^2 \le (1 - \frac{\epsilon_0^2}{4 E_u^2})(\mathcal{L}_0^n u)(\theta)^2$, so $\|\bar{v}(\theta)\| \le (1 - \eta_{\mathrm{avail}})(\mathcal{L}_0^n u)(\theta)$ with $\eta_{\mathrm{avail}} := 1 - \sqrt{1 - \epsilon_0^2/(4 E_u^2)}$.

  Let $\psi \in C^1([0,1], [0,1])$ be the piecewise-cosine ramp equal to $1$ on $[\tau, 1-\tau]$ with $\psi(t) = \frac{1-\cos(\pi t/\tau)}{2}$ on $[0,\tau]$ and symmetrically on $[1-\tau,1]$ ($\psi(0)=\psi'(0)=\psi(1)=\psi'(1)=0$, $\max|\psi'| = \frac{\pi}{2\tau}$). Define $\chi(\theta) := 1 - \eta \psi\big(\frac{\theta - a_J}{b_J - a_J}\big)$ on $J$ and $\chi \equiv 1$ on $I \setminus J$, choosing $\eta > 0$ to satisfy $\eta \le \eta_{\mathrm{avail}}$ and the two cone-preservation inequalities
  $$\frac{1 + 2^{-n} A}{1 - \eta} \le A, \qquad \frac{\pi / (2\tau J_{\mathrm{ell}})}{1 - \eta} \eta + 2^{-n} A \le A.$$
  Then $\|f_1\| \le u_1$, $\|f_1'\| \le \frac{1 + 2^{-n} A}{1 - \eta} \ell u_1 \le A\ell u_1$, and $|u_1'| \le \big(\frac{|\chi'|/\ell}{1-\eta} + 2^{-n} A\big)\ell u_1 \le A\ell u_1$ on $I$. Moreover, on the flat core $J' \subset J$ of length $(1 - 2\tau)|J| \ge (1 - 2\tau) J_{\mathrm{ell}}/\ell$, we have $\chi^2 (\mathcal{L}_0^n u)^2 \le (1 - \eta)^2 \mathcal{L}_0^n(u^2)$, and outside $J'$ we have $\chi^2 (\mathcal{L}_0^n u)^2 \le \mathcal{L}_0^n(u^2)$. Since $\mathcal{L}_0^n(u^2)$ varies by at most $E_u^4$ across $I$,
  $$\int_I u_1^2 \le (1 - \gamma_{ii}) \int_I \mathcal{L}_0^n(u^2), \qquad \gamma_{ii} := (2\eta - \eta^2) \frac{(1 - 2\tau) J_{\mathrm{ell}}}{h_{\mathrm{hi}} E_u^4}.$$

**Step 4: Gluing and global $L^2$ contraction.**
Because $\chi - 1$ and $\chi'$ vanish at the endpoints of every $J_k \subset I_k$, gluing across $k = 1, \dots, K$ yields a global $\chi \in C^1(S^1, [1-\eta, 1])$ with $(f_1, u_1) \in \mathcal{K}_\ell(A)$. Summing over $k = 1, \dots, K$ and using the exact $L^1$-invariance $\int_{S^1} (\mathcal{L}_0^n g)\frac{d\theta}{2\pi} = \int_{S^1} g \frac{d\theta}{2\pi}$ for $g = u^2$ yields $\int_{S^1} u_1^2 \le (1 - \gamma_{\mathrm{step}}) \int_{S^1} u^2$ with $\gamma_{\mathrm{step}} := \min(\gamma_i, \gamma_{ii})$. Direct 200-bit interval evaluation (`verify.py`, Suite 4) certifies $\gamma_{\mathrm{step}} \ge 4.084517 \times 10^{-10}$. $\square$

### 4.3 Proof of Theorem 2
Start with any constant unit vector $v \in V_\ell$ ($\|v\| = 1$), so $(f_0, u_0) := (v, 1) \in \mathcal{K}_\ell(A)$ with $\|u_0\|_{L^2} = 1$. For any $r \ge 0$, write $r = t n + s$ with $t = \lfloor r/n \rfloor$ and $0 \le s < n$. Iterating Proposition 4.2 $t$ times produces $(f_t, u_t) \in \mathcal{K}_\ell(A)$ with $f_t = \mathcal{L}_\ell^{t n} v$ and $\|u_t\|_{L^2(S^1)} \le (1 - \gamma_{\mathrm{step}})^{t/2}$.

To pass from $L^2$ to $L^\infty$, let $\theta_{\max} \in S^1$ attain $M_* := \|u_t\|_\infty = u_t(\theta_{\max})$. Since $|u_t'| \le A \ell u_t$, Gronwall's inequality gives $u_t(\theta) \ge M_* e^{-A\ell|\theta - \theta_{\max}|}$. Integrating over $|\theta - \theta_{\max}| \le \frac{1}{2 A \ell}$ (a subarc of length $\frac{1}{A\ell} < 2\pi$) gives
$$\|u_t\|_{L^2(S^1)}^2 \ge \frac{1}{2\pi A \ell} \cdot e^{-1} M_*^2 \implies \|f_t\|_\infty \le \|u_t\|_\infty \le \sqrt{2\pi e A \ell} \, (1 - \gamma_{\mathrm{step}})^{t/2}.$$
Applying the remaining $s < n$ contractions (since $\|\mathcal{L}_\ell\|_{\infty \to \infty} \le 1$) and using $t \ge r/n - 1$, we obtain for all $\ell \ge 1$ and $r \ge 0$:
$$\big\| (\mathcal{L}_\ell^r v)(0) \big\|_2 \le \|\mathcal{L}_\ell^r v\|_\infty \le C_0 \sqrt{\ell} \, \rho^r, \qquad \rho := (1 - \gamma_{\mathrm{step}})^{1/(2n)}, \qquad C_0 := \frac{\sqrt{2\pi e A}}{\sqrt{1 - \gamma_{\mathrm{step}}}}.$$
200-bit interval evaluation (`verify.py`, Suite 4) certifies $C_0 \le 4.334446$ and $\log_2(1/\rho) \ge 1.841472 \times 10^{-11}$. $\square$

---

## 5. Theorem 3: Compactly Supported $C^3$ Zonal Kernel and First Power-Law Convergence Rate

For any unit vector $\hat{u} \in S^2$ and $q \in \mathcal{Q}_r$, set $t_q := \langle e_3, R(q)\cdots R(2^{r-1}q)\hat{u} \rangle = \langle g_r(q) e_1, Q\hat{u} \rangle$ by (2.3). In $\mathcal{H}_\ell(S^2)$, let $v_{\mathbf{y}}(\mathbf{x}) := \sqrt{2\ell+1}\, P_\ell(\langle \mathbf{x}, \mathbf{y}\rangle)$ ($\|v_{\mathbf{y}}\| = 1$). By the spherical harmonic addition theorem, $\langle \pi_\ell(g_r(q)) v_{e_1}, v_{Q\hat{u}} \rangle = P_\ell(\langle g_r(q) e_1, Q\hat{u} \rangle) = P_\ell(t_q)$. Averaging over $q \in \mathcal{Q}_r$ and applying Theorem 2 gives, for every integer $\ell \ge 1$,
$$\left| \frac{1}{2^r} \sum_{q \in \mathcal{Q}_r} P_\ell(t_q) \right| = \big| \langle (\mathcal{L}_\ell^r v_{e_1})(0), \, v_{Q\hat{u}} \rangle \big| \le C_0 \sqrt{\ell} \, \rho^r. \tag{5.1}$$

**Lemma 5.1 (Compactly supported $C^3$ zonal kernel).** *For any $\Delta \in (0, 1/4]$, define on $t \in [-1, 1]$ the nonnegative even function*
$$g_\Delta(t) := \frac{5}{\Delta^5} \big( |t| - (1 - \Delta) \big)_+^4.$$
*Then:*
1. *(Exact support and normalization)* $g_\Delta(t) \ge 0$ everywhere, $g_\Delta(t) = 0$ whenever $1 - |t| \ge \Delta$, and $\frac{1}{2}\int_{-1}^1 g_\Delta(t)\,dt = 1$.
2. *(Legendre expansion and uniform convergence)* The Legendre coefficients $c_{2j}(\Delta) := (4j+1)\,\frac{1}{2}\int_{-1}^1 g_\Delta(t) P_{2j}(t)\,dt$ ($j \ge 1$; odd coefficients vanish by evenness) satisfy
   $$|c_{2j}(\Delta)| \le (4j+1) \cdot \min\!\left( 1, \, \frac{4850}{\big(2j(2j+1)\big)^2 \Delta^2} \right) \qquad (\forall j \ge 1), \tag{5.2}$$
   the series $1 + \sum_{j=1}^\infty c_{2j}(\Delta) P_{2j}(t)$ converges absolutely and uniformly on $[-1, 1]$ to $g_\Delta(t)$, and
   $$\sum_{j=1}^{\infty} |c_{2j}(\Delta)| \sqrt{2j} \le 1633 \, \Delta^{-5/4}. \tag{5.3}$$

*Proof.*
(1) Nonnegativity and vanishing for $|t| \le 1 - \Delta$ are immediate from the definition. By evenness and the substitution $s = t - (1 - \Delta) \in [0, \Delta]$,
$$\frac{1}{2}\int_{-1}^1 g_\Delta(t)\,dt = \int_{1-\Delta}^1 \frac{5}{\Delta^5} \big(t - (1-\Delta)\big)^4 dt = \frac{5}{\Delta^5} \cdot \frac{\Delta^5}{5} = 1.$$

(2) Since $g_\Delta \ge 0$, $\frac{1}{2}\int_{-1}^1 g_\Delta(t)\,dt = 1$, and $|P_{2j}(t)| \le 1$, we immediately have $|c_{2j}(\Delta)| \le 4j + 1$.

For the high-frequency decay bound, set $a := 1 - \Delta \in [3/4, 1)$ and $h(t) := (t - a)_+^4$ on $[0, 1]$, so $g_\Delta(t) = \frac{5}{\Delta^5} h(t)$ on $[0, 1]$. Let $L f := \frac{d}{dt}\big((1-t^2) f'(t)\big)$ denote the zonal spherical Laplacian, which satisfies $L P_\ell = -\ell(\ell+1) P_\ell$. Writing $t = 1 - \Delta + \Delta x$ ($x \in [0, 1]$), direct polynomial differentiation on $[a, 1]$ gives
$$(L h)(1 - \Delta + \Delta x) = \Delta^3 (-32 x^3 + 24 x^2) + \Delta^4 (-20 x^4 + 32 x^3 - 12 x^2).$$
Because $h(a) = h'(a) = 0$ and $(Lh)(a) = (Lh)'(a) = 0$, while $1 - t^2 = 0$ at $t = 1$, integrating by parts twice on $[a, 1]$ produces zero boundary terms at both $t = a$ and $t = 1$:
$$\int_a^1 h(t) P_\ell(t)\,dt = -\frac{1}{\ell(\ell+1)} \int_a^1 (L h)(t) P_\ell(t)\,dt = \frac{1}{(\ell(\ell+1))^2} \int_a^1 (L^2 h)(t) P_\ell(t)\,dt.$$
Applying $L$ a second time yields the exact polynomial identity on $x \in [0, 1]$:
$$(L^2 h)(1 - \Delta + \Delta x) = \Delta^2 P_0(x) + \Delta^3 P_1(x) + \Delta^4 P_2(x),$$
where
$$P_0(x) = 576 x^2 - 576 x + 96, \qquad P_1(x) = 1024 x^3 - 1776 x^2 + 864 x - 96, \qquad P_2(x) = 400 x^4 - 1024 x^3 + 888 x^2 - 288 x + 24.$$
Applying the termwise $L^1$ bound $\int_0^1 \big|\sum_k b_k x^k\big| dx \le \sum_k \frac{|b_k|}{k+1}$ gives
$$\int_0^1 |P_0(x)|\,dx \le 576, \qquad \int_0^1 |P_1(x)|\,dx \le 1376, \qquad \int_0^1 |P_2(x)|\,dx \le 800.$$
Since $\Delta \in (0, 1/4]$ and $dt = \Delta\,dx$, we obtain
$$\int_a^1 |(L^2 h)(t)|\,dt \le \Delta^3 \left(576 + \frac{1376}{4} + \frac{800}{16}\right) = 970\,\Delta^3.$$
Multiplying by $\frac{5}{\Delta^5}$ and $(4j+1)/(\ell(\ell+1))^2$ (with $\ell = 2j$ and $|P_{2j}| \le 1$) gives
$$|c_{2j}(\Delta)| \le (4j+1) \cdot \frac{5 \cdot 970\,\Delta^3}{\Delta^5 \big(2j(2j+1)\big)^2} = (4j+1) \cdot \frac{4850}{\big(2j(2j+1)\big)^2 \Delta^2},$$
proving (5.2). Because $|c_{2j}(\Delta)| = O_\Delta(j^{-3})$ and $|P_{2j}(t)| \le 1$, the Legendre series $1 + \sum_{j=1}^\infty c_{2j}(\Delta) P_{2j}(t)$ converges absolutely and uniformly on $[-1, 1]$ to a continuous function; since $g_\Delta \in C([-1, 1])$ and $\{P_\ell\}_{\ell \ge 0}$ is complete in $L^2([-1, 1])$, the series equals $g_\Delta(t)$ pointwise for all $t \in [-1, 1]$.

Finally, to prove (5.3), let $J := \lfloor \Delta^{-1/2} \rfloor$. Since $\Delta \le 1/4$, we have $\Delta^{-1/2} \ge 2$, hence $\frac{1}{2}\Delta^{-1/2} \le J \le \Delta^{-1/2}$ and $J + 1 \le 2\Delta^{-1/2}$. Splitting the sum at $J$:
- For $1 \le j \le J$: using $(4j+1)\sqrt{2j} \le 5\sqrt{2}\, j^{3/2}$ and $\sum_{j=1}^J j^{3/2} \le \int_0^{J+1} x^{3/2} dx = \frac{2}{5}(J+1)^{5/2}$,
  $$\sum_{j=1}^{J} |c_{2j}(\Delta)| \sqrt{2j} \le 2\sqrt{2}\,(J+1)^{5/2} \le 2\sqrt{2} \cdot 2^{5/2} \Delta^{-5/4} = 16\,\Delta^{-5/4}.$$
- For $j \ge J + 1$: since $4j + 1 < 2(2j+1)$ and $2j + 1 > 2j$, we have $\frac{(4j+1)\sqrt{2j}}{(2j(2j+1))^2} < \frac{\sqrt{2}}{4 j^{5/2}}$. Using $\sum_{j=J+1}^\infty j^{-5/2} \le \int_J^\infty x^{-5/2} dx = \frac{2}{3} J^{-3/2} \le \frac{2}{3} \cdot 2^{3/2} \Delta^{3/4} = \frac{4\sqrt{2}}{3}\Delta^{3/4}$,
  $$\sum_{j=J+1}^{\infty} |c_{2j}(\Delta)| \sqrt{2j} \le \frac{4850}{\Delta^2} \cdot \frac{\sqrt{2}}{4} \cdot \frac{4\sqrt{2}}{3} \Delta^{3/4} = \frac{4850}{3}\,\Delta^{-5/4} < 1617\,\Delta^{-5/4}.$$

Adding the two estimates yields $\sum_{j=1}^\infty |c_{2j}(\Delta)|\sqrt{2j} \le (16 + 1617)\,\Delta^{-5/4} = 1633\,\Delta^{-5/4}$. $\square$

### Proof of Theorem 3
For any $\Delta \in (0, 1/4]$, averaging the pointwise-convergent Legendre expansion $g_\Delta(t_q) = 1 + \sum_{j=1}^\infty c_{2j}(\Delta) P_{2j}(t_q)$ over the finite set $q \in \mathcal{Q}_r$ and applying (5.1) and (5.3) gives
$$\frac{1}{2^r} \sum_{q \in \mathcal{Q}_r} g_\Delta(t_q) = 1 + \sum_{j=1}^{\infty} c_{2j}(\Delta) \left( \frac{1}{2^r} \sum_{q \in \mathcal{Q}_r} P_{2j}(t_q) \right) \ge 1 - C_0 \rho^r \sum_{j=1}^{\infty} |c_{2j}(\Delta)| \sqrt{2j} \ge 1 - 1633 \, C_0 \, \Delta^{-5/4} \rho^r.$$
Choose $\Delta_r := (3266 \, C_0 \, \rho^r)^{4/5}$. For all sufficiently large $r$ (specifically once $3266 \, C_0 \, \rho^r \le 4^{-5/4}$, so $\Delta_r \le 1/4$), we have $1633 \, C_0 \, \Delta_r^{-5/4} \rho^r = \frac{1}{2}$, hence
$$\frac{1}{2^r} \sum_{q \in \mathcal{Q}_r} g_{\Delta_r}(t_q) \ge \frac{1}{2} > 0.$$
By Lemma 5.1(1), $g_{\Delta_r}(t) = 0$ whenever $1 - |t| \ge \Delta_r$, so there must exist $q \in \mathcal{Q}_r$ with $1 - |t_q| < \Delta_r$. Since $\Delta_r = (3266 \, C_0)^{4/5} 2^{-\beta r}$, this proves
$$d_{p, r}(\lambda) \le C_\lambda \, \Delta_r \le C_1(\lambda) \, 2^{-\beta r}, \qquad \beta := \frac{4}{5}\log_2(1/\rho) \ge 1.473178 \times 10^{-11}.$$
Finally, substituting $r = \lfloor m / (1 + \beta) \rfloor \le m - 7$ (for large $m$) into the proposer's reduction $C_\lambda - B_m(\lambda) \asymp \min_{0 \le r \le m-7} (2^{r-m}\lambda + d_{p, r}(\lambda))$ yields
$$C_\lambda - B_m(\lambda) \le C_2(\lambda) \, 2^{-\frac{\beta}{1+\beta} m} = C_2(\lambda) \, K^{-\gamma}, \qquad \gamma := \frac{\beta}{1 + \beta} \ge 1.473178 \times 10^{-11}. \qquad \square$$

---

## 6. Theorem 4: Full-Measure Lower Bounds Strictly Beating $c/K$

### 6.1 Almost-every target $\hat{u} \in S^2$
For any fixed depth $r$ and $\varepsilon_r := 2^{-r} r^{-2}$, the normalized area on $S^2$ of the double spherical cap $\{\hat{u} \in S^2 : 1 - |\langle \hat{u}, \mathbf{x} \rangle| \le \varepsilon_r\}$ is exactly $\varepsilon_r$. Summing over all $2^r$ points $\mathbf{x}_q = (R(q)\cdots R(2^{r-1}q))^T e_3$ ($q \in \mathcal{Q}_r$) gives total spherical measure at most $2^r \varepsilon_r = r^{-2}$, which is summable in $r$. By the Borel–Cantelli lemma, for Lebesgue-almost-every $\hat{u} \in S^2$, $d_{p, r}(\hat{u}) \ge C \cdot 2^{-r} r^{-2} = 2^{-r - o(r)}$ for all sufficiently large $r$.

### 6.2 Certified open neighborhood $\Lambda_0$ and real-analyticity of $\lambda \mapsto 2\theta_0(\lambda)$
For complex $\lambda$ with $|\lambda - 1| \le 1/4$, each $v_j(\lambda) = \sqrt{\lambda 2^{-j}} (F(e^{-\lambda 2^{-j}}), F(-e^{-\lambda 2^{-j}}))^T$ is holomorphic in $\lambda$ (since $\operatorname{Re}(\lambda 2^{-j}) > 0$ keeps $|e^{-\lambda 2^{-j}}| < 1$), and $\|v_{j+1}(\lambda) - W v_j(\lambda)\| \le C' 2^{-j}$ uniformly on $|\lambda - 1| \le 1/4$. Hence $w_0(\lambda) = \lim_{k\to\infty} v_{2k}(\lambda)$ is holomorphic on $|\lambda - 1| < 1/4$, so $2\theta_0(\lambda) = 2\arctan(v_0(\lambda)/u_0(\lambda))$ is real-analytic on $(3/4, 5/4)$.

In `verify.py` (Suite 1), 200-bit outward-rounded interval arithmetic certifies:
1. $v_0(1)/u_0(1) \in [0.409988860631, 0.409988860632]$ and $v_0(6/5)/u_0(6/5) \in [0.412297417189, 0.412297417190]$ are strictly disjoint, proving $\lambda \mapsto 2\theta_0(\lambda)$ is **non-constant** (so the preimage of any Lebesgue-null subset of the great circle $\mathcal{C} = \{(x, 0, z) \in S^2\}$ has Lebesgue measure zero).
2. Uniformly over $\Lambda_0 := [1 - 10^{-6}, 1 + 10^{-6}]$, every strict anchor inequality in §§5–7 and §13 of `proof.md` holds ($1.33 < x_7 < 1.34$, $0.55 < y_7 < 0.56$, $x_7^2 + y_7^2 < 2.1$, $1.04 < \mathrm{curv}_7 < 1.05$, $2.0846 < C_\lambda < 2.0848$, and $R_H(q) \le 2.080911 < 2.082$ on $t \in [0.1, \pi/(2H)]$). Hence the two-sided reduction $C_\lambda - B_m(\lambda) \asymp \min_{0 \le r \le m-7} (2^r h + d_{p, r}(\lambda))$ holds for every $\lambda \in \Lambda_0$.

### 6.3 Equatorial band bound and proof of Theorem 4
Every real limiting vector $\hat{u}(\lambda)$ lies on the great circle $\mathcal{C} = \{y = 0\} \subset S^2$. For any $\mathbf{x} = (x, y, z) \in S^2$ and $\varepsilon \in (0, 1/4)$, if $1 - |\langle \hat{u}, \mathbf{x} \rangle| \le \varepsilon$ for some $\hat{u} \in \mathcal{C}$, then $|y| \le \|\hat{u} \mp \mathbf{x}\| = \sqrt{2(1 - |\langle \hat{u}, \mathbf{x} \rangle|)} \le \sqrt{2\varepsilon}$, and the intersection of the double cap $\{1 - |\langle \hat{u}, \mathbf{x}\rangle| \le \varepsilon\}$ with $\mathcal{C}$ has 1D arc length at most $8\sqrt{\varepsilon}$.

To bound the equatorial count $N_r(\eta) := 2^{-r} \#\{q \in \mathcal{Q}_r : |(\mathbf{x}_q)_y| \le \eta\}$ where $(\mathbf{x}_q)_y = \langle e_2, (R(q)\cdots R(2^{r-1}q))^T e_3 \rangle = \langle g_r(q) e_1, e_2 \rangle$ (since $Q e_2 = e_2$), introduce for odd $m \ge 3$ the nonnegative even degree-$4(m-1)$ polynomial
$$B_m(y) := \left( \frac{T_m(y)}{m y} \right)^4 = \left( \frac{\sin(m\phi)}{m \sin\phi} \right)^4, \qquad y = \sin\phi \in [-1, 1],$$
where $T_m$ is the Chebyshev polynomial of the first kind.
- For $|y| \le 1/m$, $|\phi| \le \frac{\pi}{2}|y| \le \frac{\pi}{2m}$, so $\left|\frac{\sin(m\phi)}{m\sin\phi}\right| \ge \frac{2}{\pi}$ and $\mathbf{1}_{|y| \le 1/m} \le \frac{\pi^4}{16} B_m(y)$.
- The spherical mean $\mu_m := \frac{1}{2}\int_{-1}^1 B_m(y)\,dy = \int_0^{\pi/2} \big(\frac{\sin(m\phi)}{m\sin\phi}\big)^4 \cos\phi\,d\phi$ satisfies
  $$\mu_m \le \frac{\pi^4}{16 m} \int_0^\infty \left(\frac{\sin u}{u}\right)^4 du = \frac{\pi^5}{48 m}.$$
- In the Legendre expansion $B_m(y) = \mu_m + \sum_{j=1}^{2(m-1)} a_{m,j} P_{2j}(y)$, nonnegativity gives $|a_{m,j}| \le (4j+1)\mu_m$.

Applying Theorem 2 to $B_m(\langle g_r(q) e_1, e_2 \rangle)$ and choosing the largest odd $m_r \le (32 C_0 \rho^r)^{-2/5}$ (so $m_r \asymp 2^{\delta_0 r}$ with $\delta_0 := \frac{2}{5}\log_2(1/\rho) \ge 7.365891 \times 10^{-12}$) gives
$$N_r(1/m_r) \le \frac{\pi^4}{16} \cdot \frac{1}{2^r} \sum_{q \in \mathcal{Q}_r} B_{m_r}((\mathbf{x}_q)_y) \le \frac{\pi^4}{16} \mu_{m_r} (1 + 16 C_0 m_r^{5/2} \rho^r) \le \frac{\pi^9}{384 m_r} = O(2^{-\delta_0 r}).$$
Now set $\varepsilon_r := 2^{-(2 - 2\delta_0) r} r^{-4}$. Since $\sqrt{2\varepsilon_r} \le 1/m_r$ for all large $r$, the number of $q \in \mathcal{Q}_r$ whose $\varepsilon_r$-caps intersect $\mathcal{C}$ is at most $2^r N_r(1/m_r) = O(2^{(1-\delta_0)r})$. Each intersecting cap covers arc length $\le 8\sqrt{\varepsilon_r}$ on $\mathcal{C}$, so the total 1D measure covered on $\mathcal{C}$ at depth $r$ is $O(2^{(1-\delta_0)r}\sqrt{\varepsilon_r}) = O(r^{-2})$, which is summable. By Borel–Cantelli and the non-constant real-analyticity of $\lambda \mapsto 2\theta_0(\lambda)$, for Lebesgue-almost-every $\lambda \in \Lambda_0$ we have $d_{p, r}(\lambda) \ge c \cdot 2^{-(2 - 2\delta_0) r} r^{-4}$ for all large $r$ (both parities). Minimizing $2^{r-m} + 2^{-(2-2\delta_0)r} r^{-4}$ over $r$ gives $r_* = \frac{m}{3 - 2\delta_0} + o(m)$ and hence
$$C_\lambda - B_m(\lambda) \ge K^{-\frac{2 - 2\delta_0}{3 - 2\delta_0} - o(1)} \gg K^{-2/3 - o(1)} \gg K^{-1}. \qquad \square$$

---

## 7. Deep-Depth Exhaustive Search ($r \le 32$), Certified Witnesses, and Spectral Evidence

Using the exact $\mathrm{SO}(3)$ recursion (2.1) with sibling symmetry $\mathbf{v}(q+\pi) = (v_x, -v_y, -v_z)$ and split-table trigonometric evaluation in OpenMP C++17, we exhaustively evaluated all $2^r$ dyadic angles through $r = 32$ ($4.29 \times 10^9$ angles, completing in $5.4\,$s on 16 cores; matching the proposer's certified $r \le 20$ table and $r \le 22$ FFT audit to all printed digits). Every new record witness was independently certified in 200-bit outward-rounded `mpmath.iv` interval arithmetic (`verify.py`, Suite 6, bracket widths $< 10^{-18}$):

| $r$ | Certified $d_{0,r}$ (upper bound witness $j_0$) | $-\frac{\log_2 d_{0,r}}{r}$ | Certified $d_{1,r}$ (upper bound witness $j_1$) | $-\frac{\log_2 d_{1,r}}{r}$ |
|---:|---|---:|---|---:|
| 3 | $5.43775324476 \times 10^{-5}$ ($j_0 = 3$) | 4.7222 | $5.43775324476 \times 10^{-5}$ ($j_1 = 1$) | 4.7222 |
| 17 | $1.36750233053 \times 10^{-5}$ ($j_0 = 3833$) | 0.9505 | $5.43775324476 \times 10^{-5}$ ($j_1 = 16384$) | 0.8333 |
| 19 | $9.38905393240 \times 10^{-7}$ ($j_0 = 133985$) | 1.0538 | $1.26031128446 \times 10^{-5}$ ($j_1 = 230301$) | 0.8566 |
| 20 | $6.74586669140 \times 10^{-7}$ ($j_0 = 40997$) | 1.0250 | $2.02620592018 \times 10^{-6}$ ($j_1 = 124531$) | 0.9456 |
| 23 | $6.74586669140 \times 10^{-7}$ ($j_0 = 327976$) | 0.8913 | $6.42127525610 \times 10^{-7}$ ($j_1 = 1374199$) | 0.8944 |
| 24 | $6.74586669140 \times 10^{-7}$ ($j_0 = 655952$) | 0.8541 | $1.37703265706 \times 10^{-7}$ ($j_1 = 7973579$) | 0.9497 |
| 26 | $3.12756545630 \times 10^{-7}$ ($j_0 = 24985485$) | 0.8311 | $1.37703265706 \times 10^{-7}$ ($j_1 = 31894316$) | 0.8766 |
| 27 | $1.15366021869 \times 10^{-7}$ ($j_0 = 64539421$) | 0.8536 | $1.37703265706 \times 10^{-7}$ ($j_1 = 63788632$) | 0.8441 |
| 28 | $5.68323984637 \times 10^{-8}$ ($j_0 = 31009521$) | 0.8596 | $1.40075076459 \times 10^{-8}$ ($j_1 = 25535655$) | 0.9318 |
| 29 | $3.84510887779 \times 10^{-8}$ ($j_0 = 97435581$) | 0.8494 | $1.40075076459 \times 10^{-8}$ ($j_1 = 217364146$) | 0.8996 |
| 30 | $1.15225809852 \times 10^{-8}$ ($j_0 = 445416241$) | 0.8790 | $1.54992076856 \times 10^{-10}$ ($j_1 = 253636619$) | 1.0862 |
| 31 | $6.44726560228 \times 10^{-9}$ ($j_0 = 317381343$) | 0.8777 | $1.07360269268 \times 10^{-10}$ ($j_1 = 983320949$) | 1.0683 |
| 32 | $4.47937616092 \times 10^{-10}$ ($j_0 = 1075256437$) | 0.9705 | $1.07360269512 \times 10^{-10}$ ($j_1 = 1966641898$) | 1.0349 |

*Additional empirical diagnostics.*
1. At $r = 24$, the counts of angles in the shrinking polar caps $2^{23}(1 - |v_z|) \le B$ match the uniform Poisson expectation $B$ closely: for $B \in \{5, 10, 50, 200\}$, observed counts are $(6, 14, 54, 202)$ for $p = 0$ and $(6, 10, 40, 202)$ for $p = 1$ (all even due to conjugation symmetry $q \mapsto \pi - q$).
2. Direct Arnoldi spectral computation of Rodgers's transfer operators $S_\ell$ for $\ell \in [2, 64]$ shows $\rho(S_2) \approx 0.82948$, $\rho(S_4) \approx 0.68734$, $\rho(S_{16}) \approx 0.74436$, $\rho(S_{32}) \approx 0.71680$, $\rho(S_{64}) \approx 0.71793$, converging toward the $L^2$ diagonal rate $1/\sqrt{2} \approx 0.70711$. Starting from the zonal vector $e_0$, $\|S_\ell^r e_0\|_{L^2}$ decays as $2^{-(r-2)/2}$ uniformly up to $\ell = 256$ (for $\ell = 256$: $\|S_{256}^r e_0\|_{L^2} = 0.501, 0.126, 0.0314, 0.00783, 0.00196$ at $r = 4, 8, 12, 16, 20$).

---

## 8. Scope and Remaining Obstructions to the Full Conjecture

Our results strongly support the affirmative conjecture $C - B_m = K^{-1/2 + o(1)}$ while isolating the two remaining mathematical obstructions to a complete proof at $\lambda = 1$:
1. **Sharp upper-bound exponent ($\gamma \to 1/2$, i.e. $\beta \to 1$).** Theorem 3 proves $d_{p, r} = O(2^{-\beta r})$ unconditionally with explicit $\beta > 1.473 \times 10^{-11}$, but reaching $\beta = 1 - o(1)$ requires proving that the true spectral decay $\|(S_\ell^r v)(1)\| \lesssim \ell^{o(1)} 2^{-r/2}$ holds uniformly up to $\ell \sim 2^{r/2}$ *and* exploiting $L^2$ cancellation across $\ell \le 2^{r/2}$ (since the triangle inequality over $\ell \le L$ with $2^{-r/2}$ alone gives at most $L^2 \cdot 2^{-r/2} \lesssim 1 \implies L \sim 2^{r/4} \implies d_{p,r} \lesssim 2^{-r/2}$).
2. **Pointwise Diophantine lower bound at $\lambda = 1$.** Theorem 4 proves $d_{p, r}(\lambda) \ge 2^{-(2 - 2\delta_0) r} r^{-4}$ for Lebesgue-almost-every $\lambda \in \Lambda_0$ (and $2^{-r - o(r)}$ for a.e. $\hat{u} \in S^2$). Extending any exponential lower bound $d_{p, r}(1) \ge 2^{-\alpha r}$ to the single explicit transcendental target $\hat{u}_0(1) = \lim_{k\to\infty} \hat{u}(V_{2^{-2k}}(0))$ requires ruling out Liouville-type super-exponential approximation of $\tan(2\theta_0(1))$ by the cyclotomic walk endpoints $M_r(2\pi j/2^r)^T e_3 \in \mathbb{Q}(\zeta_{2^r})^3$, an open problem in transcendence and Diophantine approximation.

---

## 9. Verification Summary and References

The standalone verifier `submission/verify.py` uses 200-bit outward-rounded `mpmath.iv` interval arithmetic (133-bit for the 11,001-point off-center sweep) with zero external data dependencies and passes all 7 verification suites plus 4 negative/falsification controls in $\approx 12\,$s on a clean isolated copy (`python3 -B -I verify.py`).

### References
1. X. Zhang and Z. Cui, *Brightest speckle under partial coherence* (`proof.md`, `verify.py`, `audit.py`), Physics Commons PC-90414 / Issue #3660, commit `ac2d35784815c223926e12310d623bf333b7f130` (`https://github.com/DelicateNorman/partial-coherence-speckles/tree/ac2d35784815c223926e12310d623bf333b7f130`).
2. B. Rodgers, *On the distribution of Rudin–Shapiro polynomials and lacunary walks on $\mathrm{SU}(2)$*, Adv. Math. **320** (2017), 993–1008; arXiv:1606.01637v3 (`https://arxiv.org/abs/1606.01637v3`).
3. S. Ravy, *Homometry in the light of coherent beams*, Acta Cryst. A **69** (2013), 543–548; arXiv:1303.3792v3 (`https://arxiv.org/abs/1303.3792v3`).
