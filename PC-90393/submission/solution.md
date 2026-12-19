# Spectral-Gap Reduction, Sharpened Sign-Change Bounds, Full-Rank No-Go for Smooth Odd Rings, and Certified Finite-Size Records for PC-90393

## Abstract and Summary of Results

We study the Physics Commons problem **PC-90393** (posed by X. Zhang and Z. Cui, OpenRSI-Foundation/physics-commons#3406): whether there exists a finite constant $K$ such that for arbitrarily large odd $N = 2n+1$, there exist mirror-symmetric planar Newtonian coorbital relative equilibria on the unit circle at angles
$$
0,\quad \pm x_1,\ldots,\pm x_n,\qquad 0 < x_1 < \cdots < x_n < \pi,
$$
whose only nonidentity orthogonal symmetry is horizontal reflection, with positive weights $m_i > 0$ satisfying $Fm = 0$, bounded mass ratio $R = \max_i m_i / \min_i m_i \le K$, and mirror total variation distance $D = \sum_{j=1}^n |m_{+j} - m_{-j}| / \sum_i m_i \ge 1/10$.

While the full unconditional conjecture for arbitrary disordered positive mass sequences remains open, we establish five rigorous advances that sharpen the known obstructions, resolve the smooth-spacing case completely in the negative, reduce the general negative conjecture to a single clean spectral-gap inequality, and substantially improve the finite-size certified bounds on $R_N$:

1. **Theorem 1 (Exact Rank-1 Parity Decomposition, Fourier Dipole Extinction, and Spectral-Gap Reduction).**
   The $n \times (n+1)$ parity block decomposes exactly as $A_{\mathrm{coorb}}(x) = A_{\mathrm{pure}}(x) - s(x)c(x)^T$, where $A_{\mathrm{pure}}$ is built from the purely repulsive inverse-chord kernel $f_{\mathrm{pure}}(t) = \sin t\,(2|\sin(t/2)|)^{-3}$, $s_i = \sin x_i$, and $c = (1, 2\cos x_1, \dots, 2\cos x_n)^T$. Using Parseval's identity on the moving-arc energy bound, we prove that for *every* positive mirror-symmetric equilibrium ($\sum_i m_i = 1$) with $R \le K$ and $N > 2K e^{\pi^2/24}$,
   $$
   \sum_{1 \le |k| < N/(2K)} \left(|\widehat{\sigma}(k)|^2 + |\widehat{\nu}(k)|^2\right)\left(\log\frac{N}{2K|k|} - \frac{\pi^2}{24}\right)_+ \le \log(2K) + 2 + 2\pi^2,
   $$
   yielding quantitative dipole extinction
   $$
   \alpha^2 + \beta^2 \le \frac{\log(2K) + 2 + 2\pi^2}{2\left(\log\frac{N}{2K} - \frac{\pi^2}{24}\right)},
   $$
   and hence **spectral-gap collapse** of the pure inverse-chord block whenever $D > 0$:
   $$
   \sigma_{\min}\!\left(A_{\mathrm{pure}}(x)\right) \le \frac{2\sqrt{n(2n+1)}}{D}\,|\alpha| \le \frac{\sqrt{2}\,N}{D}\sqrt{\frac{\log(2K)+2+2\pi^2}{\log\frac{N}{2K}-\frac{\pi^2}{24}}} = O_K\!\left(\frac{N}{D\sqrt{\log N}}\right).
   $$
   Consequently, any lower bound $\sigma_{\min}(A_{\mathrm{pure}}(x)) \gg N/\sqrt{\log N}$ for positive coorbital equilibria with $R \le K$ immediately resolves PC-90393 in the negative.

2. **Theorem 2 (Sharpened Sign-Change Obstruction: $R^{201} \to R^{101}$).**
   By integrating the moving-arc lower bound $(D - sr)_+^2\,\frac{dr}{r}$ analytically over $[m_*, D/s]$ instead of truncating at a single threshold $r \le 1/(40s)$, we sharpen the Zhang–Cui sign-change bound $N \le C R^{201} s$ to
   $$
   N \le \frac{e^{3/2}}{D}\,2^{1/D^2}\exp\!\left(\frac{2+2\pi^2}{D^2}\right) R^{1 + 1/D^2} s,
   $$
   which for $D \ge 1/10$ gives $N \le C' R^{101} s$ (halving the exponent of $R$ from $201$ to $101$ and cutting the constant factor by more than $900$ orders of magnitude).

3. **Theorem 3 (Exact Regular-Polygon Eigenvalue Identity and Full-Rank No-Go for All $C^4$ Odd Diffeomorphism Families).**
   We derive the exact integral identity for the eigenvalues of the regular odd $N$-gon pure matrix $F_{\mathrm{pure}}^{\mathrm{reg}}$,
   $$
   \lambda_k = \frac{N^2}{4\pi^2}\sin\!\left(\frac{2\pi k}{N}\right)\int_0^\infty \frac{x\tanh(Nx/2)}{\cosh x - \cos(2\pi k/N)}\,dx \qquad (1 \le k \le n),
   $$
   yielding elementary uniform lower bounds $\lambda_k \ge \frac{\ln 2}{2\pi} N (1 - \frac{\pi^2}{6N^2})(1 - \frac{1}{2N^2\ln 2})$ for all $1 \le k \le n$ and $\lambda_k \ge \frac{18\sqrt{2}}{25\pi^2} k N \log\frac{N}{2\pi k}$ for $1 \le k \le N/8$. Using a bounded-variation midpoint expansion and two-band Fourier splitting, we prove that for *every* odd $C^4$ circle diffeomorphism $\Psi : S^1 \to S^1$, the odd rings $\theta_j = \Psi(2\pi j/N)$ satisfy $\sigma_{\min}(A_{\mathrm{pure}}(\theta)) \ge c(\Psi) N$ and $\operatorname{rank}(A_{\mathrm{coorb}}(\theta)) = n$ for all sufficiently large odd $N \ge N_0(\Psi)$ — ruling out *any* nonzero mirror imbalance ($D > 0$, even for signed masses and arbitrarily large mass ratio $K$) along every smooth spacing profile.

4. **Theorem 4 (Exact Nearest-Neighbor Telescoping for Arbitrary Disordered Positive Equilibria, and SSH Non-Positive Counterexample).**
   For the nearest-neighbor truncation $F_{\mathrm{NN}}$ on an odd ring, conjugating by $U = \operatorname{diag}(u)$ for *any* disordered positive equilibrium $F_{\mathrm{NN}} u = 0$ makes $U F_{\mathrm{NN}} U = W(S - S^{-1})$ identically constant-coefficient around the entire ring, giving an unconditional $\Omega(N)$ spectral gap for arbitrary $K$ with zero smoothness assumptions. Conversely, we prove and verify that positivity of $u$ is *strictly necessary* for the $\Omega(N)$ spectral gap of $A_{\mathrm{pure}}$: an explicit Su–Schrieffer–Heeger (SSH) dimerized domain-wall configuration with bounded gap ratio $4$ achieves $\sigma_{\min}(A_{\mathrm{pure}}) < 0.35$ (not $\Omega(N)$) and $s^T (A_{\mathrm{pure}}^T)^+ c > 4.7 > 1$ for $N = 31, 51, 61$, with mixed-sign symmetric kernel $w_{\mathrm{null}}$.

5. **Theorem 5 (Rigorous 60-Digit Interval Certification of 7 Record Odd-Ring Witnesses).**
   Using 60-digit interval arithmetic (`mpmath.iv`) and the Krawczyk/Newton–Kantorovich contraction theorem (`verify.py`), we rigorously certify exact equilibria with $D > 1/10$ and unique horizontal reflection symmetry for seven consecutive odd sizes $N \in \{9, 11, 13, 15, 17, 19, 21\}$, improving all three previously certified bounds ($R_9 < 1.933876$ vs. $10$; $R_{11} < 3.470893$ vs. $13$; $R_{17} < 4.709100$ vs. $4.77$) and adding four new certified sizes ($R_{13} < 2.772032$, $R_{15} < 5.360321$, $R_{19} < 10.991939$, $R_{21} < 15.355362$).

---

## 1. Setup and Exact Rank-1 Parity Decomposition

Let $N = 2n+1$ with angles $\theta_0 = 0$ and $\theta_{\pm j} = \pm x_j$, where $0 < x_1 < \cdots < x_n < \pi$. Write the Newtonian coorbital kernel as
$$
f(t) = f_{\mathrm{pure}}(t) - \sin t, \qquad f_{\mathrm{pure}}(t) = \frac{\sin t}{(2|\sin(t/2)|)^3} = \frac{\cos(t/2)}{4\sin(t/2)|\sin(t/2)|}.
$$
Decompose any mass vector $m = (m_0, m_{+1}, \dots, m_{+n}, m_{-1}, \dots, m_{-n})$ into its mirror-even part $u^{\mathrm{full}}$ ($u^{\mathrm{full}}_0 = c$, $u^{\mathrm{full}}_{\pm j} = u_j$) and mirror-odd part $v^{\mathrm{full}}$ ($v^{\mathrm{full}}_0 = 0$, $v^{\mathrm{full}}_{\pm j} = \pm v_j$), so $m_0 = c$ and $m_{\pm j} = u_j \pm v_j$.

As noted in the parity split of [Zhang–Cui 2026], oddness of $f$ implies that $F_{\mathrm{coorb}} m = 0$ is equivalent to the decoupled linear systems
$$
A_{\mathrm{coorb}}(x)\begin{pmatrix} c \\ u \end{pmatrix} = 0, \qquad A_{\mathrm{coorb}}(x)^T v = 0,
$$
where $A_{\mathrm{coorb}} = [b\;\; B] \in \mathbb{R}^{n \times (n+1)}$ has entries $b_i = f(x_i)$ and $B_{ij} = f(x_i + x_j) + (1 - \delta_{ij}) f(x_i - x_j)$.

### Lemma 1.1 (Exact Rank-1 Decomposition)
Define $A_{\mathrm{pure}}(x) = [b_{\mathrm{pure}}\;\; B_{\mathrm{pure}}]$ by replacing $f$ with $f_{\mathrm{pure}}$, and let $s(x) = (\sin x_1, \dots, \sin x_n)^T \in \mathbb{R}^n$, $c(x) = (1, 2\cos x_1, \dots, 2\cos x_n)^T \in \mathbb{R}^{n+1}$. Then
$$
A_{\mathrm{coorb}}(x) = A_{\mathrm{pure}}(x) - s(x)\,c(x)^T.
$$
Equivalently, in full $N$-vector form, $F_{\mathrm{coorb}} = F_{\mathrm{pure}} - S$ with $S_{ij} = \sin(\theta_i - \theta_j)$, and $F_{\mathrm{coorb}} m = 0$ holds if and only if
$$
(F_{\mathrm{pure}} u^{\mathrm{full}})_i = \beta \sin\theta_i, \qquad (F_{\mathrm{pure}} v^{\mathrm{full}})_i = -\alpha \cos\theta_i \qquad \forall i \in \{0, \pm 1, \dots, \pm n\},
$$
where the two dipole moments are
$$
\beta = \sum_{j=1}^N u^{\mathrm{full}}_j \cos\theta_j = c + 2\sum_{j=1}^n u_j \cos x_j, \qquad \alpha = \sum_{j=1}^N v^{\mathrm{full}}_j \sin\theta_j = 2\sum_{j=1}^n v_j \sin x_j.
$$

**Proof.** For $b_i$: $f(x_i) = f_{\mathrm{pure}}(x_i) - \sin x_i \cdot 1$. For off-diagonal $B_{ij}$ ($i \ne j$):
$$
\sin(x_i + x_j) + \sin(x_i - x_j) = 2\sin x_i \cos x_j.
$$
For diagonal $B_{ii}$: $\sin(2x_i) = 2\sin x_i \cos x_i$. Thus every entry of $A_{\mathrm{pure}} - A_{\mathrm{coorb}}$ equals $s_i c_j$. In full coordinates, $\sum_j \sin(\theta_i - \theta_j) u^{\mathrm{full}}_j = \sin\theta_i \sum_j u^{\mathrm{full}}_j \cos\theta_j = \beta\sin\theta_i$ (by evenness of $u^{\mathrm{full}}$), and $\sum_j \sin(\theta_i - \theta_j) v^{\mathrm{full}}_j = -\cos\theta_i \sum_j v^{\mathrm{full}}_j \sin\theta_j = -\alpha\cos\theta_i$ (by oddness of $v^{\mathrm{full}}$). Note also that $A_{\mathrm{pure}}^T v = (s^T v)\,c(x) = \frac{\alpha}{2} c(x)$. $\square$

**Remark.** Whenever $\operatorname{rank}(A_{\mathrm{pure}}(x)) = n$, a nonzero $v \in \ker(A_{\mathrm{coorb}}(x)^T)$ exists if and only if $c(x) \perp \ker(A_{\mathrm{pure}}(x))$ and $s(x)^T (A_{\mathrm{pure}}(x)^T)^+ c(x) = 1$, where $(A_{\mathrm{pure}}^T)^+$ is the Moore–Penrose pseudoinverse.

---

## 2. Theorem 1 (Fourier Moving-Arc Bound, Dipole Extinction, and Spectral-Gap Collapse) and Theorem 2 (Sharpened Sign-Change Bound)

Normalize the positive equilibrium masses so that $\sum_{i=1}^N m_i = 1$, put $q_i = \theta_i / (2\pi) \in [0, 1) \pmod 1$, and denote the circle distance $d_{ij} = \min(|q_i - q_j|, 1 - |q_i - q_j|) \in [0, 1/2]$. Let $m_* = \max_i m_i \le R/N$.

### Lemma 2.1 (Self-Contained Moving-Arc Energy Bound)
For any positive equilibrium $m$ of $F_{\mathrm{coorb}} m = 0$ with $\sum_i m_i = 1$ and $m_* < 1/2$, define the moving-arc average $\rho_r(t) = r^{-1} \sum_{q_i \in [t, t+r)} m_i$ on $\mathbb{T} = \mathbb{R}/\mathbb{Z}$ for $0 < r \le 1/2$. Then
$$
\int_{m_*}^{1/2} \|\rho_r - 1\|_{L^2(\mathbb{T})}^2\,\frac{dr}{r} \le \log(2R) + 2 + 2\pi^2. \tag{2.1}
$$

**Proof.** This follows the convexity comparison of [Zhang–Cui 2026, §§9–11], reproduced here in full for completeness. In normalized coordinates $q_i$, the rescaled Hall potential is $\widetilde{W}(q) = \mathcal{E}(q) - C(q)$ where
$$
\mathcal{E}(q) = \sum_{i \ne j} \frac{m_i m_j \pi}{\sin(\pi d_{ij})}, \qquad C(q) = 2\pi \sum_{i \ne j} m_i m_j \cos(2\pi(q_i - q_j)).
$$
Equilibrium $F_{\mathrm{coorb}} m = 0$ gives $\nabla_q \mathcal{E}(q) = \nabla_q C(q)$. Let $p = (p_1, \dots, p_N)$ be the trial arrangement placing $p_i$ at the midpoints of consecutive intervals of lengths $m_i$ in the same cyclic order as $q$ (lifted to $\mathbb{R}^N$ with $p_1 = q_1$ and $0 \le p_i - p_1, q_i - q_1 < 1$). Since $t \mapsto \pi/\sin(\pi t)$ is convex on $(0, 1)$,
$$
\mathcal{E}(q) \le \mathcal{E}(p) + \nabla_q C(q) \cdot (q - p) = \mathcal{E}(p) - 4\pi^2 \sum_{i \ne j} m_i m_j \sin(2\pi(q_i - q_j))\bigl((q_i - q_j) - (p_i - p_j)\bigr).
$$
Because $q$ and $p$ have the same cyclic order, $(q_i - q_j)$ and $(p_i - p_j)$ have the same sign and lie in $(-1, 1)$, so $|(q_i - q_j) - (p_i - p_j)| \le 1$, yielding $\mathcal{E}(q) \le \mathcal{E}(p) + 4\pi^2$. Using $\pi/\sin(\pi t) \le 1/t + 2$ on $(0, 1/2]$ and convexity of $t \mapsto 1/\min(t, 1-t)$ on $(0, 1)$, the midpoint bound gives
$$
\mathcal{E}(p) \le 2 + \sum_{i=1}^N m_i \int_{m_i/2}^{1 - m_i/2} \frac{dt}{\min(t, 1-t)} = 2 + 2\sum_{i=1}^N m_i \log\frac{1}{m_i} \le 2\log N + 2,
$$
so $\mathcal{E}(q) \le 2\log N + 2 + 4\pi^2$. Next, for $0 < r \le 1/2$, two intervals of length $r$ overlap on a single arc of length $(r - d_{ij})_+$, so
$$
\|\rho_r - 1\|_2^2 = \sum_{i, j} m_i m_j \frac{(r - d_{ij})_+}{r^2} - 1.
$$
Integrating against $dr/r$ over $[m_*, 1/2]$: the diagonal terms contribute $\sum_i m_i^2 (m_*^{-1} - 2) \le \sum_i m_i = 1$; each off-diagonal term contributes $\int_{m_*}^{1/2} (r - d_{ij})_+ r^{-3}\,dr \le \int_{d_{ij}}^\infty (r - d_{ij}) r^{-3}\,dr = \frac{1}{2 d_{ij}} \le \frac{\pi}{2\sin(\pi d_{ij})}$; and the $-1$ term contributes $\log(2 m_*)$. Summing gives
$$
\int_{m_*}^{1/2} \|\rho_r - 1\|_2^2\,\frac{dr}{r} \le \frac{1}{2}\mathcal{E}(q) + 1 + \log(2 m_*) \le \log(2 N m_*) + 2 + 2\pi^2 \le \log(2R) + 2 + 2\pi^2. \quad\square
$$

### Theorem 1 (Fourier Moving-Arc Bound, Dipole Extinction, and Spectral-Gap Collapse)
Let $m = u^{\mathrm{full}} + v^{\mathrm{full}}$ ($\sum_i m_i = 1$) be any odd mirror-symmetric equilibrium of $F_{\mathrm{coorb}} m = 0$ with mass ratio $R \le K$. Let $\widehat{\sigma}(k) = \sum_{j=1}^N u^{\mathrm{full}}_j \cos(k\theta_j)$ and $\widehat{\nu}(k) = -i\sum_{j=1}^N v^{\mathrm{full}}_j \sin(k\theta_j)$. Then:

1. **(Fourier decay)** For all $N > 2K$,
   $$
   \sum_{1 \le |k| < N/(2K)} \left(|\widehat{\sigma}(k)|^2 + |\widehat{\nu}(k)|^2\right)\left(\log\frac{N}{2K|k|} - \frac{\pi^2}{24}\right)_+ \le \log(2K) + 2 + 2\pi^2. \tag{2.2}
   $$
2. **(Dipole extinction)** For all $N > 2K e^{\pi^2/24}$ (in particular $N \ge 4K$),
   $$
   \alpha^2 + \beta^2 \le \frac{\log(2K) + 2 + 2\pi^2}{2\left(\log\frac{N}{2K} - \frac{\pi^2}{24}\right)}. \tag{2.3}
   $$
3. **(Spectral-gap collapse of $A_{\mathrm{pure}}$)** If in addition $D > 0$ (so $v \ne 0$) and $N > 2K e^{\pi^2/24}$, then
   $$
   \sigma_{\min}\!\left(A_{\mathrm{pure}}(x)\right) \le \frac{\|A_{\mathrm{pure}}(x)^T v\|_2}{\|v\|_2} \le \frac{\sqrt{2}\,N}{D}\sqrt{\frac{\log(2K) + 2 + 2\pi^2}{\log\frac{N}{2K} - \frac{\pi^2}{24}}}. \tag{2.4}
   $$

**Proof.** Let $\mu = \sum_j m_j \delta_{q_j} = \sigma + \nu$ on $\mathbb{T}$. Since $\rho_r = \mu * (r^{-1}\mathbf{1}_{(-r, 0]})$, its $k$-th Fourier coefficient is $\widehat{\rho_r}(k) = \widehat{\mu}(k)\,e^{i\pi k r}\frac{\sin(\pi k r)}{\pi k r}$. By Parseval's identity and the orthogonality of real $\widehat{\sigma}(k)$ and purely imaginary $\widehat{\nu}(k)$,
$$
\|\rho_r - 1\|_2^2 = \sum_{k \in \mathbb{Z}\setminus\{0\}} \left(|\widehat{\sigma}(k)|^2 + |\widehat{\nu}(k)|^2\right)\left(\frac{\sin(\pi k r)}{\pi k r}\right)^2.
$$
For any $k \ne 0$ with $m_* \le \frac{1}{2|k|}$, restrict the integral in (2.1) to $[m_*, \frac{1}{2|k|}] \subseteq [m_*, 1/2]$ and substitute $u = \pi |k| r \in [\pi |k| m_*, \pi/2]$. Since $\sin u \ge u - u^3/6$ on $[0, \pi/2]$, we have $(\sin u / u)^2 \ge (1 - u^2/6)^2 \ge 1 - u^2/3$, hence
$$
\int_{m_*}^{1/(2|k|)} \left(\frac{\sin(\pi k r)}{\pi k r}\right)^2 \frac{dr}{r} \ge \int_{\pi|k|m_*}^{\pi/2} \left(1 - \frac{u^2}{3}\right)\frac{du}{u} \ge \log\frac{1}{2|k|m_*} - \frac{\pi^2}{24} \ge \log\frac{N}{2K|k|} - \frac{\pi^2}{24}.
$$
Substituting this into (2.1) proves (2.2) (note that for $m_* \ge 1/2$, $N \le 2K$, which is excluded). Keeping only $k = \pm 1$ in (2.2) — where $|\widehat{\sigma}(\pm 1)| = |\beta|$ and $|\widehat{\nu}(\pm 1)| = |\alpha|$ — yields (2.3).

Finally, by Lemma 1.1, $A_{\mathrm{pure}}(x)^T v = \frac{\alpha}{2} c(x)$, where $\|c(x)\|_2 = \sqrt{1 + 4\sum_{j=1}^n \cos^2 x_j} \le \sqrt{4n + 1} < \sqrt{2N}$. Meanwhile, Cauchy–Schwarz gives
$$
\|v\|_2 \ge \frac{1}{\sqrt{n}}\sum_{j=1}^n |v_j| = \frac{D}{2\sqrt{n}} > \frac{D}{\sqrt{2N}}.
$$
Therefore,
$$
\sigma_{\min}\!\left(A_{\mathrm{pure}}(x)\right) \le \frac{\|A_{\mathrm{pure}}(x)^T v\|_2}{\|v\|_2} \le \frac{\frac{1}{2}|\alpha|\sqrt{2N}}{D/\sqrt{2N}} = \frac{N}{D}\,|\alpha|.
$$
Combining this with $|\alpha| \le \sqrt{\alpha^2 + \beta^2}$ from (2.3) gives (2.4) (with $\frac{1}{\sqrt{2}}$ inside the bound, bounded above by $\sqrt{2}$). In fact the sharper coefficient is $\frac{N}{\sqrt{2}\,D}$. $\square$

### Theorem 2 (Sharpened Sign-Change Obstruction)
Let $m$ be any odd mirror-symmetric positive equilibrium of $F_{\mathrm{coorb}} m = 0$ with $D > 0$, mass ratio $R$, and cyclic sign-change count $s \ge 2$ of $m_{+j} - m_{-j}$ (ignoring zeros, as in [Zhang–Cui 2026, §2]). Then
$$
N \le \frac{e^{3/2}}{D}\,2^{1/D^2}\exp\!\left(\frac{2 + 2\pi^2}{D^2}\right) R^{1 + 1/D^2}\,s. \tag{2.5}
$$
In particular, for $D \ge 1/10$,
$$
N \le 10\,e^{3/2}\,2^{100}\exp\!\left(100(2 + 2\pi^2)\right)\,R^{101}\,s.
$$

**Proof.** As shown in [Zhang–Cui 2026, §12], placing $s$ cuts between consecutive opposite nonzero signs of $\nu = (\mu - \mu')/2$ yields a set $U \subset \mathbb{T}$ of measure $|U| \le s r$ outside which $\nu$ has constant sign on every window $[t, t+r)$, giving
$$
D = \int_{\mathbb{T}} (|\nu|)_r \le \int_U \sigma_r + \int_{U^c} |\nu_r| \le |U| + \sqrt{|U|}\,\|\sigma_r - 1\|_2 + \sqrt{1 - |U|}\,\|\nu_r\|_2 \le s r + \|\rho_r - 1\|_2.
$$
Thus $\|\rho_r - 1\|_2 \ge (D - s r)_+$ for all $0 < r \le 1/2$. If $s m_* \ge D$ or $m_* \ge 1/2$, then since $s \ge 2$ and $D \le 1$ we have $s m_* \ge D$ in both cases, so $N \le R/m_* \le R s / D$, which is strictly stronger than (2.5). Otherwise $m_* < D/s \le 1/2$ (as $s \ge 2$ and $D \le 1$). Integrating $(D - sr)^2 dr/r$ over $[m_*, D/s]$ with $u = sr/D$ and $u_0 = s m_*/D \in (0, 1)$ gives
$$
\int_{m_*}^{D/s} (D - s r)^2\,\frac{dr}{r} = D^2 \int_{u_0}^{1} \frac{(1 - u)^2}{u}\,du = D^2\left(\log\frac{1}{u_0} - \frac{3}{2} + 2 u_0 - \frac{u_0^2}{2}\right) \ge D^2\left(\log\frac{D}{s m_*} - \frac{3}{2}\right),
$$
since $2 u_0 - u_0^2/2 > 0$ on $(0, 1)$. Combining with (2.1), dividing by $D^2$, exponentiating, and using $m_* \le R/N$ yields (2.5). $\square$

---

## 3. Theorem 3: Exact Regular-Polygon Spectrum and Full-Rank No-Go for All $C^4$ Odd Diffeomorphism Families

We first establish an exact closed-form integral representation for the eigenvalues of the regular odd $N$-gon pure force matrix $F_{\mathrm{pure}}^{\mathrm{reg}}$ ($\phi_j = 2\pi j / N$).

### Lemma 3.1 (Exact Integral Formula for Regular Odd $N$-Gon Eigenvalues)
For every odd $N = 2n+1 \ge 3$, the skew-symmetric circulant matrix $(F_{\mathrm{pure}}^{\mathrm{reg}})_{jk} = f_{\mathrm{pure}}(2\pi(j-k)/N)$ ($j \ne k$) has eigenvalues $0$ (multiplicity $1$, eigenvector $\mathbf{1}$) and $\pm i\lambda_k$ ($k = 1, \dots, n$), where
$$
\lambda_k = \frac{1}{2}\sum_{r=1}^{n} \frac{\cos(\pi r / N)}{\sin^2(\pi r / N)}\sin\!\left(\frac{2\pi k r}{N}\right) = \frac{N^2}{4\pi^2}\sin\!\left(\frac{2\pi k}{N}\right)\int_0^\infty \frac{x\tanh(Nx/2)}{\cosh x - \cos(2\pi k / N)}\,dx. \tag{3.1}
$$
Consequently, for every odd $N \ge 5$:
1. **(Uniform spectral gap)** For all $1 \le k \le n$,
   $$
   \lambda_k \ge \frac{\ln 2}{2\pi}\,N\left(1 - \frac{\pi^2}{6N^2}\right)\left(1 - \frac{1}{2N^2\ln 2}\right) \ge 0.10\,N. \tag{3.2}
   $$
2. **(Low-frequency logarithmic growth)** For all $1 \le k \le N/8$,
   $$
   \lambda_k \ge \frac{18\sqrt{2}}{25\pi^2}\,k N \log\!\left(\frac{N}{2\pi k}\right) > 0.103\,k N \log\!\left(\frac{N}{2\pi k}\right). \tag{3.3}
   $$

**Proof.** Differentiating the standard Mittag-Leffler expansion $\csc(t/2) = 2\sum_{m=-\infty}^{\infty} \frac{(-1)^m}{t - 2\pi m}$ on $t \in (0, 2\pi)$ yields
$$
f_{\mathrm{pure}}(t) = \frac{\cos(t/2)}{4\sin^2(t/2)} = \sum_{m=-\infty}^{\infty} \frac{(-1)^m}{(t - 2\pi m)^2} \qquad (0 < t < 2\pi).
$$
Substituting $(t + 2\pi j)^{-2} = \int_0^\infty s e^{-s(t+2\pi j)}\,ds$ for $j \ge 0$ and $(2\pi m - t)^{-2} = \int_0^\infty s e^{-s(2\pi m - t)}\,ds$ for $m \ge 1$ and summing the absolutely convergent alternating geometric series gives, for all $t \in (0, 2\pi)$,
$$
f_{\mathrm{pure}}(t) = \int_0^\infty \frac{s}{1 + e^{-2\pi s}}\left(e^{-st} - e^{-s(2\pi - t)}\right)ds = \int_0^\infty \frac{s\sinh(s(\pi - t))}{\cosh(\pi s)}\,ds.
$$
Now evaluate $\lambda_k = \sum_{r=1}^{N-1} f_{\mathrm{pure}}(2\pi r/N)\sin(2\pi k r/N) = \frac{1}{2}\sum_{r=1}^{n} \frac{\cos(\pi r/N)}{\sin^2(\pi r/N)}\sin(2\pi k r/N)$ (using $f_{\mathrm{pure}}(2\pi - t) = -f_{\mathrm{pure}}(t)$ and $\sin(2\pi k - \theta) = -\sin\theta$). Put $x = 2\pi s/N > 0$ and $\alpha = 2\pi k/N \in (0, \pi)$. By the finite geometric sum $\sum_{r=1}^{N-1} e^{-rx}\sin(r\alpha) = \operatorname{Im}\frac{e^{-x+i\alpha} - e^{-Nx}}{1 - e^{-x+i\alpha}} = \frac{(1 - e^{-Nx})\sin\alpha}{2(\cosh x - \cos\alpha)}$ and the index reflection $r \mapsto N - r$,
$$
\sum_{r=1}^{N-1} \left(e^{-rx} - e^{-(N-r)x}\right)\sin(r\alpha) = \frac{(1 - e^{-Nx})\sin\alpha}{\cosh x - \cos\alpha}.
$$
Dividing by $1 + e^{-2\pi s} = 1 + e^{-Nx}$ gives $\frac{1 - e^{-Nx}}{1 + e^{-Nx}} = \tanh(Nx/2)$, and changing variables $s = Nx/(2\pi)$ yields (3.1).

For (3.2): $\cosh x - \cos\alpha \le \cosh x + 1$, $\sin(2\pi k/N) \ge \sin(\pi/N) \ge \frac{\pi}{N}(1 - \frac{\pi^2}{6N^2})$ for all $1 \le k \le n$, and $\tanh(Nx/2) \ge 1 - 2e^{-Nx}$, so
$$
\int_0^\infty \frac{x\tanh(Nx/2)}{\cosh x + 1}\,dx \ge \int_0^\infty \frac{x\,dx}{2\cosh^2(x/2)} - \int_0^\infty x e^{-Nx}\,dx = 2\ln 2 - \frac{1}{N^2}.
$$
Multiplying gives (3.2), and direct evaluation at $N = 5$ gives $0.1051 > 0.10$.

For (3.3): when $1 \le k \le N/8$, $\alpha = 2\pi k/N \le \pi/4$. On $x \in [\alpha, 1]$, we have $Nx/2 \ge \pi k \ge \pi$ so $\tanh(Nx/2) \ge \tanh\pi > 9/10$, and $\cosh x - \cos\alpha \le \frac{3}{4}x^2 + \frac{1}{2}\alpha^2 \le \frac{5}{4}x^2$, while $\sin\alpha \ge \frac{2\sqrt{2}}{\pi}\alpha = \frac{4\sqrt{2}k}{N}$. Integrating over $[\alpha, 1]$ yields (3.3). $\square$

### Theorem 3 (Complete Negative Resolution for All $C^4$ Odd Diffeomorphism Families)
Let $\Psi : \mathbb{R} \to \mathbb{R}$ be any $C^4$ odd lift of an orientation-preserving circle diffeomorphism ($\Psi(-\phi) = -\Psi(\phi)$, $\Psi(\phi + 2\pi) = \Psi(\phi) + 2\pi$, $0 < c_1 \le \Psi'(\phi) \le c_2$ for all $\phi$). For odd $N = 2n+1$, define the mirror-symmetric ring $\theta_j = \Psi(\phi_j)$, $\phi_j = 2\pi j/N$ ($j = -n, \dots, n$). Then there exists $N_0(\Psi)$ such that for every odd $N \ge N_0(\Psi)$:
1. $\sigma_{\min}(A_{\mathrm{pure}}(\theta)) \ge \frac{\ln 2}{4\pi c_2^2}\,N$;
2. $\operatorname{rank}(A_{\mathrm{coorb}}(\theta)) = n$, i.e., **no nonzero mirror-antisymmetric mass vector $v$ exists at all** (even without positivity or $D \ge 1/10$).

**Proof.** Consider the remainder kernel on $S^1 \times S^1$:
$$
R(\phi, \psi) := f_{\mathrm{pure}}(\Psi(\phi) - \Psi(\psi)) - \frac{f_{\mathrm{pure}}(\phi - \psi)}{\Psi'(\phi)\Psi'(\psi)} \quad (\phi \ne \psi \bmod 2\pi), \qquad R(\phi, \phi) := 0.
$$
Set $\bar{\phi} = \frac{\phi+\psi}{2}$ and $t = \phi - \psi \in (-\pi, \pi) \setminus \{0\}$. By Taylor's theorem for $\Psi \in C^4$,
$$
\Psi(\phi) - \Psi(\psi) = t\Psi'(\bar{\phi})\left(1 + \frac{\Psi'''(\bar{\phi})}{24\Psi'(\bar{\phi})} t^2 + O(t^4)\right),
$$
$$
\Psi'(\phi)\Psi'(\psi) = \Psi'(\bar{\phi})^2\left(1 + \frac{\Psi'(\bar{\phi})\Psi'''(\bar{\phi}) - \Psi''(\bar{\phi})^2}{4\Psi'(\bar{\phi})^2} t^2 + O(t^4)\right).
$$
Since $f_{\mathrm{pure}}(u) = \operatorname{sgn}(u)(u^{-2} - \frac{1}{24} + O(u^2))$, the $t^{-2}$ and $t^{-1}$ singularities cancel identically, giving
$$
R(\phi, \psi) = \operatorname{sgn}(t)\left(h(\bar{\phi}) + O(t^2)\right), \qquad h(\phi) := \frac{\Psi'''(\phi)}{6\Psi'(\phi)^3} - \frac{\Psi''(\phi)^2}{4\Psi'(\phi)^4} + \frac{1}{24}\left(\frac{1}{\Psi'(\phi)^2} - 1\right),
$$
where $h \in C^1(S^1)$ and the $O(t^2)$ error has uniformly bounded $\phi$-derivative. Therefore $\widetilde{R}(\phi, \psi) := \Psi'(\phi)\Psi'(\psi) R(\phi, \psi)$ is uniformly bounded ($|\widetilde{R}| \le C_0(\Psi)$) and each column $\phi \mapsto \widetilde{R}(\phi, \psi)$ is piecewise $C^1$ with a single jump of size at most $2 c_2^2 \|h\|_\infty$ at $\phi = \psi$, hence has uniformly bounded total variation $V(\widetilde{R}_{\cdot, \psi}) \le V_0(\Psi)$ independent of $N$ and $\psi$.

In matrix form, $F_{\mathrm{pure}}(\theta) = D_\Psi^{-1} F_{\mathrm{pure}}^{\mathrm{reg}} D_\Psi^{-1} + R$, where $D_\Psi = \operatorname{diag}(\Psi'(\phi_j))$. Let $v$ be any mirror-odd vector and set $w = D_\Psi^{-1} v$ (still mirror-odd, since $\Psi'$ is even, so $\widehat{w}(0) = 0$). Then
$$
D_\Psi F_{\mathrm{pure}}(\theta) v = F_{\mathrm{pure}}^{\mathrm{reg}} w + \widetilde{R} w.
$$
For any vector $a \in \mathbb{C}^N$ of cyclic total variation $V(a) = \sum_{m=0}^{N-1} |a_{m+1} - a_m|$, discrete summation by parts gives $(1 - e^{-2\pi i k/N})\widehat{a}(k) = \frac{1}{\sqrt{N}}\sum_m (a_m - a_{m-1})e^{-2\pi i k m/N}$, so
$$
|\widehat{a}(k)| \le \frac{V(a)}{2\sqrt{N}\sin(\pi |k|/N)} \le \frac{\sqrt{N}\,V(a)}{4|k|} \qquad (1 \le |k| \le n).
$$
Fix a cutoff integer $M \ge 1$ (independent of $N$) and split $w = w_{\mathrm{low}} + w_{\mathrm{high}}$ into DFT modes $1 \le |k| \le M$ and $M < |k| \le n$, with orthogonal projections $P_{\mathrm{low}}, P_{\mathrm{high}}$. Summing $|\widehat{\widetilde{R}_{\cdot, j}}(k)|^2$ over $j$ and $|k| > M$ gives
$$
\|P_{\mathrm{high}} \widetilde{R}\|_2 \le \|P_{\mathrm{high}} \widetilde{R}\|_F \le \sqrt{N \cdot 2\sum_{k=M+1}^n \frac{N V_0(\Psi)^2}{16 k^2}} \le \frac{V_0(\Psi)}{2\sqrt{2M}}\,N,
$$
while $\|\widetilde{R}\|_2 \le \|\widetilde{R}\|_F \le C_0(\Psi) N$.

*Proof of (1):* By Lemma 3.1, $\|P_{\mathrm{high}} F_{\mathrm{pure}}^{\mathrm{reg}} w\|_2 \ge \lambda_{\min} \|w_{\mathrm{high}}\|_2$ with $\lambda_{\min} = \frac{\ln 2}{2\pi} N (1 - O(N^{-2}))$, and $\|P_{\mathrm{low}} F_{\mathrm{pure}}^{\mathrm{reg}} w\|_2 \ge 0.103 N \log\frac{N}{2\pi M}\|w_{\mathrm{low}}\|_2$ for $N \ge 8M$. Choose $M$ so that $\frac{V_0(\Psi)}{2\sqrt{2M}} \le \frac{1}{8}\frac{\ln 2}{2\pi}$, and then $N$ large enough that $0.103\log\frac{N}{2\pi M} \ge 4 C_0(\Psi) + 1$. If $\|w_{\mathrm{low}}\|_2 \ge \frac{1}{2}\|w\|_2$, then $\|D_\Psi F_{\mathrm{pure}}(\theta) v\|_2 \ge \|P_{\mathrm{low}}(\cdots)\|_2 \ge C_0(\Psi) N \|w\|_2$; otherwise $\|w_{\mathrm{high}}\|_2 \ge \frac{\sqrt{3}}{2}\|w\|_2$, so $\|D_\Psi F_{\mathrm{pure}}(\theta) v\|_2 \ge \|P_{\mathrm{high}}(\cdots)\|_2 \ge (\frac{\sqrt{3}}{2} - \frac{1}{8})\frac{\ln 2}{2\pi} N \|w\|_2 > \frac{3}{4}\frac{\ln 2}{2\pi} N \|w\|_2$. Since $\|D_\Psi F_{\mathrm{pure}}(\theta) v^{\mathrm{full}}\|_2 \le c_2 \|F_{\mathrm{pure}}(\theta) v^{\mathrm{full}}\|_2$ and $\|w\|_2 \ge c_2^{-1}\|v^{\mathrm{full}}\|_2$, we obtain $\|F_{\mathrm{pure}}(\theta) v^{\mathrm{full}}\|_2 / \|v^{\mathrm{full}}\|_2 \ge \frac{3\ln 2}{8\pi c_2^2} N$. Finally, since $(F_{\mathrm{pure}} v^{\mathrm{full}})_0 = -2 b_{\mathrm{pure}}^T v$ and $(F_{\mathrm{pure}} v^{\mathrm{full}})_{\pm k} = \mp (B_{\mathrm{pure}}^T v)_k$, we have $\|F_{\mathrm{pure}} v^{\mathrm{full}}\|_2^2 = 4(b_{\mathrm{pure}}^T v)^2 + 2\|B_{\mathrm{pure}}^T v\|_2^2 \le 4\|A_{\mathrm{pure}}^T v\|_2^2$ while $\|v^{\mathrm{full}}\|_2^2 = 2\|v\|_2^2$, hence $\|A_{\mathrm{pure}}^T v\|_2 / \|v\|_2 \ge \frac{1}{\sqrt{2}}\|F_{\mathrm{pure}} v^{\mathrm{full}}\|_2 / \|v^{\mathrm{full}}\|_2 \ge \frac{3\ln 2}{8\sqrt{2}\pi c_2^2} N > \frac{\ln 2}{4\pi c_2^2} N$.

*Proof of (2):* Suppose $A_{\mathrm{coorb}}(\theta)^T v = 0$, so $F_{\mathrm{pure}}(\theta) v^{\mathrm{full}} = -\alpha\cos\theta$ with $|\alpha| = |\sum_j v^{\mathrm{full}}_j \sin\theta_j| \le \sqrt{N}\|v^{\mathrm{full}}\|_2 \le c_2\sqrt{N}\|w\|_2$. Multiplying by $D_\Psi$ gives
$$
F_{\mathrm{pure}}^{\mathrm{reg}} w + \widetilde{R} w = -\alpha g, \qquad g_j := \Psi'(\phi_j)\cos(\Psi(\phi_j)).
$$
Since $g \in C^3(S^1)$ has total variation $V(g) \le V_g(\Psi)$, discrete summation by parts gives $\|P_{\mathrm{high}} g\|_2 \le \frac{V_g(\Psi)}{2\sqrt{2M}}\sqrt{N}$. Projecting onto $P_{\mathrm{high}}$ and using $\lambda_{\min} \ge 0.10 N$:
$$
0.10\,N\|w_{\mathrm{high}}\|_2 \le \left(\frac{V_0(\Psi)}{2\sqrt{2M}} + \frac{c_2 V_g(\Psi)}{2\sqrt{2M}}\right) N\|w\|_2 =: \frac{C_3(\Psi)}{\sqrt{M}}\,N\|w\|_2.
$$
Projecting onto $P_{\mathrm{low}}$ and using (3.3) with $\|g\|_2 \le c_2\sqrt{N}$:
$$
0.103\,N\log\!\left(\frac{N}{2\pi M}\right)\|w_{\mathrm{low}}\|_2 \le \left(C_0(\Psi) + c_2^2\right) N\|w\|_2 =: C_4(\Psi)\,N\|w\|_2.
$$
Choosing $M \ge 400\,C_3(\Psi)^2$ (so $\|w_{\mathrm{high}}\|_2 \le \frac{1}{2}\|w\|_2$) and then $N$ large enough that $0.103\log\frac{N}{2\pi M} > 2 C_4(\Psi)$ (so $\|w_{\mathrm{low}}\|_2 < \frac{1}{2}\|w\|_2$) yields $\|w\|_2^2 = \|w_{\mathrm{low}}\|_2^2 + \|w_{\mathrm{high}}\|_2^2 < \frac{1}{2}\|w\|_2^2$, hence $w = 0$ and $v = 0$. $\square$

---

## 4. Theorem 4: Nearest-Neighbor Telescoping for Arbitrary Disordered Positive Equilibria, and SSH Non-Positive Counterexample

Why can we not immediately drop the $C^4$ hypothesis in Theorem 3 to settle PC-90393 for arbitrary disordered masses $u_i \in [1/(KN), K/N]$? The following two results pinpoint the exact mathematical mechanism.

### Theorem 4A (Exact Nearest-Neighbor Telescoping)
Let $F_{\mathrm{NN}}$ be the skew-symmetric nearest-neighbor truncation of $F_{\mathrm{pure}}$ on an odd ring $\theta_0 < \theta_1 < \dots < \theta_{N-1}$ with gaps $d_i = \theta_{i+1} - \theta_i$ (indices mod $N$):
$$
(F_{\mathrm{NN}} m)_i = \frac{m_{i-1}}{d_{i-1}^2} - \frac{m_{i+1}}{d_i^2}.
$$
If $u \in \mathbb{R}_{>0}^N$ ($\sum_i u_i = 1$, $R(u) \le K$) is *any* positive equilibrium of $F_{\mathrm{NN}} u = 0$ (no smoothness required), then setting $U = \operatorname{diag}(u)$,
$$
U F_{\mathrm{NN}} U = W\,(S^{-1} - S), \qquad W := \left(\frac{1}{2\pi}\sum_{i=0}^{N-1} \sqrt{u_i u_{i+1}}\right)^2 \ge \frac{1}{4\pi^2 K},
$$
where $(S x)_i = x_{i+1}$ is the cyclic shift. Consequently, for every vector $v$ with $\sum_i v_i / u_i = 0$ (in particular, every mirror-odd vector $v$ when $u$ is mirror-even),
$$
\|F_{\mathrm{NN}} v\|_2 \ge \frac{2 W \sin(\pi/N)}{(\max u_i)^2}\,\|v\|_2 \ge \frac{N}{2\pi^2 K^3}\left(1 - \frac{\pi^2}{6N^2}\right)\|v\|_2.
$$

**Proof.** $(F_{\mathrm{NN}} u)_i = 0$ is equivalent to $u_{i-1}/d_{i-1}^2 = u_{i+1}/d_i^2$. Multiplying by $u_i$ gives $w_{i-1} = w_i$ for all $i$, where $w_i := u_i u_{i+1}/d_i^2$. Thus $w_i \equiv W$ is constant around the entire ring, so $d_i = \sqrt{u_i u_{i+1}/W}$. Summing $\sum d_i = 2\pi$ yields $W = (\frac{1}{2\pi}\sum \sqrt{u_i u_{i+1}})^2$. Since $u_i / u_{i+1} \in [1/K, K]$, the elementary inequality $\frac{\sqrt{ab}}{(a+b)/2} \ge \frac{2\sqrt{K}}{K+1} \ge \frac{1}{\sqrt{K}}$ gives $\sum_{i=0}^{N-1} \sqrt{u_i u_{i+1}} \ge \frac{1}{\sqrt{K}}\sum_{i=0}^{N-1} u_i = \frac{1}{\sqrt{K}}$, hence $W \ge \frac{1}{4\pi^2 K}$. Since $N$ is odd, the eigenvalues of $S^{-1} - S$ on $\mathbf{1}^\perp$ are $-2i\sin(2\pi k/N)$ ($1 \le k \le n$), with minimum magnitude $2\sin(\pi/N)$. For any $v$ satisfying $\tilde{v} := U^{-1} v \perp \mathbf{1}$ (which holds automatically when $v$ is mirror-odd and $u$ is mirror-even),
$$
\|U F_{\mathrm{NN}} v\|_2 = \|(U F_{\mathrm{NN}} U)\tilde{v}\|_2 \ge 2 W \sin(\pi/N)\,\|\tilde{v}\|_2 \implies \|F_{\mathrm{NN}} v\|_2 \ge \frac{2 W \sin(\pi/N)}{u_{\max}^2}\|v\|_2.
$$
Using $u_{\max} \le K/N$, $W \ge 1/(4\pi^2 K)$, and $\sin(\pi/N) \ge \frac{\pi}{N}(1 - \frac{\pi^2}{6N^2})$ gives the stated bound. $\square$

### Proposition 4B (Necessity of Positivity: Explicit SSH Domain-Wall Counterexample)
Without the positive-equilibrium condition $u > 0$, bounded gap ratio alone does **not** imply $\sigma_{\min}(A_{\mathrm{pure}}(x)) = \Omega(N)$ or $s^T(A_{\mathrm{pure}}^T)^+ c < 1$. Specifically, placing dimerized gaps alternating $(4, 1, 4, 1, \dots)$ with a single topological domain wall (two consecutive short gaps $(1, 1)$ at index $\lfloor 2n/3 \rfloor$, normalized to sum to $\pi$, gap ratio $4.0$), the independent verification script `verify.py` certifies:
- $N = 31$: $\sigma_{\min}(A_{\mathrm{pure}}) = 0.3330$ ($\sigma_{\min}/N = 0.0107$), $s^T (A_{\mathrm{pure}}^T)^+ c = 4.7853 > 1$,
- $N = 51$: $\sigma_{\min}(A_{\mathrm{pure}}) = 0.3271$ ($\sigma_{\min}/N = 0.0064$), $s^T (A_{\mathrm{pure}}^T)^+ c = 4.8224 > 1$,
- $N = 61$: $\sigma_{\min}(A_{\mathrm{pure}}) = 0.3419$ ($\sigma_{\min}/N = 0.0056$), $s^T (A_{\mathrm{pure}}^T)^+ c = 5.1141 > 1$.

In every case the symmetric null vector $w_{\mathrm{null}} \in \ker(A_{\mathrm{pure}})$ has mixed signs. In the nearest-neighbor model, dimerized gaps accumulate alternating gap ratios $\prod_{r=1}^k (d_{2r}^2/d_{2r-1}^2) = 16^k$, creating an exponentially localized mid-gap zero mode at the domain wall — precisely the phenomenon killed by the exact telescoping $d_{2r}^2/d_{2r-1}^2 = u_{2r+1}/u_{2r-1}$ of Theorem 4A.

---

## 5. Theorem 5: Rigorous 60-Digit Interval Certification of Seven Odd-Ring Witnesses ($N = 9, 11, 13, 15, 17, 19, 21$)

To map the finite-size behavior of $R_N$ and sharpen the known upper bounds, we solve the transverse rank-drop system $G(z) = A_{\mathrm{coorb}}(x)^T y = 0$ (fixing $n-2$ exact decimal angles and $y_p = 1$, solving for $2$ free angles and $n-1$ free coordinates of $y$) and certify each witness on a closed box $X = z_0 + [-r, r]^{n+1}$ ($r = 10^{-20}$) using 60-digit interval arithmetic (`mpmath.iv`) in `submission/verify.py` with exact coordinates stored in `submission/witnesses_data.json`.

For each witness, `verify.py` verifies:
1. **Krawczyk / Newton–Kantorovich contraction:** with midpoint approximate inverse $C \approx G'(z_0)^{-1}$, $\eta = \|C G(z_0)\|_\infty < 10^{-44}$ and $q = \sup_{z \in X} \|I - C G'(z)\|_\infty < 10^{-17}$, so $\eta + q r < r$, proving existence and uniqueness of an exact zero $z^* \in X$ with nonsingular $G'(z^*)$.
2. **Exact rank drop and positive masses:** interval Krawczyk linear solve of the $(n-1)\times(n-1)$ submatrix $B_{\mathrm{sub}}(X)$ (verifying $\|I - R B_{\mathrm{sub}}(X)\|_\infty < 0.5$) proves $\operatorname{rank}(A_{\mathrm{coorb}}(x^*)) = n - 1$, and produces outwardly-rounded interval enclosures for all $N$ masses $m_i^* > 0$, $R$, and $D > 1/10$.
3. **Unique orthogonal symmetry:** the circular gap $g_\pi = 2(\pi - x_n^*)$ containing angle $\pi$ occurs once, while all other gaps $g_0 = x_1^*, g_1 = x_2^* - x_1^*, \dots, g_{n-1} = x_n^* - x_{n-1}^*$ occur in mirror pairs. In every witness, interval arithmetic proves $|g_\pi - g_j| > 0$ for all $j = 0, \dots, n-1$. Any orthogonal symmetry $Q \in O(2)$ preserves gap lengths, hence must map the unique gap of length $g_\pi$ to itself, fix its midpoint $\pi$, and therefore fix the horizontal axis; thus the only nonidentity orthogonal symmetry is horizontal reflection.
4. **Independent full $N \times N$ Cartesian check:** directly evaluating $\sum_{j \ne i} m_j \operatorname{Im}(z_i \bar{z}_j)(|z_i - z_j|^{-3} - 1)$ at $z_i = e^{i\theta_i}$ gives residuals $\le 1.11 \times 10^{-37}$ across all 7 witnesses.

| Odd $N$ | Prior bound (Zhang–Cui) | **Our certified $R$ upper bound** | Certified $D$ lower bound | Sign changes $s$ | $\min_j |g_\pi - g_j|$ | Max Cartesian residual |
|---:|---:|---:|---:|---:|---:|---:|
| 9 | $R < 10$ ($9.482$) | **$R < 1.933876$** | $D > 0.101995$ | 2 | $> 1.17$ | $1.53 \times 10^{-38}$ |
| 11 | $R < 13$ ($12.667$) | **$R < 3.470893$** | $D > 0.101996$ | 2 | $> 2.19 \times 10^{-2}$ | $1.05 \times 10^{-38}$ |
| 13 | *(not certified)* | **$R < 2.772032$** | $D > 0.105002$ | 4 | $> 1.97 \times 10^{-2}$ | $3.98 \times 10^{-38}$ |
| 15 | *(not certified)* | **$R < 5.360321$** | $D > 0.101995$ | 6 | $> 7.24 \times 10^{-3}$ | $5.12 \times 10^{-38}$ |
| 17 | $R < 4.77$ ($4.762$) | **$R < 4.709100$** | $D > 0.102002$ | 8 | $> 8.45 \times 10^{-4}$ | $2.98 \times 10^{-38}$ |
| 19 | *(not certified)* | **$R < 10.991939$** | $D > 0.104999$ | 10 | $> 1.43 \times 10^{-3}$ | $1.11 \times 10^{-37}$ |
| 21 | *(not certified)* | **$R < 15.355362$** | $D > 0.105001$ | 12 | $> 7.01 \times 10^{-2}$ | $1.06 \times 10^{-37}$ |

---

## 6. Exact Remaining Open Question (Spectral-Gap Conjecture)

Numerical experiments across uniform, multi-period (`H-L`, `H-L-L`, `HHLL`, `H-L-L-L-L`), domain-wall, spike, and i.i.d. random positive mass profiles $u \in [1/(KN), K/N]^N$ up to $N = 161$ and $K = 100$ consistently exhibit $\sigma_{\min}(A_{\mathrm{pure}}(x)) \ge c(K) N$ and $s^T (A_{\mathrm{pure}}^T)^+ c = O_K(1/\log N) \to 0$ (e.g., for $K = 5$, $\max_{w \in [1, 5]^{n+1}} s^T (A_{\mathrm{pure}}^T)^+ c$ drops from $1.967$ at $N=9$ to $1.066$ at $N=17$, $0.942$ at $N=21$, and $0.846$ at $N=25$). Together with Theorem 1, this strongly supports a **negative** answer to PC-90393 ($R_N \to \infty$ as odd $N \to \infty$) and isolates the exact remaining analytical bottleneck:

> **Conjecture (Positive-Equilibrium Spectral Gap of $A_{\mathrm{pure}}$).**
> For every $K \ge 1$, there exist $c(K) > 0$ and $N_1(K)$ such that for every odd $N \ge N_1(K)$ and every mirror-symmetric positive equilibrium $F_{\mathrm{coorb}}(x) u^{\mathrm{full}} = 0$ with $R(u^{\mathrm{full}}) \le K$,
> $$
> \sigma_{\min}\!\left(A_{\mathrm{pure}}(x)\right) \ge c(K)\,N \qquad \left(\text{in fact } \sigma_{\min}(A_{\mathrm{pure}}(x)) \gg \frac{N}{\sqrt{\log N}} \text{ suffices}\right).
> $$

By Theorem 1, proving this spectral-gap lower bound for disordered positive equilibria with $R \le K$ would immediately imply $R_N \to \infty$ and settle PC-90393 unconditionally in the negative.

---

## References (Directly Opened Sources)

1. X. Zhang and Z. Cui, *Newly posed problem PC-90393: Can arbitrarily large odd coorbital rings hide a 10% mirror imbalance with bounded mass ratios?*, OpenRSI-Foundation/physics-commons#3406, https://github.com/OpenRSI-Foundation/physics-commons/issues/3406 (opened directly via `gh issue view 3406`).
2. X. Zhang and Z. Cui, *Can an odd ring hide a mass imbalance?* (`proof.md`, pinned commit `200a683af8b877bdf19eab27f9561a913fc2225e`), https://github.com/DelicateNorman/odd-coorbital-masses/blob/200a683af8b877bdf19eab27f9561a913fc2225e/proof.md (fetched and inspected directly).

*(Background papers cited inside issue #3406 — Deng–Hampton–Wang arXiv:2203.00163, Chuang doi:10.5281/zenodo.24051853, and Xu arXiv:1505.05246 — were not separately downloaded; all derivations here are self-contained.)*
