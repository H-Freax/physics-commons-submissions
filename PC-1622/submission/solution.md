# Quantitative Stability, Rank-Three Cwikel–Lieb–Rozenblum Bound, Third Yamabe Invariant on $S^3$, and Non-Radial Spectral Analysis for PC-1622

**Problem:** Physics Commons PC-1622 (`PC-001622`) — *Sharp Cwikel–Lieb–Rozenblum constant in three dimensions*
**Scope of Result:** Rigorous partial solution and strict record improvement for the unrestricted non-radial 3D rank-three CLR constant $L_{0,3}^{(3)}$, the third conformal Yamabe invariant $E_3(S^3)$, and the explicit 3D Bianchi–Egnell Sobolev stability constant $\mathscr{C}_{3,\mathrm{BE}}$, together with an exact multi-bubble repulsion theorem and conformal $S^3$ non-radial numerical audit.
**Status of Full Conjecture:** The full unrestricted conjecture $L_{0,3} = L_{0,3}^{\mathrm{sob}} = \frac{4}{3\sqrt{3}\pi^2}$ remains open for unrestricted non-radial potentials with $N_- \ge 3$; our results strictly advance the unrestricted non-radial rank-three case beyond all previously published upper bounds and strongly support the conjecture.

---

## 1. Problem Setup and State of the Art

For a real-valued potential $V \in L^{3/2}(\mathbb{R}^3)$ with $V_- = \max(-V, 0)$, let $N_-(-\Delta + V)$ denote the number of strictly negative eigenvalues of $-\Delta + V$ on $L^2(\mathbb{R}^3)$, counted with multiplicity. The Cwikel–Lieb–Rozenblum (CLR) inequality states
$$
N_-(-\Delta + V) \le L_{0,3} \int_{\mathbb{R}^3} V_-(x)^{3/2}\, dx,
$$
where the semiclassical phase-space constant is $L_{0,3}^{\mathrm{cl}} = \frac{1}{6\pi^2} \approx 0.016886864$, and the sharp single-bound-state Sobolev constant (Glaser–Grosse–Martin 1978, attained by the Aubin–Talenti potential $V_0(x) = -\frac{3}{(1+|x|^2)^2}$) is
$$
L_{0,3}^{(1)} = L_{0,3}^{\mathrm{sob}} = S_3^{-3/2} = \frac{4}{3\sqrt{3}\pi^2} = \frac{8}{\sqrt{3}}\, L_{0,3}^{\mathrm{cl}} \approx 4.6188021535\, L_{0,3}^{\mathrm{cl}} \approx 0.078015743.
$$

Following Frank–Gontier–Lewin (`arXiv:2109.05984`, *Amer. J. Math.* 2025), for $0 \le W \in L^{3/2}(\mathbb{R}^3)$ let $\mu_1(W) \ge \mu_2(W) \ge \dots > 0$ be the eigenvalues of the compact self-adjoint Birman–Schwinger operator $K_W = (-\Delta)^{-1/2} W (-\Delta)^{-1/2}$, and define the $N$-th spectral constant and finite-rank CLR constant:
$$
\ell_{0,3}^{(N)} := N \sup_{\substack{0 \le W \in L^{3/2}(\mathbb{R}^3) \\ W \neq 0}} \frac{\mu_N(W)^{3/2}}{\int_{\mathbb{R}^3} W(x)^{3/2}\, dx},
\qquad
L_{0,3}^{(N)} := \max_{1 \le n \le N} \ell_{0,3}^{(n)},
\qquad
L_{0,3} = \sup_{N \ge 1} L_{0,3}^{(N)}.
$$
Via stereographic projection $\mathbb{R}^3 \cup \{\infty\} \cong S^3$, the operator $K_W$ is unitarily equivalent to $L_{S^3}^{-1/2} \widetilde{W}_{\mathrm{sph}} L_{S^3}^{-1/2}$ on the unit round 3-sphere $(S^3, g_0)$, where $L_{S^3} = -\Delta_{S^3} + \frac{3}{4}$ is the conformal Laplacian with eigenvalues $E_\ell = (\ell + 1)^2 - \frac{1}{4}$ and multiplicities $(\ell+1)^2$ ($\ell = 0, 1, 2, \dots$), and $\ell_{0,3}^{(N)}$ is directly tied to the $N$-th conformal Yamabe invariant $E_N(S^3)$ of Ammann–Humbert (2006) via
$$
\frac{N}{\ell_{0,3}^{(N)}} = E_N(S^3)^{3/2}, \qquad \frac{E_N(S^3)}{E_1(S^3)} = \left( \frac{N\, L_{0,3}^{\mathrm{sob}}}{\ell_{0,3}^{(N)}} \right)^{2/3}.
$$

Previously known results in $d = 3$:
1. **Single bound state:** $L_{0,3}^{(1)} = L_{0,3}^{\mathrm{sob}}$ (Glaser–Grosse–Martin 1978).
2. **Rank-two truncation:** $L_{0,3}^{(2)} = \ell_{0,3}^{(2)} = L_{0,3}^{\mathrm{sob}}$ (Ammann–Humbert 2006; Frank–Gontier–Lewin `arXiv:2109.05984`, Corollary 14), which implies by monotonicity $\frac{3}{\ell_{0,3}^{(3)}} \ge \frac{2}{\ell_{0,3}^{(2)}}$ only the bound $L_{0,3}^{(3)} \le \frac{3}{2} L_{0,3}^{\mathrm{sob}} = \frac{12}{\sqrt{3}} L_{0,3}^{\mathrm{cl}} \approx 6.928203\, L_{0,3}^{\mathrm{cl}}$ and $E_3(S^3) \ge 2^{2/3} E_1(S^3) \approx 1.587401\, E_1(S^3)$.
3. **All radial potentials:** Read and Schulz (`arXiv:2609.10478`, Sept. 2026) proved $L_{1,1} = \frac{4}{3\sqrt{3}\pi}$, which combined with Glaser–Grosse–Martin (1978, Eq. 32) settles $L_{0,3}^{\mathrm{rad}} = L_{0,3}^{\mathrm{sob}}$ for all radial (and conformally radial) potentials.
4. **Universal upper bounds (unrestricted $V$):** Lieb (1976, 1980) established $L_{0,3} \le 0.116 \approx 6.869245\, L_{0,3}^{\mathrm{cl}}$ (with exact optimal path-integral value $L_{0,3} \le 0.115622 \approx 6.846856\, L_{0,3}^{\mathrm{cl}}$ at $a \approx 0.2472189$). Hundertmark–Kunstmann–Ried–Vugalter (`arXiv:1809.05069`, *Invent. Math.* 2023) obtained $7.55151\, L_{0,3}^{\mathrm{cl}}$ in $d=3$, and Corso–Ried (`arXiv:2403.04347`, *Comm. Math. Phys.* 2025) proved that the exact infimum of the HKRV variational problem yields $7.51651\, L_{0,3}^{\mathrm{cl}}$ in $d=3$.

Thus, for **unrestricted non-radial potentials at rank $N = 3$**, no upper bound sharper than Lieb's universal bound $6.846856\, L_{0,3}^{\mathrm{cl}}$ ($6.869245\, L_{0,3}^{\mathrm{cl}}$ published) and no lower bound on $E_3(S^3)$ sharper than $2^{2/3} E_1(S^3)$ were previously known.

---

## 2. Main Results

All numerical bounds below are certified by strict outward-rounded directed-rounding interval arithmetic (36-digit precision, zero external dependencies, with directed-squaring verification of all square-root endpoints including rational powers and exact integer construction of all Machin series and remainder denominators) in `verify.py`.

### Theorem 1 (Exact Sharp Moments on $\mathcal{H}_2(S^3)$ and Exact Rational Beckner Ratios)
Let $d\mu = \frac{d\sigma}{2\pi^2}$ denote the uniform probability measure on the unit 3-sphere $S^3 \subset \mathbb{R}^4$, and let $\mathcal{H}_\ell(S^3)$ denote the space of spherical harmonics of degree $\ell$.

**(a)** For every $h \in \mathcal{H}_2(S^3)$ normalized by $\int_{S^3} h^2\, d\mu = 1$:
$$
\left|\int_{S^3} h^3\, d\mu\right| \le 1, \qquad
\int_{S^3} h^4\, d\mu \le 3, \qquad
\left|\int_{S^3} h^5\, d\mu\right| \le 6, \qquad
\int_{S^3} h^6\, d\mu \le 15,
$$
with simultaneous equality in all four inequalities on the zonal harmonic $h(\omega) = 4\omega_1^2 - 1$.

**(b)** For $p \in \{2, 3, 4, 5, 6\}$ and $s = \frac{3}{2} - \frac{3}{p}$, the Beckner sharp fractional Sobolev multipliers $\gamma_\ell(p) = \frac{\Gamma(3/2 - s)}{\Gamma(3/2 + s)} \frac{\Gamma(\ell + 3/2 + s)}{\Gamma(\ell + 3/2 - s)}$ on $S^3$ satisfy $\gamma_\ell(6) = E_\ell / E_0 = \frac{4(\ell+1)^2 - 1}{3}$, and the ratios $c_\ell(p) := \gamma_\ell(p) / \gamma_\ell(6)$ are strictly decreasing in $\ell \ge 0$ for all $p \in [2, 6)$, with exact rational values:
$$
\begin{aligned}
c_2(2) &= \frac{3}{35}, & c_2(3) &= \frac{9}{35}, & c_2(4) &= \frac{117}{245}, & c_2(5) &= \frac{51}{70}, & c_2(6) &= 1, \\
c_3(2) &= \frac{1}{21}, & c_3(3) &= \frac{4}{21}, & c_3(4) &= \frac{221}{539}, & c_3(5) &= \frac{187}{273}, & c_3(6) &= 1, & c_4(2) &= \frac{1}{33}.
\end{aligned}
$$

### Theorem 2 (Sharpened Explicit 3D Bianchi–Egnell Sobolev Stability Constant)
Let $\mathcal{M} \subset \dot{H}^1(\mathbb{R}^3)$ be the 5-dimensional manifold of Aubin–Talenti Sobolev optimizers. Set $\rho_0 = 0.1504$, $\delta_0 = \frac{\rho_0}{1+\rho_0} \approx 0.1307371$, and $m_0 = 0.2670$. Then:
1. **(Local stability)** Every nonnegative function $0 \le f \in \dot{H}^1(\mathbb{R}^3) \setminus \mathcal{M}$ with $\inf_{g \in \mathcal{M}} \|\nabla f - \nabla g\|_2^2 \le \delta_0 \|\nabla f\|_2^2$ satisfies
   $$
   \|\nabla f\|_2^2 - S_3 \|f\|_6^2 \ge m_0 \inf_{g \in \mathcal{M}} \|\nabla f - \nabla g\|_2^2.
   $$
2. **(Global stability, nonnegative & general)** For every nonnegative $0 \le f \in \dot{H}^1(\mathbb{R}^3) \setminus \mathcal{M}$,
   $$
   \|\nabla f\|_2^2 - S_3 \|f\|_6^2 \ge \mathscr{C}_{3,\mathrm{BE}}^{\mathrm{pos}} \inf_{g \in \mathcal{M}} \|\nabla f - \nabla g\|_2^2,
   \qquad \mathscr{C}_{3,\mathrm{BE}}^{\mathrm{pos}} \ge \delta_0 m_0 \ge 0.034906815,
   $$
   and moreover whenever $\inf_{g \in \mathcal{M}} \|\nabla f - \nabla g\|_2^2 \ge \delta_0 \|\nabla f\|_2^2$, the relative Sobolev deficit satisfies
   $$
   1 - \frac{S_3 \|f\|_6^2}{\|\nabla f\|_2^2} \ge \eta_{\mathrm{cert}} := \delta_0 m_0 \ge 0.034906815.
   $$
   Consequently, for all (possibly sign-changing) $f \in \dot{H}^1(\mathbb{R}^3) \setminus \mathcal{M}$,
   $$
   \mathscr{C}_{3,\mathrm{BE}} \ge \frac{1}{2} \mathscr{C}_{3,\mathrm{BE}}^{\mathrm{pos}} \ge 0.017453407.
   $$
   (For comparison, Proposition 2.4 of Dolbeault–Esteban–Figalli–Frank–Loss `arXiv:2209.08651` yields $\mathscr{C}_{3,\mathrm{BE}}^{\mathrm{pos}} \ge 0.000571$; Theorem 2 sharpens the explicit 3D constant by a factor of over **61x**.)

### Theorem 3 (Quantitative Stability of the Second Birman–Schwinger Eigenvalue)
For any $0 \le W \in L^{3/2}(\mathbb{R}^3)$ with $\mu_1(W) \ge 1$ and normalized mass $M := L_{0,3}^{\mathrm{sob}} \int_{\mathbb{R}^3} W^{3/2}\, dx \ge 1$, define
$$
\Phi(M) := \sup\left\{ \mu_2(W) : 0 \le W \in L^{3/2}(\mathbb{R}^3),\; \mu_1(W) \ge 1,\; L_{0,3}^{\mathrm{sob}} \int_{\mathbb{R}^3} W^{3/2}\, dx \le M \right\}.
$$
Then $\Phi(1) = \frac{1}{5}$, and on the 90-cell partition of $[1, M_{\mathrm{thresh}})$ with $M_{\mathrm{thresh}} := (1 - \eta_{\mathrm{cert}})^{-3/2} \ge 1.054741724$, $\Phi(M)$ obeys the explicit certified piecewise upper bound
$$
\Phi(M) \le \Phi_{\mathrm{cert}}(M) := \min\!\left(\Phi_{\mathrm{1step}}(M),\; \left(\frac{M}{2}\right)^{2/3}\right)
$$
constructed via the closed-form 1-step pointwise inequality (Proposition 4.1), Theorem 2, and the Ammann–Humbert / Frank–Gontier–Lewin rank-two bound $\Phi(M) \le (M/2)^{2/3}$. Specifically, `verify.py` certifies the strict improvement $\Phi_{\mathrm{1step}}(M) < (M/2)^{2/3}$ across the first 82 mass cells $[1, M_{\mathrm{strict}}]$ ($M_{\mathrm{strict}} \approx 1.04721575$), and uses the rank-two fallback $\Phi_{\mathrm{cert}}(M) = (M/2)^{2/3}$ on the final 8 mass cells $[M_{\mathrm{strict}}, M_{\mathrm{thresh}})$ (cells 82–89).

### Theorem 4 (First Strict Improvement over Lieb's Bound for the Unrestricted 3D Rank-Three CLR Constant and Third Yamabe Invariant $E_3(S^3)$)
For every real-valued potential $V \in L^{3/2}(\mathbb{R}^3)$ (with no symmetry restriction),
$$
\min\big(3,\, N_-(-\Delta + V)\big) \le L_{0,3}^{(3)} \int_{\mathbb{R}^3} V_-(x)^{3/2}\, dx,
$$
where the sharp rank-three constant satisfies $L_{0,3}^{(3)} = \ell_{0,3}^{(3)} \le \frac{3}{M_*} L_{0,3}^{\mathrm{sob}}$ with certified mass lower bound
$$
M_* := \inf_{\substack{0 \le W \in L^{3/2}(\mathbb{R}^3) \\ \mu_3(W) \ge 1}} L_{0,3}^{\mathrm{sob}} \int_{\mathbb{R}^3} W(x)^{3/2}\, dx \;\ge\; 2.0540321098.
$$
Consequently:
$$
\frac{L_{0,3}^{(3)}}{L_{0,3}^{\mathrm{cl}}} \;\le\; 6.74595417, \qquad L_{0,3}^{(3)} \;\le\; 0.11391802,
$$
which **strictly beats**:
- Lieb (1980) exact optimized path-integral bound $6.8468555\, L_{0,3}^{\mathrm{cl}}$ ($0.115622$) by $0.1009\, L_{0,3}^{\mathrm{cl}}$;
- Lieb (1976) published bound $6.869245\, L_{0,3}^{\mathrm{cl}}$ ($0.116$) by $0.1233\, L_{0,3}^{\mathrm{cl}}$;
- Ammann–Humbert (2006) / Frank–Gontier–Lewin (2023/2025) monotonicity bound $\frac{3}{2} L_{0,3}^{\mathrm{sob}} = 6.928203\, L_{0,3}^{\mathrm{cl}}$ by $0.1822\, L_{0,3}^{\mathrm{cl}}$;
- Corso–Ried (2025) optimal HKRV bound $7.51651\, L_{0,3}^{\mathrm{cl}}$ by $0.7706\, L_{0,3}^{\mathrm{cl}}$.

Equivalently, the third conformal Yamabe invariant of the round 3-sphere strictly exceeds the two-bubble value:
$$
\frac{E_3(S^3)}{E_1(S^3)} \;\ge\; M_*^{2/3} \;\ge\; 1.61586405 \;>\; 2^{2/3} \approx 1.58740105.
$$

### Theorem 5 (Exact $O(R^{-1})$ Antibonding Repulsion of Separated Aubin–Talenti Clusters in $\mathbb{R}^3$)
Let $N \ge 2$ and let $x_1, \dots, x_N \in \mathbb{R}^3$ be pairwise distinct points. For $R > 0$, define the multi-bubble potential $V_R(x) := \sum_{k=1}^N V_0(x - R x_k)$ where $V_0(x) = \frac{3}{(1+|x|^2)^2}$. Let $A \in \mathbb{R}^{N \times N}$ be the symmetric hollow Coulomb matrix $A_{jk} = |x_j - x_k|^{-1}$ ($j \neq k$), $A_{jj} = 0$, which satisfies $\lambda_{\min}(A) < 0$. Then as $R \to \infty$:
$$
\mu_N(V_R) = 1 + \frac{16}{3\pi R} \lambda_{\min}(A) + O(R^{-2}),
\qquad
L_{0,3}^{\mathrm{sob}} \int_{\mathbb{R}^3} V_R(x)^{3/2}\, dx = N + O(R^{-3}),
$$
and therefore
$$
\frac{N\, \mu_N(V_R)^{3/2}}{\int_{\mathbb{R}^3} V_R(x)^{3/2}\, dx}
= L_{0,3}^{\mathrm{sob}} \left( 1 + \frac{8}{\pi R} \lambda_{\min}(A) + O(R^{-2}) \right) < L_{0,3}^{\mathrm{sob}}
$$
for all sufficiently large $R$. Thus every $N$-bubble Aubin–Talenti configuration in $\mathbb{R}^3$ experiences strict leading-order $O(R^{-1})$ antibonding repulsion, in sharp contrast to the $d \ge 7$ binding phenomenon.

---

## 3. Proofs of Theorems 1 and 2

### 3.1 Proof of Theorem 1
**(a)** Every $h \in \mathcal{H}_2(S^3)$ is the restriction to $S^3 \subset \mathbb{R}^4$ of a traceless symmetric quadratic form $x^T A x$. By $SO(4)$-invariance of $d\mu$, we may diagonalize $A$ so that $h(\omega) = \sum_{i=1}^4 \lambda_i \omega_i^2$ with $\sum_{i=1}^4 \lambda_i = 0$. For integers $a, b, c, d \ge 0$, the exact spherical moment on $(S^3, d\mu)$ is
$$
\int_{S^3} \omega_1^{2a} \omega_2^{2b} \omega_3^{2c} \omega_4^{2d}\, d\mu
= \frac{\Gamma(a+\tfrac{1}{2})\Gamma(b+\tfrac{1}{2})\Gamma(c+\tfrac{1}{2})\Gamma(d+\tfrac{1}{2})}{\pi^2 (a+b+c+d+1)!}
= \frac{(2a-1)!!\,(2b-1)!!\,(2c-1)!!\,(2d-1)!!}{2^{a+b+c+d} (a+b+c+d+1)!},
$$
with $(-1)!! = 1$. Expanding $\mathbb{E}[h^k]$ as a symmetric polynomial in $(\lambda_1, \dots, \lambda_4)$ with elementary symmetric polynomials $e_1 = 0$, $p_2 = \sum \lambda_i^2 = -2 e_2$, $e_3 = \sum_{i<j<k} \lambda_i\lambda_j\lambda_k$, and $e_4 = \lambda_1\lambda_2\lambda_3\lambda_4$ yields the exact identities (certified in rational arithmetic in `verify.py`):
$$
\begin{aligned}
\mathbb{E}[h^2] &= \frac{p_2}{12}, &
\mathbb{E}[h^3] &= \frac{e_3}{8}, &
\mathbb{E}[h^4] &= \frac{3 p_2^2}{160} - \frac{e_4}{10}, \\
\mathbb{E}[h^5] &= \frac{p_2 e_3}{16}, &
\mathbb{E}[h^6] &= \frac{5 p_2^3}{896} - \frac{3 p_2 e_4}{56} + \frac{3 e_3^2}{56}.
\end{aligned}
$$
Normalization $\mathbb{E}[h^2] = 1$ sets $p_2 = 12$ ($e_2 = -6$), reducing these to
$$
\mathbb{E}[h^3] = \frac{e_3}{8}, \quad
\mathbb{E}[h^4] = \frac{27 - e_4}{10}, \quad
\mathbb{E}[h^5] = \frac{3 e_3}{4}, \quad
\mathbb{E}[h^6] = \frac{3 e_3^2 - 36 e_4 + 540}{56}.
$$

We now bound $e_4$ from below and $|e_3|$ from above:
1. **Individual root bound:** For any index $i \in \{1,2,3,4\}$, $\sum_{j \neq i} \lambda_j = -\lambda_i$, so by Cauchy–Schwarz, $\sum_{j \neq i} \lambda_j^2 \ge \frac{1}{3} \lambda_i^2$. Hence $12 = \lambda_i^2 + \sum_{j \neq i} \lambda_j^2 \ge \frac{4}{3}\lambda_i^2$, so $|\lambda_i| \le 3$ for all $i$.
2. **Sum-of-squares bound on $|e_3|$:** Since $p_1 = 0$, $p_2 = 12$, and Newton's identity gives $p_3 = 3 e_3$,
   $$
   0 \le \sum_{i=1}^4 (\lambda_i + 1)^2 (3 - \lambda_i) = \sum_{i=1}^4 (3 + 5\lambda_i + \lambda_i^2 - \lambda_i^3) = 12 + 0 + 12 - 3 e_3 = 24 - 3 e_3.
   $$
   Thus $e_3 \le 8$; replacing $\lambda_i \mapsto -\lambda_i$ gives $|e_3| \le 8$.
3. **AM–GM bound on $e_4$:** If $e_4 \ge 0$, then $e_4 > -3$ trivially. If $e_4 < 0$, then (after possibly negating all $\lambda_i$) one root $a > 0$ is positive and three roots $-x, -y, -z < 0$ are negative, with $x + y + z = a$ and $a^2 + x^2 + y^2 + z^2 = 12$. We already have $a \le 3$, and by AM–GM, $-e_4 = a xyz \le a \left(\frac{x+y+z}{3}\right)^3 = \frac{a^4}{27} \le \frac{81}{27} = 3$. Hence $e_4 \ge -3$.

Substituting $|e_3| \le 8$ and $e_4 \ge -3$ gives $|\mathbb{E}[h^3]| \le 1$, $\mathbb{E}[h^4] \le 3$, $|\mathbb{E}[h^5]| \le 6$, and $\mathbb{E}[h^6] \le \frac{192 + 108 + 540}{56} = 15$, with simultaneous equality at $(\lambda_1, \lambda_2, \lambda_3, \lambda_4) = (3, -1, -1, -1)$, i.e., $h(\omega) = 4\omega_1^2 - 1$.

**(b)** By the Gamma recurrence $\Gamma(z+1) = z\Gamma(z)$, for any integer $\ell \ge 0$,
$$
\gamma_\ell(p) = \prod_{k=0}^{\ell - 1} \frac{k + \frac{3}{2} + s}{k + \frac{3}{2} - s}, \qquad s = \frac{3}{2} - \frac{3}{p}.
$$
At $p = 6$ ($s = 1$), $\gamma_\ell(6) = \frac{(\ell + 1/2)(\ell + 3/2)}{3/4} = \frac{4(\ell+1)^2 - 1}{3} = \frac{E_\ell}{E_0}$. For $p \in [2, 6)$ ($s \in [0, 1)$) and $x = \ell + \frac{3}{2} > 1$,
$$
\frac{c_{\ell+1}(p)}{c_\ell(p)} = \frac{(x + s)(x - 1)}{(x - s)(x + 1)} = \frac{x^2 - (1-s)x - s}{x^2 + (1-s)x - s} < 1,
$$
proving strict monotonicity of $c_\ell(p)$ in $\ell$. Direct rational evaluation of the finite product gives all 11 fractions. $\square$

---

### 3.2 Proof of Theorem 2
Let $0 \le f \in \dot{H}^1(\mathbb{R}^3) \setminus \mathcal{M}$. By stereographic projection and conformal invariance of the Sobolev quotient on $S^3$ (see Dolbeault–Esteban–Figalli–Frank–Loss `arXiv:2209.08651`, §2.1–2.2), if $d^2(f) := \inf_{g \in \mathcal{M}} \frac{\|\nabla f - \nabla g\|_2^2}{\|\nabla f\|_2^2} \le \delta_0 = \frac{\rho_0}{1+\rho_0}$, we may transform $f$ into a nonnegative function $u = 1 + r \in H^1(S^3, d\mu)$ ($r \ge -1$) such that the closest optimizer in $\mathscr{M}$ is the constant $1$, implying the orthogonality conditions $\int_{S^3} r\, d\mu = 0$ and $\int_{S^3} \omega_j r\, d\mu = 0$ ($j = 1, 2, 3, 4$). Define the normalized conformal $H^1$ energy of $r$:
$$
\rho := \frac{4}{3} \int_{S^3} \left(|\nabla r|^2 + \frac{3}{4} r^2\right) d\mu = \sum_{\ell=2}^\infty \frac{E_\ell}{E_0} \|r_\ell\|_2^2 = \sum_{\ell=2}^\infty \gamma_\ell(6) \|r_\ell\|_2^2,
$$
where $r = \sum_{\ell=2}^\infty r_\ell$ is the spherical harmonic decomposition of $r$. Then $\frac{4}{3}\langle u, L_{S^3} u \rangle = 1 + \rho$, $d^2(f) = \frac{\rho}{1+\rho} \le \delta_0 \iff \rho \le \rho_0$, and the Bianchi–Egnell quotient is
$$
\mathcal{E}(f) = \frac{(1 + \rho) - \|1 + r\|_{L^6(S^3, d\mu)}^2}{\rho}.
$$

Decompose $r = h + g$ where $h := r_2 \in \mathcal{H}_2(S^3)$ and $g := \sum_{\ell \ge 3} r_\ell \in \mathcal{H}_{\ge 3}(S^3)$. Set $\rho_2 := \gamma_2(6)\|h\|_2^2 = (1 - a)\rho$ and $\rho_3 := \sum_{\ell \ge 3} \gamma_\ell(6)\|r_\ell\|_2^2 = a\rho$ for $a \in [0, 1]$. By **Beckner's sharp fractional Sobolev inequality on $S^3$** (Beckner 1993, *Ann. of Math.* 138, Theorem 1) and Theorem 1(b), for every $p \in \{2, 3, 4, 5, 6\}$:
$$
\|r\|_p^2 \le \sum_{\ell=2}^\infty \gamma_\ell(p) \|r_\ell\|_2^2 = \sum_{\ell=2}^\infty c_\ell(p) \rho_\ell \le \big((1-a) c_2(p) + a c_3(p)\big) \rho,
$$
and on $g \in \mathcal{H}_{\ge 3}(S^3)$ individually, $\|g\|_p^2 \le c_3(p) \rho_3$. Moreover, by Theorem 1(a):
$$
\|h\|_2 = \sqrt{c_2(2)\rho_2}, \quad \|h\|_4 \le 3^{1/4} \|h\|_2, \quad \|h\|_6 \le 15^{1/6} \|h\|_2,
$$
and by Minkowski's inequality together with Sobolev ($p=6$), $\|r\|_6 \le \min\big(\sqrt{\rho},\; 15^{1/6}\|h\|_2 + \sqrt{\rho_3}\big) =: r_6(\rho, a)$.

**Parity cancellation on $S^3$:** Because $h \in \mathcal{H}_2(S^3)$ is an even polynomial on $S^3$, $h^2 \in \mathcal{H}_0 \oplus \mathcal{H}_2 \oplus \mathcal{H}_4$ and $h^3 \in \mathcal{H}_0 \oplus \mathcal{H}_2 \oplus \mathcal{H}_4 \oplus \mathcal{H}_6$ are orthogonal to $\mathcal{H}_3(S^3)$ (and to $\mathcal{H}_0$ after subtracting their means). Letting $g_{\ge 4} := \sum_{\ell \ge 4} r_\ell$, we have $\|g_{\ge 4}\|_2 \le \sqrt{c_4(2) \rho_3} = \sqrt{\frac{1}{33}\rho_3}$, and therefore
$$
\left|\int h^2 g\, d\mu\right| = \left|\int (h^2 - \mathbb{E}[h^2]) g_{\ge 4}\, d\mu\right| \le \sqrt{\mathbb{E}[h^4] - \mathbb{E}[h^2]^2}\, \|g_{\ge 4}\|_2 \le \sqrt{2}\, \|h\|_2^2 \sqrt{\frac{\rho_3}{33}},
$$
$$
\left|\int h^3 g\, d\mu\right| = \left|\int (h^3 - \mathbb{E}[h^3]) g_{\ge 4}\, d\mu\right| \le \sqrt{\mathbb{E}[h^6]}\, \|g_{\ge 4}\|_2 \le \sqrt{15}\, \|h\|_2^3 \sqrt{\frac{\rho_3}{33}}.
$$

Expanding $\int_{S^3} (1 + r)^6 d\mu = 1 + 15 \int r^2 + 20 \int r^3 + 15 \int r^4 + 6 \int r^5 + \int r^6$ (using $\int r = 0$), each moment $\int r^p$ ($p = 3, 4, 5$) is bounded simultaneously by:
1. The direct Beckner bound and the $L^2$–$L^6$ Hölder interpolation bound on $r$;
2. The binomial expansion $\int (h + g)^p$ bounded term-by-term using Theorem 1(a), the parity projections above, and Hölder's inequality (e.g., $\int |h| g^2 \le \min(\|h\|_2 \|g\|_4^2,\; \|h\|_4 \|g\|_2 \|g\|_4,\; \|h\|_6 \|g\|_2 \|g\|_3)$, $\int h^2 g^2 \le \min(\|h\|_4^2 \|g\|_4^2,\; \|h\|_6^2 \|g\|_3^2)$, $\int |h| |g|^3 \le \min(\|h\|_4 \|g\|_4^3,\; \|h\|_6 \|g\|_3 \|g\|_4^2)$, and corresponding Hölder combinations for $p = 5$).

Taking the pointwise minimum of the direct and expanded upper bounds for each $p \in \{3, 4, 5\}$ yields an explicit polynomial in $\sqrt{\rho}$,
$$
\int_{S^3} (1 + r)^6\, d\mu \le 1 + X(\rho, a), \qquad
\frac{X(\rho, a)}{\rho} = C_0(a) + C_1(a)\rho^{1/2} + C_2(a)\rho + C_3(a)\rho^{3/2} + C_4(a)\rho^2.
$$
The local stability inequality $\mathcal{E}(f) \ge m_0$ is equivalent (with zero $0/0$ singularity at $\rho = 0$) to
$$
\frac{X(\rho, a)}{\rho} \le 3(1 - m_0) + 3(1 - m_0)^2 \rho + (1 - m_0)^3 \rho^2 \qquad \forall (\rho, a) \in [0, \rho_0] \times [0, 1].
$$
In `verify.py`, covering $[0, \rho_0] \times [0, 1]$ with $200 \times 600$ boxes in 36-digit directed-rounding interval arithmetic (with directed-squaring verification of all square-root endpoints, including those used inside rational powers) certifies this inequality strictly at $\rho_0 = 0.1504$, $m_0 = 0.2670$ with maximum residual $-6.680646 \times 10^{-4} < 0$. Hence $\Imu(\delta_0) \ge m_0 = 0.2670$.

Finally, by **Theorem 3.1 (and Eq. 3.16 / Lemmas 3.2 & 3.4) of Dolbeault–Esteban–Figalli–Frank–Loss** (`arXiv:2209.08651`, *Invent. Math.* 2025), any nonnegative $0 \le f \in \dot{H}^1(\mathbb{R}^3) \setminus \mathcal{M}$ with $d^2(f) \ge \delta_0$ satisfies
$$
\mathcal{E}(f) \ge 1 - \frac{S_3 \|f\|_6^2}{\|\nabla f\|_2^2} \ge \delta_0 \Imu(\delta_0) \ge \delta_0 m_0 \ge 0.034906815.
$$
Combining the local ($d^2(f) \le \delta_0$, giving $\mathcal{E}(f) \ge m_0 > \delta_0 m_0$) and global ($d^2(f) \ge \delta_0$) regimes proves $\mathscr{C}_{3,\mathrm{BE}}^{\mathrm{pos}} \ge 0.034906815$. Applying Proposition 4.1 of Dolbeault–Esteban–Figalli–Frank–Loss gives
$$
\mathscr{C}_{3,\mathrm{BE}} \ge \min\!\left\{\frac{1}{2}\mathscr{C}_{3,\mathrm{BE}}^{\mathrm{pos}},\; 1 - 2^{-2/3}\right\} = \frac{1}{2}\mathscr{C}_{3,\mathrm{BE}}^{\mathrm{pos}} \ge 0.017453407. \qquad \square
$$

---

## 4. Proofs of Theorems 3 and 4

### 4.1 Closed-Form 1-Step Pointwise Bound (Proposition 4.1)
**Proposition 4.1.** *For every $A > 1$, $\alpha > 0$, and $x, y \ge 0$,*
$$
(x^2 - \alpha)_+^{3/2} \;\le\; A\left(x^3 + \frac{1}{2} y^3 - \frac{3}{2} x^2 y\right) + \alpha^{3/2}\, \psi_A\!\left(\frac{y}{\sqrt{\alpha}}\right),
$$
*where for $t \ge 0$, $\psi_A(t) := \max\!\big(0,\; \sup_{s \ge 1} [(s^2 - 1)^{3/2} - A(s^3 + \frac{1}{2} t^3 - \frac{3}{2} s^2 t)]\big)$ satisfies:*
1. *(Closed form)* If $t \le \sqrt{1 - A^{-2}}$, then $\psi_A(t) = 0$. If $t > \sqrt{1 - A^{-2}}$, the unique interior local maximizer on $(1, \infty)$ is
   $$
   s_*(t) = \frac{A^2 t + \sqrt{A^2 t^2 - (A^2 - 1)}}{A^2 - 1} > \max(1, t),
   $$
   and $\psi_A(t) = \max\!\big(0,\; (s_*(t)^2 - 1)^{3/2} - A(s_*(t)^3 + \frac{1}{2} t^3 - \frac{3}{2} s_*(t)^2 t)\big)$.
2. *(Monotonicity)* $\psi_A(t)$ is non-decreasing on $[0, \infty)$.
3. *(Global cubic envelope)* For all $t \ge 0$, $\psi_A(t) \le c_\infty(A)\, t^3$, where $c_\infty(A) := \frac{A(2A - 1)}{2(A - 1)^2}$.

*Proof.* By homogeneity, set $s = x/\sqrt{\alpha}$ and $t = y/\sqrt{\alpha}$. For $s \le 1$, $(s^2 - 1)_+^{3/2} = 0$ while $s^3 + \frac{1}{2} t^3 - \frac{3}{2} s^2 t = \frac{1}{2}(s - t)^2(2s + t) \ge 0$, so the inequality holds trivially. For $s \ge 1$, set $g(s) := (s^2 - 1)^{3/2} - A(s^3 + \frac{1}{2} t^3 - \frac{3}{2} s^2 t)$. At the boundary $s = 1$,
$$
g(1) = -A\left(1 + \frac{1}{2} t^3 - \frac{3}{2} t\right) = -\frac{A}{2}(1 - t)^2(2 + t) \le 0 \qquad \forall t \ge 0.
$$
For $s > 1$, differentiating gives $g'(s) = 3 s \big(\sqrt{s^2 - 1} - A(s - t)\big)$. Note that $g'(s) = 0$ requires $s > t$ and $q(s) := (A^2 - 1) s^2 - 2 A^2 t s + (A^2 t^2 + 1) = 0$, whose reduced discriminant is $\Delta / 4 = A^2 t^2 - (A^2 - 1)$.
- If $\Delta \le 0$ (i.e., $t \le \sqrt{1 - A^{-2}}$), then $q(s) \ge 0$ for all $s > 1$; since $s > 1 > \sqrt{1 - A^{-2}} \ge t$, $A(s - t) > 0$ and $A^2(s - t)^2 - (s^2 - 1) = q(s) \ge 0$, whence $g'(s) \le 0$ for all $s > 1$. Thus $\sup_{s \ge 1} g(s) = g(1) \le 0$, giving $\psi_A(t) = \max(0, \sup_{s \ge 1} g(s)) = 0$.
- If $\Delta > 0$ (i.e., $t > \sqrt{1 - A^{-2}}$), the quadratic $q(s)$ has two real roots $s_-(t) < s_*(t)$ symmetric about the vertex $s_{\mathrm{v}} = \frac{A^2}{A^2 - 1} t$. Since $t > \sqrt{1 - A^{-2}} = \frac{\sqrt{A^2 - 1}}{A}$ and $A > 1$, we have $s_{\mathrm{v}} > \frac{A}{\sqrt{A^2 - 1}} > 1$ and $s_{\mathrm{v}} > t$, so $s_*(t) > s_{\mathrm{v}} > \max(1, t)$ always lies in $(1, \infty)$ with $s_*(t) > t$. Moreover, $g(s) \sim -(A - 1) s^3 \to -\infty$ as $s \to \infty$, and $q(s) > 0$ for $s > s_*(t)$, so $g'(s) < 0$ on $(s_*(t), \infty)$.
  - When $t \ge 1$: for $s \in (1, t]$, $A(s - t) \le 0 < \sqrt{s^2 - 1}$ so $g'(s) > 0$; for $s \in (t, s_*(t))$, $q(t) = 1 - t^2 \le 0$ implies $s_-(t) \le t < s < s_*(t)$, so $q(s) < 0$ and $g'(s) > 0$. Thus $g$ increases strictly on $[1, s_*(t)]$ and decreases on $[s_*(t), \infty)$, making $s_*(t)$ the unique global maximizer on $[1, \infty)$.
  - When $\sqrt{1 - A^{-2}} < t < 1$: $q(1) = A^2(1 - t)^2 > 0$ while $q(s_{\mathrm{v}}) = -\frac{\Delta}{4(A^2 - 1)} < 0$ with $s_{\mathrm{v}} > 1$, so $1 < s_-(t) < s_{\mathrm{v}} < s_*(t)$ (and $s_-(t) > t$ since $q(t) = 1 - t^2 > 0$ and $t < 1 < s_-(t)$). Hence $g'(s) < 0$ on $(1, s_-(t))$, $g'(s) > 0$ on $(s_-(t), s_*(t))$, and $g'(s) < 0$ on $(s_*(t), \infty)$. Therefore $\sup_{s \ge 1} g(s) = \max\big(g(1), g(s_*(t))\big)$. Because $g(1) \le 0$, taking the positive part eliminates the boundary value $s = 1$:
    $$
    \psi_A(t) = \max\!\big(0,\; \sup_{s \ge 1} g(s)\big) = \max\!\big(0,\; g(1),\; g(s_*(t))\big) = \max\!\big(0,\; g(s_*(t))\big).
    $$

This proves (1) for all $t \ge 0$. By the envelope theorem, at any point where $\psi_A(t) > 0$ (so $g(s_*(t)) > 0 \ge g(1)$), $\psi_A'(t) = \frac{3}{2} A (s_*(t)^2 - t^2) > 0$, proving (2). Finally, using $(s^2 - 1)^{3/2} \le s^3$ for $s \ge 1$,
$$
g(s) \le -(A - 1) s^3 + \frac{3}{2} A t s^2 - \frac{1}{2} A t^3,
$$
whose maximum over $s \ge 0$ is attained at $s = \frac{A}{A - 1} t$ with value $\left(\frac{A^3}{2(A-1)^2} - \frac{A}{2}\right) t^3 = \frac{A(2A-1)}{2(A-1)^2} t^3$, proving (3). $\square$

### 4.2 Proof of Theorem 3
Let $0 \le W \in L^{3/2}(\mathbb{R}^3)$ satisfy $\mu_1(W) \ge 1$ and $M = L_{0,3}^{\mathrm{sob}} \int_{\mathbb{R}^3} W^{3/2} dx \in [1, M_{\mathrm{thresh}})$. Let $f \ge 0$ be a nonnegative ground-state eigenfunction (or maximizing trial function) satisfying $\int |\nabla f|^2 \le \int W f^2$. By Hölder and sharp Sobolev,
$$
S_3 \|f\|_6^2 \le \|\nabla f\|_2^2 \le \int_{\mathbb{R}^3} W f^2 \le S_3 M^{2/3} \|f\|_6^2,
$$
so the relative Sobolev deficit of $f$ obeys
$$
1 - \frac{S_3 \|f\|_6^2}{\|\nabla f\|_2^2} \le 1 - M^{-2/3} < 1 - M_{\mathrm{thresh}}^{-2/3} = \eta_{\mathrm{cert}}.
$$
By Theorem 2(2), $d^2(f) < \delta_0$, i.e., after conformal transformation to $S^3$ so that $u = 1 + r \ge 0$ satisfies $\int r = \int \omega_j r = 0$ and $\rho = \frac{4}{3}\|r\|_{H^1(S^3)}^2 < \rho_0$, we have $M = \int_{S^3} \widetilde{W}^{3/2} d\mu$ where $\widetilde{W} := \frac{4}{3} W_{\mathrm{sph}} \ge 0$, and
$$
1 + \rho \le \int_{S^3} \widetilde{W} u^2\, d\mu \le M^{2/3} \|u\|_6^2.
$$
Set $U_2 := \|u\|_6^2$, so $\frac{1+\rho}{M^{2/3}} \le U_2 \le \big(1 + X(\rho, a)\big)^{1/3}$, and define the Hölder ratio $\theta := \frac{\int \widetilde{W} u^2}{M^{2/3} U_2} \ge \frac{1+\rho}{M^{2/3} U_2}$. Letting $X := \widetilde{W}^{1/2}$ and $Y := \gamma u^2$ with $\gamma := \frac{M^{1/3}}{U_2}$, we have $\int X^3 d\mu = \int Y^3 d\mu = M$ and $\int X^2 Y d\mu = \gamma \int \widetilde{W} u^2 d\mu = M \theta$, so
$$
\int_{S^3} \left(X^3 + \frac{1}{2} Y^3 - \frac{3}{2} X^2 Y\right) d\mu = \frac{3}{2} M (1 - \theta).
$$

Now fix any pair $(A, q)$ with $A > 1$ and $q > 0$ such that $\psi_A(q) = 0$, and set $\alpha := (\gamma / q)^2 = \frac{M^{2/3}}{q^2 U_2^2}$. Since $\widetilde{W} \le \alpha + (\widetilde{W} - \alpha)_+$ pointwise on $S^3$, Weyl's inequality and the sharp Sobolev inequality give
$$
\mu_2(W) = \mu_2\!\left(K_{\widetilde{W}}\right) \le \mu_2\!\left(K_\alpha\right) + \mu_1\!\left(K_{(\widetilde{W}-\alpha)_+}\right) \le \frac{\alpha}{5} + \left(\int_{S^3} (\widetilde{W} - \alpha)_+^{3/2}\, d\mu\right)^{2/3},
$$
where we used $\mu_2(K_1) = \frac{E_0}{E_1} = \frac{3/4}{15/4} = \frac{1}{5}$. Applying Proposition 4.1 pointwise with $x = X$ and $y = Y = q\sqrt{\alpha}(1+r)^2$ and integrating over $(S^3, d\mu)$ yields
$$
\int_{S^3} (\widetilde{W} - \alpha)_+^{3/2}\, d\mu
\le A \cdot \frac{3}{2} M (1 - \theta) + \alpha^{3/2} \int_{S^3} \psi_A\!\big(q(1+r)^2\big)\, d\mu.
$$
For any $w \ge 0$, let $C(A, q, w) := \sup_{r \ge -1} \frac{\psi_A(q(1+r)^2)}{w r^2 + r_+^6}$. Because $\psi_A(q) = 0$ and $\psi_A$ is non-decreasing, $\psi_A(q(1+r)^2) = 0$ for all $r \in [-1, r_0]$ for an explicit $r_0 > 0$; on $[r_0, R_{\max}]$ the supremum is enclosed via monotone interval arithmetic, and on $[R_{\max}, \infty)$ Proposition 4.1(3) yields the exact analytic bound $C_{\mathrm{tail}} = c_\infty(A) q^3 (1 + R_{\max}^{-1})^6$. Thus
$$
\int_{S^3} \psi_A\!\big(q(1+r)^2\big)\, d\mu \le C(A, q, w) \left(w \int r^2\, d\mu + \int r_+^6\, d\mu\right) \le C(A, q, w) \left(w\, b_2(\rho, a) + r_6(\rho, a)^6\right).
$$
Minimizing over a finite certified table of 24 free parameter pairs $(A, q)$ and weight grid $w$ and maximizing over all feasible $(\rho, a, U_2)$ via directed-rounding interval arithmetic on each of the 90 mass cells partitioning $[1, M_{\mathrm{thresh}})$ produces the 1-step upper bound $\Phi_{\mathrm{1step}}(M)$. Taking the pointwise minimum with the Ammann–Humbert / Frank–Gontier–Lewin rank-two bound $\Phi(M) \le (M/2)^{2/3}$ yields the certified piecewise upper bound $\Phi(M) \le \Phi_{\mathrm{cert}}(M) = \min(\Phi_{\mathrm{1step}}(M), (M/2)^{2/3})$: `verify.py` certifies $\Phi_{\mathrm{1step}}(M) < (M/2)^{2/3}$ strictly on the first 82 mass cells $[1, M_{\mathrm{strict}}]$ ($M_{\mathrm{strict}} = 1.04721575\dots$), and falls back to $(M/2)^{2/3}$ on the final 8 mass cells $[M_{\mathrm{strict}}, M_{\mathrm{thresh}})$ (cells 82–89) as well as for all $M \ge M_{\mathrm{thresh}}$. In Theorem 4 below, the limiting pair minimizing $M_1 + M_2$ subject to $\Phi_{\mathrm{cert}}(M_1) + \Phi_{\mathrm{cert}}(M_2) \ge 1$ occurs at cells $(I_{25}, I_{80})$, both strictly inside the 82-cell 1-step region. $\square$

### 4.3 Proof of Theorem 4
By density of smooth positive potentials on $S^3$ in $L^{3/2}(S^3)$ (and continuity of $\mu_3(W)$ in $L^{3/2}$), it suffices to consider smooth $W > 0$ on $S^3$ normalized so that $\mu_3(W) = 1$, and prove $M := L_{0,3}^{\mathrm{sob}} \int_{S^3} W^{3/2} d\sigma \ge M_*$.

Let $u_3 \in C^\infty(S^3)$ be an eigenfunction of $L_{S^3} u_3 = W u_3$ corresponding to $\mu_3(W) = 1$. Since the ground state $u_1$ is strictly positive everywhere on $S^3$ and $\int_{S^3} W u_1 u_3\, d\sigma = 0$, $u_3$ changes sign. By unique continuation for the smooth elliptic equation $(L_{S^3} - W)u_3 = 0$, the nodal set $\{u_3 = 0\}$ has measure zero. Let $\Omega_1, \dots, \Omega_m$ ($m \ge 2$) be the connected components of $\{u_3 \neq 0\}$. On each component $\Omega_k$, $v_k := u_3 \mathbf{1}_{\Omega_k} \in H^1(S^3) \setminus \{0\}$ satisfies $\langle v_k, L_{S^3} v_k \rangle = \int_{\Omega_k} W v_k^2\, d\sigma$, whence sharp Sobolev + Hölder yields
$$
M_k := L_{0,3}^{\mathrm{sob}} \int_{\Omega_k} W^{3/2}\, d\sigma \ge 1 \qquad (k = 1, \dots, m).
$$

- **Case 1 ($m \ge 3$):** Summing over $k = 1, \dots, m$ immediately yields $M = \sum_{k=1}^m M_k \ge m \ge 3 > M_*$.
- **Case 2 ($m = 2$):** Denote the two nodal domains by $\Omega_+ = \{u_3 > 0\}$ and $\Omega_- = \{u_3 < 0\}$, and set $W_\pm := W \mathbf{1}_{\Omega_\pm}$, with $M_\pm = L_{0,3}^{\mathrm{sob}} \int_{\Omega_\pm} W^{3/2}\, d\sigma \ge 1$ and $M_+ + M_- = M$. Because $W = W_+ + W_-$ almost everywhere, $K_W = K_{W_+} + K_{W_-}$. Moreover, the test functions $u_3^\pm = \max(\pm u_3, 0) \in H^1(S^3) \setminus \{0\}$ satisfy $\langle u_3^\pm, L_{S^3} u_3^\pm \rangle = \int W_\pm (u_3^\pm)^2$, so $\mu_1(W_\pm) \ge 1$.
  Applying Weyl's eigenvalue inequality to the sum of positive compact operators $K_W = K_{W_+} + K_{W_-}$ yields
  $$
  1 = \mu_3(W) \le \mu_2(W_+) + \mu_2(W_-) \le \Phi(M_+) + \Phi(M_-).
  $$
  Therefore
  $$
  M = M_+ + M_- \ge \inf\big\{ M_1 + M_2 : 1 \le M_1 \le M_2,\; \Phi_{\mathrm{cert}}(M_1) + \Phi_{\mathrm{cert}}(M_2) \ge 1 \big\}.
  $$
  Evaluating this infimum rigorously over all three cases ($M_1, M_2 \le M_{\mathrm{thresh}}$; $M_1 \le M_{\mathrm{thresh}} \le M_2$; and $M_1, M_2 \ge M_{\mathrm{thresh}}$) in `verify.py` certifies $M_* \ge 2.0540321098$.

Since $\ell_{0,3}^{(1)} = \ell_{0,3}^{(2)} = L_{0,3}^{\mathrm{sob}} \le \ell_{0,3}^{(3)}$ (Lemma 3.1 & Corollary 14 of `arXiv:2109.05984`), we have $L_{0,3}^{(3)} = \max(\ell_{0,3}^{(1)}, \ell_{0,3}^{(2)}, \ell_{0,3}^{(3)}) = \ell_{0,3}^{(3)} \le \frac{3}{M_*} L_{0,3}^{\mathrm{sob}}$, giving $L_{0,3}^{(3)} / L_{0,3}^{\mathrm{cl}} \le 6.74595417$, $L_{0,3}^{(3)} \le 0.11391802$, and $E_3(S^3)/E_1(S^3) = (3 L_{0,3}^{\mathrm{sob}} / \ell_{0,3}^{(3)})^{2/3} \ge M_*^{2/3} \ge 1.61586405$. $\square$

---

## 5. Proof of Theorem 5 and Non-Radial Numerical Audit on $S^3$

### 5.1 Proof of Theorem 5
Let $u_0(x) = (1 + |x|^2)^{-1/2}$ solve $-\Delta u_0 = V_0 u_0$ with $V_0(x) = \frac{3}{(1+|x|^2)^2}$, and put $u_k(x) := u_0(x - R x_k)$, $V_k(x) := V_0(x - R x_k)$. Exact elementary integration gives
$$
I_0 := \int_{\mathbb{R}^3} V_0 u_0^2\, dx = 12\pi \int_0^\infty \frac{r^2\, dr}{(1+r^2)^3} = \frac{3\pi^2}{4},
\qquad
I_1 := \int_{\mathbb{R}^3} V_0 u_0\, dx = 12\pi \int_0^\infty \frac{r^2\, dr}{(1+r^2)^{5/2}} = 4\pi.
$$
Hence $c_0 := \frac{I_1}{I_0} = \frac{16}{3\pi}$. For $j \neq k$, as $R \to \infty$:
$$
G_{jk} := \int_{\mathbb{R}^3} \nabla u_j \cdot \nabla u_k\, dx = \int_{\mathbb{R}^3} V_j u_j u_k\, dx = \frac{I_1}{R |x_j - x_k|} + O(R^{-2}) = I_0 \left(\frac{c_0}{R} A_{jk} + O(R^{-2})\right),
$$
while $G_{jj} = I_0$. For the potential matrix $M_{jk} := \int_{\mathbb{R}^3} V_R u_j u_k\, dx$:
- $M_{jj} = I_0 + \sum_{m \neq j} \int V_m u_j^2\, dx = I_0 + O(R^{-2})$ (since $u_j^2(x) \sim R^{-2}|x_j - x_m|^{-2}$ near $R x_m$ and $\int V_m = 3\pi^2 < \infty$);
- $M_{jk} = \int (V_j + V_k) u_j u_k\, dx + \sum_{m \neq j,k} \int V_m u_j u_k\, dx = 2 G_{jk} + O(R^{-2}) = I_0\left(\frac{2 c_0}{R} A_{jk} + O(R^{-2})\right)$.

Thus on $\mathcal{V}_R := \operatorname{span}\{u_1, \dots, u_N\}$,
$$
G^{-1} M = \left(I - \frac{c_0}{R} A + O(R^{-2})\right)\left(I + \frac{2 c_0}{R} A + O(R^{-2})\right) = I + \frac{c_0}{R} A + O(R^{-2}).
$$
For any $v \in \mathcal{V}_R^\perp$ (orthogonal in $\dot{H}^1$), $\langle u_j, K_{V_R} v \rangle_{\dot{H}^1} = \sum_{m \neq j} \int V_m u_j v\, dx = O(R^{-1}) \|v\|_{\dot{H}^1}$ (since $\|V_m u_j\|_{L^{6/5}} = O(R^{-1})$), while the top eigenvalue of $K_{V_R}$ restricted to $\mathcal{V}_R^\perp$ is $\frac{1}{5} + o(1)$ (separated from $1$ by the uniform spectral gap $\frac{4}{5}$). By Feshbach–Schur degenerate perturbation theory, the Schur complement shift is $O(R^{-2})$, so
$$
\mu_N(V_R) = 1 + \frac{c_0}{R} \lambda_{\min}(A) + O(R^{-2}) = 1 + \frac{16}{3\pi R} \lambda_{\min}(A) + O(R^{-2}).
$$
Since $\operatorname{Tr}(A) = 0$ and $A \neq 0$, $\lambda_{\min}(A) < 0$. Meanwhile, $V_0(x) = O(|x|^{-4})$ implies $\int_{\mathbb{R}^3} V_R^{3/2} dx = N \int V_0^{3/2} dx + O(R^{-3})$. Combining the two expansions gives the stated $O(R^{-1})$ repulsion formula. $\square$

### 5.2 Summary of Conformal $S^3$ Non-Radial Numerical Audit
To address PC-1622's entry point (*testing non-radial potentials numerically for counterexamples*), we implemented exact hyperspherical-harmonic and Jacobi-sector spectral solvers for $K_W = L_{S^3}^{-1/2} W L_{S^3}^{-1/2}$ directly on the compact 3-sphere $S^3$ (zero domain truncation error) and evaluated $R_N(W) := \frac{N \mu_N(W)^{3/2}}{L_{0,3}^{\mathrm{sob}} \int_{S^3} W^{3/2} d\sigma}$ across diverse non-radial families:
- **Constant $W \equiv 1$ on $S^3$:** $R_1 = 1.000000$, $R_5 = 5^{-1/2} = 0.447214$, $R_{14} = 0.351324$.
- **Conformal multi-lump clusters on $S^3$ ($L_{\max} = 8$, $\dim = 285$):** 2 antipodal ($R_2 \le 0.6837$), 3 great-circle ($R_3 \le 0.6574$), 4 regular tetrahedron ($R_4 \le 0.6454$), 4 great-circle square ($R_4 \le 0.5578$), 5-cell 4-simplex ($R_5 \le 0.6213$), 6 octahedron ($R_6 \le 0.5074$), 8 cross-polytope ($R_8 \le 0.4915$), 16 tesseract ($R_{16} \le 0.3604$); all approach $1^-$ only as bubbles separate ($\beta \to \infty$), confirming Theorem 5.
- **Ding's $O(2) \times O(2)$ odd nodal Yamabe solution ($L_{S^3} u = u^5$, $W = u^4$, solved to relative residual $2.13 \times 10^{-15}$):** normalized mass $L_{0,3}^{\mathrm{sob}} \int W^{3/2} d\sigma = 16.404625$, top eigenvalues $[4.0821, 1.1827 (\times 4), 1.0000, 0.7781 (\times 4)]$, $\max_{N \le 20} R_N = 0.502758$ (at $N=1$; $R_3 = 0.2352$).
- **Toroidal $SO(2) \times SO(2)$-invariant non-radial potentials on $S^3$ (rings, Clifford tori, step indicators, GPU gradient ascent over $121$ Jacobi sectors):** $\max R_N \le 0.8907$ across all tested profiles; unconstrained toroidal optimization gave $R_3 \le 0.4882$, $R_4 \le 0.3571$.

No non-radial counterexample with $R_N > 1$ was found in any tested symmetry class, consistent with the conjecture $L_{0,3} = L_{0,3}^{\mathrm{sob}}$.

---

## 6. Open Boundaries and Limitations

1. **Full conjecture ($L_{0,3} = L_{0,3}^{\mathrm{sob}}$):** Remains open for unrestricted non-radial potentials with $N_- \ge 3$. Our Theorem 4 narrows the gap for $N = 3$ from $[4.6188, 6.8469]$ to $[4.6188, 6.7460]$ in semiclassical units.
2. **Higher finite ranks ($N \ge 4$):** For $N = 4$, if $u_4$ has only two nodal domains, Weyl's inequality alone gives $\mu_4(W) \le \min(\mu_2(W_+) + \mu_3(W_-), \mu_3(W_+) + \mu_2(W_-))$, which currently remains above Lieb's universal bound $6.846856\, L_{0,3}^{\mathrm{cl}}$ because $\frac{4}{M_4} \ge \frac{4}{2.2}$ exceeds $6.85/4.62 = 1.482$. Extending sharp bounds to $N \ge 4$ or closing $N = 3$ all the way to $M_* = 3$ will likely require exploiting the coupled Euler–Lagrange system $W_* = (c \sum |f_j|^2)^2$ (Frank–Gontier–Lewin Theorem 3.3) or controlling the off-diagonal Birman–Schwinger block $K_{+-}$ directly.
3. **External results relied upon:** Theorem 2 uses Beckner's sharp fractional Sobolev inequality on $S^3$ (*Ann. of Math.* 138, 1993, Thm. 1) and the Dolbeault–Esteban–Figalli–Frank–Loss local-to-global continuous symmetrization flow (*Invent. Math.* 2025, `arXiv:2209.08651`, Thm. 3.1 & Prop. 4.1). Theorem 4 uses the rank-two bound $\ell_{0,3}^{(2)} = L_{0,3}^{\mathrm{sob}}$ of Ammann–Humbert (2006) and Frank–Gontier–Lewin (`arXiv:2109.05984`, Cor. 14). Every other step is self-contained and certified by `verify.py`.

---

## 7. References

- B. Ammann and E. Humbert, *The second conformal Yamabe invariant*, J. Funct. Anal. **235** (2006), 377–412.
- W. Beckner, *Sharp Sobolev inequalities on the sphere and the Moser–Trudinger inequality*, Ann. of Math. **138** (1993), 213–242.
- T. Carvalho Corso and T. Ried, *On a variational problem related to the Cwikel–Lieb–Rozenblum and Lieb–Thirring inequalities*, Comm. Math. Phys. **406** (2025), 50 (`arXiv:2403.04347`).
- J. Dolbeault, M. J. Esteban, A. Figalli, R. L. Frank, and M. Loss, *Sharp stability for Sobolev and log-Sobolev inequalities, with optimal dimensional dependence*, Invent. Math. (2025) (`arXiv:2209.08651`).
- R. L. Frank, *The Lieb–Thirring inequalities: Recent results and open problems*, Proc. Symp. Pure Math. **104** (2021) (`arXiv:2007.09326`).
- R. L. Frank, D. Gontier, and M. Lewin, *Optimizers for the finite-rank Lieb–Thirring inequality*, Amer. J. Math. (2025) (`arXiv:2109.05984`).
- V. Glaser, H. Grosse, and A. Martin, *Bounds on the number of eigenvalues of the Schrödinger operator*, Comm. Math. Phys. **59** (1978), 197–212.
- D. Hundertmark, P. Kunstmann, T. Ried, and S. Vugalter, *Cwikel's bound reloaded*, Invent. Math. **231** (2023), 111–167 (`arXiv:1809.05069`).
- E. H. Lieb, *Bounds on the eigenvalues of the Laplace and Schrödinger operators*, Bull. Amer. Math. Soc. **82** (1976), 751–753; *The number of bound states of one-body Schrödinger operators and the Weyl problem*, Proc. Symp. Pure Math. **36** (1980), 241–252.
- L. Read and M. R. Schulz, *The sharp one-dimensional Lieb–Thirring inequality for the sum of eigenvalues*, preprint (2026) (`arXiv:2609.10478`).
- L. Schimmer, *The state of the Lieb–Thirring conjecture*, in *The Physics and Mathematics of Elliott Lieb* (2022) (`arXiv:2203.06051`).
