# PC-1535: Critical One-Arm Decay and Polar Fourier–Bessel Decoupling for the Planar Random Plane Wave

This directory contains a rigorous partial result and record improvement toward **Physics Commons PC-1535** (*Polynomial decay of critical one-arm nodal-excursion probabilities for the planar random plane wave*).

## Summary of Main Results (`submission/solution.md`)

While the full critical conjecture $\mathbb{P}(\mathrm{Arm}_0(r, R)) \le c_1 (r/R)^{c_2}$ at $\ell = 0$ (and even $\lim_{R\to\infty}\mathbb{P}(\mathrm{Arm}_0(r, R)) = 0$) remains open, we establish five self-contained rigorous theorems for the planar Random Plane Wave ($K(x - y) = J_0(|x - y|)$):

1. **Theorem 1 (Exact Polar Fourier–Bessel Gaussian-Tail Sprinkled Decoupling):** Bypassing the absence of a spatial moving-average representation $f = q \star W$ (due to the singular spectral measure on $S^1$), we combine the exact polar Fourier–Bessel splitting $f = f_{\le M}^{(x_0)} + f_{> M}^{(x_0)}$, Poisson's integral tail bound, Sonin's Lyapunov monotonicity bound $J_m(\rho)^2 \le \frac{2}{\pi}\frac{\rho}{\rho^2 - m^2 + 1/4}$ ($m \ge 1, \rho > m$) and $J_0(\rho)^2 \le \frac{2}{\pi\rho}$, and Weber's Helmholtz mean-value bound ($\mathbb{E}[\sup_{B(1)} |g|] \le J_1(1)^{-1}\sup_{B(2)}\sqrt{\mathrm{Var}(g)}$) to prove an explicit, two-sided, inhomogeneous multi-shell Gaussian-tail decoupling inequality with outer variance $\le 3 M / R$ (decaying as $R^{-1}$) and exponentially small inner variance $\le 4 e^{-c_0 M}$.
2. **Theorem 2 (Stretched-Exponential Subcritical One-Arm Decay and Critical Threshold Concentration):** An inhomogeneous multi-shell peeling bootstrap ($\varepsilon(d) \propto (md)^{-1/2}$) with an overlapping squaring-anchor schedule ($m_k^{\mathrm{anc}} = 2a_k$, $a_{k+1} = a_k^2$) proves that for every $\ell < 0$, every fixed $\eta > 0$, and all $1 < r \le R/2$ ($R \ge 4$),
   $$\mathbb{P}\big(\mathrm{Arm}_\ell(r, R)\big) \le c_1(\ell, \eta)\exp\!\left(-c_2(\ell, \eta)\,\frac{R^{1/3}}{(\log R)^{4/3 + \eta}}\right)$$
   (and more sharply with the full cube-root inverse-sprinkling product loss retained as $\exp(-c_2(\ell) R^{1/3}(\log R)^{-4/3}\exp(-c_3(\ell) L_3(R)L_4(R)))$ where $L_3(R) := \log\log\log(e^{e^e} + R)$ and $L_4(R) := \log(e + L_3(R))$), establishing the first stretched-exponential subcritical connectivity decay for the RPW (improving `arXiv:2010.11770` Theorem 1.6's $e^{-c\sqrt{\log R}}$ and `arXiv:2302.06309` Example 2.6's $R^{-1/2}(\log R)^{2+\delta}$). Consequently, the critical annular threshold height $\mathrm{T}_{\mathrm{Circ}(r, R)}(f)$ (where $\mathbb{P}(\mathrm{Arm}_0(r, R)) = \mathbb{P}(\mathrm{T}_{\mathrm{Circ}(r, R)} > 0)$) satisfies the two-sided stretched-exponential concentration bound $\mathbb{P}(|\mathrm{T}_{\mathrm{Circ}(r, R)}| > \ell) \le c_1'(\ell, \eta)\exp(-c_2'(\ell, \eta) r^{1/3}/(\log r)^{4/3 + \eta})$ (and the sharper $L_3(r)L_4(r)$ product-loss bound) uniformly for all $R \ge 2r \ge 8$. Part (c) provides universal-constant finite-size-seed bounds on both the first bootstrap window (pure $\delta^{2/3}(a_1')^{2/3}(R/R_1)^{1/3}$ scaling) and all larger radii (explicitly retaining the multi-step $\delta$-dependence).
3. **Theorem 3 (Critical $\ell = 0$ Asymmetric Topological Mixing and Long-Rectangle Hard-Crossing Decay):** Eliminating inner sprinkling via Kac–Rice stability (`arXiv:2302.06309`, Proposition 3.10) yields $|\mathrm{Cov}(A_1, A_2)| \le C \min(r_2^2\sqrt{r_1 + \log R}, r_1^2\sqrt{r_2 + \log R}) R^{-1/2}\sqrt{\log R}$ at $\ell = 0$ (improving `arXiv:1811.08169` Corollary 1.2 by $\max(r_1, r_2)^{3/2}/\sqrt{\log R}$) and polynomial decay of critical hard crossings $\mathbb{P}(\mathrm{Cross}_0(L, a)) \le C(a^5/L + a^{5/2}L^{-1/2}\sqrt{\log(2+L)} + a^2 L^{-1/2}\log(2+L))$.
4. **Theorem 4 (Critical $\ell = 0$ Structural Identities):** Proves the ergodic equivalence between no critical percolation and $\inf_{r\ge 1}\sup_{R>r}\mathbb{P}(\mathrm{Circ}_0(r, R)) > 0$, the unconditional lower bound $\mathbb{P}(\mathrm{Arm}_0(r, R)) \ge (2\lceil R/r\rceil)^{-1}$ (so $c_2 \le 1$), exact first-chaos rotational orthogonality $\mathbb{E}[X_m\mathbf{1}_{\mathrm{Arm}_0}] = \mathbb{E}[Y_m\mathbf{1}_{\mathrm{Arm}_0}] = 0$ ($m \ge 1$), and deterministic circle-mean vanishing at zeros $j_{0, k}$ of $J_0$.
5. **Theorem 5 (Exact RKHS Capacity Threshold and Pointwise-Domination Sprinkling Barrier at $\ell = 0$):** Establishes the exact closed-form RKHS capacity $\mathrm{Cap}_{\mathrm{RPW}}(B(r)) = J_0(r)^{-2}$ for $0 \le r < j_{0,1}$ and $\infty$ for $r \ge j_{0,1} \approx 2.4048255577$ (sharpening `arXiv:2302.06309`, Example 3.6), proves mutual singularity of $f|_{\mathrm{Ann}(R, 2R)}$ conditioned on $f_{\le M}^{(0)}$ versus unconditional $f|_{\mathrm{Ann}(R, 2R)}$, proves the exact two-sided $R^{-1/2}$ supremum scaling of $f_{\le M}^{(0)}$ on $\mathrm{Ann}(R, 2R)$ for fixed $M$ (with no $\sqrt{\log R}$ factor), and shows that any pointwise-domination constant-shift sprinkling with tolerance $\eta \in (0, 1/2)$ requires $\varepsilon_2(R) \ge J_0(1) q_{1-\eta} R^{-1/2}$ (exiting any conjectural critical window $R^{-1/\nu}$ with $\nu < 2$).

## Directory Layout

- `submission/solution.md` — Full self-contained mathematical proofs of Theorems 1–5.
- `submission/verify.py` — Independent verification script (analytical bounds, explicit constants, squaring-anchor invariants, RKHS KKT check, two-sided $R^{-1/2}$ supremum check, Monte Carlo sanity & negative controls).
- `submission/check_output.txt` & `check_output.txt` — Verbatim output of running `verify.py` in a clean isolated directory under `python3 -u -B -I -W error`.
- `log.md` — Timestamped UTC research log.

## Reproducing the Verification

```sh
python3 -u -B -I -W error submission/verify.py
```

Requires `numpy` and `scipy`; runs in `< 1 s` and outputs `{"problem": "PC-1535", "status": "PASS", "checks_passed": 6, "checks_total": 6, ...}`.
