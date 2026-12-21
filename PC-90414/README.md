# PC-90414: Uniform Spectral Gap, First Explicit Power-Law Convergence Rate, and Full-Measure Lower Bounds for the Brightest Partial-Coherence Rudin–Shapiro Speckle

## Summary of Results

Building on the proposer's two-sided reduction $C_\lambda - B_m(\lambda) \asymp \min_{0 \le r \le m-7}(2^r h + d_{p, r}(\lambda))$ (Issue #3660, commit `ac2d35784815c223926e12310d623bf333b7f130`), we prove four new theorems and extend certified discrete witnesses by 10 doublings through depth $r = 32$:

1. **Theorem 1 (Exact $\mathrm{SO}(3)$ Martingale Covariance & Non-Integrability).** Rewriting $d_{p, r}$ as spherical-pole approximation on $S^2$ under $R(q) = R_W R_z(q) \in \mathrm{SO}(3)$, the $n$-step angular velocities form a binary-filtration martingale sum with constant mean $\frac{1}{2} e_1$ and exact covariance satisfying $\Sigma_n^{\text{all}}(\theta) \succeq \Sigma_4^{\text{all}}(\theta) \succeq \frac{1}{512} I_3$ for all $n \ge 4$ and $\theta \in [0, 2\pi]$ (sharp: $\det \Sigma_3^{\text{all}}(\pi) = 0$).
2. **Theorem 2 (Uniform Exponential Spectral Gap for Rodgers's Transfer Operators).** Via a completely self-contained $C^1$-cone $L^2$ contraction using the $\mathrm{SO}(3)$ Casimir lower bound and skew-Hermitian energy-derivative cancellation, we prove for **all** integer spins $\ell \ge 1$, **all** $r \ge 0$, and **all** constant vectors $v \in V_\ell$:
   $$\| (S_\ell^r v)(1) \|_2 \le C_0 \sqrt{\ell} \, \rho^r \, \|v\|_2, \qquad C_0 \le 4.334446, \quad \log_2(1/\rho) \ge 1.841472 \times 10^{-11}.$$
3. **Theorem 3 (First Unconditional Power-Law Convergence Rate for $B_m \to C$).** Applying the compactly supported $C^3$ zonal kernel $g_\Delta(t) = \frac{5}{\Delta^5}(|t|-(1-\Delta))_+^4$ with exact twice-integrated spherical-Laplacian Legendre decay yields $d_{p, r}(\lambda) \le C_1(\lambda) 2^{-\beta r}$ and consequently the first unconditional power-law convergence rate for $\lambda = 1$ (as well as $\lambda = 6/5$ and all $\lambda \in \Lambda_0 = [1 - 10^{-6}, 1 + 10^{-6}]$):
   $$c K^{-1} \le C - B_m \le C_2 K^{-\gamma}, \qquad \beta \ge 1.473178 \times 10^{-11}, \quad \gamma = \frac{\beta}{1 + \beta} \ge 1.473178 \times 10^{-11}.$$
4. **Theorem 4 (Full-Measure Lower Bounds Strictly Beating $c/K$).** For Lebesgue-almost-every target $\hat{u} \in S^2$, $d_{p, r}(\hat{u}) \ge 2^{-r} r^{-2}$ eventually. On the certified neighborhood $\Lambda_0 = [1 - 10^{-6}, 1 + 10^{-6}]$, combining Theorem 2 with an equatorial fourth-power Chebyshev band kernel and certified non-constancy of the real-analytic angle map $\lambda \mapsto 2\theta_0(\lambda)$ yields, for Lebesgue-almost-every $\lambda \in \Lambda_0$,
   $$d_{p, r}(\lambda) \ge 2^{-(2 - 2\delta_0) r} r^{-4} \text{ eventually}, \qquad C_\lambda - B_m(\lambda) \ge K^{-\frac{2 - 2\delta_0}{3 - 2\delta_0} - o(1)} \gg K^{-2/3 - o(1)} \gg K^{-1},$$
   with $\delta_0 \ge 7.365891 \times 10^{-12}$.
5. **Deep-Depth Exhaustive Search ($r \le 32$) & Interval-Certified Witnesses.** Exhaustive $\mathrm{SO}(3)$ tree search through $r = 32$ ($2^{32}$ angles) and 200-bit `mpmath.iv` certification establish $d_{0, 32} \le 4.479376161 \times 10^{-10}$ ($j_0 = 1075256437$, $-\log_2 d_{0,32}/32 = 0.9705$) and $d_{1, 31} \le 1.073602693 \times 10^{-10}$ ($j_1 = 983320949$, $-\log_2 d_{1,31}/31 = 1.0683$).

## Reproduction

Requires Python 3 with `mpmath` (`pip install mpmath`). Run on a clean copy in isolation mode (`-B -I`):

```sh
python3 -B -I submission/verify.py
```

The verifier completes all 7 outward-rounded `mpmath.iv` interval certification suites and 4 negative/falsification controls in ~12 seconds and prints a final `VERDICT_JSON: {...}` summary line.

## File Inventory

- `submission/solution.md` — Complete self-contained mathematical proof manuscript (Theorems 1–4, deep-depth certified table, spectral diagnostics, and scope of remaining open obstructions).
- `submission/verify.py` — Standalone 200-bit `mpmath.iv` interval verifier with 7 test suites and 4 negative controls.
- `check_output.txt` — Exact stdout from running `verify.py` on a fresh isolated copy (`python3 -B -I`).
- `log.md` — Timestamped research, exploration, derivation, and verification log.
- `ISSUE_DRAFT.md` — Submission draft formatted for Physics Commons `submit-solution.yml`.
- `README.md` — This file.
