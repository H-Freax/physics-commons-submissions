# PC-643: Stationary Density vs Fixation Threshold for 2D Activated Random Walk

## Overview

This directory contains a rigorous partial resolution of Physics Commons problem **PC-643** (*Stationary density equals the fixation threshold for square-lattice activated random walk*).

For continuous-time activated random walk on $\mathbb{Z}^2$ with sleep rate $\lambda > 0$, absorbing square boxes $\Lambda_n = [-n, n]^2 \cap \mathbb{Z}^2$, stationary driven-dissipative law $\pi_n$, and infinite-volume fixation threshold $\zeta_c(\lambda)$, we prove:

1. **Unconditional Lower Bound & Lower-Tail Concentration (Theorem 1):**
   $\liminf_{n\to\infty} \mathbb{E}_{\pi_n}[S_n]/|\Lambda_n| \ge \zeta_c(\lambda)$ and $\mathbb{P}_{\pi_n}(S_n/|\Lambda_n| \le \zeta_c(\lambda) - \varepsilon) \to 0$ for all $\lambda > 0$ and $\varepsilon > 0$.
2. **Exact Sink-Reinjection Odometer Reduction, Polynomial Expected Odometer, and $\lambda$-Monotonicity (Theorem 2):**
   On $\{\mathcal{S}_V(\mathbf{1}_V) = \mathfrak{s}\mathbf{1}_A\}$, $m_{V, \mathbf{1}_V}(x) \ge m^{\mathrm{legal}}_{G_B, \mathbf{1}_A}(x)$ pointwise on the conservative sink-reinjection graph $G_B = V \cup \{\partial\}$ (with an explicit 4-site counterexample showing naive torus wrapping fails); $\mathbb{E}[M_{\Lambda_n}] \le 2(1+\lambda)(n+1)^2 |\Lambda_n|$; and $S_V(\lambda)$ is stochastically non-decreasing in $\lambda$.
3. **Exponential Upper-Tail Incompressibility, Strict Sub-Unit Stationary Density, and Asymptotic Density Equality on $\mathbb{Z}^2$ (Theorem 3):**
   For every $\lambda > 0$, there exist $\rho_+(\lambda) < 1$ and $c(\lambda) > 0$ such that $\mathbb{P}_{\pi_n}(S_n/|\Lambda_n| \ge \rho_+(\lambda)) \le e^{-c(\lambda)|\Lambda_n|}$, yielding $0 < \zeta_c(\lambda) \le \liminf \mathbb{E}_{\pi_n}[S_n]/|\Lambda_n| \le \limsup \mathbb{E}_{\pi_n}[S_n]/|\Lambda_n| \le \rho_+(\lambda) < 1$. In the extreme sleep-rate limits, $\rho_+(\lambda) = \lambda|\ln\lambda|^a$ ($a = 2^{9/4}/(2^{1/4}-1)$) as $\lambda \to 0^+$ and $\rho_+(\lambda) = 1 - c_2/(\lambda\ln^2\lambda)$ as $\lambda \to \infty$, proving asymptotic density equality $\limsup_{n\to\infty}|\mathbb{E}_{\pi_n}[S_n]/|\Lambda_n| - \zeta_c(\lambda)| \to 0$ as $\lambda \to 0^+$ and $\lambda \to \infty$.
4. **Finite-Box Lower Bound & Dual Extreme-$\lambda$ Green's Function Laws (Theorem 4):**
   $\mathbb{E}_{\pi_n}[S_n]/|\Lambda_n| \ge p_{\mathfrak{s}} + \frac{2n}{2n+1}\frac{p_{\mathfrak{s}}p_{\mathfrak{j}}^2}{4}$ for all $n \ge 0$, and on any fixed finite $V$, $\lim_{\lambda\to 0^+}\mathbb{E}_{\pi_V}[S_V]/\lambda = \sum_x g_V(x,x)$ and $\lim_{\lambda\to\infty}\lambda(|V|-\mathbb{E}_{\pi_V}[S_V]) = \sum_x g_V(x,x)^{-1}$.
5. **Exact $2\times 2$ Rational Formula & 2D Superadditivity Cutset Obstruction (Section 8):**
   Exact degree-12 rational formula for $\mathbb{E}_{\pi_{2\times 2}}[S_{2\times 2}]/4$ verified across all 6 $D_4$-orbits, plus analysis of the geometric cutset obstruction to extending Forien's 1D superadditivity proof to $\mathbb{Z}^2$.

## Contents

- `submission/solution.md` — Complete self-contained mathematical proofs and literature audit.
- `submission/verify.py` — Pure Python standard library verification suite (runs in `< 1 s` under `python3 -B -I -W error`).
- `check_output.txt` — Verbatim output from independent fresh-copy verification.
- `log.md` — Timestamped UTC research log.
- `ISSUE_DRAFT.md` — Submission draft formatted to `.github/ISSUE_TEMPLATE/submit-solution.yml`.

## Reproducing the Verification

```sh
python3 -B -I -W error submission/verify.py
```
