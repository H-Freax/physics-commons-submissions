# PC-643: Stationary Density vs Fixation Threshold for 2D Activated Random Walk

## Overview

This directory contains a rigorous partial resolution of Physics Commons problem **PC-643** (*Stationary density equals the fixation threshold for square-lattice activated random walk*).

For continuous-time activated random walk on $\mathbb{Z}^2$ with sleep rate $\lambda > 0$, absorbing square boxes $\Lambda_n = [-n, n]^2 \cap \mathbb{Z}^2$, stationary driven-dissipative law $\pi_n$, and infinite-volume fixation threshold $\zeta_c(\lambda)$, we prove:

1. **Unconditional Lower Bound & Lower-Tail Concentration (Theorem 1):**
   $\liminf_{n\to\infty} \mathbb{E}_{\pi_n}[S_n]/|\Lambda_n| \ge \zeta_c(\lambda)$ and $\mathbb{P}_{\pi_n}(S_n/|\Lambda_n| \le \zeta_c(\lambda) - \varepsilon) \to 0$ for all $\lambda > 0$ and $\varepsilon > 0$.
2. **Exact Sink-Reinjection Odometer Reduction, Polynomial Expected Odometer, and $\lambda$-Monotonicity (Theorem 2):**
   On $\{\mathcal{S}_V(\mathbf{1}_V) = \mathfrak{s}\mathbf{1}_A\}$, $m_{V, \mathbf{1}_V}(x) \ge m^{\mathrm{legal}}_{G_B, \mathbf{1}_A}(x)$ pointwise on the conservative sink-reinjection graph $G_B = V \cup \{\partial\}$ (with an explicit 4-site counterexample showing naive torus wrapping fails); $\mathbb{E}[M_{\Lambda_n}] \le 2(1+\lambda)(n+1)^2 |\Lambda_n|$; and $S_V(\lambda)$ is stochastically non-decreasing in $\lambda$.
3. **Exponential Upper-Tail Incompressibility, Strict Sub-Unit Stationary Density, and Asymptotic Density Equality on $\mathbb{Z}^2$ (Theorem 3 & Lemmas 3.1–3.3):**
   For every $\lambda > 0$, there exist $\rho_+(\lambda) < 1$ and $c(\lambda) > 0$ such that $\mathbb{P}_{\pi_n}(S_n/|\Lambda_n| \ge \rho_+(\lambda)) \le e^{-c(\lambda)|\Lambda_n|}$, yielding $0 < \zeta_c(\lambda) \le \liminf \mathbb{E}_{\pi_n}[S_n]/|\Lambda_n| \le \limsup \mathbb{E}_{\pi_n}[S_n]/|\Lambda_n| \le \rho_+(\lambda) < 1$. In the extreme sleep-rate limits, $\rho_+(\lambda) = \lambda|\ln\lambda|^a$ ($a = 2^{9/4}/(2^{1/4}-1)$) as $\lambda \to 0^+$ and $\rho_+(\lambda) = 1 - c_2/(\lambda\ln^2\lambda)$ as $\lambda \to \infty$, proving asymptotic density equality $\limsup_{n\to\infty}|\mathbb{E}_{\pi_n}[S_n]/|\Lambda_n| - \zeta_c(\lambda)| \to 0$ as $\lambda \to 0^+$ and $\lambda \to \infty$. Lemma 3.3 proves the high-sleep truncated-loop initialization $\mathcal{P}(0)$ uniformly across both $\operatorname{diam}_{\ell_\infty}(C) \le \sqrt{\eta n}$ and $\operatorname{diam}_{\ell_\infty}(C) > \sqrt{\eta n}$.
4. **Finite-Box Lower Bound & Dual Extreme-$\lambda$ Green's Function Laws (Theorem 4):**
   $\mathbb{E}_{\pi_n}[S_n]/|\Lambda_n| \ge p_{\mathfrak{s}} + \frac{2n}{2n+1}\frac{p_{\mathfrak{s}}p_{\mathfrak{j}}^2}{4}$ for all $n \ge 0$, and on any fixed finite $V$, $\lim_{\lambda\to 0^+}\mathbb{E}_{\pi_V}[S_V]/\lambda = \sum_x g_V(x,x)$ and $\lim_{\lambda\to\infty}\lambda(|V|-\mathbb{E}_{\pi_V}[S_V]) = \sum_x g_V(x,x)^{-1}$.
5. **Exact $2\times 2$ Rational Formula, 2D Superadditivity Cutset Obstruction, & Conditional Reduction (Sections 8 & 10):**
   Exact degree-12 rational formula for $\mathbb{E}_{\pi_{2\times 2}}[S_{2\times 2}]/4$ verified across all 6 $D_4$-orbits, analysis of the geometric cutset obstruction to extending Forien's 1D superadditivity proof to $\mathbb{Z}^2$, and Proposition 10.1 (exact conditional reduction requiring a uniform positive entropy gap above $\psi(k/N)$—or constant $b > \sup_{\theta \in [\mu,1]}\psi(\theta)$—at a single positive odometer cutoff $a_0 > 0$).

## Literature Note

Concurrent December 13, 2026 Zenodo preprints by Yitzchak Shmalo (DOI `10.5281/zenodo.25160335`, Theorem 1, and DOI `10.5281/zenodo.25160414`, Theorem 1, eq. (1.1)) state the wired lattice-cube density limit and volume-scale exponential concentration given that limit by a multiscale harmonic-extension method. Our submission provides independent, completely self-contained results via site-wise Sink-Reinjection odometer dominance and truncated-loop dormitory hierarchies, including unconditional volume-scale upper-tail incompressibility without assuming the cube density limit.

## Contents

- `submission/solution.md` — Complete self-contained mathematical proofs and literature audit.
- `submission/verify.py` — Pure Python standard library verification suite (7 checks; runs in `< 1 s` under `python3 -u -B -I -W error`).
- `submission/check_output.txt` & `check_output.txt` — Verbatim output from independent fresh-copy verification.
- `log.md` — Timestamped UTC research log.

## Reproducing the Verification

```sh
python3 -u -B -I -W error submission/verify.py
```
