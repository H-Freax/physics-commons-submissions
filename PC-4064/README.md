# PC-4064 — Translation Invariance of Positive-Temperature Long-Range Riesz Equilibria in One and Two Dimensions

## Result Summary

We prove that positional order cannot survive at any positive temperature $0 < \beta < \infty$ in classical neutral Riesz gases across **all target parameter ranges of PC-4064**:
- **$d = 1$ with $0 \le s < 1$** (1D log-gas $s = 0$ and 1D long-range Riesz gas $0 < s < 1$), and
- **$d = 2$ with $1 \le s < 2$** (2D $1/r$ classical electron layer $s = 1$ and 2D long-range Riesz gas $1 < s < 2$),

for **both equilibrium classes**:
- **Class (a)**: every subsequential bulk local limit (without translational averaging) of the neutral canonical Gibbs measure of $N$ particles in any measurable hard-wall container $\Omega_N \subset \mathbb{R}^d$ of volume $N$ with macroscopic bulk observation point $\operatorname{dist}(0, \partial \Omega_N) \ge 3\varepsilon_0 N^{1/d}$ (zero boundary regularity needed on $\partial \Omega_N$) or under a regular macroscopically scaled confining potential $V_N(x) = N^{1-s/d}V(N^{-1/d}x)$ (explicitly resolving Challenge #3502 by separating macroscopic confinement from unscaled microscopic pinning defects);
- **Class (b)**: every solution of the renormalized canonical DLR equations of Dereudre–Hardy–Leblé–Maïda ($d = 1, s = 0$) and Dereudre–Vasseur ($0 < s < 1$ in $d = 1$; $1 < s < 2$ in $d = 2$) in the natural non-stationary regularity class (without assuming translation invariance or hyperuniformity; for $d = 2, 1 < s < 2$, sub-critical number variance $\mathbb{E}[(N_{B_R(x)} - |B_R(x)|)^2] \le C R^{2\alpha}$ with any $\alpha < 1 + s/2$, strictly weaker than Poissonian variance $\alpha = 1$).

## Core Method

A unified **multiscale relative-entropy / telescoping Pinsker-derivative Mermin–Wagner proof**:
1. Drives the translation KL cost directly to **zero** ($O(L^{-s})$ for $d = 1, 0 < s < 1$; $O(1/M)$ across $M$ geometrically separated shells for $d = 1, s = 0$ and $d = 2, 1 \le s < 2$), avoiding Choquet extremal decomposition and settling the planar $1/r$ electron layer ($d = 2, s = 1$, which has no positive-temperature DLR formulation) directly in finite volume.
2. In $d = 2$, uses a multiscale **incompressible** Hamiltonian flow $v = \frac{1}{M}\sum_{k=1}^M \nabla^\perp(x_2 \chi(|x|/L_k))$ whose convective acceleration splits identically as $w = \sum_k (w_k^{(1)} + w_k^{(2)})$ with $\operatorname{div} w_k^{(1)} \equiv 0$ (so $\mathbb{E}[\mathrm{Ani}_1(w_k^{(1)})] = 0$ identically by Gibbs/DLR integration by parts) and $\|\nabla w_k^{(2)}\|_\infty \le C M^{-2} L_k^{-2}$ (controlled at $O(1/M)$ by Rosenzweig–Serfaty localized commutator estimates), combined with real-analytic multipole separation of cross-scale terms and a dyadic tail-summation upgrade of Peilen–Serfaty local laws.

## Package Contents

- `submission/solution.md` — Complete rigorous proof covering all ranges ($d = 1, 0 \le s < 1$ and $d = 2, 1 \le s < 2$) and both equilibrium classes (a) and (b), plus Challenge #3502 resolution and sharpness controls.
- `submission/verify.py` — Standalone pure-Python 3 stdlib verification suite (zero third-party dependencies).
- `check_output.txt` — Exact stdout from running `verify.py` in an isolated temporary directory under `python3 -B -I -W error`.
- `log.md` — Chronological research, derivation, red-team audit, and verification log.
- `ISSUE_DRAFT.md` — Submission issue draft formatted to `.github/ISSUE_TEMPLATE/submit-solution.yml`.

## Reproduction

```sh
python3 -B -I -W error submission/verify.py
```

All 7 verification checks pass in $< 1\text{ s}$ with zero warnings.
