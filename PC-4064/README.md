# PC-4064 — Translation Invariance of Positive-Temperature Long-Range Riesz Equilibria in One and Two Dimensions (Revision 1)

## Result Summary

We prove that positional order cannot survive at any positive temperature $0 < \beta < \infty$ in classical neutral Riesz gases across **all target parameter ranges of PC-4064**:
- **$d = 1$ with $0 \le s < 1$** (1D log-gas $s = 0$ and 1D long-range Riesz gas $0 < s < 1$), and
- **$d = 2$ with $1 \le s < 2$** (2D $1/r$ classical electron layer $s = 1$ and 2D long-range Riesz gas $1 < s < 2$),

for **both equilibrium classes** under explicit, verified finite-volume and infinite-volume hypotheses:
- **Class (a)**: every subsequential bulk local limit (without translational averaging) of the neutral finite-$N$ canonical Gibbs measure in:
  - *Class (a1) hard-wall containers* of volume $N$ with macroscopic bulk observation point $D_N = \operatorname{dist}(0, \partial\Omega_N) \ge 3\varepsilon_0 N^{1/d}$: arbitrary measurable $\Omega_N \subset \mathbb{R}^d$ for $s > 0$, and single intervals $\Omega_N = [a_N, b_N]$ (or bounded-diameter unit-cell partitions) for $d = 1, s = 0$ (Remark 5.2 documents the odd-$N$ two-interval counterexample showing why disconnected exponentially separated containers are excluded for $s = 0$);
  - *Class (a2) macroscopically scaled one-cut confining potentials* $V_N(x) = N^{1-s/d} V(N^{-1/d}x)$ satisfying Peilen–Serfaty's full assumptions [PS25, (A1)–(A6) with $k = 5$ and (1.18) $w \in C^{5+\epsilon}$] (explicitly including the one-cut connected-support assumption (A6), and explicitly resolving Challenge #3502 by separating macroscopic confinement from unscaled microscopic pinning defects);
- **Class (b)**: every solution of the renormalized canonical DLR equations under the explicit non-stationary moment and discrepancy hypotheses proved sufficient in Theorems 1.1(2) and 1.2(2):
  - $d = 1, s = 0$: $(\mathrm{DLR}_{1,0})$ on $\Omega_{\mathrm{adm}}$ with $\sup_{|I|\ge 1} |I|^{-2}\mathbb{E}_{\mathbb{P}}[N_I^2] < \infty$;
  - $d = 1, 0 < s < 1$: $(\mathrm{DLR}_{1,s})$ with $\sup_x \mathbb{E}_{\mathbb{P}}[N_{[x,x+1]}^2] < \infty$ and $\sup_x \mathbb{E}_{\mathbb{P}}[\sum_{u\neq v\in\gamma\cap[x,x+1]} |u-v|^{-s}] < \infty$;
  - $d = 2, 1 < s < 2$: $(\mathrm{DLR}_{2,s})$ with $\sup_x \mathbb{E}_{\mathbb{P}}[N_{B_1(x)}^2] < \infty$ and uniform sub-critical disk number variance $\sup_x \mathbb{E}_{\mathbb{P}}[(N_{B_R(x)} - |B_R(x)|)^2] \le C R^{2\alpha}$ ($\forall R \ge 1$) for some $\alpha < 1 + \frac{s}{2}$ (strictly weaker than Poissonian variance $\alpha = 1$, without assuming stationarity or hyperuniformity).

## Core Method & Revision 1 Hardening

A unified **multiscale relative-entropy / telescoping Pinsker-derivative Mermin–Wagner proof**:
1. Drives the translation KL cost directly to **zero** ($O(L^{-s})$ for $d = 1, 0 < s < 1$; $O(1/M)$ across $M$ geometrically separated shells for $d = 1, s = 0$ and $d = 2, 1 \le s < 2$), avoiding Choquet extremal decomposition and settling the planar $1/r$ electron layer ($d = 2, s = 1$, which has no positive-temperature DLR formulation) directly in finite volume.
2. In $d = 2$, uses a multiscale **incompressible** Hamiltonian flow $v = \frac{1}{M}\sum_{k=1}^M \nabla^\perp(x_2 \chi(|x|/L_k))$ whose convective acceleration splits identically as $w = \sum_k (w_k^{(1)} + w_k^{(2)})$ with $\operatorname{div} w_k^{(1)} \equiv 0$ ($\mathbb{E}[\mathrm{Ani}_1(w_k^{(1)})] = 0$ identically by Gibbs/DLR integration by parts) and $\|\nabla w_k^{(2)}\|_\infty \le C M^{-2} L_k^{-2}$ (controlled at $O(1/M)$ by Rosenzweig–Serfaty localized commutator estimates).
3. **Revision 1 repairs:** (i) corrected Theorem 5.1(1) for $d = 1, s = 0$ (excluding disconnected odd-$N$ intervals, with Remark 5.2), included assumption (A6) in Class (a2), and proved the post-splitting interior-transport hard-wall fluctuation bound needed in Peilen–Serfaty Proposition 6.2 Step 2; (ii) replaced the broken $100^m L_0$ partition of unity in Proposition 4.3 Step 3 with an exact telescoping dyadic partition of unity covering all intermediate radii (including $10 L_k$); (iii) justified Section 4.5 via an exact integer-particle, uniformly bounded-density ($\|\mu_T\|_{L^\infty} = 1$), finite-energy far-annulus neutralization $(\widetilde{\gamma}_T, \mu_T)$ with uniform local truncated-energy control and $L^1(\mathbb{P})$ commutator convergence.

## Package Contents

- `submission/solution.md` — Complete rigorous proof covering all ranges ($d = 1, 0 \le s < 1$ and $d = 2, 1 \le s < 2$) and both equilibrium classes (a) and (b), plus Challenge #3502 resolution and sharpness controls.
- `submission/verify.py` — Standalone pure-Python 3 stdlib verification suite (8 check suites, zero third-party dependencies).
- `submission/check_output.txt` and `check_output.txt` — Exact stdout from running `verify.py` in a clean isolated temporary directory under `python3 -u -B -I -W error`.
- `log.md` — Chronological research, derivation, red-team audit, and Revision 1 log.
- `trace/` — Redacted AI trajectories (`trajectory.jsonl`, `redteam_trajectory.jsonl`).
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md` — Revision 1 issue update and point-by-point referee response.

## Reproduction

```sh
python3 -u -B -I -W error submission/verify.py
```

All 8 verification checks pass in `0.75 s` with zero warnings.
