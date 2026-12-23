# PC-4064 — Translation Invariance of Positive-Temperature Long-Range Riesz Equilibria in One and Two Dimensions (Partial Result, Revision 2)

## Result Summary

We prove a **partial result** on PC-4064 showing that positional order cannot survive at any positive temperature $0 < \beta < \infty$ across **both target parameter ranges**:
- **$d = 1$ with $0 \le s < 1$** (1D log-gas $s = 0$ and 1D long-range Riesz gas $0 < s < 1$), and
- **$d = 2$ with $1 \le s < 2$** (2D $1/r$ classical electron layer $s = 1$ and 2D long-range Riesz gas $1 < s < 2$),

for **both equilibrium classes** under explicit, verified finite-volume and infinite-volume hypotheses:
- **Class (a)** (every subsequential bulk local limit without translational averaging):
  - *Class (a1) hard-wall containers* of volume $N$ with **macroscopic** bulk observation point $D_N = \operatorname{dist}(0, \partial\Omega_N) \ge 3\varepsilon_0 N^{1/d}$: arbitrary measurable $\Omega_N \subset \mathbb{R}^d$ for $s > 0$, and single intervals $\Omega_N = [a_N, b_N]$ (or bounded-diameter unit-cell partitions) for $d = 1, s = 0$ (Remark 5.2 documents the odd-$N$ two-interval counterexample showing why disconnected exponentially separated containers are excluded for $s = 0$);
  - *Class (a2) macroscopically scaled one-cut confining potentials* $V_N(x) = N^{1-s/d} V(N^{-1/d}x)$ (the exact unit-density blow-up of macroscopic $N V(y)$ under Peilen–Serfaty's canonical temperature scaling $\beta N^{-s/d}$; Remark 1.2) satisfying Peilen–Serfaty's full one-cut assumptions [PS25, (A1)–(A6) with $k = 5$ and (1.18) $w \in C^{5+\epsilon}$] (explicitly resolving Challenge #3502);
- **Class (b)** (solutions of the renormalized canonical DLR equations under explicit non-stationary moment and discrepancy hypotheses):
  - $d = 1, s = 0$: $(\mathrm{DLR}_{1,0})$ on $\Omega_{\mathrm{adm}}$ with $\sup_{|I|\ge 1} |I|^{-2}\mathbb{E}_{\mathbb{P}}[N_I^2] < \infty$;
  - $d = 1, 0 < s < 1$: $(\mathrm{DLR}_{1,s})$ with $\sup_x \mathbb{E}_{\mathbb{P}}[N_{[x,x+1]}^2] < \infty$ and $\sup_x \mathbb{E}_{\mathbb{P}}[\sum_{u\neq v\in\gamma\cap[x,x+1]} |u-v|^{-s}] < \infty$;
  - $d = 2, 1 < s < 2$: $(\mathrm{DLR}_{2,s})$ with $\sup_x \mathbb{E}_{\mathbb{P}}[N_{B_1(x)}^2] < \infty$ and uniform sub-critical disk number variance $\sup_x \mathbb{E}_{\mathbb{P}}[(N_{B_R(x)} - |B_R(x)|)^2] \le C R^{2\alpha}$ ($\forall R \ge 1$) for some $\alpha < 1 + \frac{s}{2}$ (weaker than Poissonian variance $\alpha = 1$, without assuming stationarity or hyperuniformity).

**Open scope beyond this partial result:** diverging submacroscopic hard-wall reference distances $D_N = o(N^{1/d})$ (e.g. $D_N = \sqrt{N}$ in a length-$N$ interval), multi-cut confining potentials violating [PS25, (A6)], and DLR solutions outside the moment/discrepancy classes $\mathcal{R}_{1,0}, \mathcal{R}_{1,s}, \mathcal{R}_{2,s}$.

## Core Method & Revision 2 Hardening

A unified **multiscale relative-entropy / telescoping Pinsker-derivative Mermin–Wagner proof**:
1. Drives the translation KL cost directly to **zero** ($O(L^{-s})$ for $d = 1, 0 < s < 1$; $O(1/M)$ across $M$ geometrically separated shells for $d = 1, s = 0$ and $d = 2, 1 \le s < 2$), avoiding Choquet extremal decomposition and settling the planar $1/r$ electron layer ($d = 2, s = 1$) directly in finite volume.
2. In $d = 2$, uses a multiscale **incompressible** Hamiltonian flow $v = \frac{1}{M}\sum_{k=1}^M \nabla^\perp(x_2 \chi(|x|/L_k))$ whose convective acceleration splits identically as $w = \sum_k (w_k^{(1)} + w_k^{(2)})$ with $\operatorname{div} w_k^{(1)} \equiv 0$ ($\mathbb{E}[\mathrm{Ani}_1(w_k^{(1)})] = 0$ identically by Gibbs/DLR integration by parts) and $\|\nabla w_k^{(2)}\|_\infty \le C M^{-2} L_k^{-2}$ (controlled at $O(1/M)$ by Rosenzweig–Serfaty localized commutator estimates).
3. **Revision 2 repairs:** (i) replaced the additive map $\mathrm{Id} + t\psi$ in Theorem 5.1(2) with the exact Moser flow $\Psi_u$ pushing $\mu_0$ onto the linear path $\mu_u = \mu_0 + u\nu_{\mathrm{loc}}$ (eliminating the $g_s * r_t$ and $\nabla\varphi_{\mathrm{loc}}\cdot\psi$ terms identically, proving exact uniform finite-$t$ remainder control via FTC + [PS25, Proposition 3.9] + $\mathrm{Ani}_1$, and using the exact restricted expectation $\mathbb{E}[\exp(\cdots)\mathbf{1}_{\mathcal{G}}]$ with explicit complement accounting); (ii) controlled the jump discontinuity of $\mathbf{1}_{\{|y|\ge T\}}$ at $|y| = T$ in Section 4.5(i) via the $L^1$ translation bound $\|f_T(\cdot - h) - f_T\|_{L^1} \le C r T^{-s}$ and dyadic telescoping with any $a \in (\max(1, \alpha), 1 + s/2)$, yielding $\mathbb{E}[|\nabla h_{\mathrm{tail}, T}|^2] = O(T^{2(a-s-1)})$ uniformly over $R \le T/32$; (iii) aligned the claim honestly to `partial result`, explicitly reconciling the $N^{1-s/d}$ unit-density blow-up scaling with the record's macroscopic $N$ scaling (Remark 1.2) and accounting for macroscopic bulk distance $D_N \ge 3\varepsilon_0 N^{1/d}$, one-cut (A6), and DLR hypotheses.

## Package Contents

- `submission/solution.md` — Complete rigorous proof covering both target parameter ranges ($d = 1, 0 \le s < 1$ and $d = 2, 1 \le s < 2$) and both equilibrium classes under the stated hypotheses, plus Challenge #3502 resolution and sharpness controls.
- `submission/verify.py` — Standalone pure-Python 3 stdlib verification suite (9 check suites, zero third-party dependencies).
- `submission/check_output.txt` and `check_output.txt` — Exact stdout from running `verify.py` in a clean isolated directory under `python3 -u -B -I -W error`.
- `log.md` — Chronological research, derivation, red-team audit, Revision 1, and Revision 2 log.
- `trace/` — Redacted AI trajectories (`trajectory.jsonl`, `redteam_trajectory.jsonl`).
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md` — Revision 2 issue update and point-by-point referee response.

## Reproduction

```sh
python3 -u -B -I -W error submission/verify.py
```

All 9 verification checks pass in `0.53 s` with zero warnings.
