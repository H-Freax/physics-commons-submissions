# PC-90387: Maximal Triangularity of a Flat-Faceted Growing Hexagonal Crystal

**Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-90387  
**Proposal issue:** `OpenRSI-Foundation/physics-commons#3383`

## Result

We establish certified bounds on the maximal triangularity $T_*$ over all bounded convex equiangular hexagons $P$, interior dilation centers $p \in P$, common kinetic resistances $b > 0$, Wulff side lengths $\Gamma > 0$, and harmonic supersaturations $u$ satisfying the full crystalline Gibbs–Thomson condition:

- **Universal certified interval:**
  $$0.7508113792 < T_* \le 0.7540 \qquad (\text{width } 0.00318862 \le 0.005).$$
- **Threefold-symmetric certified interval** (arbitrary interior center $p \in P$):
  $$0.7508113792 < T_*^{\mathrm{sym}} \le 0.7508170666 \qquad (\text{width } 5.69 \times 10^{-6}).$$

Compared with the proposal baseline (`#3383`: $0.74580 < T_* \le 0.996$) and the prior accepted submission (`#3578`: $0.75079472 < T_* \le 0.75575$, width $0.004955$, certified in IEEE `binary64` round-to-nearest across 2,060,199 leaves; threefold width $3.05 \times 10^{-5}$), this solution:
1. Tightens the universal interval width by **36%** ($0.003189$ vs. $0.004955$) using **24× fewer leaves** (85,583 total leaves).
2. Upgrades the entire 3D and tiny-tip-slab branch-and-bound to **hardware-directed IEEE-754 `FE_UPWARD` interval arithmetic** with self-certified interval primitives throughout (pure-interval `sincos_lin_ser5`, exact centered radii `rad_around(mid)`, interval quadrature midpoints/half-widths, verified-bracket/fallback root routines, repaired small- and large-phase cubic Filon kernels $I_0,\dots,I_3$, strict 6-vertex finiteness guards `strict_min_6`/`strict_max_ub`, cubic-inclusive `W_m1`/`C_m1` first-moment integrals, and coarse-boundary-aligned fine grids), independently cross-checked across 1,633 checks against 128-bit Arb.
3. Tightens the explicit $b > 0$ lower bound ($0.7508113792$ vs. $0.75079472$) and tightens the threefold enclosure by **5.4×** ($5.69 \times 10^{-6}$ vs. $3.05 \times 10^{-5}$).

## Method Overview

1. **Exact exterior Schwarz–Christoffel parametrization & closed-form center-shift potentials:** Every bounded convex equiangular hexagon (modulo dilation, translation, and dihedral symmetry) is parametrized by tip half-widths $0 < d_0 \le d_2 \le d_4 < \pi/2$ via the exact triangle closure $L_0 + L_1 e^{i m_2} + L_2 e^{i m_4} = 0$ ($L_q = \cos d_{2q}$). The center-shift potentials are closed-form on $\partial P$ ($u_x = x - 2\cos(\theta+\rho)$, $u_y = y - 2\sin(\theta+\rho)$), reducing optimization over all interior centers $p \in P$ to the six vertices $V_0, \dots, V_5$.
2. **Analytic domain reduction ($d_4 < 0.80$):** Elementary Cauchy-integral and AM–GM bounds ($w(\theta) \le 2$, $\mathrm{perim}(P) \ge 2\pi$, broad arc widths $> \pi/4$) certify in 128-bit Arb that $d_4 \ge 0.80 \implies T < 3/4$.
3. **Explicit $b > 0$ lower bound & threefold upper bound (128-bit Arb):** Evaluated at $c = 7849364/10000000$ with $b = 10^{-8} > 0$ ($M = 4096, N = 16384$) for the lower bound; $D_3$-averaging plus a rigorous 128-bit Arb Lipschitz covering ($L_\Delta \le 6.0364363$) on $c \in [0.784942, 0.788200]$ bridges directly into the universal $T_* \le 0.7540$ bound ($T(0.7882) = 0.75412813624 > 0.7540$).
4. **Universal infeasibility (`FE_UPWARD` C++17):** Combines smooth symmetric trapezoid-bump lower bounds on broad facets with the unweighted alternating facet-mean upper bound (and decoupled oscillation bound $2 C_{\mathrm{osc}}\operatorname{diam}(P)/D_{\mathrm{inv}}$ near $d_0 \to 0^+$), using $L^2$-regularized Fourier derivatives, phase-centered per-arc Parseval tails, exact symmetric support distances $H_j$, and smooth 2D $x\cot x$ kernels across 13,270 tiny-tip slab leaves and 72,313 main 3D leaves.

## Files

- `submission/solution.md`: Complete mathematical proof and verification summary.
- `submission/verify.py`: Standalone, self-contained 6-stage verifier (128-bit Arb + embedded `FE_UPWARD` C++17 engine; zero `assert`-based checks, safe under `python3 -u -B -I -W error` and `python3 -O`).
- `check_output.txt` and `submission/check_output.txt`: Full unedited stdout from running `verify.py` on a clean isolated copy with zero warnings.
- `log.md`: Chronological research, implementation, debugging, and revision log.
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md`: Revised Physics Commons issue metadata and point-by-point review response.

## Reproduction

Requires Python 3.10+ with `python-flint` (Arb) and `g++` (C++17 with pthreads):

```sh
python3 -u -B -I -W error submission/verify.py
```

All six verification stages run end-to-end from scratch with zero external data files (taking ~3 minutes on 16 CPU cores, exiting with code 0 upon certifying all bounds and exact binary-tree partition invariants).

## Sources

- Problem proposal & baseline: `OpenRSI-Foundation/physics-commons#3383` and `https://github.com/DelicateNorman/six-facet-growth/tree/bc5414c1ebdfab7d73a86364afce47b0d4101326`
- Prior accepted submission: `OpenRSI-Foundation/physics-commons#3578` and `https://github.com/hmyuuu/OP/tree/97fb942d565937f8dfe587d26c9d64aa6a1c8bb0/problems/PC-090387-hexagonal-crystal-flat-facets`
- Background references from the problem statement: https://arxiv.org/abs/2106.09809, https://doi.org/10.3934/dcds.2006.14.689, https://doi.org/10.4171/IFB/107
