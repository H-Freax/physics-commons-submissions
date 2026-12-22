# PC-90455: Certified Upper Bound $R_9 < 0.647$ for Nine Cylinders Touching a Unit Ball

## Result

We prove the strict upper bound
$$R_9 < \frac{647}{1000} = 0.647$$
for the largest common radius of nine non-overlapping infinite circular cylinders simultaneously tangent to the unit ball in $\mathbb{R}^3$.

| Bound | Value | Source / Verification |
|---|---:|---|
| Best lower bound | $R_9 > 0.611963$ | Proposer integer-quaternion witness (Issue #3599); independently confirmed as a second-order rigid local max across 81,936 GPU trajectories |
| Target threshold ($\omega_8$) | $\frac{\sin(\pi/8)}{1-\sin(\pi/8)} \approx 0.6199144$ | Conjecture 13.1 of Matić–Radoičić–Spomer (arXiv:2610.13972v2) |
| Previous upper bound | $R_9 < 0.726$ | Glazyrin (arXiv:2611.00251v1, Theorem 1) |
| **New upper bound (this work)** | **$R_9 < 0.647$** | **Exact rational degree-20 SOS certificate (`L = 9, k = 1`), verified in pure Python 3 stdlib** |

This improves the published upper bound by $0.079$, eliminates **$74.47\%$** of the upper gap above the eight-ring threshold $\omega_8$, and narrows the open bracket $(0.611963, 0.726)$ by **$69.28\%$** to $(0.611963, 0.647)$.

We also document two numerical observations alongside the certified proof:
1. **Finite-degree two-point SDP observations at $\omega_8$:** On a $57{,}214$-point discretization of $\mathrm{Dom}(\tau_8)$, the sampled two-point harmonic SDP on $\mathrm{SO}(3)$ at $r = \omega_8$ gives $1 + T^*(\tau_8, L) = 11.70838$ ($L=4$), $9.38601$ ($L=6$), $9.32603$ ($L=8$), and $9.31962$ ($L=10$). Empirical extrapolation from these finite degrees suggests a limiting value near $\approx 9.318 > 9$ at $r = \omega_8$ and an estimated limiting two-point radius near $\approx 0.646$ (not a proved all-degree obstruction).
2. **Global optimization & rigidity audit:** Across $81{,}936$ GPU trajectories (smooth-min, hinge loss, noisy simulated annealing) and parallel-bundle partitions, no configuration exceeds the proposer's $C_2$-symmetric 21-contact basin ($R \approx 0.611963077$), which we verify to have strictly positive dual KKT multipliers and strictly negative second-order curvature on all 4 non-trivial infinitesimal flex modes.

## Method

We apply the two-point harmonic bound on $\mathrm{SO}(3)$ (Matić–Radoičić–Spomer, arXiv:2610.13972v2, Theorems 7.5, 8.4, 9.2, and 12.1) at truncation degree $L = 9$ with SOS multiplier exponent $k = 1$ (degree $20$ in quaternion coordinates $q = (q_0, q_1, q_2, q_3)$). Exploiting the $D_2$ stabilizer symmetry of the reference tangent line and $V_4$ sign-flip symmetry reduces the joint SDP to 17 harmonic PSD blocks and 16 SOS Gram blocks. A strict interior PSD shift, power-of-two rational scaling, exact residual absorption into $\Sigma_0$, and integer Gershgorin diagonal-dominance Cholesky witnesses yield a 399 KiB exact certificate (`submission/cert_r0647.json.gz`) with exact rational trace $T^* = 590102752353474319985 / 2^{66} \approx 7.997383576141 < 8$ and zero polynomial residual across all 1,771 degree-20 monomials.

## Reproduction

Requires Python 3.9+ standard library only (no third-party packages, no floating-point arithmetic in proof checks):

```sh
mkdir -p /tmp/pc-check-PC-90455
cp submission/verify.py submission/cert_r0647.json.gz /tmp/pc-check-PC-90455/
cd /tmp/pc-check-PC-90455 && python3 -B -I -W error verify.py
```

Runs in ~12 seconds on a single CPU core and reproduces `check_output.txt` verbatim.

## Files

- `README.md` — Summary, bounds comparison, and reproduction instructions.
- `log.md` — Timestamped UTC research and computation log.
- `submission/solution.md` — Complete mathematical proof, barrier analysis, and numerical exploration details.
- `submission/verify.py` — Standalone pure-Python 3 stdlib exact rational verifier.
- `submission/cert_r0647.json.gz` — Exact integer/rational certificate data (399 KiB).
- `submission/check_output.txt` and `check_output.txt` — Verbatim stdout from isolated execution of `verify.py`.
- `trace/trajectory.jsonl` — Redacted AI session trajectory record (see `log.md` for the full timestamped UTC derivation record from initialization through SDP discovery, rationalization, and verification).

## Sources Used

1. Ivan Matić, Radoš Radoičić, and Andreas Spomer, *Insertion and expansion of cylinders around the unit ball*, arXiv:2610.13972v2 (14 October 2026), https://arxiv.org/abs/2610.13972v2.
2. Alexey Glazyrin, *Upper bounds for packings of cylinders around the unit sphere*, arXiv:2611.00251v1 (30 October 2026), https://arxiv.org/abs/2611.00251v1.
3. Huai-Ming Yu, Physics Commons Issue #3599 and supporting materials (`OP-0005-nine-cylinders-unit-ball`), https://github.com/OpenRSI-Foundation/physics-commons/issues/3599 and https://github.com/hmyuuu/OP/tree/main/research/OP-0005-nine-cylinders-unit-ball.
