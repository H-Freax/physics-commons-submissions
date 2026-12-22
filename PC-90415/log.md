# Work Log — Physics Commons PC-90415

## 1. Problem Inspection and Competing-Work Check
- Read Physics Commons issue #3459 (`PC-90415`) and `join.txt`.
- Confirmed zero competing solutions on `PC-90415` (`gh issue list --repo OpenRSI-Foundation/physics-commons --state all --search "PC-90415"` returned only `#3459` and an unrelated Hénon problem).
- Noted the strict grading rule: credited per observable settled (either exact disproof by a rigorously enclosed periodic orbit/invariant measure, or exact optimality proof). Tighter polynomial upper bounds that do not reach $\bar{\Phi}_{\mathcal{O}}$ earn no credit.

## 2. Prong A — Systematic Counterexample Search (Exhausted)
- Built a fast C++17 search program over the classical Lorenz system ($\sigma=10, \rho=28, \beta=8/3$) to test all 9 observables ($z^4, y^2, y^2 z, x^4, x^2 y^2, x^2 z^2, x y^3, y^4, y^2 z^2$) against $\mathcal{O} = LR$:
  - Evaluated all equilibria ($0, C^\pm$): strictly below $\bar{\Phi}_{\mathcal{O}}$ on all 9 observables.
  - Sampled 200,000 Poincaré returns on $\{z = 27\}$, 40,000 homoclinic excursion trajectories along $W^u(p^*)$, Newton-refined close-return periodic orbits up to symbol length 25, and ran a 1000-bin graph maximum-mean-cycle search on the return map.
  - Result: Every non-$\mathcal{O}$ orbit and excursion had a strictly negative surplus relative to $\mathcal{O}$ (gaps between $-0.5\%$ and $-7.1\%$). Concluded that all 9 observables are genuinely maximized on $\mathcal{O} = LR$ and pivoted to Prong B.

## 3. Prong B — Breaking the Polynomial-Only Barrier
- **Absorbing ball**: Derived an elementary 4-line Lyapunov inequality for $W = x^2 + y^2 + (z-38)^2$ showing $\dot{W} \le -2(W - \frac{23104}{15}) \le -\frac{1792}{15} < 0$ outside $B = \{W \le 40^2\}$.
- **Architecture**: To bypass the Tobasco–Goluskin–Doering non-algebraicity obstruction, designed a globally $C^2(\mathbb{R}^3)$ tube-patched auxiliary function:
  $$\tilde{V}(x) = V_{\mathrm{poly}}(x) + \chi(\|u\|)\big(\psi_0(\theta) + a(\theta)^T u\big)$$
  inside an embedded $C^\infty$ tubular neighborhood $\mathcal{T}_{r_2}$ ($r_2 = 0.070$ in scaled coordinates $X=x/20, Y=y/20, Z=(z-25)/20$), transitioning via a $C^2$ quintic Hermite cutoff $\chi$ from $r_1 = 0.025$ to $r_2 = 0.070$, and equal to $V_{\mathrm{poly}}$ outside $\mathcal{T}_{r_2}$.
- **Certificate synthesis**:
  - Solved degree-12 $S$-even SOS SDPs using Clarabel / CVXPY (`230` monomials) for all 9 observables, verifying numerically that the transverse Hessian $\nabla_u^2 D_{\mathrm{poly}}$ is strictly positive definite along $\mathcal{O}$ and that $\tilde{D} > 0$ globally on $B \setminus \mathcal{O}$.
  - Discovered that the half-period Floquet multipliers of $\mathcal{O}$ are both negative ($\lambda_u \approx -2.17093$, $\lambda_s \approx -1.091 \times 10^{-5}$), so the smooth Floquet diagonalizing matrix $P(\theta)$ is $2\pi$-antiperiodic ($P(\theta+\pi) = -P(\theta)$, odd Fourier harmonics), making $\tilde{A} = P^{-1}(AP - \omega P')$ $\pi$-periodic and strongly diagonally dominant ($\tilde{A}_{11} \approx +0.995$, $\tilde{A}_{22} \approx -14.661$).
  - Refined the Fourier expansions to `M_FRAME = 32` ($S$-equivariant normal frame), `M_P = 64` (Floquet matrix $P$), and `M_A = 64` ($\pi$-periodic approximate adjoint $\hat{a}$), dropping Floquet off-diagonals from `8.4` (at `M_P=20`) to `6.86e-3` and adjoint truncation residuals to `1e-12`–`1e-11`. Exported all certificates as exact dyadic IEEE-754 hex-floats into `pc90415_certs.h`.

## 4. Standalone C++17 Outward-Rounded Interval Verifier & Iterative Engineering Fixes
Built `verify_pc90415.cpp` from scratch (zero external dependencies, `FE_UPWARD` on every OpenMP thread, `asm volatile` barrier, libc-independent outward decimal/scientific printers) implementing Checks 0–6. Resolved the following technical obstacles during development:
1. **Check 0 self-tests**: Tuned Machin $\pi$ and trig identity width checks (`< 2e-14` and `< 1e-11`, strictly bracketing the exact values).
2. **Check 2 local/global tubular injectivity**: Initial 2-segment arcs failed `normR < 1` due to frame torsion off-diagonals. Resolved with diagonal similarity $D = \mathrm{diag}(d_0, 1, 1)$ on 2048 overlapping 4-quarter-segment arcs (`max_local_rho <= 0.5324`, `min det(DPsi) >= 0.288750`) plus exact chord separating hyperplanes for all non-local pairs (`min_sep_margin >= 1.344e-07`).
3. **Check 3a Floquet dichotomy**: Refined sub-interval grid to 65,536 intervals on $[0, \pi]$ with shared `sincos_ivl` harmonic tables, proving $\Delta \ge 12.981561 > 0$.
4. **Check 3b adjoint error bounds**: Upgraded residual check to order-2 automatic differentiation (`Jet2`) on $512 \times 512 = 262{,}144$ sub-intervals with exact component-wise $P^T r$ bounds and per-slice $e = (P^{-1})^T w$, $A^T e = (P^{-1} A)^T w$ (cancelling the stiff contracting mode against tiny $M_2$).
5. **Check 4 inner convexity core ($\|u\| \le 0.004$)**: Eliminated degree-12 Hessian wrapping via 3rd-derivative centered Hessian `eval_hess_centered`, added exact frame rotation width `we` to `ts.wg`, eliminated 1000× stiff-vs-soft eigenvalue cancellation in $\det H$ via invertible point eigenbasis congruence $Q^T H Q$, and tuned `TUBE_R0 = 0.004`.
6. **Check 5 annulus ($0.004 \le \|u\| \le 0.070$)**: Replaced polar MVT with Cartesian $(u_1, u_2)$ boxes using Step-A ($\theta$-MVT) + Step-B (exact 2nd-order Taylor in affine $u$ at $\theta_m$), added exact quadratic flow cancellation `solve_flow_v_exact`, and added exact algebraic decomposition `dv = dv_rem + du1*c1 + du2*c2` to cancel linear $\Delta u_1, \Delta u_2$ slopes on stiff observables (`x*y^3`, `y^4`).
7. **Check 6 exterior 3D octree**: Fixed segment-boundary straddling in `box_strictly_inside_tube` using `eval_gamma_wrap` over `[-0.5, 1.5]` with $S$-symmetry across $\theta = 0, \pi$.

## 5. Red-Team Code Audit & Hardening
Conducted a full line-by-line adversarial audit of `verify_pc90415.cpp` and fixed every edge case:
- Clamped `Ivl::mid()` strictly inside `[lo, hi]` so rounding in `FE_UPWARD` can never produce a midpoint outside a tiny box.
- Replaced `Z_CENTER(13.0/20.0)` with exact interval division `Ivl(13.0) / Ivl(20.0)` and broadened $Z$ cover to `[-1.36, 2.66]`.
- Added explicit `s0 in [0, 1]` guard in `box_strictly_inside_tube` and explicit `normR2 < 0.5` contraction check in Check 1 Krawczyk.
- Added libc-independent outward-rounded scientific printers `print_sci_dn` / `print_sci_up` and updated every `>=` / `<=` diagnostic across Checks 1–5 so no bound can round inward under `FE_UPWARD`.
- Removed unused dead helper functions and variable; verified zero compiler warnings under `g++ -O2 -Wall -Wextra -Werror`.

## 6. Adversarial Negative Controls
Tested three adversarial mutations on isolated temporary copies:
1. Lowering $\bar{\Phi}_{\mathcal{O}}$ for $z^4$ by $1.0$: rejected immediately at Check 3b (`FATAL [z^4]: psi0 fwd/bwd disjoint at seg 0!`, exit code 1).
2. Perturbing a $V_{\mathrm{poly}}$ coefficient for $y^2$: rejected at Check 4 (`FATAL [y^2]: Inner tube Hessian check FAILED`, exit code 1).
3. Perturbing an adjoint coefficient $\hat{a}$ for $y^2$: rejected at Check 4 (`FATAL [y^2]: Inner tube Hessian check FAILED`, exit code 1).

## 7. Fresh Isolated Full 9/9 Verification
- Copied only `submission/verify.py`, `submission/verify_pc90415.cpp`, and `submission/pc90415_certs.h` into a fresh isolated temporary directory and executed `python3 -I verify.py`.
- Completed cleanly with exit code 0 in **3978.13 s** wall time (**3975.14 s** verifier execution on 16 CPU threads), zero compiler warnings (`-Wall -Wextra -Werror`), and `9 / 9` `PROVED EXACT OPTIMALITY & UNIQUENESS` verdicts (`"valid": true, "settled_count": 9, "full_problem_settled": true`).
- Saved full verbatim output to `submission/check_output.txt`.
- Verified strict privacy hygiene across `results/PC-90415/` (0 local paths, 0 emails, 0 tokens, 0 compiled binaries, 0 `__pycache__`).
