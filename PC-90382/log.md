# Research Log — PC-90382 (Seven-Exposure MINFLUX Sixfold Symmetry Threshold)

Date: 2026-12-19

## 1. Initial Inspection & Environment Setup

- Inspected `OpenRSI-Foundation/physics-commons` issue #3403 (`PC-90382`) via `gh issue view 3403` and confirmed no prior solution submissions via `gh issue list --state all --search "PC-90382"`.
- Cloned the proposer's pinned companion repo (`DelicateNorman/minflux-scan-symmetry` at commit `13de353f47a85097b2095b502a3232df3e69f658`) into `/tmp/proposer-repo` and read `proof.md`, `verify.py`, `audit.py`, and `log.md`.
- Best known certified result from issue #3403: $0.002 \le a_* < 1.6$ (lower bound via complex Cauchy bound $e_a = 17000 a^2$ + rotational projection; upper bound via unweighted $L^2$ Gram ceiling $B(1.6) < 0.0511$ and smooth threefold witness $w e^{-1.2 i r^2 \sin(3\theta)}$ giving $> 0.05232$).
- Created isolated Python 3.12.16 virtual environment at `/tmp/pc90382-venv` with `numpy 2.5.5`, `scipy 1.18.1`, `mpmath 1.3.0`, `sympy 1.14.0`, and `python-flint 0.9.0` (Arb).

## 2. Numerical Discovery of the Transition Mechanism

- **Initial sweep (`/tmp/explore.py`):** Swept $a \in [0.2, 1.8]$ on a $20 \times 72$ polar grid using exact Pontryagin / Frank-Wolfe optimization in each sector $m = 0, 1, 2, 3$ and unconstrained optimization. Found $A(a) = B_1(a)$ up to $a = 1.40$ and a sharp jump at $a = 1.50$ ($B_1(1.50) = 0.058932$, $A(1.50) = 0.062691$) and $a = 1.60$ ($B_1(1.60) = 0.048533$, $A(1.60) = 0.064199$, much higher than the proposer's smooth witness $0.05232$).
- **Structure & continuation (`/tmp/probe_transition.py`, `/tmp/zoom_c3_and_global.py`):**
  - Angular Fourier spectrum of the winning asymmetric pupil at $a = 1.60$: 100% in sectors $1$ and $4$ ($0.616$ in sector 1, $0.384$ in sector 4; dominant harmonics $n = +1$ and $n = -2$), equal vertex intensities $|g_j|^2 = 0.091241$, isotropic Fisher matrix.
  - Exact infinite-dimensional $L^\infty$ second-variation stability spectrum (`/tmp/analyze_exact.py`, 1.27s): computed the exact Rayleigh ratio $\sup Q_a(i P^* v, i P^* v) / \int |\Psi^*| v^2\,d\lambda$ subject to dark and first-order isotropy constraints. Confirmed trivial global-phase eigenvalue $1.000000$ at all $a$, and found the first nontrivial instability crosses $1.0$ at $a_{\mathrm{bif}} \approx 1.47065$, 100% in the threefold $m \equiv 3 \pmod 6$ channel.
  - Backward continuation of the $C_3$ branch on a $48 \times 180$ grid revealed a **subcritical (first-order) transition**: the $C_3$ branch overtakes $B_1(a)$ at $a_* \approx 1.461569$ (`a=1.46160: B1=0.06294391553, C3=0.06294643960`; `a=1.46155: B1=0.06294912476, C3=0.06294760474`), strictly before $a_{\mathrm{bif}} \approx 1.47065$.
  - Global unconstrained search (`/tmp/global_search.py`, 51 diverse starts per radius including mixed-sector, half-moon, quadrant, ring-vortex, and random 18-complex-parameter Pontryagin dual initializations) across $a \in [0.3, 1.462]$ recovered $B_1(a)$ at every radius $\le 1.460$ and the $C_3$ branch at $1.462$.

## 3. Topological Vortex-Triplet Witness & Upper-Bound Certification

- **Failed attempt (smooth phase):** Fitting smooth phase modulations $w \exp(-i\sum c_{p,m} r^p \sin(m\theta))$ at $a = 1.462$ failed to beat $B_1(1.462)$ (`max = 0.06290219 < 0.06290224`) because smooth phase masks are topologically locked to winding number $+1$ on every circle.
- **Topological breakthrough:** Inspecting radial Fourier profiles of the optimal $C_3$ pupil showed $|c_1(r)|$ and $|c_{-2}(r)|$ crossing near $r_* \approx 0.92$, nucleating three isolated phase vortices at $\theta \in \{\pi/3, \pi, 5\pi/3\}$ and switching winding number from $+1$ ($r < r_*$) to $-2$ ($r > r_*$).
- **Failed attempt (hard 2-zone radial step):** A naive check using Eq. (9) for $P = e^{i\theta}$ ($r < r_0$), $-i e^{-2i\theta}$ ($r > r_0$) initially gave an inflated score $0.06507$ because phase $-\pi/2$ breaks reflection symmetry so Eq. (9) does not apply; evaluating the true 7-exposure Fisher score immediately caught this and gave $0.05815 < B_1(1.462)$.
- **Working explicit witness:** Using the smooth-amplitude, reflection-symmetric vortex-triplet ansatz $Z(r,\theta) = (1 + c_1 r^2)e^{i\theta} + (c_2 r + c_3 r^2 + c_4 r^3)e^{-2i\theta}$, $P = Z/|Z|$ gave $J(P, 1.462) \approx 0.0629357 > B_1(1.462) \approx 0.0629022$ and $J(P, 1.4617) \approx 0.0629424 > B_1(1.4617) \approx 0.0629335$.
- **Exact 1D Arb evaluation:** Derived the Gauss hypergeometric formula for the Fourier coefficients $\alpha_k(\rho)$ of $(1 + \rho e^{-iu})/|1 + \rho e^{-iu}|$ (verified to $< 10^{-10}$ against FFT), splitting $[0, 1]$ around $r_*$ with a certified strip bound $|\alpha_k| \le 1$ on $[r_* - 10^{-7}, r_* + 10^{-7}]$.
- **Tight 1D radial-weighted Gram ceiling for $B_1(a)$:** Replaced the loose unweighted $L^2(\lambda)$ Gram relaxation by a 3-term radial polynomial weight $w(r) = c_1 r + c_2 r^3 + c_3 r^5$, tightening the sector-1 ceiling to within $3.5 \times 10^{-6}$ of exact $B_1(a)$ via 1D Bessel integrals.

## 4. Weighted-$L^2(w_a)$ Relaxation & Continuum Lower-Bound Proof

- **Canonical weighted Hilbert relaxation (`/tmp/test_weighted_l2.py`):** Tested $\mathcal{B}_{w_a} = \{\int w_a |P|^2\,d\lambda \le 1, g(0)=0\}$ where $w_a \propto |\Psi_a^*|$. Discovered that $A_{w_a}(a) = B_1(a)$ numerically all the way up to $a \approx 1.275$, and verified that the sector-1 weighted Gram bound equals $B_1(a)$ with zero gap (`gap ~ 1e-13`).
- **Why $L^2(w_a)$ breaks at $a \approx 1.28$:** Beyond $1.28$, complex $L^2(w_a)$ pupils put all sector-4 energy into $e^{-2i\theta}$ without the $e^{+4i\theta}$ harmonic loss forced by $|P|=1$. Derived the universal pointwise $L^\infty$ harmonic inequality $|c_m|^4 + 4|c_m|^2|c_n|^2 + |c_n|^4 \le 1$ (valid on every circle $r = \text{const}$), and confirmed via `/tmp/test_quartic_c3.py` that this quartic constraint explains the gap from $a = 1.28$ to $a \approx 1.455$.
- **Rigorous real-axis lower bound:** Optimizing the proposer's complex Cauchy disk alone only pushed $L$ from $0.002$ to $\sim 0.007$. Switching to an **exact odd/even pair matrix identity** (Lemma 1 in `solution.md`) eliminated complex Cauchy blowup completely and decoupled even sectors quadratically on the real axis.
- **Debugging Arb interval dependencies (`/tmp/test_arb_lower.py`):**
  1. Eliminated $Z_0 / Z_a$ dependency using $1 / (1 \pm \text{rel\_Z})$.
  2. Eliminated $T_{\mathrm{2m}} / T_1(a)$ dependency by factoring out $T_1(a)$ analytically and using the exact closed form of $T_{\mathrm{2m}}^{(s=0)} / T_1$.
  3. Eliminated $\alpha^2 + g^2$ interval overestimation by passing $\alpha^2 + g^2 = 1 - r^2 - e^2$ directly.
  4. Added `clamp_pos` / `safe_sqrt` guards to avoid Arb `sqrt` on outward-rounded tiny negative lower endpoints.
  5. Replaced the Region-2 derivative check by the exact convex-quadratic secant condition, pushing the continuum proof to $L = 0.59$.

## 5. Final Fresh-Copy Verification

Ran `results/PC-90382/submission/verify.py` on a fresh copy in `/tmp/pc90382-check` via `python3 -I verify.py`:
- **Part 1 (Continuum lower bound):** `A(a) = B(a)` certified on all of `(0, 0.59]` (68 intervals, 714,728 Region-1 boxes, `54.17s`).
- **Part 2 (Upper bounds):**
  - `a = 1.462`: `B <= 0.0629059999483 < 0.062906`, `A >= 0.0629348060`, certified gap `>= 2.8806e-5` (`60.56s`).
  - `a = 1.4617`: `B <= 0.0629379969323 < 0.062938`, `A >= 0.0629416819`, certified gap `>= 3.6850e-6` (`58.46s`).
- **Part 3 (Independent 7-exposure finite-difference audit):**
  - Fixed initial asymmetric angular offset (`0.37` -> midpoint `0.5` with $m=288$) so the split-radius 2D polar grid respects both $C_6$ and reflection symmetry.
  - `a = 1.462`: direct FD eigs `(0.0629355558, 0.0629355558)`, `|g(0)| = 4.72e-17`, prob spread `8.33e-17`, `|FD - Arb_lo| = 7.50e-7`.
  - `a = 1.4617`: direct FD eigs `(0.0629424317, 0.0629424317)`, `|g(0)| = 4.65e-17`, prob spread `2.78e-17`, `|FD - Arb_lo| = 7.50e-7`.
- Total runtime: `173.34s`, exit code `0`, output saved verbatim to `results/PC-90382/check_output.txt`.
