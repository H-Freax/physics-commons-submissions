# Work Log — PC-90387

## 1. Problem Analysis and Literature Review

- Inspected proposal issue `OpenRSI-Foundation/physics-commons#3383` and companion repository `DelicateNorman/six-facet-growth` (baseline $0.74580 < T_* \le 0.996$, failing control $c = 4/5$).
- Inspected concurrent pending issue `OpenRSI-Foundation/physics-commons#3578` (`hmyuuu/OP`, claiming $0.75079472 < T_* \le 0.75575$, width $0.004955$, via 2,060,199 leaves in IEEE `binary64` round-to-nearest C++17, and threefold enclosure $(0.75079472, 0.75082520]$). Set concrete goal: strictly tighten both the universal and threefold bounds, reduce leaf count dramatically, and replace all `binary64` round-to-nearest assumptions with 100% hardware-directed IEEE-754 `FE_UPWARD` interval arithmetic + 128-bit Arb.

## 2. Exact Lower Bound and Analytic Reductions (128-bit Arb)

- Implemented the threefold exterior Schwarz–Christoffel cosine expansion in `python-flint` (Arb) with explicit strictly positive kinetic resistance $b > 0$ and rigorous Fourier-tail, Lipschitz cell-excursion, and trapezoidal second-derivative error bounds.
- Certified $T_* > 0.7508113792$ at $c = 7849364/10000000$ with $b = 10^{-8} > 0$ ($M = 4096, N = 16384$, 0.38s), strictly tightening `#3578`'s $0.75079472$.
- Derived and certified in 128-bit Arb:
  - Analytic domain reduction $d_4 < 0.80$ for all $T \ge 3/4$ via $w(\theta) \le 2$ (AM–GM on $\sum |z - z_k|^2 = 12$), $\mathrm{perim}(P) \ge 2\pi$ (Cauchy integral), $\alpha_{\mathrm{broad}} > \pi/4$, and monotone right-endpoint Riemann sum giving $g(0.80) = 0.1458996334 > 1/7$.
  - Clausen oscillation constant $C_{\mathrm{osc}} = 1.2922638 < 1.300786$ (caught and fixed an initial factor-of-2 typo between $4/\pi$ and $8/\pi$).
  - Tip-length constant $2^{4/3} B(1/2, 4/3) = 4.239933001 < 4.25285584$.

## 3. Dual Infeasibility Functional and Centered-Form Derivatives

- Derived exact closed-form center-shift potentials $u_x = x - 2\cos(\theta+\rho)$, $u_y = y - 2\sin(\theta+\rho)$, making the full potential affine in $p \in P$ and reducing the 2D center optimization to the six vertices $V_0, \dots, V_5$.
- Derived exact positive-coefficient symmetric support distances $H_j = \frac{\sqrt{3}}{12}(2\ell_{j+1} + \ell_{j+2} + \ell_{j+4} + 2\ell_{j+5})$ and centered vertex weights $\frac{2r-5}{12}$, eliminating cumulative-sum interval cancellation and cutting peak gradient enclosures by 27%.
- Explored MFS/lightning pole dual witnesses (abandoned due to corner Gibbs oscillations) and pure 2D physical-space log-kernel gradients (3× wider than hybrid Fourier + smooth 2D $K^{(q)}_{jk}$ decomposition).
- Developed the hybrid $L^2$-regularized Fourier + smooth 2D $x\cot x$ derivative evaluator with:
  - Exact algebraic $c_{j,q} = \frac{5}{3}\frac{\alpha'_j}{\alpha_j}$ singularity cancellation.
  - Phase-centered cubic Filon quadrature around $\mu_j$ and per-arc phase-centered Parseval tail bounds (eliminating $m \cdot \mu_j$ phase wrapping in tail norms).
  - Exact $(j, k) \leftrightarrow (k, j)$ symmetry in Term 2 (`eval_K2D_term2`) and adaptive K2D/Filon tiers.
  - Decoupled broad-vs-oscillation mode ($\Gamma_{\min}^{\mathrm{broad}} > 2 C_{\mathrm{osc}}\operatorname{diam}(P)/D_{\mathrm{inv}}$) for small $d_0$.

## 4. Self-Certified `FE_UPWARD` C++17 Engine and Audits

- Built a self-certified IEEE-754 `FE_UPWARD` interval arithmetic engine in C++17 compiled with `-O3 -std=c++17 -frounding-math -ffp-contract=off -fno-fast-math -pthread`, with zero `libm` rounding trust (`sqrt_nonneg`, `cbrt_nonneg`, `sincos_pt`/`sincos_iv`, `acos_iv`, `sinc_pos`, `xcotx_pos` all certified via `FE_UPWARD` arithmetic, degree-17 Taylor remainders, and `nextafter` bracket verification).
- Fixed subtle bugs discovered during testing and line-by-line audit:
  - Added finiteness checks and iteration caps on `nextafter` loops to prevent hangs on `inf`.
  - Replaced all `assert()` calls in Python and C++ with always-active checks so `python3 -O` and `-DNDEBUG` cannot disable verification.
  - Added `< pi` domain guards to `sinc_pos`, `xcotx_pos`, `xcotx_deriv_bound`, and `xcotx_d2_bound`.
  - Caught and fixed a sign-change subtlety in Term 2 (`S2_B`) on cells straddling the ramps of $\psi_k - r_k$, restricting `inc0` intersection to constant-sign cells and using midpoint+absolute-integral `BA[k][b]` bounds for tiny-arc interactions.
  - Replaced tiny-tip adjacent-corner and cross-tiny-tip `0/0` divisions with exact smooth $\operatorname{xcotx}$ hull bounds valid uniformly down to $d_0 \to 0^+$.
  - Added work-stealing across 16 threads to eliminate single-core peak stragglers.

## 5. Threefold-Symmetric Upper Bound (128-bit Arb)

- Proved $D_3$-averaging reduction (Lemma 4) reducing arbitrary-center threefold hexagons to centered facet-even profiles.
- Derived an elementary 128-bit Arb Lipschitz bound $L_\Delta \le 6.0364363$ on $c \in [0.784942, 0.788200]$ for exact cut angle $\phi_* = \frac{691}{1024}\pi$, bridged to the universal proof via $T(0.7882) = 0.75412813624 > 0.7540$, and certified $\Delta(c; \phi_*) > 0$ across the entire interval using 568 exact Arb DFT evaluations (plus failing control at $c = 4/5$), proving $T_*^{\mathrm{sym}} \le 0.7508170666$.

## 6. Clean Fresh-Copy End-to-End Verification

- Packaged all 6 stages into standalone `submission/verify.py` (with embedded C++17 source).
- Copied `submission/verify.py` to an isolated clean directory and ran `python3 -O verify.py`.
- All 6 stages passed cleanly in 270.68s (exit code 0), certifying:
  - Stage 1: $g(0.80) = 0.1458996334 > 1/7$, $2^{4/3}B(1/2,4/3) < 4.25285584$, $C_{\mathrm{osc}} < 1.300786$, 5/5 hex constants.
  - Stage 2: $T_* > 0.7508113792$ ($c = 7849364/10000000$, $b = 10^{-8}$).
  - Stage 3: $T_*^{\mathrm{sym}} \le 0.7508170666$ (568 Arb points, control $c = 4/5$ infeasible).
  - Stage 4: 1,072/1,072 C++17 `FE_UPWARD` elementary interval & 3-fold peak checks contained in 128-bit Arb.
  - Stage 5: Tiny-tip slab $d_0 \in (0, 0.004000]$ certified in 8.83s (13,161 leaves, `TREE_OK=TRUE`).
  - Stage 6: Main 3D $[0.004000, 0.800000]^3$ certified in 224.25s (72,344 leaves, `TREE_OK=TRUE`).
- Saved complete unedited output to `check_output.txt`.

## 7. Review Revision (2026-12-22 — Addressing Issue #3758 Needs-Changes Points 1–2)

- **Review Point 1 (FE_UPWARD interval arithmetic throughout upper-bound verifier):**
  - Rewrote `sincos_lin_ser5` in pure `FE_UPWARD` `iv` arithmetic (removing scalar `-b2/2.0`, `±b3/6.0`, `b4/24.0` divisions).
  - Updated `iv::mid()` to clamp into `[lo(), hi]` and `iv::rad()` to compute `rad_around(mid()) = max(hi - m, mlo + m)` for certified centered radii everywhere.
  - Replaced scalar quadrature midpoints, half-widths, offsets, ramp values, and Filon phase products (`0.5*(s0+s1)`, `0.5*(s1-s0)`, `1.0-s1`, `sm-km`, `sm-0.5`, `psi_val_slope`, `hp = aj_mid*dsh`, `tm_p = aj_mid*sm_c`, coarse-grid `sm`/`hs`) with certified `iv` intervals (`sm_iv`, `dsh_iv`, `dsm_iv`, `sm_c_iv`, `psi_val_slope_iv`, `sincos_iv(hp)`, `sincos_iv(tm_p)`).
  - Replaced decimal `SQRT3_2` and `0.4` with exact hex constants verified against 128-bit Arb in Stage 1 (`7/7` hex constants); made `parseval_E` and `l2B`/`l2p` NaN-safe; fixed sign-change-safe `s2_vt`/`s2_cvt` (in `eval_slab_grad_box`) and `sg_box` (in `eval_hybrid_v2_box` and `eval_slab_grad_box`).
  - Upgraded `sqrt_nonneg`, `cbrt_nonneg`, and `acos_iv` so every capped 64-step `nextafter` loop verifies its final bracket condition and uses certified bisection / conservative fallback bounds (`0.0`, verified `max(1.0, ah)` or `+inf`, `PI_IV.hi`) if not satisfied.
  - Added single-thread BLAS/OMP environment guard at the top of `submission/verify.py` and wrapped `subprocess.Popen` in a context manager for clean zero-warning execution under `python3 -u -B -I -W error`.
- **Review Point 2 (2D kernel derivative certificate: `W_m1`/`C_m1` cubic term & coarse-boundary grid refinement):**
  - Restored the missing cubic contribution `(2/5) h^5 c_3 / alpha_j` and rigorous degree-5 remainder `dsh * ew_c` in `W_m1` and `C_m1` (in both `eval_hybrid_v2_box` and `eval_slab_grad_box`).
  - Added `refine_grid_with_coarse` to split every fine quadrature grid at every active coarse breakpoint of `GRID_K2D_HI / LO / VLO`, enforced by an always-active runtime check `s0 >= grid_k[idx] && s1 <= grid_k[idx+1]` on every fine cell.
  - Added Stage 4 Arb cross-checks (`1511/1511` total) reproducing the exact tip-cell `[9/32, 5/16]` counterexample at `d_0 = d_2 = d_4 = 7/32`: old omitted-cubic `W_m1` ends at `5.216571e-7 < Arb 5.2192313e-7`, whereas repaired `W_m1` (`[5.219080e-7, 5.219377e-7]`) and broad ramp `C_m1` (`[1.895774e-4, 1.895795e-4]` vs. Arb `1.895784e-4`) strictly enclose the exact integrals; verified `GRID_REFINE=OK`.
  - Aligned the $\psi(s)$ breakpoint notation in `submission/solution.md` Section 5.1 (`9/32, 5/16, 11/16, 23/32`, slope `32`) with `submission/verify.py`.
- **Isolated End-to-End Re-Certification (`python3 -u -B -I -W error`, zero warnings, exit code 0, 174.07s):**
  - Stage 1: 0.01s (`7/7` hex constants); Stage 2: 0.39s (`T_* > 0.7508113792`); Stage 3: 20.53s (`568` Arb points, bridge `T(0.7882) = 0.75412813624 > 0.7540`, `T_*^sym <= 0.7508170666`); Stage 4: 13.89s (`1511/1511` Arb checks); Stage 5: 9.28s (`13,270` slab leaves, `splits=12902`, `TREE_OK=TRUE`); Stage 6: 129.97s (`72,290` main 3D leaves, `splits=72289`, `TREE_OK=TRUE`).
  - Full stdout captured verbatim to `check_output.txt` and `submission/check_output.txt`.

## 8. Revision 2 (2026-12-23 — Addressing Issue #3758 Round-2 Review Points 1–2)

- **Review Point 1 (Large-phase cubic Filon sine moment $I_3$ & strict 6-vertex finiteness):**
  - Corrected the sign of the large-phase ($|x| \ge 0.4$) cubic Filon sine moment $I_3$ in `filon_kernels_sc` (`submission/verify.py`) to `2.0 * ((3.0*x2 - iv(6.0))*sx + (6.0*x - x2*x)*cx) * im4`, matching $\int_{-h}^h u^3 \sin(mu)\,du = 2((3x^2 - 6)\sin x + (6x - x^3)\cos x)/m^4$ for $x = mh$.
  - Added Stage 4 (`--selftest`) 128-bit Arb cross-checks covering BOTH phase branches ($|x| < 0.4$ and $|x| \ge 0.4$) of `filon_kernels_sc` ($I_0,\dots,I_3$) and explicitly reproducing the referee's broad-facet cell counterexample ($d_0 = d_2 = d_4 = 0.221$, $s \in [1/4, 17/64]$, $m = 80$): old negated $I_3$ upper bound `0.000110167374670187` strictly undershoots exact Arb `0.000110178766544805`, while the repaired Filon bound `[0.000110178526496054, 0.000110179001421205]` strictly encloses it.
  - Replaced all vertex-obstruction `std::min` / `<` reductions in `run_slab` (Case C and Cases A/B) and `run_main_3d` (including `recompute_pt`, `Phi`, and `Gb` acceptance checks) with `strict_min_6`, which requires `std::isfinite` on all six vertices $m \in \{0,\dots,5\}$ and rejects/splits whenever any vertex bound or upper bound is `NaN` or $\pm\infty$. Also hardened `iv::abs_hi()`, `iv::rad_around()`, `diam_hi`, `u_0th_hi`, and `Gunw_hi` via `strict_max_ub` and explicit finiteness checks (returning $+\infty$ rather than `1e9` on invalid denominators or non-finite inputs), and added a C++ unit test (`NAN_GUARD=OK`) verifying that a `NaN`, $+\infty$, or $-\infty$ in any of the 6 vertex slots is rejected.
- **Review Point 2 (Global threefold upper bound overlap with valid universal upper bound):**
  - Reran the complete 6-stage verification from scratch in a clean isolated copy under `python3 -u -B -I -W error` (zero warnings, exit code 0, `223.91s`), re-establishing the universal upper bound $T_* \le 0.7540$ across 13,270 tiny-tip slab leaves (`splits=12902`, `TREE_OK=TRUE`) and 72,313 main 3D leaves (`splits=72312`, `TREE_OK=TRUE`; 85,583 total leaves), with Stage 4 passing `1633/1633` 128-bit Arb checks and Stage 3's Arb cover on $c \in [0.784942, 0.788200]$ strictly overlapping the repaired universal bound via $T(0.7882) = 0.75412813624 > 0.7540$.
  - Captured full unedited stdout verbatim into both `check_output.txt` and `submission/check_output.txt`.
