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
