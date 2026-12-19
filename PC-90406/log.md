# Work Log — PC-90406 (Classical Lorenz Attractor Hausdorff Dimension)

## 1. Problem Intake & Literature Verification
- Inspected Physics Commons issue `#3457` (`gh issue view 3457 -R OpenRSI-Foundation/physics-commons --comments`) and confirmed 0 competing submissions (`gh issue list -R OpenRSI-Foundation/physics-commons --state all --search "PC-90406"`).
- Downloaded and inspected arXiv sources for `1504.04316` (Araújo–Melbourne), `1611.01174` (Moreira–Pacifico–Romaña), `2610.13160` (Rego–Varandas), and checked abstracts for `1508.07498` (Leonov et al.) and `2611.18087` (Śpiewak).
- Verified exact DOIs via Crossref for Tucker (2002), `10.1007/s002080010018`, and Immler (2018), `10.1007/s10817-017-9448-y`.
- Retrieved Fabian Immler's machine-checked Isabelle/HOL AFP formalization of Tucker's trapping region $N_I$:
  - `Lorenz_Approximation/Result_File_Coarse.html` (400 exact dyadic rectangles of $N_I^+$ at scale $2^{-8}$, with only 1 box `idx=221` having `invoke_nf = True` at $X_0 \in [0.765625, 0.7890625]$).
  - `Lorenz_Approximation/Lorenz_Approximation.html` (exact linear change of coordinates between standard Lorenz $(x,y,z)$ and Tucker's diagonalized $(X_0, X_1, X_2)$, and `expansion_main`).
  - `Lorenz_C0/Lorenz_C0.html` and `Lorenz_C1/Lorenz_C1.html` (theorem `lorenz_bounds`).

## 2. Exploratory Dynamics & Proof Architecture Design
- **Initial scan (`explore_lorenz.cpp`):** Mapped the first-return Poincaré map $R$ on $\Sigma = \{z = 27\}$ in Tucker's coordinates. Found $q^+ \in W^u(0)^+ \cap \Sigma \approx (-4.341775, -0.881336)$ (deep inside box `idx=3` of $N_I^+$), singularity crossing $\Gamma \cap N_I^+$ near $X_0 \approx 0.776369$, return times $T \in [0.56, 0.88]$, and $\det DR \in [6 \times 10^{-6}, 7 \times 10^{-4}]$.
- **Multi-step full-shift exploration (`explore_markov.cpp`, `explore_opt.cpp`):**
  - On $J = [-1.0, 2.0]$: $m=2$ gave 2 branches ($\dim_H \ge 2.0277$), $m=3$ gave 5 branches ($2.0441$), $m=4$ gave 11 branches ($2.0501$), $m=5$ gave 24 branches ($2.0539$), $m=6$ gave 47 branches ($2.0548$).
  - On $J = [-1.5, 2.5]$: $m=3$ gave 6 branches ($2.0483$), $m=4$ gave 13 branches ($2.0532$).
- **Key mathematical breakthroughs:**
  1. **Zero-$C^2$ vertical thickness & gap lemma:** Instead of bounding $C^2$ holonomy distortion, tracking the minimum vertical thickness $w_{\min}$ across horizontal strips bounded by $C^1$ curves of slope $\le \alpha$ gives $w_{\min}(G(S) \cap D_i) \ge \lambda_{j \to i} w_{\min}(S)$ with $\lambda_{j \to i}^{-1} = \sup (|A| + \alpha |B|) / \det DG$ purely by FTC and the triangle inequality. Applying the same lemma to the gap strip between disjoint incoming strips yields sibling separation $\ge \eta_0 \prod \lambda$, making the Mass Distribution Principle completely elementary (at most one covering cylinder per ball).
  2. **Liouville determinant formula:** $\det DG(z) = \frac{f_z(\Phi(z))}{f_z(\Phi(G(z)))} e^{-\frac{41}{3} \tau(\Phi(z))}$ eliminates catastrophic cancellation in the $\sim 10^{-5}$ determinant.
  3. **1-step overlapping Markov graph (`test_overlap_markov.cpp`, `test_overlap_opt.cpp`):** Realized target rectangles $D_i$ need NOT be disjoint on the same side of $\Gamma$, as long as each target $i$ keeps at most one incoming edge from the left of $\Gamma$ and at most one from the right of $\Gamma$ (which are strictly disjoint, guaranteeing disjoint incoming strips via injectivity of $\tilde{R}$). This eliminated multi-return composition entirely while boosting the achievable bound to $\sim 2.0578$.
  4. **Inclusion in Tucker's $\Lambda$:** Proved $q^+ \in W^u(0)^+ \cap \operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$ via an elementary inward-pointing wedge $W_\varepsilon$ around $0$ plus Lohner integration of its exit face, and used l.e.o. + uniform stable contraction on $N_I$ to show every backward-invariant subset of $N_I \setminus \Gamma$ lies inside Tucker's attractor $\Lambda$.

## 3. Rigorous Interval-Arithmetic ODE Solver Development
- Built a zero-dependency C++17 outward-rounded IEEE-754 interval arithmetic library (`FE_UPWARD` + compiler barriers + self-certifying `sqrt`, Taylor `exp`, `log`).
- Fixed bugs caught during unit tests:
  - `rough_enclosure_x` initially inflated `hull(enc, next)` by $1.5\times$ per iteration (divergent); fixed to inflate `next` by $1.1\times$, immediately giving 12-digit point enclosures (`wid ~ 1e-12`).
  - Single-step crossing check missed boxes straddling $z = 27$ over multiple steps; upgraded to multi-step crossing hull + bisection for `[dt_lo, dt_hi]` + MVT refinement.
  - Plain QR Lohner suffered wrapping on multi-return and $J$; upgraded to CAPD doubleton $Y = m + C r_0 + B r$ with radius-weighted QR, dedicated `BJ` frame for $J$, and direct $Q$-projection $Q M_{dt} (J_m + B_J J_r)$ (reducing 1-step $DG$ widths by $7\times$–$10\times$).
  - Added early box-explosion guard (`mag > 60`) to trigger bisection cleanly near $\Gamma$ instead of overflowing `inf`.
- Fitted exact degree-6 rational centerline polynomial $\psi(u)$ (`fit_attractor_poly.cpp`): confirmed $\min(5 X_1 - 2 X_0) = 3.984375 > 0$ on all 400 boxes of $N_I^+$, and $\max|v| < 0.0004$ on $[-2.5, 3.5]$.

## 4. Iterative Certification Runs
- **Run 1 (`certify_lorenz.cpp`, `du = 1/32`, `delta = 5/2048`, `h = 1/128`, `ORDER = 18`):** Passed all checks in `290.01 s` (`40,820` sub-boxes); certified $L = 2 + 5482/100000 = 2.05482$ ($W = 12$). Caught a `printf` `%.5f` upward-rounding display artifact under `FE_UPWARD` and switched to exact integer rational printing.
- **Run 2 (`certify_lorenz_v2.cpp`, `du = 1/64`, `delta = 1/1024`, `h = 1/64`, `ORDER = 16`, zero-$\beta$ $\widetilde{M}$):** Passed all checks in `218.76 s` (`36,181` sub-boxes); certified $L = 2 + 5649/100000 = 2.05649$ ($W = 12$, all 225 active vertices inside $[-1.531, 2.516]$).
- **Run 3 (`certify_lorenz_v3.cpp`, restricted to active domain $[-1.625, 2.625]$, `delta = 1/2048`, `alpha = 5/32`):** Passed all checks in `43.81 s` (`11,368` sub-boxes); certified $L = 2 + 5650/100000 = 4113/2000 = 2.0565$ ($W = 12$, `min_ratio = 1.000275`).
- **Production verifier (`submission/verify_lorenz.cpp` + `submission/verify.py`):** Added exact integer step-time counter (`cur_t_128`), four-phase strict first-return verification on $\Sigma = [-6, 6]^2 \times \{27\}$, and interval verification of Leonov's upper bound $U = 60033/25000 = 2.40132$. Fixed an overly conservative `phase 2` rough-enclosure condition using monotonicity ($f_z > 0$ or $f_z < 0$).
- **Final independent fresh-copy verification (`/tmp/pc-check`):** All 7 checks (`[Check 0]`–`[Check 6]`) passed in `~25 s` on 16 cores, certifying:
  - $L = 4113/2000 = 2.0565 \le \dim_H(\Lambda)$ (`225` active vertices, `419` edges, `11,368` sub-boxes, `min_perron_ratio = 1.000275`).
  - $U = 60033/25000 = 2.40132 \ge \dim_L(\Lambda) \ge \dim_H(\Lambda)$.
