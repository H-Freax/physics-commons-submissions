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

## 5. Revision Addressing Official `#3756` Review (`needs-changes`, 2026-12-20)
- Inspected primary sources directly: Immler (2018) *J. Autom. Reason.* 61:73–111 (open-access PDF, §1.3, §7.1–7.2, §8.1), AFP `Result_File_Coarse.html`, `Result_Elements.html`, `Lorenz_Approximation.html`, `Lorenz_C0.html`, `Lorenz_C1.html`, and Tucker (2002) §2.4 & Proposition 5.1.
- **Review Point 1 (Proposition 3.2 on Immler's exact coarsened region $N_I$):**
  - Upgraded `submission/ni_boxes.h` to include all 13 verbatim fields per box from `Result_File_Coarse.thy` (storing angle and expansion bounds as exact $10^{10}$-scaled integers $< 2^{53}$).
  - Added `[Check 1b]` in `submission/verify_lorenz.cpp` certifying in outward-rounded interval arithmetic: $f_z \in [-77, -15]$ and Lohner-verified $\tau(p) > 0.5$ across all 400 boxes of $N_I^+$ ($\det DR(p) \le 0.005209$), uniform cone angles $\subset [-1.51^\circ, 53.70^\circ]$ and $\mathcal{E} \ge 0.3027$, acyclic return graph on $N_I \setminus F_0$ (max depth 36), $\min_{F_0} \mathcal{E} \ge 1.1689$, full excursion expansion $\ge 2.9899 > 2$ (plus 1-step expansion $> 2.59$ for all $F_0$ boxes hitting box `167`), and exact box-transition inequalities for the 4-step l.e.o. covering chain.
  - Rewrote §3 of `submission/solution.md` (§3.1–§3.5) applying Tucker (2002, §2.4 and Proposition 5.1) explicitly to $N_I$: establishing the dominated splitting ($\det DR / \mathcal{E}^2 < 0.057$) and contracting stable foliation $\mathcal{W}^s$, the smooth-bounded core quotient domain $I_{\mathrm{core}} = [c_L^+, c_R^+] \sqcup [c_L^-, c_R^-]$ explicitly handling singular leaves $\Gamma^\pm$, boundary leaves $\ell_L^\pm, \ell_R^\pm$ (showing outer padding boxes are transient within 2 iterates), and the staircase boundary, the cut-only-at-$\Gamma$ l.e.o. proof + 4-step covering chain (Lemma 3.2), and Proposition 3.2 via $V_0 = \operatorname{int}(U_T) \cap \operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$ and $\bigcap_{T > 0} \varphi_T(U_T) = \Lambda$.
- **Review Point 2 (Theorem 5.1 Steps 2–3 Borel slice-measure construction):**
  - Rewrote Theorem 5.1 Steps 2–3 in `submission/solution.md` to construct the Markov Borel probability measure $\mathbb{P}$ on $\Omega_\infty(s_0)$, define the jointly Borel lower-endpoint limit $a_\infty(u, \omega) = \lim_{n \to \infty} h^-_{(\omega_0, \dots, \omega_n)}(u) \in \bigcap_{n \ge 1} I_{(\omega_0, \dots, \omega_n)}(u) \subset K(u)$ (handling possibly non-singleton nested limit intervals), prove the exact cylinder identity $\mu_u(I_\eta(u)) = \mathbb{P}([\eta])$ from strict pairwise disjointness (Lemma 4.1), define $\nu = \Theta_*(\frac{du}{|J_{s_0}|} \otimes \mathbb{P} \otimes \frac{dt}{2\tau_0})$ using Tonelli's theorem, and apply the Mass Distribution Principle to arbitrary covers $\{W_m\}$ via their Borel closures $\overline{W_m}$ (preserving $\operatorname{diam}(\overline{W_m}) = \operatorname{diam}(W_m)$, including zero-diameter sets).
- **Review Point 3 (`verify_lorenz.cpp` OpenMP `std::vector<bool>` data race):**
  - Removed the unused `std::vector<bool> edge_ok` and its concurrent write inside `#pragma omp for`, and replaced `std::vector<bool> active` with `std::vector<uint8_t>` so zero `std::vector<bool>` containers remain.
  - Verified zero-warning compilation under `g++ -O2 -fopenmp -frounding-math -fno-fast-math -fno-associative-math -std=c++17 -Wall -Wextra -Werror`.
  - Verified bit-for-bit identical check outputs across `OMP_NUM_THREADS=2` and `OMP_NUM_THREADS=16` runs, and reran `python3 -I verify.py` from an isolated `/tmp/pc-check` directory, confirming all 8 checks pass with the identical certified rational enclosure $\dim_H(\Lambda) \in [4113/2000,\, 60033/25000] = [2.0565,\, 2.40132]$.

## 6. Outward Decimal Endpoint Formatting Fix (2026-12-21)
- Replaced `printf` floating-point formatting of interval endpoints and bounds in `submission/verify_lorenz.cpp` (`[Check 1b]`, `[Check 2]`, `[Check 5]`, `[Check 6]`, and JSON `min_perron_ratio`) with exact outward-rounded decimal printers (`print_dn` via `floor(mul_dn(x, 10^p))` and `print_up` via `ceil(mul_up(x, 10^p))`, libc-independent while keeping `FE_UPWARD` active throughout).
- Recompiled cleanly with `g++ -O2 -fopenmp -frounding-math -fno-fast-math -fno-associative-math -std=c++17 -Wall -Wextra -Werror` and reran `python3 -B -I -W error verify.py` from a fresh isolated temporary directory (`check_output.txt`), producing rigorously outward-rounded printed enclosures:
  - `[Check 2]`: `X0=[-4.343431, -4.340102]`, `X1=[-0.884048, -0.878588]` (strictly inside box `3`).
  - `[Check 5]`: `min_ratio=1.000274` (`min_perron_ratio: 1.000274`).
  - `[Check 6]`: `dim_L in [2.40131276, 2.40131277] <= 60033/25000 = 2.40132` (rigorously containing the exact Leonov value `2.40131276358...`).
- Synchronized `submission/solution.md`, `README.md`, `ISSUE_DRAFT.md` (with all four Confirmation/Credit consent checkboxes ticked), and `REVISION_COMMENT.md` to match `check_output.txt` verbatim.
