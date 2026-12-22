# Work Log — PC-5544

## 1. Literature Audit & Existing Submissions Check
- Checked GitHub issues on `OpenRSI-Foundation/physics-commons` for `PC-5544`: 0 existing issues.
- Fetched and read TeX sources of all cited papers:
  - Acín–Gisin–Toner (2006, `quant-ph/0606138`): $p_c^W = 1/K_G(3)$ for two-qubit Werner states; $1/K_G(2d^2) \le p_{\mathrm{corr}}(d) \le 1/K_G(2\lfloor\log_2 d\rfloor + 1)$ for general states; $p_c(\rho) \ge 1/K_G(d^2 - 1)$ only for maximally entangled states; Corollary 2 gave $p_{\mathrm{corr}}(2) \ge 1/K_G(8) \approx 0.6009$ for arbitrary two-qubit states; $p_{\mathrm{corr}}(\infty) = 1/K_G^{\mathbb{R}}$.
  - Heilman–Jones–Malavolta (2026, `arXiv:2610.10477`): certified $1.773 \le K_G^{\mathbb{R}} \le 1.7799$.
  - Bo Peng (2026, `arXiv:2610.24417`): certified $K_G^{\mathbb{R}} < 44496791/25000000 = 1.77987164$ via interval-arithmetic Fourier rounding (verified ancillary `verify.py` structure).
  - Márton–Bene–Diviánszky–Vértesi (2026, `arXiv:2611.22893`): improved branch-and-bound (IBB) exact classical bounds yielding certified lower bounds $K_G(3) \ge 1.438746$ ($M_{81\times 321}$, 2m38s on 64 cores), $K_G(4) \ge 1.486092$ ($M_{72\times 360}$, 2h20m on 64 cores), $K_G(5) \ge 1.498904$ ($M_{80\times 269}$, 110h on 64 cores), $K_G(7) \ge 1.499667$ ($M_{91}$, 13h22m on 64 cores).
  - Designolle–Vértesi–Pokutta (2026, `arXiv:2409.03739`, PRA 113, 022401) and Bene–Vértesi (2026, `arXiv:2609.35399`): Davie–Reeds finite-order lower bounds $\mathrm{DR}(3)=1.386736$, $\mathrm{DR}(4)=1.452471$, $\mathrm{DR}(5)=1.494108$, $\mathrm{DR}(6)=1.522787$, $\mathrm{DR}(7)=1.543722$, $\mathrm{DR}(8)=1.559667$, $\mathrm{DR}(9)=1.572212$, and upper bound $K_G(3) \le 1.4546$ (Designolle et al. 2023).

## 2. Analytical Breakthrough 1 — Universal $d^2 - 1$ Lower Bound
- Derived the Schmidt–Hermitian embedding $\Phi_S(A) = S^{1/2} A S^{1/2} \in \mathrm{Herm}(\mathbb{C}^d)$ for any pure state $|\psi\rangle = \sum_i \sqrt{\lambda_i}|ii\rangle$ ($S = \operatorname{diag}(\sqrt{\lambda_i})$):
  - Exact inner product: $\operatorname{Tr}(\Phi_S(A)\Phi_S(B^T)) = \langle\psi|A\otimes B|\psi\rangle$.
  - Contraction via AM–GM: $\|\Phi_S(A)\|_{\mathrm{HS}}^2 = \sum_{i,j}\sqrt{\lambda_i\lambda_j}|A_{ij}|^2 \le \sum_i \lambda_i (A^2)_{ii} = 1$.
  - Real dimension: $\dim_{\mathbb{R}} \Phi_S(\mathrm{Herm}_0(\mathbb{C}^d)) \le d^2 - 1$ (and $\le \min(d^2-1, r^2)$ for Schmidt rank $r$).
- Verified numerically on random pure states ($d = 2, 4, 6, 8$, including rank-deficient cases): max identity error $3.3 \times 10^{-16}$, max norm $\le 1$, exact real ranks $3, 15, 35, 63$.
- Consequence: $p_{\mathrm{corr}}(d) \ge 1/K_G(d^2 - 1)$ for all even $d \ge 2$, and $p_{\mathrm{corr}}(2) = 1/K_G(3)$ identically for all two-qubit states.

## 3. Analytical & Interval-Arithmetic Breakthrough 2 — Grassmannian Davie–Reeds
- Investigated whether non-anticommuting balanced observables on the Grassmannian $\mathcal{B}_d = U(d)/(U(d/2)\times U(d/2)) \subset S^{d^2-2}$ can surpass Acín–Gisin–Toner's Clifford dimension $2\lfloor\log_2 d\rfloor + 1$ for $d \ge 6$.
- Applied the Davie–Reeds dual completion-of-the-square on $\mathcal{B}_d$ with $N = d^2 - 1$, reducing the classical bound $L(M_\rho)$ to maximizing $F_d(v, \rho) = \max_{t \in [0,1]} (-t^2 + \rho + 2\mathbb{E}[(t|X_v| - \rho)_+])$ over the traceless eigenvalue cone $\Omega_d$.
- Monte Carlo and global Nelder–Mead optimization for $d = 4, 6, 8$ showed that the rank-1 spike $v_{\mathrm{spike}} = (\sqrt{d-1}, -1/\sqrt{d-1}, \dots, -1/\sqrt{d-1})$ maximizes $F_d$, where $X_{v_{\mathrm{spike}}}$ has the exact marginal distribution of a coordinate on $S^d \subset \mathbb{R}^{d+1}$ ($\mathrm{Beta}(d/2, d/2)$), attaining $\mathrm{DR}(d+1)$ ($1.494108$ for $d=4$, $1.543722$ for $d=6$, $1.572212$ for $d=8$).
- Derived the exact Duistermaat–Heckman localization formula on $\mathrm{Gr}(k, 2k)$ ($C_2 = 12$, $C_3 = 8640$), exact Cauchy–Schwarz Lipschitz bound $2/\sqrt{d}$ for tie perturbations, exact secant-quadratic convexity bound over $t \in [0,1]$, and the convex-radial quadratic simplex bound $F_d(v, \rho) \le \max_j F_d(v_j, \rho) + 2(\alpha_{\max} - 1)$ with $O(D^2)$ error.
- Initial `mpmath` single-threaded run certified $d=4$ ($121$ boxes, 8.9s) and $d=6$ ($8{,}173$ boxes, 680s). Upgrading to exact positive-integer balanced cone bisection + secant-quadratic $t$-enclosure + 16-core `mpmath.iv` outward-rounded interval arithmetic cut verification to:
  - $d = 4$: $55$ leaves, $42$ unique vertices, `iv.dps = 60`, $0.21\text{ s}$ $\implies p_{\mathrm{corr}}(4) \le 1068/1595 \approx 0.669592$.
  - $d = 6$: $5{,}300$ leaves, $762$ unique vertices, `iv.dps = 110`, $10.8\text{ s}$ $\implies p_{\mathrm{corr}}(6) \le 1295/1997 \approx 0.648473$ ($1/p_{\mathrm{corr}}(6) \ge 1997/1295 \approx 1.542085$), beating AGT+`2611.22893`'s $0.667154$ by $-0.018681$.
- Tested $d = 8$ (6D cone) under a 25s cap: reached wave 14 ($16{,}372$ active simplices) and stopped per bounded-compute policy; left as open follow-up.

## 4. Optimization & Exact IBB Breakthrough 3 — New Certified Record for $K_G(4)$
- Explored icosahedral $I_h$-symmetrized BPCG and cutting-plane LP in $\mathbb{R}^3$ ($81 \times 321$, $81 \times 1281$, $91 \times 321$): reached heuristic $1.4377$ (short of `2611.22893`'s $1.438746$ due to 460-orbit LP dimensionality).
- Explored $B_5$-symmetric constructions in $\mathbb{R}^5$ ($60\times 521$, $65\times 521$, $81\times 521$): 46–78 orbit variables converged slower under 25s caps.
- Discovered that $H_4$-symmetric $60 \times m$ constructions on the regular $600$-cell in $\mathbb{R}^4$ have tiny orbit dimension:
  - `60 x 360` (`vert` + `cell`, 11 orbits): cutting-plane LP converged in 2.9s to $1.485793$ (reproducing Designolle et al. 2026's $1.48579$).
  - `60 x 420` (`vert` + `edge`, 12 orbits): converged to $1.485873$.
  - `60 x 960` (`vert` + `cell` + `face`, 21 orbits): converged to $1.486140$.
  - `60 x 720` (`vert` + `cell` + `edge`, 19 orbits, 16 active): converged in 14.4s to $1.486192$!
- Rounded `60 x 720` to `int16_t`-safe integer weights (scale $1236$, `max_col_l1 = 29,672 <= 32,766`), preserving all 16 nonnegative orbit weights and achieving heuristic ratio $1.48618880$.
- First `int32_t` IBB attempt with 4-axis sign-flip symmetry reached 10% in 415s; cancelled and upgraded to `ibb_exact.cpp` featuring:
  - AVX-512 `int16_t` fused add/sub/abs/L1 inner loop (with portable fallback),
  - 10 machine-verified $24$-cell symmetry generators on rows $0\dots 11$ reducing $2^{12} = 4096$ sign states to $12$ exact orbits ($341.3\times$ exact reduction),
  - greedy bottom-up ordering of both tail ($r = 43$) and mid-block ($5$ rows).
- Exact IBB certified $L(M_{60\times 720}) = 1{,}596{,}464$ ($1{,}976{,}364{,}456$ nodes) in **10.95 seconds** on 16 cores.
- Verified exact closed-form algebraic $Q_4(M_{60\times 720})$ in SymPy and $50$-digit outward-rounded `mpmath.iv`, certifying $K_G(4) \ge 1.486188798798366 > 1.486092$ (`arXiv:2611.22893`), and verified the explicit $4\times 4$ Clifford realization on $|\Phi_4^+\rangle$ (max error $1.1 \times 10^{-16}$).

## 5. Independent Fresh-Copy Verification
- Ran `python3 verify.py` in a fresh temporary copy containing only `verify.py`, `ibb_exact.cpp`, and `grassmann_bisection_cert.json`.
- All four checks passed in ~36 seconds; full output recorded in `check_output.txt`.

## 6. Revision 1 — Addressing Official Review (#4044)
- Directly opened and verified all concurrent/earlier references cited in the review: Marseille Team Maths (`https://hexagonmath.org/2612.01243v2`, Theorem 1.1 and Corollary 7.7), Bene & Vértesi (`https://hexagonmath.org/2612.03114v1`, Theorem 1, Eq. (1.9)), accepted Physics Commons `#3984` (Qian & Yu), and concurrent `#4037` (Huang).
- Withdrew the $K_G(4)$ world-record claim across the title, `submission/solution.md`, `submission/verify.py`, `README.md`, and issue body, recasting Theorem 3 accurately as a verified feasible-vector lower bound $S_{M_{60\times 720}}(u, v)/L(M_{60\times 720}) > 1.4861887987$ for an explicit $60 \times 720$ integer matrix while crediting Marseille Team Maths's stronger concurrent $K_G(4) > 1.5055270762$ and $7{,}984 \times 7{,}984$ integer-matrix ratio $> 1.501166$.
- Updated the unrestricted $d = 6$ comparison using Bene & Vértesi (`2612.03114v1`, Theorem 1, Eq. (1.9): $K_G(5) \ge 704/455 \implies p_{\mathrm{corr}}(6) \le 455/704 \approx 0.646307$ via a 4D Clifford state with balanced 2D padding) and framed $1295/1997 \approx 0.648473$ specifically as a certified upper bound for the full six-dimensional maximally entangled state $|\Phi_6^+\rangle$.
- Documented Theorem 1's overlap with accepted `#3984` (all-state real-span refinement) and concurrent `#4037`, highlighted our Schmidt-rank refinement $p_c(|\psi\rangle\langle\psi|) \ge 1/K_G(\min(d^2 - 1, r^2))$ (and added explicit rank-$r < d$ checks in `verify.py`), and stated $p_{\mathrm{corr}}(2) = 1/K_G(3)$ precisely as the uniform threshold over all two-qubit states (since individual product states have threshold $1$).
- Re-ran `python -B -I -W error verify.py` in a fresh isolated copy (freshly compiling `ibb_exact.cpp` and checking all 4 checks): `valid: true`, 0 warnings (`207.98 s` under concurrent load); saved verbatim output to `submission/check_output.txt` and `check_output.txt`.

## 7. Revision 2 — Addressing Round-2 Official Review (#4044)
- Directly opened and verified Vértesi and Pál, *Bounding the dimension of bipartite quantum systems*, *Phys. Rev. A* **79**, 042106 (2009), Lemma 2 (`https://arxiv.org/abs/0812.1572v2`).
- Revised the novelty description of Theorem 1 across `submission/solution.md` (Summary, Section 1, Section 4 table, Section 5 references), `submission/verify.py`, `README.md`, and the issue title/body to explain that Vértesi–Pál Lemma 2 via Schmidt-support compression already yields $p_c(\psi) \ge 1/K_G(2r - 1)$ and $p_{\mathrm{corr}}(d) \ge 1/K_G(2d - 1)$ (equal at $r = 1$ and $d = 2$, strictly stronger for $r \ge 2$ and $d \ge 4$), and to present our symmetric Schmidt–Hermitian embedding $\Phi_S(A) = S^{1/2} A S^{1/2}$ strictly as an alternative proof of the established weaker-or-equal threshold bounds and the uniform two-qubit identity $p_{\mathrm{corr}}(2) = 1/K_G(3)$ obtained with Acín–Gisin–Toner's singlet theorem.
- Added single-thread BLAS defaults (`OPENBLAS_NUM_THREADS=1`, etc.) before `import numpy` in `submission/verify.py` (while keeping OpenMP multi-threading in the compiled `ibb_exact` binary) and re-verified cleanly in a fresh isolated temporary copy under `python3 -u -B -I -W error verify.py`.
