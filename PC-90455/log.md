# Work Log — PC-90455 (Nine Cylinders Touching a Unit Ball at the Eight-Cylinder Ring Radius)

All timestamps are in UTC.

## 2026-12-19 22:24 UTC — Initialization & Literature Audit

- Verified problem status on `OpenRSI-Foundation/physics-commons`: Issue `#3599` was accepted as `PC-90455`; no solution issues exist.
- Audited primary sources directly:
  1. Matić, Radoičić, and Spomer, *Insertion and expansion of cylinders around the unit ball*, arXiv:2610.13972v2 (revised 14 October 2026). Inspected Sections 2, 6, 7–13 (two-point harmonic bound on $\mathrm{SO}(3)$, quaternion safe-zone polynomials $Q_{\mathrm{h}}, U_{\mathrm{h}}$, Gershgorin PSD witnesses, SOS Positivstellensatz Theorem 12.1, Conjecture 13.1).
  2. Glazyrin, *Upper bounds for packings of cylinders around the unit sphere*, arXiv:2611.00251v1 (30 October 2026). Inspected full LaTeX source (Theorem 1 giving $R_9 < 0.726$, Table 1–2, spherical-quadrilateral area method).
  3. Proposer's supporting repository (`hmyuuu/OP`, `research/OP-0005-nine-cylinders-unit-ball`), ran `verify_all.py` locally (all self-tests passed).
- Analyzed the proposer's `NINE` integer-quaternion witness: $\min d_{ij}^2 = 0.576501243909$, $R = 0.611963074408$, 21 tight contacts, $C_2$ symmetry (one fixed line + four $C_2$-paired lines).

## 2026-12-19 22:27 UTC — Phase 1: Massive Parallel GPU Global Optimization

- **Run 1 (Smooth-min annealing):** Launched $16{,}384$ parallel trajectories in `float64` on NVIDIA H20-3e GPU (140 MB VRAM, 15.8 s total): 8,192 Haar-uniform `SO(3)^9`, 2,048 perturbed proposer `NINE`, 2,048 perturbed 8-ring+1, 2,048 perturbed 9-ring, 2,048 symmetry-structured (`3+3+3`, `4+4+1`, orthogonal 3-bundles, `C_2`), annealed $\beta: 10 \to 30 \to 100 \to 300 \to 1000 \to 3000 \to 10000$, followed by exact analytical-Jacobian SLSQP epigraph polishing of top 120 candidates.
  - Result: All top 120 candidates converged to the exact same basin: $d_{\min}^2 = 0.576501247142100$, $R = 0.611963077174129$ (21 tight contacts, gap to target $2-\sqrt{2} = 0.585786437627$ is $-0.009285$).
- **Run 2 (Hinge-loss feasibility search):** Launched $32{,}784$ trajectories in `float64` (277 MB VRAM, 29.6 s) minimizing $\sum_{i<j} \max(0, T - d_{ij}^2)^2$ across six target thresholds $T \in \{0.578, 0.580, 0.583, 0.586, 0.592, 0.605\}$, followed by SLSQP polishing of 149 diverse candidates.
  - Result: Top distinct basins:
    - Basin 1: $d_{\min}^2 = 0.576501247142$ ($R = 0.611963077174$, 21 tight)
    - Basin 2: $d_{\min}^2 = 0.569235494648$ ($R = 0.605751116586$, 20 tight)
    - Basin 3: $d_{\min}^2 = 0.568438466470$ ($R = 0.605070202898$, 20 tight)
- **Run 3 (Parallel-bundle partitions & KKT rigidity check):**
  - Exact parallel-bundle SLSQP search on partitions `(9,)`, `(8,1)`, `(7,2)`, `(6,3)`, `(5,4)`, `(5,2,2)`, `(4,4,1)`, `(4,3,2)` all yielded $d_{\min}^2 \le 0.467911$ ($R \le 0.519803$).
  - KKT audit of Basin 1: LP max first-order increase $\alpha = -6.6 \times 10^{-9}$; Jacobian rank $20$ (nullspace dim $7 = 3$ global $\mathrm{SO}(3) + 4$ flex modes); all 21 dual KKT multipliers strictly positive ($\lambda \in [0.025123, 0.095977]$); Lagrangian Hessian restricted to the 7D nullspace has eigenvalues $[-98.025, -59.616, -0.1996, -0.1262, -6.4\times 10^{-5}, -1.6\times 10^{-6}, -7.7\times 10^{-8}]$, confirming second-order rigidity.

## 2026-12-19 22:35 UTC — Phase 2: Two-Point & Three-Point Harmonic SDP Upper Bounds

- Implemented symmetry-reduced two-point harmonic SDP on $\mathrm{SO}(3)$ (exploiting $D_2 = \{I, R_z(\pi), \sigma_x, \sigma_y\}$ stabilizer symmetry of $\ell_0 = e_3 + \mathbb{R} e_1$ so each $C_\ell$ splits into two even-$m$ cosine/sine blocks) using Gauss-Legendre $S^2$ quadrature and `cvxopt.solvers.sdp` cutting planes over $57{,}214$ points in $\mathrm{Dom}(\tau)$.
- Validated against Matić–Radoičić–Spomer [1]:
  - $L = 4, r = 1$ ($\tau = 1$): $1 + T^* = 6.61830 < 7$ (matches Kuperberg exclusion).
  - $L = 6, r = 14558721/18995711 \approx 0.766422$: $1 + T^* = 7.82173 < 8$ (matches $N=8$ exclusion).
- Evaluated the two-point harmonic SDP at the PC-90455 target $r = \omega_8 \approx 0.619914404$ ($\tau_8 = \sqrt{2-\sqrt{2}} \approx 0.765367$):
  - $L = 4$: $1 + T^* = 11.70838$
  - $L = 6$: $1 + T^* = 9.38601$
  - $L = 8$: $1 + T^* = 9.32603$
  - $L = 10$: $1 + T^* = 9.31962$
  - Conclusion: two-point harmonic SDP converges near $\approx 9.318 > 9$ at $\omega_8$.
- Swept radii $r \in [0.630, 0.726]$ for $N = 9$ (looking for $1 + T^* < 9$):
  - $L = 6$ crossed $9.0$ at $r \approx 0.650$ ($1 + T^* = 8.99037 < 9$ at $r = 0.6500$).
  - $L = 8$ crossed $9.0$ at $r \approx 0.648$ ($1 + T^* = 8.98024 < 9$ at $r = 0.6480$).
- Probed a low-degree 3-point SDP relaxation (degree 2 and degree 4 right-$H$-invariant basis $\psi(u)$ on $12{,}000$ valid triples) at $r = \omega_8$: gave $1 + T^* \approx 9.377$, confirming a full 3-point proof at $\omega_8$ would require high-degree 6D kernels.
- Committed to certifying a sharp exact rational SOS upper bound $R_9 < r$ dramatically improving Glazyrin's $R_9 < 0.726$.

## 2026-12-19 22:45 UTC — Joint SOS SDP Formulation & Dual-Form Speedup

- Constructed exact integer solid-harmonic bases $\{f_{\ell,a}\} \subset \mathbb{Z}[x,y,z]$ and exact integer polynomial matrices $U^\ell_{ab}(q) = \langle f_{\ell,a}, f_{\ell,b}(R(q)^\top \cdot) \rangle_F \in \mathbb{Z}[q_0, q_1, q_2, q_3]$ for $\ell = 1, \dots, 9$. Verified entrywise agreement to $10^{-15}$ against numerical `HarmonicRep`.
- Exploited $V_4$ sign-flip symmetry to split each SOS Gram matrix $\Sigma_a$ into 4 independent character blocks and cut the monomial equality count by $4\times$.
- Reformulated the joint 2-point + SOS SDP into `cvxopt`'s **dual form** (variables = monomial equations $n_{\text{eq}}$ instead of thousands of Gram entries; primal PSD blocks recovered as `sol['zs']`), achieving a $35\times$ speedup:
  - $L=4, k=1, r=1$: $1+T^* = 6.9301 < 7$ (0.08 s).
  - $L=6, k=1$: crosses $9.0$ at $r = 0.668$ ($8.9882$, 1.1 s).
  - $L=6, k=2$: crosses $9.0$ at $r = 0.655$ ($8.9826$, 3.4 s).
  - $L=7, k=1$: crosses $9.0$ at $r = 0.652$ ($8.9819$, 4.5 s).
  - $L=8, k=1$: crosses $9.0$ at $r = 0.6477$ ($8.9982$, 14.8 s); at $r = 0.6480$, $8.9946$.
  - $L=8, k=2$: at $r = 0.6470$, $8.9991 < 9$ (36.6 s).
  - $L=9, k=1$ (deg 20, $n_{\text{eq}} = 451$): at $r = 0.6470$, $1+T^* = 8.99735 < 9$ (48.2 s); at $r = 0.6465$, $9.00330$.

## 2026-12-19 22:54 UTC — Final Lower-Bound Confirmation (Noisy Simulated Annealing)

- Ran $32{,}768$ noisy Langevin / simulated-annealing trajectories on GPU (12.5 s) from Haar-uniform starts, polishing top 40 with SLSQP.
- Best polished result again matched Basin 1 ($d_{\min}^2 = 0.576501247142$, $R = 0.611963077174$), bringing total trajectories across all GPU searches to $81{,}936$.

## 2026-12-19 22:58 UTC — Exact Rationalization & Integer Gershgorin Certification

- Applied strict interior PSD shifting ($\eta_C = 5\times 10^{-7}, \eta_\Sigma = 10^{-5}$), power-of-two congruence scaling ($M_i = 2^{\lfloor \operatorname{bitlen}(w_i)/2 \rfloor}$, $S_C = S_\Sigma = 2^{40}$), exact power-of-two residual absorption into $\Sigma_0$, and diagonal-shifted Cholesky integer Gershgorin witnesses ($E = K^2 \widehat M - W^\top W$ diagonally dominant).
- First generated an exact certificate at $r = 81/125 = 0.648$ ($L=8, k=1$, 180.1 KiB, $1+T^* = 8.994773$).
- Upgraded scaling to $2^{40}$ and generated the sharper exact certificate at **$r = 647/1000 = 0.647$** ($L=9, k=1$, degree 20, $\tau = 1294/1647$, $\tau^2 = 1674436/2712609$):
  - Exact rational trace: $T^* = 590102752353474319985 / 2^{66} \approx 7.997383576141 < 8$.
  - All 33 exact integer PSD witnesses (17 harmonic blocks + 16 SOS Gram blocks) certified strictly positive semidefinite in 0.23 s.
  - Exact degree-20 SOS polynomial identity verified with zero residual across all 1,771 monomials (286 nonzero, 1,485 identically zero).
  - Certificate saved to `results/PC-90455/submission/cert_r0647.json.gz` (398.5 KiB).

## 2026-12-19 23:05 UTC — Adversarial Audit & Standalone Pure-Python Verification

- Ran independent numerical adversarial audit on `cert_r0647.json.gz`:
  - Over $200{,}000$ points in $\mathcal{K}(\tau)$ (140k interior, 55k skew boundary, 5k parallel/antiparallel): $\max F(q) = -1.0000010653 \le -1$.
  - 7-cylinder parallel ring (valid at $r=0.647$): diagonal $= 7.997384$, all 42 off-diagonals $\le -1.001099$, quadratic form sum $= +6.554628 \ge 0$.
  - 8-cylinder parallel ring and proposer `NINE`: quadratic form sums $= +8.550971 \ge 0$ and $+1.952085 \ge 0$.
- Wrote standalone zero-dependency pure-Python 3 stdlib verifier `results/PC-90455/submission/verify.py` (verifying $R(q)^\top R(q) = |q|^4 I$, $\det R(q) = |q|^6$, $R(p*q) = R(p)R(q)$, Lemma 8.3 safe-zone identities, all 99 solid harmonics for $\ell=1,\dots,9$ including full $(2\ell+1)$-dim $R(q)$-span invariance, all 33 integer Gershgorin PSD witnesses, exact rational trace $T^* < 8$, exact degree-20 SOS polynomial identity across all 1,771 monomials, and exact 4-cylinder square non-vacuity check).
- Executed `python3 -B -I -W error verify.py` on a fresh isolated `/tmp/pc-check-PC-90455` copy: passed all checks in 12 s and saved verbatim output to `results/PC-90455/check_output.txt`.

## 2026-12-21 16:52 UTC — Revision Addressing Official Review on Issue #4093

- **Point 2 (Finite-degree SDP observations & extrapolations):** Revised `submission/solution.md` (Sections 1 and 3.1), `README.md`, and the issue body/result summary so that the sampled SDP values $1 + T^*(\tau_8, L)$ at $L = 4, 6, 8, 10$ are presented strictly as finite-degree numerical observations on the $57{,}214$-point discretization, and the estimated limiting value ($\approx 9.318$) and radius ($\approx 0.646$) are presented strictly as empirical extrapolations rather than a proved all-degree obstruction.
- **Point 1 (Earlier redacted session record):** Audited `trace/trajectory.jsonl` and confirmed it currently contains only a 40-message paginated tail (`limited: true`, starting at `2026-12-19T23:03:14Z`, `dispatchId: ctx_46075d2f44e4`, with `nextCursor` pointing to earlier pages). Flagged `ctx_46075d2f44e4` for full paginated redacted export prior to pushing `PENDING_PINNED_SHA` and `/recheck`.
- Re-verified `submission/verify.py` + `submission/cert_r0647.json.gz` cleanly in a fresh isolated temp copy under `python3 -B -I -W error` into `submission/check_output.txt` and `check_output.txt`.
