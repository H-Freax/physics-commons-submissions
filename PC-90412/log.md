# Work Log — PC-90412 ($K_{\max}^{(2)}(7, 2)$)

Chronological record of exploration, experiments, dead ends, fixes, and final exact-rational certification for Physics Commons problem **PC-90412** (Issue #3635).

## 1. Problem Intake and Literature Calibration

- Inspected GitHub Issue #3635 (`PC-90412`, 0 competing solutions) and repository submission rules (`join.txt`, `.github/ISSUE_TEMPLATE/submit-solution.yml`).
- Downloaded and ran the proposer's calibration script (`verify.py`) using `python3 -B verify.py`: all baseline checks passed in `0.49 s`.
- Opened primary references:
  - G. Anglès Munné and F. Huber, `arXiv:2603.19901v1` (*SDP bounds on quantum codes: rational certificates*) — read `main.tex` for rational Terwilliger SDP structure and table entries.
  - G. Anglès Munné, A. Nemec, and F. Huber, `arXiv:2408.10323` (*SDP_Lovasz.tex*) — read Terwilliger algebra block definitions, $\Gamma(P)$, and $\Gamma^c(P)$ (Prop. 20 / Thm. 22).
  - Read arXiv API abstracts/metadata for Rigby–Olivier–Jarvis (`arXiv:1907.04537`) and Rains (`quant-ph/9704043`).
  - Attempted to fetch Chucheng Xiang's Zenodo records (`doi:10.5281/zenodo.25004278` and `25102014`); Zenodo returned Cloudflare HTML redirects, so those preprints were not directly opened and are referenced only via Issue #3635 / metadata.

## 2. Phase 1 — Calibrated GPU Stiefel-Manifold Search for $((7, 25, 2))_2$

- Reformulated the $21$ weight-1 Pauli Knill–Laflamme conditions on a $128 \times K$ isometry $V$ into two $K \times K$ matrix blocks per qubit ($M_{00}^{(q)} = V_0^\dagger V_0$, $M_{01}^{(q)} = V_0^\dagger V_1$).
- **Performance finding & fix:** On the NVIDIA H20-3e GPU, FP64 throughput is 16.4× slower than FP32, and per-step Cholesky retractions bottleneck batched Adam. Switched to batched `complex64` GPU Adam with soft isometry penalty $10\|V^\dagger V - I_K\|_F^2$ (`1.1 s` per 100 steps at batch size `512`), followed by CPU `complex128` L-BFGS polishing on top candidates (with `.contiguous()` before `.clone().detach().requires_grad_(True)` to fix a PyTorch view error).
- **Calibration at $K = 24$:**
  - Pure random complex starts: **53 / 256 (20.7%)** exact hits; best L-BFGS `kl_loss = 2.296e-16`, `max_kl = 5.941e-10`.
  - Impure random complex starts: **58 / 256 (22.7%)** exact hits; best L-BFGS `kl_loss = 7.305e-17`, `max_kl = 2.870e-10`, all Bloch norms converged to $0$.
  - Inspected one recovered pure $((7, 24, 2))_2$ code (`kl_loss = 1.090e-16`): exact eigenvalues of $2\operatorname{Tr}_q(P)$ are 16 zeros and 48 ones on every qubit, with weight enumerator $A = [576, 0, 0, 24, 80, 64, 880, 1448]$ and $S_0 = 0$ (distinct from Rains's Lemma 5 lift $[576, 0, 0, 0, 192, 0, 768, 1536]$, $S_0 = 6$).
- **Search at $K = 25$ (2,560+ starts across 5 regimes — 0 hits):**
  - Pure random complex (512 starts): 0 hits, floor `kl_loss = 2.485`, `max_kl = 6.15e-2`.
  - Impure random complex (512 starts): 0 hits, floor `kl_loss = 2.483`, `max_kl = 6.91e-2`, all 7 Bloch norms `< 6e-4`.
  - Warm-starts from Rains $((7, 24, 2))_2$ + 1 random orthogonal vector (512 starts): 0 hits, floor `kl_loss = 2.484`, `max_kl = 6.65e-2`.
  - Fixed Bloch-norm seeded targets (1-, 2-, 3-, 7-qubit and random profiles -> free impure polish; 512 starts): 0 hits, floor `kl_loss = 2.485`.
  - Real orthogonal $O(128)$ starts -> complex polish (512 starts): 0 hits, floor `kl_loss = 2.485`.
  - Spectral diagnostic at the $K = 25$ floor (`kl_loss = 2.485517`): every qubit has 14 near-zero eigenvalues of $2\operatorname{Tr}_q(P)$, while 3 qubits peak at $\lambda_{\max} = 1.1335$ and 4 qubits peak at $\lambda_{\max} = 1.4177$.

## 3. Phase 2 — Coupled 3-Copy and 4-Copy SDP Tower

- Built and cross-checked the $(\mathrm{SU}(2)^{\otimes 7} \rtimes S_7) \times S_3$ Terwilliger SDP coupled to the 6-qubit single-qubit partial-trace complement $Q'_0 = I_{64} - 2\operatorname{Tr}_0(P)$ using `cvxpy` + `Clarabel`.
- **Bisection of pure coupled 3-copy ceiling:** $K_{\text{3-copy}}^* \in [25.7756567, 25.7756592]$.
- **Exhaustive strengthening tests at $K = 25$ (all remained feasible, pinning the 3-copy ceiling at $25.775658$):**
  - Added $\Gamma(I - P)$, $\Gamma(2\operatorname{Tr}_0(P))$, $\Gamma^c(P)$, $\Gamma^c(Q'_0)$ (`arXiv:2408.10323`).
  - Added 6-qubit Bloch-sliced rank-$K$ projectors $\Pi_{0,s} = \operatorname{Tr}_0((I + s\cdot\vec{\sigma}_0)P)$ and $I_{64} - \Pi_{0,s}$ (both Terwilliger and 6-qubit Schur–Weyl).
  - Added global $S_7$-symmetric sums $S_Q = \sum_j (I_j \otimes Q'_j)$, $S'_Q = 7(I-P)-S_Q$, and pencils $aI + bP + cS_Q$.
  - Added full 1+6 coupled Schur–Weyl blocks for $(P, R_0, I_0\otimes Q'_0, \tilde{P}, I_0\otimes \tilde{Q}'_0)^{\otimes 3}$ (654 PSD blocks; fixed an initial copy-permutation sign bug in `ThP_IP + ThP_PI` and complex `P12` symmetrization).
  - Added 2-qubit (5-qubit) and 3-qubit (4-qubit) partial-trace compressions.
  - Built and solved a paired 4-copy quartic SDP in $(Y_{ab} = p_a^2 p_b^2, G_{ab} = p_a p_b \operatorname{Tr}(P E_a P E_b))$ with $W(P) - Y(P)/K^2 \succeq 0$ and $W(Q'_0) - Y(Q'_0)/r_Q^2 \succeq 0$ (resolved initial Clarabel `NumericalError` via SVD equality reduction and stripping identically zero weight-0/1 rows/cols). Verified feasible at $K = 25$ and up to $K = 25.60$ (`t* = -9.45e-12`, `status = optimal`).

## 4. Phase 3 — Analytic Impure Bound & Exact Rational Certification

- Derived the exact analytic impure identity $(3K - 16)\sum_{j=0}^6 r_j^2 + \frac{2}{K}(A_2+A_3) + \frac{1}{K}(A_4+A_5) + \frac{32}{K} S_0 = 80 - 3K$ from Rains's Theorem 2 linear combination $(5, 1, -2)$ on $(I_1, I_2, I_3)$, yielding $\sum r_j^2 \le 5/59$ at $K = 25$ and $\le 1/31$ at $K = 26$.
- Eliminated all $\sqrt{3}$ factors from the Terwilliger block matrices via exact positive diagonal congruence $D_{ii} = 3^{i/2}$, making the entire 49-orbit, 163-block system strictly rational ($\mathbb{Q}$).
- **Independent Hilbert-space audit:** Wrote a standalone Hilbert-space checker testing all 15 equalities, 27 LP rows, and 163 PSD block formulas directly on the full $1024 \times 1024$ Pauli-Gram matrices of $((5, 6, 2))_2$ and the explicit integer Rains $((7, 24, 2))_2$ isometry. Caught and fixed a missing Pauli-product phase factor $\eta(a, b) \in \{\pm 1\}$ in the Hilbert-space test script itself; once fixed, every equality matched to exact $0$, every orbit map matched to $\le 5.7 \times 10^{-14}$, and all 163 blocks passed exact `Fraction` $LDL^T$ on Rains $((7, 24, 2))_2$.
- **Exact rational dual extraction & compactification:**
  - Initially used dense weighted Gram projection $A W A^T \lambda = \mathrm{res}$ (worked on all 5 dual certs, `3.85 MB` total).
  - Upgraded 4 dual certs (`K = 26`, `A_7 >= 1420`, `A_6 <= 1134`, `S_0 <= 14/5`) to QR-pivoted 49-column exact solves with locked normalization multiplier $y_0$, shrinking each from ~750 KB down to ~12 KB while keeping weighted Gram projection for the ultra-tight `K = 51553/2000 = 25.7765` certificate (`755 KB` total bundle).
- **Exact rational $K = 25$ primal barrier witness:**
  - First rounding attempt failed the 6th `Fraction` $LDL^T$ pivot of `P_0_0` (`-5.66e-8`) due to structural nullvectors induced by $B_1(P) = 0 + \Gamma(P) \succeq 0$.
  - Added the exact rational nullspace equations for `P_0_0` ($[(21-4w)3^w]$), `P_0_1` ($[3^w]$), and `P_1_1` ($[3^w]$) (`19` independent equalities, `30` free orbit variables) and maximized the nullspace-reduced interior margin. Rounded cleanly at $D_p = 10^6$ (`1.4 KB`), passing exact `Fraction` $LDL^T$ across all **163 PSD blocks**, all **27 LP rows**, and all **15 equalities**.
- **Isolated verification:** Copied `submission/verify.py` and `submission/certificates.json` into a clean isolated directory and ran `python3 -I -B verify.py`. All 7 checks (including negative controls) passed in `0.677 s`; full output saved to `check_output.txt`.

## 5. Revision 1 — Addressing Official Review (#4047)

- Directly opened and verified all concurrent references cited in the review: C. Xiang (`aiXiv:2612.03139` / `doi:10.5281/zenodo.25004278`, Theorem 1.1, Proposition 2.2, Sections 3–4; `aiXiv:2612.07093` v2, Lemma 2.2, Theorems 1–3, Proposition 11.2; `hexagon:2612.01318v1` / `doi:10.5281/zenodo.25102014`, Lemma 1(b)) and accepted Physics Commons `#3922` (Qian & Yu).
- Added the complete continuous-parameter proof of Theorem 2b in `submission/solution.md` (Section 4) and implemented exact `fractions.Fraction` verification (`verify_continuous_parameter_theorem2b`, Check 4b) in `submission/verify.py`: factors the submitted `dual_pure_K25_7765` residual at $s_0 = 24894/51553$ ($s = 64/K - 2$), confirms all $42$ non-two-copy orbits vanish identically in $s$, verifies $R_0(s)/(s - s_0) \ge 492/10^9$ and $R_w(s)/((s - s_0) N_w) \ge (1235 - 198 w)/10^9$ ($w = 2, \dots, 7$), and checks the exact identity $492 K^2 + \sum_{w=2}^7 (1235 - 198 w) A_w = K(25024 - 743 K) > 0$ on $(51553/2000, 32)$, yielding the exact sign contradiction for all $s < s_0$.
- Added full attribution of overlapping concurrent results (Xiang `doi:10.5281/zenodo.25004278`, `aiXiv:2612.07093` v2, `doi:10.5281/zenodo.25102014` Lemma 1(b) giving $B_1(Q') = -21/2 < 0$ on the extremal Rains vector, and accepted `#3922`) and clearly delineated our additional quantitative bounds (Theorems 2b and 3) and finite barrier (Theorem 4).
- Restricted Theorem 4's barrier conclusion strictly to the stated $15$ equalities, $27$ LP rows, and $163$ PSD blocks across the nine listed families, and replaced Section 6.1's categorical hierarchy claim with scoped numerical observations about the specific higher-copy SDPs tested.
- Re-ran `python3 -B -I -W error verify.py` in a fresh isolated temporary copy: `ALL CHECKS PASSED in 15.739s` with zero warnings; saved verbatim output to `submission/check_output.txt` and `check_output.txt`.
