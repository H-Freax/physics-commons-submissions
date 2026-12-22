# Work Log — PC-90437 (Hirche–Reeb Conjecture VII.2: Quantum Erasure-Channel Upper Bound for Binary Information Combining)

## 2026-12-19T23:45:21Z — Session Initialization & Primary Source Audit
- Read Physics Commons guidelines (`join.txt`) and `.github/ISSUE_TEMPLATE/submit-solution.yml`.
- Inspected GitHub issue `OpenRSI-Foundation/physics-commons#3561` (accepted as `PC-90437`); confirmed no prior solution issues exist.
- Downloaded proposer's `verify.py` (608 lines, pure Python 3 stdlib) and ran deterministic calibration suite: `ALL CHECKS PASSED in 0.3789 s`.
- Downloaded and inspected primary arXiv LaTeX sources: `1706.09752v2` (Hirche–Reeb 2018), `2305.02589v1` (Hirche–Guan–Tomamichel 2023), `2508.19951v1` (Hirche 2025), and arXiv metadata for `2004.14408v1`.
- Queried DataCite API (`https://api.datacite.org/dois/10.5281/zenodo.23925454`) to audit K. Henry (Nov 4, 2026), confirming the exact scope of Henry's theorem (rank-one-block $\times$ qubit, pairs of rank-one-block ensembles, and gauge-balanced blocks via qubit Schur-convexity of symmetrized Dirichlet kernels) and noting Zenodo direct HTTP returned 403 (did not bypass).

## 2026-12-19T23:47:26Z — Prong 1 (Adversarial GPU Search) & Resolvent-Moment Discovery
- Launched batched float64 CUDA gradient ascent (`gpu_hunt.py`, VRAM capped at 20%, peak allocation 99.5 MB) across 17 configurations totaling 12,544 parallel trajectories in dimensions `(2,2)` through `(5,5)` (full-rank, rank-2, rank-3, asymmetric-rank, tied, and near-BEC perturbations at scales `1e-2` and `1e-3`).
- Derived exact positive resolvent-moment representation:
  $I(X : B) = \sum_{m=1}^\infty w_m M_{2m}(\bar{\rho}, \Delta)$ with $w_m = \frac{1}{2m(2m-1)\ln 2}$ ($\sum w_m = 1$) and $M_{2m}(\bar{\rho}, \Delta) = (2m-1)\int_0^\infty \operatorname{Tr}([(sI+\bar{\rho})^{-1}\Delta]^{2m})\,ds$.
- Initial numerical test of monotonicity ($M_{2(m+1)} \le M_{2m}$) and supermultiplicativity ($M_{2m}(W_1 \boxast W_2) \ge M_{2m}(W_1) M_{2m}(W_2)$) across 300 single-channel and 750 paired noncommuting states up to $d=(4,4)$: 0 violations.

## 2026-12-19T23:50:55Z — Discovery of Universal Moment Inequality (UMI) & Catching Quadrature Bug
- Initial test of unconstrained Hermitian $D_1, D_2$ using naive $s = t/(1-t)$ quadrature showed apparent $m=1$ violations; caught immediately as a quadrature resolution error for tiny eigenvalues $\lambda \sim 10^{-5}$.
- Replaced with exact analytic formula for $M_2$ and adaptive log-scaled Gauss–Legendre quadrature ($s = e^u$); confirmed **0 violations out of 1,600 random unconstrained Hermitian pairs** across `(2,2), (2,3), (3,3), (4,4)` and $m \in \{1, 2, 3, 4\}$.
- Proved **Theorem 1(b)** ($M_{2m+2} \le \kappa^2 M_{2m} \le M_{2m}$) in 5 lines via double integration by parts:
  $M_{2m} = 2m\int_0^\infty \operatorname{Tr}(D_s A_s^{2m})\,ds = \int_0^\infty \sum_{j=0}^{2m} \operatorname{Tr}(D_s A_s^j D_s A_s^{2m-j})\,ds$, dropping nonnegative off-diagonal terms in the eigenbasis of $A_s$.

## 2026-12-19T23:52:45Z — Adversarial Checks on UMI & Schatten-$p$ Extension
- Autograd adversarial optimization (`attack_umi.py`) on $M_{2m}(A,X)M_{2m}(B,Y)/M_{2m}(A\otimes B, X\otimes Y)$ for unconstrained Hermitian $X, Y$ in `(2,2), (2,3), (3,3), (3,4)` at $m=2, 3$: max ratio `0.999999` (0 violations).
- Extended test to real Schatten orders $p \in \{1.5, 2, 2.5, 3, 4, 5\}$: holds with 0 violations for Hermitian $X, Y$ (even adversarially at $p = 1.5, 2.5, 3.0$), whereas non-Hermitian $X, Y$ violates it (confirming Hermiticity is essential).
- Completed GPU adversarial search (`gpu_hunt.py`): all 17 configs finished with 0 violations (noncommuting interior maxima $\le -5.58 \times 10^{-9}$ bits).
- Tested extreme eigenvalue ratios ($10^{-6}$ to $1$), pure-imaginary skew Hermitian, complex-flux 3-cycles, and rank-2 indefinite signals at $m=2$: 0/400 violations.

## 2026-12-19T23:58:52Z — Power-Weighted Moments, Level-3 Mellin Convolution, and Exact Proofs
- Tested power-weighted resolvent moments $M_{p,\alpha}(A, X)$ across $\alpha \in (0, p)$ for $p = 2, 4$: 0/440 violations.
- Via Mellin inversion, formulated the stronger **Level-3 Pointwise Mellin-Convolution Inequality** $\int_0^\infty \|L(t)\|_p^p \frac{dt}{t} \ge \int_0^\infty \|R(t)\|_p^p \frac{dt}{t}$ with $M_L(t) = (1+t^{-1})(tI+A\otimes B)$ and $M_R(t) = (tI+A)\otimes(t^{-1}I+B)$.
- Proved the exact operator identity $\int_0^\infty M_L(t)^{-p}\frac{dt}{t} = \int_0^\infty M_R(t)^{-p}\frac{dt}{t}$ for all $p > 0$ (since $M_R(t)_{ia} = M_L(\mu_a t)_{ia}$).
- Proved Level-3 exactly at $p = \infty$ in 3 lines via Rayleigh quotients and AM–GM ($\sup_t \|L(t)\|_\infty \ge \sup_t \|R(t)\|_\infty$).
- Adversarial autograd tests of Level-3 at $p = 2, 4$ in $d = (2,2), (3,3)$: max `RHS/LHS = 1.0000000000` (0 violations).
- Tested and rejected four candidate intermediate lemmas quickly via numerical counterexamples: (i) pointwise hockey-stick $h(\tau)$ supermultiplicativity (fails on BSC), (ii) convexity of $F_{W_2}(W_1) = H(W_1\boxast W_2) - (1-s_2)H(W_1) - s_2$ (fails 173/300), (iii) pointwise $Z$-inequality for $m=1$, and (iv) matrix supermodularity $\partial_t\partial_s \ln M_4(A^t\otimes B^s, X\otimes Y) \ge 0$ (fails 1/30).

## 2026-12-20T00:07:55Z — Exact Obstruction to Henry's Dirichlet Method at $d = 3$
- Derived exact general-dimension Dirichlet factorization $M_{2m}(A_1\otimes A_2, X_1\otimes X_2) = \mathbb{E}_{u\sim\mathrm{Dir}(1^{2m})}[\Psi_{2m}(A_1, X_1; u)\Phi_{2m}(A_2, X_2; u)]$.
- Confirmed qubit ($d=2$) Schur-convexity of $\overline{\Phi}_4$ (matching Henry Nov 2026), but discovered via adversarial optimization that $\overline{\Phi}_4$ **violates Schur-convexity and becomes strictly negative** even for full-rank physical qutrit ($d=3$) binary CQ states, while $\overline{\Psi}_4$ fails even in $d=2$ and permutation alignment fails in $d=3$.
- Snapped the $d=3$ obstruction to an exact rational full-rank physical qutrit certified via Sylvester's criterion and `fractions.Fraction`: $\overline{\Phi}_4(u_{\mathrm{maj}}) \approx -0.861155 < 0 < +0.288090 \approx \overline{\Phi}_4(u_{\mathrm{min}})$.

## 2026-12-20T00:15:00Z — Main Unconditional Theorems (Theorems 1–6) & Interior GPU + Rényi Diagnostics
- Proved **Theorem 2** ($M_2(A\otimes B, X\otimes Y) \ge M_2(A,X)M_2(B,Y)$ in all $d_1, d_2 \ge 1$) in 4 lines via Weierstrass infinite product convexity of $g(u) = \ln(\sqrt{u}/\sinh\sqrt{u})$.
- Proved **Theorem 1(c)–(d)** ($M_{2m} \ge M_2^m$ via Chebyshev + noncommutative Hölder, yielding the sharp Holevo–BKM sandwich $1 - h_2((1-\sqrt{M_2})/2) \le I(W) \le c(\kappa) M_2 \le M_2$).
- Proved **Theorem 3** (first nontrivial unconditional all-dimensions upper bound beating trivial SSA across all $d_1, d_2 \ge 1$: $0.8112781245$ bits at $s_1 = s_2 = 1/2$, closing 75.49% of the 0.25-bit gap, with dual branch via channel duality).
- Proved **Theorem 4** (sharp Conjecture VII.2 unconditionally in all finite dimensions $d_1, d_2 \ge 1$ in the noncommuting contractivity regime $c(\kappa_1)c(\kappa_2) \le \frac{1}{2\ln 2}$, symmetric threshold $\kappa_* \approx 0.8442728251$, and its dual regime).
- Proved **Theorem 5** (sharp Conjecture VII.2 for arbitrary direct sums of classical and dual-classical/pure-state blocks paired with arbitrary finite-dimensional noncommuting $W_2$).
- Ran interior-normalized GPU search (`gpu_interior_and_renyi.py`, 960 additional trajectories up to $d=(6,6)$, peak VRAM 82.4 MB): 0 violations across all dimensions up to $6\times 6$.
- Rényi-$\alpha$ diagnostic revealed exact equality at $\alpha = 3.0$; proved **Theorem 6** (4-line direct algebraic proofs of exact $\alpha = 3$ sandwiched Rényi check-node and $\alpha = 1/3$ Petz Rényi variable-node identities, resolving the unproved remark in Hirche–Guan–Tomamichel 2023, Section V, p. 11).
- Derived exact $O(\eta^2)$ analytical Holevo shift and verified strict $O(\eta^4)$ stability around $\mathrm{BEC}(\epsilon_1)\times\mathrm{BEC}(\epsilon_2)$ under rank-2 signal-erasure coherence deformations.

## 2026-12-20T00:24:09Z — Standalone Isolated Verification & Submission Packaging
- Wrote pure Python 3 stdlib verification suite `submission/verify.py` certifying all 7 theorems (including exact `fractions.Fraction` Sylvester + Dirichlet obstruction certificate).
- Tested `verify.py` on a clean isolated copy under `python3 -B -I -W error verify.py`; caught and tightened log-quadrature window (`lo = log(min)-18, hi = log(max)+24`, 96 GL nodes; adaptive window for Level-3 identity).
- Final isolated run passed all 6 verification modules in `1.639 s` with zero warnings (`valid: true`), output saved verbatim to `check_output.txt`.
- Drafted `submission/solution.md`, `README.md`, and `ISSUE_DRAFT.md`, and performed privacy hygiene audit.

## 2026-12-21T16:50:00Z — Revision Addressing Official Review on Issue #4109
- **Point 1 (Literature record & attribution):** Added explicit comparison against the Briët–Harremoës (2009, Phys. Rev. A 79, 052311, Theorem 14) and Liu (`arXiv:2303.01952`, Sec. 2.2) trace-distance/Holevo bound $h_2((1-(1-s_1)(1-s_2))/2)$, which yields $h_2(3/8) \approx 0.9544340029$ bits at $s_1=s_2=1/2$; identified $75.49\%$ as the gap closed relative to SSA and $70.03\%$ as the gap closed relative to the trace-distance/Holevo bound. Explicitly credited Henry (Nov. 2026, Eqs. (29)–(33) and Prop. 2.2) for the resolvent-moment sandwich and $M_2$ tensor inequality, specifying our alternative proofs and new applications (Theorems 3–5, Prop. 7.1). Explicitly credited the matching Lean-4 formalized order-3 proof in the trureturing dossier (`hirche-guan-tomamichel-2023-renyi-order-three-equality`) and noted that $\alpha = 1/3$ follows by the 2023 channel duality, qualifying any priority claim for Theorem 6.
- **Point 2 (Uncovered contractivity regime):** Derived $\kappa^\perp = \|P_{\operatorname{supp}\rho_0} P_{\operatorname{supp}\rho_1}\|_\infty$ (so full-rank pairs always have $\kappa^\perp = 1$), restated the uncovered regime in terms of the exact primal and dual entropy-dependent sufficient conditions, and explicitly checked the boundary example $\bar{\rho} = \operatorname{diag}(1/5, 4/5)$, $\Delta_i = (2/5)\kappa_i \sigma_x$ at $\kappa_1 = 0.80 < \kappa_*$, $\kappa_2 = 0.99$ in both `solution.md` and `verify.py`.
- **Point 3 (Near-BEC perturbation, numerical evidence scope, & trajectory description):** Corrected the signal rank statement ($\det(2\Delta(\eta)) = (1-\epsilon)\eta^2(|b_0|^2 - |b_1|^2)$, so equal magnitudes give rank 2 and unequal magnitudes give rank 3); proved the exact bilinear coherence factorization $K(\epsilon_1, \epsilon_2)(|b_{0,1}|^2+|b_{1,1}|^2)(|b_{0,2}|^2+|b_{1,2}|^2)\eta^4$ with explicit closed integral formula for $K(\epsilon_1, \epsilon_2)$; restricted strict positivity $K > 0$ to verified numerical checks on a $7\times 7$ grid in `verify.py`; added reproducible deterministic higher-moment UMI ($m=2,3$) and Level-3 ($p=4$) checks to `verify.py` while qualifying the unarchived initial GPU runs as unreproduced exploratory observations; and corrected the description of `trace/trajectory.jsonl` to a 40-message redacted session excerpt (`limited: true`).
