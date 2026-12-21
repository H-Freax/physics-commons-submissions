# Work Log — PC-90411

## 1. Literature Inspection & Baseline Calibration
- Inspected Physics Commons Issue #3549 (`PC-90411`, 0 competing solutions) and downloaded primary LaTeX sources for all five cited references:
  - He–Robitaille–Tan (`arXiv:2510.04993v1` / TQC 2026, `HRT26`);
  - Xu–Wang (`arXiv:2602.22201v1`, `XW26`);
  - Anderson–Weippert (`arXiv:2410.04711v3`, `AW25`);
  - Anderson (`arXiv:2212.05398v2` / Quantum 8, 1370, 2024);
  - Anderson–Connelly–Lovejoy-Johnson (`arXiv:2507.14370v3`, `ACL26`).
- Ran the proposer's reference calibration script (`python3 -W error -B verify.py`, passed in 0.99 s) to verify baseline ANF arithmetic and exact unitary monomial oracle conventions.

## 2. Structural Discovery 1: 2-Group / Strictly Triangular Equivalence & Canonical Filtration
- Using Anderson (2024, Corollary A.11.1 `Xonly`), observed that $U_\pi \in \mathcal{C}_\infty(n)$ reduces purely to iterated conjugation of translations $\mathcal{T}_n$ inside $S_{2^n}$.
- Tested the subgroup $H_1(\pi) := \langle \mathcal{T}_n, \pi \mathcal{T}_n \pi^{-1} \rangle$ on all $30$ conjugates of $\mathcal{T}_3$ in $S_8$ and all $5$ affine equivalence classes in $\mathcal{C}_\infty(4)$: $H_1(\pi)$ was a $2$-group on every member and non-$2$-group on every non-member tested.
- Proved via Sylow $2$-subgroups of $S_{2^n}$ (automorphisms of complete binary trees) that $H_1(\pi)$ is a $2$-group iff $\pi$ is affine-equivalent to a strictly triangular permutation $\tilde{\pi}_j(x) = x_j + f_j(x_{j+1}, \dots, x_{n-1})$, and gave two independent proofs that this implies $U_\pi \in \mathcal{C}_\infty(n)$ (nilpotency of $\mathcal{D}_4 \rtimes H_1(\pi)$ and inductive Hadamard-diagonalization + Anderson Theorem A.10).
- Designed and proved correctness of the canonical subspace filtration $(L_t, M_t)$ deciding strict triangularizability and outputting explicit Clifford permutations $L, R \in \mathrm{AGL}(n, \mathbb{F}_2)$ in $O(n^{d+3})$ time for every fixed $d \ge 2$.
- Checked whether the naive abstract group-theory converse ("$\langle A, b \rangle$ is a $2$-group for all $b \in B \implies \langle A, B \rangle$ is a $2$-group") holds without regularity: verified zero counterexamples in $S_5, S_6, \mathrm{PSL}_2(7..17)$, but found a trace-identity counterexample in $\mathrm{PSL}_2(49)$ ($c_1^2 + c_2^2 + c_3^2 = 1$ with $c_i^2 = 5 \in \mathbb{F}_7$), flagging the converse of Theorem 3.1 for regular subgroups in $S_{2^n}$ as an open structural question.

## 3. Hardness Exploration & Obstructions Identified
- Explored potential coNP-hardness reductions for both membership and exact level:
  1. Controlled-linear membership $\Pi(c, x) = (c, M(c) x)$: blocked by Sylow's theorem, which linearizes simultaneous triangularization over the ANF monomials into polynomial time.
  2. Controlled-linear $d = 3$ brickwork family $M(u) = (I + N_1(u))(I + u_0 J_2)$ with $N_1(u) N_1(v) = 0, J_2^2 = 0$: proved $\deg(\Pi) = \deg(\Pi^{-1}) = 3$, discovered exact algebraic simplification $M(u+s)M(u)^{-1} = (I+N_1(u)) M(s) (I+N_1(u))$, and tested exact shift-sequence scaling on $m = 4, 6, 8, 10$ ($r = 2, 3, 4, 4$ — logarithmic, not linear, and decoupled across distinct shifts $s_2, s_3, \dots$).
  3. Controlled-linear $d = 3$ with fixed $J_2$ and extra control bit $c$: $M(u+s)M(u)^{-1} = I + N_1(s)$ cancels $u$-dependence for $X_u^s$, but $X_c X_u^s$ produces $M(u+s) M(u)$, which mixes distinct assignments $u$ and $u + s$ (confirmed via a 1-bit UNSAT litmus test).
  4. Proved that deciding $\forall a \in \mathbb{F}_2^s,\, N(a)^{2^r} = 0$ for an arbitrary strictly upper triangular linear matrix pencil $N(a)$ is coNP-complete via a 4-step 3-SAT OR-gadget DAG, highlighting that the degree-$\le 2$ inverse constraint $\deg(\pi^{-1}) \le 2$ is the decisive algebraic barrier preventing direct embedding.

## 4. Structural Discovery 2: Exact Palindromic Word Criterion for $d = 2$ (Theorem 1) & Sharp Ceiling
- Proved Lemma 1.1: degree-$\le 2$ involutions are closed under translation conjugation $g \mapsto g T_b g$, with $Q_{g_b}(y) = M_g(b) Q_g(y)$.
- Proved Theorem 1: for any $d = 2$ pair $(\pi, \pi^{-1})$, $Z$-phases remain degree-$\le 2$ sign diagonal gates ($\in \mathcal{C}_2(n)$) at every recursion depth, yielding the exact criterion $U_\pi \in \mathcal{C}_{r+2}(n) \iff \forall a_1, \dots, a_r,\, W_r(a_1; a_2, \dots, a_r) M_\pi(a_1)|_{V_{\mathrm{inv}}} = 0$.
- Cross-checked Theorem 1 and its $O(n^5)$ $\mathcal{C}_4$ algorithm against the exhaustive recursive unitary oracle on $n = 3, 4$ (100% agreement across Xu–Wang, `TOF123*TOF132`, and 30 Clifford-dressed random $n = 4$ $d = 2$ permutations).
- Derived Theorem 3.3: for every strictly triangularizable $d = 2$ permutation with $\deg(\pi^{-1}) \le 2$, strictly upper triangular index counting yields the sharp universal bound $\ell_n(U_\pi) \le \lceil \log_2(n - 1) \rceil + 2$ ($n \ge 3$). Confirmed $\ell_5 \le 4$ on 100/100 dense valid $n = 5$ triangular $d = 2$ maps.

## 5. Discovery 3: Minimal 6-Qubit $\mathcal{C}_4$ Single-Qubit Fooler (Theorem 4)
- Searched dense valid triangular $d = 2$ permutations on $n = 5, 6, 7, 8$ for cross-term jumps at $r = 2$: found zero at $n = 5, 6$ in initial random search, then discovered a 7-qubit example whose unused coordinate stripped down to a minimal 6-qubit permutation ($y_5=x_5, y_4=x_4, y_3=x_3+x_4 x_5, y_2=x_2+x_3 x_4, y_1=x_1+x_2 x_4+x_3 x_4, y_0=x_0+x_2 x_3+x_1 x_5$).
- Verified by hand and exhaustively in Python (`63 x 63` ANF checks + proposer's `--check-json` verifier) that all 12 single-qubit conjugates lie in $\mathcal{C}_3(6)$, $X_4 X_5$ fails $\mathcal{C}_3(6)$, $\ell_6(U_\pi) = 5$, and $n = 6$ is provably minimal by Theorem 3.3.

## 6. Discovery 4: Exact $O(n^4 \log n)$ Uniform Solver for Multi-Controlled Affine $d = 2$ Permutations (Theorem 2)
- Analyzed pairs of nilpotent matrices satisfying the degree-2 inverse cross-term condition $N_1 K_2 = N_2 K_1$ on $m = 3, 4, 5, 6$: discovered non-commuting pairs at $m = 5$ (e.g., $N_1 = J^2$, $N_2 = J + E_{0,2}$), yet observed zero power-of-2 order jumps and zero multi-control level jumps across 1,257 valid pairs.
- Proved the exact algebraic identities $N_j K_k = N_k K_j$, $K_j N_k = K_k N_j$, $S_j = N_j + K_j = N_j K_j$, $[S_j, S_k] = 0$, and $[S_j, N_a K_b] = 0$, collapsing $W_r(c_1; c_2, \dots, c_r) N(c_1) v$ to the multilinear Frobenius product $S(c_1)^{2^{r-2}} \cdots S(c_{r-1}) N(c_r) v$.
- Implemented and verified the full $O(n^4 \log n)$ recognition + subspace-chain algorithm (`solve_quasi_controlled_affine_d2`) on Xu–Wang ($n = 3..33, 65$, undressed and Clifford-dressed), non-commuting multi-control affine maps with quadratic shifts, and odd-order non-members.

## 7. Final Independent Verification
- Ran `python3 -W error -B submission/verify.py`: all 4 theorem check suites passed deterministically in 7.33 s with zero warnings; output saved to `check_output.txt`.

## 8. Revision 1 — Addressing Official Review (#4045)
- Directly opened and audited earlier-opened accepted Physics Commons `#3866` (Qian & Yu, `proof.md` at pinned commit `237831d199ab7c83507a7a818bee1698cdc19e91`).
- Added an explicit side-by-side comparison with `#3866` in `submission/solution.md` (Abstract, Corollary 1.1, Theorem 4, Section 6.1), `README.md`, and the issue body: credited `#3866`'s quadratic recurrence (Thm. 3), controlled-affine solver (Thm. 4(a)), Sylow flag algorithm (Thm. 2(b)–(c)), 13-qubit witness (Thm. 4(b)), and conditional $\mathsf{NP}$/$\mathsf{coNP}$/ETH hardness for all fixed $d \ge 3$ (Thm. 1 & Cor. 1.1), while delineating our specific advances (fixed-level complexity $O(n^5)$ bit-vector / $O(n^6)$ scalar for $\mathcal{C}_4(n)$ and exact total-degree fixed-$k$ accounting; automatic $O(n^4)$ affine-dressing recognition via Lemma 2.1; sharp logarithmic level bound $\ell_n(U_\pi) \le \lceil\log_2(n-1)\rceil + 2$ for affine-equivalent strictly triangular $(2,2)$-pairs; and the strictly minimal 6-qubit witness).
- Corrected Section 6.2 and the issue notes to characterize Theorem 2's recognized class via Lemma 2.1's zero target-target quadratic monomial criterion rather than filtration depth $T \le 2$, and added an explicit test of the $T = 3$ single-controlled example $(t, x_1, x_2, x_3) \mapsto (t, x_1 + t x_2, x_2 + t x_3, x_3)$ (`depth = 3`, `level = 4`, recognized by Lemma 2.1) into `submission/verify.py`.
- Consistently restricted Theorem 3.3's logarithmic level ceiling, Section 6.2's $r \le \lceil\log_2(n-1)\rceil$ cutoff, and Theorem 4's six-qubit minimality to affine-equivalent strictly triangular pairs with both ANFs of degree at most two; stated explicitly that Theorem 3.1 gives a sufficient condition for $\mathcal{C}_\infty(n)$ membership (general converse open here) and matched the conditional $O(n^{d+3})$ membership algorithm scope to the degree class where that converse holds.
- Re-ran `python3 -B -I -W error verify.py` in a fresh isolated copy: `ALL CHECKS PASSED in 62.5440 s` (zero warnings; under concurrent CPU load); saved verbatim output to `submission/check_output.txt` and `check_output.txt`.
