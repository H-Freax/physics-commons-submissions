# Work Log — PC-90457 (Issue #3691)

**Problem:** Smallest distance-7 binary CSS code supporting a transversal $T$ gate (odd powers $a_i \in \{1, 3, 5, 7\}$, no Clifford correction).
**Known bracket at start:** $56 \le n_{\min}(d=7) \le 95$.

---

## 2026-12-19T22:23:00Z — Initialization & Primary Literature Audit

- Read `join.txt` and `.github/ISSUE_TEMPLATE/submit-solution.yml`.
- Fetched OpenRSI-Foundation/physics-commons#3691 (accepted as PC-90457); confirmed zero prior solution submissions.
- Downloaded and ran proposer's `verify.py`: passed all 7 checks in 0.2543 s (`[[15,1,3]]`, `[[49,1,5]]`, `[[95,1,7]]`, `[[127,1,7]]`, shortening/puncturing obstructions, negative controls).
- Opened and read primary arXiv sources: `arXiv:2609.30860` (Wills–Jain–Singh, full LaTeX + Table 1 Pareto frontier), `arXiv:2608.24000` (Wills), `arXiv:2408.12752` (Jain–Albert), `arXiv:2107.09684` (Nezami–Haah), plus metadata/abstracts of `arXiv:2307.14425`, `arXiv:2210.14066`, `arXiv:1509.03239`, `arXiv:2608.09727`, `arXiv:2606.07734`.

## 2026-12-19T22:28:00Z — Front 2 Breakthrough: Structural Weight Gaps & $d_X \ge 23$

- Derived first-principles weight gaps for any projective generalised triorthogonal code with $k = 1, U = T$, $d_Z \ge 3$:
  - Self-orthogonal restriction $C|_{\operatorname{supp}(c)}$ forces $A_2(C) = A_4(C) = A_6(C) = A_{10}(C) = 0$ (hence $d(C) \ge 8$) and $\mathbf{1}_n \notin C$.
  - Note: caught that $1 + 15y^4 + 15y^6 + y^{10}$ is formally MacWilliams self-dual, so `[10, 5, 4]` cannot be excluded by MacWilliams alone; proved its non-existence directly via a 5-line elementary kernel argument ($D \to \mathbb{F}_2^4$ has image dim $\le 3 \implies \dim(\ker) \ge 2$ on $\mathbb{F}_2^6$ containing $\mathbf{1}_6$, forcing weight 2).
  - Complement restriction on $T = [n] \setminus \operatorname{supp}(x)$ for $x \in g_0 + C$ forces $L_{n-1} = \dots = L_{n-6} = 0$.
- **Major discovery ($d_X \ge 23$):** For any $x \in g_0 + C$ of odd weight $w$, $D = C|_{\operatorname{supp}(x)}$ is self-orthogonal with $\mathbf{1}_w \in D^\perp$, $d(D^\perp) \ge 3$, and $d_{\text{odd}}(D^\perp) \ge d_Z \ge 6 \implies \ge 7$ (since odd $\ge 6 \iff \ge 7$). Extending $D$ to a Lagrangian $D_{\max}$ in $(D^\perp)_{\text{even}} / D$ and running MacWilliams LP ruled out all odd $w \in \{7, 9, 11, 13, 15, 17, 19, 21\}$ $\implies$ **$d_X \ge 23$** for all projective $d_Z \ge 6$ codes!
- **Stabilizer complement bound:** For any nonzero $c \in C$ of weight $w$, restricting to $T = [n] \setminus \operatorname{supp}(c)$ ($|T| = m = n - w$) gives a self-orthogonal CSS code $D_T$ with $x_T = g_0|_T \in D_T^\perp \setminus D_T$, $x_T \cdot x_T = 1$, $d(D_T^\perp) \ge 3$, $d_Z \ge 7$ (or $6$). MacWilliams LP ruled out $m \in \{1, \dots, 22, 24\}$ for $d_Z \ge 7$ and $m \in \{1, \dots, 21\}$ for $d_Z \ge 6$.
- Initial Quantum MacWilliams LP test: caught two bugs immediately via `[[95, 1, 7]]` calibration—(1) unscaled Krawtchouk overflow in float64, fixed via normalized $P_k(x) = K_k(x)/\binom{n}{k}$; (2) flipped inequality sign in first Farkas dual draft, immediately spotted and corrected.
- Corrected homogeneous Farkas dual immediately ruled out all general $n \le 60$, projective $n = 62$, and $n = 61$ when $L_{61} = 0$ (and all $d_Z \ge 6$ for $n \le 59$).

## 2026-12-19T22:36:00Z — Uniform (Triply-Even) & Doubly-Even Subfamily Discovery

- Checked exact weight enumerator of Sullivan's `[[95, 1, 7]]` (`W(C_95) = {0:1, 8:32, 16:948, ..., 72:2048}`): verified 100% agreement with every derived bound (`min_wt = 8`, `max_wt = 72 = 95 - 23`, `k=7 -> 48645`).
- Subtlety caught: for uniform exponents $a_i \equiv a \pmod 8$, deleting duplicate columns does NOT preserve mod-8 sums ($2a \not\equiv 0 \pmod 8$). Analyzed **non-projective** ($W_{C_1^\perp, 2} \ge 0$, only $W_{C_1^\perp, 1} = 0$) doubly-even restrictions separately:
  - $C|_{\operatorname{supp}(x)}$ is automatically doubly-even for all $a_i \equiv a \pmod 4$, even without projectivity!
  - Exact LP ruled out non-projective doubly-even odd $w \in \{7, 9, 11, 13, 15, 17, 19, 21, 25, 29, 33\}$ and complement sizes $m \in \{1, \dots, 22, 24, 25, 26\}$.
  - Discovered the dramatic $T^{\otimes n}$ vs $(T^\dagger)^{\otimes n}$ asymmetry: $a_i \equiv 1 \pmod 8$ ($T^{\otimes n}$) requires $n \ge 113$ (ALL codes) and $n \ge 119$ (projective); $a_i \equiv 5 \pmod 8$ requires $n \ge 101$ ($108$ proj); $a_i \equiv 3 \pmod 8$ requires $n \ge 75$ ($91$ proj); $a_i \equiv 7 \pmod 8$ requires $n \ge 71$ ($79$ proj); mixed $a_i \in \{1, 5\}$ requires $n \ge 93$.

## 2026-12-19T22:42:00Z — Front 1 Construction Campaign ($n \le 94$ Search & Footprint Reduction)

- **Single-row deletions on `[[95, 1, 7]]`:** Exhaustively tested all 25 deletions; none keeps $d_Z = 7$ (all drop $d_Z \in \{1, 3, 5\}$).
- **Reed–Muller puncturings:** Tested `RM(2, 6)` ($n = 63$, 400 randomized triorthogonal subspace trials, max $r = 14$) and `RM(2, 7)` restricted to rank-2/4/6 quadrics ($n = 95, 79, 71$), cubics, and flat complements ($n = 75, 87, 91$); max $d_Z = 3$.
- **Wills–Jain–Singh `(49, 12)` doubling:** Downloaded `pareto_frontier.json` from the public `arXiv:2609.30860` repository; doubled Golay $[23, 11]$ with the new $[[49, 1, 5]]$ ($r = 11$) code to obtain a **reduced-footprint `[[95, 1, 7]]` code with $r = 23, N = 24$, max stabilizer weight $40$, $a_i = 7$** (`code_95_r23.json`). Verified `accepted: true` via proposer's `--check-json`. Its triple-product rank is $95/95$, ruling out direct puncturing.
- **Pure binary cyclic ($61 \le n \le 93$, odd) & $\mathbb{F}_4$-cyclic ($21 \le M \le 31$, $n = 3M \in [63, 93]$):** Confirmed max exact $d_Z = 5$ for pure binary cyclic (`n = 85, 93`); exhaustive 4-cyclotomic search over $\mathbb{F}_4$ reached max $\mathbb{F}_4$-dim $5$ (10 binary rows at $M = 31$), too small for $d_Z = 7$.
- **$Z_{23}$ 4-orbit spaces ($n = 92$):** Classified all 89 $Z_{23}$-orbits in $\mathbb{F}_2^{11} \setminus \{0\}$ (all self-orthogonal; triple-moment map has $\mathbb{F}_2$-rank 11 via $\operatorname{Tr}(U V^4 W^{64})$) and all 979 length-92 unital triorthogonal 4-orbit spaces; quotient $V_X / L_X$ has dim 15, reaching max $d_Z = 4$ in tested completions.
- **$Z_{31}$ 3-block quasi-cyclic ($n = 93$):** Exhaustively solved the exact 4-equation Frobenius system over $\mathbb{F}_{32}^3$ on $(I_1, I_3, I_5)$ across all $31^3 = 29{,}791$ triples; zero non-degenerate solutions exist.
- **$Z_7$ $\mathbb{F}_8$-quasi-cyclic ($n = 63, 77, 91$) & $QR(71)/QR(79)$ subcodes (C++17):** Compiled and ran C++17 searches (`search_z7_v2.cpp`, 60,000 full-support trials on $I_1 \oplus I_2$, max $d_Z = 3$; `search_qr.cpp`, 600 exact linear-nullspace greedy trials + $Z_q$-invariant projections on $QR(71)_{\text{even}}, QR(79)_{\text{even}}$, saturating at $r \le 10$, max $d_Z = 3$).

## 2026-12-19T22:52:00Z — Second Front 2 Breakthrough: Golay Rigidity & Golay-Coset Bijection ($n_{\min} \ge 63$)

- Proved **Exact Golay Rigidity at length 23** (without assuming $\dim = 11$):
  - Pure degree-6 exact rational polynomial $\alpha = (0, -66758/57, 369869/57, -522685/19, 56170, -100000, 68069)$ uniquely forces $W_D(y) = 1 + 506 y^8 + 1288 y^{12} + 253 y^{16}$ for $D = C|_{\operatorname{supp}(x)}$ ($|S| = 23$).
  - Pure degree-7 exact rational polynomial $(\alpha, \beta)$ uniquely forces the same for general $D_T = C|_T$ ($|T| = 23$).
- Derived the **Golay-Coset Bijection** ($\operatorname{wt}(u + x) - \operatorname{wt}(u) \in \{+23, +7, -1, -9\}$ with counts $V, 506V, 1288V, 253V$ when $L_{23} > 0$) and **Golay-Coset Pair Decomposition** ($\operatorname{wt}(u) + \operatorname{wt}(u + c) \in \{w^*, w^*+16, w^*+24, w^*+32\}$ when $S_{n-23} > 0$).
- Applied to $n = 61$ ($\mathbf{1}_{61} \in g_0 + C$): both $S_{38} = 0$ (margin $+0.142$) and $S_{38} > 0$ (margin $+6.44 \times 10^{-3}$) are strictly infeasible! Combined with projective $n = 62$, this raises the **unconditional general lower bound** to **$n_{\min}(d=7) \ge 63$**!
- Applied to projective $n = 64$ ($d_Z \ge 7$): both $L_{23} = 0$ ($+5.24 \times 10^{-2}$) and $L_{23} > 0$ ($+6.34 \times 10^{-3}$) strictly infeasible!
- Applied to $d_Z \ge 6$ at $n = 60, 61$: both branches strictly infeasible (`+7.02e-3`, `+6.86e-3`), proving no projective $d_Z \ge 6$ code exists for $n \le 61$ (independently re-proving $n_{\min}(d=7) \ge 63$ by shortening).
- **Critical numerical hygiene catch:** Primal HiGHS falsely flagged $n = 70$ and $n = 94$ as infeasible, and float64 Krawtchouk recurrence drifted by `1.64` for $k > n/2$ at $n \ge 67$. Caught both via explicit Farkas dual margin checks and exact integer Krawtchouk conversion.

## 2026-12-19T23:03:00Z — Exact Rational Certification & Final Isolated Verification

- Built `results/PC-90457/submission/certificates.json` (106 KB) containing 752 compact exact integer Farkas dual certificates plus the degree-6 and degree-7 Golay rigidity certificates, and `results/PC-90457/submission/code_95_r23.json`.
- Built pure Python 3 stdlib `results/PC-90457/submission/verify.py` (zero external dependencies, zero floating-point arithmetic in any verification).
- Executed on fresh isolated copy `/tmp/pc-check-PC-90457` under `python3 -B -I -W error`: **ALL 752 exact rational Farkas certificates + Golay rigidity + `code_95_r23.json` passed in 1.288 s**, and proposer's `verify.py --check-json code_95_r23.json --distance 7` returned `"accepted": true`. Saved verbatim output to `results/PC-90457/check_output.txt`.

## 2026-12-21T16:56:00Z — Revision Addressing Official Review on Issue #4092

- **Point 1 (Repaired both dimension arguments in Theorem 2c):** Replaced the faulty $|D| \le 2048$ upper-bound deduction with a complete three-step proof covering both Part 1 ($x_T = \mathbf{1}_{23}$) and Part 2 (general $x_T \in D_T^\perp$, $x_T \cdot x_T = 1$): (Step 1) construct a maximal self-orthogonal extension $D_{\max} \supseteq D_T + \operatorname{span}\{\mathbf{1}_{23} + x_T\}$ of exact dimension $11$ ($|D_{\max}| = 2048$) via a Lagrangian subspace of $E_1 / D_1$ with $x_T + D_{\max} = \mathbf{1}_{23} + D_{\max}$; (Step 2) apply the exact rational degree-6 Krawtchouk polynomial to $D_{\max}$ where $|D_{\max}| = 2048$ holds identically, uniquely forcing $W_{D_{\max}}(y) = 1 + 506 y^8 + 1288 y^{12} + 253 y^{16}$ and $d(D_{\max}^\perp) = 7$; (Step 3) use the exact sphere-packing identity $2^{12} \sum_{j=0}^3 \binom{23}{j} = 2^{23}$ (perfect 3-error-correcting code of covering radius 3) to exclude any proper subspace $D_T \subsetneq D_{\max}$ (a weight-3 vector $z \in D_T^\perp \setminus D_{\max}^\perp$ either has $z \cdot x_T = 1$, immediate contradiction, or $z \cdot x_T = 0$, in which case covering $y = z + e_i$ by $g \in D_{\max}^\perp$ of weight 7 yields $w = z + g \in D_T^\perp$ with $w \cdot x_T = 1$ and $\operatorname{wt}(w) = 4 < 7$, contradiction). Added sphere-packing verification to `submission/verify.py`.
- **Point 2 (Justified exclusion of $S_4$ in mixed $\{1, 5\}$ all-code LP in Theorem 4):** Added Lemma 4.1(1) proving that for any idle-free code with $a_i \equiv a \pmod 4$ containing a weight-4 stabilizer $c \in C$ with support $S$, every row of $G$ satisfies $a|u \cap S| \equiv 0 \pmod 4 \implies |u \cap S| \in \{0, 4\}$ (all four columns of $S$ are identical) and $\sum_{i \in S} a_i \equiv 0 \pmod 8$; deleting the four columns of $S$ preserves all mod-8/4/2 weighted phase congruences, $g_0|_T \notin C|_T$, and $d_Z \ge 7$ (and $d_X \ge 23$ by Lemma 4.1(2)), reducing length by $4$. Hence any minimum-length counterexample in $a_i \in \{1, 5\}$ satisfies $W_{C_1^\perp, 1} = 0$ and $S_4 = 0$.
- Re-ran `submission/verify.py` in a fresh isolated temp copy under `python3 -B -I -W error` and saved output to `submission/check_output.txt` and `check_output.txt`.
