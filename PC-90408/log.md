# Research & Computation Log — PC-90408

Date: 2026-12-19

## 1. Initial Reconnaissance & Problem Audit
- Inspected Physics Commons Issue #3592 (`PC-90408`, accepted, 0 competing solutions) and the companion calibration script `verify.py` from the proposal repository.
- Opened primary references via arXiv API/HTML:
  - Rajchel-Mieldzioć et al. (`arXiv:2508.04777v3`, Open Problem T5),
  - Ramadas–Lakshminarayan (`arXiv:2411.04096v1`, Table 1: smallest unclassified cells $(6,3), (6,6), (7,3), (7,4), (7,5)$),
  - Rather–Ramadas–Kodiyalam–Lakshminarayan (`arXiv:2212.06737v2`, Theorem 1 uniqueness of $\operatorname{AME}(4,3)$),
  - Tan (`arXiv:2507.02185v4`, `arXiv:2601.19677v2`, bijection between $\operatorname{AME}(2k,d)$ and $((2k-1,d,k))_d$ codes),
  - Pandya (`arXiv:2612.00509v1`, Section V finite-field isolation test for $\operatorname{AME}(9,6)$),
  - Huber–Grassl (`arXiv:1907.07733v2`), Rains (`arXiv:quant-ph/9704043v1`).

## 2. Linearization, Symmetry, and Landscape of $\operatorname{AME}(6, 3)$
- **SVD tangent check at the $\mathbb{F}_3$ graph state $A_{6,3}$**: Built the $7290 \times 1458$ real Jacobian of the $10$ balanced $3|3$ unitarity equations. Found exact rank $1409$, nullity $49 = 6 \cdot 3^2 - 5 = \dim_{\mathbb{R}}(U(3)^6/U(1)^5)$, with singular-value gap $0.4176$ vs. $3.96 \times 10^{-16}$.
- **Discovery of non-$S_6$ symmetry & exact multiplicity $6$**:
  - Computed partial-transpose spectra of $\rho_{AB} = \operatorname{Tr}_C(|\psi_{6,3}\rangle\langle\psi_{6,3}|)$ across all $45$ ordered (15 unordered) $(2,2,2)$ partitions.
  - Found two distinct spectra: $10$ unordered partitions are PPT ($\{0^{72}, (1/9)^9\}$, cubic invariant $J_3 = 1/81$) and $5$ unordered partitions are NPT ($\{(-1/27)^{27}, (+1/27)^{54}\}$, cubic invariant $J_3 = 1/729$).
  - The $5$ NPT partitions form a $1$-factorization (synthematic total) of $K_6$ with $S_6$-stabilizer $\mathrm{PGL}(2,5) \cong S_5$ of order $120$ and index $6$.
  - Solved the exact $\mathbb{F}_3$ LC-equivalence linear system $(D_a + A D_c) A' = D_b + A D_d \pmod 3$ with $\det(M_k) = 1$: confirmed $|\operatorname{Stab}_{\mathrm{LC}}(A_{6,3}) \le S_6| = 120$ and $2 A_{6,3} \sim_{\mathrm{LC}} A_{6,3}$ (complex conjugation is LC).
  - Exhaustively enumerated all $11{,}232$ blocks $B \in \mathrm{GL}(3, \mathbb{F}_3)$, reduced to $18$ canonical representatives mod $(S_3 \times S_3)$ and diagonal sign flips, tested all $18 \times 729$ triples $(B, U, V)$: found $448$ valid canonical $\operatorname{AME}(6,3)$ graph matrices; all $448$ matched the $6$ LC orbits of $A_{6,3}$ (counts $[70, 72, 74, 74, 84, 74]$, $0$ unmatched).
- **Exact finite-field isolation certificate (zero floating-point)**:
  - Rescaled $\delta\psi_k = u_k + i\sqrt{3}\, v_k$ to obtain an exact integer Jacobian $J_{\mathbb{Z}} \in \mathbb{Z}^{7290 \times 1458}$.
  - Verified exact rank $1409 / 1458$ over $\mathbb{F}_{1000003}$, $\mathbb{F}_{101}$, $\mathbb{F}_7$, and $\mathbb{F}_5$ (reaching $1409$ already at cut $6/10$).
  - Implemented a 3-int bit-sliced $\mathbb{F}_5$ Gaussian elimination engine in pure Python 3 stdlib, certifying rank $1409 / 1458$ in $4.90\text{ s}$.
- **Numerical search for non-stabilizer $\operatorname{AME}(6, 3)$ states**:
  - Attempted cyclic polar projections (12 random trials, 400 iters): stuck at error $\sim 0.18$.
  - Switched to analytical-gradient L-BFGS-B on $L(\psi) = \sum_{c=1}^{10} \|M_c M_c^\dagger - I_{27}/27\|_F^2$ (gradient verified against finite differences to $< 10^{-7}$):
    - 160 random initializations (100 complex Gaussian, 30 real, 30 sparse): $62/160$ converged to $L < 10^{-12}$. All $62$ matched the exact stabilizer PPT signature across all $6$ synthematic totals (counts $[7, 9, 9, 11, 12, 14]$).
    - 30 adversarial penalized L-BFGS-B runs pushing $\sum_{15} J_3$ away from $95/729$ (up, down, and toward targets $0.08, 0.11, 0.15, 0.185$) followed by pure AME polishing: every converged run snapped back to $95/729$ within $4 \times 10^{-13}$.
- **Obstruction check on $((4, 9, 2))_3$**:
  - Linearized the Knill–Laflamme equations on $\mathrm{Gr}(9, 81)$ at the $4$-party marginal of $|\psi_{6,3}\rangle$: $2592 \times 1296$ Jacobian had rank $1224$, nullity $72 = 32 + 40$ ($40$ non-LU tangent directions), ruling out a direct Rains-style $((4,9,2))_3$ uniqueness shortcut.

## 3. Theorem 2 — Composite Dimensions & Complete Resolution of $(6, 6)$
- Constructed the cross-factor controlled-phase family $|\gamma(t)\rangle = \exp(i t\, P_1^{(1)} \otimes Q_2^{(2)})(|\psi_1\rangle \otimes |\psi_2\rangle)$ for arbitrary $|\psi_1\rangle \in \mathcal{A}_{N,d_1}, |\psi_2\rangle \in \mathcal{A}_{N,d_2}$ ($N \ge 4$).
- Verified AME preservation analytically on all four cut cases and numerically on $|\Psi_{6,6}(t)\rangle$ at $t = 0.73$ (all $10$ balanced $3|3$ cuts, max Frobenius error $8.23 \times 10^{-17}$).
- Proved strict Fubini–Study orthogonality of $\gamma'(t)$ to $T_{[\gamma(t)]}(\mathrm{PU}(d)^N \cdot [\gamma(t)])$ for all $t \in \mathbb{R}$ and all $N \ge 4$, yielding $|\mathfrak{M}_{N, d_1 d_2}| = 2^{\aleph_0} = \infty$ via Lemma 1 (Immersion Theorem on compact embedded submanifolds).
- For $(6, 6)$ specifically, derived the exact $4 \times 4$ block decomposition of the degree-$4$ realignment invariant $I_R(t) = \operatorname{Tr}((R_{A|B} R_{A|B}^\dagger)^2)$ on $A=\{0,2\}, B=\{1,3\}, C=\{4,5\}$, and certified in exact `fractions.Fraction` arithmetic over $\mathbb{Z}$ and $\mathbb{Z}[\omega]$ (pure Python 3 stdlib, $0.09\text{ s}$) that $I_R(t) = \frac{19 + 4\cos t + 4\cos^2 t}{1259712}$.

## 4. Theorem 1 — Odd-Party Code Orthogonality & Resolution of $(7, 4), (7, 5)$
- Proved Theorem 1: any pure $((2k+1, K, k+1))_d$ code $\mathcal{C}$ with $k \ge 1, K \ge 2$ satisfies $T_{[\psi]}\mathbb{P}(\mathcal{C}) \perp T_{[\psi]}(\mathrm{PU}(d)^{2k+1} \cdot [\psi])$ at every $[\psi] \in \mathbb{P}(\mathcal{C})$, yielding $|\mathfrak{M}_{2k+1, d}| = 2^{\aleph_0} = \infty$ via Lemma 1.
- **Cell $(7, 5)$**: Found an explicit $8 \times 8$ symmetric $\mathbb{F}_5$ graph matrix $A_{8,5}$ (trial 673 of random search) whose $35$ complementary $4 \times 4$ blocks are all invertible mod $5$, certifying $\operatorname{AME}(8, 5)$ and hence $|\mathfrak{M}_{7, 5}| = \infty$.
- **Cell $(7, 4)$**: Random search failed for $\operatorname{AME}(8, 4)$ (which is open) and $((7,2,4))_4$; noting Theorem 1 only requires $K = 2$, ran steepest-descent tabu search over the $98$ inter-block edges of a $15 \times 15$ binary graph matrix. Found an explicit zero-deficit solution $A_{7,4}$ at restart 1, step 115 ($7.13\text{ s}$): all $35$ $(7 \times 8)$ cuts have exact $\mathbb{F}_2$ rank $7$. Verified directly on the $4^7$-amplitude superposition $\cos(0.7)|\phi_0\rangle + e^{0.4i}\sin(0.7)|\phi_1\rangle$ across all $35$ balanced cuts (max Frobenius error $3.47 \times 10^{-16}$), settling $|\mathfrak{M}_{7, 4}| = \infty$.

## 5. Theorem 4 — Rigidity of $\operatorname{AME}(7, 3)$
- Found the circulant $7$-qutrit $\mathbb{F}_3$ graph state $A_{7,3}$ with $(d_1, d_2, d_3) = (0, 1, 1)$; verified all $35$ $(3 \times 4)$ cuts (max Frobenius error $1.34 \times 10^{-16}$).
- Exact LC-equivalence test over all $5040$ permutations of $S_7$ gave $|\operatorname{Stab}_{\mathrm{LC}}(A_{7,3}) \le S_7| = 42 = |\mathrm{AGL}(1, 7)|$ ($120$ LC orbits). Cubic PT invariants on $(2,2,3)$, $(2,3,2)$, and $(3,3,1)$ splits were all identically $1/729$.
- Gram matrix $J^T J \in \mathbb{R}^{4374 \times 4374}$ gave exact nullity $57 = 7 \cdot 3^2 - 6$ (gap $0.100315$ vs. $7.85 \times 10^{-15}$).
- Pure-Python bit-sliced $\mathbb{F}_5$ elimination certified exact rank $4317 / 4374$ (reached at cut $34/35$, $249.7\text{ s}$), proving strict local isolation of $|\psi_{7,3}\rangle$ with zero floating-point error.

## 6. Final Verification
- Ran `python3 -B -I verify.py` on a fresh copy in `/tmp/pc-check-PC-90408/`: all sections passed in $5.225\text{ s}$ with exact JSON verdict captured in `check_output.txt`.
