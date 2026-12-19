# Research Log — Physics Commons PC-12927

All timestamps are UTC.

## 2026-12-19T21:57Z — Problem Intake and Primary Source Retrieval
- Read `problems/index.json` entry for `PC-12927` (`status: partially_resolved`, `has_checker: false`, citing `arXiv:2405.02390` and `arXiv:2612.02573`) and `.github/ISSUE_TEMPLATE/submit-solution.yml`.
- Downloaded and unpacked LaTeX sources of primary and related papers:
  - Ellison & Cheng (`arXiv:2405.02390`, PRX Quantum 6, 010315, 2025)
  - Wen, Warman, Divi, Else & Schäfer-Nameki (`arXiv:2612.02573`, Dec 2026)
  - Ellison, Chen, Dua, Shirley, Tantivasadakarn & Williamson (`arXiv:2211.03798`, Quantum 7, 1137, 2023)
  - Ogata (`arXiv:2501.02398`, CMP 2025; `arXiv:2601.09909`, 2026)
  - Sang, Lessa, Mong, Grover, Wang & Hsieh (`arXiv:2507.02292`, 2025)
  - Yang, Shi & Lee (`arXiv:2506.04221`, 2025)
  - Hsieh, Kim, Sang & Song (`arXiv:2612.00971`, 2026)
  - Su, Yang & Jian (`arXiv:2406.14320`, 2024)
  - Sohal & Prem (`arXiv:2403.13879`, 2024)

## 2026-12-19T22:00Z — Audit of Primary Sources & Elimination of False Counterexamples
- Audited `arXiv:2405.02390` Sec. II.B (line 257): confirmed that chiral invertible bosonic states such as $E_8$ ($c_- = 8$) belong to the trivial mixed-state phase under two-way QLCs (prepare $E_8 \otimes \overline{E_8}$ via a QLUC from $|0\rangle$ and trace out $\overline{E_8}$; reset in reverse). Thus $c_- \bmod 8$ is **not** a counterexample to PC-12927.
- Audited `arXiv:2405.02390` Sec. IV.C (Eq. (918), Eq. (940)) and App. D–E: Ellison & Cheng proved necessity of $A_1^{\min} = A_2^{\min}$ and full necessity for single-generator $\mathbb{Z}_N^{(p)}$ and modular theories, conjecturing necessity modulo decoupled transparent bosons for general multi-generator Abelian theories.
- Audited `arXiv:2612.02573` Sec. 5.6 and App. D (`app_prop_core`, `prop:G-core`): Wen et al. proved the categorical core theorem for general braided fusion categories, showing two-way braided tensor functors exist iff $\mathrm{core}(\mathcal{B}_1) \simeq \mathrm{core}(\mathcal{B}_2)$, and analyzed fixed-point SymTFT club sandwiches.

## 2026-12-19T22:04Z — Abelian Core Theorem & Pure-Subgroup Criterion (Theorem 1)
- Derived a self-contained elementary proof of the Abelian Core Theorem directly for finite quadratic modules $(A, \theta)$ via stabilization of $\tau = g \circ f$ and retraction splitting $A = S \oplus \ker(r)$ (proving Ellison–Cheng's conjecture Eq. (940) and specializing `2612.02573` App. D to pointed categories where semidirect splitting becomes strictly a decoupled direct product).
- Proved the **Pure-Subgroup Criterion**: $K \le T_b(A)$ splits off as a decoupled factor iff $K$ is pure in $A$, and for $p$-groups $(A_p, \theta_p)$ is a core iff no nonzero $x \in T_b(A_p)$ of order $p^r$ satisfies $p^{r-1} x \notin p^r A_p$.
- Discovered the minimal counterexample to naive divisibility ($T_b \subseteq 2A$): $A = \mathbb{Z}_8 \oplus \mathbb{Z}_2 = \langle a, b \rangle$ with $\theta(xa+yb) = e^{2\pi i x^2/8}(-1)^{y^2+xy}$, where $T_b = \langle 2a+b \rangle \cong \mathbb{Z}_4 \not\subseteq 2A$ yet $2(2a+b) = 4a \in 4A$, so $\mathrm{core}(A,\theta) = (A,\theta)$ (order 16) while $A^{\min} = U(1)_4$ (order 4), giving a strictly one-way channel $U(1)_4 \to (A, \theta)$.

## 2026-12-19T22:08Z — Systematic Counterexample Hunt (Sufficiency Direction)
- Tested multiple candidate counterexamples to the "if" direction:
  1. **Bit-flip decohered 2D TC in the Rényi-2/Fidelity window** $p \in (p_c^{\mathrm{RBIM}} \approx 0.109, p_c^{(2)} = \frac{1-\sqrt{\sqrt{2}-1}}{2} \approx 0.17820)$: ruled out because for $p > p_c^{\mathrm{RBIM}}$ the state is separable (`arXiv:2309.11879`) and two-way QLC-equivalent to $|0\rangle\langle 0|$ (`arXiv:2310.08639`).
  2. **2D Newman–Moore classical fractal code** $\rho_{\mathrm{NM}}$ on $L \times L$ tori ($L = 2^k - 1$): ran exact GF(2) computation for $L = 3..9, 15$; observed $L$-dependent torus resonance (trivial on $L = 2^k$), locally distinguishable degenerate GGS manifold of dimension $2^{L-1}$, and $3$-point Sierpinski correlations; discarded as not a valid bulk 2D phase counterexample.
  3. **Torus non-extremal sector mixture** $\rho_{\mathrm{loop}}^{\mathrm{mix}} = \frac{1}{4}\sum_{w_x,w_y}\rho_{\mathrm{loop}}^{w_x,w_y}$: proved rigorously (Theorem 4A) that it satisfies GGS purification, exact zero local Rényi-1/2 correlators, and strong 1-form symmetry on contractible loops, yet cannot be prepared from $|0\rangle\langle 0|$ by any $\mathrm{polylog}(L)$-depth QLC via parallel non-contractible Wilson-loop correlation $C^{(1)}(W_1, W_2) = 1$. Identified this as a sharp boundary condition proving non-contractible loop definiteness (or restriction to $S^2/\mathbb{R}^2$) is indispensable.
  4. **Pure states with trivial anyon data ($A = \{1\}$):** proved Theorem 3B—the "if" direction of PC-12927 restricted to pure states at $A = \{1\}$ is **logically equivalent** to the open conjecture that every 2D bosonic gapped ground state with trivial superselection sectors is invertible under $\mathrm{polylog}(L)$-depth QLUCs (using rank-1 Schmidt factorization of $V|0\rangle$ whenever the marginal $|\Psi\rangle\langle\Psi|$ is pure).

## 2026-12-19T22:13Z — Constructive Constant-Depth Channels (Theorem 2)
- Constructed the explicit hyperbolic modular extension $\mathcal{M}_{\mathrm{hyp}}(A, \theta) = (A \oplus \hat{A}, \Theta)$ ($\Theta(a,\chi)=\theta(a)\chi(a)$, Lagrangian $\{0\}\oplus\hat{A}$, Gauss sum $+1$, $A' \cong (A, \theta^{-1})$) and double-order Pauli lift $\mathcal{M}_*(A,\theta) = K_{\mathrm{lift}}'/K_{\mathrm{lift}} \subset \mathcal{D}(\widetilde{A})$.
- Proved the **Constant-Depth Gauge-Dephasing Lemma** (Theorem 2B): $\mathcal{N}_{\mathcal{G}} = \prod_\alpha \mathcal{D}_{g_\alpha}$ projects any $\mathcal{S}$-stabilized state onto $\rho(\mathcal{S})$ exactly in depth $O(1)$, independent of ordering.
- Derived and verified numerically (exact $8 \times 8$ matrices and all 16 local $C_e = +1$ sectors) the explicit **depth-1 on-site unitary** $U_h = P_+^{(2)} \otimes I \otimes I + P_-^{(2)} \otimes S^\dagger \otimes I$ (horizontal edges), $U_v = P_+^{(2)} \otimes I \otimes I + P_-^{(2)} \otimes S \otimes I$ (vertical edges) implementing the reverse channel $\rho_f^{U(1)_4 \boxtimes \overline{U(1)_4}} \to \rho_f^{\mathrm{TC}(\mathbb{Z}_2)}$ with exact phase cancellation $\Phi_r \equiv +1$, paired with the depth-1 on-site isometry $V_{\mathrm{emb}}$ for the forward channel $\rho_f^{\mathrm{TC}(\mathbb{Z}_2)} \to \rho_f^{U(1)_4 \boxtimes \overline{U(1)_4}}$. (Caught and fixed an initial vertical-edge sign coboundary by replacing $S^\dagger$ with $S$ on vertical edges.)
- Derived the explicit depth-1 on-site isometry + gauge-dephasing channel for the non-split transparent-boson surjection $\mathrm{sVec} \to \mathbb{Z}_4^{(2)}$.

## 2026-12-19T22:18Z — Independent Verification & Packaging
- Built zero-dependency pure Python 3 verifier `submission/verify.py` covering Modules 1–4:
  - Exhaustive order $\le 8$ census (**102** isomorphism classes, **65** distinct cores, **5,253** unordered pairs, 100% match) + extended catalog up to order 32;
  - Exact modular extension checks for $\mathcal{M}_{\mathrm{hyp}}$ (24 theories) and $\mathcal{M}_*$ (25 theories);
  - Exact 256-dim $2\times 2$ torus density-matrix verification of loop gas preparation and the Gauge-Dephasing Lemma on $\rho_f^{\mathrm{TC}}$ (fixed non-contractible fermion loop $W_{x,y}^f$ shift to commute with all hopping operators $S_e$; achieved `max_err = 0.00e+00`);
  - Exact matrix & torus lattice checks for $\rho_f^{\mathrm{TC}(\mathbb{Z}_2)} \rightleftarrows \rho_f^{U(1)_4 \boxtimes \overline{U(1)_4}}$ and $\mathrm{sVec} \to \mathbb{Z}_4^{(2)}$;
  - Exact GF(2) verification of the $T^2$ non-extremal obstruction $\rho_{\mathrm{loop}}^{\mathrm{mix}}$ ($L = 4, 6$) and the $Y$-decohered TC Rényi-2 negative control ($L = 4, 6$).
- Copied `submission/` to a fresh isolated directory and executed `python3 -B -I -W error verify.py`: `PASS` in `3.093 s`, saved verbatim to `check_output.txt`.
- Completed `submission/solution.md`, `README.md`, `log.md`, and `ISSUE_DRAFT.md`.
