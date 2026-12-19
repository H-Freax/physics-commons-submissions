# Research Log — PC-90388 (19 December 2026)

## 1. Source Inspection and Problem Setup
- Inspected GitHub issue #3386 (`OpenRSI-Foundation/physics-commons`), confirming the exact statement of `PC-90388` and the proposer's partial results (`proof.md`, `log.md` at pinned commit `c9b4d65794e42c45900d38006981fedbbba46d0e`).
- Downloaded and read the full LaTeX sources of:
  - Liehr, Omer, Pineau, and Taylor, arXiv:2612.01251v1 (`Completeness.tex`, including Theorem 1, Theorem 2, Lemma 1–3, Propositions 1–6, and Appendices A–G).
  - Freeman, Oikhberg, Pineau, and Taylor, arXiv:2210.05114v1 (`main.tex`, Sections 3 and 4 on SPR subspaces, orthogonal reduction, and ultraproducts).
  - Meckes and Meckes, arXiv:1210.2681 (`Theorem 15`, `Corollary 17`, and Section 5 on log-Sobolev inequalities for $\mathrm{SO}(n)$ and $\mathrm{U}(n)$).
  - Häggblom, arXiv:2609.28198v1 (abstract and real critical-threshold instability).

## 2. Finite-Dimensional Diagnostic Exploration (`python3`)
- Ran L-BFGS-B Stiefel-manifold minimization of $D_n(U_1, \dots, U_m)$ across dimensions $n \in [2, 24]$:
  - **Complex Haar $m = 4$ vs $m = 5$**: Haar $m = 4$ dropped $0.1666 \to 0.1459 \to 0.0190 \to 0.0112 \to 0.0150 \to 0.0098 \to 0.0049 \to 0.0042$ ($n = 2, 3, 4, 5, 6, 8, 12, 16$), while Haar $m = 5$ plateaued near $0.041$–$0.047$.
  - **Real $\mathrm{O}(n)$ control $m = 2$ vs $m = 3$**: Real Haar $m = 3$ stayed rock-solid at $0.145$–$0.193$ for $n = 4, 6, 8, 12, 16$, while $m = 2$ collapsed toward $0$.
  - **Structured complex $m = 4$ families**:
    - Prime MUBs ($p = 5, 7, 11, 13, 17$): $D_p \approx 0$ even for $m = 5$; $n = 3$ (4 MUBs = complete 2-design) gave $0.6058$; $n = 4$ (4 of 5 2-qubit MUBs) gave $0.0000$, while all 5 gave $0.5762$.
    - Powers of a single Haar unitary $\{I, U, U^2, U^3\}$ vs $+ U^4$: `Powers4` dropped to $0.010$–$0.018$ while `Powers5` stayed at $0.057$–$0.072$ ($n = 6, 8, 12$).
    - DFT + random diagonal phase masks (`I, F, F*D1, F*D2` vs `+ F*D3`): `DFT+D4` dropped to $0.0006$ at $n = 8$.
    - Three real orthogonal + 1 complex Haar unitary (`3Real+1Cplx`): collapsed immediately to $< 0.003$ for all $n = 3, 4, 5, 6, 8$!
    - Adversarial Riemannian minimax optimization of $(U_2, U_3, U_4)$ to maximize $D_n$: achieved $0.4834$ ($n=3$), $0.0815$ ($n=4$), $0.0315$ ($n=5$), $0.0125$ ($n=6$), still decaying sharply with $n$.

## 3. Theoretical Breakthroughs and Dead Ends Recorded

### Dead ends (recorded honestly)
- **Block-coupled interferometry ($L^2(Y) \oplus L^2(Y)$)**: Mixing $(f, g)$ with $I$, $(I, V; I, -V)/\sqrt{2}$, $(I, iV; I, -iV)/\sqrt{2}$ reduces to only two distinct moduli ($|g|$ and $|Vg|$) on $f = 0$, failing by [1, Proposition 6].
- **Graph / expander matching bases**: Sparse matching bases fail injectivity on vertex-cut supports and already require $2d + 1$ bases for a $d$-regular graph.
- **Disjoint-support subspace pigeonhole for $m = 3$**: Constructed arbitrarily large $M$-dimensional subspaces $\mathcal{A}, \mathcal{B}$ almost disjoint in settings $2$ and $3$, then recognized that $\mathcal{A} \oplus \mathcal{B}$ could sit inside an infinite-dimensional SPR subspace of $L^2([0,1])$ ([3]), and indeed the exact same construction works over $\mathbb{R}$ where $m_{\mathbb{R}} = 3$ succeeds!
- **Hilbert-Hotel packing of 5 settings into 3 or 4 via Cuntz isometries $S_1, S_2$**: Attempting to use $S_1, S_2$ as real/imaginary parts of a surjective complex unitary fails; analyzing why led directly to **Proposition 5.1 (Zero-Index Lemma)** ($\dim \ker(\operatorname{Im} U) = \dim \ker((\operatorname{Im} U)^T)$).
- **Cauchy-Binet determinant averaging for $2n \times n$ real isometries**: Forced $\epsilon(1-\epsilon) \le 1/16$ ($\epsilon \le 0.067$) rather than $\epsilon \to 0$.
- **Unrestricted universal $m_{\mathbb{C}} \ge 4$ via localized $Q_{1,A}(u) + Q_2(u) + Q_3(u)$**: Works cleanly in the free-probability limit ($\lambda_{\min}(\delta) = \delta^2/8 - \delta^3/8 + \delta^4/4 + O(\delta^5) \to 0$) and on $\mathbb{C}^n$ for basis vectors $e_k$, but for completely arbitrary non-free $(U_2, U_3)$ on $L^2([0,1])$ we cannot yet exclude $W(u)|_{u^\perp}$ staying bounded away from $1$ on all small-support $u$ without an additional global rigidity theorem.

### Rigorous results proved
1. **Theorem 1 & Corollaries 1A, 1B, 1C (Conjugation-Defect Joint Essential Spectrum Obstruction)**:
   - Discovered while explaining why `3Real+1Cplx` collapsed at every $n \ge 3$.
   - Abstracted to antilinear unitary involutions $J$ ($J^2 = I$), the symmetric complex-bilinear form $B(x, y) = \langle Jx, y \rangle$ (Lemma 3.1), and defect unitaries $R_j = U_j^* M_{\gamma_j} C U_j J$.
   - Proved via Calkin algebra inverse-closedness that any character on $C^*(1, \pi(R_1), \dots, \pi(R_m))$ forces $0 \in \sigma_{\mathrm{ess}}(\sum_j (R_j - \lambda_j I)^*(R_j - \lambda_j I))$, yielding orthogonal unit witnesses $\psi \perp J\psi$ with arbitrarily small amplitude distance.
   - Derived exact infinite-dimensional and quantitative finite-dimensional corollaries for: (1A) real-gauge + 1 arbitrary complex unitary + compact perturbations ($D_n \le 2\sin(\frac{\pi}{2n})$); (1B) arbitrary finite unimodular Coded Diffraction Patterns $I, M_{\alpha_j}\mathcal{F}M_{\theta_j}$ ($D_n \le 2\sin(\frac{\pi}{2L}) = O(n^{-1/(m-1)})$ via explicit 4-sparse even vectors, and $D_p \le 2\sin(\frac{\pi A}{p})$ for prime MUBs via consecutive quadratic residues); (1C) arbitrary finite time-evolution snapshots $M_{\alpha_j} e^{-i t_j H_0}$ of any time-reversal-invariant Hamiltonian.
2. **Theorem 2 (Exact Real Minimum $m_{\mathbb{R}} = 3$, Explicit Constant $C_{\mathbb{R}} = 2^{18}$)**:
   - Verified every constant in the $\mathrm{SO}(n)^3$ small-ball bound ($2^{3n-4} t^{n-2}$), covering bound ($(7/t)^{2n}$), union bound ($49^n 2^{9n-12} t^{n-6} < 1/4$ for $t = 2^{-17}, n \ge 45$), Ricci curvature of $\mathfrak{so}(n)$ ($\frac{n-2}{4}$), and Bakry–Émery fourth-moment bound ($M_T = 8 R_T^4 + 4096 L_T^4$).
   - Established as a meta-obstruction that disjoint-support/concentration methods cannot separate $m_{\mathbb{C}} = 3$ from $m_{\mathbb{C}} \ge 4$.
3. **Theorem 3 & Proposition 5.1 (Exact Global Tangent-Projection Bound, $W(u)$ Spectral Theory, Free Edge $\delta^2/8$, and Zero-Index Lemma)**:
   - Proved $\||U_j \frac{u+v}{\sqrt{2}}| - |U_j \frac{u-v}{\sqrt{2}}|\|_2 \le \sqrt{2} \|Q_j(u) v\|_2$, the unitary equivalence $W(u) \simeq \tilde{V}(u)^* \overline{\tilde{V}(u)}$, the exact spectral bottom $2\sin^2(\theta_{\min}(u)/4)$, its universal vanishing over $\|u\|_2 = 1$, the sharp balanced single-basis bound $\sqrt{2} \min_k \sin(\theta_{\min}(e_k)/4)$, and the free-probability edge $\delta^2/8 - \delta^3/8 + \delta^4/4 + O(\delta^5)$.

## 4. Independent Verification
- Wrote `submission/verify.py` and executed it via `python3 -I` on a fresh `/tmp/pc-check-PC-90388/` copy.
- First run caught an overly tight assertion (`rel_err < 2.0 * delta^2` vs true leading term $2.0 \delta^2$ from $+\delta^4/4$ at $\delta = 0.02$: `4.903944e-5` vs `4.900000e-5`). Verified the exact $+\delta^4/4$ coefficient analytically and numerically (`4.904e-5`), updated `verify.py` to test both the $O(\delta^4)$ and $O(\delta^5)$ expansions, and re-ran cleanly: all 7 suites passed (`check_output.txt`).
- Also verified Haar $n = 150, \delta = 0.1$ localized operator $T_A(u)|_{u^\perp}$ minimum eigenvalue (`0.001203` vs free limit `0.001146`).
