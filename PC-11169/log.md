# Research Log — PC-11169 (Sparse Quantum PCP)

All timestamps are in UTC.

- **2026-12-19T21:21:00Z — Workspace inspection & primary literature audit.**
  - Verified PC-11169 entry in `problems/index.json` (`status: open`, `has_checker: false`, primary source `arXiv:2510.01333`).
  - Audited 2025–2026 quantum PCP and sparse Hamiltonian literature (`arXiv:2510.01333`, `arXiv:2606.09588`, `arXiv:2610.04952`, `arXiv:2609.20780`, `arXiv:2605.02211`, `arXiv:2605.02845`, `arXiv:2111.09079`, `arXiv:1901.05270`, `arXiv:1804.11084`). Confirmed PC-11169 remains genuinely open as of late 2026.
  - Downloaded and read the full LaTeX source of Bergamaschi–Metger–Vidick–Zhang (`arXiv:2510.01333`), specifically Section 1.2 ("Sparse quantum PCP"), Section 7 (Iterated Amplification), Section 8 (Equitable Local Hamiltonians), and Appendix A (Anshu's Detectability Lemma one-shot amplification). Also read Section 5 of Gharibian–Le Gall (`arXiv:2111.09079`) and Aharonov–Grilo (`arXiv:1901.05270`).

- **2026-12-19T21:26:00Z — Structural analysis of tensor-product sparsification and first false-lead correction.**
  - Proved Corollary 1.1: a Hermitian projector has row sparsity $1$ iff diagonal; every non-diagonal projector has $s(Q) \ge 2$, giving $s(\bigotimes_j Q_j) \ge 2^{L'}$ for BMVZ terms.
  - Initial intuition tested whether $\mathrm{AND}_L$ Fourier sparsity was exponential; immediately caught and corrected this by noting that $\varepsilon$-biased sets give $O(L/\varepsilon^2)$ Fourier sparsity and $\ell_1$-norm $1$ for $|+\rangle\langle +|^{\otimes L}$ (which has $\|Q\|_{1\to 1} = 1$).
  - Contrasted $|+\rangle\langle +|^{\otimes L}$ with $P = (I_4 - |++\rangle\langle ++|)^{\otimes L}$ ($\|Q\|_{1\to 1} = 3/2 > 1$). Solved the exact symmetrized LP up to $L = 64$, observing $\exp(\Theta(\sqrt{L}))$ growth in minimum Fourier $\ell_1$-norm (e.g., for $\varepsilon = 0.25$: $L = 4 \to 2.00$, $L = 16 \to 14.38$, $L = 36 \to 129.36$, $L = 64 \to 1233.78$).
  - Proved the exact Hoeffding convex-ordering bound $|K(k,u)| \le (1 - 2k/(3L))^u \le 2^{-u}$ for $k \ge 3L/4$ and combined it with a self-contained 2-line discrete Markov inequality (Lemma 4.1) and $X^u$-twirling to obtain an unconditional $\exp(\Omega(\sqrt{\gamma L}))$ lower bound for *arbitrary* sparse energy-promise-preserving replacements (Theorem 4B(2)).

- **2026-12-19T21:31:00Z — Discovery of the exact $\|Q\|_{1 \to 1} = 1$ dichotomy and affirmative sparse stoquastic PCP.**
  - Proved Theorem 1: a nonzero Hermitian projector satisfies $\|Q\|_{1 \to 1} = 1$ iff it is a phase-dressed block-uniform projector $Q = \sum_\alpha |u_\alpha\rangle\langle u_\alpha|$ on disjoint blocks $C_\alpha$.
  - Observed that Kitaev's Hadamard propagation projector has $\|Q_{\mathrm{prop}, H}\|_{1 \to 1} = (1+\sqrt{2})/2 \approx 1.2071 > 1$, whereas all classical reversible / monomial gate propagation terms, diagonal checks, $|+\rangle\langle +|$, and even $I_4 - |\Phi^+\rangle\langle\Phi^+|$ satisfy $\|Q\|_{1 \to 1} = 1$.
  - Constructed the explicit **Overlapping Margulis–Gabber–Galil Expander** $W_N$ (Lemma 2.1) for arbitrary block sizes $N > 64$, proving $W_N \succeq 0$ and spectral gap $\ge 7/128$ via the parallelogram law, yielding Theorem 2: deterministic $O(1)$-row-sparse sparsification with exact one-sided and two-sided operator sandwich $(1-\delta)(I-P) \preceq I - \widetilde{P} \preceq I - P$.
  - Checked whether $\mathsf{StoqMA}$ admits strong error reduction (`arXiv:2010.02835` shows this is equivalent to $\mathsf{StoqMA} = \mathsf{MA}$) and verified consistency of Theorem 3 (unconditional $O(1)$-sparse stoquastic PCP for $\mathsf{MA}$) with Aharonov–Grilo (`arXiv:1901.05270`): Aharonov–Grilo's $\mathsf{NP}$ upper bound requires $O(1)$ locality, whereas $O(1)$ row sparsity avoids it. Also derived the direct 9-row-sparse $\mathsf{MA}$ expander-Laplacian construction $H_{\mathrm{MA}} = \frac{1}{2}(I_W \otimes L_{G_m}) + \frac{1}{2} D_{\mathrm{rej}}$.

- **2026-12-19T21:35:00Z — Monomial-symmetry twirling for general Kitaev gates, Chebyshev upper bound, and local-basis immunity.**
  - Discovered the order-16 monomial symmetry group of $Q_{\mathrm{prop}, H}$ (commutant dimension $2$) and the order-8 monomial symmetry group $G_{\mathrm{ry}}$ of $Q_{\mathrm{prop}, R_y(\theta)}$ for *all* $\theta$ (commutant dimension $4$, spanned by four pairwise disjoint 1-sparse monomial Hermitian unitaries $\{E_0, E_1, E_2, E_3\}$).
  - Proved Theorem 4B(1): unconditional $\exp(\Omega(\sqrt{\gamma L_{\mathrm{nm}}}))$ sparsity lower bound for arbitrary mixed non-monomial single-qubit propagation tensor products, without requiring spectral-norm approximation or unbiasedness.
  - Proved Theorem 4C: matching explicit randomized Chebyshev-$\ell_1$ 1-sparse monomial sampler with row sparsity $\exp(O(\sqrt{L}\ln(1/\varepsilon)))$, pinning down $\log s_{\min}(Q_{\mathrm{prop}, H}^{\otimes L}, \varepsilon) = \Theta(\sqrt{L})$ and pushing BMVZ sparsification from $L = O(\log n)$ to $L = \Theta(\log^2 n)$.
  - Proved Lemma 5.1 (Clock-Basis Invariance Lemma) and Theorem 5 (exact $\{H, T\}$ single-qubit product-basis minimax $\alpha_* \approx 1.186363148$, $(1+\alpha_*)/2 \approx 1.093181574 > 1$).

- **2026-12-19T21:40:19Z — Verification script implementation and bug catch.**
  - Wrote `submission/verify.py` covering 7 independent verification suites + negative controls.
  - First run caught a sign flip in the definition of $E_3$ in `verify.py` (`[[0, -1j*Y], [1j*Y, 0]]` vs `[[0, 1j*Y], [-1j*Y, 0]]` since $R_y(\theta) = \cos\theta I - i\sin\theta Y$). Fixed `E3`, added an explicit random $16 \times 16$ mixed-angle twirling check, and confirmed all 7 suites pass in 1.15 s under `python3 -B -I -W error`.

- **2026-12-19T21:46:53Z — Final solution writeup and independent fresh-copy verification.**
  - Wrote and proofread `submission/solution.md` (removing all informal phrasing and resolving a symbol reuse of $b$ in Proof of Theorem 4B(2)).
  - Copied `submission/` to a fresh isolated temporary directory and executed `python3 -B -I -W error verify.py`, saving verbatim output to `check_output.txt` (`ALL_CHECKS_PASSED`, 7/7 suites, 1.15 s).
  - Generated `README.md`, `log.md`, and `ISSUE_DRAFT.md`, followed by privacy and hygiene audit.
