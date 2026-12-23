# PC-11169: Sparse Quantum PCP for Efficiently Accessible Hamiltonian Matrices (Revision 2)

This directory contains the revised partial-result submission and verification package for Physics Commons **PC-11169** (*Sparse quantum PCP for efficiently accessible Hamiltonian matrices*, [problem page](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11169)).

## Contents

- `submission/solution.md`: Complete, self-contained mathematical proofs of Theorems 1–6 (exact $\|Q\|_{1 \to 1} = 1$ classification; deterministic $O(1)$-sparsity overlapping-MGG expander sparsification; self-contained Detectability Lemma soundness bound via [AAV16, Lemma 2] output-state energy $\langle\phi|H_{\mathrm{sum}}|\phi\rangle$ and $H_{\mathrm{sum}} \succeq r_{\min} H$; unconditional $O(1)$-sparse stoquastic PCP for $\mathsf{MA}$ restricted to substochastic $I - H$ with dimension-dependent walk bound $T = O(n/c)$ and normalized $9$-row-sparse $H_{\mathrm{MA}} = \frac{1}{4}(I_W \otimes L_G) + \frac{1}{2} D_{\mathrm{rej}}$; exact full block-edge graph characterization of the common ground space $\ker(H)$ in Theorem 3(3); $\Omega(\alpha^{2L})$ unbiased entrywise mean-square barrier; $\exp(\Omega(\sqrt{\gamma L}))$ barrier under full image/kernel separation (6.3) for two specified families; matching $\exp(O(\sqrt{L}\ln(1/\varepsilon)))$ randomized Chebyshev-$\ell_1$ upper bound for $Q_{\mathrm{prop}, H}^{\otimes L}$ at fixed $0 < \varepsilon < 1/2$; exact $\{H, T\}$ local-basis minimax immunity $(1+\alpha_*)/2 \approx 1.093181574 > 1$; and Theorem 6's obstruction from [GL22, Definition 5.1 and Theorems 4.3, 5.2] to a fixed valid succinct witness family covering all YES instances at constant overlap).
- `submission/verify.py`: Standalone Python verification script (NumPy + SciPy, 7 suites under `python3 -u -B -I -W error`) testing every theorem, lemma, explicit constant, constructive algorithm, and all reproduced referee counterexamples.
- `submission/check_output.txt` and `check_output.txt`: Verbatim verification output from running `submission/verify.py` in a fresh isolated directory under `python3 -u -B -I -W error`.
- `log.md`: Timestamped UTC research and revision log.
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md`: Prepared issue update and point-by-point referee response.

## Running Verification

```bash
python3 -u -B -I -W error submission/verify.py
```
