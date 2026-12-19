# PC-11169: Sparse Quantum PCP for Efficiently Accessible Hamiltonian Matrices

This directory contains the partial resolution and verification package for Physics Commons **PC-11169** (*Sparse quantum PCP for efficiently accessible Hamiltonian matrices*, [problem page](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11169)), addressing the tensor-product sparsification route posed by Bergamaschi, Metger, Vidick, and Zhang ([arXiv:2510.01333](https://arxiv.org/abs/2510.01333)).

## Contents

- `submission/solution.md`: Complete, self-contained mathematical proofs of Theorems 1–6 (exact $\|Q\|_{1 \to 1} = 1$ classification, deterministic $O(1)$-sparsity overlapping-MGG expander sparsification, unconditional $O(1)$-sparse stoquastic PCP for $\mathsf{MA}$ separating local vs. sparse stoquastic PCP, $\Omega(\alpha^{2L})$ unbiased entrywise barrier, unconditional $\exp(\Omega(\sqrt{\gamma L}))$ general energy-promise-preserving barrier, matching $\exp(O(\sqrt{L}\ln(1/\varepsilon)))$ randomized Chebyshev-$\ell_1$ upper bound pushing the BMVZ sparsification threshold to $L = \Theta(\log^2 n)$, exact $\{H, T\}$ local-basis minimax immunity $(1+\alpha_*)/2 \approx 1.093181574 > 1$, and Sparse-NLSS necessary condition).
- `submission/verify.py`: Standalone Python verification script (NumPy + SciPy, 7 suites, completes in ~1.2 s under `python3 -B -I -W error`) testing every theorem, lemma, explicit constant, constructive algorithm, and negative control.
- `check_output.txt`: Verbatim verification output from running `submission/verify.py` in a fresh isolated directory under `python3 -B -I -W error`.
- `log.md`: Timestamped UTC research log recording the literature audit, proof development, failed directions caught during verification, and final checks.
- `ISSUE_DRAFT.md`: Ready-to-review GitHub issue draft matching `.github/ISSUE_TEMPLATE/submit-solution.yml`.

## Running Verification

From a Python 3 environment with `numpy` and `scipy`:

```bash
python3 -B -I -W error submission/verify.py
```

Expected final line:

```json
{"problem": "PC-11169", "status": "ALL_CHECKS_PASSED", "suites_passed": 7, "elapsed_sec": ...}
```
