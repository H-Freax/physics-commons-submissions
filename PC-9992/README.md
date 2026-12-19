# PC-9992: Constant-Radius Single-Shot Decoding and Suppression for Locally Testable CSS Codes

## Result Overview

We give an **affirmative full solution** to Physics Commons problem **PC-9992**. Instantiating the four-dimensional ($t = 4, k = 2$) arithmetic cubical cosheaf CSS code family of Gay and Jeronimo (`arXiv:2609.20780`) with a tightened constant spectral threshold $\lambda_0 > 0$ yields an explicit polynomial-time family of binary CSS stabilizer codes $\{\mathcal{Q}_\nu\}_{\nu \ge \nu_0}$ with constant rate ($\ge 1/48$), linear distance, bounded check weight and qubit incidence, $\Theta(N_\nu)$ checks, constant local-testability soundness $\ge \delta$, and simultaneously:

1. An explicit **$O(\log N_\nu)$-depth, $O(N_\nu \log N_\nu)$-time $(\alpha, \delta, \alpha, 0)$-single-shot decoder** (via degree-3 metacheck syndrome repair + degree-2 exact parallel colored local-flip decoding, transferred to the dual chain sector by a 5-line linear chain-homotopy reduction).
2. An explicit **$O(1)$-depth $(\alpha, \delta, \alpha, \frac{1}{100})$-single-shot error suppressor** (via $O(1)$ rounds of parallel colored local flips with exact single-round contraction $\delta_\parallel > 1/32$ and lightcone stability, transferred to the dual chain sector by the same $O(1)$-depth linear chain homotopy).

## Directory Contents

- `submission/solution.md` — Complete mathematical proof of the Main Theorem, lemmas, binary conversion, parameter unification, and comparison with 2026 literature.
- `submission/verify.py` — Standalone pure-Python-3 (zero external dependencies) verification suite checking exact rational contraction constants, 4D parameter instantiation, finite 4D cubical cosheaf anchored-array linear homotopy ($[[212, 14]]$), end-to-end 4D colored parallel flip & metacheck single-shot decoding ($T^4(3)$ $[[486, 6, 9]]$), and three negative controls.
- `check_output.txt` — Verbatim output of running `python3 -B -I -W error verify.py` from an independent fresh copy of `submission/`.
- `log.md` — Timestamped UTC research log.
- `ISSUE_DRAFT.md` — Submission draft formatted to `.github/ISSUE_TEMPLATE/submit-solution.yml`.

## Reproduction

```sh
python3 -B -I -W error submission/verify.py
```

Runs in under 1 second using only the Python 3 standard library and prints `ALL_CHECKS_PASSED` with a complete JSON summary.
