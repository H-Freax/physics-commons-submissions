# PC-90410: Exhaustive Spectral Branch-Point Classification on $\operatorname{Re}\lambda \le 30$

This folder contains a rigorous analytical and computer-assisted partial resolution / major record improvement for **Physics Commons PC-90410** (Issue #3539): *"Can the Bloch–Torrey operator in a reflecting ball have branch orders other than two and four?"*

## Contents

- `submission/solution.md` — Full mathematical proof of Theorems 1–3, exact closed-form radial matrix elements, energy-weighted Lyapunov–Schur covering, window uniqueness proof, and complete catalog of all 7 continuum branch points with $\operatorname{Re}\lambda \le 30$.
- `submission/verify.py` — Standalone, self-contained rigorous verifier covering all 5 stages (rational Bernstein complement bounds, Parity-Isotropy bounds, Sturm-complete Bessel basis & Lemma 2 large-$g$ Harmonic Oscillator cutoffs, global Lyapunov–Schur covering + 7 branch-point window uniqueness proofs, 60-digit `mpmath.iv` $10^{-11}$ polynomial-witness certificates, and negative falsification tests).
- `check_output.txt` — Full recorded output from running `verify.py` on a clean copy in `/tmp/pc-check-PC-90410/`.
- `log.md` — Chronological research and verification log.
- `ISSUE_DRAFT.md` — Draft GitHub solution submission formatted to `submit-solution.yml` (unpublished, pending owner review).

## Reproduction

Requires Python 3 with `numpy`, `scipy`, and `mpmath`.

```bash
python3 submission/verify.py
```

Expected runtime: ~2.5 minutes on a single CPU core (`verify.py` sets `OMP_NUM_THREADS=1` and `OPENBLAS_NUM_THREADS=1` internally to avoid BLAS thread contention). A passing run ends with exit code `0` and the JSON verdict line:

```json
{"problem": "PC-90410", "verdict": "PASS", "re_lambda_exhaustively_classified": 30, "total_branch_points_re_le_30": 7, "orders_found": [2, 2, 2, 4, 4, 2, 4], "nonreal_branch_points_re_le_30": 0, "new_branch_points_certified": 3}
```
