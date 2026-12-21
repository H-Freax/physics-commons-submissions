# PC-90410: Exhaustive Spectral Branch-Point Classification on $\operatorname{Re}\lambda \le 30$

This folder contains a rigorous analytical and computer-assisted partial resolution / major record improvement for **Physics Commons PC-90410** (Issue #3539): *"Can the Bloch–Torrey operator in a reflecting ball have branch orders other than two and four?"*

## Contents

- `submission/solution.md` — Full mathematical proof of Theorems 1–3, exact closed-form radial matrix elements, energy-weighted Lyapunov–Schur covering, window uniqueness proof, and complete catalog of all 7 continuum branch points with $\operatorname{Re}\lambda \le 30$.
- `submission/verify.py` — Standalone, self-contained rigorous verifier covering all 5 stages (rational Bernstein complement bounds, Parity-Isotropy bounds, Sturm-complete Bessel basis & Lemma 2 large-$g$ Harmonic Oscillator cutoffs, global Lyapunov–Schur covering with exact zero-gap step overlap + 7 branch-point window uniqueness proofs, 60-digit outward-rounded `mpmath.iv` $10^{-11}$ polynomial-witness certificates, and negative falsification tests).
- `submission/check_output.txt` and `check_output.txt` — Verbatim output from running `python3 -B -I -W error verify.py` on a fresh isolated copy.
- `log.md` — Chronological research and verification log.

## Reproduction

Requires Python 3 with `numpy`, `scipy`, and `mpmath`.

```bash
python3 -B -I -W error submission/verify.py
```

Exits with code `0` and 0 warnings (`verify.py` sets `OMP_NUM_THREADS=1` and `OPENBLAS_NUM_THREADS=1` internally to avoid BLAS thread contention), ending with the JSON verdict line:

```json
{"problem": "PC-90410", "verdict": "PASS", "re_lambda_exhaustively_classified": 30, "total_branch_points_re_le_30": 7, "orders_found": [2, 2, 2, 4, 4, 2, 4], "nonreal_branch_points_re_le_30": 0, "new_branch_points_certified": 3}
```
