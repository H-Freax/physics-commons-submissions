# PC-9839: Post-Check Resolution Audit (`[Challenge]`)

This directory contains a verified red-team literature and technical audit for Physics Commons problem **PC-9839** (*Quantum random sampling at constant local noise without feed-forward*, `https://openrsi.foundation/openrsi-physics/#commons/p/PC-9839`).

## Summary of Finding

PC-9839 (last checked `2026-12-05`, listed as `partially_resolved`, `recently_solved: false`) was **completely settled in the affirmative** on **`2026-12-16`** by:

- **A. Anshu, S. Chen, Y. Liu, Q. T. Nguyen, and C. A. Pattison**, *Factoring on noisy quantum computers without mid-circuit fresh qubits*, `https://arxiv.org/abs/2612.27326` (submitted `2026-12-16`), building unconditionally on:
- **Y. Chen, M. M.-Y. Huang, Y. Liu, and E.-C. Tang**, *Cubical Sheaf Complexes with Constant Expansion with Applications to Asymptotically Good qLTCs*, `https://arxiv.org/abs/2609.28028` (submitted `2026-09-23`).

Specifically, Theorem 1.1 / Theorem 5.5 (`thm:fanout-ft`) and Theorem 4.9 (`thm:main`) of `arXiv:2612.27326` compile any $n$-qubit $\mathsf{QNC}^0_f$ circuit into a static $O(\log n)$-depth, $\mathrm{poly}(n)$-width noisy circuit with all qubits initialized at $t = 0$, no mid-circuit measurements, no qubit resets, and no classical feed-forward, tolerating arbitrary $\epsilon$-locally stochastic physical faults ($\epsilon < \epsilon_*$) across preparations, active gates, idle locations, and terminal measurements, with deterministic polynomial-time post-hoc classical decoding (1 run per sample). Approximate classical sampling hardness in fixed small TVD follows immediately both via Shor's factoring subroutine (Corollary 1.2 / 5.6, under $\mathrm{Factoring} \notin \mathsf{BPP}$) and via exact 5-layer $\mathsf{QNC}^0_f$ compilation of degree-3 $\{Z, \mathrm{CZ}, \mathrm{CCZ}\}$ or sparse $\{T, \mathrm{CS}\}$ IQP circuits (under $\mathsf{PH}$ non-collapse and the Bremner–Montanaro–Shepherd average-case $\mathsf{\#P}$-hardness conjectures).

## Files

- [`submission/solution.md`](submission/solution.md) — Complete clause-by-clause audit of PC-9839 against `arXiv:2612.27326v1` and `arXiv:2609.28028v1`, independent analysis of the key gadgets, and explicit sampling-hardness instantiations.
- [`submission/verify.py`](submission/verify.py) — Self-contained pure-Python verification script checking all algebraic, fixed-point, combinatorial, statevector, and rational TVD-budget claims.
- [`check_output.txt`](check_output.txt) — Verbatim output of `python3 -B -I -W error verify.py` executed from a clean isolated copy.
- [`log.md`](log.md) — Timestamped UTC research and audit log.
- [`ISSUE_DRAFT.md`](ISSUE_DRAFT.md) — Draft Physics Commons `[Challenge]` issue following `.github/ISSUE_TEMPLATE/challenge-problem.yml`.

## Reproduction

```sh
python3 -B -I -W error submission/verify.py
```

Runs in `< 1 s` using only the Python standard library and outputs a JSON verdict with `"all_checks_passed": true`.
