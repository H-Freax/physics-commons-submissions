# PC-90413 — Least Abelian Target Group for Differentially 1-Uniform Maps

Partial solution, independent verification of $d = 20$ exclusions, cyclotomic $|B| = d + 2$ obstruction, odd-order cyclic-target witnesses, and $d = 12$ non-cyclic domain separation for Physics Commons problem **PC-90413** (Issue #3543: *How small can the target group be in the Roy–Scott construction of weighted 2-designs?*), explicitly compared with published constructions (Roy–Scott 2007, McConnell–Gross 2008) and earlier-opened accepted submission **#3920** (Qian & Yu).

## Main Results & Scope

1. **Independent exact exclusions at $d = 20$ ($|B| = 23, 24 \implies N(20) \ge 25$, confirming `#3920`'s $N(20) \ge 28$):** Covers both abelian domains $\mathbb{Z}_{20}$ and $\mathbb{Z}_2 \times \mathbb{Z}_{10}$ and all abelian targets of order $\le 24$, independently confirming `#3920`'s exclusions at $|B| = 23, 24$ via an independent solver pipeline:
   - $|B| = 24$: $\mathbb{Z}_3 \times \mathbb{Z}_2^3$ excluded analytically by the involution bound ($|B[2]| = 8 \implies |B| \ge 28$); $\mathbb{Z}_{24}$ and $\mathbb{Z}_2 \times \mathbb{Z}_{12}$ excluded via exact order-8 quotient lifting (`0` survivors for both domains, plus pure-Python cross-check).
   - $|B| = 23$: $\mathbb{Z}_{23}$ excluded via complete threshold-canonicalized bitset pair-DFS with MRV and incremental pruning (`64,603,754` nodes for $\mathbb{Z}_2 \times \mathbb{Z}_{10}$, `94,415,570` nodes for $\mathbb{Z}_{20}$, `0` solutions; validated on 13 positive/negative controls and independently cross-checked under an alternate symmetry-breaking column).
2. **Cyclotomic Norm Obstruction at $|B| = d + 2$ (Theorem 1 — equivalent to `#3920`):** Excludes $|B| = d + 2$ analytically for every even $d \equiv 0 \pmod 4$ that is not a perfect square, and whenever an odd prime $p \mid d$ with odd $v_p(d)$ satisfies $p^j \equiv -1 \pmod{2^r m}$ for $2^r \parallel (d + 2)$ and squarefree $m \mid ((d + 2)/2^r)$ (giving $N(d) \ge d + 3$ whenever $|B| = d + 1$ is excluded, covering **22 of the 44** open even dimensions $d \le 200$).
3. **Explicit witnesses for odd-order cyclic targets and $d = 12$ non-cyclic domain separation:**
   - **All cyclic targets (`#3920` stronger via CRT):** By the Chinese remainder theorem, `#3920`'s targets $\mathbb{Z}_2 \times \mathbb{Z}_{37} \cong \mathbb{Z}_{74}$ ($\gcd(2, 37) = 1$) and $\mathbb{Z}_2 \times \mathbb{Z}_{41} \cong \mathbb{Z}_{82}$ ($\gcd(2, 41) = 1$) are cyclic of even orders $74$ and $82$, so `#3920` holds the stronger bounds $C(34) \le 74$ and $C(38) \le 82$ for the class of **all cyclic targets** (as well as general abelian targets).
   - **$38 \to \mathbb{Z}_{93}$** (`submission/witnesses/d38_Z93.json`): within the explicitly restricted **odd-order cyclic target class**, gives an order-$93$ improvement over `#3243` ($97$) and `#3920`'s documented order-$95$ odd-order cyclic example (`38 -> C95`).
   - **$34 \to \mathbb{Z}_{75}$** (`submission/witnesses/d34_Z75.json`): within the **odd-order cyclic target class**, improves `#3243` ($79$) and gives an independent anti-periodic **order-$75$ tie** with `#3920`'s documented odd-order cyclic example (`34 -> C75`).
   - **Non-cyclic domain separation for cyclic targets at $d = 12$:** $A = \mathbb{Z}_2 \times \mathbb{Z}_6$ admits no d1u map into any cyclic target $\mathbb{Z}_n$ (even or odd) for $n \le 18$, with minimal cyclic witness into $\mathbb{Z}_{19}$ (`submission/witnesses/d12_Z2xZ6_Z19.json`), contrasting with $C(12) = 13$.
4. **Verified realizations of published constructions (Propositions 3 & 4 — credited to literature):** Explicit verified witness JSONs for **Roy–Scott (2007) Proposition IV.4** ($d = 35 \to 71$, $d = 39 \to 79$, $d = 44 \to 89$ already published in Roy–Scott's Section IV table, plus $60 \to \mathbb{F}_{121}$, $62 \to \mathbb{F}_{125}$) and for **McConnell–Gross (2008) Propositions 8 & 10 applied to Roy–Scott Proposition IV.3** ($115 \to \mathbb{Z}_2 \times \mathbb{F}_{121}$, $118 \to \mathbb{Z}_3 \times \mathbb{F}_{121}$).

## Reproduction Instructions

Requires Python 3.10+ (standard library only) and `g++` with C++17 and OpenMP support. Run from a fresh copy of `submission/`:

```sh
python3 -B -I submission/verify.py
```

Total runtime is approximately 60 seconds on a 16-core machine (or ~3 seconds with `--controls-only` to run all witness checks, negative controls, analytic theorem checks, full $|B|=24$ exclusion, and all 13 controls of the $|B|=23$ solver without repeating the 55-second $d = 20 \to \mathbb{Z}_{23}$ exhaustion). Single-map verification compatible with the proposer's `verify_all.py --check-map` format:

```sh
python3 -B -I submission/verify.py --check-map submission/witnesses/d34_Z75.json
```

## File Inventory

- `README.md` — summary, reproduction steps, and file inventory.
- `log.md` — timestamped research and verification log.
- `submission/check_output.txt` and `check_output.txt` — exact stdout captured from running `python3 -B -I -W error verify.py` on a fresh copy, ending with `VERDICT_JSON`.
- `submission/solution.md` — complete self-contained mathematical proof manuscript.
- `submission/verify.py` — standalone verifier (Python 3 stdlib + compiles/runs C++17 exact engines in a temporary directory).
- `submission/exclude_20_24.cpp` — complete order-8 quotient lifting exclusion for $d = 20 \to |B| = 24$.
- `submission/exclude_20_23.cpp` — complete threshold-canonicalized bitset pair-DFS exclusion for $d = 20 \to \mathbb{Z}_{23}$ plus 13 controls.
- `submission/witnesses/*.json` — 10 explicit verified d1u witness JSON files (`verify_all.py --check-map` compatible).
