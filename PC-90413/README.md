# PC-90413 — Least Abelian Target Group for Differentially 1-Uniform Maps

Partial solution and improved upper/lower bounds for Physics Commons problem **PC-90413** (Issue #3543: *How small can the target group be in the Roy–Scott construction of weighted 2-designs?*).

## Main Results

1. **Tightened lower bound at $d = 20$:** **$N(20) \ge 25$** (advancing the baseline interval from $23 \le N(20) \le 31$ to **$25 \le N(20) \le 31$**), covering both abelian domains $\mathbb{Z}_{20}$ and $\mathbb{Z}_2 \times \mathbb{Z}_{10}$ and all abelian target groups of order $\le 24$.
   - $|B| = 24$: $\mathbb{Z}_3 \times \mathbb{Z}_2^3$ excluded analytically by the involution bound ($|B[2]| = 8 \implies |B| \ge 28$); $\mathbb{Z}_{24}$ and $\mathbb{Z}_2 \times \mathbb{Z}_{12}$ excluded via exact order-8 quotient lifting (`0` survivors for both domains).
   - $|B| = 23$: $\mathbb{Z}_{23}$ excluded via complete threshold-canonicalized bitset pair-DFS with MRV and incremental pruning (`64,603,754` nodes for $\mathbb{Z}_2 \times \mathbb{Z}_{10}$, `94,415,570` nodes for $\mathbb{Z}_{20}$, `0` solutions; validated on 13 positive/negative controls and independently cross-checked under an alternate symmetry-breaking column).
2. **General lower-bound theorem (Cyclotomic Norm Obstruction, Theorem 1):** Proves **$N(d) \ge d + 3$** analytically for every even $d \equiv 0 \pmod 4$ that is not a perfect square, and more generally whenever an odd prime $p \mid d$ with odd $v_p(d)$ satisfies $p^j \equiv -1 \pmod{2^r m}$ for $2^r \parallel (d + 2)$ and any squarefree $m \mid ((d + 2)/2^r)$. This excludes $|B| = d + 2$ on **22 of the 44** open even dimensions $d \le 200$ (including $d = 20, 44, 56, 68, 76, 84, 92, 104, 114, 116, 132, 140, 152, 154, 160, 164, 176, 182, 184, 186, 188, 200$).
3. **General upper-bound strengthenings (Theorems 3 & 4):**
   - **Prime-power exponential bound:** $N(d) \le C(d) \le 2q$ (odd $d$) or $3q$ (even $d$) for *every* prime power $q \ge d + 1$ (even or odd), strictly beating McConnell–Gross's $2p / 3p$ whenever a non-prime prime power lies between $d$ and the next prime (e.g., $d = 115 \to 242 < 254$, $d = 118 \to 363 < 381$, $d = 2045 \to 4096 < 4106$).
   - **Multiplicative subgroup bound:** $N(d) \le C(d) \le q$ whenever $d \mid (q - 1)$ for a prime power $q$, giving $C(d) \le 2d + 1$ whenever $2d + 1$ is a prime power (e.g., $d = 35 \to 71 < 74$, $d = 39 \to 79 < 82$, $d = 44 \to 89 < 129$, $d = 60 \to 121 < 177$, $d = 62 \to 125 < 183$).
4. **New explicit record witnesses on open even dimensions:**
   - **$N(34) \le C(34) \le 75$** (`submission/witnesses/d34_Z75.json`, improving McConnell–Gross $111$ and `#3243`'s $79$).
   - **$N(38) \le C(38) \le 93$** (`submission/witnesses/d38_Z93.json`, improving McConnell–Gross $111$ and `#3243`'s $97$).
   - **$47 \le N(44) \le 89$** (tightened from $46 \le N(44) \le 129$ by Theorems 1 and 4).
   - **Non-cyclic domain separation at $d = 12$:** $A = \mathbb{Z}_2 \times \mathbb{Z}_6$ admits no d1u map into $\mathbb{Z}_n$ for $n \le 18$, with minimal cyclic witness into $\mathbb{Z}_{19}$ (`submission/witnesses/d12_Z2xZ6_Z19.json`), contrasting with $C(12) = 13$.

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
- `check_output.txt` — exact stdout captured from running `python3 -B -I verify.py` on a fresh copy, ending with `VERDICT_JSON`.
- `ISSUE_DRAFT.md` — formatted Physics Commons solution submission draft.
- `submission/solution.md` — complete self-contained mathematical proof manuscript.
- `submission/verify.py` — standalone verifier (Python 3 stdlib + compiles/runs C++17 exact engines in a temporary directory).
- `submission/exclude_20_24.cpp` — complete order-8 quotient lifting exclusion for $d = 20 \to |B| = 24$.
- `submission/exclude_20_23.cpp` — complete threshold-canonicalized bitset pair-DFS exclusion for $d = 20 \to \mathbb{Z}_{23}$ plus 13 controls.
- `submission/witnesses/*.json` — 10 explicit verified d1u witness JSON files (`verify_all.py --check-map` compatible).
