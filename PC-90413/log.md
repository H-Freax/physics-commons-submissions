# Research & Verification Log — PC-90413

All timestamps are UTC (ISO-8601). No local machine paths are recorded.

## 2026-12-19T17:13Z — Baseline Audit
- Inspected Physics Commons Issue #3543 (PC-90413), Issues #3041, #3243, #3301, and the proposer repository (`hmyuuu/OP` at commit `c69c0c2ad698e907a82ca092f3fd0a089de5f190`, `research/OP-0001-least-d1u-target/`).
- Verified baseline bounds: $d + 2 \le N(d) \le C(d) \le 2p$ (odd $d$) or $3p$ (even $d$) for least odd prime $p \ge d - 1$; finite bounds $N(14) = 20$, $23 \le N(20) \le 31$, $25 \le N(21) \le 31$, $35 \le N(33) \le 61$, plus `#3243` cyclic witnesses at $d = 34 \to 79$ and $d = 38 \to 97$.
- Audited the proposer's `verify_all.py` methods: `check14` (column-pair threshold DFS), `order23` (fiber-sum & autocorrelation exhaustion for $21 \to 23$), and `order24` (order-8 quotient lifting for $21 \to 24$).

## 2026-12-19T17:16Z — Algebraic Upper-Bound Analysis & Entropy Thresholds
- Tested 2-coset and 3-coset cyclotomic constructions across even and odd $d$; confirmed multiplicative subgroup construction $f(x) = \omega^x \in \mathbb{F}_q$ whenever $d \mid (q - 1)$ (Theorem 4), yielding $N(d) \le C(d) \le 2d + 1$ whenever $2d + 1$ is a prime power (e.g., $d = 35 \to 71$, $d = 39 \to 79$, $d = 44 \to 89$, $d = 60 \to \mathbb{F}_{121}$, $d = 62 \to \mathbb{F}_{125}$).
- Derived the Prime-Power Exponential Construction (Theorem 3): replacing $x^2 \bmod p$ in McConnell–Gross by $g^x \in \mathbb{F}_q$ works for every prime power $q \ge d + 1$ (including even $2^k$ and odd $r^k$), strictly improving McConnell–Gross whenever a non-prime prime power lies between $d$ and the next prime (first at $d = 115, 117, 118, 119, 122, 123$ via $q = 121, 125$; even prime-power examples at $d = 2045, 2046$ via $q = 2^{11}$).
- Computed first-moment expected solution counts for random unstructured general and even d1u maps: random bulk solutions require $n \sim d^2 / (2 \ln d)$, explaining why unstructured local search easily solves $d = 14 \to 20$ and $d = 21 \to 31$ (even), struggles below $n \approx 65$ at $d = 33$, and succeeds near $n \approx 75$ at $d = 34$ and $n \approx 93$ at $d = 38$.

## 2026-12-19T17:21Z — Discovery of Theorem 1 (Cyclotomic Norm Obstruction at $|B| = d + 2$)
- Generalized `#3301`'s one-off parity obstruction at $20 \to 22$ to all even $d$ and all characters $\chi \in \widehat{B}$ with $\chi(t) = -1$ ($t$ the unique involution forced by the involution bound).
- Proved that $\chi(u_a) + \chi(v_a) = \chi(u_a) - \overline{\chi(u_a)}$ is purely imaginary for every $a \ne 0$, causing exact pairwise cancellation over $\{a, -a\}$ and vanishing on involutions, yielding $|S(\psi, \chi)|^2 = d$ in $\mathbb{Z}[\zeta_{\mathrm{ord}(\chi)}]$ for every real character $\psi$ of $A$.
- Verified that self-conjugacy of an unramified odd prime $p \mid d$ with odd $v_p(d)$ modulo $2^r m$ (plus the $r = 1$ non-square case for $d \equiv 0 \pmod 4$) analytically rules out $|B| = d + 2$ for 22 of the 44 open even dimensions $d \le 200$.

## 2026-12-19T17:25Z — Exact Exclusion of $d = 20 \to |B| = 24$
- Excluded $B = \mathbb{Z}_3 \times \mathbb{Z}_2^3$ analytically via $|B[2]| = 8 \implies |B| \ge 28 > 24$.
- Built order-8 quotient lifting solver (`exclude_20_24.cpp`) covering both $A = \mathbb{Z}_{20}$ and $A = \mathbb{Z}_2 \times \mathbb{Z}_{10}$ and both $H \in \{\mathbb{Z}_8, \mathbb{Z}_4 \times \mathbb{Z}_2\}$ with exact involution-shift constraints on $H[2]$.
- Result (0.18s):
  - $A = \mathbb{Z}_{20}$: 33,707 raw binary projections, 436 canonical classes $\to$ 1,256 ($\mathbb{Z}_8$) and 468 ($\mathbb{Z}_4 \times \mathbb{Z}_2$) order-4 lifts $\to$ 0 order-8 lifts.
  - $A = \mathbb{Z}_2 \times \mathbb{Z}_{10}$: 8,323 raw binary projections (cross-checked in pure Python), 37 canonical classes $\to$ 74 ($\mathbb{Z}_8$) and 4 ($\mathbb{Z}_4 \times \mathbb{Z}_2$) order-4 lifts $\to$ 0 order-8 lifts.
  - Positive control (relaxing cap from 3 to 4) found valid lifts for both domains.

## 2026-12-19T17:37Z — New Explicit Record Witnesses at $d = 34$ and $d = 38$
- Developed guided min-conflicts Tabu search with periodic stall-kicks for anti-periodic maps $f(x + d/2) = -f(x)$.
- Found verified d1u witnesses `d38_Z95`, then `d34_Z77`, then **`d34_Z75`** ($N(34) \le C(34) \le 75$, beating McConnell–Gross $111$ and `#3243`'s $79$) and **`d38_Z93`** ($N(38) \le C(38) \le 93$, beating McConnell–Gross $111$ and `#3243`'s $97$).
- Checked all new witnesses (including prime-power witnesses `d60_F121`, `d62_F125`, `d115_Z2xF121`, `d118_Z3xF121` and `d12_Z2xZ6_Z19`) directly with the proposer's `verify_all.py --check-map`: all 10 passed.

## 2026-12-19T17:42Z — Exact Exclusion of $d = 20 \to \mathbb{Z}_{23}$ and Proof of $N(20) \ge 25$
- Designed a threshold-canonicalized bitset pair-DFS with MRV and incremental pruning (`exclude_20_23.cpp`), partitioning $A$ into 10 cosets of an involution $a_0$ and breaking the full 160-element $\mathrm{Aff}_{a_0}(A)$ symmetry together with $\mathrm{Aff}(\mathbb{Z}_{23})$.
- Audited the subtle `s_same == s_flip` case in $\mathbb{Z}_{20}$ (cosets at distance $5 \pmod{10}$ share the order-4 shift $\pm 5$) and confirmed exact handling of all four differences.
- Validated on 13 positive and negative controls: `Z12->Z13` (SAT), `Z2xZ6->Z13..Z18` (UNSAT), `Z2xZ6->Z19` (SAT, non-cyclic positive control), `Z14->Z15,Z17,Z19` (UNSAT with exact threshold counts 76, 63, 80 matching `verify_all.py`), `Z14->Z20` (SAT), and full step-by-step trace acceptance of the normalized `#3243` `Z20->Z31` witness under threshold $z = 89$.
- Executed complete exhaustion on both domains:
  - $A = \mathbb{Z}_2 \times \mathbb{Z}_{10} \to \mathbb{Z}_{23}$: 60 thresholds, 64,603,754 nodes, 0 solutions (~26s). Independently cross-checked with alternate reference column $r_{c_1} = (0, 2)$: 120 thresholds, 80,963,598 nodes, 0 solutions (~46s).
  - $A = \mathbb{Z}_{20} \to \mathbb{Z}_{23}$: 60 thresholds, 94,415,570 nodes, 0 solutions (~30s).
- Combined with $|B| \le 22$ and $|B| = 24$ to establish **$N(20) \ge 25$**.

## 2026-12-19T17:55Z — Packaging and Fresh-Copy Verification
- Packaged `README.md`, `log.md`, `ISSUE_DRAFT.md`, `submission/solution.md`, `submission/verify.py`, `submission/exclude_20_24.cpp`, `submission/exclude_20_23.cpp`, and `submission/witnesses/*.json`.
- Executed full verification on a fresh isolated copy with `python3 -B -I verify.py` and recorded exact output in `check_output.txt`.
