# Physics Commons PC-90434: Unconditional Lower Bounds & Zero-Ancilla Sub-Polynomial Uniform Synthesis for the Exact QFT

This directory contains a complete, self-contained mathematical proof manuscript and standalone independent verification suite advancing **Physics Commons PC-90434** (GitHub Issue #3550): *Can the exact $n$-qubit quantum Fourier transform be implemented in $O(n)$ gates?*

## Key Results

1. **Theorem 1 — Universal Unconditional $(3 - o(1)) n$ All-to-All Lower Bound:** For every $n \ge 1$ and prime $p \ge 2$, every exact (even non-uniform, adaptive, ancilla-assisted, free-1q) implementation of $F_{p^n}$ requires at least
   $$S_2(F_{p^n}) \ge \max\!\left(n - 1,\; \left\lceil \frac{3n - 6}{2} \right\rceil,\; 3n - 38\, n^{2/3}\right)$$
   two-qudit gates (asymptotically $3n - (35.91 + o(1)) n^{2/3}$), tripling the prior $n - 1$ connectivity lower bound of Cleve–Watrous (2000) and Dong–Fan (Dec 2026). Together with exact obstructions $S_2(F_{p^3}) \ge 3$ and $S_2(F_{p^4}) \ge 5$, this strictly beats $n - 1$ for every $n \ge 3$. Jointly across $b \ge 1$ registers with arbitrary cross-register gates, $S_2(F_{p^n}^{\otimes b}) \ge b(3n - 38\, n^{2/3})$.
2. **Theorem 2 — First Polynomial-Time Uniform Zero-Ancilla Sub-Polynomial Exact QFT:** Using projective Lagrange interpolation on signed powers of two, generalized $k$-term zero-ancilla Cuccaro bit-shaving, and dynamic branching $k(m) = \lceil 2^{0.72\sqrt{\log_2 m}} \rceil$, we construct a single polynomial-time uniform exact coherent circuit family for $F_{2^n}$ using **zero ancillas** ($a(n) = 0$) and total gate count $O(n \cdot 2^{3\sqrt{\log_2 n}})$ (and $O_\varepsilon(n \cdot 2^{(2\sqrt{2}+\varepsilon)\sqrt{\log_2 n}})$ for every fixed $\varepsilon > 0$), strictly beating Kahanamoku-Meyer & Yao (`arXiv:2403.18006v4`, $O_\varepsilon(n^{1+\varepsilon})$) for all $\varepsilon > 0$ simultaneously.
3. **Theorem 3 — General Separator-Bounded, $H$-Minor-Free, and $d$-Dimensional Hardware Lower Bounds:** Any hereditary circuit-graph class admitting weighted $2/3$-separators of size $\le c P^\alpha$ ($\frac{1}{2} \le \alpha < 1$) satisfies $S_2(U_{n,L}) = \Omega_\alpha(c^{-1/\alpha} b n L^{(1-\alpha)/\alpha})$. This yields $S_2(F_{p^n}) = \Omega(h^{-3} n^2)$ for $K_h$-minor-free circuit graphs and $S_2(F_{p^n}) = \Omega_d(n^{1+1/d})$ for any $d$-dimensional Euclidean local quantum hardware unfolded in time (e.g. $\Omega(n^{3/2})$ on 2D chips and $\Omega(n^{4/3})$ on 3D chips), regardless of ancilla count or chip dimensions.
4. **Theorem 4 — Exact Small-$n$ Optima, $\binom{n}{2}$ Zero-Ancilla Family, and Algebraic Obstruction:** Establishes $S_2(F_4) = C_{\mathrm{tot}}(F_4) = 1$, $S_2(F_8) = C_{\mathrm{tot}}(F_8) = 3$ (exact!), narrows $S_2(F_{16}) \in \{5, 6\}$, gives a uniform zero-ancilla $\binom{n}{2}$-gate exact family (0 one-qubit gates, verified against the proposer's `--check-json` verifier), and proves that exact synthesis over any subfield $K/\mathbb{Q}$ of degree $D$ is impossible for all $n > 1 + \log_2 D$.

## File Inventory

- `README.md` — Summary, reproduction instructions, and file inventory.
- `log.md` — Timestamped research and verification log.
- `submission/solution.md` — Self-contained mathematical manuscript with complete proofs of Theorems 1–4.
- `submission/verify.py` — Standalone pure Python 3 standard-library verifier (outward-rounded 50-digit interval arithmetic + exact qubit-level simulations + negative/falsification controls).
- `submission/circuit_F4_1gate.json` — Exact 1-gate zero-ancilla circuit for $F_4$ (passes proposer `--check-json`).
- `submission/circuit_F8_3gates.json` — Exact optimal 3-gate zero-ancilla circuit for $F_8$ (passes proposer `--check-json`).
- `submission/circuit_F16_6gates.json` — Exact 6-gate zero-ancilla circuit for $F_{16}$ (passes proposer `--check-json`).
- `check_output.txt` — Verbatim stdout from fresh-copy execution of `verify.py`.
- `ISSUE_DRAFT.md` — Physics Commons solution submission draft formatted per `submit-solution.yml`.

## Reproduction

Run the standalone verification suite with zero third-party dependencies:

```bash
cd submission
python3 -W error -B -I verify.py
```

To verify the exported exact small-$n$ circuits against the proposer's candidate checker (`verify.py --check-json` from the proposal repository):

```bash
python3 -W error -B -I <proposer_verify.py> --check-json submission/circuit_F4_1gate.json
python3 -W error -B -I <proposer_verify.py> --check-json submission/circuit_F8_3gates.json
python3 -W error -B -I <proposer_verify.py> --check-json submission/circuit_F16_6gates.json
```
