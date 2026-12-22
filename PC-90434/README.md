# Physics Commons PC-90434: Unconditional Lower Bounds & Zero-Ancilla Sub-Polynomial Uniform Synthesis for the Exact QFT

This directory contains a complete, self-contained mathematical proof manuscript and standalone independent verification suite advancing **Physics Commons PC-90434** (GitHub Issue #3550): *Can the exact $n$-qubit quantum Fourier transform be implemented in $O(n)$ gates?*

## Key Results

1. **Theorem 1 — Universal Unconditional $(3 - o(1)) n$ All-to-All Lower Bound:** For every $n \ge 1$ and prime $p \ge 2$, every exact (even non-uniform, adaptive, ancilla-assisted, free-1q) implementation of $F_{p^n}$ requires at least
   $$S_2(F_{p^n}) \ge \max\!\left(n - 1,\; \left\lceil \frac{3n - 6}{2} \right\rceil,\; 3n - 38\, n^{2/3}\right)$$
   two-qudit gates (asymptotically $3n - (35.91 + o(1)) n^{2/3}$), tripling the prior $n - 1$ connectivity lower bound of Cleve–Watrous (2000) and Dong–Fan (Dec 2026). Together with exact obstructions $S_2(F_{p^3}) \ge 3$ and $S_2(F_{p^4}) \ge 5$, this strictly beats $n - 1$ for every $n \ge 3$. Jointly across $b \ge 1$ registers with arbitrary cross-register gates, $S_2(F_{p^n}^{\otimes b}) \ge b(3n - 38\, n^{2/3})$.
2. **Theorem 2 — Polynomial-Time Uniform Zero-Ancilla Sub-Polynomial Exact QFT:** Building on Kahanamoku-Meyer & Yao (`arXiv:2403.18006v4`, Appendices B, C.2, F.1–F.2) and Halpenny–Sireesh–Wallden (`arXiv:2611.26605v1`, Lemma 2.4), we supply an explicit computable integer branching schedule $k(m) = 2^{\lceil (p/q)\lceil \sqrt{\lceil \log_2 m \rceil} \rceil \rceil}$, valid width cutoff, $O(k^4 m)$ per-level accounting, and $\operatorname{poly}(n, p)$ uniformity proof yielding a zero-ancilla exact coherent circuit family for $F_{2^n}$ of size $O(n \cdot 2^{3\sqrt{\log_2 n}})$ (and $O_\varepsilon(n \cdot 2^{(2\sqrt{2}+\varepsilon)\sqrt{\log_2 n}})$ for every fixed $\varepsilon > 0$), strictly beating $O_\varepsilon(n^{1+\varepsilon})$ for all $\varepsilon > 0$ simultaneously.
3. **Theorem 3 — General Separator-Bounded, $K_h$-Minor-Free, and Fixed-Site $d$-Dimensional Hardware Lower Bounds:** (A) Any hereditary circuit-graph class admitting weighted $2/3$-separators of size $\le c P^\alpha$ ($\frac{1}{2} \le \alpha < 1$) satisfies $S_2(U_{n,L}^{\otimes b}) = \Omega_\alpha(c^{-1/\alpha} b n L^{(1-\alpha)/\alpha})$. Combining the $O(h\sqrt{P})$ unweighted balanced separators for $K_h$-minor-free graphs of Conroy–Le–Spalding-Jamieson (`arXiv:2611.00663v1`, Theorem 1) and Lin (`arXiv:2610.40270v4`, Theorem 1.2) with repeated splitting of the unique overweight component (Lemma 3.1) yields weighted $2/3$-separators of size $O(h\sqrt{P})$ and hence the multi-copy cutoff-sensitive bound $S_2(U_{n,L}^{\otimes b}) = \Omega(b n L / h^2)$ (distinguished from the one-copy full-QFT bound $S_2(F_{p^n}) = \Omega(n^2/h^2)$ that already follows directly from one weighted separator and Dong–Fan `arXiv:2612.20597v1`, Eq. (4.9)). (B) By a direct randomly shifted spatial-grid cut proof under explicit fixed-site, bounded-density ($\le \rho$ qudits/unit cube), and bounded-range ($\le R$) assumptions, any $d$-dimensional Euclidean local hardware satisfies $S_2(U_{n,L}^{\otimes b}) \ge \frac{1}{16 d R \rho^{1/d}} b n (\min(\lfloor n/2 \rfloor, L-1))^{1/d}$—yielding $\Omega_d(\rho^{-1/d} R^{-1} n^{1+1/d})$ (e.g. $\Omega(n^{3/2})$ on 2D chips) regardless of ancilla count, depth, or chip volume.
4. **Theorem 4 — Exact Small-$n$ Optima and General Algebraic Obstruction:** Combining the $\binom{n}{2}$ generic two-qubit gate count (matching Maslov `quant-ph/0703211v2`, Section II, Eq. (1), Figs. 1–2, realized with bit-reversal SWAPs and Hadamards absorbed directly and verified against the proposer's `--check-json` verifier) with our new unconditional lower bounds $S_2(F_{p^3}) \ge 3$ and $S_2(F_{p^4}) \ge 5$ establishes the exact optima $S_2(F_4) = C_{\mathrm{tot}}(F_4) = 1$, $S_2(F_8) = C_{\mathrm{tot}}(F_8) = 3$, and $5 \le S_2(F_{16}) \le 6$. Generalizing Giles–Selinger (`arXiv:1212.0506`, Theorem 1) beyond Clifford+$T$, we prove the global-phase-invariant field-degree obstruction $n \le 1 + \log_2 [K:\mathbb{Q}]$ and per-gate bound $S \ge (n - 1)/\log_2 d$.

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
