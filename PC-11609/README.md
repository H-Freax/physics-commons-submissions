# PC-11609: Quantum Indistinguishability of Dense Boolean Oracle Distributions

## Overview

This directory contains a self-contained partial resolution and structural analysis of Physics Commons problem **PC-11609** (*Quantum indistinguishability of dense Boolean oracle distributions*). After auditing all primary sources through December 2026—including `arXiv:1511.08682`, `arXiv:2411.14416`, `arXiv:2608.20297`, and the November–December 2026 proofs of the Aaronson–Ambainis conjecture and Strong Simulation Theorem (`arXiv:2611.09773`, `arXiv:2611.11626`, `arXiv:2611.12795`, `arXiv:2612.06198`, `arXiv:2612.10644`, `arXiv:2612.11454`)—we establish **six unconditional theorems** advancing PC-11609 on both upper and lower bounds:

1. **Theorem 1 (Sharp Exact Good Coupling under Shannon-Entropy Density):** Five-line von Neumann minimax + Abel summation proof giving $\max_i \Pr[X_i \neq Y_i] \le \eta(\delta) := \frac{1}{2} - h_2^{-1}(1-\delta) \le \sqrt{\frac{\ln 2}{2}\delta}$ with **zero $+o(1)$ error**, replacing the 12-page matrix-tree proof of `arXiv:2608.20297` and weakening the hypothesis from min-entropy to Shannon entropy (yielding the self-contained $1$-layer $T$-parallel bound $2\sqrt{T\eta(\delta)}$).
2. **Theorem 2 (Exact LP Duality Characterization & Sharp Degree-1 Bound):** Exact strong-duality equivalence between PC-11609 and one-sided nonnegative conical subcube upper approximation, plus the exact sharp bound $2^\delta - 1 \le \delta$ for $[-1,1]$-valued degree-$1$ polynomials (equivalently the sharp classical $1$-query acceptance gap $(2^\delta - 1)/2$ for $[0,1]$-valued algorithms).
3. **Theorem 3 (Direct Shannon-Entropy Bound for All Bounded Degree-2 Polynomials):** Direct self-contained resolution $|\mathbb{E}_D[f] - \mathbb{E}_U[f]| \le 2\eta(\delta) + 16 K_G^{\mathbb{R}}\sqrt{\eta(\delta)} < 23.1\,\delta^{1/4}$ for every bounded degree-$2$ multilinear polynomial $f : \{\pm 1\}^N \to [-1,1]$ under Shannon-entropy density (extending the min-entropy $O(\delta^{1/4})$ order implied by `arXiv:1511.08682` Theorem 4 / Lemmas 8–9 + the $1$-query case of `arXiv:2608.20297` with explicit constant and no $+o(1)$ term).
4. **Theorem 4 (Unbounded-Depth Incoherent Block-Adaptive Quantum Algorithms, Including $T$-Fold Forrelation):** Linear-in-$T$ bound $O(\mu T\,\delta^{1/4}\sqrt{\log(e/\delta)})$ for arbitrary adaptive depth $T$ on disjoint-block $\mu$-incoherent controlled phase-query quantum circuits $D_{O^{(t)}} = \Pi_0^{(t)} + \sum_j O_j^{(t)}\Pi_j^{(t)}$ where $\max_{j \in [N_t],\, i \in \{0\} \cup [N_{t-1}]} \|\Pi_j^{(t)} U_{t-1} \Pi_i^{(t-1)}\|_{\mathrm{op}} \le \mu/\sqrt{N_t}$, including $T$-fold Forrelation ($\Pi_0^{(t)} = 0, \mu = 1$).
5. **Theorem 5 & Corollary 5.1 (General Adaptive $T$-Query Quantum Algorithms via Strong AA + Dense Cutoff):** Unconditional polynomial-in-$T$ bound $C\,T^{3/2}\delta^{7/24}N^{5/24}$ (and $\tilde{O}(T^{18/11}\delta^{7/22}N^{5/22})$) for **all** adaptive $T$-query quantum algorithms (nontrivial for $\delta \ll T^{-36/7} N^{-5/7}$), eliminating the $2^{O(T)}$ factor of `arXiv:2411.14416` (`Lemma 1.4`). Combining our dense-leaf estimate with concurrent `arXiv:2612.10644` (Corollaries 1.3–1.4) yields $O(T^{3/2}\delta^{1/4}(\delta N + \log(e/\delta))^{1/2})$ (Corollary 5.1), extending the frontier to $\delta \ll T^{-2} N^{-2/3}$.
6. **Theorem 6 (Strict Quantum–Classical Exponent Separation & Necessary Conditions on $(a,b)$):** Truncated-Gibbs construction on an incoherent orthogonal matrix $Q \in O(m)$ ($m = \Theta(\delta^{-2}\ln(1/\delta))$) achieving $1$-query quantum advantage $\Omega(\delta^{3/4}\ln^{-1/4}(1/\delta))$ (strictly beating the sharp classical $1$-query acceptance gap $(2^\delta - 1)/2 = \frac{\ln 2}{2}\delta + O(\delta^2)$) and Grover-amplified constant advantage $\ge 0.44 > 1/3$ in $T = \Theta(\delta^{-3/4}\ln^{1/4}(1/\delta))$ queries, proving the unconditional necessary conditions $b \le \frac{3}{4}$ and $b \le \frac{3}{4}\,a$ in any affirmative resolution of PC-11609 (and $b \le \frac{1}{2}, b \le \frac{1}{2}\,a$ for Shannon-entropy density via Hadamard $H^{\otimes n}$ with $\delta = 1600\gamma^2$ and non-asymptotic Grover advantage $\ge 0.43 > 1/3$).

## Directory Contents

- `submission/solution.md` — Full self-contained mathematical exposition and proofs of Theorems 1–6, plus structural barrier analysis.
- `submission/verify.py` — Pure standard-library Python verification script checking all six theorems and all review counterexamples numerically and algebraically (runs in `~0.11 s` under `python3 -u -B -I -W error verify.py`).
- `check_output.txt` / `submission/check_output.txt` — Verbatim output from running `verify.py` in a fresh isolated copy.
- `log.md` — Timestamped UTC research log recording the full search, proof development, counterexample audits, revision fixes, and verification steps.

## Reproduction

```sh
cd submission
python3 -u -B -I -W error verify.py
```
