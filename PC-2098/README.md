# PC-2098: Classical Sampling Thresholds and Pauli-Path Obstructions for Noisy Random Circuits on Arbitrary Architectures

This directory contains the self-contained proof, machine-certified verification script, verification log, research log, and draft submission issue for Physics Commons problem **PC-2098** (*Sampling anticoncentrated noisy random circuits on arbitrary architectures without Pauli orthogonality*).

## Summary of Results

1. **Theorem 1 (Worst-case arbitrary-architecture poly-time sampler strictly beating `#1283`):**
   For **every** circuit realization on **any** fixed sequence of disjoint two-qubit pair matchings, **any** depth $d \ge 1$, and **all** gates in $U(4)$ (without anticoncentration or Pauli orthogonality), a polynomial-time classical sampler achieves TV error $\le \varepsilon$ whenever the single-qubit depolarizing strength satisfies **$\gamma \ge 0.39888$** (retained signal $p = 1 - \gamma \le 0.60112$).
   - Strictly improves earlier community submission `#1283` ($\gamma \ge 0.4038$, exact endpoint $0.403715\dots$) by breaking its direct last-gate readout barrier via a **two-layer Born-rule cycle readout** across the 2-regular bipartite graph $M_{d-1} \cup M_d$, paired with **Wootters' exact 4-term separable decomposition** in layers $1, \dots, d-2$.
   - Every spectral bound (interior PSD, interior PPT, layer $d-1$ physical state, layer $d$ physical POVM) is proved in **exact closed form** via Von Neumann's trace inequality and Cauchy–Schwarz, certified in 50-digit outward-rounded interval arithmetic (`mpmath.iv`).
   - Exact algebraic endpoints certified:
     - Prior submission `#1283` (direct 1-layer readout, $\alpha = 1$): $p_{1283}^* \in (0.596284, 0.596285)$, $\gamma_{1283}^* \in (0.403715, 0.403716)$.
     - This work (2-layer Born-rule cycle readout): $p_* \in (0.601127, 0.601128)$, $\gamma_* \in (0.398872, 0.398873)$.
     - Fixed-radius interior ceiling: $p_{\text{int}}^* \in (0.605000, 0.605001)$, $\gamma_{\text{int}}^* \in (0.394999, 0.395000)$.

2. **Theorem 2 (Universal relative-entropy mixing threshold):**
   Self-contained quantum Shearer contraction $D(\mathcal{D}_{1-\gamma}^{\otimes n}(\rho) \| I/2^n) \le (1-\gamma) D(\rho \| I/2^n)$ yields $\operatorname{TV}(p_C^{\text{noisy}}, U_n) \le \sqrt{\frac{n\ln 2}{2}}(1-\gamma)^{(d+1)/2}$ on arbitrary fixed pair schedules, so uniform sampling solves PC-2098 once $d \ge \frac{\ln n + 2\ln(1/\varepsilon) + \ln(\frac{1}{2}\ln 2)}{\ln(1/(1-\gamma))} - 1$.

3. **Theorem 3 (Depth-4 Margolus cooling tree — architectural separation and provable failure of weight-truncated Pauli propagation):**
   An explicit $Z$-twirled ternary cooling-tree ensemble $\mathcal{E}_k$ on $n = 2\cdot 3^k$ qubits at depth $d = 4k + 1 = \frac{4}{\ln 3}\ln(n/2) + 1 = \Theta(\log n)$ satisfies every PC-2098 hypothesis with exact pointwise noiseless anticoncentration $2$, yet:
   - For all $\gamma \in (0, \gamma_{\text{cool}})$ ($\gamma_{\text{cool}} \in (0.069859, 0.069860)$, exact root of $p^8 + 3p^6 + 2p^4 = 4$), **every** realization $C \in \operatorname{supp}(\mathcal{E}_k)$ maintains $\operatorname{TV}(p_C^{\text{noisy}}, U_n) \ge \frac{1}{2} p z_{\min}(\gamma) = \Omega_\gamma(1)$ ($\ge 0.46827$ at $\gamma = 0.01$), strictly separating arbitrary pair schedules from lattice-local mixing (`arXiv:2610.00548`).
   - Level-boundary Hamming-weight-$\ell$ Pauli propagation suffers expected $L_1$ error $\ge 2^{\lfloor(\ell-1)/2\rfloor - 1} p (n/2)^{\log_3\lambda} - 1 \to \infty$ for every cutoff $\ell \le 2 c(\gamma) n^{\theta(\gamma)} + 1$ ($\theta(0.01) \approx 0.3882$), proved via an exact $\{1,3\}$-ary tree combinatorial switching argument.

## Files

- `submission/solution.md` — Complete self-contained mathematical proofs and algorithm analysis.
- `submission/verify.py` — Standalone verification script (50-digit `mpmath.iv` interval certification, SymPy symbolic Heisenberg check, Wootters 4-term test, $n=6, d=4$ exact density-matrix + Monte Carlo validation, and 4 negative controls).
- `check_output.txt` — Verbatim stdout of fresh-copy execution of `python3 -B -I -W error verify.py`.
- `log.md` — Timestamped UTC research log.
- `ISSUE_DRAFT.md` — Submission draft formatted to `.github/ISSUE_TEMPLATE/submit-solution.yml`.

## Reproduction

```bash
python3 -B -I -W error submission/verify.py
```

Requires Python 3 with `numpy`, `sympy`, and `mpmath`. Finishes in ~14 seconds with exit code 0 and zero warnings.
