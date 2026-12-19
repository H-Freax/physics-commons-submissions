# PC-869: Entanglement Cost of Instantaneous Nonlocal Quantum Computation

This directory contains a self-contained mathematical manuscript, an independent exact-rational and outward-rounded interval verifier, fresh-copy verification output, a timestamped research log, and a Physics Commons issue draft addressing **PC-869 / PC-000869** (*Entanglement cost of instantaneous nonlocal quantum computation*).

## Main Results

1. **Theorem 1 — Exact Pauli Covariance of Pauli-Adapted PBT & Sharp Universal / $T$-Count Diamond-Norm Bounds:**
   - Proves that Pauli-adapted port-based teleportation $\Lambda^S$ is *exact Pauli-covariant* for *every* nonempty subset $S \subseteq \mathcal{P}_m$ (not even requiring a subgroup), establishing the exact diamond-norm identity $\|\Lambda^S - \mathcal{I}_d\|_\diamond = 2(1 - F_e(\Lambda^S))$.
   - Strictly improves the published universal diamond-norm upper bound for *every* $2n$-qubit channel $\mathcal{N}$ from $n + 2n \cdot 2^{8n+1}/\varepsilon^2$ (Beigi–König 2011; May 2026) to
     $$E_\varepsilon(\mathcal{N}) \le n + 2n\left\lceil \frac{2^{4n} - 1}{2(1 - \sqrt{1 - \varepsilon/2})} \right\rceil \le n + 2n\left\lceil \frac{2(2^{4n} - 1)}{\varepsilon} \right\rceil,$$
     and $E_\varepsilon(\mathcal{N}) \le n + O(n \, 2^{4n}/\sqrt{\varepsilon})$ via optimal deterministic PBT (`arXiv:1809.10751` + `arXiv:2408.11902`).
   - Resolves the open question in May (`arXiv:2605.02840`, Ch. 7, Footnote 1), giving $E_\varepsilon(U) \le n + 2n\lceil 2(2^t - 1)/\varepsilon \rceil$ directly in diamond norm for any unitary with $|G(U)| \ge 2^{4n-t}$ (e.g., $T$-count $t$).

2. **Theorem 2 — Catalytic Heisenberg–Weyl Commutator NLQC:**
   - Exact, zero-error, *catalytic* implementation of every $\mathbb{Z}_q$-phase diagonal unitary $U_{2\pi M/q}$ using $E_0 = M_A = M_B = \lceil \operatorname{rank}_{\mathbb{Z}_q}(M)/2 \rceil \log_2 q$ ebits (returning $|\Phi^+_q\rangle^{\otimes \lceil r/2 \rceil}$ untouched).
   - For all Boolean $\pm 1$ diagonal unitaries $U_f$ (`arXiv:2609.35592`): $E_0(U_f) \le \lceil \operatorname{rank}_{\mathbb{F}_2}(M_f)/2 \rceil \le 2^{n-1}$ exact & catalytic; for $2n$-qubit $C^{2n-1} Z$ and Toffoli $C^{2n-1} X$, $E_0 = 1$ for all $n \ge 1$.
   - For all arbitrary real-phase diagonal unitaries $U_\Theta$: $E_\varepsilon(U_\Theta) \le 2^{n-1} \log_2 \lceil \pi / \arcsin(\varepsilon/2) \rceil$ (logarithmic in $1/\varepsilon$); for arbitrary multi-controlled unitaries $C^n V_B$ ($V_B \in U(2^n)$), $E_\varepsilon(C^n V_B) \le \log_2 \lceil \pi/\arcsin(\varepsilon/2) \rceil$, independent of $n$ and $V_B$.

3. **Theorem 3 — Refutation of May (2026) Controllable-Entanglement Bound & Exact Cost of $\mathrm{CNOT}^{\otimes n}$:**
   - Exact 1-EPR-pair catalytic NLQC protocol for $\mathrm{CNOT}^{\otimes 2} \sim_{\mathrm{LU}} CZ^{\otimes 2}$ ($\lambda = 2$) refutes May (`arXiv:2605.02840`, Eq. `eq:SRcontinuity`, Lemma `lemma:dimensionlowerbound`, Theorem `thm:mainlowerbound`).
   - Exact rational certification of $E_f(\bar Q : A) = 0$, $E_f(\bar Q : AR) = 2$, $\log_2 d_R = 1$ on the 6-qubit intermediate state $\sigma_{\bar Q A R}$.
   - Establishes the exact simultaneous optimum $E_0(\mathrm{CNOT}^{\otimes 2k}) = M_A^{\min} = M_B^{\min} = k$, proving an exact amortized cost of $\frac{1}{2}$ ebit per $\mathrm{CNOT}$ and a $2\times$ separation from 1-round LOCC ($E_0^{\mathrm{LOCC}} = 2k$).

4. **Theorem 4 — Constant-Error Robust Scrambling & Causal-Message Lower Bounds:**
   - Combines Hasegawa–May (`arXiv:2611.23378`) with Winter's tight AFW continuity bound (`arXiv:1507.07775`) to establish explicit constant-$\varepsilon$ linear lower bounds on $E_\varepsilon(U)$, $M_A$, and $M_B$ without exponential dimension blowup.

## Reproduction Instructions

The standalone verifier `submission/verify.py` uses **only the Python standard library** (`fractions`, `decimal`, `json`, `math`, `time`) with exact rational arithmetic over $\mathbb{Q}$ and $\mathbb{Q}[i]$ plus 80-digit outward-rounded `Decimal` interval arithmetic. Run it in isolated mode on a clean copy:

```sh
python3 -B -I submission/verify.py
```

Expected runtime: `< 1` second, ending with `VERDICT_JSON: {...}` with `"status": "PASS"`.

## File Inventory

- `README.md` — summary, reproduction instructions, and file inventory.
- `log.md` — timestamped research and verification log.
- `submission/solution.md` — complete, self-contained mathematical manuscript.
- `submission/verify.py` — standalone exact-rational and outward-rounded interval verifier (with negative controls `N1`–`N5`).
- `check_output.txt` — exact stdout captured from running `verify.py` in isolated mode (`python3 -B -I`) on a fresh copy.
- `ISSUE_DRAFT.md` — formatted Physics Commons submission draft (`submit-solution.yml` schema).
