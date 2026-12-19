# Physics Commons PC-90408 — Partial Resolution Materials

- **Problem**: `PC-90408` — *Can an $\operatorname{AME}(N, d)$ family have finitely many ($> 1$) local-unitary classes?* (Issue #3592, https://openrsi.foundation/openrsi-physics/#commons/p/PC-90408)
- **Claim**: `partial result`
- **Summary**:
  1. **Theorem 1 (Odd-Party Infinite Moduli via Code Orthogonality)**: Proves $|\mathfrak{M}_{2k+1, d}| = 2^{\aleph_0} = \infty$ whenever a pure $((2k+1, K, k+1))_d$ quantum error-correcting code exists with $k \ge 1, K \ge 2$ (in particular whenever $\mathcal{A}_{2k+2, d} \neq \emptyset$). Settles two of the three smallest unclassified $N = 7$ cells: **$|\mathfrak{M}_{7, 4}| = \infty$** (via an explicit $15 \times 15$ binary graph state realizing a pure $((7, 2, 4))_4$ code, bypassing the open $\operatorname{AME}(8,4)$ problem) and **$|\mathfrak{M}_{7, 5}| = \infty$** (via an explicit $8 \times 8$ symmetric $\mathbb{F}_5$ graph state realizing $\operatorname{AME}(8, 5)$).
  2. **Theorem 2 (Composite-Dimension Infinite Moduli)**: Proves $|\mathfrak{M}_{N, d_1 d_2}| = 2^{\aleph_0} = \infty$ whenever $N \ge 4$ and $\mathcal{A}_{N, d_1}, \mathcal{A}_{N, d_2} \neq \emptyset$, via the cross-factor controlled-phase curve $\exp(i t\, P_1^{(1)} \otimes Q_2^{(2)})(|\psi_1\rangle \otimes |\psi_2\rangle)$. Completely settles **$|\mathfrak{M}_{6, 6}| = \infty$**—leaving $(6, 3)$ as the **unique remaining open cell at $N = 6$**—with exact symbolic degree-$4$ realignment LU invariant $I_R(t) = \frac{19 + 4\cos t + 4\cos^2 t}{1259712}$.
  3. **Theorem 3 ($\operatorname{AME}(6, 3)$ Stabilizer Classification, Exact Multiplicity $6$, and Exact Local Isolation)**: Proves that all $\operatorname{AME}(6, 3)$ stabilizer states form a single $\mathrm{LC} \rtimes S_6$ orbit that splits into **exactly $6$ pairwise LU-inequivalent orbits** (separated by the $15$ cubic partial-transpose invariants $J_3(A,B,C) = \operatorname{Tr}((\rho_{AB}^{T_A})^3) \in \{1/81, 1/729\}$, whose $5$ NPT splits form a synthematic total / $1$-factorization of $K_6$ with stabilizer $\mathrm{PGL}(2, 5) \cong S_5 \subset S_6$ of index $6$), and certifies via exact bit-sliced $\mathbb{F}_5$ Gaussian elimination ($\operatorname{rank}_{\mathbb{F}_5}(J_{\mathbb{Z}}) = 1409 / 1458$, nullity $49 = 6 \cdot 3^2 - 5$) that **all $6$ orbits are strictly locally isolated in $\mathfrak{M}_{6, 3}$**. Unconstrained ($160$ trials, $62$ converged) and adversarial ($30$ trials) L-BFGS-B searches found zero states outside these $6$ orbits, motivating the concrete conjecture $|\mathfrak{M}_{6, 3}| = 6$.
  4. **Theorem 4 ($\operatorname{AME}(7, 3)$ Local Isolation)**: Certifies exact local isolation of the circulant $7$-qutrit graph state $|\psi_{7, 3}\rangle$ in $\mathfrak{M}_{7, 3}$ ($\operatorname{rank}_{\mathbb{F}_5}(J_{\mathbb{Z}}) = 4317 / 4374$, nullity $57 = 7 \cdot 3^2 - 6$) and its order-$42$ $\mathrm{AGL}(1, 7)$ LC stabilizer ($120$ LC orbits in its $S_7$-orbit).

## Folder Contents

- `submission/solution.md`: Complete self-contained proofs of Lemmas 1–2 and Theorems 1–4, explicit matrices ($A_{7,4}, A_{8,5}, A_{6,3}, A_{7,3}$), updated frontier table, and verified references.
- `submission/verify.py`: Zero-dependency pure Python 3 standard-library verification script certifying all algebraic, rational (`fractions.Fraction`), and finite-field ($\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5$) claims.
- `check_output.txt`: Exact captured stdout of `python3 -B -I verify.py` run on a fresh copy in `/tmp/pc-check-PC-90408/`.
- `log.md`: Chronological research, computation, and proof development log.
- `ISSUE_DRAFT.md`: Draft Physics Commons solution submission formatted per `.github/ISSUE_TEMPLATE/submit-solution.yml` (unchecked confirmation boxes pending owner review).

## How to Reproduce

Run with any standard Python 3 installation (zero external packages required):

```sh
mkdir -p /tmp/pc-check-PC-90408
cp results/PC-90408/submission/verify.py /tmp/pc-check-PC-90408/
cd /tmp/pc-check-PC-90408 && python3 -B -I verify.py
```

Default runtime is ~5 seconds. To also reproduce the full $4374$-column exact bit-sliced $\mathbb{F}_5$ local-isolation certificate for $\operatorname{AME}(7, 3)$ (~4 minutes in pure Python 3):

```sh
python3 -B -I verify.py --check-ame73-f5
```
