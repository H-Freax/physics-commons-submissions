# Physics Commons PC-90408 — Partial Contribution Materials

- **Problem**: `PC-90408` — *Can an $\operatorname{AME}(N, d)$ family have finitely many ($> 1$) local-unitary classes?* (Issue #3592, https://openrsi.foundation/openrsi-physics/#commons/p/PC-90408)
- **Claim**: `partial result`
- **Relation to Concurrent Accepted Work (#3772) and Prior Literature**:
  - Accepted concurrent Physics Commons submission **#3772** (`https://github.com/OpenRSI-Foundation/physics-commons/issues/3772`, D. Titov) independently covers the continuum results at $(6,6)$, $(7,4)$, and $(7,5)$ (and all $d \ge 4$ for $N \in \{6, 7\}$ plus $(9,3)$), the general composite-dimension criterion with a larger $(N-1)(r-1)(s^2-1)$ parameter patch ($40$ real parameters at $(6,6)$), six isolated labeled $\operatorname{AME}(6,3)$ stabilizer classes, and $240$ isolated labeled $\operatorname{AME}(7,3)$ stabilizer classes.
  - **Danielsen** (`arXiv:0801.3773`, Table 3 and Section 7) established the six- and seven-qutrit stabilizer classifications (unique $(6,3^6,4)$ code and two inequivalent $(7,3^7,4)$ codes over $\mathbb{F}_9$).
- **Additional Theorem Scope and Independent Certificates Contributed Here**:
  1. **Theorem 1 (Additional Scope — General Odd-Party Pure-Code Infinite Moduli)**: Proves $|\mathfrak{M}_{2k+1, d}| = 2^{\aleph_0} = \infty$ whenever **any** pure $((2k+1, K, k+1))_d$ quantum error-correcting code exists with $k \ge 1, K \ge 2$—without requiring an even-party $\operatorname{AME}(2k+2, d)$ parent ($K = d$) or stabilizer structure—by establishing global Fubini–Study orthogonality of $\mathbb{P}(\mathcal{C}) \cong \mathbb{CP}^{K-1}$ to every $\mathrm{PU}(d)^{2k+1}$-orbit. Provides independent certificates for **$|\mathfrak{M}_{7, 4}| = \infty$** (an explicit $15 \times 15$ binary graph state $A_{7,4}$ realizing a pure $((7, 2, 4))_4$ code at $K = 2 < d = 4$, bypassing the open $\operatorname{AME}(8,4)$ problem) and **$|\mathfrak{M}_{7, 5}| = \infty$** (an explicit $8 \times 8$ symmetric $\mathbb{F}_5$ graph state $A_{8,5}$ realizing $\operatorname{AME}(8, 5)$).
  2. **Theorem 2 & Corollary 2.1 (Composite Cross-Factor Circle & Independent Exact Polynomial Invariant for $(6, 6)$)**: Proves global Fubini–Study orthogonality of the cross-factor controlled-phase circle $\exp(i t\, P_1^{(1)} \otimes Q_2^{(2)})(|\psi_1\rangle \otimes |\psi_2\rangle)$ for $N \ge 4, d = d_1 d_2$ (alongside the larger $(N-1)(r-1)(s^2-1)$ composite patch in concurrent #3772), and contributes an independent zero-float `fractions.Fraction` proof of the closed-form degree-$4$ realignment LU invariant $I_R(t) = \frac{19 + 4\cos t + 4\cos^2 t}{1259712}$ for $(6, 6)$.
  3. **Theorem 3 (Independent Exact Polynomial-Invariant Multiplicity-$6$ Separation & Bit-Sliced $\mathbb{F}_5$ Isolation Certificate for $\operatorname{AME}(6, 3)$)**: Relative to Danielsen's uniqueness classification (`arXiv:0801.3773`, Table 3 & Section 7) and concurrent #3772, provides: (a) an independent exhaustive verification over all $13{,}122$ canonical $6 \times 6$ $\mathbb{F}_3$ graph matrices; (b) an explicit exact $\mathbb{Z}[\omega]$ separation of the $6$ labeled LU classes via the $15$ cubic partial-transpose invariants $J_3(A,B,C) = \operatorname{Tr}((\rho_{AB}^{T_A})^3) \in \{1/81, 1/729\}$ whose $5$ NPT splits form a synthematic total ($1$-factorization) of $K_6$ with stabilizer $\mathrm{PGL}(2, 5) \cong S_5$; and (c) an independent zero-float bit-sliced $\mathbb{F}_5$ Gaussian elimination local-isolation certificate ($\operatorname{rank}_{\mathbb{F}_5}(J_{\mathbb{Z}}) = 1409 / 1458$, nullity $49 = 6 \cdot 3^2 - 5$). Empirical unconstrained ($160$ trials, $62$ converged) and adversarial ($30$ trials) L-BFGS-B searches detected no new partial-transpose signatures (without certifying orbit membership of the sampled states, which requires a completeness argument or LU certification), and the $4$-party marginal $((4,9,2))_3$ code fails a first-order isolation test (leaving higher-order isolation and a four-party uniqueness argument open).
  4. **Theorem 4 (Independent Bit-Sliced $\mathbb{F}_5$ Local-Isolation Certificate for Circulant $\operatorname{AME}(7, 3)$)**: Relative to Danielsen's two $(7,3^7,4)$ classes and the $240$ isolated labeled stabilizer LU classes proved in concurrent #3772, provides an independent zero-float bit-sliced $\mathbb{F}_5$ local-isolation certificate ($\operatorname{rank}_{\mathbb{F}_5}(J_{\mathbb{Z}}) = 4317 / 4374$, nullity $57 = 7 \cdot 3^2 - 6$) and exact $\mathbb{F}_3$ order-$42$ $\mathrm{AGL}(1, 7)$ LC-stabilizer check ($120$ LC orbits in its $S_7$-orbit) for the circulant $7$-qutrit graph state $|\psi_{7, 3}\rangle$ (LC-equivalent to Danielsen's $(\omega 110011)$).

## Folder Contents

- `submission/solution.md`: Complete self-contained proofs of Lemmas 1–2 and Theorems 1–4, explicit matrices ($A_{7,4}, A_{8,5}, A_{6,3}, A_{7,3}$), updated frontier table, and verified references.
- `submission/verify.py`: Zero-dependency pure Python 3 standard-library verification script certifying all algebraic, rational (`fractions.Fraction`), and finite-field ($\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5$) claims.
- `check_output.txt`: Exact captured stdout of `python3 -B -I -W error verify.py` run on a fresh isolated temp copy.
- `log.md`: Chronological research, computation, proof development, and revision log.
- `ISSUE_DRAFT.md`: Updated Physics Commons solution issue text aligned with the official review.
- `REVISION_COMMENT.md`: Point-by-point response comment ready to post on `#3791` (ending with `/recheck`).

## How to Reproduce

Run with any standard Python 3 installation (zero external packages required):

```sh
mkdir -p /tmp/pc-check-PC-90408
cp results/PC-90408/submission/verify.py /tmp/pc-check-PC-90408/
cd /tmp/pc-check-PC-90408 && python3 -B -I -W error verify.py
```

Default runtime is ~5 seconds. To also reproduce the full $4374$-column exact bit-sliced $\mathbb{F}_5$ local-isolation certificate for $\operatorname{AME}(7, 3)$ (~4 minutes in pure Python 3):

```sh
python3 -B -I -W error verify.py --check-ame73-f5
```
