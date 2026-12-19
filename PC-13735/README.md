# PC-13735: Quantization of Levin–Wen Topological Entropy at Mixed-State Fixed Points

## Overview

This directory contains a rigorous partial resolution and structural theory for **Physics Commons PC-13735**, investigating whether the mixed-state entanglement-bootstrap axioms **P0**, **M0**, and **M1** (Yang, Shi, and Lee, *Phys. Rev. X* **16**, 041002 (2026); `arXiv:2506.04221`) restrict the Levin–Wen topological entropy $\gamma_{\mathrm{LW}}$ to discrete values for all 2D finite-dimensional bosonic mixed-state fixed points.

## Main Results

Derived strictly from **P0**, **M0**, and **M1** (without local purity **A0**, translation invariance, or global symmetry):

1. **Mixed-State Annulus Simplex Theorem (Theorem 1):** The information convex set $\Sigma(X \mid \sigma)$ of a contractible thick annulus $X$ is a finite simplex with pairwise orthogonal extreme points $\{\rho_a\}_{a \in \mathcal{C}}$ ($\rho_1 = \sigma_X$), resolving the companion open problem on the annulus simplex theorem in Sec. II.E of `arXiv:2506.04221`.
2. **Exact Sector-Weight Formula & Universal Mass Gap (Theorem 2):** With $w_a := e^{S(\rho_a) - S(\sigma_X)} \ge 1$ ($w_1 = 1$), $e^{2\gamma_{\mathrm{LW}}} = \sum_{a \in \mathcal{C}} w_a \ge |\mathcal{C}|$. Hence for **all** mixed-state fixed points, $\gamma_{\mathrm{LW}} \in \{0\} \cup [\frac{1}{2}\log 2, \infty)$ — the open interval $(0, \frac{1}{2}\log 2)$ is strictly forbidden.
3. **Koashi–Imoto $C^*$-Algebra Structure Theorem (Theorem 3):** Every information convex set $\Sigma(\Omega \mid \sigma)$ equals the fixed-point state space of local Petz recovery channels on $\mathrm{supp}(\rho^\star_\Omega)$ and decomposes as $\bigoplus_j \mathcal{D}(\mathcal{H}_{A_j}) \otimes \omega_{B_j}$.
4. **Mixed-State Merging, Pair-of-Pants Decomposition, and Commutative Hypergroup (Theorem 4):** Proves the mixed-state merging lemma without **A0**, orthogonal decomposition $\Sigma(Y) = \bigoplus_{a,b,c} \Sigma_{ab}^c(Y)$, anti-sectors with $w_{\bar{a}} = w_a$, all three merging sum rules, and 4-punctured-sphere associativity, endowing $\mathcal{C}$ with a finite commutative hypergroup structure — and identifies the continuous 2-element hypergroup $H_w$ ($w \ge 1$) showing why sphere/pants sum rules alone cannot establish discreteness above $\frac{1}{2}\log 2$.
5. **Complete Exact Quantization for Classical & Single-Block Quantum Fixed Points (Theorem 5):** Via the figure-eight partition $Y = L M R B$, proves $w_a \in \mathbb{Z}_{\ge 1}$, $e^{2\gamma_{\mathrm{LW}}} = N \in \mathbb{Z}_{\ge 1}$, $\gamma_{\mathrm{LW}} = \frac{1}{2}\log N$, and integer fusion coefficients $N_{ab}^c = W_{ab}^c/w_c \in \mathbb{Z}_{\ge 0}$ for **all** classical fixed points, and $\gamma_{\mathrm{LW}} = \frac{1}{2}\log N$ for all single-block / conditionally-separable quantum figure-eight fixed points.
6. **Canonical Purification Local Purity & Deformation Audit (Theorem 6):** Proves that $|\sqrt{\sigma}\rangle$ always satisfies pure-state **A0** exactly above scale $3 l_0$ with boundary-localized reflected entropy $S(RR')_{|\sqrt{\sigma}\rangle} = S_R(B_{\mathrm{in}} : B_{\mathrm{out}})$, exhibits an explicit 8-party local single-layer obstruction to naive **A1** lifting, and quantitatively audits six candidate continuous deformations.

## Files

- `submission/solution.md`: Complete self-contained mathematical proofs of Theorems 1–6 and deformation obstruction analysis.
- `submission/verify.py`: Standalone Python 3 (`numpy`) verification suite executing 7 quantitative algebraic and numerical checks in `< 1 s`.
- `check_output.txt`: Verbatim output of `python3 -B -I -W error verify.py` run from a fresh isolated copy of `submission/`.
- `log.md`: Timestamped UTC research log documenting literature audit, theorem development, failed hypotheses, and verification.
- `ISSUE_DRAFT.md`: Ready-to-review Physics Commons submission draft.

## Reproduction

From a directory containing `submission/verify.py` (with `numpy` installed):

```sh
python3 -B -I -W error verify.py
```

Expected final line:
```json
VERDICT: {"problem": "PC-13735", "status": "PASS", "checks_passed": 7, "checks_total": 7, "elapsed_seconds": ...}
```
