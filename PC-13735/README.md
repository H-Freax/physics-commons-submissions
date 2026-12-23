# PC-13735: Quantization of Levin–Wen Topological Entropy at Mixed-State Fixed Points

## Overview

This directory contains a rigorous partial resolution and structural theory for **Physics Commons PC-13735**, investigating whether the mixed-state entanglement-bootstrap axioms **P0**, **M0**, and **M1** (Yang, Shi, and Lee, *Phys. Rev. X* **16**, 041002 (2026); `arXiv:2506.04221`) restrict the Levin–Wen topological entropy $\gamma_{\mathrm{LW}}$ to discrete values for all 2D finite-dimensional bosonic mixed-state fixed points.

## Main Results

Derived strictly from **P0**, **M0**, and **M1** (without local purity **A0**, translation invariance, or global symmetry):

1. **Mixed-State Annulus Simplex Theorem (Theorem 1):** The information convex set $\Sigma(X \mid \sigma)$ of a contractible thick annulus $X$ is a finite simplex with pairwise orthogonal extreme points $\{\rho_a\}_{a \in \mathcal{C}}$ ($\rho_1 = \sigma_X$), resolving the companion open problem on the annulus simplex theorem in Sec. II.E of `arXiv:2506.04221`.
2. **Exact Sector-Weight Formula & Universal Mass Gap (Theorem 2):** With $w_a := e^{S(\rho_a) - S(\sigma_X)} \ge 1$ ($w_1 = 1$), $e^{2\gamma_{\mathrm{LW}}} = \sum_{a \in \mathcal{C}} w_a \ge |\mathcal{C}|$. Hence for **all** mixed-state fixed points, $\gamma_{\mathrm{LW}} \in \{0\} \cup [\frac{1}{2}\log 2, \infty)$ — the open interval $(0, \frac{1}{2}\log 2)$ is strictly forbidden.
3. **Koashi–Imoto $C^*$-Algebra Structure Theorem (Theorem 3):** For every well-buffered region $\Omega$ (Definition 3.1, covering all thick disks, annuli, pairs of pants, and multi-hole disks of width $\ge 4 l_0$), $\Sigma(\Omega \mid \sigma)$ coincides with the fixed-point state space $\mathcal{D}(\mathcal{F}(\overline{\Phi})) = \bigoplus_j \mathcal{D}(\mathcal{H}_{A_j}) \otimes \omega_{B_j}$ of local Petz recovery channels on $\mathrm{supp}(\rho^\star_\Omega)$; for general (e.g. thin) regions, $\Sigma(\Omega \mid \sigma)$ is the subset of this ambient fixed-point space satisfying the explicit local marginal constraints $\rho_b = \sigma_b$.
4. **Mixed-State Merging, Pair-of-Pants Decomposition, and Commutative Hypergroup (Theorem 4):** Proves the mixed-state merging lemma without **A0** on three-layer thick overlaps $B = B_1 \cup B_2 \cup B_3$ (verifying every local marginal and every local bulk/boundary **P0** condition), planar orthogonal decomposition $\Sigma(Y) = \bigoplus_{a,b,c} \Sigma_{ab}^c(Y)$ (proving membership of every normalized boundary-sector block via separated-copy conditioning on the shrunken pants and lifting by the Isomorphism Theorem), planar vacuum fusion and spherical ($S^2$) outer capping (verifying Lemma 4.1 hypotheses, canonical sector identifications, and **P0** vacuum entropy subtractions), all three pair-of-pants merging sum rules (using vertical and C-shaped three-layer disk overlaps with planar **M1** vacuum entropy subtractions), braiding commutativity, and 3-hole disk associativity (verifying Lemma 4.1 on concentric sewing annuli and proving the matching strong-subadditivity + Gibbs upper bound in both associativity channels); and on a sphere $S^2$ (justifying outer vacuum capping), anti-sectors with $w_{\bar{a}} = w_a$ and cyclic symmetry $W_{ab}^c = W_{b\bar{c}}^{\bar{a}}$, endowing $\mathcal{C}$ with a finite commutative hypergroup structure — while exhibiting the continuous 2-element hypergroup $H_w$ ($w \ge 1$) showing why sphere/pants sum rules alone cannot establish discreteness above $\frac{1}{2}\log 2$.
5. **Complete Exact Quantization for Classical Fixed Points and Reduced/Classical-Buffer Quantum Fixed Points (Theorem 5 & Corollary 5.1):** After proving product-basis diagonality of every state in $\Sigma(X \mid \sigma)$ and $\Sigma(Y \mid \sigma)$ via covering diagonal-reference Petz recovery maps (Step 0), proves via the planar figure-eight partition $Y = L M R B$ that $w_a \in \mathbb{Z}_{\ge 1}$, $e^{2\gamma_{\mathrm{LW}}} = N \in \mathbb{Z}_{\ge 1}$, $\gamma_{\mathrm{LW}} = \frac{1}{2}\log N$, and integer fusion coefficients $N_{ab}^c = W_{ab}^c/w_c \in \mathbb{Z}_{\ge 0}$ for **all** classical fixed points (purely planar, independent of spherical outer capping); proves the reduced three-party quantum figure-eight quantization theorem ($\lambda = N \in \mathbb{Z}_{\ge 1}$) under explicit reduced hypotheses $I(L:R\mid M)=0$ and $\sigma_{XY} = \lambda \Pi_{XY}(\tau_X \otimes \tau_Y)$; and derives all reduced hypotheses with the identical $\lambda = e^{2\gamma_{\mathrm{LW}}}$ for any 2D quantum fixed point whose figure-eight buffer $B = B_1 \cup B_2$ is classical-quantum (including decoupled buffers).
6. **Canonical Purification Local Purity & Deformation Audit (Theorem 6):** Proves that $|\sqrt{\sigma}\rangle$ always satisfies pure-state **A0** exactly above scale $3 l_0$ with boundary-localized reflected entropy $S(RR')_{|\sqrt{\sigma}\rangle} = S_R(B_{\mathrm{in}} : B_{\mathrm{out}})$, exhibits an explicit 8-party local single-layer obstruction to naive **A1** lifting, and quantitatively audits six candidate continuous deformations.

## Files

- `submission/solution.md`: Complete self-contained mathematical proofs of Theorems 1–6 and deformation obstruction analysis.
- `submission/verify.py`: Standalone Python 3 (`numpy`) verification suite executing 7 quantitative algebraic and numerical checks in `< 1 s`.
- `check_output.txt` / `submission/check_output.txt`: Verbatim output of `python3 -u -B -I -W error verify.py` run from a fresh isolated copy of `submission/`.
- `log.md`: Timestamped UTC research log documenting literature audit, theorem development, failed hypotheses, revision fixes, and verification.

## Reproduction

From a directory containing `submission/verify.py` (with `numpy` installed):

```sh
python3 -u -B -I -W error verify.py
```

Expected final line:
```json
VERDICT: {"problem": "PC-13735", "status": "PASS", "checks_passed": 7, "checks_total": 7, "elapsed_seconds": ...}
```
