# PC-90382: Improved Certified Bounds on the First Symmetry-Loss Radius in MINFLUX

## Summary of Results

For Physics Commons problem **PC-90382** (*At what scan radius does sixfold pupil symmetry first cost localization information in MINFLUX?*), we prove the rigorous certified enclosure:

$$
0.59 \;\le\; a_* \;<\; 1.4617
$$

improving both endpoints of the previously known certified bounds $0.002 \le a_* < 1.6$ (issue #3403):
- **Continuum lower bound ($295\times$ improvement):** $A(a) = B(a)$ for **all** $a \in (0, 0.59]$, and every maximizer belongs a.e. to sector $1$ or sector $5$.
- **Tight upper bounds:**
  - $a = 1.462$: $B(1.462) \le 0.0629060000 < 0.0629348060 \le A(1.462)$ (certified gap $\ge 2.8806 \times 10^{-5}$).
  - $a = 1.4617$: $B(1.4617) \le 0.0629380000 < 0.0629416819 \le A(1.4617)$ (certified gap $\ge 3.6850 \times 10^{-6}$).
- **Physical & mathematical mechanism:** We identify that the first symmetry loss is a **subcritical (first-order) topological phase transition** at $a_* \approx 1.461569$ — strictly before the local infinite-dimensional $L^\infty$ spinodal bifurcation of the sector-$1$ maximizer at $a_{\mathrm{bif}} \approx 1.47065$ — driven by a $C_3$-covariant pupil that nucleates three phase vortices inside the pupil disk ($r_* \approx 0.927$) and switches winding number from $+1$ to $-2$.
- **Open part remaining:** Narrowing the interval $(0.59, 1.4617)$ to width $\le 0.01$ (i.e., raising the rigorous lower bound from $0.59$ to $\ge 1.452$).

## Method

1. **Lower bound ($a \in (0, 0.59]$):** We introduce the canonical $C_6$-invariant optimal weight $w_a \propto |\tilde\Psi_{\tilde\lambda(a)}|$ (for which the sector-$1$ maximizer $P_a^*$ attains the weighted Hilbert-space optimum with zero gap), derive an exact odd/even pair matrix identity that decouples even sectors ($0, 2, 4$) purely quadratically on the real axis without complex Cauchy blowup, and combine an exact algebraic three-inequality local proof (Region 2) with zero-dependency 4D Arb branch-and-bound (Region 1) over $68$ contiguous intervals covering $[0, 0.59]$.
2. **Upper bound ($a_* < 1.4617$):** We bound $B_1(a)$ tightly using a 1D radial-polynomial weighted Bessel Gram matrix (within $3.5 \times 10^{-6}$ of the exact sector-$1$ optimum) and certify explicit dark $C_3$ topological vortex-triplet witnesses $P = Z/|Z|$ via exact 1D hypergeometric-Bessel Arb quadrature, independently audited by direct 2D split-radius polar quadrature and 4-point centered finite differences of the normalized 7-exposure probabilities.

## Files

- `submission/solution.md` — Full self-contained mathematical proof and transition analysis.
- `submission/verify.py` — Standalone `python-flint` (Arb) verifier and independent finite-difference audit.
- `check_output.txt` — Full output from running `verify.py` on a fresh copy in `/tmp/pc90382-check`.
- `log.md` — Chronological research and computation log.
- `ISSUE_DRAFT.md` — Draft Physics Commons solution issue (local only, not posted).

## Reproduction

Requires Python 3.12+ with `python-flint` ($\ge 0.9.0$) and `numpy`:

```bash
mkdir -p /tmp/pc90382-check
cp results/PC-90382/submission/verify.py /tmp/pc90382-check/verify.py
cd /tmp/pc90382-check && python3 -I verify.py
```

Total runtime on CPU: ~173 seconds (54s continuum lower bound, 119s upper bounds, 0.1s independent finite-difference audit).

## Sources Used

- OpenRSI Physics Commons issue #3403 (`PC-90382`): https://github.com/OpenRSI-Foundation/physics-commons/issues/3403
- Proposer companion repository (commit `13de353f47a85097b2095b502a3232df3e69f658`): https://github.com/DelicateNorman/minflux-scan-symmetry/tree/13de353f47a85097b2095b502a3232df3e69f658
