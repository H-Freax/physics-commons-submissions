# PC-11963: Local Phase Equivalence for Intrinsically Mixed Topological Order

This directory contains a complete mathematical resolution and exact finite-lattice numerical verification for Physics Commons problem **PC-11963** (*Local phase equivalence for intrinsically mixed topological order*, https://openrsi.foundation/openrsi-physics/#commons/p/PC-11963).

## Overview of Results

We prove five quantitative theorems resolving all three parts of PC-11963:

1. **Microscopic Equivalence Criterion & Exact Localizability (Theorem 1):** Polynomial-accuracy step-wise locally reversible local-channel equivalence ($\sim_{\mathrm{LRC}_{\mathrm{poly}}}$, depth $K = O(\operatorname{polylog} L)$, sublinear causal cone $R = O(L^\beta)$ with $\beta < 1$, inverse-polynomial regional reversal + target error $\eta + \varepsilon_{\mathrm{rev}} = O(L^{-\gamma})$) and its superpolynomial counterpart ($\sim_{\mathrm{LRC}_\infty}$) are exact equivalence relations satisfying backward and forward localizability with error $\eta + \varepsilon_{\mathrm{rev}}$ using only the $K$ sequential trajectory states.
2. **Simultaneous Preservation of Strong–Strong and Mixed Strong–Weak Anomaly Data (Theorem 2):** Under $\sim_{\mathrm{LRC}_{\mathrm{poly}}}$, the complete Abelian 1-form anomaly data $(A, \theta, B_{\mathrm{ss}}, W, \chi_{\mathrm{sw}})$ are rigidly preserved, including T-junction topological spin $\theta(a)$ (via local Stinespring dilation), dressed weak channel symmetries, strong–strong and mixed strong–weak braiding phases (within $2\eta + 6\varepsilon_{\mathrm{rev}}$), annulus degeneracy, and the Levin–Wen topological entropy lower bound.
3. **Exact Disk-to-Torus Lifting Theorem (Theorem 3):** Via a $3 \times 3$ contractible-disk atlas of $T^2$ ($R < L/16$), a single-sector locally reversible circuit simultaneously recovers every coherent quantum superposition and classical topological mixture on $T^2$ with global trace-distance bound $(18K + 9)\varepsilon_{\mathrm{rev}}$, conserving both coherent information $I(R_q \rangle \Lambda)$ and classical topological mutual information $I(R_c : \Lambda)$.
4. **$5 \times 5$ Block-Colored Rotated-Petz Recovery (Theorem 4):** Uniformly finite Markov length along the $25T$ color-ordered trajectory states is sufficient for both $\sim_{\mathrm{LRC}_{\mathrm{poly}}}$ and $\sim_{\mathrm{LRC}_\infty}$ with constant sub-layer overhead $25$. Crucially, $5 \times 5$ block coarse-graining strictly relaxes finite Markov length to **algebraic CMI decay** $I(A:C|B) \le C |A|^\nu b^{-\alpha}$ with $\alpha > 2\nu$ in 2D ($\alpha > 1$ perimeter-scaled, $\alpha > 2$ area-scaled), which still implies $\sim_{\mathrm{LRC}_{\mathrm{poly}}}$.
5. **Instability of Finite Markov Length at IMTO Fixed Points & Negative Controls (Theorem 5):** Every exact strong-1-form-symmetric 2D IMTO fixed point has rank-deficient local marginals, making finite Markov length and $\sim_{\mathrm{LRC}_\infty}$ perturbatively unstable under weak local channels (Newsom–Levin; Negari–Zou–Hsieh). Switching to $\sim_{\mathrm{LRC}_{\mathrm{poly}}}$ retains 100% of both anomaly invariants while resolving this stability obstruction. Bare two-way local connectivity fails by collapsing $\rho_{\mathrm{loop}}^{00}$ to $|0\rangle\langle 0|^{\otimes N}$ on $T^2$.

## Files

- `submission/solution.md` — Complete self-contained mathematical paper with definitions, Theorems 1–5, full proofs, and references.
- `submission/verify.py` — Standalone exact finite-lattice numerical verification script (runs in ~9 s under `python3 -B -I -W error`).
- `check_output.txt` — Verbatim stdout from an independent fresh-copy run of `verify.py`.
- `log.md` — Timestamped UTC research and verification log.
- `ISSUE_DRAFT.md` — Ready-to-review Physics Commons submission draft.

## Reproducing the Verification

```sh
python3 -B -I -W error submission/verify.py
```
