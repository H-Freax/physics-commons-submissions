# PC-11963: Local Phase Equivalence for Intrinsically Mixed Topological Order (Revision 1)

This directory contains a rigorously verified **partial-result** submission (Revision 1) for Physics Commons problem **PC-11963** (*Local phase equivalence for intrinsically mixed topological order*, https://openrsi.foundation/openrsi-physics/#commons/p/PC-11963).

## Overview of Results

We prove five quantitative theorems scoped cleanly to 2D Abelian IMTOs:

1. **Microscopic Equivalence Criterion & Exact Localizability (Theorem 1):** Polynomial-accuracy step-wise locally reversible local-channel equivalence ($\sim_{\mathrm{LRC}_{\mathrm{poly}}}$) and $\sim_{\mathrm{LRC}_\infty}$ are exact equivalence relations satisfying backward and forward localizability using only the $K$ sequential trajectory states.
2. **Dressed Strong–Strong and Mixed Strong–Weak 1-Form Anomaly Preservation (Theorem 2):** Distinguishing contractible scalar strong symmetries from noncontractible logical algebras (such as anticommuting $W_x^{e^2}, W_y^m$ in the hybrid $\mathbb{Z}_4$ IMTO), we prove via an exact cut-free backward-cone telescoping proof (requiring no circuit cutting or local string factorization) that dressed strong contractions and forward-dressed weak channels preserve both $B_{\mathrm{ss}}$ and $\chi_{\mathrm{sw}}$ within $2\eta + (8K+6)\varepsilon_{\mathrm{rev}}$, that ancilla-stabilized local unitaries preserve exact $(A, \theta, B_{\mathrm{ss}})$ on $\rho^{(2)} \otimes |0\rangle\langle 0|_E$, and we derive a completely dimension-independent lower bound on the sector-averaged Levin–Wen annulus CMI (plus single-sector bounds under explicit sector-entropy / area conditions).
3. **Exact Disk-to-Torus Lifting Theorem via $4 \times 4$ Euclidean-Contractible Atlas (Theorem 3):** For $R < L/40$, every thickened disk $D_{c, +R}$ has Euclidean diameter $< 0.495 L < L/2$, yielding global lifting error $(32K - 16)\varepsilon_{\mathrm{rev}}$ for all states satisfying the punctured-torus CPTP encoding condition (proved explicitly for classical deformable-loop mixtures and Abelian stabilizer IMTO fixed points). Contractibility is explicitly noted as sufficient for non-unitary lifting, not necessary for unitary channels.
4. **Conditional $5 \times 5$ Block-Colored Rotated-Petz Recovery (Theorem 4):** Uniformly finite Markov length along the $25T$ color-ordered trajectory states is sufficient for $\sim_{\mathrm{LRC}_{\mathrm{poly}}}$ and $\sim_{\mathrm{LRC}_\infty}$ (Corollary 4a); Corollary 4b is retained explicitly as a conditional sufficiency theorem under uniform algebraic CMI decay ($\alpha > D\nu$) on the block-scale-dependent color-ordered intermediate states.
5. **Rank Deficiency at Fixed Points & Negative Controls (Theorem 5):** Exact strong-1-form-symmetric IMTO fixed points have rank-deficient disk marginals; unconditional perturbative stability under arbitrary weak local perturbations (including proving uniform algebraic CMI bounds on the intermediate color-ordered states of the Newsom–Levin channel) remains open.

## Files

- `submission/solution.md` — Revised mathematical proofs (Theorems 1–5) and references.
- `submission/verify.py` — Standalone exact finite-lattice numerical verification script (`python3 -u -B -I -W error submission/verify.py`).
- `submission/check_output.txt` and `check_output.txt` — Verbatim stdout from a clean isolated run of `verify.py`.
- `log.md` — Timestamped UTC research and revision log.
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md` — Prepared issue update and point-by-point referee response.
