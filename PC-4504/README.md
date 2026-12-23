# PC-4504: Joint Thermal and Perturbative Stability of the Deterministic Scale-8 Cubic-Lattice Welded Quantum Code (Revision 2)

This directory contains the complete, Revision 2 hardened solution and standalone pure-Python verification suite for Physics Commons problem **PC-4504** (`PC-004504`), resolving joint positive-temperature thermal stability (unperturbed and under weak finite-range static perturbations) and zero-temperature perturbative stability for the unmodified deterministic scale-8, $(30, 1)$-embedded cubic-lattice welded quantum code constructed in Section 6.2 of [arXiv:2605.10943](https://arxiv.org/abs/2605.10943) (posed as an open problem in Section 8.3 of [arXiv:2611.21749](https://arxiv.org/abs/2611.21749)).

## Directory Contents

- `submission/solution.md` — Self-contained mathematical proof establishing:
  1. Uniform star, merged-cluster, and single-lattice-site open-star local acyclicity (Lemma 2.1, across all 22 primal/dual star classes, 1,500 concrete vertices, and 10 merged Section 6.2 clusters), exact single-qubit preservation ($\dim H^1 = \dim H_1 = 1$), and an explicit radius-2 Poincaré duality chain homotopy equivalence $(\Phi, \Psi, K, K^\perp)$ from the $3 \times 3$ incidence double complex $M_{p,q}$.
  2. Exact three-step coarse-graining cycle on the actual Section 6.2 gadgets ($X_{(2j)} \xrightarrow{\pi_A} \widetilde{X}_{(2j-1)} \xrightarrow{\text{2-stage }\mathcal{R}_X} \widehat{X}_{(2j-2)} \xrightarrow{\pi_C} X_{(2j-2)}$ and its exact dual shifted by 1 level on $\mathcal{F}^\perp$): bounded-neighborhood coarse-face blocks $B(\tilde{f})$ for red-rib doubling (resolving the `[6,7]x[6,7]` at $z=0$ + `(1,1,1)`-translated copy counterexample), explicit all-degree local cochain maps ($\pi_A$, $\pi_C$, and $\pi_{B, 0} = \pi_0 \circ \rho_{\mathrm{split}}$ with two-face split-BLUE projection $\rho_{\mathrm{split}}^2(S) = W_{x-} + W_{y-}$), explicit local dual 0-cocycle $\chi_T^\perp \in H^0(\widetilde{X}, \mathcal{F}^\perp)$ derivation of the degenerate-strip parity with exact overlap accounting from `Figs. 22–26`, strict two-hop contraction $\kappa = \frac{4}{5} < 1$ ($\eta = \frac{\ln(5/4)}{6\ln 8} \approx 0.017885$), connected-component lifting, and exact logical discrepancy invariance in **both** CSS sectors.
  3. Non-circular scale-matched Relative Cone Acyclicity $\mathrm{RCA}(L_k^*, C)$ on the actual Example 6.5 attachment identifications ($L_k^* = \frac{1}{4} 8^{2k-1}$, universal 1-cocycle collar $C_{\mathrm{co}} = 1000$ covering all $m \ge 2$ including $m = 6, r = 1464$, and dual-sector collar $C = 3004$ accounting for the $+2$ duality input shift through dilation), with a rigorous single-lattice-site open-star stopping case via Lemma 2.1 (handling radius-1 corner balls meeting two face boundary edges), implying uniform zero-temperature bulk gap $\Delta E > 1/2$ and superpolynomial splitting $\Delta E_{\mathrm{split}} = \mathcal{O}(L_k^{-\infty})$.
  4. Perturbed positive-temperature Gibbs concentration (Theorem 5.3) with an exact $2 \times 2$ matrix-valued operator-norm treatment of large closed logical polymers $\mathcal{Z}(A_*; \sigma) \in \mathcal{B}(\mathrm{ran}(\Pi_\sigma))$ and 1-perturbation-buffered comparison, paired with the full-generator KMS detailed-balance lifetime theorem (Theorem 5.4) explicitly limited to its proven uniform/rate-weighted spatial truncation hypotheses at radius $R_{\mathrm{prot}, k}$.
- `submission/verify.py` — Standalone zero-dependency Python 3 standard-library verification script (7 test suites, single-thread env guards at top, reproducing every Round-1 and Round-2 referee counterexample).
- `submission/check_output.txt` (and mirrored `check_output.txt`) — Exact stdout captured from running `python3 -u -B -I -W error verify.py` on a fresh isolated copy (`ALL_TESTS_PASSED` in `2.35 s`, exit code `0`, zero warnings).
- `log.md` — Timestamped UTC working log documenting the primary-source audit, mathematical derivations, red-team audit, Revision 1, and Revision 2 verification.
- `trace/` — Preserved original solving trajectory directory.
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md` — Ready-to-post Revision 2 issue update and point-by-point response.

## Reproduction

```sh
python3 -u -B -I -W error submission/verify.py
```

Expected runtime: $\approx 2.4\text{ s}$; exit code `0`; final JSON line `"status": "ALL_TESTS_PASSED"`.
