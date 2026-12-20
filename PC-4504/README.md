# PC-4504: Joint Thermal and Perturbative Stability of the Deterministic Scale-8 Cubic-Lattice Welded Quantum Code

This directory contains the complete, red-team-hardened solution and standalone pure-Python verification suite for Physics Commons problem **PC-4504** (`PC-004504`), resolving joint positive-temperature thermal stability (unperturbed and under weak finite-range static perturbations) and zero-temperature perturbative stability for the unmodified deterministic scale-8, $(30, 1)$-embedded cubic-lattice welded quantum code constructed in Section 6.2 of [arXiv:2605.10943](https://arxiv.org/abs/2605.10943) (posed as an open problem in Section 8.3 of [arXiv:2611.21749](https://arxiv.org/abs/2611.21749)).

## Directory Contents

- `submission/solution.md` — Self-contained mathematical proof establishing:
  1. Uniform star and merged-cluster local acyclicity (via sheet-subdivision invariance across all topological vertex star classes and merged clusters $V_{\{P,D_0,D_1\}}, V_{\{P,C_0\}}, V_{\{O_1,O_2\}}$), exact single-qubit cohomology preservation ($\dim H^1 = \dim H_1 = 1$), and an explicit radius-2 Poincaré duality chain homotopy equivalence $(\Phi, \Psi, K, K^\perp)$ from the $3 \times 3$ incidence double complex $M_{p,q}$.
  2. Exact two-stage syndrome cleaning on the unmodified two-layer scale-8 sheaf code with strict local two-hop contraction factor $\kappa = \frac{3}{4} < 1$ (resolving subdivided T-junction cylinder walls $O-P-Q$, split degree-4 glued-cross edges via $\mathcal{R}_Z \circ \mathcal{R}_X$ alternation, and degenerate triangle/square faces via deterministic layer-0 tie-breaking).
  3. Non-circular scale-matched Relative Cone Acyclicity $\mathrm{RCA}(L_k^*, C)$ ($L_k^* = \frac{1}{2} 8^{2k - 1}$, universal linear collar $C \le 800$, specifically $C \le 737$ for 1-cocycles) via base-level $\mathcal{Q}_{(1)}$ pullback ($\mathrm{TQO\text{-}1}$) and centered 0-cocycle extension induction ($r_{s+1} = (r_s + 3.5)/8$, stopping undoubled diameter $\le 2.0996 < 6$), implying uniform bulk spectral gap $\Delta E > 1/2$ and superpolynomial ground-space splitting $\Delta E_{\mathrm{split}} = \mathcal{O}(L_k^{-\infty})$ at $T = 0$.
  4. Stretched-exponential decoded memory lifetime $\tau_{\mathrm{mem}} = \exp(\Omega(N^\eta))$ ($\eta = \frac{\ln(4/3)}{6\ln 8} \approx 0.023058$ in both cubic-box volume $N = L_k^3$ and active code qubits $|Q_{(2k)}| = O(N)$) at fixed sufficiently low positive temperature $0 < T < T_c$, both unperturbed and under weak finite-range static perturbations $V$ via a spatial-polymer imaginary-time Kotecký–Preiss quantum cluster expansion (retaining $1/k!$ time-simplex control, exact rooted + bipartite realizable witnesses $\tau_Z \in \mathcal{S}_{2k}^Z, \tau_X \in \mathcal{S}_{2k}^X$, pointwise $e^{-\Omega(L_k)}$ large-polymer control, universal CPTP KMS-symmetric Dirichlet bounds including CKG baths with Lamb shift, and non-degeneracy of $\|O_0\|_{\mathrm{KMS}}$ via a 1-perturbation-buffered safe subspace).
- `submission/verify.py` — Standalone zero-dependency Python 3 standard-library verification script testing all six algebraic, combinatorial, geometric, homological, cluster-expansion, and non-commuting KMS matrix pillars plus seven negative controls.
- `check_output.txt` — Exact stdout captured from running `python3 -B -I -W error verify.py` on a fresh isolated copy.
- `log.md` — Timestamped UTC working log documenting the primary-source audit, mathematical discoveries, red-team adversarial audit findings and fixes, and isolated verification runs.
- `ISSUE_DRAFT.md` — Pre-formatted Physics Commons solution submission draft matching `.github/ISSUE_TEMPLATE/submit-solution.yml`.

## Reproduction

Run the standalone verifier with Python 3 (standard library only, bytecode/user-site isolated, warnings treated as errors):

```sh
python3 -B -I -W error submission/verify.py
```

Expected runtime: $\approx 7\text{ s}$; exit code `0`; final JSON line `"status": "ALL_TESTS_PASSED"`.
