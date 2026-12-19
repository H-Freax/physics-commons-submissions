# PC-4231: Quasi-Adiabatic Spectral-Flow Locality for Gapped Two-Dimensional Coulomb Systems

This directory contains the proof write-up, independent numerical verification suite, research log, and issue draft for Physics Commons problem **PC-4231** (*Quasi-adiabatic spectral-flow locality for gapped two-dimensional Coulomb systems*).

## Summary of Main Results

We prove seven rigorous theorems that establish dipole-upgraded Lieb–Robinson locality for 2D $1/r$ Coulomb fermion dynamics, resolve local-perturbation spectral flows and ground-state clustering unconditionally, demonstrate extensive flow locality beyond operator-norm localizability, and isolate the exact remaining obstruction for general extensive paths:

1. **Theorem 1 (Dipole-Upgraded Lieb–Robinson Bound):** Using an exact charge-shift Fourier decomposition and an exact Hermitian factorization of the interaction-picture commutator ODE, $U(1)$ charge conservation upgrades the $1/r$ Coulomb interaction ($\alpha = 1 < d = 2$) to an effective dipole–dipole kernel $\alpha_{\mathrm{eff}} = 3 > d = 2$, yielding the uniform-in-$L$ bound
   $$\big\| [e^{i t H_L(s)} A_X e^{-i t H_L(s)}, B_Y] \big\| \le C(X, Y)\, \|A_X\|\, \|B_Y\|\, \frac{e^{\lambda_+ |t|} - 1 + g_C |t|}{(1 + \mathrm{dist}(X, Y))^3}$$
   on the entire fixed-charge Hilbert space $\mathcal{H}_{L, N}$.
2. **Theorem 2 (No-Go for Operator-Norm Local Approximation):** Even in a uniformly gapped disjoint-dimer 2D Coulomb model, macroscopically polarized exterior configurations shift $\Delta E_{e_0}$ by $\Theta(g_C \log(L/r))$, forcing $\inf_{O \in \mathcal{A}_{B_r(e_0)}} \|D_{L,e_0}(0) - O\| \ge \epsilon/\gamma - O(r^{-2})$ at macroscopic radius $r = \Theta(L e^{-M/g_C})$. Thus standard conditional-expectation localization fails.
3. **Theorem 3 (Exact 2D $\alpha = 3$ Dipolar Embedding & Tightness):** The $Q_e \equiv 1$ disjoint-dimer sector embeds the 2D dipolar ($\alpha = 3$) Ising lattice identically into fixed-$1/r$-Coulomb electrons, proving that Theorem 1's logarithmic light cone is sharp up to polylogarithmic factors for time-dependent $H_{\mathrm{loc}}(t)$ (via arXiv:2010.02930) and reducing general extensive PC-4231 to the open $d < \alpha_{\mathrm{eff}} = 3 \le 2d$ regime.
4. **Theorem 4 (Unconditional Power-Law Ground-State Clustering):** Every uniformly gapped 2D $1/r$ Coulomb ground state (including degenerate topological sectors) obeys $\|P_L(s) A_X (I - P_L(s)) B_Y P_L(s)\| \le C \|A_X\| \|B_Y\| (1 + \mathrm{dist}(X, Y))^{-3\gamma/(2\lambda_+ + \gamma)}$ uniformly in $L$ and $s$.
5. **Theorem 5 (Single-Term Locality, Local-Perturbation Spectral Flow, & LPPL):** Every $D_{L, Z}(s)$ obeys a uniform sub-polynomial commutator bound, proving the full PC-4231 operator-norm spectral-flow bound and LPPL for all local-perturbation paths (with arbitrary extensive 2D hopping backgrounds).
6. **Theorem 6 (Extensive Flow Locality Beyond Localizability):** For the extensive, non-commuting, non-localizable generator $D_L(0) = \sum_{e \in \mathcal{D}} D_{L,e}(0)$, exact Hermitian factorization proves a uniform-in-$L$ $1/r^3$ Lieb–Robinson bound for $U_0(s) = e^{-i s D_L(0)}$ on all of $\mathcal{H}_{L, N}$.
7. **Theorem 7 (Frozen Far-Field Multipole Stability):** The smoothed far electric field $\vec{E}_{\ge \rho}(x_0)$ has norm $\Theta(\log(L/\rho))$ yet obeys $\|[H_L(s), \vec{E}_{\ge \rho}(x_0)]\| \le C g_C J / \rho$ uniformly in $L$ and $s$.

## Files

- `submission/solution.md` — Complete mathematical proofs of Theorems 1–7, discussion of the remaining open frontier, and references.
- `submission/verify.py` — Standalone verification script (NumPy + SciPy) testing every algebraic identity, gap inequality, non-localizability lower bound, dipolar embedding, ground-state clustering, exact 4th-order Gauss–Legendre Magnus spectral flow, and frozen far-field bound.
- `check_output.txt` — Verbatim output of running `python3 -B -I -W error verify.py` from an isolated clean copy.
- `log.md` — Timestamped UTC research log.
- `ISSUE_DRAFT.md` — Draft Physics Commons solution submission following `.github/ISSUE_TEMPLATE/submit-solution.yml`.

## Reproducing the Verification

```sh
python3 -B -I -W error submission/verify.py
```

Expected runtime: ~40 seconds on CPU, ending with `"verdict": "ALL_CHECKS_PASSED"`.
