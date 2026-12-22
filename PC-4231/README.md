# PC-4231: Quasi-Adiabatic Spectral-Flow Locality for Gapped Two-Dimensional Coulomb Systems

This directory contains the proof write-up, independent numerical verification suite, research log, and issue draft for Physics Commons problem **PC-4231** (*Quasi-adiabatic spectral-flow locality for gapped two-dimensional Coulomb systems*).

## Summary of Main Results

We prove seven rigorous theorems that establish dipole-upgraded Lieb–Robinson locality for 2D $1/r$ Coulomb fermion dynamics, resolve local-perturbation spectral flows and ground-state clustering unconditionally, demonstrate extensive flow locality beyond operator-norm localizability, and isolate the exact remaining obstruction for general extensive paths:

1. **Theorem 1 (Dipole-Upgraded Lieb–Robinson Bound):** Using an exact charge-shift Fourier decomposition and an exact Hermitian factorization of the interaction-picture commutator ODE, $U(1)$ charge conservation upgrades the $1/r$ Coulomb interaction ($\alpha = 1 < d = 2$) to an effective dipole–dipole kernel $\alpha_{\mathrm{eff}} = 3 > d = 2$, yielding the uniform-in-$L$ bound
   $$\big\| [e^{i t H_L(s)} A_X e^{-i t H_L(s)}, B_Y] \big\| \le C(X, Y)\, \|A_X\|\, \|B_Y\|\, \frac{e^{\lambda_+ |t|} - 1 + g_C |t|}{(1 + \mathrm{dist}(X, Y))^3}$$
   on the entire fixed-charge Hilbert space $\mathcal{H}_{L, N}$.
2. **Theorem 2 (No-Go for Operator-Norm Local Approximation):** Even in a uniformly gapped disjoint-dimer 2D Coulomb model (with rigorously bounded universal Madelung constant $C_{\mathrm{Mad}} < 2.63$, $C_* < 2.25$, and compatible gap parameters such as $M = 3.0 g_C, \gamma = 0.4 g_C, \epsilon = 0.2 g_C$), explicit binary exterior configurations $n^{(1)}, n^{(2)} \in \{0, 1\}^{\Lambda_L}$ of exact equal charge $L^2/2$ and identical Néel interior on $B_r(e_0)$ shift $\Delta E_{e_0}$ to $\pm \gamma + O(r^{-2})$, forcing $\inf_{O \in \mathcal{A}_{B_r(e_0)}} \|D_{L,e_0}(0) - O\| \ge \epsilon/\gamma - O(\epsilon g_C/(\gamma^2 r^2))$ at macroscopic radius $r = \lfloor c L \rfloor$. Thus standard conditional-expectation localization fails.
3. **Theorem 3 (Exact 2D $\alpha = 3$ Signed Dipolar Invariant-Subspace Embedding & Obstructions):** The $Q_e \equiv 1$ disjoint-dimer invariant subspace $\mathcal{H}_{\mathrm{dim}}$ embeds the 2D signed dipolar ($\alpha = 3$) Ising lattice identically into fixed-$1/r$-Coulomb electrons with exact angular coupling $J_{e,e'} = \frac{g_C}{4}\frac{v^2 - 2u^2}{(u^2+v^2)^{5/2}} + O(g_C(1+|e-e'|)^{-5})$ (vanishing near $v = \pm\sqrt{2}\,u$), while two charge defects on macroscopically polarized states gain $\Theta(g_C \log L)$ Coulomb energy against any fixed on-dimer penalty $U_{\mathrm{dim}}(Q_e-1)^2$, obstructing a generic full-$\mathcal{H}_{L,N}$ gapped embedding.
4. **Theorem 4 (Unconditional Power-Law Ground-State Clustering):** Every uniformly gapped, **exactly degenerate** 2D $1/r$ Coulomb ground-state sector $H_L(s) P_L(s) = E_0(s) P_L(s)$ obeys the symmetrized bound $\|P_L(s)(A_X(I - P_L(s))B_Y + B_Y(I - P_L(s))A_X)P_L(s)\| \le C \|A_X\| \|B_Y\| (1 + \mathrm{dist}(X, Y))^{-3\gamma/(2\lambda_+ + \gamma)}$ uniformly in $L$ and $s$ (equivalently retaining $\frac{1}{2}[P_L A_X P_L, P_L B_Y P_L]$), yielding one-sided clustering $\|P_L(s) A_X (I - P_L(s)) B_Y P_L(s)\| \le \frac{C}{2}\|A_X\|\|B_Y\|(1+\mathrm{dist}(X,Y))^{-\mu}$ for unique ground states or commuting ground-sector projections (Corollary 4.1).
5. **Theorem 5 (Single-Term Locality, Local-Perturbation Spectral Flow, & LPPL):** Every $D_{L, Z}(s)$ obeys a uniform sub-polynomial commutator bound, proving the full PC-4231 operator-norm spectral-flow bound and LPPL for all local-perturbation paths (with arbitrary extensive 2D hopping backgrounds).
6. **Theorem 6 (Extensive Flow Locality Beyond Localizability):** For the extensive, non-commuting, non-localizable generator $D_L(0) = \sum_{e \in \mathcal{D}} D_{L,e}(0)$, exact Hermitian factorization proves a uniform-in-$L$ $1/r^3$ Lieb–Robinson bound for $U_0(s) = e^{-i s D_L(0)}$ on all of $\mathcal{H}_{L, N}$.
7. **Theorem 7 (Frozen Far-Field Multipole Stability):** The smoothed far electric field $\vec{E}_{\ge \rho}(x_0)$ has norm $\Theta(\log(L/\rho))$ yet obeys $\|[H_L(s), \vec{E}_{\ge \rho}(x_0)]\| \le C g_C J / \rho$ uniformly in $L$ and $s$.

## Files

- `submission/solution.md` — Complete mathematical proofs of Theorems 1–7, discussion of the remaining open frontier, and references.
- `submission/verify.py` — Standalone verification script (NumPy + SciPy) testing every algebraic identity, gap inequality, non-localizability lower bound, dipolar embedding, ground-state clustering, exact 4th-order Gauss–Legendre Magnus spectral flow, and frozen far-field bound.
- `check_output.txt` / `submission/check_output.txt` — Verbatim output of running `python3 -u -B -I -W error verify.py` from an isolated clean copy.
- `log.md` — Timestamped UTC research log.

## Reproducing the Verification

```sh
python3 -u -B -I -W error submission/verify.py
```

Expected runtime: ~20 seconds on CPU, ending with `"verdict": "ALL_CHECKS_PASSED"`.
