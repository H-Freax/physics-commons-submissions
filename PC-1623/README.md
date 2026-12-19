# PC-1623: Sharp Two-Dimensional Fermionic Kinetic-Energy Constant at $\gamma = 1$

## Summary of Results

This package provides a rigorous partial resolution and certified analytical advance on Physics Commons problem **PC-1623** (`https://openrsi.foundation/openrsi-physics/#commons/p/PC-001623`), which asks whether the sharp 2D fermionic kinetic-energy constant $K_2$ (dually $L_{1,2} = \frac{1}{4 K_2}$) equals the $N = 1$ Townes-soliton constant $K_2^{(1)} = \|Q\|_2^2 / 2$.

1. **Theorem 1 & Corollaries 1.1–1.3 (Sharp Operator-Valued 2D Radial Lieb–Thirring Inequality & Sub-$4\pi$ Full-Spectrum Resolution):**
   - For every separable complex Hilbert space $\mathcal{H}$, every $N \ge 1$, and every orthonormal family $\Phi_1, \dots, \Phi_N \in L^2((0,\infty); \mathcal{H})$ with $\int_0^\infty y \|\Phi_j'(y)\|_{\mathcal{H}}^2 \, dy < \infty$,
     $$\sum_{j=1}^N \int_0^\infty 2y \|\Phi_j'(y)\|_{\mathcal{H}}^2 \, dy \ge \frac{K_2^{(1)}}{2\pi} \int_0^\infty \mathrm{Tr}_{\mathcal{H}}\!\left(R(y)^2\right) dy,$$
     with the **exact sharp** 2D Townes constant $K_2^{(1)}/(2\pi) = \|Q\|_2^2/(4\pi)$.
   - **Corollary 1.1:** Completely settles PC-1623 in the entire radially symmetric subspace: $K_2^{\mathrm{rad}} = K_2^{(1)}$ and $L_{1,2}^{(m=0)} = L_{1,2}^{(1)}$ for all $N \ge 1$.
   - **Corollary 1.2:** Proves the **full-spectrum** sharp 2D Lieb–Thirring inequality $\mathrm{Tr}_{L^2(\mathbb{R}^2)}(-\Delta + V)_- \le L_{1,2}^{(1)} \int_{\mathbb{R}^2} V_-^2 \, dx$ for every radial potential $V \in L^1_{\mathrm{rad}}(\mathbb{R}^2) \cap L^2_{\mathrm{rad}}(\mathbb{R}^2)$ satisfying the scale-invariant bound $\|V_-\|_{L^1(\mathbb{R}^2)} \le 4\pi$ (which strictly contains an open $L^1$-neighborhood of the Townes soliton manifold, since $\|Q\|_2^2 \approx 11.7009 < 4\pi \approx 12.5664$).
   - **Corollary 1.3:** Establishes the sharp non-radial polar Hilbert–Schmidt radial-derivative bound for arbitrary $\psi_1, \dots, \psi_N \in H^1(\mathbb{R}^2)$ and strictness $K_2^{(m)} > K_2^{(1)}$ for every fixed angular-momentum sector $m \neq 0$.
2. **Theorem 2 (Exact 2D Coulomb-Matrix / Non-Abelian Menger-Curvature Identity):** Proves a non-radial exact Bogomol'nyi-type identity for arbitrary orthonormal families in $H^1(\mathbb{R}^2)$ whose residual vanishes identically (recovering $K_2^{\mathrm{cl}} = 2\pi$) on both the 2D homogeneous Fermi sea ($N \to \infty$) and the 2D Liouville/Cauchy soliton ($N = 1$).
3. **Theorem 3 (Asymptotic Two-Soliton Repulsion at $(d=2, \gamma=1)$ & Local Stability):** Proves an exact two-soliton kinetic-excess identity and shows $T(R) - K_2^{(1)} \int \rho_R^2 = \frac{2\pi^3 \kappa^4}{\|Q\|_2^4} e^{-2R}(1 + O(R^{-1/2})) > 0$ as $R \to \infty$, establishing the sign reversal of the Frank–Gontier–Lewin attraction mechanism at the critical threshold $\gamma = 2 - d/2 = 1$.
4. **Theorem 4 (Outward-Rounded Interval Certification):** Certifies via `mpmath.iv` outward-rounded interval Taylor integration and Sturm oscillation theory:
   - $Q(0) \in [2.206200864650, \, 2.206200864656]$,
   - $\|Q\|_2^2 \in [11.7008963262, \, 11.7008967228] < 4\pi$,
   - $K_2^{(1)} \in [5.8504481631, \, 5.8504483614]$,
   - $L_{1,2}^{(1)} \in [0.042731767645, \, 0.042731769094]$,
   - $L_{1,2}^{(1)} / L_{1,2}^{\mathrm{cl}} \in [1.0739664584, \, 1.0739664949]$,
   - $N_-(-\Delta - Q^2) = 1$ (no second negative eigenvalue in any angular-momentum sector $m \in \mathbb{Z}$).

**Honest Scope:** The unrestricted non-radial universal constant $K_2$ vs. $K_2^{(1)}$ (and radial potentials with $\|V_-\|_{L^1} > 4\pi$ having non-radial bound states) remains open; the best universal upper bound remains $L_{1,2} \le \frac{2}{\sqrt{3}} L_{1,2}^{\mathrm{cl}}$ (Read–Schulz, 2026).

## File Inventory

- `README.md` — Summary, reproduction instructions, and file inventory.
- `log.md` — Timestamped research and verification trajectory log.
- `submission/solution.md` — Complete, self-contained proof manuscript (Theorems 1–4, Lemmas 1–2, Corollaries 1.1–1.3).
- `submission/verify.py` — Standalone independent verifier (`mpmath.iv`, `sympy`, `numpy`, `scipy`) with four negative/falsification controls.
- `check_output.txt` — Exact stdout from running `verify.py` on a fresh isolated copy with `python3 -B -I`, ending in `VERDICT_JSON`.
- `ISSUE_DRAFT.md` — Ready-to-review Physics Commons submission draft formatted to `.github/ISSUE_TEMPLATE/submit-solution.yml`.

## Reproduction

Requires Python 3 with `mpmath`, `numpy`, `scipy`, and `sympy`. Copy `submission/` to a fresh temporary directory and run in isolated mode:

```sh
cp -r submission /tmp/pc-check-PC-1623
cd /tmp/pc-check-PC-1623
python3 -B -I verify.py
```

The verifier completes in ~20 seconds and emits `VERDICT_JSON: {...}` with `"status": "PASS"`.
