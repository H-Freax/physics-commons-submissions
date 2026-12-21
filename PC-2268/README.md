# PC-2268 Solution: Incompressible and Compressible Hydrodynamic Limits of Hard Spheres on Tori in Dimensions $d \ge 4$

## Summary of Result

We give a complete, self-contained proof of both particle-to-fluid hydrodynamic limits for diameter-$\varepsilon$ elastic hard spheres on the periodic unit torus $\mathbb{T}^d$ in every fixed spatial dimension $d \ge 4$, initialized from the grand-canonical non-overlap ensemble with activity $a_\varepsilon = \delta^{-1}\varepsilon^{-(d-1)}$:

1. **Incompressible Navier–Stokes–Fourier (NSF) limit (Main Theorem 1):** Starting from a well-prepared $O(\delta)$ perturbation of the spatially uniform Maxwellian $M(v) = (2\pi)^{-d/2}e^{-|v|^2/2}$ with divergence-free velocity $u_0$, zero-mean density $\rho_0$, cancelling first-order pressure perturbation $\rho_0 + \theta_0 = 0$, and an explicit mass-preserving $O(\delta^4)$ positivity tail, we prove that on diffusive times $t = \tau/\delta$ ($\tau \in [0, \tau_*]$) under the explicit joint scaling
   $$
   \delta^{-1} \le c_{\mathrm{NSF}} \sqrt{\log|\log\varepsilon|}, \qquad c_{\mathrm{NSF}} = \min\!\left(\frac{c_0}{\max(1, A_{\mathrm{NSF}})},\; \sqrt{\frac{c_0}{\max(1, A_{\mathrm{NSF}})\max(1, \tau_*)}}\right),
   $$
   both the grand-canonical ($a_\varepsilon^{-1}$) and self-normalized ($N^{-1}$) untruncated rescaled empirical density and velocity converge in probability against smooth spatial test functions $\psi \in C^\infty(\mathbb{T}^d)$ to the smooth $d$-dimensional incompressible Navier–Stokes–Fourier solution $(u, \rho)$ with viscosity $\mu_d > 0$ and thermal diffusivity $\tilde{\kappa}_d = \frac{2}{d+2}\kappa_d > 0$.

2. **Compressible Euler limit (Main Theorem 2):** Starting from a well-prepared order-$K$ Hilbert expansion ($K = m = \lfloor d/2 \rfloor + 2$) around a smooth local Maxwellian $\mathcal{M}[\rho, u, T]$ with strictly positive density $\rho > 0$ and **arbitrary** strictly positive temperature $T > 0$ on $[0, T_*] \times \mathbb{T}^d$ (**no temperature-ratio restriction $\sup T < 2\inf T$ is required**), we prove that at fixed transport times $t \in [0, T_*]$ under the explicit joint scaling
   $$
   \delta^{-1} \le c_{\mathrm{Eul}} \min\!\left(\sqrt{\log|\log\varepsilon|},\; \frac{\log|\log\varepsilon|}{\max(1, T_*)}\right), \qquad c_{\mathrm{Eul}} = \frac{c_0}{\max(1, A_{\mathrm{Eul}})},
   $$
   both the grand-canonical and self-normalized untruncated empirical density, momentum, and total energy converge in probability against smooth spatial tests $\psi \in C^\infty(\mathbb{T}^d)$ to $(\rho, \rho u, \frac{1}{2}\rho(|u|^2 + dT))$.

## Method

- **$d$-Dimensional Linearized Boltzmann Theory (Section 2):** Direct derivation of the hard-sphere collision frequency $\nu_d(v)$, $d$-dimensional Carleman gain kernel ($|v-v'|^{-(d-2)}$ singularity), weighted Grad kernel estimates, spectral gap, bilinear $L^2$/$L^\infty$ bounds, and a self-contained Grad–Caflisch exponential decay proof for $L^{-1}$ ($0 \le \gamma < 1/4$) and $\mathcal{L}_{\mathcal{M}}^{-1}$ ($\mathcal{M}^{1-\eta}$ for all $\eta \in (0, 1/2)$) via $m_d = \lfloor d/4 \rfloor + 1$ Riesz-Young iterations and a truncated exponential barrier.
- **Boltzmann-to-NSF in $d \ge 4$ (Section 3):** 3-term diffusive expansion $g_\delta = \delta g_1 + \delta^2 g_2 + \delta^3 g_3 + \delta^2 R_\delta$, closed via a global $H^s_x L^2_v$ contraction ($s = \lfloor d/2 \rfloor + 1 > d/2$) and a zero-$\delta$-loss single-step $L^\infty_x L^2_v \to L^\infty_{x,v}(\langle v \rangle^{d+1})$ Duhamel bootstrap, yielding remainder $O(\delta^2)$ in $e^{-|v|^2/4}\langle v \rangle^{-(d+1)} L^\infty$.
- **Boltzmann-to-Euler in $d \ge 4$ without $\sup T < 2\inf T$ (Section 4):** Order-$K$ Hilbert expansion ($K = m = \lfloor d/2 \rfloor + 2$) with $d$-dimensional linearized Friedrichs symmetrizer $S = \operatorname{diag}(T/\rho, \rho I_d, \frac{d\rho}{2T})$, coupled Caflisch splitting $F_R = \mathcal{M}^{1/2} g_1 + \mathcal{M}_*^{1/2} g_2$ with $T_{\mathrm{glob}} = 2 T_{\max}$, weighted energy $\|g_1\|_{L^2}^2 + \delta^{-1}\|g_2\|_{L^2}^2$, and single-iteration $L^2 \to L^\infty$ bootstrap on $\mathbb{T}^d \times \mathbb{R}^d$ (losing $\delta^{-d/2}$, absorbed by $\delta^{m-1-d/2} \le \delta^{1/2}$).
- **Particle-to-Fluid Coupling (Section 5):** Coupled with Theorem 1.1 of Hua (arXiv:2609.29566) via exact grand-canonical second-moment variance identities, hard-core initial monotonicity $0 \le f_1(0) \le n_0$, exact microscopic kinetic-energy conservation (removing velocity cutoffs for both momentum and energy), and $N/a_\varepsilon \xrightarrow{\mathbb{P}} 1$ concentration.

## Files

- `submission/solution.md` — Full self-contained mathematical proof.
- `submission/verify.py` — Standalone zero-dependency Python 3 verifier (stdlib only).
- `submission/check_output.txt` — Recorded output of `verify.py`.
- `log.md` — Research, derivation, and red-team audit log.
- `ISSUE_DRAFT.md` — Ready-to-review Physics Commons submission issue draft.

## Reproduction

Run the standalone verifier in an isolated Python 3 environment:

```sh
python3 -B -I -W error submission/verify.py
```

Expected final JSON verdict line:

```json
{"valid": true, "problem": "PC-002268", "checks_passed": 6, "checks_total": 6, "dimensions_verified": [4, 5, 6, 7, 8, 10], "arbitrary_temperature_ratio_verified": true, "untruncated_empirical_moments_verified": true}
```

## Sources Used

- Z. Hua, *A Periodic Long-Time Boltzmann–Grad Limit in Every Fixed Dimension $d \ge 4$*, arXiv:2609.29566 (2026), Theorem 1.1 and Section 4. https://arxiv.org/abs/2609.29566
- Y. Deng, Z. Hani, and X. Ma, *Hilbert's sixth problem: derivation of fluid equations via Boltzmann's kinetic theory*, arXiv:2503.01800 (2025). https://arxiv.org/abs/2503.01800
- Y. Deng, Z. Hani, and X. Ma, *Long time derivation of the Boltzmann equation from hard sphere dynamics*, arXiv:2408.07818 (2024). https://arxiv.org/abs/2408.07818
- R. E. Caflisch, *The fluid dynamic limit of the nonlinear Boltzmann equation*, Comm. Pure Appl. Math. 33 (1980), 651–666.
- Y. Guo, *Boltzmann diffusive limit beyond the Navier–Stokes approximation*, Comm. Pure Appl. Math. 59 (2006), 626–687.
- Y. Guo, J. Jang, and N. Jiang, *Local Hilbert expansion for the Boltzmann equation*, Kinet. Relat. Models 2 (2009), 205–214.
- I. Gallagher and I. Tristani, *On the convergence of smooth solutions from Boltzmann to Navier–Stokes*, Ann. Henri Lebesgue 3 (2020), 561–614 (arXiv:1903.02214). https://arxiv.org/abs/1903.02214
- N. Jiang, Y.-L. Luo, and S. Tang, *Compressible Euler limit from Boltzmann equation with complete diffusive boundary condition in half-space*, arXiv:2104.11964 (2021). https://arxiv.org/abs/2104.11964
- N. Jiang, Y.-L. Luo, and S. Tang, *Grad–Caflisch pointwise decay estimates revisited*, arXiv:2206.02677 (2022). https://arxiv.org/abs/2206.02677
