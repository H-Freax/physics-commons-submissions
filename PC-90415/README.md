# PC-90415 Solution: Exact Optimality & Uniqueness of the Shortest Periodic Orbit $\mathcal{O} = LR$ in the Classical Lorenz System (All 9 Observables)

## Summary of Result

We completely resolve **Physics Commons PC-90415** ([issue #3459](https://github.com/OpenRSI-Foundation/physics-commons/issues/3459)) across **all 9 distinct observables** ($z^4$, $y^2$, $y^2 z$, $x^4$ ($=\langle x^3 y\rangle$), $x^2 y^2$, $x^2 z^2$, $x y^3$, $y^4$, $y^2 z^2$):

1. **Exact Optimality**: For every one of the 9 observables, the maximal long-time average $\Phi^* = \sup_{x_0 \in \mathbb{R}^3} \limsup_{T \to \infty} \frac{1}{T}\int_0^T \Phi(x(t))\,dt$ in the classical Lorenz system ($\sigma = 10, \rho = 28, \beta = 8/3$) is attained **exactly** on the shortest nontrivial periodic orbit $\mathcal{O} = LR$ ($T_{\mathcal{O}} \in [1.558652210,\, 1.558652211]$).
2. **Uniqueness**: For every one of the 9 observables, the periodic orbit measure $\mu_{\mathcal{O}}$ is the **unique** maximizing invariant probability measure on $\mathbb{R}^3$.

| # | Observable $\Phi$ | Rigorous Enclosure of $\Phi^* = \bar{\Phi}_{\mathcal{O}}$ | Result |
|---|---|---|---|
| 1 | $z^4$ (main) | `[592827.338424, 592827.338427]` | Proved exact & unique |
| 2 | $y^2$ | `[83.676130, 83.676131]` | Proved exact & unique |
| 3 | $y^2 z$ | `[2020.783142, 2020.783143]` | Proved exact & unique |
| 4 | $x^4$ ($=\langle x^3 y\rangle$) | `[9907.612183, 9907.612184]` | Proved exact & unique |
| 5 | $x^2 y^2$ | `[11910.566632, 11910.566633]` | Proved exact & unique |
| 6 | $x^2 z^2$ | `[62426.212013, 62426.212014]` | Proved exact & unique |
| 7 | $x y^3$ | `[15545.496442, 15545.496443]` | Proved exact & unique |
| 8 | $y^4$ | `[21492.831660, 21492.831661]` | Proved exact & unique |
| 9 | $y^2 z^2$ | `[55028.884282, 55028.884284]` | Proved exact & unique |

## Method

To overcome the Tobasco–Goluskin–Doering (2018) polynomial-only barrier (no pure polynomial $V$ can vanish identically along the non-algebraic orbit $\mathcal{O}$), we construct an explicit globally $C^2(\mathbb{R}^3)$ **tube-patched non-polynomial auxiliary function** on the compact absorbing ball $B = \{x^2 + y^2 + (z - 38)^2 \le 40^2\}$:
$$\tilde{V}(x) = V_{\mathrm{poly}}(x) + \chi(\|u\|)\,\big(\psi_0(\theta) + a(\theta)^T u\big) \quad \text{on } \mathcal{T}_{0.070}, \qquad \tilde{V}(x) = V_{\mathrm{poly}}(x) \quad \text{outside } \mathcal{T}_{0.070}.$$
All finite verification steps are certified unconditionally by a standalone, zero-dependency C++17 outward-rounded IEEE-754 interval verifier (`FE_UPWARD` on every thread, `-frounding-math -fno-fast-math -fno-associative-math`, libc-independent outward decimal/scientific printers):
- **Check 0**: IEEE-754 `FE_UPWARD` arithmetic, Machin $\pi$, trigonometric & square-root self-tests.
- **Check 1**: Order-16 Taylor + CAPD doubleton Lohner + 2D Krawczyk existence proof of $\mathcal{O} = LR$ and order-12 Taylor-model enclosures of all 9 averages.
- **Check 2**: Global $C^\infty$ tubular diffeomorphism $\Psi$ on $S^1 \times \overline{B}_{0.070}(0)$ (2048 overlapping arcs + all non-local chord/hyperplane separations).
- **Check 3a/3b**: Explicit $2\pi$-antiperiodic Floquet frame $P(\theta)$ + M-matrix maximum principle proving exact existence, uniqueness, and $O(10^{-11})$–$O(10^{-10})$ error bounds on the exact $\pi$-periodic adjoint $a(\theta)$.
- **Check 4**: Eigenbasis-rotated Sylvester criterion proving $\nabla_u^2(\tilde{D}\circ\Psi) \succ 0$ on the inner core $\|u\| \le 0.004$ (eliminating the residual gap at $u = 0$ via the exact integral Taylor theorem).
- **Check 5**: Strict positivity $\tilde{D} > 0$ on the full annulus $0.004 \le \|u\| \le 0.070$ (including the $C^2$ quintic Hermite cutoff shell $[0.025, 0.070]$).
- **Check 6**: 3D interval octree proving $D_{\mathrm{poly}} > 0$ everywhere on $B \setminus \mathcal{T}_{0.070}$ (with parameterized 3D Krawczyk tube inclusion pruning).

## Directory Structure

- `submission/solution.md` — Complete mathematical proof and certificate specification.
- `submission/verify_pc90415.cpp` — Standalone zero-dependency C++17 outward-rounded interval verifier.
- `submission/pc90415_certs.h` — Exact dyadic IEEE-754 hex-float certificates for the normal frame, Floquet matrix $P(\theta)$, degree-12 polynomials $V_{\mathrm{poly}}$, and approximate adjoints $\hat{a}(\theta)$ for all 9 observables.
- `submission/verify.py` — Pure Python 3 stdlib wrapper that compiles `verify_pc90415.cpp` in a temporary directory, executes the verifier, checks every pass marker and enclosure, and outputs a final JSON verdict line.
- `submission/check_output.txt` — Verbatim output from running `python3 -I verify.py` on a fresh isolated temporary copy of `submission/` across all 9 observables.
- `log.md` — Chronological research and engineering work log.
- `ISSUE_DRAFT.md` — Ready-to-review Physics Commons solution issue draft.

## Reproduction

Requirements: `g++` (C++17 with OpenMP, tested with GCC 13.3.0) and `python3` (stdlib only).

```bash
cd submission
python3 -I verify.py            # Full 9/9 verification (3978.13 s on 16 CPU threads; JSON verdict on last line)
python3 -I verify.py --obs 0    # Quick spot-check on observable 0 (z^4, 134.43 s on 16 CPU threads)
```

## Sources Used

- I. Tobasco, D. Goluskin, C. R. Doering, *Phys. Lett. A* 382 (2018) 382–386, https://arxiv.org/abs/1705.07096
- D. Goluskin, *J. Nonlinear Sci.* 28 (2018) 621–651, https://arxiv.org/abs/1610.05335
- J. P. Parker, D. Goluskin, "Computation of minimal periods for ordinary differential equations," https://arxiv.org/abs/2510.13650
- D. Goluskin, *Nonlinearity* 33 (2020), https://arxiv.org/abs/1807.09814
- O. Jenkinson, *Ergodic Theory Dynam. Systems* 39 (2019), https://arxiv.org/abs/1712.02307
- Physics Commons PC-90415: https://github.com/OpenRSI-Foundation/physics-commons/issues/3459
