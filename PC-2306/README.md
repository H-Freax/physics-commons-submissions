# Physics Commons PC-2306 — Local Zero-Entropy Rigidity & Interval-Certified Non-Perturbative Horseshoes

This directory contains a complete partial-result submission package for **Physics Commons Problem PC-2306 (PC-002306)**: *Zero topological entropy rigidity for smooth convex planar billiards* (`https://openrsi.foundation/openrsi-physics/#commons/p/PC-2306`).

## Summary of Results

Moving strictly beyond the non-constructive open-dense positive-entropy theorems of Bessa–Del Magno–Lopes Dias–Gaivão–Torres (*Adv. Math.* 2024; `arXiv:2201.01362`) and Baldomá–Florio–Leguil–M.-Seara (`arXiv:2605.19897`), and addressing the constructive obstruction highlighted by Weinreich (`arXiv:2406.16172`), we prove:

1. **Exact Polynomial Melnikov Kernel & 4-Sector Single-Pole Formula (Theorem 1):** For every non-circular ellipse $E_e$ ($0 < e < 1$) and every real polynomial perturbation $P(x, y) \in \mathbb{R}[x, y]$ of arbitrary degree $d \ge 3$ (no symmetry assumptions), the discrete Melnikov function decouples into four orthogonal parity sectors, exhibits exact residue cancellation at the two focal poles $z_\pm = \pm h + i\frac{\pi}{2}$ (derived directly from the exponentially decaying derivative $g_+'(z)$), and reduces to a single residue at $z_0 = i\frac{\pi}{2}$. Consequently, $\ker(\mathcal{M}_{E_e}) \cap \mathbb{R}[x, y] = \langle x^2/a^2 + y^2/b^2 - 1 \rangle + \mathbb{R}[x, y]_{\le 2}$ (precisely the $5$-dimensional ellipse tangent space), with an explicit finite-frequency witness $m \le d_* - 2$.
2. **Symmetry-Free Jacobi Elliptic Closed Forms & Universal Simple Zeros (Theorem 2):** Extending the established symmetric quartic $\operatorname{dn}^2$ Melnikov potential and transverse splitting of **Delshams, Fedorov, and Ramírez-Ros** (*Nonlinearity* **14**, 2001, §4.6, Eqs. (4.8)–(4.10) & Theorem 4.4) to all four cubic/quartic modes ($\cos 3\varphi, \sin 3\varphi, \cos 4\varphi, \sin 4\varphi$) without symmetry assumptions, guaranteeing at least one strictly simple zero (hence transverse heteroclinic intersections and classical Birkhoff–Smale hyperbolic horseshoes) for every arbitrary mixed non-elliptic degree-$\le 4$ deformation.
3. **Unconditional Local Zero-Entropy Rigidity for Regular Quadratic-Base Real-Analytic Algebraic Curve Families (Theorem 3):** Every real-analytic $1$-parameter family of algebraic curves of bounded degree admitting a regular quadratic defining polynomial at $\varepsilon = 0$ ($F_0 = x^2/a^2 + y^2/b^2 - 1$ up to scalar and Euclidean isometry, with no extraneous nonconstant factor) and satisfying $h_{\mathrm{top}}(T_{\varepsilon_n}) = 0$ along a sequence $\varepsilon_n \to 0$ ($\varepsilon_n \neq 0$) must consist solely of ellipses on a **sufficiently small neighborhood $|\varepsilon| < \delta_0$ of zero** (proved via Theorem 1, Euclidean similarity + two-parameter Euclidean billiard splitting against the moving exact ellipse, and the Burns–Weiss 1995 topological-crossing theorem, with no symmetry or simplicity-of-zero assumptions).
4. **Parallel Offsets of Ellipses (Proposition 4):** An exact branch-cut integral across $[-h + i\frac{\pi}{2}, h + i\frac{\pi}{2}]$ proves $\operatorname{Im}\widehat{M}_2 > 0$ strictly for every $e \in (0, 1)$, forcing $h_{\mathrm{top}}(T_\varepsilon) > 0$ for all sufficiently small $|\varepsilon| > 0$.
5. **Non-Perturbative Outward-Rounded Interval-Certified Horseshoes (Theorems 4 & 5):** Specializing the established weighted-covering topological entropy lower bound of **Bánhelyi, Csendes, and Garay** (2006, *ESI Preprint 1883*, Theorem 2; building on Galias–Zgliczyński 2001) to simple directed graphs with fixed outgoing bounce durations $m_i$ per vertex (Poincaré–Miranda + prefix-free common-bounce-time separation) and using $25$-digit outward-rounded `mpmath.iv` interval arithmetic with step-by-step Mean-Value Centered Form propagation, locked common angular lifts, explicit nonempty target-coordinate intersection checks, and exact `mpmath.iv`-shifted $2\pi/3$ rotated h-sets, we establish particular certified bounds on three table classes:
   - **Quartic oval family** $\Omega_{\mathrm{Q}}(\varepsilon): \frac{x^2}{4} + y^2 + \varepsilon y^4 \le 1$: $h_{\mathrm{top}}(T) \ge 0.212289$ simultaneously for **every** $\varepsilon \in [0.90, 1.10]$ (20 contiguous interval chunks) and at discrete milestones $\varepsilon \in \{0.10, 0.25, 0.50, 1.00, 2.00, 5.00\}$.
   - **Zero-symmetry cubic-quartic oval** $\Omega_{\mathrm{A}}: \frac{x^2}{4} + y^2 + 0.02 x^3 + 0.02 x^2 y + 0.002 x^4 + 0.8 y^4 \le 1$: $h_{\mathrm{top}}(T) \ge 0.212289$.
   - **Perturbed-circle trigonometric oval (no elliptic base)** $\Omega_{\mathrm{T}}: r(\theta) = 1 + 0.085\cos(3\theta)$: $h_{\mathrm{top}}(T) \ge 0.113736$ (via 24 pairwise disjoint exact `mpmath.iv`-rotated h-sets).
   - **Negative control (unperturbed ellipse $\varepsilon = 0$):** Exact degree-$\le 2$ Melnikov vanishing ($< 10^{-40}$) and collinear separatrix tangent frames ($|\det[v_u, v_s]| < 10^{-25}$), rejecting integrable ellipses.

## File Inventory

| File | Description |
| :--- | :--- |
| `README.md` | Overview, summary of proved theorems and certified bounds, and reproduction instructions |
| `log.md` | Timestamped research, derivation, debugging, and verification log |
| `submission/solution.md` | Self-contained mathematical proof manuscript (Theorems 1–5 and Proposition 4) |
| `submission/verify.py` | Standalone independent verifier (`mpmath`, `numpy`, `scipy`) with outward-rounded `mpmath.iv` certification and negative controls |
| `submission/check_output.txt` & `check_output.txt` | Verbatim stdout from running `python3 -B -I -W error verify.py` on a fresh isolated copy, ending with `VERDICT_JSON` |

## Reproduction Instructions

Requires Python 3 with `numpy`, `scipy`, and `mpmath` (`>= 1.3`). To reproduce the fresh-copy isolated verification:

```bash
python3 -B -I -W error submission/verify.py
```

The verifier exits with code `0` with 0 warnings and prints `VERDICT_JSON: {... "verdict": "PASS"}` after passing all 8 checks.
