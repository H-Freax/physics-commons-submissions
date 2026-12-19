# PC-90392 — Breaking the $\nu^{1/6}$ Linear Barrier for Weakly Diffusive Active Brownian Gases

## Problem

Physics Commons problem **PC-90392** (*Does weak rotational diffusion allow a fixed nonlinear stability radius for an active Brownian gas?*, https://openrsi.foundation/openrsi-physics/#commons/p/PC-90392): determine whether the active Brownian particle equation
$$
\partial_t F + \nabla_x\cdot\big(e(\theta)(1-PF)F\big) = \nu\,\partial_\theta^2 F \qquad \text{on } \mathbb{T}^2_x \times \mathbb{T}_\theta
$$
around $F = 1/3$ (for smooth real zero-spatial-mean perturbations $g_0$ with $\delta = \|g_0\|_{H^8(\mathbb{T}^2\times\mathbb{T})}$) admits a global smooth positive solution with $PF < 1/2$ and $\|g(t)\|_{H^6_x L^2_\theta} \le C e^{-c\sqrt{\nu}\,t}\delta$ on a stability radius $\delta \le \epsilon$ independent of $\nu \in (0, \nu_0]$.

## Summary of Results

This submission advances strictly beyond both the proposal's $\nu^{1/4}$ stability ball (`OpenRSI-Foundation/physics-commons#3398`) and the concurrent $\nu^{1/6}$ stability ball (`OpenRSI-Foundation/physics-commons#3572`, which proved a matching $\nu^{-1/6}$ linear lower bound on 1D wavepackets for the unstructured linear density map):

1. **Theorem 1 (Full 2D Sharp Time-Weighted $L^2_t$ Mixing & Zero-Loss Plancherel Convolution):** For any $\alpha \in (\frac{1}{2}, \frac{3}{4})$ and $\gamma \in (\max(\alpha, 2\alpha-\frac{1}{2}), 1)$ (in particular $\alpha = \frac{1}{2}+\epsilon$, $\gamma = \frac{1}{2}+3\epsilon$), the linear density satisfies $\|(1+|k|t)^\alpha e^{\lambda_k t} P L_k(t) v\|_{L^2_t(|k|dt)} \le C_{\alpha,\gamma}\|v\|_{H^\gamma(\mathbb{T})}$ uniformly in $k \in \mathbb{Z}^2\setminus\{0\}$ and $0 < \nu \le \nu_0$, proved via a pathwise-Taylor Plancherel lemma and independent Brownian bridges. This yields a zero-derivative-loss Plancherel convolution bound $\|e^{\lambda t}\int_0^t P L_k(t-s)(i(k\cdot e)f_k(s))\,ds\|_{L^2_t} \le C_{\alpha,\gamma}\|e^{\lambda s} f_k\|_{L^2_s H^\gamma_\theta}$ in full 2D.
2. **Theorem 2 (Full 2D Exact Quasilinear Remainder Energy):** Splitting $g = g_{\mathrm{lin}} + \tilde{g}$ yields an exact quasilinear remainder PDE whose order-7 quotient energy $\tilde{E}_7$ (weighted by the true density $F$ and speed $a = 1 - PF$) cancels $\nabla_x \tilde{p}_\beta$ identically and closes with **zero $\nu$-loss** ($\sup_t \|\tilde{g}\|_{H^7_x L^2_\theta} + (\nu\int \|\partial_\theta\tilde{g}\|_{H^7_x L^2_\theta}^2\,dt)^{1/2} \lesssim R^2$ for $\delta \ll \nu^{1/12}$), showing that the unstructured remainder $\tilde{g}$ only enforces $R \ll \nu^{\frac{1}{8}+\epsilon}$.
3. **Theorem 3 (Coherent Bilinear Operator Bound for Unidirectional Wavevectors):** For collinear wavevectors $k = k_1 n, l = l_1 n$ ($n \in \mathbb{Z}^2\setminus\{0\}$ primitive), all Hilbert transforms cancel in the single rotated frame aligned with $n$, and the exact 2D rotation phase identity $e(\theta+w) = R(w)e(\theta)$ bounds the coherent bilinear operator $\mathcal{K}_{k,l}^{(\nu)}$ with loss at most $\nu^{-\frac{1}{20}-\epsilon}$ in the echo regime ($k_1 l_1 < 0$) and $\nu^{-\frac{\epsilon}{2}}$ in the non-echo regime ($k_1 l_1 > 0$).
4. **Theorem 4 (Main Result — $\nu^{\frac{1}{8}+\epsilon}$ Stability Radius for Unidirectional Perturbations):** For any $\epsilon \in (0, \frac{1}{40})$ and any primitive $n \in \mathbb{Z}^2\setminus\{0\}$, smooth real unidirectional perturbations $g_0(x,\theta) = \tilde{g}_0(n\cdot x,\theta)$ with $\delta = \|g_0\|_{H^8(\mathbb{T}^2\times\mathbb{T})} \le c_\epsilon \nu^{\frac{1}{8}+\epsilon}$ admit a unique global smooth positive solution with $PF < \frac{1}{2}$ and $\|g(t)\|_{H^6_x L^2_\theta} \le C e^{-c\sqrt{\nu}\,t}\delta$ ($t \ge 0$), breaking the $\nu^{1/6}$ barrier on the invariant unidirectional subspace that achieves the sharp linear lower bound in `#3572` Section 7.

**Open parts remaining:** Extending Theorem 3 to non-collinear 2D wavevectors $k \nparallel l$ at $\nu > 0$ (to lift Theorem 4 to general 2D data via Theorems 1–2) and resolving whether a fixed $\nu$-independent stability radius exists remain open.

## Files

- `submission/solution.md`: Complete, self-contained mathematical proof of Theorems 1–4, local existence/uniqueness/continuation, numerical diagnostics, and sources.
- `submission/verify.py`: Pure Python 3 standard-library verification script (7 checks covering exact rational flux/Leibniz identities, 2D+$\theta$ quotient energy derivative cancellation to $3.93 \times 10^{-19}$, exact $\mathbb{Q}(\sqrt{2})$ commutator and Jacobi Lie algebra, rotation/bridge/Schur bounds, exact rational arithmetic audit of all bootstrap exponents with negative controls, half-line chain RK4 mixing, and 1D+$\theta$ nonlinear PDE quadratic-scaling test).
- `check_output.txt`: Exact stdout captured from running `verify.py` on an isolated copy.
- `log.md`: Chronological research, computational exploration, and verification log.
- `ISSUE_DRAFT.md`: Draft Physics Commons submission issue formatted per `.github/ISSUE_TEMPLATE/submit-solution.yml` (pending owner review).

## How to Verify

Requires only Python 3 (standard library only; no third-party packages):

```sh
python3 -B -IS -W error submission/verify.py
```

Expected final line: `ALL 7 VERIFICATION CHECKS PASSED.`
