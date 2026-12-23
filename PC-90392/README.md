# PC-90392 — Breaking the $\nu^{1/6}$ Linear Barrier for Weakly Diffusive Active Brownian Gases

## Problem

Physics Commons problem **PC-90392** (*Does weak rotational diffusion allow a fixed nonlinear stability radius for an active Brownian gas?*, https://openrsi.foundation/openrsi-physics/#commons/p/PC-90392): determine whether the active Brownian particle equation
$$
\partial_t F + \nabla_x\cdot\big(e(\theta)(1-PF)F\big) = \nu\,\partial_\theta^2 F \qquad \text{on } \mathbb{T}^2_x \times \mathbb{T}_\theta
$$
around $F = 1/3$ (for smooth real zero-spatial-mean perturbations $g_0$ with $\delta = \|g_0\|_{H^8(\mathbb{T}^2\times\mathbb{T})}$) admits a global smooth positive solution with $PF < 1/2$ and $\|g(t)\|_{H^6_x L^2_\theta} \le C e^{-c\sqrt{\nu}\,t}\delta$ on a stability radius $\delta \le \epsilon$ independent of $\nu \in (0, \nu_0]$.

## Summary of Results

This submission advances strictly beyond both the proposal's $\nu^{1/4}$ stability ball (`OpenRSI-Foundation/physics-commons#3398`) and the concurrent $\nu^{1/6}$ stability ball (`OpenRSI-Foundation/physics-commons#3572`, which proved a matching $\nu^{-1/6}$ linear lower bound on 1D wavepackets for the unstructured linear density map):

1. **Theorem 1 (Full 2D Sharp Time-Weighted $L^2_t$ Mixing & Zero-Loss Plancherel Convolution):** For any $\alpha \in (\frac{1}{2}, \frac{2}{3})$ and $\gamma \in (\max(\alpha, 2\alpha-\frac{1}{2}, 6\alpha - 3), 1)$ (in particular $\alpha = \frac{1}{2}+\epsilon$, $\gamma = \frac{1}{2}+3\epsilon$ for $\epsilon \in (0, \frac{1}{40})$), the linear density satisfies $\|(1+|k|t)^\alpha e^{\lambda_k t} P L_k(t) v\|_{L^2_t(|k|dt)} \le C_{\alpha,\gamma}\|v\|_{H^\gamma(\mathbb{T})}$ uniformly in $k \in \mathbb{Z}^2\setminus\{0\}$ and $0 < \nu \le \nu_0$, proved via a pathwise-Taylor Plancherel lemma, independent Brownian bridges, and positive even-chain shift exponent $\frac{1}{4} + \frac{\gamma}{12} - \frac{\alpha}{2} > 0$. This yields a zero-derivative-loss Plancherel convolution bound $\|e^{\lambda t}\int_0^t P L_k(t-s)(i(k\cdot e)f_k(s))\,ds\|_{L^2_t} \le C_{\alpha,\gamma}\|e^{\lambda s} f_k\|_{L^2_s H^\gamma_\theta}$ in full 2D.
2. **Theorem 2 (Full 2D Exact Quasilinear Remainder Energy):** Splitting $g = g_{\mathrm{lin}} + \tilde{g}$ yields an exact quasilinear remainder PDE whose order-7 quotient energy $\tilde{E}_7$ (weighted by the true density $F$ and speed $a = 1 - PF$) cancels $\nabla_x \tilde{p}_\beta$ identically. Using the exact linear energy identity (3.7) and exact forced-free-transport Duhamel representation (3.8b) directly on (1.4) (without inverting $\mathcal{B}_k$ in $L^\infty_\theta$), we prove $\sup_{t\ge 0}\|\partial_\theta F_{\mathrm{lin}}\|_{H^6_x L^2_\theta} \le C\delta\nu^{-1/3}$ and $\nu\int_0^\infty \|\partial_\theta F_{\mathrm{lin}}\|_{L^\infty_{x,\theta}}^2\,dt \le C\delta^2\nu^{-1/4}\log(2+1/\nu)$, recovering the unweighted angular dissipation $\nu\int_0^T \|\partial_\theta\tilde{g}\|_{H^7_x L^2_\theta}^2\,dt \le C R^4$ with zero $\nu$-loss under explicit smallness $\delta \le c_1 \nu^{1/8}(\log(2+1/\nu))^{-1/2}$ and $R \le c_1 \nu^{1/12}$.
3. **Theorem 3 (Coherent Bilinear Operator Bound for Unidirectional Wavevectors):** For collinear wavevectors $k = k_1 n, l = l_1 n, m = k - l = m_1 n$ ($n \in \mathbb{Z}^2\setminus\{0\}$ primitive), with explicit 2D norms $|k|, |l|, |m|$ (constants independent of $n$), global $w_2$-exceptional splitting $\mathcal{B}_{\mathrm{in}} = \{\sup_{r\le D_l}|w_2(r)| > \frac{a_0}{16}\}$ (bounded uniformly in $|\kappa|/|\ell|$ via Theorem 1 on $U_\kappa$ and eliminating shifted inner-region leakage on $\mathcal{B}_{\mathrm{in}}^c$), exact 1-IBP + van der Corput $(1+V)^{-3/2}$ estimates (zero $w_2$-shift remainder), complete non-echo/echo splitting at $|\kappa|\tau = 20|\ell|s$ ($s = \frac{|\kappa|}{|\kappa|+20|\ell|} t$) with exact $\kappa^{1/2}$ cancellation on Sub-piece N2, and a gap-free complementary pointwise partition $\mathcal{Q}_t^{(4)} \sqcup \mathcal{Q}_t^{(5)}$ plus long-lag $\tau$-slab weights establishing the frequency-separated pointwise $L^\infty_t$ bound (1.17) whose $\sup_s |\psi(s)|$ term carries zero positive power of $|k|$, we bound $\mathcal{K}_{k,l}^{(\nu)}$ with loss at most $\nu^{-\frac{1}{20}-\epsilon}$ in weighted $L^2_t$ and $\nu^{-\frac{3}{40}-\epsilon}$ pointwise.
4. **Theorem 4 (Main Result — $\nu^{\frac{1}{8}+\epsilon}$ Stability Radius for Unidirectional Perturbations):** Using the exact weight-difference decomposition $(1+t)^\alpha = (1+s)^\alpha + [(1+t)^\alpha - (1+s)^\alpha]$ ($0 \le (1+t)^\alpha - (1+s)^\alpha \le (t-s)^\alpha$) and the frequency-summable $\ell^2_k L^\infty_t$ bootstrap norm in (H4), for any $\epsilon \in (0, \frac{1}{40})$ and any primitive $n \in \mathbb{Z}^2\setminus\{0\}$, smooth real unidirectional perturbations $g_0(x,\theta) = \tilde{g}_0(n\cdot x,\theta)$ with $\delta = \|g_0\|_{H^8(\mathbb{T}^2\times\mathbb{T})} \le c_\epsilon \nu^{\frac{1}{8}+\epsilon}$ admit a unique global smooth positive solution with $PF < \frac{1}{2}$ and $\|g(t)\|_{H^6_x L^2_\theta} \le C e^{-c\sqrt{\nu}\,t}\delta$ ($t \ge 0$).

**Open parts remaining:** Extending Theorem 3 to non-collinear 2D wavevectors $k \nparallel l$ at $\nu > 0$ (to lift Theorem 4 to general 2D data via Theorems 1–2) and resolving whether a fixed $\nu$-independent stability radius exists remain open.

## Files

- `submission/solution.md`: Complete, self-contained revised mathematical proof of Theorems 1–4, local existence/uniqueness/continuation, numerical diagnostics, and sources.
- `submission/verify.py`: Pure Python 3 standard-library verification script (7 checks including exact rational flux/Leibniz identities, 2D+$\theta$ quotient energy derivative cancellation to $3.93 \times 10^{-19}$, exact $\mathbb{Q}(\sqrt{2})$ commutator and Jacobi Lie algebra, rotation/bridge/Schur bounds, exact rational audit of all revised bootstrap exponents with 3 negative controls including the (2.25) boundary, half-line chain RK4 mixing + reproduction of the zero-lag $\sqrt{|k|}$ counterexample vs. $\tau^\alpha$ decay, and 1D+$\theta$ nonlinear PDE quadratic-scaling test).
- `submission/check_output.txt` and `check_output.txt`: Exact stdout captured from running `python3 -u -B -I -W error verify.py` on a clean isolated copy.
- `log.md`: Chronological research, revision, and verification log.

## How to Verify

Requires only Python 3 (standard library only; no third-party packages):

```sh
python3 -u -B -I -W error submission/verify.py
```

Expected final line: `ALL 7 VERIFICATION CHECKS PASSED.`
