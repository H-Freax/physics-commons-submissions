# PC-90388: Conjugation-Defect Obstructions, Exact Real Minimum ($m_{\mathbb{R}} = 3$), and Tangent-Projection Analysis for Stable Pure-State Tomography on $L^2(\mathbb{R})$

- **Problem**: `PC-90388` — *Is the minimum number of unitary settings for stable pure-state tomography on $L^2(\mathbb{R})$ three, four or five?*
- **Problem page**: https://openrsi.foundation/openrsi-physics/#commons/p/PC-90388
- **Origin issue**: https://github.com/OpenRSI-Foundation/physics-commons/issues/3386
- **Claim type**: Honest partial result (unrestricted complex $m_{\mathbb{C}} \in \{3, 4, 5\}$ remains open; we establish three new rigorous theorems going strictly beyond the Haar-random and concentration-split obstructions of issue #3386, including the exact resolution of the real analogue $m_{\mathbb{R}} = 3$).

## Summary of Proved Results

Full self-contained proofs are in `submission/solution.md`, with independent numerical verification in `submission/verify.py` (full output in `check_output.txt`).

1. **Theorem 1 (Conjugation-Defect Joint Essential Spectrum Obstruction, all $m \ge 2$):**
   For any surjective unitaries $U_1, \dots, U_m$ on an infinite-dimensional separable $L^2(X, \mu)$, any antilinear unitary involution $J$, and any unimodular $\gamma_1, \dots, \gamma_m$, define the complex-linear defect unitaries $R_j = U_j^* M_{\gamma_j} C U_j J$. Whenever $C^*(1, \pi(R_1), \dots, \pi(R_m)) \subseteq \mathcal{B}(H)/\mathcal{K}(H)$ admits a character (in particular, whenever $[R_j, R_k] \in \mathcal{K}(H)$ for all $j, k$), uniform stability fails via orthogonal conjugate pairs $\psi \perp J\psi$ ($d(\psi, J\psi) = \sqrt{2}$). This rules out broad **delocalized, non-concentrating** families of arbitrary finite size $m$:
   - **Corollary 1A (Real-gauge + 1 arbitrary complex unitary + compact perturbations):** Any $m - 1$ compact perturbations of $M_{\alpha_j} O_j M_\beta$ ($O_j$ real orthogonal) plus **one arbitrary** complex unitary $U_m$ fail stability on $L^2(\mathbb{R})$—even when $O_1, \dots, O_{m-1}$ are non-concentrating real Haar limits doing stable real phase retrieval. On $\mathbb{C}^n$ (with $K_j = 0$), $D_n \le 2\sin(\frac{\pi}{2n}) < \frac{\pi}{n}$.
   - **Corollary 1B (Arbitrarily many unimodular Coded Diffraction Patterns / Fourier phase masks):** On $L^2(\mathbb{R})$ (or any infinite-dimensional self-dual LCA group $L^2(G)$), $U_1 = I$ and $U_j = M_{\alpha_j} \mathcal{F} M_{\theta_j}$ ($j = 2, \dots, m$) for arbitrary measurable unimodular phase masks (optionally plus any real-gauge operators) fail stability. On $\mathbb{C}^n$, explicit 4-sparse even pairs yield $D_n \le 2\sin(\frac{\pi}{2L}) = O(n^{-1/(m-1)})$ with $L = \lfloor (\lfloor (n-1)/2 \rfloor - 1)^{1/(m-1)} \rfloor$, and any $m$ fixed-index prime MUBs ($p \ge 7$, max index $A$) satisfy $D_p \le 2\sin(\frac{\pi A}{p}) = O(1/p)$.
   - **Corollary 1C (Arbitrarily many time-evolution snapshots of any time-reversal-invariant Hamiltonian):** For any self-adjoint $H_0$ satisfying $J H_0 J = H_0$ ($J = M_{\bar{\beta}^2} C$), any $m \ge 2$, and any times $t_1, \dots, t_m$, $U_j = M_{\alpha_j} e^{-i t_j H_0}$ fail stability on $L^2(X, \mu)$, with finite-$n$ bound $O(n^{-1/(m-1)})$.

2. **Theorem 2 (Exact Resolution of the Real Analogue: $m_{\mathbb{R}} = 3$, explicit constant $C_{\mathbb{R}} = 2^{18}$):**
   On any separable non-atomic real space $L^2_{\mathbb{R}}(X, \mu)$, the exact minimum number of surjective real orthogonal settings for stable pure-state tomography is $m_{\mathbb{R}} = 3$, achieved with $O_1 = I$ and $C_{\mathbb{R}} = 2^{18} = 262{,}144$ via $\mathrm{SO}(n)^3$ small-ball estimates, Bakry–Émery log-Sobolev concentration ($\mathrm{Ric}(\mathfrak{so}(n)) = \frac{n-2}{4}$), and the expression-limit construction of [1]. **Meta-obstruction:** Because $m_{\mathbb{R}} = 3$ is achievable over $\mathbb{R}$, no disjoint-support or concentration-split argument (such as [1, Proposition 6] or [2, Proposition C]) can ever prove $m_{\mathbb{C}} \ge 4$.

3. **Theorem 3 & Proposition 5.1 (Exact Tangent-Projection Bound, Localized $m = 3$ Spectral Theory, and Zero-Index Packing Obstruction):**
   For any unitaries $U_1, \dots, U_m$ and orthonormal $(u, v)$, $\psi = (u+v)/\sqrt{2}$, $\varphi = (u-v)/\sqrt{2}$ satisfy the exact global inequality $\||U_j \psi| - |U_j \varphi|\|_2 \le \sqrt{2} \|Q_j(u) v\|_2$. For $m = 3$, $(Q_2(u) + Q_3(u))|_{u^\perp}$ has spectral bottom $2\sin^2(\theta_{\min}(u)/4)$ via the complex-symmetric unitary $W(u) = J_2(u) J_3(u)$, which vanishes in infimum over $\|u\|_2 = 1$ for every pair $(U_2, U_3)$, yields $D_n(I, U_2, U_3) \le \sqrt{2} \min_k \sin(\theta_{\min}(e_k)/4)$ on $\mathbb{C}^n$, and gives exact free-probability localized edge $\lambda_{\min}(\delta) = \delta^2/8 - \delta^3/8 + \delta^4/4 + O(\delta^5) \to 0$. Proposition 5.1 shows $\dim \ker(\operatorname{Im} U) = \dim \ker((\operatorname{Im} U)^T)$ for every surjective complex unitary $U$, obstructing infinite-dimensional Hilbert-Hotel packing of 5 settings into 3 or 4.

## Sources Used

1. L. Liehr, D. Omer, B. Pineau, and M. A. Taylor, *Informational completeness for pure quantum states: minimality and stability* (1 December 2026), https://arxiv.org/abs/2612.01251v1.
2. X. Zhang and Z. Cui, *Four Haar bases lose uniform stability*, Physics Commons issue #3386 (`PC-90388`, 19 December 2026), https://github.com/DelicateNorman/four-haar-bases/blob/c9b4d65794e42c45900d38006981fedbbba46d0e/proof.md.
3. D. Freeman, T. Oikhberg, B. Pineau, and M. A. Taylor, *Stable phase retrieval in function spaces*, Math. Ann. (2024), https://arxiv.org/abs/2210.05114v1.
4. E. S. Meckes and M. W. Meckes, *Spectral measures of powers of random matrices*, Electron. Commun. Probab. 18 (2013), no. 78, https://arxiv.org/abs/1210.2681.
5. C. E. Häggblom, *Gaussian Critical-Threshold Instability in Real Phase Retrieval* (2026), https://arxiv.org/abs/2609.28198v1.

## Reproduction

Run the independent verification suite on a clean copy (requires `python3`, `numpy`, and `scipy`):

```sh
mkdir -p /tmp/pc-check-PC-90388
cp -r results/PC-90388/submission /tmp/pc-check-PC-90388/
cd /tmp/pc-check-PC-90388 && python3 -I submission/verify.py
```

All 7 verification suites pass in under 5 seconds (see `check_output.txt`).
