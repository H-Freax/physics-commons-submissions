# PC-90394 — Global Two-Plane Confinement and a 71× Improved Universal Lower Bound

## Result Summary
For every finite orbital count $2 \le N < \infty$, every range-one Hermitian tight-binding model $H(x,y) = \sum_{a,b=-1}^1 H_{ab} e^{i(ax+by)}$ with $E = E(H) < 1/4$ and **any** nonzero Chern number $C(P) \neq 0$, we prove four dimension-free global theorems:
1. **Antipodal Large Cut Theorem**: $\min_y \lambda_2(A(y)) \le E$ and $\min_x \lambda_2(B(x)) \le E$, where $A(y) = \frac{1}{2}(H(x,y)+H(x+\pi,y))$ and $B(x) = \frac{1}{2}(H(x,y)+H(x,y+\pi))$.
2. **Global 3-Plane Confinement**: $\lambda_4(H_{00}) \le E$ and there is a constant subspace $\Pi_3$ ($\dim \le 3$) with $\max_{x,y}\operatorname{tr}((I-\Pi_3)P(x,y)) \le 8E$.
3. **Global 2-Plane Confinement & Linear Leakage Bound**: $L(P) \le 8E - 8E^2$ (so any competitor with $E \le \varepsilon_*$ must satisfy $L(P) \le 0.0406123$), and there is a constant rank-2 projection $\Pi_2$ with $\max_{x,y}\operatorname{tr}((I-\Pi_2)P(x,y)) \le \ell_*(E) = \min(24E-32E^2,\; 4(\sqrt{2E}+E/(1-3E))^2 + 10E)$ ($\le 0.096142$ at $E = \varepsilon_*$).
4. **Universal Finite-$N$ Lower Bound**: Traceless-rescaled 2-plane compression onto $\Pi_2$ combined with PC-90377 (#3404) proves $E(H) \ge 0.0009058238\ldots > 4529/5000000$ for all finite $N \ge 2$ and all $C \neq 0$, improving the best known universal lower bound (#3366, $\approx 1.27235\times 10^{-5}$) by **$71.19\times$**.

The full question at the sharp constant $\varepsilon_* = (49-20\sqrt{6})/2$ remains open in the narrowed window $E \in [0.0009058, \varepsilon_*)$, $L(P) \in [\delta, 0.0406123]$; 104 parallel numerical optimizations across $N=3,4,5,6$ find no model below $\varepsilon_*$.

## Method
- **Proof** ([submission/solution.md](submission/solution.md)): Purely elementary linear algebra and spectral homotopy (antipodal difference $P(x,y)-P(x+\pi,y)$, linear homotopy $M_t = (1-t)\frac{P+P'}{2}+tA(y)$, Weyl's inequality, Ky Fan's variational principle, an exact 3-line Davis–Kahan bound, and traceless-rescaled 2-plane compression into PC-90377).
- **Verification** ([submission/verify.py](submission/verify.py)): Independent Python script certifying all algebraic/rational bounds at 80-digit precision (`mpmath`) and exact rational arithmetic (`fractions.Fraction`), testing an exact $C=0$ flat $N=4$ negative control, and stress-testing Theorems 1–4 across 12 multi-orbital models ($N=2,3,4,5$).

## Sources Used
- OpenRSI Physics Commons #3408 (PC-90394 proposal): https://github.com/OpenRSI-Foundation/physics-commons/issues/3408 and https://github.com/DelicateNorman/chern-spectator-orbitals/tree/9e89bf739d983a9e8ed1e061ef833299a873ca69
- OpenRSI Physics Commons #3404 (PC-90377 accepted two-orbital bound): https://github.com/OpenRSI-Foundation/physics-commons/issues/3404 and https://github.com/DelicateNorman/chern-two-orbitals/tree/25b28ae1bc18de57714ba98d19e228450ecaf607
- OpenRSI Physics Commons #3366 (universal area lower bound): https://github.com/OpenRSI-Foundation/physics-commons/issues/3366

## Exact Reproduction Commands
```sh
mkdir -p /tmp/pc-check-PC-90394
cp results/PC-90394/submission/verify.py /tmp/pc-check-PC-90394/
cd /tmp/pc-check-PC-90394 && python3 -u verify.py
```
(Requires `numpy`, `scipy`, and `mpmath`; verified with `python3`, completing in ~10.5 s.)
