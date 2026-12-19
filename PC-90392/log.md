# Work Log — PC-90392

## 1. Literature Inspection & Problem Setup

- Opened and read `OpenRSI-Foundation/physics-commons#3398` (X. Zhang & Z. Cui proposal and pinned `proof.md`, proving a $\nu^{1/4}$ stability ball in full 2D).
- Opened and read `OpenRSI-Foundation/physics-commons#3572` (H.-M. Yu & Q. Qian concurrent partial result, proving a $\nu^{1/6}$ stability ball and $H^7_x L^2_\theta$ exponential decay in full 2D, plus Section 7 establishing a matching $\nu^{-1/6}$ lower bound for the unstructured linear $L^1_t$ density map on 1D wavepackets).
- Downloaded and read the source LaTeX of `arXiv:2512.17649v1` (Coti Zelati, Ertzbischoff, Gérard-Varet, *Stability analysis for active Brownian particle models*) and `arXiv:2404.01906v3` (Coti Zelati, Dietert, Gérard-Varet, *Nonlinear stability for active suspensions*).

## 2. Exploratory Numerical & Analytical Investigation

- **Disproof vs. Proof screening:** Built 1D+$\theta$ nonlinear spectral PDE simulations for $\nu \in \{10^{-2}, 10^{-3}, 10^{-4}, 0\}$ up to $T = 80$ across five smooth initial-data families (`cos_x`, `mixed`, `odd_plus_even`, `odd_plus_highk`, `echo_cascade`). Every run showed uniform-in-$\nu$ boundedness of $X_6, X_8, \int Y_6\,dt, \int Y_8\,dt$ and clean $e^{-c\sqrt{\nu}t}$ decay with no finite-time breakdown or echo blowup, steering the investigation toward proving a sharper stability radius beyond $\nu^{1/6}$.
- **Sharp linear density mixing (Theorem 1):** Numerical decay experiments showed $r_{\mathrm{lin}}(t) \sim (1+|k|t)^{-3/2}$ uniformly in $\nu \in [0, 10^{-2}]$. Exact SVD computations of the discrete linear map $H^\gamma(\mathbb{T}) \to L^2((1+z)^{2\alpha} e^{2\sigma z/D}\,dz)$ for $\eta \in [10^{-4}, 10^{-2}]$ confirmed uniform boundedness in the sharp admissibility region $\alpha \in (\frac{1}{2}, \frac{3}{4})$, $\gamma > \max(\alpha, 2\alpha - \frac{1}{2})$ (operator norm $2.56 \to 2.39$ at $(\alpha,\gamma) = (0.55, 0.65)$; $2.65 \to 2.46$ at $(0.60, 0.75)$). Caught and corrected an initial overly optimistic $z L^2_z$ estimate from $H^1$ via the coherent $\phi=0$ wavepacket test, then closed the continuum proof rigorously using pathwise Taylor expansion + 1D Plancherel on $[0, T_a]$ and independent Brownian bridges on $[T_a, D]$ (avoiding any differentiation of Brownian paths in time).
- **Exact quasilinear remainder energy (Theorem 2):** Derived the exact flux decomposition $\frac{2}{3}\tilde{g} - \frac{1}{3}\tilde{r} - gr = a\tilde{g} - F_{\mathrm{lin}}\tilde{r} - g_{\mathrm{lin}}r_{\mathrm{lin}}$ for $\tilde{g} = g - g_{\mathrm{lin}}$. During the order-7 Leibniz expansion, caught that combining $-(\partial_x^\beta r)\tilde{g} - F_{\mathrm{lin}}\tilde{p}_\beta = -(\partial_x^\beta r_{\mathrm{lin}})\tilde{g} - F\tilde{p}_\beta$ restores the **exact** full-nonlinear weight $F$ (eliminating any $F$ vs. $F_{\mathrm{lin}}$ mismatch!). Resolved unweighted angular gradient recovery $\nu\int \|\partial_\theta\tilde{g}\|_{H^7}^2\,dt$ via the $L^\infty_{x,\theta}$ linear gradient bound $\|\partial_\theta F_{\mathrm{lin}}(t)\|_{L^\infty_{x,\theta}} \lesssim \nu^{-1/3} e^{-\lambda t}\delta$, closing at $\delta \ll \nu^{1/12}$ with zero $\nu$-loss.
- **Coherent bilinear operator $\mathcal{K}_{k,l}^{(\nu)}$ (Theorem 3) & 2D vs. 1D scope:** Computed SVDs of $\mathcal{K}_{k,l}^{(\nu)}$ across both collinear (1D) and non-collinear (2D) wavevectors $k, l$ (resolving initial angular-truncation wall-bounce artifacts once $M > \frac{2}{3}|k_1|T$), finding uniform $O(1)$ norms ($\approx 2.3$–$4.8$) in both 1D and 2D. For non-collinear 2D wavevectors ($k \nparallel l$), Hörmander's $L^2$ oscillatory-integral theorem handles $\nu = 0$ cleanly, but Brownian paths lack second time derivatives needed for $\nu > 0$ Hörmander localization; we therefore documented the 2D non-collinear operator transparently as open and proved Theorem 3 with complete rigor for all unidirectional (rank-one) perturbations $k = k_1 n, l = l_1 n$.
- **Self-audit fixes during proof finalization:**
  - Fixed the even-chain shift exponent in Theorem 1 via $L^2$–$H^1$ interpolation ($\eta^{\frac{1}{4}+\frac{\gamma}{12}-\frac{\alpha}{2}} = \eta^{\frac{1}{24}-\frac{\epsilon}{4}} > 0$).
  - Fixed the long-slab ratio $(1+z)/(1+z-s_n) \le 4n$ by selecting $s_n \in [(n-\frac{3}{4})D, (n-\frac{1}{2})D]$.
  - Fixed Part II-2 ($(1+s)^\alpha$ on Term II) via zero-derivative-loss Plancherel convolution (Theorem 1 (1.8)) and Hölder interpolation $L^{2/\gamma}_t \times L^{2/(1-\gamma)}_t$ using $L^2_s \cap L^\infty_s$ on $(1+s)^\alpha w Y_1$.
  - Eliminated a potential $\log|k_1|$ loss in Case 1 ($k_1 l_1 > 0$) by using Theorem 1's weighted $L^2_\tau$ bound for fixed $s$, peeling off the inner arc $f_l^{\mathrm{mid}}$ when $|\ell| < \frac{1}{2}|\kappa|$, and using van der Corput's lemma on the Brownian angle perturbation.

## 3. Independent Verification

- Wrote `submission/verify.py` in pure Python 3 standard library (zero external dependencies) with 7 independent check suites and explicit negative controls, plus a guard rejecting `python3 -O`.
- During the first verification run, Check 3 caught a sign typo in Eq. (2.26) of `solution.md` (`(Mh)_m = i(h_{m+1}-h_{m-1})` instead of `i(h_{m-1}-h_{m+1})`); fixed immediately in both `solution.md` and `verify.py`.
- Upgraded Check 7 to test amplitude halving (`0.03` vs `0.015`), directly confirming Theorem 2's quadratic $O(\delta^2)$ remainder scaling (`tilde(2d)/tilde(d) = 3.825`).
- Copied `submission/` to a fresh isolated directory and executed:
  ```sh
  python3 -B -IS -W error verify.py
  ```
- All 7 checks passed (exact rational flux/Leibniz identities across 625 tuples, alias-free remainder quotient energy derivative residual `3.93e-19`, exact $\mathbb{Q}(\sqrt{2})$ commutator and Jacobi Lie algebra, rotation identity residual `4.44e-16`, exact rational bootstrap exponent audit confirming $\frac{1}{8}+\epsilon < \frac{1}{6} < \frac{1}{4}$, half-line chain energy error `1.39e-17`, and 1D+$\theta$ nonlinear PDE smoke test with mean error `1.4e-16`).
- Confirmed byte-identical deterministic replay across two runs and confirmed `python3 -O` is rejected. Saved exact output to `check_output.txt`.
