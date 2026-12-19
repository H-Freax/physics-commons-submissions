# Research Log — PC-90402

Date: 2026-12-19

## 1. Setup and Reading the Proposal

- Checked `gh issue list -R OpenRSI-Foundation/physics-commons --state all --search "PC-90402"`: 0 competing solution submissions; Issue #3441 accepted as PC-90402.
- Cloned the pinned companion repository `DelicateNorman/spectral-rainflow-limit` at commit `02fd503ea3ad30927f8e6c59cf0bcec63823855f` and read `proof.md`, `verify.py`, `audit.py`, `cycles.cpp`, `figure.py`, `grid.txt`, `check_output.txt`, and `log.md`.
- Verified baseline proved bounds: $0.372395 < K < 11.467596$ (ratio $U/L \approx 30.794$).

## 2. Diagnostic Exploration of the True Value of $K$

- **All-harmonic benchmark ($v_k \propto k^{-3/2}$, fBm $H = 1/4$):**
  - Compiled `cycles.cpp` and wrote an exact $O(n)$ interval play-operator routine (`interval_tv_c`) verified against cyclic rainflow on periodic traces.
  - Simulated standard fBm($H = 1/4$) via exact Davies–Harte circulant embedding (verified unit-step and 10-step increment variances to within $1\%$ and verified Brownian motion $H=1/2 \to \gamma = 1.00$).
  - Results for $H = 1/4$ on $[0, L]$:
    - $\Delta t = 1/16$: $\gamma_{\Delta t} = 1.432 \pm 0.026$, $(3\pi^2/16)\gamma_{\Delta t} = 2.65$
    - $\Delta t = 1/64$: $\gamma_{\Delta t} = 2.516 \pm 0.022$, $(3\pi^2/16)\gamma_{\Delta t} = 4.66$
    - $\Delta t = 1/256$: $\gamma_{\Delta t} = 3.993 \pm 0.029$, $(3\pi^2/16)\gamma_{\Delta t} = 7.39$
    - $\Delta t = 1/1024$: $\gamma_{\Delta t} = 5.644 \pm 0.024$, $(3\pi^2/16)\gamma_{\Delta t} = 10.44$
    - $\Delta t = 1/4096$: $\gamma_{\Delta t} = 7.560 \pm 0.045$, $(3\pi^2/16)\gamma_{\Delta t} = 13.99$
  - Extrapolating $\gamma_{\Delta t}^{-1/3}$ linearly in $\Delta t^{1/4}$ indicates $\gamma(1/4) \approx 17$ and $K_{\mathrm{all}} \approx 31$, well above the sparse geometric-comb upper bound $11.468$.
- **Geometric combs ($k_j = b^j$, $v_{b^j} \propto b^{-j/2}$):**
  - Direct CRN incremental damage $D_M(b) - D_{M-1}(b)$ showed $K_{\mathrm{comb}}(b)$ decreases from $\sim 21$ ($b=2$) down toward $\sim 11.3$ around $b \approx 1000$.
  - Using a control-variate estimator against the exact Section-6 upper bound (exact 2-tone FFT plus exact fast Rayleigh tail $Y_2$), measured:
    - $b = 16$: $16.616 \pm 0.132$ (Sec-6: $20.832$)
    - $b = 32$: $14.294 \pm 0.067$ (Sec-6: $16.376$)
    - $b = 64$: $12.886 \pm 0.039$ (Sec-6: $14.021$)
    - $b = 128$: $12.032 \pm 0.024$ (Sec-6: $12.707$)
    - $b = 256$: $11.569 \pm 0.016$ (Sec-6: $11.978$)
    - $b = 512$: $11.382 \pm 0.017$ (Sec-6: $11.607$)
    - $b = 1024$: $11.328 \pm 0.011$ (Sec-6: $11.473$)
    - $b = 1296$: $11.351 \pm 0.008$ (Sec-6: $11.468$)
- **Search for alternative minimizing spectra:**
  - Tested narrow-band clusters, octave bands, decorrelated clusters (`[1, 256, 257]`), and multi-tone repeated blocks (`[1,2]`, `[1,2,3]`, `[1,2,3,4]`, `[1..8]`, `[1,16]`, `[1,64]`). Even though `[1,2]` has standalone damage $D/128 \approx 0.952 < 1$, its larger span increases inter-scale boosting so its large-$B$ asymptotic constant is $\ge 11.47$.
  - Implemented fresh-batch pathwise-gradient Riemannian SGD on the simplex $w_k = \sqrt{k}\,v_k$ (verified analytic adjoint gradient against finite differences: $1.759146$ vs $1.759167$). For $N = 256, 1024$, SGD spontaneously separated toward isolated endpoints rather than broadband spectra.
  - Conclusion from diagnostics: the true value of $K$ appears to lie near $11.0\text{--}11.33$, very close to the geometric-comb upper bound.

## 3. Lower-Bound Approaches Tried

1. **Multi-point fixed-grid sampling $\{0, h/m, \dots, h\}$:**
   - Evaluated on fBm($H=1/4$): $m=1 \to 0.38$, $m=2 \to 0.58$, $m=4 \to 1.01$, $m=8 \to 1.72$, $m=16 \to 2.72$, $m=32 \to 4.11$, $m=128 \to 7.34$.
   - Proved exact submodularity of $V_c$ and $\operatorname{TV}^c$ on $\mathbb{R}^n$ via Topkis's theorem on the tube-variation formulation, giving the Gaussian Rainflow Comparison Theorem ($\sigma_X^2 \ge \sigma_Y^2 \implies \mathbb{E}[V_c(X)] \ge \mathbb{E}[V_c(Y)]$).
   - Obstruction to uniform multi-point comparison against $B_{1/4}$: on a smooth single tone, $\sigma(h/m) \approx m^{-1}\sigma(h)$ decays faster than $m^{-1/4}\sigma(h)$, losing $m^{-3/4}$; comparing against Brownian motion ($H=1/2$) on $[0, L]$ gave only $\sim 0.74$ on fBm($H=1/4$).
2. **Exact variational duality & filtered turning-point Rice bound (BREAKTHROUGH):**
   - Established $V_c(X) \ge \int_0^{2\pi} \operatorname{sgn}(Y'(t)) X'(t)\, dt - c N_0(Y')$ directly from the supremum definition of $V_c$ at the zeros of $Y'(t)$.
   - Evaluated via Gaussian regression + Kac–Rice formula: $F(c) \ge \sqrt{2/\pi}\, C/\sqrt{P} - (c/\pi)\sqrt{Q/P}$.
   - Chose $a_k = k/(e^{2u} + k^2)$, identified $h(u) = \sum \frac{k^2}{e^{2u}+k^2} v_k$, $-h'(u) = 2 e^{2u} P(u) = 2\alpha(u) h(u)$, and noticed the exact cancellation at $\lambda = \sqrt{3\pi/2}$ via $\sqrt{\alpha} + \sqrt{3}\sqrt{1-\alpha} \le 2$, yielding $F(\lambda y(u)) \ge (2\pi)^{-1/2} e^u y(u)$ universally.
   - Combined with the exact spectral identity $\int_{-\infty}^\infty \alpha(u) e^{u/2} h(u)\, du = \pi/(4\sqrt{2})$ and amplitude cutoff $y_0 = N^{-1/4}/\log N$ to prove $K \ge 9\sqrt{3}\,\pi^4/1024 = 1.4828686\ldots$ uniformly over all spectra ($3.982\times$ baseline), plus $\gamma(1/4) \ge 3\sqrt{3}\,\pi^2/64 = 0.8013120\ldots$.
   - Verified sharpness: on $v_k \propto k^{-3/2}$, the supremum over all linear filters $a \in \mathbb{R}^N$ equals $9\sqrt{3}\,\pi^4/1024$ with zero gap.
3. **Attempts to exceed $1.4829$ via nonlinear test functions $\varphi(t)$:**
   - Hilbert-envelope gating $\varphi = \mathbf{1}_{R > \tau}\operatorname{sgn}(Y')$: verified $\mathbb{E}[|\varphi'|]$ against Monte Carlo ($0.988 \pm 0.032$ vs exact $1.015$). Raised geometric comb $b = 1296$ from $2.37$ to $6.78$, but on broadband $v_k = k^{-3/2}$ ($\tilde{\alpha} = 0.578$) the circle-crossing penalty forced optimal $\tau = 0$ ($1.483$).
   - 2D grid search over smooth elliptical/tilted $\psi(U, V) \in [-1, 1]$ on all harmonics: no function beat $\operatorname{sgn}(V)$ ($1.483$).
   - Boxcar-smoothed thresholded Sheppard duality: increment version gave $0.413$ on fBm; filtered version converged to $1.483$ as $\delta \to 0$.
   - Localized window duality on $[0, L]$ with positive part $(\cdot)_+$: boundary term $+c$ outweighed fluctuation gain on fBm, climbing monotonically to $1.483$ as $L \to \infty$.
   - Cartwright–Longuet-Higgins / Rice strip-upcrossing bound $N_m^+ - M_{[m, w)} - m_{(u, m]}$: gave $0.324$ at $\alpha = 1$, decreasing with $\alpha$.

## 4. Upper-Bound Tightening

- Observed that the $b - 1$ small cycles of $R_0 \cos t + a R_1 \cos(b t - \phi)$ are shortened on the slopes of $R_0 \cos t$ by the factor $f(\gamma) = (\sqrt{1-\gamma^2} - \gamma\arccos\gamma)\mathbf{1}_{\gamma < 1}$.
- Proved Lemma 4.1 rigorously using the Skorokhod play operator on $[0, \pi]$ and $[\pi, 2\pi]$, showing unimodality of $w'$ on each half-cycle of $x_1$, strict monotonicity of successive troughs on $[0, \pi]$, phase-independent lower bounds $m_k$ via $s \leftrightarrow s - 1/2$ symmetry, and rank truncation from $b+1$ to $b$ using $\deg w = b$.
- Paired consecutive tones into independent 2-tone blocks and reduced the expectation $\mathbb{E}[(R_1 f(\gamma_k))^p]$ to a 1D polar integral with monotone integrand, enabling exact Stieltjes–Darboux upper sums.
- Implemented self-contained 160-bit interval arithmetic in `submission/verify.py` (stdlib only, plus optional `mpmath.iv` cross-check).

## 5. Verification on Fresh Copy

- Copied `submission/verify.py` to `/tmp/pc-check-PC-90402/` and ran `python3 verify.py` (3.3 s):
  - Certified $L \in [1.482868606552683, 1.482868606552684] > 1.4828686$.
  - Certified $\gamma(1/4) \ge 0.801312012810570$.
  - Certified $U_{\mathrm{paired}}(1080) \in [11.406187074058581, 11.406187074058582] < 11.4062$.
  - Certified $U / L \in [7.691974207057, 7.691974207058] < 7.6920$.
  - Cross-checked against 40-digit `mpmath.iv` and passed all structural lemma assertions.
