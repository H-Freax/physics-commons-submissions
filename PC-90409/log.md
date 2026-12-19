# Research and Verification Log — PC-90409

Date: 2026-12-19 (UTC)

## 1. Problem intake and companion material review (13:47–13:50 UTC)

- Inspected OpenRSI Physics Commons issue #3651 (`PC-90409`) and verified there were no competing solution submissions.
- Cloned the proposer companion repository `DelicateNorman/wave-array-spacing` at pinned commit `8a64d7cf625616ed4334ad1ab836986d1aac8a6a` and read `proof.md`, `verify.py`, `audit.py`, and `log.md`.
- Identified the exact gap in `proof.md`: §§11–14 prove $\liminf M_n / \sqrt{L\log L} \ge \sqrt{5/(2\pi)}$, §§3–8 prove $\limsup M_n / \sqrt{L\log L} \le \sqrt{3/\pi}$ via pole cancellation from depth $-h = -T/(8L)$ (growth coefficient $\alpha = 3/(8\pi)$), and §§9–10 prove $\alpha = 5/(16\pi)$ only for a fixed finite number of macroscopic sections.

## 2. Numerical exploration of variable and alternating layouts (13:50–14:05 UTC)

- Tested two-block, multi-block (2, 4, 8 blocks), symmetric, woven, and projected-gradient jointly optimized layouts for $n \in \{20, 40, 60, 80, 120\}$. All runs confirmed that macroscopic dense/sparse layouts outperform rapidly alternating or random layouts as $n$ grows, with sparse-region amplitudes decaying as $L^{-1/4}$.
- Investigated a Partial-Blaschke transfer reduction (bounding $\alpha$ via the cardinality of large-amplitude stations) combined with a station-index Rising Sun decomposition and Schur-complement tests on the radiation Gram matrix $G_{jl} = e^{i(x_l - x_j)}\operatorname{sinc}((x_l - x_j)/\pi)$.
- Adversarial numerical tests (`mL = 160` gaps of $0.5\pi$ adjacent to `mR = 80` gaps of $1.05\pi$) revealed that the regularized Schur complement minimum eigenvalue at a transition decays as a power of the ridge parameter $\lambda$ on the $O(1)$ boundary modes, while staying uniformly bounded away from zero in the interior. This showed that a Schur-complement route would face delicate boundary-coupling technicalities under arbitrary fine alternations.

## 3. Analytic diagnosis and breakthrough (14:05–14:25 UTC)

- Diagnosed *why* `proof.md` §§4–5 could not beat $\alpha = 3/(8\pi)$: on $\operatorname{Im} z = -h = -T/(8L)$, the exponential damping $e^{-2hu}$ weakens the radiation constraint at interior Bragg peaks (e.g., $u = 2L/3$ for spacing $3\pi$ gets weight $L^{-1/6}$ instead of $1$), allowing $\beta = 1/3$ instead of $1/4$ on sparse stretches.
- Introduced the backward-phased Cauchy transform $\widetilde{C}(z) = \sum_{j=0}^n b_j e^{2 i x_j}/(z - s_j)$ alongside $C(z) = \sum_{j=0}^n b_j/(z - s_j)$, noting that $E(z) := e^{2 i L z} C(z) - \widetilde{C}(z) = i \int_0^{2L} F(u) e^{i(2L-u)z}\,du$ is entire and controlled by the **unweighted** in-band energy $\|E(\cdot + i y)\|_{L^2(\mathbb{R})}^2 \le 2\pi^2 \sqrt{L T}$ for all $y \ge 0$.
- Inspected the zeros of $N(z)$ and $\widetilde{N}(z)$ numerically on optimal arrays; verified that $R(z) = \widetilde{C}(z)/C(z) \approx e^{2iLz}$ on the superlevel set $\mathcal{G}_M = \{x : |C(x + i y_0)| > M\}$ at fixed physical height $y_0 = c_0 / L$.
- Initially tested whether zeros of $N(z)$ above the sparse section sit above $\operatorname{Im} z = -T/(8L)$; numerical scaling checks for $n \in \{20, 40, 80, 160, 240\}$ disproved that hypothesis (sparse zeros sit deeper, at $\sim -0.36 T/L$), preventing a false lead.
- Derived the **Exact Superlevel-Set Lemma** (Lemma 4.1): combining $\log|f(x + i(y_0 \pm \delta))|$ with $2 p_\delta * \log|f(\cdot + i y_0)|$ via exact factor-by-factor Poisson convolution yields an elementary six-line proof that, on every finite superlevel set $\mathcal{G}_M$, the total zero Poisson kernel mass is bounded by the pole Poisson kernel mass $\Phi(\mathcal{G}_M)$.
- Verified Lemma 4.1 numerically across 80 random complex rational functions and concrete optimal wave arrays (zero violations, strictly negative margin everywhere).
- Completed the full proof chain: pigeonhole over $K$ thresholds $M_r$ to match $\Phi(\widetilde{\mathcal{G}}_{\widetilde{M}})$ with $\Phi(\mathcal{G}_{M_r})$, Jensen's formula on the Schwarz-reflected entire function $H_\epsilon(z)$ to bound connected components by $C_2 L$ uniformly in $\epsilon_0$, pole-density lower bound $\frac{d\Phi}{dx}(x) \ge (\pi/d_{\max} - 3/c_0 - o(1)) L$ from $x_j - x_{j-1} \le d_{\max}$, yielding $|\mathcal{G}_{M_r} \cap [0, 1]| \le \frac{d_{\max} - 2\pi}{2(d_{\max} - \pi)} + o(1)$ ($= 1/4 + o(1)$ for $d_{\max} = 3\pi$), hence $\alpha_* = \frac{3 d_{\max} - 4\pi}{8\pi(d_{\max} - \pi)}$ ($= 5/(16\pi)$ for $d_{\max} = 3\pi$) and $\lim M_n / \sqrt{L\log L} = \sqrt{5/(2\pi)}$.

## 4. Writing and independent verification (14:25–14:35 UTC)

- Wrote the complete self-contained proof in `submission/solution.md`, including the arbitrary-cap generalization $0 < d_{\min} < \pi < 2\pi < d_{\max} < \infty$.
- Built `submission/verify.py` checking Lemma 3.1(a),(c),(d), the phase-derivative identity, Lemma 4.1 (108 random and structured wave-array cases), Lemma 5.1 pole-density bounds, asymptotic closed-form constants, 60-digit `mpmath` primal/dual brackets on 8 fixed layouts (`n = 20, 40`), 5 invalid-input rejection tests, and direct 4096-point angular quadrature.
- The first run of `verify.py` caught a sign error ($-i$ vs $+i$) in the integral representation of $E(z)$ in Lemma 3.1(a); corrected both `submission/solution.md` and `submission/verify.py`, after which Lemma 3.1(a) agreed to $3.95 \times 10^{-13}$.
- Copied `submission/` to a fresh temporary directory and ran `python3 submission/verify.py`; all checks passed in 0.55 seconds (`check_output.txt`).
