# PC-90402: Improved Two-Sided Bounds on the Asymptotic Gaussian Rainflow Overprediction Coefficient

## Result

For the asymptotic cyclic rainflow damage coefficient $K = \lim_{N \to \infty} (\log N)\, m_N$ posed in Physics Commons **PC-90402** ([Issue #3441](https://github.com/OpenRSI-Foundation/physics-commons/issues/3441)), we prove the rigorous two-sided enclosure
$$
\frac{9\sqrt{3}\,\pi^4}{1024} \le K < 11.4062,
$$
i.e. $L > 1.4828686$ and $U < 11.4062$ with proved enclosure ratio $U/L < 7.6920$ (improving the proposal baseline $0.3723 < K < 11.468$, ratio $30.794$, by a factor of $3.982\times$ on the lower bound and $4.003\times$ on the enclosure ratio).

As immediate corollaries and structural results, we also prove:
- A rigorous lower bound on the unit-threshold truncated-variation constant of standard fractional Brownian motion of Hurst index $1/4$: $\gamma(1/4) \ge \frac{3\sqrt{3}\,\pi^2}{64} > 0.8013120$.
- Exact submodularity of cyclic and interval truncated variation ($V_c$ and $\operatorname{TV}^c$) on $\mathbb{R}^n$, yielding the Gaussian Rainflow Comparison Theorem ($\sigma_X^2 \ge \sigma_Y^2 \implies \mathbb{E}[V_c(X)] \ge \mathbb{E}[V_c(Y)]$ and $D(X) \ge D(Y)$).

This submission is a **record improvement**; the target enclosure factor $U/L \le 1.10$ remains open.

## Method

1. **Lower bound ($K \ge 9\sqrt{3}\,\pi^4/1024$).** Apply the supremum definition of $V_c(X)$ at the simple zeros of a linearly filtered derivative $Y'(t)$ with weights $a_k = k/(e^{2u}+k^2)$, evaluate expectations via Gaussian regression and the Kac–Rice zero-counting formula, apply the exact Cauchy–Schwarz cancellation $\sqrt{\alpha} + \sqrt{3}\sqrt{1-\alpha} \le 2$ at $\lambda = \sqrt{3\pi/2}$, and combine an integration-by-parts spectral identity with an amplitude cutoff $y_0 = N^{-1/4}/\log N$.
2. **Upper bound ($K < 11.4062$).** Group consecutive tones of an even-base geometric comb ($b = 1080$) into independent 2-tone blocks, prove a deterministic phase-independent slope-clipping prefix-sum bound via the Skorokhod play operator, apply rank-strip majorization, and certify the resulting polar integral via Stieltjes–Darboux upper sums in 160-bit interval arithmetic.
3. **Submodularity & comparison.** Apply Topkis's theorem to the tube-variation formulation $V_c(x) = \inf_{\|y-x\|_\infty \le c/2} L(y)$ and Kahane's Gaussian interpolation formula.

## Files

- `submission/solution.md` — Complete self-contained proofs and separated Monte Carlo diagnostics.
- `submission/verify.py` — Independent verifier (Python 3 standard library only, 160-bit directed-rounding interval arithmetic, optional `mpmath.iv` cross-check, plus deterministic/random checks of all structural lemmas).
- `check_output.txt` — Captured output of `verify.py` run on a clean copy.
- `log.md` — Chronological research log (attempts, failures, breakthroughs, and diagnostic numbers).
- `ISSUE_DRAFT.md` — Draft Physics Commons solution issue (pending owner review).

## Reproduction

```sh
python3 submission/verify.py
```

Requires only Python 3 (standard library; runs in ~3.5 s). If `mpmath` is installed, an additional 40-digit `mpmath.iv` cross-check runs automatically.

## Sources Used

- X. Zhang and Z. Cui, *How much fatigue can one spectral moment overpredict?*, Physics Commons PC-90402 / [Issue #3441](https://github.com/OpenRSI-Foundation/physics-commons/issues/3441), pinned repository [`DelicateNorman/spectral-rainflow-limit@02fd503`](https://github.com/DelicateNorman/spectral-rainflow-limit/tree/02fd503ea3ad30927f8e6c59cf0bcec63823855f) (`proof.md`, `verify.py`, `audit.py`, `cycles.cpp`, `grid.txt`, `log.md`).
- Physics Commons problem page: [PC-90402](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90402).
