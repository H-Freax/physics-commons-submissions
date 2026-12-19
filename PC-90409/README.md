# Physics Commons PC-90409 — Full Solution

## Result

We **prove** the conjecture posed in Physics Commons problem `PC-90409` (OpenRSI-Foundation/physics-commons#3651): for $n \ge 2$, $L = 2\pi n$, admissible station locations $0 = x_0 < x_1 < \dots < x_n = L$ with $\pi/2 \le x_j - x_{j-1} \le 3\pi$, and complex controls $|a_j| \le 1$, the maximum dimensionless capture width $M_n = \max_{x, a} W(x, a)$ satisfies
$$
  \lim_{n\to\infty} \frac{M_n}{\sqrt{L \log L}} = \sqrt{\frac{5}{2\pi}} \approx 0.8920620580763856.
$$
More generally, for any fixed gap bounds $0 < d_{\min} < \pi < 2\pi < d_{\max} < \infty$, the same proof yields the exact limit
$$
  \lim_{n\to\infty} \frac{M_n(d_{\min}, d_{\max})}{\sqrt{L \log L}}
  = \sqrt{\frac{3 d_{\max} - 4\pi}{\pi(d_{\max} - \pi)}},
$$
which recovers $\sqrt{5/(2\pi)}$ at $d_{\max} = 3\pi$ and $\sqrt{3/\pi}$ as $d_{\max} \to \infty$.

In particular, general variable or rapidly alternating spacing cannot beat the leading-order capture coefficient of two macroscopic uniform sections.

## Proof Highlights

Rather than partitioning an arbitrary array into macroscopic dense and sparse sections, the upper-bound proof works directly at fixed physical height $y_0 = c_0 / L$ in the upper half-plane:

1. **Forward/backward Cauchy pair:** Alongside $C(z) = \sum_{j=0}^n b_j/(z - s_j)$, define $\widetilde{C}(z) = \sum_{j=0}^n b_j e^{2 i x_j}/(z - s_j)$. Their combination $E(z) = e^{2 i L z} C(z) - \widetilde{C}(z) = i \int_0^{2L} F(u) e^{i(2L-u)z}\,du$ is entire and controlled directly by the unweighted in-band radiation energy ($\|E(\cdot + i y)\|_{L^2(\mathbb{R})}^2 \le 2\pi^2 \sqrt{L T}$ for all $y \ge 0$).
2. **Exact Superlevel-Set Lemma (Lemma 4.1):** For any nonzero rational function $f(z)$ with real poles $s_j$ and zeros $z_l$ avoiding $\operatorname{Im} z = y_0$, an exact six-line Poisson-difference identity on the superlevel set $\mathcal{G}_M = \{x \in \mathbb{R} : |f(x + i y_0)| > M\}$ proves
   $$
     \sum_l \int_{\mathcal{G}_M} \frac{|\operatorname{Im} z_l - y_0|}{|x + i y_0 - z_l|^2}\,dx
     \le \sum_{j=0}^n \int_{\mathcal{G}_M} \frac{y_0}{(x - s_j)^2 + y_0^2}\,dx =: \Phi(\mathcal{G}_M).
   $$
3. **Phase-winding vs. pole-density dichotomy (Proposition 6.1):** On the superlevel set where $|C(x + i y_0)| > M_r \asymp L^{1/4 + \eta}$ and $|E|$ is typical, $R(z) = \widetilde{C}(z)/C(z)$ tracks $e^{2 i L z}$, forcing $2 L |\mathcal{G}_{M_r} \cap [0, 1]| \le 2 \Phi(\mathcal{G}_{M_r}) + o(L)$ (with connected-component count uniformly $O(L)$ by Jensen's formula). The upper gap cap $x_j - x_{j-1} \le d_{\max}$ bounds $\frac{d\Phi}{dx}(x)$ below by $(\pi/d_{\max} - O(1/c_0)) L$ on $[\delta, 1-\delta]$, forcing $|\mathcal{G}_{M_r} \cap [0, 1]| \le \frac{d_{\max} - 2\pi}{2(d_{\max} - \pi)} + o(1)$ ($= 1/4 + o(1)$ for $d_{\max} = 3\pi$).
4. **Sharp upper-half-plane exponent (Theorem 7.1):** Applying Jensen on $\mathcal{G}_{M_r}$ (using $\|C(\cdot + i y_0)\|_{L^2(\mathbb{R})}^2 = O(L)$) and the threshold bound outside gives $\frac{1}{T}\int_{-\delta}^{1+\delta} \log^+|C(x+iy_0)|\,dx \le \frac{3 d_{\max} - 4\pi}{8(d_{\max} - \pi)} + o(1)$ ($= 5/16 + o(1)$ for $d_{\max} = 3\pi$). Poisson transfer on the pole-free half-plane $\operatorname{Im} z > y_0$, blow-up at infinity, and Paley–Wiener conclude the proof.

## Files

- `submission/solution.md` — Complete, self-contained proof of the main theorem and arbitrary-cap generalization.
- `submission/verify.py` — Independent verification script checking all key analytic identities/inequalities (Lemma 3.1, Lemma 4.1 across 108 cases, Lemma 5.1, phase-derivative identity, asymptotic constants) plus 60-digit `mpmath` primal/dual brackets, 5 rejection tests, and direct angular quadrature.
- `check_output.txt` — Captured output of running `submission/verify.py` on a clean copy.
- `log.md` — Chronological research and verification work log.
- `ISSUE_DRAFT.md` — Draft Physics Commons solution submission following `.github/ISSUE_TEMPLATE/submit-solution.yml` (unchecked confirmation boxes pending owner review).

## Reproduction

Requires Python 3 with `numpy`, `scipy`, and `mpmath`:

```sh
python3 submission/verify.py
```
