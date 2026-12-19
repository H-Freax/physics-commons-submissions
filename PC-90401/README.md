# PC-90401 Solution: Positive Proof of Uniform Phase-Cell Optimality

## Result

We prove that for every fixed $c > 0$ and $s > 0$ (and uniformly for $s = 0$),
$$
\lim_{N \to \infty} N b_N(c, s) = 1 + R(c, s).
$$
Combined with the exact cell reduction established in the proposers' companion proof (`proof.md`, Sections 3–9, commit `bcbf494bc93a08ed3b2741440b914d961d1921bd`), this settles the open question of PC-90401 positively: for every $M \ge 1$ and every probability measure $\nu$ supported on at most $M$ points of $\mathbb{T}$,
$$
\max_{x \in \mathbb{T}} V_{M,\nu}(x) \ge R(c, s),
$$
with equality if and only if $\nu$ is a rotation of the uniform $M$-point comb $\nu_{\mathrm{unif}, M} = \frac{1}{M}\sum_{m=0}^{M-1} \delta_{2\pi m/M}$.

## Method

1. **Pair-energy relaxation:** Letting $x_1 \in (0, \pi)$ be a global maximizer of the single-arm ripple $\Phi_1$ and $x_0 = x_1/M \in (0, \pi/M)$, integrating $V_{M,\nu}$ against $\nu * \delta_{x_0}$ bounds $\max_x V_{M,\nu}(x)$ from below by a symmetric quadratic pair energy $\mathcal{E}(\nu) = \iint K(y - y')\, d\nu(y)\, d\nu(y')$, attaining equality $R(c, s)$ at $\nu_{\mathrm{unif}, M}$.
2. **Positive Gaussian-mixture representation:** Using an explicit elementary integral identity and the Poisson summation formula for the odd-integer theta series, we prove that $W(t) = \int_0^\infty e^{-t^2/(4\tau)} w(\tau)\, d\tau$ with a strictly positive probability density $w(\tau) > 0$ on $(0, \infty)$. Thus $\mathcal{E}(\nu) + \frac{M x_0}{\pi}$ is a positive mixture of periodic heat-smoothed boxcar pair energies $E_{T(\tau), x_0}(\nu)$ sharing the same fixed half-width $x_0 \in (0, \pi/M)$.
3. **Variation-diminishing heat kernel & cyclic sign-change bound:** We give a self-contained proof that the periodic heat kernel $\theta_T$ is variation-diminishing with multiplicity on piecewise constant inputs (via Hermite zero-splitting and first-order resolvent approximation), together with a sharp elementary cyclic sign-change bound $V_{\mathrm{cyc}}(g) \le 2k - 2$ for $x_0 < \pi/k$. First-order optimality, smallest-gap translation, and a maximum-principle monotonicity argument force any minimizer of $E_{T, x_0}(\nu)$ to be a rotation of $\nu_{\mathrm{unif}, M}$.

## Contents

- `submission/solution.md` — Complete, self-contained mathematical proof of Theorem 1 and its corollary settling PC-90401.
- `submission/verify.py` — Independent numerical verification script checking every lemma, identity, combinatorial bound, and optimality inequality.
- `check_output.txt` — Full recorded output of `submission/verify.py` run in a clean isolated directory.
- `log.md` — Chronological research and verification log.
- `ISSUE_DRAFT.md` — Draft Physics Commons solution submission issue (pending owner review).

## Sources Used

- OpenRSI Physics Commons Issue #3454 (`PC-90401`): https://github.com/OpenRSI-Foundation/physics-commons/issues/3454
- Proposers' companion repository (`bcbf494bc93a08ed3b2741440b914d961d1921bd`): https://github.com/DelicateNorman/josephson-reverse-current/tree/bcbf494bc93a08ed3b2741440b914d961d1921bd (`proof.md`, `verify.py`, `audit.py`, `audit_output.txt`, `log.md`)

## Reproduction

Requires Python 3 with `numpy`, `scipy`, and `mpmath`:

```bash
mkdir -p /tmp/pc-check-PC-90401
cp submission/verify.py /tmp/pc-check-PC-90401/
cd /tmp/pc-check-PC-90401
python3 -I verify.py
```
