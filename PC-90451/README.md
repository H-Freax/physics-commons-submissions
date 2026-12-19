# PC-90451: Disproof of Disk Maximality for the Second Exterior Robin Eigenvalue at Fixed Perimeter

## Result

We **disprove** Physics Commons problem **PC-90451** (OpenRSI-Foundation/physics-commons#3583; Krejčiřík–Lotoreichik Conjecture 1.2(b) at fixed perimeter) by exhibiting an explicit real-analytic ($C^\infty$) bounded simply connected nonconvex obstacle $\Omega \subset \mathbb{R}^2$ and coupling $\alpha < -1/R$ (where $R = |\partial\Omega|/(2\pi)$) with a rigorously certified strict reversal $\lambda_2^\alpha(E) > \lambda_2^\alpha(E_R)$.

Specifically, for $\delta = \frac{1}{10000}$, $\beta = \frac{1}{20}$, and $\alpha = -\frac{19}{20}$, let
$$\Omega := \left\{(r\cos\theta, r\sin\theta) \in \mathbb{R}^2 : r > 0,\; \left(\frac{r - 1}{\delta}\right)^2 + \frac{1 + \cos\theta}{1 + \cos\beta} < 1\right\}, \qquad E = \mathbb{R}^2 \setminus \overline{\Omega}.$$
Then $\Omega$ is diffeomorphic to the open unit disk with real-analytic boundary, satisfies $R = |\partial\Omega|/(2\pi) > 1.968169 > 20/19 = -1/\alpha$, and satisfies the exact-rationally certified separation
$$\lambda_2^\alpha(E) \;\ge\; -0.331104 \;>\; -0.364816 \;=\; -\left(\frac{151}{250}\right)^2 \;>\; \lambda_2^\alpha(E_R),$$
giving a strict gap $\lambda_2^\alpha(E) - \lambda_2^\alpha(E_R) > 0.033712 > 0$. By scaling, counterexamples exist for every prescribed perimeter $P > 0$.

## Method

1. **Geometric mechanism:** The thin C-shaped crescent $\Omega$ hugs the circular arc $\{|x|=1, \beta \le \theta \le 2\pi-\beta\}$ on both sides, doubling the perimeter ($P > 4(\pi - \beta)$, so $R \approx 2$) while separating $E$ across the gap arc $\Gamma = \{|x|=1, |\theta| < \beta\}$ into an inner cavity $D_{\mathrm{in}} \approx B_1$ and an outer region $D_{\mathrm{out}} \approx E_1$.
2. **Elementary lower bound on $\lambda_2^\alpha(E)$ (zero numerical PDE error):**
   - Impose the single continuous codimension-one linear constraint $\ell(u) = \int_{\partial B_{1-\delta}} u \, ds = 0$ on $H^1(E)$.
   - Transport the boundary traces on $\partial\Omega_{\mathrm{in}}$ and $\partial\Omega_{\mathrm{out}}$ to $\partial B_{1-\delta}$ and $\partial E_{1+\delta}$ via 1D Fundamental Theorem of Calculus, Cauchy–Schwarz, and Young's inequality (handling the rounded tips via disjoint angular–radial FTC in the gap region).
   - On $B_{1-\delta}$, Fourier expansion and completing the square $\int_0^\rho |u_m' - \frac{|m|}{r} u_m|^2 r \, dr \ge 0$ prove nonnegativity on $\ker(\ell)$ whenever $|\tilde{\alpha}_{\mathrm{in}}|(1-\delta) \le 1$.
   - On $E_{1+\delta}$, the ground-state Picone identity with $\phi(x) = K_0(\kappa_+ |x|)$ proves a direct lower bound whenever $\kappa_+ K_1(\kappa_+(1+\delta))/K_0(\kappa_+(1+\delta)) \ge |\tilde{\alpha}_{\mathrm{out}}|$.
3. **Direct upper bound on $\lambda_2^\alpha(E_R)$:** The explicit 2D shifted trial space $\mathrm{span}\{K_1(k_0(r - R + R_\star))\cos\theta, K_1(k_0(r - R + R_\star))\sin\theta\} \subset H^1(E_R)$ proves $\lambda_2^\alpha(E_R) < -k_0^2$ directly by integration by parts.
4. **Exact rational certification:** `submission/verify.py` verifies every constant, trigonometric bound (Taylor series / Machin's formula), Bessel ratio bound (exact moment recurrence derived from scratch), all 6 proposer disk benchmarks, and 6 negative controls using **only** Python 3's standard-library `fractions.Fraction`.

## Files

- `submission/solution.md`: Complete, self-contained analytical disproof of PC-90451.
- `submission/verify.py`: Standalone Python 3 standard-library exact rational verifier.
- `check_output.txt`: Verbatim output of running `verify.py` in an isolated directory under `python3 -B -I -W error`.
- `log.md`: Timestamped UTC research and verification log.
- `ISSUE_DRAFT.md`: Draft GitHub solution submission formatted to `.github/ISSUE_TEMPLATE/submit-solution.yml`.

## Sources Used

1. D. Krejčiřík and V. Lotoreichik, *Optimization of the second Robin eigenvalue on a planar exterior domain under fixed area constraint*, arXiv:2610.34320v1 (2026), https://arxiv.org/abs/2610.34320v1.
2. D. Krejčiřík and V. Lotoreichik, *Optimisation and monotonicity of the second Robin eigenvalue on a planar exterior domain*, Calc. Var. PDE **63** (2024), article 223, https://doi.org/10.1007/s00526-024-02824-3; arXiv:2307.14286v1, https://arxiv.org/abs/2307.14286v1.
3. L. Bundrock, A. Girouard, D. S. Grebenkov, M. Levitin, and I. Polterovich, *The exterior Steklov problem for Euclidean domains*, arXiv:2511.09490v4 (2026), https://arxiv.org/abs/2511.09490v4.
4. NIST Digital Library of Mathematical Functions (DLMF), Chapter 10 (Bessel Functions, §§10.29, 10.32, 10.40), https://dlmf.nist.gov/10.
5. Physics Commons issue #3583 (PC-90451) and accompanying rational disk checker, https://github.com/OpenRSI-Foundation/physics-commons/issues/3583 and https://github.com/hmyuuu/OP/tree/ba47daf2c5d6b4db4598e77ec53181f3f98f98ef/research/OP-0004-exterior-robin-eigenvalue.

## Reproduction

Run the exact rational certificate verifier on an isolated copy (Python 3 standard library only, no third-party packages required):

```sh
mkdir -p /tmp/pc-check-PC-90451
cp submission/verify.py /tmp/pc-check-PC-90451/
cd /tmp/pc-check-PC-90451 && python3 -B -I -W error verify.py
```
