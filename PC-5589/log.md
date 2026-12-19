# Work Log — Physics Commons PC-5589

All timestamps are in local time (`UTC+8`, 2026-12-19). No public GitHub issues, gists, or PRs were created.

## 1. Literature & Prior-Submissions Audit (22:27–22:32)
- Checked OpenRSI Physics Commons issues for `PC-5589`, `Lieb-Oxford`, `C(2)`, `two-electron`, and `Problem 35`. Confirmed no prior submission exists for `PC-5589`.
- Inspected Problem 35 issues `#139`, `#531`, `#1194`, `#1198`, `#1199`, `#1200`, `#2197`:
  - `#1194` (verified by `#1199`) proves the sharp radial constant $1.2565571895916 < L_{\mathrm{rad}}(2) < 1.2565571895919$.
  - `#1198` (verified by `#1200`) proves angular averaging / local $L^1$ optimality of radial densities for $N = 2$ and global optimality when angular degrees $1, 2, 3$ vanish.
- Downloaded and inspected LaTeX sources of arXiv:`2202.10800` (Seidl et al.), `2203.12473` (Lewin–Lieb–Seiringer), `2607.11440` (Di Marino–Lelotte), `2608.17155` (Rosenzweig), and `2612.19596` (Li, Dec 2026), and checked Ye Li's PRA 2026 paper (`10.1103/mqsm-pwgn`) reporting the universal bound $C_{\mathrm{LO}} \le 1.5342$.
- Identified the exact state of the art for `PC-5589`: $1.2565571895916 < C(2) \le 1.5342$, with no published upper bound strictly below the universal $C_{\mathrm{LO}} \le 1.5342$.

## 2. Theoretical Explorations & Discovery of the $N=2$ Mass-Coupled Bound (22:32–22:58)
- Tested geometric-median angular localization combined with global Sobolev bounds; worst-case crossover over all angular concentrations only gave $\sim 1.69$.
- Tested a direct $N=2$ specialization of the Onsager + positive Coulomb-channel framework: splitting $U[\rho] = \lambda U[\rho] + (1 - \lambda) U[\rho]$ with $\lambda > 0$, bounding $\lambda U[\rho] \le \lambda \cdot 2^{2/3} C_1 I[\rho]$ via the sharp one-electron Lane–Emden constant $C_1$, and adding neutral/signed radial Coulomb channels $D(\Sigma_\ell, \Sigma_\ell) \ge 0$.
- **Critical zero-trust audit catch (22:55):** An early unscaled LP run produced an impossible bound ($0.836 < 1.256$) when $\mu$ shrank to small radius; root-cause analysis showed that unscaled `f(a) ~ a^6 ~ 1e-10` fell below HiGHS's `1e-7` feasibility tolerance. Verified via independent 3D Fourier test on $\rho(r) = e^{-r}/(4\pi)$ and diagonal integral floor check $I[f] \ge \frac{1}{2}\cdot 4\pi \int \Psi(a,a)_+ a^{-5}\,da$.
- **Fix:** Reformulated the LP in exact scale-invariant variables $u(a) = f(a) / w(a)$ with $w(a) = a^6 / (1 + a^3)$ and constraints normalized by $w(a) + w(b)$ so all coefficients lie in $(0, 1]$ and `rel_viol < 1e-15`.

## 3. Numerical Optimization on the Unit Ball (22:58–23:16)
- Verified with the scale-invariant rescaled LP that:
  - Universal neutral-channel baseline ($Q = 0, \lambda = 0$) reproduces $C_{\mathrm{LO}} \le 1.5417$ (consistent with Li's $1.5342$).
  - Allowing $\lambda > 0$ immediately drops $C(2)$ to $1.5062$ (with $\lambda \approx 0.125$, almost zero net channel charge).
- Observed from the eigenvalue spectrum of $W = V V^T$ that all dominant channels live strictly inside $B_1(0)$ ($r \le 1$) and are essentially neutral ($\int \sigma_\ell = 0$).
- Restricted all supports strictly to $B_1(0)$ with exact rational radii $r_i \in \frac{1}{40}\mathbb{Z} \cap (0, 1]$ and strictly neutral channels:
  - Rank-5 unit-ball optimization reached $C(2) \le 1.486956$ (`rel_viol = 5.6e-16`).
  - Rank-10 unit-ball optimization reached $C(2) \le 1.485558$ (`rel_viol = 1.1e-15`, $\lambda = 0.19570$, $D(\mu,\mu) = 0.70771$).
- Quick non-radial check: volume-preserving ellipsoidal stretches of radial two-electron densities with stretched antipodal maps strictly decrease $(U - V_2)/I$ by the isotropic factor $\mathbb{E}_{\omega \in S^2}[|D\omega|^{-1}] < 1$, consistent with `#1198`.

## 4. Exact-Rational Certificate & Zero-Trust Interval Verification (23:16–23:52)
- Derived four exact analytical certification ingredients:
  1. **Validated Lane–Emden ODE enclosure (Lemma 1):** Proved $|c_k| \le 1$ by induction on $[0, 1/2]$ and ran Picard–Lindelöf + order-14 Taylor stepping in 30-digit `mpmath.iv` up to $r_L = 6.896728515625 < \xi_1$, certifying $\omega_3 > 2.01823594465493$, $C_1 \le 1.09181718806236$, and $2^{2/3} C_1 \le 1.73315175288714$ in ~2 s.
  2. **Global monotonicity of $K_{r,s}$ (Lemma 2):** Certifies the origin corner $[0, 0.004]^2$ in one 30-digit `mpmath.iv` check.
  3. **Combined-coefficient $C^{1,1}$ four-corner + Hessian bound (Lemma 3):** Collecting the 6 smooth polynomial coefficients of $\partial_{aa}\Psi$ across non-straddling pairs eliminates $W^{\mathrm{eff}}$ cancellation loss and reduces Hessian box padding by $>10\times$.
  4. **Exact infinite-tail lemma (Lemma 4):** Bounds $\delta_{r,s}(a,b) = K_{r,s}(a,b) - (1-a/r)_+$ analytically by $\frac{s}{4(B-s)}$ inside the band $|r/a - 1| < s/B$ and $0$ outside, verified via exact rational sweep-line + 30-digit `mpmath.iv` across 10 slabs covering $[14, \infty)$ in ~1 s.
- Generated `submission/certificate.json` ($13.7\text{ KB}$, $K_\mu = 31$, $L = 8$, $N_{\mathrm{knots}} = 821$, all exact rationals).
- Ran the completely independent verifier `python3 submission/verify.py` (Rump outward-rounded IEEE-754 IV + Higham exact summation bound over all 267,974 cells of Regions 3 & 4, exact `fractions.Fraction` structural and integral checks, 30-digit `mpmath.iv` Lane–Emden ODE, Regions 2 & 5, and 30-tightest-cell cross-check).
- Recorded complete verification log in `check_output.txt`.
