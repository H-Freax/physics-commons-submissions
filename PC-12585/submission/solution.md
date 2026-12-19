# Asymptotic Structure of the Spherical Delsarte Rate, Extended-Delsarte Barriers at Fixed Angles, and Polynomial-Factor 3-Point Separation in the Near-Orthogonal Regime

**Problem:** Physics Commons PC-12585 (PC-012585) — *Sharp exponential growth rates for high-dimensional spherical codes*
**Scope:** Partial resolution / structural advance establishing (i) the exact elliptic calculus, strict convexity, cap-defect monotonicity, and both boundary asymptotic regimes ($s \uparrow 1$ instanton expansion and $s \downarrow 0$ comparison with Kabatiansky–Levenshtein) of the exact two-point Delsarte linear programming rate $F_{\mathrm S}(s)$; (ii) an unconditional asymptotic exponential barrier showing that Musin / Barg–Musin extended Delsarte bounds and slice-weighted two-point LP relaxations cannot improve upon $F_{\mathrm S}(s)$ at fixed acute angles $\theta \in (0, \pi/2)$; and (iii) a sharp regime inversion in the near-orthogonal mesoscopic regime $s = c\, d^{-\alpha}$ ($\alpha \in (\tfrac{1}{2}, 1]$), where we determine the exact closed-form infinite-degree Delsarte LP optimum $D_{\mathbb S}(d, s)$ (in particular $D_{\mathbb S}(d, 1/d) = 3d + 1$ identically for all $d \ge 25$) and prove via a local three-point Musin–Gram bound an unbounded polynomial-factor separation $\Theta(d^{1-\alpha})$ (reaching $d^{1/3 - o(1)}$ as $\alpha \downarrow \tfrac{2}{3}$) between infinite-degree two-point LP and three-point extended Delsarte bounds.

---

## 1. Setup, Notation, and State of Knowledge

For $d \ge 2$ and an angular separation $\theta \in (0, \pi/2)$ with maximum inner product $s = \cos\theta \in (0, 1)$, let
$$A_d(\theta) = A(d, \theta) := \max\bigl\{ |C| : C \subset S^{d-1},\ \langle x, y \rangle \le \cos\theta \text{ for all distinct } x, y \in C \bigr\}.$$
Let $\nu_d$ denote the probability measure of $\langle e, x \rangle$ for $x$ uniform on $S^{d-1}$:
$$d\nu_d(t) = \omega_d(t)\, dt, \qquad \omega_d(t) = c_d (1 - t^2)^{(d-3)/2}, \qquad c_d = \frac{\Gamma(d/2)}{\sqrt{\pi}\,\Gamma((d-1)/2)}, \qquad t \in [-1, 1].$$
Let $P_k^d(t) = C_k^{d/2 - 1}(t) / C_k^{d/2 - 1}(1)$ be the normalized Gegenbauer polynomial of degree $k$ with $P_k^d(1) = 1$, orthogonal with respect to $\nu_d$ and satisfying the positive-definiteness property $\sum_{x, y \in C} P_k^d(\langle x, y \rangle) \ge 0$ for every finite $C \subset S^{d-1}$ and every $k \ge 0$.

An **admissible polynomial** is a finite sum $f(t) = \sum_{k=0}^D a_k P_k^d(t)$ with $a_0 = 1$ and $a_k \ge 0$ for all $k \ge 1$. The **Delsarte linear programming (LP) bound** is
$$D_{\mathbb S}(d, s) := \inf\bigl\{ f(1) : f \text{ admissible},\ f(t) \le 0 \text{ for all } t \in [-1, s] \bigr\},$$
which satisfies $A(d, \arccos s) \le D_{\mathbb S}(d, s)$ [Delsarte–Goethals–Seidel 1977]. Its dual (primal code-measure) formulation is
$$D_{\mathbb S}(d, s) = \sup\left\{ 1 + \int_{-1}^s dx(u) : x \text{ finite nonnegative Borel measure on } [-1, s],\ 1 + \int_{-1}^s P_k^d(u)\, dx(u) \ge 0\ \forall k \ge 1 \right\}.$$

### Current Frontier for Fixed $\theta \in (0, \pi/2)$ ($s = \cos\theta \in (0, 1)$)

1. **Lower bounds.** The classical covering bound of Chabauty, Shannon, and Wyner gives $A(d, \theta) \ge s_d(\theta)^{-1} = \exp\bigl((-\tfrac{1}{2}\ln(1 - s^2) + o(1))d\bigr)$, where $s_d(\theta) = \nu_d([\cos\theta, 1])$ is the normalized cap measure. Jenssen, Joos, and Perkins (`arXiv:1803.02702`) gained a linear factor $\Omega(d)$ via the hard-sphere model, Gil Fernández, Kim, Liu, and Pikhurko (`arXiv:2111.01255`) improved the leading constant, and Campos, Jenssen, Michelen, and Sahasrabudhe (`arXiv:2312.10026`, Theorem 1.2; surveyed in `arXiv:2512.15077`) established the current best lower bound
   $$A(d, \theta) \ge (1 - o(1))\frac{d \ln d}{2 s_d(\theta)}.$$
   The exponential rate $R_{\mathrm{CSW}}(s) = -\tfrac{1}{2}\ln(1 - s^2)$ remains unimproved for every $s \in (0, 1)$.

2. **Two-point Delsarte LP upper bounds.** Kabatiansky and Levenshtein (1978) derived the classical upper rate
   $$R_{\mathrm{KL}}(s) = \min_{0 \le t \le s}\left[ H_{\mathrm{Bose}}\!\left(\frac{(1-t^2)^{-1/2} - 1}{2}\right) + \frac{1}{2}\ln\frac{1 - t}{1 - s} \right],$$
   where $H_{\mathrm{Bose}}(a) = (a+1)\ln(a+1) - a\ln a$, with critical cap-reduction threshold $s_{\mathrm{KL}}^* \approx 0.45403062$ ($\theta_{\mathrm{KL}}^* \approx 62.9974^\circ$). OpenAI (2026, Chapter 2) improved $R_{\mathrm{KL}}(s)$ exponentially for all $s \in (0, 1)$, and Andrew Salmon (`arXiv:2610.21263`, Theorem 1.1) determined the **exact** asymptotic exponential rate of the two-point Delsarte LP for every $s \in (0, 1)$:
   $$\lim_{d\to\infty} \frac{1}{d}\ln D_{\mathbb S}(d, s) = F_{\mathrm S}(s),$$
   parametrized by the elliptic modulus $\kappa \in (0, 1)$ (with complementary modulus $\kappa' = \sqrt{1 - \kappa^2}$, $K = K(\kappa)$, $E = E(\kappa)$, $K' = K(\kappa')$, $E' = E(\kappa')$):
   $$s(\kappa) = \frac{K - E}{\kappa K}, \qquad F_{\mathrm S}\bigl(s(\kappa)\bigr) = \frac{1}{2} + \frac{1}{2}\ln\frac{K}{\pi} + \frac{1}{4}\ln\kappa + \frac{K\bigl((1 + \kappa^2) K' - 2 E'\bigr)}{2\pi}. \tag{1.1}$$
   At the kissing angle $s = 1/2$, $F_{\mathrm S}(1/2) = 0.27490279919\ldots$ nats/dim (vs. $R_{\mathrm{KL}}(1/2) = 0.27791336476\ldots$). Because Salmon's theorem pins down the exact limit of the two-point Delsarte LP, any further exponential upper-bound improvement for general spherical codes must come from outside the two-point LP framework—for instance, Musin's extended Delsarte method (`arXiv:math/0606734`), Bachoc–Vallentin three-point SDP (`arXiv:math/0608426`, `arXiv:math/0610856`), or genuinely geometric/Euclidean arguments (as in Kominers 2026 for lattice kissing numbers, achieving $\tfrac{1}{2}\ln(2e/\pi) = 0.2742086473\ldots$).

### Summary of New Main Results

- **Theorem 1 (Exact Elliptic Calculus and Boundary Asymptotics of $F_{\mathrm S}(s)$):** We derive closed-form elliptic expressions for $F_{\mathrm S}'(s)$, $F_{\mathrm S}''(s) > 0$, and the cap-defect derivative $G_{\mathrm S}'(s) = \frac{d}{ds}[F_{\mathrm S}(s) + \tfrac{1}{2}\ln(1-s)] < 0$, proving global strict monotonicity of $G_{\mathrm S}(s)$ via a three-line measure-preserving involution identity. We obtain the exact essential-singularity expansion $F_{\mathrm S}(s) = \tfrac{1}{2}\ln\frac{e}{\pi(1-s)} + 2 e^{-4/(1-s)}(1 + O((1-s)^{-1} e^{-2/(1-s)}))$ as $s \uparrow 1$, and the near-orthogonal expansion $F_{\mathrm S}(s) = \tfrac{1}{2}s^2(\ln\frac{2}{s} + \tfrac{1}{2}) + \tfrac{3}{8}s^4(\ln\frac{2}{s} - \tfrac{1}{12}) + O(s^6\ln(1/s))$ as $s \downarrow 0$, establishing $R_{\mathrm{KL}}(s) - F_{\mathrm S}(s) = \tfrac{1}{16} s^4 + O(s^6\ln(1/s))$.
- **Theorem 2 (Asymptotic Exponential No-Go Barrier for Musin / Barg–Musin Extended Delsarte and Slice-Weighted LP):** At every fixed $s \in (0, 1)$, we prove a Sub-Half Positive-Mass Barrier Lemma and combine it with Theorem 1(b) to show that (a) unconditionally, Musin / Barg–Musin's extended Delsarte method (`arXiv:math/0606734`, Theorem 4.1) cannot improve the exponential rate $F_{\mathrm S}(s)$ for any antipodal cap cosine $\cos\phi > c_{\mathrm{SW}}(s) := \sqrt{\frac{1 - s^2 - e^{-2 F_{\mathrm S}(s)}}{2(1 - s) - e^{-2 F_{\mathrm S}(s)}}}$ (strictly covering the entire Rankin range $\cos\phi \ge \sqrt{s}$, including Musin's classical kissing cap $\phi = \pi/4$ at $s = 1/2$); and (b) even relaxing the sign constraint across all of $[-1, s]$ using latitude-slice Delsarte upper bounds still yields exact limiting exponential rate $F_{\mathrm S}(s)$.
- **Theorem 3 (Exact Closed-Form Infinite-Degree Delsarte LP in the Near-Orthogonal Regime):** For $s \in (0, d^{-1/2})$ satisfying an explicit rational Laplace-integral condition, the infinite-degree Delsarte LP optimum equals the exact closed-form rational function
  $$D_{\mathbb S}(d, s) = \frac{d(1 - s)\bigl(2 + (d + 1)s\bigr)}{1 - d s^2}.$$
  In particular, $D_{\mathbb S}(d, 1/d) = 3d + 1$ identically for all $d \ge 25$; $\lim_{d\to\infty} D_{\mathbb S}(d, c/d)/d = 2 + c$ for every fixed $c > 0$; and $D_{\mathbb S}(d, c\, d^{-\alpha}) = (1 + o(1)) c\, d^{2-\alpha}$ for every fixed $c > 0$ and $\alpha \in (\tfrac{1}{2}, 1)$.
- **Theorem 4 (Sharp Regime Inversion and Polynomial-Factor 3-Point Separation):** In sharp contrast to Theorem 2, for every $d \ge 2$ and $s \in (0, d^{-2/3})$, combining the degree-2 Musin polynomial $g(t) = (t - s)(t + b)$ with the local $k = 1$ Bachoc–Vallentin Gram inequality yields the closed-form bound
  $$A(d, \arccos s) \le \inf_{b \in (\sqrt{s},\, \min(1, 1/(ds)))} \frac{d(1 - s)}{1 - d s b}\left[2 + s + \frac{(1 - b + s)s}{b^2 - s}\right] = 2d + O\bigl(d^{5/3} s\bigr),$$
  giving an elementary 10-line local three-point proof of Balla's $(2 + o(1))d$ regime (`arXiv:2305.19047`) for $s = o(d^{-2/3})$. Combined with Theorem 3, this proves $A(d, \arccos(1/d)) < 3d + 1 = D_{\mathbb S}(d, 1/d)$ strictly for all $d \ge 75$, and an unbounded polynomial-factor separation $D_{\mathbb S}(d, c\, d^{-\alpha}) / A(d, \arccos(c\, d^{-\alpha})) \ge (\tfrac{c}{2} - o(1)) d^{1-\alpha}$ for every $\alpha \in (\tfrac{2}{3}, 1)$ (reaching $d^{1/3 - o(1)}$ as $\alpha \downarrow \tfrac{2}{3}$).

---

## 2. Theorem 1: Exact Elliptic Calculus, Cap-Defect Monotonicity, and Boundary Asymptotics of $F_{\mathrm S}(s)$

Recall the complete elliptic integrals of the first and second kinds for modulus $\kappa \in (0, 1)$, parameter $m = \kappa^2$, and complementary parameter $m' = \kappa'^2 = 1 - \kappa^2$:
$$K(\kappa) = \int_0^{\pi/2} \frac{dt}{\sqrt{1 - \kappa^2 \sin^2 t}}, \qquad E(\kappa) = \int_0^{\pi/2} \sqrt{1 - \kappa^2 \sin^2 t}\, dt,$$
which satisfy the classical differential identities and Legendre's relation:
$$\frac{dK}{d\kappa} = \frac{E - \kappa'^2 K}{\kappa \kappa'^2}, \qquad \frac{dE}{d\kappa} = \frac{E - K}{\kappa}, \qquad \frac{dK'}{d\kappa} = -\frac{E' - \kappa^2 K'}{\kappa \kappa'^2}, \qquad \frac{dE'}{d\kappa} = \frac{\kappa(K' - E')}{\kappa'^2}, \tag{2.1}$$
$$K E' + K' E - K K' = \frac{\pi}{2}. \tag{2.2}$$

### Lemma 2.1 (Involution Positivity Identity)
For every $x \in (0, 1)$,
$$E(x) - \sqrt{1 - x^2}\, K(x) = \frac{1}{2}\int_0^{\pi/2} \frac{\bigl(1 - x^2 \sin^2 t - \sqrt{1 - x^2}\bigr)^2}{(1 - x^2 \sin^2 t)^{3/2}}\, dt > 0. \tag{2.3}$$
In particular, for every $\kappa \in (0, 1)$ (taking $x = \kappa' = \sqrt{1 - \kappa^2}$),
$$E'(\kappa) - \kappa K'(\kappa) = \frac{1}{2}\int_0^{\pi/2} \frac{\bigl(1 - \kappa'^2 \sin^2 t - \kappa\bigr)^2}{(1 - \kappa'^2 \sin^2 t)^{3/2}}\, dt > 0. \tag{2.4}$$

*Proof.* Set $f(t) := \sqrt{1 - x^2 \sin^2 t}$ on $[0, \pi/2]$, and define the smooth diffeomorphism $\sigma : [0, \pi/2] \to [0, \pi/2]$ by $\tan \sigma = \sqrt{1 - x^2}\, \tan t$ (with $\sigma(0) = 0$, $\sigma(\pi/2) = \pi/2$). A direct trigonometric calculation gives
$$\sin^2 \sigma = \frac{(1 - x^2)\sin^2 t}{\cos^2 t + (1 - x^2)\sin^2 t} = \frac{(1 - x^2)\sin^2 t}{f(t)^2}, \qquad f(\sigma)^2 = 1 - x^2 \sin^2 \sigma = \frac{1 - x^2}{f(t)^2},$$
and differentiating $\tan \sigma = \sqrt{1 - x^2}\,\tan t$ gives
$$\sec^2 \sigma\, d\sigma = \sqrt{1 - x^2}\, \sec^2 t\, dt \implies d\sigma = \frac{\sqrt{1 - x^2}}{f(t)^2}\, dt \implies \frac{d\sigma}{f(\sigma)} = \frac{dt}{f(t)}.$$
Thus $\sigma$ is a measure-preserving involution on $[0, \pi/2]$ for the measure $d\mu(t) := dt / f(t)$ satisfying $f(\sigma(t)) = \sqrt{1 - x^2} / f(t)$. Averaging $E(x) = \int_0^{\pi/2} f(t)^2\, d\mu(t)$ with its pullback under $\sigma$ yields
$$E(x) - \sqrt{1 - x^2}\, K(x) = \int_0^{\pi/2}\left[\frac{f(t)^2 + f(\sigma(t))^2}{2} - \sqrt{1 - x^2}\right] d\mu(t) = \frac{1}{2}\int_0^{\pi/2} \frac{\bigl(f(t)^2 - \sqrt{1 - x^2}\bigr)^2}{f(t)^3}\, dt.$$
Because $f(t)^2 = 1 - x^2 \sin^2 t$ is strictly decreasing from $1$ to $1 - x^2$ on $[0, \pi/2]$, the integrand is continuous, nonnegative, and strictly positive on $[0, \pi/2]$ except at a single point, so the integral is strictly positive. $\square$

### Theorem 1 (Exact Elliptic Calculus, Strict Convexity, Cap-Defect Monotonicity, and Boundary Asymptotics)
Let $F_{\mathrm S} : (0, 1) \to (0, \infty)$ be Salmon's spherical Delsarte rate (1.1), and define the **cap-defect function**
$$G_{\mathrm S}(s) := F_{\mathrm S}(s) + \frac{1}{2}\ln(1 - s), \qquad s \in (0, 1).$$
Then for every $\kappa \in (0, 1)$ with $s = s(\kappa) = (K - E)/(\kappa K)$:
1. **(Exact first derivative and strict convexity)** $s : (0, 1) \to (0, 1)$ is a strictly increasing $C^\infty$ diffeomorphism with
   $$\frac{ds}{d\kappa} = \frac{E\bigl(E - \kappa'^2 K\bigr)}{\kappa^2 \kappa'^2 K^2} > 0, \qquad F_{\mathrm S}'\bigl(s(\kappa)\bigr) = \frac{\kappa K(\kappa) K'(\kappa)}{\pi} > 0, \tag{2.5}$$
   and $F_{\mathrm S}$ is strictly convex on $(0, 1)$:
   $$F_{\mathrm S}''\bigl(s(\kappa)\bigr) = \frac{\kappa^2 K^2 \Bigl[\bigl(E - \kappa'^2 K\bigr) K' + K\bigl(K' - E'\bigr)\Bigr]}{\pi E \bigl(E - \kappa'^2 K\bigr)} > 0. \tag{2.6}$$
2. **(Exact cap-defect derivative and global monotonicity)** For all $\kappa \in (0, 1)$,
   $$G_{\mathrm S}'\bigl(s(\kappa)\bigr) = -\frac{K(\kappa)\bigl(E'(\kappa) - \kappa K'(\kappa)\bigr)}{\pi\bigl(1 - s(\kappa)\bigr)} < 0. \tag{2.7}$$
   Consequently, $G_{\mathrm S}(s)$ is strictly decreasing on $(0, 1)$ with $\lim_{s\downarrow 0} G_{\mathrm S}(s) = 0$ and $\lim_{s\uparrow 1} G_{\mathrm S}(s) = \tfrac{1}{2}\ln(e/\pi) = -0.072364942924700\ldots$. In particular, for all $0 \le w < s < 1$,
   $$F_{\mathrm S}(w) + \frac{1}{2}\ln\frac{1 - w}{1 - s} > F_{\mathrm S}(s), \qquad F_{\mathrm S}(s) < -\frac{1}{2}\ln(1 - s). \tag{2.8}$$
3. **(Exact $s \uparrow 1$ essential-singularity / instanton expansion)** As $s \uparrow 1$ ($\theta \to 0^+$),
   $$F_{\mathrm S}(s) = \frac{1}{2}\ln\frac{e}{\pi(1 - s)} + 2\exp\!\left(-\frac{4}{1 - s}\right)\left(1 + O\!\left(\frac{e^{-2/(1-s)}}{1 - s}\right)\right). \tag{2.9}$$
4. **(Exact $s \downarrow 0$ expansion and Kabatiansky–Levenshtein comparison)** As $s \downarrow 0$ ($\theta \to \pi/2^-$),
   $$F_{\mathrm S}(s) = \frac{1}{2} s^2\!\left(\ln\frac{2}{s} + \frac{1}{2}\right) + \frac{3}{8} s^4\!\left(\ln\frac{2}{s} - \frac{1}{12}\right) + O\bigl(s^6\ln(1/s)\bigr), \tag{2.10}$$
   $$R_{\mathrm{KL}}(s) = \frac{1}{2} s^2\!\left(\ln\frac{2}{s} + \frac{1}{2}\right) + \frac{3}{8} s^4\!\left(\ln\frac{2}{s} + \frac{1}{12}\right) + O\bigl(s^6\ln(1/s)\bigr), \tag{2.11}$$
   and hence
   $$R_{\mathrm{KL}}(s) - F_{\mathrm S}(s) = \frac{1}{16} s^4 + O\bigl(s^6\ln(1/s)\bigr). \tag{2.12}$$

*Proof.*

**Part 1.** Differentiating $s(\kappa) = (1 - E/K)/\kappa$ using (2.1):
$$\frac{ds}{d\kappa} = -\frac{K - E}{\kappa^2 K} + \frac{-K(E - K)/\kappa + E(E - \kappa'^2 K)/(\kappa \kappa'^2)}{\kappa K^2} = \frac{E(E - \kappa'^2 K)}{\kappa^2 \kappa'^2 K^2}.$$
Because $E - \kappa'^2 K = \kappa^2 \int_0^{\pi/2} \cos^2 t\, (1 - \kappa^2 \sin^2 t)^{-1/2}\, dt > 0$ for all $\kappa \in (0, 1)$, we have $ds/d\kappa > 0$.

Next, differentiate $F_{\mathrm S}(s(\kappa))$ from (1.1) using (2.1):
$$\frac{dF_{\mathrm S}}{d\kappa} = \frac{E - \kappa'^2 K}{2 \kappa \kappa'^2 K} + \frac{1}{4\kappa} + \frac{1}{2\pi}\left[\frac{E - \kappa'^2 K}{\kappa \kappa'^2}\bigl((1 + \kappa^2)K' - 2E'\bigr) + K\left(2\kappa K' - \frac{(1 + \kappa^2)(E' - \kappa^2 K')}{\kappa \kappa'^2} - \frac{2\kappa(K' - E')}{\kappa'^2}\right)\right].$$
Combine the bracketed terms over the common denominator $2\pi \kappa \kappa'^2 K$ and eliminate $E'$ using Legendre's relation (2.2), $K E' = \frac{\pi}{2} + K K' - K' E$. Every $\pi$-term cancels identically:
$$\frac{dF_{\mathrm S}}{d\kappa} = \frac{E K' \bigl(E - \kappa'^2 K\bigr)}{\pi \kappa \kappa'^2 K}.$$
Dividing by $ds/d\kappa$ yields the remarkably compact identity (2.5):
$$F_{\mathrm S}'\bigl(s(\kappa)\bigr) = \frac{dF_{\mathrm S}/d\kappa}{ds/d\kappa} = \frac{\kappa K K'}{\pi} > 0.$$
Differentiating $\kappa K K' / \pi$ with respect to $\kappa$ using (2.1) and eliminating $E'$ via (2.2) once more:
$$\frac{d}{d\kappa}\!\left(\frac{\kappa K K'}{\pi}\right) = \frac{K K' + \frac{(E - \kappa'^2 K)K'}{\kappa'^2} - \frac{K(E' - \kappa^2 K')}{\kappa'^2}}{\pi} = \frac{(E - \kappa'^2 K)K' + K(K' - E')}{\pi \kappa'^2}.$$
Here both summands are manifestly strictly positive on $(0, 1)$, since $E - \kappa'^2 K > 0$ and $K' - E' = \kappa'^2 \int_0^{\pi/2} \sin^2 t\,(1 - \kappa'^2\sin^2 t)^{-1/2}\, dt > 0$. Dividing by $ds/d\kappa > 0$ gives (2.6), proving $F_{\mathrm S}''(s) > 0$.

**Part 2.** From (2.5),
$$G_{\mathrm S}'\bigl(s(\kappa)\bigr) = \frac{\kappa K K'}{\pi} - \frac{1}{2\bigl(1 - s(\kappa)\bigr)} = \frac{2\kappa K K'\bigl(1 - s(\kappa)\bigr) - \pi}{2\pi\bigl(1 - s(\kappa)\bigr)}.$$
Using $\kappa K\bigl(1 - s(\kappa)\bigr) = \kappa K - (K - E) = E - (1 - \kappa)K$ together with Legendre's relation (2.2) in the form $2 K' E - 2 K K' = \pi - 2 K E'$ gives
$$2\kappa K K'\bigl(1 - s(\kappa)\bigr) - \pi = 2 K'(E - K + \kappa K) - \pi = (\pi - 2 K E') + 2\kappa K K' - \pi = -2 K\bigl(E' - \kappa K'\bigr).$$
Dividing by $2\pi\bigl(1 - s(\kappa)\bigr)$ yields (2.7) identically:
$$G_{\mathrm S}'\bigl(s(\kappa)\bigr) = -\frac{K(\kappa)\bigl(E'(\kappa) - \kappa K'(\kappa)\bigr)}{\pi\bigl(1 - s(\kappa)\bigr)}.$$
By Lemma 2.1, $E'(\kappa) - \kappa K'(\kappa) > 0$ for every $\kappa \in (0, 1)$, so $G_{\mathrm S}'(s) < 0$ everywhere on $(0, 1)$. The limits $\lim_{s\downarrow 0} G_{\mathrm S}(s) = 0$ and $\lim_{s\uparrow 1} G_{\mathrm S}(s) = \tfrac{1}{2}\ln(e/\pi)$ follow immediately from Parts 3 and 4 below. Strict monotonicity of $G_{\mathrm S}$ gives $G_{\mathrm S}(w) > G_{\mathrm S}(s)$ for all $0 \le w < s < 1$ (with $G_{\mathrm S}(0) = 0$), which rearranges directly to (2.8).

**Part 3.** Let $m' = \kappa'^2 = 1 - \kappa^2 \downarrow 0$ and set $U := \ln(16 / m') \to \infty$. The standard complete elliptic integral expansions as $m' \downarrow 0$ (DLMF §19.5, §19.12) are
$$K = \frac{U}{2} + \frac{m'}{4}\!\left(\frac{U}{2} - 1\right) + \frac{9 m'^2}{64}\!\left(\frac{U}{2} - \frac{7}{6}\right) + O(m'^3 U),$$
$$E = 1 + \frac{m'}{2}\!\left(\frac{U}{2} - \frac{1}{2}\right) + \frac{3 m'^2}{16}\!\left(\frac{U}{2} - \frac{13}{12}\right) + O(m'^3 U),$$
$$K' = \frac{\pi}{2}\!\left(1 + \frac{m'}{4} + \frac{9 m'^2}{64} + O(m'^3)\right), \qquad E' = \frac{\pi}{2}\!\left(1 - \frac{m'}{4} - \frac{3 m'^2}{64} + O(m'^3)\right).$$
Substituting into $1 - s = \frac{E - (1 - \sqrt{1 - m'})K}{\sqrt{1 - m'}\, K}$ gives
$$1 - s = \frac{2}{U} + \frac{m'}{U^2} + O(m'^2),$$
$$K(1 - s) = \frac{E - (1 - \sqrt{1 - m'})K}{\sqrt{1 - m'}} = 1 + \frac{m'}{4} - \frac{m'^2 U}{32} + \frac{11 m'^2}{64} + O(m'^3 U).$$
Expanding each term of
$$G_{\mathrm S}\bigl(s(m')\bigr) - \frac{1}{2}\ln\frac{e}{\pi} = \frac{1}{2}\ln\bigl(K(1 - s)\bigr) + \frac{1}{8}\ln(1 - m') + \frac{K\bigl((2 - m')K' - 2 E'\bigr)}{2\pi}$$
through order $m'^2$ yields:
- $\frac{1}{2}\ln\bigl(K(1 - s)\bigr) = \frac{m'}{8} - \frac{m'^2 U}{64} + \frac{9 m'^2}{128} + O(m'^3 U)$,
- $\frac{1}{8}\ln(1 - m') = -\frac{m'}{8} - \frac{m'^2}{16} + O(m'^3)$,
- $(2 - m')K' - 2 E' = \frac{\pi}{16} m'^2 + O(m'^3)$, so $\frac{K((2 - m')K' - 2 E')}{2\pi} = \frac{m'^2 U}{64} + O(m'^3 U)$.

Adding these three expansions, **both** the $O(m')$ terms **and** the $O(m'^2 U)$ terms cancel identically, leaving
$$G_{\mathrm S}\bigl(s(m')\bigr) - \frac{1}{2}\ln\frac{e}{\pi} = \left(\frac{9}{128} - \frac{8}{128}\right) m'^2 + O(m'^3 U) = \frac{m'^2}{128} + O(m'^3 U). \tag{2.13}$$
  Finally, inverting $1 - s = \frac{2}{U} + \frac{m'}{U^2} + O(m'^2)$ gives $U = \frac{2}{1 - s} + \frac{m'}{2} + O(m'^2 U^2)$, so $m' = 16 e^{-U} = 16 e^{-2/(1-s)}\bigl(1 + O(e^{-2/(1-s)})\bigr)$, and substituting into (2.13) yields $\frac{m'^2}{128} = 2 e^{-4/(1-s)}\bigl(1 + O((1-s)^{-1} e^{-2/(1-s)})\bigr)$, proving (2.9).

**Part 4.** Let $\kappa \downarrow 0$ and write $L := \ln(4/\kappa)$. Using the standard expansions of $K(\kappa), E(\kappa), K'(\kappa), E'(\kappa)$ through $O(\kappa^6 L)$:
$$K = \frac{\pi}{2}\!\left(1 + \frac{\kappa^2}{4} + \frac{9\kappa^4}{64} + O(\kappa^6)\right), \qquad E = \frac{\pi}{2}\!\left(1 - \frac{\kappa^2}{4} - \frac{3\kappa^4}{64} + O(\kappa^6)\right),$$
$$K' = L + \frac{\kappa^2}{4}(L - 1) + \frac{9\kappa^4}{64}\!\left(L - \frac{7}{6}\right) + O(\kappa^6 L), \qquad E' = 1 + \frac{\kappa^2}{2}\!\left(L - \frac{1}{2}\right) + \frac{3\kappa^4}{16}\!\left(L - \frac{13}{12}\right) + O(\kappa^6 L).$$
Substituting into $s(\kappa) = (K - E)/(\kappa K)$ gives
$$s(\kappa) = \frac{\kappa}{2} + \frac{\kappa^3}{16} + \frac{\kappa^5}{32} + O(\kappa^7) \iff \kappa(s) = 2s - s^3 - \frac{1}{2} s^5 + O(s^7),$$
whence $L = \ln(4/\kappa) = \ln(2/s) + \tfrac{1}{2} s^2 + \tfrac{3}{8} s^4 + O(s^6)$. Substituting into (1.1) yields
$$F_{\mathrm S}\bigl(s(\kappa)\bigr) = \kappa^2\!\left(\frac{L}{8} + \frac{1}{16}\right) + \kappa^4\!\left(\frac{7 L}{128} - \frac{1}{512}\right) + O(\kappa^6 L) = \frac{1}{2} s^2\!\left(\ln\frac{2}{s} + \frac{1}{2}\right) + \frac{3}{8} s^4\!\left(\ln\frac{2}{s} - \frac{1}{12}\right) + O\bigl(s^6\ln(1/s)\bigr).$$
Meanwhile, for $s < s_{\mathrm{KL}}^* \approx 0.45403062$, the cap-reduction minimization in $R_{\mathrm{KL}}(s)$ is attained at $t = s$ (since $\frac{d}{dt}[H_{\mathrm{Bose}}(a(t)) + \tfrac{1}{2}\ln(1-t)] < 0$ on $(0, s_{\mathrm{KL}}^*)$), so $R_{\mathrm{KL}}(s) = H_{\mathrm{Bose}}(a)$ with $a = \frac{1}{2}\bigl((1 - s^2)^{-1/2} - 1\bigr) = \frac{s^2}{4} + \frac{3 s^4}{16} + O(s^6)$. Expanding $(1 + a)\ln(1 + a) - a\ln a$ directly yields (2.11), and subtracting (2.10) from (2.11) gives (2.12). $\square$

---

## 3. Theorem 2: Asymptotic Exponential No-Go Barrier for Musin / Barg–Musin Extended Delsarte and Slice-Weighted LP

In dimension $d = 4$, Musin resolved the kissing number problem $\tau_4 = 24 < 25.5585 = D_{\mathbb S}(4, 1/2)$ by relaxing the Delsarte nonpositivity condition $f(t) \le 0$ on $[-1, s]$ to $[-\cos\phi, s]$ and bounding the positive contribution in the antipodal cap $\mathrm{Cap}(-e, \phi)$ via cap codes [Musin 2008; Barg–Musin 2007, `arXiv:math/0606734`, Theorem 4.1]. Specifically, for any $\phi \in (0, \pi/2]$ and any admissible $f(t) = 1 + \sum_{k=1}^D a_k P_k^d(t)$ ($a_k \ge 0$) satisfying $f(t) \le 0$ on $[-\cos\phi, s]$,
$$A(d, \arccos s) \le h_{\max}(d, \arccos s, \phi, f) := \max\left\{ f(1) + \sum_{j=1}^m f(\langle -e, y_j \rangle) : \{y_1, \dots, y_m\} \subset \mathrm{Cap}(e, \phi) \text{ is a } (\arccos s)\text{-code} \right\}.$$
Let $M_{\mathrm{BM}}(d, s, \phi) := \inf_f h_{\max}(d, \arccos s, \phi, f)$ denote the optimal Barg–Musin extended Delsarte bound over all admissible $f$ with $f \le 0$ on $[-\cos\phi, s]$.

### Lemma 3.1 (Sub-Half Positive-Mass Barrier)
Fix $s \in (0, 1)$ and $R \in [0, F_{\mathrm S}(s))$. Then there exists $d_0 = d_0(s, R)$ such that for all $d \ge d_0$, no admissible polynomial $g(t) = 1 + \sum_{k=1}^D a_k P_k^d(t)$ ($a_k \ge 0$) can simultaneously satisfy
$$g(1) \le e^{d R} \qquad \text{and} \qquad \int_{-1}^s g^+(t)\, d\nu_d(t) < \frac{1}{2}. \tag{3.1}$$

*Proof.* Following Salmon (`arXiv:2610.21263`, Section 3), set $M(g) := \int_{-1}^1 |g(t)|\, d\nu_d(t) \ge \bigl|\int_{-1}^1 g(t)\, d\nu_d(t)\bigr| = 1$ and $R(g) := \frac{1}{d}\ln(g(1) / M(g))$. The hypothesis $g(1) \le e^{d R}$ together with $M(g) \ge 1$ implies $R(g) \le R$. By orthogonality of $P_k^d$ ($k \ge 1$) to $P_0^d = 1$, we have $\int_{-1}^1 g\, d\nu_d = 1$, and therefore
$$\int_{-1}^1 g^+(t)\, d\nu_d(t) = \frac{1}{2}\int_{-1}^1 \bigl(|g(t)| + g(t)\bigr)\, d\nu_d(t) = \frac{M(g) + 1}{2}.$$
Note that this identity uses only $a_0 = 1$, not nonpositivity on $[-1, s]$. Splitting the integral at $s$ and applying the second inequality in (3.1) yields
$$\int_s^1 |g(t)|\, d\nu_d(t) \ge \int_s^1 g^+(t)\, d\nu_d(t) = \frac{M(g) + 1}{2} - \int_{-1}^s g^+(t)\, d\nu_d(t) > \frac{M(g)}{2}. \tag{3.2}$$
On the other hand, Salmon's Tilted Mass Concentration Lemma (`arXiv:2610.21263`, Lemma 3.1) uses only admissibility ($a_k \ge 0$) and $R(g) \le R$ (not sign constraints on $[-1, s]$): for every $\sigma > 0$,
$$\int_s^1 |g(t)|\, d\nu_d(t) \le M(g)\, e^{d(q_{d, R}(\sigma) - s\sigma)}. \tag{3.3}$$
Because $R < F_{\mathrm S}(s)$, Salmon's elliptic obstacle theorem and asymptotic Fourier bound (`arXiv:2610.21263`, Lemma 3.5 and Theorem 4.8) give $c(R) = \inf_{\sigma > 0} m_R(\sigma)/\sigma < s$, so there exists $\sigma > 0$ such that $\limsup_{d\to\infty} q_{d, R}(\sigma) \le m_R(\sigma) < s\sigma$. Thus for all $d \ge d_0(s, R)$, $q_{d, R}(\sigma) + \frac{\ln 2}{d} \le s\sigma$, so (3.3) yields $\int_s^1 |g(t)|\, d\nu_d(t) \le M(g)/2$, contradicting (3.2). $\square$

### Theorem 2 (Asymptotic Exponential No-Go Barrier for Extended Delsarte Methods at Fixed Angles)
Fix $s \in (0, 1)$, and define the critical cap cosine
$$c_{\mathrm{SW}}(s) := \sqrt{\frac{1 - s^2 - e^{-2 F_{\mathrm S}(s)}}{2(1 - s) - e^{-2 F_{\mathrm S}(s)}}} \in \bigl(0, \sqrt{s}\bigr). \tag{3.4}$$
1. **(Unconditional Barg–Musin Barrier)** For every $\phi \in (0, \pi/2)$ with $\cos\phi > c_{\mathrm{SW}}(s)$ (which strictly contains the entire Rankin range $\cos\phi \ge \sqrt{s}$, including Musin's kissing cap $\phi = \pi/4$ at $s = 1/2$),
   $$\lim_{d\to\infty} \frac{1}{d}\ln M_{\mathrm{BM}}(d, s, \phi) = F_{\mathrm S}(s). \tag{3.5}$$
2. **(Universal Slice-Weighted LP Barrier on All of $[-1, s]$)** For any admissible $g$ (with no sign constraint anywhere on $[-1, s]$) and any partition $-1 = u_0 < u_1 < \dots < u_L = s$ of $[-1, s]$ with mesh $\max_j (u_j - u_{j-1}) \le \delta_d \to 0$ and polynomial cardinality $L = L(d) = d^{O(1)}$, define the slice-weighted LP upper bound
   $$B_{\mathrm{slice}}(d, s; g) := g(1) + \sum_{j=1}^L \left(\sup_{u \in [u_{j-1}, u_j]} g^+(u)\right) D_{\mathbb S}\!\left(d - 1,\ \sup_{u, v \in [u_{j-1}, u_j]} \frac{s - u v}{\sqrt{(1 - u^2)(1 - v^2)}}\right)$$
   (where $D_{\mathbb S}(d - 1, w) := 1$ if $w \le -1$, and for $u = -1$ the singleton slice contributes $g^+(-1)$). Then
   $$\lim_{d\to\infty} \frac{1}{d}\ln \inf_{g \text{ admissible}} B_{\mathrm{slice}}(d, s; g) = F_{\mathrm S}(s). \tag{3.6}$$

*Proof.*

Since every Delsarte-feasible polynomial satisfies $M_{\mathrm{BM}}(d, s, \phi) \le D_{\mathbb S}(d, s)$ and $\inf_g B_{\mathrm{slice}}(d, s; g) \le D_{\mathbb S}(d, s)$, the upper bound $\limsup \le F_{\mathrm S}(s)$ follows from Salmon's theorem. We prove the matching lower bound $\liminf \ge F_{\mathrm S}(s)$ for both parts.

First check that $c_{\mathrm{SW}}(s)$ in (3.4) is well-defined and lies strictly in $(0, \sqrt{s})$. By the Chabauty–Shannon–Wyner lower bound and Salmon's strict inequality $F_{\mathrm S}(s) > -\tfrac{1}{2}\ln(1 - s^2)$ (since $R_{\mathrm{CSW}}(s) < F_{\mathrm S}(s)$ on $(0, 1)$), we have $E_2 := e^{-2 F_{\mathrm S}(s)} < 1 - s^2$. By (2.8) of Theorem 1, $F_{\mathrm S}(s) < -\tfrac{1}{2}\ln(1 - s)$, so $E_2 > 1 - s$. Therefore $0 < 1 - s^2 - E_2 < 1 - s^2 - (1 - s) = s(1 - s)$, while $2(1 - s) - E_2 > 2(1 - s) - (1 - s^2) = (1 - s)^2 > 0$, and
$$c_{\mathrm{SW}}(s)^2 = \frac{1 - s^2 - E_2}{2(1 - s) - E_2} < \frac{1 - s^2 - E_2}{2(1 - s) - E_2} \Big|_{\text{compare with } s}: \quad s\bigl(2(1-s) - E_2\bigr) - (1 - s^2 - E_2) = (1 - s)(E_2 - (1 - s)) > 0.$$
Hence $0 < c_{\mathrm{SW}}(s) < \sqrt{s}$.

**Part 1.** Fix $c := \cos\phi \in (c_{\mathrm{SW}}(s), 1)$ and suppose for contradiction that for some $R < F_{\mathrm S}(s)$ and infinitely many $d$, there exists an admissible $g$ with $g \le 0$ on $[-c, s]$ and $h_{\max}(d, \arccos s, \phi, g) \le e^{d R}$. Taking the empty cap code gives $g(1) \le h_{\max} \le e^{d R}$. For any $u \in (-1, -c]$, let $w(u) := \frac{s - u^2}{1 - u^2}$ and $w^+(u) := \max(0, w(u))$. Any spherical $(\arccos w(u))$-code $\{\zeta_1, \dots, \zeta_m\} \subset S^{d-2}$ lifts to the latitude $(\arccos s)$-code $y_j = (-u)e + \sqrt{1 - u^2}\,\zeta_j \in \mathrm{Cap}(e, \phi)$ with $\langle -e, y_j \rangle = u$ for every $j$. Therefore
$$e^{d R} \ge h_{\max}(d, \arccos s, \phi, g) \ge g(1) + A\bigl(d - 1, \arccos w(u)\bigr)\, g^+(u) \ge A\bigl(d - 1, \arccos w(u)\bigr)\, g^+(u). \tag{3.7}$$
For every $\psi \in (0, \pi/2]$ and $d \ge 4$, the normalized cap area on $S^{d-2}$ obeys the uniform upper bound
$$s_{d-1}(\psi) = c_{d-1}\int_0^\psi \sin^{d-3} x\, dx \le c_{d-1} \frac{\pi}{2}\sin^{d-3}\psi \le \frac{\sqrt{\pi d}}{2} \sin^{d-3}\psi,$$
since $c_{d-1} = \frac{\Gamma((d-1)/2)}{\sqrt{\pi}\Gamma((d-2)/2)} \le \sqrt{d/\pi}$ for all $d \ge 4$. By the Chabauty–Shannon–Wyner covering bound (and $A \ge 1$ for $w(u) \le 0$), for every $u \in (-1, -c]$,
$$A\bigl(d - 1, \arccos w(u)\bigr) \ge \frac{2}{\sqrt{\pi d}}\bigl(1 - w^+(u)^2\bigr)^{-(d-3)/2}.$$
Substituting into (3.7) and multiplying by the density $\omega_d(u) = c_d (1 - u^2)^{(d-3)/2} \le \sqrt{d}\,(1 - u^2)^{(d-3)/2}$ yields
$$g^+(u)\,\omega_d(u) \le \frac{\sqrt{\pi}\, d}{2}\, e^{d R} \Bigl[(1 - u^2)\bigl(1 - w^+(u)^2\bigr)\Bigr]^{(d-3)/2}, \qquad \forall u \in (-1, -c]. \tag{3.8}$$
Now evaluate $Q_s(u) := (1 - u^2)\bigl(1 - w^+(u)^2\bigr)$ on $[-1, -c]$:
- If $|u| \ge \sqrt{s}$, then $w^+(u) = 0$ and $Q_s(u) = 1 - u^2 \le 1 - \max(c^2, s)$.
- If $c \le |u| < \sqrt{s}$, then $1 - w(u)^2 = \frac{(1 - s)(1 + s - 2u^2)}{(1 - u^2)^2}$, so
  $$Q_s(u) = \frac{(1 - s)(1 + s - 2 u^2)}{1 - u^2} = (1 - s)\!\left(2 - \frac{1 - s}{1 - u^2}\right),$$
  which is strictly decreasing in $u^2 \in [0, s]$ from $1 - s^2$ down to $1 - s$.
Thus on $[-1, -c]$, $Q_s(u)$ attains its global maximum at $u = -c$:
$$\max_{u \in [-1, -c]} Q_s(u) = Q_s(-c) = \begin{cases} 1 - c^2, & c \ge \sqrt{s}, \\ \dfrac{(1 - s)(1 + s - 2c^2)}{1 - c^2}, & c_{\mathrm{SW}}(s) < c < \sqrt{s}. \end{cases}$$
In both cases, because $c > c_{\mathrm{SW}}(s)$, we have $Q_s(-c) < e^{-2 F_{\mathrm S}(s)}$, i.e., $R_{\mathrm{crit}}(s, c) := -\tfrac{1}{2}\ln Q_s(-c) > F_{\mathrm S}(s) > R$. Integrating (3.8) over $[-1, -c]$ (which has Lebesgue measure $1 - c < 1$) gives
$$\int_{-1}^s g^+(u)\, d\nu_d(u) = \int_{-1}^{-c} g^+(u)\,\omega_d(u)\, du \le \frac{\sqrt{\pi}\, d}{2}\, e^{3 R_{\mathrm{crit}}(s, c)} \exp\!\Bigl(-d\bigl(R_{\mathrm{crit}}(s, c) - R\bigr)\Bigr) \xrightarrow{d\to\infty} 0.$$
For large $d$, this is strictly less than $1/2$, contradicting Lemma 3.1.

**Part 2.** Fix $R < F_{\mathrm S}(s)$ and suppose $B_{\mathrm{slice}}(d, s; g) \le e^{d R}$ along a sequence $d \to \infty$. Then $g(1) \le e^{d R}$, and on each strip $I_j = [u_{j-1}, u_j]$ of width $\le \delta_d \to 0$,
$$\sup_{u \in I_j} g^+(u) \le \frac{e^{d R}}{D_{\mathbb S}(d - 1, w_j)}, \qquad w_j := \sup_{u, v \in I_j} \frac{s - u v}{\sqrt{(1 - u^2)(1 - v^2)}} \ge w(u_j^*),$$
for any $u_j^* \in I_j$. Note that $D_{\mathbb S}(d - 1, w)$ is nondecreasing in $w$. By Salmon's uniform lower bound (`arXiv:2610.21263`, Theorem 1.1; monotonicity of $D_{\mathbb S}$ and $F_{\mathrm S}$ immediately implies uniform convergence on compact subsets of $[0, s]$ by a finite $\eta$-net of thresholds), for every $\varepsilon > 0$ and all sufficiently large $d$,
$$D_{\mathbb S}(d - 1, w_j) \ge \exp\!\Bigl(d\bigl[F_{\mathrm S}^+\bigl(w(u)\bigr) - \varepsilon\bigr]\Bigr) \qquad \forall u \in I_j,$$
where $F_{\mathrm S}^+(w) := F_{\mathrm S}(w)$ for $w > 0$ and $0$ for $w \le 0$. Multiplying by $\nu_d(I_j) \le \sqrt{d}\, \delta_d\, \sup_{u \in I_j} (1 - u^2)^{(d-3)/2}$ and summing over $j = 1, \dots, L(d)$ gives
$$\int_{-1}^s g^+(u)\, d\nu_d(u) \le L(d)\sqrt{d}\, \sup_{u \in [-1, s]} \exp\!\Bigl(d\bigl[R + \varepsilon - \Psi_s(u)\bigr] + O(1)\Bigr), \qquad \Psi_s(u) := F_{\mathrm S}^+\bigl(w(u)\bigr) - \frac{1}{2}\ln(1 - u^2).$$
Now evaluate $\Psi_s(u)$ across $u \in [-1, s]$ using Theorem 1(b):
- For $|u| < \sqrt{s}$: $w = \frac{s - u^2}{1 - u^2} \in (0, s]$ satisfies $1 - u^2 = \frac{1 - s}{1 - w}$, so
  $$\Psi_s(u) = F_{\mathrm S}(w) + \frac{1}{2}\ln\frac{1 - w}{1 - s} \ge F_{\mathrm S}(s),$$
  with equality if and only if $u = 0$, by (2.8).
- For $|u| \ge \sqrt{s}$: $w(u) \le 0$, so by (2.8),
  $$\Psi_s(u) = -\frac{1}{2}\ln(1 - u^2) \ge -\frac{1}{2}\ln(1 - s) > F_{\mathrm S}(s).$$
Hence $\inf_{u \in [-1, s]} \Psi_s(u) = F_{\mathrm S}(s)$. Choosing $\varepsilon = \tfrac{1}{2}(F_{\mathrm S}(s) - R) > 0$ gives $\int_{-1}^s g^+(u)\, d\nu_d(u) \le L(d)\sqrt{d}\, e^{-d(F_{\mathrm S}(s) - R)/2 + O(1)} \to 0 < 1/2$, contradicting Lemma 3.1. $\square$

### Numerical Table of Certified Rates and Unconditional Barg–Musin Thresholds

| $s = \cos\theta$ | $\theta$ (deg) | $R_{\mathrm{CSW}}(s)$ | $F_{\mathrm S}(s)$ | $R_{\mathrm{KL}}(s)$ | $G_{\mathrm S}(s) - \tfrac{1}{2}\ln(e/\pi)$ | $2 e^{-4/(1-s)}$ | $c_{\mathrm{SW}}(s)$ | $\phi_{\mathrm{SW}}$ (deg) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.05$ | $87.1340$ | $0.00125157$ | $0.00524457$ | $0.00524496$ | $5.1963\times 10^{-2}$ | $2.9677\times 10^{-2}$ | $0.093353$ | $84.6434$ |
| $0.10$ | $84.2608$ | $0.00502517$ | $0.01758891$ | $0.01759504$ | $3.7274\times 10^{-2}$ | $2.3487\times 10^{-2}$ | $0.171569$ | $80.1209$ |
| $0.25$ | $75.5225$ | $0.03226926$ | $0.08370753$ | $0.08393636$ | $1.2231\times 10^{-2}$ | $9.6559\times 10^{-3}$ | $0.374309$ | $68.0184$ |
| $0.50$ | $60.0000$ | $0.14384104$ | $0.27490280$ | $0.27791336$ | $6.9415\times 10^{-4}$ | $6.7093\times 10^{-4}$ | $0.639450$ | $50.2491$ |
| $0.75$ | $41.4096$ | $0.41333929$ | $0.62078246$ | $0.62448696$ | $2.2508\times 10^{-7}$ | $2.2507\times 10^{-7}$ | $0.838980$ | $32.9674$ |
| $0.90$ | $25.8419$ | $0.83036560$ | $1.07892760$ | $1.08263232$ | $8.4967\times 10^{-18}$ | $8.4967\times 10^{-18}$ | $0.938912$ | $20.1304$ |
| $0.95$ | $18.1949$ | $1.16395145$ | $1.42550119$ | $1.42920591$ | $3.6097\times 10^{-35}$ | $3.6097\times 10^{-35}$ | $0.969937$ | $14.0848$ |

---

## 4. Theorem 3: Exact Closed-Form Infinite-Degree Delsarte LP in the Near-Orthogonal Regime

We now turn to the near-orthogonal mesoscopic regime $s = c\, d^{-\alpha}$ ($\alpha \in (\tfrac{1}{2}, 1]$), where the behavior of extended Delsarte / three-point bounds inverts completely.

### Lemma 4.1 (Uniform Degree-$\ge 4$ Laplace Bound for Gegenbauer Polynomials)
For every $d \ge 3$, every integer $k \ge 4$, and every $t \in [-1, 1]$,
$$|P_k^d(t)| \le \Phi_4^d(t) := t^4 + \frac{2 t^2(1 - t^2)}{d - 1} + \frac{3(1 - t^2)^2}{(d - 1)(d + 1)}. \tag{4.1}$$

*Proof.* Recall Laplace's integral representation of the normalized Gegenbauer polynomial $P_k^d(t)$ for $d \ge 3$ (e.g., DLMF 18.10.4):
$$P_k^d(t) = \frac{\int_0^\pi \bigl(t + i\sqrt{1 - t^2}\cos\varphi\bigr)^k \sin^{d-3}\varphi\, d\varphi}{\int_0^\pi \sin^{d-3}\varphi\, d\varphi}.$$
Since $\bigl|t + i\sqrt{1 - t^2}\cos\varphi\bigr|^2 = t^2 + (1 - t^2)\cos^2\varphi \in [0, 1]$, its $k/2$-th power is nonincreasing in $k$. Hence for every $k \ge 4$,
$$|P_k^d(t)| \le \frac{\int_0^\pi \bigl(t^2 + (1 - t^2)\cos^2\varphi\bigr)^2 \sin^{d-3}\varphi\, d\varphi}{\int_0^\pi \sin^{d-3}\varphi\, d\varphi}.$$
Using the exact Beta-integral moments $\mathbb E[\cos^2\varphi] = \frac{1}{d - 1}$ and $\mathbb E[\cos^4\varphi] = \frac{3}{(d - 1)(d + 1)}$ with respect to the density proportional to $\sin^{d-3}\varphi$ on $[0, \pi]$ (verified by $B(\tfrac{3}{2}, \tfrac{d-2}{2})/B(\tfrac{1}{2}, \tfrac{d-2}{2}) = \frac{1}{d-1}$ and $B(\tfrac{5}{2}, \tfrac{d-2}{2})/B(\tfrac{1}{2}, \tfrac{d-2}{2}) = \frac{3}{(d-1)(d+1)}$) yields (4.1). $\square$

### Theorem 3 (Exact Closed-Form Infinite-Degree Delsarte LP Optimum)
For any $d \ge 3$ and $s \in (0, d^{-1/2})$, define
$$b^* := \frac{1 + s}{d s + 1} \in (0, 1), \qquad x_b := \frac{(1 - s)(d s + 1)^3}{(1 + 2s + d s^2)(1 - d s^2)} > 0, \qquad x_s := \frac{(d - 1)\bigl(2 + (d + 1)s\bigr)}{(1 + 2s + d s^2)(1 - d s^2)} > 0.$$
1. **(Universal degree-3 upper bound)** For all $d \ge 3$ and all $s \in (0, d^{-1/2})$,
   $$D_{\mathbb S}(d, s) \le \frac{d(1 - s)\bigl(2 + (d + 1)s\bigr)}{1 - d s^2}. \tag{4.2}$$
2. **(Exact finite-$d$ infinite-degree equality)** Whenever $(d, s)$ satisfies the single rational inequality
   $$\mathcal L(d, s) := x_b\, \Phi_4^d(-b^*) + x_s\, \Phi_4^d(s) \le 1, \tag{4.3}$$
   equality holds identically in (4.2) for the **infinite-degree** Delsarte linear program:
   $$D_{\mathbb S}(d, s) = \frac{d(1 - s)\bigl(2 + (d + 1)s\bigr)}{1 - d s^2}. \tag{4.4}$$
3. **(Exact infinite family at $s = 1/d$)** For **every integer $d \ge 25$**, (4.3) holds strictly and
   $$D_{\mathbb S}\!\left(d, \frac{1}{d}\right) = 3d + 1 \qquad \text{identically}. \tag{4.5}$$
4. **(Asymptotics across the mesoscopic regime)** For every fixed $c > 0$:
   - at $s = c/d$, condition (4.3) holds for all sufficiently large $d$, and $\lim_{d\to\infty} D_{\mathbb S}(d, c/d)/d = 2 + c$;
   - for every fixed $\alpha \in (\tfrac{1}{2}, 1)$ at $s = c\, d^{-\alpha}$, condition (4.3) holds for all sufficiently large $d$, and
     $$D_{\mathbb S}(d, c\, d^{-\alpha}) = (1 + o(1))\, c\, d^{2 - \alpha}. \tag{4.6}$$

*Proof.*

**Part 1 (Dual polynomial).** Consider the degree-3 polynomial $f(t) = (t - s)(t + b^*)^2$, which satisfies $f(t) \le 0$ for all $t \in [-1, s]$. Using the exact identities
$$P_0^d(t) = 1, \qquad P_1^d(t) = t, \qquad t^2 = \frac{d - 1}{d} P_2^d(t) + \frac{1}{d} P_0^d(t), \qquad t^3 = \frac{d - 1}{d + 2} P_3^d(t) + \frac{3}{d + 2} P_1^d(t),$$
we expand $f(t) = \sum_{k=0}^3 a_k P_k^d(t)$ with:
- $a_3 = \frac{d - 1}{d + 2} > 0$,
- $a_2 = \frac{d - 1}{d}(2 b^* - s) = \frac{(d - 1)(2 + s - d s^2)}{d(d s + 1)} > 0$ (since $d s^2 < 1$),
- $a_0 = \frac{2 b^* - s}{d} - s(b^*)^2 = \frac{(1 - d s^2)(2 + (d + 1)s)}{d(d s + 1)^2} > 0$ (since $d s^2 < 1$),
- $a_1 = \frac{3}{d + 2} + (b^*)^2 - 2 b^* s$. Writing $x := d s^2 \in (0, 1)$, an exact algebraic identity gives
  $$(d + 2)(d s + 1)^2 a_1 = d(1 + x) + \left(5 - 5x - \frac{2x}{d}\right) + d s\left(6 - 2x - \frac{4x}{d}\right).$$
  For every $d \ge 3$ and $x \in (0, 1)$, we have $d(1 + x) > d \ge 3$, $5 - 5x - 2x/d > -2/3$, and $6 - 2x - 4x/d > 8/3 > 0$, so $a_1 > 0$ unconditionally.
Thus $f / a_0$ is Delsarte-feasible at threshold $s$, and
$$\frac{f(1)}{a_0} = \frac{(1 - s)(1 + b^*)^2}{a_0} = \frac{(1 - s)\bigl(\frac{2 + (d + 1)s}{d s + 1}\bigr)^2}{\frac{(1 - d s^2)(2 + (d + 1)s)}{d(d s + 1)^2}} = \frac{d(1 - s)\bigl(2 + (d + 1)s\bigr)}{1 - d s^2},$$
proving (4.2).

**Part 2 (Primal 2-atom measure).** Consider the nonnegative 2-atom Borel measure $x = x_b \delta_{-b^*} + x_s \delta_s$ on $[-1, s]$. Note that $b^* + s = \frac{1 + 2s + d s^2}{d s + 1}$ and $1 - b^* d s = \frac{1 - d s^2}{d s + 1}$, so
$$x_b = \frac{(1 - s)(d s + 1)}{(b^* + s)(1 - b^* d s)}, \qquad x_s = \frac{(b^* + 1)(b^* d - 1)}{(b^* + s)(1 - b^* d s)}.$$
Direct rational algebra shows that $1 + x_b P_k^d(-b^*) + x_s P_k^d(s) = 0$ identically for $k = 1, 2, 3$! (Specifically, solving $k = 1, 2$ for $(x_b, x_s)$ yields the above expressions for any $b$, and the $k = 3$ value factors as $\frac{(b+1)(d+2)(1-s)(1 + s - b(ds+1))}{(d-1)(1 - bds)}$, which vanishes identically at $b = b^* = \frac{1+s}{ds+1}$.) For every integer $k \ge 4$, Lemma 4.1 and condition (4.3) give
$$1 + x_b P_k^d(-b^*) + x_s P_k^d(s) \ge 1 - x_b |P_k^d(-b^*)| - x_s |P_k^d(s)| \ge 1 - \mathcal L(d, s) \ge 0.$$
Hence $x$ is primal-feasible for the **infinite-degree** Delsarte LP, and its objective value is
$$1 + x_b + x_s = \frac{d(b^* + 1)(1 - s)}{1 - b^* d s} = \frac{d(1 - s)\bigl(2 + (d + 1)s\bigr)}{1 - d s^2},$$
matching (4.2) identically and establishing (4.4).

**Part 3.** At $s = 1/d$, we have $b^* = \frac{d + 1}{2d}$, $x_b = \frac{8 d}{d + 3}$, $x_s = \frac{d(3d + 1)}{d + 3}$, and the right-hand side of (4.4) simplifies identically to $3d + 1$. Writing $d = 25 + m$ ($m \ge 0$), direct rational expansion gives
$$1 - \mathcal L\!\left(d, \frac{1}{d}\right) = \frac{m^6 + 128 m^5 + 6559 m^4 + 168440 m^3 + 2177416 m^2 + 11577056 m + 4166400}{2 d^3(d - 1)(d + 1)(d + 3)} > 0$$
for every $m \ge 0$ (all numerator coefficients are strictly positive integers), proving (4.5) for all $d \ge 25$.

**Part 4.** For $s = c/d$ ($c > 0$ fixed), $b^* = \frac{1}{1 + c} + O(d^{-1})$, $x_b = (1 + c)^3 + O(d^{-1})$, $x_s = (2 + c)d + O(1)$, so $\Phi_4^d(-b^*) = (1 + c)^{-4} + O(d^{-1})$ and $\Phi_4^d(s) = O(d^{-2})$. Hence $\mathcal L(d, c/d) = \frac{1}{1 + c} + O(d^{-1}) < 1$ for all sufficiently large $d$, giving $D_{\mathbb S}(d, c/d) = (2 + c)d + O(1)$. For $s = c\, d^{-\alpha}$ ($\alpha \in (\tfrac{1}{2}, 1)$), $b^* = c^{-1} d^{\alpha - 1}(1 + o(1))$, $x_b = c^3 d^{3 - 3\alpha}(1 + o(1))$, $x_s = c d^{2 - \alpha}(1 + o(1))$, so
$$x_b \Phi_4^d(-b^*) = O\bigl(d^{\alpha - 1} + d^{-\alpha} + d^{1 - 3\alpha}\bigr) \to 0, \qquad x_s \Phi_4^d(s) = O\bigl(d^{2 - 5\alpha} + d^{1 - 3\alpha} + d^{-\alpha}\bigr) \to 0.$$
Thus $\mathcal L(d, c\, d^{-\alpha}) \to 0 < 1$, so (4.4) holds for all sufficiently large $d$ and gives (4.6). $\square$

---

## 5. Theorem 4: Sharp Regime Inversion — Local 3-Point Musin–Gram Collapse and Polynomial-Factor Separation

Whereas Theorem 2 shows that Musin's extended Delsarte method cannot improve the two-point Delsarte exponential rate at fixed $s \in (0, 1)$, in the near-orthogonal regime $s = o(d^{-2/3})$ a **degree-2** Musin polynomial coupled with the **local $k = 1$ Bachoc–Vallentin Gram inequality** collapses $D_{\mathbb S}(d, s)$ all the way down to $(2 + o(1))d$.

### Theorem 4 (Local 3-Point Musin–Gram Bound and Polynomial-Factor Separation from Delsarte LP)
1. **(Closed-form finite-$d$ local 3-point bound)** For every $d \ge 2$ and every $s \in (0, d^{-2/3})$,
   $$A(d, \arccos s) \le \inf_{b \in (\sqrt{s},\, \min(1, \frac{1}{d s}))} \frac{d(1 - s)}{1 - d s b}\left[2 + s + \frac{(1 - b + s)\, s}{b^2 - s}\right]. \tag{5.1}$$
   In particular, choosing $b = (2/d)^{1/3}$ gives, for every $s \in (0, \tfrac{1}{2} d^{-2/3})$,
   $$A(d, \arccos s) \le B_4(d, s) := \frac{d(1 - s)}{1 - 2^{1/3} d^{2/3} s}\left[2 + s + \frac{\bigl(1 - (2/d)^{1/3} + s\bigr) s}{(2/d)^{2/3} - s}\right] = 2d + O\bigl(d^{5/3} s\bigr), \tag{5.2}$$
   recovering Balla's sharp $(2 + o(1))d$ asymptotic regime (`arXiv:2305.19047`) for $s = o(d^{-2/3})$.
2. **(Strict separation for all $d \ge 75$ at $s = 1/d$)** For every integer $d \ge 75$,
   $$A\!\left(d, \arccos\frac{1}{d}\right) \le B_4\!\left(d, \frac{1}{d}\right) < 3d + 1 = D_{\mathbb S}\!\left(d, \frac{1}{d}\right). \tag{5.3}$$
3. **(Unbounded polynomial-factor separation from infinite-degree Delsarte LP)** For every fixed $c > 0$:
   - at $s = c/d$,
     $$\liminf_{d\to\infty} \frac{D_{\mathbb S}(d, c/d)}{A(d, \arccos(c/d))} \ge 1 + \frac{c}{2}; \tag{5.4}$$
   - for every fixed $\alpha \in (\tfrac{2}{3}, 1)$ at $s = c\, d^{-\alpha}$,
     $$\frac{D_{\mathbb S}(d, c\, d^{-\alpha})}{A(d, \arccos(c\, d^{-\alpha}))} \ge \left(\frac{c}{2} - o(1)\right) d^{1 - \alpha}, \tag{5.5}$$
     yielding a polynomial separation exponent arbitrarily close to $1/3$ as $\alpha \downarrow \tfrac{2}{3}$.

*Proof.*

**Part 1.** Fix $d \ge 2$, $s \in (0, d^{-2/3})$, and any $b \in (\sqrt{s}, \min(1, \frac{1}{ds}))$. (This interval is nonempty precisely because $\sqrt{s} < \frac{1}{ds} \iff s < d^{-2/3}$.) Consider the degree-2 polynomial
$$g(t) := (t - s)(t + b) = \frac{d - 1}{d} P_2^d(t) + (b - s) P_1^d(t) + \left(\frac{1}{d} - s b\right) P_0^d(t).$$
Since $b > \sqrt{s} > s$ and $b < \frac{1}{ds}$, all three Gegenbauer coefficients are strictly positive: $a_2 = \frac{d-1}{d} > 0$, $a_1 = b - s > 0$, and $a_0 = \frac{1}{d} - s b > 0$. Moreover, $g(t) \le 0$ for all $t \in [-b, s]$, while $g(t) > 0$ only on $[-1, -b)$.

Let $C \subset S^{d-1}$ be any spherical $(\arccos s)$-code of size $N = |C|$. Fix any $e \in C$ and define the antipodal cap subset $W_e := \{y \in C : \langle e, y \rangle < -b\}$. For each $y \in W_e$, write $w_y := -\langle e, y \rangle \in (b, 1]$, and set $S_1 := \sum_{y \in W_e} w_y$ and $S_2 := \sum_{y \in W_e} w_y^2$. Consider the orthogonal projection vector $v := \sum_{y \in W_e} w_y (y + w_y e) \in e^\perp$. Expanding $\|v\|^2 \ge 0$ (which is precisely the local $k = 1$ Bachoc–Vallentin Gram positivity $\sum_{y, z \in W_e} w_y w_z (\langle y, z \rangle - u_y u_z) \ge 0$ with $u_y = -w_y$):
$$0 \le \|v\|^2 = \sum_{y \in W_e} w_y^2 (1 - w_y^2) + \sum_{\substack{y, z \in W_e \\ y \neq z}} w_y w_z \bigl(\langle y, z \rangle - w_y w_z\bigr) \le \sum_{y \in W_e} w_y^2 + s \sum_{\substack{y, z \in W_e \\ y \neq z}} w_y w_z - \left(\sum_{y \in W_e} w_y^2\right)^2 = (1 - s) S_2 + s S_1^2 - S_2^2.$$
Because $w_y > b$ for every $y \in W_e$, we have $w_y < w_y^2 / b$, and hence $S_1 < S_2 / b$. Substituting $S_1^2 \le S_2^2 / b^2$ yields
$$S_2^2 \le (1 - s) S_2 + \frac{s}{b^2} S_2^2 \implies \left(1 - \frac{s}{b^2}\right) S_2 \le 1 - s \implies S_2 \le \frac{1 - s}{1 - s/b^2}. \tag{5.6}$$
(If $W_e = \emptyset$, then $S_2 = 0$ satisfies (5.6) trivially.) Next, since $w_y \in (b, 1]$ implies $w_y \ge w_y^2$ for every $y \in W_e$, we have $S_1 \ge S_2$, and hence
$$\sum_{y \in W_e} g(\langle e, y \rangle) = \sum_{y \in W_e} \bigl(w_y^2 - (b - s) w_y - s b\bigr) \le S_2 - (b - s) S_1 \le (1 - b + s) S_2 \le \frac{(1 - b + s)(1 - s)}{1 - s/b^2}.$$
Summing $g(\langle e, y \rangle)$ over all $y \in C$ (using $g(\langle e, y \rangle) \le 0$ for $y \notin \{e\} \cup W_e$) gives
$$\sum_{y \in C} g(\langle e, y \rangle) \le g(1) + \sum_{y \in W_e} g(\langle e, y \rangle) \le (1 - s)\left[1 + b + \frac{1 - b + s}{1 - s/b^2}\right] = (1 - s)\left[2 + s + \frac{(1 - b + s) s}{b^2 - s}\right].$$
Notice the exact algebraic cancellation $(1 + b) + (1 - b + s) = 2 + s$. Summing over all $e \in C$ and applying positive-definiteness $\sum_{e, y \in C} g(\langle e, y \rangle) \ge a_0 N^2$ yields
$$a_0 N^2 \le N (1 - s)\left[2 + s + \frac{(1 - b + s) s}{b^2 - s}\right] \implies N \le \frac{d(1 - s)}{1 - d s b}\left[2 + s + \frac{(1 - b + s) s}{b^2 - s}\right],$$
proving (5.1). For $s < \tfrac{1}{2} d^{-2/3}$, the choice $b = (2/d)^{1/3}$ satisfies $d s b = 2^{1/3} d^{2/3} s < 2^{-2/3} < 1$ and $s / b^2 = 2^{-2/3} d^{2/3} s < 2^{-5/3} < 1$ (and $b \le 1$ for $d \ge 2$), giving (5.2).

**Part 2.** At $s = 1/d$, substitute $t := (d/2)^{1/3}$, so $d = 2 t^3$, $s = 1/(2 t^3)$, and $b = 1/t$. Direct rational simplification yields
$$(3d + 1) - B_4\!\left(d, \frac{1}{d}\right) = \frac{P(t)}{t^2 (t - 1)(2t - 1)},$$
where $P(t)$ is an explicit degree-7 integer polynomial. Setting $t = \frac{167}{50} + u$ ($u \ge 0$), every coefficient of $P(\frac{167}{50} + u)$ is a strictly positive rational number:
$$P\!\left(\tfrac{167}{50} + u\right) = 4 u^7 + \tfrac{1938}{25} u^6 + \tfrac{390269}{625} u^5 + \tfrac{16728841}{6250} u^4 + \tfrac{2012943847}{312500} u^3 + \tfrac{645001384747}{78125000} u^2 + \tfrac{17227975471183}{3906250000} u + \tfrac{2392935479823}{195312500000} > 0.$$
Since $d \ge 75 \implies t = (d/2)^{1/3} \ge (75/2)^{1/3} = 3.34716\ldots > 3.34 = \frac{167}{50}$, we have $B_4(d, 1/d) < 3d + 1$ for all $d \ge 75$. Combining with Theorem 3(3) ($D_{\mathbb S}(d, 1/d) = 3d + 1$ for all $d \ge 25$) proves (5.3).

**Part 3.** Combining Theorem 3(4) with (5.2) directly yields (5.4) and (5.5). $\square$

---

## 6. Discussion, Honest Scope, and Open Frontiers

1. **What is proved.** Theorems 1–4 completely clarify the analytic behavior of Salmon's exact two-point Delsarte rate $F_{\mathrm S}(s)$ across $(0, 1)$, prove an unconditional exponential no-go barrier for Musin / Barg–Musin extended Delsarte bounds (and all latitude-slice Delsarte-weighted relaxations) at fixed angles $\theta \in (0, \pi/2)$, establish the exact closed-form infinite-degree two-point LP optimum $D_{\mathbb S}(d, s)$ across the near-orthogonal mesoscopic regime $s = c\, d^{-\alpha}$ ($\alpha \in (\tfrac{1}{2}, 1]$), and prove a sharp regime inversion in which local three-point Musin–Gram constraints break infinite-degree two-point LP by an unbounded polynomial factor up to $d^{1/3 - o(1)}$.
2. **What remains open.** Determining the sharp exponential growth rate $\lim_{d\to\infty} d^{-1} \ln A_d(\theta)$ for fixed $\theta \in (0, \pi/2)$ remains open: the exponential gap between $R_{\mathrm{CSW}}(\cos\theta) = -\tfrac{1}{2}\ln(1 - \cos^2\theta)$ and $F_{\mathrm S}(\cos\theta)$ is unresolved. Theorem 2 sharpens the roadmap for closing this gap from above: any exponential improvement over $F_{\mathrm S}(s)$ must exploit genuinely non-separable multipoint correlations (such as Bachoc–Vallentin three-point or $k$-point SDP kernels beyond slice bounds) or global Euclidean packing geometry, rather than single-basepoint antipodal-cap relaxations of two-point polynomials.

---

## References

- **Balla (2023):** I. Balla, *Small codes*, Bull. London Math. Soc. (2023), `arXiv:2305.19047`.
- **Bachoc–Vallentin (2008):** C. Bachoc and F. Vallentin, *New upper bounds for kissing numbers from semidefinite programming*, J. Amer. Math. Soc. 21 (2008), 909–924, `arXiv:math/0608426`.
- **Bachoc–Vallentin (2009):** C. Bachoc and F. Vallentin, *Semidefinite programming, multivariate orthogonal polynomials, and codes in spherical caps*, Eur. J. Combin. 30 (2009), 625–637, `arXiv:math/0610856`.
- **Barg–Musin (2007):** A. Barg and O. R. Musin, *Codes in spherical caps*, Adv. Math. Commun. 1 (2007), 131–149, `arXiv:math/0606734`.
- **Bukh–Cox (2020):** B. Bukh and C. Cox, *Nearly orthogonal vectors and small antipodal spherical codes*, Israel J. Math. 238 (2020), 359–388.
- **Campos–Jenssen–Michelen–Sahasrabudhe (2023):** M. Campos, M. Jenssen, M. Michelen, and J. Sahasrabudhe, *A new lower bound for sphere packing*, `arXiv:2312.10026`.
- **Delsarte–Goethals–Seidel (1977):** P. Delsarte, J. M. Goethals, and J. J. Seidel, *Spherical codes and designs*, Geom. Dedicata 6 (1977), 363–388.
- **Gil Fernández–Kim–Liu–Pikhurko (2025):** I. Gil Fernández, J. Kim, H. Liu, and O. Pikhurko, *New lower bounds on kissing numbers and spherical codes in high dimensions*, Amer. J. Math. (2025), `arXiv:2111.01255`.
- **Jenssen–Joos–Perkins (2018):** M. Jenssen, F. Joos, and W. Perkins, *On kissing numbers and spherical codes in high dimensions*, Adv. Math. 335 (2018), 307–321, `arXiv:1803.02702`.
- **Kabatiansky–Levenshtein (1978):** G. A. Kabatiansky and V. I. Levenshtein, *Bounds for packings on a sphere and in space*, Probl. Inf. Transm. 14 (1978), 1–17.
- **Kominers (2026):** S. D. Kominers, *A Fourier consequence for lattice kissing numbers and average contacts*, `https://hexagonmath.org/2610.00021v1`.
- **Musin (2008):** O. R. Musin, *The kissing number in four dimensions*, Ann. of Math. 168 (2008), 1–32.
- **OpenAI (2026):** OpenAI, *Ten Advances in Mathematics and Theoretical Computer Science* (August 2026), Chapters 1–2, `https://cdn.openai.com/pdf/ten-proofs-oai.pdf`.
- **Rankin (1955):** R. A. Rankin, *The closest packing of spherical caps in $n$ dimensions*, Proc. Glasgow Math. Assoc. 2 (1955), 139–144.
- **Sahasrabudhe (2025):** J. Sahasrabudhe, *Probabilistic combinatorics at exponentially small scales*, `arXiv:2512.15077`.
- **Salmon (2026):** A. Salmon, *The Rate of the Delsarte Bound for Binary Codes and Spheres*, `arXiv:2610.21263`.
- **Sidel'nikov (1971):** V. M. Sidel'nikov, *On mutual correlation of sequences*, Soviet Math. Dokl. 12 (1971), 197–201.
