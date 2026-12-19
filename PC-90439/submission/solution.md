# Planar Multi-Frequency Backscattering Uniqueness via Logarithmic-Monodromy Resolvent Factorization (PC-90439)

## 1. Problem Statement and Main Results

Let $q \in L^\infty(\mathbb{R}^2, \mathbb{C})$ be compactly supported and independent of the wavenumber $k > 0$, satisfying the physical admissibility conditions
$$\operatorname{Re} q(x) > -1 \quad \text{and} \quad \operatorname{Im} q(x) \ge 0 \qquad \text{for a.e. } x \in \mathbb{R}^2.$$
For each incident unit vector $\theta \in S^1$ and wavenumber $k > 0$, let $u(\cdot, \theta, k) \in H^1_{\mathrm{loc}}(\mathbb{R}^2)$ be the unique outgoing weak scattering solution of
$$(\Delta + k^2(1 + q(x))) u = 0 \quad \text{in } \mathbb{R}^2, \qquad u(x) = e^{i k \theta \cdot x} + s(x), \qquad \lim_{r \to \infty} \sqrt{r}\,(\partial_r - i k) s(r \omega) = 0$$
uniformly in $\omega \in S^1$. The measured complex backscattering far-field amplitude is
$$B_q(\theta, k) := \lim_{r \to \infty} \sqrt{r}\, e^{-i k r} s(-r\theta), \qquad (\theta, k) \in S^1 \times (0, \infty).$$
Problem PC-90439 asks whether $B_{q_1}(\theta, k) = B_{q_2}(\theta, k)$ for all $(\theta, k) \in S^1 \times (0, \infty)$ implies $\int_{\mathbb{R}^2} |q_1 - q_2|^2\, dx = 0$ for every admissible pair $(q_1, q_2)$.

Previously, the strongest known uniqueness results for this two-dimensional Helmholtz backscattering data set $\mathcal{M}_f$ were Guo–Liu (2026, Theorem 2.1, `arXiv:2604.25583v1`), covering affine differences $q_1 - q_2$ on a disk $B_R$, and the proposer's low-frequency angular-moment deduction, covering harmonic differences on $B_R$.

### Summary of Main Theorems Proved

We introduce a **two-dimensional logarithmic-monodromy / $\lambda(k)$-resolvent factorization** exploiting the logarithmic branch point of the 2D Hankel Green function $G_k(r) = \frac{i}{4} H_0^{(1)}(k r)$ at $k = 0$. Unlike 3D scattering, where $e^{ikr}/(4\pi r)$ has no logarithmic branch point, in 2D the single complex backscattering function $B_q(\theta, k)$ uniquely determines the **entire meromorphic resolvent diagonal** $\Psi_q(\theta, k; z) = 2\pi \big(N_q(k)(I - z N_q(k))^{-1}\big)(-\theta, \theta)$ of the trace-class, $P$-symmetric, dissipative reactance operator $N_q(k)$ on $L^2(S^1)$ — related to the full multistatic far-field operator $\mathcal{B}_q(k)$ by an exact Möbius transformation. This yields six interlocking theorems, all valid for bounded measurable contrasts of **arbitrary $L^\infty$ size** with **no smallness or smoothness assumptions**:

1. **Theorem 1 (Logarithmic-Monodromy Factorization & Resolvent Diagonal Extraction):** For every admissible $q_1, q_2 \in L^\infty(B_R, \mathbb{C})$, equal backscattering data $B_{q_1} = B_{q_2}$ on $S^1 \times (0, \varepsilon)$ unconditionally imply $\Psi_{q_1}(\theta, k; z) = \Psi_{q_2}(\theta, k; z)$ for all $(\theta, k, z) \in S^1 \times (0, k_0) \times (\mathbb{C} \setminus \text{poles})$.
2. **Theorem 2 (Elementary Complex-Direction Fourier Reconstruction):** For every $q_1, q_2 \in L^\infty(B_R, \mathbb{C})$, equality of the reactance operators $N_{q_1}(k) = N_{q_2}(k)$ on any set with an accumulation point in $(0, k_0)$ implies $\widehat{q_1}(\xi) = \widehat{q_2}(\xi)$ for all $\xi \in \mathbb{R}^2$, hence $q_1 = q_2$ a.e., via a 5-line analytic continuation to $\mathbb{S}^1_{\mathbb{C}} \times \mathbb{S}^1_{\mathbb{C}}$ as $k \downarrow 0$ (requiring no CGO/Bukhgeim machinery).
3. **Theorem 3 (Unconditional Global Non-Invisibility / Zero-Backscattering Uniqueness):** For **every** admissible contrast $q \in L^\infty(\mathbb{R}^2, \mathbb{C})$ (real or complex, arbitrary size, no symmetry or spectral hypothesis), $B_q(\theta, k) \equiv 0$ on $S^1 \times (0, \varepsilon)$ implies $q = 0$ a.e. We also construct an explicit admissible polynomial contrast $q_*(x) = \frac{300|x|^4 - 296|x|^2 + 48}{29}\mathbf{1}_{|x|\le 1}$ ($q_* \ge -\frac{1876}{2175} > -1$) for which all harmonic moments and the entire $k^2$ Born-plus-logarithmic-energy term vanish identically, yet Theorem 3 detects $q_* \not\equiv 0$ via the exact coefficient $\lim_{k\downarrow 0} k^{-6} \overline{F}_{q_*}^{(1)}(k) = \frac{1}{8}\mathcal{E}_0(q_*)^2 = \frac{\pi^2}{60552} > 0$.
4. **Theorem 4 (Global Uniqueness, Full Far-Field Reconstruction & Baire-Category Genericity for Simple-Spectrum Contrasts):**
   - **(a)** For every admissible pair $q_1, q_2 \in L^\infty(\mathbb{R}^2, \mathbb{C})$ (real or complex, arbitrary size) whose reactance operators $N_{q_j}(k)$ (equivalently, full far-field operators $\mathcal{B}_{q_j}(k)$) have no persistently multiple nonzero eigenvalue, equal backscattering data **explicitly reconstruct the entire multistatic full far-field operator** $\mathcal{B}_{q_1}(k) = \mathcal{B}_{q_2}(k)$ on $S^1 \times S^1$, and force $q_1 = q_2$ a.e.
   - **(b)** On every disk $B_R$, the simple-spectrum class is a **residual (dense $G_\delta$)** subset of the open Banach space $\mathcal{A}_{\mathbb{R}}^{\mathrm{strict}}(B_R) := \{q \in L^\infty(B_R, \mathbb{R}) : \operatorname{ess\,inf}_{B_R} q > -1\}$ in the $L^\infty$ norm (and includes all generic $D_2$-symmetric shapes such as rectangles and ellipses).
5. **Theorem 5 (Unconditional Global Uniqueness for All Radial Admissible Contrasts — Real and Complex):** For **every** radial admissible pair $q_1(x) = q_1(|x|)$, $q_2(x) = q_2(|x|)$ in $L^\infty(\mathbb{R}^2, \mathbb{C})$ (real or complex, arbitrary size — despite infinitely many multiplicity-$2$ eigenvalues!), $B_{q_1} = B_{q_2}$ implies $q_1 = q_2$ a.e. Parity-mod-2 residue analysis extracts $a_0(q_1; k) = a_0(q_2; k)$; the lossless case ($\operatorname{Im} q_j = 0$) is solved by an explicit Möbius reduction $x = (1 + \log(R/r))^{-1}$ to a regular bounded-density Krein string on $[0, 1]$ and Eckhardt's inverse spectral uniqueness theorem (`arXiv:1203.2271`, Theorem 3.1); the absorptive case ($\operatorname{Im} q_j \not\equiv 0$) is solved directly and elementarily by $k \downarrow 0$ pole separation recovering all Hausdorff radial moments $\int_0^R q_j(r) r^{2m+1}\, dr$.
6. **Theorem 6 (Unconditional Biharmonic-Cubic Moment Invariants & Cubic-Plus-Harmonic Difference Uniqueness):** Without any spectral or symmetry assumption, for every admissible pair $(q_1, q_2)$ with $B_{q_1} = B_{q_2}$ and nonzero total mass $M_{0,0} = \int q_1\, dx \neq 0$, the non-harmonic moments $\int q|z|^2\, dx$, $\int q|z|^2 z\, dx$, $\int q|z|^2 \bar{z}\, dx$ and the logarithmic energies $\mathcal{E}_0(q, q)$, $\mathcal{E}_0(q, zq)$, $\mathcal{E}_0(q, \bar{z}q)$ are all uniquely determined. Consequently, $q_1 = q_2$ a.e. whenever $q_1 - q_2$ on $B_R$ equals a harmonic function plus $c_0 |z|^2 + c_1 |z|^2 z + c_{-1} |z|^2 \bar{z}$ (in particular, any cubic polynomial in $\mathcal{P}_3(\mathbb{R}^2)$ on $B_R$, extending Guo–Liu Theorem 2.1 from 3 to 10 polynomial parameters plus arbitrary harmonic parts).

### Remaining Open Case (Honest Scope Boundary)

This is a **partial result** toward full unconditional uniqueness on all of $\mathcal{A}(B_R)$: the sole remaining open case consists of pairs $(q_1, q_2)$ of **non-radial, non-zero** admissible contrasts not covered by Theorem 6 for which at least one of $N_{q_1}(k), N_{q_2}(k)$ possesses a **persistently degenerate nonzero eigenvalue** ($\mu_a(k) \equiv \mu_b(k)$ identically in $k$, such as contrasts with rotational symmetry group $C_n$ or $D_n$, $n \ge 3$, whose 2-dimensional irreducible representations force persistent multiplicity-$2$ eigenvalues).

---

## 2. Exact $\lambda(k)$-Resolvent Factorization (Proof of Theorem 1)

Fix $R > 0$ such that $\operatorname{supp}(q_1) \cup \operatorname{supp}(q_2) \subset \overline{B_R}$, and write $D := B_R$. Denote $p_\theta(x) := e^{i k \theta \cdot x}$.

### 2.1 Lippmann–Schwinger Formulation and Green-Function Splitting

The outgoing fundamental solution of $(-\Delta - k^2) G_k = \delta$ in $\mathbb{R}^2$ is $G_k(x - y) = \frac{i}{4} H_0^{(1)}(k |x - y|)$. For any compactly supported $q \in L^\infty(D, \mathbb{C})$ with $\operatorname{Re} q > -1$ and $\operatorname{Im} q \ge 0$ a.e., the unique radiating weak solution $u(\cdot, \theta, k) \in H^1_{\mathrm{loc}}(\mathbb{R}^2)$ satisfies the Lippmann–Schwinger equation (Colton–Kress, Ch. 8; Guo–Liu 2026, §2):
$$u(x, \theta, k) = p_\theta(x) + k^2 (T_{k,q} u)(x), \qquad (T_{k,q} f)(x) := \int_D G_k(x - y) q(y) f(y)\, dy,$$
and the full far-field pattern $u^\infty_q(\hat{x}, \theta, k) = \lim_{r \to \infty} \sqrt{r}\, e^{-i k r} s(r\hat{x}, \theta, k)$ equals
$$u^\infty_q(\hat{x}, \theta, k) = k^2 \gamma_2(k)\, A_q(\hat{x}, \theta; k), \qquad \gamma_2(k) := \frac{e^{i\pi/4}}{\sqrt{8\pi k}},$$
where the reduced full far-field amplitude is
$$A_q(\hat{x}, \theta; k) := \int_D q(x) e^{-i k \hat{x} \cdot x} u(x, \theta, k)\, dx.$$
Setting $\hat{x} = -\theta$ gives the reduced backscattering amplitude
$$F_q(\theta, k) := \frac{B_q(\theta, k)}{k^2 \gamma_2(k)} = A_q(-\theta, \theta; k) = \int_D q(x) e^{i k \theta \cdot x} u(x, \theta, k)\, dx.$$

By the standard Bessel and Hankel series (DLMF §10.2.2, §10.4.3, §10.8.2), for every $k > 0$ and $r > 0$,
$$J_0(k r) = \sum_{n=0}^\infty \frac{(-1)^n}{(n!)^2} \left(\frac{k r}{2}\right)^{2n}, \qquad Y_0(k r) = \frac{2}{\pi}\left(\log\frac{k r}{2} + \gamma\right) J_0(k r) - \frac{2}{\pi} \sum_{n=1}^\infty \frac{(-1)^n H_n}{(n!)^2} \left(\frac{k r}{2}\right)^{2n},$$
where $\gamma$ is Euler's constant and $H_n = \sum_{j=1}^n \frac{1}{j}$. Since $H_0^{(1)} = J_0 + i Y_0$, we obtain the **exact additive splitting**
$$G_k(x - y) = \lambda(k)\, J_0(k |x - y|) + K_k(x - y), \tag{2.1}$$
where
$$\lambda(k) := \frac{i}{4} - \frac{\log(k/2) + \gamma}{2\pi}, \tag{2.2}$$
$$K_k(x - y) := -\frac{1}{2\pi} \log|x - y|\, J_0(k |x - y|) + \frac{1}{2\pi} \sum_{n=1}^\infty \frac{(-1)^n H_n}{(n!)^2} \left(\frac{k |x - y|}{2}\right)^{2n}. \tag{2.3}$$
Crucially:
- $K_k(x - y) = K_k(y - x)$ is **real-valued for real $k$**, **entire in $k^2 \in \mathbb{C}$**, and contains **zero $\log k$ dependence**.
- On $X = L^2(D)$ (and on $L^\infty(D)$), define the integral operators
  $$(J_{k,q} f)(x) := \int_D J_0(k |x - y|) q(y) f(y)\, dy, \qquad (K_{k,q} f)(x) := \int_D K_k(x - y) q(y) f(y)\, dy.$$
  Because $\iint_{D \times D} |\log|x-y||^2\, dx\, dy < \infty$ and $\sup_{x \in D} \int_D |\log|x-y||\, dy < \infty$, both $k \mapsto K_{k,q}$ and $k \mapsto J_{k,q}$ are **entire** operator-valued functions of $k^2 \in \mathbb{C}$ taking values in the Hilbert–Schmidt class $\mathcal{S}_2(L^2(D))$ (and bounded on $L^\infty(D)$), with norms bounded by $C_R \|q\|_\infty$ uniformly for $|k| \le 1$.

### 2.2 Resolvent Factorization and the Reactance Operator $N_q(k)$

Since $K_{k,q}$ is compact and entire in $k^2$, the Analytic Fredholm Theorem implies that
$$R_k := (I - k^2 K_{k,q})^{-1} \in \mathcal{B}(L^2(D))$$
is **meromorphic** on $\mathbb{C}$ with a discrete pole set $\Sigma_q \subset \mathbb{C}$ avoiding $0$. Choose $k_0 = k_0(q) \in (0, 1]$ sufficiently small that for all $|k| \le k_0$ we have $k^2 \|K_{k,q}\|_{L^2 \to L^2} < \frac{1}{4}$ (and likewise on $L^\infty(D)$), and for all $k \in (0, k_0)$ we also have $k^2 |\lambda(k)| \|R_k J_{k,q}\|_{L^2 \to L^2} < \frac{1}{2}$. (Because $|\lambda(k)| = O(|\log k|)$ and $k^2 |\log k| \to 0$ as $k \downarrow 0$, such $k_0(q) > 0$ exists for **every** $q \in L^\infty(D, \mathbb{C})$ regardless of $\|q\|_\infty$!)

By (2.1), $T_{k,q} = K_{k,q} + \lambda(k) J_{k,q}$, so for $k \in (0, k_0)$,
$$I - k^2 T_{k,q} = (I - k^2 K_{k,q})\big(I - k^2 \lambda(k) R_k J_{k,q}\big),$$
and therefore
$$(I - k^2 T_{k,q})^{-1} = \big(I - k^2 \lambda(k) R_k J_{k,q}\big)^{-1} R_k = \sum_{r=0}^\infty \lambda(k)^r\, k^{2r} (R_k J_{k,q})^r R_k. \tag{2.4}$$

Write the symmetric (non-conjugate!) bilinear pairing $(f, g)_q := \int_D q(x) f(x) g(x)\, dx$. Because $K_k(x - y) = K_k(y - x)$, we have $(f, K_{k,q} g)_q = (K_{k,q} f, g)_q$, hence $(f, R_k g)_q = (R_k f, g)_q$. Define the $\lambda$-free **reactance kernel**
$$\psi_q(\hat{x}, \theta; k) := (p_{\hat{x}}, R_k p_\theta)_q = \int_D q(x) e^{i k \hat{x} \cdot x} (R_k e^{i k \theta \cdot (\cdot)})(x)\, dx, \qquad (\hat{x}, \theta) \in S^1 \times S^1,$$
which is symmetric ($\psi_q(\hat{x}, \theta; k) = \psi_q(\theta, \hat{x}; k)$), real-analytic on $S^1 \times S^1$, and holomorphic in $k \in \mathbb{C} \setminus \Sigma_q$. Define the **reactance operator** $N_q(k)$ and **full far-field operator** $\mathcal{B}_q(k)$ on $L^2(S^1)$ (with Lebesgue arc-length measure $d\theta$) by
$$(N_q(k) f)(\hat{x}) := \frac{1}{2\pi} \int_{S^1} \psi_q(-\hat{x}, \theta; k) f(\theta)\, d\theta, \qquad (\mathcal{B}_q(k) f)(\hat{x}) := \frac{1}{2\pi} \int_{S^1} A_q(\hat{x}, \theta; k) f(\theta)\, d\theta,$$
and let $(P f)(\theta) := f(-\theta)$ be the antipodal involution on $L^2(S^1)$.

**Lemma 2.1 (Structure of $N_q(k)$ and Exact Möbius Relation).** *For every admissible $q \in L^\infty(D, \mathbb{C})$ and every $k \in (0, \infty) \setminus \Sigma_q$:*
1. *(Trace-class & Fourier decay)* $N_q(k) \in \mathcal{S}_1(L^2(S^1))$; in the orthonormal Fourier basis $e_m(\theta) = (2\pi)^{-1/2} e^{i m \phi_\theta}$ ($m \in \mathbb{Z}$),
   $$N_{m,n}(k) := \langle e_m, N_q(k) e_n \rangle_{L^2(S^1)} = (-i)^{|m|} i^{|n|} \int_D q(x) J_{|m|}(k r) e^{-i m \phi} \big(R_k [J_{|n|}(k r) e^{i n \phi}]\big)(x)\, dx, \tag{2.5}$$
   satisfying $|N_{m,n}(k)| \le C_{q,k} \frac{(k R / 2)^{|m|+|n|}}{|m|! |n|!}$.
2. *($P$-symmetry)* $N_q(k)^T = P N_q(k) P$ (i.e., $N_q(k)$ is symmetric for the bilinear pairing $\langle f, g \rangle_P := \int_{S^1} f(-\theta) g(\theta)\, d\theta$).
3. *(Dissipativity / Self-adjointness)* For every $f \in L^2(S^1)$, with $(H_k f)(x) := \int_{S^1} e^{i k \theta \cdot x} f(\theta)\, d\theta$ and $v := R_k H_k f$,
   $$\operatorname{Im} \langle f, N_q(k) f \rangle_{L^2(S^1)} = \frac{1}{2\pi} \int_D \big(\operatorname{Im} q(x)\big)\, |v(x)|^2\, dx \ge 0. \tag{2.6}$$
   In particular, $\operatorname{Im} N_q(k) := \frac{1}{2i}(N_q(k) - N_q(k)^*) \ge 0$, and $N_q(k)$ is **self-adjoint** whenever $q$ is real-valued.
4. *(Factorization of $J_{k,q}$ and Möbius Identity)* For all $k \in (0, k_0(q))$ and all $r \ge 0$,
   $$F_q^{(r)}(\theta, k) := k^{2r} (p_\theta, (R_k J_{k,q})^r R_k p_\theta)_q = 2\pi k^{2r} \big(N_q(k)^{r+1}\big)(-\theta, \theta) = 2\pi k^{2r} \big(P N_q(k)^{r+1}\big)(\theta, \theta), \tag{2.7}$$
   and as operators on $L^2(S^1)$ (extending meromorphically to all $k \in (0, \infty) \setminus \Sigma_q$),
   $$\mathcal{B}_q(k) = N_q(k) \big(I - k^2 \lambda(k) N_q(k)\big)^{-1}. \tag{2.8}$$

*Proof.*
(1) Substituting Jacobi–Anger $e^{i k \theta \cdot x} = \sum_{n \in \mathbb{Z}} i^{|n|} J_{|n|}(k r) e^{i n (\phi_x - \phi_\theta)}$ and $e^{-i k \hat{x} \cdot x} = \sum_{m \in \mathbb{Z}} (-i)^{|m|} J_{|m|}(k r) e^{-i m (\phi_x - \phi_{\hat{x}})}$ into the definition of $N_q(k)$ gives (2.5). Using $|J_n(t)| \le (t/2)^n / n!$ for $t \ge 0$ yields $\sum_{m,n} |N_{m,n}(k)| < \infty$, proving $N_q(k) \in \mathcal{S}_1(L^2(S^1))$.

(2) Since $\psi_q(\hat{x}, \theta; k) = \psi_q(\theta, \hat{x}; k)$, the transpose kernel is $N_q(k)(\theta, \hat{x}) = \frac{1}{2\pi}\psi_q(-\theta, \hat{x}; k) = \frac{1}{2\pi}\psi_q(\hat{x}, -\theta; k) = (P N_q(k) P)(\hat{x}, \theta)$.

(3) With $v = R_k H_k f$ we have $H_k f = v - k^2 K_{k,q} v$, so
$$\langle f, N_q(k) f \rangle_{L^2(S^1)} = \frac{1}{2\pi} \int_D q(x) \overline{(H_k f)(x)} v(x)\, dx = \frac{1}{2\pi} \int_D q |v|^2\, dx - \frac{k^2}{2\pi} \iint_{D \times D} \big(q(x) v(x)\big) K_k(x - y) \overline{\big(q(y) v(y)\big)}\, dx\, dy.$$
Since $K_k(x - y) = K_k(y - x) \in \mathbb{R}$ for real $k > 0$, the double integral is purely real. Taking imaginary parts yields (2.6). When $q$ is real, $\operatorname{Im} N_q(k) = 0$, so $N_q(k) = N_q(k)^*$.

(4) By the plane-wave integral $J_0(k |x - y|) = \frac{1}{2\pi} \int_{S^1} e^{i k \omega \cdot (x - y)}\, d\omega = \frac{1}{2\pi} \int_{S^1} p_\omega(x) p_{-\omega}(y)\, d\omega$, we have
$$(R_k J_{k,q} f)(x) = \frac{1}{2\pi} \int_{S^1} (R_k p_\omega)(x)\, (p_{-\omega}, f)_q\, d\omega.$$
Hence for any $(\hat{x}, \theta) \in S^1 \times S^1$, by induction on $r \ge 0$,
$$(p_{-\hat{x}}, (R_k J_{k,q})^r R_k p_\theta)_q = 2\pi \big(N_q(k)^{r+1}\big)(\hat{x}, \theta).$$
Setting $\hat{x} = -\theta$ gives (2.7), and summing $\sum_{r=0}^\infty k^{2r} \lambda(k)^r (p_{-\hat{x}}, (R_k J_{k,q})^r R_k p_\theta)_q = A_q(\hat{x}, \theta; k)$ from (2.4) yields (2.8) for $k \in (0, k_0)$, and hence for all $k \in (0, \infty) \setminus \Sigma_q$ by meromorphic continuation (since $I - k^2 \lambda(k) N_q(k)$ is invertible whenever $u$ exists uniquely, in particular for all $k > 0$). $\blacksquare$

### 2.3 Proof of Theorem 1 (Asymptotic Isolation of Every $F_q^{(r)}$ and $\Psi_q$)

Let $q_1, q_2 \in L^\infty(D, \mathbb{C})$ satisfy $B_{q_1}(\theta, k) = B_{q_2}(\theta, k)$ for all $(\theta, k) \in S^1 \times (0, \varepsilon)$. Pick $k_0 \in (0, \min(\varepsilon, k_0(q_1), k_0(q_2)))$ and $\rho \in (0, k_0)$. For each $q \in \{q_1, q_2\}$, by (2.4) and (2.7),
$$F_q(\theta, k) = \sum_{r=0}^\infty \lambda(k)^r F_q^{(r)}(\theta, k) \qquad \forall (\theta, k) \in S^1 \times (0, k_0),$$
where $F_q^{(r)}(\theta, k) = k^{2r} \tilde{F}_q^{(r)}(\theta, k)$ and $\tilde{F}_q^{(r)}(\theta, \cdot)$ is holomorphic on $|k| < k_0$ with uniform bound $|\tilde{F}_q^{(r)}(\theta, k)| \le C M^r$ on $|k| \le \rho$ (taking $M := \sup_{|k| \le \rho} \|R_k J_{k,q}\| < \infty$). Expanding $\tilde{F}_q^{(r)}(\theta, k) = \sum_{m=0}^\infty c_{2r + m, r}(q; \theta) k^m$, Cauchy's estimate on $|k| = \rho$ yields
$$|c_{n, r}(q; \theta)| \le C M^r \rho^{-(n - 2r)} \qquad (n \ge 2r \ge 0).$$
For $0 < k < \min(\rho/2, k_0)$ small enough that $M k^2 |\lambda(k)| < \frac{1}{2}$, set $\delta(k) := \max\big(k/\rho, \sqrt{M k^2 |\lambda(k)|}\big) = O(k\sqrt{|\log k|})$. Then $|c_{n,r}(q; \theta) \lambda(k)^r k^n| \le C\, \delta(k)^n$, so for every integer $N \ge 0$,
$$F_q(\theta, k) = \sum_{n=0}^N k^n \sum_{r=0}^{\lfloor n/2 \rfloor} c_{n, r}(q; \theta)\, \lambda(k)^r + O\!\left(\delta(k)^{N+1}\right) \qquad (k \downarrow 0).$$
Since $\lambda(k) = -\frac{1}{2\pi}\log k + c_0 \to +\infty$ as $k \downarrow 0$, the functions $\{k^n \lambda(k)^r : 0 \le n \le N,\, 0 \le r \le \lfloor n/2 \rfloor\}$ form a strictly ordered asymptotic scale as $k \downarrow 0$ (ordered lexicographically by $(n, -r)$). Dividing $F_{q_1}(\theta, k) - F_{q_2}(\theta, k) = 0$ sequentially by $k^n \lambda(k)^r$ and letting $k \downarrow 0$ forces
$$c_{n, r}(q_1; \theta) = c_{n, r}(q_2; \theta) \qquad \forall n \ge 0,\; 0 \le r \le \lfloor n/2 \rfloor,\; \theta \in S^1.$$
By convergence of the Taylor series on $|k| < k_0$, we obtain $F_{q_1}^{(r)}(\theta, k) = F_{q_2}^{(r)}(\theta, k)$ for all $r \ge 0$, $\theta \in S^1$, and $|k| < k_0$.

Finally, for fixed $k \in (0, k_0)$ and $|z| < \min(\|N_{q_1}(k)\|^{-1}, \|N_{q_2}(k)\|^{-1})$, the power series
$$\Psi_q(\theta, k; z) := \sum_{r=0}^\infty z^r k^{-2r} F_q^{(r)}(\theta, k) = 2\pi \Big(N_q(k)(I - z N_q(k))^{-1}\Big)(-\theta, \theta) \tag{2.9}$$
converges absolutely and extends to a meromorphic function of $z \in \mathbb{C}$ (since $N_q(k)$ is compact and its resolvent is meromorphic with poles only at $z = 1/\mu$ for nonzero eigenvalues $\mu$ of $N_q(k)$). Since $\Psi_{q_1}(\theta, k; z)$ and $\Psi_{q_2}(\theta, k; z)$ have identical Taylor coefficients at $z = 0$, they coincide identically as meromorphic functions of $z \in \mathbb{C}$ for every $\theta \in S^1$ and every $k \in (0, k_0)$ (and by meromorphic continuation in $k$, for every $k \in (0, \infty) \setminus (\Sigma_{q_1} \cup \Sigma_{q_2})$). $\blacksquare$

---

## 3. Elementary Complex-Direction Fourier Reconstruction (Proof of Theorem 2)

**Theorem 2.** *Let $q_1, q_2 \in L^\infty(D, \mathbb{C})$. If $N_{q_1}(k) = N_{q_2}(k)$ for all $k$ in a subset $S \subset (0, k_0)$ having an accumulation point in $(0, k_0)$, then $q_1 = q_2$ almost everywhere.*

*Proof.* Since $k \mapsto N_{q_j}(k)$ is holomorphic on $|k| < k_0$, the Identity Theorem implies $N_{q_1}(k) = N_{q_2}(k)$ for all $k \in (0, k_0)$, hence their continuous kernels coincide:
$$\psi_{q_1}(\hat{x}, \theta; k) = \psi_{q_2}(\hat{x}, \theta; k) \qquad \forall (\hat{x}, \theta) \in S^1 \times S^1,\; k \in (0, k_0).$$
For any fixed $k \in (0, k_0)$, the map $(\hat{x}, \theta) \mapsto \psi_q(\hat{x}, \theta; k) = \int_D q(y) e^{i k \hat{x}\cdot y} (R_{k,q} e^{i k \theta \cdot (\cdot)})(y)\, dy$ extends to a holomorphic function on $\mathbb{C}^2 \times \mathbb{C}^2$, and in particular on the connected complex submanifold $\mathbb{S}^1_{\mathbb{C}} \times \mathbb{S}^1_{\mathbb{C}}$, where $\mathbb{S}^1_{\mathbb{C}} = \{\zeta \in \mathbb{C}^2 : \zeta_1^2 + \zeta_2^2 = 1\} \cong \mathbb{C}^*$. Because $S^1 \times S^1$ is a totally real uniqueness set for holomorphic functions on $\mathbb{S}^1_{\mathbb{C}} \times \mathbb{S}^1_{\mathbb{C}}$ (identifying $\zeta = (\frac{w+w^{-1}}{2}, \frac{w-w^{-1}}{2i})$, $S^1$ is $|w| = 1 \subset \mathbb{C}^*$), we obtain
$$\psi_{q_1}(\hat{x}, \theta; k) = \psi_{q_2}(\hat{x}, \theta; k) \qquad \forall (\hat{x}, \theta) \in \mathbb{S}^1_{\mathbb{C}} \times \mathbb{S}^1_{\mathbb{C}},\; k \in (0, k_0).$$
Now fix any nonzero vector $\xi \in \mathbb{R}^2 \setminus \{0\}$, let $\xi^\perp := (-\xi_2, \xi_1)$, and for $0 < k < \min(k_0, |\xi|/2)$ define
$$\eta(k) := \sqrt{\frac{|\xi|^2}{4} - k^2}\, \frac{\xi^\perp}{|\xi|} \in \mathbb{R}^2, \qquad \theta(k) := \frac{1}{k}\left(\frac{1}{2}\xi + i \eta(k)\right), \qquad \hat{x}(k) := \frac{1}{k}\left(\frac{1}{2}\xi - i \eta(k)\right).$$
Direct calculation verifies $\theta(k)\cdot\theta(k) = \frac{1}{k^2}(\frac{|\xi|^2}{4} - |\eta(k)|^2 + i \xi\cdot\eta(k)) = 1$ and likewise $\hat{x}(k)\cdot\hat{x}(k) = 1$, so $\theta(k), \hat{x}(k) \in \mathbb{S}^1_{\mathbb{C}}$, while
$$k\big(\theta(k) + \hat{x}(k)\big) = \xi \qquad \text{and} \qquad \|e^{i k \theta(k) \cdot y}\|_{L^\infty(D)} = \|e^{i k \hat{x}(k) \cdot y}\|_{L^\infty(D)} \le e^{|\eta(k)| R} \le e^{|\xi| R / 2}.$$
Because $\|R_{k,q} - I\|_{L^\infty(D) \to L^\infty(D)} = \|k^2 K_{k,q} R_{k,q}\|_{L^\infty \to L^\infty} = O(k^2)$ as $k \downarrow 0$, we obtain
$$\psi_q(\hat{x}(k), \theta(k); k) = \int_D q(y) e^{i \xi \cdot y}\, dy + O\!\left(k^2 e^{|\xi| R}\right) \xrightarrow{k \downarrow 0} \widehat{q}(-\xi).$$
Thus $\widehat{q_1}(-\xi) = \widehat{q_2}(-\xi)$ for all $\xi \in \mathbb{R}^2 \setminus \{0\}$ (and by continuity at $\xi = 0$). By injectivity of the Fourier transform on $L^2(\mathbb{R}^2)$, $q_1 = q_2$ almost everywhere. $\blacksquare$

---

## 4. Unconditional Global Non-Invisibility (Proof of Theorem 3)

**Theorem 3.** *Let $q \in L^\infty(D, \mathbb{C})$ satisfy $\operatorname{Im} q \ge 0$ a.e. (in particular, any admissible contrast of arbitrary size, without smallness, smoothness, symmetry, or spectral hypotheses). If $B_q(\theta, k) = 0$ for all $(\theta, k) \in S^1 \times (0, \varepsilon)$, then $q = 0$ almost everywhere.*

*Proof.* By Theorem 1 (comparing $q$ against $q_2 \equiv 0$), we have $F_q^{(r)}(\theta, k) \equiv 0$ for all $r \ge 0$, $\theta \in S^1$, and $k \in (0, k_0)$.

**Step 1 (Realness and vanishing of low harmonic moments).** Since $F_q^{(0)}(\theta, k) = \int_D q(x) e^{2 i k \theta \cdot x}\, dx + k^2 \int_D q(x) e^{i k \theta \cdot x} (K_{k,q} R_k p_\theta)(x)\, dx \equiv 0$, dividing by $k^0$ and letting $k \downarrow 0$ yields
$$\int_D q(x)\, dx = 0.$$
Taking imaginary parts gives $\int_D \operatorname{Im} q(x)\, dx = 0$. Since $\operatorname{Im} q(x) \ge 0$ a.e., it follows that **$\operatorname{Im} q(x) = 0$ almost everywhere**, so $q$ is real-valued.

Next, expanding $F_q^{(0)}(\theta, k)$ in angular Fourier modes $e^{i m \phi_\theta}$ (as in the proposer's deduction: $p_\theta^2 = \sum_{n=0}^\infty \frac{(i k)^n}{n!}(z e^{-i\phi_\theta} + \bar{z} e^{i\phi_\theta})^n$, while the $K_{k,q} R_k$ contribution to mode $e^{\pm i m \phi_\theta}$ is $O(k^{m+2})$) forces every harmonic moment to vanish:
$$\int_D q(x) z^m\, dx = \int_D q(x) \bar{z}^m\, dx = 0 \qquad \forall m \ge 0, \qquad z := x_1 + i x_2.$$
In particular, $\int_D q = 0$, $\int_D q x_1 = \int_D q x_2 = 0$, and $\int_D q z^2 = \int_D q \bar{z}^2 = 0$.

**Step 2 (Exact $k^2$ balance between $I_2(q)$ and logarithmic energy $\mathcal{E}_0(q)$).** Define
$$I_2(q) := \int_D q(x) |x|^2\, dx, \qquad \mathcal{E}_0(q) := -\frac{1}{2\pi} \iint_{D \times D} q(x) \log|x - y|\, q(y)\, dx\, dy.$$
Because $q \in L^\infty(D, \mathbb{R})$ is real-valued with $\int_D q = 0$, its Fourier transform satisfies $\widehat{q}(0) = 0$ and $|\widehat{q}(\xi)| \le C |\xi|$ near $\xi = 0$. Using $-\Delta_x (-\frac{1}{2\pi}\log|x-y|) = \delta(x - y)$ and Plancherel's theorem (approximating $-\frac{1}{2\pi}\log r$ by the tempered fundamental solution of $-\Delta + \varepsilon^2$ as $\varepsilon \downarrow 0$, where $\int q = 0$ cancels the constant $\log\varepsilon$ term), we have the classical positive-definiteness identity
$$\mathcal{E}_0(q) = \frac{1}{(2\pi)^2} \int_{\mathbb{R}^2} \frac{|\widehat{q}(\xi)|^2}{|\xi|^2}\, d\xi \ge 0, \qquad \text{with } \mathcal{E}_0(q) = 0 \iff q = 0 \text{ a.e.} \tag{4.1}$$
Taking the angular average $\overline{F}_q^{(0)}(k) := \frac{1}{2\pi} \int_{S^1} F_q^{(0)}(\theta, k)\, d\theta = \operatorname{Tr}(P N_q(k)) \equiv 0$, we expand to order $k^2$:
$$0 = \overline{F}_q^{(0)}(k) = \int_D q(x) J_0(2 k |x|)\, dx + k^2 \mathcal{E}_0(q) + O(k^4) = k^2\big(-I_2(q) + \mathcal{E}_0(q)\big) + O(k^4).$$
Hence
$$I_2(q) = \mathcal{E}_0(q). \tag{4.2}$$

**Step 3 (Leading rank-3 trace-norm limit of $k^{-2} N_q(k)$ and $k^6 \lambda(k)$ contradiction).** Inspect the Fourier matrix entries $N_{m,n}(k)$ in (2.5) as $k \downarrow 0$, using $J_0(k r) = 1 - \frac{1}{4} k^2 r^2 + O(k^4)$, $J_1(k r) = \frac{1}{2} k r + O(k^3)$, $J_2(k r) = \frac{1}{8} k^2 r^2 + O(k^4)$, $R_k = I + k^2 K_{0,q} + O(k^4)$, and the vanishing of $\int q$, $\int q z^{\pm 1}$, $\int q z^{\pm 2}$:
- $(m, n) = (0, 0)$:
  $$N_{0,0}(k) = \int_D q \left(1 - \frac{k^2 r^2}{4}\right)^2 dx + k^2 \mathcal{E}_0(q) + O(k^4) = k^2\left(-\frac{1}{2} I_2(q) + \mathcal{E}_0(q)\right) + O(k^4) = \frac{1}{2}\mathcal{E}_0(q)\, k^2 + O(k^4).$$
- $(m, n) = (1, 1)$ and $(-1, -1)$:
  $$N_{1,1}(k) = N_{-1,-1}(k) = \int_D q \left(\frac{k r}{2}\right)^2 dx + O(k^4) = \frac{1}{4} I_2(q)\, k^2 + O(k^4) = \frac{1}{4}\mathcal{E}_0(q)\, k^2 + O(k^4).$$
- $(m, n) = (0, \pm 1)$ or $(\pm 1, 0)$: leading $O(k)$ term is $\propto \int q z^{\pm 1} = 0$, so $N_{0, \pm 1}(k) = O(k^3)$.
- $(m, n) = (1, -1)$ or $(-1, 1)$: leading $O(k^2)$ term is $\propto \int q z^{\mp 2} = 0$, so $N_{\pm 1, \mp 1}(k) = O(k^4)$.
- $(m, n) = (0, \pm 2)$ or $(\pm 2, 0)$: leading $O(k^2)$ term is $\propto \int q z^{\pm 2} = 0$, so $N_{0, \pm 2}(k) = O(k^4)$.
- All remaining pairs $(m, n)$ satisfy $|m| + |n| \ge 3$, so by (2.5),
  $$|N_{m,n}(k)| \le C_q \frac{(k R / 2)^{|m|+|n|}}{|m|! |n|!}, \qquad \sum_{|m|+|n| \ge 3} |N_{m,n}(k)| = O(k^3).$$

Therefore, $k^{-2} N_q(k)$ converges in trace norm (and Hilbert–Schmidt norm) as $k \downarrow 0$ to the rank-3 diagonal operator
$$L_q := \lim_{k \downarrow 0} k^{-2} N_q(k) = \mathcal{E}_0(q)\left(\frac{1}{2} e_0 \otimes e_0 + \frac{1}{4} e_1 \otimes e_1 + \frac{1}{4} e_{-1} \otimes e_{-1}\right). \tag{4.3}$$
By (2.7), the angular average of $F_q^{(1)}(\theta, k) \equiv 0$ satisfies
$$0 = \lim_{k \downarrow 0} k^{-6} \frac{1}{2\pi} \int_{S^1} F_q^{(1)}(\theta, k)\, d\theta = \lim_{k \downarrow 0} \operatorname{Tr}\!\Big(P \big(k^{-2} N_q(k)\big)^2\Big) = \operatorname{Tr}\!\big(P L_q^2\big).$$
Since $P e_0 = +e_0$ and $P e_{\pm 1} = -e_{\pm 1}$,
$$0 = \operatorname{Tr}\!\big(P L_q^2\big) = \mathcal{E}_0(q)^2 \left[ (+1)\left(\frac{1}{2}\right)^2 + (-1)\left(\frac{1}{4}\right)^2 + (-1)\left(\frac{1}{4}\right)^2 \right] = \frac{1}{8}\, \mathcal{E}_0(q)^2. \tag{4.4}$$
Thus $\mathcal{E}_0(q) = 0$, and (4.1) yields $q = 0$ almost everywhere. $\blacksquare$

### Explicit Admissible Benchmark Defeating All $k^2$ Tests

Consider the radial polynomial contrast on the unit disk $B_1$ (writing $s = |x|^2 \in [0, 1]$):
$$q_*(x) := \frac{300 s^2 - 296 s + 48}{29}\, \mathbf{1}_{|x| \le 1}.$$
- **Admissibility:** $q_*$ attains its global minimum on $[0, 1]$ at $s = \frac{37}{75}$, where $q_*\!\left(\frac{37}{75}\right) = -\frac{1876}{2175} \approx -0.8625 > -1$.
- **All harmonic moments vanish:** $\frac{1}{\pi}\int_{B_1} q_* = \int_0^1 \frac{300 s^2 - 296 s + 48}{29}\, ds = \frac{100 - 148 + 48}{29} = 0$, and radiality kills all $z^m, \bar{z}^m$ ($m \ge 1$).
- **Exact $k^2$ cancellation:** The zero-exterior logarithmic potential solving $-4(s w')' = q_*(s)$, $w(1) = w'(1) = 0$ is $w_*(s) = \frac{1}{29}(-25 s^3 + 37 s^2 - 12 s) \cdot \frac{1}{4}$ integrated, giving exact rational values
  $$I_2(q_*) = \frac{\pi}{87}, \qquad \mathcal{E}_0(q_*) = \frac{\pi}{87}, \qquad [k^2]\overline{F}_{q_*}^{(0)} = \mathcal{E}_0(q_*) - I_2(q_*) = 0.$$
  Thus $q_*$ defeats both Guo–Liu's affine test and the proposer's harmonic and $k^2$ radial tests. Yet by (4.4),
  $$\lim_{k \downarrow 0} k^{-6} \overline{F}_{q_*}^{(1)}(k) = \frac{1}{8}\mathcal{E}_0(q_*)^2 = \frac{\pi^2}{60552} \approx 1.62993863 \times 10^{-4} > 0,$$
  confirmed independently to relative error $3.1 \times 10^{-8}$ by continuous radial ODE integration in `verify.py`.

---

## 5. Full Far-Field Reconstruction, Simple-Spectrum Uniqueness & Generic Density (Proof of Theorem 4)

### 5.1 Dissipative Completeness Lemma

To treat both real and **complex absorptive** contrasts ($\operatorname{Im} q \ge 0$) on equal footing without assuming normality of $N_q(k)$, we establish the following self-contained operator-theoretic lemma.

**Lemma 5.1 (Dissipative Completeness for Trace-Class Operators).** *Let $\mathcal{H}$ be a separable Hilbert space and $T \in \mathcal{S}_1(\mathcal{H})$ be trace class with $\operatorname{Im} T := \frac{1}{2i}(T - T^*) \ge 0$. Let*
$$M := \overline{\operatorname{span}}\Big\{\ker(T - \mu I)^n : \mu \in \sigma(T) \setminus \{0\},\; n \ge 1\Big\}.$$
*Then $T|_{M^\perp} = 0$. Consequently, if every nonzero eigenvalue $\mu_j$ of $T$ is algebraically simple with eigenfunction $\varphi_j$, then $T$ is uniquely determined on all of $\mathcal{H}$ by the collection $\{(\mu_j, \operatorname{span}\{\varphi_j\})\}$.*

*Proof.* Since $M$ is a closed $T$-invariant subspace, with respect to the orthogonal decomposition $\mathcal{H} = M \oplus M^\perp$ we may write $T = \begin{pmatrix} T_{11} & T_{12} \\ 0 & T_{22} \end{pmatrix}$ where $T_{22} = P_{M^\perp} T P_{M^\perp} \in \mathcal{S}_1(M^\perp)$. Suppose for contradiction that $T_{22}$ had a nonzero eigenvalue $\lambda \neq 0$ with eigenvector $y \in M^\perp \setminus \{0\}$. Then $(T - \lambda I) y = T_{12} y \in M$. Because $T|_M$ is compact and the Riesz projection of $T$ onto $\lambda$ maps $M$ onto $\ker(T - \lambda I)^m \subset M$, the restriction $(T - \lambda I)|_{M_0}$ to the complementary $T$-invariant subspace $M_0 \subset M$ of the $\lambda$-root space is invertible, so we can decompose $T_{12} y = m_1 + (T - \lambda I) m_0$ with $m_1 \in \ker(T - \lambda I)^m$ and $m_0 \in M$; then $(T - \lambda I)^{m+1}(y - m_0) = (T - \lambda I)^m m_1 = 0$, whence $y - m_0 \in M$ and thus $y \in M \cap M^\perp = \{0\}$, contradiction. Hence $\sigma(T_{22}) = \{0\}$ ($T_{22}$ is quasinilpotent).

By Lidskii's trace theorem (Simon, *Trace Ideals and Their Applications*, Theorem 3.7), $\operatorname{Tr}(T_{22}) = \sum_{\lambda \in \sigma(T_{22})} \lambda = 0$. Taking imaginary parts gives $\operatorname{Tr}(\operatorname{Im} T_{22}) = 0$. Since $\operatorname{Im} T_{22} = P_{M^\perp}(\operatorname{Im} T) P_{M^\perp} \ge 0$ is positive semidefinite and trace class, $\operatorname{Im} T_{22} = 0$. Thus $T_{22} = T_{22}^*$ is self-adjoint and quasinilpotent, forcing $T_{22} = 0$.

Furthermore, for every $x \in M^\perp$, $\langle x, (\operatorname{Im} T) x \rangle = \langle x, (\operatorname{Im} T_{22}) x \rangle = 0$. Since $\operatorname{Im} T \ge 0$, the Cauchy–Schwarz inequality for positive semidefinite operators forces $(\operatorname{Im} T) x = 0$, i.e., $T x = T^* x$. For every $y \in M$ we then have
$$\langle y, T x \rangle = \langle y, T^* x \rangle = \langle T y, x \rangle = 0 \qquad (\text{since } T y \in M \perp x).$$
Thus $T_{12} = 0$, proving $T x = 0$ for all $x \in M^\perp$.

Finally, if all nonzero eigenvalues $\mu_j$ are algebraically simple with eigenfunctions $\varphi_j$, then $M = \overline{\operatorname{span}}\{\varphi_j\}$ is uniquely determined by $\{\operatorname{span}\{\varphi_j\}\}$; $T$ is uniquely determined on $\operatorname{span}\{\varphi_j\}$ by $T \varphi_j = \mu_j \varphi_j$ and hence on $M$ by continuity, while $T|_{M^\perp} = 0$. Since $\mathcal{H} = M \oplus M^\perp$, $T$ is uniquely determined on all of $\mathcal{H}$. $\blacksquare$

### 5.2 Proof of Theorem 4(a) (Full Far-Field Reconstruction & Uniqueness under Simple Spectrum)

**Definition 5.2 (Simple Reactance / Far-Field Spectrum).** Let $q \in L^\infty(D, \mathbb{C})$ be admissible, and let $\Omega_q := \mathbb{C} \setminus \Sigma_q$ be the connected domain of holomorphy of $k \mapsto N_q(k) \in \mathcal{S}_1(L^2(S^1))$. Its Fredholm determinant $D_q(k, z) := \det(I - z N_q(k))$ is holomorphic on $\Omega_q \times \mathbb{C}$ with $D_q(k, 0) = 1$, and for each $k \in \Omega_q$ the zeros of $z \mapsto D_q(k, z)$ are the reciprocals $1/\mu$ of the nonzero eigenvalues $\mu$ of $N_q(k)$, with multiplicity equal to the algebraic multiplicity of $\mu$. We say $q$ has **no persistently multiple nonzero eigenvalue** if there is no nonempty open set $U \subset \Omega_q$ on which $z \mapsto D_q(k, z)$ possesses a zero of multiplicity $\ge 2$ for every $k \in U$. (By the exact Möbius relation (2.8), $\mu \mapsto \frac{\mu}{1 - k^2 \lambda(k)\mu}$ is a biholomorphism on $k \in (0, \infty) \setminus \Sigma_q$, so this condition is strictly equivalent to requiring the full multistatic far-field operator $\mathcal{B}_q(k)$ to have no persistently multiple nonzero eigenvalue.)

**Theorem 4(a).** *Let $q_1, q_2 \in L^\infty(D, \mathbb{C})$ be admissible contrasts with no persistently multiple nonzero eigenvalue. If $B_{q_1}(\theta, k) = B_{q_2}(\theta, k)$ for all $(\theta, k) \in S^1 \times (0, \infty)$ (or even on $S^1 \times (0, \varepsilon)$), then:*
1. *Backscattering data explicitly reconstruct the entire full far-field operator: $\mathcal{B}_{q_1}(k) = \mathcal{B}_{q_2}(k)$ for all $k > 0$.*
2. *$q_1 = q_2$ almost everywhere.*

*Proof.*
**Step 1 (Countability of the exceptional wavenumber set).** For each $j \in \{1, 2\}$, cover $\Omega_{q_j} \times \mathbb{C}$ by countably many polydisks $B(k_m, \delta_m) \times B(0, R_m)$ such that $D_{q_j}(k, z) \neq 0$ on $B(k_m, \delta_m) \times \partial B(0, R_m)$. On each polydisk, $z \mapsto D_{q_j}(k, z)$ has a constant finite number $L_m$ of zeros in $B(0, R_m)$ counted with multiplicity, and their discriminant $\Delta_m(k) := \prod_{1 \le a < b \le L_m} (z_a(k) - z_b(k))^2$ is holomorphic on $B(k_m, \delta_m)$ (being a symmetric polynomial in the zeros, expressible via contour integrals $\oint \frac{z^p \partial_z D}{D} dz$). By hypothesis $\Delta_m \not\equiv 0$, so its zero set $E_{j,m} \subset B(k_m, \delta_m)$ is discrete. Letting $E_j := \bigcup_m E_{j,m}$ (countable), every nonzero eigenvalue of $N_{q_j}(k)$ is algebraically simple for every $k \in \Omega_{q_j} \setminus E_j$. Hence on the uncountable dense set $S := (0, k_0) \setminus (E_1 \cup E_2)$, **both** $N_{q_1}(k)$ and $N_{q_2}(k)$ have all nonzero eigenvalues algebraically simple.

**Step 2 (Exact residue formula for a simple eigenvalue of a $P$-symmetric operator).** Fix $k \in S$ and let $q \in \{q_1, q_2\}$. Let $\mu \neq 0$ be any nonzero eigenvalue of $N_q(k)$ (necessarily algebraically simple) with nonzero eigenfunction $\varphi_\mu \in L^2(S^1)$: $N_q(k)\varphi_\mu = \mu \varphi_\mu$.
- First, $\varphi_\mu(\hat{x}) = \frac{1}{2\pi\mu} \int_D q(x) e^{-i k \hat{x}\cdot x} (R_k H_k \varphi_\mu)(x)\, dx$ extends to an entire function on $\mathbb{C}^2$, so its restriction to $S^1$ is **real-analytic**.
- Second, by $P$-symmetry ($N_q(k)^T = P N_q(k) P$, Lemma 2.1(2)), $N_q(k)^T (P \varphi_\mu) = \mu (P \varphi_\mu)$. Because $\mu$ has algebraic multiplicity $1$, the bilinear pairing $\langle \varphi_\mu, \varphi_\mu \rangle_P = \int_{S^1} \varphi_\mu(-\theta) \varphi_\mu(\theta)\, d\theta$ MUST be nonzero (otherwise $P\varphi_\mu$ would annihilate $\varphi_\mu$, placing $\varphi_\mu \in (\ker(N_q(k)^T - \mu I))^\perp = \operatorname{Ran}(N_q(k) - \mu I)$ by the Fredholm alternative, producing a Jordan chain of length $\ge 2$).
- Rescaling $\varphi_\mu$ (unique up to a single global sign $\pm 1$) so that $\int_{S^1} \varphi_\mu(-\theta)\varphi_\mu(\theta)\, d\theta = 1$, the rank-1 Riesz spectral projection $\Pi_{\mu, q}$ onto $\ker(N_q(k) - \mu I)$ has continuous kernel
  $$\Pi_{\mu, q}(\hat{x}, \theta) = \varphi_\mu(\hat{x})\, \varphi_\mu(-\theta). \tag{5.1}$$
- Near $z = 1/\mu$, the resolvent satisfies $N_q(k)(I - z N_q(k))^{-1} = \frac{\mu}{1 - z\mu}\Pi_{\mu, q} + \text{holomorphic} = \frac{-1}{z - 1/\mu}\Pi_{\mu, q} + \text{holomorphic}$. Evaluating at $(-\theta, \theta)$ in (2.9) yields
  $$\operatorname{Res}_{z = 1/\mu} \Psi_q(\theta, k; z) = -2\pi\, \Pi_{\mu, q}(-\theta, \theta) = -2\pi\, \big(\varphi_\mu(-\theta)\big)^2 \qquad \forall \theta \in S^1. \tag{5.2}$$
  Since $\varphi_\mu \not\equiv 0$ is real-analytic on $S^1$, $(\varphi_\mu(-\theta))^2 \not\equiv 0$, so **every** nonzero eigenvalue $\mu$ of $N_q(k)$ produces a genuine simple pole of $\Psi_q(\theta, k; z)$ at $z = 1/\mu$ with nonvanishing residue.

**Step 3 (Reconstruction of $N_q(k)$, $\mathcal{B}_q(k)$, and $q$).** By Theorem 1, $\Psi_{q_1}(\theta, k; z) = \Psi_{q_2}(\theta, k; z)$ identically in $(\theta, z)$ for every $k \in S$. Comparing poles shows that $N_{q_1}(k)$ and $N_{q_2}(k)$ have the **exact same set of nonzero eigenvalues** $\{\mu_\ell\}$. Comparing residues via (5.2) at each $\mu_\ell$ gives
$$\big(\varphi_{\mu_\ell, 1}(-\theta)\big)^2 = \big(\varphi_{\mu_\ell, 2}(-\theta)\big)^2 \qquad \forall \theta \in S^1.$$
Hence $(\varphi_{\mu_\ell, 1} - \varphi_{\mu_\ell, 2})(\varphi_{\mu_\ell, 1} + \varphi_{\mu_\ell, 2}) \equiv 0$ on the connected real-analytic manifold $S^1$. Since the ring of real-analytic functions on $S^1$ is an integral domain, $\varphi_{\mu_\ell, 2} \equiv \pm \varphi_{\mu_\ell, 1}$, so $\operatorname{span}\{\varphi_{\mu_\ell, 1}\} = \operatorname{span}\{\varphi_{\mu_\ell, 2}\}$ (and the Riesz projections (5.1) coincide identically, as the global sign $\pm 1$ cancels in $\varphi(\hat{x})\varphi(-\theta)$).

By Lemma 2.1(1,3), both $N_{q_1}(k)$ and $N_{q_2}(k)$ are trace-class dissipative operators ($\operatorname{Im} N_{q_j}(k) \ge 0$). Applying Lemma 5.1 immediately yields
$$N_{q_1}(k) = N_{q_2}(k) \qquad \forall k \in S.$$
Since $S$ is dense in $(0, k_0)$, continuity/holomorphy gives $N_{q_1}(k) = N_{q_2}(k)$ for all $k \in (0, k_0)$ (and meromorphically for all $k \in (0, \infty) \setminus (\Sigma_{q_1} \cup \Sigma_{q_2})$). By (2.8), $\mathcal{B}_{q_1}(k) = \mathcal{B}_{q_2}(k)$ for all $k > 0$. Finally, Theorem 2 gives $q_1 = q_2$ almost everywhere. $\blacksquare$

### 5.3 Proof of Theorem 4(b) (Baire-Category Genericity in $L^\infty(B_R, \mathbb{R})$)

For any disk $D = B_R$ and $M > 0$, consider the open subset of the Banach space $L^\infty(D, \mathbb{R})$:
$$\mathcal{A}_{\mathbb{R}, M}^{\mathrm{strict}}(D) := \Big\{q \in L^\infty(D, \mathbb{R}) : \operatorname{ess\,inf}_D q > -1,\; \|q\|_{L^\infty(D)} < M\Big\}.$$
Being an open subset of a complete metric space, $\mathcal{A}_{\mathbb{R}, M}^{\mathrm{strict}}(D)$ is a Baire space. Choose $k_*(M) > 0$ small enough that $k^2 \|K_{k,q}\|_{L^2(D) \to L^2(D)} < \frac{1}{2}$ for all $q \in \mathcal{A}_{\mathbb{R}, M}^{\mathrm{strict}}(D)$ and all $k \in (0, k_*(M)]$, and fix any convergent sequence of distinct wavenumbers $k_\ell \to k_\infty$ in $(0, k_*(M))$.

**Theorem 4(b).** *For every $R > 0$ and $M > 0$, the set $\mathcal{S}_{\mathbb{R}, M}(D)$ of contrasts $q \in \mathcal{A}_{\mathbb{R}, M}^{\mathrm{strict}}(D)$ such that $N_q(k_\ell)$ has simple nonzero spectrum for every $\ell \ge 1$ is a **dense $G_\delta$ (residual)** subset of $\mathcal{A}_{\mathbb{R}, M}^{\mathrm{strict}}(D)$ in the $L^\infty(D)$ topology. Every pair $q_1, q_2 \in \mathcal{S}_{\mathbb{R}, M}(D)$ satisfies Theorem 4(a) and hence $B_{q_1} = B_{q_2} \implies q_1 = q_2$ a.e.*

*Proof.* For each $\ell, n \in \mathbb{N}$, define
$$\mathcal{U}_{\ell, n} := \Big\{q \in \mathcal{A}_{\mathbb{R}, M}^{\mathrm{strict}}(D) : \text{every eigenvalue } \mu \text{ of } N_q(k_\ell) \text{ with } |\mu| \ge 1/n \text{ is simple}\Big\}.$$
Then $\mathcal{S}_{\mathbb{R}, M}(D) = \bigcap_{\ell=1}^\infty \bigcap_{n=1}^\infty \mathcal{U}_{\ell, n}$. By the Baire Category Theorem, it suffices to prove that each $\mathcal{U}_{\ell, n}$ is open and dense in $\mathcal{A}_{\mathbb{R}, M}^{\mathrm{strict}}(D)$.

**Openness.** Fix $q \in \mathcal{U}_{\ell, n}$. Since $N_q(k_\ell)$ is compact, its nonzero eigenvalues do not accumulate away from $0$, so there exists $r \in (0, 1/n)$ such that $N_q(k_\ell)$ has no eigenvalues in $[r, 1/n)$ (in particular none on $|\mu| = r$). All finitely many eigenvalues of $N_q(k_\ell)$ in $|\mu| \ge r$ lie in $|\mu| \ge 1/n$ and are therefore simple. Since $q \mapsto N_q(k_\ell)$ is continuous from $L^\infty(D, \mathbb{R})$ to $\mathcal{B}(L^2(S^1))$, continuity of finite systems of eigenvalues (Kato, *Perturbation Theory*, Ch. IV, §3.5) implies that for $\|\tilde{q} - q\|_\infty$ sufficiently small, all eigenvalues of $N_{\tilde{q}}(k_\ell)$ in $|\mu| \ge r$ (hence all in $|\mu| \ge 1/n$) remain simple. Thus $\mathcal{U}_{\ell, n}$ is open.

**Density.** Fix $q_0 \in \mathcal{A}_{\mathbb{R}, M}^{\mathrm{strict}}(D)$ and choose $r \in (0, 1/n)$ avoiding $\{|\mu| : \mu \in \sigma(N_{q_0}(k_\ell))\}$. Let $\mu_1, \dots, \mu_s$ be the distinct real eigenvalues of the compact self-adjoint operator $N_{q_0}(k_\ell)$ in $|\mu| > r$, with eigenspaces $E_a := \ker(N_{q_0}(k_\ell) - \mu_a I)$ of finite dimensions $d_a \ge 1$ ($a = 1, \dots, s$).

For any real perturbation $\delta q \in L^\infty(D, \mathbb{R})$, the real-analytic self-adjoint operator family $t \mapsto N_{q_0 + t \delta q}(k_\ell)$ (for small $|t|$) has Fréchet derivative obtained from $\left.\frac{d}{dt}\right|_{t=0} \big(q (I - k^2 K_k q)^{-1}\big) = (I - k^2 q K_k)^{-1} \delta q (I - k^2 K_k q)^{-1}$: for any orthonormal basis $\{\varphi_{a, 1}, \dots, \varphi_{a, d_a}\}$ of $E_a$, the $d_a \times d_a$ Hermitian first-order perturbation matrix $H^{(a)}(\delta q)$ has entries
$$H^{(a)}_{p, m}(\delta q) := \left\langle \varphi_{a, p},\, \left.\frac{d}{dt}\right|_{t=0} N_{q_0 + t\delta q}(k_\ell)\, \varphi_{a, m} \right\rangle_{L^2(S^1)} = \frac{1}{2\pi} \int_D \delta q(x)\, \overline{w_{a, p}(x)}\, w_{a, m}(x)\, dx, \tag{5.3}$$
where $w_{a, p} := R_{k_\ell, q_0} H_{k_\ell} \varphi_{a, p} \in L^2(D)$.

We claim $\{w_{a, 1}, \dots, w_{a, d_a}\}$ are linearly independent in $L^2(D)$. Indeed, if $\sum_p c_p w_{a, p} = 0$ a.e. on $D$, then $N_{q_0}(k_\ell)(\sum_p c_p \varphi_{a, p}) = \frac{1}{2\pi} H_{k_\ell}^*(q_0 \sum_p c_p w_{a, p}) = 0$; since $\sum_p c_p \varphi_{a, p} \in E_a$ and $\mu_a \neq 0$, this forces $c_p = 0$ for all $p$.

Next, we show that for each fixed $a \in \{1, \dots, s\}$, there exists $\delta q_a \in L^\infty(D, \mathbb{R})$ such that $H^{(a)}(\delta q_a)$ has $d_a$ distinct eigenvalues. Choose $\delta q_a \in L^\infty(D, \mathbb{R})$ maximizing the number $m^*$ of distinct eigenvalues of $H^{(a)}(\delta q_a)$. If $m^* < d_a$, then $H^{(a)}(\delta q_a)$ has a degenerate eigenspace $V \subset \mathbb{C}^{d_a}$ of dimension $d' \ge 2$. Choosing an orthonormal basis of $V$ yields $d'$ linearly independent functions $v_1, \dots, v_{d'} \in \operatorname{span}\{w_{a, p}\} \subset L^2(D)$. The compression $P_V H^{(a)}(\delta q') P_V$ cannot be a scalar multiple of $I_V$ for every $\delta q' \in L^\infty(D, \mathbb{R})$: otherwise, testing against all $\delta q' \in L^\infty(D, \mathbb{R})$ would force $\overline{v_1(x)} v_2(x) = 0$ and $|v_1(x)|^2 = |v_2(x)|^2$ for a.e. $x \in D$, hence $v_1 = v_2 = 0$ a.e., contradiction. Picking $\delta q'$ with $P_V H^{(a)}(\delta q') P_V$ non-scalar, for sufficiently small $\tau > 0$ the matrix $H^{(a)}(\delta q_a + \tau \delta q') = H^{(a)}(\delta q_a) + \tau H^{(a)}(\delta q')$ splits the eigenspace $V$ into $\ge 2$ distinct eigenvalues without merging any already-distinct eigenvalues, contradicting maximality of $m^*$. Thus $m^* = d_a$.

Now consider $\delta q(t_1, \dots, t_s) := \sum_{b=1}^s t_b \delta q_b$. For each $a \in \{1, \dots, s\}$, the discriminant $Q_a(t_1, \dots, t_s) := \operatorname{disc}_\zeta \det(\zeta I_{d_a} - H^{(a)}(\delta q(t)))$ is a real polynomial on $\mathbb{R}^s$ that is nonzero at $t = e_a$. Hence $\prod_{a=1}^s Q_a(t) \not\equiv 0$, so there exists $t^* \in \mathbb{R}^s$ such that $H^{(a)}(\delta q(t^*))$ has $d_a$ distinct eigenvalues simultaneously for all $a = 1, \dots, s$. Setting $q_\varepsilon := q_0 + \varepsilon\, \delta q(t^*)$, for all sufficiently small $\varepsilon > 0$ we have $q_\varepsilon \in \mathcal{A}_{\mathbb{R}, M}^{\mathrm{strict}}(D)$ and, by Rellich–Kato analytic perturbation theory for self-adjoint operators (Kato, Ch. II, §1.1 & Ch. VII), the eigenvalues of $N_{q_\varepsilon}(k_\ell)$ in $|\mu| > r$ have expansions $\mu_a + \varepsilon \lambda_{a, j} + O(\varepsilon^2)$ ($1 \le j \le d_a$) with all $\lambda_{a, 1}, \dots, \lambda_{a, d_a}$ distinct, hence all simple. Thus $q_\varepsilon \in \mathcal{U}_{\ell, n}$ with $\|q_\varepsilon - q_0\|_\infty \to 0$, proving density.

Finally, for any $q_1, q_2 \in \mathcal{S}_{\mathbb{R}, M}(D)$, both $N_{q_1}(k_\ell)$ and $N_{q_2}(k_\ell)$ have simple nonzero spectrum at every $k_\ell$ ($\ell \ge 1$); Steps 2–3 of Theorem 4(a) give $N_{q_1}(k_\ell) = N_{q_2}(k_\ell)$ for all $\ell \ge 1$, and since $k_\ell \to k_\infty \in (0, k_*(M))$, Theorem 2 gives $q_1 = q_2$ a.e. $\blacksquare$

*Remark (Symmetry groups).* Every contrast whose symmetry group is abelian with only 1-dimensional real/complex representations — notably $D_2$-symmetric media (ellipses, rectangles, reflection-symmetric waveguides) — has no symmetry-forced eigenvalue degeneracy, so generically lies inside the simple-spectrum class of Theorem 4(a). Only rotational symmetries $C_n, D_n$ ($n \ge 3$) and $O(2)$ (radial) force 2-dimensional irreducible representations. We resolve the full $O(2)$ radial class unconditionally next.

---

## 6. Unconditional Global Uniqueness for All Radial Contrasts — Real and Complex (Proof of Theorem 5)

**Theorem 5.** *Let $q_1(x) = q_1(|x|)$ and $q_2(x) = q_2(|x|)$ be any two radial admissible contrasts in $L^\infty(B_R, \mathbb{C})$ ($\operatorname{Re} q_j > -1$, $\operatorname{Im} q_j \ge 0$ a.e., arbitrary size, no smoothness assumptions). If $B_{q_1}(\theta, k) = B_{q_2}(\theta, k)$ for all $(\theta, k) \in S^1 \times (0, \infty)$ (or $S^1 \times (0, \varepsilon)$), then $q_1 = q_2$ almost everywhere.*

*Proof.*
**Step 1 (Diagonalization of $N_q(k)$ and parity-mod-2 extraction of $a_0(q; k)$).** Because $q(x) = q(|x|)$ is radial and $K_k(x - y)$ is rotationally and reflection invariant, the Fourier matrix (2.5) of $N_q(k)$ is strictly diagonal:
$$N_{m, n}(k) = \delta_{m, n}\, a_{|m|}(q; k), \qquad a_m(q; k) := 2\pi \int_0^R q(r) J_m(k r) \big(R_{k,q}^{(m)} J_m(k \cdot)\big)(r)\, r\, dr \quad (m \ge 0), \tag{6.1}$$
where $R_{k,q}^{(m)} = (I - k^2 K_{k,q}^{(m)})^{-1}$ is the restriction of $R_{k,q}$ to the $m$-th angular subspace. Substituting into (2.9) (with $P e_m = (-1)^m e_m$) gives, for every $k \in (0, k_0)$ and $z \in \mathbb{C} \setminus \{1/a_m(q; k)\}$,
$$\Psi_q(\theta, k; z) = \sum_{m \in \mathbb{Z}} \frac{(-1)^m a_{|m|}(q; k)}{1 - z a_{|m|}(q; k)} = \frac{a_0(q; k)}{1 - z a_0(q; k)} + \sum_{m=1}^\infty \frac{2(-1)^m a_m(q; k)}{1 - z a_m(q; k)}. \tag{6.2}$$
Notice that $\frac{\alpha}{1 - z\alpha} = \frac{-1}{z - 1/\alpha}$, so for every $\alpha \in \mathbb{C} \setminus \{0\}$, the negative residue of $\Psi_q(\theta, k; z)$ at $z = 1/\alpha$ is an **exact integer**:
$$-\operatorname{Res}_{z = 1/\alpha} \Psi_q(\theta, k; z) = \mathbf{1}_{\{a_0(q; k) = \alpha\}} + 2 \sum_{\substack{m \ge 1 \\ a_m(q; k) = \alpha}} (-1)^m \in \mathbb{Z}. \tag{6.3}$$
Taking (6.3) modulo $2$: $-\operatorname{Res}_{z = 1/\alpha} \Psi_q(\theta, k; z)$ is **odd** if and only if $\alpha = a_0(q; k)$ (when $a_0(q; k) \neq 0$), and **even** for every other $\alpha \neq 0$! Since $\Psi_{q_1}(\theta, k; z) = \Psi_{q_2}(\theta, k; z)$ by Theorem 1, comparing the unique odd-residue pole (or the absence of any odd-residue pole when $a_0 = 0$) forces
$$a_0(q_1; k) = a_0(q_2; k) \qquad \forall k \in (0, k_0). \tag{6.4}$$

Evaluating (6.4) at $k \downarrow 0$ yields $2\pi \int_0^R q_1(r) r\, dr = a_0(q_1; 0) = a_0(q_2; 0) = 2\pi \int_0^R q_2(r) r\, dr$. Taking imaginary parts gives $\int_0^R \operatorname{Im} q_1(r)\, r\, dr = \int_0^R \operatorname{Im} q_2(r)\, r\, dr \ge 0$. We split into two exhaustive cases.

---

**Case 1: Lossless radial contrasts ($\int_0^R \operatorname{Im} q_1(r)\, r\, dr = 0$).**
Since $\operatorname{Im} q_j \ge 0$ a.e., both $\operatorname{Im} q_1 = 0$ a.e. and $\operatorname{Im} q_2 = 0$ a.e., so $q_1, q_2 \in L^\infty([0, R], \mathbb{R})$ are **real-valued** with $1 + q_j(r) > 0$ a.e.

*Step 1a (Exact recovery of the S-wave Weyl–Titchmarsh function $M_q(k^2)$).* For the $m = 0$ radial scattering solution $u(r; k) = J_0(k r) + d_0(k) H_0^{(1)}(k r)$ ($r \ge R$), Green's identity on $B_R$ with $\Delta u + k^2(1+q)u = 0$, $\Delta J_0 + k^2 J_0 = 0$, and the Wronskian $W(J_0, H_0^{(1)})(z) = \frac{2i}{\pi z}$ gives
$$b_0(q; k) := \int_{B_R} q(x) J_0(k|x|) u(|x|; k)\, dx = -\frac{4i}{k^2}\, d_0(k).$$
By the Möbius relation (2.8) on mode $m = 0$, $b_0 = \frac{a_0}{1 - k^2 \lambda(k) a_0}$, so $d_0(k) = \frac{i k^2}{4} \frac{a_0(q; k)}{1 - k^2 \lambda(k) a_0(q; k)}$. Substituting into $u(R; k)$ and $R u'(R; k)$ and using $K_k(R) = \frac{i}{4} H_0^{(1)}(k R) - \lambda(k) J_0(k R)$, $K_k'(R) := \frac{i}{4} (H_0^{(1)})'(k R) - \lambda(k) J_0'(k R)$ yields the exact algebraic identity
$$M_q(k^2) := \frac{R\, u'(R; k)}{u(R; k)} = k R\, \frac{J_0'(k R) + k^2 a_0(q; k) K_k'(R)}{J_0(k R) + k^2 a_0(q; k) K_k(R)} \qquad \forall k \in (0, k_0). \tag{6.5}$$
Since $a_0(q_1; k) = a_0(q_2; k)$ on $(0, k_0)$, we obtain $M_{q_1}(z) = M_{q_2}(z)$ for all $z = k^2 \in (0, k_0^2)$, and hence as meromorphic functions on all of $\mathbb{C}$!

*Step 1b (Exact Möbius reduction to a regular bounded-density Krein string on $[0, 1]$).* Inside $(0, R)$, the unique regular $m = 0$ solution $u_0(r; z) \in H^1(B_R)$ (normalized by $u_0(0; z) = 1$) solves $(r u_0')' + z r(1 + q(r)) u_0 = 0$. Perform the two-step change of variables
$$t := \log(R / r) \in (0, \infty), \qquad x := \frac{1}{1 + t} = \frac{1}{1 + \log(R / r)} \in (0, 1), \qquad w(x; z) := x\, u_0\!\left(R e^{-(1-x)/x}; z\right). \tag{6.6}$$
In terms of $v(t) := u_0(R e^{-t}; z)$, we have $r \frac{d}{dr} = -\frac{d}{dt}$, so $v''(t) + z \rho(t) v(t) = 0$ with $\rho(t) := R^2 e^{-2t}(1 + q(R e^{-t}))$. Differentiating $w(x) = x v((1-x)/x)$ gives $w'(x) = v(t) - \frac{1}{x} v'(t)$ and $w''(x) = \frac{1}{x^3} v''(t)$, hence $w(x; z)$ solves the **regular Krein string equation** on $(0, 1)$:
$$-w''(x; z) = z\, \tilde{\rho}(x)\, w(x; z), \qquad \tilde{\rho}(x) := \frac{R^2}{x^4} e^{-2(1-x)/x} \Big(1 + q\big(R e^{-(1-x)/x}\big)\Big). \tag{6.7}$$
Observe that:
1. Because $e^{-2/x} / x^4 \to 0$ super-exponentially as $x \to 0^+$ and $q \in L^\infty([0, R], \mathbb{R})$ with $1 + q > 0$ a.e., the mass density satisfies **$\tilde{\rho} \in L^\infty((0, 1))$, $\tilde{\rho}(x) > 0$ a.e.**, and $\int_0^1 \tilde{\rho}(x)\, dx < \infty$ (regular at both endpoints $0$ and $1$!).
2. As $x \to 0^+$ ($t \to \infty$, $r \to 0^+$), $u_0(r; z) \to 1$ and $v'(t) = -r u_0'(r; z) = O(r^2) = O(e^{-2t})$, so $w(0; z) = 0$ and $w'(0; z) = 1$.
3. At $x = 1$ ($t = 0$, $r = R$), $w(1; z) = v(0; z) = u_0(R; z)$ and $w'(1; z) = v(0; z) - v'(0; z) = u_0(R; z) + R u_0'(R; z)$, whence
   $$\frac{w'(1; z)}{w(1; z)} = 1 + M_q(z) \qquad \forall z \in \mathbb{C}. \tag{6.8}$$

Now reflect the interval via $y := 1 - x \in (0, 1)$ and set $d\omega(y) := \tilde{\rho}(1 - y)\, dy$, $\phi_b(z, y) := w(1 - y; z)$ (which satisfies $-\phi_b'' = z \phi_b \omega$, $\phi_b(z, 1) = 0$, $\phi_b'(z, 1) = -1$ in the exact notation of Eckhardt, `arXiv:1203.2271`, §2). Let $\phi_a(z, y)$ solve $-\phi_a'' = z \phi_a \omega$ with $\phi_a(z, 0) = 0$, $\phi_a'(z, 0) = 1$. Their Wronskian is $W(z) = \phi_b(z, 0) = w(1; z)$, whose simple positive zeros $\lambda \in \sigma(S)$ are precisely the **poles** of $1 + M_q(z)$. At each pole $z = \lambda \in \sigma(S)$, $\phi_b(\lambda, y) = \phi_b'(\lambda, 0)\phi_a(\lambda, y) = -w'(1; \lambda)\phi_a(\lambda, y)$. By Lagrange's identity $(w' \partial_z w - w \partial_z w')' = \tilde{\rho} w^2$ integrated over $[0, 1]$ at $z = \lambda$,
$$\int_0^1 w(x; \lambda)^2 \tilde{\rho}(x)\, dx = w'(1; \lambda)\, \partial_z w(1; \lambda),$$
so the Eckhardt norming constant $\gamma_\lambda^2 := \int_0^1 |\phi_a(\lambda, y)|^2\, d\omega(y)$ equals
$$\gamma_\lambda^2 = \frac{1}{w'(1; \lambda)^2} \int_0^1 w(x; \lambda)^2 \tilde{\rho}(x)\, dx = \frac{\partial_z w(1; \lambda)}{w'(1; \lambda)} = \left(\operatorname{Res}_{z = \lambda} \big(1 + M_q(z)\big)\right)^{-1}. \tag{6.9}$$
Thus $M_{q_1}(z) = M_{q_2}(z)$ uniquely determines the entire discrete spectral measure $\rho_{\mathrm{spec}} = \sum_{\lambda \in \sigma(S)} \gamma_\lambda^{-2} \delta_\lambda$ of the regular Krein string on $(0, 1)$! By **Eckhardt's Inverse Spectral Uniqueness Theorem** (`arXiv:1203.2271`, Theorem 3.1 / *Int. Math. Res. Not. IMRN* **2014**, no. 13, 3692–3713), $\rho_{\mathrm{spec}}$ uniquely determines the Borel measure $d\omega(y) = \tilde{\rho}(1 - y)\, dy$ on $(0, 1)$. Hence $\tilde{\rho}_1(x) = \tilde{\rho}_2(x)$ a.e. on $(0, 1)$, and inverting (6.7) yields **$q_1(r) = q_2(r)$ a.e. on $(0, R)$**.

---

**Case 2: Absorptive radial contrasts ($\int_0^R \operatorname{Im} q_1(r)\, r\, dr = \int_0^R \operatorname{Im} q_2(r)\, r\, dr > 0$).**
In this case we obtain an elementary, completely self-contained proof without invoking any inverse spectral theorem!

Because $\operatorname{Im} q_j(r) \ge 0$ a.e. and $\int_0^R \operatorname{Im} q_j(r)\, r\, dr > 0$, for **every** integer $m \ge 0$ and both $j \in \{1, 2\}$,
$$\operatorname{Im} \int_0^R q_j(r)\, r^{2m+1}\, dr = \int_0^R \big(\operatorname{Im} q_j(r)\big)\, r^{2m+1}\, dr > 0.$$
Consequently, the leading coefficient $c_m(q_j) := \frac{2\pi}{(2^m m!)^2} \int_0^R q_j(r)\, r^{2m+1}\, dr$ is **strictly nonzero** for every $m \ge 0$! From (6.1), using $J_m(k r) = \frac{(k r)^m}{2^m m!}(1 + O(k^2))$ and $R_{k, q_j}^{(m)} = I + O(k^2)$ uniformly in $m$, we have for each fixed $m \ge 1$,
$$a_m(q_j; k) = c_m(q_j)\, k^{2m} + O_m(k^{2m+2}) \qquad (k \downarrow 0), \qquad c_m(q_j) \neq 0, \tag{6.10}$$
while uniformly for **all** $m \ge 0$ and $k \in (0, k_0)$ (using $|J_m(k r)| \le \frac{(k r / 2)^m}{m!}$ and $\|R_{k, q_j}^{(m)}\|_{L^2 \to L^2} \le 2$),
$$|a_m(q_j; k)| \le 4\pi \|q_j\|_\infty \frac{(k R / 2)^{2m}}{(m!)^2} \frac{R^2}{2m + 2}. \tag{6.11}$$

Subtracting the already-equal $m = 0$ term from (6.2), we have $\tilde{\Psi}_{q_1}(k; z) = \tilde{\Psi}_{q_2}(k; z)$ identically, where
$$\tilde{\Psi}_q(k; z) := \frac{1}{2}\left(\Psi_q(\theta, k; z) - \frac{a_0(q; k)}{1 - z a_0(q; k)}\right) = \sum_{m=1}^\infty \frac{(-1)^m a_m(q; k)}{1 - z a_m(q; k)}.$$
Fix any integer $M \ge 1$ and choose $A_M > \max_{j \in \{1, 2\}} |c_M(q_j)|^{-1}$. By (6.11), for all $m > M$ we have $|a_m(q_j; k)| \le C_M k^{2M+2}$ uniformly in $m > M$, so for sufficiently small $k > 0$ every pole $1/a_m(q_j; k)$ with $m > M$ lies strictly outside the disk $|z| \le 2 A_M k^{-2M}$. Meanwhile, by (6.10), for sufficiently small $k > 0$ the first $M$ modes satisfy
$$|a_1(q_j; k)| > |a_2(q_j; k)| > \dots > |a_M(q_j; k)| > \frac{1}{2 A_M} k^{2M}.$$
Therefore, inside the disk $|z| \le 2 A_M k^{-2M}$, $\tilde{\Psi}_{q_j}(k; z)$ has **exactly $M$ simple, uncancelled poles** $z_m^{(j)}(k) = 1/a_m(q_j; k)$ ($m = 1, \dots, M$), strictly ordered by modulus: $|z_1^{(j)}(k)| < |z_2^{(j)}(k)| < \dots < |z_M^{(j)}(k)|$. Since $\tilde{\Psi}_{q_1}(k; z) = \tilde{\Psi}_{q_2}(k; z)$, their poles in modulus order must coincide:
$$a_m(q_1; k) = a_m(q_2; k) \qquad \forall m = 1, \dots, M, \text{ for all sufficiently small } k > 0.$$
Dividing by $k^{2m}$ and letting $k \downarrow 0$ via (6.10) yields $c_m(q_1) = c_m(q_2)$, i.e.,
$$\int_0^R q_1(r)\, r^{2m+1}\, dr = \int_0^R q_2(r)\, r^{2m+1}\, dr \qquad \forall m = 0, 1, 2, \dots$$
Substituting $s = r^2 \in [0, R^2]$ gives $\int_0^{R^2} \big(q_1(\sqrt{s}) - q_2(\sqrt{s})\big) s^m\, ds = 0$ for all $m \ge 0$. By the Weierstrass Approximation Theorem on $[0, R^2]$, $q_1 = q_2$ almost everywhere. $\blacksquare$

---

## 7. Unconditional Biharmonic-Cubic Moment Invariants (Proof of Theorem 6)

Write $z = x_1 + i x_2$, $M_{a, b}(q) := \int_D q(x) z^a \bar{z}^b\, dx$, and for $f, g \in L^\infty(D, \mathbb{C})$ define the bilinear logarithmic interaction
$$\mathcal{E}_0(f, g) := -\frac{1}{2\pi} \iint_{D \times D} f(x) \log|x - y|\, g(y)\, dx\, dy.$$

**Theorem 6.** *Let $q_1, q_2 \in L^\infty(D, \mathbb{C})$ be any two admissible contrasts (no spectral, symmetry, realness, or smallness assumptions) with $B_{q_1} = B_{q_2}$ on $S^1 \times (0, \varepsilon)$. Then:*
1. *All harmonic moments coincide: $M_{m, 0}(q_1) = M_{m, 0}(q_2)$ and $M_{0, m}(q_1) = M_{0, m}(q_2)$ for all $m \ge 0$.*
2. *Whenever the common total mass $M_{0,0} := \int_D q_1\, dx = \int_D q_2\, dx \neq 0$, the non-harmonic moments $M_{1,1}(q)$, $M_{2,1}(q)$, $M_{1,2}(q)$ and the logarithmic energies $\mathcal{E}_0(q, q)$, $\mathcal{E}_0(q, z q)$, $\mathcal{E}_0(q, \bar{z} q)$ are all uniquely determined by $F_q^{(0)}$ and $F_q^{(1)}$, hence equal for $q_1$ and $q_2$.*
3. *Consequently, if $M_{0,0} \neq 0$ and $q_1 - q_2$ on $D = B_R$ has the form $h(x) + c_0 |z|^2 + c_1 |z|^2 z + c_{-1} |z|^2 \bar{z}$ with $h$ harmonic on $B_R$ (in particular, if $q_1 - q_2 \in \mathcal{P}_3(\mathbb{R}^2)$ is any cubic polynomial on $B_R$), then $q_1 = q_2$ a.e.*

*Proof.*
Set $w := e^{i \phi_\theta} \in S^1$ and $u := e^{i \phi_\omega} \in S^1$, so $\theta \cdot x = \frac{1}{2}(z w^{-1} + \bar{z} w)$. By Theorem 1, $F_q^{(0)}(w, k) = \psi_q(w, w; k)$ and $F_q^{(1)}(w, k) = k^2 [u^0]\big(\psi_q(w, u; k) \psi_q(w, -u; k)\big)$ (where $[u^0]$ denotes the angular average over $u \in S^1$) are identical for $q_1$ and $q_2$.

Expanding $\psi_q(w_1, w_2; k) = \int_D q(x) e^{\frac{i k}{2}(z(w_1^{-1} + w_2^{-1}) + \bar{z}(w_1 + w_2))}\, dx + k^2 \iint q(x) e^{\frac{i k}{2}(z_x w_1^{-1} + \bar{z}_x w_1)} K_0(x - y) q(y) e^{\frac{i k}{2}(z_y w_2^{-1} + \bar{z}_y w_2)}\, dx\, dy + O(k^4)$:
- **Harmonic moments:** Extracting $[k^m w^{\mp m}] F_q^{(0)}(w, k) = \frac{i^m}{m!} M_{m, 0}(q)$ (respectively $M_{0, m}(q)$) gives (1).
- **Mode $m = 0$ ($[k^2 w^0] F_q^{(0)}$ and $[k^4 w^0] F_q^{(1)}$):** Direct expansion (verified symbolically and numerically in `verify.py`) yields
  $$c_0^{(0)} := [k^2 w^0] F_q^{(0)} = \mathcal{E}_0(q, q) - M_{1,1}(q), \tag{7.1}$$
  $$c_1^{(0)} := [k^4 w^0] F_q^{(1)} = M_{0,0}\big(2 \mathcal{E}_0(q, q) - M_{1,1}(q)\big). \tag{7.2}$$
  (The $M_{1,0} M_{0,1}$ cross-terms cancel identically in the $u$- and $w$-averages.) Solving the $2 \times 2$ linear system (7.1)–(7.2) (determinant $-M_{0,0} \neq 0$) immediately isolates both:
  $$M_{1,1}(q) = \frac{c_1^{(0)} - 2 M_{0,0} c_0^{(0)}}{M_{0,0}}, \qquad \mathcal{E}_0(q, q) = \frac{c_1^{(0)} - M_{0,0} c_0^{(0)}}{M_{0,0}}. \tag{7.3}$$
- **Mode $m = 1$ ($[k^3 w^{-1}] F_q^{(0)}$ and $[k^5 w^{-1}] F_q^{(1)}$):** Direct expansion yields
  $$c_0^{(1)} := [k^3 w^{-1}] F_q^{(0)} = i\left(\mathcal{E}_0(q, z q) - \frac{1}{2} M_{2, 1}(q)\right), \tag{7.4}$$
  $$c_1^{(1)} := [k^5 w^{-1}] F_q^{(1)} = i\left(M_{0,0} \mathcal{E}_0(q, z q) - \frac{3}{8} M_{0,0} M_{2, 1}(q) + M_{1,0} \mathcal{E}_0(q, q) + \frac{1}{8} M_{0,1} M_{2,0} - \frac{1}{4} M_{1,0} M_{1,1}\right). \tag{7.5}$$
  Notice that $\mathcal{E}_0(q, z q)$ cancels identically in $c_1^{(1)} - M_{0,0} c_0^{(1)}$:
  $$\frac{c_1^{(1)} - M_{0,0} c_0^{(1)}}{i} = \frac{1}{8} M_{0,0} M_{2,1}(q) + M_{1,0} \mathcal{E}_0(q, q) + \frac{1}{8} M_{0,1} M_{2,0} - \frac{1}{4} M_{1,0} M_{1,1}. \tag{7.6}$$
  Since $M_{0,0} \neq 0$ and every other term on the right-hand side is already uniquely determined by (1) and (7.3), both $M_{2,1}(q)$ and $\mathcal{E}_0(q, z q)$ are uniquely determined! Replacing $w^{-1}$ by $w^{+1}$ identically determines $M_{1,2}(q)$ and $\mathcal{E}_0(q, \bar{z} q)$, proving (2).
- **Cubic-plus-harmonic difference uniqueness (3):** Let $d := q_1 - q_2 = h(x) + c_0 |z|^2 + c_1 |z|^2 z + c_{-1} |z|^2 \bar{z}$ on $B_R$, with $h$ harmonic on $B_R$. Expand $h$ in $L^2(B_R)$ as $h = \sum_{m \ge 0} \alpha_m z^m + \sum_{m \ge 1} \beta_m \bar{z}^m$. Testing $\int_{B_R} d\, \bar{z}^m\, dx = 0$ and $\int_{B_R} d\, z^m\, dx = 0$ kills $\alpha_m = \beta_m = 0$ for all $m \ge 2$ (by angular orthogonality on $B_R$). For $m = 0$, $d$ projects onto $\operatorname{span}\{1, |z|^2\}$, where $\int_{B_R} d\, dx = \int_{B_R} d |z|^2\, dx = 0$ forces $\alpha_0 = c_0 = 0$ (Gram determinant $\frac{R^4}{12} > 0$). For $m = +1$ (resp. $-1$), $d$ projects onto $\operatorname{span}\{z, |z|^2 z\}$ (resp. $\{\bar{z}, |z|^2 \bar{z}\}$), where $\int_{B_R} d \bar{z} = \int_{B_R} d |z|^2 \bar{z} = 0$ forces $\alpha_1 = c_1 = 0$ (and $\beta_1 = c_{-1} = 0$). Hence $d \equiv 0$ a.e. on $B_R$. (For $\mathcal{P}_3(B_1)$, the exact $10 \times 10$ normalized monomial Gram determinant equals $1/9393093476352 > 0$.) $\blacksquare$

---

## 8. Independent Verification Summary (`submission/verify.py`)

The standalone script `submission/verify.py` (running in `< 10 s` under `python3 -B -I -W error`) independently verifies every theorem and negative control:
1. **Theorem 1 (Green splitting):** $|G_k(r) - \lambda(k) J_0(k r) - K_k^{\text{series}}(r)| \le 2.22 \times 10^{-16}$ and $|\operatorname{Im} K_k| \le 1.39 \times 10^{-16}$.
2. **Theorem 3 (Benchmark $q_*$):** Exact `Fraction` proof of admissibility ($\min q_* = -1876/2175 > -1$), vanishing harmonic moments, exact $k^2$ cancellation ($I_2 = \mathcal{E}_0 = \pi/87$), and independent continuous radial ODE verification confirming $k^{-6} \overline{F}_{q_*}^{(1)}(k) \to \pi^2 / 60552$ to relative error $3.10 \times 10^{-8}$.
3. **Theorem 5 (Real & complex 3-layer radial PDEs):** Exact Bessel/Hankel matching confirms odd-parity residue extraction of $a_0(k)$ (`mult = 1.000000000000`), algebraic recovery of $M_q(k^2)$ (`err = 2.78e-17`), independent ODE integration of the Möbius-reduced regular Krein string on $[0, 1]$ (`err = 6.28e-12`), and $k \downarrow 0$ pole separation of the complex absorptive radial medium recovering Hausdorff moments $m = 0..3$ to relative error $5.03 \times 10^{-5}$.
4. **Theorems 1, 2, 4 (Continuous 2D non-radial Lippmann–Schwinger solver):** For both real and complex absorptive non-symmetric contrasts of large amplitude ($|q| > 1$), verifies $P$-symmetry (`< 3e-15`), self-adjointness / dissipativity $\operatorname{Im} N_q(k) \ge 0$, Möbius identity (`< 3e-15`), **full multistatic far-field operator reconstruction from backscattering Cauchy contour residues alone** (`4.03e-11` real, `1.57e-11` complex), and $O(k^2)$ convergence of the complex-direction Fourier limit $\lim_{k\downarrow 0} \psi_q(\hat{x}(k), \theta(k); k) = \widehat{q}(-\xi)$ (`halving ratio = 3.995`).
5. **Theorem 6 (Cubic moments):** Exact $10 \times 10$ cubic Gram determinant $= 1/9393093476352 > 0$, plus continuous 2D numerical recovery of $M_{1,1}$ (`rel err 2.83e-10`) and $M_{2,1}$ (`rel err 5.40e-08`).
6. **Negative controls:** Confirms omitting $\lambda(k)$ breaks the Möbius identity (`err = 1.71`), gain media ($\operatorname{Im} q < 0$) violate dissipativity (`min eig = -1.78`), and a $D_3$-symmetric real contrast exhibits genuine multiplicity-$2$ eigenvalues (`gap = 5.55e-16`), sharpening the exact boundary of Theorem 4's simple-spectrum hypothesis.

---

## 9. References

1. Y. Guo and X. Liu, *A quantitative direct sampling method for inhomogeneities from multi-frequency backscattering measurements*, `arXiv:2604.25583v1` (28 April 2026), §1–§2 and Theorem 2.1.
2. F. Cakoni and M. S. Vogelius, *Transmission Eigenvalues and Non-scattering*, `arXiv:2602.06250v1` (5 February 2026), §1, pp. 1–2.
3. K. El Maddah, M. Lassas, T. Liimatainen, V. Pohjola and T. Tyni, *Reconstruction for an inverse scattering problem with a Kerr type nonlinearity*, `arXiv:2606.13337v1` (11 June 2026), Abstract and §1.
4. J. Eckhardt, *Two inverse spectral problems for a class of singular Krein strings*, `arXiv:1203.2271` (*Int. Math. Res. Not. IMRN* **2014**, no. 13, 3692–3713), §2 and Theorem 3.1.
5. Proposer supporting repository (`OP-0003-planar-backscatter-uniqueness`), `https://github.com/hmyuuu/OP/tree/23e08c1ef22c263ee7b1c5f7e890de4303c6a664/research/OP-0003-planar-backscatter-uniqueness`.
6. NIST Digital Library of Mathematical Functions (DLMF), §10.2.2, §10.4.3, §10.8.2, §10.17.
7. D. Colton and R. Kress, *Inverse Acoustic and Electromagnetic Scattering Theory*, 4th ed., Springer, 2019, Ch. 8.
8. B. Simon, *Trace Ideals and Their Applications*, 2nd ed., AMS, 2005, Theorems 3.3, 3.5, 3.7 (Fredholm determinants and Lidskii's theorem).
9. T. Kato, *Perturbation Theory for Linear Operators*, 2nd ed., Springer, 1976, Ch. II and Ch. IV §3.5.
