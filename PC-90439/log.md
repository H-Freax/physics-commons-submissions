# Research Log — PC-90439 (Planar Multi-Frequency Backscattering Uniqueness)

All timestamps are UTC (`2026-12-19`).

- **2026-12-19T20:22Z — Primary source and workspace audit.**
  - Inspected repository layout and `.github/ISSUE_TEMPLATE/submit-solution.yml`.
  - Downloaded and read the proposer's `OP-0003-planar-backscatter-uniqueness` materials (`proposal.md`, `README.md`, `sources.md`, `verify_all.py`) at commit `23e08c1ef22c263ee7b1c5f7e890de4303c6a664`.
  - Downloaded and inspected `arXiv:2604.25583v1` (Guo & Liu, 28 Apr 2026, full LaTeX source `main.tex`), confirming Theorem 2.1 covers affine differences on $B_R$ and the general uniqueness problem for $\mathcal{M}_f$ is open. Also inspected metadata and scope of `arXiv:2602.06250v1` (Cakoni & Vogelius) and `arXiv:2606.13337v1` (El Maddah et al.), plus classical backscattering literature (Eskin–Ralston 1991, Stefanov–Uhlmann 1997, Wang 1998, Rakesh–Uhlmann 2014).

- **2026-12-19T20:25Z — Key structural discovery: 2D $\lambda(k)$-resolvent factorization (Theorem 1).**
  - Observed that the 2D outgoing Green function splits exactly as $G_k(x - y) = \lambda(k) J_0(k|x-y|) + K_k(x-y)$ with $\lambda(k) = \frac{i}{4} - \frac{\log(k/2)+\gamma}{2\pi}$ and $K_k$ purely real and entire in $k^2$. Verified to machine precision (`diff = 0.0`) with `mpmath`.
  - Factored $(I - k^2 T_{k,q})^{-1} = (I - k^2 \lambda(k) R_k J_{k,q})^{-1} R_k$ with $R_k = (I - k^2 K_{k,q})^{-1}$ holomorphic near $k = 0$ for arbitrary $\|q\|_\infty$.
  - Using $J_0(k|x-y|) = \frac{1}{2\pi} \int_{S^1} p_\omega(x) p_{-\omega}(y)\, d\omega$, proved $F_q^{(r)}(\theta, k) = 2\pi k^{2r} (P N_q(k)^{r+1})(\theta, \theta)$ and the exact Möbius relation $\mathcal{B}_q(k) = N_q(k)(I - k^2\lambda(k) N_q(k))^{-1}$.
  - Proved via the lexicographically ordered asymptotic scale $\{k^n \lambda(k)^r\}$ as $k \downarrow 0$ that backscattering data uniquely determine the full meromorphic resolvent diagonal $\Psi_q(\theta, k; z) = 2\pi(N_q(k)(I - z N_q(k))^{-1})(-\theta, \theta)$.

- **2026-12-19T20:28Z — Discovery of full far-field reconstruction, Theorem 2, Theorem 3, and Theorem 4.**
  - Discovered that for a simple eigenvalue $\mu$ of the $P$-symmetric operator $N_q(k)$, the Riesz projection has kernel $\Pi_\mu(\hat{x}, \theta) = \varphi_\mu(\hat{x})\varphi_\mu(-\theta)$, so $\operatorname{Res}_{z=1/\mu} \Psi_q(\theta, k; z) = -2\pi \varphi_\mu(-\theta)^2$; analytic square-root extraction recovers $\varphi_\mu$ up to $\pm 1$, which cancels in $\Pi_\mu$.
  - Proved dissipativity $\operatorname{Im} N_q(k) \ge 0$ for all admissible complex contrasts ($\operatorname{Im} q \ge 0$) and self-adjointness for real $q$, yielding a self-contained Dissipative Completeness Lemma via Lidskii's theorem ($N_q(k)|_{M^\perp} = 0$).
  - Derived the 5-line complex-direction Fourier reconstruction $\lim_{k\downarrow 0} \psi_q(\hat{x}(k), \theta(k); k) = \widehat{q}(-\xi)$ on $\mathbb{S}^1_{\mathbb{C}} \times \mathbb{S}^1_{\mathbb{C}}$ (Theorem 2).
  - Tested full multistatic far-field reconstruction from backscattering data alone on non-symmetric real and complex absorptive 2D problems; achieved $\sim 10^{-15}$ accuracy on discrete test models.
  - Derived the 6-line unconditional proof of global non-invisibility ($B_q \equiv 0 \implies q = 0$ a.e.) for all admissible real and complex contrasts via the $k^2$ balance $I_2(q) = \mathcal{E}_0(q)$ and the $k^6\lambda(k)$ rank-3 trace limit $\operatorname{Tr}(P L_q^2) = \frac{1}{8}\mathcal{E}_0(q)^2 > 0$ (Theorem 3).

- **2026-12-19T20:33Z — Radial uniqueness (real and complex, Theorem 5) and Baire-category genericity (Theorem 4(b)).**
  - Proved parity-mod-2 residue extraction of $a_0(q; k)$ from $\Psi_q(\theta, k; z)$ for arbitrary radial contrasts (despite multiplicity-$2$ eigenvalues for all $m \ge 1$).
  - Derived the exact Möbius transformation $x = (1 + \log(R/r))^{-1}$ mapping the singular radial Helmholtz ODE $(r u')' + k^2 r(1+q)u = 0$ on $(0, R)$ to a regular bounded-density Krein string $-w'' = k^2 \tilde{\rho}(x) w$ on $[0, 1]$ with $w'(1)/w(1) = 1 + M_q(k^2)$.
  - Downloaded and audited `arXiv:1203.2271` (Eckhardt, *IMRN* 2014) to verify symbol-by-symbol agreement between our norming constants $\gamma_\lambda^2 = (\operatorname{Res}_{z=\lambda}(1 + M_q(z)))^{-1}$ and Theorem 3.1 (`thmISPee`), closing the lossless real radial case unconditionally.
  - Discovered the elementary pole-separation proof for all complex absorptive radial contrasts ($\operatorname{Im} q \not\equiv 0 \implies \operatorname{Im}\int_0^R q r^{2m+1}\, dr > 0 \implies$ strict $k^{2m}$ separation of all poles $1/a_m(q; k)$ as $k \downarrow 0 \implies$ all Hausdorff moments recovered $\implies q_1 = q_2$ a.e. by Weierstrass approximation).
  - Rigorously audited the genericity proof for Theorem 4(b): caught and eliminated a potential single-frequency zero-crossing pitfall ($D(t,z)=(1-(1-t)z)^2$) by intersecting open dense sets $\mathcal{U}_{\ell, n}$ over a convergent wavenumber sequence $k_\ell \to k_\infty$ in the Baire space $\mathcal{A}_{\mathbb{R}, M}^{\mathrm{strict}}(B_R)$, proved local simultaneous Hermitian splitting via first-order perturbation theory.
  - Also caught an earlier non-even-parity remark on $\operatorname{Tr}(P\Pi_\mu)$ (only integer when $P$ commutes with $N_q$, as in radial/even media) and ensured Theorem 4(a) assumes simple spectrum for both contrasts cleanly.

- **2026-12-19T20:38Z — Cubic-plus-harmonic moment invariants (Theorem 6) and admissible zero-$k^2$ benchmark $q_*$.**
  - Verified with SymPy that $F_q^{(0)}$ and $F_q^{(1)}$ isolate $M_{1,1}, M_{2,1}, M_{1,2}$ and $\mathcal{E}_0(q,q), \mathcal{E}_0(q,zq), \mathcal{E}_0(q,\bar{z}q)$ unconditionally whenever $M_{0,0} \neq 0$, upgrading Guo–Liu Theorem 2.1 from affine (3 parameters) to cubic-plus-harmonic differences (10 cubic parameters + all harmonic modes).
  - Constructed the exact rational admissible polynomial contrast $q_*(x) = \frac{300|x|^4 - 296|x|^2 + 48}{29}\mathbf{1}_{|x|\le 1}$ ($\min q_* = -1876/2175 > -1$, all harmonic moments zero, $I_2 = \mathcal{E}_0 = \pi/87$ so $[k^2]F_{q_*}^{(0)} = 0$ identically, yet $\lim_{k\downarrow 0} k^{-6}\overline{F}_{q_*}^{(1)}(k) = \pi^2/60552 > 0$).

- **2026-12-19T20:42Z — Independent numerical/symbolic verification and deliverable assembly.**
  - Built `submission/verify.py` testing all six theorems via exact `fractions.Fraction` arithmetic, continuous radial ODE integration, exact 3-layer Bessel/Hankel matching, Möbius-reduced Krein-string ODE integration, continuous 2D non-radial Lippmann–Schwinger quadrature with Cauchy-contour full far-field reconstruction from backscattering residues alone, complex-direction Fourier limit, and three negative controls (including $D_3$ multiplicity-$2$ degeneracy).
  - Fixed a residue prefactor check in `test_theorem5_radial` (residue of $a_0/(1 - z a_0)$ at $1/a_0$ is $-1$, not $-1/a_0$) and improved analytic square-root continuation on $S^1$ using max-modulus start + cubic extrapolation.
  - Copied `submission/` to a fresh temporary directory and verified clean execution under `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B -I -W error verify.py`: all checks passed in `0.68 s`, output saved verbatim to `check_output.txt`.
  - Authored `submission/solution.md`, `README.md`, `log.md`, and `ISSUE_DRAFT.md`, and verified strict privacy/hygiene compliance.
