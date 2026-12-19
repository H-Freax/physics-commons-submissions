# Work Log — PC-90393 (Odd Mirror-Symmetric Coorbital Rings)

All timestamps in local time (UTC+8), 2026-12-19.

## 16:45 — Workspace inspection & prior submissions check
- Checked `gh issue list -R OpenRSI-Foundation/physics-commons --state all --search "PC-90393"`: only problem proposal `#3406` exists (no prior solution submissions).
- Viewed `#3406` and fetched proposer's `proof.md` (`DelicateNorman/odd-coorbital-masses@200a683a`) to `/tmp/pc90393_ref/proof.md`.
- Noted proposer's partial results: $R_N < \infty$ for all odd $N \ge 9$ via small axial cluster (unbounded $R$); sign-change bound $N \le C R^{201} s$; certified witnesses $R_9 < 10$ ($9.482$), $R_{11} < 13$ ($12.667$), $R_{17} < 4.77$ ($4.762$, $s=8$).
- Located Python environment `python3` (NumPy 1.26.4, SciPy 1.15.3, mpmath 1.3.0, SymPy 1.14.0).

## 16:47 — Hypothesis 1 (Failed): $p$-fold periodic replication / limiting $1/r^2$ kernel `g_inf`
- Tested whether replicating an odd $q$-site cell $p$ times around $S^1$ yields a limiting periodic inverse-square kernel $g_\infty(y) = (4\pi^2)^{-1}(\psi_1(y/2\pi) - \psi_1(1 - y/2\pi))$ with rank drops (which would give bounded $R$ for $N = pq$).
- Ran `least_squares` (`trf`) across $n = 2, 3, 4, 5, 6$ (60 trials each):
  - `g_inf`: **0/300** rank drops.
  - `f_pure` ($f(t)$ without $-\sin t$): **0/300** rank drops.
  - `f_coorb` (full kernel): $n=2,3 \to 0/40$; $n=4$ ($N=9$) $\to 14/40$ positive (best $R = 1.9526$, $\max D = 0.5189$); $n=5$ ($N=11$) $\to 23/40$ positive (best $R = 3.7968$).
- **Key insight from this failure:** The $-\sin t$ term is solely responsible for the rank drops via an exact **rank-1 parity decomposition**: $A_{\mathrm{coorb}} = A_{\mathrm{pure}} - s c^T$, where $s_i = \sin x_i$ and $c = (1, 2\cos x_1, \dots, 2\cos x_n)^T$.

## 16:49 — Scaling of $A_{\mathrm{pure}}$, regular $N$-gon spectrum, and initial $N=9..41$ search
- Random `least_squares` search on `f_coorb`: found positive $D > 0.1$ solutions for $N=9$ ($R=2.00$), $N=11$ ($3.33$), $N=13$ ($3.31$), $N=15$ ($7.15$), $N=17$ ($8.68$), $N=19$ ($13.00$), $N=21$ ($25.81$), none for $N=25, 31, 41$ with unguided starts.
- Checked regular odd $N$-gon spectrum of $F_{\mathrm{pure}}$:
  - Minimum nonzero eigenvalue occurs at the Nyquist mode $k = (N-1)/2$: $\lambda_n / N \to \frac{\ln 2}{2\pi} \approx 0.110318$ (linear in $N$).
  - Mode $k=1$ grows as $\lambda_1 \sim \frac{N}{\pi}\log N$, so $s^T (A_{\mathrm{pure}}^T)^+ c$ decays as $O(1/\log N)$ ($1.180$ at $N=9$, $0.927$ at $N=13$, $0.801$ at $N=17$, $0.373$ at $N=161$).
- Direct positive-mass optimizer `solve_min_R` ran up to $N = 31$ (stopped after coordinator ping at 17:01): found $D = 0.12$ equilibria with $R$ climbing steadily ($N=9: 2.34$, $N=13: 2.96$, $N=15: 4.63$, $N=17: 7.32$, $N=19: 8.47$, $N=21: 14.42$, $N=25: 20.56$, $N=31: 30.36$).

## 17:04 — Hypothesis 2 (Failed): Boundary layer near regular even $2n$-gon + origin
- Tested starting near exact regular even $2n$-gon + axial site at $0$ (where $B^T v_{\mathrm{alt}} = 0$ identically and only $b^T v = O(N^2)$ fails).
- `f_pure` again gave 0 rank drops across $N=13, 17, 21, 29$.
- Proved analytically why the 1D half-line $1/t^2$ boundary layer cannot solve $B_{\mathrm{1D}}^T v = 0$: $v^T B_{\mathrm{1D}}^T v = \sum_{j,k} \frac{v_j v_k}{(x_j+x_k)^2} = \int_0^\infty t(\sum_j v_j e^{-tx_j})^2 dt > 0$ for all $v \ne 0$.
- Global 2D grid + Nelder-Mead check on `f_pure` for $n=2,3,4,5$ found $\sigma_{\min}(A_{\mathrm{pure}}) \ge 0.22849$ everywhere.

## 17:19 — Smooth log-gap optimizer, positive-mass parametrization $x(w)$, and SSH discovery
- Switched to collision-free softmax log-gap parametrization with exact analytical Jacobians (`fast_opt.py` and `shrink_R`); found $N=17$ ($R=4.71$), $N=21$ ($R=9.24$), $N=25$ ($R=11.34$), $N=31$ ($R=18.19$, $s=22$).
- Maximized $s^T (A_{\mathrm{pure}}^T)^+ c$ over configurations with bounded gap ratio $\le 4$ (without positivity of $u$): optimizer discovered an explicit **SSH dimerized domain-wall** configuration (`LONG, SHORT, ..., [SHORT, SHORT], ...`) achieving $\sigma_{\min}(A_{\mathrm{pure}}) \approx 0.34$ and $s^T v \approx 4.9 - 5.1$ for $N = 31, 41, 51, 61$, with mixed-sign $w_{\mathrm{null}}$.
- Parametrized positive symmetric equilibria directly via $w \in [1, K]^{n+1} \mapsto x(w)$ (unique minimizer of strictly convex pure inverse-chord energy):
  - For $K = 5$: $\max_{w \in [1, 5]^{n+1}} s^T (A_{\mathrm{pure}}^T)^+ c$ dropped monotonically: $N=9 \to 1.967$, $N=13 \to 1.282$, $N=17 \to 1.066$, $N=21 \to 0.942 < 1$, $N=25 \to 0.846 < 1$, while $\sigma_{\min}(A_{\mathrm{pure}})/N$ stayed $\ge 0.064$.
  - Tested multi-period (`H-L`, `H-L-L`, `HHLL`, `H-L-L-L-L`), domain-wall, spike, and i.i.d. random binary `{1, K}` mass profiles up to $K = 100$ and $N = 161$: in every case $\sigma_{\min}(A_{\mathrm{pure}})/N$ stayed bounded below by a positive constant $\Omega(1/K)$ and $s^T v \to 0$ as $O(1/\log N)$.

## 17:28 — Analytical breakthroughs (Theorems 1–4)
- **Theorem 1:** Applied Parseval's identity to the moving-arc integral $\int_{m_*}^{1/2} \|\rho_r - 1\|_2^2 dr/r \le \log(2R) + 2 + 2\pi^2$, using $(\sin u/u)^2 \ge 1 - u^2/3$ on $(0, \pi/2]$ to prove explicit Fourier decay, dipole extinction $\alpha^2 + \beta^2 \le \frac{\log(2K)+2+2\pi^2}{2(\log(N/(2K)) - \pi^2/24)}$, and spectral-gap collapse $\sigma_{\min}(A_{\mathrm{pure}}) = O_K(N/(D\sqrt{\log N}))$.
- **Theorem 2:** Replaced the single-threshold cutoff in Zhang–Cui §12 by exact integration of $(D - sr)^2 dr/r$ over $[m_*, D/s]$, halving the exponent from $R^{201}$ to $R^{101}$ (generally $R^{1 + 1/D^2}$).
- **Theorem 3:** Derived the exact integral identity $\lambda_k = \frac{N^2}{4\pi^2}\sin\frac{2\pi k}{N}\int_0^\infty \frac{x\tanh(Nx/2)}{\cosh x - \cos(2\pi k/N)}dx$ (initially missed the $\tanh(Nx/2)$ sign in the finite geometric sum, caught immediately by numerical check against quadrature, then matched to $6.6 \times 10^{-16}$ in float64 and $2.98 \times 10^{-40}$ in `mpmath`). Caught the $-\frac{1}{24}\operatorname{sgn}(t)$ jump discontinuity in the midpoint remainder $R(\phi,\psi)$ and handled it cleanly via $\Psi \in C^4$ + bounded-variation discrete summation by parts, proving $\sigma_{\min}(A_{\mathrm{pure}}) = \Omega_\Psi(N)$ and $\operatorname{rank}(A_{\mathrm{coorb}}) = n$ for all sufficiently large odd $N \ge N_0(\Psi)$.
- **Theorem 4:** Proved exact nearest-neighbor telescoping $U F_{\mathrm{NN}} U = W(S^{-1} - S)$ for arbitrary disordered positive equilibria (verified to $2.43 \times 10^{-63}$), explaining why positivity destroys the SSH domain-wall zero mode.

## 17:44 — High-precision polishing and 60-digit interval certification (Theorem 5)
- Shrunk and polished 7 odd-ring witnesses ($N = 9, 11, 13, 15, 17, 19, 21$) to $|G| \le 10^{-61}$ in 65-digit `mpmath` Newton's method, saving exact coordinates to `results/PC-90393/submission/witnesses_data.json`.
- Wrote standalone 60-digit interval verifier `results/PC-90393/submission/verify.py` implementing Krawczyk/Kantorovich zero certification, Krawczyk linear-system enclosure, unique $\pi$-gap orthogonal symmetry proof, independent full $N \times N$ Cartesian residual check, and verification of Theorems 1–4.
- Executed `verify.py` on a fresh copy in `/tmp/pc-check-PC-90393` and saved full output to `results/PC-90393/check_output.txt`. All 7 witnesses and all 4 analytical theorem checks passed with outward interval rounding:
  - $R_9 < 1.933876$, $R_{11} < 3.470893$, $R_{13} < 2.772032$, $R_{15} < 5.360321$, $R_{17} < 4.709100$, $R_{19} < 10.991939$, $R_{21} < 15.355362$ (all $D > 0.1019$, max Cartesian residual $\le 1.11 \times 10^{-37}$).
