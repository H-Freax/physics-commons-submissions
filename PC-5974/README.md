# PC-5974: Explicit Classical Barriers, Worst-Case Prange Universality, and Algorithmic Delineation for Scalar Optimal Polynomial Intersection

This package addresses Physics Commons problem **PC-5974** (*Polynomial-time classical approximation beyond Prange's bound for Optimal Polynomial Intersection*, https://openrsi.foundation/openrsi-physics/#commons/p/PC-5974) in the **explicit scalar** (non-folded, non-oracle) regime ($m = p - 1$, $n/m \to 1/10$, $|F_y| = (p-1)/2$).

## Summary of Results (Partial Result)

1. **Theorem 1 (Worst-Case Prange Universality, Concentration, and Deterministic Derandomization):** Proves that while arbitrary-choice deterministic Prange collapses to $R = n/m$ in the worst case and binary extension fields $\mathbb{F}_{2^t}$ admit single-target absolute-trace hyperplane failures ($\mathbb{P}(P(y_0) \in F_{y_0}) = 0$), single-draw randomized Prange over prime fields $\mathbb{F}_p$ ($p \ge 5$) unconditionally guarantees worst-case expected satisfaction within $(1-R)\frac{p+1}{2p}\beta_p^{n-1}$ of the exact center $R + (1 - R)\frac{p-1}{2p} = 0.55 - \frac{9}{20p} + (R - 0.1)\frac{p+1}{2p}$ (where $R = n/m$ and $\beta_p = \frac{1}{(p-1)\sin(\pi/(2p))} \to \frac{2}{\pi}$), pairwise covariance $O(n\beta_p^{n-1})$ via Möbius injectivity, and an exact $O(nmp)$ deterministic FFT derandomization.
2. **Theorem 2 (Exact Vanishing-Ideal Degree & Linear-Degree SoS / Sherali–Adams Blindness):** Proves the minimum degree of any nonzero polynomial in the Reed–Solomon vanishing ideal $I(C)$ is exactly $\lceil (n+1)/2 \rceil$. Consequently, $\mu_{\mathrm{prod}} = \bigotimes_y \mathrm{Unif}(F_y)$ is feasible for level-$n$ Sherali–Adams and degree-$\lfloor n/2 \rfloor$ Sum-of-Squares with pseudo-score $1.00$ on every input (yielding strict integrality gaps on all primes $p \le 1021$ at $n/m = 1/10$), while every non-constant coefficient-space Fourier mode has full weight $n$.
3. **Theorem 3 (Influence-to-Score Law & Explicit Sublinear-Degree Polynomial Barrier):** Establishes $\mathbb{E}[s_F(A(F))] \le \rho_\nu + \frac{1}{m}\sum_y I_y(A)$ on both uniform balanced OPI and 1-bit Boolean Sign-Flipped OPI. Combined with the exact Efron–Stein identity and $d(C) = m - n + 1$, no row-degree $D = o(m)$ polynomial in the explicit $m \times p$ input matrix that rounds cleanly in evaluation space exceeds $0.50 + o(1)$; in information-set/coefficient space, simplex parallelogram rigidity caps every exact row-degree-$1$ map at the exact Prange bound $R + (1-R)\rho_\nu$.
4. **Theorem 4 (Exact Non-Asymptotic $K$-OGP Instability Barrier at $0.55$):** Proves that any (even computationally unbounded) algorithm achieving $0.55 + \delta$ with probability $1 - \epsilon$ has coupled stability $\eta(U) \le 2\epsilon + \exp\big(-\frac{1}{2}(1-\tau)m\,D_{\mathrm{KL}}(\gamma\|1/2)\big) = 2\epsilon + e^{-\Omega(p)}$ on every subset $U$ of size $\tau m$ with $\tau < 0.1 + 2\delta$ (including every information set of size $n$, where Prange has stability $1$), and rules out bounded-freedom adaptive Prange up to $k = o(p/\log p)$ free coordinates ($2^{o(p)}$ search).
5. **Theorem 5 (Algorithmic Delineation via Centroid Reed–Solomon Decoding):** Proves that deterministic $O(p^3)$ Berlekamp–Welch centroid decoding beats $\frac{1+R}{2}$ (and exceeds DQI's $0.717945$ for $\gamma \ge 0.72$) on worst-case corrupted shifted-shape and shifted quadratic-residue OPI instances, while Guruswami–Sudan list decoding reaches $\gamma > \sqrt{R}$ with random remainder; conversely, centroid-agreement decoding breaks down completely on uniform random OPI $\nu_{\mathrm{bal}}$ (maximum polynomial agreement $O(n)$ w.h.p.), while on equal-centroid sign-flipped lists such as $(\mathrm{QR}_p, \mathrm{NQR}_p)$ the centroid vector is identically zero (100% agreement with $Q \equiv 0$) yet constant-shift OPI scores concentrate at $1/2 + O(m^{-1/2}) < 0.55$.

## Reproduction

Run the standalone pure-Python verifier in isolated mode (`python3 -u -B -I -W error`, Python 3.10+, standard library only):

```sh
python3 -u -B -I -W error submission/verify.py
```

Expected runtime: `< 2` seconds. The final line is a structured `VERDICT_JSON: {...}` summary with `"status": "PASS"`.

## File Inventory

- `README.md` — package summary, reproduction command, and inventory.
- `submission/solution.md` — complete self-contained mathematical proof manuscript (Theorems 1–5).
- `submission/verify.py` — standalone zero-dependency verification script (exact, outward-rounded, algorithmic, and negative/falsification checks).
- `submission/check_output.txt` & `check_output.txt` — exact stdout from running `verify.py` on a fresh isolated copy.
- `log.md` — timestamped research and verification log.
