# PC-1536: Improved $q^2 \log q$ Dimension Scaling and Explicit Certified Thresholds for Long-Range Order in Proper $q$-Colorings of $\mathbb{Z}^d$

## Summary of Results

We prove an improved quantitative lower bound on the dimension $d$ required for sublattice-symmetry-breaking long-range order and multiplicity of periodic maximal-entropy Gibbs states in uniform proper $q$-colorings of $\mathbb{Z}^d$ ($q \ge 3$):

- **Universal closed-form bound (Theorem 1):** For every integer $q \ge 3$ and every dimension
  $$d \ge 3 q^2 \log q + 250 \qquad (\text{and } d \ge 3 q^2 \log q \text{ for all } q \ge 45),$$
  there exist at least $|\mathcal{M}(K_q)|$ distinct $(2\mathbb{Z})^d$-periodic maximal-entropy Gibbs states ($\binom{q}{q/2}$ for even $q$, $2\binom{q}{\lfloor q/2 \rfloor}$ for odd $q$).
- **Sharp asymptotic constant (Theorem 1):** For every $C > \frac{3}{2}$, long-range order holds for all sufficiently large $q$ and all $d \ge C q^2 \log q$. Inverting gives
  $$q_c(d) \ge \left(\frac{2}{\sqrt{3}} - o(1)\right)\sqrt{\frac{d}{\log d}} \approx 1.1547 \sqrt{\frac{d}{\log d}},$$
  improving the published Peled–Spinka threshold $d \ge C q^{10} \log^2 q$ ($q_c(d) \ge c\, d^{1/10}(\log d)^{-1/5}$, arXiv:1808.03597) by eight powers of $q$ and one logarithmic factor.
- **Explicit certified thresholds for small $q$ (Theorem 2):** Gap-free two-stage outward-rounded interval arithmetic certifies **every** $d \ge d_0(q)$ for $d_0(3) = 146$, $d_0(4) = 148$, $d_0(5) = 303$, $d_0(6) = 290$, $d_0(7) = 505$, $d_0(8) = 461$, $d_0(9) = 767$, $d_0(10) = 699$, $d_0(11) = 1112$, $d_0(12) = 1003$, $d_0(13) = 1529$, $d_0(14) = 1386$, $d_0(15) = 2017$, $d_0(16) = 1827$, $d_0(17) = 2579$, $d_0(18) = 2344$, $d_0(19) = 3223$, $d_0(20) = 2941$, $d_0(25) = 5628$, and $d_0(30) = 6981$.

## Method Overview

1. **Site-reflection positivity & $\{0,1,2\}^d$ chessboard estimate** on $\mathbb{T}_{4L}^d$ with effective volume $V_{\mathrm{eff}} = 2^d$ per block and exact stationary pushforward measure $\pi_{B_0} = \mathrm{Bin}(2, \frac{1}{2})^d$.
2. **Conditional edge-Shearer inequality** under a 1-coordinate hyperplane partial order $x \prec y \iff \tilde{x}_i < \tilde{y}_i$ with shift $w(e) = e - 2e_i$, yielding boundary error $O(q/(dL)) \to 0$ as $L \to \infty$ and an explicit finite KL-divergence deficit term conditioned on the **parity-ordered** edge pattern $P_e$ ($(A_e, B_e)$ for even first endpoint, $(B_e, A_e)$ otherwise).
3. **Exact algebraic Hamming penalty (Lemma 4.1):** $\Delta_{\mathrm{nd}}(A, B) \ge \frac{4 |A \triangle B^c|}{(q+1)^2}$ ($\ge \frac{4 |A \triangle B^c|}{q^2}$ for even $q$), combined with additive rare-color and unbalanced-edge penalties along a 4-edge path triangle inequality.
4. **4-cycle vertex separator + half-space Harper pushforward** from $Q_{2d}$ to $(B_0, \pi_{B_0})$ applied to the smaller separated union $U_*$ ($\pi_{B_y}(U_*) \in [\delta_{\mathrm{blk}}/4, \frac{1}{2}]$, with $W = \emptyset$ for even $q$), paired with a 2D Peierls contour argument on $\mathbb{T}_{2L}^2$ (counting all $(2L)^2$ starting sites for contours of size $\ge 2L$, yielding exponentially vanishing $\varepsilon_L \to 0$), site-reflection gluing + fixed-box entropy subadditivity for maximal topological entropy, grid-independent vertex-density phase events $\{E_P\}_{P \in \mathcal{M}(K_q)}$ (strictly equivariant under both $\mathfrak{S}_q$ and the unit shift $T_{e_1}$ for both even and odd $q$), and gap-free two-stage certification (smooth monotone tail $d \ge d_1(q)$ plus exhaustive integer-by-integer certification of $[d_0(q), d_1(q) - 1]$).

## Reproduction Instructions

`submission/verify.py` requires only Python 3 standard library (`decimal` 60-digit directed-rounding intervals) and automatically uses `mpmath.iv` (50-digit outward rounding) if `mpmath` is installed:

```sh
python3 -u -B -I -W error submission/verify.py
```

## File Inventory

- `README.md` — Summary, reproduction command, and file inventory.
- `submission/solution.md` — Complete, self-contained mathematical proof manuscript (Theorems 1–2 and Lemmas 2.1–7.2).
- `submission/verify.py` — Independent 4-layer outward-rounded interval verifier (Lemma 4.1 algebraic + exhaustive check, gap-free two-stage Theorem 1–2 certification, exact $\mathbb{T}_4^2$ enumeration, and negative/falsification controls).
- `submission/check_output.txt` & `check_output.txt` — Exact stdout from running `python3 -u -B -I -W error submission/verify.py` on a clean copy.
- `log.md` — Timestamped research, derivation, and verification log.
