# PC-5149: Optimal Worst-Case Solovay–Kitaev Exponent for Single-Qubit Synthesis

## Summary

This directory contains a rigorous asymptotic refinement of Yehuda (2026, `arXiv:2607.15811`, Corollary 7.1) for worst-case single-qubit Solovay–Kitaev synthesis in $\mathrm{SU}(2)$, together with structural optimality barrier theorems for involutive and finite-symmetry $\mathrm{SU}(2)$ word recursions and a certified end-to-end constructive benchmark on a non-algebraic (transcendental) universal gate set.

### Key Results
- **Uniform Self-Similar Tribonacci Synthesis (Theorem 1):** Let $x_0 \approx 1.8392867552141611\dots$ be the real root of $x^3 = x^2 + x + 1$, $\kappa_0 := \log_{x_0}(2) \approx 1.1374669513782496\dots$, $c_d = \frac{x_0(x_0+1)^2}{x_0^2+2x_0+3} \approx 1.4736796893\dots$, and $C_{\mathrm{Trib}} = \frac{58/15}{c_d^{\kappa_0}} \approx 2.4876184892\dots < 2.5$. A **single uniform, $K$-independent** polynomial-time classical algorithm (`SB*` + integer-rounded Kuperberg `ZB` with terminating $K$-independent base procedures `SB_base` and `ZB_base` for $1 \le t \le t_{\mathrm{alg}} = 2^{24}$ and a boundary-cancelling interior-word SLP realizing $L_n = \frac{58}{15} 2^n + O(1)$) achieves, for every finite inverse-closed dense gate set $A = A^{-1} \subset \mathrm{SU}(2)$ and every constant $K > C_{\mathrm{Trib}}$, operator-norm error $\le \varepsilon$ with gate count
  $$L_A(\varepsilon) \le C_{A, K} \cdot \big(\log_2(1/\varepsilon)\big)^{\kappa_0} \cdot K^{\log^*(\log_2(1/\varepsilon))},$$
  strictly sharpening Yehuda's non-uniform $O_{\kappa, A}(\log^\kappa(1/\varepsilon))$ for strict $\kappa > \kappa_0$. Executed in binary floating-point arithmetic at uniform working precision $P(t) = 2t + 16\lceil\log_2 t\rceil + C_{\mathrm{prec}}(A) = O(t)$ bits using cancellation-free half-angle `solve_zigzag`, `atan2` geodesic distance, and antipodal-safe `rot_between`, it emits a compressed straight-line program of size $O(t^{1.063})$ in classical bit-operation time $\widetilde{O}(t^{2.064}) \subset \mathrm{poly}(\log(1/\varepsilon))$ (plus $O(|W|)$ to expand the uncompressed gate sequence).
- **Structural Optimality Barriers (Theorem 2):** Proves algebraically that fixed-frame ($V_4$) involutive self-products $u_{k+1} = u_k \phi_k(u_k)$ are dominated by the Tribonacci transition matrix (noting why the fixed-frame hypothesis is necessary via a rotated-axis counterexample), proves that no length-$3$ continuous $\mathrm{SO}(3)$ conjugation word achieves cancellation order $\ge 2$, proves $\tau$-palindromic conjugation invariance, and verifies computationally in `verify.py` the single-step $L \le 5$ local optima over $V_4 \times \{\pm 1\}$ on $(18, 15, 10)$ and the Fibonacci collapse of the $\iota_p$-twisted $6$-state tropical Elkasapy recurrence.
- **Certified Non-Algebraic Benchmark (Restricted to Verified Target):** Synthesizes the verified transcendental target $U_{\mathrm{target}} = \exp(-i(0.7X+0.5Y+0.3Z))$ using $A_{\mathrm{trans}} = \{\exp(i\sqrt{2}\,Z), \exp(i\frac{\pi}{e}\,X)\}^{\pm 1}$ up to $t = 220$ bits ($\|U_{\mathrm{target}} - W\|_{\mathrm{op}} = 8.595 \times 10^{-68} \le 2^{-220}$, $637{,}196$ uncompressed gates, $8{,}295$ SLP ops) and certifies `SB*` up to $t = 1000$ bits ($986{,}048$ uncompressed gates, $385$ SLP ops). The $118{,}097$-word length-$\le 10$ lookup table is used strictly as a benchmark table for this target (not a global covering net: $(8, 3, 9, 0)/\sqrt{154}$ has geodesic distance $0.124308 > 0.12$ from all length-$\le 10$ words).
- **Open Scope:** The infimal exponents $c_{\mathrm{exist}}$ and $c_{\mathrm{poly}}$ remain bounded in $[1, \kappa_0]$; lowering $c_{\mathrm{poly}}$ or $c_{\mathrm{exist}}$ strictly below $\kappa_0 = \log_{x_0}(2)$ or settling linear length $O(\log(1/\varepsilon))$ for arbitrary non-Diophantine gate sets remains open.

## Reproduction Instructions

Requires Python 3 with `sympy`, `mpmath`, `numpy`, and `scipy`.

```sh
python3 -B -I submission/verify.py
```

All 6 verification checks (exact symbolic algebra, outward-rounded `mpmath.iv` certification, leading-monomial relative-error test, structural barriers, end-to-end non-algebraic synthesis benchmark, and 3 negative controls) complete in ~5 seconds and emit a final `VERDICT_JSON` line.

## File Inventory

- `README.md` — Summary, reproduction instructions, and file inventory.
- `log.md` — Timestamped research and verification log.
- `submission/solution.md` — Complete, self-contained mathematical proof manuscript.
- `submission/verify.py` — Standalone independent verification suite.
- `submission/check_output.txt` (mirrored at `check_output.txt`) — Verbatim stdout from running `verify.py` on a fresh isolated copy via `python3 -B -I -W error`.
