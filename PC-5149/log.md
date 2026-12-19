# Research and Verification Log — PC-5149

All timestamps in UTC+8 (2026-12-20).

## 02:37 — Literature Audit and Problem Framing
- Audited official problem statement PC-005149 (`data/commons/p/257.json`) and open challenge issue `#2915` on `OpenRSI-Foundation/physics-commons` (separating infimal exponents $c_{\mathrm{exist}}, c_{\mathrm{poly}}$ from attainment at $c = 1$).
- Downloaded and read primary arXiv sources in full:
  - G. Kuperberg, *Breaking the cubic barrier in the Solovay–Kitaev algorithm*, `arXiv:2306.13158` (Algorithms SB, ZB, Lemma 4.2, Lemma 4.3, Section 8 on Elkasapy's Fibonacci words giving $\log_\varphi(2) \approx 1.440420$).
  - G. Yehuda, *Improved Almost laws for $\mathrm{SO}(3)$*, `arXiv:2607.15811` (conjugate-pair normal form, $V_4$ sign involutions $\tau, \rho$, seed $u_0 = p^2 q^{-1} p^{-1}$, Tribonacci recurrence $x^3 = x^2 + x + 1$, Corollary 7.1 giving $\kappa > \log_{x_0}(2) \approx 1.13746695$).
  - A. Bouland, V. Shyaka, and C. Zhang, *Breaking the cubic barrier for the inverse-free Solovay–Kitaev algorithm*, `arXiv:2610.03655` (independent Tribonacci Pauli self-correction sequence $XVXV, YVYV, ZVZV$ for inverse-free Pauli golf).
- Confirmed current published world record for general inverse-closed single-qubit synthesis is $\kappa > \log_{x_0}(2) \approx 1.13746695137825\dots$ (Yehuda, July 2026).

## 02:42 — Exhaustive Computational Exploration Beyond Yehuda's Construction
- Tested all reduced words over the $8$-element symmetry alphabet $S(u) = V_4 \times \{\pm 1\}$ up to length $L = 6$ in Python (mod-$P$ multivariate series) and up to length $L = 8$ ($823{,}543$ words) in compiled C++ (`g++ -O3`). Result: Yehuda's Tribonacci steps are exact-optimal at every length $L = 2, \dots, 8$.
- Tested direct BFS in $F_2 = \langle p, q \rangle$ up to length $L = 12$: maximum $\operatorname{ccan}_{\mathrm{SU}(2)}$ is $2$ at $L = 4$ and $3$ at $L = 8, 10, 12$.
- Tested all $48$ Clifford/Octahedral symmetries ($S_4 \times \{\pm 1\}$) up to length $L = 5$ in C++: maximum cancellation order is $1$ at $L = 2, 3$, $2$ at $L = 4$, and zero linear-cancelling words at $L = 5$.
- Discovered and proved Proposition 4.2: $\epsilon_1 R_1 + \epsilon_2 R_2 + \epsilon_3 R_3 = 0$ has no solution in $\mathrm{SO}(3)$, ruling out length-$3$ continuous conjugation cancellation.
- Discovered the full $16$-element $D_4 \times \{\pm 1\}$ automorphism+inversion action on $F_2 = \langle p, q \rangle$, including $\iota_p(p, q) = (p^{-1}, q)$ which swaps $\mathbf{i} \leftrightarrow -\mathbf{j}$ and $s \leftrightarrow t$. Verified via beam search and 6-state tropical recurrence that $\iota_p$-twisted Elkasapy commutators collapse to Fibonacci $\varphi \approx 1.618034$.
- Ran a 6-round C++ Pareto-frontier pairwise pool search allowing asymmetric word lengths up to $L = 260$ and exact free-group reduction: confirmed Tribonacci exponent barrier while discovering exact periodic boundary cancellation in Yehuda's own words $u_n(p, q)$ at $n \equiv 0 \pmod 4$.

## 02:58 — Discovery and Proof of Uniform Self-Similar Tribonacci Synthesis (`SB*` + `ZB`)
- Proved Lemma 2.1: exact reduced lengths $L_{4k} = \frac{58}{15} 2^{4k} + \frac{2}{15}$, $L_{4k+r} = 2^r L_{4k}$ via period-$4$ endpoint cycle (`QP`, `PQ`, `qp`, `pq`).
- Derived exact Binet constant $c_d = \frac{x_0(x_0+1)^2}{x_0^2+2x_0+3} \approx 1.4736796893$ and exact Tribonacci constant $C_{\mathrm{Trib}} = \frac{58/15}{c_d^{\kappa_0}} \approx 2.4876184892 < 2.5$.
- Proved Lemma 2.3: uniform leading-monomial relative error bound $|\epsilon_{X,m}| \le 8 A_m \psi^2$ whenever $10 d_{n+2} \psi^2 \le 1/4$, verified at 120-digit precision down to distance $2.87 \times 10^{-1111}$ (`max(rel_err / bound) = 0.06571`).
- Designed self-similar step-builder `SB*`$(t)$ selecting $n$ with $t/d_n \in [(\log_2 t)^2 + 1, 2((\log_2 t)^2 + 1))$ (gap-free since $d_{n+1}/d_n \le 17/9 < 2$), angle-sweeping $\phi \in [\pi/20, \phi^*]$ (sweep width $\ge 1.719 d_n > d_n$), and aiming the conjugator at precision $t_2 = \lceil \log_2(100 d_n) \rceil = O(\log t) \ll t_1$.
- Proved Lemma 3.3 (tower-height bound $h^*(t, 2^{16}) \le \max(0, \log^*(t) - 3)$ via $h(y^3) = 18(\log_2 y)^2 < (\log_2 y)^3$ for $y \ge 2^{19}$) and closed mutual induction with modulated Kuperberg Zigzag Golf (Lemma 3.1) to prove $L_A(\varepsilon) \le C_{A, K} (\log_2(1/\varepsilon))^{\kappa_0} K^{\log^*(\log_2(1/\varepsilon))}$ for every $K > C_{\mathrm{Trib}}$.

## 03:06 — Implementation and Fresh-Copy Verification
- Implemented end-to-end single-qubit synthesis (`ZB` + `SB*`) in arbitrary-precision `mpmath` on the transcendental universal gate set $A_{\mathrm{trans}} = \{\exp(i\sqrt{2}\,Z), \exp(i\frac{\pi}{e}\,X)\}^{\pm 1}$, using cancellation-free geodesic distance `asin(|Im(q)|)` near the identity.
- Caught and resolved two numerical/base-case issues during prototyping: (i) ensuring strict precision reduction in base-case `ZB`/`SB*` transitions for $t \le 16$, and (ii) avoiding catastrophic cancellation in `acos(r)` at $t = 640..1000$ bits.
- Wrote `submission/solution.md` and standalone `submission/verify.py`.
- Executed `verify.py` on a clean fresh copy using `python3 -B -I`, passing all 6/6 checks in 4.77s (`VERDICT_JSON` recorded in `check_output.txt`).
