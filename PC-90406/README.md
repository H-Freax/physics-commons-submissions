# PC-90406: Rigorous Lower Bound on the Hausdorff Dimension of the Classical Lorenz Attractor

## Result

We prove, via a self-contained computer-assisted proof using outward-rounded IEEE-754 interval arithmetic, that the Hausdorff dimension of the classical Lorenz attractor $\Lambda \subset \mathbb{R}^3$ ($\sigma = 10$, $\rho = 28$, $\beta = 8/3$) satisfies:

$$
\dim_H(\Lambda) \;\ge\; L \;=\; \frac{4113}{2000} \;=\; 2.0565.
$$

This settles **Milestone 1** of Physics Commons `PC-90406` (Issue `#3457`: first explicit rigorous lower bound $L > 2$), capturing over $90\%$ of the numerically estimated fractional excess $\dim_H(\Lambda) - 2 \approx 0.0627$. Combined with the known Lyapunov dimension upper bound of Leonov (2002) and Leonov et al. (2016), rigorously enclosed by $U = \frac{60033}{25000} = 2.40132$, we obtain the explicit rational enclosure

$$
\frac{4113}{2000} \;=\; 2.0565 \;\le\; \dim_H(\Lambda) \;\le\; \frac{60033}{25000} \;=\; 2.40132 \qquad (U - L = 0.34482).
$$

## Method

1. **Exact inclusion in Tucker's attractor $\Lambda$:** Using all 400 exact dyadic trapping-region rectangles $N_I^+$ (including cone angles, expansion/pre-expansion factors, and return-box bounds) from Fabian Immler's Isabelle/HOL formalization (`Lorenz_Approximation/Result_File_Coarse.thy`, `Lorenz_C0`, `Lorenz_C1`) of Tucker (2002), together with our own directed-rounding interval verification of $\tau(p) > 0.5$ and $\det DR(p) \le 0.005209$ across $N_I$, Tucker's Proposition 5.1 expansion and 4-step covering bounds (`[Check 1b]`), and $q^+ \in W^u(0)^+ \cap \operatorname{int}_\Sigma(N_I^+ \setminus \Gamma)$ (`[Check 2]`), we apply Tucker (2002, §2.4 and Proposition 5.1) to establish the contracting stable foliation $\mathcal{W}^s$, the core quotient domain $I_{\mathrm{core}}$ (explicitly handling singular leaves, boundary leaves, and the staircase boundary), and its locally eventually onto (l.e.o.) property, proving that every backward-invariant subset of $N_I \setminus \Gamma$ lies inside Tucker's local attractor $\Lambda$.
2. **One-step overlapping Markov strip system:** On $[-1.625, 2.625] \setminus (0.6875, 0.875)$ in degree-6 centerline shear coordinates $(u, v)$ ($\det D\Phi \equiv 1$, $\delta = 2^{-11}$), we certify 260 elementary cells ($11{,}368$ adaptive sub-boxes) under a single first return of the symmetry-reduced Poincaré map $\tilde{R}$ via order-16 Taylor series, CAPD doubleton Lohner propagation, and Mean Value Theorem refinement. From these cells we build an overlapping 1-step Markov graph ($W = 12$ cells, $225$ active vertices, $419$ certified edges) where every target rectangle has at most one incoming edge from the left of $\Gamma$ and one from the right of $\Gamma$ (hence strictly disjoint incoming strips by injectivity of $\tilde{R}$).
3. **Elementary zero-$C^2$ dimension bound:** Using only $C^1$ unstable-cone invariance ($\alpha = 5/32$), Liouville's exact determinant identity $\det DG(z) = \frac{f_z(\Phi(z))}{f_z(\Phi(G(z)))} e^{-\frac{41}{3} \tau(\Phi(z))}$, the Fundamental Theorem of Calculus, and an explicit positive integer Perron–Frobenius vector $v \in \mathbb{Z}_{>0}^{225}$ satisfying $\sum_{j \in \mathrm{In}(i)} \lambda_{j \to i}^{113/2000} v_j \ge v_i$ ($\min_i \text{LHS}_i / v_i = 1.000275$), we push the Markov path measure forward via the jointly Borel lower-endpoint selection $a_\infty(u, \omega) = \lim_{n \to \infty} h^-_{(\omega_0, \dots, \omega_n)}(u)$ (handling possibly non-singleton nested cylinder limits), apply Tonelli's theorem and the Mass Distribution Principle over Borel closures, and lift via a local 3D flow box to obtain $\dim_H(\Lambda) \ge 2 + 113/2000 = 2.0565$.

## Files

- `submission/solution.md` — Complete self-contained mathematical proof.
- `submission/verify_lorenz.cpp` — Standalone C++17 directed-rounding interval-arithmetic certifier.
- `submission/ni_boxes.h` — Exact 400 dyadic rectangles (with cone angles, expansion/pre-expansion bounds, and return-box bounds) of $N_I^+$ extracted verbatim from Immler's AFP `Result_File_Coarse.thy`.
- `submission/verify.py` — Driver script that compiles and runs `verify_lorenz.cpp` and validates all eight checks (`[Check 0]`, `[Check 1]`, `[Check 1b]`, `[Check 2]`–`[Check 6]`).
- `check_output.txt` — Full output of running `verify.py` from an isolated copy in `/tmp/pc-check`.
- `log.md` — Chronological research, computation, and revision log.
- `ISSUE_DRAFT.md` — Draft Physics Commons solution issue (unchecked boxes, not posted).
- `REVISION_COMMENT.md` — Point-by-point revision response for `#3756` (ending with `/recheck`, ready to post after owner approval).

## Reproduction

Requires `g++` (with C++17 and OpenMP support) and `python3`:

```sh
python3 submission/verify.py
```

Or from an isolated directory:

```sh
mkdir -p /tmp/pc-check
cp submission/verify.py submission/verify_lorenz.cpp submission/ni_boxes.h /tmp/pc-check/
cd /tmp/pc-check && python3 -I verify.py
```

Expected runtime: ~28 seconds on a 16-core x86_64 Linux machine (scales linearly with available CPU cores).

## Sources

- W. Tucker, *A Rigorous ODE Solver and Smale's 14th Problem*, Found. Comput. Math. **2** (2002), 53–117 (`https://doi.org/10.1007/s002080010018`).
- F. Immler, *A Verified ODE Solver and the Lorenz Attractor*, J. Autom. Reason. **61** (2018), 73–111 (`https://doi.org/10.1007/s10817-017-9448-y`), and Isabelle/HOL AFP entries `Lorenz_Approximation`, `Lorenz_C0`, `Lorenz_C1` (`https://www.isa-afp.org/browser_info/current/AFP/Lorenz_Approximation/Result_File_Coarse.html`, `https://www.isa-afp.org/browser_info/current/AFP/Lorenz_Approximation/Result_Elements.html`).
- C. Robinson, *Dynamical Systems: Stability, Symbolic Dynamics, and Chaos*, 2nd ed., CRC Press (1999) (`https://doi.org/10.1007/978-1-4613-0003-8`).
- G. A. Leonov, N. V. Kuznetsov, N. A. Korzhemanova, D. V. Kusakin, *Lyapunov dimension formula for the global attractor of the Lorenz system*, Commun. Nonlinear Sci. Numer. Simul. **41** (2016), 84–103 (`https://arxiv.org/abs/1508.07498`).
- V. Araújo, I. Melbourne, Ann. Henri Poincaré **17** (2016), 2975–3004 (`https://arxiv.org/abs/1504.04316`).
- C. G. Moreira, M. J. Pacifico, S. Romaña, Bull. Amer. Math. Soc. **57** (2020), 269–292 (`https://arxiv.org/abs/1611.01174`).
- E. Rego, P. Varandas, `https://arxiv.org/abs/2610.13160` (2026).
- A. Śpiewak, `https://arxiv.org/abs/2611.18087` (2026).
