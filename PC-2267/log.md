# Work Log — PC-2267

## 1. Problem Record & Competing Submissions Audit

- Inspected official Founding Collection record for `PC-002267` (*Functional central limit theorem for long-time nonequilibrium hard-sphere fluctuations*, status `partially_resolved`, `still_open`: Skorokhod $J_1$ process convergence on $[0, T]$ in $\mathbb{R}^d$ for $d \ge 2$, establishing tightness in $d = 3$ and full convergence in $d = 2$ and $d \ge 4$; `checker_scope`: "Uniform small-time oscillation bound for every exactly centered test projection in three dimensions on any regular Boltzmann interval").
- Checked `OpenRSI-Foundation/physics-commons` issues (open and closed) and accepted contributions list: zero competing submissions for `PC-2267` / `PC-002267`. (Note: the gated HuggingFace Lean checker package for `PC-002267` is not locally accessible without gated approval, and no local `lean` binary is installed; therefore our verification provides a complete written proof plus a standalone stdlib-only symbolic/numerical verification suite `submission/verify.py`.)

## 2. Primary-Source Literature Audit

Opened and audited all four primary sources directly:
1. **OpenAI Math Preprint (Sept. 23, 2026)** (`paper.pdf`, 54 pp., read in full): Verified exact Theorem 1.2 (finite-dimensional marginal convergence in $d = 3$ on $[0, T]$ with exact microscopic centering), Proposition 2.1 (initial ensemble), Proposition 2.5 (Gaussian target), Theorem 3.3 (DHM analytic package), Section 4 (marked component expansion), Section 5 (sharp connected bounds via chronological merger coordinates), Section 6 (last-contact covariance identification), Section 7 (cutoff probability $\mathbb{P}(E_\varepsilon) \le C \varepsilon^{1+1/20}$ via primitive-pair Lemma 7.7 and amplified cut Lemma 7.8), and Section 8 (exact centering transfer via Hölder's inequality).
2. **Deng–Hani–Ma** (`arXiv:2408.07818`, v4 Dec. 14, 2026, PDF + full LaTeX source): Confirmed Theorem 1, elementary kernel bounds (Propositions 9.1–9.3 with $0 < \upsilon < 1/(6d)$ and $\upsilon = 3^{-d-1}$), `Bol` norm preservation (Proposition A.1), and pure-collision cutting algorithms (`TRANSDN`, `MAINTRUP`, Proposition 15.1) all hold in $\mathbb{R}^d$ for **all $d \ge 2$**.
3. **BGSRS (Ann. of Math. 2023, `arXiv:2008.10403`)** (full LaTeX source): Audited Section 4 (`BGSRS_part2.tex`, Proposition 4.2 modified Garsia–Rodemich–Rumsey inequality, Lemma 4.3 micro-time oscillation control at scale $\alpha_\varepsilon = \mu^{-7/3}$, Lemma 4.4 4th-moment increment bound, Appendix A proof of modified GRR) and `BGSRS_part3.tex` (Theorem `cumulant-thm1*` Point 3 time-continuity).
4. **BGSRS (Ann. Probab. 2024, `arXiv:2201.04514`)** (LaTeX source): Audited how equilibrium long-time tightness reuses the short-time tightness estimate via stationarity, which is unavailable away from equilibrium.

## 3. Mathematical Development & Red-Team Catches

### Catch 1 — Why forward chronological coordinates fail to give uniform $O(h)$ on cyclic diagrams (and how reverse-chronological coordinates solve it)
- Initial attempt: tried to extract a factor $h = t - s$ from forward chronological merger coordinates in [OAI26, Lemma 5.2].
- Red-team catch: a C-collision on root $1$ during $[s, t]$ could be a *redundant* contact (part of a cycle), where [OAI26, Section 5.5] only proves $o_\varepsilon(1)$ without a rate; even an $O(\varepsilon)$ gain from an initial link blows up in $B_{\alpha_\varepsilon}$ because $\varepsilon \alpha_\varepsilon^{2-\gamma} = \varepsilon^{1 - 14/9} \to \infty$ in $d = 3$.
- Resolution: **Reverse-chronological merger coordinates** (processing contacts from $t$ down to $0$, exploiting exact time-reversal symmetry of the coarea measure $\Delta^C_a, \Delta^O_a$ and exact energy conservation $\sum |v^{\mathrm{top}}_\ell|^2 = \sum |v^{\mathrm{birth}}_\ell|^2$). Because root $1$ has no contacts after its very last contact $a_{\mathrm{last}}$ before $t$, $a_{\mathrm{last}}$ is **always** a reverse-merger (even in cyclic and initial-cumulant diagrams!). Similarly, in $\mathbb{R}^d$, no two particles can undergo two incoming contacts without an intervening C-collision with a third particle, forcing $\ge 2$ reverse-mergers in $I$ whenever $I$ contains $\ge 2$ distinct C-collisions. Combined with exact binomial/trinomial time-simplex identities, this yields uniform $O(h)$ and $O(h^2)$ bounds on all complexity-$\le K$ diagrams simultaneously, while expansion remainders $\varepsilon^{P_0}$ ($P_0 = 6d + 4$) integrate cleanly over $|t - s| > \alpha_\varepsilon = \mu^{-7/3}$.

### Catch 2 — Micro-time intervals straddling slab interfaces and lower-slab records
- Red-team catch: testing 2-collision events on an interval $I_m$ straddling a slab boundary would require carrying jump-time records across slab interfaces.
- Resolution: by the triangle inequality at the $L - 1$ interior interfaces $k\tau$, $\sup_{|t-s|\le 2\alpha_\varepsilon} |X_t - X_s| \le 2 \max_k \sup_{u,v \in [(k-1)\tau, k\tau], |v-u|\le 2\alpha_\varepsilon} |X_v - X_u|$. Thus every micro-interval $I_m$ lies inside a single slab, requiring zero cross-slab records.

### Catch 3 — $d = 2$ hyperplane-tube integral in Lemma 7.7(ii)
- Red-team catch: in $d = 3$, [OAI26, Lemma 7.7(ii)] bounded the plane-tube intersection for $z = P_{\omega^\perp} w + (u\cdot\omega)\omega$ at fixed $\omega$ by $C R h$; in $d = 2$, a 1D line parallel to the $h$-strip can have intersection length $O(R)$ for bad $\omega$.
- Resolution: integrating $\min(R, h/|\omega\cdot e_L|)$ over $\omega \in \mathbb{S}^1$ explicitly gives $2R \arcsin(h/R) + 2h \log(R/h + \sqrt{R^2/h^2 - 1}) \le C h (1 + \log(R/h))$, restoring the full gain for $d = 2$.

### Catch 4 — Exact $d \ge 5$ barrier in exact microscopic centering transfer
- Checked all $d \ge 2$ in Proposition 7.1 / Lemma 7.7:
  - $d = 2$: $(\alpha, \gamma) = (9/10, 4/5) \implies$ primitive-pair exponent $3/2 > 1/2 = (d-1)/2$ (closes unconditionally!).
  - $d = 3$: $(\alpha, \gamma) = (9/10, 4/5) \implies$ primitive-pair exponent $13/10 > 1 = (d-1)/2$ (closes unconditionally!).
  - $d = 4$: $(\alpha, \gamma) = (19/20, 9/10) \implies$ primitive-pair exponent $31/20 > 3/2 = (d-1)/2$ (closes unconditionally!).
  - $d \ge 5$: for all $0 < \gamma < \alpha < 1$, $\alpha + d\gamma - (d-1) < 2 \le (d-1)/2$. Tested multi-pair Dilworth decomposition (antichains are order-convex and close, but directed chains $P_1 \prec \dots \prec P_k$ can close up to $2\Gamma$ cycles, creating a circular dependence between $k$ and $\Gamma$) and fixed-end cutting of $M_{\mathrm{top}} \setminus P_1$ (conflicts with `MAINTRUP` Option 2). Therefore honestly scoped the claim as `partial result`: full unconditional resolution in $d \in \{2, 3, 4\}$ (true dynamics, exact centering) plus full $J_1$ convergence on pasted dynamics and pasted-centered true dynamics for all $d \ge 2$, documenting the exact $d \ge 5$ centering-transfer barrier in Section 7.

## 4. Verification Execution

- Wrote standalone stdlib-only verifier `submission/verify.py`.
- Copied `verify.py` to an isolated temporary directory and ran:
  `python3 -B -I -W error verify.py`
- All 6 verification modules passed with exit code 0 and zero warnings:
  - `grr_check`: 500 discontinuous càdlàg paths tested, `max_lhs_over_rhs = 0.013844 <= 1`, exact constant `56*sqrt(2) = 79.195959`, geometric step factor `0.695247 > 0.5`.
  - `simplex_identities`: exact `Fraction` equality verified for 1-merger ($a = 1\dots 8$) and 2-merger ($a = 2\dots 7$).
  - `reverse_mergers_and_involution`: elastic involution max error `4.44e-15` in $d \in \{2,3,4,5\}$, exact scaling for $d \in \{2,3,4,5,6,10\}$, 2,000 random cyclic C/O contact graphs 100% pass.
  - `dimension_exponents_and_tubes`: exact rational audit of $d = 2, 3, 4$ cutoff/Hölder/GRR/micro-time exponents, 2D hyperplane-tube constant $\le 2.247321$, and $d \ge 5$ barrier.
  - `fourth_moment_cumulant_identity`: exact rational verification of factorial-to-ordinary cumulant formulas for $\kappa_2, \kappa_4, \mathbb{E}[X^4]$.
  - `hard_sphere_simulation_sanity`: deterministic event-driven simulations in $\mathbb{R}^2$ ($N=31$, 3 collisions) and $\mathbb{R}^3$ ($N=45$, 2 collisions) confirming exact energy/momentum conservation, single-jump bound $\le 4\|\phi\|_\infty/\sqrt{\mu}$, and zero immediate 2-body recollisions.
- Final JSON verdict: `{"valid": true, "milestone": "d=2,3,4_J1_and_d=3_oscillation", "all_checks_passed": true}`.

## 5. Adversarial Red-Team Hardening Pass

- Hardened Lemma 4.2(2) in `submission/solution.md` with the explicit 1D delta-measure flux cancellation along the fixed backward straight segment at reverse-redundant contacts.
- Hardened Lemma 4.2(3) in `submission/solution.md` with the explicit partial top-slab upper bound replacing $\sigma^{a-1}/(a-1)!$ and $\sigma^{a-2}/(a-2)!$ by $\tau^{a-1}/(a-1)!$ and $\tau^{a-2}/(a-2)!$ ($\sigma \le \tau$) without dividing by $\sigma$.
- Hardened Proposition 5.1 Step 1 in `submission/solution.md` with the explicit top-slab Borel-valued trajectory/jump-time mark formulation and positivity of the 1-particle intensity measure $c^\varepsilon_{1,b}$.
- Hardened `ISSUE_DRAFT.md` `### Checker verdict` to state upfront in plain text that no official checking program was run (gated HuggingFace Lean checker unavailable), followed by the independent stdlib-only verifier summary and JSON verdict.
- Re-ran `python3 -B -I -W error verify.py` in a fresh isolated temp copy into `submission/check_output.txt` and confirmed clean privacy hygiene (0 local paths, 0 emails, 0 tokens, 0 internal codenames, 0 bytecode cache directories).


## 6. Revision 1 (2026-12-23) — Resolution of Official Round-1 Review Points

Addressed all three official Round-1 referee points on issue #4676:
1. **Separate C vs. O backward coarea parametrization, line termination interfaces, and initial links (Lemmas 4.2–4.3):** Rederived Lemma 4.2(2) separately in the geometric-normal convention of [OAI26, eqs. (3.6)–(3.7)] ($\omega = (X_1 - X_2)/\varepsilon$, $b = [-u\cdot\omega]_+$): scattering C contacts are backward-incoming with Jacobian $\varepsilon^{d-1}[u'\cdot\omega]_+\,dt\,d\omega$ and forward-exiting/backward-incoming redundant indicator, whereas nonscattering O contacts are backward-outgoing with Jacobian $\varepsilon^{d-1}[-u'\cdot\omega]_+\,dt\,d\omega$ and forward-entering/backward-outgoing redundant indicator (reproducing the referee's $u\cdot\omega = -1$ counterexample in `verify.py`). Treated all interior line termination interfaces $t^{\mathrm{term}}_\ell$ explicitly with exact telescoping total-energy conservation $\sum |v^{\mathrm{birth}}_\ell|^2 = \sum |v^{\mathrm{term}}_\ell|^2$ and reverse initial mergers/redundant links at $t = 0$, and clarified the exact top-root / single-top-slab scopes in Lemma 4.3 for Propositions 4.4 and 5.2.
2. **Top-slab trajectory-marked expansion & uniform $O(\varepsilon^{P_0})$ remainder bounds (new Lemma 5.1 & Proposition 5.2):** Proved Lemma 5.1 directly from [OAI26, Lemmas 4.1–4.3, 4.6–4.8, Theorem 3.3(a)] on the standard Borel path-and-jump space $\mathcal{W}_{k,b} = D([(k-1)\tau, b], \mathbb{R}^{2d}) \times \mathcal{F}_{\mathrm{fin}}([(k-1)\tau, b])$ carrying zero lower-slab records. Established the exact marked one-slab kernel identity (5.1a)–(5.1b) and uniform total-variation ($\le C e^{-c'\Lambda_L} \le \frac{1}{2}\varepsilon^{P_0}$) and high-complexity ($\le \frac{1}{2}\varepsilon^{P_0}$) remainder bounds at a single fixed threshold $K = \lceil 2(P_0 + 2C_* + 1)/c_* \rceil$ ($P_0 = 6d + 4$) uniformly across all moving endpoints $b \in [(k-1)\tau, k\tau]$ and shrinking micro-intervals, closing the $O(\mu^{7/3})$ union bound in (5.7) with margin $(5d + 25)/3 > 0$.
3. **Consistent cutoff, target, and Hölder exponents across all $d \ge 2$ (Proposition 2.5):** Replaced the inconsistent $K_{\mathrm{tar}} = \kappa_d + 1/20$ by strictly separated targets $\kappa_d < K_{\mathrm{tar}}(d) < E_{\mathrm{prim}}(d)$ across all dimensions ($K_{\mathrm{tar}} = 5/4, 6/5, 123/80, 197/100$ for $d = 2, 3, 4, d \ge 5$, giving strict primitive-pair margins $1/4, 1/10, 1/80, (d-1)/(100d)$ and strict log-loss margins $1/5, 3/20, 1/80, 1/50$). Recomputed minimal Hölder powers using the exact stated $\kappa_d$: $p_2 = 3$ ($\tilde{\eta}_2 = 1/5$), $p_3 = 22 > 21$ ($\tilde{\eta}_3 = 1/440$, reproducing the referee's check that $p = 8$ gives $-13/160 < 0$), and $p_4 = 62$ ($\tilde{\eta}_4 = 1/2480$).
4. **Verification:** Added top-of-file thread-limit env vars and explicit tests for all three Round-1 points in `submission/verify.py`. Executed in a fresh isolated directory under `python3 -u -B -I -W error verify.py` (1.34s, all 6 modules PASS, zero warnings); recorded full output in `submission/check_output.txt` and `check_output.txt`.
