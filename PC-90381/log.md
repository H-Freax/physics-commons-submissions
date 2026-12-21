# Work Log: PC-90381

Date: 2026-12-19

## 1. Problem Inspection and Literature Review

- Inspected GitHub issue `#3401` (`OpenRSI-Foundation/physics-commons`) and verified via `gh issue list --search "PC-90381"` that no prior solution submissions exist.
- Fetched and read the proposer's companion materials (`DelicateNorman/middle-film-contact@e377c405`: `proof.md`, `verify.py`, `log.md`, `README.md`), confirming their baseline partial results: symbolic recovery of Appendix B, quadratic Schur-complement mobility $h^2 \kappa$, conditional non-contact criterion $\int_0^T (K^2 + J)\,dt < \infty$ (with $K = 1 + \max_i \|R_i''\|_\infty$, $J = \|X_t\|_\infty$ or $J_4 = \|R_1''''\|_\infty + \|S''''\|_\infty$), and certified linear mode counts.
- Downloaded and read `arXiv:2608.19417v1` (Traore & Halpern, Aug 2026), specifically §§4–5, p. 21 (numerical classification threshold $10^{-4}$, $N=1024$ on $L=30\pi$ with FD4 + CVODE), pp. 25–27 (Figs. 14–17), and pp. 31–32. Rendered pages 25–26 to inspect Figs. 14–15 directly: noticed immediately that Fig. 14(d) at $t = 1300$ breaks $15\pi$-periodicity (only one of the two half-periods thins) and exhibits a broad flat parallel-interface region rather than a localized self-similar pinch.
- Downloaded and read `arXiv:2612.22845v1` and `arXiv:2612.11577v1` (Hilder & Jansen, Dec 2026), confirming that for the scalar thin-film equation $h_t + (h^n h''')' = 0$, positivity is proved for $n \ge 87/38$, no admissible higher-order entropy of any order exists for $n \le 9/4$, and finite-time rupture is proved only for $0 < n < 1$, leaving $n = 2$ as the exact critical open exponent.

## 2. Exploratory Nonlinear Simulations *(Historical Exploratory Runs — Excluded from Final Submission in Section 6 Below)*

- First attempts with dense-Jacobian Fourier pseudospectral BDF (`N=64`) and lab-frame FD2 BDF (`N=256`) timed out at 120s due to wave propagation across ~115 domain crossings ($c \approx 4.2$).
- Diagnostic lab-frame FD2 run (`N=128`, `L=30pi`, sparse Jacobian) reached `t=1000` in 40s: showed saturation to a quasi-steady wave (`H2min ~ 0.34-0.38`) for `t = 200..700`, followed by drop to `H2min = 0.202` at `t=1000`.
- Shifted to a **co-moving frame** $\xi = z - c_0 t$ ($s_t = \partial_\xi(Q + c_0 s)$, $c_0 = 4.2$ and later $c_0 = 1.5$ near thinning), achieving a ~10x speedup.
- Observed that the initial data is strictly $15\pi$-periodic (half of $L=30\pi$). Integrated on the exact $15\pi$-periodic half-domain using both staggered FD2 and fourth-order central FD4 with sparse-Jacobian BDF (`rtol=1e-9, atol=1e-11`):
  - `FD2 N=128` (`dz=0.368`): crossed zero at `t=1102.78` with bounded `max|H2''| = 0.52`.
  - `FD2 N=256` (`dz=0.184`): crossed zero at `t=1189.91` with bounded `max|H2''| = 0.33`.
  - `FD4 N=256` vs `N=512`: agreed to 5–6 significant digits up to `t=500` (`H2min = 0.3758582`, high-frequency spectral tail `< 1e-12`).
  - `FD4 N=256 -> 512 -> 1024` continuation (`t = 1150..1322`): revealed the true nonlinear structure — thick middle-layer bulges ($H_2 \approx 0.8\text{--}1.2$) separated by a broad, flat draining precursor film ($34.3\%$ of the domain with $H_2 < 0.01$ at $t=1282.1$, $H_2'' = +0.002$ at the global minimum) undergoing slow oscillatory thinning with beat period $\Delta t \approx 18$:
    - `t=1225`: `H2min ~ 4.8e-2`
    - `t=1243.0`: `H2min = 1.667e-2`
    - `t=1261.1`: `H2min = 6.203e-3`
    - `t=1280.1`: `H2min = 3.201e-3`
    - `t=1307.1`: `H2min = 1.570e-3`
    - `t=1317.1`: `H2min = 1.807e-3` (rebound)
    - `t=1319.0` (`N=2048`): `H2min = 1.626e-3`, `R1'' = 0.049`, `S'' = 0.160`, `H2'' = 5.05`, spectral tail `3.74e-8` (80x smaller than `N=1024`).
  - At `t = 1322.225`, `FD4 N=1024` (`dz = 0.046`) crossed zero (`1.96e-8`) at a single grid node (`idx=193`, flanked by `2.66e-3` and `1.17e-3`) right at the capillary shock foot where Landau–Levich scaling $\ell \sim h^{2/3} \approx 0.01 < \Delta z$, with bounded `max|H2''| = 4.93`.
- Also wrote and tested a C++ cyclic-banded TR-BDF2 solver (`N=256, 2048, 4096`); verified exact agreement with Python on `N=256` (`t=0..100` in 1.1s), confirmed `N=2048` FD4 matched Python (`H2min = 1.600e-3` at `t=1319.1`), and saw `N=2048` FD2 undershoot at `t=1317.30` with bounded `H2''=6.88` while `N=4096` passed cleanly.

## 3. Analytical Derivations

- **Theorem 1 (Uniqueness & $15\pi$-Periodicity)**: Proved uniqueness of smooth strictly ordered solutions on every compact $[0, T_1] \subset [0, T)$ via the weighted $L^2$ energy $\mathcal{N}(t) = \frac{1}{2}\int u^t D_0 u\,dz$ ($D_0 = \mathrm{diag}(c_i/R_i)$) and Grönwall's inequality, establishing exact $15\pi$-periodicity of the PC-90381 trajectory.
- **Theorem 2 (Exact Contact Mobility & Two-Layer Identification)**: Derived the inner/outer annulus orthogonal decomposition of $N(X, 0)$ using $\psi_1 = \psi_* - \Delta\chi$ on $(R, a)$, proving $m_2$-independence, the closed-form Schur complement $\kappa(R_1, R) = (\alpha/(\alpha\gamma-\beta^2) + \Delta^2/I_1)^{-1}$, the sharp explicit lower bound $(4a^2/(m_3 D_{\mathrm{out}}) + 3R^2/(m_1 \Delta))^{-1}$ (verified $\min(\kappa_{\mathrm{exact}}/\kappa_{\mathrm{lb}}) = 1.013046$), and the identity $V(X, 0) = -w(R)$.
- **Failed intermediate attempt (honest record)**: Tested a two-component macroscopic energy $E_X = \frac{1}{2}c_1\int R_1(R_1')^2 + \frac{5}{2}\int S(S')^2$ and a localized $H^1$ energy $E_\eta = \frac{1}{2}\int (\eta - h)_+^4 (h')^2\,dz$ to eliminate all hypotheses outside $\Omega_\eta$. Caught two genuine obstructions: $E_X$ leaves an uncancelled $-h P^t b p$ cross-term, and $E_\eta$ produces $|\partial_z\sqrt{h}|^2 \Psi(h)(h'')^2$ which cannot be absorbed without $L^\infty_t$ control of $\partial_z\sqrt{h}$. Discarded both rather than handwaving.
- **Theorem 3 (Localized Cutoff-Entropy & First-Order Fisher Criterion)**: Constructed $\Phi_{\eta, p}(h) = (\frac{1}{h} - \frac{1}{\eta})_+^p$ ($p \ge 4$), discovered exact cancellation of $g^{p-2}$ in $h^2(-\Psi_p')^2/\Psi_p = p g^{p-4} h^{-4} R_p(u)$, proved $R_p'(u) > 0$ with exact sharp constant $p R_p(1) = p^3(p+1)$, and derived the localized differential inequality on $\Omega_\eta(t) = \{h < \eta\}$, yielding $\int_0^T m_*(t)^{-q}\,dt < \infty$ for all $q > 0$ and full non-contact under localized $H^1$ or Fisher energy control. Verified on the $N=1024$ snapshots that $\|\partial_z\sqrt{h}\|_{L^\infty(\Omega_\eta)}^4$ is $10^3$–$10^7\times$ smaller than global $\|H_2''\|_\infty^2$.
- **Theorem 4 (Sub-Critical $\alpha$-Entropy Dissipation for $p \in [0, 1/2)$)**: Derived the optimal weighted IBP quadratic form with $\lambda_{\mathrm{opt}} = (p-2)/3$, determinant $(p+1)(1-2p)/9 > 0 \iff 0 < p < 1/2$, absorbing $(\partial_h\tilde{W})h'$ via small-$\eta_0$ splitting + 1D Gagliardo–Nirenberg $\|h'\|_{L^4}^4 \le C\|h'\|_{L^2}^3\|h''\|_{L^2}$, yielding uniform $L^p$ control of $h^{-1}$ ($0 < p < 1/2$), $L^2_t$ control of $h''$, and uniform thin-film measure bounds $|\{h \le \epsilon\}| \le M_p \epsilon^p$.

## 4. Independent Verification

- Wrote `submission/verify.py` checking all symbolic identities (Theorems 2, 3, 4), 50-digit `mpmath` contact mobility values, explicit lower bound sharpness, Fourier quadrature verification of all IBP identities (`err <= 2.6e-9`, down to `1.9e-16`), and reproducible nonlinear PDE convergence & $15\pi$-symmetry preservation (`t=0..200`, `sym_err = 3.07e-9`, `mass_err = 4.30e-13`).
- Copied `submission/verify.py` into a fresh temporary directory `/tmp/pc-check-PC-90381/` and ran `python3 -I verify.py`, capturing the full passing output in `check_output.txt` (`16.89s`, `"valid": true`).

---

## 5. Revision Addressing Maintainer Review on Issue `#3761` (2026-12-20)

Addressed all three points raised by `Schuture` on `OpenRSI-Foundation/physics-commons#3761`:

1. **Point 1 (Theorem 3 vs. `#3401` and `#3584`)**:
   - Re-read verbatim `#3401`'s pinned `proof.md` (§§4–9, `DelicateNorman/middle-film-contact@e377c405`) and accepted concurrent `#3584`'s pinned `proof.md` (§§1–8, `hmyuuu/OP@2c144282`).
   - Removed all inaccurate blanket "strict strengthening" language for Theorem 3 across `submission/solution.md`, `README.md`, and `ISSUE_DRAFT.md`.
   - Added Section 4.1 with an apples-to-apples comparison table and detailed prose comparing `#3401` (Versions 1 & 2, §9), `#3584` (§§1–8), and Theorem 3: explicitly noting where `#3401` Version 1 avoids $S'''$ and reduces $V'$ to $\|X_t\|_\infty$ via global energy $E$, where both `#3401` and `#3584` obtain full intermittent non-contact without an extra localized $H^1$/Fisher energy hypothesis (and quantitative logarithmic obstructions), and how Theorem 3's cutoff $\Phi_{\eta, p}(h) = (h^{-1} - \eta^{-1})_+^p$ ($p \ge 4$) localizes `#3584`'s gap-weighted slope $\|H'/\sqrt{H}\|_\infty$ strictly to $\Omega_\eta(t) = \{h < \eta\}$ via the exact symbolically verified identity $2\partial_z\sqrt{h} = \sqrt{S}(H'/\sqrt{H}) + (S'/\sqrt{S})\sqrt{H}$ (and $X_2' = (R_2 R_3 / S) S' + h h'/(4 S^2)$).
2. **Point 2 (Contact mobility ratio across the ordered simplex)**:
   - Confirmed the reviewer's calculation at $(R_1, R) = (1.5625, 3.125)$ in 50-digit `mpmath`: $\kappa = 0.0602255147482435$, $\kappa_{\mathrm{lb}} = 3/80 = 0.0375$, and $\kappa/\kappa_{\mathrm{lb}} = 1.6060137266 \approx 1.606$.
   - Corrected the misstated "1.3% across the ordered simplex" claim (which had conflated the grid minimum `1.013046` with a maximum).
   - Proved analytically in Theorem 2 the sharp global two-sided equivalence across the entire open ordered simplex $0 < R_1 < R < a$:
     $$1 < \frac{\kappa(R_1, R)}{\kappa_{\mathrm{lb}}(R_1, R)} < \frac{3}{2} + \frac{2 m_1}{m_3} = \frac{5}{2} \quad (\text{for } m_1 = 1/2,\, m_3 = 1),$$
     with exact infimum $1$ ($R_1 \uparrow R \uparrow a$) and exact supremum $5/2$ ($R_1/R, R/a \to 0^+$), and verified ratios across the reference contact points (`1.1252`–`1.1701`), Section 6 operating box (`1.0166`–`1.2658`), wider compact grid (`1.013046`–`1.968065`), and full simplex corner scan (`1.000045`–`2.475851`).
3. **Point 3 (Section 6 finite-grid framing & explicit continuum hypotheses)**:
   - Rewrote Section 6.2 to present all observed finite-grid zero-crossings (`FD2` $N=128, 256$; `FD4` $N=1024$) strictly as finite-grid numerical evidence consistent with dispersive capillary-shock undershoot (removing the deductive "discretization artifact" leap from discrete curvature values).
   - Added Section 6.3 enumerating every continuum hypothesis required to invoke Theorem 1 (symmetry/$15\pi$-periodicity), Theorem 2 (contact mobility), `#3401`/`#3584`/Theorem 3 (non-contact criteria), and Theorem 4 (measure bounds) when interpreting the Section 6 runs or Traore & Halpern's Fig. 14.
4. **Independent Re-Verification**:
   - Expanded `submission/verify.py` with symbolic verification of the Theorem 2 inner/outer two-sided bounds, 50-digit check at $(1.5625, 3.125)$, full-simplex and operating-box ratio scans, and symbolic verification of the `#3584` slope-localization identity.
   - Ran `python3 -B -I -W error verify.py` in a fresh isolated temporary directory, confirming all 6 suites pass cleanly in `9.82s` with `"valid": true`, and updated `check_output.txt` and `REVISION_COMMENT.md`.

---

## 6. Revision Addressing Round-2 Maintainer Review on Issue `#3761` (2026-12-21)

Addressed both points raised by `Schuture` in the Round-2 review on `OpenRSI-Foundation/physics-commons#3761`:

1. **Point 1 (Substantiation of Sections 6.1–6.2 numerical claims)**:
   - Removed all unbacked late-time numerical claims (`FD2` $N=128, 256$ zero-crossings at $t=1102.78, 1189.91$, `FD4` $N=512, 1024, 2048$ continuation rows over $t \in [500, 1322.225]$, single-node crossing at `idx=193`, and localized snapshot diagnostics at $t=1282.1, 1297.1, 1307.1$) from `submission/solution.md`, `README.md`, and `ISSUE_DRAFT.md` (retaining Section 2 of this log purely as a transparent record of earlier exploratory work).
   - Restricted Section 6.1 strictly to the self-contained co-moving fourth-order central finite-difference (`FD4`) verification executed directly by `submission/verify.py` on $t \in [0, 200]$, documenting the exact stencils $D_1^{(4)}, D_2^{(4)}, D_3^{(4)}$, fixed frame speed $c_0 = 4.2$ (no restarts or frame switches), `BDF` tolerances (`rtol=1e-9, atol=1e-11`), sparse Jacobian bandwidth ($\pm 5$), linearized mode-$2$ growth rate ($\lambda_2 = 0.04326505$, $c_{\mathrm{lin}} = 3.859255$), and exact $t = 0, 100, 200$ table values, convergence differences, $15\pi$-periodicity errors, and area conservation errors saved in `check_output.txt`.
   - Updated Theorem 2's illustrative compact box to $[3.5, 4.7] \times [4.75, 5.6]$ ($R - R_1 \ge 0.05$, $\kappa/\kappa_{\mathrm{lb}} \in [1.015836, 1.265832]$), which contains the reproduced Section 6.1 trajectory ($R_1 \in [3.6810, 4.6764]$, $S \in [4.8678, 5.1504]$).
2. **Point 2 (Limiting hypotheses for the fixed-flux two-layer velocity reduction in Theorem 2(3), Section 6.2, and Section 7)**:
   - Rewrote Theorem 2(3) and its proof into three explicit parts:
     - *(a)* Exact pre-limit coupling identities for $h > 0$: $F = -A(X, h)P - \frac{5}{4}h(H''' + D)b(X, h)$ and $V_{\mathrm{flux}} = b^t A^{-1} F = -b^t P - \frac{5}{4}h(H''' + D)(b^t A^{-1} b)$.
     - *(b)* Exact algebraic evaluation at a smoothly coalesced interface $R_2 = R_3 = R$ ($h = 0$) with two-layer drives $P^{(0)}$: proved directly from radial integration of the two-layer Stokes flow that $F^{(0)} = -A(X_0, 0)P^{(0)}$ and $w(R) = b(X_0, 0)^t P^{(0)}$, giving $-b(X_0, 0)^t P^{(0)} = b(X_0, 0)^t A(X_0, 0)^{-1} F^{(0)} = -w(R)$.
     - *(c)* Exact contact-limit hypotheses as $h \downarrow 0$ with $(R_1, R_2, R_3) \to (R_1^{(0)}, R^{(0)}, R^{(0)})$: **(H1)** convergence to compatible two-layer drives $P = (d_1 - 1, d_2 + d_3)^t \to P^{(0)}$ (yielding $V_{\mathrm{drive}} = -b^t P \to -w(R^{(0)})$, supported by the exact identity $R_2'/R_2^2 + R_3'/R_3^2 = (2 S'(S^2 + H^2/4) - H S H')/(S^2 - H^2/4)^2$), and **(H2)** vanishing middle-layer pressure-jump coupling $h(H''' + D) \to 0$ (both necessary and sufficient, given (H1), for $F \to F^{(0)}$ and $V_{\mathrm{flux}} \to -w(R^{(0)})$, proved via $b(X_0, 0)^t A(X_0, 0)^{-1} b(X_0, 0) = \gamma - \kappa(R_1^{(0)}, R^{(0)}) = (I_1\beta^2 + \Delta^2\gamma(\alpha\gamma - \beta^2))/(I_1\alpha + \Delta^2(\alpha\gamma - \beta^2)) > 0$).
   - Updated Section 6.2 (item 2) and Section 7 accordingly so that neither section invokes $V_{\mathrm{flux}} \to -w(R)$ without (H1)–(H2) (explicitly noting that (H2) need not hold inside a singular blowup core).
3. **Independent Re-Verification**:
   - Expanded `submission/verify.py` (Suites 1 and 6) to verify symbolically all pre-limit flux/drift coupling identities, the compatible-drive identity, strict positivity $b^t A^{-1} b = \gamma - \kappa$, direct radial integration of the two-layer Stokes flow for $F^{(0)}$ and $w(R)$, the linearized mode-$2$ dispersion eigenvalue, and all Section 6.1 `FD4` table entries.
   - Executed `python3 -B -I -W error verify.py` in a fresh isolated temporary directory; all 6 suites passed cleanly in `19.46s` with `"valid": true` (`check_output.txt`).
