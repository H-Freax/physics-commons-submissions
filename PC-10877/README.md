# Physics Commons PC-10877 — Solution Package

**Problem:** [PC-10877: Uniform dynamical Hall conductivity for mobility-gapped magnetic Schrödinger operators](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10877)

## Summary of Result

We prove an affirmative resolution of the literal statement of **PC-10877** for $\mathbb{Z}^2$-ergodic covariant random magnetic Schrödinger operators $H_0 = c_{\mathrm{kin}}(-i\nabla - A_\omega)^2 + V_\omega$ on $L^2(\mathbb{R}^2)$ ($c_{\mathrm{kin}} \in \{1, \tfrac{1}{2}\}$) satisfying the Leinfelder–Simader conditions and the bare mobility-gap commutator condition $\mathbb{E}\|[X_k, P]\chi_0\|_2^2 < \infty$ ($k = 1, 2$):

1. **Theorem 1 (Bare $\mathcal{K}_2$ Hypothesis):** For any smooth compactly supported switch $f : \mathbb{R} \to [0, 1]$ ($f(s) = 0$ for $s \le -1$, $f(s) = 1$ for $s \ge 0$), we establish rigorous weak-solution gauge equivalence with the covariant Peierls evolution, exact transverse-current invariance via $[G_{\varepsilon,\eta}(t), J_2] = 0$, the exact spectral-multiplier formula $R_{\mathrm{lin}}(\eta, f) = -\langle\langle \widehat{f'}(\mathcal{L}_2/\eta) B_2, A_1 \rangle\rangle \to 0$, a no-smoothness double-energy regularity identity $(H_0+\gamma)Y_1^\ddagger \in \mathcal{K}_1$, and the nonlinear bound $|R_{\mathrm{NL}}(\varepsilon, \eta, f)| \le C_1 \eta^{-1} \omega_1(|\varepsilon|/\eta) + C_2 |\varepsilon|\eta^{-2} + \frac{1}{2} C_3 |\varepsilon|\eta^{-3}$ ($0 < \eta \le 1$, $|\varepsilon| \le \eta$). This constructs an explicit non-degenerate interval $I_\varepsilon = [\eta_-(\varepsilon), \eta_+(\varepsilon)] \subset (0, 1]$ with $\sup I_\varepsilon \to 0$ satisfying $\lim_{\varepsilon\to 0}\sup_{\eta \in I_\varepsilon} |R(\varepsilon, \eta, f)|/|\varepsilon| = 0$.
2. **Theorem 2 (Second-Moment Localization):** Under the additional second-moment condition $\mathbb{E}\|X_1^2 P \chi_0\|_2^2 < \infty$ (standard throughout every multiscale/fractional-moment mobility gap), we prove $|R_{\mathrm{NL}}(\varepsilon, \eta, f)| \le C_{\mathrm{NL}} |\varepsilon|/\eta^3$, so every explicit power-law interval $I_\varepsilon = [c_1 |\varepsilon|^{\alpha_1}, c_2 |\varepsilon|^{\alpha_2}]$ ($0 < \alpha_2 < \alpha_1 < 1/3$) is admissible.
3. **Transparent Scope Note (Regime A vs. Regime B):** Our admissible intervals lie in **Regime A** ($|\varepsilon|^{1/3} \ll \eta \ll 1$, perturbative weak-field-before-adiabatic), which rigorously answers the exact literal quantifier of PC-10877. Extending $I_\varepsilon$ into the physically stronger **Regime B** ($\inf I_\varepsilon \ll |\varepsilon|$, adiabatic-before-weak-field) for continuum bulk conductivity with linear potential $\varepsilon X_1$ cannot follow from bare $\mathbb{E}\|[X_k, P]\chi_0\|_2^2 < \infty$ alone and remains open.

## Contents

- `submission/solution.md`: Complete self-contained mathematical proof (Theorems 1–2, Corollary 3, Lemmas 5.1–5.2, Propositions 3.1, 4.1, 5.3, clean-Landau benchmark, and Regime A/B analysis).
- `submission/verify.py`: Standalone Python (NumPy/SciPy) verification suite executing 6 independent numerical and algebraic checks (exact operator/gauge/integral/Fourier identities, clean continuum Landau benchmark for both $c_{\mathrm{kin}} \in \{1/2, 1\}$, disordered 2D Hofstadter torus in a closed-gap mobility gap, continuum disordered random Landau torus & Duhamel bounds, and metallic/non-adiabatic/Regime-B negative controls).
- `check_output.txt`: Verbatim output from running `python3 -B -I -W error verify.py` on a fresh isolated copy of `submission/`.
- `log.md`: Timestamped UTC research log.
- `ISSUE_DRAFT.md`: Ready-to-review Physics Commons submission draft following `.github/ISSUE_TEMPLATE/submit-solution.yml`.

## How to Reproduce

With Python 3 and NumPy/SciPy installed:

```sh
cd submission
python3 -B -I -W error verify.py
```

All 6 verification suites pass cleanly with zero warnings in ~65 s.
