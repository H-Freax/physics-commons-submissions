# PC-12686: Equilibrium Criteria, Admissibility, and Fast Weak-Bath Thermalization of Noncommuting Quantum Spin Lattices (Revision 2)

This directory contains a rigorous partial resolution and verification package for Physics Commons problem **PC-012686** (*Equilibrium criteria for fast weak-bath thermalization of quantum spin lattices*, `https://openrsi.foundation/openrsi-physics/commons/p/PC-012686/`).

## Contents

- `submission/solution.md` — Complete Revision 2 mathematical proofs of Theorems 1–4:
  - **Theorem 1:** Sharp admissibility dichotomy resolving upheld Challenge #2914 (proving that purely qualitative global trivial commutant fails via the $\delta_n = 2^{-n}$ noncommuting dimer family with exact product Gibbs state and $\Omega(4^n)$ mixing time, and establishing uniform local irreducibility of single-site coupling sets).
  - **Theorem 2:** Complete all-temperature ($D = 1$, arbitrary fixed $\beta > 0$) resolution of exact weak-coupling Davies mixing and finite-coupling macroscopic system–bath thermalization:
    - Reconciles Section 1.2 and Lemmas 3.1–3.2 completely with the microscopic bath convention of Scandi–Alhambra (`arXiv:2505.20064`, Eqs. 27, 29, 33, 108): $C_{aa}(t) = \operatorname{Tr}(B_a(t)B_a\rho_B)$ with Fourier factor $e^{+i\nu t}$ gives $\widehat{C}_{aa}(\nu) = e^{+\beta\nu}\widehat{C}_{aa}(-\nu)$, Davies rate $\gamma^{\mathrm{D}}(\nu) = \widehat{C}_{aa}(-\nu)$, and exact equality between the KMS Dirichlet form of the microscopic approximation $\widetilde{\mathcal{L}}^{\mathrm{MB}}(H, T)$ and the Parseval parent operator $\mathsf{A}^{\mathrm{MB}}(H, T)$.
    - Repairs Theorem 2(a.1) using the **centered** observable $\widetilde{A} = \rho_\beta^{-1/2}(\eta - \rho_\beta)\rho_\beta^{-1/2} = A - \operatorname{Tr}(\rho_\beta A)I$ of Chen–Ding (`arXiv:2610.05848`, Theorem 4, Eq. 11), proving Bohr time-averaging, Rényi-2 decay, and $\alpha_{\mathrm{MLSI}}(\mathcal{L}_\beta^{\mathrm{D}}(\mathcal{A})) = \Omega(\log^{-4} n)$ via Proposition 19 (`arXiv:2610.05848`), and limiting the stronger $\Omega(1)$ MLSI bound explicitly to **uniformly controlled linear frames** ($\lambda_{\min}(G_i) \ge \kappa_F > 0$ uniformly in $i, n$) via exact CP-generator decomposition and Spohn's inequality.
    - Proves $O(n + \log(1/\epsilon))$ mixing for finite-bandwidth baths via size-uniform Bohr time-averaged Gaussian OFT comparison (Theorem 2(a.2)), and $t = \widetilde{O}(n^7\epsilon^{-3})$ macroscopic-bath thermalization (Theorem 2(b), resolving Section V of `arXiv:2601.16154`) via the exact Parseval parent identity and the constant-plus-$L^2$-strip deconvolution class.
  - **Theorem 3:** First all-temperature ($D \ge 2$, arbitrary fixed $\beta > 0$) polynomial-time mixing guarantees beyond high temperature and commuting Hamiltonians for **single-site** quasilocal KMS Lindblad dynamics, **exact Davies** dynamics, and **finite-coupling macroscopic baths**, proved for references satisfying verified (EQ-Classical) / (EQ-Quantum) hypotheses: (i) Full Strong Spatial Mixing on all finite subsets controlling both boundary sizes $|\partial K|$ and $|\partial V|$ in Lemma 4.2(a) (with the flawed Section 4.1 3D rare-activation illustration withdrawn), (ii) complete first-principles 16-to-4-term cyclicity purification derivation (accounting for both $A_v, B_p$ check types, all coherent cross terms, and arbitrary positive exterior operators $M \ge 0$) and frozen-exterior Local-Gap for the **2D Toric Code at every fixed $\beta > 0$**, (iii) exact Gaussian modular-shift quasilocality, and (iv) explicit construction of a separating family across **every** radius $r_0 \le m \le \lfloor L/2 \rfloor$ (taking the whole torus $\Lambda_L$ for $\lfloor L/2 \rfloor - 2 \le m \le \lfloor L/2 \rfloor$) and verification of the uniform anchored interaction conditions of Nachtergaele–Sims–Young (`arXiv:2010.15337`, Assumptions 6.10–6.11 and Theorem 6.12).
  - **Theorem 4:** Quantitative diagnosis of the remaining general non-perturbative $D \ge 2$ bottleneck.
- `submission/verify.py` — Standalone pure-Python 3 stdlib numerical verification script (9 test suites covering all theorems, repaired identities, negative controls, and explicit reproductions of every Round-1 and Round-2 referee counterexample).
- `submission/check_output.txt` & `check_output.txt` — Exact stdout from an isolated `python3 -u -B -I -W error` execution of `submission/verify.py` (all 9 tests passed in `17.80 s`, exit code `0`, zero warnings).
- `log.md` — Chronological research, red-team audit, Revision 1, and Revision 2 verification log.
- `trace/` — Preserved original solving trajectory directory.
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md` — Revision 2 submission materials.

## Reproducing the Verification

```sh
python3 -u -B -I -W error submission/verify.py
```

Requires only Python 3 standard library (no third-party packages).
