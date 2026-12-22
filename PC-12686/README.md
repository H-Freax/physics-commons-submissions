# PC-12686: Equilibrium Criteria, Admissibility, and Fast Weak-Bath Thermalization of Noncommuting Quantum Spin Lattices (Revision 1)

This directory contains a rigorous partial resolution and verification package for Physics Commons problem **PC-012686** (*Equilibrium criteria for fast weak-bath thermalization of quantum spin lattices*, `https://openrsi.foundation/openrsi-physics/commons/p/PC-012686/`).

## Contents

- `submission/solution.md` — Complete Revision 1 mathematical proofs of Theorems 1–4:
  - **Theorem 1:** Sharp admissibility dichotomy resolving upheld Challenge #2914 (proving that purely qualitative global trivial commutant fails via the $\delta_n = 2^{-n}$ noncommuting dimer family with exact product Gibbs state and $\Omega(4^n)$ mixing time, and establishing uniform local irreducibility of single-site coupling sets).
  - **Theorem 2:** Complete all-temperature ($D = 1$, arbitrary fixed $\beta > 0$) resolution of exact weak-coupling Davies mixing ($O(\log n + \log(1/\epsilon))$ for full single-site Pauli couplings, $O(\log^4 n + \log(1/\epsilon))$ with $\alpha_{\mathrm{MLSI}} = \Omega(\log^{-4} n)$ for arbitrary uniformly locally irreducible $\mathcal{A}_i$ via [CD26] Condition 1 + convolution of enhanced $\widetilde{D}_2$ dissipation, and $O(n + \log(1/\epsilon))$ for finite-bandwidth baths via a size-uniform time-averaged OFT comparison) for Metropolis, Glauber, and Ohmic ($s = 1$) bosonic baths $\gamma_{\mathrm{Ohm}}(\nu) = \frac{\nu}{e^{\beta\nu}-1}e^{-|\nu|/\omega_c}$ (excluding super-Ohmic $s > 1$ rates vanishing at $\nu = 0$); plus finite-coupling macroscopic system–bath thermalization ($t = \widetilde{O}(n^7 \epsilon^{-3})$, resolving Section V of `arXiv:2601.16154`) via the exact Parseval macroscopic-bath parent identity (Lemma 3.2) and the unified constant-plus-$L^2$-strip deconvolution class (covering Gaussian baths via the exact identity $K_{\beta/2}^{\mathrm{MB}} = \sqrt{2}\,c_0 K_1^{\mathrm{G}}$ and Ohmic Gaussian-cutoff baths with $\omega_c > 2/\beta$).
  - **Theorem 3:** First all-temperature ($D \ge 2$, arbitrary fixed $\beta > 0$) polynomial-time mixing guarantees beyond high temperature and commuting Hamiltonians for **single-site** quasilocal KMS Lindblad dynamics, **exact Davies** dynamics, and **finite-coupling macroscopic baths**, proved via: (i) actual frozen-exterior parent Local-Gap across dephasing, matched-boundary, and mismatched-boundary sectors under Full Strong Spatial Mixing on regular boxes (with an explicit 3D rare-activation counterexample showing concentric-shell mixing is insufficient), (ii) first-principles frozen-exterior Local-Gap (via exact $X/Z$ superoperator commutativity, Kato's diamagnetic inequality, trivial box cohomology, and a 1D comb-tree reduction) and super-exponential doubled-parent Local-TQO (via an exact 4-term free-check purification factorization) for the **2D Toric Code at every fixed $\beta > 0$**, (iii) an exact Gaussian modular-shift quasilocality lemma (zero complex-time analyticity), and (iv) explicit verification of every finite-volume stability hypothesis of Nachtergaele–Sims–Young [NSY22, Theorem 6.6 (`arXiv:2010.15337`)].
  - **Theorem 4:** Quantitative diagnosis of the remaining general non-perturbative $D \ge 2$ bottleneck (collapse of $\mathcal{E}_{\mathrm{KMS}}/\mathcal{D}_{\rho_\beta}$ on high-energy eigenstates and $\ell^D$ vs. $\ell\log\ell$ shell competition).
- `submission/verify.py` — Standalone pure-Python 3 stdlib numerical verification script (8 test suites covering all theorems, repaired identities, negative controls, and explicit reproductions of every referee counterexample).
- `submission/check_output.txt` & `check_output.txt` — Exact stdout from an isolated `python3 -u -B -I -W error` execution of `submission/verify.py` (all 8 tests passed in `22.81 s`, exit code `0`, zero warnings).
- `log.md` — Chronological research, red-team audit, and Revision 1 verification log.
- `trace/` — Preserved original solving trajectory directory.
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md` — Revision 1 submission materials.

## Reproducing the Verification

```sh
python3 -u -B -I -W error submission/verify.py
```

Requires only Python 3 standard library (no third-party packages).
