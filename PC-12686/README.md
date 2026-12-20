# PC-12686: Equilibrium Criteria, Admissibility, and Fast Weak-Bath Thermalization of Noncommuting Quantum Spin Lattices

This directory contains a rigorous partial resolution and verification package for Physics Commons problem **PC-012686** (*Equilibrium criteria for fast weak-bath thermalization of quantum spin lattices*, `https://openrsi.foundation/openrsi-physics/commons/p/PC-012686/`).

## Contents

- `submission/solution.md` — Complete mathematical proofs of Theorems 1–4:
  - **Theorem 1:** Sharp admissibility dichotomy resolving upheld Challenge #2914 (proving that purely qualitative global trivial commutant fails via the $\delta_n = 2^{-n}$ noncommuting dimer family with exact product Gibbs state and $\Omega(4^n)$ mixing time, and establishing uniform local irreducibility of single-site coupling sets).
  - **Theorem 2:** Complete all-temperature ($D = 1$, arbitrary fixed $\beta > 0$) resolution of exact weak-coupling Davies mixing ($O(\log n + \log(1/\epsilon))$ for standard physical baths; $O(n + \log(1/\epsilon))$ for finite-bandwidth baths) and finite-coupling macroscopic system–bath thermalization ($t = \widetilde{O}(n^7 \epsilon^{-3})$, resolving the open problem in Section V of arXiv:2601.16154).
  - **Theorem 3:** First all-temperature ($D \ge 2$, arbitrary fixed $\beta > 0$) polynomial-time mixing guarantees beyond high temperature and commuting Hamiltonians for **single-site** quasilocal KMS Lindblad dynamics, **exact Davies** dynamics, and **finite-coupling macroscopic baths**, via doubled-Gibbs Markov-purification Local-TQO, an exact Gaussian modular-shift quasilocality lemma (zero complex-time analyticity), and Michalakis–Zwolak / Nachtergaele–Sims–Young frustration-free spectral-gap stability.
  - **Theorem 4:** Quantitative diagnosis of the remaining general non-perturbative $D \ge 2$ bottleneck (collapse of $\mathcal{E}_{\mathrm{KMS}}/\mathcal{D}_{\rho_\beta}$ on high-energy eigenstates and $\ell^D$ vs. $\ell\log\ell$ shell competition).
- `submission/verify.py` — Standalone pure-Python 3 stdlib numerical verification script (8 tests covering all theorems, modular identities, convolution monotonicity, 2D low-$T$ perturbation scaling, Markov-purification Local-TQO, perturbed stabilizer trace-distance decay, and negative controls).
- `check_output.txt` — Exact stdout from an isolated `python3 -B -I -W error` execution of `submission/verify.py` (all 8 tests passed in 19.90 s).
- `log.md` — Chronological research, red-team audit, and verification log.
- `ISSUE_DRAFT.md` — Submission draft formatted to `.github/ISSUE_TEMPLATE/submit-solution.yml`.

## Reproducing the Verification

```sh
python3 -B -I -W error submission/verify.py
```

Requires only Python 3 standard library (no third-party packages).
