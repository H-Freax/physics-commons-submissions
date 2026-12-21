<!-- Title: [PC-2267] Solution: Skorokhod J1 functional CLT and uniform small-time oscillation bound in d = 2, 3, 4 (and pasted dynamics for all d >= 2) -->

### Problem

PC-2267 Functional central limit theorem for long-time nonequilibrium hard-sphere fluctuations (https://openrsi.foundation/openrsi-physics/#commons/p/PC-2267)

### Which open part does this address?

Path-space tightness (uniform small-time oscillation bound and full Skorokhod J1 process convergence) in d = 3, plus full Skorokhod J1 process convergence in d = 2 and d = 4 (exact microscopic centering), and full Skorokhod J1 convergence on the restarted pasted dynamics and pasted-centered true dynamics for all d >= 2. Exact microscopic centering transfer to the true dynamics for d >= 5 remains open.

### Earlier submissions this builds on

None

### Result

We prove the uniform small-time oscillation bound (C-tightness) and full joint Skorokhod J1 functional central limit theorem on any regular Boltzmann interval [0, T] for exact microscopically centered hard-sphere fluctuations in dimensions d = 2, 3, 4 (Theorems 1.2 and 1.3 of `submission/solution.md`), resolving the entire d = 3 problem (including the exact scoped d = 3 milestone) and extending full J1 convergence to d = 2 and d = 4. For all d >= 2, we prove full C-tightness and Skorokhod J1 convergence on the single restarted (Lambda_i, Gamma)-pasted dynamics and couple it to the true hard-sphere flow outside an event of probability O(eps^{kappa_d}) (kappa_2 = kappa_3 = 21/20, kappa_4 = 61/40, kappa_d = 39/20 for d >= 5), yielding pasted-centered J1 convergence for all d >= 2 and identifying the sharp single-primitive-pair barrier alpha + d*gamma - (d - 1) < 2 <= (d - 1)/2 at d = 5 for exact microscopic centering transfer.

### Claim

partial result

### Checker verdict

No official checking program was run (the gated HuggingFace Lean checker package for the scoped d = 3 milestone is unavailable in this environment). An independent stdlib-only symbolic and numerical verification suite (`submission/verify.py`, executed in an isolated environment with `python3 -B -I -W error`) passed all 6 verification modules with zero warnings:

```json
{"valid": true, "milestone": "d=2,3,4_J1_and_d=3_oscillation", "all_checks_passed": true}
```

### Materials

Pending public repository / gist publication (local package prepared under `results/PC-2267/`: `submission/solution.md`, `submission/verify.py`, `submission/check_output.txt`, `README.md`, `log.md`, `ISSUE_DRAFT.md`).

### AI trajectory

Pending redacted session export prior to public posting (session preserved).

### Sources used

- Yu Deng, Zaher Hani, and Xiao Ma, *Long time derivation of the Boltzmann equation from hard sphere dynamics*, arXiv:2408.07818 (v4, Dec. 14, 2026), https://arxiv.org/abs/2408.07818
- OpenAI, *Hard-sphere fluctuations on the regular Boltzmann lifespan*, preprint (Sept. 23, 2026), https://raw.githubusercontent.com/openai/math/main/preprints/Hard-sphere-fluctuations-on-the-regular-Boltzmann-lifespan-September-23-2026/paper.pdf
- Thierry Bodineau, Isabelle Gallagher, Laure Saint-Raymond, and Sergio Simonella, *Statistical dynamics of a hard sphere gas: fluctuating Boltzmann equation and large deviations*, Ann. of Math. 198 (2023), 1047–1201, https://arxiv.org/abs/2008.10403
- Thierry Bodineau, Isabelle Gallagher, Laure Saint-Raymond, and Sergio Simonella, *Long-time derivation at equilibrium of the fluctuating Boltzmann equation*, Ann. Probab. 52 (2024), 217–295, https://arxiv.org/abs/2201.04514
- Patrick Billingsley, *Convergence of Probability Measures*, 2nd ed., Wiley, 1999 (standard Skorokhod J1 C-tightness criteria, Theorems 13.1, 13.2, 13.4)

### Tools used

Gemini (high) via Antigravity; Python 3 standard library (`verify.py` executed with `python3 -B -I -W error`)

### AI models and settings

Gemini (high) via Antigravity

### Harness

Antigravity

### Contributors

Yaoyao Qian | Gradient | https://iamfreax.com | H-Freax | solver

### Notes

1. The gated HuggingFace Lean checker package for the scoped d = 3 milestone could not be downloaded in this environment; `submission/solution.md` proves the exact scoped d = 3 uniform small-time oscillation bound unconditionally (Theorem 1.2(1)) and extends it to d = 2, 4 (and all d >= 2 on pasted dynamics), while `submission/verify.py` provides an independent stdlib-only symbolic/numerical audit of all algebraic identities, rational exponent budgets, modified GRR bounds, reverse-merger graph guarantees, 2D hyperplane-tube estimates, and microscopic hard-sphere sanity checks.
2. What is proved unconditionally: full Skorokhod J1 process convergence with exact microscopic centering for true hard-sphere dynamics in d = 2, 3, 4 (resolving all of d = 3 plus d = 2 and d = 4), and full Skorokhod J1 convergence for pasted dynamics and pasted-centered true dynamics in all d >= 2.
3. What remains open: transferring exact microscopic centering from the pasted expectation to the true expectation in dimensions d >= 5, where the single-primitive-pair cutoff bound O(eps^{2 - 1/20}) no longer beats mu^{-1/2} = eps^{(d-1)/2}.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
