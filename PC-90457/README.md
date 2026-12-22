# PC-90457: Smallest Distance-7 Binary CSS Code Supporting a Transversal $T$ Gate

## Summary of Results

This submission establishes **strictly improved, completely self-contained, exact-rationally certified lower bounds** for Physics Commons problem **PC-90457** (Issue #3691: open range previously $56 \le n_{\min}(d=7) \le 95$), alongside a reduced-footprint $[[95, 1, 7]]$ construction and structured search audit:

1. **General Lower Bound (ALL odd exponents $a_i \in \{1, 3, 5, 7\}$, projective or non-projective):**
   $$n_{\min}(d=7) \ge 63 \qquad (\text{raising } 56 \to 63, \text{ with } n = 64 \text{ also excluded for projective codes}).$$
   The proof is self-contained (zero reliance on external computer enumerations) and combines self-orthogonal support restrictions ($d_X \ge 23$), stabilizer-complement bounds ($n - \operatorname{wt}(c) \ge 23, \neq 24$), exact rational Golay rigidity at length $23$, a new Golay-coset bijection/pair decomposition, and exact integer Farkas dual certificates for Quantum MacWilliams linear programs.
2. **Companion Distance-6 Lower Bound:** No projective generalised triorthogonal code with $k = 1, U = T$, and $d_Z \ge 6$ exists for any $n \le 61$ (extending the $n \le 54$ frontier of Wills–Jain–Singh `arXiv:2609.30860` by 7 lengths, and independently re-proving $n_{\min}(d=7) \ge 63$ via single-qubit shortening).
3. **Sharp Subfamily Lower Bounds (Uniform / Triply-Even & Doubly-Even Exponents):**
   - **Uniform $a_i \equiv 1 \pmod 8$ ($T^{\otimes n} \mapsto T_L$):** $n \ge 113$ (ALL codes), $n \ge 119$ (projective).
   - **Uniform $a_i \equiv 5 \pmod 8$ ($(T^5)^{\otimes n} \mapsto T_L$):** $n \ge 101$ (ALL codes), $n \ge 108$ (projective).
   - **Uniform $a_i \equiv 3 \pmod 8$ ($(T^3)^{\otimes n} \mapsto T_L$):** $n \ge 75$ (ALL codes), $n \ge 91$ (projective).
   - **Uniform $a_i \equiv 7 \pmod 8$ ($(T^\dagger)^{\otimes n} \mapsto T_L$):** $n \ge 71$ (ALL codes), $n \ge 79$ (projective, $n \notin \{80, 86, 88, 89, 90\}$).
   - **Union over all uniform odd exponents (triply-even $C$):** $n \ge 71$ (ALL codes), $n \ge 79$ (projective).
   - **Mixed $a_i \in \{1, 5\}$ ($a_i \equiv 1 \pmod 4$):** $n \ge 93$ (ALL codes).
4. **Reduced-Footprint $[[95, 1, 7]]$ Code & $n \le 94$ Search Audit:** Constructed an explicit uniform $(T^\dagger)^{\otimes 95}$ ($a_i = 7$) $[[95, 1, 7]]$ code with only $r = 23$ $X$-stabilizer generators ($N = 24$, max stabilizer weight $40$, improving Sullivan's $r = 25, N = 26$, max weight $72$), verified by both `verify.py` and the proposer's `--check-json` checker, and audited eight structured construction families for $n \le 94$.

## Files

- `submission/solution.md` — Full mathematical proofs of Theorems 1–4, Golay rigidity, Golay-coset bijection, and Front-1 construction audit.
- `submission/verify.py` — Pure Python 3 standard library verifier (exact `fractions.Fraction` arithmetic, zero floating-point operations in any proof check, verifies all 752 Farkas certificates + Golay rigidity + `code_95_r23.json`).
- `submission/certificates.json` — Exact integer Farkas dual certificates and degree-6/7 Golay rigidity polynomials.
- `submission/code_95_r23.json` — Explicit reduced-footprint $[[95, 1, 7]]$ ($r = 23$, $a_i = 7$) CSS code in proposer JSON format.
- `submission/check_output.txt` and `check_output.txt` — Verbatim isolated output of `python3 -B -I -W error verify.py` and proposer `--check-json` check.
- `log.md` — Timestamped UTC research, computation, and revision log.
- `trace/trajectory.jsonl` — Redacted 40-message excerpt (`limited: true`) from the initial agent session; full chronological summary is in `log.md`.

## Reproduction Commands

Using only Python 3 (standard library, no third-party packages required):

```sh
mkdir -p /tmp/pc-check-PC-90457
cp submission/verify.py submission/certificates.json submission/code_95_r23.json /tmp/pc-check-PC-90457/
cd /tmp/pc-check-PC-90457
python3 -B -I -W error verify.py
```

Expected runtime: ~1.3 s. All 752 exact rational Farkas certificates, Golay rigidity proofs, and `code_95_r23.json` pass deterministically with `"valid": true`.

## Key Sources

- M. Sullivan, Phys. Rev. A 109, 042416 (2024), https://arxiv.org/abs/2307.14425
- S. P. Jain and V. V. Albert, IEEE JSAIT 6, 127–137 (2025), https://arxiv.org/abs/2408.12752
- A. Wills, S. P. Jain, and S. Singh (2026), https://arxiv.org/abs/2609.30860
- A. Wills (2026), https://arxiv.org/abs/2608.24000
- A. Gong, C. A. Pattison, P. Rall, and A. Wills (2026), https://arxiv.org/abs/2608.09727
- H. Jacinto et al. (2026), https://arxiv.org/abs/2606.07734
- S. Nezami and J. Haah, Phys. Rev. A 106, 012437 (2022), https://arxiv.org/abs/2107.09684
- S. Koutsioumpas, D. Banfield, and A. Kay (2022), https://arxiv.org/abs/2210.14066
- S. Bravyi and A. Cross (2015), https://arxiv.org/abs/1509.03239
- Physics Commons Issue #3691: https://github.com/OpenRSI-Foundation/physics-commons/issues/3691
