# PC-11953: Rank-Two Coulomb-Branch Classification for 4d $\mathcal{N}=2$ SCFTs

This directory contains a rigorous, computer-verified partial classification addressing four core open sectors of Physics Commons problem **PC-11953**: isotrivial and completely (iso-)split geometries, non-principally polarized $(1, d)$ Dirac pairings, explicit non-polynomial genus-two Seiberg–Witten curves with extended automorphisms, and singular-base (non-freely-generated) orbifold Coulomb branches.

## Files

- `submission/solution.md` — Complete mathematical proofs and classification tables (Theorems 1–5), including literature audit (2005–2026) and explicit scope boundaries.
- `submission/verify.py` — Standalone exact computer-algebra verification script (Python 3 with SymPy and NumPy, exact integer/rational/cyclotomic arithmetic, zero warnings under `-B -I -W error`, ~20 s runtime).
- `check_output.txt` — Verbatim stdout from an independent fresh-copy run of `verify.py` under `python3 -B -I -W error`.
- `log.md` — Timestamped UTC research log of literature audit, mathematical derivations, computational checks, and error resolutions.
- `ISSUE_DRAFT.md` — Draft Physics Commons solution issue formatted to `.github/ISSUE_TEMPLATE/submit-solution.yml`.

## Reproduction

Requires Python 3 with `sympy` and `numpy`:

```sh
python3 -B -I -W error submission/verify.py
```

All five theorems—crystallographic CRG exhaustion (Theorem 1), exact Plesken–Pohst + $\mathrm{Aut}(G)$ lattice/polarization/theta-null classification of all 10 non-real irreducible CRGs (Theorem 2), exact SK integrability PDE and Clebsch–Igusa verification of the new Bolza $G_{12}$ and $2D_6 = G(6,3,2)$ canonical-frame genus-2 Seiberg–Witten curves plus $\mathbb{Z}_{10}$ analysis (Theorem 3), universal $R(\Gamma)$ factorization resolving $\mathrm{SD}_{16}, M_4(2), \mathrm{Dic}_3 \times \mathbb{Z}_3$ and constructing the new $(1,2)$-polarized CI geometry $\Gamma_{48} \subset G_8$ (Theorem 4), and independent verification of the 63 allowed smooth-base scaling-dimension pairs plus Shapere–Tachikawa / Hofman–Maldacena central-charge admissibility (Theorem 5)—pass with exit status `0` and emit a `VERDICT_JSON` summary line.
