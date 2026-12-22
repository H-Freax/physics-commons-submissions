# PC-11953: Rank-Two Coulomb-Branch Classification for 4d $\mathcal{N}=2$ SCFTs

This directory contains a rigorous, computer-verified partial classification addressing four core open sectors of Physics Commons problem **PC-11953** within the class of **finite linear orbifold quotients in weight-one special coordinates** ($\mathcal{C} = \mathbb{C}^2 / \Gamma$) and **rigid extended-automorphism genus-two curves**: non-principally polarized $(1, d)$ Dirac pairings for all 10 non-real irreducible rank-2 crystallographic CRGs (22 untwisted / 18 $\mathrm{Aut}(G)$-twisted SK structures), explicit non-polynomial genus-two Seiberg–Witten curves for Bolza $G_{12}$ and $2D_6 = G(6,3,2)$, universal geometric quotient factorizations $\mathbb{C}^2/\Gamma \cong (\mathbb{C}^2/R(\Gamma))/Q$ and the new $(1,2)$-polarized CI orbifold $\Gamma_{48} \subset G_8$, and synthesis with the 63 allowed smooth-base scaling-dimension pairs, Shapere–Tachikawa discrete-gauging exceptions, and UV status. Fractional-dimension / non-linear-quotient isotrivial geometries (such as rank-2 $H_0$ with $\Delta = (\frac{6}{5}, \frac{12}{5})$) and non-isotrivial generic $\mathrm{Aut} = \mathbb{Z}_2$ binary-sextic families remain open.

## Files

- `submission/solution.md` — Complete mathematical proofs and classification tables (Theorems 1–5), including literature audit (Popov, Fujiki, Cecotti `arXiv:2509.24605`, `arXiv:1611.08602`, `arXiv:1904.10969`, `arXiv:2102.02443`, `arXiv:2108.10884`, `arXiv:2203.04972`, `arXiv:2405.19395`, `arXiv:2510.02057`) and explicit scope boundaries.
- `submission/verify.py` — Standalone exact computer-algebra verification script (Python 3 with SymPy and NumPy; exact integer/rational/cyclotomic arithmetic with zero floating-point heuristics in unit search or split/smooth decisions, single-threaded BLAS defaults, zero warnings under `-u -B -I -W error`).
- `check_output.txt` and `submission/check_output.txt` — Verbatim stdout from an independent fresh-copy run of `verify.py` under `python3 -u -B -I -W error`.
- `log.md` — Timestamped UTC research log of literature audit, mathematical derivations, computational checks, and revision history.

## Reproduction

Requires Python 3 with `sympy` and `numpy`:

```sh
python3 -u -B -I -W error submission/verify.py
```

All five theorems—crystallographic CRG exhaustion (Theorem 1), exact Plesken–Pohst + $\mathrm{Aut}(G)$ lattice/polarization/$\mathrm{NS}_0(A)$ split-vs-smooth classification of all 10 non-real irreducible CRGs (Theorem 2), exact SK integrability PDE and symbolic Clebsch–Igusa verification ($A(P_{\mathrm{Bolza}}) = \frac{64^3}{3}(v^3-108u^4)^3$) of the new Bolza $G_{12}$ and $2D_6 = G(6,3,2)$ canonical-frame genus-2 Seiberg–Witten curves plus $\mathbb{Z}_{10}$ analysis (Theorem 3), universal $R(\Gamma)$ geometric quotient factorization for $\mathrm{SD}_{16}, M_4(2), \mathrm{Dic}_3 \times \mathbb{Z}_3$ and construction of the new $(1,2)$-polarized CI geometry $\Gamma_{48} \subset G_8$ (Theorem 4), and independent verification of the 63 allowed smooth-base scaling-dimension pairs plus Shapere–Tachikawa / Hofman–Maldacena admissibility (Theorem 5)—pass with exit status `0` and emit a `VERDICT_JSON` summary line.
