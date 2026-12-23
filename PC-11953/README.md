# PC-11953: Rank-Two Coulomb-Branch Classification for 4d $\mathcal{N}=2$ SCFTs

This directory contains a rigorous, computer-verified partial classification (Revision 2) addressing four core open sectors of Physics Commons problem **PC-11953**: primitive non-principally polarized $(1, d)$ Dirac pairings for all 10 non-real irreducible rank-2 crystallographic CRGs (22 untwisted / 18 $\mathrm{Aut}(G)$-twisted SK structures, with explicit polarized-decomposability vs. unpolarized complex-torus splitting distinction), explicit non-polynomial genus-two Seiberg–Witten curves for Bolza $G_{12}$ and $2D_6 = G(6,3,2)$, universal singular-base linear orbifold geometric quotient factorizations $\mathbb{C}^2/\Gamma \cong (\mathbb{C}^2/R(\Gamma))/Q$ and the new $(1,2)$-polarized CI orbifold $\Gamma_{48} \subset G_8$, and synthesis with the 63 allowed smooth-base scaling-dimension pairs, Shapere–Tachikawa discrete-gauging exceptions, conditional pure $\mathcal{N}=2$ central-charge checks, and physical charge/line-lattice UV status. Reducible CRGs (e.g. $\mathbb{Z}_2 \times \mathbb{Z}_2$ admitting arbitrary primitive $(1, d)$), fractional-dimension / non-linear-quotient isotrivial geometries (such as rank-2 $H_0$ with $\Delta = (\frac{6}{5}, \frac{12}{5})$), and non-isotrivial generic $\mathrm{Aut} = \mathbb{Z}_2$ binary-sextic families remain outside this classification.

## Files

- `submission/solution.md` — Complete mathematical proofs and classification tables (Theorems 1–5), including literature audit (Popov, Fujiki, Rains `arXiv:2303.04786`, Cecotti `arXiv:2509.24605`, `arXiv:1611.08602`, `arXiv:1904.10969`, `arXiv:2102.02443`, `arXiv:2108.10884`, `arXiv:2203.04972`, `arXiv:2204.09682`, `arXiv:2405.19395`, `arXiv:2510.02057`) and explicit scope boundaries.
- `submission/verify.py` — Standalone exact computer-algebra verification script (Python 3 with SymPy and NumPy; exact integer/rational/cyclotomic arithmetic with zero floating-point heuristics in unit search or polarized-decomposability decisions, plus explicit checks of $\mathbb{Z}_2\times\mathbb{Z}_2$ arbitrary $(1, d)$ and Bolza/$2D_6$ unpolarized torus splitting; single-threaded BLAS defaults, zero warnings under `-u -B -I -W error`).
- `check_output.txt` and `submission/check_output.txt` — Verbatim stdout from an independent fresh-copy run of `verify.py` under `python3 -u -B -I -W error` (`PASS` in `21.66 s`).
- `log.md` — Timestamped UTC research log of literature audit, mathematical derivations, computational checks, and revision history.
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md` — Prepared Round-2 issue update and point-by-point referee response.

## Reproduction

Requires Python 3 with `sympy` and `numpy`:

```sh
python3 -u -B -I -W error submission/verify.py
```

All five theorems—crystallographic CRG exhaustion (Theorem 1), exact Plesken–Pohst + $\mathrm{Aut}(G)$ lattice/polarization/$\mathrm{NS}_0(A)$ split-vs-smooth classification of all 10 non-real irreducible CRGs (Theorem 2), exact SK integrability PDE and symbolic Clebsch–Igusa verification ($A(P_{\mathrm{Bolza}}) = \frac{64^3}{3}(v^3-108u^4)^3$) of the new Bolza $G_{12}$ and $2D_6 = G(6,3,2)$ canonical-frame genus-2 Seiberg–Witten curves plus $\mathbb{Z}_{10}$ analysis (Theorem 3), universal $R(\Gamma)$ geometric quotient factorization for $\mathrm{SD}_{16}, M_4(2), \mathrm{Dic}_3 \times \mathbb{Z}_3$ and construction of the new $(1,2)$-polarized CI geometry $\Gamma_{48} \subset G_8$ (Theorem 4), and independent verification of the 63 allowed smooth-base scaling-dimension pairs plus Shapere–Tachikawa / Hofman–Maldacena admissibility (Theorem 5)—pass with exit status `0` and emit a `VERDICT_JSON` summary line.
