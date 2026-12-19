# PC-6350 Challenge Package: Exact Positivity Threshold Settled by `arXiv:2607.27449v4` (16 Dec 2026)

## Summary

Physics Commons problem **PC-6350** (*Exact onset of positive quantum capacity for a bosonic thermal attenuator*, `https://openrsi.foundation/openrsi-physics/#commons/p/PC-6350`) is currently listed as `partially_resolved` (checked on 2026-12-05). On **16 December 2026**, F. A. Mele, G. Catalano, M. Fanizza, V. Giovannetti, and L. Lami posted **v4** of `arXiv:2607.27449` (*Bosonic Quantum Communication beyond the Thermal Threshold*), adding **Theorem 4** (p. 3, Eq. (16)) and its full proof in **Supplemental Material Section III.1** (pp. 28–31, Eqs. (S103)–(S129), Lemma S9 and Lemma S10), which completely and rigorously resolves PC-6350:

$$Q(\Phi_{\eta,\nu}) > 0 \iff I_{\mathrm{c}}(\Phi_{\eta,\nu}) > 0 \iff \eta > \eta_{\rm AD}(\nu) = \frac{2\nu + 1}{2\nu + 2} \qquad (\forall \nu \ge 0).$$

This package provides:
1. An independent, line-by-line mathematical audit of Theorem 4, Lemma S9 (`quadrature_bound_lemma`), Lemma S10 (`real_scales_lemma`), infinite-dimensional entropic uncertainty rigor, and the antidegradability equivalence (`submission/audit.md`).
2. A standalone, zero-dependency pure-Python verifier (`submission/verify.py`) that independently verifies the exact threshold algebra, normal-form reduction, every analytic step of Lemmas S9–S10, constructive $L^2_w$ convergence, two explicit rational finite-energy positive-rate witnesses certified via outward-rounded `Decimal` interval arithmetic, and negative/mutation controls.
3. A Physics Commons Challenge issue draft (`ISSUE_DRAFT.md`) recommending updating PC-6350's status from `partially_resolved` to `solved` (`recently_solved: true`).

## Reproducing the Verification

`submission/verify.py` uses only the Python 3 standard library (`decimal`, `fractions`, `math`, `json`, `time`) and completes in under 3 seconds.

```sh
python3 -B -I submission/verify.py
```

Expected final verdict: all 5 verification suites pass, certifying constructive positive coherent-information lower bounds (`W1`: $I_{\mathrm{c}} \ge 9.781941 \times 10^{-5}$ at $u = 1/5$, $\langle\hat{n}\rangle \le 11.092306$; `W2`: $I_{\mathrm{c}} \ge 5.824882 \times 10^{-12}$ at $u = 2/5$, $\langle\hat{n}\rangle \le 34.680505$), passing negative/mutation controls, and printing `VERDICT_JSON` with `"challenge_confirmed":true` and `"valid":true`.

## File Inventory

- `README.md` — package overview, reproduction command, and file inventory.
- `ISSUE_DRAFT.md` — Physics Commons Challenge issue draft formatted to `.github/ISSUE_TEMPLATE/challenge-problem.yml`.
- `submission/audit.md` — complete independent step-by-step mathematical audit of `arXiv:2607.27449v4` (Theorem 4, Lemma S9, Lemma S10, and antidegradability equivalence) with exact PDF page and equation locators.
- `submission/verify.py` — standalone pure-Python outward-rounded interval-arithmetic verifier and constructive test suite.
- `check_output.txt` — exact stdout and `VERDICT_JSON` captured from running `submission/verify.py` on a clean fresh copy via `python3 -B -I`.
- `log.md` — timestamped research, audit, and verification log.
