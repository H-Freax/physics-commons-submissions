# Physics Commons PC-11307 — Submission Materials (Revision 1)

**Problem:** PC-11307 — *Kauzmann transition and ideal-glass close packing at the $d \log d$ scale*
**Page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-11307
**Claim:** Partial result (unconditional continuum hard-sphere Royen-GCI cage-entropy and virial bounds, validated 1RSB separation $\Phi_{\mathrm{GCP}} > \Phi_K$ and global-extremum proof for $\hat{\varphi}_{\mathrm{th}}$, exact dissociation identities plus formal fixed-$\hat{A}_1$ truncated asymptotics, and unconditional general-$g(\bar{\mu})$ global optimality theorem for all integer $m \ge 2$).

## Contents

- `submission/solution.md` — Revised mathematical-physics proofs and formal asymptotic derivations across four pillars, with strict separation between unconditional theorems, validated interval bounds, high-precision numerical estimates, and formal fixed-$\hat{A}_1$ approximations.
- `submission/verify.py` — Self-contained verification and genuinely validated interval-certification script (`mpmath.iv` alternating-series `erfc_iv`, validated composite midpoint quadrature with proved derivative/tail bounds, referee counterexample checks, and combinatorial tests).
- `submission/check_output.txt` and `check_output.txt` — Verbatim stdout from a clean isolated run of `verify.py` under `python3 -u -B -I -W error`.
- `log.md` — Timestamped UTC research and revision log.
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md` — Prepared issue update and point-by-point referee response.

## Reproducing the Verification

```sh
python3 -u -B -I -W error submission/verify.py
```

Requires Python 3 with `numpy`, `scipy`, and `mpmath`.
