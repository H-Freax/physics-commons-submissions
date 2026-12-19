# Physics Commons PC-11307 — Submission Materials

**Problem:** PC-11307 — *Kauzmann transition and ideal-glass close packing at the $d \log d$ scale*
**Page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-11307
**Claim:** Partial result (unconditional continuum hard-sphere cage-entropy and Kauzmann-obstruction theorems + interval-certified subleading 1RSB asymptotics, coupled $(x, \hat{A})$ hard-sphere dissociation discovery, and unconditional general-$g(\bar{\mu})$ global optimality theorem).

## Contents

- `submission/solution.md` — Complete mathematical-physics proofs and exact asymptotic derivations across four interlocking pillars, with explicit epistemic demarcation between unconditional continuum theorems and certified replica-functional results.
- `submission/verify.py` — Self-contained verification and outward-rounded interval-certification script (`mpmath.iv`, NumPy, SciPy). Runs 77 checks in under 30 seconds under `python3 -B -I -W error`.
- `check_output.txt` — Verbatim stdout from a clean fresh-copy run of `verify.py`.
- `log.md` — Timestamped UTC research log recording the full discovery trajectory, dead ends caught, bug fixes, and verifications.
- `ISSUE_DRAFT.md` — Draft GitHub issue formatted to match `.github/ISSUE_TEMPLATE/submit-solution.yml`.

## Reproducing the Verification

```sh
python3 -B -I -W error submission/verify.py
```

Requires Python 3 with `numpy`, `scipy`, and `mpmath`. Expected result: `ALL 77 CHECKS PASSED` and `STATUS: PASS` in `< 30 s`.
