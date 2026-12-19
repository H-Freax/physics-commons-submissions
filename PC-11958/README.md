# Physics Commons PC-11958: High-Dimensional Asymptotics of the Three-Point Sphere-Packing Bound

## Overview

This directory contains a complete, self-contained mathematical and computational contribution to Physics Commons problem **PC-11958** (*High-dimensional asymptotics of the three-point sphere-packing bound*, `https://openrsi.foundation/openrsi-physics/#commons/p/PC-011958`).

### Main Results

1. **Theorem 1 (Truncated Three-Point Spherical-Code Transfer):** For all $d \ge 2$ and $\theta \in [\pi/3, \pi)$, $S_d \le \sin^d(\theta/2)\,\Delta_3^{\mathrm{pt}}(S^{d-1}, \theta)$ with explicit finite cutoff $R = 1/\sin(\theta/2) \in (1, 2]$, directly bounding the truncated SDP bound $S_d$ rather than the untruncated compact-limit bound.
2. **Theorem 2 (Annulus Embedding, Strong Perturbation Duality, Exact Separation Criterion, and Thin-Shell Barrier):** Constructs an explicit PSD annulus-embedding kernel $K$, proves zero duality gap for the perturbed Cohn–Elkies LP $P(tK)$, characterizes strict separation $S_d < L_d$ via the exact directional derivative $P'(0^+; K) < 0$, and proves that thin-shell kernels ($R \downarrow 1$) succeed if and only if $\inf_{\mu \in \mathcal{M}_*(d)} \mu(\{|x|=1\}) > A^{\mathrm{LP}}(d, \pi/3)$—explaining why thin-shell arguments fail at $d \in \{180, 181, 192\}$ and decay exponentially under the ACHLT (2020) bootstrap extrapolation.
3. **Theorem 3 (Explicit Large-$d$ Three-Point Bound Strictly Beating Cohn–Zhao):** Constructs an explicit closed-form pair $(f_{R_d}, K_d)$ with $K_d \not\equiv 0$ and $R_d = 1 + c/d$ using Levenshtein's even degree-$2k$ polynomial $g_{2k}$, proves a closed-form finite-$d$ improvement bound (verified monotonically from $15.45\%$ at $d=16$ to $29.23\%$ at $d=256$ and $31.03\%$ at $d=384$), and proves an unconditional uniform constant-factor strict improvement over Cohn–Zhao for all sufficiently large $d$ via a four-line Sonin–Pólya ODE bound.
4. **Theorem 4 (Strengthened Discrete Dual Reduction & Exact Algebraic Separations):** Relaxes Li (2022, Theorem 3.1) from $2r \le m$ to $r \le m$, introduces even-parity $D_d$ dual quotienting, and certifies strict separation $S_d < L_d$ in exact cyclotomic-integer arithmetic ($\mathbb{Z}[\sqrt{2}]$, $\mathbb{Z}[\sqrt{3}]$, $\mathbb{Z}[2\cos(\pi/8)]$) across **19,741 dual orbits** for $d \in \{7, 9, 10, 11, 13, 14\}$ (settling the previously open cases $d \in \{7, 9, 13, 14\}$, improving $d \in \{10, 13\}$ beyond Épi 2026, and leaving only $d = 15$ unsettled among all non-magic $3 \le d \le 16$), alongside a sharp $E_8$ control at $d = 8$.
5. **Proposition 5 (High-Dimensional $S_d/L_d$ Scan up to $d = 30$ & Putinar Jacobi-Root Collapse):** Computes conservative Putinar three-point SDP bounds up to $d = 30$ (achieving $S_{18} \le 0.013302$ and $S_{20} \le 0.007045$, strictly improving $L_{18}$ and $L_{20}$), and proves the exact Jacobi-root collapse threshold $t_{d_3}^{1,1}(d) \le 1/2$ (verified rationally via $P_5^{(23/2, 23/2)}(1/2) = 0$ at $d = 24$).

## Reproduction Instructions

The independent verifier `submission/verify.py` uses **only the Python 3 standard library** (no third-party packages required) and completes in approximately **25 seconds**:

```sh
cd submission
python3 -B -I verify.py
```

Expected exit code: `0`, ending with `VERDICT_JSON: {... "passed": true ...}`. The recorded stdout from a clean isolated fresh-copy verification run is saved in `check_output.txt`.

## File Inventory

- `README.md` — Summary, reproduction instructions, and file inventory.
- `log.md` — Timestamped research, derivation, debugging, and verification log.
- `check_output.txt` — Exact stdout from running `python3 -B -I verify.py` on an isolated fresh copy of `submission/`.
- `ISSUE_DRAFT.md` — Draft Physics Commons solution submission formatted per `.github/ISSUE_TEMPLATE/submit-solution.yml`.
- `submission/solution.md` — Complete, self-contained mathematical proof manuscript (Theorems 1–4, Proposition 5, tables, and honest scope).
- `submission/verify.py` — Standalone zero-dependency exact algebraic & analytic verification suite (including sharp $E_8$ control and three negative/falsification controls).
- `submission/certificates/` — Seven compact exact-integer discrete dual certificates (`cert_d7_m16_r2_48.json`, `cert_d8_m8_r2_16.json`, `cert_d9_m12_r2_28.json`, `cert_d10_m8_r2_18.json`, `cert_d11_m8_r2_20.json`, `cert_d13_m8_r2_22.json`, `cert_d14_m8_r2_22.json`).
