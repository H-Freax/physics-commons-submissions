# Physics Commons PC-11958: High-Dimensional Asymptotics of the Three-Point Sphere-Packing Bound

## Overview

This directory contains a complete, self-contained mathematical and computational contribution to Physics Commons problem **PC-11958** (*High-dimensional asymptotics of the three-point sphere-packing bound*, `https://openrsi.foundation/openrsi-physics/#commons/p/PC-011958`).

### Main Results

1. **Theorem 1 (Truncated Three-Point Spherical-Code Transfer):** For all $d \ge 2$ and $\theta \in [\pi/3, \pi)$, $S_d \le \sin^d(\theta/2)\,\Delta_3^{\mathrm{pt}}(S^{d-1}, \theta)$ with explicit finite cutoff $R = 1/\sin(\theta/2) \in (1, 2]$, directly bounding the truncated SDP bound $S_d$ rather than the untruncated compact-limit bound.
2. **Theorem 2 (Explicit Annulus and Multi-Shell PSD Embedding):** Constructs an explicit PSD annulus-embedding kernel $K$ lifting any Delsarte spherical-code bound $M \ge A^{\mathrm{LP}}(d, \theta(R))$ on $A_R = \{1 \le |x| \le R\}$ ($1 < R < 2$) into $S_d$, together with a disjoint multi-shell generalization.
3. **Theorem 3 (Closed-Form Finite-Dimensional Three-Point Improvement over the Angle-$\theta_k$ Cohn–Zhao Bound):** Constructs an explicit closed-form pair $(f_R, K)$ with $K \not\equiv 0$ and $R = 1 + c/d$ using Levenshtein's even degree-$2k$ polynomial $g_{2k}$ ($s_k = t_k^{1,1} \le 1/2$, $\theta_k = \arccos(s_k) \to \pi/3$), proving a closed-form finite-$d$ upper bound for every $d \ge 4$ and demonstrating strict improvements over $\Delta_{\mathrm{CZ}}(d, \theta_k)$ across $d \in \{16, 24, 32, 64, 128, 256, 384\}$ (from $15.45\%$ at $d = 16$ to $29.23\%$ at $d = 256$ and $31.03\%$ at $d = 384$). (Note: $\Delta_{\mathrm{CZ}}(d, \theta_k)$ at angles $\theta_k \to \pi/3$ has asymptotic exponent $-0.598586\dots$, weaker than the angle-optimized Cohn–Zhao exponent $-0.59905576\dots$ and the exact two-point Cohn–Elkies exponent $-0.6044\dots$ of OpenAI August 2026, Chapter 1, Theorem 1.1.)
4. **Theorem 4 (Strengthened Discrete Dual Reduction & Exact Algebraic Separations):** Relaxes Li (2022, Theorem 3.1) from $2r \le m$ to $r \le m$, introduces even-parity $D_d$ dual quotienting, and certifies strict separation $S_d < L_d$ in exact cyclotomic-integer arithmetic ($\mathbb{Z}[\sqrt{2}]$, $\mathbb{Z}[\sqrt{3}]$, $\mathbb{Z}[2\cos(\pi/8)]$) across **19,741 dual orbits** for $d \in \{7, 9, 10, 11, 13, 14\}$—**newly settling the previously open dimensions $d \in \{7, 14\}$**, **improving Épi (2026, Table 2)'s lower bounds on $L_d$ in $d \in \{10, 13\}$**, and **independently re-certifying $S_d < L_d$ in $d \in \{9, 10, 11, 13\}$** (where strict separation already followed from Épi 2026 Table 2 combined with Cohn–de Laat–Salmon 2022 Table 1.1)—alongside a sharp $E_8$ control at $d = 8$, leaving only $d = 15$ unsettled among all non-magic $3 \le d \le 16$.
5. **Section 6 (Uncertified Numerical Putinar SDP Diagnostics, $4 \le d \le 30$):** Exploratory floating-point solver observations only (no certified SDP/SOS feasibility certificates or analytic collapse threshold claimed).

## Reproduction Instructions

The independent verifier `submission/verify.py` uses **only the Python 3 standard library** (no third-party packages required):

```sh
cd submission
python3 -B -I -W error verify.py
```

Expected exit code: `0` with 0 warnings, ending with `VERDICT_JSON: {... "passed": true ...}`. The verbatim stdout from a clean isolated fresh-copy verification run is saved in `submission/check_output.txt` and `check_output.txt`.

## File Inventory

- `README.md` — Summary, reproduction instructions, and file inventory.
- `log.md` — Timestamped research, derivation, debugging, and verification log.
- `submission/check_output.txt` and `check_output.txt` — Exact stdout from running `python3 -B -I -W error verify.py` on an isolated fresh copy of `submission/`.
- `submission/solution.md` — Complete, self-contained mathematical proof manuscript (Theorems 1–4, uncertified numerical diagnostics in Section 6, and honest scope).
- `submission/verify.py` — Standalone zero-dependency exact algebraic & analytic verification suite (including sharp $E_8$ control and three negative/falsification controls).
- `submission/certificates/` — Seven compact exact-integer discrete dual certificates (`cert_d7_m16_r2_48.json`, `cert_d8_m8_r2_16.json`, `cert_d9_m12_r2_28.json`, `cert_d10_m8_r2_18.json`, `cert_d11_m8_r2_20.json`, `cert_d13_m8_r2_22.json`, `cert_d14_m8_r2_22.json`).
