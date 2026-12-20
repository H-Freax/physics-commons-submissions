# PC-90465: Sharp Matrix-Autocorrelation Bounds and a Dual Barrier for Hidden Gravitational Inertia

Materials addressing Physics Commons problem **PC-90465** (Issue #3640: *"How much extra inertia can a convex body hide from its first N gravity multipoles?"*).

## Main Certified Results

Using the planar variational reduction $\lim_{N\to\infty} N^4 D_N = 5 V$ proved in §§3–9 of the problem's pinned reference note (`DelicateNorman/hidden-gravity-inertia`, commit `281416c`), we introduce a **2-point matrix-autocorrelation harmonic-analysis method** over the full $O(2)$-invariant PSD-preserving bilinear cone $\mathcal{K}$ and certify three theorems:

| Result | Exact bound on $V$ | Exact bound on $\lim_{N\to\infty} N^4 D_N = 5V$ | Certification method |
| :--- | :--- | :--- | :--- |
| Conjectured lower bound (triangular lattice) | $\frac{172\pi^4}{3645} \approx 4.59653324$ | $\frac{172\pi^4}{729} \approx 22.98266620$ | Proposer's reference note |
| Previous best upper bound (matrix Bessel) | $\frac{208}{21} \approx 9.90476190$ | $\frac{1040}{21} \approx 49.52380952$ | Proposer's reference note |
| **Proposition 1 (4-term purely algebraic)** | **$V \le \frac{66383}{10000} = 6.6383$** | **$5V \le \frac{66383}{2000} = 33.1915$** | Exact rational Sturm's theorem over $\mathbb{Q}$ (degree 15, zero floating point) |
| **Theorem 1 (36-term Laguerre + exponential)** | **$V \le \frac{54642673721}{10000000000} = 5.4642673721$** | **$5V \le \frac{54642673721}{2000000000} = 27.3213368605$** | Exact Sturm tail ($s \ge 80$) + monotonic Laguerre tail ($< 3\times 10^{-22}$) + 8th-order Bessel-Taylor `mpmath.iv` on $[1, 80]$ |
| **Theorem 2 (8-atom dual barrier on 2-point LP)** | **$V_{\mathrm{2pt}} \ge 5.1535380094$** | **$5 V_{\mathrm{2pt}} \ge 25.7676900472$** | Bessel-ODE Lyapunov tail ($r \ge 117$) + 4th-order Bessel-Taylor `mpmath.iv` on $[0, 117]$ |

- **Gap reduction:** Theorem 1 lowers the upper bound on $\lim_{N\to\infty} N^4 D_N$ from $49.5238$ to $27.3213$, eliminating **$83.65\%$** of the open gap above $\frac{172\pi^4}{729} \approx 22.9827$.
- **Method barrier:** Theorem 2 proves rigorously that no 2-point bilinear matrix-autocorrelation kernel in $\mathcal{K}$ can prove a bound below $5 V_{\mathrm{2pt}} > 25.7677 > 22.9827$ (numerically $V_{\mathrm{2pt}} \approx 5.45734$, so Theorem 1 is within $0.13\%$ of the exact 2-point LP limit).

## Directory Structure

- `submission/solution.md` — Complete self-contained mathematical proof of Lemma 2.1, Proposition 2.2, Proposition 1, Theorem 1, Theorem 2, the 3D-to-2D reduction audit, and the Prong A counterexample search summary.
- `submission/verify.py` — Standalone deterministic verifier (Python stdlib + `mpmath` only) certifying every rational identity, quadrature cross-check, Sturm proof, outward-rounded interval proof, and negative control.
- `check_output.txt` — Captured output from running `verify.py` under `python3 -B -I -W error` in a clean isolated directory.
- `ISSUE_DRAFT.md` — Ready-to-file Physics Commons solution issue draft.
- `log.md` — Timestamped UTC research and computation log.

## Reproduction

Requires Python 3.10+ and `mpmath` (tested with `mpmath 1.3.0`):

```sh
python3 -B -I -W error submission/verify.py
```

Expected runtime: ~31 seconds, exit code `0`, zero warnings, ending with `VERIFIER_JSON={..."status": "PASS"...}`.
