# PC-90393 — Spectral-Gap Reduction, Sharpened Sign-Change Bound ($R^{101}$), Smooth-Ring Full-Rank No-Go, and Certified Odd-Ring Witnesses ($N = 9, \dots, 21$)

## Result Summary

For Physics Commons problem **PC-90393** (whether arbitrarily large odd mirror-symmetric Newtonian coorbital rings can sustain $D \ge 1/10$ with uniformly bounded mass ratio $R \le K$), we prove five rigorous partial and structural results strongly pointing to a negative answer ($R_N \to \infty$), while leaving the full arbitrary-disordered-mass conjecture explicitly open:

1. **Theorem 1 (Rank-1 Decomposition, Fourier Dipole Extinction & Spectral-Gap Reduction):** $A_{\mathrm{coorb}} = A_{\mathrm{pure}} - s c^T$, Parseval applied to the moving-arc energy bound proves $\alpha^2 + \beta^2 \le \frac{\log(2K)+2+2\pi^2}{2(\log(N/(2K)) - \pi^2/24)}$, forcing $\sigma_{\min}(A_{\mathrm{pure}}(x)) = O_K(N / (D\sqrt{\log N}))$ whenever $D > 0$.
2. **Theorem 2 (Sharpened Sign-Change Obstruction):** Analytic integration of $(D - s r)_+^2 dr/r$ halves the exponent in the Zhang–Cui bound from $N \le C R^{201} s$ to $N \le C' R^{101} s$ (for $D \ge 1/10$, and $R^{1+1/D^2}$ in general).
3. **Theorem 3 ($C^4$ Smooth-Ring Full-Rank No-Go):** Via an exact integral identity $\lambda_k = \frac{N^2}{4\pi^2}\sin\frac{2\pi k}{N}\int_0^\infty \frac{x\tanh(Nx/2)}{\cosh x - \cos(2\pi k/N)}dx$ and two-band bounded-variation Fourier splitting, every odd $C^4$ diffeomorphism family $\theta_j = \Psi(2\pi j/N)$ satisfies $\sigma_{\min}(A_{\mathrm{pure}}) = \Omega_\Psi(N)$ and $\operatorname{rank}(A_{\mathrm{coorb}}) = n$ (zero asymmetry, even for signed masses) for all sufficiently large odd $N \ge N_0(\Psi)$.
4. **Theorem 4 (Nearest-Neighbor Telescoping & SSH Necessity of Positivity):** For the nearest-neighbor operator $F_{\mathrm{NN}}$, arbitrary disordered positive equilibria satisfy $U F_{\mathrm{NN}} U = W(S^{-1}-S)$ with an unconditional $\Omega(N/K^3)$ spectral gap; conversely, an explicit SSH dimerized domain-wall counterexample with gap ratio $4$ achieves $\sigma_{\min}(A_{\mathrm{pure}}) < 0.35$ and $s^T(A_{\mathrm{pure}}^T)^+ c > 4.7$ at $N = 31, 51, 61$ when positivity of $u$ is dropped.
5. **Theorem 5 (60-Digit Interval Certification of 7 Record Witnesses):** Rigorous Krawczyk/Kantorovich certification in `mpmath.iv` certifies $R_9 < 1.933876$ (prior $< 10$), $R_{11} < 3.470893$ (prior $< 13$), $R_{13} < 2.772032$, $R_{15} < 5.360321$, $R_{17} < 4.709100$ (prior $< 4.77$), $R_{19} < 10.991939$, and $R_{21} < 15.355362$, all with $D > 0.1019$ and uniquely separated $\pi$-gap symmetry.

## Method

- Analytic rank-1 decomposition of the parity block $A_{\mathrm{coorb}} = A_{\mathrm{pure}} - s c^T$, Parseval Fourier analysis of the convex moving-arc energy bound, exact Mittag-Leffler/Laplace integral representation of regular-polygon eigenvalues, bounded-variation discrete summation by parts, and nearest-neighbor diagonal congruence.
- High-precision Newton polishing (65 digits) and 60-digit interval-arithmetic (`mpmath.iv`) Krawczyk/Newton–Kantorovich certification with independent full $N \times N$ Cartesian force checks.

## Sources Used (Directly Opened)

- OpenRSI-Foundation/physics-commons#3406 (PC-90393 problem statement and metadata): https://github.com/OpenRSI-Foundation/physics-commons/issues/3406
- X. Zhang and Z. Cui, `proof.md` (pinned commit `200a683af8b877bdf19eab27f9561a913fc2225e`): https://github.com/DelicateNorman/odd-coorbital-masses/blob/200a683af8b877bdf19eab27f9561a913fc2225e/proof.md

## Reproduction Commands

Run the standalone independent verifier on a fresh copy in `/tmp/`:

```bash
rm -rf /tmp/pc-check-PC-90393 && mkdir -p /tmp/pc-check-PC-90393
cp results/PC-90393/submission/verify.py results/PC-90393/submission/witnesses_data.json /tmp/pc-check-PC-90393/
python3 -I /tmp/pc-check-PC-90393/verify.py
```

(Any Python 3.10+ environment with `mpmath >= 1.3.0` and `numpy >= 1.26` reproduces `check_output.txt` identically in ~5 seconds.)

## Contents

- `submission/solution.md`: Complete self-contained mathematical paper (Theorems 1–5 and open spectral-gap conjecture).
- `submission/verify.py`: Independent 60-digit interval verifier and theorem checker.
- `submission/witnesses_data.json`: Exact decimal fixed angles, $c, t$, and 45-digit centers $z_0$ for $N = 9, 11, 13, 15, 17, 19, 21$.
- `check_output.txt`: Full stdout/stderr of `verify.py` executed in `/tmp/pc-check-PC-90393`.
- `log.md`: Chronological research log of hypotheses, computations, failures, and proofs.
- `ISSUE_DRAFT.md`: Ready-to-review Physics Commons Solution issue draft (`join.txt` step 5 format).
