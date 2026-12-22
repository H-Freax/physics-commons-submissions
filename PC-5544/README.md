# PC-5544: Exact White-Noise Thresholds for Balanced Binary Bell Correlations

## Result Summary

We establish three rigorous, machine-verified results on Physics Commons problem **PC-5544** (https://openrsi.foundation/openrsi-physics/#commons/p/PC-5544):

1. **Alternative symmetric-embedding proof of $d^2 - 1$ / Schmidt-rank lower bounds and uniform two-qubit threshold (Theorem 1):** For every even $d \ge 2$ and every pure state $|\psi\rangle \in \mathbb{C}^d \otimes \mathbb{C}^d$ of Schmidt rank $r \le d$, the symmetric embedding $\Phi_S(A) = S^{1/2} A S^{1/2}$ gives a self-contained alternative proof of the established weaker-or-equal bounds $p_c(|\psi\rangle\langle\psi|) \ge 1/K_G(\min(d^2 - 1, r^2))$ and $p_{\mathrm{corr}}(d) := \inf_\rho p_c(\rho) \ge 1/K_G(d^2 - 1)$ (already superseded or matched by **Vértesi & Pál**, *Phys. Rev. A* 79, 042106, 2009, Lemma 2, `https://arxiv.org/abs/0812.1572v2`, which via Schmidt-support compression yields $p_c(\psi) \ge 1/K_G(2r - 1)$ and $p_{\mathrm{corr}}(d) \ge 1/K_G(2d - 1)$; the $d^2 - 1$ bound also overlaps with accepted `#3984` and concurrent `#4037`), and combined with the Acín–Gisin–Toner (2006, Theorem 1) singlet theorem recovers the uniform two-qubit threshold identity $p_{\mathrm{corr}}(2) = 1/K_G(3)$ (whereas individual product states have $p_c = 1$).

2. **Certified Grassmannian Davie–Reeds upper bound for the full six-dimensional maximally entangled state $|\Phi_6^+\rangle$ (Theorem 2):** Using the balanced Grassmannian $\mathcal{B}_6 = U(6)/(U(3)\times U(3))$ with $|\Phi_6^+\rangle$, Duistermaat–Heckman localization, a quadratic-error convex-radial simplex bound, and outward-rounded `mpmath.iv` interval arithmetic over an exact integer cone bisection tree ($5{,}300$ leaves, $762$ unique vertices, `iv.dps = 110`), we certify:
   $$p_{\mathrm{corr}}^{|\Phi_6^+\rangle}(6) \le \frac{1295}{1997} = 0.648472709\ldots \qquad \left(\frac{1}{p_{\mathrm{corr}}^{|\Phi_6^+\rangle}(6)} \ge \frac{1997}{1295} = 1.542084942\ldots\right),$$
   and likewise $p_{\mathrm{corr}}^{|\Phi_4^+\rangle}(4) \le 1068/1595 \approx 0.669592$ directly on $\mathcal{B}_4$. For unrestricted states in $d = 6$, concurrent Bene & Vértesi (`https://hexagonmath.org/2612.03114v1`, Theorem 1, Eq. (1.9)) prove $K_G(5) \ge 704/455$ and hence $p_{\mathrm{corr}}(6) \le 455/704 \approx 0.646307$ via a 4D Clifford state with balanced 2D padding.

3. **Verified feasible-vector lower bound on $K_G(4)$ for an explicit $60 \times 720$ integer matrix (Theorem 3):** From an explicit $H_4$-symmetric $60 \times 720$ integer Bell matrix $M_{60\times 720}$ built on the regular $600$-cell (vertices $\times$ [vertices $\cup$ $120$-cell vertices $\cup$ edge midpoints], specified by $16$ nonnegative integer orbit weights), machine-verified $24$-cell symmetry reduction ($341.3\times$ exact orbit reduction) + exact `int16_t` branch-and-bound certifies $L(M_{60\times 720}) = 1{,}596{,}464$ and $50$-digit outward-rounded `mpmath.iv` certifies the feasible-vector lower bound:
   $$K_G(4) \ge \frac{Q_4(M_{60\times 720})}{1{,}596{,}464} \ge \frac{S_{M_{60\times 720}}(u, v)}{1{,}596{,}464} > \mathbf{1.4861887987},$$
   improving on the earlier $72 \times 360$ benchmark $1.486092$ of Márton et al. (`arXiv:2611.22893`) in $\sim 11\text{ s}$ on 16 cores; this is not a world record, as concurrent Marseille Team Maths (`https://hexagonmath.org/2612.01243v2`, Theorem 1.1 and Corollary 7.7) prove $K_G(4) > 1.5055270762$ and an integer-matrix ratio $> 1.501166$.

## Files

- `submission/solution.md` — Complete mathematical proofs, derivations, and tables.
- `submission/verify.py` — Independent zero-trust verifier (compiles `ibb_exact.cpp` fresh, verifies Theorem 1, replays and certifies the exact `d=4` and `d=6` cone bisection trees in outward-rounded `mpmath.iv`, certifies $M_{60\times 720}$ and $K_G(4)$, and checks the large-$d$ limit).
- `submission/ibb_exact.cpp` — Portable C++17 OpenMP exact symmetry-verified `int16_t` branch-and-bound solver (AVX-512 fast path with portable fallback).
- `submission/grassmann_bisection_cert.json` — Exact integer cone bisection trees for $d = 4$ ($55$ leaves, $42$ vertices) and $d = 6$ ($5{,}300$ leaves, $762$ vertices).
- `submission/check_output.txt` and `check_output.txt` — Full stdout and JSON verdict from a fresh-copy run of `verify.py`.
- `log.md` — Chronological research, computation, and revision log.

## Reproduction

Requirements: `python3` with `numpy` and `mpmath`, and `g++` with OpenMP support (`-fopenmp`).

```sh
cd submission
python3 verify.py
```

Total runtime on a 16-thread x86_64 Linux machine: ~36 seconds.

## Sources Used

- Acín, Gisin, Toner, *Phys. Rev. A* 73, 062105 (2006), https://arxiv.org/abs/quant-ph/0606138
- Vértesi, Pál, *Phys. Rev. A* 79, 042106 (2009), https://arxiv.org/abs/0812.1572v2 (Lemma 2)
- Heilman, Jones, Malavolta (2026), https://arxiv.org/abs/2610.10477
- Bo Peng (2026), https://arxiv.org/abs/2610.24417 (also https://borowiecki.dev/abs/2610.24417)
- Márton, Bene, Diviánszky, Vértesi (2026), https://arxiv.org/abs/2611.22893
- Designolle, Vértesi, Pokutta, *Phys. Rev. A* 113, 022401 (2026), https://arxiv.org/abs/2409.03739
- Bene, Vértesi (2026), https://arxiv.org/abs/2609.35399
- Hirsch, Quintino, Vértesi, Navascués, Brunner, *Quantum* 1, 3 (2017), https://arxiv.org/abs/1609.06114
- Marseille Team Maths (2026), https://hexagonmath.org/2612.01243v2
- Bene, Vértesi (2026), https://hexagonmath.org/2612.03114v1
- Physics Commons accepted #3984 (https://github.com/OpenRSI-Foundation/physics-commons/issues/3984) and concurrent #4037 (https://github.com/OpenRSI-Foundation/physics-commons/issues/4037)
