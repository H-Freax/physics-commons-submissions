# PC-5544: Exact White-Noise Thresholds for Balanced Binary Bell Correlations

## Result Summary

We establish three rigorous, machine-verified advances on Physics Commons problem **PC-5544** (https://openrsi.foundation/openrsi-physics/#commons/p/PC-5544):

1. **Universal finite-$d$ lower bound & exact two-qubit threshold (Theorem 1):** For every even $d \ge 2$ and every bipartite state $\rho$ on $\mathbb{C}^d \otimes \mathbb{C}^d$,
   $$p_{\mathrm{corr}}(d) \ge \frac{1}{K_G(d^2 - 1)},$$
   halving the Grothendieck order from $2d^2$ to $d^2 - 1$ compared to Acín–Gisin–Toner (2006, Theorem 4) and establishing the exact two-qubit identity $p_{\mathrm{corr}}(2) = 1/K_G(3)$ for *all* two-qubit states (tightening Acín–Gisin–Toner 2006, Corollary 2 from $1/K_G(8) \approx 0.6009$ to $1/K_G(3) \ge 1/1.4546 \approx 0.68747$).

2. **Certified Grassmannian Davie–Reeds upper bound for $d = 6$ (Theorem 2):** Using the balanced Grassmannian $\mathcal{B}_6 = U(6)/(U(3)\times U(3))$ with $|\Phi_6^+\rangle$, Duistermaat–Heckman localization, a quadratic-error convex-radial simplex bound, and outward-rounded `mpmath.iv` interval arithmetic over an exact integer cone bisection tree ($5{,}300$ leaves, $762$ unique vertices, `iv.dps = 110`), we certify:
   $$p_{\mathrm{corr}}(6) \le \frac{1295}{1997} = 0.648472709\ldots \qquad \left(\frac{1}{p_{\mathrm{corr}}(6)} \ge \frac{1997}{1295} = 1.542084942\ldots\right),$$
   strictly improving the best published certified upper bound $1/K_G(5) \le 1/1.498904 \approx 0.667154$ (Acín–Gisin–Toner 2006 + Márton et al., Nov 2026, `arXiv:2611.22893`) by **$-0.018681$** and breaking the logarithmic Clifford barrier for balanced binary correlations. (We also certify $p_{\mathrm{corr}}(4) \le 1068/1595 \approx 0.669592$ directly on $\mathcal{B}_4$.)

3. **New certified world-record lower bound on $K_G(4)$ (Theorem 3):** From an explicit $H_4$-symmetric $60 \times 720$ integer Bell matrix $M_{60\times 720}$ built on the regular $600$-cell (vertices $\times$ [vertices $\cup$ $120$-cell vertices $\cup$ edge midpoints], specified by $16$ nonnegative integer orbit weights), machine-verified $24$-cell symmetry reduction ($341.3\times$ exact orbit reduction) + exact `int16_t` branch-and-bound certifies $L(M_{60\times 720}) = 1{,}596{,}464$ and $50$-digit outward-rounded `mpmath.iv` certifies:
   $$K_G(4) \ge \frac{Q_4(M_{60\times 720})}{1{,}596{,}464} > \mathbf{1.4861887987},$$
   strictly improving the published certified record $K_G(4) \ge 1.486092$ of Márton et al. (Nov 2026, `arXiv:2611.22893`, $M_{72\times 360}$, $2\text{ h }20\text{ m}$ on 64 cores) in $\sim 11\text{ s}$ of C++ branch-and-bound on 16 cores.

## Files

- `submission/solution.md` — Complete mathematical proofs, derivations, and tables.
- `submission/verify.py` — Independent zero-trust verifier (compiles `ibb_exact.cpp` fresh, verifies Theorem 1, replays and certifies the exact `d=4` and `d=6` cone bisection trees in outward-rounded `mpmath.iv`, certifies $M_{60\times 720}$ and $K_G(4)$, and checks the large-$d$ limit).
- `submission/ibb_exact.cpp` — Portable C++17 OpenMP exact symmetry-verified `int16_t` branch-and-bound solver (AVX-512 fast path with portable fallback).
- `submission/grassmann_bisection_cert.json` — Exact integer cone bisection trees for $d = 4$ ($55$ leaves, $42$ vertices) and $d = 6$ ($5{,}300$ leaves, $762$ vertices).
- `check_output.txt` — Full stdout and JSON verdict from a fresh-copy run of `verify.py`.
- `log.md` — Chronological research and computation log.
- `ISSUE_DRAFT.md` — Draft GitHub solution issue following `.github/ISSUE_TEMPLATE/submit-solution.yml` (pending owner review before any public posting).

## Reproduction

Requirements: `python3` with `numpy` and `mpmath`, and `g++` with OpenMP support (`-fopenmp`).

```sh
cd submission
python3 verify.py
```

Total runtime on a 16-thread x86_64 Linux machine: ~36 seconds.

## Sources Used

- Acín, Gisin, Toner, *Phys. Rev. A* 73, 062105 (2006), https://arxiv.org/abs/quant-ph/0606138
- Heilman, Jones, Malavolta (2026), https://arxiv.org/abs/2610.10477
- Bo Peng (2026), https://arxiv.org/abs/2610.24417 (also https://borowiecki.dev/abs/2610.24417)
- Márton, Bene, Diviánszky, Vértesi (2026), https://arxiv.org/abs/2611.22893
- Designolle, Vértesi, Pokutta, *Phys. Rev. A* 113, 022401 (2026), https://arxiv.org/abs/2409.03739
- Bene, Vértesi (2026), https://arxiv.org/abs/2609.35399
- Hirsch, Quintino, Vértesi, Navascués, Brunner, *Quantum* 1, 3 (2017), https://arxiv.org/abs/1609.06114
