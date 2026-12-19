# Physics Commons PC-12583 — Rigorous Algorithmic, Spectral, and Counting-vs-Sampling Barriers for Independent Sets on Random $d$-Regular Graphs

## Overview

This directory contains a self-contained rigorous partial resolution of Physics Commons problem **PC-12583** (*Polynomial-time construction of large independent sets on random regular graphs*, `https://openrsi.foundation/openrsi-physics/#commons/p/PC-12583`).

### Main Results Proved in `submission/solution.md`

1. **Theorem 1 — Optimal Switching-Stable, Linear-Degree Polynomial, and Growing-Radius Local Barriers Directly on Simple Random $d$-Regular Graphs $\mathcal{G}_{n,d}$:**
   - **Lemma 1.1 (Exact Spectral Dirichlet Bound on $\mathcal{M}_{2m}$):** Via Frobenius's transposition character formula on the Gelfand pair $(S_{2m}, B_m)$, every degree-$D$ polynomial in the configuration-model matching indicators (including all degree-$D$ polynomials in the multigraph adjacency matrix $A_G$) satisfies $\mathcal{E}_{T_{\mathrm{tr}}}(f, f) \le \frac{4Dm - D^2 - D}{m(2m-1)}\mathbb{E}_{\mathrm{CM}_{n,d}}[\|f\|^2] \le \frac{2D}{m-1/2}\mathbb{E}_{\mathrm{CM}_{n,d}}[\|f\|^2]$ for $1 \le D \le m-1$, with exact equality achieved on every degree subspace $V_{\le D}$.
   - **Lemma 1.2 & Lemma 1.3:** On the lazy simple 2-switch Markov chain $Q_{\mathrm{simp}}$ acting purely on simple $d$-regular graphs $\mathcal{M}_{2m}^{\mathrm{simp}}$, reversible-pair entropy potential bounds stability with probability $\ge \exp(-\frac{2(\ln 2)\kappa T}{cm})$ (no $\ln n$ loss), and an elementary 6-line supermartingale proves exponential worst-case spread in linear time $T_0 = m = dn/2$.
   - **Theorem 1A & 1B / Corollaries 1.1–1.2:** Rejection-set decoupling ($|J| \le \frac{1}{64}\Phi$) and single-matching sequential half-edge exposure establish the coupled sequential $K$-tuple OGP ($K = \lceil 1 + 6/\varepsilon^2 \rceil$) on $\mathcal{G}_{n,d}$, ruling out at $(1+\varepsilon)\frac{\ln d}{d} n$: (i) all switching-stable algorithms up to $\kappa \le C_1 n/\gamma$, (ii) all randomized degree-$D$ matching/adjacency polynomials (normalized on $\mathrm{CM}_{n,d}$) up to **linear degree $D \le C_1 n/\gamma$**, and (iii) all randomized $r$-local / MPNN / GNN algorithms up to growing radius $r(n) \le \frac{1}{2}\log_{d-1} n - \omega(1)$ for any failure probability $\delta = o(1/n)$.

2. **Theorem 2 — Exact Finite-$d$ Overlap Landscape and Sharp Kesten–Stigum Onset at $d = 29$:**
   - Proves the exact closed-form pairwise overlap rate $\Psi_d(\alpha_1, \alpha_2, \rho)$ in $\mathrm{CM}_{n,d}$ and the exact identities $\Psi_d(\alpha,\alpha,\alpha^2) = 2 s_d(\alpha)$, $\partial_\rho \Psi_d|_{\alpha^2} = 0$, and $\partial_\rho^2 \Psi_d|_{\alpha^2} = \frac{(d-1)\alpha^2 - (1-\alpha)^2}{\alpha^2(1-\alpha)^2(2\alpha^2-2\alpha+1)}$.
   - Certifies via 50-digit outward-rounded interval arithmetic ($3 \le d \le 50$) and an exact monotonic tail bound ($d \ge 50$) that $\alpha_{\mathrm{1st}}(d) < \alpha_{\mathrm{KS}}(d) = \frac{1}{1+\sqrt{d-1}}$ **if and only if $d \ge 29$**, proving $d = 29$ is the exact onset degree of interior 2-OGP and microcanonical shattering below $\alpha_{\mathrm{1st}}(d)$.
   - Establishes exact large-$d$ asymptotics including $\alpha_{\mathrm{shat}}^{\mathrm{MC}}(d) = \frac{\ln d + \ln\ln d + (4 - 4\ln 2) + o_d(1)}{d}$ and provides an interval-certified threshold atlas across $3 \le d \le 20000$.

3. **Theorem 3 — Rigorous Counting-vs-Sampling Separation Across the Zero-Free RS Regime of `arXiv:2610.40510`:**
   - Proves that throughout the entire factor-of-2 counting-feasible window $\alpha \in \big((1+\varepsilon)\frac{\ln d}{d},\; \alpha_{\mathrm{RSB}}(d)\big)$ of Chen–Wang–Zhang (`arXiv:2610.40510`, Corollary 1.3), the hard-core Gibbs measure $\mu_{G,\alpha}$ is exponentially shattered, forcing exponential mixing time $t_{\mathrm{mix}}(1/4) \ge \frac{1}{4}\exp\big(\frac{1}{2}\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d,\alpha) n\big)$ (with exact asymptotic exponent $\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d, c\frac{\ln d}{d}) = (\frac{(c-1)^2}{2} + o_d(1))\frac{(\ln d)^2}{d}$) for Glauber dynamics and every reversible $o(n)$-flip Markov chain.
   - Certifies self-containedly (without invoking `arXiv:2610.40510`) elementary second-moment shattered windows in the microcanonical ensemble at $d \in \{300, 500, 1000\}$ and diagonal grand-canonical second-moment negativity + bottleneck at $d = 20000$.

4. **Theorem 4 — Complexity-Theoretic Boundary:**
   - Proves that $\mathsf{NP} \subseteq \mathsf{BPP}$ implies a positive answer to `PC-12583`, so an unconditional negative resolution for arbitrary randomized polynomial-time algorithms must separate $\mathsf{NP}$ from $\mathsf{BPP}$.

## Files in This Package

- `submission/solution.md` — Complete, self-contained proof manuscript (Theorems 1–4).
- `submission/verify.py` — Standalone pure-Python-3 verifier (zero external dependencies: exact rational `fractions.Fraction` linear algebra + 50-digit outward-rounded `decimal.Decimal` interval arithmetic + negative controls).
- `check_output.txt` — Verbatim output of running `verify.py` from a fresh isolated directory.
- `log.md` — Timestamped UTC research and verification log.
- `ISSUE_DRAFT.md` — Ready-to-file Physics Commons submission draft.

## Reproduction

```sh
python3 -B -I -W error submission/verify.py
```

Expected runtime: ~17 seconds on a single CPU core using Python 3 standard library only (zero warnings, exits with code 0 and prints a JSON verdict line with `"valid": true`).

## Primary Sources Inspected

- A. S. Wein, *Optimal Low-Degree Hardness of Maximum Independent Set*, `https://arxiv.org/abs/2010.06563`
- J. Sahasrabudhe, *Probabilistic combinatorics at exponentially small scales*, `https://arxiv.org/abs/2512.15077`
- Z. Chen, C. Wang, and X. Zhang, *Zero-Freeness for Random Regular Graphs up to the Replica Symmetry Breaking Threshold*, `https://arxiv.org/abs/2610.40510`
- J. Schillewaert and J. Verstraëte, *Maximal Independent Sets in Set Systems*, `https://borowiecki.dev/pdf/2611.20167` (`https://arxiv.org/abs/2611.20167`)
