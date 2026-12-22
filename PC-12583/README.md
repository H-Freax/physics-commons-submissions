# Physics Commons PC-12583 — Rigorous Algorithmic, Spectral, and Counting-vs-Sampling Barriers for Independent Sets on Random $d$-Regular Graphs

## Overview

This directory contains a self-contained rigorous partial resolution of Physics Commons problem **PC-12583** (*Polynomial-time construction of large independent sets on random regular graphs*, `https://openrsi.foundation/openrsi-physics/#commons/p/PC-12583`).

### Main Results Proved in `submission/solution.md`

1. **Theorem 1 — Optimal Switching-Stable, Linear-Degree Polynomial, and Growing-Radius Local Barriers Directly on Simple Random $d$-Regular Graphs $\mathcal{G}_{n,d}$:**
   - **Lemma 1.1 (Exact Spectral Dirichlet Bound on $\mathcal{M}_{2m}$):** Via Frobenius's transposition character formula on the Gelfand pair $(S_{2m}, B_m)$, every degree-$D$ polynomial in the configuration-model matching indicators (including all degree-$D$ polynomials in the multigraph adjacency matrix $A_G$) satisfies $\mathcal{E}_{T_{\mathrm{tr}}}(f, f) \le \frac{4Dm - D^2 - D}{m(2m-1)}\mathbb{E}_{\mathrm{CM}_{n,d}}[\|f\|^2] \le \frac{2D}{m-1/2}\mathbb{E}_{\mathrm{CM}_{n,d}}[\|f\|^2]$ for $1 \le D \le m-1$, with exact equality achieved on every degree subspace $V_{\le D}$.
   - **Lemma 1.2 & Lemma 1.3:** On the lazy simple 2-switch Markov chain $Q_{\mathrm{simp}}$ acting purely on simple $d$-regular graphs $\mathcal{M}_{2m}^{\mathrm{simp}}$, reversible-pair entropy potential bounds stability with probability $\ge \exp(-\frac{2(\ln 2)\kappa T}{cm})$ (no $\ln n$ loss), and an elementary 6-line supermartingale proves exponential worst-case spread in linear time $T_0 = m = dn/2$.
   - **Theorem 1A & 1B / Corollaries 1.1–1.2:** Rejection-set decoupling ($|J| \le \frac{1}{64}\Phi$) and single-matching sequential half-edge exposure establish the coupled sequential $K$-tuple OGP ($K = \lceil 1 + 6/\varepsilon^2 \rceil$) on $\mathcal{G}_{n,d}$, ruling out at $(1+\varepsilon)\frac{\ln d}{d} n$: (i) all switching-stable algorithms up to $\kappa \le C_1 n/\gamma$, (ii) all randomized degree-$D$ matching/adjacency polynomials (normalized on $\mathrm{CM}_{n,d}$) up to **linear degree $D \le C_1 n/\gamma$**, and (iii) all randomized $r$-local / MPNN / GNN algorithms up to growing radius $r(n) \le \frac{1}{2}\log_{d-1} n - \omega(1)$ for any failure probability $\delta = o(1/n)$.

2. **Theorem 2 — Exact Finite-$d$ Overlap Landscape, Sharp Kesten–Stigum Annealed Onset at $d = 29$, and Global Large-$d$ Annealed Asymptotics:**
   - Proves the exact closed-form pairwise overlap rate $\Psi_d(\alpha_1, \alpha_2, \rho)$ in $\mathrm{CM}_{n,d}$ and the exact identities $\Psi_d(\alpha,\alpha,\alpha^2) = 2 s_d(\alpha)$, $\partial_\rho \Psi_d|_{\alpha^2} = 0$, and $\partial_\rho^2 \Psi_d|_{\alpha^2} = \frac{(d-1)\alpha^2 - (1-\alpha)^2}{\alpha^2(1-\alpha)^2(2\alpha^2-2\alpha+1)}$.
   - Certifies via 50-digit outward-rounded interval arithmetic (with exact-squaring-bracketed `IV.sqrt`) for $3 \le d \le 50$ and an exact monotonic tail bound for $d \ge 50$ that $\alpha_{\mathrm{1st}}(d) < \alpha_{\mathrm{KS}}(d) = \frac{1}{1+\sqrt{d-1}}$ **if and only if $d \ge 29$**, proving $d = 29$ is the exact onset degree of Kesten–Stigum local concavity at $\rho = \alpha^2$ up to $\alpha_{\mathrm{1st}}(d)$ and yielding an **annealed interior overlap-exclusion criterion** below $\alpha_{\mathrm{1st}}(d)$ for all $d \ge 29$ (strictly annealed, not quenched shattering at $d = 29$: the maximal-IS first-moment exponent is $\le -9.818 \times 10^{-4} < -5 \times 10^{-4}$ on $[0.1588, 0.16]$ with $s_{29} < 0$ above $0.16$, so the $d = 29$ witness $\alpha \approx 0.158885$ exceeds $\alpha^*(29)$).
   - Proves Lemma 2.1 (uniform global overlap lower bound across all $b \in (0, \alpha)$) and Proposition 2.1 (exact large-$d$ annealed threshold asymptotics with matching global overlap lower and upper bounds, including $\alpha_{\mathrm{shat}}^{\mathrm{MC,ann}}(d) = \frac{\ln d + \ln\ln d + (4 - 4\ln 2) + o_d(1)}{d}$).

3. **Theorem 3 — Rigorous Counting-vs-Sampling Separation Across the Zero-Free RS Regime of `arXiv:2610.40510` and Finite-$d$ Rate Certificates:**
   - **Theorem 3A:** Proves that throughout the entire factor-of-2 counting-feasible window $\alpha \in \big((1+\varepsilon)\frac{\ln d}{d},\; \alpha_{\mathrm{RSB}}(d)\big)$ of Chen–Wang–Zhang (`arXiv:2610.40510`, Corollary 1.3), the hard-core Gibbs measure $\mu_{G,\alpha}$ is exponentially shattered, forcing exponential mixing time $t_{\mathrm{mix}}(1/4) \ge \frac{1}{4}\exp\big(\frac{1}{2}\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d,\alpha) n\big)$ (with exact asymptotic exponent $\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d, c\frac{\ln d}{d}) = (\frac{(c-1)^2}{2} + o_d(1))\frac{(\ln d)^2}{d}$) for Glauber dynamics and every reversible $o(n)$-flip Markov chain.
   - **Theorem 3B:** Certifies self-contained finite-$d$ annealed rate inequalities at $d \in \{300, 500, 1000\}$ (strict local concavity $\partial_\rho^2 \Psi_d \le -c_{\mathrm{loc}} < 0$ on an explicit certified neighborhood $I_{\mathrm{loc}} = [\alpha^2 - \delta_{\mathrm{loc}}, \alpha^2 + \delta_{\mathrm{loc}}]$, uniform exterior negative excess outside $I_{\mathrm{loc}}$, implying $\mathbb{E}_{\mathrm{CM}_{n,d}}[N(\alpha)^2]/\mathbb{E}_{\mathrm{CM}_{n,d}}[N(\alpha)]^2 = O_d(1)$, plus negative microcanonical barrier), together with grand-canonical planted-shell bottleneck rates for $d \in \{50, 100, 500, 1000, 20000\}$ and diagonal ($I_1 = I_2$) grand-canonical second-moment rate negativity at $d = 20000$ (strictly limited to these proved rate inequalities).

4. **Theorem 4 — Complexity-Theoretic Boundary:**
   - Proves that $\mathsf{NP} \subseteq \mathsf{BPP}$ implies a positive answer to `PC-12583`, so an unconditional negative resolution for arbitrary randomized polynomial-time algorithms must separate $\mathsf{NP}$ from $\mathsf{BPP}$.

## Files in This Package

- `submission/solution.md` — Complete, self-contained proof manuscript (Theorems 1–4).
- `submission/verify.py` — Standalone pure-Python-3 verifier (zero external dependencies: exact rational `fractions.Fraction` linear algebra + 50-digit outward-rounded `decimal.Decimal` interval arithmetic with exact-squaring-bracketed `IV.sqrt` + negative controls).
- `check_output.txt` & `submission/check_output.txt` — Verbatim output of running `verify.py` from a fresh isolated directory.
- `log.md` — Timestamped UTC research and revision log.
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md` — Revision 1 issue metadata and referee response.

## Reproduction

```sh
python3 -u -B -I -W error submission/verify.py
```

Expected runtime: ~16 seconds on a single CPU core using Python 3 standard library only (zero warnings, exits with code 0 and prints a JSON verdict line with `"valid": true`).

## Primary Sources Inspected

- A. S. Wein, *Optimal Low-Degree Hardness of Maximum Independent Set*, `https://arxiv.org/abs/2010.06563`
- J. Sahasrabudhe, *Probabilistic combinatorics at exponentially small scales*, `https://arxiv.org/abs/2512.15077`
- Z. Chen, C. Wang, and X. Zhang, *Zero-Freeness for Random Regular Graphs up to the Replica Symmetry Breaking Threshold*, `https://arxiv.org/abs/2610.40510`
- J. Schillewaert and J. Verstraëte, *Maximal Independent Sets in Set Systems*, `https://borowiecki.dev/pdf/2611.20167` (`https://arxiv.org/abs/2611.20167`)
