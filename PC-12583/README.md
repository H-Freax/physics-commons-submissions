# Physics Commons PC-12583 — Rigorous Algorithmic, Spectral, and Counting-vs-Sampling Barriers for Independent Sets on Random $d$-Regular Graphs

## Overview

This directory contains a self-contained rigorous partial resolution of Physics Commons problem **PC-12583** (*Polynomial-time construction of large independent sets on random regular graphs*, `https://openrsi.foundation/openrsi-physics/#commons/p/PC-12583`).

### Main Results Proved in `submission/solution.md`

1. **Theorem 1 — Optimal Switching-Stable, Linear-Degree Polynomial, and Growing-Radius Local Barriers Directly on Simple Random $d$-Regular Graphs $\mathcal{G}_{n,d}$:**
   - **Lemma 1.1 (Exact Spectral Dirichlet Bound on $\mathcal{M}_{2m}$):** Via Frobenius's transposition character formula on the Gelfand pair $(S_{2m}, B_m)$, every degree-$D$ polynomial in the configuration-model matching indicators (including all degree-$D$ polynomials in the multigraph adjacency matrix $A_G$) satisfies $\mathcal{E}_{T_{\mathrm{tr}}}(f, f) \le \frac{4Dm - D^2 - D}{m(2m-1)}\mathbb{E}_{\mathrm{CM}_{n,d}}[\|f\|^2] \le \frac{2D}{m-1/2}\mathbb{E}_{\mathrm{CM}_{n,d}}[\|f\|^2]$ for $1 \le D \le m-1$, with exact equality achieved on every degree subspace $V_{\le D}$.
   - **Lemma 1.2 & Lemma 1.3:** On the lazy simple 2-switch Markov chain $Q_{\mathrm{simp}}$ acting purely on simple $d$-regular graphs $\mathcal{M}_{2m}^{\mathrm{simp}}$, reversible-pair entropy potential bounds stability with probability $\ge \exp(-\frac{2(\ln 2)\kappa T}{cm})$, and an elementary 6-line supermartingale proves exponential worst-case spread in linear time $T_0 = m = dn/2$.
   - **Theorem 1A & 1B / Corollaries 1.1–1.2:** Rejection-set decoupling ($|J| \le \frac{1}{64}\Phi$) and an exact **predictable survival supermartingale** $Z_i = (\prod_{j=1}^i Y_j)\exp(\frac{1}{2m}\sum_{j=1}^i I_j D_j)$ in Step 3 of single-matching half-edge exposure establish the coupled sequential $K$-tuple OGP ($K = \lceil 1 + 6/\varepsilon^2 \rceil$) on $\mathcal{G}_{n,d}$, ruling out at $(1+\varepsilon)\frac{\ln d}{d} n$: (i) all switching-stable algorithms up to $\kappa \le C_1 n/\gamma$, (ii) all randomized degree-$D$ matching/adjacency polynomials (normalized on $\mathrm{CM}_{n,d}$) in the simple-regular, configuration-model-normalized regime $D \le C_1 n/\gamma$ and $\delta \le n^{-2}\exp(-C_2 \gamma D)$ (explicitly accounting for Huang & Sellke `arXiv:2501.06427v2`, Corollary 3.16, who already proved $o(1)$ strong low-degree hardness for degree-$o(n)$ polynomials with bounded second moment per vertex on sparse Erdős–Rényi $G(n, d/n)$), and (iii) all randomized $r$-local / MPNN / GNN algorithms up to growing radius $r(n) \le \frac{1}{2}\log_{d-1} n - \omega(1)$ for any failure probability $\delta = o(1/n)$.

2. **Theorem 2 — Pairwise Overlap Landscape, $d = 29$ Annealed Kesten–Stigum Onset, and Uniform Global Large-$d$ Annealed Asymptotics:**
   - Explicitly crediting Gerencsér & Harangi (`arXiv:2510.12600v2`, Eq. (8), Sec. 4, and Claim 8.1) for the equal-density overlap identities and the $d \ge 29$ first-moment/KS crossing (which already imply the annealed exclusion just below $\alpha_{\mathrm{1st}}(d)$), we supply the full unequal-density rate $\Psi_d(\alpha_1, \alpha_2, \rho)$, 50-digit outward-rounded interval certificates (with exact-squaring-bracketed `IV.sqrt`) for $3 \le d \le 50$ plus an elementary tail proof for all $d \ge 50$, and explicit scope certification at $d = 29$ showing the maximal-IS first-moment exponent is $\le -9.818 \times 10^{-4} < -5 \times 10^{-4}$ on $[0.1588, 0.16]$ with $s_{29} < 0$ above $0.16$ (so the $d = 29$ annealed witness exceeds $\alpha^*(29)$).
   - **Lemma 2.1 & Proposition 2.1:** Prove uniform global overlap lower bounds across all $b \in (0, \alpha)$ and **uniformly over all smaller densities** (splitting $A = d\alpha \in (0, \frac{3}{4}\ln d]$, including all $\alpha = o(\ln d/d)$, and $[\frac{3}{4}\ln d, \ln d + \ln\ln d + c]$), establishing nonnegativity $\inf_{\rho \in (\alpha^2,\alpha)}[\Psi_d(\alpha,\alpha,\rho) - s_d(\alpha)] \ge 0$, proving the exact unique (first) sign change of the diagonal grand-canonical maximum $D_d(\alpha)$ via $D_d'(\alpha) = 2(x^*(\alpha) - \alpha)\lambda'(\alpha)/\lambda(\alpha)$, and proving **uniform positivity** $\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d, c\frac{\ln d}{d}) \ge \frac{\varepsilon^2}{4}\frac{(\ln d)^2}{d} > 0$ for all $c \in [1+\varepsilon, 2]$ and $d \ge d_0(\varepsilon)$.

3. **Theorem 3 — Rigorous Counting-vs-Sampling Separation Across the Zero-Free RS Regime of `arXiv:2610.40510` and Finite-$d$ Rate Certificates:**
   - **Theorem 3A:** Using Proposition 2.1's uniform positivity across $c \in [1+\varepsilon, 2]$, proves that throughout Chen–Wang–Zhang's zero-free RS counting window $\alpha \in \big((1+\varepsilon)\frac{\ln d}{d},\; \alpha_{\mathrm{RSB}}(d)\big)$ (`arXiv:2610.40510`, Corollary 1.3), the hard-core Gibbs measure $\mu_{G,\alpha}$ is exponentially shattered with uniform exponent $\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d, \alpha) \ge \frac{\varepsilon^2}{4}\frac{(\ln d)^2}{d}$, forcing exponential mixing time $t_{\mathrm{mix}}(1/4) \ge \frac{1}{4}\exp\big(\frac{1}{2}\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d,\alpha) n\big)$ for Glauber dynamics and every reversible $o(n)$-flip Markov chain.
   - **Theorem 3B:** Certifies self-contained finite-$d$ annealed rate inequalities at $d \in \{300, 500, 1000\}$ (strict local concavity $\partial_\rho^2 \Psi_d \le -c_{\mathrm{loc}} < 0$ on $I_{\mathrm{loc}} = [\alpha^2 - \delta_{\mathrm{loc}}, \alpha^2 + \delta_{\mathrm{loc}}]$, uniform exterior negative excess outside $I_{\mathrm{loc}}$, implying $\mathbb{E}_{\mathrm{CM}_{n,d}}[N(\alpha)^2]/\mathbb{E}_{\mathrm{CM}_{n,d}}[N(\alpha)]^2 = O_d(1)$, plus negative microcanonical barrier), together with grand-canonical planted-shell bottleneck rates for $d \in \{50, 100, 500, 1000, 20000\}$ and diagonal ($I_1 = I_2$) grand-canonical second-moment rate negativity at $d = 20000$ (strictly limited to these proved rate inequalities).

4. **Theorem 4 — Complexity-Theoretic Boundary:**
   - Proves that $\mathsf{NP} \subseteq \mathsf{BPP}$ implies a positive answer to `PC-12583`, so an unconditional negative resolution for arbitrary randomized polynomial-time algorithms must separate $\mathsf{NP}$ from $\mathsf{BPP}$.

## Files in This Package

- `submission/solution.md` — Complete, self-contained proof manuscript (Theorems 1–4).
- `submission/verify.py` — Standalone pure-Python-3 verifier (zero external dependencies: exact rational `fractions.Fraction` linear algebra + 50-digit outward-rounded `decimal.Decimal` interval arithmetic + 60-digit Proposition 2.1 checks + exact $M_8$ predictable survival supermartingale check + negative controls).
- `check_output.txt` & `submission/check_output.txt` — Verbatim output of running `verify.py` from a fresh isolated directory.
- `log.md` — Timestamped UTC research and revision log.
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md` — Updated issue metadata and referee response.

## Reproduction

```sh
python3 -u -B -I -W error submission/verify.py
```

Expected runtime: ~21.5 seconds on a single CPU core using Python 3 standard library only (zero warnings, exits with code 0 and prints a JSON verdict line with `"valid": true`).

## Primary Sources Inspected

- A. S. Wein, *Optimal Low-Degree Hardness of Maximum Independent Set*, `https://arxiv.org/abs/2010.06563`
- B. Huang and M. Sellke, *Strong Low Degree Hardness for Stable Optimization Problems* (`v2`, 2025), `https://arxiv.org/abs/2501.06427v2` (Corollary 3.16)
- B. Gerencsér and V. Harangi, *Independent sets of random regular graphs via the second moment method* (`v2`, 2025), `https://arxiv.org/abs/2510.12600v2` (Eq. (8), Section 4, and Claim 8.1)
- J. Sahasrabudhe, *Probabilistic combinatorics at exponentially small scales*, `https://arxiv.org/abs/2512.15077`
- Z. Chen, C. Wang, and X. Zhang, *Zero-Freeness for Random Regular Graphs up to the Replica Symmetry Breaking Threshold*, `https://arxiv.org/abs/2610.40510`
- J. Schillewaert and J. Verstraëte, *Maximal Independent Sets in Set Systems*, `https://borowiecki.dev/pdf/2611.20167` (`https://arxiv.org/abs/2611.20167`)
