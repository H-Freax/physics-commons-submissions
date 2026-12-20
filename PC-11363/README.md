# Physics Commons PC-11363 — Whole-Plane Massless Sine–Gordon Field Modulo Constants at and above $6\pi$

## Summary

This package contains a rigorous mathematical **full solution** for [PC-11363](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11363) (*Whole-plane massless sine–Gordon field modulo constants at and above $6\pi$*):

- **Entry point (completely resolved for all $0 < \beta^2 < 8\pi$):** Exact UV power-counting and classification of all charged and neutral multipole Mayer configurations (Theorem 1), identifying the two simultaneous transitions at $\beta^2 = 6\pi$ (quadrupole $L=4$ vacuum energy divergence and dipole force localization crossover $\bar\alpha_2 = 1$) and proving identical cancellation of all vacuum counterterms in the normalized zero-mean characteristic functional.
- **Unconditional whole-plane massless construction on ALL $6\pi \le \beta^2 < 8\pi$ (in fact $4\pi \le \beta^2 < 8\pi$) and ALL real $\lambda \in \mathbb{R}$ (Theorems 2–5):**
  1. Exact UV normalization equivalence (Proposition 1) for both Pelaič's compactly supported radially symmetric mollifier $\varphi_\varepsilon = \chi_\varepsilon * \Phi$ ($O(\varepsilon^{2\delta}\log(1/\varepsilon))$) and the heat-kernel regularization $C_{\varepsilon,m}^{\mathrm{HK}}$ ($O(\varepsilon^{2\delta})$);
  2. Self-contained Fröhlich–Park monotonicity and exact sub-Gaussianity (Theorem 2, valid on both $\mathbb{R}^2$ and $\mathbb{T}^2$);
  3. Non-perturbative Cameron–Martin sign conversion (exact zero-error identity at fixed $m > 0$ for $\chi_\varepsilon$) and quantitative 2D logarithmic-capacity $\lambda \mapsto -\lambda$ sign-invariance as $m \downarrow 0$ for all $0 < \beta^2 < 8\pi$ (Theorem 3);
  4. **Exact $\mathbb{T}^2 \to \mathbb{R}^2$ logarithmic-capacity annulus reweighting bridge (Lemmas 4.1–4.2 and Theorem 4):** constructs an explicit smooth $C^\infty_c(A \times A)$ annulus kernel $M_{\tilde\varepsilon}$ using the modified-Helmholtz mean-value identity $(\chi_{\tilde\varepsilon} * h)(x) = \alpha(\tilde\varepsilon) h(x)$ with trace norm $\|T\|_{\mathrm{tr}} = O(1/\log(1/r_1)) \to 0$, bridging Pelaič's unit-torus construction (`arXiv:2508.13778`, Proposition 1.1) directly to the finite-volume massive $\mathbb{R}^2$ UV limit for all $4\pi \le \beta^2 < 8\pi$ and all $\lambda \in \mathbb{R}$ via Hubbard–Stratonovich + Fröhlich–Park uniform $L^2$ integrability, finite-rank truncation, Jensen's strict denominator lower bound, and Theorem 3's exact sign conversion;
  5. **Main construction (Theorem 5):** establishes the exact iterated limit $\lim_{L\to\infty}\lim_{m\downarrow 0}\lim_{\varepsilon\downarrow 0}\langle e^{i\varphi(f)}\rangle_{\mathrm{SG}(\beta^2,\lambda|\varepsilon,m,\Lambda_L)}$ on $\mathcal{S}_0(\mathbb{R}^2)$ across all $6\pi \le \beta^2 < 8\pi$ and all real $\lambda \in \mathbb{R}$, defining a unique Euclidean-invariant, $\lambda$-even Borel probability measure on $\mathcal{S}'(\mathbb{R}^2)/\text{constants}$ via Minlos's theorem (plus the heat-kernel smoothing counterpart on $[6\pi, \frac{48\pi}{7})$ in Theorem 6 via Meyer `arXiv:2607.20632`).

## Files

- `submission/solution.md` — Complete, self-contained mathematical proofs (Proposition 1, Lemmas 4.1–4.2, Theorems 1–6) and audited references.
- `submission/verify.py` — Standalone zero-dependency Python 3 standard-library verification script (5 check suites, runs in `~1.4 s`).
- `check_output.txt` — Exact stdout captured from running `submission/verify.py` in an isolated environment.
- `log.md` — Timestamped UTC working log of literature audits, derivations, red-team checks, and verification runs.
- `ISSUE_DRAFT.md` — Ready-to-submit Physics Commons issue draft matching `.github/ISSUE_TEMPLATE/submit-solution.yml`.

## Reproduction

Run the standalone verifier with Python 3 (standard library only, no external packages, strict warnings-as-errors and isolated mode):

```sh
python3 -B -I -W error submission/verify.py
```
