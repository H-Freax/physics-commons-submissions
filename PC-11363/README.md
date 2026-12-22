# Physics Commons PC-11363 — Whole-Plane Massless Sine–Gordon Field Modulo Constants at and above $6\pi$ (Revision 1)

## Summary

This package contains a rigorous mathematical **full solution** for [PC-11363](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11363) (*Whole-plane massless sine–Gordon field modulo constants at and above $6\pi$*):

- **Entry point (completely resolved for all $0 < \beta^2 < 8\pi$, Theorem 1):** Formulated via the processed admissible multipole indices $\mathfrak{a} \in \mathfrak{A}_{\mathrm{adm}}^{<\ell^*}$ (pairing $\mathcal{P}$, minimal raising $\mathcal{R}$, lowering $\mathcal{L}$) and the subcluster induction in the Steiner-tree kernel spaces $\mathcal{K}_t^{\mathfrak{a}}$ of Meyer (`arXiv:2607.20632`, §3.3.5–3.3.7, Proposition 3.24, Corollary 3.25). Every charged index of order $L \ge 2$ and every processed multi-cluster or localized neutral index is strictly UV-irrelevant; the only indices of order $L \ge 2$ in $\mathfrak{A}_{\mathrm{ren}}$ are empty-configuration neutral vacuum indices ($m(\mathfrak{a}) = 0$, $L = 2k$) producing pure field-independent additive vacuum constants with superficial divergence degrees $O_\rho(\lambda^{2k}\log(1/\varepsilon))$ at $\beta^2_{2k} = 8\pi(1-\frac{1}{2k})$ and $O_\rho(\lambda^{2k}\varepsilon^{-2(1-2k\delta)})$ above $\beta^2_{2k}$ (in particular order-4 at $\beta^2 = 6\pi$, simultaneous with the dipole force crossover $\bar\alpha_2 = 1$). All vacuum counterterms cancel identically in the normalized zero-mean characteristic functional.
- **Unconditional whole-plane massless construction on ALL $6\pi \le \beta^2 < 8\pi$ and ALL real $\lambda \in \mathbb{R}$ for BOTH major regularization classes (Theorems 2–6 and Lemma 6.1):**
  1. Exact UV normalization equivalence (Proposition 1) for both Pelaič's compactly supported radially symmetric mollifier $\varphi_\varepsilon = \chi_\varepsilon * \Phi$ ($O(\varepsilon^{2\delta}\log(1/\varepsilon))$) and the heat-kernel regularization $C_{\varepsilon,m}^{\mathrm{HK}}$ ($O(\varepsilon^{2\delta})$);
  2. Self-contained Fröhlich–Park monotonicity and exact sub-Gaussianity (Theorem 2, valid on $\mathbb{R}^2$ and $\mathbb{T}^2$, including the joint-field variance domination bound (3.6));
  3. Non-perturbative Cameron–Martin sign conversion (exact zero-error identity at fixed $m > 0$ for $\chi_\varepsilon$) and quantitative 2D logarithmic-capacity $\lambda \mapsto -\lambda$ sign-invariance as $m \downarrow 0$ for all $0 < \beta^2 < 8\pi$ (Theorem 3);
  4. **Compactly supported radial mollifiers $\varphi_\varepsilon = \chi_\varepsilon * \Phi$ (Lemmas 4.1–4.2 and Theorems 4–5):** Provides an independent RG-based plane UV construction (outside the monotone white-noise martingale class of Bonnefont–Rajamäki–Vargas `arXiv:2610.32927v1`) via an exact smooth $\mathbb{T}^2 \to \mathbb{R}^2$ logarithmic-capacity annulus reweighting bridge from Pelaič (`arXiv:2508.13778`, Proposition 1.1), yielding the exact iterated limit $\lim_{L\to\infty}\lim_{m\downarrow 0}\lim_{\varepsilon\downarrow 0}\langle e^{i\varphi(f)}\rangle_{\mathrm{SG}(\beta^2,\lambda|\varepsilon,m,\Lambda_L)}$ on $\mathcal{S}_0(\mathbb{R}^2)$ across all $6\pi \le \beta^2 < 8\pi$ and all $\lambda \in \mathbb{R}$;
  5. **Heat-kernel smoothing $C_{\varepsilon,m}^{\mathrm{HK}}$ on sharp disks $\Lambda_L$ across ALL $6\pi \le \beta^2 < 8\pi$ and ALL $\lambda \in \mathbb{R}$ (Lemma 6.1 and Theorem 6):** Realizes $2\pi C_{\varepsilon(t),m}^{\mathrm{HK}}$ exactly as a continuous white-noise covariance satisfying Assumption 2.1 of Bonnefont–Rajamäki–Vargas (`arXiv:2610.32927v1`, Remark 2.2), proves the Gaussian covariance-tail passage $(f, (C_{\varepsilon,m}^{\mathrm{HK}} - C_{\varepsilon_s,m}^{\mathrm{HK}}) f) \le \varepsilon_s^2 \|f\|_{L^2}^2$ from BRV Theorem 2.3's fixed-scale $\mathcal{F}_s$-insertion limit to terminal smeared fields $\varphi_\varepsilon(f)$ on sharp disks $\rho = \mathbf{1}_{\Lambda_L}$ for both $\lambda \ge 0$ and $\lambda < 0$, and constructs the unique Euclidean-invariant, $\lambda$-even whole-plane massless measure on $\mathcal{S}'(\mathbb{R}^2)/\text{constants}$ across the entire upper subcritical range $[6\pi, 8\pi)$.

## Files

- `submission/solution.md` — Complete, self-contained mathematical proofs (Proposition 1, Lemmas 4.1–4.2, Lemma 6.1, Theorems 1–6) and audited references.
- `submission/verify.py` — Standalone zero-dependency Python 3 standard-library verification script (6 check suites, runs in `~0.48 s`).
- `submission/check_output.txt` and `check_output.txt` — Exact stdout captured from running `submission/verify.py` in a clean isolated temporary directory.
- `log.md` — Timestamped UTC working log and Revision 1 audit trail.
- `trace/` — Redacted AI trajectories (`trajectory.jsonl`, `upgrade_trajectory.jsonl`).
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md` — Revision 1 issue update and point-by-point referee response.

## Reproduction

Run the standalone verifier with Python 3 (standard library only, no external packages, strict warnings-as-errors and isolated mode):

```sh
python3 -u -B -I -W error submission/verify.py
```
