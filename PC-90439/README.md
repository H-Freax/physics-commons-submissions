# PC-90439: Planar Multi-Frequency Backscattering Uniqueness via Logarithmic-Monodromy Resolvent Factorization

## Overview

This directory contains a rigorous partial resolution of **Physics Commons PC-90439** (GitHub Issue #3568): *Does complex backscatter at every frequency determine a planar refractive contrast?*

Using an exact two-dimensional **logarithmic-monodromy / $\lambda(k)$-resolvent factorization** of the Hankel Green function $G_k(r) = \lambda(k) J_0(k r) + K_k(r)$, we show that planar backscattering data $B_q(\theta, k)$ uniquely determine the entire meromorphic resolvent diagonal $\Psi_q(\theta, k; z) = 2\pi (N_q(k)(I - z N_q(k))^{-1})(-\theta, \theta)$ of the trace-class, $P$-symmetric, dissipative reactance operator $N_q(k)$ on $L^2(S^1)$. From this single framework we prove six interlocking theorems for bounded measurable contrasts $q \in L^\infty(\mathbb{R}^2, \mathbb{C})$ ($\operatorname{Re} q > -1$, $\operatorname{Im} q \ge 0$ a.e.) of **arbitrary size** with no smallness or smoothness assumptions:

1. **Theorem 1:** Unconditional extraction of $\Psi_q(\theta, k; z)$ and the exact Möbius identity $\mathcal{B}_q(k) = N_q(k)(I - k^2\lambda(k) N_q(k))^{-1}$ linking $N_q(k)$ to the full multistatic far-field operator $\mathcal{B}_q(k)$.
2. **Theorem 2:** Elementary 5-line complex-direction $k \downarrow 0$ Fourier reconstruction of $q \in L^\infty(B_R, \mathbb{C})$ from $N_q(k)$.
3. **Theorem 3 (Global Non-Invisibility):** Unconditional uniqueness against the background ($B_q \equiv 0 \implies q = 0$ a.e.) for **every** admissible real or complex contrast, together with an explicit admissible benchmark $q_*(x) = \frac{300|x|^4 - 296|x|^2 + 48}{29}\mathbf{1}_{|x|\le 1}$ whose harmonic moments and $k^2$ Born-plus-logarithmic-energy term vanish identically while $\lim_{k\downarrow 0} k^{-6}\overline{F}_{q_*}^{(1)}(k) = \frac{\pi^2}{60552} > 0$.
4. **Theorem 4 (Generic Global Uniqueness & Full Far-Field Reconstruction):** Explicit reconstruction of the **entire** full multistatic far-field operator $\mathcal{B}_q(k)$ and uniqueness $q_1 = q_2$ a.e. for all simple-spectrum admissible pairs (real or complex, arbitrary size), plus a Baire-category proof that simple-spectrum contrasts form a **residual (dense $G_\delta$)** subset of $\mathcal{A}_{\mathbb{R}}^{\mathrm{strict}}(B_R)$ in $L^\infty(B_R)$.
5. **Theorem 5 (Unconditional Radial Uniqueness — Real and Complex):** Complete uniqueness for **every** radial admissible pair $q_1(|x|), q_2(|x|) \in L^\infty(B_R, \mathbb{C})$ (real lossless via parity-mod-2 residue extraction, Möbius reduction $x = (1 + \log(R/r))^{-1}$ to a regular bounded-density Krein string on $[0, 1]$, and Eckhardt's inverse spectral uniqueness theorem; complex absorptive via $k \downarrow 0$ pole separation recovering all Hausdorff radial moments).
6. **Theorem 6 (Unconditional Cubic-Plus-Harmonic Difference Uniqueness):** Without any spectral or symmetry hypothesis, isolation of $M_{1,1}$, $M_{2,1}$, $M_{1,2}$ and $\mathcal{E}_0(q, q)$, $\mathcal{E}_0(q, z q)$, $\mathcal{E}_0(q, \bar{z} q)$ whenever $\int q\, dx \neq 0$, proving uniqueness for all cubic-plus-harmonic differences on $B_R$.

The sole remaining open subcase is non-radial, non-zero pairs $(q_1, q_2)$ outside Theorem 6 in which at least one contrast exhibits a persistently degenerate nonzero eigenvalue in $N_q(k)$ (such as contrasts with rotational symmetry $C_n$ or $D_n$, $n \ge 3$).

## Files

- `submission/solution.md` — Complete mathematical proofs of Theorems 1–6 and references.
- `submission/verify.py` — Independent verification script (exact rational arithmetic, Bessel/Hankel radial PDE solver, Möbius-reduced Krein-string ODE solver, continuous 2D non-radial Lippmann–Schwinger solver with Cauchy-contour full far-field reconstruction, complex-direction Fourier limit, and negative controls).
- `check_output.txt` — Verbatim output of `verify.py` executed from a clean copy under `python3 -B -I -W error`.
- `log.md` — Chronological UTC research log documenting the derivation, audits, and verification.
- `ISSUE_DRAFT.md` — Ready-to-review GitHub issue submission draft following `.github/ISSUE_TEMPLATE/submit-solution.yml`.

## Reproduction

Requires Python 3 with NumPy and SciPy:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B -I -W error submission/verify.py
```

All checks pass in under 1 second with zero warnings.
