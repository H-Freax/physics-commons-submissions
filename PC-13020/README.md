# PC-13020 — Complete Hitchin Realization of Hyperkähler Instantons with Quadratic Volume Growth

## Overview

This directory contains a complete resolution of the remaining open case of **Physics Commons PC-13020** (*Hitchin realization of hyperkähler instantons with quadratic volume growth* / Boalch's Modularity Conjecture): the **$\mathrm{ALG}$-$D_4$** family (Kodaira fiber $I_0^*$ at infinity, cone parameter $\beta = 1/2$, arbitrary limiting flat torus modulus $\tau \in \mathbb{H}/\mathrm{PSL}(2,\mathbb{Z})$). Combined with the late-2026 results of Cao (`arXiv:2611.25623` for the seven irregular rank-$2$ types $A_0, A_1, A_2, D_0, D_1, D_2, D_3$ and `arXiv:2611.25655` for the three exceptional tame types $E_6, E_7, E_8$) and the exhaustive eleven-family classification of Sun–Zhang, Chen–Chen, and Chen–Viaclovsky (`arXiv:2606.10443`), this completes the unconditional resolution of **PC-13020** across all eleven families of $\mathrm{ALG}$ and $\mathrm{ALG}^*$ gravitational instantons.

Specifically, for the $\mathrm{ALG}$-$D_4$ family left partially open by Fredrickson–Mazzeo–Swoboda–Weiss (`arXiv:2603.17020`, Part I), we resolve both remaining open problems:
1. **Conjecture 1.5 of `arXiv:2603.17020` (boundary weights $\alpha_j \in \{0, 1/2\}$):** Constructing the four-dimensional filtered parabolic $\mathrm{SL}(2,\mathbb{C})$-Hitchin moduli space over the full closed-alcove admissible domain $\mathscr{U}_{D_4} = \widetilde{\mathcal{R}}^{\mathrm{full}} \cap ([0, 1/2]^4 \times \mathbb{C}^4)$ via labelled periodic lattice chains and canonical residue eigenprojectors $\Pi_{j,\pm} = \frac{1}{2}(\mathrm{Id} \pm m_j^{-1}\mathrm{Res}_{p_j}\Phi)$, establishing smooth boundary deformation theory via translated singular models, a common weighted domain governed by the actual joint frequency gap $\gamma_{\mathrm{gap}, j}^{\mathrm{joint}} = \min(1, \sqrt{\min(2\alpha_j, 1-2\alpha_j)^2 + 8|m_j|^2}) > 0$, locally uniform remainder and inverse estimates for both harmonic metrics and harmonic tangent representatives, and a globally extended compatible integral homology local system $\widetilde{\mathcal{H}} \to \mathscr{U}_{D_4}$, correcting a printed sign misprint in the $(3,4)$ entry of $r_0$ in `arXiv:2603.17020` Lemma 9.21, and proving exact surjectivity $\bigcup_{g \in W_{\mathrm{aff}}(D_4)} g^* \mathcal{T}_{\mathfrak{B}(\Delta)}(\mathscr{U}_{D_4}) = \mathcal{P}_{D_4}(\tau, \ell)$.
2. **Unpublished Companion Paper II of `arXiv:2603.17020` (asymptotic $\mathrm{ALG}$-$D_4$ geometry):** Proving uniform $C^\infty$ asymptotic convergence $|(\nabla^{g_0})^k(g_H - g_0)|_{g_0} + \sum_{j=1}^3 |(\nabla^{g_0})^k(\omega_j - \omega_{j,0})|_{g_0} \le C_k R^{-3/2-k}$ (and exponential $O(e^{-cR})$ when $\mathbf{m}=0$) for every $p_0 = \lambda(\tau) \in \mathbb{C} \setminus \{0, 1\}$ and every $(\boldsymbol{\alpha}, \mathbf{m}) \in \mathscr{U}_{D_4}$ with arbitrary *fixed* complex residues $\mathbf{m}$—using holomorphic commuting eigenline matching gauges $G_j$, uniform shrinking-collar defect and inverse estimates on a common weighted domain, branch-point-centered vertical primitives and the commuting part of the varying parallel spectral frame at nonzero residue, and complex Monge–Ampère bootstrap in expanding common $I$-holomorphic charts $(W_1, W_2)$ followed by smooth conversion to $(U, V)$—together with completeness, quadratic volume growth $\mathrm{Vol}_{g_H}(B(R)) = 2\pi^3 R^2(1 + o(1))$, finite $L^2$ curvature $\frac{1}{8\pi^2}\int |\mathrm{Rm}_{g_H}|^2 = \chi(\mathcal{M}) = 6$, and order-$2$ $\mathrm{ALG}$-$D_4$ coordinate improvement $O(R^{-2-k})$.

## Files

- `submission/solution.md` — Complete, self-contained mathematical proof (Theorems 1–4 and Corollary 5) with verified bibliography.
- `submission/verify.py` — Independent 10-suite symbolic (SymPy), numerical (NumPy + 30-digit `mpmath`), and ODE verification script with negative controls.
- `submission/check_output.txt` and `check_output.txt` — Verbatim output of running `python3 -u -B -I -W error verify.py` on an independent fresh copy of `submission/` (all 10 suites pass in `14.03 s`).
- `log.md` — Timestamped UTC research trajectory log.
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md` — Revised issue metadata and point-by-point review response.

## Reproduction

```sh
python3 -u -B -I -W error submission/verify.py
```

Requires Python 3 with `numpy`, `sympy`, and `mpmath`.
