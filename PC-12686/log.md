# Work Log — PC-12686 (Equilibrium Criteria for Fast Weak-Bath Thermalization)

## 1. Problem & Literature Audit
- Verified live problem statement of PC-012686 (`data/commons/p/634.json` from `OpenRSI-Foundation/openrsi-physics`) and confirmed 0 competing solution issues on `OpenRSI-Foundation/physics-commons` and 1 upheld challenge (#2914, clarifying the bath admissibility quantifier).
- Downloaded and inspected primary LaTeX sources from arXiv:
  - `arXiv:2204.08349` (Alhambra, PRX Quantum 4, 040201 (2023)) — original posing.
  - `arXiv:2601.16154` (Slezak, Scandi, Alhambra, Stilck França, Rouzé, Jan 2026) — convolution monotonicity of spectral gaps and MLSI constants (`Sec. IV, Lemma 1` and `Appendix A`), macroscopic-bath approximation (`Appendix C`), and explicit open problem in `Sec. V` for 1D macroscopic baths.
  - `arXiv:2510.08533` (Bergamaschi & Chen, 2025/2026) — 1D all-temperature spectral gap and Dirichlet-form comparison (`Theorems V.1, VI.1`, `Lemma VI.1`).
  - `arXiv:2610.05848` (Chen & Ding, Oct 2026) — 1D rapid mixing $O(\log^4 n + \log(1/\epsilon))$ via KMS $L^2$ spectral analysis.
  - `arXiv:2610.28600` (Gao, Guo, Wang, Oct 2026) — 1D size-independent complete MLSI (`Appendix H` arithmetic energy & local resets).
  - `arXiv:2610.31571` (Chen, Ding, Lu, Oct/Nov 2026) — unitary transport framework for $L^2$ LSI / MLSI in 1D (all $\beta$) and $D \ge 2$ (high $T$).
  - `arXiv:2610.03578` (Rouzé & Stilck França, Oct 2026) — QBP smoothed block heat-bath dynamics and quantum Dobrushin–Shlosman stability (2D TFIM at $\beta J_{\mathrm{int}} = 1.4$).
  - `arXiv:2611.03422` (Ding, Li, Zhang, Nov 2026) — parallel resettable bath qubits in 1D.
  - `arXiv:2610.03683` (Capel, Pérez-García, Scandi, Oct 2026), `arXiv:2404.16780` (Kochanowski, Alhambra, Capel, Rouzé), `arXiv:2311.09207` (Chen, Kastoryano, Gilyén), `arXiv:2107.07365` (cited in Challenge #2914).
  - `arXiv:1409.3435` (Kastoryano & Brandão, CMP 2016) — strong clustering implies uniform commuting Davies gap (`Sec. 5.1, Theorem 23`).
  - `arXiv:1109.1588` (Michalakis & Zwolak, CMP 2013) and `arXiv:2102.07209` (Nachtergaele, Sims, Young, AHP 2022) — finite-volume and infinite-volume frustration-free spectral-gap stability under Local-Gap + Local-TQO.

## 2. Analytical Development & Failed Attempts Tested
1. **Challenge #2914 Admissibility Stress-Test:** Tested the updated global trivial-commutant quantifier on the decoupled noncommuting dimer family $H_n = \sum_{k=1}^{n/2}(Z_{2k-1}+Z_{2k}+X_{2k-1}X_{2k}+\delta_n X_{2k-1})$ with $A_i = Z_i$ and $\delta_n = 2^{-n}$. Proved that although $\rho_\beta$ is an exact product across dimers and $\operatorname{Alg}(\{Z_i\}, H_n)' = \mathbb{C}\mathbb{I}$, both KMS and Davies gaps collapse as $\Theta(\delta_n^2) = \Theta(4^{-n})$ (Theorem 1). Identified uniform local irreducibility ($\mathcal{A}_i' = \mathbb{C}\mathbb{I}_i$) as the sharp quantitative condition and proved Leibniz-rule Dirichlet-form equivalence across all locally irreducible sets.
2. **Exploratory Failure Check #1 (Direct 1D-to-2D Commutator Extension):** Attempted to extend [BC25, Theorem VI.1] and [GGW26, Appendix H] directly to general $D \ge 2$ Hamiltonians. Discovered two genuine obstructions (Theorem 4): (i) on $O = |E_{\max}\rangle\langle E_{\max}|$, $\mathcal{E}_{\mathrm{KMS}}/\mathcal{D}_{\rho_\beta}$ collapses exponentially in $\beta$ once $\beta > 4\lambda_0$, and (ii) multi-site Pauli expansion / local reset ceilings scale as $e^{\Theta(\ell^D)}$ against $e^{-c\ell\log\ell}$ Lieb–Robinson decay.
3. **Exploratory Failure Check #2 (Single-Site Conditional Gap $\gamma_{\mathrm{cond}}(\{0\})$):** Numerically tested whether the Schur-complement single-site conditional gap $\inf_X \mathcal{E}_0^{\mathrm{KMS}}(X,X) / \|(I-\mathbb{E}_{\{0\}})X\|_{\rho_\beta}^2$ remains bounded below uniformly in $n$. Direct exact diagonalization on $n = 2, 3, 4$ at $\beta = 0.5$ showed $\gamma_{\mathrm{cond}}(\{0\})$ dropping ($0.7036 \to 0.3010 \to 0.1709$) due to cancellation from $\mathcal{B}(\mathcal{H}_{\{0\}^c})$, immediately ruling out a naive single-site base-case martingale recursion.
4. **Breakthrough #1 ($D = 1$ Exact Davies & Macroscopic Baths at All $\beta > 0$, Theorem 2):** Combined [SSASR26] convolution monotonicity (`Sec. IV, Lemma 1`), [BC25]/[GGW26]/[CD26] 1D KMS gap & MLSI, an exact analytic-strip deconvolution bound from $\mathcal{L}^{\mathrm{MB}}(H_S, \beta/2)$ to $\mathcal{L}_{\beta,1}^{\mathrm{G}}(H_S)$, and a direct global $O(n\Delta_H) = \widetilde{O}(n^{-4}\epsilon^2)$ Weyl perturbation bound for the Lamb-shift Hamiltonian $H_S^* = H_S + \alpha^2 H_L$.
5. **Breakthrough #2 ($D \ge 2$ All-Temperature Single-Site KMS, Davies & Macroscopic Baths, Theorem 3):**
   - Derived the exact Gaussian modular-shift identity $\rho_{\beta,g}^{\pm 1/4} \widehat{A}_{i,a}^{(g)}(\omega,t)\rho_{\beta,g}^{\mp 1/4} = e^{\mp\beta\omega/4+1/16}\widehat{A}_{i,a}^{(g)}(\omega \mp \frac{1}{2\beta}, t)$ (Lemma 4.3), eliminating complex-time analyticity completely and proving exponential quasilocality $\|\mathsf{v}_{i,\ell}(g)\|_{2\to 2} \le C|g|^{1/2} e^{-c\ell}$ at every fixed $\beta > 0$ and every $D \ge 1$.
   - Proved Local-TQO of the vectorized commuting parent Hamiltonian $\mathsf{A}_0 = -\mathsf{L}_{\sigma_0}^{\mathrm{G}}$ directly from classical Strong Spatial Mixing via the exact Markov-purification trace-norm bound $\le 2 d_{\mathrm{TV}}(\pi_{\partial K \mid z_E}, \pi_{\partial K})$ (Lemma 4.2).
   - Proved Local-Gap of $\mathsf{A}_0$ site-by-site via Bohr Gram-matrix strict positive definiteness ($\Delta_{\mathrm{Bohr}}(H_0) > 0$) + [KB16] (Lemma 4.1).
   - Applied Michalakis–Zwolak [MZ13, Theorem 1] / [NSY22] + [SSASR26] convolution monotonicity to obtain $\Omega(1)$ spectral gap and polynomial mixing for single-site KMS, exact Davies, and macroscopic baths in $D \ge 2$ at arbitrary fixed $\beta > 0$.

## 3. Red-Team Audit & Fixes Applied
- Caught and removed a non-rigorous claim about coupled 1D noncommuting chains via [MZ13] (since [MZ13] requires strictly finite-range $\mathsf{A}_0$, satisfied by commuting references $H_0$ but not noncommuting 1D stacks).
- Caught boundary-leakage in a global-Pauli Local-Gap step on finite balls $B(x, R)$ and replaced it with the airtight site-by-site Bohr Gram-matrix bound (Lemma 4.1) with explicit $\Delta_{\mathrm{Bohr}}(H_0) > 0$.
- Caught an invalid pointwise comparison of non-diagonal kernels $K_\beta^{\mathrm{MB}}$ vs $K_1^{\mathrm{G}}$ in Theorem 2(b) and replaced it with the exact Paley–Wiener analytic-strip deconvolution proof at $T_1 = \beta/2$ (explicit constant $C_{\mathrm{deconv}} = 32\beta M_b^2 / \pi$).
- Opened `arXiv:1409.3435` directly to verify [KB16] exact definitions and theorem numbering; removed all raw LaTeX `\ref{}` macros and `.tex` line-number citations.
- Verified 2D Ising Onsager threshold convention ($\beta_c J = \frac{1}{2}\ln(1+\sqrt{2}) \approx 0.4407$, $\beta J_{\mathrm{int}} = 4\beta J = 1.4 \Leftrightarrow \beta J = 0.35$).

## 4. Independent Numerical Verification
- Implemented pure-Python 3 stdlib verification suite `submission/verify.py` (with exact Householder tridiagonalization + implicit shifted QL eigensolver and zero third-party dependencies).
- Verified in a fresh isolated temporary directory under `python3 -B -I -W error`: all 8 tests passed in **19.90 s**, exit code 0, zero warnings, full output captured in `check_output.txt`.
