# PC-9647: Approximate Fock BosonSampling Hardness at Two or Fewer Modes per Photon

## Summary

This directory contains a complete, self-contained resolution of Physics Commons problem **PC-9647** across **every fixed mode-to-photon ratio $1 \le \alpha \le 2$** (and in fact every fixed $\alpha \ge 1$), formalized with explicit finite-bit oracle promises for both input formulations ($\mathcal{O}_{\mathrm{unit}}$ and $\mathcal{O}_{\mathrm{sub}}$ / $\lvert\mathrm{SUPER}\rvert^2_\pm$) and full polynomial-time query-generation and rational-interpolation error bounds:

- **Theorem 1 (All fixed $\alpha \ge 1$, including all $1 \le \alpha \le 2$):** Using an explicit $3k \times 3k$ unitary permanent gadget $W(\tilde{X})$ with DFT completion into $U(m)$ and a **phase-randomized four-involution exact unitary path** $U(s) = U_0 \prod_{r=1}^4 \frac{(1-s)I_m + i s H_r}{\sqrt{(1-s)^2 + s^2}}$, the rescaled squared permanent $q(s) = ((1-s)^2 + s^2)^{4n}|\mathrm{Per}(U(s)_S)|^2$ has **linear degree $d \le 8n$** (breaking the $\Theta(n^2)$ degree of the standard Cayley path) and satisfies $\mathrm{TV}(U(s), \mathrm{Haar}(U(m))) \le \frac{400 m^2 s}{\delta} + \frac{m\delta}{\pi} + \frac{m^4\delta^3}{72\pi}$. Combined with finite-bit rounding-boundary coupling (Lemma 2B) and Discrete Remez / Robust Berlekamp–Welch extrapolation with NP agreement threshold $\lfloor 3M/4 \rfloor + 1$ (Lemma 2), this proves average-case `#P`-hardness (under $\mathrm{BPP}^{\mathrm{NP}}$ reductions, failure probability $\delta = 1/\mathrm{poly}(n)$ or any $\delta \le 1/128$) of estimating $|\mathrm{Per}(U_S)|^2$ over $(U, S) \sim \mathrm{Haar}(U(m)) \times \mathcal{U}_{m,n}$ (given $b$-bit rounded inputs) to additive error
  $$\varepsilon = \exp\!\left(-\frac{643}{24}\, n \log n - O_\alpha(n)\right) = \exp\!\left(-O(n \log n)\right).$$
- **Theorem 2 (Sharper linear-shift theorem for all fixed $\alpha \ge \varphi = \frac{1+\sqrt{5}}{2} \approx 1.618034$):** Exploiting the exact rectangular $c_S \times n$ truncated-unitary density $P_{m,c,n}(Z) \propto \det(I_c - Z Z^\dagger)^{m-n-c}\mathbf{1}_{\|Z\|_{\mathrm{op}}<1}$, Schur-complement concavity of $\log\det(I_c - Z Z^\dagger)$, and column-rescaled worst-case embedding yields an elementary 6-line TVD bound $\mathrm{TV}(U_t, \mathrm{Haar}(U(m))) \le 2mnt$ (valid down to the boundary $m = n + c_S$), deterministic conditioning $\kappa(I_n - Z_{t_r}^\dagger Z_{t_r}) \le 2/t_r = O_\alpha(n^3)$ for polynomial-time unitary completion, and sharper additive-error robustness
  $$\varepsilon = \exp\!\left(-4.5\, n \log n - O_\alpha(n)\right),$$
  strictly improving even the $\exp(-5 n \log n - O(n))$ constant of Bouland et al. (*Phys. Rev. X* 2026) for $\alpha > 2$, while establishing $\alpha = \varphi$ as the exact phase-transition threshold below which forced unit singular values break linear shift-and-scale invariance.

## Reproduction Instructions

The verification script `submission/verify.py` requires **zero third-party packages** (pure Python 3 standard library, with built-in 50-digit directed-rounding `Decimal` interval certification, plus optional `mpmath.iv` cross-check when `mpmath` is available). Run in an isolated Python session:

```bash
python3 -u -B -I -W error submission/verify.py
```

Expected runtime: `< 1` second with zero warnings. All 8 checks pass and conclude with `VERDICT_JSON: {"problem": "PC-9647", "status": "PASS", ...}`.

## File Inventory

| File | Description |
| :--- | :--- |
| `submission/solution.md` | Complete, self-contained mathematical manuscript proving Theorems 1, 1A, 2, 2A and Lemmas 1–8 (including Lemma 2B finite-bit coupling). |
| `submission/verify.py` | Standalone independent verifier (directed-rounding interval certification, exact hypergeometric/combinatorial checks, unitary gadget & 4-involution path degree-$8n$ checks, perturbation/Jacobian/Vandermonde checks, rectangular log-concavity checks, negative controls, Lemma 2 $\lfloor 3M/4 \rfloor + 1$ boundary-outlier verification, Lemma 2B / Eq. (1.1) finite-bit bounds, Round-2 Newton–Schulz defect / symmetrized Cayley / QR & square-root perturbation / dyadic tolerance $[2\varepsilon, 4\varepsilon)$ / conditional bound $1 - 32\delta/\Pr(E)$ checks, and 90-digit end-to-end extrapolation). |
| `submission/check_output.txt` / `check_output.txt` | Exact stdout captured from running `python3 -u -B -I -W error verify.py` on a clean isolated copy. |
| `log.md` | Timestamped research and revision log. |
| `trace/` | Session trajectory record. |
| `README.md` | This overview and reproduction guide. |
