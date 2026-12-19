# Research Log — Physics Commons PC-12583

All timestamps are in UTC (`2026-12-19`).

## 19:34–19:38 UTC — Literature & Primary Source Audit
- Inspected problem metadata in `problems/index.json` (`PC-12583` / `PC-012583`, status `partially_resolved`, no official machine checker) and verified zero prior community submissions on `commons_contributions.json` and GitHub issues.
- Retrieved and unpacked the LaTeX sources of all four cited primary papers:
  - `arXiv:2010.06563` (Wein, 2020): confirmed low-degree hardness at $(1+\varepsilon)\frac{\ln d}{d} n$ is proved only for Erdős–Rényi $G(n, d/n)$ up to degree $D \le C_1 n / (\gamma \ln n)$, using i.i.d. edge resampling and Boolean Fourier–Walsh total influence.
  - `arXiv:2512.15077` (Sahasrabudhe, Dec 2025): reviewed semi-random / tilting survey and Shearer's $(1+o(1))\frac{n\ln d}{d}$ bound.
  - `arXiv:2610.40510` (Chen, Wang, Zhang, Nov 2026): verified Theorem 1.2 & Corollary 1.3 (deterministic poly-time approximate counting of $Z_G(\alpha)$ on $\mathcal{G}_{n,d}$ up to $\alpha_{\mathrm{RSB}}(d) = (2\ln d - 2\ln\ln d + 2 - 2\ln 2 + o_d(1))/d$) and Section 6 open question on counting-vs-sampling separation on $\mathcal{G}_{n,d}$.
  - `arXiv:2611.20167` / `borowiecki.dev/pdf/2611.20167` (Schillewaert & Verstraëte, Nov 2026): confirmed Concluding Remarks (p. 156) restates the $r=1$ random $d$-regular graph independent set question (Karp 1976) as open.
- Checked post-Dec 2026 arXiv preprints; confirmed `PC-12583` remains open.

## 19:38–19:45 UTC — Derivation of Theorem 1 (Switching-Stable & Low-Degree Barrier on $\mathcal{G}_{n,d}$)
- Explored interpolation paths on the configuration model $\mathcal{M}_{2m}$ ($2m = dn$):
  - Tested an incremental Chinese-Restaurant 2-switch path; discovered that asymmetric star blocks break exact telescoping in the entropy potential lemma.
  - Pivoted to the **lazy random-transposition / Metropolis simple 2-switch chain $Q_{\mathrm{simp}}$** directly on simple $d$-regular graphs $\mathcal{M}_{2m}^{\mathrm{simp}}$, where every transposition $\tau$ partitions simple states into symmetric pairs $\{M, \tau(M)\}$ and fixed points.
- Derived exact spectral Dirichlet inequality (Lemma 1.1) on the Gelfand pair $(S_{2m}, B_m)$ via Frobenius's transposition character formula: $\lambda_{\max}(I - T_{\mathrm{tr}}|_{V_{\le D}}) = \frac{4Dm - D^2 - D}{m(2m-1)} \le \frac{2D}{m - 1/2}$, uniquely attained on $\mu^*(D) = (2m-2D, 2,\dots,2)$. Verified numerically against exact spectra on $2m = 4, 6, 8$ ($N = 3, 15, 105$) to machine precision $10^{-15}$.
- Caught a subtle flaw in naive multigraph-to-simple conditioning (a polynomial succeeding only on simple graphs could fail on the $1 - e^{-(d^2-1)/4}$ fraction of non-simple multigraphs). Resolved cleanly by running $Q_{\mathrm{simp}}$ purely on $\mathcal{M}_{2m}^{\mathrm{simp}}$, introducing **rejection-set decoupling** ($|J| \le \frac{1}{64}\Phi$, rejecting with probability $\le \frac{2(d+1)}{n}$ per step so $\mathbb{P}(R > r_0) = e^{-\Omega(n\ln n)}$), and proving **linear-time worst-case spread** ($T_0 = m$) via a 6-line supermartingale on $X_s = |M^{(s)} \cap \binom{H(U)}{2}|$ (Lemma 1.3).
- Caught a small-$\varepsilon$ sensitivity bug when using fixed collision tolerance $\delta_{\mathrm{col}} = 1/(16K)$; fixed by setting $\delta_{\mathrm{col}} = \varepsilon/(16K)$, yielding exact bracket coefficient $\ge \frac{41}{64} > \frac{1}{2}$ and total exponent $-\frac{7}{32} < -\frac{1}{8}$ for all $\varepsilon \in (0, 1)$ with $K = \lceil 1 + 6/\varepsilon^2 \rceil$.

## 19:45–19:53 UTC — Derivation of Theorems 2 & 3 (Pairwise Landscape, $d=29$ KS Onset, and Counting-vs-Sampling Separation)
- Derived exact configuration-model pairwise rate $\Psi_d(\alpha_1, \alpha_2, \rho)$ with unique quadratic maximizer $\gamma^*(\alpha_1, \alpha_2, \rho)$.
- Computed exact envelope-theorem derivatives at $\rho = \alpha^2$ symbolically and discovered the closed-form Kesten–Stigum identity $\partial_\rho^2 \Psi_d(\alpha,\alpha,\rho)|_{\rho=\alpha^2} = \frac{(d-1)\alpha^2 - (1-\alpha)^2}{\alpha^2(1-\alpha)^2(2\alpha^2-2\alpha+1)}$.
- Identified the exact sharp crossing at **$d = 28$ vs. $d = 29$**: $\alpha_{\mathrm{1st}}(28) > \alpha_{\mathrm{KS}}(28)$ whereas $\alpha_{\mathrm{1st}}(29) < \alpha_{\mathrm{KS}}(29)$, and proved $\alpha_{\mathrm{1st}}(d) < \alpha_{\mathrm{KS}}(d)$ for all $d \ge 50$ via the elementary bound $s_d(\alpha) \le \alpha(\ln(e/\alpha) - \frac{d}{2}\alpha)$ and $g'(x) = \frac{x^2-3}{2(1+x)^2} > 0$.
- Derived exact asymptotic expansions: microcanonical shattering $\alpha_{\mathrm{shat}}^{\mathrm{MC}}(d) = \frac{\ln d + \ln\ln d + (4 - 4\ln 2) + o_d(1)}{d}$ (verified up to $d = 10^{18}$ in 50-digit arithmetic), grand-canonical shattering $\alpha_{\mathrm{shat}}^{\mathrm{GC}}(d) = (1+o_d(1))\frac{\ln d}{d}$, and exact bottleneck exponent $\gamma_{\mathrm{shat}}^{\mathrm{GC}}(d, c\frac{\ln d}{d}) = (\frac{(c-1)^2}{2} + o_d(1))\frac{(\ln d)^2}{d}$ for $c \in (1, 2)$.
- Proved Theorem 3A (exponential mixing-time lower bound for Glauber dynamics and all reversible $o(n)$-flip Markov chains across $\big((1+\varepsilon)\frac{\ln d}{d}, \alpha_{\mathrm{RSB}}(d)\big)$) and Theorem 3B (self-contained certified elementary second-moment shattered windows at $d = 300, 500, 1000$ microcanonical and $d = 20000$ grand-canonical).

## 19:53–20:03 UTC — Pure-Stdlib Verifier Construction, Debugging, Manuscript Writing, and Isolated Check
- Checked system `python3` (Python 3.14.10) and found zero third-party packages installed; engineered `submission/verify.py` in 100% pure Python 3 stdlib using exact `fractions.Fraction` LDL$^T$ PSD verification + 50-digit outward-rounded `decimal.Decimal` interval arithmetic (`ROUND_FLOOR`/`ROUND_CEILING` + certified Taylor logarithm).
- Caught and fixed three subtle interval-arithmetic implementation issues during testing:
  1. `IV.__neg__` using unary `-Decimal` silently truncated to the default 28-digit context; fixed with exact `copy_negate()` / `copy_abs()`.
  2. Interval dependency in `b1 - gamma` and `c*ln(c) - (u/2)*ln(u)` inflated box widths; resolved with rationalized $\gamma = \frac{2b_1b_2}{B+\sqrt{B^2+4b_1b_2}}$, cancellation-free $b\ln b - (b-\gamma)\ln(b-\gamma)$, and exact envelope-theorem centered mean-value enclosures.
  3. Tuned the razor-thin $d = 29$ interior 2-OGP witness to $(\alpha, \rho_*) = (0.15888523602862, 0.025320)$ certifying $\Psi_{29} \le -4.271 \times 10^{-11} < 0$.
- Wrote complete self-contained proof manuscript `submission/solution.md`, ran `verify.py` in a fresh isolated `/tmp/pc-check-PC-12583/` copy under `python3 -B -I -W error verify.py`, and recorded verbatim output in `check_output.txt`.
