# Work Log — Physics Commons PC-4049

## 2026-12-20

- **13:21 UTC+8 — Setup & Competition Check.**
  - Inspected `problems/index.json` entry for `PC-4049` (`PC-004049`, `has_checker: false`, `verification: V6`) and `.github/ISSUE_TEMPLATE/submit-solution.yml`.
  - Queried GitHub Issues API for `OpenRSI-Foundation/physics-commons` (`4049` and `Osterwalder`): confirmed 0 competing submissions for PC-4049.

- **13:22–13:25 UTC+8 — Primary Literature Audit.**
  - Downloaded and inspected full arXiv TeX sources of five primary references:
    1. Yu. M. Zinoviev, `hep-th/9408009` (CMP 174, 1995) — verified axioms E0–E4 and context of OS linear growth vs. Laplace-transform inversion.
    2. P. Kravchuk, J. Qiao, S. Rychkov, `arXiv:2104.02090` (JHEP 2021, Sec. 9.2.2) — verified exact formulation of linear growth $|G_n^E(f)| \le \sigma_n |f|_{ns}$, $\sigma_n \le \alpha (n!)^\beta$, product-form $(E0'')$, and why necessity is open.
    3. S. J. Summers, `arXiv:1203.3991` — verified discussion of OS axioms, linear growth, and equivalence status.
    4. A. U. Schmidt, `arXiv:math-ph/9811002` — verified pointwise linear growth formulation `(LG)` and the $a b^{n^2}$ growth implication for reconstructed Wightman functions.
    5. M. S. Adamo, Y. Moriwaki, Y. Tanimoto, `arXiv:2407.18222` (Sec. 2.5) — verified exact Schwartz seminorm definition $|f|_p = \sup_{x, |\alpha| \le p} (1 + |x|^2)^{p/2} |\partial^\alpha f(x)|$ on $\mathbb{R}^{2n}$.

- **13:26–13:34 UTC+8 — Mathematical Investigation & Red-Team Audit.**
  - **Negative Control 1 (Generalized Free Fields):** Proved rigorously in all $d \ge 2$ that every GFF with a tempered Källén–Lehmann measure satisfies $(E0')$ using iterated radial Taylor remainders in independent pair-difference coordinates $u_j = x_{i_j} - x_{l_j}$ and the weight bound $1 + |v_j+u_j|^2 + |v_j|^2 \le 3(1 + |v_j + t_j u_j|^2 + |v_j|^2)$ for $|u_j| < 1$.
  - **Dimensional Analysis ($d = 2$ vs. $d \ge 3$):**
    - Tested fixed-degree ($N_k = 2$) independent towers and $M_k$-copy towers in $d \ge 3$: verified $c_k^n / (c_k^2)^{n/2} = 1$ and $M_k^{1-n/2} \le 1$, so fixed-degree towers cannot beat linear growth; also rejected Hilbert-space direct sums since they violate cluster decomposition.
    - Proved a sharp obstruction (Proposition 6.2): in $d \ge 3$, any infinite Wick-power tower $\sum_k c_k :\!\phi_k^{N_k}\!:$ with $N_k \to \infty$ fails temperedness of $W_2$ due to polynomial phase-space growth $\Lambda^{(d-2)N_k}$.
    - Isolated the $d = 2$ mechanism: $\Phi(x) = \sum_{k=1}^\infty ((2k)!)^{-1/2} :\!\phi_k(x)^{2k}\!:$ with $m_k = e^{k^2}$.
  - **Red-Team Hardening of the $d = 2$ Counterexample:**
    - Proved uniform-order momentum-space bound (Lemma 4.1) using $\operatorname{arsinh}(u) \le \ln(3u) \le (E/e)(3u)^{1/E}$, collapsing the $\Lambda$-dependence to $\Lambda^1$ independent of $(m, k)$ and yielding absolute convergence in the fixed norm $|F|_{2n+2}$ without invoking Schwartz nuclearity.
    - Verified all Wightman axioms (W0)–(W6), including strict mass gap $M_{\mathrm{gap}} \ge 2e > 0$ (via even-degree cut parity) and cluster decomposition (via Riemann–Lebesgue + discrete Dominated Convergence using the $\lambda$-independent momentum majorant).
    - Verified unique holomorphic continuation to the forward tube $\mathcal{T}_{n-1}$, exact Euclidean restriction $S_n$, and sub-polynomial local integrability $S_n(x) = O_{n,\varepsilon}(\delta^{-\varepsilon})$ for all $\varepsilon > 0$.
    - Constructed explicit Gevrey-2 bump $\eta(t) = \exp(-1/(1-t^2))$ and proved $\|\eta^{(m)}\|_\infty \le 18^m (m!)^2$ from scratch via Cauchy's integral formula on $|z - t| = (1 - |t|)/2$.
    - Placed $n = 2r$ disjoint bumps on a $q \times q$ grid inside $[0, L_k]^2$ ($L_k = 1/(\sqrt{2} m_k)$), verified $|x|^2 \le n / m_k^2 \le 1$ whenever $2k^2 \ge \ln n$, proved $|\mathcal{G}(2r, 2k)| \ge (2rk)!$ via bipartite half-edge bijections, and established the contradiction $\ln(S_n(f_{n,k(n)}) / (\alpha (n!)^\beta |f_{n,k(n)}|_{ns})) \ge \frac{1}{4(s+2)} n (\ln n)^2 - O_{s,\beta}(n \ln n) \to +\infty$ at $k(n) = \lfloor \frac{\ln n}{2(s+2)} \rfloor$.
    - Checked robustness against all equivalent Schwartz norms (summed sup, $L^1$/$L^2$-Sobolev, harmonic-oscillator norms, product-form $(E0'')$, and pointwise `(LG)`).

- **13:35–13:38 UTC+8 — Standalone Verification & Packaging.**
  - Wrote pure-Python 3 stdlib verifier `submission/verify.py` and executed it in an isolated `/tmp` directory under `python3 -B -I -W error`.
  - All 6 verification suites passed in `0.53 s` (including exact finite witness $n = 2^{91}, k = 10$ for $(s, \alpha, \beta) = (1, 10^{10}, 1)$).
  - Finalized `submission/solution.md`, `check_output.txt`, `README.md`, `log.md`, and `ISSUE_DRAFT.md`, and audited for zero privacy leaks and zero stray artifacts.
