# PC-9332: DQC1-Hardness of Relative-Error Betti Number Estimation on Gapped Clique Complexes

This directory contains our complete mathematical analysis and independent verification package for **Physics Commons PC-9332** (*DQC1-hardness of relative-error Betti number estimation on gapped clique complexes*).

## Summary of Findings

We establish a sharp three-tier complexity classification separating the general ($\beta_k \ge 1$), simplex-dense ($\beta_k \ge |X_k|/\mathrm{poly}(N)$), and ambient-dense ($\beta_k \ge \binom{N}{k+1}/\mathrm{poly}(N)$) regimes of PC-9332:

1. **Ambient-Dense Regime ($\beta_k \ge \binom{N}{k+1}/\mathrm{poly}(N)$) — Decisive Conditional No-Go (Theorem 1):**
   Using a self-contained Mayer–Vietoris + AM–GM flag-complex Turán bound, we prove that every unweighted simple graph $G$ on $N$ vertices satisfies $\beta_k(\mathrm{Cl}(G))/\binom{N}{k+1} < (k+1)!/(k+1)^{k+1} < e(k+2)e^{-(k+1)}$ for all $k \ge 1$ (and $\beta_k = 0$ whenever $N < 2(k+1)$). Hence $\beta_k \ge \binom{N}{k+1}/\mathrm{poly}(N)$ forces $k = O(\log N)$ (or $k=0$), placing **exact** Betti number computation in deterministic quasipolynomial time $\mathsf{DTIME}(2^{O(\log^2 N)})$ with zero error and no spectral-gap promise. Therefore the ambient-dense variant cannot be $\mathsf{DQC}_1$-hard (nor $\mathsf{BQP}$- or $\mathsf{NP}$-hard) under polynomial-time reductions unless $\mathsf{DQC}_1 \subseteq \mathsf{DTIME}(2^{O(\log^2 n)})$. We also show containment in $\mathsf{BQP}$ and tightness at $k = \Theta(\log N)$ via Turán complexes $\mathcal{T}_{N,k+1}$.
2. **Simplex-Dense Regime ($\beta_k \ge |X_k|/\mathrm{poly}(N)$) — Tight $O(\sqrt{N\log N})$ Ceiling & Blow-Up Analysis (Theorem 2 & Proposition 3.1):**
   We prove the exact upper bound $\beta_k(\mathrm{Cl}(G))/|X_k(\mathrm{Cl}(G))| \le \prod_{j=0}^{k}(1 - \frac{k+1-j}{N-2j}) \le \exp(-\frac{(k+1)(k+2)}{2N})$ (tight with exact equality on every cross-polytope $K_{2,\dots,2}$), forcing $k = O(\sqrt{N\log N})$ (tight up to $\sqrt{2}$ on $\mathcal{T}_{N,k+1}$) and yielding an exact deterministic $2^{O(\sqrt{N}\log^{3/2} N)}$ algorithm. We prove explicit barriers explaining why joins, disjoint unions, and Hayakawa's clique blow-up cannot reach this regime from sparse gadgets, and derive the exact unitary spectral decomposition of the independent-set blow-up $H[\overline{K_m}]$.
3. **General Regime ($\beta_k \ge 1$) — Unconditional $\mathsf{SDQC}_1^{G_2}$, $\mathsf{SDQC}_1^{G_{\mathbb{R}}}$, $\mathsf{BQP}_1^G$, $\mathsf{NP}$, and FPRAS-$\#\mathrm{SAT}$ Hardness (Theorem 3):**
   Combining a 1-bit unconstrained padding with Cheng Xin's finite-certificate degenerate-kernel transfer theorem (`arXiv:2610.00075`) and Hayakawa's unweighted blow-up (`arXiv:2608.02726`), we prove that general $\mathsf{GREBE}$ (even at constant relative error $\varepsilon = 1/20$) is unconditionally hard for $\mathsf{SDQC}_1^{G_2}$, $\mathsf{SDQC}_1^{G_{\mathbb{R}}}$, $\mathsf{BQP}_1^G$ (for all cyclotomic gate sets $G \subset \mathbb{Q}(\zeta_{2^k})$), $\mathsf{NP}$, and $(1 \pm \varepsilon)$-relative-error $\#\mathrm{SAT}$. As a bonus corollary, the same argument resolves Conjecture 1 of Lowe et al. (`arXiv:2607.03278`) for $G_2$ and $G_{\mathbb{R}}$.
4. **Exact Obstructions Between $\mathsf{SDQC}_1^{G_2}$ and Full $\mathsf{DQC}_1$ (Theorem 4):**
   We prove (a) a controlled-unitary oracle separation $\mathsf{DQC}_1^O \not\subseteq \mathsf{QMA}_1^O$ ruling out relativizing exact-kernel reductions, and (b) that Liu–Vidick's non-relativizing $\mathsf{QMA} = \mathsf{QMA}_1$ construction (`arXiv:2609.15926`) fails the two-sided $1/\mathrm{poly}(N)$ spectral gap promise with exponentially small adjacent-label eigenvalues $|K(m^*+1)|^2 = (1-p_x)^{2d}/4^{k+1} \le 2^{-2hd-6}$ (while enforcing an inverse-polynomial gap on exact-label checks would imply $\mathsf{PP} \subseteq \mathsf{QCMA}$).

## Files

- `submission/solution.md` — Full self-contained mathematical paper with complete proofs of Theorems 1–4 and Proposition 3.1.
- `submission/verify.py` — Zero-dependency standard-library Python verification suite (runs under `python3 -B -I -W error` in `< 1 s`).
- `check_output.txt` — Verbatim output from independent fresh-copy execution of `verify.py`.
- `log.md` — Timestamped UTC research and verification log.
- `ISSUE_DRAFT.md` — Submission draft formatted to `.github/ISSUE_TEMPLATE/submit-solution.yml`.

## Reproduction

```sh
python3 -B -I -W error submission/verify.py
```
