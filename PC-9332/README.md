# PC-9332: DQC1-Hardness of Relative-Error Betti Number Estimation on Gapped Clique Complexes

This directory contains our complete mathematical analysis and independent verification package for **Physics Commons PC-9332** (*DQC1-hardness of relative-error Betti number estimation on gapped clique complexes*).

## Summary of Findings

We establish a sharp three-tier complexity classification separating the general ($\beta_k \ge 1$), simplex-dense ($\beta_k \ge |X_k|/\mathrm{poly}(N)$), and ambient-dense ($\beta_k \ge \binom{N}{k+1}/\mathrm{poly}(N)$) regimes of PC-9332:

1. **Ambient-Dense Regime ($\beta_k \ge \binom{N}{k+1}/\mathrm{poly}(N)$) — Decisive Conditional No-Go (Theorem 1):**
   Using a self-contained Mayer–Vietoris + AM–GM flag-complex Turán bound, we prove that every unweighted simple graph $G$ on $N$ vertices satisfies $\beta_k(\mathrm{Cl}(G))/\binom{N}{k+1} < (k+1)!/(k+1)^{k+1} < e(k+2)e^{-(k+1)}$ for all $k \ge 1$ (and $\beta_k = 0$ whenever $N < 2(k+1)$). Hence $\beta_k \ge \binom{N}{k+1}/\mathrm{poly}(N)$ forces $k = O(\log N)$ (or $k=0$), placing **exact** Betti number computation in deterministic quasipolynomial time $\mathsf{DTIME}(2^{O(\log^2 N)})$ with zero error and no spectral-gap promise. Therefore the ambient-dense variant cannot be $\mathsf{DQC}_1$-hard (nor $\mathsf{BQP}$- or $\mathsf{NP}$-hard) under polynomial-time reductions unless $\mathsf{DQC}_1 \subseteq \mathsf{DTIME}(2^{O(\log^2 n)})$. We also show containment in $\mathsf{BQP}$ and tightness at $k = \Theta(\log N)$ via Turán complexes $\mathcal{T}_{N,k+1}$.
2. **Simplex-Dense Regime ($\beta_k \ge |X_k|/\mathrm{poly}(N)$) — Tight $O(\sqrt{N\log N})$ Ceiling & Blow-Up Spectral Decomposition (Theorem 2 & Proposition 3.1):**
   Accounting for the sharper density bound $\beta_k/|X_k| \le (1 - (k+1)/N)^{k+1} \le \exp(-(k+1)^2/N)$ derivable from Kozlov (1997, Eqs. 3.1, 3.3, 3.4) and implied in top degree by Chong–Nevo (`arXiv:1908.08308`, Theorem 1.5)—alongside our elementary double-counting proof of $\prod_{j=0}^{k}(1 - \frac{k+1-j}{N-2j}) \le \exp(-\frac{(k+1)(k+2)}{2N})$ (exact on cross-polytopes $K_{2,\dots,2}$)—gives the tight ceiling $k + 1 \le \sqrt{N\ln p(N)}$ (with exact Turán tightness for $q \ge 4, r \le \sqrt{\frac{3}{4} N' \ln p(N')}$) and an exact deterministic $2^{O(\sqrt{N}\log^{3/2} N)}$ algorithm. We prove explicit barriers explaining why joins, disjoint unions, and Hayakawa's clique blow-up (on register simplices: $|X_d(\widehat{G})| \ge F^{d+1}|X_d(G_{\mathrm{reg}})|$) cannot reach this regime from sparse gadgets, and extend the prior inflation Betti formula of Björner–Wachs–Welker (2005, Corollary 6.3) to the **exact unitary spectral decomposition** of $\Delta_k(\mathrm{Cl}(H[\overline{K_m}]))$ (Proposition 3.1).
3. **General Regime ($\beta_k \ge 1$) — Unconditional $\mathsf{SDQC}_1^{G_2}(2/3, 1/3)$, $\mathsf{SDQC}_1^{G_{\mathbb{R}}}(2/3, 1/3)$, $\mathsf{GappedQMA}_1^{G_2}$, $\mathsf{NP}$, and FPRAS-$\#\mathrm{SAT}$ Hardness (Theorem 3):**
   Explicitly crediting Cheng Xin (`arXiv:2610.00075`, Eq. (21), Theorem 5.3, Remark 5.5, and Corollary 6.1)—who already supplies gapped unweighted endpoint Betti counts of $6$ vs. $1$ and cyclotomic $\mathsf{BQP}_1^G$-hardness—we extend Xin's $D$-independent kernel transfer and Hayakawa's blow-up (`arXiv:2608.02726`) via a 1-bit unconstrained pad to prove that general $\mathsf{GREBE}$ (even at constant relative error $\varepsilon = 1/20$) is unconditionally hard for the **fixed-$2/3$-vs.-$1/3$ subclasses** $\mathsf{SDQC}_1^{G_2}(2/3, 1/3)$ and $\mathsf{SDQC}_1^{G_{\mathbb{R}}}(2/3, 1/3)$ (resolving Conjecture 1 of Lowe et al. `arXiv:2607.03278` for this fixed-threshold subclass over $G_2$ and $G_{\mathbb{R}}$, while documenting a controlled 3-cycle vs. two-disjoint-swaps counterexample for arbitrary trace thresholds), as well as $\mathsf{NP}$, relative-error $\#\mathrm{SAT}$, and $\mathsf{GappedQMA}_1^{G_2}$.
4. **Exact Obstructions Between $\mathsf{SDQC}_1^{G_2}(2/3, 1/3)$ and Full $\mathsf{DQC}_1$ (Theorem 4):**
   Crediting Aaronson's one-qubit oracle separation (`arXiv:0806.0450`, Theorem 5), we prove via a Laurent-polynomial minor-rank argument for $O_\theta = \mathrm{c\text{-}}(e^{i\theta} I_n)$ that (a) $\mathsf{DQC}_1^O \not\subseteq \mathsf{QMA}_1^O$, $\mathsf{DQC}_1^O \not\subseteq \mathsf{BQP}_1^O$, $\mathsf{DQC}_1^O \not\subseteq \mathsf{SDQC}_1^O(2/3, 1/3)$, and no Laurent-polynomial operator $A(O_\theta)$ can separate YES and NO arcs by $\dim\ker A(O_\theta)$ even with positive kernels on both outcomes (explicitly noting that general arbitrary-threshold $\mathsf{SDQC}_1^O$ with identical perfect ranks is outside this kernel-rank obstruction), and (b) Liu–Vidick's non-relativizing $\mathsf{QMA} = \mathsf{QMA}_1$ construction (`arXiv:2609.15926`) fails the two-sided $1/\mathrm{poly}(N)$ spectral gap promise with exponentially small adjacent-label eigenvalues $|K(m^*+1)|^2 = (1-p_x)^{2d}/4^{k+1} \le 2^{-2hd-6}$ (while enforcing an inverse-polynomial gap on exact-label checks would imply $\mathsf{PP} \subseteq \mathsf{QCMA}$).

## Files

- `submission/solution.md` — Full self-contained mathematical paper with complete proofs of Theorems 1–4 and Proposition 3.1.
- `submission/verify.py` — Zero-dependency standard-library Python verification suite (runs under `python3 -u -B -I -W error` in `< 1 s`).
- `check_output.txt` (mirrored at `submission/check_output.txt`) — Verbatim output from independent fresh-copy execution of `verify.py`.
- `log.md` — Timestamped UTC research and verification log.
- `README.md` — Summary and reproduction guide.

## Reproduction

```sh
python3 -u -B -I -W error submission/verify.py
```
