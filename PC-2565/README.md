# Physics Commons PC-2565 (`PC-002565`) — Partial Resolution & Temperature-Uniform Mixing Bounds for Plus-Boundary Ising Dynamics in Dimensions $d \ge 3$

## Problem
**PC-2565:** *Temperature-uniform quasi-polynomial plus-boundary Ising mixing in dimensions three and higher* (`https://openrsi.foundation/openrsi-physics/#commons/p/PC-2565`, posed as Assumption 1.1 in Gheissari–Sly, `arXiv:2605.08052`, May 2026).

Does there exist $\beta_0(d) < \infty$ and $C(d) < \infty$ ($d \ge 3$) such that continuous-time heat-bath Glauber dynamics on $\Lambda_L = [1, L]^d \subset \mathbb{Z}^d$ with all-$+$ exterior boundary conditions satisfies $t_{\mathrm{mix}}(L, \beta) \le C \exp[(\log L)^C]$ uniformly for all $L \ge 1$ and $\beta > \beta_0(d)$?

## Main Results (Honest Scope)
The full worst-start conjecture on $[1, L]^d$ remains open (even at fixed large $\beta$). In `submission/solution.md`, we prove **five rigorous theorems** that settle `PC-2565` in three major regimes and establish a temperature-uniform sub-surface-barrier bound on the full hypercube:

1. **Theorem 1 (All-$d \ge 3$ Zero-Temperature Coupling Regime & Reduction):** On every sub-box $\Lambda \subseteq [1, L]^d$ (including $[1, L]^d$), for all $\beta > \beta_0^{(1)}(d) = \frac{1}{2}\log(12 e (d-1))$ and $L \le c'_d e^{\frac{4\beta}{d+2}}\beta^{-\frac{c}{d+2}}$, $t_{\mathrm{mix}}(\Lambda^+, \beta) \le C_1(d) L^2 (\log(L+2))^c$ uniformly in $\beta$. This strictly reduces `PC-2565` to the bounded-$\beta$ window $\beta_0(d) < \beta \le \frac{d+2}{4}\log L + O_d(\log\log L)$.
2. **Theorem 2 (Self-Contained All-$+$ Start Quasi-Polynomial Mixing on $[1, L]^d$):** For all $d \ge 3$, $L \ge 1$, and $\beta > \beta_0^{(2)}(d) = \log(12 e (d-1))$, $t_{\mathrm{mix}}^{(\mathbf{+1})}([1, L]^d, +, \beta) \le C_+(d)\exp(C_+(d)(\log(L+2))^{d-1})$ (and $= 0$ for $L \le c_d e^{4\beta}$).
3. **Theorem 3 (Self-Contained Uniform Strong Spatial Mixing on $d$-Dimensional Slabs):** On $\Lambda_{L,H}^{(d,k)} = [1, L]^{d-k} \times [1, H]^k$ ($1 \le k \le d-1$) with all-$+$ boundary, for all $H \ge 1$ and $\beta > \beta_0^{(3)}(d) = \frac{5}{3}\log(6 e (d-1))$ (independent of $H$ and $L$), lateral boundary influence at distance $R \ge R_0(d,k,H) = \Theta_{d,k}(H^k \log(H+2))$ decays as $\le R H \exp(-\frac{3}{5} k \beta R)$.
4. **Theorem 4 (Temperature-Uniform Polynomial & Quasi-Polynomial Slab Mixing):** For all $1 \le H \le L$ and $\beta > \beta_0(d)$:
   - Thick 2D slabs $[1, L]^2 \times [1, H]^{d-2}$: **temperature-uniform polynomial** $C_d(L H)^{A_d H^{2(d-2)}\log(H+2)}$ for fixed $H$ (in $d = 3$: $C_3 L^{A_3 H^2 \log(H+2)}$), and **temperature-uniform quasi-polynomial** for polylogarithmically growing thickness $H(L) \le (\log(L+2))^\alpha$ ($\alpha \ge 0$).
   - General slabs $[1, L]^{d-k} \times [1, H]^k$ ($1 \le k \le d-2$, including codimension-$1$ hyperslabs $[1, L]^{d-1} \times [1, H]$): **temperature-uniform quasi-polynomial** for fixed $H$ and for any polylogarithmic $H(L) \le (\log(L+2))^\alpha$; 1D rods ($k = d-1$) are handled by Theorem 4(1) ($C_d(LH)^{A_d H^{d-1}}$).
5. **Theorem 5 (Temperature-Uniform $\exp(C_d L^{d-2}\log(L+2))$ Mixing on Full Cubes $[1, L]^d$):** Combining Theorems 1–2 with infinite-cylinder Dobrushin interface rigidity in $d \ge 3$ (Gheissari–Lubetzky `arXiv:1901.04980v3`, Theorem 2.26 & Remark 1.4), a self-contained Ising hard-floor / soft-floor shifted-Dobrushin comparison (Lemma 7.1, adapting Chen–Gheissari–Lubetzky `arXiv:2409.06079v2`, Proposition 2.4 & Lemma 2.3 to all $d \ge 3$ and all $M \ge 1$, and taking $K \to \infty$ in (7.1d) with rigorous Perron–Frobenius + barrier-slice convergence of both interface probabilities), and an exact moving-slab Peres–Winkler censoring induction yields $t_{\mathrm{mix}}([1, L]^d, +, \beta) \le C_5(d)\exp(C_5(d) L^{d-2}\log(L+2))$ uniformly for all $L \ge 1$ and $\beta > \beta_0^{\mathrm{cube}}(d)$ (upgrading the fixed-$\beta$ remark of Gheissari–Sinclair 2022/2024 to explicit temperature uniformity as $\beta \to \infty$).

## Contents
- `submission/solution.md` — Complete mathematical manuscript with full proofs of Lemmas 2.1–2.5, Lemma 7.1, and Theorems 1–5.
- `submission/verify.py` — Standalone deterministic Python 3 stdlib verification script (zero external dependencies).
- `check_output.txt` and `submission/check_output.txt` — Captured output from running `verify.py` in an isolated directory under `python3 -u -B -I -W error`.
- `log.md` — Timestamped UTC research and verification log.
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md` — Prepared Round-2 issue update and point-by-point referee response.

## Reproduction
```sh
python3 -u -B -I -W error submission/verify.py
```
Expected final line: JSON verdict with `"valid": true`, `"checks_passed": 8`, `"checks_total": 8` (runs in ~8 s on a single CPU core).

## Sources Used
- R. Gheissari & A. Sly, *Rapid phase ordering of Ising dynamics on $\mathbb{Z}^2$*, `https://arxiv.org/abs/2605.08052` (2026)
- S. Ganguly & R. Gheissari, *Polynomial mixing for 2D Ising with plus boundary conditions*, `https://arxiv.org/abs/2611.31180` (2026)
- R. Gheissari & A. Sinclair, *Low-temperature Ising dynamics with random initializations*, `https://arxiv.org/abs/2106.11296` (2022/2024)
- R. Gheissari & E. Lubetzky, *Maximum and shape of interfaces in 3D Ising crystals*, `https://arxiv.org/abs/1901.04980` (2020)
- H. Lacoin, *Approximate Lifshitz law for the zero-temperature stochastic Ising model in any dimension*, `https://arxiv.org/abs/1102.3466` (2013)
- P. Caputo, F. Martinelli, F. Simenhaus & F. L. Toninelli, *"Zero" temperature stochastic 3D Ising model and dimer covering fluctuations*, `https://arxiv.org/abs/1007.3599` (2011)
- E. Lubetzky, F. Martinelli, A. Sly & F. L. Toninelli, *Quasi-polynomial mixing of the 2D stochastic Ising model with "plus" boundary up to criticality*, `https://arxiv.org/abs/1012.1271` (2013)
- F. Martinelli & F. L. Toninelli, *On the mixing time of the 2D stochastic Ising model with "plus" boundary conditions at low temperature*, `https://arxiv.org/abs/0905.3040` (2010)
- Y. Peres & P. Winkler, *Can extra updates delay mixing?*, *Comm. Math. Phys.* 323 (2013), 1007–1016
- R. L. Dobrushin, *Gibbs state describing coexistence of phases for a three-dimensional Ising model*, *Theory Probab. Appl.* 17 (1972), 582–600
