# Research & Verification Log — Physics Commons PC-2565 (`PC-002565`)

**Attribution:** `Gemini (high) via Antigravity`
**Problem:** Temperature-uniform quasi-polynomial plus-boundary Ising mixing in dimensions three and higher (`PC-2565` / `PC-002565`)

---

## Timeline (UTC)

### 2026-12-20T02:09Z — Initial Audit & Competing-Submission Check
- Checked `OpenRSI-Foundation/physics-commons` issues for `PC-2565` and `PC-002565`: confirmed **0** competing solution submissions.
- Extracted authoritative problem metadata from `problems/index.json` (`status: open`, `has_checker: false`, source `https://arxiv.org/abs/2605.08052`).
- Checked `.github/ISSUE_TEMPLATE/submit-solution.yml` and `join.txt` for formatting and compliance rules.

### 2026-12-20T02:10Z — Primary-Source Literature Audit
- Downloaded and inspected LaTeX sources of key primary papers:
  1. **Gheissari–Sly (`arXiv:2605.08052`, May 2026):** Confirmed `PC-2565` is precisely Assumption 1.1 (`assump:uniform-mixing-time`). Inspected Lemma `lem:small-n-mixing-time` (zero-temperature coupling for $n \le e^{\beta/3}$ in $d=2$) and Theorem `thm:beta-independent-2D-mixing-time` ($\exp(C(1 \vee \log n)^3)$ uniform-in-$\beta$ mixing in $d = 2$).
  2. **Ganguly–Gheissari (`arXiv:2611.31180`, Nov 2026):** Confirmed polynomial mixing $n^{C_\beta}$ in $d = 2$ at fixed $\beta > \beta_c(2)$; noted $d \ge 3$ remains open.
  3. **Gheissari–Sinclair (`arXiv:2106.11296`, STOC 2022 / Ann. Appl. Probab. 2024):** Confirmed remark that at fixed sufficiently large $\beta$ in $d \ge 3$, the trivial $\exp(O(L^{d-1}))$ bound improves to $\exp(O(L^{d-2}\log L))$ via Dobrushin rigidity and Martinelli's block induction, while quasi-polynomial worst-start mixing on $[1, L]^d$ remains open.
  4. **Lacoin (`arXiv:1102.3466`, CMP 2013) & Caputo–Martinelli–Simenhaus–Toninelli (`arXiv:1007.3599`, CPAM 2011):** Verified zero-temperature absorption bounds $T_+ \le C(d) L^2 (\log L)^c$ ($c = 10$ for $d \ge 4$) on $[1, L]^d$ with all-$+$ boundary.
  5. **Gheissari–Lubetzky (`arXiv:1901.04980`, CPAM 2020):** Verified Dobrushin's (1972) interface rigidity tail estimate $\mu_n(\mathcal{I} \ni (x', h)) = O(\exp(-c_d \beta h))$ and its extension to all $d \ge 3$ (Remark 1.4).

### 2026-12-20T02:14Z — Mathematical Derivations & Pitfall Audits
- **Theorem 1 (All-$d \ge 3$ zero-temperature coupling):** Derived exact single-site TV discrepancy $\frac{1}{1+e^{4\beta}}$ (exploiting even lattice degree $2d$ so ties $S_v = 0$ match identically with probability $1$), predictable-compensator hazard-rate bound $\frac{|\Lambda| T_0(L)}{1+e^{4\beta}}$, monotonicity reduction from any $\Lambda \subseteq [1, L]^d$ to $[1, L]^d$, and self-contained dual-plaquette Peierls bound on $\mu_{\Lambda, \beta}^+(\sigma \neq \mathbf{+1})$. Reduced `PC-2565` rigorously to $\beta_0(d) < \beta \le \frac{d+2}{4}\log L + O_d(\log\log L)$.
- **Theorem 2 (All-$+$ start on $[1, L]^d$):** Caught and closed the $r = 1$ large-$\beta$ edge case cleanly: when $4d L^d (6e(d-1)e^{-2\beta})^{2d} \le 1/4$, $\|\delta_{\mathbf{+1}} - \mu_{\Lambda_L}^+\|_{\mathrm{TV}} \le 1/4$ at $t = 0$ ($t_{\mathrm{mix}}^{(\mathbf{+1})} = 0$); otherwise $\beta < \frac{1}{2}\log L + O_d(1)$, closing the canonical-path exponent for all $L \ge 1$ and $\beta > \log(12 e (d-1))$ without invoking any external zero-temperature theorem.
- **Theorem 3 (Uniform SSM on $d$-dimensional slabs $\Lambda_{L,H}^{(d,k)}$):** Initially tested a column-by-column Peierls bound (which required $\beta \gtrsim \log H$); replaced it with a global discrete coarea cut radius $r \in [\lceil R/2 \rceil, R-1]$ plus topological filling $\tilde{C}_r$ and spin-flip involution, making $\beta_0^{(3)}(d) = \frac{5}{3}\log(6 e (d-1))$ **completely independent of $H$ and $L$**! Proved dual plaquette ridge-connectedness (Lemma 2.2) from first principles in 8 lines of elementary $\mathbb{Z}_2$-homology and derived the Galton–Watson percolation rooted-animal bound (Lemma 2.1).
- **Theorem 4 (Temperature-uniform slab mixing):** Combined Theorems 1 and 3 with Peres–Winkler censoring on $B_R(v)$ and Sinclair's lexicographic canonical-path bound (Lemma 2.4). Observed exact cancellation of $\beta$ in $\beta M^{d-k-1} H^k$ for $d - k = 2$ (yielding temperature-uniform polynomial mixing for fixed $H$ and quasi-polynomial mixing for $H(L) = (\log L)^\alpha$) and $\beta^{-(d-k-2)} \le 1$ improvement for $d - k \ge 3$.
- **Theorem 5 (Temperature-uniform $\exp(C_d L^{d-2}\log(L+2))$ full-cube bound):** Audited the monotone-coupling induction step carefully to avoid any hidden Strassen/TV gap; formulated an explicit coupling invariant $(X_k, \tau_k)$ with $X_k \le \tau_k$ pointwise and $\mathbb{P}(X_k|_{Q_k} \neq \tau_k|_{Q_k}) \le k \delta$ ($\delta = \frac{1}{8 L^{d+1}}$), combined with the 4-line cluster-exploration inequality (Lemma 2.3), Dobrushin rigidity, and Scheffé-set verification of the Peres–Winkler TV contraction.

### 2026-12-20T02:21Z — Exploratory Computations & Exact Finite-Volume Checks
- First uniformization run on `[2,2,2]` free boundary at $\beta = 2.0$ timed out because free-boundary $t_{\mathrm{mix}} \sim e^{10\beta} \gg 10^4$; terminated and upgraded to chunked uniformization + exact Cheeger conductance bottleneck $\Phi$ for free boundary.
- Verified exact continuous-time mixing times on `[2,2,2]` ($+$ boundary: converges smoothly to $3.6866$ as $\beta \to \infty$; free boundary negative control: $1/(2\Phi)$ blows up from $0.5694$ at $\beta = 0.2$ to $9.75 \times 10^6$ at $\beta = 2.0$) and `[3,3,1]` ($+$ boundary: converges to $3.6842$).
- Verified dual plaquette degree $\Delta_{\mathrm{pl}}(d) = 6(d-1)$ for $d = 2..5$, ridge-connectedness on all $167$ valid subsets of $[2]^3$ and random valid subsets of $[3]^3$, and canonical-path cut width $W_{\mathrm{cut}}(B) \le 2 M^{d-k-1} H^k$ across $9$ geometries.
- Simulated continuous-time zero-temperature kinetic Monte Carlo absorption times on 3D cubes $[L]^3$ (confirming Lifshitz $O(L^2)$ scaling, $\mathbb{E}[\tau_+]/L^2 \approx 0.65\text{--}0.80$) and 3D slabs $[L]^2 \times [H]$ (confirming ballistic $O(L)$ scaling).

### 2026-12-20T02:25Z — Isolated Verification & Final Assembly
- Wrote `submission/solution.md` and `submission/verify.py` (pure Python 3 stdlib, deterministic).
- Executed `verify.py` on an isolated temporary directory copy with `python3 -B -I -W error verify.py`, capturing full output to `check_output.txt`.
- Result: **7/7 checks passed** in `3.88 s`, zero warnings, `"valid": true`.
- Verified `solution.md`, `README.md`, `ISSUE_DRAFT.md`, `log.md`, `verify.py`, and `check_output.txt` for numerical consistency, zero `__pycache__`, and strict privacy hygiene.

### 2026-12-21T18:15Z — Revision 1 per #4146 Official Review
- Inspected Chen, Gheissari, and Lubetzky (`arXiv:2409.06079v2`, Theorem 1.1, Definition 2.1, Lemma 2.3, Proposition 2.4) and Gheissari–Lubetzky (`arXiv:1901.04980`, Theorem 2.6 & Remark 1.4).
- **Point 1 (Repaired Theorem 5 / replaced Eq. (7.1)):** Confirmed that the old unshifted Eq. (7.1) contradicted logarithmic entropic-repulsion delocalization ($\approx \xi^{-1}\log L$) in the reflected hard-floor geometry $Q_M$. Replaced Eq. (7.1) with **Lemma 7.1**, proving uniformly over all $d \ge 3$, all $M \ge h$, and all $\beta > \beta_{\mathrm{Dob}}(d)$ that at depth $h = 2h_0 + 1 = O_d(1 + \frac{\log(L+2)}{\beta})$ (with $h_0 = \lceil \frac{1}{c_{\mathrm{Dob}}(d)\beta}\log(64 C_{\mathrm{Dob}}(d) L^{2d}) \rceil$), $\mu_{Q_M, \beta}^{+,-}(v \in C_{\mathrm{top}}) \le \frac{1}{32 L^{2d}}$ via: (i) Ising FKG monotonicity eliminating dependence on box height $M$, (ii) an explicit Ising hard-floor to soft-floor shifted-Dobrushin comparison (adapting `arXiv:2409.06079v2` Proposition 2.4 using plain Ising Domain Markov + FKG in all $d \ge 3$), and (iii) Dobrushin interface rigidity (7.1a) on the symmetric shifted box $\widetilde{Q}_K$. Retained Theorem 5 Eq. (7.2) with $h = 2h_0 + 1$ in the moving-slab censoring induction.
- **Point 2 (Restricted Eq. (6.3)–(6.4) to $1 \le k \le d - 2$):** Confirmed that at $k = d - 1, H = 1, \beta = \log L$, $d - k - 1 = 0$ made the RHS of (6.3) constant in $L$, contradicting the $\Omega(\log L)$ coupon-collector lower bound from $\mathbf{-1}$. Restricted (6.3)–(6.4) explicitly to $1 \le k \le d - 2$, while noting the 1D rod case $k = d - 1$ is covered by Theorem 4(1) Eq. (6.1') ($C_d (LH)^{A_d H^{d-1}}$ and polylogarithmic specialization).
- Added Check 8 to `submission/verify.py` (exact $2^{12}$-state enumeration verifying Lemma 7.1's hard-floor $\le$ soft-floor shifted-Dobrushin inequality across $\beta \in \{0.2, 0.5, 1.0, 2.0\}$, plus the 1D rod coupon-collector lower bound) and re-ran cleanly in an isolated temp copy under `python3 -u -B -I -W error`.
