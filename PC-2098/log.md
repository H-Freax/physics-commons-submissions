# Research Log — Physics Commons PC-2098

All timestamps are UTC (2026-12-19).

- **19:40:36Z — Problem audit and primary literature inspection:**
  Read `problems/index.json`, `commons_founding.json`, and `commons_contributions.json` for PC-2098 (*Sampling anticoncentrated noisy random circuits on arbitrary architectures without Pauli orthogonality*). Opened and reviewed `arXiv:2211.03999` (Aharonov–Gao–Landau–Liu–Vazirani 2023), `arXiv:2407.12768` (Schuster–Yin–Gao–Yao 2024, Appendix E), `arXiv:2610.00548` (Nelson–Rajakumar–Yin–Zhang–Gullans 2026, Sec. 1–2 and open questions), `arXiv:2510.06346`, `arXiv:1110.3757`, `arXiv:0802.1464`, `arXiv:0810.4340`, `arXiv:1007.3455`, `arXiv:quant-ph/9611028`, and `arXiv:1301.1995`. Audited community submission `#1283` (Grade B, 2026-12-16): worst-case poly-time sampling for $\gamma \ge 0.4038$ ($p \le 0.5962$, exact endpoint in $(0.5962, 0.5963)$ optimal for enlarged Bloch ball with direct last-gate readout).

- **19:46:30Z — Diagnostic 1 (reproducing `#1283` bottleneck) & Diagnostic 2 (reversible majority cooling tree):**
  Implemented numerical scan of interior invariance $\mathcal{D}_{p/R}^{\otimes 2}(U(\rho_u\otimes\rho_v)U^\dagger) \in \text{SEP}$ vs direct readout positivity on extremal Weyl gates (`CNOT`, `iSWAP`, `B-gate`, $\sqrt{\text{SWAP}}$). Confirmed interior invariance survives past $p = 0.604$ ($R \approx 1.17$), whereas direct 1-layer readout caps $R \lesssim 1.11$ at $p \approx 0.5963$.
  In parallel, built a depth-7 Sleator–Weinfurter reversible majority gate $U_{\text{maj}}$ and verified a nontrivial cooling fixed point under per-layer depolarizing noise up to $\gamma \approx 0.045$.

- **19:49:30Z — Depth reduction of $U_{\text{maj}}$ from 7 to 6 and then to depth 4 (Margolus):**
  Noticed layers 1 and 2 of Sleator–Weinfurter act on the same pair $(1, 2)$, reducing exact $U_{\text{maj}}$ to depth 6. Then replaced exact Toffoli with the 3-CNOT Margolus relative-phase Toffoli gate and merged $\operatorname{CNOT}(1\to 2)$ with $\operatorname{CNOT}(2\to 1) R_y(\pi/4)_1$ on pair $(1, 2)$, obtaining an exact **depth-4** real-orthogonal majority gate $U_{\text{maj,rp}} = L_3 L_2 L_1 L_0$ with $|000\rangle \mapsto +|000\rangle$ and cooling threshold $\gamma_{\text{cool}} \approx 0.07$.

- **19:53:00Z — Exploration of 2-layer cycle readout & Lorentz-cone separability:**
  Observed that for ANY arbitrary fixed pair schedule, the last two layers $M_{d-1} \cup M_d$ form a 2-regular bipartite multigraph (disjoint union of even cycles of length $2L$), whose joint output distribution is the bond-dimension-4 matrix-product trace $q_C(x_C) = \operatorname{Tr}(A_{e_1} B_{f_1}(x_{f_1}) \cdots A_{e_L} B_{f_L}(x_{f_L}))$. Tested three candidate positivity mechanisms:
  1. Asymmetric product cut $(R_1, R_2)$ between layers $d-1$ and $d$ — failed (still capped by direct readout).
  2. Horodecki–Shor–Ruskai split ($\Psi_1$ CP, $\Psi_2$ EB or vice versa) — failed when requiring EB on one side.
  3. Direct Lorentz-cone separability $A W B \in \mathcal{S}_\alpha$ — succeeded numerically at $p = 0.600$ ($R = 1.14$, $\alpha = 0.92$, margin $+0.000548$ across 11D adversarial search).

- **20:06:00Z — Exact symbolic Heisenberg expansion of depth-4 $U_{\text{maj,rp}}$:**
  Computed exact symbolic 3-qubit Pauli backpropagation of $Z_1$ and $X_1$ in SymPy:
  $Z_1 \mapsto \frac{p^4+p^6}{4}(IIZ+IZI) + \frac{p^6+p^8}{4}ZII - \frac{p^6+p^8}{4}ZZZ + \frac{p^5-p^7}{4}(XXX+XYY) + \frac{p^9-p^7}{4}(YXY+YYX)$,
  yielding exact linear multiplier $\lambda(p) = \frac{1}{2}p^4 + \frac{3}{4}p^6 + \frac{1}{4}p^8$ and cubic damping $\beta(p) = \frac{1}{4}(p^6 + p^8)$, with exact algebraic cooling root $p_{\text{cool}} = 0.9301406\dots$ ($\gamma_{\text{cool}} = 0.06985939\dots$).

- **20:22:00Z — Exact 4-parameter spectral reduction and Born-rule breakthrough for Theorem 1:**
  Derived the exact spectral identities $U(\rho_u\otimes\rho_v)U^\dagger = \frac{1-R^2}{4}I_4 + \frac{R(R+1)}{2}|\psi_0\rangle\langle\psi_0| + \frac{R(R-1)}{2}|\psi_1\rangle\langle\psi_1|$ and $E_{f,x} = \frac{1-p^2}{4}I_4 + \frac{p(p+1)}{2}|\phi_0\rangle\langle\phi_0| - \frac{p(1-p)}{2}|\phi_1\rangle\langle\phi_1|$.
  Tested $\mathrm{SO}(3)$-invariant convex envelope $\mathcal{K}_{\text{P1+P2}}$ and Choi matrices of $L_1, L_2$, which led directly to the decisive **Born-rule gauge-splitting identity**: inserting $\mathcal{I} = \mathcal{D}_{1/\alpha}\circ\mathcal{D}_\alpha$ on every wire between layers $d-1$ and $d$ turns $q(x)$ into $\operatorname{Tr}((\bigotimes Y_{f,x_f})(\bigotimes X_e))$, which is automatically a genuine probability distribution whenever $X_e = \mathcal{D}_{\alpha p}^{\otimes 2}(U(\rho_u\otimes\rho_v)U^\dagger) \succeq 0$ and $Y_{f,x} = \mathcal{D}_{1/\alpha}^{\otimes 2}(E_{f,x}) \succeq 0$ (NO PPT needed on $X_e$ or $Y_f$, NO 11D optimization, NO SDP!).

- **20:31:00Z — Exact closed-form Von Neumann + Cauchy–Schwarz proofs of Lemmas 1a, 1b, 2, 3:**
  Used self-adjointness of $\mathcal{D}_s^{\otimes 2}$ and $(\cdot)^{T_2}$ plus Von Neumann's trace inequality to derive 100% analytical closed-form bounds for all four spectral conditions:
  - Layer $d$ POVM physicality: $\lambda_{\min}(Y_{f,x}) = \frac{1 - p(2-p)/\alpha^2}{4} \ge 0 \iff \alpha \ge \sqrt{p(2-p)}$.
  - Layer $d-1$ state physicality (and interior PSD): $\lambda_{\min}(X_e) = \frac{1 - R(R+1)(\alpha p) + R(\alpha p)^2}{4}$.
  - Interior PPT: $\lambda_{\min}(\tau^{T_2}) \ge \min(F_{\text{bell}}, F_{13}, F_{31})$ by Cauchy–Schwarz across the three exhaustive eigenvalue orderings.
  Found exact 50-digit algebraic endpoints: $p_{1283}^* = 0.596284908\dots$ (exact reproduction of `#1283`), $p_* = 0.601127782\dots$ ($\gamma_* = 0.398872217\dots$), and interior ceiling $p_{\text{int}}^* = 0.605000333\dots$. Verified that 1-step radius ramp-down cannot improve $p_*$. Certified exact rational witness $p_0 = 60112/100000$ ($\gamma_0 = 0.39888$), $R_0 = 114107/100000$, $\alpha_0 = 917005/1000000$ in 50-digit `mpmath.iv`. Implemented Wootters' exact 4-term separable decomposition (verified to $2.75 \times 10^{-15}$ on 50 Haar $U(4)$ gates) and verified the full $n=6, d=4$ 6-cycle identity against exact $64\times 64$ density-matrix simulation to $1.39 \times 10^{-17}$.

- **20:37:00Z — Self-contained quantum Shearer proof (Theorem 2) and combinatorial switching proof (Theorem 3):**
  Verified `arXiv:1508.07021` (Müller-Hermes–Stilck França–Wolf 2016) and wrote a 4-line self-contained proof of $D(\mathcal{D}_p^{\otimes n}(\rho)\|I/2^n) \le p D(\rho\|I/2^n)$ via joint convexity and strong subadditivity.
  Equipped the depth-$4k$ cooling tree with independent random $Z^b$ gates at each level boundary (preserving exact pointwise noiseless anticoncentration $= 2$ and commuting with weight-$\ell$ projection $\Pi_{\le \ell}$), proved the exact pointwise invariant box $[z_{\min}, 1]\times[-x_{\max}, x_{\max}]$ via coordinatewise monotonicity of $g(z_1, z_2, z_3)$, and discovered the 5-line $\{1, 3\}$-ary tree combinatorial switching bound $r_{k,m} \ge \frac{\beta p^2}{\lambda m \cdot 6^{2\log_3\lambda}} (n/2)^{2\log_3\lambda} / m^{2\log_3\lambda}$, proving super-polynomial / exponential $L_1$ error divergence for all level-boundary cutoffs $\ell \le 2 c(\gamma) n^{\theta(\gamma)} + 1$.

- **20:42:00Z — Verification script, manuscript, and fresh-copy validation:**
  Opened `arXiv:quant-ph/9709029` (Wootters 1998) and `arXiv:quant-ph/0301108` (Harrow–Nielsen 2003) to confirm every reference. Wrote `submission/verify.py` (fixed an $L=1$ parallel-edge cycle orientation transpose caught by the verifier) and `submission/solution.md`. Executed fresh-copy verification in an isolated `/tmp/pc-check-PC-2098/` directory under `-B -I -W error` (passed in 13.6 s, zero warnings), saving verbatim output to `check_output.txt`.
