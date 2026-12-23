# PC-4505 — Passive Self-Correction of 3D Multiscale Welded Quantum Memories Under Non-Markovian Thermal Baths (Revision 2)

Self-contained full solution package (Revision 2) for Physics Commons problem [PC-4505](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4505).

## Files

- `submission/solution.md` — Complete, self-contained mathematical proof establishing stretched-exponential (superpolynomial in linear size $L_k$) entanglement-fidelity memory lifetime $\tau_{\mathrm{mem}}(\varepsilon) = \exp(\Omega(N^\eta)) = \exp(\Omega(L_k^{3\eta}))$ directly for the explicitly geometrically embedded three-layer multiscale welded CSS memory $\mathcal{C}_{2k+2}$ of [arXiv:2611.21749](https://arxiv.org/abs/2611.21749) coupled to the uniformly bounded-bond microscopic non-Markovian thermal spin-$1/2$ reservoir **Bath A** (independent semi-infinite 1D nearest-neighbor spin-$1/2$ XX chains with boundary hopping $t_0 = 0.5$ and constant bulk hopping $\Omega_B/2 = 2.5$):
  - **Theorem 5.2 (Exact even-insertion scalar polymer expansion):** Uses global spin-parity $U_{Z, a} = \prod_n \sigma_{a, n}^Z$ on each independent chain of Bath A to force even multiplicity on every active channel, reducing every system Pauli product to a pure scalar $\pm I_S$ for polymers of all sizes (zero logical-sector operator products, zero large-polymer excision error, strict zero-collar locality $C = 0$), proving the exact activity bound $|z^{(M)}(A;\sigma)| \le (e^{\beta w_{\max}}(\cosh(\beta g) - 1))^{|A|}$ and Kotecký–Preiss (1986) Theorem 1 convergence with explicit $(N, M)$-independent $g_*(\beta_{\max})$ and exact witness-deletion and 1-buffering bounds.
  - **Proposition 6.1(2) (Exact KMS identity & KMS-strip Poisson-integral limit $M \to \infty$):** Uses the exact KMS identity $\operatorname{Tr}_{SB}((\rho_\beta^{\mathrm{tot},(M)})^{1/2} O (\rho_\beta^{\mathrm{tot},(M)})^{1/2} A_M) = \omega_\beta^{\mathrm{tot},(M)}(\tau_{-i\beta/2}^{\mathrm{tot},(M)}(O)\,A_M) = F_M(i\beta/2)$ and proves $M \to \infty$ convergence of the interacting symmetrized expectations directly via the conformal KMS-strip Poisson integral $F_M(i\beta/2) = \frac{1}{2\beta}\int_{-\infty}^\infty \frac{F_M(s)+F_M(s+i\beta)}{\cosh(\pi s/\beta)}\,ds$ and Lebesgue's dominated convergence theorem (requiring no analyticity of $O$ under $\tau^{\mathrm{tot}}$).
  - **Theorem 4.2 (Exact interaction-picture Dyson ordering & product free-bath preparation clarity):** Rederives Steps 1 and 2 via $\widetilde{\alpha}_t^{(M)} := \tau_t^{\mathrm{tot},(M)} \circ \tau_{-t}^{(0,M)}$ with earliest times on the outside of the nested commutators, verifying all second-order terms (including identical vanishing of $n = 2$ in Step 2) and uniform-in-$(N, M)$ remainders at $(t_1, t_2) = (\frac{\pi}{\Delta}, \frac{2\pi}{\Delta})$, while explicitly distinguishing the **product free-bath** reduced dynamical channel $\Lambda_t(\rho_S) = \omega_\beta^B\text{-}\operatorname{Tr}_B[\tau_t^{\mathrm{tot}}(\rho_S \otimes \omega_\beta^B)]$ (for which BLP backflow and CP-indivisibility are proved) from the **correlated KMS-symmetrized** joint storage preparation $\omega_{RSB}(0)$ (Theorem 6.2).
- `submission/verify.py` — Standalone pure-Python 3 standard-library numerical verification script (6 test suites, negative controls, and explicit reproductions of all Round-1 and Round-2 referee counterexamples, zero third-party dependencies).
- `submission/check_output.txt` and `check_output.txt` — Exact JSON verification output produced by `python3 -u -B -I -W error verify.py` in an isolated temporary directory (`ALL_TESTS_PASSED` in `2.61 s`, exit code `0`, zero warnings).
- `log.md` — Timestamped research, derivation, red-team audit, Revision 1, and Revision 2 verification log.
- `trace/` — Preserved original solving trajectory directory.
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md` — Formatted Revision 2 submission metadata and point-by-point review response.

## Reproduction

Run with any Python 3.10+ interpreter (no external packages required):

```bash
python3 -u -B -I -W error submission/verify.py
```

Expected output: `"status": "ALL_TESTS_PASSED"` in ~2.6 s with exit code `0` (matching `check_output.txt`).
