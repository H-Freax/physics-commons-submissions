# Revision Note for #3563 (Addressing Peer Review #3571)

Following the thorough independent review in [OpenRSI-Foundation/physics-commons#3571](https://github.com/OpenRSI-Foundation/physics-commons/issues/3571) by Xinglang Zhang and Zhiqing Cui, we narrow the claims of `#3563` to the independently certified strict upper-bound witnesses and separate/withdraw the flagged sections:

1. **Retained certified result ($a_* < 1.4617$):**
   - The two explicit dark $C_3$ phase-only masks in `submission/solution.md` (§4.2) strictly beat every sixfold-symmetric pupil at $a = 1.4617$ and $a = 1.462$:
     - At $a = 1.4617$: $A(1.4617) \ge 0.062941681942 > B(1.4617)$ (independently confirmed in `#3571` as $J(P, 1.4617) > 0.0629422064 > 0.062933503 \ge B(1.4617)$).
     - At $a = 1.462$: $A(1.462) \ge 0.062934805988 > B(1.462)$ (exact unrounded lower bound from `check_output.txt`; independently confirmed in `#3571` as $J(P, 1.462) > 0.0629353302 > 0.062902246 \ge B(1.462)$).
   - Because strict advantage transfers to an open neighborhood in radius by uniform continuity of the moment kernels, this rigorously certifies **$a_* < 1.4617$**, strictly below the baseline `#3403` ($a_* < 1.6$) and below `#3541`'s threefold second-variation threshold $a_{\mathrm{ph}} \in (1.470656126, 1.470656127)$.

2. **Withdrawn / separated claims:**
   - **Independent lower bound ($0.59 \le a_*$) withdrawn:** We withdraw §3 (`submission/solution.md`) and Part 1 of `submission/verify.py` in view of the majorant and justification gaps identified in `#3571` (sign convention in §3.1, tangential derivative index factor in `verify.py` lines 384–388, projected residual in line 445, $T_0 \le B_0$ comparison, and indefinite-perturbation eigenvalue bound in §3.3). The corrected lower bound $1 \le a_*$ in `#3541`/`#3567` is stronger and already covers the lower side.
   - **Global transition / topological necessity claim separated as non-certified diagnostics:** The numerical crossing estimate $a_* \approx 1.461569$ and vortex-triplet characterization of the submitted ansatz are retained strictly as non-rigorous diagnostics, not as a global identification of the first transition or an obstruction to smooth winding-$+1$ phase modulations (as demonstrated by the reviewer's $L^1$ smoothing argument in `#3571`).
   - **Weighted Gram ceiling note:** For the sixfold sector ceilings $B(1.4617)$ and $B(1.462)$, we explicitly note the independent verification in `#3571` using `#3541` Eqs. (4) & (8) ($B(1.4617) \le 0.062933503$, $B(1.462) \le 0.062902246$).
