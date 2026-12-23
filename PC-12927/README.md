# Physics Commons PC-12927: Completeness of Abelian Anyon Data for Two-Dimensional Mixed Phases

## Overview

This directory contains a complete, independently verified partial resolution of **Physics Commons PC-12927** (*Completeness of Abelian anyon data for two-dimensional mixed phases*, [problem page](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12927)).

### Main Results

1. **Necessity ("Only If") Under Explicit Stability Hypotheses & Pure-Subgroup Core Classification (Theorem 1):**
   - Pullback necessity (Theorem 1A) stated with explicit product-ancilla stability **(A1)** and strong-string quotient closure **(A2)** (explicitly requiring closure of the **same** strong-string quotient under conjugated ribbons, endpoint equivalences, and superpolynomial $O(L^{-\infty})$ errors at polylogarithmic widths $O(\mathrm{polylog}(L))$), retained explicitly in the necessity corollary and qualified for Pauli/fixed-point ($O(1)$-depth) and Ogata settings, paired with the elementary retraction proof of the Abelian Core Equivalence Theorem (Theorem 1B, the pointed Abelian specialization of Wen et al. `arXiv:2612.02573`, Proposition D.2, resolving Ellison & Cheng `arXiv:2405.02390`, Sec. IV.C).
   - Exact **pure-subgroup criterion** (Theorem 1C): $K \le T_b(A)$ splits off as a decoupled factor iff $K$ is pure in $A$; a $p$-primary module $(A_p, \theta_p)$ is a core iff no nonzero $x \in T_b(A_p)$ of order $p^r$ satisfies $p^{r-1} x \notin p^r A_p$.
   - Minimal counterexample to naive divisibility ($T_b \subseteq pA_p$): $A = \mathbb{Z}_8 \oplus \mathbb{Z}_2$ with $\theta(xa+yb) = e^{2\pi i x^2/8}(-1)^{y^2+xy}$, where $T_b = \langle 2a+b \rangle \cong \mathbb{Z}_4 \not\subseteq 2A$ yet $\mathrm{core}(A,\theta) = (A,\theta) \not\cong A^{\min} = U(1)_4$ (ruling out any $\mathrm{polylog}(L)$-depth QLC from $(A, \theta)$ to $U(1)_4$ under (A1)–(A2)).
   - Exhaustive computational verification across all **102** isomorphism classes of finite quadratic modules of order $\le 8$ (**65** distinct cores, **5,253** pairs) plus an extended catalog up to order 32.

2. **Non-Chiral Modular Extensions, Pauli Subsystem Realizations & Analytic All-$L$ Constant-Depth Channels (Theorem 2):**
   - Explicit non-chiral ($c_- \equiv 0 \pmod 8$) hyperbolic modular extension $\mathcal{M}_{\mathrm{hyp}}(A, \theta)$ and algebraic double-order lift $\mathcal{M}_*(A, \theta) \subset \mathcal{D}(\widetilde{A})$ (with general lattice Pauli subsystem code realizations invoked from Ellison et al. `arXiv:2211.03798`, Sec. 6 & Ellison–Cheng `arXiv:2405.02390`, Sec. III.C / App. B).
   - **Constant-Depth Gauge-Dephasing Lemma (Theorem 2B):** Exact projection onto $\rho(\mathcal{S})$ in $O(1)$ depth for any state stabilized by $\mathcal{S} = C(\mathcal{G})$, independent of generator ordering; star centralizer on $Z$-type Paulis $C(\langle A_v^{\mathbb{Z}_m}\rangle) \cap \mathcal{P}_Z = \langle B_p^{\mathbb{Z}_m}, W_x^{\mathbb{Z}_m}, W_y^{\mathbb{Z}_m}\rangle$.
   - **Analytic all-$L$ ($L \ge 2$, $T^2$ and $S^2$) lattice proofs** of $C(\mathcal{G}_2) = \mathcal{S}_2$, logical-sector matching, explicit microscopic commuting-projector parent Hamiltonians ($H_{\mathrm{TC}(\mathbb{Z}_4)}$ and $H_{\mathcal{M}_2}$ with $\mathrm{GSD}=16$), maximal Pauli gauge noise, and depth-$O(1)$ locally correlated GGS purifications for: (i) arbitrary decoupled transparent-boson stacking/removal, (ii) the non-split surjection $\rho_f^{\mathrm{TC}(\mathbb{Z}_2),++} \to \rho_{(\mathbb{Z}_4^{(2)})}^{\mathrm{can},++}$ (plus a conditional criterion for general commuting-condensate surjections), and (iii) exact depth-1 on-site unitary + trace + $O(1)$-depth gauge-dephasing two-way channels $\rho_f^{\mathrm{TC}(\mathbb{Z}_2),++} \rightleftarrows \rho_{\mathrm{sVec}}^{U(1)_4 \boxtimes \overline{U(1)_4},++}$ between two distinct non-chiral (both Witt-trivial) parent modular extensions of $\mathrm{sVec}$, cross-checked via exact **Howell Normal Form** over $\mathbb{Z}_4, \mathbb{Z}_8$ in `verify.py`.

3. **Exact Logical Equivalence of Arbitrary-State Completeness with Open Pure-State Invertibility (Theorem 3):**
   - Rigorous proof that the "if" direction of PC-12927 for arbitrary states in the class, even restricted to pure states with trivial anyon data $A = \{1\}$, is **logically equivalent** to the open conjecture that every 2D bosonic gapped ground state with trivial superselection sectors is invertible under $\mathrm{polylog}(L)$-depth QLUCs, with explicit structural conversion hypotheses **(H1)–(H2)** stated in Theorem 3A(2).

4. **Sharp Boundary Conditions & Negative Controls (Theorem 4):**
   - Proof that on a torus $T^2$, the maximally mixed winding-sector classical loop gas $\rho_{\mathrm{loop}}^{\mathrm{mix}}$ satisfies GGS purification, zero local Rényi-1/2 correlations, and strong 1-form symmetry on contractible loops, yet cannot be prepared from $|0\rangle\langle 0|$ by any $\mathrm{polylog}(L)$-depth QLC—showing non-contractible loop definiteness (or restriction to $S^2/\mathbb{R}^2$) is indispensable.
   - Exact verification of the $Y$-decohered toric code Rényi-2 negative control and quantitative audit of the $E_8$ invertible trivialization and the bit-flip toric code window $(p_c^{\mathrm{RBIM}} \approx 0.109, p_c^{(2)} \approx 0.17820)$.

## Files

- `submission/solution.md` — Full mathematical proofs, constructions, and references.
- `submission/verify.py` — Standalone zero-dependency Python 3 verification script (with exact Howell Normal Form over $\mathbb{Z}_{2^k}$).
- `check_output.txt` and `submission/check_output.txt` — Verbatim output of `python3 -u -B -I -W error verify.py` run in a clean isolated directory (`PASS` in `5.78 s`).
- `log.md` — Timestamped UTC research trajectory.
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md` — Prepared Round-2 issue update and point-by-point referee response.

## Reproducing Verification

```sh
python3 -u -B -I -W error submission/verify.py
```

Expected runtime: ~6 seconds using only the Python 3 standard library.
