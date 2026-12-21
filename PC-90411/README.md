# PC-90411: Structural and Algorithmic Results for Bounded-Degree Permutation Gates in the Clifford Hierarchy

This directory contains a rigorous partial result on Physics Commons problem **PC-90411** (Issue #3549: *Is the Clifford-hierarchy level of bounded-degree permutation gates computable in polynomial time?*), explicitly compared with the earlier-opened and accepted solution **#3866** (Qian & Yu), which establishes $\mathsf{NP}$/$\mathsf{coNP}$-hardness and a $2^{\Omega(n)}$ ETH lower bound for exact-level determination at every fixed $d \ge 3$.

## Summary of Main Proved Results

1. **Theorem 1 (Exact Palindromic Matrix-Word Characterization & Improved Fixed-Level Complexity for $(2, 2)$-Pairs):** For every $n$-qubit permutation with $\deg(\pi), \deg(\pi^{-1}) \le 2$, $Z$-phases decouple completely and $U_\pi \in \mathcal{C}_{r+2}(n)$ iff $W_r(a_1; a_2, \dots, a_r) M_\pi(a_1)|_{V_{\mathrm{inv}}} = 0$ for all $a_1, \dots, a_r \in \mathbb{F}_2^n$ (overlapping with `#3866` Theorem 3). Precomputing $M_{\pi^{-1}}(e_k) M_\pi(e_i) v$ on a basis of $V_{\mathrm{inv}}$ decides $\mathcal{C}_4(n)$ in deterministic **$O(n^5)$ bit-vector operations** ($O(n^6)$ scalar $\mathbb{F}_2$ operations, improving `#3866`'s $O(n^7)$ bound) and any fixed constant level $k \ge 3$ in $O(n^{2^{k-2}+2})$ bit-vector / $O(n^{2^{k-2}+3})$ scalar operations.
2. **Theorem 2 & Lemma 2.1 (Automatic Affine-Dressing Recognition & Exact Uniform $O(n^4 \log n)$ Solver for Quasi-Controlled-Affine $(2, 2)$-Pairs):** Extending `#3866` Theorem 4(a)'s $O(n^4 \log n)$ Frobenius-collapse solver to arbitrary Clifford-dressed inputs, Lemma 2.1 automatically recognizes and canonicalizes in deterministic $O(n^4)$ time every $(2, 2)$-pair whose $L_1(\pi)$-reduced form has no target-target quadratic monomials $x_i x_j$ (a class containing maps of arbitrary filtration depth $T$, e.g., $(t, x_1, x_2, x_3) \mapsto (t, x_1 + t x_2, x_2 + t x_3, x_3)$ at $T = 3$).
3. **Theorem 3 (Sylow $2$-Group / Strictly Triangular Equivalence, $O(n^{d+3})$ Canonical Filtration, and Sharp Logarithmic Ceiling for Triangular $(2, 2)$-Pairs):** $H_1(\pi) = \langle \mathcal{T}_n, \pi \mathcal{T}_n \pi^{-1} \rangle$ is a $2$-group iff $\pi$ is affine-equivalent to a strictly triangular permutation; this gives a **sufficient** condition for $U_\pi \in \mathcal{C}_\infty(n)$ (with the general converse left open here) and is decided in deterministic $O(n^{d+3})$ time for every fixed $d \ge 2$ (overlapping with `#3866` Theorem 2(b)–(c)). Theorem 3.3 additionally establishes the **sharp universal ceiling** $\ell_n(U_\pi) \le \lceil \log_2(n - 1) \rceil + 2$ ($n \ge 3$) for all **affine-equivalent strictly triangular pairs $(\pi, \pi^{-1})$ with both $\deg(\pi) \le 2$ and $\deg(\pi^{-1}) \le 2$**.
4. **Theorem 4 (Minimal $6$-Qubit Single-Qubit $\mathcal{C}_4$ Fooler Among Triangular $(2, 2)$-Pairs):** Explicit $6$-qubit strictly triangular pair ($\deg(\pi) = \deg(\pi^{-1}) = 2$, filtration depth $5$, non-quasi-controlled-affine) whose $12$ single-qubit Pauli conjugates all lie in $\mathcal{C}_3(6)$, yet $U_\pi (X_4 X_5) U_\pi^\dagger \notin \mathcal{C}_3(6)$ and $\ell_6(U_\pi) = 5$—improving `#3866` Theorem 4(b)'s $13$-qubit witness to the **strictly minimal** $n = 6$ among affine-equivalent strictly triangular pairs with $\deg(\pi), \deg(\pi^{-1}) \le 2$.

## Files

- `submission/solution.md`: Complete mathematical write-up with self-contained proofs of Theorems 1–4, comparison with `#3866`, and open subproblems.
- `submission/verify.py`: Standalone pure Python 3 standard-library implementation and independent verification suite.
- `submission/check_output.txt` and `check_output.txt`: Exact captured output of `python3 -B -I -W error verify.py`.
- `log.md`: Chronological research, verification, and revision log.

## Reproduction

Run the standalone verification suite with only Python 3 (standard library, zero external dependencies):

```sh
python3 -B -I -W error submission/verify.py
```
