# PC-90411: Structural and Algorithmic Results for Bounded-Degree Permutation Gates in the Clifford Hierarchy

This directory contains a rigorous partial resolution of Physics Commons problem **PC-90411** (Issue #3549: *Is the Clifford-hierarchy level of bounded-degree permutation gates computable in polynomial time?*).

## Summary of Main Proved Results

1. **Theorem 1 (Exact Palindromic Matrix-Word Characterization & $O(n^5)$ $\mathcal{C}_4$ Algorithm for All $d = 2$ Permutations):** For every $n$-qubit permutation with $\deg(\pi), \deg(\pi^{-1}) \le 2$, $Z$-phases decouple completely and $U_\pi \in \mathcal{C}_{r+2}(n)$ iff $W_r(a_1; a_2, \dots, a_r) M_\pi(a_1)|_{V_{\mathrm{inv}}} = 0$ for all $a_1, \dots, a_r \in \mathbb{F}_2^n$. In particular, $\mathcal{C}_4(n)$ membership for $d = 2$ is decided in deterministic $O(n^5)$ bit-vector time (and any fixed constant level $k \ge 3$ in $O(n^{2^{k-2}+3})$ time).
2. **Theorem 2 (Exact Uniform $O(n^4 \log n)$ Solver for All Clifford-Dressed Multi-Controlled Affine $d = 2$ Permutations):** Exact commutation identities forced by $\deg(\pi^{-1}) \le 2$ collapse $W_r$ via the characteristic-2 Frobenius endomorphism to a multilinear operator, giving a deterministic $O(n^4 \log n)$ algorithm—uniform across arbitrary growing levels $\ell_n(U_\pi)$ and non-members—for both membership in $\mathcal{C}_\infty(n)$ and exact level $\ell_n(U_\pi)$ across the full multi-control generalization of Xu–Wang (2026) (automatically recognized from arbitrary ANFs via $L_1(\pi)$).
3. **Theorem 3 (Sylow $2$-Group / Strictly Triangular Equivalence, $O(n^{d+3})$ Canonical Filtration for All Fixed $d \ge 2$, and Sharp $d = 2$ Level Ceiling):** $H_1(\pi) = \langle \mathcal{T}_n, \pi \mathcal{T}_n \pi^{-1} \rangle$ is a $2$-group iff $\pi$ is affine-equivalent to a strictly triangular permutation, which always implies $U_\pi \in \mathcal{C}_\infty(n)$ and is decided in deterministic $O(n^{d+3})$ time for every fixed $d \ge 2$. Every strictly triangularizable $d = 2$ permutation with $\deg(\pi^{-1}) \le 2$ satisfies the sharp ceiling $\ell_n(U_\pi) \le \lceil \log_2(n - 1) \rceil + 2$ ($n \ge 3$).
4. **Theorem 4 (Minimal $6$-Qubit Single-Qubit $\mathcal{C}_4$ Fooler at $d = 2$):** Explicit $6$-qubit strictly triangular $d = 2$ permutation ($\deg(\pi) = \deg(\pi^{-1}) = 2$, filtration depth $5$, non-quasi-controlled-affine) whose $12$ single-qubit Pauli conjugates all lie in $\mathcal{C}_3(6)$, yet $U_\pi (X_4 X_5) U_\pi^\dagger \notin \mathcal{C}_3(6)$ and $\ell_6(U_\pi) = 5$. By Theorem 3, $n = 6$ is strictly minimal.

## Files

- `submission/solution.md`: Complete mathematical write-up with self-contained proofs of Theorems 1–4, Corollaries, and open subproblems.
- `submission/verify.py`: Standalone pure Python 3 standard-library implementation and independent verification suite.
- `check_output.txt`: Exact captured output of `python3 -W error -B submission/verify.py`.
- `log.md`: Chronological research and verification log.
- `ISSUE_DRAFT.md`: Draft Physics Commons solution submission formatted per `.github/ISSUE_TEMPLATE/submit-solution.yml`.

## Reproduction

Run the standalone verification suite with only Python 3 (standard library, zero external dependencies):

```sh
python3 -W error -B submission/verify.py
```
