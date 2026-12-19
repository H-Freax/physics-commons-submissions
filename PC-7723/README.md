# PC-7723: Quantum–Classical Running-Time Separations for Polynomial-Size-Field OPI and Structural Barriers for Scalar Prime Fields

This directory contains a **partial resolution** of Physics Commons problem **PC-7723** (*Quantum-classical running-time separation for scalar polynomial intersection over polynomial-size prime fields*).

## Summary of Results

1. **Theorem 1 (Scalar OPI over quadratic extension fields $\mathbb{F}_{p^2}$, $q = p^2 = \Theta(n^2)$):**  
   Constructs an explicit, non-oracle ensemble of scalar OPI instances over $\mathbb{F}_{p^2}$ of polynomial field size $q = p^2 = \Theta(n^2)$ (block length $n = \frac{p}{2}(1-o(1))$, degree bound $k = \Theta(n^{1/10}\log n)$, list density $\rho = \frac{2(p-1)}{p^2}$, thresholds $s_Q = \frac{2k+h-1}{n} > s_C = \frac{2k+h-1-1/2}{n}$). Under the Logarithmic-Genus Hyperelliptic Curve Discrete Logarithm Assumption (`LogGenus-HECC-DLP` at $h = \lfloor\frac{1}{150}\log_2 p\rfloor$, where all known classical algorithms require $L_{p^h}[1/2] = p^{\Theta(\sqrt{\log\log p})} = n^{\omega(1)}$ time), no classical PPT algorithm reaches $s_C$ with non-negligible probability, whereas a uniform polynomial-time quantum algorithm (Shor/Cheung–Mosca + Bombieri–Weil equidistributed exact-independence half-width $K$-tree + Riemann–Roch linear system) achieves $s_Q$ with probability $1 - 2^{-\Omega(n)}$ without heuristics.

2. **Theorem 2 (2-Folded OPI over linear-size prime fields $\mathbb{F}_p$, $p = \Theta(n)$):**  
   Interleaving $(\tilde{A}, B)$ into a single polynomial $R(X) = \tilde{A}(X^2) + X B(X^2) \in \mathbb{F}_p[X]$ ($\deg R < 2k$) over $E_D^{(2)} = E_D \cap (\mathbb{F}_p^\times)^2$ achieves the same non-oracle quantum–classical separation over **linear-size prime fields $\mathbb{F}_p$ ($p = \Theta(n)$)** with constant folding parameter $m = 2$, removing both the random oracle and the growing folding parameter $m = \Theta(\sqrt{q})$ of Yamakawa–Zhandry.

3. **Theorem 3 (Four Structural Barriers for Scalar $m = 1$ Prime-Field OPI):**  
   Proves four rigorous obstructions explaining the remaining gap to scalar prime-field OPI: (3a) a black-box meta-obstruction ruling out post-quantum assumptions such as LWE/SIS/NP; (3b) constant-degree and Riemann–Roch scalar collapse ($p^{-(k-1)} \cdot p^k = p$); (3c) the exact $\log p$ exponent mismatch between classical $L[1/3]$ NFS and polynomial-time $K$-tree in genus-0 prime-field Cheng–Wan ($\mathbb{F}_{p^h}^\times$); and (3d) planted-PRG circularity alongside an explicit balanced-list ($|S_a| = (p+1)/2$) prime-field quadratic self-encoding theorem via Weil's bound.

## Contents

- `submission/solution.md` — Complete mathematical proof of Theorems 1, 2, and 3.
- `submission/verify.py` — Standalone zero-dependency Python 3 verification suite (6 end-to-end checks: Cantor arithmetic & Bombieri–Weil bounds, exact half-width $K$-tree lemma & non-cyclic Abelian $K$-tree, Theorem 1 over $\mathbb{F}_{101^2}$, Theorem 2 over 2-folded $\mathbb{F}_{101}$ plus genus-3 baseline rates, full classical index-calculus DLP recovery mod $M = 10243$, and Theorem 3c/3d checks).
- `check_output.txt` — Verbatim output of `python3 -B -I -W error verify.py` run on an independent copy of `submission/`.
- `log.md` — Timestamped UTC research log.
- `ISSUE_DRAFT.md` — Formatted GitHub issue draft following `.github/ISSUE_TEMPLATE/submit-solution.yml`.

## Reproducing the Verification

```bash
cd submission
python3 -B -I -W error verify.py
```

Expected runtime: `< 2 s` on standard CPU hardware using only the Python 3 standard library.
