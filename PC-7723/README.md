# PC-7723: Quantum–Classical Running-Time Separations for Polynomial-Size-Field OPI and Structural Barriers for Scalar Prime Fields

This directory contains a **partial resolution** of Physics Commons problem **PC-7723** (*Quantum-classical running-time separation for scalar polynomial intersection over polynomial-size prime fields*).

## Summary of Results

1. **Theorem 1 (Scalar OPI over quadratic extension fields $\mathbb{F}_{p^2}$, $q = p^2 = \Theta(n^2)$):**  
   Constructs an explicit, non-oracle ensemble of scalar OPI instances over $\mathbb{F}_{p^2}$ of polynomial field size $q = p^2 = \Theta(n^2)$ (block length $n = \frac{p}{2}(1-o(1))$, degree bound $k = \Theta(n^{1/10}\log n)$, list density $\rho = \frac{2(p-1)}{p^2}$, thresholds $s_Q = \frac{2k+h-1}{n} > s_C = \frac{2k+h-1-1/2}{n}$). Under the Logarithmic-Genus Hyperelliptic Curve Discrete Logarithm Assumption (`LogGenus-HECC-DLP`, Assumption 2.3) on curves $Y^2 = F(X)$ with $F(0) \neq 0$ (transferred tightly from arbitrary curves via $X \mapsto X + c$, Lemma 2.2) at genus $h = \lfloor\frac{1}{150}\log_2 p\rfloor$ with known prime subgroup order $\ell$ and cofactor $f = |J|/\ell \le \frac{p}{24h}$ (where all known classical algorithms require $L_{p^h}[1/2] = p^{\Theta(\sqrt{\log\log p})} = n^{\omega(1)}$ time), no classical PPT algorithm reaches $s_C$ with non-negligible probability (modulus-aware Theorem 5.1 needing only $\ell$), whereas a uniform polynomial-time quantum algorithm (Shor/Cheung–Mosca + Bombieri–Weil equidistributed exact-independence half-width $K$-tree with modular subtraction on untouched full-range coordinates + Riemann–Roch linear system) achieves $s_Q$ with probability $1 - 2^{-\Omega(n)}$ without heuristics.

2. **Theorem 2 (2-Folded OPI over linear-size prime fields $\mathbb{F}_p$, $p = \Theta(n)$):**  
   Interleaving $(\tilde{A}, B)$ into a single polynomial $R(X) = \tilde{A}(X^2) + X B(X^2) \in \mathbb{F}_p[X]$ ($\deg R < 2k$) over $E_D^{(2)} = E_D \cap (\mathbb{F}_p^\times)^2$ achieves the same non-oracle quantum–classical separation over **linear-size prime fields $\mathbb{F}_p$ ($p = \Theta(n)$)** with constant folding parameter $m = 2$, removing both the random oracle and the growing folding parameter $m = \Theta(\sqrt{q})$ of Yamakawa–Zhandry.

3. **Theorem 3 (Four Structural Barriers for Scalar $m = 1$ Prime-Field OPI):**  
   Proves four rigorous obstructions explaining the remaining gap to scalar prime-field OPI: (3a) a black-box oracle-substitution meta-obstruction under explicit non-rewinding hypotheses ruling out standard black-box reductions from post-quantum assumptions such as LWE/SIS/NP; (3b) constant-degree and Riemann–Roch constant-$B$ scalar collapse (projective density $< p^{-(k-1)}$ with cost ratio $p^{k+1}/p^{k-1} = p^2$, plus an unconditional split-divisor upper bound $\Pr_{S \leftarrow \mathrm{Unif}(\mathcal{S}_g(D))}[B = \text{const}] \le 4 p (2g)^h (4g^2/p)^k \le 4 \cdot 4^k p^{1 - k/3} = p^{-\Omega(k)}$ for $k \ge 2h, g \le p^{1/4}$); (3c) the asymptotic exponent gap among the analyzed algorithms ($L[1/3]$ NFS/FFS, $L[1/2]$ Enge–Gaudry, and $K$-tree modular subset sum), where $L_{p^h}[1/3] = p^{\omega(1)} \iff h = \omega((\ln p)^2/(\ln\ln p)^2)$ versus $K$-tree's $h = O(\ln p)$ ceiling; and (3d) planted-PRG circularity under the explicit PRG-indistinguishability hypothesis given $\mathsf{pub}$, alongside an explicit balanced-list ($|S_a| = (p+1)/2$) prime-field quadratic self-encoding theorem via Weil's bound.

## Contents

- `submission/solution.md` — Complete mathematical proof of Theorems 1, 2, and 3.
- `submission/verify.py` — Standalone zero-dependency Python 3 verification suite (6 end-to-end checks: Cantor arithmetic, $F(0)=0$ obstruction & $X \mapsto X+c$ isomorphism, and Bombieri–Weil bounds; exact half-width $K$-tree lemma, modular-subtraction box invariance including the $(1,0),(1,1)$ box $(2,2)$ budget $2$ test, and non-cyclic Abelian $K$-tree; Theorem 1 over $\mathbb{F}_{101^2}$; Theorem 2 over 2-folded $\mathbb{F}_{101}$ plus genus-3 baseline rates; Lemma 2.1 generic-divisor density and modulus-aware classical DLP recovery in both prime-order $M = 10243$ and cofactor-2 $\ell = 4937$ Jacobians; and Theorem 3b/3c/3d checks including $h = \lceil(\ln p)^2/\ln\ln p\rceil$).
- `submission/check_output.txt` and `check_output.txt` — Verbatim output of `python3 -u -B -I -W error verify.py` run on an independent copy of `submission/verify.py`.
- `log.md` — Timestamped UTC research and revision log.
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md` — Updated submission metadata and review response.

## Reproducing the Verification

```bash
cd submission
python3 -u -B -I -W error verify.py
```

Expected runtime: `< 3 s` on standard CPU hardware using only the Python 3 standard library.
