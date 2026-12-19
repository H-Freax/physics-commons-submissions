# Research and Verification Log — Physics Commons PC-6341

All timestamps are in UTC (`2026-12-19`).

- **17:57 UTC — Literature audit and issue check.**
  - Audited `problems/index.json` entry for `PC-6341` (`PC-006341`, status `partially_resolved`) and checked Physics Commons GitHub issues (`gh issue list` for `PC-6341` / MUBs): no prior submission on `PC-6341`.
  - Audited primary sources:
    - McNulty & Weigert (Quantum 10, 2051, 2026; `arXiv:2410.23997`), specifically Sec. on MU product bases, unextendible MUBs, and Problem 10.8.
    - Yang, Liu, Li & Deng (Nov 2026; `arXiv:2611.21188`), Theorem A (product triples in $\mathbb{C}^2 \otimes \mathbb{C}^5$) and Sec. 2 (projective reduction lemma, chart certificates, and Sec. 2.6 Weyl-invariant rank certificate).
    - Damski & Życzkowski (Nov 2026; `arXiv:2611.18232`), Sec. IV concluding remarks on extendibility of product-equivalent MUBs in $\mathbb{C}^p \otimes \mathbb{C}^q$.
    - Cárdenes Wuttig & Tindall (Nov 2026; `arXiv:2611.06917`) and recent Dec 2026 arXiv MUB preprints (`arXiv:2612.23626v2` on uniqueness of complete sets in $\mathbb{C}^7$): confirmed PC-6341 remains open beyond $D \in \{6, 10\}$.
    - Brierley, Weigert & Bengtsson (QIC 10, 803–820, 2010; `arXiv:0907.4097`) for complete classifications of MUBs in $d \in \{2, 3, 4, 5\}$.
    - Grassl, McNulty, Mišta & Paterek (PRA 95, 012118, 2017; `arXiv:1611.08962`) for small unextendible cyclic Heisenberg–Weyl sets up to $d = 16$.

- **17:59 UTC — Prong 1 exploratory search for counterexamples.**
  - Ran GPU-accelerated Adam + SciPy Levenberg–Marquardt search over phase-parameterized unit vectors $|\psi\rangle \in \mathbb{C}^D$ across $D \in \{6, 10, 12, 14, 15, 18, 20, 21, 22, 24, 26, 28, 30, 36\}$, covering standard Galois/Weyl–Heisenberg product MUBs, alternative labelings, and non-Galois/deformed product MUB triples in $\mathbb{C}^2 \otimes \mathbb{C}^9$.
  - Every composite case remained strictly bounded away from zero residual (e.g., $D=6$: $L^2 = 5.27\times 10^{-2}$; $D=10$: $2.45\times 10^{-2}$; $D=12$: $2.67\times 10^{-2}$; $D=14$: $7.67\times 10^{-3}$; $D=15$: $3.59\times 10^{-2}$; $D=18$ product: $1.53\times 10^{-3}$; $D=30$: $2.22\times 10^{-3}$), pointing strongly toward unextendibility across composite dimensions.

- **18:02 UTC — Discovery of Consecutive Prime-Power Reduction and analytic proof for $D = 12 = 3 \times 4$.**
  - Using the complete-set isometry reduction ($\operatorname{Tr}_2(|\psi\rangle\langle\psi|) = \frac{1}{d_1} I_{d_1}$ $\implies$ isometry $V : \mathbb{C}^{d_1} \to \mathbb{C}^{d_2}$), observed that when $d_2 = d_1 + 1$, the orthogonal complement $I_{d_2} - V V^\dagger = |u\rangle\langle u|$ is rank $1$ and unbiased to all $d_2$ bases of $\mathbb{C}^{d_2}$, forcing $|u\rangle \in B_{d_2+1}^{(2)}$ (Weiner 2013; BWB 2010).
  - For $D = 12 = 3 \times 4$ ($\mu = 4$), setting $B_5^{(4)} = I_4$ and $|u\rangle = |0\rangle$ yields the exact Walsh–Hadamard identity $\frac{1}{2}\sum_j (-1)^{s \cdot j}|f_j^{(k)}\rangle = i^{s^T M_k s}|s\rangle$ for all $k \in \{1, 2, 3, 4\}$. Combined with the algebraic identity $(z_0+z_1)(z_0+z_2)(z_0+z_3) = z_0^2\sum z_j + z_0 z_1 z_2 z_3 \overline{\sum z_j}$ and the $3 \times 3$ Unitary Zero-Column Lemma, this forces every $W_k$ to share a ray with $\{|1\rangle, |2\rangle, |3\rangle\}$, giving overlap in $\{0, 1\} \ne 1/3$ and completely resolving PC-6341 for $D = 12$.

- **18:04 UTC — Discovery of exact Haagerup proof for $D = 20 = 4 \times 5$ and Universal $p_1$-Adic / Butson Obstruction (Theorem 1).**
  - Applied the Consecutive Prime-Power Reduction to $D = 20 = 4 \times 5$ ($\mu = 5$): each completion $H_t = \sqrt{5}\, G_t^\dagger [|0\rangle, W_t]$ is a $5 \times 5$ complex Hadamard matrix, hence equivalent to $F_5$ by Haagerup (1996).
  - Exact $\mathbb{Q}(\zeta_5)$ enumeration of all $|\mathcal{F}_t| = 6$ completions for $t = 0, \dots, 4$ ($360$ pairs, $5760$ overlaps) showed every single entry differs from $1/4$ and every pair has $\max_{a,b} ||\langle w_a^{(t)} | w_b^{(s)} \rangle|^2 - 1/4| \ge (1 + 2\sqrt{5})/20 \approx 0.273607$.
  - Inspecting the denominators in $\mathbb{Q}(\sqrt{5})$ revealed the general 5-line algebraic-number-theoretic proof: $M^3 / d_1 = M^3 |\langle w_a^{(k)} | w_{a'}^{(\ell)} \rangle|^2 \in \mathcal{O}_{K,(p_1)} \cap \mathbb{Q} = \mathbb{Z}_{(p_1)}$, contradicting $\gcd(d_1, M) = 1$! This immediately proves Theorem 1 across *all* composite dimensions $D$ (ruling out all Butson / root-of-unity / $p_1$-integral unbiased vectors), gives a 5-line reproof of $D = 6$ ($2 \nmid 27$), and gives a 5-line proof of $D = 20$ ($4 \nmid 125$).

- **18:06–18:14 UTC — Complete resolution of $D = 15 = 3 \times 5$ and exploratory experiments on $D = 21, 14$.**
  - Exact orbit enumeration proved that all $360$ ordered tensor-product quadruples in $\mathbb{C}^3 \otimes \mathbb{C}^5$ form a **single** equivalence orbit under local Clifford unitaries $\mathrm{Cl}(3) \times \mathrm{Cl}(5)$ and $S_4$ (no antiunitaries needed).
  - Implemented $W$-invariant and $W^+$-invariant ($|W^+| = 900$) bigraded Nullstellensatz rank certificates in $R = \mathbb{Q}(\zeta_{15})[c, z, w]/(z_k w_k - c)$ at $n = 3$. Obtained **full row rank** $1227/1227$ under $W$ ($|W|=225$) and **full row rank** $356/356$ under $W^+$ ($|W^+|=900$) over $\mathbb{Z}[\zeta_{15}]$, certifying $c^3 \in \langle f_g \rangle$ in characteristic zero and completely resolving PC-6341 for $D = 15$.
  - Exploratory tests on $D = 21 = 3 \times 7$ at $n = 3$ (all 3 Galois orbits) gave rank $1231/1316$ ($c^3 \notin \langle f_g \rangle$ at $n=3$). Exploratory test on $D = 14 = 2 \times 7$ (unique Galois orbit) at $n = 4$ under the order-$784$ group $G = W^+ \rtimes \langle \tau \rangle$ gave rank $3257/3272$ with $c^4 \in \langle f_g \rangle \pmod{1000000009}$; because corank $15$ leaves boundary charts open at $c = 0$ (and non-Galois Petrescu triples in $\mathbb{C}^7$ remain unclassified), we explicitly scope $D = 14$ as exploratory and exclude it from our proved theorems.

- **18:22–18:25 UTC — Independent pure-Python exact verifier and fresh-copy validation.**
  - Audited Theorem 1 carefully (tightening $\mathfrak{P}$-integrality to $p_1$-local ring $\mathcal{O}_{K,(p_1)}$ so complex conjugation preserves integrality) and verified exact $\mathbb{Z}[\zeta_{15}]$ integrality (no denominators) of the $582 \times 356$ matrix for $D = 15$.
  - Wrote standalone pure-Python standard-library verifier `submission/verify.py` (zero external libraries, zero floating point in proof steps) covering Theorems 1–3, exact two-prime verification for $D = 15$ ($p_1 = 1000000021$, $p_2 = 1000000321$), positive control ($D = 4 = 2 \times 2$ explicit Butson vector and rank-deficient $n=3$ test), and negative control (corrupted duplicate row in the $356 \times 356$ witness for $D = 15$ caught immediately with rank $355 < 356$).
  - Executed `python3 -B -I verify.py` on a fresh isolated copy in a temporary directory: all checks passed in `14.78s` (`status: "PASS"`), output saved verbatim to `check_output.txt`.
