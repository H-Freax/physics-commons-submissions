# PC-6341: Strong Unextendibility of Prime-Power Tensor Products of Mutually Unbiased Bases

**Problem:** [PC-6341 (`PC-006341`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-006341) — *Can prime-power tensor products of mutually unbiased bases be extended?*

## Summary of Results

We establish both a **universal algebraic-number-theoretic obstruction valid across all composite dimensions $D$** and **complete unconditional proofs of strong unextendibility** (all local MUB choices and orderings) for **three new composite dimensions $D \in \{12, 15, 20\}$**:

1. **Theorem 1 (Universal $p_1$-Adic / Butson Obstruction — all composite $D = d_1 M$, $\gcd(d_1, M)=1$):** For every composite non-prime-power $D$ and every standard Galois (or algebraic-integer-transition) tensor-product family of $\mu = d_1 + 1$ MUBs, no unbiased vector $|\psi\rangle \in \mathbb{C}^D$ can have $p_1$-integral algebraic scaled overlaps $\sqrt{D}\langle e_a^{(k)} \otimes f_b^{(k)} | \psi \rangle$ in even two bases ($d_1 \nmid M^3$). In particular, **no Butson-type (root-of-unity of any finite order $N$) unbiased vector exists in any composite dimension $D$**, and any algebraic unbiased vector must fail $p_1$-integrality in at least $d_1$ of the $d_1 + 1$ bases.
2. **Theorem 2 & Corollaries 2a–2c (Consecutive Prime-Power Reduction & Complete Resolution of $D = 6, 12, 20$):**
   - **$D = 6 = 2 \times 3$ ($\mu = 3$):** 5-line reproof of McNulty–Weigert (2012) via Theorem 1 and uniqueness of $F_3$ ($2 \nmid 27$).
   - **$D = 12 = 3 \times 4$ ($\mu = 4$, NEW):** Every tensor-product quadruple in $\mathbb{C}^3 \otimes \mathbb{C}^4$ is strongly unextendible (pure elementary analytic proof via Walsh–Hadamard identity, Four-Unit-Vector Cancellation, and the $3 \times 3$ Unitary Zero-Column Lemma).
   - **$D = 20 = 4 \times 5$ ($\mu = 5$, NEW):** Every tensor-product quintuple in $\mathbb{C}^4 \otimes \mathbb{C}^5$ is strongly unextendible (5-line proof via Theorem 1 + Haagerup uniqueness of $F_5$ giving $4 \nmid 125$, independently corroborated by exact $\mathbb{Q}(\sqrt{5})$ enumeration of all $360$ basis pairs with minimum maximum overlap deviation $(1 + 2\sqrt{5})/20 \approx 0.273607$).
3. **Theorem 3 (Complete Resolution of $D = 15 = 3 \times 5$, $\mu = 4$, NEW):** Every tensor-product quadruple in $\mathbb{C}^3 \otimes \mathbb{C}^5$ is strongly unextendible. Exact group enumeration shows all $360$ ordered quadruples form a single equivalence orbit under local Clifford unitaries and $S_4$, and an exact characteristic-zero $W^+$-invariant ($|W^+|=900$) integral $\mathbb{Z}[\zeta_{15}]$ matrix of shape $582 \times 356$ has full row rank $356/356$ modulo two independent cyclotomic primes ($p_1 = 1000000021$, $p_2 = 1000000321$), certifying $c^3 \in \langle f_g \rangle$ over $\mathbb{Q}(\zeta_{15})$.
4. **Corollary 4:** Together with $D = 6$ (McNulty–Weigert 2012) and $D = 10$ (Yang et al. 2026), PC-6341 is now completely resolved (strongly unextendible) for **every bipartite composite dimension $D = d_1 d_2$ with prime-power factors $d_1, d_2 \le 5$**.

## Reproduction Instructions

The independent verification script uses **only the Python 3 standard library** (zero external dependencies, zero floating-point arithmetic in any proof step) and runs in ~15 seconds:

```sh
python3 -B -I submission/verify.py
```

Expected exit code: `0`, ending with `VERDICT_JSON: {... "status": "PASS" ...}` matching `check_output.txt`.

## File Inventory

- `README.md` — this overview and reproduction guide.
- `submission/solution.md` — complete, self-contained mathematical proof manuscript.
- `submission/verify.py` — standalone exact verifier (pure Python standard library, exact rational/cyclotomic/finite-field arithmetic + positive & negative falsification controls).
- `check_output.txt` — exact stdout captured from running `python3 -B -I verify.py` on a fresh isolated copy.
- `log.md` — timestamped research and verification log.
- `ISSUE_DRAFT.md` — formatted Physics Commons submission draft.
