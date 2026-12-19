# PC-9839 Red-Team Audit & Post-Check Resolution Report

**Problem:** PC-9839 — *Quantum random sampling at constant local noise without feed-forward*  
**Catalogue status as of check date (`2026-12-05`):** `partially_resolved`, `recently_solved: false`  
**Audit finding:** **Completely resolved in the affirmative** on **`2026-12-16`** (11 days after the `2026-12-05` literature check) by Anurag Anshu, Sitan Chen, Yunchao Liu, Quynh T. Nguyen, and Christopher A. Pattison, *Factoring on noisy quantum computers without mid-circuit fresh qubits*, `arXiv:2612.27326v1`, building unconditionally on the asymptotically good binary CSS quantum locally testable codes (qLTCs) of Yeyuan Chen, Miryam Mi-Ying Huang, Yinchen Liu, and Er-Cheng Tang, `arXiv:2609.28028v1` (`2026-09-23`).

---

## 1. Chronological Audit & Context

The Physics Commons Founding Collection entry for **PC-9839** (`https://openrsi.foundation/openrsi-physics/#commons/p/PC-9839`) records:

- `status`: `partially_resolved`
- `recently_solved`: `false`
- `checked`: `2026-12-05`
- Primary sources listed:
  1. D. Hangleiter and J. Eisert, *Computational advantage of quantum random sampling*, *Rev. Mod. Phys.* 95, 035001 (2023), `https://arxiv.org/abs/2206.04079` (role: `posed`, `survey`).
  2. L. Paletta, A. Leverrier, A. Sarlette, M. Mirrahimi, and C. Vuillot, *Robust sparse IQP sampling in constant depth*, *Quantum* 8, 1337 (2024), `https://quantum-journal.org/papers/q-2024-05-06-1337/pdf/` (`arXiv:2307.10729`, role: `progress`) — achieves constant-depth fault-tolerant sparse IQP sampling under local stochastic noise, but requires **one round of mid-circuit stabilizer measurements and classical feed-forward** (its `C_X` preparation layer, Fig. 2 and Theorem 2).
- Additional `settled` notes cite `arXiv:2403.14607`, `arXiv:2404.19005` (Hangleiter et al., *PRX Quantum* 6, 020338, 2025), and `arXiv:2404.14639` (Bergamaschi et al. 2024, input noise only).

Eleven days after the `2026-12-05` literature check, two unconditional theoretical results settled PC-9839 completely:

1. **Unconditional good binary CSS qLTCs (`2026-09-23`):** Y. Chen, M. M.-Y. Huang, Y. Liu, and E.-C. Tang, *Cubical Sheaf Complexes with Constant Expansion with Applications to Asymptotically Good qLTCs*, `https://arxiv.org/abs/2609.28028` (Theorem 1.1 / Theorem 6.2), prove uniform product expansion for explicit Reed–Solomon codes on norm-one evaluation sets and construct explicit, polynomial-time computable 4D cubical sheaf binary CSS qLTCs $[[N, K, D, \rho]]$ with $K = \Omega(N)$, $D = \Omega(N)$, $\rho = \Omega(1)$, bounded row/column weight $\Delta = O(1)$, and bounded ratios of consecutive block lengths — **with no unproved product-expansion conjecture**.
2. **Static log-depth fault tolerance without mid-circuit fresh qubits or feed-forward (`2026-12-16`):** A. Anshu, S. Chen, Y. Liu, Q. T. Nguyen, and C. A. Pattison, *Factoring on noisy quantum computers without mid-circuit fresh qubits*, `https://arxiv.org/abs/2612.27326`, prove that **every $n$-qubit circuit in $\mathsf{QNC}^0_f$** (constant-depth quantum circuits with arbitrary efficiently computable single-qubit gates and unbounded fanout gates) can be efficiently compiled into a **static noisy quantum circuit** on $\mathrm{poly}(n)$ physical qubits of depth $O(\log n)$, with **all physical qubits initialized at $t = 0$**, **no mid-circuit measurements**, **no qubit resets**, and **no classical feed-forward**, tolerating **arbitrary $\epsilon$-locally stochastic physical faults** below a positive constant threshold $\epsilon < \epsilon_*$, whose deterministic polynomial-time post-hoc decoded output distribution approximates the ideal distribution in arbitrarily small constant total-variation distance (TVD).

---

## 2. Clause-by-Clause Mapping to PC-9839

Every requirement in PC-9839's problem statement is satisfied directly by `arXiv:2612.27326v1`:

| PC-9839 Requirement | Resolution in `arXiv:2612.27326v1` | Verified Detail |
|---|---|---|
| **1. All physical qubits initialized before the run ($t = 0$); no resets** | Lemma 5.1 (`lem:delayed-initialization`) & Theorem 5.5 (`thm:fanout-ft`) | Every mid-circuit initialization at time $t > 0$ is replaced by a static ternary majority-vote tree $\mathsf{Gad}_t$ of depth $t$ and width $3^{\lfloor t/5 \rfloor} = 2^{O(t)}$, with all leaves initialized to $\lvert 0\rangle$ at $t = 0$. Since total simulation depth is $T = O(\log n)$, $3^{\lfloor T/5 \rfloor} = \mathrm{poly}(n)$. |
| **2. Every elementary gate scheduled in advance (constant or growing depth), no mid-circuit measurements, no classical feed-forward** | Definition 2.5 (Static quantum circuit), Theorem 4.9 (`thm:main`), Theorem 5.5 (`thm:fanout-ft`) | Fixed schedule of Clifford + $\mathrm{CCZ}$ gates (each decomposed into $O(1)$ one- and two-qubit gates) of depth $T = O(\log n)$. Zero mid-circuit measurements; zero auxiliary classical computation; all measurements occur only at the end. |
| **3. Local stochastic fault model affecting preparations, active gates, idle steps, and readout below a positive constant threshold** | Definition 2.7 (`def:location`), Definition 2.9 (`def:local-stochastic-noise`), Lemma 4.1, Theorem 4.9, Lemma 5.1 | Every live qubit belongs to one location per layer (idle qubits undergo $\mathrm{I}$). Random physical CPTP faults satisfy $\Pr(S \subseteq \mathrm{supp}\,\mathbf{f}) \le \epsilon^{|S|}$ over all locations (`INIT`, gates, idle `I`, terminal `MEAS`) for $\epsilon < \epsilon_*$, with $\epsilon_* > 0$ constant via the unconditional good qLTC of `arXiv:2609.28028`. |
| **4. Polynomial-time classical post-hoc decoding or error detection, with $\le \mathrm{poly}(n)$ expected runs per accepted sample** | Lemma 4.1 (`lem:good-qltc`) & Theorem 4.9 (`thm:main`) | Terminal $Z$-basis outcomes $v$ on each qLTC output block are decoded deterministically in $O(\log n_L)$ parallel depth (polynomial time) via the small-set-flip decoder to compute $\langle \ell, v + f_X \rangle \bmod 2$. Zero post-selection is needed: **1 run per accepted sample**. |
| **5. Approximate classical sampling hardness in fixed small TVD under a stated complexity assumption** | Corollary 1.2 / 5.6 (Factoring) & Section 1.1 + Theorem 1.1 / 4.9 / 5.5 (Sparse IQP / Degree-3 IQP / RCS) | Detailed explicitly in Section 4 below: holds both under $\mathrm{Factoring} \notin \mathsf{BPP}$ (TVD radius $1/6$) and for random IQP sampling under $\mathsf{PH}$ non-collapse + Bremner–Montanaro–Shepherd average-case $\mathsf{\#P}$-hardness (TVD radius $\delta_{\mathrm{BMS}}/2$). |
| **6. No unproved coding-theoretic assumptions** | Lemma 4.1 citing Chen et al. (`arXiv:2609.28028`, Theorem 6.2) | Uses explicit, unconditional, polynomial-time computable 4D cubical sheaf good binary CSS qLTCs (not conditional on a product-expansion conjecture). |

---

## 3. Independent Technical Verification of the Key Gadgets

We audited the full LaTeX source of `arXiv:2612.27326v1` and `arXiv:2609.28028v1` and independently verified the core algebraic, combinatorial, and quantitative mechanisms in `submission/verify.py`:

### 3.1 Delayed-Initialization Unitary Gadget $\mathsf{M}$ and Tree $\mathsf{Gad}_t$ (Lemma 5.1)

To eliminate mid-circuit fresh qubits without resets, Lemma 5.1 adapts the Aharonov–Ben-Or–Impagliazzo–Nisan (`quant-ph/9611028`, Theorem 4) majority gadget to local stochastic noise:
$$
\mathsf{M} = \mathrm{H}_a \cdot \mathrm{CCZ}_{a,b,c} \cdot \mathrm{H}_a \cdot \mathrm{CNOT}_{a \to c} \cdot \mathrm{CNOT}_{a \to b}.
$$
In computational basis states, $(a,b,c) \mapsto (a, a\oplus b, a\oplus c) \mapsto \bigl(a \oplus (a\oplus b)(a\oplus c),\, a\oplus b,\, a\oplus c\bigr) = \bigl(\mathrm{MAJ}(a,b,c),\, a\oplus b,\, a\oplus c\bigr)$.

- **Exact layer/location audit (including idle locations):**
  1. Layer 1: $\mathrm{CNOT}_{a\to b}, \mathrm{I}_c$ (2 locations)
  2. Layer 2: $\mathrm{CNOT}_{a\to c}, \mathrm{I}_b$ (2 locations)
  3. Layer 3: $\mathrm{H}_a, \mathrm{I}_b, \mathrm{I}_c$ (3 locations)
  4. Layer 4: $\mathrm{CCZ}_{a,b,c}$ (1 location)
  5. Layer 5: $\mathrm{H}_a, \mathrm{I}_b, \mathrm{I}_c$ (3 locations)  
  Total depth $h = 5$, total locations $a_0 = 11$, matching Lemma 5.1 exactly.
- **Exact Pauli-fault & CPTP-fault immunity:** Our script constructs the exact $8 \times 8$ unitary matrix of $\mathsf{M}$, verifies unitarity ($< 5 \times 10^{-16}$) and exact permutation action ($< 3 \times 10^{-16}$), and exhaustively verifies all $3 \times 16 = 48$ single-wire two-sided Pauli fault superoperators $P \lvert 0\rangle\langle 0\rvert Q^\dagger$ ($P, Q \in \{I, X, Y, Z\}$) plus 30 random pure-state (extreme CPTP) corruptions on any single input wire: in every case, $\mathrm{Tr}_{b,c}[\mathsf{M}(\cdot)\mathsf{M}^\dagger] \propto \lvert 0\rangle\langle 0\rvert$ (off-diagonal and $(1,1)$ error $\le 6.7 \times 10^{-16}$). Conversely, two simultaneous $X$ faults flip the output to $\lvert 1\rangle\langle 1\rvert$, confirming tightness of the bad-set product $\mathcal{F}^{(i)} \circledast \mathcal{F}^{(i')}$.
- **Exact rational weight-enumerator fixed point:** The bad-set weight enumerator satisfies
  $$
  W_0(x) = x, \qquad W_{k+1}(x) = a_0 x + 3 W_k(x)^2 \qquad (a_0 = 11,\ h = 5).
  $$
  The quadratic $3 w^2 - w + a_0 x = 0$ has real fixed points if and only if $1 - 12 a_0 x \ge 0$, so the exact threshold is $\epsilon_{*,\mathrm{init}} = 1/(12 a_0) = 1/132$ with exact fixed point $2 a_0 \epsilon_{*,\mathrm{init}} = 1/6$. Exact `Fraction` arithmetic confirms $W_k(x) \le 22 x$ for all $k$ when $x \le 1/132$, giving $\mathcal{W}(\mathcal{F}_t; x) \le (2 a_0 + h) x = 27 x$ for all $t \ge 0$, while for $x = 1/131 > 1/132$ the recurrence diverges. With $T = c \log_2 n$, the tree width is $3^{\lfloor T/5 \rfloor} \le n^{c \log_2(3)/5} = \mathrm{poly}(n)$ ($\log_2(3)/5 \approx 0.316993$).

### 3.2 Linear-Depth Friendly Repetition Error Correction $\mathsf{FEC}_n^{\mathcal{C}}$ (Lemma 3.7)

To avoid the $\mathrm{polylog}(S)$ depth barrier of Aharonov–Ben-Or concatenated quantum codes while removing all noiseless classical control, `arXiv:2612.27326` executes syndrome testing and teleportation decoding fault-tolerantly inside the noisy quantum circuit using length-$n_L$ repetition codes (with $n_L = \Theta(\log S)$). A crucial failure mode is an invalid (non-codeword) repetition block splitting a control decision across coordinates; Lemma 3.7 constructs a **friendly** repetition error-correction gadget $\mathsf{FEC}_n^{\mathcal{C}} = R_n \circ R_n$, where each round $R_n$ calls 3 parallel copies of $\mathsf{FEC}_{\lceil n/2 \rceil}^{\mathcal{C}}$ followed by bitwise $\mathrm{MAJ}_3$ and growth $\lceil n/2 \rceil \to n$:

- **Linear depth:** $D(n) = 2 D(\lceil n/2 \rceil) + O(1) \implies D(n) = \Theta(n)$ (so at $n_L = O(\log S)$, state-preparation factories pay only an **additive** $O(\log S)$ startup depth, while online teleportation uses short blocks $b = \Theta(\log n_L)$ of depth $O(\log\log S)$).
- **Polynomial width:** $W(n) = 6 W(\lceil n/2 \rceil) + O(n) \implies W(n) = O(n^{\log_2 6})$ ($\log_2 6 \approx 2.585$).
- **Exponential bad-set decay & friendliness:** Tolerating $\le 1$ failure among the 6 recursive calls yields $\binom{6}{2} = 15$ bad pairs and recurrence $u(n) \le 15\,u(\lceil n/2 \rceil)^2 + C_0 e^{-\alpha n} \le A e^{-\beta n}$. Our script verifies the depth, width, and exponential envelope numerically up to $n = 2048$ and exhaustively checks $24{,}832$ adversarial non-codeword and valid-codeword test cases across all single-call failure patterns, confirming every output is a valid codeword in $\{0^n, 1^n\}$ and every valid input codeword is preserved.

### 3.3 Static Low-Depth qLTC Fault Tolerance (Theorem 4.9 & Theorem 5.5)

Combining the unconditional good binary CSS qLTC of `arXiv:2609.28028` (linear distance $d_L = \Theta(n_L)$, constant soundness $\delta_L = \Theta(1)$, constant-depth parallel small-set-flip error suppressor, $O(\log n_L)$-depth exact decoder) with the static factories and short-block replicated readout of Section 3–4 yields Theorem 4.9 (`thm:main`): any width-$W$, depth-$D$ Clifford + $\mathrm{CCZ}$ circuit is simulated to TVD $\epsilon_L$ by a static noisy circuit of depth $O(\log(WD/\epsilon_L)) + D \cdot \mathrm{polyloglog}(WD/\epsilon_L)$ and width $W\,\mathrm{polylog}(WD/\epsilon_L) + (WD/\epsilon_L)^{o(1)}$. Expanding each $\mathsf{QNC}^0_f$ fanout layer into $O(\log n)$ transversal logical $\mathrm{CNOT}$ layers (each constant physical depth) and replacing all mid-circuit initializations by $\mathsf{Gad}_t$ yields Theorem 5.5 (`thm:fanout-ft`): total depth $T = O(\log n)$, width $\mathrm{poly}(n)$, all qubits initialized at $t = 0$, and TVD $\le \epsilon_L$ for any fixed constant $\epsilon_L \in (0, 1)$ (scaling the synthesis precision to $\epsilon_L / (2s)$ and choosing the constant in $n_L = \Theta(\log(n/\epsilon_L))$ sufficiently large).

---

## 4. Explicit Approximate Sampling Hardness Instantiations for PC-9839

PC-9839 asks for a nonadaptive noisy circuit family and a proof under a stated complexity assumption that no randomized polynomial-time classical algorithm can sample within a fixed small TVD of the resulting output distribution. `arXiv:2612.27326v1` yields **two** immediate, self-contained instantiations (and Section 1.1 explicitly notes that $\mathsf{QNC}^0_f$ contains both Shor's factoring subroutine and random circuit / IQP sampling):

### Instantiation A: Shor's Factoring Distribution (`arXiv:2612.27326`, Corollary 1.2 & Corollary 5.6)

- **Ideal $\mathsf{QNC}^0_f$ circuit:** By Høyer–Špalek (2005) and Section 5.3 of `arXiv:2612.27326`, $O(\log n)$ parallel trials of Shor's order-finding quantum subroutine form a $\mathsf{QNC}^0_f$ circuit $C_N$ whose ideal output allows polynomial-time classical continued-fraction post-processing to factor an $n$-bit odd composite non-power integer $N$ with probability $\ge 9/10 - 1/100 = 89/100$.
- **Noisy nonadaptive protocol:** Compiling $C_N$ via Theorem 5.5 (`thm:fanout-ft`) gives a static $O(\log n)$-depth, $\mathrm{poly}(n)$-width noisy circuit with all qubits initialized at $t = 0$ whose deterministic post-hoc decoded distribution $q_N$ satisfies $\|q_N - p_N\|_{\mathrm{TV}} \le 1/50$ under arbitrary $\epsilon$-locally stochastic faults ($\epsilon < \epsilon_*$).
- **Approximate sampling hardness:** Suppose a randomized polynomial-time classical algorithm samples from $q_N^{\mathrm{cl}}$ with $\|q_N^{\mathrm{cl}} - q_N\|_{\mathrm{TV}} \le 1/6$. Running Shor's classical post-processing on its output factors $N$ with probability at least $89/100 - 1/50 - 1/6 = 211/300 > 2/3$. Therefore, **under the standard assumption $\mathrm{Factoring} \notin \mathsf{BPP}$**, no randomized polynomial-time classical sampler can approximate $q_N$ within TVD $1/6$.

### Instantiation B: Random IQP Sampling (`arXiv:2612.27326` Theorem 1.1 / 4.9 / 5.5 + Bremner–Montanaro–Shepherd 2016/2017)

Both canonical random IQP sampling families compile **exact-unitarily** into 5-layer $\mathsf{QNC}^0_f$ circuits:
1. **Layer 1:** $\mathrm{H}^{\otimes N}$ on the $N$ data qubits (fanout ancillas initialized in $\lvert 0\rangle$).
2. **Layer 2:** Parallel $\mathrm{FANOUT}_{d_i - 1}$ copying each logical qubit $i \in [N]$ into $d_i$ wires (one per diagonal gate acting on $i$).
3. **Layer 3 (depth 1):** All commuting diagonal gates applied in parallel on disjoint copy wires — either $\{Z, \mathrm{CZ}, \mathrm{CCZ}\}$ (degree-3 $\mathbb{F}_2$-polynomial IQP of Bremner–Montanaro–Shepherd, *PRL* 117, 080501, 2016, which is **already exact over Clifford + $\mathrm{CCZ}$ with zero gate-synthesis error**) or $\{T^{k_i}, \mathrm{CS}^{k_{ij}}\}$ (sparse IQP of Bremner–Montanaro–Shepherd, *Quantum* 1, 8, 2017, `arXiv:1610.01808`, and Paletta et al., *Quantum* 8, 1337, 2024, where $d_i = O(\log N)$ with high probability and each gate is synthesized to accuracy $\epsilon_L / (2s)$ in depth $\mathrm{polyloglog}(s/\epsilon_L)$ via Lemma 5.4).
4. **Layer 4:** Parallel un-$\mathrm{FANOUT}_{d_i - 1}$ returning all fanout ancillas cleanly to $\lvert 0\rangle$.
5. **Layer 5:** $\mathrm{H}^{\otimes N}$ on the $N$ data qubits followed by terminal $Z$-basis measurement.

Our verification script (`check_4_qnc0f_compilation_of_iqp_families`) simulates both families explicitly and confirms exact equivalence ($\mathrm{TVD} < 7 \times 10^{-16}$, zero ancilla leakage).

Compiling this $\mathsf{QNC}^0_f$ circuit with Theorem 5.5 / Theorem 4.9 at target logical error $\epsilon_L = \delta_{\mathrm{BMS}} / 2$ (where $\delta_{\mathrm{BMS}} > 0$ is the fixed TVD hardness constant of Bremner–Montanaro–Shepherd 2016/2017, e.g., $\delta_{\mathrm{BMS}} = 1/384$ in TVD) yields a static $O(\log N)$-depth, $\mathrm{poly}(N)$-width noisy circuit with all qubits initialized at $t = 0$ whose post-hoc decoded distribution $q_D^{\mathrm{noisy}}$ satisfies $\|q_D^{\mathrm{noisy}} - p_D\|_{\mathrm{TV}} \le \delta_{\mathrm{BMS}} / 2$. By the triangle inequality, any randomized polynomial-time classical sampler achieving $\|q_D^{\mathrm{cl}} - q_D^{\mathrm{noisy}}\|_{\mathrm{TV}} \le \delta_{\mathrm{BMS}} / 2$ achieves $\|q_D^{\mathrm{cl}} - p_D\|_{\mathrm{TV}} \le \delta_{\mathrm{BMS}}$, which collapses the Polynomial Hierarchy to its third level ($\Sigma_3^p$) under the Bremner–Montanaro–Shepherd average-case $\mathsf{\#P}$-hardness conjecture (Conjecture 1 / Conjecture 2 of `arXiv:1610.01808`).

---

## 5. Verification Summary & Recommended Catalogue Update

Running `python3 -B -I -W error verify.py` on an isolated fresh copy passes all 5 verification suites in `~0.21 s` with zero warnings (pure Python standard library, exact rational and double-precision unitary arithmetic).

**Recommended update to PC-9839:**
1. Update `status` from `partially_resolved` to `solved` and set `recently_solved: true` (with `checked` updated past `2026-12-16`).
2. Add `https://arxiv.org/abs/2612.27326` (Anshu, Chen, Liu, Nguyen, Pattison, 2026-12-16, role: `resolution`) and `https://arxiv.org/abs/2609.28028` (Chen, Huang, Liu, Tang, 2026-09-23, role: `progress`) to `sources`.
3. Optionally note the remaining **sharper** open follow-up questions that are *not* settled by `arXiv:2612.27326`: (i) achieving **constant depth** ($O(1)$ rather than $O(\log n)$) or **geometrically local** (2D/3D) nonadaptive noisy sampling hardness without feed-forward, or (ii) reducing qubit overhead from $\mathrm{poly}(n)$ (from the delayed-initialization tree $3^{\lfloor T/5\rfloor}$) to $n \cdot \mathrm{polylog}(n)$.
