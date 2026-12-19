# Research and Verification Log — PC-1536

All timestamps are in UTC+08:00 on 2026-12-20.

## 01:38 — Literature and Repository Audit
- Checked existing Physics Commons issues for PC-1536 / proper colorings / Potts / Peled–Spinka; confirmed no existing solution issue for PC-1536.
- Retrieved and audited the primary arXiv LaTeX sources:
  - `arXiv:1808.03597` (Peled & Spinka, *Rigidity of proper colorings of $\mathbb{Z}^d$*): confirmed main dimension assumption $d \ge C q^{10} \log^2 q$ (Eq. `eq:dim-assump`), implicit large universal constant $C$, and full proof structure based on odd cutsets, Sapozhenko-style approximations, and repair transformations.
  - `arXiv:2001.11566` (Peled & Spinka, *Three lectures on random proper colorings of $\mathbb{Z}^d$*): reviewed Lecture 1 (Dobrushin / Goldberg–Martin–Paterson $q > 2\alpha d - \gamma$, Salas–Sokal $\mathbb{Z}^2$ $q \ge 6$) and Lecture 3 (toy odd-set droplet interface cost, odd-cutset growth, entropy method on bounded sets).
  - `arXiv:2010.03177` (Peled & Spinka, *Long-range order in discrete spin systems*, CMP 2026 revision): confirmed AF Potts bound $d \ge C q^{12} \log^6 q$.
  - `arXiv:1101.0840` (Engbers & Galvin, *$H$-coloring tori*): audited their conditional Shearer edge-level entropy method on fixed-$m$ tori $\mathbb{T}_m^d$.
- Checked literature for uniqueness on $\mathbb{Z}^3$ ($q \ge 10$ already known) and confirmed no post-2020 paper improved Peled–Spinka's $q^{10}\log^2 q$ exponent or proved linear scaling $q_c(d) = \Omega(d)$.

## 01:44 — Reflection Positivity and Block-Size Discovery
- Audited reflection positivity for uniform proper $q$-colorings on $\mathbb{T}_{2L}^d$:
  - **Negative finding:** Bond-reflection positivity fails because $M_{ij} = \mathbf{1}_{i \neq j}$ has negative eigenvalue $-1$ (later confirmed explicitly on $\mathbb{T}_4^2$ with $\mathbb{E}[F \cdot \theta_{\mathrm{bond}} F] = -1/9 < 0$).
  - **Positive finding:** Site-reflection positivity across coordinate hyperplanes $x_i \in 2\mathbb{Z}$ holds unconditionally for all nearest-neighbor symmetric interactions and preserves even/odd sublattice parity ($4k - x_i \equiv x_i \pmod 2$).
- **Catch #1 (Unit cubes fail):** With $1 \times \dots \times 1$ unit cubes $Q_d$, $M_{\mathrm{blocks}} = N$, so the chessboard exponent per cube is $1 / 2^d$ of $Q_d$. Even for the exact split $Q_d$ coloring at $q = 4$, $(3/4)^{1/2} \approx 0.866 > 1/3$ cannot beat the 2D Peierls connectivity constant.
- **Breakthrough #1 ($\{0, 1, 2\}^d$ blocks on $\mathbb{T}_{4L}^d$):** Tiling $\mathbb{T}_{4L}^d$ by $M_{\mathrm{blocks}} = (2L)^d$ blocks $B_y \cong \{0, 1, 2\}^d$ amplifies the effective volume per block to $V_{\mathrm{eff}} = N / M_{\mathrm{blocks}} = 2^d$, so any $\Delta h = \mathrm{poly}(1/q, 1/d)$ entropy drop per vertex produces a chessboard weight $p_{\mathrm{block}} \le \exp(-2^d \Delta h)$ that overwhelms 2D Peierls contours in $\mathbb{T}_{2L}^2$.
- **Catch #2 (Block overlap multiplicity):** Uniform measure on $B_y$ overcounts corner vertices by $2^d$. Fixed by equipping $B_0 = \{0, 1, 2\}^d$ with the reflection-symmetric stationary product measure $\pi_{B_0} = \mathrm{Bin}(2, 1/2)^d$, which satisfies the exact covering identity $\sum_y \pi_{B_y}(z) = 2^{-d}$ for every $z \in \mathbb{T}_{4L}^d$ and is the exact pushforward of uniform measure on $Q_{2d}$ under the 1-Lipschitz contraction $(a_i, b_i) \mapsto a_i + b_i$.

## 01:49 — Edge-Shearer, Hyperplane Partial Order, and Exponent Collapse ($q^8 \to q^3 \to q^2 \log q$)
- **Catch #3 ($q = 3$ single-vertex imbalance vanishes):** Single-vertex Shearer gives zero imbalance penalty for $q = 3$ because $|S(v)| \in \{1, 2\} = \{\lfloor 3/2 \rfloor, \lceil 3/2 \rceil\}$. Switched to the bipartite $U_0/U_1$ **edge-Shearer** decomposition (inspired by Engbers–Galvin), where every non-dominant edge pair $(A, B) \notin \mathcal{M}(K_q)$ incurs strictly positive penalty $\Delta_{\mathrm{nd}}(A, B) = \log \frac{M(q)^2}{g(A,B)g(A^c,B^c)} > 0$ for every $q \ge 3$ including $q = 3$ ($\log(4/3)$).
- **Breakthrough #2 (Hyperplane partial order on $\mathbb{T}_{4L}^d$):** Replacing Engbers–Galvin's diagonal level order (which fails as $L \to \infty$) with the 1-coordinate hyperplane partial order $x \prec y \iff \tilde{x}_i < \tilde{y}_i$ and shift $w(e) = e - 2e_i$ (using $M_{w(e)}^- = M_{w(e)} \setminus \{(u-e_i, v-e_i)\} \prec M_e$) yields boundary error $\le \frac{q \log 2}{4(d-1)L} \to 0$ as $L \to \infty$!
- **Breakthrough #3 (Exact algebraic Hamming penalty — Lemma 4.1):** Discovered and proved symbolically in SymPy that for ALL $q \ge 3$ and ALL non-dominant $(A, B)$ with $s = |A \triangle B^c| \ge 1$,
  $$\Delta_{\mathrm{nd}}(A, B) \ge \frac{4 s}{(q+1)^2} \quad \left(\ge \frac{4s}{q^2} \text{ for even } q\right),$$
  via three exact polynomial identities (`16 g_1 g_2 <= (q^2 - 2s)^2 - x^2(2q^2 - 8q + 4s + 4 - x^2)` and its odd-$q$ refinements). Combined with the 4-edge path triangle inequality $D_B + D_A \le 3 C_{\mathrm{nd}} \Delta_{\mathrm{nd}} + 9 E_{\mathrm{rare}}$ and additive rare-color penalties ($p_{\min} \ge \frac{1}{2(q-1)}$), this collapsed the dimension threshold from $q^8$ (unconditional Shearer) $\to q^3$ (Fano $2^q$ bound) $\to (\frac{3}{2} + o(1)) q^2 \log q$ (Hamming-distance encoding).

## 01:55 — Local Block Event, 4-Cycle Separator, and Case B KL Deficit
- **Catch #4 (Chessboard support locality):** Initially defined good blocks via neighborhood sets $V_P^{(2)}(f)$, which depend on vertices outside $B_y$. Fixed by defining $P$-goodness strictly via vertex colors inside $B_y$ (Condition 1: $\ge 1 - \delta_{\mathrm{blk}}$ of $\pi_{B_y}$ in $P$; Condition 2: every color of $P(s)$ has density $\ge \beta_{\mathrm{face}}/|P(s)|$ on all $2d$ faces $F$).
- Proved compatibility of adjacent good blocks (Lemma 2.4) and resolved the Case B face-deficient blocks by partitioning $\Omega_{\mathrm{all\,bad}}$ via global block labels $\tau$ (cost $\le (q\log 2 + \log(4dq+1))/2^d$ per vertex — never used in the chessboard step!) and extracting a constant $\Omega(1/q)$ KL-divergence deficit via joint convexity of the perspective function $(p, r) \mapsto p \, d_{\mathrm{bin}}(r/p \| v)$.
- Proved the 4-cycle vertex separator bound (Lemma 5.2), noting that Case 2 ($A_2 \subsetneq A_1, B_1 \subsetneq B_2$) is vacuous for even $q$, eliminating the $W$-enlargement factor of 3 for even $q$.
- Proved maximal entropy of the weak limit $\mu = \lim \mu_{L_n}$ via the 6-line site-reflection gluing inequality $Z_{\mathbb{T}_{4L}^d} \ge \sum_\eta Z_{[0, 2L]^d}(\eta)^{2^d}$, and constructed $|\mathcal{M}(K_q)|$ pairwise mutually singular $(2\mathbb{Z})^d$-periodic maximal-entropy Gibbs states via $(2\mathbb{Z})^d$-tail ergodic decomposition.

## 02:02 — Implementation and Outward-Rounded Certification (`verify.py`)
- Built standalone zero-dependency verifier `submission/verify.py` supporting both 60-digit directed-rounding `decimal.Decimal` intervals (under bare `python3 -B -I`) and 50-digit `mpmath.iv` outward-rounded intervals.
- Caught and corrected three minor implementation/calibration items during testing:
  1. Optimized `iv_harper_exact` using exact integer comparison + bit-shift downward floor, cutting runtime from >60s to ~10s.
  2. Tightened the universal additive constant from $200$ to $250$ so $d \ge 3 q^2 \log q + 250$ covers $q = 7$ ($d_0(7) = 505$) and all $q \in [3, 44]$ with exact outward-rounded certification.
  3. Aligned the Markov factor in Case B ($\bar{\varepsilon}_{\mathrm{bad}} < \gamma_0 / 32$), the Case 2 bound ($2t \le d$), and the boundary-error margin ($\mathrm{drop} / 4$) identically between `solution.md` and `verify.py`.
- Ran fresh-copy verification under `python3 -B -I` (10.73s) and cross-checked with `mpmath.iv` (7.15s); both backends produced bit-for-bit identical certified verdicts:
  - Lemma 4.1: exact polynomial identities + 22,402 $(q, a, b, c)$ triples certified for $q \in [3, 25]$.
  - Theorem 2: certified $d_0(3)=146, d_0(4)=148, d_0(5)=303, d_0(6)=290, d_0(7)=505, d_0(8)=461, d_0(9)=767, d_0(10)=699, d_0(11)=1112, d_0(12)=1003, d_0(13)=1522, d_0(14)=1386, d_0(15)=2017, d_0(16)=1827, d_0(17)=2579, d_0(18)=2344, d_0(19)=3223, d_0(20)=2930, d_0(25)=5628, d_0(30)=6980$.
  - Theorem 1: certified $d \ge 3 q^2 \log q + 250$ for all $q \in [3, 44]$, monotone analytic tail $d \ge 3 q^2 \log q$ for all $q \ge 45$ ($R \le 0.98200 < 1$), and asymptotic constant check $C = 1.60$ for all $q \ge 10^{30}$ ($R \le 0.98239 < 1$).
  - Layer 3 exact $\mathbb{T}_4^2$ enumeration: $Z(\mathbb{T}_4^2, 3) = 2970$, 5/5 site-RP $\ge 0$, chessboard $[660, 468, 276, 228]$, gluing $918 \le 2970$, pushforward identity exact on $\mathbb{T}_4^2$ and $\mathbb{T}_8^3$, Edge-Shearer $7.99632 < 9.45593$.
  - Layer 4 negative controls: bond-RP exact failure ($-1/9 < 0$), unit-cube root $\sqrt{3/4} > 1/3$, tightness rejection at $d_0(q) - 1$ for $q \in \{3, 4, 5, 6, 8, 10\}$, and rejection of $(q = 3, d = 2)$.
