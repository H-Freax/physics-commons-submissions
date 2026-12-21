# Physics Commons PC-3111 — Partial Result Package

**Problem:** [PC-3111 — Many-copy Bell activation of a Bell-local bipartite bound entangled state](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3111)  
**Claim:** `partial result` (the core existential question of PC-3111 remains open; we prove four exact theorems delineating the obstruction boundary, analytic bipartite filtering activation, and direct-sum self-activation equivalence).

## Summary of Main Proved Results

1. **Theorem 1 (Fixed-Measurement Razborov PPT Obstruction):** For *every* integer $m \ge 1$ and *every* parameter $c \in (0, 1)$, no bipartite PPT state $\rho \in \mathrm{PPT}(\mathbb{C}^{4m} \otimes \mathbb{C}^{4m})$ (nor any tensor power or locally filtered image of a PPT state) can violate the Razborov Bell inequality $\mathcal{R}_c(m) \le \mathcal{L}_c(m)$ **under the specified Barizien–Brunner–Donnadieu–Sekatski (`arXiv:2612.24527`) rank-1 measurement strategy $\{|u_x\rangle, |v_y\rangle\}$**. For $c \le 1 - \frac{7}{4m}$ ($m \ge 2$) and for $c = \frac{1}{2}$ ($m \ge 3$), an explicit single-projector PPT dual certificate $Q = q_8 P_{\mathrm{anti}}$ proves $\max_{\mathrm{PPT}} \mathrm{Tr}(B_{\mathcal{R}_c}(m)\rho) = 0 < \mathcal{L}_c(m)$; for $c \in (1 - \frac{7}{4m}, 1)$, convexity in $c$ paired with a second single-projector dual $Q_1 = q_3 E_{S_{11}}$ at $c=1$ and the $2$-element classical strategy proves $\max_{\mathrm{PPT}} \mathrm{Tr}(B_{\mathcal{R}_c}(m)\rho) < \mathcal{L}_c(m)$ for all $m \ge 3$ (with exact rational certificates for $m = 1, 2$).
2. **Theorem 2 (Exact PPT = Separable Collapse for the Standard Hadamard-Coset Khot–Vishnoi Operator):** For *every* $n = 2^k \ge 2$ and *every* $\eta \in [0, \frac{1}{2}]$, the standard no-failure Khot–Vishnoi Bell operator $W_{\mathrm{KV}}(n, \eta)$ for the **Hadamard-coset basis measurements** of Palazuelos (`arXiv:1205.3118`) and Cavalcanti–Acín–Brunner–Vértesi (`arXiv:1207.5485`) admits the closed form $W_{\mathrm{KV}}(n, \eta) = \frac{1}{n}I_{n^2} + \frac{(1-2\eta)^2}{n}(n|\Phi_n^+\rangle\langle\Phi_n^+| + \mathbb{F} - 2D)$, and its exact PPT maximum equals its exact separable maximum $\frac{1}{n} + \frac{2(n-1)}{n^2}(1 - 2\eta)^2 \le \omega_c(\mathrm{KV}_{n,\eta})$. *(Theorems 1–2 apply strictly to these specified fixed measurements and do not rule out alternative or modified strategies, such as the concurrent failure-outcome KV functional of Zhang–Wang–Chen, `arXiv:2612.26335v2`, or the separate 964-copy Tiles PPT game claimed by Huff, `https://hexagonmath.org/2612.02235v1`.)*
3. **Theorem 3 (Explicit Analytic Bipartite $4 \times 3$ PPT Genuine Hidden Nonlocality & Alternative Smooth Haar Proof):** Applying $\mathcal{E}^{(\eta, v)} \otimes \mathrm{id}_3$ ($v = \frac{1999}{2000}$, $\eta = 10^{-7}$) to Vértesi–Brunner's $3 \times 3$ PPT state $\varrho_{\mathrm{VB}}$ gives an explicit $4 \times 3$ PPT state $\rho_L$ with single-copy all-POVM LHS (hence LHV) locality that violates $I_3 \le 0$ by $+9.5619211245 \times 10^{-5} > 0$ after a single local projective filter. All-POVM locality of $\rho_L$ at $v = \frac{1999}{2000}$ already follows from **Sekatski et al.** (`arXiv:2304.03888`, Lemma 2 & Result 2, allowing $\eta \le (1-v)^2 = 2.5 \times 10^{-7}$); Lemma 3.1 provides an alternative smooth power-law covariant Haar response proof ($\eta \le \frac{d \cdot d!(1-v)^{d-1}}{\prod_{j=1}^d (dv + j(1-v))}$), which strictly improves upon $(1-v)^{d-1}$ in the lower-visibility regime (e.g., $v \in [\frac{1}{4}, \frac{\sqrt{57}-5}{4})$ for $d = 3$).
4. **Theorem 4 (Direct-Sum Tuple Reduction for PPT / Jointly Undistillable Tuples & One-Pass Adaptive/Product Measurement No-Go):** PC-3111 admits a positive PPT solution iff there exists a finite tuple $(\rho_1, \dots, \rho_k)$ of PPT single-copy all-POVM Bell-local states whose tensor product is Bell-nonlocal (and likewise for $E_D = 0$ provided the joint tensor product satisfies $E_D(\rho_1 \otimes \dots \otimes \rho_k) = 0$, avoiding the flag-pooling distillation obstruction of Shor–Smolin–Terhal, `quant-ph/0010054`, Eqs. (3)–(5)). Conversely, single-copy all-POVM LHV states cannot be activated by convex mixtures of product collective measurements, and single-copy all-POVM LHS ($A \to B$) states cannot be activated by convex mixtures of product or **one-pass adaptive sequential measurements on Alice's $k$ subsystems that measure each Alice subsystem once (with choices based on earlier outcomes)**, even with arbitrary entangled measurements on Bob's side.

## Reproduction Instructions

`submission/verify.py` uses **only the Python 3 standard library** (zero third-party packages) and verifies every algebraic identity, exact rational/interval PSD dual certificate, polynomial positivity check, bipartite $4 \times 3$ PPT construction, and negative/falsification control in `< 1` second:

```sh
python3 -B -I -W error submission/verify.py
```

Expected exit code: `0`, ending with `VERDICT_JSON: {... "status": "PASS"}` matching `submission/check_output.txt` and `check_output.txt`.

## File Inventory

- `README.md` — overview, reproduction command, and file inventory.
- `log.md` — timestamped research, computation, verification, and revision log.
- `submission/solution.md` — complete, self-contained mathematical proof manuscript.
- `submission/verify.py` — standalone exact-rational and outward-rounded interval verifier (stdlib-only).
- `submission/check_output.txt` and `check_output.txt` — exact stdout from running `verify.py` on a clean isolated copy with `python3 -B -I -W error`.
