# Structural Obstructions, Analytic Bipartite Filtering Activation, and Direct-Sum Equivalence for Many-Copy Bell Activation of Bound Entanglement (PC-3111)

## 1. Problem Statement and Scope of Results

**Physics Commons PC-3111** asks whether there exists a finite-dimensional bipartite entangled state $\rho$ on $\mathbb{C}^{d_A} \otimes \mathbb{C}^{d_B}$ satisfying all three properties simultaneously:
1. **Zero distillable entanglement** under LOCC (in particular, any state with positive partial transpose, $\rho^{T_B} \succeq 0$, satisfies $E_D(\rho) = 0$ unconditionally);
2. **Single-copy Bell-locality for all general POVMs**: every single-copy bipartite Bell experiment on $\rho$ with arbitrary finite sets of local POVMs $\{M_{a|x}\}, \{N_{b|y}\}$ admits a local hidden-variable (LHV) decomposition;
3. **Many-copy Bell-nonlocality without filtering or communication**: there exists a finite $k \ge 2$ such that a single collective local measurement on each party's $k$ subsystems applied to $\rho^{\otimes k}$ violates a bipartite Bell inequality (with no classical communication, no local filtering conditioned on success, and no discarded trials).

**Scope (Partial Result).** The full existential question of PC-3111 remains open. In this manuscript we establish **four rigorous, completely self-contained theorems** that sharply delineate the mathematical boundary of PC-3111:

- **Theorem 1 (PPT Obstruction for the Fixed-Measurement Razborov Bell Operator):** For *every* integer $m \ge 1$ and *every* parameter $c \in (0, 1)$, no bipartite PPT state $\rho \in \mathrm{PPT}(\mathbb{C}^{4m} \otimes \mathbb{C}^{4m})$—and hence no tensor power $\rho_0^{\otimes k}$ or locally filtered image of any PPT state—can violate the Razborov Bell inequality $\mathcal{R}_c(m) \le \mathcal{L}_c(m)$ **under the specified Barizien–Brunner–Donnadieu–Sekatski (`arXiv:2612.24527`) rank-1 measurement strategy $\{|u_x\rangle, |v_y\rangle\}$**. In particular, for all $c \le 1 - \frac{7}{4m}$ ($m \ge 2$) and for the canonical choice $c = \frac{1}{2}$ for all $m \ge 3$, we exhibit an explicit single-projector dual certificate $Q = q_8 P_{\mathrm{anti}} \succeq 0$ proving $\max_{\rho \in \mathrm{PPT}} \mathrm{Tr}(B_{\mathcal{R}_c}(m)\rho) = 0 < \mathcal{L}_c(m)$; for the complementary regime $c \in (1 - \frac{7}{4m}, 1)$, convexity in $c$ paired with a second single-projector dual $Q_1 = q_3 E_{S_{11}}$ at $c=1$ and an explicit $2$-element classical strategy proves $\max_{\rho \in \mathrm{PPT}} \mathrm{Tr}(B_{\mathcal{R}_c}(m)\rho) < \mathcal{L}_c(m)$ for all $m \ge 3$ (and unconditionally for $m = 1, 2$ via exact rational certificates).
- **Theorem 2 (Explicit Evaluation, Closed Form, and Direct PPT Dual Certificate for the Standard Hadamard-Coset Khot–Vishnoi Bell Operator):** For *every* $n = 2^k \ge 2$ and *every* noise parameter $\eta \in [0, \frac{1}{2}]$, the standard no-failure Khot–Vishnoi Bell operator $W_{\mathrm{KV}}(n, \eta)$ defined by the **Hadamard-coset basis measurements** of Palazuelos (`arXiv:1205.3118`) and Cavalcanti–Acín–Brunner–Vértesi (`arXiv:1207.5485`) admits the exact $(H_n \otimes H_n)$-invariant closed form
  $$W_{\mathrm{KV}}(n, \eta) = \frac{1}{n} I_{n^2} + \frac{(1 - 2\eta)^2}{n}\left(n |\Phi_n^+\rangle\langle\Phi_n^+| + \mathbb{F} - 2D\right),$$
  and its exact maximum over all PPT states coincides identically with its maximum over separable states:
  $$\max_{\rho \in \mathrm{PPT}(\mathbb{C}^n \otimes \mathbb{C}^n)} \mathrm{Tr}\!\left(W_{\mathrm{KV}}(n, \eta)\,\rho\right) = \max_{\rho \in \mathrm{SEP}(\mathbb{C}^n \otimes \mathbb{C}^n)} \mathrm{Tr}\!\left(W_{\mathrm{KV}}(n, \eta)\,\rho\right) = \frac{1}{n} + \frac{2(n-1)}{n^2}(1 - 2\eta)^2 \le \omega_c(\mathrm{KV}_{n,\eta}).$$
  *Attribution to Park et al. (`arXiv:2301.03849v2`) & specific contribution:* Because $W_{\mathrm{KV}}(n, \eta)$ is invariant under the signed-permutation (hyperoctahedral) group $H_n \otimes H_n$, signed-permutation twirling preserves the KV expectation value and sends every PPT competitor into an $(H_n \otimes H_n)$-invariant PPT state, which is already guaranteed to be separable by **Park, Jung, Park, and Youn** (*A universal framework for entanglement detection under group symmetry*, `https://arxiv.org/abs/2301.03849v2`, **Corollary 3.8** and **Theorem 4.1**). Thus the qualitative PPT = Separable collapse follows directly from Park et al. once the $(H_n \otimes H_n)$ invariance of $W_{\mathrm{KV}}(n, \eta)$ is established; our specific contribution in Theorem 2 is (i) the explicit four-operator closed form of $W_{\mathrm{KV}}(n, \eta)$, (ii) the exact closed-form optimum $\beta_{\mathrm{PPT}}(n, \eta) = \frac{1}{n} + \frac{2(n-1)}{n^2}(1-2\eta)^2$, and (iii) the elementary, self-contained **three-term analytic PPT dual certificate** $P + Q^{T_B} = \beta_{\mathrm{PPT}} I_{n^2} - W_{\mathrm{KV}}(n, \eta)$ matched by the explicit separable state $\rho_{\mathrm{sep}} = 2^{-n}\sum_{a\in\{\pm 1\}^n}(|a\rangle\langle a|/n)^{\otimes 2}$.
  *Scope & concurrent strategies:* Theorems 1 and 2 establish exact PPT obstructions specifically for the stated fixed-measurement Razborov operator $B_{\mathcal{R}_c}(m)$ and standard no-failure Hadamard-coset Khot–Vishnoi operator $W_{\mathrm{KV}}(n, \eta)$ (not over arbitrary measurements for those inequalities). They also do not rule out alternative or modified multi-copy frameworks—in particular, the concurrent failure-outcome Khot–Vishnoi functional of **Zhang, Wang, and Chen** (`arXiv:2612.26335v2`, Eq. (7), which incorporates the joint-success frequency $Q$ to prove distillability implies many-copy Bell nonlocality while leaving bound entanglement open) and the separate many-copy bipartite nonlocal game on $964$ copies of the two-qutrit Tiles PPT state claimed by **Huff** (`https://hexagonmath.org/2612.02235v1`, which achieves perfect play without filtering or communication on a PPT state not shown to be single-copy all-POVM Bell-local).
- **Theorem 3 (Explicit Analytic Bipartite $4 \times 3$ PPT Genuine Hidden Nonlocality & Alternative Smooth Haar Response Proof):** Applying the noise-plus-erasure channel $\mathcal{E}^{(\eta, v)} \otimes \mathrm{id}_3$ with rational parameters $v = \frac{1999}{2000}$ and $\eta = 10^{-7}$ to the $3 \times 3$ PPT state $\varrho_{\mathrm{VB}}$ of Vértesi–Brunner (`arXiv:1405.4502`) yields an explicit bipartite $4 \times 3$ PPT state $\rho_L$ that: (i) has $E_D(\rho_L) = 0$ (PPT), (ii) admits an exact analytic single-copy all-POVM local hidden-state (LHS) model (hence is single-copy all-POVM Bell-local), and (iii) after a single local projective filter $F_A = I_3 \oplus 0$ on Alice's side, strictly violates Vértesi–Brunner's bipartite Bell inequality $I_3 \le 0$ with exact algebraic value $I_{\mathrm{filt}} \approx +9.5619211245 \times 10^{-5} > 0$.
  *Attribution to Sekatski et al. (`arXiv:2304.03888`):* The incompatibility-breaking criterion $\eta \le (1 - v)^{d - 1}$ of **Sekatski, Giraud, Uola, and Brunner** (*Unlimited One-Way Steering*, PRL 131, 110201, 2023, `arXiv:2304.03888`, Lemma 2 and Result 2) for the exact same noise-plus-erasure channel **already certifies** all-POVM unsteerability/locality of $\rho_L$ at $v = \frac{1999}{2000}$ and $\eta = 10^{-7}$, allowing efficiencies up to $(1 - v)^2 = 2.5 \times 10^{-7}$. In Lemma 3.1 we give an alternative smooth power-law covariant Haar response proof ($p(a|\psi) \propto |\langle \phi_{a,k}|\psi\rangle|^{2r}$, yielding $\eta \le \frac{d \cdot d!\,(1-v)^{d-1}}{\prod_{j=1}^d (dv + j(1-v))}$), which gives a tighter threshold than $(1-v)^{d-1}$ in the *lower-visibility* regime (e.g., $v \in [\frac{1}{4}, \frac{\sqrt{57}-5}{4}) \approx [0.25, 0.6375)$ at $d = 3$, attaining $\eta_{\max} = 1$ at $v = \frac{1}{d+1}$), while Sekatski et al.'s step-function bound is tighter near $v \to 1$ ($\frac{2}{3}$ factor at $d = 3$). Combining either criterion with $\varrho_{\mathrm{VB}}$ gives an explicit SDP-free bipartite $4 \times 3$ PPT example of genuine hidden nonlocality (complementing the tripartite SDP-based construction of Tendick–Kampermann–Bruß, `arXiv:1904.07899`).
- **Theorem 4 (Direct-Sum Self-Activation Equivalence & One-Pass Adaptive/Product Measurement No-Go):**
  (a) Extending the shared-flag two-input self-activation construction and gap halving ($2 + \Delta/2$) of **Navascués and Vértesi** for CHSH (`https://arxiv.org/abs/1010.5191v3`, Eq. (10)) to arbitrary finite $k$-tuples, arbitrary bipartite Bell inequalities, coherent cross-block POVMs, and bound-entanglement constraints: PC-3111 admits a positive PPT solution if and only if there exists a finite tuple $(\rho_1, \dots, \rho_k)$ of finite-dimensional bipartite PPT single-copy all-POVM Bell-local states whose tensor product $\rho_1 \otimes \dots \otimes \rho_k$ violates a bipartite Bell inequality without filtering or communication (achieving $L + \frac{k!}{k^k}(Q - L) > L$). More generally, for zero-distillable states, the same flagged direct-sum construction $\rho = \frac{1}{k}\bigoplus_{j=1}^k |jj\rangle\langle jj| \otimes \rho_j$ yields a zero-distillable solution **provided the joint tensor product satisfies $E_D(\rho_1 \otimes \dots \otimes \rho_k) = 0$** (by LOCC monotonicity of $E_D$); without joint undistillability (or PPTness), measuring the flags across copies would allow different $\rho_j$ to be pooled for distillation as in the conditional superactivation argument of **Shor, Smolin, and Terhal** (`quant-ph/0010054`, Eqs. (3)–(5)).
  (b) No state with a single-copy all-POVM LHV model can be activated on $\rho^{\otimes k}$ by product or convex-mixture-of-product collective measurements on both sides, and no state with a single-copy all-POVM LHS model ($A \to B$) can be activated on $\rho^{\otimes k}$ by any convex mixture of **product or one-pass adaptive sequential measurements on Alice's $k$ subsystems that measure each Alice subsystem once (with each subsystem's POVM chosen based on earlier outcomes)**, even with arbitrary entangled measurements on Bob's $k$ subsystems.

All algebraic identities, positive-semidefinite dual certificates, polynomial positivity checks, interval bounds, and falsification controls are independently verified by the standard-library-only script `verify.py`. Section 6 records additional numerical diagnostics from two-copy see-saw and homotopy searches on low-dimensional PPT families.

---

## 2. Theorem 1: Universal PPT Obstruction for the Razborov Bell Test

### 2.1 Setup and Exact 9-Parameter $S_{4m-1}$-Invariant Reduction

Following Barizien–Brunner–Donnadieu–Sekatski (`arXiv:2612.24527`), let $m \ge 1$ be an integer, set $N := 4m - 1$ and $D := 4m = N + 1$, and let $\mathcal{P}_m$ be the family of $m$-element subsets of $\{1, \dots, N\}$. For $r \in \{0, 1\}$, define
$$M_r := \{(x, y) \in \mathcal{P}_m \times \mathcal{P}_m : |x \cap y| = r\}.$$
For any $c \in (0, 1)$, the Razborov Bell functional on binary-outcome distributions $P(a, b | x, y)$ ($a, b \in \{0, 1\}$) is
$$\mathcal{R}_c(m) := c\, p_0 - p_1 \le \mathcal{L}_c(m), \qquad p_r := \frac{1}{|M_r|} \sum_{(x, y) \in M_r} P(1, 1 | x, y),$$
where $\mathcal{L}_c(m) := \max_{A, B: \mathcal{P}_m \to \{0, 1\}} \left(c\,\mathbb{E}_{M_0}[A(x)B(y)] - \mathbb{E}_{M_1}[A(x)B(y)]\right)$ is the exact local hidden-variable bound.

In the Barizien–Brunner–Donnadieu–Sekatski quantum strategy on $\mathbb{C}^D \otimes \mathbb{C}^D$ with orthonormal basis $\{|0\rangle, |1\rangle, \dots, |N\rangle\}$, Alice and Bob use rank-1 projectors onto the real unit vectors
$$|u_x\rangle := \frac{|0\rangle + \sum_{i \in x} |i\rangle}{\sqrt{m+1}}, \qquad |v_y\rangle := \frac{|0\rangle - \sum_{j \in y} |j\rangle}{\sqrt{m+1}}.$$
The corresponding Razborov Bell operator is
$$B_{\mathcal{R}_c}(m) = c\, B_0(m) - B_1(m), \qquad B_r(m) := \frac{1}{|M_r|} \sum_{(x, y) \in M_r} |u_x\rangle\langle u_x| \otimes |v_y\rangle\langle v_y|.$$
Define the maximal PPT value
$$f_m(c) := \max_{\rho \in \mathrm{PPT}(\mathbb{C}^D \otimes \mathbb{C}^D)} \mathrm{Tr}\!\left(B_{\mathcal{R}_c}(m)\,\rho\right).$$
Since $f_m(c)$ is a pointwise supremum of affine functions of $c$, **$f_m(c)$ is convex in $c$** on $[0, 1]$, and since $B_0(m) \succeq 0$, $f_m(c)$ is non-decreasing in $c$.

**Theorem 1 (Fixed-Measurement Razborov PPT Obstruction).** *For every integer $m \ge 1$ and every $c \in (0, 1)$, under the specified Barizien–Brunner–Donnadieu–Sekatski rank-1 measurement strategy $\{|u_x\rangle, |v_y\rangle\}$ defining $B_{\mathcal{R}_c}(m)$,*
$$f_m(c) < \mathcal{L}_c(m).$$
*Moreover, for every $m \ge 2$ and every $c \le 1 - \frac{7}{4m}$ (and also for the canonical parameter $c = \frac{1}{2}$ at $m = 3$, hence for all $m \ge 3$ at $c = \frac{1}{2}$),*
$$f_m(c) = 0 < \mathcal{L}_c(m).$$
*(This bound applies to the specified measurement strategy $\{|u_x\rangle, |v_y\rangle\}$ and does not optimize over arbitrary local measurements for $\mathcal{R}_c(m)$.)*

### 2.2 Elementary Classical Lower Bounds on $\mathcal{L}_c(m)$

**Lemma 1.1.** *For every $m \ge 1$ and every $k \in \{1, \dots, m\}$, the deterministic local strategy $A(x) = \mathbf{1}[\{1, \dots, k\} \subseteq x]$, $B(y) = \mathbf{1}[\{1, \dots, k\} \cap y = \emptyset]$ yields*
$$\mathcal{L}_c(m) \ge g_k(c; m) := \frac{\binom{m}{k}}{\binom{N}{k}}\left(c - 1 + \frac{k}{m}\right).$$

*Proof.* Under the uniform distribution on $M_0$ ($|x \cap y| = 0$), $\{1, \dots, k\} \subseteq x$ automatically implies $\{1, \dots, k\} \cap y = \emptyset$, so $p_0 = \binom{m}{k}/\binom{N}{k}$. Under the uniform distribution on $M_1$ ($|x \cap y| = 1$), writing $x \cap y = \{e\}$, the joint event $\{1, \dots, k\} \subseteq x$ and $\{1, \dots, k\} \cap y = \emptyset$ holds if and only if $\{1, \dots, k\} \subseteq x \setminus \{e\}$. By $S_N$-symmetry, $x \setminus \{e\}$ is a uniformly random $(m-1)$-subset of $\{1, \dots, N\}$, so $p_1 = \binom{m-1}{k}/\binom{N}{k} = (1 - \frac{k}{m}) p_0$. Hence $\mathcal{L}_c(m) \ge c p_0 - p_1 = g_k(c; m)$. In particular:
- For $m = 1, k = 1$: $g_1(c; 1) = \frac{c}{3}$ for all $c \in (0, 1]$.
- For $m = 2, k = 2$: $g_2(c; 2) = \frac{c}{21}$ for all $c \in (0, 1]$.
- For $m \ge 2, k = 2$: $g_2(c; m) = \frac{m(m-1)}{(4m-1)(4m-2)}(c - 1 + \frac{2}{m})$, which satisfies
  $$g_2\!\left(1 - \frac{7}{4m}; m\right) = \frac{m - 1}{8(4m - 1)(2m - 1)} > 0, \qquad g_2(1; m) = \frac{m - 1}{(4m - 1)(2m - 1)}.$$
Also, taking $k = m$ gives $\mathcal{L}_c(m) \ge c/\binom{4m-1}{m} > 0$ for all $m \ge 1, c > 0$. $\square$

### 2.3 Proof of Theorem 1 for $m = 1$

For $m = 1$ ($N = 3, D = 4$), direct calculation of the exact rational $16 \times 16$ matrices $B_0(1)$ and $B_1(1)$ shows that the spectrum of $B_0(1) - B_1(1)$ is
$$\left\{0^{(7)},\ \frac{1}{24}^{(1)},\ \frac{1}{6}^{(2)},\ \frac{-1 \pm \sqrt{129}}{48}^{(1)},\ \frac{-1 \pm \sqrt{3}}{12}^{(2)}\right\},$$
so $\lambda_{\max}(B_0(1) - B_1(1)) = \frac{\sqrt{129} - 1}{48} < \frac{1}{4}$ (equivalently, $\frac{1}{4} I_{16} - (B_0(1) - B_1(1)) \succ 0$, certified via Sylvester pivots in `verify.py`). Since $f_1(0) \le 0$ (as $-B_1(1) \preceq 0$) and $f_1(1) \le \lambda_{\max}(B_0(1) - B_1(1)) < \frac{1}{4}$, convexity of $f_1(c)$ on $[0, 1]$ yields
$$f_1(c) \le (1 - c) f_1(0) + c f_1(1) < \frac{c}{4} < \frac{c}{3} = g_1(c; 1) \le \mathcal{L}_c(1) \qquad \forall c \in (0, 1].$$

### 2.4 Reduced 9-Parameter $S_N$-Invariant Algebra for $m \ge 2$

Let $m \ge 2$ ($N = 4m - 1 \ge 7$). Decompose $\mathbb{C}^D = \mathbb{C}|0\rangle \oplus \mathbb{C}|e\rangle \oplus W$, where $|e\rangle := \frac{1}{\sqrt{N}}\sum_{i=1}^N |i\rangle$ and $W := \{|w\rangle \in \mathrm{span}\{|1\rangle, \dots, |N\rangle\} : \langle e | w \rangle = 0\}$ is the $(N-1)$-dimensional standard irreducible representation of $S_N$. Writing $|w_x\rangle := P_W \sum_{i \in x} |i\rangle \in W$ and $s := \sqrt{1 + m^2/N}$, we have
$$|u_x\rangle = \frac{s|\phi_A\rangle + |w_x\rangle}{\sqrt{m+1}}, \qquad |v_y\rangle = \frac{s|\phi_B\rangle - |w_y\rangle}{\sqrt{m+1}},$$
where $|\phi_A\rangle := \frac{1}{s}(|0\rangle + \frac{m}{\sqrt{N}}|e\rangle)$ and $|\phi_B\rangle := \frac{1}{s}(|0\rangle - \frac{m}{\sqrt{N}}|e\rangle)$ are real unit vectors orthogonal to $W$. Define local real orthogonal projectors $P_A := |\phi_A\rangle\langle\phi_A| + P_W$ and $P_B := |\phi_B\rangle\langle\phi_B| + P_W$. Because $P_A, P_B$ are real, $(P_A \otimes P_B) X^{T_B} (P_A \otimes P_B) = ((P_A \otimes P_B) X (P_A \otimes P_B))^{T_B}$, and every $|u_x\rangle \otimes |v_y\rangle$ lies in $\mathrm{range}(P_A \otimes P_B) = (\mathbb{C}|\phi_A\rangle \oplus W) \otimes (\mathbb{C}|\phi_B\rangle \oplus W)$.

By Schur's lemma for the simultaneous $S_N$-action $P_\pi \otimes P_\pi$ combined with the involutory symmetry $(A \leftrightarrow B,\ |\phi_A\rangle \leftrightarrow |\phi_B\rangle,\ W \mapsto -W)$ that leaves $B_0(m)$ and $B_1(m)$ invariant, the relevant real symmetric subalgebra decomposes into five orthogonal isotypic blocks:
1. **Trivial $2 \times 2$ block** (multiplicity $1$), spanned by $|T_1\rangle = |\phi_A, \phi_B\rangle$ and $|T_2\rangle = |\Phi_W\rangle = \frac{1}{\sqrt{N-1}} \sum_{k=1}^{N-1} |w_k, w_k\rangle$, with basis operators $E_{T_{11}} = |T_1\rangle\langle T_1|$, $E_{T_{12}} = |T_1\rangle\langle T_2| + |T_2\rangle\langle T_1|$, $E_{T_{22}} = |T_2\rangle\langle T_2|$;
2. **Standard $(S_-, S_3)$ $2 \times 2$ block** (multiplicity $N-1$), spanned for each orthonormal basis vector $|w_k\rangle \in W$ by $|S_-(k)\rangle = \frac{1}{\sqrt{2}}(|\phi_A, w_k\rangle - |w_k, \phi_B\rangle)$ and $|S_3(k)\rangle = \sqrt{\frac{N}{N-2}}(\sum_{i=1}^N (w_k)_i |i,i\rangle - \frac{1}{\sqrt{N}}(|e, w_k\rangle + |w_k, e\rangle)) \in W \otimes W$, with summed basis operators $E_{S_{11}}, E_{S_{12}}, E_{S_{22}}$;
3. **Standard $S_+$ $1 \times 1$ block** (multiplicity $N-1$), spanned by $|S_+(k)\rangle = \frac{1}{\sqrt{2}}(|\phi_A, w_k\rangle + |w_k, \phi_B\rangle)$, with projector $E_{S_+}$;
4. **Symmetric traceless $W \otimes W$ block** $V_{(N-2, 2)}$ (multiplicity $d_{\mathrm{sym}} = \frac{N(N-3)}{2}$), with projector $P_{\mathrm{sym}}$;
5. **Antisymmetric $W \otimes W$ block** $V_{(N-2, 1, 1)}$ (multiplicity $d_{\mathrm{anti}} = \frac{(N-1)(N-2)}{2}$), with projector $P_{\mathrm{anti}}$.

In the ordered 9-operator basis $(E_{T_{11}}, E_{T_{12}}, E_{T_{22}}, E_{S_{11}}, E_{S_{12}}, E_{S_{22}}, E_{S_+}, P_{\mathrm{sym}}, P_{\mathrm{anti}})$, an operator $X = \sum_{j=0}^8 x_j E_j$ is positive semidefinite if and only if
$$\begin{pmatrix} x_0 & x_1 \\ x_1 & x_2 \end{pmatrix} \succeq 0, \qquad \begin{pmatrix} x_3 & x_4 \\ x_4 & x_5 \end{pmatrix} \succeq 0, \qquad x_6 \ge 0,\quad x_7 \ge 0,\quad x_8 \ge 0.$$
This 9-dimensional subalgebra is **strictly closed under partial transposition $T_B$**, which acts as the exact $9 \times 9$ involutory matrix ($\mathrm{PT}_9^2 = I_9$):
- $T_B(E_{T_{11}}) = E_{T_{11}}$, $T_B(E_{S_{12}}) = E_{S_{12}}$;
- On $\{E_{T_{12}}, E_{S_{11}}, E_{S_+}\}$:
  $$T_B(E_{T_{12}}) = \frac{1}{\sqrt{N-1}}(E_{S_+} - E_{S_{11}}), \qquad T_B(E_{S_{11}}) = \frac{1}{2}(E_{S_{11}} + E_{S_+}) - \frac{\sqrt{N-1}}{2} E_{T_{12}}, \qquad T_B(E_{S_+}) = \frac{1}{2}(E_{S_{11}} + E_{S_+}) + \frac{\sqrt{N-1}}{2} E_{T_{12}};$$
- On $\{E_{T_{22}}, E_{S_{22}}, P_{\mathrm{sym}}, P_{\mathrm{anti}}\}$:
  $$T_B(E_{T_{22}}) = \frac{1}{N-1}(E_{T_{22}} + E_{S_{22}} + P_{\mathrm{sym}} - P_{\mathrm{anti}}), \qquad T_B(E_{S_{22}}) = E_{T_{22}} + \frac{N-3}{N-2} E_{S_{22}} - \frac{1}{N-2} P_{\mathrm{sym}} + \frac{1}{N-2} P_{\mathrm{anti}},$$
  $$T_B(P_{\mathrm{anti}}) = -\frac{N-2}{2} E_{T_{22}} + \frac{1}{2}(E_{S_{22}} + P_{\mathrm{sym}} + P_{\mathrm{anti}}), \qquad T_B(P_{\mathrm{sym}}) = I_{W\otimes W} - T_B(E_{T_{22}}) - T_B(E_{S_{22}}) - T_B(P_{\mathrm{anti}}).$$

Evaluating $B_r(m)$ ($r \in \{0, 1\}$) using $\|w_x\|^2 = m - \frac{m^2}{N}$, $\langle w_x | w_y \rangle = r - \frac{m^2}{N}$, $\langle w_x + w_y | w_{x \cap y} \rangle = 2(r - \frac{mr}{N})$, and $\|w_{x \cap y}\|^2 = r - \frac{r^2}{N}$ gives exact closed-form coordinates for $B_0(m)$ and $B_1(m)$ (verified against the full $64 \times 64$ matrices at $m = 2$ in `verify.py` via exact trace and Frobenius norm equality).

### 2.5 Exact Single-Projector Dual Certificate for $c \le 1 - \frac{7}{4m}$ (All $m \ge 2$) and $c = \frac{1}{2}$ (All $m \ge 3$)

To prove $f_m(c) \le 0$, it suffices to exhibit $P, Q \succeq 0$ such that $B_1(m) - c B_0(m) = P + Q^{T_B}$, because then for every PPT state $\rho$,
$$\mathrm{Tr}\!\left((c B_0(m) - B_1(m))\,\rho\right) = -\mathrm{Tr}(P\rho) - \mathrm{Tr}(Q \rho^{T_B}) \le 0.$$
Choose the **single-projector** dual operator
$$Q(m, c) := q_8(m, c)\, P_{\mathrm{anti}} \succeq 0, \qquad q_8(m, c) := \frac{2}{N - 2}\cdot\frac{c}{1 - c}\cdot\frac{1}{(N - 1)(m + 1)^2} > 0.$$
Set $P(m, c) := B_1(m) - c B_0(m) - q_8(m, c) P_{\mathrm{anti}}^{T_B}$. Using $P_{\mathrm{anti}}^{T_B} = -\frac{N-2}{2} E_{T_{22}} + \frac{1}{2}(E_{S_{22}} + P_{\mathrm{sym}} + P_{\mathrm{anti}})$:
- **Trivial $2 \times 2$ block:** Writing $v_1 = \frac{s^2}{m+1}$ and $v_2(r) = -\frac{r - m^2/N}{\sqrt{N-1}(m+1)}$ (so $(v_2(1) - v_2(0))^2 = \frac{1}{(N-1)(m+1)^2}$), we have $P_{T_{11}} = (1-c) v_1^2 > 0$ and
  $$\det(P_{\mathrm{triv}}) = v_1^2\!\left[(1-c)\frac{N-2}{2} q_8(m, c) - c\,(v_2(1) - v_2(0))^2\right] \equiv 0$$
  identically for all $m \ge 2$ and all $c \in (0, 1)$, hence $P_{\mathrm{triv}} \succeq 0$.
- **Remaining blocks at $c_0(m) = 1 - \frac{7}{4m}$ ($\alpha = \frac{7}{4}$):** Direct rational simplification gives
  $$P_{S_+} = \frac{3(m^2 + 4m - 1)}{8(m+1)^2(2m-1)(4m-1)} > 0, \qquad P_{\mathrm{sym}} = \frac{5m^2 + 221m - 112}{112(m+1)^2(2m-1)(4m-3)(4m-1)} > 0,$$
  $$P_{\mathrm{anti}} = \frac{3m(30m - 11)}{56(m+1)^2(2m-1)(4m-3)(4m-1)} > 0, \qquad P_{S_{11}} = \frac{(30m - 11)(m^2 + 4m - 1)}{8(m+1)^2(2m-1)(4m-1)^2} > 0,$$
  $$\det(P_{S_- 3}) = \frac{3(18m - 7)(m^2 + 4m - 1)}{112(m+1)^4(2m-1)^2(4m-3)(4m-1)} > 0.$$
  Writing $m = k + 2$ ($k \ge 0$), $5m^2 + 221m - 112 = 5k^2 + 241k + 350 > 0$, and every other factor is manifestly positive for all $m \ge 2$. Therefore $P(m, c_0(m)) \succeq 0$ for all $m \ge 2$, proving $f_m(c_0(m)) \le 0$. By monotonicity ($B_0(m) \succeq 0$), $f_m(c) \le 0$ for all $m \ge 2$ and all $c \le 1 - \frac{7}{4m}$. Since the separable product state $|\phi_A^\perp, \phi_B^\perp\rangle$ (orthogonal to $P_A \otimes P_B$) achieves $0$, we have $f_m(c) = 0$.
- **Canonical $c = \frac{1}{2}$ for all $m \ge 3$:** At $c = \frac{1}{2}$, $q_8(m, \frac{1}{2}) = \frac{1}{(m+1)^2(2m-1)(4m-3)}$, and
  $$P_{S_+} = \frac{(m-2)(m^2+4m-1)}{4(m+1)^2(2m-1)(4m-1)}, \qquad P_{\mathrm{sym}} = \frac{m(5m^2 - 11m - 8)}{8(m+1)^2(2m-1)(4m-3)(4m-1)},$$
  $$P_{\mathrm{anti}} = \frac{(m-2)(2m^2+7m-2)}{4(m+1)^2(2m-1)(4m-3)(4m-1)}, \qquad \det(P_{S_- 3}) = \frac{(m-2)(2m+1)(m^2+4m-1)}{8(m+1)^4(2m-1)^2(4m-3)(4m-1)}.$$
  Writing $m = k + 3$ ($k \ge 0$), $5m^2 - 11m - 8 = 5k^2 + 19k + 4 > 0$, so $P(m, \frac{1}{2}) \succeq 0$ and $f_m(\frac{1}{2}) = 0$ for **all** $m \ge 3$.

### 2.6 Complementary Regime $c \in (1 - \frac{7}{4m}, 1)$ for All $m \ge 2$

Consider $D(m) := B_0(m) - B_1(m)$ (the $c = 1$ operator). Its $(T_1, T_1)$ entry vanishes identically ($D_{T_{11}} = 0$), while $D_{T_{12}} = \frac{\sqrt{2}(m^2+4m-1)}{2(m+1)^2\sqrt{2m-1}(4m-1)} > 0$. Choose the single-projector dual
$$Q_1(m) := q_3(m)\, E_{S_{11}} \succeq 0, \qquad q_3(m) := \frac{2 D_{T_{12}}}{\sqrt{N - 1}} = \frac{m^2 + 4m - 1}{(m+1)^2(2m-1)(4m-1)} > 0.$$
Setting $M(m) := D(m) + Q_1(m)^{T_B}$, we have $D(m) = M(m) - Q_1(m)^{T_B}$, so $f_m(1) \le \lambda_{\max}(M(m))$. Using $E_{S_{11}}^{T_B} = -\frac{\sqrt{N-1}}{2} E_{T_{12}} + \frac{1}{2}(E_{S_{11}} + E_{S_+})$, both $M_{T_{12}} = 0$ and $M_{S_{11}} = 0$ vanish identically, and $M_{S_+} = \tau(m) := \frac{m^2 + 4m - 1}{(m+1)^2(2m-1)(4m-1)}$. Checking every block of $\tau(m) I - M(m)$ for all $m \ge 2$:
$$\tau - M_{T_{22}} = \frac{3}{2(m+1)^2(2m-1)} > 0, \qquad \tau - M_{\mathrm{sym}} = \frac{8m^3 + 24m^2 - 30m + 5}{2(m+1)^2(2m-1)(4m-3)(4m-1)} > 0,$$
$$\tau - M_{\mathrm{anti}} = \frac{8m^3 + 28m^2 - 36m + 7}{2(m+1)^2(2m-1)(4m-3)(4m-1)} > 0, \qquad \det(\tau I_2 - M_{S_-3}) = \frac{(m^2+4m-1)(8m^3+28m^2-36m+7)}{2(m+1)^4(2m-1)^2(4m-3)(4m-1)^2} > 0,$$
where for $m = k + 2$ ($k \ge 0$), $8m^3 + 24m^2 - 30m + 5 = 8k^3 + 72k^2 + 162k + 105 > 0$ and $8m^3 + 28m^2 - 36m + 7 = 8k^3 + 76k^2 + 172k + 111 > 0$. Hence $f_m(1) \le \tau(m)$ for all $m \ge 2$.

- **All $m \ge 3$:** Comparing $\tau(m)$ with $g_2(1; m) = \frac{m-1}{(4m-1)(2m-1)}$ gives
  $$g_2(1; m) - \tau(m) = \frac{(m-1)(m+1)^2 - (m^2 + 4m - 1)}{(m+1)^2(2m-1)(4m-1)} = \frac{m(m^2 - 5)}{(m+1)^2(2m-1)(4m-1)} > 0 \qquad \forall m \ge 3.$$
  Since $f_m(c)$ is convex on $[c_0(m), 1]$, $g_2(c; m)$ is affine in $c$, $f_m(c_0(m)) = 0 < g_2(c_0(m); m)$, and $f_m(1) \le \tau(m) < g_2(1; m)$, it follows that $f_m(c) < g_2(c; m) \le \mathcal{L}_c(m)$ for every $c \in [c_0(m), 1]$ and every $m \ge 3$.
- **$m = 2$:** At $c_0(2) = \frac{1}{8}$ we have $f_2(\frac{1}{8}) = 0 < \frac{1}{168} = g_2(\frac{1}{8}; 2)$. At $c = 1$, taking the explicit rational dual $q^{(2)} = (\frac{15}{1000}, -\frac{35}{1000}, \frac{82}{1000}, \frac{30}{1000}, \frac{8}{1000}, \frac{4}{1000}, 0, 0, \frac{29}{1000})$ in the 9-operator basis gives $Q^{(2)} \succeq 0$ and $\frac{1}{30} I - D(2) - (Q^{(2)})^{T_B} \succ 0$ (all block principal minors strictly positive, verified in `verify.py`), whence $f_2(1) \le \frac{1}{30} < \frac{1}{21} = g_2(1; 2)$. By convexity of $f_2$ on $[\frac{1}{8}, 1]$, $f_2(c) < g_2(c; 2) \le \mathcal{L}_c(2)$ for all $c \in [\frac{1}{8}, 1]$.

This completes the proof of Theorem 1 for **every** integer $m \ge 1$ and **every** $c \in (0, 1)$. $\square$

---

## 3. Theorem 2: Closed Form, Exact Evaluation, and Direct PPT Dual Certificate for the Khot–Vishnoi Bell Operator

Let $n = 2^k \ge 2$, let $H \subset \{+1, -1\}^n$ be the Hadamard subgroup of order $n$, and let $X = \{+1, -1\}^n / H$ be the set of $N_{\mathrm{cos}} = 2^n / n$ cosets. In the Khot–Vishnoi nonlocal game $\mathrm{KV}_{n, \eta}$ ($\eta \in [0, \frac{1}{2}]$) used by Palazuelos (`arXiv:1205.3118`) and Cavalcanti–Acín–Brunner–Vértesi (`arXiv:1207.5485`), the referee draws a uniform coset $x \in X$ and an independent noise string $z \in \{+1, -1\}^n$ with $\Pr(z_i = -1) = \eta$, sends $x$ to Alice and $y = x \cdot z$ (entrywise) to Bob, and Alice and Bob win upon outputting $a \in x$, $b \in y$ with $b = a \cdot z$. In the standard quantum strategy on $\mathbb{C}^n \otimes \mathbb{C}^n$, Alice measures the orthonormal basis $\{|a\rangle/\sqrt{n} : a \in x\}$ and Bob measures $\{|b\rangle/\sqrt{n} : b \in y\}$, yielding the Bell operator
$$W_{\mathrm{KV}}(n, \eta) := \frac{1}{N_{\mathrm{cos}}} \sum_{x \in X} \sum_{z \in \{+1, -1\}^n} P_\eta(z) \sum_{a \in x} \left(\frac{|a\rangle\langle a|}{n}\right) \otimes \left(\frac{|a \cdot z\rangle\langle a \cdot z|}{n}\right).$$

**Attribution to Park et al. (`arXiv:2301.03849v2`, Corollary 3.8 & Theorem 4.1) and specific contribution.** Once the closed form in part (1) below is established, observe that every basis operator $I_{n^2}$, $|\Phi_n^+\rangle\langle\Phi_n^+|$, $\mathbb{F}$, and $D = \sum_{i=0}^{n-1}|ii\rangle\langle ii|$ commutes with $U \otimes U$ for every signed permutation matrix $U$ in the hyperoctahedral group $H_n$. Consequently, signed-permutation twirling $\mathcal{T}_{H_n \otimes H_n}(\rho) = \frac{1}{|H_n|}\sum_{U \in H_n}(U \otimes U)\rho(U \otimes U)^\dagger$ preserves $\mathrm{Tr}(W_{\mathrm{KV}}(n, \eta)\rho)$, preserves the PPT cone, and maps any PPT competitor $\rho$ into an $(H_n \otimes H_n)$-invariant PPT state. By **Park, Jung, Park, and Youn** (*A universal framework for entanglement detection under group symmetry*, `https://arxiv.org/abs/2301.03849v2`, **Corollary 3.8** and **Theorem 4.1**, together with Lemma 4.3 and Proposition 4.4), every $(H_n \otimes H_n)$-invariant PPT state is separable (equivalently, every $(H_n, H_n)$-covariant PPT quantum channel is entanglement-breaking). Therefore, the qualitative PPT = Separable equality $\max_{\mathrm{PPT}} \mathrm{Tr}(W_{\mathrm{KV}}\rho) = \max_{\mathrm{SEP}} \mathrm{Tr}(W_{\mathrm{KV}}\rho)$ is a direct consequence of Park et al. under signed-permutation twirling. Our specific contribution in Theorem 2 is: (i) the explicit four-operator closed form (1) of $W_{\mathrm{KV}}(n, \eta)$, (ii) the exact closed-form evaluation $\beta_{\mathrm{PPT}}(n, \eta) = \frac{1}{n} + \frac{2(n - 1)}{n^2}(1 - 2\eta)^2$ for all $n = 2^k \ge 2$ and $\eta \in [0, \frac{1}{2}]$, and (iii) the direct, self-contained **three-term analytic PPT dual certificate** $P + Q^{T_B} = \beta_{\mathrm{PPT}} I_{n^2} - W_{\mathrm{KV}}(n, \eta)$ paired with the explicit saturating separable state $\rho_{\mathrm{sep}}$.

**Theorem 2 (Closed Form, Exact Evaluation, and Direct PPT Dual Certificate for Hadamard-Coset Khot–Vishnoi).** *For every $n = 2^k \ge 2$ and every $\eta \in [0, \frac{1}{2}]$, for the standard no-failure Khot–Vishnoi Bell operator $W_{\mathrm{KV}}(n, \eta)$ defined by the Hadamard-coset basis measurements $\{|a\rangle/\sqrt{n}\}, \{|b\rangle/\sqrt{n}\}$:*
1. *(Closed Form)*
   $$W_{\mathrm{KV}}(n, \eta) = \frac{1}{n} I_{n^2} + \frac{(1 - 2\eta)^2}{n}\left(n|\Phi_n^+\rangle\langle\Phi_n^+| + \mathbb{F} - 2D\right),$$
   *where $|\Phi_n^+\rangle = \frac{1}{\sqrt{n}}\sum_{i=0}^{n-1} |ii\rangle$, $\mathbb{F} = \sum_{i,j=0}^{n-1} |ij\rangle\langle ji|$ is the swap operator, and $D = \sum_{i=0}^{n-1} |ii\rangle\langle ii|$.*
2. *(Exact PPT = Separable Collapse)*
   $$\max_{\rho \in \mathrm{PPT}(\mathbb{C}^n \otimes \mathbb{C}^n)} \mathrm{Tr}\!\left(W_{\mathrm{KV}}(n, \eta)\,\rho\right) = \max_{\rho \in \mathrm{SEP}(\mathbb{C}^n \otimes \mathbb{C}^n)} \mathrm{Tr}\!\left(W_{\mathrm{KV}}(n, \eta)\,\rho\right) = \frac{1}{n} + \frac{2(n - 1)}{n^2}(1 - 2\eta)^2 \le \omega_c(\mathrm{KV}_{n, \eta}).$$

*Proof.*
1. Since the $2^n / n$ cosets partition $\{+1, -1\}^n$, $\frac{1}{N_{\mathrm{cos}}} \sum_{x \in X} \sum_{a \in x} = \frac{n}{2^n} \sum_{a \in \{+1,-1\}^n}$. Hence the $(i, j; k, l)$ matrix entry of $W_{\mathrm{KV}}(n, \eta)$ is
   $$\langle i, j | W_{\mathrm{KV}}(n, \eta) | k, l \rangle = \frac{1}{n}\, \mathbb{E}_a[a_i a_j a_k a_l]\, \mathbb{E}_z[z_j z_l],$$
   where $\mathbb{E}_z[z_j z_l] = 1$ if $j = l$ and $(1 - 2\eta)^2$ if $j \neq l$, while $\mathbb{E}_a[a_i a_j a_k a_l] = 1$ if and only if the multiset $\{i, j, k, l\}$ pairs up (either $i=j=k=l$, or $(i=k, j=l, i \neq j)$, or $(i=j, k=l, i \neq k)$, or $(i=l, j=k, i \neq j)$), and $0$ otherwise. Collecting the four cases gives exactly $\frac{1}{n} I_{n^2} + \frac{(1-2\eta)^2}{n}\big((n|\Phi_n^+\rangle\langle\Phi_n^+| - D) + (\mathbb{F} - D)\big)$, proving (1).

2. Let $t := (1 - 2\eta)^2 \ge 0$ and $\beta_{\mathrm{PPT}} := \frac{1}{n} + \frac{2(n-1)}{n^2} t$. Define the operators
   $$P := \frac{t}{n}\left[2\big(D - |\Phi_n^+\rangle\langle\Phi_n^+|\big) + (I_{n^2} - \mathbb{F})\right], \qquad Q := \frac{t}{n}\left(1 - \frac{2}{n}\right)(I_{n^2} - \mathbb{F}).$$
   Since $D$ is the projector onto $\mathrm{span}\{|ii\rangle\}_{i=0}^{n-1}$ containing the unit vector $|\Phi_n^+\rangle$, we have $D - |\Phi_n^+\rangle\langle\Phi_n^+| \succeq 0$. Likewise $I_{n^2} - \mathbb{F} \succeq 0$ and $1 - \frac{2}{n} \ge 0$ for all $n \ge 2$, so $P \succeq 0$ and $Q \succeq 0$. Using $\mathbb{F}^{T_B} = n|\Phi_n^+\rangle\langle\Phi_n^+|$, we verify directly:
   $$P + Q^{T_B} = \frac{t}{n}\left[2D - 2|\Phi_n^+\rangle\langle\Phi_n^+| + I_{n^2} - \mathbb{F} + \left(1 - \frac{2}{n}\right)\left(I_{n^2} - n|\Phi_n^+\rangle\langle\Phi_n^+|\right)\right] = \frac{t}{n}\left[\frac{2(n-1)}{n} I_{n^2} - (n|\Phi_n^+\rangle\langle\Phi_n^+| + \mathbb{F} - 2D)\right] = \beta_{\mathrm{PPT}} I_{n^2} - W_{\mathrm{KV}}(n, \eta).$$
   Consequently, every PPT state $\rho$ satisfies $\mathrm{Tr}(W_{\mathrm{KV}}(n, \eta)\rho) = \beta_{\mathrm{PPT}} - \mathrm{Tr}(P\rho) - \mathrm{Tr}(Q\rho^{T_B}) \le \beta_{\mathrm{PPT}}$.

   Conversely, the explicit separable state
   $$\rho_{\mathrm{sep}} := \frac{1}{2^n} \sum_{a \in \{+1, -1\}^n} \left(\frac{|a\rangle\langle a|}{n}\right) \otimes \left(\frac{|a\rangle\langle a|}{n}\right) \in \mathrm{SEP}(\mathbb{C}^n \otimes \mathbb{C}^n)$$
   satisfies $\mathrm{Tr}(D \rho_{\mathrm{sep}}) = \frac{1}{n}$, $\mathrm{Tr}(\mathbb{F} \rho_{\mathrm{sep}}) = 1$, and (being real symmetric and separable) $\mathrm{Tr}(n|\Phi_n^+\rangle\langle\Phi_n^+|\,\rho_{\mathrm{sep}}) = \mathrm{Tr}(\mathbb{F}\rho_{\mathrm{sep}}^{T_B}) = 1$. Therefore $\mathrm{Tr}(W_{\mathrm{KV}}(n, \eta)\rho_{\mathrm{sep}}) = \frac{1}{n} + \frac{t}{n}(1 + 1 - \frac{2}{n}) = \beta_{\mathrm{PPT}}$. Since every separable state produces local correlations, $\beta_{\mathrm{PPT}} \le \omega_c(\mathrm{KV}_{n, \eta})$. *(Scope note: Theorem 2 applies strictly to the standard no-failure Hadamard-coset measurement operator $W_{\mathrm{KV}}(n, \eta)$ and does not directly govern arbitrary local measurements or modified failure-outcome KV functionals such as Eq. (7) of Zhang–Wang–Chen, `arXiv:2612.26335v2`.)* $\square$

---

## 4. Theorem 3: Analytic Bipartite $4 \times 3$ PPT Genuine Hidden Nonlocality and Alternative Smooth Haar Response Proof

### 4.1 Relation to Sekatski et al. (`arXiv:2304.03888`) and Alternative Smooth Power-Law Covariant Proof

For any local dimension $d \ge 2$ and parameters $v \in [0, 1)$, $\eta \in [0, 1]$, define the noise-plus-erasure CPTP channel $\mathcal{E}^{(\eta, v)}: \mathcal{L}(\mathbb{C}^d) \to \mathcal{L}(\mathbb{C}^{d+1})$ (where $\mathbb{C}^{d+1} = \mathbb{C}^d \oplus \mathbb{C}|d\rangle$, with canonical isometry $V: \mathbb{C}^d \hookrightarrow \mathbb{C}^{d+1}$) by
$$\mathcal{E}^{(\eta, v)}[X] := \eta v\, V X V^\dagger + \eta(1 - v)\,\mathrm{Tr}[X]\,\frac{V I_d V^\dagger}{d} + (1 - \eta)\,\mathrm{Tr}[X]\,|d\rangle\langle d|.$$

**Existing bound of Sekatski et al. (`arXiv:2304.03888`, Lemma 2 & Result 2).** Using the covariant Haar mother POVM $d|z\rangle\langle z|\,dz$ with deterministic indicator-threshold response functions $p^{(a)}(a|z) = \mathbf{1}[|\langle \phi_a | z \rangle|^2 \ge t]$, **Sekatski, Giraud, Uola, and Brunner** (*Unlimited One-Way Steering*, Phys. Rev. Lett. **131**, 110201 (2023), `arXiv:2304.03888`, Lemma 2 and Result 2, Eq. (13)) already proved that this exact channel $\mathcal{E}^{(\eta, v)} = \mathcal{L}_\eta \circ \mathcal{W}_v$ is incompatibility-breaking for all POVMs whenever
$$\eta \le \eta_{\mathrm{SGUB}}(d, v) := (1 - v)^{d - 1}.$$
At $d = 3$ and $v = \frac{1999}{2000}$, this existing criterion gives $\eta_{\mathrm{SGUB}}(3, \frac{1999}{2000}) = (1 - \frac{1999}{2000})^2 = \frac{1}{4{,}000{,}000} = 2.5 \times 10^{-7}$, which **already certifies** all-POVM unsteerability/locality of the $4 \times 3$ PPT state $\rho_L$ in Theorem 3 at $\eta = 10^{-7}$ (and indeed for all $\eta \le 2.5 \times 10^{-7}$).

Below, Lemma 3.1 gives an **alternative smooth power-law covariant Haar response proof** ($p(a|\psi) \propto |\langle \phi_{a,k}|\psi\rangle|^{2r}$, avoiding indicator cutoffs via an elementary Beta-integral identity). Comparing the two thresholds:
$$\frac{\eta_{\max}(d, v)}{\eta_{\mathrm{SGUB}}(d, v)} = \frac{d \cdot d!}{\prod_{j=1}^d \big(dv + j(1 - v)\big)}.$$
- In the **high-visibility regime** ($v \to 1$, including $v = \frac{1999}{2000}$ used in Theorem 3), this ratio tends to $\frac{d!}{d^{d-1}} < 1$ for $d \ge 3$ ($\frac{2}{3}$ at $d = 3$), so Sekatski et al.'s indicator-threshold bound $\eta \le (1-v)^{d-1}$ is strictly stronger there.
- In the **lower-visibility regime** where $\prod_{j=1}^d (dv + j(1-v)) < d \cdot d!$—for $d = 3$, precisely $v \in \big[\frac{1}{4},\, \frac{\sqrt{57}-5}{4}\big) \approx [0.25,\, 0.637459)$—our smooth power-law bound strictly improves upon $(1-v)^{d-1}$, attaining $\eta_{\max}(d, \frac{1}{d+1}) = 1$ (zero erasure required at the depolarizing incompatibility-breaking threshold $v = \frac{1}{d+1}$, vs. $(d/(d+1))^{d-1} < 1$).

**Lemma 3.1 (Alternative Smooth Power-Law Incompatibility-Breaking Bound).** *Let $d \ge 2$ and $v \in [\frac{1}{d+1}, 1)$. Whenever*
$$\eta \le \eta_{\max}(d, v) := \frac{d \cdot d!\, (1 - v)^{d - 1}}{\prod_{j=1}^d \big(d v + j(1 - v)\big)},$$
*the channel $\mathcal{E}^{(\eta, v)}$ is incompatibility-breaking for all POVMs via the smooth response function $p(a|\psi) = \tilde{p}(a|\psi) + q_a(1 - \sum_{a'} \tilde{p}(a'|\psi))$ with $\tilde{p}(a|\psi) \propto |\langle \phi_{a,k}|\psi\rangle|^{2r}$ ($r = \frac{dv}{1-v}$).*

*Proof.* The Heisenberg dual acts on any $M_a \succeq 0$ on $\mathbb{C}^{d+1}$ as
$$\mathcal{E}^{(\eta, v)\dagger}(M_a) = \eta v\, E_a + \left[\eta(1 - v)\frac{\mathrm{Tr}(E_a)}{d} + (1 - \eta)\, q_a\right] I_d,$$
where $E_a := V^\dagger M_a V \succeq 0$ satisfies $\sum_a E_a = I_d$, and $q_a := \langle d | M_a | d \rangle \ge 0$ satisfies $\sum_a q_a = 1$.

For any unit vector $|\phi\rangle \in \mathbb{C}^d$ and any real $r > 0$, evaluate $\int |\langle \phi | \psi \rangle|^{2r} |\psi\rangle\langle\psi|\, d\mu(\psi)$. By unitary invariance, in a basis with $|\phi\rangle = |0\rangle$, the matrix is diagonal with $u := |\langle 0 | \psi \rangle|^2 \sim \mathrm{Beta}(1, d-1)$ having density $(d-1)(1-u)^{d-2}\,du$ on $[0, 1]$. Using Euler's Beta integral $B(\alpha, \beta) = \frac{\Gamma(\alpha)\Gamma(\beta)}{\Gamma(\alpha+\beta)}$:
$$\mathbb{E}[u^{r+1}] = (d-1) B(r+2, d-1) = \frac{(r+1)\Gamma(r+1)\Gamma(d)}{\Gamma(r+d+1)}, \qquad \frac{1}{d-1}\mathbb{E}[u^r(1-u)] = B(r+1, d) = \frac{\Gamma(r+1)\Gamma(d)}{\Gamma(r+d+1)}.$$
Therefore, for every real $r > 0$ and every unit vector $|\phi\rangle \in \mathbb{C}^d$,
$$\int |\langle \phi | \psi \rangle|^{2r}\, d|\psi\rangle\langle\psi|\, d\mu(\psi) = \frac{d\,\Gamma(r+1)\Gamma(d)}{\Gamma(r+d+1)}\left(r |\phi\rangle\langle\phi| + I_d\right).$$
Now set $r := \frac{d v}{1 - v} \ge 1$ (since $v \ge \frac{1}{d+1}$), and let
$$\lambda := \frac{\eta(1-v)}{d^2} \cdot \frac{\Gamma(r+d+1)}{\Gamma(r+1)\Gamma(d)} = \frac{\eta \prod_{j=1}^d (dv + j(1-v))}{d \cdot d!\, (1-v)^{d-1}} = \frac{\eta}{\eta_{\max}(d, v)} \le 1.$$
Write the spectral decomposition $E_a = \sum_{k=1}^d \alpha_{a,k} |\phi_{a,k}\rangle\langle\phi_{a,k}|$ ($\alpha_{a,k} \ge 0$), and define
$$\tilde{p}(a|\psi) := \lambda \sum_{k=1}^d \alpha_{a,k} |\langle \phi_{a,k} | \psi \rangle|^{2r}, \qquad p(a|\psi) := \tilde{p}(a|\psi) + q_a\!\left(1 - \sum_{a'} \tilde{p}(a'|\psi)\right).$$
Since $r \ge 1$ and $|\langle \phi_{a,k} | \psi \rangle|^2 \le 1$, we have $|\langle \phi_{a,k} | \psi \rangle|^{2r} \le |\langle \phi_{a,k} | \psi \rangle|^2$, so
$$0 \le \sum_{a'} \tilde{p}(a'|\psi) \le \lambda \sum_{a', k} \alpha_{a', k} |\langle \phi_{a', k} | \psi \rangle|^2 = \lambda \langle \psi | \left(\sum_{a'} E_{a'}\right) | \psi \rangle = \lambda \le 1.$$
Hence $p(a|\psi) \ge 0$ and $\sum_a p(a|\psi) = 1$ for every $|\psi\rangle$. Integrating against $d|\psi\rangle\langle\psi|\,d\mu(\psi)$ yields
$$\int \tilde{p}(a|\psi)\, d|\psi\rangle\langle\psi|\, d\mu(\psi) = \frac{\eta(1-v)}{d}\left(r E_a + \mathrm{Tr}(E_a) I_d\right) = \eta v E_a + \eta(1-v)\frac{\mathrm{Tr}(E_a)}{d} I_d.$$
Summing over $a'$ gives $\int (1 - \sum_{a'} \tilde{p}(a'|\psi))\, d|\psi\rangle\langle\psi|\, d\mu(\psi) = I_d - \eta v I_d - \eta(1-v) I_d = (1 - \eta) I_d$, and therefore $\int p(a|\psi)\, d|\psi\rangle\langle\psi|\, d\mu(\psi) = \mathcal{E}^{(\eta, v)\dagger}(M_a)$ identically. $\square$

### 4.2 Explicit Bipartite $4 \times 3$ PPT State with Analytic Genuine Hidden Nonlocality

Let $\varrho_{\mathrm{VB}}$ be the exact $3 \times 3$ partial-transpose-invariant ($\varrho_{\mathrm{VB}}^{T_B} = \varrho_{\mathrm{VB}}$) PPT bound entangled state of Vértesi–Brunner (`arXiv:1405.4502`), with reduced state $\rho_B = \mathrm{Tr}_A(\varrho_{\mathrm{VB}}) = \mathrm{diag}\!\left(\frac{3437}{6884}, \frac{3437}{6884}, \frac{5}{3442}\right)$, which violates the $(3, 2; [2,2,2], [3,2])$ Bell inequality $I_3 \le 0$ with exact value
$$I_{\mathrm{VB}} = \frac{-3386 + 18\sqrt{42} - 5\sqrt{131} + 45\sqrt{5502}}{43025} \approx 2.6314377170 \times 10^{-4} > 0.$$
On the one-sided depolarized state $\frac{I_3}{3} \otimes \rho_B$, the exact same measurements yield the rational value $I_{\mathrm{noise}} = -\frac{3457}{10326} \approx -0.3347859771$, giving one-sided critical visibility $v_{\mathrm{crit}} = \frac{-I_{\mathrm{noise}}}{I_{\mathrm{VB}} - I_{\mathrm{noise}}} \approx 0.99921461$.

**Theorem 3.** *Fix the exact rational parameters $v = \frac{1999}{2000} = 0.9995$ and $\eta = 10^{-7}$, and define the $4 \times 3$ bipartite quantum state on $\mathbb{C}^4_A \otimes \mathbb{C}^3_B$ by*
$$\rho_L := (\mathcal{E}^{(\eta, v)} \otimes \mathrm{id}_3)(\varrho_{\mathrm{VB}}) = \eta\left(v\,\varrho_{\mathrm{VB}} + (1 - v)\frac{I_3}{3} \otimes \rho_B\right) \oplus (1 - \eta)\,|3\rangle\langle 3|_A \otimes \rho_B.$$
*Then:*
1. *(PPT / Zero Distillable Entanglement)* $\rho_L \succ 0$ and $\rho_L^{T_B} = \rho_L \succ 0$, so $E_D(\rho_L) = 0$.
2. *(Exact Single-Copy All-POVM Locality / Unsteerability)* $\rho_L$ admits an exact single-copy all-POVM local hidden-state (LHS) model from Alice to Bob, and therefore an exact single-copy LHV model for arbitrary finite sets of general local POVMs on both parties.
3. *(Single-Copy Filtering Bell Activation)* Upon Alice applying the local projective filter $F_A = |0\rangle\langle 0| + |1\rangle\langle 1| + |2\rangle\langle 2|$ (success probability $\eta = 10^{-7}$), the post-filtered state $\tau_{\mathrm{filt}} = v\,\varrho_{\mathrm{VB}} + (1-v)\frac{I_3}{3} \otimes \rho_B$ strictly violates Vértesi–Brunner's bipartite Bell inequality $I_3 \le 0$ with exact value
   $$I_3(\tau_{\mathrm{filt}}) = \frac{-40698109}{516300000} - \frac{1999\sqrt{131}}{17210000} + \frac{17991\sqrt{42}}{43025000} + \frac{17991\sqrt{5502}}{17210000} \approx +9.5619211245 \times 10^{-5} > 0.$$

*Proof.*
(1) Both $\varrho_{\mathrm{VB}}$ and $\frac{I_3}{3} \otimes \rho_B$ and $|3\rangle\langle 3| \otimes \rho_B$ are positive semidefinite and invariant under partial transposition $T_B$ (as $\rho_B$ is real diagonal). Strict positive definiteness of $\rho_L$ follows because $(1-v)\frac{I_3}{3} \otimes \rho_B \succ 0$ on $\mathbb{C}^3 \otimes \mathbb{C}^3$ and $(1-\eta)\rho_B \succ 0$ on $\mathbb{C}|3\rangle \otimes \mathbb{C}^3$.
(2) All-POVM unsteerability (hence single-copy all-POVM Bell-locality) of $\rho_L$ follows directly from **Sekatski et al. (`arXiv:2304.03888`, Lemma 2 & Result 2)** since $\eta = 10^{-7} \le (1 - v)^2 = 2.5 \times 10^{-7}$ (which in fact allows $\eta$ up to $2.5 \times 10^{-7}$ at $v = \frac{1999}{2000}$), and is also independently certified by our alternative smooth response proof in Lemma 3.1 since $r = \frac{3v}{1-v} = 5997 \ge 1$ and
$$\eta_{\max}\!\left(3, \frac{1999}{2000}\right) = \frac{6(1 - v)^2}{(1 + 2v)(2 + v)} = \frac{3}{17991001} \approx 1.6675003 \times 10^{-7} > 10^{-7} = \eta,$$
with $\lambda = \frac{17991001}{30000000} \approx 0.5997 < 1$. Thus $\mathcal{E}^{(\eta, v)}$ is incompatibility-breaking for all POVMs, and for every finite set of general POVMs $\{M_{a|x}\}$ on $\mathbb{C}^4$ and $\{N_{b|y}\}$ on $\mathbb{C}^3$,
$$\mathrm{Tr}\!\left[(M_{a|x} \otimes N_{b|y})\,\rho_L\right] = \mathrm{Tr}\!\left[(\mathcal{E}^{(\eta, v)\dagger}(M_{a|x}) \otimes N_{b|y})\,\varrho_{\mathrm{VB}}\right] = \int \pi(\psi)\, p(a|x,\psi)\, \mathrm{Tr}\!\left(N_{b|y} \hat{\sigma}_\psi\right) d\mu(\psi),$$
where $\sigma_\psi := 3 \langle \psi |_A \varrho_{\mathrm{VB}} | \psi \rangle_A \succeq 0$, $\pi(\psi) := \mathrm{Tr}(\sigma_\psi)$ ($\int \pi(\psi)\,d\mu(\psi) = 1$), and $\hat{\sigma}_\psi := \sigma_\psi / \pi(\psi)$ (set to $\rho_B$ if $\pi(\psi) = 0$).
(3) Applying $F_A \otimes I_3$ projects out $|3\rangle\langle 3|_A \otimes \rho_B$ and normalizes to $\tau_{\mathrm{filt}}$, whose Bell value is $v I_{\mathrm{VB}} + (1-v) I_{\mathrm{noise}} \in [9.561921124\times 10^{-5},\ 9.561921125\times 10^{-5}] > 0$. $\square$

---

## 5. Theorem 4: Direct-Sum Self-Activation Equivalence and One-Pass Adaptive/Product Measurement No-Go

**Theorem 4(a) (Direct-Sum Tuple-to-Single-State Equivalence for PPT or Jointly Undistillable Tuples).**
1. *(PPT class)* *PC-3111 has a positive PPT solution if and only if there exist an integer $k \ge 2$ and finite-dimensional bipartite PPT states $\rho_1, \dots, \rho_k$ (not necessarily equal or of equal dimension), each single-copy all-POVM Bell-local, such that $\rho_1 \otimes \dots \otimes \rho_k$ violates a bipartite Bell inequality $B \le L$ with quantum value $Q > L$ (without filtering or communication).*
2. *(General undistillable class under joint undistillability)* *More generally, PC-3111 has a positive zero-distillable ($E_D = 0$) solution if and only if there exist $k \ge 2$ and single-copy all-POVM Bell-local states $\rho_1, \dots, \rho_k$ whose **joint tensor product has zero distillable entanglement**, $E_D(\rho_1 \otimes \dots \otimes \rho_k) = 0$, such that $\rho_1 \otimes \dots \otimes \rho_k$ violates a bipartite Bell inequality without filtering or communication.*

*Attribution to Navascués–Vértesi (`arXiv:1010.5191v3`, Eq. (10)) and extensions established here:* The shared-flag two-input self-activation construction $\tilde{\sigma} = \frac{1}{2}(|1\rangle\langle 1|_A \otimes |1\rangle\langle 1|_B \otimes \sigma_1 + |0\rangle\langle 0|_A \otimes |0\rangle\langle 0|_B \otimes \sigma_2)$ and its violation-gap halving ($2 + \Delta \mapsto 2 + \Delta/2$) were introduced for the CHSH inequality (and symmetric Bell inequalities) by **Navascués and Vértesi** (*Activation of Non-Local Quantum Resources*, Phys. Rev. Lett. **106**, 060403, 2011, `https://arxiv.org/abs/1010.5191v3`, Eq. (10)). Theorem 4(a) extends that construction in three specific directions tailored to PC-3111: (i) to **arbitrary finite $k$-tuples** $(\rho_1, \dots, \rho_k)$ of arbitrary local dimensions and arbitrary (not necessarily symmetric) bipartite Bell inequalities $B \le L$, giving the exact scaling $B(\rho^{\otimes k}) = L + \frac{k!}{k^k}(Q - L) > L$ by locally permuting the $k!$ distinct-flag sectors; (ii) to **single-copy all-POVM Bell-locality** of the direct-sum state $\rho$, including arbitrary coherent cross-block POVMs via the projected POVM identity $M_{a|x}^{(j)} = P_j^A M_{a|x} P_j^A$; and (iii) to the **bound-entanglement preservation** conditions—closing the PPT cone directly and proving $E_D(\rho) = 0$ for general tuples under the **joint-undistillability** hypothesis $E_D(\rho_1 \otimes \dots \otimes \rho_k) = 0$ via one-way LOCC monotonicity of $E_D$.

*Why joint undistillability (or PPTness) is essential:* As demonstrated in the conditional superactivation argument of **Shor, Smolin, and Terhal** (`quant-ph/0010054`, Eqs. (3)–(5)), if $E_D(\rho_j) = 0$ individually for each $j$ yet $E_D(\rho_1 \otimes \dots \otimes \rho_k) > 0$, then measuring the local flags $|j\rangle\langle j|$ across many copies of the flagged mixture $\rho = \frac{1}{k}\bigoplus_{j=1}^k |jj\rangle\langle jj| \otimes \rho_j$ pools different inputs $\rho_j$ together and makes $\rho$ distillable ($E_D(\rho) > 0$). Requiring either PPT inputs or $E_D(\rho_1 \otimes \dots \otimes \rho_k) = 0$ prevents this pooling obstruction.

*Proof.* The "only if" direction is trivial ($\rho_1 = \dots = \rho_k = \rho$, since $E_D(\rho^{\otimes k}) = k E_D(\rho) = 0$ and PPT is closed under tensor powers). For the "if" direction, let $\rho_j$ act on $\mathcal{H}_{A,j} \otimes \mathcal{H}_{B,j}$ ($j = 1, \dots, k$), and form the direct-sum state on $\mathcal{H}_A \otimes \mathcal{H}_B$, where $\mathcal{H}_A = \bigoplus_{j=1}^k \mathcal{H}_{A,j}$ and $\mathcal{H}_B = \bigoplus_{j=1}^k \mathcal{H}_{B,j}$ with orthogonal block projectors $P_j^A, P_j^B$:
$$\rho := \frac{1}{k} \sum_{j=1}^k |j\rangle\langle j|_{F_A} \otimes |j\rangle\langle j|_{F_B} \otimes \rho_j \;\cong\; \frac{1}{k} \bigoplus_{j=1}^k \rho_j.$$
1. **PPT / Zero-Distillability:** If each $\rho_j$ is PPT, then $\rho^{T_B} = \frac{1}{k} \bigoplus_{j=1}^k \rho_j^{T_B} \succeq 0$, whence $E_D(\rho) = 0$. More generally, if $E_D(\rho_1 \otimes \dots \otimes \rho_k) = 0$, observe that $\rho$ is deterministically preparable from a single copy of $\rho_1 \otimes \dots \otimes \rho_k$ by a one-way LOCC channel $\Lambda$: Alice draws a uniform random index $j \in \{1, \dots, k\}$, communicates $j$ to Bob, both parties discard all subsystems except the $j$-th factor $\rho_j$, and both append the classical flag $|j\rangle\langle j|$. By LOCC monotonicity of distillable entanglement,
   $$0 \le E_D(\rho) = E_D\!\left(\Lambda(\rho_1 \otimes \dots \otimes \rho_k)\right) \le E_D(\rho_1 \otimes \dots \otimes \rho_k) = 0,$$
   so $E_D(\rho) = 0$ unconditionally.
2. **Single-copy all-POVM Bell-locality (including coherent POVMs across blocks):** Let $\{M_{a|x}\}$ on $\mathcal{H}_A$ and $\{N_{b|y}\}$ on $\mathcal{H}_B$ be arbitrary finite sets of general POVMs. Because $\rho$ is block-diagonal across $(P_j^A \otimes P_j^B)$, all off-diagonal block terms vanish identically:
   $$\mathrm{Tr}\!\left[(M_{a|x} \otimes N_{b|y})\,\rho\right] = \frac{1}{k} \sum_{j=1}^k \mathrm{Tr}\!\left[\big((P_j^A M_{a|x} P_j^A) \otimes (P_j^B N_{b|y} P_j^B)\big)\,\rho_j\right].$$
   For every $j$, the projected operators $M_{a|x}^{(j)} := P_j^A M_{a|x} P_j^A$ satisfy $M_{a|x}^{(j)} \succeq 0$ and $\sum_a M_{a|x}^{(j)} = P_j^A = I_{\mathcal{H}_{A,j}}$, so $\{M_{a|x}^{(j)}\}$ is a valid POVM on $\mathcal{H}_{A,j}$ (and likewise $\{N_{b|y}^{(j)}\}$ on $\mathcal{H}_{B,j}$). Since each $\rho_j$ admits a single-copy all-POVM LHV model, sharing a uniform classical flag $j \in \{1, \dots, k\}$ together with the LHV variable $\lambda_j$ of $\rho_j$ reproduces $\mathrm{Tr}[(M_{a|x} \otimes N_{b|y})\rho]$ exactly.
3. **$k$-copy Bell violation without filtering or communication:** Expand $\rho^{\otimes k}$ over flag strings $\mathbf{j} = (j_1, \dots, j_k) \in \{1, \dots, k\}^k$:
   $$\rho^{\otimes k} = \frac{1}{k^k} \sum_{\mathbf{j} \in \{1,\dots,k\}^k} |\mathbf{j}\rangle\langle\mathbf{j}|_{F_A^{\otimes k}} \otimes |\mathbf{j}\rangle\langle\mathbf{j}|_{F_B^{\otimes k}} \otimes (\rho_{j_1} \otimes \dots \otimes \rho_{j_k}).$$
   Alice and Bob measure their local flag registers $\mathbf{j}$ (which agree identically on both sides with probability $1$) as part of a single non-postselected collective POVM on $\mathcal{H}_A^{\otimes k}$ and $\mathcal{H}_B^{\otimes k}$:
   - If $\mathbf{j}$ is a permutation of $(1, \dots, k)$ (probability $p_{\mathrm{dist}} = k!/k^k > 0$), Alice and Bob locally permute their $k$ subsystems into canonical order $(1, \dots, k)$—yielding exactly $\rho_1 \otimes \dots \otimes \rho_k$—and apply the Bell-violating collective POVMs achieving $Q > L$ for $B$.
   - Otherwise (probability $1 - k!/k^k$), they output a fixed local deterministic strategy achieving the local bound $L$ of $B$.
   No trials are discarded and no communication occurs. The resulting valid bipartite collective POVMs on $\rho^{\otimes k}$ achieve
   $$B(\rho^{\otimes k}) = \frac{k!}{k^k} Q + \left(1 - \frac{k!}{k^k}\right) L = L + \frac{k!}{k^k}(Q - L) > L. \qquad \square$$

*Remark.* Theorem 4(a) shows in particular that finding *any* single PPT state $\rho_1$ that is one-way all-POVM unsteerable ($A \to B$ LHS, hence single-copy all-POVM Bell-local) such that $\rho_1 \otimes \mathrm{SWAP}(\rho_1)$ is Bell-nonlocal would immediately resolve PC-3111 at $k = 2$ via $\rho = \frac{1}{2}|00\rangle\langle 00| \otimes \rho_1 + \frac{1}{2}|11\rangle\langle 11| \otimes \mathrm{SWAP}(\rho_1)$.

**Theorem 4(b) (Product and One-Pass Adaptive Sequential Measurement No-Go).** *Let $\rho$ be a bipartite state on $\mathcal{H}_A \otimes \mathcal{H}_B$ and let $k \ge 2$.*
1. *If $\rho$ admits a single-copy all-POVM LHV model, then $\rho^{\otimes k}$ cannot violate any Bell inequality under convex mixtures of product collective POVMs on both sides.*
2. *If $\rho$ admits a single-copy all-POVM LHS model from Alice to Bob, then $\rho^{\otimes k}$ cannot violate any Bell inequality under any convex mixture of product or **one-pass adaptive sequential measurement protocols on Alice's $k$ subsystems that measure each Alice subsystem once (with each subsystem's POVM chosen based on earlier outcomes)**, even when Bob performs arbitrary entangled collective POVMs on $\mathcal{H}_B^{\otimes k}$.*

*Proof.*
For (1), any product collective POVM $M_{a_1,\dots,a_k|x} = \bigotimes_{r=1}^k M_{a_r|x}^{(r)}$ and $N_{b_1,\dots,b_k|y} = \bigotimes_{r=1}^k N_{b_r|y}^{(r)}$ followed by local post-processing yields a product of $k$ independent single-copy LHV distributions, which is local; convexity extends this to arbitrary mixtures of product POVMs.

For (2), suppose Alice applies a one-pass adaptive sequential protocol across her $k$ subsystems, measuring each subsystem once in a (possibly outcome-adaptive) order—without loss of generality, copy 1 with $\{M_{a_1|x}^{(1)}\}$, then copy 2 with $\{M_{a_2|x, a_1}^{(2)}\}$ conditioned on $a_1$, and so on (with optional adaptive ordering of unmeasured copies and final local post-processing to output $a$). Applying the single-copy all-POVM LHS model copy by copy with independent hidden variables $\lambda_1, \dots, \lambda_k$ produces on Bob's $k$ subsystems the assemblage
$$\sigma_{a_1,\dots,a_k|x}^{B_1 \dots B_k} = \int \left(\prod_{r=1}^k \pi(\lambda_r)\right) \left(\prod_{r=1}^k p_A(a_r | x, a_1, \dots, a_{r-1}, \lambda_r)\right) (\sigma_{\lambda_1} \otimes \dots \otimes \sigma_{\lambda_k})\, d\boldsymbol{\lambda},$$
which is a valid LHS decomposition on $\mathcal{H}_B^{\otimes k}$ (with normalized conditional response functions summing to $1$ pointwise in $\boldsymbol{\lambda}$); hence no Bell inequality can be violated even with arbitrary entangled POVMs on Bob's side. Convexity extends this to arbitrary mixtures of such one-pass protocols. *(Note: multi-round protocols that revisit an Alice subsystem with non-destructive instruments are not covered by this one-pass proof.)* $\square$

---

## 6. Computational Diagnostics (Numerical Evidence, Not Proof)

To probe whether small-copy ($k = 2$) activation occurs in low-dimensional bipartite PPT families, we performed alternating SDP see-saw and partial-transpose homotopy searches (clearly separated from the rigorous theorems above):
1. **Two copies of Vértesi–Brunner's $3 \times 3$ PPT state ($\varrho_{\mathrm{VB}}^{\otimes 2}$ on $9 \times 9$) on $I_3$:** Entangling orthogonal perturbations around the optimal product measurements converged back to the single-copy violation $\approx 2.6366 \times 10^{-4}$ (operator Schmidt rank 1); noisy $\rho_v = v\varrho_{\mathrm{VB}} + (1-v) I_9/9$ showed no drop in critical visibility below the single-copy threshold $v_c^{(1)} \approx 0.999605$.
2. **Pair-PPT homotopy search on $(2 \times 4\ \mathrm{PPT}) \otimes (4 \times 2\ \mathrm{PPT})$ ($8 \times 8$) for $I_3$:** Starting from maximally entangled states ($I_3 \approx +0.2071$) and dialing the partial-transpose relaxation $\rho_j^{T_B} \succeq -\epsilon I$ down through $\epsilon \in \{0.5, 0.25, \dots, 0.001, 0\}$ collapsed linearly to $0$ at $\epsilon = 0$ across all seeds.
3. **Homotopy searches for $I_{3322}$ ($3\times 3$ and $4\times 4$ PPT) and $I_3$ ($4 \times 4$ PPT):** All seeds collapsed to $0$ at $\epsilon = 0$.
4. **Two-copy steering robustness of Yu–Oh $3 \times 3$ PPT states (`arXiv:1509.08991`):** At $(x, y) = (0.473, 0.182)$, single-copy $B \to A$ steering robustness is $t_1 \approx 1.4124 \times 10^{-2}$ ($v_{\mathrm{steer}} \approx 0.98607$, while $A \to B$ is unsteerable for those settings); two-copy $[3, 2]$-setting steering see-saw on $\varrho_{xy}^{\otimes 2}$ and $\varrho_{xy} \otimes \varrho_{yx}$ did not exceed $t_1$.

**Scope of these diagnostics vs. proved obstructions:** The numerical searches (1)–(4) above are **empirical outcomes for the specific tested state families, dimensions, optimization seeds, and measurement configurations**, and do **not** constitute a proof excluding two-copy activation of $I_3$ or $I_{3322}$ in general. What is rigorously proved as a necessity statement (restricted to **PPT inputs**) is strictly given by Theorems 1, 2, and 4(b): any affirmative **PPT** resolution of PC-3111 cannot rely on the fixed-measurement Razborov operator $B_{\mathcal{R}_c}(m)$ (Theorem 1), the standard no-failure Hadamard-coset Khot–Vishnoi operator $W_{\mathrm{KV}}(n, \eta)$ (Theorem 2), or convex mixtures of product / one-pass adaptive Alice measurements on single-copy LHS states (Theorem 4(b)). Going beyond these proved fixed-measurement PPT obstructions—for instance, via modified failure-outcome Bell functionals (cf. Zhang–Wang–Chen, `arXiv:2612.26335v2`), alternative many-copy PPT nonlocal games (cf. Huff, `https://hexagonmath.org/2612.02235v1`), genuinely entangled multi-copy measurements, or hypothetical non-PPT bound entangled states—remains open.

---

## 7. References

- V. Barizien, N. Brunner, E. Donnadieu, and P. Sekatski, *All Distillable States are Multi-Copy Bell Nonlocal*, `arXiv:2612.24527` (2026).
- L. Huff, *Quantum Pseudo-Telepathy with Bound Entanglement*, `https://hexagonmath.org/2612.02235v1` (2026).
- P. Sekatski, F. Giraud, R. Uola, and N. Brunner, *Unlimited One-Way Steering*, Phys. Rev. Lett. **131**, 110201 (2023), `arXiv:2304.03888`.
- P. W. Shor, J. A. Smolin, and B. M. Terhal, *Nonadditivity of Bipartite Distillable Entanglement follows from Conjecture on Bound Entangled Werner States*, Phys. Rev. Lett. **86**, 2681 (2001), `arXiv:quant-ph/0010054`.
- Y.-X. Zhang, P. Wang, and J.-L. Chen, *Distillability Implies Many-Copy Bell Nonlocality*, `arXiv:2612.26335v2` (2026).
- D. Cavalcanti, A. Acín, N. Brunner, and T. Vértesi, *All quantum states useful for teleportation are nonlocal resources*, Phys. Rev. A **87**, 042104 (2013), `arXiv:1207.5485`.
- D. Cavalcanti, L. Guerini, R. Rabelo, and P. Skrzypczyk, *General method for constructing local-hidden-variable models for entangled quantum states*, Phys. Rev. Lett. **117**, 190401 (2016), `arXiv:1512.00277`.
- F. Hirsch, M. T. Quintino, J. Bowles, and N. Brunner, *Genuine hidden quantum nonlocality*, Phys. Rev. Lett. **111**, 160402 (2013), `arXiv:1307.4404`.
- F. Hirsch, M. T. Quintino, T. Vértesi, M. F. Pusey, and N. Brunner, *Algorithmic construction of local hidden variable models for entangled quantum states*, Phys. Rev. Lett. **117**, 190402 (2016), `arXiv:1512.00262`.
- T. Moroder, O. Gittsovich, M. Huber, and O. Gühne, *Steering bound entangled states: A counterexample to the stronger Peres conjecture*, Phys. Rev. Lett. **113**, 050404 (2014), `arXiv:1405.0262`.
- M. Navascués and T. Vértesi, *Activation of Non-Local Quantum Resources*, Phys. Rev. Lett. **106**, 060403 (2011), `arXiv:1010.5191v3` (Eq. (10)).
- S.-J. Park, Y.-G. Jung, J. Park, and S.-G. Youn, *A universal framework for entanglement detection under group symmetry*, `arXiv:2301.03849v2` (2023; Corollary 3.8 and Theorem 4.1).
- K. F. Pál and T. Vértesi, *Family of Bell inequalities violated by higher-dimensional bound entangled states*, Phys. Rev. A **96**, 022123 (2017), `arXiv:1704.08600`.
- C. Palazuelos, *Super-activation of quantum non-locality*, Phys. Rev. Lett. **109**, 190401 (2012), `arXiv:1205.3118`.
- M. T. Quintino, M. Huber, and N. Brunner, *Super-Activation of Quantum Steering*, Phys. Rev. A **94**, 062123 (2016), `arXiv:1610.01037`.
- A. Tavakoli, C. Roch i Carceller, L. Tendick, and T. Vértesi, *Unlimited quantum correlation advantage from bound entanglement*, `arXiv:2504.06395` (2025).
- L. Tendick, H. Kampermann, and D. Bruß, *Activation of nonlocality in bound entanglement*, Phys. Rev. Lett. **124**, 050401 (2020), `arXiv:1904.07899`.
- T. Vértesi and N. Brunner, *Disproving the Peres conjecture: Bell nonlocality from bipartite bound entanglement*, Nature Communications **5**, 5297 (2014), `arXiv:1405.4502`.
- S. Yu and C. H. Oh, *A family of nonlocal bound entangled states*, Phys. Rev. A **95**, 032111 (2017), `arXiv:1509.08991`.
