# Structural Barriers, Near-Saturation Pauli 1-Norm Bounds, and the Prover-Count Frontier for Quantum Games PCPs (PC-11168)

## Abstract

We investigate the **Quantum Games PCP Conjecture with Efficient Honest Provers and Polylogarithmic Messages (PC-11168)**: whether every promise problem in $\mathsf{QMA}$ admits a one-round entangled nonlocal game ($\mathsf{MIP}^*$) with a classical randomized polynomial-time referee, $k = O(1)$ non-communicating provers, $O(\mathrm{polylog}\, n)$ question and answer lengths, a constant completeness–soundness gap, and quantum polynomial-time (QPT) honest provers given $\mathrm{poly}(n)$ copies of a quantum witness.

Two primary paradigms have been pursued toward PC-11168: (I) the **Pauli-expectation / linear-check framework** (Natarajan–Vidick 2018; Natarajan–Nirkhe, arXiv:2403.13084), whose game gap scales as $\Omega(\mathrm{pgap}(H)/\|H\|_{\mathcal{P},1})$; and (II) the **teleportation / measurement-extraction + PCPP framework** (Grilo 2019; Metger–Natarajan–Zhang, arXiv:2404.19754; Bergamaschi–Metger–Vidick–Zhang, arXiv:2510.01333; Sun–Vidick, arXiv:2606.09588), which achieves $O(\log n)$ questions and constant gap in $\mathsf{MIP}^*$ (with $\mathrm{poly}(n)$ answers) or $\mathrm{polylog}(n)$ accessed qubits in a multi-round quantum-verifier qIOP.

We prove **six unconditional, quantitative theorems** that resolve Natarajan–Nirkhe Open Problem 1 in the near-saturation regime, establish explicit non-asymptotic worst-case scalar-filter lower bounds for Open Problem 3, advance Open Problems 2 and 4, and pinpoint mathematical obstructions separating both paradigms from PC-11168:

1. **Stabilizer-State Approximation & Near-Saturation Resolution of Natarajan–Nirkhe Open Problem 1 (Theorem 1):** For every $n$-qubit Hermitian operator $H = \sum_{P \in \mathcal{P}_n} \alpha_P P$ of arbitrary locality, the maximum energy over $n$-qubit stabilizer states satisfies
   $$\|H\|_{\mathcal{P},1} - \lambda_{\max}^{\mathrm{Stab}}(H) \;\le\; (2 + \sqrt{2})\big(\|H\|_{\mathcal{P},1} - \lambda_{\max}(H)\big).$$
   Consequently, any $\mathrm{poly}(n)$-term Hamiltonian family with $-I \preceq H_n \preceq I$, $\|H_n\|_{\mathcal{P},1} \le 1 + \delta$, and promise $\lambda_{\max}(H_n) \ge 1 - 1/p$ vs. $\le 1 - 1/q$ collapses to $\mathsf{NP}$ whenever $\delta < (\sqrt{2}-1)/q - \sqrt{2}/p$ (equivalently, for $0 \preceq M_n \preceq I$ with excess ratio $\rho = (\|M_n\|_{\mathcal{P},1}-1)/\gamma$, throughout the subcritical margin $\rho < \sqrt{2}-1 - \sqrt{2}\varepsilon/\gamma$), while $k$-fold tensor amplification has exact growth $\|M_n^{\otimes k}\|_{\mathcal{P},1} = \exp(k\ln(1+\rho\gamma))$ (diverging as $\exp(\Omega(\rho))$ when $\rho\gamma = O(1)$ is bounded). This leaves open the constant-excess window $\rho \in [\sqrt{2}-1, O(1)]$ still permitted by Eq. (7) of arXiv:2403.13084. We also prove that frustration-free linear $XZ$ Hamiltonians (Natarajan–Vidick 2018, Section 6.5) collapse to $\mathsf{P}$.
2. **Explicit Non-Asymptotic Worst-Case Pauli 1-Norm Lower Bound for Frustrated Scalar Spectral Filters — Advancing Natarajan–Nirkhe Open Problem 3 (Theorem 2):** Using the harmonic measure on the upper half-disk and Möbius automorphisms, we prove a valid piecewise derivative bound for all $L \ge 0$ (including $L < 1$) showing that *any* bounded scalar filter $f: [-1, 1] \to [-1, 1]$ (polynomial of arbitrary degree or arbitrary function) amplifying a spectral gap $\gamma \in (0, (1-|E_0|)/4)$ centered at $E_0 \in (-1, 1)$ to any gap $\Delta \in (0, 2]$ must satisfy, on the $1$-local classical $\|H_M\|_{\mathcal{P},1} = 1$ Hamiltonian $H_M = \frac{1}{M}\sum_{j=1}^M Z_j$ with $M = \lceil 2\ln(8/\Delta)/\gamma^2 \rceil$ and $y_0 := \frac{(1 - E_0^2)\Delta}{16\gamma}$,
   $$\|f(H_M)\|_{\mathcal{P},1} \;\ge\; \begin{cases} y_0, & 0 \le y_0 \le e^{\pi/4}, \\ \max\!\big(e^{\pi/4},\, \exp(\frac{\pi}{4e}\,y_0)\big), & y_0 > e^{\pi/4}, \end{cases}$$
   with the sharpened $\kappa \to 0^+$ exponent scaling as $(\frac{\pi}{8e} - o_\kappa(1))\frac{(1-(|E_0|+\gamma)^2)\Delta}{\gamma}$. While the same exponential order $\exp(\Omega((1-|E_0|)/\gamma))$ for fixed constant output gap $\Delta = \Omega(1)$ also follows from Ada–Fawzi–Kulkarni (arXiv:1704.03176v1, Theorem 3.4) by repeating spins in blocks of size $\lceil\gamma M\rceil + 1$ and fixing the remaining spins, Theorem 2 provides explicit non-asymptotic constants valid for all $\Delta \in (0, 2]$ (including sub-unit $L < 1$) via a short complex-analytic proof, matching Chebyshev upper bounds in the exponent when $y_0 > e^{\pi/4}$ and forming a pincer no-go theorem with Theorem 1 on the proved frustrated and near-saturation regimes (with the frustration-free endpoint $E_0 = 1-\gamma$ treated separately).
3. **Anticommutation-Graph & Degree-2 ncSoS Bounds — Advancing Natarajan–Nirkhe Open Problem 2 (Theorem 3):** Specializing the weighted-graph Lovász-$\vartheta$ bound of Xu–Schwonnek–Winter (arXiv:2308.00753v2, Theorem 26) to weights $w_P = |\alpha_P|$ gives $\lambda_{\max}(H) \le \sqrt{\|H\|_{\mathcal{P},1}\,\vartheta(G_{\mathrm{anti}}(H), w)}$. Advancing beyond this general upper bound for $XZ$ Hamiltonians (where $G_{\mathrm{anti}}(H)$ is bipartite, so $\vartheta = \alpha^*$ is computable in $\mathsf{P}$ via König's theorem), we prove an $\mathsf{NP}$ $\frac{1}{2}$-approximation $\lambda_{\max}^{\mathrm{Stab}}(H) \ge \frac{1}{2}\lambda_{\max}(H)$ and a constructive CSS stabilizer lower bound yielding the $\mathsf{P}$-computable sandwich $\alpha^* \le \lambda_{\max}^{\mathrm{Stab}}(H) \le \lambda_{\max}(H) \le \sqrt{\alpha^*}$ for ferromagnetic $XZ$ Hamiltonians.
4. **Dimension-Independent Uhlmann / Decoupling Barrier to 1-Round Basis-Revealed Single-Prover Oracularization (Theorem 4):** In any 1-round $k$-prover isometric encoding $V: (\mathbb{C}^2)^{\otimes N} \to \mathcal{H}_{\mathrm{or}} \otimes \mathcal{H}_{\mathrm{rest}}$, if a designated oracle prover $P_{\mathrm{or}}$ can extract both logical $Z$- and $X$-measurement distributions up to error $\epsilon$, then $D(\rho_{\mathrm{rest}}(z_0), \rho_{\mathrm{rest}}(x_0)) \le 4\sqrt{\epsilon}$ for all $z_0, x_0 \in \{0,1\}^N$ with *zero dependence on $N$, $k$, or Hilbert space dimension*. In any 1-round game model with such dual-basis oracle access and basis-specific acceptance on individually satisfiable $H^Z$ and $H^X$, Uhlmann's theorem gives a local cheating unitary $U_{\mathrm{or}}$ breaking soundness, pinpointing a structural barrier to collapsing Sun–Vidick's multi-round qIOP (arXiv:2606.09588) into a 1-round basis-revealed oracularized $\mathsf{MIP}^*$.
5. **Entanglement-Assisted SMP Lower Bound for Black-Box Per-Input Teleportation Answer Compression (Theorem 5):** Combining a zero-communication random-pad $\mathsf{IND}_t$ embedding with the entanglement-assisted random-access entropy inequality of Pawłowski et al. (arXiv:0905.2292v3, Eq. (12) and Supplement III–V), any 1-round 2-prover SMP protocol that evaluates a $t$-fold amplified 2-local disjunctive clause $f_t(a \oplus y) = \bigvee_{\ell=1}^t (x_{2\ell-1} \wedge x_{2\ell})$ with bias $\delta$ on **every** input $x \in \{0,1\}^{2t}$ under an independent uniformly random teleportation mask $a$ via an $L$-bit classical message from Alice (even with arbitrary shared entanglement and unlimited message length from Bob) requires $L \ge \frac{2}{\ln 2}\delta^2 t = \Omega(t)$, ruling out black-box per-input compression of independently masked teleportation shares.
6. **Exact Minimum Code Size $k = 3$ for Weakly Self-Dual CSS Templates & $k = 2$ Obstructions — Advancing Natarajan–Nirkhe Open Problem 4 (Theorem 6):** Applying the known pure distance-$2$ length-$3$ quadratic-residue CSS code family $[[3, 1, 2]]_{\mathbb{F}_{4^s}}$ ($s \ge 1$) of Ketkar et al. (arXiv:quant-ph/0508070v2, Theorem 40 and Corollary 21, whose check space is generated by $(\omega, \omega^2, 1) = \omega(1, \omega, \omega^2)$; base $s=1$ code also presented in Koh et al., arXiv:2601.20927v1, Eq. (48)) paired with Seroussi–Lempel self-dual $\mathbb{F}_2$-bases inside the Natarajan–Vidick template, we verify all algebraic CSS-template properties at the exact minimum prover count $k = 3$ (reducing from $k = 7$ Steane while restricting claims strictly to the proved code-template properties rather than claiming an unconditional 3-prover compiler). Conversely, $k = 2$ is algebraically impossible in any weakly self-dual CSS template ($k - 2k' \le 0$), and applying the entanglement-assisted random-access entropy inequality of Pawłowski et al. (arXiv:0905.2292v3, Eq. (12) and Supplement III–V) to $r$ linearly independent queried parities in blind 2-prover teleportation forces $L \ge \frac{2r}{\ln 2}\bar{\delta}_{\mathrm{ind}}^2$ bits (including arbitrary decoder side information $(R, B)$ independent of the teleportation pad $a$).

All six theorems, exact finite-size constants, LP/SDP/eigenvalue bounds, explicit Steane and $[[3,1,2]]_{\mathbb{F}_4}$ constructions, and negative controls are independently verified in `verify.py`.

---

## 1. Problem Context and Landscape

**PC-11168** asks whether every promise problem $L = (L_{\mathrm{yes}}, L_{\mathrm{no}}) \in \mathsf{QMA}$ admits a one-round entangled nonlocal game ($\mathsf{MIP}^*$) with:
- a classical randomized polynomial-time verifier $V$,
- a constant number $k = O(1)$ of non-communicating provers $P_1, \dots, P_k$,
- question lengths $q(n) = O(\mathrm{polylog}\, n)$ and answer lengths $a(n) = O(\mathrm{polylog}\, n)$,
- a constant completeness–soundness gap $c - s = \Omega(1)$,
- **efficient honest provers**: on YES instances, given $\ket{\psi}^{\otimes \mathrm{poly}(n)}$ for a suitable $\mathrm{poly}(n)$-qubit witness $\ket{\psi}$, the honest provers prepare their shared entangled state and compute their responses in quantum polynomial time (QPT), while soundness holds against arbitrary unbounded entangled strategies of arbitrary Hilbert space dimension.

### 1.1 State of the Art (2018–2026)

A complete literature audit confirms that PC-11168 remains open as of late 2026:
- **Unbounded provers:** Ji–Natarajan–Vidick–Wright–Yuen (arXiv:2001.04383) proved $\mathsf{MIP}^* = \mathsf{RE}$, and Natarajan–Zhang (arXiv:2304.14290) refined this to $\mathsf{MIP}^*[q = O(1), a = O(\mathrm{polylog}\, n)] = \mathsf{RE}$. However, honest provers for $\mathsf{QMA}$ in these protocols run in $\exp(n)$ time (computing a classical tableau of an $\mathsf{NTIME}[\exp(n)]$ simulation).
- **Efficient provers for $\mathsf{AM}$:** Natarajan–Nirkhe (arXiv:2403.13084) constructed a prover-efficient $\mathsf{MIP}^*$ with $O(\mathrm{polylog}\, n)$ messages for $\mathsf{AM}$ via introspection and classical PCPP answer reduction.
- **Pauli-expectation games and the Pauli 1-norm obstruction:** Natarajan–Vidick (arXiv:1801.03821, FOCS 2018) constructed a 7-prover Steane-code games PCP whose completeness–soundness gap scales linearly with $\mathrm{pgap}(H) / \|H\|_{\mathcal{P},1}$ for $Y$-free Hamiltonians. As documented by Natarajan–Nirkhe (arXiv:2403.13084, Section 4), their tensor-product gap amplification erroneously neglected the exponential growth of $\|H\|_{\mathcal{P},1}$. Section 5 of arXiv:2403.13084 formulated four explicit open stepping-stone problems (Problems 1–4) toward PC-11168.
- **Question-succinct $\mathsf{MIP}^*$ and derandomized gap amplification:** Metger–Natarajan–Zhang (arXiv:2404.19754) combined Grilo's 2-prover teleportation protocol with de la Salle's $\varepsilon$-biased Pauli braiding test to obtain question-succinct verification (and compiled it cryptographically via KLVY + Killian into a single-prover succinct argument for $\mathsf{QMA}$). Ma–Natarajan (arXiv:2509.24390) proved $\mathsf{QMA}_1$-completeness of 5-local dual-basis $XZ$ projector Hamiltonians, and Bergamaschi–Metger–Vidick–Zhang (arXiv:2510.01333) proved deterministic derandomized tensor-product gap amplification for layered Hamiltonians, yielding $\mathrm{poly}(n)$-term constant-gap $XZ$ Hamiltonians and pointing toward $O(\log n)$-question, $\mathrm{poly}(n)$-answer efficient-prover $\mathsf{MIP}^*$ protocols, while explicitly leaving succinct answers open.
- **Interactive quantum-verifier local checking (qIOP):** Sun–Vidick (arXiv:2606.09588) constructed a $(\mathrm{poly}, \mathrm{polylog}, \mathrm{polylog})$-qIOP for $\mathsf{QMA}$ with efficient honest provers and constant soundness gap by encoding an amplified $XZ$ Hamiltonian witness in a quantum locally testable code (qLTC) and interactively extracting measurement blocks of size $m \ll d_q$ before running a classical PCPP. (With asymptotically good qLTCs, e.g., Gay–Jeronimo, arXiv:2609.20780, query and round complexities reduce to $O(1)$; Bafna–Nguyen–Zhang, arXiv:2610.04952, establish locality-preserving gap amplification with combinatorial soundness, which also does not directly yield a classical-referee 1-round $\mathsf{MIP}^*$.)

### 1.2 Summary of Our Contributions

| Result | Target Open Question | Main Quantitative Statement |
| :--- | :--- | :--- |
| **Theorem 1** | Natarajan–Nirkhe Open Problem 1 (near-saturation regime) | $\|H\|_{\mathcal{P},1} - \lambda_{\max}^{\mathrm{Stab}}(H) \le (2 + \sqrt{2})(\|H\|_{\mathcal{P},1} - \lambda_{\max}(H))$; $\mathsf{NP}$ collapse for $\rho < \sqrt{2}-1-\sqrt{2}\varepsilon/\gamma$; exact tensor growth $\exp(k\ln(1+\rho\gamma))$; $\mathsf{P}$ collapse for NV18 linear $XZ$ |
| **Theorem 2** | Natarajan–Nirkhe Open Problem 3 (explicit non-asymptotic scalar-filter lower bound, refining `arXiv:1704.03176v1` Thm. 3.4) | $\|f(H_M)\|_{\mathcal{P},1} \ge y_0$ ($y_0 \le e^{\pi/4}$) and $\ge \max(e^{\pi/4}, e^{\frac{\pi}{4e}y_0})$ ($y_0 > e^{\pi/4}$) with $y_0 = \frac{(1-E_0^2)\Delta}{16\gamma}$ for *all* scalar filters $f:[-1,1]\to[-1,1]$ and all $\Delta \in (0, 2]$ |
| **Theorem 3** | Natarajan–Nirkhe Open Problem 2 (building on `arXiv:2308.00753v2` Thm. 26) | $\lambda_{\max}(H) \le \sqrt{\|H\|_{\mathcal{P},1}\,\vartheta(G_{\mathrm{anti}}, w)}$ (`2308.00753v2`); new $\mathsf{P}$-computable bipartite $\alpha^*$ + CSS sandwich $\alpha^* \le \lambda_{\max}^{\mathrm{Stab}} \le \lambda_{\max} \le \sqrt{\alpha^*}$ for ferromagnetic $XZ$ |
| **Theorem 4** | Basis-revealed 1-round single-prover oracularization | $D(\rho_{\mathrm{rest}}(z_0), \rho_{\mathrm{rest}}(x_0)) \le 4\sqrt{\epsilon}$ (independent of $N, k, \dim$); cheating $U_{\mathrm{or}}$ under dual-basis oracle access & basis-specific acceptance |
| **Theorem 5** | Black-box per-input SMP teleportation compression (via `arXiv:0905.2292v3` + $\mathsf{IND}_t$ embedding) | $L \ge \frac{2}{\ln 2}\delta^2 t$ for entanglement-assisted 1-round SMP evaluation of $t$-fold amplified clauses on independently masked inputs |
| **Theorem 6** | Natarajan–Nirkhe Open Problem 4 (using `quant-ph/0508070v2` Thm. 40 & Cor. 21; `arXiv:0905.2292v3`) | NV18 CSS-template verification at exact minimum $k = 3$ via Ketkar et al.'s $[[3,1,2]]_{\mathbb{F}_{4^s}}$ ($s \ge 1$) + Seroussi–Lempel bases; $k = 2$ CSS impossibility & blindness bound $L \ge \frac{2r}{\ln 2}\bar{\delta}_{\mathrm{ind}}^2$ |

---

## 2. Preliminaries and Notation

Let $\mathcal{P}_n = \{I, X, Y, Z\}^{\otimes n}$ denote the set of $4^n$ unsigned $n$-qubit Pauli operators (each Hermitian with $P^2 = I$ and $\mathrm{Tr}(PQ) = 2^n \delta_{P,Q}$). Every $n$-qubit Hermitian operator $H$ admits a unique real Pauli expansion
$$H = \sum_{P \in \mathcal{P}_n} \alpha_P P, \qquad \alpha_P = 2^{-n}\mathrm{Tr}(H P) \in \mathbb{R}.$$
Its **Pauli 1-norm** is
$$\|H\|_{\mathcal{P},1} := \sum_{P \in \mathcal{P}_n} |\alpha_P|,$$
and its operator norm is $\|H\|_{\mathrm{op}} = \max(|\lambda_{\max}(H)|, |\lambda_{\min}(H)|) \le \|H\|_{\mathcal{P},1}$.
Note that $(\mathrm{Herm}((\mathbb{C}^2)^{\otimes n}), \|\cdot\|_{\mathcal{P},1})$ is a real submultiplicative normed space inside the complex Banach algebra $\mathcal{B}((\mathbb{C}^2)^{\otimes n})$ equipped with $\|\sum_P c_P P\|_{\mathcal{P},1} = \sum_P |c_P|$: for any two operators $A = \sum_P a_P P$ and $B = \sum_Q b_Q Q$, since each product $PQ$ equals a phase in $\{\pm 1, \pm i\}$ times a unique element of $\mathcal{P}_n$,
$$\|AB\|_{\mathcal{P},1} \le \sum_{P, Q} |a_P| |b_Q| = \|A\|_{\mathcal{P},1} \|B\|_{\mathcal{P},1}.$$

Let $\mathrm{Stab}_n \subset (\mathbb{C}^2)^{\otimes n}$ denote the set of $n$-qubit pure **stabilizer states** (states of the form $U_C \ket{0^n}$ for an $n$-qubit Clifford unitary $U_C$). Every $\ket{\phi} \in \mathrm{Stab}_n$ is uniquely specified by an $O(n^2)$-bit binary symplectic tableau; for any Pauli $P \in \mathcal{P}_n$, $\bra{\phi} P \ket{\phi} \in \{-1, 0, +1\}$ is computable in $O(n^2)$ classical deterministic time (Gottesman–Knill). We define
$$\lambda_{\max}^{\mathrm{Stab}}(H) := \max_{\ket{\phi} \in \mathrm{Stab}_n} \bra{\phi} H \ket{\phi}.$$

For quantum states $\rho, \sigma$, the trace distance is $D(\rho, \sigma) := \frac{1}{2}\|\rho - \sigma\|_1$ and the Uhlmann fidelity is $F(\rho, \sigma) := \mathrm{Tr}\sqrt{\rho^{1/2}\sigma\rho^{1/2}} = \max_{\ket{\Phi_\rho}, \ket{\Phi_\sigma}} |\langle \Phi_\rho | \Phi_\sigma \rangle|$, obeying the Fuchs–van de Graaf inequalities $1 - F(\rho, \sigma) \le D(\rho, \sigma) \le \sqrt{1 - F(\rho, \sigma)^2}$.

---

## 3. Stabilizer-State Approximation and Near-Saturation Resolution of Natarajan–Nirkhe Open Problem 1

In arXiv:2403.13084 (Lemma 7, Eq. (7), and Section 5, Open Problem 1), Natarajan and Nirkhe observed that the tensor-product amplification $H' = 2(\frac{I+H}{2})^{\otimes k} - I$ satisfies Eq. (7), $\|H'\|_{\mathcal{P},1} \le 1 + 2(\frac{1 + \|H\|_{\mathcal{P},1}}{2})^k$, which remains $O(1)$ at $k = \Theta(q)$ whenever $\|H\|_{\mathcal{P},1} \le 1 + O(1/q)$ (and $\le 3$ if $\|H\|_{\mathcal{P},1} \le 1$), and asked whether there exists a $\mathsf{QMA}$-complete family of (possibly nonlocal) Hamiltonians with bounded $\|H\|_{\mathcal{P},1}$ amenable to this amplification. We resolve this question negatively in the **near-saturation regime** $\|H\|_{\mathcal{P},1} \le 1 + \delta$ with $\delta < (\sqrt{2}-1)/q - \sqrt{2}/p$, while showing that Eq. (7) still permits a narrow constant-excess window $\rho = (\|H\|_{\mathcal{P},1}-1)q \in [\sqrt{2}-1, O(1)]$.

### Theorem 1 (Stabilizer-State Approximation for Bounded Pauli 1-Norm)

Let $H = \sum_{P \in \mathcal{P}_n} \alpha_P P$ be any $n$-qubit Hermitian operator (of arbitrary locality and sparsity). Then
$$\lambda_{\max}^{\mathrm{Stab}}(H) \;\ge\; \lambda_{\max}(H) - (1 + \sqrt{2})\big(\|H\|_{\mathcal{P},1} - \lambda_{\max}(H)\big), \tag{1}$$
equivalently,
$$\|H\|_{\mathcal{P},1} - \lambda_{\max}^{\mathrm{Stab}}(H) \;\le\; (2 + \sqrt{2})\big(\|H\|_{\mathcal{P},1} - \lambda_{\max}(H)\big). \tag{2}$$

#### Proof

Let $w_P := |\alpha_P| \ge 0$ and $s_P := \mathrm{sign}(\alpha_P) \in \{-1, +1\}$ (with $s_P = +1$ if $\alpha_P = 0$), so $H = \sum_{P \in \mathcal{P}_n} w_P (s_P P)$ and $\|H\|_{\mathcal{P},1} = \sum_P w_P$. Let $\ket{\psi} \in (\mathbb{C}^2)^{\otimes n}$ be a unit eigenvector achieving $\bra{\psi} H \ket{\psi} = \lambda_{\max}(H)$, and define
$$x_P := s_P \bra{\psi} P \ket{\psi} \in [-1, 1] \qquad \text{for every } P \in \mathcal{P}_n.$$
Then
$$\eta := \|H\|_{\mathcal{P},1} - \lambda_{\max}(H) = \sum_{P \in \mathcal{P}_n} w_P (1 - x_P) \ge 0.$$

Define the high-correlation Pauli subset
$$S := \left\{ P \in \mathcal{P}_n : x_P > \frac{1}{\sqrt{2}} \right\}.$$

**Claim 1.1 (Mutual commutativity of $S$).** Every two operators $P, Q \in S$ commute.

*Proof of Claim 1.1.* Since $P, Q \in \mathcal{P}_n$, either $PQ = QP$ or $PQ = -QP$. Suppose for contradiction that $PQ = -QP$. Then
$$(s_P P + s_Q Q)^2 = P^2 + Q^2 + s_P s_Q(PQ + QP) = 2I.$$
Hence $\|s_P P + s_Q Q\|_{\mathrm{op}} = \sqrt{2}$, which implies
$$x_P + x_Q = \bra{\psi}(s_P P + s_Q Q)\ket{\psi} \le \sqrt{2}.$$
This contradicts $x_P > 1/\sqrt{2}$ and $x_Q > 1/\sqrt{2}$. $\blacksquare$

Because $S$ is a pairwise commuting subset of $\mathcal{P}_n$, it generates an abelian Pauli subgroup $\langle S \rangle$ (modulo phases) that can be extended to a **maximal abelian subgroup** $\mathcal{A} \subset \mathcal{P}_n$ of size $|\mathcal{A}| = 2^n$ (generated by $n$ independent commuting unsigned Paulis $G_1, \dots, G_n \in \mathcal{P}_n$). Let $\{ \ket{\phi_b} : b \in \{0,1\}^n \} \subset \mathrm{Stab}_n$ be the joint orthonormal stabilizer eigenbasis of $\mathcal{A}$ (so $G_j \ket{\phi_b} = (-1)^{b_j} \ket{\phi_b}$).

Consider the dephasing channel $\mathcal{D}_{\mathcal{A}}(\rho) := \sum_{b \in \{0,1\}^n} |\phi_b\rangle\langle\phi_b|\, \rho\, |\phi_b\rangle\langle\phi_b|$ applied to $|\psi\rangle\langle\psi|$, with probability weights $p(b) := |\langle \phi_b | \psi \rangle|^2$.
- For every $P \in \mathcal{A}$: $P$ is diagonal in $\{\ket{\phi_b}\}$, so $\sum_b p(b) \bra{\phi_b} P \ket{\phi_b} = \bra{\psi} P \ket{\psi}$.
- For every $P \in \mathcal{P}_n \setminus \mathcal{A}$: by maximality of $\mathcal{A}$, $P$ anticommutes with at least one generator $G_j \in \mathcal{A}$. Therefore, for every $b \in \{0,1\}^n$,
  $$\bra{\phi_b} P \ket{\phi_b} = \bra{\phi_b} G_j P G_j \ket{\phi_b} = -\bra{\phi_b} P \ket{\phi_b} \implies \bra{\phi_b} P \ket{\phi_b} = 0.$$

Consequently, by averaging over $p(b)$,
$$\lambda_{\max}^{\mathrm{Stab}}(H) \;\ge\; \max_{b \in \{0,1\}^n} \bra{\phi_b} H \ket{\phi_b} \;\ge\; \sum_{b \in \{0,1\}^n} p(b) \bra{\phi_b} H \ket{\phi_b} \;=\; \sum_{P \in \mathcal{A}} w_P x_P \;=\; \lambda_{\max}(H) - \sum_{P \notin \mathcal{A}} w_P x_P.$$

Now every $P \notin \mathcal{A}$ satisfies $P \notin S$ (since $S \subseteq \mathcal{A}$), hence $x_P \le \frac{1}{\sqrt{2}}$. On the interval $x \in [-1, 1/\sqrt{2}]$, the elementary inequality
$$x \;\le\; \frac{1/\sqrt{2}}{1 - 1/\sqrt{2}}(1 - x) \;=\; (1 + \sqrt{2})(1 - x)$$
holds pointwise (since $(2 + \sqrt{2})x \le (2 + \sqrt{2})/\sqrt{2} = 1 + \sqrt{2}$). Therefore,
$$\sum_{P \notin \mathcal{A}} w_P x_P \;\le\; (1 + \sqrt{2}) \sum_{P \notin \mathcal{A}} w_P (1 - x_P) \;\le\; (1 + \sqrt{2}) \sum_{P \in \mathcal{P}_n} w_P (1 - x_P) \;=\; (1 + \sqrt{2})\,\eta.$$
Substituting this into the dephasing lower bound yields
$$\lambda_{\max}^{\mathrm{Stab}}(H) \;\ge\; \lambda_{\max}(H) - (1 + \sqrt{2})\big(\|H\|_{\mathcal{P},1} - \lambda_{\max}(H)\big),$$
and subtracting both sides from $\|H\|_{\mathcal{P},1}$ gives $\|H\|_{\mathcal{P},1} - \lambda_{\max}^{\mathrm{Stab}}(H) \le (2 + \sqrt{2})(\|H\|_{\mathcal{P},1} - \lambda_{\max}(H))$. $\square$

### Corollary 1.1 (Negative Resolution of Natarajan–Nirkhe Open Problem 1)

Let $\{H_n\}$ be any family of $n$-qubit Hamiltonians (of arbitrary locality, specified as a sum of $\mathrm{poly}(n)$ Pauli terms with poly-bit rational coefficients) satisfying $-I \preceq H_n \preceq I$, $\|H_n\|_{\mathcal{P},1} \le 1 + \delta(n)$, and the promise:
- **YES:** $\lambda_{\max}(H_n) \ge 1 - \frac{1}{p(n)}$,
- **NO:** $\lambda_{\max}(H_n) \le 1 - \frac{1}{q(n)}$,

where $p(n) > q(n) > 0$. Whenever
$$\delta(n) \;<\; (\sqrt{2} - 1)\frac{1}{q(n)} - \frac{\sqrt{2}}{p(n)}, \tag{3}$$
the promise problem lies in **$\mathsf{NP}$**. In particular, for $\|H_n\|_{\mathcal{P},1} \le 1$ ($\delta = 0$), the problem lies in $\mathsf{NP}$ whenever $p(n) > (2 + \sqrt{2}) q(n) \approx 3.4142\, q(n)$.

#### Proof

On a YES instance, Theorem 1 yields a stabilizer state $\ket{\phi} \in \mathrm{Stab}_n$ with
$$\bra{\phi} H_n \ket{\phi} \;\ge\; (2 + \sqrt{2})\left(1 - \frac{1}{p}\right) - (1 + \sqrt{2})(1 + \delta) \;=\; 1 - (1 + \sqrt{2})\delta - \frac{2 + \sqrt{2}}{p}.$$
Condition (3) is algebraically equivalent to $(1 + \sqrt{2})\delta + \frac{2 + \sqrt{2}}{p} < \frac{1}{q}$ (using $\frac{1}{1+\sqrt{2}} = \sqrt{2}-1$ and $\frac{2+\sqrt{2}}{1+\sqrt{2}} = \sqrt{2}$). Thus on YES instances there exists an $O(n^2)$-bit stabilizer tableau witness $\ket{\phi}$ with $\bra{\phi} H_n \ket{\phi} > 1 - \frac{1}{q}$, verifiable in deterministic polynomial time via Gottesman–Knill, whereas on NO instances every state satisfies $\bra{\phi} H_n \ket{\phi} \le \lambda_{\max}(H_n) \le 1 - \frac{1}{q}$. $\square$

*Remark (Comparison with Lemma 7, Eq. (7) of arXiv:2403.13084).* For Lemma 7 tensor-product amplification $H' = 2(\frac{I+H}{2})^{\otimes k} - I$ to produce a constant promise gap in the standard $\mathsf{QMA}$ regime ($1/p \ll 1/q$), one requires $p \gg q$ (indeed $p > (2 + \sqrt{2})q$ holds automatically whenever $p \ge 4q$). Hence **no $\mathsf{QMA}$-complete Hamiltonian family can satisfy Natarajan–Nirkhe Open Problem 1 in the near-saturation regime $\|H\|_{\mathcal{P},1} \le 1 + \delta$ with $\delta < (\sqrt{2}-1)/q - \sqrt{2}/p$ (in particular $\|H\|_{\mathcal{P},1} \le 1$) unless $\mathsf{QMA} = \mathsf{NP}$**. However, Eq. (7) of arXiv:2403.13084 ($\|H'\|_{\mathcal{P},1} \le 1 + 2(\frac{1 + \|H\|_{\mathcal{P},1}}{2})^k$) still gives $\|H'\|_{\mathcal{P},1} \le 1 + 2e^c = O(1)$ at $k = 2q$ whenever $\|H\|_{\mathcal{P},1} = 1 + c/q$ for any constant $c \ge \sqrt{2} - 1$; whether a $\mathsf{QMA}$-complete family exists inside this constant-excess window $c \in [\sqrt{2} - 1, O(1)]$ remains open.

### Corollary 1.2 (Regimes of the Pauli Excess Ratio $\rho$ Under Tensor-Product Amplification)

For any positive semidefinite Hamiltonian family $\{M_n\}$ with $0 \preceq M_n \preceq I$, $\lambda_{\max}^{\mathrm{YES}}(M_n) \ge 1 - \varepsilon_n$, and $\lambda_{\max}^{\mathrm{NO}}(M_n) \le 1 - \gamma_n$ (with $0 \le \varepsilon_n < \gamma_n$), define the dimensionless **Pauli excess ratio**
$$\rho(M_n) := \frac{\|M_n\|_{\mathcal{P},1} - 1}{\gamma_n}.$$
1. **Subcritical regime ($\rho(M_n) < \sqrt{2} - 1 - \sqrt{2}\,\varepsilon_n/\gamma_n$, in particular $\rho(M_n) \le \sqrt{2} - 1 - c_0$ with any uniform subcritical margin $c_0 > 0$ when $\varepsilon_n = o(\gamma_n)$):** Setting $\delta_n = \rho(M_n)\gamma_n$, $p_n = 1/\varepsilon_n$, and $q_n = 1/\gamma_n$ in Corollary 1.1 Eq. (3) places the promise problem unconditionally in $\mathsf{NP}$.
2. **Exact tensor-product growth and supercritical divergence ($\rho(M_n) = \omega(1)$):** Because Pauli strings multiply distinctly across tensor factors, $k$-fold tensor-product amplification $M_n^{\otimes k}$ satisfies the **exact** identity
   $$\|M_n^{\otimes k}\|_{\mathcal{P},1} \;=\; \|M_n\|_{\mathcal{P},1}^k \;=\; \exp\!\Big(k\ln\big(1 + \rho(M_n)\gamma_n\big)\Big).$$
   For $k = \Theta(1/\gamma_n)$ (as needed to amplify a gap $\gamma_n$ to constant), this exact norm diverges super-constantly whenever $\rho(M_n) \to \infty$ (since $\frac{1}{\gamma_n}\ln(1+\rho_n\gamma_n) \to \infty$ both when $\rho_n\gamma_n = O(1)$ and when $\rho_n\gamma_n \to \infty$). Moreover, whenever **$\rho(M_n)\gamma_n = \|M_n\|_{\mathcal{P},1} - 1 = O(1)$ is bounded** (as for standard $O(1)$-local Hamiltonians), $\ln(1 + \rho_n\gamma_n) = \Theta(\rho_n\gamma_n)$ yields $\|M_n^{\otimes k}\|_{\mathcal{P},1} = \exp(\Omega(\rho(M_n)))$. *(Boundedness of $\rho\gamma$ is genuinely required for the $\exp(\Omega(\rho))$ form: for $M = \frac{1}{2}(I + A^{\otimes m}\otimes I^{\otimes(n-m)})$ with $A = \frac{3X+4Z}{5}$, $m = \lfloor\log_2 n\rfloor$, $\gamma = 1/n$, and $k = n$, we have $L := \|M\|_{\mathcal{P},1} = \frac{1 + (7/5)^m}{2} \to \infty$, $\rho = n(L-1)$, and $\frac{\ln\|M^{\otimes k}\|_{\mathcal{P},1}}{\rho} = \frac{\ln L}{L - 1} \to 0$, even though the exact norm $L^n = \exp(n\ln L)$ still diverges super-constantly.)*
3. **Open constant-excess window ($\rho(M_n) \in [\sqrt{2}-1, O(1)]$):** Inside this constant-factor window—still permitted by Eq. (7) of arXiv:2403.13084—$k$-fold tensor amplification at $k = \Theta(1/\gamma_n)$ preserves $O(1)$ Pauli 1-norm while Theorem 1 does not force an $\mathsf{NP}$ collapse. Moreover, this window is *non-empty conditional on the Hamiltonian qPCP conjecture*: any $k$-local $XZ$ projector Hamiltonian $H_{\mathrm{qPCP}} = \frac{1}{m}\sum_{i=1}^m \Pi_i$ with constant gap $\gamma = \Omega(1)$ satisfies $M = I - H_{\mathrm{qPCP}}$, $\|M\|_{\mathcal{P},1} \le 2^{k/2} = O(1)$, so $\rho(M) \le (2^{k/2}-1)/\gamma = O(1)$. *(We limit our claims to these proved subcritical and supercritical regimes rather than asserting a sharp complexity transition at $\rho = \sqrt{2}-1$.)*

### Corollary 1.3 (Collapse of Frustration-Free Linear $XZ$ Hamiltonians to $\mathsf{P}$)

In Natarajan–Vidick (arXiv:1801.03821, Section 6.5, Definition 6.14), a Hamiltonian $H = \mathbb{E}_{W \in \{X,Z\}, j \in [\ell]} \Pi_{W,j}$ on $n$ qudits of prime-power dimension $q = p^e$ is in *linear $XZ$ form* if the nullspace of each $W$-diagonal projector $\Pi_{W,j}$ is an affine subspace $\{a \in \mathbb{F}_q^n : s_{W,j,i}\cdot a = b_{W,j,i},\, i \in [t_{W,j}]\}$. Every frustration-free instance ($\lambda_{\min}(H) = 0$) is decidable in **deterministic polynomial time $\mathsf{P}$**.

#### Proof

A nonzero state $\ket{\psi} \in (\mathbb{C}^q)^{\otimes n}$ satisfies $H \ket{\psi} = 0$ if and only if $\Pi_{W,j}\ket{\psi} = 0$ for all $(W, j)$, which holds if and only if $\ket{\psi}$ is a simultaneous $+1$ eigenstate of every generalized Pauli operator
$$g_{W,j,i} := \omega_p^{-\mathrm{tr}_{\mathbb{F}_q/\mathbb{F}_p}(c \cdot b_{W,j,i})}\, \tau_W(c \cdot s_{W,j,i}) \qquad (\forall W, j, i, \; \forall c \in \mathbb{F}_q),$$
where $\omega_p = e^{2\pi i/p}$. A finite set of generalized Pauli operators admits a common nonzero $+1$ eigenstate if and only if: (i) all generators pairwise commute, i.e. $\mathrm{tr}(c s_{X,j,i} \cdot c' s_{Z,j',i'}) = 0$ in $\mathbb{F}_p$ for all $c, c' \in \mathbb{F}_q$ (equivalently $s_{X,j,i} \cdot s_{Z,j',i'} = 0$ in $\mathbb{F}_q$), and (ii) no linear relation among the generators produces a nontrivial scalar phase $\omega_p^r I$ ($r \neq 0$), which reduces directly to consistency of two linear systems $S_Z a = b_Z$ and $S_X a' = b_X$ over $\mathbb{F}_q$. Both (i) and (ii) are checked in deterministic polynomial time via Gaussian elimination over $\mathbb{F}_q$. $\square$

*(This resolves the open remark in arXiv:1801.03821, Section 1, which noted that $\mathsf{QMA}_1$-hardness of frustration-free linear $XZ$ Hamiltonians was unknown.)*


---

## 4. Worst-Case Exponential Pauli 1-Norm Lower Bound for Frustrated Scalar Spectral Filters (Advancing Natarajan–Nirkhe Open Problem 3)

In arXiv:2403.13084 (Section 5, Open Problem 3), Natarajan and Nirkhe ask how to bound $\|f(H)\|_{\mathcal{P},1}$ in terms of $\|H\|_{\mathcal{P},1}$ and properties of $f$, motivated by polynomial gap amplification schemes (Hastings; Arad–Landau–Vazirani; Arad–Kitaev–Landau–Vazirani; Anshu–Harrow–Soleimanifar). We prove a **worst-case exponential lower bound** on $\|f(H)\|_{\mathcal{P},1}$ for *any* bounded scalar spectral filter $f: [-1, 1] \to [-1, 1]$ (polynomial of arbitrary degree or arbitrary non-polynomial function) amplifying a frustrated spectral gap, realized already on a $1$-local classical Hamiltonian with $\|H\|_{\mathcal{P},1} = 1$ (while leaving instance-specific upper bounds beyond Banach-algebra submultiplicativity open).

### Lemma 2.1 (Sharp Piecewise Derivative Bound on the Unit Disk via Half-Disk Harmonic Measure)

Let $\phi(z)$ be holomorphic on the open unit disk $\mathbb{D} = \{z \in \mathbb{C} : |z| < 1\}$ and continuous on $\overline{\mathbb{D}}$, satisfying:
1. $|\phi(z)| \le L$ for all $z \in \overline{\mathbb{D}}$ (for any $L \ge 0$, including $L < 1$), and
2. $|\phi(x)| \le 1$ for all $x \in [-1, 1]$.

Then for every $x_0 \in (-1, 1)$,
$$|\phi'(x_0)| \;\le\; \frac{1}{1 - x_0^2} \cdot \Phi(L), \qquad \Phi(L) := \begin{cases} L, & 0 \le L < e^{\pi/4}, \\[4pt] \dfrac{4e}{\pi}\ln L, & L \ge e^{\pi/4}. \end{cases} \tag{4}$$
*(In particular, when $L \ge 1$, both branches satisfy $\Phi(L) \le \frac{4e}{\pi}\ln(eL)$, whereas for $0 \le L < 1$ the first branch gives the exact Cauchy bound $|\phi'(x_0)| \le L/(1-x_0^2)$.)*

#### Proof

**Step 1 (Reduction to $x_0 = 0$ via Möbius automorphism).** Fix $x_0 \in (-1, 1)$ and define the Möbius automorphism $m(w) := \frac{w + x_0}{1 + x_0 w}$, which maps $\mathbb{D}$ bijectively onto $\mathbb{D}$ and $[-1, 1]$ bijectively onto $[-1, 1]$, with $m(0) = x_0$ and $m'(0) = 1 - x_0^2$. Setting $\psi(w) := \phi(m(w))$, we have $|\psi(w)| \le L$ on $\overline{\mathbb{D}}$, $|\psi(x)| \le 1$ on $[-1, 1]$, and $\psi'(0) = (1 - x_0^2)\phi'(x_0)$. Thus it suffices to prove $|\psi'(0)| \le \Phi(L)$.

**Step 2 (Direct Cauchy bound for $0 \le L < e^{\pi/4}$).** For every $r \in (0, 1)$, Cauchy's integral formula gives
$$|\psi'(0)| = \left|\frac{1}{2\pi i}\oint_{|w|=r} \frac{\psi(w)}{w^2}\,dw\right| \le \frac{L}{r}.$$
Letting $r \to 1^-$ yields $|\psi'(0)| \le L$ unconditionally for all $L \ge 0$, establishing the first branch of (4) (including $0 \le L < 1$).

**Step 3 (Two-Constants Theorem for $L \ge e^{\pi/4}$).** Now assume $L \ge e^{\pi/4} > 1$. On the open upper half-disk $\mathbb{D}^+ = \{w \in \mathbb{D} : \mathrm{Im}\, w > 0\}$, consider
$$h(w) := \frac{2}{\pi}\,\mathrm{Im}\,\log\!\left(\frac{1 + w}{1 - w}\right) = \frac{2}{\pi}\,\arg\!\left(\frac{1 + w}{1 - w}\right) \in (0, 1).$$
Since $\frac{1+w}{1-w}$ maps $\mathbb{D}^+$ conformally onto the first quadrant (for $w = re^{i\theta}$ with $0 < \theta < \pi$, $\frac{1+w}{1-w} = \frac{1 - r^2 + 2ir\sin\theta}{|1-w|^2}$ has positive real and imaginary parts), $h(w)$ is harmonic on $\mathbb{D}^+$, continuous up to $\partial \mathbb{D}^+ \setminus \{-1, 1\}$, and takes boundary values $h(x) = 0$ on $(-1, 1)$ and $h(e^{i\theta}) = 1$ on $(0, \pi)$. For any $\varepsilon > 0$, the subharmonic function $u_\varepsilon(w) := \ln(|\psi(w)| + \varepsilon) - \ln(L + \varepsilon)\,h(w) - \ln(1 + \varepsilon)(1 - h(w))$ on $\mathbb{D}^+$ has $\limsup u_\varepsilon \le 0$ at every boundary point of $\partial \mathbb{D}^+$. By the Lindelöf maximum principle and symmetry on $\mathbb{D}^-$, letting $\varepsilon \to 0^+$ gives $|\psi(w)| \le L^{\,\frac{2}{\pi}\left|\arg\frac{1+w}{1-w}\right|}$ for all $w \in \mathbb{D}$.

For any $r \in (0, 1)$ and $|w| = r$,
$$\left|\arg\frac{1+w}{1-w}\right| = \arctan\!\left(\frac{2r|\sin\theta|}{1 - r^2}\right) \le \arctan\!\left(\frac{2r}{1 - r^2}\right) = 2\arctan(r) \le 2r,$$
so $|\psi(w)| \le L^{\frac{4}{\pi} r}$ on $|w| = r$ and Cauchy's integral formula gives $|\psi'(0)| \le L^{\frac{4}{\pi} r}/r$. Since $\ln L \ge \frac{\pi}{4}$, setting $r := \frac{\pi}{4\ln L} \in (0, 1]$ (taking $r \to 1^-$ if $\ln L = \pi/4$) yields $|\psi'(0)| \le \frac{4e}{\pi}\ln L$, proving the second branch of (4). $\square$

### Theorem 2 (Worst-Case Pauli 1-Norm Lower Bound for Frustrated Scalar Spectral Filters)

Let $E_0 \in (-1, 1)$, $\Delta \in (0, 2]$, and $0 < \gamma < \frac{1 - |E_0|}{4}$. Let $f : [-1, 1] \to [-1, 1]$ be **any** function (polynomial of arbitrary degree, or arbitrary real-valued function) satisfying
$$f(x) \ge c_{\mathrm{YES}} \;\; (\forall x \in [E_0 + \gamma, 1]), \qquad f(x) \le c_{\mathrm{NO}} \;\; (\forall x \in [-1, E_0 - \gamma]), \qquad c_{\mathrm{YES}} - c_{\mathrm{NO}} = \Delta.$$
Consider the $M$-qubit $1$-local classical Hamiltonian
$$H_M := \frac{1}{M} \sum_{j=1}^M Z_j \qquad \big(-I \preceq H_M \preceq I,\;\; \|H_M\|_{\mathcal{P},1} = 1\big).$$
Define the threshold parameter $y_0 := \frac{(1 - E_0^2)\Delta}{16\gamma} > 0$. Then for every integer $M \ge \left\lceil \frac{2\ln(8/\Delta)}{\gamma^2} \right\rceil$,
$$\|f(H_M)\|_{\mathcal{P},1} \;\ge\; \Psi(y_0) := \begin{cases} y_0, & 0 < y_0 \le e^{\pi/4}, \\[4pt] \max\!\left(e^{\pi/4},\; \exp\!\left(\dfrac{\pi}{4 e}\,y_0\right)\right), & y_0 > e^{\pi/4}, \end{cases} \tag{5}$$
where $\frac{\pi}{4e}\,y_0 = \frac{\pi}{64 e}\cdot\frac{(1 - E_0^2)\Delta}{\gamma}$. Moreover, for any fixed $\kappa \in (0, 1/2)$ and $M \ge \lceil \frac{2\ln(4/(\kappa\Delta))}{\kappa^2 \gamma^2} \rceil$, setting $y_\kappa := \frac{1-\kappa}{2(1+\kappa)}\cdot\frac{(1 - (|E_0| + (1+\kappa)\gamma)^2)\Delta}{\gamma}$ sharpens (5) to
$$\|f(H_M)\|_{\mathcal{P},1} \;\ge\; \Psi(y_\kappa), \tag{6}$$
whose exponential branch $\exp(\frac{\pi}{4e}\,y_\kappa)$ approaches $\exp\!\big((\frac{\pi}{8e} - o_\kappa(1))\frac{(1 - (|E_0|+\gamma)^2)\Delta}{\gamma}\big)$ as $\kappa \to 0^+$ whenever $y_\kappa > e^{\pi/4}$ (and simplifies to $(\frac{\pi}{8e} - o(1))\frac{(1 - E_0^2)\Delta}{\gamma}$ in the further regime $\gamma \ll 1 - |E_0|$).

#### Proof

Since $H_M$ is diagonal in the computational basis, $f(H_M)$ has a pure-$Z$ Pauli expansion
$$f(H_M) = \sum_{S \subseteq [M]} \alpha_S Z(S), \qquad L := \|f(H_M)\|_{\mathcal{P},1} = \sum_{S \subseteq [M]} |\alpha_S| \ge 0.$$
Define the polynomial $\phi(z) := \sum_{k=0}^M A_k z^k$, where $A_k := \sum_{|S| = k} \alpha_S$.

1. **Unit-disk bound:** For every $z \in \overline{\mathbb{D}}$, $|\phi(z)| \le \sum_{k=0}^M |A_k|\,|z|^k \le \sum_{S \subseteq [M]} |\alpha_S| = L$.
2. **Real-interval bound:** For every $\theta \in [-1, 1]$, $\rho(\theta) := \big(\frac{I + \theta Z}{2}\big)^{\otimes M}$ is a valid $M$-qubit product density matrix with $\mathrm{Tr}(Z(S)\rho(\theta)) = \theta^{|S|}$, so $\phi(\theta) = \mathrm{Tr}(f(H_M)\rho(\theta)) = \mathbb{E}_{z \sim \mu_\theta}[f(\frac{1}{M}\sum_{j=1}^M z_j)] \in [-1, 1]$.
3. **Derivative lower bound via Hoeffding concentration:** Let $\kappa \in (0, 1]$ and $\kappa' \in (0, 1)$ (setting $\kappa = 1, \kappa' = 1/2$ yields (5); setting $\kappa' = \kappa \in (0, 1/2)$ yields (6)) and define $\theta_\pm := E_0 \pm (1 + \kappa)\gamma \in (-1, 1)$. For $M \ge \lceil \frac{2\ln(4/(\kappa'\Delta))}{\kappa^2 \gamma^2} \rceil$, Hoeffding's inequality gives
   $$\Pr_{z \sim \mu_{\theta_+}}\!\left[\frac{1}{M}\sum_{j=1}^M z_j < E_0 + \gamma\right] \le e^{-M \kappa^2 \gamma^2 / 2} \le \frac{\kappa' \Delta}{4},$$
   whence $\phi(\theta_+) \ge c_{\mathrm{YES}} - \frac{\kappa'\Delta}{2}$, and symmetrically $\phi(\theta_-) \le c_{\mathrm{NO}} + \frac{\kappa'\Delta}{2}$. Thus $\phi(\theta_+) - \phi(\theta_-) \ge (1 - \kappa')\Delta$. By the Mean Value Theorem, there exists $x_0 \in (\theta_-, \theta_+)$ with $|\phi'(x_0)| \ge \frac{(1 - \kappa')\Delta}{2(1 + \kappa)\gamma}$.
4. **Inverting Lemma 2.1 for all $L \ge 0$:** Let $y := (1 - x_0^2)|\phi'(x_0)|$. By Lemma 2.1, $y \le \Phi(L)$.
   - If $y \le e^{\pi/4}$: either $L < e^{\pi/4}$, in which case $y \le \Phi(L) = L$, or $L \ge e^{\pi/4} \ge y$; in both cases $L \ge y$.
   - If $y > e^{\pi/4}$: we cannot have $L < e^{\pi/4}$ (since then $y \le \Phi(L) = L < e^{\pi/4}$), so $L \ge e^{\pi/4}$ and $y \le \Phi(L) = \frac{4e}{\pi}\ln L \implies L \ge \exp(\frac{\pi}{4e}y)$; hence $L \ge \max(e^{\pi/4}, \exp(\frac{\pi}{4e}y))$.
   Thus $L \ge \Psi(y)$ unconditionally for all $L \ge 0$ (including $L < 1$). Since $\Psi$ is nondecreasing:
   - For $\kappa = 1, \kappa' = 1/2$: $|x_0| \le |E_0| + 2\gamma < |E_0| + \frac{1-|E_0|}{2} \implies 1 - x_0^2 > \frac{1 - E_0^2}{2}$, giving $y \ge \frac{1-E_0^2}{2}\cdot\frac{\Delta}{8\gamma} = y_0$ and hence (5).
   - For $\kappa' = \kappa \in (0, 1/2)$: $|x_0| < |E_0| + (1+\kappa)\gamma$ gives $y \ge y_\kappa$ and hence (6). $\square$

*(Check on a sub-unit-norm example: for $E_0 = 0.9$, $\gamma = 0.01$, and $f(x) = x^5/3$, we have $\Delta = (0.91^5 - 0.89^5)/3 \approx 0.0218754$ and $\|f(H_M)\|_{\mathcal{P},1} = 1/3 < 1$ at $M = 120{,}000$; here $y_0 \approx 0.025977 \le e^{\pi/4}$, so the repaired linear branch of (5) yields the valid bound $\|f(H_M)\|_{\mathcal{P},1} \ge 0.025977 < 1/3$.)*

*(Comparison with Ada–Fawzi–Kulkarni, arXiv:1704.03176v1, Theorem 3.4.)* For fixed constant output gap $\Delta = \Omega(1)$, the same asymptotic exponential order $\|f(H_M)\|_{\mathcal{P},1} = \exp(\Omega((1 - |E_0|)/\gamma))$ can also be obtained by reducing to approximate majority and invoking Theorem 3.4 of Ada, Fawzi, and Kulkarni (*On the Spectral Properties of Symmetric Functions*, arXiv:1704.03176v1, which proves $\log\|\hat{h}\|_{1, 1/5} \ge \Omega(r(h)) - \frac{1}{2}\log m$ for symmetric Boolean functions $h : \{0,1\}^m \to \{0,1\}$): explicitly, repeating $m = \Theta((1 - |E_0|)/\gamma)$ independent spins in blocks of size $b = \lceil \gamma M \rceil + 1$ (so flipping one block shifts the average spin by $2b/M > 2\gamma$) and fixing the remaining $M - mb$ spins to center the magnetization at $E_0$ restricts $f(H_M)$ to an approximate-majority symmetric function on $m$ bits without increasing the Pauli/Fourier 1-norm, yielding $\exp(\Omega(m)) = \exp(\Omega((1 - |E_0|)/\gamma))$. Our incremental quantitative advances in Theorem 2 are: (i) explicit non-asymptotic constants ($\frac{\pi}{64e}$ in (5) and $\frac{\pi}{8e} - o_\kappa(1)$ in (6)) with no hidden $O(\cdot)$ or $-\frac{1}{2}\log m$ loss, proved via a short self-contained complex-analytic argument without communication-complexity machinery; (ii) validity for **all** output gaps $\Delta \in (0, 2]$ (including sub-constant $\Delta$ and sub-unit Pauli 1-norms $L < 1$ via the piecewise linear branch $\Psi(y_0) = y_0$); and (iii) the tailored pincer combination with Theorem 1 for Natarajan–Nirkhe Open Problem 3.

### Proposition 2.2 (Matching Upper Bound, Frustration-Free Endpoint, and Proved Pincer Regimes)

1. **Banach-algebra upper bound:** For any polynomial $f(x) = \sum_{j=0}^d c_j x^j$ and any Hermitian $H$, submultiplicativity gives $\|f(H)\|_{\mathcal{P},1} \le \sum_{j=0}^d |c_j|\,\|H\|_{\mathcal{P},1}^j$. In particular, for the degree-$d$ Chebyshev polynomial $T_d(x)$, all monomial coefficients alternate in sign so $\sum_{j=0}^d |c_j| = |T_d(i)| = \frac{1}{2}((1+\sqrt{2})^d + (1-\sqrt{2})^d) \le (1 + \sqrt{2})^d$. Since an approximate sign/step filter around $E_0 = 0$ of width $\gamma$ and uniform error $\epsilon$ has Chebyshev degree $d = \Theta(\frac{1}{\gamma}\ln\frac{1}{\epsilon})$, its Pauli 1-norm on any $\|H\|_{\mathcal{P},1} \le 1$ Hamiltonian is at most $\exp(O(\frac{1}{\gamma}\ln\frac{1}{\epsilon}))$ — matching Theorem 2's $\exp(\Omega(\Delta/\gamma))$ lower bound in the exponent up to a constant factor in the proved interior frustrated regime ($1 - |E_0| = \Omega(1)$, constant $\epsilon, \Delta$).
2. **Behavior near the boundary and separate treatment of the frustration-free endpoint $E_0 = 1 - \gamma$:** Inside Theorem 2's hypothesis $0 < \gamma < (1 - |E_0|)/4$, as $|E_0|$ approaches $1$ at scale $1 - |E_0| = c\gamma$ (for any constant $c > 4$, e.g., $E_0 = 1 - 5\gamma$), the exponent parameter $y_0 = \frac{(1 - E_0^2)\Delta}{16\gamma} = \frac{(2c - c^2\gamma)\Delta}{16} = O(\Delta)$ reduces to $O(1)$. **Separately** from Theorem 2 (since the frustration-free endpoint $E_0 = 1 - \gamma$ has $1 - |E_0| = \gamma$, outside the hypothesis $\gamma < (1-|E_0|)/4$), direct calculation shows that $f(H_M) = 2(\frac{I + H_M}{2})^k - I$ achieves gap $\Delta = \Omega(1)$ at $k = \Theta(1/\gamma)$ with $\|f(H_M)\|_{\mathcal{P},1} \le 3 = O(1)$ (and our exact Krawtchouk LP on $H_M$ yields $1.5$ at $E_0 = 1 - \gamma$), confirming that the exponential blowup is genuinely specific to frustrated gaps away from the endpoint.
3. **Pincer No-Go Corollary (on the Proved Frustrated and Near-Saturation Regimes):** Combining Theorems 1 and 2 rules out both proved regimes:
   - **Proved frustrated interior regime ($0 < \gamma < (1 - |E_0|)/4$ with $1 - |E_0| = \Omega(1)$):** Every scalar spectral filter $f(H)$ amplifying an inverse-polynomial gap $\gamma = 1/\mathrm{poly}(n)$ to constant gap $\Delta = \Omega(1)$ suffers worst-case exponential Pauli 1-norm blowup $\exp(\Omega(1/\gamma)) = \exp(\mathrm{poly}(n))$, realized already on $1$-local classical $\|H_M\|_{\mathcal{P},1} = 1$ Hamiltonians.
   - **Proved near-saturation regime:** Preserving $O(1)$ Pauli 1-norm under $k$-fold tensor amplification ($k = \Theta(1/\gamma)$) requires $\rho = (\|M\|_{\mathcal{P},1} - 1)/\gamma = O(1)$ (by the exact formula $\exp(k\ln(1+\rho\gamma))$ of Corollary 1.2); Theorem 1 collapses the problem to $\mathsf{NP}$ throughout the subcritical range $\rho < \sqrt{2} - 1 - \sqrt{2}\varepsilon/\gamma$, leaving open the constant-excess window $\rho \in [\sqrt{2}-1, O(1)]$ as well as non-scalar or instance-specific amplification schemes.

---

## 5. Anticommutation-Graph and Degree-2 ncSoS Bounds for General $\|H\|_{\mathcal{P},1} = 1$ Hamiltonians (Advancing Natarajan–Nirkhe Open Problem 2)

Natarajan–Nirkhe Open Problem 2 (arXiv:2403.13084, Section 5) asks for which classes of nonlocal Hamiltonians with $\|H\|_{\mathcal{P},1} \le 1$ constant-gap ground energy approximation is *not* $\mathsf{QMA}$-hard, specifically suggesting algebraic / noncommutative Sum-of-Squares (ncSoS) techniques. For general sets of Pauli strings with frustration/anticommutation graph $G$, Xu, Schwonnek, and Winter (*Bounding the joint numerical range of Pauli strings by graph parameters*, PRX Quantum **5**, 020318 (2024), arXiv:2308.00753v2, Theorem 26) established the general weighted-graph energy upper bound $(\sum_P \alpha_P \langle P \rangle_\rho)^2 \le \min_w (\sum_P \alpha_P^2 / w_P)\,\vartheta(G, w)$.

Setting $w_P = |\alpha_P|$ in Theorem 26 of arXiv:2308.00753v2 yields the Pauli-1-norm upper bound (8) below. Our distinct advances toward Natarajan–Nirkhe Open Problem 2 are: (i) specializing to $XZ$ Hamiltonians where $G_{\mathrm{anti}}(H)$ is bipartite (hence perfect), replacing the SDP $\vartheta$ with the deterministic $\mathsf{P}$-time König/max-flow maximum-weight independent set $\alpha^*$; (ii) establishing the explicit $\mathsf{NP}$ $\frac{1}{\chi}$-approximation for subgroup-disjoint commuting layers (and $\frac{1}{2}$-approximation for all traceless $XZ$ Hamiltonians); and (iii) constructing an explicit CSS stabilizer state achieving $\lambda_{\max}^{\mathrm{Stab}}(H) \ge \alpha^*$ for ferromagnetic $XZ$ Hamiltonians, yielding the $\mathsf{P}$-computable sandwich $\alpha^* \le \lambda_{\max}^{\mathrm{Stab}}(H) \le \lambda_{\max}(H) \le \sqrt{\alpha^*}$.

Let $H = \sum_{P \in V} \alpha_P P$ be a traceless $n$-qubit Hamiltonian ($V \subseteq \mathcal{P}_n \setminus \{I\}$, $\alpha_P \neq 0$) with weights $w_P := |\alpha_P| > 0$. Define the **Pauli anticommutation graph** $G_{\mathrm{anti}}(H) = (V, E)$ with edge $\{P, Q\} \in E$ iff $PQ = -QP$. Recall that the weighted **Lovász theta number** $\vartheta(G, w)$ of a vertex-weighted graph $(G, w)$ is given by the polynomial-time semidefinite program
$$\vartheta(G, w) = \max \left\{ \sum_{P \in V} w_P (u_0 \cdot u_P)^2 : \|u_0\|_2 = \|u_P\|_2 = 1,\; u_P \cdot u_Q = 0 \;\; \forall \{P, Q\} \in E \right\}, \tag{7}$$
and satisfies the Lovász sandwich $\alpha(G, w) \le \vartheta(G, w) \le \chi_f(\overline{G}, w)$, with equality $\vartheta(G, w) = \alpha(G, w)$ whenever $G$ is a **perfect graph** (where $\alpha(G, w)$ is the maximum weight of an independent set — i.e., a mutually commuting subset of Paulis in $V$).

### Theorem 3 (Anticommutation-Graph & Degree-2 ncSoS Approximation Theorem)

Let $H = \sum_{P \in V} \alpha_P P$ be any traceless $n$-qubit Hamiltonian with weights $w_P = |\alpha_P|$ and anticommutation graph $G_{\mathrm{anti}}(H) = (V, E)$.

1. **(Degree-2 ncSoS / Lovász-$\vartheta$ Upper Bound):**
   $$\lambda_{\max}(H) \;\le\; \sqrt{\|H\|_{\mathcal{P},1}\,\vartheta\big(G_{\mathrm{anti}}(H), w\big)}. \tag{8}$$
   This upper bound is computable in classical polynomial time in $|V|$, and is exact (equality holds) for every equal-weight pairwise anticommuting clique $K_m$ ($\lambda_{\max} = \frac{1}{\sqrt{m}}\|H\|_{\mathcal{P},1}$).
2. **(Exact $\mathsf{P}$-Time Upper Bound for Perfect / $XZ$ Anticommutation Graphs):**
   Whenever $G_{\mathrm{anti}}(H)$ is perfect — in particular, for **every** $XZ$ Hamiltonian $H = H_X + H_Z$ ($V = V_X \sqcup V_Z$ with $V_X \subseteq \{I,X\}^{\otimes n}\setminus\{I\}$ and $V_Z \subseteq \{I,Z\}^{\otimes n}\setminus\{I\}$, for which $G_{\mathrm{anti}}(H)$ is **bipartite**) —
   $$\lambda_{\max}(H) \;\le\; \sqrt{\|H\|_{\mathcal{P},1}\,\alpha\big(G_{\mathrm{anti}}(H), w\big)}, \tag{9}$$
   where $\alpha^* := \alpha(G_{\mathrm{anti}}(H), w)$ is computable in deterministic polynomial time (for bipartite $G_{\mathrm{anti}}$, via König's theorem / max-flow min-cut).
3. **(Subgroup-Disjoint Layer $\mathsf{NP}$ Approximation & Ferromagnetic $XZ$ Sandwich):**
   - For every traceless $XZ$ Hamiltonian $H = H_X + H_Z$,
     $$\lambda_{\max}^{\mathrm{Stab}}(H) \;\ge\; \max\!\big(\lambda_{\max}(H_X),\, \lambda_{\max}(H_Z)\big) \;\ge\; \frac{1}{2}\,\lambda_{\max}(H), \tag{10}$$
     placing any constant-factor $> 2$ gap decision problem in $\mathsf{NP}$. More generally, if $V$ decomposes into $\chi$ commuting layers $V_1, \dots, V_\chi$ whose generated subgroups satisfy $V_{c'} \cap \langle V_c \rangle = \emptyset$ for $c' \neq c$ (e.g., $\chi = 3$ for any pure $X + Y + Z$ Hamiltonian), then $\lambda_{\max}^{\mathrm{Stab}}(H) \ge \frac{1}{\chi}\lambda_{\max}(H)$.
   - For every **ferromagnetic $XZ$ Hamiltonian** ($\alpha_P > 0$ for all $P \in V_X \sqcup V_Z$, normalized to $\|H\|_{\mathcal{P},1} = 1$), every independent set of $G_{\mathrm{anti}}(H)$ is simultaneously $+1$-satisfiable by a CSS stabilizer state, giving the $\mathsf{P}$-computable sandwich
     $$\alpha^* \;\le\; \lambda_{\max}^{\mathrm{Stab}}(H) \;\le\; \lambda_{\max}(H) \;\le\; \sqrt{\alpha^*}. \tag{11}$$
     In particular, deciding $\lambda_{\max}(H) \ge c$ vs. $\lambda_{\max}(H) \le s$ is in $\mathsf{P}$ whenever $s < c^2$, and any $\|H\|_{\mathcal{P},1} = 1$ $XZ$ Hamiltonian with $\alpha^* \le s^2$ is certified to have $\lambda_{\max}(H) \le s$ in $\mathsf{P}$.

#### Proof

**Part 1.** Let $\ket{\psi}$ achieve $\lambda_{\max}(H) = \sum_{P \in V} w_P x_P$ where $x_P = s_P \bra{\psi} P \ket{\psi}$. Define real Hilbert space vectors in $\mathbb{R}^{2^{n+1}}$ (identifying $\mathbb{C}^{2^n} \cong \mathbb{R}^{2^{n+1}}$ with the real inner product $\langle u, v \rangle_{\mathbb{R}} = \mathrm{Re}\,\langle u | v \rangle$):
$$u_0 := \ket{\psi}, \qquad u_P := s_P P \ket{\psi} \quad (P \in V).$$
Then $\|u_0\|_2 = \|u_P\|_2 = 1$, $\langle u_0, u_P \rangle_{\mathbb{R}} = x_P$, and for every edge $\{P, Q\} \in E$ (so $PQ + QP = 0$):
$$\langle u_P, u_Q \rangle_{\mathbb{R}} = s_P s_Q\,\mathrm{Re}\,\bra{\psi} PQ \ket{\psi} = \frac{s_P s_Q}{2}\bra{\psi}(PQ + QP)\ket{\psi} = 0.$$
Thus $\{u_P\}_{P \in V}$ is a valid orthonormal representation of $\overline{G_{\mathrm{anti}}(H)}$ in (7), so
$$\sum_{P \in V} w_P x_P^2 = \sum_{P \in V} w_P \langle u_0, u_P \rangle_{\mathbb{R}}^2 \le \vartheta\big(G_{\mathrm{anti}}(H), w\big).$$
Applying Cauchy–Schwarz yields
$$\lambda_{\max}(H) = \sum_{P \in V} \sqrt{w_P}\,(\sqrt{w_P}\,x_P) \le \sqrt{\sum_{P \in V} w_P}\,\sqrt{\sum_{P \in V} w_P x_P^2} \le \sqrt{\|H\|_{\mathcal{P},1}\,\vartheta\big(G_{\mathrm{anti}}(H), w\big)}.$$
For an equal-weight clique $K_m$ ($w_P = 1/m$, $\|H\|_{\mathcal{P},1} = 1$), $\vartheta(K_m, w) = 1/m$ and $H^2 = \frac{1}{m} I$ (Clifford algebra identity), so $\lambda_{\max}(H) = 1/\sqrt{m} = \sqrt{1 \cdot 1/m}$.

**Part 2.** For any $XZ$ Hamiltonian, every two operators in $V_X$ commute and every two operators in $V_Z$ commute, so $G_{\mathrm{anti}}(H)$ is bipartite (hence perfect). By the Lovász sandwich theorem on perfect graphs, $\vartheta(G_{\mathrm{anti}}(H), w) = \alpha(G_{\mathrm{anti}}(H), w)$. In any bipartite graph, $\alpha(G, w) = \sum_{P \in V} w_P - \tau(G, w)$, where the minimum-weight vertex cover $\tau(G, w)$ is computable in polynomial time via $s$-$t$ min-cut / max-flow.

**Part 3.** For any traceless $XZ$ Hamiltonian $H = H_X + H_Z$, let $\ket{z^*}_Z$ maximize $\bra{z}_Z H_Z \ket{z}_Z$ and $\ket{x^*}_X$ maximize $\bra{x}_X H_X \ket{x}_X$. Since every non-identity $X$-Pauli has zero diagonal entries in the $Z$-basis, $\bra{z^*}_Z H_X \ket{z^*}_Z = 0$, so $\bra{z^*}_Z H \ket{z^*}_Z = \lambda_{\max}(H_Z)$; symmetrically $\bra{x^*}_X H \ket{x^*}_X = \lambda_{\max}(H_X)$. Hence
$$\lambda_{\max}^{\mathrm{Stab}}(H) \ge \max(\lambda_{\max}(H_X), \lambda_{\max}(H_Z)) \ge \frac{1}{2}(\lambda_{\max}(H_X) + \lambda_{\max}(H_Z)) \ge \frac{1}{2}\lambda_{\max}(H_X + H_Z).$$
The general $\chi$-layer claim follows identically by taking the uniform mixture $\rho_c$ over stabilizer eigenstates achieving $\lambda_{\max}(H_c)$ on $\langle V_c \rangle$: every $P \notin \langle V_c \rangle$ satisfies $\mathrm{Tr}(P \rho_c) = 0$, so $\max_{\ket{\phi} \in \mathrm{Stab}_n} \bra{\phi} H \ket{\phi} \ge \mathrm{Tr}(H \rho_c) = \lambda_{\max}(H_c)$.

Finally, for a ferromagnetic $XZ$ Hamiltonian ($\alpha_P > 0$, $\|H\|_{\mathcal{P},1} = 1$), let $I^* = I_X \sqcup I_Z \subseteq V_X \sqcup V_Z$ be a maximum-weight independent set of $G_{\mathrm{anti}}(H)$, with $I_X = \{X(a) : a \in A\}$ and $I_Z = \{Z(b) : b \in B\}$. Mutual commutativity means $a \cdot b = 0 \pmod 2$ for all $a \in A, b \in B$, i.e., $B \subseteq A^\perp$. Consider the pure CSS stabilizer state
$$\ket{\phi_{A}} := \frac{1}{\sqrt{|\mathrm{span}(A)|}} \sum_{u \in \mathrm{span}(A)} \ket{u}_Z \in \mathrm{Stab}_n.$$
For every $a \in A$, $X(a)\ket{\phi_A} = \ket{\phi_A}$; for every $b \in B \subseteq A^\perp$, $Z(b)\ket{\phi_A} = \ket{\phi_A}$; and for every $P \in V_X \sqcup V_Z$, $\bra{\phi_A} P \ket{\phi_A} \in \{0, 1\}$ (specifically $1$ if $P \in \langle I_X \rangle \cup \langle I_Z \rangle$ and $0$ otherwise!). Since all $\alpha_P > 0$,
$$\lambda_{\max}^{\mathrm{Stab}}(H) \ge \bra{\phi_A} H \ket{\phi_A} \ge \sum_{P \in I^*} \alpha_P = \alpha^*,$$
which combined with (9) proves (11). $\square$


---

## 6. Dimension-Independent Uhlmann Barrier to 1-Round Single-Prover Oracularization

We now turn to the second major paradigm toward PC-11168: **teleportation / measurement-extraction combined with classical PCPs of proximity (PCPPs)**, as used in Natarajan–Nirkhe's $\mathsf{AM}$ protocol (arXiv:2403.13084), Metger–Natarajan–Zhang's compiled $\mathsf{QMA}$ arguments (arXiv:2404.19754), Bergamaschi–Metger–Vidick–Zhang's amplified $XZ$ Hamiltonians (arXiv:2510.01333), and Sun–Vidick's interactive qIOP for $\mathsf{QMA}$ (arXiv:2606.09588).

In Sun–Vidick (arXiv:2606.09588), a quantum verifier sends a qLTC-encoded witness to a single prover in $r$ sequential blocks of size $m \ll d_q$, forcing the prover to commit to $W$-basis outcomes before ever holding $\ge M - d_q$ unmeasured qubits; at the end, the prover knows the entire string $x \in \{0,1\}^M$ and supplies a classical PCPP proving $f_j^W(x) = 0$. Similarly, the answer-reduction theorem of $\mathsf{MIP}^* = \mathsf{RE}$ (arXiv:2001.04383) requires an **oracularizable** game in which a single designated "oracle" prover $P_{\mathrm{or}}$ knows the full measurement string $x$ and computes a PCPP.

We prove a **dimension-independent, $N$-independent information-theoretic no-go theorem** showing that single-prover oracularization of both $Z$- and $X$-basis measurements on a logical quantum witness is **fundamentally impossible** in any one-round $k$-prover nonlocal game.

### Theorem 4 (Dimension-Independent Uhlmann / Decoupling Barrier to 1-Round Oracularization)

Let $V : (\mathbb{C}^2)^{\otimes N} \to \mathcal{H}_{\mathrm{or}} \otimes \mathcal{H}_{\mathrm{rest}}$ be **any** isometric encoding of an $N$-qubit logical Hilbert space between a designated oracle prover $P_{\mathrm{or}}$ (with Hilbert space $\mathcal{H}_{\mathrm{or}}$) and the remaining $k - 1$ provers $P_{\mathrm{rest}}$ (with joint Hilbert space $\mathcal{H}_{\mathrm{rest}} = \bigotimes_{j \neq \mathrm{or}} \mathcal{H}_j$, all of arbitrary finite dimensions). For any logical state $\ket{\psi} \in (\mathbb{C}^2)^{\otimes N}$, write $\ket{\Phi_\psi} := V\ket{\psi}$ and $\rho_{\mathrm{rest}}(\psi) := \mathrm{Tr}_{\mathrm{or}}(|\Phi_\psi\rangle\langle\Phi_\psi|)$.

Suppose $P_{\mathrm{or}}$ admits projective measurements $\{P_z^Z\}_{z \in \{0,1\}^N}$ and $\{P_x^X\}_{x \in \{0,1\}^N}$ on $\mathcal{H}_{\mathrm{or}}$ that reproduce the logical $Z$- and $X$-measurement distributions of logical states up to total variation error $\epsilon \in [0, 1/2]$; specifically, suppose that for all distinct $z, z' \in \{0,1\}^N$ and all distinct $x, x' \in \{0,1\}^N$, the pairwise equal superpositions $\ket{\psi_{z,z'}^\pm} := \frac{1}{\sqrt{2}}(\ket{z}_Z \pm \ket{z'}_Z)$ and $\ket{\chi_{x,x'}^\pm} := \frac{1}{\sqrt{2}}(\ket{x}_X \pm \ket{x'}_X)$ satisfy:
$$\sum_{x :\, x \cdot (z \oplus z') = 0} \bra{\Phi_{\psi_{z,z'}^+}} (P_x^X \otimes I_{\mathrm{rest}}) \ket{\Phi_{\psi_{z,z'}^+}} \ge 1 - \epsilon, \qquad \sum_{x :\, x \cdot (z \oplus z') = 1} \bra{\Phi_{\psi_{z,z'}^-}} (P_x^X \otimes I_{\mathrm{rest}}) \ket{\Phi_{\psi_{z,z'}^-}} \ge 1 - \epsilon, \tag{12}$$
and symmetrically with $Z$ and $X$ exchanged:
$$\sum_{z :\, z \cdot (x \oplus x') = 0} \bra{\Phi_{\chi_{x,x'}^+}} (P_z^Z \otimes I_{\mathrm{rest}}) \ket{\Phi_{\chi_{x,x'}^+}} \ge 1 - \epsilon, \qquad \sum_{z :\, z \cdot (x \oplus x') = 1} \bra{\Phi_{\chi_{x,x'}^-}} (P_z^Z \otimes I_{\mathrm{rest}}) \ket{\Phi_{\chi_{x,x'}^-}} \ge 1 - \epsilon. \tag{13}$$
*(Note: (12)–(13) hold automatically whenever $\{P_z^Z\}$ and $\{P_x^X\}$ reproduce the logical $Z$- and $X$-outcome distributions to total variation distance $\le \epsilon$ on all logical states, since $\ket{\psi_{z,z'}^+}$ is supported exclusively on $X$-basis strings with $x\cdot(z\oplus z') = 0$ and $\ket{\psi_{z,z'}^-}$ exclusively on $x\cdot(z\oplus z') = 1$.)*

Then for **every** pair of basis states $\ket{z_0}_Z$ and $\ket{x_0}_X$ ($z_0, x_0 \in \{0,1\}^N$), with **zero dependence on $N$, $k$, or Hilbert space dimensions**:
$$D\big(\rho_{\mathrm{rest}}(z_0),\, \rho_{\mathrm{rest}}(x_0)\big) \;\le\; 4\sqrt{\epsilon}, \tag{14}$$
and there exists a **local unitary $U_{\mathrm{or}} \in \mathrm{U}(\mathcal{H}_{\mathrm{or}})$** acting solely on $P_{\mathrm{or}}$'s Hilbert space such that
$$\big|\bra{\Phi_{x_0}} (U_{\mathrm{or}} \otimes I_{\mathrm{rest}}) \ket{\Phi_{z_0}}\big| \;=\; F\big(\rho_{\mathrm{rest}}(z_0),\, \rho_{\mathrm{rest}}(x_0)\big) \;\ge\; 1 - 4\sqrt{\epsilon}. \tag{15}$$

#### Proof

**Step 1 (Uniform closeness of all $Z$-basis reduced states).** Fix any distinct $z, z' \in \{0,1\}^N$, and define the Hermitian unitary observable on $\mathcal{H}_{\mathrm{or}}$:
$$U_{z \oplus z'}^X := \sum_{x \in \{0,1\}^N} (-1)^{x \cdot (z \oplus z')} P_x^X \qquad \big(\|U_{z \oplus z'}^X\|_{\mathrm{op}} = 1\big).$$
By (12),
$$\bra{\Phi_{\psi_{z,z'}^+}} (U_{z \oplus z'}^X \otimes I_{\mathrm{rest}}) \ket{\Phi_{\psi_{z,z'}^+}} \ge (1 - \epsilon) - \epsilon = 1 - 2\epsilon,$$
$$\bra{\Phi_{\psi_{z,z'}^-}} (U_{z \oplus z'}^X \otimes I_{\mathrm{rest}}) \ket{\Phi_{\psi_{z,z'}^-}} \le -(1 - \epsilon) + \epsilon = -1 + 2\epsilon.$$
Subtracting these two inequalities and using $\ket{\Phi_{\psi_{z,z'}^\pm}} = \frac{1}{\sqrt{2}}(\ket{\Phi_z} \pm \ket{\Phi_{z'}})$ gives the exact identity
$$2\,\mathrm{Re}\,\bra{\Phi_z} (U_{z \oplus z'}^X \otimes I_{\mathrm{rest}}) \ket{\Phi_{z'}} = \bra{\Phi_{\psi_{z,z'}^+}}(U_{z\oplus z'}^X \otimes I)\ket{\Phi_{\psi_{z,z'}^+}} - \bra{\Phi_{\psi_{z,z'}^-}}(U_{z\oplus z'}^X \otimes I)\ket{\Phi_{\psi_{z,z'}^-}} \ge 2 - 4\epsilon,$$
so $\mathrm{Re}\,\bra{\Phi_z}(U_{z \oplus z'}^X \otimes I_{\mathrm{rest}})\ket{\Phi_{z'}} \ge 1 - 2\epsilon$. Because $\ket{\Phi_z}$ and $\ket{\Phi_{z'}}$ are purifications of $\rho_{\mathrm{rest}}(z)$ and $\rho_{\mathrm{rest}}(z')$ and $U_{z \oplus z'}^X$ is unitary on $\mathcal{H}_{\mathrm{or}}$, Uhlmann's theorem yields
$$F\big(\rho_{\mathrm{rest}}(z),\, \rho_{\mathrm{rest}}(z')\big) = \max_{W \in \mathrm{U}(\mathcal{H}_{\mathrm{or}})} \big|\bra{\Phi_z}(W \otimes I_{\mathrm{rest}})\ket{\Phi_{z'}}\big| \ge 1 - 2\epsilon.$$
By the Fuchs–van de Graaf inequality, for **all** $z, z' \in \{0,1\}^N$:
$$D\big(\rho_{\mathrm{rest}}(z),\, \rho_{\mathrm{rest}}(z')\big) \le \sqrt{1 - (1 - 2\epsilon)^2} = \sqrt{4\epsilon - 4\epsilon^2} \le 2\sqrt{\epsilon}.$$

**Step 2 (Symmetric closeness of all $X$-basis reduced states).** Defining $U_{x \oplus x'}^Z := \sum_z (-1)^{z \cdot (x \oplus x')} P_z^Z$ and applying the identical argument to (13) yields, for **all** $x, x' \in \{0,1\}^N$:
$$D\big(\rho_{\mathrm{rest}}(x),\, \rho_{\mathrm{rest}}(x')\big) \le 2\sqrt{\epsilon}.$$

**Step 3 (Exact maximally-mixed bridge — zero $N$-dependence).** Define the complementary channel $\mathcal{N}_{\mathrm{rest}}(\sigma) := \mathrm{Tr}_{\mathrm{or}}(V \sigma V^\dagger)$. Because both the $Z$-basis and $X$-basis are complete orthonormal bases of $(\mathbb{C}^2)^{\otimes N}$, we have the exact identity
$$\frac{1}{2^N}\sum_{z \in \{0,1\}^N} \rho_{\mathrm{rest}}(z) \;=\; \mathcal{N}_{\mathrm{rest}}\!\left(\frac{I}{2^N}\right) \;=\; \frac{1}{2^N}\sum_{x \in \{0,1\}^N} \rho_{\mathrm{rest}}(x) \;=:\; \bar{\rho}_{\mathrm{rest}}.$$
By convexity of the trace distance, for any fixed $z_0, x_0 \in \{0,1\}^N$:
$$D\big(\rho_{\mathrm{rest}}(z_0),\, \bar{\rho}_{\mathrm{rest}}\big) \le \frac{1}{2^N}\sum_{z \in \{0,1\}^N} D\big(\rho_{\mathrm{rest}}(z_0),\, \rho_{\mathrm{rest}}(z)\big) \le 2\sqrt{\epsilon},$$
$$D\big(\rho_{\mathrm{rest}}(x_0),\, \bar{\rho}_{\mathrm{rest}}\big) \le \frac{1}{2^N}\sum_{x \in \{0,1\}^N} D\big(\rho_{\mathrm{rest}}(x_0),\, \rho_{\mathrm{rest}}(x)\big) \le 2\sqrt{\epsilon}.$$
By the triangle inequality, $D(\rho_{\mathrm{rest}}(z_0), \rho_{\mathrm{rest}}(x_0)) \le 4\sqrt{\epsilon}$, proving (14). Finally, by Uhlmann's theorem and the Fuchs–van de Graaf inequality $F \ge 1 - D$, there exists a unitary $U_{\mathrm{or}} \in \mathrm{U}(\mathcal{H}_{\mathrm{or}})$ achieving (15). $\square$

### Corollary 4.1 (Soundness Collapse of 1-Round Oracularized Games for Dual-Basis $XZ$ Hamiltonians)

Suppose a one-round $k$-prover nonlocal game verifies an amplified dual-basis $XZ$ Hamiltonian $H = \frac{1}{2}(H^Z + H^X)$ (as in Ma–Natarajan, arXiv:2509.24390, and BMVZ, arXiv:2510.01333) by encoding the logical witness via $V: (\mathbb{C}^2)^{\otimes N} \to \mathcal{H}_{\mathrm{or}} \otimes \mathcal{H}_{\mathrm{rest}}$ such that on basis query $W \in \{X, Z\}$, $P_{\mathrm{or}}$ learns $W$ and extracts the $W$-basis measurement outcome via $\{P_z^Z\}$ or $\{P_x^X\}$ satisfying (12)–(13) (e.g., to supply a classical PCPP for $f_j^W(x) = 0$), while $P_{\mathrm{rest}}$ performs arbitrary local measurements. On any NO instance of $H$ for which $H^Z$ and $H^X$ are individually satisfiable ($\lambda_{\min}(H^Z) = 0$ at $\ket{z_0}_Z$ and $\lambda_{\min}(H^X) = 0$ at $\ket{x_0}_X$, while $\lambda_{\min}(H) \ge c > 0$):
- Cheating provers prepare $\ket{\Phi_{z_0}} = V\ket{z_0}_Z$, with $P_{\mathrm{rest}}$ playing honestly.
- When queried $W = Z$, $P_{\mathrm{or}}$ plays honestly on $\ket{\Phi_{z_0}}$, winning with probability $p_Z = c_{\mathrm{YES}}^Z$.
- When queried $W = X$, $P_{\mathrm{or}}$ first applies the local unitary $U_{\mathrm{or}}$ from (15) to its own register and then plays honestly. Because $\|(U_{\mathrm{or}} \otimes I_{\mathrm{rest}})|\Phi_{z_0}\rangle\langle\Phi_{z_0}|(U_{\mathrm{or}}^\dagger \otimes I_{\mathrm{rest}}) - |\Phi_{x_0}\rangle\langle\Phi_{x_0}|\|_1 = 2\sqrt{1 - |\bra{\Phi_{x_0}}(U_{\mathrm{or}}\otimes I)\ket{\Phi_{z_0}}|^2} \le 2\sqrt{8\sqrt{\epsilon}}$, the resulting joint distribution over all $k$ provers' answers is within total variation distance $\sqrt{8\sqrt{\epsilon}}$ of the honest execution on $\ket{\Phi_{x_0}}$, so the verifier accepts with probability at least $c_{\mathrm{YES}} - \sqrt{8\sqrt{\epsilon}}$.

*Structural comparison with Sun–Vidick (arXiv:2606.09588) and scope of Corollary 4.1.* Corollary 4.1 applies specifically to one-round game models satisfying three explicit structural assumptions: (i) a single designated oracle prover $P_{\mathrm{or}}$ possesses dual-basis extracting measurements $\{P_z^Z\}, \{P_x^X\}$ obeying (12)–(13) on the logical subspace; (ii) $P_{\mathrm{or}}$ is informed of the basis query $W \in \{X, Z\}$; and (iii) the game exhibits basis-specific acceptance on NO instances where $H^Z$ and $H^X$ are individually satisfiable (so that playing honestly on $\ket{\Phi_{z_0}}$ for $W=Z$ and on $\ket{\Phi_{x_0}}$ for $W=X$ yields acceptance probabilities $c_{\mathrm{YES}}^Z, c_{\mathrm{YES}}^X$ close to completeness). In Sun–Vidick's multi-round qIOP, the verifier holds all $M$ qubits of the qLTC codeword and releases them in $r$ sequential blocks of size $m \ll d_q$, preventing the prover from holding $M - d_q$ unmeasured qubits simultaneously. Corollary 4.1 rules out collapsing this interactive verification into a one-round basis-revealed single-prover oracularized game of the above form, while leaving open non-oracular or basis-blind multi-prover protocols that do not satisfy (i)–(iii).

---

## 7. Entanglement-Assisted SMP Lower Bound for Black-Box Teleportation Answer Compression

If single-prover oracularization fails in one round (Theorem 4), the natural alternative is **distributed (non-oracular) answer compression** directly on top of the question-succinct 2-prover teleportation protocol of Grilo / MNZ24 (arXiv:2404.19754) + BMVZ25 (arXiv:2510.01333).

In BMVZ25's amplified dual-basis $XZ$ Hamiltonian $H^{(t)} = \frac{1}{2}(H^{Z,(t)} + H^{X,(t)})$, each clause $\Pi_f^W = I - \bigotimes_{\ell=1}^t (I - \Pi_{f(\ell)}^W)$ tests a **disjunction of $t = \mathrm{poly}(n)$ local non-linear Boolean constraints** on the $W$-basis measurement outcome $x = a \oplus y$, where Alice holds the uniformly random teleportation pad $a \in \{0,1\}^N$ and Bob holds the masked measurement outcome $y = a \oplus x \in \{0,1\}^N$. BMVZ25 (arXiv:2510.01333, Section 1.2) noted that their protocol yields $O(\log n)$ questions and $\mathrm{poly}(n)$ answers, and conjectured that it does not help achieve succinct answers.

We combine a zero-communication random-pad $\mathsf{IND}_t$ embedding with the entanglement-assisted random-access entropy inequality of Pawłowski, Paterek, Kaszlikowski, Scarani, Winter, and Żukowski (*Information Causality as a Physical Principle*, Nature **461**, 1101–1104 (2009), arXiv:0905.2292v3, Eq. (12) and Supplementary Information III–V) to obtain a **tight $\Omega(t)$ lower bound** on the classical answer length of any 1-round compression protocol that evaluates a single $t$-fold amplified non-linear clause $f(a \oplus y) = \bigvee_{\ell=1}^t (x_{2\ell-1} \wedge x_{2\ell})$ on random teleportation shares $(a, y)$, **even when Alice and Bob share arbitrary quantum entanglement and shared randomness, and even if Bob's message length is unrestricted**. Here the underlying information inequality ($I(U_1\dots U_t : M_A R B) \le H(M_A) \le L$ and $\sum_i I(U_i : \hat{U}_i) \le L$) is directly due to Pawłowski et al. (arXiv:0905.2292v3); our tailored contribution in Theorem 5 is the zero-communication random-pad embedding of $\mathsf{IND}_t$ into $f_t(a \oplus y)$ that preserves exact uniform independence of the teleportation mask $a$ given $x = a \oplus y$ and transfers Eq. (12) of Pawłowski et al. to black-box per-input compression of BMVZ25 teleportation shares.

### Theorem 5 (Entanglement-Assisted SMP Lower Bound for Teleportation Answer Compression)

Consider the $t$-fold amplified 2-local disjunctive clause on $2t$ bits:
$$f_t(x) := \bigvee_{\ell=1}^t \big(x_{2\ell-1} \wedge x_{2\ell}\big) \in \{0, 1\}, \qquad x = a \oplus y \in \{0,1\}^{2t}.$$
Suppose a one-round simultaneous message passing (SMP) protocol with arbitrary shared entangled state $\rho_{AB}$ (and shared randomness $R$ available to Alice, Bob, and the referee) operates as follows:
- Given $(a, R)$ (where $a \in \{0,1\}^{2t}$ is uniformly random given $x$), Alice performs an arbitrary quantum measurement on her half $A$ of $\rho_{AB}$ and sends an **$L$-bit classical message** $M_A \in \{0,1\}^L$ to the referee;
- Given $(y, R)$ (where $y = a \oplus x$), Bob performs an arbitrary quantum measurement on his half $B$ of $\rho_{AB}$ and sends a classical message $M_B$ (of **arbitrary length**) to the referee;
- The referee outputs a bit $\hat{b}(R, M_A, M_B) \in \{0, 1\}$ satisfying $\Pr[\hat{b} = f_t(a \oplus y)] \ge \frac{1}{2} + \delta$ for every $x \in \{0,1\}^{2t}$ (with $\delta > 0$).

Then
$$L \;\ge\; \frac{2}{\ln 2}\,\delta^2\, t. \tag{16}$$

#### Proof

We construct a zero-communication random-pad embedding of the $t$-bit **Indexing** problem $\mathsf{IND}_t(u, i) = u_i$ into $f_t(a \oplus y)$:
- Draw $U = (U_1, \dots, U_t) \sim \{0,1\}^t$ uniformly at random (given to Alice) and $I \sim [t]$ uniformly at random (given to Bob), independent of each other and of the shared state $\rho_{AB}$ and shared random pad $R \sim \{0,1\}^{2t}$.
- Alice sets $a := R \oplus (U_1, 0, U_2, 0, \dots, U_t, 0) \in \{0,1\}^{2t}$.
- Bob sets $y := R \oplus (0, \mathbf{1}_{I=1}, 0, \mathbf{1}_{I=2}, \dots, 0, \mathbf{1}_{I=t}) \in \{0,1\}^{2t}$.

Check the exact distribution of $(a, y)$:
1. Conditioned on $(U, I)$, since $R$ is uniform on $\{0,1\}^{2t}$ and independent of $(U, I)$, $a$ is **exactly uniformly random** on $\{0,1\}^{2t}$.
2. Their XOR is $x = a \oplus y = (U_1, \mathbf{1}_{I=1}, \dots, U_t, \mathbf{1}_{I=t})$, so $f_t(a \oplus y) = \bigvee_{\ell=1}^t (U_\ell \wedge \mathbf{1}_{I=\ell}) = U_I$.

Therefore, running the SMP protocol on $(a, y)$ produces a classical message $M_A \in \{0,1\}^L$ from Alice such that, given $(M_A, R, B, I)$, Bob together with the referee can simulate Bob's measurement and the referee's decision to output $\hat{U}_I$ satisfying $\Pr[\hat{U}_I = U_I] \ge \frac{1}{2} + \delta$.

Now bound the quantum mutual information $I(U : M_A R B)$ of the classical–quantum state $\rho_{U M_A R B}$ (where $U, M_A, R$ are classical and $B$ is quantum), following the Information Causality / entanglement-assisted random-access entropy inequality of Pawłowski et al. (arXiv:0905.2292v3, Eq. (12) and Supplement III–V; we include the short derivation for self-containedness):
1. **No-signaling / independence of $U$ from $(R, B)$:** Because Alice acts solely on system $A$ and never touches $R$ or $B$, the marginal state $\rho_{U R B} = \rho_U \otimes \rho_{R B}$ is a product state, so $I(U : R B) = 0$.
2. **Holevo-type capacity bound for classical messages with unlimited entanglement:** By the chain rule,
   $$I(U : M_A R B) = I(U : R B) + I(U : M_A \mid R B) = S(M_A R B) - S(R B) - \sum_{u} 2^{-t} \big(S(M_A R B \mid U=u) - S(R B \mid U=u)\big).$$
   Because $M_A$ is a **classical** register:
   - By subadditivity of von Neumann entropy, $S(M_A R B) \le H(M_A) + S(R B)$.
   - For every fixed $u$, since $\rho_{M_A R B | u} = \sum_m p(m|u)|m\rangle\langle m| \otimes \rho_{RB|u,m}$ is classical–quantum, the Holevo bound $\chi(\{p(m|u), \rho_{RB|u,m}\}) = S(R B \mid U=u) - \sum_m p(m|u) S(\rho_{RB|u,m}) \le H(M_A \mid U=u)$ rearranges directly to
     $$S(M_A R B \mid U=u) = H(M_A \mid U=u) + \sum_m p(m|u) S(\rho_{RB|u,m}) \ge S(R B \mid U=u).$$
   - Substituting both inequalities yields:
     $$I(U : M_A R B) \le H(M_A) \le L.$$
3. **Superadditivity and Fano / Pinsker lower bound:** Since $U_1, \dots, U_t$ are mutually independent,
   $$L \ge I(U_1 \dots U_t : M_A R B) = \sum_{i=1}^t I(U_i : M_A R B \mid U_{<i}) = \sum_{i=1}^t \big(I(U_i : M_A R B U_{<i}) - I(U_i : U_{<i})\big) \ge \sum_{i=1}^t I(U_i : M_A R B),$$
   where we used $I(U_i : U_{<i}) = 0$ and strong subadditivity ($I(U_i : M_A R B U_{<i}) \ge I(U_i : M_A R B)$).
   For each $i \in [t]$, let $\frac{1}{2} + \delta_i := \Pr[\hat{U}_i = U_i \mid I = i]$, so $\frac{1}{t}\sum_{i=1}^t \delta_i \ge \delta$. By the quantum data-processing inequality, Fano's inequality, and the elementary Pinsker bound $1 - h_2(\frac{1}{2} + \delta_i) \ge \frac{2}{\ln 2}\delta_i^2$ (valid for all $|\delta_i| \le \frac{1}{2}$),
   $$I(U_i : M_A R B) \ge I(U_i : \hat{U}_i) \ge 1 - h_2\!\left(\frac{1}{2} + \delta_i\right) \ge \frac{2}{\ln 2}\delta_i^2.$$
   Summing over $i = 1, \dots, t$ and applying Cauchy–Schwarz gives
   $$L \ge \frac{2}{\ln 2}\sum_{i=1}^t \delta_i^2 \ge \frac{2t}{\ln 2}\left(\frac{1}{t}\sum_{i=1}^t \delta_i\right)^2 \ge \frac{2}{\ln 2}\,\delta^2\, t. \qquad \square$$

*Consequence and scope.* Theorem 5 applies to **black-box, per-input, independently masked** 1-round SMP compression: any 1-round protocol that evaluates a single $t$-fold amplified clause $f_t(a \oplus y)$ with bias $\delta$ on *every* underlying string $x \in \{0,1\}^{2t}$ under an independent uniform mask $a$ requires $L \ge \frac{2}{\ln 2}\delta^2 t = \Omega(t)$ bits from Alice. For $t = \mathrm{poly}(n)$ (as in BMVZ25's amplified $XZ$ Hamiltonians), this rules out obtaining succinct answers by black-box share-level compression of the classical teleportation post-processing layer. It does not rule out non-black-box protocols whose correctness relies on global witness structure, correlated masks across clauses, or multi-prover encodings that do not require per-input evaluation of $f_t(a \oplus y)$ for arbitrary $x \in \{0,1\}^{2t}$.

---

## 8. Exact Minimum Code Size $k = 3$ for Weakly Self-Dual CSS Templates and $k = 2$ Obstructions (Advancing Natarajan–Nirkhe Open Problem 4)

Natarajan–Nirkhe Open Problem 4 (arXiv:2403.13084, Section 5) asks whether, assuming a favorable Hamiltonian complexity conjecture (such as the Hamiltonian qPCP conjecture for $k$-local $XZ$ Hamiltonians, or equivalently a constant-gap bounded-Pauli-1-norm $Y$-free $\mathsf{QMA}$-hard Hamiltonian), one can reduce the 7-prover Steane-code template of Natarajan–Vidick (arXiv:1801.03821) to $2$ provers.

We establish the **exact minimum prover count** of the weakly self-dual CSS-code algebraic template, reducing $k = 7$ down to **$k = 3$** even in characteristic $2$, while proving exact algebraic and information-theoretic obstructions at $k = 2$.

**Attribution of the $[[3, 1, 2]]_{\mathbb{F}_{4^s}}$ code family and identification of our code-template advances:** The entire $q = 4^s$ ($s \ge 1$) family of pure distance-$2$ length-$3$ CSS stabilizer codes in Theorem 6(1) is due to **Ketkar, Klappenecker, Kumar, and Sarvepalli** (*Nonbinary Stabilizer Codes over Finite Fields*, IEEE Trans. Inform. Theory **52**(11), 4892–4914 (2006), `arXiv:quant-ph/0508070v2`, **Theorem 40 and Corollary 21**): for prime length $n = 3 \equiv 3 \pmod 4$ and any $q = 4^s$ (which satisfies $4^s \equiv 1 \pmod 3$, a quadratic residue modulo $3$), their length-$3$ quadratic-residue CSS construction produces a pure $[[3, 1, 2]]_{\mathbb{F}_{4^s}}$ code whose check space $C_3$ is generated by $(\omega, \omega^2, 1) = \omega(1, \omega, \omega^2)$ and whose distance satisfies $d^2 - d + 1 \ge 3$ ($d = 2$). (The base $s = 1$ instance $[[3, 1, 2]]_{\mathbb{F}_4}$ with self-dual $\mathbb{F}_2$-basis $\{\omega, \omega^2\}$ was also presented by Koh et al., `arXiv:2601.20927v1`, Eq. (48).) Rather than claiming a new quantum code construction, our contribution in Theorem 6 is: (i) **deploying and verifying this known Ketkar et al. family inside the Natarajan–Vidick weakly self-dual CSS template** (`arXiv:1801.03821`, Sections 5–6)—explicitly verifying full single-coordinate stabilizer support $v^{(t)}_t = 1$ for all $t \in \{1, 2, 3\}$, canonical symmetric logical operators $\bar{x} = \bar{z} = (1, 1, 1) \in C_3^\perp \setminus C_3$ with $\bar{x}\cdot\bar{z} = 1$, exact single-prover secrecy $\rho_t = I_q / q$ from purity of distance $2$, and pairing with Seroussi–Lempel self-dual $\mathbb{F}_2$-bases of $\mathbb{F}_{4^s}$ for Pauli-1-norm-preserving isospectral embedding of qubit $Y$-free Hamiltonians via Lemma 6.9 of `arXiv:1801.03821`; and (ii) **pairing this with the matching $k = 2$ algebraic impossibility** (Theorem 6(2), establishing $k = 3$ as the exact minimum prover count of the weakly self-dual CSS template) and a **tailored application of Pawłowski et al.'s entanglement-assisted random-access entropy inequality** (`arXiv:0905.2292v3`, Eq. (12) and Supplement III–V) to blind 2-prover teleportation parity queries (Theorem 6(3)).

### Theorem 6 (Exact Prover-Count Frontier: Natarajan–Vidick Template Verification of Ketkar et al.'s $[[3, 1, 2]]_{\mathbb{F}_{4^s}}$ Family and $k = 2$ Obstructions)

1. **(Minimum $k = 3$ Weakly Self-Dual CSS Code Family in Characteristic $2$, via Ketkar et al., `arXiv:quant-ph/0508070v2`, Theorem 40 & Corollary 21):** For every integer $s \ge 1$, let $q = 4^s = 2^{2s}$ and let $\omega \in \mathbb{F}_4 \subset \mathbb{F}_q$ be a primitive cube root of unity ($\omega^2 + \omega + 1 = 0$). Consider the $[3, 1]$ quadratic-residue check code $C_3 \subset \mathbb{F}_q^3$ of Ketkar et al. (`arXiv:quant-ph/0508070v2`, Theorem 40 & Corollary 21), generated by $(\omega, \omega^2, 1)^T = \omega G$ where
   $$G = \begin{pmatrix} 1 \\ \omega \\ \omega^2 \end{pmatrix} \in \mathbb{F}_q^{3 \times 1}.$$
   Then $C_3$ satisfies all algebraic and quantum CSS-code properties required by the weakly self-dual CSS template of Natarajan–Vidick (arXiv:1801.03821, Sections 5–6):
   - **Weak self-duality:** $G^T G = 1^2 + \omega^2 + (\omega^2)^2 = 1 + \omega^2 + \omega = 0$ in $\mathbb{F}_q$.
   - **Full stabilizer support:** Every coordinate $t \in \{1, 2, 3\}$ has a stabilizer codeword $v^{(t)} := G_t^{-1} G \in C_3$ with $v^{(t)}_t = 1$.
   - **Logical qudit & isospectral qubit embedding:** By Ketkar et al. (Corollary 21 & Theorem 40), $C_3$ defines a pure $[[3, 1, 2]]_{\mathbb{F}_q}$ weakly self-dual CSS code $\mathcal{C}_3 \subset (\mathbb{C}^q)^{\otimes 3}$ encoding $k - 2k' = 1$ logical qudit; explicitly, $\bar{x} = \bar{z} = (1, 1, 1) \in C_3^\perp \setminus C_3$ satisfy $\bar{x} \cdot \bar{z} = 1 + 1 + 1 = 1 \neq 0$ in $\mathbb{F}_q$. Pairing this code with a self-dual basis $\{b_1, \dots, b_{2s}\}$ of $\mathbb{F}_{2^{2s}}$ over $\mathbb{F}_2$ (explicitly $\{\omega, \omega^2\}$ for $s = 1$, and Seroussi–Lempel 1980 for all $s \ge 1$) embeds every $n$-qubit $Y$-free Hamiltonian isospectrally (up to multiplicity) into an $n$-qudit $Y$-free Hamiltonian over $\mathbb{F}_{4^s}$ with identical Pauli 1-norm via Lemma 6.9 of arXiv:1801.03821.
   - **Exact single-prover secrecy (pure distance $2$):** For every code state $\ket{\Psi} \in \mathcal{C}_3$, the reduced density matrix on any single prover is $\frac{1}{q} I_q$.

   *(Remark on full 3-prover game compilation: We restrict Theorem 6(1) to the proved code properties above and do **not** claim an unconditional 3-prover games-PCP soundness theorem with linear gap $\Omega(\mathrm{pgap}(H)/\|H\|_{\mathcal{P},1})$. In arXiv:1801.03821, Theorem 5.6's codeword-test robustness $\delta_C(\varepsilon) = \max(\mathrm{poly}(p)\cdot\mathrm{poly}(\varepsilon), \mathrm{poly}(q^{-1}))$ and Theorem 6.10's energy-test soundness $\eta' = \frac{2\varepsilon}{\xi} + \mathrm{poly}(\frac{\varepsilon}{1-\xi}, \delta_C(\frac{\varepsilon}{1-\xi}))$ depend polynomially rather than linearly on the test error, and the underlying quantum low-degree test of arXiv:1801.03821 requires replacement with a corrected test such as arXiv:2001.04383. Completing a full 3-prover games-PCP compiler with an explicit polynomial gap dependence $\mathrm{poly}(\mathrm{pgap}(H)/\|H\|_{\mathcal{P},1})$ therefore remains to be carried out by re-establishing Theorems 5.6 and 6.10 with a corrected low-degree test.)*

2. **(Exact Algebraic Impossibility of $k = 2$ CSS Codes):** No $[2, k']$ weakly self-dual linear code over *any* finite field $\mathbb{F}_q$ with nontrivial stabilizer ($k' \ge 1$) can encode a logical qudit, since $k - 2k' = 2 - 2k' \le 0$. (For $k = 2, k' = 1$, the unique code is the $[[2, 0, 2]]_{\mathbb{F}_q}$ EPR state.) Thus **$k = 3$ is the exact, unimprovable minimum prover count** for any weakly self-dual CSS-code template.

3. **(Information-Theoretic Blindness Barrier for 2-Prover Teleportation with Side Information):** Let $u_1, \dots, u_r \in \mathbb{F}_2^n$ be $r$ linearly independent parity vectors, and let $a \sim \mathrm{Unif}(\mathbb{F}_2^n)$ be a uniformly random teleportation pad independent of arbitrary shared randomness $R$ and shared entangled state $\rho_{AB}$ between Alice (holding $A$) and a decoder/Bob (holding $B$). Suppose Alice is completely blind to the queried parity $u_j$ and produces an $L$-bit classical message $M_A \in \{0, 1\}^L$ by measuring $(a, R, A)$. For each $j \in [r]$, let the decoder output a prediction $\hat{p}_j \in \{0, 1\}$ for the parity $b_j := u_j \cdot a$ by applying an arbitrary quantum measurement to $(M_A, R, B)$ (equivalently, including any auxiliary masked outcome $y_j = x_j \oplus b_j$ where $x_j$ is an independent uniform unknown bit, so $(y_j, R, B)$ carries zero prior information about $b_j$), achieving per-parity bias $\delta_j := \Pr[\hat{p}_j = b_j] - \frac{1}{2}$ with arithmetic mean $\bar{\delta}_{\mathrm{ind}} := \frac{1}{r}\sum_{j=1}^r \delta_j \ge 0$. Then
   $$L \;\ge\; H(M_A) \;\ge\; I(b_1, \dots, b_r : M_A R B) \;\ge\; \sum_{j=1}^r I(b_j : M_A R B) \;\ge\; \frac{2}{\ln 2}\sum_{j=1}^r \delta_j^2 \;\ge\; \frac{2r}{\ln 2}\,\bar{\delta}_{\mathrm{ind}}^2. \tag{17}$$
   *(Note that an average-bias guarantee $\bar{\delta} = \sum_u \mu(u)\delta_u$ under an arbitrary query distribution $\mu$ with only a lower bound $\mu(u_j) = \Omega(1/r)$ does **not** suffice: sampling $e_1$ with probability $\frac{1}{2}$ and each of $e_2, \dots, e_r$ with probability $\frac{1}{2(r-1)}$ lets Alice send $M_A = a_1$ ($L = 1$ bit) and guess $0$ on $e_2, \dots, e_r$ for $\bar{\delta} = \frac{1}{4}$, whereas $\bar{\delta}_{\mathrm{ind}} = \frac{1}{2r}$ gives the valid bound $1 \ge \frac{1}{2r\ln 2}$. If $\mu$ is supported on $\{u_1,\dots,u_r\}$ with an **upper** bound $\max_j \mu(u_j) \le C/r$, then $\bar{\delta}_{\mathrm{ind}} \ge \bar{\delta}/C$ and (17) yields $L \ge \frac{2r}{C^2 \ln 2}\bar{\delta}^2$.)*

#### Proof

**Part 1.** Over $\mathbb{F}_4 = \{0, 1, \omega, \omega^2\}$ with $\omega^2 + \omega + 1 = 0$, $G = (1, \omega, \omega^2)^T$ has $G^T G = 1 + \omega^2 + \omega = 0$ and all three entries nonzero, so $v^{(t)} = G_t^{-1} G \in C_3$ satisfies $v^{(t)}_t = 1$ for $t = 1, 2, 3$. Since $\mathbb{F}_4 \subseteq \mathbb{F}_{4^s}$ for every $s \ge 1$, the same vector $G$ generates a $[3, 1]$ weakly self-dual code over $\mathbb{F}_{4^s}$ of logical dimension $k - 2k' = 3 - 2(1) = 1$. Check $\bar{u} = (1, 1, 1)$: $G^T \bar{u} = 1 + \omega + \omega^2 = 0$, so $\bar{u} \in C_3^\perp$; $\bar{u}$ is not a scalar multiple of $G$, so $\bar{u} \notin C_3$; and $\bar{u} \cdot \bar{u} = 1 + 1 + 1 = 1$ in characteristic $2$. Hence $\bar{z} = \bar{x} = (1, 1, 1)$ satisfy $\bar{z} \cdot \bar{x} = 1$, generating canonical Heisenberg–Weyl logical operators $\tau_X(c \bar{x}), \tau_Z(d \bar{z})$ on $\mathcal{C}_3$. For any single coordinate $t \in \{1, 2, 3\}$, the stabilizers $\tau_X(c v^{(t)})$ and $\tau_Z(d v^{(t)})$ act on coordinate $t$ as $\tau_X(c)$ and $\tau_Z(d)$ respectively; since they commute with the projector onto $\mathcal{C}_3$ and any single-qudit Pauli $\tau_X(c)\tau_Z(d) \neq I$ anticommutes with some stabilizer on coordinate $t$, every non-identity single-qudit Pauli has trace zero on every code state $\ket{\Psi} \in \mathcal{C}_3$, proving $\rho_t = \frac{1}{q} I_q$. Finally, by Seroussi–Lempel (1980), $\mathbb{F}_{2^{2s}}$ admits a self-dual basis over $\mathbb{F}_2$ (for $s=1$, $\mathrm{Tr}(\omega^2) = \omega^2 + \omega = 1$, $\mathrm{Tr}(\omega^4) = \mathrm{Tr}(\omega) = 1$, $\mathrm{Tr}(\omega\cdot\omega^2) = \mathrm{Tr}(1) = 0$), so Lemma 6.9 of arXiv:1801.03821 embeds any qubit $Y$-free Hamiltonian into $\mathbb{F}_{4^s}$ without altering its spectrum or Pauli 1-norm.

**Part 2.** Immediate from $k - 2k' \le 0$ for $k = 2, k' \ge 1$.

**Part 3.** Because $u_1, \dots, u_r \in \mathbb{F}_2^n$ are linearly independent and $a \sim \mathrm{Unif}(\mathbb{F}_2^n)$ is independent of $(R, \rho_{AB})$, the linear map $a \mapsto b = (u_1 \cdot a, \dots, u_r \cdot a)$ produces i.i.d. $\mathrm{Bernoulli}(1/2)$ bits $b = (b_1, \dots, b_r)$ independent of $(R, B)$. Applying the entanglement-assisted random-access entropy inequality of Pawłowski et al. (`arXiv:0905.2292v3`, Eq. (12) and Supplement III–V; proved via $I(b : R B) = 0$, subadditivity $S(M_A R B) \le H(M_A) + S(R B)$, and classical-quantum entropy monotonicity $S(M_A R B \mid b) \ge S(R B \mid b)$ as in Theorem 5) directly to the independent parity bits $b_1, \dots, b_r$ yields
$$I(b_1, \dots, b_r : M_A R B) = I(b : M_A \mid R B) \le H(M_A) \le L.$$
By independence of $b_1, \dots, b_r$, strong subadditivity, quantum data processing (since $\hat{p}_j$ is obtained by measuring $(M_A, R, B)$), Fano/Pinsker, and Cauchy–Schwarz,
$$L \ge \sum_{j=1}^r I(b_j : M_A R B) \ge \sum_{j=1}^r I(b_j : \hat{p}_j) \ge \sum_{j=1}^r \big(1 - h_2(\tfrac{1}{2} + \delta_j)\big) \ge \frac{2}{\ln 2}\sum_{j=1}^r \delta_j^2 \ge \frac{2r}{\ln 2}\,\bar{\delta}_{\mathrm{ind}}^2. \qquad \square$$

---

## 9. Synthesis: Open Frontier for PC-11168

Our six theorems delineate the remaining mathematical frontier for PC-11168 on the proved regimes:

1. **In Paradigm I (Pauli-expectation / linear-check games):** Theorems 1 and 2 rule out both worst-case scalar spectral filters amplifying frustrated gaps in the interior regime $0 < \gamma < (1-|E_0|)/4$ (giving explicit non-asymptotic bounds refining the constant-gap exponential order of Ada–Fawzi–Kulkarni, `arXiv:1704.03176v1`, Theorem 3.4) and $k$-fold tensor amplification in the subcritical near-saturation regime $\rho < \sqrt{2}-1-\sqrt{2}\varepsilon/\gamma$, while exact tensor growth $\exp(k\ln(1+\rho\gamma))$ diverges for $\rho = \omega(1)$ (and as $\exp(\Omega(\rho))$ when $\rho\gamma = O(1)$). This leaves open the constant-excess window $\rho \in [\sqrt{2}-1, O(1)]$ permitted by Eq. (7) of arXiv:2403.13084 as well as non-scalar / Hamiltonian-specific amplification schemes. Theorem 3 (building on Xu–Schwonnek–Winter, arXiv:2308.00753v2, Theorem 26) further shows that ferromagnetic $XZ$ Hamiltonians with bounded commuting weight $\alpha^*$ admit a $\mathsf{P}$-computable sandwich $\alpha^* \le \lambda_{\max}^{\mathrm{Stab}} \le \lambda_{\max} \le \sqrt{\alpha^*}$. At the CSS-code level, Theorem 6 verifies that the known pure $[[3, 1, 2]]_{\mathbb{F}_{4^s}}$ quadratic-residue code family of Ketkar et al. (`arXiv:quant-ph/0508070v2`, Theorem 40 & Corollary 21; base $s=1$ also in Koh et al., `arXiv:2601.20927v1`, Eq. (48)) paired with Seroussi–Lempel bases satisfies all Natarajan–Vidick CSS-template properties at the exact minimum prover count $k = 3$, while completing a full 3-prover games-PCP soundness proof with a corrected low-degree test and explicit polynomial gap remains open.
2. **In Paradigm II (Teleportation / measurement-extraction + PCPP):** Theorem 4 rules out 1-round basis-revealed single-prover oracularization (under dual-basis oracle access and basis-specific acceptance), and Theorems 5 and 6(3) (combining our zero-communication random-pad $\mathsf{IND}_t$ embedding and blind parity-query reductions with the entanglement-assisted random-access entropy inequality of Pawłowski et al., `arXiv:0905.2292v3`, Eq. (12) and Supplement III–V) rule out black-box 1-round per-input SMP compression of independently masked teleportation shares for $t$-fold amplified clauses and blind 2-prover parity compression. Resolving PC-11168 along Paradigm II therefore requires a genuinely *non-black-box, multi-prover, quantum-entangled* verification mechanism that avoids both dual-basis single-prover oracularization and independently masked per-input share compression.

---

## References

1. A. Natarajan and C. Nirkhe, *The status of the quantum PCP conjecture (games version)*, arXiv:2403.13084 (2024).
2. T. Bergamaschi, T. Metger, T. Vidick, and T. Zhang, *Derandomised tensor product gap amplification for quantum Hamiltonians*, arXiv:2510.01333 (2025; CCC 2026).
3. B. Sun and T. Vidick, *Probabilistically Checking Quantum Proofs, with Interaction*, arXiv:2606.09588 (2026; CCC 2026).
4. A. Natarajan and T. Vidick, *Low-degree testing for quantum states, and a quantum entangled games PCP for QMA*, FOCS 2018 / arXiv:1801.03821 (2018).
5. T. Metger, A. Natarajan, and T. Zhang, *Succinct arguments for QMA from standard assumptions via compiled nonlocal games*, arXiv:2404.19754 (2024).
6. H. Ma and A. Natarajan, *Two bases suffice for $\mathrm{QMA}_1$-completeness*, arXiv:2509.24390 (2025).
7. Z. Ji, A. Natarajan, T. Vidick, J. Wright, and H. Yuen, *$\mathrm{MIP}^* = \mathrm{RE}$*, arXiv:2001.04383 (2020).
8. A. Natarajan and T. Zhang, *$\mathrm{MIP}^* = \mathrm{RE}$ with constant-sized questions (quantum free games)*, arXiv:2304.14290 (2023).
9. W. Gay and F. G. Jeronimo, *Asymptotically Good Quantum Locally Testable Codes*, arXiv:2609.20780 (2026).
10. M. Bafna, Q. T. Nguyen, and T. Zhang, *Gap Amplification for Local Hamiltonians with Combinatorial Soundness*, arXiv:2610.04952 (2026).
11. Z.-P. Xu, R. Schwonnek, and A. Winter, *Bounding the joint numerical range of Pauli strings by graph parameters*, PRX Quantum **5**, 020318 (2024), arXiv:2308.00753v2.
12. A. Ketkar, A. Klappenecker, S. Kumar, and P. K. Sarvepalli, *Nonbinary Stabilizer Codes over Finite Fields*, IEEE Trans. Inform. Theory **52**(11), 4892–4914 (2006), arXiv:quant-ph/0508070v2.
13. J. M. Koh, A. Gong, A. C. Diaconu, D. B. Tan, A. A. Geim, M. J. Gullans, N. Y. Yao, M. D. Lukin, and S. Majidy, *Entangling logical qubits without physical operations*, arXiv:2601.20927v1 (2026).
14. A. Ada, O. Fawzi, and R. Kulkarni, *On the Spectral Properties of Symmetric Functions*, arXiv:1704.03176v1 (2017).
15. M. Pawłowski, T. Paterek, D. Kaszlikowski, V. Scarani, A. Winter, and M. Żukowski, *Information Causality as a Physical Principle*, Nature **461**, 1101–1104 (2009), arXiv:0905.2292v3.
16. G. Seroussi and A. Lempel, *Factorization of symmetric matrices and trace-orthogonal bases in finite fields*, SIAM J. Comput. 9(4):758–767 (1980).
