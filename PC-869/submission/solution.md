# Sharp Universal, Catalytic, and Robust Entanglement Bounds for Instantaneous Nonlocal Quantum Computation (PC-869)

## Abstract

We establish four rigorous advances on **Physics Commons PC-869** (*Entanglement cost of instantaneous nonlocal quantum computation*, posed by Beigi and König, 2011; restated as open in May, 2026), strictly improving universal and structured upper bounds while refuting a published lower bound and establishing constant-error robust lower bounds:

1. **Exact Pauli Covariance of Pauli-Adapted Port-Based Teleportation & Sharp Universal / $T$-Count Diamond-Norm Bounds (Theorem 1).** We prove that for *every* subset $S \subseteq \mathcal{P}_m$ of the $m$-qubit Pauli group (modulo phase)—not even requiring $S$ to be a subgroup—the Pauli-adapted port-based teleportation channel $\Lambda^S$ is exactly Pauli-covariant and therefore a Pauli channel, satisfying the exact diamond-norm identity
   $$\|\Lambda^S - \mathcal{I}_d\|_\diamond = 2\bigl(1 - F_e(\Lambda^S)\bigr) \le 2\left[1 - \left(1 - \frac{d^2 - |S|}{2N|S|}\right)_+^2\right].$$
   Specializing to $d = 2^{2n}$ and $S = \{I\}$ yields an explicit non-asymptotic universal diamond-norm upper bound for *every* $2n$-qubit bipartite quantum channel $\mathcal{N}$:
   $$E_\varepsilon(\mathcal{N}) \le n + 2n\left\lceil \frac{2^{4n} - 1}{2\bigl(1 - \sqrt{1 - \varepsilon/2}\bigr)} \right\rceil \le n + 2n\left\lceil \frac{2(2^{4n} - 1)}{\varepsilon} \right\rceil,$$
   strictly halving the exponential growth rate in $n$ and improving the $\varepsilon$-scaling over the published Beigi–König (`arXiv:1101.1065`) and May (`arXiv:2605.02840`, Ch. 5) bound $n + 2n \cdot 2^{8n+1}/\varepsilon^2$. Combining exact unitary covariance (`arXiv:1809.10751`) with optimal deterministic PBT (`arXiv:2408.11902`) further improves the $\varepsilon$-scaling to $E_\varepsilon(\mathcal{N}) \le n + O(n \, 2^{4n}/\sqrt{\varepsilon})$, correcting a remark in May (`arXiv:2605.02840`, Ch. 5). Taking $S = G(U)$ (unitary stabilizer subgroup of size $|G(U)| \ge 2^{4n-t}$, e.g. $T$-count $t$) resolves the open question in May (`arXiv:2605.02840`, Ch. 7, Footnote 1), yielding $E_\varepsilon(U) \le n + 2n\lceil 2(2^t - 1)/\varepsilon \rceil$ directly in diamond norm.

2. **Catalytic Heisenberg–Weyl Commutator NLQC for Diagonal, Locally-Diagonalizable, and Multi-Controlled Unitaries (Theorem 2).** We introduce an exact, zero-error, *catalytic* 1-round NLQC primitive driven by scalar commutators $A_x B_y A_x^\dagger B_y^\dagger = e^{i\Theta(x,y)} I_D$ on a maximally entangled state $|\Phi^+_D\rangle$ that is returned untouched after the protocol. Using Heisenberg–Weyl operators on $\mathbb{Z}_q$, every $\mathbb{Z}_q$-phase diagonal unitary $U_{2\pi M/q}|x\rangle_A|y\rangle_B = \omega_q^{M(x,y)}|x\rangle_A|y\rangle_B$ admits an exact catalytic protocol with
   $$E_0(U_{2\pi M/q}) \le \left\lceil \frac{\operatorname{rank}_{\mathbb{Z}_q}(M)}{2} \right\rceil \log_2 q, \qquad M_A = M_B = \left\lceil \frac{\operatorname{rank}_{\mathbb{Z}_q}(M)}{2} \right\rceil \log_2 q.$$
   For all Boolean $\pm 1$ phase unitaries $U_f$ (the exact target family of Moreno-Cuadrado–Palazuelos–Pérez-García, `arXiv:2609.35592`), this yields $E_0(U_f) \le \lceil \operatorname{rank}_{\mathbb{F}_2}(M_f)/2 \rceil \le 2^{n-1}$ *exactly and catalytically*. For *every* $2n$-qubit diagonal unitary $U_\Theta$ with arbitrary real phases $\Theta(x,y) \in [0, 2\pi)$, quantization to $q = \lceil \pi / \arcsin(\varepsilon/2) \rceil$ gives
   $$E_\varepsilon(U_\Theta) \le 2^{n-1}\log_2\left\lceil \frac{\pi}{\arcsin(\varepsilon/2)} \right\rceil$$
   —logarithmic in $1/\varepsilon$ and reducing the $n$-exponent from $2^{8n}$ to $2^{n-1}$. For every $2n$-qubit multi-controlled unitary $C^n V_B$ (with *arbitrary* $V_B \in U(2^n)$), the bound drops to $E_\varepsilon(C^n V_B) \le \log_2\lceil \pi/\arcsin(\varepsilon/2) \rceil$, completely independent of $n$ and $V_B$; for the transcendental target $C_1 = \mathrm{diag}(1,1,1,e^i)$ (`arXiv:2609.40228`), $E_\varepsilon(C_1) \le \log_2\lceil \pi/(2\arcsin(\varepsilon/2)) \rceil$ universally and $\frac{1}{2}\log_2(1/\varepsilon) + O(1)$ along continued-fraction convergents of $1/(2\pi)$.

3. **Exact Refutation of May (2026)'s Controllable-Entanglement Lower Bound & Exact NLQC Cost of $\mathrm{CNOT}^{\otimes n}$ (Theorem 3).** Our catalytic protocol implements $\mathrm{CNOT}^{\otimes 2} \sim_{\mathrm{LU}} CZ^{\otimes 2}$ *exactly* using $1$ EPR pair ($E = M_A = M_B = 1$) and $\mathrm{CNOT}^{\otimes n}$ using $\lceil n/2 \rceil$ EPR pairs. This refutes May (`arXiv:2605.02840`, Lemma `lemma:dimensionlowerbound`, Theorem `thm:mainlowerbound`, and the claim $E_f(\mathrm{CNOT}^{\otimes n}) \ge n$). We pinpoint the exact error in May's proof: Eq. (`eq:SRcontinuity`) claims $E_f(A:BC) \le E_f(A:B) + \log_2 d_C$, which is false due to entanglement locking; on our exact 6-qubit intermediate state $\sigma_{\bar Q A R}$ we prove over $\mathbb{Q}$ that $E_f(\bar Q:A) = E_{\mathrm{sq}}(\bar Q:A) = 0$, $E_f(\bar Q:AR) = E_{\mathrm{sq}}(\bar Q:AR) = 2$, and $\log_2 d_R = 1$. Combined with Hasegawa–May's scrambling bound (`arXiv:2611.23378`), this pins down the exact NLQC cost for all even $n = 2k$:
   $$E_0(\mathrm{CNOT}^{\otimes 2k}) = M_A^{\min}(\mathrm{CNOT}^{\otimes 2k}) = M_B^{\min}(\mathrm{CNOT}^{\otimes 2k}) = k,$$
   establishing an exact amortized cost of $\frac{1}{2}$ ebit per $\mathrm{CNOT}$ gate and an exact $2\times$ separation from 1-round LOCC ($E_0^{\mathrm{LOCC}}(\mathrm{CNOT}^{\otimes 2k}) = 2k$).

4. **Constant-Error Robust Scrambling & Causal-Message Lower Bounds (Theorem 4).** Combining Hasegawa–May (`arXiv:2611.23378`) with Winter's tight Alicki–Fannes–Winter continuity bound (`arXiv:1507.07775`), we derive explicit, dimension-blowup-free lower bounds for every $\varepsilon$-approximate NLQC protocol (pure or mixed resource, unrestricted messages) implementing $U$:
   $$E_\varepsilon(U) \ge E_f(\Psi) \ge \frac{1}{2}J(U) - \varepsilon n - \left(1 + \frac{\varepsilon}{2}\right)h_2\!\left(\frac{\varepsilon}{2+\varepsilon}\right),$$
   $$M_A, M_B \ge \frac{1}{2}S(A_{\mathrm{in}} A_{\mathrm{out}})_{\chi^U} - \frac{\varepsilon}{2}n - \frac{1}{2}\left(1 + \frac{\varepsilon}{2}\right)h_2\!\left(\frac{\varepsilon}{2+\varepsilon}\right).$$

We conclude with an explicit analysis of the spatial-cut and parameter-counting barriers showing why determining the worst-case asymptotic growth of $E_\varepsilon(U)$ over general $2n$-qubit unitaries (super-polynomial vs. sub-exponential) remains open. All algebraic identities, protocol circuits, rational counterexamples, and outward-rounded interval inequalities are independently certified in `verify.py`.

---

## 1. Preliminaries and Model Definition

Let $\mathcal{H}_A \cong (\mathbb{C}^2)^{\otimes n}$ and $\mathcal{H}_B \cong (\mathbb{C}^2)^{\otimes n}$ be $n$-qubit input registers of local dimension $d_A = d_B = 2^n$, with joint input dimension $d = 2^{2n}$.

**Definition 1.1 (Instantaneous Nonlocal Quantum Computation, NLQC).**
An $(E, M_A, M_B)$ NLQC protocol for a target bipartite quantum channel $\mathcal{N}: \mathcal{B}(\mathcal{H}_A \otimes \mathcal{H}_B) \to \mathcal{B}(\mathcal{H}_{A_{\mathrm{out}}} \otimes \mathcal{H}_{B_{\mathrm{out}}})$ consists of:
1. A pre-shared finite-dimensional entangled resource state $\rho_{E_A E_B}$ (pure $|\Psi\rangle_{E_A E_B}$ or mixed) with $\log_2 \dim(\mathcal{H}_{E_A}) \le E$ (equivalently, Schmidt rank $r \le 2^E$ for pure states).
2. Simultaneous local pre-processing CPTP maps $\mathcal{V}_A: A E_A \to K_A M_{A\to B}$ and $\mathcal{V}_B: B E_B \to K_B M_{B\to A}$, where $\log_2 \dim(M_{A\to B}) \le M_A$ and $\log_2 \dim(M_{B\to A}) \le M_B$.
3. One simultaneous round of quantum communication exchanging $M_{A\to B}$ and $M_{B\to A}$.
4. Simultaneous local post-processing CPTP maps $\mathcal{W}_A: K_A M_{B\to A} \to A_{\mathrm{out}}$ and $\mathcal{W}_B: K_B M_{A\to B} \to B_{\mathrm{out}}$.

Let $\Lambda$ denote the resulting channel $AB \to A_{\mathrm{out}} B_{\mathrm{out}}$. The protocol $\varepsilon$-approximates $\mathcal{N}$ if
$$\|\Lambda - \mathcal{N}\|_\diamond := \sup_{\rho_{R A B}} \|(\mathcal{I}_R \otimes (\Lambda - \mathcal{N}))(\rho_{R A B})\|_1 \le \varepsilon.$$
We denote by $E_\varepsilon(\mathcal{N})$ the minimum $E = \log_2 \dim(\mathcal{H}_{E_A})$ over all $\varepsilon$-approximate NLQC protocols (with unrestricted message dimensions $M_A, M_B$), and by $E_0(\mathcal{N})$ the exact zero-error cost ($\varepsilon = 0$). For a unitary $U$, we write $\mathcal{U}(\rho) = U \rho U^\dagger$ and $E_\varepsilon(U) := E_\varepsilon(\mathcal{U})$.

**Notation.** For $d = 2^m$, $\mathcal{P}_m$ denotes the $m$-qubit Pauli group modulo global phases ($|\mathcal{P}_m| = d^2 = 4^m$), with representatives $P^s = P^s{}^\dagger$ ($s \in \{0, \dots, d^2 - 1\}$, $P^0 = I_d$). The maximally entangled state on $\mathbb{C}^D \otimes \mathbb{C}^D$ is $|\Phi^+_D\rangle = \frac{1}{\sqrt{D}} \sum_{k=0}^{D-1} |k\rangle|k\rangle$, and for $s \in \mathcal{P}_m$ we write $|\Psi^s\rangle = (I_d \otimes P^s)|\Phi^+_d\rangle$ and $\Psi^s = |\Psi^s\rangle\langle\Psi^s|$. For a channel $\mathcal{N}: A_{\mathrm{in}} B_{\mathrm{in}} \to A_{\mathrm{out}} B_{\mathrm{out}}$, its Choi state is $\chi^{\mathcal{N}} = (\mathcal{I}_{A_{\mathrm{in}} B_{\mathrm{in}}} \otimes \mathcal{N})(|\Phi^+_{2^n}\rangle\langle\Phi^+_{2^n}|_{A_{\mathrm{in}} A'} \otimes |\Phi^+_{2^n}\rangle\langle\Phi^+_{2^n}|_{B_{\mathrm{in}} B'})$. All logarithms and von Neumann entropies $S(\rho) = -\operatorname{Tr}(\rho \log_2 \rho)$ are base $2$, and $h_2(p) = -p\log_2 p - (1-p)\log_2(1-p)$.

---

## 2. Theorem 1: Exact Pauli Covariance of Pauli-Adapted PBT and Sharp Universal / $T$-Count Diamond-Norm Bounds

Recall the Pauli-adapted port-based teleportation (PBQC) protocol of Eum et al. (2024) and May (`arXiv:2605.02840`, Ch. 7 & App. B). Fix input dimension $d = 2^m$, port number $N \ge 1$, and an arbitrary nonempty subset $S \subseteq \mathcal{P}_m$ of Pauli indices (with $|S| \ge 1$; we do *not* require $S$ to be a subgroup). Alice and Bob share $N$ maximally entangled states $\bigotimes_{i=1}^N |\Phi^+_d\rangle_{A_i B_i}$. Given input register $A_0 \cong \mathbb{C}^d$, define on $A_0 A_1 \cdots A_N$:
$$g^{i, s} := \frac{1}{d^{N-1}} \Psi^s_{A_0 A_i} \otimes I_{\bar A_i}, \qquad G := \sum_{i=1}^N \sum_{s \in S} g^{i, s},$$
$$\Sigma^{i, s} := G^{-1/2} g^{i, s} G^{-1/2}, \qquad \Delta := \frac{1}{N|S|}\left(I - \sum_{i,s} \Sigma^{i,s}\right), \qquad \Pi^{i,s} := \Sigma^{i,s} + \Delta,$$
where $G^{-1/2}$ is the Moore–Penrose inverse square root on $\operatorname{supp}(G)$. Measuring $\{\Pi^{i,s}\}$ on $A_0 A_1 \cdots A_N$, obtaining $(i, s)$, discarding all ports except $B_i$, and applying $P^s$ to $B_i$ implements the CPTP channel
$$\Lambda^S(\rho_{A_0}) = \sum_{i=1}^N \sum_{s \in S} \operatorname{Tr}_{A_0 A}\!\left[\Pi^{i,s}_{A_0 A}\left(\rho_{A_0} \otimes \Psi^s_{A_i B_i} \otimes \pi_{\bar A_i}\right)\right]_{B_i \to A_0},$$
where $\pi_{\bar A_i} = I_{\bar A_i} / d^{N-1}$ and the second line moves $P^s$ onto $|\Phi^+_d\rangle_{A_i B_i}$ to produce $\Psi^s_{A_i B_i}$.

### Theorem 1 (Exact Pauli Covariance and Sharp Diamond-Norm Bounds)

**(a) Exact Pauli Covariance & Diamond-Norm Identity.** For every $d = 2^m$, every $N \ge 1$, and every nonempty subset $S \subseteq \mathcal{P}_m$, the channel $\Lambda^S$ is exactly Pauli-covariant:
$$\Lambda^S(P \rho P^\dagger) = P \, \Lambda^S(\rho) \, P^\dagger \qquad \forall P \in \mathcal{P}_m, \; \forall \rho \in \mathcal{B}(\mathbb{C}^d).$$
Consequently, $\Lambda^S$ is a Pauli channel, its Choi state is diagonal in the Bell basis $\{\Psi^q\}_{q \in \mathcal{P}_m}$, and its diamond-norm distance to the identity equals *exactly* twice its entanglement infidelity:
$$\|\Lambda^S - \mathcal{I}_d\|_\diamond = 2\bigl(1 - F_e(\Lambda^S)\bigr) \le 2\left[1 - \left(1 - \frac{d^2 - |S|}{2N|S|}\right)_+^2\right] \le \frac{2(d^2 - |S|)}{N|S|},$$
where $(x)_+ := \max(x, 0)$.

**(b) Strict Universal Exponential Improvement for Arbitrary Bipartite Channels.** For every $n \ge 1$, every bipartite quantum channel $\mathcal{N}: AB \to A_{\mathrm{out}} B_{\mathrm{out}}$ on $n + n$ input qubits, and every $\varepsilon \in (0, 2)$,
$$E_\varepsilon(\mathcal{N}) \le n + 2n \left\lceil \frac{2^{4n} - 1}{2\bigl(1 - \sqrt{1 - \varepsilon/2}\bigr)} \right\rceil \le n + 2n \left\lceil \frac{2(2^{4n} - 1)}{\varepsilon} \right\rceil.$$

**(c) Resolution of May (2026) Ch. 7 Footnote Open Problem ($T$-Count / Stabilizer-Dimension Diamond-Norm Bound).** For every $2n$-qubit unitary $U$ whose unitary stabilizer subgroup $G(U) := \{P \in \mathcal{P}_{2n} : U P U^\dagger \in \mathcal{P}_{2n}\}$ satisfies $|G(U)| \ge 2^{4n - t}$ (in particular, every $2n$-qubit circuit of $T$-count $t$) and every $\varepsilon \in (0, 2)$,
$$E_\varepsilon(U) \le n + 2n \left\lceil \frac{2^t - 1}{2\bigl(1 - \sqrt{1 - \varepsilon/2}\bigr)} \right\rceil \le n + 2n \left\lceil \frac{2(2^t - 1)}{\varepsilon} \right\rceil.$$

**(d) Optimal Deterministic PBT Corollary.** Combining exact unitary covariance $\varepsilon_\diamond^*(N, d) = 2(1 - F_d^*(N))$ (Christandl et al., `arXiv:1809.10751`, Cor. 3.3) with the optimal deterministic PBT fidelity $1 - F_d^*(N) = O(d^4 / N^2)$ (Yoshida et al., `arXiv:2408.11902`, Cor. 1) at $d = 2^{2n}$ yields, for every $2n$-qubit channel $\mathcal{N}$ and $\varepsilon \in (0, 1)$,
$$E_\varepsilon(\mathcal{N}) \le n + O\!\left(\frac{n \, 2^{4n}}{\sqrt{\varepsilon}}\right).$$

### Proof of Theorem 1

**Proof of (a).** Fix an arbitrary Pauli operator $P \in \mathcal{P}_m$ (Hermitian, $P^2 = I_d$, so $\bar P = P^\T$ is also Hermitian and unitary). Define the unitary $U_P := P_{A_0} \otimes \bar P_{A_1} \otimes \cdots \otimes \bar P_{A_N}$ on $A_0 A_1 \cdots A_N$.

*Step 1: Invariance of every $g^{i,s}$ and $\Pi^{i,s}$.* For any $s \in S$, recall the transpose identity $(M \otimes I)|\Phi^+_d\rangle = (I \otimes M^\T)|\Phi^+_d\rangle$ and the Pauli commutation relation $P^\T P^s = \pm P^s P^\T$ (since $P^\T = \bar P = \pm P$ is a Pauli up to sign). Therefore,
$$(P \otimes \bar P)|\Psi^s\rangle = (P \otimes \bar P)(I \otimes P^s)|\Phi^+_d\rangle = (I \otimes \bar P P^s P^\T)|\Phi^+_d\rangle = (I \otimes \bar P P^s \bar P)|\Phi^+_d\rangle = \pm (I \otimes P^s)|\Phi^+_d\rangle = \pm |\Psi^s\rangle.$$
Because the sign $\pm 1$ cancels in the rank-1 projector $\Psi^s = |\Psi^s\rangle\langle\Psi^s|$, we obtain
$$(P \otimes \bar P)\Psi^s(P \otimes \bar P)^\dagger = \Psi^s \qquad \forall P \in \mathcal{P}_m, \; \forall s \in S.$$
Since $\bar P I \bar P^\dagger = I$ on every other register $A_j$ ($j \neq i$), every $g^{i,s} = \frac{1}{d^{N-1}} \Psi^s_{A_0 A_i} \otimes I_{\bar A_i}$ commutes identically with $U_P$:
$$U_P \, g^{i,s} \, U_P^\dagger = g^{i,s} \qquad \forall i \in [N], \; \forall s \in S.$$
Summing over $(i, s)$ gives $U_P G U_P^\dagger = G$. By spectral functional calculus, $U_P G^{-1/2} U_P^\dagger = G^{-1/2}$, hence $U_P \Sigma^{i,s} U_P^\dagger = \Sigma^{i,s}$, $U_P \Delta U_P^\dagger = \Delta$, and
$$U_P \, \Pi^{i,s} \, U_P^\dagger = \Pi^{i,s} \qquad \forall i \in [N], \; \forall s \in S.$$

*Step 2: Pauli covariance of $\Lambda^S$.* For any $\rho \in \mathcal{B}(\mathbb{C}^d)$, inserting $U_P^\dagger U_P = I$ inside the trace and using cyclicity plus $U_P^\dagger \Pi^{i,s} U_P = \Pi^{i,s}$ and $\bar P \pi \bar P^\dagger = \pi$:
$$\begin{aligned}
\Lambda^S(P \rho P^\dagger)
&= \sum_{i,s} \operatorname{Tr}_{A_0 A}\!\left[\Pi^{i,s}_{A_0 A}\left(P_{A_0}\rho_{A_0}P_{A_0}^\dagger \otimes \Psi^s_{A_i B_i} \otimes \pi_{\bar A_i}\right)\right]_{B_i \to A_0} \\
&= \sum_{i,s} \operatorname{Tr}_{A_0 A}\!\left[\Pi^{i,s}_{A_0 A}\left(\rho_{A_0} \otimes (\bar P_{A_i}^\dagger \otimes I_{B_i})\Psi^s_{A_i B_i}(\bar P_{A_i} \otimes I_{B_i}) \otimes \pi_{\bar A_i}\right)\right]_{B_i \to A_0}.
\end{aligned}$$
Using $(\bar P_{A_i}^\dagger \otimes I_{B_i})|\Psi^s\rangle_{A_i B_i} = (I_{A_i} \otimes P^s P_{B_i})|\Phi^+_d\rangle_{A_i B_i} = \pm (I_{A_i} \otimes P_{B_i})|\Psi^s\rangle_{A_i B_i}$ (since $\bar P^\dagger = P^\T$, $(P^\T \otimes I)|\Phi^+_d\rangle = (I \otimes P)|\Phi^+_d\rangle$, and $P^s P = \pm P P^s$), the $\pm 1$ phase again cancels in the projector:
$$(\bar P_{A_i}^\dagger \otimes I_{B_i})\Psi^s_{A_i B_i}(\bar P_{A_i} \otimes I_{B_i}) = (I_{A_i} \otimes P_{B_i})\Psi^s_{A_i B_i}(I_{A_i} \otimes P_{B_i}^\dagger).$$
Pulling $P_{B_i}$ and $P_{B_i}^\dagger$ outside $\operatorname{Tr}_{A_0 A}$ gives $\Lambda^S(P \rho P^\dagger) = P \, \Lambda^S(\rho) \, P^\dagger$.

*Step 3: Exact diamond-norm identity.* Let $J(\Lambda^S) = (\mathcal{I}_R \otimes \Lambda^S)(\Psi^0_{R A_0})$ be the normalized Choi state of $\Lambda^S$. By Pauli covariance and $(\bar P \otimes P)\Psi^0(\bar P \otimes P)^\dagger = \Psi^0$,
$$(\bar P \otimes P) J(\Lambda^S) (\bar P \otimes P)^\dagger = J(\Lambda^S) \qquad \forall P \in \mathcal{P}_m.$$
The Bell states $\{|\Psi^q\rangle\}_{q \in \mathcal{P}_m}$ are joint eigenvectors of $\{\bar P \otimes P : P \in \mathcal{P}_m\}$ with distinct characters $\chi_q(P) \in \{\pm 1\}$ (satisfying $\bar P P^q \bar P = \chi_q(P) P^q$). By Schur's lemma, $J(\Lambda^S)$ is diagonal in the Bell basis:
$$J(\Lambda^S) = \sum_{q \in \mathcal{P}_m} p_q \, \Psi^q, \qquad p_q \ge 0, \quad \sum_{q \in \mathcal{P}_m} p_q = 1, \quad p_0 = \langle\Psi^0|J(\Lambda^S)|\Psi^0\rangle = F_e(\Lambda^S).$$
Equivalently, $\Lambda^S(\rho) = \sum_{q \in \mathcal{P}_m} p_q \, P^q \rho P^q$ is a Pauli channel. Therefore:
1. *Lower bound:* Testing on the maximally entangled input $\Psi^0_{R A_0}$,
   $$\|\Lambda^S - \mathcal{I}_d\|_\diamond \ge \|J(\Lambda^S) - \Psi^0\|_1 = |p_0 - 1| + \sum_{q \neq 0} p_q = 2(1 - p_0) = 2\bigl(1 - F_e(\Lambda^S)\bigr).$$
2. *Upper bound:* By convexity and triangle inequality of the diamond norm, and $\|\mathcal{P}^q - \mathcal{I}_d\|_\diamond \le \|\mathcal{P}^q\|_\diamond + \|\mathcal{I}_d\|_\diamond = 2$,
   $$\|\Lambda^S - \mathcal{I}_d\|_\diamond = \left\|\sum_{q \neq 0} p_q (\mathcal{P}^q - \mathcal{I}_d)\right\|_\diamond \le \sum_{q \neq 0} p_q \|\mathcal{P}^q - \mathcal{I}_d\|_\diamond \le 2\sum_{q \neq 0} p_q = 2\bigl(1 - F_e(\Lambda^S)\bigr).$$

Thus $\|\Lambda^S - \mathcal{I}_d\|_\diamond = 2(1 - F_e(\Lambda^S))$ holds with *equality*. Finally, for completeness we recall the self-contained entanglement-fidelity lower bound (May `arXiv:2605.02840`, App. B): setting $\tilde G = d^{N-1} G = \sum_{i,s} Q^{i,s}$ on dimension $D = d^{N+1}$ with $m = N|S|$, we have $\operatorname{Tr}(\tilde G) = d^{N-1} m$, $\operatorname{Tr}(\tilde G^2) = m d^{N-1} + |S|^2(N^2 - N)d^{N-3}$, and hence $\operatorname{Tr}((\tilde G - \beta I)^2) = m d^{N-3}(d^2 - |S|)$ at $\beta = m/d^2$. Applying $\sqrt{x} \ge \sqrt{\beta} + \frac{x-\beta}{2\sqrt{\beta}} - \frac{(x-\beta)^2}{2\beta^{3/2}}$ ($x \ge 0, \beta > 0$) to the eigenvalues of $\tilde G$ yields $\operatorname{Tr}(\tilde G^{1/2}) \ge d^N \sqrt{m}\bigl(1 - \frac{d^2 - |S|}{2m}\bigr)_+$, and Cauchy–Schwarz on $F_e(\Lambda^S) = \frac{1}{d^{N+1}}\sum_{i,s}\|Q^{i,s}\tilde G^{-1/2}Q^{i,s}\|_2^2 \ge \frac{1}{m d^{2N}}(\operatorname{Tr}(\tilde G^{1/2}))^2$ gives
$$F_e(\Lambda^S) \ge \left(1 - \frac{d^2 - |S|}{2N|S|}\right)_+^2.$$
Substituting into $\|\Lambda^S - \mathcal{I}_d\|_\diamond = 2(1 - F_e(\Lambda^S))$ and noting $1 - (1 - x)^2 = 2x - x^2 \le 2x$ for $x \in [0, 1]$ completes the proof of (a).

**Proof of (b) and (c).** Consider the standard Beigi–König / Pauli-adapted NLQC protocol on $n + n$ input qubits ($d = 2^{2n}$):
1. Alice Bell-teleports her $n$-qubit input $A$ to Bob using $n$ EPR pairs, obtaining classical outcome $i \in \{0,1\}^{2n}$ so Bob holds $(P^i \otimes I)\rho_{AB}(P^i \otimes I)^\dagger$ on $F_R B$.
2. Bob executes Pauli-adapted PBT $\Lambda^S$ on the $2n$-qubit system $F_R B$ to Alice using $N$ shared ports of $2n$ EPR pairs each ($2nN$ EPR pairs), obtaining outcome $(j, s) \in [N] \times S$, and broadcasts $(j, s)$ to Alice.
3. Alice applies $\mathcal{N} \circ (\mathcal{P}^i \otimes \mathcal{I}_B)$ (for (b), with $S = \{I\}$) or $U \circ (P^i \otimes I)$ (for (c), with $S = G(U)$) to every port $k \in [N]$, keeps the $A_{\mathrm{out}}$ half of each port, and sends the $B_{\mathrm{out}}$ half of each port to Bob.
4. After communication, Alice and Bob discard all ports $k \neq j$; in case (c), since $P^s \in G(U)$, $U P^s U^\dagger = \tilde P^s_A \otimes \tilde P^s_B$ is a tensor product of local Paulis, so Alice applies $\tilde P^s_A$ and Bob applies $\tilde P^s_B$.

In both cases, the net implemented channel is *identically* $\Lambda_{\mathrm{NLQC}} = \mathcal{N} \circ \Lambda^S$ (since Bell teleportation is exact and Alice's/Bob's post-corrections cancel $P^i$ and $P^s$ on port $j$ identically). By contractivity of the diamond norm under post-processing by the CPTP map $\mathcal{N}$ and Part (a):
$$\|\Lambda_{\mathrm{NLQC}} - \mathcal{N}\|_\diamond = \|\mathcal{N} \circ (\Lambda^S - \mathcal{I}_d)\|_\diamond \le \|\Lambda^S - \mathcal{I}_d\|_\diamond \le 2\left[1 - \left(1 - \frac{d^2 - |S|}{2N|S|}\right)_+^2\right].$$
Setting the right-hand side $\le \varepsilon \in (0, 2)$ is equivalent to
$$1 - \frac{d^2 - |S|}{2N|S|} \ge \sqrt{1 - \frac{\varepsilon}{2}} \iff N \ge \frac{d^2 - |S|}{2|S|\bigl(1 - \sqrt{1 - \varepsilon/2}\bigr)}.$$
Since $1 - \sqrt{1 - \varepsilon/2} = \frac{\varepsilon/2}{1 + \sqrt{1 - \varepsilon/2}} \ge \frac{\varepsilon}{4}$, this is implied by $N = \lceil 2(d^2 - |S|)/(\varepsilon|S|) \rceil$. For (b), $|S| = 1$ and $d^2 = 2^{4n}$; for (c), $|S| = |G(U)| \ge 2^{4n-t}$, so $(d^2 - |S|)/|S| \le 2^t - 1$. Total entanglement is $E = n + 2nN$.

**Proof of (d).** Replace standard PBT in Step 2 with the $U(d)$-covariant optimal deterministic PBT protocol of Christandl et al. (`arXiv:1809.10751`, Prop. 3.1 & Cor. 3.3), whose exact diamond-norm error is $\varepsilon_\diamond^*(N, d) = 2(1 - F_d^*(N))$. By Yoshida et al. (`arXiv:2408.11902`, Cor. 1), $1 - F_d^*(N) \le C d^4 / N^2$ for a universal constant $C > 0$. Setting $N = \lceil \sqrt{2C/\varepsilon}\, d^2 \rceil$ with $d = 2^{2n}$ yields $\|\Lambda_{\mathrm{NLQC}} - \mathcal{N}\|_\diamond \le 2C d^4 / N^2 \le \varepsilon$ using $E = n + 2nN = n + O(n \, 2^{4n} / \sqrt{\varepsilon})$ ebits. $\square$

---

## 3. Theorem 2: Catalytic Heisenberg–Weyl Commutator NLQC

We now introduce a completely different, *non-teleportation* NLQC primitive that achieves **exact, zero-error, catalytic** implementation of structured diagonal and locally-diagonalizable unitaries, and **logarithmic-in-$(1/\varepsilon)$** approximation of arbitrary diagonal and multi-controlled unitaries.

### Lemma 2.1 (General Catalytic Commutator Lemma)
Let $U_\Theta$ be a $2n$-qubit diagonal unitary $U_\Theta |x\rangle_A |y\rangle_B = e^{i\Theta(x,y)} |x\rangle_A |y\rangle_B$. Suppose there exist $D \ge 1$ and families of local unitaries $\{A_x\}_{x \in \{0,1\}^n}, \{B_y\}_{y \in \{0,1\}^n} \subset U(D)$ satisfying the scalar-commutator identity
$$A_x B_y A_x^\dagger B_y^\dagger = e^{i\Theta(x,y)} I_D \qquad \forall x, y \in \{0,1\}^n.$$
Then $U_\Theta$ admits an **exact ($\varepsilon = 0$), catalytic** 1-round NLQC protocol using the maximally entangled resource state $|\Phi^+_D\rangle_{E_A E_B}$ ($E_0(U_\Theta) \le \log_2 D$) and quantum message sizes $M_A = M_B = \log_2 D$, which returns $|\Phi^+_D\rangle$ in exact tensor product with the output:
$$F\bigl(|\psi\rangle_{AB} \otimes |\Phi^+_D\rangle_{E_A E_B}\bigr) = \bigl(U_\Theta |\psi\rangle_{AB}\bigr) \otimes |\Phi^+_D\rangle_{E_A E_B} \qquad \forall |\psi\rangle_{AB} \in \mathcal{H}_A \otimes \mathcal{H}_B.$$

**Proof.** Define the local controlled unitaries (in the computational bases of $A, B$):
$$V_A = \sum_x |x\rangle\langle x|_A \otimes A_x^*, \quad V_B = \sum_y |y\rangle\langle y|_B \otimes B_y, \quad W_A = \sum_x |x\rangle\langle x|_A \otimes A_x, \quad W_B = \sum_y |y\rangle\langle y|_B \otimes B_y^*.$$
The protocol proceeds as follows:
1. *Round 1 (pre-processing):* Alice applies $V_A$ to $A E_A$; Bob applies $V_B$ to $B E_B$.
2. *Simultaneous communication:* Alice keeps $A$ and sends $E_A$ to Bob; Bob keeps $B$ and sends $E_B$ to Alice.
3. *Round 2 (post-processing):* Alice applies $W_A$ to $A E_B$; Bob applies $W_B$ to $B E_A$.

On any computational basis state $|x\rangle_A |y\rangle_B \otimes |\Phi^+_D\rangle_{E_A E_B}$:
- Register $E_A$ undergoes $A_x^*$ (Round 1 at Alice) followed by $B_y^*$ (Round 2 at Bob), net operator $B_y^* A_x^*$.
- Register $E_B$ undergoes $B_y$ (Round 1 at Bob) followed by $A_x$ (Round 2 at Alice), net operator $A_x B_y$.
Applying the transpose identity $(M \otimes N)|\Phi^+_D\rangle = (I \otimes N M^\T)|\Phi^+_D\rangle$ and $(B_y^* A_x^*)^\T = A_x^\dagger B_y^\dagger$:
$$\bigl((B_y^* A_x^*)_{E_A} \otimes (A_x B_y)_{E_B}\bigr)|\Phi^+_D\rangle_{E_A E_B} = \bigl(I_{E_A} \otimes A_x B_y A_x^\dagger B_y^\dagger\bigr)|\Phi^+_D\rangle_{E_A E_B} = e^{i\Theta(x,y)} |\Phi^+_D\rangle_{E_A E_B}.$$
By linearity over all superpositions $|\psi\rangle_{AB} = \sum_{x,y} c_{x,y}|x\rangle_A|y\rangle_B$, the global isometry implements $U_\Theta$ exactly and returns $|\Phi^+_D\rangle_{E_A E_B}$ untouched (with $E_A$ at Bob and $E_B$ at Alice, still a maximally entangled resource of dimension $D$). $\square$

### Definition 2.2 (Modular Bilinear Rank)
For an integer $q \ge 2$ and a matrix $M : \{0,1\}^n \times \{0,1\}^n \to \mathbb{Z}_q$, define its *modular bilinear rank* $\operatorname{rank}_{\mathbb{Z}_q}(M)$ as the smallest integer $r \ge 0$ for which there exist functions $u_1, \dots, u_r, v_1, \dots, v_r : \{0,1\}^n \to \mathbb{Z}_q$ satisfying
$$M(x, y) \equiv \sum_{j=1}^r u_j(x) v_j(y) \pmod q \qquad \forall x, y \in \{0,1\}^n.$$
When $q$ is prime, $\operatorname{rank}_{\mathbb{Z}_q}(M) = \operatorname{rank}_{\mathbb{F}_q}(M)$ is the standard field rank. For *every* integer $q \ge 2$ and *every* $M$, $\operatorname{rank}_{\mathbb{Z}_q}(M) \le 2^n$ via the canonical row factorization $u_{x_0}(x) = \mathbf{1}[x = x_0]$, $v_{x_0}(y) = M(x_0, y)$.

### Theorem 2 (Catalytic Heisenberg–Weyl NLQC for Diagonal and Controlled Unitaries)

**(a) Exact Modular-Rank Bound.** For every integer $q \ge 2$ (prime or composite) and every $M : \{0,1\}^n \times \{0,1\}^n \to \mathbb{Z}_q$, the diagonal unitary $U_{2\pi M/q}|x\rangle_A|y\rangle_B = \omega_q^{M(x,y)}|x\rangle_A|y\rangle_B$ ($\omega_q = e^{2\pi i/q}$) admits an **exact, catalytic** 1-round NLQC protocol with resource dimension $D = q^{\lceil r/2 \rceil}$ ($r := \operatorname{rank}_{\mathbb{Z}_q}(M)$):
$$E_0(U_{2\pi M/q}) \le \left\lceil \frac{\operatorname{rank}_{\mathbb{Z}_q}(M)}{2} \right\rceil \log_2 q, \qquad M_A = M_B = \left\lceil \frac{\operatorname{rank}_{\mathbb{Z}_q}(M)}{2} \right\rceil \log_2 q.$$
In particular, for every Boolean $\pm 1$ phase unitary $U_f |x\rangle_A|y\rangle_B = (-1)^{f(x,y)}|x\rangle_A|y\rangle_B$ (`arXiv:2609.35592`):
$$E_0(U_f) \le \left\lceil \frac{\operatorname{rank}_{\mathbb{F}_2}(M_f)}{2} \right\rceil \le 2^{n-1} \qquad (\text{exact, catalytic}).$$
For the $2n$-qubit multi-controlled $Z$ gate $C^{2n-1} Z$ (and $2n$-qubit Toffoli $C^{2n-1} X$, which has $\operatorname{rank}_{\mathbb{F}_2} = 1$), $E_0(C^{2n-1} Z) = E_0(C^{2n-1} X) = 1$ for *all* $n \ge 1$.

**(b) Logarithmic-in-$(1/\varepsilon)$ Approximation for All Arbitrary Diagonal Unitaries.** For every $n \ge 1$, every $2n$-qubit diagonal unitary $U_\Theta$ with arbitrary real phases $\Theta(x,y) \in [0, 2\pi)$, and every $\varepsilon \in (0, 2)$,
$$E_\varepsilon(U_\Theta) \le 2^{n-1} \log_2 \left\lceil \frac{\pi}{\arcsin(\varepsilon/2)} \right\rceil \le 2^{n-1} \log_2 \left\lceil \frac{2\pi}{\varepsilon} \right\rceil,$$
achieved catalytically with $M_A = M_B = E_\varepsilon(U_\Theta)$. More generally, if $U = (L_A \otimes L_B) U_\Theta (R_A \otimes R_B)$ is locally-unitary equivalent to a diagonal unitary whose phase matrix has at most $r$ distinct non-zero rows (or $r$ cross-cut terms $\Theta(x,y) = \sum_{j=1}^r \alpha_j u_j(x) v_j(y)$), then $2^{n-1}$ improves to $\lceil r/2 \rceil$ (with $\varepsilon \mapsto \varepsilon/r$ if rounding each $\alpha_j$ separately, or unchanged $\varepsilon$ when rounding the entries of $r$ distinct rows directly!).

**(c) Dimension-Independent Bound for Arbitrary Multi-Controlled Unitaries and $C_1$.**
1. For *every* $n \ge 1$ and *every* $n$-qubit target unitary $V_B \in U(2^n)$ (even Haar-random!), the $2n$-qubit multi-controlled unitary $C^n V_B = (I - |1^n\rangle\langle 1^n|_A) \otimes I_B + |1^n\rangle\langle 1^n|_A \otimes V_B$ satisfies
   $$E_\varepsilon(C^n V_B) \le \log_2 \left\lceil \frac{\pi}{\arcsin(\varepsilon/2)} \right\rceil \qquad (\text{independent of } n \text{ and } V_B).$$
2. For every controlled-phase gate $C^{2n-1} R_\theta = \mathrm{diag}(1, \dots, 1, e^{i\theta})$ (including the `arXiv:2609.40228` transcendental target $C_1 = \mathrm{diag}(1,1,1,e^i)$):
   - Every rational angle $\theta = 2\pi a/q$ admits an exact catalytic protocol with resource dimension $q$ ($E_0 \le \log_2 q$).
   - Every real angle $\theta \in \mathbb{R}$ admits a catalytic $\varepsilon$-approximate protocol with $E_\varepsilon(C^{2n-1} R_\theta) \le \log_2 \lceil \pi / (2\arcsin(\varepsilon/2)) \rceil$.
   - For $C_1$, along the continued-fraction convergents $a_k / q_k$ of $1/(2\pi)$ (e.g. $1/6, 3/19, 4/25, 7/44, 53/333, 113/710$), $\|C_{2\pi a_k/q_k} - C_1\|_\diamond < 2\pi/q_k^2$, yielding $E_\varepsilon(C_1) \le \frac{1}{2}\log_2(1/\varepsilon) + O(1)$ along convergents.

### Proof of Theorem 2

**Proof of (a).** Let $X_q, Z_q \in U(q)$ be the Heisenberg–Weyl clock-and-shift operators $X_q |k\rangle = |k + 1 \bmod q\rangle$ and $Z_q |k\rangle = \omega_q^k |k\rangle$, which satisfy $Z_q X_q = \omega_q X_q Z_q$ and hence $Z_q^a X_q^b = \omega_q^{ab} X_q^b Z_q^a$ for all $a, b \in \mathbb{Z}$. For any $u_1, u_2, v_1, v_2 \in \mathbb{Z}_q$, set $A = Z_q^{u_1} X_q^{u_2}$ and $B = X_q^{v_1} Z_q^{-v_2}$. Then $A^\dagger = X_q^{-u_2} Z_q^{-u_1}$, $B^\dagger = Z_q^{v_2} X_q^{-v_1}$, and:
$$\begin{aligned}
A B A^\dagger B^\dagger
&= Z_q^{u_1} X_q^{u_2 + v_1} Z_q^{-v_2} X_q^{-u_2} Z_q^{v_2 - u_1} X_q^{-v_1} \\
&= \omega_q^{(-v_2)(-u_2)} Z_q^{u_1} X_q^{v_1} Z_q^{-u_1} X_q^{-v_1} \\
&= \omega_q^{u_1 v_1 + u_2 v_2} I_q.
\end{aligned}$$
Now let $M(x, y) \equiv \sum_{j=1}^r u_j(x) v_j(y) \pmod q$, set $m = \lceil r/2 \rceil$, and pad with $u_{r+1} = v_{r+1} = 0$ if $r$ is odd. On $m$ $q$-dits ($D = q^m$), define
$$A_x := \bigotimes_{j=1}^m \bigl(Z_q^{u_{2j-1}(x)} X_q^{u_{2j}(x)}\bigr), \qquad B_y := \bigotimes_{j=1}^m \bigl(X_q^{v_{2j-1}(y)} Z_q^{-v_{2j}(y)}\bigr).$$
Taking the tensor product of the single-$q$-dit identity gives $A_x B_y A_x^\dagger B_y^\dagger = \omega_q^{\sum_{j=1}^r u_j(x) v_j(y)} I_D = \omega_q^{M(x, y)} I_D$. Applying Lemma 2.1 immediately yields (a). Since $C^{2n-1} Z$ has $M(x, y) = \mathbf{1}[x = 1^n]\mathbf{1}[y = 1^n]$ of $\mathbb{F}_2$-rank $1$ (and $C^{2n-1} X$ is locally Hadamard-equivalent to $C^{2n-1} Z$), $E_0(C^{2n-1} Z) = E_0(C^{2n-1} X) \le 1$ (and $\ge 1$ since $J > 0$ implies Schmidt rank $r \ge 2$).

**Proof of (b) and (c).** Recall the exact characterization of the diamond-norm distance between two unitary channels (Watrous, *The Theory of Quantum Information*, Thm. 3.57): for any unitary $W$ with eigenvalues $\{e^{i\phi_k}\}$,
$$\|\mathcal{W} - \mathcal{I}\|_\diamond = 2\sqrt{1 - \operatorname{dist}\bigl(0, \operatorname{conv}\{e^{i\phi_k}\}\bigr)^2}.$$
For any $q \ge 2$, round each entry $\Theta(x, y) \in [0, 2\pi)$ to $M(x, y) := \operatorname{round}(q \Theta(x, y)/(2\pi)) \bmod q$, so the residual phases $\delta(x, y) := \Theta(x, y) - \frac{2\pi}{q} M(x, y) \pmod{2\pi}$ all lie in $[-\pi/q, +\pi/q] \subseteq [-\pi/2, +\pi/2]$. Every point $z \in \operatorname{conv}\{e^{i\delta(x,y)}\}$ has $\operatorname{Re}(z) \ge \cos(\pi/q)$, hence $|z| \ge \cos(\pi/q)$, and therefore
$$\|\mathcal{U}_{2\pi M/q} - \mathcal{U}_\Theta\|_\diamond = \|U_{2\pi M/q}^\dagger U_\Theta - I\|_\diamond \le 2\sqrt{1 - \cos^2(\pi/q)} = 2\sin(\pi/q).$$
Choosing $q = \lceil \pi/\arcsin(\varepsilon/2) \rceil$ (which satisfies $q \ge 2$ for $\varepsilon \in (0, 2)$ and $q \le \lceil 2\pi/\varepsilon \rceil$ since $\arcsin(u) \ge u$ on $[0, 1]$) guarantees $2\sin(\pi/q) \le \varepsilon$. Applying Part (a) to $U_{2\pi M/q}$ (with $\operatorname{rank}_{\mathbb{Z}_q}(M) \le 2^n$) proves (b).

For (c.1), diagonalize $V_B = W_B^\dagger \mathrm{diag}(e^{i\theta_y}) W_B$ locally on Bob's register $B$; then $(I_A \otimes W_B)(C^n V_B)(I_A \otimes W_B^\dagger) = U_\Theta$ with $\Theta(x, y) = \mathbf{1}[x = 1^n] \theta_y$, whose quantized matrix $M(x, y) = \mathbf{1}[x = 1^n] \operatorname{round}(q\theta_y/(2\pi))$ has $\operatorname{rank}_{\mathbb{Z}_q}(M) \le 1$, so $m = \lceil 1/2 \rceil = 1$ $q$-dit suffices (local conjugations $W_B, W_B^\dagger$ cost zero entanglement). For (c.2), $C^{2n-1} R_{2\pi a/q}^\dagger C^{2n-1} R_\theta$ has only two distinct eigenvalues $\{1, e^{i\delta}\}$ with $|\delta| \le \pi/q$; the midpoint of the chord joining $1$ and $e^{i\delta}$ has distance $\cos(|\delta|/2)$ from $0$, so the exact diamond norm is $2\sin(|\delta|/2) \le 2\sin(\pi/(2q)) \le \varepsilon$ whenever $q = \lceil \pi/(2\arcsin(\varepsilon/2)) \rceil$. Finally, for any continued-fraction convergent $a_k/q_k$ of $1/(2\pi)$, $|1/(2\pi) - a_k/q_k| < 1/(q_k q_{k+1}) < 1/q_k^2$, so $|\delta| = |1 - 2\pi a_k/q_k| < 2\pi/q_k^2$ and $2\sin(|\delta|/2) < 2\pi/q_k^2$, giving $\log_2 q_k \le \frac{1}{2}\log_2(2\pi/\varepsilon_k)$. $\square$

---

## 4. Theorem 3: Exact Refutation of May (2026)'s Controllable-Entanglement Lower Bound & Exact NLQC Cost of $\mathrm{CNOT}^{\otimes n}$

In May (`arXiv:2605.02840`, Ch. 9, Section `sec:controllableentanglement`), Theorem `thm:mainlowerbound` claims that any unitary $U_{AB}$ with $\lambda$-controllable entanglement requires $E_f(L:R)_\Psi \ge \lambda$ (exact case), and explicitly concludes that $\mathrm{CNOT}^{\otimes n}$ (which has $\lambda = n$) requires $E_f(L:R)_\Psi \ge n$ ebits.

### Theorem 3 (Refutation of May 2026 Eq. `eq:SRcontinuity` / Thm. `thm:mainlowerbound` and Exact Cost of $\mathrm{CNOT}^{\otimes n}$)

**(a) Exact Counterexample to May (2026).**
1. The unitary $CZ^{\otimes 2}$ (and, via local Hadamards $I_A \otimes H^{\otimes 2}$, $\mathrm{CNOT}^{\otimes 2}$) has controllable entanglement $\lambda = 2$, yet admits an exact ($\varepsilon = 0$), catalytic 1-round NLQC protocol using **1 EPR pair** ($E = E_f = 1$, $M_A = M_B = 1$), strictly refuting May (`arXiv:2605.02840`, Lemma `lemma:dimensionlowerbound` and Theorem `thm:mainlowerbound`).
2. Explicitly, let $|\Psi\rangle_{\bar Q A E_A R}$ be the 6-qubit intermediate state of our 1-EPR-pair protocol for $CZ^{\otimes 2}$ on input $|\Phi^+\rangle^{\otimes 2}_{\bar Q A}$ after Alice's Round-1 unitary $V_A = \sum_{x \in \{0,1\}^2} |x\rangle\langle x|_A \otimes X^{x_1} Z^{x_2}_{E_A}$:
   $$|\Psi\rangle_{\bar Q A E_A R} = \frac{1}{2}\sum_{x \in \{0,1\}^2} |x\rangle_{\bar Q} |x\rangle_A \otimes \bigl((X^{x_1} Z^{x_2})_{E_A} \otimes I_R\bigr)|\Phi^+_2\rangle_{E_A R}.$$
   Tracing out $E_A$ produces $\sigma_{\bar Q A R}$ with $\log_2 d_R = 1$, satisfying **identically**:
   $$E_f(\bar Q : A)_\sigma = E_{\mathrm{sq}}(\bar Q : A)_\sigma = 0, \qquad E_f(\bar Q : A R)_\sigma = E_{\mathrm{sq}}(\bar Q : A R)_\sigma = 2,$$
   so $E_f(\bar Q : A R)_\sigma - E_f(\bar Q : A)_\sigma = 2 > 1 = \log_2 d_R$, directly refuting May (`arXiv:2605.02840`, Eq. `eq:SRcontinuity`: $E_f(A:BC) \le E_f(A:B) + \log_2 d_C$).

**(b) Exact Entanglement and Communication Cost of $\mathrm{CNOT}^{\otimes n}$ and $2\times$ Separation from 1-Round LOCC.**
For every $n \ge 1$,
$$\frac{n}{2} \le E_0(\mathrm{CNOT}^{\otimes n}) = E_0(CZ^{\otimes n}) \le \left\lceil \frac{n}{2} \right\rceil.$$
For every even $n = 2k$, the minimum pre-shared entanglement and both minimum message sizes are **simultaneously exact**:
$$E_0(\mathrm{CNOT}^{\otimes 2k}) = M_A^{\min}(\mathrm{CNOT}^{\otimes 2k}) = M_B^{\min}(\mathrm{CNOT}^{\otimes 2k}) = k.$$
Consequently, the amortized entanglement cost of $\mathrm{CNOT}$ in quantum-message NLQC is **$\frac{1}{2}$ ebit per gate**, establishing an exact $2\times$ separation from 1-round classical-communication NLQC (1-round LOCC), where $E_0^{\mathrm{LOCC}}(\mathrm{CNOT}^{\otimes 2k}) = 2k$.

### Proof of Theorem 3

**Proof of (a).** For $CZ^{\otimes 2}$, $M(x, y) = x_1 y_1 + x_2 y_2 \pmod 2$ has $\operatorname{rank}_{\mathbb{F}_2}(M) = 2$, so Theorem 2(a) implements $CZ^{\otimes 2}$ (and hence $\mathrm{CNOT}^{\otimes 2} = (I_A \otimes H^{\otimes 2}) CZ^{\otimes 2} (I_A \otimes H^{\otimes 2})$) exactly and catalytically with $m = \lceil 2/2 \rceil = 1$ EPR pair and $M_A = M_B = 1$ message qubit. On input $|\Phi^+\rangle^{\otimes 2}_{\bar Q A}$, feeding $|00\rangle_B$ leaves $(\bar Q : A)$ maximally entangled ($E_C = 2$) while feeding $|++\rangle_B$ leaves $\operatorname{Tr}_B(CZ^{\otimes 2}(|\Phi^+\rangle\langle\Phi^+|^{\otimes 2} \otimes |++\rangle\langle ++|)) = \frac{1}{4}\sum_x |x\rangle\langle x|_{\bar Q} \otimes |x\rangle\langle x|_A$ separable ($E_C = 0$), so $CZ^{\otimes 2}$ (and $\mathrm{CNOT}^{\otimes 2}$) has $\lambda = 2$-controllable entanglement, yet $E_0 = 1 < 2$.

Now analyze $|\Psi\rangle_{\bar Q A E_A R}$:
1. Because the four Bell states $(X^{x_1} Z^{x_2} \otimes I)|\Phi^+_2\rangle_{E_A R}$ ($x \in \{0,1\}^2$) are mutually orthonormal, tracing out $E_A R$ gives
   $$\sigma_{\bar Q A} = \operatorname{Tr}_{E_A R} |\Psi\rangle\langle\Psi| = \frac{1}{4}\sum_{x \in \{0,1\}^2} |x\rangle\langle x|_{\bar Q} \otimes |x\rangle\langle x|_A,$$
   which is classically correlated (separable), so $E_f(\bar Q : A)_\sigma = E_{\mathrm{sq}}(\bar Q : A)_\sigma = 0$.
2. Applying Alice's local Round-2 unitary $W_A = \sum_x |x\rangle\langle x|_A \otimes (X^{x_1} Z^{x_2})_R$ on $AR$ (which uses the identity $(X^{x_1} Z^{x_2} \otimes X^{x_1} Z^{x_2})|\Phi^+_2\rangle = |\Phi^+_2\rangle$, since $X^{x_1} Z^{x_2} (X^{x_1} Z^{x_2})^\T = I_2$ for all $x \in \{0,1\}^2$) maps $|\Psi\rangle_{\bar Q A E_A R}$ *identically* to $|\Phi^+\rangle^{\otimes 2}_{\bar Q A} \otimes |\Phi^+_2\rangle_{E_A R}$. Tracing out $E_A R$ leaves two exact EPR pairs on $(\bar Q : A)$, so by local monotonicity of $E_f$ and $E_{\mathrm{sq}}$ (and since $\log_2 d_{\bar Q} = 2$),
   $$E_f(\bar Q : AR)_\sigma = E_{\mathrm{sq}}(\bar Q : AR)_\sigma = 2.$$
   (Independently, $\operatorname{Tr}_{A R}|\Psi\rangle\langle\Psi| = \frac{1}{8} I_8 = \frac{I_4}{4} \otimes \frac{I_2}{2}$ is exact product maximally mixed on $\bar Q E_A$, so *every* pure-state ensemble decomposition of $\sigma_{\bar Q A R}$ consists exclusively of pure states with reduced state $\frac{I_4}{4}$ on $\bar Q$ and entanglement entropy $2$.)
3. Since $d_R = 2$, $\log_2 d_R = 1$, giving $E_f(\bar Q : AR)_\sigma = 2 > 1 = E_f(\bar Q : A)_\sigma + \log_2 d_R$.

*Diagnosis of the error in May (`arXiv:2605.02840`):* May's proof of Eq. (`eq:SRcontinuity`) claimed that subadditivity of von Neumann entropy applied to the definition of $E_f$ yields $E_f(A:BC) \le E_f(A:B) + \log_2 d_C$. In fact, an optimal pure-state ensemble for $\rho_{AB}$ does not lift to a pure-state ensemble for $\rho_{ABC}$, and both $E_f$ and $E_{\mathrm{sq}}$ are *lockable* (Horodecki et al., PRL 2005; Christandl–Winter, IEEE TIT 2005): adding a single qubit $C$ can increase $E_f(A:BC) - E_f(A:B)$ by arbitrarily large amounts (and here by $2 = 2\log_2 d_C$).

**Proof of (b).** For $U = CZ^{\otimes n} \sim_{\mathrm{LU}} \mathrm{CNOT}^{\otimes n}$, the upper bound $E_0(CZ^{\otimes n}) \le \lceil n/2 \rceil$ (with $M_A = M_B = \lceil n/2 \rceil$) follows from Theorem 2(a) since $\operatorname{rank}_{\mathbb{F}_2}(I_n) = n$. For the lower bounds, on the Choi state $\chi^{CZ^{\otimes n}} = (\chi^{CZ})^{\otimes n}$:
- For a single $CZ$, $S(A_{\mathrm{in}} A_{\mathrm{out}}) = 1$, $S(B_{\mathrm{in}} A_{\mathrm{out}}) = 2$, $S(A_{\mathrm{out}}) = 1$, $S(B_{\mathrm{out}}) = 1$, so $J(CZ) = I(A_{\mathrm{in}} : B_{\mathrm{in}} | A_{\mathrm{out}}) = 1 + 2 - 1 - 1 = 1$. By additivity, $J(CZ^{\otimes n}) = n$ and $S(A_{\mathrm{in}} A_{\mathrm{out}})_{\chi^{CZ^{\otimes n}}} = n$.
- By Hasegawa–May (`arXiv:2611.23378`, Thm. 6, and Theorem 4 below at $\varepsilon = 0$), $E_0(CZ^{\otimes n}) \ge \frac{1}{2} J(CZ^{\otimes n}) = \frac{n}{2}$.
- By Theorem 4 below at $\varepsilon = 0$, $M_A, M_B \ge \frac{1}{2} S(A_{\mathrm{in}} A_{\mathrm{out}})_{\chi^{CZ^{\otimes n}}} = \frac{n}{2}$.
Thus at $n = 2k$, $E_0 = M_A^{\min} = M_B^{\min} = k$ simultaneously. Finally, in 1-round LOCC (classical messages only), no entanglement can be generated across the Alice–Bob cut, whereas $CZ^{\otimes 2k}|+\rangle^{\otimes 2k}_A|+\rangle^{\otimes 2k}_B$ has $2k$ ebits of entanglement across $A:B$, so $E_0^{\mathrm{LOCC}}(\mathrm{CNOT}^{\otimes 2k}) \ge 2k$ (and $\le 2k$ via standard teleportation). $\square$

---

## 5. Theorem 4: Constant-Error Robust Scrambling and Causal-Message Lower Bounds

Hasegawa and May (`arXiv:2611.23378`, Thm. 6) proved $E_0(\mathcal{N}) \ge \frac{1}{2}J(\mathcal{N})$ for exact ($\varepsilon = 0$) NLQC, while May (`arXiv:2605.02840`, Thm. `thm:mainlowerbound`) had an error term scaling as $(2^{2n}\sqrt{2\varepsilon})^{1/8}$ that became vacuous for constant $\varepsilon$. We obtain clean, constant-$\varepsilon$-robust lower bounds on *both* pre-shared entanglement $E$ and message sizes $(M_A, M_B)$ with no exponential dimension factor in the error term.

### Theorem 4 (Robust Scrambling and Causal-Communication Lower Bounds)
Let $U$ be any $2n$-qubit bipartite unitary, and let $\Lambda$ be any $(E, M_A, M_B)$ NLQC protocol (with arbitrary pure or mixed pre-shared state $\rho_{E_A E_B}$ and unrestricted local ancillas) satisfying $\|\Lambda - \mathcal{U}\|_\diamond \le \varepsilon$ with $\varepsilon \in [0, 1]$. Then:
1. **Robust Scrambling Lower Bound on Pre-Shared Entanglement:**
   $$E \ge E_f(E_A : E_B)_\rho \ge \frac{1}{2} J(U) - \varepsilon n - \left(1 + \frac{\varepsilon}{2}\right) h_2\!\left(\frac{\varepsilon}{2 + \varepsilon}\right),$$
   where $J(U) := I(A_{\mathrm{in}} : B_{\mathrm{in}} | A_{\mathrm{out}})_{\chi^U} = S(A_{\mathrm{in}} A_{\mathrm{out}})_{\chi^U} + S(B_{\mathrm{in}} A_{\mathrm{out}})_{\chi^U} - 2n$.
2. **Robust Causal Lower Bounds on Message Lengths:**
   $$M_A, M_B \ge \frac{1}{2} S(A_{\mathrm{in}} A_{\mathrm{out}})_{\chi^U} - \frac{\varepsilon}{2} n - \frac{1}{2}\left(1 + \frac{\varepsilon}{2}\right) h_2\!\left(\frac{\varepsilon}{2 + \varepsilon}\right).$$

### Proof of Theorem 4

Since the Choi states satisfy $\chi^\Lambda = (\mathcal{I}_{A_{\mathrm{in}} B_{\mathrm{in}}} \otimes \Lambda)(\Phi^+_{A_{\mathrm{in}} A'} \otimes \Phi^+_{B_{\mathrm{in}} B'})$, the definition of diamond norm yields the trace-distance bound
$$T(\chi^\Lambda, \chi^U) := \frac{1}{2}\|\chi^\Lambda - \chi^U\|_1 \le \frac{1}{2}\|\Lambda - \mathcal{U}\|_\diamond \le \frac{\varepsilon}{2} =: \delta.$$
We apply Winter's tight Alicki–Fannes–Winter (AFW) continuity bound (`arXiv:1507.07775`, Lemma 2): for any two bipartite states $\rho_{XY}, \sigma_{XY}$ with $\frac{1}{2}\|\rho_{XY} - \sigma_{XY}\|_1 \le \delta \in [0, 1]$,
$$|S(X|Y)_\rho - S(X|Y)_\sigma| \le 2\delta \log_2 d_X + (1 + \delta) h_2\!\left(\frac{\delta}{1 + \delta}\right).$$

**Proof of (1).** By Hasegawa–May (`arXiv:2611.23378`, Thm. 6, applied directly to the implemented channel $\Lambda$ — which the protocol implements *exactly*!),
$$E_f(E_A : E_B)_\rho \ge \frac{1}{2} J(\Lambda) = \frac{1}{2}\bigl(I(A_{\mathrm{in}} : B_{\mathrm{in}} A_{\mathrm{out}})_{\chi^\Lambda} + I(A_{\mathrm{in}} : B_{\mathrm{in}} B_{\mathrm{out}})_{\chi^\Lambda} - 2n\bigr).$$
(Note that on $\chi^U$, purity gives $I(A_{\mathrm{in}} : B_{\mathrm{in}} A_{\mathrm{out}}) + I(A_{\mathrm{in}} : B_{\mathrm{in}} B_{\mathrm{out}}) - 2n = S(A_{\mathrm{in}} A_{\mathrm{out}}) + S(B_{\mathrm{in}} A_{\mathrm{out}}) - 2n = J(U)$.) Because the marginal on $A_{\mathrm{in}}$ is identically $\pi_{A_{\mathrm{in}}}$ ($S(A_{\mathrm{in}}) = n$) for both $\chi^\Lambda$ and $\chi^U$,
$$J(\Lambda) = 2n - S(A_{\mathrm{in}} | B_{\mathrm{in}} A_{\mathrm{out}})_{\chi^\Lambda} - S(A_{\mathrm{in}} | B_{\mathrm{in}} B_{\mathrm{out}})_{\chi^\Lambda},$$
and identically for $J(U)$. Applying Winter's AFW bound to each conditional entropy (with $d_X = d_{A_{\mathrm{in}}} = 2^n$ and $\delta = \varepsilon/2$, using contractivity of trace distance under partial trace) gives
$$|J(\Lambda) - J(U)| \le 2\left[2 \cdot \frac{\varepsilon}{2} n + \left(1 + \frac{\varepsilon}{2}\right) h_2\!\left(\frac{\varepsilon/2}{1 + \varepsilon/2}\right)\right] = 2\varepsilon n + (2 + \varepsilon) h_2\!\left(\frac{\varepsilon}{2 + \varepsilon}\right).$$
Dividing by $2$ and noting $E = \log_2 \dim(E_A) \ge E_f(E_A : E_B)_\rho$ proves (1).

**Proof of (2).** Consider the intermediate state $\omega_{A_{\mathrm{in}} B_{\mathrm{in}} K_A M_{B\to A}}$ immediately before Alice applies $\mathcal{W}_A : K_A M_{B\to A} \to A_{\mathrm{out}}$. By data processing for conditional mutual information under the local channel $\mathcal{W}_A$:
$$I(B_{\mathrm{in}} : A_{\mathrm{out}} | A_{\mathrm{in}})_{\chi^\Lambda} \le I(B_{\mathrm{in}} : K_A M_{B\to A} | A_{\mathrm{in}})_\omega = I(B_{\mathrm{in}} : K_A | A_{\mathrm{in}})_\omega + I(B_{\mathrm{in}} : M_{B\to A} | A_{\mathrm{in}} K_A)_\omega.$$
By 1-round causality, $K_A$ is produced by $\mathcal{V}_A$ acting only on $(A', E_A)$, which is in tensor product with $B_{\mathrm{in}} B'$; tracing out Bob's lab leaves $B_{\mathrm{in}}$ completely independent of $(A_{\mathrm{in}}, K_A)$, so $I(B_{\mathrm{in}} : K_A | A_{\mathrm{in}})_\omega = 0$. Moreover, $I(X : Y | Z) \le 2\log_2 d_Y$ for any tripartite state, hence
$$2 M_B \ge I(B_{\mathrm{in}} : M_{B\to A} | A_{\mathrm{in}} K_A)_\omega \ge I(B_{\mathrm{in}} : A_{\mathrm{out}} | A_{\mathrm{in}})_{\chi^\Lambda} = n - S(B_{\mathrm{in}} | A_{\mathrm{in}} A_{\mathrm{out}})_{\chi^\Lambda},$$
using $S(B_{\mathrm{in}} | A_{\mathrm{in}})_{\chi^\Lambda} = n$ (since the input marginal $\chi^\Lambda_{A_{\mathrm{in}} B_{\mathrm{in}}} = \pi_{A_{\mathrm{in}}} \otimes \pi_{B_{\mathrm{in}}}$ is exact!). On the unitary Choi state $\chi^U$, $S(A_{\mathrm{in}} B_{\mathrm{in}} A_{\mathrm{out}}) = S(B_{\mathrm{out}}) = n$, so $n - S(B_{\mathrm{in}} | A_{\mathrm{in}} A_{\mathrm{out}})_{\chi^U} = S(A_{\mathrm{in}} A_{\mathrm{out}})_{\chi^U}$. Applying Winter's AFW bound once to $S(B_{\mathrm{in}} | A_{\mathrm{in}} A_{\mathrm{out}})$ with $d_X = 2^n$ and $\delta = \varepsilon/2$ yields
$$2 M_B \ge S(A_{\mathrm{in}} A_{\mathrm{out}})_{\chi^U} - \varepsilon n - \left(1 + \frac{\varepsilon}{2}\right) h_2\!\left(\frac{\varepsilon}{2 + \varepsilon}\right).$$
By symmetry (swapping $A \leftrightarrow B$ and using $S(B_{\mathrm{in}} B_{\mathrm{out}})_{\chi^U} = S(A_{\mathrm{in}} A_{\mathrm{out}})_{\chi^U}$ since $\chi^U$ is pure), the identical lower bound holds for $M_A$. $\square$

---

## 6. Summary Comparison Table and Open Barriers for PC-869

| Target Class | Best Prior Bound (Ref.) | This Work | Improvement |
|---|---|---|---|
| Arbitrary $2n$-qubit channel $\mathcal{N}$ (diamond norm $\varepsilon$) | $n + 2n \cdot 2^{8n+1}/\varepsilon^2$ (`1101.1065`, `2605.02840`) | $n + 2n\lceil 2(2^{4n}-1)/\varepsilon \rceil$ (Thm. 1b) and $n + O(n 2^{4n}/\sqrt{\varepsilon})$ (Thm. 1d) | Halves $n$-exponent ($8n \to 4n$); $\varepsilon^{-2} \to \varepsilon^{-1}$ and $\varepsilon^{-1/2}$ |
| $T$-count $t$ / $|G(U)| \ge 2^{4n-t}$ (diamond norm $\varepsilon$) | $n + t 2^{\alpha t}$ via magic compression (`2605.02840` Ch. 7; PBQC diamond norm open) | $n + 2n\lceil 2(2^t - 1)/\varepsilon \rceil$ (Thm. 1c) | Resolves May Ch. 7 Footnote 1; exact $O(n 2^t/\varepsilon)$ in diamond norm |
| Boolean $\pm 1$ diagonal $U_f$ (`2609.35592` family) | $O(n 2^{8n}/\varepsilon^2)$ approximate | $\lceil \operatorname{rank}_{\mathbb{F}_2}(M_f)/2 \rceil \le 2^{n-1}$ exact & catalytic (Thm. 2a) | $\varepsilon = 0$, catalytic, $8\times$ smaller $n$-exponent |
| Arbitrary real diagonal $U_\Theta$ (diamond norm $\varepsilon$) | $O(n 2^{8n}/\varepsilon^2)$ | $2^{n-1} \log_2 \lceil \pi / \arcsin(\varepsilon/2) \rceil$ catalytic (Thm. 2b) | Exponential savings in $1/\varepsilon$ ($\log(1/\varepsilon)$) & $8\times$ smaller $n$-exponent |
| Multi-controlled $C^n V_B$ ($V_B \in U(2^n)$ arbitrary) | $O(n 2^{8n}/\varepsilon^2)$ | $\log_2 \lceil \pi / \arcsin(\varepsilon/2) \rceil$ catalytic (Thm. 2c) | Completely independent of $n$ and $V_B$ |
| $\mathrm{CNOT}^{\otimes 2k}$ / $CZ^{\otimes 2k}$ | Claimed $E_f \ge 2k$ (`2605.02840` Ch. 9); upper bound $2k$ | **Exact** $E_0 = M_A^{\min} = M_B^{\min} = k$ (Thm. 3) | Refutes May (2026) Thm. `thm:mainlowerbound`; exact $2\times$ separation from 1-round LOCC |
| General unitary lower bound (diamond norm $\varepsilon$) | Exact $E_0 \ge J/2$ (`2611.23378`); vacuous at const. $\varepsilon$ (`2605.02840`) | $E_\varepsilon(U) \ge J(U)/2 - \varepsilon n - O(h_2(\varepsilon))$ (Thm. 4) | Explicit constant-$\varepsilon$ linear lower bound + companion $M_A, M_B$ bound |

### What Remains Open in PC-869 (Structural Barriers)
The central worst-case dichotomy of **PC-869**—whether there exists a $2n$-qubit unitary family requiring super-polynomial (ideally $2^{\Omega(n)}$) pre-shared entanglement $E_\varepsilon(U)$ at fixed constant error $\varepsilon$, or whether sub-exponential entanglement suffices for every unitary—remains open. Our analysis clarifies two structural barriers that explain why standard information-theoretic and geometric arguments stall at $O(n)$:
1. **Spatial-cut barrier:** Across the Alice–Bob partition of an $(E, M_A, M_B)$ protocol, the total bond dimension is $K = 2^{E + M_A + M_B}$. Because any $2n$-qubit unitary has operator Schmidt rank at most $d^2 = 2^{2n}$ (and any $2n$-qubit unitary can be implemented in *two* rounds with $E = 0, M_A = M_B = n$), any cut-based argument ignoring 1-round simultaneity cannot exceed $E + M_A + M_B \ge 2n$ at constant $\varepsilon$ (matching the constant-$\varepsilon$ floor of `arXiv:2609.40228` and its companion notes).
2. **Parameter-counting barrier:** After compressing the kept and garbage registers ($k_A \le d r m_A$, $g \le r m_A m_B$), the real dimension of the manifold of $(E, M_A, M_B)$ protocols is $O(d^2 r^2 m_A^2 m_B^2) = O(2^{2n + 2E + 2M_A + 2M_B})$, which already matches $\dim_{\mathbb{R}} U(2^{2n}) = 2^{4n}$ at $E + M_A + M_B = n$. Breaking the linear barrier therefore requires exploiting the *non-interactive algebraic constraints* of 1-round simultaneity beyond cut capacities and dimension counting (as attempted conditionally in `arXiv:2609.35592` for low-degree strategies).

---

## 7. Verification

All results are independently certified by `verify.py` using only the Python standard library (exact rational arithmetic over $\mathbb{Q}$ and $\mathbb{Q}[i]$ via `fractions.Fraction`, combined with 80-digit outward-rounded `decimal.Decimal` interval arithmetic using `ROUND_FLOOR`/`ROUND_CEILING`), including five negative/falsification controls (`N1`–`N5`).

---

## References

- S. Beigi and R. König, *Simplified instantaneous non-local quantum computation with applications to position-based cryptography*, New J. Phys. **13**, 093036 (2011), [arXiv:1101.1065](https://arxiv.org/abs/1101.1065).
- A. Winter, *Tight uniform continuity bounds for quantum entropies: conditional entropy, relative entropy distance and energy constraints*, Commun. Math. Phys. **347**, 291–313 (2016), [arXiv:1507.07775](https://arxiv.org/abs/1507.07775).
- F. Speelman, *Instantaneous non-local computation of low T-depth quantum circuits*, [arXiv:1511.02839](https://arxiv.org/abs/1511.02839) (2016).
- M. Christandl, F. Leditzky, C. Majenz, G. Smith, F. Speelman, and M. Walter, *Asymptotic performance of port-based teleportation*, Commun. Math. Phys. **381**, 379–451 (2021), [arXiv:1809.10751](https://arxiv.org/abs/1809.10751).
- S. Yoshida, Y. Koizumi, M. Studziński, M. T. Quintino, and M. Murao, *One-to-One Correspondence between Deterministic Port-Based Teleportation and Unitary Estimation*, [arXiv:2408.11902](https://arxiv.org/abs/2408.11902) (2024).
- A. May, *Entanglement cost in non-local quantum computation*, [arXiv:2605.02840](https://arxiv.org/abs/2605.02840) (2026).
- I. M. Moreno-Cuadrado, C. Palazuelos, and D. Pérez-García, *Exponential lower bounds for low-degree strategies in position-based quantum cryptography*, [arXiv:2609.35592](https://arxiv.org/abs/2609.35592) (2026).
- M. Folkertsma, D. Grinko, G. Muuss, and F. Speelman, *Perfect non-local quantum computation is impossible*, [arXiv:2609.40228](https://arxiv.org/abs/2609.40228) (2026), and companion repository `https://github.com/fspeelman/NLQC`.
- A. Hasegawa and A. May, *Scrambling leads to entanglement cost in NLQC*, [arXiv:2611.23378](https://arxiv.org/abs/2611.23378) (2026).
- K. Bogner, *Linear entanglement suffices for $f$-routing*, [arXiv:2611.30947](https://arxiv.org/abs/2611.30947) (2026).
