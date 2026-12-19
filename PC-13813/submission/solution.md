# Complete Resolution of PC-13813: Conditional Sampling Hardness and Complexity-Transition Scaling Beyond Depolarizing Noise

## Executive Summary

We resolve **PC-13813** in full for both **general asymmetric single-qubit Pauli noise** and **non-unital amplitude damping** (as well as a broad class of general single-qubit CPTP channels, including generalized amplitude damping and rotated amplitude damping):

1. **Affirmative Extension of Conditional Sampling Hardness (Both Channels, Zero Extra Assumptions):**
   Under the exact same hypotheses as Go, Oh, and Jeong [arXiv:2607.20804, Theorem 3]—average-case $\#\mathrm{P}$-hardness of estimating the ideal all-zero output probability $p(C, 0^n)$ to additive error $\varepsilon_0 2^{-n}$ for inverse-polynomial $\varepsilon_0, \delta_0$ (Conjecture 1) and non-collapse of the polynomial hierarchy ($\mathrm{PH}$)—no polynomial-time classical sampler can approximately sample from noisy local Haar-random circuits over $\mathcal{H}_{\mathcal{A}_0}$ within inverse-polynomial total variation distance (TVD) at a prescribed noise strength $\gamma^*$ satisfying
   $$\gamma^* = O\!\left(\frac{\log n}{n d}\right)$$
   for **either** asymmetric Pauli noise $\mathcal{E}_{\gamma^*, \mathbf{w}}$ (for every probability vector $\mathbf{w} = (w_X, w_Y, w_Z)$ on the simplex) **or** non-unital amplitude damping $\mathcal{E}_{\mathrm{AD}, \gamma^*}$.

2. **Core Mechanism — Universal Randomized Segment-Twirling Reduction (Theorem 1):**
   Naive direct generalizations of the proof in arXiv:2607.20804 encounter three sharp structural obstructions:
   - *Obstruction A (Non-CP-divisibility of asymmetric Pauli channels):* Along fixed $\mathbf{w}$, $\mathcal{E}_{\gamma_1,\mathbf{w}}^{-1}\circ\mathcal{E}_{\gamma_2,\mathbf{w}}$ can fail to be completely positive (explicitly, for $\mathbf{w}=(\tfrac12,\tfrac12,0)$, its $Z$-component is $q_Z = -\frac{\gamma_1(\gamma_2-\gamma_1)}{2(1-\gamma_1)(1-2\gamma_1)} < 0$ for all $0<\gamma_1<\gamma_2<\tfrac12$).
   - *Obstruction B (Impossibility of single-site mixed-unitary monotonicity for amplitude damping):* Any single-site convex combination $\sum_i p_i \mathcal{V}_i\circ \mathcal{E}_{\mathrm{AD},\gamma_1}\circ\mathcal{U}_i$ with unital CPTP maps $\mathcal{U}_i,\mathcal{V}_i$ contracts the Bloch shift norm to $\|\mathbf{t}\|_2 \le \gamma_1 < \gamma_2$, making intra-family monotonicity $\gamma_1 \to \gamma_2$ strictly impossible via unitary randomization.
   - *Obstruction C (Loss of global monotonicity on $[0,1]$ for pure Pauli noise):* When $w_\alpha=1$ ($\alpha\in\{X,Y,Z\}$), exact mirror symmetry $\gamma \leftrightarrow 1-\gamma$ renders $1-\gamma^* = O(\log n/(nd))$ conditionally hard as well.

   We bypass all three obstructions simultaneously by constructing a **one-query, $O(nd)$-time classical randomized reduction** from uniform local depolarizing noisy RCS $\mathcal{D}_{\widetilde{\gamma}}$ to $\mathcal{E}$-noisy RCS on the *same* architecture $\mathcal{A}$ (with arbitrary idle runs and even zero-gate wires), with **zero blowup in TVD** (preserving uniform, average, and probabilistic TVD guarantees). By partitioning every qubit wire into maximal idle segments between gates and applying independent 12-element Clifford twirling (internal segments), preparation alignment + bit-flip padding (leading segments), and 4-element Pauli measurement twirling + classical bit-flip padding (trailing segments), any $\mathcal{E}$-sampler at $\gamma^*$ simulates $\mathcal{D}_{\widetilde{\gamma}}$ exactly at:
   - **Asymmetric Pauli noise** ($\gamma^* \in [0,\tfrac12]$): $\widetilde{\gamma}_{\mathrm{Pauli}}(\gamma^*, \mathbf{w}) = \max\!\big(\tfrac43,\, 2(1-w_Z)\big)\gamma^* \in [\tfrac43\gamma^*,\, 2\gamma^*]$.
   - **Amplitude damping** ($\gamma^* \in [0,1]$): $\widetilde{\gamma}_{\mathrm{AD}}(\gamma^*) = \gamma^*$ (exact identity; bulk twirl gives $\gamma_{\mathrm{bulk}}(1) = \tfrac23\gamma^* + O((\gamma^*)^2) \le \gamma^*$, leading segment is noiseless, trailing segment matches $\gamma^*$ identically).
   - **General single-qubit CPTP channel $\mathcal{E}$** with Bloch data $(M,\mathbf{t})$: any $\widetilde{\gamma}\in[0,1]$ satisfying $(1-\widetilde{\gamma})^{r_0} \le \|M^{r_0}\hat{z}+\mathbf{t}_{r_0}\|_2$, $(1-\widetilde{\gamma})^k \le \operatorname{Tr}(M^k)/3$, and $(1-\widetilde{\gamma})^r \le |(M^r)_{zz}|$ across all segment lengths. For channels with diagonalizable $M\succeq 0$ and $\mathbf{t}\parallel +\hat{z}$, this reduces to $\widetilde{\gamma}(\mathcal{E}) = \max\!\big(2(1-F_{\mathrm{avg}}(\mathcal{E})),\, 1 - M_{zz}\big)$, directly linking the weak-noise hardness scale to the single-qubit average gate infidelity $1 - F_{\mathrm{avg}}(\mathcal{E})$.

3. **Channel Dependence of the Complexity-Transition Scale (Sharp Unital vs. Non-Unital Dichotomy):**
   - **Asymmetric Pauli noise — Tight transition completely resolved:** On layered, regularly connected 2-qubit Haar-random architectures with $d=\Omega(\log n)$, the Haar-averaged purity excess is governed exactly by the isotropic second-moment contraction $\overline{\lambda^2}(\gamma,\mathbf{w}) = 1 - \tfrac43\gamma\big(2 - \gamma(1+\|\mathbf{w}\|_2^2)\big) = (1-\gamma_{\mathrm{2nd}})^2$, which is monotonically non-increasing in $\gamma_{\mathrm{2nd}}$. Pairing with Dalzell et al. [Commun. Math. Phys. 405, 78 (2024)] yields uniform-sampling simulability whenever $\gamma = \omega(\log n/(nd))$ (for $w_{\max}<1$, across all $\gamma\in(0,1]$) or $\min(\gamma,1-\gamma)=\omega(\log n/(nd))$ (for $w_{\max}=1$). Thus $\gamma=\Theta(\log n/(nd))$ (or $\min(\gamma,1-\gamma)=\Theta(\log n/(nd))$ when $w_{\max}=1$) is the **exact asymptotic complexity-transition scale** for every asymmetric Pauli channel.
   - **Non-unital amplitude damping — Hardness carries over at $\gamma=O(\log n/(nd))$, while simulability diverges qualitatively:** Although our hardness bound matches $\gamma=O(\log n/(nd))$ with exact constant $1$, trivial uniform sampling provably **fails** to achieve arbitrary inverse-polynomial TVD at any $\gamma = 1/\mathrm{poly}(n)$ (including $\gamma=\omega(\log n/(nd))$ for $d=\mathrm{poly}(n)$), because $\mathbb{E}_C[\mathrm{TVD}(\widetilde{p}_{\mathrm{AD}}, U)] \ge \max(\gamma/2,\, 1 - e^{-n\gamma^2/8})$ at *every* depth $d$. Meanwhile, the recent non-unital biased-cluster-expansion sampler of Pu et al. [arXiv:2612.01582] requires *constant* noise strength (strong-reset criterion $\theta<1$ in fixed dimension $D$, or $0.60\le\gamma<1$ for 1D Haar-random amplitude damping). Closing the intermediate amplitude-damping regime $\omega(\log n/(nd)) \le \gamma < o(1)$ therefore remains a genuine open distinction between unital and non-unital noisy RCS.

| Channel $\mathcal{E}_\gamma$ | Bulk Twirl Rate $\gamma_{\mathrm{bulk}}(1)$ | Uniform Reduction Rate $\widetilde{\gamma}$ | Conditional Hardness Scale | Matching Simulability (Layered, $d=\Omega(\log n)$) |
| :--- | :--- | :--- | :--- | :--- |
| Depolarizing $\mathcal{D}_\gamma$ (Go–Oh–Jeong) | $\gamma$ | $\gamma$ | $\gamma = O(\log n/(nd))$ | Uniform: $\gamma = \omega(\log n/(nd))$ |
| Asymmetric Pauli $\mathcal{E}_{\gamma,\mathbf{w}}$, $w_{\max}<1$ | $\tfrac43\gamma$ | $\max(\tfrac43, 2(1-w_Z))\gamma$ | $\gamma = O(\log n/(nd))$ | Uniform: $\gamma = \omega(\log n/(nd))$ (all $\gamma\in(0,1]$) |
| Pure Pauli $\mathcal{E}_{\gamma,\mathbf{e}_\alpha}$, $w_\alpha=1$ | $\tfrac43\gamma$ | $\max(\tfrac43, 2(1-w_Z))\gamma$ | $\min(\gamma,1-\gamma) = O(\log n/(nd))$ | Uniform: $\min(\gamma,1-\gamma) = \omega(\log n/(nd))$ |
| Amplitude damping $\mathcal{E}_{\mathrm{AD},\gamma}$ | $\tfrac{2-2\sqrt{1-\gamma}+\gamma}{3} \approx \tfrac23\gamma$ | $\gamma$ (exact, all $\gamma\in[0,1]$) | $\gamma = O(\log n/(nd))$ | Uniform fails ($\ge\max(\gamma/2,1-e^{-n\gamma^2/8})$); Pu et al.: constant $\gamma$ ($0.60\le\gamma<1$ in 1D) |
| GAD $\mathrm{GAD}_{\gamma,r_{\mathrm{th}}}$ ($r_{\mathrm{th}}\in[0,\tfrac12]$) | $\tfrac{2-2\sqrt{1-\gamma}+\gamma}{3} \approx \tfrac23\gamma$ | $\gamma$ (exact, all $\gamma\in[0,1]$) | $\gamma = O(\log n/(nd))$ | Pu et al.: strong-reset constant $\gamma$ ($\theta<1$, EB) |
| Rotated AD $\mathcal{N}_{\gamma,\phi}$ ($|\phi|\le\tfrac\pi2$) | $\tfrac{2-2\sqrt{1-\gamma}+\gamma}{3} \approx \tfrac23\gamma$ | $\gamma$ (exact, all $\gamma\in[0,1]$) | $\gamma = O(\log n/(nd))$ | Pu et al.: strong-reset constant $\gamma$ ($\theta<1$, non-EB) |

---

## 1. Formal Setup and Notation

### 1.1 Circuit Architectures, Haar Ensemble, and Noisy Circuits
Following Definitions 1–5 of Go, Oh, and Jeong [arXiv:2607.20804]:

- A **circuit architecture** $\mathcal{A} = \{A^{(n)}\}_{n\ge 1}$ specifies for each $n$ a depth-$d$ blueprint ($d = \mathsf{depth}_{\mathcal{A}}(n) \le \mathrm{poly}(n)$) consisting of $d$ unit-depth parallel layers of non-overlapping one- and two-qubit gates. Every qubit participates in at most one gate per layer (and may be idle in a layer). In [arXiv:2607.20804, Definition 1], every qubit experiences at least one gate; our twirling reduction works even without this restriction (handling zero-gate wires explicitly).
- The **local Haar-random ensemble** $\mathcal{H}_{\mathcal{A}}$ instantiates $C = U_d \cdots U_1$ on $A^{(n)}$ by drawing each one-qubit gate independently from the Haar measure on $\mathrm{U}(2)$ and each two-qubit gate independently from the Haar measure on $\mathrm{U}(4)$.
- For any single-qubit completely positive trace-preserving (CPTP) channel $\mathcal{E}$, the **noisy circuit channel** is
  $$\mathcal{N}_{C,\mathcal{E}} := \mathcal{E}^{\otimes n} \circ \mathcal{U}^{(d)} \circ \mathcal{E}^{\otimes n} \circ \cdots \circ \mathcal{U}^{(1)} \circ \mathcal{E}^{\otimes n},$$
  where $\mathcal{U}^{(t)}(\rho) = U_t \rho U_t^\dagger$ and noise acts independently on every qubit before layer $1$ and after every layer $t=1,\dots,d$, including at idle sites. Its output distribution in the computational basis $\{|x\rangle\}_{x\in\{0,1\}^n}$ is
  $$\widetilde{p}_{\mathcal{E}}(C, x) := \langle x | \mathcal{N}_{C,\mathcal{E}}(|0^n\rangle\langle 0^n|) | x \rangle.$$
  The ideal distribution is $p(C,x) := |\langle x | C | 0^n\rangle|^2$.

### 1.2 Noise Channels and Bloch/Pauli-Transfer Representation
Every single-qubit CPTP map $\mathcal{E}$ acts on a density operator $\rho = \tfrac12(I + \mathbf{r}\cdot\boldsymbol{\sigma})$, with $\boldsymbol{\sigma}=(X,Y,Z)$, as an affine map on the Bloch ball:
$$\mathcal{E}\!\left(\frac{I + \mathbf{r}\cdot\boldsymbol{\sigma}}{2}\right) = \frac{I + (M\mathbf{r} + \mathbf{t})\cdot\boldsymbol{\sigma}}{2}, \qquad M \in \mathbb{R}^{3\times 3},\; \mathbf{t} \in \mathbb{R}^3.$$
Equivalently, its $4\times 4$ Pauli Transfer Matrix (PTM) $R(\mathcal{E})_{ab} := \tfrac12\operatorname{Tr}[\sigma_a \mathcal{E}(\sigma_b)]$ ($\sigma_0=I,\sigma_1=X,\sigma_2=Y,\sigma_3=Z$) is
$$R(\mathcal{E}) = \begin{pmatrix} 1 & \mathbf{0}^T \\ \mathbf{t} & M \end{pmatrix}.$$
Iterating $\mathcal{E}$ $k$ times gives $R(\mathcal{E}^{\circ k}) = R(\mathcal{E})^k$ with Bloch matrix $M^k$ and shift vector $\mathbf{t}_k = (I_3 + M + \cdots + M^{k-1})\mathbf{t}$.

We treat the following channels:
1. **Depolarizing channel** (convention of [arXiv:2607.20804]):
   $$\mathcal{D}_p(\rho) = (1-p)\rho + p\frac{I}{2}\operatorname{Tr}(\rho) = \left(1-\frac{3}{4}p\right)\rho + \frac{p}{4}(X\rho X + Y\rho Y + Z\rho Z), \quad p\in[0,1],$$
   with $M = (1-p)I_3$, $\mathbf{t} = \mathbf{0}$.
2. **Asymmetric single-qubit Pauli noise** (convention of PC-13813):
   $$\mathcal{E}_{\gamma,\mathbf{w}}(\rho) = (1-\gamma)\rho + \gamma\big(w_X X\rho X + w_Y Y\rho Y + w_Z Z\rho Z\big), \quad \gamma\in[0,1],\; w_\alpha\ge 0,\; \sum_\alpha w_\alpha = 1,$$
   with $\mathbf{t}=\mathbf{0}$ and $M = \operatorname{diag}(\lambda_X,\lambda_Y,\lambda_Z)$ where $\lambda_\alpha = 1 - 2\gamma(1-w_\alpha)$. Note that symmetric Pauli noise $\mathbf{w}=(\tfrac13,\tfrac13,\tfrac13)$ with error probability $\gamma$ equals $\mathcal{D}_{\frac43\gamma}$.
3. **Zero-temperature amplitude damping**:
   $$\mathcal{E}_{\mathrm{AD},\gamma}(\rho) = K_0\rho K_0^\dagger + K_1\rho K_1^\dagger, \quad K_0 = \begin{pmatrix}1 & 0 \\ 0 & \sqrt{1-\gamma}\end{pmatrix},\; K_1 = \begin{pmatrix}0 & \sqrt{\gamma} \\ 0 & 0\end{pmatrix}, \quad \gamma\in[0,1],$$
   with $M = \operatorname{diag}(\sqrt{1-\gamma}, \sqrt{1-\gamma}, 1-\gamma)$ and $\mathbf{t} = (0,0,\gamma)^T$.
4. **Generalized amplitude damping** $\mathrm{GAD}_{\gamma,r_{\mathrm{th}}}$ ($r_{\mathrm{th}}\in[0,1]$): $M = \operatorname{diag}(\sqrt{1-\gamma},\sqrt{1-\gamma},1-\gamma)$, $\mathbf{t} = (0,0,\gamma(1-2r_{\mathrm{th}}))^T$.
5. **Rotated amplitude damping** $\mathcal{N}_{\gamma,\phi} = \operatorname{Ad}_{e^{-i\phi Y/2}}\circ \mathcal{E}_{\mathrm{AD},\gamma}\circ \operatorname{Ad}_{e^{i\phi Y/2}}$: $M_\phi = R_y(\phi)\operatorname{diag}(\sqrt{1-\gamma},\sqrt{1-\gamma},1-\gamma)R_y(\phi)^T$, $\mathbf{t}_\phi = \gamma(\sin\phi,0,\cos\phi)^T$.

### 1.3 Wire-Segment Decomposition of an Arbitrary Architecture
For any architecture $A^{(n)}$ of depth $d$ and any qubit wire $j \in \{1,\dots,n\}$, let
$$1 \le t_1(j) < t_2(j) < \cdots < t_{m_j}(j) \le d$$
be the layers in which wire $j$ participates in a one- or two-qubit gate.
- If $m_j = 0$, wire $j$ is a **zero-gate wire** completely decoupled from all other wires: its final state is the fixed single-qubit product marginal $\mathcal{E}^{\circ(d+1)}(|0\rangle\langle 0|)$.
- If $m_j \ge 1$, the $m_j$ gates partition the $d+1$ noise sites $\{(j,0),\dots,(j,d)\}$ on wire $j$ into $m_j + 1$ maximal contiguous **idle segments** (noise channels on wire $j$ commute past gates acting exclusively on other wires):
  1. **Leading segment** ($a=0$): length $r_0(j) := t_1(j) \ge 1$, applying $\mathcal{E}^{\circ r_0(j)}$ to $|0\rangle\langle 0|$ before gate $t_1(j)$.
  2. **Internal segments** ($a=1,\dots,m_j-1$): length $k_a(j) := t_{a+1}(j) - t_a(j) \ge 1$, applying $\mathcal{E}^{\circ k_a(j)}$ between gates $t_a(j)$ and $t_{a+1}(j)$.
  3. **Trailing segment** ($a=m_j$): length $r_{\mathrm{last}}(j) := d - t_{m_j}(j) + 1 \ge 1$, applying $\mathcal{E}^{\circ r_{\mathrm{last}}(j)}$ after gate $t_{m_j}(j)$ and immediately before the computational-basis measurement $\mathcal{M}_Z(\rho) = \sum_{x\in\{0,1\}} |x\rangle\langle x|\rho|x\rangle\langle x|$.

Notice $r_0(j) + \sum_{a=1}^{m_j-1} k_a(j) + r_{\mathrm{last}}(j) = d + 1$, so every noise site belongs to a unique segment.

---

## 2. Universal Randomized Segment-Twirling Reduction

We establish three exact single-qubit superoperator identities and combine them into a universal black-box reduction from uniform local depolarizing noisy RCS to $\mathcal{E}$-noisy RCS.

### 2.1 Three Exact Segment Twirling and Padding Lemmas

Let $T \subset \mathrm{Cl}_1$ be the 12-element chiral tetrahedral subgroup of the single-qubit Clifford group generated by the Pauli group $\{I,X,Y,Z\}$ and the cyclic axis-permutation gate $C_3 = SH = \frac{1}{\sqrt{2}}\begin{pmatrix}1 & 1 \\ i & -i\end{pmatrix}$ (which satisfies $C_3 X C_3^\dagger = Z$, $C_3 Z C_3^\dagger = Y$, $C_3 Y C_3^\dagger = X$ up to sign, and $C_3^3 \propto I$):
$$T := \{ C_3^r P : r \in \{0,1,2\},\; P \in \{I,X,Y,Z\} \}, \qquad |T| = 12.$$
(The full 24-element group $\mathrm{Cl}_1$ gives the identical average.)

**Lemma 1 (Internal Segment Clifford Twirl and Pauli Padding).**
*Let $\mathcal{E}$ be any single-qubit CPTP map with Bloch data $(M,\mathbf{t})$, and let $k\ge 1$. Define*
$$s_{\mathrm{bulk}}(k) := \frac{\operatorname{Tr}(M^k)}{3} \in \left[-\frac{1}{3}, 1\right].$$
*Then:*
1. *(Exact depolarizing twirl)* $\frac{1}{|T|}\sum_{V\in T} \operatorname{Ad}_{V^\dagger}\circ\mathcal{E}^{\circ k}\circ\operatorname{Ad}_V = \mathcal{D}_{1-s_{\mathrm{bulk}}(k)}$.
2. *(Exact padding)* *For any $\widetilde{\gamma}\in[0,1]$ such that $(1-\widetilde{\gamma})^k \le s_{\mathrm{bulk}}(k)$, set $\gamma_{\mathrm{pad}}(k) := 1 - \frac{(1-\widetilde{\gamma})^k}{s_{\mathrm{bulk}}(k)} \in [0,1]$ (or $0$ if $s_{\mathrm{bulk}}(k)=(1-\widetilde{\gamma})^k=0$), and draw $P\in\{I,X,Y,Z\}$ independently with $q(I)=1-\tfrac34\gamma_{\mathrm{pad}}(k)$, $q(X)=q(Y)=q(Z)=\tfrac14\gamma_{\mathrm{pad}}(k)$. Then*
   $$\mathbb{E}_{V\sim\mathrm{Unif}(T),\, P\sim q}\!\left[\operatorname{Ad}_{V^\dagger}\circ\mathcal{E}^{\circ k}\circ\operatorname{Ad}_{VP}\right] = \mathcal{D}_{\widetilde{\gamma}}^{\circ k}.$$

*Proof.* Averaging $\operatorname{Ad}_{P^\dagger}\circ\mathcal{E}^{\circ k}\circ\operatorname{Ad}_P$ over $P\in\{I,X,Y,Z\}$ annihilates the shift vector $\mathbf{t}_k$ (since each $\sigma_\alpha$ flips sign under two Paulis and stays fixed under two) and annihilates all off-diagonal entries of $M^k$, leaving $\operatorname{diag}((M^k)_{xx},(M^k)_{yy},(M^k)_{zz})$. Subsequently averaging over $\{I, C_3, C_3^2\}$ cyclically permutes the three diagonal entries, yielding $\frac{\operatorname{Tr}(M^k)}{3} I_3 = s_{\mathrm{bulk}}(k) I_3$. Since the average of CPTP maps is CPTP, $s_{\mathrm{bulk}}(k)\in[-\tfrac13,1]$ holds automatically. Finally, $\operatorname{Ad}_{VP}=\operatorname{Ad}_V\circ\operatorname{Ad}_P$ and independence of $V$ and $P$ give $\mathcal{D}_{1-s_{\mathrm{bulk}}(k)}\circ \mathcal{D}_{\gamma_{\mathrm{pad}}(k)} = \mathcal{D}_{1 - s_{\mathrm{bulk}}(k)(1-\gamma_{\mathrm{pad}}(k))} = \mathcal{D}_{1-(1-\widetilde{\gamma})^k} = \mathcal{D}_{\widetilde{\gamma}}^{\circ k}$. $\square$

*Remark (Average Gate Fidelity Identity).* For $k=1$, the entanglement fidelity is $F_{\mathrm{ent}}(\mathcal{E}) = \tfrac{1+\operatorname{Tr}(M)}{4}$ and the average gate fidelity is $F_{\mathrm{avg}}(\mathcal{E}) = \tfrac{2F_{\mathrm{ent}}(\mathcal{E})+1}{3} = \tfrac{3+\operatorname{Tr}(M)}{6}$, so
$$\gamma_{\mathrm{bulk}}(1) := 1 - s_{\mathrm{bulk}}(1) = 1 - \frac{\operatorname{Tr}(M)}{3} = \frac{4}{3}\big(1 - F_{\mathrm{ent}}(\mathcal{E})\big) = 2\big(1 - F_{\mathrm{avg}}(\mathcal{E})\big).$$

**Lemma 2 (Leading Segment State Alignment and Bit-Flip Padding).**
*For $r_0\ge 1$, let $\mathbf{v}_{r_0} := M^{r_0}\hat{z} + \mathbf{t}_{r_0}$ be the Bloch vector of $\mathcal{E}^{\circ r_0}(|0\rangle\langle 0|)$, and let $s_{\mathrm{in}}(r_0) := \|\mathbf{v}_{r_0}\|_2 \in [0,1]$. Let $W_0 \in \mathrm{SU}(2)$ be a deterministic rotation mapping $\mathbf{v}_{r_0}$ to $s_{\mathrm{in}}(r_0)\hat{z}$ (when $\mathbf{v}_{r_0}$ lies along $+\hat{z}$, $W_0=I$). For any $\widetilde{\gamma}\in[0,1]$ satisfying $(1-\widetilde{\gamma})^{r_0}\le s_{\mathrm{in}}(r_0)$, set $p_{\mathrm{in}}(r_0) := \tfrac12\big(1 - \tfrac{(1-\widetilde{\gamma})^{r_0}}{s_{\mathrm{in}}(r_0)}\big)\in[0,\tfrac12]$ (or $\tfrac12$ if $s_{\mathrm{in}}(r_0)=(1-\widetilde{\gamma})^{r_0}=0$), and draw $a\sim\mathrm{Bernoulli}(p_{\mathrm{in}}(r_0))$. Then*
$$\mathbb{E}_a\!\left[\operatorname{Ad}_{X^a W_0}\!\left(\mathcal{E}^{\circ r_0}(|0\rangle\langle 0|)\right)\right] = \mathcal{D}_{\widetilde{\gamma}}^{\circ r_0}(|0\rangle\langle 0|).$$

*Proof.* By construction, $\operatorname{Ad}_{W_0}(\mathcal{E}^{\circ r_0}(|0\rangle\langle 0|)) = \tfrac12(I + s_{\mathrm{in}}(r_0) Z)$. Applying $\operatorname{Ad}_{X^a}$ multiplies $Z$ by $(-1)^a$, whose expectation is $1-2p_{\mathrm{in}}(r_0) = (1-\widetilde{\gamma})^{r_0}/s_{\mathrm{in}}(r_0)$, producing $\tfrac12(I + (1-\widetilde{\gamma})^{r_0}Z) = \mathcal{D}_{\widetilde{\gamma}}^{\circ r_0}(|0\rangle\langle 0|)$. $\square$

**Lemma 3 (Trailing Segment Pauli Measurement Twirl and Classical Bit-Flip Padding).**
*For $r\ge 1$, let $s_{\mathrm{out}}(r) := |(M^r)_{zz}| \in [0,1]$, and let $\sigma := \mathbf{1}[(M^r)_{zz} < 0]\in\{0,1\}$. Draw $(b,c)\sim\mathrm{Unif}(\{0,1\}^2)$ independently. Then as exact single-qubit superoperators:*
$$\mathbb{E}_{b,c\in\{0,1\}}\!\left[\operatorname{Ad}_{X^{b\oplus\sigma}} \circ \mathcal{M}_Z \circ \mathcal{E}^{\circ r} \circ \operatorname{Ad}_{Z^c X^b}\right] = \mathcal{M}_Z \circ \mathcal{D}_{1 - s_{\mathrm{out}}(r)}.$$
*Moreover, for any $\widetilde{\gamma}\in[0,1]$ satisfying $(1-\widetilde{\gamma})^r \le s_{\mathrm{out}}(r)$, drawing an independent bit $f\sim\mathrm{Bernoulli}(p_{\mathrm{out}}(r))$ with $p_{\mathrm{out}}(r) := \tfrac12\big(1 - \tfrac{(1-\widetilde{\gamma})^r}{s_{\mathrm{out}}(r)}\big)\in[0,\tfrac12]$ and applying $\operatorname{Ad}_{X^f}$ after $\mathcal{M}_Z$ (i.e., XORing the classical measurement outcome by $b\oplus\sigma\oplus f$) yields*
$$\mathbb{E}_{b,c,f}\!\left[\operatorname{Ad}_{X^{b\oplus\sigma\oplus f}} \circ \mathcal{M}_Z \circ \mathcal{E}^{\circ r} \circ \operatorname{Ad}_{Z^c X^b}\right] = \mathcal{M}_Z \circ \mathcal{D}_{\widetilde{\gamma}}^{\circ r}.$$

*Proof.* We verify the first identity on the full Pauli basis $\{I,X,Y,Z\}$ (which proves it on arbitrary $n$-qubit entangled states by linearity and tensoring with $\mathrm{id}$ on all other wires). Note $\mathcal{M}_Z(I)=I$, $\mathcal{M}_Z(Z)=Z$, $\mathcal{M}_Z(X)=\mathcal{M}_Z(Y)=0$, and $\operatorname{Ad}_{X^u}(Z)=(-1)^u Z$:
- On $I$: $\operatorname{Ad}_{Z^c X^b}(I)=I \xrightarrow{\mathcal{M}_Z\circ\mathcal{E}^{\circ r}} I + t_{r,z} Z \xrightarrow{\operatorname{Ad}_{X^{b\oplus\sigma}}} I + (-1)^{b\oplus\sigma} t_{r,z} Z$; averaging over $b\in\{0,1\}$ cancels $t_{r,z} Z$, leaving $I$.
- On $X$: $Z^c X^b X X^b Z^c = (-1)^c X \xrightarrow{\mathcal{M}_Z\circ\mathcal{E}^{\circ r}} (-1)^c (M^r)_{zx} Z \xrightarrow{\operatorname{Ad}_{X^{b\oplus\sigma}}} (-1)^{b+c+\sigma} (M^r)_{zx} Z$; averaging over $(b,c)$ yields $0$.
- On $Y$: $Z^c X^b Y X^b Z^c = (-1)^{b+c} Y \xrightarrow{\mathcal{M}_Z\circ\mathcal{E}^{\circ r}} (-1)^{b+c} (M^r)_{zy} Z \xrightarrow{\operatorname{Ad}_{X^{b\oplus\sigma}}} (-1)^{c+\sigma} (M^r)_{zy} Z$; averaging over $c$ yields $0$.
- On $Z$: $Z^c X^b Z X^b Z^c = (-1)^b Z \xrightarrow{\mathcal{M}_Z\circ\mathcal{E}^{\circ r}} (-1)^b (M^r)_{zz} Z \xrightarrow{\operatorname{Ad}_{X^{b\oplus\sigma}}} (-1)^\sigma (M^r)_{zz} Z = |(M^r)_{zz}| Z = s_{\mathrm{out}}(r) Z$.

Thus the superoperator equals $\mathcal{M}_Z \circ \mathcal{D}_{1-s_{\mathrm{out}}(r)}$ identically. Composing on the left with $\mathbb{E}_f[\operatorname{Ad}_{X^f}]$ multiplies $Z$ by $1-2p_{\mathrm{out}}(r) = (1-\widetilde{\gamma})^r / s_{\mathrm{out}}(r)$ while preserving $I$, yielding $\mathcal{M}_Z\circ\mathcal{D}_{\widetilde{\gamma}}^{\circ r}$. $\square$

### 2.2 Main Reduction Theorem

**Theorem 1 (Universal Randomized Segment-Twirling Reduction).**
*Let $\mathcal{A}$ be any $n$-qubit depth-$d$ circuit architecture ($d\le\mathrm{poly}(n)$), let $\mathcal{E}$ be any single-qubit CPTP channel with Bloch data $(M,\mathbf{t})$, and suppose $\widetilde{\gamma}\in[0,1]$ satisfies*
$$(1-\widetilde{\gamma})^{r_0} \le s_{\mathrm{in}}(r_0), \qquad (1-\widetilde{\gamma})^k \le s_{\mathrm{bulk}}(k), \qquad (1-\widetilde{\gamma})^r \le s_{\mathrm{out}}(r) \tag{1}$$
*for all leading lengths $r_0$, internal lengths $k$, and trailing lengths $r$ occurring on active wires of $A^{(n)}$. Then, given oracle access to a polynomial-time classical sampler $\mathcal{S}_{\mathcal{E}}$ for $\mathcal{E}$-noisy RCS over $\mathcal{H}_{\mathcal{A}}$ within TVD $\beta$, there exists a randomized classical algorithm running in $O(nd)$ time with a single query to $\mathcal{S}_{\mathcal{E}}$ that samples from $\mathcal{D}_{\widetilde{\gamma}}$-noisy RCS over $\mathcal{H}_{\mathcal{A}}$ within:*
- *the exact same uniform TVD $\beta$ (if $\mathcal{S}_{\mathcal{E}}$ has uniform TVD $\le \beta$),*
- *the exact same average TVD $\beta$ (if $\mathcal{S}_{\mathcal{E}}$ has average TVD $\le \beta$ over $C\sim\mathcal{H}_{\mathcal{A}}$),*
- *TVD $\beta+\eta$ with probability at least $1-\xi/\eta$ over $C\sim\mathcal{H}_{\mathcal{A}}$ for any $\eta>0$, e.g. $(\beta+\sqrt{\xi}, 1-\sqrt{\xi})$ (if $\mathcal{S}_{\mathcal{E}}$ has TVD $\le \beta$ with probability $\ge 1-\xi$).*

*Proof.* Given $C\sim\mathcal{H}_{\mathcal{A}}$, let $\omega$ denote the tuple of mutually independent classical random variables drawn across all active wires $j$ ($m_j\ge 1$):
- Leading segment of wire $j$: $a_j \sim \mathrm{Bernoulli}(p_{\mathrm{in}}(r_0(j)))$; multiply gate $t_1(j)$ on the **right** (on wire $j$) by $X^{a_j} W_{0,j}$.
- Internal segment $a\in\{1,\dots,m_j-1\}$ of wire $j$: $V_{j,a}\sim\mathrm{Unif}(T)$ and $P_{j,a}\sim q_{\gamma_{\mathrm{pad}}(k_a(j))}$; multiply gate $t_a(j)$ on the **left** (wire $j$) by $V_{j,a} P_{j,a}$, and multiply gate $t_{a+1}(j)$ on the **right** (wire $j$) by $V_{j,a}^\dagger$.
- Trailing segment of wire $j$: $(b_j,c_j)\sim\mathrm{Unif}(\{0,1\}^2)$ and $f_j\sim\mathrm{Bernoulli}(p_{\mathrm{out}}(r_{\mathrm{last}}(j)))$; multiply gate $t_{m_j}(j)$ on the **left** (wire $j$) by $Z^{c_j} X^{b_j}$, and define the classical post-processing flip bit $h_j(\omega) := b_j \oplus \sigma_j \oplus f_j$.

Let $C_\omega$ denote the resulting circuit (preserving the exact architecture $A^{(n)}$). Query $\mathcal{S}_{\mathcal{E}}$ once on $C_\omega$ to obtain $y\in\{0,1\}^n$. Output $x\in\{0,1\}^n$ where $x_j = y_j \oplus h_j(\omega)$ on active wires, and on any zero-gate wire $j$ ($m_j=0$), discard $y_j$ and draw $x_j$ independently from the exact Bernoulli distribution $\langle x_j|\mathcal{D}_{\widetilde{\gamma}}^{\circ(d+1)}(|0\rangle\langle 0|)|x_j\rangle$.

We verify three properties:
1. **Exact Haar invariance:** Every gate $G\in C$ (1-qubit or 2-qubit) is modified by $G \mapsto L_G(\omega)\, G\, R_G(\omega)$ where $L_G(\omega)$ and $R_G(\omega)$ are tensor products of local unitaries determined by $\omega$. Since the Haar measures on $\mathrm{U}(2)$ and $\mathrm{U}(4)$ are bi-invariant under unitary multiplication and gates are independent, $C_\omega \stackrel{d}{=} C \sim \mathcal{H}_{\mathcal{A}}$ for every fixed realization $\omega$.
2. **Exact distribution identity for every fixed circuit $C$:** Because all segment random variables are mutually independent and channel composition is multilinear in each segment's superoperator, Lemmas 1–3 imply that for every deterministic circuit $C$, the classical post-processing $\Phi_\omega$ (XORing active wires by $h_j(\omega)$ and replacing zero-gate wires by their exact depolarizing marginals) satisfies
   $$\mathbb{E}_\omega\!\left[ (\Phi_\omega \widetilde{p}_{\mathcal{E}}(C_\omega, \cdot))(x) \right] = \widetilde{p}_{\mathcal{D}_{\widetilde{\gamma}}}(C, x) \qquad \forall x \in \{0,1\}^n.$$
3. **Zero TVD blowup:** Let $\bar{p}_{\mathcal{E}}(C_\omega,\cdot)$ be the distribution produced by $\mathcal{S}_{\mathcal{E}}$ on $C_\omega$. The output distribution of our reduction is $\bar{p}_{\mathrm{out}}(C,\cdot) = \mathbb{E}_\omega[\Phi_\omega \bar{p}_{\mathcal{E}}(C_\omega,\cdot)]$. By convexity of TVD and the data-processing inequality for the stochastic map $\Phi_\omega$ (bijection on active wires, marginalization + independent exact product on zero-gate wires),
   $$\mathrm{TVD}\!\left(\bar{p}_{\mathrm{out}}(C,\cdot),\, \widetilde{p}_{\mathcal{D}_{\widetilde{\gamma}}}(C,\cdot)\right) \le \mathbb{E}_\omega\!\left[\mathrm{TVD}\!\left(\Phi_\omega \bar{p}_{\mathcal{E}}(C_\omega,\cdot),\, \Phi_\omega \widetilde{p}_{\mathcal{E}}(C_\omega,\cdot)\right)\right] \le \mathbb{E}_\omega\!\left[\mathrm{TVD}\!\left(\bar{p}_{\mathcal{E}}(C_\omega,\cdot),\, \widetilde{p}_{\mathcal{E}}(C_\omega,\cdot)\right)\right].$$
   Taking the worst case over $C$ gives uniform TVD $\le \beta$; taking $\mathbb{E}_{C\sim\mathcal{H}_{\mathcal{A}}}$ and using $C_\omega \stackrel{d}{=} C$ gives average TVD $\le \beta$; for a probabilistic sampler failing on at most a $\xi$ fraction of circuits, Markov's inequality on $f(C):=\Pr_\omega[\mathrm{TVD}(C_\omega)>\beta]$ (which has $\mathbb{E}_C[f(C)]\le\xi$) gives TVD $\le \beta + \eta$ on at least a $1-\xi/\eta$ fraction of circuits. Finally, computing segment parameters and updating at most $nd$ gates takes $O(nd)$ arithmetic operations and one query to $\mathcal{S}_{\mathcal{E}}$. $\square$

---

## 3. Conditional Sampling Hardness for Asymmetric Pauli, Amplitude-Damping, and General CPTP Channels

Combining Theorem 1 with Theorem 3 of Go, Oh, and Jeong [arXiv:2607.20804]—which proves that under Conjecture 1 and non-collapse of $\mathrm{PH}$, no polynomial-time classical sampler can simulate $\mathcal{D}_{\widetilde{\gamma}}$-noisy RCS over $\mathcal{H}_{\mathcal{A}_0}$ within inverse-polynomial TVD whenever $\widetilde{\gamma} = O(\log n / (nd))$—immediately resolves the conditional hardness question for all channels satisfying Eq. (1).

### 3.1 Asymmetric Single-Qubit Pauli Noise

**Theorem 2 (Conditional Sampling Hardness for Asymmetric Pauli Noise).**
*Let $\mathcal{A}_0$ be any circuit architecture satisfying Conjecture 1 of [arXiv:2607.20804], with depth $d = \mathsf{depth}_{\mathcal{A}_0}(n)$. Let $\mathbf{w} = (w_X, w_Y, w_Z)$ be any probability vector ($w_\alpha \ge 0$, $\sum_\alpha w_\alpha = 1$). Then, unless $\mathrm{PH}$ collapses to a finite level, no polynomial-time classical sampler can simulate noisy RCS over $\mathcal{H}_{\mathcal{A}_0}$ under $\mathcal{E}_{\gamma^*,\mathbf{w}}$ within inverse-polynomial TVD whenever*
$$\gamma^* = O\!\left(\frac{\log n}{n d}\right).$$
*More precisely, for every $\gamma^* \in [0,\tfrac12]$, Theorem 1 reduces $\mathcal{D}_{\widetilde{\gamma}}$ to $\mathcal{E}_{\gamma^*,\mathbf{w}}$ with exact effective depolarizing strength*
$$\widetilde{\gamma}_{\mathrm{Pauli}}(\gamma^*,\mathbf{w}) := \max\!\left(\frac{4}{3},\; 2(1-w_Z)\right)\gamma^* \in \left[\frac{4}{3}\gamma^*,\; 2\gamma^*\right].$$
*Moreover, for pure Pauli noise ($w_\alpha = 1$ for some $\alpha\in\{X,Y,Z\}$), the same conditional hardness holds in the strong-error mirror regime $1 - \gamma^* = O(\log n / (nd))$.*

*Proof.* For $\mathcal{E}_{\gamma^*,\mathbf{w}}$ with $\gamma^* \in [0,\tfrac12]$, the Pauli eigenvalues $\lambda_\alpha = 1 - 2\gamma^*(1-w_\alpha)$ satisfy $\lambda_\alpha \in [0,1]$ for all $\alpha\in\{X,Y,Z\}$, with arithmetic mean
$$\frac{\lambda_X + \lambda_Y + \lambda_Z}{3} = 1 - \frac{2\gamma^*}{3}\big(3 - (w_X + w_Y + w_Z)\big) = 1 - \frac{4}{3}\gamma^*.$$
We check Eq. (1) for $\widetilde{\gamma} = \widetilde{\gamma}_{\mathrm{Pauli}}(\gamma^*,\mathbf{w}) \le 2\gamma^* \le 1$:
1. **Internal segments ($k\ge 1$):** Because $x \mapsto x^k$ is convex on $[0,\infty)$ and $\lambda_\alpha \ge 0$, Jensen's inequality gives
   $$s_{\mathrm{bulk}}(k) = \frac{\lambda_X^k + \lambda_Y^k + \lambda_Z^k}{3} \ge \left(\frac{\lambda_X + \lambda_Y + \lambda_Z}{3}\right)^k = \left(1 - \frac{4}{3}\gamma^*\right)^k \ge (1 - \widetilde{\gamma})^k.$$
2. **Leading and trailing segments ($r_0, r \ge 1$):** Since $\mathbf{t}=\mathbf{0}$ and $M=\operatorname{diag}(\lambda_X,\lambda_Y,\lambda_Z)$ with $\lambda_Z = 1 - 2(1-w_Z)\gamma^* \ge 0$,
   $$s_{\mathrm{in}}(r_0) = \lambda_Z^{r_0} \ge (1-\widetilde{\gamma})^{r_0}, \qquad s_{\mathrm{out}}(r) = \lambda_Z^r \ge (1-\widetilde{\gamma})^r.$$

Thus Eq. (1) holds for all segment lengths simultaneously, so Theorem 1 and [arXiv:2607.20804, Theorem 3] yield hardness whenever $\widetilde{\gamma} = O(\log n/(nd))$, i.e., $\gamma^* = O(\log n/(nd))$.

For the mirror regime when $w_\alpha = 1$ ($\mathbf{w}=\mathbf{e}_\alpha$), observe that $\mathcal{E}_{1-\gamma,\mathbf{e}_\alpha} = \operatorname{Ad}_{\sigma_\alpha}\circ \mathcal{E}_{\gamma,\mathbf{e}_\alpha}$, where $\operatorname{Ad}_{\sigma_\alpha}$ commutes with $\mathcal{E}_{\gamma,\mathbf{e}_\alpha}$ and satisfies $\operatorname{Ad}_{\sigma_\alpha}^2 = \mathrm{id}$. Hence on any segment of length $L$, $\mathcal{E}_{1-\gamma,\mathbf{e}_\alpha}^{\circ L} = \operatorname{Ad}_{\sigma_\alpha^{L\bmod 2}} \circ \mathcal{E}_{\gamma,\mathbf{e}_\alpha}^{\circ L}$. On every odd-length internal segment we absorb $\sigma_\alpha$ into an adjacent Haar-random gate; on an odd-length leading segment, $\sigma_\alpha|0\rangle\langle 0|\sigma_\alpha$ equals $|0\rangle\langle 0|$ (if $\alpha=Z$) or $X|0\rangle\langle 0|X$ (if $\alpha\in\{X,Y\}$, absorbing $X$ into the first gate); on an odd-length trailing segment, $\mathcal{M}_Z\circ\operatorname{Ad}_Z=\mathcal{M}_Z$ while $\mathcal{M}_Z\circ\operatorname{Ad}_{X\text{ or }Y} = \operatorname{Ad}_X\circ\mathcal{M}_Z$ (compensated by flipping the classical output bit). This defines an exact deterministic bijection between circuits under $\mathcal{E}_{\gamma,\mathbf{e}_\alpha}$ and $\mathcal{E}_{1-\gamma,\mathbf{e}_\alpha}$ preserving $\mathcal{H}_{\mathcal{A}}$ and TVD identically, so $1-\gamma^* = O(\log n/(nd))$ inherits the exact same hardness. $\square$

*Remark (Constant-Factor Tightness).* Notice that for $w_Z \ge \tfrac13$ (including symmetric Pauli noise $w_Z=\tfrac13$ and pure dephasing $w_Z=1$), $\widetilde{\gamma}_{\mathrm{Pauli}}(\gamma^*,\mathbf{w}) = \tfrac43\gamma^*$, matching the depolarizing convention $\gamma_{\mathrm{dep}} = \tfrac43\gamma_{\mathrm{err}}$ with exact constant $1$. Even for $w_Z < \tfrac13$ (e.g., pure bit-flip $w_X=1$), the boundary factor $2(1-w_Z)\in(\tfrac43,2]$ changes the uniform reduction constant by at most $3/2$, while all $n(d-1)$ bulk sites still twirl to the $\mathbf{w}$-independent rate $\tfrac43\gamma^*$.

### 3.2 Non-Unital Amplitude Damping (and GAD / Rotated AD)

**Theorem 3 (Conditional Sampling Hardness for Non-Unital Amplitude Damping).**
*Let $\mathcal{A}_0$ be any circuit architecture satisfying Conjecture 1 of [arXiv:2607.20804], with depth $d = \mathsf{depth}_{\mathcal{A}_0}(n)$. For every $\gamma^* \in [0,1]$, Theorem 1 reduces uniform local depolarizing noisy RCS $\mathcal{D}_{\gamma^*}$ to amplitude-damping noisy RCS $\mathcal{E}_{\mathrm{AD},\gamma^*}$ over $\mathcal{H}_{\mathcal{A}_0}$ at the exact same strength $\widetilde{\gamma}_{\mathrm{AD}}(\gamma^*) = \gamma^*$ with zero TVD blowup. Consequently, unless $\mathrm{PH}$ collapses to a finite level, no polynomial-time classical sampler can simulate amplitude-damping noisy RCS over $\mathcal{H}_{\mathcal{A}_0}$ within inverse-polynomial TVD whenever*
$$\gamma^* = O\!\left(\frac{\log n}{n d}\right).$$

*Proof.* For $\mathcal{E}_{\mathrm{AD},\gamma^*}$ ($\gamma^*\in[0,1]$), $M = \operatorname{diag}(\sqrt{1-\gamma^*},\sqrt{1-\gamma^*},1-\gamma^*)$ and $\mathbf{t}=(0,0,\gamma^*)^T$. Checking Eq. (1) with $\widetilde{\gamma} = \gamma^*$:
1. **Leading segments ($r_0\ge 1$):** Since $\mathcal{E}_{\mathrm{AD},\gamma^*}(|0\rangle\langle 0|) = |0\rangle\langle 0|$, $\mathbf{v}_{r_0} = \hat{z}$ and $s_{\mathrm{in}}(r_0) = 1 \ge (1-\gamma^*)^{r_0}$ (with $W_0=I$).
2. **Internal segments ($k\ge 1$):** Since $0\le 1-\gamma^*\le 1$ implies $(1-\gamma^*)^{k/2} \ge (1-\gamma^*)^k$,
   $$s_{\mathrm{bulk}}(k) = \frac{2(1-\gamma^*)^{k/2} + (1-\gamma^*)^k}{3} \ge (1-\gamma^*)^k.$$
   (For $k=1$, $1 - s_{\mathrm{bulk}}(1) = \frac{2-2\sqrt{1-\gamma^*}+\gamma^*}{3} = \tfrac23\gamma^* + \tfrac{1}{12}(\gamma^*)^2 + O((\gamma^*)^3) \le \gamma^*$.)
3. **Trailing segments ($r\ge 1$):** $s_{\mathrm{out}}(r) = (M^r)_{zz} = (1-\gamma^*)^r$ (exact equality; zero classical padding needed!).

Thus Eq. (1) holds for all $\gamma^*\in[0,1]$ and all segment lengths $r_0,k,r\ge 1$. Theorem 1 and [arXiv:2607.20804, Theorem 3] immediately give the theorem. $\square$

**Corollary 1 (Generalized Amplitude Damping, Rotated Amplitude Damping, and General CPTP Channels).**
*Under the same hypotheses (Conjecture 1 and non-collapse of $\mathrm{PH}$), conditional sampling hardness within inverse-polynomial TVD at $\gamma^* = O(\log n/(nd))$ also holds for:*
1. ***Generalized amplitude damping*** $\mathrm{GAD}_{\gamma^*, r_{\mathrm{th}}}$: for every $r_{\mathrm{th}} \in [0,\tfrac12]$ and $\gamma^*\in[0,1]$, Eq. (1) holds with $\widetilde{\gamma} = \gamma^*$ identically (since $s_{\mathrm{in}}(r_0) = (1-\gamma^*)^{r_0} + (1-(1-\gamma^*)^{r_0})(1-2r_{\mathrm{th}}) \ge (1-\gamma^*)^{r_0}$, while $s_{\mathrm{bulk}}(k)$ and $s_{\mathrm{out}}(r)$ coincide with $\mathcal{E}_{\mathrm{AD},\gamma^*}$). For $r_{\mathrm{th}}\in(\tfrac12,1]$ in the weak-noise regime $\gamma^* d \le \tfrac14$, $v_{r_0,z} \ge 1 - 2r_0\gamma^* \ge (1-3\gamma^*)^{r_0}$, giving $\widetilde{\gamma} = 3\gamma^*$ and the same scale $\gamma^* = O(\log n/(nd))$.
2. ***Rotated amplitude damping*** $\mathcal{N}_{\gamma^*,\phi}$ (studied in Pu et al. [arXiv:2612.01582]): for every $|\phi|\le\tfrac\pi2$ ($\cos\phi\ge 0$) and $\gamma^*\in[0,1]$, setting $q:=(1-\gamma^*)^{r_0}$ and $u:=\cos\phi\in[0,1]$ gives the exact identities
   $$s_{\mathrm{bulk}}(k) = \frac{2(1-\gamma^*)^{k/2}+(1-\gamma^*)^k}{3} \ge (1-\gamma^*)^k, \qquad s_{\mathrm{out}}(r) = (1-\gamma^*)^{r/2}\sin^2\phi + (1-\gamma^*)^r\cos^2\phi \ge (1-\gamma^*)^r,$$
   $$s_{\mathrm{in}}(r_0)^2 = 1 - (1-u)^2 q(1-q) = q^2 + (1-q)\big(1 + u(2-u)q\big) \ge q^2 = (1-\gamma^*)^{2r_0},$$
   so Eq. (1) holds with $\widetilde{\gamma} = \gamma^*$ identically (and for $\cos\phi < 0$ in the weak-noise regime $\gamma^* d \le \tfrac14$, $\widetilde{\gamma} = O(\gamma^*)$ again yields $\gamma^* = O(\log n/(nd))$).
3. ***General parametric CPTP channel families $\mathcal{E}_\gamma$ with $\mathcal{E}_0=\mathrm{id}$:*** Whenever $M(\gamma)$ is diagonalizable with real eigenvalues in $[0,1]$ and $\mathbf{t}(\gamma)=c(\gamma)\hat{z}$ ($c(\gamma)\ge 0$), Jensen's inequality gives Eq. (1) for all segment lengths with
   $$\widetilde{\gamma}(\mathcal{E}_\gamma) = \max\!\left(1 - \frac{\operatorname{Tr}(M(\gamma))}{3},\; 1 - M_{zz}(\gamma)\right) = \max\!\left(2\big(1 - F_{\mathrm{avg}}(\mathcal{E}_\gamma)\big),\; 1 - M_{zz}(\gamma)\right).$$
   Thus the weak-noise hardness scale is governed directly by $\widetilde{\gamma}(\mathcal{E}_\gamma) = O(\log n/(nd))$. For stochastic/dissipative channels with $1-F_{\mathrm{avg}}(\mathcal{E}_\gamma) = \Theta(\gamma)$ (Pauli, AD, GAD), this gives $\gamma = O(\log n/(nd))$. For a coherent unitary over-rotation of angle $\theta$ treated as uncalibrated noise, $1 - F_{\mathrm{avg}} = \Theta(\theta^2)$ yields $\theta = O(\sqrt{\log n/(nd)})$ (while known fixed coherent errors can be absorbed directly into Haar gates for all $\theta$).

---

## 4. Structural Obstructions to Naive Extensions (and Pauli-Invariant Alternatives)

To understand why the Segment-Twirling Reduction of Section 2 is structurally essential—rather than merely an algebraic shortcut—we document the exact obstructions encountered when attempting to extend Go, Oh, and Jeong's monotonicity and Stockmeyer arguments directly within the asymmetric Pauli or amplitude-damping families.

### 4.1 Obstruction A: Non-CP-Divisibility of Asymmetric Pauli Noise
In [arXiv:2607.20804, Theorem 2], fixed-noise hardness at $\gamma^*$ is proved by showing $\mathcal{D}_{\gamma_2} = \mathcal{D}_{\gamma_1}\circ\mathcal{D}_{\gamma_{\mathrm{add}}}$ for all $0\le\gamma_1\le\gamma_2\le 1$, so a $\gamma_1$-sampler simulates any larger $\gamma_2$. For asymmetric Pauli noise $\mathcal{E}_{\gamma,\mathbf{w}}$ with fixed $\mathbf{w}$, the unique formal solution $\mathcal{F} = \mathcal{E}_{\gamma_1,\mathbf{w}}^{-1}\circ\mathcal{E}_{\gamma_2,\mathbf{w}}$ has Pauli eigenvalues $\mu_\alpha = \frac{1-2\gamma_2(1-w_\alpha)}{1-2\gamma_1(1-w_\alpha)}$ and Pauli probabilities $q = W^{-1}(1,\mu_X,\mu_Y,\mu_Z)^T$.

**Proposition 1 (Failure of Intra-Ray CP-Divisibility).**
*For $\mathbf{w} = (\tfrac12, \tfrac12, 0)$ (symmetric $X$-$Y$ noise) and any $0 < \gamma_1 < \gamma_2 < \tfrac12$, the inverse-composed map $\mathcal{E}_{\gamma_1,\mathbf{w}}^{-1}\circ\mathcal{E}_{\gamma_2,\mathbf{w}}$ is **not completely positive**:*
$$q_Z = \frac{1 - \mu_X - \mu_Y + \mu_Z}{4} = -\frac{\gamma_1(\gamma_2 - \gamma_1)}{2(1-\gamma_1)(1-2\gamma_1)} < 0.$$

*Remark (Pauli-Invariant Curved-Path Alternative).* Even if the random circuit ensemble $\mathcal{H}_{\mathcal{A}}$ is only **Pauli-invariant** (not Clifford-invariant), we can still bypass Obstruction A without Clifford twirling by extrapolating along the quadratic Pauli curve
$$\mathcal{F}(u) := (1-u)\,\mathrm{id} + u\,\mathcal{E}_{\gamma^*,\mathbf{w}} + 8(\gamma^*)^2 u(u-1)(\mathcal{D}_1 - \mathrm{id}), \qquad u \in [0, 3].$$
At $u=0$, $\mathcal{F}(0)=\mathrm{id}$; at $u=1$, $\mathcal{F}(1)=\mathcal{E}_{\gamma^*,\mathbf{w}}$; and for all $\gamma^*\le \tfrac{1}{24}$, all $u\in[1,3]$, and every $\mathbf{w}$ on the simplex, the residual $\mathcal{G}(u) := \mathcal{E}_{\gamma^*,\mathbf{w}}^{-1}\circ\mathcal{F}(u)$ has strictly non-negative Pauli probabilities $q_I,q_X,q_Y,q_Z \ge 0$. Indeed, writing $a_\alpha := 2(1-w_\alpha)\in[0,2]$ and $\delta_\alpha := 1 - \mu_\alpha(u) = (u-1)\gamma^*\frac{a_\alpha + 8\gamma^* u}{1-\gamma^* a_\alpha}$, the identity $a_X+a_Y-a_Z = 4w_Z \ge 0$ yields
$$\frac{\delta_X+\delta_Y-\delta_Z}{(u-1)\gamma^*} \ge \frac{-a_Z^2 \gamma^* + 8\gamma^* u(1-4\gamma^*)}{1-2\gamma^*} \ge \frac{\gamma^*(8(1-4\gamma^*) - 4)}{1-2\gamma^*} > 0 \qquad (\gamma^* \le \tfrac{1}{24},\; u \ge 1),$$
with $q_I(u) = 1 - \tfrac{\delta_X+\delta_Y+\delta_Z}{4} \ge \tfrac34 > 0$. Moreover, Pauli-twirling alone (using only $\{I,X,Y,Z\}$) converts amplitude damping $\mathcal{E}_{\mathrm{AD},\gamma^*}$ into the unital asymmetric Pauli channel with $\lambda_X=\lambda_Y=\sqrt{1-\gamma^*}$ and $\lambda_Z=1-\gamma^*$, so hardness at $\gamma^* = O(\log n/(nd))$ holds even for ensembles possessing only Pauli invariance (while Haar invariance enables the far cleaner one-page reduction of Theorem 1).

### 4.2 Obstruction B: Impossibility of Single-Site Mixed-Unitary Monotonicity for Amplitude Damping
Although amplitude damping satisfies the semigroup law $\mathcal{E}_{\mathrm{AD},\gamma_2} = \mathcal{E}_{\mathrm{AD},\gamma_1}\circ \mathcal{E}_{\mathrm{AD},\gamma_{\mathrm{add}}}$ with $\gamma_{\mathrm{add}} = \frac{\gamma_2-\gamma_1}{1-\gamma_1}$, the incremental map $\mathcal{E}_{\mathrm{AD},\gamma_{\mathrm{add}}}$ is non-unital and therefore cannot be realized by absorbing random unitaries into adjacent gates. More strongly:

**Proposition 2 (Obstruction to Single-Site Unitary-Randomized Monotonicity for AD).**
*For any $0 \le \gamma_1 < \gamma_2 \le 1$, no convex combination $\Phi = \sum_i p_i\, \mathcal{V}_i \circ \mathcal{E}_{\mathrm{AD},\gamma_1} \circ \mathcal{U}_i$ with unital CPTP maps $\mathcal{U}_i, \mathcal{V}_i$ (in particular, any randomized unitary pre-/post-processing protocol at a single noise site) can equal $\mathcal{E}_{\mathrm{AD},\gamma_2}$.*

*Proof.* Every unital single-qubit CPTP map $\mathcal{V}_i$ maps the Bloch ball into itself while fixing the origin, so its Bloch matrix satisfies $\|M_{\mathcal{V}_i}\|_{\mathrm{op}} \le 1$, and $\mathcal{U}_i(I) = I$. Hence the Bloch shift vector of $\Phi$ is $\mathbf{t}(\Phi) = \sum_i p_i M_{\mathcal{V}_i} \mathbf{t}_1$, whose Euclidean norm obeys
$$\|\mathbf{t}(\Phi)\|_2 \le \sum_i p_i \|M_{\mathcal{V}_i} \mathbf{t}_1\|_2 \le \|\mathbf{t}_1\|_2 = \gamma_1 < \gamma_2 = \|\mathbf{t}(\mathcal{E}_{\mathrm{AD},\gamma_2})\|_2. \qquad \square$$

Theorem 1 circumvents Proposition 2 by mapping $\mathcal{E}_{\mathrm{AD},\gamma^*}$ *out* of the amplitude-damping family into $\mathcal{D}_{\gamma^*}$, where monotonicity holds via depolarizing Pauli insertions.

### 4.3 Remark: Bypassing Non-Covariance in Stockmeyer's Reduction Directly
In [arXiv:2607.20804, Sec. III.B], Stockmeyer's reduction from approximate sampling to estimating $\widetilde{p}(C,\gamma,0^n)$ invokes Pauli covariance of depolarizing noise so that $\widetilde{p}(C,\gamma,x) \stackrel{d}{=} \widetilde{p}(C,\gamma,0^n)$ for all $x$. Amplitude damping violates Pauli covariance ($\mathcal{E}_{\mathrm{AD},\gamma}(X\rho X) \neq X\mathcal{E}_{\mathrm{AD},\gamma}(\rho)X$). Even independently of Theorem 1, Stockmeyer's hiding step still carries over verbatim to *any* non-covariant channel $\mathcal{E}_\gamma$ with $\mathcal{E}_0=\mathrm{id}$: given $C\sim\mathcal{H}_{\mathcal{A}}$, draw $x\sim\mathrm{Unif}(\{0,1\}^n)$ and form $C^{(x)}$ by left-multiplying each qubit $j$'s last gate by $X^{x_j}$. Then $(C^{(x)}, x) \sim \mathcal{H}_{\mathcal{A}} \times \mathrm{Unif}(\{0,1\}^n)$ identically; at every $\gamma$, $\mathbb{E}_{C',x}[\widetilde{p}_{\mathcal{E}_\gamma}(C', x)] = 2^{-n}$ purely by normalization $\sum_x \widetilde{p}_{\mathcal{E}_\gamma}(C',x)=1$; and at $\gamma=0$, $\widetilde{p}_{\mathcal{E}_0}(C^{(x)},x) = |\langle x|X^x C|0^n\rangle|^2 = p(C,0^n)$ identically for every $x$, even with trailing idle layers!

---

## 5. Exact Complexity-Transition Scaling: Unital vs. Non-Unital Dichotomy

We now determine how the *full* complexity-transition boundary (matching hardness against classical simulability) depends on the noise channel.

### 5.1 Asymmetric Pauli Noise: Exact Matching Transition at $\Theta(\log n / (nd))$

Consider a layered, regularly connected two-qubit local Haar-random architecture $\mathcal{A}$ (every qubit participates in a two-qubit Haar-random gate at every layer $t=1,\dots,d$, as in Dalzell, Hunter-Jones, and Brandão [Commun. Math. Phys. 405, 78 (2024)], with $d = \Omega(\log n)$).

**Theorem 4 (Exact Second-Moment Equivalence and Uniform-Sampling Simulability for Asymmetric Pauli Noise).**
*Let $\mathcal{E}_{\gamma,\mathbf{w}}$ be any single-qubit Pauli channel ($\gamma\in[0,1]$, $\mathbf{w}$ on the simplex), and define its isotropic second-moment contraction*
$$\overline{\lambda^2}(\gamma,\mathbf{w}) := \frac{\lambda_X^2 + \lambda_Y^2 + \lambda_Z^2}{3} = 1 - \frac{4}{3}\gamma\Big(2 - \gamma\big(1 + \|\mathbf{w}\|_2^2\big)\Big), \qquad \gamma_{\mathrm{2nd}}(\gamma,\mathbf{w}) := 1 - \sqrt{\overline{\lambda^2}(\gamma,\mathbf{w})},$$
*where $\|\mathbf{w}\|_2^2 = w_X^2 + w_Y^2 + w_Z^2 \in [\tfrac13, 1]$. For any layered two-qubit Haar-random circuit of depth $d\ge 2$:*
1. *(Exact purity comparison)* *Let $\rho_{d-1}$ be the $n$-qubit state after layer $d-1$ (before $U_d$ and the final noise layer). Then*
   $$\mathbb{E}_{C\sim\mathcal{H}_{\mathcal{A}}}\!\left[\mathrm{TVD}\!\left(\widetilde{p}_{\gamma,\mathbf{w}}(C,\cdot),\, U\right)\right] \le \frac{1}{2}\sqrt{2^n \mathbb{E}_C[\operatorname{Tr}(\rho_{d-1,\mathrm{Pauli}(\gamma,\mathbf{w})}^2)] - 1} \le \frac{1}{2}\sqrt{2^n \mathbb{E}_C[\operatorname{Tr}(\rho_{d-1,\mathrm{dep}(\gamma_{\mathrm{2nd}})}^2)] - 1},$$
   *where $\rho_{d-1,\mathrm{dep}(p)}$ is the corresponding depth-$(d-1)$ state under uniform depolarizing noise $\mathcal{D}_p$ (starting from noiseless $|0^n\rangle\langle 0^n|$ at $t=0$), and $2^n \mathbb{E}_C[\operatorname{Tr}(\rho_{d-1,\mathrm{dep}(p)}^2)] - 1$ is monotonically non-increasing in $p\in[0,1]$.*
2. *(Matching simulability across all $\gamma\in(0,1]$)* *For architectures in the overlap of Conjecture 1 and Dalzell et al. (2024) ($d=\Omega(\log n)$):*
   - *If $w_{\max} := \max(w_X,w_Y,w_Z) < 1$, then $\gamma_{\mathrm{2nd}}(\gamma,\mathbf{w}) \ge \tfrac23(1-\|\mathbf{w}\|_2^2)\gamma$ for all $\gamma\in[0,1]$, so uniform sampling achieves super-polynomially small average TVD for all $\gamma = \omega(\log n / (nd))$. Combined with Theorem 2, **$\gamma = \Theta(\log n/(nd))$** is the exact asymptotic complexity-transition scale.*
   - *If $w_{\max} = 1$ (pure $X$, $Y$, or $Z$ noise), then $\gamma_{\mathrm{2nd}}(\gamma,\mathbf{e}_\alpha) = 1 - \sqrt{1 - \tfrac83\gamma(1-\gamma)} \ge \tfrac23\min(\gamma, 1-\gamma)$, so uniform sampling succeeds whenever $\min(\gamma,1-\gamma)=\omega(\log n/(nd))$. Combined with Theorem 2's mirror regime, **$\min(\gamma,1-\gamma) = \Theta(\log n/(nd))$** is the exact two-sided complexity-transition scale.*

*Proof.* For any unital channel $\mathcal{E}_{\gamma,\mathbf{w}}$, trace-norm contractivity of $\mathcal{M}_Z$, $\mathcal{E}_{\gamma,\mathbf{w}}^{\otimes n}$, and $\mathcal{U}^{(d)}$ (all fixing $I/2^n$) together with Cauchy–Schwarz yields
$$\mathrm{TVD}(\widetilde{p}_d, U) = \frac{1}{2}\left\|\mathcal{M}_Z(\rho_d) - \frac{I}{2^n}\right\|_1 \le \frac{1}{2}\left\|\rho_{d-1} - \frac{I}{2^n}\right\|_1 \le \frac{1}{2}\sqrt{2^n\operatorname{Tr}(\rho_{d-1}^2) - 1}.$$
Taking $\mathbb{E}_C$ and applying Jensen's inequality gives the first inequality. In the Pauli basis, $2^n\operatorname{Tr}(\rho_{d-1}^2) = \sum_{P\in\mathsf{P}_n} (\operatorname{Tr}[P\rho_{d-1}])^2$. Under independent two-qubit Haar-random gates $U_1,\dots,U_{d-1}$, each two-qubit gate maps every non-identity two-qubit Pauli uniformly onto all $15$ non-identity two-qubit Paulis: weight-1 on qubit 1 (prob $3/15=\tfrac15$, uniform over $\{X,Y,Z\}$), weight-1 on qubit 2 (prob $\tfrac15$), and weight-2 (prob $9/15=\tfrac35$, uniform over $\{X,Y,Z\}^2$). Consequently, after every bulk layer $t\in\{1,\dots,d-1\}$, each non-identity qubit independently receives the exact averaged squared damping factor $\overline{\lambda^2}(\gamma,\mathbf{w}) = (1-\gamma_{\mathrm{2nd}})^2$, identical to $\mathcal{D}_{\gamma_{\mathrm{2nd}}}$. At $t=0$, $\lambda_Z^{2|\mathbf{m}_0|} \le 1$, so dropping $t=0$ noise can only increase the non-negative sum. Because every non-identity Pauli-weight trajectory $(\mathbf{m}_0,\dots,\mathbf{m}_{d-1})$ contributes a non-negative transition weight multiplied by $(1-p)^{2\sum_{t=1}^{d-1}|\mathbf{m}_t|}$, the purity excess $2^n\mathbb{E}_C[\operatorname{Tr}(\rho_{d-1,\mathrm{dep}(p)}^2)] - 1$ is strictly decreasing in $p\in[0,1]$.

By Dalzell et al. [Commun. Math. Phys. 405, 78 (2024)], for layered, regularly connected architectures with $d=\Omega(\log n)$ and weak depolarizing noise $p_0 = \omega(\log n/(nd))$ with $p_0 = O(1/n)$, the purity excess decays as $e^{-\Omega(p_0 n(d-1))} = n^{-\omega(1)}$. By monotonicity in $p$, this super-polynomial bound persists for *all* $\gamma_{\mathrm{2nd}}(\gamma,\mathbf{w}) \ge p_0$ (notably requiring no CP-divisibility of $\mathcal{E}_{\gamma,\mathbf{w}}$!). Finally, the elementary algebraic identity
$$\overline{\lambda^2}(\gamma,\mathbf{w}) = \frac{1}{3}\sum_{\alpha}\big(1 - 4\gamma(1-w_\alpha) + 4\gamma^2(1-w_\alpha)^2\big) = 1 - \frac{8}{3}\gamma + \frac{4}{3}\gamma^2(1+\|\mathbf{w}\|_2^2) = 1 - \frac{4}{3}\gamma\big(2 - \gamma(1+\|\mathbf{w}\|_2^2)\big)$$
and $1-\sqrt{1-x} \ge x/2$ ($x\in[0,1]$) give $\gamma_{\mathrm{2nd}} \ge \tfrac23\gamma(2 - \gamma(1+\|\mathbf{w}\|_2^2))$. When $w_{\max}<1$, $\|\mathbf{w}\|_2^2 < 1$, so $2-\gamma(1+\|\mathbf{w}\|_2^2)\ge 1-\|\mathbf{w}\|_2^2 > 0$ on all $[0,1]$; when $w_{\max}=1$, $\|\mathbf{w}\|_2^2=1$, giving $\gamma_{\mathrm{2nd}} \ge \tfrac43\gamma(1-\gamma) \ge \tfrac23\min(\gamma,1-\gamma)$. $\square$

### 5.2 Non-Unital Amplitude Damping: Failure of Uniform Sampling and Comparison with `arXiv:2612.01582`

In sharp contrast to asymmetric Pauli noise, non-unital amplitude damping does **not** converge to the uniform distribution $U$ at $\gamma = \omega(\log n / (nd))$:

**Proposition 3 (Depth-Uniform Failure of Uniform Sampling under Amplitude Damping).**
*Let $\mathcal{A}$ be any $n$-qubit depth-$d$ architecture in which every qubit experiences at least one gate. For every $\gamma \in (0,1]$ and every depth $d\ge 1$,*
$$\mathbb{E}_{C\sim\mathcal{H}_{\mathcal{A}}}\!\left[\mathrm{TVD}\!\left(\widetilde{p}_{\mathrm{AD}}(C,\gamma,\cdot),\, U\right)\right] \ge \max\!\left(\frac{\gamma}{2},\; 1 - e^{-n\gamma^2/8}\right).$$
*In particular, for any $\gamma = 1/\mathrm{poly}(n)$ (including $\gamma = \omega(\log n/(nd))$ at any polynomial depth $d=\mathrm{poly}(n)$), uniform sampling fails to achieve arbitrary inverse-polynomial TVD $\beta \ll \gamma/2$; and for $\gamma = \Omega(1/\sqrt{n})$, the average TVD from uniform is $\Omega(1)$ regardless of depth.*

*Proof.* Suppose qubit $j$ undergoes its final Haar-random gate at layer $t_{m_j}(j) \le d$, followed by $r_j = d - t_{m_j}(j) + 1 \ge 1$ consecutive applications of $\mathcal{E}_{\mathrm{AD},\gamma}$. By left-invariance of the Haar measure on each qubit's final gate, averaging over $C\sim\mathcal{H}_{\mathcal{A}}$ yields the exact product distribution
$$\mathbb{E}_C[\widetilde{p}_{\mathrm{AD}}(C,\gamma,\cdot)] = \bigotimes_{j=1}^n \tau_{\gamma_{r_j}}, \qquad \tau_p := \left(\frac{1+p}{2},\, \frac{1-p}{2}\right), \qquad \gamma_{r_j} = 1 - (1-\gamma)^{r_j} \ge \gamma.$$
By convexity of TVD and monotonicity of $\mathrm{TVD}(\bigotimes_j \tau_{p_j}, U)$ in $p_j \ge \gamma$ (each $\tau_{p_j}$ is obtained from $\tau_\gamma$ by additional bias toward $0$, or simply comparing the Hellinger affinities directly):
1. Marginalizing to qubit $1$ gives $\mathrm{TVD}(\bigotimes_j \tau_{\gamma_{r_j}}, U) \ge \mathrm{TVD}(\tau_{\gamma_{r_1}}, U_1) = \tfrac{\gamma_{r_1}}{2} \ge \tfrac{\gamma}{2}$.
2. For the Bhattacharyya/Hellinger affinity $F(P,Q) = \sum_x \sqrt{P(x)Q(x)}$, using $\tfrac{\sqrt{1+p}+\sqrt{1-p}}{2} = \sqrt{\tfrac{1+\sqrt{1-p^2}}{2}} \le \sqrt{1 - p^2/4} \le 1 - p^2/8 \le e^{-p^2/8}$ and $\gamma_{r_j}\ge\gamma$:
   $$F\!\left(\bigotimes_{j=1}^n \tau_{\gamma_{r_j}},\, U\right) = \prod_{j=1}^n \frac{\sqrt{1+\gamma_{r_j}} + \sqrt{1-\gamma_{r_j}}}{2} \le e^{-n\gamma^2/8}.$$
   Since $\mathrm{TVD}(P,Q) = 1 - \sum_x \min(P(x),Q(x)) \ge 1 - \sum_x \sqrt{P(x)Q(x)} = 1 - F(P,Q)$, we obtain $\mathbb{E}_C[\mathrm{TVD}(\widetilde{p}_{\mathrm{AD}}, U)] \ge 1 - e^{-n\gamma^2/8}$. $\square$

**Comparison with Pu et al. [arXiv:2612.01582]:**
The recent non-unital classical sampling algorithm of Pu, Wang, Dong, Wu, and Lv [arXiv:2612.01582] overcomes the failure of uniform sampling and Pauli-path truncation via a biased cluster expansion about $\tau = \mathcal{E}(I/2)$, proving exponential decay of conditional mutual information (CMI) and efficient classical sampling:
- in **worst-case** over geometrically local circuits in fixed dimension $D$ (polynomial time in 1D, quasipolynomial $\exp[O(\log^D((n+T)/\varepsilon))]$ in $D\ge 2$) whenever $\theta = \eta_{\tau_0} G_\Delta / (2 a_{\tau_0}) < 1$ (which requires constant noise close to reset for finite-temperature GAD or tilted AD $\mathcal{N}_\phi$, and does not cover aligned zero-temperature AD where $a_{\tau_0}=(1-\gamma)/2\to 0$ as $\gamma\to 1$);
- in **average-case** over 1D Haar-random circuits under amplitude damping about any fixed axis whenever **$0.60 \le \gamma < 1$** (polynomial time $((n+T+2)/(\varepsilon\delta))^{O(1/\gamma)}$).

Thus, combining Theorem 3 (this work) with [arXiv:2612.01582] yields the exact current phase diagram for amplitude-damping noisy RCS:
- **Hard (this work, Theorem 3):** $\gamma = O(\log n / (nd))$ (any architecture satisfying Conjecture 1, assuming PH non-collapse).
- **Efficiently simulable ([arXiv:2612.01582]):** Constant noise $\gamma \in [0.60, 1)$ in 1D Haar-random circuits (or strong-reset constant $\gamma$ for tilted AD / GAD in fixed dimension $D$).
- **Remaining open window:** Unlike asymmetric Pauli noise (where the transition at $\Theta(\log n/(nd))$ is now completely closed), closing the gap between $\gamma = \omega(\log n/(nd))$ and constant $\gamma$ for non-unital amplitude damping—where neither uniform sampling nor constant-noise CMI decay applies—remains an open frontier problem.

---

## 6. Independent Computational Verification Summary

All algebraic identities, superoperator twirling equations, multi-qubit density-matrix reductions, obstructions, and second-moment / TVD comparisons are verified independently in pure Python standard library (`submission/verify.py`, executed under `python3 -B -I -W error` in $< 4\text{ s}$ with zero external dependencies):

1. **PTM Segment Twirling & Padding (`check_1`):** Verified exact equality of both the 12-element $T$-twirl and 24-element $\mathrm{Cl}_1$-twirl, trailing 4-element Pauli measurement twirl, average-gate-fidelity identity $1-\operatorname{Tr}(M)/3 = 2(1-F_{\mathrm{avg}})$, and padding feasibility Eq. (1) across 48 channel/segment-length pairs (AD, GAD, rotated AD, and asymmetric Pauli channels) with max PTM error $1.11\times 10^{-15}$.
2. **Exact Multi-Qubit Density-Matrix Enumeration (`check_2`):** On a 2-qubit, depth-3 Haar-random circuit with leading, internal ($k=2$), and trailing ($r=3$) idle runs, exact enumeration over all random twirling configurations matches uniform local depolarizing noise $\mathcal{D}_{\widetilde{\gamma}}$ with max probability error $\le 7.83\times 10^{-15}$ (reducing raw TVD from $0.3170$ for AD and $0.1548$ for pure-$Z$ to machine zero).
3. **Zero-Gate Disconnected Wire Handling (`check_3`):** Exact 3-qubit verification confirms zero marginal discrepancy ($0.0$) and exact depolarizing reconstruction ($1.67\times 10^{-16}$).
4. **4-Qubit Pure-Pauli Mirror Symmetry (`check_4`):** Verified $\gamma \leftrightarrow 1-\gamma$ exact distribution equivalence for pure $X$, $Y$, and $Z$ noise on a 4-qubit, depth-4 circuit with arbitrary idle runs (max diff $1.94\times 10^{-16}$).
5. **Obstructions A & B + Curved Pauli Path (`check_5`):** Confirmed negative $q_Z = -0.006944\ldots$ for $\mathbf{w}=(\tfrac12,\tfrac12,0)$ at $(\gamma_1,\gamma_2)=(0.1,0.2)$; verified strict non-negativity ($\min q > 10^{-7}$) of the curved quadratic Pauli path across 2000 random and corner/edge simplex points; verified Bloch-shift contraction $\|\mathbf{t}\|_2 \le 0.1808 \le \gamma_1 = 0.20 < \gamma_2 = 0.35$ across 300 random mixed-unitary AD sandwiches.
6. **Second-Moment Equivalence & AD TVD Lower Bound (`check_6`):** Verified exact algebraic identity for $\overline{\lambda^2}$ to $3.33\times 10^{-16}$; matched exact 4-qubit brickwork Markov-chain second moment ($1.046026$) against 160 Haar-random circuits ($1.046168 \pm 0.002095$); confirmed AD mean TVD to uniform at $n=4,d=8,\gamma=0.20$ stays at $0.1774 \ge 0.10$ while pure-$Z$ decays to $0.0053$.
7. **Rotated AD Norm Identity & Non-Covariant Hiding (`check_7`):** Verified $\|M_\phi^r\hat{z}+\mathbf{t}_{\phi,r}\|_2^2 = 1-(1-\cos\phi)^2 q(1-q)$ to $3.55\times 10^{-15}$ across 100 random $(\gamma,\phi,r)$ tuples, and exact ideal hiding ($0.0$ error) on a 3-qubit circuit with idle sites.

---

## References

1. B. Go, C. Oh, and H. Jeong, *Hardness and Complexity Transition of Noisy Random Circuit Sampling*, arXiv:2607.20804 (July 2026).
2. L.-Y. Pu, C. Wang, X.-Y. Dong, Y. Wu, and D. Lv, *Efficient Classical Algorithm for Non-Unital Noisy Quantum Circuit Sampling*, arXiv:2612.01582 (December 2026).
3. A. M. Dalzell, N. Hunter-Jones, and F. G. S. L. Brandão, *Random quantum circuits transform local noise into global white noise*, Commun. Math. Phys. 405, 78 (2024), arXiv:2111.14907.
4. B. Fefferman, S. Ghosh, M. Gullans, K. Kuroiwa, and K. Sharma, *Effect of Nonunital Noise on Random-Circuit Sampling*, PRX Quantum 5, 030317 (2024), arXiv:2306.16659.
