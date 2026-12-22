# PC-13813: Hardness of Noisy Random-Circuit Sampling Beyond Depolarizing Noise

This directory contains a revised resolution of Physics Commons problem **PC-13813** (*Hardness of noisy random-circuit sampling beyond depolarizing noise*).

## Main Result

We prove that the conditional approximate-sampling hardness theorem of Go, Oh, and Jeong ([arXiv:2607.20804](https://arxiv.org/abs/2607.20804), Theorem 3)—assuming average-case $\#\mathrm{P}$-hardness of ideal output-probability estimation (Conjecture 1) and non-collapse of the polynomial hierarchy ($\mathrm{PH}$)—extends with **zero additional complexity-theoretic or architectural assumptions** to both **general asymmetric single-qubit Pauli noise** and **non-unital amplitude damping** (as well as generalized amplitude damping, rotated amplitude damping, and general single-qubit CPTP channels), preserving the weak-noise scale
$$\gamma^* = O\!\left(\frac{\log n}{n d}\right).$$

The proof introduces a **Universal Randomized Segment-Twirling Reduction** (Theorem 1): a one-query, $O(nd)$-time classical randomized pre-/post-processing protocol that converts any polynomial-time sampler for $\mathcal{E}$-noisy local Haar-random circuit sampling (with arbitrary idle sites and even zero-gate wires) into a polynomial-time sampler for uniform local depolarizing noisy RCS $\mathcal{D}_{\widetilde{\gamma}}$ with **zero blowup in total variation distance (TVD)**:
- **Asymmetric Pauli noise** $\mathcal{E}_{\gamma^*,\mathbf{w}}$ ($\gamma^*\in[0,\tfrac12]$): $\widetilde{\gamma}_{\mathrm{Pauli}}(\gamma^*,\mathbf{w}) = \max(\tfrac43, 2(1-w_Z))\gamma^* \in [\tfrac43\gamma^*, 2\gamma^*]$. For pure Pauli noise ($w_\alpha=1$), an exact $\gamma \leftrightarrow 1-\gamma$ mirror symmetry gives a second hardness regime at $1-\gamma^* = O(\log n/(nd))$.
- **Non-unital amplitude damping** $\mathcal{E}_{\mathrm{AD},\gamma^*}$ ($\gamma^*\in[0,1]$): $\widetilde{\gamma}_{\mathrm{AD}}(\gamma^*) = \gamma^*$ identically (exact parameter preservation).
- **General CPTP channels** (Corollary 1(3)): Theorem 1 applies whenever $\widetilde{\gamma}$ satisfies the actual segment inequalities (1); for any channel with **symmetric positive semidefinite** Bloch matrix $M = M^T \succeq 0$ and aligned shift $\mathbf{t} = c\hat{z}$ ($c \ge 0$), Eq. (1) holds for all segment lengths with $\widetilde{\gamma} = \max(2(1-F_{\mathrm{avg}}(\mathcal{E})),\, 1 - M_{zz})$. We also verify an explicit non-symmetric diagonalizable counterexample showing symmetry of $M$ is necessary for length-$2$ segments.

We also characterize the valid uniform-sampling regimes and obstructions for the complexity-transition boundary:
- **Asymmetric Pauli noise** (Theorem 4 & Proposition 3): Via exact classical collision-probability comparison $2^n\mathbb{E}_C[\sum_x \widetilde{p}_{\gamma,\mathbf{w}}(C,x)^2] - 1 \le \Delta_{\mathcal{A}, d}(\gamma_{\mathrm{2nd}})$ with $\overline{\lambda^2}(\gamma,\mathbf{w}) = 1 - \tfrac43\gamma(2 - \gamma(1+\|\mathbf{w}\|_2^2))$, any depolarizing collision-probability bound transfers monotonically to asymmetric Pauli noise. Under noiseless prefix/suffix anticoncentration ($C_{\mathrm{AC}} = \mathrm{poly}(n)$ at $d_0 = O(\log n)$) and constant block spectral gap ($b = O(1)$, $\sigma_2 \le \sigma < 1$), Theorem 4(2) proves a self-contained uniform-sampling bound yielding super-polynomially small average TVD throughout $\gamma = \omega(\log n/(nd))$ (resp. $\min(\gamma,1-\gamma)=\omega(\log n/(nd))$ for $w_{\max}=1$) at **super-logarithmic depth $d = \omega(\log n)$**, and fixed inverse-polynomial TVD $n^{-a}$ at sufficiently large logarithmic depth $d = c\ln n$. Conversely, Proposition 3 proves the universal shallow-depth lower bound $\mathbb{E}_C[\mathrm{TVD}] \ge \lambda_Z^{2d+2}/(2\cdot 15^d)$, giving an inverse-polynomial lower bound $\Omega(n^{-c\ln 15})$ at $d = c\ln n$, $\mathbf{w}=(\tfrac13,\tfrac16,\tfrac12)$, $\gamma = n^{-1/2} = \omega(\log n/(nd))$.
- **Amplitude damping** (Proposition 4): Unlike Pauli noise, uniform sampling provably fails at every depth ($\mathbb{E}_C[\mathrm{TVD}(\widetilde{p}_{\mathrm{AD}},U)] \ge \max(\gamma/2, 1-e^{-n\gamma^2/8})$), while the non-unital biased-cluster-expansion sampler of Pu et al. ([arXiv:2612.01582](https://arxiv.org/abs/2612.01582)) requires constant noise strength (e.g. $0.60\le\gamma<1$ in 1D).

## Files

- [`submission/solution.md`](submission/solution.md): Complete mathematical proofs of Theorems 1–4, Lemmas 1–3, Propositions 1–4, and Corollary 1.
- [`submission/verify.py`](submission/verify.py): Self-contained pure-Python standard-library verification suite (8 checks covering exact PTM twirling, exact multi-qubit density-matrix enumeration with idle runs, zero-gate wire handling, 4-qubit mirror symmetry, obstructions and curved-path Pauli monotonicity, second-moment collision-probability equivalence, AD TVD lower bound, rotated AD norm identity, non-covariant hiding, and both official review counterexamples and repaired bounds).
- [`check_output.txt`](check_output.txt) / [`submission/check_output.txt`](submission/check_output.txt): Verbatim output of running `python3 -u -B -I -W error verify.py` on a fresh isolated copy of `submission/verify.py`.
- [`log.md`](log.md): Timestamped UTC research log.

## Reproducing the Verification

```sh
python3 -u -B -I -W error submission/verify.py
```

Requires only the Python 3 standard library (no third-party packages).
