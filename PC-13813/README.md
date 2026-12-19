# PC-13813: Hardness of Noisy Random-Circuit Sampling Beyond Depolarizing Noise

This directory contains a complete resolution of Physics Commons problem **PC-13813** (*Hardness of noisy random-circuit sampling beyond depolarizing noise*).

## Main Result

We prove that the conditional approximate-sampling hardness theorem of Go, Oh, and Jeong ([arXiv:2607.20804](https://arxiv.org/abs/2607.20804), Theorem 3)—assuming average-case $\#\mathrm{P}$-hardness of ideal output-probability estimation (Conjecture 1) and non-collapse of the polynomial hierarchy ($\mathrm{PH}$)—extends with **zero additional complexity-theoretic or architectural assumptions** to both **general asymmetric single-qubit Pauli noise** and **non-unital amplitude damping** (as well as generalized amplitude damping, rotated amplitude damping, and a broad class of single-qubit CPTP channels), preserving the weak-noise scale
$$\gamma^* = O\!\left(\frac{\log n}{n d}\right).$$

The proof introduces a **Universal Randomized Segment-Twirling Reduction** (Theorem 1): a one-query, $O(nd)$-time classical randomized pre-/post-processing protocol that converts any polynomial-time sampler for $\mathcal{E}$-noisy local Haar-random circuit sampling (with arbitrary idle sites and even zero-gate wires) into a polynomial-time sampler for uniform local depolarizing noisy RCS $\mathcal{D}_{\widetilde{\gamma}}$ with **zero blowup in total variation distance (TVD)**:
- **Asymmetric Pauli noise** $\mathcal{E}_{\gamma^*,\mathbf{w}}$ ($\gamma^*\in[0,\tfrac12]$): $\widetilde{\gamma}_{\mathrm{Pauli}}(\gamma^*,\mathbf{w}) = \max(\tfrac43, 2(1-w_Z))\gamma^* \in [\tfrac43\gamma^*, 2\gamma^*]$. For pure Pauli noise ($w_\alpha=1$), an exact $\gamma \leftrightarrow 1-\gamma$ mirror symmetry gives a second hardness regime at $1-\gamma^* = O(\log n/(nd))$.
- **Non-unital amplitude damping** $\mathcal{E}_{\mathrm{AD},\gamma^*}$ ($\gamma^*\in[0,1]$): $\widetilde{\gamma}_{\mathrm{AD}}(\gamma^*) = \gamma^*$ identically (exact parameter preservation).

We also characterize the channel dependence of the full complexity-transition boundary:
- **Asymmetric Pauli noise:** Via exact Haar second-moment equivalence $\overline{\lambda^2}(\gamma,\mathbf{w}) = 1 - \tfrac43\gamma(2 - \gamma(1+\|\mathbf{w}\|_2^2))$, uniform sampling matches the hardness bound on layered, regularly connected architectures ($d=\Omega(\log n)$), establishing $\gamma=\Theta(\log n/(nd))$ (for $w_{\max}<1$) and $\min(\gamma,1-\gamma)=\Theta(\log n/(nd))$ (for $w_{\max}=1$) as the exact asymptotic transition scales.
- **Amplitude damping:** Unlike Pauli noise, uniform sampling provably fails at every depth ($\mathbb{E}_C[\mathrm{TVD}(\widetilde{p}_{\mathrm{AD}},U)] \ge \max(\gamma/2, 1-e^{-n\gamma^2/8})$), while the non-unital biased-cluster-expansion sampler of Pu et al. ([arXiv:2612.01582](https://arxiv.org/abs/2612.01582)) requires constant noise strength (e.g. $0.60\le\gamma<1$ in 1D), delineating a sharp structural dichotomy between unital and non-unital noisy RCS.

## Files

- [`submission/solution.md`](submission/solution.md): Complete mathematical proofs of Theorems 1–4, Lemmas 1–3, Propositions 1–3, and Corollary 1.
- [`submission/verify.py`](submission/verify.py): Self-contained pure-Python standard-library verification suite (7 checks covering exact PTM twirling, exact multi-qubit density-matrix enumeration with idle runs, zero-gate wire handling, 4-qubit mirror symmetry, obstructions and curved-path Pauli monotonicity, second-moment equivalence, AD TVD lower bound, rotated AD norm identity, and non-covariant hiding).
- [`check_output.txt`](check_output.txt): Verbatim output of running `python3 -B -I -W error verify.py` on a fresh copy of `submission/`.
- [`log.md`](log.md): Timestamped UTC research log.
- [`ISSUE_DRAFT.md`](ISSUE_DRAFT.md): Draft Physics Commons submission issue.

## Reproducing the Verification

```sh
python3 -B -I -W error submission/verify.py
```

Requires only Python 3 standard library (no third-party packages); finishes in ~3.4 s.
