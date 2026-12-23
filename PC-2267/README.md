# PC-2267: Functional Central Limit Theorem for Long-Time Nonequilibrium Hard-Sphere Fluctuations

## Main Result

This submission resolves **Physics Commons PC-2267** (`PC-002267`) unconditionally in dimensions **$d \in \{2, 3, 4\}$** — settling the entire $d = 3$ problem (including the exact scoped milestone on uniform small-time oscillation) and extending full Skorokhod $J_1$ process convergence to $d = 2$ and $d = 4$ — and establishes full Skorokhod $J_1$ convergence on the restarted $(\Lambda_i, \Gamma)$-pasted dynamics (and pasted-centered true dynamics) for **all $d \ge 2$**:

1. **Theorem 1.2 (Full Skorokhod $J_1$ / C-tightness in $d \in \{2, 3, 4\}$):** Under the stated grand-canonical initial law and regular Boltzmann solution $f$ on $[0, T]$, for every $d \in \{2, 3, 4\}$ and every smooth compactly supported test $\phi \in C_c^\infty(\mathbb{R}^{2d})$, the exact microscopically centered hard-sphere fluctuation projection $\zeta^\varepsilon_t(\phi) = \sqrt{\mu_\varepsilon}[\pi^\varepsilon_t(\phi) - \mathbb{E}_\varepsilon \pi^\varepsilon_t(\phi)]$ satisfies the uniform small-time oscillation bound
   $$\lim_{\delta \downarrow 0} \limsup_{\varepsilon \downarrow 0} \mathbb{P}_\varepsilon\left(\sup_{|t - s| \le \delta} \bigl|\zeta^\varepsilon_t(\phi) - \zeta^\varepsilon_s(\phi)\bigr| \ge \eta\right) = 0 \qquad (\forall \eta > 0).$$
   Consequently, any finite vector $(\zeta^\varepsilon_t(\phi_1), \dots, \zeta^\varepsilon_t(\phi_k))_{t \in [0, T]}$ is C-tight and converges weakly in $D([0, T], \mathbb{R}^k)$ (Skorokhod $J_1$ topology) to the continuous modification of the linear fluctuating Boltzmann Gaussian field.
2. **Theorem 1.3 (All $d \ge 2$ on pasted dynamics and pasted-centered true dynamics):** For every $d \ge 2$, the single restarted $(\Lambda_i, \Gamma)$-pasted dynamics satisfies full C-tightness and Skorokhod $J_1$ convergence on $[0, T]$, and couples to the true hard-sphere dynamics on all of $[0, T]$ outside an event $E_\varepsilon$ of probability $\le C \varepsilon^{\kappa_d}$ ($\kappa_2 = \kappa_3 = 1 + 1/20$, $\kappa_4 = 3/2 + 1/40$, $\kappa_d = 2 - 1/20$ for $d \ge 5$).
3. **Exact $d \ge 5$ remaining obstruction (Section 7):** Transferring exact microscopic centering from the pasted expectation to the true expectation via Hölder's inequality requires $\mathbb{P}_\varepsilon(E_\varepsilon) = o(\varepsilon^{(d-1)/2})$, whereas the free single-primitive-pair mass $\mu \varepsilon^{\alpha + d\gamma} = \varepsilon^{\alpha + d\gamma - (d-1)}$ is capped below $\varepsilon^2$ for all $0 < \gamma < \alpha < 1$, hitting $(d-1)/2 = 2$ precisely at $d = 5$.

## Method

- **General-$d$ extension ($d \ge 2$) & consistent cutoff/Hölder exponent chain:** Adapts the Deng–Hani–Ma (`arXiv:2408.07818`) analytic package ($\upsilon = 3^{-d-1} < 1/(6d)$) and the September 2026 finite-dimensional fluctuation framework to all $d \ge 2$, including an explicit $d = 2$ hyperplane-tube integral bound and strictly separated cutoff/target/primitive-pair exponents $\kappa_d < K_{\mathrm{tar}}(d) < E_{\mathrm{prim}}(d)$ across all $d \ge 2$ ($K_{\mathrm{tar}} = 5/4, 6/5, 123/80, 197/100$; $\kappa_d = 21/20, 21/20, 61/40, 39/20$) with consistent Hölder powers $p_2 = 3, p_3 = 22 > 21, p_4 = 62$.
- **Uniform sup-norm coupling transfer:** Uses the time-uniform Hölder bound $\sup_{t \in [0, T]} \sqrt{\mu}|\mathbb{E}_\varepsilon \pi^\varepsilon_t(\phi) - \mathbb{E}_\varepsilon \pi^{\varepsilon, \mathrm{p}}_t(\phi)| = O(\varepsilon^{\tilde{\eta}_d}) \to 0$ ($d \in \{2, 3, 4\}$) to reduce path-space oscillation on the true dynamics directly to the pasted dynamics on $E_\varepsilon^c$.
- **Separate C vs. O backward coarea parametrization, line terminations, and exact simplex identities:** Processes connected diagrams of complexity $\rho \le K$ backwards in time from $t$ down to $0$, introducing each line at its own termination interface $t^{\mathrm{term}}_\ell$ (with exact total-energy conservation $\sum |v^{\mathrm{birth}}_\ell|^2 = \sum |v^{\mathrm{term}}_\ell|^2$) and distinguishing backward-incoming C contacts ($[u'\cdot\omega]_+$) from backward-outgoing O contacts ($[-u'\cdot\omega]_+$) for both reverse-mergers and reverse-redundant indicators, plus reverse initial mergers at $t = 0$. Combined with exact binomial/trinomial time-simplex identities, this yields the uniform 4th-moment increment bound $\mathbb{E}_\varepsilon[(\zeta^{\varepsilon, \mathrm{p}}_t(\phi) - \zeta^{\varepsilon, \mathrm{p}}_s(\phi))^4] \le C_\phi((t-s)^2 + \mu^{-1}(t-s) + \varepsilon^{P_0 - 2(d-1)})$.
- **Top-slab trajectory-marked expansion, micro-time 2-collision control, and modified GRR inequality:** Proves the explicit top-slab trajectory-and-collision-time marked kernel identity and uniform $O(\varepsilon^{P_0})$ ($P_0 = 6d + 4$) total-variation and high-complexity remainder bounds at a single fixed threshold $K$ over all moving endpoints and shrinking micro-intervals of length $\le 3\alpha_\varepsilon = 3\mu^{-7/3}$ (Lemma 5.1, with zero lower-slab records), closing the $O(\mu^{7/3})$ union bound and C-tightness via the self-contained modified GRR inequality (explicit constant $56\sqrt{2}$ for $\gamma = 7/3$).

## Files

- `submission/solution.md` — Complete mathematical proof (Sections 1–8).
- `submission/verify.py` — Standalone stdlib-only symbolic/numerical verification suite.
- `submission/check_output.txt` — Captured output of `verify.py`.
- `log.md` — Chronological research and verification log.
- `ISSUE_DRAFT.md` — Formatted Physics Commons solution issue draft.

## Sources Used

- Yu Deng, Zaher Hani, and Xiao Ma, *Long time derivation of the Boltzmann equation from hard sphere dynamics*, arXiv:2408.07818 (v4, Dec. 14, 2026), https://arxiv.org/abs/2408.07818.
- OpenAI, *Hard-sphere fluctuations on the regular Boltzmann lifespan*, preprint (Sept. 23, 2026), https://raw.githubusercontent.com/openai/math/main/preprints/Hard-sphere-fluctuations-on-the-regular-Boltzmann-lifespan-September-23-2026/paper.pdf.
- Thierry Bodineau, Isabelle Gallagher, Laure Saint-Raymond, and Sergio Simonella, *Statistical dynamics of a hard sphere gas: fluctuating Boltzmann equation and large deviations*, Ann. of Math. **198** (2023), 1047–1201, https://arxiv.org/abs/2008.10403.
- Thierry Bodineau, Isabelle Gallagher, Laure Saint-Raymond, and Sergio Simonella, *Long-time derivation at equilibrium of the fluctuating Boltzmann equation*, Ann. Probab. **52** (2024), 217–295, https://arxiv.org/abs/2201.04514.

## Reproduction

Run the standalone stdlib-only verification script in an isolated environment:

```sh
python3 -u -B -I -W error submission/verify.py
```

Expected final JSON verdict line:

```json
{"valid": true, "milestone": "d=2,3,4_J1_and_d=3_oscillation", "all_checks_passed": true}
```
