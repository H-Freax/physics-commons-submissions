# Research and Verification Log — PC-275

## 2026-12-20 00:26 (UTC+8) — Literature Audit & Frontier Mapping
- Checked Physics Commons repository metadata (`problems/index.csv`, `problems/index.json`, `.github/ISSUE_TEMPLATE/submit-solution.yml`) and GitHub issues for PC-275. Confirmed PC-275 is currently `partially_resolved` with no existing solution submission resolving general bipartite facets.
- Fetched and audited all primary sources:
  - Almeida et al. (PRL 2010, `arXiv:1003.3844`) — tripartite GYNI proper facet with zero quantum violation.
  - Escolà-Farràs, Calsamiglia, Winter (PRA 2020, `arXiv:1908.06669`) — all tight bipartite binary-outcome full-correlation Bell inequalities (XOR games) admit quantum violations via Tsirelson SDP dual complementary slackness.
  - Ramanathan (PRR 2021, `arXiv:2004.07673`) — all proper bipartite Bell facets in every finite scenario admit violations in almost-quantum correlations ($\mathcal{Q}_{1+AB} = \mathrm{TH}_{n,ns}(G)$); also noted explicit non-facet bipartite inequalities with zero quantum violation (tilted CHSH and marginal inequality $S_\alpha$).
  - IQOQI Open Quantum Problem 26 (`oqp.iqoqi.oeaw.ac.at/bell-inequalities-holding-for-all-quantum-states/`).
  - Recent preprint search (2021–2026) uncovered Yang & Yang (`arXiv:2612.25647`, Dec 16, 2026), which proved two-qubit violations for bipartite facets where one party has 2 measurements with $(2, v)$ outcomes, and introduced the tight-row rank formula (`Lemma ties`) and splitting polytope (`Theorem splittest`).

## 2026-12-20 00:30 (UTC+8) — Discovery of Exact Two-Qubit Pair Hessian and Tied-Outcome Rigidity
- Analyzed two-qubit perturbations around pairs of tight deterministic vertices $(u, v) \in F \times F$ on $|\psi_\theta\rangle = \cos\theta|00\rangle + \sin\theta|11\rangle$.
- Derived the exact second-order block Hessian $H_{u,v}(\theta)$ and exact Clifford-algebra Sub-XOR reduction $\langle \Phi^+_{2^k} | S | \Phi^+_{2^k} \rangle = \sum_{x \in S_A, y \in S_B} (\Phi_{u,v})_{xy}(1 - p_x \cdot q_y)$ (Theorem 5).
- Discovered that when an outcome pair $(x_0; a_0, a_1)$ is tied at two tight Bob strategies $b^{(0)}, b^{(1)} \in \mathcal{T}_B(x_0; a_0, a_1)$ with nonzero gauge-invariant cross-difference $\Delta := \Delta_{x_0, y_0}(a_0, a_1; b^{(0)}_{y_0}, b^{(1)}_{y_0}) \ne 0$, setting $\phi = \pi/2$ at $x_0$ and rotating $y_0$ by $\psi$ on $|\Phi^+\rangle$ cancels all other $(x_0, y)$ terms identically via $S(u_0) - S(u_1) = S(v_0) - S(v_1) = 0$, giving the exact closed-form violation $\langle \Phi^+ | S | \Phi^+ \rangle = \frac{1}{4}\Delta\sin\psi + \frac{1}{2}C_B(1-\cos\psi)$ (Theorem 1).
- Parameterizing $t = \tan(\psi/2) \in \mathbb{Q}$ yields purely rational $2 \times 2$ projective measurement witnesses with $\langle \Phi^+ | S | \Phi^+ \rangle = \frac{t(\Delta + 2C_B t)}{2(1+t^2)} < 0$.

## 2026-12-20 00:34 (UTC+8) — Empirical Stress Testing Across Thousands of Proper Facets
- Tested Tied-Outcome Rigidity across:
  - CHSH, $I_{3322}$, $I_{4422}$, $I_{5522}$ (100% pass on both sides).
  - $\text{CGLMP}_d$ for $d = 2, 3, 4, 5$ (100% pass on every single outcome pair of every setting).
  - All 41 reduced facet classes of 3 binary settings vs arbitrary Bob scenarios from the 3-cube classification (41/41 pass).
  - Over 500 random proper facets generated via polar LP across $(3,3;2,2)$, $(4,3;2,2)$, $(4,4;2,2)$, $(5,4;2,2)$, $(5,5;2,2)$, plus 255 non-CHSH $(5,5)$ correlation facets and 1,960 merged $(5,4;2,2)$ facets (100% pass on both sides).
  - Published PANDA multi-outcome catalogues (`4322`, `3223`, `3233`, `3342`, `4433`): 100% of proper facets pass on both sides (only positivity facets have no witness, as expected).

## 2026-12-20 00:40 (UTC+8) — Falsification Testing of Strong Conjectures & Proof Breakthroughs
- Tested whether a *single* active binary row of a proper facet can ever fail Tied-Bit Rigidity. Constructed $L_0(B) = 1 + 4 B_0 + 3 B_1 - 5 B_2 - B_3$ (1 unique zero on the 4-cube, no positivity peeling) and found via LP in Bob's height space that it *can* appear inside a proper $(7, 4; 2, 2)$ facet (where the other 6 rows have $d_x = 1$ and trigger Theorem 1). This falsified the overly strong per-setting conjecture and focused the proof on global tie-dimension / contact-spanning arguments.
- Proved **Theorem 3** ($d_x < |N_A(x)|$ for any active binary setting implies Theorem 1, immediately resolving all unsplittable/terminal binary settings $d_x = 1$ in all scenarios).
- Proved **Theorem 2** (Positivity-Facet Contact Lemma + Max-Min Squeeze): every outcome pair in a reduced proper facet has degree $\ge 2$, and *any* degree-2 outcome pair forces a tied-outcome witness. Immediately resolves ALL $(m_A, 2; \vec{d}_A, (d_1, d_2))$ scenarios for arbitrary $m_A \ge 2$ and arbitrary finite outcomes $\vec{d}_A, d_1, d_2 \ge 2$ (strictly extending Yang–Yang Dec 2026).
- Proved **Theorem 4(1)** (all $(3, m_B; (2, 2, 2), \vec{d}_B)$ scenarios): combined Theorem 2, Theorem 3, the Tight-Row Rank Formula ($3 m'_B \le 5$), and a 3-cube pigeonhole bound ($n_2 + 3n_3 \ge 4 \implies \max |C_{b_0} \cap C_{b_1}| \ge 2$).
- Proved **Theorem 4(2)** (all $(4, m_B; 2, 2)$ scenarios): tight inequality $12 \le 3m'_B \le \sum d_y \le |T_A| - 4 \le 12$ forces $m'_B = 4$, $T_A = \{\pm 1\}^4$, four distinct degree-3 triples, and unique-zero classification on $\{\pm 1\}^3$ whose only contact-spanning case has strictly positive degree-3 Walsh coefficient $\frac{1}{2}(M_2 + M_3 - M_1) > 0$, contradicting $\sum_{y=1}^4 |K_y(A)| = c_0 + \sum a_x A_x$.

## 2026-12-20 00:50 (UTC+8) — Independent Exact-Rational Verifier & Fresh-Copy Check
- Implemented standalone pure-stdlib verifier `submission/verify.py` using exact `fractions.Fraction` arithmetic (zero external packages, zero floating point in certification).
- Verified Born-rule identity of Theorem 1 against explicit $2 \times 2$ projectors to machine precision ($< 10^{-15}$) in floating point and **exactly** (error $= 0$) over $\mathbb{Q}$.
- Ran fresh-copy check in an isolated temporary directory via `python3 -B -I verify.py`:
  - 12/12 diverse proper bipartite facets certified (exact rational rank $= D$ over $\mathbb{Q}$ + exact rational $|\Phi^+\rangle$ Born-rule violation matching Theorem 1): `CHSH`, `I_3322`, `I_4422`, `I_5522`, `M_5522_deg4` (all degrees $\ge 4$ marginal $(5,5;2,2)$ facet), `PANDA_4322_r2`, `CGLMP_3`, `CGLMP_4`, `CGLMP_5`, `Pironio_J3`, `PANDA_3223_r2`, `PANDA_3233_r2`.
  - Exact combinatorial/algebraic lemma checks passed (89 pigeonhole tuples, 8-corner degree-3 Walsh identity and 3-ray decomposition).
  - 4/4 negative/falsification controls passed: positivity facet, Ramanathan marginal non-facet $S_{9/10}$ (rank $3/8$, PR-box slack $-1/20$), tilted-CHSH zero-quantum-advantage non-facet (rank $2/8$, exact rational $LDL^\top$ dual-SDP PSD certificate), and tripartite GYNI proper facet (exact rank $26/26$, exact NS value $4/3$, exact pairwise LO clique proving zero quantum violation).
  - Total isolated runtime: `0.16s`, exit code `0`, `VERDICT_JSON` status `PASS`.
