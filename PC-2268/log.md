# Work Log for Physics Commons PC-2268 (PC-002268)

## 1. Problem Lookup and Competing-Submission Check

- Read official problem record for `PC-002268` (*Incompressible and compressible hydrodynamic limits of hard spheres on tori in dimensions $d \ge 4$*, status: `partially_resolved`, difficulty: `2`, importance: `2`, verification: `expert`).
- Checked competing GitHub submissions via `gh issue list --repo OpenRSI-Foundation/physics-commons --state all --search "PC-2268"` and `--search "PC-002268"`: zero matching submissions for PC-2268 (the two issues matching "2268" belonged to `PC-90201`). Also verified `commons_contributions.json` contains no accepted submission for `PC-2268`.

## 2. Primary-Source Literature Audit

Downloaded and inspected the actual arXiv LaTeX sources of all primary references:

1. **Deng–Hani–Ma (arXiv:2503.01800):**
   - Verified Theorems 1–3 and Section 1.2 setup on $\mathbb{T}^d$ for $d \in \{2, 3\}$.
   - Noted two technical observations: (a) their compressible Euler proposition cites Guo–Jang–Jiang (2009), which imposes $\sup T < 2\inf T$, and remarks it can be removed; (b) Theorem 3 eq. (1.35) writes moments converging to $u$ and $T$ instead of momentum $\rho u$ and energy $\frac{1}{2}\rho(|u|^2 + dT)$, whereas PC-002268 correctly asks for density, momentum, and energy; (c) Theorem 2 eq. (1.20) uses a velocity truncation $|v_j| \le \varepsilon^{-\kappa}$ and normalization $1/N$.
2. **Zhixu Hua (arXiv:2609.29566, Sept 2026):**
   - *A Periodic Long-Time Boltzmann–Grad Limit in Every Fixed Dimension $d \ge 4$*.
   - Verified **Theorem 1.1** (`thm:main`) and Section 4 (microscopic flow and Proposition 4.1, plus Section 3.1 ensemble conventions):
     - Grand-canonical activity $a_\varepsilon = \alpha \varepsilon^{-(d-1)}$, rescaled correlations $f_s(t)$ with factor $(\alpha^{-1}\varepsilon^{d-1})^s$.
     - Exact parameter regime eq. (1.1): $\max(1, \alpha)\max(1, A) \le c_0 \sqrt{\log|\log\varepsilon|}$ and $\max(1, \alpha)\max(1, A)\max(1, t_{\mathrm{fin}}) \le c_0 \log|\log\varepsilon|$.
     - Exact regularity/weight hypotheses eq. (1.4): nonnegative mass-1 mild solution on $[0, t_{\mathrm{fin}}]$ with $\sup_{0 \le t \le t_{\mathrm{fin}}} \|e^{2\beta |v|^2} n(t)\|_\infty \le A$ and $\|e^{2\beta |v|^2} \nabla_x n_0\|_\infty \le A$ (note: $\nabla_x$ is only required at $t = 0$).
     - Quantitative rate: $\|f_s(t) - n(t)^{\otimes s}\mathbf{1}_{\mathcal{D}_s^\circ}\|_{L^1} \le \varepsilon^{1/(400d)}$ uniformly for $0 \le t \le t_{\mathrm{fin}}$, $1 \le s \le |\log\varepsilon|$.
   - Confirmed in Section 9 (`sec:scope`) that Hua proves only the kinetic Boltzmann–Grad limit and does not establish the incompressible NSF or compressible Euler hydrodynamic limits in $d \ge 4$.
3. **Gallagher–Tristani (arXiv:1903.02214), Jiang–Luo–Tang (arXiv:2104.11964, arXiv:2206.02677), Speck–Strain (arXiv:1009.5033), Guo–Jang–Jiang (arXiv:0901.2290):**
   - Verified that Gallagher–Tristani is formulated in $d \in \{2, 3\}$ and Jiang–Luo–Tang (2021) is in 3D half-space and uses $T_M < \min T \le \max T < 2 T_M$ for its global Maxwellian $\mathcal{M}_M$.
   - Verified in Jiang–Luo–Tang (*Grad–Caflisch pointwise decay estimates revisited*, arXiv:2206.02677) that Grad's 1963 theorem only gave polynomial decay for $L^{-1}$, whereas exponential decay $e^{-\gamma|v|^2}$ requires $0 \le \gamma < 1/4$ (i.e., $\mathcal{M}^{1-\eta}$ with $\eta > 0$).

## 3. Proof Construction and Key Obstructions Resolved

1. **$d$-Dimensional Grad–Carleman Kernel ($d \ge 4$):**
   - Computed the exact Carleman Jacobian $|v - v'|^{-(d-2)}$ in $\mathbb{R}^d$. Unlike $d = 3$ where $|v - v'|^{-1} \in L^2_{\mathrm{loc}}(\mathbb{R}^3)$, for $d \ge 4$ the singularity $|v - v'|^{-(d-2)}$ is no longer in $L^2_{\mathrm{loc}}(\mathbb{R}^d)$, only in $L^r_{\mathrm{loc}}$ for $r < d/(d-2)$.
   - Resolved cleanly in two ways:
     - For $L^{-1}$ exponential decay (Proposition 2.4): $m_d = \lfloor d/4 \rfloor + 1$ Young-convolution iterations lift $L^2 \to L^\infty$, followed by a truncated exponential barrier $w_{R,\gamma}(v) = \exp(\gamma \min(|v|^2, R^2))$ ($0 \le \gamma < 1/4$).
     - For the $L^2 \to L^\infty$ Duhamel bootstrap (Theorems 3.1 and 4.2): because $|v - v'|^{-(d-2)} \in L^1_{\mathrm{loc}}(\mathbb{R}^d)$ for every $d \ge 2$, cutting out $|v - v'| < \eta$ puts the entire singularity into the small $L^1$ remainder $k^{(r)}$ (of norm $O(\eta^2)$), so the compact kernel $k^{(c)}$ is uniformly bounded and only a single Duhamel iteration (Euler) or zero spatial-change-of-variables iterations (NSF) is required.
2. **Incompressible NSF Limit in $d \ge 4$:**
   - Checked exact diffusive time scaling: $t_{\mathrm{fin}} = \delta^{-1}\tau_*$, $\alpha = \delta^{-1}$, so $\alpha t_{\mathrm{fin}} = \delta^{-2} \tau_*$, which matches Hua's second inequality $\alpha A t_{\mathrm{fin}} \le c_0 \log|\log\varepsilon|$ cleanly with $\delta^{-1} \le c_{\mathrm{NSF}} \sqrt{\log|\log\varepsilon|}$.
   - Closed the 3-term diffusive expansion $g_\delta = \delta g_1 + \delta^2 g_2 + \delta^3 g_3 + \delta^2 R_\delta$ in $H^s_x L^2_v$ ($s = \lfloor d/2 \rfloor + 1$) by a global contraction with rate $O(\delta)$, and upgraded directly to $L^\infty_{x,v}(\langle v \rangle^{d+1})$ with zero $\delta$-loss.
3. **Compressible Euler Limit in $d \ge 4$ with Arbitrary Temperature Ratio:**
   - Identified the exact source of the $\sup T < 2\inf T$ restriction in Guo–Jang–Jiang (2009): it arises solely from using $\mathcal{M}_M^{1/2}/\mathcal{M}^{1/2}$ in the $L^2$ energy estimate of $\mathcal{M}^{-1/2} F_R$.
   - Eliminated $\sup T < 2\inf T$ completely by combining Caflisch's splitting $F_R = \mathcal{M}^{1/2} g_1 + \mathcal{M}_*^{1/2} g_2$ (with $T_{\mathrm{glob}} = 2 T_{\max} > T_{\max}$), a weighted combined $L^2$ energy $\|g_1\|_{L^2}^2 + \delta^{-1}\|g_2\|_{L^2}^2$ (where the $\frac{1}{\delta}\|g_2\|\|g_1\|$ cross term is absorbed against $\frac{\nu_0}{8\delta^2}\|g_2\|_\nu^2$ leaving $O(1)\|g_1\|_{L^2}^2$, while $\frac{1}{\delta} \cdot C\delta = O(1)$ cancels $\delta$ in the $g_2$ energy inequality), and single-iteration $L^2 \to L^\infty$ closure on $h_R = \langle v \rangle^{d+1} \mathcal{M}_*^{-1/2} F_R$ with $m = K = \lfloor d/2 \rfloor + 2$ ($\delta^{m - 1 - d/2} \le \delta^{1/2} \ll 1$).
4. **Removal of Velocity Truncation and Self-Normalization Transfer:**
   - Proved pointwise initial hard-core monotonicity $0 \le f_1(0, z) \le n_0(z)$ and combined it with exact kinetic-energy conservation of hard spheres to remove the velocity cutoff $|v_j(t)| \le R_\varepsilon$ for both momentum ($R_\varepsilon = \varepsilon^{-1/(1600d)}$) and total energy ($R_\varepsilon = \varepsilon^{-1/(2400d)}$).
   - Proved $N/a_\varepsilon$ concentration from Theorem 1.1 at $t = 0$ with rate $\varepsilon^{1/(1600d)}$, transferring convergence in probability from grand-canonical ($a_\varepsilon^{-1}$) to self-normalized ($N^{-1}$) empirical fields even after dividing by $\delta$ in NSF.

## 4. Verification Runs and Red-Team Fixes

- **Run 1 of `verify.py` (isolated `python3 -B -I -W error`):** Caught a parameter-threshold choice in the numerical scaling check (`log_log_eps = 100` gave `c0 * sqrt(log_log_eps) = 1.0 < A = 2.0`). Fixed test threshold to `log_log_eps = 10000` (`c0 * sqrt(log_log_eps) = 10 > A = 2`), documenting the exact smallness threshold on $\varepsilon$.
- **Adversarial Red-Team Self-Audit of `solution.md`:** Caught and fixed three subtle quantitative details:
  1. Made $\rho_2 = p + \frac{|u|^2}{d} - \int_{\mathbb{T}^d} \frac{|u|^2}{d}\,\mathrm{d}x$ explicit in eq. (3.8) so the isotropic advective stress cancels identically at order $\delta^1$.
  2. Tightened the NSF positivity-bump cutoff from $|v|^2 > 32|\log\delta|$ to $|v|^2 > 64|\log\delta|$ so $e^{-|v|^2/8} = e^{-|v|^2/16} e^{-|v|^2/16} \le \delta^4 e^{-|v|^2/16}$ gives a full $\delta^5 \ll \delta^4$ margin.
  3. In Compressible Euler positivity for arbitrary $T_{\max}/T_{\min}$, replaced fixed $\eta = 1/8$ by $\eta = \min(\frac{1}{8}, \frac{T_{\min}}{32 m T_{\max}})$ with threshold $V_\delta^2 = 16 m T_{\max}|\log\delta|$, guaranteeing both interior dominance ($\delta^{1/2} \ll 1$) and exterior dominance ($\delta^{2m+1} \ll \delta^{m+1/2}$) simultaneously for arbitrary temperature ratios (verified numerically in `verify.py` up to $T_{\max}/T_{\min} = 100$).
- **Run 2 of `verify.py` (isolated `python3 -B -I -W error`):** All 6/6 verification suites passed cleanly with exit code 0 across $d \in \{4, 5, 6, 7, 8, 10\}$.
- **Hardening Pass (Post-Audit Refinements):**
  1. Aligned exact arXiv titles and section pointers across all files (`[Hua26]` arXiv:2609.29566: *A Periodic Long-Time Boltzmann–Grad Limit in Every Fixed Dimension $d \ge 4$*, Theorem 1.1 and Section 4; `[JLT22]` arXiv:2206.02677: *Grad–Caflisch pointwise decay estimates revisited*).
  2. Eliminated all a priori $L^\infty$ circularity in Theorem 3.1 Step 2 (Neumann series $(I - \mathcal{S}_\delta K_\ell^{(r)})^{-1}$ on each linear iterate $\widehat{R} = \mathcal{T}(R)$ using known bounded $K_\ell^{(c)} \widehat{h}$) and Theorem 4.2 Step 2–3 ($\omega$-dissipativity in $\mathcal{H}_\delta$ for linear $L^2 \times L^2$ well-posedness + short-step $\Delta t = c\delta$ contraction in $L^\infty_{x,v}$ establishing a priori finiteness before applying the single-iteration Vidav/Guo bound (4.25)).
  3. Added explicit additive mild-solution equivalence verification matching Hua Theorem 1.1 Eq. (1.3) in both Theorem 3.1 Step 3 and Theorem 4.2 Step 3.
  4. Reformatted `ISSUE_DRAFT.md` to strict Physics Commons GitHub Issue Form `### Heading` structure and re-verified `verify.py` in a fresh isolated temp copy plus clean privacy hygiene scan.
