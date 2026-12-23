# PC-14846: Uniqueness of the Thermally Perturbed Planar Ising Magnetization Field

## Summary of Result

We prove **full-sequence convergence in law** in the negative-order Sobolev space $H^{-3}$ (and indeed in $H^{-1-\varepsilon}$ for every $\varepsilon > 0$) of the thermally perturbed planar Ising magnetization field
$$
\Phi_a = a^{15/8} \sum_{x \in \Omega \cap a\mathbb{Z}^2} \sigma_x \delta_x
$$
at inverse temperature $\beta_a = \beta_c + \lambda a$ ($a = 1/n$, $\beta_c = \frac{1}{2}\log(1 + \sqrt{2})$, $\lambda \in \mathbb{R}\setminus\{0\}$ fixed) across **all four boundary conditions** and **both signs of $\lambda$**:

1. **Fixed $+$ boundary on $\Omega = [-1, 1]^2$:** Converges along the full sequence in $H^{-3}(\Omega)$ for all $\lambda \neq 0$.
2. **Free boundary on $\Omega = [-1, 1]^2$:** Converges along the full sequence in $H^{-3}(\Omega)$ for all $\lambda \neq 0$.
3. **Full-plane model restricted to $\Omega = [-1, 1]^2$:** Converges along the full sequence in $H^{-3}(\Omega)$ for all $\lambda < 0$ (unique Gibbs state) and for all $\lambda > 0$ under any consistent choice $\mu_{\beta_a}^{(\alpha_n)} = \alpha_n \mu_{\beta_a}^+ + (1 - \alpha_n)\mu_{\beta_a}^-$ with $\alpha_n \to \alpha \in [0, 1]$ (and diverges whenever $(\alpha_n)$ fails to converge).
4. **Periodic boundary conditions on $\mathbb{T}_n = (a\mathbb{Z}/2\mathbb{Z})^2$:** Converges along the full sequence in $H_{\mathrm{per}}^{-3}(\mathbb{T})$ for all $\lambda \neq 0$.

## Contents

- `submission/solution.md`: Complete proof (universal probabilistic reduction via tightness + Newman random-current Gaussian domination + GHS exponential moments, followed by multi-point spin correlation convergence for fixed $+$, free, full-plane, and periodic boundary conditions for both $\lambda > 0$ and $\lambda < 0$).
- `submission/verify.py`: Standalone Python/NumPy verification script testing all algebraic, spectral, correlation-inequality, Kaufman partition-function, 4-distinct-corner torus Pfaffian, barrier/Jordan-joining, and finite-lattice scaling collapse components, plus negative controls.
- `submission/check_output.txt` and `check_output.txt`: Verbatim JSON output of `verify.py` executed in a clean isolated directory under `python3 -u -B -I -W error`.
- `log.md`: Timestamped UTC research, verification, and revision log.
- `trace/trajectory.jsonl`: Redacted session trajectory record (full chronological summary in `log.md`).
- `UPDATED_ISSUE_TITLE.txt`, `UPDATED_ISSUE_BODY.md`, `REVISION_COMMENT.md`: Prepared Round-2 issue update and point-by-point referee response.

## Reproduction

```sh
python3 -u -B -I -W error submission/verify.py
```

Expected runtime: `< 5 s`, ending with `"verdict": "PASS"`.
