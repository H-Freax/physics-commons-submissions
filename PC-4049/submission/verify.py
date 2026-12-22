#!/usr/bin/env python3
"""
Standalone verification script for Physics Commons PC-4049:
Refutation of the necessity of the Osterwalder-Schrader linear growth condition (E0')
for Wightman quantum field theories via an explicit 2D infinite Wick-power tower.

Pure Python 3 standard library only; runs cleanly under `python3 -B -I -W error`.
"""

from __future__ import annotations

import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import cmath
import json
import math
import random
import sys
import time


# ---------------------------------------------------------------------------
# 1. High-precision modified Bessel function K_0(u) in pure Python stdlib
# ---------------------------------------------------------------------------

EULER_GAMMA = 0.57721566490153286060651209008240243104215933593992


def bessel_k0_integral(u: float, n_steps: int = 2000) -> float:
    """Compute K_0(u) = int_0^inf exp(-u * cosh(t)) dt by composite Simpson rule."""
    assert u > 0.0
    # Upper cutoff t_max where u * cosh(t_max) > 45 (so exp(-45) < 3e-20)
    t_max = math.acosh(max(1.0, 45.0 / u)) + 1.0
    if n_steps % 2 == 1:
        n_steps += 1
    h = t_max / n_steps
    total = math.exp(-u)  # t = 0
    for i in range(1, n_steps):
        t = i * h
        val = math.exp(-u * math.cosh(t))
        total += (4.0 if i % 2 == 1 else 2.0) * val
    total += math.exp(-u * math.cosh(t_max))
    return total * h / 3.0


def bessel_k0_series(u: float, n_terms: int = 40) -> float:
    """Compute K_0(u) via exact Frobenius series for moderate u > 0."""
    assert u > 0.0
    x = 0.5 * u
    x2 = x * x
    i0 = 1.0
    term = 1.0
    h_sum = 0.0
    series_part = 0.0
    for m in range(1, n_terms + 1):
        term *= x2 / (m * m)
        i0 += term
        h_sum += 1.0 / m
        series_part += term * h_sum
    return -(math.log(x) + EULER_GAMMA) * i0 + series_part


def check_bessel_k0() -> dict:
    """Verify K_0(1), kappa_0 = K_0(1)/(2*pi), monotonicity, and elementary upper bound."""
    k0_1_int = bessel_k0_integral(1.0)
    k0_1_ser = bessel_k0_series(1.0)
    assert abs(k0_1_int - k0_1_ser) < 1e-13, (k0_1_int, k0_1_ser)
    kappa_0 = k0_1_int / (2.0 * math.pi)
    assert abs(k0_1_int - 0.42102443824070834) < 1e-12
    assert kappa_0 > 0.067

    # Check K_0(u) <= sqrt(pi / (2*u)) * exp(-u) on a dense grid of u > 0
    max_ratio = 0.0
    for i in range(1, 2001):
        u = 0.01 * i
        val = bessel_k0_integral(u, n_steps=600)
        bound = math.sqrt(math.pi / (2.0 * u)) * math.exp(-u)
        assert val <= bound * (1.0 + 1e-12), (u, val, bound)
        max_ratio = max(max_ratio, val / bound)

    # Check strict monotonicity on (0, 1]
    prev = bessel_k0_integral(0.05, n_steps=600)
    for i in range(2, 21):
        cur = bessel_k0_integral(0.05 * i, n_steps=600)
        assert cur < prev
        prev = cur

    return {
        "K0_1": k0_1_int,
        "kappa_0": kappa_0,
        "series_integral_diff": abs(k0_1_int - k0_1_ser),
        "max_K0_over_elem_bound": max_ratio,
        "passed": True,
    }


# ---------------------------------------------------------------------------
# 2. Exact multigraph counting |G(m, 2k)| and Stirling bounds
# ---------------------------------------------------------------------------


def double_factorial_odd(n: int) -> int:
    """Compute (2n - 1)!! for n >= 0 (with (-1)!! = 1)."""
    res = 1
    for j in range(1, 2 * n, 2):
        res *= j
    return res


def exact_loopless_matchings(m: int, d: int) -> int:
    """
    Exact count |G(m, d)| of perfect matchings of m*d labelled half-edges
    (m vertices, each with d labelled half-edges) having NO self-loops.
    Computed by exact inclusion-exclusion over the number of self-loop edges
    at each vertex via polynomial multiplication:
      P_d(x) = sum_{j=0}^{floor(d/2)} (-1)^j * C(d, 2j) * (2j - 1)!! * x^{2j}
      |G(m, d)| = sum_{L=0}^{floor(m*d/2)} [x^{2L}] (P_d(x)^m) * (m*d - 2L - 1)!!
    """
    assert (m * d) % 2 == 0
    # Build polynomial P_d in powers of y = x^2 (degree floor(d/2))
    max_j = d // 2
    poly = [0] * (max_j + 1)
    for j in range(max_j + 1):
        sign = -1 if (j % 2 == 1) else 1
        poly[j] = sign * math.comb(d, 2 * j) * double_factorial_odd(j)

    # Compute poly^m
    acc = [1]
    for _ in range(m):
        nxt = [0] * (len(acc) + len(poly) - 1)
        for i, a in enumerate(acc):
            if a == 0:
                continue
            for j, b in enumerate(poly):
                nxt[i + j] += a * b
        acc = nxt

    total = 0
    half_total = (m * d) // 2
    for L, coeff in enumerate(acc):
        rem_pairs = half_total - L
        total += coeff * double_factorial_odd(rem_pairs)
    return total


def check_multigraphs_and_stirling() -> dict:
    """Verify |G(2r, 2k)| >= (2rk)!, |G(m, 2k)| <= (2mk-1)!!, and factorial bounds."""
    cases = [
        (2, 1), (2, 2), (2, 3),
        (4, 1), (4, 2), (4, 3),
        (6, 1), (6, 2),
        (8, 1),
    ]
    records = []
    for m, k in cases:
        exact = exact_loopless_matchings(m, 2 * k)
        r = m // 2
        bipartite_lb = math.factorial(2 * r * k)
        upper_bound = double_factorial_odd(m * k)
        assert bipartite_lb <= exact <= upper_bound, (m, k, bipartite_lb, exact, upper_bound)
        if m == 2:
            assert exact == math.factorial(2 * k)
        if (m, k) == (4, 1):
            assert exact == 60 and bipartite_lb == 24
        records.append({
            "m": m,
            "k": k,
            "bipartite_lb": bipartite_lb,
            "exact_G": exact,
            "upper_bound": upper_bound,
        })

    # Verify elementary factorial bounds: (M/e)^M <= M! <= e * M * (M/e)^M for M = 1..500
    for M in range(1, 501):
        lg = math.lgamma(M + 1)
        lb = M * (math.log(M) - 1.0)
        ub = 1.0 + math.log(M) + M * (math.log(M) - 1.0)
        assert lb - 1e-12 <= lg <= ub + 1e-12, (M, lb, lg, ub)

    # Verify combinatorial ratio bound: ln((2rk)! / ((2k)!)^r) >= 2rk*ln(r) - r*ln(2*e*k)
    for r in [1, 2, 5, 10, 50]:
        for k in [1, 2, 5, 10, 25]:
            lhs = math.lgamma(2 * r * k + 1) - r * math.lgamma(2 * k + 1)
            rhs = 2 * r * k * math.log(r) - r * math.log(2.0 * math.e * k)
            assert lhs >= rhs - 1e-11, (r, k, lhs, rhs)

    return {"small_cases": records, "stirling_max_M": 500, "passed": True}


# ---------------------------------------------------------------------------
# 3. Gevrey-2 bump function eta(t) = exp(-1/(1-t^2)) & Cauchy bound 18^m (m!)^2
# ---------------------------------------------------------------------------


def eta_integral(n_steps: int = 4000) -> float:
    """Compute I_eta = int_{-1}^1 exp(-1/(1-t^2)) dt via composite Simpson rule."""
    if n_steps % 2 == 1:
        n_steps += 1
    h = 2.0 / n_steps
    total = 0.0
    for i in range(1, n_steps):
        t = -1.0 + i * h
        val = math.exp(-1.0 / (1.0 - t * t))
        total += (4.0 if i % 2 == 1 else 2.0) * val
    return total * h / 3.0


def eta_derivatives_at(t: float, max_m: int) -> list[float]:
    """
    Compute exact derivatives eta^(0)(t), ..., eta^(max_m)(t) for |t| < 1
    using the exact ODE: (1 - t^2)^2 * eta'(t) = -2*t * eta(t).
    Differentiating n times via Leibniz rule gives:
      sum_{j=0}^{min(n, 4)} C(n, j) * p^(j)(t) * eta^(n+1-j)(t)
        = -2*t * eta^(n)(t) - 2*n * eta^(n-1)(t)
    where p(t) = (1 - t^2)^2 = 1 - 2t^2 + t^4.
    """
    assert abs(t) < 1.0
    p = [
        (1.0 - t * t) ** 2,
        -4.0 * t * (1.0 - t * t),
        -4.0 + 12.0 * t * t,
        24.0 * t,
        24.0,
    ]
    derivs = [0.0] * (max_m + 1)
    derivs[0] = math.exp(-1.0 / (1.0 - t * t))
    for n in range(max_m):
        rhs = -2.0 * t * derivs[n] - (2.0 * n * derivs[n - 1] if n >= 1 else 0.0)
        for j in range(1, min(n, 4) + 1):
            rhs -= math.comb(n, j) * p[j] * derivs[n + 1 - j]
        derivs[n + 1] = rhs / p[0]
    return derivs


def check_gevrey_bump() -> dict:
    """Verify I_eta > 1/4, Cauchy kernel bound, and ||eta^(m)||_inf <= 18^m (m!)^2."""
    i_eta = eta_integral()
    assert abs(i_eta - 0.4439938161680794) < 1e-10
    assert i_eta > 0.25 and (1.0 / (i_eta * i_eta)) < 16.0

    # 1) Verify complex Cauchy bound: Re(1/(1-z^2)) >= 1 / (9 * (1 - |t|)) on |z - t| = (1 - |t|)/2
    min_margin = float("inf")
    for it in range(-99, 100):
        t = 0.01 * it
        d_t = 1.0 - abs(t)
        R = 0.5 * d_t
        for k_ang in range(64):
            theta = 2.0 * math.pi * k_ang / 64.0
            z = t + R * cmath.exp(1j * theta)
            re_val = (1.0 / (1.0 - z * z)).real
            lb = 1.0 / (9.0 * d_t)
            assert re_val >= lb - 1e-12, (t, theta, re_val, lb)
            min_margin = min(min_margin, re_val / lb)

    # 2) Verify ||eta^(m)||_inf <= 18^m * (m!)^2 for m = 0..16 across dense t in (-1, 1)
    max_m = 16
    sup_deriv = [0.0] * (max_m + 1)
    sample_ts = [i / 200.0 for i in range(0, 199)] + [1.0 - 10.0 ** (-p) for p in [2.5, 3.0, 3.5]]
    for t in sample_ts:
        ds = eta_derivatives_at(t, max_m)
        for m in range(max_m + 1):
            sup_deriv[m] = max(sup_deriv[m], abs(ds[m]))

    max_ratios = []
    for m in range(max_m + 1):
        log_bound = m * math.log(18.0) + 2.0 * math.lgamma(m + 1)
        val = sup_deriv[m]
        if val > 0.0:
            log_ratio = math.log(val) - log_bound
            assert log_ratio <= 0.0, (m, val, math.exp(log_bound))
            max_ratios.append((m, round(log_ratio, 4)))

    return {
        "I_eta": i_eta,
        "inv_I_eta_sq": 1.0 / (i_eta * i_eta),
        "min_cauchy_re_over_lb": min_margin,
        "max_m_checked": max_m,
        "sample_log_ratios_eta_over_bound": max_ratios[:6] + max_ratios[-3:],
        "passed": True,
    }


# ---------------------------------------------------------------------------
# 4. Minkowski temperedness convergence in d = 2
# ---------------------------------------------------------------------------


def check_minkowski_convergence() -> dict:
    """
    Verify:
      (a) arsinh(u) <= ln(3u) <= (E/e) * (3u)^(1/E) for u >= 1, E >= 1
      (b) Absolute convergence of sum_{k=1}^inf M(m, k) for m = 2,3,4,5,6,8,10
          where m_k = exp(k^2), c_k = ((2k)!)^(-1/2).
    """
    for E in [1, 2, 4, 10, 50, 200]:
        for u in [1.0, 1.5, 2.0, 10.0, 1e3, 1e6]:
            lhs = math.asinh(u)
            mid = math.log(3.0 * u)
            rhs = (E / math.e) * ((3.0 * u) ** (1.0 / E))
            assert lhs <= mid + 1e-13 and mid <= rhs + 1e-12, (E, u, lhs, mid, rhs)

    # Compute exact log M(m, k) where
    # M(m, k) = c_k^m * (2mk - 1)!! * (9/2) * (m-1)^(3/2) * (mk / (2*pi*e))^(mk) / ((mk)^2 * m_k^3)
    # Note: ln((2mk-1)!!) = lgamma(2mk+1) - mk*ln(2) - lgamma(mk+1)
    series_summary = []
    for m in [2, 3, 4, 5, 6, 8, 10]:
        log_terms = []
        k = 1
        while True:
            mk = m * k
            log_ck_m = -0.5 * m * math.lgamma(2 * k + 1)
            log_df = math.lgamma(2 * mk + 1) - mk * math.log(2.0) - math.lgamma(mk + 1)
            log_vol = (
                math.log(4.5)
                + 1.5 * math.log(m - 1)
                + mk * math.log(mk / (2.0 * math.pi * math.e))
                - 2.0 * math.log(mk)
                - 3.0 * (k * k)
            )
            lt = log_ck_m + log_df + log_vol
            log_terms.append(lt)
            if k > 10 and lt < -200.0:
                break
            k += 1
        max_lt = max(log_terms)
        log_sum = max_lt + math.log(sum(math.exp(lt - max_lt) for lt in log_terms))
        series_summary.append({
            "m": m,
            "k_peak": log_terms.index(max_lt) + 1,
            "k_cutoff_lt_minus200": k,
            "log10_sum_M": round(log_sum / math.log(10.0), 3),
        })

    # Verify integral int_{R^{2n}} (1 + |x|^2)^{-(n+1)} d^{2n}x = pi^n / n!
    # via 1D radial integral (2*pi^n / (n-1)!) * int_0^inf r^{2n-1} / (1 + r^2)^{n+1} dr
    # substituting r = tan(theta), dr = sec^2(theta) dtheta -> int_0^{pi/2} sin^{2n-1}(t) cos(t) dt = 1/(2n)
    for n in [1, 2, 3, 4]:
        # Simpson integration of sin(t)^{2n-1} * cos(t) on [0, pi/2]
        N = 1000
        h = (0.5 * math.pi) / N
        acc = 0.0
        for i in range(1, N):
            t = i * h
            val = (math.sin(t) ** (2 * n - 1)) * math.cos(t)
            acc += (4.0 if i % 2 == 1 else 2.0) * val
        integral = (acc * h / 3.0) * (2.0 * (math.pi ** n) / math.factorial(n - 1))
        exact = (math.pi ** n) / math.factorial(n)
        assert abs(integral - exact) < 1e-10, (n, integral, exact)

    return {"series_convergence": series_summary, "passed": True}


# ---------------------------------------------------------------------------
# 5. Explicit violation of OS linear growth (E0') for concrete (s, alpha, beta)
# ---------------------------------------------------------------------------


def log_violation_margin(n: int, k: int, s: int, alpha: float, beta: float, kappa_0: float) -> float:
    """
    Exact proved lower bound on ln(S_n(f_{n,k}) / (alpha * (n!)^beta * |f_{n,k}|_{n*s}))
    for even n = 2r >= 4 and k >= 1 satisfying 2*k^2 >= ln(n).
    """
    assert n >= 4 and n % 2 == 0 and k >= 1
    assert 2.0 * k * k >= math.log(n), "Need 2k^2 >= ln(n) so |x|^2 <= n/m_k^2 <= 1"
    r = n // 2
    # Exact proved lower bound on ln S_n(f_{n,k}):
    #   S_n(f_{n,k}) >= ((2k)!)^{-r} * (2rk)! * kappa_0^{nk}
    log_Sn_lb = math.lgamma(n * k + 1) - r * math.lgamma(2 * k + 1) + n * k * math.log(kappa_0)

    # Exact proved upper bound on ln |f_{n,k}|_{ns}:
    #   |f_{n,k}|_{ns} <= 2^{ns/2} * 16^n * 18^{ns} * ((ns)!)^2 * rho_{n,k}^{-n(s+2)}
    #   where rho_{n,k}^{-1} = 4*sqrt(2) * ceil(sqrt(n)) * exp(k^2)
    q = math.isqrt(n - 1) + 1
    log_inv_rho = math.log(4.0 * math.sqrt(2.0) * q) + k * k
    log_fn_ub = (
        0.5 * n * s * math.log(2.0)
        + n * math.log(16.0)
        + n * s * math.log(18.0)
        + 2.0 * math.lgamma(n * s + 1)
        + n * (s + 2) * log_inv_rho
    )
    log_rhs_ub = math.log(alpha) + beta * math.lgamma(n + 1) + log_fn_ub
    return log_Sn_lb - log_rhs_ub


def check_linear_growth_violation(kappa_0: float) -> dict:
    """Demonstrate explicit positive margins -> +inf for concrete (s, beta) pairs."""
    test_configs = [
        (1, 1e10, 1.0),
        (2, 1e10, 2.0),
        (5, 1e10, 5.0),
        (10, 1e10, 10.0),
        (20, 1e10, 50.0),
    ]
    results = []
    for s, alpha, beta in test_configs:
        # Pick explicit log_n large enough so k = floor(ln(n) / (2*(s+2))) dominates:
        # Leading term is n * (ln n)^2 / (4*(s+2)), negative O(n ln n) coeff ~ beta + 2.5*s + 5
        # Choose k directly (so n = 2 * round(exp(2*(s+2)*k)/2) is huge; work in log space for huge n
        # and also compute exact integer n when n <= 10^15, or exact Stirling formulas for huge n).
        target_ln_n = max(4.0 * (s + 2) ** 2, 8.0 * (s + 2) * (beta + 3.0 * s + 10.0))
        k_opt = int(target_ln_n // (2 * (s + 2)))

        # Evaluate using exact elementary Stirling bounds (valid for ALL even n >= 4 without overflow)
        # Note: for n = 2 * floor(exp(target_ln_n)/2), ln(n) = target_ln_n
        ln_n = target_ln_n
        # Per-point margin Delta(n) / n:
        #   >= k*ln(n) - (s+2)*k^2 - k*ln(2/kappa_0) - 0.5*ln(2*e*k)
        #      - (beta + 2.5*s + 1)*ln(n) - ln(B_s) - ln(alpha)/n
        ln_Bs = (
            math.log(16.0)
            + s * math.log(18.0 * math.sqrt(2.0))
            + (s + 2) * math.log(8.0 * math.sqrt(2.0))
            + 2.0 * s * math.log(s)
        )
        per_point_lb = (
            k_opt * ln_n
            - (s + 2) * (k_opt ** 2)
            - k_opt * math.log(2.0 / kappa_0)
            - 0.5 * math.log(2.0 * math.e * k_opt)
            - (beta + 2.5 * s + 1.0) * ln_n
            - ln_Bs
            - math.log(alpha) * math.exp(-ln_n)
        )
        assert per_point_lb > 10.0, (s, beta, per_point_lb)

        # Also check exact integer-n evaluation for s=1, beta=1 at a concrete n that fits in float!
        exact_int_check = None
        if s == 1 and beta == 1.0:
            # Find smallest power of 2 where exact log_violation_margin > 1000
            for p in range(10, 120):
                n_val = 2 ** p
                k_val = max(1, int(math.log(n_val) // (2 * (s + 2))))
                if 2.0 * k_val * k_val >= math.log(n_val):
                    margin = log_violation_margin(n_val, k_val, s, alpha, beta, kappa_0)
                    if margin > 1000.0:
                        exact_int_check = {
                            "n": f"2^{p}",
                            "k": k_val,
                            "log_margin": round(margin, 2),
                        }
                        break
            assert exact_int_check is not None

        # Asymptotic check: verify Delta(n) / (n * (ln n)^2) -> 1 / (4*(s+2))
        ln_n_asym = 1e5 * (s + 2)
        k_asym = int(ln_n_asym // (2 * (s + 2)))
        ratio_asym = (
            k_asym * ln_n_asym
            - (s + 2) * (k_asym ** 2)
            - k_asym * math.log(2.0 / kappa_0)
            - 0.5 * math.log(2.0 * math.e * k_asym)
            - (beta + 2.5 * s + 1.0) * ln_n_asym
            - ln_Bs
        ) / (ln_n_asym ** 2)
        expected = 1.0 / (4.0 * (s + 2))
        assert abs(ratio_asym - expected) < 1e-3, (s, ratio_asym, expected)

        results.append({
            "s": s,
            "alpha": alpha,
            "beta": beta,
            "ln_n_witness": round(ln_n, 2),
            "k_witness": k_opt,
            "per_point_log_margin_lb": round(per_point_lb, 2),
            "asymptotic_coeff": round(ratio_asym, 6),
            "expected_1_over_4sp2": round(expected, 6),
            "exact_integer_n_witness": exact_int_check,
        })

    return {"configs": results, "passed": True}


# ---------------------------------------------------------------------------
# 6. Negative controls: GFF linear growth & d >= 3 Wick-tower obstruction
# ---------------------------------------------------------------------------


def check_negative_controls() -> dict:
    """
    Negative Control A: Proposition 6.1 GFF weight inequality (reproducing the
      referee's 4-pair counterexample to the old summed inequality and verifying
      the repaired individual pair-weight product + AM-GM estimate) & pairing bound.
    Negative Control B: 1-particle phase-space growth in d=2 vs d=3,4.
    """
    # Control A0: Reproduce the referee's 4-pair counterexample to the false summed inequality
    #   v_j = (0, j/100), u_j = (0.9, 0), t_j = 0.1 for j = 1, 2, 3, 4 (d = 2)
    n_ce = 4
    ce_x_uv_sq = 0.0
    ce_x_tuv_sq = 0.0
    ce_prod_lhs = 1.0
    ce_prod_mid = 1.0
    for j in range(1, n_ce + 1):
        vx, vy = 0.0, j / 100.0
        ux, uy = 0.9, 0.0
        t = 0.1
        pair_uv = (vx + ux) ** 2 + (vy + uy) ** 2 + vx * vx + vy * vy
        pair_tuv = (vx + t * ux) ** 2 + (vy + t * uy) ** 2 + vx * vx + vy * vy
        assert 1.0 + pair_uv <= 3.0 * (1.0 + pair_tuv) + 1e-12
        ce_x_uv_sq += pair_uv
        ce_x_tuv_sq += pair_tuv
        ce_prod_lhs *= (1.0 + pair_uv)
        ce_prod_mid *= (1.0 + pair_tuv)

    old_summed_lhs = 1.0 + ce_x_uv_sq
    old_summed_rhs = 3.0 * (1.0 + ce_x_tuv_sq)
    assert old_summed_lhs > old_summed_rhs  # confirms failure: 4.246 > 3.1152

    # Repaired product inequality on the exact 4-pair counterexample:
    #   prod_j (1 + |x_{i_j}|^2 + |x_{l_j}|^2) <= 3^n * prod_j (1 + |v_j + t_j u_j|^2 + |v_j|^2)
    #                                         <= 3^n * (1 + |x(t*u, v)|^2 / n)^n
    #                                         <= 3^n * (1 + |x(t*u, v)|^2)^n
    repaired_amgm = (3.0 ** n_ce) * ((1.0 + ce_x_tuv_sq / n_ce) ** n_ce)
    repaired_rhs = (3.0 ** n_ce) * ((1.0 + ce_x_tuv_sq) ** n_ce)
    assert ce_prod_lhs <= (3.0 ** n_ce) * ce_prod_mid + 1e-12
    assert (3.0 ** n_ce) * ce_prod_mid <= repaired_amgm + 1e-12
    assert repaired_amgm <= repaired_rhs + 1e-12

    # Control A1: Verify repaired product inequality across 2000 deterministic random multi-pair configs
    rng = random.Random(4049)
    max_prod_ratio = 0.0
    for d in (2, 3, 4):
        for n_pairs in (1, 2, 4, 8, 12):
            for _ in range(120):
                prod_lhs = 1.0
                prod_mid = 1.0
                sum_tuv_sq = 0.0
                for _j in range(n_pairs):
                    v = [rng.uniform(-3.0, 3.0) for _ in range(d)]
                    # Half in J (|u| < 1), half outside J (|u| >= 1, t = 1)
                    if rng.random() < 0.7:
                        raw = [rng.gauss(0.0, 1.0) for _ in range(d)]
                        norm_raw = math.sqrt(sum(c * c for c in raw)) or 1.0
                        rad = rng.uniform(0.0, 0.999)
                        u = [rad * c / norm_raw for c in raw]
                        t = rng.uniform(0.0, 1.0)
                    else:
                        u = [rng.uniform(-2.0, 2.0) for _ in range(d)]
                        t = 1.0
                    p_uv = sum((v[a] + u[a]) ** 2 + v[a] ** 2 for a in range(d))
                    p_tuv = sum((v[a] + t * u[a]) ** 2 + v[a] ** 2 for a in range(d))
                    assert 1.0 + p_uv <= 3.0 * (1.0 + p_tuv) + 1e-11
                    prod_lhs *= (1.0 + p_uv)
                    prod_mid *= (1.0 + p_tuv)
                    sum_tuv_sq += p_tuv
                amgm_ub = (3.0 ** n_pairs) * ((1.0 + sum_tuv_sq / n_pairs) ** n_pairs)
                full_ub = (3.0 ** n_pairs) * ((1.0 + sum_tuv_sq) ** n_pairs)
                assert prod_lhs <= (3.0 ** n_pairs) * prod_mid * (1.0 + 1e-11)
                assert (3.0 ** n_pairs) * prod_mid <= amgm_ub * (1.0 + 1e-11)
                assert amgm_ub <= full_ub * (1.0 + 1e-11)
                max_prod_ratio = max(max_prod_ratio, prod_lhs / full_ub)

    # Control A2: (2n-1)!! * C^n <= alpha * ((2n)!)^1 for C = 100
    C = 100.0
    max_excess = max(
        math.lgamma(2 * n + 1) - n * math.log(2.0) - math.lgamma(n + 1)
        + n * math.log(C) - math.lgamma(2 * n + 1)
        for n in range(1, 200)
    )
    assert max_excess < 60.0  # bounded independently of n (peaks near n ~ C/2 = 50)

    # Control B: 1-particle phase space integral I_d(Lambda; m=1) = int_{|p|<=Lambda} d^{d-1}p / (2*sqrt(|p|^2+1))
    # Exact closed forms:
    #   d = 2: I_2(L) = arsinh(L)
    #   d = 3: I_3(L) = pi * (sqrt(L^2 + 1) - 1) ~ pi * L
    #   d = 4: I_4(L) = pi * (L * sqrt(L^2 + 1) - arsinh(L)) ~ pi * L^2
    phase_space = {}
    for d in [2, 3, 4]:
        vals = []
        for L in [10.0, 100.0, 1000.0, 10000.0]:
            if d == 2:
                val = math.asinh(L)
            elif d == 3:
                val = math.pi * (math.hypot(L, 1.0) - 1.0)
            else:
                val = math.pi * (L * math.hypot(L, 1.0) - math.asinh(L))
            vals.append((L, val))
        # Empirical scaling exponent between L=1000 and L=10000
        slope = math.log(vals[-1][1] / vals[-2][1]) / math.log(10.0)
        if d == 2:
            assert slope < 0.15  # logarithmic
        elif d == 3:
            assert abs(slope - 1.0) < 1e-3
        else:
            assert abs(slope - 2.0) < 1e-3
        phase_space[f"d={d}"] = {"empirical_UV_exponent": round(slope, 5)}

    return {
        "referee_4pair_counterexample": {
            "old_summed_lhs": round(old_summed_lhs, 6),
            "old_summed_rhs": round(old_summed_rhs, 6),
            "old_summed_fails": old_summed_lhs > old_summed_rhs,
            "repaired_prod_lhs": round(ce_prod_lhs, 6),
            "repaired_amgm_rhs": round(repaired_amgm, 6),
            "repaired_full_rhs": round(repaired_rhs, 6),
            "repaired_holds": ce_prod_lhs <= repaired_amgm <= repaired_rhs,
        },
        "repaired_product_max_ratio_over_1800_trials": round(max_prod_ratio, 6),
        "gff_pairing_max_log_excess_C100": round(max_excess, 4),
        "phase_space_scaling": phase_space,
        "passed": True,
    }


# ---------------------------------------------------------------------------
# 7. Jaffe (1965) / Smirnov-Soloviev (math-ph/0010001v3) Wick entire series check
# ---------------------------------------------------------------------------


def _enum_bipartite_contingency(r: int, deg: int) -> list[list[list[int]]]:
    """Enumerate all r x r nonnegative integer matrices with every row and col sum == deg."""
    rows: list[list[int]] = []

    def gen_row(idx: int, rem: int, cur: list[int]) -> None:
        if idx == r - 1:
            rows.append(cur + [rem])
            return
        for val in range(rem + 1):
            gen_row(idx + 1, rem - val, cur + [val])

    gen_row(0, deg, [])
    mats: list[list[list[int]]] = []

    def backtrack(row_idx: int, col_sums: list[int], acc: list[list[int]]) -> None:
        if row_idx == r:
            if all(c == deg for c in col_sums):
                mats.append([list(rw) for rw in acc])
            return
        for rw in rows:
            nxt = [col_sums[j] + rw[j] for j in range(r)]
            if all(c <= deg for c in nxt):
                acc.append(rw)
                backtrack(row_idx + 1, nxt, acc)
                acc.pop()

    backtrack(0, [0] * r, [])
    return mats


def check_jaffe_wick_series(kappa_0: float) -> dict:
    """
    Verify Proposition 5.2 for the single-field massive 2D Wick entire series
    d_{2k} = 1 / ((2k)!)^2 (Jaffe 1965; Smirnov-Soloviev Eq. (12)):
      (a) Exact bipartite identity sum_K kappa!/K! == (2*r*k)! and kappa! >= (K!)^2
      (b) Sub-polynomial fixed-order singularity bound I_0(2*sqrt(M(delta)))^{C(n,2)}
      (c) Violation of (E0') at rate c_0 * n^(4/3) - O(n ln n) with c_0 = (e^2*kappa_0/16)^(1/3).
    """
    # (a) Exact bipartite combinatorial identity and kappa! >= (K!)^2
    bipartite_checks = []
    for r, k in [(2, 1), (2, 2), (3, 1)]:
        deg = 2 * k
        mats = _enum_bipartite_contingency(r, deg)
        kappa_fac = (math.factorial(deg)) ** (2 * r)
        total = 0
        for mat in mats:
            k_fac = 1
            for rw in mat:
                for val in rw:
                    k_fac *= math.factorial(val)
            assert kappa_fac >= k_fac * k_fac
            assert kappa_fac % k_fac == 0
            total += kappa_fac // k_fac
        expected = math.factorial(2 * r * k)
        assert total == expected, (r, k, total, expected)
        bipartite_checks.append({
            "r": r,
            "k": k,
            "num_matrices": len(mats),
            "sum_kappa_over_K": total,
            "exact_2rk_fact": expected,
        })

    # (b) Sub-polynomial singularity check: for fixed n=4, eps=1.5 (< 2 for L^1_loc),
    #     delta^eps * I_0(2*sqrt(K_0(delta)/(2*pi)))^6 -> 0 as delta -> 0
    subpoly_vals = []
    for p in (2, 4, 8, 12):
        delta = 10.0 ** (-p)
        m_delta = bessel_k0_series(delta) / (2.0 * math.pi)
        u = 2.0 * math.sqrt(m_delta)
        # Compute I_0(u) = sum_{j>=0} (u/2)^{2j} / (j!)^2
        i0_u = 1.0
        term = 1.0
        for j in range(1, 60):
            term *= (0.5 * u) ** 2 / (j * j)
            i0_u += term
        log_bound = 6.0 * math.log(i0_u)  # C(4, 2) = 6
        log_weighted = log_bound + 1.5 * math.log(delta)
        subpoly_vals.append({"delta": delta, "log_I0_pow6": round(log_bound, 4), "log_delta_1p5_prod": round(log_weighted, 4)})
    assert subpoly_vals[-1]["log_delta_1p5_prod"] < subpoly_vals[0]["log_delta_1p5_prod"] and subpoly_vals[-1]["log_delta_1p5_prod"] < -20.0

    # (c) Asymptotic Omega(n^(4/3)) violation of (E0') for d_{2k} = 1/((2k)!)^2
    c0_exact = ((math.e ** 2) * kappa_0 / 16.0) ** (1.0 / 3.0)
    assert c0_exact > 0.31
    wick_configs = []
    for s, alpha, beta in [(1, 1e10, 1.0), (5, 1e10, 5.0), (20, 1e10, 50.0)]:
        ln_Bs = (
            math.log(16.0)
            + s * math.log(18.0 * math.sqrt(2.0))
            + (s + 2) * math.log(8.0 * math.sqrt(2.0))
            + 2.0 * s * math.log(s)
        )
        # Evaluate at huge even n = 2 * 10^21 (works directly in log space without overflow)
        n_asym = 2 * (10 ** 21)
        ln_n = math.log(n_asym)
        k_opt = int(((math.e ** 2) * kappa_0 * n_asym / 16.0) ** (1.0 / 3.0))
        assert k_opt >= 100
        # Exact Stirling lower bound on ln S_n^Wick(f_n) / n:
        #   >= k * ln(e^3 * kappa_0 * n / (16 * k^3)) - 2 * ln(2 * e * k)
        per_pt_lhs = k_opt * math.log((math.e ** 3) * kappa_0 * n_asym / (16.0 * (k_opt ** 3))) - 2.0 * math.log(2.0 * math.e * k_opt)
        per_pt_rhs = (beta + 2.5 * s + 1.0) * ln_n + ln_Bs + math.log(alpha) / n_asym
        margin_over_n43 = (per_pt_lhs - per_pt_rhs) / (n_asym ** (1.0 / 3.0))
        assert margin_over_n43 > 0.99 * c0_exact, (s, beta, margin_over_n43, c0_exact)
        wick_configs.append({
            "s": s,
            "beta": beta,
            "k_opt": k_opt,
            "margin_over_n_4_3": round(margin_over_n43, 6),
            "c0_exact": round(c0_exact, 6),
        })

    return {
        "bipartite_identity_checks": bipartite_checks,
        "subpoly_n4_eps1p5": subpoly_vals,
        "e0_prime_violation_n43": wick_configs,
        "passed": True,
    }


def main() -> int:
    t0 = time.monotonic()
    res_k0 = check_bessel_k0()
    res_mg = check_multigraphs_and_stirling()
    res_gb = check_gevrey_bump()
    res_mk = check_minkowski_convergence()
    res_lg = check_linear_growth_violation(res_k0["kappa_0"])
    res_nc = check_negative_controls()
    res_jw = check_jaffe_wick_series(res_k0["kappa_0"])
    elapsed = time.monotonic() - t0

    report = {
        "problem": "PC-4049",
        "verdict": "ALL_CHECKS_PASSED",
        "elapsed_seconds": round(elapsed, 4),
        "checks": {
            "bessel_k0": res_k0,
            "multigraphs_and_stirling": res_mg,
            "gevrey_bump": res_gb,
            "minkowski_convergence": res_mk,
            "linear_growth_violation": res_lg,
            "negative_controls": res_nc,
            "jaffe_smirnov_soloviev_wick_series": res_jw,
        },
    }
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
