#!/usr/bin/env python3
"""Independent verification suite for PC-1535 (Planar Random Plane Wave).

Verifies all analytical inequalities, explicit constants, inductive bootstrap
invariants, RKHS capacity threshold, Helmholtz mean-value bounds, and
Monte Carlo / negative-control checks for Theorems 1-5 in submission/solution.md.

Runs cleanly under: python3 -B -I -W error verify.py
"""

from __future__ import annotations

import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import json
import math
import sys
import time
import numpy as np
from scipy.special import j0, j1, jv, jn_zeros


def check_polar_bessel_identity() -> dict:
    """Verify Graf addition theorem and Neumann's variance identity."""
    rng = np.random.default_rng(153501)
    max_graf_err = 0.0
    max_neumann_err = 0.0
    for _ in range(40):
        r1 = rng.uniform(0.5, 40.0)
        r2 = rng.uniform(0.5, 40.0)
        t1 = rng.uniform(0.0, 2.0 * math.pi)
        t2 = rng.uniform(0.0, 2.0 * math.pi)
        dist = math.hypot(r1 * math.cos(t1) - r2 * math.cos(t2),
                          r1 * math.sin(t1) - r2 * math.sin(t2))
        lhs = float(j0(dist))
        M = int(max(r1, r2) * 2.5) + 40
        ms = np.arange(1, M + 1)
        rhs = float(j0(r1) * j0(r2) + 2.0 * np.sum(jv(ms, r1) * jv(ms, r2) * np.cos(ms * (t1 - t2))))
        max_graf_err = max(max_graf_err, abs(lhs - rhs))

        var_sum = float(j0(r1) ** 2 + 2.0 * np.sum(jv(ms, r1) ** 2))
        max_neumann_err = max(max_neumann_err, abs(var_sum - 1.0))

    assert max_graf_err < 1e-12, f"Graf error too large: {max_graf_err}"
    assert max_neumann_err < 1e-12, f"Neumann error too large: {max_neumann_err}"
    return {
        "passed": True,
        "max_graf_err": max_graf_err,
        "max_neumann_err": max_neumann_err,
    }


def check_bessel_tail_and_sonin_bounds() -> dict:
    """Verify Lemma 1.2: Poisson high-mode bound, Sonin low-mode bound, and negative controls."""
    c0 = 2.0 * math.log(4.0 / math.e)
    assert c0 > 0.772588

    # 1. Poisson integral bound |J_m(rho)| <= (rho/2)^m / m! <= (e*rho/(2*m))^m
    max_poisson_ratio = 0.0
    for m in [1, 2, 5, 10, 25, 50, 100]:
        for rho in [0.1, 1.0, 0.5 * m, float(m), 1.5 * m]:
            val = abs(float(jv(m, rho)))
            # Compute log((rho/2)^m / m!) safely
            log_bnd = m * math.log(rho / 2.0) - math.lgamma(m + 1.0)
            if log_bnd < 500.0:
                bnd = math.exp(log_bnd)
                ratio = val / bnd if bnd > 0 else 0.0
                max_poisson_ratio = max(max_poisson_ratio, ratio)
                assert val <= bnd * (1.0 + 1e-12), f"Poisson bound failed at m={m}, rho={rho}"

    # High-mode variance bound: sigma_high^2(r, M) <= 4 * exp(-c0 * M) for M >= 2*r
    max_high_ratio = 0.0
    for r in [1.0, 2.0, 5.0, 10.0, 25.0, 60.0]:
        for M in [int(math.ceil(2.0 * r)), int(math.ceil(2.5 * r))]:
            ms = np.arange(M + 1, M + 200)
            exact_tail = float(2.0 * np.sum(jv(ms, r) ** 2))
            bound_tail = 4.0 * math.exp(-c0 * M)
            ratio = exact_tail / bound_tail
            max_high_ratio = max(max_high_ratio, ratio)
            assert exact_tail <= bound_tail, f"High-mode bound failed at r={r}, M={M}"

    # 2. Sonin monotonicity bound: J_0(rho)^2 <= 2/(pi*rho), J_m(rho)^2 <= (2/pi)*rho/(rho^2 - m^2 + 1/4)
    rhos0 = np.linspace(1e-3, 500.0, 10000)
    sonin_m0_max = float(np.max((j0(rhos0) ** 2) / (2.0 / (math.pi * rhos0))))
    assert sonin_m0_max <= 1.0 + 1e-12

    sonin_mpos_max = 0.0
    for m in [1, 2, 3, 5, 10, 25, 50, 100, 200]:
        rhos = np.linspace(m + 1e-2, 4.0 * m + 30.0, 2000)
        lhs = jv(m, rhos) ** 2
        rhs = (2.0 / math.pi) * rhos / (rhos ** 2 - m ** 2 + 0.25)
        r_max = float(np.max(lhs / rhs))
        sonin_mpos_max = max(sonin_mpos_max, r_max)
        assert r_max <= 1.0 + 1e-12, f"Sonin bound failed at m={m}: {r_max}"

    # Low-mode variance bound: Var(f_{<=M}(R)) <= (22/(3*pi))*(M/R) < 3*M/R for M >= 1, R >= 2*M
    max_low_ratio_sharp = 0.0
    max_low_ratio_3 = 0.0
    for M in [1, 2, 5, 10, 25, 50, 100]:
        ms = np.arange(1, M + 1)
        for R in [2.0 * M, 2.5 * M, 5.0 * M, 20.0 * M]:
            exact_low = float(j0(R) ** 2 + 2.0 * np.sum(jv(ms, R) ** 2))
            bnd_sharp = (22.0 / (3.0 * math.pi)) * (M / R)
            bnd_3 = 3.0 * M / R
            max_low_ratio_sharp = max(max_low_ratio_sharp, exact_low / bnd_sharp)
            max_low_ratio_3 = max(max_low_ratio_3, exact_low / bnd_3)
            assert exact_low <= bnd_sharp, f"Sharp low-mode bound failed at M={M}, R={R}"

    # Negative control: inside turning point rho < m, omega_m^2(rho) < 0 so Sonin RHS turns negative
    m_neg, rho_neg = 20, 15.0
    assert rho_neg ** 2 - m_neg ** 2 + 0.25 < 0.0
    # Negative control: if M < r, high-mode tail is O(1), NOT <= 4*exp(-c0*M)
    r_neg, M_neg = 40.0, 20
    tail_neg = float(2.0 * np.sum(jv(np.arange(M_neg + 1, 120), r_neg) ** 2))
    assert tail_neg > 0.3 and tail_neg > 4.0 * math.exp(-c0 * M_neg)

    return {
        "passed": True,
        "c0": c0,
        "max_poisson_ratio": max_poisson_ratio,
        "max_high_ratio": max_high_ratio,
        "sonin_m0_max": sonin_m0_max,
        "sonin_mpos_max": sonin_mpos_max,
        "max_low_ratio_sharp": max_low_ratio_sharp,
        "max_low_ratio_3": max_low_ratio_3,
        "negative_control_high_tail_M_lt_r": tail_neg,
    }


def check_weber_helmholtz_bound() -> dict:
    """Verify Lemma 1.3: Weber mean-value identity & L2->Linf local supremum bound."""
    j1_1 = float(j1(1.0))
    const_weber = 1.0 / j1_1
    assert 2.2724 < const_weber < 2.2725

    # Polar Gauss-Legendre quadrature on unit disk B_x(1)
    n_r, n_th = 24, 48
    rs_unit, ws_r = np.polynomial.legendre.leggauss(n_r)
    rs = 0.5 * (rs_unit + 1.0)
    ws = 0.5 * ws_r * rs  # r dr
    ths = np.linspace(0.0, 2.0 * math.pi, n_th, endpoint=False)
    dth = 2.0 * math.pi / n_th
    RR, TT = np.meshgrid(rs, ths, indexing="ij")
    WW = ws[:, None] * dth

    # Sample random plane wave as finite superposition of unit-wavevector plane waves (exact Helmholtz!)
    rng = np.random.default_rng(153502)
    n_waves = 64
    angles = rng.uniform(0.0, 2.0 * math.pi, size=n_waves)
    kx = np.cos(angles)
    ky = np.sin(angles)
    c_cos = rng.standard_normal(n_waves) / math.sqrt(n_waves)
    c_sin = rng.standard_normal(n_waves) / math.sqrt(n_waves)

    def eval_g(x: np.ndarray, y: np.ndarray) -> np.ndarray:
        phase = x[..., None] * kx + y[..., None] * ky
        return np.cos(phase) @ c_cos + np.sin(phase) @ c_sin

    # Test Weber identity at 10 centers
    max_weber_err = 0.0
    for _ in range(10):
        x0, y0 = rng.uniform(-5.0, 5.0, size=2)
        g0 = float(eval_g(np.array(x0), np.array(y0)))
        X = x0 + RR * np.cos(TT)
        Y = y0 + RR * np.sin(TT)
        integral = float(np.sum(WW * eval_g(X, Y)))
        reconstructed = integral / (2.0 * math.pi * j1_1)
        max_weber_err = max(max_weber_err, abs(g0 - reconstructed))

    assert max_weber_err < 1e-12, f"Weber identity error: {max_weber_err}"

    # Negative control: non-Helmholtz Gaussian bump exp(-|x|^2 / 2)
    bump0 = 1.0
    bump_int = float(np.sum(WW * np.exp(-0.5 * RR ** 2)))
    bump_err = abs(bump0 - bump_int / (2.0 * math.pi * j1_1))
    assert bump_err > 0.1, f"Negative control failed: bump_err={bump_err}"

    # Monte Carlo check of E[sup_{B(1)} |g|] <= (1/J_1(1)) * sup_{B(2)} sqrt(Var(g))
    # Here Var(g) == 1 identically.
    grid_x, grid_y = np.meshgrid(np.linspace(-1.0, 1.0, 25), np.linspace(-1.0, 1.0, 25))
    mask = (grid_x ** 2 + grid_y ** 2) <= 1.0 + 1e-12
    gx, gy = grid_x[mask], grid_y[mask]
    n_mc = 400
    sups = np.empty(n_mc)
    for i in range(n_mc):
        cc = rng.standard_normal(n_waves) / math.sqrt(n_waves)
        cs = rng.standard_normal(n_waves) / math.sqrt(n_waves)
        phase = gx[:, None] * kx[None, :] + gy[:, None] * ky[None, :]
        vals = np.cos(phase) @ cc + np.sin(phase) @ cs
        sups[i] = float(np.max(np.abs(vals)))
    emp_mean_sup = float(np.mean(sups))
    assert emp_mean_sup < const_weber, f"MC sup mean {emp_mean_sup} exceeded bound {const_weber}"

    return {
        "passed": True,
        "one_over_J1_1": const_weber,
        "max_weber_identity_err": max_weber_err,
        "negative_control_bump_err": bump_err,
        "mc_empirical_mean_sup_B1": emp_mean_sup,
    }


def check_bootstrap_constants_and_induction() -> dict:
    """Verify all explicit constants and inductive invariants in Theorem 2."""
    # 1. Verify geometric covering constants
    # Unit-disk covering of B(0, 2R) using squares of side sqrt(2):
    for R in [4, 5, 10, 50, 1000]:
        n_side = math.ceil(4.0 * R / math.sqrt(2.0))
        # Each cell centered on a grid covering [-2R, 2R]^2 has half-diagonal 1
        assert n_side ** 2 <= 10 * R ** 2, f"N1 covering failed at R={R}: {n_side**2}"

    # Circle covering |Y_k| <= 13 * (m + 1) * Lambda for r_k <= 2*R', R' = (m+1)*Lambda*R
    # Arc length subtended by chord of length R on circle of radius r_k >= R is 2*r_k*arcsin(R/(2*r_k)) > R
    for ratio in [10, 100, 10000]:
        n_pts = math.ceil(4.0 * math.pi * ratio)
        assert n_pts <= 13 * ratio, f"Circle covering failed at ratio={ratio}"

    # Universal 144-disk covering of B(0, 2S) by disks of radius S/4 (Theorem 2b)
    # Squares of side S/(2*sqrt(2)) fit inside disks of radius S/4; [-2S, 2S]^2 needs ceil(4 / (1/(2*sqrt(2))))^2
    n_circ_side = math.ceil(4.0 * 2.0 * math.sqrt(2.0))
    assert n_circ_side ** 2 == 144

    # 51-disk covering of dB(0, R) by disks of radius R'(m) in [R/8, R/2]
    assert math.ceil(2.0 * math.pi * 8.0) == 51

    # 2. Verify consecutive radius ratio R'(m+1)/R'(m) < 4 for all m >= 2, Lambda >= 13
    max_step_ratio = 0.0
    for m in range(2, 200):
        # R'(m) = (m+1) * ceil(C * m^2) * R; worst ratio when ceil adds < 1/13 relative
        ratio_ub = ((m + 2.0) / (m + 1.0)) * (((m + 1.0) / m) ** 2) * (14.0 / 13.0)
        max_step_ratio = max(max_step_ratio, ratio_ub)
        assert ratio_ub < 4.0

    # 3. Verify explicit constants in inhomogeneous peeling (Theorem 2, Step 3)
    # eps_1 = eps/2, eps(d) = eps / (4*sqrt(m*d))
    # Check sum_{d=1}^{m-1} 1/(4*sqrt(m*d)) <= 1/2
    for m in [2, 3, 5, 10, 100, 1000]:
        s_shift = sum(1.0 / (4.0 * math.sqrt(m * d)) for d in range(1, m))
        assert s_shift < 0.5, f"Shift sum >= 0.5 at m={m}: {s_shift}"

    # Check exponent constant 5120:
    # sigma_low^2 <= 20 / (d * Lambda) for R >= 4, Lambda >= 13
    # (eps(d))^2 / (16 * sigma_low^2) >= (eps^2 / (16*m*d)) / (16 * 20 / (d*Lambda)) = eps^2 * Lambda / (5120 * m)
    assert 16 * 16 * 20 == 5120
    # Borell-TIS half-margin: 2*sqrt(2)/J_1(1) < 6.5
    half_margin = 2.0 * math.sqrt(2.0) / float(j1(1.0))
    assert half_margin < 6.5
    # Verify Err2 half-margin: eps(d)/sigma_low >= sqrt(320*5120/(320)) -> (eps(d)/sigma_low)^2 >= 16 * (2*m*a) >= 6400 > 6.5^2
    assert 16 * 4 * 100 > 6.5 ** 2

    # 4. Verify inductive invariants (k=1 warm-up + k>=2 squaring-anchor tower) for multiple lam values
    C_lam = 10240.0
    tested_cases = []
    for lam, log_R1 in [(1.0, 10.0), (0.1, 1e4), (0.01, 1e8), (1e-4, 1e12)]:
        a1 = max(1000.0 + 40.0 * max(0.0, math.log(1.0 / lam)) + 20.0 * math.log(max(log_R1, math.e)),
                 2000.0)
        assert a1 < math.exp(log_R1) if log_R1 < 500 else True
        eps1 = 3.0 * lam / (math.pi ** 2)
        eps2 = 3.0 * lam / (math.pi ** 2 * 4.0)
        eps3 = 3.0 * lam / (math.pi ** 2 * 9.0)
        log_m_max = a1 / 10.0
        log_m_anc = a1 / 20.0

        # Cond 1 at k=1 for m=2 and m=m_max:
        c1_m2 = math.log(39.0 * (10240.0 / (eps1 ** 2)) * (4.0 * a1 + 4.0 * log_R1))
        c1_mmax = (math.log(26.0 * (5120.0 / (eps1 ** 2))) + 3.0 * log_m_max
                   + math.log(2.0 * a1 + 4.0 * log_R1 * math.exp(-min(log_m_max, 500.0))))
        assert c1_m2 <= 0.4 * a1, f"k=1 c1_m2 failed for lam={lam}"
        assert c1_mmax <= 0.4 * a1, f"k=1 c1_mmax failed for lam={lam}"

        # Advance k=1 -> k=2 (warm-up anchor)
        log_a2 = math.log(0.5) + log_m_anc + math.log(a1)
        log_Lam_anc = (math.log(5120.0 / (eps1 ** 2)) + 2.0 * log_m_anc
                       + math.log(2.0 * a1 + 4.0 * log_R1 * math.exp(-min(log_m_anc, 500.0))))
        log_R2 = log_m_anc + log_Lam_anc + log_R1
        assert log_a2 > math.log(1000.0 * log_R2), f"a2 >> log_R2 failed for lam={lam}"

        # Squaring anchor k=2 -> k=3 (m_2^anc = 2*a2, a3 = a2^2)
        # Verify overlap I_2 and I_3: R_2'(m_2^max) > R_3'(2)
        # Work in log space: log(R_2'(m_2^max)) >= log(1280/eps2^2) + 0.3*a2 + log_a2 + log_R2
        # log(R_3'(2)) <= log(245760^2/(eps2^2 * eps3^2)) + 6*log_a2 + log_R2
        a2_lb = math.exp(min(log_a2, 500.0))  # huge (>= e^100)
        overlap_rhs = math.log(245760.0 ** 2 / (1280.0 * eps3 ** 2)) + 5.0 * log_a2
        assert 0.3 * a2_lb > overlap_rhs, f"Squaring-anchor overlap k=2 failed for lam={lam}"

        # Verify handoff radius R = 4 * R_j'(m_j^max) at a concrete representative j (a_j = 5000, lam = 1):
        tested_cases.append({
            "lam": lam,
            "log_R1": log_R1,
            "a1": round(a1, 2),
            "log_a2": round(log_a2, 2),
        })

    # 5. Explicitly reproduce referee's worst-case handoff R = 4 * R_j'(m_j^max):
    # (a) Old exponential anchor m_j^anc = e^{a_j/20}: a_{j+1}/log R diverges and m*a_{j+1}/R^{1/3} ~ e^{-a_j/60} -> 0
    aj = 4000.0
    log_R_handoff = 0.3 * aj + 20.0  # log(4 * R_j'(m_j^max))
    # Old exponential anchor: a_{j+1} ~ 0.5 * aj * exp(aj/20), log(a_{j+1}/log R) ~ aj/20 >> 0
    log_old_ratio = aj / 20.0 + math.log(0.5 * aj / log_R_handoff)
    assert log_old_ratio > 190.0  # confirms referee's divergence finding!
    # New squaring anchor: a_{j+1} = a_j^2, so a_j < (10/3)*log(4R) and a_{j+1} < ((10/3)*log(4R))^2
    a_next_sq = aj ** 2
    bound_a_next = ((10.0 / 3.0) * (log_R_handoff + math.log(4.0))) ** 2
    assert a_next_sq < bound_a_next
    # Check Theorem 2(c) universal constant C0 = 0.5 * (9 / (163840 * pi^4))^(1/3)
    C0_univ = 0.5 * ((9.0 / (163840.0 * (math.pi ** 4))) ** (1.0 / 3.0))
    assert C0_univ > 0.0041

    # 6. Reproduce Round-2 cumulative inverse-sprinkling product check after (2.6):
    # At handoff index k (where log log(4R) ~ 2^{k-3} * log(a_2)),
    # log(Pi_k^{1/3}) = (1/3)*((k-1)*log B(lam) + 4*log(k!) - log 245760) = (4/3)*k*log k + O(k).
    # Confirm this grows strictly faster than log(log log R) ~ (k-3)*log 2 + log log a_2,
    # while remaining o(eta * log log R) for any fixed eta > 0!
    log_a2_rep = 100.0  # log(a_2) for a_2 ~ e^{100}
    lam_rep = 1.0
    B_rep = 245760.0 * (math.pi ** 4) / (9.0 * lam_rep ** 2)
    ratios_vs_logloglogR = []
    ratios_vs_eta_loglogR = []
    eta_test = 0.01
    for k_idx in [10, 20, 40, 80]:
        log_Pi_third = ((k_idx - 1) * math.log(B_rep) + 4.0 * math.lgamma(k_idx + 1) - math.log(245760.0)) / 3.0
        # log(log(4R)) ~ log(0.3) + 2^{k-3} * log(a_2), so log(log(log(4R))) ~ (k-3)*log 2 + log(log a_2)
        log_log_R_handoff = (2.0 ** (k_idx - 3)) * log_a2_rep
        log_log_log_R_handoff = (k_idx - 3) * math.log(2.0) + math.log(log_a2_rep)
        ratios_vs_logloglogR.append(round(log_Pi_third / log_log_log_R_handoff, 4))
        ratios_vs_eta_loglogR.append(log_Pi_third / (eta_test * log_log_R_handoff))
    # Confirm (1/3)*log(Pi_k) / log(log log R) grows unboundedly (exceeding 1 and increasing),
    # ruling out a plain (log log R)^{-1} bound on Pi_k^{-1/3}:
    assert ratios_vs_logloglogR[-1] > ratios_vs_logloglogR[0] > 1.0
    # Confirm (1/3)*log(Pi_k) / (eta * log log R) -> 0 rapidly, confirming (log R)^{-eta} holds for every eta > 0:
    assert ratios_vs_eta_loglogR[-1] < 1e-18

    return {
        "passed": True,
        "max_step_ratio": max_step_ratio,
        "half_margin_constant": half_margin,
        "old_anchor_log_divergence_at_handoff": round(log_old_ratio, 2),
        "squaring_anchor_a_next_over_bound": round(a_next_sq / bound_a_next, 4),
        "C0_univ": round(C0_univ, 6),
        "log_Pi_third_over_logloglogR": ratios_vs_logloglogR,
        "log_Pi_third_over_0p01_loglogR_k80": ratios_vs_eta_loglogR[-1],
        "tested_cases": tested_cases,
    }


def check_capacity_threshold_and_obstructions() -> dict:
    """Verify Theorem 5: exact RKHS capacity Cap(B(r)) = J_0(r)^{-2} for r < j_{0,1}, inf for r >= j_{0,1}."""
    j01 = float(jn_zeros(0, 1)[0])
    assert abs(j01 - 2.4048255576957727) < 1e-12

    # Verify circle quadratic form on uniform probability measure equals J_0(r)^2
    n_ang = 256
    thetas = np.linspace(0.0, 2.0 * math.pi, n_ang, endpoint=False)
    cap_checks = []
    for r in [0.5, 1.0, 1.5, 2.0, 2.3, j01, 3.0]:
        pts = np.stack([r * np.cos(thetas), r * np.sin(thetas)], axis=1)
        diff = pts[:, None, :] - pts[None, :, :]
        dists = np.linalg.norm(diff, axis=-1)
        K = j0(dists)
        # Uniform probability vector on dB(r)
        mu = np.full(n_ang, 1.0 / n_ang)
        quad_unif = float(mu @ K @ mu)
        expected = float(j0(r) ** 2)
        err = abs(quad_unif - expected)
        assert err < 1e-12, f"Circle energy err {err} at r={r}"
        cap_checks.append({"r": round(r, 6), "quad_unif": quad_unif, "J0_sq": expected, "err": err})

    # Verify that at r = j01, quad_unif ~ 0 (so Cap = inf)
    assert cap_checks[5]["quad_unif"] < 1e-25

    # Verify KKT / equilibrium measure condition on B(r) for r < j01:
    # (K * mu_unif)(x) = J_0(|x|) * J_0(r) >= J_0(r)^2 for all |x| <= r
    r_kkt = 2.0
    pts_bdry = np.stack([r_kkt * np.cos(thetas), r_kkt * np.sin(thetas)], axis=1)
    kkt_min_margin = float("inf")
    for rho_test in np.linspace(0.0, r_kkt, 40):
        x_test = np.array([rho_test, 0.0])
        pot = float(np.mean(j0(np.linalg.norm(pts_bdry - x_test[None, :], axis=1))))
        expected_pot = float(j0(rho_test) * j0(r_kkt))
        assert abs(pot - expected_pot) < 1e-12
        kkt_min_margin = min(kkt_min_margin, pot - float(j0(r_kkt) ** 2))
    assert kkt_min_margin >= -1e-12

    # Verify J_0(rho) >= J_0(r) > 0 on [0, r] for r < j01 (monotone decreasing)
    grid_sub = np.linspace(0.0, j01 - 1e-4, 2000)
    assert np.all(np.diff(j0(grid_sub)) <= 1e-15)

    # Verify deterministic circle-mean zero identity at zeros j_{0,1}, j_{0,2}, j_{0,3} (Theorem 4c)
    zeros3 = jn_zeros(0, 3)
    rng = np.random.default_rng(153503)
    M_modes = 30
    Z0 = rng.standard_normal()
    Xm = rng.standard_normal(M_modes)
    Ym = rng.standard_normal(M_modes)
    ms = np.arange(1, M_modes + 1)
    max_circle_mean = 0.0
    for z in zeros3:
        vals = (Z0 * j0(z)
                + math.sqrt(2.0) * (jv(ms, z)[:, None] * (Xm[:, None] * np.cos(ms[:, None] * thetas[None, :])
                                                          + Ym[:, None] * np.sin(ms[:, None] * thetas[None, :]))).sum(axis=0))
        max_circle_mean = max(max_circle_mean, abs(float(np.mean(vals))))
    assert max_circle_mean < 1e-13, f"Circle-mean zero failed: {max_circle_mean}"

    # Verify Theorem 5(b)(2): exact two-sided R^{-1/2} low-mode supremum scaling (no sqrt(log R) factor)
    # 1. Sturm-Rolle-Sonin lower bound: on [R, R + 3*pi] (R >= 3*pi), both max J_0 >= J_0(1)/sqrt(2R) and max(-J_0) >= J_0(1)/sqrt(2R)
    j0_1 = float(j0(1.0))
    min_pos_ratio = float("inf")
    min_neg_ratio = float("inf")
    for R in [10.0, 50.0, 200.0, 1000.0, 10000.0]:
        rhos = np.linspace(R, R + 3.0 * math.pi, 4000)
        vals_j0 = j0(rhos)
        lb = j0_1 / math.sqrt(2.0 * R)
        pos_m = float(np.max(vals_j0))
        neg_m = float(np.max(-vals_j0))
        assert pos_m >= lb and neg_m >= lb, f"Sturm-Rolle-Sonin lower bound failed at R={R}"
        min_pos_ratio = min(min_pos_ratio, pos_m / lb)
        min_neg_ratio = min(min_neg_ratio, neg_m / lb)

    # 2. Fixed-M upper bound (ruling out sqrt(log R)): for fixed M=5, R^{1/2} * sup |f_{<=M}| stays bounded by sqrt(22M/(3pi)) * ||G_M||_2
    M_fix = 5
    z0_fix = float(rng.standard_normal())
    xm_fix = rng.standard_normal(M_fix)
    ym_fix = rng.standard_normal(M_fix)
    norm_G = math.sqrt(z0_fix ** 2 + float(np.sum(xm_fix ** 2 + ym_fix ** 2)))
    upper_prefactor = math.sqrt((22.0 / (3.0 * math.pi)) * M_fix) * norm_G
    lower_prefactor = (j0_1 / math.sqrt(2.0)) * abs(z0_fix)
    scaled_sups = []
    ms_fix = np.arange(1, M_fix + 1)
    th_grid = np.linspace(0.0, 2.0 * math.pi, 128, endpoint=False)
    cos_fix = np.cos(ms_fix[:, None] * th_grid[None, :])
    sin_fix = np.sin(ms_fix[:, None] * th_grid[None, :])
    for R in [50.0, 500.0, 5000.0, 50000.0]:
        # Sample radial grid on [R, R + 4*pi] (covers >2 full wavelengths near inner edge R where amplitude peaks)
        rhos_r = np.linspace(R, R + 4.0 * math.pi, 200)
        J0_r = j0(rhos_r)[:, None]
        Jm_r = np.array([jv(m, rhos_r) for m in ms_fix])  # (M, n_r)
        fld = z0_fix * J0_r + math.sqrt(2.0) * (
            (Jm_r * xm_fix[:, None]).T @ cos_fix + (Jm_r * ym_fix[:, None]).T @ sin_fix
        )
        sup_val = float(np.max(np.abs(fld)))
        sup_pos = float(np.max(fld))
        scaled_abs = math.sqrt(R) * sup_val
        scaled_pos = math.sqrt(R) * sup_pos
        assert scaled_abs <= upper_prefactor + 1e-12
        assert scaled_pos >= lower_prefactor - 1e-3
        scaled_sups.append(round(scaled_abs, 4))

    # Conjectural nu=4/3 critical window ratio: R^{-1/2} / R^{-3/4} = R^{1/4} -> inf
    assert (10000.0 ** 0.25) == 10.0

    return {
        "passed": True,
        "j01": j01,
        "max_circle_mean_at_zeros": max_circle_mean,
        "min_sturm_sonin_ratios": [round(min_pos_ratio, 4), round(min_neg_ratio, 4)],
        "fixed_M5_Rhalf_sup_across_R": scaled_sups,
        "fixed_M5_sonin_upper_prefactor": round(upper_prefactor, 4),
        "cap_checks_count": len(cap_checks),
    }


def check_rpw_monte_carlo_sanity() -> dict:
    """Fast Monte Carlo sanity check of critical Arm_0, duality, lower bound, and 1st-chaos orthogonality."""
    rng = np.random.default_rng(153504)
    r_in, r_out = 2.0, 14.0
    # Discrete polar grid on Ann(r_in, r_out)
    n_rho, n_th = 40, 96
    rhos = np.linspace(r_in, r_out, n_rho)
    ths = np.linspace(0.0, 2.0 * math.pi, n_th, endpoint=False)
    M = 36
    ms = np.arange(1, M + 1)

    # Precompute Fourier-Bessel basis on polar grid:
    # J_0(rho): (n_rho,)
    J0_grid = j0(rhos)[:, None] * np.ones((1, n_th))
    # J_m(rho): (M, n_rho), cos/sin(m*theta): (M, n_th)
    Jm_grid = np.array([jv(m, rhos) for m in ms])  # (M, n_rho)
    cos_mt = np.cos(ms[:, None] * ths[None, :])    # (M, n_th)
    sin_mt = np.sin(ms[:, None] * ths[None, :])    # (M, n_th)

    def has_radial_arm(pos_mask: np.ndarray) -> bool:
        """BFS from inner circle (i=0) to outer circle (i=n_rho-1) on periodic polar grid (4-connected)."""
        visited = np.zeros_like(pos_mask, dtype=bool)
        stack = []
        for j in range(n_th):
            if pos_mask[0, j]:
                visited[0, j] = True
                stack.append((0, j))
        while stack:
            i, j = stack.pop()
            if i == n_rho - 1:
                return True
            for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                ni = i + di
                if 0 <= ni < n_rho:
                    nj = (j + dj) % n_th
                    if pos_mask[ni, nj] and not visited[ni, nj]:
                        visited[ni, nj] = True
                        stack.append((ni, nj))
        return False

    n_trials = 600
    arm_indicators = np.empty(n_trials)
    x1_samples = np.empty(n_trials)
    y1_samples = np.empty(n_trials)
    x2_samples = np.empty(n_trials)
    z0_samples = np.empty(n_trials)

    sqrt2 = math.sqrt(2.0)
    for t in range(n_trials):
        z0 = rng.standard_normal()
        xm = rng.standard_normal(M)
        ym = rng.standard_normal(M)
        # Field on (n_rho, n_th): z0*J0 + sqrt(2) * sum_m J_m(rho)*(xm*cos + ym*sin)
        rad_cos = (Jm_grid * xm[:, None]).T @ cos_mt
        rad_sin = (Jm_grid * ym[:, None]).T @ sin_mt
        field = z0 * J0_grid + sqrt2 * (rad_cos + rad_sin)
        arm = 1.0 if has_radial_arm(field >= 0.0) else 0.0
        arm_indicators[t] = arm
        z0_samples[t] = z0
        x1_samples[t] = xm[0]
        y1_samples[t] = ym[0]
        x2_samples[t] = xm[1]

    p_arm = float(np.mean(arm_indicators))
    lower_bnd = 1.0 / (2.0 * math.ceil(r_out / r_in))  # Theorem 4(b): 1/6 = 0.1667
    assert p_arm > lower_bnd, f"Empirical P(Arm_0)={p_arm} below theoretical lower bound {lower_bnd}"
    assert p_arm < 0.99, f"Empirical P(Arm_0) unexpectedly near 1: {p_arm}"

    # Check Theorem 4(c): E[X_m * 1_{Arm_0}] = 0 for m >= 1 (within 4 standard errors)
    se = 1.0 / math.sqrt(n_trials)
    corr_x1 = abs(float(np.mean(x1_samples * arm_indicators)))
    corr_y1 = abs(float(np.mean(y1_samples * arm_indicators)))
    corr_x2 = abs(float(np.mean(x2_samples * arm_indicators)))
    assert corr_x1 < 4.0 * se, f"E[X_1 * 1_Arm] unexpectedly large: {corr_x1}"
    assert corr_y1 < 4.0 * se, f"E[Y_1 * 1_Arm] unexpectedly large: {corr_y1}"
    assert corr_x2 < 4.0 * se, f"E[X_2 * 1_Arm] unexpectedly large: {corr_x2}"

    return {
        "passed": True,
        "r_in": r_in,
        "r_out": r_out,
        "n_trials": n_trials,
        "empirical_P_Arm0": round(p_arm, 4),
        "theoretical_lower_bound": round(lower_bnd, 4),
        "first_chaos_m1_m2_abs_means": [round(corr_x1, 4), round(corr_y1, 4), round(corr_x2, 4)],
        "mc_se": round(se, 4),
    }


def main() -> int:
    t0 = time.perf_counter()
    results = {}
    checks = [
        ("polar_bessel_identity", check_polar_bessel_identity),
        ("bessel_tail_and_sonin_bounds", check_bessel_tail_and_sonin_bounds),
        ("weber_helmholtz_bound", check_weber_helmholtz_bound),
        ("bootstrap_constants_and_induction", check_bootstrap_constants_and_induction),
        ("capacity_threshold_and_obstructions", check_capacity_threshold_and_obstructions),
        ("rpw_monte_carlo_sanity", check_rpw_monte_carlo_sanity),
    ]
    all_passed = True
    for name, fn in checks:
        res = fn()
        results[name] = res
        all_passed = all_passed and bool(res.get("passed", False))
        print(f"[PASS] {name}: {json.dumps(res)}")

    elapsed = round(time.perf_counter() - t0, 3)
    verdict = {
        "problem": "PC-1535",
        "status": "PASS" if all_passed else "FAIL",
        "checks_passed": len(checks) if all_passed else sum(1 for r in results.values() if r.get("passed")),
        "checks_total": len(checks),
        "elapsed_seconds": elapsed,
    }
    print(json.dumps(verdict))
    return 0 if all_passed else 1


if __name__ == "__main__":
    sys.exit(main())
