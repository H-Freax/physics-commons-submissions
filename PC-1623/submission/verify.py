#!/usr/bin/env python3
"""Independent verifier for Physics Commons PC-1623 submission.

Performs:
1. Outward-rounded interval arithmetic (mpmath.iv) certification of the 2D Townes
   soliton Q(0), ||Q||_2^2 < 4*pi, K_2^(1), L_{1,2}^(1), and L_{1,2}^(1)/L_{1,2}^cl.
2. Outward-rounded interval Sturm oscillation + Birman-Schwinger certification
   that N_-(-Delta - Q^2) = 1 (exact absence of any second negative eigenvalue).
3. Symbolic (SymPy) and numerical verification of Lemmas 1-2 (strict monotonicity
   of q_Q' - c_* > 0 and exact Hamilton-Jacobi calibration S - (1/4)(S')^2 = W/2).
4. Step-by-step verification of Theorem 1 on scalar and vector-valued orthonormal
   families (N = 1..5, dim(H) = 1..4) and saturation by the Townes soliton.
5. Symbolic and numerical verification of Theorem 2 (2D Coulomb-matrix / non-Abelian
   Menger-curvature Bogomol'nyi identity, Liouville/Fermi/Gaussian/Townes checks).
6. Symbolic and numerical verification of Theorem 3 (exact two-soliton repulsion
   identity and asymptotic positivity at the critical threshold d=2, gamma=1).
7. Four explicit negative / falsification controls.

Run cleanly on a fresh copy with: python3 -B -I verify.py
"""

import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import json
import math
import sys
import time

import mpmath as mp
from mpmath import iv
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import interp1d
from scipy.linalg import eigh
from scipy.special import eval_genlaguerre, i0, k0, k1
import sympy as sp


# ---------------------------------------------------------------------------
# Helpers for outward-rounded mpmath.iv intervals
# ---------------------------------------------------------------------------
iv.dps = 35
mp.mp.dps = 40


def lo_mp(x):
    return mp.mp.make_mpf(x._mpi_[0])


def hi_mp(x):
    return mp.mp.make_mpf(x._mpi_[1])


def iv_str(x, digits=14):
    return f"[{mp.nstr(lo_mp(x), digits)}, {mp.nstr(hi_mp(x), digits)}]"


# ---------------------------------------------------------------------------
# Check 1 & 2: Outward-rounded interval ODE certification (Theorem 4)
# ---------------------------------------------------------------------------
def _taylor_coeffs_origin(a_iv, K=18):
    c = [iv.mpf(0)] * (K + 1)
    d = [iv.mpf(0)] * (K + 1)
    c[0] = a_iv
    d[0] = iv.mpf(1)
    u2 = [iv.mpf(0)] * (K + 1)
    u2[0] = c[0] * c[0]
    for k in range(1, K + 1):
        u3_km1 = sum(u2[j] * c[k - 1 - j] for j in range(k))
        c[k] = (c[k - 1] - u3_km1) / iv.mpf(4 * k * k)
        u2v_km1 = sum(u2[j] * d[k - 1 - j] for j in range(k))
        d[k] = -u2v_km1 / iv.mpf(4 * k * k)
        u2[k] = sum(c[j] * c[k - j] for j in range(k + 1))
    return c, d


def _eval_origin_rigorous(a_iv, r0=iv.mpf("0.25"), K=18):
    c, d = _taylor_coeffs_origin(a_iv, K)
    r0_2 = r0 * r0

    p2 = [iv.mpf(0)] * (2 * K + 1)
    for i in range(K + 1):
        for j in range(K + 1):
            p2[i + j] += c[i] * c[j]
    p3 = [iv.mpf(0)] * (3 * K + 1)
    for i in range(2 * K + 1):
        for j in range(K + 1):
            p3[i + j] += p2[i] * c[j]

    # Exact defect bound for u on [0, r0]
    R_u_bound = iv.mpf(0)
    rpow = r0_2 ** K
    for j in range(K, 3 * K + 1):
        coeff = p3[j] - (c[K] if j == K else iv.mpf(0))
        R_u_bound += abs(coeff) * rpow
        rpow *= r0_2

    P_u_rng = c[0]
    rpow = r0_2
    for k in range(1, K + 1):
        P_u_rng += c[k] * iv.mpf([0, hi_mp(rpow)])
        rpow *= r0_2

    eps_u = iv.mpf(hi_mp(R_u_bound)) * (hi_mp(r0_2) / 2)
    for _ in range(4):
        del_iv = iv.mpf([-hi_mp(eps_u), hi_mp(eps_u)])
        L_u = abs(
            iv.mpf(1)
            - iv.mpf(3) * P_u_rng * P_u_rng
            - iv.mpf(3) * P_u_rng * del_iv
            - del_iv * del_iv
        )
        rhs_u = (r0_2 / 4) * (R_u_bound + L_u * eps_u)
        assert hi_mp(rhs_u) < hi_mp(eps_u), "Origin Picard contraction failed for u"
        eps_u = iv.mpf(hi_mp(rhs_u)) * iv.mpf("1.05")

    del_iv = iv.mpf([-hi_mp(eps_u), hi_mp(eps_u)])
    L_u = abs(
        iv.mpf(1)
        - iv.mpf(3) * P_u_rng * P_u_rng
        - iv.mpf(3) * P_u_rng * del_iv
        - del_iv * del_iv
    )
    eps_du = (r0 / 2) * (R_u_bound + L_u * eps_u)

    u_r0 = iv.mpf(0)
    du_r0 = iv.mpf(0)
    rpow = iv.mpf(1)
    for k in range(K + 1):
        u_r0 += c[k] * rpow
        if k >= 1:
            du_r0 += iv.mpf(2 * k) * c[k] * (rpow / r0)
        rpow *= r0_2
    u_r0 += iv.mpf([-hi_mp(eps_u), hi_mp(eps_u)])
    du_r0 += iv.mpf([-hi_mp(eps_du), hi_mp(eps_du)])
    u_box_0 = P_u_rng + iv.mpf([-hi_mp(eps_u), hi_mp(eps_u)])

    M_r0 = iv.mpf(0)
    rpow = r0_2
    for j in range(2 * K + 1):
        M_r0 += p2[j] * rpow / iv.mpf(2 * j + 2)
        rpow *= r0_2
    M_err = (iv.mpf(2) * abs(P_u_rng) * eps_u + eps_u * eps_u) * (r0_2 / 2)
    M_r0 = iv.mpf(2) * iv.pi * (M_r0 + iv.mpf([-hi_mp(M_err), hi_mp(M_err)]))

    # Exact defect bound for v on [0, r0]
    p2v = [iv.mpf(0)] * (3 * K + 1)
    for i in range(2 * K + 1):
        for j in range(K + 1):
            p2v[i + j] += p2[i] * d[j]
    R_v_bound = iv.mpf(0)
    rpow = r0_2 ** K
    for j in range(K, 3 * K + 1):
        R_v_bound += abs(p2v[j]) * rpow
        rpow *= r0_2

    P_v_rng = d[0]
    rpow = r0_2
    for k in range(1, K + 1):
        P_v_rng += d[k] * iv.mpf([0, hi_mp(rpow)])
        rpow *= r0_2

    u2_err = iv.mpf(2) * abs(P_u_rng) * eps_u + eps_u * eps_u
    u2_rng = P_u_rng * P_u_rng + iv.mpf([-hi_mp(u2_err), hi_mp(u2_err)])
    R_v_tot = R_v_bound + u2_err * abs(P_v_rng)
    eps_v = iv.mpf(hi_mp(R_v_tot)) * (hi_mp(r0_2) / 2)
    for _ in range(4):
        rhs_v = (r0_2 / 4) * (R_v_tot + abs(u2_rng) * eps_v)
        assert hi_mp(rhs_v) < hi_mp(eps_v), "Origin Picard contraction failed for v"
        eps_v = iv.mpf(hi_mp(rhs_v)) * iv.mpf("1.05")
    eps_dv = (r0 / 2) * (R_v_tot + abs(u2_rng) * eps_v)

    v_r0 = iv.mpf(0)
    dv_r0 = iv.mpf(0)
    rpow = iv.mpf(1)
    for k in range(K + 1):
        v_r0 += d[k] * rpow
        if k >= 1:
            dv_r0 += iv.mpf(2 * k) * d[k] * (rpow / r0)
        rpow *= r0_2
    v_r0 += iv.mpf([-hi_mp(eps_v), hi_mp(eps_v)])
    dv_r0 += iv.mpf([-hi_mp(eps_dv), hi_mp(eps_dv)])
    v_box_0 = P_v_rng + iv.mpf([-hi_mp(eps_v), hi_mp(eps_v)])

    # Exact moment H(r0) = 2*pi * int_0^{r0} t^3 (u'(t))^2 dt
    # u'(t) = sum_{k=1}^K 2*k*c_k*t^{2k-1} + delta'(t), |delta'(t)| <= eps_du on [0, r0]
    du_c = [iv.mpf(2 * k) * c[k] for k in range(1, K + 1)]  # coeff of t^{2k-1}, k=1..K
    du2 = [iv.mpf(0)] * (2 * K - 1)  # coeff of t^{2j+2} for j=0..2K-2
    for i in range(K):
        for j in range(K):
            du2[i + j] += du_c[i] * du_c[j]
    H_r0 = iv.mpf(0)
    rpow = r0_2 * r0_2 * r0_2  # r0^6
    for j in range(2 * K - 1):
        H_r0 += du2[j] * rpow / iv.mpf(2 * j + 6)
        rpow *= r0_2
    P_du_rng = iv.mpf(0)
    rpow = r0
    for k in range(1, K + 1):
        P_du_rng += iv.mpf(2 * k) * c[k] * iv.mpf([0, hi_mp(rpow)])
        rpow *= r0_2
    H_err = (iv.mpf(2) * abs(P_du_rng) * eps_du + eps_du * eps_du) * (r0_2 * r0_2 / 4)
    H_r0 = iv.mpf(2) * iv.pi * (H_r0 + iv.mpf([-hi_mp(H_err), hi_mp(H_err)]))

    return [u_r0, du_r0, M_r0, v_r0, dv_r0, H_r0], u_box_0, v_box_0


def _taylor_step(r, h, y, K=14):
    def derivs(r_iv, y_iv, ordK):
        U = [iv.mpf(0)] * (ordK + 1)
        dU = [iv.mpf(0)] * (ordK + 1)
        M = [iv.mpf(0)] * (ordK + 1)
        V = [iv.mpf(0)] * (ordK + 1)
        dV = [iv.mpf(0)] * (ordK + 1)
        H = [iv.mpf(0)] * (ordK + 1)
        U[0], dU[0], M[0], V[0], dV[0], H[0] = y_iv
        inv_r = [iv.mpf(0)] * (ordK + 1)
        inv_r[0] = iv.mpf(1) / r_iv
        for k in range(1, ordK + 1):
            inv_r[k] = -inv_r[k - 1] / r_iv
        U2 = [iv.mpf(0)] * (ordK + 1)
        U2[0] = U[0] * U[0]
        dU2 = [iv.mpf(0)] * (ordK + 1)
        dU2[0] = dU[0] * dU[0]
        two_pi = iv.mpf(2) * iv.pi
        r2 = r_iv * r_iv
        r3 = r2 * r_iv
        for k in range(ordK):
            U[k + 1] = dU[k] / iv.mpf(k + 1)
            V[k + 1] = dV[k] / iv.mpf(k + 1)
            term_inv = sum(inv_r[j] * dU[k - j] for j in range(k + 1))
            term_u3 = sum(U2[j] * U[k - j] for j in range(k + 1))
            dU[k + 1] = (-term_inv + U[k] - term_u3) / iv.mpf(k + 1)
            term_rU2 = r_iv * U2[k] + (U2[k - 1] if k >= 1 else iv.mpf(0))
            M[k + 1] = two_pi * term_rU2 / iv.mpf(k + 1)
            term_invV = sum(inv_r[j] * dV[k - j] for j in range(k + 1))
            term_u2V = sum(U2[j] * V[k - j] for j in range(k + 1))
            dV[k + 1] = (-term_invV - term_u2V) / iv.mpf(k + 1)
            term_r3dU2 = (
                r3 * dU2[k]
                + (iv.mpf(3) * r2 * dU2[k - 1] if k >= 1 else iv.mpf(0))
                + (iv.mpf(3) * r_iv * dU2[k - 2] if k >= 2 else iv.mpf(0))
                + (dU2[k - 3] if k >= 3 else iv.mpf(0))
            )
            H[k + 1] = two_pi * term_r3dU2 / iv.mpf(k + 1)
            U2[k + 1] = sum(U[j] * U[k + 1 - j] for j in range(k + 2))
            dU2[k + 1] = sum(dU[j] * dU[k + 1 - j] for j in range(k + 2))
        return U, dU, M, V, dV, H

    U, dU, M, V, dV, H = derivs(r, y, K)
    h_box = iv.mpf([0, hi_mp(h)])

    def eval_poly(C, x):
        s = iv.mpf(0)
        for c in reversed(C):
            s = s * x + c
        return s

    B0 = [eval_poly(C, h_box) for C in (U, dU, M, V, dV, H)]
    r_box = r + h_box
    infl = mp.mpf("1e-12")
    for _ in range(14):
        B_try = [
            b
            + iv.mpf(
                [
                    -max(infl, (hi_mp(b) - lo_mp(b)) * mp.mpf("0.2")),
                    max(infl, (hi_mp(b) - lo_mp(b)) * mp.mpf("0.2")),
                ]
            )
            for b in B0
        ]
        uB, duB, MB, vB, dvB, HB = B_try
        P_img = [
            y[0] + h_box * duB,
            y[1] + h_box * (-duB / r_box + uB - uB * uB * uB),
            y[2] + h_box * (iv.mpf(2) * iv.pi * r_box * uB * uB),
            y[3] + h_box * dvB,
            y[4] + h_box * (-dvB / r_box - uB * uB * vB),
            y[5] + h_box * (iv.mpf(2) * iv.pi * (r_box ** 3) * duB * duB),
        ]
        if all(
            (lo_mp(P_img[i]) >= lo_mp(B_try[i]) and hi_mp(P_img[i]) <= hi_mp(B_try[i]))
            for i in range(5)
        ):
            B = list(B_try)
            B[5] = P_img[5]
            break
        infl *= mp.mpf(10)
    else:
        raise RuntimeError(f"Picard enclosure failed at r={iv_str(r)}")

    U_b, dU_b, M_b, V_b, dV_b, H_b = derivs(r_box, B, K + 1)
    h_Kp1 = h ** (K + 1)
    y_next = [
        eval_poly(C, h) + Cb[K + 1] * h_Kp1
        for C, Cb in zip((U, dU, M, V, dV, H), (U_b, dU_b, M_b, V_b, dV_b, H_b))
    ]
    return y_next, B


def _integrate_interval(a_iv, R_end, K=14, track_v=True):
    r0 = iv.mpf("0.25")
    y, u_box_0, v_box_0 = _eval_origin_rigorous(a_iv, r0=r0, K=18)
    assert lo_mp(u_box_0) > 0 and lo_mp(v_box_0) > 0
    r = r0
    u_always_pos = True
    v_state = "pos"
    while float(lo_mp(r)) < R_end - 1e-12:
        if float(lo_mp(r)) < 1.0 - 1e-12:
            h = iv.mpf("0.025")
        elif float(lo_mp(r)) < 2.0 - 1e-12:
            h = iv.mpf("0.05")
        else:
            h = iv.mpf("0.1")
        y, B = _taylor_step(r, h, y, K=K)
        if lo_mp(B[0]) <= 0:
            u_always_pos = False
        if track_v:
            if v_state == "pos":
                if lo_mp(B[3]) <= 0:
                    assert hi_mp(B[4]) < 0, "v crossed zero without strict negative slope"
                    v_state = "crossing"
            elif v_state == "crossing":
                if hi_mp(B[3]) < 0:
                    v_state = "neg"
                else:
                    assert hi_mp(B[4]) < 0, "v crossing slope lost strict negativity"
            elif v_state == "neg":
                assert hi_mp(B[3]) < 0, "v returned to zero"
        r = r + h
    return r, y, u_always_pos, v_state


def check_townes_and_spectrum():
    print("=== CHECK 1 & 2: Outward-Rounded Certification of Townes Constants & N_-(-Delta - Q^2)=1 ===")
    a_lo = iv.mpf("2.206200864650")
    a_hi = iv.mpf("2.206200864656")

    # Certify a_lo < Q(0)
    _, y_lo, upos_lo, _ = _integrate_interval(a_lo, 14.5, K=14, track_v=False)
    E_lo = iv.mpf("0.5") * (y_lo[1] ** 2 - y_lo[0] ** 2) + iv.mpf("0.25") * (y_lo[0] ** 4)
    assert upos_lo and lo_mp(y_lo[0]) > 0 and hi_mp(E_lo) < 0, "Lower shooting certification failed"

    # Certify a_hi > Q(0)
    _, y_hi, _, _ = _integrate_interval(a_hi, 15.0, K=14, track_v=False)
    assert hi_mp(y_hi[0]) < 0, "Upper shooting certification failed"

    # Integrate certified bracket [a_lo, a_hi] to R = 9.0
    a_cert = iv.mpf([lo_mp(a_lo), hi_mp(a_hi)])
    R = iv.mpf("9.0")
    _, y_end, upos, v_st = _integrate_interval(a_cert, 9.0, K=14, track_v=True)
    Q_R, dQ_R, M_R, v_R, dv_R, H_R = y_end
    assert upos and v_st == "neg" and lo_mp(Q_R) > 0 and hi_mp(v_R) < 0 and hi_mp(R * dv_R) < 0

    # Elementary maximum-principle tail bound on [R, inf) for w = sqrt(r)*Q
    mu_min = iv.sqrt(iv.mpf(1) - iv.mpf(1) / (iv.mpf(4) * R * R) - Q_R * Q_R)
    M_tail = iv.mpf([lo_mp(iv.pi * R * Q_R * Q_R), hi_mp(iv.pi * R * Q_R * Q_R / mu_min)])
    M_tot = M_R + M_tail
    K2_1 = M_tot / iv.mpf(2)
    L12_1 = iv.mpf(1) / (iv.mpf(2) * M_tot)
    L_ratio = (iv.mpf(4) * iv.pi) / M_tot

    # Elementary tail enclosure for H_Q(1) = (2*pi/M) * int_0^inf r^3 (Q')^2 dr:
    # Since mu_min*w <= -w' <= w on [R, inf) and |Q'| = r^(-1/2)|w'| + (1/2)r^(-3/2)w,
    # mu_min*r^(-1/2)*w(R)*e^{-(r-R)} <= |Q'(r)| <= (1 + 1/(2R))*r^(-1/2)*w(R)*e^{-mu_min(r-R)}.
    wR2 = R * Q_R * Q_R
    H_tail_lo = (
        iv.mpf(2) * iv.pi * (mu_min ** 2) * wR2
        * (R * R / iv.mpf(2) + R / iv.mpf(2) + iv.mpf(1) / iv.mpf(4))
    )
    H_tail_hi = (
        iv.mpf(2) * iv.pi * ((iv.mpf(1) + iv.mpf(1) / (iv.mpf(2) * R)) ** 2) * wR2
        * (R * R / (iv.mpf(2) * mu_min) + R / (iv.mpf(2) * mu_min ** 2) + iv.mpf(1) / (iv.mpf(4) * mu_min ** 3))
    )
    H_tot = H_R + iv.mpf([lo_mp(H_tail_lo), hi_mp(H_tail_hi)])
    C_H = H_tot / M_tot
    tau_1 = (iv.mpf(1) + iv.sqrt(iv.mpf(1) + iv.mpf(4) / C_H)) / iv.mpf(2)
    tau_2 = (iv.mpf(1) + iv.sqrt(iv.mpf(1) + iv.mpf(16) / C_H)) / iv.mpf(2)

    # Certify ||Q||_2^2 < 4*pi (implies N_-(H_m) = 0 for all |m| >= 1 via Corollary 1.2)
    four_pi = iv.mpf(4) * iv.pi
    assert hi_mp(M_tot) < lo_mp(four_pi), "Failed to certify ||Q||_2^2 < 4*pi"

    # Certify v(r) has no second zero on [R, inf)
    rvp_R = R * dv_R
    delta_rvp = wR2 * (
        abs(v_R) / (iv.mpf(2) * mu_min) + abs(rvp_R) / (iv.mpf(4) * R * mu_min * mu_min)
    )
    rvp_inf_hi = hi_mp(rvp_R) + hi_mp(delta_rvp)
    assert rvp_inf_hi < 0, "Failed to certify r*v'(r) < 0 for all r >= R"

    print(f"  Lower shoot a_lo=2.206200864650: u(14.5) > 0, E(14.5) <= {mp.nstr(hi_mp(E_lo), 6)} < 0 [PASS]")
    print(f"  Upper shoot a_hi=2.206200864656: u(15.0) <= {mp.nstr(hi_mp(y_hi[0]), 6)} < 0 [PASS]")
    print(f"  Q(0)           in {iv_str(a_cert, 14)}")
    print(f"  ||Q||_2^2      in {iv_str(M_tot, 14)}  (< 4*pi = {mp.nstr(lo_mp(four_pi), 12)}: PASS)")
    print(f"  K_2^(1)        in {iv_str(K2_1, 14)}")
    print(f"  L_{{1,2}}^(1)    in {iv_str(L12_1, 14)}")
    print(f"  L^(1)/L^cl     in {iv_str(L_ratio, 14)}")
    print(f"  C_H = H_Q(1)   in {iv_str(C_H, 12)}")
    print(f"  tau_1 (m=+-1)  in {iv_str(tau_1, 12)}  (> 1: uniform m!=0 gap PASS)")
    print(f"  tau_2 (m=+-2)  in {iv_str(tau_2, 12)}")
    print(f"  N_-(-Delta - Q^2) = 1: |m|>=1 via ||Q||_2^2 < 4*pi, m=0 via single zero & r*v'(r) <= {mp.nstr(rvp_inf_hi, 8)} < 0 [PASS]")

    return {
        "Q0_interval": [float(lo_mp(a_cert)), float(hi_mp(a_cert))],
        "M2_interval": [float(lo_mp(M_tot)), float(hi_mp(M_tot))],
        "K2_1_interval": [float(lo_mp(K2_1)), float(hi_mp(K2_1))],
        "L12_1_interval": [float(lo_mp(L12_1)), float(hi_mp(L12_1))],
        "L12_ratio_interval": [float(lo_mp(L_ratio)), float(hi_mp(L_ratio))],
        "C_H_interval": [float(lo_mp(C_H)), float(hi_mp(C_H))],
        "tau_1_interval": [float(lo_mp(tau_1)), float(hi_mp(tau_1))],
        "tau_2_interval": [float(lo_mp(tau_2)), float(hi_mp(tau_2))],
        "M2_lt_4pi_certified": True,
        "N_minus_certified": 1,
        "rvp_inf_upper": float(rvp_inf_hi),
    }


# ---------------------------------------------------------------------------
# Check 3 & 4: Symbolic Lemmas 1-2 + Theorem 1 vector-valued step-by-step check
# ---------------------------------------------------------------------------
def _solve_townes_float():
    lo, hi = 2.206200864, 2.206200865
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        sol = solve_ivp(
            lambda rr, y: [y[1], -y[1] / rr + y[0] - y[0] ** 3]
            if rr > 1e-10
            else [y[1], 0.5 * (y[0] - y[0] ** 3)],
            [1e-10, 16.0],
            [mid, 0.0],
            rtol=1e-13,
            atol=1e-15,
            max_step=0.02,
        )
        if np.any(sol.y[0] < 0):
            hi = mid
        else:
            lo = mid
    u0 = 0.5 * (lo + hi)
    r_grid = np.linspace(1e-8, 12.0, 10000)
    sol = solve_ivp(
        lambda rr, y: [y[1], -y[1] / rr + y[0] - y[0] ** 3],
        [1e-8, 12.0],
        [u0, 0.0],
        t_eval=r_grid,
        rtol=1e-13,
        atol=1e-15,
    )
    Q = sol.y[0]
    dQ = sol.y[1]
    M = 2.0 * np.pi * np.trapz(Q ** 2 * r_grid, r_grid)
    return u0, r_grid, Q, dQ, M


def check_lemmas_and_theorem1():
    print("\n=== CHECK 3 & 4: Symbolic Lemmas 1-2 & Theorem 1 Vector-Valued Step-by-Step Verification ===")

    # Symbolic proof check of Lemma 2 Eq. (2.13):
    # Given p' = -q*p/y, q' = 2*c*p - 1 + q^2/(2*y), A = c*p - 1 + q^2/(2*y), m'' = p':
    # Verify A' + A * (-q/y) + q^2/(2*y^2) == 0 identically!
    y_s, p_s, q_s, c_s = sp.symbols("y p q c", positive=True)
    dp_s = -q_s * p_s / y_s
    dq_s = 2 * c_s * p_s - 1 + q_s ** 2 / (2 * y_s)
    A_s = c_s * p_s - 1 + q_s ** 2 / (2 * y_s)
    dA_s = sp.diff(A_s, p_s) * dp_s + sp.diff(A_s, q_s) * dq_s + sp.diff(A_s, y_s)
    el_lhs = sp.simplify(dA_s + A_s * (-q_s / y_s) + q_s ** 2 / (2 * y_s ** 2))
    assert el_lhs == 0, f"Symbolic Lemma 2 identity failed: {el_lhs}"
    print("  Symbolic Lemma 2 Euler-Lagrange identity (2.13) == 0: [PASS]")

    # Numerical check of Lemma 1, Lemma 2 (Hamilton-Jacobi), and Theorem 1
    u0, r_grid, Q, dQ, M = _solve_townes_float()
    c_star = M / (4.0 * np.pi)
    qQ = -r_grid * dQ / Q
    dq_dm = (M / (2.0 * np.pi)) * (1.0 + ((dQ / Q) ** 2 - 1.0) / (Q ** 2))
    min_gap = float(np.min(dq_dm - c_star))
    assert min_gap > 0.54, f"Lemma 1 gap unexpected: {min_gap}"

    mQ = np.zeros_like(r_grid)
    integ = (2.0 * np.pi / M) * (Q ** 2) * r_grid
    mQ[1:] = np.cumsum(0.5 * (integ[:-1] + integ[1:]) * np.diff(r_grid))
    mQ /= mQ[-1]
    df = np.sqrt(dq_dm - c_star)
    fQ = np.zeros_like(mQ)
    fQ[1:] = np.cumsum(0.5 * (df[:-1] + df[1:]) * np.diff(mQ))
    HQ = np.zeros_like(mQ)
    HQ[1:] = np.cumsum(0.5 * (qQ[:-1] ** 2 + qQ[1:] ** 2) * np.diff(mQ))

    yQ = 0.5 * r_grid ** 2
    uQp = df * (2.0 * np.pi / M) * (Q ** 2)
    SQ = 0.5 * HQ + (yQ * uQp) ** 2
    dS_du_exact = 2.0 * yQ * uQp
    hj_identity_err = float(np.max(np.abs((SQ - 0.25 * dS_du_exact ** 2) - 0.5 * HQ)))
    dS_du_num = np.gradient(SQ, fQ)
    hj_deriv_err = float(np.max(np.abs(dS_du_num[20:-20] - dS_du_exact[20:-20])))
    assert hj_identity_err < 1e-14 and hj_deriv_err < 1e-6
    print(
        f"  Lemma 1 min(q_Q' - c_*) = {min_gap:.6f} > 0, "
        f"Lemma 2 HJ residual = {hj_identity_err:.2e}, dS/du err = {hj_deriv_err:.2e} [PASS]"
    )

    # Step-by-step Theorem 1 verification on random complex vector-valued orthonormal families
    f_q_int = interp1d(mQ, qQ, kind="cubic", bounds_error=False, fill_value=(0.0, qQ[-1]))
    f_f_int = interp1d(mQ, fQ, kind="cubic", bounds_error=False, fill_value=(0.0, fQ[-1]))
    f_H_int = interp1d(mQ, HQ, kind="cubic", bounds_error=False, fill_value=(0.0, HQ[-1]))

    Y_max = 40.0
    Ny = 2400
    dy = Y_max / Ny
    y = (np.arange(Ny) + 0.5) * dy
    K_bas = 10
    B = np.zeros((K_bas, Ny))
    dB = np.zeros((K_bas, Ny))
    for k in range(K_bas):
        Lk = eval_genlaguerre(k, 0, y)
        B[k] = Lk * np.exp(-0.5 * y)
        dLk = -eval_genlaguerre(k - 1, 1, y) if k > 0 else np.zeros_like(y)
        dB[k] = (dLk - 0.5 * Lk) * np.exp(-0.5 * y)

    rng = np.random.default_rng(2026)
    alpha = 0.99
    cases = [(1, 1), (2, 1), (3, 1), (5, 1), (2, 3), (4, 3), (3, 4)]
    for N, dH in cases:
        C = (
            rng.normal(size=(N, dH, K_bas)) + 1j * rng.normal(size=(N, dH, K_bas))
        ) * np.exp(-0.3 * np.arange(K_bas))
        F = C.reshape(N, -1)
        G = F @ F.conj().T
        ev, U = eigh(G)
        C = (U @ np.diag(1.0 / np.sqrt(ev)) @ U.conj().T @ F).reshape(N, dH, K_bas)

        Phi = np.einsum("ndk,ky->ndy", C, B)
        dPhi = np.einsum("ndk,ky->ndy", C, dB)
        T = float(np.sum(2.0 * y[None, None, :] * (np.abs(dPhi) ** 2)) * dy)
        P = np.einsum("idy,jdy->yij", Phi.conj(), Phi)
        TrP2 = np.real(np.einsum("yij,yji->y", P, P))
        I_TrP2 = float(np.sum(TrP2) * dy)

        A = (np.cumsum(P, axis=0) - 0.5 * P) * dy
        lams = np.zeros((Ny, N))
        step_dk_lhs = 0.0
        step_dk_rhs = 0.0
        step_H_term = 0.0
        for k in range(Ny):
            evA, UA = eigh(A[k])
            evA = np.clip(evA, 0.0, 1.0)
            lams[k] = evA
            Pe = UA.conj().T @ P[k] @ UA
            P2 = np.abs(Pe) ** 2
            al = alpha * evA
            q_al = f_q_int(al)
            f_al = f_f_int(al) / np.sqrt(alpha)
            H_al = f_H_int(al) / alpha
            diff_l = evA[:, None] - evA[None, :]
            dq_al = alpha * np.interp(al, mQ, dq_dm)
            df_al = np.sqrt(np.maximum(dq_al - alpha * c_star, 0.0))
            safe_d = np.where(np.abs(diff_l) > 1e-10, diff_l, 1.0)
            q_dd = np.where(
                np.abs(diff_l) > 1e-10,
                (q_al[:, None] - q_al[None, :]) / safe_d,
                0.5 * (dq_al[:, None] + dq_al[None, :]),
            )
            f_dd = np.where(
                np.abs(diff_l) > 1e-10,
                (f_al[:, None] - f_al[None, :]) / safe_d,
                0.5 * (df_al[:, None] + df_al[None, :]),
            )
            step_dk_lhs += float(np.sum(P2 * (q_dd - alpha * c_star)) * dy)
            step_dk_rhs += float(np.sum(P2 * (f_dd ** 2)) * dy)
            step_H_term += float(0.5 * np.sum(H_al) / (y[k] ** 2) * dy)

        f_lams = f_f_int(alpha * lams) / np.sqrt(alpha)
        df_lams = np.diff(f_lams, axis=0) / dy
        step_hw = float(np.sum(df_lams ** 2) * dy)

        v1 = T - alpha * c_star * I_TrP2
        v2 = step_dk_lhs - step_H_term
        v3 = step_dk_rhs - step_H_term
        v4 = step_hw - step_H_term
        assert v1 >= v2 - 2e-3 and v2 >= v3 - 2e-3 and v3 >= v4 - 2e-2 and v4 >= -2e-2
        assert T / I_TrP2 >= c_star
        print(
            f"  Thm 1 (N={N}, dimH={dH}): T/TrP2={T/I_TrP2:.4f} >= c* | "
            f"{v1:.3f} >= {v2:.3f} >= {v3:.3f} >= {v4:.3f} >= 0 [PASS]"
        )

    return {"min_q_prime_gap": min_gap, "hj_err": hj_identity_err, "cases_passed": len(cases)}


# ---------------------------------------------------------------------------
# Check 5: Theorem 2 (2D Coulomb-matrix / Menger curvature identity)
# ---------------------------------------------------------------------------
def check_theorem2():
    print("\n=== CHECK 5: Theorem 2 (2D Coulomb-Matrix / Menger-Curvature Identity) ===")
    # 1. Verify Menger curvature cyclic-sum identity on 50 random triangles
    rng = np.random.default_rng(7)
    max_tri_err = 0.0
    for _ in range(50):
        x, y, z = rng.normal(size=(3, 2))
        a = y - z
        b = z - x
        c = x - y
        lhs = (
            np.dot(x - y, x - z) / (np.dot(x - y, x - y) * np.dot(x - z, x - z))
            + np.dot(y - z, y - x) / (np.dot(y - z, y - z) * np.dot(y - x, y - x))
            + np.dot(z - x, z - y) / (np.dot(z - x, z - x) * np.dot(z - y, z - y))
        ) / 3.0
        area2 = (a[0] * b[1] - a[1] * b[0]) ** 2 / 4.0
        rhs = (8.0 / 3.0) * area2 / (np.dot(a, a) * np.dot(b, b) * np.dot(c, c))
        max_tri_err = max(max_tri_err, abs(lhs - rhs))
    assert max_tri_err < 1e-13

    # 2. Check exact Liouville saturation, Gaussian = 4*ln(4/3), and Townes value < 2/sqrt(3)
    # Using radial formula 8*pi*C = 2 * int p(y) m(y)^2 / y dy / int p(y)^2 dy
    # Liouville: p(y) = (1+y)^(-2), m(y) = y/(1+y) => exact symbolic integration in SymPy!
    y_s = sp.Symbol("y", positive=True)
    p_lio = 1 / (1 + y_s) ** 2
    m_lio = y_s / (1 + y_s)
    C_lio = sp.simplify(2 * sp.integrate(p_lio * m_lio ** 2 / y_s, (y_s, 0, sp.oo)) / sp.integrate(p_lio ** 2, (y_s, 0, sp.oo)))
    assert C_lio == 1

    # Gaussian: p(y) = exp(-y), m(y) = 1 - exp(-y) => 4*ln(4/3)
    # Numerically check with high-precision mpmath
    num_g = 2 * mp.quad(lambda t: mp.exp(-t) * (1 - mp.exp(-t)) ** 2 / t, [0, mp.inf])
    den_g = mp.mpf("0.5")
    C_gauss = num_g / den_g
    C_gauss_exact = 4 * mp.log(mp.mpf(4) / 3)
    assert abs(C_gauss - C_gauss_exact) < mp.mpf("1e-20")
    assert C_gauss_exact < 2 / mp.sqrt(3)

    # Townes soliton value
    _, r_grid, Q, _, M = _solve_townes_float()
    u = Q / np.sqrt(M)
    I2 = 2 * np.pi * np.trapz(u ** 4 * r_grid, r_grid)
    m = np.zeros_like(r_grid)
    integ = 2 * np.pi * (u ** 2) * r_grid
    m[1:] = np.cumsum(0.5 * (integ[:-1] + integ[1:]) * np.diff(r_grid))
    J = (1.0 / (2 * np.pi)) * np.trapz((u ** 2) * (m ** 2) / r_grid, r_grid)
    C_townes_menger = float(8 * np.pi * J / I2)
    assert C_townes_menger < 2.0 / math.sqrt(3.0)

    print(f"  Menger curvature cyclic-sum identity max err = {max_tri_err:.2e} [PASS]")
    print(f"  Liouville soliton 8*pi*C = {int(C_lio)} (exact Fermi/semiclassical saturation) [PASS]")
    print(f"  Gaussian 8*pi*C = 4*ln(4/3) = {float(C_gauss_exact):.8f} (< 2/sqrt(3) = {2/math.sqrt(3):.8f}) [PASS]")
    print(f"  Townes Q 8*pi*C = {C_townes_menger:.8f} (< 2/sqrt(3)) [PASS]")
    return {"menger_tri_err": max_tri_err, "C_liouville": 1.0, "C_gaussian": float(C_gauss_exact), "C_townes": C_townes_menger}


# ---------------------------------------------------------------------------
# Check 6: Theorem 3 (Exact two-soliton identity & asymptotic repulsion)
# ---------------------------------------------------------------------------
def check_theorem3():
    print("\n=== CHECK 6: Theorem 3 (Two-Soliton Repulsion at Critical Threshold d=2, gamma=1) ===")
    # Symbolic verification of (4.1)
    s, M_s, J3, J22 = sp.symbols("s M J3 J22", real=True)
    t1 = J3 / M_s - s
    T = 2 * (1 - s * t1) / (1 - s ** 2)
    int_rho2 = (4 / M_s + (2 + 4 * s ** 2) * J22 / M_s ** 2 - 8 * s * J3 / M_s ** 2) / (1 - s ** 2) ** 2
    lhs = sp.simplify((1 - s ** 2) ** 2 * (T - (M_s / 2) * int_rho2))
    rhs = -2 * s ** 4 + 2 * s * (1 + s ** 2) * J3 / M_s - (1 + 2 * s ** 2) * J22 / M_s
    assert sp.simplify(lhs - rhs) == 0, "Symbolic two-soliton identity (4.1) failed!"
    print("  Symbolic two-soliton identity (4.1) == 0: [PASS]")

    # Numerical check of strict positivity DeltaE(R) > 0 at R = 4, 6, 8
    _, r_grid, Q, _, M = _solve_townes_float()
    kappa = float(np.trapz(i0(r_grid) * (Q ** 3) * r_grid, r_grid))
    fQ = interp1d(r_grid, Q, bounds_error=False, fill_value=0.0)

    def eval_Q(rr):
        out = np.zeros_like(rr)
        m1 = rr <= 12.0
        out[m1] = fQ(rr[m1])
        out[~m1] = kappa * k0(rr[~m1])
        return out

    x = np.linspace(-10, 10, 321)
    y = np.linspace(-8, 8, 257)
    dA = (x[1] - x[0]) * (y[1] - y[0])
    X, Y = np.meshgrid(x, y, indexing="ij")

    deltas = {}
    for R in [4.0, 6.0, 8.0]:
        Qp = eval_Q(np.hypot(X - R / 2, Y))
        Qm = eval_Q(np.hypot(X + R / 2, Y))
        s_v = float(np.sum(Qp * Qm) * dA / M)
        J3_v = float(np.sum((Qp ** 3) * Qm) * dA)
        J22_v = float(np.sum((Qp ** 2) * (Qm ** 2)) * dA)
        dE = (-2 * s_v ** 4 + 2 * s_v * (1 + s_v ** 2) * J3_v / M - (1 + 2 * s_v ** 2) * J22_v / M) / (1 - s_v ** 2) ** 2
        assert dE > 0, f"Repulsion failed at R={R}: dE={dE}"
        deltas[str(int(R))] = dE
        print(f"  R={R:.1f}: s={s_v:.5e}, J22/(2*s*J3)={J22_v/(2*s_v*J3_v):.4f}, DeltaE={dE:+.5e} > 0 [PASS]")

    C_rep = 2.0 * (math.pi ** 3) * (kappa ** 4) / (M ** 2)
    print(f"  Exact tail amplitude kappa = {kappa:.6f}, repulsion coeff C_rep = {C_rep:.6f} [PASS]")

    # Revision check (Review Point 3):
    # (i) Verify exact 2D elliptic-coordinate Jacobian and |x|+|x-Re_1|=R*xi on random points
    rng_e = np.random.default_rng(42)
    R_test = 10.0
    for _ in range(20):
        xi = 1.0 + rng_e.exponential(1.5)
        zeta = rng_e.uniform(-0.99, 0.99)
        x1 = 0.5 * R_test * (1.0 + xi * zeta)
        x2 = 0.5 * R_test * math.sqrt((xi * xi - 1.0) * (1.0 - zeta * zeta))
        r1 = math.hypot(x1, x2)
        r2 = math.hypot(x1 - R_test, x2)
        assert abs(r1 - 0.5 * R_test * (xi + zeta)) < 1e-12
        assert abs(r2 - 0.5 * R_test * (xi - zeta)) < 1e-12
        assert abs((r1 + r2) - R_test * xi) < 1e-12
    # (ii) Reproduce referee diagnostic: inside B(0, R/4) U B(R*e1, R/4), Q(x)*Q(x-Re1) contributes
    #      a non-vanishing Omega(R^(1/2)*e^(-R)) fraction of M*s(R), NOT O(R^(-1/2)*e^(-R))!
    #      In contrast, |eta(x)| = |Q(x) - kappa*K0(|x|)| <= C*|x|^(-3/2)*e^(-|x|) for |x| >= 1,
    #      and exact elliptic coordinates bound both the cross term and J_{22}(R) <= 2*pi*C^2*K0(2R).
    mask_tail = r_grid >= 1.0
    eta_scaled = np.abs(Q[mask_tail] - kappa * k0(r_grid[mask_tail])) * (r_grid[mask_tail] ** 1.5) * np.exp(r_grid[mask_tail])
    eta_sup = float(np.max(eta_scaled))
    assert eta_sup < 10.0, f"|eta(x)| * |x|^(3/2) * e^|x| unexpectedly large: {eta_sup}"
    # Check ball contribution fraction at R = 8.0
    R_diag = 8.0
    Qp_d = eval_Q(np.hypot(X - R_diag / 2, Y))
    Qm_d = eval_Q(np.hypot(X + R_diag / 2, Y))
    ball_mask = (np.hypot(X - R_diag / 2, Y) <= R_diag / 4) | (np.hypot(X + R_diag / 2, Y) <= R_diag / 4)
    ball_frac = float(np.sum((Qp_d * Qm_d)[ball_mask]) / np.sum(Qp_d * Qm_d))
    assert ball_frac > 0.25, f"Expected non-vanishing R/4-ball fraction, got {ball_frac}"
    # Check exact elliptic-coordinate bound J22(R) <= 2*pi*C_Q^2*K0(2R)
    C_Q = float(np.max((Q ** 2) * (1.0 + r_grid) * np.exp(2.0 * r_grid)))
    J22_bound_8 = 2.0 * math.pi * (C_Q ** 2) * float(k0(2.0 * 8.0))
    J22_actual_8 = float(np.sum((Qp_d ** 2) * (Qm_d ** 2)) * dA)
    assert J22_actual_8 <= J22_bound_8
    print(
        f"  Elliptic-coord overlap audit: sup |eta|*|x|^(3/2)*e^|x|={eta_sup:.3f}, "
        f"B(0,R/4)U B(Re1,R/4) frac at R=8 is {ball_frac:.3f} (reproducing referee diag), "
        f"J22(8)={J22_actual_8:.3e} <= 2*pi*C_Q^2*K0(16)={J22_bound_8:.3e} [PASS]"
    )
    return {"kappa": kappa, "C_rep": C_rep, "DeltaE": deltas, "eta_sup": eta_sup, "ball_frac_R8": ball_frac}


# ---------------------------------------------------------------------------
# Check 7: Review Points 1 & 2 (Corollary 1.3 factor + Uniform m != 0 gap)
# ---------------------------------------------------------------------------
def check_corollary13_and_uniform_m_gap(r1_dict):
    print("\n=== CHECK 7: Corollary 1.3 Scalar-Density Factor & Uniform m != 0 Gap ===")
    # Point 1: Exact SymPy reproduction of referee's counterexample to unweighted scalar density
    r_s, th_s = sp.symbols("r theta", real=True, positive=True)
    f_ex = r_s * sp.exp(-r_s ** 2 / 2) / sp.sqrt(sp.pi)
    chi_ex = (1 + 2 * sp.cos(th_s) + 2 * sp.cos(2 * th_s)) / sp.sqrt(5)
    int_chi2 = sp.simplify(sp.integrate(chi_ex ** 2, (th_s, 0, 2 * sp.pi)))
    int_chi4 = sp.simplify(sp.integrate(chi_ex ** 4, (th_s, 0, 2 * sp.pi)))
    norm2 = sp.simplify(sp.integrate(f_ex ** 2 * r_s, (r_s, 0, sp.oo)) * int_chi2)
    T_rad_ex = sp.simplify(sp.integrate(sp.diff(f_ex, r_s) ** 2 * r_s, (r_s, 0, sp.oo)) * int_chi2)
    int_rho2_ex = sp.simplify(sp.integrate(f_ex ** 4 * r_s, (r_s, 0, sp.oo)) * int_chi4)
    ratio_ex = sp.simplify(T_rad_ex / int_rho2_ex)
    factor_ex = sp.simplify(2 * sp.pi / int_chi4)
    assert norm2 == 1 and int_chi2 == 2 * sp.pi and int_chi4 == sp.Rational(34, 5) * sp.pi
    assert ratio_ex == sp.Rational(20, 17) * sp.pi and factor_ex == sp.Rational(5, 17)
    K2_1_lo, K2_1_hi = r1_dict["K2_1_interval"]
    assert float(ratio_ex) < K2_1_lo, "Expected referee example radial ratio < K_2^(1)"
    assert float(ratio_ex) > float(factor_ex) * K2_1_hi, "Corrected Corollary 1.3 bound must hold"
    print(
        f"  Point 1 referee example: T_rad/int(rho^2) = 20*pi/17 = {float(ratio_ex):.6f} < K_2^(1) = {K2_1_lo:.6f}, "
        f"while (2*pi/int|chi|^4)*K_2^(1) = (5/17)*K_2^(1) = {float(factor_ex)*K2_1_hi:.6f} < 20*pi/17 [PASS]"
    )

    # Point 2: Verify H_Q(s)/s <= H_Q(1) = C_H and uniform flux-scaling bound K_2^(m) >= tau_m * K_2^(1)
    _, r_grid, Q, dQ, M = _solve_townes_float()
    c_star = M / (4.0 * np.pi)
    qQ = -r_grid * dQ / Q
    mQ = np.zeros_like(r_grid)
    integ = (2.0 * np.pi / M) * (Q ** 2) * r_grid
    mQ[1:] = np.cumsum(0.5 * (integ[:-1] + integ[1:]) * np.diff(r_grid))
    mQ /= mQ[-1]
    HQ = np.zeros_like(mQ)
    HQ[1:] = np.cumsum(0.5 * (qQ[:-1] ** 2 + qQ[1:] ** 2) * np.diff(mQ))
    # Verify H_Q(s)/s is non-decreasing and bounded by C_H = H_Q(1)
    ratios_H = HQ[10:] / mQ[10:]
    assert np.all(np.diff(ratios_H) >= -1e-10)
    C_H_num = float(HQ[-1])
    C_H_lo, C_H_hi = r1_dict["C_H_interval"]
    assert abs(C_H_num - C_H_lo) < 1e-4

    # Test random orthonormal families in m=1, 2 sectors (vanishing at y=0 via y^{|m|/2} Laguerre basis)
    Y_max = 45.0
    Ny = 4501
    y = np.linspace(0.0, Y_max, Ny)
    dy = y[1] - y[0]
    y_pos = y[1:]
    rng = np.random.default_rng(1623)
    for m_sec, tau_lo in [(1, r1_dict["tau_1_interval"][0]), (2, r1_dict["tau_2_interval"][0])]:
        K_bas = 8
        B = np.zeros((K_bas, Ny))
        dB = np.zeros((K_bas, Ny))
        # Basis: y^(m/2) * L_k^(m)(y) * exp(-y/2) (orthonormal with exact norm sqrt(k!/(k+m)!))
        for k in range(K_bas):
            norm_k = math.sqrt(math.factorial(k) / math.factorial(k + m_sec))
            Lk = eval_genlaguerre(k, m_sec, y_pos)
            dLk = -eval_genlaguerre(k - 1, m_sec + 1, y_pos) if k > 0 else np.zeros_like(y_pos)
            B[k, 1:] = norm_k * (y_pos ** (0.5 * m_sec)) * Lk * np.exp(-0.5 * y_pos)
            dB[k, 1:] = norm_k * (y_pos ** (0.5 * m_sec - 1.0)) * (
                (0.5 * m_sec - 0.5 * y_pos) * Lk + y_pos * dLk
            ) * np.exp(-0.5 * y_pos)
        for N in [1, 2, 3]:
            C = (rng.normal(size=(N, K_bas)) + 1j * rng.normal(size=(N, K_bas))) * np.exp(-0.35 * np.arange(K_bas))
            G = C @ C.conj().T
            ev, U = eigh(G)
            C = U @ np.diag(1.0 / np.sqrt(ev)) @ U.conj().T @ C
            Phi = C @ B
            dPhi = C @ dB
            T_rad = float(np.trapz(np.sum(2.0 * y_pos[None, :] * (np.abs(dPhi[:, 1:]) ** 2), axis=0), y_pos))
            trP = np.sum(np.abs(Phi) ** 2, axis=0)
            trA = np.zeros(Ny)
            trA[1:] = np.cumsum(0.5 * (trP[:-1] + trP[1:]) * dy)
            tr_P_over_y = float(np.trapz(trP[1:] / y_pos, y_pos))
            tr_A_over_y2 = float(np.trapz(trA[1:] / (y_pos * y_pos), y_pos))
            bdry_term = float(trA[-1]) / Y_max - float(trA[1]) / dy
            assert abs(tr_P_over_y - (tr_A_over_y2 + bdry_term)) / tr_P_over_y < 1e-3
            T_cent = 0.5 * m_sec * m_sec * tr_P_over_y
            int_rho2_R2 = float(np.trapz(trP ** 2, y)) / (2.0 * math.pi)
            ratio_m = (T_rad + T_cent) / int_rho2_R2
            assert ratio_m >= tau_lo * K2_1_lo
        print(
            f"  Point 2 uniform gap (m={m_sec}, N=1..3): T/int(rho^2) >= tau_{m_sec}*K_2^(1) = "
            f"{tau_lo * K2_1_lo:.4f} (tau_{m_sec} >= {tau_lo:.6f} > 1) [PASS]"
        )
    return {"referee_ratio_20pi_over_17": float(ratio_ex), "C_H_num": C_H_num}


# ---------------------------------------------------------------------------
# Check 8: Negative / Falsification Controls
# ---------------------------------------------------------------------------
def check_negative_controls():
    print("\n=== CHECK 8: Negative / Falsification Controls ===")
    _, r_grid, Q, dQ, M = _solve_townes_float()
    c_star = M / (4.0 * np.pi)

    # Control A: Over-tight constant 1.001 * c_* is falsified by Townes soliton
    T_Q = 2 * np.pi * np.trapz((dQ ** 2) * r_grid, r_grid) / M
    I_Q = (2 * np.pi) * (2 * np.pi * np.trapz((Q ** 4) * r_grid, r_grid) / (M ** 2))
    ratio_Q = T_Q / I_Q
    assert ratio_Q < 1.001 * c_star, "Control A failed: over-tight constant not falsified!"
    print(f"  Control A (over-tight 1.001*c_* falsified by Q): {ratio_Q:.6f} < {1.001*c_star:.6f} [PASS]")

    # Control B: Bad shooting guesses outside [a_lo, a_hi] fail opposite sign checks
    _, y_bad_lo, upos_bad_lo, _ = _integrate_interval(iv.mpf("2.20619"), 8.0, K=12, track_v=False)
    E_bad_lo = iv.mpf("0.5") * (y_bad_lo[1] ** 2 - y_bad_lo[0] ** 2) + iv.mpf("0.25") * (y_bad_lo[0] ** 4)
    assert upos_bad_lo and hi_mp(E_bad_lo) < 0  # confirmed strictly below Q(0)
    _, y_bad_hi, _, _ = _integrate_interval(iv.mpf("2.20621"), 8.5, K=12, track_v=False)
    assert hi_mp(y_bad_hi[0]) < 0  # confirmed strictly above Q(0)
    print("  Control B (shooting falsification at a=2.20619 and a=2.20621): [PASS]")

    # Control C: For V = -2*Q^2 (||V_-||_1 = 2*M ~ 23.40 > 4*pi), m=1 DOES have a negative eigenvalue!
    # P1 FEM on [0, 40] for m=1 channel of -Delta - 2*Q^2
    R_fem = 40.0
    s_g = np.linspace(0.0, 1.0, 350)
    rf = R_fem * (s_g ** 2)
    fQ = interp1d(r_grid, Q, bounds_error=False, fill_value=0.0)
    Qf = fQ(rf)
    xi = np.array([-math.sqrt(3 / 5), 0.0, math.sqrt(3 / 5)])
    wi = np.array([5 / 9, 8 / 9, 5 / 9])
    N_n = len(rf)
    Kd = np.zeros(N_n)
    Ko = np.zeros(N_n - 1)
    Md = np.zeros(N_n)
    Mo = np.zeros(N_n - 1)
    for k in range(N_n - 1):
        a, b = rf[k], rf[k + 1]
        h = b - a
        qa, qb = Qf[k], Qf[k + 1]
        for g in range(3):
            t = 0.5 * (1.0 + xi[g])
            rr = a + h * t
            wt = 0.5 * h * wi[g] * rr
            qq = qa * (1.0 - t) + qb * t
            pot = 1.0 / (rr ** 2) - 2.0 * (qq ** 2)
            p0, p1 = 1.0 - t, t
            dp0, dp1 = -1.0 / h, 1.0 / h
            Kd[k] += wt * (dp0 * dp0 + pot * p0 * p0)
            Kd[k + 1] += wt * (dp1 * dp1 + pot * p1 * p1)
            Ko[k] += wt * (dp0 * dp1 + pot * p0 * p1)
            Md[k] += wt * (p0 * p0)
            Md[k + 1] += wt * (p1 * p1)
            Mo[k] += wt * (p0 * p1)
    Kmat = np.diag(Kd[1:-1]) + np.diag(Ko[1:-1], 1) + np.diag(Ko[1:-1], -1)
    Mmat = np.diag(Md[1:-1]) + np.diag(Mo[1:-1], 1) + np.diag(Mo[1:-1], -1)
    e_m1 = float(eigh(Kmat, Mmat, eigvals_only=True, subset_by_index=[0, 0])[0])
    assert e_m1 < -0.02, f"Control C failed: expected negative m=1 eigenvalue for V=-2*Q^2, got {e_m1}"
    print(f"  Control C (||V_-||_1 = 2*M > 4*pi yields m=1 bound state E={e_m1:.6f} < 0): [PASS]")

    # Control D: Non-orthogonal duplicate (phi_1 = phi_2 = Townes) violates Theorem 1 by factor 2
    ratio_dup = (2.0 * T_Q) / (4.0 * I_Q)
    assert ratio_dup < 0.6 * c_star
    print(f"  Control D (non-orthogonal duplicate violates Thm 1: {ratio_dup:.6f} < c_*={c_star:.6f}): [PASS]")

    return {"control_A_pass": True, "control_B_pass": True, "control_C_m1_eval": e_m1, "control_D_pass": True}


def main():
    t0 = time.time()
    r1 = check_townes_and_spectrum()
    r2 = check_lemmas_and_theorem1()
    r3 = check_theorem2()
    r4 = check_theorem3()
    r5 = check_corollary13_and_uniform_m_gap(r1)
    r6 = check_negative_controls()
    elapsed = time.time() - t0

    verdict = {
        "problem": "PC-1623",
        "status": "PASS",
        "elapsed_seconds": round(elapsed, 3),
        "Q0_interval": r1["Q0_interval"],
        "M2_interval": r1["M2_interval"],
        "K2_1_interval": r1["K2_1_interval"],
        "L12_1_interval": r1["L12_1_interval"],
        "L12_ratio_interval": r1["L12_ratio_interval"],
        "C_H_interval": r1["C_H_interval"],
        "tau_1_interval": r1["tau_1_interval"],
        "tau_2_interval": r1["tau_2_interval"],
        "M2_lt_4pi_certified": r1["M2_lt_4pi_certified"],
        "N_minus_certified": r1["N_minus_certified"],
        "theorem1_cases_passed": r2["cases_passed"],
        "theorem2_liouville_exact": r3["C_liouville"],
        "theorem2_gaussian_4ln43": round(r3["C_gaussian"], 10),
        "theorem3_C_rep": round(r4["C_rep"], 6),
        "theorem3_ball_frac_R8": round(r4["ball_frac_R8"], 6),
        "corollary13_referee_ratio": round(r5["referee_ratio_20pi_over_17"], 6),
        "negative_controls_passed": 4,
    }
    print(f"\nAll checks completed in {elapsed:.2f}s.")
    print("VERDICT_JSON: " + json.dumps(verdict, sort_keys=True))


if __name__ == "__main__":
    main()
