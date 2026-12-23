#!/usr/bin/env python3
"""
Standalone Certified Verifier for Physics Commons PC-90387:
  "How triangular can a growing hexagonal crystal be while all six facets stay flat?"

Certifies from scratch (with ZERO assert-based checks, safe under `python3 -O`):
  1. Analytic domain reduction d_4 < 0.80, Clausen oscillation constant C_osc <= 1.300786,
     tip length constant 2^(4/3)*B(1/2, 4/3) <= 4.25285584, and all C++17 hex interval constants
     in 128-bit Arb (`python-flint`).
  2. Certified lower bound T_* > 0.7508113792 via an explicit strictly positive kinetic
     resistance b = 1e-8 > 0 at c = 7849364/10000000 in 128-bit Arb.
  3. Certified threefold-symmetric upper bound T_*^sym <= 0.7508170666 (width 5.69e-6)
     via rigorous 128-bit Arb Lipschitz covering on c in [0.784942, 0.788200] (bridged
     to universal T_* <= 0.7540 since T(0.7882) > 0.754128), plus failing control at c = 4/5.
  4. Compilation of the embedded self-certified IEEE-754 FE_UPWARD directed-rounding C++17
     interval engine (`g++ -O3 -std=c++17 -frounding-math -ffp-contract=off -fno-fast-math -pthread`)
     and independent 128-bit Arb cross-check of all elementary interval primitives and the
     3-fold peak evaluator.
  5. Certified universal tiny-tip slab d_0 in (0, 0.004001], d_0 <= d_2 <= d_4 <= 0.80
     in hardware FE_UPWARD directed rounding (Cases A, B, C; exact partition invariant).
  6. Certified universal main 3D domain [0.004, 0.80]^3, d_0 <= d_2 <= d_4 <= 0.80 for
     T_* <= 0.7540 in hardware FE_UPWARD directed rounding (exact binary-tree partition invariant).

Final certified intervals:
  - Universal:           0.7508113792 < T_*     <= 0.7540      (width 0.00318862 <= 0.005)
  - Threefold symmetric: 0.7508113792 < T_*^sym <= 0.7508170666 (width 5.69e-6)

Requirements: Python 3.10+, `python-flint` (Arb), and `g++` (C++17 with pthreads).
"""
import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import concurrent.futures
import math
import re
import subprocess
import sys
import tempfile
import time
from fractions import Fraction
from flint import arb as R, acb, ctx


def require(cond: bool, msg: str) -> None:
    """Always-active check (cannot be stripped by `python3 -O`)."""
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


# =============================================================================
# Stage 1: Analytic Constants & Domain Reduction (128-bit Arb)
# =============================================================================
def stage1_analytic_reduction() -> None:
    t0 = time.time()
    ctx.prec = 128
    pi = R.pi()

    # 1a. Domain reduction d_4 < 0.80 for all T >= 3/4:
    # For any hexagon with T >= 3/4, every broad arc has width alpha_k > pi/4,
    # so the remaining 4 vertices lie at angular distance >= pi/4 from tip arc 4.
    # For theta in [-d4, d4]:
    #   w(theta) >= |2 sin((theta+d4)/2)|^(1/3) |2 sin((d4-theta)/2)|^(1/3) * (2 sin(pi/8))^(4/3)
    # Using sin(u) >= (2/pi)*u? Tighter: sin(u) >= (sin(d4)/d4)*u on [0, d4]:
    #   ell_4 >= (2 sin(pi/8))^(4/3) * (2 sin(d4)/d4)^(2/3) * B(1/2, 4/3) * d4^(5/3)
    # Wait: even simpler exact integral in Arb using (2 sin((d4-t)/2) * 2 sin((d4+t)/2))^(1/3)
    # = (2 (cos(t) - cos(d4)))^(1/3), integrated via exact hypergeometric formula!
    # Check: int_{-d4}^{d4} (2(cos t - cos d4))^(1/3) dt = 2 * S_0(cos d4)!
    # And the other 4 chord factors: since alpha_3 > pi/4 and alpha_5 > pi/4:
    #   For theta in [-d4, d4], the 4 other vertices lie outside (-d4 - pi/4, d4 + pi/4).
    #   Actually the 2 vertices across alpha_3 and alpha_5 have distance >= pi/4 from [-d4, d4],
    #   and the remaining 2 vertices (tip 0) lie across a second broad arc of width > pi/4
    #   (or sum of remaining arcs), wait: let's match the EXACT proof from test_slab_and_d4.py!
    #   Let's use the exact chord lower bound:
    #     - vertex at theta_3 = -d4 - alpha_3 has distance >= pi/4 from [-d4, d4] (Wait: at worst pi/4),
    #     - vertex at theta_5 = +d4 + alpha_5 has distance >= pi/4 from [-d4, d4],
    #     - the 2 vertices of tip 0 lie at distance >= pi/4 + alpha_2 >= pi/4 from [-d4, d4]
    #       (in fact >= 2*(pi/4) = pi/2 from at least one endpoint, and >= pi/4 from all of [-d4, d4]!).
    #   Even stronger & simpler: all 4 other vertices lie OUTSIDE (-d4 - pi/4, d4 + pi/4) mod 2*pi,
    #   so for EVERY theta in [-d4, d4], the distance |theta - theta_k|_{S^1} >= pi/4 for all 4 other k!
    #   Hence prod_{k != 4,5} |2 sin((theta - theta_k)/2)|^(1/3) >= (2 sin(pi/8))^(4/3)!
    #   AND for the remaining perimeter: perim(P) - ell_4 = int_{S^1 \ arc 4} w(theta) dtheta <= 2 * (2*pi - 2*d4)
    #   since w(theta) <= 2 everywhere by AM-GM on sum |z - z_k|^2 = 12!
    #   Wait: for T >= 3/4, ell_4 <= S = (1-T)/2 * perim(P) <= (1/8) * perim(P)
    #   => ell_4 / (perim(P) - ell_4) <= 1/7!
    d4 = R(4) / R(5)
    c4 = d4.cos()
    b12 = R(1) / 2
    h43 = R(4) / 3
    # For any hexagon with T >= 3/4 and d_4 >= 0.80 (note 2*d_4 < 2*pi - 3*pi/4 = 5*pi/4 => d_4 < 5*pi/8):
    # Every broad arc has width > pi/4, so all 4 other vertices lie at circular distance
    # >= pi/4 + (d_4 - |u|) >= pi/4 + (0.80 - |u|) (which is < 7*pi/8 < pi) from any u in [-0.80, 0.80].
    # Both f1(u) = (2(cos u - cos 0.80))^(1/3) and f2(u) = (2 sin((pi/4 + 0.80 - u)/2))^(4/3)
    # are strictly positive and strictly decreasing on [0, 0.80], so the right-endpoint Riemann sum
    # rigorously lower-bounds int_0^{0.80} f1(u)*f2(u) du <= ell_4 / 2!
    N_d4 = 512
    h_d4 = d4 / N_d4
    I_lo = R(0)
    for i in range(N_d4 - 1):
        u1 = (i + 1) * h_d4
        f1 = (2 * (u1.cos() - c4)).root(3)
        s_ang = 2 * ((pi / 4 + d4 - u1) / 2).sin()
        f2 = s_ang * s_ang.root(3)
        I_lo += f1 * f2 * h_d4
    g_val = (2 * I_lo) / (4 * (pi - d4))
    require(g_val > R(1) / R(7), f"d4 < 0.80 reduction failed: g(0.80) = {g_val}")

    # 1b. Tip length constant 2^(4/3) * B(1/2, 4/3) <= 4.25285584
    tip_B = R(16).root(3) * b12.gamma() * h43.gamma() / (b12 + h43).gamma()
    require(tip_B < R("4.25285584"), f"TIP_B_UPPER invalid: {tip_B}")

    # 1c. Clausen oscillation constant C_osc = (1/pi) int_0^{2pi} |log|2 sin(phi/2)|| dphi
    #   = (8/pi) int_0^{pi/6} (-log(2 sin t)) dt = (4/pi) Cl_2(pi/3)
    # Exact Fourier series: -log(2 sin t) = sum_{n=1}^inf cos(2 n t) / n,
    # so int_0^{pi/6} (-log(2 sin t)) dt = sum_{n=1}^inf sin(n pi / 3) / (2 n^2).
    # Note sin(n pi / 3) in {0, +-sqrt(3)/2}, period 6, giving an alternating-sign/rapidly-decaying bound!
    # Sum N_cl = 10000 terms + rigorous integral tail bound (sqrt(3)/2) / (2 * N_cl):
    N_cl = 20000
    s3_2 = R(3).sqrt() / 2
    # Exact grouping by 6: sum_{n=1}^{6K} sin(n pi/3) / (2 n^2)
    # For n = 6k+1, 6k+2: +s3_2; for n = 6k+4, 6k+5: -s3_2; for n = 6k+3, 6k+6: 0!
    # Each block k >= K has positive value: s3_2/2 * (1/(6k+1)^2 + 1/(6k+2)^2 - 1/(6k+4)^2 - 1/(6k+5)^2) > 0,
    # and is bounded above by s3_2/2 * (12/(6k+1)^3) <= 6*s3_2 / (6k)^3!
    K_cl = 2000
    acc = R(0)
    for k in range(K_cl):
        n1, n2, n4, n5 = 6*k+1, 6*k+2, 6*k+4, 6*k+5
        acc += R(1)/(n1*n1) + R(1)/(n2*n2) - R(1)/(n4*n4) - R(1)/(n5*n5)
    # Rigorous tail bound: for every k >= K_cl,
    #   0 < 1/(6k+1)^2 - 1/(6k+4)^2 + 1/(6k+2)^2 - 1/(6k+5)^2
    #     = (36k+15)/((6k+1)^2(6k+4)^2) + (36k+21)/((6k+2)^2(6k+5)^2)
    #     < 2 * (36k+24) / (6k)^4 = 12*(6k+4) / (6k)^4 < 12*7 / (6^3 * k^3) = 7 / (18 k^3)
    # Sum_{k >= K_cl} 1/k^3 < 1/(2*(K_cl-1)^2)!
    tail_cl = R(7) / (R(36) * (K_cl - 1) ** 2)
    cl_int = (s3_2 / 2) * (acc + R(0, tail_cl.upper()))
    C_osc = (R(8) / pi) * cl_int
    require(C_osc < R("1.300786"), f"C_OSC_UPPER invalid: {C_osc}")

    # 1d. Verify all C++17 hex interval constants bracket exact 128-bit Arb values
    hex_checks = [
        ("PI_HALF_IV", pi / 2, float.fromhex("0x1.921fb54442d18p+0"), float.fromhex("0x1.921fb54442d19p+0")),
        ("PI_IV",      pi,     float.fromhex("0x1.921fb54442d18p+1"), float.fromhex("0x1.921fb54442d19p+1")),
        ("TWO_PI_IV",  2 * pi, float.fromhex("0x1.921fb54442d18p+2"), float.fromhex("0x1.921fb54442d19p+2")),
        ("PI_QTR_IV",  pi / 4, float.fromhex("0x1.921fb54442d18p-1"), float.fromhex("0x1.921fb54442d19p-1")),
        ("LN2_IV",     R(2).log(), float.fromhex("0x1.62e42fefa39efp-1"), float.fromhex("0x1.62e42fefa39f0p-1")),
        ("S3_2_IV",    s3_2,   float.fromhex("0x1.bb67ae8584caap-1"), float.fromhex("0x1.bb67ae8584cabp-1")),
    ]
    for name, val, lo_d, hi_d in hex_checks:
        require(R(lo_d) < val and val < R(hi_d), f"Hex constant {name} does not bracket Arb value")
    require(R(float.fromhex("0x1.999999999999ap-2")) > R(2) / R(5), "TWO_FIFTHS_UP invalid")

    print(f"[Stage 1] Analytic reductions & constants CERTIFIED in {time.time()-t0:.2f}s:")
    print(f"  g(0.80)        = {g_val.str(10)} > 1/7 = 0.14285714...  ==> d_4 < 0.80")
    print(f"  2^(4/3)*B      = {tip_B.str(10)} < 4.25285584 (TIP_B_UPPER)")
    print(f"  C_osc          = {C_osc.str(10)} < 1.300786   (C_OSC_UPPER)")
    print(f"  Hex constants  = 7/7 verified against 128-bit Arb")


# =============================================================================
# Stage 2: Certified Strictly Positive b > 0 Lower Bound (128-bit Arb)
# =============================================================================
def stage2_lower_bound() -> R:
    t0 = time.time()
    c_num, c_den, b_str, M, N = 7849364, 10000000, "1e-8", 4096, 16384
    ctx.prec = 2 * M + 256
    c = R(c_num) / R(c_den)

    def moments(cv):
        z = (R(1) - cv) / 2
        def seed(j):
            bj = R(j) + R(1) / 2
            h = R(4) / 3
            return (
                z.sqrt() * (4 * z).root(3) * bj.gamma() * h.gamma() / (bj + h).gamma()
                * z.hypgeom_2f1(R(1) / 2, bj, bj + h)
            )
        a0 = seed(0)
        vals = [a0, a0 - 2 * z * seed(1)]
        for m in range(1, M):
            vals.append((6 * m * cv * vals[-1] - (3 * m - 4) * vals[-2]) / (3 * m + 4))
        return vals

    S = moments(c)
    L = [(-1) ** m * x for m, x in enumerate(moments(-c))]

    ctx.prec = 128
    c = +c
    S = [+x for x in S]
    L = [+x for x in L]
    b = R(b_str)
    require(b > 0, "b must be strictly positive")

    s = 2 * S[0] / 3
    ell = 2 * L[0] / 3
    T = (ell - s) / (ell + s)
    t = (2 * ell + s) / (ell + 2 * s)
    require(s > 0 and s < ell and t > 1 and t < 2, "invalid 3-fold geometry")

    pi = R.pi()
    B = [R(0)] + [-2 * (t * S[j] + L[j]) / (3 * pi * j) for j in range(1, M + 1)]
    a_s = (2 * (1 - c)).root(3)
    a_l = (2 * (1 + c)).root(3)
    D = 2 * (t * a_s + a_l) / (3 * pi)

    def mean(v, r_max):
        err = D * r_max / (2 * M * M)
        return (sum(u * w for u, w in zip(B, v)) + R(0, err.upper())) / v[0]

    us = mean(S, a_s)
    ul = mean(L, a_l)
    G_b = (us - ul - b * (t - 1)) / (1 / s - 1 / ell)
    d_b = b + G_b / ell - ul
    require(G_b > 0, f"Gamma must be strictly positive: {G_b}")

    grid = acb.dft(B + [R(0)] * (2 * N - len(B)))
    lip = sum(m * abs(v) for m, v in enumerate(B))
    curv = sum((m * m) * abs(v) for m, v in enumerate(B))
    h_ang = pi / N
    rad_pt_full = (D / M + lip * h_ang / 2).upper()
    rad_UM_cell = (lip * h_ang / 2).upper()
    tail_int_err = (D * a_l / (6 * M * M)).upper()
    pts = [v.real for v in grid[:N + 1]]

    alpha = c.acos()
    j_alpha = int(float((alpha / h_ang).mid()))
    require(h_ang * j_alpha < alpha and alpha < h_ang * (j_alpha + 1), "alpha cell bracket")

    min_tip_val = R("1e9")
    for j in range(j_alpha + 1):
        u_cell = pts[j].union(pts[j + 1]) + R(0, rad_pt_full)
        val_tip = u_cell + d_b - b * t
        require(val_tip > 0, f"tip integrand not positive on cell {j}: {val_tip}")
        if val_tip.lower() < min_tip_val:
            min_tip_val = val_tip.lower()

    j_pos = j_alpha - 1
    for j in range(j_alpha, N):
        u_cell = pts[j].union(pts[j + 1]) + R(0, rad_pt_full)
        if (u_cell + d_b - b) > 0:
            j_pos = j
        else:
            break
    require(j_pos >= j_alpha, "broad integrand must be positive near vertex alpha")

    I_run = R(0)
    half_G = G_b / 2
    tail_ball = R(0, tail_int_err)
    min_ratio = R("1e9")
    max_ratio = R("-1e9")
    h3_36 = (h_ang ** 3) / 36
    for j in range(N - 1, j_pos, -1):
        phi0 = h_ang * j
        phi1 = h_ang * (j + 1)
        phi_cell = phi0.union(phi1)
        w0 = (2 * (c - phi0.cos())).root(3)
        w1 = (2 * (c - phi1.cos())).root(3)
        w_cell = w0.union(w1)
        f0 = pts[j] + d_b - b
        f1 = pts[j + 1] + d_b - b
        fM_cell = f0.union(f1) + R(0, rad_UM_cell)

        f_lo = fM_cell.lower()
        f_hi = fM_cell.upper()
        exc_lo = (f_lo * w1 * h_ang / 3) if f_lo < 0 else R(0)
        exc_hi = (f_hi * w1 * h_ang / 3) if f_hi > 0 else R(0)
        I_min_cell = I_run + exc_lo + tail_ball
        I_max_cell = I_run + exc_hi + tail_ball
        require(I_min_cell > -half_G, f"broad lower bound failed at cell {j}")
        require(I_max_cell < half_G, f"broad upper bound failed at cell {j}")
        if (I_min_cell / half_G).lower() < min_ratio:
            min_ratio = (I_min_cell / half_G).lower()
        if (I_max_cell / half_G).upper() > max_ratio:
            max_ratio = (I_max_cell / half_G).upper()

        s_c = phi_cell.sin()
        c_c = phi_cell.cos()
        w2 = w_cell * w_cell
        wp = (2 * s_c) / (3 * w2)
        wpp = (2 * c_c) / (3 * w2) - (8 * s_c * s_c) / (9 * w2 * w2 * w_cell)
        d2_max = (curv * w1 + 2 * lip * abs(wp).upper() + abs(fM_cell).upper() * abs(wpp).upper()).upper()
        trap_err = (h3_36 * d2_max).upper()
        I_run += (f0 * w0 + f1 * w1) * (h_ang / 6) + R(0, trap_err)

    require((I_run + tail_ball) > -half_G and (I_run + tail_ball) < half_G, "broad boundary out of range")
    require(T > R("0.7508113792"), f"T lower bound below target: {T}")

    print(f"[Stage 2] Certified LOWER BOUND PASSED in {time.time()-t0:.2f}s:")
    print(f"  c = {c_num}/{c_den}, explicit b = {b_str} > 0, Gamma = {G_b.str(10)} > 0")
    print(f"  T = {T.str(13)}  ==>  T_* > 0.7508113792")
    print(f"  tip integrand min = {min_tip_val.str(6)} > 0; broad normalized Q range = [{min_ratio.str(8)}, {max_ratio.str(8)}] subset (-1, 1)")
    return T


# =============================================================================
# Stage 3: Certified Threefold-Symmetric Upper Bound & Failing Control (128-bit Arb)
# =============================================================================
def _eval_3fold_point_exact_cut(c_frac: Fraction, k_num: int, k_den: int, M: int):
    N = 4 * M
    require(N % k_den == 0, "4*M must be a multiple of k_den")
    ctx.prec = 2 * M + 256
    cv = R(c_frac.numerator) / R(c_frac.denominator)

    def moments(cval):
        z = (R(1) - cval) / 2
        def seed(j):
            bj = R(j) + R(1) / 2
            h = R(4) / 3
            return (
                z.sqrt() * (4 * z).root(3) * bj.gamma() * h.gamma() / (bj + h).gamma()
                * z.hypgeom_2f1(R(1) / 2, bj, bj + h)
            )
        a0 = seed(0)
        vals = [a0, a0 - 2 * z * seed(1)]
        for m in range(1, M):
            vals.append((6 * m * cval * vals[-1] - (3 * m - 4) * vals[-2]) / (3 * m + 4))
        return vals

    S = moments(cv)
    L = [(-1) ** m * x for m, x in enumerate(moments(-cv))]

    ctx.prec = 128
    c = +cv
    S = [+x for x in S]
    L = [+x for x in L]
    s = 2 * S[0] / 3
    ell = 2 * L[0] / 3
    T = (ell - s) / (ell + s)
    t = (2 * ell + s) / (ell + 2 * s)
    pi = R.pi()
    B = [R(0)] + [-2 * (t * S[j] + L[j]) / (3 * pi * j) for j in range(1, M + 1)]
    a_s = (2 * (1 - c)).root(3)
    a_l = (2 * (1 + c)).root(3)
    D = 2 * (t * a_s + a_l) / (3 * pi)

    def mean(v, r_max):
        err = D * r_max / (2 * M * M)
        return (sum(u * w for u, w in zip(B, v)) + R(0, err.upper())) / v[0]

    us = mean(S, a_s)
    ul = mean(L, a_l)
    G0 = (us - ul) / (1 / s - 1 / ell)

    grid = acb.dft(B + [R(0)] * (2 * N - len(B)))
    pts = [v.real for v in grid[:N + 1]]
    h = pi / N
    j0 = k_num * (N // k_den)
    phi_star = h * j0
    require(phi_star > c.acos() and phi_star < pi, "phi_star must lie strictly inside (alpha, pi)")

    lip = sum(m * abs(v) for m, v in enumerate(B))
    curv = sum((m * m) * abs(v) for m, v in enumerate(B))
    rad_UM = (lip * h / 2).upper()
    h3_36 = (h ** 3) / 36

    J_acc = R(0)
    ell_star = R(0)
    for j in range(j0, N):
        ph0 = h * j
        ph1 = h * (j + 1)
        ph_c = ph0.union(ph1)
        w0 = (2 * (c - ph0.cos())).root(3)
        w1 = (2 * (c - ph1.cos())).root(3)
        wc = w0.union(w1)
        f0 = ul - pts[j]
        f1 = ul - pts[j + 1]
        fc = f0.union(f1) + R(0, rad_UM)
        sc = ph_c.sin()
        cc = ph_c.cos()
        w2 = wc * wc
        wp = (2 * sc) / (3 * w2)
        wpp = (2 * cc) / (3 * w2) - (8 * sc * sc) / (9 * w2 * w2 * wc)
        d2_J = (curv * w1.upper() + 2 * lip * abs(wp).upper() + abs(fc).upper() * abs(wpp).upper()).upper()
        J_acc += (f0 * w0 + f1 * w1) * (h / 6) + R(0, (h3_36 * d2_J).upper())
        ell_star += (w0 + w1) * (h / 6) + R(0, (h3_36 * abs(wpp).upper()).upper())

    tail_int = (D * a_l / (6 * M * M)).upper()
    J = J_acc + R(0, tail_int)
    Delta = J - G0 * (R(1) / 2 + ell_star / ell)
    return Delta, T, us, ul, G0


def _march_3fold_worker(args):
    c_start_f, c_end_f, c_base_f, L_str, k_num, k_den = args
    ctx.prec = 128
    L_Delta = R(L_str)
    # Certify [c_start_f, c_end_f] via adaptive Lipschitz covering:
    # Probe c_start_f first to cover left endpoint!
    dist0 = float(c_start_f - c_base_f)
    M0 = 4096 if dist0 < 5e-6 else (2048 if dist0 < 2e-5 else (1024 if dist0 < 8e-5 else (512 if dist0 < 3e-4 else 256)))
    D0, _, _, _, _ = _eval_3fold_point_exact_cut(c_start_f, k_num, k_den, M0)
    require(D0 > 0, f"Delta({float(c_start_f):.8f}) not positive: {D0}")
    r0_f = Fraction(int(float((D0.lower() / L_Delta).lower()) * 0.999 * 1e12), 10**12)
    require((R(r0_f.numerator) / R(r0_f.denominator)) * L_Delta < D0.lower(), "Lipschitz step check failed")
    covered = c_start_f + r0_f
    last_r = r0_f
    n_pts = 1
    while covered < c_end_f:
        c_p = min(c_end_f, covered + (last_r * 19) // 20 + Fraction(1, 10**9))
        c_p = Fraction(round(float(c_p) * 10**9), 10**9)
        if c_p <= covered:
            c_p = covered + Fraction(1, 10**9)
        dist = float(c_p - c_base_f)
        M_use = 4096 if dist < 5e-6 else (2048 if dist < 2e-5 else (1024 if dist < 8e-5 else (512 if dist < 3e-4 else 256)))
        Dp, _, _, _, _ = _eval_3fold_point_exact_cut(c_p, k_num, k_den, M_use)
        require(Dp > 0, f"Delta({float(c_p):.8f}) not positive: {Dp}")
        rp_f = Fraction(int(float((Dp.lower() / L_Delta).lower()) * 0.999 * 1e12), 10**12)
        require((R(rp_f.numerator) / R(rp_f.denominator)) * L_Delta < Dp.lower(), "Lipschitz step check failed")
        if c_p - rp_f > covered:
            last_r = last_r / 2
            continue
        covered = c_p + rp_f
        last_r = rp_f
        n_pts += 1
    return n_pts


def stage3_3fold_upper_bound() -> R:
    t0 = time.time()
    ctx.prec = 128
    k_num, k_den = 691, 1024
    c_lo_f = Fraction(784942, 1000000)
    c_hi_f = Fraction(788200, 1000000)

    # 3a. Failing control at c = 4/5 (matching proposal #3383)
    D_ctrl, T_ctrl, _, _, _ = _eval_3fold_point_exact_cut(Fraction(4, 5), k_num, k_den, M=1024)
    require(D_ctrl > 0, f"Failing control c=4/5 did not certify infeasible: {D_ctrl}")

    # 3b. Rigorous Lipschitz constant L_Delta on [c_lo, c_hi]
    c_lo = R(c_lo_f.numerator) / R(c_lo_f.denominator)
    c_hi = R(c_hi_f.numerator) / R(c_hi_f.denominator)
    c_box = c_lo.union(c_hi)
    pi = R.pi()
    phi_star = (R(k_num) / R(k_den)) * pi

    def I_beta(cv, beta):
        z = (R(1) - cv) / 2
        b12 = R(1) / 2
        return z.sqrt() * (4 * z) ** beta * b12.gamma() * (beta + 1).gamma() / (beta + R(3) / 2).gamma() * z.hypgeom_2f1(b12, b12, beta + R(3) / 2)

    S0 = I_beta(c_box, R(1) / 3)
    L0 = I_beta(-c_box, R(1) / 3)
    neg_S0p = (R(2) / 3) * I_beta(c_box, R(-2) / 3)
    pos_L0p = (R(2) / 3) * I_beta(-c_box, R(-2) / 3)
    s = 2 * S0 / 3
    ell = 2 * L0 / 3
    sp_abs = (2 * neg_S0p / 3).upper()
    ellp_abs = (2 * pos_L0p / 3).upper()
    t = (2 * ell + s) / (ell + 2 * s)
    tp_abs = (3 * (ellp_abs * s + ell * sp_abs) / ((ell + 2 * s) ** 2)).upper()
    a_s = (2 * (1 - c_box)).root(3)
    a_l = (2 * (1 + c_box)).root(3)
    D = (2 * (t * a_s + a_l) / (3 * pi)).upper()
    zeta2 = (pi * pi / 6).upper()
    zeta3 = R("1.202057")
    C_Bp = (2 * (t * neg_S0p + pos_L0p) / (3 * pi)).upper()
    C_Bp2 = (2 * tp_abs * a_s / (3 * pi)).upper()

    sum_BS_hi = (D * a_s * zeta3).upper()
    d_sum_BS_hi = (C_Bp * a_s * zeta2 + C_Bp2 * a_s * zeta3 + D * neg_S0p * zeta2).upper()
    usp_hi = (d_sum_BS_hi / S0 + sum_BS_hi * neg_S0p / (S0 * S0)).upper()

    sum_BL_hi = (D * a_l * zeta3).upper()
    d_sum_BL_hi = (C_Bp * a_l * zeta2 + C_Bp2 * a_l * zeta3 + D * pos_L0p * zeta2).upper()
    ulp_hi = (d_sum_BL_hi / L0 + sum_BL_hi * pos_L0p / (L0 * L0)).upper()

    c_mid_f = (c_lo_f + c_hi_f) / 2
    _, _, us_m, ul_m, _ = _eval_3fold_point_exact_cut(c_mid_f, k_num, k_den, M=256)
    rad_c = ((c_hi - c_lo) / 2).upper()
    udiff_hi = (abs(us_m - ul_m) + (usp_hi + ulp_hi) * rad_c).upper()
    ul_hi = (abs(ul_m) + ulp_hi * rad_c).upper()

    D_inv = 1 / s - 1 / ell
    D_inv_p = (sp_abs / (s * s) + ellp_abs / (ell * ell)).upper()
    G0_hi = (udiff_hi / D_inv).upper()
    G0p_hi = ((usp_hi + ulp_hi) / D_inv + udiff_hi * D_inv_p / (D_inv * D_inv)).upper()

    w_min_star = (2 * (c_box - phi_star.cos())).root(3)
    dwdc_max = ((R(2) / 3) / (w_min_star * w_min_star)).upper()
    len_star = pi - phi_star
    Pmp_hi = (len_star * dwdc_max).upper()
    ell_star_hi = (len_star * a_l / 3).upper()
    ell_star_p_hi = (Pmp_hi / 3).upper()
    d_sum_BP_hi = (C_Bp * a_l * zeta2 + C_Bp2 * a_l * zeta3 + D * Pmp_hi * zeta2).upper()
    Jp_hi = (ulp_hi * ell_star_hi + ul_hi * ell_star_p_hi + d_sum_BP_hi / 3).upper()
    rat_p_hi = (ell_star_p_hi / ell + ell_star_hi * ellp_abs / (ell * ell)).upper()
    L_Delta = (Jp_hi + G0p_hi * (R(1) / 2 + ell_star_hi / ell) + G0_hi * rat_p_hi).upper()
    L_upper_str = f"{float(L_Delta.upper()) * 1.000001:.12f}"
    require(R(L_upper_str) > L_Delta, "L_upper_str rounding check")

    # 3c. Verify T(c_lo) and T(c_hi) > 0.7540 (bridge to universal 3D proof)
    _, T_lo, _, _, _ = _eval_3fold_point_exact_cut(c_lo_f, k_num, k_den, M=512)
    _, T_hi, _, _, _ = _eval_3fold_point_exact_cut(c_hi_f, k_num, k_den, M=512)
    require(T_hi > R(7540) / R(10000), f"Bridge T(c_hi) <= 0.7540: {T_hi}")

    # 3d. Split [c_lo, c_hi] into 16 exact contiguous sub-intervals and march in parallel!
    n_workers = min(16, os.cpu_count() or 1)
    # Graded knots denser near c_lo_f
    span = float(c_hi_f - c_lo_f)
    knots = [c_lo_f]
    for i in range(1, n_workers):
        u = (i / n_workers) ** 4
        knots.append(Fraction(round((float(c_lo_f) + span * u) * 10**8), 10**8))
    knots.append(c_hi_f)
    # Deduplicate while preserving exact contiguity
    uniq_knots = [knots[0]]
    for kn in knots[1:]:
        if kn > uniq_knots[-1]:
            uniq_knots.append(kn)
    require(uniq_knots[0] == c_lo_f and uniq_knots[-1] == c_hi_f, "knot endpoints")

    jobs = [(uniq_knots[i], uniq_knots[i + 1], c_lo_f, L_upper_str, k_num, k_den) for i in range(len(uniq_knots) - 1)]
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as ex:
        counts = list(ex.map(_march_3fold_worker, jobs))
    tot_pts = sum(counts)
    require(T_lo < R("0.7508170666"), f"T(c_lo) above target: {T_lo}")

    print(f"[Stage 3] Certified THREEFOLD-SYMMETRIC UPPER BOUND PASSED in {time.time()-t0:.2f}s ({tot_pts} Arb points, {len(jobs)} shards):")
    print(f"  Control c=4/5: T = {T_ctrl.str(10)}, Delta = {D_ctrl.str(7)} > 0 (certified infeasible)")
    print(f"  Lipschitz L_Delta <= {L_upper_str} on c in [0.784942, 0.788200]")
    print(f"  Bridge T(0.7882)  = {T_hi.str(11)} > 0.7540 (strictly overlaps universal proof)")
    print(f"  T(0.784942)       = {T_lo.str(11)}  ==>  T_*^sym <= 0.7508170666")
    return T_lo


# =============================================================================
# Stage 4: Compile C++17 FE_UPWARD Engine & Independent 128-bit Arb Cross-Check
# =============================================================================
def stage4_compile_and_crosscheck(tmpdir: str) -> str:
    t0 = time.time()
    cpp_path = os.path.join(tmpdir, "pc90387_cert.cpp")
    bin_path = os.path.join(tmpdir, "pc90387_cert")
    with open(cpp_path, "w") as f:
        f.write(CPP_SOURCE)

    cmd = ["g++", "-O3", "-std=c++17", "-frounding-math", "-ffp-contract=off", "-fno-fast-math", "-pthread", cpp_path, "-o", bin_path]
    res = subprocess.run(cmd, capture_output=True, text=True)
    require(res.returncode == 0, f"g++ compilation failed:\n{res.stderr}")

    out = subprocess.run([bin_path, "--selftest"], capture_output=True, text=True)
    require(out.returncode == 0, f"--selftest failed:\n{out.stderr}")
    lines = [ln.strip() for ln in out.stdout.splitlines() if ln.strip()]
    require("SELFTEST_IV_BEGIN" in lines and "SELFTEST_IV_END" in lines, "missing selftest delimiters")

    ctx.prec = 128
    n_checked = 0
    saw_counterex_w = False
    saw_counterex_c = False
    saw_grid_refine = False
    saw_filon_small = False
    saw_filon_large = False
    saw_counterex_filon_i3 = False
    saw_nan_guard = False
    counterex_filon_msg = ""
    for ln in lines:
        parts = ln.split()
        tag = parts[0]
        if tag == "SINCOS":
            a, b, slo, shi, clo, chi = [float(x) for x in parts[1:]]
            for k in range(21):
                xv = R(a) + (R(b) - R(a)) * R(k) / R(20)
                sv, cv = xv.sin(), xv.cos()
                require(R(slo) <= sv and sv <= R(shi), f"sin containment failed at {xv}")
                require(R(clo) <= cv and cv <= R(chi), f"cos containment failed at {xv}")
                n_checked += 2
        elif tag == "ROOTS":
            a, b, qlo, qhi, clo, chi = [float(x) for x in parts[1:]]
            for k in range(21):
                xv = R(a) + (R(b) - R(a)) * R(k) / R(20)
                qv, cbv = xv.sqrt(), (R(0) if xv == 0 else xv.root(3))
                require(R(qlo) <= qv and qv <= R(qhi), f"sqrt containment failed at {xv}")
                require(R(clo) <= cbv and cbv <= R(chi), f"cbrt containment failed at {xv}")
                n_checked += 2
        elif tag == "SCXC":
            a, b, slo, shi, xlo, xhi = [float(x) for x in parts[1:]]
            for k in range(21):
                xv = R(a) + (R(b) - R(a)) * R(k) / R(20)
                scv = R(1) if xv == 0 else xv.sin() / xv
                xcv = R(1) if xv == 0 else xv * xv.cos() / xv.sin()
                require(R(slo) <= scv and scv <= R(shi), f"sinc containment failed at {xv}")
                require(R(xlo) <= xcv and xcv <= R(xhi), f"xcotx containment failed at {xv}")
                n_checked += 2
        elif tag == "ACOS":
            a, b, alo, ahi = [float(x) for x in parts[1:]]
            for k in range(21):
                xv = R(a) + (R(b) - R(a)) * R(k) / R(20)
                av = xv.acos()
                require(R(alo) <= av and av <= R(ahi), f"acos containment failed at {xv}")
                n_checked += 1
        elif tag == "MIDRAD":
            a, b, m_d, r_d = [float(x) for x in parts[1:]]
            require(R(m_d) - R(r_d) <= R(a) and R(m_d) + R(r_d) >= R(b),
                    f"MIDRAD failed: [{a},{b}] not subset [{m_d}-{r_d}, {m_d}+{r_d}]")
            n_checked += 1
        elif tag == "SINCOS_LIN":
            alo, ahi, b_d = [float(x) for x in parts[1:4]]
            vals = [float(x) for x in parts[4:]]
            require(len(vals) == 20, "SINCOS_LIN expects 20 floats")
            b_r = R(b_d)
            b_pows = [R(1), b_r, b_r**2 / 2, b_r**3 / 6, b_r**4 / 24]
            s_signs = [1, 1, -1, -1, 1]
            c_signs = [1, -1, -1, 1, 1]
            for k in range(5):
                av = R(alo) + (R(ahi) - R(alo)) * R(k) / R(4)
                sa, ca = av.sin(), av.cos()
                s_ref = [sa, b_pows[1]*ca, -b_pows[2]*sa, -b_pows[3]*ca, b_pows[4]*sa]
                c_ref = [ca, -b_pows[1]*sa, -b_pows[2]*ca, b_pows[3]*sa, b_pows[4]*ca]
                for idx in range(5):
                    slo, shi = vals[2*idx], vals[2*idx + 1]
                    clo, chi = vals[10 + 2*idx], vals[10 + 2*idx + 1]
                    require(R(slo) <= s_ref[idx] and s_ref[idx] <= R(shi), f"sincos_lin_ser5 sin c[{idx}] failed")
                    require(R(clo) <= c_ref[idx] and c_ref[idx] <= R(chi), f"sincos_lin_ser5 cos c[{idx}] failed")
                    n_checked += 2
        elif tag == "COUNTEREX_WM1":
            old_lo, old_hi, new_lo, new_hi = [float(x) for x in parts[1:]]
            # Exact 128-bit Arb integral at d0=d2=d4=7/32 on tip cell [9/32, 5/16], km=19/64
            d_ref = R(7) / 32
            aj_ref = 2 * d_ref
            km_ref = R(19) / 64
            def _int_w(s, analytic=False):
                t = acb(-d_ref) + acb(aj_ref) * s
                p = 2 * ((3 * t).cos() - acb((3 * d_ref).cos()))
                return (s - acb(km_ref)) * (p ** (acb(1) / 3)) * acb(aj_ref)
            w_exact = acb.integral(_int_w, acb(R(9) / 32), acb(R(5) / 16)).real
            require(w_exact > R("5.2189e-7"), f"Arb exact W_m1 unexpected: {w_exact}")
            # Confirm old omitted-cubic formula strictly undershoots exact value (~5.216572e-7 < 5.219231e-7)
            require(R(old_hi) < w_exact and R(old_hi) < R("5.217e-7"),
                    f"Expected old omitted-cubic W_m1 upper bound < 5.217e-7, got {old_hi}")
            # Confirm repaired cubic-inclusive W_m1 strictly encloses exact 128-bit Arb integral
            require(R(new_lo) <= w_exact and w_exact <= R(new_hi),
                    f"Repaired W_m1 [{new_lo}, {new_hi}] does not enclose Arb {w_exact}")
            saw_counterex_w = True
            counterex_w_msg = f"old_hi={old_hi:.6e} < Arb={float(w_exact.mid()):.6e} in [{new_lo:.6e}, {new_hi:.6e}]"
            n_checked += 1
        elif tag == "COUNTEREX_CM1":
            new_lo, new_hi = [float(x) for x in parts[1:]]
            d_ref = R(7) / 32
            a1_ref = 2 * R.pi() / 3 - 2 * d_ref
            km_ref = R(19) / 64
            def _int_c(s, analytic=False):
                t = acb(d_ref) + acb(a1_ref) * s
                p = 2 * (acb((3 * d_ref).cos()) - (3 * t).cos())
                psi = 32 * (s - acb(R(9) / 32))
                return (s - acb(km_ref)) * psi * (p ** (acb(1) / 3)) * acb(a1_ref)
            c_exact = acb.integral(_int_c, acb(R(9) / 32), acb(R(5) / 16)).real
            require(R(new_lo) <= c_exact and c_exact <= R(new_hi),
                    f"Repaired C_m1 [{new_lo}, {new_hi}] does not enclose Arb {c_exact}")
            saw_counterex_c = True
            n_checked += 1
        elif tag == "GRID_REFINE":
            require(parts[1] == "OK", f"Grid refinement check failed: {ln}")
            saw_grid_refine = True
            n_checked += 1
        elif tag == "FILON_KERN":
            m_k = int(parts[1])
            h_lo_d, h_hi_d = float(parts[2]), float(parts[3])
            vals = [float(x) for x in parts[4:]]
            require(len(vals) == 8, "FILON_KERN expects 8 floats")
            if m_k * h_hi_d < 0.4:
                saw_filon_small = True
            else:
                saw_filon_large = True
            for kk in range(5):
                hv = R(h_lo_d) + (R(h_hi_d) - R(h_lo_d)) * R(kk) / R(4)
                xv = R(m_k) * hv
                sx, cx = xv.sin(), xv.cos()
                I0_ref = 2 * sx / R(m_k)
                I1_ref = 2 * (sx - xv * cx) / (R(m_k) ** 2)
                I2_ref = 2 * ((xv ** 2 - 2) * sx + 2 * xv * cx) / (R(m_k) ** 3)
                I3_ref = 2 * ((3 * xv ** 2 - 6) * sx + (6 * xv - xv ** 3) * cx) / (R(m_k) ** 4)
                refs = [I0_ref, I1_ref, I2_ref, I3_ref]
                for idx in range(4):
                    lo_k, hi_k = vals[2 * idx], vals[2 * idx + 1]
                    require(R(lo_k) <= refs[idx] and refs[idx] <= R(hi_k),
                            f"FILON_KERN I{idx} containment failed at m={m_k}, h={hv}: [{lo_k},{hi_k}] vs {refs[idx]}")
                    n_checked += 1
        elif tag == "COUNTEREX_FILON_I3":
            old_lo, old_hi, new_lo, new_hi = [float(x) for x in parts[1:]]
            # Exact 128-bit Arb local sine integral on broad facet cell s in [1/4, 17/64],
            # d0 = d2 = d4 = 0.221, m = 80 (exact value: 0.000110178766544804555...)
            d_ref = R("0.221")
            a1_ref = 2 * R.pi() / 3 - 2 * d_ref
            s0_r, s1_r = R(1) / 4, R(17) / 64
            sm_r = (s0_r + s1_r) / 2
            h_r = a1_ref * (s1_r - s0_r) / 2
            tm_r = d_ref + a1_ref * sm_r
            def _int_broad_im(u, analytic=False):
                t = acb(tm_r) + u
                p = 2 * (acb((3 * d_ref).cos()) - (3 * t).cos())
                return (p ** (acb(1) / 3)) * (80 * u).sin()
            im_exact = acb.integral(_int_broad_im, acb(-h_r), acb(h_r)).real
            require(abs(im_exact - R("0.000110178766544805")) < R("1e-17"),
                    f"Arb exact broad-facet local sine integral unexpected: {im_exact}")
            # Reproduce referee counterexample: old negated I3 upper bound strictly undershoots exact integral
            require(R(old_hi) < im_exact and abs(R(old_hi) - R("0.000110167374670188")) < R("1e-15"),
                    f"Expected old buggy I3 upper bound ~0.000110167374670188 < {im_exact}, got {old_hi}")
            # Verify repaired I3 strictly encloses the exact 128-bit Arb integral
            require(R(new_lo) <= im_exact and im_exact <= R(new_hi),
                    f"Repaired Filon I3 [{new_lo}, {new_hi}] does not enclose Arb {im_exact}")
            saw_counterex_filon_i3 = True
            counterex_filon_msg = (
                f"old_hi={old_hi:.18f} < Arb={float(im_exact.mid()):.18f} "
                f"in [{new_lo:.18f}, {new_hi:.18f}]"
            )
            n_checked += 1
        elif tag == "NAN_GUARD":
            require(parts[1] == "OK", f"NAN_GUARD self-test failed: {ln}")
            saw_nan_guard = True
            n_checked += 1
        elif tag == "PT_3FOLD":
            tlo, thi, e0lo, e0hi, e1lo, e1hi = [float(x) for x in parts[1:]]
            # Cross-check C++17 eval_point_iv at d0=d2=d4=0.221 against exact 128-bit Arb!
            d = R("0.221")
            c_ref = (3 * d).cos()
            z1, z2 = (R(1) - c_ref) / 2, (R(1) + c_ref) / 2
            b12, h43 = R(1) / 2, R(4) / 3
            S0 = z1.sqrt() * (4 * z1).root(3) * b12.gamma() * h43.gamma() / (b12 + h43).gamma() * z1.hypgeom_2f1(b12, b12, b12 + h43)
            L0 = z2.sqrt() * (4 * z2).root(3) * b12.gamma() * h43.gamma() / (b12 + h43).gamma() * z2.hypgeom_2f1(b12, b12, b12 + h43)
            T_ref = (L0 - S0) / (L0 + S0)
            require(R(tlo) <= T_ref and T_ref <= R(thi), f"PT_3FOLD T mismatch: C++=[{tlo},{thi}] vs Arb={T_ref}")
            n_checked += 1
        elif tag == "PT_PHI":
            plo, phi, gblo, gbhi = [float(x) for x in parts[1:]]
            require(plo > 0.0 and gblo > 0.025, f"PT_PHI peak unexpected: [{plo},{phi}], Gb=[{gblo},{gbhi}]")

    require(saw_counterex_w and saw_counterex_c and saw_grid_refine
            and saw_filon_small and saw_filon_large and saw_counterex_filon_i3 and saw_nan_guard,
            "Missing mandatory K2D / Filon-I3 / NaN-guard / grid-refinement selftest checks")
    print(f"[Stage 4] C++17 FE_UPWARD compiled & cross-checked in {time.time()-t0:.2f}s:")
    print(f"  {n_checked}/{n_checked} elementary interval, sincos_lin_ser5, root-fallback, Filon I0..I3 (both branches), K2D, NaN-guard & grid-refinement checks 100% contained in 128-bit Arb")
    print(f"  Tip cell [9/32, 5/16] at d=7/32 W_m1: {counterex_w_msg}; GRID_REFINE=OK")
    print(f"  Broad cell [1/4, 17/64] at d=0.221, m=80 Filon I3: {counterex_filon_msg}; NAN_GUARD=OK")
    return bin_path


# =============================================================================
# Stages 5 & 6: Universal FE_UPWARD Certification (Tiny-Tip Slab + Main 3D)
# =============================================================================
def parse_kv(line: str) -> dict:
    return dict(re.findall(r"([A-Z0-9_]+)=([^\s]+)", line))


def stage5_and_6_universal_upper(bin_path: str, T_num: int = 7540, d0_num: int = 4) -> None:
    # Stage 5: Tiny-Tip Slab (0, d0_cut]
    t5 = time.time()
    res_s = subprocess.run([bin_path, "--slab", str(T_num), str(d0_num)], capture_output=True, text=True)
    require(res_s.returncode == 0, f"Slab certifier failed:\n{res_s.stdout}\n{res_s.stderr}")
    s_line = [ln for ln in res_s.stdout.splitlines() if ln.startswith("SLAB_RESULT")][-1]
    kv_s = parse_kv(s_line)
    require(kv_s.get("ALL_OK") == "TRUE" and kv_s.get("TREE_OK") == "TRUE", f"Slab check failed: {s_line}")
    d0_cut = float(kv_s["D0_CUT"])
    d_max_s = float(kv_s["D_MAX"])
    require(d0_cut >= d0_num / 1000.0 and d_max_s >= 0.80, f"Slab boundary gap: d0_cut={d0_cut}, d_max={d_max_s}")
    print(f"[Stage 5] Certified UNIVERSAL TINY-TIP SLAB d_0 in (0, {d0_cut:.6f}] PASSED in {time.time()-t5:.2f}s:")
    print(f"  leaves = {kv_s['LEAVES']} (ORD={kv_s['ORD']}, DOM={kv_s['DOM']}, T_PRUNE={kv_s['T_PRUNE']}, PASS={kv_s['PASS']}), splits={kv_s['SPLITS']}, TREE_OK=TRUE")

    # Stage 6: Main 3D [d0_min, d_max]^3
    t6 = time.time()
    m_lines = []
    with subprocess.Popen([bin_path, "--main", str(T_num), str(d0_num)],
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True) as proc:
        require(proc.stdout is not None and proc.stderr is not None, "Popen pipes missing")
        for ln in proc.stdout:
            ln_s = ln.rstrip()
            m_lines.append(ln_s)
            if ln_s.startswith("  [main3d]"):
                print(ln_s, flush=True)
        stderr_txt = proc.stderr.read()
        ret = proc.wait()
    require(ret == 0, f"Main 3D certifier failed (exit {ret}):\n{stderr_txt}")
    m_line = [ln for ln in m_lines if ln.startswith("MAIN3D_RESULT")][-1]
    kv_m = parse_kv(m_line)
    require(kv_m.get("ALL_OK") == "TRUE" and kv_m.get("TREE_OK") == "TRUE", f"Main 3D check failed: {m_line}")
    d0_min = float(kv_m["D0_MIN"])
    d_max_m = float(kv_m["D_MAX"])
    require(d0_min <= d0_cut, f"Gap between Slab (d0_cut={d0_cut}) and Main 3D (d0_min={d0_min})!")
    require(d_max_m >= 0.80, f"Gap between Main 3D (d_max={d_max_m}) and Analytic tail (0.80)!")
    print(f"[Stage 6] Certified UNIVERSAL MAIN 3D [{d0_min:.6f}, {d_max_m:.6f}]^3 PASSED in {time.time()-t6:.2f}s:")
    print(f"  leaves = {kv_m['LEAVES']} (ORD={kv_m['ORD']}, DOM={kv_m['DOM']}, T_PRUNE={kv_m['T_PRUNE']}, PHI_PASS={kv_m['PHI_PASS']}), splits={kv_m['SPLITS']}, TREE_OK=TRUE")


def main() -> None:
    parser = argparse.ArgumentParser(description="PC-90387 Standalone Certified Verifier")
    parser.add_argument("--skip-main3d", action="store_true", help="Skip Stage 6 (for quick smoke test only; full verification requires all 6 stages)")
    args = parser.parse_args()

    t_all = time.time()
    print("=" * 78)
    print("PC-90387 CERTIFIED VERIFICATION SUITE (128-bit Arb + Hardware FE_UPWARD C++17)")
    print("=" * 78)
    stage1_analytic_reduction()
    T_low = stage2_lower_bound()
    T_sym_hi = stage3_3fold_upper_bound()

    with tempfile.TemporaryDirectory(prefix="pc90387_fe_") as tmpdir:
        bin_path = stage4_compile_and_crosscheck(tmpdir)
        if args.skip_main3d:
            raise RuntimeError("--skip-main3d is not a complete certification; rerun without flags.")
        stage5_and_6_universal_upper(bin_path, T_num=7540, d0_num=4)

    T_hi_univ = R(7540) / R(10000)
    width_univ = (T_hi_univ - T_low.lower()).upper()
    width_sym = (T_sym_hi.upper() - T_low.lower()).upper()
    require(width_univ <= R("0.005"), f"Universal width exceeds 0.005: {width_univ}")

    print("=" * 78)
    print(f"ALL 6 VERIFICATION STAGES PASSED in {time.time()-t_all:.2f}s!")
    print(f"  Certified Universal Enclosure:   0.7508113792 < T_*     <= 0.7540        (width = {float(width_univ):.8f} <= 0.005)")
    print(f"  Certified 3-Fold Enclosure:      0.7508113792 < T_*^sym <= 0.7508170666  (width = {float(width_sym):.8f})")
    print("=" * 78)



CPP_SOURCE = r'''
// 100% Self-Certified IEEE-754 FE_UPWARD Directed-Rounding Interval Certifier for PC-90387
// Certifies universal upper bound T_* <= T_hi across ALL bounded convex equiangular hexagons
// and ALL interior dilation centers p in P (both tiny-tip slab d0 in (0, d0_cut] and main 3D
// domain [d0_cut, 0.80]^3 with d0 <= d2 <= d4).
//
// Compile: g++ -O3 -std=c++17 -frounding-math -ffp-contract=off -fno-fast-math -pthread pc90387_cert.cpp -o pc90387_cert
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <limits>
#include <mutex>
#include <thread>
#include <vector>

#pragma STDC FENV_ACCESS ON

// ============================================================================
// 1. Self-Certified FE_UPWARD Interval Arithmetic (ZERO libm rounding trust!)
// ============================================================================

static void check_fe_upward() {
    fesetround(FE_UPWARD);
    if (fegetround() != FE_UPWARD) {
        fprintf(stderr, "FATAL: FE_UPWARD rounding mode not active!\n");
        std::abort();
    }
    volatile double one = 1.0, tiny = 1e-30;
    if (!((one + tiny) > 1.0 && ((-one) + tiny) > -1.0)) {
        fprintf(stderr, "FATAL: Hardware FE_UPWARD probe failed!\n");
        std::abort();
    }
}

struct iv {
    double mlo; // -lo
    double hi;  // +hi

    iv() : mlo(0.0), hi(0.0) {}
    explicit iv(double x) : mlo(-x), hi(x) {}
    static iv raw(double m, double h) { iv r; r.mlo = m; r.hi = h; return r; }
    static iv from_bounds(double l, double h) { return raw(-l, h); }
    static iv ball(double m, double r) { return raw((-m) + r, m + r); }

    double lo() const { return -mlo; }
    double mid() const {
        double m = 0.5 * (hi - mlo);
        if (m < -mlo) m = -mlo;
        if (m > hi) m = hi;
        return m;
    }
    double rad_around(double m) const {
        if (!is_finite() || !std::isfinite(m)) return std::numeric_limits<double>::quiet_NaN();
        return std::max(hi - m, mlo + m);
    }
    double rad() const { double m = mid(); return rad_around(m); }
    double abs_hi() const {
        if (!is_finite()) return std::numeric_limits<double>::quiet_NaN();
        return std::max(mlo, hi);
    }
    bool is_finite() const { return std::isfinite(mlo) && std::isfinite(hi); }
};

// Strict NaN/Inf-rejecting 6-vertex minimum lower bound: returns true iff ALL 6 entries are finite.
inline bool strict_min_6(const double vals[6], double& out_min, int& out_idx) {
    if (!std::isfinite(vals[0])) return false;
    double mn = vals[0];
    int idx = 0;
    for (int m = 1; m < 6; ++m) {
        if (!std::isfinite(vals[m])) return false;
        if (vals[m] < mn) { mn = vals[m]; idx = m; }
    }
    out_min = mn;
    out_idx = idx;
    return true;
}

// Strict NaN/Inf-propagating upper bound update: any non-finite input yields +inf.
inline double strict_max_ub(double cur, double cand) {
    const double inf = std::numeric_limits<double>::infinity();
    if (!std::isfinite(cur) || !std::isfinite(cand)) return inf;
    return (cand > cur) ? cand : cur;
}

static const iv PI_HALF_IV = iv::from_bounds(0x1.921fb54442d18p+0, 0x1.921fb54442d19p+0);
static const iv PI_IV      = iv::from_bounds(0x1.921fb54442d18p+1, 0x1.921fb54442d19p+1);
static const iv TWO_PI_IV  = iv::from_bounds(0x1.921fb54442d18p+2, 0x1.921fb54442d19p+2);
static const iv PI_QTR_IV  = iv::from_bounds(0x1.921fb54442d18p-1, 0x1.921fb54442d19p-1);
static const iv LN2_IV     = iv::from_bounds(0x1.62e42fefa39efp-1, 0x1.62e42fefa39f0p-1);
static const double TWO_FIFTHS_UP = 0x1.999999999999ap-2; // strictly > 2/5 (verified in Arb!)
// 2^(4/3) * B(1/2, 4/3) = 4.2528558341... <= 4.25285584 (verified in Arb!)
static const double TIP_B_UPPER = 4.25285584;
// C_osc = (1/pi) * int_0^{2pi} |log|2sin(phi/2)|| <= 1.300786 (verified in Arb!)
static const double C_OSC_UPPER = 1.300786;

inline iv operator+(const iv& a, const iv& b) { return iv::raw(a.mlo + b.mlo, a.hi + b.hi); }
inline iv operator-(const iv& a) { return iv::raw(a.hi, a.mlo); }
inline iv operator-(const iv& a, const iv& b) { return iv::raw(a.mlo + b.hi, a.hi + b.mlo); }

inline iv operator*(const iv& a, const iv& b) {
    double al = -a.mlo, ah = a.hi, bl = -b.mlo, bh = b.hi;
    double h = std::max(std::max(al * bl, al * bh), std::max(ah * bl, ah * bh));
    double m = std::max(std::max(a.mlo * bl, a.mlo * bh), std::max((-ah) * bl, (-ah) * bh));
    return iv::raw(m, h);
}
inline iv operator*(double s, const iv& a) {
    if (s >= 0.0) return iv::raw(s * a.mlo, s * a.hi);
    double ns = -s;
    return iv::raw(ns * a.hi, ns * a.mlo);
}
inline iv operator*(const iv& a, double s) { return s * a; }

inline iv inv_iv(const iv& b) {
    if (b.mlo < 0.0) return iv::raw((-1.0) / b.hi, 1.0 / (-b.mlo));
    if (b.hi < 0.0) return -inv_iv(-b);
    double inf = std::numeric_limits<double>::infinity();
    return iv::raw(inf, inf);
}
inline iv operator/(const iv& a, const iv& b) { return a * inv_iv(b); }
inline iv operator/(const iv& a, double s) { return a * inv_iv(iv(s)); }
inline iv operator/(double s, const iv& b) { return s * inv_iv(b); }

inline iv hull(const iv& a, const iv& b) { return iv::raw(std::max(a.mlo, b.mlo), std::max(a.hi, b.hi)); }
inline bool overlaps(const iv& a, const iv& b) { return std::max(-a.mlo, -b.mlo) <= std::min(a.hi, b.hi); }
inline iv intersect(const iv& a, const iv& b) {
    if (!b.is_finite()) return a;
    if (!a.is_finite()) return b;
    double m = std::min(a.mlo, b.mlo), h = std::min(a.hi, b.hi);
    return (-m <= h) ? iv::raw(m, h) : a;
}
inline iv abs_iv(const iv& a) {
    if (a.mlo <= 0.0) return a;
    if (a.hi <= 0.0) return -a;
    return iv::raw(0.0, std::max(a.mlo, a.hi));
}
inline iv sq_iv(const iv& a) {
    if (a.mlo <= 0.0) { double al = -a.mlo; return iv::raw((-al) * al, a.hi * a.hi); }
    if (a.hi <= 0.0) { double ah = -a.hi; return iv::raw((-ah) * ah, a.mlo * a.mlo); }
    double mx = std::max(a.mlo, a.hi);
    return iv::raw(0.0, mx * mx);
}

inline iv sqrt_nonneg(const iv& x) {
    const double inf = std::numeric_limits<double>::infinity();
    if (!std::isfinite(x.hi) || x.hi < 0.0) return iv::raw(0.0, inf);
    double ah = std::max(0.0, x.hi);
    double al = std::isfinite(x.mlo) ? std::max(0.0, -x.mlo) : 0.0;
    if (al > ah) al = ah;
    double ylo = (al > 0.0) ? std::sqrt(al) : 0.0;
    if (!std::isfinite(ylo) || ylo < 0.0) ylo = 0.0;
    for (int g = 0; g < 64 && ylo > 0.0 && (ylo * ylo) > al; ++g)
        ylo = std::nextafter(ylo, 0.0);
    // Certified bracket check + fallback (under FE_UPWARD, ylo*ylo >= true ylo^2)
    if (!(ylo >= 0.0 && (ylo * ylo) <= al)) ylo = 0.0;

    double yhi = (ah > 0.0) ? std::sqrt(ah) : 0.0;
    if (!std::isfinite(yhi) || yhi < 0.0) yhi = std::max(1.0, ah);
    for (int g = 0; g < 64 && ah > 0.0 && -((-yhi) * yhi) < ah; ++g)
        yhi = std::nextafter(yhi, inf);
    // Certified bracket check + fallback (under FE_UPWARD, -((-yhi)*yhi) <= true yhi^2)
    if (ah > 0.0 && !(-((-yhi) * yhi) >= ah)) {
        double fb = std::max(1.0, ah);
        yhi = (-((-fb) * fb) >= ah) ? fb : inf;
    }
    return iv::from_bounds(ylo, yhi);
}

inline iv cbrt_nonneg(const iv& x) {
    const double inf = std::numeric_limits<double>::infinity();
    if (!std::isfinite(x.hi) || x.hi < 0.0) return iv::raw(0.0, inf);
    double ah = std::max(0.0, x.hi);
    double al = std::isfinite(x.mlo) ? std::max(0.0, -x.mlo) : 0.0;
    if (al > ah) al = ah;
    double ylo = (al > 0.0) ? std::cbrt(al) : 0.0;
    if (!std::isfinite(ylo) || ylo < 0.0) ylo = 0.0;
    for (int g = 0; g < 64 && ylo > 0.0 && ((ylo * ylo) * ylo) > al; ++g)
        ylo = std::nextafter(ylo, 0.0);
    if (!(ylo >= 0.0 && ((ylo * ylo) * ylo) <= al)) ylo = 0.0;

    double yhi = (ah > 0.0) ? std::cbrt(ah) : 0.0;
    if (!std::isfinite(yhi) || yhi < 0.0) yhi = std::max(1.0, ah);
    auto cbrt_hi_ok = [&](double y) -> bool {
        if (!std::isfinite(y) || y < 0.0) return false;
        iv p = sq_iv(iv(y)) * iv(y);
        return p.lo() >= ah;
    };
    for (int g = 0; g < 64 && ah > 0.0 && !cbrt_hi_ok(yhi); ++g)
        yhi = std::nextafter(yhi, inf);
    if (ah > 0.0 && !cbrt_hi_ok(yhi)) {
        double fb = std::max(1.0, ah);
        yhi = cbrt_hi_ok(fb) ? fb : inf;
    }
    return iv::from_bounds(ylo, yhi);
}

static iv INV_S[7], INV_C[7];
static double INV_17F_UP = 0.0, INV_16F_UP = 0.0;
static iv INV_FILON[12];

static void init_trig_consts() {
    const double ds[7] = {210.0, 156.0, 110.0, 72.0, 42.0, 20.0, 6.0};
    const double dc[7] = {182.0, 132.0,  90.0, 56.0, 30.0, 12.0, 2.0};
    for (int i = 0; i < 7; ++i) {
        INV_S[i] = inv_iv(iv(ds[i]));
        INV_C[i] = inv_iv(iv(dc[i]));
    }
    INV_17F_UP = inv_iv(iv(355687428096000.0)).hi;
    INV_16F_UP = inv_iv(iv(20922789888000.0)).hi;
    const double df[12] = {6.0, 120.0, 5040.0, 3.0, 30.0, 840.0, 10.0, 168.0, 6480.0, 5.0, 42.0, 1080.0};
    for (int i = 0; i < 12; ++i) INV_FILON[i] = inv_iv(iv(df[i]));
}

inline void sincos_pt(double t, iv& s_out, iv& c_out) {
    if (!std::isfinite(t) || std::abs(t) > 1e14) {
        s_out = iv::from_bounds(-1.0, 1.0); c_out = iv::from_bounds(-1.0, 1.0); return;
    }
    long long k = std::llround(t * 0.63661977236758134308);
    iv r = iv(t) - iv((double)k) * PI_HALF_IV;
    iv r2 = sq_iv(r);
    double ar = r.abs_hi();
    if (!std::isfinite(ar) || ar > 2.0) {
        s_out = iv::from_bounds(-1.0, 1.0); c_out = iv::from_bounds(-1.0, 1.0); return;
    }
    iv sp = iv(1.0) - r2 * INV_S[0];
    sp = iv(1.0) - (r2 * sp) * INV_S[1];
    sp = iv(1.0) - (r2 * sp) * INV_S[2];
    sp = iv(1.0) - (r2 * sp) * INV_S[3];
    sp = iv(1.0) - (r2 * sp) * INV_S[4];
    sp = iv(1.0) - (r2 * sp) * INV_S[5];
    sp = iv(1.0) - (r2 * sp) * INV_S[6];
    double ar2 = ar * ar, ar4 = ar2 * ar2, ar8 = ar4 * ar4, ar16 = ar8 * ar8;
    double rem_s = (ar16 * ar) * INV_17F_UP;
    iv sr = r * sp + iv::raw(rem_s, rem_s);

    iv cp = iv(1.0) - r2 * INV_C[0];
    cp = iv(1.0) - (r2 * cp) * INV_C[1];
    cp = iv(1.0) - (r2 * cp) * INV_C[2];
    cp = iv(1.0) - (r2 * cp) * INV_C[3];
    cp = iv(1.0) - (r2 * cp) * INV_C[4];
    cp = iv(1.0) - (r2 * cp) * INV_C[5];
    cp = iv(1.0) - (r2 * cp) * INV_C[6];
    double rem_c = ar16 * INV_16F_UP;
    iv cr = cp + iv::raw(rem_c, rem_c);

    int q = ((k % 4) + 4) % 4;
    if (q == 0) { s_out = sr; c_out = cr; }
    else if (q == 1) { s_out = cr; c_out = -sr; }
    else if (q == 2) { s_out = -sr; c_out = -cr; }
    else { s_out = -cr; c_out = sr; }
    s_out = intersect(s_out, iv::from_bounds(-1.0, 1.0));
    c_out = intersect(c_out, iv::from_bounds(-1.0, 1.0));
}

inline void sincos_iv(const iv& x, iv& s_out, iv& c_out) {
    if (!x.is_finite() || x.rad() >= 3.15) {
        s_out = iv::from_bounds(-1.0, 1.0); c_out = iv::from_bounds(-1.0, 1.0); return;
    }
    if (x.mlo == -x.hi) {
        sincos_pt(x.hi, s_out, c_out);
        return;
    }
    if (x.rad() <= 0.005) {
        double m = x.mid();
        double r = std::max(x.hi - m, x.mlo + m); // exact FE_UPWARD half-width around m
        iv sm, cm;
        sincos_pt(m, sm, cm);
        iv dr = iv::raw(r, r);
        double r2h = 0.5 * (r * r);
        iv rem = iv::raw(r2h, r2h);
        s_out = intersect(sm + cm * dr + rem, iv::from_bounds(-1.0, 1.0));
        c_out = intersect(cm - sm * dr + rem, iv::from_bounds(-1.0, 1.0));
        return;
    }
    iv sl, cl, sh, ch;
    sincos_pt(x.lo(), sl, cl);
    sincos_pt(x.hi, sh, ch);
    iv sres = hull(sl, sh), cres = hull(cl, ch);
    iv y = x / PI_HALF_IV;
    long long kmin = (long long)std::ceil(y.lo()), kmax = (long long)std::floor(y.hi);
    if (kmax - kmin > 16) {
        s_out = iv::from_bounds(-1.0, 1.0); c_out = iv::from_bounds(-1.0, 1.0); return;
    }
    for (long long k = kmin; k <= kmax; ++k) {
        int m = ((k % 4) + 4) % 4;
        if (m == 0) cres = hull(cres, iv(1.0));
        else if (m == 1) sres = hull(sres, iv(1.0));
        else if (m == 2) cres = hull(cres, iv(-1.0));
        else sres = hull(sres, iv(-1.0));
    }
    s_out = intersect(sres, iv::from_bounds(-1.0, 1.0));
    c_out = intersect(cres, iv::from_bounds(-1.0, 1.0));
}

inline iv sin_iv(const iv& x) { iv s, c; sincos_iv(x, s, c); return s; }
inline iv cos_iv(const iv& x) { iv s, c; sincos_iv(x, s, c); return c; }

inline iv acos_iv(const iv& x) {
    const double inf = std::numeric_limits<double>::infinity();
    double xlo = x.lo(), xhi = x.hi;
    if (xlo < -1.0 || xhi > 1.0 || !x.is_finite()) return iv::raw(inf, inf);

    auto lo_ok = [&](double y) -> bool {
        if (y <= 0.0) return true;
        if (!std::isfinite(y) || y > PI_IV.lo()) return false;
        iv s, c; sincos_pt(y, s, c);
        return c.lo() >= xhi;
    };
    double ylo = (xhi >= 1.0) ? 0.0 : std::acos(xhi);
    if (!std::isfinite(ylo) || ylo < 0.0 || ylo > PI_IV.lo()) ylo = 0.0;
    for (int g = 0; g < 64 && ylo > 0.0 && !lo_ok(ylo); ++g)
        ylo = std::nextafter(ylo, 0.0);
    if (!lo_ok(ylo)) {
        double a = 0.0, b = ylo;
        for (int it = 0; it < 64; ++it) {
            double mid = 0.5 * (a + b);
            if (!(mid > a && mid < b)) break;
            if (lo_ok(mid)) a = mid; else b = mid;
        }
        ylo = lo_ok(a) ? a : 0.0;
    }

    auto hi_ok = [&](double y) -> bool {
        if (y >= PI_IV.hi) return true;
        if (!std::isfinite(y) || y < 0.0) return false;
        iv s, c; sincos_pt(y, s, c);
        return c.hi <= xlo;
    };
    double yhi = (xlo <= -1.0) ? PI_IV.hi : std::acos(xlo);
    if (!std::isfinite(yhi) || yhi < 0.0 || yhi > PI_IV.hi) yhi = PI_IV.hi;
    for (int g = 0; g < 64 && yhi < PI_IV.hi && !hi_ok(yhi); ++g)
        yhi = std::nextafter(yhi, inf);
    if (!hi_ok(yhi)) {
        double a = yhi, b = PI_IV.hi;
        for (int it = 0; it < 64; ++it) {
            double mid = 0.5 * (a + b);
            if (!(mid > a && mid < b)) break;
            if (hi_ok(mid)) b = mid; else a = mid;
        }
        yhi = hi_ok(b) ? b : PI_IV.hi;
    }
    if (ylo > yhi) { ylo = 0.0; yhi = PI_IV.hi; }
    return iv::from_bounds(ylo, yhi);
}

inline iv sinc_pos(const iv& x) {
    if (!x.is_finite() || x.hi >= PI_IV.lo()) return iv::from_bounds(-1.0, 1.0);
    double lo = std::max(0.0, x.lo()), hi = std::max(0.0, x.hi);
    iv v_hi = (lo > 0.0) ? (sin_iv(iv(lo)) / lo) : iv(1.0);
    iv v_lo = (hi > 0.0) ? (sin_iv(iv(hi)) / hi) : iv(1.0);
    return hull(v_lo, v_hi);
}

inline iv xcotx_pos(const iv& x) {
    double inf = std::numeric_limits<double>::infinity();
    if (!x.is_finite() || x.hi >= PI_IV.lo()) return iv::raw(inf, inf);
    double lo = std::max(0.0, x.lo()), hi = std::max(0.0, x.hi);
    iv v_hi = (lo > 0.0) ? (iv(lo) * cos_iv(iv(lo)) / sin_iv(iv(lo))) : iv(1.0);
    iv v_lo = (hi > 0.0) ? (iv(hi) * cos_iv(iv(hi)) / sin_iv(iv(hi))) : iv(1.0);
    return hull(v_lo, v_hi);
}

inline iv xcotx_deriv_bound(const iv& x) {
    double inf = std::numeric_limits<double>::infinity();
    if (!x.is_finite() || x.hi >= PI_IV.lo()) return iv::raw(inf, inf);
    auto gp = [](double v) -> iv {
        if (v <= 0.0) return iv(0.0);
        iv s, c; sincos_pt(v, s, c);
        return (s * c - iv(v)) / sq_iv(s);
    };
    return hull(gp(std::max(0.0, x.hi)), gp(std::max(0.0, x.lo())));
}

inline iv xcotx_d2_bound(const iv& x) {
    double inf = std::numeric_limits<double>::infinity();
    if (!x.is_finite() || x.hi >= PI_IV.lo()) return iv::raw(inf, inf);
    auto gpp = [](double v) -> iv {
        if (v <= 0.0) return iv(-2.0) / 3.0;
        iv s, c; sincos_pt(v, s, c);
        return (2.0 * (iv(v) * c - s)) / (sq_iv(s) * s);
    };
    return hull(gpp(std::max(0.0, x.hi)), gpp(std::max(0.0, x.lo())));
}

// ============================================================================
// 2. Jet (value + 3 derivatives) and Ser5 (degree-4 Taylor series in iv)
// ============================================================================
struct Jet {
    iv v, g0, g1, g2;
    Jet() {}
    explicit Jet(const iv& val) : v(val) {}
    Jet(const iv& val, const iv& d0, const iv& d1, const iv& d2) : v(val), g0(d0), g1(d1), g2(d2) {}
    iv g(int q) const { return q == 0 ? g0 : (q == 1 ? g1 : g2); }
};

inline Jet operator+(const Jet& a, const Jet& b) { return Jet(a.v+b.v, a.g0+b.g0, a.g1+b.g1, a.g2+b.g2); }
inline Jet operator-(const Jet& a, const Jet& b) { return Jet(a.v-b.v, a.g0-b.g0, a.g1-b.g1, a.g2-b.g2); }
inline Jet operator-(const Jet& a) { return Jet(-a.v, -a.g0, -a.g1, -a.g2); }
inline Jet operator*(const Jet& a, const Jet& b) {
    return Jet(a.v*b.v, a.g0*b.v + a.v*b.g0, a.g1*b.v + a.v*b.g1, a.g2*b.v + a.v*b.g2);
}
inline Jet operator*(const iv& s, const Jet& a) { return Jet(s*a.v, s*a.g0, s*a.g1, s*a.g2); }
inline Jet operator*(double s, const Jet& a) { return Jet(s*a.v, s*a.g0, s*a.g1, s*a.g2); }
inline Jet operator/(const Jet& a, const Jet& b) {
    iv inv = inv_iv(b.v), inv2 = sq_iv(inv);
    return Jet(a.v*inv, (a.g0*b.v - a.v*b.g0)*inv2, (a.g1*b.v - a.v*b.g1)*inv2, (a.g2*b.v - a.v*b.g2)*inv2);
}
inline Jet operator/(const Jet& a, double s) { return (1.0/iv(s)) * a; }
inline Jet cos_jet(const Jet& a) { iv c = cos_iv(a.v), ms = -sin_iv(a.v); return Jet(c, ms*a.g0, ms*a.g1, ms*a.g2); }
inline Jet sin_jet(const Jet& a) { iv s = sin_iv(a.v), c = cos_iv(a.v); return Jet(s, c*a.g0, c*a.g1, c*a.g2); }
inline Jet acos_jet(const Jet& a) {
    iv v = acos_iv(a.v);
    iv d = -inv_iv(sqrt_nonneg(iv(1.0) - sq_iv(a.v)));
    return Jet(v, d*a.g0, d*a.g1, d*a.g2);
}

struct Ser5 {
    iv c[5];
    Ser5() {}
    Ser5(const iv& c0, const iv& c1 = iv(0.0), const iv& c2 = iv(0.0), const iv& c3 = iv(0.0), const iv& c4 = iv(0.0)) {
        c[0]=c0; c[1]=c1; c[2]=c2; c[3]=c3; c[4]=c4;
    }
};

inline Ser5 operator+(const Ser5& a, const Ser5& b) {
    return Ser5(a.c[0]+b.c[0], a.c[1]+b.c[1], a.c[2]+b.c[2], a.c[3]+b.c[3], a.c[4]+b.c[4]);
}
inline Ser5 operator-(const Ser5& a, const Ser5& b) {
    return Ser5(a.c[0]-b.c[0], a.c[1]-b.c[1], a.c[2]-b.c[2], a.c[3]-b.c[3], a.c[4]-b.c[4]);
}
inline Ser5 operator-(const Ser5& a) { return Ser5(-a.c[0], -a.c[1], -a.c[2], -a.c[3], -a.c[4]); }
inline Ser5 operator*(const iv& s, const Ser5& a) {
    return Ser5(s*a.c[0], s*a.c[1], s*a.c[2], s*a.c[3], s*a.c[4]);
}
inline Ser5 operator*(double s, const Ser5& a) {
    return Ser5(s*a.c[0], s*a.c[1], s*a.c[2], s*a.c[3], s*a.c[4]);
}
inline Ser5 operator*(const Ser5& a, const Ser5& b) {
    Ser5 r;
    r.c[0] = a.c[0]*b.c[0];
    r.c[1] = a.c[0]*b.c[1] + a.c[1]*b.c[0];
    r.c[2] = a.c[0]*b.c[2] + a.c[1]*b.c[1] + a.c[2]*b.c[0];
    r.c[3] = a.c[0]*b.c[3] + a.c[1]*b.c[2] + a.c[2]*b.c[1] + a.c[3]*b.c[0];
    r.c[4] = a.c[0]*b.c[4] + a.c[1]*b.c[3] + a.c[2]*b.c[2] + a.c[3]*b.c[1] + a.c[4]*b.c[0];
    return r;
}
inline Ser5 operator/(const Ser5& a, const Ser5& b) {
    Ser5 r;
    iv inv0 = inv_iv(b.c[0]);
    r.c[0] = a.c[0] * inv0;
    r.c[1] = (a.c[1] - r.c[0]*b.c[1]) * inv0;
    r.c[2] = (a.c[2] - r.c[0]*b.c[2] - r.c[1]*b.c[1]) * inv0;
    r.c[3] = (a.c[3] - r.c[0]*b.c[3] - r.c[1]*b.c[2] - r.c[2]*b.c[1]) * inv0;
    r.c[4] = (a.c[4] - r.c[0]*b.c[4] - r.c[1]*b.c[3] - r.c[2]*b.c[2] - r.c[3]*b.c[1]) * inv0;
    return r;
}
inline Ser5 cbrt_ser5(const Ser5& a) {
    Ser5 f;
    f.c[0] = cbrt_nonneg(a.c[0]);
    iv inv0 = inv_iv(a.c[0]);
    // 3*k*c0*f[k] = sum_{m=1..k} (4*m - 3*k)*c[m]*f[k-m]
    f.c[1] = (a.c[1]*f.c[0]) * (inv0 / 3.0);
    f.c[2] = (2.0*a.c[2]*f.c[0] - 2.0*a.c[1]*f.c[1]) * (inv0 / 6.0);
    f.c[3] = (3.0*a.c[3]*f.c[0] - a.c[2]*f.c[1] - 5.0*a.c[1]*f.c[2]) * (inv0 / 9.0);
    f.c[4] = (4.0*a.c[4]*f.c[0] - 4.0*a.c[2]*f.c[2] - 8.0*a.c[1]*f.c[3]) * (inv0 / 12.0);
    return f;
}
inline Ser5 integral_ser5(const Ser5& a, const iv& c0) {
    return Ser5(c0, a.c[0], a.c[1]/2.0, a.c[2]/3.0, a.c[3]/4.0);
}
// Exact sin/cos of linear series a + b*u in pure FE_UPWARD interval arithmetic
inline void sincos_lin_ser5(const iv& a, double b, Ser5& s_out, Ser5& c_out) {
    iv sa, ca; sincos_iv(a, sa, ca);
    iv B(b);
    iv B2 = sq_iv(B), B3 = B2 * B, B4 = sq_iv(B2);
    iv c2 = (-B2) / 2.0;
    iv c3 = B3 / 6.0;
    iv c4 = B4 / 24.0;
    s_out = Ser5(sa, B * ca, c2 * sa, (-c3) * ca, c4 * sa);
    c_out = Ser5(ca, (-B) * sa, c2 * ca, c3 * sa, c4 * ca);
}

// ============================================================================
// 3. Problem Geometry, Smooth Bump psi, Grids, and Prevertices
// ============================================================================
static const double S_B1 = 9.0 / 32.0, S_B2 = 5.0 / 16.0, S_B3 = 11.0 / 16.0, S_B4 = 23.0 / 32.0;
static const double RAMP_INV = 32.0;
static const iv S3_2_IV = iv::from_bounds(0x1.bb67ae8584caap-1, 0x1.bb67ae8584cabp-1);

inline void get_normals_tangents(iv nx[6], iv ny[6], iv tx[6], iv ty[6]) {
    nx[0]=iv(1.0);  nx[1]=iv(0.5);  nx[2]=iv(-0.5); nx[3]=iv(-1.0); nx[4]=iv(-0.5); nx[5]=iv(0.5);
    ny[0]=iv(0.0);  ny[1]=S3_2_IV;  ny[2]=S3_2_IV;  ny[3]=iv(0.0);  ny[4]=-S3_2_IV; ny[5]=-S3_2_IV;
    for (int j = 0; j < 6; ++j) { tx[j] = -ny[j]; ty[j] = nx[j]; }
}

inline void psi_val_slope_iv(double s0, double s1, const iv& sm_iv, iv& pm_iv, double& ps) {
    if (s1 <= S_B1 || s0 >= S_B4) { pm_iv = iv(0.0); ps = 0.0; return; }
    if (s0 >= S_B2 && s1 <= S_B3) { pm_iv = iv(1.0); ps = 0.0; return; }
    if (s0 >= S_B1 && s1 <= S_B2) { pm_iv = (sm_iv - iv(S_B1)) * RAMP_INV; ps = RAMP_INV; return; }
    if (s0 >= S_B3 && s1 <= S_B4) { pm_iv = (iv(S_B4) - sm_iv) * RAMP_INV; ps = -RAMP_INV; return; }
    fprintf(stderr, "FATAL: psi cell [%.17g, %.17g] straddles ramp breakpoint!\n", s0, s1);
    std::abort();
}

static std::vector<double> refine_grid_with_coarse(const std::vector<double>& base_grid,
                                                   const double* grid_k, int nk) {
    std::vector<double> brks = {0.0, S_B1, S_B2, S_B3, S_B4, 1.0};
    for (int a = 0; a <= nk; ++a) brks.push_back(grid_k[a]);
    std::sort(brks.begin(), brks.end());
    brks.erase(std::unique(brks.begin(), brks.end()), brks.end());

    std::vector<double> pts = brks;
    for (double p : base_grid) {
        bool near_brk = false;
        for (double b : brks) {
            if (std::abs(p - b) < 1e-10) { near_brk = true; break; }
        }
        if (!near_brk) pts.push_back(p);
    }
    std::sort(pts.begin(), pts.end());
    std::vector<double> out = {pts[0]};
    for (size_t i = 1; i < pts.size(); ++i) {
        if (pts[i] > out.back()) out.push_back(pts[i]);
    }
    // Verify exact refinement invariant: every fine cell lies strictly inside one coarse cell
    for (size_t r = 0; r + 1 < out.size(); ++r) {
        double s0 = out[r], s1 = out[r + 1];
        int idx = 0;
        while (idx + 1 < nk && s0 >= grid_k[idx + 1]) ++idx;
        if (!(s0 >= grid_k[idx] && s1 <= grid_k[idx + 1])) {
            fprintf(stderr, "FATAL: refine_grid_with_coarse invariant failed on [%.17g, %.17g]\n", s0, s1);
            std::abort();
        }
    }
    return out;
}

static std::vector<double> make_grid(double ratio, double eps0, double max_h) {
    std::vector<double> pts = {0.0, eps0};
    double x = eps0;
    while (x < 0.25) {
        x = std::min(0.25, x + std::min(x * (ratio - 1.0), max_h));
        pts.push_back(x);
    }
    std::vector<double> full = pts;
    for (int i = (int)pts.size() - 2; i >= 0; --i) full.push_back(1.0 - pts[i]);
    double brks[4] = {S_B1, S_B2, S_B3, S_B4};
    for (double b : brks) full.push_back(b);
    std::sort(full.begin(), full.end());
    std::vector<double> uniq = {full[0]};
    for (size_t i = 1; i < full.size(); ++i) {
        if (full[i] - uniq.back() > 1e-11) uniq.push_back(full[i]);
    }
    std::vector<double> fin = {uniq[0]};
    for (size_t i = 0; i + 1 < uniq.size(); ++i) {
        double a = uniq[i], b = uniq[i+1];
        if (a >= 0.24 && b <= 0.76 && (b - a) > max_h) {
            int n = (int)std::ceil((b - a) / max_h);
            for (int k = 1; k <= n; ++k) fin.push_back(a + (b - a) * k / n);
        } else {
            fin.push_back(b);
        }
    }
    for (double& p : fin) {
        for (double b : brks) if (std::abs(p - b) < 1e-10) p = b;
        if (std::abs(p) < 1e-12) p = 0.0;
        if (std::abs(p - 1.0) < 1e-12) p = 1.0;
    }
    return fin;
}

static std::vector<double> GRID_PT_LO, GRID_PT_HI, GRID_GR, GRID_GR_LO, GRID_GR_VLO, GRID_T_VAL;
static const double GRID_K2D_HI[16] = {
    0.0, 1.0/128, 1.0/32, 3.0/32, 6.0/32, S_B1, S_B2, 7.0/16, 9.0/16,
    S_B3, S_B4, 26.0/32, 29.0/32, 31.0/32, 127.0/128, 1.0
};
static const double GRID_K2D_LO[10] = {
    0.0, 1.0/32, 4.0/32, S_B1, S_B2, S_B3, S_B4, 28.0/32, 31.0/32, 1.0
};
static const double GRID_K2D_VLO[7] = {
    0.0, 1.0/16, S_B1, 0.5, S_B4, 15.0/16, 1.0
};
static const double GRID_K2D_VVLO[5] = {
    0.0, S_B1, 0.5, S_B4, 1.0
};
static const int NK2D = 15;

// Prevertices: return 0=OK, 1=DOM_PRUNE, 2=SPLIT
inline int jet_prevertices_checked(const iv& d0, const iv& d2, const iv& d4,
                                   Jet th[6], Jet t_ext[7], Jet alps[6]) {
    iv L0 = cos_iv(d0), L1 = cos_iv(d2), L2 = cos_iv(d4);
    iv arg2 = -(sq_iv(L0) + sq_iv(L1) - sq_iv(L2)) / (2.0 * L0 * L1);
    iv arg4 = -(sq_iv(L0) + sq_iv(L2) - sq_iv(L1)) / (2.0 * L0 * L2);
    if ((arg2.is_finite() && (arg2.lo() >= 1.0 || arg2.hi <= -1.0)) ||
        (arg4.is_finite() && (arg4.lo() >= 1.0 || arg4.hi <= -1.0))) return 1;
    if (!arg2.is_finite() || !arg4.is_finite() ||
        arg2.lo() <= -1.0 || arg2.hi >= 1.0 || arg4.lo() <= -1.0 || arg4.hi >= 1.0) return 2;

    Jet j0(d0, iv(1.0), iv(0.0), iv(0.0));
    Jet j2(d2, iv(0.0), iv(1.0), iv(0.0));
    Jet j4(d4, iv(0.0), iv(0.0), iv(1.0));
    Jet c0 = cos_jet(j0), c1 = cos_jet(j2), c2 = cos_jet(j4);
    Jet m2 = acos_jet(-(c0*c0 + c1*c1 - c2*c2) / (2.0 * c0 * c1));
    Jet m4 = Jet(TWO_PI_IV) - acos_jet(-(c0*c0 + c2*c2 - c1*c1) / (2.0 * c0 * c2));

    // Centered-form tighten m2.v, m4.v
    double m0_c = d0.mid(), m2_c = d2.mid(), m4_c = d4.mid();
    double r0 = d0.rad_around(m0_c), r2 = d2.rad_around(m2_c), r4 = d4.rad_around(m4_c);
    if (r0 > 0.0 || r2 > 0.0 || r4 > 0.0) {
        iv dm0(m0_c), dm2(m2_c), dm4(m4_c);
        iv cl0 = cos_iv(dm0), cl1 = cos_iv(dm2), cl2 = cos_iv(dm4);
        iv m2m = acos_iv(-(sq_iv(cl0)+sq_iv(cl1)-sq_iv(cl2)) / (2.0*cl0*cl1));
        iv m4m = TWO_PI_IV - acos_iv(-(sq_iv(cl0)+sq_iv(cl2)-sq_iv(cl1)) / (2.0*cl0*cl2));
        double rad2 = m2.g0.abs_hi()*r0 + m2.g1.abs_hi()*r2 + m2.g2.abs_hi()*r4;
        double rad4 = m4.g0.abs_hi()*r0 + m4.g1.abs_hi()*r2 + m4.g2.abs_hi()*r4;
        m2.v = intersect(m2.v, m2m + iv::raw(rad2, rad2));
        m4.v = intersect(m4.v, m4m + iv::raw(rad4, rad4));
    }

    th[0] = -j0; th[1] = j0; th[2] = m2 - j2; th[3] = m2 + j2; th[4] = m4 - j4; th[5] = m4 + j4;
    for (int i = 0; i < 6; ++i) t_ext[i] = th[i];
    t_ext[6] = Jet(TWO_PI_IV) - j0;

    // Exact algebraic arc widths (ZERO m2 - m2 or m4 - m4 cancellation!)
    alps[0] = 2.0 * j0;
    alps[1] = m2 - j2 - j0;
    alps[2] = 2.0 * j2;
    alps[3] = m4 - j4 - m2 - j2;
    alps[4] = 2.0 * j4;
    alps[5] = Jet(TWO_PI_IV) - j0 - m4 - j4;

    for (int j = 0; j < 6; ++j) {
        if (alps[j].v.is_finite() && alps[j].v.hi <= 0.0) return 1;
    }
    // Analytic lemma: T >= 3/4 implies every broad arc has width > pi/4!
    for (int k : {1, 3, 5}) {
        if (alps[k].v.is_finite() && alps[k].v.hi <= PI_QTR_IV.lo()) return 1;
    }
    for (int j = 0; j < 6; ++j) {
        if (!alps[j].v.is_finite() || alps[j].v.lo() <= 0.0) return 2;
    }
    return 0;
}

inline void w_vtilde_ser5(int j, const iv& s_val, const Jet th[6], const Jet t_ext[7], const Jet alps[6],
                          Ser5& w_out, Ser5 vt_out[3]) {
    const Jet& aj = alps[j];
    iv inv_a = inv_iv(aj.v);
    Ser5 u_ser[3];
    for (int q = 0; q < 3; ++q) u_ser[q] = Ser5(t_ext[j].g(q) + aj.g(q)*s_val, aj.g(q)*inv_a);

    iv a1 = 0.5 * aj.v * s_val;
    iv a2 = 0.5 * aj.v * (iv(1.0) - s_val);
    Ser5 sv1, cv1, sv2, cv2;
    sincos_lin_ser5(a1, 0.5, sv1, cv1);
    sincos_lin_ser5(a2, -0.5, sv2, cv2);
    Ser5 hd1(a1, iv(0.5)), hd2(a2, iv(-0.5));
    w_out = cbrt_ser5(2.0 * sv1) * cbrt_ser5(2.0 * sv2);
    Ser5 xc_t = ((hd1 * cv1 / sv1 - Ser5(iv(1.0))) + (hd2 * cv2 / sv2 - Ser5(iv(1.0)))) * (iv(1.0) / 3.0);
    Ser5 dl[3];
    for (int q = 0; q < 3; ++q) dl[q] = (aj.g(q) * inv_a) * xc_t;

    for (int k = 0; k < 6; ++k) {
        if (k == j || k == (j + 1) % 6) continue;
        int fwd = (k - j + 6) % 6;
        Ser5 svk, cvk, cot_k;
        if (fwd == 2 || fwd == 3) {
            iv gap(0.0);
            for (int t = 0; t < fwd - 1; ++t) gap = gap + alps[(j + 1 + t) % 6].v;
            iv ak_0 = 0.5 * (gap + aj.v * (iv(1.0) - s_val));
            sincos_lin_ser5(ak_0, -0.5, svk, cvk);
            w_out = w_out * cbrt_ser5(2.0 * svk);
            cot_k = -(cvk / svk) * (iv(1.0) / 6.0);
        } else {
            int bwd = (j - k + 6) % 6;
            iv gap(0.0);
            for (int t = 0; t < bwd; ++t) gap = gap + alps[(k + t) % 6].v;
            iv ak_0 = 0.5 * (gap + aj.v * s_val);
            sincos_lin_ser5(ak_0, 0.5, svk, cvk);
            w_out = w_out * cbrt_ser5(2.0 * svk);
            cot_k = (cvk / svk) * (iv(1.0) / 6.0);
        }
        for (int q = 0; q < 3; ++q) dl[q] = dl[q] + cot_k * (u_ser[q] - Ser5(th[k].g(q)));
    }
    for (int q = 0; q < 3; ++q) vt_out[q] = w_out * dl[q];
}

inline Ser5 w_only_ser5(int j, const iv& s_val, const iv alps_v[6]) {
    const iv& aj = alps_v[j];
    Ser5 sv1, cv1, sv2, cv2;
    sincos_lin_ser5(0.5 * aj * s_val, 0.5, sv1, cv1);
    sincos_lin_ser5(0.5 * aj * (iv(1.0) - s_val), -0.5, sv2, cv2);
    Ser5 w_out = cbrt_ser5(2.0 * sv1) * cbrt_ser5(2.0 * sv2);
    for (int k = 0; k < 6; ++k) {
        if (k == j || k == (j + 1) % 6) continue;
        int fwd = (k - j + 6) % 6;
        Ser5 svk, cvk;
        if (fwd == 2 || fwd == 3) {
            iv gap(0.0);
            for (int t = 0; t < fwd - 1; ++t) gap = gap + alps_v[(j + 1 + t) % 6];
            sincos_lin_ser5(0.5 * (gap + aj * (iv(1.0) - s_val)), -0.5, svk, cvk);
        } else {
            int bwd = (j - k + 6) % 6;
            iv gap(0.0);
            for (int t = 0; t < bwd; ++t) gap = gap + alps_v[(k + t) % 6];
            sincos_lin_ser5(0.5 * (gap + aj * s_val), 0.5, svk, cvk);
        }
        w_out = w_out * cbrt_ser5(2.0 * svk);
    }
    return w_out;
}

// Cubic Filon kernels I0..I3 for exact point hp (or box h) using precomputed sin(m*h), cos(m*h)
inline void filon_kernels_sc(int m, const iv& h, const iv& h2, const iv& h3, const iv& h4,
                             double h_up, const iv& sx, const iv& cx,
                             iv& I0, iv& I1, iv& I2, iv& I3) {
    iv x = (double)m * h;
    double ax = m * h_up;
    if (ax < 0.4) {
        iv x2 = sq_iv(x), x4 = sq_iv(x2), x6 = x4 * x2;
        double ax2 = ax*ax, ax4 = ax2*ax2, ax7 = ax4*ax2*ax, ax8 = ax4*ax4;
        I0 = 2.0*h*(iv(1.0) - x2*INV_FILON[0] + x4*INV_FILON[1] - x6*INV_FILON[2] + iv::raw(ax8/362880.0, ax8/362880.0));
        I1 = 2.0*h2*(x*INV_FILON[3] - (x*x2)*INV_FILON[4] + (x*x4)*INV_FILON[5] + iv::raw(ax7/45360.0, ax7/45360.0));
        I2 = 2.0*h3*(INV_FILON[3] - x2*INV_FILON[6] + x4*INV_FILON[7] - x6*INV_FILON[8] + iv::raw(ax8/443520.0, ax8/443520.0));
        I3 = 2.0*h4*(x*INV_FILON[9] - (x*x2)*INV_FILON[10] + (x*x4)*INV_FILON[11] + iv::raw(ax7/55440.0, ax7/55440.0));
    } else {
        iv x2 = sq_iv(x);
        iv im = inv_iv(iv((double)m)), im2 = sq_iv(im), im3 = im2*im, im4 = sq_iv(im2);
        I0 = 2.0 * sx * im;
        I1 = 2.0 * (sx - x * cx) * im2;
        I2 = 2.0 * ((x2 - iv(2.0))*sx + 2.0*x*cx) * im3;
        I3 = 2.0 * ((3.0*x2 - iv(6.0))*sx + (6.0*x - x2*x)*cx) * im4;
    }
}

// ============================================================================
// 4. Fast Value-Only Point Evaluator (M <= 80) + Fast T-Only Prune
// ============================================================================
struct PtResult {
    iv ell[6];
    iv T;
    iv U_diff_0;
    iv L0[6]; // used at 1,3,5
    iv Phi[6];
    iv Gb[6]; // Gamma_min^broad(V_m)
    iv Lx[6], Ly[6], W_fac[6], Vx[6], Vy[6], U_diff_x, U_diff_y, D_inv;
    bool ok;
};

static const int MAX_M = 96;

int fast_T_val_prune(const iv& d0, const iv& d2, const iv& d4, const iv& T_hi) {
    Jet th[6], t_ext[7], alps[6];
    int st = jet_prevertices_checked(d0, d2, d4, th, t_ext, alps);
    if (st != 0) return st; // 1=DOM_PRUNE, 2=SPLIT
    iv alps_v[6];
    for (int j = 0; j < 6; ++j) alps_v[j] = alps[j].v;

    int K = (int)GRID_T_VAL.size() - 1;
    iv ell[6];
    for (int j = 0; j < 6; ++j) {
        const iv& aj = alps_v[j];
        iv tot(0.0);
        for (int r = 0; r < K; ++r) {
            double s0 = GRID_T_VAL[r], s1 = GRID_T_VAL[r+1];
            iv sm_iv = 0.5*(iv(s0)+iv(s1)), dsh_iv = 0.5*(iv(s1)-iv(s0));
            iv sb = iv::from_bounds(s0, s1);
            iv h = aj * dsh_iv, two_h = 2.0 * h;
            if (r == 0 || r == K - 1) {
                iv s13 = cbrt_nonneg(sb);
                iv oms13 = cbrt_nonneg(iv(1.0) - sb);
                iv sc1 = sinc_pos(0.5*aj*sb), sc2 = sinc_pos(0.5*aj*(iv(1.0)-sb));
                iv po(1.0);
                for (int k = 0; k < 6; ++k) {
                    if (k == j || k == (j+1)%6) continue;
                    int fwd = (k - j + 6) % 6;
                    iv dv;
                    if (fwd == 2 || fwd == 3) {
                        iv gap(0.0); for (int t=0; t<fwd-1; ++t) gap = gap + alps_v[(j+1+t)%6];
                        dv = gap + aj*(iv(1.0)-sb);
                    } else {
                        int bwd = (j - k + 6) % 6;
                        iv gap(0.0); for (int t=0; t<bwd; ++t) gap = gap + alps_v[(k+t)%6];
                        dv = gap + aj*sb;
                    }
                    po = po * cbrt_nonneg(2.0 * abs_iv(sin_iv(0.5 * dv)));
                }
                tot = tot + (cbrt_nonneg(sq_iv(aj))*s13*oms13*cbrt_nonneg(sc1*sc2)*po)*two_h;
            } else {
                Ser5 wm = w_only_ser5(j, sm_iv, alps_v);
                Ser5 wb = w_only_ser5(j, sb, alps_v);
                if (!wb.c[4].is_finite()) return 2;
                double hup = h.hi;
                double e4 = (TWO_FIFTHS_UP * hup*hup*hup*hup*hup) * wb.c[4].abs_hi();
                iv h3 = h*h*h;
                tot = tot + two_h*wm.c[0] + (2.0/iv(3.0))*h3*wm.c[2] + iv::raw(e4, e4);
            }
        }
        ell[j] = tot;
    }
    iv T_b = (ell[1]+ell[3]+ell[5]-ell[0]-ell[2]-ell[4]) / (ell[0]+ell[1]+ell[2]+ell[3]+ell[4]+ell[5]);
    if (T_b.is_finite() && T_b.hi < T_hi.lo()) return 3; // 0th-order T_PRUNE!
    if (T_b.is_finite() && T_b.lo() >= T_hi.lo()) return 0; // strictly >= T_hi, skip midpoint & grad!

    // Centered-form M=0 T_PRUNE (~1.5ms): prune boxes where T_pt + |grad T|_1 * r < T_hi!
    double m0 = d0.mid(), m2 = d2.mid(), m4 = d4.mid();
    double r0 = d0.rad_around(m0), r2 = d2.rad_around(m2), r4 = d4.rad_around(m4);
    if (r0 == 0.0 && r2 == 0.0 && r4 == 0.0) return 0;
    Jet th_p[6], te_p[7], al_p[6];
    if (jet_prevertices_checked(iv(m0), iv(m2), iv(m4), th_p, te_p, al_p) != 0) return 0;
    iv al_pv[6]; for (int j=0; j<6; ++j) al_pv[j] = al_p[j].v;
    iv ell_pt[6];
    for (int j = 0; j < 6; ++j) {
        const iv& aj = al_pv[j]; iv tot(0.0);
        for (int r = 0; r < K; ++r) {
            double s0=GRID_T_VAL[r], s1=GRID_T_VAL[r+1];
            iv sm_iv = 0.5*(iv(s0)+iv(s1)), dsh_iv = 0.5*(iv(s1)-iv(s0));
            iv sb = iv::from_bounds(s0, s1), h = aj*dsh_iv, two_h = 2.0*h;
            if (r == 0 || r == K - 1) {
                iv s13 = cbrt_nonneg(sb);
                iv oms13 = cbrt_nonneg(iv(1.0) - sb);
                iv sc1 = sinc_pos(0.5*aj*sb), sc2 = sinc_pos(0.5*aj*(iv(1.0)-sb));
                iv po(1.0);
                for (int k=0; k<6; ++k) {
                    if (k==j || k==(j+1)%6) continue;
                    int fwd = (k-j+6)%6; iv dv;
                    if (fwd==2||fwd==3) { iv g(0.0); for (int t=0;t<fwd-1;++t) g=g+al_pv[(j+1+t)%6]; dv=g+aj*(iv(1.0)-sb); }
                    else { int bwd=(j-k+6)%6; iv g(0.0); for (int t=0;t<bwd;++t) g=g+al_pv[(k+t)%6]; dv=g+aj*sb; }
                    po = po * cbrt_nonneg(2.0*abs_iv(sin_iv(0.5*dv)));
                }
                tot = tot + (cbrt_nonneg(sq_iv(aj))*s13*oms13*cbrt_nonneg(sc1*sc2)*po)*two_h;
            } else {
                Ser5 wm = w_only_ser5(j, sm_iv, al_pv), wb = w_only_ser5(j, sb, al_pv);
                if (!wb.c[4].is_finite()) return 0;
                double hup = h.hi, e4 = (TWO_FIFTHS_UP*hup*hup*hup*hup*hup)*wb.c[4].abs_hi();
                tot = tot + two_h*wm.c[0] + (2.0/iv(3.0))*(h*h*h)*wm.c[2] + iv::raw(e4, e4);
            }
        }
        ell_pt[j] = tot;
    }
    iv T_pt = (ell_pt[1]+ell_pt[3]+ell_pt[5]-ell_pt[0]-ell_pt[2]-ell_pt[4]) /
              (ell_pt[0]+ell_pt[1]+ell_pt[2]+ell_pt[3]+ell_pt[4]+ell_pt[5]);
    if (!T_pt.is_finite() || T_pt.hi >= T_hi.lo()) return 0; // midpoint is >= T_hi, cannot T-prune!

    // Compute M=0 box gradient of ell_j and T_j!
    Jet ell_j[6];
    for (int j = 0; j < 6; ++j) {
        const Jet& aj = alps[j];
        iv cjq[3]; for (int q=0; q<3; ++q) cjq[q] = (iv(5.0)/3.0)*(aj.g(q)/aj.v);
        iv vt_tot[3];
        for (int r = 0; r < K; ++r) {
            double s0=GRID_T_VAL[r], s1=GRID_T_VAL[r+1];
            iv sm_iv = 0.5*(iv(s0)+iv(s1)), dsh_iv = 0.5*(iv(s1)-iv(s0));
            iv sb = iv::from_bounds(s0, s1), h = aj.v*dsh_iv, two_h = 2.0*h;
            if (r == 0 || r == K - 1) {
                iv s13 = cbrt_nonneg(sb);
                iv oms13 = cbrt_nonneg(iv(1.0) - sb);
                iv sc1 = sinc_pos(0.5*aj.v*sb), sc2 = sinc_pos(0.5*aj.v*(iv(1.0)-sb));
                iv xc_t = ((xcotx_pos(0.5*aj.v*sb)-iv(1.0)) + (xcotx_pos(0.5*aj.v*(iv(1.0)-sb))-iv(1.0)))/3.0;
                iv u[3], dl[3]; for (int q=0;q<3;++q) { u[q]=t_ext[j].g(q)+aj.g(q)*sb; dl[q]=(aj.g(q)/aj.v)*xc_t; }
                iv po(1.0);
                for (int k=0; k<6; ++k) {
                    if (k==j || k==(j+1)%6) continue;
                    int fwd = (k-j+6)%6; iv dv;
                    if (fwd==2||fwd==3) { iv g(0.0); for (int t=0;t<fwd-1;++t) g=g+alps[(j+1+t)%6].v; dv=-(g+aj.v*(iv(1.0)-sb)); }
                    else { int bwd=(j-k+6)%6; iv g(0.0); for (int t=0;t<bwd;++t) g=g+alps[(k+t)%6].v; dv=g+aj.v*sb; }
                    iv uk=0.5*dv, sv=sin_iv(uk), cv=cos_iv(uk);
                    po = po * cbrt_nonneg(2.0*abs_iv(sv));
                    iv ck = (cv/sv)/6.0;
                    for (int q=0;q<3;++q) dl[q] = dl[q] + ck*(u[q]-th[k].g(q));
                }
                iv wb = cbrt_nonneg(sq_iv(aj.v))*s13*oms13*cbrt_nonneg(sc1*sc2)*po;
                for (int q=0;q<3;++q) vt_tot[q] = vt_tot[q] + (wb*dl[q])*two_h;
            } else {
                Ser5 wm, vtm[3], wb, vtb[3];
                w_vtilde_ser5(j, sm_iv, th, t_ext, alps, wm, vtm);
                w_vtilde_ser5(j, sb, th, t_ext, alps, wb, vtb);
                double hup = h.hi, c4 = TWO_FIFTHS_UP*hup*hup*hup*hup*hup;
                iv h3_23 = (2.0/iv(3.0))*(h*h*h);
                for (int q=0;q<3;++q) {
                    if (!vtb[q].c[4].is_finite()) return 0;
                    double eq = c4*vtb[q].c[4].abs_hi();
                    vt_tot[q] = vt_tot[q] + two_h*vtm[q].c[0] + h3_23*vtm[q].c[2] + iv::raw(eq, eq);
                }
            }
        }
        iv g0 = cjq[0]*ell[j] + vt_tot[0], g1 = cjq[1]*ell[j] + vt_tot[1], g2 = cjq[2]*ell[j] + vt_tot[2];
        double re = g0.abs_hi()*r0 + g1.abs_hi()*r2 + g2.abs_hi()*r4;
        iv ev = intersect(ell[j], ell_pt[j] + iv::raw(re, re));
        ell_j[j] = Jet(ev, g0, g1, g2);
    }
    Jet T_j = (ell_j[1]+ell_j[3]+ell_j[5]-ell_j[0]-ell_j[2]-ell_j[4]) /
              (ell_j[0]+ell_j[1]+ell_j[2]+ell_j[3]+ell_j[4]+ell_j[5]);
    double T_ub = (T_pt + iv(T_j.g0.abs_hi()*r0 + T_j.g1.abs_hi()*r2 + T_j.g2.abs_hi()*r4)).hi;
    if (std::isfinite(T_ub) && T_ub < T_hi.lo()) return 3; // CENTERED-FORM T_PRUNE!!
    return 0; // NEED_PHI
}

PtResult eval_point_iv(double d0_d, double d2_d, double d4_d,
                       const iv alphas_w[3], const iv& lam, const iv& T_hi,
                       int M, const std::vector<double>& grid) {
    PtResult out; out.ok = false;
    Jet th_j[6], t_ext_j[7], alps_j[6];
    if (jet_prevertices_checked(iv(d0_d), iv(d2_d), iv(d4_d), th_j, t_ext_j, alps_j) != 0) return out;
    iv th[6], t_ext[7], alps[6];
    for (int i = 0; i < 6; ++i) { th[i] = th_j[i].v; t_ext[i] = t_ext_j[i].v; alps[i] = alps_j[i].v; }
    t_ext[6] = t_ext_j[6].v;

    iv nx[6], ny[6], tx[6], ty[6];
    get_normals_tangents(nx, ny, tx, ty);
    iv rot = (2.0 * PI_IV / 3.0) - (th[0]+th[1]+th[2]+th[3]+th[4]+th[5]) / 6.0;
    iv c_rot = cos_iv(rot), s_rot = sin_iv(rot);

    iv W_re[6][MAX_M+1], W_im[6][MAX_M+1], L2_w[6];
    iv C_re[6][MAX_M+1], C_im[6][MAX_M+1], L2_c[6], I_pw2[6], I_psi_s[6];
    int K = (int)grid.size() - 1;

    for (int j = 0; j < 6; ++j) {
        const iv& aj = alps[j];
        bool is_b = (j & 1) == 1;
        double err_w = 0.0, err_c = 0.0;
        iv s_arc(0.0);
        for (int r = 0; r < K; ++r) {
            double s0 = grid[r], s1 = grid[r+1];
            iv sm_iv = 0.5*(iv(s0)+iv(s1)), dsh_iv = 0.5*(iv(s1)-iv(s0));
            iv sb = iv::from_bounds(s0, s1);
            iv h = aj * dsh_iv, tm = t_ext[j] + aj * sm_iv, two_h = 2.0 * h;
            iv h2 = sq_iv(h), h3 = h2*h, h4 = sq_iv(h2);
            double hup = h.hi, c4_fac = TWO_FIFTHS_UP * hup*hup*hup*hup*hup;
            if (r == 0 || r == K - 1) {
                iv s13 = cbrt_nonneg(sb);
                iv oms13 = cbrt_nonneg(iv(1.0) - sb);
                iv sc1 = sinc_pos(0.5*aj*sb), sc2 = sinc_pos(0.5*aj*(iv(1.0)-sb));
                iv po(1.0);
                for (int k = 0; k < 6; ++k) {
                    if (k == j || k == (j+1)%6) continue;
                    int fwd = (k - j + 6) % 6;
                    iv dv;
                    if (fwd == 2 || fwd == 3) {
                        iv gap(0.0); for (int t=0; t<fwd-1; ++t) gap = gap + alps[(j+1+t)%6];
                        dv = gap + aj*(iv(1.0)-sb);
                    } else {
                        int bwd = (j - k + 6) % 6;
                        iv gap(0.0); for (int t=0; t<bwd; ++t) gap = gap + alps[(k+t)%6];
                        dv = gap + aj*sb;
                    }
                    po = po * cbrt_nonneg(2.0 * abs_iv(sin_iv(0.5*dv)));
                }
                iv wb = cbrt_nonneg(sq_iv(aj))*s13*oms13*cbrt_nonneg(sc1*sc2)*po;
                iv cw = wb * two_h;
                W_re[j][0] = W_re[j][0] + cw;
                L2_w[j] = L2_w[j] + sq_iv(wb) * two_h;
                err_w += two_h.hi * wb.abs_hi();
                s_arc = s_arc + cw;
                continue;
            }
            Ser5 wm = w_only_ser5(j, sm_iv, alps), wb = w_only_ser5(j, sb, alps);
            if (!wb.c[4].is_finite()) return out;
            double ew_c = c4_fac * wb.c[4].abs_hi(); err_w += ew_c;
            iv two_h3_3 = (2.0 * h3) / 3.0;
            iv cell_w0 = two_h*wm.c[0] + two_h3_3*wm.c[2] + iv::raw(ew_c, ew_c);
            W_re[j][0] = W_re[j][0] + cell_w0;
            Ser5 w2m = wm*wm, w2b = wb*wb;
            double ew2 = c4_fac * w2b.c[4].abs_hi();
            L2_w[j] = L2_w[j] + two_h*w2m.c[0] + two_h3_3*w2m.c[2] + iv::raw(ew2, ew2);

            bool has_psi = false;
            Ser5 cwm, cwb;
            if (is_b) {
                iv pm_iv; double ps_d; psi_val_slope_iv(s0, s1, sm_iv, pm_iv, ps_d);
                has_psi = !(pm_iv.lo() == 0.0 && pm_iv.hi == 0.0 && ps_d == 0.0);
                if (has_psi) {
                    iv dp = iv(ps_d) / aj;
                    iv pm_box = intersect(pm_iv + iv::raw(std::abs(ps_d)*dsh_iv.hi, std::abs(ps_d)*dsh_iv.hi), iv::from_bounds(0.0, 1.0));
                    Ser5 pms(pm_iv, dp), pbs(pm_box, dp);
                    cwm = pms * wm; cwb = pbs * wb;
                    double ec_c = c4_fac * cwb.c[4].abs_hi(); err_c += ec_c;
                    C_re[j][0] = C_re[j][0] + two_h*cwm.c[0] + two_h3_3*cwm.c[2] + iv::raw(ec_c, ec_c);
                    Ser5 c2m = cwm*cwm, c2b = cwb*cwb;
                    double ec2 = c4_fac * c2b.c[4].abs_hi();
                    L2_c[j] = L2_c[j] + two_h*c2m.c[0] + two_h3_3*c2m.c[2] + iv::raw(ec2, ec2);
                    Ser5 pw2m = pms*w2m, pw2b = pbs*w2b;
                    double epw = c4_fac * pw2b.c[4].abs_hi();
                    I_pw2[j] = I_pw2[j] + two_h*pw2m.c[0] + two_h3_3*pw2m.c[2] + iv::raw(epw, epw);
                    iv smid = s_arc + (h*wm.c[0] - 0.5*h2*wm.c[1] + (h3/3.0)*wm.c[2] - 0.25*h4*wm.c[3] + iv::raw(ew_c, ew_c));
                    Ser5 pm_s = cwm * integral_ser5(wm, smid);
                    Ser5 pb_s = cwb * integral_ser5(wb, hull(s_arc, s_arc + cell_w0));
                    double eps_c = c4_fac * pb_s.c[4].abs_hi();
                    I_psi_s[j] = I_psi_s[j] + two_h*pm_s.c[0] + two_h3_3*pm_s.c[2] + iv::raw(eps_c, eps_c);
                }
            }
            s_arc = s_arc + cell_w0;

            iv c1, s1_a; sincos_iv(tm, s1_a, c1);
            iv sh1, ch1; sincos_iv(h, sh1, ch1);
            iv ca(1.0), sa(0.0), shm(0.0), chm(1.0);
            for (int m = 1; m <= M; ++m) {
                iv nca = ca*c1 - sa*s1_a, nsa = sa*c1 + ca*s1_a;
                ca = nca; sa = nsa;
                iv nch = chm*ch1 - shm*sh1, nsh = shm*ch1 + chm*sh1;
                chm = nch; shm = nsh;
                iv I0, I1, I2, I3;
                filon_kernels_sc(m, h, h2, h3, h4, hup, shm, chm, I0, I1, I2, I3);
                iv rw = wm.c[0]*I0 + wm.c[2]*I2, iw = wm.c[1]*I1 + wm.c[3]*I3;
                W_re[j][m] = W_re[j][m] + (rw*ca - iw*sa);
                W_im[j][m] = W_im[j][m] + (rw*sa + iw*ca);
                if (has_psi) {
                    iv rc = cwm.c[0]*I0 + cwm.c[2]*I2, ic = cwm.c[1]*I1 + cwm.c[3]*I3;
                    C_re[j][m] = C_re[j][m] + (rc*ca - ic*sa);
                    C_im[j][m] = C_im[j][m] + (rc*sa + ic*ca);
                }
            }
        }
        iv ew = iv::raw(err_w, err_w);
        for (int m = 1; m <= M; ++m) { W_re[j][m] = W_re[j][m] + ew; W_im[j][m] = W_im[j][m] + ew; }
        if (is_b) {
            iv ec = iv::raw(err_c, err_c);
            for (int m = 1; m <= M; ++m) { C_re[j][m] = C_re[j][m] + ec; C_im[j][m] = C_im[j][m] + ec; }
        }
    }

    for (int j = 0; j < 6; ++j) out.ell[j] = W_re[j][0];
    out.T = (out.ell[1]+out.ell[3]+out.ell[5]-out.ell[0]-out.ell[2]-out.ell[4]) /
            (out.ell[0]+out.ell[1]+out.ell[2]+out.ell[3]+out.ell[4]+out.ell[5]);
    static const double W_CEN[6] = {-5.0, -3.0, -1.0, 1.0, 3.0, 5.0};
    iv s3_12 = sqrt_nonneg(iv(3.0)) / 12.0;
    iv H[6];
    for (int j = 0; j < 6; ++j) {
        iv vx(0.0), vy(0.0);
        for (int r = 0; r < 6; ++r) {
            int k = (j + r) % 6;
            iv w = iv(W_CEN[r]) / 12.0;
            vx = vx + (w * tx[k]) * out.ell[k];
            vy = vy + (w * ty[k]) * out.ell[k];
        }
        out.Vx[j] = vx; out.Vy[j] = vy;
        H[j] = s3_12 * (2.0*out.ell[(j+1)%6] + out.ell[(j+2)%6] + out.ell[(j+4)%6] + 2.0*out.ell[(j+5)%6]);
    }

    auto parseval_E = [&](const iv& l2, const iv re_m[MAX_M+1], const iv im_m[MAX_M+1]) -> double {
        iv s = 0.5 * sq_iv(re_m[0]);
        for (int m = 1; m <= M; ++m) s = s + (sq_iv(re_m[m]) + sq_iv(im_m[m]));
        iv raw = PI_IV * l2 - s;
        if (!raw.is_finite()) return std::numeric_limits<double>::infinity();
        return std::max(0.0, raw.hi);
    };

    iv F_re[MAX_M+1], F_im[MAX_M+1], l2F(0.0);
    for (int j = 0; j < 6; ++j) l2F = l2F + sq_iv(H[j])*L2_w[j];
    for (int m = 0; m <= M; ++m) {
        iv sr(0.0), si(0.0);
        for (int j = 0; j < 6; ++j) { sr = sr + H[j]*W_re[j][m]; si = si + H[j]*W_im[j][m]; }
        F_re[m] = sr; F_im[m] = si;
    }
    double EF = parseval_E(l2F, F_re, F_im);

    iv ca_v[6], A_re[MAX_M+1], A_im[MAX_M+1], l2A(0.0);
    for (int j = 0; j < 6; ++j) {
        ca_v[j] = ((j & 1) == 0) ? (iv(1.0)/(3.0*out.ell[j])) : (iv(-1.0)/(3.0*out.ell[j]));
        l2A = l2A + sq_iv(ca_v[j])*L2_w[j];
    }
    for (int m = 0; m <= M; ++m) {
        iv sr(0.0), si(0.0);
        for (int j = 0; j < 6; ++j) { sr = sr + ca_v[j]*W_re[j][m]; si = si + ca_v[j]*W_im[j][m]; }
        A_re[m] = sr; A_im[m] = si;
    }
    double EA = parseval_E(l2A, A_re, A_im);
    iv sum_FA(0.0);
    for (int m = 1; m <= M; ++m) sum_FA = sum_FA + (F_re[m]*A_re[m] + F_im[m]*A_im[m]) / (double)m;
    double tail_FA = (sqrt_nonneg(iv(EF)*iv(EA)) / (PI_IV * (double)(M + 1))).hi;
    out.U_diff_0 = -sum_FA / PI_IV + iv::raw(tail_FA, tail_FA);

    iv ux_m[6], uy_m[6];
    for (int j = 0; j < 6; ++j) {
        ux_m[j] = out.Vx[j] + 0.5*out.ell[j]*tx[j] - (2.0/out.ell[j])*(c_rot*W_re[j][1] - s_rot*W_im[j][1]);
        uy_m[j] = out.Vy[j] + 0.5*out.ell[j]*ty[j] - (2.0/out.ell[j])*(s_rot*W_re[j][1] + c_rot*W_im[j][1]);
    }
    out.U_diff_x = (ux_m[0]+ux_m[2]+ux_m[4]-ux_m[1]-ux_m[3]-ux_m[5]) / 3.0;
    out.U_diff_y = (uy_m[0]+uy_m[2]+uy_m[4]-uy_m[1]-uy_m[3]-uy_m[5]) / 3.0;
    out.D_inv = (inv_iv(out.ell[0])+inv_iv(out.ell[2])+inv_iv(out.ell[4])
                -inv_iv(out.ell[1])-inv_iv(out.ell[3])-inv_iv(out.ell[5])) / 3.0;

    for (int k : {1, 3, 5}) {
        iv I_psi = C_re[k][0], rv = I_psi / out.ell[k];
        out.W_fac[k] = iv(1.0) + rv;
        iv B_re[MAX_M+1], B_im[MAX_M+1];
        for (int m = 0; m <= M; ++m) { B_re[m] = C_re[k][m] - rv*W_re[k][m]; B_im[m] = C_im[k][m] - rv*W_im[k][m]; }
        double EB = parseval_E(L2_c[k] - 2.0*rv*I_pw2[k] + sq_iv(rv)*L2_w[k], B_re, B_im);
        iv sum_FB(0.0);
        for (int m = 1; m <= M; ++m) sum_FB = sum_FB + (F_re[m]*B_re[m] + F_im[m]*B_im[m]) / (double)m;
        double tail_FB = (sqrt_nonneg(iv(EF)*iv(EB)) / (PI_IV * (double)(M + 1))).hi;
        out.L0[k] = sum_FB / PI_IV + iv::raw(tail_FB, tail_FB);
        out.Lx[k] = -tx[k]*(I_psi_s[k] - 0.5*I_psi*out.ell[k]) + 2.0*(c_rot*B_re[1] - s_rot*B_im[1]);
        out.Ly[k] = -ty[k]*(I_psi_s[k] - 0.5*I_psi*out.ell[k]) + 2.0*(s_rot*B_re[1] + c_rot*B_im[1]);
    }

    iv a1 = alphas_w[0], a3 = alphas_w[1], a5 = alphas_w[2];
    iv W_tot = a1*out.W_fac[1] + a3*out.W_fac[3] + a5*out.W_fac[5];
    iv G0 = (a1*out.L0[1] + a3*out.L0[3] + a5*out.L0[5]) / W_tot;
    iv Gx = (a1*out.Lx[1] + a3*out.Lx[3] + a5*out.Lx[5]) / W_tot;
    iv Gy = (a1*out.Ly[1] + a3*out.Ly[3] + a5*out.Ly[5]) / W_tot;
    iv F0 = G0 - out.U_diff_0 / out.D_inv;
    iv Fx = Gx - out.U_diff_x / out.D_inv;
    iv Fy = Gy - out.U_diff_y / out.D_inv;
    for (int m = 0; m < 6; ++m) {
        out.Gb[m]  = G0 - Gx*out.Vx[m] - Gy*out.Vy[m];
        out.Phi[m] = F0 - Fx*out.Vx[m] - Fy*out.Vy[m] + lam*(T_hi - out.T);
    }
    out.ok = true;
    return out;
}

// ============================================================================
// 5. Hybrid v2 Box Gradient Evaluator in FE_UPWARD C++17 (exact port!)
// ============================================================================
struct BoxGradResult {
    Jet Phi[6];
    Jet Gb[6];
    double Gunw_hi;
    iv ell[6];
    bool ok;
};

static void eval_K2D_term2(
    const Jet th[6], const Jet t_ext[7], const Jet alps[6],
    const iv H_v[6], const iv ca_v[6], const iv r_psi_v[6],
    const iv W_m0[6][NK2D], const iv W_m1[6][NK2D], const double W_ab[6][NK2D],
    const iv C_m0[6][NK2D], const iv C_m1[6][NK2D], const double C_ab[6][NK2D],
    const double* grid_k, int nk,
    iv S2_A[3], iv S2_B[6][3]
) {
    iv sm[NK2D], hs[NK2D], sb[NK2D];
    for (int a = 0; a < nk; ++a) {
        sm[a] = 0.5*(iv(grid_k[a]) + iv(grid_k[a+1]));
        hs[a] = 0.5*(iv(grid_k[a+1]) - iv(grid_k[a]));
        sb[a] = iv::from_bounds(grid_k[a], grid_k[a+1]);
    }
    iv alps_v[6], alps_g[6][3], ratio_ag[6][3];
    for (int j = 0; j < 6; ++j) {
        alps_v[j] = alps[j].v;
        for (int q = 0; q < 3; ++q) {
            alps_g[j][q] = alps[j].g(q);
            ratio_ag[j][q] = alps_g[j][q] / alps_v[j];
        }
    }
    iv F0[6][NK2D], F1[6][NK2D], A0[6][NK2D], A1[6][NK2D], B0[6][NK2D], B1[6][NK2D];
    double FA[6][NK2D], AA[6][NK2D], BA[6][NK2D];
    for (int j = 0; j < 6; ++j) {
        double ah = H_v[j].abs_hi(), aca = ca_v[j].abs_hi();
        for (int a = 0; a < nk; ++a) {
            F0[j][a] = H_v[j]*W_m0[j][a]; F1[j][a] = H_v[j]*W_m1[j][a]; FA[j][a] = ah*W_ab[j][a];
            A0[j][a] = ca_v[j]*W_m0[j][a]; A1[j][a] = ca_v[j]*W_m1[j][a]; AA[j][a] = aca*W_ab[j][a];
            if ((j & 1) == 1) {
                B0[j][a] = C_m0[j][a] - r_psi_v[j]*W_m0[j][a];
                B1[j][a] = C_m1[j][a] - r_psi_v[j]*W_m1[j][a];
                BA[j][a] = C_ab[j][a];
            }
        }
    }
    for (int q = 0; q < 3; ++q) { S2_A[q] = iv(0.0); for (int k : {1,3,5}) S2_B[k][q] = iv(0.0); }

    for (int j = 0; j < 6; ++j) {
        const iv& aj = alps_v[j]; iv aj2 = sq_iv(aj);
        bool is_jb = (j & 1) == 1;
        for (int k = j; k < 6; ++k) {
            const iv& ak = alps_v[k]; iv ak2 = sq_iv(ak), ajak = aj*ak;
            bool is_kb = (k & 1) == 1;
            bool same = (j == k);
            bool adj_next = (k == (j + 1) % 6);
            bool adj_prev = (j == (k + 1) % 6);

            for (int a = 0; a < nk; ++a) {
                const iv& sma = sm[a];
                double hsa = hs[a].hi, hs2_2 = 0.5*hsa*hsa;
                const iv& sa = sb[a];
                const iv &f0 = F0[j][a], &f1 = F1[j][a]; double fa = FA[j][a];
                const iv &aj0 = A0[j][a], &aj1 = A1[j][a]; double aja = AA[j][a];
                int b_start = same ? a : 0;
                for (int b = b_start; b < nk; ++b) {
                    const iv& tmb = sm[b];
                    double htb = hs[b].hi, ht2_2 = 0.5*htb*htb, hsht = hsa*htb;
                    const iv& tb = sb[b];
                    const iv &a0 = A0[k][b], &a1 = A1[k][b]; double aa = AA[k][b];
                    const iv &fk0 = F0[k][b], &fk1 = F1[k][b]; double fka = FA[k][b];

                    if (same) {
                        iv xm = 0.5 * aj * (sma - tmb);
                        iv xb = abs_iv(0.5 * aj * (sa - tb));
                        iv gm = xcotx_pos(abs_iv(xm));
                        iv gs_m(0.0), gt_m(0.0);
                        if (a != b) {
                            double sgn = (a > b) ? 1.0 : -1.0;
                            gs_m = (sgn * xcotx_deriv_bound(abs_iv(xm))) * (0.5 * aj);
                            gt_m = -gs_m;
                        }
                        double gpp = xcotx_d2_bound(xb).abs_hi();
                        double r2g = (0.5 * gpp * (0.25 * aj2.hi) * (hsa + htb) * (hsa + htb));
                        iv rem = iv::raw(r2g, r2g);
                        iv base_A = gm*f0*a0 + gs_m*f1*a0 + gt_m*f0*a1 + rem*(fa*aa);
                        if (b > a) {
                            base_A = base_A + (gm*fk0*aj0 + gt_m*fk1*aj0 + gs_m*fk0*aj1 + rem*(fka*aja));
                        }
                        for (int q = 0; q < 3; ++q) S2_A[q] = S2_A[q] + (2.0 * ratio_ag[j][q]) * base_A;
                        if (is_kb) {
                            iv base_B = gm*f0*B0[k][b] + gs_m*f1*B0[k][b] + gt_m*f0*B1[k][b] + rem*(fa*BA[k][b]);
                            if (b > a) {
                                base_B = base_B + (gm*fk0*B0[j][a] + gt_m*fk1*B0[j][a] + gs_m*fk0*B1[j][a] + rem*(fka*BA[j][a]));
                            }
                            for (int q = 0; q < 3; ++q) S2_B[k][q] = S2_B[k][q] + (2.0 * ratio_ag[j][q]) * base_B;
                        }
                    } else if ((adj_next && a == nk - 1 && b == 0) || (adj_prev && a == 0 && b == nk - 1)) {
                        iv hd = adj_next ? (0.5*(aj*(iv(1.0)-sa) + ak*tb)) : (0.5*(aj*sa + ak*(iv(1.0)-tb)));
                        iv xc = xcotx_pos(hd);
                        for (int q = 0; q < 3; ++q) {
                            iv Kq = 2.0 * hull(ratio_ag[j][q], ratio_ag[k][q]) * xc;
                            S2_A[q] = S2_A[q] + Kq*(f0*a0 + fk0*aj0);
                            if (is_kb) S2_B[k][q] = S2_B[k][q] + Kq*f0*B0[k][b];
                            if (is_jb) S2_B[j][q] = S2_B[j][q] + Kq*fk0*B0[j][a];
                        }
                    } else {
                        iv dm, db, Pm[3], Pb[3];
                        iv om_sma = iv(1.0) - sma, om_tmb = iv(1.0) - tmb;
                        if (adj_next) {
                            dm = -(aj*om_sma + ak*tmb); db = -(aj*(iv(1.0)-sa) + ak*tb);
                            for (int q=0; q<3; ++q) {
                                Pm[q] = -(alps_g[j][q]*om_sma + alps_g[k][q]*tmb);
                                Pb[q] = -(alps_g[j][q]*(iv(1.0)-sa) + alps_g[k][q]*tb);
                            }
                        } else if (adj_prev) {
                            dm = aj*sma + ak*om_tmb; db = aj*sa + ak*(iv(1.0)-tb);
                            for (int q=0; q<3; ++q) {
                                Pm[q] = alps_g[j][q]*sma + alps_g[k][q]*om_tmb;
                                Pb[q] = alps_g[j][q]*sa + alps_g[k][q]*(iv(1.0)-tb);
                            }
                        } else {
                            int fwd = (k - j + 6) % 6;
                            if (fwd == 2 || fwd == 3) {
                                iv gap(0.0); iv gg[3];
                                for (int t=0; t<fwd-1; ++t) {
                                    gap = gap + alps_v[(j+1+t)%6];
                                    for (int q=0; q<3; ++q) gg[q] = gg[q] + alps_g[(j+1+t)%6][q];
                                }
                                dm = -(gap + aj*om_sma + ak*tmb);
                                db = -(gap + aj*(iv(1.0)-sa) + ak*tb);
                                for (int q=0; q<3; ++q) {
                                    Pm[q] = -(gg[q] + alps_g[j][q]*om_sma + alps_g[k][q]*tmb);
                                    Pb[q] = -(gg[q] + alps_g[j][q]*(iv(1.0)-sa) + alps_g[k][q]*tb);
                                }
                            } else {
                                iv gap = alps_v[(k+1)%6];
                                dm = gap + aj*sma + ak*om_tmb;
                                db = gap + aj*sa + ak*(iv(1.0)-tb);
                                for (int q=0; q<3; ++q) {
                                    Pm[q] = alps_g[(k+1)%6][q] + alps_g[j][q]*sma + alps_g[k][q]*om_tmb;
                                    Pb[q] = alps_g[(k+1)%6][q] + alps_g[j][q]*sa + alps_g[k][q]*(iv(1.0)-tb);
                                }
                            }
                        }
                        iv hdm = 0.5*dm, svm, cvm; sincos_iv(hdm, svm, cvm);
                        iv inv_svm = inv_iv(svm), cot_m = cvm*inv_svm, csc2_m = sq_iv(inv_svm);
                        iv hdb = 0.5*db, svb, cvb; sincos_iv(hdb, svb, cvb);
                        iv csc2_b = inv_iv(sq_iv(svb)), cot_b = cvb / svb;
                        iv Cp_m = -0.5*csc2_m, Cp_b = -0.5*csc2_b, Cpp_b = 0.5*cot_b*csc2_b;
                        iv xc_ns;
                        if (adj_next || adj_prev) xc_ns = xcotx_pos(abs_iv(hdb));

                        for (int q = 0; q < 3; ++q) {
                            const iv &ajp = alps_g[j][q], &akp = alps_g[k][q];
                            iv Km = cot_m*Pm[q];
                            iv Ks = Cp_m*aj*Pm[q] + cot_m*ajp;
                            iv Kt = -Cp_m*ak*Pm[q] - cot_m*akp;
                            iv Kss = Cpp_b*aj2*Pb[q] + 2.0*Cp_b*aj*ajp;
                            iv Ktt = Cpp_b*ak2*Pb[q] + 2.0*Cp_b*ak*akp;
                            iv Kst = -Cpp_b*ajak*Pb[q] - Cp_b*(aj*akp + ak*ajp);
                            double r2 = Kss.abs_hi()*hs2_2 + Kst.abs_hi()*hsht + Ktt.abs_hi()*ht2_2;
                            iv rem = iv::raw(r2, r2);
                            // (j, k, a, b)
                            iv inc_A1 = Km*f0*a0 + Ks*f1*a0 + Kt*f0*a1 + rem*(fa*aa);
                            // (k, j, b, a) by exact kernel symmetry K^(q)_{kj}(t,s) = K^(q)_{jk}(s,t)!
                            iv inc_A2 = Km*fk0*aj0 + Kt*fk1*aj0 + Ks*fk0*aj1 + rem*(fka*aja);
                            if (adj_next || adj_prev) {
                                iv K0 = 2.0 * hull(ratio_ag[j][q], ratio_ag[k][q]) * xc_ns;
                                iv inc0_1 = K0*f0*a0; if (overlaps(inc_A1, inc0_1)) inc_A1 = intersect(inc_A1, inc0_1);
                                iv inc0_2 = K0*fk0*aj0; if (overlaps(inc_A2, inc0_2)) inc_A2 = intersect(inc_A2, inc0_2);
                            }
                            S2_A[q] = S2_A[q] + inc_A1 + inc_A2;
                            auto const_sign_cell = [&](int idx) -> bool {
                                double u0 = grid_k[idx], u1 = grid_k[idx+1];
                                return (u1 <= S_B1 || u0 >= S_B4 || (u0 >= S_B2 && u1 <= S_B3));
                            };
                            if (is_kb) {
                                iv inc_B = Km*f0*B0[k][b] + Ks*f1*B0[k][b] + Kt*f0*B1[k][b] + rem*(fa*BA[k][b]);
                                if ((adj_next || adj_prev) && const_sign_cell(b)) {
                                    iv K0 = 2.0 * hull(ratio_ag[j][q], ratio_ag[k][q]) * xc_ns;
                                    iv inc0 = K0*f0*B0[k][b];
                                    if (overlaps(inc_B, inc0)) inc_B = intersect(inc_B, inc0);
                                }
                                S2_B[k][q] = S2_B[k][q] + inc_B;
                            }
                            if (is_jb) {
                                iv inc_Bj = Km*fk0*B0[j][a] + Kt*fk1*B0[j][a] + Ks*fk0*B1[j][a] + rem*(fka*BA[j][a]);
                                if ((adj_next || adj_prev) && const_sign_cell(a)) {
                                    iv K0 = 2.0 * hull(ratio_ag[j][q], ratio_ag[k][q]) * xc_ns;
                                    iv inc0 = K0*fk0*B0[j][a];
                                    if (overlaps(inc_Bj, inc0)) inc_Bj = intersect(inc_Bj, inc0);
                                }
                                S2_B[j][q] = S2_B[j][q] + inc_Bj;
                            }
                        }
                    }
                }
            }
        }
    }
    iv fac = iv(-0.5) / PI_IV;
    for (int q = 0; q < 3; ++q) {
        S2_A[q] = S2_A[q] * fac;
        for (int k : {1,3,5}) S2_B[k][q] = S2_B[k][q] * fac;
    }
}

BoxGradResult eval_hybrid_v2_box(
    const iv& d0_box, const iv& d2_box, const iv& d4_box,
    const iv alphas_w[3], const iv& lam, const iv& T_hi,
    const PtResult& pt_ref, int M, const std::vector<double>& grid,
    int k2d_tier = 2
) {
    BoxGradResult out; out.ok = false;
    Jet th[6], t_ext[7], alps[6];
    if (jet_prevertices_checked(d0_box, d2_box, d4_box, th, t_ext, alps) != 0) return out;

    iv nx[6], ny[6], tx[6], ty[6];
    get_normals_tangents(nx, ny, tx, ty);
    Jet rot_j = Jet(2.0*PI_IV/3.0) - (th[0]+th[1]+th[2]+th[3]+th[4]+th[5]) / 6.0;

    const double* grid_k = (k2d_tier == 3) ? GRID_K2D_HI : (k2d_tier == 2 ? GRID_K2D_LO : (k2d_tier == 1 ? GRID_K2D_VLO : GRID_K2D_VVLO));
    int nk = (k2d_tier == 3) ? 15 : (k2d_tier == 2 ? 9 : (k2d_tier == 1 ? 6 : 4));

    double r0 = d0_box.rad(), r2 = d2_box.rad(), r4 = d4_box.rad();
    int K = (int)grid.size() - 1;
    std::vector<int> cell_k_idx(K);
    iv k_mids[NK2D];
    for (int a = 0; a < nk; ++a) k_mids[a] = 0.5*(iv(grid_k[a]) + iv(grid_k[a+1]));
    for (int r = 0; r < K; ++r) {
        double s0 = grid[r], s1 = grid[r+1];
        int idx = 0;
        while (idx + 1 < nk && s0 >= grid_k[idx+1]) ++idx;
        if (!(s0 >= grid_k[idx] && s1 <= grid_k[idx+1])) {
            fprintf(stderr, "FATAL: eval_hybrid_v2_box fine cell [%.17g, %.17g] straddles coarse [%.17g, %.17g]\n",
                    s0, s1, grid_k[idx], grid_k[idx+1]);
            std::abort();
        }
        cell_k_idx[r] = idx;
    }

    iv c_jq[6][3];
    for (int j = 0; j < 6; ++j)
        for (int q = 0; q < 3; ++q) c_jq[j][q] = (iv(5.0)/3.0) * (alps[j].g(q) / alps[j].v);

    iv W_re[6][MAX_M+1], W_im[6][MAX_M+1];
    iv W0_re[6][MAX_M+1], W0_im[6][MAX_M+1];
    iv VT_re[6][3][MAX_M+1], VT_im[6][3][MAX_M+1];
    iv VT0_re[6][3][MAX_M+1], VT0_im[6][3][MAX_M+1];
    iv L2_w[6], L2_vt[6][3], L2_wvt[6][3];
    iv Z_re[6], Z_im[6], ZT_re[6][3], ZT_im[6][3];
    iv BZ_re[6], BZ_im[6], BZT_re[6][3], BZT_im[6][3];

    iv C_re[6][MAX_M+1], C_im[6][MAX_M+1];
    iv C0_re[6][MAX_M+1], C0_im[6][MAX_M+1];
    iv CVT_re[6][3][MAX_M+1], CVT_im[6][3][MAX_M+1];
    iv CVT0_re[6][3][MAX_M+1], CVT0_im[6][3][MAX_M+1];
    iv L2_c[6], L2_cvt[6][3], I_pw2[6], I_pvt2[6][3], I_w_cvt[6][3];
    Jet I_psi_s[6];

    iv W_m0[6][NK2D], W_m1[6][NK2D], C_m0[6][NK2D], C_m1[6][NK2D];
    double W_ab[6][NK2D];
    std::memset(W_ab, 0, sizeof(W_ab));
    struct PsiWRec { iv pm_box; double cw_abs; };
    std::vector<PsiWRec> cell_W_list[6][NK2D];

    for (int j = 0; j < 6; ++j) {
        const Jet& aj = alps[j];
        double aj_mid = aj.v.mid();
        iv da_j = aj.v - iv(aj_mid);
        double da_up = da_j.abs_hi();
        iv mu_j = 0.5 * (t_ext[j].v + t_ext[j+1].v);
        iv rho = aj.v / aj_mid, rho2 = sq_iv(rho), rho3 = rho2*rho, rho4 = sq_iv(rho2);
        bool is_b = (j & 1) == 1;

        iv w0_re[MAX_M+1], w0_im[MAX_M+1], w1_re[MAX_M+1], w1_im[MAX_M+1];
        iv vt0_re[3][MAX_M+1], vt0_im[3][MAX_M+1], vt1_re[3][MAX_M+1], vt1_im[3][MAX_M+1];
        iv c0_re[MAX_M+1], c0_im[MAX_M+1], c1_re[MAX_M+1], c1_im[MAX_M+1];
        iv cvt0_re[3][MAX_M+1], cvt0_im[3][MAX_M+1], cvt1_re[3][MAX_M+1], cvt1_im[3][MAX_M+1];

        double err_w=0, err_w1=0, s2_w=0, err_c=0, err_c1=0, s2_c=0;
        double err_vt[3]={0,0,0}, err_vt1[3]={0,0,0}, s2_vt[3]={0,0,0};
        double err_cvt[3]={0,0,0}, err_cvt1[3]={0,0,0}, s2_cvt[3]={0,0,0};
        Jet s_arc_j(iv(0.0));

        for (int r = 0; r < K; ++r) {
            double s0 = grid[r], s1 = grid[r+1];
            iv sm_iv = 0.5*(iv(s0)+iv(s1)), dsh_iv = 0.5*(iv(s1)-iv(s0));
            iv sb = iv::from_bounds(s0, s1);
            iv h = aj.v * dsh_iv, two_h = 2.0 * h, h2 = sq_iv(h), h3 = h2*h, h4 = sq_iv(h2);
            double hup = h.hi, c4_fac = TWO_FIFTHS_UP * hup*hup*hup*hup*hup;
            int kidx = cell_k_idx[r]; const iv& km_iv = k_mids[kidx]; iv dsm_iv = sm_iv - km_iv;
            iv sm_c_iv = sm_iv - iv(0.5); iv sb_c = sb - iv(0.5);
            double s_c_up = sb_c.abs_hi(), s_c2_up = s_c_up * s_c_up;

            if (r == 0 || r == K - 1) {
                iv s13 = cbrt_nonneg(sb);
                iv oms13 = cbrt_nonneg(iv(1.0) - sb);
                iv sc1 = sinc_pos(0.5*aj.v*sb), sc2 = sinc_pos(0.5*aj.v*(iv(1.0)-sb));
                iv xc_t = ((xcotx_pos(0.5*aj.v*sb) - iv(1.0)) + (xcotx_pos(0.5*aj.v*(iv(1.0)-sb)) - iv(1.0))) / 3.0;
                iv u[3], dl[3];
                for (int q=0; q<3; ++q) { u[q] = t_ext[j].g(q) + aj.g(q)*sb; dl[q] = (aj.g(q)/aj.v)*xc_t; }
                iv po(1.0);
                for (int k = 0; k < 6; ++k) {
                    if (k == j || k == (j+1)%6) continue;
                    int fwd = (k - j + 6) % 6;
                    iv dv;
                    if (fwd == 2 || fwd == 3) {
                        iv gap(0.0); for (int t=0; t<fwd-1; ++t) gap = gap + alps[(j+1+t)%6].v;
                        dv = -(gap + aj.v*(iv(1.0)-sb));
                    } else {
                        int bwd = (j - k + 6) % 6;
                        iv gap(0.0); for (int t=0; t<bwd; ++t) gap = gap + alps[(k+t)%6].v;
                        dv = gap + aj.v*sb;
                    }
                    iv uk = 0.5*dv, sv = sin_iv(uk), cv = cos_iv(uk);
                    po = po * cbrt_nonneg(2.0 * abs_iv(sv));
                    iv ck = (cv / sv) / 6.0;
                    for (int q=0; q<3; ++q) dl[q] = dl[q] + ck*(u[q] - th[k].g(q));
                }
                iv wb = cbrt_nonneg(sq_iv(aj.v))*s13*oms13*cbrt_nonneg(sc1*sc2)*po;
                iv vtb[3], vb[3];
                for (int q=0; q<3; ++q) { vtb[q] = wb*dl[q]; vb[q] = c_jq[j][q]*wb + vtb[q]; }
                iv cw_cell = wb * two_h;
                W_re[j][0] = W_re[j][0] + cw_cell;
                L2_w[j] = L2_w[j] + sq_iv(wb)*two_h;
                double ew0 = two_h.hi * wb.abs_hi();
                err_w += ew0; err_w1 += s_c_up*ew0; s2_w += s_c2_up*ew0;
                W_m0[j][kidx] = W_m0[j][kidx] + cw_cell;
                W_m1[j][kidx] = W_m1[j][kidx] + cw_cell*(sb - km_iv);
                W_ab[j][kidx] += cw_cell.abs_hi();
                if (is_b) cell_W_list[j][kidx].push_back({iv(0.0), cw_cell.abs_hi()});
                iv dth_b = aj.v * sb_c, zm_re = -2.0*sq_iv(sin_iv(0.5*dth_b)), zm_im = sin_iv(dth_b), cm_z = cos_iv(dth_b);
                Z_re[j] = Z_re[j] + zm_re*cw_cell; Z_im[j] = Z_im[j] + zm_im*cw_cell;
                for (int q=0; q<3; ++q) {
                    VT_re[j][q][0] = VT_re[j][q][0] + vtb[q]*two_h;
                    L2_vt[j][q] = L2_vt[j][q] + sq_iv(vtb[q])*two_h;
                    L2_wvt[j][q] = L2_wvt[j][q] + (wb*vtb[q])*two_h;
                    double ev0 = two_h.hi * vtb[q].abs_hi();
                    err_vt[q] += ev0; err_vt1[q] += s_c_up*ev0; s2_vt[q] += s_c2_up*ev0;
                    ZT_re[j][q] = ZT_re[j][q] + (zm_re*vtb[q] - zm_im*aj.g(q)*sb_c*wb)*two_h;
                    ZT_im[j][q] = ZT_im[j][q] + (zm_im*vtb[q] + cm_z*aj.g(q)*sb_c*wb)*two_h;
                }
                s_arc_j = s_arc_j + Jet(cw_cell, vb[0]*two_h, vb[1]*two_h, vb[2]*two_h);
                continue;
            }

            Ser5 wm, vtm[3], wb, vtb[3];
            w_vtilde_ser5(j, sm_iv, th, t_ext, alps, wm, vtm);
            w_vtilde_ser5(j, sb, th, t_ext, alps, wb, vtb);
            if (!wb.c[4].is_finite()) return out;
            double ew_c = c4_fac * wb.c[4].abs_hi(); err_w += ew_c;
            double evt_c[3];
            for (int q=0; q<3; ++q) {
                if (!vtb[q].c[4].is_finite()) return out;
                evt_c[q] = c4_fac * vtb[q].c[4].abs_hi(); err_vt[q] += evt_c[q];
            }
            iv two_h3_3 = (2.0 * h3) / 3.0;
            iv two_h5_5 = (iv(2.0) / 5.0) * (h4 * h);
            iv inv_a = inv_iv(aj.v);
            iv cell_w0 = two_h*wm.c[0] + two_h3_3*wm.c[2] + iv::raw(ew_c, ew_c);
            W_re[j][0] = W_re[j][0] + cell_w0;
            s2_w += s_c2_up * cell_w0.abs_hi();
            Ser5 w2m = wm*wm, w2b = wb*wb;
            double ew2 = c4_fac * w2b.c[4].abs_hi();
            L2_w[j] = L2_w[j] + two_h*w2m.c[0] + two_h3_3*w2m.c[2] + iv::raw(ew2, ew2);
            // Exact first-moment integral including cubic contribution (2/5)*h^5*c3/aj + rem <= dsh*ew_c
            double ew1_rem = dsh_iv.hi * ew_c;
            iv cell_w1 = dsm_iv*cell_w0 + (two_h3_3*wm.c[1] + two_h5_5*wm.c[3])*inv_a + iv::raw(ew1_rem, ew1_rem);
            W_m0[j][kidx] = W_m0[j][kidx] + cell_w0;
            W_m1[j][kidx] = W_m1[j][kidx] + cell_w1;
            W_ab[j][kidx] += cell_w0.abs_hi();

            // Z_j
            Ser5 szm, czm, szb, czb, shzm, chzm, shzb, chzb;
            sincos_lin_ser5(aj.v*sm_c_iv, 1.0, szm, czm);
            sincos_lin_ser5(aj.v*sb_c, 1.0, szb, czb);
            sincos_lin_ser5(0.5*aj.v*sm_c_iv, 0.5, shzm, chzm);
            sincos_lin_ser5(0.5*aj.v*sb_c, 0.5, shzb, chzb);
            Ser5 cm1m = -2.0*(shzm*shzm), cm1b = -2.0*(shzb*shzb);
            Ser5 zrm = wm*cm1m, zrb = wb*cm1b, zim = wm*szm, zib = wb*szb;
            double ezr = c4_fac*zrb.c[4].abs_hi(), ezi = c4_fac*zib.c[4].abs_hi();
            Z_re[j] = Z_re[j] + two_h*zrm.c[0] + two_h3_3*zrm.c[2] + iv::raw(ezr, ezr);
            Z_im[j] = Z_im[j] + two_h*zim.c[0] + two_h3_3*zim.c[2] + iv::raw(ezi, ezi);

            Ser5 scm(sm_c_iv, inv_a), scb(sb_c, inv_a);
            iv cell_v0[3];
            for (int q=0; q<3; ++q) {
                iv cvtq = two_h*vtm[q].c[0] + two_h3_3*vtm[q].c[2] + iv::raw(evt_c[q], evt_c[q]);
                VT_re[j][q][0] = VT_re[j][q][0] + cvtq;
                cell_v0[q] = c_jq[j][q]*cell_w0 + cvtq;
                s2_vt[q] += s_c2_up * (two_h.hi * vtb[q].c[0].abs_hi());
                Ser5 vt2m = vtm[q]*vtm[q], vt2b = vtb[q]*vtb[q], wvtm = wm*vtm[q], wvtb = wb*vtb[q];
                double evt2 = c4_fac*vt2b.c[4].abs_hi(), ewvt = c4_fac*wvtb.c[4].abs_hi();
                L2_vt[j][q] = L2_vt[j][q] + two_h*vt2m.c[0] + two_h3_3*vt2m.c[2] + iv::raw(evt2, evt2);
                L2_wvt[j][q] = L2_wvt[j][q] + two_h*wvtm.c[0] + two_h3_3*wvtm.c[2] + iv::raw(ewvt, ewvt);
                Ser5 ztrm = vtm[q]*cm1m - (aj.g(q)*scm)*szm*wm;
                Ser5 ztrb = vtb[q]*cm1b - (aj.g(q)*scb)*szb*wb;
                Ser5 ztim = vtm[q]*szm + (aj.g(q)*scm)*czm*wm;
                Ser5 ztib = vtb[q]*szb + (aj.g(q)*scb)*czb*wb;
                double eztr = c4_fac*ztrb.c[4].abs_hi(), ezti = c4_fac*ztib.c[4].abs_hi();
                ZT_re[j][q] = ZT_re[j][q] + two_h*ztrm.c[0] + two_h3_3*ztrm.c[2] + iv::raw(eztr, eztr);
                ZT_im[j][q] = ZT_im[j][q] + two_h*ztim.c[0] + two_h3_3*ztim.c[2] + iv::raw(ezti, ezti);
            }

            Jet cell_ell_j(cell_w0, cell_v0[0], cell_v0[1], cell_v0[2]);
            bool has_psi = false;
            Ser5 cwm, cwb, cvtm[3], cvtb[3];
            if (is_b) {
                iv pm_iv; double ps_d; psi_val_slope_iv(s0, s1, sm_iv, pm_iv, ps_d);
                iv pm_box = intersect(pm_iv + iv::raw(std::abs(ps_d)*dsh_iv.hi, std::abs(ps_d)*dsh_iv.hi), iv::from_bounds(0.0, 1.0));
                cell_W_list[j][kidx].push_back({pm_box, cell_w0.abs_hi()});
                has_psi = !(pm_iv.lo() == 0.0 && pm_iv.hi == 0.0 && ps_d == 0.0);
                if (has_psi) {
                    iv dp = iv(ps_d) * inv_a;
                    Ser5 pms(pm_iv, dp), pbs(pm_box, dp);
                    cwm = pms*wm; cwb = pbs*wb;
                    double ec_c = c4_fac*cwb.c[4].abs_hi(); err_c += ec_c;
                    iv cell_c0 = two_h*cwm.c[0] + two_h3_3*cwm.c[2] + iv::raw(ec_c, ec_c);
                    C_re[j][0] = C_re[j][0] + cell_c0; s2_c += s_c2_up * cell_c0.abs_hi();
                    C_m0[j][kidx] = C_m0[j][kidx] + cell_c0;
                    double ec1_rem = dsh_iv.hi * ec_c;
                    C_m1[j][kidx] = C_m1[j][kidx] + dsm_iv*cell_c0 + (two_h3_3*cwm.c[1] + two_h5_5*cwm.c[3])*inv_a + iv::raw(ec1_rem, ec1_rem);
                    Ser5 c2m=cwm*cwm, c2b=cwb*cwb, pw2m=pms*w2m, pw2b=pbs*w2b;
                    double ec2 = c4_fac*c2b.c[4].abs_hi(), epw = c4_fac*pw2b.c[4].abs_hi();
                    L2_c[j] = L2_c[j] + two_h*c2m.c[0] + two_h3_3*c2m.c[2] + iv::raw(ec2, ec2);
                    I_pw2[j] = I_pw2[j] + two_h*pw2m.c[0] + two_h3_3*pw2m.c[2] + iv::raw(epw, epw);

                    Ser5 bzrm=cwm*cm1m, bzrb=cwb*cm1b, bzim=cwm*szm, bzib=cwb*szb;
                    double ebzr = c4_fac*bzrb.c[4].abs_hi(), ebzi = c4_fac*bzib.c[4].abs_hi();
                    BZ_re[j] = BZ_re[j] + two_h*bzrm.c[0] + two_h3_3*bzrm.c[2] + iv::raw(ebzr, ebzr);
                    BZ_im[j] = BZ_im[j] + two_h*bzim.c[0] + two_h3_3*bzim.c[2] + iv::raw(ebzi, ebzi);

                    iv smid_v = s_arc_j.v + (h*wm.c[0] - 0.5*h2*wm.c[1] + (h3/3.0)*wm.c[2] - 0.25*h4*wm.c[3] + iv::raw(ew_c, ew_c));
                    Ser5 s_ser_m = integral_ser5(wm, smid_v);
                    Ser5 s_ser_b = integral_ser5(wb, hull(s_arc_j.v, s_arc_j.v + cell_ell_j.v));
                    Ser5 prod_m = cwm*s_ser_m, prod_b = cwb*s_ser_b;
                    double epr = c4_fac*prod_b.c[4].abs_hi();
                    iv v_inc = two_h*prod_m.c[0] + two_h3_3*prod_m.c[2] + iv::raw(epr, epr);
                    iv g_inc[3];
                    for (int q=0; q<3; ++q) {
                        cvtm[q] = pms*vtm[q]; cvtb[q] = pbs*vtb[q];
                        double ecvt_c = c4_fac*cvtb[q].c[4].abs_hi(); err_cvt[q] += ecvt_c;
                        CVT_re[j][q][0] = CVT_re[j][q][0] + two_h*cvtm[q].c[0] + two_h3_3*cvtm[q].c[2] + iv::raw(ecvt_c, ecvt_c);
                        s2_cvt[q] += s_c2_up * (two_h.hi * cvtb[q].c[0].abs_hi());
                        Ser5 cv2m=cvtm[q]*cvtm[q], cv2b=cvtb[q]*cvtb[q];
                        Ser5 pv2m=pms*vtm[q]*vtm[q], pv2b=pbs*vtb[q]*vtb[q];
                        Ser5 wcm=wm*cvtm[q], wcb=wb*cvtb[q];
                        double e1=c4_fac*cv2b.c[4].abs_hi(), e2=c4_fac*pv2b.c[4].abs_hi(), e3=c4_fac*wcb.c[4].abs_hi();
                        L2_cvt[j][q] = L2_cvt[j][q] + two_h*cv2m.c[0] + two_h3_3*cv2m.c[2] + iv::raw(e1, e1);
                        I_pvt2[j][q] = I_pvt2[j][q] + two_h*pv2m.c[0] + two_h3_3*pv2m.c[2] + iv::raw(e2, e2);
                        I_w_cvt[j][q] = I_w_cvt[j][q] + two_h*wcm.c[0] + two_h3_3*wcm.c[2] + iv::raw(e3, e3);
                        Ser5 bztrm = cvtm[q]*cm1m - (aj.g(q)*scm)*szm*cwm;
                        Ser5 bztrb = cvtb[q]*cm1b - (aj.g(q)*scb)*szb*cwb;
                        Ser5 bztim = cvtm[q]*szm + (aj.g(q)*scm)*czm*cwm;
                        Ser5 bztib = cvtb[q]*szb + (aj.g(q)*scb)*czb*cwb;
                        double ebtr = c4_fac*bztrb.c[4].abs_hi(), ebti = c4_fac*bztib.c[4].abs_hi();
                        BZT_re[j][q] = BZT_re[j][q] + two_h*bztrm.c[0] + two_h3_3*bztrm.c[2] + iv::raw(ebtr, ebtr);
                        BZT_im[j][q] = BZT_im[j][q] + two_h*bztim.c[0] + two_h3_3*bztim.c[2] + iv::raw(ebti, ebti);

                        Ser5 vmq = c_jq[j][q]*wm + vtm[q], vbq = c_jq[j][q]*wb + vtb[q];
                        Ser5 cvmq = c_jq[j][q]*cwm + cvtm[q], cvbq = c_jq[j][q]*cwb + cvtb[q];
                        double evqc = c4_fac*vbq.c[4].abs_hi();
                        iv sg_p = s_arc_j.g(q);
                        iv smid_q = sg_p + (h*vmq.c[0] - 0.5*h2*vmq.c[1] + (h3/3.0)*vmq.c[2] - 0.25*h4*vmq.c[3] + iv::raw(evqc, evqc));
                        iv sg_box = sg_p + iv::from_bounds(0.0, two_h.hi) * vbq.c[0];
                        Ser5 pmq = cvmq*s_ser_m + cwm*integral_ser5(vmq, smid_q);
                        Ser5 pbq = cvbq*s_ser_b + cwb*integral_ser5(vbq, sg_box);
                        double epq = c4_fac*pbq.c[4].abs_hi();
                        g_inc[q] = two_h*pmq.c[0] + two_h3_3*pmq.c[2] + iv::raw(epq, epq);
                    }
                    I_psi_s[j] = I_psi_s[j] + Jet(v_inc, g_inc[0], g_inc[1], g_inc[2]);
                }
            }
            s_arc_j = s_arc_j + cell_ell_j;

            // Point-phase Cubic Filon in certified interval arithmetic (hp = aj_mid*dsh_iv, tm_p = aj_mid*sm_c_iv)
            iv hp = iv(aj_mid) * dsh_iv; double hp_up = hp.hi;
            iv hp2 = sq_iv(hp), hp3 = hp2 * hp, hp4 = sq_iv(hp2);
            double c4_hp = TWO_FIFTHS_UP * hp_up*hp_up*hp_up*hp_up*hp_up;
            iv tm_p = iv(aj_mid) * sm_c_iv;
            iv s1_p, c1_p, sh1_p, ch1_p;
            sincos_iv(tm_p, s1_p, c1_p);
            sincos_iv(hp, sh1_p, ch1_p);
            iv ca(1.0), sa(0.0), shm(0.0), chm(1.0);
            iv inv_am = inv_iv(iv(aj_mid));

            auto zc = [&](const Ser5& sm_s, const Ser5& sb_s, iv a[4], iv b[4], double& e1_acc) {
                a[0]=rho*sm_s.c[0]; a[1]=rho2*sm_s.c[1]; a[2]=rho3*sm_s.c[2]; a[3]=rho4*sm_s.c[3];
                b[0]=sm_c_iv*a[0]; b[1]=sm_c_iv*a[1]+a[0]*inv_am; b[2]=sm_c_iv*a[2]+a[1]*inv_am; b[3]=sm_c_iv*a[3]+a[2]*inv_am;
                e1_acc += c4_hp * ((sb_c*rho*rho4*sb_s.c[4]).abs_hi() + (rho4*sb_s.c[3]*inv_am).abs_hi());
            };
            iv wa[4], wb_c[4], va[3][4], vb_c[3][4], c_a[4], c_b[4], cva[3][4], cvb_c[3][4];
            zc(wm, wb, wa, wb_c, err_w1);
            for (int q=0; q<3; ++q) zc(vtm[q], vtb[q], va[q], vb_c[q], err_vt1[q]);
            if (has_psi) {
                zc(cwm, cwb, c_a, c_b, err_c1);
                for (int q=0; q<3; ++q) zc(cvtm[q], cvtb[q], cva[q], cvb_c[q], err_cvt1[q]);
            }

            for (int m = 1; m <= M; ++m) {
                iv nca = ca*c1_p - sa*s1_p, nsa = sa*c1_p + ca*s1_p;
                ca = nca; sa = nsa;
                iv nch = chm*ch1_p - shm*sh1_p, nsh = shm*ch1_p + chm*sh1_p;
                chm = nch; shm = nsh;
                iv I0, I1, I2, I3;
                filon_kernels_sc(m, hp, hp2, hp3, hp4, hp_up, shm, chm, I0, I1, I2, I3);
                iv rw = wa[0]*I0 + wa[2]*I2, iw = wa[1]*I1 + wa[3]*I3;
                w0_re[m] = w0_re[m] + (rw*ca - iw*sa); w0_im[m] = w0_im[m] + (rw*sa + iw*ca);
                iv rw1 = wb_c[0]*I0 + wb_c[2]*I2, iw1 = wb_c[1]*I1 + wb_c[3]*I3;
                w1_re[m] = w1_re[m] + (rw1*ca - iw1*sa); w1_im[m] = w1_im[m] + (rw1*sa + iw1*ca);
                for (int q=0; q<3; ++q) {
                    iv rv = va[q][0]*I0 + va[q][2]*I2, iv_ = va[q][1]*I1 + va[q][3]*I3;
                    vt0_re[q][m] = vt0_re[q][m] + (rv*ca - iv_*sa); vt0_im[q][m] = vt0_im[q][m] + (rv*sa + iv_*ca);
                    iv rv1 = vb_c[q][0]*I0 + vb_c[q][2]*I2, iv1 = vb_c[q][1]*I1 + vb_c[q][3]*I3;
                    vt1_re[q][m] = vt1_re[q][m] + (rv1*ca - iv1*sa); vt1_im[q][m] = vt1_im[q][m] + (rv1*sa + iv1*ca);
                }
                if (has_psi) {
                    iv rc = c_a[0]*I0 + c_a[2]*I2, ic = c_a[1]*I1 + c_a[3]*I3;
                    c0_re[m] = c0_re[m] + (rc*ca - ic*sa); c0_im[m] = c0_im[m] + (rc*sa + ic*ca);
                    iv rc1 = c_b[0]*I0 + c_b[2]*I2, ic1 = c_b[1]*I1 + c_b[3]*I3;
                    c1_re[m] = c1_re[m] + (rc1*ca - ic1*sa); c1_im[m] = c1_im[m] + (rc1*sa + ic1*ca);
                    for (int q=0; q<3; ++q) {
                        iv rcv = cva[q][0]*I0 + cva[q][2]*I2, icv = cva[q][1]*I1 + cva[q][3]*I3;
                        cvt0_re[q][m] = cvt0_re[q][m] + (rcv*ca - icv*sa); cvt0_im[q][m] = cvt0_im[q][m] + (rcv*sa + icv*ca);
                        iv rcv1 = cvb_c[q][0]*I0 + cvb_c[q][2]*I2, icv1 = cvb_c[q][1]*I1 + cvb_c[q][3]*I3;
                        cvt1_re[q][m] = cvt1_re[q][m] + (rcv1*ca - icv1*sa); cvt1_im[q][m] = cvt1_im[q][m] + (rcv1*sa + icv1*ca);
                    }
                }
            }
        }

        W0_re[j][0] = W_re[j][0]; W0_im[j][0] = iv(0.0);
        for (int q=0; q<3; ++q) { VT0_re[j][q][0] = VT_re[j][q][0]; VT0_im[j][q][0] = iv(0.0); }
        if (is_b) {
            C0_re[j][0] = C_re[j][0]; C0_im[j][0] = iv(0.0);
            for (int q=0; q<3; ++q) { CVT0_re[j][q][0] = CVT_re[j][q][0]; CVT0_im[j][q][0] = iv(0.0); }
        }
        iv ew=iv::raw(err_w,err_w), ew1=iv::raw(err_w1,err_w1), ec=iv::raw(err_c,err_c), ec1=iv::raw(err_c1,err_c1);
        for (int m = 1; m <= M; ++m) {
            iv ang = (double)m * mu_j, sm_a, cm; sincos_iv(ang, sm_a, cm);
            iv m_da = (double)m * da_j;
            double hm2 = 0.5 * (double)(m*m) * (da_up*da_up);
            iv e2w = iv::raw(hm2*s2_w, hm2*s2_w);
            iv tr = w0_re[m] - m_da*(w1_im[m]+ew1) + ew + e2w;
            iv ti = w0_im[m] + m_da*(w1_re[m]+ew1) + ew + e2w;
            W0_re[j][m] = tr; W0_im[j][m] = ti;
            W_re[j][m] = tr*cm - ti*sm_a; W_im[j][m] = tr*sm_a + ti*cm;
            for (int q=0; q<3; ++q) {
                iv evt=iv::raw(err_vt[q],err_vt[q]), evt1=iv::raw(err_vt1[q],err_vt1[q]);
                iv e2v = iv::raw(hm2*s2_vt[q], hm2*s2_vt[q]);
                iv trv = vt0_re[q][m] - m_da*(vt1_im[q][m]+evt1) + evt + e2v;
                iv tiv = vt0_im[q][m] + m_da*(vt1_re[q][m]+evt1) + evt + e2v;
                VT0_re[j][q][m] = trv; VT0_im[j][q][m] = tiv;
                VT_re[j][q][m] = trv*cm - tiv*sm_a; VT_im[j][q][m] = trv*sm_a + tiv*cm;
            }
            if (is_b) {
                iv e2c = iv::raw(hm2*s2_c, hm2*s2_c);
                iv trc = c0_re[m] - m_da*(c1_im[m]+ec1) + ec + e2c;
                iv tic = c0_im[m] + m_da*(c1_re[m]+ec1) + ec + e2c;
                C0_re[j][m] = trc; C0_im[j][m] = tic;
                C_re[j][m] = trc*cm - tic*sm_a; C_im[j][m] = trc*sm_a + tic*cm;
                for (int q=0; q<3; ++q) {
                    iv ecv=iv::raw(err_cvt[q],err_cvt[q]), ecv1=iv::raw(err_cvt1[q],err_cvt1[q]);
                    iv e2cv = iv::raw(hm2*s2_cvt[q], hm2*s2_cvt[q]);
                    iv trcv = cvt0_re[q][m] - m_da*(cvt1_im[q][m]+ecv1) + ecv + e2cv;
                    iv ticv = cvt0_im[q][m] + m_da*(cvt1_re[q][m]+ecv1) + ecv + e2cv;
                    CVT0_re[j][q][m] = trcv; CVT0_im[j][q][m] = ticv;
                    CVT_re[j][q][m] = trcv*cm - ticv*sm_a; CVT_im[j][q][m] = trcv*sm_a + ticv*cm;
                }
            }
        }
    }

    Jet ell_j[6];
    for (int j = 0; j < 6; ++j) {
        iv g0 = c_jq[j][0]*W_re[j][0] + VT_re[j][0][0];
        iv g1 = c_jq[j][1]*W_re[j][0] + VT_re[j][1][0];
        iv g2 = c_jq[j][2]*W_re[j][0] + VT_re[j][2][0];
        double rad = g0.abs_hi()*r0 + g1.abs_hi()*r2 + g2.abs_hi()*r4;
        iv ev = intersect(W_re[j][0], pt_ref.ell[j] + iv::raw(rad, rad));
        ell_j[j] = Jet(ev, g0, g1, g2);
        out.ell[j] = ev;
    }
    Jet T_j = (ell_j[1]+ell_j[3]+ell_j[5]-ell_j[0]-ell_j[2]-ell_j[4]) /
              (ell_j[0]+ell_j[1]+ell_j[2]+ell_j[3]+ell_j[4]+ell_j[5]);

    static const double W_CEN[6] = {-5.0, -3.0, -1.0, 1.0, 3.0, 5.0};
    iv s3_12 = sqrt_nonneg(iv(3.0)) / 12.0;
    Jet Vx_j[6], Vy_j[6], H_j[6]; iv H_v[6], H_g[6][3], ca_v[6];
    for (int j=0; j<6; ++j) {
        Jet vx(iv(0.0)), vy(iv(0.0));
        for (int r=0; r<6; ++r) {
            int k = (j + r) % 6;
            iv w = iv(W_CEN[r]) / 12.0;
            vx = vx + (w * tx[k]) * ell_j[k];
            vy = vy + (w * ty[k]) * ell_j[k];
        }
        Vx_j[j] = vx; Vy_j[j] = vy;
        H_j[j] = s3_12 * (iv(2.0)*ell_j[(j+1)%6] + ell_j[(j+2)%6] + ell_j[(j+4)%6] + iv(2.0)*ell_j[(j+5)%6]);
        H_v[j] = H_j[j].v;
        for (int q=0; q<3; ++q) H_g[j][q] = H_j[j].g(q);
        ca_v[j] = ((j&1)==0) ? (iv(1.0)/(3.0*ell_j[j].v)) : (iv(-1.0)/(3.0*ell_j[j].v));
    }

    Jet I_psi_j[6], r_psi_j[6], W_fac_j[6]; iv r_psi_v[6];
    double C_ab[6][NK2D]; std::memset(C_ab, 0, sizeof(C_ab));
    for (int k : {1,3,5}) {
        iv Ip = C_re[k][0], ek = ell_j[k].v;
        I_psi_j[k] = Jet(Ip, c_jq[k][0]*Ip+CVT_re[k][0][0], c_jq[k][1]*Ip+CVT_re[k][1][0], c_jq[k][2]*Ip+CVT_re[k][2][0]);
        iv rv = Ip / ek;
        iv rg0 = (CVT_re[k][0][0] - (VT_re[k][0][0]/ek)*Ip)/ek;
        iv rg1 = (CVT_re[k][1][0] - (VT_re[k][1][0]/ek)*Ip)/ek;
        iv rg2 = (CVT_re[k][2][0] - (VT_re[k][2][0]/ek)*Ip)/ek;
        r_psi_j[k] = Jet(rv, rg0, rg1, rg2);
        r_psi_v[k] = rv;
        W_fac_j[k] = Jet(iv(1.0)) + r_psi_j[k];
        for (int a=0; a<nk; ++a) {
            double sab = 0.0;
            for (const auto& rec : cell_W_list[k][a]) sab += (rec.pm_box - rv).abs_hi() * rec.cw_abs;
            C_ab[k][a] = sab;
        }
    }

    iv S2_A[3], S2_B[6][3];
    eval_K2D_term2(th, t_ext, alps, H_v, ca_v, r_psi_v, W_m0, W_m1, W_ab, C_m0, C_m1, C_ab, grid_k, nk, S2_A, S2_B);

    auto parseval_E = [&](const iv& l2, const iv re_m[MAX_M+1], const iv im_m[MAX_M+1]) -> double {
        iv s = 0.5*sq_iv(re_m[0]);
        for (int m=1; m<=M; ++m) s = s + (sq_iv(re_m[m]) + sq_iv(im_m[m]));
        iv raw = PI_IV*l2 - s;
        if (!raw.is_finite()) return std::numeric_limits<double>::infinity();
        return std::max(0.0, raw.hi);
    };

    // Per-arc phase-centered Parseval tail norms (eliminates m*mu_j wrapping completely!)
    double rEw[6], rEvt[6][3];
    for (int j=0; j<6; ++j) {
        rEw[j] = sqrt_nonneg(iv(parseval_E(L2_w[j], W0_re[j], W0_im[j]))).hi;
        for (int q=0; q<3; ++q)
            rEvt[j][q] = sqrt_nonneg(iv(parseval_E(L2_vt[j][q], VT0_re[j][q], VT0_im[j][q]))).hi;
    }

    iv F_re[MAX_M+1], F_im[MAX_M+1], l2F(0.0);
    double rF_tri = 0.0;
    for (int j=0; j<6; ++j) {
        l2F = l2F + sq_iv(H_v[j])*L2_w[j];
        rF_tri += H_v[j].abs_hi() * rEw[j];
    }
    for (int m=0; m<=M; ++m) {
        iv sr(0.0), si(0.0);
        for (int j=0; j<6; ++j) { sr = sr + H_v[j]*W_re[j][m]; si = si + H_v[j]*W_im[j][m]; }
        F_re[m]=sr; F_im[m]=si;
    }
    double EF = std::min(parseval_E(l2F, F_re, F_im), rF_tri * rF_tri);

    iv FV_re[3][MAX_M+1], FV_im[3][MAX_M+1]; double EFV[3];
    for (int q=0; q<3; ++q) {
        iv l2fv(0.0);
        double rFV_tri = 0.0;
        for (int j=0; j<6; ++j) {
            iv pw = H_g[j][q] + H_v[j]*c_jq[j][q], pvt = H_v[j];
            l2fv = l2fv + sq_iv(pw)*L2_w[j] + 2.0*pw*pvt*L2_wvt[j][q] + sq_iv(pvt)*L2_vt[j][q];
            iv fj0_re[MAX_M+1], fj0_im[MAX_M+1];
            for (int m=0; m<=M; ++m) {
                fj0_re[m] = pw*W0_re[j][m] + pvt*VT0_re[j][q][m];
                fj0_im[m] = pw*W0_im[j][m] + pvt*VT0_im[j][q][m];
                FV_re[q][m] = FV_re[q][m] + pw*W_re[j][m] + pvt*VT_re[j][q][m];
                FV_im[q][m] = FV_im[q][m] + pw*W_im[j][m] + pvt*VT_im[j][q][m];
            }
            iv l2j = sq_iv(pw)*L2_w[j] + 2.0*pw*pvt*L2_wvt[j][q] + sq_iv(pvt)*L2_vt[j][q];
            double tsum = pw.abs_hi()*rEw[j] + pvt.abs_hi()*rEvt[j][q];
            double ej = std::min(parseval_E(l2j, fj0_re, fj0_im), tsum * tsum);
            rFV_tri += sqrt_nonneg(iv(ej)).hi;
        }
        EFV[q] = std::min(parseval_E(l2fv, FV_re[q], FV_im[q]), rFV_tri * rFV_tri);
    }

    iv A_re[MAX_M+1], A_im[MAX_M+1], l2A(0.0);
    double rA_tri = 0.0;
    for (int j=0; j<6; ++j) {
        l2A = l2A + sq_iv(ca_v[j])*L2_w[j];
        rA_tri += ca_v[j].abs_hi() * rEw[j];
    }
    for (int m=0; m<=M; ++m) {
        iv sr(0.0), si(0.0);
        for (int j=0; j<6; ++j) { sr = sr + ca_v[j]*W_re[j][m]; si = si + ca_v[j]*W_im[j][m]; }
        A_re[m]=sr; A_im[m]=si;
    }
    double EA = std::min(parseval_E(l2A, A_re, A_im), rA_tri * rA_tri);

    iv AV_re[3][MAX_M+1], AV_im[3][MAX_M+1]; double EAV[3];
    for (int q=0; q<3; ++q) {
        iv l2av(0.0);
        double rAV_tri = 0.0;
        for (int j=0; j<6; ++j) {
            iv pvt = ca_v[j], pw = -ca_v[j] * (VT_re[j][q][0] / ell_j[j].v);
            l2av = l2av + sq_iv(pw)*L2_w[j] + 2.0*pw*pvt*L2_wvt[j][q] + sq_iv(pvt)*L2_vt[j][q];
            iv aj0_re[MAX_M+1], aj0_im[MAX_M+1];
            for (int m=0; m<=M; ++m) {
                aj0_re[m] = pw*W0_re[j][m] + pvt*VT0_re[j][q][m];
                aj0_im[m] = pw*W0_im[j][m] + pvt*VT0_im[j][q][m];
                AV_re[q][m] = AV_re[q][m] + pw*W_re[j][m] + pvt*VT_re[j][q][m];
                AV_im[q][m] = AV_im[q][m] + pw*W_im[j][m] + pvt*VT_im[j][q][m];
            }
            iv l2j = sq_iv(pw)*L2_w[j] + 2.0*pw*pvt*L2_wvt[j][q] + sq_iv(pvt)*L2_vt[j][q];
            double tsum = pw.abs_hi()*rEw[j] + pvt.abs_hi()*rEvt[j][q];
            double ej = std::min(parseval_E(l2j, aj0_re, aj0_im), tsum * tsum);
            rAV_tri += sqrt_nonneg(iv(ej)).hi;
        }
        EAV[q] = std::min(parseval_E(l2av, AV_re[q], AV_im[q]), rAV_tri * rAV_tri);
    }

    auto combine = [&](double sgn, const iv G_re[MAX_M+1], const iv G_im[MAX_M+1],
                       const iv GV_re[3][MAX_M+1], const iv GV_im[3][MAX_M+1],
                       double EG, const double EGV[3], const iv S2_vec[3], const iv& pt_val) -> Jet {
        iv g[3];
        for (int q=0; q<3; ++q) {
            iv s1(0.0);
            for (int m=1; m<=M; ++m) {
                s1 = s1 + ((FV_re[q][m]*G_re[m] + FV_im[q][m]*G_im[m]) + (F_re[m]*GV_re[q][m] + F_im[m]*GV_im[q][m])) / (double)m;
            }
            double t1 = ((sqrt_nonneg(iv(EFV[q])*iv(EG)) + sqrt_nonneg(iv(EF)*iv(EGV[q]))) / (PI_IV * (double)(M + 1))).hi;
            g[q] = sgn * (s1 / PI_IV + iv::raw(t1, t1) + S2_vec[q]);
        }
        double rad = g[0].abs_hi()*r0 + g[1].abs_hi()*r2 + g[2].abs_hi()*r4;
        return Jet(pt_val + iv::raw(rad, rad), g[0], g[1], g[2]);
    };

    Jet U_diff_0_j = combine(-1.0, A_re, A_im, AV_re, AV_im, EA, EAV, S2_A, pt_ref.U_diff_0);

    Jet L0_j[6];
    for (int k : {1,3,5}) {
        iv rv = r_psi_j[k].v;
        iv rg[3] = {r_psi_j[k].g0, r_psi_j[k].g1, r_psi_j[k].g2};
        iv B_re[MAX_M+1], B_im[MAX_M+1], B0_re[MAX_M+1], B0_im[MAX_M+1];
        iv BV_re[3][MAX_M+1], BV_im[3][MAX_M+1], BV0_re[MAX_M+1], BV0_im[MAX_M+1];
        for (int m=0; m<=M; ++m) {
            B_re[m]=C_re[k][m]-rv*W_re[k][m]; B_im[m]=C_im[k][m]-rv*W_im[k][m];
            B0_re[m]=C0_re[k][m]-rv*W0_re[k][m]; B0_im[m]=C0_im[k][m]-rv*W0_im[k][m];
        }
        iv l2B = L2_c[k] - 2.0*rv*I_pw2[k] + sq_iv(rv)*L2_w[k];
        double EB = std::min(parseval_E(l2B, B_re, B_im), parseval_E(l2B, B0_re, B0_im));
        double EBV[3];
        iv rt_b = sqrt_nonneg(iv(l2B.is_finite() ? std::max(0.0, l2B.hi) : std::numeric_limits<double>::infinity()));
        for (int q=0; q<3; ++q) {
            for (int m=0; m<=M; ++m) {
                BV_re[q][m] = c_jq[k][q]*B_re[m] + CVT_re[k][q][m] - rv*VT_re[k][q][m] - rg[q]*W_re[k][m];
                BV_im[q][m] = c_jq[k][q]*B_im[m] + CVT_im[k][q][m] - rv*VT_im[k][q][m] - rg[q]*W_im[k][m];
                BV0_re[m] = c_jq[k][q]*B0_re[m] + CVT0_re[k][q][m] - rv*VT0_re[k][q][m] - rg[q]*W0_re[k][m];
                BV0_im[m] = c_jq[k][q]*B0_im[m] + CVT0_im[k][q][m] - rv*VT0_im[k][q][m] - rg[q]*W0_im[k][m];
            }
            iv l2p = L2_cvt[k][q] + sq_iv(rv)*L2_vt[k][q] + sq_iv(rg[q])*L2_w[k]
                     - 2.0*rv*I_pvt2[k][q] - 2.0*rg[q]*I_w_cvt[k][q] + 2.0*rv*rg[q]*L2_wvt[k][q];
            iv rt_p = sqrt_nonneg(iv(l2p.is_finite() ? std::max(0.0, l2p.hi) : std::numeric_limits<double>::infinity()));
            iv l2bv = sq_iv(c_jq[k][q].abs_hi()*rt_b + rt_p);
            EBV[q] = std::min(parseval_E(l2bv, BV_re[q], BV_im[q]), parseval_E(l2bv, BV0_re, BV0_im));
        }
        L0_j[k] = combine(1.0, B_re, B_im, BV_re, BV_im, EB, EBV, S2_B[k], pt_ref.L0[k]);
    }

    // Ultra-tight ux_m, uy_m and Lx, Ly via e^{i(mu_j + rot)} centered form!
    Jet ux_m[6], uy_m[6];
    for (int j=0; j<6; ++j) {
        Jet phi_j = 0.5*(t_ext[j] + t_ext[j+1]) + rot_j;
        Jet cp = cos_jet(phi_j), sp = sin_jet(phi_j);
        iv ej = ell_j[j].v;
        Jet q_re(iv(1.0) + Z_re[j]/ej,
                 (ZT_re[j][0] - (VT_re[j][0][0]/ej)*Z_re[j])/ej,
                 (ZT_re[j][1] - (VT_re[j][1][0]/ej)*Z_re[j])/ej,
                 (ZT_re[j][2] - (VT_re[j][2][0]/ej)*Z_re[j])/ej);
        Jet q_im(Z_im[j]/ej,
                 (ZT_im[j][0] - (VT_re[j][0][0]/ej)*Z_im[j])/ej,
                 (ZT_im[j][1] - (VT_re[j][1][0]/ej)*Z_im[j])/ej,
                 (ZT_im[j][2] - (VT_re[j][2][0]/ej)*Z_im[j])/ej);
        ux_m[j] = Vx_j[j] + 0.5*tx[j]*ell_j[j] - 2.0*(cp*q_re - sp*q_im);
        uy_m[j] = Vy_j[j] + 0.5*ty[j]*ell_j[j] - 2.0*(sp*q_re + cp*q_im);
    }
    Jet U_diff_x_j = (ux_m[0]+ux_m[2]+ux_m[4]-ux_m[1]-ux_m[3]-ux_m[5]) / 3.0;
    Jet U_diff_y_j = (uy_m[0]+uy_m[2]+uy_m[4]-uy_m[1]-uy_m[3]-uy_m[5]) / 3.0;
    Jet D_inv_j = (Jet(iv(1.0))/ell_j[0] + Jet(iv(1.0))/ell_j[2] + Jet(iv(1.0))/ell_j[4]
                  -Jet(iv(1.0))/ell_j[1] - Jet(iv(1.0))/ell_j[3] - Jet(iv(1.0))/ell_j[5]) / 3.0;

    Jet Lx_j[6], Ly_j[6];
    for (int k : {1,3,5}) {
        Jet phi_k = 0.5*(t_ext[k] + t_ext[k+1]) + rot_j;
        Jet cp = cos_jet(phi_k), sp = sin_jet(phi_k);
        iv rv = r_psi_j[k].v;
        iv rg[3] = {r_psi_j[k].g0, r_psi_j[k].g1, r_psi_j[k].g2};
        iv bzr = BZ_re[k] - rv*Z_re[k], bzi = BZ_im[k] - rv*Z_im[k];
        Jet bzr_j(bzr,
                  c_jq[k][0]*bzr + BZT_re[k][0] - rv*ZT_re[k][0] - rg[0]*Z_re[k],
                  c_jq[k][1]*bzr + BZT_re[k][1] - rv*ZT_re[k][1] - rg[1]*Z_re[k],
                  c_jq[k][2]*bzr + BZT_re[k][2] - rv*ZT_re[k][2] - rg[2]*Z_re[k]);
        Jet bzi_j(bzi,
                  c_jq[k][0]*bzi + BZT_im[k][0] - rv*ZT_im[k][0] - rg[0]*Z_im[k],
                  c_jq[k][1]*bzi + BZT_im[k][1] - rv*ZT_im[k][1] - rg[1]*Z_im[k],
                  c_jq[k][2]*bzi + BZT_im[k][2] - rv*ZT_im[k][2] - rg[2]*Z_im[k]);
        Lx_j[k] = (-tx[k])*(I_psi_s[k] - 0.5*I_psi_j[k]*ell_j[k]) + 2.0*(cp*bzr_j - sp*bzi_j);
        Ly_j[k] = (-ty[k])*(I_psi_s[k] - 0.5*I_psi_j[k]*ell_j[k]) + 2.0*(sp*bzr_j + cp*bzi_j);
    }

    iv a1 = alphas_w[0], a3 = alphas_w[1], a5 = alphas_w[2];
    Jet L0_tot = a1*L0_j[1] + a3*L0_j[3] + a5*L0_j[5];
    Jet Lx_tot = a1*Lx_j[1] + a3*Lx_j[3] + a5*Lx_j[5];
    Jet Ly_tot = a1*Ly_j[1] + a3*Ly_j[3] + a5*Ly_j[5];
    Jet W_tot  = a1*W_fac_j[1] + a3*W_fac_j[3] + a5*W_fac_j[5];
    Jet G0_j = L0_tot/W_tot, Gx_j = Lx_tot/W_tot, Gy_j = Ly_tot/W_tot;
    Jet F0_j = G0_j - U_diff_0_j/D_inv_j;
    Jet Fx_j = Gx_j - U_diff_x_j/D_inv_j;
    Jet Fy_j = Gy_j - U_diff_y_j/D_inv_j;
    for (int m=0; m<6; ++m) {
        out.Gb[m]  = G0_j - Gx_j*Vx_j[m] - Gy_j*Vy_j[m];
        out.Phi[m] = F0_j - Fx_j*Vx_j[m] - Fy_j*Vy_j[m] + lam*(Jet(T_hi) - T_j);
    }
    double diam_hi = 0.0;
    for (int a=0; a<6; ++a)
        for (int b=a+1; b<6; ++b)
            diam_hi = strict_max_ub(diam_hi, sqrt_nonneg(sq_iv(Vx_j[a].v-Vx_j[b].v) + sq_iv(Vy_j[a].v-Vy_j[b].v)).hi);
    double u_osc_hi = std::isfinite(diam_hi) ? (iv(C_OSC_UPPER) * 2.0 * iv(diam_hi)).hi : std::numeric_limits<double>::infinity();
    iv sum_FA(0.0);
    for (int m=1; m<=M; ++m) sum_FA = sum_FA + (F_re[m]*A_re[m] + F_im[m]*A_im[m]) / (double)m;
    double tail_FA = (sqrt_nonneg(iv(EF)*iv(EA)) / (PI_IV * (double)(M + 1))).hi;
    iv U0_0th = -sum_FA / PI_IV + iv::raw(tail_FA, tail_FA);
    double u_0th_hi = -1e9;
    bool all_u0_fin = true;
    for (int m=0; m<6; ++m) {
        double um = (U0_0th - U_diff_x_j.v*Vx_j[m].v - U_diff_y_j.v*Vy_j[m].v).hi;
        if (!std::isfinite(um)) { all_u0_fin = false; break; }
        if (um > u_0th_hi) u_0th_hi = um;
    }
    double u_hi = (all_u0_fin && std::isfinite(u_0th_hi))
                  ? (std::isfinite(u_osc_hi) ? std::min(u_osc_hi, u_0th_hi) : u_0th_hi)
                  : u_osc_hi;
    double dinv_lo = D_inv_j.v.lo();
    out.Gunw_hi = (std::isfinite(u_hi) && std::isfinite(dinv_lo) && dinv_lo > 0.0)
                  ? (iv(u_hi) / iv(dinv_lo)).hi
                  : std::numeric_limits<double>::infinity();
    out.ok = true;
    return out;
}

// ============================================================================
// 6. Fast Untrusted Witness Picker + Exact Binary-Tree 3D Certifier
// ============================================================================
struct Box {
    double a0, b0, a2, b2, a4, b4; // exact binary dyadics!
};

inline void pick_witness_from_pt(const PtResult& pt, double m0, double m2, double m4, double T_hi,
                                 iv alp_out[3], iv& lam_out) {
    // Find best nonnegative (a1, a3, a5) maximizing min_{m=0..5} (F0 - Fx*Vx[m] - Fy*Vy[m])!
    double ux_d = pt.U_diff_x.mid() / pt.D_inv.mid();
    double uy_d = pt.U_diff_y.mid() / pt.D_inv.mid();
    double u0_d = pt.U_diff_0.mid() / pt.D_inv.mid();
    double L0[3], Lx[3], Ly[3], W[3], cx[3], cy[3];
    int ks[3] = {1, 3, 5};
    for (int i = 0; i < 3; ++i) {
        int k = ks[i];
        L0[i] = pt.L0[k].mid(); Lx[i] = pt.Lx[k].mid(); Ly[i] = pt.Ly[k].mid(); W[i] = pt.W_fac[k].mid();
        cx[i] = Lx[i] - W[i] * ux_d;
        cy[i] = Ly[i] - W[i] * uy_d;
    }
    double vx[6], vy[6];
    for (int m=0; m<6; ++m) { vx[m]=pt.Vx[m].mid(); vy[m]=pt.Vy[m].mid(); }

    auto eval_a = [&](double a0, double a1, double a2) -> double {
        double wt = a0*W[0] + a1*W[1] + a2*W[2];
        double f0 = (a0*L0[0] + a1*L0[1] + a2*L0[2])/wt - u0_d;
        double fx = (a0*Lx[0] + a1*Lx[1] + a2*Lx[2])/wt - ux_d;
        double fy = (a0*Ly[0] + a1*Ly[1] + a2*Ly[2])/wt - uy_d;
        double mv = 1e9;
        for (int m=0; m<6; ++m) mv = std::min(mv, f0 - fx*vx[m] - fy*vy[m]);
        return mv;
    };

    double best_v = -1e9, ba[3] = {1.0/3, 1.0/3, 1.0/3};
    auto try_a = [&](double a0, double a1, double a2) {
        if (a0 < 0 || a1 < 0 || a2 < 0) return;
        double s = a0 + a1 + a2; if (s < 1e-12) return;
        a0 /= s; a1 /= s; a2 /= s;
        double v = eval_a(a0, a1, a2);
        if (v > best_v) { best_v = v; ba[0]=a0; ba[1]=a1; ba[2]=a2; }
    };

    // 1. Exact zero-gradient candidate
    double det = cx[0]*(cy[1]-cy[2]) - cx[1]*(cy[0]-cy[2]) + cx[2]*(cy[0]-cy[1]);
    if (std::abs(det) > 1e-12) {
        try_a((cx[1]*cy[2]-cx[2]*cy[1])/det, (cx[2]*cy[0]-cx[0]*cy[2])/det, (cx[0]*cy[1]-cx[1]*cy[0])/det);
    }
    // 2. Coarse simplex search + local refinement (takes < 3 microseconds!)
    for (int i = 0; i <= 10; ++i)
        for (int j = 0; j <= 10 - i; ++j)
            try_a(i*0.1, j*0.1, (10 - i - j)*0.1);
    double step = 0.05;
    for (int it = 0; it < 6; ++it) {
        double c0=ba[0], c1=ba[1], c2=ba[2];
        for (int d0=-1; d0<=1; ++d0)
            for (int d1=-1; d1<=1; ++d1) {
                double n0 = c0 + d0*step, n1 = c1 + d1*step, n2 = 1.0 - n0 - n1;
                try_a(n0, n1, n2);
            }
        step *= 0.5;
    }

    int i0 = std::max(0, (int)std::llround(ba[0]*1000.0));
    int i1 = std::max(0, (int)std::llround(ba[1]*1000.0));
    int i2 = std::max(0, 1000 - i0 - i1);
    int tot = i0 + i1 + i2;
    if (tot <= 0) { alp_out[0]=iv(1.0)/3.0; alp_out[1]=iv(1.0)/3.0; alp_out[2]=iv(1.0)/3.0; }
    else { alp_out[0]=iv((double)i0)/(double)tot; alp_out[1]=iv((double)i1)/(double)tot; alp_out[2]=iv((double)i2)/(double)tot; }

    double T_m = pt.T.mid();
    if (best_v < 0.003 && T_m < T_hi + 0.01) {
        // Choose lam >= 0: at 3-fold peak optimal lam is 0.10; if T_m < T_hi and best_v < 0, boost lam!
        if (T_m < T_hi - 0.0005 && best_v < 0.0005) lam_out = iv(5.0) / 10.0;
        else lam_out = iv(1.0) / 10.0;
    } else {
        lam_out = iv(0.0);
    }
}

struct Counts {
    long long ord=0, dom=0, tprune=0, pass=0, splits=0;
};


struct SlabRes {
    iv T;
    iv Gb[6];
    iv L0[6], Lx[6], Ly[6], W_fac[6], Vx[6], Vy[6];
    double Gunw_hi;
    bool ok;
};


inline int slab_prevertices(const iv& d0, const iv& d2, const iv& d4, iv th[6], iv t_ext[7], iv alps[6]) {
    iv L0 = cos_iv(d0), L1 = cos_iv(d2), L2 = cos_iv(d4);
    iv arg2 = -(sq_iv(L0) + sq_iv(L1) - sq_iv(L2)) / (2.0 * L0 * L1);
    iv arg4 = -(sq_iv(L0) + sq_iv(L2) - sq_iv(L1)) / (2.0 * L0 * L2);
    if ((arg2.is_finite() && (arg2.lo() >= 1.0 || arg2.hi <= -1.0)) ||
        (arg4.is_finite() && (arg4.lo() >= 1.0 || arg4.hi <= -1.0))) return 1;
    if (!arg2.is_finite() || !arg4.is_finite() ||
        arg2.lo() <= -1.0 || arg2.hi >= 1.0 || arg4.lo() <= -1.0 || arg4.hi >= 1.0) return 2;
    iv m2 = acos_iv(arg2), m4 = TWO_PI_IV - acos_iv(arg4);
    th[0] = -d0; th[1] = d0; th[2] = m2 - d2; th[3] = m2 + d2; th[4] = m4 - d4; th[5] = m4 + d4;
    for (int j=0; j<6; ++j) t_ext[j] = th[j];
    t_ext[6] = TWO_PI_IV - d0;
    alps[0] = 2.0*d0; alps[1] = th[2] - th[1];
    alps[2] = 2.0*d2; alps[3] = th[4] - th[3];
    alps[4] = 2.0*d4; alps[5] = t_ext[6] - th[5];
    for (int j : {1, 3, 5}) {
        if (alps[j].is_finite() && alps[j].hi <= 0.0) return 1;
        if (!alps[j].is_finite() || alps[j].lo() <= 0.0) return 2;
    }
    return 0;
}

SlabRes eval_slab_box(const iv& d0b, const iv& d2b, const iv& d4b,
                      const iv alphas_w[3], int M, const std::vector<double>& grid) {
    SlabRes out; out.ok = false;
    iv th[6], t_ext[7], alps[6];
    if (slab_prevertices(d0b, d2b, d4b, th, t_ext, alps) != 0) return out;

    iv nx[6], ny[6], tx[6], ty[6];
    get_normals_tangents(nx, ny, tx, ty);
    iv rot = (2.0 * PI_IV) / 3.0 - (th[0]+th[1]+th[2]+th[3]+th[4]+th[5]) / 6.0;
    iv s_rot, c_rot; sincos_iv(rot, s_rot, c_rot);

    iv W_re[6][MAX_M+1], W_im[6][MAX_M+1], W0_re[6][MAX_M+1], W0_im[6][MAX_M+1];
    iv C_re[6][MAX_M+1], C_im[6][MAX_M+1], C0_re[6][MAX_M+1], C0_im[6][MAX_M+1];
    iv L2_w[6], L2_c[6], I_pw2[6], I_psi_s[6];
    iv Z_re[6], Z_im[6], BZ_re[6], BZ_im[6]; // phase-centered e^{i(theta - mu_j)} - 1 moments!
    int K = (int)grid.size() - 1;

    iv c2_43 = cbrt_nonneg(iv(16.0)); // 2^(4/3)

    for (int j = 0; j < 6; ++j) {
        const iv& aj = alps[j];
        bool is_b = (j & 1) == 1;
        if (!is_b && aj.hi <= 0.010) {
            // Exact analytic tiny-tip bound (valid down to aj = 0+!)
            iv dj_hi = 0.5 * iv(aj.hi);
            iv dj_23 = cbrt_nonneg(sq_iv(dj_hi));
            iv dj_53 = dj_hi * dj_23;
            iv w_max = c2_43 * dj_23;
            iv ell_hi_iv = iv(TIP_B_UPPER) * dj_53;
            iv ell_iv = iv::from_bounds(0.0, ell_hi_iv.hi);
            W_re[j][0] = ell_iv; W_im[j][0] = iv(0.0);
            W0_re[j][0] = ell_iv; W0_im[j][0] = iv(0.0);
            for (int m = 1; m <= M; ++m) {
                iv bm = iv::raw(ell_hi_iv.hi, ell_hi_iv.hi);
                W_re[j][m] = bm; W_im[j][m] = bm;
                W0_re[j][m] = bm; W0_im[j][m] = bm;
            }
            iv l2_hi = iv(aj.hi) * sq_iv(w_max);
            L2_w[j] = iv::from_bounds(0.0, l2_hi.hi);
            continue;
        }
        // Phase-centered integration around mu_j = 0.5*(t_ext[j] + t_ext[j+1])!
        double aj_mid = aj.mid();
        iv da_j = aj - iv(aj_mid);
        double da_up = da_j.abs_hi();
        iv mu_j = 0.5 * (t_ext[j] + t_ext[j+1]);
        iv rho = aj / aj_mid, rho2 = sq_iv(rho), rho3 = rho2*rho, rho4 = sq_iv(rho2);
        iv inv_am = inv_iv(iv(aj_mid));

        iv w0_re[MAX_M+1], w0_im[MAX_M+1], w1_re[MAX_M+1], w1_im[MAX_M+1];
        iv c0_re[MAX_M+1], c0_im[MAX_M+1], c1_re[MAX_M+1], c1_im[MAX_M+1];
        double err_w=0, err_w1=0, s2_w=0, err_c=0, err_c1=0, s2_c=0;
        iv s_arc(0.0);

        for (int r = 0; r < K; ++r) {
            double s0 = grid[r], s1 = grid[r+1];
            iv sm_iv = 0.5*(iv(s0)+iv(s1)), dsh_iv = 0.5*(iv(s1)-iv(s0));
            iv sb = iv::from_bounds(s0, s1);
            iv h = aj * dsh_iv, two_h = 2.0 * h, h2 = sq_iv(h), h3 = h2*h, h4 = sq_iv(h2);
            double hup = h.hi, c4_fac = TWO_FIFTHS_UP * hup*hup*hup*hup*hup;
            iv sm_c_iv = sm_iv - iv(0.5); iv sb_c = sb - iv(0.5);
            double s_c_up = sb_c.abs_hi(), s_c2_up = s_c_up * s_c_up;

            if (r == 0 || r == K - 1) {
                iv s13 = cbrt_nonneg(sb);
                iv oms13 = cbrt_nonneg(iv(1.0) - sb);
                iv sc1 = sinc_pos(0.5*aj*sb), sc2 = sinc_pos(0.5*aj*(iv(1.0)-sb));
                iv po(1.0);
                for (int k = 0; k < 6; ++k) {
                    if (k == j || k == (j+1)%6) continue;
                    int fwd = (k - j + 6) % 6; iv dv;
                    if (fwd == 2 || fwd == 3) {
                        iv gap(0.0); for (int t=0; t<fwd-1; ++t) gap = gap + alps[(j+1+t)%6];
                        dv = gap + aj*(iv(1.0)-sb);
                    } else {
                        int bwd = (j - k + 6) % 6;
                        iv gap(0.0); for (int t=0; t<bwd; ++t) gap = gap + alps[(k+t)%6];
                        dv = gap + aj*sb;
                    }
                    po = po * cbrt_nonneg(2.0 * abs_iv(sin_iv(0.5*dv)));
                }
                iv wb = cbrt_nonneg(sq_iv(aj))*s13*oms13*cbrt_nonneg(sc1*sc2)*po;
                iv cw = wb * two_h;
                W_re[j][0] = W_re[j][0] + cw;
                L2_w[j] = L2_w[j] + sq_iv(wb) * two_h;
                double aw = cw.abs_hi();
                err_w += aw; err_w1 += s_c_up * aw; s2_w += s_c2_up * aw;
                s_arc = s_arc + cw;
                continue;
            }
            Ser5 wm = w_only_ser5(j, sm_iv, alps), wb = w_only_ser5(j, sb, alps);
            if (!wb.c[4].is_finite()) return out;
            double ew_c = c4_fac * wb.c[4].abs_hi(); err_w += ew_c;
            iv two_h3_3 = (2.0 * h3) / 3.0;
            iv cell_w0 = two_h*wm.c[0] + two_h3_3*wm.c[2] + iv::raw(ew_c, ew_c);
            W_re[j][0] = W_re[j][0] + cell_w0;
            s2_w += s_c2_up * cell_w0.abs_hi();
            Ser5 w2m = wm*wm, w2b = wb*wb;
            double ew2 = c4_fac * w2b.c[4].abs_hi();
            L2_w[j] = L2_w[j] + two_h*w2m.c[0] + two_h3_3*w2m.c[2] + iv::raw(ew2, ew2);

            bool has_psi = false; Ser5 cwm, cwb;
            if (is_b) {
                iv pm_iv; double ps_d; psi_val_slope_iv(s0, s1, sm_iv, pm_iv, ps_d);
                has_psi = !(pm_iv.lo() == 0.0 && pm_iv.hi == 0.0 && ps_d == 0.0);
                if (has_psi) {
                    iv dp = iv(ps_d) / aj;
                    iv pm_box = intersect(pm_iv + iv::raw(std::abs(ps_d)*dsh_iv.hi, std::abs(ps_d)*dsh_iv.hi), iv::from_bounds(0.0, 1.0));
                    Ser5 pms(pm_iv, dp), pbs(pm_box, dp);
                    cwm = pms * wm; cwb = pbs * wb;
                    double ec_c = c4_fac * cwb.c[4].abs_hi(); err_c += ec_c;
                    iv cell_c0 = two_h*cwm.c[0] + two_h3_3*cwm.c[2] + iv::raw(ec_c, ec_c);
                    C_re[j][0] = C_re[j][0] + cell_c0;
                    s2_c += s_c2_up * cell_c0.abs_hi();
                    Ser5 c2m = cwm*cwm, c2b = cwb*cwb;
                    double ec2 = c4_fac * c2b.c[4].abs_hi();
                    L2_c[j] = L2_c[j] + two_h*c2m.c[0] + two_h3_3*c2m.c[2] + iv::raw(ec2, ec2);
                    Ser5 pw2m = pms*w2m, pw2b = pbs*w2b;
                    double epw = c4_fac * pw2b.c[4].abs_hi();
                    I_pw2[j] = I_pw2[j] + two_h*pw2m.c[0] + two_h3_3*pw2m.c[2] + iv::raw(epw, epw);
                    iv smid = s_arc + (h*wm.c[0] - 0.5*h2*wm.c[1] + (h3/3.0)*wm.c[2] - 0.25*h4*wm.c[3] + iv::raw(ew_c, ew_c));
                    Ser5 pm_s = cwm * integral_ser5(wm, smid);
                    Ser5 pb_s = cwb * integral_ser5(wb, hull(s_arc, s_arc + cell_w0));
                    double eps_c = c4_fac * pb_s.c[4].abs_hi();
                    I_psi_s[j] = I_psi_s[j] + two_h*pm_s.c[0] + two_h3_3*pm_s.c[2] + iv::raw(eps_c, eps_c);
                }
            }
            s_arc = s_arc + cell_w0;

            iv hp = iv(aj_mid) * dsh_iv; double hp_up = hp.hi;
            iv hp2 = sq_iv(hp), hp3 = hp2*hp, hp4 = sq_iv(hp2);
            double c4_hp = TWO_FIFTHS_UP * hp_up*hp_up*hp_up*hp_up*hp_up;
            iv tm_p = iv(aj_mid) * sm_c_iv;
            iv s1_p, c1_p, sh1_p, ch1_p;
            sincos_iv(tm_p, s1_p, c1_p); sincos_iv(hp, sh1_p, ch1_p);
            iv ca(1.0), sa(0.0), shm(0.0), chm(1.0);
            auto zc = [&](const Ser5& sm_s, const Ser5& sb_s, iv a[4], iv b[4], double& e1_acc) {
                a[0]=rho*sm_s.c[0]; a[1]=rho2*sm_s.c[1]; a[2]=rho3*sm_s.c[2]; a[3]=rho4*sm_s.c[3];
                b[0]=sm_c_iv*a[0]; b[1]=sm_c_iv*a[1]+a[0]*inv_am; b[2]=sm_c_iv*a[2]+a[1]*inv_am; b[3]=sm_c_iv*a[3]+a[2]*inv_am;
                e1_acc += c4_hp * ((sb_c*rho*rho4*sb_s.c[4]).abs_hi() + (rho4*sb_s.c[3]*inv_am).abs_hi());
            };
            iv wa[4], wb_c[4], c_a[4], c_b[4];
            zc(wm, wb, wa, wb_c, err_w1);
            if (has_psi) zc(cwm, cwb, c_a, c_b, err_c1);
            for (int m = 1; m <= M; ++m) {
                iv nca = ca*c1_p - sa*s1_p, nsa = sa*c1_p + ca*s1_p; ca = nca; sa = nsa;
                iv nch = chm*ch1_p - shm*sh1_p, nsh = shm*ch1_p + chm*sh1_p; chm = nch; shm = nsh;
                iv I0, I1, I2, I3;
                filon_kernels_sc(m, hp, hp2, hp3, hp4, hp_up, shm, chm, I0, I1, I2, I3);
                iv rw = wa[0]*I0 + wa[2]*I2, iw = wa[1]*I1 + wa[3]*I3;
                w0_re[m] = w0_re[m] + (rw*ca - iw*sa); w0_im[m] = w0_im[m] + (rw*sa + iw*ca);
                iv rw1 = wb_c[0]*I0 + wb_c[2]*I2, iw1 = wb_c[1]*I1 + wb_c[3]*I3;
                w1_re[m] = w1_re[m] + (rw1*ca - iw1*sa); w1_im[m] = w1_im[m] + (rw1*sa + iw1*ca);
                if (has_psi) {
                    iv rc = c_a[0]*I0 + c_a[2]*I2, ic = c_a[1]*I1 + c_a[3]*I3;
                    c0_re[m] = c0_re[m] + (rc*ca - ic*sa); c0_im[m] = c0_im[m] + (rc*sa + ic*ca);
                    iv rc1 = c_b[0]*I0 + c_b[2]*I2, ic1 = c_b[1]*I1 + c_b[3]*I3;
                    c1_re[m] = c1_re[m] + (rc1*ca - ic1*sa); c1_im[m] = c1_im[m] + (rc1*sa + ic1*ca);
                }
            }
        }
        W0_re[j][0] = W_re[j][0]; W0_im[j][0] = iv(0.0);
        if (is_b) { C0_re[j][0] = C_re[j][0]; C0_im[j][0] = iv(0.0); }
        iv ew=iv::raw(err_w,err_w), ew1=iv::raw(err_w1,err_w1), ec=iv::raw(err_c,err_c), ec1=iv::raw(err_c1,err_c1);
        for (int m = 1; m <= M; ++m) {
            iv ang = (double)m * mu_j, sm_a, cm; sincos_iv(ang, sm_a, cm);
            iv m_da = (double)m * da_j;
            double hm2 = 0.5 * (double)(m*m) * (da_up*da_up);
            iv e2w = iv::raw(hm2*s2_w, hm2*s2_w);
            iv tr = w0_re[m] - m_da*(w1_im[m]+ew1) + ew + e2w;
            iv ti = w0_im[m] + m_da*(w1_re[m]+ew1) + ew + e2w;
            W0_re[j][m] = tr; W0_im[j][m] = ti;
            W_re[j][m] = tr*cm - ti*sm_a; W_im[j][m] = tr*sm_a + ti*cm;
            if (is_b) {
                iv e2c = iv::raw(hm2*s2_c, hm2*s2_c);
                iv trc = c0_re[m] - m_da*(c1_im[m]+ec1) + ec + e2c;
                iv tic = c0_im[m] + m_da*(c1_re[m]+ec1) + ec + e2c;
                C0_re[j][m] = trc; C0_im[j][m] = tic;
                C_re[j][m] = trc*cm - tic*sm_a; C_im[j][m] = trc*sm_a + tic*cm;
            }
        }
    }

    iv ell[6]; for (int j=0; j<6; ++j) ell[j] = W_re[j][0];
    out.T = (ell[1]+ell[3]+ell[5]-ell[0]-ell[2]-ell[4]) /
            (ell[0]+ell[1]+ell[2]+ell[3]+ell[4]+ell[5]);
    static const double W_CEN[6] = {-5.0, -3.0, -1.0, 1.0, 3.0, 5.0};
    iv s3_12 = sqrt_nonneg(iv(3.0)) / 12.0;
    iv H[6];
    for (int j = 0; j < 6; ++j) {
        iv vx(0.0), vy(0.0);
        for (int r = 0; r < 6; ++r) {
            int k = (j + r) % 6; iv w = iv(W_CEN[r]) / 12.0;
            vx = vx + (w * tx[k]) * ell[k]; vy = vy + (w * ty[k]) * ell[k];
        }
        out.Vx[j] = vx; out.Vy[j] = vy;
        H[j] = s3_12 * (2.0*ell[(j+1)%6] + ell[(j+2)%6] + ell[(j+4)%6] + 2.0*ell[(j+5)%6]);
    }
    auto parseval_E = [&](const iv& l2, const iv re_m[MAX_M+1], const iv im_m[MAX_M+1]) -> double {
        iv s = 0.5*sq_iv(re_m[0]);
        for (int m=1; m<=M; ++m) s = s + (sq_iv(re_m[m]) + sq_iv(im_m[m]));
        iv raw = PI_IV*l2 - s;
        if (!raw.is_finite()) return std::numeric_limits<double>::infinity();
        return std::max(0.0, raw.hi);
    };
    double rEw[6];
    for (int j=0; j<6; ++j) {
        if ((j&1)==0 && alps[j].hi <= 0.010) rEw[j] = sqrt_nonneg(PI_IV * L2_w[j]).hi;
        else rEw[j] = sqrt_nonneg(iv(parseval_E(L2_w[j], W0_re[j], W0_im[j]))).hi;
    }
    iv F_re[MAX_M+1], F_im[MAX_M+1], l2F(0.0); double rF_tri = 0.0;
    for (int j=0; j<6; ++j) { l2F = l2F + sq_iv(H[j])*L2_w[j]; rF_tri += H[j].abs_hi()*rEw[j]; }
    for (int m=0; m<=M; ++m) {
        iv sr(0.0), si(0.0);
        for (int j=0; j<6; ++j) { sr = sr + H[j]*W_re[j][m]; si = si + H[j]*W_im[j][m]; }
        F_re[m] = sr; F_im[m] = si;
    }
    double EF = std::min(parseval_E(l2F, F_re, F_im), rF_tri*rF_tri);

    for (int k : {1, 3, 5}) {
        iv I_psi = C_re[k][0], rv = I_psi / ell[k];
        out.W_fac[k] = iv(1.0) + rv;
        iv B_re[MAX_M+1], B_im[MAX_M+1], B0_re[MAX_M+1], B0_im[MAX_M+1];
        for (int m=0; m<=M; ++m) {
            B_re[m] = C_re[k][m] - rv*W_re[k][m]; B_im[m] = C_im[k][m] - rv*W_im[k][m];
            B0_re[m] = C0_re[k][m] - rv*W0_re[k][m]; B0_im[m] = C0_im[k][m] - rv*W0_im[k][m];
        }
        iv l2B = L2_c[k] - 2.0*rv*I_pw2[k] + sq_iv(rv)*L2_w[k];
        double EB = std::min(parseval_E(l2B, B_re, B_im), parseval_E(l2B, B0_re, B0_im));
        iv sum_FB(0.0);
        for (int m=1; m<=M; ++m) sum_FB = sum_FB + (F_re[m]*B_re[m] + F_im[m]*B_im[m]) / (double)m;
        double tail_FB = (sqrt_nonneg(iv(EF)*iv(EB)) / (PI_IV * (double)(M + 1))).hi;
        out.L0[k] = sum_FB / PI_IV + iv::raw(tail_FB, tail_FB);
        out.Lx[k] = -tx[k]*(I_psi_s[k] - 0.5*I_psi*ell[k]) + 2.0*(c_rot*B_re[1] - s_rot*B_im[1]);
        out.Ly[k] = -ty[k]*(I_psi_s[k] - 0.5*I_psi*ell[k]) + 2.0*(s_rot*B_re[1] + c_rot*B_im[1]);
    }
    iv a1 = alphas_w[0], a3 = alphas_w[1], a5 = alphas_w[2];
    iv W_tot = a1*out.W_fac[1] + a3*out.W_fac[3] + a5*out.W_fac[5];
    iv G0 = (a1*out.L0[1] + a3*out.L0[3] + a5*out.L0[5]) / W_tot;
    iv Gx = (a1*out.Lx[1] + a3*out.Lx[3] + a5*out.Lx[5]) / W_tot;
    iv Gy = (a1*out.Ly[1] + a3*out.Ly[3] + a5*out.Ly[5]) / W_tot;
    for (int m=0; m<6; ++m) out.Gb[m] = G0 - Gx*out.Vx[m] - Gy*out.Vy[m];

    // Rigorous upper bound on Gamma_unw = (u_tip - u_broad) / D_inv <= (2 * C_osc * diam) / D_inv_lo!
    double diam_hi = 0.0;
    for (int a=0; a<6; ++a)
        for (int b=a+1; b<6; ++b)
            diam_hi = strict_max_ub(diam_hi, sqrt_nonneg(sq_iv(out.Vx[a]-out.Vx[b]) + sq_iv(out.Vy[a]-out.Vy[b])).hi);
    // D_inv >= (1/(3*ell0_hi)) - (1/3)*(1/ell1_lo + 1/ell3_lo + 1/ell5_lo)
    double ell0_hi = ell[0].hi;
    if (!std::isfinite(ell0_hi) || ell0_hi <= 0.0) return out;
    iv d_inv_lb = iv(1.0)/(3.0*iv(ell0_hi)) - (inv_iv(ell[1]) + inv_iv(ell[3]) + inv_iv(ell[5])) / 3.0;
    if (!std::isfinite(diam_hi) || !d_inv_lb.is_finite() || d_inv_lb.lo() <= 0.0) {
        out.Gunw_hi = std::numeric_limits<double>::infinity();
    } else {
        out.Gunw_hi = ((iv(C_OSC_UPPER) * 2.0 * iv(diam_hi)) / iv(d_inv_lb.lo())).hi;
    }
    out.ok = true;
    return out;
}

inline void pick_slab_alp(const SlabRes& sr, iv alp_out[3]) {
    double L0[3], Lx[3], Ly[3], W[3];
    int ks[3] = {1, 3, 5};
    for (int i=0; i<3; ++i) {
        int k = ks[i]; L0[i]=sr.L0[k].mid(); Lx[i]=sr.Lx[k].mid(); Ly[i]=sr.Ly[k].mid(); W[i]=sr.W_fac[k].mid();
    }
    double vx[6], vy[6]; for (int m=0; m<6; ++m) { vx[m]=sr.Vx[m].mid(); vy[m]=sr.Vy[m].mid(); }
    auto eval_a = [&](double a0, double a1, double a2) -> double {
        double wt = a0*W[0]+a1*W[1]+a2*W[2];
        double g0 = (a0*L0[0]+a1*L0[1]+a2*L0[2])/wt;
        double gx = (a0*Lx[0]+a1*Lx[1]+a2*Lx[2])/wt;
        double gy = (a0*Ly[0]+a1*Ly[1]+a2*Ly[2])/wt;
        double mv = 1e9; for (int m=0; m<6; ++m) mv = std::min(mv, g0 - gx*vx[m] - gy*vy[m]);
        return mv;
    };
    double best_v = -1e9, ba[3] = {1.0/3, 1.0/3, 1.0/3};
    auto try_a = [&](double a0, double a1, double a2) {
        if (a0<0||a1<0||a2<0) return; double s=a0+a1+a2; if (s<1e-12) return;
        a0/=s; a1/=s; a2/=s; double v=eval_a(a0,a1,a2);
        if (v>best_v) { best_v=v; ba[0]=a0; ba[1]=a1; ba[2]=a2; }
    };
    double det = Lx[0]*(Ly[1]-Ly[2]) - Lx[1]*(Ly[0]-Ly[2]) + Lx[2]*(Ly[0]-Ly[1]);
    if (std::abs(det) > 1e-12)
        try_a((Lx[1]*Ly[2]-Lx[2]*Ly[1])/det, (Lx[2]*Ly[0]-Lx[0]*Ly[2])/det, (Lx[0]*Ly[1]-Lx[1]*Ly[0])/det);
    for (int i=0; i<=10; ++i) for (int j=0; j<=10-i; ++j) try_a(i*0.1, j*0.1, (10-i-j)*0.1);
    int i0=std::max(0,(int)std::llround(ba[0]*1000.0)), i1=std::max(0,(int)std::llround(ba[1]*1000.0)), i2=std::max(0,1000-i0-i1);
    int tot=i0+i1+i2;
    alp_out[0]=iv((double)i0)/(double)tot; alp_out[1]=iv((double)i1)/(double)tot; alp_out[2]=iv((double)i2)/(double)tot;
}




// ============================================================================
// 7. Centered-Form Tiny-Tip Slab Certifier (Cases A, B, C covering d0 in (0, 0.004])
// ============================================================================
inline int slab_jet_prevertices(const iv& d0, const iv& d2, const iv& d4,
                                const bool active_q[3],
                                Jet th[6], Jet t_ext[7], Jet alps[6]) {
    iv L0 = cos_iv(d0), L1 = cos_iv(d2), L2 = cos_iv(d4);
    iv arg2 = -(sq_iv(L0) + sq_iv(L1) - sq_iv(L2)) / (2.0 * L0 * L1);
    iv arg4 = -(sq_iv(L0) + sq_iv(L2) - sq_iv(L1)) / (2.0 * L0 * L2);
    if ((arg2.is_finite() && (arg2.lo() >= 1.0 || arg2.hi <= -1.0)) ||
        (arg4.is_finite() && (arg4.lo() >= 1.0 || arg4.hi <= -1.0))) return 1;
    if (!arg2.is_finite() || !arg4.is_finite() ||
        arg2.lo() <= -1.0 || arg2.hi >= 1.0 || arg4.lo() <= -1.0 || arg4.hi >= 1.0) return 2;

    Jet d0j(d0, active_q[0]?iv(1.0):iv(0.0), iv(0.0), iv(0.0));
    Jet d2j(d2, iv(0.0), active_q[1]?iv(1.0):iv(0.0), iv(0.0));
    Jet d4j(d4, iv(0.0), iv(0.0), active_q[2]?iv(1.0):iv(0.0));
    Jet L0j = cos_jet(d0j), L1j = cos_jet(d2j), L2j = cos_jet(d4j);
    Jet a2j = -(L0j*L0j + L1j*L1j - L2j*L2j) / (iv(2.0) * L0j * L1j);
    Jet a4j = -(L0j*L0j + L2j*L2j - L1j*L1j) / (iv(2.0) * L0j * L2j);
    Jet m2j = acos_jet(a2j), m4j = Jet(TWO_PI_IV) - acos_jet(a4j);

    th[0] = -d0j; th[1] = d0j;
    th[2] = m2j - d2j; th[3] = m2j + d2j;
    th[4] = m4j - d4j; th[5] = m4j + d4j;
    for (int j=0; j<6; ++j) t_ext[j] = th[j];
    t_ext[6] = Jet(TWO_PI_IV) - d0j;
    alps[0] = iv(2.0)*d0j; alps[1] = th[2] - th[1];
    alps[2] = iv(2.0)*d2j; alps[3] = th[4] - th[3];
    alps[4] = iv(2.0)*d4j; alps[5] = t_ext[6] - th[5];
    for (int j : {1, 3, 5}) {
        if (alps[j].v.is_finite() && alps[j].v.hi <= PI_QTR_IV.lo()) return 1; // analytic alpha_broad > pi/4 for T >= 3/4!
        if (!alps[j].v.is_finite() || alps[j].v.lo() <= 0.0) return 2;
    }
    for (int q=0; q<3; ++q) {
        if (active_q[q] && (!alps[2*q].v.is_finite() || alps[2*q].v.lo() <= 0.0)) return 2;
    }
    return 0;
}

struct SlabGradRes {
    Jet Gb[6];
    double Gunw_hi;
    iv T;
    bool ok;
};

SlabGradRes eval_slab_grad_box(
    const iv& d0b, const iv& d2b, const iv& d4b,
    const bool active_q[3], const iv alphas_w[3],
    const SlabRes& pt_ref, int M, const std::vector<double>& grid
) {
    SlabGradRes out; out.ok = false;
    Jet th[6], t_ext[7], alps[6];
    if (slab_jet_prevertices(d0b, d2b, d4b, active_q, th, t_ext, alps) != 0) return out;

    iv nx[6], ny[6], tx[6], ty[6];
    get_normals_tangents(nx, ny, tx, ty);
    Jet rot_j = Jet(2.0*PI_IV/3.0) - (th[0]+th[1]+th[2]+th[3]+th[4]+th[5]) / 6.0;

    double rq[3] = {active_q[0]?d0b.rad():0.0, active_q[1]?d2b.rad():0.0, active_q[2]?d4b.rad():0.0};
    const double* grid_k = GRID_K2D_VLO;
    int nk = 6;
    int K = (int)grid.size() - 1;
    std::vector<int> cell_k_idx(K);
    iv k_mids[6];
    for (int a=0; a<nk; ++a) k_mids[a] = 0.5*(iv(grid_k[a]) + iv(grid_k[a+1]));
    for (int r=0; r<K; ++r) {
        double s0 = grid[r], s1 = grid[r+1];
        int idx = 0; while (idx+1 < nk && s0 >= grid_k[idx+1]) ++idx;
        if (!(s0 >= grid_k[idx] && s1 <= grid_k[idx+1])) {
            fprintf(stderr, "FATAL: eval_slab_grad_box fine cell [%.17g, %.17g] straddles coarse [%.17g, %.17g]\n",
                    s0, s1, grid_k[idx], grid_k[idx+1]);
            std::abort();
        }
        cell_k_idx[r] = idx;
    }

    bool is_tiny[6] = {!active_q[0], false, !active_q[1], false, !active_q[2], false};
    iv c_jq[6][3];
    for (int j=0; j<6; ++j)
        for (int q=0; q<3; ++q)
            c_jq[j][q] = (!active_q[q] || is_tiny[j]) ? iv(0.0) : ((iv(5.0)/3.0) * (alps[j].g(q) / alps[j].v));

    iv W_re[6][MAX_M+1], W_im[6][MAX_M+1], W0_re[6][MAX_M+1], W0_im[6][MAX_M+1];
    iv VT_re[6][3][MAX_M+1], VT_im[6][3][MAX_M+1], VT0_re[6][3][MAX_M+1], VT0_im[6][3][MAX_M+1];
    iv L2_w[6], L2_vt[6][3], L2_wvt[6][3];
    iv Z_re[6], Z_im[6], ZT_re[6][3], ZT_im[6][3];
    iv BZ_re[6], BZ_im[6], BZT_re[6][3], BZT_im[6][3];
    iv C_re[6][MAX_M+1], C_im[6][MAX_M+1], C0_re[6][MAX_M+1], C0_im[6][MAX_M+1];
    iv CVT_re[6][3][MAX_M+1], CVT_im[6][3][MAX_M+1], CVT0_re[6][3][MAX_M+1], CVT0_im[6][3][MAX_M+1];
    iv L2_c[6], L2_cvt[6][3], I_pw2[6], I_pvt2[6][3], I_w_cvt[6][3];
    Jet I_psi_s[6];

    iv W_m0[6][6], W_m1[6][6], C_m0[6][6], C_m1[6][6];
    double W_ab[6][6]; std::memset(W_ab, 0, sizeof(W_ab));
    struct PsiWRec { iv pm_box; double cw_abs; };
    std::vector<PsiWRec> cell_W_list[6][6];

    iv c2_43 = cbrt_nonneg(iv(16.0));
    for (int j=0; j<6; ++j) {
        const Jet& aj = alps[j];
        bool is_b = (j & 1) == 1;
        if (is_tiny[j]) {
            iv dj_hi = 0.5 * iv(aj.v.hi);
            iv dj_23 = cbrt_nonneg(sq_iv(dj_hi));
            iv dj_53 = dj_hi * dj_23;
            iv w_max = c2_43 * dj_23;
            double ell_hi = (iv(TIP_B_UPPER) * dj_53).hi;
            double l2_hi = (iv(aj.v.hi) * sq_iv(w_max)).hi;
            W_re[j][0] = iv::from_bounds(0.0, ell_hi); W_im[j][0] = iv(0.0);
            W0_re[j][0] = W_re[j][0]; W0_im[j][0] = iv(0.0);
            L2_w[j] = iv::from_bounds(0.0, l2_hi);
            for (int m=1; m<=M; ++m) {
                iv bm = iv::raw(ell_hi, ell_hi);
                W_re[j][m] = bm; W_im[j][m] = bm; W0_re[j][m] = bm; W0_im[j][m] = bm;
            }
            // Bound M_{j,q} = (1/6) * sum_{k != j, j+1} |cot((theta_arc_j - th[k])/2)| * |th[j].g(q) - th[k].g(q)|
            iv th_arc = hull(t_ext[j].v, t_ext[j+1].v);
            double Mjq[3] = {0.0, 0.0, 0.0};
            for (int k=0; k<6; ++k) {
                if (k == j || k == (j+1)%6) continue;
                int fwd = (k - j + 6) % 6; iv dv;
                if (fwd == 2 || fwd == 3) {
                    iv gap(0.0); for (int t=0; t<fwd-1; ++t) gap = gap + alps[(j+1+t)%6].v;
                    dv = gap + iv::from_bounds(0.0, aj.v.hi);
                } else {
                    int bwd = (j - k + 6) % 6;
                    iv gap(0.0); for (int t=0; t<bwd; ++t) gap = gap + alps[(k+t)%6].v;
                    dv = gap + iv::from_bounds(0.0, aj.v.hi);
                }
                iv sv, cv; sincos_iv(0.5*dv, sv, cv);
                double cot_hi = (cv / sv).abs_hi();
                for (int q=0; q<3; ++q) if (active_q[q]) {
                    Mjq[q] += ((iv(cot_hi) / 6.0) * (th[j].g(q) - th[k].g(q)).abs_hi()).hi;
                }
            }
            for (int q=0; q<3; ++q) {
                double m_el = Mjq[q] * ell_hi;
                iv vbm = iv::raw(m_el, m_el);
                for (int m=0; m<=M; ++m) {
                    VT_re[j][q][m] = vbm; VT_im[j][q][m] = (m==0)?iv(0.0):vbm;
                    VT0_re[j][q][m] = vbm; VT0_im[j][q][m] = (m==0)?iv(0.0):vbm;
                }
                L2_vt[j][q] = iv::from_bounds(0.0, (iv(Mjq[q])*iv(Mjq[q])*iv(l2_hi)).hi);
                double m_l2 = (iv(Mjq[q])*iv(l2_hi)).hi;
                L2_wvt[j][q] = iv::raw(m_l2, m_l2);
            }
            W_m0[j][0] = W_re[j][0]; W_m1[j][0] = iv(0.0); W_ab[j][0] = ell_hi;
            continue;
        }
        // Standard smooth arc j (exact copy of eval_hybrid_v2_box arc loop!)
        double aj_mid = aj.v.mid();
        iv da_j = aj.v - iv(aj_mid);
        double da_up = da_j.abs_hi();
        iv mu_j = 0.5 * (t_ext[j].v + t_ext[j+1].v);
        iv rho = aj.v / aj_mid, rho2 = sq_iv(rho), rho3 = rho2*rho, rho4 = sq_iv(rho2);
        iv inv_am = inv_iv(iv(aj_mid));

        iv w0_re[MAX_M+1], w0_im[MAX_M+1], w1_re[MAX_M+1], w1_im[MAX_M+1];
        iv vt0_re[3][MAX_M+1], vt0_im[3][MAX_M+1], vt1_re[3][MAX_M+1], vt1_im[3][MAX_M+1];
        iv c0_re[MAX_M+1], c0_im[MAX_M+1], c1_re[MAX_M+1], c1_im[MAX_M+1];
        iv cvt0_re[3][MAX_M+1], cvt0_im[3][MAX_M+1], cvt1_re[3][MAX_M+1], cvt1_im[3][MAX_M+1];
        double err_w=0, err_w1=0, s2_w=0, err_c=0, err_c1=0, s2_c=0;
        double err_vt[3]={0,0,0}, err_vt1[3]={0,0,0}, s2_vt[3]={0,0,0};
        double err_cvt[3]={0,0,0}, err_cvt1[3]={0,0,0}, s2_cvt[3]={0,0,0};
        Jet s_arc_j(iv(0.0));

        for (int r=0; r<K; ++r) {
            double s0=grid[r], s1=grid[r+1];
            iv sm_iv = 0.5*(iv(s0)+iv(s1)), dsh_iv = 0.5*(iv(s1)-iv(s0));
            iv sb = iv::from_bounds(s0, s1);
            iv h = aj.v*dsh_iv, two_h = 2.0*h, h2 = sq_iv(h), h3 = h2*h, h4 = sq_iv(h2);
            double hup = h.hi, c4_fac = TWO_FIFTHS_UP * hup*hup*hup*hup*hup;
            int kidx = cell_k_idx[r]; const iv& km_iv = k_mids[kidx]; iv dsm_iv = sm_iv - km_iv;
            iv sm_c_iv = sm_iv - iv(0.5); iv sb_c = sb - iv(0.5);
            double s_c_up = sb_c.abs_hi(), s_c2_up = s_c_up*s_c_up;

            if (r == 0 || r == K - 1) {
                iv s13 = cbrt_nonneg(sb);
                iv oms13 = cbrt_nonneg(iv(1.0) - sb);
                iv sc1 = sinc_pos(0.5*aj.v*sb), sc2 = sinc_pos(0.5*aj.v*(iv(1.0)-sb));
                iv xc_t = ((xcotx_pos(0.5*aj.v*sb)-iv(1.0)) + (xcotx_pos(0.5*aj.v*(iv(1.0)-sb))-iv(1.0)))/3.0;
                iv u[3], dl[3];
                for (int q=0; q<3; ++q) { u[q]=t_ext[j].g(q)+aj.g(q)*sb; dl[q]=(aj.g(q)/aj.v)*xc_t; }
                iv po(1.0);
                for (int k=0; k<6; ++k) {
                    if (k==j || k==(j+1)%6) continue;
                    int fwd = (k-j+6)%6; iv dv;
                    if (fwd==2||fwd==3) { iv g(0.0); for (int t=0;t<fwd-1;++t) g=g+alps[(j+1+t)%6].v; dv=-(g+aj.v*(iv(1.0)-sb)); }
                    else { int bwd=(j-k+6)%6; iv g(0.0); for (int t=0;t<bwd;++t) g=g+alps[(k+t)%6].v; dv=g+aj.v*sb; }
                    iv uk=0.5*dv, sv, cv; sincos_iv(uk, sv, cv);
                    po = po * cbrt_nonneg(2.0*abs_iv(sv));
                    bool across_prev_tiny = (r == 0 && k == (j+5)%6 && is_tiny[(j+5)%6]);
                    bool across_next_tiny = (r == K-1 && k == (j+2)%6 && is_tiny[(j+1)%6]);
                    if (across_prev_tiny || across_next_tiny) {
                        iv xc_k = xcotx_pos(abs_iv(uk));
                        iv unit01 = iv::from_bounds(0.0, 1.0);
                        for (int q=0; q<3; ++q) if (active_q[q])
                            dl[q] = dl[q] + (iv(1.0)/3.0)*(aj.g(q)/aj.v)*unit01*xc_k;
                    } else {
                        iv ck = (cv/sv)/6.0;
                        for (int q=0; q<3; ++q) if (active_q[q]) dl[q] = dl[q] + ck*(u[q]-th[k].g(q));
                    }
                }
                iv wb = cbrt_nonneg(sq_iv(aj.v))*s13*oms13*cbrt_nonneg(sc1*sc2)*po;
                iv cw = wb*two_h;
                W_re[j][0] = W_re[j][0] + cw;
                L2_w[j] = L2_w[j] + sq_iv(wb)*two_h;
                W_m0[j][kidx] = W_m0[j][kidx] + cw;
                W_m1[j][kidx] = W_m1[j][kidx] + cw*(sb - km_iv);
                double aw = cw.abs_hi(); W_ab[j][kidx] += aw;
                if (is_b) cell_W_list[j][kidx].push_back({iv(0.0), aw});
                err_w += aw; err_w1 += s_c_up*aw; s2_w += s_c2_up*aw;
                iv dth_b = aj.v*sb_c; iv s_dt, c_dt; sincos_iv(dth_b, s_dt, c_dt);
                iv z_re_b = c_dt - iv(1.0), z_im_b = s_dt;
                Z_re[j] = Z_re[j] + cw*z_re_b; Z_im[j] = Z_im[j] + cw*z_im_b;
                iv vtc[3];
                for (int q=0; q<3; ++q) if (active_q[q]) {
                    iv vtq = wb*dl[q], cvt = vtq*two_h;
                    vtc[q] = cvt; VT_re[j][q][0] = VT_re[j][q][0] + cvt;
                    L2_vt[j][q] = L2_vt[j][q] + sq_iv(vtq)*two_h;
                    L2_wvt[j][q] = L2_wvt[j][q] + (wb*vtq)*two_h;
                    double av = cvt.abs_hi(); err_vt[q] += av; err_vt1[q] += s_c_up*av; s2_vt[q] += s_c2_up*av;
                    ZT_re[j][q] = ZT_re[j][q] + cvt*z_re_b - (cw*s_dt)*(aj.g(q)*sb_c);
                    ZT_im[j][q] = ZT_im[j][q] + cvt*z_im_b + (cw*c_dt)*(aj.g(q)*sb_c);
                }
                s_arc_j = s_arc_j + Jet(cw, c_jq[j][0]*cw+vtc[0], c_jq[j][1]*cw+vtc[1], c_jq[j][2]*cw+vtc[2]);
                continue;
            }
            Ser5 wm, vtm[3], wb, vtb[3];
            w_vtilde_ser5(j, sm_iv, th, t_ext, alps, wm, vtm);
            w_vtilde_ser5(j, sb, th, t_ext, alps, wb, vtb);
            if (!wb.c[4].is_finite()) return out;
            iv two_h3_3 = (2.0*h3)/3.0;
            iv two_h5_5 = (iv(2.0)/5.0)*(h4*h);
            double ew_c = c4_fac*wb.c[4].abs_hi(); err_w += ew_c;
            iv cell_w0 = two_h*wm.c[0] + two_h3_3*wm.c[2] + iv::raw(ew_c, ew_c);
            W_re[j][0] = W_re[j][0] + cell_w0;
            W_m0[j][kidx] = W_m0[j][kidx] + cell_w0;
            double aw0 = cell_w0.abs_hi(); W_ab[j][kidx] += aw0; s2_w += s_c2_up*aw0;
            iv inv_aj = inv_iv(aj.v);
            double ew1_rem = dsh_iv.hi * ew_c;
            W_m1[j][kidx] = W_m1[j][kidx] + dsm_iv*cell_w0 + (two_h3_3*wm.c[1] + two_h5_5*wm.c[3])*inv_aj + iv::raw(ew1_rem, ew1_rem);
            Ser5 w2m = wm*wm, w2b = wb*wb;
            double ew2 = c4_fac*w2b.c[4].abs_hi();
            L2_w[j] = L2_w[j] + two_h*w2m.c[0] + two_h3_3*w2m.c[2] + iv::raw(ew2, ew2);

            Ser5 sm_s, cm_s, sb_s, cb_s;
            sincos_lin_ser5(aj.v*sm_c_iv, 1.0, sm_s, cm_s);
            sincos_lin_ser5(aj.v*sb_c, 1.0, sb_s, cb_s);
            Ser5 zm_re = cm_s - Ser5(iv(1.0)), zb_re = cb_s - Ser5(iv(1.0));
            Ser5 wz_rm = wm*zm_re, wz_rb = wb*zb_re, wz_im = wm*sm_s, wz_ib = wb*sb_s;
            double ezr = c4_fac*wz_rb.c[4].abs_hi(), ezi = c4_fac*wz_ib.c[4].abs_hi();
            Z_re[j] = Z_re[j] + two_h*wz_rm.c[0] + two_h3_3*wz_rm.c[2] + iv::raw(ezr, ezr);
            Z_im[j] = Z_im[j] + two_h*wz_im.c[0] + two_h3_3*wz_im.c[2] + iv::raw(ezi, ezi);

            Ser5 sc_m(sm_c_iv, inv_aj), sc_b(sb_c, inv_aj);
            iv cell_vt0[3];
            for (int q=0; q<3; ++q) if (active_q[q]) {
                if (!vtb[q].c[4].is_finite()) return out;
                double eq = c4_fac*vtb[q].c[4].abs_hi(); err_vt[q] += eq;
                cell_vt0[q] = two_h*vtm[q].c[0] + two_h3_3*vtm[q].c[2] + iv::raw(eq, eq);
                VT_re[j][q][0] = VT_re[j][q][0] + cell_vt0[q];
                s2_vt[q] += s_c2_up*(two_h.hi * vtb[q].c[0].abs_hi());
                Ser5 v2m = vtm[q]*vtm[q], v2b = vtb[q]*vtb[q];
                double ev2 = c4_fac*v2b.c[4].abs_hi();
                L2_vt[j][q] = L2_vt[j][q] + two_h*v2m.c[0] + two_h3_3*v2m.c[2] + iv::raw(ev2, ev2);
                Ser5 wvm = wm*vtm[q], wvb = wb*vtb[q];
                double ewv = c4_fac*wvb.c[4].abs_hi();
                L2_wvt[j][q] = L2_wvt[j][q] + two_h*wvm.c[0] + two_h3_3*wvm.c[2] + iv::raw(ewv, ewv);
                Ser5 agsc_m = sc_m*aj.g(q), agsc_b = sc_b*aj.g(q);
                Ser5 ztr_m = vtm[q]*zm_re - wm*sm_s*agsc_m, ztr_b = vtb[q]*zb_re - wb*sb_s*agsc_b;
                Ser5 zti_m = vtm[q]*sm_s + wm*cm_s*agsc_m, zti_b = vtb[q]*sb_s + wb*cb_s*agsc_b;
                double eztr = c4_fac*ztr_b.c[4].abs_hi(), ezti = c4_fac*zti_b.c[4].abs_hi();
                ZT_re[j][q] = ZT_re[j][q] + two_h*ztr_m.c[0] + two_h3_3*ztr_m.c[2] + iv::raw(eztr, eztr);
                ZT_im[j][q] = ZT_im[j][q] + two_h*zti_m.c[0] + two_h3_3*zti_m.c[2] + iv::raw(ezti, ezti);
            }
            Jet cell_ell_j(cell_w0, c_jq[j][0]*cell_w0+cell_vt0[0], c_jq[j][1]*cell_w0+cell_vt0[1], c_jq[j][2]*cell_w0+cell_vt0[2]);

            bool has_psi = false; Ser5 cwm, cwb, cvtm[3], cvtb[3];
            if (is_b) {
                iv pm_iv; double ps_d; psi_val_slope_iv(s0, s1, sm_iv, pm_iv, ps_d);
                has_psi = !(pm_iv.lo() == 0.0 && pm_iv.hi == 0.0 && ps_d == 0.0);
                iv pm_box = intersect(pm_iv + iv::raw(std::abs(ps_d)*dsh_iv.hi, std::abs(ps_d)*dsh_iv.hi), iv::from_bounds(0.0, 1.0));
                cell_W_list[j][kidx].push_back({pm_box, aw0});
                if (has_psi) {
                    iv dp = iv(ps_d)*inv_aj;
                    Ser5 pms(pm_iv, dp), pbs(pm_box, dp);
                    cwm = pms*wm; cwb = pbs*wb;
                    double ec_c = c4_fac*cwb.c[4].abs_hi(); err_c += ec_c;
                    iv cell_c0 = two_h*cwm.c[0] + two_h3_3*cwm.c[2] + iv::raw(ec_c, ec_c);
                    C_re[j][0] = C_re[j][0] + cell_c0;
                    C_m0[j][kidx] = C_m0[j][kidx] + cell_c0;
                    s2_c += s_c2_up*cell_c0.abs_hi();
                    double ec1_rem = dsh_iv.hi * ec_c;
                    C_m1[j][kidx] = C_m1[j][kidx] + dsm_iv*cell_c0 + (two_h3_3*cwm.c[1] + two_h5_5*cwm.c[3])*inv_aj + iv::raw(ec1_rem, ec1_rem);
                    Ser5 c2m = cwm*cwm, c2b = cwb*cwb;
                    double ec2 = c4_fac*c2b.c[4].abs_hi();
                    L2_c[j] = L2_c[j] + two_h*c2m.c[0] + two_h3_3*c2m.c[2] + iv::raw(ec2, ec2);
                    Ser5 pw2m = pms*w2m, pw2b = pbs*w2b;
                    double epw = c4_fac*pw2b.c[4].abs_hi();
                    I_pw2[j] = I_pw2[j] + two_h*pw2m.c[0] + two_h3_3*pw2m.c[2] + iv::raw(epw, epw);
                    Ser5 bz_rm = cwm*zm_re, bz_rb = cwb*zb_re, bz_im = cwm*sm_s, bz_ib = cwb*sb_s;
                    double ebzr = c4_fac*bz_rb.c[4].abs_hi(), ebzi = c4_fac*bz_ib.c[4].abs_hi();
                    BZ_re[j] = BZ_re[j] + two_h*bz_rm.c[0] + two_h3_3*bz_rm.c[2] + iv::raw(ebzr, ebzr);
                    BZ_im[j] = BZ_im[j] + two_h*bz_im.c[0] + two_h3_3*bz_im.c[2] + iv::raw(ebzi, ebzi);

                    iv smid_v = s_arc_j.v + (h*wm.c[0] - 0.5*h2*wm.c[1] + (h3/3.0)*wm.c[2] - 0.25*h4*wm.c[3] + iv::raw(ew_c, ew_c));
                    Ser5 s_ser_m = integral_ser5(wm, smid_v), s_ser_b = integral_ser5(wb, hull(s_arc_j.v, s_arc_j.v + cell_w0));
                    Ser5 pm_s = cwm*s_ser_m, pb_s = cwb*s_ser_b;
                    double eps_c = c4_fac*pb_s.c[4].abs_hi();
                    iv v_inc = two_h*pm_s.c[0] + two_h3_3*pm_s.c[2] + iv::raw(eps_c, eps_c);
                    iv g_inc[3];
                    for (int q=0; q<3; ++q) if (active_q[q]) {
                        cvtm[q] = pms*vtm[q]; cvtb[q] = pbs*vtb[q];
                        double ecq = c4_fac*cvtb[q].c[4].abs_hi(); err_cvt[q] += ecq;
                        iv cell_cv0 = two_h*cvtm[q].c[0] + two_h3_3*cvtm[q].c[2] + iv::raw(ecq, ecq);
                        CVT_re[j][q][0] = CVT_re[j][q][0] + cell_cv0;
                        s2_cvt[q] += s_c2_up*(two_h.hi * cvtb[q].c[0].abs_hi());
                        Ser5 cv2m = cvtm[q]*cvtm[q], cv2b = cvtb[q]*cvtb[q];
                        double ecv2 = c4_fac*cv2b.c[4].abs_hi();
                        L2_cvt[j][q] = L2_cvt[j][q] + two_h*cv2m.c[0] + two_h3_3*cv2m.c[2] + iv::raw(ecv2, ecv2);
                        Ser5 pvm = cvtm[q]*vtm[q], pvb = cvtb[q]*vtb[q];
                        double epv = c4_fac*pvb.c[4].abs_hi();
                        I_pvt2[j][q] = I_pvt2[j][q] + two_h*pvm.c[0] + two_h3_3*pvm.c[2] + iv::raw(epv, epv);
                        Ser5 wcm = wm*cvtm[q], wcb = wb*cvtb[q];
                        double ewc = c4_fac*wcb.c[4].abs_hi();
                        I_w_cvt[j][q] = I_w_cvt[j][q] + two_h*wcm.c[0] + two_h3_3*wcm.c[2] + iv::raw(ewc, ewc);
                        Ser5 agsc_m = sc_m*aj.g(q), agsc_b = sc_b*aj.g(q);
                        Ser5 btr_m = cvtm[q]*zm_re - cwm*sm_s*agsc_m, btr_b = cvtb[q]*zb_re - cwb*sb_s*agsc_b;
                        Ser5 bti_m = cvtm[q]*sm_s + cwm*cm_s*agsc_m, bti_b = cvtb[q]*sb_s + cwb*cb_s*agsc_b;
                        double ebtr = c4_fac*btr_b.c[4].abs_hi(), ebti = c4_fac*bti_b.c[4].abs_hi();
                        BZT_re[j][q] = BZT_re[j][q] + two_h*btr_m.c[0] + two_h3_3*btr_m.c[2] + iv::raw(ebtr, ebtr);
                        BZT_im[j][q] = BZT_im[j][q] + two_h*bti_m.c[0] + two_h3_3*bti_m.c[2] + iv::raw(ebti, ebti);
                        Ser5 vmq = wm*c_jq[j][q] + vtm[q], vbq = wb*c_jq[j][q] + vtb[q];
                        Ser5 cvmq = cwm*c_jq[j][q] + cvtm[q], cvbq = cwb*c_jq[j][q] + cvtb[q];
                        iv sg_p = s_arc_j.g(q);
                        double esq = c4_fac*vbq.c[4].abs_hi();
                        iv sg_mid = sg_p + (h*vmq.c[0] - 0.5*h2*vmq.c[1] + (h3/3.0)*vmq.c[2] - 0.25*h4*vmq.c[3] + iv::raw(esq, esq));
                        iv sg_box = sg_p + iv::from_bounds(0.0, two_h.hi) * vbq.c[0];
                        Ser5 pmq = cvmq*s_ser_m + cwm*integral_ser5(vmq, sg_mid);
                        Ser5 pbq = cvbq*s_ser_b + cwb*integral_ser5(vbq, sg_box);
                        double epq = c4_fac*pbq.c[4].abs_hi();
                        g_inc[q] = two_h*pmq.c[0] + two_h3_3*pmq.c[2] + iv::raw(epq, epq);
                    }
                    I_psi_s[j] = I_psi_s[j] + Jet(v_inc, g_inc[0], g_inc[1], g_inc[2]);
                }
            }
            s_arc_j = s_arc_j + cell_ell_j;

            iv hp = iv(aj_mid)*dsh_iv; double hp_up = hp.hi;
            iv hp2 = sq_iv(hp), hp3 = hp2*hp, hp4 = sq_iv(hp2);
            double c4_hp = TWO_FIFTHS_UP * hp_up*hp_up*hp_up*hp_up*hp_up;
            iv tm_p = iv(aj_mid)*sm_c_iv;
            iv s1_p, c1_p, sh1_p, ch1_p;
            sincos_iv(tm_p, s1_p, c1_p); sincos_iv(hp, sh1_p, ch1_p);
            iv ca(1.0), sa(0.0), shm(0.0), chm(1.0);
            auto zc = [&](const Ser5& sm_s, const Ser5& sb_s, iv a[4], iv b[4], double& e1_acc) {
                a[0]=rho*sm_s.c[0]; a[1]=rho2*sm_s.c[1]; a[2]=rho3*sm_s.c[2]; a[3]=rho4*sm_s.c[3];
                b[0]=sm_c_iv*a[0]; b[1]=sm_c_iv*a[1]+a[0]*inv_am; b[2]=sm_c_iv*a[2]+a[1]*inv_am; b[3]=sm_c_iv*a[3]+a[2]*inv_am;
                e1_acc += c4_hp * ((sb_c*rho*rho4*sb_s.c[4]).abs_hi() + (rho4*sb_s.c[3]*inv_am).abs_hi());
            };
            iv wa[4], wb_c[4], va[3][4], vb_c[3][4], c_a[4], c_b[4], cva[3][4], cvb_c[3][4];
            zc(wm, wb, wa, wb_c, err_w1);
            for (int q=0; q<3; ++q) if (active_q[q]) zc(vtm[q], vtb[q], va[q], vb_c[q], err_vt1[q]);
            if (has_psi) {
                zc(cwm, cwb, c_a, c_b, err_c1);
                for (int q=0; q<3; ++q) if (active_q[q]) zc(cvtm[q], cvtb[q], cva[q], cvb_c[q], err_cvt1[q]);
            }
            for (int m=1; m<=M; ++m) {
                iv nca=ca*c1_p-sa*s1_p, nsa=sa*c1_p+ca*s1_p; ca=nca; sa=nsa;
                iv nch=chm*ch1_p-shm*sh1_p, nsh=shm*ch1_p+chm*sh1_p; chm=nch; shm=nsh;
                iv I0, I1, I2, I3;
                filon_kernels_sc(m, hp, hp2, hp3, hp4, hp_up, shm, chm, I0, I1, I2, I3);
                iv rw=wa[0]*I0+wa[2]*I2, iw=wa[1]*I1+wa[3]*I3;
                w0_re[m]=w0_re[m]+(rw*ca-iw*sa); w0_im[m]=w0_im[m]+(rw*sa+iw*ca);
                iv rw1=wb_c[0]*I0+wb_c[2]*I2, iw1=wb_c[1]*I1+wb_c[3]*I3;
                w1_re[m]=w1_re[m]+(rw1*ca-iw1*sa); w1_im[m]=w1_im[m]+(rw1*sa+iw1*ca);
                for (int q=0; q<3; ++q) if (active_q[q]) {
                    iv rv=va[q][0]*I0+va[q][2]*I2, iv_=va[q][1]*I1+va[q][3]*I3;
                    vt0_re[q][m]=vt0_re[q][m]+(rv*ca-iv_*sa); vt0_im[q][m]=vt0_im[q][m]+(rv*sa+iv_*ca);
                    iv rv1=vb_c[q][0]*I0+vb_c[q][2]*I2, iv1=vb_c[q][1]*I1+vb_c[q][3]*I3;
                    vt1_re[q][m]=vt1_re[q][m]+(rv1*ca-iv1*sa); vt1_im[q][m]=vt1_im[q][m]+(rv1*sa+iv1*ca);
                }
                if (has_psi) {
                    iv rc=c_a[0]*I0+c_a[2]*I2, ic=c_a[1]*I1+c_a[3]*I3;
                    c0_re[m]=c0_re[m]+(rc*ca-ic*sa); c0_im[m]=c0_im[m]+(rc*sa+ic*ca);
                    iv rc1=c_b[0]*I0+c_b[2]*I2, ic1=c_b[1]*I1+c_b[3]*I3;
                    c1_re[m]=c1_re[m]+(rc1*ca-ic1*sa); c1_im[m]=c1_im[m]+(rc1*sa+ic1*ca);
                    for (int q=0; q<3; ++q) if (active_q[q]) {
                        iv rcv=cva[q][0]*I0+cva[q][2]*I2, icv=cva[q][1]*I1+cva[q][3]*I3;
                        cvt0_re[q][m]=cvt0_re[q][m]+(rcv*ca-icv*sa); cvt0_im[q][m]=cvt0_im[q][m]+(rcv*sa+icv*ca);
                        iv rcv1=cvb_c[q][0]*I0+cvb_c[q][2]*I2, icv1=cvb_c[q][1]*I1+cvb_c[q][3]*I3;
                        cvt1_re[q][m]=cvt1_re[q][m]+(rcv1*ca-icv1*sa); cvt1_im[q][m]=cvt1_im[q][m]+(rcv1*sa+icv1*ca);
                    }
                }
            }
        }
        W0_re[j][0]=W_re[j][0]; W0_im[j][0]=iv(0.0);
        for (int q=0; q<3; ++q) { VT0_re[j][q][0]=VT_re[j][q][0]; VT0_im[j][q][0]=iv(0.0); }
        if (is_b) { C0_re[j][0]=C_re[j][0]; C0_im[j][0]=iv(0.0); for (int q=0;q<3;++q) { CVT0_re[j][q][0]=CVT_re[j][q][0]; CVT0_im[j][q][0]=iv(0.0); } }
        iv ew=iv::raw(err_w,err_w), ew1=iv::raw(err_w1,err_w1), ec=iv::raw(err_c,err_c), ec1=iv::raw(err_c1,err_c1);
        for (int m=1; m<=M; ++m) {
            iv ang = (double)m * mu_j, sm_a, cm; sincos_iv(ang, sm_a, cm);
            iv m_da = (double)m * da_j;
            double hm2 = 0.5*(double)(m*m)*(da_up*da_up);
            iv e2w = iv::raw(hm2*s2_w, hm2*s2_w);
            iv tr = w0_re[m] - m_da*(w1_im[m]+ew1) + ew + e2w;
            iv ti = w0_im[m] + m_da*(w1_re[m]+ew1) + ew + e2w;
            W0_re[j][m]=tr; W0_im[j][m]=ti; W_re[j][m]=tr*cm-ti*sm_a; W_im[j][m]=tr*sm_a+ti*cm;
            for (int q=0; q<3; ++q) if (active_q[q]) {
                iv evt=iv::raw(err_vt[q],err_vt[q]), evt1=iv::raw(err_vt1[q],err_vt1[q]), e2v=iv::raw(hm2*s2_vt[q],hm2*s2_vt[q]);
                iv trv = vt0_re[q][m] - m_da*(vt1_im[q][m]+evt1) + evt + e2v;
                iv tiv = vt0_im[q][m] + m_da*(vt1_re[q][m]+evt1) + evt + e2v;
                VT0_re[j][q][m]=trv; VT0_im[j][q][m]=tiv; VT_re[j][q][m]=trv*cm-tiv*sm_a; VT_im[j][q][m]=trv*sm_a+tiv*cm;
            }
            if (is_b) {
                iv e2c = iv::raw(hm2*s2_c, hm2*s2_c);
                iv trc = c0_re[m] - m_da*(c1_im[m]+ec1) + ec + e2c;
                iv tic = c0_im[m] + m_da*(c1_re[m]+ec1) + ec + e2c;
                C0_re[j][m]=trc; C0_im[j][m]=tic; C_re[j][m]=trc*cm-tic*sm_a; C_im[j][m]=trc*sm_a+tic*cm;
                for (int q=0; q<3; ++q) if (active_q[q]) {
                    iv ecv=iv::raw(err_cvt[q],err_cvt[q]), ecv1=iv::raw(err_cvt1[q],err_cvt1[q]), e2cv=iv::raw(hm2*s2_cvt[q],hm2*s2_cvt[q]);
                    iv trcv = cvt0_re[q][m] - m_da*(cvt1_im[q][m]+ecv1) + ecv + e2cv;
                    iv ticv = cvt0_im[q][m] + m_da*(cvt1_re[q][m]+ecv1) + ecv + e2cv;
                    CVT0_re[j][q][m]=trcv; CVT0_im[j][q][m]=ticv; CVT_re[j][q][m]=trcv*cm-ticv*sm_a; CVT_im[j][q][m]=trcv*sm_a+ticv*cm;
                }
            }
        }
    }

    Jet ell_j[6];
    for (int j=0; j<6; ++j) {
        iv g[3] = {c_jq[j][0]*W_re[j][0]+VT_re[j][0][0], c_jq[j][1]*W_re[j][0]+VT_re[j][1][0], c_jq[j][2]*W_re[j][0]+VT_re[j][2][0]};
        ell_j[j] = Jet(W_re[j][0], g[0], g[1], g[2]);
    }
    out.T = (ell_j[1].v+ell_j[3].v+ell_j[5].v-ell_j[0].v-ell_j[2].v-ell_j[4].v) /
            (ell_j[0].v+ell_j[1].v+ell_j[2].v+ell_j[3].v+ell_j[4].v+ell_j[5].v);
    static const double W_CEN[6] = {-5.0, -3.0, -1.0, 1.0, 3.0, 5.0};
    iv s3_12 = sqrt_nonneg(iv(3.0)) / 12.0;
    Jet Vx_j[6], Vy_j[6], H_j[6]; iv H_v[6], H_g[6][3];
    for (int j=0; j<6; ++j) {
        Jet vx(iv(0.0)), vy(iv(0.0));
        for (int r=0; r<6; ++r) {
            int k=(j+r)%6; iv w=iv(W_CEN[r])/12.0;
            vx = vx + (w*tx[k])*ell_j[k]; vy = vy + (w*ty[k])*ell_j[k];
        }
        Vx_j[j]=vx; Vy_j[j]=vy;
        H_j[j] = s3_12*(iv(2.0)*ell_j[(j+1)%6] + ell_j[(j+2)%6] + ell_j[(j+4)%6] + iv(2.0)*ell_j[(j+5)%6]);
        H_v[j] = H_j[j].v; for (int q=0;q<3;++q) H_g[j][q] = H_j[j].g(q);
    }

    Jet I_psi_j[6], r_psi_j[6], W_fac_j[6]; iv r_psi_v[6];
    double C_ab[6][6]; std::memset(C_ab, 0, sizeof(C_ab));
    for (int k : {1,3,5}) {
        iv Ip = C_re[k][0], ek = ell_j[k].v;
        I_psi_j[k] = Jet(Ip, c_jq[k][0]*Ip+CVT_re[k][0][0], c_jq[k][1]*Ip+CVT_re[k][1][0], c_jq[k][2]*Ip+CVT_re[k][2][0]);
        iv rv = Ip / ek;
        iv rg[3];
        for (int q=0; q<3; ++q) rg[q] = active_q[q] ? ((CVT_re[k][q][0] - (VT_re[k][q][0]/ek)*Ip)/ek) : iv(0.0);
        r_psi_j[k] = Jet(rv, rg[0], rg[1], rg[2]); r_psi_v[k] = rv;
        W_fac_j[k] = Jet(iv(1.0)) + r_psi_j[k];
        for (int a=0; a<nk; ++a) {
            double sab = 0.0;
            for (const auto& rec : cell_W_list[k][a]) sab += (rec.pm_box - rv).abs_hi() * rec.cw_abs;
            C_ab[k][a] = sab;
        }
    }

    // Smooth 2D Term 2 ONLY for B_k (k in {1,3,5}) and active_q[q]!
    iv S2_B[6][3];
    {
        iv sm[6], hs[6], sb[6];
        for (int a=0; a<nk; ++a) {
            sm[a]=0.5*(iv(grid_k[a])+iv(grid_k[a+1]));
            hs[a]=0.5*(iv(grid_k[a+1])-iv(grid_k[a]));
            sb[a]=iv::from_bounds(grid_k[a],grid_k[a+1]);
        }
        iv alps_v[6], alps_g[6][3], ratio_ag[6][3];
        for (int j=0; j<6; ++j) {
            alps_v[j] = alps[j].v;
            for (int q=0; q<3; ++q) {
                alps_g[j][q] = alps[j].g(q);
                ratio_ag[j][q] = (!active_q[q] || is_tiny[j]) ? iv(0.0) : (alps_g[j][q] / alps_v[j]);
            }
        }
        iv F0[6][6], F1[6][6], B0[6][6], B1[6][6];
        double FA[6][6], BA[6][6];
        for (int j=0; j<6; ++j) {
            int nj = is_tiny[j] ? 1 : nk;
            double ah = H_v[j].abs_hi();
            for (int a=0; a<nj; ++a) {
                F0[j][a] = H_v[j]*W_m0[j][a]; F1[j][a] = H_v[j]*W_m1[j][a]; FA[j][a] = ah*W_ab[j][a];
                if ((j&1)==1) { B0[j][a]=C_m0[j][a]-r_psi_v[j]*W_m0[j][a]; B1[j][a]=C_m1[j][a]-r_psi_v[j]*W_m1[j][a]; BA[j][a]=C_ab[j][a]; }
            }
        }
        for (int j=0; j<6; ++j) {
            int nj = is_tiny[j] ? 1 : nk;
            const iv& aj = alps_v[j]; iv aj2 = sq_iv(aj);
            for (int k : {1, 3, 5}) {
                const iv& ak = alps_v[k]; iv ak2 = sq_iv(ak), ajak = aj*ak;
                bool same = (j == k), adj_next = (k == (j+1)%6), adj_prev = (j == (k+1)%6);
                for (int a=0; a<nj; ++a) {
                    iv sma = is_tiny[j] ? iv(0.5) : sm[a];
                    double hsa = is_tiny[j] ? 0.5 : hs[a].hi, hs2_2 = 0.5*hsa*hsa;
                    iv sa = is_tiny[j] ? iv::from_bounds(0.0, 1.0) : sb[a];
                    const iv &f0 = F0[j][a], &f1 = F1[j][a]; double fa = FA[j][a];
                    for (int b=0; b<nk; ++b) {
                        const iv& tmb = sm[b];
                        double htb = hs[b].hi, ht2_2 = 0.5*htb*htb, hsht = hsa*htb;
                        const iv& tb = sb[b];
                        if (same) {
                            iv xm = 0.5*aj*(sma - tmb), xb = abs_iv(0.5*aj*(sa - tb));
                            iv gm = xcotx_pos(abs_iv(xm)), gs_m(0.0), gt_m(0.0);
                            if (a != b) { double sgn=(a>b)?1.0:-1.0; gs_m=(sgn*xcotx_deriv_bound(abs_iv(xm)))*(0.5*aj); gt_m=-gs_m; }
                            double r2g = 0.5*xcotx_d2_bound(xb).abs_hi()*(0.25*aj2.hi)*(hsa+htb)*(hsa+htb);
                            iv base_B = gm*f0*B0[k][b] + gs_m*f1*B0[k][b] + gt_m*f0*B1[k][b] + iv::raw(r2g,r2g)*(fa*BA[k][b]);
                            for (int q=0; q<3; ++q) if (active_q[q]) S2_B[k][q] = S2_B[k][q] + (2.0*ratio_ag[j][q])*base_B;
                        } else if ((adj_next && a==nj-1 && b==0) || (adj_prev && a==0 && b==nk-1)) {
                            iv hd = adj_next ? (0.5*(aj*(iv(1.0)-sa) + ak*tb)) : (0.5*(aj*sa + ak*(iv(1.0)-tb)));
                            iv xc = xcotx_pos(hd);
                            for (int q=0; q<3; ++q) if (active_q[q]) {
                                iv Kq = 2.0 * hull(ratio_ag[j][q], ratio_ag[k][q]) * xc;
                                S2_B[k][q] = S2_B[k][q] + Kq*f0*B0[k][b];
                            }
                        } else if ((k == (j+2)%6 && is_tiny[(j+1)%6] && a==nj-1 && b==0) ||
                                   (j == (k+2)%6 && is_tiny[(k+1)%6] && a==0 && b==nk-1)) {
                            bool fwd2 = (k == (j+2)%6);
                            iv gap = fwd2 ? alps_v[(j+1)%6] : alps_v[(k+1)%6];
                            iv hd = fwd2 ? (0.5*(gap + aj*(iv(1.0)-sa) + ak*tb)) : (0.5*(gap + aj*sa + ak*(iv(1.0)-tb)));
                            iv xc = xcotx_pos(hd);
                            for (int q=0; q<3; ++q) if (active_q[q]) {
                                iv Kq = 2.0 * hull(iv(0.0), hull(ratio_ag[j][q], ratio_ag[k][q])) * xc;
                                S2_B[k][q] = S2_B[k][q] + Kq*f0*B0[k][b];
                            }
                        } else {
                            iv dm, db, Pm[3], Pb[3];
                            iv om_sma = iv(1.0) - sma, om_tmb = iv(1.0) - tmb;
                            if (adj_next) {
                                dm = -(aj*om_sma+ak*tmb); db = -(aj*(iv(1.0)-sa)+ak*tb);
                                for (int q=0;q<3;++q) { Pm[q]=-(alps_g[j][q]*om_sma+alps_g[k][q]*tmb); Pb[q]=-(alps_g[j][q]*(iv(1.0)-sa)+alps_g[k][q]*tb); }
                            } else if (adj_prev) {
                                dm = aj*sma+ak*om_tmb; db = aj*sa+ak*(iv(1.0)-tb);
                                for (int q=0;q<3;++q) { Pm[q]=alps_g[j][q]*sma+alps_g[k][q]*om_tmb; Pb[q]=alps_g[j][q]*sa+alps_g[k][q]*(iv(1.0)-tb); }
                            } else {
                                int fwd=(k-j+6)%6;
                                if (fwd==2||fwd==3) {
                                    iv gap(0.0); iv gg[3];
                                    for (int t=0;t<fwd-1;++t) { gap=gap+alps_v[(j+1+t)%6]; for (int q=0;q<3;++q) gg[q]=gg[q]+alps_g[(j+1+t)%6][q]; }
                                    dm=-(gap+aj*om_sma+ak*tmb); db=-(gap+aj*(iv(1.0)-sa)+ak*tb);
                                    for (int q=0;q<3;++q) { Pm[q]=-(gg[q]+alps_g[j][q]*om_sma+alps_g[k][q]*tmb); Pb[q]=-(gg[q]+alps_g[j][q]*(iv(1.0)-sa)+alps_g[k][q]*tb); }
                                } else {
                                    iv gap=alps_v[(k+1)%6];
                                    dm=gap+aj*sma+ak*om_tmb; db=gap+aj*sa+ak*(iv(1.0)-tb);
                                    for (int q=0;q<3;++q) { Pm[q]=alps_g[(k+1)%6][q]+alps_g[j][q]*sma+alps_g[k][q]*om_tmb; Pb[q]=alps_g[(k+1)%6][q]+alps_g[j][q]*sa+alps_g[k][q]*(iv(1.0)-tb); }
                                }
                            }
                            if (is_tiny[j]) {
                                // Sign-change-safe enclosure on tiny arc j: Kq = km + [-kr, kr], using BA[k][b] = int |B|!
                                iv svb, cvb; sincos_iv(0.5*db, svb, cvb); iv cot_b = cvb / svb;
                                for (int q=0; q<3; ++q) if (active_q[q]) {
                                    iv Kq = cot_b * Pb[q];
                                    double km_d = Kq.mid();
                                    double kr_d = std::max(Kq.hi - km_d, Kq.mlo + km_d);
                                    S2_B[k][q] = S2_B[k][q] + (iv(km_d)*f0*B0[k][b] + iv::raw(kr_d*fa*BA[k][b], kr_d*fa*BA[k][b]));
                                }
                            } else {
                                iv hdm=0.5*dm, svm, cvm; sincos_iv(hdm, svm, cvm);
                                iv inv_svm=inv_iv(svm), cot_m=cvm*inv_svm, csc2_m=sq_iv(inv_svm);
                                iv hdb=0.5*db, svb, cvb; sincos_iv(hdb, svb, cvb);
                                iv csc2_b=inv_iv(sq_iv(svb)), cot_b=cvb/svb;
                                iv Cp_m=-0.5*csc2_m, Cp_b=-0.5*csc2_b, Cpp_b=0.5*cot_b*csc2_b;
                                iv xc_ns; if (adj_next||adj_prev) xc_ns = xcotx_pos(abs_iv(hdb));
                                for (int q=0; q<3; ++q) if (active_q[q]) {
                                    const iv &ajp=alps_g[j][q], &akp=alps_g[k][q];
                                    iv Km=cot_m*Pm[q], Ks=Cp_m*aj*Pm[q]+cot_m*ajp, Kt=-Cp_m*ak*Pm[q]-cot_m*akp;
                                    iv Kss=Cpp_b*aj2*Pb[q]+2.0*Cp_b*aj*ajp, Ktt=Cpp_b*ak2*Pb[q]+2.0*Cp_b*ak*akp;
                                    iv Kst=-Cpp_b*ajak*Pb[q]-Cp_b*(aj*akp+ak*ajp);
                                    double r2 = Kss.abs_hi()*hs2_2 + Kst.abs_hi()*hsht + Ktt.abs_hi()*ht2_2;
                                    iv inc_B = Km*f0*B0[k][b] + Ks*f1*B0[k][b] + Kt*f0*B1[k][b] + iv::raw(r2,r2)*(fa*BA[k][b]);
                                    if ((adj_next||adj_prev) && (grid_k[b+1] <= S_B1 || grid_k[b] >= S_B4 || (grid_k[b] >= S_B2 && grid_k[b+1] <= S_B3))) {
                                        iv K0 = 2.0*hull(ratio_ag[j][q], ratio_ag[k][q])*xc_ns;
                                        iv inc0 = K0*f0*B0[k][b];
                                        if (overlaps(inc_B, inc0)) inc_B = intersect(inc_B, inc0);
                                    }
                                    S2_B[k][q] = S2_B[k][q] + inc_B;
                                }
                            }
                        }
                    }
                }
            }
        }
        iv fac = iv(-0.5) / PI_IV;
        for (int k : {1,3,5}) for (int q=0; q<3; ++q) S2_B[k][q] = S2_B[k][q] * fac;
    }

    auto parseval_E = [&](const iv& l2, const iv re_m[MAX_M+1], const iv im_m[MAX_M+1]) -> double {
        iv s = 0.5*sq_iv(re_m[0]);
        for (int m=1; m<=M; ++m) s = s + (sq_iv(re_m[m]) + sq_iv(im_m[m]));
        iv raw = PI_IV*l2 - s;
        if (!raw.is_finite()) return std::numeric_limits<double>::infinity();
        return std::max(0.0, raw.hi);
    };
    double rEw[6], rEvt[6][3];
    for (int j=0; j<6; ++j) {
        rEw[j] = is_tiny[j] ? sqrt_nonneg(PI_IV*L2_w[j]).hi : sqrt_nonneg(iv(parseval_E(L2_w[j], W0_re[j], W0_im[j]))).hi;
        for (int q=0; q<3; ++q) {
            if (!active_q[q]) rEvt[j][q] = 0.0;
            else rEvt[j][q] = is_tiny[j] ? sqrt_nonneg(PI_IV*L2_vt[j][q]).hi : sqrt_nonneg(iv(parseval_E(L2_vt[j][q], VT0_re[j][q], VT0_im[j][q]))).hi;
        }
    }
    iv F_re[MAX_M+1], F_im[MAX_M+1], l2F(0.0); double rF_tri = 0.0;
    for (int j=0; j<6; ++j) { l2F = l2F + sq_iv(H_v[j])*L2_w[j]; rF_tri += H_v[j].abs_hi()*rEw[j]; }
    for (int m=0; m<=M; ++m) {
        iv sr(0.0), si(0.0);
        for (int j=0; j<6; ++j) { sr = sr + H_v[j]*W_re[j][m]; si = si + H_v[j]*W_im[j][m]; }
        F_re[m]=sr; F_im[m]=si;
    }
    double EF = std::min(parseval_E(l2F, F_re, F_im), rF_tri*rF_tri);

    iv FV_re[3][MAX_M+1], FV_im[3][MAX_M+1]; double EFV[3] = {0,0,0};
    for (int q=0; q<3; ++q) if (active_q[q]) {
        iv l2fv(0.0); double rFV_tri = 0.0;
        for (int j=0; j<6; ++j) {
            iv pw = H_g[j][q] + H_v[j]*c_jq[j][q], pvt = H_v[j];
            l2fv = l2fv + sq_iv(pw)*L2_w[j] + 2.0*pw*pvt*L2_wvt[j][q] + sq_iv(pvt)*L2_vt[j][q];
            for (int m=0; m<=M; ++m) {
                FV_re[q][m] = FV_re[q][m] + pw*W_re[j][m] + pvt*VT_re[j][q][m];
                FV_im[q][m] = FV_im[q][m] + pw*W_im[j][m] + pvt*VT_im[j][q][m];
            }
            double tsum = pw.abs_hi()*rEw[j] + pvt.abs_hi()*rEvt[j][q];
            if (is_tiny[j]) { rFV_tri += tsum; }
            else {
                iv fj0_re[MAX_M+1], fj0_im[MAX_M+1];
                for (int m=0; m<=M; ++m) { fj0_re[m]=pw*W0_re[j][m]+pvt*VT0_re[j][q][m]; fj0_im[m]=pw*W0_im[j][m]+pvt*VT0_im[j][q][m]; }
                iv l2j = sq_iv(pw)*L2_w[j] + 2.0*pw*pvt*L2_wvt[j][q] + sq_iv(pvt)*L2_vt[j][q];
                double ej = std::min(parseval_E(l2j, fj0_re, fj0_im), tsum*tsum);
                rFV_tri += sqrt_nonneg(iv(ej)).hi;
            }
        }
        EFV[q] = std::min(parseval_E(l2fv, FV_re[q], FV_im[q]), rFV_tri*rFV_tri);
    }

    Jet L0_j[6], Lx_j[6], Ly_j[6];
    for (int k : {1,3,5}) {
        iv rv = r_psi_j[k].v;
        iv rg[3] = {r_psi_j[k].g0, r_psi_j[k].g1, r_psi_j[k].g2};
        iv B_re[MAX_M+1], B_im[MAX_M+1], B0_re[MAX_M+1], B0_im[MAX_M+1];
        iv BV_re[3][MAX_M+1], BV_im[3][MAX_M+1], BV0_re[MAX_M+1], BV0_im[MAX_M+1];
        for (int m=0; m<=M; ++m) {
            B_re[m]=C_re[k][m]-rv*W_re[k][m]; B_im[m]=C_im[k][m]-rv*W_im[k][m];
            B0_re[m]=C0_re[k][m]-rv*W0_re[k][m]; B0_im[m]=C0_im[k][m]-rv*W0_im[k][m];
        }
        iv l2B = L2_c[k] - 2.0*rv*I_pw2[k] + sq_iv(rv)*L2_w[k];
        double EB = std::min(parseval_E(l2B, B_re, B_im), parseval_E(l2B, B0_re, B0_im));
        iv rt_b = sqrt_nonneg(iv(l2B.is_finite() ? std::max(0.0, l2B.hi) : std::numeric_limits<double>::infinity()));
        iv gL0[3];
        for (int q=0; q<3; ++q) if (active_q[q]) {
            for (int m=0; m<=M; ++m) {
                BV_re[q][m] = c_jq[k][q]*B_re[m] + CVT_re[k][q][m] - rv*VT_re[k][q][m] - rg[q]*W_re[k][m];
                BV_im[q][m] = c_jq[k][q]*B_im[m] + CVT_im[k][q][m] - rv*VT_im[k][q][m] - rg[q]*W_im[k][m];
                BV0_re[m] = c_jq[k][q]*B0_re[m] + CVT0_re[k][q][m] - rv*VT0_re[k][q][m] - rg[q]*W0_re[k][m];
                BV0_im[m] = c_jq[k][q]*B0_im[m] + CVT0_im[k][q][m] - rv*VT0_im[k][q][m] - rg[q]*W0_im[k][m];
            }
            iv l2p = L2_cvt[k][q] + sq_iv(rv)*L2_vt[k][q] + sq_iv(rg[q])*L2_w[k]
                     - 2.0*rv*I_pvt2[k][q] - 2.0*rg[q]*I_w_cvt[k][q] + 2.0*rv*rg[q]*L2_wvt[k][q];
            iv l2bv = sq_iv(c_jq[k][q].abs_hi()*rt_b + sqrt_nonneg(iv(l2p.is_finite() ? std::max(0.0, l2p.hi) : std::numeric_limits<double>::infinity())));
            double EBVq = std::min(parseval_E(l2bv, BV_re[q], BV_im[q]), parseval_E(l2bv, BV0_re, BV0_im));
            iv s1(0.0);
            for (int m=1; m<=M; ++m) s1 = s1 + ((FV_re[q][m]*B_re[m]+FV_im[q][m]*B_im[m]) + (F_re[m]*BV_re[q][m]+F_im[m]*BV_im[q][m])) / (double)m;
            double t1 = ((sqrt_nonneg(iv(EFV[q])*iv(EB)) + sqrt_nonneg(iv(EF)*iv(EBVq))) / (PI_IV*(double)(M+1))).hi;
            gL0[q] = s1 / PI_IV + iv::raw(t1, t1) + S2_B[k][q];
        }
        double radL = gL0[0].abs_hi()*rq[0] + gL0[1].abs_hi()*rq[1] + gL0[2].abs_hi()*rq[2];
        L0_j[k] = Jet(pt_ref.L0[k] + iv::raw(radL, radL), gL0[0], gL0[1], gL0[2]);

        Jet phi_k = 0.5*(t_ext[k] + t_ext[k+1]) + rot_j;
        Jet cp = cos_jet(phi_k), sp = sin_jet(phi_k);
        iv bzr = BZ_re[k] - rv*Z_re[k], bzi = BZ_im[k] - rv*Z_im[k];
        Jet bzr_j(bzr,
                  active_q[0]?(c_jq[k][0]*bzr + BZT_re[k][0] - rv*ZT_re[k][0] - rg[0]*Z_re[k]):iv(0.0),
                  active_q[1]?(c_jq[k][1]*bzr + BZT_re[k][1] - rv*ZT_re[k][1] - rg[1]*Z_re[k]):iv(0.0),
                  active_q[2]?(c_jq[k][2]*bzr + BZT_re[k][2] - rv*ZT_re[k][2] - rg[2]*Z_re[k]):iv(0.0));
        Jet bzi_j(bzi,
                  active_q[0]?(c_jq[k][0]*bzi + BZT_im[k][0] - rv*ZT_im[k][0] - rg[0]*Z_im[k]):iv(0.0),
                  active_q[1]?(c_jq[k][1]*bzi + BZT_im[k][1] - rv*ZT_im[k][1] - rg[1]*Z_im[k]):iv(0.0),
                  active_q[2]?(c_jq[k][2]*bzi + BZT_im[k][2] - rv*ZT_im[k][2] - rg[2]*Z_im[k]):iv(0.0));
        Lx_j[k] = (-tx[k])*(I_psi_s[k] - 0.5*I_psi_j[k]*ell_j[k]) + 2.0*(cp*bzr_j - sp*bzi_j);
        Ly_j[k] = (-ty[k])*(I_psi_s[k] - 0.5*I_psi_j[k]*ell_j[k]) + 2.0*(sp*bzr_j + cp*bzi_j);
    }

    iv a1=alphas_w[0], a3=alphas_w[1], a5=alphas_w[2];
    Jet W_tot = a1*W_fac_j[1] + a3*W_fac_j[3] + a5*W_fac_j[5];
    Jet G0_j = (a1*L0_j[1] + a3*L0_j[3] + a5*L0_j[5]) / W_tot;
    Jet Gx_j = (a1*Lx_j[1] + a3*Lx_j[3] + a5*Lx_j[5]) / W_tot;
    Jet Gy_j = (a1*Ly_j[1] + a3*Ly_j[3] + a5*Ly_j[5]) / W_tot;
    for (int m=0; m<6; ++m) out.Gb[m] = G0_j - Gx_j*Vx_j[m] - Gy_j*Vy_j[m];

    double diam_hi = 0.0;
    for (int a=0; a<6; ++a)
        for (int b=a+1; b<6; ++b)
            diam_hi = strict_max_ub(diam_hi, sqrt_nonneg(sq_iv(Vx_j[a].v-Vx_j[b].v) + sq_iv(Vy_j[a].v-Vy_j[b].v)).hi);
    double ell0_hi = ell_j[0].v.hi;
    if (!std::isfinite(ell0_hi) || ell0_hi <= 0.0) return out;
    iv d_inv_lb = iv(1.0)/(3.0*iv(ell0_hi)) - (inv_iv(ell_j[1].v) + inv_iv(ell_j[3].v) + inv_iv(ell_j[5].v)) / 3.0;
    out.Gunw_hi = (!std::isfinite(diam_hi) || !d_inv_lb.is_finite() || d_inv_lb.lo() <= 0.0)
                  ? std::numeric_limits<double>::infinity()
                  : ((iv(C_OSC_UPPER)*2.0*iv(diam_hi)) / iv(d_inv_lb.lo())).hi;
    out.ok = true;
    return out;
}



// ============================================================================
// 8. Unified Drivers: --selftest, --slab, --main
// ============================================================================
static int run_selftest() {
    // 1. Emit hex-exact FE_UPWARD enclosures of elementary iv functions for independent 128-bit Arb check!
    const double test_pts[][2] = {
        {0.0, 0.001}, {0.1, 0.15}, {0.5, 0.7}, {1.2, 1.8}, {2.5, 3.0},
        {-2.0, -1.3}, {-0.6, 0.4}, {3.1, 3.2}, {5.0, 6.2}, {10.0, 10.004}
    };
    printf("SELFTEST_IV_BEGIN\n");
    for (int i = 0; i < 10; ++i) {
        iv x = iv::from_bounds(test_pts[i][0], test_pts[i][1]);
        iv s, c; sincos_iv(x, s, c);
        printf("SINCOS %.17g %.17g %.17g %.17g %.17g %.17g\n", x.lo(), x.hi, s.lo(), s.hi, c.lo(), c.hi);
        if (x.lo() >= 0.0) {
            iv sq = sqrt_nonneg(x), cb = cbrt_nonneg(x);
            printf("ROOTS %.17g %.17g %.17g %.17g %.17g %.17g\n", x.lo(), x.hi, sq.lo(), sq.hi, cb.lo(), cb.hi);
        }
        if (x.lo() >= 0.0 && x.hi <= 3.0) {
            iv sc = sinc_pos(x), xc = xcotx_pos(x);
            printf("SCXC %.17g %.17g %.17g %.17g %.17g %.17g\n", x.lo(), x.hi, sc.lo(), sc.hi, xc.lo(), xc.hi);
        }
    }
    // Extreme root & acos boundary tests (including near 0, 1, -1, 1e-300, 1e100)
    const double ext_roots[][2] = {{0.0, 1e-300}, {1e-20, 1e-18}, {0.999999999999, 1.0}, {1e50, 1e51}};
    for (int i = 0; i < 4; ++i) {
        iv x = iv::from_bounds(ext_roots[i][0], ext_roots[i][1]);
        iv sq = sqrt_nonneg(x), cb = cbrt_nonneg(x);
        printf("ROOTS %.17g %.17g %.17g %.17g %.17g %.17g\n", x.lo(), x.hi, sq.lo(), sq.hi, cb.lo(), cb.hi);
    }
    const double ac_pts[][2] = {
        {-0.99, -0.8}, {-0.5, 0.2}, {0.7, 0.999}, {-1.0, -0.9999}, {0.9999, 1.0},
        {-1.0, -0.999999999999}, {0.999999999999, 1.0}, {0.9999999999999, 0.99999999999999}
    };
    for (int i = 0; i < 8; ++i) {
        iv x = iv::from_bounds(ac_pts[i][0], ac_pts[i][1]);
        iv a = acos_iv(x);
        printf("ACOS %.17g %.17g %.17g %.17g\n", x.lo(), x.hi, a.lo(), a.hi);
    }
    // Centered mid/rad invariant tests (including non-dyadic & tiny-width intervals)
    const double mr_pts[][2] = {
        {0.1, 0.3}, {1.0/3.0, 0.7}, {0.21875, 0.21875 + 1e-15}, {-1.3, 2.7}, {0.754, 0.7540000001}
    };
    for (int i = 0; i < 5; ++i) {
        iv x = iv::from_bounds(mr_pts[i][0], mr_pts[i][1]);
        double m = x.mid(), r = x.rad_around(m);
        printf("MIDRAD %.17g %.17g %.17g %.17g\n", x.lo(), x.hi, m, r);
    }
    // sincos_lin_ser5 pure-iv Taylor coefficient tests (dyadic and non-dyadic b)
    const double sl_cases[][3] = {
        {0.3, 0.31, 0.5}, {0.7, 0.72, -0.5}, {1.1, 1.15, 1.0}, {0.4, 0.45, 0.3}
    };
    for (int i = 0; i < 4; ++i) {
        iv a = iv::from_bounds(sl_cases[i][0], sl_cases[i][1]);
        double b = sl_cases[i][2];
        Ser5 ss, cs; sincos_lin_ser5(a, b, ss, cs);
        printf("SINCOS_LIN %.17g %.17g %.17g", a.lo(), a.hi, b);
        for (int k = 0; k < 5; ++k) printf(" %.17g %.17g", ss.c[k].lo(), ss.c[k].hi);
        for (int k = 0; k < 5; ++k) printf(" %.17g %.17g", cs.c[k].lo(), cs.c[k].hi);
        printf("\n");
    }
    // Referee counterexample check: tip half-width d0=d2=d4=7/32 on cell [9/32, 5/16], km=19/64
    {
        double d_ref = 7.0 / 32.0;
        Jet th[6], te[7], alps[6];
        if (jet_prevertices_checked(iv(d_ref), iv(d_ref), iv(d_ref), th, te, alps) != 0) std::abort();
        double s0 = S_B1, s1 = S_B2; // [9/32, 5/16]
        iv sm_iv = 0.5*(iv(s0)+iv(s1)), dsh_iv = 0.5*(iv(s1)-iv(s0));
        iv sb = iv::from_bounds(s0, s1), km_iv = sm_iv, dsm_iv = sm_iv - km_iv;
        // Arc j=0 (tip): compare old omitted-cubic W_m1 vs repaired cubic-inclusive W_m1
        {
            const Jet& aj = alps[0];
            iv h = aj.v * dsh_iv, two_h = 2.0 * h, h2 = sq_iv(h), h3 = h2*h, h4 = sq_iv(h2);
            double hup = h.hi, c4_fac = TWO_FIFTHS_UP * hup*hup*hup*hup*hup;
            iv two_h3_3 = (2.0 * h3) / 3.0, two_h5_5 = (iv(2.0) / 5.0) * (h4 * h), inv_a = inv_iv(aj.v);
            Ser5 wm, vtm[3], wb, vtb[3];
            w_vtilde_ser5(0, sm_iv, th, te, alps, wm, vtm);
            w_vtilde_ser5(0, sb, th, te, alps, wb, vtb);
            double ew_c = c4_fac * wb.c[4].abs_hi();
            iv cell_w0 = two_h*wm.c[0] + two_h3_3*wm.c[2] + iv::raw(ew_c, ew_c);
            double ds_km_up = (sb - km_iv).abs_hi();
            iv old_w1 = dsm_iv*cell_w0 + (two_h3_3*wm.c[1])*inv_a + iv::raw(ds_km_up*ew_c, ds_km_up*ew_c);
            double ew1_rem = dsh_iv.hi * ew_c;
            iv new_w1 = dsm_iv*cell_w0 + (two_h3_3*wm.c[1] + two_h5_5*wm.c[3])*inv_a + iv::raw(ew1_rem, ew1_rem);
            printf("COUNTEREX_WM1 %.17g %.17g %.17g %.17g\n", old_w1.lo(), old_w1.hi, new_w1.lo(), new_w1.hi);
        }
        // Arc j=1 (broad ramp): repaired cubic-inclusive C_m1
        {
            const Jet& aj = alps[1];
            iv h = aj.v * dsh_iv, two_h = 2.0 * h, h2 = sq_iv(h), h3 = h2*h, h4 = sq_iv(h2);
            double hup = h.hi, c4_fac = TWO_FIFTHS_UP * hup*hup*hup*hup*hup;
            iv two_h3_3 = (2.0 * h3) / 3.0, two_h5_5 = (iv(2.0) / 5.0) * (h4 * h), inv_a = inv_iv(aj.v);
            Ser5 wm, vtm[3], wb, vtb[3];
            w_vtilde_ser5(1, sm_iv, th, te, alps, wm, vtm);
            w_vtilde_ser5(1, sb, th, te, alps, wb, vtb);
            iv pm_iv; double ps_d; psi_val_slope_iv(s0, s1, sm_iv, pm_iv, ps_d);
            iv pm_box = intersect(pm_iv + iv::raw(std::abs(ps_d)*dsh_iv.hi, std::abs(ps_d)*dsh_iv.hi), iv::from_bounds(0.0, 1.0));
            iv dp = iv(ps_d) * inv_a;
            Ser5 pms(pm_iv, dp), pbs(pm_box, dp);
            Ser5 cwm = pms * wm, cwb = pbs * wb;
            double ec_c = c4_fac * cwb.c[4].abs_hi();
            iv cell_c0 = two_h*cwm.c[0] + two_h3_3*cwm.c[2] + iv::raw(ec_c, ec_c);
            double ec1_rem = dsh_iv.hi * ec_c;
            iv new_c1 = dsm_iv*cell_c0 + (two_h3_3*cwm.c[1] + two_h5_5*cwm.c[3])*inv_a + iv::raw(ec1_rem, ec1_rem);
            printf("COUNTEREX_CM1 %.17g %.17g\n", new_c1.lo(), new_c1.hi);
        }
    }
    // Verify coarse-boundary refinement across all grid/tier combinations
    {
        std::vector<double> g_gr = make_grid(1.60, 6e-5, 0.055);
        std::vector<double> g_lo = make_grid(1.85, 2e-4, 0.075);
        std::vector<double> g_vlo = make_grid(2.20, 5e-4, 0.11);
        std::vector<double> g_slab = make_grid(1.80, 8e-3, 0.08);
        (void)refine_grid_with_coarse(g_gr, GRID_K2D_HI, 15);
        (void)refine_grid_with_coarse(g_gr, GRID_K2D_LO, 9);
        (void)refine_grid_with_coarse(g_gr, GRID_K2D_VLO, 6);
        (void)refine_grid_with_coarse(g_lo, GRID_K2D_LO, 9);
        (void)refine_grid_with_coarse(g_lo, GRID_K2D_VLO, 6);
        (void)refine_grid_with_coarse(g_vlo, GRID_K2D_VLO, 6);
        (void)refine_grid_with_coarse(g_slab, GRID_K2D_VLO, 6);
        printf("GRID_REFINE OK\n");
    }
    // 1b. Verify BOTH phase branches (ax < 0.4 and ax >= 0.4) of filon_kernels_sc against 128-bit Arb
    {
        struct FCase { int m; double hlo, hhi; };
        const FCase fcases[] = {
            {1, 0.05, 0.05}, {5, 0.05, 0.051}, {19, 0.019, 0.020},
            {20, 0.020, 0.021}, {80, 0.0129, 0.0130}, {80, 0.05, 0.051}
        };
        for (const auto& fc : fcases) {
            iv h = iv::from_bounds(fc.hlo, fc.hhi);
            iv h2 = sq_iv(h), h3 = h2 * h, h4 = sq_iv(h2);
            iv sx, cx; sincos_iv((double)fc.m * h, sx, cx);
            iv I0, I1, I2, I3;
            filon_kernels_sc(fc.m, h, h2, h3, h4, h.hi, sx, cx, I0, I1, I2, I3);
            printf("FILON_KERN %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
                   fc.m, h.lo(), h.hi, I0.lo(), I0.hi, I1.lo(), I1.hi, I2.lo(), I2.hi, I3.lo(), I3.hi);
        }
    }
    // 1c. Reproduce referee broad-facet Filon I3 counterexample: d0=d2=d4=0.221, s in [1/4, 17/64], m=80
    {
        double d_ref = 0.221;
        Jet th[6], te[7], alps[6];
        if (jet_prevertices_checked(iv(d_ref), iv(d_ref), iv(d_ref), th, te, alps) != 0) std::abort();
        iv alps_v[6]; for (int j = 0; j < 6; ++j) alps_v[j] = alps[j].v;
        double s0 = 0.25, s1 = 17.0 / 64.0;
        iv sm_iv = 0.5*(iv(s0) + iv(s1)), dsh_iv = 0.5*(iv(s1) - iv(s0));
        iv sb = iv::from_bounds(s0, s1);
        iv h = alps_v[1] * dsh_iv, h2 = sq_iv(h), h3 = h2 * h, h4 = sq_iv(h2);
        double hup = h.hi, c4_fac = TWO_FIFTHS_UP * hup*hup*hup*hup*hup;
        Ser5 wm = w_only_ser5(1, sm_iv, alps_v), wb = w_only_ser5(1, sb, alps_v);
        double ew_c = c4_fac * wb.c[4].abs_hi();
        int m_ref = 80;
        iv sh1, ch1; sincos_iv(h, sh1, ch1);
        iv shm(0.0), chm(1.0);
        for (int m = 1; m <= m_ref; ++m) {
            iv nch = chm*ch1 - shm*sh1, nsh = shm*ch1 + chm*sh1;
            chm = nch; shm = nsh;
        }
        iv I0, I1, I2, I3;
        filon_kernels_sc(m_ref, h, h2, h3, h4, hup, shm, chm, I0, I1, I2, I3);
        iv iw_old = wm.c[1]*I1 + wm.c[3]*(-I3) + iv::raw(ew_c, ew_c);
        iv iw_new = wm.c[1]*I1 + wm.c[3]*I3 + iv::raw(ew_c, ew_c);
        printf("COUNTEREX_FILON_I3 %.17g %.17g %.17g %.17g\n",
               iw_old.lo(), iw_old.hi, iw_new.lo(), iw_new.hi);
    }
    // 1d. Unit-test strict_min_6 and strict_max_ub NaN/Inf rejection across all 6 vertex slots
    {
        double okv[6] = {1.5, 0.25, 3.0, 2.0, 0.5, 4.0};
        double mn = 0.0; int idx = -1;
        if (!strict_min_6(okv, mn, idx) || mn != 0.25 || idx != 1) std::abort();
        const double bads[3] = {
            std::numeric_limits<double>::quiet_NaN(),
            std::numeric_limits<double>::infinity(),
            -std::numeric_limits<double>::infinity()
        };
        for (int b = 0; b < 3; ++b) {
            for (int pos = 0; pos < 6; ++pos) {
                double tv[6] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
                tv[pos] = bads[b];
                if (strict_min_6(tv, mn, idx)) std::abort();
            }
        }
        if (std::isfinite(strict_max_ub(1.0, std::numeric_limits<double>::quiet_NaN()))) std::abort();
        if (std::isfinite(strict_max_ub(std::numeric_limits<double>::quiet_NaN(), 1.0))) std::abort();
        printf("NAN_GUARD OK\n");
    }
    // 2. Evaluate 3-fold symmetric point d0=d2=d4=0.221 (c = cos(3*0.221)) for Arb cross-check!
    GRID_PT_HI = make_grid(1.22, 4e-6, 0.022);
    iv eq[3] = {iv(1.0)/3.0, iv(1.0)/3.0, iv(1.0)/3.0};
    iv T_hi = iv(7540.0) / 10000.0;
    PtResult pt = eval_point_iv(0.221, 0.221, 0.221, eq, iv(0.1), T_hi, 80, GRID_PT_HI);
    printf("PT_3FOLD %.17g %.17g %.17g %.17g %.17g %.17g\n",
           pt.T.lo(), pt.T.hi, pt.ell[0].lo(), pt.ell[0].hi, pt.ell[1].lo(), pt.ell[1].hi);
    printf("PT_PHI %.17g %.17g %.17g %.17g\n",
           pt.Phi[0].lo(), pt.Phi[0].hi, pt.Gb[0].lo(), pt.Gb[0].hi);
    printf("SELFTEST_IV_END\n");
    return 0;
}

static int run_slab(long long T_num, long long d0_num) {
    GRID_GR_VLO = refine_grid_with_coarse(make_grid(1.80, 8e-3, 0.08), GRID_K2D_VLO, 6);
    GRID_GR_LO  = make_grid(1.85, 2e-4, 0.075);
    iv T_hi = iv((double)T_num) / 10000.0;
    double d0_cut = (double)d0_num / 1000.0;
    while (-(iv(d0_cut)*1000.0).mlo < (double)d0_num) d0_cut = std::nextafter(d0_cut, std::numeric_limits<double>::infinity());
    double d_max = 0.80;
    while (-(iv(d_max)*5.0).mlo < 4.0) d_max = std::nextafter(d_max, std::numeric_limits<double>::infinity());

    std::vector<std::pair<double,double>> s0s = {{0.0, d0_cut}};
    for (int lv=0; lv<3; ++lv) {
        std::vector<std::pair<double,double>> nxt;
        for (auto& p : s0s) { double m=0.5*(p.first+p.second); nxt.push_back({p.first,m}); nxt.push_back({m,p.second}); }
        s0s.swap(nxt);
    }
    struct Task { int mode; double a0,b0, a2,b2, a4,b4; };
    std::vector<Task> tasks;
    std::vector<std::pair<double,double>> dg = {{d0_cut, d_max}};
    for (int lv=0; lv<2; ++lv) {
        std::vector<std::pair<double,double>> nxt;
        for (auto& p : dg) { double m=0.5*(p.first+p.second); nxt.push_back({p.first,m}); nxt.push_back({m,p.second}); }
        dg.swap(nxt);
    }
    for (auto& s0 : s0s)
        for (auto& s2 : dg)
            for (auto& s4 : dg)
                if (s2.first <= s4.second) tasks.push_back({0, s0.first,s0.second, s2.first,s2.second, s4.first,s4.second});
    for (size_t i=0; i<s0s.size(); ++i)
        for (size_t j=i; j<s0s.size(); ++j)
            for (auto& s4 : dg)
                tasks.push_back({1, s0s[i].first,s0s[i].second, s0s[j].first,s0s[j].second, s4.first,s4.second});
    for (size_t i=0; i<s0s.size(); ++i)
        for (size_t j=i; j<s0s.size(); ++j)
            for (size_t k=j; k<s0s.size(); ++k)
                tasks.push_back({2, s0s[i].first,s0s[i].second, s0s[j].first,s0s[j].second, s0s[k].first,s0s[k].second});

    std::atomic<size_t> next_t{0};
    std::atomic<bool> any_fail{false};
    std::mutex mtx;
    long long tot_ord=0, tot_dom=0, tot_tp=0, tot_pass=0, tot_sp=0;
    double tot_min_margin = 1e9;
    auto t0 = std::chrono::steady_clock::now();
    int n_threads = std::min(16, std::max(1, (int)std::thread::hardware_concurrency()));

    auto worker = [&]() {
        check_fe_upward();
        iv eq[3] = {iv(1.0)/3.0, iv(1.0)/3.0, iv(1.0)/3.0};
        long long ord=0, dom=0, tprune=0, pass=0, splits=0;
        double min_margin = 1e9;
        while (!any_fail.load()) {
            size_t ti = next_t.fetch_add(1);
            if (ti >= tasks.size()) break;
            std::vector<Task> st = {tasks[ti]};
            while (!st.empty() && !any_fail.load()) {
                Task B = st.back(); st.pop_back();
                if (B.a0 > B.b2 || B.a2 > B.b4) { ord++; continue; }
                iv d0b = iv::from_bounds(B.a0, B.b0), d2b = iv::from_bounds(B.a2, B.b2), d4b = iv::from_bounds(B.a4, B.b4);
                bool active_q[3] = {false, B.mode == 0, B.mode <= 1};
                if (B.mode == 2) {
                    SlabRes bx = eval_slab_box(d0b, d2b, d4b, eq, 12, GRID_GR_LO);
                    if (bx.ok && std::isfinite(bx.Gunw_hi)) {
                        double lbs[6];
                        for (int m=0; m<6; ++m) {
                            lbs[m] = bx.Gb[m].is_finite()
                                     ? (bx.Gb[m] - iv(bx.Gunw_hi)).lo()
                                     : std::numeric_limits<double>::quiet_NaN();
                        }
                        double margin = 0.0; int wm = 0;
                        if (strict_min_6(lbs, margin, wm) && margin > 0.0) {
                            pass++; min_margin = std::min(min_margin, margin); continue;
                        }
                    }
                    std::lock_guard<std::mutex> lk(mtx);
                    printf("SLAB CASE C FAILED at [%.5f,%.5f]x[%.5f,%.5f]x[%.5f,%.5f]\n", B.a0,B.b0,B.a2,B.b2,B.a4,B.b4);
                    any_fail.store(true); break;
                }
                Jet th_c[6], te_c[7], al_c[6];
                int stp = slab_jet_prevertices(d0b, d2b, d4b, active_q, th_c, te_c, al_c);
                if (stp == 1) { dom++; continue; }
                double r2 = active_q[1] ? d2b.rad() : 0.0, r4 = active_q[2] ? d4b.rad() : 0.0;
                double rad = std::max(r2, r4);
                auto split_active = [&]() {
                    splits++;
                    if (active_q[1] && (r2 > 0.30*d2b.mid() || (B.b2 - B.a2) >= (B.b4 - B.a4))) {
                        double m=0.5*(B.a2+B.b2);
                        st.push_back({B.mode, B.a0,B.b0, B.a2,m, B.a4,B.b4});
                        st.push_back({B.mode, B.a0,B.b0, m,B.b2, B.a4,B.b4});
                    } else {
                        double m=0.5*(B.a4+B.b4);
                        st.push_back({B.mode, B.a0,B.b0, B.a2,B.b2, B.a4,m});
                        st.push_back({B.mode, B.a0,B.b0, B.a2,B.b2, m,B.b4});
                    }
                };
                if (stp == 2 || rad > 0.025 || (active_q[1] && r2 > 0.30*d2b.mid())) { split_active(); continue; }
                iv d2_pt = active_q[1] ? iv(d2b.mid()) : d2b;
                iv d4_pt = active_q[2] ? iv(d4b.mid()) : d4b;
                SlabRes pt = eval_slab_box(d0b, d2_pt, d4_pt, eq, 16, GRID_GR_LO);
                if (!pt.ok) { split_active(); continue; }
                iv alp[3]; pick_slab_alp(pt, alp);
                iv W_tot = alp[0]*pt.W_fac[1] + alp[1]*pt.W_fac[3] + alp[2]*pt.W_fac[5];
                iv G0 = (alp[0]*pt.L0[1] + alp[1]*pt.L0[3] + alp[2]*pt.L0[5]) / W_tot;
                iv Gx = (alp[0]*pt.Lx[1] + alp[1]*pt.Lx[3] + alp[2]*pt.Lx[5]) / W_tot;
                iv Gy = (alp[0]*pt.Ly[1] + alp[1]*pt.Ly[3] + alp[2]*pt.Ly[5]) / W_tot;
                for (int m=0; m<6; ++m) pt.Gb[m] = G0 - Gx*pt.Vx[m] - Gy*pt.Vy[m];
                SlabGradRes bx = eval_slab_grad_box(d0b, d2b, d4b, active_q, alp, pt, 8, GRID_GR_VLO);
                if (bx.ok) {
                    if (bx.T.is_finite() && bx.T.hi < T_hi.lo()) { tprune++; continue; }
                    if (std::isfinite(bx.Gunw_hi)) {
                        double lbs[6];
                        for (int m=0; m<6; ++m) {
                            double var = bx.Gb[m].g1.abs_hi()*r2 + bx.Gb[m].g2.abs_hi()*r4;
                            lbs[m] = (std::isfinite(var) && pt.Gb[m].is_finite())
                                     ? (pt.Gb[m] - iv(var) - iv(bx.Gunw_hi)).lo()
                                     : std::numeric_limits<double>::quiet_NaN();
                        }
                        double min_m = 0.0; int wm = 0;
                        if (strict_min_6(lbs, min_m, wm) && min_m > 0.0) {
                            pass++; min_margin = std::min(min_margin, min_m); continue;
                        }
                    }
                }
                if (rad < 1e-5) {
                    std::lock_guard<std::mutex> lk(mtx);
                    printf("SLAB FAILED mode=%d at [%.5f,%.5f]x[%.5f,%.5f]x[%.5f,%.5f]\n", B.mode, B.a0,B.b0,B.a2,B.b2,B.a4,B.b4);
                    any_fail.store(true); break;
                }
                split_active();
            }
        }
        std::lock_guard<std::mutex> lk(mtx);
        tot_ord+=ord; tot_dom+=dom; tot_tp+=tprune; tot_pass+=pass; tot_sp+=splits;
        tot_min_margin = std::min(tot_min_margin, min_margin);
    };
    std::vector<std::thread> ths;
    for (int t=0; t<n_threads; ++t) ths.emplace_back(worker);
    for (auto& th : ths) th.join();
    double el = std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
    long long tot_leaves = tot_ord + tot_dom + tot_tp + tot_pass;
    bool tree_ok = (tot_leaves == tot_sp + (long long)tasks.size());
    bool ok = (!any_fail.load()) && tree_ok;
    printf("SLAB_RESULT ALL_OK=%s TREE_OK=%s ELAPSED=%.2f ROOT_TASKS=%zu ORD=%lld DOM=%lld T_PRUNE=%lld PASS=%lld SPLITS=%lld LEAVES=%lld D0_CUT=%.17g D_MAX=%.17g MIN_MARGIN=%.6f\n",
           ok?"TRUE":"FALSE", tree_ok?"TRUE":"FALSE", el, tasks.size(), tot_ord, tot_dom, tot_tp, tot_pass, tot_sp, tot_leaves, d0_cut, d_max, tot_min_margin);
    return ok ? 0 : 1;
}

static int run_main_3d(long long T_num, long long d0_num) {
    iv T_hi = iv((double)T_num) / 10000.0;
    double T_hi_d = T_hi.lo();
    double d0_min = (double)d0_num / 1000.0;
    while (d0_min * 1000.0 > (double)d0_num) d0_min = std::nextafter(d0_min, 0.0);
    double d_max = 0.80;
    while (-(iv(d_max) * 5.0).mlo < 4.0) d_max = std::nextafter(d_max, std::numeric_limits<double>::infinity());

    GRID_T_VAL  = make_grid(2.6, 1.5e-3, 0.16);
    GRID_PT_LO  = make_grid(1.50, 3e-5, 0.05);
    GRID_PT_HI  = make_grid(1.22, 4e-6, 0.022);
    GRID_GR     = make_grid(1.60, 6e-5, 0.055);
    GRID_GR_LO  = make_grid(1.85, 2e-4, 0.075);
    GRID_GR_VLO = make_grid(2.20, 5e-4, 0.11);
    // Precompute coarse-boundary-aligned fine grids for every (grid, k2d_tier) combination
    std::vector<double> GR_T3    = refine_grid_with_coarse(GRID_GR,     GRID_K2D_HI,  15);
    std::vector<double> GR_T2    = refine_grid_with_coarse(GRID_GR,     GRID_K2D_LO,   9);
    std::vector<double> GR_T1    = refine_grid_with_coarse(GRID_GR,     GRID_K2D_VLO,  6);
    std::vector<double> GRLO_T1  = refine_grid_with_coarse(GRID_GR_LO,  GRID_K2D_VLO,  6);
    std::vector<double> GRVLO_T1 = refine_grid_with_coarse(GRID_GR_VLO, GRID_K2D_VLO,  6);

    auto t0 = std::chrono::steady_clock::now();
    std::vector<Box> queue = {{d0_min, d_max, d0_min, d_max, d0_min, d_max}};
    Counts pre;
    while (queue.size() < 512) {
        std::vector<Box> nxt;
        for (const auto& B : queue) {
            if (B.a0 > B.b2 || B.a2 > B.b4) { pre.ord++; continue; }
            int st = fast_T_val_prune(iv::from_bounds(B.a0,B.b0), iv::from_bounds(B.a2,B.b2), iv::from_bounds(B.a4,B.b4), T_hi);
            if (st == 1) { pre.dom++; continue; }
            if (st == 3) { pre.tprune++; continue; }
            double w0 = B.b0 - B.a0, w1 = B.b2 - B.a2, w2 = B.b4 - B.a4;
            pre.splits++;
            if (w0 >= w1 && w0 >= w2) { double m = 0.5*(B.a0+B.b0); nxt.push_back({B.a0,m,B.a2,B.b2,B.a4,B.b4}); nxt.push_back({m,B.b0,B.a2,B.b2,B.a4,B.b4}); }
            else if (w1 >= w2) { double m = 0.5*(B.a2+B.b2); nxt.push_back({B.a0,B.b0,B.a2,m,B.a4,B.b4}); nxt.push_back({B.a0,B.b0,m,B.b2,B.a4,B.b4}); }
            else { double m = 0.5*(B.a4+B.b4); nxt.push_back({B.a0,B.b0,B.a2,B.b2,B.a4,m}); nxt.push_back({B.a0,B.b0,B.a2,B.b2,m,B.b4}); }
        }
        queue.swap(nxt);
        if (queue.empty()) break;
    }

    int n_threads = std::min(16, std::max(1, (int)std::thread::hardware_concurrency()));
    std::atomic<bool> any_fail{false};
    std::mutex q_mtx, log_mtx;
    std::condition_variable q_cv;
    std::vector<Box> global_q(queue.begin(), queue.end());
    int active_workers = 0;
    std::atomic<long long> total_leaves_done{0};
    Counts total = pre;

    auto worker = [&]() {
        check_fe_upward();
        Counts loc;
        std::vector<Box> st_vec;
        while (!any_fail.load()) {
            if (st_vec.empty()) {
                std::unique_lock<std::mutex> lk(q_mtx);
                while (global_q.empty() && active_workers > 0 && !any_fail.load()) q_cv.wait(lk);
                if (global_q.empty() || any_fail.load()) { q_cv.notify_all(); break; }
                st_vec.push_back(global_q.back()); global_q.pop_back(); active_workers++;
            }
            while (!st_vec.empty() && !any_fail.load()) {
                if (st_vec.size() >= 3) {
                    std::unique_lock<std::mutex> lk(q_mtx, std::try_to_lock);
                    if (lk.owns_lock() && global_q.size() < (size_t)(4 * n_threads)) {
                        while (st_vec.size() > 1 && global_q.size() < (size_t)(4 * n_threads)) {
                            global_q.push_back(st_vec.front()); st_vec.erase(st_vec.begin());
                        }
                        q_cv.notify_all();
                    }
                }
                Box B = st_vec.back(); st_vec.pop_back();
                if (B.a0 > B.b2 || B.a2 > B.b4) { loc.ord++; continue; }
                iv d0b = iv::from_bounds(B.a0, B.b0), d2b = iv::from_bounds(B.a2, B.b2), d4b = iv::from_bounds(B.a4, B.b4);
                int stT = 0;
                if (B.b0 + B.b2 + B.b4 >= 0.38) stT = fast_T_val_prune(d0b, d2b, d4b, T_hi);
                else { Jet th_c[6], te_c[7], al_c[6]; stT = jet_prevertices_checked(d0b, d2b, d4b, th_c, te_c, al_c); }
                if (stT == 1) { loc.dom++; continue; }
                if (stT == 3) { loc.tprune++; continue; }

                double m0 = d0b.mid(), m2 = d2b.mid(), m4 = d4b.mid();
                double r0 = d0b.rad(), r2 = d2b.rad(), r4 = d4b.rad();
                double rad = std::max(r0, std::max(r2, r4));
                int split_ax = -1;
                if (stT == 2 || r0 > 0.30*m0 || r2 > 0.30*m2 || rad > 0.020) {
                    if (r0 > 0.30*m0) split_ax = 0;
                    else if (r2 > 0.30*m2) split_ax = 1;
                    else split_ax = (r0 >= r2 && r0 >= r4) ? 0 : (r2 >= r4 ? 1 : 2);
                } else {
                    iv eq[3] = {iv(1.0)/3.0, iv(1.0)/3.0, iv(1.0)/3.0};
                    PtResult pt0 = eval_point_iv(m0, m2, m4, eq, iv(0.0), T_hi, 16, GRID_GR_LO);
                    if (!pt0.ok) {
                        split_ax = (r0 >= r2 && r0 >= r4) ? 0 : (r2 >= r4 ? 1 : 2);
                    } else {
                        auto recompute_pt = [&](PtResult& pr, iv alp_o[3], iv& lam_o, double& min_lo, double& min_hi) {
                            pick_witness_from_pt(pr, m0, m2, m4, T_hi_d, alp_o, lam_o);
                            iv W_tot = alp_o[0]*pr.W_fac[1] + alp_o[1]*pr.W_fac[3] + alp_o[2]*pr.W_fac[5];
                            iv G0 = (alp_o[0]*pr.L0[1] + alp_o[1]*pr.L0[3] + alp_o[2]*pr.L0[5])/W_tot;
                            iv Gx = (alp_o[0]*pr.Lx[1] + alp_o[1]*pr.Lx[3] + alp_o[2]*pr.Lx[5])/W_tot;
                            iv Gy = (alp_o[0]*pr.Ly[1] + alp_o[1]*pr.Ly[3] + alp_o[2]*pr.Ly[5])/W_tot;
                            iv F0 = G0 - pr.U_diff_0/pr.D_inv, Fx = Gx - pr.U_diff_x/pr.D_inv, Fy = Gy - pr.U_diff_y/pr.D_inv;
                            double los[6], his[6];
                            for (int m=0; m<6; ++m) {
                                pr.Gb[m]  = G0 - Gx*pr.Vx[m] - Gy*pr.Vy[m];
                                pr.Phi[m] = F0 - Fx*pr.Vx[m] - Fy*pr.Vy[m] + lam_o*(T_hi - pr.T);
                                los[m] = pr.Phi[m].lo();
                                his[m] = pr.Phi[m].hi;
                            }
                            int i1 = 0, i2 = 0;
                            if (!strict_min_6(los, min_lo, i1) || !strict_min_6(his, min_hi, i2)) {
                                min_lo = -1.0; min_hi = -1.0;
                            }
                        };
                        iv alp[3], lam; double min_pt = 1e9, min_pt_hi = 1e9;
                        recompute_pt(pt0, alp, lam, min_pt, min_pt_hi);
                        if (min_pt_hi <= 0.0 || min_pt_hi < 350.0 * rad * rad) {
                            split_ax = (r0 >= r2 && r0 >= r4) ? 0 : (r2 >= r4 ? 1 : 2);
                        } else {
                            PtResult pt_use = pt0; bool use_hi = false;
                            if (min_pt < 0.0120) {
                                pt_use = eval_point_iv(m0, m2, m4, eq, iv(0.0), T_hi, 24, GRID_PT_LO);
                                if (pt_use.ok) recompute_pt(pt_use, alp, lam, min_pt, min_pt_hi);
                            }
                            if (pt_use.ok && min_pt_hi > 0.0 && min_pt_hi >= 350.0 * rad * rad && min_pt < 0.0020) {
                                pt_use = eval_point_iv(m0, m2, m4, eq, iv(0.0), T_hi, 48, GRID_PT_LO);
                                if (pt_use.ok) recompute_pt(pt_use, alp, lam, min_pt, min_pt_hi);
                            }
                            if (pt_use.ok && min_pt_hi > 0.0 && min_pt_hi >= 350.0 * rad * rad && min_pt < 0.0007) {
                                use_hi = true;
                                pt_use = eval_point_iv(m0, m2, m4, eq, iv(0.0), T_hi, 80, GRID_PT_HI);
                                if (pt_use.ok) recompute_pt(pt_use, alp, lam, min_pt, min_pt_hi);
                            }
                            if (!pt_use.ok || min_pt <= 0.0 || min_pt < 350.0 * rad * rad) {
                                split_ax = (r0 >= r2 && r0 >= r4) ? 0 : (r2 >= r4 ? 1 : 2);
                            } else {
                                int Mgr = use_hi ? 16 : (min_pt > 0.006 ? 6 : 10);
                                int k2d_tier = (min_pt < 0.0010) ? 3 : ((min_pt < 0.004) ? 2 : 1);
                                const auto& gr_use = (min_pt > 0.015) ? GRVLO_T1
                                                   : ((min_pt > 0.006) ? GRLO_T1
                                                   : (k2d_tier == 3 ? GR_T3 : (k2d_tier == 2 ? GR_T2 : GR_T1)));
                                BoxGradResult bx = eval_hybrid_v2_box(d0b, d2b, d4b, alp, lam, T_hi, pt_use, Mgr, gr_use, k2d_tier);
                                if (!bx.ok) {
                                    split_ax = (r0 >= r2 && r0 >= r4) ? 0 : (r2 >= r4 ? 1 : 2);
                                } else {
                                    double lbs_phi[6], lbs_dec[6];
                                    for (int m=0; m<6; ++m) {
                                        double var = bx.Phi[m].g0.abs_hi()*r0 + bx.Phi[m].g1.abs_hi()*r2 + bx.Phi[m].g2.abs_hi()*r4;
                                        lbs_phi[m] = (std::isfinite(var) && pt_use.Phi[m].is_finite())
                                                     ? (pt_use.Phi[m] - iv(var)).lo()
                                                     : std::numeric_limits<double>::quiet_NaN();
                                        double var_b = bx.Gb[m].g0.abs_hi()*r0 + bx.Gb[m].g1.abs_hi()*r2 + bx.Gb[m].g2.abs_hi()*r4;
                                        lbs_dec[m] = (std::isfinite(var_b) && std::isfinite(bx.Gunw_hi) && pt_use.Gb[m].is_finite())
                                                     ? (pt_use.Gb[m] - iv(var_b) - iv(bx.Gunw_hi)).lo()
                                                     : std::numeric_limits<double>::quiet_NaN();
                                    }
                                    double worst_lb = -1.0, worst_dec = -1.0; int wm = 0, wmd = 0;
                                    bool fin_phi = strict_min_6(lbs_phi, worst_lb, wm);
                                    bool fin_dec = strict_min_6(lbs_dec, worst_dec, wmd);
                                    if ((fin_phi && worst_lb > 0.0) || (fin_dec && worst_dec > 0.0)) {
                                        loc.pass++;
                                        long long ld = total_leaves_done.fetch_add(1) + 1;
                                        if (ld % 10000 == 0) {
                                            std::lock_guard<std::mutex> lk(log_mtx);
                                            printf("  [main3d] %lld PHI_PASS certified (%.1fs)\n", ld, std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
                                            fflush(stdout);
                                        }
                                        continue;
                                    }
                                    if (fin_phi || fin_dec) {
                                        const Jet& wJ = (fin_dec && (!fin_phi || worst_dec > worst_lb)) ? bx.Gb[wmd] : bx.Phi[wm];
                                        double c0 = wJ.g0.abs_hi()*r0 + 0.05*r0, c1 = wJ.g1.abs_hi()*r2 + 0.05*r2, c2 = wJ.g2.abs_hi()*r4 + 0.05*r4;
                                        split_ax = (std::isfinite(c0) && std::isfinite(c1) && std::isfinite(c2))
                                                   ? ((c0 >= c1 && c0 >= c2) ? 0 : (c1 >= c2 ? 1 : 2))
                                                   : ((r0 >= r2 && r0 >= r4) ? 0 : (r2 >= r4 ? 1 : 2));
                                    } else {
                                        split_ax = (r0 >= r2 && r0 >= r4) ? 0 : (r2 >= r4 ? 1 : 2);
                                    }
                                }
                            }
                        }
                    }
                }
                if (rad < 1e-6) {
                    std::lock_guard<std::mutex> lk(log_mtx);
                    printf("MAIN3D FAILED: box too small [%.6f,%.6f]x[%.6f,%.6f]x[%.6f,%.6f]\n", B.a0,B.b0,B.a2,B.b2,B.a4,B.b4);
                    any_fail.store(true); q_cv.notify_all(); break;
                }
                loc.splits++;
                if (split_ax == 0) { double m=0.5*(B.a0+B.b0); st_vec.push_back({B.a0,m,B.a2,B.b2,B.a4,B.b4}); st_vec.push_back({m,B.b0,B.a2,B.b2,B.a4,B.b4}); }
                else if (split_ax == 1) { double m=0.5*(B.a2+B.b2); st_vec.push_back({B.a0,B.b0,B.a2,m,B.a4,B.b4}); st_vec.push_back({B.a0,B.b0,m,B.b2,B.a4,B.b4}); }
                else { double m=0.5*(B.a4+B.b4); st_vec.push_back({B.a0,B.b0,B.a2,B.b2,B.a4,m}); st_vec.push_back({B.a0,B.b0,B.a2,B.b2,m,B.b4}); }
            }
            { std::lock_guard<std::mutex> lk(q_mtx); active_workers--; if (global_q.empty() && active_workers == 0) q_cv.notify_all(); }
        }
        std::lock_guard<std::mutex> lk(log_mtx);
        total.ord += loc.ord; total.dom += loc.dom; total.tprune += loc.tprune;
        total.pass += loc.pass; total.splits += loc.splits;
    };

    std::vector<std::thread> threads;
    for (int t=0; t<n_threads; ++t) threads.emplace_back(worker);
    for (auto& th : threads) th.join();
    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
    long long tot_leaves = total.ord + total.dom + total.tprune + total.pass;
    bool tree_ok = (tot_leaves == total.splits + 1);
    bool ok = (!any_fail.load()) && tree_ok;
    printf("MAIN3D_RESULT ALL_OK=%s TREE_OK=%s ELAPSED=%.2f THREADS=%d ORD=%lld DOM=%lld T_PRUNE=%lld PHI_PASS=%lld SPLITS=%lld LEAVES=%lld D0_MIN=%.17g D_MAX=%.17g\n",
           ok?"TRUE":"FALSE", tree_ok?"TRUE":"FALSE", elapsed, n_threads, total.ord, total.dom, total.tprune, total.pass, total.splits, tot_leaves, d0_min, d_max);
    return ok ? 0 : 1;
}

int main(int argc, char** argv) {
    check_fe_upward();
    init_trig_consts();
    if (argc < 2) {
        fprintf(stderr, "Usage: %s --selftest | --slab [T_num] [d0_num] | --main [T_num] [d0_num]\n", argv[0]);
        return 2;
    }
    if (std::strcmp(argv[1], "--selftest") == 0) return run_selftest();
    long long T_num  = (argc > 2) ? std::atoll(argv[2]) : 7540;
    long long d0_num = (argc > 3) ? std::atoll(argv[3]) : 4;
    if (std::strcmp(argv[1], "--slab") == 0) return run_slab(T_num, d0_num);
    if (std::strcmp(argv[1], "--main") == 0) return run_main_3d(T_num, d0_num);
    fprintf(stderr, "Unknown mode: %s\n", argv[1]);
    return 2;
}

'''


if __name__ == "__main__":
    main()
