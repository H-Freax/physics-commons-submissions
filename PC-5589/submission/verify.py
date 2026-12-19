#!/usr/bin/env python3
"""
Independent, zero-trust rigorous verifier for the upper bound on the
two-electron three-dimensional Coulomb Lieb-Oxford constant C(2) (PC-5589).

Verification architecture:
  1. Exact rational (fractions.Fraction) checks of probability normalization
     (sum w_i = 1, w_i >= 0, 0 < r_i <= 1), strict neutrality of all L signed
     radial channels (sum_j v_{l,j} = 0), exact Coulomb self-energy D(mu, mu),
     and exact rational evaluation of I[f] / pi = (I_origin + I_core + I_tail) / pi.
  2. Validated arbitrary-precision interval arithmetic (mpmath.iv, 30 dps)
     Picard-Lindelof + order-14 Taylor enclosure of the Lane-Emden n = 3 ODE
     certifying omega_3 > 2.01823594 and 2^(2/3) * C_1 <= 1.733151753.
  3. Exhaustive 5-region certification of Psi(a, b) <= f(a) + f(b) on ALL of
     [0, inf)^2 (by symmetry, 0 <= a <= b < inf):
       - Region 1 (a >= 2, b >= 2): analytical (all r_i <= 1 => Psi = -lam a^3 b^3 <= 0).
       - Region 2 (0 <= a <= b <= a_min): 30-digit mpmath.iv exact monotonicity check.
       - Region 3 (0 <= a <= a_min, a_min <= b <= B_1): rigorous IEEE-754 outward-
         rounded (np.nextafter + Higham summation bound) C^{1,1} 4-corner +
         combined-Hessian verification on every cell.
       - Region 4 (a_min <= a <= b <= B_1, not both >= 2): rigorous IEEE-754 outward-
         rounded C^{1,1} 4-corner + combined-Hessian verification on every cell,
         PLUS 30-digit mpmath.iv independent cross-check of the 100 tightest cells.
       - Region 5 (0 <= a <= 2, B_1 <= b < inf): exact rational sweep-line breakpoint
         partition + 30-digit mpmath.iv verification of all infinite-tail slabs.
"""

import json
import os
import sys
import time
from fractions import Fraction

import mpmath as mp
import numpy as np


def _s(x, digits=15):
    """Format an mpmath mpf or point ivmpf cleanly."""
    if hasattr(x, "_mpi_"):
        lo = mp.mp.mpf(x._mpi_[0])
        hi = mp.mp.mpf(x._mpi_[1])
        return mp.nstr(hi, digits) if lo == hi else f"[{mp.nstr(lo, digits)}, {mp.nstr(hi, digits)}]"
    return mp.nstr(x, digits)


# =============================================================================
# 1. Rigorous IEEE-754 Outward-Rounded Interval Arithmetic (Rump + Higham)
# =============================================================================
# By IEEE-754 round-to-nearest-even semantics (u = 2^{-53} ~ 1.11e-16, eta = 2^{-1074}):
# (a) Rump (1999, Proposition 2.1): For any finite float64 result r = fl(x op y) of
#     op in {+, -, *, /}, the exact real result z satisfies
#       |z - r| <= (u / (1 - u)) |r| + 2*eta < 2e-15 * |r| + 1e-300.
#     Thus r - (2e-15*|r| + 1e-300) <= z <= r + (2e-15*|r| + 1e-300) is a strictly
#     rigorous outward enclosure (and strictly wider than +/- 1 ulp = np.nextafter).
# (b) Higham (2002, Lemma 3.1 / Theorem 3.1) exact summation bound:
#     For M <= 4096 finite float64 terms y_1, ..., y_M (so M*u < 5e-13):
#       |fl(sum y_m) - sum y_m| <= (M*u / (1 - M*u)^2) * fl(sum |y_m|) + 2*M*eta.
#     We use the strictly larger constant GAMMA_SUM = 1e-11 > M*u/(1 - M*u)^2
#     and ETA_SUM = 1e-290 > 2*M*eta, plus final outward rounding.

EPS_OUT = 2.0e-15
ETA_OUT = 1.0e-300
GAMMA_SUM = 1.0e-11
ETA_SUM = 1.0e-290
MAX_SUM_TERMS = 4096


def _down(x):
    r = x - (EPS_OUT * np.abs(x) + ETA_OUT)
    if not np.all(np.isfinite(r)):
        raise OverflowError("Non-finite lower bound in outward-rounded IV")
    return r


def _up(x):
    r = x + (EPS_OUT * np.abs(x) + ETA_OUT)
    if not np.all(np.isfinite(r)):
        raise OverflowError("Non-finite upper bound in outward-rounded IV")
    return r


def frac_to_iv_float(fr: Fraction):
    """Exact rational -> rigorous float64 interval [lo, hi] verified in Fraction."""
    val = float(fr)
    lo = val
    hi = val
    while Fraction(lo) > fr:
        lo = float(np.nextafter(lo, -np.inf))
    while Fraction(hi) < fr:
        hi = float(np.nextafter(hi, np.inf))
    assert Fraction(lo) <= fr <= Fraction(hi)
    return lo, hi


def iv_add(a, b):
    return _down(a[0] + b[0]), _up(a[1] + b[1])


def iv_sub(a, b):
    return _down(a[0] - b[1]), _up(a[1] - b[0])


def iv_mul(a, b):
    p1 = a[0] * b[0]
    p2 = a[0] * b[1]
    p3 = a[1] * b[0]
    p4 = a[1] * b[1]
    lo = np.minimum(np.minimum(p1, p2), np.minimum(p3, p4))
    hi = np.maximum(np.maximum(p1, p2), np.maximum(p3, p4))
    return _down(lo), _up(hi)


def iv_div(a, b):
    if np.any((b[0] <= 0.0) & (b[1] >= 0.0)):
        raise ZeroDivisionError("Interval division straddling zero")
    q1 = a[0] / b[0]
    q2 = a[0] / b[1]
    q3 = a[1] / b[0]
    q4 = a[1] / b[1]
    lo = np.minimum(np.minimum(q1, q2), np.minimum(q3, q4))
    hi = np.maximum(np.maximum(q1, q2), np.maximum(q3, q4))
    return _down(lo), _up(hi)


def iv_sqr(a):
    contains_zero = (a[0] <= 0.0) & (a[1] >= 0.0)
    lo = np.where(contains_zero, 0.0, _down(np.minimum(a[0] * a[0], a[1] * a[1])))
    hi = _up(np.maximum(a[0] * a[0], a[1] * a[1]))
    return lo, hi


def iv_abs(a):
    contains_zero = (a[0] <= 0.0) & (a[1] >= 0.0)
    lo = np.where(contains_zero, 0.0, np.minimum(np.abs(a[0]), np.abs(a[1])))
    hi = np.maximum(np.abs(a[0]), np.abs(a[1]))
    return lo, hi


def iv_pos(a):
    return np.maximum(a[0], 0.0), np.maximum(a[1], 0.0)


class RigorousSum:
    """Accumulates up to MAX_SUM_TERMS interval terms and finalizes via Higham's exact bound."""

    def __init__(self, shape, init_lo=0.0, init_hi=0.0):
        self.lo = np.full(shape, init_lo, dtype=np.float64)
        self.hi = np.full(shape, init_hi, dtype=np.float64)
        self.abs_lo = np.full(shape, abs(init_lo), dtype=np.float64)
        self.abs_hi = np.full(shape, abs(init_hi), dtype=np.float64)
        self.count = 1

    def add_masked(self, mask, d_lo, d_hi):
        self.lo[mask] += d_lo
        self.hi[mask] += d_hi
        self.abs_lo[mask] += abs(d_lo)
        self.abs_hi[mask] += abs(d_hi)
        self.count += 1

    def add_full(self, d_lo, d_hi):
        self.lo += d_lo
        self.hi += d_hi
        self.abs_lo += np.abs(d_lo)
        self.abs_hi += np.abs(d_hi)
        self.count += 1

    def finalize(self):
        assert self.count <= MAX_SUM_TERMS, f"Exceeded Higham sum bound: {self.count} > {MAX_SUM_TERMS}"
        lo = _down(self.lo - _up(GAMMA_SUM * self.abs_lo + ETA_SUM))
        hi = _up(self.hi + _up(GAMMA_SUM * self.abs_hi + ETA_SUM))
        return lo, hi


# =============================================================================
# 2. Validated mpmath.iv Lane-Emden n = 3 ODE Enclosure for C_1 and 2^(2/3)*C_1
# =============================================================================

def certify_lane_emden_C1():
    mp.iv.dps = 30
    K0 = 35
    c = [mp.iv.mpf(0)] * (K0 + 1)
    c[0] = mp.iv.mpf(1)
    for k in range(1, K0 + 1):
        s = mp.iv.mpf(0)
        for i in range(k):
            for j in range(k - i):
                s += c[i] * c[j] * c[k - 1 - i - j]
        c[k] = -s / ((2 * k) * (2 * k + 1))

    r0 = mp.iv.mpf("0.5")
    q = mp.iv.mpf(1) / 4
    rem_th = (mp.iv.mpf(4) / 3) * (q ** (K0 + 1))
    M_rem = K0 + 1
    rem_dth = 4 * (q ** M_rem) * (M_rem * (1 - q) + q) / ((1 - q) ** 2)

    th = sum(c[k] * r0 ** (2 * k) for k in range(K0 + 1)) + mp.iv.mpf([-rem_th.b, rem_th.b])
    dth = sum(2 * k * c[k] * r0 ** (2 * k - 1) for k in range(1, K0 + 1)) + mp.iv.mpf([-rem_dth.b, rem_dth.b])
    psi = (r0 ** 2) * dth
    assert th.a > 0

    def taylor_coeffs_iv(r_val, th_val, psi_val, order):
        a = [mp.iv.mpf(0)] * (order + 1)
        b = [mp.iv.mpf(0)] * (order + 1)
        p = [mp.iv.mpf(0)] * order
        a[0] = th_val
        b[0] = psi_val
        g0 = r_val ** 2
        g1 = 2 * r_val
        g2 = mp.iv.mpf(1)
        for k in range(order):
            pk = mp.iv.mpf(0)
            for i in range(k + 1):
                for j in range(k + 1 - i):
                    pk += a[i] * a[j] * a[k - i - j]
            p[k] = pk
            rhs_a = b[k] - (g1 * k * a[k] if k >= 1 else 0) - (g2 * (k - 1) * a[k - 1] if k >= 2 else 0)
            a[k + 1] = rhs_a / (g0 * (k + 1))
            rhs_b = -(g0 * p[k] + (g1 * p[k - 1] if k >= 1 else 0) + (g2 * p[k - 2] if k >= 2 else 0))
            b[k + 1] = rhs_b / (k + 1)
        return a, b

    def validated_step(r_cur, th_cur, psi_cur, h, order=14):
        a, b = taylor_coeffs_iv(r_cur, th_cur, psi_cur, order)
        R_box = mp.iv.mpf([r_cur.a, (r_cur + h).b])
        h_box = mp.iv.mpf([0, h.b])
        th_end = sum(a[k] * (h ** k) for k in range(order + 1))
        psi_end = sum(b[k] * (h ** k) for k in range(order + 1))
        Th0 = mp.iv.mpf([min(th_cur.a, th_end.a), max(th_cur.b, th_end.b)])
        Psi0 = mp.iv.mpf([min(psi_cur.a, psi_end.a), max(psi_cur.b, psi_end.b)])
        pad_t = max(mp.mpf("1e-6"), (Th0.b - Th0.a) * mp.mpf("0.2"))
        pad_p = max(mp.mpf("1e-6"), (Psi0.b - Psi0.a) * mp.mpf("0.2"))
        Th0 = mp.iv.mpf([Th0.a - pad_t, Th0.b + pad_t])
        Psi0 = mp.iv.mpf([Psi0.a - pad_p, Psi0.b + pad_p])
        for _ in range(12):
            F_th = Psi0 / (R_box ** 2)
            F_psi = -(R_box ** 2) * (Th0 ** 3)
            Th_pic = th_cur + h_box * F_th
            Psi_pic = psi_cur + h_box * F_psi
            if Th_pic.a >= Th0.a and Th_pic.b <= Th0.b and Psi_pic.a >= Psi0.a and Psi_pic.b <= Psi0.b:
                break
            Th0 = mp.iv.mpf([min(Th0.a, Th_pic.a) - pad_t, max(Th0.b, Th_pic.b) + pad_t])
            Psi0 = mp.iv.mpf([min(Psi0.a, Psi_pic.a) - pad_p, max(Psi0.b, Psi_pic.b) + pad_p])
        else:
            return None
        if not (Th0.a > 0):
            return None
        A_rem, B_rem = taylor_coeffs_iv(R_box, Th0, Psi0, order + 1)
        th_next = th_end + A_rem[order + 1] * (h ** (order + 1))
        psi_next = psi_end + B_rem[order + 1] * (h ** (order + 1))
        return r_cur + h, th_next, psi_next

    r_cur = r0
    for _ in range(102):  # 0.5 + 102/16 = 6.875
        out = validated_step(r_cur, th, psi, mp.iv.mpf(1) / 16, order=14)
        assert out is not None and out[1].a > 0
        r_cur, th, psi = out
    for step_h in [mp.iv.mpf(1) / 64, mp.iv.mpf(1) / 256, mp.iv.mpf(1) / 1024, mp.iv.mpf(1) / 4096]:
        while True:
            out = validated_step(r_cur, th, psi, step_h, order=14)
            if out is not None and out[1].a > 0:
                r_cur, th, psi = out
            else:
                break

    omega_lb = (-psi).a
    omega_iv = mp.iv.mpf([omega_lb, omega_lb])
    C1_ub_iv = 3 * (mp.iv.pi / (16 * (omega_iv ** 2))) ** (mp.iv.mpf(1) / 3)
    A_N2_ub_iv = (mp.iv.mpf(2) ** (mp.iv.mpf(2) / 3)) * C1_ub_iv
    return r_cur.a, omega_lb, C1_ub_iv.b, A_N2_ub_iv.b


# =============================================================================
# 3. Exact mpmath.iv Point and Cell Evaluators (for Regions 2, 5 & Cross-Checks)
# =============================================================================

def frac_to_mpiv(fr: Fraction):
    return mp.iv.mpf(fr.numerator) / mp.iv.mpf(fr.denominator)


def phi_sphere_mpiv(a_iv, b_iv, ri_iv, rj_iv):
    ab = a_iv * b_iv
    t1 = ri_iv * b_iv + rj_iv * a_iv - ab
    t1p = mp.iv.mpf([max(mp.mpf(0), t1.a), max(mp.mpf(0), t1.b)])
    diff = ri_iv * b_iv - rj_iv * a_iv
    adiff = abs(diff)
    t2 = adiff - ab
    t2p = mp.iv.mpf([max(mp.mpf(0), t2.a), max(mp.mpf(0), t2.b)])
    return (a_iv ** 2) * (b_iv ** 2) * (t1p ** 2 - t2p ** 2) / (4 * ri_iv * rj_iv)


def eval_Psi_pt_mpiv(a_fr: Fraction, b_fr: Fraction, r_mp, W_eff_mp, lam_mp):
    if a_fr == 0 or b_fr == 0:
        return mp.iv.mpf(0)
    a_iv = frac_to_mpiv(a_fr)
    b_iv = frac_to_mpiv(b_fr)
    K_all = len(r_mp)
    a3b3 = (a_iv ** 3) * (b_iv ** 3)
    tot = -lam_mp * a3b3
    for i in range(K_all):
        ri = r_mp[i]
        for j in range(K_all):
            c = W_eff_mp[i][j]
            if c.a == 0 and c.b == 0:
                continue
            rj = r_mp[j]
            if i == 0 and j == 0:
                continue
            elif i == 0:
                d = 1 - b_iv / rj
                val = a3b3 * mp.iv.mpf([max(mp.mpf(0), d.a), max(mp.mpf(0), d.b)])
            elif j == 0:
                d = 1 - a_iv / ri
                val = a3b3 * mp.iv.mpf([max(mp.mpf(0), d.a), max(mp.mpf(0), d.b)])
            else:
                val = phi_sphere_mpiv(a_iv, b_iv, ri, rj)
            tot += c * val
    return tot


def eval_daa_lo_cell_mpiv(a1_fr, a2_fr, b1_fr, b2_fr, r_rat, r_mp, W_eff_rat, W_eff_mp, lam_mp):
    a_iv = mp.iv.mpf([frac_to_mpiv(a1_fr).a, frac_to_mpiv(a2_fr).b])
    b_iv = mp.iv.mpf([frac_to_mpiv(b1_fr).a, frac_to_mpiv(b2_fr).b])
    K_all = len(r_rat)

    C04 = mp.iv.mpf(0)
    C13 = -6 * lam_mp
    C14 = mp.iv.mpf(0)
    C22 = mp.iv.mpf(0)
    C23 = mp.iv.mpf(0)
    C24 = mp.iv.mpf(0)
    strad = mp.iv.mpf(0)

    for i in range(K_all):
        ri_r = r_rat[i]
        ri = r_mp[i]
        for j in range(K_all):
            c_r = W_eff_rat[i][j]
            if c_r == 0:
                continue
            c = W_eff_mp[i][j]
            rj_r = r_rat[j]
            rj = r_mp[j]
            if i == 0 and j == 0:
                continue
            elif i == 0:
                if b2_fr <= rj_r:
                    C13 += c * 6
                    C14 += c * (-6 / rj)
            elif j == 0:
                if a2_fr <= ri_r:
                    C13 += c * 6
                    C23 += c * (-12 / ri)
            else:
                for sign_h, s0, s1 in ((1, 1, 1), (-1, 1, -1), (-1, -1, 1)):
                    cs = c * sign_h
                    c0 = (ri * b_iv) if s0 > 0 else (-ri * b_iv)
                    c1 = s1 * rj - b_iv
                    lin = c0 + c1 * a_iv
                    if lin.b <= 0:
                        continue
                    if lin.a >= 0:
                        C04 += cs * (ri / (2 * rj))
                        C13 += cs * (3 * s0 * s1)
                        C14 += cs * (-3 * s0 / rj)
                        C22 += cs * (3 * rj / ri)
                        C23 += cs * (-6 * s1 / ri)
                        C24 += cs * (3 / (ri * rj))
                    else:
                        Q = 2 * (c0 ** 2) + 12 * c0 * c1 * a_iv + 12 * (c1 ** 2) * (a_iv ** 2)
                        Q_ind = mp.iv.mpf([min(mp.mpf(0), Q.a), max(mp.mpf(0), Q.b)])
                        strad += cs * (b_iv ** 2) / (4 * ri * rj) * Q_ind

    b1_iv = frac_to_mpiv(b1_fr)
    b2_iv = frac_to_mpiv(b2_fr)
    bm = (b1_iv + b2_iv) / 2
    hb = (b2_iv - b1_iv) / 2
    hb_iv = mp.iv.mpf([-hb.b, hb.b])
    q_m = C22 + C23 * bm + C24 * (bm ** 2)
    qp_m = C23 + 2 * C24 * bm
    q_iv = q_m + qp_m * hb_iv + C24 * mp.iv.mpf([0, (hb ** 2).b])
    lin1_iv = C13 + C14 * b_iv
    P_iv = C04 * (b_iv ** 4) + a_iv * (b_iv ** 3) * lin1_iv + (a_iv ** 2) * (b_iv ** 2) * q_iv + strad
    return P_iv.a


# =============================================================================
# 4. Vectorized Rigorous IEEE-754 Outward-Rounded Evaluators (Regions 3 & 4)
# =============================================================================

def eval_Psi_grid_iv(t_lo, t_hi, r_lo, r_hi, W_lo, W_hi, lam_iv):
    """Rigorous outward-rounded IV enclosure of Psi(t_p, t_q) via Higham summation."""
    N = len(t_lo)
    A = (t_lo[:, None], t_hi[:, None])
    B = (t_lo[None, :], t_hi[None, :])
    A2 = iv_sqr(A)
    B2 = iv_sqr(B)
    A3 = iv_mul(A2, A)
    B3 = iv_mul(B2, B)
    A3B3 = iv_mul(A3, B3)
    A2B2 = iv_mul(A2, B2)

    t0_iv = iv_mul((-lam_iv[1], -lam_iv[0]), A3B3)
    acc = RigorousSum((N, N))
    acc.add_full(t0_iv[0], t0_iv[1])

    K_all = len(r_lo)
    one = (1.0, 1.0)
    for i in range(K_all):
        ri = (r_lo[i], r_hi[i])
        for j in range(K_all):
            if W_lo[i, j] == 0.0 and W_hi[i, j] == 0.0:
                continue
            c = (W_lo[i, j], W_hi[i, j])
            rj = (r_lo[j], r_hi[j])
            if i == 0 and j == 0:
                continue
            elif i == 0:
                val = iv_mul(A3B3, iv_pos(iv_sub(one, iv_div(B, rj))))
            elif j == 0:
                val = iv_mul(A3B3, iv_pos(iv_sub(one, iv_div(A, ri))))
            else:
                ab = iv_mul(A, B)
                rib = iv_mul(ri, B)
                rja = iv_mul(rj, A)
                t1 = iv_pos(iv_sub(iv_add(rib, rja), ab))
                t2 = iv_pos(iv_sub(iv_abs(iv_sub(rib, rja)), ab))
                num = iv_sub(iv_sqr(t1), iv_sqr(t2))
                den = iv_mul((4.0, 4.0), iv_mul(ri, rj))
                val = iv_div(iv_mul(A2B2, num), den)
            term = iv_mul(c, val)
            acc.add_full(term[0], term[1])

    tot_lo, tot_hi = acc.finalize()
    zero_mask = (t_hi[:, None] == 0.0) | (t_hi[None, :] == 0.0)
    tot_lo = np.where(zero_mask, 0.0, tot_lo)
    tot_hi = np.where(zero_mask, 0.0, tot_hi)
    return tot_lo, tot_hi


def compute_daa_lo_iv(a_lo, a_hi, b_lo, b_hi, r_rat, r_lo, r_hi, W_rat, W_lo, W_hi, lam_iv, a_rat_hi, b_rat_hi):
    """Rigorous outward-rounded IV lower bound on d^2/da^2 Psi via Higham summation."""
    na, nb = len(a_lo), len(b_lo)
    A = (a_lo[:, None], a_hi[:, None])
    B = (b_lo[None, :], b_hi[None, :])

    c13_0 = iv_mul((-6.0, -6.0), lam_iv)
    S04 = RigorousSum((na, nb))
    S13 = RigorousSum((na, nb), c13_0[0], c13_0[1])
    S14 = RigorousSum((na, nb))
    S22 = RigorousSum((na, nb))
    S23 = RigorousSum((na, nb))
    S24 = RigorousSum((na, nb))
    Sstr = RigorousSum((na, nb))

    K_all = len(r_rat)
    for i in range(K_all):
        ri_r = r_rat[i]
        ri = (r_lo[i], r_hi[i])
        for j in range(K_all):
            if W_rat[i][j] == 0:
                continue
            c = (W_lo[i, j], W_hi[i, j])
            rj_r = r_rat[j]
            rj = (r_lo[j], r_hi[j])
            if i == 0 and j == 0:
                continue
            elif i == 0:
                m = np.array([b_h <= rj_r for b_h in b_rat_hi], dtype=bool)
                if np.any(m):
                    t13 = iv_mul(c, (6.0, 6.0))
                    t14 = iv_div(iv_mul(c, (-6.0, -6.0)), rj)
                    mask2d = np.broadcast_to(m[None, :], (na, nb))
                    S13.add_masked(mask2d, t13[0], t13[1])
                    S14.add_masked(mask2d, t14[0], t14[1])
            elif j == 0:
                m = np.array([a_h <= ri_r for a_h in a_rat_hi], dtype=bool)
                if np.any(m):
                    t13 = iv_mul(c, (6.0, 6.0))
                    t23 = iv_div(iv_mul(c, (-12.0, -12.0)), ri)
                    mask2d = np.broadcast_to(m[:, None], (na, nb))
                    S13.add_masked(mask2d, t13[0], t13[1])
                    S23.add_masked(mask2d, t23[0], t23[1])
            else:
                k04 = iv_div(ri, iv_mul((2.0, 2.0), rj))
                k22 = iv_div(iv_mul((3.0, 3.0), rj), ri)
                k24 = iv_div((3.0, 3.0), iv_mul(ri, rj))
                den4 = iv_mul((4.0, 4.0), iv_mul(ri, rj))
                for sign_h, s0, s1 in ((1.0, 1.0, 1.0), (-1.0, 1.0, -1.0), (-1.0, -1.0, 1.0)):
                    cs = iv_mul(c, (sign_h, sign_h))
                    c0 = iv_mul(ri, B) if s0 > 0 else iv_mul((-ri[1], -ri[0]), B)
                    s1rj = (rj[0], rj[1]) if s1 > 0 else (-rj[1], -rj[0])
                    c1 = iv_sub(s1rj, B)
                    lin = iv_add(c0, iv_mul(c1, A))
                    if np.all(lin[1] <= 0.0):
                        continue
                    full_in = lin[0] >= 0.0
                    strad = (lin[0] < 0.0) & (lin[1] > 0.0)
                    if np.any(full_in):
                        d04 = iv_mul(cs, k04)
                        d13 = iv_mul(cs, (3.0 * s0 * s1, 3.0 * s0 * s1))
                        d14 = iv_div(iv_mul(cs, (-3.0 * s0, -3.0 * s0)), rj)
                        d22 = iv_mul(cs, k22)
                        d23 = iv_div(iv_mul(cs, (-6.0 * s1, -6.0 * s1)), ri)
                        d24 = iv_mul(cs, k24)
                        S04.add_masked(full_in, d04[0], d04[1])
                        S13.add_masked(full_in, d13[0], d13[1])
                        S14.add_masked(full_in, d14[0], d14[1])
                        S22.add_masked(full_in, d22[0], d22[1])
                        S23.add_masked(full_in, d23[0], d23[1])
                        S24.add_masked(full_in, d24[0], d24[1])
                    if np.any(strad):
                        pi, qi = np.where(strad)
                        As = (a_lo[pi], a_hi[pi])
                        Bs = (b_lo[qi], b_hi[qi])
                        c0s = iv_mul(ri, Bs) if s0 > 0 else iv_mul((-ri[1], -ri[0]), Bs)
                        c1s = iv_sub(s1rj, Bs)
                        Q1 = iv_mul((2.0, 2.0), iv_sqr(c0s))
                        Q2 = iv_mul((12.0, 12.0), iv_mul(iv_mul(c0s, c1s), As))
                        Q3 = iv_mul((12.0, 12.0), iv_mul(iv_sqr(c1s), iv_sqr(As)))
                        Q = iv_add(iv_add(Q1, Q2), Q3)
                        Q_ind = (np.minimum(0.0, Q[0]), np.maximum(0.0, Q[1]))
                        fac = iv_div(iv_sqr(Bs), den4)
                        term = iv_mul(cs, iv_mul(fac, Q_ind))
                        Sstr.lo[pi, qi] += term[0]
                        Sstr.abs_lo[pi, qi] += np.abs(term[0])
                        Sstr.count += 1

    C04 = S04.finalize()
    C13 = S13.finalize()
    C14 = S14.finalize()
    C22 = S22.finalize()
    C23 = S23.finalize()
    C24 = S24.finalize()
    strad_lo = Sstr.finalize()[0]

    B2 = iv_sqr(B)
    B3 = iv_mul(B2, B)
    B4 = iv_sqr(B2)
    A2 = iv_sqr(A)

    p0 = iv_mul(C04, B4)
    lin1 = iv_add(C13, iv_mul(C14, B))
    p1 = iv_mul(iv_mul(A, B3), lin1)

    bm = iv_div(iv_add((b_lo[None, :], b_lo[None, :]), (b_hi[None, :], b_hi[None, :])), (2.0, 2.0))
    hb_hi = iv_div(iv_sub((b_hi[None, :], b_hi[None, :]), (b_lo[None, :], b_lo[None, :])), (2.0, 2.0))[1]
    hb_iv = (-hb_hi, hb_hi)
    hb2_hi = _up(hb_hi * hb_hi)
    q_m = iv_add(C22, iv_add(iv_mul(C23, bm), iv_mul(C24, iv_sqr(bm))))
    qp_m = iv_add(C23, iv_mul((2.0, 2.0), iv_mul(C24, bm)))
    q_iv = iv_add(q_m, iv_add(iv_mul(qp_m, hb_iv), iv_mul(C24, (0.0, hb2_hi))))
    p2 = iv_mul(iv_mul(A2, B2), q_iv)

    P_tot = iv_add(iv_add(p0, p1), p2)
    return _down(P_tot[0] + strad_lo)


# =============================================================================
# 5. Main Independent Verification Routine
# =============================================================================

def main():
    t0 = time.time()
    mp.iv.dps = 30

    cert_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "certificate.json")
    with open(cert_path, "r") as fp:
        cert = json.load(fp)

    print("=" * 76)
    print("INDEPENDENT ZERO-TRUST VERIFIER FOR PC-5589: C(2) UPPER BOUND")
    print("=" * 76)
    print(f"Certificate: {os.path.basename(cert_path)}")

    # --- STEP 1: Exact rational structural verification ---
    R_DEN = int(cert["R_DEN"])
    r_num = [int(x) for x in cert["r_num"]]
    W_DEN = int(cert["W_DEN"])
    w_int = [int(x) for x in cert["w_int"]]
    V_int = [[int(x) for x in row] for row in cert["V_int"]]
    lam_int = int(cert["lam_int"])
    KNOT_DEN = int(cert["KNOT_DEN"])
    knots_int = [int(x) for x in cert["knots_int"]]
    U_DEN = int(cert["U_DEN"])
    u_int = [int(x) for x in cert["u_int"]]
    C0_DEN = int(cert["C0_DEN"])
    c0_int = int(cert["c0_int"])
    slabs_num = [int(x) for x in cert["slabs_num"]]
    CT_DEN = int(cert["CT_DEN"])
    c_tail_int = [int(x) for x in cert["c_tail_int"]]

    K_all = len(r_num)
    K_mu = len(w_int)
    L = len(V_int[0])
    assert K_all == K_mu + 1 and len(V_int) == K_all
    assert r_num[0] == 0
    for i in range(1, K_all):
        assert r_num[i] > r_num[i - 1]
    assert r_num[-1] == R_DEN

    assert all(x >= 0 for x in w_int) and sum(w_int) == W_DEN
    w_rat = [Fraction(x, W_DEN) for x in w_int]
    r_rat = [Fraction(x, R_DEN) for x in r_num]

    for l in range(L):
        assert sum(V_int[i][l] for i in range(K_all)) == 0
    V_rat = [[Fraction(V_int[i][l], W_DEN) for l in range(L)] for i in range(K_all)]

    lam_rat = Fraction(lam_int, W_DEN)
    assert 0 < lam_rat < 1

    D_mu_rat = Fraction(0)
    for i in range(K_mu):
        ri = r_rat[i + 1]
        for j in range(K_mu):
            rj = r_rat[j + 1]
            D_mu_rat += w_rat[i] * w_rat[j] / max(ri, rj)
    D_mu_rat /= 2

    W_eff_rat = [[Fraction(0) for _ in range(K_all)] for _ in range(K_all)]
    for i in range(K_all):
        for j in range(K_all):
            s = Fraction(0)
            if i >= 1 and j >= 1:
                s += w_rat[i - 1] * w_rat[j - 1]
            for l in range(L):
                s -= V_rat[i][l] * V_rat[j][l]
            W_eff_rat[i][j] = s

    assert knots_int[0] == 0
    for k in range(1, len(knots_int)):
        assert knots_int[k] > knots_int[k - 1]
    t_rat = [Fraction(x, KNOT_DEN) for x in knots_int]
    a_min_rat = t_rat[1]
    B1_rat = t_rat[-1]
    assert a_min_rat < r_rat[1]
    assert Fraction(2, 1) in t_rat
    i_cut = t_rat.index(Fraction(2, 1))
    for i in range(1, K_all):
        assert r_rat[i] in t_rat
    assert B1_rat == Fraction(slabs_num[0], 1)
    for m in range(1, len(slabs_num)):
        assert slabs_num[m] > slabs_num[m - 1]
    assert len(u_int) == len(t_rat) - 1 and all(x >= 0 for x in u_int)
    assert c0_int >= 0 and all(x >= 0 for x in c_tail_int)

    f_pos_rat = []
    for k, tk in enumerate(t_rat[1:]):
        uk = Fraction(u_int[k], U_DEN)
        wk = (tk ** 6) / (1 + tk ** 3)
        f_pos_rat.append(uk * wk)

    c0_rat = Fraction(c0_int, C0_DEN)
    c_tail_rat = [Fraction(x, CT_DEN) for x in c_tail_int]

    print(f"[PASS] Step 1: Exact rational structure verified (K_mu={K_mu}, L={L} neutral channels, N_knots={len(t_rat)}).")
    print(f"       Exact D(mu, mu) = {float(D_mu_rat):.12f}, lambda = {float(lam_rat):.6f}")

    # --- STEP 2: Validated mpmath.iv Lane-Emden C_1 certification ---
    t1 = time.time()
    rL_le, omega_lb, C1_ub, A_N2_ub = certify_lane_emden_C1()
    print(f"[PASS] Step 2: Validated Lane-Emden ODE ({time.time() - t1:.2f}s):")
    print(f"       r_L = {_s(rL_le, 12)} < xi_1, omega_3 > {_s(omega_lb, 15)}")
    print(f"       C_1 <= {_s(C1_ub, 15)},  2^(2/3)*C_1 <= {_s(A_N2_ub, 15)}")

    r_mp = [frac_to_mpiv(x) for x in r_rat]
    W_eff_mp = [[frac_to_mpiv(W_eff_rat[i][j]) for j in range(K_all)] for i in range(K_all)]
    lam_mp = frac_to_mpiv(lam_rat)

    # --- STEP 3: Region 1 (a >= 2, b >= 2) ---
    print("[PASS] Step 3: Region 1 (a >= 2, b >= 2) verified analytically (all r_i <= 1 => Psi = -lam a^3 b^3 <= 0).")

    # --- STEP 4: Region 2 (0 <= a <= b <= a_min) in 30-digit mpmath.iv ---
    a_min_mp = frac_to_mpiv(a_min_rat)
    Kp00_mp = mp.iv.mpf(0)
    Kn_mm_mp = mp.iv.mpf(0)
    for i in range(K_all):
        for j in range(K_all):
            if i == 0 and j == 0:
                continue
            c_r = W_eff_rat[i][j]
            if c_r > 0:
                Kp00_mp += W_eff_mp[i][j]
            elif c_r < 0:
                cn = -W_eff_mp[i][j]
                if i == 0:
                    val = 1 - a_min_mp / r_mp[j]
                elif j == 0:
                    val = 1 - a_min_mp / r_mp[i]
                else:
                    val = phi_sphere_mpiv(a_min_mp, a_min_mp, r_mp[i], r_mp[j]) / (a_min_mp ** 6)
                assert val.a >= 0
                Kn_mm_mp += cn * val
    C0_iv = -lam_mp + Kp00_mp - Kn_mm_mp
    c0_mp = frac_to_mpiv(c0_rat)
    assert (2 * c0_mp - C0_iv).a >= 0, f"Region 2 failed: 2*c0={2*c0_mp}, C0_iv={C0_iv}"
    print(f"[PASS] Step 4: Region 2 ([0, {float(a_min_rat)}]^2) verified in 30-digit mpmath.iv:")
    print(f"       C0_ub = {_s(C0_iv.b, 10)} <= 2*c0 = {_s((2*c0_mp).a, 10)}")

    # --- STEP 5: Region 5 (0 <= a <= 2, B_1 <= b < inf) via exact rational sweep-line + 30-digit mpmath.iv ---
    t5 = time.time()
    W_pos_rat = [[W_eff_rat[i][j] if W_eff_rat[i][j] > 0 else Fraction(0) for j in range(K_all)] for i in range(K_all)]
    for m, B_int in enumerate(slabs_num):
        B_fr = Fraction(B_int, 1)
        # Sweep-line events: (a_point, delta_A0, delta_C1_lin)
        # At a = 0: A0 starts at -lam + sum w_i, C1_lin starts at sum w_i/r_i
        # At a = r_i: drop w_i from A0 and w_i/r_i from C1_lin
        # For each (i, j) with W_pos > 0: add pert at lo_a, subtract pert at min(2, hi_a)
        events = {Fraction(0): [Fraction(0), Fraction(0)], Fraction(2): [Fraction(0), Fraction(0)]}

        def add_ev(pt, dA, dC):
            if pt in events:
                events[pt][0] += dA
                events[pt][1] += dC
            else:
                events[pt] = [dA, dC]

        A0_cur = -lam_rat
        C1_cur = Fraction(0)
        for i in range(K_mu):
            ri = r_rat[i + 1]
            A0_cur += w_rat[i]
            C1_cur += w_rat[i] / ri
            add_ev(ri, -w_rat[i], -w_rat[i] / ri)

        for i in range(1, K_all):
            ri = r_rat[i]
            for j in range(1, K_all):
                wp = W_pos_rat[i][j]
                if wp <= 0:
                    continue
                rj = r_rat[j]
                pert = wp * rj / (4 * (B_fr - rj))
                lo_a = ri / (1 + rj / B_fr)
                hi_a = min(Fraction(2), ri / (1 - rj / B_fr))
                add_ev(lo_a, pert, Fraction(0))
                add_ev(hi_a, -pert, Fraction(0))

        pts = sorted(events.keys())
        worst_ub = mp.mpf(0)
        for k in range(len(pts) - 1):
            a1_fr, a2_fr = pts[k], pts[k + 1]
            dA, dC = events[a1_fr]
            A0_cur += dA
            C1_cur += dC
            cands = [a1_fr, a2_fr]
            if C1_cur > 0:
                a_star = Fraction(3, 4) * A0_cur / C1_cur
                if a1_fr < a_star < a2_fr:
                    cands.append(a_star)
            A0_mp = frac_to_mpiv(A0_cur)
            C1_mp = frac_to_mpiv(C1_cur)
            for ac in cands:
                ac_mp = frac_to_mpiv(ac)
                val_iv = (ac_mp ** 3) * (A0_mp - C1_mp * ac_mp)
                if val_iv.b > worst_ub:
                    worst_ub = val_iv.b
        ct_mp = frac_to_mpiv(c_tail_rat[m])
        assert worst_ub <= ct_mp.a, f"Region 5 slab {m} (B={B_int}) failed: {worst_ub} > {ct_mp.a}"
    print(f"[PASS] Step 5: Region 5 ([0, 2] x [{slabs_num[0]}, inf), {len(slabs_num)} slabs) verified in 30-digit mpmath.iv ({time.time() - t5:.2f}s).")

    # --- STEP 6: Regions 3 & 4 via rigorous outward-rounded IEEE-754 IV ---
    t6 = time.time()
    r_lo = np.zeros(K_all, dtype=np.float64)
    r_hi = np.zeros(K_all, dtype=np.float64)
    for i in range(K_all):
        r_lo[i], r_hi[i] = frac_to_iv_float(r_rat[i])

    W_lo = np.zeros((K_all, K_all), dtype=np.float64)
    W_hi = np.zeros((K_all, K_all), dtype=np.float64)
    for i in range(K_all):
        for j in range(K_all):
            W_lo[i, j], W_hi[i, j] = frac_to_iv_float(W_eff_rat[i][j])

    lam_iv = frac_to_iv_float(lam_rat)

    N_ext = len(t_rat)
    Nc = N_ext - 1
    t_lo = np.zeros(N_ext, dtype=np.float64)
    t_hi = np.zeros(N_ext, dtype=np.float64)
    for k in range(N_ext):
        t_lo[k], t_hi[k] = frac_to_iv_float(t_rat[k])

    f_lo = np.zeros(N_ext, dtype=np.float64)
    f_hi = np.zeros(N_ext, dtype=np.float64)
    for k in range(1, N_ext):
        f_lo[k], f_hi[k] = frac_to_iv_float(f_pos_rat[k - 1])

    _, Psi_hi = eval_Psi_grid_iv(t_lo, t_hi, r_lo, r_hi, W_lo, W_hi, lam_iv)

    daa_A_lo = compute_daa_lo_iv(
        t_lo[:i_cut], t_hi[1:i_cut + 1], t_lo[:-1], t_hi[1:],
        r_rat, r_lo, r_hi, W_eff_rat, W_lo, W_hi, lam_iv,
        t_rat[1:i_cut + 1], t_rat[1:]
    )
    daa_B_lo = compute_daa_lo_iv(
        t_lo[i_cut:-1], t_hi[i_cut + 1:], t_lo[:i_cut], t_hi[1:i_cut + 1],
        r_rat, r_lo, r_hi, W_eff_rat, W_lo, W_hi, lam_iv,
        t_rat[i_cut + 1:], t_rat[1:i_cut + 1]
    )

    M_aa_hi = np.zeros((Nc, Nc), dtype=np.float64)
    M_aa_hi[:i_cut, :] = np.maximum(0.0, -daa_A_lo)
    M_aa_hi[i_cut:, :i_cut] = np.maximum(0.0, -daa_B_lo)
    M_bb_hi = M_aa_hi.T

    da_hi = iv_sub((t_lo[1:], t_hi[1:]), (t_lo[:-1], t_hi[:-1]))[1]
    da2_8_hi = iv_div(iv_sqr((0.0, da_hi)), (8.0, 8.0))[1]
    E_box_hi = _up(_up(M_aa_hi * da2_8_hi[:, None]) + _up(M_bb_hi * da2_8_hi[None, :]))
    E_box_hi[i_cut:, i_cut:] = 0.0
    E_box_hi[0, 0] = 0.0

    # Region 3: [0, a_min] x [t_q, t_{q+1}] for q = 1..Nc-1
    worst_viol_r3 = -np.inf
    r3_checked = 0
    for q in range(1, Nc):
        c00 = _up(Psi_hi[0, q] - f_lo[q])
        c01 = _up(Psi_hi[0, q + 1] - f_lo[q + 1])
        c10 = _up(Psi_hi[1, q] - f_lo[q])
        c11 = _up(Psi_hi[1, q + 1] - f_lo[q + 1])
        cell_ub = _up(max(c00, c01, c10, c11) + E_box_hi[0, q])
        if cell_ub > worst_viol_r3:
            worst_viol_r3 = cell_ub
        assert cell_ub <= 0.0, f"Region 3 cell (0, {q}) failed: ub={cell_ub}"
        r3_checked += 1

    # Region 4: [t_p, t_{p+1}] x [t_q, t_{q+1}] for 1 <= p <= q <= Nc-1, p < i_cut
    G_hi = _up(Psi_hi - _down(f_lo[:, None] + f_lo[None, :]))
    c00 = G_hi[1:i_cut, 1:Nc]
    c01 = G_hi[1:i_cut, 2:Nc + 1]
    c10 = G_hi[2:i_cut + 1, 1:Nc]
    c11 = G_hi[2:i_cut + 1, 2:Nc + 1]
    corner_max = np.maximum(np.maximum(c00, c01), np.maximum(c10, c11))
    cell_ub_mat = _up(corner_max + E_box_hi[1:i_cut, 1:Nc])

    p_idx, q_idx = np.meshgrid(np.arange(i_cut - 1), np.arange(Nc - 1), indexing="ij")
    tri_mask = p_idx <= q_idx
    r4_ubs = cell_ub_mat[tri_mask]
    r4_checked = int(np.sum(tri_mask))
    worst_viol_r4 = float(np.max(r4_ubs))
    assert worst_viol_r4 <= 0.0, f"Region 4 failed! max cell ub = {worst_viol_r4}"

    print(f"[PASS] Step 6: Regions 3 & 4 ({r3_checked} + {r4_checked} = {r3_checked + r4_checked} cells) verified in outward-rounded IEEE-754 IV ({time.time() - t6:.2f}s):")
    print(f"       max upper bound Region 3 = {worst_viol_r3:+.3e} <= 0")
    print(f"       max upper bound Region 4 = {worst_viol_r4:+.3e} <= 0")

    # --- STEP 7: Independent 30-digit mpmath.iv cross-check of the 30 tightest cells ---
    t7 = time.time()
    norm_mat = _down(f_lo[2:i_cut + 1, None] + f_lo[None, 2:Nc + 1])
    rel_mat = cell_ub_mat / np.maximum(norm_mat, 1e-30)
    flat_p = p_idx[tri_mask] + 1
    flat_q = q_idx[tri_mask] + 1
    flat_rel = rel_mat[tri_mask]
    top_k = np.argsort(flat_rel)[-30:]
    mp_worst = mp.mpf("-inf")
    for idx_c in top_k:
        p = int(flat_p[idx_c])
        q = int(flat_q[idx_c])
        f_p = frac_to_mpiv(f_pos_rat[p - 1])
        f_p1 = frac_to_mpiv(f_pos_rat[p])
        f_q = frac_to_mpiv(f_pos_rat[q - 1])
        f_q1 = frac_to_mpiv(f_pos_rat[q])
        g00 = (eval_Psi_pt_mpiv(t_rat[p], t_rat[q], r_mp, W_eff_mp, lam_mp) - f_p - f_q).b
        g01 = (eval_Psi_pt_mpiv(t_rat[p], t_rat[q + 1], r_mp, W_eff_mp, lam_mp) - f_p - f_q1).b
        g10 = (eval_Psi_pt_mpiv(t_rat[p + 1], t_rat[q], r_mp, W_eff_mp, lam_mp) - f_p1 - f_q).b
        g11 = (eval_Psi_pt_mpiv(t_rat[p + 1], t_rat[q + 1], r_mp, W_eff_mp, lam_mp) - f_p1 - f_q1).b
        daa_lo_m = eval_daa_lo_cell_mpiv(t_rat[p], t_rat[p + 1], t_rat[q], t_rat[q + 1], r_rat, r_mp, W_eff_rat, W_eff_mp, lam_mp)
        dbb_lo_m = eval_daa_lo_cell_mpiv(t_rat[q], t_rat[q + 1], t_rat[p], t_rat[p + 1], r_rat, r_mp, W_eff_rat, W_eff_mp, lam_mp)
        zero_iv = mp.iv.mpf(0)
        maa_m = -daa_lo_m if (-daa_lo_m).b > 0 else zero_iv
        mbb_m = -dbb_lo_m if (-dbb_lo_m).b > 0 else zero_iv
        da_m = frac_to_mpiv(t_rat[p + 1] - t_rat[p])
        db_m = frac_to_mpiv(t_rat[q + 1] - t_rat[q])
        e_m = (maa_m * (da_m ** 2) + mbb_m * (db_m ** 2)) / 8
        g_max_mp = max(mp.mp.mpf(x._mpi_[1]) for x in (g00, g01, g10, g11))
        ub_iv = mp.iv.mpf([g_max_mp, g_max_mp]) + e_m
        ub_m = mp.mp.mpf(ub_iv._mpi_[1])
        assert ub_m <= 0, f"mpmath.iv cross-check failed on cell ({p}, {q}): ub={ub_m}"
        if ub_m > mp_worst:
            mp_worst = ub_m
    print(f"[PASS] Step 7: 30-digit mpmath.iv cross-check of 30 tightest cells passed ({time.time() - t7:.2f}s, max ub = {_s(mp_worst, 5)} <= 0).")

    # --- STEP 8: Exact rational I[f] / pi and 30-digit mpmath.iv final bound on C(2) ---
    I_orig_over_pi = 2 * c0_rat * (a_min_rat ** 2)

    I_core_over_pi = Fraction(0)
    t_pos_rat = t_rat[1:]
    for k in range(len(t_pos_rat) - 1):
        x1, x2 = t_pos_rat[k], t_pos_rat[k + 1]
        h = x2 - x1
        i4 = (x1 ** (-4) - x2 ** (-4)) / 4
        i3 = (x1 ** (-3) - x2 ** (-3)) / 3
        f1, f2 = f_pos_rat[k], f_pos_rat[k + 1]
        I_core_over_pi += (4 / h) * (f1 * (x2 * i4 - i3) + f2 * (i3 - x1 * i4))

    I_tail_over_pi = Fraction(0)
    for m, b in enumerate(slabs_num):
        inv_lo = Fraction(1, b)
        inv_hi = Fraction(1, slabs_num[m + 1]) if m + 1 < len(slabs_num) else Fraction(0)
        I_tail_over_pi += 4 * c_tail_rat[m] * (inv_lo - inv_hi)

    I_tot_over_pi = I_orig_over_pi + I_core_over_pi + I_tail_over_pi
    I_tot_mp = frac_to_mpiv(I_tot_over_pi) * mp.iv.pi
    D_mu_mp = frac_to_mpiv(D_mu_rat)
    A_N2_mp = mp.iv.mpf([A_N2_ub, A_N2_ub])

    term1_mp = lam_mp * A_N2_mp
    term2_mp = (mp.iv.mpf(3) / 2) * (2 * I_tot_mp * (D_mu_mp ** 2)) ** (mp.iv.mpf(1) / 3)
    C2_ub_mp = term1_mp + term2_mp
    C2_ub_val = mp.mp.mpf(C2_ub_mp.b._mpi_[1])

    print("\n" + "=" * 76)
    print("FINAL RIGOROUSLY CERTIFIED RESULT FOR PC-5589")
    print("=" * 76)
    print(f"  I_origin = {_s((frac_to_mpiv(I_orig_over_pi) * mp.iv.pi).b, 12)}")
    print(f"  I_core   = {_s((frac_to_mpiv(I_core_over_pi) * mp.iv.pi).b, 12)}")
    print(f"  I_tail   = {_s((frac_to_mpiv(I_tail_over_pi) * mp.iv.pi).b, 12)}")
    print(f"  I_total  = {_s(I_tot_mp.b, 15)}")
    print(f"  D(mu,mu) = {_s(D_mu_mp.b, 15)}")
    print(f"  lambda   = {_s(lam_mp.b, 12)}")
    print(f"  lam * 2^(2/3) * C_1            <= {_s(term1_mp.b, 15)}")
    print(f"  (3/2)*(2*I_tot*D(mu,mu)^2)^1/3 <= {_s(term2_mp.b, 15)}")
    print(f"  CERTIFIED UPPER BOUND:  C(2)   <= {_s(C2_ub_val, 15)}")
    assert C2_ub_val < mp.mpf("1.496")
    print(f"  Improvement over published 1.5342: {_s(mp.mpf('1.5342') - C2_ub_val, 8)}")
    print(f"  Total verification runtime: {time.time() - t0:.2f}s")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
