#!/usr/bin/env python3
"""
Standalone, zero-trust interval-arithmetic verifier for Physics Commons PC-9149:
  Sharp universal Lieb-Oxford constant C_LO(s, d) for Riesz interactions |x - y|^{-s}
  in PC-9149's ordered-pair normalization:
      E_ind(N, rho) >= -C_LO(s, d) * N^{1 + s/d} * int rho(x)^{1 + s/d} dx,
  where C_LO(s, d) = 2 * c_LO(s, d) relative to the unordered-pair normalization.

Verifies from scratch:
  1. All 8 certified upper-bound certificates in certificates.json over the ENTIRE
     unbounded quadrant [0, inf)^2 (all 5 exhaustive regions) using IEEE-754 outward-
     rounded arithmetic (np.nextafter) + 30-digit mpmath.iv enclosures.
  2. Theorem 1 (closed-form universal analytic Fefferman-de la Llave upper bound
     without Hardy-Littlewood maximal functions) across representative (d, s).
  3. Certified Ewald Epstein zeta lattice lower bounds (2D A_2 triangular and 3D BCC)
     with rigorous positive tail truncation bounds in 70-digit mpmath.iv (rigorous for
     all 8 cases: Cotar-Petrache for s in [d-2, d) and Lewin-Lieb-Seiringer 2019
     arXiv:1905.09138 Section VI Theorem 2 proving e_UEG <= e_per for max(0, d-4) < s < d,
     which covers (d=3, s=1/2)), plus the auxiliary N=1 uniform-ball sanity check for (3, 1/2).

Usage:
    python3 verify.py [path/to/certificates.json]
"""

import json
import os
import sys
import time
from collections import Counter

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import mpmath as mp
from mpmath import iv
import numpy as np

iv.dps = 30
mp.mp.dps = 50


# ==============================================================================
# Outward-rounded IEEE-754 & mpmath.iv primitives (IEEE-754-2008 §4.3)
# ==============================================================================

def dn(x):
    return np.nextafter(x, -np.inf)


def up(x):
    return np.nextafter(x, np.inf)


def assert_finite(*arrs):
    for a in arrs:
        assert np.all(np.isfinite(a)), "Nonfinite enclosure rejected"


def iv_to_float_lo(x):
    """Guaranteed finite IEEE-754 float64 <= exact lower endpoint x.a."""
    v = float(x.a)
    assert np.isfinite(v), f"Nonfinite iv lower endpoint: {x}"
    return float(np.nextafter(v, -np.inf)) if iv.mpf(v) > x.a else v


def iv_to_float_hi(x):
    """Guaranteed finite IEEE-754 float64 >= exact upper endpoint x.b."""
    v = float(x.b)
    assert np.isfinite(v), f"Nonfinite iv upper endpoint: {x}"
    return float(np.nextafter(v, np.inf)) if iv.mpf(v) < x.b else v


def dec_ceil_str(x_iv, digits=8):
    """Outward-rounded (ceiling) decimal string with `digits` places, verified >= x_iv.b."""
    assert np.isfinite(float(x_iv.b))
    scale = 10 ** digits
    scaled_hi = (x_iv.b * iv.mpf(scale)).b
    n_int = int(mp.ceil(mp.mpf(scaled_hi._mpi_[1])))
    while (iv.mpf(n_int) / iv.mpf(scale)).a < x_iv.b:
        n_int += 1
    sign = "-" if n_int < 0 else ""
    n_abs = abs(n_int)
    return f"{sign}{n_abs // scale}.{n_abs % scale:0{digits}d}"


def dec_floor_str(x_iv, digits=9):
    """Outward-rounded (floor) decimal string with `digits` places, verified <= x_iv.a."""
    assert np.isfinite(float(x_iv.a))
    scale = 10 ** digits
    scaled_lo = (x_iv.a * iv.mpf(scale)).a
    n_int = int(mp.floor(mp.mpf(scaled_lo._mpi_[0])))
    while (iv.mpf(n_int) / iv.mpf(scale)).b > x_iv.a:
        n_int -= 1
    sign = "-" if n_int < 0 else ""
    n_abs = abs(n_int)
    return f"{sign}{n_abs // scale}.{n_abs % scale:0{digits}d}"


def sum_up_flat(X):
    """Exact IEEE-754 outward upper bound on sum along last axis (pairwise tree, zero ad-hoc cushions)."""
    assert_finite(X)
    cur = X
    while cur.shape[-1] > 1:
        m = cur.shape[-1]
        half = m // 2
        nxt = up(cur[..., :2 * half:2] + cur[..., 1:2 * half:2])
        cur = np.concatenate([nxt, cur[..., -1:]], axis=-1) if (m % 2 == 1) else nxt
    out = cur[..., 0]
    assert_finite(out)
    return out


def sum_dn_flat(X):
    """Exact IEEE-754 outward lower bound on sum along last axis (pairwise tree, zero ad-hoc cushions)."""
    assert_finite(X)
    cur = X
    while cur.shape[-1] > 1:
        m = cur.shape[-1]
        half = m // 2
        nxt = dn(cur[..., :2 * half:2] + cur[..., 1:2 * half:2])
        cur = np.concatenate([nxt, cur[..., -1:]], axis=-1) if (m % 2 == 1) else nxt
    out = cur[..., 0]
    assert_finite(out)
    return out


def pow_d_iv(x, d):
    if d == 2:
        lo, hi = dn(x * x), up(x * x)
        assert_finite(lo, hi)
        return lo, hi
    if d == 3:
        lo, hi = dn(dn(x * x) * x), up(up(x * x) * x)
        assert_finite(lo, hi)
        return lo, hi
    raise ValueError(f"Unsupported dimension d={d}")


# ==============================================================================
# 100% mpmath.iv-certified arcsin enclosure (verified via iv.sin + convexity)
# ==============================================================================

class CertifiedAsin:
    def __init__(self, N=4000):
        thetas = np.linspace(0.0, 0.5 * np.pi, N + 1)
        xs = np.sin(thetas)
        xs[0] = 0.0
        xs[-1] = 1.0
        xs = np.unique(np.concatenate([xs, 1.0 - np.geomspace(1e-6, 1e-14, 100), np.array([1.0])]))
        self.xs = xs
        self.asin_lo = np.empty_like(xs)
        self.asin_hi = np.empty_like(xs)
        self.d_lo = np.empty_like(xs)
        for i, x in enumerate(xs):
            xi = iv.mpf(float(x))
            if x >= 1.0:
                ai = iv.pi / 2
            elif x <= 0.0:
                ai = iv.mpf(0)
            else:
                y0 = mp.asin(mp.mpf(float(x)))
                ylo_iv = iv.mpf(y0 - mp.mpf("1e-24")).a
                yhi_iv = iv.mpf(y0 + mp.mpf("1e-24")).b
                assert iv.sin(ylo_iv).b <= xi.a and iv.sin(yhi_iv).a >= xi.b
                ai = iv.mpf([ylo_iv, yhi_iv])
            self.asin_lo[i] = iv_to_float_lo(ai)
            self.asin_hi[i] = iv_to_float_hi(ai)
            if x < 1.0:
                di = iv.mpf(1) / iv.sqrt(iv.mpf(1) - xi * xi)
                self.d_lo[i] = iv_to_float_lo(di)
            else:
                self.d_lo[i] = np.inf

    def eval_pos(self, x_lo, x_hi):
        assert_finite(x_lo, x_hi)
        x_lo = np.clip(x_lo, 0.0, 1.0)
        x_hi = np.clip(x_hi, 0.0, 1.0)
        i_lo = np.clip(np.searchsorted(self.xs, x_lo, side="right") - 1, 0, len(self.xs) - 2)
        dx_lo = np.maximum(0.0, dn(x_lo - self.xs[i_lo]))
        lo = np.where(x_lo >= 1.0, self.asin_lo[-1], dn(self.asin_lo[i_lo] + dn(dx_lo * self.d_lo[i_lo])))
        i_hi = np.clip(np.searchsorted(self.xs, x_hi, side="right") - 1, 0, len(self.xs) - 2)
        xa, xb = self.xs[i_hi], self.xs[i_hi + 1]
        num = np.maximum(0.0, up(x_hi - xa))
        slope_hi = up(up(self.asin_hi[i_hi + 1] - self.asin_lo[i_hi]) / dn(xb - xa))
        hi = np.where(x_hi <= 0.0, 0.0, np.minimum(self.asin_hi[-1], up(self.asin_hi[i_hi] + up(slope_hi * num))))
        lo = np.maximum(0.0, lo)
        assert_finite(lo, hi)
        return lo, hi

    def eval(self, x_lo, x_hi):
        assert_finite(x_lo, x_hi)
        x_lo = np.clip(x_lo, -1.0, 1.0)
        x_hi = np.clip(x_hi, -1.0, 1.0)
        lo_p, _ = self.eval_pos(np.maximum(0.0, x_lo), np.maximum(0.0, x_lo))
        _, hi_n = self.eval_pos(np.maximum(0.0, -x_lo), np.maximum(0.0, -x_lo))
        out_lo = np.where(x_lo >= 0.0, lo_p, -hi_n)
        _, hi_p = self.eval_pos(np.maximum(0.0, x_hi), np.maximum(0.0, x_hi))
        lo_n, _ = self.eval_pos(np.maximum(0.0, -x_hi), np.maximum(0.0, -x_hi))
        out_hi = np.where(x_hi >= 0.0, hi_p, -lo_n)
        assert_finite(out_lo, out_hi)
        assert np.all(out_lo <= out_hi)
        return out_lo, out_hi


PI_LO = iv_to_float_lo(iv.pi)
PI_HI = iv_to_float_hi(iv.pi)
HPI_LO = iv_to_float_lo(iv.pi / 2)
HPI_HI = iv_to_float_hi(iv.pi / 2)
TWO_PI_LO = iv_to_float_lo(2 / iv.pi)
TWO_PI_HI = iv_to_float_hi(2 / iv.pi)


# ==============================================================================
# Exact outward-rounded K_{3,1} and K_{4,2} point & second-derivative bounds
# ==============================================================================

def K31_point_bounds(a, b):
    a, b = np.broadcast_arrays(a, b)
    s_lo = dn(a + b)
    s_hi = up(a + b)
    out_lo = np.full_like(a, np.inf)
    out_hi = np.full_like(a, -np.inf)

    m0 = s_lo <= 1.0
    out_lo = np.where(m0, np.minimum(out_lo, 1.0), out_lo)
    out_hi = np.where(m0, np.maximum(out_hi, 1.0), out_hi)

    m1 = a >= dn(1.0 + b)
    if np.any(m1):
        asafe = np.where(m1, np.maximum(a, 1e-300), 1.0)
        out_lo = np.where(m1, np.minimum(out_lo, dn(1.0 / asafe)), out_lo)
        out_hi = np.where(m1, np.maximum(out_hi, up(1.0 / asafe)), out_hi)

    m2 = b >= dn(1.0 + a)
    if np.any(m2):
        bsafe = np.where(m2, np.maximum(b, 1e-300), 1.0)
        out_lo = np.where(m2, np.minimum(out_lo, dn(1.0 / bsafe)), out_lo)
        out_hi = np.where(m2, np.maximum(out_hi, up(1.0 / bsafe)), out_hi)

    m3 = (s_hi > 1.0) & (a < up(1.0 + b)) & (b < up(1.0 + a))
    if np.any(m3):
        am, bm = a[m3], b[m3]
        nl = np.maximum(0.0, dn(s_lo[m3] - 1.0))
        nh = np.maximum(0.0, up(s_hi[m3] - 1.0))
        n2l, n2h = dn(nl * nl), up(nh * nh)
        abl, abh = dn(am * bm), up(am * bm)
        dl = np.maximum(dn(4.0 * abl), 1e-300)
        dh = up(4.0 * abh)
        ql, qh = dn(n2l / dh), up(n2h / dl)
        out_lo[m3] = np.minimum(out_lo[m3], np.maximum(0.0, dn(1.0 - qh)))
        out_hi[m3] = np.maximum(out_hi[m3], np.minimum(1.0, up(1.0 - ql)))
    res_lo, res_hi = np.maximum(0.0, out_lo), np.minimum(1.0, out_hi)
    assert_finite(res_lo, res_hi)
    assert np.all(res_lo <= res_hi)
    return res_lo, res_hi


def d2_ad_K31_bounds(d, a0, a1, b0, b1, r_k_lo, r_k_hi, r_l_lo, r_l_hi):
    a0, a1, b0, b1, rkl, rkh, rll, rlh = np.broadcast_arrays(a0, a1, b0, b1, r_k_lo, r_k_hi, r_l_lo, r_l_hi)
    ul, uh = dn(rkl / a1), up(rkh / np.maximum(a0, 1e-300))
    vl, vh = dn(rll / b1), up(rlh / np.maximum(b0, 1e-300))
    out_lo = np.full_like(a0, np.inf)
    out_hi = np.full_like(a0, -np.inf)

    m1 = dn(ul + vl) <= 1.0
    if np.any(m1):
        v1l, v1h = (2.0, 2.0) if d == 2 else (dn(6.0 * a0), up(6.0 * a1))
        out_lo = np.where(m1, np.minimum(out_lo, v1l), out_lo)
        out_hi = np.where(m1, np.maximum(out_hi, v1h), out_hi)

    m2 = uh >= dn(1.0 + vl)
    if np.any(m2):
        if d == 2:
            v2l, v2h = dn(dn(6.0 * a0) / rkh), up(up(6.0 * a1) / rkl)
        else:
            v2l, v2h = dn(dn(12.0 * dn(a0 * a0)) / rkh), up(up(12.0 * up(a1 * a1)) / rkl)
        out_lo = np.where(m2, np.minimum(out_lo, v2l), out_lo)
        out_hi = np.where(m2, np.maximum(out_hi, v2h), out_hi)

    m3 = vh >= dn(1.0 + ul)
    if np.any(m3):
        if d == 2:
            v3l, v3h = dn(dn(2.0 * b0) / rlh), up(up(2.0 * b1) / rll)
        else:
            v3l, v3h = dn(dn(6.0 * dn(a0 * b0)) / rlh), up(up(6.0 * up(a1 * b1)) / rll)
        out_lo = np.where(m3, np.minimum(out_lo, v3l), out_lo)
        out_hi = np.where(m3, np.maximum(out_hi, v3h), out_hi)

    m4 = (up(uh + vh) > 1.0) & (ul < up(1.0 + vh)) & (vl < up(1.0 + uh))
    if np.any(m4):
        a0m, a1m, b0m, b1m = a0[m4], a1[m4], b0[m4], b1[m4]
        rklm, rkhm, rllm, rlhm = rkl[m4], rkh[m4], rll[m4], rlh[m4]
        vlm, vhm = vl[m4], vh[m4]
        inv_vl, inv_vh = dn(b0m / rlhm), up(b1m / rllm)
        d_lo, d_hi = dn(vlm - 1.0), up(vhm - 1.0)
        abs_lo = np.where((d_lo <= 0.0) & (d_hi >= 0.0), 0.0, np.minimum(np.abs(d_lo), np.abs(d_hi)))
        abs_hi = np.maximum(np.abs(d_lo), np.abs(d_hi))
        vm1_2l, vm1_2h = dn(abs_lo * abs_lo), up(abs_hi * abs_hi)
        if d == 2:
            t1l, t1h = dn(1.0 + inv_vl), up(1.0 + inv_vh)
            t2l = dn(dn(dn(1.5 * vm1_2l) * dn(a0m * inv_vl)) / rkhm)
            t2h = up(up(up(1.5 * vm1_2h) * up(a1m * inv_vh)) / rklm)
            v4l, v4h = dn(t1l - t2h), up(t1h - t2l)
        else:
            t1l = dn(3.0 * dn(dn(1.0 + inv_vl) * a0m))
            t1h = up(3.0 * up(up(1.0 + inv_vh) * a1m))
            t2l = dn(0.5 * dn(rklm * inv_vl))
            t2h = up(0.5 * up(rkhm * inv_vh))
            t3l = dn(dn(3.0 * dn(vm1_2l * dn(dn(a0m * a0m) * inv_vl))) / rkhm)
            t3h = up(up(3.0 * up(vm1_2h * up(up(a1m * a1m) * inv_vh))) / rklm)
            v4l, v4h = dn(dn(t1l - t2h) - t3h), up(up(t1h - t2l) - t3l)
        out_lo[m4] = np.minimum(out_lo[m4], v4l)
        out_hi[m4] = np.maximum(out_hi[m4], v4h)
    assert_finite(out_lo, out_hi)
    assert np.all(out_lo <= out_hi)
    return out_lo, out_hi


def make_K42_point_bounds(cert_asin):
    def K42_point_bounds(a, b):
        a, b = np.broadcast_arrays(a, b)
        s_lo, s_hi = dn(a + b), up(a + b)
        out_lo = np.full_like(a, np.inf)
        out_hi = np.full_like(a, -np.inf)

        m0 = s_lo <= 1.0
        out_lo = np.where(m0, np.minimum(out_lo, 1.0), out_lo)
        out_hi = np.where(m0, np.maximum(out_hi, 1.0), out_hi)

        m1 = a >= dn(1.0 + b)
        if np.any(m1):
            asafe = np.where(m1, np.maximum(a, 1e-150), 1.0)
            a2l, a2h = dn(asafe * asafe), up(asafe * asafe)
            out_lo = np.where(m1, np.minimum(out_lo, dn(1.0 / a2h)), out_lo)
            out_hi = np.where(m1, np.maximum(out_hi, up(1.0 / a2l)), out_hi)

        m2 = b >= dn(1.0 + a)
        if np.any(m2):
            bsafe = np.where(m2, np.maximum(b, 1e-150), 1.0)
            b2l, b2h = dn(bsafe * bsafe), up(bsafe * bsafe)
            out_lo = np.where(m2, np.minimum(out_lo, dn(1.0 / b2h)), out_lo)
            out_hi = np.where(m2, np.maximum(out_hi, up(1.0 / b2l)), out_hi)

        m3 = (s_hi > 1.0) & (a < up(1.0 + b)) & (b < up(1.0 + a))
        if np.any(m3):
            al, bl = a[m3], b[m3]
            a2l, a2h = dn(al * al), up(al * al)
            b2l, b2h = dn(bl * bl), up(bl * bl)
            Al, Ah = dn(1.0 + a2l), up(1.0 + a2h)
            Bl, Bh = dn(2.0 * al), up(2.0 * al)
            num_tl, num_th = dn(b2l - Ah), up(b2h - Al)
            t0l = np.clip(np.where(num_tl >= 0, dn(num_tl / Bh), dn(num_tl / Bl)), -1.0, 1.0)
            t0h = np.clip(np.where(num_th >= 0, up(num_th / Bl), up(num_th / Bh)), -1.0, 1.0)
            as_l, as_h = cert_asin.eval(t0l, t0h)
            sql_lo = np.maximum(0.0, dn(np.sqrt(np.maximum(0.0, dn(1.0 - up(t0l * t0l))))))
            sql_hi = up(np.sqrt(np.maximum(0.0, up(1.0 - dn(t0l * t0l)))))
            sqh_lo = np.maximum(0.0, dn(np.sqrt(np.maximum(0.0, dn(1.0 - up(t0h * t0h))))))
            sqh_hi = up(np.sqrt(np.maximum(0.0, up(1.0 - dn(t0h * t0h)))))
            tsq_l = np.where(t0l >= 0, dn(t0l * sql_lo), dn(t0l * sql_hi))
            tsq_h = np.where(t0h >= 0, up(t0h * sqh_hi), up(t0h * sqh_lo))
            h1_lo = np.maximum(0.0, dn(dn(tsq_l + as_l) + HPI_LO))
            h1_hi = up(up(tsq_h + as_h) + HPI_HI)
            p1_lo, p1_hi = dn(h1_lo / up(PI_HI * b2h)), up(h1_hi / dn(PI_LO * b2l))

            F1l = dn(0.5 * np.minimum(1.0, dn(1.0 / a2h)))
            F1h = up(0.5 * np.minimum(1.0, up(1.0 / a2l)))
            tabs_h = np.maximum(np.abs(t0l), np.abs(t0h))
            tabs_l = np.where((t0l <= 0) & (t0h >= 0), 0.0, np.minimum(np.abs(t0l), np.abs(t0h)))
            sq_lo = np.maximum(0.0, dn(np.sqrt(np.maximum(0.0, dn(1.0 - up(tabs_h * tabs_h))))))
            sq_hi = up(np.sqrt(np.maximum(0.0, up(1.0 - dn(tabs_l * tabs_l)))))
            B2l, B2h = dn(Bl * Bl), up(Bh * Bh)
            AB2l, AB2h = dn(Al / B2h), up(Ah / B2l)
            diff_l, diff_h = dn(1.0 - a2h), up(1.0 - a2l)
            Cl = np.where((diff_l <= 0) & (diff_h >= 0), 0.0, np.minimum(np.abs(diff_l), np.abs(diff_h)))
            Ch = np.maximum(np.abs(diff_l), np.abs(diff_h))
            CB2l, CB2h = dn(Cl / B2h), up(Ch / B2l)
            At0l = np.where(t0l >= 0, dn(Al * t0l), dn(Ah * t0l))
            At0h = np.where(t0h >= 0, up(Ah * t0h), up(Al * t0h))
            nul, nuh = dn(Bl + At0l), up(Bh + At0h)
            u0l = np.clip(np.where(nul >= 0, dn(nul / b2h), dn(nul / b2l)), -1.0, 1.0)
            u0h = np.clip(np.where(nuh >= 0, up(nuh / b2l), up(nuh / b2h)), -1.0, 1.0)
            asu_l, asu_h = cert_asin.eval(u0l, u0h)

            ta_l, ta_h = dn(sq_lo / Bh), up(sq_hi / Bl)
            tb_l = np.where(as_l >= 0, dn(AB2l * as_l), dn(AB2h * as_l))
            tb_h = np.where(as_h >= 0, up(AB2h * as_h), up(AB2l * as_h))
            tc_l = np.where(asu_l >= 0, dn(CB2l * asu_l), dn(CB2h * asu_l))
            tc_h = np.where(asu_h >= 0, up(CB2h * asu_h), up(CB2l * asu_h))
            Ft_l = dn(dn(ta_l + tb_l) - tc_h)
            Ft_h = up(up(ta_h + tb_h) - tc_l)
            Fts_l = np.where(Ft_l >= 0, dn(TWO_PI_LO * Ft_l), dn(TWO_PI_HI * Ft_l))
            Fts_h = np.where(Ft_h >= 0, up(TWO_PI_HI * Ft_h), up(TWO_PI_LO * Ft_h))
            p2_lo, p2_hi = np.maximum(0.0, dn(F1l - Fts_h)), up(F1h - Fts_l)
            out_lo[m3] = np.minimum(out_lo[m3], np.maximum(0.0, dn(p1_lo + p2_lo)))
            out_hi[m3] = np.maximum(out_hi[m3], np.minimum(1.0, up(p1_hi + p2_hi)))
        res_lo, res_hi = np.maximum(0.0, out_lo), np.minimum(1.0, out_hi)
        assert_finite(res_lo, res_hi)
        assert np.all(res_lo <= res_hi)
        return res_lo, res_hi
    return K42_point_bounds


def d2_a3_K42_bounds(a0, a1, b0, b1, rkl, rkh, rll, rlh):
    a0, a1, b0, b1, rkl, rkh, rll, rlh = np.broadcast_arrays(a0, a1, b0, b1, rkl, rkh, rll, rlh)
    ul, uh = dn(rkl / a1), up(rkh / np.maximum(a0, 1e-300))
    vl, vh = dn(rll / b1), up(rlh / np.maximum(b0, 1e-300))
    out_lo = np.full_like(a0, np.inf)
    out_hi = np.full_like(a0, -np.inf)

    m1 = dn(ul + vl) <= 1.0
    if np.any(m1):
        out_lo = np.where(m1, np.minimum(out_lo, dn(6.0 * a0)), out_lo)
        out_hi = np.where(m1, np.maximum(out_hi, up(6.0 * a1)), out_hi)

    m2 = uh >= dn(1.0 + vl)
    if np.any(m2):
        v2l = dn(dn(20.0 * dn(dn(a0 * a0) * a0)) / up(rkh * rkh))
        v2h = up(up(20.0 * up(up(a1 * a1) * a1)) / dn(rkl * rkl))
        out_lo = np.where(m2, np.minimum(out_lo, v2l), out_lo)
        out_hi = np.where(m2, np.maximum(out_hi, v2h), out_hi)

    m3 = vh >= dn(1.0 + ul)
    if np.any(m3):
        v3l = dn(dn(6.0 * dn(a0 * dn(b0 * b0))) / up(rlh * rlh))
        v3h = up(up(6.0 * up(a1 * up(b1 * b1))) / dn(rll * rll))
        out_lo = np.where(m3, np.minimum(out_lo, v3l), out_lo)
        out_hi = np.where(m3, np.maximum(out_hi, v3h), out_hi)

    m4 = (up(uh + vh) > 1.0) & (ul < up(1.0 + vh)) & (vl < up(1.0 + uh))
    if np.any(m4):
        a0m, a1m, b1m = a0[m4], a1[m4], b1[m4]
        rklm, rkhm, rllm = rkl[m4], rkh[m4], rll[m4]
        t1h = up(6.0 * a1m)
        t2h = up(up(14.0 * up(up(a1m * a1m) * a1m)) / dn(rklm * rklm))
        t3l = -up(up(4.0 * up(rkhm * up(b1m * b1m))) / dn(PI_LO * dn(rllm * rllm)))
        out_lo[m4] = np.minimum(out_lo[m4], t3l)
        out_hi[m4] = np.maximum(out_hi[m4], up(t1h + t2h))
    assert_finite(out_lo, out_hi)
    assert np.all(out_lo <= out_hi)
    return out_lo, out_hi


# ==============================================================================
# Method I Verifier (Isometric Embedding R^d -> R^{s+2}, K31 and K42)
# ==============================================================================

def verify_method1(cert, cert_asin):
    t0 = time.time()
    d, s, D = int(cert["d"]), int(cert["s"]), int(cert["D"])
    assert D == s + 2 and D >= d and 0 < s < d
    mode = "K31" if cert["method"].endswith("K31") else "K42"
    K_pt = K31_point_bounds if mode == "K31" else make_K42_point_bounds(cert_asin)
    d2_fn = (lambda a0, a1, b0, b1, rkl, rkh, rll, rlh: d2_ad_K31_bounds(d, a0, a1, b0, b1, rkl, rkh, rll, rlh)) if mode == "K31" else d2_a3_K42_bounds

    radii_iv = [iv.mpf(rs) for rs in cert["radii"]]
    K = len(radii_iv)
    n_mu = int(cert["n_mu"])
    # Verify radii strictly positive and sorted
    for i in range(K):
        assert radii_iv[i].a > 0
        if i > 0:
            assert radii_iv[i].a >= radii_iv[i - 1].b
    r_lo = np.array([iv_to_float_lo(r) for r in radii_iv])
    r_hi = np.array([iv_to_float_hi(r) for r in radii_iv])
    R_Q_iv = radii_iv[-1].b
    for r in radii_iv:
        assert r.b <= R_Q_iv, f"Radius {r} exceeds sorted max {R_Q_iv}"
    R_Q_hi = iv_to_float_hi(R_Q_iv)

    # Verify mu probability measure (p >= 0, sum p = 1 exactly!)
    p_iv = [iv.mpf(ps) for ps in cert["p_mu"]] + [iv.mpf(0)] * (K - n_mu)
    for pk in p_iv:
        assert pk.a >= 0
    p_sum = sum(p_iv, iv.mpf(0))
    assert (p_sum - 1).a <= 0 <= (p_sum - 1).b, f"sum(p) != 1: {p_sum}"

    # Verify neutral channel factors (sum v = 0 exactly -> Q = sum v v^T >= 0 and Q 1 = 0!)
    vecs_iv = []
    for vr in cert["Q_factors"]:
        v_iv = [iv.mpf(x) for x in vr]
        assert len(v_iv) == K
        v_sum = sum(v_iv, iv.mpf(0))
        assert v_sum.a <= 0 <= v_sum.b, f"Neutrality failed: {v_sum}"
        vecs_iv.append(v_iv)

    # Exact M_eff = Q - p p^T in mpmath.iv
    M_pos_lo = np.zeros((K, K)); M_pos_hi = np.zeros((K, K))
    M_neg_lo = np.zeros((K, K)); M_neg_hi = np.zeros((K, K))
    for k in range(K):
        for l in range(K):
            val = -p_iv[k] * p_iv[l]
            for v in vecs_iv:
                val += v[k] * v[l]
            if val.a >= 0:
                M_pos_lo[k, l] = max(0.0, iv_to_float_lo(val))
                M_pos_hi[k, l] = iv_to_float_hi(val)
            elif val.b <= 0:
                M_neg_lo[k, l] = max(0.0, iv_to_float_lo(-val))
                M_neg_hi[k, l] = iv_to_float_hi(-val)
            else:
                M_pos_hi[k, l] = iv_to_float_hi(val)
                M_neg_hi[k, l] = iv_to_float_hi(-val)
    assert_finite(M_pos_lo, M_pos_hi, M_neg_lo, M_neg_hi)

    # Unified exact knot convention: exact IEEE-754 binary rational float64 knots used
    # identically in both float64 box coverage and 30-digit mpmath.iv coefficient / J_iv integration!
    knots_f = np.array([float(xs) for xs in cert["knots"]], dtype=np.float64)
    assert_finite(knots_f)
    assert np.all(knots_f > 0.0) and np.all(np.diff(knots_f) > 0.0)
    knots_iv = [iv.mpf(float(x)) for x in knots_f]
    for xf, xiv in zip(knots_f, knots_iv):
        assert xiv.a == xiv.b and float(xiv.a) == xf
    M = len(knots_iv)
    g_iv = [iv.mpf(gs) for gs in cert["g_vals"]]
    for gi in g_iv:
        assert gi.a >= 0
    c0_iv = iv.mpf(cert["c0"])
    c0_lo, c0_hi = iv_to_float_lo(c0_iv), iv_to_float_hi(c0_iv)

    # Region 1: Origin corner [0, x0]^2 exact analytic check in mpmath.iv
    r_min_iv = radii_iv[0].a
    x0_iv = knots_iv[0]
    sum_Mpos_iv = sum((iv.mpf(float(M_pos_hi[k, l])) for k in range(K) for l in range(K)), iv.mpf(0))
    c0_req = iv.mpf("0.5") * (iv.mpf(1) + ((x0_iv / r_min_iv) ** s) * sum_Mpos_iv)
    assert c0_req.b <= c0_iv.a, f"Region 1 failed: {c0_req} > {c0_iv}"

    # Piecewise power-linear coefficients f(r) = al_i * r^d + be_i * r^{2d}
    al_lo = np.empty(M - 1); al_hi = np.empty(M - 1)
    be_lo = np.empty(M - 1); be_hi = np.empty(M - 1)
    for i in range(M - 1):
        ua, ub = knots_iv[i] ** d, knots_iv[i + 1] ** d
        du = ub - ua
        al = (g_iv[i] * ub - g_iv[i + 1] * ua) / du
        be = (g_iv[i + 1] - g_iv[i]) / du
        al_lo[i], al_hi[i] = iv_to_float_lo(al), iv_to_float_hi(al)
        be_lo[i], be_hi[i] = iv_to_float_lo(be), iv_to_float_hi(be)
    assert_finite(al_lo, al_hi, be_lo, be_hi)

    def f_pt_lo(r, idx):
        ul, uh = pow_d_iv(r, d)
        u2l, u2h = dn(ul * ul), up(uh * uh)
        a_l, b_l = al_lo[idx], be_lo[idx]
        res = np.maximum(0.0, dn(np.where(a_l >= 0, dn(a_l * ul), dn(a_l * uh)) +
                                 np.where(b_l >= 0, dn(b_l * u2l), dn(b_l * u2h))))
        assert_finite(res)
        return res

    def g_lower(r0, r1, idx):
        u0l, u0h = pow_d_iv(r0, d); u1l, u1h = pow_d_iv(r1, d)
        c_, ml = al_lo[idx], be_lo[idx]
        v0 = dn(c_ + np.where(ml >= 0, dn(ml * u0l), dn(ml * u0h)))
        v1 = dn(c_ + np.where(ml >= 0, dn(ml * u1l), dn(ml * u1h)))
        res = np.maximum(0.0, np.minimum(v0, v1))
        assert_finite(res)
        return res

    def f_d2_hi(r0, r1, idx):
        ah, bh = al_hi[idx], be_hi[idx]
        if d == 2:
            r2l, r2h = dn(r0 * r0), up(r1 * r1)
            res = up(up(2.0 * ah) + np.where(bh >= 0, up(12.0 * up(bh * r2h)), up(12.0 * dn(bh * r2l))))
            assert_finite(res)
            return res
        t1 = np.where(ah >= 0, up(6.0 * up(ah * r1)), up(6.0 * dn(ah * r0)))
        r4l = dn(dn(r0 * r0) * dn(r0 * r0)); r4h = up(up(r1 * r1) * up(r1 * r1))
        t2 = np.where(bh >= 0, up(30.0 * up(bh * r4h)), up(30.0 * dn(bh * r4l)))
        res = up(t1 + t2)
        assert_finite(res)
        return res

    def br_box_upper(a0, a1, b0, b1, chunk=256):
        N = len(a0); out = np.empty(N)
        for s0 in range(0, N, chunk):
            s1 = min(N, s0 + chunk)
            ca0, ca1, cb0, cb1 = a0[s0:s1], a1[s0:s1], b0[s0:s1], b1[s0:s1]
            ua_lo = dn(r_lo[None, :] / ca1[:, None]); ub_lo = dn(r_lo[None, :] / cb1[:, None])
            ua_hi = up(r_hi[None, :] / ca0[:, None]); ub_hi = up(r_hi[None, :] / cb0[:, None])
            _, Khi = K_pt(ua_lo[:, :, None], ub_lo[:, None, :])
            Klo, _ = K_pt(ua_hi[:, :, None], ub_hi[:, None, :])
            sp = sum_up_flat(up(M_pos_hi[None, :, :] * Khi).reshape(s1 - s0, K * K))
            sn = sum_dn_flat(dn(M_neg_lo[None, :, :] * Klo).reshape(s1 - s0, K * K))
            out[s0:s1] = up(up(1.0 + sp) - np.maximum(0.0, sn))
        assert_finite(out)
        return out

    def H_pt_upper(a, b, ia, ib, chunk=256):
        N = len(a); out = np.empty(N)
        for s0 in range(0, N, chunk):
            s1 = min(N, s0 + chunk)
            ca, cb = a[s0:s1], b[s0:s1]
            ua_lo = dn(r_lo[None, :] / ca[:, None]); ua_hi = up(r_hi[None, :] / ca[:, None])
            ub_lo = dn(r_lo[None, :] / cb[:, None]); ub_hi = up(r_hi[None, :] / cb[:, None])
            _, Khi = K_pt(ua_lo[:, :, None], ub_lo[:, None, :])
            Klo, _ = K_pt(ua_hi[:, :, None], ub_hi[:, None, :])
            sp = sum_up_flat(up(M_pos_hi[None, :, :] * Khi).reshape(s1 - s0, K * K))
            sn = sum_dn_flat(dn(M_neg_lo[None, :, :] * Klo).reshape(s1 - s0, K * K))
            br_hi = up(up(1.0 + sp) - np.maximum(0.0, sn))
            _, ad = pow_d_iv(ca, d); _, bd = pow_d_iv(cb, d)
            psi_hi = np.where(br_hi <= 0.0, 0.0, up(up(ad * bd) * br_hi))
            out[s0:s1] = up(psi_hi - dn(f_pt_lo(ca, ia[s0:s1]) + f_pt_lo(cb, ib[s0:s1])))
        assert_finite(out)
        return out

    def curv_lower_bound(a0, a1, b0, b1, ia, ib, chunk=256):
        N = len(a0); La = np.empty(N); Lb = np.empty(N)
        for s0 in range(0, N, chunk):
            s1 = min(N, s0 + chunk)
            ca0, ca1, cb0, cb1 = a0[s0:s1], a1[s0:s1], b0[s0:s1], b1[s0:s1]
            d2l, d2h = d2_fn(ca0[:, None, None], ca1[:, None, None], cb0[:, None, None], cb1[:, None, None],
                             r_lo[None, :, None], r_hi[None, :, None], r_lo[None, None, :], r_hi[None, None, :])
            tot_t = dn(
                np.where(d2l >= 0.0, dn(M_pos_lo[None, :, :] * d2l), dn(M_pos_hi[None, :, :] * d2l))
                + np.where(d2h >= 0.0, dn(-M_neg_hi[None, :, :] * d2h), dn(-M_neg_lo[None, :, :] * d2h))
            )
            s_lo = sum_dn_flat(tot_t.reshape(s1 - s0, K * K))
            base_a = 2.0 if d == 2 else dn(6.0 * ca0)
            br_a_lo = dn(base_a + s_lo)
            b0d, b1d = pow_d_iv(cb0, d)[0], pow_d_iv(cb1, d)[1]
            d2_psi_a_lo = np.where(br_a_lo >= 0.0, dn(b0d * br_a_lo), dn(b1d * br_a_lo))
            La[s0:s1] = np.maximum(0.0, up(f_d2_hi(ca0, ca1, ia[s0:s1]) - d2_psi_a_lo))

            d2l_b, d2h_b = d2_fn(cb0[:, None, None], cb1[:, None, None], ca0[:, None, None], ca1[:, None, None],
                                 r_lo[None, :, None], r_hi[None, :, None], r_lo[None, None, :], r_hi[None, None, :])
            tot_tb = dn(
                np.where(d2l_b >= 0.0, dn(M_pos_lo[None, :, :] * d2l_b), dn(M_pos_hi[None, :, :] * d2l_b))
                + np.where(d2h_b >= 0.0, dn(-M_neg_hi[None, :, :] * d2h_b), dn(-M_neg_lo[None, :, :] * d2h_b))
            )
            s_lo_b = sum_dn_flat(tot_tb.reshape(s1 - s0, K * K))
            base_b = 2.0 if d == 2 else dn(6.0 * cb0)
            br_b_lo = dn(base_b + s_lo_b)
            a0d, a1d = pow_d_iv(ca0, d)[0], pow_d_iv(ca1, d)[1]
            d2_psi_b_lo = np.where(br_b_lo >= 0.0, dn(a0d * br_b_lo), dn(a1d * br_b_lo))
            Lb[s0:s1] = np.maximum(0.0, up(f_d2_hi(cb0, cb1, ib[s0:s1]) - d2_psi_b_lo))
        assert_finite(La, Lb)
        return La, Lb

    # Region 2: Strip [0, x0] x [x0, x_{M-1}] exact 1D quadratic verification
    x0d_hi = pow_d_iv(np.array([knots_f[0]]), d)[1][0]
    x02d_lo = dn(pow_d_iv(np.array([knots_f[0]]), d)[0][0] ** 2)
    for i in range(M - 1):
        u0l, u0h = pow_d_iv(np.array([knots_f[i]]), d)
        u1l, u1h = pow_d_iv(np.array([knots_f[i + 1]]), d)
        A1 = dn(al_lo[i] - up(2.0 * up(c0_hi * x0d_hi)))
        B1, C1 = be_lo[i], dn(c0_lo * x02d_lo)
        def quad_lo(ul, uh):
            return dn(dn((dn(A1 * ul) if A1 >= 0 else dn(A1 * uh)) +
                         (dn(B1 * dn(ul * ul)) if B1 >= 0 else dn(B1 * up(uh * uh)))) + C1)
        mn = min(quad_lo(u0l[0], u0h[0]), quad_lo(u1l[0], u1h[0]))
        if B1 > 0 and A1 < 0:
            ust_lo = dn((-A1) / up(2.0 * B1)); ust_hi = up((-A1) / dn(2.0 * B1))
            if ust_hi >= u0l[0] and ust_lo <= u1h[0]:
                mn = min(mn, dn(C1 - up(up(A1 * A1) / dn(4.0 * B1))))
        assert mn >= 0.0, f"Region 2 strip failed at knot {i}: {mn}"

    # Region 3: Main compact triangle [x0, x_{M-1}]^2 (a <= b)
    ii, jj = np.triu_indices(M - 1)
    a0, a1 = knots_f[ii].copy(), knots_f[ii + 1].copy()
    b0, b1 = knots_f[jj].copy(), knots_f[jj + 1].copy()
    ia, ib = ii.copy(), jj.copy()
    tot_main = 0
    for depth in range(14):
        if len(a0) == 0:
            break
        nd = up(up(R_Q_hi / a0) + up(R_Q_hi / b0)) > 1.0
        a0, a1, b0, b1, ia, ib = a0[nd], a1[nd], b0[nd], b1[nd], ia[nd], ib[nd]
        if len(a0) == 0:
            break
        tot_main += len(a0)
        br_m = br_box_upper(a0, a1, b0, b1)
        ga_lo, gb_lo = g_lower(a0, a1, ia), g_lower(b0, b1, ib)
        a0d, a1d = pow_d_iv(a0, d)[0], pow_d_iv(a1, d)[1]
        _, b1d = pow_d_iv(b1, d)
        lhs1 = np.where(br_m <= 0.0, 0.0, up(a1d * br_m))
        rhs1 = dn(dn(dn(a0d / b1d) * ga_lo) + gb_lo)
        rhs2 = dn(dn(ga_lo / b1d) + dn(gb_lo / a1d))
        assert_finite(br_m, lhs1, rhs1, rhs2)
        need = ~((br_m <= 0.0) | (lhs1 <= rhs1) | (br_m <= rhs2))
        if not np.any(need):
            a0 = a0[:0]; break
        sa0, sa1, sb0, sb1, sia, sib = a0[need], a1[need], b0[need], b1[need], ia[need], ib[need]
        h_corner = np.maximum(np.maximum(H_pt_upper(sa0, sb0, sia, sib), H_pt_upper(sa0, sb1, sia, sib)),
                              np.maximum(H_pt_upper(sa1, sb0, sia, sib), H_pt_upper(sa1, sb1, sia, sib)))
        assert_finite(h_corner)
        assert np.all(h_corner <= 0.0), f"Region 3 corner violation: {np.max(h_corner)}"
        La, Lb = curv_lower_bound(sa0, sa1, sb0, sb1, sia, sib)
        da, db = up(sa1 - sa0), up(sb1 - sb0)
        rem_a = up(up(La * up(da * da)) / 8.0)
        rem_b = up(up(Lb * up(db * db)) / 8.0)
        tot_box_hi = up(h_corner + up(rem_a + rem_b))
        assert_finite(rem_a, rem_b, tot_box_hi)
        fail = tot_box_hi > 0.0
        if not np.any(fail):
            a0 = a0[:0]; break
        fa0, fa1, fb0, fb1, fia, fib = sa0[fail], sa1[fail], sb0[fail], sb1[fail], sia[fail], sib[fail]
        split_a = rem_a[fail] >= rem_b[fail]; split_b = ~split_a
        na0_l, na1_l, nb0_l, nb1_l, nia_l, nib_l = [], [], [], [], [], []
        if np.any(split_a):
            am = 0.5 * (fa0[split_a] + fa1[split_a])
            na0_l.extend([fa0[split_a], am]); na1_l.extend([am, fa1[split_a]])
            nb0_l.extend([fb0[split_a], fb0[split_a]]); nb1_l.extend([fb1[split_a], fb1[split_a]])
            nia_l.extend([fia[split_a], fia[split_a]]); nib_l.extend([fib[split_a], fib[split_a]])
        if np.any(split_b):
            bm = 0.5 * (fb0[split_b] + fb1[split_b])
            na0_l.extend([fa0[split_b], fa0[split_b]]); na1_l.extend([fa1[split_b], fa1[split_b]])
            nb0_l.extend([fb0[split_b], bm]); nb1_l.extend([bm, fb1[split_b]])
            nia_l.extend([fia[split_b], fia[split_b]]); nib_l.extend([fib[split_b], fib[split_b]])
        na0, na1 = np.concatenate(na0_l), np.concatenate(na1_l)
        nb0, nb1 = np.concatenate(nb0_l), np.concatenate(nb1_l)
        nia, nib = np.concatenate(nia_l), np.concatenate(nib_l)
        keep = na0 <= nb1
        a0, a1, b0, b1, ia, ib = na0[keep], na1[keep], nb0[keep], nb1[keep], nia[keep], nib[keep]
    assert len(a0) == 0, f"Region 3 uncertified boxes remaining: {len(a0)}"

    # Region 4: Tail strip a in [0, b_cut], b in [x_{M-1}, inf) via v = 1/b in [0, 1/x_{M-1}]
    x_max_iv = knots_iv[-1]
    assert (R_Q_iv / x_max_iv).b < 1
    b_cut_hi = iv_to_float_hi(R_Q_iv / (iv.mpf(1) - R_Q_iv / x_max_iv))
    assert b_cut_hi <= knots_f[-1], f"b_cut_hi={b_cut_hi} exceeds x_max={knots_f[-1]}"
    v_max_hi = iv_to_float_hi(iv.mpf(1) / x_max_iv)
    g_inf_lo = iv_to_float_lo(g_iv[-1])
    assert up(2.0 * up(c0_hi * x0d_hi)) <= g_inf_lo, "Tail small-a failed"
    a_edges_t = np.array([x for x in knots_f if x < b_cut_hi] + [b_cut_hi])
    v_edges_t = np.linspace(0.0, v_max_hi, 16)
    ta0, ta1, tia, tv0, tv1 = [], [], [], [], []
    for i in range(len(a_edges_t) - 1):
        mid = 0.5 * (a_edges_t[i] + a_edges_t[i + 1])
        idx = min(M - 2, max(0, int(np.searchsorted(knots_f, mid, side="right")) - 1))
        assert knots_f[idx] <= a_edges_t[i] and a_edges_t[i + 1] <= knots_f[idx + 1]
        for j in range(len(v_edges_t) - 1):
            ta0.append(a_edges_t[i]); ta1.append(a_edges_t[i + 1]); tia.append(idx)
            tv0.append(v_edges_t[j]); tv1.append(v_edges_t[j + 1])
    ta0, ta1, tia, tv0, tv1 = map(np.array, (ta0, ta1, tia, tv0, tv1))
    tot_tail = 0
    for depth in range(10):
        if len(ta0) == 0:
            break
        nd_t = up(up(R_Q_hi / ta0) + up(R_Q_hi * tv1)) > 1.0
        ta0, ta1, tia, tv0, tv1 = ta0[nd_t], ta1[nd_t], tia[nd_t], tv0[nd_t], tv1[nd_t]
        if len(ta0) == 0:
            break
        tot_tail += len(ta0)
        N = len(ta0); lhs_hi = np.empty(N)
        for s0 in range(0, N, 256):
            s1 = min(N, s0 + 256)
            ca0, ca1, cv0, cv1 = ta0[s0:s1], ta1[s0:s1], tv0[s0:s1], tv1[s0:s1]
            ua_lo = dn(r_lo[None, :] / ca1[:, None]); ua_hi = up(r_hi[None, :] / ca0[:, None])
            vb_lo = dn(r_lo[None, :] * cv0[:, None]); vb_hi = up(r_hi[None, :] * cv1[:, None])
            _, Khi = K_pt(ua_lo[:, :, None], vb_lo[:, None, :])
            Klo, _ = K_pt(ua_hi[:, :, None], vb_hi[:, None, :])
            sp = sum_up_flat(up(M_pos_hi[None, :, :] * Khi).reshape(s1 - s0, K * K))
            sn = sum_dn_flat(dn(M_neg_lo[None, :, :] * Klo).reshape(s1 - s0, K * K))
            br_hi = up(up(1.0 + sp) - np.maximum(0.0, sn))
            _, a1d = pow_d_iv(ca1, d)
            lhs_hi[s0:s1] = np.where(br_hi <= 0.0, 0.0, up(a1d * br_hi))
        v0d = pow_d_iv(tv0, d)[0]
        fa_lo = np.minimum(f_pt_lo(ta0, tia), f_pt_lo(ta1, tia))
        al_t, be_t = al_lo[tia], be_lo[tia]
        m_dip = (be_t > 0) & (al_t < 0)
        if np.any(m_dip):
            fa_lo = np.where(m_dip, np.maximum(0.0, np.minimum(fa_lo, -up(up(al_t * al_t) / dn(4.0 * np.where(m_dip, be_t, 1.0))))), fa_lo)
        rhs_tail_lo = dn(g_inf_lo + dn(v0d * fa_lo))
        assert_finite(lhs_hi, rhs_tail_lo)
        fail = lhs_hi > rhs_tail_lo
        if not np.any(fail):
            ta0 = ta0[:0]; break
        fa0, fa1, fia, fv0, fv1 = ta0[fail], ta1[fail], tia[fail], tv0[fail], tv1[fail]
        am, vm = 0.5 * (fa0 + fa1), 0.5 * (fv0 + fv1)
        ta0 = np.concatenate([fa0, fa0, am, am]); ta1 = np.concatenate([am, am, fa1, fa1])
        tia = np.concatenate([fia, fia, fia, fia])
        tv0 = np.concatenate([fv0, vm, fv0, vm]); tv1 = np.concatenate([vm, fv1, vm, fv1])
    assert len(ta0) == 0, f"Region 4 tail uncertified boxes remaining: {len(ta0)}"

    # Region 5: Disjoint far-field a >= b_cut, b >= x_{M-1} -> R_Q/a + R_Q/b <= 1 -> Psi === 0 <= f(a)+f(b)!

    # Exact 30-digit mpmath.iv computation of A, J, and C_LO using the EXACT same knots_iv
    A_iv = sum((p_iv[k] * p_iv[l] / (radii_iv[max(k, l)] ** s) for k in range(n_mu) for l in range(n_mu)), iv.mpf(0))
    S_dm1 = 2 * (iv.pi ** (iv.mpf(d) / 2)) / iv.gamma(iv.mpf(d) / 2)
    J_iv = S_dm1 * c0_iv * (x0_iv ** (d - s)) / (d - s)
    for i in range(M - 1):
        xa, xb = knots_iv[i], knots_iv[i + 1]
        ua, ub = xa ** d, xb ** d; du = ub - ua
        I0 = (xa ** (-s) - xb ** (-s)) / s
        Id = (xb ** (d - s) - xa ** (d - s)) / (d - s)
        J_iv += S_dm1 * (g_iv[i] * (ub * I0 - Id) + g_iv[i + 1] * (Id - ua * I0)) / du
    J_iv += S_dm1 * g_iv[-1] * (x_max_iv ** (-s)) / s
    pref = iv.mpf(d) / ((iv.mpf(s) ** (iv.mpf(s) / d)) * (iv.mpf(d - s) ** (iv.mpf(d - s) / d)))
    C_ord_iv = pref * (A_iv ** (iv.mpf(d - s) / d)) * ((2 * J_iv) ** (iv.mpf(s) / d))
    c_unord_iv = C_ord_iv / 2
    return {
        "ok": True, "d": d, "s": s, "D": D, "method": cert["method"],
        "C_ord_upper": iv_to_float_hi(C_ord_iv), "c_unord_upper": iv_to_float_hi(c_unord_iv),
        "C_ord_upper_dec8": dec_ceil_str(C_ord_iv, 8), "c_unord_upper_dec8": dec_ceil_str(c_unord_iv, 8),
        "A_upper": iv_to_float_hi(A_iv), "J_upper": iv_to_float_hi(J_iv),
        "boxes_main": tot_main, "boxes_tail": tot_tail, "elapsed_s": round(time.time() - t0, 2)
    }


# ==============================================================================
# Method II Verifier (Generalized Fefferman-de la Llave Multi-Band Hilbert Space)
# ==============================================================================

class CertifiedPhi:
    def __init__(self, d, s, N=2000):
        self.d = d; self.s = s
        d_iv = iv.mpf(d); s_iv = iv.mpf(str(s))
        self.omega_d_iv = (iv.pi ** (d_iv / 2)) / iv.gamma(d_iv / 2 + 1)
        c_inv = (iv.mpf(2) ** s_iv) * (iv.pi ** ((d_iv - 1) / 2)) / s_iv * iv.gamma((s_iv + 1) / 2) / iv.gamma((d_iv + s_iv) / 2 + 1)
        self.c_ds_iv = iv.mpf(1) / c_inv

        xs = (np.linspace(0.0, 1.0, N + 1)) ** 2
        self.us = 2.0 * xs
        assert_finite(xs, self.us)
        # Verify exactness of u_k = 2 * x_k for all grid nodes
        for k in range(N + 1):
            assert iv.mpf(float(self.us[k])) == iv.mpf(2) * iv.mpf(float(xs[k]))

        A_iv = [iv.mpf(0)] * (N + 1)
        B_iv = [iv.mpf(0)] * (N + 1)
        if d == 3:
            A0 = iv.mpf(1) / (s_iv + 1) - iv.mpf(1) / (s_iv + 3)
            for k in range(N + 1):
                xk = iv.mpf(float(xs[k]))
                A_iv[k] = A0 - (xk ** (s_iv + 1)) / (s_iv + 1) + (xk ** (s_iv + 3)) / (s_iv + 3)
                B_iv[k] = iv.mpf(2) / 3 - xk + (xk ** 3) / 3
            denom = A0
        elif d == 2:
            dA_iv = [iv.mpf(0)] * N
            dB_iv = [iv.mpf(0)] * N
            for k in range(N):
                a = iv.mpf(float(xs[k])); b = iv.mpf(float(xs[k + 1]))
                m = (a + b) / 2
                ga = iv.sqrt(iv.mpf(1) - a * a)
                gb = iv.sqrt(iv.mpf(1) - b * b) if k < N - 1 else iv.mpf(0)
                gm = iv.sqrt(iv.mpf(1) - m * m)
                I_s = (b ** (s_iv + 1) - a ** (s_iv + 1)) / (s_iv + 1)
                I_s1 = (b ** (s_iv + 2) - a ** (s_iv + 2)) / (s_iv + 2)
                I_0 = b - a
                I_1 = (b * b - a * a) / 2
                C1_sec = (gb - ga) / (b - a); C0_sec = ga - C1_sec * a
                C1_tan = -m / gm; C0_tan = iv.mpf(1) / gm
                dA_lo_iv = (C0_sec * I_s + C1_sec * I_s1).a
                dA_hi_iv = (C0_tan * I_s + C1_tan * I_s1).b
                dB_lo_iv = (C0_sec * I_0 + C1_sec * I_1).a
                dB_hi_iv = (C0_tan * I_0 + C1_tan * I_1).b
                assert dA_lo_iv <= dA_hi_iv and dB_lo_iv <= dB_hi_iv
                dA_iv[k] = iv.mpf([dA_lo_iv, dA_hi_iv])
                dB_iv[k] = iv.mpf([dB_lo_iv, dB_hi_iv])
            for k in range(N - 1, -1, -1):
                A_iv[k] = A_iv[k + 1] + dA_iv[k]
                B_iv[k] = B_iv[k + 1] + dB_iv[k]
            denom = iv.mpf("0.5") * iv.gamma((s_iv + 1) / 2) * iv.gamma(iv.mpf("1.5")) / iv.gamma((s_iv + 4) / 2)
        else:
            raise ValueError(f"Unsupported d={d}")

        # Compute phi_iv[k] directly in 30-digit mpmath.iv and convert strictly outward to float64!
        self.phi_lo = np.zeros(N + 1); self.phi_hi = np.zeros(N + 1)
        for k in range(N + 1):
            if k == 0:
                self.phi_lo[0] = self.phi_hi[0] = 1.0
            elif k == N:
                self.phi_lo[N] = self.phi_hi[N] = 0.0
            else:
                xk = iv.mpf(float(xs[k]))
                phi_k = (A_iv[k] - (xk ** s_iv) * B_iv[k]) / denom
                self.phi_lo[k] = max(0.0, iv_to_float_lo(phi_k))
                self.phi_hi[k] = min(1.0, iv_to_float_hi(phi_k))
                assert self.phi_lo[k] <= self.phi_hi[k]
        assert_finite(self.phi_lo, self.phi_hi)

        # Compute exact Lipschitz bounds directly in mpmath.iv and convert strictly outward!
        self.lip_lo = np.zeros(N); self.lip_hi = np.zeros(N)
        fac_iv = s_iv / (iv.mpf(2) * denom)
        for k in range(N):
            xa, xb = xs[k], xs[k + 1]
            if s >= 1.0:
                xsm_lo_iv = (iv.mpf(float(xa)) ** (s_iv - 1)) if xa > 0 else iv.mpf(0)
                xsm_hi_iv = iv.mpf(float(xb)) ** (s_iv - 1)
                self.lip_lo[k] = max(0.0, iv_to_float_lo(fac_iv * xsm_lo_iv * B_iv[k + 1]))
                self.lip_hi[k] = iv_to_float_hi(fac_iv * xsm_hi_iv * B_iv[k])
            else:
                xsm_lo_iv = iv.mpf(float(xb)) ** (s_iv - 1)
                self.lip_lo[k] = max(0.0, iv_to_float_lo(fac_iv * xsm_lo_iv * B_iv[k + 1]))
                if xa > 0:
                    xsm_hi_iv = iv.mpf(float(xa)) ** (s_iv - 1)
                    self.lip_hi[k] = iv_to_float_hi(fac_iv * xsm_hi_iv * B_iv[k])
                else:
                    self.lip_hi[k] = np.inf
        assert_finite(self.lip_lo)

    def eval_point(self, u):
        u = np.asarray(u, dtype=np.float64)
        assert_finite(u)
        N = len(self.us) - 1
        out_lo = np.zeros_like(u); out_hi = np.zeros_like(u)
        m_low = u <= 0.0
        out_lo = np.where(m_low, 1.0, out_lo); out_hi = np.where(m_low, 1.0, out_hi)
        m_mid = (u > 0.0) & (u < 2.0)
        if np.any(m_mid):
            um = u[m_mid]
            idx = np.clip(np.searchsorted(self.us, um, side="right") - 1, 0, N - 1)
            du_l = np.maximum(0.0, dn(um - self.us[idx]))
            du_r = np.maximum(0.0, dn(self.us[idx + 1] - um))
            lo = np.maximum(self.phi_lo[idx + 1], dn(self.phi_lo[idx + 1] + dn(self.lip_lo[idx] * du_r)))
            hi = np.minimum(self.phi_hi[idx], up(self.phi_hi[idx] - dn(self.lip_lo[idx] * du_l)))
            fin = np.isfinite(self.lip_hi[idx])
            if np.any(fin):
                lip_hi_safe = np.where(fin, self.lip_hi[idx], 0.0)
                du_l_hi = np.maximum(0.0, up(um - self.us[idx]))
                du_r_hi = np.maximum(0.0, up(self.us[idx + 1] - um))
                lo = np.where(fin, np.maximum(lo, dn(self.phi_lo[idx] - up(lip_hi_safe * du_l_hi))), lo)
                hi = np.where(fin, np.minimum(hi, up(self.phi_hi[idx + 1] + up(lip_hi_safe * du_r_hi))), hi)
            out_lo[m_mid] = np.maximum(0.0, lo); out_hi[m_mid] = np.minimum(1.0, hi)
        assert_finite(out_lo, out_hi)
        assert np.all(out_lo <= out_hi)
        return out_lo, out_hi


def verify_method2(cert):
    t0 = time.time()
    d = int(cert["d"]); s = float(cert["s"])
    s_iv = iv.mpf(str(s))
    cphi = CertifiedPhi(d, s, N=2000)

    t_edges_iv = [iv.mpf(x) for x in cert["t_edges"]]
    t_lo_hi_f = np.array([0.0] + [iv_to_float_hi(x) for x in t_edges_iv[:-1]])
    t_hi_lo_f = np.array([iv_to_float_lo(x) for x in t_edges_iv])
    t_hi_f = np.array([iv_to_float_hi(x) for x in t_edges_iv])
    assert_finite(t_lo_hi_f, t_hi_lo_f, t_hi_f)
    w_iv = [iv.mpf(x) for x in cert["w_bands"]]
    K = len(w_iv)
    # Verify 0 <= w_0 <= w_1 <= ... <= w_{K-1} <= 1
    for k in range(K):
        assert 0 <= w_iv[k].a and w_iv[k].b <= 1
        if k > 0:
            assert w_iv[k].a >= w_iv[k - 1].b
    q_iv = [iv.mpf(1)] + [iv.mpf(1) - w for w in w_iv]
    q_lo = np.array([max(0.0, iv_to_float_lo(x)) for x in q_iv])
    dq_hi = np.array([iv_to_float_hi(q_iv[k] - q_iv[k + 1]) for k in range(K)] + [iv_to_float_hi(q_iv[K])])
    assert_finite(q_lo, dq_hi)

    # Unified exact knot convention: exact float64 knots used in BOTH box coverage and J_iv
    knots_f = np.array([float(x) for x in cert["knots"]], dtype=np.float64)
    assert_finite(knots_f)
    assert np.all(knots_f > 0.0) and np.all(np.diff(knots_f) > 0.0)
    knots_iv = [iv.mpf(float(x)) for x in knots_f]
    for xf, xiv in zip(knots_f, knots_iv):
        assert xiv.a == xiv.b and float(xiv.a) == xf
    M = len(knots_iv)
    assert knots_iv[-1].a >= (2 * t_edges_iv[-1]).b
    g_iv = [iv.mpf(x) for x in cert["g_vals"]]
    for gi in g_iv:
        assert gi.a >= 0
    c0_iv = iv.mpf(cert["c0"])
    assert c0_iv.a >= iv.mpf("0.5")  # Region 1 analytic check: Psi <= a^d b^d <= 0.5*(a^{2d} + b^{2d})!

    al_lo = np.empty(M - 1); be_lo = np.empty(M - 1)
    for i in range(M - 1):
        ua, ub = knots_iv[i] ** d, knots_iv[i + 1] ** d; du = ub - ua
        al = (g_iv[i] * ub - g_iv[i + 1] * ua) / du
        be = (g_iv[i + 1] - g_iv[i]) / du
        al_lo[i], be_lo[i] = iv_to_float_lo(al), iv_to_float_lo(be)
    assert_finite(al_lo, be_lo)

    def g_lower(r0, r1, idx):
        u0l, u0h = pow_d_iv(r0, d); u1l, u1h = pow_d_iv(r1, d)
        c_, ml = al_lo[idx], be_lo[idx]
        v0 = dn(c_ + np.where(ml >= 0, dn(ml * u0l), dn(ml * u0h)))
        v1 = dn(c_ + np.where(ml >= 0, dn(ml * u1l), dn(ml * u1h)))
        res = np.maximum(0.0, np.minimum(v0, v1))
        assert_finite(res)
        return res

    def gamma_lower(r0, r1, idx):
        u0l, u0h = pow_d_iv(r0, d); u1l, u1h = pow_d_iv(r1, d)
        c_, ml = al_lo[idx], be_lo[idx]
        t0 = dn(np.where(c_ >= 0, dn(c_ / u0h), dn(c_ / u0l)) + ml)
        t1 = dn(np.where(c_ >= 0, dn(c_ / u1h), dn(c_ / u1l)) + ml)
        res = np.maximum(0.0, np.minimum(t0, t1))
        assert_finite(res)
        return res

    def bracket_upper_at_point(a, b):
        N = len(a)
        q1a_hi = np.zeros(N); q1b_hi = np.zeros(N)
        for k in range(K + 1):
            if dq_hi[k] == 0.0:
                continue
            _, pa_hi = cphi.eval_point(dn(a / t_hi_f[k]))
            _, pb_hi = cphi.eval_point(dn(b / t_hi_f[k]))
            q1a_hi = up(q1a_hi + up(dq_hi[k] * pa_hi))
            q1b_hi = up(q1b_hi + up(dq_hi[k] * pb_hi))
        sub_lo = np.zeros(N)
        for k in range(K + 1):
            if q_lo[k] == 0.0:
                continue
            a_hi_k = up(a / t_hi_lo_f[k])
            a_lo_k = dn(a / t_lo_hi_f[k]) if k > 0 else np.full(N, 2.0)
            for l in range(K + 1):
                if q_lo[l] == 0.0:
                    continue
                b_hi_l = up(b / t_hi_lo_f[l])
                b_lo_l = dn(b / t_lo_hi_f[l]) if l > 0 else np.full(N, 2.0)
                umin_hi = np.maximum(a_hi_k, b_hi_l)
                umax_lo = np.minimum(np.minimum(a_lo_k, b_lo_l), 2.0)
                m = umin_hi < umax_lo
                if np.any(m):
                    pmin_lo, _ = cphi.eval_point(umin_hi[m])
                    _, pmax_hi = cphi.eval_point(umax_lo[m])
                    ov_lo = np.maximum(0.0, dn(pmin_lo - pmax_hi))
                    sub_lo[m] = dn(sub_lo[m] + dn(dn(q_lo[k] * q_lo[l]) * ov_lo))
        res = np.minimum(1.0, np.maximum(0.0, up(up(q1a_hi + q1b_hi) - sub_lo)))
        assert_finite(res)
        return res

    # Region 4 (exact 1D tail for ALL b >= 2*t_K): a^d * q1(a) <= g[-1] on [0, 2*t_K]
    a_t_edges = np.linspace(0.0, iv_to_float_hi(2 * t_edges_iv[-1]), 4001)
    q1_t = np.zeros(len(a_t_edges) - 1)
    for k in range(K + 1):
        if dq_hi[k] == 0.0:
            continue
        _, p_hi = cphi.eval_point(dn(a_t_edges[:-1] / t_hi_f[k]))
        q1_t = up(q1_t + up(dq_hi[k] * p_hi))
    _, a1d_t = pow_d_iv(a_t_edges[1:], d)
    prod_t = up(a1d_t * q1_t)
    assert_finite(q1_t, prod_t)
    c_inf_cert = float(np.max(prod_t))
    assert iv_to_float_lo(g_iv[-1]) >= c_inf_cert, f"Tail 1D failed: {g_iv[-1]} < {c_inf_cert}"

    # Region 2: Strip [0, x0] x [x0, x_{M-1}] exact 1D quadratic check
    x0d_hi = pow_d_iv(np.array([knots_f[0]]), d)[1][0]
    x02d_lo = dn(pow_d_iv(np.array([knots_f[0]]), d)[0][0] ** 2)
    for i in range(M - 1):
        u0l, u0h = pow_d_iv(np.array([knots_f[i]]), d)
        u1l, u1h = pow_d_iv(np.array([knots_f[i + 1]]), d)
        A1 = dn(al_lo[i] - x0d_hi); B1 = be_lo[i]; C1 = dn(0.5 * x02d_lo)
        def quad_lo(ul, uh):
            return dn(dn((dn(A1 * ul) if A1 >= 0 else dn(A1 * uh)) +
                         (dn(B1 * dn(ul * ul)) if B1 >= 0 else dn(B1 * up(uh * uh)))) + C1)
        mn = min(quad_lo(u0l[0], u0h[0]), quad_lo(u1l[0], u1h[0]))
        if B1 > 0 and A1 < 0:
            ust_lo = dn((-A1) / up(2.0 * B1)); ust_hi = up((-A1) / dn(2.0 * B1))
            if ust_hi >= u0l[0] and ust_lo <= u1h[0]:
                mn = min(mn, dn(C1 - up(up(A1 * A1) / dn(4.0 * B1))))
        assert_finite(mn)
        assert mn >= 0.0, f"FdlL strip failed at knot {i}: {mn}"

    # Region 3: Main triangle [x0, 2*t_K]^2 (a <= b) using exact global monotonicity + AM-GM!
    ii, jj = np.triu_indices(M - 1)
    a0, a1 = knots_f[ii].copy(), knots_f[ii + 1].copy()
    b0, b1 = knots_f[jj].copy(), knots_f[jj + 1].copy()
    ia, ib = ii.copy(), jj.copy()
    tot_main = 0
    for depth in range(10):
        if len(a0) == 0:
            break
        tot_main += len(a0)
        br_hi = bracket_upper_at_point(a0, b0)
        ga_lo, gb_lo = g_lower(a0, a1, ia), g_lower(b0, b1, ib)
        a0d, a1d = pow_d_iv(a0, d)[0], pow_d_iv(a1, d)[1]
        _, b1d = pow_d_iv(b1, d)
        lhs1 = up(a1d * br_hi)
        rhs1 = dn(dn(dn(a0d / b1d) * ga_lo) + gb_lo)
        rhs2 = dn(dn(ga_lo / b1d) + dn(gb_lo / a1d))
        gma, gmb = gamma_lower(a0, a1, ia), gamma_lower(b0, b1, ib)
        rhs3 = dn(2.0 * dn(np.sqrt(np.maximum(0.0, dn(gma * gmb)))))
        assert_finite(br_hi, lhs1, rhs1, rhs2, rhs3)
        fail = (lhs1 > rhs1) & (br_hi > rhs2) & (br_hi > rhs3)
        if not np.any(fail):
            a0 = a0[:0]; break
        fa0, fa1, fb0, fb1, fia, fib = a0[fail], a1[fail], b0[fail], b1[fail], ia[fail], ib[fail]
        am, bm = 0.5 * (fa0 + fa1), 0.5 * (fb0 + fb1)
        na0 = np.concatenate([fa0, fa0, am, am]); na1 = np.concatenate([am, am, fa1, fa1])
        nb0 = np.concatenate([fb0, bm, fb0, bm]); nb1 = np.concatenate([bm, fb1, bm, fb1])
        nia = np.concatenate([fia, fia, fia, fia]); nib = np.concatenate([fib, fib, fib, fib])
        keep = na0 <= nb1
        a0, a1, b0, b1, ia, ib = na0[keep], na1[keep], nb0[keep], nb1[keep], nia[keep], nib[keep]
    assert len(a0) == 0, f"FdlL main uncertified boxes remaining: {len(a0)}"

    # Exact 30-digit mpmath.iv A, J, and C_LO using the EXACT same knots_iv
    A_iv = (cphi.c_ds_iv * cphi.omega_d_iv / s_iv) * (t_edges_iv[-1] ** (-s_iv))
    for k in range(K):
        A_iv += (cphi.c_ds_iv * cphi.omega_d_iv / s_iv) * (w_iv[k] ** 2) * (t_edges_iv[k] ** (-s_iv) - t_edges_iv[k + 1] ** (-s_iv))
    S_dm1 = 2 * (iv.pi ** (iv.mpf(d) / 2)) / iv.gamma(iv.mpf(d) / 2)
    J_iv = S_dm1 * c0_iv * (knots_iv[0] ** (d - s_iv)) / (d - s_iv)
    for i in range(M - 1):
        xa, xb = knots_iv[i], knots_iv[i + 1]
        ua, ub = xa ** d, xb ** d; du = ub - ua
        I0 = (xa ** (-s_iv) - xb ** (-s_iv)) / s_iv
        Id = (xb ** (d - s_iv) - xa ** (d - s_iv)) / (d - s_iv)
        J_iv += S_dm1 * (g_iv[i] * (ub * I0 - Id) + g_iv[i + 1] * (Id - ua * I0)) / du
    J_iv += S_dm1 * g_iv[-1] * (knots_iv[-1] ** (-s_iv)) / s_iv
    pref = iv.mpf(d) / ((s_iv ** (s_iv / d)) * ((d - s_iv) ** ((d - s_iv) / d)))
    C_ord_iv = pref * (A_iv ** ((d - s_iv) / d)) * ((2 * J_iv) ** (s_iv / d))
    c_unord_iv = C_ord_iv / 2
    return {
        "ok": True, "d": d, "s": s, "method": cert["method"],
        "C_ord_upper": iv_to_float_hi(C_ord_iv), "c_unord_upper": iv_to_float_hi(c_unord_iv),
        "C_ord_upper_dec8": dec_ceil_str(C_ord_iv, 8), "c_unord_upper_dec8": dec_ceil_str(c_unord_iv, 8),
        "A_upper": iv_to_float_hi(A_iv), "J_upper": iv_to_float_hi(J_iv),
        "boxes_main": tot_main, "boxes_tail": 4000, "elapsed_s": round(time.time() - t0, 2)
    }


# ==============================================================================
# Theorem 1: Universal Closed-Form Analytic FdlL Upper Bound (all d >= 2, 0 < s < d)
# ==============================================================================

def verify_universal_analytic_bound(d, s):
    """Certify Theorem 1 upper bound in 30-digit mpmath.iv via 1D monotone enclosure of M_{d,s}."""
    d_iv = iv.mpf(d); s_iv = iv.mpf(str(s))
    A_iv = (iv.sqrt(iv.pi) / (iv.mpf(2) ** s_iv)) * iv.gamma((d_iv + s_iv) / 2 + 1) / (iv.gamma(d_iv / 2 + 1) * iv.gamma((s_iv + 1) / 2))
    S_dm1 = 2 * (iv.pi ** (d_iv / 2)) / iv.gamma(d_iv / 2)
    N = 1000
    h_iv = iv.mpf(1) / N
    t_pow_hi = [iv.mpf(j) / N for j in range(N + 1)]
    ts_hi = [t ** s_iv for t in t_pow_hi]
    om_hi = [(iv.mpf(1) - t * t) ** ((d_iv - 1) / 2) for t in t_pow_hi]
    S1 = [iv.mpf(0)] * (N + 1)
    S0_lo = [iv.mpf(0)] * (N + 1)
    for j in range(N - 1, -1, -1):
        S1[j] = S1[j + 1] + ts_hi[j + 1] * om_hi[j] * h_iv
        S0_lo[j] = S0_lo[j + 1] + om_hi[j + 1] * h_iv
    denom = iv.mpf("0.5") * iv.gamma((s_iv + 1) / 2) * iv.gamma((d_iv + 1) / 2) / iv.gamma((d_iv + s_iv) / 2 + 1)
    M_hi = iv.mpf(0)
    for k in range(N):
        num_k = S1[k] - ts_hi[k] * S0_lo[k]
        phi_k_hi = num_k / denom
        val = ((2 * t_pow_hi[k + 1]) ** d_iv) * phi_k_hi
        if val.b > M_hi.b:
            M_hi = val.b
    J_iv = S_dm1 * (d_iv / (2 * s_iv * (d_iv - s_iv))) * ((2 * M_hi) ** (1 - s_iv / d_iv))
    pref = d_iv / ((s_iv ** (s_iv / d_iv)) * ((d_iv - s_iv) ** ((d_iv - s_iv) / d_iv)))
    C_ord_iv = pref * (A_iv ** (1 - s_iv / d_iv)) * ((2 * J_iv) ** (s_iv / d_iv))
    c_unord_iv = C_ord_iv / 2
    return iv_to_float_hi(C_ord_iv), iv_to_float_hi(c_unord_iv), dec_ceil_str(C_ord_iv, 6), dec_ceil_str(c_unord_iv, 6)


# ==============================================================================
# Certified Lattice Ewald Epstein Zeta Lower Bounds + N=1 Uniform-Ball Bound
# ==============================================================================

def gammainc_iv_validated(a_iv, x_iv):
    """
    100% validated mpmath.iv enclosure of the upper incomplete gamma function Gamma(a, x)
    for 0 < a <= 2 and x > 0 (zero point evaluations of mp.gammainc!).

    Proof:
      1. Since t^{a-1} e^{-t} > 0, Gamma(a, x) is strictly decreasing in x > 0, so
         Gamma(a, x_hi) <= Gamma(a, x) <= Gamma(a, x_lo).
      2. For any point x0 > 0, the Kummer power series
           gamma(a, x0) = x0^a * exp(-x0) * sum_{n=0}^{infty} x0^n / (a)_{n+1}
         has ALL STRICTLY POSITIVE terms (verified by differentiating x0^a e^{-x0} S(x0)).
      3. Truncating after N > x0 terms leaves a strictly positive remainder bounded by the
         exact geometric series
           0 <= sum_{n=N}^{infty} x0^n / (a)_{n+1} <= term_N / (1 - x0 / (a + N + 1)).
      4. Subtracting from iv.gamma(a_iv) in high-precision mpmath.iv (iv.dps = 70) gives
         a validated two-sided enclosure of Gamma(a, x).
    """
    assert a_iv.a > 0 and a_iv.b <= 2 and x_iv.a > 0
    ga = iv.gamma(a_iv)

    def at_pt(x0):
        N = max(80, int(iv_to_float_hi(x0) * 4.5) + 80)
        s_sum = iv.mpf(0)
        term = iv.mpf(1) / a_iv
        for n in range(N):
            s_sum += term
            term = term * x0 / (a_iv + (n + 1))
        ratio = x0 / (a_iv + (N + 1))
        assert ratio.b < 1
        tail_hi = (term / (iv.mpf(1) - ratio)).b
        s_enc = s_sum + iv.mpf([0, tail_hi])
        gam_lower = (x0 ** a_iv) * iv.exp(-x0) * s_enc
        res = ga - gam_lower
        lo = res.a if res.a > 0 else iv.mpf(0)
        return iv.mpf([lo, res.b])

    lo_enc = at_pt(x_iv.b)
    hi_enc = at_pt(x_iv.a)
    assert lo_enc.a <= hi_enc.b
    return iv.mpf([lo_enc.a, hi_enc.b])


def certified_ewald_lower_bound(d, s, vecs_L, vecs_Lstar, r2_cut_L_iv, r2_cut_Lstar_iv, rho_pack_L_lb, rho_pack_Lstar_lb):
    """
    Certifies a RIGOROUS LOWER BOUND on -zeta_L(s) in 70-digit mpmath.iv:
      -zeta_L(s) = (pi^{s/2} / Gamma(s/2)) * [ 2/s + 2/(d-s) - S_L - S_Lstar ],
    where S_L = sum_{v in L\\{0}} (pi |v|^2)^{-s/2} Gamma(s/2, pi |v|^2) > 0.
    Every retained term is enclosed via gammainc_iv_validated (positive-term Kummer series
    with exact geometric tail bound, zero point evaluations).
    Every omitted shell |v| in (R + m, R + m + 1] (m >= 0) is bounded by exact sphere packing
    with packing radius >= rho_pack:
      #{v in L : R+m < |v| <= R+m+1} <= ((R + m + 1 + rho_pack) / rho_pack)^d <= (2*(R + m + 2))^d
    (verified rho_pack >= 1/2), and (pi r^2)^{-a} Gamma(a, pi r^2) <= 2 / (pi r^2) * exp(-pi r^2)
    for 0 < a <= 2 and pi r^2 >= 10 (verified in mpmath.iv). All tail and endpoint bounds are
    propagated strictly outward in mpmath.iv.
    """
    old_dps = iv.dps
    iv.dps = 70
    try:
        s_iv = iv.mpf(str(s)); d_iv = iv.mpf(d)
        pi_iv = iv.pi
        a1_iv = s_iv / 2
        a2_iv = (d_iv - s_iv) / 2
        assert a1_iv.a > 0 and a1_iv.b <= 2 and a2_iv.a > 0 and a2_iv.b <= 2

        sum_L = iv.mpf(0)
        for r2_iv, mult in vecs_L:
            x = pi_iv * r2_iv
            sum_L += iv.mpf(mult) * (x ** (-a1_iv)) * gammainc_iv_validated(a1_iv, x)

        sum_Ls = iv.mpf(0)
        for k2_iv, mult in vecs_Lstar:
            x = pi_iv * k2_iv
            sum_Ls += iv.mpf(mult) * (x ** (-a2_iv)) * gammainc_iv_validated(a2_iv, x)

        def shell_tail_ub(r2_cut_iv, rho_lb):
            assert rho_lb >= iv.mpf("0.5") and rho_lb <= iv.mpf(1)
            x_cut = pi_iv * r2_cut_iv
            assert x_cut.a >= 10  # ensures x^{-a} Gamma(a, x) <= (2/x) * exp(-x) for 0 < a <= 2
            R_iv = iv.sqrt(r2_cut_iv)
            # Shell ratio bound: ((R+m+3)/(R+m+2))^d * exp(-pi*(2*(R+m)+1)) <= ((R+3)/(R+2))^d * exp(-pi*(2*R+1)) < 1/2
            q_shell = (((R_iv + 3) / (R_iv + 2)) ** d) * iv.exp(-pi_iv * (2 * R_iv + 1))
            assert q_shell.b < iv.mpf("0.5")
            geom_sum = iv.mpf(1) / (iv.mpf(1) - q_shell)
            # Packing count bound: ((R + m + 1 + rho_lb) / rho_lb)^d <= (2 * (R + m + 2))^d since 1/2 <= rho_lb <= 1
            count0 = ((R_iv + 2) / rho_lb) ** d
            term0 = (iv.mpf(2) / x_cut) * iv.exp(-x_cut)
            return (count0 * term0 * geom_sum).b

        tail_L_hi = shell_tail_ub(r2_cut_L_iv, rho_pack_L_lb)
        tail_Ls_hi = shell_tail_ub(r2_cut_Lstar_iv, rho_pack_Lstar_lb)

        bracket = iv.mpf(2) / s_iv + iv.mpf(2) / (d_iv - s_iv) - (sum_L + iv.mpf([0, tail_L_hi])) - (sum_Ls + iv.mpf([0, tail_Ls_hi]))
        res = (pi_iv ** (s_iv / 2) / iv.gamma(s_iv / 2)) * bracket
        res_unord = res / 2
        return (
            iv_to_float_lo(res), iv_to_float_hi(res),
            iv_to_float_lo(res_unord),
            dec_floor_str(res, 9), dec_floor_str(res_unord, 9),
        )
    finally:
        iv.dps = old_dps


def build_lattice_shells():
    old_dps = iv.dps
    iv.dps = 70
    try:
        # 2D triangular A_2 (self-dual, covolume 1): min |v|^2 = 2/sqrt(3), rho = sqrt(2/sqrt(3))/2 > 0.537
        c2_tri = iv.mpf(2) / iv.sqrt(3)
        rho_tri = (iv.sqrt(c2_tri) / 2).a
        assert rho_tri > iv.mpf("0.53")
        cnt_tri = Counter()
        Q_tri = 25
        # Since n1^2 + n1*n2 + n2^2 >= (3/4)*max(n1^2, n2^2), q <= 25 => |n1|, |n2| <= 5 < 8
        for n1 in range(-8, 9):
            for n2 in range(-8, 9):
                if n1 == 0 and n2 == 0:
                    continue
                q = n1 * n1 + n1 * n2 + n2 * n2
                if q <= Q_tri:
                    cnt_tri[q] += 1
        vecs_tri = [(c2_tri * q, m) for q, m in cnt_tri.items()]
        r2_cut_tri_iv = (c2_tri * Q_tri).a

        # 3D BCC (covolume 1): a_bcc = 2^{1/3}, min |v|^2 = (3/4)*2^{2/3} > 1.19, rho > 0.545
        a_bcc = iv.mpf(2) ** (iv.mpf(1) / 3)
        rho_bcc = (iv.sqrt(((a_bcc / 2) ** 2) * 3) / 2).a
        assert rho_bcc > iv.mpf("0.54")
        cnt_bcc = Counter()
        Q_bcc = 48
        # q = n1^2 + n2^2 + n3^2 <= 48 => |n_i| <= 6 < 10
        for n1 in range(-10, 11):
            for n2 in range(-10, 11):
                for n3 in range(-10, 11):
                    if n1 == 0 and n2 == 0 and n3 == 0:
                        continue
                    if n1 % 2 == n2 % 2 == n3 % 2:
                        q = n1 * n1 + n2 * n2 + n3 * n3
                        if q <= Q_bcc:
                            cnt_bcc[q] += 1
        vecs_bcc = [(((a_bcc / 2) ** 2) * q, m) for q, m in cnt_bcc.items()]
        r2_cut_bcc_iv = (((a_bcc / 2) ** 2) * Q_bcc).a

        # 3D FCC (dual of BCC, covolume 1): min |k|^2 = 2 * 2^{-2/3} = 2^{1/3} > 1.259, rho > 0.561
        rho_fcc = (iv.sqrt(((iv.mpf(1) / a_bcc) ** 2) * 2) / 2).a
        assert rho_fcc > iv.mpf("0.56")
        cnt_fcc = Counter()
        Q_fcc = 32
        # q = m1^2 + m2^2 + m3^2 <= 32 => |m_i| <= 5 < 8
        for m1 in range(-8, 9):
            for m2 in range(-8, 9):
                for m3 in range(-8, 9):
                    if m1 == 0 and m2 == 0 and m3 == 0:
                        continue
                    if (m1 + m2 + m3) % 2 == 0:
                        q = m1 * m1 + m2 * m2 + m3 * m3
                        if q <= Q_fcc:
                            cnt_fcc[q] += 1
        vecs_fcc = [(((iv.mpf(1) / a_bcc) ** 2) * q, m) for q, m in cnt_fcc.items()]
        r2_cut_fcc_iv = (((iv.mpf(1) / a_bcc) ** 2) * Q_fcc).a
        return vecs_tri, r2_cut_tri_iv, rho_tri, vecs_bcc, r2_cut_bcc_iv, rho_bcc, vecs_fcc, r2_cut_fcc_iv, rho_fcc
    finally:
        iv.dps = old_dps


def certified_ball_N1_lower_bound_3d(s):
    """Exact elementary N=1 uniform unit ball lower bound in R^3 for any 0 < s < 3."""
    s_iv = iv.mpf(str(s))
    I_ball = (iv.mpf(16) * (iv.pi ** 2) / 3) * (iv.mpf(2) ** (3 - s_iv)) * (
        iv.mpf(1) / (3 - s_iv) - iv.mpf(3) / (2 * (4 - s_iv)) + iv.mpf(1) / (2 * (6 - s_iv))
    )
    vol = iv.mpf(4) * iv.pi / 3
    res = I_ball / (vol ** (2 - s_iv / 3))
    res_unord = res / 2
    return (
        iv_to_float_lo(res), iv_to_float_hi(res),
        iv_to_float_lo(res_unord),
        dec_floor_str(res, 9), dec_floor_str(res_unord, 9),
    )


def main():
    t_start = time.time()
    cert_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "certificates.json")
    with open(cert_path, "r", encoding="utf-8") as fp:
        bundle = json.load(fp)

    print("=" * 88)
    print("PC-9149 ZERO-TRUST INTERVAL-ARITHMETIC VERIFICATION (STRICT OUTWARD ROUNDING)")
    print("=" * 88)

    # 0. Regression check on CertifiedPhi at d=3, s=1/2, grid index 1507 (review point 1)
    cphi_check = CertifiedPhi(3, 0.5, N=2000)
    x_1507 = iv.mpf(float(cphi_check.us[1507])) / iv.mpf(2)
    s_half = iv.mpf("0.5")
    A0_c = iv.mpf(1) / (s_half + 1) - iv.mpf(1) / (s_half + 3)
    Ak_c = A0_c - (x_1507 ** (s_half + 1)) / (s_half + 1) + (x_1507 ** (s_half + 3)) / (s_half + 3)
    Bk_c = iv.mpf(2) / 3 - x_1507 + (x_1507 ** 3) / 3
    phi_exact_1507 = (Ak_c - (x_1507 ** s_half) * Bk_c) / A0_c
    assert iv.mpf(cphi_check.phi_lo[1507]) <= phi_exact_1507.a and phi_exact_1507.b <= iv.mpf(cphi_check.phi_hi[1507])
    print(f"\n[0] CertifiedPhi outward check (d=3, s=0.5, idx=1507): "
          f"phi_lo={cphi_check.phi_lo[1507]:.17g} <= exact <= phi_hi={cphi_check.phi_hi[1507]:.17g} [PASS]", flush=True)

    # 1. Verify all 8 upper-bound certificates
    print("\n[1] Building mpmath.iv-certified arcsin lookup table (N=4000)...", flush=True)
    cert_asin = CertifiedAsin(N=4000)
    upper_results = {}
    print("\n[2] Verifying all 8 upper-bound certificates over ALL of [0, inf)^2:", flush=True)
    for key, cert in bundle.items():
        if cert["method"].startswith("isometric_embedding"):
            res = verify_method1(cert, cert_asin)
        elif cert["method"] == "fdll_multiband":
            res = verify_method2(cert)
        else:
            raise ValueError(f"Unknown method: {cert['method']}")
        assert res["ok"], f"Certificate {key} FAILED!"
        assert res["C_ord_upper"] <= cert["certified_C_ord_upper"] + 1e-7, (
            f"{key}: recomputed {res['C_ord_upper']} > stored {cert['certified_C_ord_upper']}"
        )
        upper_results[key] = res
        print(f"  PASS {key:18s} (d={res['d']}, s={res['s']:3g}) | C_LO <= {res['C_ord_upper_dec8']} "
              f"(c_LO <= {res['c_unord_upper_dec8']}) | boxes=({res['boxes_main']},{res['boxes_tail']}) | {res['elapsed_s']:5.2f}s", flush=True)

    # 2. Verify Theorem 1 universal analytic bound across representative (d, s)
    print("\n[3] Verifying Theorem 1 universal analytic FdlL upper bound (mpmath.iv, outward ceiling):", flush=True)
    univ_cases = [(2, 0.5), (2, 1), (2, 1.5), (3, 0.5), (3, 1), (3, 1.5), (3, 2), (3, 2.5), (4, 1), (4, 2), (8, 1), (8, 4)]
    univ_results = {}
    for d, s in univ_cases:
        Co, cu, Co_d6, cu_d6 = verify_universal_analytic_bound(d, s)
        univ_results[f"d{d}_s{s}"] = {"C_ord_upper": Co, "c_unord_upper": cu, "C_ord_upper_dec6": Co_d6}
        print(f"  PASS (d={d}, s={s:3g}): C_LO <= {Co_d6:>11s} (c_LO <= {cu_d6:>10s})", flush=True)

    # 3. Verify certified lower bounds (validated Kummer-series Ewald + N=1 uniform ball)
    print("\n[4] Verifying certified lattice Ewald & N=1 lower bounds (70-digit validated mpmath.iv, outward floor):", flush=True)
    vecs_tri, r2_tri, rho_tri, vecs_bcc, r2_bcc, rho_bcc, vecs_fcc, r2_fcc, rho_fcc = build_lattice_shells()
    lower_results = {}
    for s in [0.5, 1.0, 1.5]:
        lo, hi, lo_u, lo_d9, lo_u_d9 = certified_ewald_lower_bound(2, s, vecs_tri, vecs_tri, r2_tri, r2_tri, rho_tri, rho_tri)
        lower_results[f"2D_A2_s{s}"] = {"C_ord_lower": lo, "c_unord_lower": lo_u, "C_ord_lower_dec9": lo_d9, "proved_UEG": True}
        print(f"  PASS 2D A_2 (s={s:3g}): C_LO >= {lo_d9:>12s} (c_LO >= {lo_u_d9:>11s}) [rigorous via s in [d-2,d)]", flush=True)
    for s in [1.0, 1.5, 2.0, 2.5]:
        lo, hi, lo_u, lo_d9, lo_u_d9 = certified_ewald_lower_bound(3, s, vecs_bcc, vecs_fcc, r2_bcc, r2_fcc, rho_bcc, rho_fcc)
        lower_results[f"3D_BCC_s{s}"] = {"C_ord_lower": lo, "c_unord_lower": lo_u, "C_ord_lower_dec9": lo_d9, "proved_UEG": True}
        print(f"  PASS 3D BCC (s={s:3g}): C_LO >= {lo_d9:>12s} (c_LO >= {lo_u_d9:>11s}) [rigorous via s in [d-2,d)]", flush=True)
    lo_b05, hi_b05, lo_u_b05, lo_b05_d9, lo_u_b05_d9 = certified_ewald_lower_bound(3, 0.5, vecs_bcc, vecs_fcc, r2_bcc, r2_fcc, rho_bcc, rho_fcc)
    lo_ball05, _, lo_u_ball05, lo_ball05_d9, lo_u_ball05_d9 = certified_ball_N1_lower_bound_3d(0.5)
    lower_results["3D_BCC_s0.5"] = {"C_ord_lower": lo_b05, "c_unord_lower": lo_u_b05, "C_ord_lower_dec9": lo_b05_d9, "proved_UEG": True}
    lower_results["3D_BallN1_s0.5"] = {"C_ord_lower": lo_ball05, "c_unord_lower": lo_u_ball05, "C_ord_lower_dec9": lo_ball05_d9, "proved_N1": True}
    print(f"  PASS 3D BCC (s=0.5): C_LO >= {lo_b05_d9:>12s} (c_LO >= {lo_u_b05_d9:>11s}) [rigorous via LLS 2019 arXiv:1905.09138 Sec. VI Thm. 2: max(0,d-4) < s < d]", flush=True)
    print(f"  PASS 3D N=1 ball (s=0.5): C_LO >= {lo_ball05_d9:>12s} (c_LO >= {lo_u_ball05_d9:>11s}) [auxiliary elementary N=1 lower bound]", flush=True)

    # 4. Sanity check: verify L < U for every single bracket!
    assert lower_results["2D_A2_s1.0"]["C_ord_lower"] < upper_results["2D_Coulomb"]["C_ord_upper"]
    assert lower_results["3D_BCC_s2.0"]["C_ord_lower"] < upper_results["3D_InverseSquare"]["C_ord_upper"]
    assert lower_results["3D_BCC_s1.0"]["C_ord_lower"] < upper_results["3D_Coulomb"]["C_ord_upper"]
    assert lower_results["2D_A2_s0.5"]["C_ord_lower"] < upper_results["2D_Riesz_s05"]["C_ord_upper"]
    assert lower_results["2D_A2_s1.5"]["C_ord_lower"] < upper_results["2D_Riesz_s15"]["C_ord_upper"]
    assert lower_results["3D_BCC_s0.5"]["C_ord_lower"] < upper_results["3D_Riesz_s05"]["C_ord_upper"]
    assert lower_results["3D_BallN1_s0.5"]["C_ord_lower"] < lower_results["3D_BCC_s0.5"]["C_ord_lower"]
    assert lower_results["3D_BCC_s1.5"]["C_ord_lower"] < upper_results["3D_Riesz_s15"]["C_ord_upper"]
    assert lower_results["3D_BCC_s2.5"]["C_ord_lower"] < upper_results["3D_Riesz_s25"]["C_ord_upper"]

    elapsed = round(time.time() - t_start, 2)
    print(f"\nALL CHECKS PASSED in {elapsed}s!")
    verdict = {
        "problem": "PC-9149",
        "valid": True,
        "all_8_certificates_verified": True,
        "universal_analytic_theorem_verified": True,
        "lattice_lower_bounds_verified": True,
        "key_bounds_ordered_pair_outward_dec": {
            "C_LO(1, 2)_upper": upper_results["2D_Coulomb"]["C_ord_upper_dec8"],
            "C_LO(1, 2)_lower": lower_results["2D_A2_s1.0"]["C_ord_lower_dec9"],
            "C_LO(2, 3)_upper": upper_results["3D_InverseSquare"]["C_ord_upper_dec8"],
            "C_LO(2, 3)_lower": lower_results["3D_BCC_s2.0"]["C_ord_lower_dec9"],
            "C_LO(1, 3)_upper": upper_results["3D_Coulomb"]["C_ord_upper_dec8"],
            "C_LO(1, 3)_lower": lower_results["3D_BCC_s1.0"]["C_ord_lower_dec9"],
            "C_LO(0.5, 2)_upper": upper_results["2D_Riesz_s05"]["C_ord_upper_dec8"],
            "C_LO(0.5, 2)_lower": lower_results["2D_A2_s0.5"]["C_ord_lower_dec9"],
            "C_LO(1.5, 2)_upper": upper_results["2D_Riesz_s15"]["C_ord_upper_dec8"],
            "C_LO(1.5, 2)_lower": lower_results["2D_A2_s1.5"]["C_ord_lower_dec9"],
            "C_LO(0.5, 3)_upper": upper_results["3D_Riesz_s05"]["C_ord_upper_dec8"],
            "C_LO(0.5, 3)_lower": lower_results["3D_BCC_s0.5"]["C_ord_lower_dec9"],
            "C_LO(1.5, 3)_upper": upper_results["3D_Riesz_s15"]["C_ord_upper_dec8"],
            "C_LO(1.5, 3)_lower": lower_results["3D_BCC_s1.5"]["C_ord_lower_dec9"],
            "C_LO(2.5, 3)_upper": upper_results["3D_Riesz_s25"]["C_ord_upper_dec8"],
            "C_LO(2.5, 3)_lower": lower_results["3D_BCC_s2.5"]["C_ord_lower_dec9"],
        },
        "elapsed_seconds": elapsed
    }
    print(json.dumps(verdict))


if __name__ == "__main__":
    main()
