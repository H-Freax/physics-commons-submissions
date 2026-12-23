#!/usr/bin/env python3
"""Independent verifier for Physics Commons PC-12585.

Verifies Theorems 1-4 of submission/solution.md using:
  1. Exact rational arithmetic (fractions.Fraction) for all polynomial,
     Gegenbauer-recurrence, primal-dual LP, fourth/sixth-moment Laplace,
     and infinite-family positivity proofs (Theorems 3 and 4).
  2. High-precision numerical cross-checks (using a self-contained 55-digit
     outward-rounded Decimal/AGM engine with verified directed sqrt, exact
     copy_negate(), justified AGM tail precondition, and endpoint-verified
     monotone inversion, plus optional mpmath cross-check) for the elliptic
     identities, decreasing involution of Lemma 2.1, strict Shannon comparison
     of Lemma 2.2, boundary asymptotics, and Barg-Musin / slice thresholds.
     (All global claims in Theorems 1-2 are established by the analytic proofs
     in submission/solution.md.)
  3. Optional independent finite-d LP cross-check via scipy.optimize.linprog
     when scipy is installed.
  4. Explicit negative / falsification controls confirming load-bearing thresholds,
     including the exact distinction between the d=25 fourth-moment sufficient
     cutoff and the fact that LP equality D_S(24, 1/24) = 73 already holds at d=24.

Exit code 0 iff all checks and negative controls pass.
Final stdout line is a structured `VERDICT_JSON: {...}` payload.
"""

from __future__ import annotations

import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import decimal
from decimal import Decimal
from fractions import Fraction
import json
import math
import sys
import time

try:
    import mpmath as _mp
    HAS_MPMATH = True
except Exception:
    _mp = None
    HAS_MPMATH = False

try:
    import numpy as _np
    from scipy.optimize import linprog as _linprog
    from scipy.special import eval_gegenbauer as _eval_gegenbauer
    HAS_SCIPY = True
except Exception:
    HAS_SCIPY = False


# =============================================================================
# High-precision outward-rounded Decimal interval arithmetic + AGM elliptic engine
# (zero external dependencies; avoids default-context rounding on negation/sqrt/pow)
# =============================================================================

_PREC = 55
_CTX_LO = decimal.Context(prec=_PREC, rounding=decimal.ROUND_FLOOR)
_CTX_HI = decimal.Context(prec=_PREC, rounding=decimal.ROUND_CEILING)


def _to_dec(x) -> Decimal:
    if isinstance(x, Decimal):
        return x
    if isinstance(x, int):
        return Decimal(x)
    return Decimal(str(x))


def _sqrt_lo(x: Decimal) -> Decimal:
    """Directed-downward sqrt: guarantees lo >= 0 and lo^2 <= x (in exact/CEILING)."""
    if x < 0:
        raise ValueError("sqrt of negative number")
    if x == 0:
        return Decimal(0)
    # Python Decimal.sqrt() always uses ROUND_HALF_EVEN; adjust downward until verified.
    r = _CTX_LO.sqrt(x)
    while _CTX_HI.multiply(r, r) > x:
        r = _CTX_LO.next_minus(r)
    if r < 0:
        r = Decimal(0)
    assert _CTX_HI.multiply(r, r) <= x
    return r


def _sqrt_hi(x: Decimal) -> Decimal:
    """Directed-upward sqrt: guarantees hi^2 >= x (in exact/FLOOR)."""
    if x < 0:
        raise ValueError("sqrt of negative number")
    if x == 0:
        return Decimal(0)
    r = _CTX_HI.sqrt(x)
    while _CTX_LO.multiply(r, r) < x:
        r = _CTX_HI.next_plus(r)
    assert _CTX_LO.multiply(r, r) >= x
    return r


class IV:
    """Outward-rounded closed interval [lo, hi] using 55-digit Decimal."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if isinstance(lo, IV) and hi is None:
            self.lo, self.hi = lo.lo, lo.hi
            return
        if hi is None:
            d = _to_dec(lo)
            self.lo = _CTX_LO.plus(d)
            self.hi = _CTX_HI.plus(d)
        else:
            dlo = _to_dec(lo)
            dhi = _to_dec(hi)
            self.lo = _CTX_LO.plus(dlo)
            self.hi = _CTX_HI.plus(dhi)
        if self.lo > self.hi:
            raise ValueError(f"Invalid interval [{self.lo}, {self.hi}]")

    @property
    def mid(self) -> float:
        return float(_CTX_LO.divide(_CTX_LO.add(self.lo, self.hi), Decimal(2)))

    @property
    def width(self) -> float:
        return float(_CTX_HI.subtract(self.hi, self.lo))

    def __neg__(self) -> IV:
        # copy_negate() flips the sign bit exactly without invoking default-context rounding.
        return IV(self.hi.copy_negate(), self.lo.copy_negate())

    def __add__(self, other) -> IV:
        o = other if isinstance(other, IV) else IV(other)
        return IV(_CTX_LO.add(self.lo, o.lo), _CTX_HI.add(self.hi, o.hi))

    __radd__ = __add__

    def __sub__(self, other) -> IV:
        o = other if isinstance(other, IV) else IV(other)
        return IV(_CTX_LO.subtract(self.lo, o.hi), _CTX_HI.subtract(self.hi, o.lo))

    def __rsub__(self, other) -> IV:
        return IV(other) - self

    def __mul__(self, other) -> IV:
        o = other if isinstance(other, IV) else IV(other)
        los = (
            _CTX_LO.multiply(self.lo, o.lo),
            _CTX_LO.multiply(self.lo, o.hi),
            _CTX_LO.multiply(self.hi, o.lo),
            _CTX_LO.multiply(self.hi, o.hi),
        )
        his = (
            _CTX_HI.multiply(self.lo, o.lo),
            _CTX_HI.multiply(self.lo, o.hi),
            _CTX_HI.multiply(self.hi, o.lo),
            _CTX_HI.multiply(self.hi, o.hi),
        )
        return IV(min(los), max(his))

    __rmul__ = __mul__

    def __truediv__(self, other) -> IV:
        o = other if isinstance(other, IV) else IV(other)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError("Interval division across zero")
        inv = IV(_CTX_LO.divide(Decimal(1), o.hi), _CTX_HI.divide(Decimal(1), o.lo))
        return self * inv

    def __rtruediv__(self, other) -> IV:
        return IV(other) / self

    def sqrt(self) -> IV:
        if self.lo < 0:
            raise ValueError("sqrt of negative interval")
        return IV(_sqrt_lo(self.lo), _sqrt_hi(self.hi))

    def ln(self) -> IV:
        if self.lo <= 0:
            raise ValueError("ln of non-positive interval")
        # Python's Decimal.ln() is accurate to < 1 ULP in the given context;
        # pad outward by 2 ULPs on each side for conservative numerical enclosures.
        lo = _CTX_LO.next_minus(_CTX_LO.next_minus(_CTX_LO.ln(self.lo)))
        hi = _CTX_HI.next_plus(_CTX_HI.next_plus(_CTX_HI.ln(self.hi)))
        return IV(lo, hi)

    def exp(self) -> IV:
        lo = _CTX_LO.next_minus(_CTX_LO.next_minus(_CTX_LO.exp(self.lo)))
        hi = _CTX_HI.next_plus(_CTX_HI.next_plus(_CTX_HI.exp(self.hi)))
        return IV(lo, hi)

    def __pow__(self, n: int) -> IV:
        if not isinstance(n, int) or n < 0:
            raise ValueError("Only nonnegative integer powers supported")
        if n == 0:
            return IV(1)
        if n == 1:
            return self
        if n == 2:
            if self.lo >= 0:
                return IV(_CTX_LO.multiply(self.lo, self.lo), _CTX_HI.multiply(self.hi, self.hi))
            if self.hi <= 0:
                a_lo = self.hi.copy_negate()
                a_hi = self.lo.copy_negate()
                return IV(_CTX_LO.multiply(a_lo, a_lo), _CTX_HI.multiply(a_hi, a_hi))
            m = max(self.lo.copy_negate(), self.hi)
            return IV(Decimal(0), _CTX_HI.multiply(m, m))
        # General small nonnegative integer power via binary exponentiation on IV
        res = IV(1)
        base = self
        exp_n = n
        while exp_n > 0:
            if exp_n & 1:
                res = res * base
            exp_n >>= 1
            if exp_n > 0:
                base = base ** 2
        return res

    def contains(self, x: float | Decimal) -> bool:
        d = _to_dec(x)
        return self.lo <= d <= self.hi

    def overlaps(self, other: IV) -> bool:
        return not (self.hi < other.lo or other.hi < self.lo)


# 58-digit certified pi enclosure
IV_PI = IV(
    Decimal("3.14159265358979323846264338327950288419716939937510582097"),
    Decimal("3.14159265358979323846264338327950288419716939937510582098"),
)


def iv_ellip_KE(m: IV) -> tuple[IV, IV]:
    """Outward-rounded complete elliptic integrals K(m), E(m) via Gauss AGM.

    For m in (0, 1):
      a_0 = 1, b_0 = sqrt(1 - m), c_0 = sqrt(m)
      a_{n+1} = (a_n + b_n)/2, b_{n+1} = sqrt(a_n b_n), c_{n+1} = (a_n - b_n)/2
      b_N <= AGM(1, sqrt(1-m)) <= a_N, so K(m) = pi / (2 * AGM) lies in
      [pi/(2*a_N), pi/(2*b_N)].
      For E(m) = K(m) * (1 - (1/2) * sum_{j=0}^{inf} 2^j c_j^2), after N steps
      with c_{N+1} = (a_N - b_N)/2 < b_N:
        c_{j+1} = c_j^2 / (4 a_{j+1}) <= c_j^2 / (4 b_N) <= c_j / 4  (j >= N+1)
      by induction, whence 2^{j+1} c_{j+1}^2 <= (1/8) * 2^j c_j^2, so the tail
      sum_{j >= N+1} 2^j c_j^2 is bounded above by (8/7) * 2^{N+1} c_{N+1}^2
      <= 2 * 2^{N+1} c_{N+1}^2 = 4 * 2^N * c_{N+1}^2.
      We explicitly assert the precondition 0 < c_{N+1}.hi < b_N.lo.
    """
    if m.lo <= 0 or m.hi >= 1:
        raise ValueError("Parameter m must lie strictly in (0, 1)")
    a = IV(1)
    b = (IV(1) - m).sqrt()
    s = m  # 2^0 * c_0^2 = m
    two_pow_int = 1
    for _ in range(25):
        c_next = (a - b) * IV("0.5")
        a_next = (a + b) * IV("0.5")
        b_next = (a * b).sqrt()
        two_pow_int *= 2
        s = s + IV(two_pow_int) * (c_next ** 2)
        a, b = a_next, b_next
        if float(_CTX_HI.subtract(a.hi, b.lo)) < 1e-46:
            break
    # Strict AGM enclosure: b_N <= AGM <= a_N
    agm_iv = IV(b.lo, a.hi)
    K = IV_PI / (IV(2) * agm_iv)
    # Justified AGM tail bound: explicitly verify c_{N+1} < b_N
    c_tail = (a - b) * IV("0.5")
    assert b.lo > 0 and c_tail.hi < b.lo, (
        f"AGM tail precondition failed: c_tail.hi={c_tail.hi} vs b.lo={b.lo}"
    )
    tail_hi = _CTX_HI.multiply(
        Decimal(4 * two_pow_int),
        _CTX_HI.multiply(c_tail.hi, c_tail.hi),
    )
    s_full = IV(s.lo, _CTX_HI.add(s.hi, tail_hi))
    E = K * (IV(1) - IV("0.5") * s_full)
    return K, E


def iv_salmon_at_m(m: IV) -> dict[str, IV]:
    """Evaluate s(k), F_S, F_S', F_S'', G_S, G_S', c_SW at parameter m = k^2."""
    k = m.sqrt()
    mp1 = IV(1) - m
    K, E = iv_ellip_KE(m)
    Kc, Ec = iv_ellip_KE(mp1)
    s = (K - E) / (k * K)
    F = (
        IV("0.5")
        + IV("0.5") * (K / IV_PI).ln()
        + IV("0.25") * k.ln()
        + K * ((IV(1) + m) * Kc - IV(2) * Ec) / (IV(2) * IV_PI)
    )
    dsdk = E * (E - mp1 * K) / (m * mp1 * (K ** 2))
    dFds = k * K * Kc / IV_PI
    d2Fds2 = (m * (K ** 2) * ((E - mp1 * K) * Kc + K * (Kc - Ec))) / (
        IV_PI * E * (E - mp1 * K)
    )
    G = F + IV("0.5") * (IV(1) - s).ln()
    dGds = -K * (Ec - k * Kc) / (IV_PI * (IV(1) - s))
    E2 = (-IV(2) * F).exp()
    c_star = (IV(1) - E2).sqrt()
    c_sw = ((IV(1) - s ** 2 - E2) / (IV(2) * (IV(1) - s) - E2)).sqrt()
    return {
        "k": k, "m": m, "mp1": mp1, "K": K, "E": E, "Kc": Kc, "Ec": Ec,
        "s": s, "F": F, "dsdk": dsdk, "dFds": dFds, "d2Fds2": d2Fds2,
        "G": G, "dGds": dGds, "c_star": c_star, "c_sw": c_sw,
    }


def iv_invert_s(s_str: str) -> IV:
    """Find and certify an enclosing interval for m = k^2 with s(sqrt(m)) = s_target.

    Uses 55-digit bisection in u = -ln(1 - m) and explicitly certifies the final
    endpoints via strict monotonicity of s(sqrt(m)) (Theorem 1(1)):
      s(m_lo).hi <= target <= s(m_hi).lo.
    """
    target = _to_dec(s_str)
    u_lo = Decimal("1e-12")
    u_hi = Decimal("160")
    for _ in range(180):
        u_mid = _CTX_LO.divide(_CTX_LO.add(u_lo, u_hi), Decimal(2))
        if u_mid <= u_lo or u_mid >= u_hi:
            break
        m_mid = IV(1) - (-IV(u_mid)).exp()
        K, E = iv_ellip_KE(m_mid)
        s_mid = (K - E) / (m_mid.sqrt() * K)
        if s_mid.hi <= target:
            u_lo = u_mid
        elif s_mid.lo >= target:
            u_hi = u_mid
        else:
            # Interval around u_mid already brackets target; tighten by bisection stop
            break
    # Explicitly verify endpoint monotonicity bracket at m_lo and m_hi
    m_lo_iv = IV(1) - (-IV(u_lo)).exp()
    m_hi_iv = IV(1) - (-IV(u_hi)).exp()
    K_lo, E_lo = iv_ellip_KE(m_lo_iv)
    s_lo = (K_lo - E_lo) / (m_lo_iv.sqrt() * K_lo)
    K_hi, E_hi = iv_ellip_KE(m_hi_iv)
    s_hi = (K_hi - E_hi) / (m_hi_iv.sqrt() * K_hi)
    assert s_lo.hi <= target <= s_hi.lo, (
        f"Inversion bracket verification failed for s={s_str}: "
        f"s_lo.hi={s_lo.hi}, target={target}, s_hi.lo={s_hi.lo}"
    )
    return IV(m_lo_iv.lo, m_hi_iv.hi)


# =============================================================================
# Exact rational Gegenbauer polynomials P_k^d(t) via 3-term recurrence
# =============================================================================

def exact_gegenbauer_P(d: int, k_max: int, t: Fraction) -> list[Fraction]:
    """Return [P_0^d(t), P_1^d(t), ..., P_{k_max}^d(t)] in exact Fraction arithmetic."""
    P = [Fraction(1), t]
    for k in range(2, k_max + 1):
        pk = ((2 * k + d - 4) * t * P[k - 1] - (k - 1) * P[k - 2]) / (k + d - 3)
        P.append(pk)
    return P


def exact_phi4(d: int, t: Fraction) -> Fraction:
    """Exact rational fourth-moment Laplace bound Phi_4^d(t) (for all k >= 4)."""
    t2 = t * t
    omt2 = Fraction(1) - t2
    return t2 * t2 + Fraction(2, d - 1) * t2 * omt2 + Fraction(3, (d - 1) * (d + 1)) * omt2 * omt2


def exact_phi6(d: int, t: Fraction) -> Fraction:
    """Exact rational sixth-moment Laplace bound Phi_6^d(t) (for all k >= 6)."""
    t2 = t * t
    omt2 = Fraction(1) - t2
    return (
        t2 * t2 * t2
        + Fraction(3, d - 1) * t2 * t2 * omt2
        + Fraction(9, (d - 1) * (d + 1)) * t2 * omt2 * omt2
        + Fraction(15, (d - 1) * (d + 1) * (d + 3)) * omt2 * omt2 * omt2
    )


# =============================================================================
# CHECK 1: Elliptic calculus, Lemma 2.1 decreasing involution, Lemma 2.2 Shannon
# (High-precision numerical cross-checks supporting the analytic proofs)
# =============================================================================

def check_theorem1_elliptic() -> dict:
    print("[Check 1] Elliptic cross-checks, Lemma 2.1 decreasing involution, Lemma 2.2 Shannon...")
    k_grid = ["0.01", "0.1", "0.3", "0.5", "0.7", "0.9", "0.99", "0.999"]
    max_fd_err = 0.0
    h = Decimal("1e-12")

    # Sanity-check IV negation and sqrt directed rounding directly (55-digit precision preserved)
    test_val = Decimal("1.234567890123456789012345678901234567890123456789012345")
    neg_iv = -IV(test_val)
    assert neg_iv.lo == test_val.copy_negate() and neg_iv.hi == test_val.copy_negate()
    sq_iv = IV(2).sqrt()
    assert _CTX_HI.multiply(sq_iv.lo, sq_iv.lo) <= Decimal(2) <= _CTX_LO.multiply(sq_iv.hi, sq_iv.hi)

    for k_str in k_grid:
        k = _to_dec(k_str)
        k2 = _CTX_LO.multiply(k, k)
        res = iv_salmon_at_m(IV(k2))
        assert res["dsdk"].lo > 0, f"ds/dk not positive at k={k_str}"
        assert res["dFds"].lo > 0, f"F_S' not positive at k={k_str}"
        assert res["d2Fds2"].lo > 0, f"F_S'' not positive at k={k_str}"
        assert res["dGds"].hi < 0, f"G_S' not negative at k={k_str}"
        # Strict Shannon comparison F_S(s) > -0.5 * ln(1 - s^2) (Lemma 2.2)
        r_csw = -IV("0.5") * (IV(1) - res["s"] ** 2).ln()
        assert res["F"].lo > r_csw.hi, f"Strict Shannon comparison failed at k={k_str}"
        # Cross-check F_S'(s) and G_S'(s) against high-precision Decimal central difference
        kp = _CTX_LO.add(k, h)
        km = _CTX_LO.subtract(k, h)
        rp = iv_salmon_at_m(IV(_CTX_LO.multiply(kp, kp)))
        rm = iv_salmon_at_m(IV(_CTX_LO.multiply(km, km)))
        ds_dec = _CTX_LO.divide(
            _CTX_LO.subtract(_CTX_LO.add(rp["s"].lo, rp["s"].hi), _CTX_LO.add(rm["s"].lo, rm["s"].hi)),
            Decimal(2),
        )
        dF_dec = _CTX_LO.divide(
            _CTX_LO.subtract(_CTX_LO.add(rp["F"].lo, rp["F"].hi), _CTX_LO.add(rm["F"].lo, rm["F"].hi)),
            Decimal(2),
        )
        dG_dec = _CTX_LO.divide(
            _CTX_LO.subtract(_CTX_LO.add(rp["G"].lo, rp["G"].hi), _CTX_LO.add(rm["G"].lo, rm["G"].hi)),
            Decimal(2),
        )
        fd_F = float(_CTX_LO.divide(dF_dec, ds_dec))
        fd_G = float(_CTX_LO.divide(dG_dec, ds_dec))
        max_fd_err = max(max_fd_err, abs(fd_F - res["dFds"].mid), abs(fd_G - res["dGds"].mid))
        assert abs(fd_F - res["dFds"].mid) < 1e-12
        assert abs(fd_G - res["dGds"].mid) < 1e-12

    # Verify Lemma 2.2 analytic threshold ingredients: s(1/2) > sqrt(3)/8 > 1/5 > pi/e - 1
    s_half_k = iv_salmon_at_m(IV("0.25"))["s"]
    s0_iv = IV_PI / IV(1).exp() - IV(1)
    assert s_half_k.lo > (IV(3).sqrt() / IV(8)).hi > Decimal("0.20") > s0_iv.hi

    # Cross-check with mpmath (65 dps) if available
    mp_checked = False
    if HAS_MPMATH:
        _mp.mp.dps = 65
        for k_str in ["0.1", "0.5", "0.9"]:
            k_mp = _mp.mpf(k_str)
            m_mp = k_mp ** 2
            K_m, E_m = _mp.ellipk(m_mp), _mp.ellipe(m_mp)
            Kc_m, Ec_m = _mp.ellipk(1 - m_mp), _mp.ellipe(1 - m_mp)
            F_mp = (
                _mp.mpf("0.5")
                + _mp.mpf("0.5") * _mp.log(K_m / _mp.pi)
                + _mp.mpf("0.25") * _mp.log(k_mp)
                + K_m * ((1 + m_mp) * Kc_m - 2 * Ec_m) / (2 * _mp.pi)
            )
            kd = _to_dec(k_str)
            res = iv_salmon_at_m(IV(_CTX_LO.multiply(kd, kd)))
            assert res["F"].contains(Decimal(_mp.nstr(F_mp, 60))), (
                f"Decimal IV failed to enclose mpmath F_S at k={k_str}"
            )
        mp_checked = True

    # Verify Lemma 2.1 decreasing involution tan(sigma) = cot(t) / sqrt(1 - x^2),
    # absolute Jacobian |dsigma/dt| = sqrt(1 - x^2) / f(t)^2, and integral identity!
    max_inv_err = 0.0
    max_lem21_err = 0.0
    for x_str in ["0.2", "0.5", "0.8", "0.95"]:
        x = _to_dec(x_str)
        xf = float(x)
        s1mx2 = math.sqrt(1.0 - xf * xf)
        # Check pointwise involution properties on interior points t in (0, pi/2)
        for t in [0.15, 0.4, 0.7853981633974483, 1.1, 1.42]:
            sigma = math.atan((1.0 / math.tan(t)) / s1mx2)
            sigma2 = math.atan((1.0 / math.tan(sigma)) / s1mx2)
            ft = math.sqrt(1.0 - xf * xf * math.sin(t) ** 2)
            fsig = math.sqrt(1.0 - xf * xf * math.sin(sigma) ** 2)
            # 4th-order central difference for dsigma/dt (must be negative and equal -sqrt(1-x^2)/f(t)^2)
            ht = 1e-4
            sig_p1 = math.atan((1.0 / math.tan(t + ht)) / s1mx2)
            sig_m1 = math.atan((1.0 / math.tan(t - ht)) / s1mx2)
            sig_p2 = math.atan((1.0 / math.tan(t + 2.0 * ht)) / s1mx2)
            sig_m2 = math.atan((1.0 / math.tan(t - 2.0 * ht)) / s1mx2)
            dsig_dt = (sig_m2 - 8.0 * sig_m1 + 8.0 * sig_p1 - sig_p2) / (12.0 * ht)
            assert dsig_dt < 0.0, "Lemma 2.1 involution must be strictly decreasing"
            exact_dsig = -s1mx2 / (ft * ft)
            max_inv_err = max(
                max_inv_err,
                abs(sigma2 - t),
                abs(fsig - s1mx2 / ft),
                abs(abs(dsig_dt) / fsig - 1.0 / ft),
                abs(dsig_dt - exact_dsig),
            )
        assert max_inv_err < 1e-11, f"Involution check error too large: {max_inv_err}"

        # Check integral identity via composite Simpson with N=2000 panels
        m = IV(_CTX_LO.multiply(x, x))
        K, E = iv_ellip_KE(m)
        lhs = (E - (IV(1) - m).sqrt() * K).mid
        N = 2000
        a0, b0 = 0.0, math.pi / 2.0
        dt = (b0 - a0) / N
        acc = 0.0
        for j in range(N + 1):
            t = a0 + j * dt
            w = 1.0 if (j == 0 or j == N) else (4.0 if j % 2 == 1 else 2.0)
            f2 = 1.0 - xf * xf * math.sin(t) ** 2
            acc += w * ((f2 - s1mx2) ** 2) / (f2 ** 1.5)
        rhs = 0.5 * acc * (dt / 3.0)
        err = abs(lhs - rhs)
        max_lem21_err = max(max_lem21_err, err)
        assert err < 1e-12, f"Lemma 2.1 mismatch at x={x_str}: {err}"

    print(
        f"  PASS: numerical elliptic cross-checks, Lemma 2.1 decreasing involution (err={max_inv_err:.2e}, "
        f"quad err={max_lem21_err:.2e}), Lemma 2.2 Shannon comparison, FD err={max_fd_err:.2e}, mpmath={mp_checked}"
    )
    return {
        "passed": True,
        "max_fd_err": max_fd_err,
        "max_inv_err": max_inv_err,
        "max_lem21_err": max_lem21_err,
        "mpmath_cross": mp_checked,
    }


# =============================================================================
# CHECK 2: Boundary asymptotics s -> 1- and s -> 0+ (numerical cross-checks)
# =============================================================================

def check_theorem1_asymptotics() -> dict:
    print("[Check 2] Boundary asymptotics cross-checks (s -> 1- instanton & s -> 0+ KL comparison)...")
    G_lim = IV("0.5") * (IV(1).exp() / IV_PI).ln()

    inst_ratios = {}
    for u in [10, 15, 20, 30]:
        mp1 = (-IV(u)).exp()
        m = IV(1) - mp1
        res = iv_salmon_at_m(m)
        diff = res["G"] - G_lim
        pred = IV(2) * (-IV(4) / (IV(1) - res["s"])).exp()
        ratio = diff / pred
        inst_ratios[u] = ratio.mid
        assert diff.lo > 0, f"G_S - G_lim not positive at u={u}"
    assert abs(inst_ratios[20] - 1.0) < 1e-6, f"Instanton ratio at u=20: {inst_ratios[20]}"
    assert abs(inst_ratios[30] - 1.0) < 1e-10, f"Instanton ratio at u=30: {inst_ratios[30]}"

    kl_diff_ratios = {}
    for s_str in ["0.001", "0.005", "0.01", "0.05"]:
        m_iv = iv_invert_s(s_str)
        res = iv_salmon_at_m(m_iv)
        s_iv = IV(s_str)
        a_kl = (IV(1) / (IV(1) - s_iv ** 2).sqrt() - IV(1)) * IV("0.5")
        kl1 = (a_kl + IV(1)) * (a_kl + IV(1)).ln() - a_kl * a_kl.ln()
        diff_ratio = (kl1 - res["F"]) / (s_iv ** 4)
        kl_diff_ratios[s_str] = diff_ratio.mid
        Ls = (IV(2) / s_iv).ln()
        F_asymp = IV("0.5") * (s_iv ** 2) * (Ls + IV("0.5")) + IV(3) / IV(8) * (s_iv ** 4) * (Ls - IV(1) / IV(12))
        rel_err = abs(res["F"].mid - F_asymp.mid) / res["F"].mid
        assert rel_err < 5e-3 * (float(s_str) / 0.05) ** 4 + 1e-12
    assert abs(kl_diff_ratios["0.001"] - 0.0625) < 1e-6, f"(KL-F_S)/s^4 at s=0.001: {kl_diff_ratios['0.001']}"
    assert abs(kl_diff_ratios["0.01"] - 0.0625) < 5e-5

    print(f"  PASS: instanton ratio(u=30)={inst_ratios[30]:.12f}, (KL-F_S)/s^4(s=1e-3)={kl_diff_ratios['0.001']:.8f} (exact 1/16=0.0625)")
    return {"passed": True, "instanton_ratio_u30": inst_ratios[30], "kl_diff_s1e3": kl_diff_ratios["0.001"]}


# =============================================================================
# CHECK 3: Theorem 2 — Restricted Barg-Musin thresholds, w=-1 antipodal check,
# and independent-slice diagonal threshold Psi_s(u) > F_S(s)
# =============================================================================

def check_theorem2_barrier() -> dict:
    print("[Check 3] Theorem 2: Restricted Barg-Musin thresholds & independent-slice barrier...")
    table = {}
    for s_str in ["0.05", "0.10", "0.25", "0.50", "0.75", "0.90", "0.95"]:
        m_iv = iv_invert_s(s_str)
        res = iv_salmon_at_m(m_iv)
        s_iv = IV(s_str)
        assert res["c_sw"].lo > 0
        assert res["c_sw"].hi < s_iv.sqrt().lo
        neg_half_ln = -IV("0.5") * (IV(1) - s_iv).ln()
        assert res["F"].hi < neg_half_ln.lo
        table[s_str] = {"F_S": res["F"].mid, "c_SW": res["c_sw"].mid}

    assert abs(table["0.50"]["F_S"] - 0.27490279919) < 1e-9
    assert table["0.50"]["c_SW"] < 0.6395 < math.sqrt(0.5)

    # Verify w(u) = -1 at u = -sqrt((1+s)/2) permits two antipodal projected points (inner product = s)
    for s_f in [0.25, 0.50, 0.75]:
        u_anti = -math.sqrt(0.5 * (1.0 + s_f))
        w_anti = (s_f - u_anti * u_anti) / (1.0 - u_anti * u_anti)
        assert abs(w_anti - (-1.0)) < 1e-15
        # Two antipodal projected points y_+, y_- = (-u_anti)e +/- sqrt(1-u_anti^2) e_2 have <y_+, y_-> = 2 u_anti^2 - 1 = s_f
        assert abs((2.0 * u_anti * u_anti - 1.0) - s_f) < 1e-15

    # Verify diagonal slice barrier Psi_s(u) = F_S^+(w(u)) - 0.5*ln(1-u^2) > F_S(s) for all nonzero u in (-1, s]
    for s_str in ["0.25", "0.50", "0.75"]:
        s_f = float(s_str)
        F_s = table[s_str]["F_S"]
        for u in [-0.999, -0.95, -0.7, -0.5, -0.3, -0.1, 0.1, 0.2, s_f]:
            if u > s_f:
                continue
            w = (s_f - u * u) / (1.0 - u * u)
            if w <= 0:
                F_w = 0.0
            else:
                F_w = iv_salmon_at_m(iv_invert_s(f"{w:.12f}"))["F"].mid
            psi = F_w - 0.5 * math.log(1.0 - u * u)
            assert psi > F_s + 1e-9, f"Slice barrier failed at s={s_str}, u={u}: psi={psi} vs F_S={F_s}"

    print(f"  PASS: c_SW(1/2)={table['0.50']['c_SW']:.8f} < sqrt(1/2)={math.sqrt(0.5):.8f}; w=-1 antipodal check & Psi_s(u) > F_S(s) verified.")
    return {"passed": True, "F_S_half": table["0.50"]["F_S"], "c_SW_half": table["0.50"]["c_SW"]}


# =============================================================================
# CHECK 4: Theorem 3 — Exact rational infinite-degree Levenshtein LP proofs
# =============================================================================

def check_theorem3_exact_lp() -> dict:
    print("[Check 4] Theorem 3: Exact rational fourth-moment sufficient criterion & d=24 vs d=25...")

    # 4a. Verify exact algebraic identities (classical degree-3 Levenshtein data + Lemma 4.1)
    test_pairs = [
        (8, Fraction(1, 16)), (16, Fraction(1, 16)), (24, Fraction(1, 24)),
        (25, Fraction(1, 25)), (32, Fraction(1, 32)), (64, Fraction(1, 64)), (128, Fraction(1, 16)),
    ]
    for d, s in test_pairs:
        b = (Fraction(1) + s) / (d * s + Fraction(1))
        a3 = Fraction(d - 1, d + 2)
        a2 = Fraction(d - 1, d) * (2 * b - s)
        a1 = Fraction(3, d + 2) + b * b - 2 * b * s
        a0 = (2 * b - s) / d - s * b * b
        x = d * s * s
        lhs_a1 = (d + 2) * (d * s + 1) ** 2 * a1
        rhs_a1 = d * (1 + x) + (5 - 5 * x - 2 * x / d) + d * s * (6 - 2 * x - 4 * x / d)
        assert lhs_a1 == rhs_a1, f"a1 identity mismatch at d={d}, s={s}"
        assert a3 > 0 and a2 > 0 and a1 > 0 and a0 > 0
        f1 = (1 - s) * (1 + b) ** 2
        dual_val = f1 / a0
        closed_val = d * (1 - s) * (2 + (d + 1) * s) / (1 - d * s * s)
        assert dual_val == closed_val

        denom = (1 + 2 * s + d * s * s) * (1 - d * s * s)
        xb = (1 - s) * (d * s + 1) ** 3 / denom
        xs = (d - 1) * (2 + (d + 1) * s) / denom
        assert xb > 0 and xs > 0
        assert 1 + xb + xs == closed_val

        Pb = exact_gegenbauer_P(d, 15, -b)
        Ps = exact_gegenbauer_P(d, 15, s)
        for k in (1, 2, 3):
            assert 1 + xb * Pb[k] + xs * Ps[k] == 0, f"Primal k={k} nonzero at d={d}, s={s}"

        phi4_b = exact_phi4(d, -b)
        phi4_s = exact_phi4(d, s)
        for k in range(4, 16):
            assert abs(Pb[k]) <= phi4_b, f"Lemma 4.1 violated at d={d}, k={k}, t=-b"
            assert abs(Ps[k]) <= phi4_s, f"Lemma 4.1 violated at d={d}, k={k}, t=s"

    # 4b. Verify EXACT integer polynomial identity proving 1 - L(25 + m, 1/(25 + m)) > 0 for ALL d >= 25
    # (showing d = 25 is the exact sufficient cutoff of the fourth-moment test L(d, 1/d) <= 1).
    expected_coeffs = [1, 128, 6559, 168440, 2177416, 11577056, 4166400]
    assert all(c > 0 for c in expected_coeffs)
    for m in range(8):
        d = 25 + m
        s = Fraction(1, d)
        b = Fraction(d + 1, 2 * d)
        xb = Fraction(8 * d, d + 3)
        xs = Fraction(d * (3 * d + 1), d + 3)
        lap = xb * exact_phi4(d, -b) + xs * exact_phi4(d, s)
        poly_val = sum(c * (m ** (6 - i)) for i, c in enumerate(expected_coeffs))
        expected_diff = Fraction(poly_val, 2 * (d ** 3) * (d - 1) * (d + 1) * (d + 3))
        assert Fraction(1) - lap == expected_diff, f"Polynomial identity failed at m={m}"
        assert lap < 1

    # 4c. Explicitly verify that at d = 24, s = 1/24, LP equality D_S(24, 1/24) = 73 ALREADY holds
    # via exact k=4,5 positivity + sixth-moment Laplace bound Phi_6^{24}, even though L(24, 1/24) > 1.
    d24 = 24
    s24 = Fraction(1, d24)
    b24 = Fraction(d24 + 1, 2 * d24)
    xb24 = Fraction(8 * d24, d24 + 3)
    xs24 = Fraction(d24 * (3 * d24 + 1), d24 + 3)
    Pb24 = exact_gegenbauer_P(d24, 6, -b24)
    Ps24 = exact_gegenbauer_P(d24, 6, s24)
    assert 1 + xb24 * Pb24[4] + xs24 * Ps24[4] > 0
    assert 1 + xb24 * Pb24[5] + xs24 * Ps24[5] > 0
    lap6_24 = xb24 * exact_phi6(d24, -b24) + xs24 * exact_phi6(d24, s24)
    assert lap6_24 == Fraction(8197469, 29859840) and lap6_24 < 1

    # 4d. Optional independent SciPy LP numerical check at d = 16, 24, 32, 64 (s = 1/d)
    scipy_checked = False
    if HAS_SCIPY:
        for d in [16, 24, 32, 64]:
            s_f = 1.0 / d
            deg = 16
            lam = d / 2.0 - 1.0
            u = _np.unique(_np.concatenate([
                _np.linspace(-1.0, s_f, 500),
                0.5 * (-1 + s_f) + 0.5 * (s_f + 1) * _np.cos(_np.linspace(0, _np.pi, 300)),
            ]))
            P = _np.zeros((len(u), deg))
            for k in range(1, deg + 1):
                P[:, k - 1] = _eval_gegenbauer(k, lam, u) / _eval_gegenbauer(k, lam, 1.0)
            res = _linprog(_np.ones(deg), A_ub=P, b_ub=-_np.ones(len(u)), bounds=(0, None), method="highs")
            assert res.success
            lp_val = 1.0 + res.fun
            assert abs(lp_val - (3 * d + 1)) < 1e-3, f"SciPy LP mismatch at d={d}: {lp_val} vs {3*d+1}"
        scipy_checked = True

    print(
        f"  PASS: fourth-moment test L(d,1/d) < 1 proved for ALL d >= 25 (all 7 coeffs > 0); "
        f"LP equality at d=24 certified via L_6(24,1/24)={float(lap6_24):.5f}<1 (scipy_cross={scipy_checked})."
    )
    return {"passed": True, "fourth_moment_cutoff_d0": 25, "d24_lap6": float(lap6_24), "scipy_cross": scipy_checked}


# =============================================================================
# CHECK 5: Theorem 4 — Local 3-point Musin-Gram bound & separation (2/3 < alpha < 1)
# =============================================================================

def check_theorem4_separation() -> dict:
    print("[Check 5] Theorem 4: Local 3-point Musin-Gram bound and polynomial separation (2/3 < alpha < 1)...")

    p_coeffs = [
        Fraction(4, 1),
        Fraction(1938, 25),
        Fraction(390269, 625),
        Fraction(16728841, 6250),
        Fraction(2012943847, 312500),
        Fraction(645001384747, 78125000),
        Fraction(17227975471183, 3906250000),
        Fraction(2392935479823, 195312500000),
    ]
    assert all(c > 0 for c in p_coeffs)
    t0 = Fraction(167, 50)
    assert 2 * (t0 ** 3) < Fraction(75, 1)

    for u_int in range(9):
        u = Fraction(u_int, 1)
        t = t0 + u
        d = 2 * (t ** 3)
        s = Fraction(1, 1) / d
        b = Fraction(1, 1) / t
        B4 = d * (1 - s) / (1 - d * s * b) * (2 + s + (1 - b + s) * s / (b * b - s))
        diff = (3 * d + 1) - B4
        poly_val = sum(c * (u ** (7 - i)) for i, c in enumerate(p_coeffs))
        expected = poly_val / (t * t * (t - 1) * (2 * t - 1))
        assert diff == expected, f"Thm 4 polynomial identity failed at u={u_int}"
        assert diff > 0

    for d, k in [(20, 1), (50, 1), (75, 1), (100, 1), (1000, 1), (1000, 3), (1000, 5)]:
        s = k / d
        b = (2.0 / d) ** (1.0 / 3.0)
        B4 = d * (1 - s) / (1 - d * s * b) * (2 + s + (1 - b + s) * s / (b * b - s))
        assert B4 >= 2 * d + 2 * k, f"B4 violated construction at d={d}, k={k}"
        if k == 1 and d >= 75:
            assert B4 < 3 * d + 1, f"B4 failed to beat 3d+1 at d={d}"

    sep_ratios = {}
    for alpha in [0.75, 0.80]:
        ratios = []
        for d in [10000, 100000, 1000000]:
            s = d ** (-alpha)
            b = (2.0 / d) ** (1.0 / 3.0)
            B4 = d * (1 - s) / (1 - d * s * b) * (2 + s + (1 - b + s) * s / (b * b - s))
            D_lp = d * (1 - s) * (2 + (d + 1) * s) / (1 - d * s * s)
            ratios.append(D_lp / B4)
        assert ratios[2] > ratios[1] > ratios[0] > 1.0
        sep_ratios[str(alpha)] = ratios[-1]

    print(f"  PASS: B_4(d,1/d) < 3d+1 proved for ALL d >= 75; D_LP/B_4(d=1e6, alpha=0.75)={sep_ratios['0.75']:.2f}x (unbounded for 2/3<alpha<1).")
    return {"passed": True, "strict_sep_B4_d1": 75, "sep_ratio_1e6_a075": sep_ratios["0.75"]}


# =============================================================================
# CHECK 6: Negative / Falsification Controls
# =============================================================================

def check_negative_controls() -> dict:
    print("[Check 6] Negative / falsification controls (load-bearing sharpness checks)...")

    # Control N1: At d=8, s=1/4 (=2/d), L(8, 1/4) > 1 AND the 2-atom primal measure FAILS at k=4!
    d, s = 8, Fraction(1, 4)
    b = (1 + s) / (d * s + 1)
    denom = (1 + 2 * s + d * s * s) * (1 - d * s * s)
    xb = (1 - s) * (d * s + 1) ** 3 / denom
    xs = (d - 1) * (2 + (d + 1) * s) / denom
    lap_8 = xb * exact_phi4(d, -b) + xs * exact_phi4(d, s)
    Pb = exact_gegenbauer_P(d, 4, -b)
    Ps = exact_gegenbauer_P(d, 4, s)
    k4_res = 1 + xb * Pb[4] + xs * Ps[4]
    assert lap_8 > 1 and k4_res < 0

    # Control N2: At d=24, s=1/24, L(24, 1/24) > 1 (confirming d=25 is exact cutoff of the
    # fourth-moment test, while LP equality D_S(24, 1/24) = 73 already holds via Check 4c!)
    d24 = 24
    b24 = Fraction(d24 + 1, 2 * d24)
    lap_24 = Fraction(8 * d24, d24 + 3) * exact_phi4(d24, -b24) + Fraction(d24 * (3 * d24 + 1), d24 + 3) * exact_phi4(d24, Fraction(1, d24))
    assert lap_24 > 1

    # Control N3: At d=74, s=1/74, B_4(74, 1/74) > 3*74 + 1 = 223 (confirming d=75 is exact cutoff of B_4)
    d74 = 74
    s74 = 1.0 / d74
    b74 = (2.0 / d74) ** (1.0 / 3.0)
    B4_74 = d74 * (1 - s74) / (1 - d74 * s74 * b74) * (2 + s74 + (1 - b74 + s74) * s74 / (b74 * b74 - s74))
    assert B4_74 > 3 * d74 + 1

    # Control N4: Below Barg-Musin critical cosine c = 0.60 < c_SW(1/2), R_crit(1/2, 0.60) < F_S(1/2),
    # AND exact verification of Musin's 4D kissing-number polynomial f_4 (arXiv:math/0309430v3, Secs. 2 & 6-F):
    # f_4(-0.7) > 0, unique negative root -t_0 with t_0 ~ 0.60794 (cap radius ~ 52.5588 deg),
    # strictly outside cos(phi) > c_SW(1/2) ~ 0.63945 (whereas the Rankin boundary 45 deg is inside).
    def musin_f4_exact(t: Fraction) -> Fraction:
        return (
            Fraction(1344, 25) * (t ** 9)
            - Fraction(2688, 25) * (t ** 7)
            + Fraction(1764, 25) * (t ** 5)
            + Fraction(2048, 125) * (t ** 4)
            - Fraction(1229, 125) * (t ** 3)
            - Fraction(516, 125) * (t ** 2)
            - Fraction(217, 500) * t
            - Fraction(2, 125)
        )

    assert musin_f4_exact(Fraction(1, 2)) == 0
    assert musin_f4_exact(Fraction(1, 1)) == Fraction(9387, 500)  # 18.774
    assert musin_f4_exact(Fraction(-1, 1)) == Fraction(2853, 500)  # 5.706
    f4_m07 = musin_f4_exact(Fraction(-7, 10))
    assert f4_m07 > 0, f"Expected Musin f_4(-0.7) > 0, got {float(f4_m07)}"
    # Exact rational bisection for negative root -t_0 in [-0.61, -0.60]
    lo_t = Fraction(60, 100)
    hi_t = Fraction(61, 100)
    assert musin_f4_exact(-lo_t) < 0 and musin_f4_exact(-hi_t) > 0
    for _ in range(60):
        mid_t = (lo_t + hi_t) / 2
        if musin_f4_exact(-mid_t) < 0:
            lo_t = mid_t
        else:
            hi_t = mid_t
    t0_musin = float((lo_t + hi_t) / 2)
    phi0_musin_deg = math.degrees(math.acos(t0_musin))
    assert abs(t0_musin - 0.60794) < 5e-5, f"Unexpected Musin t_0={t0_musin}"
    assert abs(phi0_musin_deg - 52.5588) < 5e-3, f"Unexpected Musin angle={phi0_musin_deg}"

    s_half = 0.5
    res_half = iv_salmon_at_m(iv_invert_s("0.50"))
    F_half = res_half["F"].mid
    c_sw_half = res_half["c_sw"].mid
    assert t0_musin < c_sw_half < math.sqrt(0.5)
    Q_musin = (1.0 - s_half) * (1.0 + s_half - 2.0 * t0_musin * t0_musin) / (1.0 - t0_musin * t0_musin)
    R_crit_musin = -0.5 * math.log(Q_musin)
    assert R_crit_musin < F_half
    c_below = 0.60
    Q_below = (1.0 - s_half) * (1.0 + s_half - 2.0 * c_below * c_below) / (1.0 - c_below * c_below)
    R_crit_below = -0.5 * math.log(Q_below)
    assert R_crit_below < F_half

    print(
        f"  PASS: All 4 falsification controls triggered as expected "
        f"(N1: k4={float(k4_res):.4f}<0; N2: L(24)={float(lap_24):.5f}>1 [4th-moment cutoff]; "
        f"N3: B4(74)={B4_74:.3f}>223; N4: Musin f4(-0.7)={float(f4_m07):.5f}>0, "
        f"t0={t0_musin:.5f} [phi0={phi0_musin_deg:.4f} deg] < c_SW(1/2)={c_sw_half:.5f} < cos(45 deg), "
        f"R_crit(t0)={R_crit_musin:.5f} < F_S(1/2))."
    )
    return {
        "passed": True,
        "controls_passed": 4,
        "musin_f4_at_m07": float(f4_m07),
        "musin_t0": t0_musin,
        "musin_phi0_deg": phi0_musin_deg,
    }


def main() -> int:
    t0 = time.time()
    print("=== Physics Commons PC-12585 Independent Verifier ===")
    print(f"Python {sys.version.split()[0]} | mpmath={HAS_MPMATH} | scipy={HAS_SCIPY}")

    r1 = check_theorem1_elliptic()
    r2 = check_theorem1_asymptotics()
    r3 = check_theorem2_barrier()
    r4 = check_theorem3_exact_lp()
    r5 = check_theorem4_separation()
    r6 = check_negative_controls()

    elapsed = time.time() - t0
    all_ok = all(r["passed"] for r in (r1, r2, r3, r4, r5, r6))
    verdict = {
        "problem": "PC-12585",
        "status": "PASS" if all_ok else "FAIL",
        "elapsed_sec": round(elapsed, 3),
        "checks": {
            "theorem1_elliptic_crosschecks": r1["passed"],
            "theorem1_asymptotics_crosschecks": r2["passed"],
            "theorem2_restricted_barrier": r3["passed"],
            "theorem3_fourth_moment_lp": r4["passed"],
            "theorem4_local_gram_separation": r5["passed"],
            "negative_controls": r6["passed"],
        },
        "key_values": {
            "F_S_half": round(r3["F_S_half"], 11),
            "c_SW_half": round(r3["c_SW_half"], 10),
            "instanton_ratio_u30": round(r2["instanton_ratio_u30"], 12),
            "kl_minus_FS_over_s4_at_1e-3": round(r2["kl_diff_s1e3"], 8),
            "fourth_moment_cutoff_d0": r4["fourth_moment_cutoff_d0"],
            "d24_sixth_moment_L6": round(r4["d24_lap6"], 6),
            "strict_sep_B4_cutoff_d1": r5["strict_sep_B4_d1"],
            "sep_ratio_d1e6_alpha075": round(r5["sep_ratio_1e6_a075"], 3),
            "musin_f4_at_m07": round(r6["musin_f4_at_m07"], 6),
            "musin_t0": round(r6["musin_t0"], 6),
            "musin_phi0_deg": round(r6["musin_phi0_deg"], 4),
        },
    }
    print(f"\nAll checks passed in {elapsed:.3f}s.")
    print("VERDICT_JSON: " + json.dumps(verdict, sort_keys=True))
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
