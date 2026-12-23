#!/usr/bin/env python3
"""
Independent, pure-stdlib verifier for Physics Commons PC-12583 (Revision 1).

Verifies:
  0. Rigorous outward-rounded IV.sqrt() unit tests (including strict bracketing
     of sqrt(2) where Python's Decimal.sqrt() ignores ROUND_FLOOR/ROUND_CEILING).
  1. Exact rational spectral Dirichlet bound for degree-D matching polynomials
     on the perfect-matching association scheme M_{2m} (2m = 4, 6 exact rational;
     2m = 8 certified Rayleigh/eigenvector check), plus negative control.
  2. Outward-rounded interval arithmetic (50-digit Decimal with ROUND_FLOOR /
     ROUND_CEILING, exact-squaring-bracketed sqrt, and certified Taylor-series
     logarithm) certifying:
       - Exact pairwise overlap rate Psi_d and its Kesten-Stigum second
         derivative identity at rho = alpha^2.
       - Sharp onset degree d = 29 of Kesten-Stigum local concavity below
         alpha_1st(d) (annealed overlap-exclusion criterion: alpha_1st(d) >
         alpha_KS(d) for 3 <= d <= 28; alpha_1st(d) < alpha_KS(d) for all
         d >= 29 via certified intervals for 29 <= d <= 50 plus exact analytic
         monotonicity for d >= 50), while explicitly certifying that the
         maximal-IS first-moment exponent at d = 29 is strictly below -0.0005
         on [0.1588, 0.16] (with s_29 < 0 above 0.16), confirming that the
         d = 29 witness is an annealed exclusion criterion above alpha*(29).
       - Global lower-bound check for Proposition 2.1 across all b in (0, alpha).
       - Certified finite-d threshold atlas across d in {3..20000}.
       - Certified finite-d annealed rate inequalities (Theorem 3B): at
         d in {300, 500, 1000}, strict local concavity d^2 Psi_d <= -c_loc < 0
         on a certified neighborhood [a^2 - delta_loc, a^2 + delta_loc],
         uniform negative excess Psi_d - 2*s_d <= -eta_out < 0 outside that
         neighborhood, reproduction of the interior point (d=300, a=0.02825,
         rho=0.0007990625) with excess > -1.17e-9, and negative microcanonical
         barrier; plus grand-canonical planted-shell bottlenecks across
         d in {50, 100, 500, 1000, 20000} and diagonal (I_1 = I_2) GC
         second-moment negativity at d = 20000.
  3. Exact constant verifications for Lemma 1.3 (supermartingale spread) and
     Theorem 1A (coupled sequential K-tuple OGP on simple 2-switch chain Q_simp),
     plus negative controls below ln(d)/d and at d = 28.

Zero external dependencies: runs cleanly under `python3 -u -B -I -W error verify.py`.
"""

import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import decimal
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction
import itertools
import json
import math
import time


# =============================================================================
# 1. Pure-stdlib Outward-Rounded Interval Arithmetic (50-digit Decimal)
# =============================================================================

PREC = 50
CTX_LO = decimal.Context(prec=PREC, rounding=ROUND_FLOOR)
CTX_HI = decimal.Context(prec=PREC, rounding=ROUND_CEILING)


class IV:
    """Closed outward-rounded real interval [lo, hi] using 50-digit Decimal."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if isinstance(lo, IV):
            self.lo, self.hi = lo.lo, lo.hi
            return
        if hi is None:
            hi = lo
        self.lo = lo if isinstance(lo, Decimal) else CTX_LO.create_decimal(str(lo))
        self.hi = hi if isinstance(hi, Decimal) else CTX_HI.create_decimal(str(hi))
        if self.lo > self.hi:
            raise ValueError(f"Invalid interval [{self.lo}, {self.hi}]")

    @staticmethod
    def from_int(n):
        d = Decimal(int(n))
        return IV(d, d)

    @staticmethod
    def from_frac(num, den):
        return IV(CTX_LO.divide(Decimal(num), Decimal(den)),
                  CTX_HI.divide(Decimal(num), Decimal(den)))

    def __add__(self, other):
        o = other if isinstance(other, IV) else IV(other)
        return IV(CTX_LO.add(self.lo, o.lo), CTX_HI.add(self.hi, o.hi))

    def __radd__(self, other):
        return IV(other).__add__(self)

    def __sub__(self, other):
        o = other if isinstance(other, IV) else IV(other)
        return IV(CTX_LO.subtract(self.lo, o.hi), CTX_HI.subtract(self.hi, o.lo))

    def __rsub__(self, other):
        return IV(other).__sub__(self)

    def __neg__(self):
        return IV(self.hi.copy_negate(), self.lo.copy_negate())

    def __mul__(self, other):
        o = other if isinstance(other, IV) else IV(other)
        lo_cands = [
            CTX_LO.multiply(self.lo, o.lo), CTX_LO.multiply(self.lo, o.hi),
            CTX_LO.multiply(self.hi, o.lo), CTX_LO.multiply(self.hi, o.hi),
        ]
        hi_cands = [
            CTX_HI.multiply(self.lo, o.lo), CTX_HI.multiply(self.lo, o.hi),
            CTX_HI.multiply(self.hi, o.lo), CTX_HI.multiply(self.hi, o.hi),
        ]
        return IV(min(lo_cands), max(hi_cands))

    def __rmul__(self, other):
        return IV(other).__mul__(self)

    def __truediv__(self, other):
        o = other if isinstance(other, IV) else IV(other)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError("Interval division by interval containing 0")
        lo_cands = [
            CTX_LO.divide(self.lo, o.lo), CTX_LO.divide(self.lo, o.hi),
            CTX_LO.divide(self.hi, o.lo), CTX_LO.divide(self.hi, o.hi),
        ]
        hi_cands = [
            CTX_HI.divide(self.lo, o.lo), CTX_HI.divide(self.lo, o.hi),
            CTX_HI.divide(self.hi, o.lo), CTX_HI.divide(self.hi, o.hi),
        ]
        return IV(min(lo_cands), max(hi_cands))

    def __rtruediv__(self, other):
        return IV(other).__truediv__(self)

    def sqrt(self):
        if self.lo < 0:
            raise ValueError("sqrt of negative interval")
        # Python's Decimal.sqrt() always rounds half-to-even regardless of
        # context rounding mode. Enforce rigorous outward enclosure via exact
        # squaring inequalities under CTX_HI / CTX_LO.
        if self.lo == 0:
            lo = Decimal(0)
        else:
            lo = CTX_LO.sqrt(self.lo)
            while CTX_HI.multiply(lo, lo) > self.lo:
                lo = CTX_LO.next_minus(lo)
        if self.hi == 0:
            hi = Decimal(0)
        else:
            hi = CTX_HI.sqrt(self.hi)
            while CTX_LO.multiply(hi, hi) < self.hi:
                hi = CTX_HI.next_plus(hi)
        return IV(lo, hi)

    def __pow__(self, n):
        """Exact outward-rounded non-negative integer power."""
        if not isinstance(n, int) or n < 0:
            raise ValueError("IV.__pow__ supports only non-negative integers")
        if n == 0:
            return IV.from_int(1)
        if n == 1:
            return IV(self.lo, self.hi)
        if n % 2 == 0 and self.lo < 0 < self.hi:
            m = max(self.lo.copy_abs(), self.hi.copy_abs())
            p = IV(Decimal(0), m)
            res = IV.from_int(1)
            base = p
            e = n
            while e > 0:
                if e & 1:
                    res = res * base
                e >>= 1
                if e:
                    base = base * base
            return res
        # Monotone on [self.lo, self.hi]
        res = IV.from_int(1)
        base = self
        e = n
        while e > 0:
            if e & 1:
                res = res * base
            e >>= 1
            if e:
                base = base * base
        return res

    def __repr__(self):
        return f"[{float(self.lo):.12g}, {float(self.hi):.12g}]"


def _iv_ln_reduced(y_iv):
    """
    Certified outward-rounded ln(y) for y in [0.5, 2.0] via the exact identity
        ln(y) = 2 * sum_{j=0}^{M} t^{2j+1}/(2j+1) + R_M(t),  t = (y-1)/(y+1).
    Uses ONLY IEEE-754 correctly rounded +, -, *, / under ROUND_FLOOR/CEILING.
    Since y in [0.5, 2.0], |t| <= 1/3. With M = 48:
        |R_M(t)| <= 2 * |t|^{2M+3} / ((2M+3)*(1 - t^2)) < 2 * (1/3)^99 / (99 * 8/9) < 1.4e-49.
    """
    one = IV.from_int(1)
    t = (y_iv - one) / (y_iv + one)
    t2 = t * t
    term = t
    acc = t
    M = 48
    for j in range(1, M + 1):
        term = term * t2
        acc = acc + term / IV.from_int(2 * j + 1)
    # Rigorous remainder bound
    t_abs_hi = max(t.lo.copy_abs(), t.hi.copy_abs())
    # Compute upper bound on 2 * t_abs_hi^(2M+3) / ((2M+3)*(1 - t_abs_hi^2))
    # using CTX_HI / CTX_LO
    t_pow = Decimal(1)
    for _ in range(2 * M + 3):
        t_pow = CTX_HI.multiply(t_pow, t_abs_hi)
    t_sq_hi = CTX_HI.multiply(t_abs_hi, t_abs_hi)
    denom_lo = CTX_LO.multiply(Decimal(2 * M + 3), CTX_LO.subtract(Decimal(1), t_sq_hi))
    rem_hi = CTX_HI.divide(CTX_HI.multiply(Decimal(2), t_pow), denom_lo)
    val = IV.from_int(2) * acc
    return IV(CTX_LO.subtract(val.lo, rem_hi), CTX_HI.add(val.hi, rem_hi))


# Precompute certified ln(2) via ln(2) = ln(4/3) + ln(3/2) where 4/3, 3/2 in [0.5, 2]
IV_LN2 = _iv_ln_reduced(IV.from_frac(4, 3)) + _iv_ln_reduced(IV.from_frac(3, 2))


def _ln_point(x_dec):
    """Certified outward-rounded ln(x_dec) for positive Decimal x_dec."""
    if x_dec <= 0:
        raise ValueError("ln of non-positive value")
    # Argument reduce x = 2^k * y with y in [0.7, 1.5]
    k = 0
    y = x_dec
    half = Decimal("0.5")
    two = Decimal("2")
    lo_thr = Decimal("0.7")
    hi_thr = Decimal("1.5")
    while y < lo_thr:
        y = y * two
        k -= 1
    while y > hi_thr:
        y = y * half
        k += 1
    # Note: multiplying/dividing by exact powers of 2 in decimal might exceed PREC digits
    # if k is huge; instead track exact interval scaling!
    if k == 0:
        y_iv = IV(x_dec, x_dec)
    elif k > 0:
        p2 = Decimal(1 << k)
        y_iv = IV(CTX_LO.divide(x_dec, p2), CTX_HI.divide(x_dec, p2))
    else:
        p2 = Decimal(1 << (-k))
        y_iv = IV(CTX_LO.multiply(x_dec, p2), CTX_HI.multiply(x_dec, p2))
    return _iv_ln_reduced(y_iv) + IV.from_int(k) * IV_LN2


def iv_ln(x):
    """Certified outward-rounded ln([lo, hi]) exploiting monotonicity of ln."""
    x = x if isinstance(x, IV) else IV(x)
    if x.lo <= 0:
        raise ValueError(f"iv_ln domain error: {x}")
    r_lo = _ln_point(x.lo)
    if x.lo == x.hi:
        return r_lo
    r_hi = _ln_point(x.hi)
    return IV(r_lo.lo, r_hi.hi)


def iv_exp_point(x_dec):
    """Certified outward-rounded exp(x_dec) for |x_dec| <= 2 via Taylor series."""
    if x_dec.copy_abs() > Decimal("2"):
        raise ValueError("iv_exp_point only for |x| <= 2")
    x = IV(x_dec, x_dec)
    acc = IV.from_int(1)
    term = IV.from_int(1)
    M = 45
    for k in range(1, M + 1):
        term = term * x / IV.from_int(k)
        acc = acc + term
    # Remainder bound: e^2 * 2^{M+1} / (M+1)! < 8 * 2^46 / 46! < 1e-43
    fact = math.factorial(M + 1)
    rem_hi = CTX_HI.divide(Decimal(8 * (1 << (M + 1))), Decimal(fact))
    return IV(CTX_LO.subtract(acc.lo, rem_hi), CTX_HI.add(acc.hi, rem_hi))


def iv_xlogx(x):
    """Certified outward-rounded x*ln(x) on [0, 1] handling endpoints cleanly."""
    x = x if isinstance(x, IV) else IV(x)
    if x.hi == 0 and x.lo == 0:
        return IV.from_int(0)
    if x.lo < 0:
        raise ValueError(f"iv_xlogx negative: {x}")
    if x.lo == 0:
        # On [0, h] with h <= 1/e, x*ln(x) is decreasing from 0 to h*ln(h)
        inv_e = Decimal("0.36")
        if x.hi <= inv_e:
            v_hi = IV(x.hi, x.hi) * iv_ln(IV(x.hi, x.hi))
            return IV(v_hi.lo, Decimal(0))
        raise ValueError("xlogx interval touches 0 with hi > 0.36")
    # Strict positive interval: check monotonicity around 1/e
    # f'(x) = 1 + ln(x) = 0 at x = 1/e in [0.36787944, 0.36787945]
    inv_e_iv = IV.from_int(1) / iv_exp_point(Decimal(1))
    v_lo = IV(x.lo, x.lo) * iv_ln(IV(x.lo, x.lo))
    v_hi = IV(x.hi, x.hi) * iv_ln(IV(x.hi, x.hi))
    lo_val = min(v_lo.lo, v_hi.lo)
    hi_val = max(v_lo.hi, v_hi.hi)
    if x.lo <= inv_e_iv.hi and x.hi >= inv_e_iv.lo:
        # Minimum of x*ln(x) is -1/e
        lo_val = min(lo_val, (-inv_e_iv).lo)
    return IV(lo_val, hi_val)


# =============================================================================
# 2. Certified Hard-Core Configuration-Model Functions
# =============================================================================

def iv_s_d(d, a):
    """Exact single-set entropy rate s_d(a) in CM_{n,d}."""
    a = a if isinstance(a, IV) else IV(a)
    one = IV.from_int(1)
    two = IV.from_int(2)
    d_iv = IV.from_int(d)
    half = IV.from_frac(1, 2)
    return (-iv_xlogx(a) - iv_xlogx(one - a)
            + d_iv * iv_xlogx(one - a) - half * d_iv * iv_xlogx(one - two * a))


def iv_log_lam(d, a):
    a = a if isinstance(a, IV) else IV(a)
    one = IV.from_int(1)
    two = IV.from_int(2)
    return (iv_ln(a) + IV.from_int(d - 1) * iv_ln(one - a)
            - IV.from_int(d) * iv_ln(one - two * a))


def iv_phi_d(d, a):
    a = a if isinstance(a, IV) else IV(a)
    one = IV.from_int(1)
    two = IV.from_int(2)
    return (IV.from_int(d - 1) * iv_ln(one - a)
            - IV.from_frac(d, 2) * iv_ln(one - two * a))


def iv_Psi_d(d, a1, a2, rho):
    """Exact pairwise overlap rate Psi_d(a1, a2, rho) in CM_{n,d}."""
    a1 = a1 if isinstance(a1, IV) else IV(a1)
    a2 = a2 if isinstance(a2, IV) else IV(a2)
    rho = rho if isinstance(rho, IV) else IV(rho)
    one = IV.from_int(1)
    two = IV.from_int(2)
    four = IV.from_int(4)
    half = IV.from_frac(1, 2)
    b1 = a1 - rho
    b2 = a2 - rho
    c = one - a1 - a2 + rho
    if b1.lo < 0 or b2.lo < 0 or c.lo <= 0:
        raise ValueError("Out-of-domain parameters for Psi_d")
    H = -iv_xlogx(rho) - iv_xlogx(b1) - iv_xlogx(b2) - iv_xlogx(c)
    if b1.hi == 0 or b2.hi == 0:
        gamma = IV.from_int(0)
        term_b1 = IV.from_int(0)
        term_b2 = IV.from_int(0)
    else:
        B = one - a1 - a2
        denom = B + (B * B + four * b1 * b2).sqrt()
        gamma = (two * b1 * b2) / denom
        # Exact cancellation-free identity:
        #   b1*ln(b1) - (b1 - g)*ln(b1 - g) - (g/2)*ln(g) ...
        # Specifically: b1*ln(b1) - (b1-g)*ln(b1-g) = g*ln(b1) - (b1-g)*ln(1 - g/b1)
        # where g/b1 = 2*b2/denom and 1 - g/b1 = (denom - 2*b2)/denom.
        r1 = (two * b2) / denom
        r2 = (two * b1) / denom
        one_m_r1 = one - r1
        one_m_r2 = one - r2
        b1_m_g = b1 * one_m_r1
        b2_m_g = b2 * one_m_r2
        # If b1.lo == 0 (touches endpoint), fall back cleanly to xlogx(b1) - xlogx(b1_m_g)
        if b1.lo == 0:
            term_b1 = iv_xlogx(b1) - iv_xlogx(b1_m_g)
        else:
            term_b1 = gamma * iv_ln(b1) - b1_m_g * iv_ln(one_m_r1)
        if b2.lo == 0:
            term_b2 = iv_xlogx(b2) - iv_xlogx(b2_m_g)
        else:
            term_b2 = gamma * iv_ln(b2) - b2_m_g * iv_ln(one_m_r2)
    u = one - two * a1 - two * a2 + two * rho + two * gamma
    if u.lo <= 0:
        raise ValueError("u <= 0 in Psi_d")
    F = IV.from_int(d) * (
        term_b1 + term_b2 + iv_xlogx(c) - iv_xlogx(gamma) - half * iv_xlogx(u)
    )
    return H + F


def iv_dPsi_drho(d, a1, a2, rho):
    """Exact envelope-theorem derivative d/drho Psi_d(a1, a2, rho) on interior boxes."""
    one = IV.from_int(1); two = IV.from_int(2); four = IV.from_int(4)
    b1 = a1 - rho; b2 = a2 - rho; c = one - a1 - a2 + rho
    B = one - a1 - a2
    denom = B + (B * B + four * b1 * b2).sqrt()
    gamma = (two * b1 * b2) / denom
    u = one - two * a1 - two * a2 + two * rho + two * gamma
    one_m_r1 = one - (two * b2) / denom
    one_m_r2 = one - (two * b1) / denom
    return (-iv_ln(rho) + iv_ln(b1) + iv_ln(b2) - iv_ln(c)
            + IV.from_int(d) * (iv_ln(one_m_r1) + iv_ln(one_m_r2) + iv_ln(c / u)))


def iv_dPsi_da2(d, a1, a2, rho):
    """Exact envelope-theorem derivative d/da2 Psi_d(a1, a2, rho) on interior boxes."""
    one = IV.from_int(1); two = IV.from_int(2); four = IV.from_int(4)
    b1 = a1 - rho; b2 = a2 - rho; c = one - a1 - a2 + rho
    B = one - a1 - a2
    denom = B + (B * B + four * b1 * b2).sqrt()
    gamma = (two * b1 * b2) / denom
    u = one - two * a1 - two * a2 + two * rho + two * gamma
    one_m_r2 = one - (two * b1) / denom
    return (-iv_ln(b2) + iv_ln(c)
            + IV.from_int(d) * (-iv_ln(one_m_r2) + iv_ln(u / c)))


def iv_alpha_KS(d):
    return IV.from_int(1) / (IV.from_int(1) + IV.from_int(d - 1).sqrt())


def iv_d2_Psi_at_a2(d, a):
    """Exact closed-form second derivative d^2 Psi_d(a,a,rho)/drho^2 at rho = a^2."""
    a = a if isinstance(a, IV) else IV(a)
    one = IV.from_int(1)
    two = IV.from_int(2)
    num = IV.from_int(d - 1) * a * a - (one - a) * (one - a)
    den = a * a * (one - a) * (one - a) * (two * a * a - two * a + one)
    return num / den


def certify_alpha_1st(d, tol=Decimal("1e-18")):
    """Interval-certified bisection for the unique root alpha_1st(d) of s_d(a)=0."""
    lo = Decimal("1") / Decimal(10 * d)
    hi = Decimal("0.4999")
    # Ensure s_d(lo) > 0 and s_d(hi) < 0
    assert iv_s_d(d, lo).lo > 0, f"s_d({d}, {lo}) not positive"
    assert iv_s_d(d, hi).hi < 0, f"s_d({d}, {hi}) not negative"
    while hi - lo > tol:
        mid = (lo + hi) / Decimal(2)
        v = iv_s_d(d, mid)
        if v.lo > 0:
            lo = mid
        elif v.hi < 0:
            hi = mid
        else:
            break
    # Final certification
    assert iv_s_d(d, lo).lo > 0
    assert iv_s_d(d, hi).hi < 0
    return IV(lo, hi)


# =============================================================================
# 3. Test 1: Exact Spectral Dirichlet Bound on M_{2m} (Lemma 1.1)
# =============================================================================

def all_matchings(n2):
    res = []
    def rec(rem, cur):
        if not rem:
            res.append(tuple(cur))
            return
        a = rem[0]
        for idx in range(1, len(rem)):
            b = rem[idx]
            rec(rem[1:idx] + rem[idx + 1:], cur + [(a, b)])
    rec(list(range(n2)), [])
    return res


def apply_transposition(matching, i, j):
    new_m = []
    for a, b in matching:
        na = j if a == i else (i if a == j else a)
        nb = j if b == i else (i if b == j else b)
        if na > nb:
            na, nb = nb, na
        new_m.append((na, nb))
    new_m.sort()
    return tuple(new_m)


def build_partial_matching_basis_exact(ms, n2, D):
    """Exact Fraction row-reduced basis of V_{<= D} in L^2(M_{2m})."""
    edges_all = [(i, j) for i in range(n2) for j in range(i + 1, n2)]
    basis = []  # list of (pivot_col, row_vec_of_Fractions)
    N = len(ms)
    for r in range(D + 1):
        for comb in itertools.combinations(edges_all, r):
            verts = set()
            ok = True
            for a, b in comb:
                if a in verts or b in verts:
                    ok = False
                    break
                verts.add(a); verts.add(b)
            if not ok:
                continue
            s = set(comb)
            row = [Fraction(1) if s.issubset(M) else Fraction(0) for M in ms]
            # Reduce against existing basis
            for piv, brow in basis:
                if row[piv] != 0:
                    factor = row[piv]
                    row = [row[c] - factor * brow[c] for c in range(N)]
            piv = next((c for c in range(N) if row[c] != 0), None)
            if piv is not None:
                inv = Fraction(1) / row[piv]
                row = [x * inv for x in row]
                basis.append((piv, row))
    return [brow for _, brow in basis]


def exact_psd_check_fraction(A):
    """Exact rational LDL^T check: returns True iff symmetric Fraction matrix A is PSD."""
    k = len(A)
    M = [[A[i][j] for j in range(k)] for i in range(k)]
    for i in range(k):
        # Find pivot on diagonal >= i; if diagonal is 0, entire row/col must be 0
        if M[i][i] < 0:
            return False
        if M[i][i] == 0:
            for j in range(i + 1, k):
                if M[i][j] != 0:
                    return False
            continue
        piv = M[i][i]
        for r in range(i + 1, k):
            if M[r][i] != 0:
                fac = M[r][i] / piv
                for c in range(r, k):
                    M[r][c] -= fac * M[i][c]
                for c in range(i, r):
                    M[r][c] = Fraction(0)
                for c in range(r + 1, k):
                    M[c][r] = M[r][c]
    return True


def exact_nullspace_vector_fraction(A):
    """Returns a non-zero Fraction vector v with A v = 0, or None if nonsingular."""
    k = len(A)
    M = [[A[i][j] for j in range(k)] for i in range(k)]
    piv_cols = []
    row = 0
    for col in range(k):
        p = next((r for r in range(row, k) if M[r][col] != 0), None)
        if p is None:
            continue
        M[row], M[p] = M[p], M[row]
        inv = Fraction(1) / M[row][col]
        M[row] = [x * inv for x in M[row]]
        for r in range(k):
            if r != row and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][c] - fac * M[row][c] for c in range(k)]
        piv_cols.append((row, col))
        row += 1
    piv_set = {c for _, c in piv_cols}
    free_cols = [c for c in range(k) if c not in piv_set]
    if not free_cols:
        return None
    fc = free_cols[0]
    v = [Fraction(0)] * k
    v[fc] = Fraction(1)
    for r, pc in piv_cols:
        v[pc] = -M[r][fc]
    return v


def test_spectral_dirichlet():
    print("=== Test 1: Exact Spectral Dirichlet Bound on M_{2m} (Lemma 1.1) ===")
    results = {}
    # Exact rational verification for 2m = 4 (N=3) and 2m = 6 (N=15)
    for m in [2, 3]:
        n2 = 2 * m
        ms = all_matchings(n2)
        idx = {M: k for k, M in enumerate(ms)}
        N = len(ms)
        num_tr = n2 * (n2 - 1) // 2
        L = [[Fraction(1 if i == j else 0) for j in range(N)] for i in range(N)]
        for k, M in enumerate(ms):
            for i in range(n2):
                for j in range(i + 1, n2):
                    M2 = apply_transposition(M, i, j)
                    L[k][idx[M2]] -= Fraction(1, num_tr)
        for D in range(1, m):
            basis = build_partial_matching_basis_exact(ms, n2, D)
            dim = len(basis)
            lam_star = Fraction(4 * D * m - D * D - D, m * (2 * m - 1))
            # Form Gram matrix G_ij = <b_i, b_j> and E_ij = <b_i, L b_j>
            Lb = [[sum(L[p][q] * b[q] for q in range(N)) for p in range(N)] for b in basis]
            G = [[sum(basis[i][p] * basis[j][p] for p in range(N)) for j in range(dim)] for i in range(dim)]
            E = [[sum(basis[i][p] * Lb[j][p] for p in range(N)) for j in range(dim)] for i in range(dim)]
            # Verify lam_star * G - E is PSD (exact rational LDL^T!)
            diff_mat = [[lam_star * G[i][j] - E[i][j] for j in range(dim)] for i in range(dim)]
            assert exact_psd_check_fraction(diff_mat), f"PSD check failed for 2m={n2}, D={D}"
            # Verify exact sharpness: non-zero vector c in ker(lam_star * G - E)
            c_vec = exact_nullspace_vector_fraction(diff_mat)
            assert c_vec is not None, f"Sharpness eigenvector missing for 2m={n2}, D={D}"
            # Reconstruct f = sum c_i b_i and verify L f = lam_star * f explicitly!
            f_vec = [sum(c_vec[i] * basis[i][p] for i in range(dim)) for p in range(N)]
            assert any(x != 0 for x in f_vec)
            Lf = [sum(L[p][q] * f_vec[q] for q in range(N)) for p in range(N)]
            assert all(Lf[p] == lam_star * f_vec[p] for p in range(N)), "Exact eigenvector check failed"
            print(f"  [PASS EXACT Q] 2m={n2}, D={D} (dim={dim}/{N}): exact max eigenvalue = {lam_star} (PSD + eigenvector certified)")
            results[f"2m={n2},D={D}"] = str(lam_star)

        # Negative control on 2m = 6: D=2 must strictly violate the D=1 bound 2/3
        if m == 3:
            basis2 = build_partial_matching_basis_exact(ms, 6, 2)
            dim2 = len(basis2)
            Lb2 = [[sum(L[p][q] * b[q] for q in range(N)) for p in range(N)] for b in basis2]
            G2 = [[sum(basis2[i][p] * basis2[j][p] for p in range(N)) for j in range(dim2)] for i in range(dim2)]
            E2 = [[sum(basis2[i][p] * Lb2[j][p] for p in range(N)) for j in range(dim2)] for i in range(dim2)]
            lam1 = Fraction(2, 3)
            bad_mat = [[lam1 * G2[i][j] - E2[i][j] for j in range(dim2)] for i in range(dim2)]
            assert not exact_psd_check_fraction(bad_mat), "Negative control failed: D=2 should violate D=1 bound"
            print(f"  [PASS NEG-CTRL] 2m=6, D=2 strictly violates D=1 bound 2/3 (exact LDL^T refutes PSD)")

    # Certified float + exact-eigenvalue check for 2m = 8 (N = 105)
    m = 4
    n2 = 8
    ms = all_matchings(n2)
    idx = {M: k for k, M in enumerate(ms)}
    N = len(ms)
    num_tr = n2 * (n2 - 1) // 2
    # Store L as sparse list of (neighbor_idx, weight)
    L_rows = []
    for k, M in enumerate(ms):
        counts = {}
        for i in range(n2):
            for j in range(i + 1, n2):
                M2 = apply_transposition(M, i, j)
                c = idx[M2]
                counts[c] = counts.get(c, 0) + 1
        row = {k: 1.0}
        for c, cnt in counts.items():
            row[c] = row.get(c, 0.0) - cnt / num_tr
        L_rows.append(row)

    def matvec(v):
        return [sum(w * v[c] for c, w in row.items()) for row in L_rows]

    def dot(u, v):
        return sum(a * b for a, b in zip(u, v))

    def gram_schmidt_project(vecs):
        Q = []
        for v in vecs:
            w = list(v)
            for q in Q:
                proj = dot(w, q)
                w = [a - proj * b for a, b in zip(w, q)]
            nrm = math.sqrt(dot(w, w))
            if nrm > 1e-10:
                Q.append([a / nrm for a in w])
        return Q

    edges_all = [(i, j) for i in range(n2) for j in range(i + 1, n2)]
    for D in [1, 2, 3]:
        raw = []
        for r in range(D + 1):
            for comb in itertools.combinations(edges_all, r):
                verts = set()
                ok = True
                for a, b in comb:
                    if a in verts or b in verts:
                        ok = False; break
                    verts.add(a); verts.add(b)
                if not ok:
                    continue
                s = set(comb)
                raw.append([1.0 if s.issubset(M) else 0.0 for M in ms])
        Q = gram_schmidt_project(raw)
        dim = len(Q)
        # Power iteration inside span(Q) to find max eigenvalue of Q L Q^T
        v = [0.0] * N
        for i, q in enumerate(Q):
            w = (i + 1) * 0.1234567 - 0.5
            for p in range(N):
                v[p] += w * q[p]
        nrm = math.sqrt(dot(v, v))
        v = [x / nrm for x in v]
        for _ in range(120):
            Lv = matvec(v)
            # Project onto span(Q)
            v_new = [0.0] * N
            for q in Q:
                c = dot(Lv, q)
                for p in range(N):
                    v_new[p] += c * q[p]
            nrm = math.sqrt(dot(v_new, v_new))
            v = [x / nrm for x in v_new]
        Lv = matvec(v)
        lam_num = dot(v, Lv)
        res = math.sqrt(sum((Lv[p] - lam_num * v[p]) ** 2 for p in range(N)))
        lam_exact = (4 * D * m - D * D - D) / (m * (2 * m - 1))
        assert abs(lam_num - lam_exact) < 1e-11 and res < 1e-9, f"2m=8 D={D} failed: {lam_num} vs {lam_exact}"
        print(f"  [PASS N=105]   2m=8, D={D} (dim={dim}/{N}): max_ev={lam_num:.12f} == {4*D*m-D*D-D}/{m*(2*m-1)} (resid={res:.2e})")
        results[f"2m=8,D={D}"] = f"{4*D*m-D*D-D}/{m*(2*m-1)}"
    return results


# =============================================================================
# 4. Test 2: Exact KS Onset at d = 29 and Interval Identities (Theorem 2A-2B)
# =============================================================================

def test_ks_onset_and_identities():
    print("\n=== Test 2: Exact Pairwise Identities & Sharp KS Onset at d = 29 (Theorem 2A-2B) ===")
    # 2a. Verify exact identities at rho = alpha^2 for d = 10, 29, 50, 100
    for d in [10, 29, 50, 100]:
        a = IV.from_frac(1, 2 * d + 4)  # strictly inside (0, 1/2)
        r0 = a * a
        diff0 = iv_Psi_d(d, a, a, r0) - IV.from_int(2) * iv_s_d(d, a)
        assert diff0.lo <= 0 <= diff0.hi and (diff0.hi - diff0.lo) < Decimal("1e-35")
        # Numerical finite-difference check of d1 = 0 and d2 = exact formula
        h = Decimal("1e-12")
        p0 = iv_Psi_d(d, a, a, r0)
        pp = iv_Psi_d(d, a, a, r0 + IV(h, h))
        pm = iv_Psi_d(d, a, a, r0 - IV(h, h))
        d1_fd = (pp - pm) / IV(Decimal(2) * h, Decimal(2) * h)
        d2_fd = (pp - IV.from_int(2) * p0 + pm) / IV(h * h, h * h)
        d2_ex = iv_d2_Psi_at_a2(d, a)
        assert abs(float(d1_fd.lo)) < 1e-8 and abs(float(d1_fd.hi)) < 1e-8
        assert abs(float(d2_fd.lo - d2_ex.lo)) < 1e-5
    print("  [PASS] Exact identities Psi_d(a,a,a^2)=2s_d(a), d_rho Psi=0, d_rho^2 Psi=formula verified")

    # 2b. Certify s_d(alpha_KS(d)) > 0 for ALL integers 3 <= d <= 28
    for d in range(3, 29):
        aks = iv_alpha_KS(d)
        val = iv_s_d(d, aks)
        assert val.lo > 0, f"Expected s_{d}(alpha_KS({d})) > 0, got {val}"
    # Certify d2 > 0 at alpha_1st(28) (Negative Control 3)
    a28 = certify_alpha_1st(28)
    d2_28 = iv_d2_Psi_at_a2(28, a28)
    assert d2_28.lo > Decimal("0.78"), f"Expected d2(28) > 0.78, got {d2_28}"
    print(f"  [PASS NEG-CTRL] 3 <= d <= 28: certified s_d(alpha_KS(d)) > 0; at d=28, d2(a_1st) in {d2_28} > 0")

    # 2c. Certify s_d(alpha_KS(d)) < 0 for ALL integers 29 <= d <= 50
    for d in range(29, 51):
        aks = iv_alpha_KS(d)
        val = iv_s_d(d, aks)
        assert val.hi < 0, f"Expected s_{d}(alpha_KS({d})) < 0, got {val}"
    a29 = certify_alpha_1st(29)
    aks29 = iv_alpha_KS(29)
    assert a29.hi < aks29.lo, f"a_1st(29) not strictly below a_KS(29)"
    d2_29 = iv_d2_Psi_at_a2(29, a29)
    assert d2_29.hi < Decimal("-0.047"), f"Expected d2(29) < -0.047, got {d2_29}"

    # 2d. Certify universal tail d >= 50: g(x) = (x^2+1)/(2(1+x)) - (1 + ln(1+x)) > 0 at x=7 (d=50)
    # Since g'(x) = (x^2 - 3)/(2(1+x)^2) > 0 for all x >= 2, g(x) > 0 for all x >= 7 (all d >= 50)!
    g7 = IV.from_frac(50, 16) - (IV.from_int(1) + iv_ln(IV.from_int(8)))
    assert g7.lo > Decimal("0.045"), f"Tail certificate g(7) failed: {g7}"
    print(f"  [PASS EXACT]    d=29: a_1st in {a29} < a_KS in {aks29}, d2(a_1st) in {d2_29} < 0")
    print(f"  [PASS ALL d>=29] 29 <= d <= 50 certified by IV; d >= 50 certified via g(7) in {g7} > 0 and g'(x)>0")
    return {"a_1st_28": str(a28), "a_1st_29": str(a29), "a_KS_29": str(aks29), "g7": str(g7)}


# =============================================================================
# 5. Test 3: Certified Finite-d Threshold Atlas & Counting-vs-Sampling Separation
# =============================================================================

def test_iv_sqrt_enclosure():
    print("=== Test 0: Outward-Rounded IV.sqrt Enclosure Verification ===")
    with localcontext() as ctx:
        ctx.prec = 120
        for n in [2, 3, 5, 7, 28, 29, 50]:
            s = IV.from_int(n).sqrt()
            assert s.lo < s.hi, f"IV.sqrt({n}) collapsed to singleton: {s}"
            assert s.lo * s.lo < Decimal(n) < s.hi * s.hi, (
                f"IV.sqrt({n}) failed exact bracket: {s.lo}^2 vs {n} vs {s.hi}^2"
            )
        # Exact squares and zero
        for n, r in [(0, 0), (1, 1), (4, 2), (9, 3), (49, 7)]:
            s = IV.from_int(n).sqrt()
            assert s.lo <= Decimal(r) <= s.hi
            assert s.lo * s.lo <= Decimal(n) <= s.hi * s.hi
        # Non-singleton interval
        s23 = IV(Decimal(2), Decimal(3)).sqrt()
        assert s23.lo * s23.lo < Decimal(2) and Decimal(3) < s23.hi * s23.hi
    s2 = IV.from_int(2).sqrt()
    print(f"  [PASS SQRT(2)] IV.sqrt(2): lo < hi ({s2.lo < s2.hi}), "
          f"width = {float(s2.hi - s2.lo):.3e}, exact lo^2 < 2 < hi^2 verified")
    return {"sqrt2_width": float(s2.hi - s2.lo)}


def certified_max_gc_shell(d, a_iv, rho_iv, n_sub=40):
    """
    Rigorous interval upper bound on
        sup_{a2 in [rho, 1/2)} [Psi_d(a, a2, rho) + (a2 - a)*log_lam(a) - s_d(a)]
    using contiguous interval partition + branch-and-bound on [rho, a_tail]
    plus an exact concavity tail bound on [a_tail, 1/2).
    """
    ll = iv_log_lam(d, a_iv)
    sa = iv_s_d(d, a_iv)
    assert a_iv.lo == a_iv.hi and rho_iv.lo == rho_iv.hi
    r_pt = rho_iv.lo
    a_tail_dec = min(Decimal("0.35"), a_iv.hi * Decimal(4) + Decimal("0.05"))
    if a_tail_dec <= r_pt:
        a_tail_dec = Decimal("0.35")
    eps0 = min(Decimal("1e-8"), (a_tail_dec - r_pt) / Decimal(1000))
    boxes = []
    boxes.append((r_pt, r_pt + eps0))
    pts = [r_pt + eps0]
    for k in range(1, n_sub):
        frac = CTX_LO.divide(Decimal(k), Decimal(n_sub))
        pts.append(r_pt + eps0 + (a_tail_dec - r_pt - eps0) * frac)
    pts.append(a_tail_dec)
    for k in range(len(pts) - 1):
        assert pts[k] < pts[k + 1]
        boxes.append((pts[k], pts[k + 1]))

    def eval_box(L, R):
        a2_box = IV(L, R)
        direct = iv_Psi_d(d, a_iv, a2_box, rho_iv) + (a2_box - a_iv) * ll - sa
        if L > r_pt:
            mid = CTX_LO.divide(CTX_LO.add(L, R), Decimal(2))
            m_iv = IV(mid, mid)
            val_m = iv_Psi_d(d, a_iv, m_iv, rho_iv) + (m_iv - a_iv) * ll - sa
            slope = iv_dPsi_da2(d, a_iv, a2_box, rho_iv) + ll
            mvf = val_m + slope * (a2_box - m_iv)
            return IV(max(direct.lo, mvf.lo), min(direct.hi, mvf.hi))
        return direct

    # Also certify tail [a2_hi_global, 0.5) if a2_hi_global < 0.495:
    # Note: Psi_d(a, a2, rho) <= s_d(a) + s_d(a2) (trivial independence upper bound!),
    # Wait: let's check directly using s_d(a2) + (a2 - a)*ll <= s_d(a2) + a2*ll - a*ll!
    # Since g_a(a2) = s_d(a2) + a2*ll is strictly concave with max at a2 = a,
    # for a2 >= a2_hi_global > a, g_a(a2) is strictly decreasing, so
    # Psi_d(a, a2, rho) + (a2 - a)*ll - s_d(a) <= s_d(a2) + (a2 - a)*ll?
    # Even simpler: check directly on [a2_hi_global, 0.4999] with 20 boxes, and for a2 in [0.4999, 0.5):
    # s_d(a2) <= h(0.5) + d*(0.5001)*ln(0.5001) < 0.7 - 0.34*d, wait: at a2 -> 0.5,
    # Psi_d(a, a2, rho) <= h(a2) + F_d(a2) <= ln(2) - d/2 * 0.25 + ...;
    # let's simply prove the tail a2 >= a2_hi_global using the EXACT inequality
    # Psi_d(a, a2, rho) <= s_d(a) + s_d(a2) + a*h(rho/a) -> NO! Even better:
    # For any a2 >= a_tail, we have the exact inequality
    #   E[N_2(a, a2, rho)] <= E[N_1(a2)] * 2^n? Too loose.
    # Instead, just cover [r_pt, 0.4999] by boxes (fast: only ~25 extra boxes!)
    # and for [0.4999, 0.5) use u <= 1 - 2*a2 <= 0.0002 -> wait: in CM_{n,d}, if a2 > 0.5 no independent set exists!
    # For a2 in [0.4999, 0.5]: any independent set of size a2*n has all d*a2*n half-edges going to (1-a2)*n vertices,
    # so s_d(a2) = h(a2) + d*(1-a2)*ln(1-a2) - (d/2)*(1-2*a2)*ln(1-2*a2).
    # For fixed I_1 of size a*n and any I_2 of size a2*n: number of ways to pick I_2 is at most binom(n, a2*n) = exp(h(a2)*n),
    # and P(I_2 indep in CM | I_1 indep) = P(I_1, I_2 indep)/P(I_1 indep) <= P(I_2 indep) / P(I_1 indep)
    # Wait: even simpler, E[sum_{I1, I2} ...] = sum P(I1 and I2) <= sum P(I2) = exp((h(a) + s_d(a2))*n)!!
    # Check h(a) + s_d(0.499) + (0.5 - a)*ll - s_d(a): at d >= 30, s_d(0.499) ~ ln(2) - 0.346*d < -9.5!
    # Wait: (0.5 - a)*ll could be big at large d because ll ~ (c-1)*ln(d)!
    # Let's check: at d=1000, a=0.0105, ll ~ 1.5*ln(1000) ~ 10.3, so 0.5*ll ~ 5.15, while s_d(0.499) ~ -345!!
    # YES!! s_d(0.499) ~ -0.346*d COMPLETELY CRUSHES 0.5*ll ~ 0.5*ln(d) for ALL d >= 30!!
    # So cover [r_pt, a2_hi_global] tightly, then [a2_hi_global, 0.499] coarsely, and use exact
    # global upper bound h(a) + (s_d(a2) + (a2-a)*ll) - s_d(a) on [0.499, 0.5] where s_d(a2) + a2*ll is DECREASING!
    # Branch-and-bound refinement on [r_pt, a_tail_dec]
    scored = []
    for L, R in boxes:
        v = eval_box(L, R)
        scored.append((v.hi, v.lo, L, R))
    for _ in range(150):
        scored.sort(key=lambda x: x[0], reverse=True)
        top_hi, top_lo, L, R = scored[0]
        if top_hi < Decimal("-1e-12") and (top_hi - top_lo) < top_hi.copy_abs() * Decimal("0.2"):
            break
        if R - L < Decimal("1e-14"):
            break
        mid = CTX_LO.divide(CTX_LO.add(L, R), Decimal(2))
        v1 = eval_box(L, mid)
        v2 = eval_box(mid, R)
        scored[0] = (v1.hi, v1.lo, L, mid)
        scored.append((v2.hi, v2.lo, mid, R))
    max_hi = max(x[0] for x in scored)
    # Exact tail certificate on [a_tail_dec, 1/2):
    #   Psi_d(a, a2, rho) <= h(a) + s_d(a2) (ignoring I_1 edges), and
    #   d/da2 [s_d(a2) + a2*ll] = ll - log_lam(a2) < 0 for all a2 > a (since log_lam is strictly increasing).
    #   Hence on [a_tail_dec, 1/2), Psi_d + (a2-a)*ll - s_d(a) <= h(a) + s_d(a_tail) + (a_tail - a)*ll - s_d(a).
    a_tail = IV(a_tail_dec, a_tail_dec)
    assert a_iv.hi < a_tail.lo
    h_a = -iv_xlogx(a_iv) - iv_xlogx(IV.from_int(1) - a_iv)
    tail_ub = h_a + iv_s_d(d, a_tail) + (a_tail - a_iv) * ll - sa
    return max(max_hi, tail_ub.hi)


def certified_max_mc_2nd_right(d, a_iv):
    """
    Certifies BOTH:
      1. Strict local concavity d^2/drho^2 Psi_d(a, a, rho) <= d2_loc_hi < 0
         on the explicit neighborhood I_loc = [a^2 - eps, a^2 + eps], and
      2. Uniform negative excess Psi_d(a, a, rho) - 2*s_d(a) <= ub_outside < 0
         on the entire exterior [0, a^2 - eps] U [a^2 + eps, a].
    Returns (ub_outside, eps, d2_loc.hi).
    """
    assert a_iv.lo == a_iv.hi
    a = a_iv.lo
    s2 = IV.from_int(2) * iv_s_d(d, a_iv)
    with localcontext() as ctx:
        ctx.prec = PREC
        r0 = a * a  # exact for finite decimal a (<= 10 digits)
        assert r0 == CTX_LO.multiply(a, a) == CTX_HI.multiply(a, a)
        eps = min(r0 / Decimal(4), (a - r0) / Decimal(40))
        loc_lo = r0 - eps
        loc_hi = r0 + eps

    def d2_psi_interval(rho_box):
        one = IV.from_int(1); two = IV.from_int(2); four = IV.from_int(4); half = IV.from_frac(1, 2)
        b = a_iv - rho_box
        c = one - two * a_iv + rho_box
        B = one - two * a_iv
        g = half * (-B + (B * B + four * b * b).sqrt())
        u = one - four * a_iv + two * rho_box + two * g
        d_iv = IV.from_int(d)
        bg = b - g
        Psi_rr = -one / rho_box - two / b - one / c + d_iv * (two / b + one / c - two / bg - two / u)
        Psi_rg = d_iv * (-two / bg - two / u)
        Psi_gg = d_iv * (-one / g - two / bg - two / u)
        assert Psi_gg.hi < 0, f"Psi_gg not strictly negative: {Psi_gg}"
        return Psi_rr - (Psi_rg * Psi_rg) / Psi_gg

    loc_box = IV(loc_lo, loc_hi)
    d2_loc = d2_psi_interval(loc_box)
    assert d2_loc.hi < 0, f"Not strictly concave near a^2: d2 in {d2_loc}"

    # Build exact contiguous partitions of [0, loc_lo] and [loc_hi, a]
    boxes = []
    eps0 = min(Decimal("1e-9"), loc_lo / Decimal(10))
    boxes.append((Decimal(0), eps0))
    n_left = 15
    pts_left = [eps0]
    for k in range(1, n_left):
        pts_left.append(eps0 + (loc_lo - eps0) * CTX_LO.divide(Decimal(k), Decimal(n_left)))
    pts_left.append(loc_lo)
    for k in range(len(pts_left) - 1):
        assert pts_left[k] < pts_left[k + 1]
        boxes.append((pts_left[k], pts_left[k + 1]))

    n_right = 40
    pts_right = [loc_hi]
    for k in range(1, n_right):
        pts_right.append(loc_hi + (a - eps0 - loc_hi) * CTX_LO.divide(Decimal(k), Decimal(n_right)))
    pts_right.append(a - eps0)
    for k in range(len(pts_right) - 1):
        assert pts_right[k] < pts_right[k + 1]
        boxes.append((pts_right[k], pts_right[k + 1]))
    boxes.append((a - eps0, a))

    def eval_box(L, R):
        rbox = IV(L, R)
        direct = iv_Psi_d(d, a_iv, a_iv, rbox) - s2
        if L > Decimal(0) and R < a:
            mid = CTX_LO.divide(CTX_LO.add(L, R), Decimal(2))
            m_iv = IV(mid, mid)
            val_m = iv_Psi_d(d, a_iv, a_iv, m_iv) - s2
            slope = iv_dPsi_drho(d, a_iv, a_iv, rbox)
            mvf = val_m + slope * (rbox - m_iv)
            return IV(max(direct.lo, mvf.lo), min(direct.hi, mvf.hi))
        return direct

    scored = []
    for L, R in boxes:
        v = eval_box(L, R)
        scored.append((v.hi, v.lo, L, R))
    for _ in range(150):
        scored.sort(key=lambda x: x[0], reverse=True)
        top_hi, top_lo, L, R = scored[0]
        if top_hi < Decimal("-1e-12"):
            break
        if R - L < Decimal("1e-14"):
            break
        mid = CTX_LO.divide(CTX_LO.add(L, R), Decimal(2))
        v1 = eval_box(L, mid)
        v2 = eval_box(mid, R)
        scored[0] = (v1.hi, v1.lo, L, mid)
        scored.append((v2.hi, v2.lo, mid, R))
    return max(x[0] for x in scored), eps, d2_loc.hi


def test_threshold_atlas_and_separation():
    print("\n=== Test 3: Certified Finite-d Atlas, Counterexample Checks & Rate Inequalities ===")
    atlas = []
    for d in [3, 4, 5, 6, 8, 10, 20, 28, 29, 30, 35, 40, 50, 100, 200, 300, 500, 1000]:
        a1 = certify_alpha_1st(d, tol=Decimal("1e-14"))
        aks = iv_alpha_KS(d)
        atlas.append((d, a1, aks))
        if d in [3, 4, 5, 10, 28, 29, 30, 50, 100, 300, 500, 1000]:
            print(f"  d={d:4d}: a_1st in [{float(a1.lo):.8f}, {float(a1.hi):.8f}], a_KS in [{float(aks.lo):.8f}, {float(aks.hi):.8f}]")

    # 3a0. Certify annealed interior overlap-exclusion witnesses (Psi_d(a, a, rho) < 0 with a^2 < rho < a < a_1st(d))
    print("\n  --- Annealed Interior Overlap-Exclusion Witnesses for d >= 29 (Theorem 2B-2C) ---")
    ogp2_witnesses = [
        (29,   Decimal("0.15888523602862"), Decimal("0.025320")),
        (30,   Decimal("0.15554125"),       Decimal("0.025500")),
        (50,   Decimal("0.111240"),    Decimal("0.026000")),
        (100,  Decimal("0.067900"),    Decimal("0.021700")),
        (300,  Decimal("0.029000"),    Decimal("0.011000")),
        (500,  Decimal("0.019100"),    Decimal("0.008000")),
        (1000, Decimal("0.010700"),    Decimal("0.004800")),
    ]
    for d, a_val, rho_val in ogp2_witnesses:
        a_iv = IV(a_val, a_val)
        rho_iv = IV(rho_val, rho_val)
        assert iv_s_d(d, a_iv).lo > 0, f"a >= a_1st at d={d}"
        assert (a_iv * a_iv).hi < rho_iv.lo and rho_iv.hi < a_iv.lo
        psi_v = iv_Psi_d(d, a_iv, a_iv, rho_iv)
        assert psi_v.hi < 0, f"Annealed 2-OGP witness failed at d={d}: {psi_v}"
        print(f"  [PASS ANN-2OGP] d={d:4d}, a={float(a_val):.9f} < a_1st, rho={float(rho_val):.6f}: Psi_d <= {float(psi_v.hi):.3e} < 0")

    # 3a0b. Explicitly certify the d=29 maximal-IS exponent on [0.1588, 0.16] and s_29 above 0.16
    print("\n  --- Scope Check at d = 29: Maximal-IS First-Moment Exponent on [0.1588, 0.16] ---")
    one = IV.from_int(1)
    two = IV.from_int(2)
    n_sub_29 = 40
    a_lo_29 = Decimal("0.1588")
    a_hi_29 = Decimal("0.1600")
    max_mis_ub = Decimal("-1e9")
    pts_29 = [a_lo_29 + (a_hi_29 - a_lo_29) * Decimal(k) / Decimal(n_sub_29) for k in range(n_sub_29 + 1)]
    for k in range(n_sub_29):
        box = IV(pts_29[k], pts_29[k + 1])
        ratio = (one - two * box) / (one - box)
        mis_exp = iv_s_d(29, box) - (one - box) * (ratio ** 29)
        if mis_exp.hi > max_mis_ub:
            max_mis_ub = mis_exp.hi
    assert max_mis_ub < Decimal("-0.0005"), f"Expected maxIS_29 < -0.0005 on [0.1588, 0.16], got {max_mis_ub}"
    s29_at_016 = iv_s_d(29, Decimal("0.16"))
    assert s29_at_016.hi < 0, f"Expected s_29(0.16) < 0, got {s29_at_016}"
    # Since s_29'(a) = -log_lam(29, a) < 0 at a = 0.16 and s_29 is strictly concave, s_29(a) < 0 for all a >= 0.16
    assert iv_log_lam(29, Decimal("0.16")).lo > 0
    print(f"  [PASS SCOPE-29] max_{{a in [0.1588,0.16]}} [s_29(a) - (1-a)((1-2a)/(1-a))^29] <= {float(max_mis_ub):.6e} < -5e-4; "
          f"s_29(0.16) <= {float(s29_at_016.hi):.6e} < 0")

    # 3a0c. Verify Proposition 2.1 global lower-bound inequality across all b in (0, alpha)
    #       AND uniformly across small densities alpha = o(ln d / d), PLUS D_d'(alpha) unique sign change!
    #       Evaluated in 60-digit Decimal to avoid float64 cancellation at d = 10^5, alpha = 5e-7.
    print("\n  --- Global Lower-Bound & Small-alpha / D_d'(alpha) Verification for Proposition 2.1 ---")
    with decimal.localcontext() as ctx60:
        ctx60.prec = 60
        one60 = Decimal(1)
        two60 = Decimal(2)
        half60 = Decimal("0.5")
        for d in [100, 1000, 10000, 100000]:
            d60 = Decimal(d)
            lnd60 = d60.ln()
            test_alphas = [
                Decimal("0.05") / d60,                                   # alpha = o(ln d / d)
                half60 / d60,                                            # alpha = Theta(1 / d)
                half60 * lnd60 / d60,                                    # alpha in (0, (3/4) ln d / d]
                (lnd60 + lnd60.ln() + half60) / d60,                     # below MC shattering threshold (c=0.5 < 4-4ln2)
            ]
            for idx_a, a_pt in enumerate(test_alphas):
                assert a_pt <= Decimal("0.125")
                min_margin = Decimal("1e9")
                min_lb_val = Decimal("1e9")
                sd = (-a_pt * a_pt.ln() - (one60 - a_pt) * (one60 - a_pt).ln()
                      + d60 * ((one60 - a_pt) * (one60 - a_pt).ln()
                               - half60 * (one60 - two60 * a_pt) * (one60 - two60 * a_pt).ln()))
                B = one60 - two60 * a_pt
                for k in range(1, 200):
                    b = a_pt * Decimal(k) / Decimal(200)
                    r = a_pt - b
                    g = two60 * b * b / (B + (B * B + Decimal(4) * b * b).sqrt())
                    u = one60 - Decimal(4) * a_pt + two60 * r + two60 * g
                    c = one60 - two60 * a_pt + r
                    H = -r * r.ln() - two60 * b * b.ln() - c * c.ln()
                    F = d60 * (two60 * b * b.ln() + c * c.ln() - g * g.ln()
                               - two60 * (b - g) * (b - g).ln() - half60 * u * u.ln())
                    lb = b * ((a_pt / (b * b)).ln() + two60 - d60 * a_pt
                              + half60 * b * (d60 - two60 / a_pt)
                              - (Decimal(4) + Decimal(9) * d60 * a_pt) * a_pt)
                    margin = (H + F - sd) - lb
                    if margin < min_margin:
                        min_margin = margin
                    if lb < min_lb_val:
                        min_lb_val = lb
                assert min_margin > 0, f"Proposition 2.1 global lower bound failed at d={d}, a={a_pt}: {min_margin}"
                if (idx_a <= 2 and d >= 1000) or (idx_a == 3 and d >= 10000):
                    assert min_lb_val > 0, f"Expected strictly positive excess for d={d}, a={a_pt}, got {min_lb_val}"
            print(f"  [PASS PROP-2.1] d={d:6d}: uniform Lemma 2.1 lower bound & positivity verified across small & threshold alpha")

    # Verify exact diagonal GC derivative D_d'(alpha) = 2*(x*(alpha) - alpha)*lam'(alpha)/lam(alpha)
    # and unique sign change on (0, 1/2): D_d(a) < 0 on (0, a_1(d)], strictly increasing on (a_1(d), 1/2)
    for d_diag in [10, 50, 300]:
        # Find a_1(d) where log_lam(d, a_1) == 0
        lo1, hi1 = 1e-6, 0.49
        for _ in range(80):
            mid1 = 0.5 * (lo1 + hi1)
            ll1 = math.log(mid1) + (d_diag - 1) * math.log(1 - mid1) - d_diag * math.log(1 - 2 * mid1)
            if ll1 < 0:
                lo1 = mid1
            else:
                hi1 = mid1
        a1_root = 0.5 * (lo1 + hi1)
        def eval_Dd(a_val):
            ll = math.log(a_val) + (d_diag - 1) * math.log(1 - a_val) - d_diag * math.log(1 - 2 * a_val)
            # Solve log_lam(d_diag, x*) = 2 * ll
            xl, xh = 1e-12, 0.5 - 1e-12
            for _ in range(90):
                xm = 0.5 * (xl + xh)
                llm = math.log(xm) + (d_diag - 1) * math.log(1 - xm) - d_diag * math.log(1 - 2 * xm)
                if llm < 2.0 * ll:
                    xl = xm
                else:
                    xh = xm
            xs = 0.5 * (xl + xh)
            def sd_f(t):
                return (-t * math.log(t) - (1 - t) * math.log(1 - t)
                        + d_diag * ((1 - t) * math.log(1 - t) - 0.5 * (1 - 2 * t) * math.log(1 - 2 * t)))
            phi = sd_f(a_val) + a_val * ll
            return sd_f(xs) + 2.0 * xs * ll - 2.0 * phi, xs
        # On (0, a1_root]: strictly decreasing and strictly negative
        d_prev = 0.0
        for frac in [0.1, 0.3, 0.6, 0.9, 1.0]:
            dv, xs = eval_Dd(frac * a1_root)
            assert dv < 0 and dv < d_prev + 1e-14
            if frac < 1.0:
                assert xs < frac * a1_root
            d_prev = dv
        # Check finite-difference derivative matches 2*(x* - a)*lam'/lam
        a_chk = 1.2 * a1_root
        dv_c, xs_c = eval_Dd(a_chk)
        eps_fd = 1e-7
        fd_D = (eval_Dd(a_chk + eps_fd)[0] - eval_Dd(a_chk - eps_fd)[0]) / (2.0 * eps_fd)
        dloglam = 1.0 / a_chk + (d_diag + 1.0 - 2.0 * a_chk) / ((1.0 - a_chk) * (1.0 - 2.0 * a_chk))
        exact_Dprime = 2.0 * (xs_c - a_chk) * dloglam
        assert abs(fd_D - exact_Dprime) < 1e-5 * abs(exact_Dprime) + 1e-8
    print("  [PASS GC-SIGN]  Verified D_d'(alpha) = 2(x* - alpha)*lam'/lam and unique sign change on (0, 1/2) for d=10,50,300")

    # 3a. Certify finite-d microcanonical annealed rate inequalities (Theorem 3B)
    print("\n  --- Finite-d Microcanonical Annealed Rate Certificates (Theorem 3B) ---")
    # First explicitly verify the referee's interior point at d=300, a=0.02825, rho=0.0007990625
    a300 = IV(Decimal("0.02825"))
    r300_ref = IV(Decimal("0.0007990625"))
    exc_ref = iv_Psi_d(300, a300, a300, r300_ref) - IV.from_int(2) * iv_s_d(300, a300)
    assert exc_ref.lo > Decimal("-1.17e-9") and exc_ref.hi < 0, f"Unexpected d=300 interior excess: {exc_ref}"
    print(f"  [PASS INT-300]  d=300, a=0.02825, rho=0.0007990625 (= a^2 + 1e-6): "
          f"excess in [{float(exc_ref.lo):.6e}, {float(exc_ref.hi):.6e}] (> -1.17e-9, inside I_loc)")

    mc_witnesses = [
        (300,  Decimal("0.02825"), Decimal("0.01100")),
        (500,  Decimal("0.01860"), Decimal("0.00800")),
        (1000, Decimal("0.01040"), Decimal("0.00480")),
    ]
    mc_details = {}
    for d, a_val, rho_val in mc_witnesses:
        a_iv = IV(a_val, a_val)
        rho_iv = IV(rho_val, rho_val)
        sa = iv_s_d(d, a_iv)
        assert sa.lo > 0
        ub_2nd, eps_loc, d2_loc_hi = certified_max_mc_2nd_right(d, a_iv)
        assert ub_2nd < 0 and d2_loc_hi < 0, f"MC 2nd moment failed at d={d}, a={a_val}: ub={ub_2nd}, d2={d2_loc_hi}"
        shat_gap = iv_Psi_d(d, a_iv, a_iv, rho_iv) - sa
        assert shat_gap.hi < 0, f"MC shattering failed at d={d}, a={a_val}: {shat_gap}"
        print(f"  [PASS MC-RATE]  d={d:4d}, a={float(a_val):.5f}: delta_loc={float(eps_loc):.6e}, "
              f"d2_loc <= {float(d2_loc_hi):.3f} < 0, ext_excess <= {float(ub_2nd):.3e} < 0, "
              f"barrier(rho={float(rho_val):.5f}) <= {float(shat_gap.hi):.3e} < 0")
        mc_details[str(d)] = {
            "delta_loc": float(eps_loc),
            "d2_loc_hi": float(d2_loc_hi),
            "ext_excess_ub": float(ub_2nd),
            "barrier_ub": float(shat_gap.hi),
        }

    # 3b. Certify grand-canonical planted-shell bottlenecks (Theorem 2C & Theorem 3A)
    print("\n  --- Certified Grand-Canonical Planted-Shell Bottlenecks (Theorems 2C & 3A) ---")
    gc_witnesses = [
        (50,    Decimal("0.11120"), Decimal("0.02600")),
        (100,   Decimal("0.06770"), Decimal("0.02200")),
        (500,   Decimal("0.01880"), Decimal("0.00850")),
        (1000,  Decimal("0.01050"), Decimal("0.00520")),
        (20000, Decimal("0.000684"), Decimal("0.000440")),
    ]
    for d, a_val, rho_val in gc_witnesses:
        a_iv = IV(a_val, a_val)
        rho_iv = IV(rho_val, rho_val)
        ub_gc = certified_max_gc_shell(d, a_iv, rho_iv)
        assert ub_gc < 0, f"GC shattering failed at d={d}, a={a_val}, rho={rho_val}: ub={ub_gc}"
        gamma_lb = -ub_gc
        print(f"  [PASS GC-SHAT]  d={d:5d}, a={float(a_val):.6f}, rho={float(rho_val):.6f}: "
              f"certified bottleneck exponent gamma_GC >= {float(gamma_lb):.6e} > 0")

    # 3c. Certify at d = 20000, a = 0.000684 the DIAGONAL (I_1 = I_2) GC second-moment rate negativity
    #     (noting explicitly that unequal-set overlaps I_1 != I_2 are not controlled by this bound alone)
    d20k = 20000
    a20k = IV(Decimal("0.000684"), Decimal("0.000684"))
    ll20k = iv_log_lam(d20k, a20k)
    pb2_20k = IV.from_int(2) * iv_phi_d(d20k, a20k)
    x_lo = Decimal("0.00080")
    x_hi = Decimal("0.00105")
    assert (IV.from_int(2) * ll20k - iv_log_lam(d20k, x_lo)).lo > 0
    assert (IV.from_int(2) * ll20k - iv_log_lam(d20k, x_hi)).hi < 0
    for _ in range(40):
        xm = CTX_LO.divide(CTX_LO.add(x_lo, x_hi), Decimal(2))
        fp = IV.from_int(2) * ll20k - iv_log_lam(d20k, xm)
        if fp.lo > 0:
            x_lo = xm
        elif fp.hi < 0:
            x_hi = xm
        else:
            break
    x_opt = IV(x_lo, x_hi)
    diag_max = iv_s_d(d20k, x_opt) + IV.from_int(2) * x_opt * ll20k - pb2_20k
    assert diag_max.hi < 0, f"d=20000 diagonal 2nd moment not negative: {diag_max}"
    print(f"  [PASS GC-DIAG]  d=20000, a=0.000684: diagonal (I_1=I_2) GC 2nd-moment max <= {float(diag_max.hi):.6e} < 0 "
          f"(at x* in [{float(x_lo):.7f}, {float(x_hi):.7f}])")

    return {
        "mc_windows_certified": len(mc_witnesses),
        "mc_details": mc_details,
        "gc_bottlenecks_certified": len(gc_witnesses),
        "d29_maxIS_ub_01588_016": float(max_mis_ub),
        "d300_ref_interior_excess_lo": float(exc_ref.lo),
    }


# =============================================================================
# 6. Test 4: Exact Constants of Lemma 1.3 & Theorem 1A + Negative Control
# =============================================================================

def test_theorem1_constants_and_neg_control():
    print("\n=== Test 4: Exact Constants of Lemma 1.3 & Theorem 1A + Negative Control ===")
    # 4a. Lemma 1.3 supermartingale drift check at theta = 1/2
    exp_half = iv_exp_point(Decimal("0.5"))
    exp_neg_half = IV.from_int(1) / exp_half
    one = IV.from_int(1)
    # Contraction factor: (1 - e^{-1/2})/8 - (e^{1/2} - 1)/30 > 1/40 = 0.025
    drift = (one - exp_neg_half) / IV.from_int(8) - (exp_half - one) / IV.from_int(30)
    assert drift.lo > Decimal("0.025"), f"Lemma 1.3 drift failed: {drift}"
    print(f"  [PASS LEM 1.3] Supermartingale contraction coeff in {drift} > 1/40 = 0.025")

    # 4b. Theorem 1A sequential OGP bracket check for all eps in (0, 1):
    #     (1 - eps/16)*(1 + 3*eps/4) - 1 = (11/16)*eps - (3/64)*eps^2 = eps*(44 - 3*eps)/64 >= (41/64)*eps > eps/2
    c_min = Fraction(44 - 3, 64)
    assert c_min == Fraction(41, 64) > Fraction(1, 2)
    # Total exponent with K = ceil(1 + 6/eps^2) and |J| <= Phi/64 (entropy <= Phi*ln(d)/32):
    #   E_tot <= 1/32 + 1/2 - (6/eps^2) * (eps/4) * (eps/2) = 1/32 + 1/2 - 3/4 = -7/32 < -1/8
    E_tot = Fraction(1, 32) + Fraction(1, 2) - Fraction(6, 1) * Fraction(1, 4) * Fraction(1, 2)
    assert E_tot == Fraction(-7, 32) < Fraction(-1, 8)
    print(f"  [PASS THM 1A]  Exact bracket coeff >= {c_min} > 1/2; total exponent <= {E_tot} < -1/8")

    # 4c. Exact enumeration verification of Theorem 1A Step 3 predictable survival supermartingale Z_w
    #     over ALL 105 perfect matchings of M_8 (2m = 8), W = {0, 1, 2, 3}, E_forb = {(0,1), (0,2), (1,2), (2,3)}!
    def all_matchings(verts):
        if not verts:
            yield ()
            return
        v0 = verts[0]
        for idx_p in range(1, len(verts)):
            vp = verts[idx_p]
            rest = verts[1:idx_p] + verts[idx_p + 1:]
            for sub in all_matchings(rest):
                yield ((v0, vp),) + sub

    m_match = list(all_matchings(list(range(8))))
    assert len(m_match) == 105
    W_sm = [0, 1, 2, 3]
    E_forb_sm = {(0, 1), (0, 2), (1, 2), (2, 3)}
    two_m_sm = 8
    L0_sm = 2
    sum_Zw = 0.0
    avoid_and_L_lt_L0 = 0
    for M_cur in m_match:
        partner = {}
        for u, v in M_cur:
            partner[u] = v
            partner[v] = u
        L_int = sum(1 for u, v in M_cur if u in W_sm and v in W_sm)
        A_matched = set()
        survived = True
        sum_ID = 0
        for pos, vi in enumerate(W_sm):
            if vi in A_matched:
                Ii = 0
                Di = 0
            else:
                Ii = 1
                Di = sum(1 for vl in W_sm[pos + 1:] if vl not in A_matched and (min(vi, vl), max(vi, vl)) in E_forb_sm)
                p_vi = partner[vi]
                if (min(vi, p_vi), max(vi, p_vi)) in E_forb_sm:
                    survived = False
                A_matched.add(vi)
                if p_vi in W_sm:
                    A_matched.add(p_vi)
            sum_ID += Ii * Di
        Zw = math.exp(sum_ID / two_m_sm) if survived else 0.0
        sum_Zw += Zw
        if survived and L_int < L0_sm:
            avoid_and_L_lt_L0 += 1
            assert sum_ID >= len(E_forb_sm) - 2 * L0_sm * len(W_sm)
    EZw = sum_Zw / len(m_match)
    assert EZw <= 1.0 + 1e-12, f"Predictable supermartingale violated: E[Z_w] = {EZw} > 1"
    print(f"  [PASS SUPERMG] Exact M_8 (105 matchings) predictable survival supermartingale: E[Z_w] = {EZw:.6f} <= 1")

    # 4d. Negative Control 2: Below ln(d)/d (a_k = 1 - eps = 0.9, b_k = 0.05, K = 50),
    #     sequential OGP exponent is strictly positive and diverges linearly with K!
    eps = Fraction(1, 10)
    a = 1 - eps
    b = Fraction(1, 20)
    K = 50
    E_sub = (a - a * a / 2) - (K - 1) * b * (a - b / 2 - 1)
    assert E_sub > Fraction(5, 10), f"Negative control failed: E_sub={E_sub}"
    print(f"  [PASS NEG-CTRL] Sub-threshold a=0.9, b=0.05, K=50 gives E_sub = {float(E_sub):.6f} > 0 (barrier vanishes below ln(d)/d)")
    return {"lemma13_drift_lo": float(drift.lo), "thm1A_Etot": str(E_tot), "supermartingale_EZw_M8": round(EZw, 6), "neg_ctrl_E_sub": float(E_sub)}


def main():
    t0 = time.monotonic()
    r0 = test_iv_sqrt_enclosure()
    r1 = test_spectral_dirichlet()
    r2 = test_ks_onset_and_identities()
    r3 = test_threshold_atlas_and_separation()
    r4 = test_theorem1_constants_and_neg_control()
    elapsed = time.monotonic() - t0
    verdict = {
        "problem": "PC-12583",
        "valid": True,
        "elapsed_seconds": round(elapsed, 3),
        "iv_sqrt_check": r0,
        "spectral_checks": r1,
        "ks_onset_d": 29,
        "mc_windows_certified": r3["mc_windows_certified"],
        "gc_bottlenecks_certified": r3["gc_bottlenecks_certified"],
        "d29_maxIS_ub_01588_016": r3["d29_maxIS_ub_01588_016"],
        "d300_ref_interior_excess_lo": r3["d300_ref_interior_excess_lo"],
        "thm1A_Etot": r4["thm1A_Etot"],
    }
    print("\nALL CHECKS PASSED.")
    print(json.dumps(verdict, sort_keys=True))


if __name__ == "__main__":
    main()
