#!/usr/bin/env python3
"""Independent rigorous verifier for PC-90465 (hidden gravity inertia).

Certifies:
  1. Cone characterization K and negative control outside K.
  2. Independent quadrature cross-checks of closed-form exponential and
     Gaussian-Laguerre Hankel transforms (orders 0, 2, 4).
  3. Proposition 1 (Certificate A): 4-term single-scale (a=2) purely algebraic
     witness proving V <= 66383/10000 = 6.6383 (5V <= 33.1915) via exact
     rational Sturm's theorem over Q, plus a negative control.
  4. Theorem 1 (Certificate B): 36-term rational Laguerre + exponential witness
     proving V <= 54642673721/10000000000 = 5.4642673721
     (lim N^4 D_N = 5V <= 54642673721/2000000000 = 27.3213368605) via exact
     rational Sturm tail proof on [80, +inf), monotonic Laguerre tail bound,
     and 8th-order Bessel-Taylor outward-rounded mpmath.iv bisection on [1, 80],
     plus a negative control.
  5. Theorem 2 (Certificate C): 8-atom rational radial dual measure proving
     that EVERY 2-point bilinear matrix-autocorrelation kernel in K satisfies
     C_0(W) >= V_dual > 5.153538 (5*V_dual > 25.76769 > 172*pi^4/729), via
     an elementary Bessel-ODE Lyapunov tail bound on [117, +inf) and 4th-order
     Bessel-Taylor outward-rounded mpmath.iv bisection on [0, 117], plus a
     negative control.

Dependencies: Python standard library + mpmath only.
Run under: python3 -B -I -W error verify.py
"""

from __future__ import annotations

import json
import math
import time
from fractions import Fraction
import mpmath as mp
from mpmath import iv


# =============================================================================
# 1. Exact rational polynomial arithmetic and Sturm's theorem over Q
#    Polynomials are lists of Fractions in ASCENDING order: [c0, c1, ..., cd].
# =============================================================================

def poly_trim(p: list[Fraction]) -> list[Fraction]:
    out = list(p)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly_add(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    n = max(len(a), len(b))
    res = [
        (a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0))
        for i in range(n)
    ]
    return poly_trim(res)


def poly_sub(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    n = max(len(a), len(b))
    res = [
        (a[i] if i < len(a) else Fraction(0)) - (b[i] if i < len(b) else Fraction(0))
        for i in range(n)
    ]
    return poly_trim(res)


def poly_mul(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            if bj != 0:
                res[i + j] += ai * bj
    return poly_trim(res)


def poly_scale(a: list[Fraction], s: Fraction) -> list[Fraction]:
    return poly_trim([c * s for c in a])


def poly_deriv(a: list[Fraction]) -> list[Fraction]:
    if len(a) <= 1:
        return [Fraction(0)]
    return poly_trim([Fraction(i) * a[i] for i in range(1, len(a))])


def poly_eval_q(a: list[Fraction], x: Fraction) -> Fraction:
    acc = Fraction(0)
    for c in reversed(a):
        acc = acc * x + c
    return acc


def poly_divmod(a: list[Fraction], b: list[Fraction]) -> tuple[list[Fraction], list[Fraction]]:
    a = poly_trim(a)
    b = poly_trim(b)
    if b == [Fraction(0)]:
        raise ZeroDivisionError("polynomial division by zero")
    da, db = len(a) - 1, len(b) - 1
    if da < db:
        return [Fraction(0)], a
    rem = list(a)
    quot = [Fraction(0)] * (da - db + 1)
    lb = b[-1]
    for i in range(da - db, -1, -1):
        coeff = rem[i + db] / lb
        quot[i] = coeff
        if coeff != 0:
            for j in range(db + 1):
                rem[i + j] -= coeff * b[j]
    return poly_trim(quot), poly_trim(rem)


def poly_gcd(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    a, b = poly_trim(a), poly_trim(b)
    while b != [Fraction(0)]:
        _, r = poly_divmod(a, b)
        a, b = b, r
    lc = a[-1]
    return [c / lc for c in a]


def sturm_count_roots_ray(p: list[Fraction], x0: Fraction) -> int:
    """Exact number of distinct real roots of p in (x0, +inf) via Sturm's theorem."""
    p = poly_trim(p)
    if len(p) <= 1:
        return 0
    dp = poly_deriv(p)
    g = poly_gcd(p, dp)
    p0, _ = poly_divmod(p, g)
    if len(p0) <= 1:
        return 0
    # Normalize each Sturm polynomial to clear denominators/scale by positive integer
    def normalize_pos(q: list[Fraction]) -> list[Fraction]:
        q = poly_trim(q)
        if q == [Fraction(0)]:
            return q
        scale = abs(q[-1])
        return [c / scale for c in q]

    seq = [normalize_pos(p0), normalize_pos(poly_deriv(p0))]
    while len(seq[-1]) > 1:
        _, r = poly_divmod(seq[-2], seq[-1])
        if r == [Fraction(0)]:
            break
        seq.append(normalize_pos(poly_scale(r, Fraction(-1))))

    def sign_changes(vals: list[Fraction]) -> int:
        nz = [1 if v > 0 else -1 for v in vals if v != 0]
        return sum(1 for i in range(len(nz) - 1) if nz[i] * nz[i + 1] < 0)

    vals_x0 = [poly_eval_q(q, x0) for q in seq]
    vals_inf = [q[-1] for q in seq]
    return sign_changes(vals_x0) - sign_changes(vals_inf)


def assert_poly_strictly_positive_on_ray(p: list[Fraction], x0: Fraction) -> None:
    """Certify p(x) > 0 for all x >= x0 using exact Sturm root counting over Q."""
    assert poly_eval_q(p, x0) > 0, f"p({x0}) <= 0"
    assert poly_trim(p)[-1] > 0, "leading coefficient <= 0"
    n_roots = sturm_count_roots_ray(p, x0)
    assert n_roots == 0, f"found {n_roots} real root(s) on ({x0}, +inf)"


# =============================================================================
# 2. Exact rational-function arithmetic in X = sqrt(1 + s^2/a^2)
#    and exact symbolic jet computation of exponential Hankel transforms.
# =============================================================================

class RatPoly:
    """Exact rational function num(X) / den(X) over Q."""

    def __init__(self, num: list[Fraction], den: list[Fraction] | None = None):
        num = poly_trim(num)
        den = [Fraction(1)] if den is None else poly_trim(den)
        if den == [Fraction(0)]:
            raise ZeroDivisionError("RatPoly zero denominator")
        if num == [Fraction(0)]:
            self.num = [Fraction(0)]
            self.den = [Fraction(1)]
        else:
            g = poly_gcd(num, den)
            num, _ = poly_divmod(num, g)
            den, _ = poly_divmod(den, g)
            lc = den[-1]
            self.num = [c / lc for c in num]
            self.den = [c / lc for c in den]

    def __add__(self, other: RatPoly) -> RatPoly:
        return RatPoly(
            poly_add(poly_mul(self.num, other.den), poly_mul(other.num, self.den)),
            poly_mul(self.den, other.den),
        )

    def __sub__(self, other: RatPoly) -> RatPoly:
        return RatPoly(
            poly_sub(poly_mul(self.num, other.den), poly_mul(other.num, self.den)),
            poly_mul(self.den, other.den),
        )

    def __mul__(self, other: RatPoly) -> RatPoly:
        return RatPoly(poly_mul(self.num, other.num), poly_mul(self.den, other.den))

    def __truediv__(self, other: RatPoly) -> RatPoly:
        return RatPoly(poly_mul(self.num, other.den), poly_mul(self.den, other.num))

    def scale(self, c: Fraction) -> RatPoly:
        return RatPoly(poly_scale(self.num, c), self.den)


def exact_exp_hankel_ratpolys(n_max: int) -> tuple[list[RatPoly], list[RatPoly], list[RatPoly]]:
    """Exact normalized Hankel transforms H_0, H_2, H_4 for r^{n-1} e^{-a r} as RatPoly(X).

    Here X = sqrt(1 + (s/a)^2) > 1, so u^2 = (s/a)^2 = X^2 - 1.
    Returns (H0, H2, H4) lists indexed by n = 0..n_max.
    """
    R0 = RatPoly([Fraction(0)])
    R1 = RatPoly([Fraction(1)])
    X_rp = RatPoly([Fraction(0), Fraction(1)])
    X2_rp = RatPoly([Fraction(0), Fraction(0), Fraction(1)])
    u2_rp = RatPoly([Fraction(-1), Fraction(0), Fraction(1)])

    def rjet_mul(A: list[RatPoly], B: list[RatPoly]) -> list[RatPoly]:
        out = [R0] * (n_max + 1)
        for i in range(n_max + 1):
            for j in range(n_max + 1 - i):
                out[i + j] = out[i + j] + (A[i] * B[j])
        return out

    def rjet_inv_sqrt(P: list[RatPoly]) -> list[RatPoly]:
        Q = [R0] * (n_max + 1)
        Q[0] = R1 / X_rp
        for n in range(1, n_max + 1):
            acc = R0
            for k in range(1, n + 1):
                acc = acc + (P[k] * Q[n - k]).scale(Fraction(2 * (n - k) + k))
            Q[n] = (acc / P[0]).scale(Fraction(-1, 2 * n))
        return Q

    def rjet_inv(P: list[RatPoly]) -> list[RatPoly]:
        Q = [R0] * (n_max + 1)
        Q[0] = R1 / P[0]
        for n in range(1, n_max + 1):
            acc = R0
            for k in range(1, n + 1):
                acc = acc + (P[k] * Q[n - k])
            Q[n] = (acc / P[0]).scale(Fraction(-1))
        return Q

    P_jet = [X2_rp, RatPoly([Fraction(-2)]), R1] + [R0] * (n_max - 2)
    invR = rjet_inv_sqrt(P_jet)
    R_jet = rjet_mul(P_jet, invR)
    Rpa = [R_jet[0] + R1, R_jet[1] - R1] + R_jet[2:]
    invRpa = rjet_inv(Rpa)
    invRpa2 = rjet_mul(invRpa, invRpa)
    invRpa4 = rjet_mul(invRpa2, invRpa2)

    H0 = invR
    H2 = [e * u2_rp for e in rjet_mul(invR, invRpa2)]
    H4 = [e * u2_rp * u2_rp for e in rjet_mul(invR, invRpa4)]
    return H0, H2, H4


def ray_coeffs(al: int, be: int) -> tuple[Fraction, Fraction, Fraction]:
    """Return exact (c0, c2, c4) Bessel coefficients for normalized ray D = diag(al, be)."""
    n2 = al * al + be * be
    c0 = Fraction(3 * n2 + 2 * al * be, 8 * n2)
    c2 = Fraction(-(al * al - be * be), 2 * n2)
    c4 = Fraction(n2 - 2 * al * be, 8 * n2)
    return c0, c2, c4


def laguerre_poly_coeffs(n: int, alpha: int) -> list[Fraction]:
    """Exact ascending coefficients of generalized Laguerre polynomial L_n^{(alpha)}(u)."""
    return [
        Fraction((-1) ** j * math.comb(n + alpha, n - j), math.factorial(j))
        for j in range(n + 1)
    ]


# =============================================================================
# 3. Witness data (exact rationals)
# =============================================================================

# Certificate A (Proposition 1): 4-term single-scale (a = 2) algebraic witness.
# Format: (weight_Fraction, n, alpha, beta)
WITNESS_A = [
    (Fraction(173, 10000), 1, 1, 0),
    (Fraction(1062, 1000), 3, 6, 1),
    (Fraction(244, 1000),  4, 6, 1),
    (Fraction(5315, 1000), 6, 6, 1),
]

# Certificate B (Theorem 1): 36-term Laguerre + exponential (a_exp = 4) witness.
# Format: (kind, deg, a_int, alpha, beta, w_num) with exact weight = w_num * 10001 / 10^10.
WITNESS_B_RAW = [
    ("exp", 2, 4, 1, 0, 16379),
    ("exp", 2, 4, 12, 1, 595),
    ("exp", 3, 4, 12, 1, 60069),
    ("exp", 4, 4, 12, 1, 95375),
    ("lag", 27, 2, 9, 2, 890499),
    ("lag", 35, 2, 4, 1, 269322),
    ("lag", 36, 2, 4, 1, 290006),
    ("lag", 44, 2, 7, 2, 118240),
    ("lag", 45, 2, 7, 2, 200072),
    ("lag", 55, 2, 7, 2, 120635),
    ("lag", 30, 4, 6, 1, 230237),
    ("lag", 31, 4, 6, 1, 496808),
    ("lag", 39, 4, 5, 1, 522184),
    ("lag", 46, 4, 5, 1, 131941),
    ("lag", 47, 4, 5, 1, 112244),
    ("lag", 55, 4, 9, 2, 16290),
    ("lag", 2, 8, 1, 0, 9562),
    ("lag", 4, 8, 12, 1, 30026),
    ("lag", 6, 8, 12, 1, 17181),
    ("lag", 7, 8, 12, 1, 52104),
    ("lag", 10, 8, 12, 1, 82323),
    ("lag", 11, 8, 12, 1, 27307),
    ("lag", 14, 8, 12, 1, 99144),
    ("lag", 15, 8, 12, 1, 55315),
    ("lag", 19, 8, 12, 1, 185734),
    ("lag", 24, 8, 8, 1, 210083),
    ("lag", 28, 8, 8, 1, 450),
    ("lag", 29, 8, 8, 1, 211272),
    ("lag", 34, 8, 8, 1, 185356),
    ("lag", 35, 8, 8, 1, 63790),
    ("lag", 40, 8, 8, 1, 143356),
    ("lag", 41, 8, 8, 1, 143909),
    ("lag", 47, 8, 6, 1, 177508),
    ("lag", 48, 8, 6, 1, 73779),
    ("lag", 52, 8, 6, 1, 38778),
    ("lag", 55, 8, 6, 1, 85848),
]
WITNESS_B_SCALE = Fraction(10001, 10**10)

# Certificate C (Theorem 2): 8-atom rational radial dual measure nu = sum nu_m delta(s - s_m).
DUAL_WITNESS = [
    (Fraction(1, 1),     Fraction(24051, 5000)),
    (Fraction(199, 100), Fraction(4389, 1000)),
    (Fraction(149, 50),  Fraction(37079, 10000)),
    (Fraction(397, 100), Fraction(3629, 1250)),
    (Fraction(124, 25),  Fraction(257, 125)),
    (Fraction(119, 20),  Fraction(1287, 1000)),
    (Fraction(347, 50),  Fraction(6549, 10000)),
    (Fraction(793, 100), Fraction(1159, 5000)),
]


# =============================================================================
# 4. Independent checks: cone characterization & numerical Hankel quadrature
# =============================================================================

def verify_cone_and_quadrature() -> dict:
    # (a) Exact cone boundary negative control: (c1, c2, c3, c4) = (1, 1, 0, -3/2)
    # violates |c4| <= c3 + sqrt(c1*c2) = 1. Take A = v v^T, B = w w^T with v=(1,1), w=(1,1):
    c1, c2, c3, c4 = Fraction(1), Fraction(1), Fraction(0), Fraction(-3, 2)
    a11 = a22 = a12 = Fraction(1)
    b11 = b22 = b12 = Fraction(1)
    q_neg = c1 * a11 * b11 + c2 * a22 * b22 + c3 * (a11 * b22 + a22 * b11) + 2 * c4 * a12 * b12
    assert q_neg == Fraction(-1) < 0

    # (b) Verify ray_coeffs algebraic identities for all rays used in A and B:
    for al, be in [(1, 0), (12, 1), (8, 1), (6, 1), (5, 1), (9, 2), (4, 1), (7, 2)]:
        c0, c2, c4 = ray_coeffs(al, be)
        assert c0 - c2 + c4 == Fraction(al * al, al * al + be * be)
        assert c0 + c2 + c4 == Fraction(be * be, al * al + be * be)
        assert c0 + c4 == Fraction(1, 2)
        assert abs(c0) + abs(c2) + abs(c4) <= 1

    # (c) Independent mpmath.quad check of closed-form exponential and Laguerre Hankel transforms
    mp.mp.dps = 30
    H0_rp, H2_rp, H4_rp = exact_exp_hankel_ratpolys(6)

    def eval_rp_mp(rp: RatPoly, x_val: mp.mpf) -> mp.mpf:
        num = mp.mpf(0)
        for c in reversed(rp.num):
            num = num * x_val + mp.mpf(c.numerator) / mp.mpf(c.denominator)
        den = mp.mpf(0)
        for c in reversed(rp.den):
            den = den * x_val + mp.mpf(c.numerator) / mp.mpf(c.denominator)
        return num / den

    max_exp_err = mp.mpf(0)
    a_val, s_val = mp.mpf(2), mp.mpf(3)
    X_val = mp.sqrt(1 + (s_val / a_val) ** 2)
    for n in (1, 2, 4, 6):
        C0 = mp.factorial(n) / (a_val ** (n + 1))
        for nu, H_list in ((0, H0_rp), (2, H2_rp), (4, H4_rp)):
            exact_v = eval_rp_mp(H_list[n], X_val)
            quad_v = mp.quad(lambda r: (r ** n) * mp.exp(-a_val * r) * mp.besselj(nu, s_val * r), [0, mp.inf]) / C0
            err = abs(exact_v - quad_v)
            if err > max_exp_err:
                max_exp_err = err
    assert max_exp_err < mp.mpf("1e-12"), f"exp Hankel quadrature mismatch: {max_exp_err}"

    max_lag_err = mp.mpf(0)
    a_val, s_val = mp.mpf(2), mp.mpf("2.5")
    u_val = s_val * s_val / (4 * a_val)
    for k in (2, 5, 10):
        C0 = mp.factorial(k) / (2 * (a_val ** (k + 1)))
        for nu, alpha, pref in (
            (0, 0, mp.mpf(1)),
            (2, 2, u_val / k),
            (4, 4, (u_val * u_val) / (k * (k - 1))),
        ):
            coeffs = laguerre_poly_coeffs(k - nu // 2, alpha)
            poly_v = mp.mpf(0)
            for c in reversed(coeffs):
                poly_v = poly_v * u_val + mp.mpf(c.numerator) / mp.mpf(c.denominator)
            exact_v = mp.exp(-u_val) * pref * poly_v
            quad_v = mp.quad(lambda r: (r ** (2 * k + 1)) * mp.exp(-a_val * r * r) * mp.besselj(nu, s_val * r), [0, mp.inf]) / C0
            err = abs(exact_v - quad_v)
            if err > max_lag_err:
                max_lag_err = err
    assert max_lag_err < mp.mpf("1e-12"), f"Laguerre Hankel quadrature mismatch: {max_lag_err}"

    return {
        "cone_negative_control_value": str(q_neg),
        "max_exp_hankel_quad_err": float(max_exp_err),
        "max_lag_hankel_quad_err": float(max_lag_err),
    }


# =============================================================================
# 5. Proposition 1 (Certificate A): Exact Sturm certification over Q
# =============================================================================

def verify_certificate_A() -> dict:
    t0 = time.time()
    H0, H2, H4 = exact_exp_hankel_ratpolys(6)

    def build_pos_poly(terms: list[tuple[Fraction, int, int, int]]) -> tuple[list[Fraction], list[Fraction]]:
        Phi = RatPoly([Fraction(0)])
        for w, n, al, be in terms:
            assert w > 0
            c0, c2, c4 = ray_coeffs(al, be)
            Phi = Phi + (H0[n].scale(c0) + H2[n].scale(c2) + H4[n].scale(c4)).scale(w)
        # s^4 = 16 * (X^2 - 1)^2 for a = 2
        u2_sq = RatPoly(poly_mul([Fraction(-1), Fraction(0), Fraction(1)], [Fraction(-1), Fraction(0), Fraction(1)]))
        expr = (Phi * u2_sq.scale(Fraction(16)) + RatPoly([Fraction(1)])).scale(Fraction(-1))
        return expr.num, expr.den

    num_A, den_A = build_pos_poly(WITNESS_A)
    X0 = Fraction(559, 500)
    assert X0 * X0 < Fraction(5, 4)  # guarantees X0 < sqrt(5)/2 = sqrt(1 + 1/4)
    # Check denominator is strictly positive on [X0, +inf)
    assert_poly_strictly_positive_on_ray(den_A, X0)
    # Check numerator is strictly positive on [X0, +inf)
    assert_poly_strictly_positive_on_ray(num_A, X0)

    # Negative control: shrink weight of n=6 term by 2% -> must have a real root on (X0, +inf)
    bad_terms = list(WITNESS_A)
    w_last, n_l, al_l, be_l = bad_terms[-1]
    bad_terms[-1] = (w_last * Fraction(98, 100), n_l, al_l, be_l)
    bad_num, _ = build_pos_poly(bad_terms)
    bad_roots = sturm_count_roots_ray(bad_num, X0)
    assert bad_roots > 0, "negative control for Certificate A failed to detect infeasibility"

    V_A = sum(w for w, _, _, _ in WITNESS_A)
    return {
        "n_terms": len(WITNESS_A),
        "V_upper_exact": str(V_A),
        "V_upper_float": float(V_A),
        "five_V_upper_exact": str(5 * V_A),
        "five_V_upper_float": float(5 * V_A),
        "poly_degree": len(num_A) - 1,
        "sturm_roots_on_ray": 0,
        "negative_control_roots": bad_roots,
        "seconds": round(time.time() - t0, 3),
    }


# =============================================================================
# 6. Theorem 1 (Certificate B): Exact Sturm tail + 8th-order Bessel-Taylor iv
# =============================================================================

def verify_certificate_B() -> dict:
    t0 = time.time()
    iv.dps = 40
    D = 7

    H0_rp, H2_rp, H4_rp = exact_exp_hankel_ratpolys(4)

    def build_witness_B_objects(scale_factor: Fraction):
        lag_polys: dict[int, list[Fraction]] = {}
        M8_per_scale: dict[int, Fraction] = {}
        Phi_exp = RatPoly([Fraction(0)])
        M8_exp_q = Fraction(0)
        V_sum = Fraction(0)

        for kind, deg, a_int, al, be, w_num in WITNESS_B_RAW:
            w_q = Fraction(w_num) * WITNESS_B_SCALE * scale_factor
            assert w_q > 0
            V_sum += w_q
            c0, c2, c4 = ray_coeffs(al, be)
            if kind == "exp":
                assert a_int == 4
                Phi_exp = Phi_exp + (H0_rp[deg].scale(c0) + H2_rp[deg].scale(c2) + H4_rp[deg].scale(c4)).scale(w_q)
                fac8 = math.factorial(deg + 8) // math.factorial(deg)
                M8_exp_q += w_q * (abs(c0) + abs(c2) + abs(c4)) * Fraction(fac8, a_int**8)
            else:
                fac4 = (deg + 4) * (deg + 3) * (deg + 2) * (deg + 1)
                M8_per_scale[a_int] = (
                    M8_per_scale.get(a_int, Fraction(0))
                    + w_q * (abs(c0) + abs(c2) + abs(c4)) * Fraction(fac4, a_int**4)
                )
                if a_int not in lag_polys:
                    lag_polys[a_int] = [Fraction(0)] * (deg + 1)
                if len(lag_polys[a_int]) < deg + 1:
                    lag_polys[a_int].extend([Fraction(0)] * (deg + 1 - len(lag_polys[a_int])))
                p0 = laguerre_poly_coeffs(deg, 0)
                p2 = laguerre_poly_coeffs(deg - 1, 2)
                p4 = laguerre_poly_coeffs(deg - 2, 4)
                for j, val in enumerate(p0):
                    lag_polys[a_int][j] += w_q * c0 * val
                for j, val in enumerate(p2):
                    lag_polys[a_int][j + 1] += w_q * c2 * val / deg
                for j, val in enumerate(p4):
                    lag_polys[a_int][j + 2] += w_q * c4 * val / (deg * (deg - 1))
        return V_sum, Phi_exp, M8_exp_q, lag_polys, M8_per_scale

    V_B, Phi_exp, M8_exp_q, lag_polys, M8_per_scale = build_witness_B_objects(Fraction(1))

    # --- Part B1: Exact Sturm tail proof for ALL s >= S0 = 80 ---
    S0 = 80
    X0_tail = Fraction(20, 1)
    assert X0_tail * X0_tail < 1 + Fraction(S0 * S0, 16)  # 400 < 401
    u2_sq = RatPoly(poly_mul([Fraction(-1), Fraction(0), Fraction(1)], [Fraction(-1), Fraction(0), Fraction(1)]))
    # Verify -(256*(X^2 - 1)^2 * Phi_exp(X) + 1001/1000) > 0 for ALL X >= 20
    tail_expr = (Phi_exp * u2_sq.scale(Fraction(256)) + RatPoly([Fraction(1001, 1000)])).scale(Fraction(-1))
    assert_poly_strictly_positive_on_ray(tail_expr.den, X0_tail)
    assert_poly_strictly_positive_on_ray(tail_expr.num, X0_tail)

    def iv_from_q(q: Fraction) -> iv.mpf:
        return iv.mpf(q.numerator) / iv.mpf(q.denominator)

    def horner_scalar(c_desc: list[iv.mpf], x: iv.mpf) -> iv.mpf:
        acc = c_desc[0]
        for c in c_desc[1:]:
            acc = acc * x + c
        return acc

    # --- Part B2: Monotonic Laguerre tail bound for ALL s >= S0 = 80 ---
    lag_iv = {}
    lag_tail_bound = iv.mpf(0)
    for a_int, coeffs in lag_polys.items():
        a_iv = iv.mpf(a_int)
        f0_d = [iv_from_q(c) for c in reversed(coeffs)]
        f0_abs = [abs(c) for c in f0_d]
        d = len(coeffs) - 1
        u_min = iv.mpf(S0 * S0) / (iv.mpf(4) * a_iv)
        assert float(u_min.a) > d + 2
        lag_tail_bound += iv.mpf(16 * a_int * a_int) * (u_min * u_min) * horner_scalar(f0_abs, u_min) * iv.exp(-u_min)
        lag_iv[a_int] = (a_iv, f0_d, f0_abs, iv_from_q(M8_per_scale[a_int]), d)
    assert float(lag_tail_bound.b) < 1e-3, f"Laguerre tail too large: {lag_tail_bound}"

    # --- Part B3: 8th-order Bessel-Taylor mpmath.iv certification on [1, S0] ---
    def iv_jet_mul(A: list[iv.mpf], B: list[iv.mpf]) -> list[iv.mpf]:
        out = [iv.mpf(0)] * (D + 1)
        for i in range(D + 1):
            ai = A[i]
            for j in range(D + 1 - i):
                out[i + j] += ai * B[j]
        return out

    def iv_jet_horner(c_desc: list[iv.mpf], X_jet: list[iv.mpf]) -> list[iv.mpf]:
        acc = [iv.mpf(0)] * (D + 1)
        acc[0] = c_desc[0]
        for c in c_desc[1:]:
            acc = iv_jet_mul(acc, X_jet)
            acc[0] += c
        return acc

    def iv_jet_exp(U_jet: list[iv.mpf]) -> list[iv.mpf]:
        E = [iv.mpf(0)] * (D + 1)
        E[0] = iv.exp(U_jet[0])
        for n in range(1, D + 1):
            acc = iv.mpf(0)
            for k in range(1, n + 1):
                acc += iv.mpf(k) * U_jet[k] * E[n - k]
            E[n] = acc / iv.mpf(n)
        return E

    def iv_jet_inv(P: list[iv.mpf]) -> list[iv.mpf]:
        Q = [iv.mpf(0)] * (D + 1)
        Q[0] = iv.mpf(1) / P[0]
        for n in range(1, D + 1):
            acc = iv.mpf(0)
            for k in range(1, n + 1):
                acc += P[k] * Q[n - k]
            Q[n] = -acc / P[0]
        return Q

    def iv_jet_inv_sqrt(P: list[iv.mpf]) -> list[iv.mpf]:
        Q = [iv.mpf(0)] * (D + 1)
        Q[0] = iv.mpf(1) / iv.sqrt(P[0])
        for n in range(1, D + 1):
            acc = iv.mpf(0)
            for k in range(1, n + 1):
                acc += iv.mpf(2 * (n - k) + k) * P[k] * Q[n - k]
            Q[n] = -acc / (iv.mpf(2 * n) * P[0])
        return Q

    pe_n_iv = [iv_from_q(c) for c in reversed(Phi_exp.num)]
    pe_d_iv = [iv_from_q(c) for c in reversed(Phi_exp.den)]
    M8_exp_iv = iv_from_q(M8_exp_q)
    FAC8 = iv.mpf(math.factorial(8))
    S4_DERIV8 = iv.mpf(math.factorial(11) // math.factorial(3))

    def eval_G_taylor8(s_lo: mp.mpf, s_hi: mp.mpf, phi_scale: iv.mpf = iv.mpf(1)) -> iv.mpf:
        s_m = iv.mpf((s_lo + s_hi) / 2)
        delta = (s_hi - s_lo) / 2
        P_x = [iv.mpf(0)] * (D + 1)
        P_x[0] = iv.mpf(1) + (s_m * s_m) / iv.mpf(16)
        P_x[1] = s_m / iv.mpf(8)
        P_x[2] = iv.mpf(1) / iv.mpf(16)
        X_jet = iv_jet_mul(P_x, iv_jet_inv_sqrt(P_x))
        G_jet = iv_jet_mul(iv_jet_horner(pe_n_iv, X_jet), iv_jet_inv(iv_jet_horner(pe_d_iv, X_jet)))
        if phi_scale != iv.mpf(1):
            G_jet = [c * phi_scale for c in G_jet]
        M8_tot = M8_exp_iv * phi_scale + S4_DERIV8 / (iv.mpf(s_lo) ** 12)
        extra_rem = iv.mpf(0)

        for a_int, (a_iv, f0_d, f0_abs, m8_iv, d) in lag_iv.items():
            u_lo = iv.mpf(s_lo * s_lo) / (iv.mpf(4) * a_iv)
            if float(u_lo.a) >= 150.0 and float(u_lo.a) > d:
                mag = (horner_scalar(f0_abs, iv.mpf(u_lo.a)) * iv.exp(-iv.mpf(u_lo.a)) * phi_scale).b
                extra_rem += mag
            else:
                U_jet = [iv.mpf(0)] * (D + 1)
                U_jet[0] = (s_m * s_m) / (iv.mpf(4) * a_iv)
                U_jet[1] = s_m / (iv.mpf(2) * a_iv)
                U_jet[2] = iv.mpf(1) / (iv.mpf(4) * a_iv)
                exp_jet = iv_jet_exp([-c for c in U_jet])
                term_jet = iv_jet_mul(exp_jet, iv_jet_horner(f0_d, U_jet))
                for j in range(D + 1):
                    G_jet[j] += term_jet[j] * phi_scale
                M8_tot += m8_iv * phi_scale

        # Add (s_m + h)^{-4} jet
        inv_sm = iv.mpf(1) / s_m
        p_inv = inv_sm ** 4
        for j in range(D + 1):
            G_jet[j] += iv.mpf((-1) ** j * math.comb(j + 3, 3)) * p_inv
            p_inv *= inv_sm

        res = G_jet[0]
        dp = delta
        for j in range(1, D + 1):
            res += G_jet[j] * (iv.mpf([-dp, dp]) if j % 2 == 1 else iv.mpf([0, dp]))
            dp *= delta
        rem8 = (M8_tot * iv.mpf(dp) / FAC8).b + extra_rem
        return res + iv.mpf([-rem8, rem8])

    pts = (
        [mp.mpf(1) + mp.mpf(i) / 5 for i in range(0, 70)]
        + [mp.mpf(15) + mp.mpf(i) / 2 for i in range(0, 110)]
        + [mp.mpf(70) + mp.mpf(i) for i in range(0, 11)]
    )
    pts = sorted(set(p for p in pts if p <= S0))
    stack = [(pts[i], pts[i + 1]) for i in range(len(pts) - 1)]
    n_evals = 0
    max_scaled_upper = -1e9
    while stack:
        lo, hi = stack.pop()
        val = eval_G_taylor8(lo, hi)
        n_evals += 1
        if val.b < 0:
            sc = float(val.b) * (float(lo) ** 4)
            if sc > max_scaled_upper:
                max_scaled_upper = sc
        else:
            assert float(val.a) <= 0, f"Certificate B violated on [{lo}, {hi}]: {val}"
            mid = (lo + hi) / 2
            assert float(hi - lo) > 1e-10, f"Certificate B bisection limit on [{lo}, {hi}]: {val}"
            stack.append((mid, hi))
            stack.append((lo, mid))

    # Negative control: scaling witness B down by 99/100 must violate G(1) < 0 strictly!
    neg_val = eval_G_taylor8(mp.mpf(1), mp.mpf("1.0001"), phi_scale=iv.mpf(99) / iv.mpf(100))
    assert float(neg_val.a) > 0, f"Negative control for Certificate B failed: {neg_val}"

    return {
        "n_terms": len(WITNESS_B_RAW),
        "V_upper_exact": str(V_B),
        "V_upper_float": float(V_B),
        "five_V_upper_exact": str(5 * V_B),
        "five_V_upper_float": float(5 * V_B),
        "tail_S0": S0,
        "lag_tail_bound": float(lag_tail_bound.b),
        "interval_evals": n_evals,
        "max_certified_s4Phi_plus_1": max_scaled_upper,
        "negative_control_lower_at_1": float(neg_val.a),
        "seconds": round(time.time() - t0, 3),
    }


# =============================================================================
# 7. Theorem 2 (Certificate C): Dual barrier via Lyapunov tail + Bessel-Taylor iv
# =============================================================================

def verify_certificate_C() -> dict:
    t0 = time.time()
    iv.dps = 25

    M_HANK = 6
    HANK_A: dict[int, list[iv.mpf]] = {}
    for nu in range(6):
        a = [iv.mpf(1)]
        for r in range(1, 2 * M_HANK + 2):
            a.append(a[-1] * iv.mpf(4 * nu * nu - (2 * r - 1) ** 2) / iv.mpf(8 * r))
        HANK_A[nu] = a

    def iv_besselj_single(nu: int, z_iv: iv.mpf) -> iv.mpf:
        z_hi = float(z_iv.b)
        if z_hi <= 22.0:
            hz = z_iv / 2
            hz2 = hz * hz
            term = (hz ** nu) / iv.mpf(math.factorial(nu))
            acc = term
            k = 0
            while True:
                k += 1
                term = -term * hz2 / iv.mpf(k * (k + nu))
                acc += term
                if k > z_hi + 10:
                    ratio_hi = (z_hi * z_hi / 4.0) / ((k + 1) * (k + 1 + nu))
                    tmag = max(abs(term.a), abs(term.b))
                    if ratio_hi < 0.5 and float(tmag) < 1e-14:
                        err = tmag * 2
                        return acc + iv.mpf([-err, err])
        else:
            a = HANK_A[nu]
            inv_z = iv.mpf(1) / z_iv
            inv_z2 = inv_z * inv_z
            P = iv.mpf(0)
            Q = iv.mpf(0)
            p_pow = iv.mpf(1)
            q_pow = inv_z
            for k in range(M_HANK):
                sgn = iv.mpf(1 if k % 2 == 0 else -1)
                P += sgn * a[2 * k] * p_pow
                Q += sgn * a[2 * k + 1] * q_pow
                p_pow *= inv_z2
                q_pow *= inv_z2
            rem_P = (abs(a[2 * M_HANK]) * p_pow).b
            rem_Q = (abs(a[2 * M_HANK + 1]) * q_pow).b
            P += iv.mpf([-rem_P, rem_P])
            Q += iv.mpf([-rem_Q, rem_Q])
            chi = z_iv - iv.pi * iv.mpf(2 * nu + 1) / iv.mpf(4)
            pref = iv.sqrt(iv.mpf(2) / (iv.pi * z_iv))
            return pref * (P * iv.cos(chi) - Q * iv.sin(chi))

    def iv_besselj_0_to_7(z_iv: iv.mpf) -> list[iv.mpf]:
        if float(z_iv.a) >= 10.0:
            J = [iv_besselj_single(0, z_iv), iv_besselj_single(1, z_iv)]
            inv_z = iv.mpf(1) / z_iv
            for n in range(1, 7):
                J.append(iv.mpf(2 * n) * inv_z * J[-1] - J[-2])
            return J
        return [iv_besselj_single(m, z_iv) for m in range(8)]

    # Cross-check iv_besselj_single against mp.besselj
    mp.mp.dps = 35
    for nu in (0, 1, 2, 4):
        for zv in (0.0, 5.0, 21.9, 22.1, 100.0):
            encl = iv_besselj_single(nu, iv.mpf(zv))
            ref = mp.besselj(nu, mp.mpf(zv))
            assert encl.a <= ref <= encl.b

    # Exact Bessel-ODE Lyapunov constants at z0 = 25
    def lyapunov_C(nu: int, z0: int) -> iv.mpf:
        z = iv.mpf(z0)
        jz = iv_besselj_single(nu, z)
        jpz = -iv_besselj_single(1, z) if nu == 0 else (iv_besselj_single(nu - 1, z) - iv_besselj_single(nu + 1, z)) / 2
        sz = iv.sqrt(z)
        y = sz * jz
        yp = jz / (2 * sz) + sz * jpz
        if nu == 0:
            E = (1 + iv.mpf(1) / (4 * z * z)) * y * y + yp * yp
        else:
            E = y * y + (yp * yp) / (1 - (iv.mpf(nu * nu) - iv.mpf(1) / 4) / (z * z))
        return iv.sqrt(E)

    C0 = lyapunov_C(0, 25)
    C2 = lyapunov_C(2, 25)
    C4 = lyapunov_C(4, 25)
    C_max = max(C0.b, C2.b, C4.b)

    for sv, nv in DUAL_WITNESS:
        assert sv >= 1 and nv > 0
    V_dual = sum(nv / (sv ** 4) for sv, nv in DUAL_WITNESS)

    s_iv_list = [iv.mpf(sv.numerator) / iv.mpf(sv.denominator) for sv, _ in DUAL_WITNESS]
    n_iv_list = [iv.mpf(nv.numerator) / iv.mpf(nv.denominator) for _, nv in DUAL_WITNESS]
    S_inv_sqrt = sum(nv / iv.sqrt(sv) for nv, sv in zip(n_iv_list, s_iv_list))
    R0 = int(math.ceil(float((iv.mpf(C_max) * S_inv_sqrt).b) ** 2)) + 2
    assert R0 >= 25
    # Verify tail inequality C_max * S_inv_sqrt / sqrt(R0) < 1 strictly in iv
    tail_ratio = iv.mpf(C_max) * S_inv_sqrt / iv.sqrt(iv.mpf(R0))
    assert float(tail_ratio.b) < 1.0

    M4_dual = sum(nv * (sv ** 4) for nv, sv in zip(n_iv_list, s_iv_list))

    DERIV_WEIGHTS: dict[tuple[int, int], list[tuple[int, iv.mpf]]] = {}
    for nu_t in (0, 2, 4):
        for k in range(4):
            w_map: dict[int, int] = {}
            for j in range(k + 1):
                idx = nu_t - k + 2 * j
                sgn = 1 if j % 2 == 0 else -1
                if idx < 0:
                    if (-idx) % 2 == 1:
                        sgn = -sgn
                    idx = -idx
                w_map[idx] = w_map.get(idx, 0) + sgn * math.comb(k, j)
            DERIV_WEIGHTS[(nu_t, k)] = [(idx, iv.mpf(c) / iv.mpf(2 ** k)) for idx, c in w_map.items() if c != 0]

    def eval_dual_slack_iv(r_lo: mp.mpf, r_hi: mp.mpf, nu_scale: iv.mpf = iv.mpf(1)) -> tuple[iv.mpf, iv.mpf]:
        r_m = iv.mpf((r_lo + r_hi) / 2)
        delta = (r_hi - r_lo) / 2
        dr1 = iv.mpf([-delta, delta])
        dr2 = iv.mpf([0, delta * delta])
        dr3 = iv.mpf([-(delta ** 3), delta ** 3])
        rem4 = (M4_dual * nu_scale * iv.mpf(delta ** 4) / iv.mpf(24)).b
        rem_iv = iv.mpf([-rem4, rem4])

        A = {0: [iv.mpf(0)] * 4, 2: [iv.mpf(0)] * 4, 4: [iv.mpf(0)] * 4}
        for sv, nv in zip(s_iv_list, n_iv_list):
            J_vals = iv_besselj_0_to_7(sv * r_m)
            spow = nv * nu_scale
            for k in range(4):
                for nu_t in (0, 2, 4):
                    acc = iv.mpf(0)
                    for idx, wt in DERIV_WEIGHTS[(nu_t, k)]:
                        acc += wt * J_vals[idx]
                    A[nu_t][k] += spow * acc
                spow *= sv

        A0_iv = A[0][0] + A[0][1] * dr1 + (A[0][2] / 2) * dr2 + (A[0][3] / 6) * dr3 + rem_iv
        A2_iv = A[2][0] + A[2][1] * dr1 + (A[2][2] / 2) * dr2 + (A[2][3] / 6) * dr3 + rem_iv
        A4_iv = A[4][0] + A[4][1] * dr1 + (A[4][2] / 2) * dr2 + (A[4][3] / 6) * dr3 + rem_iv

        sl_c = iv.mpf(1) + iv.mpf(3) / 8 * A0_iv + iv.mpf(1) / 8 * A4_iv - iv.sqrt((A2_iv / 2) ** 2 + ((A0_iv - A4_iv) / 8) ** 2)
        sl_r = iv.mpf(1) + (A0_iv - A4_iv) / 4
        return sl_c, sl_r

    pts = [mp.mpf(i) / 12 for i in range(0, 300)] + [mp.mpf(25) + mp.mpf(i) / 8 for i in range(0, (R0 - 25) * 8 + 1)]
    stack = [(pts[i], pts[i + 1]) for i in range(len(pts) - 1)]
    n_evals = 0
    min_c = 1e9
    min_r = 1e9
    while stack:
        lo, hi = stack.pop()
        sc, sr = eval_dual_slack_iv(lo, hi)
        n_evals += 1
        if sc.a > 0 and sr.a > 0:
            min_c = min(min_c, float(sc.a))
            min_r = min(min_r, float(sr.a))
        else:
            assert float(sc.b) >= 0 and float(sr.b) >= 0, f"Dual witness violated on [{lo}, {hi}]: sc={sc}, sr={sr}"
            mid = (lo + hi) / 2
            assert float(hi - lo) > 1e-8, f"Dual bisection limit on [{lo}, {hi}]: sc={sc}, sr={sr}"
            stack.append((mid, hi))
            stack.append((lo, mid))

    # Negative control: scaling dual weights up by 105/100 must violate circle slack!
    found_neg = False
    for r_probe in (mp.mpf("2.8"), mp.mpf("3.1"), mp.mpf("3.5"), mp.mpf("4.0")):
        sc_bad, _ = eval_dual_slack_iv(r_probe, r_probe + mp.mpf("0.01"), nu_scale=iv.mpf(105) / iv.mpf(100))
        if float(sc_bad.b) < 0:
            found_neg = True
            neg_val = float(sc_bad.b)
            break
    assert found_neg, "Negative control for Certificate C failed to detect violation"

    return {
        "n_atoms": len(DUAL_WITNESS),
        "V_dual_float": float(V_dual),
        "five_V_dual_float": float(5 * V_dual),
        "lyapunov_C_max": float(C_max),
        "tail_R0": R0,
        "tail_ratio_upper": float(tail_ratio.b),
        "interval_evals": n_evals,
        "min_certified_circle_slack": min_c,
        "min_certified_Rplus_slack": min_r,
        "negative_control_upper": neg_val,
        "seconds": round(time.time() - t0, 3),
    }


def main() -> None:
    t_all = time.time()
    print("=== PC-90465 Independent Rigorous Verification ===")

    res_cq = verify_cone_and_quadrature()
    print(f"[PASS] Cone K negative control = {res_cq['cone_negative_control_value']}; "
          f"Hankel quad errs: exp={res_cq['max_exp_hankel_quad_err']:.2e}, lag={res_cq['max_lag_hankel_quad_err']:.2e}")

    res_A = verify_certificate_A()
    print(f"[PASS] Proposition 1 (Certificate A, {res_A['n_terms']} terms, exact Sturm over Q, deg {res_A['poly_degree']}): "
          f"V <= {res_A['V_upper_exact']} = {res_A['V_upper_float']:.6f}, "
          f"5V <= {res_A['five_V_upper_exact']} = {res_A['five_V_upper_float']:.6f} "
          f"(neg-ctrl roots={res_A['negative_control_roots']}, {res_A['seconds']}s)")

    res_B = verify_certificate_B()
    print(f"[PASS] Theorem 1 (Certificate B, {res_B['n_terms']} terms, Sturm tail s>={res_B['tail_S0']} + 8th-order iv): "
          f"V <= {res_B['V_upper_exact']} = {res_B['V_upper_float']:.10f}, "
          f"5V <= {res_B['five_V_upper_exact']} = {res_B['five_V_upper_float']:.10f} "
          f"(evals={res_B['interval_evals']}, max(s^4 Phi+1)<={res_B['max_certified_s4Phi_plus_1']:.3e}, {res_B['seconds']}s)")

    res_C = verify_certificate_C()
    print(f"[PASS] Theorem 2 (Certificate C, {res_C['n_atoms']} atoms, Lyapunov tail r>={res_C['tail_R0']} + 4th-order iv): "
          f"V_2pt >= {res_C['V_dual_float']:.10f}, 5*V_2pt >= {res_C['five_V_dual_float']:.10f} "
          f"(evals={res_C['interval_evals']}, min_circle_slack>={res_C['min_certified_circle_slack']:.3e}, {res_C['seconds']}s)")

    # Exact comparison summary using high-precision pi^4
    mp.mp.dps = 30
    V_tri = mp.mpf(172) * (mp.pi ** 4) / mp.mpf(3645)
    five_V_tri = 5 * V_tri
    V_prev = Fraction(208, 21)
    five_V_prev = 5 * V_prev
    V_new = Fraction(res_B["V_upper_exact"])
    five_V_new = 5 * V_new
    gap_prev = float(mp.mpf(five_V_prev.numerator) / mp.mpf(five_V_prev.denominator) - five_V_tri)
    gap_new = float(mp.mpf(five_V_new.numerator) / mp.mpf(five_V_new.denominator) - five_V_tri)
    gap_reduction_pct = 100.0 * (1.0 - gap_new / gap_prev)

    assert float(V_new) < float(V_prev)
    assert res_C["V_dual_float"] > float(V_tri)
    assert res_C["V_dual_float"] < float(V_new)

    print(f"[SUMMARY] 5*V_tri = {float(five_V_tri):.10f}, prev upper = {float(five_V_prev):.10f}, "
          f"new certified upper = {float(five_V_new):.10f} (gap cut by {gap_reduction_pct:.2f}%), "
          f"2-pt LP barrier >= {res_C['five_V_dual_float']:.10f}")

    summary = {
        "problem": "PC-90465",
        "status": "PASS",
        "proposition_1_V_upper": res_A["V_upper_exact"],
        "proposition_1_5V_upper": res_A["five_V_upper_exact"],
        "theorem_1_V_upper": res_B["V_upper_exact"],
        "theorem_1_5V_upper": res_B["five_V_upper_exact"],
        "theorem_2_V_2pt_lower": round(res_C["V_dual_float"], 10),
        "theorem_2_5V_2pt_lower": round(res_C["five_V_dual_float"], 10),
        "V_tri_ref": round(float(V_tri), 10),
        "five_V_tri_ref": round(float(five_V_tri), 10),
        "prev_5V_upper": str(five_V_prev),
        "gap_reduction_percent": round(gap_reduction_pct, 2),
        "negative_controls_passed": True,
        "total_seconds": round(time.time() - t_all, 3),
    }
    print("VERIFIER_JSON=" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
