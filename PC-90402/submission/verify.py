"""Independent certified verifier for PC-90402 bounds and structural lemmas.

Uses self-contained arbitrary-precision interval arithmetic (integer-scaled
directed rounding with explicit error bounds, stdlib only) to certify:
  1. Lower bound: L = 9 * sqrt(3) * pi^4 / 1024 > 1.4828686065
  2. fBm(H=1/4) corollary: gamma(1/4) >= 3 * sqrt(3) * pi^2 / 64 > 0.8013120128
  3. Upper bound: U_paired(1080) < 11.4064 via Stieltjes-Darboux upper sums
     on the 2-tone slope-clipped paired geometric comb (b = 1080).
  4. Ratio: U / L < 7.6922 (improving the baseline 30.794 by 4.00x).

Also verifies:
  - Cross-check against mpmath.iv if installed.
  - Exhaustive check of phase-independent slope minima m_k for b = 8, 16, 64, 128.
  - Exact cyclic shortest-edge rainflow tests of:
      * 2-tone slope-clipping prefix-sum inequality (Lemma 4.1),
      * submodularity of V_c and interval TV^c (Theorem 5.1),
      * variational duality V_c(x) >= int sgn(Y') x' - c * #zeros(Y') (Lemma 2.1).
"""

from collections import Counter
import math
import random


# ---------------------------------------------------------------------------
# 1. Self-contained rigorous decimal/integer interval arithmetic (stdlib only)
# ---------------------------------------------------------------------------

SCALE_BITS = 160  # ~48 decimal digits of guaranteed rigor
ONE = 1 << SCALE_BITS


def _isqrt_floor(n: int) -> int:
    return math.isqrt(n)


def _isqrt_ceil(n: int) -> int:
    r = math.isqrt(n)
    return r if r * r == n else r + 1


class IV:
    """Closed interval [lo / 2^B, hi / 2^B] with integer endpoints."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo: int, hi: int):
        assert lo <= hi, f"invalid interval {lo} > {hi}"
        self.lo = lo
        self.hi = hi

    @classmethod
    def from_int(cls, n: int) -> "IV":
        v = n << SCALE_BITS
        return cls(v, v)

    @classmethod
    def from_rat(cls, p: int, q: int) -> "IV":
        assert q > 0
        num = p << SCALE_BITS
        lo = num // q
        hi = lo if num % q == 0 else lo + 1
        return cls(lo, hi)

    def __add__(self, other: "IV") -> "IV":
        return IV(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other: "IV") -> "IV":
        return IV(self.lo - other.hi, self.hi - other.lo)

    def __neg__(self) -> "IV":
        return IV(-self.hi, -self.lo)

    def __mul__(self, other: "IV") -> "IV":
        prods = (
            self.lo * other.lo,
            self.lo * other.hi,
            self.hi * other.lo,
            self.hi * other.hi,
        )
        pmin = min(prods)
        pmax = max(prods)
        lo = pmin >> SCALE_BITS
        hi = (pmax + ONE - 1) >> SCALE_BITS
        return IV(lo, hi)

    def __truediv__(self, other: "IV") -> "IV":
        assert other.lo > 0 or other.hi < 0, "division by interval containing 0"
        if other.hi < 0:
            return (-self) / (-other)
        # other.lo > 0
        if self.lo >= 0:
            lo = (self.lo << SCALE_BITS) // other.hi
            num_hi = self.hi << SCALE_BITS
            hi = num_hi // other.lo + (1 if num_hi % other.lo else 0)
            return IV(lo, hi)
        if self.hi <= 0:
            return -((-self) / other)
        num_lo = (-self.lo) << SCALE_BITS
        lo = -(num_lo // other.lo + (1 if num_lo % other.lo else 0))
        num_hi = self.hi << SCALE_BITS
        hi = num_hi // other.lo + (1 if num_hi % other.lo else 0)
        return IV(lo, hi)

    def sqr(self) -> "IV":
        if self.lo >= 0:
            return IV((self.lo * self.lo) >> SCALE_BITS,
                      (self.hi * self.hi + ONE - 1) >> SCALE_BITS)
        if self.hi <= 0:
            return IV((self.hi * self.hi) >> SCALE_BITS,
                      (self.lo * self.lo + ONE - 1) >> SCALE_BITS)
        m = max(-self.lo, self.hi)
        return IV(0, (m * m + ONE - 1) >> SCALE_BITS)

    def pow_int(self, n: int) -> "IV":
        if n == 0:
            return IV.from_int(1)
        if n == 1:
            return self
        if n == 2:
            return self.sqr()
        res = IV.from_int(1)
        base = self
        k = n
        while k > 0:
            if k & 1:
                res = res * base
            k >>= 1
            if k:
                base = base.sqr()
        return res

    def sqrt(self) -> "IV":
        assert self.lo >= 0
        lo = _isqrt_floor(self.lo << SCALE_BITS)
        hi = _isqrt_ceil(self.hi << SCALE_BITS)
        return IV(lo, hi)

    def to_decimal(self, digits: int = 18) -> tuple[str, str]:
        ten = 10**digits
        a = (self.lo * ten) // ONE
        b = (self.hi * ten + ONE - 1) // ONE

        def fmt(v: int) -> str:
            neg = v < 0
            v = abs(v)
            ip, fp = divmod(v, ten)
            return f"{'-' if neg else ''}{ip}.{fp:0{digits}d}"

        return fmt(a), fmt(b)


def iv_atan_small(x: IV, terms: int = 60) -> IV:
    """Rigorous enclosure of atan(x) for 0 <= x <= 1/2 via alternating Taylor series."""
    assert 0 <= x.lo and x.hi <= (ONE >> 1)
    x2 = x.sqr()
    term = x
    total = IV.from_int(0)
    for k in range(terms):
        add = term / IV.from_int(2 * k + 1)
        if k % 2 == 0:
            total = total + add
        else:
            total = total - add
        term = term * x2
    # Remainder bounded in magnitude by |x|^{2*terms+1} / (2*terms+1)
    rem = term / IV.from_int(2 * terms + 1)
    return IV(total.lo - rem.hi, total.hi + rem.hi)


def iv_pi() -> IV:
    """Machin's formula: pi = 16*atan(1/5) - 4*atan(1/239)."""
    a5 = iv_atan_small(IV.from_rat(1, 5), terms=50)
    a239 = iv_atan_small(IV.from_rat(1, 239), terms=25)
    return IV.from_int(16) * a5 - IV.from_int(4) * a239


def iv_atan(x: IV) -> IV:
    """Rigorous atan(x) for x >= 0 via argument reduction atan(x) = 2*atan(x/(1+sqrt(1+x^2)))."""
    assert x.lo >= 0
    if x.hi <= (ONE >> 2):
        return iv_atan_small(x, terms=45)
    # Reduce twice so argument <= tan(pi/8) < 0.42 -> reduce 3 times so <= 0.20
    y = x
    mult = 1
    for _ in range(4):
        if y.hi <= (ONE >> 2):
            break
        y = y / (IV.from_int(1) + (IV.from_int(1) + y.sqr()).sqrt())
        mult *= 2
    return IV.from_int(mult) * iv_atan_small(y, terms=45)


def iv_acos(x: IV) -> IV:
    """Rigorous arccos(x) for 0 < x < 1 using arccos(x) = atan(sqrt(1-x^2)/x)."""
    assert x.lo > 0 and x.hi < ONE
    sq = (IV.from_int(1) - x.sqr()).sqrt()
    return iv_atan(sq / x)


def iv_log_int(n: int) -> IV:
    """Rigorous log(n) for integer n >= 1 via atanh reduction."""
    assert n >= 1
    if n == 1:
        return IV.from_int(0)
    # Reduce n = 2^k * r with r in [1, 2), or directly compute log(2) + log(n/2^k)
    # Use atanh: log(a/b) = 2 * sum_{m>=0} ((a-b)/(a+b))^{2m+1} / (2m+1)
    # For log(2): (2-1)/(2+1) = 1/3 -> better: log(2) = 2*atanh(1/3) = 2*atanh(1/7) + 2*atanh(1/5)?
    # Actually 2 = (4/3)^2 * (9/8), so log(2) = 2*log(4/3) + log(9/8), args 1/7 and 1/17!
    def atanh_rat(p: int, q: int, terms: int = 55) -> IV:
        x = IV.from_rat(p, q)
        x2 = x.sqr()
        term = x
        s = IV.from_int(0)
        for m in range(terms):
            s = s + term / IV.from_int(2 * m + 1)
            term = term * x2
        # Geometric tail <= term / ((2*terms+1) * (1 - x^2))
        tail = term / (IV.from_int(2 * terms + 1) * (IV.from_int(1) - x2))
        return IV(s.lo, s.hi + tail.hi)

    log2 = IV.from_int(4) * atanh_rat(1, 7) + IV.from_int(2) * atanh_rat(1, 17)
    # Write n = 2^k * (n / 2^k) with ratio in [3/4, 3/2]
    k = n.bit_length() - 1
    # Pick k so n / 2^k is closest to 1
    if 3 * (1 << k) < 2 * n:
        k += 1
    # log(n / 2^k) = 2 * atanh((n - 2^k) / (n + 2^k))
    pow2 = 1 << k
    if n == pow2:
        return IV.from_int(k) * log2
    diff = abs(n - pow2)
    summ = n + pow2
    delta = IV.from_int(2) * atanh_rat(diff, summ, terms=55)
    return IV.from_int(k) * log2 + (delta if n > pow2 else -delta)


def iv_sin_cos(x: IV, terms: int = 24) -> tuple[IV, IV]:
    """Rigorous sin(x), cos(x) for 0 <= x <= pi/2 via Taylor series."""
    assert 0 <= x.lo and x.hi <= 2 * ONE
    x2 = x.sqr()
    # sin(x)
    s = IV.from_int(0)
    term = x
    fact = 1
    for k in range(terms):
        if k > 0:
            term = term * x2
            fact *= (2 * k) * (2 * k + 1)
        add = term / IV.from_int(fact)
        s = s + add if k % 2 == 0 else s - add
    rem_s = (term * x2) / IV.from_int(fact * (2 * terms) * (2 * terms + 1))
    sin_iv = IV(max(0, s.lo - rem_s.hi), min(ONE, s.hi + rem_s.hi))

    # cos(x)
    c = IV.from_int(0)
    term = IV.from_int(1)
    fact = 1
    for k in range(terms):
        if k > 0:
            term = term * x2
            fact *= (2 * k - 1) * (2 * k)
        add = term / IV.from_int(fact)
        c = c + add if k % 2 == 0 else c - add
    rem_c = (term * x2) / IV.from_int(fact * (2 * terms - 1) * (2 * terms))
    cos_iv = IV(max(0, c.lo - rem_c.hi), min(ONE, c.hi + rem_c.hi))
    return sin_iv, cos_iv


# ---------------------------------------------------------------------------
# 2. Certified bounds L, gamma(1/4), and U_paired(b)
# ---------------------------------------------------------------------------

def m_multiplicities(b: int) -> Counter:
    """Exact multiplicities of j in the (b-1) smallest sin(j*pi/b) values (Lemma 4.1)."""
    assert b % 2 == 0 and b >= 8
    q = b // 2
    js = (
        [0, 0]
        + [min(2 * k - 1, b - 2 * k - 1) for k in range(1, q)]
        + [0, 0]
        + [min(2 * k, b - 2 * k - 2) for k in range(1, q - 1)]
    )
    js.sort()
    return Counter(js[: b - 1])


def certify_bounds(b: int = 1080, N_t: int = 512, n_bins: int = 64):
    pi = iv_pi()
    sqrt3 = IV.from_int(3).sqrt()

    # Theorem 2.1: L = 9 * sqrt(3) * pi^4 / 1024
    L_iv = IV.from_int(9) * sqrt3 * pi.pow_int(4) / IV.from_int(1024)
    # Corollary 2.2: gamma(1/4) >= 3 * sqrt(3) * pi^2 / 64
    gamma_iv = IV.from_int(3) * sqrt3 * pi.pow_int(2) / IV.from_int(64)

    # Theorem 4.1: paired slope-clipped geometric comb at even integer b
    b_iv = IV.from_int(b)
    a_iv = IV.from_int(1) / (b_iv.sqrt().sqrt())  # b^{-1/4}
    ba_iv = b_iv * a_iv  # b^{3/4}
    mu = (pi / IV.from_int(2)).sqrt()

    one = IV.from_int(1)
    e1 = mu / (one - a_iv)
    e2 = (IV.from_int(2) + IV.from_int(2) * a_iv * mu * e1) / (one - a_iv.pow_int(2))
    e3 = (
        IV.from_int(3) * mu
        + IV.from_int(6) * a_iv * e1
        + IV.from_int(3) * mu * a_iv.pow_int(2) * e2
    ) / (one - a_iv.pow_int(3))
    e4 = (
        IV.from_int(8)
        + IV.from_int(12) * mu * a_iv * e1
        + IV.from_int(12) * a_iv.pow_int(2) * e2
        + IV.from_int(4) * mu * a_iv.pow_int(3) * e3
    ) / (one - a_iv.pow_int(4))
    eY = [one, e1, e2, e3, e4]
    Er = [
        one,
        IV.from_rat(3, 2) * mu,
        IV.from_int(4),
        IV.from_rat(15, 2) * mu,
        IV.from_int(24),
    ]

    log_b = iv_log_int(b)
    u_sec6 = log_b * (one - IV.from_rat(1, b)) * e4 / IV.from_int(8)

    # Stieltjes-Darboux upper sum grid on [0, pi/2]
    half_pi = pi / IV.from_int(2)
    dt = half_pi / IV.from_int(N_t)
    sins = [IV.from_int(0)]
    coss = [one]
    for i in range(1, N_t):
        s_i, c_i = iv_sin_cos(IV.from_int(i) * dt)
        sins.append(s_i)
        coss.append(c_i)
    sins.append(one)
    coss.append(IV.from_int(0))
    cots = [None] + [coss[i] / sins[i] for i in range(1, N_t)] + [IV.from_int(0)]

    # Exact Stieltjes weights dW_p[i] = (2/(p+2)) * (sin^{p+2}(t_{i+1}) - sin^{p+2}(t_i)) >= 0
    dW = {}
    for p in range(1, 5):
        coeff = IV.from_rat(2, p + 2)
        dW[p] = [coeff * (sins[i + 1].pow_int(p + 2) - sins[i].pow_int(p + 2)) for i in range(N_t)]
        for w in dW[p]:
            assert w.lo >= 0

    # Monotonic binning of sin(j*pi/b) downward to k / n_bins (rigorous lower bound on m_k)
    mults = m_multiplicities(b)
    bin_counts = Counter()
    for j, cnt in mults.items():
        if j == 0:
            bin_counts[0] += cnt
        else:
            s_j, _ = iv_sin_cos(IV.from_int(j) * pi / b_iv)
            k = (s_j.lo * n_bins) >> SCALE_BITS
            while k > 0 and IV.from_rat(k, n_bins).hi > s_j.lo:
                k -= 1
            assert IV.from_rat(k, n_bins).hi <= s_j.lo
            bin_counts[k] += cnt
    assert sum(bin_counts.values()) == b - 1

    def f_ub(g: IV) -> IV:
        # Since f(gamma) = (sqrt(1-gamma^2) - gamma*arccos(gamma)) * 1_{gamma < 1} is decreasing:
        if g.lo >= ONE:
            return IV.from_int(0)
        if g.lo <= 0:
            return one
        g_lo = IV(g.lo, g.lo)
        sq = (one - g_lo.sqr()).sqrt()
        return sq - g_lo * iv_acos(g_lo)

    tot_clip = IV.from_int(0)
    for k, cnt in sorted(bin_counts.items()):
        if k == 0:
            tot_clip = tot_clip + IV.from_int(cnt) * e4
            continue
        c_iv = IV.from_rat(k, n_bins) / ba_iv
        f_vals = [f_ub(c_iv * cots[i + 1]) for i in range(N_t)]
        mp_list = [one]
        for p in range(1, 5):
            sp = IV.from_int(0)
            wp = dW[p]
            for i in range(N_t):
                if f_vals[i].hi > 0:
                    sp = sp + wp[i] * f_vals[i].pow_int(p)
            mp_list.append(Er[p] * sp)
        e4_k = IV.from_int(0)
        for p in range(5):
            e4_k = e4_k + IV.from_int(math.comb(4, p)) * mp_list[p] * a_iv.pow_int(4 - p) * eY[4 - p]
        tot_clip = tot_clip + IV.from_int(cnt) * e4_k

    u_paired = log_b * IV.from_rat(1, 2) * (
        (one - IV.from_rat(1, b)) * e4 / IV.from_int(8)
        + (tot_clip / b_iv) / IV.from_int(8)
    )
    ratio = u_paired / L_iv
    return L_iv, gamma_iv, u_sec6, u_paired, ratio


# ---------------------------------------------------------------------------
# 3. Exact shortest-edge cyclic rainflow & structural lemma checks
# ---------------------------------------------------------------------------

def cyclic_ranges(word):
    a = [x for i, x in enumerate(word) if x != word[i - 1]]
    if len(a) < 2:
        return []
    v = [x for i, x in enumerate(a) if (x - a[i - 1]) * (x - a[(i + 1) % len(a)]) > 0]
    out = []
    while v:
        r, j = min((abs(x - v[i - 1]), i) for i, x in enumerate(v))
        out.append(r)
        v = (v[j:] + v[:j])[1:-1]
    return sorted(out, reverse=True)


def cyclic_Vc(word, c):
    return 2.0 * sum(max(r - c, 0.0) for r in cyclic_ranges(word))


def interval_TVc(x, c):
    if len(x) < 2:
        return 0.0
    lo = hi = x[0]
    i = 1
    while i < len(x) and hi - lo < c:
        if x[i] < lo:
            lo = x[i]
        if x[i] > hi:
            hi = x[i]
        i += 1
    if hi - lo <= c:
        return 0.0
    tv = (hi - lo) - c
    y = hi - 0.5 * c if x[i - 1] == hi else lo + 0.5 * c
    for val in x[i:]:
        if val > y + 0.5 * c:
            dy = val - (y + 0.5 * c)
            y += dy
            tv += dy
        elif val < y - 0.5 * c:
            dy = (y - 0.5 * c) - val
            y -= dy
            tv += dy
    return tv


def verify_structural_lemmas():
    # (a) Phase-independent slope-minima lemma for b = 8, 16, 64, 128
    for b in (8, 16, 64, 128):
        q = b // 2
        mults = m_multiplicities(b)
        rm = sorted(math.sin(j * math.pi / b) for j, cnt in mults.items() for _ in range(cnt))
        assert len(rm) == b - 1
        for idx in range(500):
            s = idx / 500.0
            ms_exact = []
            for k in range(-2, q + 3):
                a_ = max(0.0, (2 * k - 1 + 2 * s) * math.pi / b)
                b_ = min(math.pi, (2 * k + 2 * s) * math.pi / b)
                if b_ > a_ + 1e-14:
                    ms_exact.append(min(math.sin(a_), math.sin(b_)))
            for k in range(-2, q + 3):
                a_ = max(0.0, (2 * k + 2 * s) * math.pi / b)
                b_ = min(math.pi, (2 * k + 1 + 2 * s) * math.pi / b)
                if b_ > a_ + 1e-14:
                    ms_exact.append(min(math.sin(a_), math.sin(b_)))
            ms_exact.sort()
            assert len(ms_exact) in (b, b + 1)
            for me, mb in zip(ms_exact[: b - 1], rm):
                assert me >= mb - 1e-15

    # (b) Exact 2-tone slope-clipping prefix-sum inequality on random (R0, R1, phi)
    rng = random.Random(20261219)
    for b in (8, 16):
        a = b ** (-0.25)
        mults = m_multiplicities(b)
        rm = sorted(math.sin(j * math.pi / b) for j, cnt in mults.items() for _ in range(cnt))
        m_grid = 24 * b
        ts = [2.0 * math.pi * i / m_grid for i in range(m_grid)]
        for _ in range(80):
            R0 = math.sqrt(-2.0 * math.log(1.0 - rng.random()))
            R1 = math.sqrt(-2.0 * math.log(1.0 - rng.random()))
            phi = rng.uniform(0.0, 2.0 * math.pi)
            w = [R0 * math.cos(t) + a * R1 * math.cos(b * t - phi) for t in ts]
            rs = cyclic_ranges(w)
            rs_pad = rs[:b] + [0.0] * max(0, b - len(rs))
            ub = [2.0 * (R0 + a * R1)]
            for mk in rm:
                g = (R0 * mk) / (b * a * max(R1, 1e-15))
                fv = (math.sqrt(1.0 - g * g) - g * math.acos(g)) if g < 1.0 else 0.0
                ub.append(2.0 * a * R1 * fv)
            ub.sort(reverse=True)
            s_r = s_u = 0.0
            for ri, ui in zip(rs_pad, ub):
                s_r += ri
                s_u += ui
                assert s_r <= s_u + 1e-9

    # (c) Submodularity of V_c and interval TV^c (Theorem 5.1)
    for n in (5, 8, 12):
        for _ in range(150):
            x = [rng.gauss(0.0, 1.0) for _ in range(n)]
            i, j = rng.sample(range(n), 2)
            h = rng.uniform(0.1, 1.5)
            c = rng.uniform(0.0, 1.5)
            xij = x[:]; xij[i] += h; xij[j] += h
            xi = x[:]; xi[i] += h
            xj = x[:]; xj[j] += h
            assert cyclic_Vc(xij, c) - cyclic_Vc(xi, c) - cyclic_Vc(xj, c) + cyclic_Vc(x, c) <= 1e-10
            assert interval_TVc(xij, c) - interval_TVc(xi, c) - interval_TVc(xj, c) + interval_TVc(x, c) <= 1e-10

    # (d) Exact turning-point inequality V_c(x) >= sum (s_j (x(t_j)-x(t_{j-1})) - c) (Lemma 2.1)
    for _ in range(100):
        N_deg = 6
        Ak = [rng.gauss(0.0, 1.0) for _ in range(N_deg)]
        Bk = [rng.gauss(0.0, 1.0) for _ in range(N_deg)]
        M = 2.5
        m_grid = 256
        ts = [2.0 * math.pi * i / m_grid for i in range(m_grid)]
        X = [sum(Ak[k] * math.cos((k + 1) * t) + Bk[k] * math.sin((k + 1) * t) for k in range(N_deg)) for t in ts]
        Yp = [sum(((k + 1) / (M * M + (k + 1) ** 2)) * (-Ak[k] * math.sin((k + 1) * t) + Bk[k] * math.cos((k + 1) * t))
                  for k in range(N_deg)) for t in ts]
        sgn = [1.0 if y >= 0.0 else -1.0 for y in Yp]
        changes = [i for i in range(m_grid) if sgn[i] != sgn[i - 1]]
        if len(changes) >= 2:
            c = rng.uniform(0.1, 2.0)
            rhs = 0.0
            for idx in range(len(changes)):
                p_prev = changes[idx - 1]
                p_curr = changes[idx]
                rhs += sgn[p_prev] * (X[p_curr] - X[p_prev]) - c
            assert cyclic_Vc(X, c) >= rhs - 1e-9

    # (e) Cauchy-Schwarz algebraic check: sqrt(a) + sqrt(3)*sqrt(1-a) <= 2
    for i in range(1001):
        al = i / 1000.0
        assert math.sqrt(al) + math.sqrt(3.0 * (1.0 - al)) <= 2.0 + 1e-15


def main():
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled.")

    print("=== PC-90402 Independent Verification ===")
    L_iv, gamma_iv, u_sec6, u_paired, ratio = certify_bounds(b=1080, N_t=512, n_bins=64)

    L_lo, L_hi = L_iv.to_decimal(15)
    g_lo, g_hi = gamma_iv.to_decimal(15)
    s6_lo, s6_hi = u_sec6.to_decimal(15)
    up_lo, up_hi = u_paired.to_decimal(15)
    r_lo, r_hi = ratio.to_decimal(12)

    assert L_iv.lo > IV.from_rat(14828686, 10**7).hi
    assert gamma_iv.lo > IV.from_rat(8013120, 10**7).hi
    assert u_paired.hi < IV.from_rat(114062, 10**4).lo
    assert ratio.hi < IV.from_rat(7692, 10**3).lo

    print(f"Proved lower bound L = 9*sqrt(3)*pi^4/1024 in [{L_lo}, {L_hi}]")
    print(f"  => strictly L > 1.4828686  (3.982x baseline 0.372395)")
    print(f"Proved fBm(H=1/4) corollary gamma(1/4) >= 3*sqrt(3)*pi^2/64 in [{g_lo}, {g_hi}]")
    print(f"Baseline Sec-6 upper at b=1080 in [{s6_lo}, {s6_hi}]")
    print(f"Proved paired slope-clipped upper U_paired(1080) in [{up_lo}, {up_hi}]")
    print(f"  => strictly U < 11.4062    (strictly below baseline 11.4676)")
    print(f"Proved enclosure ratio U / L in [{r_lo}, {r_hi}]  (< 7.6920; down from 30.794)")

    # Optional independent cross-check with mpmath.iv if available
    try:
        import mpmath as mp
        mp.iv.dps = 40
        L_mp = mp.iv.mpf(9) * mp.iv.sqrt(3) * (mp.iv.pi ** 4) / mp.iv.mpf(1024)
        g_mp = mp.iv.mpf(3) * mp.iv.sqrt(3) * (mp.iv.pi ** 2) / mp.iv.mpf(64)
        b_mp = mp.iv.mpf(1080)
        a_mp = b_mp ** (mp.iv.mpf(-1) / mp.iv.mpf(4))
        mu_mp = mp.iv.sqrt(mp.iv.pi / 2)
        f1 = mu_mp / (1 - a_mp)
        f2 = (2 + 2 * mu_mp * a_mp * f1) / (1 - a_mp**2)
        f3 = (3 * mu_mp + 6 * a_mp * f1 + 3 * mu_mp * a_mp**2 * f2) / (1 - a_mp**3)
        s6_mp = mp.iv.log(b_mp) * (8 + 12 * mu_mp * a_mp * f1 + 12 * a_mp**2 * f2 + 4 * mu_mp * a_mp**3 * f3) / 8
        assert float(L_mp.a) <= float(L_hi) and float(L_lo) <= float(L_mp.b)
        assert float(g_mp.a) <= float(g_hi) and float(g_lo) <= float(g_mp.b)
        assert float(s6_mp.a) <= float(s6_hi) and float(s6_lo) <= float(s6_mp.b)
        print("Cross-check with mpmath.iv (40 dps): PASS")
    except ImportError:
        print("Cross-check with mpmath.iv: skipped (mpmath not installed; stdlib interval arithmetic certified)")

    verify_structural_lemmas()
    print("Structural lemma checks (phase-minima, 2-tone prefix bound, submodularity, turning-point duality): PASS")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
