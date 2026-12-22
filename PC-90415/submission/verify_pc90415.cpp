// Standalone rigorous computer-assisted proof verifier for Physics Commons PC-90415:
// Proves exact global optimality (Phi* = <Phi>_O) and uniqueness of the maximizing
// invariant probability measure mu_O on the shortest Lorenz periodic orbit O = LR
// for ALL 9 observables: z^4, y^2, y^2*z, x^4, x^2*y^2, x^2*z^2, x*y^3, y^4, y^2*z^2.
//
// Compile with directed rounding preserved (no fast-math):
//   g++ -O2 -fopenmp -frounding-math -fno-fast-math -fno-associative-math -std=c++17
//       verify_pc90415.cpp -o verify_pc90415

#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <algorithm>
#include <vector>
#include <array>
#include <atomic>
#include <chrono>
#include <omp.h>

#include "pc90415_certs.h"

#if defined(__clang__)
#pragma STDC FENV_ACCESS ON
#endif

// ============================================================================
// 1. Outward-rounded IEEE-754 interval arithmetic (FE_UPWARD)
// ============================================================================
static inline double barrier(double x) {
    asm volatile("" : "+x"(x));
    return x;
}
static inline double add_up(double a, double b) { return barrier(a + b); }
static inline double add_dn(double a, double b) { return -barrier((-a) + (-b)); }
static inline double sub_up(double a, double b) { return barrier(a - b); }
static inline double sub_dn(double a, double b) { return -barrier((-a) + b); }
static inline double mul_up(double a, double b) { return barrier(a * b); }
static inline double mul_dn(double a, double b) { return -barrier((-a) * b); }
static inline double div_up(double a, double b) { return barrier(a / b); }
static inline double div_dn(double a, double b) { return -barrier((-a) / b); }

struct Ivl {
    double lo, hi;
    Ivl() : lo(0.0), hi(0.0) {}
    explicit Ivl(double x) : lo(x), hi(x) {}
    Ivl(double l, double h) : lo(l), hi(h) {
        if (!(lo <= hi) || !std::isfinite(lo) || !std::isfinite(hi)) {
            fprintf(stderr, "FATAL: invalid Ivl [%.17g, %.17g]\n", lo, hi);
            std::abort();
        }
    }
    double mid() const {
        // Compute midpoint safely clamped inside [lo, hi] regardless of rounding mode
        double m = 0.5 * (lo + hi);
        if (m < lo) m = lo;
        if (m > hi) m = hi;
        return m;
    }
    double rad() const { return mul_up(0.5, sub_up(hi, lo)); }
    double wid() const { return sub_up(hi, lo); }
    double mag() const { return std::max(std::abs(lo), std::abs(hi)); }
    double mig() const {
        if (lo <= 0.0 && hi >= 0.0) return 0.0;
        return std::min(std::abs(lo), std::abs(hi));
    }
    Ivl operator-() const { return Ivl(-hi, -lo); }
};

inline Ivl hull(const Ivl& a, const Ivl& b) {
    return Ivl(std::min(a.lo, b.lo), std::max(a.hi, b.hi));
}
inline bool intersect(const Ivl& a, const Ivl& b, Ivl& out) {
    double l = std::max(a.lo, b.lo), h = std::min(a.hi, b.hi);
    if (l > h) return false;
    out = Ivl(l, h);
    return true;
}
inline Ivl operator+(const Ivl& a, const Ivl& b) {
    return Ivl(add_dn(a.lo, b.lo), add_up(a.hi, b.hi));
}
inline Ivl operator-(const Ivl& a, const Ivl& b) {
    return Ivl(sub_dn(a.lo, b.hi), sub_up(a.hi, b.lo));
}
inline Ivl operator*(const Ivl& a, const Ivl& b) {
    return Ivl(std::min({mul_dn(a.lo,b.lo), mul_dn(a.lo,b.hi), mul_dn(a.hi,b.lo), mul_dn(a.hi,b.hi)}),
               std::max({mul_up(a.lo,b.lo), mul_up(a.lo,b.hi), mul_up(a.hi,b.lo), mul_up(a.hi,b.hi)}));
}
inline Ivl operator/(const Ivl& a, const Ivl& b) {
    if (b.lo <= 0.0 && b.hi >= 0.0) {
        fprintf(stderr, "FATAL: division by interval containing 0 [%.17g, %.17g]\n", b.lo, b.hi);
        std::abort();
    }
    return Ivl(std::min({div_dn(a.lo,b.lo), div_dn(a.lo,b.hi), div_dn(a.hi,b.lo), div_dn(a.hi,b.hi)}),
               std::max({div_up(a.lo,b.lo), div_up(a.lo,b.hi), div_up(a.hi,b.lo), div_up(a.hi,b.hi)}));
}
inline Ivl sqr_ivl(const Ivl& a) {
    if (a.lo >= 0.0) return Ivl(mul_dn(a.lo, a.lo), mul_up(a.hi, a.hi));
    if (a.hi <= 0.0) return Ivl(mul_dn(a.hi, a.hi), mul_up(a.lo, a.lo));
    double m = std::max(-a.lo, a.hi);
    return Ivl(0.0, mul_up(m, m));
}
inline Ivl sqrt_ivl(const Ivl& x) {
    if (x.lo < 0.0) { fprintf(stderr, "FATAL: sqrt of negative [%.17g, %.17g]\n", x.lo, x.hi); std::abort(); }
    double lo = (x.lo == 0.0) ? 0.0 : std::sqrt(x.lo);
    while (lo > 0.0 && mul_up(lo, lo) > x.lo) lo = std::nextafter(lo, -INFINITY);
    double hi = (x.hi == 0.0) ? 0.0 : std::sqrt(x.hi);
    while (mul_dn(hi, hi) < x.hi) hi = std::nextafter(hi, INFINITY);
    return Ivl(lo, hi);
}
inline Ivl pow_int(const Ivl& x, int p) {
    if (p == 0) return Ivl(1.0);
    if (p == 1) return x;
    if (p == 2) return sqr_ivl(x);
    if (p % 2 == 0) {
        Ivl h = pow_int(x, p / 2);
        return sqr_ivl(h);
    }
    Ivl r(1.0), b = x;
    int e = p;
    while (e > 0) {
        if (e & 1) r = r * b;
        e >>= 1;
        if (e > 0) b = sqr_ivl(b);
    }
    return r;
}

static Ivl BETA, PI_IVL, HALF_PI, TWO_PI;

static Ivl atan_inv_int(int n) {
    // Rigorous enclosure of arctan(1/n) by alternating series (n >= 5)
    Ivl invn = Ivl(1.0) / Ivl((double)n);
    Ivl invn2 = sqr_ivl(invn);
    Ivl p = invn, sum(0.0);
    for (int j = 0; j < 20; ++j) {
        Ivl term = p / Ivl((double)(2*j + 1));
        if (j % 2 == 0) sum = sum + term;
        else            sum = sum - term;
        p = p * invn2;
    }
    // Next term (j=20) is positive, so sum <= atan(1/n) <= sum + p/41
    Ivl rem = p / Ivl(41.0);
    return sum + Ivl(0.0, rem.hi);
}

static void init_constants() {
    BETA = Ivl(8.0) / Ivl(3.0);
    // Machin's formula: pi = 16*atan(1/5) - 4*atan(1/239)
    PI_IVL = Ivl(16.0) * atan_inv_int(5) - Ivl(4.0) * atan_inv_int(239);
    HALF_PI = PI_IVL * Ivl(0.5);
    TWO_PI  = PI_IVL * Ivl(2.0);
}

// Rigorous sin/cos of a point x (using exact range reduction to [-pi/4, pi/4])
static void sincos_reduced(const Ivl& r, Ivl& s_out, Ivl& c_out) {
    // Assumes r.mag() <= 0.85
    Ivl r2 = r * r;
    // sin(r) = sum_{k=0}^7 (-1)^k r^{2k+1} / (2k+1)! + rem, |rem| <= |r|^17 / 17!
    Ivl s(0.0), c(1.0);
    Ivl p_s = r, p_c(1.0);
    double fact_s = 1.0, fact_c = 1.0;
    for (int k = 0; k <= 7; ++k) {
        if (k > 0) {
            p_s = p_s * r2;
            fact_s = mul_up(fact_s, (double)(2*k) * (double)(2*k + 1));
        }
        Ivl term = p_s / Ivl(fact_s);
        s = (k % 2 == 0) ? (s + term) : (s - term);
    }
    for (int k = 1; k <= 8; ++k) {
        p_c = p_c * r2;
        fact_c = mul_up(fact_c, (double)(2*k - 1) * (double)(2*k));
        Ivl term = p_c / Ivl(fact_c);
        c = (k % 2 == 0) ? (c + term) : (c - term);
    }
    double rmax = r.mag();
    if (!(rmax <= 0.85)) { fprintf(stderr, "FATAL: sincos_reduced range %.17g\n", rmax); std::abort(); }
    // |r|^17 / 17! < 0.85^17 / 3.55687e14 < 1.8e-16; compute rigorously
    double p17 = 1.0;
    for (int i = 0; i < 17; ++i) p17 = mul_up(p17, rmax);
    double rem_s = div_up(p17, 355687428096000.0); // 17!
    double rem_c = div_up(mul_up(p17, rmax), 6402373705728000.0); // 18!
    s_out = s + Ivl(-rem_s, rem_s);
    c_out = c + Ivl(-rem_c, rem_c);
    // Clamp to [-1, 1]
    s_out = Ivl(std::max(-1.0, s_out.lo), std::min(1.0, s_out.hi));
    c_out = Ivl(std::max(-1.0, c_out.lo), std::min(1.0, c_out.hi));
}

static void sincos_point(double x, Ivl& s_out, Ivl& c_out) {
    long long q = std::llround(x / HALF_PI.mid());
    Ivl r = Ivl(x) - Ivl((double)q) * HALF_PI;
    Ivl sr, cr;
    sincos_reduced(r, sr, cr);
    int m = (int)((q % 4 + 4) % 4);
    if (m == 0)      { s_out = sr;  c_out = cr;  }
    else if (m == 1) { s_out = cr;  c_out = -sr; }
    else if (m == 2) { s_out = -sr; c_out = -cr; }
    else             { s_out = -cr; c_out = sr;  }
}

static void sincos_ivl(const Ivl& x, Ivl& s_out, Ivl& c_out) {
    if (x.wid() >= 6.2) { s_out = Ivl(-1.0, 1.0); c_out = Ivl(-1.0, 1.0); return; }
    if (x.wid() == 0.0) { sincos_point(x.lo, s_out, c_out); return; }
    // For narrow intervals, direct midpoint Taylor expansion is super tight AND exact!
    if (x.wid() <= 0.25) {
        double m = x.mid();
        Ivl sm, cm;
        sincos_point(m, sm, cm);
        Ivl dx = x - Ivl(m);
        Ivl sdx, cdx;
        sincos_reduced(dx, sdx, cdx);
        // sin(m+dx) = sin(m)cos(dx) + cos(m)sin(dx)
        // cos(m+dx) = cos(m)cos(dx) - sin(m)sin(dx)
        s_out = sm * cdx + cm * sdx;
        c_out = cm * cdx - sm * sdx;
        s_out = Ivl(std::max(-1.0, s_out.lo), std::min(1.0, s_out.hi));
        c_out = Ivl(std::max(-1.0, c_out.lo), std::min(1.0, c_out.hi));
        return;
    }
    // General interval: endpoints + check interior extrema
    Ivl sa, ca, sb, cb;
    sincos_point(x.lo, sa, ca);
    sincos_point(x.hi, sb, cb);
    s_out = hull(sa, sb);
    c_out = hull(ca, cb);
    // Check k*(pi/2) inside [x.lo, x.hi]
    long long kmin = (long long)std::floor(div_dn(x.lo, HALF_PI.hi)) - 1;
    long long kmax = (long long)std::ceil(div_up(x.hi, HALF_PI.lo)) + 1;
    for (long long k = kmin; k <= kmax; ++k) {
        Ivl kp = Ivl((double)k) * HALF_PI;
        if (kp.hi >= x.lo && kp.lo <= x.hi) {
            int m = (int)((k % 4 + 4) % 4);
            if (m == 0) c_out = hull(c_out, Ivl(1.0));
            else if (m == 1) s_out = hull(s_out, Ivl(1.0));
            else if (m == 2) c_out = hull(c_out, Ivl(-1.0));
            else s_out = hull(s_out, Ivl(-1.0));
        }
    }
}

static void self_test_ivl() {
    if (fegetround() != FE_UPWARD) { fprintf(stderr, "ST1\n"); std::abort(); }
    if (!(add_up(1.0, 1e-17) > 1.0 && add_dn(1.0, 1e-17) == 1.0)) { fprintf(stderr, "ST2\n"); std::abort(); }
    if (!(add_up(1.0, -1e-17) == 1.0 && add_dn(1.0, -1e-17) < 1.0)) { fprintf(stderr, "ST3\n"); std::abort(); }
    Ivl one = (Ivl(1.0) / Ivl(3.0)) * Ivl(3.0);
    if (!(one.lo <= 1.0 && 1.0 <= one.hi && one.wid() > 0.0)) { fprintf(stderr, "ST4\n"); std::abort(); }
    if (!(PI_IVL.lo <= 3.1415926535897931 && 3.1415926535897936 <= PI_IVL.hi && PI_IVL.wid() < 2e-14)) {
        fprintf(stderr, "ST5: PI=[%.17g, %.17g]\n", PI_IVL.lo, PI_IVL.hi); std::abort();
    }
    for (double x : {-3.7, -1.2, 0.0, 0.5, 1.5707963267948966, 2.3, 100.0}) {
        Ivl s, c; sincos_point(x, s, c);
        Ivl id = sqr_ivl(s) + sqr_ivl(c);
        if (!(id.lo <= 1.0 && 1.0 <= id.hi && id.wid() < 1e-11)) {
            fprintf(stderr, "ST6 x=%.17g id=[%.17g, %.17g]\n", x, id.lo, id.hi); std::abort();
        }
    }
    Ivl s2, c2; sincos_ivl(Ivl(0.0, 2.0), s2, c2);
    if (!(s2.lo <= 0.0 && s2.hi >= 1.0 && c2.hi >= 1.0)) { fprintf(stderr, "ST7\n"); std::abort(); }
}

// Rigorous outward-rounded decimal printers (independent of libc printf rounding)
static void print_scaled_dec(long long v, long long scale, int prec) {
    if (v < 0) { putchar('-'); v = -v; }
    printf("%lld.%0*lld", v / scale, prec, v % scale);
}
static void print_dn(double x, int prec) {
    if (!std::isfinite(x) || prec < 1 || prec > 9 || std::abs(x) > 1e9) {
        // Fallback scientific outward
        printf("%.12e", x); return;
    }
    long long scale = 1;
    for (int i = 0; i < prec; ++i) scale *= 10;
    long long v = (long long)std::floor(mul_dn(x, (double)scale));
    print_scaled_dec(v, scale, prec);
}
static void print_up(double x, int prec) {
    if (!std::isfinite(x) || prec < 1 || prec > 9 || std::abs(x) > 1e9) {
        printf("%.12e", x); return;
    }
    long long scale = 1;
    for (int i = 0; i < prec; ++i) scale *= 10;
    long long v = (long long)std::ceil(mul_up(x, (double)scale));
    print_scaled_dec(v, scale, prec);
}
// Rigorous outward-rounded positive scientific notation printers (3 sig figs after decimal, libc-independent)
static void print_sci_dn(double x) {
    if (!(x > 0.0) || !std::isfinite(x)) { printf("%.3e", x); return; }
    int e = (int)std::floor(std::log10(x));
    Ivl p10 = (e >= 0) ? pow_int(Ivl(10.0), e) : (Ivl(1.0) / pow_int(Ivl(10.0), -e));
    Ivl mant = Ivl(x) / p10;
    double m_lo = mant.lo;
    while (m_lo < 1.0) { m_lo = mul_dn(m_lo, 10.0); --e; }
    while (m_lo >= 10.0) { m_lo = div_dn(m_lo, 10.0); ++e; }
    long long v = (long long)std::floor(mul_dn(m_lo, 1000.0));
    if (v < 1000) v = 1000;
    printf("%lld.%03llde%+03d", v / 1000, v % 1000, e);
}
static void print_sci_up(double x) {
    if (!(x > 0.0) || !std::isfinite(x)) { printf("%.3e", x); return; }
    int e = (int)std::floor(std::log10(x));
    Ivl p10 = (e >= 0) ? pow_int(Ivl(10.0), e) : (Ivl(1.0) / pow_int(Ivl(10.0), -e));
    Ivl mant = Ivl(x) / p10;
    double m_hi = mant.hi;
    while (m_hi < 1.0) { m_hi = mul_up(m_hi, 10.0); --e; }
    while (m_hi >= 10.0) { m_hi = div_up(m_hi, 10.0); ++e; }
    long long v = (long long)std::ceil(mul_up(m_hi, 1000.0));
    if (v >= 10000) { v = 1000; ++e; }
    printf("%lld.%03llde%+03d", v / 1000, v % 1000, e);
}

// ============================================================================
// 2. Order-2 Automatic Differentiation (Jet2) in theta
// ============================================================================
struct Jet2 {
    Ivl v, d, dd;
    Jet2() : v(0.0), d(0.0), dd(0.0) {}
    explicit Jet2(const Ivl& c) : v(c), d(0.0), dd(0.0) {}
    Jet2(const Ivl& v_, const Ivl& d_, const Ivl& dd_) : v(v_), d(d_), dd(dd_) {}
    Jet2 operator-() const { return Jet2(-v, -d, -dd); }
};
inline Jet2 operator+(const Jet2& a, const Jet2& b) { return Jet2(a.v+b.v, a.d+b.d, a.dd+b.dd); }
inline Jet2 operator-(const Jet2& a, const Jet2& b) { return Jet2(a.v-b.v, a.d-b.d, a.dd-b.dd); }
inline Jet2 operator*(const Jet2& a, const Jet2& b) {
    return Jet2(a.v * b.v,
                a.d * b.v + a.v * b.d,
                a.dd * b.v + Ivl(2.0) * a.d * b.d + a.v * b.dd);
}
inline Jet2 operator/(const Jet2& a, const Jet2& b) {
    Ivl q = a.v / b.v;
    Ivl qd = (a.d - q * b.d) / b.v;
    Ivl qdd = (a.dd - Ivl(2.0) * qd * b.d - q * b.dd) / b.v;
    return Jet2(q, qd, qdd);
}
inline Jet2 pow_jet2(const Jet2& a, int p) {
    if (p == 0) return Jet2(Ivl(1.0));
    if (p == 1) return a;
    Jet2 r(Ivl(1.0)), b = a;
    int e = p;
    while (e > 0) {
        if (e & 1) r = r * b;
        e >>= 1;
        if (e > 0) b = b * b;
    }
    return r;
}

// ============================================================================
// 3. Linear algebra + Order-16 Taylor + CAPD Doubleton Lohner ODE Solver
// ============================================================================
struct Vec3 { Ivl v[3]; };
struct Mat3 { Ivl m[3][3]; };
struct Mat2 { Ivl m[2][2]; };
static const int ORDER = 16;

inline Vec3 lorenz_f(const Vec3& x) {
    return {{ Ivl(10.0) * (x.v[1] - x.v[0]),
              Ivl(28.0) * x.v[0] - x.v[1] - x.v[0] * x.v[2],
              x.v[0] * x.v[1] - BETA * x.v[2] }};
}
inline Mat3 lorenz_df(const Vec3& x) {
    Mat3 A;
    A.m[0][0] = Ivl(-10.0); A.m[0][1] = Ivl(10.0); A.m[0][2] = Ivl(0.0);
    A.m[1][0] = Ivl(28.0) - x.v[2]; A.m[1][1] = Ivl(-1.0); A.m[1][2] = -x.v[0];
    A.m[2][0] = x.v[1]; A.m[2][1] = x.v[0]; A.m[2][2] = -BETA;
    return A;
}
// Scaled Lorenz: X = x/20, Y = y/20, Z = (z-25)/20
inline Vec3 lorenz_f_sc(const Vec3& X) {
    return {{ Ivl(10.0) * (X.v[1] - X.v[0]),
              Ivl(3.0) * X.v[0] - X.v[1] - Ivl(20.0) * X.v[0] * X.v[2],
              Ivl(20.0) * X.v[0] * X.v[1] - BETA * X.v[2] - (Ivl(10.0) / Ivl(3.0)) }};
}
inline Mat3 lorenz_df_sc(const Vec3& X) {
    Mat3 A;
    A.m[0][0] = Ivl(-10.0); A.m[0][1] = Ivl(10.0); A.m[0][2] = Ivl(0.0);
    A.m[1][0] = Ivl(3.0) - Ivl(20.0) * X.v[2]; A.m[1][1] = Ivl(-1.0); A.m[1][2] = Ivl(-20.0) * X.v[0];
    A.m[2][0] = Ivl(20.0) * X.v[1]; A.m[2][1] = Ivl(20.0) * X.v[0]; A.m[2][2] = -BETA;
    return A;
}
inline Vec3 lorenz_d2f_sc(const Vec3& p, const Vec3& q) {
    return {{ Ivl(0.0),
              Ivl(-20.0) * (p.v[0] * q.v[2] + p.v[2] * q.v[0]),
              Ivl(20.0)  * (p.v[0] * q.v[1] + p.v[1] * q.v[0]) }};
}

inline Vec3 mat_vec(const Mat3& A, const Vec3& x) {
    Vec3 r;
    for (int i = 0; i < 3; ++i)
        r.v[i] = A.m[i][0]*x.v[0] + A.m[i][1]*x.v[1] + A.m[i][2]*x.v[2];
    return r;
}
inline Mat3 mat_mul(const Mat3& A, const Mat3& B) {
    Mat3 C;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            C.m[i][j] = A.m[i][0]*B.m[0][j] + A.m[i][1]*B.m[1][j] + A.m[i][2]*B.m[2][j];
    return C;
}

static bool inv_mat3_point(const double B[3][3], Mat3& Binv) {
    double aug[3][6];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) { aug[i][j] = B[i][j]; aug[i][j+3] = (i == j) ? 1.0 : 0.0; }
    for (int col = 0; col < 3; ++col) {
        int piv = col;
        for (int r = col+1; r < 3; ++r)
            if (std::abs(aug[r][col]) > std::abs(aug[piv][col])) piv = r;
        if (std::abs(aug[piv][col]) < 1e-12) return false;
        for (int j = 0; j < 6; ++j) std::swap(aug[col][j], aug[piv][j]);
        double d = aug[col][col];
        for (int j = 0; j < 6; ++j) aug[col][j] /= d;
        for (int r = 0; r < 3; ++r) if (r != col) {
            double f = aug[r][col];
            for (int j = 0; j < 6; ++j) aug[r][j] -= f * aug[col][j];
        }
    }
    Mat3 C, Bi;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) { C.m[i][j] = Ivl(aug[i][j+3]); Bi.m[i][j] = Ivl(B[i][j]); }
    Mat3 CB = mat_mul(C, Bi);
    double normE = 0.0, normC = 0.0;
    for (int i = 0; i < 3; ++i) {
        double rE = 0.0, rC = 0.0;
        for (int j = 0; j < 3; ++j) {
            rE = add_up(rE, (Ivl(i == j ? 1.0 : 0.0) - CB.m[i][j]).mag());
            rC = add_up(rC, C.m[i][j].mag());
        }
        normE = std::max(normE, rE);
        normC = std::max(normC, rC);
    }
    if (!(normE < 0.5)) return false;
    double err = mul_up(div_up(normE, sub_dn(1.0, normE)), normC);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) Binv.m[i][j] = C.m[i][j] + Ivl(-err, err);
    return true;
}

// Rigorous 3x3 interval linear solve M * x = b via preconditioned Krawczyk / Neumann series!
static bool solve3_ivl(const Mat3& M, const Vec3& b, Vec3& x_out) {
    double Mm[3][3];
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) Mm[i][j] = M.m[i][j].mid();
    Mat3 C;
    if (!inv_mat3_point(Mm, C)) return false;
    // Let R = I - C * M; then x = C*b + R*x => ||x - C*b||_inf <= ||R||_inf / (1 - ||R||_inf) * ||C*b||_inf
    Mat3 CM = mat_mul(C, M);
    double normR = 0.0;
    for (int i = 0; i < 3; ++i) {
        double row = 0.0;
        for (int j = 0; j < 3; ++j)
            row = add_up(row, (Ivl(i == j ? 1.0 : 0.0) - CM.m[i][j]).mag());
        normR = std::max(normR, row);
    }
    if (!(normR < 0.5)) return false;
    Vec3 Cb = mat_vec(C, b);
    double x0_mag = std::max({Cb.v[0].mag(), Cb.v[1].mag(), Cb.v[2].mag()});
    // One-step sharper bound: x0 = mid(Cb), res = C*(b - M*x0)
    Vec3 x0 = {{Ivl(Cb.v[0].mid()), Ivl(Cb.v[1].mid()), Ivl(Cb.v[2].mid())}};
    Vec3 res = mat_vec(C, {{b.v[0] - (M.m[0][0]*x0.v[0] + M.m[0][1]*x0.v[1] + M.m[0][2]*x0.v[2]),
                            b.v[1] - (M.m[1][0]*x0.v[0] + M.m[1][1]*x0.v[1] + M.m[1][2]*x0.v[2]),
                            b.v[2] - (M.m[2][0]*x0.v[0] + M.m[2][1]*x0.v[1] + M.m[2][2]*x0.v[2])}});
    double rmag = std::max({res.v[0].mag(), res.v[1].mag(), res.v[2].mag()});
    double err = div_up(rmag, sub_dn(1.0, normR));
    for (int i = 0; i < 3; ++i) x_out.v[i] = x0.v[i] + Ivl(-err, err);
    (void)x0_mag;
    return true;
}

static bool inv_mat2_ivl(const Mat2& M, Mat2& Minv) {
    Ivl det = M.m[0][0] * M.m[1][1] - M.m[0][1] * M.m[1][0];
    if (det.lo <= 0.0 && det.hi >= 0.0) return false;
    Minv.m[0][0] =  M.m[1][1] / det;
    Minv.m[0][1] = -M.m[0][1] / det;
    Minv.m[1][0] = -M.m[1][0] / det;
    Minv.m[1][1] =  M.m[0][0] / det;
    return true;
}

static void taylor_x(const Vec3& y0, Vec3 c[ORDER+2], int ord) {
    c[0] = y0;
    for (int k = 0; k < ord; ++k) {
        Ivl xz(0.0), xy(0.0);
        for (int j = 0; j <= k; ++j) {
            xz = xz + c[j].v[0] * c[k - j].v[2];
            xy = xy + c[j].v[0] * c[k - j].v[1];
        }
        Ivl d((double)(k + 1));
        c[k+1].v[0] = (Ivl(10.0) * (c[k].v[1] - c[k].v[0])) / d;
        c[k+1].v[1] = (Ivl(28.0) * c[k].v[0] - c[k].v[1] - xz) / d;
        c[k+1].v[2] = (xy - BETA * c[k].v[2]) / d;
    }
}
static void taylor_J(const Vec3 xc[ORDER+2], const Mat3& J0, Mat3 jc[ORDER+2], int ord) {
    jc[0] = J0;
    Mat3 A0 = lorenz_df(xc[0]);
    for (int k = 0; k < ord; ++k) {
        Mat3 sum = mat_mul(A0, jc[k]);
        for (int j = 1; j <= k; ++j) {
            const Ivl &x0j = xc[j].v[0], &x1j = xc[j].v[1], &x2j = xc[j].v[2];
            const Mat3& Jkm = jc[k - j];
            for (int col = 0; col < 3; ++col) {
                sum.m[1][col] = sum.m[1][col] - x2j * Jkm.m[0][col] - x0j * Jkm.m[2][col];
                sum.m[2][col] = sum.m[2][col] + x1j * Jkm.m[0][col] + x0j * Jkm.m[1][col];
            }
        }
        Ivl d((double)(k + 1));
        for (int r = 0; r < 3; ++r)
            for (int col = 0; col < 3; ++col) jc[k+1].m[r][col] = sum.m[r][col] / d;
    }
}
static bool subset_strict(const Vec3& a, const Vec3& b) {
    for (int i = 0; i < 3; ++i)
        if (!(b.v[i].lo < a.v[i].lo && a.v[i].hi < b.v[i].hi)) return false;
    return true;
}
static bool subset_strict_mat(const Mat3& a, const Mat3& b) {
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            if (!(b.m[i][j].lo < a.m[i][j].lo && a.m[i][j].hi < b.m[i][j].hi)) return false;
    return true;
}
static bool rough_enclosure_x(const Vec3& y0, double h, Vec3& enc) {
    Ivl H(0.0, h);
    Vec3 f0 = lorenz_f(y0);
    for (int i = 0; i < 3; ++i) {
        Ivl g = y0.v[i] + H * f0.v[i];
        double r = add_up(mul_up(1.2, g.rad()), 1e-10), m = g.mid();
        enc.v[i] = Ivl(sub_dn(m, r), add_up(m, r));
    }
    for (int it = 0; it < 15; ++it) {
        Vec3 fe = lorenz_f(enc), next;
        for (int i = 0; i < 3; ++i) next.v[i] = y0.v[i] + H * fe.v[i];
        if (subset_strict(next, enc)) { enc = next; return true; }
        for (int i = 0; i < 3; ++i) {
            double r = add_up(mul_up(1.1, next.v[i].rad()), 1e-9), m = next.v[i].mid();
            enc.v[i] = Ivl(sub_dn(m, r), add_up(m, r));
        }
    }
    return false;
}
static bool rough_enclosure_J(const Vec3& enc_x, double h, Mat3& enc_J) {
    Ivl H(0.0, h);
    Mat3 A = lorenz_df(enc_x), I;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) I.m[i][j] = Ivl(i == j ? 1.0 : 0.0);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            Ivl g = I.m[i][j] + H * A.m[i][j];
            double r = add_up(mul_up(1.2, g.rad()), 1e-10), m = g.mid();
            enc_J.m[i][j] = Ivl(sub_dn(m, r), add_up(m, r));
        }
    for (int it = 0; it < 15; ++it) {
        Mat3 AJ = mat_mul(A, enc_J), next;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) next.m[i][j] = I.m[i][j] + H * AJ.m[i][j];
        if (subset_strict_mat(next, enc_J)) { enc_J = next; return true; }
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                double r = add_up(mul_up(1.1, next.m[i][j].rad()), 1e-9), m = next.m[i][j].mid();
                enc_J.m[i][j] = Ivl(sub_dn(m, r), add_up(m, r));
            }
    }
    return false;
}
static void taylor_step_x(const Vec3& y0, Ivl dt, const Vec3& enc_x, Vec3& out) {
    Vec3 c[ORDER+2], ce[ORDER+2];
    taylor_x(y0, c, ORDER); taylor_x(enc_x, ce, ORDER + 1);
    out = ce[ORDER + 1];
    for (int k = ORDER; k >= 0; --k)
        for (int i = 0; i < 3; ++i) out.v[i] = c[k].v[i] + dt * out.v[i];
}
static void taylor_step_J(const Vec3& y0, Ivl dt, const Vec3& enc_x, const Mat3& enc_J, Mat3& outJ) {
    Vec3 xc[ORDER+2], xce[ORDER+2]; Mat3 jc[ORDER+2], jce[ORDER+2], I;
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) I.m[i][j] = Ivl(i == j ? 1.0 : 0.0);
    taylor_x(y0, xc, ORDER); taylor_J(xc, I, jc, ORDER);
    taylor_x(enc_x, xce, ORDER + 1); taylor_J(xce, enc_J, jce, ORDER + 1);
    outJ = jce[ORDER + 1];
    for (int k = ORDER; k >= 0; --k)
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) outJ.m[i][j] = jc[k].m[i][j] + dt * outJ.m[i][j];
}

struct LohnerState {
    double m[3], C[3][3], B[3][3], Jm[3][3], BJ[3][3];
    Vec3 r0, r;
    Mat3 Jr;
    void init(const Vec3& x0) {
        for (int i = 0; i < 3; ++i) {
            m[i] = x0.v[i].mid();
            r0.v[i] = x0.v[i] - Ivl(m[i]);
            r.v[i] = Ivl(0.0);
            for (int j = 0; j < 3; ++j) {
                C[i][j] = B[i][j] = BJ[i][j] = Jm[i][j] = (i == j) ? 1.0 : 0.0;
                Jr.m[i][j] = Ivl(0.0);
            }
        }
    }
    Vec3 box() const {
        Vec3 out;
        for (int i = 0; i < 3; ++i) {
            Ivl s(m[i]);
            for (int j = 0; j < 3; ++j) s = s + Ivl(C[i][j]) * r0.v[j] + Ivl(B[i][j]) * r.v[j];
            out.v[i] = s;
        }
        return out;
    }
    Mat3 Jbox() const {
        Mat3 out;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                Ivl s(Jm[i][j]);
                for (int k = 0; k < 3; ++k) s = s + Ivl(BJ[i][k]) * Jr.m[k][j];
                out.m[i][j] = s;
            }
        return out;
    }
};

static void qr_orthonormalize_weighted(const double M[3][3], const double w[3], double Q[3][3]) {
    double cols[3][3], nrm[3]; int idx[3] = {0, 1, 2};
    for (int j = 0; j < 3; ++j) {
        double s = 0.0;
        for (int i = 0; i < 3; ++i) { cols[j][i] = M[i][j]; s += M[i][j] * M[i][j]; }
        nrm[j] = std::sqrt(s) * (w[j] + 1e-30);
    }
    std::sort(idx, idx + 3, [&](int a, int b) { return nrm[a] > nrm[b]; });
    double q[3][3];
    for (int k = 0; k < 3; ++k) {
        int c = idx[k]; double v[3] = {cols[c][0], cols[c][1], cols[c][2]};
        for (int j = 0; j < k; ++j) {
            double dot = v[0]*q[j][0] + v[1]*q[j][1] + v[2]*q[j][2];
            for (int i = 0; i < 3; ++i) v[i] -= dot * q[j][i];
        }
        double len = std::sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
        for (int i = 0; i < 3; ++i) q[k][i] = (len < 1e-12) ? ((i == k) ? 1.0 : 0.0) : (v[i] / len);
    }
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) Q[i][j] = q[j][i];
}

static bool lohner_step(LohnerState& st, Ivl dt, bool track_J, Vec3& enc_Y_out) {
    Vec3 Y = st.box(), enc_Y, enc_m;
    if (Y.v[0].mag() > 60.0 || Y.v[1].mag() > 60.0 || Y.v[2].mag() > 70.0) return false;
    Vec3 m0 = {{Ivl(st.m[0]), Ivl(st.m[1]), Ivl(st.m[2])}};
    if (!rough_enclosure_x(Y, dt.hi, enc_Y) || !rough_enclosure_x(m0, dt.hi, enc_m)) return false;
    Mat3 enc_J; if (!rough_enclosure_J(enc_Y, dt.hi, enc_J)) return false;
    Vec3 pm; taylor_step_x(m0, dt, enc_m, pm);
    Mat3 M;  taylor_step_J(Y, dt, enc_Y, enc_J, M);
    double m_new[3] = {pm.v[0].mid(), pm.v[1].mid(), pm.v[2].mid()};
    Vec3 delta = {{pm.v[0] - Ivl(m_new[0]), pm.v[1] - Ivl(m_new[1]), pm.v[2] - Ivl(m_new[2])}};

    Mat3 C_old; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) C_old.m[i][j] = Ivl(st.C[i][j]);
    Mat3 MC = mat_mul(M, C_old);
    double C_new[3][3]; Mat3 dC;
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
        C_new[i][j] = MC.m[i][j].mid();
        dC.m[i][j] = MC.m[i][j] - Ivl(C_new[i][j]);
    }
    Vec3 dC_r0 = mat_vec(dC, st.r0);
    Vec3 tot_delta = {{ delta.v[0] + dC_r0.v[0], delta.v[1] + dC_r0.v[1], delta.v[2] + dC_r0.v[2] }};

    double MB[3][3], w[3];
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
        double s = 0.0; for (int k = 0; k < 3; ++k) s += M.m[i][k].mid() * st.B[k][j];
        MB[i][j] = s;
    }
    for (int j = 0; j < 3; ++j) w[j] = st.r.v[j].rad();
    double B_new[3][3]; qr_orthonormalize_weighted(MB, w, B_new);
    Mat3 Binv; if (!inv_mat3_point(B_new, Binv)) return false;
    Mat3 B_old; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) B_old.m[i][j] = Ivl(st.B[i][j]);
    Mat3 BinvMB = mat_mul(mat_mul(Binv, M), B_old);
    Vec3 r_new = mat_vec(Binv, tot_delta), r_prop = mat_vec(BinvMB, st.r);
    for (int i = 0; i < 3; ++i) r_new.v[i] = r_new.v[i] + r_prop.v[i];

    if (track_J) {
        Mat3 Jm_ivl; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) Jm_ivl.m[i][j] = Ivl(st.Jm[i][j]);
        Mat3 MJm = mat_mul(M, Jm_ivl), deltaJ;
        double Jm_new[3][3];
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
            Jm_new[i][j] = MJm.m[i][j].mid();
            deltaJ.m[i][j] = MJm.m[i][j] - Ivl(Jm_new[i][j]);
        }
        double MBJ[3][3], wJ[3];
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
            double s = 0.0; for (int k = 0; k < 3; ++k) s += M.m[i][k].mid() * st.BJ[k][j];
            MBJ[i][j] = s;
        }
        for (int i = 0; i < 3; ++i) {
            double mx = 0.0; for (int j = 0; j < 3; ++j) mx = std::max(mx, st.Jr.m[i][j].rad());
            wJ[i] = mx;
        }
        double BJ_new[3][3]; qr_orthonormalize_weighted(MBJ, wJ, BJ_new);
        Mat3 BJinv; if (!inv_mat3_point(BJ_new, BJinv)) return false;
        Mat3 BJ_old; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) BJ_old.m[i][j] = Ivl(st.BJ[i][j]);
        Mat3 BJinvMBJ = mat_mul(mat_mul(BJinv, M), BJ_old);
        Mat3 Jr_a = mat_mul(BJinv, deltaJ), Jr_b = mat_mul(BJinvMBJ, st.Jr);
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
            st.Jm[i][j] = Jm_new[i][j];
            st.BJ[i][j] = BJ_new[i][j];
            st.Jr.m[i][j] = Jr_a.m[i][j] + Jr_b.m[i][j];
        }
    }
    for (int i = 0; i < 3; ++i) st.m[i] = m_new[i];
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { st.C[i][j] = C_new[i][j]; st.B[i][j] = B_new[i][j]; }
    st.r = r_new;
    enc_Y_out = enc_Y;
    return true;
}

// ============================================================================
// 4. Taylor Model (order 12) for exact rigorous integration of 9 observables
// ============================================================================
static const int TM_ORD = 12;
struct TM {
    Ivl c[TM_ORD + 1];
    Ivl rem; // encloses remainder for all t in [0, h]
};

static TM tm_mul(const TM& a, const TM& b, double h) {
    TM res;
    for (int k = 0; k <= TM_ORD; ++k) res.c[k] = Ivl(0.0);
    Ivl rem(0.0);
    // Bounds on |a_poly(t)| and |b_poly(t)| on [0, h]
    Ivl H(0.0, h), pa(0.0), pb(0.0);
    for (int k = TM_ORD; k >= 0; --k) { pa = a.c[k] + H * pa; pb = b.c[k] + H * pb; }
    for (int i = 0; i <= TM_ORD; ++i) {
        for (int j = 0; j <= TM_ORD; ++j) {
            Ivl pr = a.c[i] * b.c[j];
            if (i + j <= TM_ORD) res.c[i + j] = res.c[i + j] + pr;
            else rem = rem + pr * pow_int(H, i + j);
        }
    }
    res.rem = rem + a.rem * pb + b.rem * pa + a.rem * b.rem;
    return res;
}
static Ivl tm_integrate(const TM& a, const Ivl& dt) {
    // Integrates a(t) from 0 to dt (requires dt.hi <= h used to build a.rem)
    Ivl sum(0.0);
    for (int k = TM_ORD; k >= 0; --k) {
        sum = a.c[k] / Ivl((double)(k + 1)) + dt * sum;
    }
    return dt * sum + a.rem * dt;
}

// Rigorous S-folded Poincare return map P(x,y) = -R(x,y) on Sigma = {z=27, dz/dt<0}
struct PoincareResult {
    bool ok;
    Ivl px, py, tau;
    Mat2 DP;
    Ivl obs_int[NUM_OBS];
};

static PoincareResult rigorous_half_return(const Ivl& x0, const Ivl& y0, bool compute_DP, bool compute_obs) {
    PoincareResult res{};
    res.ok = false;
    Vec3 init = {{x0, y0, Ivl(27.0)}};
    if (!(lorenz_f(init).v[2].hi < -1.0)) return res;

    LohnerState st;
    st.init(init);
    for (int k = 0; k < NUM_OBS; ++k) res.obs_int[k] = Ivl(0.0);

    const double h = 1.0 / 256.0;
    double t_acc = 0.0;
    bool left_down = false, went_above = false;

    auto add_obs_step = [&](const Vec3& y_start, const Vec3& enc_step, const Ivl& dt) {
        if (!compute_obs) return;
        Vec3 c[ORDER+2], ce[ORDER+2];
        taylor_x(y_start, c, TM_ORD);
        taylor_x(enc_step, ce, TM_ORD + 1);
        Ivl H(0.0, dt.hi);
        Ivl hpow = pow_int(H, TM_ORD + 1);
        TM tx, ty, tz;
        for (int k = 0; k <= TM_ORD; ++k) {
            tx.c[k] = c[k].v[0]; ty.c[k] = c[k].v[1]; tz.c[k] = c[k].v[2];
        }
        tx.rem = ce[TM_ORD + 1].v[0] * hpow;
        ty.rem = ce[TM_ORD + 1].v[1] * hpow;
        tz.rem = ce[TM_ORD + 1].v[2] * hpow;
        TM x2 = tm_mul(tx, tx, dt.hi);
        TM y2 = tm_mul(ty, ty, dt.hi);
        TM z2 = tm_mul(tz, tz, dt.hi);
        TM obs_tm[NUM_OBS];
        // Order matches OBS_CERTS: z^4, y^2, y^2*z, x^4, x^2*y^2, x^2*z^2, x*y^3, y^4, y^2*z^2
        obs_tm[0] = tm_mul(z2, z2, dt.hi);
        obs_tm[1] = y2;
        obs_tm[2] = tm_mul(y2, tz, dt.hi);
        obs_tm[3] = tm_mul(x2, x2, dt.hi);
        obs_tm[4] = tm_mul(x2, y2, dt.hi);
        obs_tm[5] = tm_mul(x2, z2, dt.hi);
        obs_tm[6] = tm_mul(tm_mul(tx, ty, dt.hi), y2, dt.hi);
        obs_tm[7] = tm_mul(y2, y2, dt.hi);
        obs_tm[8] = tm_mul(y2, z2, dt.hi);
        for (int k = 0; k < NUM_OBS; ++k)
            res.obs_int[k] = res.obs_int[k] + tm_integrate(obs_tm[k], dt);
    };

    for (int step = 0; step < 600; ++step) {
        LohnerState prev = st;
        Vec3 Y_prev = prev.box();
        Vec3 enc_step;
        if (!lohner_step(st, Ivl(h), compute_DP, enc_step)) return res;
        Vec3 Y_cur = st.box();

        if (!left_down) {
            if (!(lorenz_f(enc_step).v[2].hi < 0.0)) return res;
            if (Y_cur.v[2].hi < 26.8) left_down = true;
        } else if (!went_above) {
            if (Y_cur.v[2].lo > 27.1) went_above = true;
        } else {
            // Check if crossing z = 27 downward!
            if (Y_cur.v[2].lo <= 27.0) {
                // Ensure Y_prev is strictly above 27 and Y_cur is strictly below 27 (if not, advance 1 more step for enclosure)
                // Actually handle straddling cleanly: step back to prev (which has z.lo > 27) and find exact dt in [0, 2*h]
                double h_cross = h;
                if (Y_cur.v[2].hi >= 27.0) {
                    // Take one more step so z.hi < 27
                    Vec3 enc2;
                    LohnerState st2 = st;
                    if (!lohner_step(st2, Ivl(h), compute_DP, enc2)) return res;
                    if (!(st2.box().v[2].hi < 27.0)) return res;
                    h_cross = 2.0 * h;
                }
                if (!(Y_prev.v[2].lo > 27.0)) return res;
                Vec3 enc_c;
                if (!rough_enclosure_x(Y_prev, h_cross, enc_c)) return res;
                Ivl fz_c = lorenz_f(enc_c).v[2];
                if (!(fz_c.hi < -1.0)) return res; // strictly transverse downward!

                // Interval Newton for dt in [0, h_cross] solving z(dt) = 27
                Ivl dt_ivl(0.0, h_cross);
                for (int it = 0; it < 20; ++it) {
                    double dm = dt_ivl.mid();
                    Vec3 pm;
                    taylor_step_x(Y_prev, Ivl(dm), enc_c, pm);
                    Vec3 z_all;
                    taylor_step_x(Y_prev, dt_ivl, enc_c, z_all);
                    Ivl fz_all = lorenz_f(z_all).v[2];
                    Ivl next = Ivl(dm) - (pm.v[2] - Ivl(27.0)) / fz_all;
                    Ivl inter;
                    if (!intersect(dt_ivl, next, inter)) return res;
                    dt_ivl = inter;
                }
                // Evaluate state and Jacobian at dt_ivl via Lohner step!
                LohnerState st_end = prev;
                Vec3 enc_final;
                if (!lohner_step(st_end, dt_ivl, compute_DP, enc_final)) return res;
                add_obs_step(Y_prev, enc_final, dt_ivl);

                Vec3 x_end = st_end.box();
                res.tau = Ivl(t_acc) + dt_ivl;
                // S-folded return map P(x,y) = (-x_end, -y_end)
                res.px = -x_end.v[0];
                res.py = -x_end.v[1];

                if (compute_DP) {
                    Mat3 J = st_end.Jbox();
                    Vec3 f_end = lorenz_f(x_end);
                    // DR_{ij} = J_{ij} - (f_i / f_z) * J_{2j} for i,j in {0,1}; DP = -DR!
                    for (int i = 0; i < 2; ++i)
                        for (int j = 0; j < 2; ++j)
                            res.DP.m[i][j] = -(J.m[i][j] - (f_end.v[i] / f_end.v[2]) * J.m[2][j]);
                }
                res.ok = true;
                return res;
            }
        }
        add_obs_step(Y_prev, enc_step, Ivl(h));
        t_acc = add_up(t_acc, h); // exact since h = 1/256 is dyadic!
    }
    return res;
}

// ============================================================================
// 5. Dense Rigorous Orbit Table gamma(theta) on [0, pi] (in scaled coords)
// ============================================================================
static const int N_ORB_SEG = 512;
static const int ORB_TM_ORD = 12;

struct OrbSeg {
    Ivl th0, th1;      // [j*pi/512, (j+1)*pi/512]
    Ivl dt_seg;        // T_h / 512
    Vec3 y_start;      // enclosure of gamma(th0) in scaled coords
    Vec3 c[ORB_TM_ORD + 1]; // Taylor coeffs in tau = (theta - th0) / (th1 - th0) in [0, 1]!!
    Vec3 rem;          // remainder coeff * tau^{ORB_TM_ORD+1} (valid for tau in [0, 1])
    Vec3 box_all;      // full enclosure over segment
};

static std::vector<OrbSeg> ORB_SEGS;
static Ivl OMEGA_IVL, INV_OMEGA_IVL, HALF_T_IVL, FULL_T_IVL;
static Ivl AVG_LR_IVL[NUM_OBS];

static bool build_orbit_table(const Ivl& px, const Ivl& py) {
    ORB_SEGS.resize(N_ORB_SEG);
    LohnerState st;
    st.init({{px, py, Ivl(27.0)}});
    Ivl dt_seg = HALF_T_IVL / Ivl((double)N_ORB_SEG);
    Ivl dth_seg = PI_IVL / Ivl((double)N_ORB_SEG);

    for (int j = 0; j < N_ORB_SEG; ++j) {
        Vec3 Y_raw = st.box();
        Vec3 enc_raw;
        if (!lohner_step(st, dt_seg, false, enc_raw)) return false;

        // Compute order-12 Taylor expansion of raw Lorenz solution on [0, dt_seg]
        Vec3 cr[ORDER + 2], cer[ORDER + 2];
        taylor_x(Y_raw, cr, ORB_TM_ORD);
        taylor_x(enc_raw, cer, ORB_TM_ORD + 1);

        OrbSeg& seg = ORB_SEGS[j];
        seg.th0 = Ivl((double)j) * dth_seg;
        seg.th1 = Ivl((double)(j + 1)) * dth_seg;
        seg.dt_seg = dt_seg;

        // Convert to scaled coordinates X = x/20, Y = y/20, Z = (z-25)/20,
        // parameterized by normalized s = (theta - th0) / dth_seg in [0, 1], so t = s * dt_seg!
        Ivl scale_inv = Ivl(1.0) / Ivl(20.0);
        Ivl dt_pow(1.0);
        for (int k = 0; k <= ORB_TM_ORD; ++k) {
            if (k == 0) {
                seg.c[0].v[0] = cr[0].v[0] * scale_inv;
                seg.c[0].v[1] = cr[0].v[1] * scale_inv;
                seg.c[0].v[2] = (cr[0].v[2] - Ivl(25.0)) * scale_inv;
            } else {
                dt_pow = dt_pow * dt_seg;
                for (int i = 0; i < 3; ++i)
                    seg.c[k].v[i] = cr[k].v[i] * dt_pow * scale_inv;
            }
        }
        dt_pow = dt_pow * dt_seg;
        for (int i = 0; i < 3; ++i)
            seg.rem.v[i] = cer[ORB_TM_ORD + 1].v[i] * dt_pow * scale_inv;

        seg.y_start = seg.c[0];
        // Enclose over s in [0, 1]
        Ivl S01(0.0, 1.0);
        for (int i = 0; i < 3; ++i) {
            Ivl acc = seg.rem.v[i];
            for (int k = ORB_TM_ORD; k >= 0; --k) acc = seg.c[k].v[i] + S01 * acc;
            seg.box_all.v[i] = acc;
        }
    }
    // Sanity check: final point at j=512 must contain S(p*) = (-px, -py, 27)!
    Vec3 end_box = st.box();
    Ivl dummy;
    if (!intersect(end_box.v[0], -px, dummy) || !intersect(end_box.v[1], -py, dummy) ||
        !intersect(end_box.v[2], Ivl(27.0), dummy)) {
        fprintf(stderr, "FATAL: orbit table endpoint does not intersect S(p*)!\n");
        return false;
    }
    return true;
}

// Evaluate gamma(theta) in scaled coords for theta_ivl inside segment j (0 <= j < N_ORB_SEG)
// Specifically for s_ivl = (theta - th0) / dth_seg in [0, 1]
static Vec3 eval_gamma_seg(int j, const Ivl& s_ivl) {
    const OrbSeg& seg = ORB_SEGS[j];
    Vec3 out;
    for (int i = 0; i < 3; ++i) {
        Ivl acc = seg.rem.v[i];
        for (int k = ORB_TM_ORD; k >= 0; --k) acc = seg.c[k].v[i] + s_ivl * acc;
        out.v[i] = acc;
    }
    return out;
}

// Evaluate gamma(theta) as Jet2 (value, d/dtheta, d^2/dtheta^2) using EXACT ODE:
//   gamma'  = (1/omega) * f(gamma)
//   gamma'' = (1/omega) * Df(gamma) * gamma'
static void eval_gamma_jet2_seg(int j, const Ivl& s_ivl, Jet2 g[3]) {
    Vec3 x = eval_gamma_seg(j, s_ivl);
    Vec3 fx = lorenz_f_sc(x);
    Vec3 gp = {{INV_OMEGA_IVL * fx.v[0], INV_OMEGA_IVL * fx.v[1], INV_OMEGA_IVL * fx.v[2]}};
    Mat3 J = lorenz_df_sc(x);
    Vec3 Jgp = mat_vec(J, gp);
    Vec3 gpp = {{INV_OMEGA_IVL * Jgp.v[0], INV_OMEGA_IVL * Jgp.v[1], INV_OMEGA_IVL * Jgp.v[2]}};
    for (int i = 0; i < 3; ++i) g[i] = Jet2(x.v[i], gp.v[i], gpp.v[i]);
}

// ============================================================================
// 6. Explicit Trigonometric Evaluators for Frame e1, e2, Floquet P, Adjoint a
// ============================================================================
// Fast shared-sincos evaluators (compute sin(k*th), cos(k*th) ONCE per harmonic k!)
static void eval_frame_vd(const Ivl& th, Vec3& e1, Vec3& e1p, Vec3& e2, Vec3& e2p) {
    // Harmonics needed: k = 1..2*FRAME_M (odd for X,Y; even for Z)
    const int KMAX = 2 * FRAME_M;
    Ivl sk[2 * FRAME_M + 1], ck[2 * FRAME_M + 1];
    for (int k = 1; k <= KMAX; ++k) sincos_ivl(Ivl((double)k) * th, sk[k], ck[k]);

    auto sum_t = [&](int n, const int* K, const double* C, const double* S, Ivl& v_out, Ivl& d_out) {
        Ivl v(0.0), d(0.0);
        for (int i = 0; i < n; ++i) {
            int k = K[i];
            if (k == 0) { v = v + Ivl(C[i]); continue; }
            Ivl cc(C[i]), sc(S[i]), kv((double)k);
            v = v + cc * ck[k] + sc * sk[k];
            d = d + kv * (-cc * sk[k] + sc * ck[k]);
        }
        v_out = v; d_out = d;
    };
    sum_t(E1_X_N, E1_X_K, E1_X_C, E1_X_S, e1.v[0], e1p.v[0]);
    sum_t(E1_Y_N, E1_Y_K, E1_Y_C, E1_Y_S, e1.v[1], e1p.v[1]);
    sum_t(E1_Z_N, E1_Z_K, E1_Z_C, E1_Z_S, e1.v[2], e1p.v[2]);
    sum_t(E2_X_N, E2_X_K, E2_X_C, E2_X_S, e2.v[0], e2p.v[0]);
    sum_t(E2_Y_N, E2_Y_K, E2_Y_C, E2_Y_S, e2.v[1], e2p.v[1]);
    sum_t(E2_Z_N, E2_Z_K, E2_Z_C, E2_Z_S, e2.v[2], e2p.v[2]);
}

static void eval_adj_vd(const Ivl& th, const ObsCert& cert, Ivl& a0, Ivl& a0p, Ivl& a1, Ivl& a1p) {
    Ivl v0(cert.a0_C[0]), d0(0.0), v1(cert.a1_C[0]), d1(0.0);
    for (int i = 1; i < ADJ_A_N; ++i) {
        int k = ADJ_A_K[i];
        Ivl sk, ck;
        sincos_ivl(Ivl((double)k) * th, sk, ck);
        Ivl kv((double)k);
        Ivl c0(cert.a0_C[i]), s0(cert.a0_S[i]);
        v0 = v0 + c0 * ck + s0 * sk;
        d0 = d0 + kv * (-c0 * sk + s0 * ck);
        Ivl c1(cert.a1_C[i]), s1(cert.a1_S[i]);
        v1 = v1 + c1 * ck + s1 * sk;
        d1 = d1 + kv * (-c1 * sk + s1 * ck);
    }
    a0 = v0; a0p = d0; a1 = v1; a1p = d1;
}

static void eval_frame_jet2(const Ivl& th, Jet2 e1[3], Jet2 e2[3], Jet2 e1p[3], Jet2 e2p[3]) {
    const int KMAX = 2 * FRAME_M;
    Ivl sk[2 * FRAME_M + 1], ck[2 * FRAME_M + 1];
    for (int k = 1; k <= KMAX; ++k) sincos_ivl(Ivl((double)k) * th, sk[k], ck[k]);

    auto eval3 = [&](int n, const int* K, const double* C, const double* S, Jet2& f, Jet2& fp) {
        Ivl v(0.0), d1(0.0), d2(0.0), d3(0.0);
        for (int i = 0; i < n; ++i) {
            int k = K[i];
            if (k == 0) { v = v + Ivl(C[i]); continue; }
            Ivl cc(C[i]), sc(S[i]), kv((double)k), k2((double)(k*k)), k3((double)(k*k*k));
            Ivl t0 = cc * ck[k] + sc * sk[k];
            Ivl t1 = -cc * sk[k] + sc * ck[k];
            v  = v  + t0;
            d1 = d1 + kv * t1;
            d2 = d2 - k2 * t0;
            d3 = d3 - k3 * t1;
        }
        f  = Jet2(v, d1, d2);
        fp = Jet2(d1, d2, d3);
    };
    eval3(E1_X_N, E1_X_K, E1_X_C, E1_X_S, e1[0], e1p[0]);
    eval3(E1_Y_N, E1_Y_K, E1_Y_C, E1_Y_S, e1[1], e1p[1]);
    eval3(E1_Z_N, E1_Z_K, E1_Z_C, E1_Z_S, e1[2], e1p[2]);
    eval3(E2_X_N, E2_X_K, E2_X_C, E2_X_S, e2[0], e2p[0]);
    eval3(E2_Y_N, E2_Y_K, E2_Y_C, E2_Y_S, e2[1], e2p[1]);
    eval3(E2_Z_N, E2_Z_K, E2_Z_C, E2_Z_S, e2[2], e2p[2]);
}

static void eval_floq_P_vd(const Ivl& th, Mat2& P, Mat2& Pp) {
    Ivl v00(0.0), d00(0.0), v01(0.0), d01(0.0), v10(0.0), d10(0.0), v11(0.0), d11(0.0);
    for (int i = 0; i < FLOQ_M; ++i) {
        int k = 2 * i + 1;
        Ivl sk, ck;
        sincos_ivl(Ivl((double)k) * th, sk, ck);
        Ivl kv((double)k);
        Ivl c00(FLOQ_P00_C[i]), s00(FLOQ_P00_S[i]);
        v00 = v00 + c00 * ck + s00 * sk; d00 = d00 + kv * (-c00 * sk + s00 * ck);
        Ivl c01(FLOQ_P01_C[i]), s01(FLOQ_P01_S[i]);
        v01 = v01 + c01 * ck + s01 * sk; d01 = d01 + kv * (-c01 * sk + s01 * ck);
        Ivl c10(FLOQ_P10_C[i]), s10(FLOQ_P10_S[i]);
        v10 = v10 + c10 * ck + s10 * sk; d10 = d10 + kv * (-c10 * sk + s10 * ck);
        Ivl c11(FLOQ_P11_C[i]), s11(FLOQ_P11_S[i]);
        v11 = v11 + c11 * ck + s11 * sk; d11 = d11 + kv * (-c11 * sk + s11 * ck);
    }
    P.m[0][0] = v00; Pp.m[0][0] = d00;
    P.m[0][1] = v01; Pp.m[0][1] = d01;
    P.m[1][0] = v10; Pp.m[1][0] = d10;
    P.m[1][1] = v11; Pp.m[1][1] = d11;
}

// ============================================================================
// 7. Exact Interval Polynomial D(X, Y, Z) = Phi_bar/scale - Phi_sc - f_sc . grad(V)
// ============================================================================
struct PolyTerm {
    int a, b, c;
    Ivl coeff;
};

struct Poly3D {
    std::vector<PolyTerm> terms;
    int max_a = 0, max_b = 0, max_c = 0;

    void build_from_cert(int obs_idx) {
        // Dense map over (a, b, c) with a+b+c <= 13
        static constexpr int MAXD = 14;
        Ivl tbl[MAXD][MAXD][MAXD];
        bool used[MAXD][MAXD][MAXD];
        std::memset(used, 0, sizeof(used));
        auto add = [&](int a, int b, int c, const Ivl& v) {
            if (!used[a][b][c]) { tbl[a][b][c] = v; used[a][b][c] = true; }
            else tbl[a][b][c] = tbl[a][b][c] + v;
        };

        const ObsCert& cert = OBS_CERTS[obs_idx];
        Ivl phi_scale(cert.phi_scale);
        // Constant term: AVG_LR_IVL[obs_idx] / phi_scale
        add(0, 0, 0, AVG_LR_IVL[obs_idx] / phi_scale);

        // Subtract exact scaled observable Phi_sc(X, Y, Z)
        // x = 20X, y = 20Y, z = 20Z + 25 = 25*(4/5 Z + 1)
        Ivl f45 = Ivl(4.0) / Ivl(5.0);
        if (obs_idx == 0) { // z^4 / 25^4 = (1 + 4/5 Z)^4
            add(0,0,0, Ivl(-1.0));
            add(0,0,1, -(Ivl(4.0) * f45));
            add(0,0,2, -(Ivl(6.0) * f45 * f45));
            add(0,0,3, -(Ivl(4.0) * f45 * f45 * f45));
            add(0,0,4, -(f45 * f45 * f45 * f45));
        } else if (obs_idx == 1) { // y^2 / 400 = Y^2
            add(0,2,0, Ivl(-1.0));
        } else if (obs_idx == 2) { // y^2 z / 10000 = Y^2 (1 + 4/5 Z)
            add(0,2,0, Ivl(-1.0));
            add(0,2,1, -f45);
        } else if (obs_idx == 3) { // x^4 / 20^4 = X^4
            add(4,0,0, Ivl(-1.0));
        } else if (obs_idx == 4) { // x^2 y^2 / 20^4
            add(2,2,0, Ivl(-1.0));
        } else if (obs_idx == 5) { // x^2 z^2 / 250000 = X^2 (1 + 8/5 Z + 16/25 Z^2)
            add(2,0,0, Ivl(-1.0));
            add(2,0,1, -(Ivl(2.0) * f45));
            add(2,0,2, -(f45 * f45));
        } else if (obs_idx == 6) { // x y^3 / 20^4
            add(1,3,0, Ivl(-1.0));
        } else if (obs_idx == 7) { // y^4 / 20^4
            add(0,4,0, Ivl(-1.0));
        } else if (obs_idx == 8) { // y^2 z^2 / 250000
            add(0,2,0, Ivl(-1.0));
            add(0,2,1, -(Ivl(2.0) * f45));
            add(0,2,2, -(f45 * f45));
        }

        // Subtract f_sc . grad(V) in EXACT outward-rounded interval arithmetic!
        // fX = 10 Y - 10 X
        // fY = 3 X - Y - 20 X Z
        // fZ = 20 X Y - (8/3) Z - 10/3
        Ivl c83 = Ivl(8.0) / Ivl(3.0);
        Ivl c103 = Ivl(10.0) / Ivl(3.0);
        for (int k = 0; k < NUM_V_MONS; ++k) {
            Ivl ck(cert.cV[k]);
            int a = V_MONS[k].a, b = V_MONS[k].b, c = V_MONS[k].c;
            if (a > 0) {
                Ivl fa = ck * Ivl((double)a);
                add(a-1, b+1, c, -(Ivl(10.0) * fa));
                add(a,   b,   c,  (Ivl(10.0) * fa));
            }
            if (b > 0) {
                Ivl fb = ck * Ivl((double)b);
                add(a+1, b-1, c,   -(Ivl(3.0) * fb));
                add(a,   b,   c,    fb);
                add(a+1, b-1, c+1,  (Ivl(20.0) * fb));
            }
            if (c > 0) {
                Ivl fc = ck * Ivl((double)c);
                add(a+1, b+1, c-1, -(Ivl(20.0) * fc));
                add(a,   b,   c,    (c83 * fc));
                add(a,   b,   c-1,  (c103 * fc));
            }
        }

        terms.clear();
        max_a = max_b = max_c = 0;
        for (int a = 0; a < MAXD; ++a)
            for (int b = 0; b < MAXD; ++b)
                for (int c = 0; c < MAXD; ++c)
                    if (used[a][b][c] && (tbl[a][b][c].lo != 0.0 || tbl[a][b][c].hi != 0.0)) {
                        terms.push_back({a, b, c, tbl[a][b][c]});
                        max_a = std::max(max_a, a);
                        max_b = std::max(max_b, b);
                        max_c = std::max(max_c, c);
                    }
    }

    void eval_val_grad(const Vec3& X, Ivl& val, Vec3& grad) const {
        Ivl xp[14], yp[14], zp[14];
        xp[0] = yp[0] = zp[0] = Ivl(1.0);
        for (int i = 1; i <= max_a; ++i) xp[i] = (i == 2) ? sqr_ivl(X.v[0]) : (xp[i-1] * X.v[0]);
        for (int i = 1; i <= max_b; ++i) yp[i] = (i == 2) ? sqr_ivl(X.v[1]) : (yp[i-1] * X.v[1]);
        for (int i = 1; i <= max_c; ++i) zp[i] = (i == 2) ? sqr_ivl(X.v[2]) : (zp[i-1] * X.v[2]);

        val = Ivl(0.0);
        grad = {{Ivl(0.0), Ivl(0.0), Ivl(0.0)}};
        for (const auto& t : terms) {
            Ivl yz = yp[t.b] * zp[t.c];
            val = val + t.coeff * xp[t.a] * yz;
            if (t.a >= 1) grad.v[0] = grad.v[0] + (t.coeff * Ivl((double)t.a)) * xp[t.a-1] * yz;
            if (t.b >= 1) grad.v[1] = grad.v[1] + (t.coeff * Ivl((double)t.b)) * xp[t.a] * yp[t.b-1] * zp[t.c];
            if (t.c >= 1) grad.v[2] = grad.v[2] + (t.coeff * Ivl((double)t.c)) * xp[t.a] * yp[t.b] * zp[t.c-1];
        }
    }

    // 2nd-order Taylor enclosure of D on a 3D box (much tighter than 1st-order centered form!)
    Ivl eval_taylor2(const Vec3& box) const {
        Vec3 m = {{Ivl(box.v[0].mid()), Ivl(box.v[1].mid()), Ivl(box.v[2].mid())}};
        Ivl vm; Vec3 gm;
        eval_val_grad(m, vm, gm);
        Mat3 Hb;
        eval_hess(box, Hb);
        Vec3 d = {{box.v[0] - m.v[0], box.v[1] - m.v[1], box.v[2] - m.v[2]}};
        Ivl lin = gm.v[0]*d.v[0] + gm.v[1]*d.v[1] + gm.v[2]*d.v[2];
        // 0.5 * d^T H d (exploiting symmetry + sqr_ivl for diagonal terms!)
        Ivl q = Ivl(0.5) * (Hb.m[0][0]*sqr_ivl(d.v[0]) + Hb.m[1][1]*sqr_ivl(d.v[1]) + Hb.m[2][2]*sqr_ivl(d.v[2]))
              + Hb.m[0][1]*d.v[0]*d.v[1] + Hb.m[0][2]*d.v[0]*d.v[2] + Hb.m[1][2]*d.v[1]*d.v[2];
        Ivl t2 = vm + lin + q;
        return t2;
    }

    // Centered-form gradient of D on a 3D box: grad D(box) in grad D(m) + H(box) * (box - m)
    Vec3 eval_grad_centered(const Vec3& box) const {
        Vec3 m = {{Ivl(box.v[0].mid()), Ivl(box.v[1].mid()), Ivl(box.v[2].mid())}};
        Ivl vm_u; Vec3 gm;
        eval_val_grad(m, vm_u, gm);
        Mat3 Hb;
        eval_hess(box, Hb);
        Vec3 d = {{box.v[0] - m.v[0], box.v[1] - m.v[1], box.v[2] - m.v[2]}};
        Vec3 Hd = mat_vec(Hb, d);
        return {{gm.v[0] + Hd.v[0], gm.v[1] + Hd.v[1], gm.v[2] + Hd.v[2]}};
    }

    // Fast-path centered evaluation: try cheap 1st-order mean-value first; only compute Hessian if needed!
    Ivl eval_fast_pos(const Vec3& box) const {
        Vec3 m = {{Ivl(box.v[0].mid()), Ivl(box.v[1].mid()), Ivl(box.v[2].mid())}};
        Ivl vm; Vec3 gm_u;
        eval_val_grad(m, vm, gm_u);
        Ivl v_box; Vec3 g_box;
        eval_val_grad(box, v_box, g_box);
        Vec3 d = {{box.v[0] - m.v[0], box.v[1] - m.v[1], box.v[2] - m.v[2]}};
        Ivl c1 = vm + g_box.v[0]*d.v[0] + g_box.v[1]*d.v[1] + g_box.v[2]*d.v[2];
        if (c1.lo > 0.0) return c1;
        if (v_box.lo > 0.0) return v_box;
        return eval_taylor2(box);
    }

    // Centered-form evaluation of D on a 3D box (intersects 1st and 2nd order!)
    Ivl eval_centered(const Vec3& box) const {
        return eval_taylor2(box);
    }

    void eval_hess(const Vec3& X, Mat3& H) const {
        Ivl xp[14], yp[14], zp[14];
        xp[0] = yp[0] = zp[0] = Ivl(1.0);
        for (int i = 1; i <= max_a; ++i) xp[i] = (i == 2) ? sqr_ivl(X.v[0]) : (xp[i-1] * X.v[0]);
        for (int i = 1; i <= max_b; ++i) yp[i] = (i == 2) ? sqr_ivl(X.v[1]) : (yp[i-1] * X.v[1]);
        for (int i = 1; i <= max_c; ++i) zp[i] = (i == 2) ? sqr_ivl(X.v[2]) : (zp[i-1] * X.v[2]);

        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) H.m[i][j] = Ivl(0.0);
        for (const auto& t : terms) {
            if (t.a >= 2) H.m[0][0] = H.m[0][0] + (t.coeff * Ivl((double)(t.a*(t.a-1)))) * xp[t.a-2] * yp[t.b] * zp[t.c];
            if (t.b >= 2) H.m[1][1] = H.m[1][1] + (t.coeff * Ivl((double)(t.b*(t.b-1)))) * xp[t.a] * yp[t.b-2] * zp[t.c];
            if (t.c >= 2) H.m[2][2] = H.m[2][2] + (t.coeff * Ivl((double)(t.c*(t.c-1)))) * xp[t.a] * yp[t.b] * zp[t.c-2];
            if (t.a >= 1 && t.b >= 1) H.m[0][1] = H.m[0][1] + (t.coeff * Ivl((double)(t.a*t.b))) * xp[t.a-1] * yp[t.b-1] * zp[t.c];
            if (t.a >= 1 && t.c >= 1) H.m[0][2] = H.m[0][2] + (t.coeff * Ivl((double)(t.a*t.c))) * xp[t.a-1] * yp[t.b] * zp[t.c-1];
            if (t.b >= 1 && t.c >= 1) H.m[1][2] = H.m[1][2] + (t.coeff * Ivl((double)(t.b*t.c))) * xp[t.a] * yp[t.b-1] * zp[t.c-1];
        }
        H.m[1][0] = H.m[0][1]; H.m[2][0] = H.m[0][2]; H.m[2][1] = H.m[1][2];
    }

    // Centered-form evaluation of Hessian of D on a 3D box (eliminates degree-12 interval wrapping!)
    void eval_hess_centered(const Vec3& box, Mat3& H_out) const {
        Vec3 m = {{Ivl(box.v[0].mid()), Ivl(box.v[1].mid()), Ivl(box.v[2].mid())}};
        Mat3 Hm;
        eval_hess(m, Hm);

        Ivl xp[14], yp[14], zp[14];
        xp[0] = yp[0] = zp[0] = Ivl(1.0);
        for (int i = 1; i <= max_a; ++i) xp[i] = (i == 2) ? sqr_ivl(box.v[0]) : (xp[i-1] * box.v[0]);
        for (int i = 1; i <= max_b; ++i) yp[i] = (i == 2) ? sqr_ivl(box.v[1]) : (yp[i-1] * box.v[1]);
        for (int i = 1; i <= max_c; ++i) zp[i] = (i == 2) ? sqr_ivl(box.v[2]) : (zp[i-1] * box.v[2]);

        // 10 distinct 3rd derivatives T_{ijk} (i <= j <= k)
        Ivl T000(0.0), T001(0.0), T002(0.0), T011(0.0), T012(0.0), T022(0.0);
        Ivl T111(0.0), T112(0.0), T122(0.0), T222(0.0);
        for (const auto& t : terms) {
            int a = t.a, b = t.b, c = t.c;
            if (a >= 3) T000 = T000 + (t.coeff * Ivl((double)(a*(a-1)*(a-2)))) * xp[a-3] * yp[b] * zp[c];
            if (a >= 2 && b >= 1) T001 = T001 + (t.coeff * Ivl((double)(a*(a-1)*b))) * xp[a-2] * yp[b-1] * zp[c];
            if (a >= 2 && c >= 1) T002 = T002 + (t.coeff * Ivl((double)(a*(a-1)*c))) * xp[a-2] * yp[b] * zp[c-1];
            if (a >= 1 && b >= 2) T011 = T011 + (t.coeff * Ivl((double)(a*b*(b-1)))) * xp[a-1] * yp[b-2] * zp[c];
            if (a >= 1 && b >= 1 && c >= 1) T012 = T012 + (t.coeff * Ivl((double)(a*b*c))) * xp[a-1] * yp[b-1] * zp[c-1];
            if (a >= 1 && c >= 2) T022 = T022 + (t.coeff * Ivl((double)(a*c*(c-1)))) * xp[a-1] * yp[b] * zp[c-2];
            if (b >= 3) T111 = T111 + (t.coeff * Ivl((double)(b*(b-1)*(b-2)))) * xp[a] * yp[b-3] * zp[c];
            if (b >= 2 && c >= 1) T112 = T112 + (t.coeff * Ivl((double)(b*(b-1)*c))) * xp[a] * yp[b-2] * zp[c-1];
            if (b >= 1 && c >= 2) T122 = T122 + (t.coeff * Ivl((double)(b*c*(c-1)))) * xp[a] * yp[b-1] * zp[c-2];
            if (c >= 3) T222 = T222 + (t.coeff * Ivl((double)(c*(c-1)*(c-2)))) * xp[a] * yp[b] * zp[c-3];
        }
        Ivl dx = box.v[0] - m.v[0], dy = box.v[1] - m.v[1], dz = box.v[2] - m.v[2];
        H_out.m[0][0] = Hm.m[0][0] + T000*dx + T001*dy + T002*dz;
        H_out.m[0][1] = Hm.m[0][1] + T001*dx + T011*dy + T012*dz;
        H_out.m[0][2] = Hm.m[0][2] + T002*dx + T012*dy + T022*dz;
        H_out.m[1][1] = Hm.m[1][1] + T011*dx + T111*dy + T112*dz;
        H_out.m[1][2] = Hm.m[1][2] + T012*dx + T112*dy + T122*dz;
        H_out.m[2][2] = Hm.m[2][2] + T022*dx + T122*dy + T222*dz;
        H_out.m[1][0] = H_out.m[0][1];
        H_out.m[2][0] = H_out.m[0][2];
        H_out.m[2][1] = H_out.m[1][2];
    }

    // Evaluate D(gamma(theta)) and grad D(gamma(theta)) as Jet2!
    void eval_val_grad_jet2(const Jet2 X[3], Jet2& val, Jet2 grad[3]) const {
        Jet2 xp[14], yp[14], zp[14];
        xp[0] = yp[0] = zp[0] = Jet2(Ivl(1.0));
        for (int i = 1; i <= max_a; ++i) xp[i] = xp[i-1] * X[0];
        for (int i = 1; i <= max_b; ++i) yp[i] = yp[i-1] * X[1];
        for (int i = 1; i <= max_c; ++i) zp[i] = zp[i-1] * X[2];

        val = Jet2(Ivl(0.0));
        grad[0] = grad[1] = grad[2] = Jet2(Ivl(0.0));
        for (const auto& t : terms) {
            Jet2 cc(t.coeff);
            Jet2 yz = yp[t.b] * zp[t.c];
            val = val + cc * xp[t.a] * yz;
            if (t.a >= 1) grad[0] = grad[0] + Jet2(t.coeff * Ivl((double)t.a)) * xp[t.a-1] * yz;
            if (t.b >= 1) grad[1] = grad[1] + Jet2(t.coeff * Ivl((double)t.b)) * xp[t.a] * yp[t.b-1] * zp[t.c];
            if (t.c >= 1) grad[2] = grad[2] + Jet2(t.coeff * Ivl((double)t.c)) * xp[t.a] * yp[t.b] * zp[t.c-1];
        }
    }
};

// ============================================================================
// 8. Check 2: Rigorous Global Tubular Diffeomorphism Verification
// ============================================================================
static constexpr double TUBE_R2 = 0.07;   // outer radius of bump support (chi = 0 for rho >= r2)
static constexpr double TUBE_R1 = 0.025;  // inner radius of bump transition (chi = 1 for rho <= r1)
static constexpr double TUBE_R0 = 0.004;  // inner strict-convexity core (Hess(F) > 0 for rho <= r0)

static bool verify_tubular_diffeomorphism() {
    // Subdivide each orbit segment into 4 quarter-segments (N2 = 2048 on [0, pi]) for crisp local/global separation!
    const int SUB2 = 4;
    const int N2 = N_ORB_SEG * SUB2;
    Ivl dth2 = PI_IVL / Ivl((double)N2);
    double max_local_rho = 0.0;
    double min_det_lo = 1e30;
    Ivl U_box(-TUBE_R2, TUBE_R2);

    std::vector<double> sig_max_seg(N2, 0.0);
    std::vector<Vec3> gam_seg_box(N2), e1_seg_box(N2), e2_seg_box(N2);

    for (int idx = 0; idx < N2; ++idx) {
        int j = idx / SUB2, s = idx % SUB2;
        Ivl s_ivl(div_dn((double)s, (double)SUB2), div_up((double)(s + 1), (double)SUB2));
        Ivl th_ivl = Ivl((double)idx) * dth2;
        Ivl th_hi  = Ivl((double)(idx + 1)) * dth2;
        Ivl th_box(th_ivl.lo, th_hi.hi);
        Vec3 e1, e1p, e2, e2p;
        eval_frame_vd(th_box, e1, e1p, e2, e2p);
        Ivl n1 = sqr_ivl(e1.v[0]) + sqr_ivl(e1.v[1]) + sqr_ivl(e1.v[2]);
        Ivl n2 = sqr_ivl(e2.v[0]) + sqr_ivl(e2.v[1]) + sqr_ivl(e2.v[2]);
        Ivl dot12 = e1.v[0]*e2.v[0] + e1.v[1]*e2.v[1] + e1.v[2]*e2.v[2];
        Ivl disc = sqrt_ivl(sqr_ivl(n1 - n2) + Ivl(4.0) * sqr_ivl(dot12));
        Ivl smax = sqrt_ivl((n1 + n2 + disc) * Ivl(0.5));
        sig_max_seg[idx] = smax.hi;
        gam_seg_box[idx] = eval_gamma_seg(j, s_ivl);
        e1_seg_box[idx] = e1;
        e2_seg_box[idx] = e2;
    }

    // 2a. Local diffeomorphism & local injectivity on ALL 2048 overlapping 4-quarter-segment arcs [a, a+4] (stride 1)!
    for (int a = 0; a < N2; ++a) {
        Ivl th_lo = Ivl((double)a) * dth2;
        Ivl th_hi = Ivl((double)(a + 4)) * dth2;
        Ivl th_arc(th_lo.lo, th_hi.hi);
        Vec3 g_arc;
        for (int k = 0; k < 4; ++k) {
            int idx = (a + k) % N2;
            bool flip = (a + k >= N2);
            Vec3 b = gam_seg_box[idx];
            if (flip) { b.v[0] = -b.v[0]; b.v[1] = -b.v[1]; }
            if (k == 0) g_arc = b;
            else for (int i = 0; i < 3; ++i) g_arc.v[i] = hull(g_arc.v[i], b.v[i]);
        }
        Vec3 e1, e1p, e2, e2p;
        eval_frame_vd(th_arc, e1, e1p, e2, e2p);
        Vec3 fg = lorenz_f_sc(g_arc);
        Mat3 M;
        for (int i = 0; i < 3; ++i) {
            M.m[i][0] = INV_OMEGA_IVL * fg.v[i] + U_box * e1p.v[i] + U_box * e2p.v[i];
            M.m[i][1] = e1.v[i];
            M.m[i][2] = e2.v[i];
        }
        double Mm[3][3];
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) Mm[i][j] = M.m[i][j].mid();
        Mat3 C;
        if (!inv_mat3_point(Mm, C)) { fprintf(stderr, "Local diff inv failed at arc %d\n", a); return false; }
        Mat3 CM = mat_mul(C, M);
        double normR = 1e30;
        for (double d0 : {0.2, 0.35, 0.5, 1.0}) {
            const double ds[3] = {d0, 1.0, 1.0};
            double nr = 0.0;
            for (int i = 0; i < 3; ++i) {
                double row = 0.0;
                for (int j = 0; j < 3; ++j) {
                    Ivl ent = (Ivl(i == j ? 1.0 : 0.0) - CM.m[i][j]) * (Ivl(ds[j]) / Ivl(ds[i]));
                    row = add_up(row, ent.mag());
                }
                nr = std::max(nr, row);
            }
            normR = std::min(normR, nr);
        }
        if (!(normR < 0.95)) {
            fprintf(stderr, "Local injectivity failed at 3-half-seg arc %d: normR = %.6f\n", a, normR);
            return false;
        }
        max_local_rho = std::max(max_local_rho, normR);
        Ivl detM = M.m[0][0]*(M.m[1][1]*M.m[2][2] - M.m[1][2]*M.m[2][1])
                 - M.m[0][1]*(M.m[1][0]*M.m[2][2] - M.m[1][2]*M.m[2][0])
                 + M.m[0][2]*(M.m[1][0]*M.m[2][1] - M.m[1][1]*M.m[2][0]);
        if (!(detM.lo > 0.0)) { fprintf(stderr, "det(DPsi) <= 0 at arc %d\n", a); return false; }
        min_det_lo = std::min(min_det_lo, detM.lo);
    }

    // 2b. Global non-local injectivity for EVERY pair (i, j) with circular distance >= 4 quarter-segments!
    double min_sep_margin = 1e30;
    const int N_FULL = 2 * N2;
    for (int i = 0; i < N2; ++i) {
        const Vec3& bi = gam_seg_box[i];
        const Vec3& e1i = e1_seg_box[i];
        const Vec3& e2i = e2_seg_box[i];
        double si = sig_max_seg[i];
        for (int step = 4; step <= N2; ++step) {
            int j_full = (i + step) % N_FULL;
            int j = j_full % N2;
            bool flip = (j_full >= N2);
            Vec3 bj = gam_seg_box[j], e1j = e1_seg_box[j], e2j = e2_seg_box[j];
            if (flip) {
                bj.v[0] = -bj.v[0]; bj.v[1] = -bj.v[1];
                e1j.v[0] = -e1j.v[0]; e1j.v[1] = -e1j.v[1];
                e2j.v[0] = -e2j.v[0]; e2j.v[1] = -e2j.v[1];
            }
            double sj = sig_max_seg[j];

            Ivl d2 = sqr_ivl(bi.v[0] - bj.v[0]) + sqr_ivl(bi.v[1] - bj.v[1]) + sqr_ivl(bi.v[2] - bj.v[2]);
            Ivl dist = sqrt_ivl(d2);
            double req = mul_up(TUBE_R2, add_up(si, sj));
            if (dist.lo > req) {
                min_sep_margin = std::min(min_sep_margin, sub_dn(dist.lo, req));
                continue;
            }

            double vx = bj.v[0].mid() - bi.v[0].mid();
            double vy = bj.v[1].mid() - bi.v[1].mid();
            double vz = bj.v[2].mid() - bi.v[2].mid();
            double vn = std::sqrt(vx*vx + vy*vy + vz*vz);
            if (!(vn > 1e-12)) { fprintf(stderr, "FATAL: zero chord at i=%d step=%d\n", i, step); return false; }
            Ivl v0(vx / vn), v1(vy / vn), v2(vz / vn);
            Ivl gap = (bj.v[0] - bi.v[0]) * v0 + (bj.v[1] - bi.v[1]) * v1 + (bj.v[2] - bi.v[2]) * v2;
            Ivl p1i = e1i.v[0]*v0 + e1i.v[1]*v1 + e1i.v[2]*v2;
            Ivl p2i = e2i.v[0]*v0 + e2i.v[1]*v1 + e2i.v[2]*v2;
            Ivl p1j = e1j.v[0]*v0 + e1j.v[1]*v1 + e1j.v[2]*v2;
            Ivl p2j = e2j.v[0]*v0 + e2j.v[1]*v1 + e2j.v[2]*v2;
            Ivl rad_i = sqrt_ivl(sqr_ivl(p1i) + sqr_ivl(p2i));
            Ivl rad_j = sqrt_ivl(sqr_ivl(p1j) + sqr_ivl(p2j));
            double req_hp = mul_up(TUBE_R2, add_up(rad_i.hi, rad_j.hi));
            if (gap.lo > req_hp) {
                min_sep_margin = std::min(min_sep_margin, sub_dn(gap.lo, req_hp));
                continue;
            }
            fprintf(stderr, "FATAL: global injectivity separation failed at i=%d step=%d (gap=%.6f <= req_hp=%.6f, dist=%.6f <= req=%.6f)\n",
                    i, step, gap.lo, req_hp, dist.lo, req);
            return false;
        }
    }

    printf("[Check 2] Global tubular diffeomorphism Psi on S^1 x B_{0.070}: PASS\n");
    printf("          (min det(DPsi) >= "); print_dn(min_det_lo, 6);
    printf(", max_local_rho <= "); print_up(max_local_rho, 4);
    printf(", min_sep_margin >= "); print_sci_dn(min_sep_margin); printf(")\n");
    return true;
}

// ============================================================================
// 9. Check 3a: Global Floquet Maximum Principle Matrix (shared for all 9 obs)
// ============================================================================
struct FloquetBounds {
    double alpha1_lo, alpha2_lo, beta12_hi, beta21_hi, delta_lo;
    double P_inf_norm;     // max ||P(theta)^T||_inf
    double PinvT_inf_norm; // max ||(P(theta)^T)^{-1}||_inf
};
static FloquetBounds FLOQ_BOUNDS;

static bool verify_floquet_dichotomy() {
    const int SUB = 128; // 512 * 128 = 65536 sub-intervals on [0, pi]
    Ivl dth_seg = PI_IVL / Ivl((double)N_ORB_SEG);

    double a1_lo = 1e30, a2_lo = 1e30, b12_hi = 0.0, b21_hi = 0.0;
    double p_norm = 0.0, pinv_norm = 0.0;
    std::atomic<int> fail{0};

    #pragma omp parallel
    {
        if (fesetround(FE_UPWARD) != 0 || fegetround() != FE_UPWARD) std::abort();
        double la1 = 1e30, la2 = 1e30, lb12 = 0.0, lb21 = 0.0, lp = 0.0, lpinv = 0.0;

        #pragma omp for schedule(static)
        for (int j = 0; j < N_ORB_SEG; ++j) {
            for (int s = 0; s < SUB; ++s) {
                Ivl s_ivl(div_dn((double)s, (double)SUB), div_up((double)(s + 1), (double)SUB));
                Ivl th_ivl = ORB_SEGS[j].th0 + s_ivl * dth_seg;

                Vec3 x = eval_gamma_seg(j, s_ivl);
                Vec3 fx = lorenz_f_sc(x);
                Mat3 J = lorenz_df_sc(x);
                Vec3 e1, e1p, e2, e2p;
                eval_frame_vd(th_ivl, e1, e1p, e2, e2p);

                Mat3 M0;
                for (int i = 0; i < 3; ++i) {
                    M0.m[i][0] = INV_OMEGA_IVL * fx.v[i];
                    M0.m[i][1] = e1.v[i];
                    M0.m[i][2] = e2.v[i];
                }
                Vec3 Je1 = mat_vec(J, e1), Je2 = mat_vec(J, e2);
                Vec3 rhs1 = {{Je1.v[0] - OMEGA_IVL*e1p.v[0], Je1.v[1] - OMEGA_IVL*e1p.v[1], Je1.v[2] - OMEGA_IVL*e1p.v[2]}};
                Vec3 rhs2 = {{Je2.v[0] - OMEGA_IVL*e2p.v[0], Je2.v[1] - OMEGA_IVL*e2p.v[1], Je2.v[2] - OMEGA_IVL*e2p.v[2]}};
                Vec3 col1, col2;
                if (!solve3_ivl(M0, rhs1, col1) || !solve3_ivl(M0, rhs2, col2)) { ++fail; continue; }

                Mat2 A;
                A.m[0][0] = col1.v[1]; A.m[0][1] = col2.v[1];
                A.m[1][0] = col1.v[2]; A.m[1][1] = col2.v[2];

                Mat2 P, Pp, Pinv;
                eval_floq_P_vd(th_ivl, P, Pp);
                if (!inv_mat2_ivl(P, Pinv)) { ++fail; continue; }

                // AP_minus = A * P - omega * Pp
                Mat2 APm, At;
                for (int r = 0; r < 2; ++r)
                    for (int c = 0; c < 2; ++c)
                        APm.m[r][c] = A.m[r][0]*P.m[0][c] + A.m[r][1]*P.m[1][c] - OMEGA_IVL * Pp.m[r][c];
                for (int r = 0; r < 2; ++r)
                    for (int c = 0; c < 2; ++c)
                        At.m[r][c] = Pinv.m[r][0]*APm.m[0][c] + Pinv.m[r][1]*APm.m[1][c];

                la1 = std::min(la1, At.m[0][0].lo);
                la2 = std::min(la2, (-At.m[1][1]).lo);
                lb12 = std::max(lb12, At.m[0][1].mag());
                lb21 = std::max(lb21, At.m[1][0].mag());

                // ||P^T||_inf = max_c (|P_{0c}| + |P_{1c}|)
                lp = std::max(lp, add_up(P.m[0][0].mag(), P.m[1][0].mag()));
                lp = std::max(lp, add_up(P.m[0][1].mag(), P.m[1][1].mag()));
                // ||(P^T)^{-1}||_inf = ||(P^{-1})^T||_inf = max_c (|Pinv_{0c}| + |Pinv_{1c}|)
                lpinv = std::max(lpinv, add_up(Pinv.m[0][0].mag(), Pinv.m[1][0].mag()));
                lpinv = std::max(lpinv, add_up(Pinv.m[0][1].mag(), Pinv.m[1][1].mag()));
            }
        }
        #pragma omp critical
        {
            a1_lo = std::min(a1_lo, la1);
            a2_lo = std::min(a2_lo, la2);
            b12_hi = std::max(b12_hi, lb12);
            b21_hi = std::max(b21_hi, lb21);
            p_norm = std::max(p_norm, lp);
            pinv_norm = std::max(pinv_norm, lpinv);
        }
    }
    if (fail.load() > 0) return false;
    double delta_lo = sub_dn(mul_dn(a1_lo, a2_lo), mul_up(b12_hi, b21_hi));
    if (!(a1_lo > 0.5 && a2_lo > 10.0 && delta_lo > 5.0)) {
        fprintf(stderr, "FATAL: Floquet dichotomy failed! a1=%.6f a2=%.6f b12=%.6f b21=%.6f\n",
                a1_lo, a2_lo, b12_hi, b21_hi);
        return false;
    }
    FLOQ_BOUNDS = {a1_lo, a2_lo, b12_hi, b21_hi, delta_lo, p_norm, pinv_norm};
    printf("[Check 3a] Floquet M-matrix dichotomy on [0, pi] (%d subintervals): PASS\n", N_ORB_SEG * SUB);
    printf("           (At11 >= "); print_dn(a1_lo, 6);
    printf(", -At22 >= "); print_dn(a2_lo, 6);
    printf(", |At12| <= "); print_up(b12_hi, 6);
    printf(", |At21| <= "); print_up(b21_hi, 6);
    printf(", Delta >= "); print_dn(delta_lo, 6); printf(")\n");
    return true;
}

// ============================================================================
// 10. Per-Observable Verification: Checks 3b, 4, 5, 6!
// ============================================================================
// Smooth C^2 quintic Hermite bump chi(rho) transitioning from 1 at rho=TUBE_R1 to 0 at rho=TUBE_R2!
static void eval_bump_rho(const Ivl& rho, Ivl& chi, Ivl& dchi_drho) {
    Ivl r1(TUBE_R1), r2(TUBE_R2), dr = r2 - r1;
    if (rho.hi <= TUBE_R1) { chi = Ivl(1.0); dchi_drho = Ivl(0.0); return; }
    if (rho.lo >= TUBE_R2) { chi = Ivl(0.0); dchi_drho = Ivl(0.0); return; }
    Ivl t = (rho - r1) / dr;
    t = Ivl(std::max(0.0, t.lo), std::min(1.0, t.hi));
    auto chi_pt = [](double u) -> Ivl {
        Ivl U(u), U2 = sqr_ivl(U), U3 = U2 * U;
        return Ivl(1.0) - U3 * (Ivl(10.0) - U * (Ivl(15.0) - Ivl(6.0) * U));
    };
    chi = Ivl(chi_pt(t.hi).lo, chi_pt(t.lo).hi);
    chi = Ivl(std::max(0.0, chi.lo), std::min(1.0, chi.hi));
    // d(chi)/dt = -30 * t^2 * (1 - t)^2; d(chi)/drho = (-30 / dr) * (t*(1-t))^2
    Ivl plo = Ivl(t.lo) * (Ivl(1.0) - Ivl(t.lo));
    Ivl phi = Ivl(t.hi) * (Ivl(1.0) - Ivl(t.hi));
    Ivl pr = hull(plo, phi);
    if (t.lo <= 0.5 && 0.5 <= t.hi) pr = hull(pr, Ivl(0.25));
    dchi_drho = (Ivl(-30.0) / dr) * sqr_ivl(pr);
}

// Helper: Jet2 3x3 linear solve M(theta) * v(theta) = b(theta)
static bool solve3_jet2(const Jet2 M[3][3], const Jet2 b[3], Jet2 v[3]) {
    Mat3 M0; Vec3 b0, v0;
    for (int i = 0; i < 3; ++i) {
        b0.v[i] = b[i].v;
        for (int j = 0; j < 3; ++j) M0.m[i][j] = M[i][j].v;
    }
    if (!solve3_ivl(M0, b0, v0)) return false;
    // M v' = b' - M' v
    Vec3 rhs1, v1;
    for (int i = 0; i < 3; ++i) {
        Ivl s = b[i].d;
        for (int j = 0; j < 3; ++j) s = s - M[i][j].d * v0.v[j];
        rhs1.v[i] = s;
    }
    if (!solve3_ivl(M0, rhs1, v1)) return false;
    // M v'' = b'' - 2 M' v' - M'' v
    Vec3 rhs2, v2;
    for (int i = 0; i < 3; ++i) {
        Ivl s = b[i].dd;
        for (int j = 0; j < 3; ++j) s = s - Ivl(2.0) * M[i][j].d * v1.v[j] - M[i][j].dd * v0.v[j];
        rhs2.v[i] = s;
    }
    if (!solve3_ivl(M0, rhs2, v2)) return false;
    for (int i = 0; i < 3; ++i) v[i] = Jet2(v0.v[i], v1.v[i], v2.v[i]);
    return true;
}

static bool eval_residual_jet2(int j, const Ivl& s_ivl, const Poly3D& Dpoly, const ObsCert& cert,
                               Jet2 r_out[2], Jet2 b_out[2]) {
    Ivl dth_seg = PI_IVL / Ivl((double)N_ORB_SEG);
    Ivl th_ivl = ORB_SEGS[j].th0 + s_ivl * dth_seg;

    Jet2 g[3], e1[3], e2[3], e1p[3], e2p[3];
    eval_gamma_jet2_seg(j, s_ivl, g);
    eval_frame_jet2(th_ivl, e1, e2, e1p, e2p);

    // f(gamma) = omega * gamma'
    Jet2 fx[3] = { Jet2(OMEGA_IVL)*g[0], Jet2(OMEGA_IVL)*g[1], Jet2(OMEGA_IVL)*g[2] };
    // Actually fx = lorenz_f_sc(g) directly as Jet2!
    fx[0] = Jet2(Ivl(10.0)) * (g[1] - g[0]);
    fx[1] = Jet2(Ivl(3.0)) * g[0] - g[1] - Jet2(Ivl(20.0)) * g[0] * g[2];
    fx[2] = Jet2(Ivl(20.0)) * g[0] * g[1] - Jet2(BETA) * g[2] - Jet2(Ivl(10.0) / Ivl(3.0));

    // M0 = [fx / omega, e1, e2]
    Jet2 M0[3][3];
    for (int i = 0; i < 3; ++i) {
        M0[i][0] = Jet2(INV_OMEGA_IVL) * fx[i];
        M0[i][1] = e1[i];
        M0[i][2] = e2[i];
    }
    // Df(g) as Jet2
    Jet2 J[3][3];
    J[0][0] = Jet2(Ivl(-10.0)); J[0][1] = Jet2(Ivl(10.0)); J[0][2] = Jet2(Ivl(0.0));
    J[1][0] = Jet2(Ivl(3.0)) - Jet2(Ivl(20.0)) * g[2]; J[1][1] = Jet2(Ivl(-1.0)); J[1][2] = Jet2(Ivl(-20.0)) * g[0];
    J[2][0] = Jet2(Ivl(20.0)) * g[1]; J[2][1] = Jet2(Ivl(20.0)) * g[0]; J[2][2] = Jet2(-BETA);

    Jet2 rhs1[3], rhs2[3], col1[3], col2[3];
    for (int i = 0; i < 3; ++i) {
        rhs1[i] = J[i][0]*e1[0] + J[i][1]*e1[1] + J[i][2]*e1[2] - Jet2(OMEGA_IVL) * e1p[i];
        rhs2[i] = J[i][0]*e2[0] + J[i][1]*e2[1] + J[i][2]*e2[2] - Jet2(OMEGA_IVL) * e2p[i];
    }
    if (!solve3_jet2(M0, rhs1, col1) || !solve3_jet2(M0, rhs2, col2)) return false;

    Jet2 Dval, gD[3];
    Dpoly.eval_val_grad_jet2(g, Dval, gD);
    Jet2 psi0p = Jet2(INV_OMEGA_IVL) * Dval;
    b_out[0] = gD[0]*e1[0] + gD[1]*e1[1] + gD[2]*e1[2] - col1[0] * psi0p;
    b_out[1] = gD[0]*e2[0] + gD[1]*e2[1] + gD[2]*e2[2] - col2[0] * psi0p;

    // Evaluate ahat and ahat' as Jet2 (shared sincos across a0 and a1!)
    Ivl v0(cert.a0_C[0]), d1_0(0.0), d2_0(0.0), d3_0(0.0);
    Ivl v1(cert.a1_C[0]), d1_1(0.0), d2_1(0.0), d3_1(0.0);
    for (int i = 1; i < ADJ_A_N; ++i) {
        int k = ADJ_A_K[i];
        Ivl sk, ck;
        sincos_ivl(Ivl((double)k) * th_ivl, sk, ck);
        Ivl kv((double)k), k2((double)(k*k)), k3((double)(k*k*k));
        Ivl c0(cert.a0_C[i]), s0(cert.a0_S[i]);
        Ivl t0_0 = c0 * ck + s0 * sk, t1_0 = -c0 * sk + s0 * ck;
        v0 = v0 + t0_0; d1_0 = d1_0 + kv * t1_0; d2_0 = d2_0 - k2 * t0_0; d3_0 = d3_0 - k3 * t1_0;
        Ivl c1(cert.a1_C[i]), s1(cert.a1_S[i]);
        Ivl t0_1 = c1 * ck + s1 * sk, t1_1 = -c1 * sk + s1 * ck;
        v1 = v1 + t0_1; d1_1 = d1_1 + kv * t1_1; d2_1 = d2_1 - k2 * t0_1; d3_1 = d3_1 - k3 * t1_1;
    }
    Jet2 ah0(v0, d1_0, d2_0), ah0p(d1_0, d2_0, d3_0);
    Jet2 ah1(v1, d1_1, d2_1), ah1p(d1_1, d2_1, d3_1);

    // r = b - omega * ah' - A^T * ah
    // A = [[col1[1], col2[1]], [col1[2], col2[2]]]
    // A^T * ah = [col1[1]*ah0 + col1[2]*ah1,  col2[1]*ah0 + col2[2]*ah1]
    r_out[0] = b_out[0] - Jet2(OMEGA_IVL) * ah0p - (col1[1] * ah0 + col1[2] * ah1);
    r_out[1] = b_out[1] - Jet2(OMEGA_IVL) * ah1p - (col2[1] * ah0 + col2[2] * ah1);
    return true;
}

// Evaluate gamma(theta) allowing s_ivl in [-0.5, 1.5] to smoothly straddle segment boundaries!
static Vec3 eval_gamma_wrap(int j, const Ivl& s_ivl) {
    auto eval_shifted = [&](int idx, const Ivl& si) -> Vec3 {
        bool flip = false;
        if (idx < 0) { idx += N_ORB_SEG; flip = true; }
        else if (idx >= N_ORB_SEG) { idx -= N_ORB_SEG; flip = true; }
        Vec3 v = eval_gamma_seg(idx, si);
        if (flip) { v.v[0] = -v.v[0]; v.v[1] = -v.v[1]; }
        return v;
    };
    if (s_ivl.lo >= 0.0 && s_ivl.hi <= 1.0) return eval_gamma_seg(j, s_ivl);
    if (s_ivl.lo < 0.0 && s_ivl.hi <= 1.0) {
        Vec3 a = eval_shifted(j - 1, Ivl(add_dn(s_ivl.lo, 1.0), 1.0));
        if (s_ivl.hi <= 0.0) return eval_shifted(j - 1, Ivl(add_dn(s_ivl.lo, 1.0), add_up(s_ivl.hi, 1.0)));
        Vec3 b = eval_gamma_seg(j, Ivl(0.0, s_ivl.hi));
        return {{hull(a.v[0], b.v[0]), hull(a.v[1], b.v[1]), hull(a.v[2], b.v[2])}};
    }
    if (s_ivl.lo >= 0.0 && s_ivl.hi > 1.0) {
        if (s_ivl.lo >= 1.0) return eval_shifted(j + 1, Ivl(sub_dn(s_ivl.lo, 1.0), sub_up(s_ivl.hi, 1.0)));
        Vec3 a = eval_gamma_seg(j, Ivl(s_ivl.lo, 1.0));
        Vec3 b = eval_shifted(j + 1, Ivl(0.0, sub_up(s_ivl.hi, 1.0)));
        return {{hull(a.v[0], b.v[0]), hull(a.v[1], b.v[1]), hull(a.v[2], b.v[2])}};
    }
    // Covers [-0.5, 1.5] spanning 3 segments
    Vec3 a = eval_shifted(j - 1, Ivl(add_dn(s_ivl.lo, 1.0), 1.0));
    Vec3 b = eval_gamma_seg(j, Ivl(0.0, 1.0));
    Vec3 c = eval_shifted(j + 1, Ivl(0.0, sub_up(s_ivl.hi, 1.0)));
    return {{hull(hull(a.v[0], b.v[0]), c.v[0]),
             hull(hull(a.v[1], b.v[1]), c.v[1]),
             hull(hull(a.v[2], b.v[2]), c.v[2])}};
}

// Parameterized Krawczyk test: proves box X is strictly contained in tube T_{r2} = Psi(S^1 x B_{r2})!
static bool box_strictly_inside_tube(const Vec3& box, const std::vector<Vec3>& full_gam_mid, double r2_limit) {
    // 1. Find closest segment center in [0, 2*pi) (1024 segments!)
    double mx = box.v[0].mid(), my = box.v[1].mid(), mz = box.v[2].mid();
    int best_idx = -1;
    double best_d2 = 1e30;
    for (int k = 0; k < 2 * N_ORB_SEG; ++k) {
        double dx = mx - full_gam_mid[k].v[0].mid();
        double dy = my - full_gam_mid[k].v[1].mid();
        double dz = mz - full_gam_mid[k].v[2].mid();
        double d2 = dx*dx + dy*dy + dz*dz;
        if (d2 < best_d2) { best_d2 = d2; best_idx = k; }
    }
    // Quick reject: if midpoint is clearly outside tube radius
    double box_rad = std::sqrt(box.v[0].rad()*box.v[0].rad() + box.v[1].rad()*box.v[1].rad() + box.v[2].rad()*box.v[2].rad());
    if (std::sqrt(best_d2) + box_rad > r2_limit * 1.15) return false;

    // Work in half-period [0, pi) by applying S if best_idx >= N_ORB_SEG!
    Vec3 X = box;
    int seg_j = best_idx;
    if (best_idx >= N_ORB_SEG) {
        seg_j = best_idx - N_ORB_SEG;
        X.v[0] = -X.v[0]; X.v[1] = -X.v[1];
    }
    Ivl dth_seg = PI_IVL / Ivl((double)N_ORB_SEG);

    // 2. Refine floating-point approximate preimage q0 = (s0, u1_0, u2_0) inside segment seg_j (s0 in [0, 1])
    double s0 = 0.5, u1_0 = 0.0, u2_0 = 0.0;
    double Xm[3] = {X.v[0].mid(), X.v[1].mid(), X.v[2].mid()};
    for (int it = 0; it < 4; ++it) {
        if (s0 < 0.0) { s0 += 1.0; seg_j -= 1; if (seg_j < 0) { seg_j += N_ORB_SEG; X.v[0] = -X.v[0]; X.v[1] = -X.v[1]; Xm[0] = -Xm[0]; Xm[1] = -Xm[1]; } }
        if (s0 > 1.0) { s0 -= 1.0; seg_j += 1; if (seg_j >= N_ORB_SEG) { seg_j -= N_ORB_SEG; X.v[0] = -X.v[0]; X.v[1] = -X.v[1]; Xm[0] = -Xm[0]; Xm[1] = -Xm[1]; } }
        Vec3 g = eval_gamma_seg(seg_j, Ivl(s0));
        Ivl th = ORB_SEGS[seg_j].th0 + Ivl(s0) * dth_seg;
        Vec3 e1, e1p, e2, e2p;
        eval_frame_vd(th, e1, e1p, e2, e2p);
        Vec3 fg = lorenz_f_sc(g);
        // Psi(s, u1, u2) - Xm = 0; dPsi/ds = dth_seg * (fg/omega + u1 e1' + u2 e2')
        double F[3], Jm[3][3];
        for (int i = 0; i < 3; ++i) {
            F[i] = g.v[i].mid() + u1_0 * e1.v[i].mid() + u2_0 * e2.v[i].mid() - Xm[i];
            Jm[i][0] = dth_seg.mid() * (INV_OMEGA_IVL.mid() * fg.v[i].mid() + u1_0 * e1p.v[i].mid() + u2_0 * e2p.v[i].mid());
            Jm[i][1] = e1.v[i].mid();
            Jm[i][2] = e2.v[i].mid();
        }
        Mat3 C;
        if (!inv_mat3_point(Jm, C)) return false;
        double dq[3] = {0, 0, 0};
        for (int i = 0; i < 3; ++i)
            for (int c = 0; c < 3; ++c) dq[i] += C.m[i][c].mid() * F[c];
        s0 -= dq[0]; u1_0 -= dq[1]; u2_0 -= dq[2];
    }
    if (s0 < 0.02 || s0 > 0.98) {
        // Re-wrap if close to segment boundary, or wait: if very close to boundary, still valid if q_s in [0, 1]!
        if (s0 < 0.0) { s0 += 1.0; seg_j -= 1; if (seg_j < 0) { seg_j += N_ORB_SEG; X.v[0] = -X.v[0]; X.v[1] = -X.v[1]; } }
        if (s0 > 1.0) { s0 -= 1.0; seg_j += 1; if (seg_j >= N_ORB_SEG) { seg_j -= N_ORB_SEG; X.v[0] = -X.v[0]; X.v[1] = -X.v[1]; } }
    }
    if (!(s0 >= 0.0 && s0 <= 1.0)) return false;
    if (u1_0*u1_0 + u2_0*u2_0 >= r2_limit * r2_limit * 0.999) return false;

    // 3. Build candidate parameter box q = (s_ivl, u1_ivl, u2_ivl) around (s0, u1_0, u2_0)
    // Estimate required radii from C * (Psi(q0) - X)
    Vec3 g0 = eval_gamma_seg(seg_j, Ivl(s0));
    Ivl th0 = ORB_SEGS[seg_j].th0 + Ivl(s0) * dth_seg;
    Vec3 e1_0, e1p_0, e2_0, e2p_0;
    eval_frame_vd(th0, e1_0, e1p_0, e2_0, e2p_0);
    Vec3 fg0 = lorenz_f_sc(g0);
    double J0[3][3];
    for (int i = 0; i < 3; ++i) {
        J0[i][0] = dth_seg.mid() * (INV_OMEGA_IVL.mid() * fg0.v[i].mid() + u1_0 * e1p_0.v[i].mid() + u2_0 * e2p_0.v[i].mid());
        J0[i][1] = e1_0.v[i].mid();
        J0[i][2] = e2_0.v[i].mid();
    }
    Mat3 C;
    if (!inv_mat3_point(J0, C)) return false;

    Vec3 res0;
    for (int i = 0; i < 3; ++i)
        res0.v[i] = g0.v[i] + Ivl(u1_0) * e1_0.v[i] + Ivl(u2_0) * e2_0.v[i] - X.v[i];
    Vec3 Cres0 = mat_vec(C, res0);

    double rs  = mul_up(1.5, Cres0.v[0].mag()) + 1e-10;
    double ru1 = mul_up(1.5, Cres0.v[1].mag()) + 1e-10;
    double ru2 = mul_up(1.5, Cres0.v[2].mag()) + 1e-10;
    Ivl s_box(sub_dn(s0, rs), add_up(s0, rs));
    if (s_box.lo < -0.5 || s_box.hi > 1.5) return false;
    Ivl u1_box(sub_dn(u1_0, ru1), add_up(u1_0, ru1));
    Ivl u2_box(sub_dn(u2_0, ru2), add_up(u2_0, ru2));
    if (!((sqr_ivl(u1_box) + sqr_ivl(u2_box)).hi < mul_dn(r2_limit, r2_limit))) return false;

    // 4. Evaluate DPsi over q = (s_box, u1_box, u2_box) and verify Krawczyk inclusion!
    Vec3 g_all = eval_gamma_wrap(seg_j, s_box);
    Ivl th_all = ORB_SEGS[seg_j].th0 + s_box * dth_seg;
    Vec3 e1_a, e1p_a, e2_a, e2p_a;
    eval_frame_vd(th_all, e1_a, e1p_a, e2_a, e2p_a);
    Vec3 fg_a = lorenz_f_sc(g_all);
    Mat3 J_all;
    for (int i = 0; i < 3; ++i) {
        J_all.m[i][0] = dth_seg * (INV_OMEGA_IVL * fg_a.v[i] + u1_box * e1p_a.v[i] + u2_box * e2p_a.v[i]);
        J_all.m[i][1] = e1_a.v[i];
        J_all.m[i][2] = e2_a.v[i];
    }
    Mat3 CJ = mat_mul(C, J_all);
    Mat3 I_m_CJ;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) I_m_CJ.m[i][j] = Ivl(i == j ? 1.0 : 0.0) - CJ.m[i][j];
    Vec3 dq_box = {{s_box - Ivl(s0), u1_box - Ivl(u1_0), u2_box - Ivl(u2_0)}};
    Vec3 rem = mat_vec(I_m_CJ, dq_box);
    Ivl K0 = Ivl(s0) - Cres0.v[0] + rem.v[0];
    Ivl K1 = Ivl(u1_0) - Cres0.v[1] + rem.v[1];
    Ivl K2 = Ivl(u2_0) - Cres0.v[2] + rem.v[2];
    return (s_box.lo < K0.lo && K0.hi < s_box.hi &&
            u1_box.lo < K1.lo && K1.hi < u1_box.hi &&
            u2_box.lo < K2.lo && K2.hi < u2_box.hi);
}

// Exact cancellation-free solve for v = (theta_dot, u1_dot, u2_dot) satisfying M * v = f_sc(g + delta)!
// Uses M * [omega; 0; 0] = f_sc(g) + omega*(u1*e1' + u2*e2') and exact quadratic identity for f_sc(g+delta)-f_sc(g)!
static bool solve_flow_v_exact(const Mat3& M, const Vec3& g, const Vec3& e1, const Vec3& e2,
                               const Vec3& e1p, const Vec3& e2p, const Ivl& u1, const Ivl& u2, Vec3& v_out) {
    Vec3 del = {{u1*e1.v[0] + u2*e2.v[0], u1*e1.v[1] + u2*e2.v[1], u1*e1.v[2] + u2*e2.v[2]}};
    Mat3 Jg = lorenz_df_sc(g);
    Vec3 df_lin = mat_vec(Jg, del);
    Vec3 rhs;
    rhs.v[0] = df_lin.v[0] - OMEGA_IVL * (u1*e1p.v[0] + u2*e2p.v[0]);
    rhs.v[1] = df_lin.v[1] - Ivl(20.0)*del.v[0]*del.v[2] - OMEGA_IVL * (u1*e1p.v[1] + u2*e2p.v[1]);
    rhs.v[2] = df_lin.v[2] + Ivl(20.0)*del.v[0]*del.v[1] - OMEGA_IVL * (u1*e1p.v[2] + u2*e2p.v[2]);
    Vec3 dv;
    if (!solve3_ivl(M, rhs, dv)) return false;
    v_out.v[0] = OMEGA_IVL + dv.v[0];
    v_out.v[1] = dv.v[1];
    v_out.v[2] = dv.v[2];
    return true;
}

static bool verify_observable(int obs_idx, const std::vector<Vec3>& full_gam_mid) {
    auto t0 = std::chrono::steady_clock::now();
    const ObsCert& cert = OBS_CERTS[obs_idx];
    Poly3D Dpoly;
    Dpoly.build_from_cert(obs_idx);
    Ivl dth_seg = PI_IVL / Ivl((double)N_ORB_SEG);

    // ------------------------------------------------------------------------
    // Check 3b: Enclose psi0(theta), psi0'(theta), and residual r(theta) via Jet2!
    // ------------------------------------------------------------------------
    std::vector<Ivl> psi0_seg(N_ORB_SEG);
    std::vector<Ivl> psi0_fwd(N_ORB_SEG + 1), psi0_bwd(N_ORB_SEG + 1);
    std::vector<Ivl> D_seg_val(N_ORB_SEG);
    const int SUB_PSI0 = 32;
    Ivl inv_sub_psi0 = Ivl(1.0) / Ivl((double)SUB_PSI0);
    psi0_fwd[0] = Ivl(0.0);
    std::vector<Ivl> seg_ints(N_ORB_SEG);
    for (int j = 0; j < N_ORB_SEG; ++j) {
        Ivl seg_int(0.0), seg_D_hull;
        for (int s = 0; s < SUB_PSI0; ++s) {
            Ivl s_ivl(div_dn((double)s, (double)SUB_PSI0), div_up((double)(s + 1), (double)SUB_PSI0));
            Vec3 x = eval_gamma_seg(j, s_ivl);
            Ivl Dv = Dpoly.eval_centered(x);
            seg_int = seg_int + Dv * (dth_seg * inv_sub_psi0) * INV_OMEGA_IVL;
            seg_D_hull = (s == 0) ? Dv : hull(seg_D_hull, Dv);
        }
        seg_ints[j] = seg_int;
        D_seg_val[j] = seg_D_hull;
        psi0_fwd[j + 1] = psi0_fwd[j] + seg_int;
    }
    // Backward from pi (exact boundary condition psi0(pi) = 0!)
    psi0_bwd[N_ORB_SEG] = Ivl(0.0);
    for (int j = N_ORB_SEG - 1; j >= 0; --j) {
        psi0_bwd[j] = psi0_bwd[j + 1] - seg_ints[j];
    }
    double max_psi0 = 0.0;
    for (int j = 0; j < N_ORB_SEG; ++j) {
        Ivl p0, p1;
        if (!intersect(psi0_fwd[j], psi0_bwd[j], p0) || !intersect(psi0_fwd[j+1], psi0_bwd[j+1], p1)) {
            fprintf(stderr, "FATAL [%s]: psi0 fwd/bwd disjoint at seg %d!\n", cert.name, j);
            return false;
        }
        // On segment j, psi0(theta) = psi0(th_j) + int_{th_j}^{theta} D/omega
        Ivl drift = D_seg_val[j] * dth_seg * INV_OMEGA_IVL * Ivl(0.0, 1.0);
        Ivl enc1 = p0 + drift;
        Ivl enc2 = p1 - drift;
        Ivl enc;
        if (!intersect(enc1, enc2, enc)) enc = hull(p0, p1);
        psi0_seg[j] = enc;
        max_psi0 = std::max(max_psi0, enc.mag());
    }

    // Residual bound ||P^T r(theta)||_inf using Jet2 Taylor expansion on 512 * 512 = 262144 sub-intervals!
    const int SUB_RES = 512;
    double r_max_0 = 0.0, r_max_1 = 0.0;
    double rt_max_0 = 0.0, rt_max_1 = 0.0;
    std::atomic<int> res_fail{0};
    #pragma omp parallel
    {
        if (fesetround(FE_UPWARD) != 0 || fegetround() != FE_UPWARD) std::abort();
        double lr0 = 0.0, lr1 = 0.0, lrt0 = 0.0, lrt1 = 0.0;
        #pragma omp for schedule(static)
        for (int j = 0; j < N_ORB_SEG; ++j) {
            for (int s = 0; s < SUB_RES; ++s) {
                Ivl s_ivl(div_dn((double)s, (double)SUB_RES), div_up((double)(s + 1), (double)SUB_RES));
                double sm = s_ivl.mid();
                Ivl h_th = (s_ivl - Ivl(sm)) * dth_seg;
                Jet2 r_mid[2], b_mid[2], r_all[2], b_all[2];
                if (!eval_residual_jet2(j, Ivl(sm), Dpoly, cert, r_mid, b_mid) ||
                    !eval_residual_jet2(j, s_ivl, Dpoly, cert, r_all, b_all)) {
                    ++res_fail; continue;
                }
                Ivl h2 = sqr_ivl(h_th) * Ivl(0.5);
                Ivl e0 = r_mid[0].v + r_mid[0].d * h_th + r_all[0].dd * h2;
                Ivl e1 = r_mid[1].v + r_mid[1].d * h_th + r_all[1].dd * h2;
                lr0 = std::max(lr0, e0.mag());
                lr1 = std::max(lr1, e1.mag());
                // Component-wise r_tilde = P(theta)^T * r(theta)!
                Ivl th_ivl = ORB_SEGS[j].th0 + s_ivl * dth_seg;
                Mat2 P, Pp_u;
                eval_floq_P_vd(th_ivl, P, Pp_u);
                Ivl rt0 = P.m[0][0] * e0 + P.m[1][0] * e1;
                Ivl rt1 = P.m[0][1] * e0 + P.m[1][1] * e1;
                lrt0 = std::max(lrt0, rt0.mag());
                lrt1 = std::max(lrt1, rt1.mag());
            }
        }
        #pragma omp critical
        {
            r_max_0 = std::max(r_max_0, lr0);
            r_max_1 = std::max(r_max_1, lr1);
            rt_max_0 = std::max(rt_max_0, lrt0);
            rt_max_1 = std::max(rt_max_1, lrt1);
        }
    }
    if (res_fail.load() > 0) return false;

    // Apply exact component-wise Floquet M-matrix maximum principle to bound w = P^T e:
    //   |w_1| <= M1 = (alpha2 * rt_max_0 + beta21 * rt_max_1) / Delta
    //   |w_2| <= M2 = (beta12 * rt_max_0 + alpha1 * rt_max_1) / Delta
    double r_inf = std::max(r_max_0, r_max_1);
    double M1 = div_up(add_up(mul_up(FLOQ_BOUNDS.alpha2_lo, rt_max_0), mul_up(FLOQ_BOUNDS.beta21_hi, rt_max_1)), FLOQ_BOUNDS.delta_lo);
    double M2 = div_up(add_up(mul_up(FLOQ_BOUNDS.beta12_hi, rt_max_0), mul_up(FLOQ_BOUNDS.alpha1_lo, rt_max_1)), FLOQ_BOUNDS.delta_lo);
    Ivl w1_ivl(-M1, M1), w2_ivl(-M2, M2);
    Ivl err_r0_ivl(-r_max_0, r_max_0), err_r1_ivl(-r_max_1, r_max_1);
    double t_c3b = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("  [%s] Check 3b: |psi0|<=", cert.name); print_sci_up(max_psi0);
    printf(", |r|<="); print_sci_up(r_inf);
    printf(", M1<="); print_sci_up(M1);
    printf(", M2<="); print_sci_up(M2);
    printf(" (elapsed=%.2fs)\n", t_c3b);
    fflush(stdout);

    // Helper: precompute ALL theta-only quantities on (j, s_ivl) ONCE per theta slice!
    struct ThetaSlice {
        Vec3 g, fg, e1, e1p, e2, e2p;
        Vec3 gm_pt, e1m, e2m; // midpoint of s_ivl for intrinsic centered form!
        Ivl a0, a1, a0p, a1p, psi0p, psi0;
        double wg;
    };
    auto build_slice = [&](int j, const Ivl& s_ivl, ThetaSlice& ts) -> bool {
        Ivl th_ivl = ORB_SEGS[j].th0 + s_ivl * dth_seg;
        ts.g = eval_gamma_seg(j, s_ivl);
        ts.fg = lorenz_f_sc(ts.g);
        eval_frame_vd(th_ivl, ts.e1, ts.e1p, ts.e2, ts.e2p);
        double sm = s_ivl.mid();
        Ivl th_m = ORB_SEGS[j].th0 + Ivl(sm) * dth_seg;
        ts.gm_pt = eval_gamma_seg(j, Ivl(sm));
        Vec3 e1pm_u, e2pm_u;
        eval_frame_vd(th_m, ts.e1m, e1pm_u, ts.e2m, e2pm_u);

        Ivl ah0, ah0p, ah1, ah1p;
        eval_adj_vd(th_ivl, cert, ah0, ah0p, ah1, ah1p);

        // Exact per-slice Floquet error e = (P^{-1})^T * w and A^T e = (P^{-1} A)^T * w!
        Mat2 P, Pp_u, Pinv;
        eval_floq_P_vd(th_ivl, P, Pp_u);
        if (!inv_mat2_ivl(P, Pinv)) return false;
        Ivl e0 = Pinv.m[0][0] * w1_ivl + Pinv.m[1][0] * w2_ivl;
        Ivl e1_err = Pinv.m[0][1] * w1_ivl + Pinv.m[1][1] * w2_ivl;
        ts.a0 = ah0 + e0; ts.a1 = ah1 + e1_err;

        Mat3 M0, J0 = lorenz_df_sc(ts.g);
        for (int i = 0; i < 3; ++i) {
            M0.m[i][0] = INV_OMEGA_IVL * ts.fg.v[i]; M0.m[i][1] = ts.e1.v[i]; M0.m[i][2] = ts.e2.v[i];
        }
        Vec3 Je1 = mat_vec(J0, ts.e1), Je2 = mat_vec(J0, ts.e2), col1, col2;
        Vec3 r1_0 = {{Je1.v[0]-OMEGA_IVL*ts.e1p.v[0], Je1.v[1]-OMEGA_IVL*ts.e1p.v[1], Je1.v[2]-OMEGA_IVL*ts.e1p.v[2]}};
        Vec3 r2_0 = {{Je2.v[0]-OMEGA_IVL*ts.e2p.v[0], Je2.v[1]-OMEGA_IVL*ts.e2p.v[1], Je2.v[2]-OMEGA_IVL*ts.e2p.v[2]}};
        if (!solve3_ivl(M0, r1_0, col1) || !solve3_ivl(M0, r2_0, col2)) return false;

        // B = (P^{-1} A)^T = A^T (P^{-1})^T so A^T e = B * w (cancels stiff stable mode against tiny M2!)
        // A = [[col1[1], col2[1]], [col1[2], col2[2]]]
        Ivl PA00 = Pinv.m[0][0]*col1.v[1] + Pinv.m[0][1]*col1.v[2];
        Ivl PA01 = Pinv.m[0][0]*col2.v[1] + Pinv.m[0][1]*col2.v[2];
        Ivl PA10 = Pinv.m[1][0]*col1.v[1] + Pinv.m[1][1]*col1.v[2];
        Ivl PA11 = Pinv.m[1][0]*col2.v[1] + Pinv.m[1][1]*col2.v[2];
        // (P^{-1} A)^T * w = [PA00*w1 + PA10*w2,  PA01*w1 + PA11*w2]
        Ivl ATe0 = PA00 * w1_ivl + PA10 * w2_ivl;
        Ivl ATe1 = PA01 * w1_ivl + PA11 * w2_ivl;
        Ivl ep0 = INV_OMEGA_IVL * (err_r0_ivl - ATe0);
        Ivl ep1 = INV_OMEGA_IVL * (err_r1_ivl - ATe1);
        ts.a0p = ah0p + ep0; ts.a1p = ah1p + ep1;
        ts.psi0p = INV_OMEGA_IVL * Dpoly.eval_centered(ts.g);
        ts.psi0 = psi0_seg[j];
        double we = std::max({ts.e1.v[0].wid(), ts.e1.v[1].wid(), ts.e1.v[2].wid(),
                              ts.e2.v[0].wid(), ts.e2.v[1].wid(), ts.e2.v[2].wid()});
        ts.wg = std::max({ts.g.v[0].wid(), ts.g.v[1].wid(), ts.g.v[2].wid(), we});
        return true;
    };

    // ------------------------------------------------------------------------
    // Check 4: Inner convexity core ||u|| <= r0 -> Hess(F) > 0!
    // ------------------------------------------------------------------------
    double min_H11 = 1e30, min_detH = 1e30;
    std::atomic<int> inner_fail{0};
    std::atomic<long long> inner_nodes{0};
    const int SUB_TH_IN = 2; // 1024 top-level slices; adaptively refines only where H_min is small!

    #pragma omp parallel
    {
        if (fesetround(FE_UPWARD) != 0 || fegetround() != FE_UPWARD) std::abort();
        double l_H11 = 1e30, l_detH = 1e30;

        auto check_inner_box = [&](auto&& self, int j, const Ivl& s_ivl, const ThetaSlice& ts,
                                   const Ivl& u1, const Ivl& u2, int depth) -> bool {
            if (inner_fail.load() > 0) return true;
            if (add_dn(sqr_ivl(u1).lo, sqr_ivl(u2).lo) > mul_up(TUBE_R0, TUBE_R0)) return true;
            ++inner_nodes;

            Vec3 x = {{ts.g.v[0] + u1*ts.e1.v[0] + u2*ts.e2.v[0],
                       ts.g.v[1] + u1*ts.e1.v[1] + u2*ts.e2.v[1],
                       ts.g.v[2] + u1*ts.e1.v[2] + u2*ts.e2.v[2]}};
            Mat3 M;
            for (int i = 0; i < 3; ++i) {
                M.m[i][0] = INV_OMEGA_IVL * ts.fg.v[i] + u1*ts.e1p.v[i] + u2*ts.e2p.v[i];
                M.m[i][1] = ts.e1.v[i];
                M.m[i][2] = ts.e2.v[i];
            }
            Vec3 v, v1, v2, v11, v12, v22;
            if (!solve_flow_v_exact(M, ts.g, ts.e1, ts.e2, ts.e1p, ts.e2p, u1, u2, v)) return false;
            Mat3 Jx = lorenz_df_sc(x);
            Vec3 Jxe1 = mat_vec(Jx, ts.e1), Jxe2 = mat_vec(Jx, ts.e2);
            Vec3 b1 = {{Jxe1.v[0] - v.v[0]*ts.e1p.v[0], Jxe1.v[1] - v.v[0]*ts.e1p.v[1], Jxe1.v[2] - v.v[0]*ts.e1p.v[2]}};
            Vec3 b2 = {{Jxe2.v[0] - v.v[0]*ts.e2p.v[0], Jxe2.v[1] - v.v[0]*ts.e2p.v[1], Jxe2.v[2] - v.v[0]*ts.e2p.v[2]}};
            if (!solve3_ivl(M, b1, v1) || !solve3_ivl(M, b2, v2)) return false;

            Vec3 d2_11 = lorenz_d2f_sc(ts.e1, ts.e1), d2_12 = lorenz_d2f_sc(ts.e1, ts.e2), d2_22 = lorenz_d2f_sc(ts.e2, ts.e2);
            Vec3 b11 = {{d2_11.v[0] - Ivl(2.0)*v1.v[0]*ts.e1p.v[0], d2_11.v[1] - Ivl(2.0)*v1.v[0]*ts.e1p.v[1], d2_11.v[2] - Ivl(2.0)*v1.v[0]*ts.e1p.v[2]}};
            Vec3 b12 = {{d2_12.v[0] - v1.v[0]*ts.e2p.v[0] - v2.v[0]*ts.e1p.v[0],
                         d2_12.v[1] - v1.v[0]*ts.e2p.v[1] - v2.v[0]*ts.e1p.v[1],
                         d2_12.v[2] - v1.v[0]*ts.e2p.v[2] - v2.v[0]*ts.e1p.v[2]}};
            Vec3 b22 = {{d2_22.v[0] - Ivl(2.0)*v2.v[0]*ts.e2p.v[0], d2_22.v[1] - Ivl(2.0)*v2.v[0]*ts.e2p.v[1], d2_22.v[2] - Ivl(2.0)*v2.v[0]*ts.e2p.v[2]}};
            if (!solve3_ivl(M, b11, v11) || !solve3_ivl(M, b12, v12) || !solve3_ivl(M, b22, v22)) return false;

            Mat3 HD;
            Dpoly.eval_hess_centered(x, HD);

            // Compute approximate eigenbasis Q = [[c, -s], [s, c]] of midpoint 2x2 Hessian to eliminate
            // stiff-vs-soft eigenvalue cancellation in det(H)! (Q invertible => H > 0 iff Q^T H Q > 0)
            double m11 = 0.0, m12 = 0.0, m22 = 0.0;
            for (int r = 0; r < 3; ++r) {
                for (int c = 0; c < 3; ++c) {
                    double hrc = HD.m[r][c].mid();
                    m11 += ts.e1.v[r].mid() * hrc * ts.e1.v[c].mid();
                    m12 += ts.e1.v[r].mid() * hrc * ts.e2.v[c].mid();
                    m22 += ts.e2.v[r].mid() * hrc * ts.e2.v[c].mid();
                }
            }
            double ang = 0.5 * std::atan2(2.0 * m12, m11 - m22);
            double qc = std::cos(ang), qs = std::sin(ang);
            Ivl Qc(qc), Qs(qs);
            if (!((sqr_ivl(Qc) + sqr_ivl(Qs)).lo > 0.5)) return false; // rigorously invertible Q!

            Vec3 w1 = {{Qc*ts.e1.v[0] + Qs*ts.e2.v[0], Qc*ts.e1.v[1] + Qs*ts.e2.v[1], Qc*ts.e1.v[2] + Qs*ts.e2.v[2]}};
            Vec3 w2 = {{-Qs*ts.e1.v[0] + Qc*ts.e2.v[0], -Qs*ts.e1.v[1] + Qc*ts.e2.v[1], -Qs*ts.e1.v[2] + Qc*ts.e2.v[2]}};
            Vec3 HDw1 = mat_vec(HD, w1), HDw2 = mat_vec(HD, w2);
            Ivl d11 = w1.v[0]*HDw1.v[0] + w1.v[1]*HDw1.v[1] + w1.v[2]*HDw1.v[2];
            Ivl d12 = w1.v[0]*HDw2.v[0] + w1.v[1]*HDw2.v[1] + w1.v[2]*HDw2.v[2];
            Ivl d22 = w2.v[0]*HDw2.v[0] + w2.v[1]*HDw2.v[1] + w2.v[2]*HDw2.v[2];

            Ivl p_lin = ts.psi0p + ts.a0p * u1 + ts.a1p * u2;
            Ivl P11 = -(v11.v[0]*p_lin + Ivl(2.0)*v1.v[0]*ts.a0p + v11.v[1]*ts.a0 + v11.v[2]*ts.a1);
            Ivl P12 = -(v12.v[0]*p_lin + (v1.v[0]*ts.a1p + v2.v[0]*ts.a0p) + v12.v[1]*ts.a0 + v12.v[2]*ts.a1);
            Ivl P22 = -(v22.v[0]*p_lin + Ivl(2.0)*v2.v[0]*ts.a1p + v22.v[1]*ts.a0 + v22.v[2]*ts.a1);

            Ivl Qc2 = sqr_ivl(Qc), Qs2 = sqr_ivl(Qs), Qcs = Qc * Qs;
            Ivl H11 = d11 + Qc2*P11 + Ivl(2.0)*Qcs*P12 + Qs2*P22;
            Ivl H12 = d12 - Qcs*P11 + (Qc2 - Qs2)*P12 + Qcs*P22;
            Ivl H22 = d22 + Qs2*P11 - Ivl(2.0)*Qcs*P12 + Qc2*P22;
            Ivl detH = H11 * H22 - sqr_ivl(H12);

            if (H11.lo > 0.0 && detH.lo > 0.0) {
                l_H11 = std::min(l_H11, H11.lo);
                l_detH = std::min(l_detH, detH.lo);
                return true;
            }
            if (depth >= 24) {
                static std::atomic<int> printed{0};
                if (printed.fetch_add(1) < 5) {
                    fprintf(stderr, "  FAIL inner j=%d s=[%.4f,%.4f] u1=[%.5f,%.5f] u2=[%.5f,%.5f] H11=[%.3e,%.3e] H22=[%.3e,%.3e] H12=[%.3e,%.3e] det=[%.3e,%.3e]\n",
                            j, s_ivl.lo, s_ivl.hi, u1.lo, u1.hi, u2.lo, u2.hi, H11.lo, H11.hi, H22.lo, H22.hi, H12.lo, H12.hi, detH.lo, detH.hi);
                }
                return false;
            }
            double wg = ts.wg, wu1 = u1.wid(), wu2 = u2.wid();
            if (wg >= wu1 && wg >= wu2) {
                double m = s_ivl.mid();
                Ivl s1(s_ivl.lo, m), s2(m, s_ivl.hi);
                ThetaSlice ts1, ts2;
                if (!build_slice(j, s1, ts1) || !build_slice(j, s2, ts2)) return false;
                return self(self, j, s1, ts1, u1, u2, depth+1) &&
                       self(self, j, s2, ts2, u1, u2, depth+1);
            } else if (wu1 >= wu2) {
                double m = u1.mid();
                return self(self, j, s_ivl, ts, Ivl(u1.lo, m), u2, depth+1) &&
                       self(self, j, s_ivl, ts, Ivl(m, u1.hi), u2, depth+1);
            } else {
                double m = u2.mid();
                return self(self, j, s_ivl, ts, u1, Ivl(u2.lo, m), depth+1) &&
                       self(self, j, s_ivl, ts, u1, Ivl(m, u2.hi), depth+1);
            }
        };

        #pragma omp for schedule(dynamic, 4)
        for (int j = 0; j < N_ORB_SEG; ++j) {
            if (inner_fail.load() > 0) continue;
            for (int st = 0; st < SUB_TH_IN; ++st) {
                Ivl s_ivl(div_dn((double)st, (double)SUB_TH_IN), div_up((double)(st + 1), (double)SUB_TH_IN));
                ThetaSlice ts;
                if (!build_slice(j, s_ivl, ts)) { ++inner_fail; continue; }
                if (!check_inner_box(check_inner_box, j, s_ivl, ts, Ivl(-TUBE_R0, TUBE_R0), Ivl(-TUBE_R0, TUBE_R0), 0))
                    ++inner_fail;
            }
        }
        #pragma omp critical
        {
            min_H11 = std::min(min_H11, l_H11);
            min_detH = std::min(min_detH, l_detH);
        }
    }
    if (inner_fail.load() > 0) {
        fprintf(stderr, "FATAL [%s]: Inner tube Hessian check FAILED (%d boxes)!\n", cert.name, inner_fail.load());
        return false;
    }
    double t_c4 = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("  [%s] Check 4  (inner core): PASS (H11>=", cert.name); print_sci_dn(min_H11);
    printf(", det>="); print_sci_dn(min_detH);
    printf(", elapsed=%.2fs)\n", t_c4);
    fflush(stdout);

    // ------------------------------------------------------------------------
    // Check 5: Full annulus r0 <= ||u|| <= r2 -> D_tilde > 0!
    // Uses Cartesian (u1, u2) boxes on [-r2, r2]^2 (pruning ||u|| < r0 or ||u|| > r2)
    // with exact Step-A (theta MVT) + Step-B (exact 2nd-order Taylor in u at theta_m)!
    // ------------------------------------------------------------------------
    double min_ann_D = 1e30;
    std::atomic<int> ann_fail{0};
    const int SUB_TH_ANN = 2;
    const int NU_ANN = 8; // 8x8 initial Cartesian grid on [-r2, r2]^2
    const double R0_SQ_DN = mul_dn(TUBE_R0, TUBE_R0);
    const double R2_SQ_UP = mul_up(TUBE_R2, TUBE_R2);

    #pragma omp parallel
    {
        if (fesetround(FE_UPWARD) != 0 || fegetround() != FE_UPWARD) std::abort();
        double l_ann = 1e30;

        auto check_ann_box = [&](auto&& self, int j, const Ivl& s_ivl, const ThetaSlice& ts,
                                 const Ivl& u1, const Ivl& u2, int depth) -> bool {
            if (ann_fail.load() > 0) return true;
            Ivl r2_ivl = sqr_ivl(u1) + sqr_ivl(u2);
            // Prune boxes completely outside closed annulus r0 <= ||u|| <= r2!
            if (r2_ivl.hi < R0_SQ_DN || r2_ivl.lo > R2_SQ_UP) return true;
            // Clamp lower bound of r2_ivl to at least r0^2 only if we know box doesn't cross 0;
            // if box straddles ||u|| = r0 (so r2_ivl.lo < r0^2), check if r2_ivl.lo > 0 before sqrt/div!
            if (r2_ivl.lo <= 0.0) {
                // Box contains origin (0,0) - must bisect to separate from origin!
                if (depth >= 16) return false;
                if (u1.wid() >= u2.wid()) {
                    double m = u1.mid();
                    return self(self, j, s_ivl, ts, Ivl(u1.lo, m), u2, depth+1) &&
                           self(self, j, s_ivl, ts, Ivl(m, u1.hi), u2, depth+1);
                } else {
                    double m = u2.mid();
                    return self(self, j, s_ivl, ts, u1, Ivl(u2.lo, m), depth+1) &&
                           self(self, j, s_ivl, ts, u1, Ivl(m, u2.hi), depth+1);
                }
            }
            Ivl rho = sqrt_ivl(r2_ivl);

            Vec3 x = {{ts.g.v[0] + u1*ts.e1.v[0] + u2*ts.e2.v[0],
                       ts.g.v[1] + u1*ts.e1.v[1] + u2*ts.e2.v[1],
                       ts.g.v[2] + u1*ts.e1.v[2] + u2*ts.e2.v[2]}};
            Mat3 M;
            for (int i = 0; i < 3; ++i) {
                M.m[i][0] = INV_OMEGA_IVL * ts.fg.v[i] + u1*ts.e1p.v[i] + u2*ts.e2p.v[i];
                M.m[i][1] = ts.e1.v[i];
                M.m[i][2] = ts.e2.v[i];
            }
            Vec3 v;
            if (!solve_flow_v_exact(M, ts.g, ts.e1, ts.e2, ts.e1p, ts.e2p, u1, u2, v)) return false;

            Ivl chi, dchi_drho;
            eval_bump_rho(rho, chi, dchi_drho);
            Ivl psi_val = ts.psi0 + ts.a0 * u1 + ts.a1 * u2;
            Ivl dpsi_dt = v.v[0] * (ts.psi0p + ts.a0p * u1 + ts.a1p * u2) + v.v[1] * ts.a0 + v.v[2] * ts.a1;
            Ivl drho_dt = (u1 * v.v[1] + u2 * v.v[2]) / rho;
            Ivl pert = chi * dpsi_dt + dchi_drho * drho_dt * psi_val;

            // Step A (exact 1D MVT in theta) + Step B (exact 2nd-order Taylor in affine u at fixed theta_m)!
            double sm = s_ivl.mid(), u1m = u1.mid(), u2m = u2.mid();
            Vec3 xm = {{ts.gm_pt.v[0] + Ivl(u1m)*ts.e1m.v[0] + Ivl(u2m)*ts.e2m.v[0],
                        ts.gm_pt.v[1] + Ivl(u1m)*ts.e1m.v[1] + Ivl(u2m)*ts.e2m.v[1],
                        ts.gm_pt.v[2] + Ivl(u1m)*ts.e1m.v[2] + Ivl(u2m)*ts.e2m.v[2]}};
            Ivl D_xm; Vec3 gD_xm;
            Dpoly.eval_val_grad(xm, D_xm, gD_xm);

            Ivl dth = (s_ivl - Ivl(sm)) * dth_seg;
            Ivl du1 = u1 - Ivl(u1m), du2 = u2 - Ivl(u2m);

            // Fast-path: 1st-order MVT with cheap gD(x)
            Ivl D_box_u; Vec3 gD_fast;
            Dpoly.eval_val_grad(x, D_box_u, gD_fast);
            Ivl dD_dth_f = gD_fast.v[0]*M.m[0][0] + gD_fast.v[1]*M.m[1][0] + gD_fast.v[2]*M.m[2][0];
            Ivl dD_du1_f = gD_fast.v[0]*ts.e1m.v[0] + gD_fast.v[1]*ts.e1m.v[1] + gD_fast.v[2]*ts.e1m.v[2];
            Ivl dD_du2_f = gD_fast.v[0]*ts.e2m.v[0] + gD_fast.v[1]*ts.e2m.v[1] + gD_fast.v[2]*ts.e2m.v[2];
            Ivl Dval = D_xm + dD_dth_f * dth + dD_du1_f * du1 + dD_du2_f * du2;
            Ivl Dtilde = Dval - pert;
            if (Dtilde.lo > 0.0) {
                l_ann = std::min(l_ann, Dtilde.lo);
                return true;
            }

            // Tight path: Step A (centered-form gD(x) . Psi_theta * dth) + Step B (2nd-order Taylor in u at theta_m)!
            Vec3 gD_cent = Dpoly.eval_grad_centered(x);
            Ivl dD_dth = gD_cent.v[0]*M.m[0][0] + gD_cent.v[1]*M.m[1][0] + gD_cent.v[2]*M.m[2][0];

            Vec3 x_slice = {{ts.gm_pt.v[0] + u1*ts.e1m.v[0] + u2*ts.e2m.v[0],
                             ts.gm_pt.v[1] + u1*ts.e1m.v[1] + u2*ts.e2m.v[1],
                             ts.gm_pt.v[2] + u1*ts.e1m.v[2] + u2*ts.e2m.v[2]}};
            Mat3 Hs;
            Dpoly.eval_hess(x_slice, Hs);
            Vec3 Hse1 = mat_vec(Hs, ts.e1m), Hse2 = mat_vec(Hs, ts.e2m);
            Ivl h11 = ts.e1m.v[0]*Hse1.v[0] + ts.e1m.v[1]*Hse1.v[1] + ts.e1m.v[2]*Hse1.v[2];
            Ivl h12 = ts.e1m.v[0]*Hse2.v[0] + ts.e1m.v[1]*Hse2.v[1] + ts.e1m.v[2]*Hse2.v[2];
            Ivl h22 = ts.e2m.v[0]*Hse2.v[0] + ts.e2m.v[1]*Hse2.v[1] + ts.e2m.v[2]*Hse2.v[2];

            Ivl g1_m = gD_xm.v[0]*ts.e1m.v[0] + gD_xm.v[1]*ts.e1m.v[1] + gD_xm.v[2]*ts.e1m.v[2];
            Ivl g2_m = gD_xm.v[0]*ts.e2m.v[0] + gD_xm.v[1]*ts.e2m.v[1] + gD_xm.v[2]*ts.e2m.v[2];

            // Exact algebraic decomposition of dv = dv_rem + du1*c1 + du2*c2 to cancel ALL linear du1, du2
            // terms between D(u) and chi * (v[0]*(psi0' + a'^T u) + v[1]*a0 + v[2]*a1)!
            Mat3 Jg = lorenz_df_sc(ts.g);
            Vec3 Jge1 = mat_vec(Jg, ts.e1), Jge2 = mat_vec(Jg, ts.e2);
            Vec3 r_c1 = {{Jge1.v[0] - OMEGA_IVL*ts.e1p.v[0], Jge1.v[1] - OMEGA_IVL*ts.e1p.v[1], Jge1.v[2] - OMEGA_IVL*ts.e1p.v[2]}};
            Vec3 r_c2 = {{Jge2.v[0] - OMEGA_IVL*ts.e2p.v[0], Jge2.v[1] - OMEGA_IVL*ts.e2p.v[1], Jge2.v[2] - OMEGA_IVL*ts.e2p.v[2]}};
            Vec3 del_all = {{u1*ts.e1.v[0] + u2*ts.e2.v[0], u1*ts.e1.v[1] + u2*ts.e2.v[1], u1*ts.e1.v[2] + u2*ts.e2.v[2]}};
            Vec3 r_rem = {{Ivl(u1m)*r_c1.v[0] + Ivl(u2m)*r_c2.v[0],
                           Ivl(u1m)*r_c1.v[1] + Ivl(u2m)*r_c2.v[1] - Ivl(20.0)*del_all.v[0]*del_all.v[2],
                           Ivl(u1m)*r_c1.v[2] + Ivl(u2m)*r_c2.v[2] + Ivl(20.0)*del_all.v[0]*del_all.v[1]}};
            Vec3 c1_v, c2_v, dv_rem;
            if (!solve3_ivl(M, r_c1, c1_v) || !solve3_ivl(M, r_c2, c2_v) || !solve3_ivl(M, r_rem, dv_rem)) return false;

            Ivl p_m = ts.psi0p + ts.a0p * Ivl(u1m) + ts.a1p * Ivl(u2m);
            Ivl v0_rem = OMEGA_IVL + dv_rem.v[0];
            // Exact identity: v[0]*(p_m + a0p*du1 + a1p*du2) + v[1]*a0 + v[2]*a1
            //   = (v0_rem*p_m + dv_rem[1]*a0 + dv_rem[2]*a1)
            //   + du1*(v[0]*a0p + c1_v[0]*p_m + c1_v[1]*a0 + c1_v[2]*a1)
            //   + du2*(v[0]*a1p + c2_v[0]*p_m + c2_v[1]*a0 + c2_v[2]*a1)
            Ivl eff_g1 = g1_m - chi * (v.v[0]*ts.a0p + c1_v.v[0]*p_m + c1_v.v[1]*ts.a0 + c1_v.v[2]*ts.a1);
            Ivl eff_g2 = g2_m - chi * (v.v[0]*ts.a1p + c2_v.v[0]*p_m + c2_v.v[1]*ts.a0 + c2_v.v[2]*ts.a1);
            Ivl pert_rest = chi * (v0_rem * p_m + dv_rem.v[1] * ts.a0 + dv_rem.v[2] * ts.a1)
                          + dchi_drho * drho_dt * psi_val;
            Dval = D_xm + eff_g1 * du1 + eff_g2 * du2
                 + Ivl(0.5) * (h11 * sqr_ivl(du1) + h22 * sqr_ivl(du2)) + h12 * du1 * du2
                 + dD_dth * dth;
            Dtilde = Dval - pert_rest;
            if (Dtilde.lo > 0.0) {
                l_ann = std::min(l_ann, Dtilde.lo);
                return true;
            }

            if (depth >= 28) {
                static std::atomic<int> aprint{0};
                if (aprint.fetch_add(1) < 3) {
                    fprintf(stderr, "  FAIL ann j=%d s=[%.4f,%.4f] u1=[%.5f,%.5f] u2=[%.5f,%.5f] Dt=[%.3e,%.3e] D=[%.3e,%.3e]\n",
                            j, s_ivl.lo, s_ivl.hi, u1.lo, u1.hi, u2.lo, u2.hi, Dtilde.lo, Dtilde.hi, Dval.lo, Dval.hi);
                }
                return false;
            }
            double wg = ts.wg, wu1 = u1.wid(), wu2 = u2.wid();
            if (wg >= wu1 && wg >= wu2) {
                double m = s_ivl.mid();
                Ivl s1(s_ivl.lo, m), s2(m, s_ivl.hi);
                ThetaSlice ts1, ts2;
                if (!build_slice(j, s1, ts1) || !build_slice(j, s2, ts2)) return false;
                return self(self, j, s1, ts1, u1, u2, depth+1) &&
                       self(self, j, s2, ts2, u1, u2, depth+1);
            } else if (wu1 >= wu2) {
                double m = u1.mid();
                return self(self, j, s_ivl, ts, Ivl(u1.lo, m), u2, depth+1) &&
                       self(self, j, s_ivl, ts, Ivl(m, u1.hi), u2, depth+1);
            } else {
                double m = u2.mid();
                return self(self, j, s_ivl, ts, u1, Ivl(u2.lo, m), depth+1) &&
                       self(self, j, s_ivl, ts, u1, Ivl(m, u2.hi), depth+1);
            }
        };

        #pragma omp for schedule(dynamic, 4)
        for (int j = 0; j < N_ORB_SEG; ++j) {
            if (ann_fail.load() > 0) continue;
            for (int st = 0; st < SUB_TH_ANN; ++st) {
                if (ann_fail.load() > 0) break;
                Ivl s_ivl(div_dn((double)st, (double)SUB_TH_ANN), div_up((double)(st + 1), (double)SUB_TH_ANN));
                ThetaSlice ts;
                if (!build_slice(j, s_ivl, ts)) { ++ann_fail; continue; }
                for (int iu = 0; iu < NU_ANN; ++iu) {
                    Ivl u1(add_dn(-TUBE_R2, div_dn(mul_dn(2.0*TUBE_R2, (double)iu), (double)NU_ANN)),
                           add_up(-TUBE_R2, div_up(mul_up(2.0*TUBE_R2, (double)(iu + 1)), (double)NU_ANN)));
                    for (int iv = 0; iv < NU_ANN; ++iv) {
                        Ivl u2(add_dn(-TUBE_R2, div_dn(mul_dn(2.0*TUBE_R2, (double)iv), (double)NU_ANN)),
                               add_up(-TUBE_R2, div_up(mul_up(2.0*TUBE_R2, (double)(iv + 1)), (double)NU_ANN)));
                        if (!check_ann_box(check_ann_box, j, s_ivl, ts, u1, u2, 0)) ++ann_fail;
                    }
                }
            }
        }
        #pragma omp critical
        {
            min_ann_D = std::min(min_ann_D, l_ann);
        }
    }
    if (ann_fail.load() > 0) {
        fprintf(stderr, "FATAL [%s]: Transition annulus check FAILED (%d boxes)!\n", cert.name, ann_fail.load());
        return false;
    }
    double t_c5 = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("  [%s] Check 5  (annulus):    PASS (D_tilde>=", cert.name); print_sci_dn(min_ann_D);
    printf(", elapsed=%.2fs)\n", t_c5);
    fflush(stdout);

    // ------------------------------------------------------------------------
    // Check 6: Exterior 3D Octree on B \ T_{r2} (modulo S-symmetry: X in [0, 2])!
    // Absorbing ball B: x^2 + y^2 + (z-38)^2 <= 40^2
    // In scaled coords: X^2 + Y^2 + (Z - 13/20)^2 <= 4.0  (contained in [-2,2]x[-2,2]x[-1.36,2.66])
    // ------------------------------------------------------------------------
    std::vector<Vec3> init_boxes;
    const int NX = 8, NY = 16, NZ = 16;
    for (int ix = 0; ix < NX; ++ix) {
        Ivl bx(div_dn(mul_dn(2.0, (double)ix), (double)NX), div_up(mul_up(2.0, (double)(ix+1)), (double)NX));
        for (int iy = 0; iy < NY; ++iy) {
            Ivl by(add_dn(-2.0, div_dn(mul_dn(4.0, (double)iy), (double)NY)),
                   add_up(-2.0, div_up(mul_up(4.0, (double)(iy+1)), (double)NY)));
            for (int iz = 0; iz < NZ; ++iz) {
                Ivl bz(add_dn(-1.36, div_dn(mul_dn(4.02, (double)iz), (double)NZ)),
                       add_up(-1.36, div_up(mul_up(4.02, (double)(iz+1)), (double)NZ)));
                init_boxes.push_back({{bx, by, bz}});
            }
        }
    }

    std::atomic<long long> oct_nodes{0}, oct_pruned_B{0}, oct_pruned_D{0}, oct_pruned_T{0};
    std::atomic<int> oct_fail{0};
    const Ivl Z_CENTER = Ivl(13.0) / Ivl(20.0); // exact interval enclosure of 13/20 = 0.65!

    #pragma omp parallel
    {
        if (fesetround(FE_UPWARD) != 0 || fegetround() != FE_UPWARD) std::abort();
        std::vector<std::pair<Vec3, int>> stk;
        stk.reserve(256);

        #pragma omp for schedule(dynamic, 4)
        for (size_t bi = 0; bi < init_boxes.size(); ++bi) {
            if (oct_fail.load() > 0) continue;
            stk.clear();
            stk.push_back({init_boxes[bi], 0});
            while (!stk.empty()) {
                auto [box, depth] = stk.back();
                stk.pop_back();
                ++oct_nodes;

                // 1. Outside absorbing ball B?
                Ivl wball = sqr_ivl(box.v[0]) + sqr_ivl(box.v[1]) + sqr_ivl(box.v[2] - Z_CENTER);
                if (wball.lo > 4.0) { ++oct_pruned_B; continue; }

                // 2. Fast-path D(box) > 0?
                Ivl Dval = Dpoly.eval_fast_pos(box);
                if (Dval.lo > 0.0) { ++oct_pruned_D; continue; }

                // 3. Strictly inside certified tube T_{r2}? (only check when box is fairly small!)
                double wmax = std::max({box.v[0].wid(), box.v[1].wid(), box.v[2].wid()});
                if (wmax <= 0.05 && box_strictly_inside_tube(box, full_gam_mid, TUBE_R2)) {
                    ++oct_pruned_T; continue;
                }

                if (depth >= 24) {
                    fprintf(stderr, "FATAL [%s]: Octree hit max depth 24 at [%.6f,%.6f]x[%.6f,%.6f]x[%.6f,%.6f] D=[%.3e,%.3e]\n",
                            cert.name, box.v[0].lo, box.v[0].hi, box.v[1].lo, box.v[1].hi,
                            box.v[2].lo, box.v[2].hi, Dval.lo, Dval.hi);
                    ++oct_fail;
                    break;
                }
                // Bisect along widest axis
                int ax = 0;
                if (box.v[1].wid() > box.v[ax].wid()) ax = 1;
                if (box.v[2].wid() > box.v[ax].wid()) ax = 2;
                double mid = box.v[ax].mid();
                Vec3 b1 = box, b2 = box;
                b1.v[ax] = Ivl(box.v[ax].lo, mid);
                b2.v[ax] = Ivl(mid, box.v[ax].hi);
                stk.push_back({b2, depth + 1});
                stk.push_back({b1, depth + 1});
            }
        }
    }
    if (oct_fail.load() > 0) return false;

    double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("[Obs %d: %-7s] PROVED EXACT OPTIMALITY & UNIQUENESS (%.2fs)\n", obs_idx + 1, cert.name, sec);
    printf("    <Phi>_O in ["); print_dn(AVG_LR_IVL[obs_idx].lo, 6);
    printf(", ");           print_up(AVG_LR_IVL[obs_idx].hi, 6); printf("]\n");
    printf("    Check 3b (adjoint): |psi0|<="); print_sci_up(max_psi0);
    printf(", |r|<="); print_sci_up(r_inf);
    printf(", M1<="); print_sci_up(M1);
    printf(", M2<="); print_sci_up(M2); printf("\n");
    printf("    Check 4  (inner):   H11 >= "); print_sci_dn(min_H11);
    printf(", det(H) >= "); print_sci_dn(min_detH); printf("\n");
    printf("    Check 5  (annulus): D_tilde >= "); print_sci_dn(min_ann_D); printf("\n");
    printf("    Check 6  (octree):  %lld nodes (outB=%lld, D>0=%lld, inTube=%lld)\n",
           oct_nodes.load(), oct_pruned_B.load(), oct_pruned_D.load(), oct_pruned_T.load());
    fflush(stdout);
    return true;
}

int main(int argc, char** argv) {
    int only_obs = -1, from_obs = 0;
    if (argc >= 3 && std::strcmp(argv[1], "--obs") == 0) only_obs = std::atoi(argv[2]);
    if (argc >= 3 && std::strcmp(argv[1], "--from") == 0) from_obs = std::atoi(argv[2]);
    auto t_start = std::chrono::steady_clock::now();
    if (fesetround(FE_UPWARD) != 0 || fegetround() != FE_UPWARD) {
        fprintf(stderr, "FATAL: failed to set FE_UPWARD rounding mode!\n");
        return 1;
    }
    init_constants();
    self_test_ivl();
    printf("=== PC-90415 RIGOROUS INTERVAL VERIFIER (ALL 9 OBSERVABLES) ===\n");
    printf("[Check 0] IEEE-754 FE_UPWARD interval arithmetic & trig self-test: PASS\n");

    // ------------------------------------------------------------------------
    // Check 1: Krawczyk proof of periodic orbit O = LR and all 9 exact averages
    // ------------------------------------------------------------------------
    double rad_p = 1e-9;
    Ivl x_box(sub_dn(LR_INIT_X, rad_p), add_up(LR_INIT_X, rad_p));
    Ivl y_box(sub_dn(LR_INIT_Y, rad_p), add_up(LR_INIT_Y, rad_p));
    auto res_mid = rigorous_half_return(Ivl(LR_INIT_X), Ivl(LR_INIT_Y), false, false);
    auto res_box = rigorous_half_return(x_box, y_box, true, true);
    if (!res_mid.ok || !res_box.ok) {
        fprintf(stderr, "FATAL: rigorous Poincare return failed!\n");
        return 1;
    }
    // Krawczyk operator for G(p) = P(p) - p = 0:
    // K(B) = m - C*(P(m) - m) + (I - C*(DP(B) - I))*(B - m)
    Mat2 DG;
    DG.m[0][0] = res_box.DP.m[0][0] - Ivl(1.0); DG.m[0][1] = res_box.DP.m[0][1];
    DG.m[1][0] = res_box.DP.m[1][0];            DG.m[1][1] = res_box.DP.m[1][1] - Ivl(1.0);
    Mat2 DG_mid = {{{Ivl(DG.m[0][0].mid()), Ivl(DG.m[0][1].mid())},
                    {Ivl(DG.m[1][0].mid()), Ivl(DG.m[1][1].mid())}}};
    Mat2 C2;
    if (!inv_mat2_ivl(DG_mid, C2)) { fprintf(stderr, "FATAL: Krawczyk 2x2 inv failed!\n"); return 1; }

    Ivl Gm0 = res_mid.px - Ivl(LR_INIT_X), Gm1 = res_mid.py - Ivl(LR_INIT_Y);
    Ivl CG0 = C2.m[0][0]*Gm0 + C2.m[0][1]*Gm1;
    Ivl CG1 = C2.m[1][0]*Gm0 + C2.m[1][1]*Gm1;

    Mat2 R2;
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            R2.m[i][j] = Ivl(i == j ? 1.0 : 0.0) - (C2.m[i][0]*DG.m[0][j] + C2.m[i][1]*DG.m[1][j]);
    Ivl dx0 = x_box - Ivl(LR_INIT_X), dy0 = y_box - Ivl(LR_INIT_Y);
    Ivl Kx = Ivl(LR_INIT_X) - CG0 + R2.m[0][0]*dx0 + R2.m[0][1]*dy0;
    Ivl Ky = Ivl(LR_INIT_Y) - CG1 + R2.m[1][0]*dx0 + R2.m[1][1]*dy0;

    double normR2 = std::max(add_up(R2.m[0][0].mag(), R2.m[0][1].mag()),
                             add_up(R2.m[1][0].mag(), R2.m[1][1].mag()));
    if (!(normR2 < 0.5 && x_box.lo < Kx.lo && Kx.hi < x_box.hi && y_box.lo < Ky.lo && Ky.hi < y_box.hi)) {
        fprintf(stderr, "FATAL: Krawczyk inclusion failed! normR2=%.6g Kx=[%.15g,%.15g]\n",
                normR2, Kx.lo, Kx.hi);
        return 1;
    }
    // Tighten enclosure of p* to Kx x Ky, and recompute tight T_h and all 9 averages on Kx x Ky!
    auto res_tight = rigorous_half_return(Kx, Ky, false, true);
    if (!res_tight.ok) { fprintf(stderr, "FATAL: tight return failed!\n"); return 1; }
    HALF_T_IVL = res_tight.tau;
    FULL_T_IVL = Ivl(2.0) * HALF_T_IVL;
    OMEGA_IVL = PI_IVL / HALF_T_IVL;
    INV_OMEGA_IVL = HALF_T_IVL / PI_IVL;
    for (int k = 0; k < NUM_OBS; ++k) AVG_LR_IVL[k] = res_tight.obs_int[k] / HALF_T_IVL;

    printf("[Check 1] Rigorous Krawczyk proof of O = LR: PASS\n");
    printf("          p*_x in ["); print_dn(Kx.lo, 9); printf(", "); print_up(Kx.hi, 9); printf("] (rad <= "); print_sci_up(Kx.rad()); printf(")\n");
    printf("          p*_y in ["); print_dn(Ky.lo, 9); printf(", "); print_up(Ky.hi, 9); printf("] (rad <= "); print_sci_up(Ky.rad()); printf(")\n");
    printf("          T_O  in ["); print_dn(FULL_T_IVL.lo, 9); printf(", "); print_up(FULL_T_IVL.hi, 9); printf("] (rad <= "); print_sci_up(FULL_T_IVL.rad()); printf(")\n");

    if (!build_orbit_table(Kx, Ky)) { fprintf(stderr, "FATAL: orbit table failed!\n"); return 1; }

    // Precompute full 1024-segment midpoints for fast nearest-segment lookup in Check 6
    std::vector<Vec3> full_gam_mid(2 * N_ORB_SEG);
    for (int j = 0; j < N_ORB_SEG; ++j) {
        Vec3 gm = eval_gamma_seg(j, Ivl(0.5));
        full_gam_mid[j] = gm;
        full_gam_mid[j + N_ORB_SEG] = {{-gm.v[0], -gm.v[1], gm.v[2]}};
    }

    if (!verify_tubular_diffeomorphism()) return 1;
    if (!verify_floquet_dichotomy()) return 1;
    fflush(stdout);

    int passed = 0, target = (only_obs >= 0 ? 1 : (NUM_OBS - from_obs));
    for (int k = 0; k < NUM_OBS; ++k) {
        if (only_obs >= 0 && k != only_obs) continue;
        if (only_obs < 0 && k < from_obs) continue;
        if (!verify_observable(k, full_gam_mid)) {
            fprintf(stderr, "VERIFICATION FAILED on observable %s!\n", OBS_CERTS[k].name);
            return 1;
        }
        ++passed;
    }

    double tot_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    printf("\n====================================================================\n");
    printf("ALL %d / %d TARGET OBSERVABLES OF PC-90415 RIGOROUSLY PROVED!\n", passed, target);
    printf("Total verification wall time: %.2f seconds\n", tot_sec);
    printf("====================================================================\n");
    return 0;
}
