// Rigorous computer-assisted proof verifier for PC-90406:
// Proves dim_H(Lambda) >= 4113/2000 = 2.0565 for the classical Lorenz attractor
// (sigma = 10, rho = 28, beta = 8/3), and verifies the rational enclosure of
// Leonov's upper bound U = 60033/25000 = 2.40132.
//
// Compile with directed rounding preserved:
//   g++ -O2 -fopenmp -frounding-math -fno-fast-math -fno-associative-math -std=c++17
//       verify_lorenz.cpp -o verify_lorenz

#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <algorithm>
#include <vector>
#include <atomic>
#include <chrono>
#include <omp.h>

#include "ni_boxes.h"

#if defined(__clang__)
#pragma STDC FENV_ACCESS ON
#endif

// ============================================================
// 1. Outward-rounded IEEE-754 interval arithmetic (FE_UPWARD)
// ============================================================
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
    double mid() const { return 0.5 * (lo + hi); }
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
inline bool overlaps(const Ivl& a, const Ivl& b) {
    return a.lo <= b.hi && b.lo <= a.hi;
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
        fprintf(stderr, "FATAL: division by interval containing 0\n");
        std::abort();
    }
    return Ivl(std::min({div_dn(a.lo,b.lo), div_dn(a.lo,b.hi), div_dn(a.hi,b.lo), div_dn(a.hi,b.hi)}),
               std::max({div_up(a.lo,b.lo), div_up(a.lo,b.hi), div_up(a.hi,b.lo), div_up(a.hi,b.hi)}));
}
inline Ivl sqrt_ivl(const Ivl& x) {
    if (x.lo < 0.0) { fprintf(stderr, "FATAL: sqrt of negative\n"); std::abort(); }
    double lo = (x.lo == 0.0) ? 0.0 : std::sqrt(x.lo);
    while (lo > 0.0 && mul_up(lo, lo) > x.lo) lo = std::nextafter(lo, -INFINITY);
    double hi = (x.hi == 0.0) ? 0.0 : std::sqrt(x.hi);
    while (mul_dn(hi, hi) < x.hi) hi = std::nextafter(hi, INFINITY);
    return Ivl(lo, hi);
}

static Ivl LN2, BETA, TEMP_S, K1, K2, K3, E1, E2, E3;

static void init_constants() {
    // Rigorous enclosure of ln(2) = 2 * sum_{j>=0} 1 / ((2j+1) * 3^{2j+1})
    Ivl t = Ivl(1.0) / Ivl(3.0), t2 = t * t, p = t, sum(0.0);
    for (int j = 0; j <= 25; ++j) {
        sum = sum + p / Ivl((double)(2*j + 1));
        p = p * t2;
    }
    LN2 = Ivl(2.0) * (sum + Ivl(0.0, (p / (Ivl(53.0) * (Ivl(1.0) - t2))).hi));

    BETA = Ivl(8.0) / Ivl(3.0);
    TEMP_S = sqrt_ivl(Ivl(1201.0)); // sqrt((sigma+1)^2 + 4*sigma*(rho-1)) = sqrt(1201)
    K1 = Ivl(10.0) / TEMP_S;
    K2 = (Ivl(9.0) + TEMP_S) / Ivl(20.0);
    K3 = (Ivl(9.0) - TEMP_S) / Ivl(20.0);
    E1 = (Ivl(-11.0) + TEMP_S) / Ivl(2.0);
    E2 = (Ivl(-11.0) - TEMP_S) / Ivl(2.0);
    E3 = -BETA;
}

static Ivl exp_point(double v) {
    int k = (int)std::llround(v / LN2.mid());
    if (std::abs(k) > 900) std::abort();
    Ivl r = Ivl(v) - Ivl((double)k) * LN2, sum(1.0), term(1.0), rem_b(1.0);
    double rmax = r.mag();
    if (rmax > 0.5) std::abort();
    for (int j = 1; j <= 22; ++j) { term = term * r / Ivl((double)j); sum = sum + term; }
    for (int j = 1; j <= 23; ++j) rem_b = rem_b * Ivl(rmax) / Ivl((double)j);
    double rem = mul_up(2.0, rem_b.hi); // exp(0.5) < 2
    Ivl res = sum + Ivl(-rem, rem);
    return Ivl(std::ldexp(res.lo, k), std::ldexp(res.hi, k));
}
inline Ivl exp_ivl(const Ivl& x) {
    return Ivl(exp_point(x.lo).lo, exp_point(x.hi).hi);
}

static Ivl log_point(double v) {
    if (!(v > 0.0)) std::abort();
    int k = 0; double m = std::frexp(v, &k);
    if (m < 0.75) { m *= 2.0; k -= 1; }
    if (std::ldexp(m, k) != v) std::abort();
    Ivl t = (Ivl(m) - Ivl(1.0)) / (Ivl(m) + Ivl(1.0)), t2 = t * t, p = t, sum(0.0);
    for (int j = 0; j <= 20; ++j) { sum = sum + p / Ivl((double)(2*j + 1)); p = p * t2; }
    double tmax = t.mag();
    double rem = (Ivl(2.0) * Ivl(p.mag()) / (Ivl(43.0) * (Ivl(1.0) - Ivl(tmax) * Ivl(tmax)))).hi;
    return Ivl(2.0) * sum + Ivl(-rem, rem) + Ivl((double)k) * LN2;
}
inline Ivl log_ivl(const Ivl& x) {
    return Ivl(log_point(x.lo).lo, log_point(x.hi).hi);
}
inline Ivl pow_ivl(const Ivl& x, const Ivl& s) {
    return exp_ivl(s * log_ivl(x));
}

static void self_test_ivl() {
    if (fegetround() != FE_UPWARD) std::abort();
    if (!(add_up(1.0, 1e-17) > 1.0 && add_dn(1.0, 1e-17) == 1.0)) std::abort();
    if (!(add_up(1.0, -1e-17) == 1.0 && add_dn(1.0, -1e-17) < 1.0)) std::abort();
    Ivl one = (Ivl(1.0) / Ivl(3.0)) * Ivl(3.0);
    if (!(one.lo <= 1.0 && 1.0 <= one.hi && one.wid() > 0.0)) std::abort();
    Ivl sq = TEMP_S * TEMP_S;
    if (!(sq.lo <= 1201.0 && 1201.0 <= sq.hi)) std::abort();
    Ivl e2 = exp_ivl(LN2);
    if (!(e2.lo <= 2.0 && 2.0 <= e2.hi && e2.wid() < 1e-13)) std::abort();
    Ivl l2 = log_ivl(Ivl(2.0));
    if (!(l2.lo <= LN2.hi && LN2.lo <= l2.hi && l2.wid() < 1e-13)) std::abort();
    Ivl p2 = pow_ivl(Ivl(4.0), Ivl(0.5));
    if (!(p2.lo <= 2.0 && 2.0 <= p2.hi && p2.wid() < 1e-13)) std::abort();
}

// Rigorous outward-rounded decimal printers (independent of libc printf rounding mode)
static void print_scaled_dec(long long v, long long scale, int prec) {
    if (v < 0) { putchar('-'); v = -v; }
    printf("%lld.%0*lld", v / scale, prec, v % scale);
}
static void print_dn(double x, int prec) {
    if (!std::isfinite(x) || prec < 1 || prec > 8 || std::abs(x) > 1e6) std::abort();
    long long scale = 1;
    for (int i = 0; i < prec; ++i) scale *= 10;
    long long v = (long long)std::floor(mul_dn(x, (double)scale));
    print_scaled_dec(v, scale, prec);
}
static void print_up(double x, int prec) {
    if (!std::isfinite(x) || prec < 1 || prec > 8 || std::abs(x) > 1e6) std::abort();
    long long scale = 1;
    for (int i = 0; i < prec; ++i) scale *= 10;
    long long v = (long long)std::ceil(mul_up(x, (double)scale));
    print_scaled_dec(v, scale, prec);
}

// ============================================================
// 2. Rigorous N_I^+ checks (Immler AFP Result_File_Coarse)
// ============================================================
static bool verify_ni_properties() {
    for (int i = 0; i < NI_BOX_COUNT; ++i) {
        if (i + 1 < NI_BOX_COUNT) {
            if (NI_BOXES[i].x1 + 1 != NI_BOXES[i+1].x0 - 1) return false;
            int ov_y = std::min(NI_BOXES[i].y1 + 1, NI_BOXES[i+1].y1 + 1)
                     - std::max(NI_BOXES[i].y0 - 1, NI_BOXES[i+1].y0 - 1);
            if (ov_y < 2) return false;
        }
        Ivl x_hi = Ivl((double)(NI_BOXES[i].x1 + 1)) / Ivl(256.0);
        Ivl y_lo = Ivl((double)(NI_BOXES[i].y0 - 1)) / Ivl(256.0);
        if (!((Ivl(5.0) * y_lo - Ivl(2.0) * x_hi).lo > 0.0)) return false;
    }
    return true;
}

static bool strictly_inside_NI_minus_Gamma(const Ivl& X0, const Ivl& X1) {
    double x_min = (NI_BOXES[0].x0 - 1) / 256.0;
    double x_max = (NI_BOXES[NI_BOX_COUNT - 1].x1 + 1) / 256.0;
    if (!(X0.lo > x_min && X0.hi < x_max)) return false;
    bool hit_any = false;
    for (int i = 0; i < NI_BOX_COUNT; ++i) {
        double bx0 = (NI_BOXES[i].x0 - 1) / 256.0, bx1 = (NI_BOXES[i].x1 + 1) / 256.0;
        if (bx1 < X0.lo || bx0 > X0.hi) continue;
        hit_any = true;
        if (NI_BOXES[i].nf) return false;
        double by0 = (NI_BOXES[i].y0 - 1) / 256.0, by1 = (NI_BOXES[i].y1 + 1) / 256.0;
        if (!(X1.lo > by0 && X1.hi < by1)) return false;
    }
    return hit_any;
}

// ============================================================
// 3. Rigorous Order-16 Taylor + CAPD Doubleton Lohner Solver
// ============================================================
struct Vec3 { Ivl v[3]; };
struct Mat3 { Ivl m[3][3]; };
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

static bool inv_mat3_rigorous(const double B[3][3], Mat3& Binv) {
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
    Vec3 box() const {
        Vec3 out;
        for (int i = 0; i < 3; ++i) {
            Ivl s(m[i]);
            for (int j = 0; j < 3; ++j) s = s + Ivl(C[i][j]) * r0.v[j] + Ivl(B[i][j]) * r.v[j];
            out.v[i] = s;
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

// Single Lohner step returning a priori enclosure enc_Y over [0, h]
static bool lohner_step(LohnerState& st, double h, bool track_J, Vec3& enc_Y_out) {
    Vec3 Y = st.box(), enc_Y, enc_m;
    if (Y.v[0].mag() > 60.0 || Y.v[1].mag() > 60.0 || Y.v[2].mag() > 70.0) return false;
    Vec3 m0 = {{Ivl(st.m[0]), Ivl(st.m[1]), Ivl(st.m[2])}};
    if (!rough_enclosure_x(Y, h, enc_Y) || !rough_enclosure_x(m0, h, enc_m)) return false;
    Mat3 enc_J; if (!rough_enclosure_J(enc_Y, h, enc_J)) return false;
    Vec3 pm; taylor_step_x(m0, Ivl(h), enc_m, pm);
    Mat3 M;  taylor_step_J(Y, Ivl(h), enc_Y, enc_J, M);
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
    Mat3 Binv; if (!inv_mat3_rigorous(B_new, Binv)) return false;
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
        Mat3 BJinv; if (!inv_mat3_rigorous(BJ_new, BJinv)) return false;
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

static bool lohner_advance(LohnerState& st, double h, bool track_J, Vec3& enc_hull) {
    LohnerState copy = st;
    Vec3 e1;
    if (lohner_step(copy, h, track_J, e1)) { st = copy; enc_hull = e1; return true; }
    if (h <= 1.0 / 512.0) return false;
    Vec3 ea, eb;
    if (!lohner_advance(st, 0.5 * h, track_J, ea)) return false;
    if (!lohner_advance(st, 0.5 * h, track_J, eb)) return false;
    for (int i = 0; i < 3; ++i) enc_hull.v[i] = hull(ea.v[i], eb.v[i]);
    return true;
}

inline Vec3 tucker_to_std(const Ivl& X0, const Ivl& X1, const Ivl& X2) {
    return {{ X0 + X1, K2 * X0 + K3 * X1, X2 }};
}
inline Vec3 std_to_tucker(const Vec3& s) {
    return {{ K1 * (s.v[1] - K3 * s.v[0]), K1 * (K2 * s.v[0] - s.v[1]), s.v[2] }};
}

// ============================================================
// 4a. Certify det(DR) < 0.0055 & Tucker Prop. 5.1 on N_I
// ============================================================
static bool verify_box_tau_gt_half(const Ivl& X0, const Ivl& X1, int depth) {
    Vec3 x_init = tucker_to_std(X0, X1, Ivl(27.0));
    if (!(lorenz_f(x_init).v[2].hi < 0.0)) return false;

    LohnerState st;
    for (int i = 0; i < 3; ++i) {
        st.m[i] = x_init.v[i].mid();
        st.r0.v[i] = x_init.v[i] - Ivl(st.m[i]);
        st.r.v[i] = Ivl(0.0);
        for (int j = 0; j < 3; ++j) {
            st.C[i][j] = st.B[i][j] = st.BJ[i][j] = st.Jm[i][j] = (i == j) ? 1.0 : 0.0;
            st.Jr.m[i][j] = Ivl(0.0);
        }
    }
    // Integrate for t in [0, 0.5] = 32 steps of h = 1/64:
    // phase 0: leaving Sigma strictly downward (f_z < 0 until z < 27 strictly)
    // phase 1: below z=27, or rising across z=27 strictly outside Sigma=[-6,6]^2 x {27}
    // phase 2: strictly above z=27 (never hits z=27 again before t=0.5)
    int phase = 0;
    const double h = 1.0 / 64.0;
    bool ok = true;
    for (int step = 0; step < 32; ++step) {
        Vec3 enc_step;
        if (!lohner_advance(st, h, false, enc_step)) { ok = false; break; }
        Vec3 box = st.box();
        if (phase == 0) {
            if (!(lorenz_f(enc_step).v[2].hi < 0.0)) { ok = false; break; }
            if (box.v[2].hi < 27.0) phase = 1;
        } else if (phase == 1) {
            if (enc_step.v[2].hi >= 27.0) {
                Vec3 te = std_to_tucker(enc_step);
                if (!(te.v[0].mig() > 6.0 || te.v[1].mig() > 6.0)) { ok = false; break; }
            }
            if (box.v[2].lo > 27.0) phase = 2;
        } else {
            Ivl fz_step = lorenz_f(enc_step).v[2];
            if (!(enc_step.v[2].lo > 27.0 || fz_step.lo > 0.0 || (fz_step.hi < 0.0 && box.v[2].lo > 27.0))) {
                ok = false; break;
            }
        }
    }
    if (ok && phase >= 1) return true;
    if (depth >= 10) return false;
    if (X0.wid() >= X1.wid()) {
        double m = X0.mid();
        return verify_box_tau_gt_half(Ivl(X0.lo, m), X1, depth + 1)
            && verify_box_tau_gt_half(Ivl(m, X0.hi), X1, depth + 1);
    } else {
        double m = X1.mid();
        return verify_box_tau_gt_half(X0, Ivl(X1.lo, m), depth + 1)
            && verify_box_tau_gt_half(X0, Ivl(m, X1.hi), depth + 1);
    }
}

static bool verify_ni_dynamics_and_prop51() {
    // 1. Verify f_z bounds on all 400 boxes of N_I^+ and angle/expansion ranges
    double fz_min_lo = 0.0, fz_max_hi = -1e9;
    double amin_min = 1e9, amax_max = -1e9, exp_min_all = 1e9;
    int nf_count = 0, nf_idx = -1;
    const Ivl scale10(10000000000.0);
    for (int i = 0; i < NI_BOX_COUNT; ++i) {
        Ivl X0((NI_BOXES[i].x0 - 1) / 256.0, (NI_BOXES[i].x1 + 1) / 256.0);
        Ivl X1((NI_BOXES[i].y0 - 1) / 256.0, (NI_BOXES[i].y1 + 1) / 256.0);
        Vec3 std_box = tucker_to_std(X0, X1, Ivl(27.0));
        Ivl fz = lorenz_f(std_box).v[2];
        if (!(fz.hi < -15.0 && fz.lo > -77.0)) return false;
        fz_min_lo = std::min(fz_min_lo, fz.lo);
        fz_max_hi = std::max(fz_max_hi, fz.hi);
        Ivl amin = Ivl((double)NI_BOXES[i].amin_1e10) / scale10;
        Ivl amax = Ivl((double)NI_BOXES[i].amax_1e10) / scale10;
        Ivl exp_i = Ivl((double)NI_BOXES[i].exp_1e10) / scale10;
        if (!(amin.lo > -1.51 && amax.hi <= 53.700001 && exp_i.lo > 0.3027)) return false;
        amin_min = std::min(amin_min, amin.lo);
        amax_max = std::max(amax_max, amax.hi);
        exp_min_all = std::min(exp_min_all, exp_i.lo);
        if (NI_BOXES[i].nf) { ++nf_count; nf_idx = i; }
    }
    if (nf_count != 1 || nf_idx != 221) return false;

    // 2. Certify tau(p) > 0.5 on ALL 400 boxes of N_I^+ (and by S-symmetry on N_I)
    std::atomic<int> tau_fail{0};
    #pragma omp parallel
    {
        if (fesetround(FE_UPWARD) != 0 || fegetround() != FE_UPWARD) std::abort();
        #pragma omp for schedule(dynamic, 1)
        for (int i = 0; i < NI_BOX_COUNT; ++i) {
            Ivl X0((NI_BOXES[i].x0 - 1) / 256.0, (NI_BOXES[i].x1 + 1) / 256.0);
            Ivl X1((NI_BOXES[i].y0 - 1) / 256.0, (NI_BOXES[i].y1 + 1) / 256.0);
            if (!verify_box_tau_gt_half(X0, X1, 0)) ++tau_fail;
        }
    }
    if (tau_fail.load() > 0) return false;

    // Rigorous Liouville bound on det(DR) over all of N_I \ Gamma
    Ivl ratio_fz = Ivl(-fz_min_lo) / Ivl(-fz_max_hi);
    Ivl det_max = ratio_fz * exp_ivl((-Ivl(41.0) / Ivl(3.0)) * Ivl(0.5));
    if (!(det_max.hi < 0.0055)) return false;

    // 3. Exact Tucker Proposition 5.1 combinatorial certificate on Result_File_Coarse
    // Using Immler's exact get_results overlap predicate on symmetrized 800-box list
    std::vector<std::vector<std::pair<int, int>>> adj_signed(NI_BOX_COUNT);
    std::vector<std::vector<int>> adj_upper(NI_BOX_COUNT);
    for (int i = 0; i < NI_BOX_COUNT; ++i) {
        int rx0 = NI_BOXES[i].rx0, ry0 = NI_BOXES[i].ry0;
        int rx1 = NI_BOXES[i].rx1, ry1 = NI_BOXES[i].ry1;
        for (int j = 0; j < NI_BOX_COUNT; ++j) {
            bool hit_u = (rx0 <= NI_BOXES[j].x1 && NI_BOXES[j].x0 <= rx1 &&
                          ry0 <= NI_BOXES[j].y1 && NI_BOXES[j].y0 <= ry1);
            int mx0 = -NI_BOXES[j].x1, mx1 = -NI_BOXES[j].x0;
            int my0 = -NI_BOXES[j].y1, my1 = -NI_BOXES[j].y0;
            bool hit_l = (rx0 <= mx1 && mx0 <= rx1 && ry0 <= my1 && my0 <= ry1);
            if (hit_u) adj_signed[i].push_back({+1, j});
            if (hit_l) adj_signed[i].push_back({-1, j});
            if (hit_u || hit_l) adj_upper[i].push_back(j);
        }
        if (adj_upper[i].empty()) return false;
    }

    // F0 = boxes 167..272 (exact match to Immler's -128 <= x0 && x1 <= 512)
    auto in_F0 = [](int idx) { return idx >= 167 && idx <= 272; };
    for (int i = 0; i < NI_BOX_COUNT; ++i) {
        bool immler_f0 = (-128 <= NI_BOXES[i].x0 && NI_BOXES[i].x1 <= 512);
        if (immler_f0 != in_F0(i)) return false;
    }
    double min_f0_exp = 1e9;
    for (int i = 167; i <= 272; ++i) {
        Ivl e = Ivl((double)NI_BOXES[i].exp_1e10) / scale10;
        min_f0_exp = std::min(min_f0_exp, e.lo);
    }
    if (!(min_f0_exp > 1.1689)) return false;

    // Verify N_I \ F0 is acyclic (DAG) and compute max steps to enter F0 + min expansion DP
    std::vector<int> vis(NI_BOX_COUNT, 0), max_steps(NI_BOX_COUNT, 0);
    std::vector<double> dp_to_f0(NI_BOX_COUNT, 0.0);
    auto dfs = [&](auto&& self, int u) -> bool {
        if (in_F0(u)) { max_steps[u] = 0; dp_to_f0[u] = 1.0; return true; }
        if (vis[u] == 1) return false; // cycle!
        if (vis[u] == 2) return true;
        vis[u] = 1;
        int best_s = 0;
        double best_e = 1e30;
        Ivl eu = Ivl((double)NI_BOXES[u].exp_1e10) / scale10;
        for (int v : adj_upper[u]) {
            if (!self(self, v)) return false;
            best_s = std::max(best_s, 1 + max_steps[v]);
            Ivl pv = Ivl((double)NI_BOXES[v].preexp_1e10) / scale10;
            double step_e = std::max(eu.lo, pv.lo);
            best_e = std::min(best_e, mul_dn(step_e, dp_to_f0[v]));
        }
        vis[u] = 2;
        max_steps[u] = best_s;
        dp_to_f0[u] = best_e;
        return true;
    };
    int global_max_steps = 0;
    for (int i = 0; i < NI_BOX_COUNT; ++i) {
        if (!in_F0(i)) {
            if (!dfs(dfs, i)) return false;
            global_max_steps = std::max(global_max_steps, max_steps[i]);
        }
    }

    double min_excursion = 1e30;
    for (int u = 167; u <= 272; ++u) {
        Ivl eu = Ivl((double)NI_BOXES[u].exp_1e10) / scale10;
        for (int v : adj_upper[u]) {
            if (!in_F0(v)) {
                Ivl pv = Ivl((double)NI_BOXES[v].preexp_1e10) / scale10;
                double step_e = std::max(eu.lo, pv.lo);
                min_excursion = std::min(min_excursion, mul_dn(step_e, dp_to_f0[v]));
            }
        }
    }
    if (!(min_excursion > 2.989)) return false;

    // Also verify every box in F0 whose return hits box 167 has 1-step exp >= 2.59 (so 2-step into [244..248] > 3.02)
    for (int u = 167; u <= 272; ++u) {
        bool hits_167 = false;
        for (int v : adj_upper[u]) if (v == 167) { hits_167 = true; break; }
        if (hits_167) {
            Ivl eu = Ivl((double)NI_BOXES[u].exp_1e10) / scale10;
            if (!(eu.lo > 2.59)) return false;
        }
    }

    // Verify monotonicity/covering-chain box transitions on Result_File_Coarse
    for (int i = 273; i < NI_BOX_COUNT; ++i) {
        for (auto [sd, j] : adj_signed[i]) if (sd != +1 || j >= i) return false;
    }
    for (int i = 222; i < NI_BOX_COUNT; ++i) {
        for (auto [sd, j] : adj_signed[i]) if (sd != +1) return false;
    }
    for (int i = 0; i <= 219; ++i) {
        for (auto [sd, j] : adj_signed[i]) if (sd != -1) return false;
    }
    auto check_ret_range = [&](int src, int exp_sd, int lo_idx, int hi_idx) -> bool {
        if (adj_signed[src].empty()) return false;
        for (auto [sd, j] : adj_signed[src]) {
            if (sd != exp_sd || j < lo_idx || j > hi_idx) return false;
        }
        return true;
    };
    if (!check_ret_range(3,   -1, 395, 397)) return false;
    if (!check_ret_range(167, -1, 244, 248)) return false;
    if (!check_ret_range(248, +1, 200, 205)) return false;
    if (!check_ret_range(205, -1, 171, 178)) return false;
    if (!check_ret_range(272, +1, 243, 247)) return false;
    if (!check_ret_range(247, +1, 198, 203)) return false;
    if (!check_ret_range(203, -1, 176, 183)) return false;
    if (!check_ret_range(395, +1, 392, 394)) return false;
    if (!check_ret_range(392, +1, 389, 391)) return false;
    if (!check_ret_range(389, +1, 386, 388)) return false;

    // Format upper/lower bounds conservatively (outward decimal rounding)
    printf("[Check 1b] N_I area contraction (tau>0.5, det(DR)<=");
    print_up(det_max.hi, 6);
    printf(") & Tucker Prop. 5.1 (max_out=%d, F0_exp>=", global_max_steps);
    print_dn(min_f0_exp, 4);
    printf(", exc_exp>=");
    print_dn(min_excursion, 4);
    printf(", 4-step l.e.o. chain): PASS\n");
    return true;
}

// ============================================================
// 4. Certify q^+ in W^u(0)^+ cap int(N_I^+ \setminus \Gamma)
// ============================================================
static bool certify_q_plus() {
    double eps = 1.0 / 8192.0, c1 = 1.0 / 1024.0, c2 = 1.0 / 128.0;
    Ivl X0_rng(0.0, eps), s1(-c1, c1), s2(-c2, c2);
    if (!((E1 - K1 * (Ivl(1.0) + s1) * (s2 * X0_rng)).lo > 10.0)) return false;
    Ivl q1 = Ivl(c1) * K1 * (Ivl(1.0) + s1) * (s2 * X0_rng);
    if (!((Ivl(c1)*Ivl(c1)*E2 + q1).hi < 0.0 && (Ivl(c1)*Ivl(c1)*E2 - q1).hi < 0.0)) return false;
    Ivl q2 = Ivl(c2) * (Ivl(1.0) + s1) * (K2 + K3 * s1) * X0_rng;
    if (!((Ivl(c2)*Ivl(c2)*E3 + q2).hi < 0.0 && (Ivl(c2)*Ivl(c2)*E3 - q2).hi < 0.0)) return false;

    Vec3 x_init = tucker_to_std(Ivl(eps), Ivl(-c1 * eps, c1 * eps), Ivl(-c2 * eps, c2 * eps));
    LohnerState st;
    for (int i = 0; i < 3; ++i) {
        st.m[i] = x_init.v[i].mid(); st.r0.v[i] = x_init.v[i] - Ivl(st.m[i]); st.r.v[i] = Ivl(0.0);
        for (int j = 0; j < 3; ++j) {
            st.C[i][j] = st.B[i][j] = st.BJ[i][j] = st.Jm[i][j] = (i == j) ? 1.0 : 0.0;
            st.Jr.m[i][j] = Ivl(0.0);
        }
    }
    double h = 1.0 / 128.0;
    int step = 0; bool above = false, crossing = false;
    std::vector<LohnerState> cstates;
    while (step < 384) {
        LohnerState prev = st;
        Vec3 enc_step;
        if (!lohner_advance(st, h, false, enc_step)) return false;
        ++step;
        Vec3 box = st.box();
        if (!above && box.v[2].lo > 27.0) above = true;
        if (above) {
            if (!crossing && box.v[2].lo <= 27.0) { crossing = true; cstates.push_back(prev); }
            else if (crossing) cstates.push_back(prev);
            if (crossing && box.v[2].hi < 27.0) {
                bool first = true; Vec3 x_hull;
                for (const auto& cs : cstates) {
                    Vec3 Ycs = cs.box(), enc_Y;
                    if (!rough_enclosure_x(Ycs, h, enc_Y)) return false;
                    if (!(lorenz_f(enc_Y).v[2].hi < 0.0)) return false;
                    Mat3 enc_J; if (!rough_enclosure_J(enc_Y, h, enc_J)) return false;
                    Mat3 Cold, Bold;
                    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { Cold.m[i][j] = Ivl(cs.C[i][j]); Bold.m[i][j] = Ivl(cs.B[i][j]); }
                    Vec3 m0 = {{Ivl(cs.m[0]), Ivl(cs.m[1]), Ivl(cs.m[2])}};
                    auto eval_z = [&](double dt) -> Ivl {
                        Vec3 pm2; taylor_step_x(m0, Ivl(dt), enc_Y, pm2);
                        Mat3 M2;  taylor_step_J(Ycs, Ivl(dt), enc_Y, enc_J, M2);
                        return pm2.v[2] + mat_vec(mat_mul(M2, Cold), cs.r0).v[2] + mat_vec(mat_mul(M2, Bold), cs.r).v[2];
                    };
                    Ivl z0 = eval_z(0.0), z1 = eval_z(h);
                    if (z0.hi < 27.0 || z1.lo > 27.0) continue;
                    double dt_lo = 0.0, dt_hi = h;
                    if (z0.lo > 27.0) { double a=0, b=h; for (int it=0;it<26;++it){double m=0.5*(a+b); if(eval_z(m).lo>27.0) a=m; else b=m;} dt_lo=a; }
                    if (z1.hi < 27.0) { double a=dt_lo, b=h; for (int it=0;it<26;++it){double m=0.5*(a+b); if(eval_z(m).hi<27.0) b=m; else a=m;} dt_hi=b; }
                    if (dt_lo > dt_hi) return false;
                    Ivl dt_ivl(dt_lo, dt_hi);
                    Vec3 pm; taylor_step_x(m0, dt_ivl, enc_Y, pm);
                    Mat3 Mdt; taylor_step_J(Ycs, dt_ivl, enc_Y, enc_J, Mdt);
                    Vec3 d1 = mat_vec(mat_mul(Mdt, Cold), cs.r0), d2 = mat_vec(mat_mul(Mdt, Bold), cs.r);
                    Vec3 xc = {{ pm.v[0] + d1.v[0] + d2.v[0], pm.v[1] + d1.v[1] + d2.v[1], Ivl(27.0) }};
                    if (first) { x_hull = xc; first = false; }
                    else for (int i = 0; i < 3; ++i) x_hull.v[i] = hull(x_hull.v[i], xc.v[i]);
                }
                if (first) return false;
                Vec3 tc = std_to_tucker(x_hull);
                bool inside = strictly_inside_NI_minus_Gamma(tc.v[0], tc.v[1]);
                printf("[Check 2] q^+ in W^u(0)^+ cap Sigma: X0=[");
                print_dn(tc.v[0].lo, 6); printf(", "); print_up(tc.v[0].hi, 6);
                printf("], X1=[");
                print_dn(tc.v[1].lo, 6); printf(", "); print_up(tc.v[1].hi, 6);
                printf("] -> inside int(N_I^+\\Gamma): %s\n", inside ? "PASS" : "FAIL");
                return inside;
            }
        }
    }
    return false;
}

// ============================================================
// 5. Centerline polynomial psi(u) & strict 1st-return (u,v) map
// ============================================================
inline Ivl psi_ivl(const Ivl& u) {
    Ivl sc(1000000.0);
    return (Ivl(1888756.0) + u*(Ivl(332603.0) + u*(Ivl(-41210.0) + u*(Ivl(3746.0)
          + u*(Ivl(-369.0) + u*(Ivl(46.0) + u*Ivl(-4.0))))))) / sc;
}
inline Ivl dpsi_ivl(const Ivl& u) {
    Ivl sc(1000000.0);
    return (Ivl(332603.0) + u*(Ivl(-82420.0) + u*(Ivl(11238.0) + u*(Ivl(-1476.0)
          + u*(Ivl(230.0) + u*Ivl(-24.0)))))) / sc;
}

struct StepUV {
    bool ok;
    int sign;
    Ivl u, v, T, det;
    Ivl DG[2][2];
};

static StepUV poincare_uv_1step_raw(const Ivl& u_in, const Ivl& v_in, bool compute_J) {
    StepUV res; res.ok = false;
    Ivl X0_in = u_in, X1_in = psi_ivl(u_in) + v_in;
    Vec3 x_init = tucker_to_std(X0_in, X1_in, Ivl(27.0));
    Vec3 f_init = lorenz_f(x_init);
    if (!(f_init.v[2].hi < 0.0)) return res;

    double um = u_in.mid(), vm = v_in.mid();
    Ivl du = u_in - Ivl(um), dv = v_in - Ivl(vm);
    Ivl X1_m = psi_ivl(Ivl(um)) + Ivl(vm);
    Vec3 x_mid = tucker_to_std(Ivl(um), X1_m, Ivl(27.0));
    Ivl dpsi_u = dpsi_ivl(u_in);
    double dp_m = dpsi_u.mid();
    Ivl dpsi_rem = (dpsi_u - Ivl(dp_m)) * du;

    LohnerState st;
    for (int i = 0; i < 3; ++i) st.m[i] = x_mid.v[i].mid();
    Vec3 m_rem = {{ x_mid.v[0] - Ivl(st.m[0]), x_mid.v[1] - Ivl(st.m[1]), x_mid.v[2] - Ivl(st.m[2]) }};
    Ivl c00 = Ivl(1.0) + Ivl(dp_m), c10 = K2 + K3 * Ivl(dp_m), c01 = Ivl(1.0), c11 = K3;
    st.C[0][0] = c00.mid(); st.C[0][1] = c01.mid(); st.C[0][2] = 0.0;
    st.C[1][0] = c10.mid(); st.C[1][1] = c11.mid(); st.C[1][2] = 0.0;
    st.C[2][0] = 0.0;       st.C[2][1] = 0.0;       st.C[2][2] = 1.0;
    st.r0 = {{ du, dv, Ivl(0.0) }};
    st.r.v[0] = m_rem.v[0] + (c00 - Ivl(st.C[0][0]))*du + (c01 - Ivl(st.C[0][1]))*dv + dpsi_rem;
    st.r.v[1] = m_rem.v[1] + (c10 - Ivl(st.C[1][0]))*du + (c11 - Ivl(st.C[1][1]))*dv + K3 * dpsi_rem;
    st.r.v[2] = m_rem.v[2];

    Ivl j00 = Ivl(1.0) + dpsi_u, j10 = K2 + K3 * dpsi_u;
    Ivl Jinit[3][3] = {{j00, Ivl(1.0), Ivl(0.0)}, {j10, K3, Ivl(0.0)}, {Ivl(0.0), Ivl(0.0), Ivl(1.0)}};
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
        st.B[i][j] = (i == j) ? 1.0 : 0.0;
        st.BJ[i][j] = (i == j) ? 1.0 : 0.0;
        st.Jm[i][j] = Jinit[i][j].mid();
        st.Jr.m[i][j] = Jinit[i][j] - Ivl(st.Jm[i][j]);
    }

    // Strict first-return phase state machine:
    // phase 0: leaving Sigma downward (f_z < 0 until z < 27 strictly)
    // phase 1: below z=27, then rising upward across z=27 strictly outside Sigma=[-6,6]^2 x {27}
    // phase 2: strictly above z=27 (enc_Y.z > 27 strictly until crossing starts)
    // phase 3: monotone downward crossing (f_z < 0 strictly) into (-6,6)^2 x {27}
    int phase = 0;
    int cur_t_128 = 0;
    std::vector<LohnerState> cstates;
    std::vector<int> ct0_128, ch_128;

    while (cur_t_128 < 205) { // up to 205/128 ~ 1.6015
        int h_128 = (phase >= 2 && st.box().v[2].lo < 29.0) ? 1 : 2; // 1/128 or 1/64
        double h = h_128 / 128.0;
        LohnerState prev = st;
        Vec3 enc_step;
        if (!lohner_advance(st, h, compute_J, enc_step)) return res;
        Vec3 box = st.box();

        if (phase == 0) {
            // Must leave z=27 strictly downward
            if (!(lorenz_f(enc_step).v[2].hi < 0.0)) return res;
            if (box.v[2].hi < 27.0) phase = 1;
        } else if (phase == 1) {
            // Whenever enc_step touches z=27 while rising, must be strictly outside Sigma=[-6,6]^2 x {27}
            if (enc_step.v[2].hi >= 27.0) {
                Vec3 te = std_to_tucker(enc_step);
                if (!(te.v[0].mig() > 6.0 || te.v[1].mig() > 6.0)) return res;
            }
            if (box.v[2].lo > 27.0) phase = 2;
        } else if (phase == 2) {
            if (box.v[2].lo <= 27.0) {
                phase = 3;
                cstates.clear(); ct0_128.clear(); ch_128.clear();
                cstates.push_back(prev); ct0_128.push_back(cur_t_128); ch_128.push_back(h_128);
            } else {
                // Verify entire trajectory step stayed strictly above z=27:
                // either enc_step.z > 27, or z is strictly increasing from prev.z > 27,
                // or z is strictly decreasing to box.z > 27!
                Ivl fz_step = lorenz_f(enc_step).v[2];
                if (!(enc_step.v[2].lo > 27.0 || fz_step.lo > 0.0 || fz_step.hi < 0.0)) return res;
            }
        } else if (phase == 3) {
            cstates.push_back(prev); ct0_128.push_back(cur_t_128); ch_128.push_back(h_128);
        }

        if (phase == 3 && box.v[2].hi < 27.0) {
            bool first = true;
            int first_sc = 0;
            Vec3 x_hull; Ivl DG_hull[2][2]; Ivl T_hull;
            for (size_t idx = 0; idx < cstates.size(); ++idx) {
                const LohnerState& cs = cstates[idx];
                double hc = ch_128[idx] / 128.0;
                Vec3 Ycs = cs.box(), enc_Y;
                if (!rough_enclosure_x(Ycs, hc, enc_Y)) return res;
                Mat3 enc_J;
                if (!rough_enclosure_J(enc_Y, hc, enc_J)) return res;
                if (!(lorenz_f(enc_Y).v[2].hi < 0.0)) return res;
                Mat3 Cold, Bold;
                for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
                    Cold.m[i][j] = Ivl(cs.C[i][j]); Bold.m[i][j] = Ivl(cs.B[i][j]);
                }
                Vec3 m0 = {{Ivl(cs.m[0]), Ivl(cs.m[1]), Ivl(cs.m[2])}};
                auto eval_z = [&](double dt) -> Ivl {
                    Vec3 pm; taylor_step_x(m0, Ivl(dt), enc_Y, pm);
                    Mat3 M;  taylor_step_J(Ycs, Ivl(dt), enc_Y, enc_J, M);
                    return pm.v[2] + mat_vec(mat_mul(M, Cold), cs.r0).v[2] + mat_vec(mat_mul(M, Bold), cs.r).v[2];
                };
                Ivl z0 = eval_z(0.0), z1 = eval_z(hc);
                if (z0.hi < 27.0 || z1.lo > 27.0) continue;
                double dt_lo = 0.0, dt_hi = hc;
                if (z0.lo > 27.0) {
                    double a = 0.0, b = hc;
                    for (int it = 0; it < 24; ++it) { double mid = 0.5*(a+b); if (eval_z(mid).lo > 27.0) a = mid; else b = mid; }
                    dt_lo = a;
                }
                if (z1.hi < 27.0) {
                    double a = dt_lo, b = hc;
                    for (int it = 0; it < 24; ++it) { double mid = 0.5*(a+b); if (eval_z(mid).hi < 27.0) b = mid; else a = mid; }
                    dt_hi = b;
                }
                if (dt_lo > dt_hi) return res;
                Ivl dt_ivl(dt_lo, dt_hi);
                Vec3 pm; taylor_step_x(m0, dt_ivl, enc_Y, pm);
                Mat3 Mdt; taylor_step_J(Ycs, dt_ivl, enc_Y, enc_J, Mdt);
                Vec3 d1 = mat_vec(mat_mul(Mdt, Cold), cs.r0), d2 = mat_vec(mat_mul(Mdt, Bold), cs.r);
                Vec3 xc = {{ pm.v[0] + d1.v[0] + d2.v[0], pm.v[1] + d1.v[1] + d2.v[1], Ivl(27.0) }};
                Ivl Tc = Ivl((double)ct0_128[idx]) / Ivl(128.0) + dt_ivl;
                Ivl DGc[2][2];
                if (compute_J) {
                    Vec3 fc = lorenz_f(xc);
                    if (!(fc.v[2].hi < 0.0)) return res;
                    Vec3 tc = std_to_tucker(xc);
                    Ivl side_c = Ivl(5.0) * tc.v[1] - Ivl(2.0) * tc.v[0];
                    int sc = (side_c.lo > 0.0) ? 1 : ((side_c.hi < 0.0) ? -1 : 0);
                    if (sc == 0) return res;
                    if (first) first_sc = sc;
                    else if (sc != first_sc) return res;
                    Ivl uc = Ivl((double)sc) * tc.v[0];
                    Ivl qc = dpsi_ivl(uc);
                    Ivl r0 = fc.v[0] / fc.v[2], r1 = fc.v[1] / fc.v[2];
                    Ivl Pinv[2][2] = {{-Ivl((double)sc)*K1*K3, Ivl((double)sc)*K1},
                                      { Ivl((double)sc)*K1*K2, -Ivl((double)sc)*K1}};
                    Ivl SP[2][2] = {
                        {Pinv[0][0], Pinv[0][1]},
                        {Pinv[1][0] - qc*Pinv[0][0], Pinv[1][1] - qc*Pinv[0][1]}
                    };
                    Ivl Q[2][3];
                    for (int i = 0; i < 2; ++i) {
                        Q[i][0] = SP[i][0]; Q[i][1] = SP[i][1]; Q[i][2] = -(SP[i][0]*r0 + SP[i][1]*r1);
                    }
                    Ivl QM[2][3], QM_BJ[2][3];
                    for (int i = 0; i < 2; ++i) for (int j = 0; j < 3; ++j)
                        QM[i][j] = Q[i][0]*Mdt.m[0][j] + Q[i][1]*Mdt.m[1][j] + Q[i][2]*Mdt.m[2][j];
                    for (int i = 0; i < 2; ++i) for (int j = 0; j < 3; ++j)
                        QM_BJ[i][j] = QM[i][0]*Ivl(cs.BJ[0][j]) + QM[i][1]*Ivl(cs.BJ[1][j]) + QM[i][2]*Ivl(cs.BJ[2][j]);
                    for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) {
                        Ivl main_t = QM[i][0]*Ivl(cs.Jm[0][j]) + QM[i][1]*Ivl(cs.Jm[1][j]) + QM[i][2]*Ivl(cs.Jm[2][j]);
                        Ivl err_t  = QM_BJ[i][0]*cs.Jr.m[0][j] + QM_BJ[i][1]*cs.Jr.m[1][j] + QM_BJ[i][2]*cs.Jr.m[2][j];
                        DGc[i][j] = main_t + err_t;
                    }
                }
                if (first) {
                    x_hull = xc; T_hull = Tc;
                    if (compute_J) for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) DG_hull[i][j] = DGc[i][j];
                    first = false;
                } else {
                    for (int i = 0; i < 3; ++i) x_hull.v[i] = hull(x_hull.v[i], xc.v[i]);
                    T_hull = hull(T_hull, Tc);
                    if (compute_J) for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) DG_hull[i][j] = hull(DG_hull[i][j], DGc[i][j]);
                }
            }
            if (first) return res;
            Vec3 f_cross = lorenz_f(x_hull);
            if (!(f_cross.v[2].hi < 0.0)) return res;
            Vec3 t_cross = std_to_tucker(x_hull);
            // Verify strictly inside Tucker's Sigma = [-6, 6]^2 x {27}
            if (!(t_cross.v[0].mag() < 6.0 && t_cross.v[1].mag() < 6.0)) return res;
            Ivl side = Ivl(5.0) * t_cross.v[1] - Ivl(2.0) * t_cross.v[0];
            int sgn = (side.lo > 0.0) ? 1 : ((side.hi < 0.0) ? -1 : 0);
            if (sgn == 0) return res;
            res.ok = true;
            res.sign = sgn;
            res.u = Ivl((double)sgn) * t_cross.v[0];
            res.v = Ivl((double)sgn) * t_cross.v[1] - psi_ivl(res.u);
            res.T = T_hull;
            res.det = (f_init.v[2] / f_cross.v[2]) * exp_ivl((-Ivl(41.0) / Ivl(3.0)) * T_hull);
            if (compute_J) for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) res.DG[i][j] = DG_hull[i][j];
            return res;
        }
        cur_t_128 += h_128;
    }
    return res;
}

static StepUV poincare_uv_1step(const Ivl& u_in, const Ivl& v_in) {
    StepUV rb = poincare_uv_1step_raw(u_in, v_in, true);
    if (!rb.ok) return rb;
    if (u_in.wid() > 0.0 || v_in.wid() > 0.0) {
        double um = u_in.mid(), vm = v_in.mid();
        StepUV rm = poincare_uv_1step_raw(Ivl(um), Ivl(vm), false);
        if (rm.ok && rm.sign == rb.sign) {
            Ivl du = u_in - Ivl(um), dv = v_in - Ivl(vm);
            Ivl mu = rm.u + rb.DG[0][0]*du + rb.DG[0][1]*dv;
            Ivl mv = rm.v + rb.DG[1][0]*du + rb.DG[1][1]*dv;
            if (!intersect(rb.u, mu, rb.u)) { rb.ok = false; return rb; }
            if (!intersect(rb.v, mv, rb.v)) { rb.ok = false; return rb; }
        }
    }
    return rb;
}

// ============================================================
// 6. Adaptive Elementary Cell & Edge Certifier
// ============================================================
static const double DELTA = 1.0 / 2048.0; // exact dyadic = 0.00048828125
static const double ALPHA = 5.0 / 32.0;   // exact dyadic = 0.15625

struct CellCert {
    bool ok;
    int sign;
    Ivl u_out;
    double Mtilde_hi; // rigorous upper bound on (|A| + ALPHA * |B|) / det
    int subboxes;
};

static bool certify_subbox(const Ivl& u_in, const Ivl& v_in, int depth, int expected_sign,
                           Ivl& u_out_hull, double& Mtilde_max, int& count) {
    StepUV r = poincare_uv_1step(u_in, v_in);
    bool pass = false;
    if (r.ok && r.sign == expected_sign) {
        bool v_ok = (r.v.lo > -DELTA && r.v.hi < DELTA);
        Ivl A = r.DG[0][0], B = r.DG[0][1], C = r.DG[1][0], E = r.DG[1][1];
        bool A_sgn_ok = (expected_sign == -1) ? (A.hi < 0.0) : (A.lo > 0.0);
        double Amig = A.mig(), Bmag = B.mag(), Cmag = C.mag(), Emag = E.mag();
        double denom = sub_dn(Amig, mul_up(ALPHA, Bmag));
        bool cone_ok = (denom > 0.0) && (div_up(add_up(Cmag, mul_up(ALPHA, Emag)), denom) <= ALPHA);
        bool tight_ok = (Amig > 0.0) && (A.wid() <= 0.40 * Amig) && (r.det.wid() <= 0.15 * r.det.lo);
        if (v_ok && A_sgn_ok && cone_ok && tight_ok) {
            pass = true;
            double Mtilde = div_up(add_up(A.mag(), mul_up(ALPHA, Bmag)), r.det.lo);
            if (count == 0) { u_out_hull = r.u; Mtilde_max = Mtilde; }
            else { u_out_hull = hull(u_out_hull, r.u); Mtilde_max = std::max(Mtilde_max, Mtilde); }
            ++count;
        }
    }
    if (pass) return true;
    if (depth >= 14) return false;
    if (u_in.wid() >= 1.5 * v_in.wid()) {
        double m = u_in.mid();
        return certify_subbox(Ivl(u_in.lo, m), v_in, depth + 1, expected_sign, u_out_hull, Mtilde_max, count)
            && certify_subbox(Ivl(m, u_in.hi), v_in, depth + 1, expected_sign, u_out_hull, Mtilde_max, count);
    } else {
        double m = v_in.mid();
        return certify_subbox(u_in, Ivl(v_in.lo, m), depth + 1, expected_sign, u_out_hull, Mtilde_max, count)
            && certify_subbox(u_in, Ivl(m, v_in.hi), depth + 1, expected_sign, u_out_hull, Mtilde_max, count);
    }
}

static bool certify_edge(double u_pt, int expected_sign, Ivl& u_out_hull) {
    std::vector<Ivl> work = { Ivl(-DELTA, 0.0), Ivl(0.0, DELTA) };
    bool first = true;
    while (!work.empty()) {
        Ivl vb = work.back(); work.pop_back();
        StepUV r = poincare_uv_1step(Ivl(u_pt), vb);
        if (r.ok && r.sign == expected_sign && r.u.wid() < 0.01) {
            if (first) { u_out_hull = r.u; first = false; }
            else u_out_hull = hull(u_out_hull, r.u);
        } else {
            if (vb.wid() < 1e-6) return false;
            double m = vb.mid();
            work.push_back(Ivl(vb.lo, m)); work.push_back(Ivl(m, vb.hi));
        }
    }
    return !first;
}

int main() {
    auto t0 = std::chrono::steady_clock::now();
    if (fesetround(FE_UPWARD) != 0) { fprintf(stderr, "fesetround(FE_UPWARD) failed\n"); return 1; }
    init_constants();
    self_test_ivl();
    printf("[Check 0] Directed-rounding IEEE-754 interval arithmetic self-test: PASS\n");

    if (!verify_ni_properties()) { fprintf(stderr, "[Check 1] FAIL\n"); return 1; }
    printf("[Check 1] Immler/Tucker N_I^+ (400 dyadic boxes) seamlessness & N_I^+ cap N_I^- = empty: PASS\n");

    if (!verify_ni_dynamics_and_prop51()) { fprintf(stderr, "[Check 1b] FAIL\n"); return 1; }

    if (!certify_q_plus()) { fprintf(stderr, "[Check 2] FAIL\n"); return 1; }

    // Elementary dyadic grid on [-1.625, 2.625] = [-104/64, 168/64], excluding [44/64, 56/64] = [0.6875, 0.875]
    const int K0 = -104;
    const int K1_MAX = 168;
    const int NCELLS = K1_MAX - K0; // 272
    const int EXCL_LO = 44;         // 44/64 = 0.6875
    const int EXCL_HI = 56;         // 56/64 = 0.8750

    std::vector<uint8_t> active(NCELLS, 0);
    std::vector<int> cell_sign(NCELLS, 0);
    int n_active = 0;
    for (int i = 0; i < NCELLS; ++i) {
        int ka = K0 + i, kb = K0 + i + 1;
        if (kb <= EXCL_LO) { active[i] = 1; cell_sign[i] = -1; }
        else if (ka >= EXCL_HI) { active[i] = 1; cell_sign[i] = +1; }
        else continue;
        for (int sub = 0; sub < 8; ++sub) {
            Ivl u_sub((8*ka + sub) / 512.0, (8*ka + sub + 1) / 512.0);
            Ivl X1_sub = psi_ivl(u_sub) + Ivl(-DELTA, DELTA);
            if (!strictly_inside_NI_minus_Gamma(u_sub, X1_sub)) {
                fprintf(stderr, "[Check 3] FAIL cell %d\n", i);
                return 1;
            }
        }
        ++n_active;
    }
    printf("[Check 3] All %d elementary cells on [-1.625, 2.625] strictly inside int(N_I^+\\Gamma) (delta=1/2048): PASS\n", n_active);

    std::vector<CellCert> certs(NCELLS);
    std::vector<Ivl> edge_out(NCELLS + 1);
    std::atomic<int> fail_count{0};
    std::atomic<long long> total_subboxes{0};

    #pragma omp parallel
    {
        if (fesetround(FE_UPWARD) != 0 || fegetround() != FE_UPWARD) std::abort();

        #pragma omp for schedule(dynamic, 1)
        for (int i = 0; i < NCELLS; ++i) {
            if (!active[i]) continue;
            Ivl u_cell((K0 + i) / 64.0, (K0 + i + 1) / 64.0);
            Ivl u_hull; double Mtilde = 0.0; int cnt = 0;
            bool ok = certify_subbox(u_cell, Ivl(-DELTA, DELTA), 0, cell_sign[i], u_hull, Mtilde, cnt);
            certs[i] = {ok, cell_sign[i], u_hull, Mtilde, cnt};
            if (!ok) {
                ++fail_count;
                fprintf(stderr, "Cell %d [%.5f, %.5f] FAILED\n", i, u_cell.lo, u_cell.hi);
            } else {
                total_subboxes += cnt;
            }
        }

        #pragma omp for schedule(dynamic, 1)
        for (int i = 0; i <= NCELLS; ++i) {
            int k = K0 + i;
            int sgn = (k <= EXCL_LO) ? -1 : ((k >= EXCL_HI) ? +1 : 0);
            if (sgn == 0) continue;
            Ivl eh;
            if (certify_edge(k / 64.0, sgn, eh)) { edge_out[i] = eh; }
            else { ++fail_count; fprintf(stderr, "Edge %d FAILED\n", i); }
        }
    }

    if (fail_count > 0) { fprintf(stderr, "[Check 4] FAILED (%d)\n", fail_count.load()); return 1; }
    auto t1 = std::chrono::steady_clock::now();
    printf("[Check 4] All %d elementary cells (%lld sub-boxes) + edges certified (strict 1st return, cone alpha=5/32) in %.2fs: PASS\n",
           n_active, total_subboxes.load(), std::chrono::duration<double>(t1 - t0).count());

    // [Check 5] Overlapping 1-step Markov graph with W = 12 elementary cells (width 12/64 = 3/16 = 0.1875)
    // Certify EXACT rational lower bound L = 4113/2000 = 2 + 113/2000 = 2.0565!
    const int W = 12;
    const long long S_NUM = 113;
    const long long S_DEN = 2000;
    struct Vertex { int ia, ib, side; double ua, ub; };
    std::vector<Vertex> verts;
    for (int i = 0; i + W <= NCELLS; ++i) {
        if (!active[i]) continue;
        int sgn = cell_sign[i]; bool all_ok = true;
        for (int c = i; c < i + W; ++c) if (!active[c] || cell_sign[c] != sgn) { all_ok = false; break; }
        if (all_ok) verts.push_back({i, i + W, sgn, (K0 + i) / 64.0, (K0 + i + W) / 64.0});
    }
    int P = (int)verts.size();
    std::vector<std::vector<std::pair<int, double>>> in_edges(P);
    int total_edges = 0;
    for (int i = 0; i < P; ++i) {
        int bestL = -1, bestR = -1; double bestLamL = 0.0, bestLamR = 0.0;
        for (int j = 0; j < P; ++j) {
            const Ivl& eL = edge_out[verts[j].ia];
            const Ivl& eR = edge_out[verts[j].ib];
            bool covers = (verts[j].side == -1) ? (eL.lo > verts[i].ub && eR.hi < verts[i].ua)
                                                : (eL.hi < verts[i].ua && eR.lo > verts[i].ub);
            if (!covers) continue;
            double M_max = 0.0;
            Ivl target_ivl(verts[i].ua, verts[i].ub);
            for (int c = verts[j].ia; c < verts[j].ib; ++c)
                if (overlaps(certs[c].u_out, target_ivl)) M_max = std::max(M_max, certs[c].Mtilde_hi);
            if (M_max <= 0.0) continue;
            double lam = div_dn(1.0, M_max);
            if (lam <= 0.0 || lam >= 1.0) continue;
            if (verts[j].side == -1 && lam > bestLamL) { bestLamL = lam; bestL = j; }
            if (verts[j].side == +1 && lam > bestLamR) { bestLamR = lam; bestR = j; }
        }
        if (bestL >= 0) { in_edges[i].push_back({bestL, bestLamL}); ++total_edges; }
        if (bestR >= 0) { in_edges[i].push_back({bestR, bestLamR}); ++total_edges; }
    }

    // Power iteration to obtain positive Perron vector candidate for s = 113/2000
    std::vector<double> vec(P, 1.0), wvec(P, 0.0);
    double s_approx = (double)S_NUM / (double)S_DEN;
    for (int it = 0; it < 800; ++it) {
        double mx = 0.0;
        for (int i = 0; i < P; ++i) {
            double sum = 0.0;
            for (auto [j, l] : in_edges[i]) sum += std::pow(l, s_approx) * vec[j];
            wvec[i] = sum;
            if (sum > mx) mx = sum;
        }
        if (mx <= 0.0) { fprintf(stderr, "[Check 5] FAIL: zero spectral radius\n"); return 1; }
        for (int i = 0; i < P; ++i) vec[i] = wvec[i] / mx;
    }

    // Quantize positive Perron vector entries to exact positive integers <= 10^9 (< 2^53)
    Ivl s_ivl = Ivl((double)S_NUM) / Ivl((double)S_DEN);
    std::vector<long long> vq(P, 0);
    int n_act_v = 0, act_edges = 0;
    for (int i = 0; i < P; ++i) {
        if (vec[i] > 1e-6) {
            vq[i] = std::max(1LL, (long long)std::llround(vec[i] * 1e9));
            ++n_act_v;
        }
    }
    if (n_act_v == 0) { fprintf(stderr, "[Check 5] FAIL: no active vertices\n"); return 1; }

    double min_ratio = 1e9;
    for (int i = 0; i < P; ++i) {
        if (vq[i] == 0) continue;
        Ivl lhs(0.0);
        int deg = 0;
        for (auto [j, l] : in_edges[i]) {
            if (vq[j] == 0) continue;
            lhs = lhs + pow_ivl(Ivl(l), s_ivl) * Ivl((double)vq[j]);
            ++deg;
        }
        act_edges += deg;
        if (deg == 0 || !(lhs.lo >= (double)vq[i])) {
            fprintf(stderr, "[Check 5] FAIL at vertex %d (deg=%d, lhs.lo=%.6f < v=%lld)\n", i, deg, lhs.lo, vq[i]);
            return 1;
        }
        min_ratio = std::min(min_ratio, div_dn(lhs.lo, (double)vq[i]));
    }
    printf("[Check 5] Perron-Frobenius Markov certificate (W=%d, %d active vertices, %d edges, min_ratio=",
           W, n_act_v, act_edges);
    print_dn(min_ratio, 6);
    printf("): dim_H(Lambda) >= 4113/2000 = 2.0565: PASS\n");

    // [Check 6] Rigorous rational enclosure of Leonov's known upper bound:
    // dim_H(Lambda) <= dim_L(Lambda) = 3 - 2*(sigma + beta + 1) / (sigma + 1 + sqrt((sigma - 1)^2 + 4*sigma*rho))
    //                                = 3 - (82/3) / (11 + sqrt(1201))
    Ivl u_leonov = Ivl(3.0) - (Ivl(82.0) / Ivl(3.0)) / (Ivl(11.0) + TEMP_S);
    Ivl u_rat = Ivl(60033.0) / Ivl(25000.0); // 2.40132
    if (!(u_leonov.hi <= u_rat.lo)) { fprintf(stderr, "[Check 6] FAIL\n"); return 1; }
    printf("[Check 6] Leonov upper bound enclosure: dim_L in [");
    print_dn(u_leonov.lo, 8); printf(", "); print_up(u_leonov.hi, 8);
    printf("] <= 60033/25000 = 2.40132: PASS\n");

    auto t2 = std::chrono::steady_clock::now();
    double elapsed = std::chrono::duration<double>(t2 - t0).count();
    printf("\nALL CHECKS PASSED in %.2f s.\n", elapsed);
    printf("{\"valid\": true, \"L_rational\": \"4113/2000\", \"L_decimal\": 2.0565, "
           "\"U_rational\": \"60033/25000\", \"U_decimal\": 2.40132, \"width\": 0.34482, "
           "\"milestone\": 1, \"active_vertices\": %d, \"active_edges\": %d, "
           "\"subboxes_certified\": %lld, \"min_perron_ratio\": ",
           n_act_v, act_edges, total_subboxes.load());
    print_dn(min_ratio, 6);
    printf(", \"elapsed_sec\": %.2f}\n", elapsed);
    return 0;
}
