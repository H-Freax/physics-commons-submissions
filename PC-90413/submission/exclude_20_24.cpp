// Complete order-8 quotient lifting exclusion for d = 20 -> |B| = 24.
// Covers both abelian domains A in {Z_20, Z_2 x Z_10} and both non-involution-excluded
// targets of order 24: B = Z_3 x Z_8 and B = Z_3 x Z_4 x Z_2.
// (The third group Z_3 x Z_2^3 has |B[2]| = 8, excluded directly by |B| >= d + |B[2]| = 28 > 24.)
// Also runs a positive control (relaxing the cap to 4) verifying that order-8 lifts are found.

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <unordered_set>
#include <vector>

struct GroupA {
    int d = 20;
    std::vector<int> factors;
    int add[20][20], neg[20];
    std::vector<std::vector<int>> autos;
    std::vector<int> shifts;
    std::vector<bool> is_inv;
    uint32_t lo_tab[20][1024], hi_tab[20][1024];

    void init(const std::vector<int>& f) {
        factors = f;
        int r = (int)f.size();
        std::vector<std::vector<int>> elems(d, std::vector<int>(r));
        for (int i = 0; i < d; ++i) {
            int tmp = i;
            for (int j = r - 1; j >= 0; --j) { elems[i][j] = tmp % f[j]; tmp /= f[j]; }
        }
        auto idx = [&](const std::vector<int>& v) {
            int res = 0;
            for (int j = 0; j < r; ++j) res = res * f[j] + v[j];
            return res;
        };
        std::vector<int> v(r);
        for (int i = 0; i < d; ++i) {
            for (int k = 0; k < r; ++k) v[k] = (f[k] - elems[i][k]) % f[k];
            neg[i] = idx(v);
            for (int j = 0; j < d; ++j) {
                for (int k = 0; k < r; ++k) v[k] = (elems[i][k] + elems[j][k]) % f[k];
                add[i][j] = idx(v);
            }
        }
        std::vector<bool> vis(d, false);
        for (int a = 1; a < d; ++a) {
            if (vis[a]) continue;
            vis[a] = vis[neg[a]] = true;
            shifts.push_back(a);
            is_inv.push_back(neg[a] == a);
        }
        for (int a = 1; a < d; ++a) {
            int inv_row[20];
            for (int x = 0; x < d; ++x) inv_row[add[x][a]] = x;
            for (int m = 0; m < 1024; ++m) {
                uint32_t vl = 0, vh = 0;
                for (int b = 0; b < 10; ++b) {
                    if ((m >> b) & 1) {
                        vl |= 1u << inv_row[b];
                        vh |= 1u << inv_row[b + 10];
                    }
                }
                lo_tab[a][m] = vl;
                hi_tab[a][m] = vh;
            }
        }
        autos.clear();
        if (f.size() == 1) {
            for (int u = 1; u < 20; ++u) {
                if (std::gcd(u, 20) == 1) {
                    std::vector<int> p(20);
                    for (int x = 0; x < 20; ++x) p[x] = (u * x) % 20;
                    autos.push_back(p);
                }
            }
        } else {
            std::vector<int> ord2;
            for (int i = 1; i < 20; ++i) if (add[i][i] == 0) ord2.push_back(i);
            for (int im1 : ord2) {
                for (int im2 = 1; im2 < 20; ++im2) {
                    std::vector<int> p(20);
                    bool seen[20] = {};
                    int cnt = 0;
                    for (int x1 = 0; x1 < 2; ++x1) {
                        for (int x2 = 0; x2 < 10; ++x2) {
                            int val = x1 ? im1 : 0;
                            for (int t = 0; t < x2; ++t) val = add[val][im2];
                            int id = x1 * 10 + x2;
                            p[id] = val;
                            if (!seen[val]) { seen[val] = true; cnt++; }
                        }
                    }
                    if (cnt == 20) autos.push_back(p);
                }
            }
        }
    }

    inline uint32_t shift(uint32_t X, int a) const {
        return lo_tab[a][X & 1023u] | hi_tab[a][X >> 10];
    }

    uint32_t canon(uint32_t X) const {
        int w = __builtin_popcount(X);
        uint32_t best = 0xFFFFFFFFu;
        auto try_mask = [&](uint32_t M) {
            int pts[20], k = 0;
            for (int x = 0; x < 20; ++x) if ((M >> x) & 1) pts[k++] = x;
            for (const auto& aut : autos) {
                for (int bi = 0; bi < k; ++bi) {
                    int nb = neg[pts[bi]];
                    uint32_t m = 0;
                    for (int xi = 0; xi < k; ++xi) m |= 1u << aut[add[pts[xi]][nb]];
                    if (m < best) best = m;
                }
            }
        };
        try_mask(X);
        if (w == 10) try_mask(((1u << 20) - 1u) ^ X);
        return best;
    }
};

// Enumerate order-8 lifts of (X, Y) into H = C8 (kind=8) or H = C4 x C2 (kind=4).
// cap = 3 for |B|=24; cap = 4 is used only as a positive control.
static long long count_lift8(const GroupA& A, uint32_t X, uint32_t Y, int kind, int cap = 3) {
    int lo[20];
    for (int i = 0; i < 20; ++i) lo[i] = ((X >> i) & 1) + 2 * ((Y >> i) & 1);

    uint32_t sys_coeff[20] = {};
    int sys_rhs[20] = {};
    bool has_piv[20] = {};

    auto add_eq = [&](uint32_t coeff, int rhs) -> bool {
        coeff &= ~1u; // Z[0] = 0 by translation
        while (coeff) {
            int j = 31 - __builtin_clz(coeff);
            if (!has_piv[j]) {
                has_piv[j] = true;
                sys_coeff[j] = coeff;
                sys_rhs[j] = rhs;
                return true;
            }
            coeff ^= sys_coeff[j];
            rhs ^= sys_rhs[j];
        }
        return (rhs == 0);
    };

    struct Test { int a; uint32_t mask, carry; int cnt, lo_min, lo_max; bool inv_even; };
    std::vector<Test> tests;

    for (size_t si = 0; si < A.shifts.size(); ++si) {
        int a = A.shifts[si];
        bool inv = A.is_inv[si];
        for (int b = 0; b < 4; ++b) {
            uint32_t mask = 0, carry = 0, eq_coeff = 0;
            int cnt = 0;
            for (int x = 0; x < 20; ++x) {
                int y = A.add[x][a];
                int diff = (lo[y] - lo[x] + 4) & 3;
                if (diff == b) {
                    mask |= 1u << x;
                    if (kind == 8 && lo[y] < lo[x]) carry |= 1u << x;
                    eq_coeff ^= (1u << x) ^ (1u << y);
                    cnt++;
                }
            }
            if (cap == 3 && inv && ((kind == 8 && b == 0) || (kind == 4 && (b == 0 || b == 2)))) {
                if (cnt == 4) {
                    int rhs = __builtin_popcount(carry) & 1;
                    if (!add_eq(eq_coeff, rhs)) return 0;
                    tests.push_back({a, mask, carry, cnt, 2, 2, true});
                } else if (cnt == 2) {
                    int rhs = __builtin_popcount(carry) & 1;
                    if (!add_eq(eq_coeff, rhs)) return 0;
                    tests.push_back({a, mask, carry, cnt, 0, 2, true});
                } else if (cnt == 0) {
                    continue;
                } else {
                    return 0;
                }
            } else {
                if (cnt > 2 * cap) return 0;
                if (cnt == 2 * cap) {
                    int rhs = (cap & 1) ^ (__builtin_popcount(carry) & 1);
                    if (!add_eq(eq_coeff, rhs)) return 0;
                }
                if (cnt > 0) {
                    tests.push_back({a, mask, carry, cnt, std::max(0, cnt - cap), std::min(cnt, cap), false});
                }
            }
        }
    }

    std::vector<int> free_vars, pivs;
    for (int j = 1; j < 20; ++j) {
        if (!has_piv[j]) free_vars.push_back(j);
        else pivs.push_back(j);
    }
    int nf = (int)free_vars.size();
    uint32_t lim = 1u << nf;
    for (uint32_t i = 0; i < lim; ++i) {
        uint32_t z = 0;
        for (int k = 0; k < nf; ++k) if ((i >> k) & 1) z |= 1u << free_vars[k];
        for (int j : pivs) {
            int bit = (__builtin_popcount(sys_coeff[j] & z) ^ sys_rhs[j]) & 1;
            if (bit) z |= 1u << j;
        }
        bool ok = true;
        for (const auto& t : tests) {
            uint32_t sz = A.shift(z, t.a);
            int c1 = __builtin_popcount(((z ^ sz) ^ t.carry) & t.mask);
            if (c1 < t.lo_min || c1 > t.lo_max) { ok = false; break; }
            if (t.inv_even && (c1 & 1)) { ok = false; break; }
        }
        if (ok) return 1;
    }
    return 0;
}

struct Result24 {
    long long raw_bin, canon_reps, lifts4_c8, lifts4_c4c2, lifts8_c8, lifts8_c4c2, pos_ctrl_cap4;
};

Result24 run_A(const std::vector<int>& factors) {
    GroupA A;
    A.init(factors);

    std::unordered_set<uint32_t> rep_set;
    long long raw_bin = 0;
    for (uint32_t X = 1; X < (1u << 20); X += 2) {
        int w = __builtin_popcount(X);
        if (w < 6 || w > 10) continue;
        bool ok = true;
        for (size_t si = 0; si < A.shifts.size(); ++si) {
            int bc = __builtin_popcount(X ^ A.shift(X, A.shifts[si]));
            if (A.is_inv[si]) {
                if (bc != 10 && bc != 12) { ok = false; break; }
            } else {
                if (bc != 8 && bc != 10 && bc != 12) { ok = false; break; }
            }
        }
        if (!ok) continue;
        raw_bin++;
        rep_set.insert(A.canon(X));
    }
    std::vector<uint32_t> reps(rep_set.begin(), rep_set.end());
    std::sort(reps.begin(), reps.end());

    long long cnt4_c8 = 0, cnt4_c4c2 = 0, cnt8_c8 = 0, cnt8_c4c2 = 0, pos_cap4 = 0;

    #pragma omp parallel for schedule(dynamic, 1) reduction(+:cnt4_c8,cnt4_c4c2,cnt8_c8,cnt8_c4c2,pos_cap4)
    for (size_t ri = 0; ri < reps.size(); ++ri) {
        uint32_t X = reps[ri];
        int j = __builtin_ctz(~X);
        struct SInfo { int a; bool inv; int zc; uint32_t z, r; };
        std::vector<SInfo> checks;
        for (size_t si = 0; si < A.shifts.size(); ++si) {
            int a = A.shifts[si];
            uint32_t z = X ^ A.shift(X, a);
            checks.push_back({a, A.is_inv[si], __builtin_popcount(z), z, X & z});
        }
        std::sort(checks.begin(), checks.end(), [](const SInfo& u, const SInfo& v) {
            if (u.inv != v.inv) return u.inv > v.inv;
            return std::abs(u.zc - 10) > std::abs(v.zc - 10);
        });

        uint32_t step_hi = 1u << (j + 1);
        for (uint32_t lo = 0; lo < (1u << j); lo += 2) {
            for (uint32_t y = lo; y < (1u << 20); y += step_hi) {
                bool ok8 = true, ok42 = true;
                for (const auto& c : checks) {
                    uint32_t w = (y ^ A.shift(y, c.a)) ^ c.r;
                    int c3 = __builtin_popcount(c.z & w);
                    int c1 = c.zc - c3;
                    if (c3 > 6 || c1 > 6) { ok8 = ok42 = false; break; }
                    int c2 = __builtin_popcount(w) - c3;
                    int c0 = (20 - c.zc) - c2;
                    if (c2 > 6 || c0 > 6) { ok8 = ok42 = false; break; }
                    if (c.inv) {
                        if (c0 > 4 || (c0 & 1)) { ok8 = ok42 = false; break; }
                        if (c0 != 4 || c2 != 4 || c1 != 6 || c3 != 6) ok42 = false;
                    }
                }
                if (ok8) {
                    cnt4_c8++;
                    cnt8_c8 += count_lift8(A, X, y, 8, 3);
                    if (pos_cap4 == 0) pos_cap4 += count_lift8(A, X, y, 8, 4);
                }
                if (ok42) {
                    cnt4_c4c2++;
                    cnt8_c4c2 += count_lift8(A, X, y, 4, 3);
                }
            }
        }
    }
    return {raw_bin, (long long)reps.size(), cnt4_c8, cnt4_c4c2, cnt8_c8, cnt8_c4c2, pos_cap4};
}

int main() {
    auto r1 = run_A({20});
    std::cout << "EXCLUDE24 A=Z20 raw_bin=" << r1.raw_bin << " canon=" << r1.canon_reps
              << " lifts4_C8=" << r1.lifts4_c8 << " lifts4_C4xC2=" << r1.lifts4_c4c2
              << " lifts8_C8=" << r1.lifts8_c8 << " lifts8_C4xC2=" << r1.lifts8_c4c2
              << " pos_ctrl_cap4=" << (r1.pos_ctrl_cap4 > 0 ? 1 : 0) << "\n";
    auto r2 = run_A({2, 10});
    std::cout << "EXCLUDE24 A=Z2xZ10 raw_bin=" << r2.raw_bin << " canon=" << r2.canon_reps
              << " lifts4_C8=" << r2.lifts4_c8 << " lifts4_C4xC2=" << r2.lifts4_c4c2
              << " lifts8_C8=" << r2.lifts8_c8 << " lifts8_C4xC2=" << r2.lifts8_c4c2
              << " pos_ctrl_cap4=" << (r2.pos_ctrl_cap4 > 0 ? 1 : 0) << "\n";

    bool pass = (r1.canon_reps == 436 && r1.lifts4_c8 == 1256 && r1.lifts4_c4c2 == 468 &&
                 r1.lifts8_c8 == 0 && r1.lifts8_c4c2 == 0 && r1.pos_ctrl_cap4 > 0 &&
                 r2.canon_reps == 37 && r2.lifts4_c8 == 74 && r2.lifts4_c4c2 == 4 &&
                 r2.lifts8_c8 == 0 && r2.lifts8_c4c2 == 0 && r2.pos_ctrl_cap4 > 0);
    return pass ? 0 : 1;
}
