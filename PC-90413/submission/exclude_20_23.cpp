// Complete threshold-canonicalized bitset pair-DFS with MRV and incremental pruning.
// Proves no d1u map exists from Z_20 or Z_2 x Z_10 into Z_23, and validates against
// positive/negative controls (Z_12->Z_13, Z_2xZ_6->Z_13..Z_19, Z_14->Z_15..Z_20, and
// full-trace threshold acceptance of the known Z_20->Z_31 witness).

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <string>
#include <vector>

struct Bits {
    static constexpr int W = 16; // up to 1024 pairs (handles n <= 32)
    uint64_t w[W] = {0};
    inline void set(int i) { w[i >> 6] |= 1ULL << (i & 63); }
    inline bool test(int i) const { return (w[i >> 6] >> (i & 63)) & 1ULL; }
    inline void and_with(const Bits& o) { for (int k = 0; k < W; ++k) w[k] &= o.w[k]; }
    inline void and_not(const Bits& o) { for (int k = 0; k < W; ++k) w[k] &= ~o.w[k]; }
    inline int popcount() const {
        int s = 0; for (int k = 0; k < W; ++k) s += __builtin_popcountll(w[k]); return s;
    }
    inline int next_bit(int& word_idx, uint64_t& cur) const {
        while (cur == 0) {
            word_idx++;
            if (word_idx >= W) return -1;
            cur = w[word_idx];
        }
        int b = __builtin_ctzll(cur);
        cur &= cur - 1;
        return (word_idx << 6) | b;
    }
};

struct GroupA {
    int d, m;
    std::vector<int> factors;
    std::vector<std::vector<int>> add;
    std::vector<int> neg;
    int a0;
    std::vector<int> elem_coset, elem_bit;
    std::vector<std::array<int, 2>> coset_rep;

    int S;
    std::vector<int> sh;
    std::vector<bool> sh_is_inv;
    struct PairShift { int s_same, d_same, s_flip, d_flip; };
    std::vector<std::vector<PairShift>> ps;

    int col1 = 1;
    std::vector<std::vector<int>> edge_sym;

    void init(const std::vector<int>& f, int alt_col1_elem = -1) {
        factors = f;
        d = 1; for (int x : f) d *= x;
        m = d / 2;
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
        add.assign(d, std::vector<int>(d));
        neg.assign(d, 0);
        std::vector<int> v(r);
        for (int i = 0; i < d; ++i) {
            for (int k = 0; k < r; ++k) v[k] = (f[k] - elems[i][k]) % f[k];
            neg[i] = idx(v);
            for (int j = 0; j < d; ++j) {
                for (int k = 0; k < r; ++k) v[k] = (elems[i][k] + elems[j][k]) % f[k];
                add[i][j] = idx(v);
            }
        }
        a0 = -1;
        for (int a = 1; a < d; ++a) if (neg[a] == a) { a0 = a; break; }
        if (f.size() == 2 && f[0] == 2) a0 = idx({1, 0});

        elem_coset.assign(d, -1);
        elem_bit.assign(d, 0);
        coset_rep.clear();
        for (int x = 0; x < d; ++x) {
            if (elem_coset[x] != -1) continue;
            int id = (int)coset_rep.size();
            int y = add[x][a0];
            elem_coset[x] = id; elem_bit[x] = 0;
            elem_coset[y] = id; elem_bit[y] = 1;
            coset_rep.push_back({x, y});
        }

        std::vector<int> sh_id(d, -1), sh_dir(d, 0);
        sh.clear(); sh_is_inv.clear();
        for (int a = 1; a < d; ++a) {
            if (a == a0 || sh_id[a] != -1) continue;
            int sid = (int)sh.size();
            sh.push_back(a);
            sh_is_inv.push_back(neg[a] == a);
            sh_id[a] = sid; sh_dir[a] = 0;
            if (neg[a] != a) { sh_id[neg[a]] = sid; sh_dir[neg[a]] = 1; }
        }
        S = (int)sh.size();

        ps.assign(m, std::vector<PairShift>(m));
        for (int i = 0; i < m; ++i) {
            for (int j = 0; j < m; ++j) {
                if (i == j) continue;
                int diff_same = add[coset_rep[j][0]][neg[coset_rep[i][0]]];
                int diff_flip = add[diff_same][a0];
                ps[i][j] = {sh_id[diff_same], sh_dir[diff_same], sh_id[diff_flip], sh_dir[diff_flip]};
            }
        }

        std::vector<std::vector<int>> autos;
        if (f.size() == 1) {
            for (int u = 1; u < d; ++u) {
                if (std::gcd(u, d) == 1) {
                    std::vector<int> p(d);
                    for (int x = 0; x < d; ++x) p[x] = (u * x) % d;
                    if (p[a0] == a0) autos.push_back(p);
                }
            }
            col1 = elem_coset[alt_col1_elem >= 0 ? alt_col1_elem : 1];
        } else {
            int e1 = idx({1, 0}), e2 = idx({0, 1});
            for (int im2 = 1; im2 < d; ++im2) {
                std::vector<int> p(d);
                std::vector<bool> seen(d, false);
                int cnt = 0;
                for (int x1 = 0; x1 < 2; ++x1) {
                    for (int x2 = 0; x2 < f[1]; ++x2) {
                        int val = x1 ? e1 : 0;
                        for (int t = 0; t < x2; ++t) val = add[val][im2];
                        int id = idx({x1, x2});
                        p[id] = val;
                        if (!seen[val]) { seen[val] = true; cnt++; }
                    }
                }
                if (cnt == d) autos.push_back(p);
            }
            col1 = elem_coset[alt_col1_elem >= 0 ? alt_col1_elem : e2];
        }

        edge_sym.assign(m, std::vector<int>(m, 0));
        int r1 = coset_rep[col1][0];
        for (const auto& aut : autos) {
            for (int b = 0; b < d; ++b) {
                int x0 = b;
                int x1 = add[aut[r1]][b];
                int i = elem_coset[x0], bi = elem_bit[x0];
                int j = elem_coset[x1], bj = elem_bit[x1];
                int mask = (bi << 1) | bj;
                edge_sym[i][j] |= (1 << mask);
            }
        }
    }
};

struct FastPairSolver {
    GroupA A;
    int n, L;
    std::vector<std::pair<int, int>> pairs;
    std::vector<int> p_t, p_ut, inv_mod, pair_idx;
    int p01 = -1;
    std::vector<Bits> compat_t, compat_inv_same, compat_inv_flip;
    std::vector<std::vector<Bits>> block_same[2], block_flip[2];

    int norm_pair(int p, int q, int bi, int bj) const {
        auto [u, v] = pairs[p];
        auto [r, s] = pairs[q];
        if (bi) std::swap(u, v);
        if (bj) std::swap(r, s);
        int t = (v - u + n) % n;
        int inv = inv_mod[t];
        if (!inv) return L;
        int nr = (int)((1LL * (r - u + n) * inv) % n);
        int ns = (int)((1LL * (s - u + n) * inv) % n);
        return pair_idx[nr * n + ns];
    }

    FastPairSolver(const std::vector<int>& A_fac, int n_, int alt_col1 = -1) : n(n_) {
        A.init(A_fac, alt_col1);
        inv_mod.assign(n, 0);
        for (int a = 1; a < n; ++a)
            for (int b = 1; b < n; ++b)
                if ((a * b) % n == 1) inv_mod[a] = b;

        pair_idx.assign(n * n, -1);
        for (int u = 0; u < n; ++u) {
            for (int v = 0; v < n; ++v) {
                int t = (v - u + n) % n;
                if ((2 * t) % n == 0) continue;
                pair_idx[u * n + v] = (int)pairs.size();
                pairs.push_back({u, v});
                p_t.push_back(t);
                p_ut.push_back(std::min(t, n - t));
            }
        }
        L = (int)pairs.size();
        if (L > 1024) { std::cerr << "L=" << L << " > 1024\n"; exit(2); }
        p01 = pair_idx[0 * n + 1];

        compat_t.assign(L, Bits{});
        compat_inv_same.assign(L, Bits{});
        compat_inv_flip.assign(L, Bits{});
        for (int d = 0; d < 2; ++d) {
            block_same[d].assign(L, std::vector<Bits>(n));
            block_flip[d].assign(L, std::vector<Bits>(n));
        }
        for (int p = 0; p < L; ++p) {
            auto [u, v] = pairs[p];
            for (int q = 0; q < L; ++q) {
                if (p_ut[p] == p_ut[q]) continue;
                compat_t[p].set(q);
                auto [r, s] = pairs[q];
                int d0_a = (r - u + n) % n, d0_b = (s - v + n) % n;
                int d1_a = (u - r + n) % n, d1_b = (v - s + n) % n;
                int f0_a = (s - u + n) % n, f0_b = (r - v + n) % n;
                int f1_a = (u - s + n) % n, f1_b = (v - r + n) % n;
                block_same[0][p][d0_a].set(q); block_same[0][p][d0_b].set(q);
                block_same[1][p][d1_a].set(q); block_same[1][p][d1_b].set(q);
                block_flip[0][p][f0_a].set(q); block_flip[0][p][f0_b].set(q);
                block_flip[1][p][f1_a].set(q); block_flip[1][p][f1_b].set(q);
                if ((2 * d0_a) % n != 0 && (2 * d0_b) % n != 0 && d0_a != d0_b && d0_a != d1_b)
                    compat_inv_same[p].set(q);
                if ((2 * f0_a) % n != 0 && (2 * f0_b) % n != 0 && f0_a != f0_b && f0_a != f1_b)
                    compat_inv_flip[p].set(q);
            }
        }
    }

    struct State {
        int placed_cnt = 0;
        int val[12];
        Bits dom[12];
        uint32_t used[24];
    };

    bool verify_state(const State& st) const {
        std::vector<int> f(A.d);
        for (int i = 0; i < A.m; ++i) {
            auto [u, v] = pairs[st.val[i]];
            f[A.coset_rep[i][0]] = u;
            f[A.coset_rep[i][1]] = v;
        }
        std::vector<int> seen(n);
        for (int a = 1; a < A.d; ++a) {
            std::fill(seen.begin(), seen.end(), 0);
            for (int x = 0; x < A.d; ++x) {
                int v = (f[A.add[x][a]] - f[x] + n) % n;
                if (seen[v]++) return false;
            }
        }
        return true;
    }

    bool assign_inc(State& st, int col, int q, const std::vector<Bits>* adj_by_mask) const {
        st.val[col] = q;
        st.placed_cnt++;
        auto [r, s] = pairs[q];
        uint32_t delta[24] = {0};

        for (int i = 0; i < A.m; ++i) {
            if (i == col || st.val[i] == -1) continue;
            int p = st.val[i];
            auto [u, v] = pairs[p];
            const auto& info = A.ps[i][col];

            int a1 = (info.d_same == 0) ? (r - u + n) % n : (u - r + n) % n;
            int a2 = (info.d_same == 0) ? (s - v + n) % n : (v - s + n) % n;
            if (a1 == a2) return false;
            uint32_t m1 = (1u << a1) | (1u << a2);
            if (A.sh_is_inv[info.s_same]) {
                int na1 = (n - a1) % n, na2 = (n - a2) % n;
                if (na1 == a1 || na2 == a2 || na1 == a2) return false;
                m1 |= (1u << na1) | (1u << na2);
            }
            if (st.used[info.s_same] & m1) return false;
            st.used[info.s_same] |= m1;
            delta[info.s_same] |= m1;

            int b1 = (info.d_flip == 0) ? (s - u + n) % n : (u - s + n) % n;
            int b2 = (info.d_flip == 0) ? (r - v + n) % n : (v - r + n) % n;
            if (b1 == b2) return false;
            uint32_t m2 = (1u << b1) | (1u << b2);
            if (A.sh_is_inv[info.s_flip]) {
                int nb1 = (n - b1) % n, nb2 = (n - b2) % n;
                if (nb1 == b1 || nb2 == b2 || nb1 == b2) return false;
                m2 |= (1u << nb1) | (1u << nb2);
            }
            if (st.used[info.s_flip] & m2) return false;
            st.used[info.s_flip] |= m2;
            delta[info.s_flip] |= m2;
        }

        for (int j = 0; j < A.m; ++j) {
            if (st.val[j] != -1) continue;
            st.dom[j].and_with(compat_t[q]);
            if (adj_by_mask) {
                int mk1 = A.edge_sym[col][j];
                if (mk1) st.dom[j].and_with(adj_by_mask[mk1][q]);
            }
            const auto& iq = A.ps[col][j];
            if (A.sh_is_inv[iq.s_same]) st.dom[j].and_with(compat_inv_same[q]);
            if (A.sh_is_inv[iq.s_flip]) st.dom[j].and_with(compat_inv_flip[q]);

            {
                uint32_t u1 = st.used[iq.s_same];
                while (u1) { int b = __builtin_ctz(u1); u1 &= u1 - 1; st.dom[j].and_not(block_same[iq.d_same][q][b]); }
                uint32_t u2 = st.used[iq.s_flip];
                while (u2) { int b = __builtin_ctz(u2); u2 &= u2 - 1; st.dom[j].and_not(block_flip[iq.d_flip][q][b]); }
            }
            for (int i = 0; i < A.m; ++i) {
                if (i == col || st.val[i] == -1) continue;
                const auto& info = A.ps[i][j];
                uint32_t d1 = delta[info.s_same];
                if (d1) {
                    int p = st.val[i];
                    while (d1) { int b = __builtin_ctz(d1); d1 &= d1 - 1; st.dom[j].and_not(block_same[info.d_same][p][b]); }
                }
                uint32_t d2 = delta[info.s_flip];
                if (d2) {
                    int p = st.val[i];
                    while (d2) { int b = __builtin_ctz(d2); d2 &= d2 - 1; st.dom[j].and_not(block_flip[info.d_flip][p][b]); }
                }
            }
            if (st.dom[j].popcount() == 0) return false;
        }
        return true;
    }

    void dfs_worker(const State& st, const std::vector<Bits>* adj_by_mask, long long& nodes, std::atomic<bool>& found) const {
        if (found.load(std::memory_order_relaxed)) return;
        nodes++;
        if (st.placed_cnt == A.m) {
            if (verify_state(st)) found.store(true);
            return;
        }
        int best_col = -1, best_sz = 1e9;
        for (int j = 0; j < A.m; ++j) {
            if (st.val[j] != -1) continue;
            int sz = st.dom[j].popcount();
            if (sz < best_sz) { best_sz = sz; best_col = j; }
        }
        int wi = 0; uint64_t cur = st.dom[best_col].w[0];
        int cand;
        while ((cand = st.dom[best_col].next_bit(wi, cur)) != -1) {
            State nxt = st;
            if (assign_inc(nxt, best_col, cand, adj_by_mask)) {
                dfs_worker(nxt, adj_by_mask, nodes, found);
                if (found.load(std::memory_order_relaxed)) return;
            }
        }
    }

    struct SolveRes { bool found; int thresh; long long nodes; double secs; };

    SolveRes solve_parallel(const std::string& label) {
        auto t0 = std::chrono::steady_clock::now();
        std::vector<std::pair<int, int>> types;
        std::vector<std::vector<int>> pair_type(A.m, std::vector<int>(A.m, 0));
        for (int i = 0; i < A.m; ++i) {
            for (int j = 0; j < A.m; ++j) {
                if (i == j) continue;
                int m1 = A.edge_sym[i][j], m2 = A.edge_sym[j][i];
                if (!m1 && !m2) continue;
                auto pr = std::make_pair(m1, m2);
                auto it = std::find(types.begin(), types.end(), pr);
                int tid = (it == types.end()) ? (types.push_back(pr), (int)types.size()) : (int)(it - types.begin()) + 1;
                pair_type[i][j] = tid;
            }
        }
        int NT = (int)types.size();
        auto saved_edge_sym = A.edge_sym;
        A.edge_sym = pair_type;

        std::vector<std::vector<std::vector<int>>> key_val(NT + 1, std::vector<std::vector<int>>(L, std::vector<int>(L, L)));
        for (int tid = 1; tid <= NT; ++tid) {
            int m1 = types[tid - 1].first, m2 = types[tid - 1].second;
            for (int p = 0; p < L; ++p)
                for (int q = 0; q < L; ++q) {
                    int mn = L;
                    for (int b = 0; b < 4; ++b) {
                        if ((m1 >> b) & 1) mn = std::min(mn, norm_pair(p, q, b >> 1, b & 1));
                        if ((m2 >> b) & 1) mn = std::min(mn, norm_pair(q, p, b >> 1, b & 1));
                    }
                    key_val[tid][p][q] = mn;
                }
        }

        int t01 = pair_type[0][A.col1];
        std::vector<int> thresholds;
        for (int z = 0; z < L; ++z)
            if (compat_t[p01].test(z) && key_val[t01][p01][z] == z) thresholds.push_back(z);

        std::atomic<bool> found(false);
        long long total_nodes = 0;

        #pragma omp parallel for schedule(dynamic, 1) reduction(+:total_nodes)
        for (size_t ti = 0; ti < thresholds.size(); ++ti) {
            if (found.load(std::memory_order_relaxed)) continue;
            int z = thresholds[ti];
            std::vector<std::vector<Bits>> adj(NT + 1, std::vector<Bits>(L));
            for (int tid = 1; tid <= NT; ++tid)
                for (int p = 0; p < L; ++p)
                    for (int q = 0; q < L; ++q)
                        if (key_val[tid][p][q] >= z) adj[tid][p].set(q);

            State st;
            for (int i = 0; i < A.m; ++i) {
                st.val[i] = -1;
                for (int q = 0; q < L; ++q) st.dom[i].set(q);
            }
            std::memset(st.used, 0, sizeof(st.used));
            if (assign_inc(st, 0, p01, adj.data()) && assign_inc(st, A.col1, z, adj.data())) {
                long long ln = 0;
                dfs_worker(st, adj.data(), ln, found);
                total_nodes += ln;
            }
        }
        A.edge_sym = saved_edge_sym;
        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::cout << label << " thresh=" << thresholds.size() << " found=" << found.load()
                  << " nodes=" << total_nodes << " time=" << dt << "s\n";
        return {found.load(), (int)thresholds.size(), total_nodes, dt};
    }

    bool verify_witness_trace_20_31() {
        int f_raw[20];
        int p15 = 1;
        for (int i = 0; i < 20; i += 2) {
            f_raw[i] = p15 % 31;
            f_raw[i + 1] = (11 * p15) % 31;
            p15 = (p15 * 15) % 31;
        }
        int best_z = 999999;
        std::vector<int> best_f(20);
        for (int u = 1; u < 20; ++u) {
            if (std::gcd(u, 20) != 1) continue;
            for (int b = 0; b < 20; ++b) {
                int f0 = f_raw[b], f10 = f_raw[(10 + b) % 20];
                int t = (f10 - f0 + 31) % 31;
                int inv = inv_mod[t];
                int nr = (int)((1LL * (f_raw[(u + b) % 20] - f0 + 31) * inv) % 31);
                int ns = (int)((1LL * (f_raw[(11 * u + b) % 20] - f0 + 31) * inv) % 31);
                int z = pair_idx[nr * 31 + ns];
                if (z < best_z) {
                    best_z = z;
                    for (int x = 0; x < 20; ++x)
                        best_f[x] = (int)((1LL * (f_raw[(u * x + b) % 20] - f0 + 31) * inv) % 31);
                }
            }
        }
        std::vector<std::pair<int, int>> types;
        std::vector<std::vector<int>> pair_type(A.m, std::vector<int>(A.m, 0));
        for (int i = 0; i < A.m; ++i)
            for (int j = 0; j < A.m; ++j) if (i != j && (A.edge_sym[i][j] || A.edge_sym[j][i])) {
                auto pr = std::make_pair(A.edge_sym[i][j], A.edge_sym[j][i]);
                auto it = std::find(types.begin(), types.end(), pr);
                int tid = (it == types.end()) ? (types.push_back(pr), (int)types.size()) : (int)(it - types.begin()) + 1;
                pair_type[i][j] = tid;
            }
        auto saved = A.edge_sym;
        A.edge_sym = pair_type;
        int NT = (int)types.size();
        std::vector<std::vector<Bits>> adj(NT + 1, std::vector<Bits>(L));
        for (int tid = 1; tid <= NT; ++tid) {
            int m1 = types[tid - 1].first, m2 = types[tid - 1].second;
            for (int p = 0; p < L; ++p)
                for (int q = 0; q < L; ++q) {
                    int mn = L;
                    for (int b = 0; b < 4; ++b) {
                        if ((m1 >> b) & 1) mn = std::min(mn, norm_pair(p, q, b >> 1, b & 1));
                        if ((m2 >> b) & 1) mn = std::min(mn, norm_pair(q, p, b >> 1, b & 1));
                    }
                    if (mn >= best_z) adj[tid][p].set(q);
                }
        }
        State st;
        for (int i = 0; i < A.m; ++i) { st.val[i] = -1; for (int q = 0; q < L; ++q) st.dom[i].set(q); }
        std::memset(st.used, 0, sizeof(st.used));
        bool ok = true;
        for (int col = 0; col < A.m; ++col) {
            int u = best_f[A.coset_rep[col][0]], v = best_f[A.coset_rep[col][1]];
            int q = pair_idx[u * 31 + v];
            if (!st.dom[col].test(q) || !assign_inc(st, col, q, adj.data())) { ok = false; break; }
        }
        A.edge_sym = saved;
        ok = ok && verify_state(st);
        std::cout << "CTRL Z20->Z31_trace best_z=" << best_z << " accepted=" << (ok ? 1 : 0) << "\n";
        return ok;
    }
};

int main(int argc, char** argv) {
    bool skip_heavy = (argc >= 2 && std::string(argv[1]) == "--controls-only");
    bool ok = true;
    ok &= FastPairSolver({12}, 13).solve_parallel("CTRL Z12->Z13").found;
    ok &= !FastPairSolver({2, 6}, 13).solve_parallel("CTRL Z2xZ6->Z13").found;
    ok &= !FastPairSolver({2, 6}, 14).solve_parallel("CTRL Z2xZ6->Z14").found;
    ok &= !FastPairSolver({2, 6}, 15).solve_parallel("CTRL Z2xZ6->Z15").found;
    ok &= !FastPairSolver({2, 6}, 16).solve_parallel("CTRL Z2xZ6->Z16").found;
    ok &= !FastPairSolver({2, 6}, 17).solve_parallel("CTRL Z2xZ6->Z17").found;
    ok &= !FastPairSolver({2, 6}, 18).solve_parallel("CTRL Z2xZ6->Z18").found;
    ok &= FastPairSolver({2, 6}, 19).solve_parallel("CTRL Z2xZ6->Z19").found;

    auto r14_15 = FastPairSolver({14}, 15).solve_parallel("CTRL Z14->Z15");
    auto r14_17 = FastPairSolver({14}, 17).solve_parallel("CTRL Z14->Z17");
    auto r14_19 = FastPairSolver({14}, 19).solve_parallel("CTRL Z14->Z19");
    auto r14_20 = FastPairSolver({14}, 20).solve_parallel("CTRL Z14->Z20");
    ok &= (!r14_15.found && r14_15.thresh == 76);
    ok &= (!r14_17.found && r14_17.thresh == 63);
    ok &= (!r14_19.found && r14_19.thresh == 80);
    ok &= r14_20.found;
    ok &= FastPairSolver({20}, 31).verify_witness_trace_20_31();

    if (!skip_heavy) {
        auto r_2x10 = FastPairSolver({2, 10}, 23).solve_parallel("EXCLUDE23 A=Z2xZ10");
        auto r_20 = FastPairSolver({20}, 23).solve_parallel("EXCLUDE23 A=Z20");
        ok &= (!r_2x10.found && r_2x10.thresh == 60 && r_2x10.nodes == 64603754LL);
        ok &= (!r_20.found && r_20.thresh == 60 && r_20.nodes == 94415570LL);
    }
    return ok ? 0 : 1;
}
