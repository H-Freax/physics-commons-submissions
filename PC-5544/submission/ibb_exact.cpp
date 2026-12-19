// Exact Symmetry-Verified int16_t Improved Branch-and-Bound (IBB) Solver
// Computes exact L(M) = max_{a in {-1,+1}^n, b in {-1,+1}^m} |a^T M b| for integer matrix M.
//
// Rigor guarantees:
//   1. Checks max_j sum_i |M_{ij}| <= 32766 so int16_t partial sums never overflow.
//   2. Independently verifies every generator in the optional symmetry certificate
//      (bijections pR, pC; signs sR, sC in {-1,+1}; sR[i]*sC[j]*M[pR[i],pC[j]] == M[i,j];
//      invariance of the top symmetry row set) and computes exact orbits by BFS over 2^ks.
//   3. Computes exact bottom tail bounds L(M_{k+1:n}) and exact mid-block bounds by BB.
//   4. Independently verifies the attained optimal sign vector a* against M at exit.
//
// Portable: uses AVX-512 BW intrinsics when compiled with -march=native on AVX-512 CPUs,
// and an identical exact int16_t scalar/auto-vectorized loop on all other CPUs.

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>
#include <omp.h>

#ifdef __AVX512BW__
#include <immintrin.h>
#endif

using Clock = std::chrono::steady_clock;
static double elapsed_s(Clock::time_point t0) {
    return std::chrono::duration<double>(Clock::now() - t0).count();
}

struct Matrix {
    int n, m;
    std::vector<int64_t> data;
    inline int64_t& at(int i, int j) { return data[(size_t)i * m + j]; }
    inline int64_t at(int i, int j) const { return data[(size_t)i * m + j]; }
};

static inline void step_i16(int16_t* __restrict v,
                            int16_t* __restrict vp,
                            const int16_t* __restrict row,
                            int mp,
                            int64_t& np_out,
                            int64_t& nm_out) {
#ifdef __AVX512BW__
    const __m512i ones = _mm512_set1_epi16(1);
    __m512i acc_p = _mm512_setzero_si512();
    __m512i acc_m = _mm512_setzero_si512();
    for (int j = 0; j < mp; j += 32) {
        __m512i vv = _mm512_loadu_si512((const __m512i*)(v + j));
        __m512i rr = _mm512_loadu_si512((const __m512i*)(row + j));
        __m512i sp = _mm512_add_epi16(vv, rr);
        __m512i sm = _mm512_sub_epi16(vv, rr);
        _mm512_storeu_si512((__m512i*)(vp + j), sp);
        _mm512_storeu_si512((__m512i*)(v + j), sm);
        __m512i ap = _mm512_abs_epi16(sp);
        __m512i am = _mm512_abs_epi16(sm);
        acc_p = _mm512_add_epi32(acc_p, _mm512_madd_epi16(ap, ones));
        acc_m = _mm512_add_epi32(acc_m, _mm512_madd_epi16(am, ones));
    }
    np_out = _mm512_reduce_add_epi32(acc_p);
    nm_out = _mm512_reduce_add_epi32(acc_m);
#else
    int64_t np = 0, nm = 0;
    for (int j = 0; j < mp; ++j) {
        int16_t sp = (int16_t)(v[j] + row[j]);
        int16_t sm = (int16_t)(v[j] - row[j]);
        vp[j] = sp;
        v[j] = sm;
        np += (sp >= 0) ? (int64_t)sp : -(int64_t)sp;
        nm += (sm >= 0) ? (int64_t)sm : -(int64_t)sm;
    }
    np_out = np;
    nm_out = nm;
#endif
}

static int64_t seesaw_int(const Matrix& M, const std::vector<int>& rows, int n_starts, uint64_t seed,
                          std::vector<int8_t>* best_a_out = nullptr) {
    int k = (int)rows.size(), m = M.m;
    if (k == 0) return 0;
    int64_t gbest = 0;
    std::vector<int8_t> gba(k, 1);
    #pragma omp parallel if(n_starts >= 64)
    {
        int64_t lbest = 0;
        std::vector<int8_t> lba(k, 1), a(k), a_new(k), b(m);
        std::vector<int64_t> col(m);
        int tid = omp_get_thread_num();
        uint64_t st = seed + 0x9e3779b97f4a7c15ULL * (uint64_t)(tid + 1);
        auto rng = [&]() {
            st += 0x9e3779b97f4a7c15ULL;
            uint64_t z = st;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            return z ^ (z >> 31);
        };
        #pragma omp for schedule(static)
        for (int s = 0; s < n_starts; ++s) {
            for (int i = 0; i < k; ++i) a[i] = (rng() & 1) ? 1 : -1;
            int64_t val = 0;
            for (int it = 0; it < 40; ++it) {
                std::fill(col.begin(), col.end(), 0);
                for (int i = 0; i < k; ++i) {
                    const int64_t* row = M.data.data() + (size_t)rows[i] * m;
                    if (a[i] > 0) for (int j = 0; j < m; ++j) col[j] += row[j];
                    else          for (int j = 0; j < m; ++j) col[j] -= row[j];
                }
                val = 0;
                for (int j = 0; j < m; ++j) {
                    int64_t c = col[j];
                    b[j] = (c >= 0) ? 1 : -1;
                    val += (c >= 0) ? c : -c;
                }
                bool changed = false;
                for (int i = 0; i < k; ++i) {
                    const int64_t* row = M.data.data() + (size_t)rows[i] * m;
                    int64_t acc = 0;
                    for (int j = 0; j < m; ++j) acc += row[j] * b[j];
                    int8_t sg = (acc >= 0) ? 1 : -1;
                    if (sg != a[i]) changed = true;
                    a_new[i] = sg;
                }
                a.swap(a_new);
                if (!changed) break;
            }
            if (val > lbest) { lbest = val; lba = a; }
        }
        #pragma omp critical
        {
            if (lbest > gbest) { gbest = lbest; gba = lba; }
        }
    }
    if (best_a_out) *best_a_out = gba;
    return gbest;
}

struct RootState {
    int d;
    std::vector<int16_t> v;
    std::vector<int8_t> a;
};

static int64_t bb_exact_roots(const std::vector<int16_t>& mat16, int n, int m, int mp,
                              const std::vector<int64_t>& tail_ub, int64_t init_B,
                              const std::vector<RootState>& roots,
                              uint64_t* nodes_out = nullptr, std::vector<int8_t>* best_a_out = nullptr,
                              bool parallel = false, bool verbose = false) {
    auto run_dfs = [&](int d0, const int16_t* v0, const int8_t* a0, std::atomic<int64_t>& global_B,
                       std::vector<int8_t>& local_best_a, int64_t& local_best_val, uint64_t& nodes) {
        std::vector<int16_t> stack_v((size_t)(n + 2) * mp, 0);
        std::vector<int> stack_d(n + 2, 0);
        std::vector<int8_t> stack_a((size_t)(n + 2) * n, 0);
        int top = 0;
        std::memcpy(&stack_v[0], v0, (size_t)mp * sizeof(int16_t));
        stack_d[0] = d0;
        std::memcpy(&stack_a[0], a0, (size_t)d0);
        int64_t B = global_B.load(std::memory_order_relaxed);

        while (top >= 0) {
            int d = stack_d[top];
            int16_t* v = &stack_v[(size_t)top * mp];
            const int16_t* row = &mat16[(size_t)d * mp];
            int16_t* vp = &stack_v[(size_t)(top + 1) * mp];
            int64_t np, nm;
            step_i16(v, vp, row, mp, np, nm);
            nodes += 2;
            int nd = d + 1;
            if ((nodes & 4095ULL) == 0) {
                int64_t gb = global_B.load(std::memory_order_relaxed);
                if (gb > B) B = gb;
            }
            if (nd == n) {
                if (np > B) {
                    int64_t prev = global_B.load(std::memory_order_relaxed);
                    while (np > prev && !global_B.compare_exchange_weak(prev, np, std::memory_order_relaxed)) {}
                    B = std::max(B, np);
                    if (np > local_best_val) {
                        local_best_val = np;
                        local_best_a.assign(&stack_a[(size_t)top * n], &stack_a[(size_t)top * n] + d);
                        local_best_a.push_back(1);
                    }
                }
                if (nm > B) {
                    int64_t prev = global_B.load(std::memory_order_relaxed);
                    while (nm > prev && !global_B.compare_exchange_weak(prev, nm, std::memory_order_relaxed)) {}
                    B = std::max(B, nm);
                    if (nm > local_best_val) {
                        local_best_val = nm;
                        local_best_a.assign(&stack_a[(size_t)top * n], &stack_a[(size_t)top * n] + d);
                        local_best_a.push_back(-1);
                    }
                }
                --top;
                continue;
            }
            int64_t tub = tail_ub[nd];
            bool keep_p = (np + tub > B);
            bool keep_m = (nm + tub > B);
            if (keep_p && keep_m) {
                if (np >= nm) {
                    std::memcpy(&stack_a[(size_t)(top + 1) * n], &stack_a[(size_t)top * n], (size_t)d);
                    stack_a[(size_t)top * n + d] = -1;
                    stack_a[(size_t)(top + 1) * n + d] = 1;
                    stack_d[top] = nd; stack_d[top + 1] = nd;
                    ++top;
                } else {
                    for (int j = 0; j < mp; ++j) std::swap(v[j], vp[j]);
                    std::memcpy(&stack_a[(size_t)(top + 1) * n], &stack_a[(size_t)top * n], (size_t)d);
                    stack_a[(size_t)top * n + d] = 1;
                    stack_a[(size_t)(top + 1) * n + d] = -1;
                    stack_d[top] = nd; stack_d[top + 1] = nd;
                    ++top;
                }
            } else if (keep_m) {
                stack_a[(size_t)top * n + d] = -1;
                stack_d[top] = nd;
            } else if (keep_p) {
                std::memcpy(v, vp, (size_t)mp * sizeof(int16_t));
                stack_a[(size_t)top * n + d] = 1;
                stack_d[top] = nd;
            } else {
                --top;
            }
        }
    };

    std::atomic<int64_t> global_B(init_B);
    uint64_t total_nodes = 0;
    std::vector<int8_t> final_best_a;
    int64_t final_best_val = init_B;

    std::vector<RootState> cur, nxt;
    for (const auto& r : roots) {
        int64_t nrm = 0;
        for (int j = 0; j < m; ++j) nrm += std::abs((int64_t)r.v[j]);
        if (r.d == n) {
            if (nrm > global_B.load()) { global_B.store(nrm); final_best_val = nrm; final_best_a = r.a; }
        } else if (nrm + tail_ub[r.d] > global_B.load()) {
            cur.push_back(r);
        }
    }
    if (cur.empty()) {
        if (nodes_out) *nodes_out = 0;
        if (best_a_out && !final_best_a.empty()) *best_a_out = final_best_a;
        return global_B.load();
    }

    if (!parallel || n - cur[0].d <= 14) {
        for (const auto& r : cur)
            run_dfs(r.d, r.v.data(), r.a.data(), global_B, final_best_a, final_best_val, total_nodes);
    } else {
        int target_frontier = 4096;
        while (!cur.empty() && (int)cur.size() < target_frontier && cur[0].d < n - 1 && cur[0].d < roots[0].d + 14) {
            nxt.clear();
            int64_t B = global_B.load();
            for (const auto& nd : cur) {
                int d = nd.d, ndepth = d + 1;
                int64_t tub = tail_ub[ndepth];
                const int16_t* row = &mat16[(size_t)d * mp];
                std::vector<int16_t> vm = nd.v, vp(mp);
                int64_t np, nm;
                step_i16(vm.data(), vp.data(), row, mp, np, nm);
                total_nodes += 2;
                if (np + tub > B) {
                    RootState c; c.d = ndepth; c.v = std::move(vp); c.a = nd.a; c.a.push_back(1);
                    nxt.push_back(std::move(c));
                }
                if (nm + tub > B) {
                    RootState c; c.d = ndepth; c.v = std::move(vm); c.a = nd.a; c.a.push_back(-1);
                    nxt.push_back(std::move(c));
                }
            }
            cur.swap(nxt);
        }
        if (verbose) {
            printf("  Frontier size = %zu at depth %d\n", cur.size(), cur.empty() ? -1 : cur[0].d);
            fflush(stdout);
        }
        #pragma omp parallel
        {
            uint64_t lnodes = 0;
            std::vector<int8_t> lba;
            int64_t lbv = init_B;
            #pragma omp for schedule(dynamic, 1)
            for (size_t idx = 0; idx < cur.size(); ++idx) {
                run_dfs(cur[idx].d, cur[idx].v.data(), cur[idx].a.data(), global_B, lba, lbv, lnodes);
            }
            #pragma omp critical
            {
                total_nodes += lnodes;
                if (lbv > final_best_val) { final_best_val = lbv; final_best_a = lba; }
            }
        }
    }
    if (nodes_out) *nodes_out = total_nodes;
    if (best_a_out && !final_best_a.empty()) *best_a_out = final_best_a;
    return global_B.load();
}

static int64_t bb_exact_simple(const std::vector<int16_t>& mat16, int n, int m, int mp,
                               const std::vector<int64_t>& tail_ub, int64_t init_B,
                               uint64_t* nodes_out = nullptr, bool parallel = false) {
    RootState r;
    r.d = 1;
    r.v.assign(mat16.begin(), mat16.begin() + mp);
    r.a.assign(1, 1);
    return bb_exact_roots(mat16, n, m, mp, tail_ub, init_B, {r}, nodes_out, nullptr, parallel, false);
}

int main(int argc, char** argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <matrix.txt> [r_depth=43] [sym_cert.txt]\n", argv[0]);
        return 1;
    }
    auto t0 = Clock::now();
    std::ifstream fin(argv[1]);
    if (!fin) { fprintf(stderr, "Cannot open %s\n", argv[1]); return 1; }
    Matrix M;
    fin >> M.n >> M.m;
    M.data.resize((size_t)M.n * M.m);
    for (int i = 0; i < M.n; ++i)
        for (int j = 0; j < M.m; ++j)
            fin >> M.at(i, j);

    int64_t max_col_l1 = 0;
    for (int j = 0; j < M.m; ++j) {
        int64_t s = 0;
        for (int i = 0; i < M.n; ++i) s += std::abs(M.at(i, j));
        if (s > max_col_l1) max_col_l1 = s;
    }
    if (max_col_l1 > 32766) {
        fprintf(stderr, "ERROR: max_col_l1=%lld exceeds int16 safe limit 32766!\n", (long long)max_col_l1);
        return 2;
    }

    std::vector<int> sym_rows;
    std::vector<std::vector<int8_t>> canon_reps;

    if (argc >= 4) {
        std::ifstream fsym(argv[3]);
        if (!fsym) { fprintf(stderr, "Cannot open sym file %s\n", argv[3]); return 1; }
        int ks; fsym >> ks;
        sym_rows.resize(ks);
        for (int i = 0; i < ks; ++i) fsym >> sym_rows[i];
        std::vector<int> row_to_pos(M.n, -1);
        for (int i = 0; i < ks; ++i) row_to_pos[sym_rows[i]] = i;

        int n_gens; fsym >> n_gens;
        struct SmallGen { std::vector<int> perm; std::vector<int8_t> sgn; };
        std::vector<SmallGen> small_gens;
        {
            SmallGen g; g.perm.resize(ks); g.sgn.assign(ks, -1);
            for (int i = 0; i < ks; ++i) g.perm[i] = i;
            small_gens.push_back(g);
        }

        for (int g = 0; g < n_gens; ++g) {
            std::vector<int> pR(M.n), sR(M.n), pC(M.m), sC(M.m);
            for (int i = 0; i < M.n; ++i) fsym >> pR[i];
            for (int i = 0; i < M.n; ++i) fsym >> sR[i];
            for (int j = 0; j < M.m; ++j) fsym >> pC[j];
            for (int j = 0; j < M.m; ++j) fsym >> sC[j];
            std::vector<bool> seenR(M.n, false), seenC(M.m, false);
            for (int i = 0; i < M.n; ++i) {
                if (pR[i] < 0 || pR[i] >= M.n || seenR[pR[i]] || (sR[i] != 1 && sR[i] != -1)) {
                    fprintf(stderr, "INVALID row sym %d\n", g); return 4;
                }
                seenR[pR[i]] = true;
            }
            for (int j = 0; j < M.m; ++j) {
                if (pC[j] < 0 || pC[j] >= M.m || seenC[pC[j]] || (sC[j] != 1 && sC[j] != -1)) {
                    fprintf(stderr, "INVALID col sym %d\n", g); return 4;
                }
                seenC[pC[j]] = true;
            }
            for (int i = 0; i < M.n; ++i)
                for (int j = 0; j < M.m; ++j)
                    if ((int64_t)sR[i] * (int64_t)sC[j] * M.at(pR[i], pC[j]) != M.at(i, j)) {
                        fprintf(stderr, "MATRIX SYM MISMATCH gen %d at (%d,%d)\n", g, i, j); return 4;
                    }
            SmallGen sg; sg.perm.resize(ks); sg.sgn.resize(ks);
            for (int pos = 0; pos < ks; ++pos) {
                int r = sym_rows[pos];
                int pr = pR[r];
                if (row_to_pos[pr] < 0) {
                    fprintf(stderr, "GEN %d does not preserve sym_rows!\n", g); return 4;
                }
                sg.perm[pos] = row_to_pos[pr];
                sg.sgn[pos] = (int8_t)sR[r];
            }
            small_gens.push_back(sg);
        }

        int total_masks = 1 << ks;
        std::vector<bool> visited(total_masks, false);
        for (int mask = 0; mask < total_masks; ++mask) {
            if (visited[mask]) continue;
            std::vector<int8_t> rep(ks);
            for (int i = 0; i < ks; ++i) rep[i] = ((mask >> i) & 1) ? 1 : -1;
            canon_reps.push_back(rep);
            std::vector<int> q = {mask};
            visited[mask] = true;
            for (size_t qi = 0; qi < q.size(); ++qi) {
                int cur = q[qi];
                for (const auto& sg : small_gens) {
                    int nxt = 0;
                    for (int pos = 0; pos < ks; ++pos) {
                        int8_t aval = ((cur >> sg.perm[pos]) & 1) ? 1 : -1;
                        int8_t nval = aval * sg.sgn[pos];
                        if (nval > 0) nxt |= (1 << pos);
                    }
                    if (!visited[nxt]) { visited[nxt] = true; q.push_back(nxt); }
                }
            }
        }
        printf("[%.2fs] VERIFIED %d exact symmetry generators on %d rows -> %zu orbits / %d (%.1fx reduction)\n",
               elapsed_s(t0), n_gens, ks, canon_reps.size(), total_masks, (double)total_masks / canon_reps.size());
        fflush(stdout);
    } else {
        sym_rows = {0};
        canon_reps = {{1}};
    }

    int n_sym = (int)sym_rows.size();
    int r_target = (argc >= 3) ? std::atoi(argv[2]) : std::min(M.n - n_sym - 1, 43);
    int mp = ((M.m + 31) / 32) * 32;

    std::vector<int> all_rows(M.n);
    for (int i = 0; i < M.n; ++i) all_rows[i] = i;
    std::vector<int8_t> init_a;
    int64_t B0 = seesaw_int(M, all_rows, 4096, 1234567ULL, &init_a);
    printf("[%.2fs] Exact int16 IBB: n=%d, m=%d, max_col_l1=%lld (<=32766), threads=%d, r=%d, B0=%lld\n",
           elapsed_s(t0), M.n, M.m, (long long)max_col_l1, omp_get_max_threads(), r_target, (long long)B0);
    fflush(stdout);

    std::vector<bool> used(M.n, false);
    for (int r : sym_rows) used[r] = true;
    int n_free = M.n - n_sym;
    r_target = std::min(r_target, n_free - 1);

    std::vector<int> bot;
    std::vector<int64_t> bot_exact(M.n + 1, 0);

    int first_r = -1; int64_t best_norm = (1LL << 62);
    for (int i = 0; i < M.n; ++i) {
        if (used[i]) continue;
        int64_t s = 0; for (int j = 0; j < M.m; ++j) s += std::abs(M.at(i, j));
        if (s < best_norm) { best_norm = s; first_r = i; }
    }
    used[first_r] = true;
    bot.push_back(first_r);
    bot_exact[1] = best_norm;

    for (int k = 2; k <= r_target; ++k) {
        int best_cand = -1; int64_t best_est = (1LL << 62);
        std::vector<int> trial = bot; trial.push_back(0);
        for (int i = 0; i < M.n; ++i) {
            if (used[i]) continue;
            trial.back() = i;
            int64_t est = seesaw_int(M, trial, 20, (uint64_t)(k * 1000 + i));
            if (est < best_est) { best_est = est; best_cand = i; }
        }
        used[best_cand] = true;
        bot.push_back(best_cand);

        std::vector<int16_t> sub((size_t)k * mp, 0);
        for (int r = 0; r < k; ++r) {
            int orig = bot[k - 1 - r];
            for (int j = 0; j < M.m; ++j) sub[(size_t)r * mp + j] = (int16_t)M.at(orig, j);
        }
        std::vector<int64_t> tub(k + 1, 0);
        for (int d = 1; d <= k; ++d) tub[d] = bot_exact[k - d];
        int64_t init_sub = std::max(bot_exact[k - 1], seesaw_int(M, bot, 64, (uint64_t)k * 99991ULL));
        uint64_t nodes_k = 0;
        auto tk0 = Clock::now();
        int64_t exact_k = bb_exact_simple(sub, k, M.m, mp, tub, init_sub, &nodes_k, (k >= 26));
        bot_exact[k] = exact_k;
        double dtk = elapsed_s(tk0);
        if (dtk > 10.0 && k < r_target) { r_target = k; break; }
    }

    std::vector<int> mid_bot, rem;
    for (int i = 0; i < M.n; ++i) if (!used[i]) rem.push_back(i);
    while (!rem.empty()) {
        int best_idx = 0; int64_t best_est = (1LL << 62);
        std::vector<int> trial = mid_bot; trial.push_back(0);
        for (size_t idx = 0; idx < rem.size(); ++idx) {
            trial.back() = rem[idx];
            int64_t est = seesaw_int(M, trial, 16, (uint64_t)(mid_bot.size() * 997 + idx));
            if (est < best_est) { best_est = est; best_idx = (int)idx; }
        }
        mid_bot.push_back(rem[best_idx]);
        rem.erase(rem.begin() + best_idx);
    }

    std::vector<int> order;
    for (int r : sym_rows) order.push_back(r);
    for (int i = (int)mid_bot.size() - 1; i >= 0; --i) order.push_back(mid_bot[i]);
    for (int i = (int)bot.size() - 1; i >= 0; --i) order.push_back(bot[i]);

    std::vector<int16_t> full_mat((size_t)M.n * mp, 0);
    for (int i = 0; i < M.n; ++i) {
        int orig = order[i];
        for (int j = 0; j < M.m; ++j) full_mat[(size_t)i * mp + j] = (int16_t)M.at(orig, j);
    }

    std::vector<int64_t> tail_ub(M.n + 1, 0);
    for (int d = M.n - r_target; d <= M.n; ++d) tail_ub[d] = bot_exact[M.n - d];

    int mid_end = M.n - r_target;
    std::vector<int64_t> mid_exact(mid_end + 1, 0);
    for (int d = mid_end - 1; d >= n_sym; --d) {
        int len = mid_end - d;
        std::vector<int16_t> bmat((size_t)len * mp, 0);
        for (int r = 0; r < len; ++r)
            std::memcpy(&bmat[(size_t)r * mp], &full_mat[(size_t)(d + r) * mp], (size_t)mp * sizeof(int16_t));
        std::vector<int64_t> bt(len + 1, 0);
        for (int r = 1; r <= len; ++r) bt[r] = mid_exact[d + r];
        std::vector<int> rlist; for (int r = d; r < mid_end; ++r) rlist.push_back(order[r]);
        int64_t init_m = std::max(mid_exact[d + 1], seesaw_int(M, rlist, 64, (uint64_t)d * 7777ULL));
        mid_exact[d] = bb_exact_simple(bmat, len, M.m, mp, bt, init_m, nullptr, (len >= 16));
        tail_ub[d] = mid_exact[d] + bot_exact[r_target];
    }

    std::vector<RootState> roots;
    for (const auto& rep : canon_reps) {
        RootState rs;
        rs.d = n_sym;
        rs.v.assign(mp, 0);
        rs.a = rep;
        for (int i = 0; i < n_sym; ++i) {
            const int16_t* row = &full_mat[(size_t)i * mp];
            if (rep[i] > 0) for (int j = 0; j < M.m; ++j) rs.v[j] += row[j];
            else            for (int j = 0; j < M.m; ++j) rs.v[j] -= row[j];
        }
        roots.push_back(std::move(rs));
    }

    uint64_t total_nodes = 0;
    std::vector<int8_t> best_a_ordered;
    int64_t exact_L = bb_exact_roots(full_mat, M.n, M.m, mp, tail_ub, B0, roots, &total_nodes, &best_a_ordered, true, true);

    std::vector<int8_t> final_a(M.n, 1);
    if (!best_a_ordered.empty() && exact_L > B0) {
        for (int i = 0; i < M.n; ++i) final_a[order[i]] = best_a_ordered[i];
    } else {
        final_a = init_a;
    }
    int64_t check_L = 0;
    for (int j = 0; j < M.m; ++j) {
        int64_t cs = 0;
        for (int i = 0; i < M.n; ++i) cs += final_a[i] * M.at(i, j);
        check_L += std::abs(cs);
    }
    printf("[%.2fs] EXACT L(M) = %lld (witness_check = %lld, total_nodes = %llu)\n",
           elapsed_s(t0), (long long)exact_L, (long long)check_L, (unsigned long long)total_nodes);
    if (check_L != exact_L) { fprintf(stderr, "ERROR: witness mismatch!\n"); return 3; }
    return 0;
}
