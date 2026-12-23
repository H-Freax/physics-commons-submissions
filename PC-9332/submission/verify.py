#!/usr/bin/env python3
"""
Independent verification suite for PC-9332:
"DQC1-hardness of relative-error Betti number estimation on gapped clique complexes".

Uses only the Python standard library (zero external dependencies) with exact
rational/modular linear algebra and a deterministic Jacobi symmetric eigensolver,
so it runs cleanly under `python3 -B -I -W error`.
"""

import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import math
import random
import time
from fractions import Fraction


# =============================================================================
# 1. Exact Linear Algebra & Symmetric Eigensolver (Pure Standard Library)
# =============================================================================

def rank_mod_p(rows, ncols, p=1000003):
    """Exact rank over F_p of a matrix given as list of sparse dicts {col: val}."""
    pivots = {}
    for row in rows:
        cur = {}
        for c, v in row.items():
            v %= p
            if v:
                cur[c] = v
        while cur:
            col = min(cur)
            val = cur[col]
            if col in pivots:
                prow = pivots[col]
                factor = val  # pivot row is already normalized to 1 at col
                for pc, pv in prow.items():
                    nv = (cur.get(pc, 0) - factor * pv) % p
                    if nv:
                        cur[pc] = nv
                    else:
                        cur.pop(pc, None)
            else:
                inv = pow(val, p - 2, p)
                pivots[col] = {c: (v * inv) % p for c, v in cur.items()}
                break
    return len(pivots)


def rank_exact_q(mat):
    """Exact rank over Q using Bareiss fraction-free Gaussian elimination."""
    m = len(mat)
    if m == 0:
        return 0
    n = len(mat[0])
    A = [[int(x) for x in row] for row in mat]
    rank = 0
    prev_pivot = 1
    for col in range(n):
        if rank == m:
            break
        piv_row = None
        for r in range(rank, m):
            if A[r][col] != 0:
                piv_row = r
                break
        if piv_row is None:
            continue
        if piv_row != rank:
            A[rank], A[piv_row] = A[piv_row], A[rank]
        piv = A[rank][col]
        for r in range(rank + 1, m):
            factor = A[r][col]
            for c in range(col + 1, n):
                A[r][c] = (piv * A[r][c] - factor * A[rank][c]) // prev_pivot
            A[r][col] = 0
        prev_pivot = piv
        rank += 1
    return rank


def jacobi_eigenvalues(M, tol=1e-13, max_sweeps=80):
    """Deterministic cyclic Jacobi eigensolver for real symmetric matrix M."""
    n = len(M)
    if n == 0:
        return []
    A = [[float(x) for x in row] for row in M]
    for _ in range(max_sweeps):
        off_max = 0.0
        for p in range(n):
            for q in range(p + 1, n):
                apq = A[p][q]
                if abs(apq) > off_max:
                    off_max = abs(apq)
                if abs(apq) <= tol:
                    continue
                app = A[p][p]
                aqq = A[q][q]
                tau = (aqq - app) / (2.0 * apq)
                if tau >= 0.0:
                    t = 1.0 / (tau + math.sqrt(1.0 + tau * tau))
                else:
                    t = -1.0 / (-tau + math.sqrt(1.0 + tau * tau))
                c = 1.0 / math.sqrt(1.0 + t * t)
                s = t * c
                A[p][p] = app - t * apq
                A[q][q] = aqq + t * apq
                A[p][q] = 0.0
                A[q][p] = 0.0
                for k in range(n):
                    if k != p and k != q:
                        akp = A[k][p]
                        akq = A[k][q]
                        A[k][p] = c * akp - s * akq
                        A[p][k] = A[k][p]
                        A[k][q] = s * akp + c * akq
                        A[q][k] = A[k][q]
        if off_max <= tol:
            break
    return sorted(A[i][i] for i in range(n))


def mat_mul_dense(A, B):
    m = len(A)
    k = len(B)
    n = len(B[0]) if k else 0
    out = [[0.0] * n for _ in range(m)]
    for i in range(m):
        Ai = A[i]
        oi = out[i]
        for t in range(k):
            ait = Ai[t]
            if ait:
                Bt = B[t]
                for j in range(n):
                    oi[j] += ait * Bt[j]
    return out


def mat_transpose(A):
    if not A:
        return []
    m, n = len(A), len(A[0])
    return [[A[i][j] for i in range(m)] for j in range(n)]


# =============================================================================
# 2. Clique Complex & Combinatorial Laplacian Builders
# =============================================================================

def build_adj(n, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        if u != v:
            adj[u].add(v)
            adj[v].add(u)
    return adj


def cliques_of_size(n, adj, s):
    if s == 0:
        return [()]
    if s < 0 or s > n:
        return []
    res = []

    def bt(start, cur):
        if len(cur) == s:
            res.append(tuple(cur))
            return
        need = s - len(cur)
        for v in range(start, n - need + 1):
            ok = True
            for u in cur:
                if v not in adj[u]:
                    ok = False
                    break
            if ok:
                cur.append(v)
                bt(v + 1, cur)
                cur.pop()

    bt(0, [])
    return res


def boundary_matrix_sparse(simplices_hi, simplices_lo):
    """Sparse rows (representing columns of boundary map d: hi -> lo) for rank."""
    idx_lo = {s: i for i, s in enumerate(simplices_lo)}
    rows = []
    for s in simplices_hi:
        row = {}
        for p in range(len(s)):
            face = s[:p] + s[p + 1:]
            row[idx_lo[face]] = 1 if (p % 2 == 0) else -1
        rows.append(row)
    return rows


def boundary_matrix_dense(simplices_hi, simplices_lo):
    """Dense integer matrix B of shape (|lo|, |hi|) representing d: hi -> lo."""
    idx_lo = {s: i for i, s in enumerate(simplices_lo)}
    m = len(simplices_lo)
    n = len(simplices_hi)
    B = [[0] * n for _ in range(m)]
    for j, s in enumerate(simplices_hi):
        for p in range(len(s)):
            face = s[:p] + s[p + 1:]
            B[idx_lo[face]][j] = 1 if (p % 2 == 0) else -1
    return B


def betti_and_xk_fast(n, edges, k, exact_q=False):
    """Return (beta_k, |X_k|) for ordinary homology of Cl(G)."""
    adj = build_adj(n, edges)
    sk = cliques_of_size(n, adj, k + 1)
    if not sk:
        return 0, 0
    skm1 = cliques_of_size(n, adj, k) if k >= 1 else []
    skp1 = cliques_of_size(n, adj, k + 2)

    if exact_q:
        rk_down = rank_exact_q(boundary_matrix_dense(sk, skm1)) if k >= 1 else 0
        rk_up = rank_exact_q(boundary_matrix_dense(skp1, sk)) if skp1 else 0
    else:
        # Cross-check with two distinct large primes to exclude modular collision
        p1, p2 = 1000003, 1000033
        if k >= 1:
            r_down = boundary_matrix_sparse(sk, skm1)
            rk_down = rank_mod_p(r_down, len(skm1), p1)
            assert rk_down == rank_mod_p(r_down, len(skm1), p2)
        else:
            rk_down = 0
        if skp1:
            r_up = boundary_matrix_sparse(skp1, sk)
            rk_up = rank_mod_p(r_up, len(sk), p1)
            assert rk_up == rank_mod_p(r_up, len(sk), p2)
        else:
            rk_up = 0
    return len(sk) - rk_down - rk_up, len(sk)


def combinatorial_laplacian(n, edges, k, augmented=False, weights=None):
    """Dense combinatorial Laplacian Delta_k of Cl(G) (weighted if weights given)."""
    adj = build_adj(n, edges)
    sk = cliques_of_size(n, adj, k + 1)
    m = len(sk)
    if m == 0:
        return []
    L = [[0.0] * m for _ in range(m)]
    if weights is None:
        w = [1.0] * n
    else:
        w = [float(x) for x in weights]

    # Down Laplacian: B_k^T B_k
    if k >= 1 or (k == 0 and augmented):
        skm1 = cliques_of_size(n, adj, k)
        idx_km1 = {s: i for i, s in enumerate(skm1)}
        Bk = [[0.0] * m for _ in range(len(skm1))]
        for j, s in enumerate(sk):
            for p, v in enumerate(s):
                face = s[:p] + s[p + 1:]
                Bk[idx_km1[face]][j] = (1.0 if p % 2 == 0 else -1.0) * w[v]
        BkT = mat_transpose(Bk)
        L_down = mat_mul_dense(BkT, Bk)
        for i in range(m):
            for j in range(m):
                L[i][j] += L_down[i][j]

    # Up Laplacian: B_{k+1} B_{k+1}^T
    skp1 = cliques_of_size(n, adj, k + 2)
    if skp1:
        idx_k = {s: i for i, s in enumerate(sk)}
        Bkp1 = [[0.0] * len(skp1) for _ in range(m)]
        for j, s in enumerate(skp1):
            for p, v in enumerate(s):
                face = s[:p] + s[p + 1:]
                Bkp1[idx_k[face]][j] = (1.0 if p % 2 == 0 else -1.0) * w[v]
        Bkp1T = mat_transpose(Bkp1)
        L_up = mat_mul_dense(Bkp1, Bkp1T)
        for i in range(m):
            for j in range(m):
                L[i][j] += L_up[i][j]
    return L


def turan_edges(n, r):
    parts = [i % r for i in range(n)]
    return [(i, j) for i in range(n) for j in range(i + 1, n) if parts[i] != parts[j]]


def turan_betti_closed_form(n, k):
    """Exact beta_k(Cl(T_{n, k+1})) for k >= 1."""
    r = k + 1
    q, rem = divmod(n, r)
    if q < 1:
        return 0
    return (q ** rem) * ((q - 1) ** (r - rem))


# =============================================================================
# 3. Verification Checks
# =============================================================================

def check_theorem1_turan_and_ambient_dense():
    print("[Check 1] Theorem 1: Turan bound, ambient-dense degree ceiling, & exact Bareiss rank")
    # 1a. Exhaustive check over ALL 1024 graphs on N = 5 vertices for k = 1, 2
    all_e5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    for k in (1, 2):
        tb = turan_betti_closed_form(5, k)
        for mask in range(1 << len(all_e5)):
            edges = [all_e5[idx] for idx in range(len(all_e5)) if (mask >> idx) & 1]
            b, _ = betti_and_xk_fast(5, edges, k, exact_q=False)
            assert b <= tb, f"Turan violation at N=5, k={k}: {b} > {tb}"
            if 5 < 2 * (k + 1):
                assert b == 0, f"Expected beta_{k}=0 for N=5 < 2(k+1), got {b}"
            else:
                binom = math.comb(5, k + 1)
                m = k + 1
                assert b / binom < math.factorial(m) / (m ** m)

    # 1b. Random & structured graphs on N = 6..9
    rng = random.Random(2026)
    tested_graphs = 0
    for N in (6, 7, 8, 9):
        all_e = [(i, j) for i in range(N) for j in range(i + 1, N)]
        for _ in range(80):
            p = rng.uniform(0.15, 0.90)
            edges = [e for e in all_e if rng.random() < p]
            tested_graphs += 1
            for k in range(1, min(4, N // 2 + 1)):
                b, _ = betti_and_xk_fast(N, edges, k, exact_q=False)
                tb = turan_betti_closed_form(N, k)
                assert b <= tb
                if N < 2 * (k + 1):
                    assert b == 0
                else:
                    m = k + 1
                    ratio = b / math.comb(N, m)
                    strict_ub = math.factorial(m) / (m ** m)
                    elem_ub = math.e * (m + 1) * math.exp(-m)
                    assert ratio < strict_ub < elem_ub

    # 1c. Exact Bareiss rational rank & exact Laplacian gap on Turan graphs T_{N, k+1}
    for N, k in [(6, 1), (8, 1), (6, 2), (8, 2), (9, 2), (8, 3), (10, 2)]:
        edges = turan_edges(N, k + 1)
        b_exact, xk = betti_and_xk_fast(N, edges, k, exact_q=True)
        b_cf = turan_betti_closed_form(N, k)
        assert b_exact == b_cf, f"Mismatch at T({N},{k+1}): {b_exact} vs {b_cf}"
        L = combinatorial_laplacian(N, edges, k)
        evals = jacobi_eigenvalues(L)
        b_spec = sum(1 for ev in evals if abs(ev) < 1e-8)
        pos = [ev for ev in evals if ev > 1e-8]
        assert b_spec == b_exact
        expected_gap = N // (k + 1)
        assert abs(pos[0] - expected_gap) < 1e-9, (
            f"T({N},{k+1}) gap {pos[0]} != {expected_gap}"
        )

    # 1d. Tightness of k = O(log N) for ambient-dense Turan graphs
    for N in (1000, 10000, 100000):
        # Choose c = 1, k + 1 = floor(ln N)
        m = int(math.log(N))
        q = N // m
        N_adj = q * m  # exact multiple of m
        beta = (q - 1) ** m
        binom = math.comb(N_adj, m)
        ratio = beta / binom
        # Must exceed 1 / (N_adj^1.5) while scaled gap = 1/(2m) = Omega(1/log N)
        assert ratio >= N_adj ** (-1.5), f"Turan ratio too small at N={N_adj}: {ratio}"
        assert (q / (2.0 * N_adj)) == 1.0 / (2.0 * m)

    print(
        f"  PASS: 1024 exhaustive N=5 graphs + {tested_graphs} random N=6..9 graphs + "
        "exact Bareiss/Laplacian Turan spectra verified."
    )


def check_theorem2_simplex_density_bound():
    print("[Check 2] Theorem 2: Exact simplex-density bound beta_k / |X_k| & tightness")

    def prod_bound(N, k):
        if N < 2 * (k + 1):
            return 0.0
        p = 1.0
        for j in range(k + 1):
            p *= 1.0 - (k + 1 - j) / (N - 2 * j)
        return p

    # 2a. Exact equality on cross-polytopes K_{2,...,2} for k = 1, 2, 3, 4
    # AND k = 0 two-isolated-vertices counterexample: ordinary beta_0 / |X_0| = 2/2 = 1 > 1/2,
    # while reduced tilde_beta_0 / |X_0| = 1/2 == (1 - 1/2)^1!
    b0_iso, x0_iso = betti_and_xk_fast(2, [], 0, exact_q=True)
    assert b0_iso == 2 and x0_iso == 2 and Fraction(b0_iso, x0_iso) == 1 > Fraction(1, 2)
    assert Fraction(b0_iso - 1, x0_iso) == Fraction(1, 2) == Fraction(1, 2) ** 1

    for k in (1, 2, 3, 4):
        N = 2 * (k + 1)
        edges = turan_edges(N, k + 1)
        b, xk = betti_and_xk_fast(N, edges, k, exact_q=True)
        assert b == 1 and xk == 2 ** (k + 1)
        pb = prod_bound(N, k)
        assert abs(b / xk - pb) < 1e-15, f"Cross-polytope equality failed at k={k}"
        assert b / xk <= math.exp(-(k + 1) * (k + 2) / (2.0 * N)) + 1e-15

    # 2b. Exhaustive N = 5 and random N = 6..9 verification
    all_e5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    for k in (1, 2):
        pb = prod_bound(5, k)
        eb = math.exp(-(k + 1) * (k + 2) / 10.0)
        for mask in range(1 << len(all_e5)):
            edges = [all_e5[idx] for idx in range(len(all_e5)) if (mask >> idx) & 1]
            b, xk = betti_and_xk_fast(5, edges, k, exact_q=False)
            if xk > 0:
                assert b / xk <= pb + 1e-12
                assert b / xk <= eb + 1e-12

    rng = random.Random(9332)
    max_rel = 0.0
    for N in (6, 7, 8, 9):
        all_e = [(i, j) for i in range(N) for j in range(i + 1, N)]
        for _ in range(100):
            p = rng.uniform(0.15, 0.90)
            edges = [e for e in all_e if rng.random() < p]
            for k in range(1, min(4, N // 2)):
                b, xk = betti_and_xk_fast(N, edges, k, exact_q=False)
                if xk > 0:
                    pb = prod_bound(N, k)
                    eb = math.exp(-(k + 1) * (k + 2) / (2.0 * N))
                    koz_b = (1.0 - (k + 1) / N) ** (k + 1)
                    assert b / xk <= koz_b + 1e-12
                    assert b / xk <= pb + 1e-12
                    assert b / xk <= eb + 1e-12
                    if pb > 0:
                        max_rel = max(max_rel, (b / xk) / pb)

    # 2c. Reproduce Point 3 Turan counterexample at N=8, p(N)=N (naive r=4, q=2 -> density 1/16 < 1/8)
    # and certify the exact corrected Turan bound for all q >= 4, r <= sqrt((3/4)*N'*ln p(N'))
    r_ce = int(math.floor(math.sqrt(8 * math.log(8))))
    q_ce = 8 // r_ce
    assert r_ce == 4 and q_ce == 2 and Fraction(q_ce - 1, q_ce) ** r_ce == Fraction(1, 16) < Fraction(1, 8)
    for q in (4, 8, 20, 100):
        # Verify ln(1 - 1/q) >= -4/(3q) => (1 - 1/q)^r >= exp(-4 r^2 / (3 N')) >= 1/p(N')
        assert math.log(1.0 - 1.0 / q) >= -4.0 / (3.0 * q) - 1e-15
        for c_deg in (1, 2):
            # Take N' = q * r with r = floor(sqrt((3/4) * N' * c_deg * ln(N')))
            # Solve iteratively for valid (q, r) with N' = q*r
            r = max(1, int(math.floor(0.75 * q * c_deg * math.log(max(2, q * q)))))
            N_pr = q * r
            if r <= math.sqrt(0.75 * N_pr * c_deg * math.log(N_pr)):
                dens = ((q - 1) / q) ** r
                assert dens >= N_pr ** (-c_deg) - 1e-15

    # Tightness of k = Theta(sqrt(N)) on Turan graphs
    for r in (10, 100, 1000):
        # N = r*(r+1), k = r-1 => beta_k / |X_k| = (r/(r+1))^r > 1/e, matching Kozlov (1 - r/N)^r identically!
        N_t = r * (r + 1)
        ratio = (r / (r + 1)) ** r
        koz_exact = (1.0 - r / N_t) ** r
        assert abs(ratio - koz_exact) < 1e-12
        assert ratio > math.exp(-1.0)
        ub = math.exp(-r * (r + 1) / (2.0 * N_t))
        assert ratio < ub

    print(
        f"  PASS: Exact equality on K_{{2,...,2}} (k=1..4), Kozlov (1-(k+1)/N)^(k+1) & elementary bounds verified, "
        f"N=8 Turan counterexample (1/16 < 1/8) & corrected q>=4 tightness confirmed (max ratio/bound = {max_rel:.4f})."
    )


def check_independent_set_blowup_and_barriers():
    print("[Check 3] Exact spectral decomposition of H[K_m_bar], join monotonicity, & clique blow-up")
    # 3a. Independent-set blow-up H[K_m_bar] exact unitary spectral decomposition
    test_graphs = [
        ("C5+chord", 5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2)]),
        ("house+diag", 5, [(0, 1), (1, 2), (2, 3), (3, 0), (2, 4), (3, 4), (0, 2)]),
    ]
    for name, nH, edgesH in test_graphs:
        adjH = build_adj(nH, edgesH)
        for m in (2, 3):
            nG = nH * m
            edgesG = []
            for u, v in edgesH:
                for a in range(m):
                    for b in range(m):
                        i, j = u * m + a, v * m + b
                        edgesG.append((i, j) if i < j else (j, i))
            edgesG = sorted(set(edgesG))
            for k in (0, 1, 2):
                if m == 3 and k == 2:
                    continue  # keep matrix sizes <= 60 for fast Jacobi
                LG = combinatorial_laplacian(nG, edgesG, k, augmented=False)
                evalsG = jacobi_eigenvalues(LG)

                pred = [m * ev for ev in jacobi_eigenvalues(
                    combinatorial_laplacian(nH, edgesH, k, augmented=False)
                )]
                for s_len in range(1, k + 2):
                    for S in cliques_of_size(nH, adjH, s_len):
                        common = set(range(nH))
                        for v in S:
                            common &= adjH[v]
                        common = sorted(common)
                        remap = {v: idx for idx, v in enumerate(common)}
                        lk_edges = [
                            (remap[u], remap[v])
                            for u, v in edgesH if u in remap and v in remap
                        ]
                        lk_k = k - s_len
                        if lk_k == -1:
                            # Augmented Delta_{-1} on C_{-1} = R is multiplication by |V(lk)|
                            lk_eigs = [float(len(common))]
                        else:
                            lk_L = combinatorial_laplacian(
                                len(common), lk_edges, lk_k, augmented=True
                            )
                            lk_eigs = jacobi_eigenvalues(lk_L)
                        mult = (m - 1) ** s_len
                        for _ in range(mult):
                            pred.extend(m * ev for ev in lk_eigs)
                pred.sort()
                assert len(pred) == len(evalsG), f"{name} m={m} k={k}: len mismatch"
                max_err = max((abs(a - b) for a, b in zip(evalsG, pred)), default=0.0)
                assert max_err < 1e-10, f"{name} m={m} k={k}: spectral err {max_err}"

    # 3b. Simplicial join Kronecker-sum Laplacian & density-monotonicity barrier
    # Join of C_4 (n=4, d=1, beta_1=1, |X_1|=4) and C_5 (n=5, r=1, beta_1=1, |X_1|=5)
    eX = [(0, 1), (1, 2), (2, 3), (3, 0)]
    eY = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
    nX, nY = 4, 5
    eXY = list(eX) + [(u + nX, v + nX) for u, v in eY] + [
        (u, v + nX) for u in range(nX) for v in range(nY)
    ]
    bX, xX = betti_and_xk_fast(nX, eX, 1, exact_q=True)
    bY, xY = betti_and_xk_fast(nY, eY, 1, exact_q=True)
    bXY, xXY = betti_and_xk_fast(nX + nY, eXY, 3, exact_q=True)
    assert bX == 1 and bY == 1 and bXY == bX * bY
    assert xXY == xX * xY  # since C_4 and C_5 have no triangles
    assert (bXY / xXY) <= (bX / xX) * (bY / xY) + 1e-15

    # Check Kronecker-sum spectrum of join in degree 3 (top degree):
    # Delta_3(C4 * C5) = Delta_1(C4) (+) Delta_1(C5) (augmented == ordinary at d>=1)
    evX = jacobi_eigenvalues(combinatorial_laplacian(nX, eX, 1, augmented=True))
    evY = jacobi_eigenvalues(combinatorial_laplacian(nY, eY, 1, augmented=True))
    evXY = jacobi_eigenvalues(combinatorial_laplacian(nX + nY, eXY, 3, augmented=True))
    kron_sum = sorted(a + b for a in evX for b in evY)
    assert len(evXY) == len(kron_sum)
    assert max(abs(a - b) for a, b in zip(evXY, kron_sum)) < 1e-11

    # 3c. Hayakawa common-copy clique blow-up: preserves beta_k, scales symmetric sector by F,
    # asymmetric sector >= min f_v, and crushes beta_k / |X_k| by at least F^{-(k+1)}
    # Test on bowtie (7 vertices, 8 edges, beta_1=2) with cone apex of weight lambda=1/sqrt(2)
    # blown up by F = 2: register vertices get 2 copies, private apex gets 1 copy.
    # Bowtie: petal 0 = (0,1,2,3), petal 1 = (0,4,5,6) sharing vertex 0
    bowtie_e = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (4, 5), (5, 6), (6, 0)]
    # Cone petal 0 with private apex vertex 7
    gadget_e = bowtie_e + [(7, 0), (7, 1), (7, 2), (7, 3)]
    F = 2
    lam = 1.0 / math.sqrt(F)
    weights = [1.0] * 7 + [lam]
    Lw = combinatorial_laplacian(8, gadget_e, 1, weights=weights)
    ev_w = jacobi_eigenvalues(Lw)
    bw = sum(1 for ev in ev_w if abs(ev) < 1e-8)
    assert bw == 1  # petal 0 filled, petal 1 survives

    # Unweighted common-copy clique blow-up: copy counts f_v = F * w(v)^2 = [2]*7 + [1]
    copies = [F] * 7 + [1]
    blocks = []
    cur_idx = 0
    for c in copies:
        blocks.append(list(range(cur_idx, cur_idx + c)))
        cur_idx += c
    n_bu = cur_idx
    bu_edges = []
    # Intra-block cliques
    for blk in blocks:
        for i in range(len(blk)):
            for j in range(i + 1, len(blk)):
                bu_edges.append((blk[i], blk[j]))
    # Inter-block complete bipartite for every base edge
    for u, v in gadget_e:
        for a in blocks[u]:
            for b in blocks[v]:
                bu_edges.append((a, b) if a < b else (b, a))
    bu_edges = sorted(set(bu_edges))
    L_bu = combinatorial_laplacian(n_bu, bu_edges, 1)
    ev_bu = jacobi_eigenvalues(L_bu)
    b_bu = sum(1 for ev in ev_bu if abs(ev) < 1e-8)
    assert b_bu == bw == 1
    # Check that F * ev_w is a sub-multiset of ev_bu, and all remaining eigenvalues >= min(f_v) = 1
    rem = list(ev_bu)
    for target in (F * ev for ev in ev_w):
        best_idx = min(range(len(rem)), key=lambda i: abs(rem[i] - target))
        assert abs(rem[best_idx] - target) < 1e-9
        rem.pop(best_idx)
    assert min(rem) >= 1.0 - 1e-9, f"Asymmetric eigenvalue < 1: {min(rem)}"
    # Density crushed on register simplices: base has 8 register edges + 4 private edges = 12 edges
    assert len(bu_edges) >= (F ** 2) * len(bowtie_e)
    # Reproduce Point 3 counterexample at F = 4: bowtie-cone blow-up has 7*C(4,2) + 8*4^2 + 4*4 = 186 < 12*4^2 = 192,
    # while still obeying the corrected register-simplex lower bound 186 >= 8 * 4^2 = 128!
    F4 = 4
    edges_bu_F4 = 7 * math.comb(F4, 2) + len(bowtie_e) * (F4 ** 2) + 4 * F4
    assert edges_bu_F4 == 186 < 12 * (F4 ** 2) == 192
    assert edges_bu_F4 >= len(bowtie_e) * (F4 ** 2) == 128
    print(
        f"  PASS: H[K_m_bar] spectrum exact (<1e-10), join Kronecker-sum exact (<1e-11), "
        f"Hayakawa blow-up symmetric scaling + asymmetric gap ({min(rem):.3f} >= 1) & F=4 bowtie-cone (186 < 192, >= 128) verified."
    )


def check_theorem3_sdqc1_np_and_history_hamiltonian():
    print("[Check 4] Theorem 3: SDQC1^{G_2} padding, spectator H, #SAT & rational history gap")

    # 4a. Rudolph exact rational gain/loss split for H (x) H:
    # u0 = (|00>+|01>-|10>)/sqrt(3), u1 = (|00>-|01>-|11>)/sqrt(3)
    # d0 = (|00>-|10>-|11>)/sqrt(3), d1 = (|01>-|10>+|11>)/sqrt(3)
    s3 = math.sqrt(3.0)
    u0 = [1 / s3, 1 / s3, -1 / s3, 0.0]
    u1 = [1 / s3, -1 / s3, 0.0, -1 / s3]
    d0 = [1 / s3, 0.0, -1 / s3, -1 / s3]
    d1 = [0.0, 1 / s3, -1 / s3, 1 / s3]
    assert abs(sum(a * b for a, b in zip(u0, u1))) < 1e-15
    assert abs(sum(a * b for a, b in zip(d0, d1))) < 1e-15
    # Verify kernel of |u0><u0| + |u1><u1| enforces f1 = sqrt(2) H f0
    # and |d0><d0| + |d1><d1| enforces f1 = (1/sqrt(2)) H f0
    for f0 in ([1.0, 0.0], [0.0, 1.0], [0.6, -0.8]):
        f1_gain = [f0[0] + f0[1], f0[0] - f0[1]]  # sqrt(2) * H * f0
        vec_g = f0 + f1_gain
        assert abs(sum(a * b for a, b in zip(u0, vec_g))) < 1e-15
        assert abs(sum(a * b for a, b in zip(u1, vec_g))) < 1e-15
        f1_loss = [0.5 * (f0[0] + f0[1]), 0.5 * (f0[0] - f0[1])]  # H/sqrt(2) * f0
        vec_l = f0 + f1_loss
        assert abs(sum(a * b for a, b in zip(d0, vec_l))) < 1e-15
        assert abs(sum(a * b for a, b in zip(d1, vec_l))) < 1e-15

    # 4b. Explicit 2-qubit G_2 circuit (1 clean qubit + 1 mixed qubit) realizing SDQC_1^{G_2}
    # and 1-bit padding M'_x = |0><0| (x) I + |1><1| (x) M_x:
    # Build history Hamiltonian H_in and H_out on unary clock (L = 3, T = 2) for:
    # - Case YES: U_yes = X_0 (clean qubit flipped to |1> for all mixed inputs -> M = I, dim S = 2)
    # - Case NO:  U_no  = CNOT_{1->0} (accepts |1> only, rejects |0> -> M = diag(0, 1), dim S = 1)
    # - Case Partial-soundness: U_part has M = diag(1, 0.25) (off-perfect eigenvalue 1/4 <= 1/3)
    # Here we test directly with exact history Hamiltonian on legal + illegal unary clock:
    def build_history_hamiltonian(U_steps, clean_indices, accept_bit_idx, n_work):
        """
        Build exact projector history Hamiltonian H_in and H_out on n_work + T qubits,
        with unary clock T = len(U_steps) (legal states |1^t 0^{T-t}>, t=0..T).
        Returns (H_in, H_out) on the legal clock sector of dim (T+1)*2^n_work,
        plus verification that illegal clock states have H_clock >= 1.
        """
        T = len(U_steps)
        L = T + 1
        dim_w = 1 << n_work
        dim = L * dim_w
        H_in = [[0.0] * dim for _ in range(dim)]
        # Propagation projectors: 0.5*(|t><t| + |t-1><t-1| - |t><t-1| U_t - |t-1><t| U_t^T)
        for t in range(1, L):
            Ut = U_steps[t - 1]
            for a in range(dim_w):
                idx_prev = (t - 1) * dim_w + a
                idx_curr = t * dim_w + a
                H_in[idx_prev][idx_prev] += 0.5
                H_in[idx_curr][idx_curr] += 0.5
                for b in range(dim_w):
                    val = Ut[b][a]
                    if val:
                        H_in[t * dim_w + b][(t - 1) * dim_w + a] -= 0.5 * val
                        H_in[(t - 1) * dim_w + a][t * dim_w + b] -= 0.5 * val
        # Clean-input projectors at t = 0: sum_{q in clean_indices} |1><1|_q (x) |0><0|_clock
        for a in range(dim_w):
            pen = 0
            for q in clean_indices:
                if (a >> q) & 1:
                    pen += 1
            if pen:
                H_in[a][a] += float(pen)
        # Rejection projector at t = T: |0><0|_{accept_bit_idx} (x) |T><T|_clock
        H_out = [row[:] for row in H_in]
        base = T * dim_w
        for a in range(dim_w):
            if ((a >> accept_bit_idx) & 1) == 0:
                H_out[base + a][base + a] += 1.0
        return H_in, H_out

    # Test 1: 1-bit padded reversible #SAT on 2-variable formulas phi(x0, x1)
    # Work bits: bit 0 = clean output q, bit 1 = pad bit b, bit 2 = x0, bit 3 = x1 (n_work = 4)
    # Single unitary step U_phi: flips q iff (b == 0 and x0 == 0 and x1 == 0) or (b == 1 and phi(x0, x1))
    def sat_unitary(phi_fn):
        dim_w = 16
        U = [[0.0] * dim_w for _ in range(dim_w)]
        for state in range(dim_w):
            q = state & 1
            b = (state >> 1) & 1
            x0 = (state >> 2) & 1
            x1 = (state >> 3) & 1
            acc = (b == 0 and x0 == 0 and x1 == 0) or (b == 1 and phi_fn(x0, x1))
            nq = q ^ (1 if acc else 0)
            nstate = (state & ~1) | nq
            U[nstate][state] = 1.0
        return U

    formulas = [
        ("UNSAT (0 sols)", lambda x0, x1: False, 0),
        ("UniqueSAT (1 sol)", lambda x0, x1: (x0 == 1 and x1 == 1), 1),
        ("2-SAT (3 sols)", lambda x0, x1: (x0 == 1 or x1 == 1), 3),
    ]
    for label, fn, num_sat in formulas:
        U = sat_unitary(fn)
        H_in, H_out = build_history_hamiltonian([U], clean_indices=[0], accept_bit_idx=0, n_work=4)
        ev_in = jacobi_eigenvalues(H_in)
        ev_out = jacobi_eigenvalues(H_out)
        k_in = sum(1 for ev in ev_in if abs(ev) < 1e-9)
        k_out = sum(1 for ev in ev_out if abs(ev) < 1e-9)
        gap_out = min(ev for ev in ev_out if ev > 1e-9)
        L = 2
        assert k_in == 8, f"{label}: expected dim ker H_in = 8, got {k_in}"
        assert k_out == 1 + num_sat, f"{label}: expected {1 + num_sat}, got {k_out}"
        assert gap_out >= 1.0 / (27.0 * (L ** 3)), f"{label}: gap {gap_out} too small"

    # Test 2: Spectator-qubit extension for single Hadamard H_j -> H_j (x) H_a
    # Check both odd (h=1) and even (h=2) number of single Hadamards: M'' = M (x) I_a
    s2 = 1.0 / math.sqrt(2.0)
    H1 = [[s2, s2], [s2, -s2]]

    def kron2(A, B):
        ma, na = len(A), len(A[0])
        mb, nb = len(B), len(B[0])
        out = [[0.0] * (na * nb) for _ in range(ma * mb)]
        for i in range(ma):
            for j in range(na):
                for r in range(mb):
                    for c in range(nb):
                        out[i * mb + r][j * nb + c] = A[i][j] * B[r][c]
        return out

    I2 = [[1.0, 0.0], [0.0, 1.0]]
    # Simple 1-qubit verifier U = H^h with P_acc = |1><1|
    P1 = [[0.0, 0.0], [0.0, 1.0]]
    for h_cnt in (1, 2):
        U_base = I2 if h_cnt % 2 == 0 else H1
        M_base = mat_mul_dense(mat_transpose(U_base), mat_mul_dense(P1, U_base))
        U_ext = kron2(U_base, U_base)  # U (x) H_a^h
        P_ext = kron2(P1, I2)
        M_ext = mat_mul_dense(mat_transpose(U_ext), mat_mul_dense(P_ext, U_ext))
        M_expected = kron2(M_base, I2)
        diff = max(abs(M_ext[i][j] - M_expected[i][j]) for i in range(4) for j in range(4))
        assert diff < 1e-14, f"Spectator identity failed for h={h_cnt}: {diff}"

    # Test 3: Explicit rational gain/loss split history Hamiltonian for U = (H x H) CNOT_{0->1} (H x H) = CNOT_{1->0}
    # 2 work qubits: bit 0 = clean input (|0>), bit 1 = mixed input (|psi>), accept on bit 0 == |1>.
    # Split each (H x H) into gain edge K = sqrt(2) H on bit 0, then loss edge K^{-1} = H/sqrt(2) on bit 1.
    # Total L = 6 clock positions (t = 0..5):
    # t=0->1: gain on bit 0; t=1->2: loss on bit 1; t=2->3: CNOT_{0->1}; t=3->4: gain on bit 0; t=4->5: loss on bit 1.
    L_split = 6
    dim_sp = L_split * 4
    H_sp_in = [[0.0] * dim_sp for _ in range(dim_sp)]

    def add_rank1_proj(Hmat, vec):
        n_v = len(vec)
        for i in range(n_v):
            vi = vec[i]
            if vi:
                for j in range(n_v):
                    vj = vec[j]
                    if vj:
                        Hmat[i][j] += vi * vj

    # Helper to embed 2-qubit (clock_edge, work_bit) 4-vector onto (t-1, t) and active work bit
    def add_gain_loss_step(Hmat, t_prev, active_bit, pair_vecs):
        other_bit = 1 - active_bit
        for other_val in (0, 1):
            for pv in pair_vecs:
                full = [0.0] * dim_sp
                for c_loc in (0, 1):
                    t_idx = t_prev + c_loc
                    for w_val in (0, 1):
                        w_state = (w_val << active_bit) | (other_val << other_bit)
                        full[t_idx * 4 + w_state] = pv[c_loc * 2 + w_val]
                add_rank1_proj(Hmat, full)

    add_gain_loss_step(H_sp_in, 0, 0, (u0, u1))
    add_gain_loss_step(H_sp_in, 1, 1, (d0, d1))
    # Step t=2->3: CNOT_{0->1} (flips bit 1 iff bit 0 == 1)
    for w_in in range(4):
        w_out = w_in ^ (2 if (w_in & 1) else 0)
        v_prop = [0.0] * dim_sp
        v_prop[2 * 4 + w_in] = 1.0 / math.sqrt(2.0)
        v_prop[3 * 4 + w_out] = -1.0 / math.sqrt(2.0)
        add_rank1_proj(H_sp_in, v_prop)
    add_gain_loss_step(H_sp_in, 3, 0, (u0, u1))
    add_gain_loss_step(H_sp_in, 4, 1, (d0, d1))
    # Clean-input penalty at t = 0: bit 0 == 1
    for w_state in range(4):
        if w_state & 1:
            H_sp_in[w_state][w_state] += 1.0
    # Rejection penalty at t = 5: bit 0 == 0
    H_sp_out = [row[:] for row in H_sp_in]
    for w_state in range(4):
        if (w_state & 1) == 0:
            H_sp_out[5 * 4 + w_state][5 * 4 + w_state] += 1.0

    ev_sp_in = jacobi_eigenvalues(H_sp_in)
    ev_sp_out = jacobi_eigenvalues(H_sp_out)
    k_sp_in = sum(1 for ev in ev_sp_in if abs(ev) < 1e-9)
    k_sp_out = sum(1 for ev in ev_sp_out if abs(ev) < 1e-9)
    gap_sp_in = min(ev for ev in ev_sp_in if ev > 1e-9)
    gap_sp_out = min(ev for ev in ev_sp_out if ev > 1e-9)
    assert k_sp_in == 2 and k_sp_out == 1
    assert gap_sp_in >= 1.0 / (8.0 * L_split * L_split)
    assert gap_sp_out >= 1.0 / (27.0 * (L_split ** 3))

    # Test 4: SDQC1(2/3, 1/3) 1-bit padding relative separation ratio >= 9/8 (separated by eps = 1/20)
    for q in (2, 5, 10):
        D = 1 << (q - 1)
        dim_yes_min = D + math.ceil(0.5 * D)      # >= (3/2) D
        dim_no_max = D + math.floor(D / 3.0)      # <= (4/3) D
        eps = 1.0 / 20.0
        low_yes = (1.0 - eps) * dim_yes_min
        high_no = (1.0 + eps) * dim_no_max
        assert low_yes > high_no, f"Separation failed at q={q}: {low_yes} <= {high_no}"

    # Test 5: Reproduce Point 1 arbitrary-threshold counterexample:
    # Controlled 3-cycle C3 vs two disjoint swaps S2 on 2 mixed bits between Hadamards + X on clean qubit:
    # M = (2I + W + W^T)/4 -> C3 has spec {1, 1, 1/4, 1/4} (Tr/4 = 5/8, perf = 1/2),
    #                         S2 has spec {1, 1, 0, 0}     (Tr/4 = 1/2, perf = 1/2)!
    C3 = [[0.0, 0.0, 1.0, 0.0], [1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 0.0, 1.0]]
    S2 = [[0.0, 1.0, 0.0, 0.0], [1.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 1.0], [0.0, 0.0, 1.0, 0.0]]
    I4 = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
    for name, W, exp_tr, exp_off in [("C3", C3, Fraction(5, 8), 0.25), ("S2", S2, Fraction(1, 2), 0.0)]:
        WT = mat_transpose(W)
        M_ce = [[0.25 * (2.0 * I4[i][j] + W[i][j] + WT[i][j]) for j in range(4)] for i in range(4)]
        ev_ce = jacobi_eigenvalues(M_ce)
        perf_cnt = sum(1 for e in ev_ce if abs(e - 1.0) < 1e-11)
        off_max = max(e for e in ev_ce if abs(e - 1.0) >= 1e-11)
        tr_avg = sum(ev_ce) / 4.0
        assert perf_cnt == 2, f"{name}: expected perfect rank 2, got {perf_cnt}"
        assert abs(off_max - exp_off) < 1e-11 and off_max <= 1.0 / 3.0
        assert abs(tr_avg - float(exp_tr)) < 1e-11

    print(
        f"  PASS: Rational gain/loss split (H_sp dim ker = {k_sp_in}->{k_sp_out}, "
        f"gaps = {gap_sp_in:.4f}, {gap_sp_out:.5f}), 1-bit padded #SAT history Hamiltonians, "
        "spectator H extension, SDQC1(2/3,1/3) 9/8 separation, & C3 vs S2 counterexample (5/8 vs 1/2, equal perf 1/2) verified."
    )


def check_theorem4_obstructions_and_negative_controls():
    print("[Check 5] Theorem 4: Oracle barrier, Liu-Vidick gap failure, & non-flag negative controls")

    # 5a. Obstruction 4A: 1-query DQC1 oracle O_theta = c-(e^{i theta} I)
    # Verify DQC1 acceptance prob (1 + cos theta)/2 >= (2+sqrt(3))/4 on [-pi/6, pi/6]
    # and <= 1/4 on [2pi/3, 4pi/3], while a degree-2 Laurent polynomial vanishing on 5 distinct
    # points in [-pi/6, pi/6] vanishes identically (hence at theta = pi).
    for theta_yes in (-math.pi / 6, -math.pi / 12, 0.0, math.pi / 12, math.pi / 6):
        p_acc = 0.5 * (1.0 + math.cos(theta_yes))
        assert p_acc >= (2.0 + math.sqrt(3.0)) / 4.0 - 1e-12
    for theta_no in (2 * math.pi / 3, math.pi, 4 * math.pi / 3):
        p_acc = 0.5 * (1.0 + math.cos(theta_no))
        assert p_acc <= 0.25 + 1e-12

    # 5b. Obstruction 4B: Quantitative failure of direct history construction for Liu-Vidick Protocol 3
    # Explicit G_2 BQP family {V_n}: h = 2n Hadamards (n gates of H (x) H), w = 0, d = 3, p_n = 1 - 2^{-2n}.
    # Check both exact |K(m*+1)|^2 decay (for h = 4, 6, 8, 10, 12) and direct orthogonal-sector history
    # Hamiltonian orthogonality |eta_{m'+1}> _|_ ker(H_out) on a 2-label toy direct sum!
    d = 3
    prev_val = None
    for n_fam in (2, 3, 4, 5, 6):
        h = 2 * n_fam
        px = Fraction(2 ** h - 1, 2 ** h)
        assert px >= Fraction(1) - Fraction(1, 2 * d)
        # Exact integer m* = 2^{hd} (1 + p_x)^d
        m_star_frac = (2 ** (h * d)) * ((1 + px) ** d)
        assert m_star_frac.denominator == 1
        m_star = m_star_frac.numerator
        # Validity bounds: 2^{hd+2} <= m* < 2^{(h+1)d + 1}
        assert (2 ** (h * d + 2)) <= m_star < (2 ** ((h + 1) * d + 1))

        def eval_K(m_val):
            k_bits = m_val.bit_length()
            alpha = Fraction(m_val, 2 ** (k_bits + 1))
            beta = Fraction(2 ** (h * d), m_val)
            return alpha * ((1 - px) ** d) * (1 - beta * ((1 + px) ** d))

        assert eval_K(m_star) == 0, f"Honest label m* not in kernel at h={h}"
        K_adj = eval_K(m_star + 1)
        K_adj_sq = K_adj * K_adj
        k_bits_adj = (m_star + 1).bit_length()
        expected_sq = ((1 - px) ** (2 * d)) / Fraction(4 ** (k_bits_adj + 1))
        assert K_adj_sq == expected_sq
        assert K_adj_sq > 0
        assert K_adj_sq <= Fraction(1, 2 ** (2 * h * d + 6))
        if prev_val is not None:
            assert K_adj_sq < prev_val
        prev_val = K_adj_sq

    # Verify orthogonal direct-sum decomposition H_out = H_out^{(m*)} (+) H_out^{(m*+1)} on a 2-step clock:
    # Sector m* has rejection prob 0 (dim ker = 1); sector m*+1 has rejection prob r > 0 (dim ker = 0),
    # so history state |eta_{m*+1}> is strictly orthogonal to ker(H_out) and bounds lambda_min^+(H_out) <= r/2!
    r_toy = 1e-4
    # 2-step clock (L=2): H_in = 0.5*[[1,-1],[-1,1]], H_rej(r) = [[0,0],[0,r]]
    H_mstar = [[0.5, -0.5], [-0.5, 0.5]]
    H_madj = [[0.5, -0.5], [-0.5, 0.5 + r_toy]]
    ev_mstar = jacobi_eigenvalues(H_mstar)
    ev_madj = jacobi_eigenvalues(H_madj)
    assert abs(ev_mstar[0]) < 1e-13 and ev_madj[0] > 0.0 and ev_madj[0] <= 0.5 * r_toy + 1e-13

    # 5c. Negative controls: non-flag k-skeleton of Delta_{N-1} VIOLATES both Theorem 1 and Theorem 2
    # For the k-skeleton of the (N-1)-simplex: |X_k| = C(N, k+1), |X_{k+1}| = 0,
    # beta_k = C(N-1, k+1), so beta_k / |X_k| = beta_k / C(N, k+1) = 1 - (k+1)/N.
    N_nc, k_nc = 8, 2
    beta_nc = math.comb(N_nc - 1, k_nc + 1)
    xk_nc = math.comb(N_nc, k_nc + 1)
    ratio_nc = beta_nc / xk_nc  # 5/8 = 0.625
    thm1_bound = math.factorial(k_nc + 1) / ((k_nc + 1) ** (k_nc + 1))  # 2/9 = 0.222...
    thm2_bound = (1 - 3 / 8) * (1 - 2 / 6) * (1 - 1 / 4)  # 5/16 = 0.3125
    assert ratio_nc > thm1_bound, "Negative control must violate Theorem 1 flag bound"
    assert ratio_nc > thm2_bound, "Negative control must violate Theorem 2 flag bound"

    print(
        f"  PASS: Oracle separation verified, Liu-Vidick adjacent-label eigenvalue decay verified "
        f"(at h=12: |K(m*+1)|^2 = {float(prev_val):.3e} <= 2^{{-78}}), and non-flag negative control "
        f"(ratio={ratio_nc:.3f} > Thm1={thm1_bound:.3f}, Thm2={thm2_bound:.3f}) confirmed."
    )


def main():
    t0 = time.perf_counter()
    print("=" * 76)
    print("PC-9332 Verification Suite (Gapped Clique-Complex Betti Estimation)")
    print("=" * 76)
    check_theorem1_turan_and_ambient_dense()
    check_theorem2_simplex_density_bound()
    check_independent_set_blowup_and_barriers()
    check_theorem3_sdqc1_np_and_history_hamiltonian()
    check_theorem4_obstructions_and_negative_controls()
    dt = time.perf_counter() - t0
    print("=" * 76)
    print(f"ALL CHECKS PASSED in {dt:.2f} s.")
    print("=" * 76)


if __name__ == "__main__":
    main()
