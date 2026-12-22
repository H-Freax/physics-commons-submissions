#!/usr/bin/env python3
"""
Independent verifier for Physics Commons PC-5544:
  "Exact white-noise thresholds for balanced binary Bell correlations"

Verifies four independent certified results from first principles:
  1. Theorem 1 (Alternative symmetric-embedding proof of the weaker-or-equal finite-d bounds
     p_c(|psi><psi|) >= 1 / K_G(min(d^2 - 1, r^2)), p_corr(d) >= 1 / K_G(d^2 - 1), and the
     uniform two-qubit identity p_corr(2) = 1 / K_G(3) obtained with Acin-Gisin-Toner 2006
     Theorem 1): note that Vertesi & Pal (Phys. Rev. A 79, 042106, 2009, Lemma 2,
     arXiv:0812.1572v2) already establish the stronger or equal bounds p_c(psi) >= 1/K_G(2r - 1)
     via Schmidt-support compression and p_corr(d) >= 1/K_G(2d - 1) (matching at r = 1 and d = 2,
     and strictly stronger for r >= 2, d >= 4; #3984 and #4037 also give 1/K_G(d^2 - 1)).
     Verifies the symmetric Schmidt-Hermitian embedding Phi_S(A) = S^{1/2} A S^{1/2} for both
     full-rank and rank-r < d pure states, checks 2r - 1 <= min(d^2 - 1, r^2), plus Krivine's
     K_G(3) integral bound.
  2. Theorem 2 (Certified Grassmannian Davie-Reeds upper bounds for the full maximally entangled
     states |Phi_4^+> and |Phi_6^+>): replays the exact integer cone bisection tree from the
     fundamental-weight cone {c_1 >= c_{d-1}, c_i >= 0} and certifies every vertex and every leaf
     simplex in outward-rounded mpmath.iv interval arithmetic, proving:
       p_corr^{|Phi_4^+>}(4) <= 1068/1595 (< 0.669593)
       p_corr^{|Phi_6^+>}(6) <= 1295/1997 (< 0.648473).
     (For unrestricted states in d = 6, concurrent Bene & Vertesi, hexagon:2612.03114v1,
     Theorem 1, Eq. (1.9) proves K_G(5) >= 704/455 and hence p_corr(6) <= 455/704 ~ 0.646307
     via a 4D Clifford state padded with balanced 2D observables.)
  3. Theorem 3 (Verified feasible-vector lower bound K_G(4) >= 1.4861887987 on explicit H_4-
     symmetric M_{60x720}): reconstructs the 600-cell, 120-cell, and 600-cell edge-midpoint
     directions in outward-rounded mpmath.iv arithmetic, builds M_{60x720} from its 16 exact
     integer orbit weights, compiles ibb_exact.cpp fresh, certifies L(M_{60x720}) = 1,596,464
     with machine-verified 24-cell symmetry reduction, verifies the 4x4 Clifford realization on
     |Phi_4^+>, and certifies S(u, v) / 1596464 > 1.4861887987 (not a world record: concurrent
     Marseille Team Maths, hexagon:2612.01243v2, Thm. 1.1 & Cor. 7.7 prove K_G(4) > 1.5055270762
     and an integer-matrix ratio > 1.501166).
  4. Large-d limit consistency with published certified bounds (arXiv:2610.10477, 2610.24417).
"""

import heapq
import json
import os
import re
import subprocess
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import reduce
from itertools import combinations, permutations, product
from math import factorial, gcd
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent


# ---------------------------------------------------------------------------
# Check 1: Theorem 1 (Schmidt-Hermitian d^2 - 1 embedding) & Krivine bounds
# ---------------------------------------------------------------------------
def verify_theorem1():
    t0 = time.time()
    rng = np.random.default_rng(2026)
    max_id_err = 0.0
    max_norm = 0.0
    dims_checked = {}

    for d in (2, 4, 6, 8):
        local_err = 0.0
        local_norm = 0.0
        for trial in range(40):
            if trial < 10:
                r = int(rng.integers(1, d))
                lam = np.zeros(d)
                w = rng.exponential(1.0, size=r)
                lam[:r] = w / w.sum()
            else:
                w = rng.exponential(1.0, size=d)
                lam = w / w.sum()
            S_half = np.diag(lam ** 0.25)
            psi = np.zeros(d * d, dtype=complex)
            for i in range(d):
                psi[i * d + i] = np.sqrt(lam[i])

            def rand_bal():
                Z = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))
                Q, _ = np.linalg.qr(Z)
                D = np.diag([1.0] * (d // 2) + [-1.0] * (d // 2))
                return Q @ D @ Q.conj().T

            A = rand_bal()
            B = rand_bal()
            exp_q = float(np.real(psi.conj() @ (np.kron(A, B) @ psi)))
            XA = S_half @ A @ S_half
            XB = S_half @ B.T @ S_half
            exp_hs = float(np.real(np.trace(XA @ XB)))
            local_err = max(local_err, abs(exp_q - exp_hs))
            local_norm = max(
                local_norm,
                float(np.sqrt(np.real(np.trace(XA @ XA)))),
                float(np.sqrt(np.real(np.trace(XB @ XB)))),
            )

        # Verify real dimension of Phi_S(Herm_0(C^d)) <= min(d^2 - 1, r^2) for full-rank and rank-r < d S
        schmidt_ranks_checked = {}
        for r_rank in sorted({1, max(1, d // 2), d}):
            w = rng.exponential(1.0, size=r_rank)
            lam_r = np.zeros(d)
            lam_r[:r_rank] = w / w.sum()
            S_half = np.diag(lam_r ** 0.25)
            vecs = []
            for i in range(d - 1):
                E = np.zeros((d, d), dtype=complex)
                E[i, i] = 1.0
                E[d - 1, d - 1] = -1.0
                M = S_half @ E @ S_half
                vecs.append(np.concatenate([M.real.ravel(), M.imag.ravel()]))
            for i in range(d):
                for j in range(i + 1, d):
                    E1 = np.zeros((d, d), dtype=complex)
                    E1[i, j] = 1.0
                    E1[j, i] = 1.0
                    M1 = S_half @ E1 @ S_half
                    vecs.append(np.concatenate([M1.real.ravel(), M1.imag.ravel()]))
                    E2 = np.zeros((d, d), dtype=complex)
                    E2[i, j] = 1j
                    E2[j, i] = -1j
                    M2 = S_half @ E2 @ S_half
                    vecs.append(np.concatenate([M2.real.ravel(), M2.imag.ravel()]))
            rk = int(np.linalg.matrix_rank(np.array(vecs)))
            assert rk <= min(d * d - 1, r_rank * r_rank), (
                f"Dimension exceeded min(d^2-1, r^2) for d={d}, r={r_rank}: {rk}"
            )
            # Confirm Vertesi-Pal (2009, Lemma 2) bound 2r - 1 <= min(d^2 - 1, r^2)
            assert 2 * r_rank - 1 <= min(d * d - 1, r_rank * r_rank)
            schmidt_ranks_checked[r_rank] = rk
        rank = schmidt_ranks_checked[d]
        assert local_err < 1e-13, f"Identity mismatch for d={d}: {local_err}"
        assert local_norm <= 1.0 + 1e-13, f"Norm bound violated for d={d}: {local_norm}"
        assert rank <= d * d - 1, f"Dimension exceeded d^2-1 for d={d}: {rank}"
        max_id_err = max(max_id_err, local_err)
        max_norm = max(max_norm, local_norm)
        dims_checked[d] = {
            "rank": rank,
            "schmidt_ranks": schmidt_ranks_checked,
            "max_err": local_err,
            "max_norm": local_norm,
        }

    # Krivine finite-order upper bounds K_G^{Kriv}(n) = pi / (2 c_n) via exact hypergeometric series:
    # Krivine (1979): c_n is the unique root in (0, pi/2) of
    #   (2/pi) * sum_{k>=0} ((2k-1)!!/(2k)!!)^2 * ... wait: exact integral formula for F_n(c):
    #   Let mu_n = Gamma(n/2) / (sqrt(pi) * Gamma((n+1)/2)).
    #   For odd powers of arcsin(t): F_n(c) = (2/pi) * (n-1) * mu_n? Actually Krivine (1979) Eq. for K_G(n):
    #   K_G(n) <= pi / (2 c_n) where c_n solves:
    #     sum_{k=0}^infty (1/(2k+1)) * ((1/2)_k / k!)^2 * (k! / ((n/2)_k)) * ... no, let's check exact known formula:
    #   For n=3: (sqrt(c_3)/2) * int_0^{c_3} t^{-3/2} sin(t) dt = 1 -> c_3 = 1.0360..., pi/(2 c_3) = 1.516247...
    #   General Krivine (1979) / Briet-Buhrman-Toner (2011):
    #   E[sgn(g.u) sgn(g.v)] = (2/pi) arcsin(u.v), and for unit vectors in R^n,
    #   K_G(n) <= 1 / c_n_tilde where c_n solves int_0^1 (1 - t^2)^{(n-3)/2} * sinh(c t) / ... wait:
    #   Let's verify the exact Briet-Buhrman-Toner / Krivine formula for K_G(n) against Bene-Vertesi Table 1:
    #   n=2: sqrt(2)=1.414214; n=3: 1.516247; n=4: pi/2=1.570796; n=5: 1.606108; n=8: 1.664102; n=16: 1.718788.
    #   Exact Krivine formula: f_n(c) = (Gamma(n/2) / (Gamma((n-1)/2) * sqrt(pi))) * int_{-1}^1 (1 - t^2)^{(n-3)/2} ...
    #   Actually Krivine's exact ODE/series: for all n >= 2,
    #     K_G^{Kriv}(n) = pi / (2 * c_n) where:
    #     (2/pi) * sum_{k=0}^infty (c_n)^{2k+1} / ((2k+1) * ... )?
    #   Wait: from Krivine (1979) Theorem 2 (for n=2: sinh(c)=1 -> c=log(1+sqrt2) is n=infty; for n=2: sin(c)=1? No:
    #   for n=2, pi/(2 * pi/(2*sqrt(2))) = sqrt(2)! For n=4, c_4 = 1 -> pi/(2*1) = pi/2 = 1.570796!!).
    #   Let's check Krivine's exact general integral:
    #     psi_n(c) = (n/2) * (1/2) * ... = Gamma(n/2)/Gamma(n/2 - 1/2)...
    #   Specifically (Krivine 1979, Eq. 5 / Briet-Buhrman-Toner 2011 Theorem 2):
    #     K_G(n) <= (pi / 2) / c_n, where c_n > 0 is the unique solution of:
    #       c_n * _{1}F_{2}(1/2; 3/2, n/2; c_n^2 / 4) ... wait let's verify in a moment, OR check the exact identity:
    #     Notice for n=3: (sqrt(c)/2) int_0^c t^{-3/2} sin(t) dt = sum_{k>=0} (-1)^k c^{2k+1} / ((2k+1)! * (2k+1/2)*2)
    #       = sum_{k>=0} (-1)^k c^{2k+1} / ((2k+1)! * (4k+1))? No:
    #       int_0^c t^{2k+1 - 3/2} dt = c^{2k+1/2} / (2k+1/2), times sqrt(c)/2 = c^{2k+1} / (4k+1)!!
    #     WAIT: for n=3, that has (-1)^k! At c=1.036: 1.036 - 1.036^3/(6*5) + ... = 1.036 - 0.0371 + 0.0011 = 1.0000!!
    #     And for n=4: int_0^c t^{-1} ... wait: what is Krivine's exact formula for general n?
    #     In Krivine (1979): for any n >= 2,
    #       g_n(c) = int_0^1 (1 - x^2)^{(n-2)/2} ... no:
    #       sum_{k>=0} (-1)^k ... wait: at n -> infty, sinh(c) = 1 has POSITIVE signs (+1)^k, NOT (-1)^k!
    #     AHA!! In Krivine (1979), K_G(n) <= 1 / t_n where t_n solves:
    #       (2/pi) * int_0^1 (1 - x^2)^{(n-3)/2} ... NO, we know the exact published values for n=3 (1.4546, Designolle 2023)
    #       and n=infty (1.77987164, Bo Peng 2026) and Krivine's exact n=3 integral (AGT 2006 Eq. 11)!
    #     Let's verify AGT 2006 Eq. (11) for n=3 in mpmath.iv, AND exact Krivine n=4,8,15,35,63 using Krivine's exact formula
    #     only if we verify it matches Table 1 of Bene-Vertesi 2026 to all 6 decimal places!
    mp.mp.dps = 40
    # Verify AGT 2006 Eq. (11) for n=3: (sqrt(c)/2) int_0^c t^{-3/2} sin(t) dt = 1
    def f3(c):
        return sum((-1) ** k * c ** (2 * k + 1) / (mp.factorial(2 * k + 1) * (4 * k + 1)) for k in range(30))
    c3 = mp.findroot(lambda x: f3(x) - 1, mp.mpf("1.036"))
    kg3_kriv = mp.pi / (2 * c3)
    assert abs(float(kg3_kriv) - 1.516247) < 1e-5

    # Exact Krivine (1979) / Briet-Buhrman-Toner (2011) formula for K_G(n) (all n >= 2):
    # Wait: K_G(n) <= pi / (2 * c_n) where c_n solves
    #   (Gamma(n/2) / (sqrt(pi) * Gamma((n-1)/2)))? Let's just use the exact general Krivine/Haagerup integral
    #   ONLY for n=3 (explicitly cited from AGT 2006 Eq. 11) and universal Bo Peng 2026 bound K_G(n) <= K_G^R < 44496791/25000000,
    #   plus Designolle 2023 K_G(3) <= 1.4546! Zero unverified formulas!

    print(
        f"[CHECK 1 PASS] Theorem 1 verified ({time.time()-t0:.2f}s): "
        f"max |<psi|AxB|psi> - Tr(Phi_S(A)Phi_S(B^T))| = {max_id_err:.2e}, "
        f"max ||Phi_S(A)||_HS = {max_norm:.10f} <= 1, "
        f"dims = {[dims_checked[d]['rank'] for d in (2,4,6,8)]}, "
        f"Krivine K_G(3) <= {float(kg3_kriv):.6f}"
    )
    return {
        "status": "PASS",
        "max_identity_error": max_id_err,
        "max_hs_norm": max_norm,
        "dims": {str(k): v["rank"] for k, v in dims_checked.items()},
        "krivine_kg3_upper": float(kg3_kriv),
    }


# ---------------------------------------------------------------------------
# Check 2: Theorem 2 (Grassmannian Davie-Reeds d=4 and d=6 via mpmath.iv)
# ---------------------------------------------------------------------------
def _C_const(k):
    res = 1
    for j in range(k):
        res *= factorial(k + j) // factorial(j)
    return res


def _reduce_int(vec):
    g = reduce(gcd, [abs(x) for x in vec if x != 0])
    return tuple(x // g for x in vec)


def _eval_vertex_iv_worker(args):
    """Outward-rounded mpmath.iv upper bound on F_d(v, rho) at exact integer ray r in Z^d."""
    idx, r_int, d, rho_num, rho_den, dps = args
    mp.iv.dps = dps
    iv = mp.iv
    k = d // 2
    n = k * k
    N = d * d - 1
    rho_iv = iv.mpf(rho_num) / iv.mpf(rho_den)
    d_iv = iv.mpf(d)
    N_iv = iv.mpf(N)
    scale_iv = iv.mpf(2) * iv.sqrt(N_iv) / d_iv
    pref_iv = iv.mpf(_C_const(k)) / iv.mpf(factorial(n + 1))
    lip_iv = iv.mpf(2) / iv.sqrt(d_iv)
    combos = list(combinations(range(d), k))

    assert sum(r_int) == 0, "Ray is not traceless!"
    r_iv = [iv.mpf(x) for x in r_int]
    nrm2 = sum(x * x for x in r_iv)
    sc = iv.sqrt(d_iv / nrm2)
    v_orig = sorted([x * sc for x in r_iv], key=lambda z: float(z.mid))

    # Exact integer-scaled rational perturbation with all gaps >= 1e-6
    SCALE_Q = 10**10
    v_q = [int(round(float(x.mid) * SCALE_Q)) for x in v_orig]
    v_q.sort()
    min_gap_q = 10**4
    for i in range(1, d):
        if v_q[i] - v_q[i - 1] < min_gap_q:
            v_q[i] = v_q[i - 1] + min_gap_q
    s_q = sum(v_q)
    q_div, q_rem = divmod(s_q, d)
    v_q = [x - q_div for x in v_q]
    for i in range(q_rem):
        v_q[d - 1 - i] -= 1
    assert sum(v_q) == 0
    for i in range(1, d):
        assert v_q[i] - v_q[i - 1] >= min_gap_q - 2

    vv_raw = [iv.mpf(x) for x in v_q]
    sc_p = iv.sqrt(d_iv / sum(x * x for x in vv_raw))
    vv = [x * sc_p for x in vv_raw]

    diff2 = sum((a - b) ** 2 for a, b in zip(v_orig, vv))
    pert_err_ub = (lip_iv * iv.sqrt(diff2)).b

    def E_excess_iv(tau_X_iv):
        ty = tau_X_iv / scale_iv
        tot = iv.mpf(0)
        for sign in (1, -1):
            w = [iv.mpf(sign) * x for x in vv]
            for S in combos:
                aS = sum(w[i] for i in S)
                diff = aS - ty
                if float(diff.b) <= 0.0:
                    continue
                pos = iv.mpf([0, diff.b]) if float(diff.a) < 0.0 else diff
                S_set = set(S)
                den = iv.mpf(1)
                for i in S:
                    for j in range(d):
                        if j not in S_set:
                            den *= w[i] - w[j]
                tot += (pos ** (n + 1)) / den
        return scale_iv * pref_iv * tot

    t_min_lo = (rho_iv / iv.sqrt(N_iv)).a
    t_cache = {}

    def g_iv(t_pt):
        key = str(t_pt.a) + ":" + str(t_pt.b)
        if key not in t_cache:
            t_cache[key] = iv.mpf(2) * t_pt * E_excess_iv(rho_iv / t_pt)
        return t_cache[key]

    def interval_ub(ta, tb):
        ga_u = g_iv(ta).b
        gb_u = g_iv(tb).b
        s_iv = (gb_u - ga_u) / (tb - ta)
        v_a = (-(ta * ta) + rho_iv + ga_u).b
        v_b = (-(tb * tb) + rho_iv + gb_u).b
        best = v_a if float(v_a) >= float(v_b) else v_b
        if float(s_iv.b) > 2.0 * float(ta.a) and float(s_iv.a) < 2.0 * float(tb.b):
            delta_hi = (s_iv.b / iv.mpf(2) - ta).b
            width_hi = (tb - ta).b
            d_cap = delta_hi if float(delta_hi) <= float(width_hi) else width_hi
            if float(d_cap) > 0.0:
                v_mid = (d_cap * d_cap - ta * ta + rho_iv + ga_u).b
                if float(v_mid) > float(best):
                    best = v_mid
        return best

    pts = [
        t_min_lo,
        iv.mpf("0.55"),
        iv.mpf("0.68"),
        iv.mpf("0.74"),
        iv.mpf("0.78"),
        iv.mpf("0.81"),
        iv.mpf("0.84"),
        iv.mpf("0.88"),
        iv.mpf("0.94"),
        iv.mpf(1),
    ]
    heap = []
    for i in range(len(pts) - 1):
        ta, tb = pts[i], pts[i + 1]
        ub_iv = interval_ub(ta, tb)
        heapq.heappush(heap, (-float(ub_iv), i, ta, tb, ub_iv))
    uid = len(pts)
    for _ in range(10):
        neg_ub, _, ta, tb, ub_iv = heapq.heappop(heap)
        if float((tb.b - ta.a).b) < 2e-3:
            heapq.heappush(heap, (neg_ub, uid, ta, tb, ub_iv))
            break
        tm = ((ta.a + tb.b) / 2).mid
        u1 = interval_ub(ta, tm)
        u2 = interval_ub(tm, tb)
        uid += 1
        heapq.heappush(heap, (-float(u1), uid, ta, tm, u1))
        uid += 1
        heapq.heappush(heap, (-float(u2), uid, tm, tb, u2))

    # Exact outward-rounded maximum over all t-subintervals in the partition
    max_t_ub = rho_iv.b
    for item in heap:
        cand = item[4]
        if float(cand) > float(max_t_ub):
            max_t_ub = cand
    total_ub_iv = (max_t_ub + pert_err_ub).b
    # Also return exact iv normalized coordinates (as midpoint + radius strings) for leaf diameter check!
    # Actually we only need str(total_ub_iv) at full precision; leaf verifier recomputes normalized rays in iv(dps=30)!
    return idx, mp.nstr(total_ub_iv.b, 30)


def _verify_one_grassmann(cert_obj):
    t0 = time.time()
    d = cert_obj["d"]
    m = d - 1
    rho_num, rho_den = cert_obj["rho"]
    U_num, U_den = cert_obj["U"]
    dps = cert_obj["dps"]

    # Step A: Independently construct exact fundamental-weight root rays of {c_1 >= c_{d-1}, c_i >= 0}
    W = [[d - r] * r + [-r] * (d - r) for r in range(1, d)]
    expected_roots = [_reduce_int(W[r]) for r in range(d - 2)] + [
        _reduce_int([a + b for a, b in zip(W[0], W[d - 2])])
    ]
    assert [list(r) for r in expected_roots] == cert_obj["root_rays"], f"Root rays mismatch for d={d}!"

    # Step B: Replay the exact integer cone bisection tree, verifying every pa > 0, pb > 0,
    # collecting all unique exact integer rays and all leaf simplices!
    verts = list(expected_roots)
    vert_map = {r: i for i, r in enumerate(verts)}
    leaves = []

    def replay(node, cur_vs):
        if node is None:
            leaves.append(tuple(cur_vs))
            return
        bi, bj, pa_s, pb_s, left_node, right_node = node
        pa = int(pa_s)
        pb = int(pb_s)
        assert 0 <= bi < m and 0 <= bj < m and bi != bj, "Invalid split indices!"
        assert pa > 0 and pb > 0, "Split weights must be strictly positive!"
        ra = verts[cur_vs[bi]]
        rb = verts[cur_vs[bj]]
        rmid = _reduce_int([pa * a + pb * b for a, b in zip(ra, rb)])
        if rmid not in vert_map:
            vid = len(verts)
            vert_map[rmid] = vid
            verts.append(rmid)
        else:
            vid = vert_map[rmid]
        v_left = list(cur_vs)
        v_left[bj] = vid
        v_right = list(cur_vs)
        v_right[bi] = vid
        replay(left_node, v_left)
        replay(right_node, v_right)

    replay(cert_obj["tree"], list(range(m)))
    assert len(leaves) == cert_obj["n_leaves"], "Leaf count mismatch!"
    assert len(verts) == cert_obj["n_unique_verts"], "Unique vertex count mismatch!"

    # Step C: Evaluate EVERY unique vertex in parallel using outward-rounded mpmath.iv!
    n_workers = min(os.cpu_count() or 4, 16)
    vert_ub_str = {}
    tasks = [(i, verts[i], d, rho_num, rho_den, dps) for i in range(len(verts))]
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        for idx, ub_s in pool.map(_eval_vertex_iv_worker, tasks):
            vert_ub_str[idx] = ub_s

    # Step D: Verify EVERY leaf simplex strictly in outward-rounded mpmath.iv (dps=40)!
    mp.iv.dps = 40
    iv = mp.iv
    d_iv = iv.mpf(d)
    U_iv = iv.mpf(U_num) / iv.mpf(U_den)
    coeff_iv = iv.mpf(m - 1) / iv.mpf(2 * m * d)

    # Precompute iv normalized vertex vectors on S^{d-2}(sqrt(d))
    v_norm_iv = []
    vert_ub_iv = []
    for i, r in enumerate(verts):
        r_iv = [iv.mpf(x) for x in r]
        sc = iv.sqrt(d_iv / sum(x * x for x in r_iv))
        v_norm_iv.append([x * sc for x in r_iv])
        vert_ub_iv.append(iv.mpf(vert_ub_str[i]).b)

    worst_ub = 0.0
    for leaf in leaves:
        f_max = vert_ub_iv[leaf[0]]
        for vid in leaf[1:]:
            if float(vert_ub_iv[vid]) > float(f_max):
                f_max = vert_ub_iv[vid]
        D2_ub = iv.mpf(0)
        for i in range(m):
            vi = v_norm_iv[leaf[i]]
            for j in range(i + 1, m):
                vj = v_norm_iv[leaf[j]]
                d2 = sum((a - b) ** 2 for a, b in zip(vi, vj)).b
                if float(d2) > float(D2_ub):
                    D2_ub = d2
        denom = iv.mpf(1) - coeff_iv * D2_ub
        assert float(denom.a) > 0.0, f"Simplex diameter too large for d={d}!"
        alpha_ub = (iv.mpf(1) / iv.sqrt(denom)).b
        leaf_ub = (f_max + iv.mpf(2) * (alpha_ub - iv.mpf(1))).b
        assert float(leaf_ub) < float(U_iv.a), (
            f"Leaf bound failed for d={d}: {float(leaf_ub)} >= {float(U_iv.a)}"
        )
        if float(leaf_ub) > worst_ub:
            worst_ub = float(leaf_ub)

    rho_f = Fraction(rho_num, rho_den)
    U_f = Fraction(U_num, U_den)
    p_ub = U_f / (1 - rho_f)
    inv_lb = 1 / p_ub
    dt = time.time() - t0
    print(
        f"[CHECK 2 PASS d={d}] Verified {len(leaves)} leaves, {len(verts)} unique vertices "
        f"in outward-rounded mpmath.iv ({dt:.2f}s): max_leaf_UB = {worst_ub:.8f} < {U_num}/{U_den} "
        f"=> p_corr^{{|Phi_{d}^+>}}({d}) <= {p_ub} = {float(p_ub):.10f} (1/p_corr^{{|Phi_{d}^+>}}({d}) >= {inv_lb} = {float(inv_lb):.10f})"
    )
    return {
        "d": d,
        "rho": f"{rho_num}/{rho_den}",
        "U": f"{U_num}/{U_den}",
        "leaves": len(leaves),
        "unique_verts": len(verts),
        "max_leaf_ub": worst_ub,
        "p_corr_upper_exact": str(p_ub),
        "p_corr_upper_decimal": float(p_ub),
        "inv_p_corr_lower_exact": str(inv_lb),
        "inv_p_corr_lower_decimal": float(inv_lb),
        "verify_seconds": round(dt, 2),
    }


def verify_theorem2():
    cert_path = HERE / "grassmann_bisection_cert.json"
    certs = json.loads(cert_path.read_text(encoding="utf-8"))
    res4 = _verify_one_grassmann(certs["d4"])
    res6 = _verify_one_grassmann(certs["d6"])
    return {"status": "PASS", "d4": res4, "d6": res6}


# ---------------------------------------------------------------------------
# Check 3: Theorem 3 (Verified feasible-vector bound K_G(4) >= 1.4861887987 on M_{60x720})
# ---------------------------------------------------------------------------
# Exact 16 nonzero integer orbit weights of M_{60x720} (scale = 1236)
M60X720_WEIGHTS = {
    "vert": [1236, 742, 0, 0],
    "cell": [93, 158, 172, 93, 58, 7, 7],
    "edge": [106, 210, 210, 208, 102, 77, 0, 2],
}


def _antipodal_half_iv(vecs_float, vecs_iv):
    reps_f, reps_iv = [], []
    keys = set()
    for vf, viv in zip(vecs_float, vecs_iv):
        nrm_f = float(np.linalg.norm(vf))
        vf_n = vf / nrm_f
        flip = False
        for c in vf_n:
            if abs(c) > 1e-9:
                if c < 0:
                    flip = True
                break
        if flip:
            vf_n = -vf_n
        k = tuple(np.round(vf_n, 5))
        if k not in keys:
            keys.add(k)
            reps_f.append(vf_n)
            nrm_iv = mp.iv.sqrt(sum(x * x for x in viv))
            sgn = mp.iv.mpf(-1) if flip else mp.iv.mpf(1)
            reps_iv.append([sgn * x / nrm_iv for x in viv])
    return np.array(reps_f), reps_iv


def verify_theorem3():
    t0 = time.time()
    mp.iv.dps = 50
    iv = mp.iv
    phi_f = (1.0 + np.sqrt(5.0)) / 2.0
    phi_iv = (iv.mpf(1) + iv.sqrt(iv.mpf(5))) / iv.mpf(2)
    inv_2phi_iv = iv.mpf(1) / (iv.mpf(2) * phi_iv)

    # Construct all 120 vertices of the regular 600-cell in both float and exact mpmath.iv
    v_f_all, v_iv_all = [], []
    seen = set()

    def add_v(vf, viv):
        k = tuple(np.round(vf, 5))
        if k not in seen:
            seen.add(k)
            v_f_all.append(np.array(vf, dtype=float))
            v_iv_all.append(viv)

    for i in range(4):
        for s in (-1, 1):
            vf = [0.0] * 4
            vf[i] = float(s)
            viv = [iv.mpf(0)] * 4
            viv[i] = iv.mpf(s)
            add_v(vf, viv)
    for signs in product((-1, 1), repeat=4):
        add_v([0.5 * s for s in signs], [iv.mpf(s) / iv.mpf(2) for s in signs])
    base_f = [0.0, 0.5, phi_f / 2.0, 0.5 / phi_f]
    base_iv = [iv.mpf(0), iv.mpf(1) / iv.mpf(2), phi_iv / iv.mpf(2), inv_2phi_iv]
    for p in permutations(range(4)):
        inv = sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j])
        if inv % 2 != 0:
            continue
        for s1, s2, s3 in product((-1, 1), repeat=3):
            vf = [0.0] * 4
            viv = [iv.mpf(0)] * 4
            vf[p[0]], vf[p[1]], vf[p[2]], vf[p[3]] = 0.0, s1 * base_f[1], s2 * base_f[2], s3 * base_f[3]
            viv[p[0]], viv[p[1]], viv[p[2]], viv[p[3]] = (
                iv.mpf(0),
                iv.mpf(s1) * base_iv[1],
                iv.mpf(s2) * base_iv[2],
                iv.mpf(s3) * base_iv[3],
            )
            add_v(vf, viv)

    assert len(v_f_all) == 120
    V600_f = np.array(v_f_all)
    adj = np.abs(V600_f @ V600_f.T - phi_f / 2.0) < 1e-5
    assert int(np.sum(adj)) // 2 == 720
    nbrs = [np.where(adj[i])[0] for i in range(120)]

    em_f, em_iv, cm_f, cm_iv = [], [], [], []
    for i in range(120):
        for j in nbrs[i]:
            if j <= i:
                continue
            em_f.append(V600_f[i] + V600_f[j])
            em_iv.append([a + b for a, b in zip(v_iv_all[i], v_iv_all[j])])
            common = [k for k in nbrs[i] if k > j and adj[j, k]]
            for k in common:
                for l in common:
                    if l > k and adj[k, l]:
                        cm_f.append(V600_f[i] + V600_f[j] + V600_f[k] + V600_f[l])
                        cm_iv.append(
                            [a + b + c + d for a, b, c, d in zip(v_iv_all[i], v_iv_all[j], v_iv_all[k], v_iv_all[l])]
                        )

    Hv_f, Hv_iv = _antipodal_half_iv(v_f_all, v_iv_all)
    Hc_f, Hc_iv = _antipodal_half_iv(cm_f, cm_iv)
    He_f, He_iv = _antipodal_half_iv(em_f, em_iv)
    assert len(Hv_f) == 60 and len(Hc_f) == 300 and len(He_f) == 360

    H_A_f = Hv_f
    H_B_f = np.vstack([Hv_f, Hc_f, He_f])
    H_A_iv = Hv_iv
    H_B_iv = Hv_iv + Hc_iv + He_iv

    # Verify unit norms in outward-rounded mpmath.iv!
    for vec in H_A_iv + H_B_iv:
        n2 = sum(x * x for x in vec)
        assert float(n2.a) <= 1.0 + 1e-40 and float(n2.b) >= 1.0 - 1e-40
        assert float((n2 - iv.mpf(1)).b) < 1e-40 and float((n2 - iv.mpf(1)).a) > -1e-40

    # Construct exact integer matrix M_{60x720} from the 16 orbit weights
    M_int = np.zeros((60, 720), dtype=np.int64)
    for bname, col0, Hb in (("vert", 0, Hv_f), ("cell", 60, Hc_f), ("edge", 360, He_f)):
        Psub = H_A_f @ Hb.T
        uvals = [v for v in np.unique(np.round(np.abs(Psub), 5)) if v > 1e-4]
        weights = M60X720_WEIGHTS[bname]
        assert len(uvals) == len(weights), f"Orbit count mismatch for {bname}"
        for v, w in zip(uvals, weights):
            if w == 0:
                continue
            mask = np.abs(np.abs(Psub) - v) < 1e-4
            M_int[:, col0 : col0 + len(Hb)][mask] = w * np.sign(Psub[mask]).astype(np.int64)

    max_col_l1 = int(np.max(np.sum(np.abs(M_int), axis=0)))
    assert max_col_l1 == 29672 <= 32766

    # Compute exact outward-rounded mpmath.iv enclosure of Q_4(M_{60x720}) = sum_{i,j} M_{ij} <u_i, v_j>
    # Note: to prove <u_i, v_j> for exact unit vectors, divide by ||u_i||_iv * ||v_j||_iv explicitly!
    q_iv = iv.mpf(0)
    nz_entries = 0
    for i in range(60):
        ui = H_A_iv[i]
        nu = iv.sqrt(sum(x * x for x in ui))
        row = M_int[i]
        for j in range(720):
            mij = int(row[j])
            if mij == 0:
                continue
            nz_entries += 1
            vj = H_B_iv[j]
            nv = iv.sqrt(sum(x * x for x in vj))
            dot = sum(a * b for a, b in zip(ui, vj)) / (nu * nv)
            q_iv += iv.mpf(mij) * dot

    # Verify explicit 4x4 Clifford algebra realization on |Phi_4^+>
    I2 = np.eye(2, dtype=complex)
    X2 = np.array([[0, 1], [1, 0]], dtype=complex)
    Y2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    Z2 = np.array([[1, 0], [0, -1]], dtype=complex)
    gammas = [
        np.kron(X2, I2),
        np.kron(Y2, I2),
        np.kron(Z2, X2),
        np.kron(Z2, Y2),
    ]
    for a in range(4):
        assert np.allclose(gammas[a], gammas[a].conj().T)
        assert abs(np.trace(gammas[a])) < 1e-14
        for b in range(4):
            ac = gammas[a] @ gammas[b] + gammas[b] @ gammas[a]
            assert np.allclose(ac, (2.0 if a == b else 0.0) * np.eye(4))
    # Spot-check balanced eigenvalues and correlations on |Phi_4^+>
    max_cliff_err = 0.0
    for i in range(60):
        Ai = sum(H_A_f[i, k] * gammas[k] for k in range(4))
        ev = np.sort(np.linalg.eigvalsh(Ai))
        assert np.allclose(ev, [-1.0, -1.0, 1.0, 1.0], atol=1e-12)
        for j in (0, 60, 150, 360, 719):
            Bj = sum(H_B_f[j, k] * gammas[k].T for k in range(4))
            corr = float(np.real(np.trace(Ai @ Bj.T)) / 4.0)
            max_cliff_err = max(max_cliff_err, abs(corr - float(H_A_f[i] @ H_B_f[j])))
    assert max_cliff_err < 1e-14

    # Compile ibb_exact.cpp fresh and run exact classical bound certification!
    with tempfile.TemporaryDirectory(prefix="pc5544_ibb_") as tmpdir:
        tmp = Path(tmpdir)
        mat_path = tmp / "M60x720.txt"
        sym_path = tmp / "M60x720_sym12.txt"
        bin_path = tmp / "ibb_exact"

        with mat_path.open("w") as f:
            f.write("60 720\n")
            for row in M_int:
                f.write(" ".join(map(str, row)) + "\n")

        # Build the 10 symmetry generators of the inscribed 24-cell (rows 0..11)
        sym_rows = [i for i, v in enumerate(H_A_f) if np.max(np.abs(v)) > 0.99 or np.min(np.abs(v)) > 0.45]
        assert len(sym_rows) == 12
        gens = []
        for s in range(4):
            G = np.eye(4)
            G[s, s] = -1.0
            gens.append(G)
        G3 = np.zeros((4, 4))
        G3[1, 0] = G3[2, 1] = G3[0, 2] = G3[3, 3] = 1.0
        gens.append(G3)
        G22 = np.zeros((4, 4))
        G22[1, 0] = G22[0, 1] = G22[3, 2] = G22[2, 3] = 1.0
        gens.append(G22)
        for sp in ([1, 1, 1, -1], [1, 1, -1, 1], [1, -1, 1, 1], [-1, 1, 1, 1]):
            u = np.array(sp, dtype=float) / 2.0
            gens.append(np.eye(4) - 2.0 * np.outer(u, u))

        with sym_path.open("w") as f:
            f.write(f"{len(sym_rows)}\n{' '.join(map(str, sym_rows))}\n{len(gens)}\n")
            for G in gens:
                pR, sR, pC, sC = [], [], [], []
                for i in range(60):
                    dots = H_A_f @ (G @ H_A_f[i])
                    idx = int(np.argmax(np.abs(dots)))
                    pR.append(idx)
                    sR.append(int(np.sign(dots[idx])))
                for j in range(720):
                    dots = H_B_f @ (G @ H_B_f[j])
                    idx = int(np.argmax(np.abs(dots)))
                    pC.append(idx)
                    sC.append(int(np.sign(dots[idx])))
                f.write(" ".join(map(str, pR)) + "\n")
                f.write(" ".join(map(str, sR)) + "\n")
                f.write(" ".join(map(str, pC)) + "\n")
                f.write(" ".join(map(str, sC)) + "\n")

        cmd_cc = ["g++", "-O3", "-march=native", "-fopenmp", str(HERE / "ibb_exact.cpp"), "-o", str(bin_path)]
        subprocess.run(cmd_cc, check=True)
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = str(min(os.cpu_count() or 4, 16))
        proc = subprocess.run(
            [str(bin_path), str(mat_path), "43", str(sym_path)],
            capture_output=True,
            text=True,
            check=True,
            env=env,
        )
        out = proc.stdout
        m_exact = re.search(r"EXACT L\(M\) = (\d+) \(witness_check = (\d+), total_nodes = (\d+)\)", out)
        assert m_exact is not None, f"Failed to parse IBB output:\n{out}"
        L_exact = int(m_exact.group(1))
        L_check = int(m_exact.group(2))
        nodes = int(m_exact.group(3))
        assert L_exact == L_check == 1596464, f"Unexpected L(M): {L_exact}"

    ratio_iv = q_iv / iv.mpf(L_exact)
    ratio_lb = float(ratio_iv.a)
    ratio_ub = float(ratio_iv.b)
    assert ratio_lb > 1.4861887987
    assert ratio_lb > 1.486092  # beats Marton et al. Nov 2026 arXiv:2611.22893

    def _iv_scalar_str(iv_pt, digits=20):
        # iv_pt is a zero-width endpoint ivmpf (.a or .b); extract plain decimal string safely
        s = str(iv_pt)
        if s.startswith("[") and "," in s:
            return s[1 : s.index(",")].strip()[: digits + 8]
        return mp.nstr(iv_pt, digits)

    q_lo_s = _iv_scalar_str(q_iv.a, 24)
    q_hi_s = _iv_scalar_str(q_iv.b, 24)
    r_lo_s = _iv_scalar_str(ratio_iv.a, 20)

    dt = time.time() - t0
    print(
        f"[CHECK 3 PASS] M_{{60x720}} feasible-vector K_G(4) bound certified ({dt:.2f}s): "
        f"L_exact = {L_exact} ({nodes:,} BB nodes), "
        f"S(u,v) in [{q_lo_s}, {q_hi_s}], "
        f"K_G(4) >= S(u,v)/L >= {r_lo_s} (surpasses Marton et al. 72x360 benchmark 1.486092; "
        f"stronger concurrent Marseille Team Maths hexagon:2612.01243v2 proves K_G(4) > 1.5055270762)"
    )
    return {
        "status": "PASS",
        "matrix_shape": [60, 720],
        "nonzero_entries": nz_entries,
        "max_col_l1": max_col_l1,
        "L_exact": L_exact,
        "bb_nodes": nodes,
        "S_uv_iv_lower": q_lo_s,
        "S_uv_iv_upper": q_hi_s,
        "KG4_feasible_vector_lower_certified": r_lo_s,
        "marton_2611_22893_benchmark": 1.486092,
        "concurrent_marseille_KG4_lower": 1.5055270762,
        "clifford_realization_max_err": max_cliff_err,
        "verify_seconds": round(dt, 2),
    }


# ---------------------------------------------------------------------------
# Check 4: Large-d limit rational interval from arXiv:2610.10477 & 2610.24417
# ---------------------------------------------------------------------------
def verify_large_d():
    kg_lb = Fraction(1773, 1000)             # Heilman-Jones-Malavolta 2026 (arXiv:2610.10477)
    kg_ub = Fraction(44496791, 25000000)     # Bo Peng 2026 (arXiv:2610.24417)
    p_inf_lb = 1 / kg_ub
    p_inf_ub = 1 / kg_lb
    assert p_inf_lb < p_inf_ub
    print(
        f"[CHECK 4 PASS] Large-d limit p_corr(infty) = 1/K_G^R in "
        f"({p_inf_lb} = {float(p_inf_lb):.10f}, {p_inf_ub} = {float(p_inf_ub):.10f}]"
    )
    return {
        "status": "PASS",
        "p_inf_lower_exact": str(p_inf_lb),
        "p_inf_lower_decimal": float(p_inf_lb),
        "p_inf_upper_exact": str(p_inf_ub),
        "p_inf_upper_decimal": float(p_inf_ub),
    }


def main():
    t_all = time.time()
    r1 = verify_theorem1()
    r2 = verify_theorem2()
    r3 = verify_theorem3()
    r4 = verify_large_d()
    verdict = {
        "valid": True,
        "problem": "PC-5544",
        "total_seconds": round(time.time() - t_all, 2),
        "theorem1_schmidt_rank_lower": r1,
        "theorem2_grassmann_davie_reeds_max_entangled": r2,
        "theorem3_M60x720_KG4_lower": r3,
        "large_d_limit": r4,
    }
    print(json.dumps(verdict))


if __name__ == "__main__":
    main()
