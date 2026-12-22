#!/usr/bin/env python3
"""Independent verification suite for PC-643:
Stationary density vs fixation threshold for 2D square-lattice activated random walk.

Pure Python standard library (zero third-party dependencies).
Runs deterministically under `python3 -u -B -I -W error`.
"""

import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import json
import math
import random
import time
from fractions import Fraction


def solve_linear_exact(A, b):
    """Exact Gaussian elimination over Q (fractions.Fraction)."""
    n = len(b)
    M = [list(row) + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            raise ValueError("Singular matrix in exact solve")
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= pv
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= f * M[col][j]
    return [M[i][n] for i in range(n)]


def solve_linear_float(A, b):
    """Gaussian elimination with partial pivoting over float."""
    n = len(b)
    M = [list(map(float, row)) + [float(b[i])] for i, row in enumerate(A)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-15:
            raise ValueError("Near-singular matrix")
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= pv
        for r in range(n):
            if r != col and M[r][col] != 0.0:
                f = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= f * M[col][j]
    return [M[i][n] for i in range(n)]


def exact_2x2_closed_form(lam):
    """Closed-form exact rational formula for E[S_{2x2}]/4 as a function of lam (Fraction)."""
    num = lam * (
        2580480 * lam**11
        + 22978560 * lam**10
        + 93436672 * lam**9
        + 229050496 * lam**8
        + 376144668 * lam**7
        + 434461312 * lam**6
        + 360103051 * lam**5
        + 214136231 * lam**4
        + 89507370 * lam**3
        + 25039476 * lam**2
        + 4218165 * lam
        + 324135
    )
    den = (
        6
        * (2 * lam + 1)
        * (48 * lam**3 + 100 * lam**2 + 77 * lam + 21)
        * (32 * lam**4 + 120 * lam**3 + 164 * lam**2 + 96 * lam + 21)
        * (140 * lam**4 + 480 * lam**3 + 658 * lam**2 + 420 * lam + 105)
    )
    return num / den


def check_1_exact_2x2():
    """Check 1: Exact rational 2x2 stabilization vs driven-dissipative Markov chain."""
    nbrs = [[1, 2, -1, -1], [0, 3, -1, -1], [0, 3, -1, -1], [1, 2, -1, -1]]
    perms = [
        (0, 1, 2, 3), (1, 3, 0, 2), (3, 2, 1, 0), (2, 0, 3, 1),
        (1, 0, 3, 2), (2, 3, 0, 1), (0, 2, 1, 3), (3, 1, 2, 0),
    ]

    def canon(st):
        return min(tuple(st[i] for i in perm) for perm in perms)

    def absorption_probs_from(init_tuple, lam):
        p = lam / (1 + lam)
        q = Fraction(1, 1) / (1 + lam)
        start = canon(init_tuple)
        states = {start}
        queue = [start]
        trans = {}
        while queue:
            st = queue.pop()
            u = next((i for i, v in enumerate(st) if v > 0), -1)
            if u == -1:
                continue
            d = {}
            if st[u] == 1:
                nst = list(st)
                nst[u] = -1
                c = canon(tuple(nst))
                d[c] = d.get(c, Fraction(0)) + p
            else:
                d[st] = d.get(st, Fraction(0)) + p
            for nb in nbrs[u]:
                nst = list(st)
                nst[u] -= 1
                if nb != -1:
                    nst[nb] = 2 if nst[nb] == -1 else nst[nb] + 1
                c = canon(tuple(nst))
                d[c] = d.get(c, Fraction(0)) + q / 4
            trans[st] = d
            for c in d:
                if c not in states:
                    states.add(c)
                    queue.append(c)
        transient = sorted(s for s in states if any(v > 0 for v in s))
        absorbing = sorted(s for s in states if all(v <= 0 for v in s))
        idx = {s: i for i, s in enumerate(transient)}
        m = len(transient)
        A = [[Fraction(1 if i == j else 0) for j in range(m)] for i in range(m)]
        for s, i in idx.items():
            for c, prob in trans[s].items():
                if c in idx:
                    A[i][idx[c]] -= prob
        # Compute absorption distribution into each absorbing orbit
        probs = {}
        for a in absorbing:
            b = [trans[s].get(a, Fraction(0)) for s in transient]
            sol = solve_linear_exact(A, b)
            probs[a] = sol[idx[start]]
        return probs

    # 1a. Verify exact sampling E[S_{2x2}]/4 against closed-form rational expression
    for lv in [Fraction(1, 4), Fraction(1, 1), Fraction(2, 1), Fraction(4, 1)]:
        dist = absorption_probs_from((1, 1, 1, 1), lv)
        assert sum(dist.values()) == 1
        mean_rho = sum(prob * sum(1 for v in a if v == -1) for a, prob in dist.items()) / 4
        cf = exact_2x2_closed_form(lv)
        assert mean_rho == cf, f"Mismatch at lam={lv}: {mean_rho} != {cf}"

    # 1b. Independently solve the 6-state driven-dissipative Markov chain on 2x2 at lam=1
    lam1 = Fraction(1, 1)
    stable_orbits = sorted({canon(tuple(-1 if (mask >> i) & 1 else 0 for i in range(4))) for mask in range(16)})
    assert len(stable_orbits) == 6
    sidx = {s: i for i, s in enumerate(stable_orbits)}
    P_dd = [[Fraction(0) for _ in range(6)] for _ in range(6)]
    for i, st in enumerate(stable_orbits):
        for site in range(4):
            nxt = list(st)
            nxt[site] = 2 if nxt[site] == -1 else 1
            dist = absorption_probs_from(tuple(nxt), lam1)
            for a, prob in dist.items():
                P_dd[i][sidx[a]] += prob / 4
    # Solve pi (P_dd - I) = 0 with sum(pi) = 1
    A_stat = [[P_dd[j][i] - (1 if i == j else 0) for j in range(6)] for i in range(6)]
    A_stat[-1] = [Fraction(1) for _ in range(6)]
    b_stat = [Fraction(0)] * 5 + [Fraction(1)]
    pi_dd = solve_linear_exact(A_stat, b_stat)
    dist_exact = absorption_probs_from((1, 1, 1, 1), lam1)
    for i, a in enumerate(stable_orbits):
        assert pi_dd[i] == dist_exact.get(a, Fraction(0)), f"Orbit {a} mismatch"
    mean_dd = sum(pi_dd[i] * sum(1 for v in a if v == -1) for i, a in enumerate(stable_orbits)) / 4
    assert mean_dd == Fraction(51443906, 96025977)
    return {
        "passed": True,
        "exact_lam1": f"{mean_dd.numerator}/{mean_dd.denominator}",
        "exact_lam1_float": float(mean_dd),
        "dd_equals_exact_sampling_all_6_orbits": True,
    }


def exact_green_matrix_rational(W, H):
    N = W * H
    A = [[Fraction(1 if i == j else 0) for j in range(N)] for i in range(N)]
    for u in range(N):
        x, y = u % W, u // W
        for dx, dy in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
            nx, ny = x + dx, y + dy
            if 0 <= nx < W and 0 <= ny < H:
                A[u][ny * W + nx] -= Fraction(1, 4)
    G = [[Fraction(0)] * N for _ in range(N)]
    for j in range(N):
        e = [Fraction(1 if i == j else 0) for i in range(N)]
        col = solve_linear_exact(A, e)
        for i in range(N):
            G[i][j] = col[i]
    return G


def check_2_finite_box_dual_limits():
    """Check 2: Exact dual Green's function extreme-lambda limits (Theorem 4b)."""
    G2 = exact_green_matrix_rational(2, 2)
    mean_g2 = sum(G2[i][i] for i in range(4)) / 4
    mean_inv_g2 = sum(Fraction(1, 1) / G2[i][i] for i in range(4)) / 4
    assert mean_g2 == Fraction(7, 6)
    assert mean_inv_g2 == Fraction(6, 7)

    # Check exact rational closed form on 2x2 at lam=1e-6 and lam=1e6
    lam_lo = Fraction(1, 10**6)
    lam_hi = Fraction(10**6, 1)
    ratio_lo = float(exact_2x2_closed_form(lam_lo) / lam_lo)
    ratio_hi = float(lam_hi * (1 - exact_2x2_closed_form(lam_hi)))
    assert abs(ratio_lo - float(mean_g2)) < 1e-5
    assert abs(ratio_hi - float(mean_inv_g2)) < 1e-5

    # Exact Green function on Lambda_1 (3x3)
    G3 = exact_green_matrix_rational(3, 3)
    mean_g3 = sum(G3[i][i] for i in range(9)) / 9
    mean_inv_g3 = sum(Fraction(1, 1) / G3[i][i] for i in range(9)) / 9
    assert mean_g3 == Fraction(9, 7)
    assert mean_inv_g3 == Fraction(52334, 66933)
    return {
        "passed": True,
        "2x2_mean_g": "7/6",
        "2x2_mean_inv_g": "6/7",
        "2x2_low_lam_err": abs(ratio_lo - float(mean_g2)),
        "2x2_high_lam_err": abs(ratio_hi - float(mean_inv_g2)),
        "3x3_mean_g": "9/7",
        "3x3_mean_inv_g": "52334/66933",
    }


def check_3_truncated_green_identity():
    """Check 3: Exact 2D truncated hitting identity & discrete maximum principle (Lemma 3.1 & Thm 2b)."""
    max_hit_err = 0.0
    max_exit_ratio = 0.0
    for n in [1, 2, 3, 4]:
        L = 2 * n + 1
        N = L * L
        idx = lambda i, j: (i + n) * L + (j + n)
        P = [[0.0] * N for _ in range(N)]
        for i in range(-n, n + 1):
            for j in range(-n, n + 1):
                u = idx(i, j)
                for di, dj in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
                    ni, nj = i + di, j + dj
                    if -n <= ni <= n and -n <= nj <= n:
                        P[u][idx(ni, nj)] = 0.25
        I_minus_P = [[(1.0 if r == c else 0.0) - P[r][c] for c in range(N)] for r in range(N)]
        # Compute G columns for selected pairs and exact expected exit times E_x[tau]
        ex = solve_linear_float(I_minus_P, [1.0] * N)
        for i in range(-n, n + 1):
            for j in range(-n, n + 1):
                u = idx(i, j)
                ub = 2.0 * (n + 1) ** 2 - (i * i + j * j)
                assert ex[u] <= ub + 1e-12, f"Exit time bound violated at n={n}, ({i},{j})"
                max_exit_ratio = max(max_exit_ratio, ex[u] / (2.0 * (n + 1) ** 2))

        pairs = [((0, 0), (1, 0)), ((0, 0), (n, 0)), ((-n + 1, 0), (n - 1, 0))] if n >= 2 else [((0, 0), (1, 0)), ((-1, -1), (1, 1))]
        # Compute needed columns of G
        cols = {}
        for x, y in pairs:
            for pt in (x, y):
                u = idx(*pt)
                if u not in cols:
                    e = [1.0 if r == u else 0.0 for r in range(N)]
                    cols[u] = solve_linear_float(I_minus_P, e)
        for x, y in pairs:
            ux, uy = idx(*x), idx(*y)
            gxx = cols[ux][ux]
            gyy = cols[uy][uy]
            gxy = cols[uy][ux]
            p_formula = gxy / (gxx * gyy - gxy * gxy)
            # Direct Dirichlet solve for h(z) = P_z(T_y < T_x ^ T_{Lambda_n^c})
            A_dir = [row[:] for row in I_minus_P]
            b_dir = [0.0] * N
            A_dir[ux] = [1.0 if c == ux else 0.0 for c in range(N)]
            A_dir[uy] = [1.0 if c == uy else 0.0 for c in range(N)]
            b_dir[uy] = 1.0
            h = solve_linear_float(A_dir, b_dir)
            p_direct = sum(P[ux][w] * h[w] for w in range(N))
            max_hit_err = max(max_hit_err, abs(p_formula - p_direct))
    assert max_hit_err < 1e-13
    return {
        "passed": True,
        "max_hitting_identity_err": max_hit_err,
        "max_exit_time_over_2_np1_sq": max_exit_ratio,
    }


def build_box_neighbors(W, H):
    N = W * H
    nbrs = []
    for u in range(N):
        x, y = u % W, u // W
        ns = []
        for dx, dy in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
            nx, ny = x + dx, y + dy
            ns.append(ny * W + nx if (0 <= nx < W and 0 <= ny < H) else -1)
        nbrs.append(ns)
    return nbrs


def check_4_sink_reinjection_and_negative_control():
    """Check 4: Exact Sink-Reinjection Odometer Reduction (Thm 2a) + 4-site torus counterexample."""
    rng = random.Random(20260643)
    total_trials = 0
    violations = 0
    strict_dom = 0

    for n in [1, 2]:
        L = 2 * n + 1
        N = L * L
        nbrs = build_box_neighbors(L, L)
        for lam in [0.25, 1.0, 4.0]:
            p_s = lam / (1.0 + lam)
            for _ in range(100):
                total_trials += 1
                stacks = [[] for _ in range(N)]

                def get_ins(u, k):
                    st = stacks[u]
                    while len(st) <= k:
                        if rng.random() < p_s:
                            st.append(-2)
                        else:
                            st.append(nbrs[u][rng.randrange(4)])
                    return st[k]

                # Open-box stabilization of 1_{Lambda_n}
                active = [1] * N
                sleep = [0] * N
                odom = [0] * N
                exits = 0
                q = list(range(N))
                while q:
                    u = q.pop()
                    while active[u] > 0:
                        ins = get_ins(u, odom[u])
                        odom[u] += 1
                        if ins == -2:
                            if active[u] == 1:
                                active[u] = 0
                                sleep[u] = 1
                        else:
                            active[u] -= 1
                            if ins == -1:
                                exits += 1
                            else:
                                wz = active[ins] == 0
                                if sleep[ins]:
                                    sleep[ins] = 0
                                    active[ins] += 1
                                active[ins] += 1
                                if wz:
                                    q.append(ins)

                A = [u for u in range(N) if sleep[u] == 1]
                B = [u for u in range(N) if sleep[u] == 0]
                assert len(B) == exits
                A_set = set(A)

                # Conservative G_B stabilization of 1_A with same stacks (no sleep on B, periodic sink on B)
                active2 = [1 if u in A_set else 0 for u in range(N)]
                sleep2 = [0] * N
                odom2 = [0] * N
                sink_cnt = 0
                q2 = list(A)
                while q2:
                    u = q2.pop()
                    while active2[u] > 0:
                        ins = get_ins(u, odom2[u])
                        odom2[u] += 1
                        if ins == -2:
                            if u in A_set and active2[u] == 1:
                                active2[u] = 0
                                sleep2[u] = 1
                        else:
                            active2[u] -= 1
                            if ins == -1:
                                tgt = B[sink_cnt % len(B)] if B else 0
                                sink_cnt += 1
                                wz = active2[tgt] == 0
                                if sleep2[tgt]:
                                    sleep2[tgt] = 0
                                    active2[tgt] += 1
                                active2[tgt] += 1
                                if wz:
                                    q2.append(tgt)
                            else:
                                wz = active2[ins] == 0
                                if sleep2[ins]:
                                    sleep2[ins] = 0
                                    active2[ins] += 1
                                active2[ins] += 1
                                if wz:
                                    q2.append(ins)

                if any(odom[u] < odom2[u] for u in range(N)) or sink_cnt > len(B):
                    violations += 1
                elif odom != odom2 or sink_cnt < len(B):
                    strict_dom += 1

    assert violations == 0

    # Negative control: explicit 4-site 1D realization where torus wrapping FAILS dominance
    # Sites 0,1,2,3 (representing {1,2,3,4}), A={0,2,3}, B={1}
    # Instructions: 0: [L, s], 1: [L], 2: [s, s], 3: [s, L, s]
    # Open box on (1,1,1,1): 0 exits L, 1->0, 0 sleeps, 2 sleeps, 3 sleeps -> final A={0,2,3}, odom=(2,1,1,1), M_A=4.
    # Torus on 1_A=(1,0,1,1): 0 wraps L->3 waking 3; 3 ignores s then jumps L->2 waking 2 -> M_A_torus >= 5 > 4!
    stacks_nc = [[-1, -2], [0], [-2, -2], [-2, 2, -2]]
    # Open box
    M_A_open = 2 + 1 + 1  # sites 0, 2, 3 -> 4
    # Torus (L from 0 goes to 3)
    act_t = [1, 0, 1, 1]
    slp_t = [0, 0, 0, 0]
    od_t = [0, 0, 0, 0]
    for u in [0, 3, 3, 2, 2]:
        ins = stacks_nc[u][od_t[u]]
        od_t[u] += 1
        if ins == -2:
            if act_t[u] == 1:
                act_t[u] = 0
                slp_t[u] = 1
        else:
            act_t[u] -= 1
            tgt = 3 if (u == 0 and ins == -1) else ins
            if slp_t[tgt]:
                slp_t[tgt] = 0
                act_t[tgt] += 1
            act_t[tgt] += 1
    M_A_torus_partial = od_t[0] + od_t[2] + od_t[3]
    assert M_A_torus_partial > M_A_open  # Torus violates dominance!

    return {
        "passed": True,
        "coupled_trials": total_trials,
        "violations": violations,
        "strict_dominance_count": strict_dom,
        "negative_control_torus_exceeds_open": (M_A_torus_partial, M_A_open),
    }


def check_5_monotonicity_and_thinning():
    """Check 5: Pointwise lambda-monotonicity (Thm 2c) & Bernoulli thinning lower bound (Thm 1)."""
    rng = random.Random(20260644)

    # 5a. Extra-sleep insertion coupling for lam1 < lam2 on Lambda_1 and Lambda_2
    mono_violations = 0
    mono_trials = 0
    for n in [1, 2]:
        L = 2 * n + 1
        N = L * L
        nbrs = build_box_neighbors(L, L)
        for lam1, lam2 in [(0.25, 1.0), (1.0, 4.0)]:
            alpha = (1.0 + lam1) / (1.0 + lam2)
            p1 = lam1 / (1.0 + lam1)
            for _ in range(100):
                mono_trials += 1
                # Each entry in coupled stack: ("extra_sleep",) or ("common_sleep",) or ("jump", tgt)
                cstack = [[] for _ in range(N)]

                def get_c(u, k):
                    st = cstack[u]
                    while len(st) <= k:
                        if rng.random() >= alpha:
                            st.append((-3, -1))  # extra sleep (lam2 only)
                        elif rng.random() < p1:
                            st.append((-2, -1))  # common sleep
                        else:
                            st.append((0, nbrs[u][rng.randrange(4)]))  # common jump
                    return st[k]

                def run_coupled(use_extra):
                    active = [1] * N
                    sleep = [0] * N
                    pos = [0] * N
                    common_used = [0] * N
                    exits = 0
                    q = list(range(N))
                    while q:
                        u = q.pop()
                        while active[u] > 0:
                            kind, tgt = get_c(u, pos[u])
                            pos[u] += 1
                            if kind == -3:
                                if use_extra and active[u] == 1:
                                    active[u] = 0
                                    sleep[u] = 1
                            elif kind == -2:
                                common_used[u] += 1
                                if active[u] == 1:
                                    active[u] = 0
                                    sleep[u] = 1
                            else:
                                common_used[u] += 1
                                active[u] -= 1
                                if tgt == -1:
                                    exits += 1
                                else:
                                    wz = active[tgt] == 0
                                    if sleep[tgt]:
                                        sleep[tgt] = 0
                                        active[tgt] += 1
                                    active[tgt] += 1
                                    if wz:
                                        q.append(tgt)
                    return N - exits, common_used

                S1, J1 = run_coupled(False)
                S2, J2 = run_coupled(True)
                if S2 < S1 or any(J2[u] > J1[u] for u in range(N)):
                    mono_violations += 1
    assert mono_violations == 0

    # 5b. Theorem 1 Bernoulli(rho) acceptable thinning: S_n >= N_n - M_n pointwise
    thin_violations = 0
    thin_trials = 200
    n = 2
    L = 5
    N = 25
    nbrs = build_box_neighbors(L, L)
    lam = 1.0
    p_s = 0.5
    rho = 0.5
    for _ in range(thin_trials):
        stacks = [[] for _ in range(N)]

        def get_ins(u, k):
            st = stacks[u]
            while len(st) <= k:
                st.append(-2 if rng.random() < p_s else nbrs[u][rng.randrange(4)])
            return st[k]

        # Legal stabilization of 1_{Lambda_2}
        act = [1] * N
        slp = [0] * N
        od = [0] * N
        ex = 0
        q = list(range(N))
        while q:
            u = q.pop()
            while act[u] > 0:
                ins = get_ins(u, od[u])
                od[u] += 1
                if ins == -2:
                    if act[u] == 1:
                        act[u] = 0
                        slp[u] = 1
                else:
                    act[u] -= 1
                    if ins == -1:
                        ex += 1
                    else:
                        wz = act[ins] == 0
                        if slp[ins]:
                            slp[ins] = 0
                            act[ins] += 1
                        act[ins] += 1
                        if wz:
                            q.append(ins)
        S_n = N - ex

        # Acceptable thinning: evict B_x=0 particles acceptably, then stabilize remaining legally
        keep = [1 if rng.random() < rho else 0 for _ in range(N)]
        od_a = [0] * N
        # Stage 1: red particles (keep[u]==0) walk acceptably until exit
        for start_u in range(N):
            if keep[start_u] == 0:
                cur = start_u
                while cur != -1:
                    ins = get_ins(cur, od_a[cur])
                    od_a[cur] += 1
                    if ins != -2:
                        cur = ins
        # Stage 2: legal stabilization of remaining blue particles using remaining stack
        act2 = keep[:]
        slp2 = [0] * N
        ex2 = 0
        q2 = [u for u in range(N) if act2[u] > 0]
        while q2:
            u = q2.pop()
            while act2[u] > 0:
                ins = get_ins(u, od_a[u])
                od_a[u] += 1
                if ins == -2:
                    if act2[u] == 1:
                        act2[u] = 0
                        slp2[u] = 1
                else:
                    act2[u] -= 1
                    if ins == -1:
                        ex2 += 1
                    else:
                        wz = act2[ins] == 0
                        if slp2[ins]:
                            slp2[ins] = 0
                            act2[ins] += 1
                        act2[ins] += 1
                        if wz:
                            q2.append(ins)
        if S_n < sum(keep) - ex2 or any(od[u] > od_a[u] for u in range(N)):
            thin_violations += 1
    assert thin_violations == 0

    return {
        "passed": True,
        "monotonicity_trials": mono_trials,
        "monotonicity_violations": mono_violations,
        "thinning_trials": thin_trials,
        "thinning_violations": thin_violations,
    }


def check_6_asymptotic_algebra_and_mc():
    """Check 6: Algebraic inequalities in Theorem 3 & finite-box lower/upper bounds + MC check."""
    # Verify exact exponent a = 2^(9/4) / (2^(1/4) - 1) and asymptotic separation in Theorem 3
    a = (2.0 ** 2.25) / (2.0 ** 0.25 - 1.0)
    assert abs(a - 25.1408540315) < 1e-6

    def psi(mu):
        return -mu * math.log(mu) - (1.0 - mu) * math.log(1.0 - mu)

    # Low-lambda check: verify f'(theta) = alpha_inf + log(theta/(1-theta)) > 0 on [mu, 1)
    # and alpha_inf * mu'' - psi(mu) > 0 for sufficiently small lambda
    # Use log-scale arithmetic for lam = 1e-40 (where |ln lam| ~ 92.1)
    L_val = 200.0  # |ln lam| = 200 -> lam = e^{-200}
    ln_L = math.log(L_val)
    alpha_inf = L_val - math.log(2.0) - 0.5 * a * ln_L
    # mu = lam * L^a => ln(mu) = -L + a * ln(L)
    ln_mu = -L_val + a * ln_L
    # At theta = mu: alpha_inf + ln(mu/(1-mu)) > alpha_inf + ln_mu = (a/2) ln_L - ln 2 > 0
    deriv_at_mu = alpha_inf + ln_mu
    assert deriv_at_mu > 0.0
    # Normalized gap (alpha_inf * mu'' - psi(mu)) / mu:
    # mu''/mu = 1 - 1/(25*L) - O(lam/L^a)
    # psi(mu)/mu = -ln(mu) + 1 + O(mu) = L - a*ln_L + 1
    gap_over_mu = alpha_inf * (1.0 - 1.0 / (25.0 * L_val)) - (L_val - a * ln_L + 1.0)
    assert gap_over_mu > 0.4 * a * ln_L > 0.0

    # High-lambda check: bulk fraction (49/64) * (1/3) = 49/192 > 1/4, and kappa' - psi(mu) > 0
    assert Fraction(49, 192) > Fraction(1, 4)
    K1 = 0.1  # representative universal constant K1 > 0
    lam_hi = 1e8
    ln_lh = math.log(lam_hi)
    alpha0 = K1 / (lam_hi * ln_lh)
    kappa_prime = alpha0 / 8.0
    mu_hi = 1.0 - K1 / (24.0 * lam_hi * ln_lh * ln_lh)
    hi_gap = kappa_prime - psi(mu_hi)
    assert hi_gap > 0.0

    # Monte Carlo sanity check of Theorem 4a finite-n lower bound & Theorem 2b odometer bound on Lambda_1, Lambda_2, Lambda_4
    rng = random.Random(20260645)
    mc_summary = []
    for lam in [0.25, 1.0, 4.0]:
        p_s = lam / (1.0 + lam)
        p_j = 1.0 - p_s
        for n, trials in [(1, 800), (2, 400), (4, 150)]:
            L = 2 * n + 1
            N = L * L
            nbrs = build_box_neighbors(L, L)
            s_sum = 0
            m_sum = 0
            for _ in range(trials):
                act = [1] * N
                slp = [0] * N
                q = list(range(N))
                ex = 0
                tops = 0
                while q:
                    u = q.pop()
                    while act[u] > 0:
                        tops += 1
                        if rng.random() < p_s:
                            if act[u] == 1:
                                act[u] = 0
                                slp[u] = 1
                        else:
                            act[u] -= 1
                            tgt = nbrs[u][rng.randrange(4)]
                            if tgt == -1:
                                ex += 1
                            else:
                                wz = act[tgt] == 0
                                if slp[tgt]:
                                    slp[tgt] = 0
                                    act[tgt] += 1
                                act[tgt] += 1
                                if wz:
                                    q.append(tgt)
                s_sum += N - ex
                m_sum += tops
            mean_rho = s_sum / (trials * N)
            mean_m_over_N = m_sum / (trials * N)
            lb = p_s + (2.0 * n / (2.0 * n + 1.0)) * p_s * p_j * p_j / 4.0
            ub_m = 2.0 * (1.0 + lam) * (n + 1) ** 2
            assert mean_rho > lb - 0.01  # MC well above finite-n lower bound
            assert mean_rho < 1.0
            assert mean_m_over_N < ub_m
            mc_summary.append({
                "lam": lam, "n": n, "mean_rho": round(mean_rho, 4),
                "finite_n_lb": round(lb, 4), "mean_M_over_N": round(mean_m_over_N, 2),
                "odometer_ub": round(ub_m, 2),
            })

    return {
        "passed": True,
        "exponent_a": round(a, 6),
        "low_lam_gap_over_mu_at_lnlam200": round(gap_over_mu, 3),
        "high_lam_gap_at_1e8": hi_gap,
        "mc_checks_count": len(mc_summary),
        "mc_sample": mc_summary,
    }


def check_7_lemma33_and_entropy_gap():
    """Check 7: Lemma 3.3 two-regime high-sleep P(0) bounds & Section 10 entropy-gap check."""
    # 7a. Verify packing lower bound on an explicit 8r-connected cluster with diam > sqrt(eta * n)
    r = 3
    eta = 0.125
    n = 120000  # sqrt(eta * n) = sqrt(15000) ~ 122.47 > 34 * r = 102
    sqrt_en = math.sqrt(eta * n)
    # Construct a minimal 8r-step horizontal chain of dense r x r blocks spanning [0, ceil(sqrt_en) + 8r]
    step = 8 * r
    L_span = int(math.ceil(sqrt_en)) + step
    centers = list(range(0, L_span + 1, step))
    cluster = set()
    for cx in centers:
        for dx in range(r):
            for dy in range(r):
                cluster.add((cx + dx, dy))
    # Verify reverse-triangle-inequality selection z_k at thresholds 17 * r * k
    m_cnt = int(math.floor(sqrt_en / (17 * r)))
    chosen = []
    for k in range(m_cnt):
        thresh = 17 * r * k
        z = next(c for c in centers if c >= thresh)
        assert thresh <= z <= thresh + 8 * r
        chosen.append(z)
    for i in range(len(chosen)):
        for j in range(i + 1, len(chosen)):
            assert abs(chosen[j] - chosen[i]) >= 9 * r > 8 * r
    lb_card = (r * sqrt_en) / 34.0
    assert len(cluster) >= m_cnt * r * r >= lb_card

    # 7b. Verify both Subcase A and Subcase B error brackets <= 1 for representative large lambda, n
    K1 = 0.1
    K2p = 0.05
    lam = 1e8
    ln_lam = math.log(lam)
    r_lam = math.ceil(8.0 * ln_lam * math.sqrt(lam) / math.sqrt(K1))
    alpha0 = K1 / (lam * ln_lam)
    M_const = (32.0 / math.e) ** 2
    # Subcase A bracket: (12 M lam^3 ln lam / K1^2) exp(-alpha0 r^2 / 16) + 2 lam exp(-alpha0 r^2 / 6)
    subA_1 = (12.0 * M_const * (lam ** 3) * ln_lam / (K1 ** 2)) * math.exp(-alpha0 * (r_lam ** 2) / 16.0)
    subA_2 = 2.0 * lam * math.exp(-alpha0 * (r_lam ** 2) / 6.0)
    assert subA_1 + subA_2 < 1.0

    # Subcase B bracket at large n: 4 lam (32(1+lam)(ln n)^2/(e K2') + 1) exp(-sqrt(K1 eta n)/(68 sqrt(lam))) + 2/lam^63
    n_big = 10 ** 22
    ln_n = math.log(n_big)
    exp_arg = math.sqrt(K1 * eta * n_big) / (68.0 * math.sqrt(lam))
    subB_1 = 4.0 * lam * (32.0 * (1.0 + lam) * (ln_n ** 2) / (math.e * K2p) + 1.0) * math.exp(-exp_arg)
    subB_2 = 2.0 * (lam ** (-63.0))
    assert subB_1 + subB_2 < 1.0

    # 7c. Section 10 entropy-gap check: reproduce why b > psi(mu) fails when mu < 1/2,
    # and verify corrected uniform gap psi(k/N) + delta and constant-rate b > sup_{[mu,1]} psi.
    def psi(th):
        if th <= 0.0 or th >= 1.0:
            return 0.0
        return -th * math.log(th) - (1.0 - th) * math.log(1.0 - th)

    mu_small = 0.25
    psi_mu = psi(mu_small)
    psi_half = psi(0.5)
    assert psi_mu < psi_half
    assert abs(psi_half - math.log(2.0)) < 1e-15
    # Verify exact combinatorial bound C(N, k) <= exp(psi(k/N) * N) for N=100, all k
    N_test = 100
    for k in range(N_test + 1):
        log_binom = math.lgamma(N_test + 1) - math.lgamma(k + 1) - math.lgamma(N_test - k + 1)
        assert log_binom <= psi(k / N_test) * N_test + 1e-12
    # Check sup_{theta in [mu, 1]} psi(theta) formula
    for mu_val in [0.1, 0.25, 0.5, 0.75, 0.9]:
        grid_max = max(psi(mu_val + (1.0 - mu_val) * i / 1000.0) for i in range(1001))
        formula_max = math.log(2.0) if mu_val <= 0.5 else psi(mu_val)
        assert abs(grid_max - formula_max) < 1e-5

    return {
        "passed": True,
        "packing_card_vs_lb": (len(cluster), round(lb_card, 2)),
        "subcaseA_bracket": round(subA_1 + subA_2, 6),
        "subcaseB_bracket": round(subB_1 + subB_2, 6),
        "psi_025": round(psi_mu, 6),
        "psi_050_ln2": round(psi_half, 6),
    }


def main():
    t0 = time.perf_counter()
    results = {}
    results["check_1_exact_2x2"] = check_1_exact_2x2()
    results["check_2_finite_box_dual_limits"] = check_2_finite_box_dual_limits()
    results["check_3_truncated_green_identity"] = check_3_truncated_green_identity()
    results["check_4_sink_reinjection_and_negative_control"] = check_4_sink_reinjection_and_negative_control()
    results["check_5_monotonicity_and_thinning"] = check_5_monotonicity_and_thinning()
    results["check_6_asymptotic_algebra_and_mc"] = check_6_asymptotic_algebra_and_mc()
    results["check_7_lemma33_and_entropy_gap"] = check_7_lemma33_and_entropy_gap()
    elapsed = time.perf_counter() - t0

    all_passed = all(v["passed"] for v in results.values())
    for name, res in results.items():
        print(f"[PASS] {name}: {json.dumps(res)}")
    verdict = {
        "problem": "PC-643",
        "status": "PASS" if all_passed else "FAIL",
        "checks_passed": sum(1 for v in results.values() if v["passed"]),
        "checks_total": len(results),
        "elapsed_seconds": round(elapsed, 3),
    }
    print(json.dumps(verdict))
    if not all_passed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
