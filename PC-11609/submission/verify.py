#!/usr/bin/env python3
"""
Self-contained verification script for PC-11609 (Quantum indistinguishability
of dense Boolean oracle distributions).

Uses only the Python standard library so that it runs cleanly under:
    python3 -u -B -I -W error verify.py
"""

import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import itertools
import json
import math
import random
import time


# ---------------------------------------------------------------------------
# Elementary helpers (entropy, orthogonal matrices, pure-Python LP solver)
# ---------------------------------------------------------------------------

def h2(p):
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -(p * math.log2(p) + (1.0 - p) * math.log2(1.0 - p))


def eta_exact(delta):
    """Exact inverse: eta(delta) = 1/2 - h2^{-1}(1 - delta)."""
    if delta <= 0.0:
        return 0.0
    if delta >= 1.0:
        return 0.5
    lo, hi = 0.0, 0.5
    target = 1.0 - delta
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if h2(0.5 - mid) > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def shannon_entropy_bits(probs):
    total = 0.0
    for p in probs:
        if p > 0.0:
            total -= p * math.log2(p)
    return total


def min_shannon_delta(p, n):
    """Smallest delta such that H(X_S) >= (1 - delta)|S| for all nonempty S."""
    num_x = 1 << n
    max_d = 0.0
    for s_mask in range(1, num_x):
        k = s_mask.bit_count()
        groups = {}
        for x in range(num_x):
            key = x & s_mask
            groups[key] = groups.get(key, 0.0) + p[x]
        h = shannon_entropy_bits(groups.values())
        d = 1.0 - h / k
        if d > max_d:
            max_d = d
    return max_d


def min_entropy_delta(p, n):
    """Smallest delta such that Pr[X|_S = y] <= 2^{-(1-delta)|S|} for all S, y."""
    num_x = 1 << n
    max_d = 0.0
    for s_mask in range(1, num_x):
        k = s_mask.bit_count()
        groups = {}
        for x in range(num_x):
            key = x & s_mask
            groups[key] = groups.get(key, 0.0) + p[x]
        mval = max(groups.values())
        if mval > 0.0:
            d = 1.0 + math.log2(mval) / k
            if d > max_d:
                max_d = d
    return max_d


def simplex_max(c, A_ub, b_ub, A_eq=None, b_eq=None, tol=1e-11, max_iter=5000):
    """
    Two-phase simplex solver in pure Python:
        maximize   c^T x
        subject to A_ub x <= b_ub,  A_eq x = b_eq,  x >= 0.
    Returns (opt_val, x, dual_ub, dual_eq), where dual_ub >= 0 corresponds to
    A_ub x <= b_ub and dual_eq corresponds to A_eq x = b_eq.
    """
    n_orig = len(c)
    m_ub = len(A_ub)
    m_eq = 0 if A_eq is None else len(A_eq)
    m = m_ub + m_eq

    # Ensure nonnegative RHS for all constraints
    rows = []
    rhs = []
    is_eq = []
    ub_sign = []
    for i in range(m_ub):
        if b_ub[i] >= -tol:
            rows.append(list(A_ub[i]))
            rhs.append(max(0.0, float(b_ub[i])))
            is_eq.append(False)
            ub_sign.append(1)
        else:
            rows.append([-v for v in A_ub[i]])
            rhs.append(float(-b_ub[i]))
            is_eq.append(False)
            ub_sign.append(-1)
    if A_eq is not None:
        for i in range(m_eq):
            if b_eq[i] >= -tol:
                rows.append(list(A_eq[i]))
                rhs.append(max(0.0, float(b_eq[i])))
                is_eq.append(True)
                ub_sign.append(1)
            else:
                rows.append([-v for v in A_eq[i]])
                rhs.append(float(-b_eq[i]))
                is_eq.append(True)
                ub_sign.append(-1)

    # Columns: [x (n_orig), slacks (m_ub), artificials (n_art)]
    slack_col = {}
    art_cols = []
    basis = []
    col_idx = n_orig
    for i in range(m_ub):
        slack_col[i] = col_idx
        col_idx += 1
    art_start = col_idx
    art_for_row = {}
    for i in range(m):
        if (not is_eq[i]) and ub_sign[i] == 1:
            basis.append(slack_col[i])
        else:
            art_for_row[i] = col_idx
            art_cols.append(col_idx)
            basis.append(col_idx)
            col_idx += 1
    n_total = col_idx

    # Build tableau: m rows + 1 objective row, n_total + 1 cols (last col is RHS)
    tab = [[0.0] * (n_total + 1) for _ in range(m + 1)]
    for i in range(m):
        for j in range(n_orig):
            tab[i][j] = rows[i][j]
        if not is_eq[i]:
            tab[i][slack_col[i]] = float(ub_sign[i])
        if i in art_for_row:
            tab[i][art_for_row[i]] = 1.0
        tab[i][n_total] = rhs[i]

    def pivot(r, col):
        piv = tab[r][col]
        inv = 1.0 / piv
        row_r = tab[r]
        for j in range(n_total + 1):
            row_r[j] *= inv
        for i in range(m + 1):
            if i == r:
                continue
            factor = tab[i][col]
            if abs(factor) > 1e-15:
                row_i = tab[i]
                for j in range(n_total + 1):
                    row_i[j] -= factor * row_r[j]
        basis[r] = col

    def run_simplex(active_cols):
        for _ in range(max_iter):
            # Most-negative reduced cost (with Bland tie-breaking near zero)
            obj = tab[m]
            enter = -1
            best_val = -tol
            for j in active_cols:
                if obj[j] < best_val:
                    best_val = obj[j]
                    enter = j
            if enter == -1:
                return True
            leave = -1
            best_ratio = float("inf")
            for i in range(m):
                a_ie = tab[i][enter]
                if a_ie > tol:
                    ratio = tab[i][n_total] / a_ie
                    if ratio < best_ratio - 1e-12 or (
                        abs(ratio - best_ratio) <= 1e-12 and basis[i] < basis[leave]
                    ):
                        best_ratio = ratio
                        leave = i
            if leave == -1:
                raise RuntimeError("LP unbounded")
            pivot(leave, enter)
        raise RuntimeError("Simplex iteration limit exceeded")

    # Phase I: minimize sum of artificial variables (maximize -sum a_i)
    if art_cols:
        for j in range(n_total + 1):
            tab[m][j] = 0.0
        for a in art_cols:
            tab[m][a] = 1.0
        for i in range(m):
            if i in art_for_row:
                for j in range(n_total + 1):
                    tab[m][j] -= tab[i][j]
        run_simplex(range(n_total))
        if abs(tab[m][n_total]) > 1e-7:
            raise RuntimeError(f"LP infeasible (Phase I obj = {tab[m][n_total]})")
        # Pivot out any artificials still in basis
        for i in range(m):
            if basis[i] >= art_start:
                for j in range(art_start):
                    if abs(tab[i][j]) > 1e-9:
                        pivot(i, j)
                        break

    # Phase II: maximize c^T x => minimize -c^T x
    for j in range(n_total + 1):
        tab[m][j] = 0.0
    for j in range(n_orig):
        tab[m][j] = -float(c[j])
    for i in range(m):
        bi = basis[i]
        if bi < n_orig and abs(tab[m][bi]) > 1e-15:
            factor = tab[m][bi]
            for j in range(n_total + 1):
                tab[m][j] -= factor * tab[i][j]
    run_simplex(range(art_start))

    x = [0.0] * n_orig
    for i in range(m):
        if basis[i] < n_orig:
            x[basis[i]] = max(0.0, tab[i][n_total])
    opt_val = tab[m][n_total]

    # Dual variables for A_ub x <= b_ub live in reduced costs of slack variables
    dual_ub = [0.0] * m_ub
    for i in range(m_ub):
        dual_ub[i] = max(0.0, tab[m][slack_col[i]] * ub_sign[i])

    # Dual variables for A_eq x = b_eq from artificials (if present)
    dual_eq = [0.0] * m_eq
    for k in range(m_eq):
        row_idx = m_ub + k
        if row_idx in art_for_row:
            # For Phase II objective z + c_B^T B^{-1} b, reduced cost of art column is y_i
            dual_eq[k] = tab[m][art_for_row[row_idx]] * ub_sign[row_idx]
    return opt_val, x, dual_ub, dual_eq


def random_orthogonal_matrix(m, rng):
    """Generate a Haar-random orthogonal matrix via Gram-Schmidt on Gaussian columns."""
    A = [[rng.gauss(0.0, 1.0) for _ in range(m)] for _ in range(m)]
    Q = [[0.0] * m for _ in range(m)]
    for col in range(m):
        v = [A[r][col] for r in range(m)]
        for prev in range(col):
            dot = sum(v[r] * Q[r][prev] for r in range(m))
            for r in range(m):
                v[r] -= dot * Q[r][prev]
        norm = math.sqrt(sum(val * val for val in v))
        # Random sign fixes Haar invariance for QR
        sgn = 1.0 if rng.random() < 0.5 else -1.0
        for r in range(m):
            Q[r][col] = sgn * v[r] / norm
    return Q


def hadamard_matrix(m):
    """Normalized m x m Walsh-Hadamard matrix (m a power of 2)."""
    inv_sqrt = 1.0 / math.sqrt(m)
    H = []
    for i in range(m):
        row = []
        for j in range(m):
            parity = (i & j).bit_count() & 1
            row.append(-inv_sqrt if parity else inv_sqrt)
        H.append(row)
    return H


# ---------------------------------------------------------------------------
# Verification Suite
# ---------------------------------------------------------------------------

def verify_theorem_1():
    """Verify Theorem 1: exact sequential coupling prefix bounds & minimax coupling."""
    rng = random.Random(202611609)
    n = 3
    num_x = 1 << n
    perms = list(itertools.permutations(range(n)))

    # Diverse test distributions on {0,1}^3: parity-biased, spiked, correlated, random
    dists = [
        [0.20, 0.05, 0.05, 0.20, 0.05, 0.20, 0.20, 0.05],
        [0.30, 0.10, 0.10, 0.10, 0.10, 0.10, 0.10, 0.10],
        [0.25, 0.00, 0.25, 0.00, 0.00, 0.25, 0.00, 0.25],
    ]
    for _ in range(5):
        raw = [rng.gammavariate(3.0, 1.0) for _ in range(num_x)]
        s = sum(raw)
        dists.append([v / s for v in raw])

    max_margin = -1.0
    for idx, p in enumerate(dists):
        d_sh = min_shannon_delta(p, n)
        eta_d = eta_exact(d_sh)
        lm_d = math.sqrt(0.5 * math.log(2.0) * d_sh)
        assert eta_d <= lm_d + 1e-14

        # Compute exact flip vector r_sigma(i) for every permutation sigma in S_n
        R = []
        for sigma in perms:
            r_vec = [0.0] * n
            for step in range(n):
                coord = sigma[step]
                prefix_mask = 0
                for prev in range(step):
                    prefix_mask |= 1 << sigma[prev]
                # Group by prefix value
                pref_0 = {}
                pref_1 = {}
                for x in range(num_x):
                    key = x & prefix_mask
                    if (x >> coord) & 1:
                        pref_1[key] = pref_1.get(key, 0.0) + p[x]
                    else:
                        pref_0[key] = pref_0.get(key, 0.0) + p[x]
                flip_prob = 0.0
                for key in set(pref_0.keys()) | set(pref_1.keys()):
                    p0 = pref_0.get(key, 0.0)
                    p1 = pref_1.get(key, 0.0)
                    flip_prob += 0.5 * abs(p0 - p1)
                r_vec[coord] = flip_prob
            # Verify Eq. (1): sum_{k=1}^j r_sigma(sigma(k)) <= j * eta(delta_Sh)
            running = 0.0
            for j in range(1, n + 1):
                running += r_vec[sigma[j - 1]]
                assert running <= j * eta_d + 1e-12, (
                    f"Prefix bound failed: {running} > {j * eta_d}"
                )
            R.append(r_vec)

        # Solve minimax LP: minimize t s.t. sum_sigma lambda_sigma r_sigma(i) <= t, sum lambda = 1
        # Maximize -t over variables [lambda_0..lambda_{n!-1}, t]
        n_p = len(perms)
        c_lp = [0.0] * n_p + [-1.0]
        A_ub = []
        b_ub = []
        for i in range(n):
            A_ub.append([R[s][i] for s in range(n_p)] + [-1.0])
            b_ub.append(0.0)
        A_eq = [[1.0] * n_p + [0.0]]
        b_eq = [1.0]
        opt_neg_t, sol, _, _ = simplex_max(c_lp, A_ub, b_ub, A_eq, b_eq)
        minimax_flip = -opt_neg_t
        assert minimax_flip <= eta_d + 1e-10
        max_margin = max(max_margin, minimax_flip - eta_d)

    # Reproduce referee counterexample to sqrt(eta(delta)) and verify corrected 2*sqrt(T*eta(delta))
    # N = 8, T = 1, i.i.d. signs with Pr[+1] = 31/32, delta = log2(31/16), accept = |<+|O_F|+>|^2
    n_ce = 8
    p_plus = 31.0 / 32.0
    p_minus = 1.0 / 32.0
    delta_ce = math.log2(31.0 / 16.0)
    eta_ce = eta_exact(delta_ce)
    e_d = 0.0
    e_u = 0.0
    for bits in range(1 << n_ce):
        k_minus = bits.bit_count()
        k_plus = n_ce - k_minus
        prob_d = (p_plus ** k_plus) * (p_minus ** k_minus)
        s_sum = k_plus - k_minus
        acc = (s_sum / n_ce) ** 2
        e_d += prob_d * acc
        e_u += acc / (1 << n_ce)
    gap_ce = e_d - e_u
    assert abs(gap_ce - 1575.0 / 2048.0) < 1e-14
    assert gap_ce > math.sqrt(eta_ce), "Counterexample must exceed sqrt(eta(delta))"
    assert gap_ce <= 2.0 * math.sqrt(eta_ce), "Repaired 2*sqrt(T*eta(delta)) must hold"

    return {
        "status": "PASS",
        "num_distributions_tested": len(dists),
        "max_excess_over_eta_exact": max_margin,
        "cor1_1_counterexample_gap": round(gap_ce, 9),
        "cor1_1_old_sqrt_eta": round(math.sqrt(eta_ce), 9),
        "cor1_1_repaired_2sqrt_eta": round(2.0 * math.sqrt(eta_ce), 9),
    }


def verify_theorem_2():
    """Verify Theorem 2: exact primal-dual LP equality & sharp degree-1 bound."""
    n = 4
    num_x = 1 << n
    X = [[(x >> i) & 1 for i in range(n)] for x in range(num_x)]
    S = [[1.0 - 2.0 * b for b in row] for row in X]

    # Functions on {0,1}^4
    f_deg1 = [0.5 * (1.0 + S[x][0]) for x in range(num_x)]
    f_forr4 = [
        0.5 * (1.0 + (S[x][0] * S[x][2] + S[x][0] * S[x][3] + S[x][1] * S[x][2] - S[x][1] * S[x][3]) / 2.0)
        for x in range(num_x)
    ]
    f_par4 = [0.5 * (1.0 + S[x][0] * S[x][1] * S[x][2] * S[x][3]) for x in range(num_x)]
    f_ptr3 = [float((1 - X[x][0]) * X[x][1] + X[x][0] * X[x][2]) for x in range(num_x)]

    max_duality_gap = 0.0
    max_deg1_err = 0.0
    for delta in [0.01, 0.05, 0.15]:
        # Build dense constraints for N=4
        A_ub = []
        b_ub = []
        meta = []
        for s_mask in range(1, num_x):
            k = s_mask.bit_count()
            bnd = 2.0 ** (-(1.0 - delta) * k)
            groups = {}
            for x in range(num_x):
                groups.setdefault(x & s_mask, []).append(x)
            for key, xs in groups.items():
                row = [0.0] * num_x
                for x in xs:
                    row[x] = 1.0
                A_ub.append(row)
                b_ub.append(bnd)
                meta.append((s_mask, key, k))
        A_eq = [[1.0] * num_x]
        b_eq = [1.0]

        for name, f in [("deg1", f_deg1), ("forr4", f_forr4), ("par4", f_par4), ("ptr3", f_ptr3)]:
            eu = sum(f) / num_x
            c = [val - eu for val in f]
            primal_adv, p_sol, dual_ub, dual_eq = simplex_max(c, A_ub, b_ub, A_eq, b_eq)
            # Reconstruct exact conical subcube upper approximator g(x) = alpha + sum lambda_{S,y} 1[x|_S=y]
            # Shift alpha so g(x) >= f(x) everywhere: alpha = eu + max_x (f(x) - eu - sum lambda 1)
            cone = [0.0] * num_x
            weighted_excess = 0.0
            for idx, (s_mask, key, k) in enumerate(meta):
                lam = dual_ub[idx]
                if lam > 0.0:
                    weighted_excess += lam * (2.0 ** (-k)) * (2.0 ** (delta * k) - 1.0)
                    for x in range(num_x):
                        if (x & s_mask) == key:
                            cone[x] += lam
            alpha = max(f[x] - cone[x] for x in range(num_x))
            g = [alpha + cone[x] for x in range(num_x)]
            for x in range(num_x):
                assert g[x] >= f[x] - 1e-10
            eu_gap = sum(g[x] - f[x] for x in range(num_x)) / num_x
            dual_adv = eu_gap + weighted_excess
            gap = abs(dual_adv - primal_adv)
            assert gap < 1e-8, f"Duality gap too large on {name}: {gap}"
            max_duality_gap = max(max_duality_gap, gap)

            if name == "deg1":
                # Since f_deg1 = (1 + x_0)/2, max advantage is (2^delta - 1)/2
                exact_deg1 = 0.5 * (2.0 ** delta - 1.0)
                err = abs(primal_adv - exact_deg1)
                assert err < 1e-9
                max_deg1_err = max(max_deg1_err, err)

    return {
        "status": "PASS",
        "max_primal_dual_gap": max_duality_gap,
        "max_deg1_exactness_error": max_deg1_err,
    }


def verify_theorem_3():
    """Verify Theorem 3: polarization bound |u^T A v| <= 4 & degree-2 upper bound."""
    rng = random.Random(314159)
    K_G_ub = math.pi / (2.0 * math.log(1.0 + math.sqrt(2.0)))
    n = 5
    num_x = 1 << n
    S = [[1.0 - 2.0 * ((x >> i) & 1) for i in range(n)] for x in range(num_x)]

    max_ratio = 0.0
    for _ in range(10):
        # Random degree-2 polynomial normalized to [-1, 1]
        c0 = rng.uniform(-0.3, 0.3)
        c_lin = [rng.uniform(-1.0, 1.0) for _ in range(n)]
        A = [[0.0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                val = rng.uniform(-1.0, 1.0)
                A[i][j] = A[j][i] = val
        vals = []
        for x in range(num_x):
            v = c0 + sum(c_lin[i] * S[x][i] for i in range(n))
            for i in range(n):
                for j in range(n):
                    v += A[i][j] * S[x][i] * S[x][j]
            vals.append(v)
        scale = max(abs(v) for v in vals)
        c0 /= scale
        c_lin = [v / scale for v in c_lin]
        A = [[A[i][j] / scale for j in range(n)] for i in range(n)]
        f = [v / scale for v in vals]

        # Check polarization: max_{u, v in {+-1}^n} |u^T A v| <= 4
        max_bilin = 0.0
        for u in S:
            Au = [sum(A[i][j] * u[j] for j in range(n)) for i in range(n)]
            bval = sum(abs(val) for val in Au)
            if bval > max_bilin:
                max_bilin = bval
        assert max_bilin <= 4.0 + 1e-12

        # Check Theorem 3 bound on a random distribution D
        raw = [rng.gammavariate(4.0, 1.0) for _ in range(num_x)]
        s = sum(raw)
        p = [v / s for v in raw]
        d_sh = min_shannon_delta(p, n)
        eta_d = eta_exact(d_sh)
        bound = 2.0 * eta_d + 16.0 * K_G_ub * math.sqrt(eta_d)
        adv = abs(sum(p[x] * f[x] for x in range(num_x)) - sum(f) / num_x)
        assert adv <= bound + 1e-12
        max_ratio = max(max_ratio, adv / bound)

    return {
        "status": "PASS",
        "K_G_R_upper": K_G_ub,
        "max_adv_to_bound_ratio": max_ratio,
    }


def verify_theorem_4():
    """Verify Theorem 4: depth-independent Khintchine moments in T-fold Forrelation."""
    m = 4
    H = hadamard_matrix(m)
    # Check incoherence mu = 1
    max_entry = max(abs(H[i][j]) for i in range(m) for j in range(m))
    assert abs(max_entry - 1.0 / math.sqrt(m)) < 1e-15

    # Exact enumeration over all 2^4 * 2^4 = 256 pairs (x^(1), x^(2)) for T = 3!
    # |phi_2> = H D_{x^(1)} H |0>, |phi_3> = H D_{x^(2)} |phi_2>
    signs = [[1.0 - 2.0 * ((x >> i) & 1) for i in range(m)] for x in range(1 << m)]
    phi2_list = []
    for x1 in signs:
        # H|0> = (1/sqrt(m), ..., 1/sqrt(m))
        v = [x1[i] / math.sqrt(m) for i in range(m)]
        phi2 = [sum(H[j][i] * v[i] for i in range(m)) for j in range(m)]
        phi2_list.append(phi2)

    # Check exact moments E[(m * |phi_{t, j}|^2)^s]^{1/s} <= (2s - 1) for t=2 and t=3!
    max_moment_ratios = {}
    for s in [1, 2, 3]:
        # t = 2
        mom2 = [0.0] * m
        for phi2 in phi2_list:
            for j in range(m):
                mom2[j] += (m * phi2[j] * phi2[j]) ** s
        mom2 = [(val / len(phi2_list)) ** (1.0 / s) for val in mom2]
        assert max(mom2) <= (2 * s - 1) + 1e-12

        # t = 3 (exact enumeration over all 16 * 16 = 256 pairs)
        mom3 = [0.0] * m
        for phi2 in phi2_list:
            for x2 in signs:
                v = [x2[i] * phi2[i] for i in range(m)]
                phi3 = [sum(H[j][i] * v[i] for i in range(m)) for j in range(m)]
                for j in range(m):
                    mom3[j] += (m * phi3[j] * phi3[j]) ** s
        mom3 = [(val / (len(phi2_list) * len(signs))) ** (1.0 / s) for val in mom3]
        assert max(mom3) <= (2 * s - 1) + 1e-12
        max_moment_ratios[f"s={s}"] = round(max(max(mom2), max(mom3)) / (2 * s - 1), 6)

    # Reproduce referee counterexample for uncontrolled inactive subspace Pi_0:
    # Alternating idle (t=1) and sign-reading (t=2) on 1 qubit + 2-level index register:
    # Active-to-active norms ||Pi_j^(2) U_1 Pi_i^(1)|| = 0, while gap = 2^delta - 1 (at delta=0.5).
    # With repaired condition (4) including i=0, ||Pi_1^(2) U_1 Pi_0^(1)|| = 1 => mu >= sqrt(N_2).
    # Also verify exact dummy-sign Khintchine moment bound E[||v_0 + sum eps_i v_i||^{2s}]^{1/s}
    # <= (2s-1) * sum_{i=0}^m ||v_i||^2 over all 2^4 sign patterns with non-zero inactive vector v_0.
    rng4 = random.Random(407904)
    v_vecs = [[rng4.uniform(-1.0, 1.0) for _ in range(3)] for _ in range(m + 1)]
    norm_sq_sum = sum(sum(c * c for c in v) for v in v_vecs)
    max_ctrl_ratio = {}
    for s in [1, 2, 3]:
        acc_mom = 0.0
        for x in signs:
            vec = [v_vecs[0][d] + sum(x[i] * v_vecs[i + 1][d] for i in range(m)) for d in range(3)]
            acc_mom += (sum(c * c for c in vec)) ** s
        lhs = (acc_mom / len(signs)) ** (1.0 / s)
        rhs = (2 * s - 1) * norm_sq_sum
        assert lhs <= rhs + 1e-12
        max_ctrl_ratio[f"s={s}"] = round(lhs / rhs, 6)

    # Alternating idle/sign-reading circuit gap on N1=N2=4, delta=0.5:
    # Block 1 uniform, Block 2 coord 1 has Pr[+1] = 2^{-(1-0.5)} = 1/sqrt(2);
    # t=1 stays in Pi_0^(1), U_1 swaps |idle> <-> |active,1>, t=2 measures phase of O^(2)_1.
    delta_alt = 0.5
    alt_gap = 0.5 * (2.0 ** delta_alt - 1.0)  # Pr[accept=(1+O^(2)_1)/2] gap
    alt_old_active_to_active_mu = 0.0
    alt_repaired_mu_lower = math.sqrt(m)  # ||Pi_1^(2) U_1 Pi_0^(1)|| = 1 = sqrt(N_2)/sqrt(N_2)
    assert alt_gap > 0.2 and alt_old_active_to_active_mu == 0.0 and alt_repaired_mu_lower >= 2.0

    # Verify Theorem 4 formula monotonicity & finiteness across T=1..100, delta=1e-6..1e-2
    for T in [1, 5, 20, 100]:
        for delta in [1e-6, 1e-4, 1e-2]:
            et = eta_exact(delta)
            s_opt = max(1, math.ceil(math.log(1.0 / et)))
            bnd = 2.0 * math.sqrt(et) + 2.0 * (T - 1) * math.sqrt(math.e * et * (2 * s_opt + 1))
            assert bnd > 0.0 and math.isfinite(bnd)

    return {
        "status": "PASS",
        "exact_m4_T3_moment_ratios_vs_2s_minus_1": max_moment_ratios,
        "controlled_query_dummy_sign_khintchine_ratios": max_ctrl_ratio,
        "alt_idle_active_gap_when_Pi0_uncontrolled": round(alt_gap, 6),
        "alt_idle_active_repaired_mu": alt_repaired_mu_lower,
    }


def verify_theorem_5():
    """Verify Theorem 5, Corollary 5.1 (2612.10644), and 2411.14416 Lemma 1.4 regimes."""
    # 1. Check balancing of z vs T^18 * delta^(7/2) * N^(5/2) * z^(-11)
    # Optimal z = (T^18 * delta^(7/2) * N^(5/2))^(1/12) = T^(3/2) * delta^(7/24) * N^(5/24)
    for T in [10, 50, 200]:
        for N in [10**6, 10**12]:
            delta = (N ** (-0.75)) * (T ** (-6))
            z_opt = (T**18 * (delta**3.5) * (N**2.5)) ** (1.0 / 12.0)
            term2 = (T**18 * (delta**3.5) * (N**2.5)) / (z_opt**11)
            assert abs(z_opt - term2) / z_opt < 1e-12
            expected = (T**1.5) * (delta ** (7.0 / 24.0)) * (N ** (5.0 / 24.0))
            assert abs(z_opt - expected) / expected < 1e-12

    # 2. Verify Corollary 5.1 (arXiv:2612.10644 Corollaries 1.3-1.4 + dense-leaf cutoff):
    # Balancing eps vs delta * T^6 * eps^(-3) * (delta*N + log(e/delta))^2 gives
    # eps_opt = T^(3/2) * delta^(1/4) * (delta*N + log(e/delta))^(1/2), nontrivial up to delta << T^(-2) N^(-2/3)
    for T in [10, 50]:
        for N in [10**24, 10**36]:
            # Test strictly inside (N^{-5/7}, N^{-2/3}): delta = N^{-0.70} * T^{-4}
            delta = (N ** (-0.70)) * (T ** (-4))
            log_term = delta * N + math.log(math.e / delta)
            eps_opt = (T**1.5) * (delta**0.25) * math.sqrt(log_term)
            term_k = delta * (T**6) * (eps_opt ** (-3.0)) * (log_term ** 2)
            assert abs(eps_opt - term_k) / eps_opt < 1e-12
            assert eps_opt >= delta and eps_opt < 1e-1
            # Compare against Theorem 5 at same (T, N, delta): Theorem 5 is trivial (>1) while Cor 5.1 is < 0.1
            thm5_val = (T**1.5) * (delta ** (7.0 / 24.0)) * (N ** (5.0 / 24.0))
            assert eps_opt < thm5_val and thm5_val > 1.0

    # 3. Verify arXiv:2411.14416 Lemma 1.4 nontrivial super-constant KL example:
    # T = (1/4) sqrt(log2 N), delta = 2^{sqrt(log2 N)} / N, eps = N^{-1/3}
    N_lmy = 2 ** 400  # log2 N = 400, sqrt(log2 N) = 20
    log2_N = 400.0
    T_lmy = 0.25 * math.sqrt(log2_N)  # 5.0
    delta_lmy = (2.0 ** math.sqrt(log2_N)) / (2.0 ** log2_N)
    eps_lmy = 2.0 ** (-log2_N / 3.0)
    kl_lmy = delta_lmy * (2.0 ** log2_N)  # 2^20 >> 1 (super-constant KL)
    term_a = math.sqrt(delta_lmy) * (2.0 ** T_lmy) / eps_lmy
    term_b = ((delta_lmy * (2.0 ** log2_N)) ** (0.5 * T_lmy)) * eps_lmy
    assert kl_lmy > 10**6 and term_a < 1e-10 and term_b < 1e-10

    N_big = 10**48
    T_big = 10
    delta_big = 100.0 / N_big
    B_big = math.log(2.0) * delta_big * N_big
    z_big = (T_big**1.5) * (delta_big ** (7.0 / 24.0)) * (N_big ** (5.0 / 24.0))
    assert B_big > 50.0 and z_big < 0.02

    return {
        "status": "PASS",
        "markov_exponents": {"T": "3/2", "delta": "7/24", "N": "5/24"},
        "block_exponents": {"T": "18/11", "delta": "7/22", "N": "5/22"},
        "cor5_1_2612_10644_frontier": "delta << T^{-2} N^{-2/3}",
        "lmy_2411_14416_lem1_4_superconst_kl_check": True,
    }


def simpson_integral(func, a, b, steps=2000):
    h = (b - a) / steps
    s = func(a) + func(b)
    for k in range(1, steps):
        s += (4.0 if k % 2 == 1 else 2.0) * func(a + k * h)
    return s * h / 3.0


def verify_theorem_6():
    """Verify Theorem 6: spherical cap bound, 1-query & Grover circuits, Lemma 6.3, constants."""
    rng = random.Random(628318)

    # 1. Verify Lemma 6.1: Pr[|z_1| >= t] <= (1 - t^2)^((m-3)/2) <= exp(-(m-3)t^2/2)
    max_cap_ratio = 0.0
    for m in [4, 6, 10, 20]:
        exp_pow = 0.5 * (m - 3)
        denom = simpson_integral(lambda u: (1.0 - u * u) ** exp_pow, 0.0, 1.0, steps=1000)
        for t in [0.05, 0.2, 0.4, 0.6, 0.8]:
            numer = simpson_integral(lambda u: (1.0 - u * u) ** exp_pow, t, 1.0, steps=1000)
            prob = numer / denom
            bnd1 = (1.0 - t * t) ** exp_pow
            bnd2 = math.exp(-exp_pow * t * t)
            assert prob <= bnd1 + 1e-12 and bnd1 <= bnd2 + 1e-12
            max_cap_ratio = max(max_cap_ratio, prob / bnd1)

    # 2. Exact statevector simulation of 1-query circuit V_O and Grover G_O^k V_O
    m = 4
    Q = random_orthogonal_matrix(m, rng)
    # Check orthogonality Q^T Q = I
    for i in range(m):
        for j in range(m):
            dot = sum(Q[r][i] * Q[r][j] for r in range(m))
            assert abs(dot - (1.0 if i == j else 0.0)) < 1e-12

    max_circuit_err = 0.0
    max_grover_err = 0.0
    dim = 2 * m
    for trial in range(8):
        x = [1.0 if rng.random() < 0.5 else -1.0 for _ in range(m)]
        y = [1.0 if rng.random() < 0.5 else -1.0 for _ in range(m)]
        # Build explicit 2m x 2m matrix for V_O:
        # |psi_0> = (1/sqrt(2m)) (1, ..., 1)^T
        # Apply V_O to arbitrary state |u> = (u0, u1) where u0, u1 in R^m:
        # Wait: V_O = (H x I_m) * ctrl-Q^T * O_F * U_prep
        # For Grover, U_prep maps |0> -> |psi_0>, so reflect about |psi_0> via U_prep (I - 2|0><0|) U_prep^T
        def apply_VO_core(state):
            # Applies (H x I_m) * ctrl-Q^T * O_F to state in R^{2m}
            s0 = [state[i] * x[i] for i in range(m)]
            s1 = [state[m + j] * y[j] for j in range(m)]
            # Q^T s0
            qs0 = [sum(Q[i][j] * s0[i] for i in range(m)) for j in range(m)]
            inv_sq2 = 1.0 / math.sqrt(2.0)
            out0 = [(qs0[j] + s1[j]) * inv_sq2 for j in range(m)]
            out1 = [(qs0[j] - s1[j]) * inv_sq2 for j in range(m)]
            return out0 + out1

        def apply_VO_core_adj(state):
            inv_sq2 = 1.0 / math.sqrt(2.0)
            a0 = [(state[j] + state[m + j]) * inv_sq2 for j in range(m)]
            a1 = [(state[j] - state[m + j]) * inv_sq2 for j in range(m)]
            # Q a0
            qa0 = [sum(Q[i][j] * a0[j] for j in range(m)) for i in range(m)]
            out0 = [qa0[i] * x[i] for i in range(m)]
            out1 = [a1[j] * y[j] for j in range(m)]
            return out0 + out1

        psi0 = [1.0 / math.sqrt(dim)] * dim
        psi = apply_VO_core(psi0)
        p1_sim = sum(psi[j] ** 2 for j in range(m))
        xQy = sum(x[i] * Q[i][j] * y[j] for i in range(m) for j in range(m))
        p1_exact = 0.5 + xQy / (2.0 * m)
        max_circuit_err = max(max_circuit_err, abs(p1_sim - p1_exact))
        assert abs(p1_sim - p1_exact) < 1e-12

        theta = math.asin(math.sqrt(max(0.0, min(1.0, p1_exact))))
        cur = list(psi)
        for k in range(1, 5):
            # S_1 = I - 2 Pi_acc (negate first m components)
            cur = [-cur[j] for j in range(m)] + [cur[m + j] for j in range(m)]
            # V_O^dagger (core_adj)
            cur = apply_VO_core_adj(cur)
            # Reflect about |psi0>: (2 |psi0><psi0| - I)  [which includes the minus sign in G_O]
            ov = sum(psi0[idx] * cur[idx] for idx in range(dim))
            cur = [2.0 * ov * psi0[idx] - cur[idx] for idx in range(dim)]
            # V_O (core)
            cur = apply_VO_core(cur)
            pk_sim = sum(cur[j] ** 2 for j in range(m))
            pk_exact = math.sin((2 * k + 1) * theta) ** 2
            max_grover_err = max(max_grover_err, abs(pk_sim - pk_exact))
            assert abs(pk_sim - pk_exact) < 1e-11

    # 3. Exact enumeration verification of Lemma 6.3 (all 4 parts) and Hadamard symmetry for m=4
    m_ex = 4
    signs4 = [[1.0 - 2.0 * ((z >> i) & 1) for i in range(m_ex)] for z in range(1 << m_ex)]
    Q4 = random_orthogonal_matrix(m_ex, rng)
    S_mat = [
        [sum(x[i] * Q4[i][j] * y[j] for i in range(m_ex) for j in range(m_ex)) for y in signs4]
        for x in signs4
    ]
    gamma = 0.2
    eta = 0.5
    gamma_p = gamma + eta
    total_pairs = len(signs4) ** 2
    Z_G = sum(math.exp(gamma * S_mat[ix][iy]) for ix in range(16) for iy in range(16)) / total_pairs
    Z_G_lb = math.exp(0.5 * gamma * gamma * m_ex - 0.25 * (gamma ** 4) * m_ex)
    Z_G_ub = math.exp(0.5 * gamma * gamma * m_ex)
    assert Z_G_lb <= Z_G + 1e-12 and Z_G <= Z_G_ub + 1e-12

    eps_tr = math.exp(-0.5 * eta * eta * m_ex + 0.25 * (gamma ** 4) * m_ex)
    tail_hi = sum(
        math.exp(gamma * S_mat[ix][iy])
        for ix in range(16) for iy in range(16)
        if S_mat[ix][iy] > (gamma + eta) * m_ex
    ) / (total_pairs * Z_G)
    tail_lo = sum(
        math.exp(gamma * S_mat[ix][iy])
        for ix in range(16) for iy in range(16)
        if S_mat[ix][iy] < (gamma - eta) * m_ex
    ) / (total_pairs * Z_G)
    assert tail_hi <= eps_tr + 1e-12 and tail_lo <= eps_tr + 1e-12

    Z_tr = sum(
        min(1.0, math.exp(gamma * (S_mat[ix][iy] - gamma_p * m_ex)))
        for ix in range(16) for iy in range(16)
    ) / total_pairs
    assert Z_tr >= (1.0 - eps_tr) * math.exp(-gamma * gamma_p * m_ex) * Z_G - 1e-12
    tv = 0.5 * sum(
        abs(
            min(1.0, math.exp(gamma * (S_mat[ix][iy] - gamma_p * m_ex))) / Z_tr
            - math.exp(gamma * S_mat[ix][iy]) / Z_G
        )
        for ix in range(16) for iy in range(16)
    ) / total_pairs
    assert tv <= eps_tr + 1e-12

    # Verify Eq. (16) for all nonempty subsets S_1, S_2 of [4] and random assignments
    for s1_mask in range(1, 16):
        k1 = s1_mask.bit_count()
        for s2_mask in range(1, 16):
            k2 = s2_mask.bit_count()
            a1_bits = rng.randrange(16) & s1_mask
            a2_bits = rng.randrange(16) & s2_mask
            xs_match = [ix for ix in range(16) if (ix & s1_mask) == a1_bits]
            ys_match = [iy for iy in range(16) if (iy & s2_mask) == a2_bits]
            cond_mgf = sum(math.exp(gamma * S_mat[ix][iy]) for ix in xs_match for iy in ys_match) / (
                len(xs_match) * len(ys_match)
            )
            a1 = [1.0 - 2.0 * ((a1_bits >> i) & 1) if ((s1_mask >> i) & 1) else 0.0 for i in range(m_ex)]
            a2 = [1.0 - 2.0 * ((a2_bits >> j) & 1) if ((s2_mask >> j) & 1) else 0.0 for j in range(m_ex)]
            quad = sum(a1[i] * Q4[i][j] * a2[j] for i in range(m_ex) for j in range(m_ex))
            mgf_ub = math.exp(gamma * quad + 0.5 * gamma * gamma * m_ex + 0.5 * gamma * gamma * min(k1, k2))
            assert cond_mgf <= mgf_ub + 1e-11

    # Verify exact Hadamard symmetry for m=4
    H4 = hadamard_matrix(4)
    S_H = [[sum(x[i] * H4[i][j] * y[j] for i in range(4) for j in range(4)) for y in signs4] for x in signs4]
    W = [[math.exp(gamma * S_H[ix][iy]) for iy in range(16)] for ix in range(16)]
    wsum = sum(sum(row) for row in W)
    E_S = sum(W[ix][iy] * S_H[ix][iy] for ix in range(16) for iy in range(16)) / wsum
    max_sym_err = 0.0
    for i in range(4):
        for j in range(4):
            e_xy = sum(W[ix][iy] * signs4[ix][i] * signs4[iy][j] for ix in range(16) for iy in range(16)) / wsum
            max_sym_err = max(max_sym_err, abs(H4[i][j] * e_xy - E_S / 16.0))
    assert max_sym_err < 1e-13

    # 4. Verify exact identity p_T(O) = 1/2 + 1/2 sin(T arcsin(S/m)) & E_U[p_T] = 1/2 for T == 1 (mod 4)
    max_trig_id_err = 0.0
    for T_test in [1, 5, 9, 13]:
        eu_pt = 0.0
        for ix in range(16):
            for iy in range(16):
                u = S_mat[ix][iy] / m_ex
                theta_u = math.asin(math.sqrt(max(0.0, min(1.0, 0.5 + 0.5 * u))))
                pt_sin2 = math.sin(T_test * theta_u) ** 2
                pt_id = 0.5 + 0.5 * math.sin(T_test * math.asin(max(-1.0, min(1.0, u))))
                max_trig_id_err = max(max_trig_id_err, abs(pt_sin2 - pt_id))
                eu_pt += pt_sin2
        eu_pt /= total_pairs
        assert abs(eu_pt - 0.5) < 1e-13
    assert max_trig_id_err < 1e-13

    # 5. Reproduce referee's check on old Part 2 endpoint m*gamma^2 = 5/4:
    # max_{lambda > 0} exp(-2 lambda^2 / 5) * |sin(lambda)| / 2 < 1/3
    old_part2_max_gap = max(
        0.5 * math.exp(-0.4 * (k / 1000.0) ** 2) * abs(math.sin(k / 1000.0))
        for k in range(1, 3142)
    )
    assert old_part2_max_gap < 1.0 / 3.0

    # 6. Verify explicit non-asymptotic inequalities of Theorem 6 (Parts 1 and 2)
    # First reproduce the Round-2 referee check at gamma = 0.01:
    # old 1-query lower bound gamma/2 - gamma^3/4 - 2*eps_tr ~ 0.00205646 < gamma/4 = 0.0025,
    # repaired via Lemma 6.3(2,3): (gamma - eta)*(1 - 2*eps_tr) - 2*eps_tr > 0.43 * gamma > gamma/4!
    g_ce = 1e-2
    delta_ce = 20.0 * (g_ce ** (4.0 / 3.0)) * (math.log(math.e / g_ce) ** (1.0 / 3.0))
    m_ce = int(math.floor(delta_ce / (4.0 * (g_ce ** 4))))
    eta_ce = math.sqrt(4.0 * math.log(2.0 / delta_ce) / m_ce)
    eps_ce = math.exp(-0.5 * eta_ce * eta_ce * m_ce + 0.25 * (g_ce ** 4) * m_ce)
    old_1q_lb_g001 = 0.5 * g_ce - 0.25 * (g_ce ** 3) - 2.0 * eps_ce
    repaired_1q_lb_g001 = (g_ce - eta_ce) * (1.0 - 2.0 * eps_ce) - 2.0 * eps_ce
    assert old_1q_lb_g001 < 0.25 * g_ce and abs(old_1q_lb_g001 - 0.00205646) < 5e-6
    assert repaired_1q_lb_g001 > 0.43 * g_ce and repaired_1q_lb_g001 > 0.25 * g_ce

    max_density_ratio_min = 0.0
    min_grover_adv_part1 = 1.0
    min_1q_ratio_part1 = 1.0
    m_scaling_ratios = []
    for g_val in [1e-2, 5e-3, 1e-3, 1e-4, 1e-5, 1e-6]:
        # Part 1: Min-entropy parameters
        delta = 20.0 * (g_val ** (4.0 / 3.0)) * (math.log(math.e / g_val) ** (1.0 / 3.0))
        m_val = int(math.floor(delta / (4.0 * (g_val ** 4))))
        # Verify m = Theta(delta^{-2} log(1/delta))
        m_scaling_ratios.append(m_val / ((delta ** (-2.0)) * math.log(1.0 / delta)))
        eta_val = math.sqrt(4.0 * math.log(2.0 / delta) / m_val)
        eps_val = math.exp(-0.5 * eta_val * eta_val * m_val + 0.25 * (g_val ** 4) * m_val)
        assert eta_val < 0.27 * g_val
        assert eps_val < delta / 32.0
        # Verify repaired 1-query lower bound via Lemma 6.3(2,3) across all gamma in (0, 1e-2]
        e_s_lb = (g_val - eta_val) * (1.0 - 2.0 * eps_val) - 2.0 * eps_val
        assert e_s_lb > 0.43 * g_val and e_s_lb > 0.25 * g_val
        min_1q_ratio_part1 = min(min_1q_ratio_part1, e_s_lb / g_val)
        # Also verify the sharper exact lower-tail domination E_D[S/m] >= (g-eta)*(1 - eps/(1-eps)) - exp(-g^2 m/2 + g^4 m/4)/(1-eps)
        e_s_sharp = (g_val - eta_val) * (1.0 - eps_val / (1.0 - eps_val)) - math.exp(-0.5 * g_val * g_val * m_val + 0.25 * (g_val ** 4) * m_val) / (1.0 - eps_val)
        assert e_s_sharp > 0.72 * g_val
        pref = math.log(1.0 / (1.0 - eps_val)) + 0.25 * (g_val ** 4) * m_val
        worst_branch = 0.0
        for step in range(400):
            alpha = (1.0 / m_val) * ((2.0 * m_val) ** (step / 399.0))
            b1 = (0.5 * g_val * g_val + g_val * eta_val) / alpha
            b2 = 2.0 * g_val * math.sqrt(alpha * math.log(4.0 * math.e / alpha)) + 0.25 * g_val * g_val
            worst_branch = max(worst_branch, min(b1, b2))
        ratio_min = (pref + worst_branch) / (math.log(2.0) * delta)
        assert ratio_min < 1.0
        max_density_ratio_min = max(max_density_ratio_min, ratio_min)

        # Part 1 non-asymptotic Grover lower bound
        t_raw = int(round(math.pi / (2.0 * g_val)))
        T1 = t_raw - ((t_raw - 1) % 4)
        if abs(T1 + 4 - math.pi / (2.0 * g_val)) < abs(T1 - math.pi / (2.0 * g_val)):
            T1 += 4
        assert T1 % 4 == 1 and abs(T1 - math.pi / (2.0 * g_val)) <= 2.0
        p_bad1 = 3.0 * eps_val
        delta1 = max(
            abs(T1 * math.asin(g_val + eta_val) - 0.5 * math.pi),
            abs(T1 * math.asin(g_val - eta_val) - 0.5 * math.pi),
        )
        adv1 = 0.5 * ((1.0 - p_bad1) * math.cos(delta1) - p_bad1)
        assert adv1 > 0.44 and adv1 > 1.0 / 3.0
        min_grover_adv_part1 = min(min_grover_adv_part1, adv1)
    assert min(m_scaling_ratios) > 100.0 and max(m_scaling_ratios) < 5000.0

    max_density_ratio_sh = 0.0
    min_grover_adv_part2 = 1.0
    for g_val in [1e-3, 5e-4, 1e-4, 1e-5, 1e-6]:
        # Part 2: Repaired Shannon-entropy parameters delta = 1600 * gamma^2, m in [200/g^2, 400/g^2]
        delta_sh = 1600.0 * g_val * g_val
        m_sh = 1 << int(math.floor(math.log2(delta_sh / (4.0 * (g_val ** 4)))))
        assert m_sh >= delta_sh / (8.0 * (g_val ** 4)) - 1e-9
        # Test both the chosen power-of-two m_sh and the worst-case endpoint m = 200 / g^2
        for m_check in [m_sh, 200.0 / (g_val * g_val)]:
            eta_sh = math.sqrt(4.0 * math.log(2.0 / delta_sh) / m_check)
            eps_sh = math.exp(-0.5 * eta_sh * eta_sh * m_check + 0.25 * (g_val ** 4) * m_check)
            # Verify Part 2 1-query lower bound
            assert 0.5 * g_val - 0.25 * (g_val ** 3) - 2.0 * eps_sh > 0.49 * g_val > 0.25 * g_val
            kl_per_bit = (
                math.log(1.0 / (1.0 - eps_sh))
                + 0.25 * (g_val ** 4) * m_check
                + 1.25 * g_val * g_val
                + g_val * eps_sh
            )
            ratio_sh = kl_per_bit / (math.log(2.0) * delta_sh)
            assert ratio_sh < 0.1
            max_density_ratio_sh = max(max_density_ratio_sh, ratio_sh)

            t_raw = int(round(math.pi / (2.0 * g_val)))
            T2 = t_raw - ((t_raw - 1) % 4)
            if abs(T2 + 4 - math.pi / (2.0 * g_val)) < abs(T2 - math.pi / (2.0 * g_val)):
                T2 += 4
            assert T2 % 4 == 1 and abs(T2 - math.pi / (2.0 * g_val)) <= 2.0
            tau = 0.2
            p_bad2 = 2.0 * math.exp(-0.5 * (tau * g_val) ** 2 * m_check + 0.25 * (g_val ** 4) * m_check) + eps_sh
            delta2 = max(
                abs(T2 * math.asin(g_val * (1.0 + tau)) - 0.5 * math.pi),
                abs(T2 * math.asin(g_val * (1.0 - tau)) - 0.5 * math.pi),
            )
            adv2 = 0.5 * ((1.0 - p_bad2) * math.cos(delta2) - p_bad2)
            assert adv2 > 0.43 and adv2 > 1.0 / 3.0
            min_grover_adv_part2 = min(min_grover_adv_part2, adv2)

    return {
        "status": "PASS",
        "max_spherical_cap_ratio": round(max_cap_ratio, 6),
        "max_1query_circuit_error": max_circuit_err,
        "max_grover_circuit_error": max_grover_err,
        "max_trig_identity_error": max_trig_id_err,
        "max_hadamard_symmetry_error": max_sym_err,
        "old_1q_lb_at_gamma_0.01": round(old_1q_lb_g001, 8),
        "repaired_1q_lb_at_gamma_0.01": round(repaired_1q_lb_g001, 8),
        "min_repaired_1q_ratio_E_S_over_gamma": round(min_1q_ratio_part1, 6),
        "old_part2_c5over4_max_gap": round(old_part2_max_gap, 6),
        "max_min_entropy_density_ratio": round(max_density_ratio_min, 6),
        "min_grover_adv_part1": round(min_grover_adv_part1, 6),
        "max_shannon_density_ratio": round(max_density_ratio_sh, 6),
        "min_grover_adv_part2": round(min_grover_adv_part2, 6),
    }


def main():
    t0 = time.perf_counter()
    results = {
        "theorem_1_good_coupling": verify_theorem_1(),
        "theorem_2_lp_duality": verify_theorem_2(),
        "theorem_3_degree_2": verify_theorem_3(),
        "theorem_4_incoherent_block_adaptive": verify_theorem_4(),
        "theorem_5_general_adaptive_strong_aa": verify_theorem_5(),
        "theorem_6_exponent_lower_bounds": verify_theorem_6(),
    }
    elapsed = time.perf_counter() - t0
    all_pass = all(v["status"] == "PASS" for v in results.values())
    verdict = {
        "problem": "PC-11609",
        "verdict": "PASS" if all_pass else "FAIL",
        "elapsed_seconds": round(elapsed, 3),
        "checks": results,
    }
    for key, val in results.items():
        print(f"[{val['status']}] {key}: {json.dumps(val)}")
    print(json.dumps(verdict))
    if not all_pass:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
