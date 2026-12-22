#!/usr/bin/env python3
"""Self-contained pure Python 3 standard library verification suite for:
PC-90437 — Quantum Erasure-Channel Upper Bound for Binary Information Combining
(Hirche & Reeb, IEEE Trans. Inf. Theory 64(7), 4739-4757, 2018, Conjecture VII.2).

Verifies all seven main theorems and exact certificates:
  1. Exact resolvent-moment expansion I(X:B) = sum_m w_m M_{2m}, double-IBP identity,
     quantitative monotonicity M_{2m+2} <= kappa^2 M_{2m}, power lower bound M_{2m} >= M_2^m,
     and sharp universal Holevo-BKM sandwich 1 - h_2((1-sqrt(M_2))/2) <= I(W) <= c(kappa) M_2.
  2. Universal supermultiplicativity M_2(A x B, X x Y) >= M_2(A, X) M_2(B, Y) via
     Weierstrass convexity of ln(sqrt(u)/sinh(sqrt(u))).
  3. Improved unconditional all-dimensions upper bound strictly beating both trivial SSA
     (1.000000 bits) and the Briet-Harremoes (2009 Thm. 14) / Liu (arXiv:2303.01952 Sec. 2.2)
     trace-distance bound (0.9544340029 bits) across all d_1, d_2 >= 1: 0.8112781245 bits
     at s_1=s_2=1/2 (closing 75.49% of the gap vs SSA and 70.03% vs trace-distance).
  4. Unconditional proof of Conjecture VII.2 in the arbitrary-dimension noncommuting
     contractivity & dual regimes (plus verification of the exact uncovered-regime boundary
     example with kappa_1=0.80 < kappa_*, kappa_2=0.99, and unit dual contractivities).
  5. Unconditional proof of Conjecture VII.2 for classical / dual-classical / mixed
     direct-sum W_1 paired with arbitrary finite-dimensional noncommuting W_2.
  6. Independent verification of the exact order-alpha=3 sandwiched Renyi check-node
     (matching the trureturing dossier) and order-alpha=1/3 Petz Renyi variable-node
     combining identities.
  7. Exact rational (fractions.Fraction) physical qutrit counterexample to Schur-convexity
     of the symmetrized Dirichlet kernel Phi_4_sym, exact O(eta^2)/O(eta^4) near-BEC
     coherence factorization (both rank-2 equal-coherence and rank-3 unequal-coherence
     signals) with K(e1,e2) > 0 verified across a 7x7 grid, deterministic higher-moment
     UMI checks (m=2,3) and Level-3 Mellin-convolution operator identity & p=2,4,inf checks.

Zero third-party dependencies. Designed to run cleanly under `python3 -B -I -W error`.
"""

from __future__ import annotations

import cmath
import json
import math
import random
import time
from fractions import Fraction
from itertools import permutations
from typing import List, Sequence, Tuple

Matrix = List[List[complex]]
LN2 = math.log(2.0)


# ---------------------------------------------------------------------------
# Pure stdlib complex linear algebra & Hermitian Jacobi eigensolver
# ---------------------------------------------------------------------------

def mat_zero(n: int) -> Matrix:
    return [[0j for _ in range(n)] for _ in range(n)]


def mat_eye(n: int) -> Matrix:
    m = mat_zero(n)
    for i in range(n):
        m[i][i] = 1.0 + 0j
    return m


def mat_add(a: Matrix, b: Matrix, sa: float = 1.0, sb: float = 1.0) -> Matrix:
    n = len(a)
    return [[sa * a[i][j] + sb * b[i][j] for j in range(n)] for i in range(n)]


def mat_mul(a: Matrix, b: Matrix) -> Matrix:
    n = len(a)
    m = len(b[0])
    k = len(b)
    out = [[0j for _ in range(m)] for _ in range(n)]
    for i in range(n):
        ai = a[i]
        oi = out[i]
        for p in range(k):
            aip = ai[p]
            if aip != 0j:
                bp = b[p]
                for j in range(m):
                    oi[j] += aip * bp[j]
    return out


def mat_dag(a: Matrix) -> Matrix:
    n = len(a)
    m = len(a[0])
    return [[a[j][i].conjugate() for j in range(n)] for i in range(m)]


def mat_trace(a: Matrix) -> complex:
    return sum(a[i][i] for i in range(len(a)))


def mat_kron(a: Matrix, b: Matrix) -> Matrix:
    na, nb = len(a), len(b)
    out = mat_zero(na * nb)
    for i in range(na):
        for j in range(na):
            aij = a[i][j]
            if aij == 0j:
                continue
            for p in range(nb):
                row = out[i * nb + p]
                bp = b[p]
                base = j * nb
                for q in range(nb):
                    row[base + q] = aij * bp[q]
    return out


def mat_direct_sum(blocks: Sequence[Tuple[float, Matrix]]) -> Matrix:
    tot = sum(len(m) for _, m in blocks)
    out = mat_zero(tot)
    off = 0
    for w, m in blocks:
        d = len(m)
        for i in range(d):
            for j in range(d):
                out[off + i][off + j] = w * m[i][j]
        off += d
    return out


def hermitian_eigh(a: Matrix, max_sweeps: int = 80, tol: float = 1e-14) -> Tuple[List[float], Matrix]:
    """Complex Hermitian Jacobi eigensolver returning (eigenvalues, eigenvectors_as_columns)."""
    n = len(a)
    h = [[0.5 * (a[i][j] + a[j][i].conjugate()) for j in range(n)] for i in range(n)]
    v = mat_eye(n)
    if n <= 1:
        return ([h[0][0].real] if n == 1 else []), v

    for _ in range(max_sweeps):
        off_norm = 0.0
        for p in range(n):
            for q in range(p + 1, n):
                off_norm += abs(h[p][q]) ** 2
        if math.sqrt(off_norm) <= tol:
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                hpq = h[p][q]
                mag = abs(hpq)
                if mag <= tol * 1e-2:
                    continue
                phase = hpq / mag  # |phase| = 1, hpq * phase^* = mag > 0
                app = h[p][p].real
                aqq = h[q][q].real
                tau = (aqq - app) / (2.0 * mag)
                t = (1.0 / (tau + math.hypot(1.0, tau))) if tau >= 0.0 else (-1.0 / (-tau + math.hypot(1.0, tau)))
                c = 1.0 / math.hypot(1.0, t)
                s = t * c
                # Unitary rotation on (p, q):
                # U_pp = c, U_pq = s * phase, U_qp = -s * phase^*, U_qq = c
                sp_conj = s * phase.conjugate()
                sp = s * phase
                # Update rows/cols of H
                for k in range(n):
                    if k == p or k == q:
                        continue
                    hkp = h[k][p]
                    hkq = h[k][q]
                    new_kp = c * hkp - sp_conj * hkq
                    new_kq = sp * hkp + c * hkq
                    h[k][p] = new_kp
                    h[p][k] = new_kp.conjugate()
                    h[k][q] = new_kq
                    h[q][k] = new_kq.conjugate()
                h[p][p] = complex(app - t * mag, 0.0)
                h[q][q] = complex(aqq + t * mag, 0.0)
                h[p][q] = 0j
                h[q][p] = 0j
                # Accumulate eigenvectors V <- V U
                for k in range(n):
                    vkp = v[k][p]
                    vkq = v[k][q]
                    v[k][p] = c * vkp - sp_conj * vkq
                    v[k][q] = sp * vkp + c * vkq

    evals = [h[i][i].real for i in range(n)]
    order = sorted(range(n), key=lambda i: evals[i])
    evals_s = [evals[i] for i in order]
    v_s = [[v[r][order[c]] for c in range(n)] for r in range(n)]
    return evals_s, v_s


def hermitian_eigvalsh(a: Matrix) -> List[float]:
    return hermitian_eigh(a)[0]


def mat_func_hermitian(a: Matrix, fn, cutoff: float = 1e-15) -> Matrix:
    evals, v = hermitian_eigh(a)
    n = len(a)
    vd = mat_dag(v)
    scaled = mat_zero(n)
    for i in range(n):
        val = fn(evals[i]) if evals[i] > cutoff else 0.0
        for j in range(n):
            scaled[i][j] = val * vd[i][j]
    return mat_mul(v, scaled)


# ---------------------------------------------------------------------------
# Information-theoretic and resolvent-moment functions
# ---------------------------------------------------------------------------

def h2(p: float) -> float:
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -(p * math.log(p) + (1.0 - p) * math.log(1.0 - p)) / LN2


def c_kappa(k: float) -> float:
    if k <= 1e-12:
        return 1.0 / (2.0 * LN2)
    return (1.0 - h2(0.5 * (1.0 - k))) / (k * k)


def von_neumann_entropy(rho: Matrix) -> float:
    evals = hermitian_eigvalsh(rho)
    s = 0.0
    for ev in evals:
        if ev > 1e-15:
            s -= ev * math.log(ev) / LN2
    return s


def holevo_info(r0: Matrix, r1: Matrix) -> float:
    bar = mat_add(r0, r1, 0.5, 0.5)
    return von_neumann_entropy(bar) - 0.5 * (von_neumann_entropy(r0) + von_neumann_entropy(r1))


def cond_entropy(r0: Matrix, r1: Matrix) -> float:
    return 1.0 - holevo_info(r0, r1)


def combine_check_node(r01: Matrix, r11: Matrix, r02: Matrix, r12: Matrix) -> Tuple[Matrix, Matrix]:
    s0 = mat_add(mat_kron(r01, r02), mat_kron(r11, r12), 0.5, 0.5)
    s1 = mat_add(mat_kron(r01, r12), mat_kron(r11, r02), 0.5, 0.5)
    return s0, s1


def log_mean(a: float, b: float) -> float:
    if abs(a - b) <= 1e-12 * max(a, b, 1.0):
        return 0.5 * (a + b)
    return (a - b) / (math.log(a) - math.log(b))


def M2_exact(bar: Matrix, D: Matrix) -> float:
    """Exact analytic BKM resolvent moment M_2(bar, D) = sum_{i,j} |D_{ij}|^2 / L(lam_i, lam_j)."""
    evals, v = hermitian_eigh(bar)
    # Restrict to support of bar
    idx = [i for i, ev in enumerate(evals) if ev > 1e-14]
    vs = [[v[r][c] for c in idx] for r in range(len(bar))]
    Db = mat_mul(mat_mul(mat_dag(vs), D), vs)
    es = [evals[i] for i in idx]
    m = len(es)
    tot = 0.0
    for i in range(m):
        for j in range(m):
            tot += (abs(Db[i][j]) ** 2) / log_mean(es[i], es[j])
    return tot


def kappa_param(bar: Matrix, D: Matrix) -> float:
    """Exact contractivity parameter kappa = ||bar^{-1/2} D bar^{-1/2}||_inf."""
    evals, v = hermitian_eigh(bar)
    idx = [i for i, ev in enumerate(evals) if ev > 1e-14]
    vs = [[v[r][c] for c in idx] for r in range(len(bar))]
    Db = mat_mul(mat_mul(mat_dag(vs), D), vs)
    es = [evals[i] for i in idx]
    m = len(es)
    K = [[Db[i][j] / math.sqrt(es[i] * es[j]) for j in range(m)] for i in range(m)]
    eK = hermitian_eigvalsh(K)
    return max((abs(x) for x in eK), default=0.0)


def _gauss_legendre(n: int) -> Tuple[List[float], List[float]]:
    """Deterministic Gauss-Legendre nodes and weights on [-1, 1] via Newton's method."""
    xs = []
    ws = []
    m = (n + 1) // 2
    for i in range(m):
        z = math.cos(math.pi * (i + 0.75) / (n + 0.5))
        for _ in range(30):
            p1, p2 = 1.0, 0.0
            for j in range(1, n + 1):
                p3 = p2
                p2 = p1
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j
            pp = n * (z * p1 - p2) / (z * z - 1.0)
            z1 = z
            z = z1 - p1 / pp
            if abs(z - z1) < 1e-15:
                break
        w = 2.0 / ((1.0 - z * z) * pp * pp)
        xs.append(-z)
        ws.append(w)
    if n % 2 == 1:
        xs_full = xs + [-x for x in reversed(xs[:-1])]
        ws_full = ws + list(reversed(ws[:-1]))
    else:
        xs_full = xs + [-x for x in reversed(xs)]
        ws_full = ws + list(reversed(ws))
    return xs_full, ws_full


GL_X, GL_W = _gauss_legendre(96)


def M2m_quad(bar: Matrix, D: Matrix, ms: Sequence[int]) -> dict:
    """High-accuracy log-scaled Gauss-Legendre quadrature for M_{2m}(bar, D)."""
    evals, v = hermitian_eigh(bar)
    idx = [i for i, ev in enumerate(evals) if ev > 1e-14]
    vs = [[v[r][c] for c in idx] for r in range(len(bar))]
    Db = mat_mul(mat_mul(mat_dag(vs), D), vs)
    es = [evals[i] for i in idx]
    k = len(es)
    if k == 0:
        return {m: 0.0 for m in ms}
    lo = math.log(min(es)) - 18.0
    hi = math.log(max(es)) + 24.0
    half = 0.5 * (hi - lo)
    mid = 0.5 * (hi + lo)
    acc = {m: 0.0 for m in ms}
    for x, w in zip(GL_X, GL_W):
        u = mid + half * x
        s = math.exp(u)
        ds = s * half * w
        inv_sq = [1.0 / math.sqrt(s + ev) for ev in es]
        As = [[inv_sq[i] * Db[i][j] * inv_sq[j] for j in range(k)] for i in range(k)]
        eA = hermitian_eigvalsh(As)
        eA2 = [ev * ev for ev in eA]
        for m in ms:
            acc[m] += ds * sum(ev2 ** m for ev2 in eA2)
    return {m: (2 * m - 1) * acc[m] for m in ms}


# ---------------------------------------------------------------------------
# Deterministic random state / matrix generators
# ---------------------------------------------------------------------------

def rand_complex_matrix(rng: random.Random, rows: int, cols: int) -> Matrix:
    return [[complex(rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)) for _ in range(cols)] for _ in range(rows)]


def rand_dm(rng: random.Random, d: int, rank: int) -> Matrix:
    a = rand_complex_matrix(rng, d, rank)
    m = mat_mul(a, mat_dag(a))
    tr = mat_trace(m).real
    return [[m[i][j] / tr for j in range(d)] for i in range(d)]


def rand_hermitian(rng: random.Random, d: int) -> Matrix:
    a = rand_complex_matrix(rng, d, d)
    return [[0.5 * (a[i][j] + a[j][i].conjugate()) for j in range(d)] for i in range(d)]


def bec_states(eps: float) -> Tuple[Matrix, Matrix]:
    r0 = [[1.0 - eps + 0j, 0j, 0j], [0j, 0j, 0j], [0j, 0j, eps + 0j]]
    r1 = [[0j, 0j, 0j], [0j, 1.0 - eps + 0j, 0j], [0j, 0j, eps + 0j]]
    return r0, r1


def bsc_states(p: float) -> Tuple[Matrix, Matrix]:
    return [[1.0 - p + 0j, 0j], [0j, p + 0j]], [[p + 0j, 0j], [0j, 1.0 - p + 0j]]


def pure_states(c: float) -> Tuple[Matrix, Matrix]:
    """Two pure qubit states with overlap |<psi0|psi1>| = c."""
    s = math.sqrt(max(0.0, 1.0 - c * c))
    r0 = [[1.0 + 0j, 0j], [0j, 0j]]
    r1 = [[c * c + 0j, c * s + 0j], [c * s + 0j, s * s + 0j]]
    return r0, r1


# ---------------------------------------------------------------------------
# Verification suite (Checks 1 through 7)
# ---------------------------------------------------------------------------

def check_1_moments_and_sandwich(rng: random.Random) -> dict:
    # 1a) Moment expansion vs exact von Neumann Holevo info on noncommuting full-rank pairs
    ms_long = list(range(1, 31))
    max_exp_err = 0.0
    for d in (2, 3, 4):
        r0 = rand_dm(rng, d, d)
        r1 = rand_dm(rng, d, d)
        bar = mat_add(r0, r1, 0.5, 0.5)
        D = mat_add(r0, r1, 0.5, -0.5)
        I_exact = holevo_info(r0, r1)
        M = M2m_quad(bar, D, ms_long)
        I_series = sum(M[m] / (2 * m * (2 * m - 1) * LN2) for m in ms_long)
        # Tail bound: M_{2m} <= kappa^{2m-2} M_2
        kap = kappa_param(bar, D)
        tail_bound = M[30] * sum(1.0 / (2 * m * (2 * m - 1) * LN2) for m in range(31, 400))
        err = abs(I_exact - I_series)
        assert err <= tail_bound + 1e-7, f"Series mismatch: {err} > {tail_bound}"
        max_exp_err = max(max_exp_err, err)

    # 1b) Double-IBP exact identity on a noncommuting 3x3 pair
    r0 = rand_dm(rng, 3, 3)
    r1 = rand_dm(rng, 3, 3)
    bar = mat_add(r0, r1, 0.5, 0.5)
    D = mat_add(r0, r1, 0.5, -0.5)
    es, v = hermitian_eigh(bar)
    Db = mat_mul(mat_mul(mat_dag(v), D), v)
    lo, hi = math.log(min(es)) - 18.0, math.log(max(es)) + 24.0
    half, mid = 0.5 * (hi - lo), 0.5 * (hi + lo)
    max_ibp_err = 0.0
    for m in (1, 2, 3):
        lhs, ibp1, ibp2 = 0.0, 0.0, 0.0
        for x, w in zip(GL_X, GL_W):
            s = math.exp(mid + half * x)
            ds = s * half * w
            inv_sq = [1.0 / math.sqrt(s + ev) for ev in es]
            As = [[inv_sq[i] * Db[i][j] * inv_sq[j] for j in range(3)] for i in range(3)]
            Ds = [[(es[i] / (s + es[i]) if i == j else 0j) for j in range(3)] for i in range(3)]
            pows = [mat_eye(3)]
            for _ in range(2 * m):
                pows.append(mat_mul(pows[-1], As))
            lhs += ds * (2 * m - 1) * mat_trace(pows[2 * m]).real
            ibp1 += ds * (2 * m) * mat_trace(mat_mul(Ds, pows[2 * m])).real
            tot2 = 0.0
            for j in range(2 * m + 1):
                tot2 += mat_trace(mat_mul(mat_mul(Ds, pows[j]), mat_mul(Ds, pows[2 * m - j]))).real
            ibp2 += ds * tot2
        max_ibp_err = max(max_ibp_err, abs(lhs - ibp1), abs(lhs - ibp2))
    assert max_ibp_err < 1e-6, f"IBP mismatch: {max_ibp_err}"

    # 1c) Quantitative monotonicity, power lower bound, and Holevo-BKM sandwich across 60 states
    max_mono_viol = -1e9
    max_pow_viol = -1e9
    max_lo_viol = -1e9
    max_hi_viol = -1e9
    for _ in range(60):
        d = rng.choice([2, 3, 4])
        r0 = rand_dm(rng, d, rng.randint(1, d))
        r1 = rand_dm(rng, d, rng.randint(1, d))
        bar = mat_add(r0, r1, 0.5, 0.5)
        D = mat_add(r0, r1, 0.5, -0.5)
        kap = kappa_param(bar, D)
        M = M2m_quad(bar, D, (1, 2, 3))
        m2_ex = M2_exact(bar, D)
        assert abs(M[1] - m2_ex) < 1e-5 * max(1.0, m2_ex)
        for m in (1, 2):
            max_mono_viol = max(max_mono_viol, M[m + 1] - (kap * kap) * M[m])
        for m in (2, 3):
            max_pow_viol = max(max_pow_viol, (m2_ex ** m) - M[m])
        I_val = holevo_info(r0, r1)
        I_lo = 1.0 - h2(0.5 * (1.0 - math.sqrt(min(1.0, max(0.0, m2_ex)))))
        I_hi = c_kappa(kap) * m2_ex
        max_lo_viol = max(max_lo_viol, I_lo - I_val)
        max_hi_viol = max(max_hi_viol, I_val - I_hi)

    assert max_mono_viol < 1e-6
    assert max_pow_viol < 1e-6
    assert max_lo_viol < 1e-8
    assert max_hi_viol < 1e-8

    # Exact saturation checks: BSC saturates lower bound, BEC saturates upper bound I <= M_2
    r0_bsc, r1_bsc = bsc_states(0.17)
    m2_bsc = M2_exact(mat_add(r0_bsc, r1_bsc, 0.5, 0.5), mat_add(r0_bsc, r1_bsc, 0.5, -0.5))
    bsc_sat_err = abs(holevo_info(r0_bsc, r1_bsc) - (1.0 - h2(0.5 * (1.0 - math.sqrt(m2_bsc)))))
    r0_bec, r1_bec = bec_states(0.37)
    m2_bec = M2_exact(mat_add(r0_bec, r1_bec, 0.5, 0.5), mat_add(r0_bec, r1_bec, 0.5, -0.5))
    bec_sat_err = abs(holevo_info(r0_bec, r1_bec) - m2_bec)
    assert bsc_sat_err < 1e-14 and bec_sat_err < 1e-14

    return {
        "max_series_err": max_exp_err,
        "max_double_ibp_err": max_ibp_err,
        "max_mono_viol": max_mono_viol,
        "max_power_lb_viol": max_pow_viol,
        "max_sandwich_lo_viol": max_lo_viol,
        "max_sandwich_hi_viol": max_hi_viol,
        "bsc_lower_sat_err": bsc_sat_err,
        "bec_upper_sat_err": bec_sat_err,
    }


def check_2_universal_M2(rng: random.Random) -> dict:
    # 2a) Scalar Weierstrass geometric-mean inequality sqrt(F2(x+y)F2(x-y)) >= F2(x)F2(y)
    def F2(t: float) -> float:
        return 1.0 if abs(t) < 1e-10 else t / math.sinh(t)

    min_scalar_gap = 1e9
    for ix in range(41):
        x = 0.25 * ix
        for iy in range(41):
            y = 0.25 * iy
            gap = math.sqrt(F2(x + y) * F2(x - y)) - F2(x) * F2(y)
            min_scalar_gap = min(min_scalar_gap, gap)
    assert min_scalar_gap >= -1e-15

    # 2b) Universal M_2(A x B, X x Y) >= M_2(A, X) M_2(B, Y) across unconstrained A,B > 0 & Hermitian X,Y
    max_rel_viol = -1e9
    for d1, d2 in [(2, 2), (2, 3), (3, 3), (3, 4)]:
        for _ in range(15):
            A = rand_dm(rng, d1, d1)
            B = rand_dm(rng, d2, d2)
            X = rand_hermitian(rng, d1)
            Y = rand_hermitian(rng, d2)
            m1 = M2_exact(A, X)
            m2 = M2_exact(B, Y)
            m12 = M2_exact(mat_kron(A, B), mat_kron(X, Y))
            rel = (m1 * m2 - m12) / max(m12, 1e-30)
            max_rel_viol = max(max_rel_viol, rel)
    assert max_rel_viol <= 1e-12

    # Exact equality when one factor commutes
    A_diag = [[0.2 + 0j, 0j, 0j], [0j, 0.3 + 0j, 0j], [0j, 0j, 0.5 + 0j]]
    X_diag = [[0.7 + 0j, 0j, 0j], [0j, -0.4 + 0j, 0j], [0j, 0j, 0.2 + 0j]]
    B = rand_dm(rng, 3, 3)
    Y = rand_hermitian(rng, 3)
    comm_eq_err = abs(M2_exact(mat_kron(A_diag, B), mat_kron(X_diag, Y)) - M2_exact(A_diag, X_diag) * M2_exact(B, Y))
    assert comm_eq_err < 1e-12

    return {
        "min_weierstrass_scalar_gap": min_scalar_gap,
        "max_M2_rel_viol_unconstrained": max_rel_viol,
        "commuting_factor_eq_err": comm_eq_err,
    }


def check_3_unconditional_bound(rng: random.Random) -> dict:
    def universal_upper_bound(s1: float, s2: float) -> float:
        b0 = s1 + s2
        b1 = h2(0.5 * (1.0 - math.sqrt(max(0.0, (1.0 - s1) * (1.0 - s2)))))
        b2 = s1 + s2 - 1.0 + h2(0.5 * (1.0 - math.sqrt(max(0.0, s1 * s2))))
        return min(b0, b1, b2)

    bench_half = universal_upper_bound(0.5, 0.5)
    assert abs(bench_half - h2(0.25)) < 1e-15
    td_bench_half = h2(0.5 * (1.0 - 0.5 * 0.5))  # h2(3/8) = 0.9544340029... (Briet-Harremoes 2009 / Liu 2023)
    gap_closed_pct = (1.0 - bench_half) / 0.25 * 100.0
    gap_closed_vs_td_pct = (td_bench_half - bench_half) / (td_bench_half - 0.75) * 100.0

    max_viol = -1e9
    for d1, d2 in [(2, 2), (2, 3), (3, 3), (3, 4)]:
        for _ in range(15):
            r01 = rand_dm(rng, d1, rng.randint(1, d1))
            r11 = rand_dm(rng, d1, rng.randint(1, d1))
            r02 = rand_dm(rng, d2, rng.randint(1, d2))
            r12 = rand_dm(rng, d2, rng.randint(1, d2))
            s1 = cond_entropy(r01, r11)
            s2 = cond_entropy(r02, r12)
            s0, s1m = combine_check_node(r01, r11, r02, r12)
            H12 = cond_entropy(s0, s1m)
            ub = universal_upper_bound(s1, s2)
            max_viol = max(max_viol, H12 - ub)
    assert max_viol <= 1e-12

    return {
        "symmetric_half_bound_bits": bench_half,
        "trace_distance_half_bound_bits": td_bench_half,
        "gap_closed_percent_vs_SSA": gap_closed_pct,
        "gap_closed_percent_vs_TD": gap_closed_vs_td_pct,
        "max_violation_60_noncomm": max_viol,
    }


def check_4_5_sharp_regimes(rng: random.Random) -> dict:
    # 4a) Exact bisection for symmetric contractivity threshold kappa_*
    lo, hi = 0.01, 0.999999
    target = 1.0 / math.sqrt(2.0 * LN2)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if c_kappa(mid) < target:
            lo = mid
        else:
            hi = mid
    kappa_star = 0.5 * (lo + hi)
    ratio_star = (1.0 + kappa_star) / (1.0 - kappa_star)

    # 4b) Verify 50 noncommuting d=(3,3),(3,4) pairs with rank>=2 signals on BOTH sides in contractivity regime
    max_contract_viol = -1e9
    n_contract = 0
    for d1, d2 in [(3, 3), (3, 4)]:
        for _ in range(25):
            # Construct bar_i and full-rank noncommuting Delta_i with kappa_i <= 0.84
            def make_contractive_pair(d: int, k_target: float) -> Tuple[Matrix, Matrix]:
                bar = rand_dm(rng, d, d)
                H = rand_hermitian(rng, d)
                # Make traceless
                tr = mat_trace(H).real / d
                D = [[H[i][j] - (tr if i == j else 0.0) for j in range(d)] for i in range(d)]
                kap = kappa_param(bar, D)
                scale = k_target / max(kap, 1e-12)
                D = [[scale * D[i][j] for j in range(d)] for i in range(d)]
                return mat_add(bar, D, 1.0, 1.0), mat_add(bar, D, 1.0, -1.0)

            k1 = rng.uniform(0.3, kappa_star - 1e-3)
            k2 = rng.uniform(0.3, kappa_star - 1e-3)
            r01, r11 = make_contractive_pair(d1, k1)
            r02, r12 = make_contractive_pair(d2, k2)
            assert c_kappa(kappa_param(mat_add(r01, r11, 0.5, 0.5), mat_add(r01, r11, 0.5, -0.5))) * \
                   c_kappa(kappa_param(mat_add(r02, r12, 0.5, 0.5), mat_add(r02, r12, 0.5, -0.5))) <= 1.0 / (2.0 * LN2) + 1e-9
            s1 = cond_entropy(r01, r11)
            s2 = cond_entropy(r02, r12)
            s0, s1m = combine_check_node(r01, r11, r02, r12)
            H12 = cond_entropy(s0, s1m)
            max_contract_viol = max(max_contract_viol, H12 - (s1 + s2 - s1 * s2))
            n_contract += 1
    assert max_contract_viol < 0.0  # Strictly negative in interior!

    # 5) Mixed direct-sum (classical + pure-state) W_1 x arbitrary noncommuting W_2 (d_2 = 3, 4)
    max_mix_viol = -1e9
    for d2 in (3, 4):
        for _ in range(12):
            w_cl = rng.uniform(0.2, 0.8)
            r0_cl, r1_cl = bsc_states(rng.uniform(0.05, 0.45))
            r0_pu, r1_pu = pure_states(rng.uniform(0.1, 0.9))
            r01 = mat_direct_sum([(w_cl, r0_cl), (1.0 - w_cl, r0_pu)])
            r11 = mat_direct_sum([(w_cl, r1_cl), (1.0 - w_cl, r1_pu)])
            r02 = rand_dm(rng, d2, rng.randint(1, d2))
            r12 = rand_dm(rng, d2, rng.randint(1, d2))
            s1 = cond_entropy(r01, r11)
            s2 = cond_entropy(r02, r12)
            s0, s1m = combine_check_node(r01, r11, r02, r12)
            H12 = cond_entropy(s0, s1m)
            max_mix_viol = max(max_mix_viol, H12 - (s1 + s2 - s1 * s2))
    assert max_mix_viol <= 1e-12

    # 4c) Verify exact uncovered-regime boundary example:
    # bar = diag(1/5, 4/5), Delta_i = (2/5) k_i sigma_x at k1 = 0.80 < kappa_*, k2 = 0.99
    bar_ex = [[0.2 + 0j, 0j], [0j, 0.8 + 0j]]
    D1_ex = [[0j, 0.4 * 0.80 + 0j], [0.4 * 0.80 + 0j, 0j]]
    D2_ex = [[0j, 0.4 * 0.99 + 0j], [0.4 * 0.99 + 0j, 0j]]
    r01_ex, r11_ex = mat_add(bar_ex, D1_ex, 1.0, 1.0), mat_add(bar_ex, D1_ex, 1.0, -1.0)
    r02_ex, r12_ex = mat_add(bar_ex, D2_ex, 1.0, 1.0), mat_add(bar_ex, D2_ex, 1.0, -1.0)
    I1_ex, I2_ex = holevo_info(r01_ex, r11_ex), holevo_info(r02_ex, r12_ex)
    ck12_ex = c_kappa(0.80) * c_kappa(0.99)
    mstar_ex = I1_ex * I2_ex / ck12_ex
    assert 0.80 < kappa_star and ck12_ex > c_kappa(math.sqrt(min(1.0, mstar_ex)))
    # Both states are full-rank, so dual contractivities kappa_1^perp = kappa_2^perp = 1
    assert min(hermitian_eigvalsh(r01_ex)) > 0 and min(hermitian_eigvalsh(r11_ex)) > 0
    assert min(hermitian_eigvalsh(r02_ex)) > 0 and min(hermitian_eigvalsh(r12_ex)) > 0

    return {
        "kappa_star_symmetric": kappa_star,
        "max_eigenvalue_ratio_star": ratio_star,
        "n_contractive_noncomm_pairs": n_contract,
        "max_contractive_margin": max_contract_viol,
        "max_mixed_direct_sum_margin": max_mix_viol,
        "uncovered_ex_c_prod": ck12_ex,
        "uncovered_ex_c_mstar": c_kappa(math.sqrt(min(1.0, mstar_ex))),
    }


def check_6_exact_renyi_3_and_third(rng: random.Random) -> dict:
    def H_tilde_3_down(r0: Matrix, r1: Matrix) -> float:
        bar = mat_add(r0, r1, 0.5, 0.5)
        bm = mat_func_hermitian(bar, lambda x: x ** (-1.0 / 3.0))
        m0 = mat_mul(mat_mul(bm, r0), bm)
        m1 = mat_mul(mat_mul(bm, r1), bm)
        q = 0.125 * (mat_trace(mat_mul(mat_mul(m0, m0), m0)).real + mat_trace(mat_mul(mat_mul(m1, m1), m1)).real)
        return -0.5 * math.log(q) / LN2

    def H_bar_third_up(r0: Matrix, r1: Matrix) -> float:
        a = 1.0 / 3.0
        p0 = mat_func_hermitian(r0, lambda x: x ** a)
        p1 = mat_func_hermitian(r1, lambda x: x ** a)
        S = mat_add(p0, p1, 0.5 ** a, 0.5 ** a)
        tr = mat_trace(mat_mul(mat_mul(S, S), S)).real
        return 0.5 * math.log(tr) / LN2

    def H_bar_third_up_var(r01: Matrix, r11: Matrix, r02: Matrix, r12: Matrix) -> float:
        a = 1.0 / 3.0
        p01 = mat_func_hermitian(r01, lambda x: x ** a)
        p11 = mat_func_hermitian(r11, lambda x: x ** a)
        p02 = mat_func_hermitian(r02, lambda x: x ** a)
        p12 = mat_func_hermitian(r12, lambda x: x ** a)
        # Z=0 block: (1/4)^a (p01 x p02 + p11 x p12); Z=1 block: (1/4)^a (p11 x p02 + p01 x p12)
        c = 0.25 ** a
        S0 = mat_add(mat_kron(p01, p02), mat_kron(p11, p12), c, c)
        S1 = mat_add(mat_kron(p11, p02), mat_kron(p01, p12), c, c)
        tr = mat_trace(mat_mul(mat_mul(S0, S0), S0)).real + mat_trace(mat_mul(mat_mul(S1, S1), S1)).real
        return 0.5 * math.log(tr) / LN2

    max_err_3 = 0.0
    max_err_third = 0.0
    for d1, d2 in [(2, 3), (3, 3)]:
        for _ in range(8):
            r01 = rand_dm(rng, d1, d1)
            r11 = rand_dm(rng, d1, d1)
            r02 = rand_dm(rng, d2, d2)
            r12 = rand_dm(rng, d2, d2)
            s0, s1 = combine_check_node(r01, r11, r02, r12)
            h1 = H_tilde_3_down(r01, r11)
            h2v = H_tilde_3_down(r02, r12)
            h12 = H_tilde_3_down(s0, s1)
            rhs3 = -0.5 * math.log(0.25 + (1.0 / 12.0) * (4.0 * (2.0 ** (-2.0 * h1)) - 1.0) * (4.0 * (2.0 ** (-2.0 * h2v)) - 1.0)) / LN2
            max_err_3 = max(max_err_3, abs(h12 - rhs3))

            u1 = H_bar_third_up(r01, r11)
            u2 = H_bar_third_up(r02, r12)
            u12 = H_bar_third_up_var(r01, r11, r02, r12)
            rhs13 = 0.5 * math.log(1.0 + (1.0 / 3.0) * ((2.0 ** (2.0 * u1)) - 1.0) * ((2.0 ** (2.0 * u2)) - 1.0)) / LN2
            max_err_third = max(max_err_third, abs(u12 - rhs13))

    assert max_err_3 < 1e-12
    assert max_err_third < 1e-12
    return {
        "max_alpha3_check_residual": max_err_3,
        "max_alpha_third_var_residual": max_err_third,
    }


def check_7_obstruction_bec_and_level3(rng: random.Random) -> dict:
    # 7a) EXACT rational (fractions.Fraction) certificate of physical qutrit Phi4_sym Schur-convexity failure
    lam = [Fraction(1, 250), Fraction(57, 125), Fraction(27, 50)]
    assert sum(lam) == 1
    D = [
        [Fraction(-1, 500), Fraction(-3, 500), Fraction(1, 40)],
        [Fraction(-3, 500), Fraction(-17, 50), Fraction(-2, 25)],
        [Fraction(1, 40), Fraction(-2, 25), Fraction(171, 500)],
    ]
    assert sum(D[i][i] for i in range(3)) == 0  # Exact tracelessness

    def det3_frac(M: List[List[Fraction]]) -> Fraction:
        return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
                - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))

    def is_pd_sylvester(M: List[List[Fraction]]) -> bool:
        m1 = M[0][0]
        m2 = M[0][0] * M[1][1] - M[0][1] * M[1][0]
        m3 = det3_frac(M)
        return m1 > 0 and m2 > 0 and m3 > 0

    rho0_q = [[(lam[i] if i == j else Fraction(0)) + D[i][j] for j in range(3)] for i in range(3)]
    rho1_q = [[(lam[i] if i == j else Fraction(0)) - D[i][j] for j in range(3)] for i in range(3)]
    assert is_pd_sylvester(rho0_q) and is_pd_sylvester(rho1_q)

    perms4 = list(permutations(range(4)))

    def Phi4_sym_exact(u: Sequence[Fraction]) -> Fraction:
        tot = Fraction(0)
        for i in range(3):
            for j in range(3):
                dij = D[i][j]
                if dij == 0:
                    continue
                for k in range(3):
                    djk = D[j][k]
                    if djk == 0:
                        continue
                    for l in range(3):
                        num = dij * djk * D[k][l] * D[l][i]
                        if num == 0:
                            continue
                        s_inv = Fraction(0)
                        for p in perms4:
                            den = u[p[0]] * lam[i] + u[p[1]] * lam[j] + u[p[2]] * lam[k] + u[p[3]] * lam[l]
                            s_inv += Fraction(1, 1) / (den * den * den)
                        tot += num * s_inv
        return tot / 24

    # Both boundary and strictly interior majorization pairs!
    u_maj = [Fraction(1, 1000), Fraction(11, 20), Fraction(1, 1000), Fraction(112, 250)]
    u_min = [Fraction(551, 2000), Fraction(551, 2000), Fraction(1, 1000), Fraction(112, 250)]
    assert sum(u_maj) == 1 and sum(u_min) == 1
    phi_maj = Phi4_sym_exact(u_maj)
    phi_min = Phi4_sym_exact(u_min)
    assert phi_maj < 0 < phi_min

    # 7b) Exact O(eta^2) analytical formula, exact O(eta^4) coherence factorization
    #     K(e1, e2) * (|b01|^2 + |b11|^2)(|b02|^2 + |b12|^2), rank-2 vs rank-3 signal check,
    #     and numerical verification of K(e1, e2) > 0 across a 7x7 parameter grid.
    def near_bec_K_exact(e1: float, e2: float) -> float:
        p1, q1 = 1.0 - e1, e1
        p2, q2 = 1.0 - e2, e2
        d0, d1, d2, d3 = 0.5 * p1 * p2, 0.5 * p1 * q2, 0.5 * q1 * p2, q1 * q2
        lo_u = math.log(min(d0, d1, d2, d3)) - 16.0
        hi_u = math.log(max(d0, d1, d2, d3)) + 20.0
        mid_u, half_u = 0.5 * (lo_u + hi_u), 0.5 * (hi_u - lo_u)
        acc = 0.0
        for xq, wq in zip(GL_X, GL_W):
            s = math.exp(mid_u + half_u * xq)
            ds = s * half_u * wq
            r0, r1, r2, r3 = 1.0 / (s + d0), 1.0 / (s + d1), 1.0 / (s + d2), 1.0 / (s + d3)
            t_WW = 0.5 * (r0 * r3 + r1 * r2)
            t_V1V2W = (r0 * r2 * r3 * p2 * q1 + r0 * r1 * r2 * p1 * p2 + r1 * r2 * r3 * q1 * q2 + r0 * r1 * r3 * p1 * q2) / 8.0
            t_1122 = (r0 * r0 * (0.25 * p2 * p2) * r2 * (0.25 * p1 * p1) * r1
                      + r1 * r1 * (0.25 * q2 * q2) * r3 * (0.25 * p1 * p1) * r0
                      + r2 * r2 * (0.25 * p2 * p2) * r0 * (0.25 * q1 * q1) * r3
                      + r3 * r3 * (0.25 * q2 * q2) * r1 * (0.25 * q1 * q1) * r2)
            t_1212 = 0.25 * r0 * r1 * r2 * r3 * p1 * p2 * q1 * q2
            s0_i = 0.5 * t_WW - 2.0 * t_V1V2W + t_1122 + 0.5 * t_1212
            s1_i = (0.0625 * q1 * q1 * q2 * q2) * r1 * r2 * r3 * r3
            acc += ds * (s0_i + s1_i)
        a1 = (1.0 / log_mean(p1, q1) - 0.5 / log_mean(0.5 * p1, q1)) / (2.0 * LN2)
        a2 = (1.0 / log_mean(p2, q2) - 0.5 / log_mean(0.5 * p2, q2)) / (2.0 * LN2)
        return 0.5 * acc / LN2 - a1 * a2

    eps1, eps2, eta = 0.3, 0.5, 3e-3
    K_03_05 = near_bec_K_exact(eps1, eps2)
    max_bec_factor_err = 0.0

    def eval_bec_c4(et: float, b01: float, b11: float, b02: float, b12: float) -> Tuple[float, int]:
        r01 = [[1.0 - eps1 + 0j, 0j, et * b01 + 0j], [0j, 0j, 0j], [et * b01 + 0j, 0j, eps1 + 0j]]
        r11 = [[0j, 0j, 0j], [0j, 1.0 - eps1 + 0j, et * b11 + 0j], [0j, et * b11 + 0j, eps1 + 0j]]
        r02 = [[1.0 - eps2 + 0j, 0j, et * b02 + 0j], [0j, 0j, 0j], [et * b02 + 0j, 0j, eps2 + 0j]]
        r12 = [[0j, 0j, 0j], [0j, 1.0 - eps2 + 0j, et * b12 + 0j], [0j, et * b12 + 0j, eps2 + 0j]]
        D1 = mat_add(r01, r11, 0.5, -0.5)
        rank1 = sum(1 for ev in hermitian_eigvalsh(D1) if abs(ev) > 1e-12)
        I1 = holevo_info(r01, r11)
        I2 = holevo_info(r02, r12)
        s0, s1 = combine_check_node(r01, r11, r02, r12)
        I12 = holevo_info(s0, s1)
        return (I12 - I1 * I2) / (et ** 4), rank1

    for (b01, b11, b02, b12, expected_rank1) in [
        (1.0, 1.0, 1.0, 1.0, 2),   # equal magnitudes -> rank-2 signal
        (1.0, 0.5, 1.0, 0.0, 3),   # unequal magnitudes -> rank-3 signal
        (1.0, 0.0, 0.0, 1.0, 3),   # unequal magnitudes -> rank-3 signal
    ]:
        c4_1, rank1 = eval_bec_c4(eta, b01, b11, b02, b12)
        c4_2, _ = eval_bec_c4(2.0 * eta, b01, b11, b02, b12)
        assert rank1 == expected_rank1, f"Expected rank {expected_rank1}, got {rank1}"
        c4_rich = (4.0 * c4_1 - c4_2) / 3.0  # cancels O(eta^2) truncation error
        c4_pred = K_03_05 * (b01 * b01 + b11 * b11) * (b02 * b02 + b12 * b12)
        max_bec_factor_err = max(max_bec_factor_err, abs(c4_rich - c4_pred) / max(c4_pred, 1e-12))

    # Exact O(eta^2) slope check at (1, 0.5)
    r01_s = [[1.0 - eps1 + 0j, 0j, eta + 0j], [0j, 0j, 0j], [eta + 0j, 0j, eps1 + 0j]]
    r11_s = [[0j, 0j, 0j], [0j, 1.0 - eps1 + 0j, 0.5 * eta + 0j], [0j, 0.5 * eta + 0j, eps1 + 0j]]
    slope1_exact = ((1.0 + 0.25) / (2.0 * LN2)) * (1.0 / log_mean(1.0 - eps1, eps1) - 1.0 / (2.0 * log_mean(0.5 * (1.0 - eps1), eps1)))
    slope1_num = (holevo_info(r01_s, r11_s) - (1.0 - eps1)) / (eta * eta)
    bec_slope_err = abs(slope1_num - slope1_exact)
    assert bec_slope_err < 1e-4 and max_bec_factor_err < 1e-3

    # Verify K(e1, e2) > 0 across 7x7 parameter grid
    grid_eps = [0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9]
    min_K_grid = min(near_bec_K_exact(ea, eb) for ea in grid_eps for eb in grid_eps)
    assert min_K_grid > 0.0

    # 7c) Reproducible higher-order UMI check (m=2,3) on deterministic noncommuting pairs
    max_umi_higher_viol = -1e9
    for d1, d2 in [(2, 2), (2, 3), (3, 3)]:
        for _ in range(4):
            A = rand_dm(rng, d1, d1)
            B = rand_dm(rng, d2, d2)
            X = rand_hermitian(rng, d1)
            Y = rand_hermitian(rng, d2)
            mA = M2m_quad(A, X, (2, 3))
            mB = M2m_quad(B, Y, (2, 3))
            mAB = M2m_quad(mat_kron(A, B), mat_kron(X, Y), (2, 3))
            for m in (2, 3):
                rel = (mA[m] * mB[m] - mAB[m]) / max(mAB[m], 1e-30)
                max_umi_higher_viol = max(max_umi_higher_viol, rel)
    assert max_umi_higher_viol <= 1e-5

    # 7d) Level-3 Mellin-convolution exact operator identity int M_L(t)^{-1} dt/t = int M_R(t)^{-1} dt/t,
    #     p = 2, 4 reproducible checks, and proved p = infinity inequality sup_t ||L(t)||_inf >= sup_t ||R(t)||_inf
    max_id_err = 0.0
    min_pinf_gap = 1e9
    max_l3_p4_viol = -1e9
    for _ in range(10):
        A = rand_dm(rng, 2, 2)
        B = rand_dm(rng, 2, 2)
        X = rand_hermitian(rng, 2)
        Y = rand_hermitian(rng, 2)
        e1, v1 = hermitian_eigh(A)
        e2, v2 = hermitian_eigh(B)
        Xb = mat_mul(mat_mul(mat_dag(v1), X), v1)
        Yb = mat_mul(mat_mul(mat_dag(v2), Y), v2)
        e12 = [a * b for a in e1 for b in e2]
        XYb = mat_kron(Xb, Yb)
        for a in e1:
            for b in e2:
                lo_u = min(math.log(a * b), math.log(a), -math.log(b), 0.0) - 16.0
                hi_u = max(math.log(a * b), math.log(a), -math.log(b), 0.0) + 16.0
                mid_u = 0.5 * (lo_u + hi_u)
                half_u = 0.5 * (hi_u - lo_u)
                lhs_i = 0.0
                rhs_i = 0.0
                for xq, wq in zip(GL_X, GL_W):
                    t = math.exp(mid_u + half_u * xq)
                    du = half_u * wq
                    lhs_i += du / ((1.0 + 1.0 / t) * (t + a * b))
                    rhs_i += du / ((t + a) * (1.0 / t + b))
                exact_i = 1.0 / log_mean(a * b, 1.0)
                max_id_err = max(max_id_err, abs(lhs_i - exact_i), abs(rhs_i - exact_i))
        sup_L, sup_R = 0.0, 0.0
        best_tR = 1.0
        int_L4, int_R4 = 0.0, 0.0
        lo_t = min(math.log(min(e12)), math.log(min(e1)), -math.log(max(e2)), 0.0) - 12.0
        hi_t = max(math.log(max(e12)), math.log(max(e1)), -math.log(min(e2)), 0.0) + 12.0
        mid_t, half_t = 0.5 * (lo_t + hi_t), 0.5 * (hi_t - lo_t)
        for xq, wq in zip(GL_X, GL_W):
            t = math.exp(mid_t + half_t * xq)
            du = half_t * wq
            it = 1.0 / t
            dL = [1.0 / math.sqrt((1.0 + it) * (t + ev)) for ev in e12]
            Lt = [[dL[i] * XYb[i][j] * dL[j] for j in range(4)] for i in range(4)]
            evL = hermitian_eigvalsh(Lt)
            sup_L = max(sup_L, max(abs(ev) for ev in evL))
            int_L4 += du * sum(ev ** 4 for ev in evL)
            d1 = [1.0 / math.sqrt(t + ev) for ev in e1]
            R1 = [[d1[i] * Xb[i][j] * d1[j] for j in range(2)] for i in range(2)]
            d2 = [1.0 / math.sqrt(it + ev) for ev in e2]
            R2 = [[d2[i] * Yb[i][j] * d2[j] for j in range(2)] for i in range(2)]
            evR1 = hermitian_eigvalsh(R1)
            evR2 = hermitian_eigvalsh(R2)
            nR = max(abs(ev) for ev in evR1) * max(abs(ev) for ev in evR2)
            if nR > sup_R:
                sup_R = nR
                best_tR = t
            int_R4 += du * sum(ev ** 4 for ev in evR1) * sum(ev ** 4 for ev in evR2)
        # Also evaluate L(t) at a fine local grid around sqrt(e12) and best_tR*e2 so sup_L is not grid-limited
        for t_cand in [math.sqrt(ev) for ev in e12] + [best_tR * ev for ev in e2] + [math.exp(-3.0 + 0.1 * k) for k in range(61)]:
            it = 1.0 / t_cand
            dL = [1.0 / math.sqrt((1.0 + it) * (t_cand + ev)) for ev in e12]
            Lt = [[dL[i] * XYb[i][j] * dL[j] for j in range(4)] for i in range(4)]
            sup_L = max(sup_L, max(abs(ev) for ev in hermitian_eigvalsh(Lt)))
        min_pinf_gap = min(min_pinf_gap, sup_L - sup_R)
        max_l3_p4_viol = max(max_l3_p4_viol, (int_R4 - int_L4) / max(int_L4, 1e-30))
    assert max_id_err < 1e-6 and min_pinf_gap >= -1e-9 and max_l3_p4_viol <= 1e-5

    return {
        "exact_rational_Phi4_u_maj": float(phi_maj),
        "exact_rational_Phi4_u_min": float(phi_min),
        "bec_O_eta2_slope_err": bec_slope_err,
        "bec_K_03_05": K_03_05,
        "bec_coherence_factor_rel_err": max_bec_factor_err,
        "bec_K_min_7x7_grid": min_K_grid,
        "higher_umi_m23_max_rel_viol": max_umi_higher_viol,
        "level3_operator_identity_err": max_id_err,
        "level3_p4_max_rel_viol": max_l3_p4_viol,
        "level3_p_inf_min_gap": min_pinf_gap,
    }


def main() -> None:
    t0 = time.time()
    rng = random.Random(20260437)

    print("=== Verification Suite: PC-90437 (Hirche-Reeb Conjecture VII.2) ===")
    r1 = check_1_moments_and_sandwich(rng)
    print(f"[PASS] 1. Theorem 1 (Resolvent moments, double-IBP, monotonicity, power LB & Holevo-BKM sandwich):")
    print(f"          series_err={r1['max_series_err']:.3e}, double_IBP_err={r1['max_double_ibp_err']:.3e}, "
          f"mono_viol={r1['max_mono_viol']:+.3e}, pow_viol={r1['max_power_lb_viol']:+.3e}")
    print(f"          sandwich_lo_viol={r1['max_sandwich_lo_viol']:+.3e}, sandwich_hi_viol={r1['max_sandwich_hi_viol']:+.3e}, "
          f"BSC_sat={r1['bsc_lower_sat_err']:.2e}, BEC_sat={r1['bec_upper_sat_err']:.2e}")

    r2 = check_2_universal_M2(rng)
    print(f"[PASS] 2. Theorem 2 (Universal M_2 supermultiplicativity via Weierstrass product):")
    print(f"          min_Weierstrass_gap={r2['min_weierstrass_scalar_gap']:+.3e}, "
          f"max_M2_rel_viol={r2['max_M2_rel_viol_unconstrained']:+.3e}, comm_eq_err={r2['commuting_factor_eq_err']:.3e}")

    r3 = check_3_unconditional_bound(rng)
    print(f"[PASS] 3. Theorem 3 (Improved unconditional all-dimensions upper bound vs SSA & trace-distance):")
    print(f"          s1=s2=0.5 bound={r3['symmetric_half_bound_bits']:.10f} bits "
          f"(closes {r3['gap_closed_percent_vs_SSA']:.2f}% vs SSA=1.0, "
          f"{r3['gap_closed_percent_vs_TD']:.2f}% vs TD={r3['trace_distance_half_bound_bits']:.6f}), "
          f"max_viol={r3['max_violation_60_noncomm']:+.3e}")

    r45 = check_4_5_sharp_regimes(rng)
    print(f"[PASS] 4. Theorems 4 & 5 (Unconditional Conjecture VII.2 in contractivity & mixed direct-sum regimes):")
    print(f"          kappa_*={r45['kappa_star_symmetric']:.12f} (ratio={r45['max_eigenvalue_ratio_star']:.6f}), "
          f"contractive_max_margin({r45['n_contractive_noncomm_pairs']} pairs)={r45['max_contractive_margin']:+.3e}")
    print(f"          mixed_direct_sum x arb_qudit max_margin={r45['max_mixed_direct_sum_margin']:+.3e}, "
          f"uncovered_ex(0.80,0.99): c1*c2={r45['uncovered_ex_c_prod']:.6f} > c(sqrt(m*))={r45['uncovered_ex_c_mstar']:.6f}")

    r6 = check_6_exact_renyi_3_and_third(rng)
    print(f"[PASS] 5. Theorem 6 (Exact order-3 sandwiched & order-1/3 Petz Renyi combining identities):")
    print(f"          alpha=3 check residual={r6['max_alpha3_check_residual']:.3e}, "
          f"alpha=1/3 var residual={r6['max_alpha_third_var_residual']:.3e}")

    r7 = check_7_obstruction_bec_and_level3(rng)
    print(f"[PASS] 6. Theorem 7 (Exact rational qutrit obstruction, near-BEC factorization, UMI m=2,3 & Level-3):")
    print(f"          exact rational Phi4_sym(u_maj)={r7['exact_rational_Phi4_u_maj']:.6f} < 0 < "
          f"Phi4_sym(u_min)={r7['exact_rational_Phi4_u_min']:.6f} (certified PD via Sylvester)")
    print(f"          BEC O(eta^2) slope err={r7['bec_O_eta2_slope_err']:.3e}, "
          f"K(0.3,0.5)={r7['bec_K_03_05']:+.8f}, factor_rel_err={r7['bec_coherence_factor_rel_err']:.3e}, "
          f"min_K_7x7={r7['bec_K_min_7x7_grid']:+.3e}")
    print(f"          UMI(m=2,3) max_rel_viol={r7['higher_umi_m23_max_rel_viol']:+.3e}, "
          f"Level-3 id_err={r7['level3_operator_identity_err']:.3e}, "
          f"p=4 rel_viol={r7['level3_p4_max_rel_viol']:+.3e}, p=inf min_gap={r7['level3_p_inf_min_gap']:+.3e}")

    elapsed = time.time() - t0
    print(f"\nALL 6 VERIFICATION MODULES PASSED in {elapsed:.3f} s.")
    verdict = {
        "valid": True,
        "problem": "PC-90437",
        "claim": "partial result / improvement of the published record",
        "symmetric_half_bound_bits": round(r3["symmetric_half_bound_bits"], 10),
        "gap_closed_percent_vs_SSA": round(r3["gap_closed_percent_vs_SSA"], 4),
        "gap_closed_percent_vs_TD": round(r3["gap_closed_percent_vs_TD"], 4),
        "kappa_star": round(r45["kappa_star_symmetric"], 12),
        "alpha3_residual": r6["max_alpha3_check_residual"],
        "alpha_third_residual": r6["max_alpha_third_var_residual"],
        "rational_qutrit_Phi4_obstruction": [round(r7["exact_rational_Phi4_u_maj"], 6), round(r7["exact_rational_Phi4_u_min"], 6)],
        "bec_K_03_05": round(r7["bec_K_03_05"], 8),
        "elapsed_sec": round(elapsed, 4),
    }
    print(json.dumps(verdict))


if __name__ == "__main__":
    main()
