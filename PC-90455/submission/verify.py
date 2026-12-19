#!/usr/bin/env python3
"""
Standalone, zero-dependency, pure-Python exact rational verifier for PC-90455:
Proves R_9 < 647/1000 = 0.647 (no nine non-overlapping infinite circular cylinders
of radius 0.647 can simultaneously touch the unit ball in R^3).

Method: Two-point harmonic bound on SO(3) (L = 9) with exact Sum-of-Squares (SOS)
cover certificate (k = 1, total degree 20 in quaternions q = (q0, q1, q2, q3)),
following de Oliveira Filho-Spomer-Vallentin and Matic-Radoicic-Spomer (arXiv:2610.13972v2,
Theorems 7.5, 8.4, 9.2, and 12.1).

All arithmetic in this verifier is 100% exact Python int / Fraction arithmetic.
No floating-point arithmetic is used in any proof check.
"""

import gzip
import json
import math
import os
import sys
from collections import defaultdict
from fractions import Fraction

if not __debug__:
    raise RuntimeError("Run without -O or -OO so every assertion stays active.")


# ---------------------------------------------------------------------------
# Exact multivariate polynomial arithmetic (dict[exponent_tuple, int|Fraction])
# ---------------------------------------------------------------------------
def poly_add(p1, p2, scale=1):
    out = dict(p1)
    for k, v in p2.items():
        nv = out.get(k, 0) + v * scale
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def poly_mul(p1, p2):
    out = defaultdict(int)
    for k1, v1 in p1.items():
        for k2, v2 in p2.items():
            k = tuple(a + b for a, b in zip(k1, k2))
            out[k] += v1 * v2
    return {k: v for k, v in out.items() if v != 0}


def poly_sub(p1, p2):
    return poly_add(p1, p2, scale=-1)


def fischer_inner(p1, p2):
    """Exact Fischer inner product <p1, p2>_F = sum_alpha alpha! * c_alpha * d_alpha."""
    s = 0
    for (a, b, c), v1 in p1.items():
        v2 = p2.get((a, b, c))
        if v2 is not None:
            s += math.factorial(a) * math.factorial(b) * math.factorial(c) * v1 * v2
    return s


# ---------------------------------------------------------------------------
# Check 1: Quaternion rotation R(q) & safe-zone polynomial identities
# ---------------------------------------------------------------------------
def get_R_q():
    """Exact quadratic 3x3 matrix R(q) over Z[q0, q1, q2, q3] (MRS26 Section 8.1)."""
    return [
        [
            {(2, 0, 0, 0): 1, (0, 2, 0, 0): 1, (0, 0, 2, 0): -1, (0, 0, 0, 2): -1},
            {(0, 1, 1, 0): 2, (1, 0, 0, 1): -2},
            {(0, 1, 0, 1): 2, (1, 0, 1, 0): 2},
        ],
        [
            {(0, 1, 1, 0): 2, (1, 0, 0, 1): 2},
            {(2, 0, 0, 0): 1, (0, 2, 0, 0): -1, (0, 0, 2, 0): 1, (0, 0, 0, 2): -1},
            {(0, 0, 1, 1): 2, (1, 1, 0, 0): -2},
        ],
        [
            {(0, 1, 0, 1): 2, (1, 0, 1, 0): -2},
            {(0, 0, 1, 1): 2, (1, 1, 0, 0): 2},
            {(2, 0, 0, 0): 1, (0, 2, 0, 0): -1, (0, 0, 2, 0): -1, (0, 0, 0, 2): 1},
        ],
    ]


def verify_quaternion_and_safezone_identities():
    """Verify MRS26 Lemmas 8.1 and 8.3 as exact identities in Z[q] and Z[p, q]."""
    R = get_R_q()
    q2 = {(2, 0, 0, 0): 1, (0, 2, 0, 0): 1, (0, 0, 2, 0): 1, (0, 0, 0, 2): 1}
    q4 = poly_mul(q2, q2)
    q6 = poly_mul(q4, q2)

    # 1a. R(q)^T R(q) == |q|^4 I_3
    for i in range(3):
        for j in range(3):
            acc = {}
            for k in range(3):
                acc = poly_add(acc, poly_mul(R[k][i], R[k][j]))
            expected = q4 if i == j else {}
            assert acc == expected, f"R^T R failed at ({i},{j})"

    # 1b. det(R(q)) == |q|^6
    det = poly_add(
        poly_mul(R[0][0], poly_sub(poly_mul(R[1][1], R[2][2]), poly_mul(R[1][2], R[2][1]))),
        poly_mul(R[0][1], poly_sub(poly_mul(R[1][2], R[2][0]), poly_mul(R[1][0], R[2][2]))),
    )
    det = poly_add(
        det,
        poly_mul(R[0][2], poly_sub(poly_mul(R[1][0], R[2][1]), poly_mul(R[1][1], R[2][0]))),
    )
    assert det == q6, "det(R(q)) != |q|^6"

    # 1c. R(p * q) == R(p) R(q) in Z[p0..p3, q0..q3]
    def lift_p(poly4):
        return {k + (0, 0, 0, 0): v for k, v in poly4.items()}

    def lift_q(poly4):
        return {(0, 0, 0, 0) + k: v for k, v in poly4.items()}

    p0 = {(1, 0, 0, 0, 0, 0, 0, 0): 1}
    p1 = {(0, 1, 0, 0, 0, 0, 0, 0): 1}
    p2 = {(0, 0, 1, 0, 0, 0, 0, 0): 1}
    p3 = {(0, 0, 0, 1, 0, 0, 0, 0): 1}
    qq0 = {(0, 0, 0, 0, 1, 0, 0, 0): 1}
    qq1 = {(0, 0, 0, 0, 0, 1, 0, 0): 1}
    qq2 = {(0, 0, 0, 0, 0, 0, 1, 0): 1}
    qq3 = {(0, 0, 0, 0, 0, 0, 0, 1): 1}

    pq0 = poly_sub(poly_sub(poly_sub(poly_mul(p0, qq0), poly_mul(p1, qq1)), poly_mul(p2, qq2)), poly_mul(p3, qq3))
    pq1 = poly_sub(poly_add(poly_add(poly_mul(p0, qq1), poly_mul(p1, qq0)), poly_mul(p2, qq3)), poly_mul(p3, qq2))
    pq2 = poly_sub(poly_add(poly_add(poly_mul(p0, qq2), poly_mul(p2, qq0)), poly_mul(p3, qq1)), poly_mul(p1, qq3))
    pq3 = poly_sub(poly_add(poly_add(poly_mul(p0, qq3), poly_mul(p3, qq0)), poly_mul(p1, qq2)), poly_mul(p2, qq1))
    pq = [pq0, pq1, pq2, pq3]

    # Evaluate R(p * q)
    pq_sq = [poly_mul(x, x) for x in pq]
    R_pq = [
        [
            poly_sub(poly_sub(poly_add(pq_sq[0], pq_sq[1]), pq_sq[2]), pq_sq[3]),
            poly_add(poly_mul(pq[1], pq[2]), poly_mul(pq[0], pq[3]), scale=-1),
            poly_add(poly_mul(pq[1], pq[3]), poly_mul(pq[0], pq[2])),
        ],
        [
            poly_add(poly_mul(pq[1], pq[2]), poly_mul(pq[0], pq[3])),
            poly_sub(poly_add(poly_sub(pq_sq[0], pq_sq[1]), pq_sq[2]), pq_sq[3]),
            poly_add(poly_mul(pq[2], pq[3]), poly_mul(pq[0], pq[1]), scale=-1),
        ],
        [
            poly_add(poly_mul(pq[1], pq[3]), poly_mul(pq[0], pq[2]), scale=-1),
            poly_add(poly_mul(pq[2], pq[3]), poly_mul(pq[0], pq[1])),
            poly_add(poly_sub(poly_sub(pq_sq[0], pq_sq[1]), pq_sq[2]), pq_sq[3]),
        ],
    ]
    for i in range(3):
        for j in range(3):
            if i != j:
                R_pq[i][j] = {k: 2 * v for k, v in R_pq[i][j].items()}

    Rp = [[lift_p(R[i][j]) for j in range(3)] for i in range(3)]
    Rq = [[lift_q(R[i][j]) for j in range(3)] for i in range(3)]
    for i in range(3):
        for j in range(3):
            prod = {}
            for k in range(3):
                prod = poly_add(prod, poly_mul(Rp[i][k], Rq[k][j]))
            assert prod == R_pq[i][j], f"R(p*q) != R(p)R(q) at ({i},{j})"

    # 1d. Safe-zone identities (MRS26 Lemma 8.3) for l_0 = e_3 + R e_1
    # e_1 x (R e_1) = (0, -R[2][0], R[1][0])
    nh_sq = poly_add(poly_mul(R[2][0], R[2][0]), poly_mul(R[1][0], R[1][0]))
    q01_sq = {(2, 0, 0, 0): 1, (0, 2, 0, 0): 1}
    q23_sq = {(0, 0, 2, 0): 1, (0, 0, 0, 2): 1}
    assert nh_sq == {k: 4 * v for k, v in poly_mul(q01_sq, q23_sq).items()}, "Lemma 8.3 (Nh) failed"

    # (R e_3 - |q|^2 e_3) . (e_1 x R e_1) = -R[1][2]*R[2][0] + (R[2][2] - |q|^2)*R[1][0] == -4 |q|^2 q1 q2
    r22_minus_q2 = poly_sub(R[2][2], q2)
    triple = poly_add(
        poly_mul(r22_minus_q2, R[1][0]),
        poly_mul(R[1][2], R[2][0]),
        scale=-1,
    )
    assert triple == poly_mul(q2, {(0, 1, 1, 0): -4}), "Lemma 8.3 (nh) failed"

    # ||(R e_3 - |q|^2 e_3) x e_1||^2 = (R[2][2] - |q|^2)^2 + R[1][2]^2 == 4[(q2 q3 - q0 q1)^2 + (q1^2 + q2^2)^2]
    hh_sq = poly_add(poly_mul(r22_minus_q2, r22_minus_q2), poly_mul(R[1][2], R[1][2]))
    t1 = {(0, 0, 1, 1): 1, (1, 1, 0, 0): -1}
    t2 = {(0, 2, 0, 0): 1, (0, 0, 2, 0): 1}
    rhs_hh = poly_add(poly_mul(t1, t1), poly_mul(t2, t2))
    assert hh_sq == {k: 4 * v for k, v in rhs_hh.items()}, "Lemma 8.3 (Hh) failed"


# ---------------------------------------------------------------------------
# Check 2: Exact integer solid-harmonic basis and representation blocks U^ell
# ---------------------------------------------------------------------------
def build_and_verify_harmonic_basis(ell):
    """
    Build all 2*ell+1 orthogonal integer solid harmonics of degree ell in (x,y,z),
    verify homogeneity, harmonicity (Delta f == 0), and full pairwise Fischer orthogonality.
    """
    def build_solid(m, is_sin):
        xy_poly = {}
        for j in range(m + 1):
            if (not is_sin) and (j % 2 == 0):
                sign = 1 if (j // 2) % 2 == 0 else -1
                xy_poly[(m - j, j, 0)] = Fraction(sign * math.comb(m, j))
            elif is_sin and (j % 2 == 1):
                sign = 1 if ((j - 1) // 2) % 2 == 0 else -1
                xy_poly[(m - j, j, 0)] = Fraction(sign * math.comb(m, j))

        max_k = (ell - m) // 2
        coeffs = [Fraction(1)]
        for k in range(1, max_k + 1):
            a = ell - m - 2 * k
            coeffs.append(-coeffs[-1] * Fraction((a + 2) * (a + 1), 4 * k * (k + m)))

        den_lcm = 1
        for c in coeffs:
            den_lcm = math.lcm(den_lcm, c.denominator)
        icoeffs = [int(c * den_lcm) for c in coeffs]
        g = math.gcd(*icoeffs)
        icoeffs = [c // g for c in icoeffs]

        zr_poly = {}
        rho2 = {(2, 0, 0): 1, (0, 2, 0): 1}
        rho2_pow = {(0, 0, 0): 1}
        for k in range(max_k + 1):
            a = ell - m - 2 * k
            zr_poly = poly_add(zr_poly, poly_mul(rho2_pow, {(0, 0, a): icoeffs[k]}))
            if k < max_k:
                rho2_pow = poly_mul(rho2_pow, rho2)

        full = poly_mul({k: int(v) for k, v in xy_poly.items()}, zr_poly)
        # Verify exact degree ell and Delta(full) == 0
        lap = defaultdict(int)
        for (a, b, c), v in full.items():
            assert a + b + c == ell, f"Non-homogeneous term in ell={ell}"
            if a >= 2:
                lap[(a - 2, b, c)] += v * a * (a - 1)
            if b >= 2:
                lap[(a, b - 2, c)] += v * b * (b - 1)
            if c >= 2:
                lap[(a, b, c - 2)] += v * c * (c - 1)
        assert all(v == 0 for v in lap.values()), f"Not harmonic at ell={ell}, m={m}"
        return full

    bp = [(m, 1, build_solid(m, False)) for m in range(0, ell + 1, 2)]
    bm = [(m, -1, build_solid(m, True)) for m in range(2, ell + 1, 2)]
    op = [(m, 1, build_solid(m, False)) for m in range(1, ell + 1, 2)]
    om = [(m, -1, build_solid(m, True)) for m in range(1, ell + 1, 2)]
    full_basis = bp + bm + op + om
    assert len(full_basis) == 2 * ell + 1

    # Verify full pairwise Fischer orthogonality across all 2*ell+1 basis elements
    full_weights = []
    for i, (_, _, fi) in enumerate(full_basis):
        wi = fischer_inner(fi, fi)
        assert wi > 0
        full_weights.append(wi)
        for j in range(i + 1, len(full_basis)):
            assert fischer_inner(fi, full_basis[j][2]) == 0, f"Not orthogonal at ell={ell} ({i},{j})"
    return bp, bm, full_basis, full_weights


def build_U_blocks_and_verify_span(ell, bp, bm, full_basis, full_weights):
    """
    Compute exact integer polynomial blocks U^+_{ab}(q), U^-_{ab}(q) = <f_a(x), f_b(R(q)^T x)>_F,
    and verify:
      1. Homogeneity of degree 2*ell (H1)
      2. Exact invariance of H_ell: for every basis polynomial f_b in bp union bm,
         f_b(R(q)^T x) == sum_{a=1}^{2*ell+1} (<f_a, f_b(R(q)^T .)>_F / w_a) * f_a(x)
         identically as a polynomial in (x, y, z, q0, q1, q2, q3)!
    """
    R = get_R_q()

    def xq_add(P, Q, scale=1):
        out = {k: dict(v) for k, v in P.items()}
        for xm, qp in Q.items():
            if xm in out:
                nv = poly_add(out[xm], qp, scale)
                if nv:
                    out[xm] = nv
                else:
                    del out[xm]
            else:
                nv = {k: v * scale for k, v in qp.items() if v * scale != 0}
                if nv:
                    out[xm] = nv
        return out

    def xq_mul(P, Q):
        out = defaultdict(dict)
        for x1, qp1 in P.items():
            for x2, qp2 in Q.items():
                xm = (x1[0] + x2[0], x1[1] + x2[1], x1[2] + x2[2])
                prod = poly_mul(qp1, qp2)
                if prod:
                    out[xm] = poly_add(out[xm], prod)
        return {k: v for k, v in out.items() if v}

    X = {(1, 0, 0): R[0][0], (0, 1, 0): R[1][0], (0, 0, 1): R[2][0]}
    Y = {(1, 0, 0): R[0][1], (0, 1, 0): R[1][1], (0, 0, 1): R[2][1]}
    Z = {(1, 0, 0): R[0][2], (0, 1, 0): R[1][2], (0, 0, 1): R[2][2]}

    def powers(Lpoly, max_p):
        ps = [{(0, 0, 0): {(0, 0, 0, 0): 1}}]
        for _ in range(max_p):
            ps.append(xq_mul(ps[-1], Lpoly))
        return ps

    Xp = powers(X, ell)
    Yp = powers(Y, ell)
    Zp = powers(Z, ell)

    active = full_basis
    needed = set()
    for _, _, f in active:
        needed.update(f.keys())

    mon_cache = {}
    for (a0, b0, c0) in needed:
        mon_cache[(a0, b0, c0)] = xq_mul(xq_mul(Xp[a0], Yp[b0]), Zp[c0])

    # Compute f_b(R(q)^T x) for EVERY one of the 2*ell+1 basis polynomials and verify exact span invariance
    f_rot_all = []
    for (_, _, fb) in full_basis:
        acc = {}
        for mon, coeff in fb.items():
            acc = xq_add(acc, mon_cache[mon], coeff)
        f_rot_all.append(acc)
        # Verify exact expansion: f_b(R(q)^T x) == sum_a (<f_a, acc>_F / w_a) * f_a(x)
        recon = defaultdict(lambda: defaultdict(Fraction))
        for (_, _, fa), wa in zip(full_basis, full_weights):
            proj = {}
            for mon, va in fa.items():
                if mon in acc:
                    fac = math.factorial(mon[0]) * math.factorial(mon[1]) * math.factorial(mon[2])
                    proj = poly_add(proj, acc[mon], va * fac)
            if not proj:
                continue
            for mon_x, vx in fa.items():
                for mon_q, vq in proj.items():
                    recon[mon_x][mon_q] += Fraction(vx * vq, wa)
        all_x = set(acc.keys()) | set(recon.keys())
        for mx in all_x:
            qp_acc = acc.get(mx, {})
            qp_rec = {k: v for k, v in recon.get(mx, {}).items() if v != 0}
            assert set(qp_acc.keys()) == set(qp_rec.keys()), f"Span mismatch at ell={ell}"
            for mq, va in qp_acc.items():
                assert qp_rec[mq] == Fraction(va), f"Coeff mismatch at ell={ell}"

    n_bp = len(bp)
    n_bm = len(bm)
    f_rot_map = {1: f_rot_all[:n_bp], -1: f_rot_all[n_bp:n_bp + n_bm]}

    def extract_U(f_list, rots):
        d = len(f_list)
        U = [[None] * d for _ in range(d)]
        for a in range(d):
            fa = f_list[a][2]
            for b in range(d):
                fb_r = rots[b]
                qacc = {}
                for mon, va in fa.items():
                    if mon in fb_r:
                        fac = math.factorial(mon[0]) * math.factorial(mon[1]) * math.factorial(mon[2])
                        qacc = poly_add(qacc, fb_r[mon], va * fac)
                # Verify H1 homogeneity (degree 2*ell)
                for mq in qacc:
                    assert sum(mq) == 2 * ell, f"Non-homogeneous U entry at ell={ell}"
                U[a][b] = qacc
        weights = [fischer_inner(f, f) for _, _, f in f_list]
        return U, weights

    Up, wp = extract_U(bp, f_rot_map[1])
    Um, wm = extract_U(bm, f_rot_map[-1]) if bm else ([], [])
    return (Up, wp), (Um, wm)


# ---------------------------------------------------------------------------
# Check 3: Exact integer Gershgorin diagonal-dominance PSD verification
# ---------------------------------------------------------------------------
def unpack_upper_sym(flat, d):
    assert len(flat) == d * (d + 1) // 2
    M = [[0] * d for _ in range(d)]
    idx = 0
    for i in range(d):
        for j in range(i, d):
            v = int(flat[idx])
            M[i][j] = M[j][i] = v
            idx += 1
    return M


def unpack_upper_tri(flat, d):
    assert len(flat) == d * (d + 1) // 2
    W = [[0] * d for _ in range(d)]
    idx = 0
    for i in range(d):
        for j in range(i, d):
            W[i][j] = int(flat[idx])
            idx += 1
    return W


def verify_integer_psd(M, K, W):
    """
    Verify K > 0 and E = K^2 * M - W^T W is symmetric diagonally dominant:
      E[i][i] >= sum_{j != i} |E[i][j]|  for all i.
    By Gershgorin / MRS26 Lemma 11.1 & Prop. 11.2, this proves M >= 0 exactly.
    """
    d = len(M)
    assert K > 0
    K2 = K * K
    min_margin = None
    for i in range(d):
        # Symmetry check
        for j in range(i + 1, d):
            assert M[i][j] == M[j][i]
        diag = K2 * M[i][i] - sum(W[r][i] * W[r][i] for r in range(i + 1))
        off = 0
        for j in range(d):
            if j == i:
                continue
            e_ij = K2 * M[i][j] - sum(W[r][i] * W[r][j] for r in range(min(i, j) + 1))
            off += abs(e_ij)
        margin = diag - off
        assert margin >= 0, f"Diagonal dominance failed at row {i}: diag={diag}, off={off}"
        if min_margin is None or margin < min_margin:
            min_margin = margin
    return min_margin


def monomials_of_degree(deg):
    out = []
    for e0 in range(deg + 1):
        for e1 in range(deg - e0 + 1):
            for e2 in range(deg - e0 - e1 + 1):
                out.append((e0, e1, e2, deg - e0 - e1 - e2))
    return out


def v4_char(e):
    return ((e[2] + e[3]) % 2, (e[1] + e[3]) % 2)


def eval_qpoly_exact(poly, q):
    s = Fraction(0)
    q0, q1, q2, q3 = q
    for (e0, e1, e2, e3), c in poly.items():
        s += c * (q0 ** e0) * (q1 ** e1) * (q2 ** e2) * (q3 ** e3)
    return s


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    cert_path = os.path.join(script_dir, "cert_r0647.json.gz")
    if len(sys.argv) > 1:
        cert_path = sys.argv[1]

    with gzip.open(cert_path, "rb") as f:
        cert = json.load(f)

    r_num = int(cert["r_num"])
    r_den = int(cert["r_den"])
    A_int = int(cert["tau2_A"])
    B_int = int(cert["tau2_B"])
    L = int(cert["L"])
    k = int(cert["k"])
    S_C = int(cert["S_C"])

    print(f"PC-90455 Exact Rational SOS Verifier")
    print(f"Certificate: r = {r_num}/{r_den} (= {r_num/r_den:.6f}), L = {L}, k = {k}, degree = {2*(L+k)}")

    # Verify exact relationship tau = 2r/(1+r) and tau^2 = A/B
    r_q = Fraction(r_num, r_den)
    tau_q = 2 * r_q / (1 + r_q)
    tau2_q = tau_q * tau_q
    assert tau2_q == Fraction(A_int, B_int), "tau^2 mismatch"
    assert r_q < Fraction(726, 1000), "Does not beat 0.726"
    print(f"[PASS] Exact threshold: r = {r_q}, tau = {tau_q}, tau^2 = {tau2_q}")

    # Check 1: Quaternion & safe-zone identities
    verify_quaternion_and_safezone_identities()
    print("[PASS] Check 1: R(q)^T R(q) = |q|^4 I, det R(q) = |q|^6, R(p*q) = R(p)R(q), and Lemma 8.3 safe-zone identities verified in Z[p,q].")

    # Check 2: Harmonic bases & exact span invariance for ell = 1..L
    U_table = {}
    W_table = {}
    for ell in range(1, L + 1):
        bp, bm, full_b, full_w = build_and_verify_harmonic_basis(ell)
        (Up, wp), (Um, wm) = build_U_blocks_and_verify_span(ell, bp, bm, full_b, full_w)
        U_table[(ell, 1)] = Up
        W_table[(ell, 1)] = wp
        if bm:
            U_table[(ell, -1)] = Um
            W_table[(ell, -1)] = wm
    print(f"[PASS] Check 2: All {sum(2*l+1 for l in range(1, L+1))} integer solid harmonics (ell=1..{L}) verified harmonic, Fischer-orthogonal, degree-2*ell homogeneous, and R(q)-invariant.")

    # Precompute |q|^2 powers
    q2 = {(2, 0, 0, 0): 1, (0, 2, 0, 0): 1, (0, 0, 2, 0): 1, (0, 0, 0, 2): 1}
    q2_pows = [{(0, 0, 0, 0): 1}]
    for _ in range(L + k + 1):
        q2_pows.append(poly_mul(q2_pows[-1], q2))

    # Check 3a & Check 4: Verify C_blocks PSD and exact rational trace T* < 8, assemble P(q)
    T_star = Fraction(0)
    P_exact = defaultdict(Fraction)
    c_blocks_checked = 0
    seen_c = set()
    for blk in cert["C_blocks"]:
        ell = int(blk["ell"])
        par = int(blk["par"])
        assert (ell, par) in U_table and (ell, par) not in seen_c
        seen_c.add((ell, par))
        M_diag = [int(x) for x in blk["M_diag"]]
        w = W_table[(ell, par)]
        U = U_table[(ell, par)]
        d = len(w)
        assert len(M_diag) == d and all(m > 0 for m in M_diag)
        C_int = unpack_upper_sym(blk["M_upper"], d)
        K = int(blk["K"])
        W = unpack_upper_tri(blk["W_upper"], d)
        verify_integer_psd(C_int, K, W)
        c_blocks_checked += 1

        # Trace: sum_i w_i * C_int[i][i] / (S_C * M_diag[i]^2)
        for i in range(d):
            T_star += Fraction(w[i] * C_int[i][i], S_C * M_diag[i] * M_diag[i])

        # Assemble P(q) = sum (|q|^2)^{L-ell} * C_tilde[i][j] * U[j][i](q)
        qpow = q2_pows[L - ell]
        for i in range(d):
            for j in range(d):
                ct = Fraction(C_int[i][j], S_C * M_diag[i] * M_diag[j])
                if ct == 0:
                    continue
                poly = poly_mul(qpow, U[j][i])
                for mon, v in poly.items():
                    P_exact[mon] += ct * v

    assert T_star == Fraction(int(cert["T_star_num"]), int(cert["T_star_den"])), "Stored T* mismatch"
    assert T_star < 8, f"Trace bound T* = {float(T_star)} is not < 8!"
    print(f"[PASS] Check 3a: All {c_blocks_checked} harmonic PSD blocks C_{{ell,pm}} certified positive semidefinite by exact integer Gershgorin witnesses.")
    print(f"[PASS] Check 4: Exact rational trace T* = {float(T_star):.12f} < 8  =>  1 + floor(T*) = {1 + math.floor(T_star)} <= 8.")

    # Check 3b & Check 5: Verify Sigma_blocks PSD and exact degree-2(L+k) SOS polynomial identity
    Q_h_q = {
        (0, 2, 2, 0): Fraction(4) - tau2_q,
        (2, 0, 2, 0): -tau2_q,
        (2, 0, 0, 2): -tau2_q,
        (0, 2, 0, 2): -tau2_q,
    }
    U_h_q = {
        (0, 0, 2, 2): Fraction(4), (2, 2, 0, 0): Fraction(4), (1, 1, 1, 1): Fraction(-8),
        (0, 4, 0, 0): Fraction(4), (0, 2, 2, 0): Fraction(8), (0, 0, 4, 0): Fraction(4),
    }
    for mon, v in q2_pows[2].items():
        U_h_q[mon] = U_h_q.get(mon, Fraction(0)) - tau2_q * v
    U_h_q = {m: v for m, v in U_h_q.items() if v != 0}
    UQ_h_q = defaultdict(Fraction)
    for m1, v1 in U_h_q.items():
        for m2, v2 in Q_h_q.items():
            UQ_h_q[(m1[0] + m2[0], m1[1] + m2[1], m1[2] + m2[2], m1[3] + m2[3])] += v1 * v2
    UQ_h_q = {m: v for m, v in UQ_h_q.items() if v != 0}
    mult_q = [{(0, 0, 0, 0): Fraction(1)}, U_h_q, Q_h_q, UQ_h_q]
    sig_degs = [L + k, L + k - 2, L + k - 2, L + k - 4]

    RHS_exact = defaultdict(Fraction)
    sig_blocks_checked = 0
    for blk in cert["Sig_blocks"]:
        a = int(blk["a"])
        chi = tuple(int(x) for x in blk["chi"])
        den = int(blk["den"])
        assert 0 <= a <= 3 and den > 0
        da = sig_degs[a]
        sub_mons = [m for m in monomials_of_degree(da) if v4_char(m) == chi]
        d = len(sub_mons)
        M_int = unpack_upper_sym(blk["M_upper"], d)
        K = int(blk["K"])
        W = unpack_upper_tri(blk["W_upper"], d)
        verify_integer_psd(M_int, K, W)
        sig_blocks_checked += 1

        mpoly = mult_q[a]
        for i in range(d):
            mi = sub_mons[i]
            for j in range(i, d):
                mj = sub_mons[j]
                val = Fraction(M_int[i][j] * (1 if i == j else 2), den)
                if val == 0:
                    continue
                mij = (mi[0] + mj[0], mi[1] + mj[1], mi[2] + mj[2], mi[3] + mj[3])
                for mm, vm in mpoly.items():
                    RHS_exact[(mij[0] + mm[0], mij[1] + mm[1], mij[2] + mm[2], mij[3] + mm[3])] += val * vm

    print(f"[PASS] Check 3b: All {sig_blocks_checked} SOS Gram blocks Sigma_a^(chi) certified positive semidefinite by exact integer Gershgorin witnesses.")

    # Compute exact LHS = (|q|^2)^k * G(q) = -(|q|^2)^{L+k} - (|q|^2)^k * P(q)
    LHS_exact = defaultdict(Fraction)
    for mon, v in q2_pows[L + k].items():
        LHS_exact[mon] -= Fraction(v)
    for m1, v1 in q2_pows[k].items():
        for m2, v2 in P_exact.items():
            LHS_exact[(m1[0] + m2[0], m1[1] + m2[1], m1[2] + m2[2], m1[3] + m2[3])] -= v1 * v2

    total_deg_mons = math.comb(2 * (L + k) + 3, 3)
    all_mons = set(LHS_exact.keys()) | set(RHS_exact.keys())
    nonzero_mons = 0
    for mon in all_mons:
        lv = LHS_exact.get(mon, Fraction(0))
        rv = RHS_exact.get(mon, Fraction(0))
        assert lv == rv, f"SOS polynomial identity mismatch at monomial {mon}: LHS={lv}, RHS={rv}"
        if lv != 0:
            nonzero_mons += 1
    print(f"[PASS] Check 5: Exact degree-{2*(L+k)} SOS polynomial identity (|q|^2)^{k}*G(q) == sigma_0 + sigma_1*U_h + sigma_2*Q_h + sigma_3*U_h*Q_h verified across all {total_deg_mons} monomials ({nonzero_mons} nonzero, {total_deg_mons - nonzero_mons} identically zero) with ZERO residual.")

    # Check 6: Independent non-vacuity sanity check on the exact 4-cylinder parallel square (all pairs have d^2 >= 2 > tau^2)
    # 4 parallel axes along e_1 through e_3, -e_2, -e_3, e_2:
    # Rotations about x-axis by 0, pi/2, pi, 3pi/2: q = (1,0,0,0), (1,1,0,0), (0,1,0,0), (1,-1,0,0) (unnormalized)
    sq_qs = [(1, 0, 0, 0), (1, 1, 0, 0), (0, 1, 0, 0), (1, -1, 0, 0)]
    pair_sum = Fraction(0)
    for i in range(4):
        for j in range(4):
            # Relative quaternion conj(q_i) * q_j
            w, x, y, z = sq_qs[i]
            a, b, c, d_ = sq_qs[j]
            rel = (
                w * a + x * b + y * c + z * d_,
                w * b - x * a - y * d_ + z * c,
                w * c + x * d_ - y * a - z * b,
                w * d_ - x * c + y * b - z * a,
            )
            n2 = sum(u * u for u in rel)
            val = eval_qpoly_exact(P_exact, rel) / Fraction(n2 ** L)
            if i == j:
                assert val == T_star, "Diagonal evaluation != T*"
            else:
                assert val <= -1, f"Off-diagonal pair ({i},{j}) violated F <= -1: {float(val)}"
            pair_sum += val
    assert pair_sum >= 0, f"Positive-definiteness sanity check failed: sum={float(pair_sum)}"
    print(f"[PASS] Check 6: Sanity check on 4-cylinder square packing: diagonal = T*, all 12 off-diagonals <= -1, quadratic form sum = {float(pair_sum):.6f} >= 0.")

    verdict = {
        "problem": "PC-90455",
        "valid": True,
        "claim": "improvement of the published record",
        "bound_proved": f"R_9 < {r_num}/{r_den} = {r_num/r_den:.6f}",
        "previous_upper_bound": "R_9 < 0.726 (Glazyrin, arXiv:2611.00251v1)",
        "L": L,
        "k": k,
        "exact_1_plus_T_star_approx": round(1.0 + float(T_star), 12),
        "N_max_bound": 1 + math.floor(T_star),
        "psd_blocks_verified": c_blocks_checked + sig_blocks_checked,
        "sos_monomials_verified": nonzero_mons,
    }
    print("VERDICT_JSON:", json.dumps(verdict))


if __name__ == "__main__":
    main()
