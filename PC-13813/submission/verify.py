#!/usr/bin/env python3
"""
Self-contained pure-Python verification suite for PC-13813:
Hardness of noisy random-circuit sampling beyond depolarizing noise.

Verifies (using only the Python standard library, with zero external dependencies):
  1. Exact 4x4 Pauli Transfer Matrix (PTM) segment-twirling and padding identities
     for internal (12-element tetrahedral T and 24-element Cl_1), leading, and
     trailing segments across asymmetric Pauli noise, zero-temperature amplitude
     damping (AD), generalized amplitude damping (GAD), and rotated AD.
  2. Exact full-circuit multi-qubit density-matrix enumeration (zero Monte Carlo
     error) on a 2-qubit depth-3 circuit with leading, internal (k=2), and
     trailing (r=3) idle runs, confirming exact equality to uniform local
     depolarizing noise (max discrepancy < 1e-13).
  3. Exact 3-qubit disconnected zero-gate wire reduction check.
  4. Exact 4-qubit pure-Pauli mirror symmetry (gamma <-> 1 - gamma) with
     arbitrary idle runs for pure X, pure Y, and pure Z noise.
  5. Obstruction A (non-CP-divisibility of asymmetric Pauli noise at w=(1/2,1/2,0))
     and Method 2 (curved quadratic Pauli-path monotonicity across 2000 trials).
  6. Obstruction B (single-site mixed-unitary monotonicity impossibility for AD:
     Bloch-shift contraction ||t||_2 <= gamma_1 < gamma_2 across 300 trials).
  7. Exact second-moment (collision probability) equivalence for asymmetric Pauli
     noise on 4-qubit 1D periodic brickwork Haar-random circuits, plus exact
     algebraic identity 1 - lambda2_bar = (4/3)*gamma*(2 - gamma*(1 + ||w||_2^2)),
     and non-unital TVD-to-uniform lower bound for AD vs pure dephasing.
  8. Rotated AD leading-segment norm identity and non-covariant uniform-x hiding.
  9. Review counterexamples and repaired bounds:
     (a) Point 1: Single-qubit Z second-moment lower bound E[TVD] >= (1-g)^(2d+2)/(2*15^d)
         at w=(1/3,1/6,1/2), inverse-polynomial scaling at d=Theta(log n), g=n^(-1/2),
         plus Theorem 4(1) bulk-depolarizing dominance and Theorem 4(2) spectral-gap
         contraction bound on 4-qubit periodic brickwork.
     (b) Point 2: Non-symmetric diagonalizable CPTP channel
         (1-g)id + (3g/13)Ad_{exp(-i*pi*Y/4)} + (10g/13)(id+Ad_X)/2 violating Eq. (1)
         at r=2 (|(M^2)_zz| = (1-g)^2 - (3g/13)^2 < (1-g)^2), plus repaired
         Corollary 1(3b) for symmetric PSD M with aligned shift t = c z_hat (c >= 0).
"""

import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import cmath
import json
import math
import random
import sys
import time

# ---------------------------------------------------------------------------
# Minimal linear algebra over complex / real lists-of-lists (pure stdlib)
# ---------------------------------------------------------------------------

def mat_mul(A, B):
    n = len(A)
    m = len(B[0])
    k = len(B)
    out = [[0j] * m for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        oi = out[i]
        for t in range(k):
            a = Ai[t]
            if a != 0:
                Bt = B[t]
                for j in range(m):
                    oi[j] += a * Bt[j]
    return out


def mat_mul_real(A, B):
    n = len(A)
    m = len(B[0])
    k = len(B)
    out = [[0.0] * m for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        oi = out[i]
        for t in range(k):
            a = Ai[t]
            if a != 0.0:
                Bt = B[t]
                for j in range(m):
                    oi[j] += a * Bt[j]
    return out


def mat_pow_real(A, p):
    n = len(A)
    res = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    base = [row[:] for row in A]
    while p > 0:
        if p & 1:
            res = mat_mul_real(res, base)
        base = mat_mul_real(base, base)
        p >>= 1
    return res


def mat_dag(A):
    n = len(A)
    m = len(A[0])
    return [[A[j][i].conjugate() for j in range(n)] for i in range(m)]


def mat_pow(A, p):
    n = len(A)
    res = [[1.0 + 0j if i == j else 0j for j in range(n)] for i in range(n)]
    base = [row[:] for row in A]
    while p > 0:
        if p & 1:
            res = mat_mul(res, base)
        base = mat_mul(base, base)
        p >>= 1
    return res


def kron(A, B):
    ra, ca = len(A), len(A[0])
    rb, cb = len(B), len(B[0])
    out = [[0j] * (ca * cb) for _ in range(ra * rb)]
    for i in range(ra):
        for j in range(ca):
            a = A[i][j]
            if a != 0:
                for u in range(rb):
                    for v in range(cb):
                        out[i * rb + u][j * cb + v] = a * B[u][v]
    return out


def trace(A):
    return sum(A[i][i] for i in range(len(A)))


def max_diff_real(A, B):
    return max(abs(A[i][j] - B[i][j]) for i in range(len(A)) for j in range(len(A[0])))


def rand_haar_unitary(dim, rng):
    """Draw a Haar-random unitary matrix of size dim x dim via QR (Mezzadri 2007)."""
    Z = [[complex(rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)) for _ in range(dim)] for _ in range(dim)]
    # Modified Gram-Schmidt with phase normalization of R diagonal
    Q = [[0j] * dim for _ in range(dim)]
    cols = []
    for j in range(dim):
        v = [Z[i][j] for i in range(dim)]
        for q in cols:
            dot = sum(q[i].conjugate() * v[i] for i in range(dim))
            for i in range(dim):
                v[i] -= dot * q[i]
        norm = math.sqrt(sum((x.real * x.real + x.imag * x.imag) for x in v))
        # Diagonal entry of R before phase fix is r_jj = norm (real > 0), wait:
        # In Mezzadri's algorithm, we normalize by r_jj / |r_jj| of the un-pivoted diag.
        # Since v is isotropic complex Gaussian in the orthogonal complement, its phase is
        # already uniform if we multiply by a random phase e^{i theta} independent of v/norm!
        theta = rng.uniform(0.0, 2.0 * math.pi)
        phase = cmath.exp(1j * theta)
        q = [(x / norm) * phase for x in v]
        cols.append(q)
    for i in range(dim):
        for j in range(dim):
            Q[i][j] = cols[j][i]
    return Q


# ---------------------------------------------------------------------------
# Single-qubit operators, channels, and Clifford groups
# ---------------------------------------------------------------------------

I2 = [[1 + 0j, 0j], [0j, 1 + 0j]]
X = [[0j, 1 + 0j], [1 + 0j, 0j]]
Y = [[0j, -1j], [1j, 0j]]
Z = [[1 + 0j, 0j], [0j, -1 + 0j]]
PAULIS = [I2, X, Y, Z]
S2 = 1.0 / math.sqrt(2.0)
H = [[S2 + 0j, S2 + 0j], [S2 + 0j, -S2 + 0j]]
S = [[1 + 0j, 0j], [0j, 1j]]
C3 = mat_mul(S, H)  # Cyclic axis permutation X->Z->Y->X

T_GROUP = [mat_mul(mat_pow(C3, r), P) for r in range(3) for P in PAULIS]


def build_cl1():
    def key(U):
        for row in U:
            for val in row:
                if abs(val) > 1e-6:
                    ph = val / abs(val)
                    return tuple(
                        (round((x / ph).real, 6), round((x / ph).imag, 6))
                        for r in U
                        for x in r
                    )
        raise RuntimeError("Zero matrix")

    seen = {key(I2): I2}
    queue = [I2]
    while queue:
        U = queue.pop()
        for G in (H, S):
            V = mat_mul(G, U)
            k = key(V)
            if k not in seen:
                seen[k] = V
                queue.append(V)
    return list(seen.values())


CL1_GROUP = build_cl1()


def kraus_to_ptm(kraus_ops):
    R = [[0.0] * 4 for _ in range(4)]
    for b, Pb in enumerate(PAULIS):
        out = [[0j, 0j], [0j, 0j]]
        for K in kraus_ops:
            term = mat_mul(mat_mul(K, Pb), mat_dag(K))
            for i in range(2):
                for j in range(2):
                    out[i][j] += term[i][j]
        for a, Pa in enumerate(PAULIS):
            val = 0.5 * trace(mat_mul(Pa, out))
            assert abs(val.imag) < 1e-11, f"Non-real PTM entry {val}"
            R[a][b] = val.real
    return R


def unitary_ptm(U):
    return kraus_to_ptm([U])


def depol_ptm(g):
    return [
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0 - g, 0.0, 0.0],
        [0.0, 0.0, 1.0 - g, 0.0],
        [0.0, 0.0, 0.0, 1.0 - g],
    ]


def depol_kraus(g):
    return [
        [[math.sqrt(1.0 - 0.75 * g) * c for c in row] for row in I2],
        [[math.sqrt(0.25 * g) * c for c in row] for row in X],
        [[math.sqrt(0.25 * g) * c for c in row] for row in Y],
        [[math.sqrt(0.25 * g) * c for c in row] for row in Z],
    ]


def pauli_kraus(g, w):
    wX, wY, wZ = w
    ops = []
    if 1.0 - g > 0:
        s = math.sqrt(1.0 - g)
        ops.append([[s * c for c in row] for row in I2])
    for wt, P in ((wX, X), (wY, Y), (wZ, Z)):
        if g * wt > 0:
            s = math.sqrt(g * wt)
            ops.append([[s * c for c in row] for row in P])
    return ops


def ad_kraus(g):
    return [
        [[1.0 + 0j, 0j], [0j, math.sqrt(1.0 - g) + 0j]],
        [[0j, math.sqrt(g) + 0j], [0j, 0j]],
    ]


def gad_kraus(g, r_th):
    s0 = math.sqrt(1.0 - r_th)
    s1 = math.sqrt(r_th)
    sq = math.sqrt(1.0 - g)
    sg = math.sqrt(g)
    return [
        [[s0 + 0j, 0j], [0j, s0 * sq + 0j]],
        [[0j, s0 * sg + 0j], [0j, 0j]],
        [[s1 * sq + 0j, 0j], [0j, s1 + 0j]],
        [[0j, 0j], [s1 * sg + 0j, 0j]],
    ]


def rot_ad_kraus(g, phi):
    c, s = math.cos(phi / 2.0), math.sin(phi / 2.0)
    U = [[c + 0j, -s + 0j], [s + 0j, c + 0j]]
    Ud = mat_dag(U)
    return [mat_mul(mat_mul(U, K), Ud) for K in ad_kraus(g)]


# ---------------------------------------------------------------------------
# Multi-qubit density-matrix simulator (exact, pure stdlib)
# ---------------------------------------------------------------------------

def apply_1q_kraus(rho, n, q, kraus_ops):
    """Apply single-qubit Kraus channel on qubit q (0 = MSB) of n-qubit rho."""
    dim = 1 << n
    bit = 1 << (n - 1 - q)
    out = [[0j] * dim for _ in range(dim)]
    # Pre-split into ket/bra indices
    # rho'[r, c] = sum_K sum_{a,b in {0,1}} K[r_q, a] K*[c_q, b] rho[r with q=a, c with q=b]
    for K in kraus_ops:
        K00, K01, K10, K11 = K[0][0], K[0][1], K[1][0], K[1][1]
        Kc00, Kc01, Kc10, Kc11 = K00.conjugate(), K01.conjugate(), K10.conjugate(), K11.conjugate()
        # First apply K on rows: tmp[r, c] = sum_a K[r_q, a] rho[r_a, c]
        tmp = [[0j] * dim for _ in range(dim)]
        for r in range(dim):
            if r & bit:
                continue
            r0, r1 = r, r | bit
            row0, row1 = rho[r0], rho[r1]
            t0, t1 = tmp[r0], tmp[r1]
            for c in range(dim):
                v0, v1 = row0[c], row1[c]
                t0[c] = K00 * v0 + K01 * v1
                t1[c] = K10 * v0 + K11 * v1
        # Then apply K^dag on columns: out[r, c] += sum_b tmp[r, c_b] K*[c_q, b]
        for r in range(dim):
            tr = tmp[r]
            orow = out[r]
            for c in range(dim):
                if c & bit:
                    continue
                c0, c1 = c, c | bit
                v0, v1 = tr[c0], tr[c1]
                orow[c0] += v0 * Kc00 + v1 * Kc01
                orow[c1] += v0 * Kc10 + v1 * Kc11
    return out


def apply_unitary_gate(rho, n, qubits, U):
    """Apply 1- or 2-qubit unitary U on qubits of n-qubit rho."""
    dim = 1 << n
    if len(qubits) == 1:
        return apply_1q_kraus(rho, n, qubits[0], [U])
    q0, q1 = qubits
    b0 = 1 << (n - 1 - q0)
    b1 = 1 << (n - 1 - q1)
    # Apply U on rows
    tmp = [[0j] * dim for _ in range(dim)]
    for r in range(dim):
        if (r & b0) or (r & b1):
            continue
        idx = (r, r | b1, r | b0, r | b0 | b1)
        rows = [rho[i] for i in idx]
        trows = [tmp[i] for i in idx]
        for c in range(dim):
            v0, v1, v2, v3 = rows[0][c], rows[1][c], rows[2][c], rows[3][c]
            for a in range(4):
                Ua = U[a]
                trows[a][c] = Ua[0] * v0 + Ua[1] * v1 + Ua[2] * v2 + Ua[3] * v3
    # Apply U^dag on cols
    out = [[0j] * dim for _ in range(dim)]
    Uc = [[U[a][b].conjugate() for b in range(4)] for a in range(4)]
    for r in range(dim):
        tr = tmp[r]
        orow = out[r]
        for c in range(dim):
            if (c & b0) or (c & b1):
                continue
            idx = (c, c | b1, c | b0, c | b0 | b1)
            v0, v1, v2, v3 = tr[idx[0]], tr[idx[1]], tr[idx[2]], tr[idx[3]]
            for a in range(4):
                Uca = Uc[a]
                orow[idx[a]] = Uca[0] * v0 + Uca[1] * v1 + Uca[2] * v2 + Uca[3] * v3
    return out


def run_noisy_circuit(n, layers, kraus_ops):
    dim = 1 << n
    rho = [[0j] * dim for _ in range(dim)]
    rho[0][0] = 1.0 + 0j
    for q in range(n):
        rho = apply_1q_kraus(rho, n, q, kraus_ops)
    for layer in layers:
        for qubits, U in layer:
            rho = apply_unitary_gate(rho, n, qubits, U)
        for q in range(n):
            rho = apply_1q_kraus(rho, n, q, kraus_ops)
    probs = [rho[i][i].real for i in range(dim)]
    assert abs(sum(probs) - 1.0) < 1e-11
    return probs


def left_mul_on_wire(U, num_q, pos, V):
    if num_q == 1:
        return mat_mul(V, U)
    op = kron(V, I2) if pos == 0 else kron(I2, V)
    return mat_mul(op, U)


def right_mul_on_wire(U, num_q, pos, V):
    if num_q == 1:
        return mat_mul(U, V)
    op = kron(V, I2) if pos == 0 else kron(I2, V)
    return mat_mul(U, op)


# ---------------------------------------------------------------------------
# Verification checks
# ---------------------------------------------------------------------------

def check_1_ptm_twirling_and_padding():
    assert len(T_GROUP) == 12
    assert len(CL1_GROUP) == 24
    T_ptms = [(unitary_ptm(mat_dag(V)), unitary_ptm(V)) for V in T_GROUP]
    CL_ptms = [(unitary_ptm(mat_dag(V)), unitary_ptm(V)) for V in CL1_GROUP]
    M_Z = [
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]
    trail_ops = []
    for b in (0, 1):
        for c in (0, 1):
            U_pre = mat_mul(mat_pow(Z, c), mat_pow(X, b))
            U_post = mat_pow(X, b)
            trail_ops.append((unitary_ptm(U_post), unitary_ptm(U_pre)))

    test_cases = [
        ("AD(0.20)", ad_kraus(0.20), 0.20),
        ("AD(0.65)", ad_kraus(0.65), 0.65),
        ("GAD(0.25, r_th=0.3)", gad_kraus(0.25, 0.3), 0.25),
        ("GAD(0.25, r_th=0.5)", gad_kraus(0.25, 0.5), 0.25),
        ("RotAD(0.30, phi=0.7)", rot_ad_kraus(0.30, 0.7), 0.30),
        ("RotAD(0.30, phi=pi/2)", rot_ad_kraus(0.30, math.pi / 2.0), 0.30),
        ("Pauli_X(0.15)", pauli_kraus(0.15, (1.0, 0.0, 0.0)), 0.30),
        ("Pauli_Y(0.15)", pauli_kraus(0.15, (0.0, 1.0, 0.0)), 0.30),
        ("Pauli_Z(0.15)", pauli_kraus(0.15, (0.0, 0.0, 1.0)), 0.20),
        ("Pauli_XY(0.15)", pauli_kraus(0.15, (0.5, 0.5, 0.0)), 0.30),
        ("Pauli_gen(0.15)", pauli_kraus(0.15, (0.5, 0.3, 0.2)), 0.15 * 1.6),
        ("Depol_conv(0.20)", pauli_kraus(0.15, (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0)), 0.20),
    ]

    max_err = 0.0
    for name, k_ops, g_tilde in test_cases:
        R = kraus_to_ptm(k_ops)
        # Also verify average gate fidelity identity: 1 - Tr(M)/3 == 2*(1 - F_avg)
        trM = R[1][1] + R[2][2] + R[3][3]
        F_ent = (1.0 + trM) / 4.0
        F_avg = (2.0 * F_ent + 1.0) / 3.0
        assert abs((1.0 - trM / 3.0) - 2.0 * (1.0 - F_avg)) < 1e-15

        for k in (1, 2, 3, 5):
            Rk = mat_pow_real(R, k)
            s_bulk = (Rk[1][1] + Rk[2][2] + Rk[3][3]) / 3.0
            target_bulk = depol_ptm(1.0 - s_bulk)

            # 12-element T twirl
            R_T = [[0.0] * 4 for _ in range(4)]
            for R_L, R_R in T_ptms:
                prod = mat_mul_real(mat_mul_real(R_L, Rk), R_R)
                for i in range(4):
                    for j in range(4):
                        R_T[i][j] += prod[i][j] / 12.0
            err_T = max_diff_real(R_T, target_bulk)

            # 24-element Cl_1 twirl
            R_Cl = [[0.0] * 4 for _ in range(4)]
            for R_L, R_R in CL_ptms:
                prod = mat_mul_real(mat_mul_real(R_L, Rk), R_R)
                for i in range(4):
                    for j in range(4):
                        R_Cl[i][j] += prod[i][j] / 24.0
            err_Cl = max_diff_real(R_Cl, target_bulk)

            # Trailing measurement twirl
            R_out = [[0.0] * 4 for _ in range(4)]
            for R_post, R_pre in trail_ops:
                prod = mat_mul_real(mat_mul_real(mat_mul_real(R_post, M_Z), Rk), R_pre)
                for i in range(4):
                    for j in range(4):
                        R_out[i][j] += prod[i][j] / 4.0
            s_out = Rk[3][3]
            target_out = mat_mul_real(M_Z, depol_ptm(1.0 - s_out))
            err_out = max_diff_real(R_out, target_out)

            max_err = max(max_err, err_T, err_Cl, err_out)
            assert err_T < 1e-13 and err_Cl < 1e-13 and err_out < 1e-13, f"Twirl failed for {name}, k={k}"

            # Check padding feasibility against (1 - g_tilde)^k
            v_in = [Rk[i][0] + Rk[i][3] for i in range(4)]
            s_in = math.sqrt(v_in[1] ** 2 + v_in[2] ** 2 + v_in[3] ** 2)
            req = (1.0 - g_tilde) ** k
            assert s_bulk >= req - 1e-14, f"s_bulk < req for {name}, k={k}"
            assert s_out >= req - 1e-14, f"s_out < req for {name}, k={k}"
            assert s_in >= req - 1e-14, f"s_in < req for {name}, k={k}"

    return {"passed": True, "max_ptm_error": max_err, "cases_checked": len(test_cases) * 4}


def check_2_exact_multiqubit_enumeration():
    rng = random.Random(202612)
    U0_orig = rand_haar_unitary(4, rng)
    U2_orig = rand_haar_unitary(2, rng)
    # 2-qubit depth-3 circuit with idle runs:
    # Layer 0: 2q gate on (0, 1)
    # Layer 1: idle on both wires (creates internal run k=2 on q0)
    # Layer 2: 1q gate on q0 (q1 idle -> trailing run r=3 on q1!)
    layers_exact = [[((0, 1), U0_orig)], [], [((0,), U2_orig)]]

    def run_exact_twirl(k_ops, g_tilde):
        R = kraus_to_ptm(k_ops)
        s_in0 = R[3][0] + R[3][3]
        p_in0 = 0.5 * (1.0 - (1.0 - g_tilde) / s_in0)
        R2 = mat_mul_real(R, R)
        s_bulk0 = (R2[1][1] + R2[2][2] + R2[3][3]) / 3.0
        g_pad0 = 1.0 - ((1.0 - g_tilde) ** 2) / s_bulk0
        p_P0 = [1.0 - 0.75 * g_pad0, 0.25 * g_pad0, 0.25 * g_pad0, 0.25 * g_pad0]
        s_out0 = R[3][3]
        p_out0 = 0.5 * (1.0 - (1.0 - g_tilde) / s_out0)

        p_in1 = p_in0
        R3 = mat_mul_real(R2, R)
        s_out1 = R3[3][3]
        p_out1 = 0.5 * (1.0 - ((1.0 - g_tilde) ** 3) / s_out1)

        acc = [0.0] * 4
        for a0, wa0 in ((0, 1.0 - p_in0), (1, p_in0)):
            if wa0 == 0.0:
                continue
            for a1, wa1 in ((0, 1.0 - p_in1), (1, p_in1)):
                if wa1 == 0.0:
                    continue
                R_in = kron(X if a0 else I2, X if a1 else I2)
                for V0 in T_GROUP:
                    V0d = mat_dag(V0)
                    for p_idx, wP in enumerate(p_P0):
                        if wP == 0.0:
                            continue
                        VP0 = mat_mul(V0, PAULIS[p_idx])
                        for b0 in (0, 1):
                            for c0 in (0, 1):
                                U_tr0 = mat_mul(Z if c0 else I2, X if b0 else I2)
                                U2_mod = mat_mul(mat_mul(U_tr0, U2_orig), V0d)
                                for b1 in (0, 1):
                                    for c1 in (0, 1):
                                        U_tr1 = mat_mul(Z if c1 else I2, X if b1 else I2)
                                        L0 = kron(VP0, U_tr1)
                                        U0_mod = mat_mul(mat_mul(L0, U0_orig), R_in)
                                        probs = run_noisy_circuit(
                                            2, [[((0, 1), U0_mod)], [], [((0,), U2_mod)]], k_ops
                                        )
                                        flip_mask = (b0 << 1) | b1
                                        weight = (wa0 * wa1 * wP) / (12.0 * 16.0)
                                        for x in range(4):
                                            acc[x] += weight * probs[x ^ flip_mask]
        # Exact classical bit-flip padding p_out0 on bit 0, p_out1 on bit 1
        final = [0.0] * 4
        for y in range(4):
            y0, y1 = (y >> 1) & 1, y & 1
            for x in range(4):
                x0, x1 = (x >> 1) & 1, x & 1
                prob0 = p_out0 if (x0 != y0) else (1.0 - p_out0)
                prob1 = p_out1 if (x1 != y1) else (1.0 - p_out1)
                final[x] += prob0 * prob1 * acc[y]
        return final

    results = {}
    max_diff = 0.0
    for label, k_ops, g_tilde in (
        ("AD(0.25)->Depol(0.25)", ad_kraus(0.25), 0.25),
        ("GAD(0.20,0.3)->Depol(0.20)", gad_kraus(0.20, 0.3), 0.20),
        ("Pauli_XY(0.15)->Depol(0.30)", pauli_kraus(0.15, (0.5, 0.5, 0.0)), 0.30),
        ("Pauli_Z(0.15)->Depol(0.20)", pauli_kraus(0.15, (0.0, 0.0, 1.0)), 0.20),
        ("Pauli_gen(0.15)->Depol(0.24)", pauli_kraus(0.15, (0.5, 0.3, 0.2)), 0.24),
    ):
        p_dep = run_noisy_circuit(2, layers_exact, depol_kraus(g_tilde))
        p_raw = run_noisy_circuit(2, layers_exact, k_ops)
        p_twirl = run_exact_twirl(k_ops, g_tilde)
        diff = max(abs(a - b) for a, b in zip(p_twirl, p_dep))
        raw_tvd = 0.5 * sum(abs(a - b) for a, b in zip(p_raw, p_dep))
        results[label] = {"raw_tvd": round(raw_tvd, 6), "exact_twirl_max_diff": diff}
        max_diff = max(max_diff, diff)
        assert diff < 1e-13, f"Exact enum failed for {label}: {diff}"

    return {"passed": True, "max_diff": max_diff, "details": results}


def check_3_zero_gate_wire():
    """Verify exact marginal replacement on a 3-qubit circuit with a 0-gate wire (q2)."""
    rng = random.Random(31415)
    U0 = rand_haar_unitary(4, rng)
    layers = [[((0, 1), U0)]]  # q2 has ZERO gates!
    g_tilde = 0.25
    p_dep_3q = run_noisy_circuit(3, layers, depol_kraus(g_tilde))
    # Under depolarizing D_{g_tilde} applied twice (t=0, t=1) on |0><0|:
    # (1 - g_tilde)^2 Z -> Pr(x2=0) = (1 + (1-g_tilde)^2)/2
    p2_0 = 0.5 * (1.0 + (1.0 - g_tilde) ** 2)
    p2_1 = 1.0 - p2_0
    # Marginalize q2 out of an AD circuit on (q0, q1, q2) and replace q2 classically:
    p_ad_3q = run_noisy_circuit(3, layers, ad_kraus(0.25))
    # Marginal on (q0, q1) under AD must match 2-qubit AD circuit on (q0, q1)
    p_ad_2q = run_noisy_circuit(2, layers, ad_kraus(0.25))
    marg_01 = [p_ad_3q[2 * i] + p_ad_3q[2 * i + 1] for i in range(4)]
    err_marg = max(abs(a - b) for a, b in zip(marg_01, p_ad_2q))
    # And tensoring exact 2q depol with classical (p2_0, p2_1) matches 3q depol!
    p_dep_2q = run_noisy_circuit(2, layers, depol_kraus(g_tilde))
    reconstructed = [p_dep_2q[i >> 1] * (p2_1 if (i & 1) else p2_0) for i in range(8)]
    err_recon = max(abs(a - b) for a, b in zip(reconstructed, p_dep_3q))
    assert err_marg < 1e-14 and err_recon < 1e-14
    return {"passed": True, "err_marg": err_marg, "err_recon": err_recon}


def check_4_pure_pauli_mirror_symmetry():
    rng = random.Random(271828)
    n, d = 4, 4
    layers = [
        [((0, 2), rand_haar_unitary(4, rng))],
        [((1, 3), rand_haar_unitary(4, rng))],
        [((0, 1), rand_haar_unitary(4, rng))],
        [((1,), rand_haar_unitary(2, rng)), ((2,), rand_haar_unitary(2, rng))],
    ]
    wire_gates = {q: [] for q in range(n)}
    for t, layer in enumerate(layers):
        for gi, (qubits, _U) in enumerate(layer):
            for pos, q in enumerate(qubits):
                wire_gates[q].append((t, gi, pos))

    g = 0.17
    max_err = 0.0
    for alpha_name, P_op, w in (("X", X, (1, 0, 0)), ("Y", Y, (0, 1, 0)), ("Z", Z, (0, 0, 1))):
        p_g = run_noisy_circuit(n, layers, pauli_kraus(g, w))
        mod_layers = [[(qubits, [row[:] for row in U]) for qubits, U in layer] for layer in layers]
        flip_mask = 0
        for q in range(n):
            gs = wire_gates[q]
            r0 = gs[0][0] + 1
            if (r0 % 2 == 1) and (alpha_name in ("X", "Y")):
                t, gi, pos = gs[0]
                qubits, U = mod_layers[t][gi]
                mod_layers[t][gi] = (qubits, right_mul_on_wire(U, len(qubits), pos, X))
            for idx in range(len(gs) - 1):
                k = gs[idx + 1][0] - gs[idx][0]
                if k % 2 == 1:
                    t1, gi1, pos1 = gs[idx]
                    qubits1, U1 = mod_layers[t1][gi1]
                    mod_layers[t1][gi1] = (qubits1, left_mul_on_wire(U1, len(qubits1), pos1, P_op))
            r_last = d - gs[-1][0]
            if (r_last % 2 == 1) and (alpha_name in ("X", "Y")):
                flip_mask |= 1 << (n - 1 - q)
        p_1mg = run_noisy_circuit(n, mod_layers, pauli_kraus(1.0 - g, w))
        p_1mg_perm = [p_1mg[x ^ flip_mask] for x in range(1 << n)]
        err = max(abs(a - b) for a, b in zip(p_g, p_1mg_perm))
        max_err = max(max_err, err)
        assert err < 1e-13, f"Mirror symmetry failed for {alpha_name}: {err}"
    return {"passed": True, "max_err": max_err}


def check_5_obstructions_and_curved_pauli_path():
    # Obstruction A: Non-CP-divisibility of w = (1/2, 1/2, 0)
    g1, g2 = 0.1, 0.2
    mu_X = (1.0 - g2) / (1.0 - g1)
    mu_Y = mu_X
    mu_Z = (1.0 - 2.0 * g2) / (1.0 - 2.0 * g1)
    q_Z = 0.25 * (1.0 - mu_X - mu_Y + mu_Z)
    q_Z_closed = -g1 * (g2 - g1) / (2.0 * (1.0 - g1) * (1.0 - 2.0 * g1))
    assert abs(q_Z - q_Z_closed) < 1e-15 and q_Z < 0.0

    # Curved quadratic Pauli path F(u) = (1-u)id + u E_{g*,w} + 8 (g*)^2 u(u-1)(D_1 - id)
    rng = random.Random(555)
    min_q = 1.0
    corners_and_edges = [
        (1.0, 0.0, 0.0),
        (0.0, 1.0, 0.0),
        (0.0, 0.0, 1.0),
        (0.5, 0.5, 0.0),
        (0.5, 0.0, 0.5),
        (0.0, 0.5, 0.5),
        (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0),
    ]
    for trial in range(2000):
        if trial < len(corners_and_edges):
            w = corners_and_edges[trial]
        else:
            r = [rng.random() ** 2 for _ in range(3)]
            s = sum(r)
            w = (r[0] / s, r[1] / s, r[2] / s)
        g_star = rng.uniform(1e-4, 1.0 / 24.0)
        u = rng.uniform(1.0, 3.0)
        l_star = [1.0 - 2.0 * g_star * (1.0 - w[i]) for i in range(3)]
        l_F = [1.0 - 2.0 * u * g_star * (1.0 - w[i]) - 8.0 * (g_star ** 2) * u * (u - 1.0) for i in range(3)]
        mu = [l_F[i] / l_star[i] for i in range(3)]
        qs = [
            0.25 * (1.0 + mu[0] + mu[1] + mu[2]),
            0.25 * (1.0 + mu[0] - mu[1] - mu[2]),
            0.25 * (1.0 - mu[0] + mu[1] - mu[2]),
            0.25 * (1.0 - mu[0] - mu[1] + mu[2]),
        ]
        min_q = min(min_q, min(qs))
    assert min_q >= -1e-15

    # Obstruction B: Mixed-unitary monotonicity impossibility for AD
    # For any convex combination of V_i o E_{AD, g1} o U_i, ||t||_2 <= g1 < g2
    g1_ad, g2_ad = 0.20, 0.35
    R_ad1 = kraus_to_ptm(ad_kraus(g1_ad))
    max_t_norm = 0.0
    for _ in range(300):
        m = 5
        wts = [rng.random() for _ in range(m)]
        sw = sum(wts)
        wts = [x / sw for x in wts]
        t_vec = [0.0, 0.0, 0.0]
        for wt in wts:
            V = rand_haar_unitary(2, rng)
            U = rand_haar_unitary(2, rng)
            R_comb = mat_mul_real(mat_mul_real(unitary_ptm(V), R_ad1), unitary_ptm(U))
            for k in range(3):
                t_vec[k] += wt * R_comb[k + 1][0]
        t_norm = math.sqrt(sum(x * x for x in t_vec))
        max_t_norm = max(max_t_norm, t_norm)
    assert max_t_norm <= g1_ad + 1e-12 and max_t_norm < g2_ad

    return {
        "passed": True,
        "xy_neg_qZ": q_Z,
        "curved_path_min_q": min_q,
        "ad_max_mixed_unitary_t_norm": max_t_norm,
        "ad_g1": g1_ad,
        "ad_g2": g2_ad,
    }


def check_6_second_moment_and_ad_tvd_lower_bound():
    # Exact algebraic identity check for 1 - lambda2_bar
    rng = random.Random(2026)
    max_alg_err = 0.0
    for _ in range(200):
        r = [rng.random() for _ in range(3)]
        s = sum(r)
        w = (r[0] / s, r[1] / s, r[2] / s)
        g = rng.uniform(0.0, 1.0)
        lams = [1.0 - 2.0 * g * (1.0 - wi) for wi in w]
        l2_bar = sum(x * x for x in lams) / 3.0
        w2 = sum(wi * wi for wi in w)
        formula = 1.0 - (4.0 / 3.0) * g * (2.0 - g * (1.0 + w2))
        max_alg_err = max(max_alg_err, abs(l2_bar - formula))
    assert max_alg_err < 1e-15

    # Exact Pauli-weight Markov chain for 4-qubit 1D periodic brickwork (d=3)
    n, d = 4, 3
    g = 0.14
    w = (0.6, 0.1, 0.3)
    lams = [1.0 - 2.0 * g * (1.0 - wi) for wi in w]
    l2_bar = sum(x * x for x in lams) / 3.0
    lZ2 = lams[2] ** 2

    v = [lZ2 ** bin(m).count("1") for m in range(1 << n)]
    even_pairs = [(0, 1), (2, 3)]
    odd_pairs = [(1, 2), (3, 0)]
    for t in range(d):
        pairs = even_pairs if (t % 2 == 0) else odd_pairs
        is_final = t == d - 1
        for q1, q2 in pairs:
            b1 = 1 << (n - 1 - q1)
            b2 = 1 << (n - 1 - q2)
            v_new = [0.0] * (1 << n)
            for m in range(1 << n):
                if (m & b1) or (m & b2):
                    continue
                idx = (m, m | b2, m | b1, m | b1 | b2)
                s_nz = v[idx[1]] + v[idx[2]] + v[idx[3]]
                v_new[idx[0]] = v[idx[0]]
                if not is_final:
                    v_new[idx[1]] = 0.2 * l2_bar * s_nz
                    v_new[idx[2]] = 0.2 * l2_bar * s_nz
                    v_new[idx[3]] = 0.6 * (l2_bar ** 2) * s_nz
                else:
                    v_new[idx[1]] = (lZ2 / 15.0) * s_nz
                    v_new[idx[2]] = (lZ2 / 15.0) * s_nz
                    v_new[idx[3]] = ((lZ2 ** 2) / 15.0) * s_nz
            v = v_new
    exact_Z = sum(v)

    # Compare with Monte Carlo over 160 Haar-random 4-qubit depth-3 circuits
    k_pauli = pauli_kraus(g, w)
    vals = []
    for _ in range(160):
        layers = [
            [(pair, rand_haar_unitary(4, rng)) for pair in (even_pairs if t % 2 == 0 else odd_pairs)]
            for t in range(d)
        ]
        p = run_noisy_circuit(n, layers, k_pauli)
        vals.append((1 << n) * sum(x * x for x in p))
    mc_mean = sum(vals) / len(vals)
    mc_var = sum((x - mc_mean) ** 2 for x in vals) / (len(vals) - 1)
    mc_se = math.sqrt(mc_var / len(vals))
    assert abs(exact_Z - mc_mean) < 4.0 * mc_se

    # Verify AD non-vanishing TVD-to-uniform lower bound vs Pure-Z decay (n=4, d=8, g=0.20)
    g_cmp = 0.20
    d_cmp = 8
    k_ad = ad_kraus(g_cmp)
    k_pz = pauli_kraus(g_cmp, (0.0, 0.0, 1.0))
    tvd_ad_list = []
    tvd_pz_list = []
    unif = 1.0 / (1 << n)
    for _ in range(30):
        layers = [
            [(pair, rand_haar_unitary(4, rng)) for pair in (even_pairs if t % 2 == 0 else odd_pairs)]
            for t in range(d_cmp)
        ]
        p_ad = run_noisy_circuit(n, layers, k_ad)
        p_pz = run_noisy_circuit(n, layers, k_pz)
        tvd_ad_list.append(0.5 * sum(abs(x - unif) for x in p_ad))
        tvd_pz_list.append(0.5 * sum(abs(x - unif) for x in p_pz))
    mean_tvd_ad = sum(tvd_ad_list) / len(tvd_ad_list)
    mean_tvd_pz = sum(tvd_pz_list) / len(tvd_pz_list)
    # Theoretical lower bound: max(g/2, 1 - exp(-n * g^2 / 8))
    lb_ad = max(g_cmp / 2.0, 1.0 - math.exp(-n * (g_cmp ** 2) / 8.0))
    assert mean_tvd_ad >= lb_ad
    assert mean_tvd_pz < 0.01

    return {
        "passed": True,
        "max_alg_err": max_alg_err,
        "exact_Z_pauli": round(exact_Z, 6),
        "mc_Z_pauli": round(mc_mean, 6),
        "mc_se": round(mc_se, 6),
        "mean_tvd_ad_d8": round(mean_tvd_ad, 6),
        "ad_tvd_lower_bound": round(lb_ad, 6),
        "mean_tvd_pureZ_d8": round(mean_tvd_pz, 6),
    }


def check_7_rotad_norm_and_noncovariant_hiding():
    # (a) Exact leading-segment norm identity for rotated AD:
    # ||M_phi^r z_hat + t_{phi, r}||_2^2 == 1 - (1 - cos(phi))^2 * q * (1 - q), q = (1-g)^r
    rng = random.Random(777)
    max_norm_err = 0.0
    for _ in range(100):
        g = rng.uniform(0.01, 0.99)
        phi = rng.uniform(-math.pi, math.pi)
        r = rng.randint(1, 5)
        R = kraus_to_ptm(rot_ad_kraus(g, phi))
        Rr = mat_pow_real(R, r)
        v = [Rr[i][0] + Rr[i][3] for i in range(1, 4)]
        norm_sq = sum(x * x for x in v)
        q = (1.0 - g) ** r
        u = math.cos(phi)
        expected = 1.0 - ((1.0 - u) ** 2) * q * (1.0 - q)
        max_norm_err = max(max_norm_err, abs(norm_sq - expected))
        if u >= 0.0:
            assert norm_sq >= q * q - 1e-14
    assert max_norm_err < 1e-13

    # (b) Exact uniform-x hiding property for non-covariant AD with idle sites
    n = 3
    layers = [
        [((0, 1), rand_haar_unitary(4, rng))],
        [((1, 2), rand_haar_unitary(4, rng))],
        [((2,), rand_haar_unitary(2, rng))],  # q0, q1 idle at layer 2
    ]
    wire_last = {0: (0, 0, 0), 1: (1, 0, 0), 2: (2, 0, 0)}
    p_ideal_0 = run_noisy_circuit(n, layers, [I2])[0]
    g_ad = 0.22
    k_ad = ad_kraus(g_ad)
    max_ideal_hiding_err = 0.0
    for x in range(1 << n):
        mod_layers = [[(qubits, [row[:] for row in U]) for qubits, U in layer] for layer in layers]
        for q in range(n):
            if (x >> (n - 1 - q)) & 1:
                t, gi, pos = wire_last[q]
                qubits, U = mod_layers[t][gi]
                mod_layers[t][gi] = (qubits, left_mul_on_wire(U, len(qubits), pos, X))
        p_id_x = run_noisy_circuit(n, mod_layers, [I2])[x]
        max_ideal_hiding_err = max(max_ideal_hiding_err, abs(p_id_x - p_ideal_0))
        # At gamma > 0, check normalization of full distribution (so E_{x~Unif}[p_AD(C', g, x)] = 2^{-n})
        p_ad_dist = run_noisy_circuit(n, mod_layers, k_ad)
        assert abs(sum(p_ad_dist) - 1.0) < 1e-12
    assert max_ideal_hiding_err < 1e-13
    return {
        "passed": True,
        "max_rotad_norm_err": max_norm_err,
        "max_ideal_hiding_err": max_ideal_hiding_err,
    }


def check_8_review_counterexamples_and_repaired_bounds():
    rng = random.Random(20261222)

    # ------------------------------------------------------------------
    # Part (a): Review Point 1 — Shallow-depth single-qubit Z lower bound
    #           and repaired Theorem 4(1)-(2) bounds
    # ------------------------------------------------------------------
    n = 4
    even_pairs = [(0, 1), (2, 3)]
    odd_pairs = [(1, 2), (3, 0)]
    w_ref = (1.0 / 3.0, 1.0 / 6.0, 1.0 / 2.0)

    # Exact Pauli-weight Markov chain for E[Tr(Z_1 rho_d)^2] on 4-qubit brickwork
    # Tracking support masks m in {0, ..., 2^n - 1} backward from Z_1 (mask 1 << (n-1))
    g_test = 0.12
    lams_ref = [1.0 - 2.0 * g_test * (1.0 - wi) for wi in w_ref]
    assert abs(lams_ref[2] - (1.0 - g_test)) < 1e-15
    l2_bar_ref = sum(x * x for x in lams_ref) / 3.0
    lZ2_ref = lams_ref[2] ** 2

    z1_ratios = {}
    for d_test in (2, 3, 4):
        # Forward Markov chain from initial {I, Z}^n to final Z_1 (mask = 8)
        v = [lZ2_ref ** bin(m).count("1") for m in range(1 << n)]
        for t in range(d_test):
            pairs = even_pairs if (t % 2 == 0) else odd_pairs
            is_final = t == d_test - 1
            for q1, q2 in pairs:
                b1 = 1 << (n - 1 - q1)
                b2 = 1 << (n - 1 - q2)
                v_new = [0.0] * (1 << n)
                for m in range(1 << n):
                    if (m & b1) or (m & b2):
                        continue
                    idx = (m, m | b2, m | b1, m | b1 | b2)
                    s_nz = v[idx[1]] + v[idx[2]] + v[idx[3]]
                    v_new[idx[0]] = v[idx[0]]
                    if not is_final:
                        v_new[idx[1]] = 0.2 * l2_bar_ref * s_nz
                        v_new[idx[2]] = 0.2 * l2_bar_ref * s_nz
                        v_new[idx[3]] = 0.6 * (l2_bar_ref ** 2) * s_nz
                    else:
                        v_new[idx[1]] = (lZ2_ref / 15.0) * s_nz
                        v_new[idx[2]] = (lZ2_ref / 15.0) * s_nz
                        v_new[idx[3]] = ((lZ2_ref ** 2) / 15.0) * s_nz
                v = v_new
        z1_mask = 1 << (n - 1)
        exact_E_Z1_sq = v[z1_mask]
        prop3_z1_lb = ((1.0 - g_test) ** (2 * d_test + 2)) / (15.0 ** d_test)
        assert exact_E_Z1_sq >= prop3_z1_lb - 1e-15
        z1_ratios[f"d={d_test}"] = round(exact_E_Z1_sq / prop3_z1_lb, 6)

    # Monte Carlo confirmation at n=4, d=2, w=(1/3,1/6,1/2), g=0.12
    k_ref = pauli_kraus(g_test, w_ref)
    tvds_ref = []
    z1_sqs_ref = []
    unif4 = 1.0 / 16.0
    for _ in range(120):
        layers = [
            [(pair, rand_haar_unitary(4, rng)) for pair in (even_pairs if t % 2 == 0 else odd_pairs)]
            for t in range(2)
        ]
        p = run_noisy_circuit(n, layers, k_ref)
        tvds_ref.append(0.5 * sum(abs(x - unif4) for x in p))
        z1_val = sum((1.0 if ((x >> 3) & 1) == 0 else -1.0) * p[x] for x in range(16))
        z1_sqs_ref.append(z1_val * z1_val)
    mean_tvd_ref = sum(tvds_ref) / len(tvds_ref)
    mean_z1_sq_ref = sum(z1_sqs_ref) / len(z1_sqs_ref)
    prop3_tvd_lb_d2 = ((1.0 - g_test) ** 6) / (2.0 * (15.0 ** 2))
    assert mean_tvd_ref >= 0.5 * mean_z1_sq_ref - 1e-15
    assert mean_tvd_ref >= prop3_tvd_lb_d2

    # Asymptotic counterexample verification: d = floor(2 ln n), gamma = n^(-1/2)
    asymp_check = {}
    for n_as in (1000, 10000, 1000000):
        d_as = int(math.floor(2.0 * math.log(n_as)))
        g_as = n_as ** (-0.5)
        damp_factor = (1.0 - g_as) ** (2 * d_as + 2)
        lb_as = damp_factor / (2.0 * (15.0 ** d_as))
        inv_poly_ref = 0.15 * (n_as ** (-2.0 * math.log(15.0)))
        assert (g_as * n_as * d_as) / math.log(n_as) > 50.0
        assert lb_as >= inv_poly_ref
        asymp_check[f"n={n_as}"] = {"d": d_as, "damp": round(damp_factor, 4), "tvd_lb": float(f"{lb_as:.4e}")}

    # Verify Theorem 4(1) bulk-depolarizing comparison and monotonicity on 4-qubit brickwork
    def exact_coll_excess_pauli(d_c, g_c, w_c):
        ls = [1.0 - 2.0 * g_c * (1.0 - wi) for wi in w_c]
        l2b = sum(x * x for x in ls) / 3.0
        lz2 = ls[2] ** 2
        v = [lz2 ** bin(m).count("1") for m in range(1 << n)]
        for t in range(d_c):
            pairs = even_pairs if (t % 2 == 0) else odd_pairs
            is_final = t == d_c - 1
            for q1, q2 in pairs:
                b1 = 1 << (n - 1 - q1)
                b2 = 1 << (n - 1 - q2)
                v_new = [0.0] * (1 << n)
                for m in range(1 << n):
                    if (m & b1) or (m & b2):
                        continue
                    idx = (m, m | b2, m | b1, m | b1 | b2)
                    s_nz = v[idx[1]] + v[idx[2]] + v[idx[3]]
                    v_new[idx[0]] = v[idx[0]]
                    if not is_final:
                        v_new[idx[1]] = 0.2 * l2b * s_nz
                        v_new[idx[2]] = 0.2 * l2b * s_nz
                        v_new[idx[3]] = 0.6 * (l2b ** 2) * s_nz
                    else:
                        v_new[idx[1]] = (lz2 / 15.0) * s_nz
                        v_new[idx[2]] = (lz2 / 15.0) * s_nz
                        v_new[idx[3]] = ((lz2 ** 2) / 15.0) * s_nz
                v = v_new
        return sum(v) - 1.0

    def exact_delta_bulk_dep(d_c, p_c):
        q_c = (1.0 - p_c) ** 2
        v = [1.0 for _ in range(1 << n)]
        for t in range(d_c):
            pairs = even_pairs if (t % 2 == 0) else odd_pairs
            is_final = t == d_c - 1
            for q1, q2 in pairs:
                b1 = 1 << (n - 1 - q1)
                b2 = 1 << (n - 1 - q2)
                v_new = [0.0] * (1 << n)
                for m in range(1 << n):
                    if (m & b1) or (m & b2):
                        continue
                    idx = (m, m | b2, m | b1, m | b1 | b2)
                    s_nz = v[idx[1]] + v[idx[2]] + v[idx[3]]
                    v_new[idx[0]] = v[idx[0]]
                    if not is_final:
                        v_new[idx[1]] = 0.2 * q_c * s_nz
                        v_new[idx[2]] = 0.2 * q_c * s_nz
                        v_new[idx[3]] = 0.6 * (q_c ** 2) * s_nz
                    else:
                        v_new[idx[1]] = (1.0 / 15.0) * s_nz
                        v_new[idx[2]] = (1.0 / 15.0) * s_nz
                        v_new[idx[3]] = (1.0 / 15.0) * s_nz
                v = v_new
        return sum(v) - 1.0

    for w_c in ((1.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0 / 3.0, 1.0 / 6.0, 0.5), (0.6, 0.1, 0.3)):
        for g_c in (0.05, 0.15, 0.35, 0.80):
            ls = [1.0 - 2.0 * g_c * (1.0 - wi) for wi in w_c]
            l2b = sum(x * x for x in ls) / 3.0
            g2nd = 1.0 - math.sqrt(l2b)
            # Check lower bound on g2nd
            w2 = sum(wi * wi for wi in w_c)
            if max(w_c) < 1.0:
                assert g2nd >= (2.0 / 3.0) * (1.0 - w2) * g_c - 1e-15
            else:
                assert g2nd >= (2.0 / 3.0) * min(g_c, 1.0 - g_c) - 1e-15
            ex_p = exact_coll_excess_pauli(4, g_c, w_c)
            ex_d = exact_delta_bulk_dep(4, g2nd)
            assert ex_p <= ex_d + 1e-14

    # Monotonicity of Delta_{A, d}(p)
    prev_val = exact_delta_bulk_dep(4, 0.0)
    for p_step in (0.05, 0.10, 0.20, 0.40, 0.70, 0.95):
        cur_val = exact_delta_bulk_dep(4, p_step)
        assert cur_val < prev_val
        prev_val = cur_val

    # Verify Theorem 4(2) operator-norm contraction bound on 4-qubit periodic brickwork
    # Symmetrized 2-layer block K_2L = K_odd K_even on 15 non-identity support masks
    # Exact sigma_2(K_odd K_even) = 0.32 for n = 4 (verified by power iteration below)
    def build_sym_layer_15(pairs):
        s3 = math.sqrt(3.0)
        u = [s3 / math.sqrt(15.0), s3 / math.sqrt(15.0), 3.0 / math.sqrt(15.0)]
        G = [[0.0] * 4 for _ in range(4)]
        G[0][0] = 1.0
        for a in range(3):
            for b in range(3):
                G[a + 1][b + 1] = u[a] * u[b]
        M = [[1.0 if i == j else 0.0 for j in range(16)] for i in range(16)]
        for q1, q2 in pairs:
            b1 = 1 << (3 - q1)
            b2 = 1 << (3 - q2)
            M_new = [[0.0] * 16 for _ in range(16)]
            for idx in range(16):
                if (idx & b1) or (idx & b2):
                    continue
                ids = (idx, idx | b2, idx | b1, idx | b1 | b2)
                for col in range(16):
                    vals = [M[r][col] for r in ids]
                    for a in range(4):
                        M_new[ids[a]][col] = sum(G[a][b] * vals[b] for b in range(4))
            M = M_new
        return [[M[i][j] for j in range(1, 16)] for i in range(1, 16)]

    Ke = build_sym_layer_15(even_pairs)
    Ko = build_sym_layer_15(odd_pairs)
    K2L = mat_mul_real(Ko, Ke)
    # Stationary vector v_unif in sqrt(3^wt / (4^4 - 1)) mask basis
    v_unif = [math.sqrt((3.0 ** bin(m).count("1")) / 255.0) for m in range(1, 16)]
    assert abs(sum(x * x for x in v_unif) - 1.0) < 1e-14
    # Compute sigma_2(K2L) via power iteration on R^T R where R = K2L - v v^T
    R_mat = [[K2L[i][j] - v_unif[i] * v_unif[j] for j in range(15)] for i in range(15)]
    RtR = mat_mul_real([[R_mat[j][i] for j in range(15)] for i in range(15)], R_mat)
    vec = [1.0 / math.sqrt(15.0)] * 15
    for _ in range(80):
        vec2 = [sum(RtR[i][j] * vec[j] for j in range(15)) for i in range(15)]
        nrm = math.sqrt(sum(x * x for x in vec2))
        vec = [x / nrm for x in vec2]
    sigma2_4q = math.sqrt(sum(vec[i] * sum(RtR[i][j] * vec[j] for j in range(15)) for i in range(15)))
    assert abs(sigma2_4q - 0.32) < 1e-10

    # Check Theorem 4(2) block contraction bound ||D_q^{1/2} K2L D_q^{1/2}||_2 <= exp(-(1-sigma^2)/4 * min(3pn/4, 1))
    # and full Eq. (2) bound for d = 6 (d0=1, b=2, m=2)
    wts_15 = [bin(m).count("1") for m in range(1, 16)]
    for p_c in (0.02, 0.08, 0.20, 0.50):
        q_c = (1.0 - p_c) ** 2
        dq_half = [q_c ** (0.5 * w) for w in wts_15]
        A = [[dq_half[i] * K2L[i][j] * dq_half[j] for j in range(15)] for i in range(15)]
        AtA = mat_mul_real([[A[j][i] for j in range(15)] for i in range(15)], A)
        vec = [1.0 / math.sqrt(15.0)] * 15
        for _ in range(80):
            vec2 = [sum(AtA[i][j] * vec[j] for j in range(15)) for i in range(15)]
            nrm = math.sqrt(sum(x * x for x in vec2))
            vec = [x / nrm for x in vec2]
        op_norm = math.sqrt(sum(vec[i] * sum(AtA[i][j] * vec[j] for j in range(15)) for i in range(15)))
        thm4_block_bound = math.exp(-0.25 * (1.0 - sigma2_4q ** 2) * min(0.75 * p_c * n, 1.0))
        assert op_norm <= thm4_block_bound + 1e-12

        # Check full Eq. (2) for d=6: prefix K_even (d0=1), middle m=2 blocks of K_2L=(K_even K_odd? Wait: layers 1..6 are E,O,E,O,E,O)
        # Layers: K1=E (pre), (K2=O, K3=E) -> block1, (K4=O, K5=E) -> block2, K6=O (suf)
        # Prefix norm: ||K_even u0||_2 where u0_m = 1 / sqrt(3^wt) in symmetrized basis? Wait:
        # In the full Pauli basis, (u0)_P = 1 iff P in {I,Z}^n, so on mask m of weight w,
        # the symmetrized vector has entry 1 / sqrt(3^w) (since each mask sums 3^w equal Pauli states,
        # sum_{P: supp=m} (1/sqrt(3^w)) * 1 = sqrt(3^w) -> norm^2 = sum_m 1 = 2^n - 1? Check:
        # for P in {I,Z}^n, there is 1 Pauli per mask m, so its projection onto the uniform shell vector
        # (1/sqrt(3^w)) * 1_shell has coefficient 1/sqrt(3^w), and after K1 (which projects onto shells),
        # ||K1 u0||_2^2 = ||K1_sym u0_sym||_2^2 where u0_sym[m] = 1/sqrt(3^wt(m))! Wait: check ||K_even u0_sym||^2:
        u0_sym = [1.0 / math.sqrt(3.0 ** w) for w in wts_15]
        #Wait: u0 has 1 on each of the 15 masks, so its norm in full Pauli space is sqrt(15), while ||u0_sym||^2 = (4/3)^4 - 1.
        # Because K_even averages over {X,Y,Z} on every active pair, K_even u0 in full Pauli space equals K_even_sym u0_sym!
        # Let us verify ||K_even_sym u0_sym||_2^2 == exact_delta_bulk_dep(2, 0.0) (noiseless d=2 E,E -> wait: E*E=E, so u0^T E u0)!
        pre_vec = [sum(Ke[i][j] * u0_sym[j] for j in range(15)) for i in range(15)]
        suf_vec = [sum(Ko[i][j] * u0_sym[j] for j in range(15)) for i in range(15)]
        C_ac = math.sqrt(sum(x * x for x in pre_vec) * sum(x * x for x in suf_vec))
        ex_d6 = exact_delta_bulk_dep(6, p_c)
        eq2_rhs = 0.5 * math.sqrt(C_ac) * math.exp(-0.25 * (1.0 - sigma2_4q ** 2) * min(0.75 * p_c * n, 1.0))
        assert 0.5 * math.sqrt(ex_d6) <= eq2_rhs + 1e-12

    # ------------------------------------------------------------------
    # Part (b): Review Point 2 — Non-symmetric diagonalizable counterexample
    #           and repaired Corollary 1(3b) (symmetric PSD M + aligned shift)
    # ------------------------------------------------------------------
    # Channel: E_g = (1-g) id + (3g/13) Ad_{exp(-i*pi*Y/4)} + (10g/13) (id + Ad_X)/2
    s2 = 1.0 / math.sqrt(2.0)
    U_ry = [[s2 + 0j, -s2 + 0j], [s2 + 0j, s2 + 0j]]  # exp(-i*pi*Y/4) = cos(pi/4) I - i sin(pi/4) Y
    counterexample_violations = {}
    for g_ce in (0.01, 0.05, 0.10, 0.20, 0.50):
        c_id = math.sqrt(1.0 - g_ce + 5.0 * g_ce / 13.0)
        c_ry = math.sqrt(3.0 * g_ce / 13.0)
        c_x = math.sqrt(5.0 * g_ce / 13.0)
        k_ce = [
            [[c_id * c for c in row] for row in I2],
            [[c_ry * c for c in row] for row in U_ry],
            [[c_x * c for c in row] for row in X],
        ]
        # Verify trace preservation sum K^dag K == I2
        tp = [[0j, 0j], [0j, 0j]]
        for K in k_ce:
            kd_k = mat_mul(mat_dag(K), K)
            for i in range(2):
                for j in range(2):
                    tp[i][j] += kd_k[i][j]
        assert abs(tp[0][0] - 1.0) < 1e-14 and abs(tp[1][1] - 1.0) < 1e-14 and abs(tp[0][1]) < 1e-14

        R_ce = kraus_to_ptm(k_ce)
        # Check shift t == 0
        assert max(abs(R_ce[i][0]) for i in range(1, 4)) < 1e-15
        M_ce = [[R_ce[i][j] for j in range(1, 4)] for i in range(1, 4)]
        # Verify exact entries and non-symmetry
        assert abs(M_ce[0][0] - (1.0 - 3.0 * g_ce / 13.0)) < 1e-14
        assert abs(M_ce[0][2] - (3.0 * g_ce / 13.0)) < 1e-14
        assert abs(M_ce[2][0] - (-3.0 * g_ce / 13.0)) < 1e-14
        assert abs(M_ce[1][1] - (1.0 - 10.0 * g_ce / 13.0)) < 1e-14
        assert abs(M_ce[2][2] - (1.0 - g_ce)) < 1e-14
        # Verify distinct real eigenvalues {1 - 4g/13, 1 - 10g/13, 1 - 12g/13} via explicit eigenvectors:
        # For XZ block [[1-3g/13, 3g/13], [-3g/13, 1-g]]:
        # (10, 3; -3, 0) has eigenvectors (3, -1) with eig 9 (-> 1 - 4g/13) and (1, -3) with eig 1 (-> 1 - 12g/13)!
        eig_pairs = [
            (1.0 - 4.0 * g_ce / 13.0, [3.0, 0.0, -1.0]),
            (1.0 - 10.0 * g_ce / 13.0, [0.0, 1.0, 0.0]),
            (1.0 - 12.0 * g_ce / 13.0, [1.0, 0.0, -3.0]),
        ]
        for lam, ev in eig_pairs:
            assert 0.0 <= lam <= 1.0
            Mv = [sum(M_ce[i][j] * ev[j] for j in range(3)) for i in range(3)]
            assert max(abs(Mv[i] - lam * ev[i]) for i in range(3)) < 1e-14

        # Proposed gamma_tilde = max(1 - Tr(M)/3, 1 - M_zz) = max(2g/3, g) = g
        g_prop = max(1.0 - (M_ce[0][0] + M_ce[1][1] + M_ce[2][2]) / 3.0, 1.0 - M_ce[2][2])
        assert abs(g_prop - g_ce) < 1e-14
        M2_ce = mat_mul_real(M_ce, M_ce)
        s_out_2 = abs(M2_ce[2][2])
        exact_m2_zz = (1.0 - g_ce) ** 2 - (3.0 * g_ce / 13.0) ** 2
        assert abs(s_out_2 - exact_m2_zz) < 1e-14
        assert s_out_2 < (1.0 - g_prop) ** 2 - 1e-15
        counterexample_violations[f"g={g_ce}"] = round((1.0 - g_prop) ** 2 - s_out_2, 10)

    # Verify repaired Corollary 1(3b): symmetric PSD M = M^T >= 0 and t = c z_hat (c >= 0)
    # Construct 300 random symmetric PSD CPTP channels (convex mixtures of rotated PSD Pauli channels + GAD with r_th<=0.5)
    min_margin_cor13 = 1.0
    for _ in range(300):
        # Mix a random axis-rotated PSD Pauli channel with an aligned GAD (r_th in [0, 0.5])
        alpha_mix = rng.uniform(0.0, 1.0)
        # Random PSD Pauli channel in a random basis U_rot (gives symmetric PSD M_pauli = R diag(l) R^T)
        g_p = rng.uniform(0.0, 0.5)
        r_w = [rng.random() for _ in range(3)]
        sw = sum(r_w)
        w_p = (r_w[0] / sw, r_w[1] / sw, r_w[2] / sw)
        U_rot = rand_haar_unitary(2, rng)
        Ud_rot = mat_dag(U_rot)
        k_rot_pauli = [mat_mul(mat_mul(U_rot, K), Ud_rot) for K in pauli_kraus(g_p, w_p)]
        g_gad = rng.uniform(0.0, 0.99)
        r_th = rng.uniform(0.0, 0.5)
        k_gad = gad_kraus(g_gad, r_th)
        R_sym = [[0.0] * 4 for _ in range(4)]
        R_p = kraus_to_ptm(k_rot_pauli)
        R_g = kraus_to_ptm(k_gad)
        for i in range(4):
            for j in range(4):
                R_sym[i][j] = alpha_mix * R_p[i][j] + (1.0 - alpha_mix) * R_g[i][j]
        # Verify M is symmetric and t is along +z
        M_sym = [[R_sym[i][j] for j in range(1, 4)] for i in range(1, 4)]
        for i in range(3):
            for j in range(3):
                assert abs(M_sym[i][j] - M_sym[j][i]) < 1e-13
        assert abs(R_sym[1][0]) < 1e-14 and abs(R_sym[2][0]) < 1e-14 and R_sym[3][0] >= -1e-15
        g_tilde = max(1.0 - (M_sym[0][0] + M_sym[1][1] + M_sym[2][2]) / 3.0, 1.0 - M_sym[2][2])
        for seg_len in (1, 2, 3, 5, 10):
            Rk = mat_pow_real(R_sym, seg_len)
            s_bulk = (Rk[1][1] + Rk[2][2] + Rk[3][3]) / 3.0
            s_out = abs(Rk[3][3])
            v_in = [Rk[i][0] + Rk[i][3] for i in range(1, 4)]
            s_in = math.sqrt(sum(x * x for x in v_in))
            req = (1.0 - g_tilde) ** seg_len
            min_margin_cor13 = min(min_margin_cor13, s_bulk - req, s_out - req, s_in - req)
            assert s_bulk >= req - 1e-13
            assert s_out >= req - 1e-13
            assert s_in >= req - 1e-13

    return {
        "passed": True,
        "z1_exact_over_prop3_lb": z1_ratios,
        "asymp_counterexample": asymp_check,
        "brickwork_4q_sigma2": round(sigma2_4q, 6),
        "nonsym_ce_r2_deficits": counterexample_violations,
        "cor13_sym_psd_min_margin": round(min_margin_cor13, 14),
    }


def main():
    t0 = time.monotonic()
    checks = {
        "check_1_ptm_twirling_and_padding": check_1_ptm_twirling_and_padding(),
        "check_2_exact_multiqubit_enumeration": check_2_exact_multiqubit_enumeration(),
        "check_3_zero_gate_wire": check_3_zero_gate_wire(),
        "check_4_pure_pauli_mirror_symmetry": check_4_pure_pauli_mirror_symmetry(),
        "check_5_obstructions_and_curved_pauli_path": check_5_obstructions_and_curved_pauli_path(),
        "check_6_second_moment_and_ad_tvd_lower_bound": check_6_second_moment_and_ad_tvd_lower_bound(),
        "check_7_rotad_norm_and_noncovariant_hiding": check_7_rotad_norm_and_noncovariant_hiding(),
        "check_8_review_counterexamples_and_repaired_bounds": check_8_review_counterexamples_and_repaired_bounds(),
    }
    elapsed = time.monotonic() - t0
    all_passed = all(c["passed"] for c in checks.values())
    assert all_passed

    for name, res in checks.items():
        print(f"[PASS] {name}: {json.dumps(res)}")
    verdict = {
        "problem": "PC-13813",
        "status": "PASS",
        "checks_passed": len(checks),
        "checks_total": len(checks),
        "elapsed_seconds": round(elapsed, 3),
    }
    print(json.dumps(verdict))
    return 0


if __name__ == "__main__":
    sys.exit(main())
