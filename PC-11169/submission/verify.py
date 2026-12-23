#!/usr/bin/env python3
"""
Independent computational verification for Physics Commons PC-11169 (Revision 2):
"Sparse quantum PCP for efficiently accessible Hamiltonian matrices".

Verifies all theorems, lemmas, explicit constants, constructive pipelines,
reproduced referee counterexamples, and negative controls in submission/solution.md.
Runs cleanly under `python3 -u -B -I -W error verify.py`.
"""

import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import json
import math
import time
import numpy as np
from numpy.polynomial.chebyshev import cheb2poly
from scipy.optimize import brentq, linprog, minimize


def l1_row_norm(M: np.ndarray) -> float:
    """Induced infinity-to-infinity norm max_x sum_y |M_{xy}| (equals ||M||_{1->1} for Hermitian M)."""
    return float(np.max(np.sum(np.abs(M), axis=1)))


def row_sparsity(M: np.ndarray, tol: float = 1e-12) -> int:
    return int(np.max(np.sum(np.abs(M) > tol, axis=1)))


def kron_all(mats):
    out = np.array([[1.0 + 0.0j]])
    for m in mats:
        out = np.kron(out, m)
    return out


def su2(a: float, b: float, c: float) -> np.ndarray:
    cz, sz = math.cos(b / 2.0), math.sin(b / 2.0)
    return np.array([
        [np.exp(-1j * (a + c) / 2.0) * cz, -np.exp(-1j * (a - c) / 2.0) * sz],
        [np.exp(1j * (a - c) / 2.0) * sz, np.exp(1j * (a + c) / 2.0) * cz],
    ], dtype=np.complex128)


def mgg_normalized_adj(m: int) -> np.ndarray:
    """Explicit 8-regular Margulis-Gabber-Galil normalized adjacency matrix on Z_m^2."""
    n2 = m * m
    A = np.zeros((n2, n2), dtype=np.float64)
    for x in range(m):
        for y in range(m):
            u = x * m + y
            nbrs = (
                ((x + 2 * y) % m, y),
                ((x - 2 * y) % m, y),
                ((x + 2 * y + 1) % m, y),
                ((x - 2 * y - 1) % m, y),
                (x, (y + 2 * x) % m),
                (x, (y - 2 * x) % m),
                (x, (y + 2 * x + 1) % m),
                (x, (y - 2 * x - 1) % m),
            )
            for nx, ny in nbrs:
                A[u, nx * m + ny] += 0.125
    return A


def overlapping_mgg_operator(N: int, delta: float) -> tuple[np.ndarray, int]:
    """
    Theorem 2 explicit PSD constant-sparsity expander approximation W_N^q to (1/N) J_N
    satisfying (1 - delta)(I - J_N/N) <= I - W_N^q <= I - J_N/N.
    """
    if N <= 64:
        return np.full((N, N), 1.0 / N, dtype=np.float64), N
    m = int(math.isqrt(N))
    assert m >= 8 and m * m <= N
    A = mgg_normalized_adj(m)
    A2 = A @ A  # PSD, eigenvalues in [0, 25/32]
    WA = np.eye(N, dtype=np.float64)
    WA[: m * m, : m * m] = A2
    WB = np.eye(N, dtype=np.float64)
    WB[N - m * m :, N - m * m :] = A2
    W = 0.5 * (WA + WB)
    # Theoretical spectral gap >= 7/128 => lambda_2(W) <= 121/128
    q = max(1, math.ceil(math.log(1.0 / delta) / math.log(128.0 / 121.0)))
    Wq = np.linalg.matrix_power(W, q)
    return Wq, row_sparsity(Wq)


# ---------------------------------------------------------------------------
# Suite 1: Theorem 1 (Classification of ||Q||_{1->1} = 1 Hermitian projectors)
# ---------------------------------------------------------------------------
def check_theorem_1_classification(rng: np.random.Generator) -> dict:
    # Positive checks: random phase-dressed block-uniform projectors
    max_proj_err = 0.0
    max_l1_err = 0.0
    for d in [4, 6, 8, 12]:
        perm = rng.permutation(d)
        # Partition a subset of [d] into disjoint blocks
        blocks = [perm[:2], perm[2:5]] if d >= 6 else [perm[:2], perm[2:3]]
        thetas = rng.uniform(0.0, 2.0 * math.pi, size=d)
        Q = np.zeros((d, d), dtype=np.complex128)
        for blk in blocks:
            u = np.zeros(d, dtype=np.complex128)
            u[blk] = np.exp(1j * thetas[blk]) / math.sqrt(len(blk))
            Q += np.outer(u, u.conj())
        max_proj_err = max(max_proj_err, float(np.linalg.norm(Q @ Q - Q, 2)))
        max_proj_err = max(max_proj_err, float(np.linalg.norm(Q - Q.conj().T, 2)))
        max_l1_err = max(max_l1_err, abs(l1_row_norm(Q) - 1.0))

    assert max_proj_err < 1e-13
    assert max_l1_err < 1e-13

    # Verify Corollary 1.1: non-diagonal projector has sparsity >= 2; Bell complement has ||Q||_1 = 1
    phi_plus = np.array([1.0, 0.0, 0.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)
    Q_bell_comp = np.eye(4, dtype=np.complex128) - np.outer(phi_plus, phi_plus.conj())
    assert abs(l1_row_norm(Q_bell_comp) - 1.0) < 1e-14
    assert row_sparsity(Q_bell_comp) == 2

    # Negative controls: non-uniform weights, Kitaev Hadamard propagation, and I_4 - |++><++|
    v_nonunif = np.array([math.sqrt(0.3), math.sqrt(0.7)], dtype=np.complex128)
    Q_nonunif = np.outer(v_nonunif, v_nonunif.conj())
    l1_nonunif = l1_row_norm(Q_nonunif)
    assert l1_nonunif > 1.0 + 0.1  # 0.7 + sqrt(0.21) ~ 1.158

    H = np.array([[1.0, 1.0], [1.0, -1.0]], dtype=np.complex128) / math.sqrt(2.0)
    I2 = np.eye(2, dtype=np.complex128)
    Q_prop_H = 0.5 * np.block([[I2, H], [H, I2]])
    l1_QH = l1_row_norm(Q_prop_H)
    assert abs(l1_QH - (1.0 + math.sqrt(2.0)) / 2.0) < 1e-14

    pp = np.full(4, 0.5, dtype=np.complex128)
    Q_pp_comp = np.eye(4, dtype=np.complex128) - np.outer(pp, pp.conj())
    l1_Qpp = l1_row_norm(Q_pp_comp)
    assert abs(l1_Qpp - 1.5) < 1e-14

    # Tensor product sparsity multiplicativity
    P3 = kron_all([Q_prop_H, Q_bell_comp, np.diag([1.0, 0.0])])
    assert row_sparsity(P3) == row_sparsity(Q_prop_H) * row_sparsity(Q_bell_comp) * 1

    return {
        "max_proj_err": max_proj_err,
        "max_l1_err": max_l1_err,
        "l1_bell_comp": l1_row_norm(Q_bell_comp),
        "l1_Q_prop_H": l1_QH,
        "l1_Q_pp_comp": l1_Qpp,
        "l1_nonuniform_control": l1_nonunif,
    }


# ---------------------------------------------------------------------------
# Suite 2: Theorem 2 (Overlapping MGG expander & phase-dressed sparsification)
# ---------------------------------------------------------------------------
def check_theorem_2_sparsification(rng: np.random.Generator) -> dict:
    # 2a. Verify MGG eigenvalue bound <= 5*sqrt(2)/8 for m = 2..12
    mgg_bound = 5.0 * math.sqrt(2.0) / 8.0
    max_mgg_lam = 0.0
    for m in range(2, 13):
        A = mgg_normalized_adj(m)
        assert np.allclose(A, A.T, atol=1e-14)
        eigs = np.sort(np.linalg.eigvalsh(A))
        assert abs(eigs[-1] - 1.0) < 1e-13
        lam = max(abs(eigs[0]), abs(eigs[-2]))
        assert lam <= mgg_bound + 1e-12
        max_mgg_lam = max(max_mgg_lam, lam)

    # 2b. Verify Overlapping MGG gap >= 7/128 and PSD for N > 64
    min_gap_W = 1.0
    for N in [65, 73, 100, 137, 180]:
        m = int(math.isqrt(N))
        A = mgg_normalized_adj(m)
        A2 = A @ A
        WA = np.eye(N)
        WA[: m * m, : m * m] = A2
        WB = np.eye(N)
        WB[N - m * m :, N - m * m :] = A2
        W = 0.5 * (WA + WB)
        assert np.allclose(W, W.T, atol=1e-14)
        assert np.allclose(np.sum(W, axis=1), 1.0, atol=1e-13)
        eigs = np.sort(np.linalg.eigvalsh(W))
        assert eigs[0] >= -1e-13, f"W not PSD at N={N}: min_eig={eigs[0]}"
        gap = 1.0 - eigs[-2]
        assert gap >= 7.0 / 128.0 - 1e-12, f"Gap violation at N={N}: {gap}"
        min_gap_W = min(min_gap_W, gap)

    # 2c. Full phase-dressed tensor-product sparsification with mixed block sizes & forbidden states
    # Block dimensions: 5 x 5 x 4 = 100, with active product block sizes 4*4*4=64 and 5*4*4=80 (>64!)
    # Block 1 (dim 5): C_{1,0}={0,1,2,3} (size 4), forbidden={4}
    # Block 2 (dim 5): C_{2,0}={0,1,2,3,4} (size 5)
    # Block 3 (dim 4): C_{3,0}={0,1,2,3} (size 4) => product block size N = 4*5*4 = 80 > 64!
    def make_block_proj(dim, blocks, phases):
        Q = np.zeros((dim, dim), dtype=np.complex128)
        for blk in blocks:
            u = np.zeros(dim, dtype=np.complex128)
            u[blk] = np.exp(1j * phases[blk]) / math.sqrt(len(blk))
            Q += np.outer(u, u.conj())
        return Q

    th1 = rng.uniform(0, 2 * math.pi, 5)
    th2 = rng.uniform(0, 2 * math.pi, 5)
    th3 = rng.uniform(0, 2 * math.pi, 4)
    Q1 = make_block_proj(5, [[0, 1, 2, 3]], th1)  # index 4 is forbidden
    Q2 = make_block_proj(5, [[0, 1, 2, 3, 4]], th2)
    Q3 = make_block_proj(4, [[0, 1, 2, 3]], th3)
    P = kron_all([Q1, Q2, Q3])
    D = P.shape[0]
    assert D == 100

    # Build sparse approximation P_tilde on the active block C = {0..3} x {0..4} x {0..3} (size 80)
    delta = 0.25
    W80, _ = overlapping_mgg_operator(80, delta)
    # Wait: W80 uses q steps; for testing constant-sparsity sandwich check exact eigenvalues
    P_tilde = np.zeros((D, D), dtype=np.complex128)
    active_indices = []
    active_phases = []
    for i1 in range(4):
        for i2 in range(5):
            for i3 in range(4):
                active_indices.append((i1 * 5 + i2) * 4 + i3)
                active_phases.append(th1[i1] + th2[i2] + th3[i3])
    idx = np.array(active_indices)
    D_phase = np.diag(np.exp(1j * np.array(active_phases)))
    P_tilde[np.ix_(idx, idx)] = D_phase @ W80 @ D_phase.conj().T

    # Check exact one-sided and two-sided operator sandwich:
    # (1 - delta)(I - P) <= I - P_tilde <= I - P
    I_D = np.eye(D, dtype=np.complex128)
    H_exact = I_D - P
    H_sparse = I_D - P_tilde
    err_norm = float(np.linalg.norm(P_tilde - P, 2))
    assert err_norm <= delta + 1e-12
    eigs_upper = np.linalg.eigvalsh(H_exact - H_sparse)
    eigs_lower = np.linalg.eigvalsh(H_sparse - (1.0 - delta) * H_exact)
    assert np.min(eigs_upper) >= -1e-12
    assert np.min(eigs_lower) >= -1e-12

    # 2d. Also verify explicit AGHP epsilon-biased set sparsification for |C| <= 2
    # Construct AGHP polynomial-evaluation set over GF(2^k) for L = 4, eps <= (L-1)/2^k:
    # Take k = 4 (GF(16), irreducible poly x^4 + x + 1 = 0b10011): (L-1)/16 = 3/16 = 0.1875!
    def gf16_mul(a: int, b: int) -> int:
        res = 0
        for _ in range(4):
            if b & 1:
                res ^= a
            a <<= 1
            if a & 16:
                a ^= 0b10011
            b >>= 1
        return res

    L_bias = 4
    S_bias = []
    for u in range(16):
        # vec_j = <u^j, v> over GF(2) for j=0..L-1
        pows = [1]
        for _ in range(L_bias - 1):
            pows.append(gf16_mul(pows[-1], u))
        for v in range(16):
            bits = [bin(pows[j] & v).count("1") & 1 for j in range(L_bias)]
            S_bias.append(tuple(bits))
    # Verify exact bias <= (L-1)/16 = 0.1875 on all nonzero syndromes
    max_bias = 0.0
    for s_int in range(1, 1 << L_bias):
        s_bits = [(s_int >> j) & 1 for j in range(L_bias)]
        avg = sum((-1) ** sum(a * b for a, b in zip(s_bits, g)) for g in S_bias) / len(S_bias)
        max_bias = max(max_bias, abs(avg))
    assert max_bias <= (L_bias - 1) / 16.0 + 1e-14

    # Apply to P = bigotimes_{j=1}^4 (D_j * (I + M_j)/2) on 4 blocks of dim 3 (D=81)
    # Each block: M_j swaps 0 <-> 1 with random phase, D_j kills state 2.
    M_list = []
    D_list = []
    Q_list = []
    for _ in range(L_bias):
        ph = rng.uniform(0, 2 * math.pi)
        Mj = np.array([
            [0.0, np.exp(-1j * ph), 0.0],
            [np.exp(1j * ph), 0.0, 0.0],
            [0.0, 0.0, 1.0],
        ], dtype=np.complex128)
        Dj = np.diag([1.0, 1.0, 0.0]).astype(np.complex128)
        M_list.append(Mj)
        D_list.append(Dj)
        Q_list.append(Dj @ (0.5 * (np.eye(3) + Mj)))
    P_aghp = kron_all(Q_list)
    D_tot = kron_all(D_list)
    P_aghp_tilde = np.zeros_like(P_aghp)
    for g in S_bias:
        term = kron_all([M_list[j] if g[j] else np.eye(3, dtype=np.complex128) for j in range(L_bias)])
        P_aghp_tilde += term
    P_aghp_tilde = D_tot @ (P_aghp_tilde / len(S_bias))
    aghp_err = float(np.linalg.norm(P_aghp_tilde - P_aghp, 2))
    assert aghp_err <= max_bias + 1e-12
    # Check two-sided operator sandwich
    I81 = np.eye(81, dtype=np.complex128)
    assert np.min(np.linalg.eigvalsh((1.0 + max_bias) * (I81 - P_aghp) - (I81 - P_aghp_tilde))) >= -1e-12
    assert np.min(np.linalg.eigvalsh((I81 - P_aghp_tilde) - (1.0 - max_bias) * (I81 - P_aghp))) >= -1e-12

    return {
        "max_mgg_lam_m2_to_12": max_mgg_lam,
        "mgg_theoretical_bound": mgg_bound,
        "min_overlapping_mgg_gap": min_gap_W,
        "theoretical_gap_bound": 7.0 / 128.0,
        "tensor_sandwich_spectral_err": err_norm,
        "aghp_max_bias": max_bias,
        "aghp_spectral_err": aghp_err,
    }


# ---------------------------------------------------------------------------
# Suite 3: Theorem 3 (End-to-end Sparse Stoquastic PCP pipeline & MA expander)
# ---------------------------------------------------------------------------
def check_theorem_3_sparse_stoquastic_pcp() -> dict:
    # 3a. Concrete 2-layer equitable stoquastic Hamiltonian on 3 qubits (dim 8)
    # Layer 1: Q1 = |+><+| on q0 (x) I_{q1,q2} (block size 2)
    # Layer 2 (YES): Q2 = I - |1><1|_0 x |1><1|_1 x |1><1|_2? Wait: that has ground state |+00> (energy 0!)
    # Layer 2 (NO):  Q2 = |0><0|_0 x I_{q1,q2} (conflicts with |+><+| on q0 => frustrated!)
    I2 = np.eye(2)
    X = np.array([[0.0, 1.0], [1.0, 0.0]])
    P_plus = 0.5 * (I2 + X)
    P_0 = np.array([[1.0, 0.0], [0.0, 0.0]])
    P_1 = np.array([[0.0, 0.0], [0.0, 1.0]])

    # Build a 2-qubit system with 2 commuting layers (g=2, m1=m2=1, w1=w2=1/2)
    # Layer 1: Q_1 = P_plus (x) P_plus (block size 4, ||Q_1||_1 = 1)
    Q_layer1 = np.kron(P_plus, P_plus)
    # YES Layer 2: Q_2^{yes} = (I - P_1 (x) P_1)? Wait: |++> has overlap with |11>, so pick Q_2^{yes} = P_plus (x) I
    # Better: 3-qubit system where q0, q1 are coins (|++>) and q2 is witness:
    # Layer 1: Q_1 = |+><+|_0 x |+><+|_1 x I_2 (enforces coins in |++>, block size 4)
    # Layer 2 (YES): witness w=0 accepts all coins, witness w=1 rejects coin 11 => Q_2^{yes} = I - |111><111|
    # Layer 2 (NO):  witness w=0 rejects coin 00,11; witness w=1 rejects coin 01,10 => every w rejects 1/2 coins!
    Q1 = np.kron(np.kron(P_plus, P_plus), I2)  # block size 4 on coins, 2 disjoint blocks (w=0, w=1)
    D_yes = np.diag([1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0])  # only (1,1,1) rejected; w=0 has 0 rejections!
    D_no = np.diag([0.0, 1.0, 1.0, 0.0, 1.0, 0.0, 0.0, 1.0])   # each w rejects 2 of 4 coins!

    H_yes = 0.5 * (np.eye(8) - Q1) + 0.5 * (np.eye(8) - D_yes)
    H_no = 0.5 * (np.eye(8) - Q1) + 0.5 * (np.eye(8) - D_no)
    lam_yes = float(np.min(np.linalg.eigvalsh(H_yes)))
    lam_no = float(np.min(np.linalg.eigvalsh(H_no)))
    assert abs(lam_yes) < 1e-14
    assert lam_no > 0.1

    # Apply DL one-shot amplification (t = 2 copies => dim 64)
    # H_DL = 0.5 * (I - Q1^{x 2}) + 0.5 * (I - Q2^{x 2})
    Q1_amp = np.kron(Q1, Q1)
    D_yes_amp = np.kron(D_yes, D_yes)
    D_no_amp = np.kron(D_no, D_no)
    H_dl_yes = 0.5 * (np.eye(64) - Q1_amp) + 0.5 * (np.eye(64) - D_yes_amp)
    H_dl_no = 0.5 * (np.eye(64) - Q1_amp) + 0.5 * (np.eye(64) - D_no_amp)
    lam_dl_yes = float(np.min(np.linalg.eigvalsh(H_dl_yes)))
    lam_dl_no = float(np.min(np.linalg.eigvalsh(H_dl_no)))
    assert abs(lam_dl_yes) < 1e-14
    # Verify rederived DL bound Eq. (2.3): (w_min/g)*(1 - (1 + r_min*gamma/d_nc^2)^(-t/2))^2
    # Here g=2, w_min=1/2, m1=m2=1 => r_min = min(1/0.5, 1/0.5) = 2, d_nc = 1, t = 2
    dl_bound = (0.5 / 2.0) * ((1.0 - (1.0 + 2.0 * lam_no / 1.0) ** (-1.0)) ** 2)
    assert lam_dl_no >= dl_bound - 1e-12

    # Reproduce Point 2 referee counterexample: 3 equally weighted layers of sizes 1, 1, n-1
    # with equimodular rank-one projections of overlap s = (n-1)/(n+1) on the same qubit
    # and n-1 independent ancilla-zero checks: at p(n)=2(n+1) and old t=18, DL energy = (1-s^18)/3 -> 0!
    dl_ce_vals = []
    for n_ce in [10, 50, 200]:
        s_ce = (n_ce - 1.0) / (n_ce + 1.0)
        phi_ce = 2.0 * math.acos(s_ce)
        u1 = np.array([1.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)
        u2 = np.array([1.0, np.exp(1j * phi_ce)], dtype=np.complex128) / math.sqrt(2.0)
        Q1_ce = np.outer(u1, u1.conj())
        Q2_ce = np.outer(u2, u2.conj())
        assert abs(l1_row_norm(Q1_ce) - 1.0) < 1e-14 and abs(l1_row_norm(Q2_ce) - 1.0) < 1e-14
        lam_H_ce = float(np.min(np.linalg.eigvalsh((1.0 / 3.0) * (np.eye(2) - Q1_ce) + (1.0 / 3.0) * (np.eye(2) - Q2_ce))))
        assert lam_H_ce >= 1.0 / (2.0 * (n_ce + 1.0)) - 1e-14
        # Exact DL energy at t=18 is (1 - s^18)/3
        lam_dl_18 = (1.0 - (s_ce ** 18)) / 3.0
        # Rederived Eq. (2.3) with r_min = 3, d_nc = 1, w_min = 1/3, g = 3 gives bound <= lam_dl_18
        # AND choosing t_fix = ceil(2 * d_nc^2 * 2*(n+1) / r_min) gives constant energy >= w_min/(4g) = 1/36!
        rederived_18 = (1.0 / 9.0) * ((1.0 - (1.0 + 3.0 * lam_H_ce) ** (-9.0)) ** 2)
        assert rederived_18 <= lam_dl_18 + 1e-12
        t_fix = max(2, math.ceil(2.0 * 2.0 * (n_ce + 1.0) / 3.0))
        lam_dl_fix = (1.0 - (s_ce ** t_fix)) / 3.0
        assert lam_dl_fix >= 1.0 / 36.0
        dl_ce_vals.append((n_ce, lam_dl_18, lam_dl_fix))
    assert dl_ce_vals[-1][1] < 0.06  # tends to 0 as n -> inf

    # Reproduce Point 1a counterexample: H = [[4,-2],[-2,1]]/8 has eigs {0, 5/8}, stoquastic,
    # yet I - H has row sum 9/8 > 1 (not substochastic!)
    H_ns = np.array([[4.0, -2.0], [-2.0, 1.0]], dtype=np.float64) / 8.0
    eigs_ns = np.sort(np.linalg.eigvalsh(H_ns))
    assert abs(eigs_ns[0]) < 1e-15 and abs(eigs_ns[1] - 5.0 / 8.0) < 1e-15
    assert abs(float(np.max(np.sum(np.eye(2) - H_ns, axis=1))) - 9.0 / 8.0) < 1e-15

    # Reproduce Point 1b counterexample: unnormalized Eq. (5.1) at m=4 all-reject exceeds I (Rayleigh quotient >= 9/8, max eig 5/4)
    A4_ce = mgg_normalized_adj(4)
    H_old_allrej = 0.5 * (np.eye(16) - A4_ce) + 0.5 * np.eye(16)
    assert float(np.max(np.linalg.eigvalsh(H_old_allrej))) >= 9.0 / 8.0 - 1e-12

    # Round-2 Point 1: Reproduce AAV16 Lemma 2 input-energy vs output-energy counterexample!
    # 7 qubits (dim 128): q0 has Q1 = |0><0|, Q2 = |+><+|; q1..q6 have 6 separate ancilla-zero checks |0><0|_j.
    # Input state psi = |+> \otimes (|0^6> + |1^6>)/sqrt(2), d_nc = 1 (only Pi_1 and Pi_2 fail to commute).
    dim7 = 128
    ket0 = np.array([1.0, 0.0])
    ketp = np.array([1.0, 1.0]) / math.sqrt(2.0)
    ket0_6 = np.zeros(64)
    ket0_6[0] = 1.0
    ket1_6 = np.zeros(64)
    ket1_6[63] = 1.0
    psi_r2 = np.kron(ketp, (ket0_6 + ket1_6) / math.sqrt(2.0))
    Q1_r2 = np.kron(P_0, np.eye(64))
    Q2_r2 = np.kron(P_plus, np.eye(64))
    Q3_r2 = np.kron(I2, np.outer(ket0_6, ket0_6))
    # H_sum = (I - Q1) + (I - Q2) + sum_{j=1}^6 (I - |0><0|_j)
    H_sum_r2 = (np.eye(dim7) - Q1_r2) + (np.eye(dim7) - Q2_r2)
    for j in range(6):
        anc_fail = kron_all([I2] + [P_1 if i == j else I2 for i in range(6)]).real
        H_sum_r2 += anc_fail
    Lam_psi = Q1_r2 @ Q2_r2 @ Q3_r2 @ psi_r2
    lam_norm_sq = float(np.dot(Lam_psi, Lam_psi))
    in_energy = float(psi_r2 @ H_sum_r2 @ psi_r2)
    false_input_bnd = 1.0 / (1.0 + in_energy)
    phi_out = Lam_psi / math.sqrt(lam_norm_sq)
    out_energy = float(phi_out @ H_sum_r2 @ phi_out)
    true_aav_bnd = 1.0 / (1.0 + out_energy)
    assert abs(lam_norm_sq - 0.25) < 1e-14
    assert abs(in_energy - 3.5) < 1e-14 and abs(false_input_bnd - 2.0 / 9.0) < 1e-14
    assert lam_norm_sq > false_input_bnd  # false input-energy bound violated (1/4 > 2/9)!
    assert abs(out_energy - 0.5) < 1e-14 and abs(true_aav_bnd - 2.0 / 3.0) < 1e-14
    assert lam_norm_sq <= true_aav_bnd + 1e-14  # true AAV16 Lemma 2 output-energy bound holds!
    assert float(Lam_psi @ H_sum_r2 @ Lam_psi) <= 1.0 * (1.0 - lam_norm_sq) + 1e-14

    # Round-2 Point 2: Reproduce both Theorem 3(3) counterexamples for full block-edge graph ground space!
    # (a) Q = diag(1, 1, 0, 0) has two valid singleton components {0}, {1} -> permits superposition (e0+e1)/sqrt(2)
    Q_diag2 = np.diag([1.0, 1.0, 0.0, 0.0])
    v_sup = np.array([1.0, 1.0, 0.0, 0.0]) / math.sqrt(2.0)
    assert float(v_sup @ (np.eye(4) - Q_diag2) @ v_sup) < 1e-15
    # (b) Q1 projects onto span{(e0+e1)/sqrt(2), e2}, Q2 = diag(1, 0, 1, 0):
    #     V_ok = {0, 2} has induced singleton {0}, yet full block-edge {0, 1} leaves V_ok, killing amplitude at 0!
    u01 = np.array([1.0, 1.0, 0.0, 0.0]) / math.sqrt(2.0)
    e2 = np.array([0.0, 0.0, 1.0, 0.0])
    Q1_blk = np.outer(u01, u01) + np.outer(e2, e2)
    Q2_blk = np.diag([1.0, 0.0, 1.0, 0.0])
    assert abs(l1_row_norm(Q1_blk) - 1.0) < 1e-14 and abs(l1_row_norm(Q2_blk) - 1.0) < 1e-14
    H_blk = 0.5 * (np.eye(4) - Q1_blk) + 0.5 * (np.eye(4) - Q2_blk)
    evals_blk, evecs_blk = np.linalg.eigh(H_blk)
    zero_vecs = evecs_blk[:, evals_blk < 1e-12]
    assert zero_vecs.shape[1] == 1  # only span{e2} survives!
    assert abs(zero_vecs[0, 0]) < 1e-14 and abs(zero_vecs[1, 0]) < 1e-14 and abs(abs(zero_vecs[2, 0]) - 1.0) < 1e-14

    # Sparsify Q1_amp (each of its 4 connected blocks has size 16) using a 4-regular expander on Z_16
    # Specifically, use a symmetric Cayley/MGG expander on Z_4^2 (size 16) with PSD A2!
    A4 = mgg_normalized_adj(4)
    A4_sq = A4 @ A4  # PSD, lambda_2 <= (0.60355)^2 = 0.3643
    delta_16 = float(np.sort(np.linalg.eigvalsh(A4_sq))[-2])
    # Place A4_sq on each of the 4 blocks (indexed by (w1, w2) in {0,1}^2)
    Q1_sparse = np.zeros((64, 64), dtype=np.float64)
    for w1 in range(2):
        for w2 in range(2):
            block_idx = []
            for c1 in range(4):
                for c2 in range(4):
                    s1 = c1 * 2 + w1
                    s2 = c2 * 2 + w2
                    block_idx.append(s1 * 8 + s2)
            idx = np.array(block_idx)
            Q1_sparse[np.ix_(idx, idx)] = A4_sq

    H_sp_yes = 0.5 * (np.eye(64) - Q1_sparse) + 0.5 * (np.eye(64) - D_yes_amp)
    H_sp_no = 0.5 * (np.eye(64) - Q1_sparse) + 0.5 * (np.eye(64) - D_no_amp)
    # Check stoquasticity (all off-diagonal entries <= 0), 0 <= H <= I, exact YES=0, and operator sandwich!
    for H_sp, H_dl in [(H_sp_yes, H_dl_yes), (H_sp_no, H_dl_no)]:
        off_diag = H_sp - np.diag(np.diag(H_sp))
        assert np.max(off_diag) <= 1e-14, "Not stoquastic!"
        eigs = np.linalg.eigvalsh(H_sp)
        assert eigs[0] >= -1e-13 and eigs[-1] <= 1.0 + 1e-13
        assert np.min(np.linalg.eigvalsh(H_dl - H_sp)) >= -1e-12
        assert np.min(np.linalg.eigvalsh(H_sp - (1.0 - delta_16) * H_dl)) >= -1e-12

    lam_sp_yes = float(np.min(np.linalg.eigvalsh(H_sp_yes)))
    lam_sp_no = float(np.min(np.linalg.eigvalsh(H_sp_no)))
    assert abs(lam_sp_yes) < 1e-14
    assert lam_sp_no >= (1.0 - delta_16) * lam_dl_no - 1e-12

    # 3b. Normalized direct O(1)-row-sparse MA expander Hamiltonian:
    #     H_MA = (1/4)*(I_W x L_G) + (1/2)*D_rej  (satisfies 0 <= H_MA <= I AND I - H_MA substochastic!)
    A8 = mgg_normalized_adj(8)
    L_G = np.eye(64) - A8
    gap_G = 1.0 - float(np.sort(np.linalg.eigvalsh(A8))[-2])
    gap_lazy = 0.5 * gap_G
    rej_yes = np.zeros(4 * 64)
    for w in range(1, 4):
        rej_yes[w * 64 : w * 64 + 32] = 1.0
    rej_no = np.zeros(4 * 64)
    for w in range(4):
        rej_no[w * 64 + (w * 7) % 32 : w * 64 + (w * 7) % 32 + 32] = 1.0
    H_ma_yes = 0.25 * np.kron(np.eye(4), L_G) + 0.5 * np.diag(rej_yes)
    H_ma_no = 0.25 * np.kron(np.eye(4), L_G) + 0.5 * np.diag(rej_no)
    H_ma_allrej = 0.25 * np.kron(np.eye(4), L_G) + 0.5 * np.eye(4 * 64)
    assert row_sparsity(H_ma_no) <= 9
    assert np.max(H_ma_no - np.diag(np.diag(H_ma_no))) <= 1e-14
    # Verify 0 <= H_MA <= I even in all-reject case, AND I - H_MA is nonnegative substochastic!
    for Hm in (H_ma_yes, H_ma_no, H_ma_allrej):
        eigs_m = np.linalg.eigvalsh(Hm)
        assert eigs_m[0] >= -1e-13 and eigs_m[-1] <= 1.0 + 1e-13
        P_walk = np.eye(Hm.shape[0]) - Hm
        assert np.min(P_walk) >= -1e-14 and float(np.max(np.sum(P_walk, axis=1))) <= 1.0 + 1e-13
    lam_ma_yes = float(np.min(np.linalg.eigvalsh(H_ma_yes)))
    lam_ma_no = float(np.min(np.linalg.eigvalsh(H_ma_no)))
    assert abs(lam_ma_yes) < 1e-14
    # Adjusted Jordan/Friedrichs lower bound using lazy Laplacian gap_lazy = 0.5 * gap_G:
    friedrichs_bound = 0.25 * (gap_lazy + 1.0 - math.sqrt((gap_lazy - 1.0) ** 2 + 2.0 * gap_lazy))
    assert lam_ma_no >= friedrichs_bound - 1e-12

    return {
        "lam_base_yes": lam_yes,
        "lam_base_no": lam_no,
        "lam_dl_no": lam_dl_no,
        "dl_bound": dl_bound,
        "lam_sparse_yes": lam_sp_yes,
        "lam_sparse_no": lam_sp_no,
        "delta_16": delta_16,
        "ma_expander_sparsity": row_sparsity(H_ma_no),
        "ma_expander_yes": lam_ma_yes,
        "ma_expander_no": lam_ma_no,
        "ma_friedrichs_bound": friedrichs_bound,
        "r2_aav16_lam_sq": lam_norm_sq,
        "r2_aav16_false_in_bnd": false_input_bnd,
        "r2_aav16_true_out_bnd": true_aav_bnd,
        "r2_thm3_3_ker_dim": int(zero_vecs.shape[1]),
    }


# ---------------------------------------------------------------------------
# Suite 4: Theorem 4A (Unbiased entrywise sparsification exponential barrier)
# ---------------------------------------------------------------------------
def check_theorem_4a_unbiased_barrier(rng: np.random.Generator) -> dict:
    H = np.array([[1.0, 1.0], [1.0, -1.0]]) / math.sqrt(2.0)
    I2 = np.eye(2)
    Q_H = 0.5 * np.block([[I2, H], [H, I2]])
    pp = np.full(4, 0.5)
    Q_pp = np.eye(4) - np.outer(pp, pp)
    alpha_H = (1.0 + math.sqrt(2.0)) / 2.0
    alpha_pp = 1.5

    results = {}
    for name, Q, alpha in [("Q_prop_H", Q_H, alpha_H), ("I4_minus_pp", Q_pp, alpha_pp)]:
        rows_info = []
        for L in [1, 2, 3]:
            P = np.real(kron_all([Q] * L))
            l1 = l1_row_norm(P)
            assert abs(l1 - alpha ** L) < 1e-12
            # Verify exact Cauchy-Schwarz lower bound on optimal L1-importance sampling
            row0 = P[0]
            l2_sq = float(np.sum(row0 ** 2))
            s_target = 4.0
            # Optimal p_y = min(1, s_target * |P_0y| / l1) -> wait: if p_y <= 1 for all y, exact equality!
            # Test s_target small enough that p_y = s_target * |P_0y| / l1 <= 1 for all y (L >= 2)
            s_test = min(1.0, float(l1 / np.max(np.abs(row0))))
            p = s_test * np.abs(row0) / l1
            assert np.max(p) <= 1.0 + 1e-12
            exact_var = float(np.sum((row0 ** 2) * (1.0 / np.where(p > 0, p, 1.0) - 1.0) * (np.abs(row0) > 0)))
            cs_bound = (l1 ** 2) / s_test - l2_sq
            assert abs(exact_var - cs_bound) < 1e-11
            rows_info.append((L, l1, cs_bound))
        results[name] = rows_info

    # Monte Carlo cross-check on P = Q_pp^{\otimes 2} (dim 16), s_target = 2.0
    P2 = np.real(kron_all([Q_pp, Q_pp]))
    row0 = P2[0]
    l1 = float(np.sum(np.abs(row0)))
    s_mc = 2.0
    p = np.minimum(1.0, s_mc * np.abs(row0) / l1)
    assert np.max(p) <= 1.0
    n_trials = 4000
    u = rng.uniform(0.0, 1.0, size=(n_trials, len(row0)))
    mask = (u < p).astype(np.float64)
    est = mask * (row0 / p)
    emp_mse = float(np.mean(np.sum((est - row0) ** 2, axis=1)))
    cs_lb = (l1 ** 2) / float(np.sum(p)) - float(np.sum(row0 ** 2))
    assert emp_mse >= 0.85 * cs_lb  # well within Monte Carlo error

    results["mc_emp_mse"] = emp_mse
    results["mc_cs_lower_bound"] = cs_lb
    return results


# ---------------------------------------------------------------------------
# Suite 5: Theorem 4B (Unconditional exp(Omega(sqrt(L))) lower bound & LPs)
# ---------------------------------------------------------------------------
def check_theorem_4b_general_barrier() -> dict:
    # 5a. Monomial symmetry group & commutant of Q_prop,H (|G|=16, dim=2) and Q_prop,Ry(theta) (|G|=8, dim=4)
    H = np.array([[1.0, 1.0], [1.0, -1.0]], dtype=np.complex128) / math.sqrt(2.0)
    I2 = np.eye(2, dtype=np.complex128)
    X = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    Y = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    Z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    Q_H = 0.5 * np.block([[I2, H], [H, I2]])

    U1 = np.block([[np.zeros((2, 2)), I2], [I2, np.zeros((2, 2))]])
    U2 = np.block([[Z, np.zeros((2, 2))], [np.zeros((2, 2)), X]])
    U3 = np.block([[X, np.zeros((2, 2))], [np.zeros((2, 2)), Z]])
    for U in (U1, U2, U3):
        assert row_sparsity(U) == 1
        assert np.allclose(U @ Q_H @ U.conj().T, Q_H)

    # Generate group G_H
    G_H = [np.eye(4, dtype=np.complex128)]
    changed = True
    while changed:
        changed = False
        for g in list(G_H):
            for h in (U1, U2, U3):
                p = g @ h
                if not any(np.allclose(p, x) for x in G_H):
                    G_H.append(p)
                    changed = True
    assert len(G_H) == 16

    # Check commutant dimension = 2
    twirls = []
    for i in range(4):
        for j in range(4):
            E = np.zeros((4, 4), dtype=np.complex128)
            E[i, j] = 1.0
            twirls.append((sum(g @ E @ g.conj().T for g in G_H) / len(G_H)).ravel())
    _, sv, _ = np.linalg.svd(np.array(twirls))
    assert int(np.sum(sv > 1e-10)) == 2

    # Check general Ry(theta) commutant basis {E0, E1, E2, E3}: pairwise disjoint, 1-sparse
    E0 = np.eye(4, dtype=np.complex128)
    E1 = np.block([[Y, np.zeros((2, 2))], [np.zeros((2, 2)), -Y]])
    E2 = np.block([[np.zeros((2, 2)), I2], [I2, np.zeros((2, 2))]])
    E3 = np.block([[np.zeros((2, 2)), 1j * Y], [-1j * Y, np.zeros((2, 2))]])
    supp_sum = sum((np.abs(E) > 1e-12).astype(int) for E in (E0, E1, E2, E3))
    assert np.all(supp_sum == 1), "E0..E3 do not partition the 4x4 matrix!"
    for th in [math.pi / 4, math.pi / 6, math.pi / 10]:
        U_ry = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]], dtype=np.complex128)
        R_ry = np.block([[np.zeros((2, 2)), U_ry.conj().T], [U_ry, np.zeros((2, 2))]])
        assert np.allclose(R_ry, math.cos(th) * E2 + math.sin(th) * E3)

    # Verify exact G_ry-twirling identity on a random 2-block matrix for mixed angles (pi/4, pi/6)
    G1_ry = np.block([[Y, np.zeros((2, 2))], [np.zeros((2, 2)), Y]])
    G2_ry = np.block([[np.zeros((2, 2)), Z], [Z, np.zeros((2, 2))]])
    G_ry = [np.eye(4, dtype=np.complex128)]
    changed = True
    while changed:
        changed = False
        for g in list(G_ry):
            for h in (G1_ry, G2_ry):
                p = g @ h
                if not any(np.allclose(p, x) for x in G_ry):
                    G_ry.append(p)
                    changed = True
    assert len(G_ry) == 8
    E_list = [E0, E1, E2, E3]
    rng_twirl = np.random.default_rng(11169)
    A_rand = rng_twirl.normal(size=(16, 16)) + 1j * rng_twirl.normal(size=(16, 16))
    A_rand = 0.5 * (A_rand + A_rand.conj().T)
    A_twirl = np.zeros_like(A_rand)
    for g1 in G_ry:
        for g2 in G_ry:
            G12 = np.kron(g1, g2)
            A_twirl += G12 @ A_rand @ G12.conj().T
    A_twirl /= 64.0
    assert l1_row_norm(A_twirl) <= l1_row_norm(A_rand) + 1e-12
    # Extract coefficients in {E_a x E_b} using Tr((E_a x E_b)^dag A_twirl) / 16
    c_ab = np.zeros((4, 4), dtype=np.complex128)
    recon = np.zeros_like(A_twirl)
    for a in range(4):
        for b in range(4):
            Eab = np.kron(E_list[a], E_list[b])
            c_ab[a, b] = np.trace(Eab.conj().T @ A_twirl) / 16.0
            recon += c_ab[a, b] * Eab
    assert np.allclose(A_twirl, recon, atol=1e-12)
    assert abs(l1_row_norm(A_twirl) - float(np.sum(np.abs(c_ab)))) < 1e-12
    # Check eigenstate expectations for mixed angles th1=pi/4, th2=pi/6
    thetas_mix = [math.pi / 4.0, math.pi / 6.0]
    for s1 in (0, 1):
        for s2 in (0, 1):
            vecs = []
            for th, sbit in zip(thetas_mix, (s1, s2)):
                # +1 / -1 eigenstate of R_ry(th): (|0,0> + (-1)^s |1> x U|0>)/sqrt(2)
                v = np.array([1.0, 0.0, ((-1) ** sbit) * math.cos(th), ((-1) ** sbit) * math.sin(th)], dtype=np.complex128) / math.sqrt(2.0)
                vecs.append(v)
            psi = np.kron(vecs[0], vecs[1])
            exp_val = complex(psi.conj().T @ A_twirl @ psi)
            # Analytical formula from c_ab (E1 expectation is 0!)
            e_vals = [
                [1.0, 0.0, ((-1) ** s1) * math.cos(thetas_mix[0]), ((-1) ** s1) * math.sin(thetas_mix[0])],
                [1.0, 0.0, ((-1) ** s2) * math.cos(thetas_mix[1]), ((-1) ** s2) * math.sin(thetas_mix[1])],
            ]
            formula_val = sum(c_ab[a, b] * e_vals[0][a] * e_vals[1][b] for a in range(4) for b in range(4))
            assert abs(exp_val - formula_val) < 1e-12

    # 5b. Verify Hoeffding hypergeometric-vs-binomial inequality |K(k,u)| <= (1 - 2k/(3L))^u <= 2^{-u} for k >= 3L/4
    for L in [8, 16, 24, 32]:
        for k in range(math.ceil(0.75 * L), L + 1):
            for u in range(L + 1):
                val = 0.0
                for r in range(max(0, u - (L - k)), min(k, u) + 1):
                    val += (math.comb(k, r) * math.comb(L - k, u - r) / math.comb(L, u)) * ((-1.0 / 3.0) ** r)
                hoeff_bnd = (1.0 - (2.0 * k) / (3.0 * L)) ** u
                assert abs(val) <= hoeff_bnd + 1e-13
                assert abs(val) <= (0.5 ** u) + 1e-13

    # 5c. Exact LP verification of Theorem 4B(1) for Q_prop,H^{otimes L} (shifted A = 0.5*I - H_tilde)
    # Symmetrized eigenvalues F(k) = sum_{u=0}^L a_u K_bool(k, u), |F(k)| <= 0.5, F(0) - F(k) >= gamma for k >= 1
    # Minimize M = sum_{u=0}^L |a_u| * (sqrt(2))^u, and compare with analytical lower bound:
    # M_lb = (gamma / 4) * (sqrt(2))^(0.5*sqrt(gamma * L) - 1)  [since rho = 1/sqrt(2)]
    gamma = 0.5
    rho_H = 1.0 / math.sqrt(2.0)
    lp_H_records = []
    for L in [4, 9, 16, 25, 36, 49]:
        K = np.zeros((L + 1, L + 1), dtype=np.float64)
        for k in range(L + 1):
            for u in range(L + 1):
                val = 0.0
                for r in range(max(0, u - (L - k)), min(k, u) + 1):
                    val += (math.comb(k, r) * math.comb(L - k, u - r) / math.comb(L, u)) * ((-1.0) ** r)
                K[k, u] = val
        weights = np.array([(1.0 / rho_H) ** u for u in range(L + 1)])
        # Variables: a_u^+, a_u^- >= 0 (2*(L+1)), plus scalar t in [-0.5, 0.5 - gamma] so F(0) >= t + gamma, F(k>=1) <= t
        nvar = 2 * (L + 1) + 1
        c_obj = np.concatenate([weights, weights, [0.0]])
        rows_A = []
        rows_b = []
        # -0.5 <= F(k) <= 0.5 for all k
        for k in range(L + 1):
            rows_A.append(np.concatenate([K[k], -K[k], [0.0]]))
            rows_b.append(0.5)
            rows_A.append(np.concatenate([-K[k], K[k], [0.0]]))
            rows_b.append(0.5)
        # F(0) - t >= gamma  <=>  -F(0) + t <= -gamma
        rows_A.append(np.concatenate([-K[0], K[0], [1.0]]))
        rows_b.append(-gamma)
        # F(k) - t <= 0 for k >= 1
        for k in range(1, L + 1):
            rows_A.append(np.concatenate([K[k], -K[k], [-1.0]]))
            rows_b.append(0.0)
        bounds = [(0.0, None)] * (2 * (L + 1)) + [(-0.5, 0.5)]
        res = linprog(c_obj, A_ub=np.array(rows_A), b_ub=np.array(rows_b), bounds=bounds, method="highs")
        assert res.success
        M_opt = float(res.fun)
        M_lb = (gamma / 4.0) * ((1.0 / rho_H) ** (0.5 * math.sqrt(gamma * L) - 1.0))
        assert M_opt >= M_lb - 1e-12, f"Theorem 4B(1) LP bound violated at L={L}: opt={M_opt}, lb={M_lb}"
        lp_H_records.append((L, M_opt, M_lb))

    # 5d. Exact LP verification of Theorem 4B(2) for (I_4 - |++><++|)^{otimes L}
    lp_pp_records = []
    for L in [4, 9, 16, 25, 36, 49]:
        K = np.zeros((L + 1, L + 1), dtype=np.float64)
        for k in range(L + 1):
            for u in range(L + 1):
                val = 0.0
                for r in range(max(0, u - (L - k)), min(k, u) + 1):
                    val += (math.comb(k, r) * math.comb(L - k, u - r) / math.comb(L, u)) * ((-1.0 / 3.0) ** r)
                K[k, u] = val
        c_obj = np.concatenate([np.ones(L + 1), np.ones(L + 1), [0.0]])
        rows_A = []
        rows_b = []
        for k in range(L + 1):
            rows_A.append(np.concatenate([K[k], -K[k], [0.0]]))
            rows_b.append(0.5)
            rows_A.append(np.concatenate([-K[k], K[k], [0.0]]))
            rows_b.append(0.5)
        # F(L) - t >= gamma
        rows_A.append(np.concatenate([-K[L], K[L], [1.0]]))
        rows_b.append(-gamma)
        # F(k) - t <= 0 for k < L
        for k in range(L):
            rows_A.append(np.concatenate([K[k], -K[k], [-1.0]]))
            rows_b.append(0.0)
        bounds = [(0.0, None)] * (2 * (L + 1)) + [(-0.5, 0.5)]
        res = linprog(c_obj, A_ub=np.array(rows_A), b_ub=np.array(rows_b), bounds=bounds, method="highs")
        assert res.success
        M_opt = float(res.fun)
        m_grid = L // 4
        M_lb = (gamma / 4.0) * (2.0 ** (math.sqrt(3.0 * gamma * m_grid / 8.0) - 1.0))
        assert M_opt >= M_lb - 1e-12, f"Theorem 4B(2) LP bound violated at L={L}: opt={M_opt}, lb={M_lb}"
        lp_pp_records.append((L, M_opt, M_lb))

    # 5e. Negative control: for rank-1 |+><+|^{otimes L} (rho = 1, ||Q||_1 = 1), LP optimum is <= 1!
    for L in [4, 16, 36]:
        K = np.zeros((L + 1, L + 1), dtype=np.float64)
        for k in range(L + 1):
            for u in range(L + 1):
                val = 0.0
                for r in range(max(0, u - (L - k)), min(k, u) + 1):
                    val += (math.comb(k, r) * math.comb(L - k, u - r) / math.comb(L, u)) * ((-1.0) ** r)
                K[k, u] = val
        c_obj = np.concatenate([np.ones(L + 1), np.ones(L + 1), [0.0]])
        rows_A, rows_b = [], []
        for k in range(L + 1):
            rows_A.append(np.concatenate([K[k], -K[k], [0.0]]))
            rows_b.append(0.5)
            rows_A.append(np.concatenate([-K[k], K[k], [0.0]]))
            rows_b.append(0.5)
        rows_A.append(np.concatenate([-K[0], K[0], [1.0]]))
        rows_b.append(-gamma)
        for k in range(1, L + 1):
            rows_A.append(np.concatenate([K[k], -K[k], [-1.0]]))
            rows_b.append(0.0)
        bounds = [(0.0, None)] * (2 * (L + 1)) + [(-0.5, 0.5)]
        res = linprog(c_obj, A_ub=np.array(rows_A), b_ub=np.array(rows_b), bounds=bounds, method="highs")
        assert res.success and res.fun <= 1.0 + 1e-12

    return {
        "lp_Q_prop_H": lp_H_records,
        "lp_I4_minus_pp": lp_pp_records,
        "rank1_control_bound": 1.0,
    }


# ---------------------------------------------------------------------------
# Suite 6: Theorem 4C (Matching Chebyshev-L1 randomized sparsifier upper bound)
# ---------------------------------------------------------------------------
def check_theorem_4c_chebyshev_upper_bound(rng: np.random.Generator) -> dict:
    H = np.array([[1.0, 1.0], [1.0, -1.0]], dtype=np.float64) / math.sqrt(2.0)
    I2 = np.eye(2, dtype=np.float64)
    Z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.float64)
    X = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    Q_H = 0.5 * np.block([[I2, H], [H, I2]])
    R_H = np.block([[np.zeros((2, 2)), H], [H, np.zeros((2, 2))]])
    M_Z = np.block([[np.zeros((2, 2)), Z], [Z, np.zeros((2, 2))]])
    M_X = np.block([[np.zeros((2, 2)), X], [X, np.zeros((2, 2))]])
    I4 = np.eye(4, dtype=np.float64)

    records = []
    for L, d in [(2, 3), (3, 4), (4, 5)]:
        P = np.real(kron_all([Q_H] * L))
        X_avg = sum(np.real(kron_all([R_H if i == j else I4 for i in range(L)])) for j in range(L)) / L
        y_mat = (X_avg + (1.0 / L) * np.eye(4 ** L)) / (1.0 - 1.0 / L)
        y1 = (1.0 + 1.0 / L) / (1.0 - 1.0 / L)
        T_prev = np.eye(4 ** L)
        T_curr = y_mat.copy()
        t_prev, t_curr = 1.0, y1
        for _ in range(2, d + 1):
            T_prev, T_curr = T_curr, 2.0 * (y_mat @ T_curr) - T_prev
            t_prev, t_curr = t_curr, 2.0 * y1 * t_curr - t_prev
        P_cheb = T_curr / t_curr
        err = float(np.linalg.norm(P_cheb - P, 2))
        assert abs(err - 1.0 / t_curr) < 1e-12
        assert err <= 2.0 * math.exp(-d / math.sqrt(L)) + 1e-12

        # Exact L1 weight bound W1 <= (z + sqrt(z^2 + 1))^d / T_d(y1)
        c_poly = cheb2poly([0] * d + [1])
        z_val = (math.sqrt(2.0) + 1.0 / L) / (1.0 - 1.0 / L)
        W1 = float(sum(abs(c_poly[r]) * (z_val ** r) for r in range(d + 1)) / t_curr)
        W1_bnd = ((z_val + math.sqrt(z_val ** 2 + 1.0)) ** d) / t_curr
        assert W1 <= W1_bnd + 1e-12
        records.append((L, d, err, W1, W1_bnd))

    # Execute actual 1-sparse monomial sampler for L = 2, d = 3 (dim = 16)
    L, d = 2, 3
    P2 = np.real(kron_all([Q_H, Q_H]))
    c_poly = cheb2poly([0] * d + [1])
    y1 = (1.0 + 1.0 / L) / (1.0 - 1.0 / L)
    # T_3(y1) = 4*y1^3 - 3*y1
    t_d = 4.0 * y1 ** 3 - 3.0 * y1
    z_val = (math.sqrt(2.0) + 1.0 / L) / (1.0 - 1.0 / L)
    r_weights = np.array([abs(c_poly[r]) * (z_val ** r) / t_d for r in range(d + 1)])
    W1 = float(np.sum(r_weights))
    r_probs = r_weights / W1

    # Single-factor choices: I (weight 1/L), M_{Z,j} and M_{X,j} (weight 1/(sqrt(2)*L) each)
    ops = [np.eye(16)]
    op_w = [1.0 / L]
    for j in range(L):
        ops.append(np.real(kron_all([M_Z if i == j else I4 for i in range(L)])))
        op_w.append(1.0 / (math.sqrt(2.0) * L))
        ops.append(np.real(kron_all([M_X if i == j else I4 for i in range(L)])))
        op_w.append(1.0 / (math.sqrt(2.0) * L))
    op_probs = np.array(op_w) / sum(op_w)

    K_samples = 600
    P_mc = np.zeros((16, 16), dtype=np.float64)
    for _ in range(K_samples):
        r = int(rng.choice(d + 1, p=r_probs))
        sgn = 1.0 if c_poly[r] >= 0 else -1.0
        V = np.eye(16)
        for _step in range(r):
            idx = int(rng.choice(len(ops), p=op_probs))
            V = V @ ops[idx]
        # Each V is 1-sparse monomial unitary; (V + V^T)/2 is 2-sparse Hermitian
        assert row_sparsity(V) == 1
        P_mc += W1 * sgn * 0.5 * (V + V.T)
    P_mc /= K_samples
    mc_err = float(np.linalg.norm(P_mc - P2, 2))
    assert mc_err < 0.25, f"Chebyshev sampler spectral error too large: {mc_err}"

    # Point 3 boundary check: at eps = 1/2, the 1-sparse trivial matrix I/2 already achieves error 1/2!
    half_I_err = float(np.linalg.norm(0.5 * np.eye(16) - P2, 2))
    assert abs(half_I_err - 0.5) < 1e-14 and row_sparsity(0.5 * np.eye(16)) == 1

    return {
        "cheb_deterministic": records,
        "sampler_L2_K600_err": mc_err,
        "sampler_L2_W1": W1,
        "half_I_boundary_err": half_I_err,
    }


# ---------------------------------------------------------------------------
# Suite 7: Theorem 5 (Local-basis-change immunity & exact {H, T} minimax)
# ---------------------------------------------------------------------------
def check_theorem_5_local_basis_immunity(rng: np.random.Generator) -> dict:
    I2 = np.eye(2, dtype=np.complex128)
    H = np.array([[1.0, 1.0], [1.0, -1.0]], dtype=np.complex128) / math.sqrt(2.0)
    T = np.diag([1.0, np.exp(1j * math.pi / 4.0)])

    # 7a. Verify exact closed-form ||w U w^dag||_{1->1} formula on 200 random pairs
    max_formula_err = 0.0
    for _ in range(200):
        U = np.exp(1j * rng.uniform(0, 2 * math.pi)) * su2(*rng.uniform(0, 2 * math.pi, 3))
        w = su2(*rng.uniform(0, 2 * math.pi, 3))
        U_rot = w @ U @ w.conj().T
        eigs = np.linalg.eigvals(U)
        # Eigenvalue separation angle phi in [0, pi]
        phi = abs(np.angle(eigs[0] / eigs[1]))
        # Compute m_z from trace with Z after removing global phase
        gphase = np.sqrt(eigs[0] * eigs[1])
        U0 = U_rot / gphase
        # U0 = cos(phi/2) I - i sin(phi/2) (m . sigma)
        s = math.sin(phi / 2.0)
        c = math.cos(phi / 2.0)
        if s > 1e-10:
            mz = abs(np.imag(U0[0, 0] - U0[1, 1]) / (-2.0 * s))
            mz = min(1.0, mz)
        else:
            mz = 1.0
        formula = math.sqrt(c * c + s * s * mz * mz) + s * math.sqrt(max(0.0, 1.0 - mz * mz))
        max_formula_err = max(max_formula_err, abs(formula - l1_row_norm(U_rot)))
    assert max_formula_err < 1e-12

    # 7b. Verify Clock-Basis Invariance Lemma: ||(w_clk x I) Q_U (w_clk^dag x I)||_1 >= (1 + ||U||_1)/2
    min_slack = 1e9
    for _ in range(500):
        U = np.exp(1j * rng.uniform(0, 2 * math.pi)) * su2(*rng.uniform(0, 2 * math.pi, 3))
        w_clk = su2(*rng.uniform(0, 2 * math.pi, 3))
        Q_U = 0.5 * np.block([[I2, U.conj().T], [U, I2]])
        M = np.kron(w_clk, I2) @ Q_U @ np.kron(w_clk.conj().T, I2)
        lb = 0.5 * (1.0 + l1_row_norm(U))
        slack = l1_row_norm(M) - lb
        assert slack >= -1e-13
        min_slack = min(min_slack, slack)

    # 7c. Exact {H, T} minimax constant alpha_* and (1 + alpha_*)/2
    c8, s8 = math.cos(math.pi / 8.0), math.sin(math.pi / 8.0)

    def phi_T(th: float) -> float:
        z = math.cos(th)
        return math.sqrt(c8 * c8 + s8 * s8 * z * z) + s8 * math.sqrt(max(0.0, 1.0 - z * z))

    def phi_H(th: float) -> float:
        return math.cos(math.pi / 4.0 + th) + math.sin(math.pi / 4.0 + th)

    th_star = float(brentq(lambda th: phi_T(th) - phi_H(th), 0.0, math.pi / 4.0, xtol=1e-14))
    alpha_star = phi_T(th_star)
    q_minimax = 0.5 * (1.0 + alpha_star)

    # Verify tightness via explicit optimal w_* = R_y(th_star) (Wait: check axis!)
    # n_T = (0,0,1), n_H = (1/sqrt(2), 0, 1/sqrt(2)); rotating in xz-plane by +th_star maps
    # n_T to angle th_star from z-axis and n_H to angle pi/4 + th_star from z-axis!
    w_opt = su2(0.0, th_star, 0.0)
    val_H_opt = l1_row_norm(w_opt @ H @ w_opt.conj().T)
    val_T_opt = l1_row_norm(w_opt @ T @ w_opt.conj().T)
    assert abs(val_H_opt - alpha_star) < 1e-12
    assert abs(val_T_opt - alpha_star) < 1e-12

    # Multi-start numerical cross-check over all (w_c1, w_c2, w_q) in SU(2)^3
    Q_H = 0.5 * np.block([[I2, H], [H, I2]])
    Q_T = 0.5 * np.block([[I2, T.conj().T], [T, I2]])
    best_num = 10.0
    for _ in range(15):
        x0 = rng.uniform(0, 2 * math.pi, 9)

        def obj(x):
            W1 = np.kron(su2(*x[:3]), su2(*x[6:9]))
            W2 = np.kron(su2(*x[3:6]), su2(*x[6:9]))
            return max(l1_row_norm(W1 @ Q_H @ W1.conj().T), l1_row_norm(W2 @ Q_T @ W2.conj().T))

        res = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 1500})
        best_num = min(best_num, float(res.fun))
    assert best_num >= q_minimax - 1e-9

    return {
        "max_single_qubit_formula_err": max_formula_err,
        "min_clock_invariance_slack": min_slack,
        "theta_star": th_star,
        "alpha_star": alpha_star,
        "q_prop_HT_minimax": q_minimax,
        "numerical_minimax_check": best_num,
    }


def main():
    t0 = time.perf_counter()
    rng = np.random.default_rng(202611169)

    report = {}
    report["theorem_1"] = check_theorem_1_classification(rng)
    report["theorem_2"] = check_theorem_2_sparsification(rng)
    report["theorem_3"] = check_theorem_3_sparse_stoquastic_pcp()
    report["theorem_4a"] = check_theorem_4a_unbiased_barrier(rng)
    report["theorem_4b"] = check_theorem_4b_general_barrier()
    report["theorem_4c"] = check_theorem_4c_chebyshev_upper_bound(rng)
    report["theorem_5"] = check_theorem_5_local_basis_immunity(rng)

    elapsed = time.perf_counter() - t0
    print("=== PC-11169 VERIFICATION SUMMARY ===")
    print(f"Suite 1 (Thm 1 classification & negative controls): PASS (max_l1_err={report['theorem_1']['max_l1_err']:.2e}, ||Q_prop,H||_1={report['theorem_1']['l1_Q_prop_H']:.6f})")
    print(f"Suite 2 (Thm 2 overlapping MGG & AGHP sparsification): PASS (min_gap={report['theorem_2']['min_overlapping_mgg_gap']:.5f} >= {report['theorem_2']['theoretical_gap_bound']:.5f}, err={report['theorem_2']['tensor_sandwich_spectral_err']:.5f})")
    print(f"Suite 3 (Thm 3 sparse stoquastic PCP, MA expander, R2 AAV16 & Thm 3(3)): PASS (YES={report['theorem_3']['lam_sparse_yes']:.2e}, NO={report['theorem_3']['lam_sparse_no']:.5f}, MA_s={report['theorem_3']['ma_expander_sparsity']}, AAV16={report['theorem_3']['r2_aav16_lam_sq']:.3f}>{report['theorem_3']['r2_aav16_false_in_bnd']:.4f}<={report['theorem_3']['r2_aav16_true_out_bnd']:.4f}, ker_dim={report['theorem_3']['r2_thm3_3_ker_dim']})")
    print(f"Suite 4 (Thm 4A unbiased entrywise barrier): PASS (MC MSE={report['theorem_4a']['mc_emp_mse']:.4f} >= CS_LB={report['theorem_4a']['mc_cs_lower_bound']:.4f})")
    print(f"Suite 5 (Thm 4B unconditional exp(Omega(sqrt(L))) barrier & LPs): PASS (L=49 Q_prop,H opt={report['theorem_4b']['lp_Q_prop_H'][-1][1]:.3f} >= lb={report['theorem_4b']['lp_Q_prop_H'][-1][2]:.3f}; I4-pp opt={report['theorem_4b']['lp_I4_minus_pp'][-1][1]:.3f} >= lb={report['theorem_4b']['lp_I4_minus_pp'][-1][2]:.3f})")
    print(f"Suite 6 (Thm 4C Chebyshev-L1 upper bound & sampler): PASS (L=2 sampler err={report['theorem_4c']['sampler_L2_K600_err']:.5f})")
    print(f"Suite 7 (Thm 5 local-basis immunity & exact minimax): PASS (alpha*={report['theorem_5']['alpha_star']:.9f}, (1+alpha*)/2={report['theorem_5']['q_prop_HT_minimax']:.9f}, num={report['theorem_5']['numerical_minimax_check']:.9f})")
    print(f"Elapsed: {elapsed:.2f}s")
    print(json.dumps({"problem": "PC-11169", "status": "ALL_CHECKS_PASSED", "suites_passed": 7, "elapsed_sec": round(elapsed, 3)}))


if __name__ == "__main__":
    main()
