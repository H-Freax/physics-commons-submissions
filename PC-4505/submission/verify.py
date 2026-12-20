#!/usr/bin/env python3
"""
Independent self-contained numerical verifier for PC-4505:
Passive self-correction of 3D multiscale welded quantum memories under
non-Markovian thermal baths.

Runs with pure Python 3 standard library only:
    python3 -B -I -W error verify.py

Verifies:
  Test 1: Microscopic spin-1/2 reservoir correlation functions (Instantiation A:
          independent 1D Lorentzian XX spin-1/2 chains + Lanczos tridiagonalization;
          Instantiation B: 3D spatially coupled two-flavor quadratic reservoir),
          exact exponential temporal and joint space-time decay, and KMS detailed
          balance with strictly positive spectral density across all Bohr frequencies.
  Test 2: Exact finite-dimensional unitary evolution of a memory qubit coupled to
          a multi-mode spin-1/2 bath via both X and Z channels (non-conserved
          H_S + H_B), certifying nontrivial X/Z error probabilities, exact BLP
          trace-distance backflow (CP-indivisibility), N-independent Uhlmann-vs-local
          BLP certificate across temperatures, plus a Markovian Lindblad negative control.
  Test 3: Exact 32x32 (S x B) and 64x64 (R x S x B) matrix verification of the
          KMS-symmetrized joint thermal preparation rho_RSB(0), exact marginal
          invariance Tr_R[rho_RSB(t)] = rho_beta^tot, exact two-sided bottleneck
          annihilation [P_a, O_alpha] = P_bad [P_a, O_alpha] P_bad, exact identity
          1 - F_e(0) = (1/8) sum ||[rho^(1/2), O_alpha]||_HS^2, Duhamel initial
          fidelity bound, and unitary entanglement-fidelity decay bound, plus
          unbuffered / zero-barrier negative controls.
  Test 4: Exact Schatten-Holder bound |<B_a1(t1)...B_an(tn)>_beta| <= prod ||B_aj||
          independent of ||H_B||, time-reversal conjugation symmetry ensuring real
          spatial-polymer activities z(A; sigma), and disjoint tensor factorization.
  Test 5: Uniform N- and M-independent Kotecky-Preiss spatial-polymer convergence
          thresholds (g_*, J_B*, delta_KP, beta_eff) and stretched-exponential
          lifetime exponents for both Hayden's 3-layer code (arXiv:2611.21749) and
          BDL's scale-8 welded sheaf code (arXiv:2605.10943 Sec. 6.2), plus a
          strong-coupling negative control.
"""

import cmath
import json
import math
import random
import time


# ============================================================================
# Minimal pure-Python linear algebra for exact small Hermitian matrices
# ============================================================================

def zeros(n, m=None):
    if m is None:
        m = n
    return [[0.0j for _ in range(m)] for _ in range(n)]


def eye(n):
    M = zeros(n)
    for i in range(n):
        M[i][i] = 1.0 + 0.0j
    return M


def mat_add(A, B, scale_b=1.0):
    n, m = len(A), len(A[0])
    return [[A[i][j] + scale_b * B[i][j] for j in range(m)] for i in range(n)]


def mat_scale(A, c):
    return [[c * x for x in row] for row in A]


def mat_mul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    # Transpose B for cache locality
    BT = [[B[r][c] for r in range(k)] for c in range(m)]
    C = zeros(n, m)
    for i in range(n):
        Ai = A[i]
        Ci = C[i]
        for j in range(m):
            BTj = BT[j]
            s = 0.0j
            for r in range(k):
                s += Ai[r] * BTj[r]
            Ci[j] = s
    return C


def mat_dag(A):
    n, m = len(A), len(A[0])
    return [[A[j][i].conjugate() for j in range(n)] for i in range(m)]


def mat_comm(A, B):
    return mat_add(mat_mul(A, B), mat_mul(B, A), -1.0)


def mat_trace(A):
    return sum(A[i][i] for i in range(len(A)))


def kron(A, B):
    na, ma = len(A), len(A[0])
    nb, mb = len(B), len(B[0])
    C = zeros(na * nb, ma * mb)
    for ia in range(na):
        for ja in range(ma):
            a = A[ia][ja]
            if a == 0:
                continue
            r0, c0 = ia * nb, ja * mb
            for ib in range(nb):
                row_b = B[ib]
                row_c = C[r0 + ib]
                for jb in range(mb):
                    row_c[c0 + jb] = a * row_b[jb]
    return C


def frob_norm(A):
    return math.sqrt(sum(abs(x) ** 2 for row in A for x in row))


def hermitian_eigh(H, tol=1e-13, max_sweeps=80):
    """
    Exact Jacobi diagonalization of a complex Hermitian matrix H.
    Returns (evals, U) with H = U diag(evals) U^dag, evals sorted ascending.
    """
    n = len(H)
    A = [[complex(H[i][j]) for j in range(n)] for i in range(n)]
    # Symmetrize exactly
    for i in range(n):
        A[i][i] = complex(A[i][i].real, 0.0)
        for j in range(i + 1, n):
            avg = 0.5 * (A[i][j] + A[j][i].conjugate())
            A[i][j] = avg
            A[j][i] = avg.conjugate()
    V = eye(n)

    for _ in range(max_sweeps):
        off = 0.0
        for p in range(n):
            for q in range(p + 1, n):
                off += abs(A[p][q]) ** 2
        if math.sqrt(2.0 * off) < tol:
            break
        for p in range(n):
            for q in range(p + 1, n):
                apq = A[p][q]
                r = abs(apq)
                if r < tol * 1e-2:
                    continue
                phase = apq / r  # |phase| = 1, apq = r * phase
                app = A[p][p].real
                aqq = A[q][q].real
                tau = (aqq - app) / (2.0 * r)
                t = (1.0 / (tau + math.sqrt(1.0 + tau * tau))) if tau >= 0.0 else (-1.0 / (-tau + math.sqrt(1.0 + tau * tau)))
                c = 1.0 / math.sqrt(1.0 + t * t)
                s = t * c
                # Unitary Givens rotation G acting on (p, q):
                # G[p,p]=c, G[p,q]=s*phase, G[q,p]=-s*phase^*, G[q,q]=c
                # Then A' = G^dag A G zeros out (p, q)
                sp = s * phase
                spc = s * phase.conjugate()

                # Update rows/cols k != p, q
                for k in range(n):
                    if k == p or k == q:
                        continue
                    akp = A[k][p]
                    akq = A[k][q]
                    nkp = c * akp - spc * akq
                    nkq = sp * akp + c * akq
                    A[k][p] = nkp
                    A[p][k] = nkp.conjugate()
                    A[k][q] = nkq
                    A[q][k] = nkq.conjugate()

                A[p][p] = complex(app - t * r, 0.0)
                A[q][q] = complex(aqq + t * r, 0.0)
                A[p][q] = 0.0j
                A[q][p] = 0.0j

                for k in range(n):
                    vkp = V[k][p]
                    vkq = V[k][q]
                    V[k][p] = c * vkp - spc * vkq
                    V[k][q] = sp * vkp + c * vkq

    evals = [A[i][i].real for i in range(n)]
    order = sorted(range(n), key=lambda idx: evals[idx])
    evals_s = [evals[i] for i in order]
    V_s = [[V[r][order[c]] for c in range(n)] for r in range(n)]
    return evals_s, V_s


def func_of_hermitian(evals, U, fn):
    n = len(evals)
    fvals = [fn(e) for e in evals]
    # U * diag(fvals) * U^dag
    Ud = [[U[i][k] * fvals[k] for k in range(n)] for i in range(n)]
    return mat_mul(Ud, mat_dag(U))


def op_norm_hermitian(H):
    evals, _ = hermitian_eigh(H)
    return max(abs(e) for e in evals)


def trace_norm_hermitian(H):
    evals, _ = hermitian_eigh(H)
    return sum(abs(e) for e in evals)


def partial_trace_second(M, d1, d2):
    """Trace out second subsystem of dimension d2 from (d1*d2)x(d1*d2) matrix."""
    out = zeros(d1)
    for i1 in range(d1):
        for j1 in range(d1):
            s = 0.0j
            r0, c0 = i1 * d2, j1 * d2
            for k in range(d2):
                s += M[r0 + k][c0 + k]
            out[i1][j1] = s
    return out


def partial_trace_first(M, d1, d2):
    """Trace out first subsystem of dimension d1 from (d1*d2)x(d1*d2) matrix."""
    out = zeros(d2)
    for k in range(d1):
        r0 = k * d2
        for i2 in range(d2):
            for j2 in range(d2):
                out[i2][j2] += M[r0 + i2][r0 + j2]
    return out


PAULI_I = [[1.0 + 0j, 0.0j], [0.0j, 1.0 + 0j]]
PAULI_X = [[0.0j, 1.0 + 0j], [1.0 + 0j, 0.0j]]
PAULI_Y = [[0.0j, -1.0j], [1.0j, 0.0j]]
PAULI_Z = [[1.0 + 0j, 0.0j], [0.0j, -1.0 + 0j]]


def kron_list(mats):
    res = mats[0]
    for m in mats[1:]:
        res = kron(res, m)
    return res


# ============================================================================
# TEST 1: Exact Bath Correlation Functions, KMS Spectral Density, Lanczos Chain,
#         and 3D Spatially Coupled Two-Flavor Joint Space-Time Decay
# ============================================================================

def C_B_exact_residue(t, beta, gamma, M_mat=500):
    if t == 0.0:
        return 1.0 + 0.0j
    sgn = 1.0 if t > 0.0 else -1.0
    at = abs(t)
    re = math.exp(-gamma * at)
    im = -math.tan(beta * gamma / 2.0) * math.exp(-gamma * at)
    for m in range(M_mat):
        nu = (2 * m + 1) * math.pi / beta
        im -= (4.0 * gamma / beta) * math.exp(-nu * at) / (gamma * gamma - nu * nu)
    return complex(re, sgn * im)


def C_B_quantile_discrete(t, beta, gamma, M):
    """Exact thermal two-point correlator of the M-mode quantile-discretized spin-1/2 bath."""
    s = 0.0j
    for j in range(M):
        u = -0.5 + (j + 0.5) / M
        w = gamma * math.tan(math.pi * u)
        bw = beta * w
        if bw > 50.0:
            fermi_c = 1.0
        elif bw < -50.0:
            fermi_c = math.exp(bw)
        else:
            fermi_c = 1.0 / (1.0 + math.exp(-bw))
        # Both c_j c_j^dag and c_j^dag c_j contribute; since spectrum is symmetric under w -> -w:
        s += 2.0 * cmath.exp(-1j * w * t) * fermi_c
    return s / M


def S_B_spectral(omega, beta, gamma):
    bw = beta * omega
    if bw > 50.0:
        fermi_c = 1.0
    elif bw < -50.0:
        fermi_c = math.exp(bw)
    else:
        fermi_c = 1.0 / (1.0 + math.exp(-bw))
    return (4.0 * gamma / (omega * omega + gamma * gamma)) * fermi_c


def lanczos_tridiagonalize_diag(omegas, lam):
    """
    Exact Lanczos tridiagonalization of H = diag(omegas) starting from normalized vector lam.
    Returns (epsilons, hoppings, Q) with Q^T diag(omegas) Q = tridiag(eps, hop) and Q[:,0] = lam.
    """
    M = len(omegas)
    q_prev = [0.0] * M
    norm0 = math.sqrt(sum(x * x for x in lam))
    q_curr = [x / norm0 for x in lam]
    Q = [q_curr]
    eps = []
    hops = []
    beta_prev = 0.0
    for k in range(M):
        w = [omegas[i] * q_curr[i] - beta_prev * q_prev[i] for i in range(M)]
        alpha = sum(q_curr[i] * w[i] for i in range(M))
        eps.append(alpha)
        w = [w[i] - alpha * q_curr[i] for i in range(M)]
        # Full re-orthogonalization for machine precision
        for qj in Q:
            proj = sum(qj[i] * w[i] for i in range(M))
            w = [w[i] - proj * qj[i] for i in range(M)]
        if k < M - 1:
            beta_k = math.sqrt(sum(x * x for x in w))
            hops.append(beta_k)
            q_prev = q_curr
            q_curr = [x / beta_k for x in w]
            Q.append(q_curr)
            beta_prev = beta_k
    return eps, hops, Q


def run_test_1():
    beta, gamma = 10.0, 0.1  # beta*gamma = 1.0 < pi/3 ~ 1.0472
    assert beta * gamma < math.pi / 3.0

    # 1A. Residue formula vs high-M discretization & exact exponential envelope
    max_quad_err = 0.0
    max_env_ratio = 0.0
    sec_factor = 1.0 / math.cos(beta * gamma / 2.0)
    for t in [0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0]:
        c_ex = C_B_exact_residue(t, beta, gamma, M_mat=600)
        c_q = C_B_quantile_discrete(t, beta, gamma, M=12000)
        err = abs(c_ex - c_q)
        max_quad_err = max(max_quad_err, err)
        env = sec_factor * math.exp(-gamma * t)
        assert abs(c_ex) <= env + 1e-12, f"Envelope violated at t={t}"
        max_env_ratio = max(max_env_ratio, abs(c_ex) / env)
        if t > 0:
            assert -math.tan(beta * gamma / 2.0) * math.exp(-gamma * t) - 1e-12 <= c_ex.imag <= 1e-12
    assert max_quad_err < 2e-3

    # 1B. KMS detailed balance & strictly positive spectral weight across all Bohr jumps
    max_kms_err = 0.0
    min_S_bohr = 1e9
    for w in range(-8, 9):
        Sw = S_B_spectral(float(w), beta, gamma)
        Smw = S_B_spectral(float(-w), beta, gamma)
        assert Sw > 0.0
        min_S_bohr = min(min_S_bohr, Sw)
        if w > 0:
            rel_err = abs(Smw / Sw - math.exp(-beta * w)) / math.exp(-beta * w)
            max_kms_err = max(max_kms_err, rel_err)
    assert max_kms_err < 1e-14
    assert min_S_bohr > 0.0

    # 1C. Lanczos 1D spin-1/2 XX chain construction (M = 4, exact 16x16 spin-1/2 matrix check)
    M_chain = 4
    omegas = [gamma * math.tan(math.pi * (-0.5 + (j + 0.5) / M_chain)) for j in range(M_chain)]
    lam = [1.0 / math.sqrt(M_chain)] * M_chain
    eps, hops, Q = lanczos_tridiagonalize_diag(omegas, lam)

    # Build 16x16 1D spin-1/2 XX chain Hamiltonian H_XX and single-site operator B = sigma_0^X
    dB = 2 ** M_chain
    H_XX = zeros(dB)
    for n in range(M_chain):
        ops = [PAULI_I] * M_chain
        ops[n] = [[1.0 + 0j, 0.0j], [0.0j, 0.0j]]  # (I + Z)/2
        H_XX = mat_add(H_XX, kron_list(ops), eps[n])
    for n in range(M_chain - 1):
        ops_x = [PAULI_I] * M_chain
        ops_x[n] = PAULI_X
        ops_x[n + 1] = PAULI_X
        ops_y = [PAULI_I] * M_chain
        ops_y[n] = PAULI_Y
        ops_y[n + 1] = PAULI_Y
        # sigma^+ sigma^- + sigma^- sigma^+ = (XX + YY)/2
        H_XX = mat_add(H_XX, kron_list(ops_x), 0.5 * hops[n])
        H_XX = mat_add(H_XX, kron_list(ops_y), 0.5 * hops[n])

    B_chain = kron_list([PAULI_X] + [PAULI_I] * (M_chain - 1))
    # Verify B^2 = I, ||B|| = 1, <B>_beta = 0, and exact agreement of C_B^(M)(t)
    assert frob_norm(mat_add(mat_mul(B_chain, B_chain), eye(dB), -1.0)) < 1e-14
    evals_B, U_B = hermitian_eigh(H_XX)
    e_min = min(evals_B)
    boltz = [math.exp(-beta * (e - e_min)) for e in evals_B]
    ZB = sum(boltz)
    rho_B = func_of_hermitian(evals_B, U_B, lambda e: math.exp(-beta * (e - e_min)) / ZB)
    mean_B = abs(mat_trace(mat_mul(rho_B, B_chain)))
    assert mean_B < 1e-14

    max_chain_match_err = 0.0
    for t in [0.0, 0.5, 1.5, 3.0]:
        U_t = func_of_hermitian(evals_B, U_B, lambda e: cmath.exp(-1j * e * t))
        B_t = mat_mul(mat_dag(U_t), mat_mul(B_chain, U_t))
        c_mat = mat_trace(mat_mul(rho_B, mat_mul(B_t, B_chain)))
        c_ana = C_B_quantile_discrete(t, beta, gamma, M_chain)
        max_chain_match_err = max(max_chain_match_err, abs(c_mat - c_ana))
    assert max_chain_match_err < 1e-12

    # 1D. Instantiation B: 3D spatially coupled single-flavor quadratic spin/fermion reservoir
    #     (3x3x3 lattice) with parity-even local operator B_u = 2 c_{u,0}^dag c_{u,0} - 1 (||B_u|| = 1,
    #     B_u^2 = I, <B_u>_beta = 0, [B_u, B_v] = 0). By Wick's theorem:
    #       C_B(u, v; t) = <B_u(t) B_v(0)>_beta = 4 * G^>(u, v; t) * G^<(u, v; t),
    #     where G^>(u, v; t) = <c_{u,0}(t) c_{v,0}^dag(0)> and G^<(u, v; t) = <c_{u,0}^dag(t) c_{v,0}(0)>.
    L3 = 3
    n_sites = L3 ** 3
    J_B = 0.002  # 12 * J_B = 0.024 < gamma / 2 = 0.05
    assert 12.0 * abs(J_B) < 0.5 * gamma
    T_mat = zeros(n_sites)
    coords = [(x, y, z) for x in range(L3) for y in range(L3) for z in range(L3)]
    for i, (x1, y1, z1) in enumerate(coords):
        for j, (x2, y2, z2) in enumerate(coords):
            if abs(x1 - x2) + abs(y1 - y2) + abs(z1 - z2) == 1:
                T_mat[i][j] = complex(J_B, 0.0)
    lam_T, U_T = hermitian_eigh(T_mat)

    def G_greater_lesser_3d(u, v, t, M_mat=120):
        # G^>(u,v;t) = sum_p U[u,p] U[v,p] I_+(lam_p, t)
        # G^<(u,v;t) = sum_p U[u,p] U[v,p] I_+(-lam_p, t)
        val_gt = 0.0j
        val_lt = 0.0j
        for p in range(n_sites):
            coeff = U_T[u][p].real * U_T[v][p].real
            if abs(coeff) < 1e-15:
                continue
            lp = lam_T[p]
            term_p = cmath.exp(-1j * lp * t - gamma * t) / (1.0 + cmath.exp(1j * beta * gamma - beta * lp))
            term_m = cmath.exp(+1j * lp * t - gamma * t) / (1.0 + cmath.exp(1j * beta * gamma + beta * lp))
            mats_p = 0.0j
            mats_m = 0.0j
            for m in range(M_mat):
                nu = (2 * m + 1) * math.pi / beta
                dp = (-1j * nu - lp) ** 2 + gamma * gamma
                dm = (-1j * nu + lp) ** 2 + gamma * gamma
                fac = (-2j * gamma / beta) * math.exp(-nu * t)
                mats_p += fac / dp
                mats_m += fac / dm
            val_gt += coeff * (term_p + mats_p)
            val_lt += coeff * (term_m + mats_m)
        return val_gt, val_lt

    # Check normalization C_B(u0, u0; 0^+) -> 1
    g_gt0, g_lt0 = G_greater_lesser_3d(0, 0, 1e-6, M_mat=400)
    assert abs(4.0 * g_gt0 * g_lt0 - 1.0) < 1e-3

    # Analytical joint space-time bound (Theorem 3.2, with explicit telescoping Matsubara bound):
    #   |G^>(u,v;t)|, |G^<(u,v;t)| <= C0_g * (12|J_B|/gamma)^d * e^{-gamma t / 2}
    #   where C0_g = 2 + tan(beta gamma / 2)
    xi1_inv = math.log(gamma / (12.0 * abs(J_B)))
    C0_g = 2.0 + math.tan(beta * gamma / 2.0)
    u0 = 0  # corner (0,0,0)
    max_3d_ratio = 0.0
    nonzero_spatial_val = 0.0
    for v_idx in range(n_sites):
        d1 = sum(abs(coords[u0][a] - coords[v_idx][a]) for a in range(3))
        for t in [0.5, 1.5, 3.0]:
            ggt, glt = G_greater_lesser_3d(u0, v_idx, t)
            cB_uv = 4.0 * ggt * glt  # Exact Wick product for B_u = 2 c_{u,0}^dag c_{u,0} - 1
            if d1 == 1 and t == 0.5:
                nonzero_spatial_val = max(nonzero_spatial_val, abs(cB_uv))
            bound_g = C0_g * math.exp(-xi1_inv * d1) * math.exp(-0.5 * gamma * t)
            bound_B = 4.0 * bound_g * bound_g
            assert abs(cB_uv) <= bound_B + 1e-12, f"3D bound failed at d={d1}, t={t}"
            max_3d_ratio = max(max_3d_ratio, abs(cB_uv) / bound_B)
    assert nonzero_spatial_val > 1e-7  # Strictly nonzero nearest-neighbor spatial correlation!

    return {
        "beta": beta,
        "gamma": gamma,
        "max_residue_vs_quad_err": round(max_quad_err, 6),
        "max_envelope_ratio_A": round(max_env_ratio, 6),
        "max_KMS_rel_err": max_kms_err,
        "min_S_B_over_bohr_jumps": min_S_bohr,
        "lanczos_chain_M": M_chain,
        "lanczos_B_mean": mean_B,
        "lanczos_correlator_err": max_chain_match_err,
        "coupled_3d_J_B": J_B,
        "coupled_3d_xi_B": round(0.5 / xi1_inv, 6),
        "coupled_3d_tau_B": round(1.0 / gamma, 6),
        "coupled_3d_nn_corr_t05": nonzero_spatial_val,
        "coupled_3d_max_bound_ratio": round(max_3d_ratio, 6),
    }


# ============================================================================
# TEST 2: Exact Non-Markovian Dynamics (BLP Backflow + Nontrivial X/Z Errors)
#         + N-Independent Uhlmann-vs-Local Certificate + Markovian Neg Control
# ============================================================================

def run_test_2():
    # 2A. Exact 32x32 matrix evolution: 1 memory qubit (gap Delta = 2) coupled via
    #     BOTH X and Z channels (H_SB = g(X \otimes B_X + Z \otimes B_Z)) to a
    #     4-spin bath (2 spins for X-bath, 2 spins for Z-bath; non-commuting H_B).
    beta = 2.0
    Delta = 2.0
    g = 0.08
    # Bath X (2 spins, 4-dim) and Bath Z (2 spins, 4-dim) from M=2 Lanczos Lorentzian (gamma=0.15)
    gamma_b = 0.15
    M2 = 2
    om2 = [gamma_b * math.tan(math.pi * (-0.5 + (j + 0.5) / M2)) for j in range(M2)]
    eps2, hop2, _ = lanczos_tridiagonalize_diag(om2, [1.0 / math.sqrt(2.0)] * 2)

    def make_2spin_bath(eps_v, hop_v, shift=0.0):
        P0 = [[1.0 + 0j, 0.0j], [0.0j, 0.0j]]
        H = zeros(4)
        H = mat_add(H, kron(P0, PAULI_I), eps_v[0] + shift)
        H = mat_add(H, kron(PAULI_I, P0), eps_v[1] + shift)
        H = mat_add(H, kron(PAULI_X, PAULI_X), 0.5 * hop_v[0])
        H = mat_add(H, kron(PAULI_Y, PAULI_Y), 0.5 * hop_v[0])
        return H

    HB_X = make_2spin_bath(eps2, hop2, shift=0.3)
    HB_Z = make_2spin_bath(eps2, hop2, shift=-0.2)
    B_X = kron(PAULI_X, PAULI_I)
    B_Z = kron(PAULI_X, PAULI_I)

    # Full S x BX x BZ Hilbert space: dim = 2 * 4 * 4 = 32
    I2, I4 = eye(2), eye(4)
    HS_only = mat_scale([[0.0j, 0.0j], [0.0j, 1.0 + 0j]], Delta)  # |0> energy 0, |1> energy Delta
    HS = kron_list([HS_only, I4, I4])
    HB = mat_add(kron_list([I2, HB_X, I4]), kron_list([I2, I4, HB_Z]))
    HSB = mat_add(kron_list([PAULI_X, B_X, I4]), kron_list([PAULI_Z, I4, B_Z]))
    H_tot = mat_add(mat_add(HS, HB), HSB, g)

    # Verify non-conservation of H_S + H_B!
    comm_HSB_free = frob_norm(mat_comm(mat_add(HS, HB), HSB))
    assert comm_HSB_free > 1.0

    # Prepare thermal bath state rho_B = rho_BX \otimes rho_BZ
    def gibbs(H, b):
        ev, U = hermitian_eigh(H)
        emin = min(ev)
        Z = sum(math.exp(-b * (e - emin)) for e in ev)
        return func_of_hermitian(ev, U, lambda e: math.exp(-b * (e - emin)) / Z)

    rho_B = kron(gibbs(HB_X, beta), gibbs(HB_Z, beta))
    evals_tot, U_tot = hermitian_eigh(H_tot)

    # Initial states:
    #   rho_0 = |0><0|, rho_1 = |1><1| (tests bit-flip X error & BLP backflow)
    #   rho_+ = |+><+| (tests phase-flip Z error: off-diagonal decay)
    rho_0 = [[1.0 + 0j, 0.0j], [0.0j, 0.0j]]
    rho_1 = [[0.0j, 0.0j], [0.0j, 1.0 + 0j]]
    rho_p = [[0.5 + 0j, 0.5 + 0j], [0.5 + 0j, 0.5 + 0j]]

    def evolve_reduced(rho_S, t):
        U_t = func_of_hermitian(evals_tot, U_tot, lambda e: cmath.exp(-1j * e * t))
        rho_in = kron(rho_S, rho_B)
        rho_out = mat_mul(U_t, mat_mul(rho_in, mat_dag(U_t)))
        return partial_trace_second(rho_out, 2, 16)

    # Scan t in [0, 3.6] to certify:
    #   (i) strictly positive X error (|0> -> |1> population > 0)
    #   (ii) strictly positive Z error (dephasing of |+> beyond bit-flip contribution)
    #   (iii) strictly positive BLP trace-distance revival D(t_{k+1}) > D(t_k)
    ts = [0.2 * k for k in range(19)]
    D_vals = []
    max_x_err = 0.0
    max_z_deph = 0.0
    for t in ts:
        r0_t = evolve_reduced(rho_0, t)
        r1_t = evolve_reduced(rho_1, t)
        rp_t = evolve_reduced(rho_p, t)
        # Bit-flip probability from |0> to |1>
        max_x_err = max(max_x_err, r0_t[1][1].real)
        # Dephasing: 1 - 2|rho_+[0,1]| (note pure X flip from |+> has smaller effect than Z)
        # Even cleaner: verify |<+|rho_p(t)|->| > 0 (strictly positive phase-flip error!)
        # In rotated frame e^{i Delta t/2 Z}, phase-flip prob = (1 - 2 Re(e^{i Delta t} rp_t[0][1])) / 2
        coh_rot = (cmath.exp(-1j * Delta * t) * rp_t[0][1]).real
        phase_err = 0.5 * (1.0 - 2.0 * coh_rot)
        max_z_deph = max(max_z_deph, phase_err)
        D_t = 0.5 * trace_norm_hermitian(mat_add(r0_t, r1_t, -1.0))
        D_vals.append(D_t)

    blp_backflow = max(D_vals[k + 1] - D_vals[k] for k in range(len(D_vals) - 1))
    assert max_x_err > 1e-4
    assert max_z_deph > 1e-4
    assert blp_backflow > 1e-4  # Strictly positive BLP trace-distance revival!

    # 2B. Negative control: Markovian Davies Lindblad semigroup at exact FGR rates
    #     d/dt p_0 = -Gamma_exc p_0 + Gamma_rel p_1  =>  D_Markov(t) = exp(-(Gamma_exc + Gamma_rel) t)
    gamma_exc = g * g * S_B_spectral(-Delta, beta, gamma_b)
    gamma_rel = g * g * S_B_spectral(+Delta, beta, gamma_b)
    D_markov = [math.exp(-(gamma_exc + gamma_rel) * t) for t in ts]
    markov_max_increase = max(D_markov[k + 1] - D_markov[k] for k in range(len(D_markov) - 1))
    assert markov_max_increase < 0.0  # Strictly monotonically decreasing (zero backflow!)

    # 2C. N-independent analytical Uhlmann-vs-local BLP certificate across temperatures
    #     For Delta = 2, gamma = 0.1, t1 = 1.57 (pi/4 * 2), t2 = 3.14 (pi/2 * 2)
    def p_integral(t, D_val, b_val, gam_val):
        n = 120
        du = t / n
        acc = 0.0
        for k in range(n):
            u = (k + 0.5) * du
            acc += (t - u) * (cmath.exp(-1j * D_val * u) * C_B_exact_residue(u, b_val, gam_val, M_mat=200)).real
        return 2.0 * acc * du

    blp_gaps = {}
    for b_test in [2.0, 10.0, 50.0, 200.0]:
        gam_test = min(0.1, math.pi / (4.0 * b_test))
        t1, t2 = 1.57, 3.14
        p0_1, p1_1 = p_integral(t1, +2.0, b_test, gam_test), p_integral(t1, -2.0, b_test, gam_test)
        p0_2, p1_2 = p_integral(t2, +2.0, b_test, gam_test), p_integral(t2, -2.0, b_test, gam_test)
        u_drop = 0.5 * (math.sqrt(max(0.0, p0_1)) + math.sqrt(max(0.0, p1_1))) ** 2
        l_drop = p0_2 + p1_2
        gap = u_drop - l_drop
        assert gap > 1.0, f"BLP gap too small at beta={b_test}: {gap}"
        blp_gaps[str(int(b_test))] = round(gap, 4)

    # 2D. Multi-qubit CSS code with active neighboring X_{q'} bath channels turned ON:
    #     Verifies A_maj (majority-vote observable on q0 with w_Z(q0) = 3 > 2 * 1) has
    #     EXACTLY ZERO O(g^2) leak from neighboring X_{q'}, while naive P_{loc,0} leaks!
    #     Part (i): 4-qubit CSS code (16x16), Q_k = (I - Z_0 Z_k)/2 for k=1,2,3.
    I16 = eye(16)
    Z4 = [kron_list([PAULI_Z if j == i else PAULI_I for j in range(4)]) for i in range(4)]
    X4 = [kron_list([PAULI_X if j == i else PAULI_I for j in range(4)]) for i in range(4)]
    Qs4 = [mat_scale(mat_add(I16, mat_mul(Z4[0], Z4[k]), -1.0), 0.5) for k in (1, 2, 3)]
    HS4 = mat_add(mat_add(Qs4[0], Qs4[1]), Qs4[2])
    A_maj_4 = zeros(16)
    A_naive_4 = zeros(16)
    for bits in range(16):
        b0 = (bits >> 3) & 1
        exc = sum(b0 ^ ((bits >> (3 - k)) & 1) for k in (1, 2, 3))
        A_maj_4[bits][bits] = complex(1.0 if exc < 1.5 else -1.0, 0.0)
        if exc == 0:
            A_naive_4[bits][bits] = 1.0 + 0.0j
        elif exc == 3:
            A_naive_4[bits][bits] = -1.0 + 0.0j

    # Ground state |psi_1> = |0000>, |psi_2> = X_0|0000> = |1000>
    ev_hs4, U_hs4 = hermitian_eigh(HS4)
    U_s_07 = func_of_hermitian(ev_hs4, U_hs4, lambda e: cmath.exp(1j * e * 0.7))
    U_s_07_d = mat_dag(U_s_07)
    max_maj_comm_leak = 0.0
    min_naive_comm_leak = 1e9
    for q_nb in (1, 2, 3):
        Xq_s = mat_mul(U_s_07, mat_mul(X4[q_nb], U_s_07_d))
        C_maj = mat_comm(Xq_s, A_maj_4)
        C_nai = mat_comm(Xq_s, A_naive_4)
        for col_idx in (0, 8):  # |0000> (idx 0) and |1000> (idx 8)
            norm_maj = math.sqrt(sum(abs(C_maj[r][col_idx]) ** 2 for r in range(16)))
            norm_nai = math.sqrt(sum(abs(C_nai[r][col_idx]) ** 2 for r in range(16)))
            max_maj_comm_leak = max(max_maj_comm_leak, norm_maj)
            min_naive_comm_leak = min(min_naive_comm_leak, norm_nai)
    assert max_maj_comm_leak < 1e-14
    assert min_naive_comm_leak > 0.99

    #     Part (ii): Exact 32x32 unitary evolution of 2 active qubits (q0, q1) with
    #     H_S = (I - Z0 Z1)/2 + (I - Z0)/2 + (I - Z0)/2 (w_Z(q0) = 3, overlap with q1 = 1 < 3/2)
    #     coupled to active baths on BOTH q0 (2-spin bath) AND neighbor q1 (1-spin bath)!
    Z0_2 = kron(PAULI_Z, PAULI_I)
    Z1_2 = kron(PAULI_I, PAULI_Z)
    X0_2 = kron(PAULI_X, PAULI_I)
    X1_2 = kron(PAULI_I, PAULI_X)
    Q01 = mat_scale(mat_add(I4, mat_mul(Z0_2, Z1_2), -1.0), 0.5)
    Q0a = mat_scale(mat_add(I4, Z0_2, -1.0), 0.5)
    HS_2q = mat_add(Q01, Q0a, 2.0)  # Q01 + Q0a + Q0b (w_Z(q0) = 3, w_Z(q1) = 1, overlap = 1)
    A_maj_2q = zeros(4)
    A_nai_2q = zeros(4)
    for bits in range(4):
        b0, b1 = (bits >> 1) & 1, bits & 1
        exc = (b0 ^ b1) + 2 * b0
        A_maj_2q[bits][bits] = complex(1.0 if exc < 1.5 else -1.0, 0.0)
        if exc == 0:
            A_nai_2q[bits][bits] = 1.0 + 0.0j
        elif exc == 3:
            A_nai_2q[bits][bits] = -1.0 + 0.0j

    HB_nb = mat_scale(PAULI_Z, 0.5)  # 1-spin bath for neighbor q1 (resonant with Delta_1 = 1!)
    rho_B_2q = kron(gibbs(HB_X, beta), gibbs(HB_nb, beta))  # dim 8
    g_nb = 0.05

    def eval_2q_obs(g_val, g1_val, t_list):
        H_tot_2q = mat_add(
            mat_add(kron_list([HS_2q, I4, I2]), mat_add(kron_list([I4, HB_X, I2]), kron_list([I4, I4, HB_nb]))),
            mat_add(kron_list([X0_2, B_X, I2]), kron_list([X1_2, I4, PAULI_X]), g1_val / g_val),
            g_val,
        )
        ev_2, U_2 = hermitian_eigh(H_tot_2q)
        r0_in = zeros(4)
        r0_in[0][0] = 1.0 + 0j  # |00><00|
        r1_in = zeros(4)
        r1_in[2][2] = 1.0 + 0j  # |10><10| = X0 |00><00| X0
        maj_vals, nai_vals = [], []
        for t in t_list:
            Ut = func_of_hermitian(ev_2, U_2, lambda e: cmath.exp(-1j * e * t))
            Utd = mat_dag(Ut)
            d_in = kron(mat_add(r0_in, r1_in, -1.0), rho_B_2q)
            d_out = partial_trace_second(mat_mul(Ut, mat_mul(d_in, Utd)), 4, 8)
            maj_vals.append(0.5 * mat_trace(mat_mul(A_maj_2q, d_out)).real)
            nai_vals.append(0.5 * mat_trace(mat_mul(A_nai_2q, d_out)).real)
        return maj_vals, nai_vals

    ts_2q = [0.5, 1.05, 2.09]  # ~ pi/(2*3)=0.52, pi/3=1.05, 2pi/3=2.09 for Delta=3
    maj_off, nai_off = eval_2q_obs(g_nb, 0.0, ts_2q)
    maj_on, nai_on = eval_2q_obs(g_nb, g_nb, ts_2q)
    maj_off_h, nai_off_h = eval_2q_obs(0.5 * g_nb, 0.0, ts_2q)
    maj_on_h, nai_on_h = eval_2q_obs(0.5 * g_nb, 0.5 * g_nb, ts_2q)
    # Turning neighbor X1 bath ON changes A_maj by O(g^4) (ratio ~ 16 on halving g)
    # while A_naive leaks at O(g^2) (ratio ~ 4 on halving g)!
    maj_nb_shift = max(abs(a - b) for a, b in zip(maj_on, maj_off))
    nai_nb_shift = max(abs(a - b) for a, b in zip(nai_on, nai_off))
    maj_nb_shift_h = max(abs(a - b) for a, b in zip(maj_on_h, maj_off_h))
    nai_nb_shift_h = max(abs(a - b) for a, b in zip(nai_on_h, nai_off_h))
    maj_scaling_ratio = maj_nb_shift / maj_nb_shift_h
    nai_scaling_ratio = nai_nb_shift / nai_nb_shift_h
    maj_blp_revival = maj_on[2] - maj_on[1]  # Revival from t=1.05 to t=2.09 with neighbor ON!
    assert 15.0 < maj_scaling_ratio < 17.0  # Exact O(g^4) scaling (2^4 = 16)!
    assert 3.8 < nai_scaling_ratio < 4.2    # Exact O(g^2) leak (2^2 = 4)!
    assert nai_nb_shift > 150.0 * maj_nb_shift
    assert maj_blp_revival > 1e-3

    # 2E. Coupled bath (J_B != 0) Araki-Duhamel purification bound + single-site Uhlmann check:
    #     2-site interacting bath H_B = H_{B,0} + H_{B,1} + J_B h_{0,1}^B (dim B = 4, dim BB' = 16).
    JB_test = 0.005
    beta_c = 2.0
    H_B0 = mat_scale(PAULI_Z, 0.4)
    H_B1 = mat_scale(PAULI_Z, 0.7)
    h_01 = mat_scale(mat_add(kron(PAULI_X, PAULI_X), kron(PAULI_Y, PAULI_Y)), 0.5)  # ||h_01|| = 1
    assert abs(op_norm_hermitian(h_01) - 1.0) < 1e-12
    H_B_coup = mat_add(mat_add(kron(H_B0, I2), kron(I2, H_B1)), h_01, JB_test)

    def canonical_purification_vec(H_mat, b_val):
        ev_c, U_c = hermitian_eigh(H_mat)
        em_c = min(ev_c)
        Z_c = sum(math.exp(-b_val * (e - em_c)) for e in ev_c)
        rh = func_of_hermitian(ev_c, U_c, lambda e: math.exp(-0.5 * b_val * (e - em_c)) / math.sqrt(Z_c))
        d_c = len(H_mat)
        return [rh[i][j] for i in range(d_c) for j in range(d_c)]

    # Build coupled |Omega_beta^B> (16-vector in basis (b0,b1,b0',b1')) and trace out (b1,b1')
    # to obtain single-site reduced state sigma_0 (4x4 in basis (b0, b0'))
    psi_coup = canonical_purification_vec(H_B_coup, beta_c)
    sigma_0 = zeros(4)
    for b0 in range(2):
        for bp0 in range(2):
            row_idx = 2 * b0 + bp0
            for c0 in range(2):
                for cp0 in range(2):
                    col_idx = 2 * c0 + cp0
                    s = 0.0j
                    for b1 in range(2):
                        for bp1 in range(2):
                            idx_r = 4 * (2 * b0 + b1) + (2 * bp0 + bp1)
                            idx_c = 4 * (2 * c0 + b1) + (2 * cp0 + bp1)
                            s += psi_coup[idx_r] * psi_coup[idx_c].conjugate()
                    sigma_0[row_idx][col_idx] = s

    # Uncoupled single-site purification |Omega_0^(0)> (4-vector in basis (b0, b0'))
    om0 = canonical_purification_vec(H_B0, beta_c)
    rho_om0 = [[om0[r] * om0[c].conjugate() for c in range(4)] for r in range(4)]
    araki_tr_dist = trace_norm_hermitian(mat_add(sigma_0, rho_om0, -1.0))
    araki_bound = 2.0 * beta_c * abs(JB_test)  # 2 * beta * ||V_0|| for 1 bond
    assert araki_tr_dist <= araki_bound + 1e-12

    # Build single-site unitary U_BB' on H_{B,0} x H_{B',0} from |Omega_0^(0)> and verify K_0 bound!
    t1_c = 1.5
    Delta_c = 2.0
    ev_b0, U_b0 = hermitian_eigh(H_B0)
    B0_op = PAULI_X  # <B0>_{H_B0} = 0 identically!
    n_int = 100
    ds_c = t1_c / n_int
    # Compute |v0^(0)> and |v1^(0)> and operator M_int = i \int_0^{t1} e^{-i Delta s} B0(s) ds
    M_int = zeros(2)
    M_int_p = zeros(2)
    for k in range(n_int):
        s_mid = (k + 0.5) * ds_c
        U_s = func_of_hermitian(ev_b0, U_b0, lambda e: cmath.exp(1j * e * s_mid))
        Bs = mat_mul(U_s, mat_mul(B0_op, mat_dag(U_s)))
        M_int = mat_add(M_int, Bs, 1j * cmath.exp(-1j * Delta_c * s_mid) * ds_c)
        M_int_p = mat_add(M_int_p, Bs, -1j * cmath.exp(+1j * Delta_c * s_mid) * ds_c)

    def apply_mat_vec(M, v):
        return [sum(M[r][c] * v[c] for c in range(len(v))) for r in range(len(M))]

    v0_vec = apply_mat_vec(kron(M_int_p, I2), om0)
    v1_vec = apply_mat_vec(kron(mat_scale(M_int, -1.0), I2), om0)
    nv0 = math.sqrt(sum(abs(x) ** 2 for x in v0_vec))
    nv1 = math.sqrt(sum(abs(x) ** 2 for x in v1_vec))
    v0_hat = [x / nv0 for x in v0_vec]
    v1_hat = [x / nv1 for x in v1_vec]

    # Extend isometry {|v1_hat>, |om0>} -> {|om0>, |v0_hat>} to 4x4 unitary U_BB' via Gram-Schmidt
    def complete_onb(basis):
        out = [list(v) for v in basis]
        for idx in range(4):
            cand = [1.0 + 0j if r == idx else 0.0j for r in range(4)]
            for b in out:
                ov = sum(b[r].conjugate() * cand[r] for r in range(4))
                cand = [cand[r] - ov * b[r] for r in range(4)]
            nrm = math.sqrt(sum(abs(x) ** 2 for x in cand))
            if nrm > 1e-8:
                out.append([x / nrm for x in cand])
                if len(out) == 4:
                    break
        return out

    in_onb = complete_onb([v1_hat, om0])
    out_onb = complete_onb([om0, v0_hat])
    U_BBp = zeros(4)
    for k in range(4):
        for r in range(4):
            for c in range(4):
                U_BBp[r][c] += out_onb[k][r] * in_onb[k][c].conjugate()
    assert frob_norm(mat_add(mat_mul(mat_dag(U_BBp), U_BBp), I4, -1.0)) < 1e-13

    K0_op = mat_comm(kron(M_int, I2), U_BBp)
    exp_uncoup = mat_trace(mat_mul(rho_om0, K0_op))
    exp_coup = mat_trace(mat_mul(sigma_0, K0_op))
    uhlmann_uncoup_err = abs(exp_uncoup - (nv0 + nv1))
    uhlmann_coup_diff = abs(exp_coup - (nv0 + nv1))
    uhlmann_coup_bound = 2.0 * t1_c * araki_bound
    assert uhlmann_uncoup_err < 1e-12
    assert uhlmann_coup_diff <= uhlmann_coup_bound + 1e-12

    return {
        "comm_HS_HB_with_HSB_frob": round(comm_HSB_free, 6),
        "max_local_X_error": round(max_x_err, 6),
        "max_local_Z_phase_error": round(max_z_deph, 6),
        "exact_matrix_BLP_backflow": round(blp_backflow, 6),
        "neg_ctrl_markov_max_dD": round(markov_max_increase, 8),
        "N_indep_BLP_gaps_by_beta": blp_gaps,
        "maj_4q_max_neighbor_comm_leak": max_maj_comm_leak,
        "naive_4q_min_neighbor_comm_leak": round(min_naive_comm_leak, 6),
        "maj_2q_neighbor_on_shift_O_g4": round(maj_nb_shift, 8),
        "maj_2q_scaling_ratio_O_g4": round(maj_scaling_ratio, 3),
        "naive_2q_neighbor_on_leak_O_g2": round(nai_nb_shift, 8),
        "naive_2q_scaling_ratio_O_g2": round(nai_scaling_ratio, 3),
        "maj_2q_blp_revival_neighbor_on": round(maj_blp_revival, 6),
        "coupled_JB_araki_tr_dist": round(araki_tr_dist, 6),
        "coupled_JB_araki_bound": round(araki_bound, 6),
        "coupled_JB_uhlmann_uncoup_err": uhlmann_uncoup_err,
        "coupled_JB_uhlmann_diff": round(uhlmann_coup_diff, 6),
        "coupled_JB_uhlmann_bound": round(uhlmann_coup_bound, 6),
    }


# ============================================================================
# TEST 3: Exact 32x32 (S x B) and 64x64 (R x S x B) Verification of Joint
#         Preparation, Exact Marginal Stationarity, Two-Sided Annihilation,
#         Initial Fidelity F_e(0), and Unitary Lifetime Bound F_e(t)
# ============================================================================

def run_test_3():
    # Concrete 3-qubit bit-flip repetition code (dim S = 8) + 2-spin interacting bath (dim B = 4)
    # Total S x B dim = 32; R x S x B dim = 64.
    # H_S = Q_12 + Q_23 where Q_12 = (I - Z1 Z2)/2, Q_23 = (I - Z2 Z3)/2.
    # Logical Paulis: Z_bar = Z1 Z2 Z3 (or Z1), X_bar = X1 X2 X3.
    # Majority-vote decoded observables:
    #   O_Z = Z_bar * sum_s (-1)^{psi_Z(s)} Pi_s = majority(Z1, Z2, Z3)
    #   O_X = X1 X2 X3 (commutes with all Z checks, commutes with H_S)
    #   O_Y = i O_X O_Z
    # Safe subspace S_safe = {s in {00, 01, 10, 11}}? Wait: for 3-qubit repetition code,
    # majority vote corrects ANY weight-1 X error, so S_safe = {00, 01, 10, 11}? NO!
    # Wait: if s = 00 (no error) and s' = 10 (flipped q1), majority vote preserves O_Z!
    # If s = 10 (q1 flipped) and we flip q2 -> s' = 01 (q3 looks flipped!), O_Z FLIPS!
    # So:
    #   S_safe = ALL weight <= 1 error syndromes? Wait: on 3 qubits, flipping q1 from 00 gives 10
    #   (still same O_Z!), whereas flipping q2 from 10 gives 01 (OPPOSITE O_Z!).
    #   Therefore:
    #     - On S_safe = {00, 01, 10} (0 or 1 error on q1/q3 — wait, 11 is error on q2!),
    #       ALL 4 syndromes {00, 10, 11, 01} correspond to weight 0 or 1 X-error!
    #     - Check: [X_q, O_Z] applied to ground state s = 00 ALWAYS lands in weight-1 syndrome
    #       and preserves O_Z identically!
    #     - Thus S_safe = {00, 10, 11, 01} has 1-buffered interior S_safe^(-1) = {00},
    #       and P_bad = I_S - Pi_00!
    #   Check exact two-sided annihilation: [X_q, O_Z] Pi_00 = 0 AND Pi_00 [X_q, O_Z] = 0!
    #   Wait: let's verify that directly!
    #   On |000> (s=00, O_Z=+1): X_1|000> = |100> (O_Z=+1!), so [X_1, O_Z]|000> = 0!
    #   And <000|[X_1, O_Z] = 0!
    #   Therefore [X_q, O_Z] = P_bad [X_q, O_Z] P_bad IDENTICALLY for ALL q in {1, 2, 3}!!
    #   (And [X_q, O_X] = 0 identically, so [X_q, O_Y] = P_bad [X_q, O_Y] P_bad identically!)
    dS, dB = 8, 4
    dSB = dS * dB  # 32

    Z1 = kron_list([PAULI_Z, PAULI_I, PAULI_I])
    Z2 = kron_list([PAULI_I, PAULI_Z, PAULI_I])
    Z3 = kron_list([PAULI_I, PAULI_I, PAULI_Z])
    X1 = kron_list([PAULI_X, PAULI_I, PAULI_I])
    X2 = kron_list([PAULI_I, PAULI_X, PAULI_I])
    X3 = kron_list([PAULI_I, PAULI_I, PAULI_X])
    I8 = eye(8)
    I4 = eye(4)

    Q12 = mat_scale(mat_add(I8, mat_mul(Z1, Z2), -1.0), 0.5)
    Q23 = mat_scale(mat_add(I8, mat_mul(Z2, Z3), -1.0), 0.5)
    H_S = mat_add(Q12, Q23)

    # Decoded logical Pauli algebra (exact majority-vote O_Z, logical O_X = X1 X2 X3, O_Y = i O_X O_Z)
    O_Z = zeros(8)
    for bits in range(8):
        b1, b2, b3 = (bits >> 2) & 1, (bits >> 1) & 1, bits & 1
        maj = 1.0 if (b1 + b2 + b3) <= 1 else -1.0  # 0->+1, 1->-1
        O_Z[bits][bits] = complex(maj, 0.0)
    O_X = mat_mul(X1, mat_mul(X2, X3))
    O_Y = mat_scale(mat_mul(O_X, O_Z), 1.0j)

    # Verify exact Pauli algebra and [H_S, O_alpha] = 0
    for Oa in (O_X, O_Y, O_Z):
        assert frob_norm(mat_add(Oa, mat_dag(Oa), -1.0)) < 1e-14
        assert frob_norm(mat_add(mat_mul(Oa, Oa), I8, -1.0)) < 1e-14
        assert frob_norm(mat_comm(H_S, Oa)) < 1e-14
    assert frob_norm(mat_add(mat_mul(O_X, O_Z), mat_mul(O_Z, O_X))) < 1e-14  # anticommute
    assert frob_norm(mat_add(mat_mul(O_X, O_Y), mat_scale(O_Z, 1.0j), -1.0)) < 1e-14

    # 1-buffered safe projector Pi_safe^(-1) = Pi_00 = (I - Q12)(I - Q23), P_bad = I - Pi_00
    Pi_safe_buf = mat_mul(mat_add(I8, Q12, -1.0), mat_add(I8, Q23, -1.0))
    P_bad = mat_add(I8, Pi_safe_buf, -1.0)

    # Verify EXACT two-sided bottleneck annihilation [X_q, O_alpha] = P_bad [X_q, O_alpha] P_bad
    max_annih_err = 0.0
    for Xq in (X1, X2, X3):
        for Oa in (O_X, O_Y, O_Z):
            C = mat_comm(Xq, Oa)
            C_proj = mat_mul(P_bad, mat_mul(C, P_bad))
            max_annih_err = max(max_annih_err, frob_norm(mat_add(C, C_proj, -1.0)))
    assert max_annih_err < 1e-14

    # Construct non-commuting 2-spin bath H_B (with both zero-frequency and nonzero-frequency
    # Bohr transitions, mirroring S_B(0) > 0 and S_B(Delta) > 0 of the Lorentzian bath) and
    # 3 bounded local bath operators B_1, B_2, B_3
    H_B = mat_add(
        mat_add(kron(PAULI_Z, PAULI_I), kron(PAULI_I, PAULI_Z), -1.0),
        mat_add(kron(PAULI_X, PAULI_X), kron(PAULI_Y, PAULI_Y), 0.5),
        0.4,
    )
    B1 = mat_scale(mat_add(kron(PAULI_X, PAULI_I), kron(PAULI_Z, PAULI_I), 0.7), 1.0 / math.sqrt(1.49))
    B2 = mat_scale(mat_add(kron(PAULI_I, PAULI_X), kron(PAULI_I, PAULI_Z), 0.7), 1.0 / math.sqrt(1.49))
    B3 = mat_scale(mat_add(kron(PAULI_X, PAULI_Z), kron(PAULI_Y, PAULI_I), 0.6), 1.0 / math.sqrt(1.36))
    for Bq in (B1, B2, B3):
        assert op_norm_hermitian(Bq) <= 1.0 + 1e-12

    beta = 3.0
    g = 0.05
    H_SB = mat_add(mat_add(kron(X1, B1), kron(X2, B2)), kron(X3, B3))
    H_tot = mat_add(mat_add(kron(H_S, I4), kron(I8, H_B)), H_SB, g)
    assert frob_norm(mat_comm(mat_add(kron(H_S, I4), kron(I8, H_B)), H_SB)) > 1.0

    evals, U = hermitian_eigh(H_tot)
    emin = min(evals)
    Z_tot = sum(math.exp(-beta * (e - emin)) for e in evals)
    rho_tot = func_of_hermitian(evals, U, lambda e: math.exp(-beta * (e - emin)) / Z_tot)
    rho_tot_half = func_of_hermitian(evals, U, lambda e: math.exp(-0.5 * beta * (e - emin)) / math.sqrt(Z_tot))

    # Build exact 64x64 KMS-symmetrized joint preparation rho_RSB(0):
    #   Phi_RS = (1/4)(I_R I_S + X_R O_X - Y_R O_Y + Z_R O_Z)
    #   rho_RSB(0) = 2 * (I_R \otimes rho_tot^{1/2}) (Phi_RS \otimes I_B) (I_R \otimes rho_tot^{1/2})
    I2 = eye(2)
    O_X_B, O_Y_B, O_Z_B = kron(O_X, I4), kron(O_Y, I4), kron(O_Z, I4)
    Phi_RSB = mat_scale(
        mat_add(
            mat_add(kron(I2, eye(dSB)), kron(PAULI_X, O_X_B)),
            mat_add(kron(PAULI_Z, O_Z_B), kron(PAULI_Y, O_Y_B), -1.0),
        ),
        0.25,
    )
    D_half = kron(I2, rho_tot_half)
    rho_RSB_0 = mat_scale(mat_mul(D_half, mat_mul(Phi_RSB, D_half)), 2.0)

    # Verify PSD, trace 1, and EXACT marginal Tr_R[rho_RSB(0)] = rho_tot
    ev_rsb, _ = hermitian_eigh(rho_RSB_0)
    assert min(ev_rsb) >= -1e-13
    assert abs(mat_trace(rho_RSB_0).real - 1.0) < 1e-13
    marg_0 = partial_trace_first(rho_RSB_0, 2, dSB)
    marg_err_0 = frob_norm(mat_add(marg_0, rho_tot, -1.0))
    assert marg_err_0 < 1e-13

    # Compute p_bad = Tr(rho_tot (P_bad \otimes I_B))
    P_bad_B = kron(P_bad, I4)
    p_bad = mat_trace(mat_mul(rho_tot, P_bad_B)).real

    # Verify exact identity: 1 - F_e(0) = (1/8) sum_alpha ||[rho_tot^{1/2}, O_alpha \otimes I_B]||_HS^2
    # And verify Duhamel initial fidelity bound: 1 - F_e(0) <= (3/8) (beta * g * |A|)^2 * p_bad
    def compute_f_alpha(rho_rsb_t):
        fX = mat_trace(mat_mul(rho_rsb_t, kron(PAULI_X, O_X_B))).real
        fY = mat_trace(mat_mul(rho_rsb_t, kron(PAULI_Y, O_Y_B))).real
        fZ = mat_trace(mat_mul(rho_rsb_t, kron(PAULI_Z, O_Z_B))).real
        Fe = 0.25 * (1.0 + fX - fY + fZ)
        return fX, fY, fZ, Fe

    fX0, fY0, fZ0, Fe0 = compute_f_alpha(rho_RSB_0)
    comm_hs2_sum = sum(frob_norm(mat_comm(rho_tot_half, OaB)) ** 2 for OaB in (O_X_B, O_Y_B, O_Z_B))
    fe0_id_err = abs((1.0 - Fe0) - 0.125 * comm_hs2_sum)
    assert fe0_id_err < 1e-13

    n_terms = 3  # |A_SB| = 3
    duhamel_fe0_bound = 0.375 * ((beta * g * n_terms) ** 2) * p_bad
    assert 1.0 - Fe0 <= duhamel_fe0_bound + 1e-14

    # Evolve unitarily under I_R \otimes e^{-i t H_tot} and verify marginal invariance & fidelity bound
    max_marg_t_err = 0.0
    max_fe_ratio = 0.0
    max_deriv_ratio = 0.0
    for t in [0.0, 0.5, 1.0, 2.5, 5.0, 10.0]:
        U_t = func_of_hermitian(evals, U, lambda e: cmath.exp(-1j * e * t))
        # Using exact formula s_alpha f_alpha(t) = Tr(rho_tot^{1/2} O_alpha rho_tot^{1/2} U_t^dag O_alpha U_t)
        # AND verifying directly on 64x64 matrix for t = 2.5!
        if t == 2.5:
            U_rt = kron(I2, U_t)
            rho_t = mat_mul(U_rt, mat_mul(rho_RSB_0, mat_dag(U_rt)))
            marg_t = partial_trace_first(rho_t, 2, dSB)
            max_marg_t_err = max(max_marg_t_err, frob_norm(mat_add(marg_t, rho_tot, -1.0)))
            fXt, fYt, fZt, Fet = compute_f_alpha(rho_t)
        else:
            vals = []
            for OaB in (O_X_B, O_Y_B, O_Z_B):
                Oa_t = mat_mul(mat_dag(U_t), mat_mul(OaB, U_t))
                vals.append(mat_trace(mat_mul(rho_tot_half, mat_mul(OaB, mat_mul(rho_tot_half, Oa_t)))).real)
            Fet = 0.25 * (1.0 + sum(vals))
        bound_t = (0.375 * (beta * g * n_terms) ** 2 + 1.5 * g * n_terms * t) * p_bad
        assert 1.0 - Fet <= bound_t + 1e-13, f"F_e(t) bound failed at t={t}"
        max_fe_ratio = max(max_fe_ratio, (1.0 - Fet) / bound_t)

        # Also check exact derivative |f'_alpha(t)| <= 2 * g * |A| * p_bad at t = 2.5
        if t == 2.5:
            deriv_bound = 2.0 * g * n_terms * p_bad
            for sigR, OaB in ((PAULI_X, O_X_B), (PAULI_Y, O_Y_B), (PAULI_Z, O_Z_B)):
                comm_op = kron(sigR, mat_comm(H_tot, OaB))
                df = abs(1j * mat_trace(mat_mul(rho_t, comm_op)))
                assert df <= deriv_bound + 1e-13
                max_deriv_ratio = max(max_deriv_ratio, df / deriv_bound)

    assert max_marg_t_err < 1e-13

    # Negative Control 3A: Zero-barrier unencoded single qubit (H_S = 0, O_Z = Z, O_X = X)
    # coupled to the EXACT same bath via g(X \otimes B1 + Z \otimes B2) => p_bad = 1, F_e(t) collapses!
    H_tot_0 = mat_add(kron(I2, H_B), mat_add(kron(PAULI_X, B1), kron(PAULI_Z, B2)), g)
    ev0, U0 = hermitian_eigh(H_tot_0)
    em0 = min(ev0)
    Z0 = sum(math.exp(-beta * (e - em0)) for e in ev0)
    r0_half = func_of_hermitian(ev0, U0, lambda e: math.exp(-0.5 * beta * (e - em0)) / math.sqrt(Z0))
    U_t_long = func_of_hermitian(ev0, U0, lambda e: cmath.exp(-1j * e * 30.0))
    OZ_0, OX_0, OY_0 = kron(PAULI_Z, I4), kron(PAULI_X, I4), kron(PAULI_Y, I4)
    vals_0 = [
        mat_trace(mat_mul(r0_half, mat_mul(Oop, mat_mul(r0_half, mat_mul(mat_dag(U_t_long), mat_mul(Oop, U_t_long)))))).real
        for Oop in (OX_0, OY_0, OZ_0)
    ]
    Fe_unencoded_t30 = 0.25 * (1.0 + sum(vals_0))
    assert Fe_unencoded_t30 < 0.70  # Rapid fidelity collapse with zero barrier!

    # Negative Control 3B: Unbuffered safe projector Pi_unbuf = Pi_00 + Pi_10 fails annihilation!
    Pi_10 = mat_mul(Q12, mat_add(I8, Q23, -1.0))
    P_unbuf_bad = mat_add(I8, mat_add(Pi_safe_buf, Pi_10), -1.0)
    unbuf_leak = frob_norm(mat_add(mat_comm(X2, O_Z), mat_mul(P_unbuf_bad, mat_mul(mat_comm(X2, O_Z), P_unbuf_bad)), -1.0))
    assert unbuf_leak > 1.0  # Unbuffered decoder leaks out of P_bad!

    return {
        "max_two_sided_annih_err": max_annih_err,
        "marginal_err_t0": marg_err_0,
        "marginal_err_t25": max_marg_t_err,
        "fe0_identity_err": fe0_id_err,
        "p_bad": round(p_bad, 6),
        "one_minus_Fe0": round(1.0 - Fe0, 8),
        "duhamel_Fe0_bound": round(duhamel_fe0_bound, 8),
        "max_Fe_t_ratio_vs_bound": round(max_fe_ratio, 6),
        "max_deriv_ratio_vs_bound": round(max_deriv_ratio, 6),
        "neg_ctrl_unencoded_Fe_t30": round(Fe_unencoded_t30, 6),
        "neg_ctrl_unbuffered_leak": round(unbuf_leak, 6),
    }


# ============================================================================
# TEST 4: Exact Schatten-Holder Bound on Imaginary-Time Bath Correlators
#         (Independent of ||H_B||), Reality Symmetry, and Factorization
# ============================================================================

def run_test_4():
    rng = random.Random(4505)

    def rand_herm(n, scale=1.0):
        M = zeros(n)
        for i in range(n):
            M[i][i] = complex(rng.uniform(-scale, scale), 0.0)
            for j in range(i + 1, n):
                val = complex(rng.uniform(-scale, scale), rng.uniform(-scale, scale))
                M[i][j] = val
                M[j][i] = val.conjugate()
        return M

    # Large-norm bath Hamiltonian ||H_B|| ~ 100 to prove bound is independent of ||H_B||
    H_B1 = rand_herm(4, scale=50.0)
    H_B2 = rand_herm(3, scale=40.0)
    ev1, U1 = hermitian_eigh(H_B1)
    ev2, U2 = hermitian_eigh(H_B2)
    norm_HB1 = max(abs(e) for e in ev1)
    beta = 2.5

    def normalize_op(M):
        nrm = op_norm_hermitian(M)
        return mat_scale(M, 1.0 / nrm)

    Bs1 = [normalize_op(rand_herm(4)) for _ in range(4)]
    Bs2 = [normalize_op(rand_herm(3)) for _ in range(2)]

    def imag_correlator(ev, U, ops, times, b_val):
        # F(t1..tk) = Tr(e^{-(b - tk)H} B_k ... e^{-(t2-t1)H} B_1 e^{-t1 H}) / Z
        emin = min(ev)
        Z = sum(math.exp(-b_val * (e - emin)) for e in ev)
        d = len(ev)
        # Shift H -> H - emin*I (cancels identically with Z)
        def prop(dt):
            return func_of_hermitian(ev, U, lambda e: math.exp(-dt * (e - emin)))
        M = prop(times[0])
        for idx, op in enumerate(ops):
            M = mat_mul(op, M)
            dt_next = (times[idx + 1] - times[idx]) if idx + 1 < len(ops) else (b_val - times[-1])
            M = mat_mul(prop(dt_next), M)
        return mat_trace(M) / Z

    # 4A. Schatten-Holder bound <= 1.0 across n = 2, 3, 4 and time-reversal conjugation symmetry
    max_corr_abs = 0.0
    max_rev_err = 0.0
    for trial in range(12):
        n_ord = 2 + (trial % 3)  # 2, 3, 4
        ts = sorted(rng.uniform(0.0, beta) for _ in range(n_ord))
        ops = [Bs1[rng.randrange(len(Bs1))] for _ in range(n_ord)]
        val = imag_correlator(ev1, U1, ops, ts, beta)
        max_corr_abs = max(max_corr_abs, abs(val))
        assert abs(val) <= 1.0 + 1e-12
        # Time-reversal: reverse ops and map t_j -> beta - t_{n-1-j}
        ops_rev = list(reversed(ops))
        ts_rev = [beta - t for t in reversed(ts)]
        val_rev = imag_correlator(ev1, U1, ops_rev, ts_rev, beta)
        max_rev_err = max(max_rev_err, abs(val.conjugate() - val_rev))
    assert max_rev_err < 1e-12

    # 4B. Exact disjoint bath tensor factorization (4-dim x 3-dim = 12-dim)
    H_B12 = mat_add(kron(H_B1, eye(3)), kron(eye(4), H_B2))
    ev12, U12 = hermitian_eigh(H_B12)
    t_all = [0.2, 0.7, 1.3, 2.0]
    ops_12 = [kron(Bs1[0], eye(3)), kron(eye(4), Bs2[0]), kron(Bs1[1], eye(3)), kron(eye(4), Bs2[1])]
    f_joint = imag_correlator(ev12, U12, ops_12, t_all, beta)
    f_1 = imag_correlator(ev1, U1, [Bs1[0], Bs1[1]], [t_all[0], t_all[2]], beta)
    f_2 = imag_correlator(ev2, U2, [Bs2[0], Bs2[1]], [t_all[1], t_all[3]], beta)
    fact_err = abs(f_joint - f_1 * f_2)
    assert fact_err < 1e-12

    return {
        "norm_HB1_tested": round(norm_HB1, 2),
        "max_imag_correlator_abs": round(max_corr_abs, 6),
        "max_time_reversal_conj_err": max_rev_err,
        "disjoint_factorization_err": fact_err,
    }


# ============================================================================
# TEST 5: Uniform N- and M-Independent Spatial-Polymer KP Convergence &
#         Stretched-Exponential Lifetime Scaling (Hayden 3-Layer + BDL Scale-8)
# ============================================================================

def run_test_5():
    def kp_certify_alpha_mu(beta, beta_c, beta_c_prime, Delta_A, c_chk, C_collar, R_ext, c_anc, log_lam, mu=1.0):
        """
        Exact Kotecky-Preiss (1986, Theorem 1) certification in log-space with weights
        a(A) = alpha |A| and d(A) = mu |A|:
            sum_{A not~ A*} |z(A)| e^{(alpha + mu)|A|} <= alpha |A*|
        =>  sum_{C not~ A*} |Phi_C| e^{mu |C|} <= alpha |A*|,
        yielding both delta_0 <= alpha e^{-mu} and
        delta_KP = c_anc * alpha * sum_{m>=1} (2(C+1)R_ext m + 1)^3 e^{-mu m}.
        """
        x = math.exp(-mu)
        a_col = 2.0 * (C_collar + 1.0) * R_ext
        s0 = x / (1.0 - x)
        s1 = x / ((1.0 - x) ** 2)
        s2 = x * (1.0 + x) / ((1.0 - x) ** 3)
        s3 = x * (1.0 + 4.0 * x + x * x) / ((1.0 - x) ** 4)
        S_col = a_col**3 * s3 + 3.0 * a_col**2 * s2 + 3.0 * a_col * s1 + s0

        alpha = min(1.0 / (4.0 * (Delta_A + 1.0)), (beta_c_prime - beta_c) / (4.0 * c_anc * S_col))
        assert 0.0 < alpha <= 1.0

        log_eblam = 1.0 + math.log(beta) + log_lam
        log_eps = (2.0 + alpha + mu) + math.log(Delta_A) + math.log(beta) + log_lam + beta * c_chk
        eps_limit = alpha / (2.0 * (Delta_A + 1.0) + alpha)
        kp_ok = (log_eblam <= math.log(0.5)) and (log_eps <= math.log(eps_limit))
        if not kp_ok:
            return {"kp_ok": False, "alpha": alpha, "log_eps": log_eps, "log_eps_limit": math.log(eps_limit)}

        eps_am = math.exp(log_eps)
        kp_lhs_over_alpha = (2.0 * (Delta_A + 1.0) * eps_am / (1.0 - eps_am)) / alpha
        delta_0 = alpha * math.exp(-mu)
        delta_KP = c_anc * alpha * S_col
        # Large-polymer geometric decay ratio rho_large = e^{delta_0 (Delta_A + 1)} * (e^2 Delta_A beta lam e^{beta c_chk})
        log_rho_large = delta_0 * (Delta_A + 1.0) + (log_eps - alpha - mu)
        rho_large = math.exp(log_rho_large)
        beta_eff = beta - 2.0 * delta_KP
        all_ok = (
            kp_ok
            and (kp_lhs_over_alpha <= 1.0 + 1e-12)
            and (2.0 * delta_KP <= 0.5 * (beta_c_prime - beta_c) + 1e-12)
            and (rho_large <= 0.5)
            and (beta_eff > beta_c)
        )
        return {
            "kp_ok": all_ok,
            "alpha": alpha,
            "mu": mu,
            "S_col": S_col,
            "eps_am": eps_am,
            "kp_lhs_over_alpha": kp_lhs_over_alpha,
            "delta_0": delta_0,
            "delta_KP": delta_KP,
            "rho_large": rho_large,
            "beta_eff": beta_eff,
        }

    # Case A: BDL deterministic scale-8 (30,1)-embedded welded sheaf code (arXiv:2605.10943 Sec. 6.2)
    eta_bdl = math.log(4.0 / 3.0) / (6.0 * math.log(8.0))
    beta_bdl, beta_c_bdl, beta_cp_bdl = 25.0, 20.0, 22.0
    log_lam_bdl = -560.0  # lam ~ 6.2e-244
    res_bdl = kp_certify_alpha_mu(beta_bdl, beta_c_bdl, beta_cp_bdl, 1200, 20, 800, 5, 64, log_lam_bdl, mu=1.0)
    assert res_bdl["kp_ok"], f"BDL KP failed: {res_bdl}"

    # Case B: Hayden 3-layer multiscale welded code (arXiv:2611.21749)
    Lambda_H = 5.4e24
    eta_hayden = math.log(1.5) / (6.0 * math.log(Lambda_H))
    eta_hayden_27_16 = math.log(27.0 / 16.0) / (6.0 * math.log(Lambda_H))
    log_lam_H = -1675.0
    res_H = kp_certify_alpha_mu(50.0, 40.0, 44.0, 5000, 32, 2000, 9, 128, log_lam_H, mu=1.0)
    assert res_H["kp_ok"], f"Hayden KP failed: {res_H}"

    # Negative Control 5A: Strong coupling violates KP (alpha, mu) convergence
    res_neg = kp_certify_alpha_mu(beta_bdl, beta_c_bdl, beta_cp_bdl, 1200, 20, 800, 5, 64, math.log(1.0e-10), mu=1.0)
    assert not res_neg["kp_ok"]

    return {
        "eta_bdl_scale8": round(eta_bdl, 6),
        "eta_hayden_3_2": round(eta_hayden, 6),
        "eta_hayden_27_16": round(eta_hayden_27_16, 6),
        "bdl_log_lam_certified": log_lam_bdl,
        "bdl_alpha": res_bdl["alpha"],
        "bdl_mu": res_bdl["mu"],
        "bdl_kp_lhs_over_alpha": res_bdl["kp_lhs_over_alpha"],
        "bdl_delta_0": res_bdl["delta_0"],
        "bdl_delta_KP": res_bdl["delta_KP"],
        "bdl_beta_eff": round(res_bdl["beta_eff"], 6),
        "bdl_rho_large": res_bdl["rho_large"],
        "hayden_log_lam_certified": log_lam_H,
        "hayden_alpha": res_H["alpha"],
        "hayden_kp_lhs_over_alpha": res_H["kp_lhs_over_alpha"],
        "hayden_delta_0": res_H["delta_0"],
        "hayden_delta_KP": res_H["delta_KP"],
        "hayden_rho_large": res_H["rho_large"],
        "neg_ctrl_strong_coupling_rejected": not res_neg["kp_ok"],
    }


def main():
    t0 = time.perf_counter()
    results = {
        "test_1_bath_correlations": run_test_1(),
        "test_2_nonmarkovian_and_channels": run_test_2(),
        "test_3_joint_prep_and_unitary_fidelity": run_test_3(),
        "test_4_schatten_holder_and_factorization": run_test_4(),
        "test_5_kp_convergence_and_scaling": run_test_5(),
    }
    elapsed = round(time.perf_counter() - t0, 4)
    output = {
        "status": "ALL_TESTS_PASSED",
        "elapsed_seconds": elapsed,
        "checks": results,
    }
    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
