#!/usr/bin/env python3
"""
Independent self-contained numerical verifier for PC-4505 (Revision 2):
Passive self-correction of 3D multiscale welded quantum memories under
bounded-bond non-Markovian thermal spin-1/2 reservoir Bath A.

Runs with pure Python 3 standard library only:
    python3 -u -B -I -W error verify.py
"""

import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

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
    n = len(H)
    A = [[complex(H[i][j]) for j in range(n)] for i in range(n)]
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
                phase = apq / r
                app = A[p][p].real
                aqq = A[q][q].real
                tau = (aqq - app) / (2.0 * r)
                t = (1.0 / (tau + math.sqrt(1.0 + tau * tau))) if tau >= 0.0 else (-1.0 / (-tau + math.sqrt(1.0 + tau * tau)))
                c = 1.0 / math.sqrt(1.0 + t * t)
                s = t * c
                sp = s * phase
                spc = s * phase.conjugate()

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
    Ud = [[U[i][k] * fvals[k] for k in range(n)] for i in range(n)]
    return mat_mul(Ud, mat_dag(U))


def op_norm_hermitian(H):
    evals, _ = hermitian_eigh(H)
    return max(abs(e) for e in evals)


def trace_norm_hermitian(H):
    evals, _ = hermitian_eigh(H)
    return sum(abs(e) for e in evals)


def partial_trace_second(M, d1, d2):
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


def gibbs_matrix(H, beta):
    ev, U = hermitian_eigh(H)
    emin = min(ev)
    Z = sum(math.exp(-beta * (e - emin)) for e in ev)
    return func_of_hermitian(ev, U, lambda e: math.exp(-beta * (e - emin)) / Z)


# ============================================================================
# Exact Bounded-Bond Bath A Spectral Density and Correlator Helpers
# ============================================================================

def mu_density_bath_A(w, Omega_B, gamma_0):
    if abs(w) >= Omega_B:
        return 0.0
    s = math.sqrt(1.0 - (w / Omega_B) ** 2)
    den = (w * (1.0 - gamma_0 / Omega_B)) ** 2 + (gamma_0 * s) ** 2
    return (1.0 / math.pi) * (gamma_0 * s) / den


def S_B_bath_A(w, beta, Omega_B, gamma_0):
    if abs(w) >= Omega_B:
        return 0.0
    bw = beta * w
    if bw > 50.0:
        fermi = 1.0
    elif bw < -50.0:
        fermi = math.exp(bw)
    else:
        fermi = 1.0 / (1.0 + math.exp(-bw))
    return 4.0 * math.pi * mu_density_bath_A(w, Omega_B, gamma_0) * fermi


def C_B_bath_A_inf(t, beta, Omega_B, gamma_0, n_quad=3000):
    """Exact M -> infinity Bath A correlator C_B^(0)(t) via midpoint quadrature on [-Omega_B, Omega_B]."""
    dw = 2.0 * Omega_B / n_quad
    acc = 0.0j
    for k in range(n_quad):
        w = -Omega_B + (k + 0.5) * dw
        acc += (S_B_bath_A(w, beta, Omega_B, gamma_0) / (2.0 * math.pi)) * cmath.exp(-1j * w * t) * dw
    return acc


def C_B_bath_A_finite_M(t, beta, Omega_B, t0, M):
    """Exact finite-M single-particle tight-binding correlator of bounded-bond 1D XX chain."""
    H1 = zeros(M)
    H1[0][1] = complex(t0, 0.0)
    H1[1][0] = complex(t0, 0.0)
    t_bulk = 0.5 * Omega_B
    for n in range(1, M - 1):
        H1[n][n + 1] = complex(t_bulk, 0.0)
        H1[n + 1][n] = complex(t_bulk, 0.0)
    evals, U = hermitian_eigh(H1)
    acc = 0.0j
    for p in range(M):
        w = evals[p]
        weight = abs(U[0][p]) ** 2
        bw = beta * w
        if bw > 50.0:
            fermi_p = 1.0
            fermi_m = math.exp(-bw)
        elif bw < -50.0:
            fermi_p = math.exp(bw)
            fermi_m = 1.0
        else:
            fermi_p = 1.0 / (1.0 + math.exp(-bw))
            fermi_m = 1.0 / (1.0 + math.exp(bw))
        acc += weight * (cmath.exp(-1j * w * t) * fermi_p + cmath.exp(1j * w * t) * fermi_m)
    return acc


# ============================================================================
# TEST 1: Referee Counterexample (Old Bath A Bond Divergence) + New Bounded-Bond
#         Bath A (Exact Spin-1/2 XX Chain, KMS Spectrum, M->inf Convergence,
#         O(|t|^{-3/2}) Decay) + Unconstrained 3D Spin-1/2 Bath B (No Aux Sector)
# ============================================================================

def run_test_1():
    # 1A. Reproduce Referee Point 2 counterexample: old quantile-Lorentzian XX chain has
    #     first Lanczos bond t0(M) = gamma * sqrt(M - 1) -> infinity!
    gamma_old = 0.1
    old_bond_max_diff = 0.0
    old_t0_M1000 = 0.0
    for M in (4, 16, 100, 1000):
        om = [gamma_old * math.tan(math.pi * (-0.5 + (j + 0.5) / M)) for j in range(M)]
        t0_val = math.sqrt(sum(w * w for w in om) / M)
        exact_div = gamma_old * math.sqrt(M - 1)
        old_bond_max_diff = max(old_bond_max_diff, abs(t0_val - exact_div))
        if M == 1000:
            old_t0_M1000 = t0_val
    assert old_bond_max_diff < 1e-12
    assert old_t0_M1000 > 3.1  # Diverging!

    # 1B. New Bounded-Bond Bath A: t0 = 0.5, Omega_B = 5.0 (bulk bond = 2.5 constant), gamma_0 = 0.1
    beta = 10.0
    Omega_B = 5.0
    t0_b = 0.5
    gamma_0 = 2.0 * (t0_b ** 2) / Omega_B  # 0.1 < Omega_B / 4

    # Verify exact normalization \int_{-Omega_B}^{Omega_B} d mu(w) = 1
    n_q = 4000
    dw = 2.0 * Omega_B / n_q
    norm_mu = sum(mu_density_bath_A(-Omega_B + (k + 0.5) * dw, Omega_B, gamma_0) * dw for k in range(n_q))
    assert abs(norm_mu - 1.0) < 1e-6

    # Verify strictly positive KMS spectral density at all Bohr jumps w in {-4..4} & exact detailed balance
    max_kms_err = 0.0
    min_S_bohr = 1e9
    for w in range(-4, 5):
        Sw = S_B_bath_A(float(w), beta, Omega_B, gamma_0)
        Smw = S_B_bath_A(float(-w), beta, Omega_B, gamma_0)
        assert Sw > 0.0
        min_S_bohr = min(min_S_bohr, Sw)
        if w > 0:
            rel_err = abs(Smw / Sw - math.exp(-beta * w)) / math.exp(-beta * w)
            max_kms_err = max(max_kms_err, rel_err)
    assert max_kms_err < 1e-14

    # 1C. Exact 16x16 many-body spin-1/2 XX chain (M = 4) vs single-particle exact correlator
    M_chain = 4
    dB = 2 ** M_chain
    H_XX = zeros(dB)
    hops = [t0_b] + [0.5 * Omega_B] * (M_chain - 2)
    for n in range(M_chain - 1):
        ox = [PAULI_I] * M_chain
        oy = [PAULI_I] * M_chain
        ox[n], ox[n + 1] = PAULI_X, PAULI_X
        oy[n], oy[n + 1] = PAULI_Y, PAULI_Y
        H_XX = mat_add(H_XX, kron_list(ox), 0.5 * hops[n])
        H_XX = mat_add(H_XX, kron_list(oy), 0.5 * hops[n])
    B_chain = kron_list([PAULI_X] + [PAULI_I] * (M_chain - 1))
    rho_B4 = gibbs_matrix(H_XX, beta)
    mean_B4 = abs(mat_trace(mat_mul(rho_B4, B_chain)))
    assert mean_B4 < 1e-14

    ev4, U4 = hermitian_eigh(H_XX)
    max_mb_vs_sp_err = 0.0
    for t in (0.0, 0.5, 1.5, 3.0):
        Ut = func_of_hermitian(ev4, U4, lambda e: cmath.exp(-1j * e * t))
        Bt = mat_mul(mat_dag(Ut), mat_mul(B_chain, Ut))
        c_mb = mat_trace(mat_mul(rho_B4, mat_mul(Bt, B_chain)))
        c_sp = C_B_bath_A_finite_M(t, beta, Omega_B, t0_b, M_chain)
        max_mb_vs_sp_err = max(max_mb_vs_sp_err, abs(c_mb - c_sp))
    assert max_mb_vs_sp_err < 1e-12

    # 1D. Fast exponential-in-M convergence of finite-M correlator to M -> infinity limit at t = 1.57
    #     (Real part converges via pure Lieb-Robinson by M = 16; imaginary part at thermal scale beta*Omega_B/(2*pi))
    t_lr = 1.57
    c_inf_ref = C_B_bath_A_inf(t_lr, beta, Omega_B, gamma_0, n_quad=4000)
    lr_errs = {}
    lr_re_errs = {}
    for M_test in (6, 10, 16, 24, 48):
        c_m = C_B_bath_A_finite_M(t_lr, beta, Omega_B, t0_b, M_test)
        lr_errs[str(M_test)] = abs(c_m - c_inf_ref)
        lr_re_errs[str(M_test)] = abs(c_m.real - c_inf_ref.real)
    assert lr_re_errs["16"] < 1e-8
    assert lr_errs["48"] < 1e-3 and lr_errs["48"] < lr_errs["24"] < lr_errs["16"] < lr_errs["10"] < lr_errs["6"]

    # 1E. Integrable O((1 + Omega_B * |t|)^{-3/2}) temporal decay of Bath A
    scaled_tail_vals = []
    for t_val in (2.0, 10.0, 20.0, 40.0, 80.0):
        c_t = C_B_bath_A_inf(t_val, beta, Omega_B, gamma_0, n_quad=8000)
        scaled_tail_vals.append(abs(c_t) * ((1.0 + Omega_B * t_val) ** 1.5))
    c_t80 = abs(C_B_bath_A_inf(80.0, beta, Omega_B, gamma_0, n_quad=8000))
    assert c_t80 < 1e-3
    assert max(scaled_tail_vals) < 200.0

    # 1F. Unconstrained 3D/1D spin-1/2 Bath B (ZERO auxiliary qubits, ZERO gauge sector!):
    #     3 sites (each a 2-spin bounded-bond XX chain, total 6 spins -> dim = 64)
    #     coupled directly by J_B * (X_{0,0} X_{1,0} + X_{1,0} X_{2,0}).
    J_B = 0.02
    beta_B = 2.0
    # 6-spin system: site u in {0, 1, 2} owns spins (2u, 2u+1)
    H_B_un = zeros(64)
    for u in range(3):
        ox = [PAULI_I] * 6
        oy = [PAULI_I] * 6
        ox[2 * u], ox[2 * u + 1] = PAULI_X, PAULI_X
        oy[2 * u], oy[2 * u + 1] = PAULI_Y, PAULI_Y
        H_B_un = mat_add(H_B_un, kron_list(ox), 0.5 * t0_b)
        H_B_un = mat_add(H_B_un, kron_list(oy), 0.5 * t0_b)
    B_ops = [kron_list([PAULI_X if idx == 2 * u else PAULI_I for idx in range(6)]) for u in range(3)]
    H_BB = mat_add(mat_mul(B_ops[0], B_ops[1]), mat_mul(B_ops[1], B_ops[2]))
    H_B_coup = mat_add(H_B_un, H_BB, J_B)
    rho_B_coup = gibbs_matrix(H_B_coup, beta_B)

    # Exact zero mean by global spin-parity U_Z = Z^{\otimes 6}
    max_mean_B_coup = max(abs(mat_trace(mat_mul(rho_B_coup, Bu))) for Bu in B_ops)
    assert max_mean_B_coup < 1e-13

    # Exact nearest-neighbor & next-nearest-neighbor connected correlations
    corr_d1 = mat_trace(mat_mul(rho_B_coup, mat_mul(B_ops[0], B_ops[1]))).real
    corr_d2 = mat_trace(mat_mul(rho_B_coup, mat_mul(B_ops[0], B_ops[2]))).real
    # First-order analytical formula: -J_B * \int_0^beta (C_B^(0)(-i tau))^2 d tau
    # For a single 2-spin XX chain H = t0/2 (XX + YY), eigenvalues of single-particle are +t0, -t0
    n_tau = 400
    dtau = beta_B / n_tau
    int_sq = 0.0
    for k in range(n_tau):
        tau = (k + 0.5) * dtau
        c_imag = (math.exp(-tau * t0_b) / (1.0 + math.exp(-beta_B * t0_b))
                  + math.exp(+tau * t0_b) / (1.0 + math.exp(+beta_B * t0_b)))
        int_sq += (c_imag ** 2) * dtau
    first_order_pred = -J_B * int_sq
    assert abs(corr_d1 - first_order_pred) / abs(first_order_pred) < 1e-2
    assert abs(corr_d1) > 1e-2  # Strictly nonzero!
    assert abs(corr_d2) < 0.05 * abs(corr_d1)  # Exponential spatial decay!

    return {
        "referee_old_bath_A_t0_M1000": round(old_t0_M1000, 6),
        "referee_old_bath_A_sqrt_M_minus_1_err": old_bond_max_diff,
        "new_bath_A_Omega_B": Omega_B,
        "new_bath_A_t0": t0_b,
        "new_bath_A_gamma0": gamma_0,
        "new_bath_A_norm_mu": round(norm_mu, 8),
        "new_bath_A_max_KMS_rel_err": max_kms_err,
        "new_bath_A_min_S_B_bohr": min_S_bohr,
        "new_bath_A_M4_mean": mean_B4,
        "new_bath_A_M4_manybody_vs_sp_err": max_mb_vs_sp_err,
        "new_bath_A_LR_re_err_M16": float(f"{lr_re_errs['16']:.3e}"),
        "new_bath_A_LR_convergence_errs": {k: float(f"{v:.3e}") for k, v in lr_errs.items()},
        "new_bath_A_C_t80_abs": float(f"{c_t80:.3e}"),
        "new_bath_B_spin_mean": max_mean_B_coup,
        "new_bath_B_nn_corr_d1": round(corr_d1, 6),
        "new_bath_B_first_order_pred": round(first_order_pred, 6),
        "new_bath_B_nnn_corr_d2": round(corr_d2, 6),
    }


# ============================================================================
# TEST 2: Referee Counterexample (Negative Bracket at Old Pair), Valid Pair
#         (pi/Delta, 2pi/Delta) Analytical & Exact BLP Backflow, Uniform
#         Remainder, Exact 32x32 Unitary Non-Markovianity, A_maj Neighbor
#         Immunity, Coupled-JB Purification Bound, & Markovian Negative Control
# ============================================================================

def C_B_old_lorentzian(t, beta, gamma, M_mat=250):
    if t == 0.0:
        return 1.0 + 0.0j
    re = math.exp(-gamma * t)
    im = -math.tan(beta * gamma / 2.0) * math.exp(-gamma * t)
    for m in range(M_mat):
        nu = (2 * m + 1) * math.pi / beta
        im -= (4.0 * gamma / beta) * math.exp(-nu * t) / (gamma * gamma - nu * nu)
    return complex(re, im)


def run_test_2():
    # 2A. Reproduce Referee Point 3 counterexample: old Bath A bracket at (pi/(2*Delta), pi/Delta)
    #     is STRICTLY NEGATIVE, while at (pi/Delta, 2*pi/Delta) it is strictly positive.
    def p_time_int(C_fn, t, D_val, n_pts=160):
        du = t / n_pts
        acc = 0.0
        for k in range(n_pts):
            u = (k + 0.5) * du
            acc += (t - u) * (cmath.exp(-1j * D_val * u) * C_fn(u)).real
        return 2.0 * acc * du

    C_old = lambda u: C_B_old_lorentzian(u, 10.0, 0.1)
    old_bad_brackets = {}
    old_good_brackets = {}
    for D_val in (2.0, 4.0):
        t1_b, t2_b = math.pi / (2.0 * D_val), math.pi / D_val
        p01, p11 = p_time_int(C_old, t1_b, D_val), p_time_int(C_old, t1_b, -D_val)
        p02, p12 = p_time_int(C_old, t2_b, D_val), p_time_int(C_old, t2_b, -D_val)
        br_b = 0.5 * (math.sqrt(max(0.0, p01)) + math.sqrt(max(0.0, p11))) ** 2 - (p02 + p12)
        assert br_b < -0.2  # Strictly negative!
        old_bad_brackets[f"Delta_{int(D_val)}"] = round(br_b, 6)

        t1_g, t2_g = math.pi / D_val, 2.0 * math.pi / D_val
        q01, q11 = p_time_int(C_old, t1_g, D_val), p_time_int(C_old, t1_g, -D_val)
        q02, q12 = p_time_int(C_old, t2_g, D_val), p_time_int(C_old, t2_g, -D_val)
        br_g = 0.5 * (math.sqrt(max(0.0, q01)) + math.sqrt(max(0.0, q11))) ** 2 - (q02 + q12)
        assert br_g > 0.4
        old_good_brackets[f"Delta_{int(D_val)}"] = round(br_g, 6)

    # 2B. Theorem 4.2 Step 3 for NEW Bounded-Bond Bath A at valid pair (t1=pi/Delta, t2=2*pi/Delta):
    #     Verify BOTH (i) exact frequency-domain integrals for Omega_B=5.0, gamma_0=0.1, Delta=4
    #     across beta in {2, 10, 50, 200}, AND (ii) exact closed-form analytical lower bound
    #     (2.18/Delta^2 - 917*gamma_0/Delta^3) for gamma_0 = Delta/1000 = 0.004!
    Omega_B = 5.0
    Delta_code = 4.0
    t1_c, t2_c = math.pi / Delta_code, 2.0 * math.pi / Delta_code

    def p_freq_bath_A(t, D_val, beta_val, g0_val, N_q=3000):
        dw = 2.0 * Omega_B / N_q
        acc = 0.0
        for k in range(N_q):
            w = -Omega_B + (k + 0.5) * dw
            x = 0.5 * (w + D_val) * t
            ker = (t * t) if abs(x) < 1e-10 else (4.0 * (math.sin(x) ** 2) / ((w + D_val) ** 2))
            acc += (S_B_bath_A(w, beta_val, Omega_B, g0_val) / (2.0 * math.pi)) * ker * dw
        return acc

    new_blp_brackets_g01 = {}
    new_blp_brackets_small_g0 = {}
    ana_lb_small_g0 = 2.18 / (Delta_code ** 2) - 917.0 * (Delta_code / 1000.0) / (Delta_code ** 3)
    assert ana_lb_small_g0 > 1.26 / (Delta_code ** 2)
    for b_test in (2.0, 10.0, 50.0, 200.0):
        p01 = p_freq_bath_A(t1_c, +Delta_code, b_test, 0.1)
        p11 = p_freq_bath_A(t1_c, -Delta_code, b_test, 0.1)
        p02 = p_freq_bath_A(t2_c, +Delta_code, b_test, 0.1)
        p12 = p_freq_bath_A(t2_c, -Delta_code, b_test, 0.1)
        br = 0.5 * (math.sqrt(p01) + math.sqrt(p11)) ** 2 - (p02 + p12)
        assert br > 0.43
        new_blp_brackets_g01[str(int(b_test))] = round(br, 6)

        g0_sm = Delta_code / 1000.0
        s01 = p_freq_bath_A(t1_c, +Delta_code, b_test, g0_sm)
        s11 = p_freq_bath_A(t1_c, -Delta_code, b_test, g0_sm)
        s02 = p_freq_bath_A(t2_c, +Delta_code, b_test, g0_sm)
        s12 = p_freq_bath_A(t2_c, -Delta_code, b_test, g0_sm)
        br_sm = 0.5 * (math.sqrt(s01) + math.sqrt(s11)) ** 2 - (s02 + s12)
        assert br_sm >= ana_lb_small_g0
        new_blp_brackets_small_g0[str(int(b_test))] = round(br_sm, 6)

    # 2C. Exact 32x32 matrix evolution with bounded-bond 2-spin XX chains on BOTH X and Z channels
    beta = 2.0
    Delta = 2.0
    g = 0.08
    t0_sim = 0.5

    def make_bounded_xx_2spin(t_hop, shift=0.0):
        H = mat_add(kron(PAULI_X, PAULI_X), kron(PAULI_Y, PAULI_Y))
        H = mat_scale(H, 0.5 * t_hop)
        if shift != 0.0:
            H = mat_add(H, kron(PAULI_Z, PAULI_Z), shift)
        return H

    HB_X = make_bounded_xx_2spin(t0_sim, shift=0.15)
    HB_Z = make_bounded_xx_2spin(t0_sim, shift=-0.10)
    B_X = kron(PAULI_X, PAULI_I)
    B_Z = kron(PAULI_X, PAULI_I)

    I2, I4 = eye(2), eye(4)
    HS_only = mat_scale([[0.0j, 0.0j], [0.0j, 1.0 + 0j]], Delta)
    HS = kron_list([HS_only, I4, I4])
    HB = mat_add(kron_list([I2, HB_X, I4]), kron_list([I2, I4, HB_Z]))
    HSB = mat_add(kron_list([PAULI_X, B_X, I4]), kron_list([PAULI_Z, I4, B_Z]))
    H_tot = mat_add(mat_add(HS, HB), HSB, g)

    comm_HSB_free = frob_norm(mat_comm(mat_add(HS, HB), HSB))
    assert comm_HSB_free > 1.0

    rho_B = kron(gibbs_matrix(HB_X, beta), gibbs_matrix(HB_Z, beta))
    evals_tot, U_tot = hermitian_eigh(H_tot)
    rho_0 = [[1.0 + 0j, 0.0j], [0.0j, 0.0j]]
    rho_1 = [[0.0j, 0.0j], [0.0j, 1.0 + 0j]]
    rho_p = [[0.5 + 0j, 0.5 + 0j], [0.5 + 0j, 0.5 + 0j]]

    def evolve_reduced(rho_S, t):
        U_t = func_of_hermitian(evals_tot, U_tot, lambda e: cmath.exp(-1j * e * t))
        rho_out = mat_mul(U_t, mat_mul(kron(rho_S, rho_B), mat_dag(U_t)))
        return partial_trace_second(rho_out, 2, 16)

    ts = [0.2 * k for k in range(19)]
    D_vals = []
    max_x_err = 0.0
    max_z_deph = 0.0
    for t in ts:
        r0_t = evolve_reduced(rho_0, t)
        r1_t = evolve_reduced(rho_1, t)
        rp_t = evolve_reduced(rho_p, t)
        max_x_err = max(max_x_err, r0_t[1][1].real)
        coh_rot = (cmath.exp(-1j * Delta * t) * rp_t[0][1]).real
        max_z_deph = max(max_z_deph, 0.5 * (1.0 - 2.0 * coh_rot))
        D_vals.append(0.5 * trace_norm_hermitian(mat_add(r0_t, r1_t, -1.0)))

    blp_backflow = max(D_vals[k + 1] - D_vals[k] for k in range(len(D_vals) - 1))
    assert max_x_err > 1e-4 and max_z_deph > 1e-4 and blp_backflow > 1e-4

    # Negative control: Markovian Davies Lindblad semigroup at exact Bath A FGR rates
    gamma_exc = g * g * S_B_bath_A(-Delta, beta, Omega_B, 0.1)
    gamma_rel = g * g * S_B_bath_A(+Delta, beta, Omega_B, 0.1)
    D_markov = [math.exp(-(gamma_exc + gamma_rel) * t) for t in ts]
    markov_max_increase = max(D_markov[k + 1] - D_markov[k] for k in range(len(D_markov) - 1))
    assert markov_max_increase < 0.0

    # 2D. Multi-qubit CSS code A_maj neighbor immunity (w_Z(q0) = 3 > 2*1) vs naive O(g^2) leak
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
    ev_hs4, U_hs4 = hermitian_eigh(HS4)
    U_s_07 = func_of_hermitian(ev_hs4, U_hs4, lambda e: cmath.exp(1j * e * 0.7))
    U_s_07_d = mat_dag(U_s_07)
    max_maj_comm_leak = 0.0
    min_naive_comm_leak = 1e9
    for q_nb in (1, 2, 3):
        Xq_s = mat_mul(U_s_07, mat_mul(X4[q_nb], U_s_07_d))
        C_maj = mat_comm(Xq_s, A_maj_4)
        C_nai = mat_comm(Xq_s, A_naive_4)
        for col_idx in (0, 8):
            max_maj_comm_leak = max(max_maj_comm_leak, math.sqrt(sum(abs(C_maj[r][col_idx]) ** 2 for r in range(16))))
            min_naive_comm_leak = min(min_naive_comm_leak, math.sqrt(sum(abs(C_nai[r][col_idx]) ** 2 for r in range(16))))
    assert max_maj_comm_leak < 1e-14 and min_naive_comm_leak > 0.99

    # 2-qubit exact 32x32 evolution with active neighbor X1 bath turned ON
    Z0_2, Z1_2 = kron(PAULI_Z, PAULI_I), kron(PAULI_I, PAULI_Z)
    X0_2, X1_2 = kron(PAULI_X, PAULI_I), kron(PAULI_I, PAULI_X)
    Q01 = mat_scale(mat_add(I4, mat_mul(Z0_2, Z1_2), -1.0), 0.5)
    Q0a = mat_scale(mat_add(I4, Z0_2, -1.0), 0.5)
    HS_2q = mat_add(Q01, Q0a, 2.0)
    A_maj_2q, A_nai_2q = zeros(4), zeros(4)
    for bits in range(4):
        b0, b1 = (bits >> 1) & 1, bits & 1
        exc = (b0 ^ b1) + 2 * b0
        A_maj_2q[bits][bits] = complex(1.0 if exc < 1.5 else -1.0, 0.0)
        if exc == 0:
            A_nai_2q[bits][bits] = 1.0 + 0.0j
        elif exc == 3:
            A_nai_2q[bits][bits] = -1.0 + 0.0j
    HB_nb = mat_scale(PAULI_Z, 0.5)
    rho_B_2q = kron(gibbs_matrix(HB_X, beta), gibbs_matrix(HB_nb, beta))
    g_nb = 0.05

    def eval_2q_obs(g_val, g1_val, t_list):
        H_tot_2q = mat_add(
            mat_add(kron_list([HS_2q, I4, I2]), mat_add(kron_list([I4, HB_X, I2]), kron_list([I4, I4, HB_nb]))),
            mat_add(kron_list([X0_2, B_X, I2]), kron_list([X1_2, I4, PAULI_X]), g1_val / g_val),
            g_val,
        )
        ev_2, U_2 = hermitian_eigh(H_tot_2q)
        r0_in, r1_in = zeros(4), zeros(4)
        r0_in[0][0] = 1.0 + 0j
        r1_in[2][2] = 1.0 + 0j
        maj_vals, nai_vals = [], []
        for t in t_list:
            Ut = func_of_hermitian(ev_2, U_2, lambda e: cmath.exp(-1j * e * t))
            d_in = kron(mat_add(r0_in, r1_in, -1.0), rho_B_2q)
            d_out = partial_trace_second(mat_mul(Ut, mat_mul(d_in, mat_dag(Ut))), 4, 8)
            maj_vals.append(0.5 * mat_trace(mat_mul(A_maj_2q, d_out)).real)
            nai_vals.append(0.5 * mat_trace(mat_mul(A_nai_2q, d_out)).real)
        return maj_vals, nai_vals

    ts_2q = [0.5, 1.05, 2.09]
    maj_off, nai_off = eval_2q_obs(g_nb, 0.0, ts_2q)
    maj_on, nai_on = eval_2q_obs(g_nb, g_nb, ts_2q)
    maj_off_h, nai_off_h = eval_2q_obs(0.5 * g_nb, 0.0, ts_2q)
    maj_on_h, nai_on_h = eval_2q_obs(0.5 * g_nb, 0.5 * g_nb, ts_2q)
    maj_nb_shift = max(abs(a - b) for a, b in zip(maj_on, maj_off))
    nai_nb_shift = max(abs(a - b) for a, b in zip(nai_on, nai_off))
    maj_scaling_ratio = maj_nb_shift / max(abs(a - b) for a, b in zip(maj_on_h, maj_off_h))
    nai_scaling_ratio = nai_nb_shift / max(abs(a - b) for a, b in zip(nai_on_h, nai_off_h))
    maj_blp_revival = maj_on[2] - maj_on[1]
    assert 15.0 < maj_scaling_ratio < 17.0
    assert 3.8 < nai_scaling_ratio < 4.2
    assert maj_blp_revival > 1e-3

    # 2E. Coupled Bath B (J_B != 0) Araki-Duhamel single-chain purification bound
    JB_test = 0.005
    beta_c = 2.0
    H_B0 = mat_scale(PAULI_Z, 0.4)
    H_B1 = mat_scale(PAULI_Z, 0.7)
    h_01 = kron(PAULI_X, PAULI_X)  # Exact Bath B coupling sigma_{u,0}^X sigma_{v,0}^X, ||h_01|| = 1
    H_B_coup = mat_add(mat_add(kron(H_B0, I2), kron(I2, H_B1)), h_01, JB_test)

    def canonical_purification_vec(H_mat, b_val):
        ev_c, U_c = hermitian_eigh(H_mat)
        em_c = min(ev_c)
        Z_c = sum(math.exp(-b_val * (e - em_c)) for e in ev_c)
        rh = func_of_hermitian(ev_c, U_c, lambda e: math.exp(-0.5 * b_val * (e - em_c)) / math.sqrt(Z_c))
        d_c = len(H_mat)
        return [rh[i][j] for i in range(d_c) for j in range(d_c)]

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
                            s += psi_coup[4 * (2 * b0 + b1) + (2 * bp0 + bp1)] * psi_coup[4 * (2 * c0 + b1) + (2 * cp0 + bp1)].conjugate()
                    sigma_0[row_idx][col_idx] = s
    om0 = canonical_purification_vec(H_B0, beta_c)
    rho_om0 = [[om0[r] * om0[c].conjugate() for c in range(4)] for r in range(4)]
    araki_tr_dist = trace_norm_hermitian(mat_add(sigma_0, rho_om0, -1.0))
    araki_bound = 2.0 * beta_c * abs(JB_test)
    assert araki_tr_dist <= araki_bound + 1e-12

    return {
        "referee_old_bad_pair_brackets": old_bad_brackets,
        "referee_old_good_pair_brackets": old_good_brackets,
        "new_bath_A_Delta4_g01_brackets": new_blp_brackets_g01,
        "new_bath_A_Delta4_small_g0_brackets": new_blp_brackets_small_g0,
        "new_bath_A_analytical_lb_small_g0": round(ana_lb_small_g0, 6),
        "comm_HS_HB_with_HSB_frob": round(comm_HSB_free, 6),
        "max_local_X_error": round(max_x_err, 6),
        "max_local_Z_phase_error": round(max_z_deph, 6),
        "exact_matrix_BLP_backflow": round(blp_backflow, 6),
        "neg_ctrl_markov_max_dD": round(markov_max_increase, 8),
        "maj_4q_max_neighbor_comm_leak": max_maj_comm_leak,
        "naive_4q_min_neighbor_comm_leak": round(min_naive_comm_leak, 6),
        "maj_2q_scaling_ratio_O_g4": round(maj_scaling_ratio, 3),
        "naive_2q_scaling_ratio_O_g2": round(nai_scaling_ratio, 3),
        "maj_2q_blp_revival_neighbor_on": round(maj_blp_revival, 6),
        "coupled_JB_araki_tr_dist": round(araki_tr_dist, 6),
        "coupled_JB_araki_bound": round(araki_bound, 6),
    }


# ============================================================================
# TEST 3: Proposition 2.1 Componentwise Cleaning, Parity-Projection, and
#         Exact Realizability Lift Verification on Explicit 3-Layer Complexes
# ============================================================================

def gf2_in_image(mat_cols, target):
    """Return True iff target (int bitmask) lies in GF(2) column span of mat_cols (list of int bitmasks)."""
    basis = []
    for col in mat_cols:
        v = col
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
            basis.sort(reverse=True)
    rem = target
    for b in basis:
        rem = min(rem, rem ^ b)
    return rem == 0


def run_test_3():
    # Build an explicit 2-scale miniature model of BOTH steps of Proposition 2.1:
    # Coarse complex C_coarse: 2 disjoint 4-cycles (each a mini planar patch with 4 qubits,
    # 4 Z-checks in a 4-cycle ring, so im(delta_coarse^1) = even-weight patterns on each ring,
    # total 8 coarse qubits and 8 coarse Z-checks).
    #
    # Part 3A (Even dual step R_Z^(3)):
    #   Each coarse Z-check z' in {0..7} is replaced by a dual cylinder block Y_{z'}^{(3),vee}
    #   containing 6 fine Z-checks (3 layers x 2 rim checks) linked by internal dual-cylinder
    #   qubits forming a connected spanning graph on those 6 fine Z-checks (so ker(d_{z'}^0) = {0, 1^6},
    #   and im(d_{z'}^{vee,1}) = ALL even-weight vectors in GF(2)^6 with zero leakage outside Y_{z'}).
    #   Coarse qubit q in {0..7} lifts to a fine star qubit touching 1 rim check in each of its
    #   2 incident dual cylinders (so R_Z^syn(delta_even^1(q_lift)) = delta_coarse^1(q)).
    n_coarse_z = 8
    block_sz = 6
    n_fine_z = n_coarse_z * block_sz  # 48 fine Z-checks

    # Coarse incidence: ring 0 = Z-checks {0,1,2,3}, ring 1 = Z-checks {4,5,6,7}
    coarse_q_cols = [
        (1 << 0) | (1 << 1), (1 << 1) | (1 << 2), (1 << 2) | (1 << 3), (1 << 3) | (1 << 0),
        (1 << 4) | (1 << 5), (1 << 5) | (1 << 6), (1 << 6) | (1 << 7), (1 << 7) | (1 << 4),
    ]
    # Fine delta_even^1 columns:
    #  - 8 lifted star qubits (each flips bit 0 of its two incident dual cylinders)
    #  - 8 * 5 = 40 internal dual-cylinder qubits (path edges (j, j+1) inside each 6-check cylinder)
    fine_even_cols = []
    for q_mask in coarse_q_cols:
        col = 0
        for z in range(n_coarse_z):
            if (q_mask >> z) & 1:
                col |= (1 << (z * block_sz))
        fine_even_cols.append(col)
    for z in range(n_coarse_z):
        base = z * block_sz
        for j in range(block_sz - 1):
            fine_even_cols.append((1 << (base + j)) | (1 << (base + j + 1)))

    def R_Z_syn(fine_mask):
        coarse_mask = 0
        for z in range(n_coarse_z):
            sub = (fine_mask >> (z * block_sz)) & ((1 << block_sz) - 1)
            if bin(sub).count("1") % 2 == 1:
                coarse_mask |= (1 << z)
        return coarse_mask

    # Verify im(d_{z'}^{vee,1}) = (ker d_{z'}^0)^perp (all 32 even-weight patterns on block 0)
    blk0_cols = [(1 << j) | (1 << (j + 1)) for j in range(block_sz - 1)]
    even_ok = 0
    odd_rej = 0
    for pat in range(1 << block_sz):
        in_im = gf2_in_image(blk0_cols, pat)
        if bin(pat).count("1") % 2 == 0:
            assert in_im
            even_ok += 1
        else:
            assert not in_im
            odd_rej += 1
    assert even_ok == 32 and odd_rej == 32

    # Generate 200 random realizable fine syndromes spanning BOTH coarse rings (and internal cylinder noise),
    # extract connected component K of ring 0 (mimicking root component) using the exact dual-cylinder
    # clique rule, and verify:
    #   (i) componentwise parity-projection R_Z^syn(tau_even) == tau_coarse,
    #   (ii) exact realizability tau_even in im(delta_even^1),
    #   (iii) weight monotonicity |tau_even| >= |tau_coarse|.
    rng = random.Random(45051)
    even_trials_passed = 0
    for _ in range(200):
        # Random linear combination of fine qubits
        fine_sig = 0
        for col in fine_even_cols:
            if rng.random() < 0.35:
                fine_sig ^= col
        coarse_sig = R_Z_syn(fine_sig)
        # Connected component K keeping coarse checks in ring 0 (z in {0..3}) + ALL fine checks in their dual cylinders
        tau_coarse = coarse_sig & 0x0F
        tau_even = fine_sig & ((1 << (4 * block_sz)) - 1)
        assert R_Z_syn(tau_even) == tau_coarse
        assert gf2_in_image(coarse_q_cols, tau_coarse)
        assert gf2_in_image(fine_even_cols, tau_even)
        assert bin(tau_even).count("1") >= bin(tau_coarse).count("1")
        even_trials_passed += 1

    # Negative control: dropping the dual-cylinder clique (taking only half of a cylinder's active checks)
    # breaks componentwise parity projection and realizability!
    bad_fine = fine_even_cols[0] ^ fine_even_cols[8]  # active in cylinder 0 (bits 0,1? Wait: bit 0 ^ (bit 0|1) = bit 1)
    # Take fine_sig with 3 active checks in cyl 0 (parity 1 -> coarse z=0 active) and 1 in cyl 1 (coarse z=1 active):
    test_sig = fine_even_cols[0] ^ ((1 << 0) | (1 << 1)) ^ ((1 << 1) | (1 << 2)) ^ ((1 << 3) | (1 << 4))
    assert R_Z_syn(test_sig) == 0b11
    # Dropping 1 active check inside cylinder 0 flips parity to even, breaking R_Z_syn and realizability!
    dropped = test_sig ^ (1 << 3)
    neg_ctrl_drop_breaks_proj = (R_Z_syn(dropped) != 0b11) and (not gf2_in_image(fine_even_cols, dropped))
    assert neg_ctrl_drop_breaks_proj

    # Part 3B (Odd primal 3-layer step R_X^(3)):
    #   2 coarse rings (8 coarse Z-checks z in {0..7}, 8 coarse qubits q in {0..7}).
    #   Each coarse Z-check z triples into 3 layers (z, b) for b in {0, 1, 2} (24 replicated checks),
    #   plus 1 internal star/bridge check s_q per coarse qubit q (8 star checks, total 32 fine checks).
    #   Each coarse qubit q has fundamental 3-layer star cocycle gamma_q with delta^1(gamma_q) = iota_Z^2(delta_coarse^1(q)),
    #   and local cleaner qubit c_q with delta^1(c_q) = s_q + (z_left(q), 0) (so cleaning s_q exports to layer 0).
    #   Verify across 200 random realizable fine syndromes:
    #     - restricting to connected component K (ring 0 pools) obeys exact componentwise cleaning
    #       tau_odd ^ delta^1(c_clean(tau_odd)) == iota_Z^2(tau_coarse)
    #     - exact realizability tau_odd in im(delta_odd^1).
    def iota_Z_3layer(cmask):
        out = 0
        for z in range(n_coarse_z):
            if (cmask >> z) & 1:
                out |= (0b111 << (3 * z))
        return out

    # Star-check bit for qubit q is bit (24 + q)
    # Fine odd columns: 8 lifted gamma_q + 8 local cleaner edges c_q (bit 24+q and layer-0 of first incident Z-check)
    q_first_z = [0, 1, 2, 3, 4, 5, 6, 7]
    odd_gamma_cols = [iota_Z_3layer(qm) for qm in coarse_q_cols]
    odd_clean_cols = [(1 << (24 + q)) | (1 << (3 * q_first_z[q])) for q in range(8)]
    fine_odd_cols = odd_gamma_cols + odd_clean_cols

    def clean_odd(fmask):
        # Clean every active star check s_q using odd_clean_cols[q]
        c_mask = 0
        res = fmask
        for q in range(8):
            if (fmask >> (24 + q)) & 1:
                c_mask |= (1 << q)
                res ^= odd_clean_cols[q]
        # Verify exact 3-layer replication on residual
        cmask = 0
        for z in range(n_coarse_z):
            bits3 = (res >> (3 * z)) & 0b111
            assert bits3 in (0, 0b111), f"3-layer replication violated: {bits3}"
            if bits3 == 0b111:
                cmask |= (1 << z)
        return res, cmask, c_mask

    odd_trials_passed = 0
    ring0_odd_mask = ((1 << 12) - 1) | (0x0F << 24)  # Z-checks {0..3}x{0,1,2} and star checks {0..3}
    for _ in range(200):
        f_sig = 0
        for col in fine_odd_cols:
            if rng.random() < 0.35:
                f_sig ^= col
        _, c_sig, _ = clean_odd(f_sig)
        tau_odd = f_sig & ring0_odd_mask
        tau_c = c_sig & 0x0F
        res_tau, c_tau, _ = clean_odd(tau_odd)
        assert c_tau == tau_c
        assert res_tau == iota_Z_3layer(tau_c)
        assert gf2_in_image(fine_odd_cols, tau_odd)
        odd_trials_passed += 1

    # Verify DFS counting inequality (54/11)*w <= 5^w and (108/11) < 10 for all w >= 1
    for w in range(1, 50):
        assert (54.0 / 11.0) * w <= (5.0 ** w) + 1e-12

    return {
        "even_step_block_even_patterns_in_im": even_ok,
        "even_step_block_odd_patterns_rejected": odd_rej,
        "even_step_componentwise_proj_and_realizability_passed": even_trials_passed,
        "odd_step_componentwise_clean_and_realizability_passed": odd_trials_passed,
        "neg_ctrl_drop_cylinder_clique_breaks_proj": neg_ctrl_drop_breaks_proj,
        "dfs_counting_bound_verified_w_1_to_49": True,
    }


# ============================================================================
# TEST 4: Exact 32x32 / 64x64 KMS-Symmetrized Joint Preparation, Exact Marginal
#         Stationarity, Two-Sided Annihilation, and Unitary Fidelity Bounds
# ============================================================================

def run_test_4():
    dS, dB = 8, 4
    dSB = dS * dB

    Z1 = kron_list([PAULI_Z, PAULI_I, PAULI_I])
    Z2 = kron_list([PAULI_I, PAULI_Z, PAULI_I])
    Z3 = kron_list([PAULI_I, PAULI_I, PAULI_Z])
    X1 = kron_list([PAULI_X, PAULI_I, PAULI_I])
    X2 = kron_list([PAULI_I, PAULI_X, PAULI_I])
    X3 = kron_list([PAULI_I, PAULI_I, PAULI_X])
    I8, I4, I2 = eye(8), eye(4), eye(2)

    Q12 = mat_scale(mat_add(I8, mat_mul(Z1, Z2), -1.0), 0.5)
    Q23 = mat_scale(mat_add(I8, mat_mul(Z2, Z3), -1.0), 0.5)
    H_S = mat_add(Q12, Q23)

    O_Z = zeros(8)
    for bits in range(8):
        b1, b2, b3 = (bits >> 2) & 1, (bits >> 1) & 1, bits & 1
        O_Z[bits][bits] = complex(1.0 if (b1 + b2 + b3) <= 1 else -1.0, 0.0)
    O_X = mat_mul(X1, mat_mul(X2, X3))
    O_Y = mat_scale(mat_mul(O_X, O_Z), 1.0j)

    Pi_safe_buf = mat_mul(mat_add(I8, Q12, -1.0), mat_add(I8, Q23, -1.0))
    P_bad = mat_add(I8, Pi_safe_buf, -1.0)

    max_annih_err = 0.0
    for Xq in (X1, X2, X3):
        for Oa in (O_X, O_Y, O_Z):
            C = mat_comm(Xq, Oa)
            C_proj = mat_mul(P_bad, mat_mul(C, P_bad))
            max_annih_err = max(max_annih_err, frob_norm(mat_add(C, C_proj, -1.0)))
    assert max_annih_err < 1e-14

    H_B = mat_add(
        mat_add(kron(PAULI_Z, PAULI_I), kron(PAULI_I, PAULI_Z), -1.0),
        mat_add(kron(PAULI_X, PAULI_X), kron(PAULI_Y, PAULI_Y), 0.5),
        0.4,
    )
    B1 = mat_scale(mat_add(kron(PAULI_X, PAULI_I), kron(PAULI_Z, PAULI_I), 0.7), 1.0 / math.sqrt(1.49))
    B2 = mat_scale(mat_add(kron(PAULI_I, PAULI_X), kron(PAULI_I, PAULI_Z), 0.7), 1.0 / math.sqrt(1.49))
    B3 = mat_scale(mat_add(kron(PAULI_X, PAULI_Z), kron(PAULI_Y, PAULI_I), 0.6), 1.0 / math.sqrt(1.36))

    beta, g = 3.0, 0.05
    H_SB = mat_add(mat_add(kron(X1, B1), kron(X2, B2)), kron(X3, B3))
    H_tot = mat_add(mat_add(kron(H_S, I4), kron(I8, H_B)), H_SB, g)
    evals, U = hermitian_eigh(H_tot)
    emin = min(evals)
    Z_tot = sum(math.exp(-beta * (e - emin)) for e in evals)
    rho_tot = func_of_hermitian(evals, U, lambda e: math.exp(-beta * (e - emin)) / Z_tot)
    rho_tot_half = func_of_hermitian(evals, U, lambda e: math.exp(-0.5 * beta * (e - emin)) / math.sqrt(Z_tot))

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

    marg_err_0 = frob_norm(mat_add(partial_trace_first(rho_RSB_0, 2, dSB), rho_tot, -1.0))
    assert marg_err_0 < 1e-13

    p_bad = mat_trace(mat_mul(rho_tot, kron(P_bad, I4))).real

    def compute_Fe(rho_rsb):
        fX = mat_trace(mat_mul(rho_rsb, kron(PAULI_X, O_X_B))).real
        fY = mat_trace(mat_mul(rho_rsb, kron(PAULI_Y, O_Y_B))).real
        fZ = mat_trace(mat_mul(rho_rsb, kron(PAULI_Z, O_Z_B))).real
        return 0.25 * (1.0 + fX - fY + fZ)

    Fe0 = compute_Fe(rho_RSB_0)
    comm_hs2_sum = sum(frob_norm(mat_comm(rho_tot_half, OaB)) ** 2 for OaB in (O_X_B, O_Y_B, O_Z_B))
    fe0_id_err = abs((1.0 - Fe0) - 0.125 * comm_hs2_sum)
    assert fe0_id_err < 1e-13

    n_terms = 3
    duhamel_fe0_bound = 0.375 * ((beta * g * n_terms) ** 2) * p_bad
    assert 1.0 - Fe0 <= duhamel_fe0_bound + 1e-14

    max_marg_t_err = 0.0
    max_fe_ratio = 0.0
    max_deriv_ratio = 0.0
    for t in (0.0, 0.5, 1.0, 2.5, 5.0, 10.0):
        U_t = func_of_hermitian(evals, U, lambda e: cmath.exp(-1j * e * t))
        if t == 2.5:
            U_rt = kron(I2, U_t)
            rho_t = mat_mul(U_rt, mat_mul(rho_RSB_0, mat_dag(U_rt)))
            max_marg_t_err = max(max_marg_t_err, frob_norm(mat_add(partial_trace_first(rho_t, 2, dSB), rho_tot, -1.0)))
            Fet = compute_Fe(rho_t)
            deriv_bound = 2.0 * g * n_terms * p_bad
            for sigR, OaB in ((PAULI_X, O_X_B), (PAULI_Y, O_Y_B), (PAULI_Z, O_Z_B)):
                df = abs(1j * mat_trace(mat_mul(rho_t, kron(sigR, mat_comm(H_tot, OaB)))))
                assert df <= deriv_bound + 1e-13
                max_deriv_ratio = max(max_deriv_ratio, df / deriv_bound)
        else:
            vals = [
                mat_trace(mat_mul(rho_tot_half, mat_mul(OaB, mat_mul(rho_tot_half, mat_mul(mat_dag(U_t), mat_mul(OaB, U_t)))))).real
                for OaB in (O_X_B, O_Y_B, O_Z_B)
            ]
            Fet = 0.25 * (1.0 + sum(vals))
        bound_t = (0.375 * (beta * g * n_terms) ** 2 + 1.5 * g * n_terms * t) * p_bad
        assert 1.0 - Fet <= bound_t + 1e-13
        max_fe_ratio = max(max_fe_ratio, (1.0 - Fet) / bound_t)
    assert max_marg_t_err < 1e-13

    # Negative controls: unencoded zero-barrier qubit collapses; unbuffered decoder leaks!
    H_tot_0 = mat_add(kron(I2, H_B), mat_add(kron(PAULI_X, B1), kron(PAULI_Z, B2)), g)
    ev0, U0 = hermitian_eigh(H_tot_0)
    em0 = min(ev0)
    Z0 = sum(math.exp(-beta * (e - em0)) for e in ev0)
    r0_half = func_of_hermitian(ev0, U0, lambda e: math.exp(-0.5 * beta * (e - em0)) / math.sqrt(Z0))
    U_t_long = func_of_hermitian(ev0, U0, lambda e: cmath.exp(-1j * e * 30.0))
    vals_0 = [
        mat_trace(mat_mul(r0_half, mat_mul(Oop, mat_mul(r0_half, mat_mul(mat_dag(U_t_long), mat_mul(Oop, U_t_long)))))).real
        for Oop in (kron(PAULI_X, I4), kron(PAULI_Y, I4), kron(PAULI_Z, I4))
    ]
    Fe_unencoded_t30 = 0.25 * (1.0 + sum(vals_0))
    assert Fe_unencoded_t30 < 0.70

    Pi_10 = mat_mul(Q12, mat_add(I8, Q23, -1.0))
    P_unbuf_bad = mat_add(I8, mat_add(Pi_safe_buf, Pi_10), -1.0)
    unbuf_leak = frob_norm(mat_add(mat_comm(X2, O_Z), mat_mul(P_unbuf_bad, mat_mul(mat_comm(X2, O_Z), P_unbuf_bad)), -1.0))
    assert unbuf_leak > 1.0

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
# TEST 5: Schatten-Holder Bath Correlator Bound & Factorization + Uniform
#         Kotecky-Preiss (alpha, mu) Convergence + Strong-Coupling Neg Control
# ============================================================================

def run_test_5():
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

    H_B1 = rand_herm(4, scale=50.0)
    H_B2 = rand_herm(3, scale=40.0)
    ev1, U1 = hermitian_eigh(H_B1)
    ev2, U2 = hermitian_eigh(H_B2)
    norm_HB1 = max(abs(e) for e in ev1)
    beta = 2.5
    Bs1 = [mat_scale(M, 1.0 / op_norm_hermitian(M)) for M in (rand_herm(4) for _ in range(4))]
    Bs2 = [mat_scale(M, 1.0 / op_norm_hermitian(M)) for M in (rand_herm(3) for _ in range(2))]

    def imag_correlator(ev, U, ops, times, b_val):
        emin = min(ev)
        Z = sum(math.exp(-b_val * (e - emin)) for e in ev)
        def prop(dt):
            return func_of_hermitian(ev, U, lambda e: math.exp(-dt * (e - emin)))
        M = prop(times[0])
        for idx, op in enumerate(ops):
            M = mat_mul(op, M)
            dt_next = (times[idx + 1] - times[idx]) if idx + 1 < len(ops) else (b_val - times[-1])
            M = mat_mul(prop(dt_next), M)
        return mat_trace(M) / Z

    max_corr_abs = 0.0
    max_rev_err = 0.0
    for trial in range(12):
        n_ord = 2 + (trial % 3)
        ts = sorted(rng.uniform(0.0, beta) for _ in range(n_ord))
        ops = [Bs1[rng.randrange(len(Bs1))] for _ in range(n_ord)]
        val = imag_correlator(ev1, U1, ops, ts, beta)
        max_corr_abs = max(max_corr_abs, abs(val))
        assert abs(val) <= 1.0 + 1e-12
        val_rev = imag_correlator(ev1, U1, list(reversed(ops)), [beta - t for t in reversed(ts)], beta)
        max_rev_err = max(max_rev_err, abs(val.conjugate() - val_rev))
    assert max_rev_err < 1e-12

    H_B12 = mat_add(kron(H_B1, eye(3)), kron(eye(4), H_B2))
    ev12, U12 = hermitian_eigh(H_B12)
    t_all = [0.2, 0.7, 1.3, 2.0]
    f_joint = imag_correlator(ev12, U12, [kron(Bs1[0], eye(3)), kron(eye(4), Bs2[0]), kron(Bs1[1], eye(3)), kron(eye(4), Bs2[1])], t_all, beta)
    f_1 = imag_correlator(ev1, U1, [Bs1[0], Bs1[1]], [t_all[0], t_all[2]], beta)
    f_2 = imag_correlator(ev2, U2, [Bs2[0], Bs2[1]], [t_all[1], t_all[3]], beta)
    fact_err = abs(f_joint - f_1 * f_2)
    assert fact_err < 1e-12

    def kp_certify_even_scalar(b_val, b_c, b_cp, Delta_A, w_max, w_chk, log_g_val):
        """Certify exact even-insertion scalar KP condition (Theorem 5.2, a(A)=alpha|A|, d(A)=0) in log space."""
        alpha = min(1.0, (b_cp - b_c) / (4.0 * w_chk))
        # Exact closed-form log_x where cosh(beta * g_star) - 1 = x
        log_x = math.log(alpha) - alpha - b_val * w_max - math.log((1.0 + Delta_A) * (1.0 + alpha * (1.0 + Delta_A)))
        # Exact arccosh(1 + x): for x < 1e-8, arccosh(1 + x) = sqrt(2x) * (1 - x/12 + ...)
        if log_x < -20.0:
            log_g_star = 0.5 * (math.log(2.0) + log_x) - math.log(b_val)
        else:
            log_g_star = math.log(math.acosh(1.0 + math.exp(log_x)) / b_val)
        # Compute log(cosh(beta * g) - 1) accurately without cancellation:
        # cosh(u) - 1 = 2 sinh^2(u/2); for u < 1e-6, log(cosh(u) - 1) = 2*log(u) - log(2)
        log_u = math.log(b_val) + log_g_val
        if log_u < -15.0:
            log_coshm1 = 2.0 * log_u - math.log(2.0)
        elif log_u > 5.0:
            return {"kp_ok": False, "log_g_star": log_g_star}
        else:
            u = math.exp(log_u)
            log_coshm1 = math.log(2.0 * (math.sinh(0.5 * u) ** 2))
        log_rho = 2.0 * math.log(1.0 + Delta_A) + alpha + b_val * w_max + log_coshm1
        if log_rho >= 0.0:
            return {"kp_ok": False, "log_g_star": log_g_star}
        rho = math.exp(log_rho)
        kp_lhs_over_alpha = (rho / ((1.0 + Delta_A) * (1.0 - rho))) / alpha
        delta_KP = w_chk * alpha
        beta_eff = b_val - 2.0 * delta_KP
        all_ok = (kp_lhs_over_alpha <= 1.0 + 1e-12) and (beta_eff > b_c) and (log_g_val <= log_g_star + 1e-12)
        return {
            "kp_ok": all_ok,
            "alpha": alpha,
            "log_g_star": log_g_star,
            "kp_lhs_over_alpha": kp_lhs_over_alpha,
            "delta_KP": delta_KP,
            "beta_eff": beta_eff,
        }

    Lambda_H = 5.4e24
    eta_hayden_3_2 = math.log(1.5) / (6.0 * math.log(Lambda_H))
    eta_hayden_27_16 = math.log(27.0 / 16.0) / (6.0 * math.log(Lambda_H))
    # Hayden C_{2k+2}: w_max=4, w_chk=8, Delta_A <= 29; test g = 0.5 * g_star (so rho ~ 1/4 * rho_star!)
    res_H_probe = kp_certify_even_scalar(50.0, 40.0, 44.0, 29, 4, 8, -1000.0)
    res_H = kp_certify_even_scalar(50.0, 40.0, 44.0, 29, 4, 8, res_H_probe["log_g_star"] - math.log(2.0))
    assert res_H["kp_ok"] and 0.01 < res_H["kp_lhs_over_alpha"] < 1.0

    # BDL scale-8 Q_{(2k)}: w_max=4, w_chk=10, Delta_A <= 37
    eta_bdl_rev1 = math.log(5.0 / 4.0) / (6.0 * math.log(8.0))
    res_bdl_probe = kp_certify_even_scalar(25.0, 20.0, 22.0, 37, 4, 10, -1000.0)
    res_bdl = kp_certify_even_scalar(25.0, 20.0, 22.0, 37, 4, 10, res_bdl_probe["log_g_star"] - math.log(2.0))
    assert res_bdl["kp_ok"] and 0.01 < res_bdl["kp_lhs_over_alpha"] < 1.0

    res_neg = kp_certify_even_scalar(50.0, 40.0, 44.0, 29, 4, 8, math.log(1e-3))
    assert not res_neg["kp_ok"]

    return {
        "norm_HB1_tested": round(norm_HB1, 2),
        "max_imag_correlator_abs": round(max_corr_abs, 6),
        "max_time_reversal_conj_err": max_rev_err,
        "disjoint_factorization_err": fact_err,
        "eta_hayden_27_16": round(eta_hayden_27_16, 6),
        "eta_hayden_3_2": round(eta_hayden_3_2, 6),
        "eta_bdl_scale8_rev1": round(eta_bdl_rev1, 6),
        "hayden_even_scalar_log_g_star": round(res_H["log_g_star"], 4),
        "hayden_kp_lhs_over_alpha_at_half_g_star": round(res_H["kp_lhs_over_alpha"], 6),
        "hayden_delta_KP": round(res_H["delta_KP"], 6),
        "bdl_even_scalar_log_g_star": round(res_bdl["log_g_star"], 4),
        "bdl_kp_lhs_over_alpha_at_half_g_star": round(res_bdl["kp_lhs_over_alpha"], 6),
        "bdl_delta_KP": round(res_bdl["delta_KP"], 6),
        "neg_ctrl_strong_coupling_rejected": not res_neg["kp_ok"],
    }


# ============================================================================
# TEST 6: Round-2 Referee Counterexamples & Repairs
#   (6A) Correct KMS identity omega(tau_{-i beta/2}(O) A) vs old swapped order
#        + exact KMS-strip Poisson integral formula F(i beta/2)
#   (6B) Bath A even-insertion parity vanishing & scalar polymer activity bound
#   (6C) Exact interaction-picture map alpha_tilde_t = tau_tot^t o tau_0^{-t}
#        with earliest times on the outside: Steps 1 & 2 at (pi/Delta, 2pi/Delta)
#        vs failure of old tau_0^{-t} o tau_tot^t with W(+s) at O(g^2)
# ============================================================================

def run_test_6():
    # --- 6A: KMS identity ordering & exact strip Poisson integral ---
    # Build non-commuting 4x4 Hermitian H, O, A
    H = mat_add(
        mat_add(kron(PAULI_Z, PAULI_I), kron(PAULI_I, PAULI_Z), 0.7),
        mat_add(kron(PAULI_X, PAULI_X), kron(PAULI_Y, PAULI_Z), 0.35),
        0.55,
    )
    O = mat_add(kron(PAULI_X, PAULI_I), kron(PAULI_Z, PAULI_Y), 0.6)
    A = mat_add(kron(PAULI_Y, PAULI_X), kron(PAULI_I, PAULI_Z), 0.8)
    beta = 1.8
    evH, UH = hermitian_eigh(H)
    emin = min(evH)
    ZH = sum(math.exp(-beta * (e - emin)) for e in evH)
    rho = func_of_hermitian(evH, UH, lambda e: math.exp(-beta * (e - emin)) / ZH)
    rho_h = func_of_hermitian(evH, UH, lambda e: math.exp(-0.5 * beta * (e - emin)) / math.sqrt(ZH))

    # Exact symmetrized expectation Tr(rho^{1/2} O rho^{1/2} A)
    sym_exact = mat_trace(mat_mul(rho_h, mat_mul(O, mat_mul(rho_h, A))))

    # tau_z(X) = exp(i z H) X exp(-i z H)
    e_plus = func_of_hermitian(evH, UH, lambda e: math.exp(+0.5 * beta * (e - emin)))
    e_minus = func_of_hermitian(evH, UH, lambda e: math.exp(-0.5 * beta * (e - emin)))
    tau_m_ib2_O = mat_mul(e_plus, mat_mul(O, e_minus))   # tau_{-i beta/2}(O)
    tau_p_ib2_A = mat_mul(e_minus, mat_mul(A, e_plus))   # tau_{+i beta/2}(A)

    # Correct orders: omega(tau_{-i beta/2}(O) A) and omega(O tau_{+i beta/2}(A))
    kms_correct_1 = mat_trace(mat_mul(rho, mat_mul(tau_m_ib2_O, A)))
    kms_correct_2 = mat_trace(mat_mul(rho, mat_mul(O, tau_p_ib2_A)))
    # Old buggy swapped order: omega(A tau_{-i beta/2}(O))
    kms_old_buggy = mat_trace(mat_mul(rho, mat_mul(A, tau_m_ib2_O)))

    kms_correct_err = max(abs(kms_correct_1 - sym_exact), abs(kms_correct_2 - sym_exact))
    kms_old_buggy_err = abs(kms_old_buggy - sym_exact)
    assert kms_correct_err < 1e-13
    assert kms_old_buggy_err > 0.1  # Referee counterexample reproduced!

    # Verify exact KMS-strip Poisson integral:
    # F(i beta/2) = (1/(2 beta)) int_{-inf}^{inf} (F(s) + F(s + i beta)) / cosh(pi s / beta) ds
    # where F(s) = omega(O tau_s(A)), F(s + i beta) = omega(tau_s(A) O)
    S_max = 14.0
    N_s = 700
    ds = (2.0 * S_max) / N_s
    poisson_val = 0.0j
    for k in range(N_s):
        s = -S_max + (k + 0.5) * ds
        Us = func_of_hermitian(evH, UH, lambda e: cmath.exp(1j * s * e))
        As = mat_mul(Us, mat_mul(A, mat_dag(Us)))
        Fs = mat_trace(mat_mul(rho, mat_mul(O, As)))
        Fs_ib = mat_trace(mat_mul(rho, mat_mul(As, O)))
        poisson_val += ((Fs + Fs_ib) / (2.0 * beta * math.cosh(math.pi * s / beta))) * ds
    poisson_err = abs(poisson_val - sym_exact)
    assert poisson_err < 1e-7

    # --- 6B: Bath A even-insertion parity & exact scalar polymer bound ---
    # 1-qubit system H_S = Delta * (I - Z)/2 (dim 2) coupled to 2-spin Bath A XX chain (dim 4)
    # via g * (X_S otimes X_{B,0}); verify odd-order imaginary-time bath correlators vanish identically
    # and exact Z_tot(sigma) / (2 Z_B^(0) e^{-beta|sigma|}) satisfies |Xi(sigma) - 1| <= e^{beta w_max}(cosh(beta g) - 1)
    Delta_p = 2.0
    H_S_1 = mat_scale([[0.0j, 0.0j], [0.0j, 1.0 + 0j]], Delta_p)
    H_B_2 = mat_scale(mat_add(kron(PAULI_X, PAULI_X), kron(PAULI_Y, PAULI_Y)), 0.25)
    B_0 = kron(PAULI_X, PAULI_I)
    evB2, UB2 = hermitian_eigh(H_B_2)
    emB2 = min(evB2)
    ZB2 = sum(math.exp(-beta * (e - emB2)) for e in evB2)

    def imag_corr_b2(times):
        def prop(dt):
            return func_of_hermitian(evB2, UB2, lambda e: math.exp(-dt * (e - emB2)))
        M = prop(times[0])
        for idx in range(len(times)):
            M = mat_mul(B_0, M)
            dt = (times[idx + 1] - times[idx]) if idx + 1 < len(times) else (beta - times[-1])
            M = mat_mul(prop(dt), M)
        return mat_trace(M) / ZB2

    max_odd_corr = max(
        abs(imag_corr_b2([0.3])),
        abs(imag_corr_b2([0.2, 0.7, 1.3])),
        abs(imag_corr_b2([0.1, 0.4, 0.8, 1.1, 1.5])),
    )
    assert max_odd_corr < 1e-14

    g_p = 0.06
    H_tot_p = mat_add(mat_add(kron(H_S_1, eye(4)), kron(eye(2), H_B_2)), kron(PAULI_X, B_0), g_p)
    evP, UP = hermitian_eigh(H_tot_p)
    emP = min(evP)
    # Use unshifted exp(-beta H)
    exp_Htot = func_of_hermitian(evP, UP, lambda e: math.exp(-beta * e))
    ZB2_raw = sum(math.exp(-beta * e) for e in evB2)
    Pi_0 = kron([[1.0 + 0j, 0.0j], [0.0j, 0.0j]], eye(4))
    Pi_1 = kron([[0.0j, 0.0j], [0.0j, 1.0 + 0j]], eye(4))
    Xi_0 = mat_trace(mat_mul(Pi_0, exp_Htot)).real / ZB2_raw
    Xi_1 = mat_trace(mat_mul(Pi_1, exp_Htot)).real / (ZB2_raw * math.exp(-beta * Delta_p))
    # Activity bound for single polymer A = {a}: |z(A; sigma)| <= exp(beta * Delta_p) * (cosh(beta * g_p) - 1)
    act_bound_p = math.exp(beta * Delta_p) * (math.cosh(beta * g_p) - 1.0)
    assert abs(Xi_0 - 1.0) <= act_bound_p and abs(Xi_1 - 1.0) <= act_bound_p

    # --- 6C: Interaction-picture alpha_tilde_t = tau_tot^t o tau_0^{-t} (earliest outside)
    #         vs old tau_0^{-t} o tau_tot^t with W(+s) at (t1 = pi/Delta, t2 = 2*pi/Delta) ---
    Delta_d = 2.0
    t1_d = math.pi / Delta_d
    t2_d = 2.0 * math.pi / Delta_d
    beta_d = 2.0
    g_d = 0.02
    # 1-qubit system + 2-spin Bath A XX chain (dim 8)
    H_S_d = mat_scale([[0.0j, 0.0j], [0.0j, 1.0 + 0j]], Delta_d)
    H_B_d = mat_scale(mat_add(kron(PAULI_X, PAULI_X), kron(PAULI_Y, PAULI_Y)), 0.5 * 0.5)
    H_0_d = mat_add(kron(H_S_d, eye(4)), kron(eye(2), H_B_d))
    W_unit = kron(PAULI_X, B_0)
    H_tot_d = mat_add(H_0_d, W_unit, g_d)
    ev0d, U0d = hermitian_eigh(H_0_d)
    evTd, UTd = hermitian_eigh(H_tot_d)
    rho_Bd = gibbs_matrix(H_B_d, beta_d)
    evBd, UBd = hermitian_eigh(H_B_d)

    def C_Bd(v):
        Uv = func_of_hermitian(evBd, UBd, lambda e: cmath.exp(1j * v * e))
        Bv = mat_mul(Uv, mat_mul(B_0, mat_dag(Uv)))
        return mat_trace(mat_mul(rho_Bd, mat_mul(Bv, B_0)))

    def p_int_d(t_val, sign_D, n_q=200):
        dv = t_val / n_q
        acc = 0.0
        for k in range(n_q):
            v = (k + 0.5) * dv
            acc += (t_val - v) * (cmath.exp(-1j * sign_D * Delta_d * v) * C_Bd(v)).real
        return 2.0 * acc * dv

    # Check exact operator-level Dyson match for alpha_tilde_t(X) at t = t1_d on a noncommuting test op X_test
    X_test = kron(PAULI_X, kron(PAULI_Y, PAULI_Z))
    U_tot_t1 = func_of_hermitian(evTd, UTd, lambda e: cmath.exp(1j * t1_d * e))
    U_0_m_t1 = func_of_hermitian(ev0d, U0d, lambda e: cmath.exp(-1j * t1_d * e))
    alpha_exact = mat_mul(U_tot_t1, mat_mul(U_0_m_t1, mat_mul(X_test, mat_mul(mat_dag(U_0_m_t1), mat_dag(U_tot_t1)))))
    tau_old_exact = mat_mul(U_0_m_t1, mat_mul(U_tot_t1, mat_mul(X_test, mat_mul(mat_dag(U_tot_t1), mat_dag(U_0_m_t1)))))

    # Numerical 2nd-order Dyson with EARLIEST time u1 outside:
    # X + i*g*int_0^t [W(u1), X] - g^2*int_{u1<=u2} [W(u1), [W(u2), X]]
    n_grid = 50
    du = t1_d / n_grid
    W_grid = []
    for k in range(n_grid):
        u = (k + 0.5) * du
        Uu = func_of_hermitian(ev0d, U0d, lambda e: cmath.exp(1j * u * e))
        W_grid.append(mat_mul(Uu, mat_mul(W_unit, mat_dag(Uu))))

    T1_d = zeros(8)
    T2_earliest_out = zeros(8)
    T2_latest_out = zeros(8)
    for k1 in range(n_grid):
        T1_d = mat_add(T1_d, mat_comm(W_grid[k1], X_test), 1j * g_d * du)
        for k2 in range(k1, n_grid):
            wt = (0.5 if k1 == k2 else 1.0) * du * du
            T2_earliest_out = mat_add(T2_earliest_out, mat_comm(W_grid[k1], mat_comm(W_grid[k2], X_test)), -(g_d ** 2) * wt)
            T2_latest_out = mat_add(T2_latest_out, mat_comm(W_grid[k2], mat_comm(W_grid[k1], X_test)), -(g_d ** 2) * wt)

    dyson_correct = mat_add(mat_add(X_test, T1_d), T2_earliest_out)
    dyson_wrong_order = mat_add(mat_add(X_test, T1_d), T2_latest_out)

    err_alpha_correct = frob_norm(mat_add(alpha_exact, dyson_correct, -1.0))
    err_alpha_wrong_order = frob_norm(mat_add(alpha_exact, dyson_wrong_order, -1.0))
    err_old_map_vs_dyson = frob_norm(mat_add(tau_old_exact, dyson_wrong_order, -1.0))
    assert err_alpha_correct < 5e-5            # O(g^3) ~ 1e-5!
    assert err_alpha_wrong_order > 10.0 * err_alpha_correct  # Wrong commutator order fails at O(g^2)!
    assert err_old_map_vs_dyson > 100.0 * err_alpha_correct  # Old map tau_0^{-t} o tau_tot^t with W(+s) fails!

    # Verify Step 1 at t2_d = 2*pi/Delta: exact A_maj = Z_S expectation vs 1 - g^2*(p0(t2) + p1(t2))
    p0_t2 = p_int_d(t2_d, +1.0)
    p1_t2 = p_int_d(t2_d, -1.0)
    U_tot_t2 = func_of_hermitian(evTd, UTd, lambda e: cmath.exp(1j * t2_d * e))
    A_maj_B = kron(PAULI_Z, eye(4))
    A_maj_heis = mat_mul(U_tot_t2, mat_mul(A_maj_B, mat_dag(U_tot_t2)))
    rho_diff = kron([[1.0 + 0j, 0.0j], [0.0j, -1.0 + 0j]], rho_Bd)
    step1_exact = 0.5 * mat_trace(mat_mul(rho_diff, A_maj_heis)).real
    step1_pred = 1.0 - (g_d ** 2) * (p0_t2 + p1_t2)
    step1_err = abs(step1_exact - step1_pred)
    assert step1_err < 1e-4  # O(g^4) residual!

    # Verify Step 2 at t1_d = pi/Delta: exact single-channel Uhlmann overlap with tilde_U_BB'
    # matches g*(sqrt(p0(t1)) + sqrt(p1(t1))) to O(g^3) (n=2 vanishes identically!)
    p0_t1 = p_int_d(t1_d, +1.0)
    p1_t1 = p_int_d(t1_d, -1.0)
    # Build canonical purification |Omega_B> in C^16 (dim 4 x 4)
    emBd = min(evBd)
    ZBd = sum(math.exp(-beta_d * (e - emBd)) for e in evBd)
    rBh = func_of_hermitian(evBd, UBd, lambda e: math.exp(-0.5 * beta_d * (e - emBd)) / math.sqrt(ZBd))
    Om_vec = [rBh[i][j] for i in range(4) for j in range(4)]

    def apply_B_left(op4, vec16):
        out = [0.0j] * 16
        for i in range(4):
            for j in range(4):
                s = 0.0j
                for k in range(4):
                    s += op4[i][k] * vec16[4 * k + j]
                out[4 * i + j] = s
        return out

    w0_vec = [0.0j] * 16
    w1_vec = [0.0j] * 16
    n_q_u = 160
    du_u = t1_d / n_q_u
    for k in range(n_q_u):
        u = (k + 0.5) * du_u
        Uu = func_of_hermitian(evBd, UBd, lambda e: cmath.exp(1j * u * e))
        Bu = mat_mul(Uu, mat_mul(B_0, mat_dag(Uu)))
        vB = apply_B_left(Bu, Om_vec)
        c0 = -1j * cmath.exp(+1j * Delta_d * u) * du_u
        c1 = -1j * cmath.exp(-1j * Delta_d * u) * du_u
        for idx in range(16):
            w0_vec[idx] += c0 * vB[idx]
            w1_vec[idx] += c1 * vB[idx]

    nrm_w0 = math.sqrt(sum(abs(x) ** 2 for x in w0_vec))
    nrm_w1 = math.sqrt(sum(abs(x) ** 2 for x in w1_vec))
    assert abs(nrm_w0 ** 2 - p0_t1) < 1e-4 and abs(nrm_w1 ** 2 - p1_t1) < 1e-4
    w0_hat = [x / nrm_w0 for x in w0_vec]
    w1_hat = [x / nrm_w1 for x in w1_vec]
    # Construct explicit 16x16 unitary tilde_U_BB' mapping |Om> -> |w0_hat>, |w1_hat> -> |Om>:
    # Gram-Schmidt extend {Om, w1_hat} and {w0_hat, Om} to orthonormal bases of C^16
    def gs_complete(init_vecs):
        basis = [list(v) for v in init_vecs]
        for e_idx in range(16):
            cand = [1.0 + 0j if r == e_idx else 0.0j for r in range(16)]
            for b in basis:
                ip = sum(b[r].conjugate() * cand[r] for r in range(16))
                cand = [cand[r] - ip * b[r] for r in range(16)]
            nrm = math.sqrt(sum(abs(x) ** 2 for x in cand))
            if nrm > 1e-8:
                basis.append([x / nrm for x in cand])
                if len(basis) == 16:
                    break
        return basis

    src_basis = gs_complete([Om_vec, w1_hat])
    dst_basis = gs_complete([w0_hat, Om_vec])
    # tilde_U_BB' = sum_m |dst_m><src_m|
    tU_BBp = zeros(16)
    for m in range(16):
        for r in range(16):
            for c in range(16):
                tU_BBp[r][c] += dst_basis[m][r] * src_basis[m][c].conjugate()
    # Check exact unitarity
    assert frob_norm(mat_add(mat_mul(mat_dag(tU_BBp), tU_BBp), eye(16), -1.0)) < 1e-12

    # Compute exact overlap <psi1 x Om | alpha_tilde_{t1}(I_S x tU_BB') | psi2 x Om>
    # via U_BB' = tau_{-t1}^(0)(tU_BB') = (e^{-i t1 H_B} x I_B') tU_BB' (e^{+i t1 H_B} x I_B')
    # and <psi1 x Om | (e^{+i t1 H_tot} x I_B') (I_S x U_BB') (e^{-i t1 H_tot} x I_B') | psi2 x Om>
    # Compute |Psi1(t1)> = (e^{-i t1 H_tot} x I_B')(|0> x |Om>) and |Psi2(t1)> = (e^{-i t1 H_tot} x I_B')(|1> x |Om>)
    e_m_t1_Htot = func_of_hermitian(evTd, UTd, lambda e: cmath.exp(-1j * t1_d * e))
    e_m_t1_HB = func_of_hermitian(evBd, UBd, lambda e: cmath.exp(-1j * t1_d * e))
    U_BBp_shift = kron(e_m_t1_HB, eye(4))
    U_BBp = mat_mul(U_BBp_shift, mat_mul(tU_BBp, mat_dag(U_BBp_shift)))

    def evolve_purified_state(s_bit):
        # State in C^2 x C^4 x C^4 (dim 32): index (s, b, bp) -> 16*s + 4*b + bp
        vec = [0.0j] * 32
        for sb in range(8):
            s_out, b_out = sb // 4, sb % 4
            for bp in range(4):
                acc = 0.0j
                for b_in in range(4):
                    acc += e_m_t1_Htot[sb][4 * s_bit + b_in] * Om_vec[4 * b_in + bp]
                vec[16 * s_out + 4 * b_out + bp] = acc
        return vec

    Psi1_t1 = evolve_purified_state(0)
    Psi2_t1 = evolve_purified_state(1)
    # Compute <Psi1(t1) | (I_S x U_BB') | Psi2(t1)>
    ov_exact = 0.0j
    for s_out in range(2):
        for r16 in range(16):
            c_left = Psi1_t1[16 * s_out + r16].conjugate()
            for c16 in range(16):
                ov_exact += c_left * U_BBp[r16][c16] * Psi2_t1[16 * s_out + c16]

    step2_pred = g_d * (math.sqrt(p0_t1) + math.sqrt(p1_t1))
    step2_err = abs(abs(ov_exact) - step2_pred)
    assert step2_err < 1e-4  # O(g^3) since n=2 vanishes identically!

    return {
        "6A_kms_correct_err": float(f"{kms_correct_err:.3e}"),
        "6A_kms_old_swapped_err": round(kms_old_buggy_err, 6),
        "6A_poisson_strip_integral_err": float(f"{poisson_err:.3e}"),
        "6B_bath_A_max_odd_correlator": float(f"{max_odd_corr:.3e}"),
        "6B_Xi_0_minus_1": round(Xi_0 - 1.0, 6),
        "6B_Xi_1_minus_1": round(Xi_1 - 1.0, 6),
        "6B_even_scalar_activity_bound": round(act_bound_p, 6),
        "6C_alpha_tilde_correct_dyson_err": float(f"{err_alpha_correct:.3e}"),
        "6C_alpha_tilde_wrong_comm_order_err": float(f"{err_alpha_wrong_order:.3e}"),
        "6C_old_tau_map_err": float(f"{err_old_map_vs_dyson:.3e}"),
        "6C_step1_t2_exact_vs_pred_err": float(f"{step1_err:.3e}"),
        "6C_step2_t1_uhlmann_exact": round(abs(ov_exact), 6),
        "6C_step2_t1_uhlmann_pred": round(step2_pred, 6),
        "6C_step2_t1_uhlmann_err": float(f"{step2_err:.3e}"),
    }


def main():
    t0 = time.perf_counter()
    results = {
        "test_1_reservoirs_and_counterexample": run_test_1(),
        "test_2_nonmarkovian_and_counterexample": run_test_2(),
        "test_3_prop21_componentwise_lifts": run_test_3(),
        "test_4_joint_prep_and_unitary_fidelity": run_test_4(),
        "test_5_schatten_holder_and_kp_convergence": run_test_5(),
        "test_6_revision2_counterexamples_and_repairs": run_test_6(),
    }
    elapsed = round(time.perf_counter() - t0, 4)
    output = {
        "problem": "PC-4505",
        "status": "ALL_TESTS_PASSED",
        "elapsed_seconds": elapsed,
        "checks": results,
    }
    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
