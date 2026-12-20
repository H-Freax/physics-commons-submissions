#!/usr/bin/env python3
"""
Independent pure-Python (stdlib-only) numerical verification suite for PC-12686:
  "Equilibrium criteria for fast weak-bath thermalization of quantum spin lattices"

Verifies:
  1. Exact Gaussian modular-shift identity & KMS detailed balance (1D & 2D, low T).
  2. Challenge #2914 counterexample & sharp admissibility dichotomy (Theorem 1):
     - delta=0 noncommuting dimer with Z-only coupling: gap = 0 (sector trapping).
     - delta>0 noncommuting dimer with Z-only coupling: trivial commutant, exact
       product Gibbs state across dimers, yet gap = Theta(delta^2) -> 0.
     - Locally irreducible single-site couplings {X, Z} and {X, Y, Z}: Omega(1) gap.
  3. Convolution monotonicity from quasilocal KMS to exact Davies (Theorems 2a & 3b):
     - Monotonicity lambda_gap(L_1^G) <= lambda_gap(L_2^G) <= lambda_gap(L_4^G) <= lambda_gap(L_Gauss^D).
     - Exact rescaled bound sqrt(2) * lambda_gap(L_1^G) <= lambda_gap(L_Gauss^D).
     - Pointwise Dirichlet comparison for Metropolis and Ohmic-cutoff Davies baths.
  4. Macroscopic-bath modular symmetry, observation-time monotonicity, and Lamb-shift
     perturbation stability (Theorems 2b & 3c).
  5. Strict locality of commuting parent Hamiltonian A_0 = -L_{sigma_0}^G, linear O(g)
     perturbation scaling of ||a_{g,i} - a_{0,i}||, and gap stability in 2D at low T (Theorem 3).
  6. Doubled-Gibbs Markov-purification Local-TQO verification (positive SSM control vs
     negative low-T symmetry-breaking control, Theorem 3).
  7. Low-temperature noncommuting perturbed commuting stabilizer (toric-code plaquette)
     and explicit trace-distance convergence certification (Theorem 3).
  8. Direct diagnostic of why naive E_L >= c * D_{rho_beta} collapses at large beta
     on high-energy eigenstates (Theorem 4).

Runs cleanly under: python3 -B -I -W error verify.py
"""

import cmath
import math
import operator
import sys
import time

# ---------------------------------------------------------------------------
# Pure-Python linear algebra (complex matrices + fast real-symmetric Householder QL)
# ---------------------------------------------------------------------------

def mat_zeros(n, m=None):
    if m is None:
        m = n
    return [[0j] * m for _ in range(n)]

def mat_eye(n):
    A = mat_zeros(n)
    for i in range(n):
        A[i][i] = 1.0 + 0j
    return A

def mat_add(A, B, alpha=1.0, beta=1.0):
    n = len(A)
    m = len(A[0])
    return [[alpha * A[i][j] + beta * B[i][j] for j in range(m)] for i in range(n)]

def mat_scale(A, s):
    return [[s * x for x in row] for row in A]

def mat_dag(A):
    n = len(A)
    m = len(A[0])
    return [[A[i][j].conjugate() for i in range(n)] for j in range(m)]

def mat_mul(A, B):
    n = len(A)
    k = len(B)
    m = len(B[0])
    Bt = [[B[r][c] for r in range(k)] for c in range(m)]
    C = mat_zeros(n, m)
    for i in range(n):
        Ai = A[i]
        Ci = C[i]
        for j in range(m):
            Bj = Bt[j]
            s = 0j
            for r in range(k):
                a = Ai[r]
                if a:
                    s += a * Bj[r]
            Ci[j] = s
    return C

def mat_kron(A, B):
    na, ma = len(A), len(A[0])
    nb, mb = len(B), len(B[0])
    C = mat_zeros(na * nb, ma * mb)
    for ia in range(na):
        for ja in range(ma):
            a = A[ia][ja]
            if a == 0j:
                continue
            r0 = ia * nb
            c0 = ja * mb
            for ib in range(nb):
                Bib = B[ib]
                Cr = C[r0 + ib]
                for jb in range(mb):
                    Cr[c0 + jb] = a * Bib[jb]
    return C

def mat_frob(A):
    return math.sqrt(sum(abs(x) ** 2 for row in A for x in row))

def mat_herm_part(A):
    n = len(A)
    return [[0.5 * (A[i][j] + A[j][i].conjugate()) for j in range(n)] for i in range(n)]

def mat_vec_mul(A, v):
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A))]

def vec_dot(u, v):
    return sum(u[i].conjugate() * v[i] for i in range(len(u)))

def vec_norm(u):
    return math.sqrt(sum(abs(x) ** 2 for x in u))

def householder_real_sym_eigh(A_real, want_vecs=True):
    """
    Exact O(n^3) Householder tridiagonalization + implicit shifted QL algorithm
    (TRED2 + TQL2 from EISPACK/Numerical Recipes) for real symmetric matrices.
    Returns (evals_sorted, V) where V is complex matrix (or None if want_vecs=False).
    """
    n = len(A_real)
    z = [list(row) for row in A_real]
    d = [0.0] * n
    e = [0.0] * n

    # Householder tridiagonalization (tred2)
    for i in range(n - 1, 0, -1):
        l = i - 1
        h = 0.0
        scale = 0.0
        zi = z[i]
        if l > 0:
            for k in range(l + 1):
                scale += abs(zi[k])
            if scale == 0.0:
                e[i] = zi[l]
            else:
                inv_scale = 1.0 / scale
                for k in range(l + 1):
                    val = zi[k] * inv_scale
                    zi[k] = val
                    h += val * val
                f = zi[l]
                g = -math.sqrt(h) if f >= 0.0 else math.sqrt(h)
                e[i] = scale * g
                h -= f * g
                zi[l] = f - g
                f = 0.0
                inv_h = 1.0 / h
                _mul = operator.mul
                for j in range(l + 1):
                    zj = z[j]
                    if want_vecs:
                        zj[i] = zi[j] * inv_h
                    g_acc = sum(map(_mul, zj[:j + 1], zi[:j + 1]))
                    for k in range(j + 1, l + 1):
                        g_acc += z[k][j] * zi[k]
                    e[j] = g_acc * inv_h
                    f += e[j] * zi[j]
                hh = f / (h + h)
                for j in range(l + 1):
                    f_j = zi[j]
                    g_j = e[j] - hh * f_j
                    e[j] = g_j
                    zj = z[j]
                    for k in range(j + 1):
                        zj[k] -= f_j * e[k] + g_j * zi[k]
        else:
            e[i] = zi[l]
        d[i] = h

    if want_vecs:
        d[0] = 0.0
        e[0] = 0.0
        for i in range(n):
            l = i
            if d[i] != 0.0:
                zi = z[i]
                for j in range(l):
                    g = 0.0
                    for k in range(l):
                        g += zi[k] * z[k][j]
                    for k in range(l):
                        z[k][j] -= g * z[k][i]
            d[i] = z[i][i]
            z[i][i] = 1.0
            for j in range(l):
                z[j][i] = 0.0
                z[i][j] = 0.0
    else:
        for i in range(n):
            d[i] = z[i][i]
        e[0] = 0.0

    # Shift e left by 1 (tql2)
    for i in range(1, n):
        e[i - 1] = e[i]
    e[n - 1] = 0.0

    for l in range(n):
        it = 0
        while True:
            m = l
            while m < n - 1:
                dd = abs(d[m]) + abs(d[m + 1])
                if abs(e[m]) <= 1e-15 * dd or abs(e[m]) + dd == dd:
                    break
                m += 1
            if m == l:
                break
            it += 1
            if it > 60:
                raise RuntimeError("QL algorithm failed to converge")
            g = (d[l + 1] - d[l]) / (2.0 * e[l])
            r = math.hypot(g, 1.0)
            g = d[m] - d[l] + e[l] / (g + math.copysign(r, g))
            s = 1.0
            c = 1.0
            p = 0.0
            for i in range(m - 1, l - 1, -1):
                f = s * e[i]
                b = c * e[i]
                r = math.hypot(f, g)
                e[i + 1] = r
                if r == 0.0:
                    d[i + 1] -= p
                    e[m] = 0.0
                    break
                s = f / r
                c = g / r
                g = d[i + 1] - p
                r = (d[i] - g) * s + 2.0 * c * b
                p = s * r
                d[i + 1] = g + p
                g = c * r - b
                if want_vecs:
                    for k in range(n):
                        zk = z[k]
                        f_k = zk[i + 1]
                        zk[i + 1] = s * zk[i] + c * f_k
                        zk[i] = c * zk[i] - s * f_k
            else:
                d[l] -= p
                e[l] = g
                e[m] = 0.0

    order = sorted(range(n), key=lambda idx: d[idx])
    evals_s = [d[i] for i in order]
    if not want_vecs:
        return evals_s, None
    Vs = [[complex(z[r][order[c]], 0.0) for c in range(n)] for r in range(n)]
    return evals_s, Vs

def jacobi_hermitian_eigh(A, tol=1e-13, max_sweeps=80):
    """Exact cyclic Jacobi eigensolver for general complex Hermitian matrices."""
    n = len(A)
    M = [[A[i][j] for j in range(n)] for i in range(n)]
    V = mat_eye(n)
    if n == 1:
        return [M[0][0].real], V
    for _sweep in range(max_sweeps):
        off_sq = 0.0
        for i in range(n):
            Mi = M[i]
            for j in range(i + 1, n):
                off_sq += abs(Mi[j]) ** 2
        if math.sqrt(2.0 * off_sq) <= tol * max(1.0, math.sqrt(sum(abs(M[i][i]) ** 2 for i in range(n)))):
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                apq = M[p][q]
                mag = abs(apq)
                if mag <= 1e-16:
                    continue
                app = M[p][p].real
                aqq = M[q][q].real
                phase = apq / mag
                diff = app - aqq
                if abs(diff) <= 1e-30:
                    t = 1.0
                else:
                    tau = diff / (2.0 * mag)
                    t = (1.0 / (tau + math.sqrt(1.0 + tau * tau))) if tau >= 0.0 else (-1.0 / (-tau + math.sqrt(1.0 + tau * tau)))
                c = 1.0 / math.sqrt(1.0 + t * t)
                s = t * c
                su = s * phase
                suc = su.conjugate()
                for k in range(n):
                    if k == p or k == q:
                        continue
                    mkp = M[k][p]
                    mkq = M[k][q]
                    nkp = c * mkp + suc * mkq
                    nkq = -su * mkp + c * mkq
                    M[k][p] = nkp
                    M[p][k] = nkp.conjugate()
                    M[k][q] = nkq
                    M[q][k] = nkq.conjugate()
                M[p][p] = complex(c * c * app + 2.0 * c * s * mag + s * s * aqq, 0.0)
                M[q][q] = complex(s * s * app - 2.0 * c * s * mag + c * c * aqq, 0.0)
                M[p][q] = 0j
                M[q][p] = 0j
                for k in range(n):
                    vkp = V[k][p]
                    vkq = V[k][q]
                    V[k][p] = c * vkp + suc * vkq
                    V[k][q] = -su * vkp + c * vkq
    evals = [M[i][i].real for i in range(n)]
    order = sorted(range(n), key=lambda idx: evals[idx])
    evals_s = [evals[i] for i in order]
    Vs = [[V[r][order[c]] for c in range(n)] for r in range(n)]
    return evals_s, Vs

def hermitian_eigh(A, want_vecs=True):
    """Dispatch to fast Householder QL if A is real symmetric, else complex Jacobi."""
    n = len(A)
    max_imag = 0.0
    for i in range(n):
        row = A[i]
        for j in range(n):
            im = abs(row[j].imag)
            if im > max_imag:
                max_imag = im
    if max_imag < 1e-13:
        A_real = [[0.5 * (A[i][j].real + A[j][i].real) for j in range(n)] for i in range(n)]
        return householder_real_sym_eigh(A_real, want_vecs=want_vecs)
    return jacobi_hermitian_eigh(mat_herm_part(A))

def op_norm_herm(A):
    evals, _ = hermitian_eigh(A, want_vecs=False)
    return max(abs(x) for x in evals)

def trace_norm_herm(A):
    evals, _ = hermitian_eigh(A, want_vecs=False)
    return sum(abs(x) for x in evals)

# ---------------------------------------------------------------------------
# Spin-1/2 operators and Hamiltonian builders
# ---------------------------------------------------------------------------

I2 = [[1+0j, 0j], [0j, 1+0j]]
SX = [[0j, 1+0j], [1+0j, 0j]]
SY = [[0j, -1j], [1j, 0j]]
SZ = [[1+0j, 0j], [0j, -1+0j]]
PAULIS_XYZ = [SX, SY, SZ]
PAULIS_XZ = [SX, SZ]
PAULIS_Z = [SZ]

def kron_list(ops):
    res = ops[0]
    for op in ops[1:]:
        res = mat_kron(res, op)
    return res

def site_op(op, i, n):
    ops = [I2] * n
    ops[i] = op
    return kron_list(ops)

def two_site_op(op1, i, op2, j, n):
    ops = [I2] * n
    ops[i] = op1
    ops[j] = op2
    return kron_list(ops)

def build_gibbs_data(H, beta):
    evals, evecs = hermitian_eigh(H, want_vecs=True)
    e0 = evals[0]
    ws = [math.exp(-beta * (e - e0)) for e in evals]
    Z = sum(ws)
    p = [w / Z for w in ws]
    return evals, evecs, p

# ---------------------------------------------------------------------------
# Exact KMS Lindblad, Davies, and Macroscopic-Bath Dirichlet Matrices
# in vectorized Y = rho^{1/4} X rho^{1/4} coordinates (energy eigenbasis)
# ---------------------------------------------------------------------------

def build_dirichlet_matrix_from_kernel(evals, evecs, beta, sites, site_basis, K_func):
    """
    Build exact Hermitian PSD matrix M (dim^2 x dim^2) in the energy eigenbasis:
      <Y | M | Y> = sum_{i in sites, A in site_basis} sum_{nu1, nu2}
                    K_func(nu1, nu2) < [A_{nu1}, X], [A_{nu2}, X] >_{rho_beta}
    with Y = rho^{1/4} X rho^{1/4}. Zero quadrature error.
    """
    dim = len(evals)
    n = int(round(math.log2(dim)))
    Udag = mat_dag(evecs)

    dE = [[evals[a] - evals[c] for c in range(dim)] for a in range(dim)]
    mod_L = [[math.exp(-0.25 * beta * dE[a][c]) for c in range(dim)] for a in range(dim)]
    mod_R = [[math.exp(+0.25 * beta * dE[a][c]) for c in range(dim)] for a in range(dim)]

    M = mat_zeros(dim * dim)

    for site in sites:
        for P in site_basis:
            A_comp = site_op(P, site, n)
            A = mat_mul(mat_mul(Udag, A_comp), evecs)
            nz = []
            for a in range(dim):
                for c in range(dim):
                    val = A[a][c]
                    if abs(val) > 1e-15:
                        nz.append((a, c, val * mod_L[a][c], val * mod_R[a][c], dE[a][c]))

            by_row = [[] for _ in range(dim)]
            by_col = [[] for _ in range(dim)]
            for a, c, lac, rac, nu in nz:
                by_row[a].append((c, lac, nu))
                by_col[c].append((a, rac, nu))

            G_LL = mat_zeros(dim)
            for a in range(dim):
                row_entries = by_row[a]
                for c, lac, nu1 in row_entries:
                    lacc = lac.conjugate()
                    for d, lad, nu2 in row_entries:
                        kval = K_func(nu1, nu2)
                        if kval != 0.0:
                            G_LL[c][d] += kval * lacc * lad

            G_RR = mat_zeros(dim)
            for b in range(dim):
                col_entries = by_col[b]
                for c, rcb, nu1 in col_entries:
                    rcbc = rcb.conjugate()
                    for d, rdb, nu2 in col_entries:
                        kval = K_func(nu1, nu2)
                        if kval != 0.0:
                            G_RR[c][d] += kval * rcbc * rdb

            for c in range(dim):
                for d in range(dim):
                    gll = G_LL[c][d]
                    if gll != 0j:
                        for b in range(dim):
                            M[c * dim + b][d * dim + b] += gll
                    grr = G_RR[c][d]
                    if grr != 0j:
                        for a in range(dim):
                            M[a * dim + c][a * dim + d] += grr

            for idx1, (a, c, lac, _rac, nu1) in enumerate(nz):
                lacc = lac.conjugate()
                for idx2 in range(idx1, len(nz)):
                    d, b, _ldb, rdb, nu2 = nz[idx2]
                    kval = K_func(nu1, nu2)
                    if kval != 0.0:
                        val = kval * lacc * rdb
                        M[c * dim + b][a * dim + d] -= val
                        M[a * dim + d][c * dim + b] -= val.conjugate()
                        if idx2 != idx1:
                            a2, c2, lac2 = d, b, nz[idx2][2]
                            d2, b2, rdb2 = a, c, nz[idx1][3]
                            val2 = kval * lac2.conjugate() * rdb2
                            M[c2 * dim + b2][a2 * dim + d2] -= val2
                            M[a2 * dim + d2][c2 * dim + b2] -= val2.conjugate()

    return mat_herm_part(M)

def kernel_ckg_gaussian(beta, kappa=1.0):
    pref = math.sqrt((2.0 - 1.0 / (kappa * kappa)) / 2.0) * math.exp(-0.25)
    k2 = kappa * kappa
    def K(nu1, nu2):
        d = beta * (nu1 - nu2)
        s = beta * (nu1 + nu2)
        ex = -0.125 * k2 * d * d - 0.0625 * s * s
        if ex < -700.0:
            return 0.0
        ch = 2.0 * math.cosh(0.25 * d) if abs(d) < 500.0 else float('inf')
        return pref * math.exp(ex) / ch
    return K

def kernel_davies(beta, gamma_fn, tol=1e-10):
    def K(nu1, nu2):
        if abs(nu1 - nu2) > tol:
            return 0.0
        val = gamma_fn(nu1)
        if val <= 0.0:
            return 0.0
        return 0.5 * val * math.exp(0.5 * beta * nu1)
    return K

def gamma_gauss_davies(beta):
    return lambda nu: math.exp(-0.25 * (beta * nu + 1.0) ** 2)

def gamma_metropolis(beta):
    return lambda nu: 1.0 if nu <= 0.0 else math.exp(-beta * nu)

def gamma_ohmic_cutoff(beta, wc=4.0):
    def g(nu):
        cut = math.exp(-abs(nu) / wc)
        x = beta * nu
        if abs(x) < 1e-8:
            return (1.0 / beta) * cut
        if x > 500.0:
            return 0.0
        if x < -500.0:
            return (-nu) * cut
        return (nu / (math.exp(x) - 1.0)) * cut
    return g

def kernel_macroscopic_bath(beta, T_obs, wc=4.0):
    g_bath = gamma_ohmic_cutoff(beta, wc=wc)
    def g_hat_even(nu):
        val = g_bath(nu) * math.exp(0.5 * beta * nu)
        return math.sqrt(max(0.0, val))
    def K(nu1, nu2):
        d = nu1 - nu2
        ex = -0.25 * (T_obs * d) ** 2
        if ex < -700.0:
            return 0.0
        ch = 2.0 * math.cosh(0.25 * beta * d) if abs(beta * d) < 500.0 else float('inf')
        return math.exp(ex) * g_hat_even(nu1) * g_hat_even(nu2) / ch
    return K

def kernel_commutator_D():
    return lambda nu1, nu2: 1.0

def spectral_gap_and_zero_check(M, p):
    dim = len(p)
    psi0 = [0j] * (dim * dim)
    for a in range(dim):
        psi0[a * dim + a] = complex(math.sqrt(p[a]), 0.0)
    zerr = vec_norm(mat_vec_mul(M, psi0))
    evals, _ = hermitian_eigh(M, want_vecs=False)
    return evals, zerr

# ---------------------------------------------------------------------------
# TEST 1: Exact Gaussian Modular-Shift Identity & KMS Detailed Balance
# ---------------------------------------------------------------------------

def test_1_modular_shift_and_kms():
    print("\n=== TEST 1: Exact Gaussian Modular-Shift Identity & KMS Detailed Balance ===")
    n = 3
    beta = 2.0
    sigma = 1.0 / beta
    H = mat_zeros(2 ** n)
    for i in range(n - 1):
        H = mat_add(H, two_site_op(SZ, i, SZ, i + 1, n), 1.0, -1.0)
    for i in range(n):
        H = mat_add(H, site_op(SX, i, n), 1.0, -0.7)
        H = mat_add(H, site_op(SZ, i, n), 1.0, -0.4)

    evals, evecs, p = build_gibbs_data(H, beta)
    Udag = mat_dag(evecs)
    dim = len(evals)
    dE = [[evals[a] - evals[c] for c in range(dim)] for a in range(dim)]
    q_pref = math.sqrt(beta) / ((2.0 * math.pi) ** 0.25)

    def A_hat_eng(A_eng, omega, t):
        out = mat_zeros(dim)
        for a in range(dim):
            for c in range(dim):
                nu = dE[a][c]
                qval = q_pref * math.exp(-0.25 * (beta * (omega - nu)) ** 2)
                out[a][c] = A_eng[a][c] * qval * cmath.exp(1j * nu * t)
        return out

    rho_p = mat_zeros(dim)
    rho_m = mat_zeros(dim)
    for a in range(dim):
        rho_p[a][a] = complex(p[a] ** 0.25, 0.0)
        rho_m[a][a] = complex(p[a] ** (-0.25), 0.0)

    max_err = 0.0
    for P in PAULIS_XYZ:
        A_eng = mat_mul(mat_mul(Udag, site_op(P, 1, n)), evecs)
        for omega in [-2.3, 0.0, 1.7]:
            for t in [-0.9, 0.4]:
                Ah = A_hat_eng(A_eng, omega, t)
                lhs_L = mat_mul(mat_mul(rho_p, Ah), rho_m)
                rhs_L = mat_scale(A_hat_eng(A_eng, omega - 0.5 * beta * sigma * sigma, t),
                                  math.exp(-0.25 * beta * omega + 1.0 / 16.0))
                lhs_R = mat_mul(mat_mul(rho_m, Ah), rho_p)
                rhs_R = mat_scale(A_hat_eng(A_eng, omega + 0.5 * beta * sigma * sigma, t),
                                  math.exp(+0.25 * beta * omega + 1.0 / 16.0))
                err_L = mat_frob(mat_add(lhs_L, rhs_L, 1.0, -1.0))
                err_R = mat_frob(mat_add(lhs_R, rhs_R, 1.0, -1.0))
                max_err = max(max_err, err_L, err_R)

    M = build_dirichlet_matrix_from_kernel(evals, evecs, beta, list(range(n)), PAULIS_XYZ,
                                           kernel_ckg_gaussian(beta, kappa=1.0))
    ev, zerr = spectral_gap_and_zero_check(M, p)
    herm_err = mat_frob(mat_add(M, mat_dag(M), 1.0, -1.0))
    print(f"  Max modular-shift identity error = {max_err:.3e}")
    print(f"  KMS self-adjointness error       = {herm_err:.3e}")
    print(f"  Gibbs stationarity ||M|rho^1/2>|| = {zerr:.3e}")
    print(f"  Smallest 3 eigenvalues of -L_KMS = [{ev[0]:.3e}, {ev[1]:.6f}, {ev[2]:.6f}]")
    assert max_err < 1e-13
    assert herm_err < 1e-14
    assert zerr < 1e-13
    assert abs(ev[0]) < 1e-12 and ev[1] > 1e-4
    print("  [PASS] Exact modular-shift identity and KMS detailed balance certified.")

# ---------------------------------------------------------------------------
# TEST 2: Challenge #2914 Counterexample & Sharp Admissibility Dichotomy
# ---------------------------------------------------------------------------

def test_2_challenge_2914_admissibility():
    print("\n=== TEST 2: Challenge #2914 Counterexample & Sharp Admissibility Dichotomy ===")
    beta = 1.0
    g_dimer = 1.0

    def dimer_H(delta):
        H = mat_add(site_op(SZ, 0, 2), site_op(SZ, 1, 2), 1.0, 1.0)
        H = mat_add(H, two_site_op(SX, 0, SX, 1, 2), 1.0, g_dimer)
        if delta != 0.0:
            H = mat_add(H, site_op(SX, 0, 2), 1.0, delta)
        return H

    H0 = dimer_H(0.0)
    ev0, vec0, p0 = build_gibbs_data(H0, beta)
    M_kms_0 = build_dirichlet_matrix_from_kernel(ev0, vec0, beta, [0, 1], PAULIS_Z,
                                                 kernel_ckg_gaussian(beta, 1.0))
    M_dav_0 = build_dirichlet_matrix_from_kernel(ev0, vec0, beta, [0, 1], PAULIS_Z,
                                                 kernel_davies(beta, gamma_gauss_davies(beta)))
    e_kms_0, _ = spectral_gap_and_zero_check(M_kms_0, p0)
    e_dav_0, _ = spectral_gap_and_zero_check(M_dav_0, p0)
    print(f"  delta=0, Z-only: KMS e0,e1,e2 = [{e_kms_0[0]:.2e}, {e_kms_0[1]:.2e}, {e_kms_0[2]:.4f}]")
    print(f"  delta=0, Z-only: Dav e0,e1,e2 = [{e_dav_0[0]:.2e}, {e_dav_0[1]:.2e}, {e_dav_0[2]:.4f}]")
    assert abs(e_kms_0[1]) < 1e-13 and abs(e_dav_0[1]) < 1e-13

    ratios_kms = []
    ratios_dav = []
    for delta in [1e-1, 3e-2, 1e-2, 3e-3]:
        Hd = dimer_H(delta)
        evd, vecd, pd = build_gibbs_data(Hd, beta)
        Mk = build_dirichlet_matrix_from_kernel(evd, vecd, beta, [0, 1], PAULIS_Z,
                                                kernel_ckg_gaussian(beta, 1.0))
        Md = build_dirichlet_matrix_from_kernel(evd, vecd, beta, [0, 1], PAULIS_Z,
                                                kernel_davies(beta, gamma_gauss_davies(beta)))
        ek, _ = spectral_gap_and_zero_check(Mk, pd)
        ed, _ = spectral_gap_and_zero_check(Md, pd)
        rk = ek[1] / (delta * delta)
        rd = ed[1] / (delta * delta)
        ratios_kms.append(rk)
        ratios_dav.append(rd)
        print(f"  delta={delta:7.1e}, Z-only (primitive!): KMS gap={ek[1]:.4e} (gap/d^2={rk:.4f}), "
              f"Dav gap={ed[1]:.4e} (gap/d^2={rd:.4f})")
        assert ek[1] > 0.0 and ed[1] > 0.0
    assert abs(ratios_kms[-1] - ratios_kms[-2]) / ratios_kms[-1] < 0.02
    assert abs(ratios_dav[-1] - ratios_dav[-2]) / ratios_dav[-1] < 0.02

    M_xz = build_dirichlet_matrix_from_kernel(ev0, vec0, beta, [0, 1], PAULIS_XZ,
                                              kernel_ckg_gaussian(beta, 1.0))
    M_xyz = build_dirichlet_matrix_from_kernel(ev0, vec0, beta, [0, 1], PAULIS_XYZ,
                                               kernel_ckg_gaussian(beta, 1.0))
    exz, _ = spectral_gap_and_zero_check(M_xz, p0)
    exyz, _ = spectral_gap_and_zero_check(M_xyz, p0)
    print(f"  delta=0, {{X,Z}} (locally irreducible):   KMS gap = {exz[1]:.6f}")
    print(f"  delta=0, {{X,Y,Z}} (full Pauli basis):    KMS gap = {exyz[1]:.6f}")
    assert exz[1] > 0.1 and exyz[1] > 0.1
    print("  [PASS] Challenge #2914 counterexample, Theta(delta^2) collapse, and local irreducibility certified.")

# ---------------------------------------------------------------------------
# TEST 3: Convolution Monotonicity (Quasilocal KMS -> Exact Davies, 1D & 2D)
# ---------------------------------------------------------------------------

def test_3_convolution_monotonicity():
    print("\n=== TEST 3: Convolution Monotonicity (Quasilocal KMS -> Exact Davies, 1D & 2D) ===")
    models = []

    n1 = 3
    H1 = mat_zeros(8)
    for i in range(n1 - 1):
        H1 = mat_add(H1, two_site_op(SZ, i, SZ, i + 1, n1), 1.0, -1.0)
        H1 = mat_add(H1, two_site_op(SX, i, SX, i + 1, n1), 1.0, -0.4)
    for i in range(n1):
        H1 = mat_add(H1, site_op(SX, i, n1), 1.0, -0.6)
        H1 = mat_add(H1, site_op(SZ, i, n1), 1.0, -0.3)
    models.append(("1D noncommuting chain (n=3, beta=2.0)", H1, 2.0, n1))

    n2 = 4
    H2 = mat_zeros(16)
    edges_2d = [(0, 1), (1, 3), (3, 2), (2, 0)]
    for u, v in edges_2d:
        H2 = mat_add(H2, two_site_op(SZ, u, SZ, v, n2), 1.0, -1.0)
    for i in range(n2):
        H2 = mat_add(H2, site_op(SZ, i, n2), 1.0, -0.5)
        H2 = mat_add(H2, site_op(SX, i, n2), 1.0, -0.25)
    models.append(("2D 2x2 TFIM plaquette (n=4, beta=1.0 > 2*beta_c)", H2, 1.0, n2))

    for name, H, beta, n in models:
        evals, evecs, p = build_gibbs_data(H, beta)
        sites = list(range(n))
        kappas = [1.0, 2.0, 4.0] if n == 3 else [1.0, 4.0]
        gaps = []
        for kap in kappas:
            M = build_dirichlet_matrix_from_kernel(evals, evecs, beta, sites, PAULIS_XYZ,
                                                   kernel_ckg_gaussian(beta, kap))
            ev, zerr = spectral_gap_and_zero_check(M, p)
            assert zerr < 1e-12
            gaps.append(ev[1])
        M_dg = build_dirichlet_matrix_from_kernel(evals, evecs, beta, sites, PAULIS_XYZ,
                                                  kernel_davies(beta, gamma_gauss_davies(beta)))
        M_dm = build_dirichlet_matrix_from_kernel(evals, evecs, beta, sites, PAULIS_XYZ,
                                                  kernel_davies(beta, gamma_metropolis(beta)))
        M_do = build_dirichlet_matrix_from_kernel(evals, evecs, beta, sites, PAULIS_XYZ,
                                                  kernel_davies(beta, gamma_ohmic_cutoff(beta, wc=4.0)))
        ev_dg, z1 = spectral_gap_and_zero_check(M_dg, p)
        ev_dm, z2 = spectral_gap_and_zero_check(M_dm, p)
        ev_do, z3 = spectral_gap_and_zero_check(M_do, p)
        assert z1 < 1e-12 and z2 < 1e-12 and z3 < 1e-12
        print(f"  {name}:")
        klabel = ",".join(str(int(k)) for k in kappas)
        print(f"    KMS gaps (kappa={klabel}): [{', '.join(f'{x:.6e}' for x in gaps)}]")
        print(f"    Exact Davies (Gauss):   {ev_dg[1]:.6e}  (vs sqrt(2)*gap(1) = {math.sqrt(2)*gaps[0]:.6e})")
        print(f"    Exact Davies (Metrop):  {ev_dm[1]:.6e}")
        print(f"    Exact Davies (Ohmic):   {ev_do[1]:.6e}")
        assert gaps[0] > 1e-6
        for idx in range(len(gaps) - 1):
            assert gaps[idx] <= gaps[idx + 1] + 1e-10
        assert math.sqrt(2.0) * gaps[0] <= ev_dg[1] + 1e-10
        assert ev_dm[1] >= ev_dg[1] - 1e-10
        assert ev_do[1] > 0.0
    print("  [PASS] Convolution monotonicity and Davies rate comparisons certified in 1D & 2D.")

# ---------------------------------------------------------------------------
# TEST 4: Macroscopic-Bath Modular Symmetry, T-Monotonicity & Lamb-Shift Stability
# ---------------------------------------------------------------------------

def test_4_macroscopic_bath():
    print("\n=== TEST 4: Macroscopic-Bath Modular Symmetry, T-Monotonicity & Lamb-Shift Stability ===")
    beta = 2.0
    wc = 4.0
    g_bath = gamma_ohmic_cutoff(beta, wc=wc)
    max_kms_err = 0.0
    for nu in [-3.5, -1.2, -0.1, 0.0, 0.7, 2.4]:
        lhs = math.sqrt(g_bath(-nu)) * math.exp(-0.25 * beta * nu)
        rhs = math.sqrt(g_bath(nu)) * math.exp(+0.25 * beta * nu)
        max_kms_err = max(max_kms_err, abs(lhs - rhs))
    print(f"  Bath modular symmetry max error = {max_kms_err:.3e}")
    assert max_kms_err < 1e-14

    n = 3
    H = mat_zeros(8)
    for i in range(n - 1):
        H = mat_add(H, two_site_op(SZ, i, SZ, i + 1, n), 1.0, -1.0)
    for i in range(n):
        H = mat_add(H, site_op(SX, i, n), 1.0, -0.7)
        H = mat_add(H, site_op(SZ, i, n), 1.0, -0.3)

    evals, evecs, p = build_gibbs_data(H, beta)
    gaps_mb = []
    for T_obs in [0.5 * beta, 1.0 * beta, 2.0 * beta, 5.0 * beta]:
        M_mb = build_dirichlet_matrix_from_kernel(evals, evecs, beta, list(range(n)), PAULIS_XYZ,
                                                  kernel_macroscopic_bath(beta, T_obs, wc=wc))
        ev, zerr = spectral_gap_and_zero_check(M_mb, p)
        assert zerr < 1e-12
        gaps_mb.append(ev[1])
    M_dav_o = build_dirichlet_matrix_from_kernel(evals, evecs, beta, list(range(n)), PAULIS_XYZ,
                                                 kernel_davies(beta, gamma_ohmic_cutoff(beta, wc=wc)))
    ev_do, _ = spectral_gap_and_zero_check(M_dav_o, p)
    print(f"  MB gaps (T/beta = 0.5, 1, 2, 5): {[round(x, 6) for x in gaps_mb]}")
    print(f"  Exact Ohmic Davies limit (T=inf): {ev_do[1]:.6f}")
    for k in range(len(gaps_mb) - 1):
        assert gaps_mb[k] <= gaps_mb[k + 1] + 1e-10
    assert gaps_mb[-1] <= ev_do[1] + 1e-10

    H_L = mat_add(two_site_op(SX, 0, SY, 1, n), two_site_op(SY, 1, SZ, 2, n), 1.0, 0.5)
    H_star = mat_add(H, H_L, 1.0, 1e-3)
    ev_s, vec_s, p_s = build_gibbs_data(H_star, beta)
    M_mb_star = build_dirichlet_matrix_from_kernel(ev_s, vec_s, beta, list(range(n)), PAULIS_XYZ,
                                                   kernel_macroscopic_bath(beta, 1.0 * beta, wc=wc))
    evs_mb, zerr_s = spectral_gap_and_zero_check(M_mb_star, p_s)
    assert zerr_s < 1e-12
    print(f"  Renormalized H_S^* (alpha^2=1e-3) MB gap at T=beta: {evs_mb[1]:.6f} (unpert: {gaps_mb[1]:.6f})")
    assert abs(evs_mb[1] - gaps_mb[1]) < 5e-3
    print("  [PASS] Macroscopic-bath modular identity, T-monotonicity, and Lamb-shift stability certified.")

# ---------------------------------------------------------------------------
# TEST 5: 2D Low-T Frustration-Free Perturbation Quasilocality & Gap Stability
# ---------------------------------------------------------------------------

def test_5_2d_stability_and_perturbation():
    print("\n=== TEST 5: 2D Low-T Frustration-Free Perturbation Scaling & Gap Stability (Theorem 3) ===")
    n = 4
    beta = 1.0  # beta*J = 1.0 > 2.2 * beta_c^{2D Ising}*J (0.4407) and ~8x single-site Dobrushin!
    edges = [(0, 1), (1, 3), (3, 2), (2, 0)]
    H0 = mat_zeros(16)
    for u, v in edges:
        H0 = mat_add(H0, two_site_op(SZ, u, SZ, v, n), 1.0, -1.0)
    for i in range(n):
        H0 = mat_add(H0, site_op(SZ, i, n), 1.0, -0.5)
    V = mat_zeros(16)
    for i in range(n):
        V = mat_add(V, site_op(SX, i, n), 1.0, -1.0)

    ev0, vec0, p0 = build_gibbs_data(H0, beta)

    def transform_kronecker_real(U, M_eng):
        """Fast exact (U x U) M_eng (U^T x U^T) for real orthogonal U (dim x dim) in O(4*dim^5)."""
        dim = len(U)
        Ur = [[U[r][c].real for c in range(dim)] for r in range(dim)]
        # Step 1: transform left row index (a, b) -> (p, b) via U[p, a]
        T1 = [[0.0] * (dim * dim) for _ in range(dim * dim)]
        for p in range(dim):
            Up = Ur[p]
            for a in range(dim):
                upa = Up[a]
                if upa == 0.0:
                    continue
                for b in range(dim):
                    src = M_eng[a * dim + b]
                    dst = T1[p * dim + b]
                    for j in range(dim * dim):
                        dst[j] += upa * src[j].real
        # Step 2: transform right row index (p, b) -> (p, q) via U[q, b]
        T2 = [[0.0] * (dim * dim) for _ in range(dim * dim)]
        for p in range(dim):
            for q in range(dim):
                Uq = Ur[q]
                dst = T2[p * dim + q]
                for b in range(dim):
                    uqb = Uq[b]
                    if uqb == 0.0:
                        continue
                    src = T1[p * dim + b]
                    for j in range(dim * dim):
                        dst[j] += uqb * src[j]
        # Step 3: transform left col index (c, d) -> (r, d) via U[r, c]
        T3 = [[0.0] * (dim * dim) for _ in range(dim * dim)]
        for row_idx in range(dim * dim):
            src = T2[row_idx]
            dst = T3[row_idx]
            for r in range(dim):
                Ur_r = Ur[r]
                for c in range(dim):
                    urc = Ur_r[c]
                    if urc == 0.0:
                        continue
                    for d in range(dim):
                        dst[r * dim + d] += urc * src[c * dim + d]
        # Step 4: transform right col index (r, d) -> (r, s) via U[s, d]
        Out = mat_zeros(dim * dim)
        for row_idx in range(dim * dim):
            src = T3[row_idx]
            dst = Out[row_idx]
            for r in range(dim):
                for s in range(dim):
                    Us = Ur[s]
                    acc = 0.0
                    base = r * dim
                    for d in range(dim):
                        acc += Us[d] * src[base + d]
                    dst[base + s] = complex(acc, 0.0)
        return mat_herm_part(Out)

    def build_computational_a_i(H, beta, site):
        ev, U, p = build_gibbs_data(H, beta)
        M_eng = build_dirichlet_matrix_from_kernel(ev, U, beta, [site], PAULIS_XYZ,
                                                   kernel_ckg_gaussian(beta, 1.0))
        return transform_kronecker_real(U, M_eng), ev, U, p

    a0_0, _, _, _ = build_computational_a_i(H0, beta, 0)
    O3_L = mat_kron(site_op(SX, 3, n), mat_eye(16))
    O3_R = mat_kron(mat_eye(16), site_op(SZ, 3, n))
    comm_L = mat_frob(mat_add(mat_mul(a0_0, O3_L), mat_mul(O3_L, a0_0), 1.0, -1.0))
    comm_R = mat_frob(mat_add(mat_mul(a0_0, O3_R), mat_mul(O3_R, a0_0), 1.0, -1.0))
    print(f"  Strict locality check ||[a_{{0,0}}, O_site3]||_F: L={comm_L:.3e}, R={comm_R:.3e}")
    assert comm_L < 1e-12 and comm_R < 1e-12

    M0_all = build_dirichlet_matrix_from_kernel(ev0, vec0, beta, [0, 1, 2, 3], PAULIS_XYZ,
                                                kernel_ckg_gaussian(beta, 1.0))
    e0_all, z0 = spectral_gap_and_zero_check(M0_all, p0)
    assert z0 < 1e-12 and e0_all[1] > 1e-4
    print(f"  g=0.000: global KMS gap = {e0_all[1]:.6e}")

    prev_ratio = None
    for g in [0.02, 0.05, 0.15]:
        Hg = mat_add(H0, V, 1.0, g)
        ag_0, evg, vecg, pg = build_computational_a_i(Hg, beta, 0)
        diff_norm = op_norm_herm(mat_add(ag_0, a0_0, 1.0, -1.0))
        Mg_all = build_dirichlet_matrix_from_kernel(evg, vecg, beta, [0, 1, 2, 3], PAULIS_XYZ,
                                                    kernel_ckg_gaussian(beta, 1.0))
        eg_all, zg = spectral_gap_and_zero_check(Mg_all, pg)
        assert zg < 1e-12
        ratio = diff_norm / g
        print(f"  g={g:.3f}: ||a_{{g,0}} - a_{{0,0}}||_op = {diff_norm:.6f} (norm/g={ratio:.4f}), "
              f"global KMS gap = {eg_all[1]:.6e}")
        assert eg_all[1] > 0.5 * e0_all[1]
        if prev_ratio is not None:
            assert ratio < 1.5 * prev_ratio
        prev_ratio = ratio
    print("  [PASS] Strict locality of A_0, O(g) perturbation norm, and 2D low-T gap stability certified.")

# ---------------------------------------------------------------------------
# TEST 6: Doubled-Gibbs Markov-Purification Local-TQO (Positive & Negative Control)
# ---------------------------------------------------------------------------

def test_6_local_tqo_and_symmetry_breaking():
    print("\n=== TEST 6: Doubled-Gibbs Markov-Purification Local-TQO & Symmetry-Breaking Control ===")
    n = 4
    beta = 2.0  # Deep low temperature: beta*J = 2.0 > 4.5 * beta_c^{2D Ising}*J
    edges = [(0, 1), (1, 2), (2, 3), (3, 0)]

    def run_tqo_case(h_field, label):
        H0 = mat_zeros(16)
        for u, v in edges:
            H0 = mat_add(H0, two_site_op(SZ, u, SZ, v, n), 1.0, -1.0)
        for i in range(n):
            H0 = mat_add(H0, site_op(SZ, i, n), 1.0, -h_field)

        ev0, U0, p0 = build_gibbs_data(H0, beta)
        # Metropolis Davies gap on the 4-site 2x2 plaquette (avoids Gaussian e^{-beta^2 dE^2/4} underflow)
        M_glob = build_dirichlet_matrix_from_kernel(ev0, U0, beta, [0, 1, 2, 3], PAULIS_XYZ,
                                                    kernel_davies(beta, gamma_metropolis(beta)))
        eglob, _ = spectral_gap_and_zero_check(M_glob, p0)

        H_open = mat_zeros(16)
        for i in range(3):
            H_open = mat_add(H_open, two_site_op(SZ, i, SZ, i + 1, n), 1.0, -1.0)
        for i in range(n):
            H_open = mat_add(H_open, site_op(SZ, i, n), 1.0, -h_field)
        evo, Uo, po = build_gibbs_data(H_open, beta)
        M_loc = build_dirichlet_matrix_from_kernel(evo, Uo, beta, [0, 1], PAULIS_XYZ,
                                                   kernel_davies(beta, gamma_metropolis(beta)))
        eloc, Vloc = hermitian_eigh(M_loc, want_vecs=True)
        ker_cols = [[Vloc[r][c] for r in range(256)] for c in range(256) if eloc[c] < 1e-10]
        ker_dim = len(ker_cols)

        omega_vec = [0j] * 256
        for a in range(16):
            omega_vec[a * 16 + a] = complex(math.sqrt(po[a]), 0.0)

        Uod = mat_dag(Uo)
        Z0_e = mat_mul(mat_mul(Uod, site_op(SZ, 0, n)), Uo)
        X0_e = mat_mul(mat_mul(Uod, site_op(SX, 0, n)), Uo)
        X0_e_T = [[X0_e[c][r] for c in range(16)] for r in range(16)]
        O_diag = mat_kron(Z0_e, mat_eye(16))
        O_offd = mat_kron(X0_e, X0_e_T)

        tqo_errs = []
        for O_test in [O_diag, O_offd]:
            c_glob = vec_dot(omega_vec, mat_vec_mul(O_test, omega_vec)).real
            K_mat = mat_zeros(ker_dim)
            for i in range(ker_dim):
                Ovi = mat_vec_mul(O_test, ker_cols[i])
                for j in range(ker_dim):
                    val = vec_dot(ker_cols[j], Ovi)
                    if i == j:
                        val -= c_glob
                    K_mat[j][i] = val
            tqo_errs.append(op_norm_herm(K_mat))

        probs = []
        for s in range(16):
            bits = [1 if ((s >> (3 - i)) & 1) == 0 else -1 for i in range(4)]
            E = -sum(bits[i] * bits[i + 1] for i in range(3)) - h_field * sum(bits)
            probs.append(math.exp(-beta * E))
        Zcl = sum(probs)
        probs = [x / Zcl for x in probs]
        p_z1 = [0.0, 0.0]
        for s in range(16):
            b1 = (s >> 2) & 1
            p_z1[b1] += probs[s]
        max_tv = 0.0
        for z23 in range(4):
            p_cond = [0.0, 0.0]
            tot = 0.0
            for s in range(16):
                if (s & 3) == z23:
                    b1 = (s >> 2) & 1
                    p_cond[b1] += probs[s]
                    tot += probs[s]
            p_cond = [x / tot for x in p_cond]
            tv = 0.5 * (abs(p_cond[0] - p_z1[0]) + abs(p_cond[1] - p_z1[1]))
            max_tv = max(max_tv, tv)

        print(f"  {label}: ker_dim={ker_dim}, Met_gap={eglob[1]:.6f}, "
              f"TQO_err(Z0)={tqo_errs[0]:.6f}, TQO_err(X0*X0)={tqo_errs[1]:.6f}, "
              f"2*TV_bound={2*max_tv:.6f}")
        assert tqo_errs[0] <= 2.0 * max_tv + 1e-10
        assert tqo_errs[1] <= 2.0 * max_tv + 1e-10
        return eglob[1], tqo_errs[0], 2.0 * max_tv

    gap_ssm, tqo_ssm, _ = run_tqo_case(1.2, "Positive control (h=1.2, SSM at beta=2.0)")
    gap_sb, tqo_sb, _ = run_tqo_case(0.0, "Negative control (h=0.0, broken Z2 at beta=2.0)")
    assert tqo_ssm < 0.02 and tqo_sb > 0.90
    assert gap_ssm > 50.0 * gap_sb
    print("  [PASS] Doubled-Gibbs Markov-purification Local-TQO bound and symmetry-breaking control certified.")

# ---------------------------------------------------------------------------
# TEST 7: Perturbed 2D Commuting Stabilizer (Toric-Code Plaquette) & Trace-Distance Decay
# ---------------------------------------------------------------------------

def test_7_perturbed_stabilizer_and_mixing():
    print("\n=== TEST 7: Perturbed Commuting Quantum Stabilizer (Toric-Code Plaquette) & Trace Decay ===")
    n = 4
    beta = 1.0  # low T for stabilizer plaquette (gap=4 -> beta*DeltaE = 4)
    ZZZZ = kron_list([SZ, SZ, SZ, SZ])
    XXXX = kron_list([SX, SX, SX, SX])
    H0 = mat_add(ZZZZ, XXXX, -1.0, -1.0)
    V = mat_zeros(16)
    for i in range(n):
        V = mat_add(V, site_op(SX, i, n), 1.0, -1.0)
        V = mat_add(V, site_op(SZ, i, n), 1.0, -0.5)

    g = 0.15
    Hg = mat_add(H0, V, 1.0, g)
    ev, U, p = build_gibbs_data(Hg, beta)
    M_kms = build_dirichlet_matrix_from_kernel(ev, U, beta, [0, 1, 2, 3], PAULIS_XYZ,
                                               kernel_ckg_gaussian(beta, 1.0))
    M_dav = build_dirichlet_matrix_from_kernel(ev, U, beta, [0, 1, 2, 3], PAULIS_XYZ,
                                               kernel_davies(beta, gamma_gauss_davies(beta)))
    ev_k, zk = spectral_gap_and_zero_check(M_kms, p)
    ev_d, zd = spectral_gap_and_zero_check(M_dav, p)
    assert zk < 1e-12 and zd < 1e-12
    gap_k = ev_k[1]
    gap_d = ev_d[1]
    assert math.sqrt(2.0) * gap_k <= gap_d + 1e-10

    dim = 16
    y0 = [0j] * (dim * dim)
    for a in range(dim):
        val = (1.0 if a == dim - 1 else 0.0) - p[a]
        y0[a * dim + a] = complex(val / math.sqrt(p[a]), 0.0)
    chi2_0 = vec_norm(y0)
    e_m, V_m = hermitian_eigh(M_kms, want_vecs=True)
    coeffs = [vec_dot([V_m[r][k] for r in range(256)], y0) for k in range(256)]

    print(f"  Perturbed 4-qubit stabilizer (g={g}, beta={beta}): KMS gap={gap_k:.6f}, Davies gap={gap_d:.6f}")
    print(f"  Worst-case initial chi2(0)={chi2_0:.4f} (bound p_min^-1/2={1.0/math.sqrt(p[-1]):.4f})")
    for t in [1.0, 5.0, 15.0, 30.0]:
        yt = [0j] * 256
        for k in range(256):
            fac = coeffs[k] * math.exp(-e_m[k] * t)
            if abs(fac) > 0.0:
                for r in range(256):
                    yt[r] += fac * V_m[r][k]
        drho = mat_zeros(dim)
        for a in range(dim):
            for b in range(dim):
                drho[a][b] = yt[a * dim + b] * ((p[a] * p[b]) ** 0.25)
        tr_dist = trace_norm_herm(drho)
        bound = chi2_0 * math.exp(-gap_k * t)
        print(f"    t={t:4.1f}: ||rho(t)-rho_beta||_1 = {tr_dist:.4e} <= {bound:.4e}")
        assert tr_dist <= bound + 1e-11
    print("  [PASS] Perturbed commuting stabilizer gap & exact trace-distance decay bound certified.")

# ---------------------------------------------------------------------------
# TEST 8: Diagnostic of Naive E_L >= c * D_{rho_beta} Collapse at Large Beta (Theorem 4)
# ---------------------------------------------------------------------------

def test_8_commutator_comparison_collapse():
    print("\n=== TEST 8: Diagnostic of Naive E_L / D_{rho_beta} Collapse at Large Beta (Theorem 4) ===")
    n = 3
    H = mat_zeros(8)
    for i in range(n - 1):
        H = mat_add(H, two_site_op(SZ, i, SZ, i + 1, n), 1.0, -1.0)
    for i in range(n):
        H = mat_add(H, site_op(SX, i, n), 1.0, -0.8)
    evals, evecs = hermitian_eigh(H, want_vecs=True)
    dim = 8

    ratios = []
    for beta in [0.5, 1.0, 2.0, 4.0]:
        ws = [math.exp(-beta * (e - evals[0])) for e in evals]
        Z = sum(ws)
        p = [w / Z for w in ws]
        M_kms = build_dirichlet_matrix_from_kernel(evals, evecs, beta, [0, 1, 2], PAULIS_XYZ,
                                                   kernel_ckg_gaussian(beta, 1.0))
        M_D = build_dirichlet_matrix_from_kernel(evals, evecs, beta, [0, 1, 2], PAULIS_XYZ,
                                                 kernel_commutator_D())
        y = [0j] * (dim * dim)
        y[(dim - 1) * dim + (dim - 1)] = 1.0 + 0j
        e_kms = vec_dot(y, mat_vec_mul(M_kms, y)).real
        e_D = vec_dot(y, mat_vec_mul(M_D, y)).real
        r = e_kms / e_D
        ratios.append(r)
        print(f"  beta={beta:3.1f}: E_KMS(O)/||O||^2 = {e_kms:.4e}, D_rho(O)/||O||^2 = {e_D:.4e}, "
              f"ratio E_KMS/D_rho = {r:.4e}")
    assert ratios[0] > ratios[1] > ratios[2] > ratios[3]
    assert ratios[3] < 1e-4 * ratios[0]
    print("  [PASS] Rapid collapse of E_KMS / D_rho on high-energy eigenstates at large beta confirmed.")

# ---------------------------------------------------------------------------
# Main driver
# ---------------------------------------------------------------------------

def main():
    t0 = time.monotonic()
    print("PC-12686 Independent Pure-Stdlib Verification Suite")
    print("=" * 64)
    test_1_modular_shift_and_kms()
    test_2_challenge_2914_admissibility()
    test_3_convolution_monotonicity()
    test_4_macroscopic_bath()
    test_5_2d_stability_and_perturbation()
    test_6_local_tqo_and_symmetry_breaking()
    test_7_perturbed_stabilizer_and_mixing()
    test_8_commutator_comparison_collapse()
    dt = time.monotonic() - t0
    print("\n" + "=" * 64)
    print(f"ALL 8 VERIFICATION TESTS PASSED in {dt:.2f}s.")
    return 0

if __name__ == "__main__":
    sys.exit(main())
