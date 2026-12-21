"""
Rigorous computer-assisted verification for Physics Commons PC-90410:
Exhaustive spectral branch-point classification of the continuum 3D Bloch-Torrey
operator B_g = -Delta + i g z on the reflecting unit ball in (0, inf) x {Re(lambda) <= 30}.

Stages:
  1. Exact rational Bernstein witnesses (complement energy >= 31.8, |m| >= 4 cutoff)
     and Parity-Isotropy analytic trace bounds.
  2. Exact Sturm-complete Bessel basis, closed-form mpmath.iv matrices, and
     Woodbury Harmonic Oscillator large-g cutoffs (Lemma 2) for m = 0, 1, 2, 3.
  3. Complete adaptive Lyapunov-Schur global covering on (0, g_max(m)] for m = 0..3
     and complex-disk / rank-2 Schur / Cauchy-monotonicity uniqueness in all 7 BP windows.
  4. High-precision (10^-11 box) polynomial-witness continuum certificates in 60-digit
     mpmath.iv for all 7 branch points, including opening coefficients, NMR signal
     double-pole coefficients, cross-sector non-vanishing, and window nesting.
  5. Negative/falsification tests on shifted centers and wrong sectors.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import math
import time
from fractions import Fraction as Q
from itertools import permutations
from math import comb

import mpmath as mp
from mpmath import iv
import numpy as np
from scipy.linalg import cholesky, eig, eigh, schur, solve_continuous_lyapunov, solve_sylvester
from scipy.optimize import brentq
from scipy.special import spherical_jn

EPS_U = 2.0 ** (-53)


# =============================================================================
# Interval helpers (mpmath.iv) and Jeannerod-Rump rigorous float64 linear algebra
# =============================================================================

def iv_lo(x):
    return mp.mpf(x._mpi_[0])


def iv_hi(x):
    return mp.mpf(x._mpi_[1])


def iv_mid(x):
    return mp.mpf("0.5") * (iv_lo(x) + iv_hi(x))


def iv_abs_hi(x):
    return iv_hi(abs(x))


def iv_max_hi(vals):
    """Exact point ivmpf equal to max_k (upper endpoint of vals[k])."""
    best = None
    for v in vals:
        ub = v.b
        if best is None or iv_hi(ub) > iv_hi(best):
            best = ub
    return best


def iv_sym_rad(r_iv):
    """Exact symmetric interval [-r_hi, +r_hi] from a nonnegative ivmpf upper bound."""
    ub = r_iv.b
    assert ub >= 0
    return iv.mpf([-ub, ub])


def float_lo(x):
    """Guaranteed IEEE-754 float64 <= lower endpoint of ivmpf x."""
    v = float(iv_lo(x))
    return math.nextafter(v, -math.inf) if iv.mpf(v) > x.a else v


def float_hi(x):
    """Guaranteed IEEE-754 float64 >= upper endpoint of ivmpf x."""
    v = float(iv_hi(x))
    return math.nextafter(v, math.inf) if iv.mpf(v) < x.b else v


def up(x):
    """Step a finite float64 strictly upward by 1 ulp (outward scalar rounding)."""
    return math.nextafter(float(x), math.inf)


def dn(x):
    """Step a finite float64 strictly downward by 1 ulp (outward scalar rounding)."""
    return math.nextafter(float(x), -math.inf)


def rig_norm_F(A, eA=0.0):
    """Rigorous upper bound on ||A_true||_F given ||A_true - A||_F <= eA."""
    n2 = A.size
    val = float(np.linalg.norm(A.ravel()))
    return up(up(val * up(1.0 + 4.0 * n2 * EPS_U)) + float(eA))


def rig_symmetrize(M, eM=0.0):
    """
    Symmetrize M approximating an exact Hermitian matrix M_true (||M_true - M||_F <= eM).
    Returns (M_sym, eM_sym) where M_sym is strictly Hermitian in float64 and
    ||M_true - M_sym||_F <= eM_sym, accounting for symmetrization rounding error.
    """
    n = M.shape[0]
    M_sym = 0.5 * (M + M.conj().T)
    if np.iscomplexobj(M_sym):
        M_sym[np.diag_indices(n)] = M_sym.diagonal().real
    assert np.array_equal(M_sym, M_sym.conj().T), "Symmetrized matrix is not strictly Hermitian"
    e_sym = up(4.0 * EPS_U * rig_norm_F(M) + n * 1e-300)
    return M_sym, up(float(eM) + e_sym)


def rig_hermitian_eig_bounds(H_hat, eH=0.0):
    """
    Rigorous lower and upper bounds on all eigenvalues of an exact Hermitian matrix
    H_true satisfying ||H_true - H_hat||_F <= eH.
    Symmetrizes H_hat -> H_sym (accounting for symmetrization error e_sym), applies
    outward-rounded Gershgorin to the strictly Hermitian float64 matrix H_sym, and
    combines with Weyl's inequality |lam_k(H_true) - lam_k(H_sym)| <= ||H_true - H_sym||_F.
    """
    n = H_hat.shape[0]
    H_sym, e_tot = rig_symmetrize(H_hat, eH)
    absH = np.abs(H_sym)
    np.fill_diagonal(absH, 0.0)
    row_sums = np.sum(absH, axis=1)
    diag_r = np.diag(H_sym).real
    # Sign-independent outward bound on float64 |z| and row summation errors:
    row_err = (8.0 * (n + 2) * EPS_U) * (np.abs(diag_r) + row_sums) + n * 1e-300
    gersh_hi = up(float(np.max(diag_r + row_sums + row_err)))
    gersh_lo = dn(float(np.min(diag_r - row_sums - row_err)))
    return dn(gersh_lo - e_tot), up(gersh_hi + e_tot)


def rig_matmul(A, B, eA=0.0, eB=0.0):
    """
    Rigorous matrix product error bound using Jeannerod-Rump (2013) order-independent
    rounding bound |fl(AB) - AB| <= k * u * |A||B| (conservatively doubled for real,
    quadrupled for complex).
    Returns (C_hat, err_F) with ||A_true B_true - C_hat||_F <= err_F.
    """
    k = A.shape[1]
    C = A @ B
    is_cplx = np.iscomplexobj(A) or np.iscomplexobj(B)
    if is_cplx:
        absA = np.abs(A.real) + np.abs(A.imag)
        absB = np.abs(B.real) + np.abs(B.imag)
        g = 4.0 * (k + 2) * EPS_U
    else:
        absA = np.abs(A)
        absB = np.abs(B)
        g = 2.0 * (k + 1) * EPS_U
    round_mat = g * (absA @ absB)
    err_round = up(float(np.linalg.norm(round_mat.ravel())) * (1.0 + 1e-6))
    fA = up(float(np.linalg.norm(A.ravel())) * (1.0 + 1e-6))
    fB = up(float(np.linalg.norm(B.ravel())) * (1.0 + 1e-6))
    feA = up(float(np.linalg.norm(eA.ravel())) * (1.0 + 1e-6)) if isinstance(eA, np.ndarray) else float(eA)
    feB = up(float(np.linalg.norm(eB.ravel())) * (1.0 + 1e-6)) if isinstance(eB, np.ndarray) else float(eB)
    err_prop = up(up(feA * fB) + up(fA * feB) + up(feA * feB))
    return C, up(err_round + err_prop)


def rig_norm_2(A, eA=0.0):
    """Rigorous upper bound on ||A_true||_2 via approximate eigendecomposition + symmetrized Weyl/Gershgorin."""
    if A.shape[0] < A.shape[1]:
        A = A.conj().T
    n = A.shape[1]
    M_raw, eM_raw = rig_matmul(A.conj().T, A)
    M, eM = rig_symmetrize(M_raw, eM_raw)
    _, Q = eigh(M)
    QtQ, eQtQ = rig_matmul(Q.conj().T, Q)
    eta = rig_norm_F(np.eye(n) - QtQ, eQtQ)
    assert eta < 0.01, f"Q orthogonality failed: eta={eta}"
    T1, eT1 = rig_matmul(M, Q, eM, 0.0)
    MQ, eMQ = rig_matmul(Q.conj().T, T1, 0.0, eT1)
    _, gersh_hi = rig_hermitian_eig_bounds(MQ, eMQ)
    lam_max = up(max(0.0, gersh_hi) / dn(1.0 - eta))
    return up(up(math.sqrt(lam_max) * (1.0 + 1e-12)) + float(eA))


def rig_cert_pd(M, eM=0.0):
    """
    Rigorous proof that Hermitian M_true (||M_true - M||_F <= eM) is positive definite.
    Returns (ok, eps, C) where (1 - eps) I <= C^H M_true C <= (1 + eps) I.
    """
    n = M.shape[0]
    M_sym, eM_sym = rig_symmetrize(M, eM)
    try:
        R = cholesky(M_sym)
    except np.linalg.LinAlgError:
        return False, 1.0, None
    C = np.linalg.inv(R)
    T1, eT1 = rig_matmul(M_sym, C, eM_sym, 0.0)
    CtMC, eCtMC = rig_matmul(C.conj().T, T1, 0.0, eT1)
    eps = rig_norm_F(np.eye(n) - CtMC, eCtMC)
    return (eps < 0.5), eps, C


def rig_cert_inv(U, V):
    """Certify ||I - V U||_F <= eps_inv < 1e-4 and return rigorous bound on ||U^{-1} - V||_F."""
    n = U.shape[0]
    VU, eVU = rig_matmul(V, U)
    eps_inv = rig_norm_F(np.eye(n) - VU, eVU)
    assert eps_inv < 1e-4, f"Inverse certification failed: eps_inv={eps_inv}"
    err_V = (eps_inv / (1.0 - eps_inv)) * rig_norm_F(V)
    return err_V, eps_inv


# =============================================================================
# Stage 1: Exact rational Bernstein bounds & Parity-Isotropy analytic bounds
# =============================================================================

def iv_sph_j_and_jp(ell, x):
    """Rigorous interval evaluation of j_ell(x) and j_ell'(x) for x > 0."""
    s = iv.sin(x)
    c = iv.cos(x)
    j0 = s / x
    if ell == 0:
        return j0, (x * c - s) / (x * x)
    j1 = (s / x - c) / x
    if ell == 1:
        return j1, j0 - iv.mpf(2) / x * j1
    jm1, jcur = j0, j1
    for k in range(1, ell):
        jm1, jcur = jcur, iv.mpf(2 * k + 1) / x * jcur - jm1
    return jcur, jm1 - iv.mpf(ell + 1) / x * jcur


def rig_bracket_zeros(ell, M_cut):
    """
    Rigorously enclose all Neumann zeros alpha_{ell, k} with alpha^2 < M_cut,
    with Sturm comparison completeness proof and certified lower bound on first omitted zero^2.
    """
    x_max = math.sqrt(M_cut)
    if ell == 0:
        zeros = [iv.mpf(0)]
        n = 1
        while True:
            a = float(n * math.pi + 0.1)
            b = float((n + 1) * math.pi - 0.1)
            x0 = mp.findroot(lambda t: (t * mp.cos(t) - mp.sin(t)) / (t * t), mp.mpf(0.5 * (a + b)))
            rad = mp.mpf("1e-26")
            _, fl = iv_sph_j_and_jp(0, iv.mpf([x0 - rad, x0 - rad]))
            _, fr = iv_sph_j_and_jp(0, iv.mpf([x0 + rad, x0 + rad]))
            assert (fl > 0 and fr < 0) or (fl < 0 and fr > 0)
            z_enc = iv.mpf([x0 - rad, x0 + rad])
            if float(iv_lo(z_enc * z_enc)) >= M_cut:
                return zeros, float(iv_lo(z_enc * z_enc))
            assert float(iv_hi(z_enc * z_enc)) < M_cut
            zeros.append(z_enc)
            n += 1

    zeros = []
    x_start = math.sqrt(ell * (ell + 1.0))
    grid = np.arange(x_start, x_max + 9.0, 0.2)
    jp_roots = []
    for a, b in zip(grid, grid[1:]):
        if spherical_jn(ell, a, True) * spherical_jn(ell, b, True) < 0:
            jp_roots.append(brentq(lambda t: spherical_jn(ell, t, True), a, b, xtol=1e-14))

    j_s, jp_s = iv_sph_j_and_jp(ell, iv.mpf(x_start))
    assert j_s > 0 and jp_s > 0

    def mp_j_jp(l, t):
        s, c = mp.sin(t), mp.cos(t)
        jm1 = s / t
        jcur = (s / t - c) / t
        for q in range(1, l):
            jm1, jcur = jcur, (2 * q + 1) / t * jcur - jm1
        return jcur, jm1 - (l + 1) / t * jcur

    prev_x = x_start
    for k, r_approx in enumerate(jp_roots):
        x0 = mp.findroot(lambda t: mp_j_jp(ell, t)[1], mp.mpf(r_approx))
        rad = mp.mpf("1e-24")
        _, fl = iv_sph_j_and_jp(ell, iv.mpf([x0 - rad, x0 - rad]))
        _, fr = iv_sph_j_and_jp(ell, iv.mpf([x0 + rad, x0 + rad]))
        assert (fl > 0 and fr < 0) or (fl < 0 and fr > 0)
        z_enc = iv.mpf([x0 - rad, x0 + rad])

        j_at_z, _ = iv_sph_j_and_jp(ell, z_enc)
        expected_sign = 1 if (k % 2 == 0) else -1
        assert (j_at_z > 0) if expected_sign > 0 else (j_at_z < 0)

        if k == 0:
            n_sub = max(1, int(math.ceil((float(x0) - x_start) / 2.2)))
            step = (float(x0) - x_start) / n_sub
            assert step < 3.14
            for s_idx in range(1, n_sub):
                jm, _ = iv_sph_j_and_jp(ell, iv.mpf(x_start + s_idx * step))
                assert jm > 0
        else:
            n_sub = max(2, int(math.ceil((float(x0) - prev_x) / 2.2)))
            step = (float(x0) - prev_x) / n_sub
            assert step < 3.14
            signs = [-expected_sign]
            for s_idx in range(1, n_sub):
                xm = prev_x + s_idx * step
                jm, _ = iv_sph_j_and_jp(ell, iv.mpf(xm))
                if jm > 0:
                    signs.append(1)
                elif jm < 0:
                    signs.append(-1)
                else:
                    jm2, _ = iv_sph_j_and_jp(ell, iv.mpf(xm + 1e-4))
                    assert jm2 > 0 or jm2 < 0
                    signs.append(1 if jm2 > 0 else -1)
            signs.append(expected_sign)
            assert sum(1 for i in range(len(signs) - 1) if signs[i] != signs[i + 1]) == 1

        if float(iv_lo(z_enc * z_enc)) >= M_cut:
            return zeros, float(iv_lo(z_enc * z_enc))
        assert float(iv_hi(z_enc * z_enc)) < M_cut
        zeros.append(z_enc)
        prev_x = float(x0)
    raise RuntimeError(f"Did not reach M_cut={M_cut} for ell={ell}")


def stage1_analytic_and_complement():
    print("=== STAGE 1: Rational Bernstein Complement Bounds & Analytic Parity-Isotropy Bounds ===")
    iv.dps = 40
    mp.mp.dps = 40

    # 1a. Exact rational Bernstein witnesses for complement energy >= 31.8:
    #   - ell = 4 Neumann >= 159/5 = 31.8 (extends to all ell >= 4 by monotonicity in ell(ell+1))
    #   - ell = 2 Dirichlet >= 32 (controls ell = 1, 2, 3 orthogonal to r^ell via w = r^ell v')
    for label, ell, L, deg, need_pos_slope in [
        ("Neumann ell>=4", 4, Q(159, 5), 9, True),
        ("Dirichlet ell>=2 (controls ell=1..3 perp r^ell)", 2, Q(32, 1), 9, False),
    ]:
        terms = [Q(1)]
        for j in range(1, deg + 1):
            terms.append(-terms[-1] * L / (2 * j * (2 * ell + 2 * j + 1)))
        ben = [sum(terms[j] * Q(comb(k, j), comb(deg, j)) for j in range(k + 1)) for k in range(deg + 1)]
        slope = sum(a * (ell + 2 * j) for j, a in enumerate(terms))
        assert terms[-1] < 0 and min(ben) > 0
        if need_pos_slope:
            assert slope > 0
        print(f"  [Bernstein] {label}: L={float(L):.2f}, deg={deg}, min_ben={float(min(ben)):.6f} > 0, slope={float(slope):+.6f}")

    # 1b. ell = 0 orthogonal to {1, r^2}: Cauchy-Schwarz projection bound using alpha_{0,1}, alpha_{0,2}
    z0, _ = rig_bracket_zeros(0, 70.0)
    lam01 = z0[1] * z0[1]
    lam02 = z0[2] * z0[2]
    # Exact inner product <phi_{0,1}, r^2> = 2*sqrt(2) / lam01; ||r^2 - <phi_{0,0}, r^2> phi_{0,0}||^2 = 4/175
    ip_sq = iv.mpf(8) / (lam01 * lam01)
    theta = ip_sq / (iv.mpf(4) / iv.mpf(175))
    assert theta < iv.mpf(1)
    lam_perp_0 = lam01 * (iv.mpf(1) - theta) + lam02 * theta
    assert lam_perp_0 > iv.mpf("54.0")
    print(f"  [Projection] ell=0 perp {{1, r^2}}: energy >= {float(iv_lo(lam_perp_0)):.4f} > 31.8")

    # 1c. Analytic Parity-Isotropy trace bounds (zero computer search!):
    z1, _ = rig_bracket_zeros(1, 40.0)
    z2, _ = rig_bracket_zeros(2, 20.0)
    z3, _ = rig_bracket_zeros(3, 30.0)
    z4, _ = rig_bracket_zeros(4, 40.0)
    l10, l11 = z1[0] * z1[0], z1[1] * z1[1]
    l20 = z2[0] * z2[0]
    l30 = z3[0] * z3[0]
    l40 = z4[0] * z4[0]
    assert l40 > iv.mpf("31.88")

    b_real_any = l10 / iv.mpf(2)
    b_real_ne2 = (l10 + l20) / iv.mpf(3)
    b_nr_any = (l20 + l10 + l30) / iv.mpf(4)
    b_nr_ne2_m0 = (l20 + lam01 + l10 + l30 + l11) / iv.mpf(6)
    b_nr_m1 = (l10 + l30 + l20 + l40) / iv.mpf(4)
    assert b_real_any > iv.mpf("2.1664")
    assert b_real_ne2 > iv.mpf("5.1675")
    assert b_nr_any > iv.mpf("8.9698")
    assert b_nr_ne2_m0 > iv.mpf("15.2263")
    assert b_nr_m1 > iv.mpf("16.9412")
    print(f"  [Parity-Isotropy Analytic] Real no-BP >= {float(iv_lo(b_real_any)):.6f} (vs 2), "
          f"Real no-ord!=2 >= {float(iv_lo(b_real_ne2)):.6f} (vs 5)")
    print(f"  [Parity-Isotropy Analytic] Nonreal no-BP >= {float(iv_lo(b_nr_any)):.6f} (vs 8.75), "
          f"Nonreal no-ord!=2 >= {float(iv_lo(b_nr_ne2_m0)):.6f} (vs 12.5; m>=1 >= {float(iv_lo(b_nr_m1)):.6f})")
    print(f"  [Sector Cutoff] |m| >= 4: lowest Neumann eigenvalue >= {float(iv_lo(l40)):.6f} > 30\n")


# =============================================================================
# Stage 2: Exact Bessel basis + Lemma 2 (Woodbury Harmonic Oscillator cutoffs)
# =============================================================================

def build_rigorous_matrices(m, M_cut):
    """Build A_PP, Z1, Z2 via exact closed-form formulas in mpmath.iv and certify Delta_Z <= D_up^T D_up."""
    iv.dps = 35
    mp.mp.dps = 35
    t0 = time.time()
    by_ell = {}
    ell = m
    min_omitted = 1e18
    while ell * (ell + 1) < M_cut:
        zs, first_out = rig_bracket_zeros(ell, M_cut)
        min_omitted = min(min_omitted, first_out)
        if zs:
            by_ell[ell] = zs
        ell += 1
    assert min_omitted >= M_cut

    ls = sorted(by_ell.keys())
    offset = {}
    cur = 0
    for l in ls:
        offset[l] = cur
        cur += len(by_ell[l])
    N = cur

    c_norms = {}
    for l in ls:
        cn = []
        for a in by_ell[l]:
            if a == 0:
                cn.append(iv.sqrt(iv.mpf(3)))
            else:
                a2 = a * a
                cn.append(iv.sqrt(iv.mpf(2) * a2 / (a2 - iv.mpf(l * (l + 1)))))
        c_norms[l] = cn

    def ang_iv(l):
        return iv.sqrt(iv.mpf((l + 1) ** 2 - m * m) / iv.mpf((2 * l + 1) * (2 * l + 3)))

    d_mid = np.zeros(N)
    d_err = np.zeros(N)
    Z1_mid = np.zeros((N, N))
    Z1_err = np.zeros((N, N))
    Z2_mid = np.zeros((N, N))
    Z2_err = np.zeros((N, N))

    def store(M_mid, M_err, i, j, val_iv):
        lo, hi = float_lo(val_iv), float_hi(val_iv)
        mid = 0.5 * (lo + hi)
        rad = up(max(abs(hi - mid), abs(mid - lo)) + 4.0 * EPS_U * max(abs(lo), abs(hi)) + 1e-300)
        M_mid[i, j] = mid
        M_err[i, j] = rad

    for l in ls:
        zs = by_ell[l]
        cns = c_norms[l]
        o0 = offset[l]
        al = ang_iv(l)
        alm1 = ang_iv(l - 1) if l > m else iv.mpf(0)
        c0 = al * al + alm1 * alm1
        for i, a in enumerate(zs):
            a2 = a * a
            lo, hi = float_lo(a2), float_hi(a2)
            mid = 0.5 * (lo + hi)
            d_mid[o0 + i] = mid
            d_err[o0 + i] = up(max(abs(hi - mid), abs(mid - lo)) + 4.0 * EPS_U * max(abs(lo), abs(hi)) + 1e-300)
            for j, b in enumerate(zs):
                if i == j:
                    if a == 0:
                        val = c0 * iv.mpf(3) / iv.mpf(5)
                    else:
                        a4 = a2 * a2
                        num = (2 * a4 + 2 * a2 * l * (l + 1) - a2
                               - 4 * l ** 4 - 8 * l ** 3 - l ** 2 + 3 * l)
                        val = c0 * (cns[i] * cns[i]) * num / (iv.mpf(12) * a4)
                else:
                    b2 = b * b
                    diff = a2 - b2
                    assert not (iv.mpf(0) in diff)
                    val = c0 * cns[i] * cns[j] * iv.mpf(2) * (a2 + b2 - 2 * l * l - 2 * l) / (diff * diff)
                store(Z2_mid, Z2_err, o0 + i, o0 + j, val)
        if l + 1 in by_ell:
            zs1, cns1, o1 = by_ell[l + 1], c_norms[l + 1], offset[l + 1]
            for i, a in enumerate(zs):
                a2 = a * a
                for j, b in enumerate(zs1):
                    b2 = b * b
                    diff = a2 - b2
                    assert not (iv.mpf(0) in diff)
                    val = al * cns[i] * cns1[j] * (a2 + b2 - 2 * l * l - 4 * l) / (diff * diff)
                    store(Z1_mid, Z1_err, o0 + i, o1 + j, val)
                    store(Z1_mid, Z1_err, o1 + j, o0 + i, val)
        if l + 2 in by_ell:
            zs2, cns2, o2 = by_ell[l + 2], c_norms[l + 2], offset[l + 2]
            c2 = al * ang_iv(l + 1)
            for i, a in enumerate(zs):
                a2 = a * a
                a4 = a2 * a2
                for j, b in enumerate(zs2):
                    b2 = b * b
                    b4 = b2 * b2
                    diff = a2 - b2
                    assert not (iv.mpf(0) in diff)
                    num = (a4 - 2 * a2 * l * l - 10 * a2 * l - 12 * a2
                           - b4 + 2 * b2 * l * l + 2 * b2 * l
                           + 8 * l ** 3 + 36 * l ** 2 + 36 * l)
                    val = c2 * cns[i] * cns2[j] * iv.mpf(2) * num / (diff * diff * diff)
                    store(Z2_mid, Z2_err, o0 + i, o2 + j, val)
                    store(Z2_mid, Z2_err, o2 + j, o0 + i, val)

    ed = rig_norm_F(d_err)
    eZ1 = rig_norm_F(Z1_err)
    eZ2 = rig_norm_F(Z2_err)
    Z1sq, eZ1sq = rig_matmul(Z1_mid, Z1_mid, eZ1, eZ1)
    Delta_raw = Z2_mid - Z1sq
    eDelta_raw = up(eZ2 + eZ1sq + 4.0 * EPS_U * (rig_norm_F(Z2_mid) + rig_norm_F(Z1sq)) + N * 1e-300)
    Delta_mid, eDelta = rig_symmetrize(Delta_raw, eDelta_raw)

    wd, vd = eigh(Delta_mid)
    pad = max(1e-10, 50.0 * eDelta)
    D_up = (vd * np.sqrt(np.maximum(wd, 0.0) + pad)) @ vd.T
    DtD, eDtD = rig_matmul(D_up.T, D_up)
    diff_D_raw = DtD - Delta_mid
    e_diff_raw = up(eDtD + eDelta + 4.0 * EPS_U * (rig_norm_F(DtD) + rig_norm_F(Delta_mid)) + N * 1e-300)
    diff_D, e_diff_D = rig_symmetrize(diff_D_raw, e_diff_raw)
    VtV, eVtV = rig_matmul(vd.T, vd)
    eta_v = rig_norm_F(np.eye(N) - VtV, eVtV)
    assert eta_v < 1e-6
    T1d, eT1d = rig_matmul(diff_D, vd, e_diff_D, 0.0)
    M_D, eM_D = rig_matmul(vd.T, T1d, 0.0, eT1d)
    lam_min_D, _ = rig_hermitian_eig_bounds(M_D, eM_D)
    assert lam_min_D > 0, f"Delta_Z <= D_up^T D_up failed: lam_min_D={lam_min_D}"
    print(f"  [Basis m={m}] M_cut={M_cut:.0f}, N={N}, min_omitted={min_omitted:.3f}, "
          f"eZ1={eZ1:.2e}, eDelta={eDelta:.2e} ({time.time()-t0:.2f}s)")
    return d_mid, ed, Z1_mid, eZ1, Delta_mid, eDelta, D_up


def certify_ho_cutoff(m, M_cut, d, ed, Z1, eZ1, Delta, eDelta, re_cut, omega, mu_target, n_zb):
    """Rigorous proof of Lemma 2 via exact Woodbury Harmonic Oscillator lower bound."""
    t0 = time.time()
    N = len(d)
    I = np.eye(N)
    alpha = up((omega ** 2) / dn(M_cut - mu_target))
    B_mat = I + alpha * (Delta + eDelta * I)
    eB = up(alpha * eDelta + 8.0 * EPS_U * rig_norm_F(B_mat) + N * 1e-300)
    wb, vb = eigh(B_mat)
    K_half = (vb * ((1.0 - 1e-5) / np.sqrt(wb))) @ vb.T
    T1, eT1 = rig_matmul(B_mat, K_half.T, eB, 0.0)
    KBK, eKBK = rig_matmul(K_half, T1, 0.0, eT1)
    ok_K, eps_K, _ = rig_cert_pd(I - KBK, eKBK)
    assert ok_K, f"K_lo cert failed: eps_K={eps_K}"

    # Slightly enlarge h so subintervals [zb0 - h, zb0 + h] strictly overlap across [0, 1].
    h = up((0.5 / n_zb) * (1.0 + 1e-12))
    eta = 0.015
    shift = up((1.0 / eta - 1.0) * ((omega * h) ** 2))
    for j in range(n_zb):
        zb0 = (j + 0.5) / n_zb
        W0 = omega * (Z1 - zb0 * I)
        eW0 = up(omega * (eZ1 + 4.0 * EPS_U * (rig_norm_F(Z1) + math.sqrt(N))))
        KW, eKW = rig_matmul(K_half, W0, 0.0, eW0)
        WtKW, eWtKW = rig_matmul(KW.T, KW, eKW, eKW)
        M_test = np.diag(d) - (mu_target + shift) * I + (1.0 - eta) * WtKW
        eM = up(ed + (1.0 - eta) * eWtKW + 8.0 * EPS_U * rig_norm_F(M_test) + N * 1e-300)
        ok, _, _ = rig_cert_pd(M_test, eM)
        assert ok, f"HO PD failed at m={m}, zb0={zb0}"
    g_max = up((omega ** 2) / dn(2.0 * math.sqrt(dn(mu_target - re_cut))))
    print(f"  [Lemma 2 m={m}] omega={omega:.0f}, mu>={mu_target:.1f} on all zb in [-1,1] ({n_zb} boxes) "
          f"==> EMPTY Re<={re_cut:.0f} for ALL g > {g_max:.3f} ({time.time()-t0:.2f}s)")
    return g_max


# =============================================================================
# Stage 3: Adaptive Lyapunov-Schur Global Covering & BP Window Uniqueness
# =============================================================================

def cert_simple_step(d, ed, Z1, eZ1, D_up, M_cut, g0, re_cut=30.0, max_delta=15.0):
    """Certify zero branch points in [g0 - delta, g0 + delta] x {Re(lambda) <= re_cut}."""
    N = len(d)
    B = np.diag(d).astype(complex) + 1j * g0 * Z1
    eB = ed + abs(g0) * eZ1 + 4.0 * EPS_U * rig_norm_F(B)

    T0, _ = schur(B, output="complex")
    eigs0 = np.diag(T0)
    if np.all(eigs0.real > re_cut + 0.15):
        split_thr = re_cut + 0.05
    else:
        in_band = np.sort(eigs0.real[(eigs0.real > re_cut + 0.05) & (eigs0.real < re_cut + 1.2)])
        if len(in_band) == 0:
            split_thr = re_cut + 0.5
        else:
            pts = np.concatenate([[re_cut + 0.05], in_band, [re_cut + 1.2]])
            idx_best = int(np.argmax(np.diff(pts)))
            split_thr = 0.5 * (pts[idx_best] + pts[idx_best + 1])

    T, Q, K = schur(B, output="complex", sort=lambda x: x.real <= split_thr)
    T11, T12, T22 = T[:K, :K], T[:K, K:], T[K:, K:]

    if K > 0:
        X = solve_sylvester(T11, -T22, -T12)
        U1 = Q[:, :K]
        U2 = Q[:, K:] + Q[:, :K] @ X
        vals1, V1 = eig(T11)
        U1 = U1 @ V1
        U1 = U1 / np.linalg.norm(U1, axis=0)
        r_vec = np.zeros(K)
        for i in range(K):
            ds = [abs(vals1[i] - vals1[j]) for j in range(K) if j != i]
            r_vec[i] = min(0.44 * min(ds) if ds else 1.5, 1.5)
        min_re_high = float(np.min(np.diag(T22).real))
        for i in range(K):
            if vals1[i].real + r_vec[i] > min_re_high - 0.5:
                r_vec[i] = max(1e-4, min(r_vec[i], 0.5 * (min_re_high - 0.3 - vals1[i].real)))
        lam_eff = max(re_cut, float(np.max(vals1.real + r_vec)) + 1e-6)
    else:
        vals1 = np.array([], dtype=complex)
        r_vec = np.array([])
        U1 = np.zeros((N, 0), dtype=complex)
        U2 = Q
        min_re_high = float(np.min(np.diag(T22).real))
        lam_eff = re_cut

    if lam_eff >= min_re_high - 0.1:
        return 0.0, K, lam_eff, 999.0

    diag_gap = np.diag(T22).real - lam_eff
    W_rhs = np.diag(2.0 * diag_gap)
    A_lyap = -(T22 - lam_eff * np.eye(N - K)).conj().T
    G = solve_continuous_lyapunov(A_lyap, -W_rhs)
    G = 0.5 * (G + G.conj().T)
    R = cholesky(G)
    Rinv = np.linalg.inv(R)
    U = np.hstack([U1, U2 @ Rinv])
    V = np.linalg.inv(U)
    err_V, _ = rig_cert_inv(U, V)

    BU, eBU = rig_matmul(B, U, eB, 0.0)
    M_full, eM_full = rig_matmul(V, BU, err_V, eBU)
    H_high = M_full[K:, K:].copy()
    D0 = np.zeros((N, N), dtype=complex)
    if K > 0:
        D0[:K, :K] = np.diag(vals1)
    D0[K:, K:] = H_high
    E_hat = M_full - D0
    eE = eM_full

    S_mat = 0.5 * ((H_high - lam_eff * np.eye(N - K)) + (H_high - lam_eff * np.eye(N - K)).conj().T)
    eS = 4.0 * EPS_U * rig_norm_F(H_high)
    ok_S, eps_S, C_S = rig_cert_pd(S_mat, eS)
    if not ok_S:
        return 0.0, K, lam_eff, 999.0

    L_R = np.zeros((N, N), dtype=complex)
    if K > 0:
        L_R[:K, :K] = np.diag(1.0 / np.sqrt(r_vec))
    L_R[K:, K:] = C_S
    L_L = L_R.conj().T
    inv_factor = 1.0 / (1.0 - eps_S)

    for i in range(K):
        for j in range(i + 1, K):
            assert abs(vals1[i] - vals1[j]) > (r_vec[i] + r_vec[j]) * (1.0 + 1e-9)

    EL, eEL = rig_matmul(E_hat, L_R, eE, 0.0)
    LEL, eLEL = rig_matmul(L_L, EL, 0.0, eEL)
    norm_E_sc = rig_norm_F(LEL, eLEL)

    ZU, eZU = rig_matmul(Z1, U, eZ1, 0.0)
    VZU, eVZU = rig_matmul(V, ZU, err_V, eZU)
    VZUL, eVZUL = rig_matmul(VZU, L_R, eVZU, 0.0)
    LVZUL, eLVZUL = rig_matmul(L_L, VZUL, 0.0, eVZUL)
    norm_Z_sc = rig_norm_2(LVZUL, eLVZUL)

    VDt, eVDt = rig_matmul(V, D_up.T, err_V, 0.0)
    LVDt, eLVDt = rig_matmul(L_L, VDt, 0.0, eVDt)
    n_left = rig_norm_2(LVDt, eLVDt)

    DU, eDU = rig_matmul(D_up, U)
    DUL, eDUL = rig_matmul(DU, L_R, eDU, 0.0)
    n_right = rig_norm_2(DUL, eDUL)

    tail_coeff = up(up(n_left * n_right) / dn(M_cut - lam_eff))
    target = dn(0.92 / inv_factor)
    if norm_E_sc + (g0 ** 2) * tail_coeff >= target:
        return 0.0, K, lam_eff, inv_factor * (norm_E_sc + (g0 ** 2) * tail_coeff)

    a_q = tail_coeff
    b_q = norm_Z_sc + 2.0 * g0 * tail_coeff
    c_q = norm_E_sc + (g0 ** 2) * tail_coeff - target
    delta = (-b_q + math.sqrt(b_q * b_q - 4.0 * a_q * c_q)) / (2.0 * a_q) if a_q > 1e-18 else -c_q / b_q
    delta = min(delta * 0.98, max_delta)
    g_plus_d = up(g0 + delta)
    rho = up(up(inv_factor) * up(up(norm_E_sc + up(delta * norm_Z_sc)) + up(up(g_plus_d * g_plus_d) * tail_coeff)))
    assert rho < 0.95
    return delta, K, lam_eff, rho


def cert_bp_window(d, ed, Z1, eZ1, D_up, M_cut, g_star, lam_star, R_pair, delta_C, delta_star, re_cut=30.0):
    """
    Rigorous proof that inside [g_star - delta_star, g_star + delta_star] x {Re(lambda) <= re_cut}:
      - all eigenvalues outside D(lam_star, R_pair) are simple (no other branch points);
      - inside D(lam_star, R_pair) there are exactly 2 continuum eigenvalues for all |g - g_star| <= delta_C;
      - the continuum discriminant Delta(g) changes sign and is strictly monotone on [g_star - delta_star, g_star + delta_star],
        hence has a unique simple zero (square-root branch point b_m = 2).
    """
    N = len(d)
    B = np.diag(d).astype(complex) + 1j * g_star * Z1
    eB = ed + abs(g_star) * eZ1 + 4.0 * EPS_U * rig_norm_F(B)

    T0, _ = schur(B, output="complex")
    eigs0 = np.diag(T0)
    split_thr = re_cut + 2.5
    while np.any((eigs0.real > split_thr - 0.5) & (eigs0.real <= split_thr + 1.0)):
        split_thr += 1.0
    T, Q, K = schur(B, output="complex", sort=lambda x: x.real <= split_thr)
    T11, T12, T22 = T[:K, :K], T[:K, K:], T[K:, K:]
    X = solve_sylvester(T11, -T22, -T12)
    U1_raw = Q[:, :K]
    U2 = Q[:, K:] + Q[:, :K] @ X

    T11_s, Q11_s, s2 = schur(T11, output="complex", sort=lambda x: abs(x - lam_star) < 0.6 * R_pair)
    assert s2 == 2
    P2, P12, P_rest = T11_s[:2, :2], T11_s[:2, 2:], T11_s[2:, 2:]
    if K > 2:
        X11 = solve_sylvester(P2, -P_rest, -P12)
        U_pair = U1_raw @ Q11_s[:, :2]
        U_rest = U1_raw @ (Q11_s[:, 2:] + Q11_s[:, :2] @ X11)
        vals_rest, V_rest = eig(P_rest)
        U_rest = U_rest @ V_rest
        U_rest = U_rest / np.linalg.norm(U_rest, axis=0)
    else:
        U_pair = U1_raw @ Q11_s
        U_rest = np.zeros((N, 0), dtype=complex)
        vals_rest = np.array([], dtype=complex)

    b_off = abs(P2[0, 1])
    best_z = 1e9
    best_data = None
    for mult in [0.25, 0.5, 1.0, 2.0, 4.0]:
        s_bal = min(1.0, mult * R_pair / max(b_off, 1e-12)) if b_off > 1e-12 else 1.0
        S2 = np.diag([1.0, s_bal])
        S2_inv = np.diag([1.0, 1.0 / s_bal])
        P2_bal = S2_inv @ P2 @ S2
        U_pair_try = U_pair @ S2
        d0 = max(abs(P2_bal[0, 0] - lam_star), abs(P2_bal[1, 1] - lam_star))
        if d0 >= 0.6 * R_pair:
            continue
        gap_pair = R_pair - d0
        r_eff_pair = 1.0 / (1.0 / gap_pair + abs(P2_bal[0, 1]) / (gap_pair ** 2))
        U_try = np.hstack([U_pair_try, U_rest, U2])
        V_try = np.linalg.inv(U_try)
        z_est = np.linalg.norm(V_try[:2, :] @ Z1 @ U_try[:, :2], 2) / r_eff_pair
        if z_est < best_z:
            best_z = z_est
            best_data = (P2_bal, U_pair_try, r_eff_pair)
    P2_bal, U_pair, r_eff_pair = best_data

    r_rest = np.zeros(K - 2)
    for i in range(K - 2):
        ds = [abs(vals_rest[i] - lam_star) - R_pair]
        ds += [abs(vals_rest[i] - vals_rest[j]) * 0.44 for j in range(K - 2) if j != i]
        r_rest[i] = min(max(1e-4, 0.85 * min(ds)), 1.5)

    min_re_high = float(np.min(np.diag(T22).real))
    max_disk_re = lam_star + R_pair
    if K > 2:
        for i in range(K - 2):
            if vals_rest[i].real + r_rest[i] > min_re_high - 0.5:
                r_rest[i] = max(1e-4, 0.5 * (min_re_high - 0.3 - vals_rest[i].real))
        max_disk_re = max(max_disk_re, float(np.max(vals_rest.real + r_rest)))
    lam_eff = max(re_cut, max_disk_re + 1e-6)
    assert lam_eff < min_re_high - 0.1

    diag_gap = np.diag(T22).real - lam_eff
    W_rhs = np.diag(2.0 * diag_gap)
    A_lyap = -(T22 - lam_eff * np.eye(N - K)).conj().T
    G = solve_continuous_lyapunov(A_lyap, -W_rhs)
    G = 0.5 * (G + G.conj().T)
    R = cholesky(G)
    U = np.hstack([U_pair, U_rest, U2 @ np.linalg.inv(R)])
    V = np.linalg.inv(U)
    err_V, _ = rig_cert_inv(U, V)

    BU, eBU = rig_matmul(B, U, eB, 0.0)
    M_full, eM_full = rig_matmul(V, BU, err_V, eBU)
    H_high = M_full[K:, K:].copy()
    D0 = np.zeros((N, N), dtype=complex)
    D0[:2, :2] = P2_bal
    if K > 2:
        D0[2:K, 2:K] = np.diag(vals_rest)
    D0[K:, K:] = H_high
    E_hat = M_full - D0
    eE = eM_full

    S_mat = 0.5 * ((H_high - lam_eff * np.eye(N - K)) + (H_high - lam_eff * np.eye(N - K)).conj().T)
    eS = 4.0 * EPS_U * rig_norm_F(H_high)
    ok_S, eps_S, C_S = rig_cert_pd(S_mat, eS)
    assert ok_S

    L_R = np.zeros((N, N), dtype=complex)
    L_R[:2, :2] = np.eye(2) / math.sqrt(r_eff_pair)
    if K > 2:
        L_R[2:K, 2:K] = np.diag(1.0 / np.sqrt(r_rest))
    L_R[K:, K:] = C_S
    L_L = L_R.conj().T
    inv_factor = 1.0 / (1.0 - eps_S)

    for i in range(K - 2):
        assert abs(vals_rest[i] - lam_star) > (R_pair + r_rest[i]) * (1.0 + 1e-9)
        for j in range(i + 1, K - 2):
            assert abs(vals_rest[i] - vals_rest[j]) > (r_rest[i] + r_rest[j]) * (1.0 + 1e-9)

    EL, eEL = rig_matmul(E_hat, L_R, eE, 0.0)
    LEL, eLEL = rig_matmul(L_L, EL, 0.0, eEL)
    norm_E_sc = rig_norm_F(LEL, eLEL)

    ZU, eZU = rig_matmul(Z1, U, eZ1, 0.0)
    VZU, eVZU = rig_matmul(V, ZU, err_V, eZU)
    VZUL, eVZUL = rig_matmul(VZU, L_R, eVZU, 0.0)
    LVZUL, eLVZUL = rig_matmul(L_L, VZUL, 0.0, eVZUL)
    norm_Z_sc = rig_norm_2(LVZUL, eLVZUL)

    VDt, eVDt = rig_matmul(V, D_up.T, err_V, 0.0)
    LVDt, eLVDt = rig_matmul(L_L, VDt, 0.0, eVDt)
    n_left_2 = rig_norm_2(LVDt, eLVDt)

    DU, eDU = rig_matmul(D_up, U)
    DUL, eDUL = rig_matmul(DU, L_R, eDU, 0.0)
    n_right_2 = rig_norm_2(DUL, eDUL)

    n_Dup = rig_norm_2(D_up)

    gL_bp = g_star - delta_star
    gR_bp = g_star + delta_star
    delta_star_eff = up(max(abs(g_star - gL_bp), abs(gR_bp - g_star)))
    width_hi = up(gR_bp - gL_bp)
    assert delta_star_eff < delta_C

    g_hi = up(g_star + delta_C)
    denom_Q = dn(M_cut - lam_eff - delta_C)
    assert denom_Q > 0
    rho_in = up(up(inv_factor) * up(norm_E_sc + up(delta_C * norm_Z_sc)))
    tail_2 = up(up(inv_factor) * up(up(up(g_hi * g_hi) / denom_Q) * up(n_left_2 * n_right_2)))
    rho_tot = up(rho_in + tail_2)
    assert rho_tot < 0.95, f"Complex disk cert failed at g*={g_star}: rho_tot={rho_tot}"

    # Precompute resolvent norm factor on dD(lam_star, R_pair) for real g in [gL_bp, gR_bp]
    rho_in_real = up(up(inv_factor) * up(norm_E_sc + up(delta_star_eff * norm_Z_sc)))
    g_real_hi = up(g_star + delta_star_eff)
    tail_2_real = up(up(inv_factor) * up(up(up(g_real_hi * g_real_hi) / dn(M_cut - lam_eff)) * up(n_left_2 * n_right_2)))
    rho_tot_real = up(rho_in_real + tail_2_real)
    assert rho_tot_real < 0.95
    ULR, eULR = rig_matmul(U, L_R)
    LLV, eLLV = rig_matmul(L_L, V, 0.0, err_V)
    uv_prod = up(rig_norm_2(ULR, eULR) * rig_norm_2(LLV, eLLV))
    res_Bg_bnd = up(uv_prod * up(inv_factor / dn(1.0 - rho_in_real)))
    res_S_bnd = up(uv_prod * up(inv_factor / dn(1.0 - rho_tot_real)))

    def rig_Delta_cont(g_eval):
        Bg = np.diag(d).astype(complex) + 1j * g_eval * Z1
        Tg, Qg, s_g = schur(Bg, output="complex", sort=lambda x: abs(x - lam_star) < R_pair)
        assert s_g == 2
        T11g, T12g, T22g = Tg[:2, :2], Tg[:2, 2:], Tg[2:, 2:]
        Xg = solve_sylvester(T11g, -T22g, -T12g)
        U2g = Qg[:, :2]
        Ug = np.hstack([U2g, Qg[:, 2:] + U2g @ Xg])
        Vg = np.linalg.inv(Ug)
        V2g = Vg[:2, :]

        V2U2, eV2U2 = rig_matmul(V2g, U2g)
        eps_id2 = rig_norm_F(np.eye(2) - V2U2, eV2U2)
        assert eps_id2 < 1e-8
        q_id2 = up(eps_id2 / dn(1.0 - eps_id2))
        nU2 = rig_norm_2(U2g)
        nV2 = rig_norm_2(V2g)
        err_V2_ex = up(q_id2 * nV2)
        nV2_ex = up(nV2 + err_V2_ex)

        # Exact right residual R_r = B_P U2 - U2 T11g
        dU2 = d[:, None] * U2g
        ZU2, eZU2 = rig_matmul(Z1, U2g, eZ1, 0.0)
        BU2 = dU2 + 1j * g_eval * ZU2
        eBU2 = up(ed * rig_norm_F(U2g) + 4.0 * EPS_U * rig_norm_F(dU2) + abs(g_eval) * eZU2 + 4.0 * EPS_U * rig_norm_F(BU2))
        U2M, eU2M = rig_matmul(U2g, T11g)
        R_r = BU2 - U2M
        norm_Rr = rig_norm_F(R_r, up(eBU2 + eU2M + 4.0 * EPS_U * rig_norm_F(R_r)))

        # Exact left residual R_l_ex = (I + Delta2) V2g B_P - T11g (I + Delta2) V2g
        #   = (V2g B_P - T11g V2g) + Delta2 (V2g B_P) - T11g Delta2 V2g,
        # where ||Delta2||_2 <= q_id2 = eps_id2 / (1 - eps_id2), so
        #   ||T11g Delta2 V2g||_F <= q_id2 * ||T11g||_2 * ||V2g||_F.
        V2d = V2g * d[None, :]
        V2Z, eV2Z = rig_matmul(V2g, Z1, 0.0, eZ1)
        V2B = V2d + 1j * g_eval * V2Z
        eV2B = up(ed * rig_norm_F(V2g) + 4.0 * EPS_U * rig_norm_F(V2d) + abs(g_eval) * eV2Z + 4.0 * EPS_U * rig_norm_F(V2B))
        MV2, eMV2 = rig_matmul(T11g, V2g)
        R_l = V2B - MV2
        norm_Rl = rig_norm_F(R_l, up(eV2B + eMV2 + 4.0 * EPS_U * rig_norm_F(R_l)))
        n_T11g_2 = rig_norm_2(T11g)
        n_V2g_F = rig_norm_F(V2g)
        norm_Rl_ex = up(norm_Rl + up(q_id2 * up(rig_norm_F(V2B, eV2B) + up(n_T11g_2 * n_V2g_F))))

        # Exact rank-<=4 decoupling perturbation E_dec = R_r V2_ex + U2 R_l_ex (I - P2)
        nP2 = up(nU2 * nV2_ex)
        norm_Edec_1 = up(2.0 * norm_Rr * nV2_ex + 2.0 * nU2 * norm_Rl_ex * up(1.0 + nP2))
        norm_Edec_2 = up(norm_Rr * nV2_ex + nU2 * norm_Rl_ex * up(1.0 + nP2))
        tau_dec_Bg = up(res_Bg_bnd * norm_Edec_2)
        tau_dec_S = up(res_S_bnd * norm_Edec_1)
        assert tau_dec_Bg < 0.01 and tau_dec_S < 0.01

        # Exact 2x2 discriminant D2 of T11g
        D2 = ((T11g[0, 0] - T11g[1, 1]) ** 2 + 4.0 * T11g[0, 1] * T11g[1, 0]).real
        err_D2_fp = up(32.0 * EPS_U * (abs(T11g[0, 0]) + abs(T11g[1, 1]) + abs(T11g[0, 1]) + abs(T11g[1, 0])) ** 2)

        # Step 1: |Delta(B_dec + tail) - D2| via exact rank-2 determinant factorization
        d_m11 = up(max(abs(T11g[0, 0] - lam_star), abs(T11g[1, 1] - lam_star)))
        assert d_m11 < 0.7 * R_pair
        gap_m11 = dn(R_pair - d_m11)
        norm_M11_inv = up(up(1.0 / gap_m11) + up(abs(T11g[0, 1]) / dn(gap_m11 * gap_m11)))

        VpDt, eVpDt = rig_matmul(V2g, D_up.T)
        n_vp = up(rig_norm_F(VpDt, eVpDt) * up(1.0 + q_id2))
        DUp, eDUp = rig_matmul(D_up, U2g)
        n_up = rig_norm_F(DUp, eDUp)

        g2_over_M = up(up(g_eval * g_eval) / dn(M_cut - lam_eff))
        eta_B = up(up(inv_factor / dn(1.0 - rho_in_real)) * up(g2_over_M * up(n_left_2 * n_right_2)))
        # Audited exact extra term for ||Z_QP (R_dec - (B_P - lam)^{-1}) Z_PQ||_2:
        eta_B_extra = up(g2_over_M * up(res_Bg_bnd * res_Bg_bnd) * up(norm_Edec_2 / dn(1.0 - tau_dec_Bg)) * up(n_Dup * n_Dup))
        eta_p = up(g2_over_M * up(norm_M11_inv * up(n_up * n_vp)))
        eta_ext = up(eta_B + eta_B_extra + eta_p)
        assert eta_ext < 0.5, f"eta_ext={eta_ext}"
        q2 = up(eta_p / dn(1.0 - eta_ext))
        assert q2 < 0.2
        eps_tail_2 = up(8.0 * up(R_pair * R_pair) * up(up(2.0 * q2) / dn(1.0 - q2)))

        # Step 2: |Delta(B_P + tail) - Delta(B_dec + tail)| via S(lam, g)^{-1} E_dec
        eps_dec_S = up(8.0 * up(R_pair * R_pair) * up(tau_dec_S / dn(1.0 - tau_dec_S)))
        return D2, up(err_D2_fp + eps_dec_S + eps_tail_2), eps_tail_2

    DL_mid, err_L, tail_L = rig_Delta_cont(gL_bp)
    DR_mid, err_R, tail_R = rig_Delta_cont(gR_bp)

    if dn(DL_mid - err_L) > 0 and up(DR_mid + err_R) < 0:
        sign_kind = "OPEN(a>0)"
        slope_mag_lo = dn(dn(dn(DL_mid - err_L) - up(DR_mid + err_R)) / width_hi)
    elif up(DL_mid + err_L) < 0 and dn(DR_mid - err_R) > 0:
        sign_kind = "CLOSE(a<0)"
        slope_mag_lo = dn(dn(dn(DR_mid - err_R) - up(DL_mid + err_L)) / width_hi)
    else:
        raise AssertionError(f"Sign change failed at g*={g_star}: DL={DL_mid}+/-{err_L}, DR={DR_mid}+/-{err_R}")

    M2_bnd = up(up(8.0 * up(R_pair * R_pair) * delta_C) / dn(dn(delta_C - delta_star_eff) ** 3))
    slope_var = up(width_hi * M2_bnd)
    assert slope_mag_lo > slope_var, f"Monotonicity failed at g*={g_star}: {slope_mag_lo} <= {slope_var}"
    print(f"    [BP Window] [{gL_bp:.5f}, {gR_bp:.5f}] x D({lam_star:.4f}, {R_pair:.3f}) "
          f"{sign_kind}: rho_C={rho_tot:.3f}, tail={max(tail_L, tail_R):.2e}, "
          f"|Delta'| >= {dn(slope_mag_lo - slope_var):.5f} > 0")
    return (gL_bp, gR_bp, lam_star, R_pair)


def cover_sector(m, M_cut, g_max, bp_windows, d, ed, Z1, eZ1, D_up):
    """Cover [0, g_max] by certified simple steps and certified BP windows with exact overlap."""
    t0 = time.time()
    sorted_wins = sorted(bp_windows, key=lambda w: w[0])
    certified_boxes = []
    for g_s, lam_s, Rp, dC, ds in sorted_wins:
        box = cert_bp_window(d, ed, Z1, eZ1, D_up, M_cut, g_s, lam_s, Rp, dC, ds, re_cut=30.0)
        certified_boxes.append((m, box))

    gaps = []
    cur = 0.0
    for _, (gL_bp, gR_bp, _, _) in certified_boxes:
        assert cur < gL_bp
        gaps.append((cur, gL_bp))
        cur = gR_bp
    assert cur < g_max
    gaps.append((cur, g_max))

    total_steps = 0
    for a, b in gaps:
        x = a
        prev_delta = 0.0
        while x < b:
            if x == a or prev_delta <= 0.0:
                delta, _, _, _ = cert_simple_step(d, ed, Z1, eZ1, D_up, M_cut, x)
                assert delta > 1e-6, f"Stuck at m={m}, g={x}"
                left_cert = up(x - delta)
                right_cert = dn(x + delta)
                assert left_cert <= x and right_cert > x
                x = right_cert
                total_steps += 1
                prev_delta = delta
            else:
                step_try = min(0.85 * prev_delta, max(0.5 * (b - x), 1e-4))
                g0 = min(b, x + step_try)
                delta, _, _, _ = cert_simple_step(d, ed, Z1, eZ1, D_up, M_cut, g0)
                left_cert = up(g0 - delta)
                right_cert = dn(g0 + delta)
                # Strict exact overlap check (no positive gap tolerance!)
                if left_cert <= x and right_cert > x:
                    x = right_cert
                    total_steps += 1
                    prev_delta = delta
                else:
                    delta, _, _, _ = cert_simple_step(d, ed, Z1, eZ1, D_up, M_cut, x)
                    assert delta > 1e-6, f"Stuck at m={m}, g={x}"
                    left_cert = up(x - delta)
                    right_cert = dn(x + delta)
                    assert left_cert <= x and right_cert > x
                    x = right_cert
                    total_steps += 1
                    prev_delta = delta
        assert x >= b
    print(f"  [Cover m={m}] [0, {g_max:.3f}] CERTIFIED in {total_steps} simple steps + "
          f"{len(sorted_wins)} BP windows (exact overlap, zero gap) ({time.time()-t0:.2f}s)")
    return certified_boxes


# =============================================================================
# Stage 4: 10^-11 Polynomial-Witness Continuum Certificates (60-digit mpmath.iv)
# =============================================================================

def iv_eye(n):
    return iv.matrix([[iv.mpf(1 if i == j else 0) for j in range(n)] for i in range(n)])


def iv_zeros(r, c):
    return iv.matrix([[iv.mpf(0) for _ in range(c)] for _ in range(r)])


def iv_angle(ell, m):
    return iv.sqrt(iv.mpf((ell + 1) ** 2 - m * m) / iv.mpf((2 * ell + 1) * (2 * ell + 3)))


def rig_solve_linear_iv(A_iv, B_iv):
    """Outward-rounded interval enclosure of A^{-1} B using Krawczyk/Neumann contraction."""
    n, m = A_iv.rows, B_iv.cols
    A_mid = mp.matrix([[iv_mid(A_iv[i, j]) for j in range(n)] for i in range(n)])
    B_mid = mp.matrix([[iv_mid(B_iv[i, j]) for j in range(m)] for i in range(n)])
    R_mid = A_mid ** (-1)
    X0_mid = R_mid * B_mid
    # Convert preconditioner R_mid and approximate solution X0_mid to exact point ivmpf matrices
    R_iv = iv.matrix([[iv.mpf(R_mid[i, j]) for j in range(n)] for i in range(n)])
    X0_iv = iv.matrix([[iv.mpf(X0_mid[i, j]) for j in range(m)] for i in range(n)])
    C = iv_eye(n) - R_iv * A_iv
    row_sums_iv = []
    for i in range(n):
        s_row = iv.mpf(0)
        for j in range(n):
            s_row += abs(C[i, j])
        row_sums_iv.append(s_row)
    alpha_iv = iv_max_hi(row_sums_iv)
    assert alpha_iv < iv.mpf("0.1")
    denom_iv = iv.mpf(1) - alpha_iv
    assert denom_iv > 0
    Res = R_iv * (B_iv - A_iv * X0_iv)
    X_enc = iv_zeros(n, m)
    for col in range(m):
        res_max_iv = iv_max_hi([abs(Res[i, col]) for i in range(n)])
        rad_iv = res_max_iv / denom_iv
        rad_box = iv_sym_rad(rad_iv)
        for i in range(n):
            X_enc[i, col] = X0_iv[i, col] + rad_box
    return X_enc


def build_E_spec(m):
    if m == 0:
        s3, s5, s7 = iv.sqrt(iv.mpf(3)), iv.sqrt(iv.mpf(5)), iv.sqrt(iv.mpf(7))
        return [
            [(0, 0, s3)],
            [(0, 0, -iv.mpf(3) * s7 / iv.mpf(2)), (0, 1, iv.mpf(5) * s7 / iv.mpf(2))],
            [(1, 0, s5)],
            [(2, 0, s7)],
            [(3, 0, iv.mpf(3))],
        ], [1, 1, -1, 1, -1]
    elif m == 1:
        return [[(1, 0, iv.sqrt(iv.mpf(5)))], [(2, 0, iv.sqrt(iv.mpf(7)))], [(3, 0, iv.mpf(3))]], [1, -1, 1]
    elif m == 2:
        return [[(2, 0, iv.sqrt(iv.mpf(7)))], [(3, 0, iv.mpf(3))]], [1, -1]
    raise ValueError(m)


def poly_jets(m, G_pt, T_pt, rad, L, P, comp_lb_num=159, comp_lb_den=5):
    n = L + 1 - m
    comp_lb_iv = iv.mpf(comp_lb_num) / iv.mpf(comp_lb_den)
    cols, J0 = build_E_spec(m)
    k = len(cols)
    E0, E1 = iv_zeros(n, k), iv_zeros(n, k)
    for col_idx, terms in enumerate(cols):
        for ell, j, c in terms:
            (E0 if j == 0 else E1)[ell - m, col_idx] = c
    ang_p = [iv_angle(m + i - 1, m) if i > 0 else iv.mpf(0) for i in range(n)]
    ang_m = [-iv_angle(m + i, m) if i + 1 < n else iv.mpf(0) for i in range(n)]

    def forward(u0, f, h):
        ncols = u0.cols
        rows = [u0]
        for j in range(P):
            prev = rows[j]
            prev2 = rows[j - 1] if j > 0 else None
            r = iv_zeros(n, ncols)
            for i in range(n):
                ell = m + i
                inv_d = iv.mpf(1) / iv.mpf(2 * (j + 1) * (2 * ell + 2 * j + 3))
                ap = G_pt * ang_p[i] if i > 0 else None
                am = G_pt * ang_m[i] if (j > 0 and i + 1 < n) else None
                for b in range(ncols):
                    val = -T_pt * prev[i, b]
                    if ap is not None:
                        val += ap * prev[i - 1, b]
                    if am is not None:
                        val += am * prev2[i + 1, b]
                    if j == 0:
                        for c_idx in range(k):
                            if E0[i, c_idx] != 0:
                                val -= E0[i, c_idx] * f[c_idx, b]
                    elif j == 1:
                        for c_idx in range(k):
                            if E1[i, c_idx] != 0:
                                val -= E1[i, c_idx] * f[c_idx, b]
                    if h is not None:
                        val -= h[j][i, b]
                    r[i, b] = val * inv_d
            rows.append(r)
        return rows

    def bc(u_rows):
        ncols = u_rows[0].cols
        res = iv_zeros(n + k, ncols)
        for j, row in enumerate(u_rows):
            for i in range(n):
                w_bc = iv.mpf(m + i + 2 * j)
                for b in range(ncols):
                    res[i, b] += row[i, b] * w_bc
            for col_idx, terms in enumerate(cols):
                for ell, j_e, c_e in terms:
                    i = ell - m
                    w_m = c_e / iv.mpf(2 * ell + 2 * j + 2 * j_e + 3)
                    for b in range(ncols):
                        res[n + col_idx, b] += row[i, b] * w_m
        return res

    u0_id = iv_zeros(n, n + k)
    f_id = iv_zeros(k, n + k)
    for i in range(n):
        u0_id[i, i] = iv.mpf(1)
    for c_idx in range(k):
        f_id[c_idx, n + c_idx] = iv.mpf(1)
    mat_bc = bc(forward(u0_id, f_id, None))

    def solve_task(rhs, h):
        if h is not None:
            rhs = rhs - bc(forward(iv_zeros(n, k), iv_zeros(k, k), h))
        sol = rig_solve_linear_iv(mat_bc, rhs)
        u0 = iv_zeros(n, k)
        f = iv_zeros(k, k)
        for b in range(k):
            for i in range(n):
                u0[i, b] = sol[i, b]
            for c_idx in range(k):
                f[c_idx, b] = sol[n + c_idx, b]
        u = forward(u0, f, h)
        errs = []
        ang_L = iv_angle(L, m)
        for b in range(k):
            e_tot = iv.mpf(0)
            for i in range(n):
                top = -T_pt * u[P][i, b]
                if i > 0:
                    top += G_pt * ang_p[i] * u[P][i - 1, b]
                if i + 1 < n:
                    top += G_pt * ang_m[i] * u[P - 1][i + 1, b]
                if h is not None:
                    top -= h[P][i, b]
                extra = G_pt * ang_m[i] * u[P][i + 1, b] if i + 1 < n else iv.mpf(0)
                e_tot += abs(top) + abs(extra)
            om = iv.mpf(0)
            for row in u:
                om += abs(row[n - 1, b])
            e_tot += G_pt * ang_L * om
            errs.append(e_tot.b)
        return u, f, errs

    rhs_U = iv_zeros(n + k, k)
    for c_idx in range(k):
        rhs_U[n + c_idx, c_idx] = iv.mpf(1)
    U, F, r = solve_task(rhs_U, None)
    V, Ft, s = solve_task(iv_zeros(n + k, k), U)

    # Inner-product forms
    norm_u = [iv.mpf(0)] * k
    norm_v = [iv.mpf(0)] * k
    Gm, Am, Bm = iv_zeros(k, k), iv_zeros(k, k), iv_zeros(k, k)

    def gram(h):
        return iv.matrix([[iv.mpf(1) / iv.mpf(2 * h + 2 * i + 2 * j + 3) for j in range(P + 1)] for i in range(P + 1)])

    def get_chan(W, ell):
        idx = ell - m
        return iv.matrix([[W[j][idx, b] for b in range(k)] for j in range(P + 1)])

    for ell in range(m, L + 1):
        u_c, v_c = get_chan(U, ell), get_chan(V, ell)
        H = gram(ell)
        Hu, Hv = H * u_c, H * v_c
        utHu, vtHv = u_c.T * Hu, v_c.T * Hv
        for b in range(k):
            norm_u[b] += utHu[b, b]
            norm_v[b] += vtHv[b, b]
        sign = iv.mpf((-1) ** (ell - m))
        pv = v_c.T * Hu
        Bm -= sign * (pv + pv.T)
        if ell < L:
            a_c, b_c = get_chan(U, ell + 1), get_chan(V, ell + 1)
            R_g = (-sign * iv_angle(ell, m)) * gram(ell + 1)
            Ra, Rb = R_g * a_c, R_g * b_c
            p = u_c.T * Ra
            Gm += p + p.T
            p2 = v_c.T * Ra + u_c.T * Rb
            Am += p2 + p2.T

    u_sz = [iv.sqrt(abs(norm_u[b]).b).b for b in range(k)]
    v_sz = [iv.sqrt(abs(norm_v[b]).b).b for b in range(k)]

    def eval_at(d_rad):
        gap = comp_lb_iv - T_pt - d_rad
        assert gap > 0
        du = [((r[j] + iv.mpf(2) * d_rad * u_sz[j]) / gap).b for j in range(k)]
        dv = [((s[j] + iv.mpf(2) * d_rad * v_sz[j] + du[j]) / gap).b for j in range(k)]

        def mk_signed(C, ef):
            M = iv_zeros(k, k)
            for i in range(k):
                for j in range(k):
                    eij = ef(i, j)
                    val = iv.mpf(J0[i]) * C[i, j]
                    M[i, j] = val + iv_sym_rad(eij)
            return M

        def mk_spread(Qm, ef):
            M = iv_zeros(k, k)
            for i in range(k):
                for j in range(k):
                    eij = ef(i, j)
                    M[i, j] = Qm[i, j] + iv_sym_rad(eij)
            return M

        eR = lambda i, j: ((u_sz[i] + du[i]) * (r[j] + iv.mpf(2) * d_rad * u_sz[j])).b
        eS = lambda i, j: ((u_sz[i] + du[i]) * (s[j] + iv.mpf(2) * d_rad * v_sz[j] + du[j])).b
        eE = lambda i, j: (du[i] * (u_sz[j] + du[j]) + u_sz[i] * du[j]).b
        evu = lambda i, j: (dv[i] * (u_sz[j] + du[j]) + v_sz[i] * du[j]).b
        eM = lambda i, j: (evu(i, j) + evu(j, i)).b

        D_iv = mk_signed(F, eR)
        T_iv = mk_signed(Ft, eS)
        G_iv = mk_spread(Gm, eE)
        A_iv = mk_spread(Am, eM)
        B_iv = mk_spread(Bm, eM)

        out = [iv.mpf(0)] * 5
        for p in permutations(range(k)):
            inv_c = sum(x > y for i, x in enumerate(p) for y in p[i + 1:])
            f_v = iv.mpf((-1) ** inv_c)
            g_v = t_v = a_v = b_v = iv.mpf(0)
            for i, j in enumerate(p):
                vv, ww, xx, yy, zz = D_iv[i, j], G_iv[i, j], T_iv[i, j], A_iv[i, j], B_iv[i, j]
                f_v, g_v, t_v, a_v, b_v = (
                    f_v * vv,
                    g_v * vv + f_v * ww,
                    t_v * vv + f_v * xx,
                    a_v * vv + t_v * ww + g_v * xx + f_v * yy,
                    b_v * vv + iv.mpf(2) * t_v * xx + f_v * zz,
                )
            out[0] += f_v
            out[1] += g_v
            out[2] += t_v
            out[3] += a_v
            out[4] += b_v

        minor00 = iv.mpf(0)
        if m == 0:
            idx = list(range(1, k))
            for p in permutations(range(k - 1)):
                inv_c = sum(x > y for i, x in enumerate(p) for y in p[i + 1:])
                pr = iv.mpf((-1) ** inv_c)
                for i, j in enumerate(p):
                    pr *= D_iv[idx[i], idx[j]]
                minor00 += pr
        return out, minor00

    return eval_at(iv.mpf(0)), eval_at(rad), float_hi(iv_max_hi(r + s))


def cert_local_1e11(m, g_str, t_str, L, P, R_str="1e-11"):
    iv.dps = 60
    mp.mp.dps = 60
    G_pt, T_pt, rad = iv.mpf(g_str), iv.mpf(t_str), iv.mpf(R_str)
    (c_jets, _), (b_jets, minor00), max_res = poly_jets(m, G_pt, T_pt, rad, L, P)
    J = iv.matrix([[b_jets[1], b_jets[2]], [b_jets[3], b_jets[4]]])
    J_mid = mp.matrix([[iv_mid(J[i, j]) for j in range(2)] for i in range(2)])
    H_mid = J_mid ** (-1)
    H = iv.matrix([[iv.mpf(H_mid[i, j]) for j in range(2)] for i in range(2)])
    v_step = H * iv.matrix([[c_jets[0]], [c_jets[2]]])
    E_k = iv_eye(2) - H * J
    ratio_iv = iv_max_hi([abs(v_step[i, 0]) / rad + abs(E_k[i, 0]) + abs(E_k[i, 1]) for i in range(2)])
    if not (ratio_iv < iv.mpf(1)):
        raise ValueError("root inclusion")
    assert ratio_iv < iv.mpf("1e-3"), f"Expected tight contraction < 1e-3, got {float_hi(ratio_iv)}"
    assert not (iv.mpf(0) in b_jets[1]) and not (iv.mpf(0) in b_jets[4])
    a_iv = iv.mpf(2) * b_jets[1] / b_jets[4]
    assert not (iv.mpf(0) in a_iv)
    b_sig = (iv.mpf(2) * minor00 / b_jets[4]) if m == 0 else None
    if b_sig is not None:
        assert not (iv.mpf(0) in b_sig)
    return max_res, float_hi(ratio_iv), a_iv, b_sig


def main():
    T0 = time.time()
    # Stage 1: Exact rational Bernstein complement bounds & analytic Parity-Isotropy bounds
    stage1_analytic_and_complement()

    # Stage 2: Build exact Bessel bases & certify Lemma 2 (large-g HO cutoffs)
    print("=== STAGE 2: Exact Sturm-Complete Bases & Lemma 2 (Large-g HO Cutoffs) ===")
    sector_specs = [
        (0, 1200.0, 55.0, 38.5, 250),
        (1, 1500.0, 35.0, 34.0, 150),
        (2, 1200.0, 35.0, 41.0, 150),
        (3, 1200.0, 35.0, 49.0, 150),
    ]
    bases = {}
    g_maxes = {}
    for m, M_cut, omega, mu, nzb in sector_specs:
        d, ed, Z1, eZ1, Delta, eDelta, D_up = build_rigorous_matrices(m, M_cut)
        bases[m] = (M_cut, d, ed, Z1, eZ1, D_up)
        g_maxes[m] = certify_ho_cutoff(m, M_cut, d, ed, Z1, eZ1, Delta, eDelta, 30.0, omega, mu, nzb)
    print()

    # Stage 3: Complete Lyapunov-Schur Global Covering on (0, g_max(m)] & 7 BP Window Uniqueness
    print("=== STAGE 3: Complete Global Lyapunov-Schur Covering & 7 BP Window Uniqueness ===")
    bp_windows_by_m = {
        0: [
            (4.73201952, 20.29409489, 0.055, 0.09, 0.0003),
            (5.49488037, 20.29783367, 0.032, 0.06, 0.0004),
            (5.62262239, 2.59580215,  0.70,  0.05, 0.0015),
            (23.79512501, 16.70391874, 1.00, 0.08, 0.0018),
        ],
        1: [
            (11.98552186, 9.05494441, 1.00, 0.08, 0.0018),
            (34.93794750, 27.03168801, 1.05, 0.14, 0.0070),
        ],
        2: [
            (20.05687855, 18.33738543, 1.00, 0.08, 0.0018),
        ],
        3: [],
    }
    all_boxes = []
    for m in [0, 1, 2, 3]:
        M_cut, d, ed, Z1, eZ1, D_up = bases[m]
        g_cover = math.ceil(g_maxes[m])
        assert g_cover > g_maxes[m]
        boxes = cover_sector(m, M_cut, float(g_cover), bp_windows_by_m[m], d, ed, Z1, eZ1, D_up)
        all_boxes.extend(boxes)

    # Verify pairwise g-disjointness of all 7 BP windows across ALL sectors!
    all_boxes.sort(key=lambda x: x[1][0])
    for i in range(len(all_boxes) - 1):
        m1, (gL1, gR1, _, _) = all_boxes[i]
        m2, (gL2, gR2, _, _) = all_boxes[i + 1]
        assert gR1 < gL2, f"Overlapping BP windows: {all_boxes[i]} vs {all_boxes[i+1]}"
    print(f"  [Disjointness] All {len(all_boxes)} BP windows are pairwise disjoint in g ==> no simultaneous cross-sector branching!\n")

    # Stage 4: 10^-11 Polynomial-Witness Continuum Certificates for all 7 Branch Points
    print("=== STAGE 4: 10^-11 Polynomial-Witness Continuum Certificates (All 7 Branch Points) ===")
    refined_7 = [
        (0, "4.732019521666162403", "20.294094893073305192", 22, 30, "NEW PT-bubble OPEN"),
        (0, "5.494880369537050786", "20.297833668061911687", 22, 30, "NEW PT-bubble CLOSE (re-entrant)"),
        (0, "5.622622394005255530", "2.595802150438678730", 22, 28, "Grebenkov #1"),
        (1, "11.98552186222163040", "9.054944410564008390", 22, 28, "Grebenkov #2"),
        (2, "20.05687854961989330", "18.33738542780021540", 24, 30, "Grebenkov #3"),
        (0, "23.795125010320033696", "16.703918735200376189", 26, 32, "Grebenkov #4"),
        (1, "34.937947502132347153", "27.031688005671730215", 30, 38, "NEW m=1 #2"),
    ]
    for idx, (m, gs, ts, L, P, label) in enumerate(refined_7):
        t1 = time.time()
        max_res, ratio, a_iv, b_sig = cert_local_1e11(m, gs, ts, L, P, R_str="1e-11")
        # Verify strict nesting inside Stage-3 uniqueness box using outward interval comparison!
        bm, (gL, gR, lam_c, R_p) = all_boxes[idx]
        g_iv, t_iv, r_iv = iv.mpf(gs), iv.mpf(ts), iv.mpf("1e-11")
        assert bm == m and iv.mpf(gL) < g_iv - r_iv and g_iv + r_iv < iv.mpf(gR)
        assert abs(t_iv - iv.mpf(lam_c)) + r_iv < iv.mpf(R_p)
        order = 2 if m == 0 else 4
        kind = "OPEN(a>0)" if a_iv > 0 else "CLOSE(a<0)"
        a_lo, a_hi = mp.nstr(iv_lo(a_iv), 10), mp.nstr(iv_hi(a_iv), 10)
        sig_str = f", b_* in [{mp.nstr(iv_lo(b_sig), 8)}, {mp.nstr(iv_hi(b_sig), 8)}]" if b_sig is not None else ""
        print(f"  [BP #{idx+1} {label}] |m|={m}, order={order}, {kind}:")
        print(f"    g* in {gs} +/- 1e-11, lam* in {ts} +/- 1e-11")
        print(f"    res={max_res:.2e}, Krawczyk_ratio={ratio:.2e}, a in [{a_lo}, {a_hi}]{sig_str} ({time.time()-t1:.2f}s)")

    # Stage 5: Negative / Falsification tests
    print("\n=== STAGE 5: Negative / Falsification Tests ===")
    for m, gs, ts, desc in [
        (0, "5.622", "2.59580215043868", "Grebenkov rough g=5.622"),
        (1, "12.1", "9.05494441056401", "Grebenkov rough g=12.1"),
        (1, "4.732019521666162403", "20.294094893073305192", "Wrong sector m=1 at m=0 PT-bubble"),
    ]:
        try:
            cert_local_1e11(m, gs, ts, 22, 28, R_str="1e-11")
        except ValueError as e:
            assert str(e) == "root inclusion"
            print(f"  [REJECTED as expected] {desc} (m={m}, g={gs})")
            continue
        raise AssertionError(f"Negative test unexpectedly passed: {desc}")

    print(f"\nALL 5 STAGES PASSED RIGOROUSLY! Total elapsed: {time.time() - T0:.2f}s")
    print('{"problem": "PC-90410", "verdict": "PASS", "re_lambda_exhaustively_classified": 30, '
          '"total_branch_points_re_le_30": 7, "orders_found": [2, 2, 2, 4, 4, 2, 4], '
          '"nonreal_branch_points_re_le_30": 0, "new_branch_points_certified": 3}')


if __name__ == "__main__":
    main()
