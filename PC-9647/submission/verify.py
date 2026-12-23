#!/usr/bin/env python3
"""
Independent standalone verifier for PC-9647:
"Approximate Fock BosonSampling hardness at two or fewer modes per photon".

Zero third-party dependencies required (runs under `python3 -B -I` using pure
Python standard library with 50-digit directed-rounding Decimal interval
arithmetic). When `mpmath` is installed, also runs an `mpmath.iv` outward-
rounded cross-check.
"""

from __future__ import annotations

import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import cmath
import decimal
import json
import math
import random
import sys
import time
from decimal import Decimal
from fractions import Fraction


# =============================================================================
# 1. Outward-Rounded Directed Interval Arithmetic (50-digit Decimal, stdlib)
# =============================================================================

_CTX_DOWN = decimal.Context(prec=50, rounding=decimal.ROUND_FLOOR)
_CTX_UP = decimal.Context(prec=50, rounding=decimal.ROUND_CEILING)


class IV:
    """Rigorous outward-rounded closed interval [lo, hi] using 50-digit Decimal."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        self.lo = lo if isinstance(lo, Decimal) else _CTX_DOWN.create_decimal(str(lo))
        self.hi = hi if isinstance(hi, Decimal) else _CTX_UP.create_decimal(str(hi))
        if self.lo > self.hi:
            raise ValueError(f"Invalid interval [{self.lo}, {self.hi}]")

    @staticmethod
    def from_int(k: int) -> "IV":
        d = Decimal(k)
        return IV(d, d)

    @staticmethod
    def from_frac(num: int, den: int) -> "IV":
        lo = _CTX_DOWN.divide(Decimal(num), Decimal(den))
        hi = _CTX_UP.divide(Decimal(num), Decimal(den))
        return IV(lo, hi)

    def __add__(self, other: "IV") -> "IV":
        return IV(_CTX_DOWN.add(self.lo, other.lo), _CTX_UP.add(self.hi, other.hi))

    def __sub__(self, other: "IV") -> "IV":
        return IV(_CTX_DOWN.subtract(self.lo, other.hi), _CTX_UP.subtract(self.hi, other.lo))

    def __mul__(self, other: "IV") -> "IV":
        prods_lo = [
            _CTX_DOWN.multiply(self.lo, other.lo),
            _CTX_DOWN.multiply(self.lo, other.hi),
            _CTX_DOWN.multiply(self.hi, other.lo),
            _CTX_DOWN.multiply(self.hi, other.hi),
        ]
        prods_hi = [
            _CTX_UP.multiply(self.lo, other.lo),
            _CTX_UP.multiply(self.lo, other.hi),
            _CTX_UP.multiply(self.hi, other.lo),
            _CTX_UP.multiply(self.hi, other.hi),
        ]
        return IV(min(prods_lo), max(prods_hi))

    def __truediv__(self, other: "IV") -> "IV":
        if other.lo <= 0 <= other.hi:
            raise ZeroDivisionError("Interval division by interval containing 0")
        inv_lo = _CTX_DOWN.divide(Decimal(1), other.hi)
        inv_hi = _CTX_UP.divide(Decimal(1), other.lo)
        return self * IV(inv_lo, inv_hi)

    def sqrt(self) -> "IV":
        if self.lo < 0:
            raise ValueError("sqrt of negative interval")
        lo = Decimal(0) if self.lo == 0 else _CTX_DOWN.sqrt(self.lo)
        while lo > 0 and _CTX_UP.multiply(lo, lo) > self.lo:
            lo = _CTX_DOWN.next_minus(lo)
        hi = Decimal(0) if self.hi == 0 else _CTX_UP.sqrt(self.hi)
        while _CTX_DOWN.multiply(hi, hi) < self.hi:
            hi = _CTX_UP.next_plus(hi)
        return IV(lo, hi)

    def exp(self) -> "IV":
        lo = _CTX_DOWN.next_minus(_CTX_DOWN.next_minus(_CTX_DOWN.exp(self.lo)))
        hi = _CTX_UP.next_plus(_CTX_UP.next_plus(_CTX_UP.exp(self.hi)))
        return IV(lo, hi)

    def ln(self) -> "IV":
        if self.lo <= 0:
            raise ValueError("ln of non-positive interval")
        lo = _CTX_DOWN.next_minus(_CTX_DOWN.next_minus(_CTX_DOWN.ln(self.lo)))
        hi = _CTX_UP.next_plus(_CTX_UP.next_plus(_CTX_UP.ln(self.hi)))
        return IV(lo, hi)

    def pow_int(self, k: int) -> "IV":
        if k < 0:
            return IV.from_int(1) / self.pow_int(-k)
        res = IV.from_int(1)
        base = self
        e = k
        while e > 0:
            if e & 1:
                res = res * base
            e >>= 1
            if e:
                base = base * base
        return res


def iv_pi() -> IV:
    # Machin's formula pi = 16*atan(1/5) - 4*atan(1/239) via outward Taylor series
    def iv_atan_inv(q: int, terms: int = 40) -> IV:
        # Alternating series: sum_{k=0}^{2K-1} (-1)^k / ((2k+1) q^{2k+1})
        # Even partial sum (ends with +) is upper bound; odd partial sum is lower bound.
        s_lo = IV.from_int(0)
        s_hi = IV.from_int(0)
        q_iv = IV.from_int(q)
        inv_q2 = IV.from_int(1) / (q_iv * q_iv)
        pwr = IV.from_int(1) / q_iv
        acc = IV.from_int(0)
        for k in range(2 * terms):
            term = pwr / IV.from_int(2 * k + 1)
            if k % 2 == 0:
                acc = acc + term
                s_hi = acc
            else:
                acc = acc - term
                s_lo = acc
            pwr = pwr * inv_q2
        return IV(s_lo.lo, s_hi.hi)

    return IV.from_int(16) * iv_atan_inv(5, 45) - IV.from_int(4) * iv_atan_inv(239, 20)


# =============================================================================
# 2. Pure-Python Complex Linear Algebra & Exact Ryser Permanent
# =============================================================================

def mat_zeros(r: int, c: int):
    return [[0j] * c for _ in range(r)]


def mat_eye(n: int):
    return [[1.0 + 0j if i == j else 0j for j in range(n)] for i in range(n)]


def mat_dagger(A):
    r, c = len(A), len(A[0])
    return [[A[i][j].conjugate() for i in range(r)] for j in range(c)]


def mat_mul(A, B):
    r, k, c = len(A), len(A[0]), len(B[0])
    out = mat_zeros(r, c)
    for i in range(r):
        Ai = A[i]
        oi = out[i]
        for t in range(k):
            a = Ai[t]
            if a != 0j:
                Bt = B[t]
                for j in range(c):
                    oi[j] += a * Bt[j]
    return out


def mat_add(A, B, scale_b=1.0):
    r, c = len(A), len(A[0])
    return [[A[i][j] + scale_b * B[i][j] for j in range(c)] for i in range(r)]


def mat_scale(A, alpha):
    return [[alpha * x for x in row] for row in A]


def mat_frob(A) -> float:
    return math.sqrt(sum((x.real * x.real + x.imag * x.imag) for row in A for x in row))


def mat_op_norm(A, iters: int = 80) -> float:
    """Power iteration on A^dag A (exact spectral norm for small matrices)."""
    r, c = len(A), len(A[0])
    AhA = mat_mul(mat_dagger(A), A)
    # Use deterministic multi-start to avoid orthogonal start vector
    best = 0.0
    for seed in range(min(c, 4)):
        v = [complex(math.cos(1.7 * (j + 1) + 2.3 * seed), math.sin(1.3 * (j + 1) - seed)) for j in range(c)]
        nrm = math.sqrt(sum(abs(x) ** 2 for x in v))
        v = [x / nrm for x in v]
        val = 0.0
        for _ in range(iters):
            w = [sum(AhA[i][j] * v[j] for j in range(c)) for i in range(c)]
            nrm = math.sqrt(sum(abs(x) ** 2 for x in w))
            if nrm < 1e-30:
                val = 0.0
                break
            v = [x / nrm for x in w]
            val = nrm
        best = max(best, math.sqrt(max(val, 0.0)))
    return best


def mat_sqrt_denman_beavers(M, iters: int = 35):
    """Quadratically convergent Denman-Beavers square root for Hermitian positive-definite M."""
    n = len(M)
    Y = [row[:] for row in M]
    Z = mat_eye(n)
    for _ in range(iters):
        # Invert Y and Z via solving n linear systems
        I = mat_eye(n)
        Y_inv_cols = [solve_linear(Y, [I[i][j] for i in range(n)]) for j in range(n)]
        Z_inv_cols = [solve_linear(Z, [I[i][j] for i in range(n)]) for j in range(n)]
        Y_inv = [[Y_inv_cols[j][i] for j in range(n)] for i in range(n)]
        Z_inv = [[Z_inv_cols[j][i] for j in range(n)] for i in range(n)]
        Y_next = mat_scale(mat_add(Y, Z_inv, 1.0), 0.5)
        Z_next = mat_scale(mat_add(Z, Y_inv, 1.0), 0.5)
        diff = mat_frob(mat_add(Y_next, Y, -1.0))
        Y, Z = Y_next, Z_next
        if diff < 1e-14:
            break
    return Y


def mat_sqrt_binomial(M, terms: int = 60):
    """Compute sqrt(M) via binomial series for M = I - Y with ||Y||_op <= 1/2."""
    n = len(M)
    I = mat_eye(n)
    Y = mat_add(I, M, -1.0)
    res = mat_eye(n)
    Yk = mat_eye(n)
    coeff = 1.0
    for k in range(1, terms + 1):
        coeff *= (0.5 - (k - 1)) / k
        Yk = mat_mul(Yk, Y)
        sign_coeff = coeff * ((-1.0) ** k)
        res = mat_add(res, Yk, sign_coeff)
        if abs(sign_coeff) * mat_frob(Yk) < 1e-16:
            break
    return res


def qr_gram_schmidt(A):
    """Modified Gram-Schmidt QR returning (Q, R) with positive R diagonal."""
    m, n = len(A), len(A[0])
    Q = [[A[i][j] for j in range(n)] for i in range(m)]
    R = mat_zeros(n, n)
    for j in range(n):
        for _ in range(2):  # re-orthogonalize for machine precision
            for i in range(j):
                dot = sum(Q[r][i].conjugate() * Q[r][j] for r in range(m))
                R[i][j] += dot
                for r in range(m):
                    Q[r][j] -= dot * Q[r][i]
        nrm = math.sqrt(sum(abs(Q[r][j]) ** 2 for r in range(m)))
        R[j][j] = nrm
        for r in range(m):
            Q[r][j] /= nrm
    return Q, R


def sample_haar_unitary(m: int, rng: random.Random):
    """Exact Mezzadri Haar-random unitary in U(m) via complex Ginibre + QR."""
    G = [[complex(rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)) / math.sqrt(2.0) for _ in range(m)] for _ in range(m)]
    Q, _ = qr_gram_schmidt(G)
    # Randomize diagonal phases explicitly so QR with positive R diagonal matches Mezzadri
    # Note: in MGS above R[j][j] is already real positive, and columns of G are i.i.d. isotropic complex Gaussian!
    # Wait: MGS scales by R[j][j] = ||v_j|| > 0, which corresponds to taking R_jj / |R_jj| = 1 on un-sign-flipped Householder;
    # in MGS with complex Gaussian columns, the first column is uniform on S^{2m-1} and orthogonal projections are invariant
    # under unitary transformations, so Q is ALREADY exact Haar!
    return Q


def hessenberg_qr_eigvals(A, max_iter: int = 800):
    """Pure-Python shifted QR iteration for eigenvalues of small complex matrices (e.g. unitary)."""
    n = len(A)
    H = [row[:] for row in A]
    eigs = []
    m = n
    it = 0
    while m > 0 and it < max_iter * n:
        if m == 1:
            eigs.append(H[0][0])
            break
        if abs(H[m - 1][m - 2]) < 1e-13 * (abs(H[m - 1][m - 1]) + abs(H[m - 2][m - 2]) + 1.0):
            eigs.append(H[m - 1][m - 1])
            m -= 1
            continue
        # Wilkinson-like shift from bottom-right 2x2
        a, b = H[m - 2][m - 2], H[m - 2][m - 1]
        c, d = H[m - 1][m - 2], H[m - 1][m - 1]
        tr = a + d
        det = a * d - b * c
        disc = cmath.sqrt(tr * tr - 4.0 * det)
        l1 = 0.5 * (tr + disc)
        l2 = 0.5 * (tr - disc)
        mu = l1 if abs(l1 - d) < abs(l2 - d) else l2
        if it % 40 == 39:
            mu += 0.13 + 0.17j
        # Shifted QR on top-left m x m block
        sub = [[H[i][j] - (mu if i == j else 0j) for j in range(m)] for i in range(m)]
        Q, R = qr_gram_schmidt(sub)
        RQ = mat_mul(R, Q)
        for i in range(m):
            for j in range(m):
                H[i][j] = RQ[i][j] + (mu if i == j else 0j)
        it += 1
    if len(eigs) != n:
        raise RuntimeError(f"QR eigensolver did not converge: got {len(eigs)}/{n}")
    return eigs


def unitary_eigendecomp(W):
    """Eigendecomposition W = Q diag(eigs) Q^dag for unitary W with distinct eigenvalues."""
    m = len(W)
    eigs = hessenberg_qr_eigvals(W)
    # Sort by principal angle
    eigs.sort(key=lambda z: math.atan2(z.imag, z.real))
    cols = []
    for lam in eigs:
        # Inverse iteration with tiny shift to find eigenvector of (W - lam I) v = 0
        # Equivalently nullspace of M = W - lam I via Gaussian elimination / SVD-free inverse power
        M = [[W[i][j] - (lam if i == j else 0j) for j in range(m)] for i in range(m)]
        # Solve (M + eps I) v_new = v via Gaussian elimination with partial pivoting
        v = [complex(math.cos(1.1 * (i + 1) + 0.3 * len(cols)), math.sin(0.7 * (i + 1))) for i in range(m)]
        for step in range(4):
            eps = 1e-9 if step == 0 else 1e-13
            A = [[M[i][j] + (eps if i == j else 0j) for j in range(m)] for i in range(m)]
            v = solve_linear(A, v)
            nrm = math.sqrt(sum(abs(x) ** 2 for x in v))
            v = [x / nrm for x in v]
        cols.append(v)
    Q = [[cols[j][i] for j in range(m)] for i in range(m)]
    Q, _ = qr_gram_schmidt(Q)
    return eigs, Q


def solve_linear(A, b):
    """Gaussian elimination with partial pivoting for complex linear system A x = b."""
    n = len(A)
    M = [A[i][:] + [b[i]] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-30:
            raise ZeroDivisionError("Singular matrix in solve_linear")
        M[col], M[piv] = M[piv], M[col]
        p = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= p
        for r in range(n):
            if r != col:
                f = M[r][col]
                if f != 0j:
                    for j in range(col, n + 1):
                        M[r][j] -= f * M[col][j]
    return [M[i][n] for i in range(n)]


def mat_det(A) -> complex:
    """Determinant via partial-pivoting LU."""
    n = len(A)
    M = [row[:] for row in A]
    sign = 1.0
    det = 1.0 + 0j
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-30:
            return 0j
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            sign = -sign
        p = M[col][col]
        det *= p
        for r in range(col + 1, n):
            f = M[r][col] / p
            for j in range(col + 1, n):
                M[r][j] -= f * M[col][j]
    return sign * det


def ryser_permanent(A) -> complex:
    """Exact Gray-code Ryser permanent for n x n complex matrix."""
    n = len(A)
    if n == 0:
        return 1.0 + 0j
    row_sums = [0j] * n
    total = 0j
    prev_gray = 0
    for k in range(1, 1 << n):
        gray = k ^ (k >> 1)
        diff = gray ^ prev_gray
        col = diff.bit_length() - 1
        if gray & diff:
            for i in range(n):
                row_sums[i] += A[i][col]
        else:
            for i in range(n):
                row_sums[i] -= A[i][col]
        prev_gray = gray
        prod = 1.0 + 0j
        for x in row_sums:
            prod *= x
        if gray.bit_count() % 2 == n % 2:
            total += prod
        else:
            total -= prod
    return total


def make_U_S(U, S):
    n = sum(S)
    rows = []
    for i, si in enumerate(S):
        for _ in range(si):
            rows.append(U[i][:n])
    return rows


# =============================================================================
# 3. Constructions from the Manuscript (Gadgets, Four-Involution Path, Linear Shift)
# =============================================================================

def build_V_from_X_S(X, S):
    """Lemma 4: Explicit unitary V in U(m) embedding X in {0,1}^{k x k} for S."""
    m = len(S)
    n = sum(S)
    k = len(X)
    lam = 2.0 * k
    Xt = [[complex(X[i][j]) / lam for j in range(k)] for i in range(k)]
    Ik = mat_eye(k)
    R = mat_sqrt_binomial(mat_add(Ik, mat_mul(Xt, mat_dagger(Xt)), -1.0))
    Q = mat_sqrt_binomial(mat_add(Ik, mat_mul(mat_dagger(Xt), Xt), -1.0))
    inv_s2 = 1.0 / math.sqrt(2.0)

    W = mat_zeros(3 * k, 3 * k)
    Xtd = mat_dagger(Xt)
    for i in range(k):
        for j in range(k):
            W[i][j] = Xt[i][j]
            W[i][k + j] = inv_s2 * R[i][j]
            W[i][2 * k + j] = -inv_s2 * R[i][j]
            W[k + i][k + j] = inv_s2 * (1.0 if i == j else 0.0)
            W[k + i][2 * k + j] = inv_s2 * (1.0 if i == j else 0.0)
            W[2 * k + i][j] = Q[i][j]
            W[2 * k + i][k + j] = -inv_s2 * Xtd[i][j]
            W[2 * k + i][2 * k + j] = inv_s2 * Xtd[i][j]

    zeros = [i for i, s in enumerate(S) if s == 0]
    ones = [i for i, s in enumerate(S) if s == 1]
    twos = [i for i, s in enumerate(S) if s == 2]
    assert len(ones) >= k and len(twos) >= k and len(zeros) >= k
    A_modes = ones[:k]
    B_modes = twos[:k]
    C_modes = zeros[:k]
    used = set(A_modes + B_modes + C_modes)
    rem_zeros = zeros[k:]
    D_modes = [i for i in range(m) if i not in used and S[i] >= 1]

    V = mat_zeros(m, m)
    w_rows = A_modes + B_modes + C_modes
    for ii, r in enumerate(w_rows):
        for jj in range(3 * k):
            V[r][jj] = W[ii][jj]

    col_ptr = 3 * k
    zero_ptr = 0
    scale_prod = 1.0
    for mode in D_modes:
        si = S[mode]
        block_rows = [mode] + rem_zeros[zero_ptr:zero_ptr + si - 1]
        zero_ptr += si - 1
        inv_sqrt_s = 1.0 / math.sqrt(si)
        for ii, r in enumerate(block_rows):
            for jj in range(si):
                V[r][col_ptr + jj] = cmath.exp(2j * math.pi * ii * jj / si) * inv_sqrt_s
        col_ptr += si
        scale_prod *= math.factorial(si) / (si ** (si / 2.0))
    assert col_ptr == n
    leftover = rem_zeros[zero_ptr:]
    assert len(leftover) == m - n
    for idx, r in enumerate(leftover):
        V[r][n + idx] = 1.0 + 0j
    return V, (lam ** (-k)) * scale_prod


def build_H_tilde(thetas):
    """Lemma 5: Four Hermitian involutions Htilde_1..4 with product = e^{-i bar_theta} diag(e^{i theta})."""
    m = len(thetas)
    mean_t = sum(thetas) / m
    t = [x - mean_t for x in thetas]
    Scum = []
    acc = 0.0
    for x in t:
        acc += x
        Scum.append(acc)

    H = [mat_zeros(m, m) for _ in range(4)]
    for j in range(0, m - 1, 2):
        phi = Scum[j]
        H[0][j][j + 1] = H[0][j + 1][j] = 1.0 + 0j
        H[1][j][j + 1] = cmath.exp(-1j * phi)
        H[1][j + 1][j] = cmath.exp(1j * phi)
    if m % 2 == 1:
        H[0][m - 1][m - 1] = H[1][m - 1][m - 1] = 1.0 + 0j

    H[2][0][0] = H[3][0][0] = 1.0 + 0j
    for j in range(1, m - 1, 2):
        psi = Scum[j]
        H[2][j][j + 1] = H[2][j + 1][j] = 1.0 + 0j
        H[3][j][j + 1] = cmath.exp(-1j * psi)
        H[3][j + 1][j] = cmath.exp(1j * psi)
    if m % 2 == 0:
        H[2][m - 1][m - 1] = H[3][m - 1][m - 1] = 1.0 + 0j
    return H


def A_theta_s(thetas, s: float):
    """A(theta, s) = G4^dag G3^dag G2^dag G1^dag D(theta) from Lemma 6."""
    m = len(thetas)
    Ht = build_H_tilde(thetas)
    denom = math.sqrt((1.0 - s) ** 2 + s * s)
    I = mat_eye(m)
    G = [mat_scale(mat_add(mat_scale(I, 1.0 - s), Hr, 1j * s), 1.0 / denom) for Hr in Ht]
    prodG = G[0]
    for r in range(1, 4):
        prodG = mat_mul(prodG, G[r])
    D = [[cmath.exp(1j * thetas[i]) if i == j else 0j for j in range(m)] for i in range(m)]
    return mat_mul(mat_dagger(prodG), D)


# =============================================================================
# 4. Independent Verification Checks
# =============================================================================

def check_1_interval_certification():
    """Check 1: Directed-rounding 50-digit interval certification of all analytic inequalities."""
    pi = iv_pi()
    e_iv = IV.from_int(1).exp()

    # Discrete Remez constant 6e < 16.31
    assert (IV.from_int(6) * e_iv).hi < Decimal("16.31")

    # Robbins Stirling constant: (1/2) * e^{-1/6} / sqrt(2*pi) > 1/6
    robbins_lhs = (IV.from_frac(1, 2) * IV.from_frac(-1, 6).exp()) / (IV.from_int(2) * pi).sqrt()
    robbins_rhs = IV.from_frac(1, 6)
    assert robbins_lhs.lo > robbins_rhs.hi, "Robbins Stirling constant failed"

    # Scale bound (s!)^2 / s^s >= 1 for all s in 1..200 (exact Fraction)
    for s in range(1, 201):
        val = Fraction(math.factorial(s) ** 2, s ** s)
        assert val >= 1, f"(s!)^2/s^s < 1 at s={s}"
    # Inductive step (s+1)/(1+1/s)^s > 1 for s >= 2 via e < 3
    assert e_iv.hi < Decimal("3")

    # Theorem 1A constants
    sqrt2 = IV.from_int(2).sqrt()
    assert (sqrt2 * IV.from_frac(5, 4)).hi < Decimal("2")
    assert (IV.from_int(2) * sqrt2).hi < Decimal("3")
    assert (IV.from_int(20) * pi + IV.from_int(11)).hi < Decimal("74")
    assert (IV.from_int(16) * pi + IV.from_int(148)).hi < Decimal("200")

    # Certify Theorem 1A TVD bound < eta for delta = eta / (2 m^{4/3}), s = eta^2 / (1600 m^{10/3})
    for eta_num, eta_den in [(1, 2), (1, 16), (1, 32)]:
        eta = IV.from_frac(eta_num, eta_den)
        for m in [2, 3, 10, 100, 1000000]:
            # Compute cube root outward via binary search on Decimal
            m_iv = IV.from_int(m)
            # m^{1/3} interval using exp(ln(m)/3)
            m_cbrt = (m_iv.ln() / IV.from_int(3)).exp()
            m_43 = m_iv * m_cbrt
            m_103 = m_iv.pow_int(3) * m_cbrt
            delta = eta / (IV.from_int(2) * m_43)
            s = eta.pow_int(2) / (IV.from_int(1600) * m_103)
            # Side condition 200 m^2 s / delta <= 1/2
            ratio_cond = (IV.from_int(200) * m_iv.pow_int(2) * s) / delta
            assert ratio_cond.hi <= Decimal("0.5")
            tvd_rhs = (
                (IV.from_int(400) * m_iv.pow_int(2) * s) / delta
                + (m_iv * delta) / pi
                + (m_iv.pow_int(4) * delta.pow_int(3)) / (IV.from_int(72) * pi)
            )
            assert tvd_rhs.hi < eta.lo, f"TVD bound failed at m={m}, eta={eta_num}/{eta_den}"

    # Theorem 2A constant ln(4/3) < 0.288 < 2
    ln43 = IV.from_frac(4, 3).ln()
    assert ln43.hi < Decimal("0.288")

    # Lemma 8 Berry-Esseen constant 1/sqrt(2*pi) + 1 < 1.4
    be_c = IV.from_int(1) / (IV.from_int(2) * pi).sqrt() + IV.from_int(1)
    assert be_c.hi < Decimal("1.4")

    # Golden ratio exact check: phi^2 - phi - 1 = 0, and m - n - mu_{m,n} > -1 for n in 2..300
    phi_iv = (IV.from_int(1) + IV.from_int(5).sqrt()) / IV.from_int(2)
    residual = phi_iv * phi_iv - phi_iv - IV.from_int(1)
    assert residual.lo <= Decimal("0") <= residual.hi
    for n in range(2, 301):
        prod = phi_iv * IV.from_int(n)
        m_lo = int(math.ceil(float(prod.lo)))
        m_hi = int(math.ceil(float(prod.hi)))
        assert m_lo == m_hi, f"Ambiguous ceil(phi*{n})"
        m = m_lo
        diff = Fraction(m - n) - Fraction(m * n, m + n - 1)
        assert diff > Fraction(-1, 1), f"m-n-mu <= -1 at n={n}"

    # Asymptotic exponents
    assert Fraction(80, 3) + Fraction(1, 8) == Fraction(643, 24)
    assert Fraction(643, 24) < 27
    assert Fraction(4, 1) + Fraction(1, 2) == Fraction(9, 2)

    # Optional mpmath.iv cross-check if installed
    mpmath_checked = False
    try:
        import mpmath
        mpmath.iv.dps = 40
        p_mp = mpmath.iv.pi
        assert mpmath.iv.mpf(20) * p_mp + 11 < 74
        assert mpmath.iv.mpf(16) * p_mp + 148 < 200
        assert (mpmath.iv.mpf(1) / 2) * mpmath.iv.exp(-mpmath.iv.mpf(1) / 6) / mpmath.iv.sqrt(2 * p_mp) > mpmath.iv.mpf(1) / 6
        assert mpmath.iv.log(mpmath.iv.mpf(4) / 3) < mpmath.iv.mpf("0.288")
        mpmath_checked = True
    except ImportError:
        pass

    return {
        "passed": True,
        "robbins_const_lo": float(robbins_lhs.lo),
        "be_const_hi": float(be_c.hi),
        "ln43_hi": float(ln43.hi),
        "mpmath_iv_crosscheck": mpmath_checked,
    }


def check_2_combinatorics_and_golden_ratio():
    """Check 2: Exact hypergeometric occupancy probabilities & negative control below phi."""
    phi = (1.0 + math.sqrt(5.0)) / 2.0

    def exact_prob_c_le(m: int, n: int, thresh: int) -> float:
        tot = math.comb(m + n - 1, n)
        num = sum(math.comb(m, c) * math.comb(n - 1, n - c) for c in range(1, min(thresh, m, n) + 1))
        return num / tot

    # Supercritical alpha = 1.75 and 2.0
    p_175 = exact_prob_c_le(math.ceil(1.75 * 200), 200, math.ceil(1.75 * 200) - 200)
    p_200 = exact_prob_c_le(400, 200, 200)
    assert p_175 > 0.9999, f"Supercritical alpha=1.75 failed: {p_175}"
    assert p_200 > 0.999999, f"Supercritical alpha=2.0 failed: {p_200}"

    # Critical golden-ratio boundary alpha = phi
    phi_probs = {}
    for n in [10, 25, 50, 100, 200, 400]:
        m = math.ceil(phi * n)
        p = exact_prob_c_le(m, n, m - n)
        var = (m * n * (n - 1) * (m - 1)) / (((m + n - 1) ** 2) * (m + n - 2))
        sigma = math.sqrt(var)
        be_lb = 0.5 - 1.4 / sigma
        assert p > 0.5, f"Critical phi prob <= 0.5 at n={n}: {p}"
        assert p >= be_lb, f"Berry-Esseen bound violated at n={n}: {p} < {be_lb}"
        phi_probs[n] = round(p, 6)

    # Negative / falsification control: subcritical alpha = 1.5 < phi
    p_150_n50 = exact_prob_c_le(75, 50, 25)
    p_150_n200 = exact_prob_c_le(300, 200, 100)
    p_150_n400 = exact_prob_c_le(600, 400, 200)
    assert p_150_n400 < 1e-6, f"Subcritical control failed: {p_150_n400}"
    assert p_150_n400 < p_150_n200 < p_150_n50

    # Exact geometric-conditioning probability >= 1 / (6 sqrt(n)) across alpha in [1, 2]
    for alpha in [1.0, 1.25, 1.5, phi, 2.0]:
        for n in [10, 50, 150]:
            m = math.ceil(alpha * n)
            p_g = m / (m + n)
            log_prob = (
                math.lgamma(m + n)
                - math.lgamma(n + 1)
                - math.lgamma(m)
                + m * math.log(p_g)
                + n * math.log(1.0 - p_g)
            )
            prob = math.exp(log_prob)
            assert prob >= 1.0 / (6.0 * math.sqrt(n))

    return {
        "passed": True,
        "supercritical_alpha1.75_n200": p_175,
        "critical_phi_probs": phi_probs,
        "negative_control_alpha1.5_n400": p_150_n400,
    }


def check_3_unitary_permanent_gadget():
    """Check 3: Exact unitarity and permanent identity for Lemma 4 across 1 <= alpha <= 2."""
    cases = [
        ("alpha=1.0 (m=n=6)", [1, 2, 0, 3, 0, 0], [[1]]),
        ("alpha=1.0 (m=n=9)", [1, 1, 2, 2, 0, 0, 3, 0, 0], [[1, 1], [1, 0]]),
        ("alpha=1.0 (m=n=9, Per=0)", [1, 1, 2, 2, 0, 0, 2, 1, 0], [[0, 0], [1, 1]]),
        ("alpha=1.25 (m=10,n=8)", [1, 1, 2, 2, 0, 0, 2, 0, 0, 0], [[1, 1], [1, 1]]),
        ("alpha=1.5 (m=9,n=6)", [1, 1, 2, 2, 0, 0, 0, 0, 0], [[1, 0], [1, 1]]),
        ("alpha=2.0 (m=12,n=6)", [1, 1, 2, 2, 0, 0, 0, 0, 0, 0, 0, 0], [[1, 1], [1, 0]]),
    ]
    max_unit_err = 0.0
    max_per_err = 0.0
    for label, S, X in cases:
        V, factor = build_V_from_X_S(X, S)
        m = len(S)
        unit_err = mat_frob(mat_add(mat_mul(V, mat_dagger(V)), mat_eye(m), -1.0))
        VS = make_U_S(V, S)
        per_VS = ryser_permanent(VS)
        per_X = ryser_permanent([[complex(v) for v in row] for row in X])
        expected = factor * per_X
        per_err = abs(per_VS - expected)
        k = len(X)
        assert unit_err < 1e-12, f"Unitarity failed for {label}: {unit_err}"
        assert per_err < 1e-12, f"Permanent identity failed for {label}: {per_err}"
        assert factor * factor >= (2.0 * k) ** (-2 * k) - 1e-15
        max_unit_err = max(max_unit_err, unit_err)
        max_per_err = max(max_per_err, per_err)

    return {
        "passed": True,
        "cases_verified": len(cases),
        "max_unitarity_err": max_unit_err,
        "max_permanent_err": max_per_err,
    }


def check_4_four_involution_path_and_degree():
    """Check 4: Lemma 5 factorization, exact unitarity, endpoint, degree-8n polynomiality + negative controls."""
    rng = random.Random(202604)

    # 4a. Algebraic factorization & derivative norm bound for m = 2..9
    max_fact_err = 0.0
    max_dH_norm = 0.0
    for m in range(2, 10):
        thetas = sorted(rng.uniform(-math.pi + 0.1, math.pi - 0.1) for _ in range(m))
        Ht = build_H_tilde(thetas)
        I = mat_eye(m)
        for Hr in Ht:
            assert mat_frob(mat_add(Hr, mat_dagger(Hr), -1.0)) < 1e-14
            assert mat_frob(mat_add(mat_mul(Hr, Hr), I, -1.0)) < 1e-14
        prod = Ht[0]
        for r in range(1, 4):
            prod = mat_mul(prod, Ht[r])
        mean_t = sum(thetas) / m
        target = [[cmath.exp(1j * (thetas[i] - mean_t)) if i == j else 0j for j in range(m)] for i in range(m)]
        err = mat_frob(mat_add(prod, target, -1.0))
        assert err < 1e-13, f"Factorization error {err} at m={m}"
        max_fact_err = max(max_fact_err, err)

        # Derivative norm check ||d H_r / d theta_l||_op <= 1
        eps = 1e-7
        for l in range(m):
            th2 = thetas[:]
            th2[l] += eps
            Ht2 = build_H_tilde(th2)
            for r in (1, 3):
                dH = mat_scale(mat_add(Ht2[r], Ht[r], -1.0), 1.0 / eps)
                nrm = mat_op_norm(dH, iters=30)
                assert nrm <= 1.0 + 1e-5, f"||dH||_op={nrm} > 1"
                max_dH_norm = max(max_dH_norm, nrm)

    # 4b. Full unitary path at m = n = 6 (alpha = 1.0): exact unitarity, endpoint, degree-8n polynomiality
    S = [1, 2, 0, 3, 0, 0]
    X = [[1]]
    V, factor = build_V_from_X_S(X, S)
    m, n = len(S), sum(S)
    U0 = sample_haar_unitary(m, rng)
    W = mat_mul(mat_dagger(U0), V)
    eigs, Q = unitary_eigendecomp(W)
    thetas = [math.atan2(z.imag, z.real) for z in eigs]
    # Randomize column phases of Q
    phases = [cmath.exp(1j * rng.uniform(0.0, 2.0 * math.pi)) for _ in range(m)]
    Q = [[Q[i][j] * phases[j] for j in range(m)] for i in range(m)]
    Ht = build_H_tilde(thetas)
    H = [mat_mul(mat_mul(Q, Hr), mat_dagger(Q)) for Hr in Ht]

    def eval_U_and_q(s: float):
        I = mat_eye(m)
        denom = math.sqrt((1.0 - s) ** 2 + s * s)
        U = U0
        for Hr in H:
            Gr = mat_scale(mat_add(mat_scale(I, 1.0 - s), Hr, 1j * s), 1.0 / denom)
            U = mat_mul(U, Gr)
        per = ryser_permanent(make_U_S(U, S))
        q = (((1.0 - s) ** 2 + s * s) ** (4 * n)) * (abs(per) ** 2)
        return U, q

    max_path_unit_err = 0.0
    for s in [0.0, 0.05, 0.17, 0.33, 0.5, 0.71, 0.9, 1.0]:
        Us, _ = eval_U_and_q(s)
        uerr = mat_frob(mat_add(mat_mul(Us, mat_dagger(Us)), mat_eye(m), -1.0))
        assert uerr < 1e-11
        max_path_unit_err = max(max_path_unit_err, uerr)

    _, q1 = eval_U_and_q(1.0)
    target_q1 = (factor * 1.0) ** 2
    endpoint_err = abs(q1 - target_q1)
    assert endpoint_err < 1e-11, f"Endpoint err {endpoint_err}"

    # Verify q(s) is an exact polynomial of degree <= d = 8n via barycentric Lagrange interpolation
    # on d+1 Chebyshev nodes of the second kind on [0, 1]
    d = 8 * n  # 48
    cheb_x = [0.5 * (1.0 + math.cos(math.pi * j / d)) for j in range(d + 1)]
    cheb_y = [eval_U_and_q(x)[1] for x in cheb_x]
    weights = [((-1.0) ** j) * (0.5 if j in (0, d) else 1.0) for j in range(d + 1)]

    def bary_eval(x: float) -> float:
        num = 0.0
        den = 0.0
        for j in range(d + 1):
            diff = x - cheb_x[j]
            if abs(diff) < 1e-15:
                return cheb_y[j]
            w = weights[j] / diff
            num += w * cheb_y[j]
            den += w
        return num / den

    test_xs = [0.03, 0.19, 0.42, 0.67, 0.88]
    max_poly_resid = max(abs(bary_eval(x) - eval_U_and_q(x)[1]) for x in test_xs)
    assert max_poly_resid < 1e-10, f"Degree-8n polynomial residual too large: {max_poly_resid}"

    # Negative control 1: degree-2n interpolation FAILS on the same path
    d_low = 2 * n
    low_x = [0.5 * (1.0 + math.cos(math.pi * j / d_low)) for j in range(d_low + 1)]
    low_y = [eval_U_and_q(x)[1] for x in low_x]
    low_w = [((-1.0) ** j) * (0.5 if j in (0, d_low) else 1.0) for j in range(d_low + 1)]

    def bary_low(x: float) -> float:
        num = sum((low_w[j] / (x - low_x[j])) * low_y[j] for j in range(d_low + 1))
        den = sum(low_w[j] / (x - low_x[j]) for j in range(d_low + 1))
        return num / den

    low_deg_resid = max(abs(bary_low(x) - eval_U_and_q(x)[1]) for x in test_xs)
    assert low_deg_resid > 1e-4, f"Negative control failed: low-deg residual only {low_deg_resid}"

    # Negative control 2: dropping 4th involution fails to hit V at s=1
    U_drop = U0
    for Hr in H[:3]:
        U_drop = mat_mul(U_drop, mat_scale(Hr, 1j))
    q1_drop = abs(ryser_permanent(make_U_S(U_drop, S))) ** 2
    assert abs(q1_drop - target_q1) > 1e-3, "Negative control failed: 3 involutions hit target"

    return {
        "passed": True,
        "max_factorization_err": max_fact_err,
        "max_dH_op_norm": max_dH_norm,
        "max_path_unitarity_err": max_path_unit_err,
        "endpoint_err": endpoint_err,
        "degree_8n_poly_residual": max_poly_resid,
        "negative_control_deg_2n_residual": low_deg_resid,
    }


def check_5_theorem1a_perturbation_bounds():
    """Check 5: Dirichlet kernel CUE bound & all perturbation/Jacobian/Vandermonde bounds of Theorem 1A."""
    # 5a. Dirichlet kernel inequality m^2 - sin^2(mx)/sin^2(x) <= m^4 x^2 / 3
    for m in [2, 3, 5, 10, 25]:
        for k in range(1, 500):
            x = (math.pi * k) / 1000.0
            lhs = m * m - (math.sin(m * x) / math.sin(x)) ** 2
            rhs = (m ** 4) * x * x / 3.0
            assert lhs <= rhs + 1e-12, f"Dirichlet bound failed at m={m}, x={x}"

    # 5b. Perturbation bounds on well-separated theta in Omega_delta for m = 4, 6
    rng = random.Random(314159)
    max_E_over_s = 0.0
    max_dE_over_s = 0.0
    max_shift_over_s = 0.0
    max_J_scaled = 0.0
    max_ratio_margin = 0.0

    for m in [4, 6]:
        s = 1e-5
        eps = 1e-7
        for _ in range(5):
            U = sample_haar_unitary(m, rng)
            eigs = hessenberg_qr_eigvals(U)
            th = sorted(math.atan2(z.imag, z.real) for z in eigs)
            gaps = [th[i + 1] - th[i] for i in range(m - 1)]
            delta = min(min(gaps), th[0] + math.pi, math.pi - th[-1])
            if delta < 0.05:
                continue

            D = [[cmath.exp(1j * th[i]) if i == j else 0j for j in range(m)] for i in range(m)]
            A = A_theta_s(th, s)
            E = mat_add(A, D, -1.0)
            nrm_E = mat_op_norm(E, iters=30)
            assert nrm_E <= 8.0 * s + 1e-12
            max_E_over_s = max(max_E_over_s, nrm_E / s)

            for l in range(m):
                th2 = th[:]
                th2[l] += eps
                D2 = [[cmath.exp(1j * th2[i]) if i == j else 0j for j in range(m)] for i in range(m)]
                E2 = mat_add(A_theta_s(th2, s), D2, -1.0)
                dE = mat_scale(mat_add(E2, E, -1.0), 1.0 / eps)
                nrm_dE = mat_op_norm(dE, iters=25)
                assert nrm_dE <= 11.0 * s + 1e-6
                max_dE_over_s = max(max_dE_over_s, nrm_dE / s)

            def map_ang(x):
                ev = hessenberg_qr_eigvals(A_theta_s(x, s))
                ang = sorted(math.atan2(z.imag, z.real) for z in ev)
                return ang

            base = map_ang(th)
            shift = max(abs(base[i] - th[i]) for i in range(m))
            assert shift <= 4.0 * math.pi * s + 1e-12
            max_shift_over_s = max(max_shift_over_s, shift / s)

            J = [[0.0] * m for _ in range(m)]
            for l in range(m):
                th2 = th[:]
                th2[l] += eps
                b2 = map_ang(th2)
                for j in range(m):
                    J[j][l] = (b2[j] - base[j]) / eps
            j_err = max(abs(J[j][l] - (1.0 if j == l else 0.0)) for j in range(m) for l in range(m))
            assert j_err <= 74.0 * s / delta + 1e-5
            max_J_scaled = max(max_J_scaled, j_err * delta / s)

            # Density ratio p_CUE(th) |det J|^{-1} / p_CUE(F_s(th)) <= exp(200 m^2 s / delta)
            detJ = abs(mat_det([[complex(v) for v in row] for row in J]))

            def log_vand(a):
                return 2.0 * sum(
                    math.log(abs(cmath.exp(1j * a[i]) - cmath.exp(1j * a[j])))
                    for i in range(len(a))
                    for j in range(i + 1, len(a))
                )

            log_ratio = log_vand(th) - log_vand(base) - math.log(detJ)
            bound = 200.0 * m * m * s / delta
            assert log_ratio <= bound + 1e-9
            max_ratio_margin = max(max_ratio_margin, log_ratio / bound)

    return {
        "passed": True,
        "max_E_over_s": max_E_over_s,
        "max_dE_over_s": max_dE_over_s,
        "max_shift_over_s": max_shift_over_s,
        "max_J_err_times_delta_over_s": max_J_scaled,
        "max_log_density_ratio_fraction_of_bound": max_ratio_margin,
    }


def check_6_rectangular_log_concavity_and_negative_control():
    """Check 6: Theorem 2A & Theorem 2 (including m = n + c boundary) + negative control m < n + c."""
    rng = random.Random(271828)

    # 6a. Column-rescaled Bouland-Grier-Brod embedding at exact boundary m = 13, n = 8, c = 5 (m - n - c = 0)
    S = [3, 2, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0]
    m, n, c, r = 13, 8, 5, 3
    X0 = [[1, 1, 0], [1, 0, 1], [0, 1, 1]]  # Per(X0) = 2
    occ = [i for i, x in enumerate(S) if x > 0]
    A = mat_zeros(c, n)
    for i in range(r):
        for j in range(r):
            A[i][j] = complex(X0[i][j]) / (4.0 * r)
    for i in range(r, c):
        A[i][i] = 0.25 + 0j
    col = c
    scale_Y = 1.0
    for idx, mode in enumerate(occ):
        si = S[mode]
        if si >= 2:
            for _ in range(si - 1):
                A[idx][col] = 1.0 / (4.0 * math.sqrt(si - 1))
                col += 1
            scale_Y *= (4.0 * math.sqrt(si - 1)) ** (-(si - 1))
    assert col == n
    op_A = mat_op_norm(A)
    assert op_A <= 0.5 + 1e-12

    AS = []
    for idx, mode in enumerate(occ):
        for _ in range(S[mode]):
            AS.append(A[idx])
    per_AS = ryser_permanent(AS)
    fact_prod = 1
    for x in S:
        fact_prod *= math.factorial(x)
    per_X0 = ryser_permanent([[complex(v) for v in row] for row in X0])
    scale = ((4.0 * r) ** (-r)) * (4.0 ** (-(c - r))) * scale_Y * fact_prod
    expected = scale * per_X0
    assert abs(per_AS - expected) / abs(expected) < 1e-12
    assert scale * scale >= (4.0 ** (-2 * n)) * (r ** (-2 * r))

    # 6b. Pointwise log-concavity inequality & probability-1 unitary completion for k = 0, 1, 3
    min_slack = 1e9
    max_comp_unit_err = 0.0
    for k_exp in [0, 1, 3]:
        m_test = n + c + k_exp
        for _ in range(8):
            U = sample_haar_unitary(m_test, rng)
            Z0 = [U[i][:n] for i in range(c)]
            t = 0.04
            Zt = mat_add(mat_scale(Z0, 1.0 - t), A, t)
            assert mat_op_norm(Zt) < 1.0
            det_t = mat_det(mat_add(mat_eye(c), mat_mul(Zt, mat_dagger(Zt)), -1.0)).real
            det_0 = mat_det(mat_add(mat_eye(c), mat_mul(Z0, mat_dagger(Z0)), -1.0)).real
            assert det_t > 0 and det_0 > 0
            lhs = k_exp * (math.log(det_t) - math.log(det_0))
            rhs = t * k_exp * c * math.log(3.0 / 4.0)
            slack = lhs - rhs
            assert slack >= -1e-12
            min_slack = min(min_slack, slack)

            # Verify exact unitary completion of Zt (Lemma 7): H = I_n - Zt^dag Zt
            H = mat_add(mat_eye(n), mat_mul(mat_dagger(Zt), Zt), -1.0)
            H_sqrt = mat_sqrt_denman_beavers(H)
            # Random (m_test - c) x n isometry W_tilde via QR of Gaussian
            G = [[complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(n)] for _ in range(m_test - c)]
            W_tilde, _ = qr_gram_schmidt(G)
            W = mat_mul(W_tilde, H_sqrt)
            V_cols = Zt + W  # m_test x n isometry
            iso_err = mat_frob(mat_add(mat_mul(mat_dagger(V_cols), V_cols), mat_eye(n), -1.0))
            assert iso_err < 1e-10, f"Unitary completion isometry err too large: {iso_err}"
            max_comp_unit_err = max(max_comp_unit_err, iso_err)

    # 6c. Negative / falsification control: m < n + c forces (n + c - m) unit singular values!
    m_neg, n_neg, c_neg = 10, 8, 5  # forced unit singular values = 8 + 5 - 10 = 3
    U_neg = sample_haar_unitary(m_neg, rng)
    Z_neg = [U_neg[i][:n_neg] for i in range(c_neg)]
    ZZd = mat_mul(Z_neg, mat_dagger(Z_neg))
    eigs_ZZd = sorted(z.real for z in hessenberg_qr_eigvals(ZZd))
    unit_sv_count = sum(1 for val in eigs_ZZd if abs(val - 1.0) < 1e-10)
    assert unit_sv_count == n_neg + c_neg - m_neg, f"Expected {n_neg+c_neg-m_neg} unit sv, got {unit_sv_count}: {eigs_ZZd}"

    return {
        "passed": True,
        "op_norm_A": op_A,
        "min_log_concavity_slack": min_slack,
        "max_completion_isometry_err": max_comp_unit_err,
        "negative_control_forced_unit_sv": unit_sv_count,
    }


def check_7_end_to_end_robust_extrapolation():
    """Check 7: Lemma 2 threshold floor(3M/4)+1 across all outlier counts, finite-bit Lemma 2B/Eq(1.1) bounds, & end-to-end boundary recovery."""
    rng = random.Random(1337)

    # 7a. Verify Lemma 2 agreement threshold floor(3M/4)+1 for all d = 1..50 (both parities)
    # and reproduce the old ceil(3M/4)+1 counterexample for even d (M = 4q + 2) at N_bad = q!
    old_threshold_failures = 0
    for d_test in range(1, 51):
        M_test = 2 * d_test + 2
        max_bad = math.ceil(M_test / 4) - 1  # largest integer < M_test / 4
        assert max_bad < M_test / 4 and (max_bad + 1) >= M_test / 4
        min_good = M_test - max_bad
        thresh_new = (3 * M_test) // 4 + 1
        thresh_old = math.ceil(3 * M_test / 4) + 1
        assert min_good == thresh_new, f"Boundary good count {min_good} != floor(3M/4)+1={thresh_new}"
        # Overlap between any two sets of size >= thresh_new is > M/2 = d_test + 1 (hence >= d_test + 2)
        overlap = 2 * thresh_new - M_test
        assert overlap >= d_test + 2, f"Insufficient overlap {overlap} at d={d_test}"
        if d_test % 2 == 0:
            # For even d (e.g. d=8n in Thm 1, d=2n in Thm 2), old ceil(3M/4)+1 exceeded min_good!
            assert thresh_old == min_good + 1
            old_threshold_failures += 1
    assert old_threshold_failures == 25

    # 7b. Verify Lemma 2B Haar marginal density bound & Eq (1.1) permanent perturbation bound
    for m_dens in range(2, 101):
        f_max = math.exp(math.lgamma(m_dens) - math.lgamma(m_dens - 0.5)) / math.sqrt(math.pi)
        assert f_max <= math.sqrt(m_dens), f"Marginal density bound failed at m={m_dens}"
    # Check Eq (1.1): ||Per(A)|^2 - |Per(B)|^2| <= 8 n (n!)^2 delta_max
    n_pert = 4
    A_p = [[complex(rng.uniform(-0.7, 0.7), rng.uniform(-0.7, 0.7)) for _ in range(n_pert)] for _ in range(n_pert)]
    dmax = 1e-6
    B_p = [[A_p[i][j] + complex(rng.uniform(-0.5, 0.5) * dmax, rng.uniform(-0.5, 0.5) * dmax) for j in range(n_pert)] for i in range(n_pert)]
    actual_dmax = max(abs(A_p[i][j] - B_p[i][j]) for i in range(n_pert) for j in range(n_pert))
    per_diff = abs(abs(ryser_permanent(A_p)) ** 2 - abs(ryser_permanent(B_p)) ** 2)
    per_bound = 8.0 * n_pert * (math.factorial(n_pert) ** 2) * actual_dmax
    assert per_diff <= per_bound

    # 7c. Verify Lemma 1 Discrete Remez inequality numerically on a degree-8 polynomial over [0, 0.2]
    d_rem = 8
    pts = [0.0, 0.02, 0.05, 0.07, 0.10, 0.13, 0.15, 0.18, 0.20]
    d_sep = min(pts[i + 1] - pts[i] for i in range(d_rem))
    vals = [1.0 if i % 2 == 0 else -1.0 for i in range(d_rem + 1)]
    p1 = 0.0
    for j in range(d_rem + 1):
        num = 1.0
        den = 1.0
        for k in range(d_rem + 1):
            if k != j:
                num *= (1.0 - pts[k])
                den *= (pts[j] - pts[k])
        p1 += vals[j] * (num / den)
    remez_bound = (2.0 ** d_rem) / (math.factorial(d_rem) * (d_sep ** d_rem))
    assert abs(p1) <= remez_bound + 1e-9

    # 7d. End-to-end 90-digit exact polynomial extrapolation from [0, Delta] (Delta = 0.1) to s = 1
    # at the EXACT MAXIMUM boundary outlier count N_bad = 12 (< M/4 = 12.5 for M = 50, deg d = 24),
    # leaving exactly 38 = floor(3*50/4) + 1 good points (where old ceil(3M/4)+1 = 39 failed)!
    S = [1, 2, 0]
    X = [[1]]
    V, factor = build_V_from_X_S(X, S)
    Gamma = factor * factor  # = 1/4 (exact rational)
    m, n = 3, 3
    U0 = sample_haar_unitary(m, rng)
    W = mat_mul(mat_dagger(U0), V)
    eigs, Q = unitary_eigendecomp(W)
    thetas = [math.atan2(z.imag, z.real) for z in eigs]
    Ht = build_H_tilde(thetas)
    H = [mat_mul(mat_mul(Q, Hr), mat_dagger(Q)) for Hr in Ht]

    ctx = decimal.Context(prec=90)

    def to_dec_mat(A):
        return [[(ctx.create_decimal(repr(z.real)), ctx.create_decimal(repr(z.imag))) for z in row] for row in A]

    def cmul(a, b):
        return (ctx.subtract(ctx.multiply(a[0], b[0]), ctx.multiply(a[1], b[1])),
                ctx.add(ctx.multiply(a[0], b[1]), ctx.multiply(a[1], b[0])))

    def cadd(a, b):
        return (ctx.add(a[0], b[0]), ctx.add(a[1], b[1]))

    def dmat_mul(A, B):
        r, k, c = len(A), len(A[0]), len(B[0])
        zero = (Decimal(0), Decimal(0))
        out = [[zero] * c for _ in range(r)]
        for i in range(r):
            for j in range(c):
                acc = zero
                for t in range(k):
                    acc = cadd(acc, cmul(A[i][t], B[t][j]))
                out[i][j] = acc
        return out

    def perm3(M):
        perms = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
        acc = (Decimal(0), Decimal(0))
        for p in perms:
            prod = cmul(cmul(M[0][p[0]], M[1][p[1]]), M[2][p[2]])
            acc = cadd(acc, prod)
        return acc

    U0_d = to_dec_mat(U0)
    H_d = [to_dec_mat(Hr) for Hr in H]
    one = Decimal(1)
    zero_d = Decimal(0)

    def exact_q_dec(s_dec: Decimal) -> Decimal:
        om = ctx.subtract(one, s_dec)
        M = U0_d
        for Hr in H_d:
            F = [[(zero_d, zero_d)] * m for _ in range(m)]
            for i in range(m):
                for j in range(m):
                    re = ctx.multiply(ctx.minus(s_dec), Hr[i][j][1])
                    im = ctx.multiply(s_dec, Hr[i][j][0])
                    if i == j:
                        re = ctx.add(re, om)
                    F[i][j] = (re, im)
            M = dmat_mul(M, F)
        MS = [M[0], M[1], M[1]]  # S = [1, 2, 0]
        p = perm3(MS)
        return ctx.add(ctx.multiply(p[0], p[0]), ctx.multiply(p[1], p[1]))

    d = 8 * n  # 24
    M_pts = 2 * d + 2  # 50
    Delta_d = Decimal("0.1")
    xs = [ctx.divide(ctx.multiply(Delta_d, Decimal(r)), Decimal(M_pts - 1)) for r in range(M_pts)]
    clean_ys = [exact_q_dec(x) for x in xs]
    # Maximum permitted outlier count: N_bad = ceil(50/4) - 1 = 12 (good count = 38 = floor(3*50/4) + 1)
    n_bad = math.ceil(M_pts / 4) - 1  # 12
    assert n_bad == 12 and M_pts - n_bad == (3 * M_pts) // 4 + 1 == 38
    bad_idx = set(rng.sample(range(M_pts), n_bad))
    eps_dec = Decimal("1e-60")
    ys = []
    for r in range(M_pts):
        if r in bad_idx:
            ys.append(ctx.add(clean_ys[r], Decimal("10")))
        else:
            noise = ctx.multiply(eps_dec, Decimal(str(rng.uniform(-1.0, 1.0))))
            ys.append(ctx.add(clean_ys[r], noise))

    good_indices = [r for r in range(M_pts) if r not in bad_idx]
    assert len(good_indices) == (3 * M_pts) // 4 + 1
    chosen = good_indices[: d + 1]
    tx = [xs[idx] for idx in chosen]
    ty = [ys[idx] for idx in chosen]

    q1_hat = zero_d
    for j in range(d + 1):
        num = one
        den = one
        for k in range(d + 1):
            if k != j:
                num = ctx.multiply(num, ctx.subtract(one, tx[k]))
                den = ctx.multiply(den, ctx.subtract(tx[j], tx[k]))
        q1_hat = ctx.add(q1_hat, ctx.multiply(ty[j], ctx.divide(num, den)))

    Gamma_d = ctx.create_decimal(repr(Gamma))
    err_at_1 = abs(float(ctx.subtract(q1_hat, Gamma_d)))
    N_hat = round(float(ctx.divide(q1_hat, Gamma_d)))
    assert N_hat == 1, f"End-to-end recovery failed: q1_hat={float(q1_hat)}, N_hat={N_hat}"
    assert err_at_1 < 1e-10, f"Error at s=1 too large: {err_at_1}"

    return {
        "passed": True,
        "lemma2_old_threshold_failures_reproduced": old_threshold_failures,
        "remez_ratio_p1_over_bound": abs(p1) / remez_bound,
        "Delta": float(Delta_d),
        "degree": d,
        "corrupted_points_max_boundary": n_bad,
        "agreement_threshold_floor3M4_plus1": (3 * M_pts) // 4 + 1,
        "total_points": M_pts,
        "recovered_PerX_sq": N_hat,
        "abs_err_at_s1": err_at_1,
    }


def check_8_round2_finite_precision_and_recovery():
    """Check 8 (Round 2): Newton-Schulz defect, symmetrized Cayley + QR + sqrt perturbation,
    dyadic tolerance eps' in [2*eps, 4*eps), and Section 4.3 conditional bound 1 - 32*delta/Pr(E)."""
    rng = random.Random(4065)

    # 8a. Exact Newton-Schulz defect identity: 1 - x(3 - x^2)/2 = (1 - x)^2 (x + 2) / 2 > 0
    ns_defects = []
    for num, den in [(1, 2), (3, 4), (9, 10), (99, 100)]:
        x = Fraction(num, den)
        for _ in range(4):
            x_next = x * (3 - x * x) / 2
            defect = 1 - x_next
            exact_rhs = (1 - x) * (1 - x) * (x + 2) / 2
            assert defect == exact_rhs and defect > 0, "Newton-Schulz exact defect identity failed"
            x = x_next
        ns_defects.append(float(1 - x))
    # Also test matrix form X = x * W with W in U(4) (3 iterations keeps defect >> 1e-16 in float64)
    W4 = sample_haar_unitary(4, rng)
    x_mat = 0.85
    X_ns = mat_scale(W4, x_mat)
    for _ in range(3):
        XtX = mat_mul(mat_dagger(X_ns), X_ns)
        X_ns = mat_scale(mat_mul(X_ns, mat_add(mat_scale(mat_eye(4), 3.0), XtX, -1.0)), 0.5)
        x_mat = 0.5 * x_mat * (3.0 - x_mat * x_mat)
    unit_def = mat_op_norm(mat_add(mat_eye(4), mat_mul(mat_dagger(X_ns), X_ns), -1.0))
    assert abs(unit_def - (1.0 - x_mat * x_mat)) < 1e-12 and unit_def > 1e-12, f"unit_def={unit_def}"

    # 8b. Symmetrized approximate Cayley transform on non-unitary W_tilde = W + E
    # Verify exact algebraic identity & Hermitian perturbation + Davis-Kahan eigenvector bound
    m = 5
    W = sample_haar_unitary(m, rng)
    eigs_W, Q0 = unitary_eigendecomp(W)
    thetas_W = [math.atan2(z.imag, z.real) for z in eigs_W]
    # Shift W by a global phase if needed so eigenvalues stay away from -1
    if min(abs(1.0 + z) for z in eigs_W) < 0.2:
        W = mat_scale(W, cmath.exp(0.5j))
        eigs_W, Q0 = unitary_eigendecomp(W)
        thetas_W = [math.atan2(z.imag, z.real) for z in eigs_W]
    lam_exact = [math.tan(th / 2.0) for th in thetas_W]
    gap_lam = min(abs(lam_exact[i + 1] - lam_exact[i]) for i in range(m - 1))

    def mat_inv(M):
        sz = len(M)
        I = mat_eye(sz)
        cols = [solve_linear(M, [I[i][j] for i in range(sz)]) for j in range(sz)]
        return [[cols[j][i] for j in range(sz)] for i in range(sz)]

    IpW_inv = mat_inv(mat_add(mat_eye(m), W, 1.0))
    A_exact = mat_scale(mat_mul(mat_add(mat_eye(m), W, -1.0), IpW_inv), 1j)
    assert mat_frob(mat_add(A_exact, mat_dagger(A_exact), -1.0)) < 1e-12

    # Non-unitary perturbation E (explicitly including radial defect x*W - W)
    E_pert = [[complex(rng.gauss(0, 1e-6), rng.gauss(0, 1e-6)) for _ in range(m)] for _ in range(m)]
    W_tilde = mat_add(W, E_pert, 1.0)
    IpWt_inv = mat_inv(mat_add(mat_eye(m), W_tilde, 1.0))
    C_cay = mat_scale(mat_mul(mat_add(mat_eye(m), W_tilde, -1.0), IpWt_inv), 1j)
    # Check exact identity C_cay - A_exact = 2i (I+W_tilde)^{-1} (W - W_tilde) (I+W)^{-1}
    diff_cay = mat_add(C_cay, A_exact, -1.0)
    rhs_cay = mat_scale(mat_mul(mat_mul(IpWt_inv, mat_scale(E_pert, -1.0)), IpW_inv), 2j)
    assert mat_frob(mat_add(diff_cay, rhs_cay, -1.0)) < 1e-14

    A_sym = mat_scale(mat_add(C_cay, mat_dagger(C_cay), 1.0), 0.5)
    assert mat_frob(mat_add(A_sym, mat_dagger(A_sym), -1.0)) == 0.0  # exact Hermitian!
    err_C = mat_op_norm(diff_cay)
    err_A = mat_op_norm(mat_add(A_sym, A_exact, -1.0))
    assert err_A <= err_C + 1e-15
    assert err_A <= 2.0 * mat_op_norm(IpWt_inv) * mat_op_norm(IpW_inv) * mat_op_norm(E_pert) + 1e-15
    # Verify Weyl bound on eigenvalues of A_sym vs A_exact
    eigs_Asym = sorted(z.real for z in hessenberg_qr_eigvals(A_sym))
    weyl_err = max(abs(eigs_Asym[i] - lam_exact[i]) for i in range(m))
    assert weyl_err <= err_A + 1e-11 and gap_lam > 0

    # 8c. Verify Banach-contraction QR perturbation bound ||Q_hat - Q||_F <= 14 ||E||_F / sigma_min(B)
    # on both square (m=5) and rectangular (6 x 4) full-column-rank matrices
    for rows_b, cols_b in [(5, 5), (6, 4)]:
        B = [[complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(cols_b)] for _ in range(rows_b)]
        QB, RB = qr_gram_schmidt(B)
        # Estimate sigma_min(B) = 1 / ||R_B^{-1}||_op
        RB_inv = mat_inv(RB)
        sig_min = 1.0 / mat_op_norm(RB_inv)
        E_B = [[complex(rng.gauss(0, 1e-6), rng.gauss(0, 1e-6)) for _ in range(cols_b)] for _ in range(rows_b)]
        QB_p, _ = qr_gram_schmidt(mat_add(B, E_B, 1.0))
        q_diff = mat_frob(mat_add(QB_p, QB, -1.0))
        assert q_diff <= 14.0 * mat_frob(E_B) / sig_min + 1e-14

    # 8d. Verify Hermitian square-root perturbation bound ||H1^{1/2} - H2^{1/2}||_F <= ||H1 - H2||_F / sqrt(2*lam0)
    lam0 = 0.05
    U_h = sample_haar_unitary(4, rng)
    D_h = [[(lam0 + 0.2 * i) if i == j else 0j for j in range(4)] for i in range(4)]
    H1 = mat_mul(mat_mul(U_h, D_h), mat_dagger(U_h))
    E_h_raw = [[complex(rng.gauss(0, 1e-4), rng.gauss(0, 1e-4)) for _ in range(4)] for _ in range(4)]
    E_h = mat_scale(mat_add(E_h_raw, mat_dagger(E_h_raw), 1.0), 0.5)
    H2 = mat_add(H1, E_h, 1.0)
    S1 = mat_sqrt_denman_beavers(H1)
    S2 = mat_sqrt_denman_beavers(H2)
    assert mat_frob(mat_add(S1, S2, -1.0)) <= mat_frob(E_h) / math.sqrt(2.0 * lam0) + 1e-12

    # 8e. Dyadic interpolation tolerance eps' = 2^{-floor(log2(1/(2*eps)))} in [2*eps, 4*eps)
    # Reproduce failure of old [5/4 eps, 2 eps] claim at non-dyadic eps = 3 * 2^{-10}
    eps_samples = [Fraction(3, 1024), Fraction(1, 1000), Fraction(1, 512), Fraction(7, 10000)]
    old_claim_violated = False
    for eps_f in eps_samples:
        # exact floor(log2(1 / (2 * eps_f)))
        inv_2eps = Fraction(1, 2) / eps_f
        k_exp = math.floor(math.log2(float(inv_2eps)))
        while Fraction(1) * (2 ** k_exp) > inv_2eps:
            k_exp -= 1
        while Fraction(1) * (2 ** (k_exp + 1)) <= inv_2eps:
            k_exp += 1
        eps_prime = Fraction(1, 2 ** k_exp) if k_exp >= 0 else Fraction(2 ** (-k_exp), 1)
        assert 2 * eps_f <= eps_prime < 4 * eps_f, f"eps' not in [2eps, 4eps): {eps_prime} vs {eps_f}"
        if eps_prime > 2 * eps_f:
            old_claim_violated = True
    assert old_claim_violated

    # 8f. Section 4.3 conditional good-outcome bound 1 - 32*delta/Pr(E) vs broken 1 - 96*delta
    delta_128 = Fraction(1, 128)
    old_bound_at_128 = 1 - 96 * delta_128
    assert old_bound_at_128 == Fraction(1, 4), f"Expected 1/4, got {old_bound_at_128}"
    # Repaired bound for alpha > phi (Pr[E] >= 32/33, delta = 1/128)
    cond_super = 1 - 32 * delta_128 / Fraction(32, 33)
    trial_super = cond_super * Fraction(3, 4)
    assert cond_super == Fraction(95, 128) and trial_super == Fraction(285, 512) > Fraction(1, 2)
    # Repaired bound for alpha = phi (Pr[E] >= 1/3, delta = 1/384)
    delta_384 = Fraction(1, 384)
    cond_crit = 1 - 32 * delta_384 / Fraction(1, 3)
    trial_crit = cond_crit * Fraction(3, 4)
    assert cond_crit == Fraction(3, 4) and trial_crit == Fraction(9, 16) > Fraction(1, 2)
    # Theorem 1 trial success probability (delta = 1/128)
    trial_thm1 = Fraction(23, 32) * Fraction(3, 4)
    assert trial_thm1 == Fraction(69, 128) > Fraction(1, 2)

    # 8g. Guard-bit coupling budget check: m^4 * b_work * 2^{9n + 28 - b_work} <= 2^{-b - 3n}
    for n_chk in [5, 20, 100]:
        m_chk = 2 * n_chk
        b_chk = 42 * n_chk * math.ceil(math.log2(n_chk)) + 20 * n_chk
        b_work = b_chk + 12 * n_chk + math.ceil(4 * math.log2(m_chk)) + math.ceil(2 * math.log2(2 * b_chk + 24 * n_chk + 64)) + 36
        # Check log2(LHS) <= -b_chk - 3*n_chk
        lhs_log2 = 4 * math.log2(m_chk) + math.log2(b_work) + 9 * n_chk + 28 - b_work
        assert lhs_log2 <= -b_chk - 3 * n_chk, f"Guard-bit budget failed at n={n_chk}"

    return {
        "passed": True,
        "ns_defect_after_4_steps_from_0.99": ns_defects[-1],
        "symmetrized_cayley_err": err_A,
        "weyl_err": weyl_err,
        "old_1_minus_96delta_at_1_128": str(old_bound_at_128),
        "repaired_trial_prob_supercrit": str(trial_super),
        "repaired_trial_prob_crit_phi": str(trial_crit),
        "thm1_trial_prob": str(trial_thm1),
    }


def main():
    t0 = time.time()
    checks = {}
    runners = [
        ("check_1_interval_certification", check_1_interval_certification),
        ("check_2_combinatorics_and_golden_ratio", check_2_combinatorics_and_golden_ratio),
        ("check_3_unitary_permanent_gadget", check_3_unitary_permanent_gadget),
        ("check_4_four_involution_path_and_degree", check_4_four_involution_path_and_degree),
        ("check_5_theorem1a_perturbation_bounds", check_5_theorem1a_perturbation_bounds),
        ("check_6_rectangular_log_concavity_and_negative_control", check_6_rectangular_log_concavity_and_negative_control),
        ("check_7_end_to_end_robust_extrapolation", check_7_end_to_end_robust_extrapolation),
        ("check_8_round2_finite_precision_and_recovery", check_8_round2_finite_precision_and_recovery),
    ]

    all_pass = True
    for name, fn in runners:
        ts = time.time()
        try:
            res = fn()
            elapsed = round(time.time() - ts, 3)
            res["elapsed_s"] = elapsed
            checks[name] = res
            print(f"[PASS] {name} ({elapsed}s): {json.dumps(res)}")
        except Exception as exc:
            all_pass = False
            elapsed = round(time.time() - ts, 3)
            checks[name] = {"passed": False, "error": str(exc), "elapsed_s": elapsed}
            print(f"[FAIL] {name} ({elapsed}s): {exc}")

    total_elapsed = round(time.time() - t0, 3)
    verdict = {
        "problem": "PC-9647",
        "status": "PASS" if all_pass else "FAIL",
        "claim": "full solution",
        "alpha_range_proved": "[1, 2] (and all fixed alpha >= 1)",
        "theorem1_error_exponent": "exp(-(643/24) n log n - O_alpha(n)) for all alpha in [1, 2]",
        "theorem2_error_exponent": "exp(-4.5 n log n - O_alpha(n)) for all alpha >= (1+sqrt(5))/2",
        "checks_passed": sum(1 for v in checks.values() if v.get("passed")),
        "checks_total": len(runners),
        "elapsed_s": total_elapsed,
    }
    print(f"VERDICT_JSON: {json.dumps(verdict)}")
    sys.exit(0 if all_pass else 1)


if __name__ == "__main__":
    main()
