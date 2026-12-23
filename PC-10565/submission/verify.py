#!/usr/bin/env python3
"""
Self-contained verification script for Physics Commons PC-10565 (Revision 1):
Late-time spin and energy transport in isotropic power-law Heisenberg chains
H_alpha = J sum_{i < j} S_i . S_j / |i - j|^alpha  (2 < alpha < infinity).

Runs cleanly under: python3 -u -B -I -W error verify.py
Verifies:
  1. Exact SU(2) 2/3/4-body commutator identities & Gram matrices.
  2. Exact symbolic proofs of Theorems 3 & 4 (2-body & 3-body non-existence
     obstructions, exact Inozemtsev conservation [H_Inoz, Q3_Inoz] = 0, and
     exact alpha -> infinity symbolic leakage limits).
  3. Certified continuous-range uniform bounds over infinite sums:
     - Mazur fraction eta_E^Inoz(kappa) >= 0.99430 across ALL kappa in [0, inf],
       reproducing the exact upper bound at kappa = log(7/2)/2 (<= 0.994312897250)
       and locating the true minimum (~0.99430974 near kappa ~ 0.637914).
     - Minimized coupling distance eps_1(alpha) <= 0.0990 across ALL alpha > 2,
       certified lower bound eps_1(9/4) >= 0.097439 > 0.096988957687199,
       explicit witness q = 647/1024 (< 0.099), and distinction from the r=2
       matching distance eps_1^match(9/4) > 0.1316 (> 0.13).
  4. Explicit reproduction of the box-kernel counterexample g_N(u, v) = 1 for
     1 <= u, v <= N (showing gamma(H_alpha, Q_{g_N}) = O(N^{-1/2}) -> 0 and
     overlap eta(Q_{g_N}, J_E^alpha) = O(N^{-2}) -> 0), alongside well-posed
     finite-diameter (D=11) and explicit Inozemtsev-witness leakage tables.
  5. Exact diagonalization on L=8 open chains and L=10 periodic rings verifying
     the finite-volume dipole identity, static energy tail, initial spin
     curvature, bridge-cancellation scaling, and prethermal current plateaus.
"""

from __future__ import annotations

import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
import json
import math
import time
import mpmath as mp
from mpmath import iv
import numpy as np
import scipy.optimize as opt
import scipy.special as sp_special
import sympy as sp


def assert_close(val: float, target: float, tol: float, label: str) -> None:
    err = abs(val - target)
    if not (err <= tol):
        raise AssertionError(f"FAIL [{label}]: got {val}, expected {target}, err={err:.3e} > {tol:.3e}")


def zeta(s: float) -> float:
    return float(sp_special.zeta(s, 1.0))


def f_inoz_scalar(kappa: float, r: int) -> float:
    if kappa == 0.0:
        return 1.0 / (r * r)
    kr = kappa * r
    if kr > 350.0:
        return 0.0
    if kr > 20.0:
        ratio = math.exp(-kappa * (r - 1)) * (1.0 - math.exp(-2.0 * kappa)) / (1.0 - math.exp(-2.0 * kr))
        return ratio * ratio
    ratio = math.sinh(kappa) / math.sinh(kr)
    return ratio * ratio


def f_inoz_array(kappa: float, rmax: int) -> np.ndarray:
    arr = np.zeros(rmax + 1, dtype=np.float64)
    for r in range(1, rmax + 1):
        arr[r] = f_inoz_scalar(kappa, r)
    return arr


def f_pl_array(alpha: float, rmax: int) -> np.ndarray:
    arr = np.zeros(rmax + 1, dtype=np.float64)
    r = np.arange(1, rmax + 1, dtype=np.float64)
    arr[1:] = np.power(r, -alpha)
    return arr


def g_inoz_matrix(kappa: float, mmax: int) -> np.ndarray:
    G = np.zeros((mmax + 1, mmax + 1), dtype=np.float64)
    if kappa == 0.0:
        u = np.arange(1, mmax + 1, dtype=np.float64)[:, None]
        v = np.arange(1, mmax + 1, dtype=np.float64)[None, :]
        G[1:, 1:] = 1.0 / (u * v * (u + v))
        return G
    for u in range(1, mmax + 1):
        for v in range(1, mmax + 1):
            ku, kv, kuv = kappa * u, kappa * v, kappa * (u + v)
            if kuv > 350.0:
                continue
            if kuv > 20.0 or kappa > 20.0:
                expo = -kappa * (2 * (u + v) - 3)
                if expo < -700.0:
                    continue
                num = math.exp(expo) * ((1.0 - math.exp(-2.0 * kappa)) ** 3)
                den = (1.0 - math.exp(-2.0 * ku)) * (1.0 - math.exp(-2.0 * kv)) * (1.0 - math.exp(-2.0 * kuv))
                G[u, v] = num / den
            else:
                sk = math.sinh(kappa)
                G[u, v] = (sk ** 3) / (math.sinh(ku) * math.sinh(kv) * math.sinh(kuv))
    return G


def W_matrix_from_f(f_arr: np.ndarray, mmax: int) -> np.ndarray:
    u = np.arange(1, mmax + 1, dtype=np.float64)[:, None]
    v = np.arange(1, mmax + 1, dtype=np.float64)[None, :]
    ui = np.arange(1, mmax + 1)[:, None]
    vi = np.arange(1, mmax + 1)[None, :]
    W = np.zeros((mmax + 1, mmax + 1), dtype=np.float64)
    W[1:, 1:] = (
        (u + v) * f_arr[ui] * f_arr[vi]
        - u * f_arr[vi] * f_arr[ui + vi]
        - v * f_arr[ui] * f_arr[ui + vi]
    )
    return W


def gamma_4body_sq(f_arr: np.ndarray, G: np.ndarray, kmax: int) -> float:
    u = np.arange(1, kmax + 1)[:, None, None]
    v = np.arange(1, kmax + 1)[None, :, None]
    w = np.arange(1, kmax + 1)[None, None, :]
    f01, f12, f23 = f_arr[u], f_arr[v], f_arr[w]
    f02, f13, f03 = f_arr[u + v], f_arr[v + w], f_arr[u + v + w]
    g012, g123 = G[u, v], G[v, w]
    g013, g023 = G[u, v + w], G[u + v, w]
    c1 = -f02 * g013 - f02 * g123 - f03 * g012 + f03 * g123 + f12 * g013 - f12 * g023 + f13 * g012 + f13 * g023
    c2 = -f01 * g023 + f01 * g123 + f03 * g012 - f03 * g123 - f12 * g013 + f12 * g023 - f23 * g012 + f23 * g013
    c3 = -(c1 + c2)
    num = float(np.sum(c1 * c1 + c2 * c2 + c3 * c3))
    den = float(np.sum(G[1:, 1:] ** 2))
    return 0.25 * num / den


def gamma_spin_sq(f_arr: np.ndarray, w_arr: np.ndarray, kmax: int) -> float:
    u = np.arange(1, kmax + 1)[:, None]
    v = np.arange(1, kmax + 1)[None, :]
    f01, f12, f02 = f_arr[u], f_arr[v], f_arr[u + v]
    w01, w12, w02 = w_arr[u], w_arr[v], w_arr[u + v]
    d0 = f01 * w02 - f01 * w12 + f02 * w01 + f02 * w12
    d1 = -f01 * w02 + f01 * w12 - f12 * w01 + f12 * w02
    d2 = -(d0 + d1)
    num = float(np.sum(d0 * d0 + d1 * d1 + d2 * d2))
    den = float(np.sum(w_arr[1:] ** 2))
    return 0.25 * num / den


# ============================================================================
# SECTION 1: Exact Pauli / SU(2) commutator identities & Gram matrices
# ============================================================================
def verify_su2_identities() -> dict:
    I2 = np.eye(2, dtype=np.complex128)
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128) / 2.0
    sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128) / 2.0
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128) / 2.0
    S = [sx, sy, sz]

    def op_on(site: int, mat: np.ndarray, N: int) -> np.ndarray:
        res = np.array([[1.0]], dtype=np.complex128)
        for i in range(N):
            res = np.kron(res, mat if i == site else I2)
        return res

    def dot(i: int, j: int, N: int) -> np.ndarray:
        return sum(op_on(i, S[a], N) @ op_on(j, S[a], N) for a in range(3))

    def cross_z(i: int, j: int, N: int) -> np.ndarray:
        return op_on(i, S[0], N) @ op_on(j, S[1], N) - op_on(i, S[1], N) @ op_on(j, S[0], N)

    def triple(i: int, j: int, k: int, N: int) -> np.ndarray:
        eps = [(0, 1, 2, 1), (1, 2, 0, 1), (2, 0, 1, 1), (0, 2, 1, -1), (2, 1, 0, -1), (1, 0, 2, -1)]
        res = np.zeros((1 << N, 1 << N), dtype=np.complex128)
        for a, b, c, sgn in eps:
            res += sgn * (op_on(i, S[a], N) @ op_on(j, S[b], N) @ op_on(k, S[c], N))
        return res

    def comm(A: np.ndarray, B: np.ndarray) -> np.ndarray:
        return A @ B - B @ A

    e1 = float(np.linalg.norm(1j * comm(dot(0, 1, 3), dot(1, 2, 3)) - triple(0, 1, 2, 3)))
    assert_close(e1, 0.0, 1e-14, "i[S0.S1, S1.S2] == T012")

    e2 = float(np.linalg.norm(1j * comm(dot(0, 1, 2), cross_z(0, 1, 2)) - 0.5 * (op_on(0, sz, 2) - op_on(1, sz, 2))))
    assert_close(e2, 0.0, 1e-14, "i[S0.S1, (S0 x S1)^z] == (S0^z - S1^z)/2")

    V0 = op_on(0, sz, 3) @ dot(1, 2, 3)
    V1 = op_on(1, sz, 3) @ dot(0, 2, 3)
    V2 = op_on(2, sz, 3) @ dot(0, 1, 3)
    e3 = float(np.linalg.norm(1j * comm(dot(0, 1, 3), cross_z(1, 2, 3)) - (V1 - V0)))
    assert_close(e3, 0.0, 1e-14, "i[S0.S1, (S1 x S2)^z] == V1 - V0")

    Gv = np.array([[np.real(np.trace(A @ B) / 8.0) for B in (V0, V1, V2)] for A in (V0, V1, V2)])
    Gv_exact = np.array([[3, 1, 1], [1, 3, 1], [1, 1, 3]], dtype=np.float64) / 64.0
    assert_close(float(np.linalg.norm(Gv - Gv_exact)), 0.0, 1e-14, "Gram matrix of V0,V1,V2")

    e5 = float(np.linalg.norm(1j * comm(dot(0, 1, 3), triple(0, 1, 2, 3)) - 0.5 * (dot(0, 2, 3) - dot(1, 2, 3))))
    assert_close(e5, 0.0, 1e-14, "i[S0.S1, T012] == (S0.S2 - S1.S2)/2")

    O1 = dot(0, 1, 4) @ dot(2, 3, 4)
    O2 = dot(0, 2, 4) @ dot(1, 3, 4)
    O3 = dot(0, 3, 4) @ dot(1, 2, 4)
    e6 = float(np.linalg.norm(1j * comm(dot(0, 1, 4), triple(1, 2, 3, 4)) - (O2 - O3)))
    assert_close(e6, 0.0, 1e-14, "i[S0.S1, T123] == O2 - O3")

    Go = np.array([[np.real(np.trace(A @ B) / 16.0) for B in (O1, O2, O3)] for A in (O1, O2, O3)])
    Go_exact = np.array([[3, 1, 1], [1, 3, 1], [1, 1, 3]], dtype=np.float64) * (3.0 / 256.0)
    assert_close(float(np.linalg.norm(Go - Go_exact)), 0.0, 1e-14, "Gram matrix of O1,O2,O3")

    assert_close(float(np.real(np.trace(dot(0, 1, 2) @ dot(0, 1, 2)) / 4.0)), 3.0 / 16.0, 1e-15, "<(S0.S1)^2>")
    assert_close(float(np.real(np.trace(cross_z(0, 1, 2) @ cross_z(0, 1, 2)) / 4.0)), 1.0 / 8.0, 1e-15, "<((S0 x S1)^z)^2>")
    assert_close(float(np.real(np.trace(triple(0, 1, 2, 3) @ triple(0, 1, 2, 3)) / 8.0)), 3.0 / 32.0, 1e-15, "<T012^2>")

    P01 = 2.0 * dot(0, 1, 2) + 0.5 * np.eye(4, dtype=np.complex128)
    assert_close(float(np.linalg.norm(P01 @ P01 - np.eye(4))), 0.0, 1e-14, "P01^2 == I")

    return {"max_err": max(e1, e2, e3, e5, e6)}


# ============================================================================
# SECTION 2: Exact Symbolic Proofs of Theorems 3 & 4
# ============================================================================
def verify_symbolic_nonexistence_theorems() -> dict:
    f1, f2, f3, f4, f5 = sp.symbols("f1 f2 f3 f4 f5", positive=True)
    w1, w2, w3 = sp.symbols("w1 w2 w3")
    sol_w2 = sp.solve(f1 * (w2 - w1) + 2 * f2 * w1, w2)[0]
    sol_w3 = sp.solve((-f1 * w3 + f1 * w2 - f2 * w1 + f2 * w3).subs(w2, sol_w2), w3)[0]
    obs_2body = sp.factor((f1 * (w3 - w2) + f3 * (w1 + w2)).subs({w2: sol_w2, w3: sol_w3}))
    expected_2body = 2 * w1 * (f3 * (f1 - f2) ** 2 - f1 * f2 ** 2) / (f1 * (f1 - f2))
    assert sp.simplify(obs_2body - expected_2body) == 0, "2-body obstruction mismatch"

    k = sp.Symbol("k", positive=True)
    fi1, fi2, fi3 = 1 / sp.sinh(k) ** 2, 1 / sp.sinh(2 * k) ** 2, 1 / sp.sinh(3 * k) ** 2
    assert sp.simplify((fi3 * (fi1 - fi2) ** 2 - fi1 * fi2 ** 2).rewrite(sp.exp)) == 0, "Inozemtsev 2-body identity failed"

    u, v = sp.symbols("u v", positive=True)
    w = sp.Symbol("w", positive=True)
    d0_hs = (1 / u ** 2) * (1 / (u + v) - 1 / v) + (1 / (u + v) ** 2) * (1 / u + 1 / v)
    d1_hs = (1 / u ** 2) * (1 / v - 1 / (u + v)) + (1 / v ** 2) * (1 / (u + v) - 1 / u)
    assert sp.simplify(d0_hs) == 0 and sp.simplify(d1_hs) == 0, "HS 2-body conservation failed"
    d0_in = (1 / sp.sinh(u) ** 2) * (sp.coth(u + v) - sp.coth(v)) + (1 / sp.sinh(u + v) ** 2) * (sp.coth(u) + sp.coth(v))
    d1_in = (1 / sp.sinh(u) ** 2) * (sp.coth(v) - sp.coth(u + v)) + (1 / sp.sinh(v) ** 2) * (sp.coth(u + v) - sp.coth(u))
    assert sp.simplify(d0_in.rewrite(sp.exp)) == 0 and sp.simplify(d1_in.rewrite(sp.exp)) == 0, "Inozemtsev coth identity failed"

    a = sp.Symbol("a", real=True)
    phi = (2 / sp.sqrt(3)) ** a - (1 / sp.sqrt(3)) ** a - 1
    assert sp.simplify(phi.subs(a, 2)) == 0, "phi(2) != 0"

    f01, f12, f23, f02, f13, f03 = sp.symbols("f01 f12 f23 f02 f13 f03")
    g012, g123, g013, g023 = sp.symbols("g012 g123 g013 g023")
    c1 = -f02 * g013 - f02 * g123 - f03 * g012 + f03 * g123 + f12 * g013 - f12 * g023 + f13 * g012 + f13 * g023
    c2 = -f01 * g023 + f01 * g123 + f03 * g012 - f03 * g123 - f12 * g013 + f12 * g023 - f23 * g012 + f23 * g013

    subs_inoz = {
        f01: 1 / sp.sinh(u) ** 2, f12: 1 / sp.sinh(v) ** 2, f23: 1 / sp.sinh(w) ** 2,
        f02: 1 / sp.sinh(u + v) ** 2, f13: 1 / sp.sinh(v + w) ** 2, f03: 1 / sp.sinh(u + v + w) ** 2,
        g012: 1 / (sp.sinh(u) * sp.sinh(v) * sp.sinh(u + v)),
        g123: 1 / (sp.sinh(v) * sp.sinh(w) * sp.sinh(v + w)),
        g013: 1 / (sp.sinh(u) * sp.sinh(v + w) * sp.sinh(u + v + w)),
        g023: 1 / (sp.sinh(u + v) * sp.sinh(w) * sp.sinh(u + v + w)),
    }
    assert sp.simplify(c1.subs(subs_inoz).rewrite(sp.exp)) == 0, "Inozemtsev c1 != 0"
    assert sp.simplify(c2.subs(subs_inoz).rewrite(sp.exp)) == 0, "Inozemtsev c2 != 0"

    fmap = {1: f1, 2: f2, 3: f3, 4: f4, 5: f5}
    g11, g12, g13, g14, g22, g23 = sp.symbols("g11 g12 g13 g14 g22 g23")
    gmap = {(1, 1): g11, (1, 2): g12, (2, 1): g12, (1, 3): g13, (3, 1): g13,
            (1, 4): g14, (4, 1): g14, (2, 2): g22, (2, 3): g23, (3, 2): g23}

    def eq_pair(uu: int, vv: int, ww: int):
        s = {
            f01: fmap[uu], f12: fmap[vv], f23: fmap[ww],
            f02: fmap[uu + vv], f13: fmap[vv + ww], f03: fmap[uu + vv + ww],
            g012: gmap[(uu, vv)], g123: gmap[(vv, ww)], g013: gmap[(uu, vv + ww)], g023: gmap[(uu + vv, ww)],
        }
        return sp.expand(c1.subs(s)), sp.expand(c2.subs(s))

    e112_1, e112_2 = eq_pair(1, 1, 2)
    e113_1, e113_2 = eq_pair(1, 1, 3)
    e122_1, e122_2 = eq_pair(1, 2, 2)
    sol1 = sp.solve([e112_1, e112_2], [g13, g22])
    sol2 = sp.solve([e113_1.subs(sol1), e113_2.subs(sol1)], [g14, g23])
    n1, _ = sp.fraction(sp.together(e122_1.subs(sol1).subs(sol2)))
    n2, _ = sp.fraction(sp.together(e122_2.subs(sol1).subs(sol2)))

    I_poly = (
        (f1 - f4) * (f2 - f3) * f5
        + f4 * (-f1 ** 2 + 2 * f1 * f2 - f2 * f3)
        + f1 ** 2 * f3 - f1 * f2 ** 2 - f1 * f2 * f3 + f2 ** 2 * f3
    )
    A11, A12 = sp.expand(n1).coeff(g11), sp.expand(n1).coeff(g12)
    A21, A22 = sp.expand(n2).coeff(g11), sp.expand(n2).coeff(g12)
    assert sp.simplify(A22) == 0, "A22 != 0"
    assert sp.simplify(A21 - 2 * (f1 - f2) * (f1 - f3) * I_poly) == 0, "A21 factor mismatch"
    assert sp.simplify(A12 + 2 * (f1 - f2) * ((f1 - f3) ** 2) * (f1 - f4) * I_poly) == 0, "A12 factor mismatch"
    assert sp.simplify(A11 - 2 * (f1 - f2) * ((f1 - f3) ** 2) * (f2 - f4) * I_poly) == 0, "A11 factor mismatch"

    I_alpha = I_poly.subs({f1: 1, f2: 2 ** (-a), f3: 3 ** (-a), f4: 4 ** (-a), f5: 5 ** (-a)})
    h_alpha = (
        sp.Rational(4, 3) ** a + 3 ** (-a) - 2
        + (1 + 2 ** (-a)) * (sp.Rational(2, 5) ** a - sp.Rational(4, 15) ** a)
    )
    assert sp.simplify(sp.expand((1 - 2 ** (-a)) * (4 ** (-a)) * h_alpha - I_alpha)) == 0, "h(a) identity failed"
    assert sp.simplify(h_alpha.subs(a, 2)) == 0, "h(2) != 0"

    pos_lb = (16.0 / 9.0) * math.log(4.0 / 3.0)
    neg_ub = math.log(3.0) / 9.0 + (1.0 / 25.0) * math.log(2.0) + (1.0 / 5.0) * math.log(5.0 / 2.0)
    margin = pos_lb - neg_ub
    assert margin > 0.178, f"h'(a) margin too small: {margin}"

    assert math.log(4.0 / 3.0) > 2.0 / 7.0
    assert math.log(3.0) < 11.0 / 10.0
    assert math.log(2.0) < 7.0 / 10.0
    assert math.log(5.0 / 2.0) < 1.0
    rat_margin = (
        sp.Rational(16, 9) * sp.Rational(2, 7)
        - sp.Rational(1, 9) * sp.Rational(11, 10)
        - sp.Rational(1, 25) * sp.Rational(7, 10)
        - sp.Rational(1, 5)
    )
    assert rat_margin == sp.Rational(138, 875) and rat_margin > 0

    W_hs = (u + v) / (u ** 2 * v ** 2) - u / (v ** 2 * (u + v) ** 2) - v / (u ** 2 * (u + v) ** 2)
    assert sp.simplify(W_hs - 3 / (u * v * (u + v))) == 0, "W_HS identity failed"

    # Exact alpha -> infinity symbolic limits:
    e2, e3 = sp.symbols("e2 e3", positive=True)
    f_e2 = {1: sp.Integer(1), 2: e2}
    g_je_e2 = {(1, 1): sp.Integer(1), (1, 2): sp.Rational(3, 2) * e2, (2, 1): sp.Rational(3, 2) * e2}
    q_je = sp.Integer(0)
    for uu in range(1, 5):
        for vv in range(1, 5):
            for ww in range(1, 5):
                s = {
                    f01: f_e2.get(uu, 0), f12: f_e2.get(vv, 0), f23: f_e2.get(ww, 0),
                    f02: f_e2.get(uu + vv, 0), f13: f_e2.get(vv + ww, 0), f03: f_e2.get(uu + vv + ww, 0),
                    g012: g_je_e2.get((uu, vv), 0), g123: g_je_e2.get((vv, ww), 0),
                    g013: g_je_e2.get((uu, vv + ww), 0), g023: g_je_e2.get((uu + vv, ww), 0),
                }
                l1 = sp.expand(c1.subs(s)).coeff(e2).subs(e2, 0)
                l2 = sp.expand(c2.subs(s)).coeff(e2).subs(e2, 0)
                q_je += sp.Rational(1, 2) * (l1 ** 2 + l2 ** 2 + l1 * l2)
    assert sp.simplify(q_je - sp.Rational(1, 4)) == 0, f"lim (2^a gam_JE)^2 != 1/4: {q_je}"

    f_e3 = {1: sp.Integer(1), 2: e2, 3: e3}
    g_in_e3 = {(1, 1): sp.Integer(1), (1, 2): e2, (2, 1): e2}
    q_in_e2 = sp.Integer(0)
    q_in_e3 = sp.Integer(0)
    for uu in range(1, 6):
        for vv in range(1, 6):
            for ww in range(1, 6):
                s = {
                    f01: f_e3.get(uu, 0), f12: f_e3.get(vv, 0), f23: f_e3.get(ww, 0),
                    f02: f_e3.get(uu + vv, 0), f13: f_e3.get(vv + ww, 0), f03: f_e3.get(uu + vv + ww, 0),
                    g012: g_in_e3.get((uu, vv), 0), g123: g_in_e3.get((vv, ww), 0),
                    g013: g_in_e3.get((uu, vv + ww), 0), g023: g_in_e3.get((uu + vv, ww), 0),
                }
                e1 = sp.expand(c1.subs(s))
                e2_ = sp.expand(c2.subs(s))
                l1_2, l2_2 = e1.coeff(e2).subs({e2: 0, e3: 0}), e2_.coeff(e2).subs({e2: 0, e3: 0})
                l1_3, l2_3 = e1.coeff(e3).subs({e2: 0, e3: 0}), e2_.coeff(e3).subs({e2: 0, e3: 0})
                q_in_e2 += sp.Rational(1, 2) * (l1_2 ** 2 + l2_2 ** 2 + l1_2 * l2_2)
                q_in_e3 += sp.Rational(1, 2) * (l1_3 ** 2 + l2_3 ** 2 + l1_3 * l2_3)
    assert sp.simplify(q_in_e2) == 0, f"Inoz O(2^-a) did not cancel: {q_in_e2}"
    assert sp.simplify(q_in_e3 - 2) == 0, f"lim (3^a gam_Inoz)^2 != 2: {q_in_e3}"

    # Verify the EXACT subleading squared-remainder correction -6 * 3^(-a) * 4^(-a)
    # in (1/4) sum (c1^2 + c2^2 + c3^2)[Delta H, Q_{e_11}] (Theorem 5(4), Eq. (37a)):
    d3, d4, e4 = sp.symbols("d3 d4 e4", positive=True)
    # Exact sum over w = 2, 3 (delta_1 = delta_2 = 0, delta_3 = e3 - e4, delta_4 = e4, delta_{>=5} = 0):
    rem_w2 = sp.Rational(1, 2) * ((d3 - d4) ** 2 + d4 ** 2 + d3 ** 2)
    rem_w3 = sp.Rational(1, 2) * (d4 ** 2 + d3 ** 2 + (d3 - d4) ** 2)
    rem_tot = sp.expand((rem_w2 + rem_w3).subs({d3: e3 - e4, d4: e4}))
    assert sp.simplify(rem_tot - (2 * e3 ** 2 - 6 * e3 * e4 + 6 * e4 ** 2)) == 0, (
        f"Subleading -6*3^-a*4^-a mismatch: {rem_tot}"
    )

    # Verify interior cancellation of box kernel g_N: c2 == 0 identically when all 4 g's == 1!
    c1_box = sp.simplify(c1.subs({g012: 1, g123: 1, g013: 1, g023: 1}))
    c2_box = sp.simplify(c2.subs({g012: 1, g123: 1, g013: 1, g023: 1}))
    assert sp.simplify(c1_box - 2 * (f13 - f02)) == 0, "Box kernel interior c1 mismatch"
    assert c2_box == 0, "Box kernel interior c2 != 0"

    return {"h_prime_lower_bound": margin, "I_alpha_verified": True}


# ============================================================================
# SECTION 3: Directed-Rounding Continuous-Range Bounds (Eqs. 31, 35) & Box Counterexample
# ============================================================================
def _iv_to_dec_lo(x_iv) -> Decimal:
    """Convert mpmath.iv interval lower bound strictly outward to Decimal (d <= x_iv.a)."""
    s = mp.nstr(mp.mpf(x_iv.a), 28)
    with localcontext() as ctx:
        ctx.prec = 26
        ctx.rounding = ROUND_FLOOR
        d = Decimal(s)
        while mp.mpf(str(d)) > x_iv.a:
            d = d.next_minus()
        return d


def _iv_to_dec_hi(x_iv) -> Decimal:
    """Convert mpmath.iv interval upper bound strictly outward to Decimal (d >= x_iv.b)."""
    s = mp.nstr(mp.mpf(x_iv.b), 28)
    with localcontext() as ctx:
        ctx.prec = 26
        ctx.rounding = ROUND_CEILING
        d = Decimal(s)
        while mp.mpf(str(d)) < x_iv.b:
            d = d.next_plus()
        return d


def _eta_interval_lb_directed(a_dec: Decimal, b_dec: Decimal, M: int, z2_iv) -> Decimal:
    """
    Rigorous directed-rounding lower bound on eta_E^Inoz(kappa) for ALL q in [a_dec, b_dec]
    over the full infinite double sum u, v >= 1, using normalized W_hat_q(u,v) = W_q(u,v)/W_q(1,1),
    exact Decimal ROUND_FLOOR / ROUND_CEILING arithmetic for all rational operations & sums,
    and mpmath.iv outward-rounded interval arithmetic for transcendental algebraic tails.
    """
    one = Decimal(1)
    two = Decimal(2)
    with localcontext() as c_dn, localcontext() as c_up:
        c_dn.prec = 22
        c_dn.rounding = ROUND_FLOOR
        c_up.prec = 22
        c_up.rounding = ROUND_CEILING

        ap_dn = [one] * (2 * M + 2)
        ap_up = [one] * (2 * M + 2)
        bp_dn = [one] * (2 * M + 2)
        bp_up = [one] * (2 * M + 2)
        for r in range(1, 2 * M + 2):
            ap_dn[r] = c_dn.multiply(ap_dn[r - 1], a_dec)
            ap_up[r] = c_up.multiply(ap_up[r - 1], a_dec)
            bp_dn[r] = c_dn.multiply(bp_dn[r - 1], b_dec)
            bp_up[r] = c_up.multiply(bp_up[r - 1], b_dec)

        oma_dn = c_dn.subtract(one, a_dec)
        omb_up = c_up.subtract(one, b_dec)
        oma2_dn = c_dn.multiply(oma_dn, oma_dn)
        omb2_up = c_up.multiply(omb_up, omb_up)

        fa_dn = [Decimal(0)] * (2 * M + 2)
        fb_up = [Decimal(0)] * (2 * M + 2)
        fa_dn[1] = one
        fb_up[1] = one
        for r in range(2, 2 * M + 2):
            da_up = c_up.subtract(one, ap_dn[r])
            fa_dn[r] = c_dn.divide(c_dn.multiply(oma2_dn, ap_dn[r - 1]), c_up.multiply(da_up, da_up))
            db_dn = c_dn.subtract(one, bp_up[r])
            fb_up[r] = c_up.divide(c_up.multiply(omb2_up, bp_up[r - 1]), c_dn.multiply(db_dn, db_dn))

        W11_dn = c_dn.multiply(two, c_dn.subtract(one, fb_up[2]))
        W11_up = c_up.multiply(two, c_up.subtract(one, fa_dn[2]))
        oma_fac_dn = c_dn.multiply(oma2_dn, c_dn.subtract(one, ap_up[2]))
        omb_fac_up = c_up.multiply(omb2_up, c_up.subtract(one, bp_dn[2]))

        dot_lo = one
        nw2_hi = one
        ng2_hi = one
        for u in range(1, M + 1):
            du = Decimal(u)
            fa_u = fa_dn[u]
            fb_u = fb_up[u]
            da_u_up = c_up.subtract(one, ap_dn[u])
            db_u_dn = c_dn.subtract(one, bp_up[u])
            for v in range(u, M + 1):
                if u == 1 and v == 1:
                    continue
                mult = one if u == v else two
                dv = Decimal(v)
                uv = u + v
                da_v_up = c_up.subtract(one, ap_dn[v])
                da_uv_up = c_up.subtract(one, ap_dn[uv])
                ga = c_dn.divide(
                    c_dn.multiply(oma_fac_dn, ap_dn[uv - 2]),
                    c_up.multiply(c_up.multiply(da_u_up, da_v_up), da_uv_up),
                )
                db_v_dn = c_dn.subtract(one, bp_up[v])
                db_uv_dn = c_dn.subtract(one, bp_up[uv])
                gb = c_up.divide(
                    c_up.multiply(omb_fac_up, bp_up[uv - 2]),
                    c_dn.multiply(c_dn.multiply(db_u_dn, db_v_dn), db_uv_dn),
                )
                t1_lo = c_dn.multiply(du, c_dn.multiply(fa_dn[v], c_dn.subtract(fa_u, fb_up[uv])))
                t2_lo = c_dn.multiply(dv, c_dn.multiply(fa_u, c_dn.subtract(fa_dn[v], fb_up[uv])))
                w_lo = c_dn.add(t1_lo, t2_lo)
                w_lo = Decimal(0) if w_lo < 0 else c_dn.divide(w_lo, W11_up)
                t1_hi = c_up.multiply(du, c_up.multiply(fb_up[v], c_up.subtract(fb_u, fa_dn[uv])))
                t2_hi = c_up.multiply(dv, c_up.multiply(fb_u, c_up.subtract(fb_up[v], fa_dn[uv])))
                w_hi = c_up.divide(c_up.add(t1_hi, t2_hi), W11_dn)
                dot_lo = c_dn.add(dot_lo, c_dn.multiply(mult, c_dn.multiply(w_lo, ga)))
                nw2_hi = c_up.add(nw2_hi, c_up.multiply(mult, c_up.multiply(w_hi, w_hi)))
                ng2_hi = c_up.add(ng2_hi, c_up.multiply(mult, c_up.multiply(gb, gb)))

        xb_up = bp_up[2]
        xb_dn = bp_dn[2]
        omx_dn = c_dn.subtract(one, xb_up)
        omx2_dn = c_dn.multiply(omx_dn, omx_dn)
        omx3_dn = c_dn.multiply(omx2_dn, omx_dn)
        xbM_up = bp_up[2 * M]
        gtail_geo = c_up.divide(c_up.multiply(two, xbM_up), omx2_dn)
        DM = Decimal(M)
        DM2 = Decimal(M * M)
        U0 = c_up.divide(xbM_up, omx_dn)
        U1 = c_up.divide(c_up.multiply(c_up.add(c_up.multiply(DM, c_up.subtract(one, xb_dn)), one), xbM_up), omx2_dn)
        U2 = c_up.multiply(
            xbM_up,
            c_up.add(
                c_up.add(c_up.divide(DM2, omx_dn), c_up.divide(Decimal(2 * M), omx2_dn)),
                c_up.divide(c_up.add(one, xb_up), omx3_dn),
            ),
        )
        V0 = c_up.divide(one, omx_dn)
        V1 = c_up.divide(one, omx2_dn)
        V2 = c_up.divide(c_up.add(one, xb_up), omx3_dn)
        wtail_geo = c_up.multiply(
            two,
            c_up.add(c_up.add(c_up.multiply(U2, V0), c_up.multiply(two, c_up.multiply(U1, V1))), c_up.multiply(U0, V2)),
        )
        if b_dec > Decimal("0.8"):
            ka_iv = -iv.mpf("0.5") * iv.log(iv.mpf(str(a_dec)))
            ek = iv.exp(ka_iv)
            emk = iv.exp(-ka_iv)
            ch = (ek + emk) / iv.mpf(2)
            sh = (ek - emk) / iv.mpf(2)
            gtail_alg_iv = (iv.mpf(4) * (ch ** 2)) * (iv.mpf(2) * z2_iv / (iv.mpf(3) * (iv.mpf(M) ** 3)))
            sk_k = sh / ka_iv
            wtail_alg_iv = (sk_k ** 8) * (
                iv.mpf(18) * z2_iv / (iv.mpf(M) ** 3)
                + (iv.mpf(8) * ka_iv * ka_iv / iv.mpf(3)) * (z2_iv / iv.mpf(M) + iv.mpf("0.5") / (iv.mpf(M) ** 2))
            )
            gtail = min(gtail_geo, _iv_to_dec_hi(gtail_alg_iv))
            wtail_raw = min(wtail_geo, _iv_to_dec_hi(wtail_alg_iv))
        else:
            gtail = gtail_geo
            wtail_raw = wtail_geo
        wtail = c_up.divide(wtail_raw, c_dn.multiply(W11_dn, W11_dn))
        den_hi = c_up.multiply(c_up.add(nw2_hi, wtail), c_up.add(ng2_hi, gtail))
        return c_dn.divide(c_dn.multiply(dot_lo, dot_lo), den_hi)


def _pow_r_neg_alpha_dec_bounds(r_max: int, a_dec: Decimal) -> tuple[list[Decimal], list[Decimal]]:
    """
    Rigorous directed-rounding enclosures [lo[r], hi[r]] for r^(-a_dec) (r = 1..r_max)
    via mpmath.iv outward-rounded exp(-a * log(r)), converted outward to Decimal.
    """
    a_iv = iv.mpf(str(a_dec))
    lo = [Decimal(0)] * (r_max + 1)
    hi = [Decimal(0)] * (r_max + 1)
    lo[1] = Decimal(1)
    hi[1] = Decimal(1)
    for r in range(2, r_max + 1):
        val_iv = iv.exp(-a_iv * iv.log(iv.mpf(r)))
        lo[r] = _iv_to_dec_lo(val_iv)
        hi[r] = _iv_to_dec_hi(val_iv)
    return lo, hi


def _f_inoz_dec_bounds(r_max: int, q_dec: Decimal) -> tuple[list[Decimal], list[Decimal]]:
    """Directed-rounding Decimal enclosures for f_q(r) = (1-q)^2 q^(r-1) / (1-q^r)^2."""
    one = Decimal(1)
    lo = [Decimal(0)] * (r_max + 1)
    hi = [Decimal(0)] * (r_max + 1)
    lo[1] = one
    hi[1] = one
    if q_dec == 0:
        return lo, hi
    if q_dec == one:
        with localcontext() as c_dn, localcontext() as c_up:
            c_dn.prec = 22
            c_dn.rounding = ROUND_FLOOR
            c_up.prec = 22
            c_up.rounding = ROUND_CEILING
            for r in range(2, r_max + 1):
                r2 = Decimal(r * r)
                lo[r] = c_dn.divide(one, r2)
                hi[r] = c_up.divide(one, r2)
        return lo, hi
    with localcontext() as c_dn, localcontext() as c_up:
        c_dn.prec = 22
        c_dn.rounding = ROUND_FLOOR
        c_up.prec = 22
        c_up.rounding = ROUND_CEILING
        omq_dn = c_dn.subtract(one, q_dec)
        omq_up = c_up.subtract(one, q_dec)
        omq2_dn = c_dn.multiply(omq_dn, omq_dn)
        omq2_up = c_up.multiply(omq_up, omq_up)
        qp_dn = q_dec
        qp_up = q_dec
        for r in range(2, r_max + 1):
            qprev_dn, qprev_up = qp_dn, qp_up
            qp_dn = c_dn.multiply(qp_dn, q_dec)
            qp_up = c_up.multiply(qp_up, q_dec)
            den_up = c_up.subtract(one, qp_dn)
            den_dn = c_dn.subtract(one, qp_up)
            lo[r] = c_dn.divide(c_dn.multiply(omq2_dn, qprev_dn), c_up.multiply(den_up, den_up))
            hi[r] = c_up.divide(c_up.multiply(omq2_up, qprev_up), c_dn.multiply(den_dn, den_dn))
    return lo, hi


def verify_certified_continuous_bounds() -> dict:
    iv.dps = 30
    mp.mp.dps = 35
    z2_iv = (iv.pi ** 2) / iv.mpf(6)
    T222_iv = (iv.pi ** 6) / iv.mpf(2835)

    # --- A. Directed-rounding uniform lower bound on eta_E^Inoz(kappa) over ALL kappa in [0, inf] ---
    # Endpoint 1: kappa in [0, 0.015] (q in [exp(-0.03), 1]) using exact arcsin(x) <= x/sqrt(1-x^2) in mpmath.iv
    k1_iv = iv.mpf("0.015")
    du_iv = (z2_iv / iv.sqrt(iv.mpf(3))) * k1_iv
    dv_iv = (iv.sqrt(iv.mpf(3)) + iv.mpf(4) / iv.mpf(3)) * z2_iv * k1_iv
    x1_iv = du_iv / iv.sqrt(T222_iv)
    x2_iv = dv_iv / (iv.mpf(3) * iv.sqrt(T222_iv))
    th_ub_iv = x1_iv / iv.sqrt(iv.mpf(1) - x1_iv * x1_iv) + x2_iv / iv.sqrt(iv.mpf(1) - x2_iv * x2_iv)
    lb_small_k_iv = iv.cos(iv.mpf([mp.mpf("0"), th_ub_iv.b])) ** 2
    assert iv.exp(-iv.mpf("0.03")).b < mp.mpf("0.9705")

    # Endpoint 2: q in [0, 0.02] in mpmath.iv
    q0_iv = iv.mpf("0.02")
    x_iv = q0_iv * q0_iv
    omx_iv = iv.mpf(1) - x_iv
    r_g2_iv = x_iv * (iv.mpf(2) - x_iv) / (omx_iv ** 2)
    S0_iv, S1_iv = x_iv / omx_iv, x_iv / (omx_iv ** 2)
    S2_iv = x_iv * (iv.mpf(1) + x_iv) / (omx_iv ** 3)
    S3_iv = x_iv * (iv.mpf(1) + iv.mpf(4) * x_iv + x_iv * x_iv) / (omx_iv ** 4)
    r_w2_iv = (iv.mpf(4) / iv.mpf(9)) * (S3_iv + iv.mpf(5) * S2_iv + iv.mpf(8) * S1_iv + iv.mpf(4) * S0_iv)
    lb_small_q_iv = iv.mpf(1) / ((iv.mpf(1) + r_g2_iv) * (iv.mpf(1) + r_w2_iv))

    # Interior: q in [0.02, 0.9705] via 100% directed-rounding Decimal + mpmath.iv
    target_lb = Decimal("0.99430")
    stack: list[tuple[Decimal, Decimal, int]] = [
        (Decimal("0.02"), Decimal("0.20"), 14),
        (Decimal("0.20"), Decimal("0.40"), 18),
        (Decimal("0.40"), Decimal("0.70"), 26),
        (Decimal("0.70"), Decimal("0.88"), 42),
        (Decimal("0.88"), Decimal("0.9705"), 105),
    ]
    certified_eta_lb_dec = min(_iv_to_dec_lo(lb_small_k_iv), _iv_to_dec_lo(lb_small_q_iv))
    sub_count = 0
    while stack:
        a_d, b_d, M = stack.pop()
        sub_count += 1
        lb_d = _eta_interval_lb_directed(a_d, b_d, M, z2_iv)
        if lb_d >= target_lb:
            if lb_d < certified_eta_lb_dec:
                certified_eta_lb_dec = lb_d
        else:
            if b_d - a_d < Decimal("1e-7"):
                raise AssertionError(f"Directed-rounding certification failed on [{a_d}, {b_d}]: lb={lb_d}")
            mid_d = (a_d + b_d) / Decimal(2)
            stack.append((mid_d, b_d, M))
            stack.append((a_d, mid_d, M))
    certified_eta_lb = float(certified_eta_lb_dec)
    assert certified_eta_lb_dec >= target_lb, f"Certified eta_Inoz LB too low: {certified_eta_lb_dec}"

    # Verify exact point witness from referee: kappa = log(7/2)/2 (q = 2/7)
    k_ref = 0.5 * math.log(3.5)
    M_ref = 60
    fa_ref = f_inoz_array(k_ref, 2 * M_ref + 5)
    W_ref = W_matrix_from_f(fa_ref, M_ref)
    G_ref = g_inoz_matrix(k_ref, M_ref)
    eta_ref = float(np.sum(W_ref * G_ref) ** 2 / (np.sum(W_ref * W_ref) * np.sum(G_ref * G_ref)))
    assert eta_ref <= 0.994312897250, f"Referee upper bound at log(7/2)/2 violated: {eta_ref}"
    assert eta_ref >= certified_eta_lb, "Certified LB exceeded point value!"

    # Locate numerical minimum of eta_E^Inoz(kappa)
    def eta_point(kap: float) -> float:
        fa_ = f_inoz_array(kap, 90)
        W_ = W_matrix_from_f(fa_, 42)
        G_ = g_inoz_matrix(kap, 42)
        return float(np.sum(W_ * G_) ** 2 / (np.sum(W_ * W_) * np.sum(G_ * G_)))

    res_eta = opt.minimize_scalar(eta_point, bounds=(0.55, 0.72), method="bounded", options={"xatol": 1e-11})
    eta_min_num = float(res_eta.fun)
    kap_eta_min = float(res_eta.x)
    assert certified_eta_lb <= eta_min_num <= eta_ref

    # --- B. Directed-rounding bounds on coupling distance eps_1(alpha) over ALL alpha in (2, inf) ---
    # 1. Endpoint (2, 2.08]: witness kappa = 0 => eps_1(alpha) <= zeta(2) - zeta(2.08)
    #    Lower bound zeta(2.08) >= sum_{r=1}^{400} r^{-2.08} + int_{401}^inf x^{-2.08} dx in mpmath.iv!
    a_ep1 = iv.mpf("2.08")
    z208_lb_iv = sum(iv.exp(-a_ep1 * iv.log(iv.mpf(r))) for r in range(1, 401)) + iv.exp(
        (iv.mpf(1) - a_ep1) * iv.log(iv.mpf(401))
    ) / (a_ep1 - iv.mpf(1))
    ub_small_a_dec = _iv_to_dec_hi(z2_iv - z208_lb_iv)

    # 2. Endpoint [3.5, inf): witness kappa_match => sum_{r>=3} (r^-3.5 + q_{3.5}^(r-1)) in mpmath.iv
    #    q_{3.5} satisfies q/(1+q)^2 = 2^(-3.5) => q = (2^2.5 - 1) - sqrt((2^2.5 - 1)^2 - 1) -> exact algebraic!
    #    Actually cosh(k) = 2^(0.75) => exp(k) = c + sqrt(c^2 - 1), q = exp(-2k) = (c - sqrt(c^2 - 1))^2!
    c35_iv = iv.exp(iv.mpf("0.75") * iv.log(iv.mpf(2)))
    q35_iv = (c35_iv - iv.sqrt(c35_iv * c35_iv - iv.mpf(1))) ** 2
    ub_large_a_iv = (
        iv.exp(-iv.mpf("3.5") * iv.log(iv.mpf(3)))
        + iv.exp(-iv.mpf("2.5") * iv.log(iv.mpf(3))) / iv.mpf("2.5")
        + (q35_iv * q35_iv) / (iv.mpf(1) - q35_iv)
    )
    ub_large_a_dec = _iv_to_dec_hi(ub_large_a_iv)

    # 3. Interior [2.08, 3.50]: adaptive certification using 100% directed rounding (mpmath.iv + Decimal)
    R_cert = 800
    r_vec_f = np.arange(1, R_cert + 1, dtype=np.float64)
    target_eps_ub = Decimal("0.0990")
    a_stack: list[tuple[Decimal, Decimal]] = [
        (Decimal("2.08"), Decimal("2.20")),
        (Decimal("2.20"), Decimal("2.24")),
        (Decimal("2.24"), Decimal("2.29")),
        (Decimal("2.29"), Decimal("2.35")),
        (Decimal("2.35"), Decimal("2.55")),
        (Decimal("2.55"), Decimal("3.00")),
        (Decimal("3.00"), Decimal("3.50")),
    ]
    # Cache directed-rounding tables r^(-a) at interval endpoints so bisection reuses them!
    pow_cache: dict[Decimal, tuple[list[Decimal], list[Decimal]]] = {}

    def get_pow_bounds(a_d: Decimal) -> tuple[list[Decimal], list[Decimal]]:
        if a_d not in pow_cache:
            pow_cache[a_d] = _pow_r_neg_alpha_dec_bounds(R_cert, a_d)
        return pow_cache[a_d]

    certified_eps_ub_dec = max(ub_small_a_dec, ub_large_a_dec)
    a_sub_count = 0
    while a_stack:
        a_lo, a_hi = a_stack.pop()
        a_sub_count += 1
        am = (a_lo + a_hi) / Decimal(2)
        # Heuristic float64 search ONLY to pick a candidate witness q_w (converted to exact Decimal);
        # the actual upper bound verification is 100% rigorous directed rounding!
        fm_short = r_vec_f[:200] ** (-float(am))
        res_q = opt.minimize_scalar(
            lambda q: float(np.sum(np.abs(fm_short - ((1.0 - q) ** 2) * (q ** (r_vec_f[:200] - 1.0)) / ((1.0 - q ** r_vec_f[:200]) ** 2)))),
            bounds=(0.01, 0.92),
            method="bounded",
            options={"xatol": 1e-7},
        )
        q_w_dec = Decimal(f"{float(res_q.x):.8f}")
        fa_lo, fa_hi = get_pow_bounds(a_lo)
        fb_lo, fb_hi = get_pow_bounds(a_hi)
        fi_lo, fi_hi = _f_inoz_dec_bounds(R_cert, q_w_dec)
        # For every r, r^(-a) in [fb_lo[r], fa_hi[r]] and f_qw(r) in [fi_lo[r], fi_hi[r]],
        # so |r^(-a) - f_qw(r)| <= max(fa_hi[r] - fi_lo[r], fi_hi[r] - fb_lo[r]) (rounded UP)!
        with localcontext() as c_up:
            c_up.prec = 24
            c_up.rounding = ROUND_CEILING
            s_main = Decimal(0)
            for r in range(2, R_cert + 1):
                d1 = c_up.subtract(fa_hi[r], fi_lo[r])
                d2 = c_up.subtract(fi_hi[r], fb_lo[r])
                term = d1 if d1 >= d2 else d2
                if term > 0:
                    s_main = c_up.add(s_main, term)
        a_lo_iv = iv.mpf(str(a_lo))
        q_w_iv = iv.mpf(str(q_w_dec))
        tail_pl_iv = iv.exp((iv.mpf(1) - a_lo_iv) * iv.log(iv.mpf(R_cert))) / (a_lo_iv - iv.mpf(1))
        tail_in_iv = iv.exp(iv.mpf(R_cert) * iv.log(q_w_iv)) / (iv.mpf(1) - q_w_iv)
        with localcontext() as c_up:
            c_up.prec = 24
            c_up.rounding = ROUND_CEILING
            ub_dec = c_up.add(s_main, _iv_to_dec_hi(tail_pl_iv + tail_in_iv))
        if ub_dec <= target_eps_ub:
            if ub_dec > certified_eps_ub_dec:
                certified_eps_ub_dec = ub_dec
        else:
            if a_hi - a_lo < Decimal("1e-5"):
                raise AssertionError(f"Directed-rounding eps_1 UB failed on [{a_lo}, {a_hi}]: ub={ub_dec}")
            a_stack.append((am, a_hi))
            a_stack.append((a_lo, am))

    certified_eps_ub = float(certified_eps_ub_dec)
    assert certified_eps_ub_dec <= target_eps_ub, f"Certified eps_1 UB exceeded 0.0990: {certified_eps_ub_dec}"

    # 4. Directed-rounding LOWER bound on minimized eps_1(9/4) over ALL q in [0, 1]
    R_lb = 300
    f94_lo, f94_hi = _pow_r_neg_alpha_dec_bounds(R_lb, Decimal("2.25"))
    # Adaptive bisection on q in [0, 1] targeting > 0.0974 (fast & 100% directed-rounded!)
    q_stack: list[tuple[Decimal, Decimal]] = [(Decimal(k) / Decimal(20), Decimal(k + 1) / Decimal(20)) for k in range(20)]
    q_cache: dict[Decimal, tuple[list[Decimal], list[Decimal]]] = {}

    def get_f_q(q_d: Decimal) -> tuple[list[Decimal], list[Decimal]]:
        if q_d not in q_cache:
            q_cache[q_d] = _f_inoz_dec_bounds(R_lb, q_d)
        return q_cache[q_d]

    eps_lb_94_dec = Decimal("1")
    target_lb_94 = Decimal("0.09740")
    while q_stack:
        qa_d, qb_d = q_stack.pop()
        fa_lo_q, _ = get_f_q(qa_d)
        _, fb_hi_q = get_f_q(qb_d)
        with localcontext() as c_dn:
            c_dn.prec = 24
            c_dn.rounding = ROUND_FLOOR
            val_d = Decimal(0)
            for r in range(2, R_lb + 1):
                d1 = c_dn.subtract(f94_lo[r], fb_hi_q[r])
                d2 = c_dn.subtract(fa_lo_q[r], f94_hi[r])
                best = d1 if d1 >= d2 else d2
                if best > 0:
                    val_d = c_dn.add(val_d, best)
        if val_d >= target_lb_94 or (qb_d - qa_d) <= Decimal("0.0005"):
            if val_d < eps_lb_94_dec:
                eps_lb_94_dec = val_d
        else:
            qm_d = (qa_d + qb_d) / Decimal(2)
            q_stack.append((qm_d, qb_d))
            q_stack.append((qa_d, qm_d))
    eps_lb_94 = float(eps_lb_94_dec)
    assert eps_lb_94_dec > Decimal("0.096988957687199"), f"eps_1(9/4) directed LB below referee value: {eps_lb_94_dec}"

    # 5. Exact point checks at alpha = 9/4:
    #    (i) q = 647/1024 (< 0.099), (ii) r=2 matching (> 0.13)
    R_pt = 2000
    r_pt = np.arange(1, R_pt + 1, dtype=np.float64)
    f94_pt = r_pt ** (-2.25)
    tail_94 = zeta(2.25) - float(np.sum(f94_pt))

    def dist_94_at_q(q_val: float) -> float:
        fi_ = ((1.0 - q_val) ** 2) * (q_val ** (r_pt - 1.0)) / ((1.0 - q_val ** r_pt) ** 2)
        return float(np.sum(np.abs(f94_pt - fi_))) + tail_94

    q_ref = 647.0 / 1024.0
    dist_94_qref = dist_94_at_q(q_ref)
    assert dist_94_qref < 0.099, f"dist at q=647/1024 not < 0.099: {dist_94_qref}"
    assert eps_lb_94 <= dist_94_qref

    kap_match_94 = math.acosh(2.0 ** (2.25 / 2.0 - 1.0))
    q_match_94 = math.exp(-2.0 * kap_match_94)
    dist_94_match = dist_94_at_q(q_match_94)
    assert dist_94_match > 0.13, f"r=2 matched distance at alpha=9/4 not > 0.13: {dist_94_match}"

    return {
        "certified_eta_inoz_lb": certified_eta_lb,
        "eta_subintervals": sub_count,
        "eta_at_log7over2_half": eta_ref,
        "eta_min_num": eta_min_num,
        "kap_eta_min": kap_eta_min,
        "certified_eps1_ub": certified_eps_ub,
        "eps1_subintervals": a_sub_count,
        "certified_eps1_94_lb": eps_lb_94,
        "dist_94_q_647_1024": dist_94_qref,
        "dist_94_r2_match": dist_94_match,
    }


def verify_box_kernel_counterexample() -> dict:
    """
    Reproduce the referee's finite-range box-kernel counterexample:
    g_N(u, v) = 1 for 1 <= u, v <= N and 0 otherwise, confirming
    gamma(H_alpha, Q_{g_N}) = O(N^{-1/2}) -> 0 and
    eta(Q_{g_N}, J_E^alpha) = O(N^{-2}) -> 0 as N -> infinity.
    """
    alpha = 3.0
    M_w = 200
    u2 = np.arange(1, M_w + 1, dtype=np.float64)[:, None]
    v2 = np.arange(1, M_w + 1, dtype=np.float64)[None, :]
    W_full_sq = float(
        np.sum(
            ((u2 + v2) / (u2 ** alpha * v2 ** alpha)
             - u2 / (v2 ** alpha * (u2 + v2) ** alpha)
             - v2 / (u2 ** alpha * (u2 + v2) ** alpha)) ** 2
        )
    )
    rows = []
    for N in [4, 8, 16, 32]:
        K = 2 * N + 2
        f_arr = f_pl_array(alpha, 3 * K + 5)
        G = np.zeros((2 * K + 5, 2 * K + 5), dtype=np.float64)
        G[1 : N + 1, 1 : N + 1] = 1.0
        gam = math.sqrt(gamma_4body_sq(f_arr, G, K))
        W_N = W_matrix_from_f(f_arr, N)[1:, 1:]
        eta = float(np.sum(W_N) ** 2 / ((N * N) * W_full_sq))
        rows.append({"N": N, "gamma": round(gam, 6), "sqrtN_gamma": round(math.sqrt(N) * gam, 5), "eta": eta, "N2_eta": round(N * N * eta, 4)})
    # Monotone decay of both gamma and eta toward 0
    assert rows[-1]["gamma"] < 0.5 * rows[0]["gamma"]
    assert rows[-1]["eta"] < 0.02 * rows[0]["eta"]
    return {"alpha": alpha, "rows": rows}


# ============================================================================
# SECTION 4: Sum rules, Finite-Diameter Variational Benchmark & Leakage Table
# ============================================================================
def build_finite_diameter_3body_gamma(f_arr: np.ndarray, Dmax: int, K_eval: int = 22) -> tuple[float, float]:
    pairs = [(u, v) for u in range(1, Dmax) for v in range(u, Dmax - u + 1)]
    p_idx = {p: i for i, p in enumerate(pairs)}
    sq_mult = np.sqrt(np.array([1.0 if u == v else 2.0 for (u, v) in pairs], dtype=np.float64))
    n = len(pairs)
    A = np.zeros((n, n), dtype=np.float64)

    def get_is(a: int, b: int) -> tuple[int, float]:
        key = (a, b) if a <= b else (b, a)
        if key in p_idx:
            idx = p_idx[key]
            return idx, 1.0 / sq_mult[idx]
        return -1, 0.0

    for u in range(1, Dmax + 1):
        for v in range(1, Dmax + 1):
            for w in range(1, Dmax + 1):
                i012, s012 = get_is(u, v)
                i123, s123 = get_is(v, w)
                i013, s013 = get_is(u, v + w)
                i023, s023 = get_is(u + v, w)
                if i012 < 0 and i123 < 0 and i013 < 0 and i023 < 0:
                    continue
                f01, f12, f23 = f_arr[u], f_arr[v], f_arr[w]
                f02, f13, f03 = f_arr[u + v], f_arr[v + w], f_arr[u + v + w]
                r1: dict[int, float] = {}
                r2: dict[int, float] = {}
                for idx, sc, a1, a2 in (
                    (i012, s012, -f03 + f13, f03 - f23),
                    (i123, s123, -f02 + f03, f01 - f03),
                    (i013, s013, -f02 + f12, -f12 + f23),
                    (i023, s023, -f12 + f13, -f01 + f12),
                ):
                    if idx >= 0:
                        r1[idx] = r1.get(idx, 0.0) + a1 * sc
                        r2[idx] = r2.get(idx, 0.0) + a2 * sc
                keys = list(set(r1.keys()) | set(r2.keys()))
                for ka in keys:
                    va1, va2 = r1.get(ka, 0.0), r2.get(ka, 0.0)
                    for kb in keys:
                        vb1, vb2 = r1.get(kb, 0.0), r2.get(kb, 0.0)
                        A[ka, kb] += 0.5 * (va1 * vb1 + va2 * vb2 + 0.5 * (va1 * vb2 + va2 * vb1))

    evals, evecs = np.linalg.eigh(A)
    v_opt = evecs[:, 0]
    G_opt = np.zeros((2 * K_eval + 6, 2 * K_eval + 6), dtype=np.float64)
    for i, (u, v) in enumerate(pairs):
        val = float(v_opt[i] / sq_mult[i])
        G_opt[u, v] = val
        G_opt[v, u] = val
    gam_opt = math.sqrt(max(gamma_4body_sq(f_arr, G_opt, K_eval), 0.0))
    W_full = W_matrix_from_f(f_arr, 2 * K_eval + 5)
    eta_opt = float(np.sum(G_opt * W_full) ** 2 / (np.sum(G_opt * G_opt) * np.sum(W_full * W_full)))
    return gam_opt, eta_opt


def verify_sum_rules_and_leakage() -> dict:
    M_mt = 300
    u = np.arange(1, M_mt + 1, dtype=np.float64)[:, None]
    v = np.arange(1, M_mt + 1, dtype=np.float64)[None, :]
    T222_num = float(np.sum(1.0 / (u * u * v * v * (u + v) ** 2)))
    T222_exact = (math.pi ** 6) / 2835.0
    assert_close(T222_num, T222_exact, 5e-8, "Mordell-Tornheim T(2,2,2)")

    vS_hs = math.sqrt(0.5 * zeta(2.0))
    assert_close(vS_hs, math.pi / math.sqrt(12.0), 1e-14, "HS v_S_max == pi/sqrt(12)")
    JE_var_hs = (3.0 / 128.0) * 9.0 * T222_exact
    chiE_hs = (3.0 / 16.0) * zeta(4.0)
    vE_hs = math.sqrt(JE_var_hs / chiE_hs)
    assert_close(vE_hs, math.pi / math.sqrt(28.0), 1e-14, "HS v_E_max == pi/sqrt(28)")

    K_chk = 18
    fa_in = f_inoz_array(0.5, 4 * K_chk + 5)
    G_in = g_inoz_matrix(0.5, 2 * K_chk + 5)
    gam_in_self = math.sqrt(gamma_4body_sq(fa_in, G_in, K_chk))
    assert_close(gam_in_self, 0.0, 1e-14, "gamma(H_Inoz, Q3_Inoz) == 0")

    K_pl = 20
    D_opt = 11
    pl_results = {}
    for alpha in [2.05, 2.25, 2.5, 3.0, 4.0, 4.5, 6.0, 8.0, 10.0]:
        fa = f_pl_array(alpha, max(4 * K_pl + 10, 400))
        Wa = W_matrix_from_f(fa, 2 * K_pl + 5)
        gam_JE = math.sqrt(gamma_4body_sq(fa, Wa, K_pl))

        # r = 2 matching witness kappa_match
        kap_match = math.acosh(2.0 ** (alpha / 2.0 - 1.0))
        G_match = g_inoz_matrix(kap_match, 2 * K_pl + 5)
        gam_match = math.sqrt(max(gamma_4body_sq(fa, G_match, K_pl), 0.0))
        eta_match = float(np.sum(Wa * G_match) ** 2 / (np.sum(Wa * Wa) * np.sum(G_match * G_match)))

        # Best Inozemtsev witness over kappa >= 0
        res_g = opt.minimize_scalar(
            lambda kap: gamma_4body_sq(fa, g_inoz_matrix(kap, 2 * K_pl + 5), K_pl),
            bounds=(0.0, 8.0),
            method="bounded",
        )
        kap_g = float(res_g.x)
        G_opt = g_inoz_matrix(kap_g, 2 * K_pl + 5)
        gam_inoz = math.sqrt(max(float(res_g.fun), 0.0))
        eta_inoz = float(np.sum(Wa * G_opt) ** 2 / (np.sum(Wa * Wa) * np.sum(G_opt * G_opt)))

        # Minimized l1 distance vs r=2 matched l1 distance
        R_l1 = 400
        tail_pl = zeta(alpha) - float(np.sum(fa[1 : R_l1 + 1]))

        def l1_dist(kap: float) -> float:
            fi = f_inoz_array(kap, R_l1)
            return float(np.sum(np.abs(fa[1 : R_l1 + 1] - fi[1 : R_l1 + 1]))) + tail_pl

        res_l1 = opt.minimize_scalar(l1_dist, bounds=(0.0, 8.0), method="bounded", options={"xatol": 1e-11})
        kap_l1 = float(res_l1.x)
        eps1_match = l1_dist(kap_match)
        eps1_min = min(float(res_l1.fun), eps1_match)

        mu = min(1.0, kap_l1)
        fi_lr = f_inoz_array(kap_l1, 200)
        r_idx = np.arange(1, 201, dtype=np.float64)
        S0 = float(np.sum(fi_lr[1:]))
        Smu = float(np.sum(fi_lr[1:] * np.exp(mu * r_idx)))
        v_lr = 3.0 * (S0 + Smu) / mu

        # Finite-diameter (D=11) variational optimum
        gam_D11, eta_D11 = build_finite_diameter_3body_gamma(fa, D_opt)

        K_s = 120
        fa_s = f_pl_array(alpha, 2 * K_s + 5)
        wa_s = np.arange(0, 2 * K_s + 6, dtype=np.float64) * fa_s
        gam_JS = math.sqrt(gamma_spin_sq(fa_s, wa_s, K_s))

        vS_max = math.sqrt(0.5 * zeta(2.0 * alpha - 2.0))
        W_sum_sq = float(np.sum(Wa[1:, 1:] ** 2))
        vE_max = math.sqrt(W_sum_sq / (8.0 * zeta(2.0 * alpha)))

        pl_results[f"{alpha:.2f}"] = {
            "eps1_min": round(eps1_min, 6),
            "eps1_match": round(eps1_match, 6),
            "v_lr": round(v_lr, 2),
            "gam_JE": round(gam_JE, 6),
            "gam_Inoz_match": round(gam_match, 6),
            "eta_Inoz_match": round(eta_match, 5),
            "gam_Inoz_opt": round(gam_inoz, 6),
            "eta_Inoz_opt": round(eta_inoz, 5),
            "gam_D11": round(gam_D11, 6),
            "eta_D11": round(eta_D11, 5),
            "gam_JS": round(gam_JS, 5),
            "vS_max": round(vS_max, 5),
            "vE_max": round(vE_max, 5),
        }

    # Check alpha -> infinity scaling for r=2 matched Inozemtsev witness at alpha=10:
    g_m_10 = pl_results["10.00"]["gam_Inoz_match"]
    assert 1.1 < g_m_10 * (3.0 ** 10) < 1.45, f"3^10*gam_Inoz_match(10) unexpected: {g_m_10 * 3**10}"

    return {"T222_exact": T222_exact, "pl_table": pl_results}


# ============================================================================
# SECTION 5: Exact Diagonalization on L=8 Open Chain & L=10 Periodic Ring
# ============================================================================
def verify_ed_open_chain() -> dict:
    L = 8
    dim = 1 << L
    I2 = np.eye(2, dtype=np.complex128)
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128) / 2.0
    sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128) / 2.0
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128) / 2.0
    Sx, Sy, Sz = [], [], []
    for i in range(L):
        for lst, m in ((Sx, sx), (Sy, sy), (Sz, sz)):
            op = np.array([[1.0]], dtype=np.complex128)
            for j in range(L):
                op = np.kron(op, m if j == i else I2)
            lst.append(op)

    def dot(i: int, j: int) -> np.ndarray:
        return Sx[i] @ Sx[j] + Sy[i] @ Sy[j] + Sz[i] @ Sz[j]

    def cross_z(i: int, j: int) -> np.ndarray:
        return Sx[i] @ Sy[j] - Sy[i] @ Sx[j]

    def triple(i: int, j: int, k: int) -> np.ndarray:
        return (
            Sx[i] @ (Sy[j] @ Sz[k] - Sz[j] @ Sy[k])
            + Sy[i] @ (Sz[j] @ Sx[k] - Sx[j] @ Sz[k])
            + Sz[i] @ (Sx[j] @ Sy[k] - Sy[j] @ Sx[k])
        )

    alpha = 3.0
    H = np.zeros((dim, dim), dtype=np.complex128)
    h_sites = [np.zeros((dim, dim), dtype=np.complex128) for _ in range(L)]
    for i in range(L):
        for j in range(i + 1, L):
            bij = ((j - i) ** (-alpha)) * dot(i, j)
            H += bij
            h_sites[i] += 0.5 * bij
            h_sites[j] += 0.5 * bij

    P_S = sum(x * Sz[x] for x in range(L))
    P_E = sum(x * h_sites[x] for x in range(L))
    J_S_comm = 1j * (H @ P_S - P_S @ H)
    J_E_comm = 1j * (H @ P_E - P_E @ H)

    J_S_form = sum((j - i) * ((j - i) ** (-alpha)) * cross_z(i, j) for i in range(L) for j in range(i + 1, L))
    J_E_form = np.zeros((dim, dim), dtype=np.complex128)
    for a in range(L):
        for b in range(a + 1, L):
            for c in range(b + 1, L):
                u, v = b - a, c - b
                W = (
                    (u + v) * (u ** (-alpha)) * (v ** (-alpha))
                    - u * (v ** (-alpha)) * ((u + v) ** (-alpha))
                    - v * (u ** (-alpha)) * ((u + v) ** (-alpha))
                )
                J_E_form += 0.5 * W * triple(a, b, c)

    err_JS = float(np.linalg.norm(J_S_comm - J_S_form))
    err_JE = float(np.linalg.norm(J_E_comm - J_E_form))
    assert_close(err_JS, 0.0, 1e-14, "L=8 open J_S formula")
    assert_close(err_JE, 0.0, 1e-13, "L=8 open J_E formula")
    assert_close(abs(np.trace(J_S_comm @ J_E_comm) / dim), 0.0, 1e-14, "<J_S J_E> == 0")

    evals, evecs = np.linalg.eigh(H)
    dE = evals[:, None] - evals[None, :]
    J_E_eb = evecs.conj().T @ J_E_comm @ evecs
    P_E_eb = evecs.conj().T @ P_E @ evecs
    Sz0_eb = evecs.conj().T @ Sz[0] @ evecs
    SzL_eb = evecs.conj().T @ Sz[L - 1] @ evecs
    h0_eb = evecs.conj().T @ h_sites[0] @ evecs

    C_E_far = float(np.real(np.trace(h_sites[L - 1] @ h_sites[0]) / dim))
    C_E_pred = 3.0 / (64.0 * ((L - 1) ** (2.0 * alpha)))
    assert_close(C_E_far, C_E_pred, 1e-15, "C_E(L-1, 0) exact static power law")

    # Initial spin curvature (1/2) d^2/dt^2 C_S(L-1, 0) == 1/(16 (L-1)^{2 alpha})
    dd_CS_0 = float(np.real(-np.sum((dE ** 2) * SzL_eb * Sz0_eb.T) / dim))
    assert_close(0.5 * dd_CS_0, 1.0 / (16.0 * ((L - 1) ** (2.0 * alpha))), 1e-15, "Exact spin curvature at t=0")

    cross_t = abs(np.sum((SzL_eb * np.exp(1j * dE * 2.5)) * h0_eb.T) / dim)
    assert_close(float(cross_t), 0.0, 1e-14, "<S_{L-1}^z(t) h_0> == 0")

    norm_JE = math.sqrt(float(np.sum(np.abs(J_E_eb) ** 2)) / dim)
    gam_JE = math.sqrt(float(np.sum((dE ** 2) * (np.abs(J_E_eb) ** 2))) / dim) / norm_JE
    max_dip_err = 0.0
    for t in [0.5, 2.0, 5.0, 10.0]:
        kern = np.where(np.abs(dE) > 1e-12, (2.0 * np.sin(0.5 * dE * t) / np.where(np.abs(dE) > 1e-12, dE, 1.0)) ** 2, t * t)
        I_sq = float(np.sum((np.abs(J_E_eb) ** 2) * kern)) / dim
        P_sq = float(np.sum((np.abs(P_E_eb) ** 2) * (2.0 - 2.0 * np.cos(dE * t)))) / dim
        max_dip_err = max(max_dip_err, abs(I_sq - P_sq))
        lb = norm_JE * max(0.0, t - (1.0 / 6.0) * (gam_JE ** 2) * (t ** 3))
        ub = norm_JE * t
        val = math.sqrt(I_sq)
        if not (lb - 1e-12 <= val <= ub + 1e-12):
            raise AssertionError(f"Bound violated at t={t}: lb={lb}, val={val}, ub={ub}")
    assert_close(max_dip_err, 0.0, 1e-13, "L=8 finite-volume dipole identity")

    # 4-site cluster bridge-cancellation check for t^4 Taylor coefficient
    c4_vals = []
    for x_sep in [10, 20, 40]:
        pos = [0, 1, x_sep - 1, x_sep]
        N4 = 4
        s4 = []
        for idx_s in range(N4):
            ops = []
            for m in (sx, sy, sz):
                op = np.array([[1.0]], dtype=np.complex128)
                for j in range(N4):
                    op = np.kron(op, m if j == idx_s else I2)
                ops.append(op)
            s4.append(ops)
        H4 = sum(
            (abs(pos[j] - pos[i]) ** (-2.5)) * sum(s4[i][c] @ s4[j][c] for c in range(3))
            for i in range(N4)
            for j in range(i + 1, N4)
        )
        S0, Sx_ = s4[0][2], s4[3][2]
        d2_x = -(H4 @ (H4 @ Sx_ - Sx_ @ H4) - (H4 @ Sx_ - Sx_ @ H4) @ H4)
        d2_0 = -(H4 @ (H4 @ S0 - S0 @ H4) - (H4 @ S0 - S0 @ H4) @ H4)
        c4 = float(np.real(np.trace(d2_x @ d2_0) / 16.0)) / 24.0
        c4_vals.append(abs(c4) * (x_sep ** 5.0))
    assert c4_vals[-1] < c4_vals[0], "Bridge cancellation scaling failed"

    return {
        "L8_err_JS": err_JS,
        "L8_err_JE": err_JE,
        "L8_max_dipole_err": max_dip_err,
        "L8_spin_curvature_err": abs(0.5 * dd_CS_0 - 1.0 / (16.0 * ((L - 1) ** (2.0 * alpha)))),
    }


def verify_ed_periodic_ring() -> dict:
    L = 10
    dim = 1 << L
    sectors: dict[int, list[int]] = {k: [] for k in range(L + 1)}
    for s in range(dim):
        sectors[s.bit_count()].append(s)
    sec_arr = {k: np.array(v, dtype=np.int32) for k, v in sectors.items()}
    rmax = (L - 1) // 2

    def build_H_sec(states: np.ndarray, f_arr: np.ndarray) -> np.ndarray:
        n = len(states)
        imap = {int(s): idx for idx, s in enumerate(states)}
        H = np.zeros((n, n), dtype=np.float64)
        ar = np.arange(n)
        for i in range(L):
            bi = (states >> i) & 1
            for j in range(i + 1, L):
                d = min(j - i, L - (j - i))
                coeff = f_arr[d]
                if coeff == 0.0:
                    continue
                bj = (states >> j) & 1
                same = bi == bj
                H[ar, ar] += coeff * np.where(same, 0.25, -0.25)
                diff = np.where(~same)[0]
                if len(diff) > 0:
                    fl = states[diff] ^ ((1 << i) | (1 << j))
                    tgt = np.array([imap[int(s)] for s in fl], dtype=np.int32)
                    H[tgt, diff] += 0.5 * coeff
        return H

    def build_JE_sec(states: np.ndarray, W_mat: np.ndarray) -> np.ndarray:
        n = len(states)
        imap = {int(s): idx for idx, s in enumerate(states)}
        M = np.zeros((n, n), dtype=np.float64)
        for x in range(L):
            for u in range(1, rmax + 1):
                for v in range(1, rmax + 1 - u):
                    w = W_mat[u, v]
                    if w == 0.0:
                        continue
                    a, b, c = x, (x + u) % L, (x + u + v) % L
                    for p, q, r in ((a, b, c), (b, c, a), (c, a, b)):
                        sz_p = np.where(((states >> p) & 1) == 1, 0.5, -0.5)
                        bq = (states >> q) & 1
                        br = (states >> r) & 1
                        m1 = np.where((bq == 1) & (br == 0))[0]
                        if len(m1) > 0:
                            fl = states[m1] ^ ((1 << q) | (1 << r))
                            tgt = np.array([imap[int(s)] for s in fl], dtype=np.int32)
                            M[tgt, m1] += 0.25 * w * sz_p[m1]
                        m2 = np.where((bq == 0) & (br == 1))[0]
                        if len(m2) > 0:
                            fl = states[m2] ^ ((1 << q) | (1 << r))
                            tgt = np.array([imap[int(s)] for s in fl], dtype=np.int32)
                            M[tgt, m2] -= 0.25 * w * sz_p[m2]
        return 1j * M

    def build_JS_sec(states: np.ndarray, f_arr: np.ndarray) -> np.ndarray:
        n = len(states)
        imap = {int(s): idx for idx, s in enumerate(states)}
        M = np.zeros((n, n), dtype=np.float64)
        for x in range(L):
            for r in range(1, rmax + 1):
                c = r * f_arr[r]
                if c == 0.0:
                    continue
                a, b = x, (x + r) % L
                ba = (states >> a) & 1
                bb = (states >> b) & 1
                m1 = np.where((ba == 1) & (bb == 0))[0]
                if len(m1) > 0:
                    fl = states[m1] ^ ((1 << a) | (1 << b))
                    tgt = np.array([imap[int(s)] for s in fl], dtype=np.int32)
                    M[tgt, m1] += 0.5 * c
                m2 = np.where((ba == 0) & (bb == 1))[0]
                if len(m2) > 0:
                    fl = states[m2] ^ ((1 << a) | (1 << b))
                    tgt = np.array([imap[int(s)] for s in fl], dtype=np.int32)
                    M[tgt, m2] -= 0.5 * c
        return 1j * M

    times = [0.0, 5.0, 20.0, 50.0]
    models = [
        ("NN_XXX", lambda r: 1.0 if r == 1 else 0.0),
        ("PL_a6.0", lambda r: r ** (-6.0)),
        ("PL_a3.0", lambda r: r ** (-3.0)),
        ("PL_a2.5", lambda r: r ** (-2.5)),
    ]
    out = {}
    for name, f_fn in models:
        f_arr = np.zeros(L // 2 + 1, dtype=np.float64)
        for r in range(1, L // 2 + 1):
            f_arr[r] = f_fn(r)
        W_mat = np.zeros((rmax + 1, rmax + 1), dtype=np.float64)
        for u in range(1, rmax + 1):
            for v in range(1, rmax + 1 - u):
                W_mat[u, v] = (u + v) * f_arr[u] * f_arr[v] - u * f_arr[v] * f_arr[u + v] - v * f_arr[u] * f_arr[u + v]

        C_JE = np.zeros(len(times), dtype=np.float64)
        C_JS = np.zeros(len(times), dtype=np.float64)
        norm_JE_sq = 0.0
        comm_JE_sq = 0.0
        for k in range(L + 1):
            st = sec_arr[k]
            H_k = build_H_sec(st, f_arr)
            JE_k = build_JE_sec(st, W_mat)
            JS_k = build_JS_sec(st, f_arr)
            evals, evecs = np.linalg.eigh(H_k)
            JE_eb = evecs.conj().T @ JE_k @ evecs
            JS_eb = evecs.conj().T @ JS_k @ evecs
            dE = evals[:, None] - evals[None, :]
            aJE2 = np.abs(JE_eb) ** 2
            aJS2 = np.abs(JS_eb) ** 2
            norm_JE_sq += float(np.sum(aJE2))
            comm_JE_sq += float(np.sum((dE ** 2) * aJE2))
            for ti, t in enumerate(times):
                c_dt = np.cos(dE * t)
                C_JE[ti] += float(np.sum(aJE2 * c_dt))
                C_JS[ti] += float(np.sum(aJS2 * c_dt))
        C_JE /= dim * L
        C_JS /= dim * L
        gam_L = math.sqrt(comm_JE_sq / norm_JE_sq)
        out[name] = {
            "C_JE_0": round(float(C_JE[0]), 6),
            "gam_JE_L10": round(gam_L, 6),
            "C_JE_normed": [round(float(x / C_JE[0]), 5) for x in C_JE],
            "C_JS_0": round(float(C_JS[0]), 6),
            "C_JS_normed": [round(float(x / C_JS[0]), 5) for x in C_JS],
        }
        if name == "NN_XXX":
            assert_close(gam_L, 0.0, 1e-13, "L=10 NN XXX exact energy current conservation")
            assert_close(float(C_JE[0]), 3.0 / 32.0, 1e-14, "L=10 NN XXX <J_E^2>/L = 3/32")
            assert_close(float(C_JS[0]), 1.0 / 8.0, 1e-14, "L=10 NN XXX <J_S^2>/L = 1/8")

    assert out["PL_a6.0"]["C_JE_normed"][-1] > 0.999
    assert out["PL_a3.0"]["C_JE_normed"][-1] > 0.98
    assert out["PL_a2.5"]["C_JE_normed"][-1] > 0.98
    return out


def main() -> None:
    t0 = time.time()
    r1 = verify_su2_identities()
    r2 = verify_symbolic_nonexistence_theorems()
    r3 = verify_certified_continuous_bounds()
    r4 = verify_box_kernel_counterexample()
    r5 = verify_sum_rules_and_leakage()
    r6 = verify_ed_open_chain()
    r7 = verify_ed_periodic_ring()
    elapsed = time.time() - t0

    print("=== PC-10565 VERIFICATION SUMMARY (REVISION 1) ===")
    print(f"[PASS] 1. SU(2) 2/3/4-body commutator & Gram identities (max err = {r1['max_err']:.2e})")
    print(f"[PASS] 2. Exact 2-body & 3-body non-existence proofs (h'(a) >= {r2['h_prime_lower_bound']:.6f} > 0 for all a >= 2)")
    print(
        f"[PASS] 3. Certified Inozemtsev Mazur fraction over ALL kappa in [0, inf] ({r3['eta_subintervals']} subintervals): "
        f"eta_E^Inoz >= {r3['certified_eta_inoz_lb']:.8f} >= 0.99430; "
        f"eta(log(7/2)/2) = {r3['eta_at_log7over2_half']:.12f} <= 0.994312897250; "
        f"min ~ {r3['eta_min_num']:.10f} at kappa ~ {r3['kap_eta_min']:.6f}"
    )
    print(
        f"[PASS] 4. Certified coupling distance eps_1(alpha) over ALL alpha > 2 ({r3['eps1_subintervals']} subintervals): "
        f"sup eps_1 <= {r3['certified_eps1_ub']:.7f} <= 0.0990; "
        f"eps_1(9/4) >= {r3['certified_eps1_94_lb']:.12f} > 0.096988957687199; "
        f"dist(9/4, q=647/1024) = {r3['dist_94_q_647_1024']:.10f} < 0.099; "
        f"eps_1^match(9/4) = {r3['dist_94_r2_match']:.10f} > 0.13"
    )
    print("[PASS] 5. Box-kernel counterexample g_N(u,v) = 1_{1<=u,v<=N} at alpha = 3.0:")
    for row in r4["rows"]:
        print(f"          N={row['N']:2d}: gamma={row['gamma']:.6f} (sqrt(N)*gamma={row['sqrtN_gamma']:.5f}), eta={row['eta']:.3e} (N^2*eta={row['N2_eta']:.4f})")

    print("\n--- Power-Law H_alpha Quantitative Table (J = 1) ---")
    header = (
        f"{'alpha':>6s} | {'eps1_min':>8s} | {'eps1_m':>8s} | {'v_LR':>6s} | "
        f"{'gam(J_E)':>8s} | {'gam_Im':>8s} | {'gam_Io':>8s} | {'gam_D11':>8s} | {'eta_D11':>7s} | {'gam(J_S)':>8s}"
    )
    print(header)
    print("-" * len(header))
    for al, row in r5["pl_table"].items():
        print(
            f"{al:>6s} | {row['eps1_min']:8.6f} | {row['eps1_match']:8.6f} | {row['v_lr']:6.2f} | "
            f"{row['gam_JE']:8.6f} | {row['gam_Inoz_match']:8.6f} | {row['gam_Inoz_opt']:8.6f} | "
            f"{row['gam_D11']:8.6f} | {row['eta_D11']:7.5f} | {row['gam_JS']:8.5f}"
        )

    print(
        f"\n[PASS] 6. L=8 open-chain ED (J_S err={r6['L8_err_JS']:.2e}, J_E err={r6['L8_err_JE']:.2e}, "
        f"dipole err={r6['L8_max_dipole_err']:.2e}, spin curvature err={r6['L8_spin_curvature_err']:.2e})"
    )
    print("[PASS] 7. L=10 Periodic Ring ED Current Autocorrelations (t = 0, 5, 20, 50):")
    for name, row in r7.items():
        print(f"          {name:8s}: gam_JE={row['gam_JE_L10']:.5f}, C_JE(t)/C_JE(0)={row['C_JE_normed']}, C_JS(t)/C_JS(0)={row['C_JS_normed']}")

    verdict = {
        "problem": "PC-10565",
        "status": "PASS",
        "elapsed_seconds": round(elapsed, 3),
        "checks_passed": 7,
        "h_prime_lower_bound": round(r2["h_prime_lower_bound"], 6),
        "certified_eta_inoz_lb": round(r3["certified_eta_inoz_lb"], 6),
        "eta_at_log7over2_half": round(r3["eta_at_log7over2_half"], 12),
        "certified_eps1_ub": round(r3["certified_eps1_ub"], 6),
        "certified_eps1_94_lb": round(r3["certified_eps1_94_lb"], 12),
        "dist_94_r2_match": round(r3["dist_94_r2_match"], 6),
    }
    print("\nVERDICT_JSON:", json.dumps(verdict, sort_keys=True))


if __name__ == "__main__":
    main()
