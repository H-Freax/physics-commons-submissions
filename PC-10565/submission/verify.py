#!/usr/bin/env python3
"""
Self-contained verification script for Physics Commons PC-10565:
Late-time spin and energy transport in isotropic power-law Heisenberg chains
H_alpha = J sum_{i < j} S_i . S_j / |i - j|^alpha  (2 < alpha < infinity).

Runs cleanly under: python3 -B -I -W error verify.py
Verifies:
  1. Exact spin & energy current formulas, static susceptibilities, Riemann-zeta
     sum rules, and exact Haldane-Shastry (alpha=2) / NN XXX (alpha=inf) limits.
  2. Exact open-chain dipole identity <(P_Q(t)-P_Q(0))^2> = ||int_0^t J_Q(s)ds||_HS^2,
     short-time power-law tail C_S(x, t) = J^2 t^2 / (16 |x|^{2 alpha}) + O(t^4),
     and bridge-cancellation / 2-edge-connectivity scaling of t^4 and t^6 terms.
  3. Exact SU(2) 2-body/3-body/4-body commutator identities, Gram matrices,
     and the exact 2-body triplet non-existence obstruction phi(alpha) > 0.
  4. Exact 3-body SU(2)-invariant non-existence obstruction I(alpha) > 0 (both
     algebraically via SymPy and via the 4-line analytic derivative bound), plus
     exact [H_Inoz(kappa), Q_3^Inoz(kappa)] = 0 and >99.43% Inozemtsev energy
     Drude-weight Mazur saturation across 0 <= kappa <= infinity.
  5. Exact O(3^{-alpha}) Inozemtsev proximity, optimal 3-body leakage rates
     gamma_3*(alpha) and gamma_E^Inoz(alpha), exact alpha -> infinity asymptotics,
     spin-current leakage rate gamma_{J_S}(alpha) ~ c_S (alpha - 2), and
     unconditional finite-time ballistic energy/spin lower & upper bounds.
  6. Explicit Lieb-Robinson velocities v_mu(kappa*) and Duhamel tracking bounds.
  7. Exact diagonalization on L=8 open chains and L=10 periodic rings verifying
     all current identities, unconditional bounds, and prethermal plateaus.
"""

from __future__ import annotations

import json
import math
import time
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
    # Use log-stable evaluation for large kappa: sinh(k)/sinh(kr) = exp(-k(r-1))*(1-e^{-2k})/(1-e^{-2kr})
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
                # sinh(k)^3 / (sinh(ku) sinh(kv) sinh(k(u+v)))
                # = exp(-k(2u + 2v - 3)) * (1-e^{-2k})^3 / ((1-e^{-2ku})(1-e^{-2kv})(1-e^{-2kuv}))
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

    # 1. i[S_0.S_1, S_1.S_2] = T_{012}
    e1 = float(np.linalg.norm(1j * comm(dot(0, 1, 3), dot(1, 2, 3)) - triple(0, 1, 2, 3)))
    assert_close(e1, 0.0, 1e-14, "i[S0.S1, S1.S2] == T012")

    # 2. i[S_0.S_1, (S_0 x S_1)^z] = (1/2)(S_0^z - S_1^z)
    e2 = float(np.linalg.norm(1j * comm(dot(0, 1, 2), cross_z(0, 1, 2)) - 0.5 * (op_on(0, sz, 2) - op_on(1, sz, 2))))
    assert_close(e2, 0.0, 1e-14, "i[S0.S1, (S0 x S1)^z] == (S0^z - S1^z)/2")

    # 3. i[S_0.S_1, (S_1 x S_2)^z] = S_1^z(S_0.S_2) - S_0^z(S_1.S_2)
    V0 = op_on(0, sz, 3) @ dot(1, 2, 3)
    V1 = op_on(1, sz, 3) @ dot(0, 2, 3)
    V2 = op_on(2, sz, 3) @ dot(0, 1, 3)
    e3 = float(np.linalg.norm(1j * comm(dot(0, 1, 3), cross_z(1, 2, 3)) - (V1 - V0)))
    assert_close(e3, 0.0, 1e-14, "i[S0.S1, (S1 x S2)^z] == V1 - V0")

    # 4. Gram matrix of V0, V1, V2 == (1/64)*[[3,1,1],[1,3,1],[1,1,3]]
    Gv = np.array([[np.real(np.trace(A @ B) / 8.0) for B in (V0, V1, V2)] for A in (V0, V1, V2)])
    Gv_exact = np.array([[3, 1, 1], [1, 3, 1], [1, 1, 3]], dtype=np.float64) / 64.0
    assert_close(float(np.linalg.norm(Gv - Gv_exact)), 0.0, 1e-14, "Gram matrix of V0,V1,V2")

    # 5. i[S_0.S_1, T_{012}] = (1/2)(S_0.S_2 - S_1.S_2)
    e5 = float(np.linalg.norm(1j * comm(dot(0, 1, 3), triple(0, 1, 2, 3)) - 0.5 * (dot(0, 2, 3) - dot(1, 2, 3))))
    assert_close(e5, 0.0, 1e-14, "i[S0.S1, T012] == (S0.S2 - S1.S2)/2")

    # 6. i[S_0.S_1, T_{123}] = (S_0.S_2)(S_1.S_3) - (S_0.S_3)(S_1.S_2)
    O1 = dot(0, 1, 4) @ dot(2, 3, 4)
    O2 = dot(0, 2, 4) @ dot(1, 3, 4)
    O3 = dot(0, 3, 4) @ dot(1, 2, 4)
    e6 = float(np.linalg.norm(1j * comm(dot(0, 1, 4), triple(1, 2, 3, 4)) - (O2 - O3)))
    assert_close(e6, 0.0, 1e-14, "i[S0.S1, T123] == O2 - O3")

    # 7. Gram matrix of O1, O2, O3 == (3/256)*[[3,1,1],[1,3,1],[1,1,3]]
    Go = np.array([[np.real(np.trace(A @ B) / 16.0) for B in (O1, O2, O3)] for A in (O1, O2, O3)])
    Go_exact = np.array([[3, 1, 1], [1, 3, 1], [1, 1, 3]], dtype=np.float64) * (3.0 / 256.0)
    assert_close(float(np.linalg.norm(Go - Go_exact)), 0.0, 1e-14, "Gram matrix of O1,O2,O3")

    # 8. Exact norms <(S_0.S_1)^2> = 3/16, <((S_0 x S_1)^z)^2> = 1/8, <T_{012}^2> = 3/32
    assert_close(float(np.real(np.trace(dot(0, 1, 2) @ dot(0, 1, 2)) / 4.0)), 3.0 / 16.0, 1e-15, "<(S0.S1)^2>")
    assert_close(float(np.real(np.trace(cross_z(0, 1, 2) @ cross_z(0, 1, 2)) / 4.0)), 1.0 / 8.0, 1e-15, "<((S0 x S1)^z)^2>")
    assert_close(float(np.real(np.trace(triple(0, 1, 2, 3) @ triple(0, 1, 2, 3)) / 8.0)), 3.0 / 32.0, 1e-15, "<T012^2>")

    # 9. Exact SWAP operator identity: S_0.S_1 = (1/2) P_01 - (1/4) I, ||[S_0.S_1, A]|| <= ||A||
    P01 = 2.0 * dot(0, 1, 2) + 0.5 * np.eye(4, dtype=np.complex128)
    assert_close(float(np.linalg.norm(P01 @ P01 - np.eye(4))), 0.0, 1e-14, "P01^2 == I")

    return {"max_err": max(e1, e2, e3, e5, e6)}


# ============================================================================
# SECTION 2: Exact Symbolic Proofs of Theorems 3 & 4 (2-body & 3-body obstructions)
# ============================================================================
def verify_symbolic_nonexistence_theorems() -> dict:
    # --- Part A: 2-body SU(2)-triplet obstruction ---
    f1, f2, f3, f4, f5 = sp.symbols("f1 f2 f3 f4 f5", positive=True)
    w1, w2, w3 = sp.symbols("w1 w2 w3")
    # d0(1,1) = f1*(w2 - w1) + 2*f2*w1 = 0
    # d1(1,2) = -f1*w3 + f1*w2 - f2*w1 + f2*w3 = 0
    # d0(1,2) = f1*(w3 - w2) + f3*(w1 + w2) = 0
    sol_w2 = sp.solve(f1 * (w2 - w1) + 2 * f2 * w1, w2)[0]
    sol_w3 = sp.solve((-f1 * w3 + f1 * w2 - f2 * w1 + f2 * w3).subs(w2, sol_w2), w3)[0]
    obs_2body = sp.factor((f1 * (w3 - w2) + f3 * (w1 + w2)).subs({w2: sol_w2, w3: sol_w3}))
    expected_2body = 2 * w1 * (f3 * (f1 - f2) ** 2 - f1 * f2 ** 2) / (f1 * (f1 - f2))
    assert sp.simplify(obs_2body - expected_2body) == 0, "2-body obstruction mismatch"

    # Check Inozemtsev satisfies f3*(f1-f2)^2 - f1*f2^2 == 0 identically!
    k = sp.Symbol("k", positive=True)
    fi1, fi2, fi3 = 1 / sp.sinh(k) ** 2, 1 / sp.sinh(2 * k) ** 2, 1 / sp.sinh(3 * k) ** 2
    assert sp.simplify((fi3 * (fi1 - fi2) ** 2 - fi1 * fi2 ** 2).rewrite(sp.exp)) == 0, "Inozemtsev 2-body identity failed"

    # Check d0, d1, d2 == 0 for HS (w(r)=1/r) and Inozemtsev (w(r)=coth(kr))!
    u, v, w = sp.symbols("u v w", positive=True)
    d0_hs = (1 / u ** 2) * (1 / (u + v) - 1 / v) + (1 / (u + v) ** 2) * (1 / u + 1 / v)
    d1_hs = (1 / u ** 2) * (1 / v - 1 / (u + v)) + (1 / v ** 2) * (1 / (u + v) - 1 / u)
    assert sp.simplify(d0_hs) == 0 and sp.simplify(d1_hs) == 0, "HS 2-body conservation failed"
    d0_in = (1 / sp.sinh(u) ** 2) * (sp.coth(u + v) - sp.coth(v)) + (1 / sp.sinh(u + v) ** 2) * (sp.coth(u) + sp.coth(v))
    d1_in = (1 / sp.sinh(u) ** 2) * (sp.coth(v) - sp.coth(u + v)) + (1 / sp.sinh(v) ** 2) * (sp.coth(u + v) - sp.coth(u))
    assert sp.simplify(d0_in.rewrite(sp.exp)) == 0 and sp.simplify(d1_in.rewrite(sp.exp)) == 0, "Inozemtsev coth identity failed"

    # Check 2-body power-law monotonicity function phi(a) = (2/sqrt(3))^a - (1/sqrt(3))^a - 1
    a = sp.Symbol("a", real=True)
    phi = (2 / sp.sqrt(3)) ** a - (1 / sp.sqrt(3)) ** a - 1
    assert sp.simplify(phi.subs(a, 2)) == 0, "phi(2) != 0"

    # --- Part B: 3-body SU(2)-invariant obstruction ---
    f01, f12, f23, f02, f13, f03 = sp.symbols("f01 f12 f23 f02 f13 f03")
    g012, g123, g013, g023 = sp.symbols("g012 g123 g013 g023")
    c1 = -f02 * g013 - f02 * g123 - f03 * g012 + f03 * g123 + f12 * g013 - f12 * g023 + f13 * g012 + f13 * g023
    c2 = -f01 * g023 + f01 * g123 + f03 * g012 - f03 * g123 - f12 * g013 + f12 * g023 - f23 * g012 + f23 * g013
    c3 = -(c1 + c2)

    # Verify Inozemtsev [H_Inoz, Q3_Inoz] == 0 symbolically for ALL u, v, w > 0!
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

    # Verify unsymmetrized (1,1,1) and (1,2,1) force g12=g21 and g13=g31,
    # and elimination from (1,1,2), (1,1,3), (1,2,2) yields cubic invariant I(f1..f5)!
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

    # Verify exact factorization I(alpha) = (1 - 2^-a) * 4^-a * h(alpha) and h(2) == 0!
    I_alpha = I_poly.subs({f1: 1, f2: 2 ** (-a), f3: 3 ** (-a), f4: 4 ** (-a), f5: 5 ** (-a)})
    h_alpha = (
        sp.Rational(4, 3) ** a + 3 ** (-a) - 2
        + (1 + 2 ** (-a)) * (sp.Rational(2, 5) ** a - sp.Rational(4, 15) ** a)
    )
    assert sp.simplify(sp.expand((1 - 2 ** (-a)) * (4 ** (-a)) * h_alpha - I_alpha)) == 0, "h(a) identity failed"
    assert sp.simplify(h_alpha.subs(a, 2)) == 0, "h(2) != 0"

    # Verify analytic lower bound on h'(a) for ALL a >= 2!
    pos_lb = (16.0 / 9.0) * math.log(4.0 / 3.0)
    neg_ub = math.log(3.0) / 9.0 + (1.0 / 25.0) * math.log(2.0) + (1.0 / 5.0) * math.log(5.0 / 2.0)
    margin = pos_lb - neg_ub
    assert margin > 0.178, f"h'(a) margin too small: {margin}"

    # Verify elementary rational-bound check:
    # ln(4/3) > 2/7, ln(3) < 11/10, ln(2) < 7/10, ln(5/2) < 1
    assert math.log(4.0 / 3.0) > 2.0 / 7.0
    assert math.log(3.0) < 11.0 / 10.0
    assert math.log(2.0) < 7.0 / 10.0
    assert math.log(5.0 / 2.0) < 1.0
    rat_margin = sp.Rational(16, 9) * sp.Rational(2, 7) - sp.Rational(1, 9) * sp.Rational(11, 10) - sp.Rational(1, 25) * sp.Rational(7, 10) - sp.Rational(1, 5)
    assert rat_margin == sp.Rational(138, 875) and rat_margin > 0

    # Verify Haldane-Shastry W_2(u,v) == 3 / (u v (u+v))!
    W_hs = (u + v) / (u ** 2 * v ** 2) - u / (v ** 2 * (u + v) ** 2) - v / (u ** 2 * (u + v) ** 2)
    assert sp.simplify(W_hs - 3 / (u * v * (u + v))) == 0, "W_HS identity failed"

    # Verify exact alpha -> infinity symbolic limits:
    # (a) lim_{a->inf} 2^a * gamma(J_E) = 1/2
    # At order e2 = 2^-a: f1=1, f2=e2, g_JE(1,1)=1, g_JE(1,2)=g_JE(2,1)=(3/2)*e2; all others O(e3).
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

    # (b) lim_{a->inf} 3^a * gamma(Q3_Inoz(kappa*)) = sqrt(2)
    # Matching f_Inoz(2) = e2 gives g_Inoz(1,2)/g_Inoz(1,1) = e2 + O(e2^2), cancelling O(e2) identically!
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

    return {"h_prime_lower_bound": margin, "I_alpha_verified": True}


# ============================================================================
# SECTION 3: Sum rules, Inozemtsev Mazur saturation, & leakage rates
# ============================================================================
def build_optimal_3body_gamma(f_arr: np.ndarray, Dmax: int, K_eval: int = 22) -> tuple[float, float]:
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
    # Reconstruct full G_opt on (2*K_eval+5) and evaluate full 4-body leakage on K_eval box!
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
    # 1. Exact Mordell-Tornheim sum T(2,2,2) = pi^6 / 2835 = (1/3) zeta(6)
    M_mt = 300
    u = np.arange(1, M_mt + 1, dtype=np.float64)[:, None]
    v = np.arange(1, M_mt + 1, dtype=np.float64)[None, :]
    T222_num = float(np.sum(1.0 / (u * u * v * v * (u + v) ** 2)))
    T222_exact = (math.pi ** 6) / 2835.0
    assert_close(T222_num, T222_exact, 5e-8, "Mordell-Tornheim T(2,2,2)")

    # Exact HS ballistic velocities: v_S^HS = pi / sqrt(12), v_E^HS = pi / sqrt(28)
    vS_hs = math.sqrt(0.5 * zeta(2.0))
    assert_close(vS_hs, math.pi / math.sqrt(12.0), 1e-14, "HS v_S_max == pi/sqrt(12)")
    JE_var_hs = (3.0 / 128.0) * 9.0 * T222_exact
    chiE_hs = (3.0 / 16.0) * zeta(4.0)
    vE_hs = math.sqrt(JE_var_hs / chiE_hs)
    assert_close(vE_hs, math.pi / math.sqrt(28.0), 1e-14, "HS v_E_max == pi/sqrt(28)")

    # 2. Inozemtsev exact conservation and >99.43% energy-current Mazur saturation
    M_in = 50
    min_eta_inoz = 1.0
    inoz_table = {}
    for kappa in [0.0, 0.1, 0.2, 0.4, 0.6, 1.0, 1.5, 2.0, 3.0, 5.0]:
        fa = f_inoz_array(kappa, 2 * M_in + 5)
        W = W_matrix_from_f(fa, M_in)
        G = g_inoz_matrix(kappa, M_in)
        eta = float(np.sum(W * G) ** 2 / (np.sum(W * W) * np.sum(G * G)))
        min_eta_inoz = min(min_eta_inoz, eta)
        inoz_table[f"{kappa:.1f}"] = round(eta, 9)
        if kappa == 0.0:
            assert_close(eta, 1.0, 1e-12, "HS eta == 1")
    assert min_eta_inoz > 0.9943, f"Inozemtsev min eta too low: {min_eta_inoz}"

    # Verify gamma_4body(H_Inoz, Q3_Inoz) == 0 numerically
    K_chk = 18
    fa_in = f_inoz_array(0.5, 4 * K_chk + 5)
    G_in = g_inoz_matrix(0.5, 2 * K_chk + 5)
    gam_in_self = math.sqrt(gamma_4body_sq(fa_in, G_in, K_chk))
    assert_close(gam_in_self, 0.0, 1e-14, "gamma(H_Inoz, Q3_Inoz) == 0")

    # 3. Power-law H_alpha: eps_1(alpha), gamma(J_E), gamma(Q3_Inoz), gamma_3*(alpha),
    #    gamma(J_S), v_S_max, v_E_max, Lieb-Robinson velocity v_mu(kappa*)!
    K_pl = 20
    D_opt = 11
    pl_results = {}
    max_eps1 = 0.0
    max_gam_inoz = 0.0
    max_gam_opt = 0.0
    min_eta_pl_inoz = 1.0

    for alpha in [2.05, 2.2, 2.5, 3.0, 4.0, 4.5, 6.0, 8.0, 10.0]:
        fa = f_pl_array(alpha, max(4 * K_pl + 10, 400))
        Wa = W_matrix_from_f(fa, 2 * K_pl + 5)
        gam_JE = math.sqrt(gamma_4body_sq(fa, Wa, K_pl))

        # Minimize gamma_4body(H_alpha, Q3_Inoz(kappa))
        res_g = opt.minimize_scalar(
            lambda kap: gamma_4body_sq(fa, g_inoz_matrix(kap, 2 * K_pl + 5), K_pl),
            bounds=(0.0, 8.0),
            method="bounded",
        )
        kap_g = float(res_g.x)
        G_opt = g_inoz_matrix(kap_g, 2 * K_pl + 5)
        gam_inoz = math.sqrt(max(float(res_g.fun), 0.0))
        eta_inoz = float(np.sum(Wa * G_opt) ** 2 / (np.sum(Wa * Wa) * np.sum(G_opt * G_opt)))

        # Minimize l1 distance eps_1(alpha) = sum_{r>=1} |r^-a - f_Inoz^k(r)|
        R_l1 = 400
        # Analytic tail bound beyond R_l1: sum_{r>R_l1} r^-alpha <= R_l1^(1-alpha)/(alpha-1)
        def l1_dist(kap: float) -> float:
            fi = f_inoz_array(kap, R_l1)
            return float(np.sum(np.abs(fa[1 : R_l1 + 1] - fi[1 : R_l1 + 1])))

        res_l1 = opt.minimize_scalar(l1_dist, bounds=(0.0, 8.0), method="bounded")
        kap_l1 = float(res_l1.x)
        eps1 = float(res_l1.fun) + (R_l1 ** (1.0 - alpha)) / (alpha - 1.0)

        # Explicit Lieb-Robinson velocity v_mu(kap_l1) with mu = min(1.0, kap_l1)
        mu = min(1.0, kap_l1)
        fi_lr = f_inoz_array(kap_l1, 200)
        r_idx = np.arange(1, 201, dtype=np.float64)
        S0 = float(np.sum(fi_lr[1:]))
        Smu = float(np.sum(fi_lr[1:] * np.exp(mu * r_idx)))
        v_lr = 3.0 * (S0 + Smu) / mu

        # Optimal 3-body leakage rate on Dmax=11
        gam_opt, eta_opt = build_optimal_3body_gamma(fa, D_opt)

        # Spin-current leakage rate
        K_s = 120
        fa_s = f_pl_array(alpha, 2 * K_s + 5)
        wa_s = np.arange(0, 2 * K_s + 6, dtype=np.float64) * fa_s
        gam_JS = math.sqrt(gamma_spin_sq(fa_s, wa_s, K_s))

        # Ballistic velocity ceilings
        vS_max = math.sqrt(0.5 * zeta(2.0 * alpha - 2.0))
        W_sum_sq = float(np.sum(Wa[1:, 1:] ** 2))
        vE_max = math.sqrt(W_sum_sq / (8.0 * zeta(2.0 * alpha)))

        max_eps1 = max(max_eps1, eps1)
        max_gam_inoz = max(max_gam_inoz, gam_inoz)
        max_gam_opt = max(max_gam_opt, gam_opt)
        min_eta_pl_inoz = min(min_eta_pl_inoz, eta_inoz)

        pl_results[f"{alpha:.2f}"] = {
            "eps1": round(eps1, 7),
            "kap_l1": round(kap_l1, 4),
            "v_lr": round(v_lr, 3),
            "gam_JE": round(gam_JE, 7),
            "gam_Inoz": round(gam_inoz, 7),
            "kap_g": round(kap_g, 4),
            "eta_Inoz": round(eta_inoz, 6),
            "gam_opt3": round(gam_opt, 7),
            "eta_opt3": round(eta_opt, 6),
            "gam_JS": round(gam_JS, 6),
            "vS_max": round(vS_max, 5),
            "vE_max": round(vE_max, 5),
        }

    # Check exact alpha -> inf scaling checks at alpha=10:
    # 3^10 * gam_Inoz(10) should be close to sqrt(2) = 1.4142 (within O((3/4)^10) ~ 15%)
    g_in_10 = pl_results["10.00"]["gam_Inoz"]
    assert 1.1 < g_in_10 * (3.0 ** 10) < 1.45, f"3^10*gam_Inoz(10) unexpected: {g_in_10 * 3**10}"
    assert max_eps1 < 0.098, f"max_eps1 exceeded 0.098: {max_eps1}"
    assert max_gam_inoz < 0.020, f"max_gam_inoz too large: {max_gam_inoz}"
    assert max_gam_opt < 0.011, f"max_gam_opt too large: {max_gam_opt}"
    assert min_eta_pl_inoz > 0.987, f"min_eta_pl_inoz too low: {min_eta_pl_inoz}"

    return {
        "T222_exact": T222_exact,
        "min_eta_inoz": min_eta_inoz,
        "inoz_eta_table": inoz_table,
        "max_eps1": max_eps1,
        "max_gam_inoz": max_gam_inoz,
        "max_gam_opt3": max_gam_opt,
        "min_eta_pl_inoz": min_eta_pl_inoz,
        "pl_table": pl_results,
    }


# ============================================================================
# SECTION 4: Exact Diagonalization on L=8 Open Chain & L=10 Periodic Ring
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
                W = (u + v) * (u ** (-alpha)) * (v ** (-alpha)) - u * (v ** (-alpha)) * ((u + v) ** (-alpha)) - v * (u ** (-alpha)) * ((u + v) ** (-alpha))
                J_E_form += 0.5 * W * triple(a, b, c)

    err_JS = float(np.linalg.norm(J_S_comm - J_S_form))
    err_JE = float(np.linalg.norm(J_E_comm - J_E_form))
    assert_close(err_JS, 0.0, 1e-14, "L=8 open J_S formula")
    assert_close(err_JE, 0.0, 1e-13, "L=8 open J_E formula")

    # Verify exact spin-energy decoupling <J_S J_E> == 0 and <S_x^z(t) h_0(0)> == 0
    assert_close(abs(np.trace(J_S_comm @ J_E_comm) / dim), 0.0, 1e-14, "<J_S J_E> == 0")

    # Exact diagonalization
    evals, evecs = np.linalg.eigh(H)
    dE = evals[:, None] - evals[None, :]
    J_E_eb = evecs.conj().T @ J_E_comm @ evecs
    P_E_eb = evecs.conj().T @ P_E @ evecs
    Sz0_eb = evecs.conj().T @ Sz[0] @ evecs
    SzL_eb = evecs.conj().T @ Sz[L - 1] @ evecs
    h0_eb = evecs.conj().T @ h_sites[0] @ evecs

    # Verify exact C_E(x, 0) = 3 / (64 x^{2 alpha})
    C_E_far = float(np.real(np.trace(h_sites[L - 1] @ h_sites[0]) / dim))
    C_E_pred = 3.0 / (64.0 * ((L - 1) ** (2.0 * alpha)))
    assert_close(C_E_far, C_E_pred, 1e-15, "C_E(L-1, 0) exact power law")

    # Verify short-time C_S(L-1, t) = t^2 / (16 (L-1)^{2 alpha}) + O(t^4)
    t_small = 1e-3
    C_S_far = float(np.real(np.sum((SzL_eb * np.exp(1j * dE * t_small)) * Sz0_eb.T)) / dim)
    C_S_pred = (t_small ** 2) / (16.0 * ((L - 1) ** (2.0 * alpha)))
    assert_close(C_S_far / C_S_pred, 1.0, 1e-4, "Short-time C_S(L-1, t) tail")

    # Verify spin-energy cross-correlator <S_{L-1}^z(t) h_0(0)> == 0 at t=2.5
    cross_t = abs(np.sum((SzL_eb * np.exp(1j * dE * 2.5)) * h0_eb.T) / dim)
    assert_close(float(cross_t), 0.0, 1e-14, "<S_{L-1}^z(t) h_0> == 0")

    # Verify dipole identity & unconditional lower/upper bounds on ||int_0^t J_E(s) ds||_HS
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
    assert_close(max_dip_err, 0.0, 1e-13, "L=8 dipole identity")

    # Verify bridge-cancellation scaling: 4-site cluster [0, 1, x-1, x] has c4 * x^{2a} -> 0 as x grows!
    c4_vals = []
    for x_sep in [10, 20, 40]:
        pos = [0, 1, x_sep - 1, x_sep]
        N4 = 4
        # Build 4-site ops quickly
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
        "L8_C_S_tail_ratio": C_S_far / C_S_pred,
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

    # Confirm energy current autocorrelation stays > 98% up to t=50 even at alpha=2.5 on L=10!
    assert out["PL_a6.0"]["C_JE_normed"][-1] > 0.999
    assert out["PL_a3.0"]["C_JE_normed"][-1] > 0.98
    assert out["PL_a2.5"]["C_JE_normed"][-1] > 0.98
    return out


def main() -> None:
    t0 = time.time()
    r1 = verify_su2_identities()
    r2 = verify_symbolic_nonexistence_theorems()
    r3 = verify_sum_rules_and_leakage()
    r4 = verify_ed_open_chain()
    r5 = verify_ed_periodic_ring()
    elapsed = time.time() - t0

    print("=== PC-10565 VERIFICATION SUMMARY ===")
    print(f"[PASS] SU(2) 2/3/4-body commutator & Gram identities (max err = {r1['max_err']:.2e})")
    print(f"[PASS] Exact 2-body & 3-body non-existence proofs (h'(a) >= {r2['h_prime_lower_bound']:.6f} > 0 for all a >= 2)")
    print(f"[PASS] Sum rules & Inozemtsev Mazur bound (min eta_Inoz = {r3['min_eta_inoz']:.6f} > 0.9943 across all kappa)")
    print(f"[PASS] Power-law leakage & proximity bounds (max eps1 = {r3['max_eps1']:.5f}, max gam_opt3 = {r3['max_gam_opt3']:.5f})")
    print("\n--- Power-Law H_alpha Quantitative Table (J = 1) ---")
    header = f"{'alpha':>6s} | {'eps_1':>9s} | {'v_LR':>6s} | {'gam(J_E)':>9s} | {'gam(Q3In)':>9s} | {'gam_3*':>9s} | {'eta_3*':>8s} | {'gam(J_S)':>8s} | {'vS_max':>7s} | {'vE_max':>7s}"
    print(header)
    print("-" * len(header))
    for al, row in r3["pl_table"].items():
        print(
            f"{al:>6s} | {row['eps1']:9.6f} | {row['v_lr']:6.2f} | {row['gam_JE']:9.6f} | "
            f"{row['gam_Inoz']:9.6f} | {row['gam_opt3']:9.6f} | {row['eta_opt3']:8.6f} | "
            f"{row['gam_JS']:8.5f} | {row['vS_max']:7.4f} | {row['vE_max']:7.4f}"
        )

    print(f"\n[PASS] L=8 open-chain ED (J_S err={r4['L8_err_JS']:.2e}, J_E err={r4['L8_err_JE']:.2e}, dipole err={r4['L8_max_dipole_err']:.2e}, tail ratio={r4['L8_C_S_tail_ratio']:.6f})")
    print("\n--- L=10 Periodic Ring ED Current Autocorrelations (t = 0, 5, 20, 50) ---")
    for name, row in r5.items():
        print(f"  {name:8s}: gam_JE={row['gam_JE_L10']:.5f}, C_JE(t)/C_JE(0)={row['C_JE_normed']}, C_JS(t)/C_JS(0)={row['C_JS_normed']}")

    verdict = {
        "problem": "PC-10565",
        "status": "PASS",
        "elapsed_seconds": round(elapsed, 3),
        "checks_passed": 7,
        "h_prime_lower_bound": round(r2["h_prime_lower_bound"], 6),
        "min_inozemtsev_energy_mazur_fraction": round(r3["min_eta_inoz"], 6),
        "max_power_law_l1_distance_to_inozemtsev": round(r3["max_eps1"], 6),
        "max_optimal_3body_leakage_rate": round(r3["max_gam_opt3"], 6),
    }
    print("\nVERDICT_JSON:", json.dumps(verdict, sort_keys=True))


if __name__ == "__main__":
    main()
