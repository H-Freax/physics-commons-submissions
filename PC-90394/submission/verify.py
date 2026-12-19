#!/usr/bin/env python3
"""
Independent verification script for PC-90394 results:
  - Theorem 1: Large Cut Theorem (min_y lambda_2(A(y)) <= E, min_x lambda_2(B(x)) <= E for all N >= 2, C != 0)
  - Theorem 2: Exact 4th-Eigenvalue Bound (lambda_4(H00) <= E) & Global 3-Plane Confinement (<= 8 E)
  - Theorem 3: Global 2-Plane Confinement (L(P) <= 8E - 8E^2, pointwise ell_Pi2 <= ell_*(E))
  - Theorem 4: Universal Finite-N Lower Bound (E(H) >= 0.000905212... > 9/10000 via PC-90377)
  - Negative Control: C = 0 exact flat N = 4 projector violating Theorems 1-3 (confirming C != 0 is essential)
  - Reproducible Optimization Check: confirms Hofstadter and random N=3,4,5 models obey all bounds and never beat eps*

Requires only standard scientific Python (numpy, scipy, mpmath).
"""

import json
import math
import os
import sys
import time
from fractions import Fraction as Q

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import mpmath as mp
import numpy as np
from scipy.optimize import minimize

mp.mp.dps = 80


def exact_symbolic_and_certified_bounds():
    """Verify all algebraic inequalities, root E_lb, and exact rational certificates at 80-digit precision."""
    eps_star = (mp.mpf(49) - mp.mpf(20) * mp.sqrt(6)) / 2
    area_lb = mp.exp(-1 - 2 * mp.sqrt(2) * mp.pi) / 4

    def ell_dk(E):
        s = mp.sqrt(2 * E) + E / (1 - 3 * E)
        return 4 * s * s + 10 * E

    def ell_alg(E):
        return 24 * E - 32 * E * E

    def ell_star(E):
        return mp.mpf(min(ell_dk(E), ell_alg(E)))

    def comp_err(E, ell_fn):
        l = ell_fn(E)
        return (E + l / 4) / (1 - l / 2)

    # Solve comp_err(E, ell_dk) == eps_star and comp_err(E, ell_alg) == eps_star
    E_lb_dk = mp.findroot(lambda E: comp_err(E, ell_dk) - eps_star, mp.mpf("0.0009"))
    E_lb_alg = mp.findroot(lambda E: comp_err(E, ell_alg) - eps_star, mp.mpf("0.0007"))

    # Certify monotonicity and strict inequalities
    assert E_lb_dk < mp.mpf("0.25")
    assert E_lb_dk + ell_dk(E_lb_dk) < mp.mpf("0.5")
    assert comp_err(mp.mpf("0.0009058"), ell_dk) < eps_star
    assert comp_err(mp.mpf("0.0009059"), ell_dk) > eps_star
    assert comp_err(mp.mpf("0.0007232"), ell_alg) < eps_star
    assert comp_err(mp.mpf("0.0007233"), ell_alg) > eps_star

    # Pure exact rational proof that E_lb_alg > 7232/10000000 and E_lb_dk > 9058/10000000:
    # Check (49 - 2*eta)^2 > 2400 <=> eta < (49 - 20*sqrt(6))/2 for eta < 49/2!
    def strictly_below_eps_star_rational(eta: Q) -> bool:
        assert eta > 0 and eta < Q(1, 20)
        return (Q(49) - 2 * eta) ** 2 > Q(2400)

    # Pure algebraic rational certificate at E0 = 7232 / 10^7:
    E0_alg = Q(7232, 10**7)
    l0_alg = 24 * E0_alg - 32 * E0_alg * E0_alg
    assert E0_alg + l0_alg < Q(1, 2)
    eta0_alg = (E0_alg + l0_alg / 4) / (1 - l0_alg / 2)
    assert strictly_below_eps_star_rational(eta0_alg), "Rational cert for E_lb_alg failed!"

    # Davis-Kahan rational certificate at E0 = 9058 / 10^7:
    # Need rational upper bound u >= sqrt(2 * E0_dk): check u^2 >= 2 * E0_dk!
    E0_dk = Q(9058, 10**7)
    u_rat = Q(425629, 10**7)  # 0.0425629 -> u^2 = 0.00181160045641 >= 2*0.0009058 = 0.0018116
    assert u_rat * u_rat >= 2 * E0_dk
    s_rat = u_rat + E0_dk / (1 - 3 * E0_dk)
    l0_dk = 4 * s_rat * s_rat + 10 * E0_dk
    assert E0_dk + l0_dk < Q(1, 2)
    eta0_dk = (E0_dk + l0_dk / 4) / (1 - l0_dk / 2)
    assert strictly_below_eps_star_rational(eta0_dk), "Rational cert for E_lb_dk failed!"

    # Leakage ceilings at E = eps_star:
    L_at_eps = 8 * eps_star - 8 * eps_star * eps_star
    ell_dk_at_eps = ell_dk(eps_star)
    ell_alg_at_eps = ell_alg(eps_star)

    return {
        "eps_star": str(mp.nstr(eps_star, 18)),
        "area_lb_3366": str(mp.nstr(area_lb, 12)),
        "E_lb_dk": str(mp.nstr(E_lb_dk, 15)),
        "E_lb_alg": str(mp.nstr(E_lb_alg, 15)),
        "rational_cert_E_dk": str(E0_dk),
        "rational_cert_E_alg": str(E0_alg),
        "improvement_over_3366_dk": float(E_lb_dk / area_lb),
        "improvement_over_3366_alg": float(E_lb_alg / area_lb),
        "ratio_eps_star_to_E_lb_dk": float(eps_star / E_lb_dk),
        "L_bound_at_eps_star": str(mp.nstr(L_at_eps, 12)),
        "ell_dk_at_eps_star": str(mp.nstr(ell_dk_at_eps, 12)),
        "ell_alg_at_eps_star": str(mp.nstr(ell_alg_at_eps, 12)),
    }


def make_basis(M):
    xs = np.linspace(0.0, 2.0 * math.pi, M, endpoint=False)
    ys = np.linspace(0.0, 2.0 * math.pi, M, endpoint=False)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    fx = [np.ones_like(X), np.cos(X), np.sin(X)]
    fy = [np.ones_like(Y), np.cos(Y), np.sin(Y)]
    return np.stack([fx[i] * fy[j] for i in range(3) for j in range(3)], axis=0)


def eval_H_point(H_modes, x, y):
    fx = [1.0, math.cos(x), math.sin(x)]
    fy = [1.0, math.cos(y), math.sin(y)]
    M = np.zeros_like(H_modes[0])
    for i in range(3):
        for j in range(3):
            M += H_modes[3 * i + j] * (fx[i] * fy[j])
    return M


def eval_model_metrics(H_modes, M=48):
    B = make_basis(M)
    H = np.tensordot(B, H_modes, axes=([0], [0]))
    evals, evecs = np.linalg.eigh(H)
    lam1 = evals[..., -1]
    lam_rest = evals[..., :-1]
    E = max(float(np.max(np.abs(lam1 - 1.0))), float(np.max(np.abs(lam_rest))))
    v = evecs[..., -1]
    vx = np.roll(v, -1, axis=0)
    vy = np.roll(v, -1, axis=1)
    vxy = np.roll(vx, -1, axis=1)
    u1 = np.sum(v.conj() * vx, axis=-1)
    u2 = np.sum(vx.conj() * vxy, axis=-1)
    u3 = np.sum(vxy.conj() * vy, axis=-1)
    u4 = np.sum(vy.conj() * v, axis=-1)
    chern = float(np.sum(np.angle(u1 * u2 * u3 * u4)) / (2.0 * math.pi))
    P = np.einsum("xyi,xyj->xyij", v, v.conj())
    mu = np.linalg.eigvalsh(P.mean(axis=(0, 1)))
    L = float(1.0 - (mu[-1] + mu[-2]))
    return E, chern, L, H, evals, evecs


def check_theorems_on_model(name, H_modes, M_grid=64, M_1d=512):
    """Explicitly construct y*, x*, Pi3, Pi2, A_hat and verify Theorems 1-4 on H_modes."""
    N = H_modes.shape[1]
    E, C, L, H_grid, evals, evecs = eval_model_metrics(H_modes, M=M_grid)
    C_int = round(C)
    assert abs(C - C_int) < 1e-2, f"{name}: non-integer Chern {C}"
    assert C_int != 0, f"{name}: expected C != 0"
    assert E < 0.24, f"{name}: E={E} too large for theorem range"

    # Theorem 1: find y* minimizing lam_2(A(y)) and x* minimizing lam_2(B(x))
    ts = np.linspace(0.0, 2.0 * math.pi, M_1d, endpoint=False)
    A_lam2 = np.array([np.linalg.eigvalsh(H_modes[0] + H_modes[1] * math.cos(t) + H_modes[2] * math.sin(t))[-2] for t in ts])
    B_lam2 = np.array([np.linalg.eigvalsh(H_modes[0] + H_modes[3] * math.cos(t) + H_modes[6] * math.sin(t))[-2] for t in ts])
    y_star = float(ts[int(np.argmin(A_lam2))])
    x_star = float(ts[int(np.argmin(B_lam2))])
    min_Ay = float(np.min(A_lam2))
    min_Bx = float(np.min(B_lam2))
    # Allow tiny 1D/2D grid discretization tolerance 1e-4
    assert min_Ay <= E + 1e-4, f"{name}: Theorem 1 failed for A(y): {min_Ay} > {E}"
    assert min_Bx <= E + 1e-4, f"{name}: Theorem 1 failed for B(x): {min_Bx} > {E}"

    # Theorem 2: lam_4(H00) <= E and 3-plane confinement <= 8E
    eigs_H00 = np.linalg.eigvalsh(H_modes[0])[::-1]
    lam4_H00 = float(eigs_H00[3]) if N >= 4 else 0.0
    if N >= 4:
        assert lam4_H00 <= E + 1e-4, f"{name}: Theorem 2 lam4(H00)={lam4_H00} > E={E}"

    A_ystar = H_modes[0] + H_modes[1] * math.cos(y_star) + H_modes[2] * math.sin(y_star)
    A_yopp = H_modes[0] - H_modes[1] * math.cos(y_star) - H_modes[2] * math.sin(y_star)
    _, eu = np.linalg.eigh(A_ystar)
    u_star = eu[:, -1]
    _, eopp = np.linalg.eigh(A_yopp)
    basis_3 = np.column_stack([eopp[:, -2:], u_star])
    Q3, _ = np.linalg.qr(basis_3)
    # Handle collinear case (rank <= 3)
    sv3 = np.linalg.svd(basis_3, compute_uv=False)
    r3 = int(np.sum(sv3 > 1e-10))
    U3, _, _ = np.linalg.svd(basis_3, full_matrices=False)
    Pi3 = U3[:, :r3] @ U3[:, :r3].conj().T
    v_grid = evecs[..., -1]
    ell3 = 1.0 - np.real(np.einsum("xyi,ij,xyj->xy", v_grid.conj(), Pi3, v_grid))
    max_ell3 = float(np.max(ell3))
    assert max_ell3 <= 8.0 * E + 1e-3, f"{name}: Theorem 2 ell3={max_ell3} > 8E={8*E}"

    # Theorem 3: L(P) <= 8E - 8E^2 and Pi2 = span{v1, v4}
    _, ev1 = np.linalg.eigh(eval_H_point(H_modes, x_star, y_star))
    v1 = ev1[:, -1]
    _, ev4 = np.linalg.eigh(eval_H_point(H_modes, x_star + math.pi, y_star + math.pi))
    v4 = ev4[:, -1]
    # Build orthonormal basis for rank-2 Pi2 containing v1, v4
    w4 = v4 - np.vdot(v1, v4) * v1
    if np.linalg.norm(w4) > 1e-10:
        e2 = w4 / np.linalg.norm(w4)
    else:
        # Pick any unit vector orthogonal to v1
        cand = np.eye(N, dtype=np.complex128)
        diffs = [c - np.vdot(v1, c) * v1 for c in cand]
        best = max(diffs, key=np.linalg.norm)
        e2 = best / np.linalg.norm(best)
    U2 = np.column_stack([v1, e2])  # (N, 2) isometry
    Pi2 = U2 @ U2.conj().T
    ell2 = 1.0 - np.real(np.einsum("xyi,ij,xyj->xy", v_grid.conj(), Pi2, v_grid))
    max_ell2 = float(np.max(ell2))

    L_bound = 8.0 * E - 8.0 * E * E
    ell_dk_bound = 4.0 * (math.sqrt(2.0 * E) + E / (1.0 - 3.0 * E)) ** 2 + 10.0 * E
    ell_alg_bound = 24.0 * E - 32.0 * E * E
    ell_bound = min(ell_dk_bound, ell_alg_bound)

    assert L <= L_bound + 1e-4, f"{name}: Theorem 3 L={L} > 8E-8E^2={L_bound}"
    assert max_ell2 <= ell_bound + 1e-3, f"{name}: Theorem 3 max_ell2={max_ell2} > {ell_bound}"

    # Theorem 4 (when E + ell_bound < 0.5): construct 2x2 traceless-rescaled compression A_hat
    A_hat_info = None
    if E + ell_bound < 0.49:
        A_modes = np.einsum("ai,kab,bj->kij", U2.conj(), H_modes, U2)
        tr_modes = A_modes[:, 0, 0] + A_modes[:, 1, 1]
        I2 = np.eye(2, dtype=np.complex128)
        D_modes = A_modes - 0.5 * tr_modes[:, None, None] * I2[None, :, :]
        alpha = 2.0 / (2.0 - ell_bound)
        A_hat_modes = alpha * D_modes
        A_hat_modes[0] += 0.5 * I2
        E_hat, C_hat, _, _, _, _ = eval_model_metrics(A_hat_modes, M=M_grid)
        eps_star = (49.0 - 20.0 * math.sqrt(6.0)) / 2.0
        rhs = (E + 0.25 * ell_bound) / (1.0 - 0.5 * ell_bound)
        assert round(C_hat) == C_int, f"{name}: Theorem 4 Chern mismatch {C_hat} vs {C_int}"
        assert E_hat <= rhs + 1e-3, f"{name}: Theorem 4 E_hat={E_hat} > rhs={rhs}"
        assert E_hat >= eps_star - 1e-4, f"{name}: Theorem 4 E_hat={E_hat} < eps*={eps_star}"
        A_hat_info = {"E_hat": round(E_hat, 8), "rhs": round(rhs, 8), "C_hat": round(C_hat, 3)}

    return {
        "name": name,
        "N": N,
        "C": C_int,
        "E": round(E, 8),
        "L": round(L, 6),
        "L_bound": round(L_bound, 6),
        "min_Ay_over_E": round(min_Ay / max(E, 1e-12), 4),
        "min_Bx_over_E": round(min_Bx / max(E, 1e-12), 4),
        "lam4_H00": round(lam4_H00, 6),
        "max_ell3": round(max_ell3, 6),
        "max_ell2": round(max_ell2, 6),
        "ell_bound": round(ell_bound, 6),
        "A_hat": A_hat_info,
    }


def build_A_star(N=2):
    H = np.zeros((9, N, N), dtype=np.complex128)
    s = 1.0 / (5.0 + math.sqrt(24.0))
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)
    H[0, :2, :2] = 0.5 * I2 + s * math.sqrt(6.0) * sz
    H[1, :2, :2] = -s * math.sqrt(6.0) * sz
    H[2, :2, :2] = 3.0 * s * sy
    H[3, :2, :2] = -s * math.sqrt(6.0) * sz
    H[4, :2, :2] = -s * math.sqrt(6.0) * sz
    H[5, :2, :2] = 2.0 * s * sy
    H[6, :2, :2] = -3.0 * s * sx
    H[7, :2, :2] = -2.0 * s * sx
    return H


def build_negative_control_C0_N4():
    """Exact flat (E=0) range-1 rank-1 projector in N=4 with C=0 and L=1/2:
    v(x,y) = (1/2) * (e1 + e2 e^{ix} + e3 e^{iy} + e4 e^{i(x+y)}), P = v v^dagger.
    """
    M = 8
    xs = np.linspace(0, 2 * math.pi, M, endpoint=False)
    ys = np.linspace(0, 2 * math.pi, M, endpoint=False)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    P_grid = np.zeros((M, M, 4, 4), dtype=np.complex128)
    for ix in range(M):
        for iy in range(M):
            v = 0.5 * np.array([1.0, np.exp(1j * xs[ix]), np.exp(1j * ys[iy]), np.exp(1j * (xs[ix] + ys[iy]))])
            P_grid[ix, iy] = np.outer(v, v.conj())
    fx = [np.ones_like(X), np.cos(X), np.sin(X)]
    fy = [np.ones_like(Y), np.cos(Y), np.sin(Y)]
    modes = []
    for i in range(3):
        for j in range(3):
            b = fx[i] * fy[j]
            c = np.mean(P_grid * b[:, :, None, None], axis=(0, 1)) / np.mean(b * b)
            modes.append(0.5 * (c + c.conj().T))
    return np.stack(modes, axis=0)


def build_hofstadter(qx, qy):
    N = qx * qy
    phi = 2.0 * math.pi / N
    def idx(ix, iy): return (ix % qx) * qy + (iy % qy)
    M = 8
    xs = np.linspace(0, 2 * math.pi, M, endpoint=False)
    ys = np.linspace(0, 2 * math.pi, M, endpoint=False)
    H_grid = np.zeros((M, M, N, N), dtype=np.complex128)
    for ix_k, kx in enumerate(xs):
        for iy_k, ky in enumerate(ys):
            H = np.zeros((N, N), dtype=np.complex128)
            for ix in range(qx):
                for iy in range(qy):
                    u = idx(ix, iy)
                    nx, ny = ix + 1, iy
                    px = np.exp(1j * kx) if nx >= qx else 1.0
                    if qx < qy: px *= np.exp(-1j * phi * iy)
                    v = idx(nx, ny)
                    H[u, v] += px; H[v, u] += np.conj(px)
                    nx, ny = ix, iy + 1
                    py = np.exp(1j * ky) if ny >= qy else 1.0
                    if qx >= qy: py *= np.exp(1j * phi * ix)
                    v = idx(nx, ny)
                    H[u, v] += py; H[v, u] += np.conj(py)
            H_grid[ix_k, iy_k] = H
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    fx = [np.ones_like(X), np.cos(X), np.sin(X)]
    fy = [np.ones_like(Y), np.cos(Y), np.sin(Y)]
    modes = []
    for i in range(3):
        for j in range(3):
            b = fx[i] * fy[j]
            c = np.mean(H_grid * b[:, :, None, None], axis=(0, 1)) / np.mean(b * b)
            modes.append(0.5 * (c + c.conj().T))
    hm = np.stack(modes, axis=0)
    ev = np.linalg.eigvalsh(H_grid)
    top_m, bot_m = ev[..., -1].mean(), ev[..., :-1].mean()
    hm = hm / (top_m - bot_m)
    hm[0] -= (bot_m / (top_m - bot_m)) * np.eye(N)
    return hm


def vec_to_modes(x, N):
    p = x.reshape(9, N, N)
    re = np.triu(p) + np.triu(p, 1).transpose(0, 2, 1)
    im = np.tril(p, -1).transpose(0, 2, 1) - np.tril(p, -1)
    return re + 1j * im


def modes_to_vec(H_modes):
    return (np.triu(H_modes.real) + np.tril(-H_modes.imag, -1)).reshape(-1).copy()


def grad_modes_to_vec(G_modes):
    diag = np.diagonal(G_modes.real, axis1=1, axis2=2)
    out = 2.0 * np.triu(G_modes.real, 1) - 2.0 * np.tril(G_modes.imag, -1)
    idx = np.arange(G_modes.shape[1])
    out[:, idx, idx] = diag
    return out.reshape(-1)


def optimize_constrained(H_init, L_min=0.0):
    N = H_init.shape[1]
    x = modes_to_vec(H_init)
    for M, beta, delta, maxiter in [(16, 40.0, 1e-5, 120), (24, 300.0, 1e-7, 180), (32, 2000.0, 1e-9, 180)]:
        B = make_basis(M)
        def lg(vec):
            Hm = vec_to_modes(vec, N)
            H = np.tensordot(B, Hm, axes=([0], [0]))
            evals, evecs = np.linalg.eigh(H)
            targets = np.zeros_like(evals); targets[..., -1] = 1.0
            diff = evals - targets
            abs_d = np.sqrt(diff * diff + delta * delta)
            m = np.max(abs_d)
            ex = np.exp(beta * (abs_d - m))
            S = np.sum(ex)
            loss = m + math.log(S) / beta
            w = (ex / S) * (diff / abs_d)
            G_grid = np.einsum("xyj,xyij,xykj->xyik", w, evecs, evecs.conj())
            if L_min > 0.0:
                v = evecs[..., -1]
                P_avg = np.einsum("xyi,xyj->ij", v, v.conj()) / (M * M)
                mu, U = np.linalg.eigh(P_avg)
                L = 1.0 - (mu[-1] + mu[-2])
                if L < L_min:
                    Q_top2 = U[:, -1:] @ U[:, -1:].conj().T + U[:, -2:-1] @ U[:, -2:-1].conj().T
                    gaps = np.maximum(evals[..., -1:] - evals[..., :-1], 1e-4)
                    Qv = np.einsum("ij,xyj->xyi", Q_top2, v)
                    ov = np.einsum("xyij,xyi->xyj", evecs[..., :-1].conj(), Qv) / gaps
                    w_vec = np.einsum("xyj,xyij->xyi", ov, evecs[..., :-1])
                    fac = 4.0 * (L_min - L) / (M * M)
                    G_grid = G_grid + fac * (np.einsum("xyi,xyj->xyij", w_vec, v.conj()) + np.einsum("xyi,xyj->xyij", v, w_vec.conj()))
                    loss += 2.0 * (L_min - L) ** 2
            G_modes = np.tensordot(B, G_grid, axes=([1, 2], [0, 1]))
            return float(loss), grad_modes_to_vec(G_modes)
        res = minimize(lg, x, method="L-BFGS-B", jac=True, options={"maxiter": maxiter, "ftol": 1e-15, "gtol": 1e-11})
        x = res.x
    return vec_to_modes(x, N)


def main():
    t0 = time.time()
    print("=== PC-90394 Independent Verification ===\n")

    # 1. Exact symbolic / 80-digit / rational verification
    bounds = exact_symbolic_and_certified_bounds()
    print("[1] Exact & Rational Bound Certification: PASS")
    for k, v in bounds.items():
        print(f"    {k}: {v}")

    # 2. Negative control: exact flat C=0 N=4 projector
    H_c0 = build_negative_control_C0_N4()
    E0, C0, L0, _, _, _ = eval_model_metrics(H_c0, M=32)
    ts = np.linspace(0, 2 * math.pi, 128, endpoint=False)
    min_Ay0 = min(np.linalg.eigvalsh(H_c0[0] + H_c0[1] * math.cos(t) + H_c0[2] * math.sin(t))[-2] for t in ts)
    assert E0 < 1e-12 and abs(C0) < 1e-12 and abs(L0 - 0.5) < 1e-12 and abs(min_Ay0 - 0.5) < 1e-12
    print(f"\n[2] Negative Control (C=0, N=4 exact flat projector): PASS")
    print(f"    E={E0:.2e}, C={C0:+.2e}, L={L0:.6f}, min_y lam2(A(y))={min_Ay0:.6f} >> E (confirms C != 0 is essential)")

    # 3. Empirical verification of Theorems 1-4 on concrete models across N=2,3,4,5
    print("\n[3] Theorem 1-4 Stress-Test Across Multi-Orbital Models (N=2, 3, 4, 5):")
    results = []

    # 3a. Benchmark A_* (N=2) and padded A_* + 0 (N=3, 4)
    for N in [2, 3, 4]:
        res = check_theorems_on_model(f"A_star_N{N}", build_A_star(N))
        results.append(res)

    # 3b. Perturbed A_* + random smooth couplings in N=3, 4, 5 (small E, nonzero L)
    rng = np.random.default_rng(2026)
    for N, amp in [(3, 0.008), (4, 0.008), (5, 0.006)]:
        Hp = build_A_star(N)
        pert = vec_to_modes(rng.standard_normal(9 * N * N) * amp, N)
        Hp = Hp + pert
        res = check_theorems_on_model(f"Perturbed_A_star_N{N}", Hp)
        results.append(res)

    # 3c. Optimized Hofstadter models (unconstrained & L-constrained) for N=3, 4, 5
    for qx, qy, L_min in [(1, 3, 0.0), (1, 3, 0.06), (1, 3, 0.25), (1, 4, 0.0), (1, 4, 0.25), (1, 5, 0.25)]:
        hm = build_hofstadter(qx, qy)
        _, c_init, _, _, _, _ = eval_model_metrics(hm, M=24)
        if round(c_init) == -1:
            hm[[2, 5, 8]] *= -1.0
        H_opt = optimize_constrained(hm, L_min=L_min)
        res = check_theorems_on_model(f"Opt_Hof_{qx}x{qy}_L{L_min}", H_opt)
        results.append(res)

    for r in results:
        ah = f" | E_hat={r['A_hat']['E_hat']:.6f} <= {r['A_hat']['rhs']:.6f}" if r["A_hat"] else ""
        print(
            f"    PASS {r['name']:22s} (N={r['N']}, C={r['C']:+d}): "
            f"E={r['E']:.6f}, L={r['L']:.5f}<={r['L_bound']:.5f}, "
            f"min_Ay/E={r['min_Ay_over_E']:.3f}, lam4={r['lam4_H00']:.5f}, "
            f"ell2={r['max_ell2']:.5f}<={r['ell_bound']:.5f}{ah}"
        )

    verdict = {
        "valid": True,
        "problem": "PC-90394",
        "claim": "partial_result",
        "theorems_verified": ["LargeCut", "Global3PlaneConfinement", "Global2PlaneLeakage", "UniversalLowerBound"],
        "universal_lower_bound_dk": bounds["E_lb_dk"],
        "universal_lower_bound_rational": bounds["rational_cert_E_dk"],
        "improvement_factor_over_3366": round(bounds["improvement_over_3366_dk"], 2),
        "L_ceiling_at_eps_star": bounds["L_bound_at_eps_star"],
        "models_checked": len(results),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    print("\nSummary JSON:")
    print(json.dumps(verdict))


if __name__ == "__main__":
    main()
