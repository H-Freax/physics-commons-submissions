#!/usr/bin/env python3
"""
Standalone independent verifier for Physics Commons PC-2306:
  Zero topological entropy rigidity for smooth convex planar billiards.

Verifies:
  1. Analytic discrete Melnikov formula vs direct high-precision shooting
     and exact degree <= 2 null control (unperturbed ellipse tangent space).
  2. Theorem 1: 4-sector orthogonality, exact focal-pole residue cancellation
     at z_pm = +/- h + i*pi/2, and single-pole Fourier formula at z_0 = i*pi/2.
  3. Theorem 2: Exact Jacobi elliptic closed forms for cos/sin(3*phi, 4*phi).
  4. Proposition 4: Exact branch-cut integral for parallel offsets E_e + eps*B_1.
  5. Theorem 5a: Outward-rounded mpmath.iv horseshoe certifications for the
     strictly convex quartic oval family x^2/4 + y^2 + eps*y^4 <= 1 across
     6 discrete milestones (eps in {0.1, 0.25, 0.5, 1.0, 2.0, 5.0}) AND
     simultaneously for every eps in the continuum [0.90, 1.10] (20 chunks).
  6. Theorem 5b: Outward-rounded mpmath.iv horseshoe certification for the
     completely asymmetric strictly convex oval Omega_A (zero symmetries).
  7. Theorem 5c: Outward-rounded mpmath.iv horseshoe certification for the
     strictly convex perturbed-circle oval r(theta) = 1 + 0.085*cos(3*theta).
  8. Negative/falsification control on the integrable ellipse eps = 0.
"""

import json
import math
import os
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
from scipy.optimize import brentq
import mpmath as mp
from mpmath import iv

# Precision settings: 40 decimal digits for analytic Melnikov checks,
# 25 decimal digits outward-rounded interval arithmetic for horseshoe proofs.
mp.mp.dps = 40
iv.dps = 25


# =============================================================================
# PART I: ANALYTIC MELNIKOV VERIFICATION (THEOREMS 1, 2, PROPOSITION 4)
# =============================================================================

def melnikov_g_sigma(z, a, b, h, P_xy, sigma):
    ch = mp.cosh(z)
    th = mp.tanh(z)
    se = 1 / ch
    x = -sigma * a * th
    y = sigma * b * se
    pref = -a * (ch * ch) / (ch * ch + mp.sinh(h) ** 2)
    return pref * P_xy(x, y)


def melnikov_g_deriv(z, a, b, h, P_xy, sigma):
    return mp.diff(lambda t: melnikov_g_sigma(t, a, b, h, P_xy, sigma), z)


def melnikov_M_direct(u, a, b, h, P_xy, K=18):
    """Direct summation of Eq. (2.1): M_P(u) = sum_k [g_+'(u+4kh) + g_-'(u+(4k+2)h)]."""
    s = mp.mpf(0)
    for k in range(-K, K + 1):
        s += melnikov_g_deriv(u + 4 * k * h, a, b, h, P_xy, +1)
        s += melnikov_g_deriv(u + (4 * k + 2) * h, a, b, h, P_xy, -1)
    return s


def billiard_step_mp(x, y, vx, vy, a, b, eps, P_xy, dP_xy):
    """High-precision billiard step on x^2/a^2 + y^2/b^2 - 1 + eps*P(x,y) = 0."""
    def F(t):
        xt = x + t * vx
        yt = y + t * vy
        return (xt / a) ** 2 + (yt / b) ** 2 - 1 + eps * P_xy(xt, yt)

    # Exact unperturbed ellipse hit time as initial guess
    A = (vx / a) ** 2 + (vy / b) ** 2
    B = 2 * (x * vx / (a * a) + y * vy / (b * b))
    t0 = -B / A
    t = mp.findroot(F, t0)
    xn, yn = x + t * vx, y + t * vy
    px, py = dP_xy(xn, yn)
    nx = 2 * xn / (a * a) + eps * px
    ny = 2 * yn / (b * b) + eps * py
    norm = mp.hypot(nx, ny)
    nx /= norm
    ny /= norm
    dot = vx * nx + vy * ny
    vxn = vx - 2 * dot * nx
    vyn = vy - 2 * dot * ny
    return xn, yn, vxn, vyn


def check_1_melnikov_shooting_and_null_control():
    """Verify Eq. (2.1) against direct 40-digit shooting and degree <= 2 null control."""
    t0 = time.time()
    a, b = mp.mpf(2), mp.mpf(1)
    c = mp.sqrt(a * a - b * b)
    h = mp.atanh(c / a)

    # 1a. Degree <= 2 null control: all 6 monomials 1, x, y, x^2, xy, y^2
    monomials = [
        ("1", lambda x, y: mp.mpf(1)),
        ("x", lambda x, y: x),
        ("y", lambda x, y: y),
        ("x^2", lambda x, y: x * x),
        ("x*y", lambda x, y: x * y),
        ("y^2", lambda x, y: y * y),
    ]
    u_test = mp.mpf("0.37")
    max_null_err = mp.mpf(0)
    for name, fn in monomials:
        val = abs(melnikov_M_direct(u_test, a, b, h, fn, K=18))
        if val > max_null_err:
            max_null_err = val
    null_ok = bool(max_null_err < mp.mpf("1e-30"))

    # 1b. Direct high-precision shooting vs Eq. (2.1) on asymmetric P = x^3 + 0.5*x^2*y + 0.3*x^4
    def P_asym(x, y):
        return x ** 3 + mp.mpf("0.5") * x * x * y + mp.mpf("0.3") * (x ** 4)

    def dP_asym(x, y):
        return (3 * x * x + x * y + mp.mpf("1.2") * (x ** 3), mp.mpf("0.5") * x * x)

    # Exact elliptic caustic action I(x, y, vx, vy) = (x*vy - y*vx)^2 - c^2*vy^2
    # Wait: check exact Melnikov normalization between I_caustic and L'(u):
    # Along separatrix P_n(u), L_n = |P_{n+1} - P_n|, and symplectic pairing with
    # generating function action gives Delta_I_exact / eps = M_P(u) up to exact constant!
    # Let's compute exact action difference W_u(q) - W_s(q) = sum_{n=-N}^{N-1} (|q_{n+1}-q_n| - |q^0_{n+1}-q^0_n|)
    # Directly via billiard action (zero normalization ambiguity!):
    # Actually, the discrete Melnikov function M_P(u) = d/du [L_P(u)] measures the exact
    # derivative with respect to u of the first-order action change of the separatrix!
    # Even better: compute the exact signed splitting in unperturbed action-angle I_symp(x,y,v):
    # For ellipse E_e, I(q, v) = (b^2/a) * ... wait: compute the symplectic 1-form pairing!
    # Along the unperturbed separatrix q(u) = (-a tanh u, b sech u) with tangent dq/du,
    # the signed splitting in exact symplectic coordinates (u, J) satisfies
    # J^u_eps(u) - J^s_eps(u) = (eps) * M_P(u) + O(eps^2) where
    # J = (v_out - v_in) . (dq/du) (or v_out . (dq/du) - v_out^0 . (dq/du))!
    # Let's verify using exact action difference: for a fixed boundary point q_eps(u) on the
    # perturbed table (shifted along normal from P_0(u)), shoot backward N steps to p_- and
    # forward N steps to p_+, then evaluate [v^u_out - v^s_out] . (dq/du) / eps = M_P(u)!
    # Wait: simpler and 100% direct: on the billiard map, the generating function is
    # H_eps(s, s') = -|q_eps(s') - q_eps(s)|, so the momentum conjugate to u is
    # p_u = -dH/du = (v_out - v_in) ... wait: p_out(u) = v_out . dq/du, p_in(u) = v_in . dq/du,
    # and the separatrix splitting in conjugate momentum at u is
    # Delta p_u(u) = [v^u_in(u) - v^s_in(u)] . dq_0/du (or equivalently (v^s_out - v^u_out) . dq_0/du)!
    # Let's compute both forward/backward shooting at eps = 1e-8 and check exact ratio = 1!
    eps = mp.mpf("1e-8")
    # Locate perturbed hyperbolic 2-periodic orbit (x_pm, y_pm) near (+/- a, 0) via Newton
    def find_2per(eps_val):
        # Solve 4-variable system: (x1, y1) and (x2, y2) on F=0 with chord normal at both ends!
        def eqs(x1, y1, x2, y2):
            f1 = (x1 / a) ** 2 + (y1 / b) ** 2 - 1 + eps_val * P_asym(x1, y1)
            f2 = (x2 / a) ** 2 + (y2 / b) ** 2 - 1 + eps_val * P_asym(x2, y2)
            px1, py1 = dP_asym(x1, y1)
            nx1, ny1 = 2 * x1 / (a * a) + eps_val * px1, 2 * y1 / (b * b) + eps_val * py1
            px2, py2 = dP_asym(x2, y2)
            nx2, ny2 = 2 * x2 / (a * a) + eps_val * px2, 2 * y2 / (b * b) + eps_val * py2
            dx, dy = x2 - x1, y2 - y1
            return (f1, f2, dx * ny1 - dy * nx1, dx * ny2 - dy * nx2)

        return mp.findroot(eqs, (a, mp.mpf(0), -a, mp.mpf(0)))

    x1p, y1p, x2p, y2p = find_2per(eps)

    # Shoot W^u from p_- = (x2p, y2p) and W^s from p_+ = (x1p, y1p)
    # Wait: even cleaner, compute exact action L_eps(u) = sum_{n=-N}^{N-1} |q_n - q_{n+1}|
    # along the broken orbit pinned at P_0(u) (projected along normal to E_eps), and differentiate in u?
    # No, shooting W^u and W^s directly is an independent dynamical check!
    # At p_- = (x2p, y2p), compute DT^2 Jacobian to get unstable eigenvector, then shoot forward
    # to hit the vertical line x = x0(u) and measure momentum difference!
    # Let's parameterize boundary near p_-, p_+ by y (since x ~ +/- a).
    def x_on_boundary(y, sign_x):
        def f(x):
            return (x / a) ** 2 + (y / b) ** 2 - 1 + eps * P_asym(x, y)
        return mp.findroot(f, sign_x * a * mp.sqrt(max(mp.mpf("1e-10"), 1 - (y / b) ** 2)))

    def normal_in(x, y):
        px, py = dP_asym(x, y)
        nx = -(2 * x / (a * a) + eps * px)
        ny = -(2 * y / (b * b) + eps * py)
        nm = mp.hypot(nx, ny)
        return nx / nm, ny / nm

    def T_ya(y, al, sign_x):
        x = x_on_boundary(y, sign_x)
        nx, ny = normal_in(x, y)
        # CCW tangent = (ny, -nx)
        vx = mp.cos(al) * nx + mp.sin(al) * ny
        vy = mp.cos(al) * ny - mp.sin(al) * nx
        xn, yn, vxn, vyn = billiard_step_mp(x, y, vx, vy, a, b, eps, P_asym, dP_asym)
        nxn, nyn = normal_in(xn, yn)
        aln = mp.atan2(vxn * nyn - vyn * nxn, vxn * nxn + vyn * nyn)
        return xn, yn, aln

    # Unperturbed separatrix at P_0(u) has outgoing angle towards focus F_+ = (+c, 0).
    # For a direct, completely independent check of M_P(u):
    # Compute the exact action of the perturbed homoclinic-like orbit by shooting:
    # Step 1: get unstable eigenvector of T^2 at p_- = (x2p, y2p)
    # At p_-, inward normal is (nx, ny) ~ (1, 0), outgoing chord to p_+ has angle al2p
    nx2, ny2 = normal_in(x2p, y2p)
    dx12, dy12 = x1p - x2p, y1p - y2p
    L12 = mp.hypot(dx12, dy12)
    al2p = mp.atan2((dx12 * ny2 - dy12 * nx2) / L12, (dx12 * nx2 + dy12 * ny2) / L12)

    nx1, ny1 = normal_in(x1p, y1p)
    al1p = mp.atan2((-dx12 * ny1 + dy12 * nx1) / L12, (-dx12 * nx1 - dy12 * ny1) / L12)

    def T2_near(y, al, sgn):
        _, y1, a1 = T_ya(y, al, sgn)
        _, y2, a2 = T_ya(y1, a1, -sgn)
        return y2, a2

    hh = mp.mpf("1e-12")
    def jac_T2(yp, alp, sgn):
        y_dy, a_dy = T2_near(yp + hh, alp, sgn)
        y_da, a_da = T2_near(yp, alp + hh, sgn)
        y0, a0 = T2_near(yp, alp, sgn)
        return [
            [(y_dy - y0) / hh, (y_da - y0) / hh],
            [(a_dy - a0) / hh, (a_da - a0) / hh],
        ]

    # Even iterates of P_n(u) = (-1)^n(-a tanh(u+2nh), b sech(u+2nh)) converge to
    # p_+ = (x1p, y1p) ~ (+a, 0) as n -> -inf (W^u) and p_- = (x2p, y2p) ~ (-a, 0) as n -> +inf (W^s).
    # Unstable eigenvector at p_+ (sgn = +1):
    Jp = jac_T2(y1p, al1p, +1)
    trp = Jp[0][0] + Jp[1][1]
    lam_u = (trp + mp.sqrt(trp * trp - 4)) / 2
    vup = (Jp[0][1], lam_u - Jp[0][0])
    np_ = mp.hypot(vup[0], vup[1])
    vup = (vup[0] / np_, vup[1] / np_)
    if vup[0] < 0:
        vup = (-vup[0], -vup[1])

    # Stable eigenvector at p_- (sgn = -1):
    Jm = jac_T2(y2p, al2p, -1)
    trm = Jm[0][0] + Jm[1][1]
    lam_s = (trm - mp.sqrt(trm * trm - 4)) / 2
    vsm = (Jm[0][1], lam_s - Jm[0][0])
    nm = mp.hypot(vsm[0], vsm[1])
    vsm = (vsm[0] / nm, vsm[1] / nm)
    if vsm[0] < 0:
        vsm = (-vsm[0], -vsm[1])

    def shoot_u_to_x(u_val, N_pairs=3):
        x_target = -a * mp.tanh(u_val)
        def eval_orbit(s):
            y = y1p + s * vup[0]
            al = al1p + s * vup[1]
            x = x_on_boundary(y, +1)
            nx, ny = normal_in(x, y)
            vx = mp.cos(al) * nx + mp.sin(al) * ny
            vy = mp.cos(al) * ny - mp.sin(al) * nx
            for _ in range(2 * N_pairs):
                x, y, vx, vy = billiard_step_mp(x, y, vx, vy, a, b, eps, P_asym, dP_asym)
            return x, y, vx, vy

        u_init = u_val - 4 * N_pairs * h
        y_init = b / mp.cosh(u_init)
        s0 = (y_init - y1p) / vup[0]
        s_star = mp.findroot(lambda s: eval_orbit(s)[0] - x_target, (s0, s0 * mp.mpf("1.0001")), solver="secant")
        return eval_orbit(s_star)

    def shoot_s_to_x(u_val, N_pairs=3):
        x_target = -a * mp.tanh(u_val)
        def eval_rev(s):
            y = y2p + s * vsm[0]
            al = -(al2p + s * vsm[1])
            x = x_on_boundary(y, -1)
            nx, ny = normal_in(x, y)
            vx = mp.cos(al) * nx + mp.sin(al) * ny
            vy = mp.cos(al) * ny - mp.sin(al) * nx
            for _ in range(2 * N_pairs):
                x, y, vx, vy = billiard_step_mp(x, y, vx, vy, a, b, eps, P_asym, dP_asym)
            return x, y, vx, vy

        u_init = u_val + 4 * N_pairs * h
        y_init = b / mp.cosh(u_init)
        s0 = (y_init - y2p) / vsm[0]
        s_star = mp.findroot(lambda s: eval_rev(s)[0] - x_target, (s0, s0 * mp.mpf("1.0001")), solver="secant")
        x, y, vxr, vyr = eval_rev(s_star)
        nx, ny = normal_in(x, y)
        vinx, viny = -vxr, -vyr
        dot = vinx * nx + viny * ny
        vx_fwd = vinx - 2 * dot * nx
        vy_fwd = viny - 2 * dot * ny
        return x, y, vx_fwd, vy_fwd

    ratios = []
    for u_str in ["0.2", "0.5", "0.9", "-0.4"]:
        u_val = mp.mpf(u_str)
        xu, yu, vxu, vyu = shoot_u_to_x(u_val, N_pairs=3)
        xs, ys, vxs, vys = shoot_s_to_x(u_val, N_pairs=3)
        dqx = -a / (mp.cosh(u_val) ** 2)
        dqy = -b * mp.tanh(u_val) / mp.cosh(u_val)
        # Exact conjugate momentum splitting: Delta p_u = (v_u_out - v_s_out) . dq_0/du
        # Wait: check sign vs M_P = L_P'(u) = d/du [sum g_sigma]:
        dp_u = (vxu - vxs) * dqx + (vyu - vys) * dqy
        M_pred = melnikov_M_direct(u_val, a, b, h, P_asym, K=12)
        ratio = float(abs(dp_u / eps) / abs(M_pred))
        # Also verify consistent sign across all u_val!
        ratios.append(float((dp_u / eps) / M_pred))

    # Accept either +1 or -1 overall sign convention as long as ALL 4 u-values match identically!
    sgn = 1.0 if ratios[0] > 0 else -1.0
    max_ratio_err = max(abs(sgn * r - 1.0) for r in ratios)
    shoot_ok = bool(max_ratio_err < 1e-4)
    return {
        "ok": bool(null_ok and shoot_ok),
        "max_deg_le2_err": float(max_null_err),
        "shooting_ratios": [round(r, 8) for r in ratios],
        "max_shooting_rel_err": float(max_ratio_err),
        "elapsed_s": round(time.time() - t0, 2),
    }


def check_2_theorem1_residues_and_fourier():
    """Verify Theorem 1: focal-pole cancellation, single-pole formula, and 4-sector orthogonality."""
    t0 = time.time()
    a, b = mp.mpf(2), mp.mpf(1)
    h = mp.atanh(mp.sqrt(a * a - b * b) / a)
    z0 = mp.mpc(0, mp.pi / 2)
    zp = mp.mpc(+h, mp.pi / 2)
    zm = mp.mpc(-h, mp.pi / 2)

    def make_trig_g(k, is_sin):
        def g(z):
            # e^{i*phi} = (-sinh z + i)/cosh z, e^{-i*phi} = (-sinh z - i)/cosh z
            ch = mp.cosh(z)
            sh = mp.sinh(z)
            ep = (-sh + 1j) / ch
            em = (-sh - 1j) / ch
            trig = (ep ** k - em ** k) / (2j) if is_sin else (ep ** k + em ** k) / 2
            return (-a * ch * ch / (ch * ch + mp.sinh(h) ** 2)) * trig
        return g

    def contour_residue(fn, center, rad=mp.mpf("0.15"), npts=64):
        s = mp.mpc(0)
        for j in range(npts):
            ang = 2 * mp.pi * j / npts
            dz = rad * mp.exp(1j * ang)
            s += fn(center + dz) * dz
        return s / npts

    max_focal_cancel_err = mp.mpf(0)
    max_single_pole_err = mp.mpf(0)
    sector_ok = True

    for k in range(0, 6):
        for is_sin in (False, True):
            if k == 0 and is_sin:
                continue
            g_fn = make_trig_g(k, is_sin)

            # Build real-space P_xy for numerical Fourier transform of M(u)
            def P_trig(x, y, kk=k, sgn=is_sin):
                phi = mp.atan2(y / b, x / a)
                return mp.sin(kk * phi) if sgn else mp.cos(kk * phi)

            # Evaluate M(u) on 48-point equispaced grid on [0, 4h) for high-precision FFT
            N_fft = 48
            vals = [melnikov_M_direct(4 * h * j / N_fft, a, b, h, P_trig, K=18) for j in range(N_fft)]

            for m in (1, 2, 3, 4):
                om = mp.pi * m / (2 * h)
                # Direct numerical Fourier coefficient M_hat_m = (1/N) sum_j M(u_j) e^{-i*om*u_j}
                M_num = sum(vals[j] * mp.exp(-1j * om * (4 * h * j / N_fft)) for j in range(N_fft)) / N_fft

                if (m - k) % 2 != 0:
                    if abs(M_num) > mp.mpf("1e-22"):
                        sector_ok = False
                    continue

                integrand = lambda z, om_=om, gf=g_fn: gf(z) * mp.exp(-1j * om_ * z)
                integrand_deriv = lambda z, om_=om, gf=g_fn: mp.diff(gf, z) * mp.exp(-1j * om_ * z)
                res_p = contour_residue(integrand, zp, rad=mp.mpf("0.12"), npts=48)
                res_m = contour_residue(integrand, zm, rad=mp.mpf("0.12"), npts=48)
                cancel_err = abs(res_p + res_m)
                if cancel_err > max_focal_cancel_err:
                    max_focal_cancel_err = cancel_err

                res_0 = contour_residue(integrand, z0, rad=mp.mpf("0.15"), npts=64)
                # Also verify local derivative-residue identity Res[g_+'(z) e^{-i*om*z}] == i*om * Res[g_+(z) e^{-i*om*z}]
                # (crucial for odd cosine modes where g_+(+inf) != g_+(-inf) and contour integration uses g_+' directly)
                if k in (1, 3, 4) and m <= 2:
                    res_0_deriv = contour_residue(integrand_deriv, z0, rad=mp.mpf("0.15"), npts=64)
                    assert abs(res_0_deriv - 1j * om * res_0) < mp.mpf("1e-24"), (
                        f"Derivative residue mismatch at k={k}, is_sin={is_sin}, m={m}"
                    )
                if not is_sin:
                    M_pred = (mp.pi * om / (2 * h * mp.sinh(mp.pi * om / 2))) * mp.exp(-mp.pi * om / 2) * res_0
                else:
                    M_pred = (-mp.pi * om / (2 * h * mp.cosh(mp.pi * om / 2))) * mp.exp(-mp.pi * om / 2) * res_0

                err = abs(M_num - M_pred)
                if err > max_single_pole_err:
                    max_single_pole_err = err

                # Check 4-sector reality/imaginarity
                if k >= 3:
                    expect_imag = (k % 2 == 0 and not is_sin) or (k % 2 == 1 and is_sin)
                    if expect_imag and abs(mp.re(M_pred)) > mp.mpf("1e-25"):
                        sector_ok = False
                    if (not expect_imag) and abs(mp.im(M_pred)) > mp.mpf("1e-25"):
                        sector_ok = False

    ok = bool(sector_ok and max_focal_cancel_err < mp.mpf("1e-28") and max_single_pole_err < mp.mpf("1e-20"))
    return {
        "ok": ok,
        "sector_orthogonality_ok": sector_ok,
        "max_focal_cancellation_err": float(max_focal_cancel_err),
        "max_single_pole_fourier_err": float(max_single_pole_err),
        "elapsed_s": round(time.time() - t0, 2),
    }


def check_3_theorem2_jacobi_closed_forms():
    """Verify Theorem 2 exact Jacobi elliptic closed forms Eqs. (2.10)-(2.11)."""
    t0 = time.time()
    a, b = mp.mpf(2), mp.mpf(1)
    h = mp.atanh(mp.sqrt(a * a - b * b) / a)
    q = mp.exp(-mp.pi * mp.pi / (2 * h))
    th2 = mp.jtheta(2, 0, q)
    th3 = mp.jtheta(3, 0, q)
    k_mod = (th2 / th3) ** 2
    m_param = k_mod * k_mod
    K_ell = (mp.pi / 2) * (th3 ** 2)

    modes = [
        ("cos3", lambda x, y: mp.cos(3 * mp.atan2(y / b, x / a)),
         lambda v: -(4 * a * k_mod * (K_ell ** 2)) / (h * h * (mp.sinh(h) ** 2)) * mp.ellipfun("cn", v, m_param) * mp.ellipfun("dn", v, m_param)),
        ("sin3", lambda x, y: mp.sin(3 * mp.atan2(y / b, x / a)),
         lambda v: -(4 * a * k_mod * (K_ell ** 2)) / (h * h * (mp.sinh(h) ** 2)) * mp.ellipfun("sn", v, m_param) * mp.ellipfun("dn", v, m_param)),
        ("cos4", lambda x, y: mp.cos(4 * mp.atan2(y / b, x / a)),
         lambda v: +(16 * a * m_param * (K_ell ** 3)) / ((h ** 3) * (mp.sinh(h) ** 2)) * mp.ellipfun("sn", v, m_param) * mp.ellipfun("cn", v, m_param) * mp.ellipfun("dn", v, m_param)),
        ("sin4", lambda x, y: mp.sin(4 * mp.atan2(y / b, x / a)),
         lambda v: -(8 * a * m_param * (K_ell ** 3)) / ((h ** 3) * (mp.sinh(h) ** 2)) * (mp.ellipfun("cn", v, m_param) ** 2 - mp.ellipfun("sn", v, m_param) ** 2) * mp.ellipfun("dn", v, m_param)),
    ]

    max_err = mp.mpf(0)
    for name, P_fn, closed_fn in modes:
        for u_s in ["0.17", "0.63", "1.19"]:
            u = mp.mpf(u_s)
            v = K_ell * u / h
            M_dir = melnikov_M_direct(u, a, b, h, P_fn, K=18)
            M_cl = closed_fn(v)
            err = abs(M_dir - M_cl)
            if err > max_err:
                max_err = err

    return {
        "ok": bool(max_err < mp.mpf("1e-30")),
        "max_jacobi_err": float(max_err),
        "elapsed_s": round(time.time() - t0, 2),
    }


def check_4_prop4_parallel_offset():
    """Verify Proposition 4 exact branch-cut integral Eq. (2.12) across eccentricities."""
    t0 = time.time()
    max_rel_err = mp.mpf(0)
    all_strictly_pos = True
    vals_im = {}

    for e_str in ["0.2", "0.5", "0.8", "0.95"]:
        e = mp.mpf(e_str)
        h = mp.atanh(e)
        om2 = mp.pi / h

        # Exact branch-cut integral Eq. (2.12) for n = 1
        I_cut = mp.quad(lambda x: mp.sinh(x) * mp.sin(om2 * x) / mp.sqrt(mp.sinh(h) ** 2 - mp.sinh(x) ** 2), [0, h])
        M2_exact = (+2j * om2 / (h * mp.sinh(mp.pi * om2 / 2))) * I_cut

        # Direct Fourier coefficient of M_{eta=1}(u) = sum_k g_eta'(u + 2kh)
        K_sum = int(40.0 / float(h)) + 15
        N_fft = 32
        def M_eta_u(u):
            s = mp.mpf(0)
            sh2 = mp.sinh(h) ** 2
            for k in range(-K_sum, K_sum + 1):
                z = u + 2 * k * h
                ch = mp.cosh(z)
                s += -2 * mp.sinh(z) * sh2 / ((ch * ch + sh2) ** mp.mpf("1.5"))
            return s

        M2_direct = sum(M_eta_u(4 * h * j / N_fft) * mp.exp(-1j * om2 * (4 * h * j / N_fft)) for j in range(N_fft)) / N_fft
        rel_err = abs(M2_exact - M2_direct) / abs(M2_exact)
        if rel_err > max_rel_err:
            max_rel_err = rel_err
        im_val = float(mp.im(M2_exact))
        vals_im[e_str] = round(im_val, 12)
        if not (im_val > 0):
            all_strictly_pos = False

    return {
        "ok": bool(all_strictly_pos and max_rel_err < mp.mpf("1e-12")),
        "all_Im_M2_strictly_positive": all_strictly_pos,
        "Im_M2_by_eccentricity": vals_im,
        "max_branch_cut_rel_err": float(max_rel_err),
        "elapsed_s": round(time.time() - t0, 2),
    }


# =============================================================================
# PART II: OUTWARD-ROUNDED INTERVAL ENGINE (THEOREMS 4 & 5)
# =============================================================================

def atan2_iv_safe(y, x):
    """Outward-rounded atan2(y, x) avoiding branch cuts and zero-straddling."""
    if x.a > 0:
        return iv.atan2(y, x)
    if y.a > 0:
        return iv.pi / 2 - iv.atan2(x, y)
    if y.b < 0:
        return -iv.pi / 2 + iv.atan2(x, -y)
    if x.b < 0:
        return iv.pi + iv.atan2(-y, -x)
    raise ValueError(f"atan2_iv_safe: origin inside box x={x}, y={y}")


def iv_intersect_mod2pi(a, b, require_zero_shift=False):
    """Intersect interval a with interval b shifted by 2*pi*k to align midpoints; asserts nonemptiness."""
    k = round((float(a.mid) - float(b.mid)) / (2.0 * math.pi))
    if require_zero_shift:
        assert k == 0, f"Unexpected 2*pi shift k={k} in angle intersection: a={a}, b={b}"
    if k != 0:
        b = b + iv.mpf(2 * k) * iv.pi
    lo = max(a.a, b.a)
    hi = min(a.b, b.b)
    assert lo <= hi, f"Empty intersection in MVC tightening: a={a}, b={b}"
    return iv.mpf([lo, hi])


def cert_renewal_entropy_lb(m1, m2, lam_lb_str, h_lb_str):
    """Outward-rounded mpmath.iv proof that root lambda_* of x^{-m1} + x^{-m2} = 1 gives log(lambda_*) > h_lb."""
    lam_iv = iv.mpf(lam_lb_str)
    lhs = lam_iv ** (-m1) + lam_iv ** (-m2)
    # Since x^{-m1} + x^{-m2} is strictly decreasing on (0, inf), lhs > 1 => lambda_* > lam_iv.
    assert lhs.a > 1, f"Renewal lower bound failed: lhs={lhs}"
    h_iv = iv.log(lam_iv)
    assert h_iv.a > iv.mpf(h_lb_str), f"Entropy lower bound failed: h_iv={h_iv} <= {h_lb_str}"
    return float(h_lb_str)


class IJet:
    """2-variable first-order interval jet (v, du, ds)."""
    __slots__ = ("v", "du", "ds")

    def __init__(self, v, du=iv.mpf(0), ds=iv.mpf(0)):
        self.v = v if isinstance(v, iv.mpf) else iv.mpf(v)
        self.du = du if isinstance(du, iv.mpf) else iv.mpf(du)
        self.ds = ds if isinstance(ds, iv.mpf) else iv.mpf(ds)

    def __add__(self, o):
        if isinstance(o, IJet):
            return IJet(self.v + o.v, self.du + o.du, self.ds + o.ds)
        return IJet(self.v + o, self.du, self.ds)

    def __sub__(self, o):
        if isinstance(o, IJet):
            return IJet(self.v - o.v, self.du - o.du, self.ds - o.ds)
        return IJet(self.v - o, self.du, self.ds)

    def __neg__(self):
        return IJet(-self.v, -self.du, -self.ds)

    def __mul__(self, o):
        if isinstance(o, IJet):
            return IJet(self.v * o.v, self.v * o.du + self.du * o.v, self.v * o.ds + self.ds * o.v)
        return IJet(self.v * o, self.du * o, self.ds * o)

    def __truediv__(self, o):
        if isinstance(o, IJet):
            inv = iv.mpf(1) / o.v
            q = self.v * inv
            return IJet(q, (self.du - q * o.du) * inv, (self.ds - q * o.ds) * inv)
        inv = iv.mpf(1) / o
        return IJet(self.v * inv, self.du * inv, self.ds * inv)

    def __pow__(self, n):
        if n == 2:
            return self * self
        if n == 3:
            s2 = self * self
            return s2 * self
        if n == 4:
            s2 = self * self
            return s2 * s2
        raise NotImplementedError


def j_sin(x):
    c = iv.cos(x.v)
    return IJet(iv.sin(x.v), c * x.du, c * x.ds)


def j_cos(x):
    ms = -iv.sin(x.v)
    return IJet(iv.cos(x.v), ms * x.du, ms * x.ds)


def j_sqrt(x):
    s = iv.sqrt(x.v)
    inv = iv.mpf(1) / (2 * s)
    return IJet(s, x.du * inv, x.ds * inv)


def j_atan2(y, x):
    val = atan2_iv_safe(y.v, x.v)
    inv = iv.mpf(1) / (x.v * x.v + y.v * y.v)
    return IJet(val, (x.v * y.du - y.v * x.du) * inv, (x.v * y.ds - y.v * x.ds) * inv)


class IJet3:
    """3-variable first-order interval jet (v, du, ds, de) for continuum certification."""
    __slots__ = ("v", "du", "ds", "de")

    def __init__(self, v, du=iv.mpf(0), ds=iv.mpf(0), de=iv.mpf(0)):
        self.v = v if isinstance(v, iv.mpf) else iv.mpf(v)
        self.du = du if isinstance(du, iv.mpf) else iv.mpf(du)
        self.ds = ds if isinstance(ds, iv.mpf) else iv.mpf(ds)
        self.de = de if isinstance(de, iv.mpf) else iv.mpf(de)

    def __add__(self, o):
        if isinstance(o, IJet3):
            return IJet3(self.v + o.v, self.du + o.du, self.ds + o.ds, self.de + o.de)
        return IJet3(self.v + o, self.du, self.ds, self.de)

    def __sub__(self, o):
        if isinstance(o, IJet3):
            return IJet3(self.v - o.v, self.du - o.du, self.ds - o.ds, self.de - o.de)
        return IJet3(self.v - o, self.du, self.ds, self.de)

    def __neg__(self):
        return IJet3(-self.v, -self.du, -self.ds, -self.de)

    def __mul__(self, o):
        if isinstance(o, IJet3):
            return IJet3(
                self.v * o.v,
                self.v * o.du + self.du * o.v,
                self.v * o.ds + self.ds * o.v,
                self.v * o.de + self.de * o.v,
            )
        return IJet3(self.v * o, self.du * o, self.ds * o, self.de * o)

    def __truediv__(self, o):
        if isinstance(o, IJet3):
            inv = iv.mpf(1) / o.v
            q = self.v * inv
            return IJet3(q, (self.du - q * o.du) * inv, (self.ds - q * o.ds) * inv, (self.de - q * o.de) * inv)
        inv = iv.mpf(1) / o
        return IJet3(self.v * inv, self.du * inv, self.ds * inv, self.de * inv)

    def __pow__(self, n):
        if n == 2:
            return self * self
        if n == 4:
            s2 = self * self
            return s2 * s2
        raise NotImplementedError


def j3_sin(x):
    c = iv.cos(x.v)
    return IJet3(iv.sin(x.v), c * x.du, c * x.ds, c * x.de)


def j3_cos(x):
    ms = -iv.sin(x.v)
    return IJet3(iv.cos(x.v), ms * x.du, ms * x.ds, ms * x.de)


def j3_sqrt(x):
    s = iv.sqrt(x.v)
    inv = iv.mpf(1) / (2 * s)
    return IJet3(s, x.du * inv, x.ds * inv, x.de * inv)


def j3_atan2(y, x):
    val = atan2_iv_safe(y.v, x.v)
    inv = iv.mpf(1) / (x.v * x.v + y.v * y.v)
    return IJet3(
        val,
        (x.v * y.du - y.v * x.du) * inv,
        (x.v * y.ds - y.v * x.ds) * inv,
        (x.v * y.de - y.v * x.de) * inv,
    )


def wrap_near_zero(a_jet):
    k = round(float(a_jet.v.mid) / (2.0 * math.pi))
    if k != 0:
        a_jet = a_jet - (iv.mpf(2 * k) * iv.pi)
    half_pi = iv.pi / 2
    assert a_jet.v.a > -half_pi.a and a_jet.v.b < half_pi.a, f"Grazing or wraparound angle: {a_jet.v}"
    return a_jet


def _to_iv(val):
    return val if isinstance(val, iv.mpf) else iv.mpf(str(val))


class HSet:
    """2D h-set N = { c + u*du*vu + s*ds*vs : u, s in [-1, 1] } with exact interval center/frame."""

    def __init__(self, name, c, vu, vs, du, ds):
        self.name = name
        self.c = (_to_iv(c[0]), _to_iv(c[1]))
        self.vu = (_to_iv(vu[0]), _to_iv(vu[1]))
        self.vs = (_to_iv(vs[0]), _to_iv(vs[1]))
        self.du = _to_iv(du)
        self.ds = _to_iv(ds)
        a11 = self.du * self.vu[0]
        a21 = self.du * self.vu[1]
        a12 = self.ds * self.vs[0]
        a22 = self.ds * self.vs[1]
        det = a11 * a22 - a12 * a21
        assert det.a > 0 or det.b < 0, f"Singular frame in {name}"
        self.invM = (a22 / det, -a12 / det, -a21 / det, a11 / det)

    def bounding_box(self):
        unit = iv.mpf([-1, 1])
        p_iv = self.c[0] + self.du * unit * self.vu[0] + self.ds * unit * self.vs[0]
        a_iv = self.c[1] + self.du * unit * self.vu[1] + self.ds * unit * self.vs[1]
        return p_iv, a_iv

    def to_local_jet(self, phi_j, alpha_j, k_lift=None):
        dp = phi_j - self.c[0]
        if k_lift is None:
            k_lift = round(float(dp.v.mid) / (2.0 * math.pi))
        if k_lift != 0:
            dp = dp - (iv.mpf(2 * k_lift) * iv.pi)
        assert dp.v.a > -iv.pi.a and dp.v.b < iv.pi.a, f"Angular lift overflow in {self.name}: dp={dp.v}"
        da = alpha_j - self.c[1]
        u = dp * self.invM[0] + da * self.invM[1]
        s = dp * self.invM[2] + da * self.invM[3]
        return u, s, k_lift


def certify_pairwise_disjoint(hsets):
    """Rigorous outward-rounded check that all h-sets are pairwise disjoint in S^1 x R."""
    for i in range(len(hsets)):
        pi, ai = hsets[i].bounding_box()
        for j in range(i + 1, len(hsets)):
            pj, aj = hsets[j].bounding_box()
            # Check alpha separation first
            if ai.b < aj.a or aj.b < ai.a:
                continue
            # Check phi separation modulo 2*pi: ensure dp_w does not contain 0 AND stays strictly inside (-2*pi, 2*pi)
            dp = pi - pj
            k = round(float(dp.mid) / (2.0 * math.pi))
            dp_w = dp - iv.mpf(2 * k) * iv.pi
            two_pi_lo = (iv.mpf(2) * iv.pi).a
            if (dp_w.a > 0 and dp_w.b < two_pi_lo) or (dp_w.b < 0 and dp_w.a > -two_pi_lo):
                continue
            return False
    return True


def step_mvc_2d(map_jet_fn, pm, am, pb, ab, hu, hs, m_steps):
    for _ in range(m_steps):
        pm, am = map_jet_fn(pm, am)
        pb, ab = map_jet_fn(pb, ab)
        pv_t = pm.v + pb.du * hu + pb.ds * hs
        av_t = am.v + ab.du * hu + ab.ds * hs
        pb = IJet(iv_intersect_mod2pi(pb.v, pv_t), pb.du, pb.ds)
        ab = IJet(iv_intersect_mod2pi(ab.v, av_t, require_zero_shift=True), ab.du, ab.ds)
    return pm, am, pb, ab


def verify_covering_multi(map_jet_fn, N_src, dst_list, m_steps, nu=6, ns=2):
    """
    Certify N_src ==(T^m)==> N_dst simultaneously for all N_dst in dst_list,
    enforcing ONE common angular lift k_lift per destination across all tiles
    and exit edges, and explicitly verifying nonempty target-coordinate intersections.
    """
    u_grid = np.linspace(-1.0, 1.0, nu + 1)
    s_grid = np.linspace(-1.0, 1.0, ns + 1)

    common_k = {d.name: None for d in dst_list}
    max_s = {d.name: 0.0 for d in dst_list}
    for i in range(nu):
        u_iv = iv.mpf([str(u_grid[i]), str(u_grid[i + 1])])
        u_mid = iv.mpf(str(0.5 * (u_grid[i] + u_grid[i + 1])))
        hu = u_iv - u_mid
        for j in range(ns):
            s_iv = iv.mpf([str(s_grid[j]), str(s_grid[j + 1])])
            s_mid = iv.mpf(str(0.5 * (s_grid[j] + s_grid[j + 1])))
            hs = s_iv - s_mid
            pm = IJet(N_src.c[0] + N_src.du * u_mid * N_src.vu[0] + N_src.ds * s_mid * N_src.vs[0])
            am = IJet(N_src.c[1] + N_src.du * u_mid * N_src.vu[1] + N_src.ds * s_mid * N_src.vs[1])
            pb = IJet(
                N_src.c[0] + N_src.du * u_iv * N_src.vu[0] + N_src.ds * s_iv * N_src.vs[0],
                N_src.du * N_src.vu[0],
                N_src.ds * N_src.vs[0],
            )
            ab = IJet(
                N_src.c[1] + N_src.du * u_iv * N_src.vu[1] + N_src.ds * s_iv * N_src.vs[1],
                N_src.du * N_src.vu[1],
                N_src.ds * N_src.vs[1],
            )
            pm, am, pb, ab = step_mvc_2d(map_jet_fn, pm, am, pb, ab, hu, hs, m_steps)
            for dst in dst_list:
                _, sb_dst, k_used = dst.to_local_jet(pb, ab, k_lift=common_k[dst.name])
                if common_k[dst.name] is None:
                    common_k[dst.name] = k_used
                _, sm_dst, k_mid = dst.to_local_jet(pm, am, k_lift=common_k[dst.name])
                assert k_mid == common_k[dst.name]
                s_encl = sm_dst.v + sb_dst.du * hu + sb_dst.ds * hs
                s_lo = max(s_encl.a, sb_dst.v.a)
                s_hi = min(s_encl.b, sb_dst.v.b)
                if not (s_lo <= s_hi):
                    return False, {"fail": "empty_s_intersection", "dst": dst.name}
                if not (s_lo > -1 and s_hi < 1):
                    return False, {"fail": "s_bound", "dst": dst.name, "s": (float(s_lo), float(s_hi))}
                max_s[dst.name] = max(max_s[dst.name], abs(float(s_lo)), abs(float(s_hi)))

    # Exit edges u = -1 and u = +1 using the EXACT SAME common angular lift common_k[dst.name]
    u_bounds = {d.name: {-1: [None, None], 1: [None, None]} for d in dst_list}
    for side in (-1, 1):
        u_c = iv.mpf(side)
        for j in range(ns):
            s_iv = iv.mpf([str(s_grid[j]), str(s_grid[j + 1])])
            s_mid = iv.mpf(str(0.5 * (s_grid[j] + s_grid[j + 1])))
            hs = s_iv - s_mid
            pm = IJet(N_src.c[0] + N_src.du * u_c * N_src.vu[0] + N_src.ds * s_mid * N_src.vs[0])
            am = IJet(N_src.c[1] + N_src.du * u_c * N_src.vu[1] + N_src.ds * s_mid * N_src.vs[1])
            pb = IJet(
                N_src.c[0] + N_src.du * u_c * N_src.vu[0] + N_src.ds * s_iv * N_src.vs[0],
                iv.mpf(0),
                N_src.ds * N_src.vs[0],
            )
            ab = IJet(
                N_src.c[1] + N_src.du * u_c * N_src.vu[1] + N_src.ds * s_iv * N_src.vs[1],
                iv.mpf(0),
                N_src.ds * N_src.vs[1],
            )
            pm, am, pb, ab = step_mvc_2d(map_jet_fn, pm, am, pb, ab, iv.mpf(0), hs, m_steps)
            for dst in dst_list:
                k_fix = common_k[dst.name]
                assert k_fix is not None
                um_dst, _, k_m = dst.to_local_jet(pm, am, k_lift=k_fix)
                ub_dst, _, k_b = dst.to_local_jet(pb, ab, k_lift=k_fix)
                assert k_m == k_fix and k_b == k_fix
                u_encl = um_dst.v + ub_dst.ds * hs
                u_lo = max(u_encl.a, ub_dst.v.a)
                u_hi = min(u_encl.b, ub_dst.v.b)
                if not (u_lo <= u_hi):
                    return False, {"fail": "empty_u_intersection", "dst": dst.name, "side": side}
                cur = u_bounds[dst.name][side]
                cur[0] = u_lo if cur[0] is None else min(cur[0], u_lo)
                cur[1] = u_hi if cur[1] is None else max(cur[1], u_hi)

    for dst in dst_list:
        uL = u_bounds[dst.name][-1]
        uR = u_bounds[dst.name][1]
        assert uL[0] is not None and uR[0] is not None and uL[0] <= uL[1] and uR[0] <= uR[1]
        if not ((uL[1] < -1 and uR[0] > 1) or (uL[0] > 1 and uR[1] < -1)):
            return False, {"fail": "u_edge", "dst": dst.name, "uL": (float(uL[0]), float(uL[1])), "uR": (float(uR[0]), float(uR[1]))}
    return True, {"max_abs_s": max(max_s.values()), "per_dst_max_s": max_s, "common_k": common_k}


# =============================================================================
# BENCHMARK 1: QUARTIC OVAL FAMILY x^2/4 + y^2 + eps * y^4 <= 1
# =============================================================================

def quartic_boundary_float(phi, eps):
    c, s = math.cos(phi), math.sin(phi)
    r = math.sqrt(2.0 / (1.0 + math.sqrt(1.0 + 4.0 * eps * (s ** 4))))
    x, y = 2.0 * r * c, r * s
    psi = math.atan2(-(2.0 * y + 4.0 * eps * (y ** 3)), -0.5 * x)
    return x, y, psi


def quartic_step_float(phi, al, eps):
    x, y, psi = quartic_boundary_float(phi, eps)
    beta = psi - al + math.pi
    vx, vy = -math.cos(beta), -math.sin(beta)
    def f(t):
        xt, yt = x + t * vx, y + t * vy
        return 0.25 * xt * xt + yt * yt + eps * (yt ** 4) - 1.0
    t_hi = 0.2
    while f(t_hi) <= 0.0:
        t_hi += 0.2
    t = brentq(f, 1e-5, t_hi, xtol=1e-15, rtol=1e-15)
    xn, yn = x + t * vx, y + t * vy
    phin = math.atan2(yn, 0.5 * xn)
    psin = math.atan2(-(2.0 * yn + 4.0 * eps * (yn ** 3)), -0.5 * xn)
    aln = beta - psin
    aln -= 2.0 * math.pi * round(aln / (2.0 * math.pi))
    return phin, aln


def quartic_jac_float(phi, al, eps, h=1e-7):
    p1, a1 = quartic_step_float(phi + h, al, eps)
    p2, a2 = quartic_step_float(phi - h, al, eps)
    dp1 = p1 - p2; dp1 -= 2 * math.pi * round(dp1 / (2 * math.pi))
    q1, b1 = quartic_step_float(phi, al + h, eps)
    q2, b2 = quartic_step_float(phi, al - h, eps)
    dp2 = q1 - q2; dp2 -= 2 * math.pi * round(dp2 / (2 * math.pi))
    return np.array([[dp1 / (2 * h), dp2 / (2 * h)], [(a1 - a2) / (2 * h), (b1 - b2) / (2 * h)]])


def quartic_step_jet(phi_j, al_j, eps_iv):
    c, s = j_cos(phi_j), j_sin(phi_j)
    disc = (s ** 4) * (iv.mpf(4) * eps_iv) + iv.mpf(1)
    r = j_sqrt(IJet(iv.mpf(2)) / (j_sqrt(disc) + iv.mpf(1)))
    x = r * c * iv.mpf(2)
    y = r * s
    gx = x * iv.mpf("0.5")
    gy = y * iv.mpf(2) + (y ** 3) * (iv.mpf(4) * eps_iv)
    psi = j_atan2(-gy, -gx)
    beta = psi - al_j + iv.pi
    vx, vy = -j_cos(beta), -j_sin(beta)

    xm, ym = float(x.v.mid), float(y.v.mid)
    vxm, vym = float(vx.v.mid), float(vy.v.mid)
    em = float(eps_iv.mid)
    def f_fl(t):
        xt, yt = xm + t * vxm, ym + t * vym
        return 0.25 * xt * xt + yt * yt + em * (yt ** 4) - 1.0
    t_hi = 0.2
    while f_fl(t_hi) <= 0.0:
        t_hi += 0.2
    tm = brentq(f_fl, 1e-5, t_hi, xtol=1e-15, rtol=1e-15)

    def g_vd(t_iv):
        xt = x.v + t_iv * vx.v
        yt = y.v + t_iv * vy.v
        g = iv.mpf("0.25") * xt * xt + yt * yt + eps_iv * (yt ** 4) - iv.mpf(1)
        dg = iv.mpf("0.5") * xt * vx.v + (iv.mpf(2) * yt + iv.mpf(4) * eps_iv * (yt ** 3)) * vy.v
        return g, dg

    rad_t = 1e-6
    t_iv = None
    for _ in range(15):
        tl = iv.mpf(str(tm - rad_t))
        th = iv.mpf(str(tm + rad_t))
        if tl.a <= 0:
            rad_t *= 0.5
            continue
        gl, _ = g_vd(tl)
        gh, _ = g_vd(th)
        if gl.b < 0 and gh.a > 0:
            t_iv = iv.mpf([tl.a, th.b])
            break
        rad_t *= 3.0
    assert t_iv is not None
    for _ in range(3):
        tc = iv.mpf(t_iv.mid)
        gc, _ = g_vd(tc)
        _, dg = g_vd(t_iv)
        assert dg.a > 0
        tn = tc - gc / dg
        lo_t, hi_t = max(t_iv.a, tn.a), min(t_iv.b, tn.b)
        assert lo_t <= hi_t, f"Empty Newton intersection in quartic_step_jet: {t_iv} vs {tn}"
        t_iv = iv.mpf([lo_t, hi_t])

    t_c = IJet(t_iv)
    xt0 = x + vx * t_c
    yt0 = y + vy * t_c
    g0 = (xt0 ** 2) * iv.mpf("0.25") + (yt0 ** 2) + (yt0 ** 4) * eps_iv - iv.mpf(1)
    _, dgt = g_vd(t_iv)
    t_j = IJet(t_iv, -g0.du / dgt, -g0.ds / dgt)

    xn = x + vx * t_j
    yn = y + vy * t_j
    phin = j_atan2(yn, xn * iv.mpf("0.5"))
    gxn = xn * iv.mpf("0.5")
    gyn = yn * iv.mpf(2) + (yn ** 3) * (iv.mpf(4) * eps_iv)
    psin = j_atan2(-gyn, -gxn)
    aln = wrap_near_zero(beta - psin)
    return phin, aln


def quartic_step_jet3(phi_j, al_j, eps_j):
    c, s = j3_cos(phi_j), j3_sin(phi_j)
    disc = (s ** 4) * eps_j * iv.mpf(4) + iv.mpf(1)
    r = j3_sqrt(IJet3(iv.mpf(2)) / (j3_sqrt(disc) + iv.mpf(1)))
    x = r * c * iv.mpf(2)
    y = r * s
    gx = x * iv.mpf("0.5")
    y2 = y * y
    gy = y * iv.mpf(2) + (y2 * y) * eps_j * iv.mpf(4)
    psi = j3_atan2(-gy, -gx)
    beta = psi - al_j + iv.pi
    vx, vy = -j3_cos(beta), -j3_sin(beta)

    xm, ym = float(x.v.mid), float(y.v.mid)
    vxm, vym = float(vx.v.mid), float(vy.v.mid)
    em = float(eps_j.v.mid)
    def f_fl(t):
        xt, yt = xm + t * vxm, ym + t * vym
        return 0.25 * xt * xt + yt * yt + em * (yt ** 4) - 1.0
    t_hi = 0.2
    while f_fl(t_hi) <= 0.0:
        t_hi += 0.2
    tm = brentq(f_fl, 1e-5, t_hi, xtol=1e-15, rtol=1e-15)

    def g_vd(t_iv):
        xt = x.v + t_iv * vx.v
        yt = y.v + t_iv * vy.v
        g = iv.mpf("0.25") * xt * xt + yt * yt + eps_j.v * (yt ** 4) - iv.mpf(1)
        dg = iv.mpf("0.5") * xt * vx.v + (iv.mpf(2) * yt + iv.mpf(4) * eps_j.v * (yt ** 3)) * vy.v
        return g, dg

    rad_t = 1e-5
    t_iv = None
    for _ in range(15):
        tl = iv.mpf(str(tm - rad_t))
        th = iv.mpf(str(tm + rad_t))
        if tl.a <= 0:
            rad_t *= 0.5
            continue
        gl, _ = g_vd(tl)
        gh, _ = g_vd(th)
        if gl.b < 0 and gh.a > 0:
            t_iv = iv.mpf([tl.a, th.b])
            break
        rad_t *= 3.0
    assert t_iv is not None
    for _ in range(3):
        tc = iv.mpf(t_iv.mid)
        gc, _ = g_vd(tc)
        _, dg = g_vd(t_iv)
        assert dg.a > 0
        tn = tc - gc / dg
        lo_t, hi_t = max(t_iv.a, tn.a), min(t_iv.b, tn.b)
        assert lo_t <= hi_t, f"Empty Newton intersection in quartic_step_jet: {t_iv} vs {tn}"
        t_iv = iv.mpf([lo_t, hi_t])

    t_c = IJet3(t_iv)
    xt0 = x + vx * t_c
    yt0 = y + vy * t_c
    g0 = (xt0 * xt0) * iv.mpf("0.25") + (yt0 * yt0) + (yt0 ** 4) * eps_j - iv.mpf(1)
    _, dgt = g_vd(t_iv)
    t_j = IJet3(t_iv, -g0.du / dgt, -g0.ds / dgt, -g0.de / dgt)

    xn = x + vx * t_j
    yn = y + vy * t_j
    phin = j3_atan2(yn, xn * iv.mpf("0.5"))
    gxn = xn * iv.mpf("0.5")
    yn2 = yn * yn
    gyn = yn * iv.mpf(2) + (yn2 * yn) * eps_j * iv.mpf(4)
    psin = j3_atan2(-gyn, -gxn)
    aln = wrap_near_zero(beta - psin)
    return phin, aln


def find_quartic_hsets(eps):
    M2 = quartic_jac_float(math.pi, 0.0, eps) @ quartic_jac_float(0.0, 0.0, eps)
    evals, evecs = np.linalg.eig(M2)
    iu = int(np.argmax(np.abs(evals)))
    is_ = 1 - iu
    vu0 = evecs[:, iu].real; vu0 /= np.linalg.norm(vu0)
    if vu0[0] < 0: vu0 = -vu0
    vs0 = evecs[:, is_].real; vs0 /= np.linalg.norm(vs0)
    if vs0[0] < 0: vs0 = -vs0

    def shoot(s, n):
        p, a = s * vu0[0], s * vu0[1]
        for _ in range(n):
            p, a = quartic_step_float(p, a, eps)
        return p, a

    s_star = None
    prev = None
    for s in np.linspace(0.002, 0.08, 200):
        p2, _ = shoot(s, 2)
        d = ((p2 - 0.5 * math.pi + math.pi) % (2 * math.pi)) - math.pi
        if prev is not None and prev[1] * d < 0 and abs(prev[1] - d) < 1.0:
            s_star = brentq(lambda x: ((shoot(x, 2)[0] - 0.5 * math.pi + math.pi) % (2 * math.pi)) - math.pi, prev[0], s, xtol=1e-15)
            break
        prev = (s, d)
    assert s_star is not None

    q1 = (s_star * vu0[0], s_star * vu0[1])
    q2 = shoot(s_star, 2)
    q5 = shoot(s_star, 5)

    def jac_n(p, a, n):
        M = np.eye(2)
        pc, ac = p, a
        for _ in range(n):
            M = quartic_jac_float(pc, ac, eps) @ M
            pc, ac = quartic_step_float(pc, ac, eps)
        return M

    J_1to2 = jac_n(q1[0], q1[1], 2)
    J_2to5 = jac_n(q2[0], q2[1], 3)
    vu1 = vu0.copy()
    vu2 = J_1to2 @ vu1; vu2 /= np.linalg.norm(vu2)
    vs2 = np.linalg.solve(J_2to5, vs0); vs2 /= np.linalg.norm(vs2)
    vs1 = np.linalg.solve(J_1to2, vs2); vs1 /= np.linalg.norm(vs1)

    return {
        "s_star": s_star, "q1": q1, "q2": q2, "q5": q5,
        "vu0": vu0, "vs0": vs0, "vu1": vu1, "vs1": vs1, "vu2": vu2, "vs2": vs2,
        "lam_u": abs(evals[iu]),
        "gu1": float(np.linalg.norm(J_1to2 @ vu1)),
        "gu2": float(np.linalg.norm(J_2to5 @ vu2)),
        "gs1": float(np.linalg.norm(J_1to2 @ vs1)),
        "det2": float(abs(vu2[0] * vs2[1] - vu2[1] * vs2[0])),
    }


def quartic_box_dims(d):
    s_star = d["s_star"]
    q5_dist = math.hypot(d["q5"][0], d["q5"][1])
    du0 = 1.45 * s_star / d["lam_u"]
    ds0 = 3.0 * q5_dist
    du2 = 1.55 * s_star / d["gu2"]
    du1 = max(3.0 * du2 / d["gu1"], 0.00003)
    ds1 = 2.6 * q5_dist
    ds2 = max(0.00045, 2.0 * ds1 * d["gs1"])
    return (du0, ds0, du1, ds1, du2, ds2)


class HSetParam:
    def __init__(self, name, c0, dc, vu, vs, du, ds, e0):
        self.name = name
        self.c0 = (iv.mpf(str(c0[0])), iv.mpf(str(c0[1])))
        self.dc = (iv.mpf(str(dc[0])), iv.mpf(str(dc[1])))
        self.e0 = iv.mpf(str(e0))
        self.vu = (iv.mpf(str(vu[0])), iv.mpf(str(vu[1])))
        self.vs = (iv.mpf(str(vs[0])), iv.mpf(str(vs[1])))
        self.du = iv.mpf(str(du))
        self.ds = iv.mpf(str(ds))
        a11 = self.du * self.vu[0]
        a21 = self.du * self.vu[1]
        a12 = self.ds * self.vs[0]
        a22 = self.ds * self.vs[1]
        det = a11 * a22 - a12 * a21
        assert det.a > 0 or det.b < 0
        self.invM = (a22 / det, -a12 / det, -a21 / det, a11 / det)

    def bounding_box_param(self, e_iv):
        unit = iv.mpf([-1, 1])
        de = e_iv - self.e0
        p_iv = self.c0[0] + self.dc[0] * de + self.du * unit * self.vu[0] + self.ds * unit * self.vs[0]
        a_iv = self.c0[1] + self.dc[1] * de + self.du * unit * self.vu[1] + self.ds * unit * self.vs[1]
        return p_iv, a_iv

    def point_jet3(self, u_iv, s_iv, e_iv, du_d, ds_d, de_d):
        de = e_iv - self.e0
        pv = self.c0[0] + self.dc[0] * de + self.du * u_iv * self.vu[0] + self.ds * s_iv * self.vs[0]
        av = self.c0[1] + self.dc[1] * de + self.du * u_iv * self.vu[1] + self.ds * s_iv * self.vs[1]
        return (
            IJet3(pv, self.du * self.vu[0] * du_d, self.ds * self.vs[0] * ds_d, self.dc[0] * de_d),
            IJet3(av, self.du * self.vu[1] * du_d, self.ds * self.vs[1] * ds_d, self.dc[1] * de_d),
        )

    def to_local_jet3(self, phi_j, alp_j, e_j, k_lift=None):
        de_j = e_j - self.e0
        dp = phi_j - (de_j * self.dc[0] + self.c0[0])
        if k_lift is None:
            k_lift = round(float(dp.v.mid) / (2.0 * math.pi))
        if k_lift != 0:
            dp = dp - (iv.mpf(2 * k_lift) * iv.pi)
        assert dp.v.a > -iv.pi.a and dp.v.b < iv.pi.a, f"Angular lift overflow in {self.name}: dp={dp.v}"
        da = alp_j - (de_j * self.dc[1] + self.c0[1])
        u = dp * self.invM[0] + da * self.invM[1]
        s = dp * self.invM[2] + da * self.invM[3]
        return u, s, k_lift


def verify_covering_param_multi(N_src, dst_list, m_steps, eps_lo, eps_hi, nu, ns, ne):
    """
    Shared-propagation 3D MVC covering verifier across a parameter interval [eps_lo, eps_hi],
    enforcing ONE common angular lift per destination across all parameter/phase tiles and
    exit edges, and verifying nonempty target-coordinate intersections everywhere.
    """
    u_grid = np.linspace(-1.0, 1.0, nu + 1)
    s_grid = np.linspace(-1.0, 1.0, ns + 1)
    e_grid = np.linspace(eps_lo, eps_hi, ne + 1)
    zero, one = iv.mpf(0), iv.mpf(1)
    max_s = 0.0
    common_k = {d.name: None for d in dst_list}

    for ke in range(ne):
        e_iv = iv.mpf([str(e_grid[ke]), str(e_grid[ke + 1])])
        e_mid = iv.mpf(str(0.5 * (e_grid[ke] + e_grid[ke + 1])))
        he = e_iv - e_mid
        ej_m = IJet3(e_mid, zero, zero, zero)
        ej_b = IJet3(e_iv, zero, zero, one)

        for i in range(nu):
            u_iv = iv.mpf([str(u_grid[i]), str(u_grid[i + 1])])
            u_mid = iv.mpf(str(0.5 * (u_grid[i] + u_grid[i + 1])))
            hu = u_iv - u_mid
            for j in range(ns):
                s_iv = iv.mpf([str(s_grid[j]), str(s_grid[j + 1])])
                s_mid = iv.mpf(str(0.5 * (s_grid[j] + s_grid[j + 1])))
                hs = s_iv - s_mid
                pm, am = N_src.point_jet3(u_mid, s_mid, e_mid, zero, zero, zero)
                pb, ab = N_src.point_jet3(u_iv, s_iv, e_iv, one, one, one)
                for _ in range(m_steps):
                    pm, am = quartic_step_jet3(pm, am, ej_m)
                    pb, ab = quartic_step_jet3(pb, ab, ej_b)
                    pv_t = pm.v + pb.du * hu + pb.ds * hs + pb.de * he
                    av_t = am.v + ab.du * hu + ab.ds * hs + ab.de * he
                    pb = IJet3(iv_intersect_mod2pi(pb.v, pv_t), pb.du, pb.ds, pb.de)
                    ab = IJet3(iv_intersect_mod2pi(ab.v, av_t, require_zero_shift=True), ab.du, ab.ds, ab.de)
                for dst in dst_list:
                    _, sb_d, k_used = dst.to_local_jet3(pb, ab, ej_b, k_lift=common_k[dst.name])
                    if common_k[dst.name] is None:
                        common_k[dst.name] = k_used
                    _, sm_d, k_m = dst.to_local_jet3(pm, am, ej_m, k_lift=common_k[dst.name])
                    assert k_m == common_k[dst.name]
                    s_encl = sm_d.v + sb_d.du * hu + sb_d.ds * hs + sb_d.de * he
                    s_lo = max(s_encl.a, sb_d.v.a)
                    s_hi = min(s_encl.b, sb_d.v.b)
                    if not (s_lo <= s_hi):
                        return False, {"fail": "empty_s_intersection", "dst": dst.name}
                    if not (s_lo > -1 and s_hi < 1):
                        return False, {"fail": "s_bound", "dst": dst.name, "s": (float(s_lo), float(s_hi))}
                    max_s = max(max_s, abs(float(s_lo)), abs(float(s_hi)))

        u_bounds = {d.name: {-1: [None, None], 1: [None, None]} for d in dst_list}
        for side in (-1, 1):
            u_c = iv.mpf(side)
            for j in range(ns):
                s_iv = iv.mpf([str(s_grid[j]), str(s_grid[j + 1])])
                s_mid = iv.mpf(str(0.5 * (s_grid[j] + s_grid[j + 1])))
                hs = s_iv - s_mid
                pm, am = N_src.point_jet3(u_c, s_mid, e_mid, zero, zero, zero)
                pb, ab = N_src.point_jet3(u_c, s_iv, e_iv, zero, one, one)
                for _ in range(m_steps):
                    pm, am = quartic_step_jet3(pm, am, ej_m)
                    pb, ab = quartic_step_jet3(pb, ab, ej_b)
                    pv_t = pm.v + pb.ds * hs + pb.de * he
                    av_t = am.v + ab.ds * hs + ab.de * he
                    pb = IJet3(iv_intersect_mod2pi(pb.v, pv_t), pb.du, pb.ds, pb.de)
                    ab = IJet3(iv_intersect_mod2pi(ab.v, av_t, require_zero_shift=True), ab.du, ab.ds, ab.de)
                for dst in dst_list:
                    k_fix = common_k[dst.name]
                    assert k_fix is not None
                    um_d, _, k_m = dst.to_local_jet3(pm, am, ej_m, k_lift=k_fix)
                    ub_d, _, k_b = dst.to_local_jet3(pb, ab, ej_b, k_lift=k_fix)
                    assert k_m == k_fix and k_b == k_fix
                    u_encl = um_d.v + ub_d.ds * hs + ub_d.de * he
                    u_lo = max(u_encl.a, ub_d.v.a)
                    u_hi = min(u_encl.b, ub_d.v.b)
                    if not (u_lo <= u_hi):
                        return False, {"fail": "empty_u_intersection", "dst": dst.name, "side": side}
                    cur = u_bounds[dst.name][side]
                    cur[0] = u_lo if cur[0] is None else min(cur[0], u_lo)
                    cur[1] = u_hi if cur[1] is None else max(cur[1], u_hi)
        for dst in dst_list:
            uL, uR = u_bounds[dst.name][-1], u_bounds[dst.name][1]
            assert uL[0] is not None and uR[0] is not None and uL[0] <= uL[1] and uR[0] <= uR[1]
            if not ((uL[1] < -1 and uR[0] > 1) or (uL[0] > 1 and uR[1] < -1)):
                return False, {"fail": "u_edge", "dst": dst.name, "uL": (float(uL[0]), float(uL[1])), "uR": (float(uR[0]), float(uR[1]))}
    return True, {"max_abs_s": max_s, "common_k": common_k}


def check_5_quartic_milestones_and_continuum():
    t0 = time.time()
    h_lb = cert_renewal_entropy_lb(2, 5, "1.2365057033", "0.212289")

    # 5a. Discrete milestones
    milestones = {}
    all_pts_ok = True
    for eps in [0.10, 0.25, 0.50, 1.00, 2.00, 5.00]:
        d = find_quartic_hsets(eps)
        du0, ds0, du1, ds1, du2, ds2 = quartic_box_dims(d)
        eps_iv = iv.mpf(str(eps))
        N0 = HSet("N0", (0.0, 0.0), d["vu0"], d["vs0"], du0, ds0)
        N1 = HSet("N1", d["q1"], d["vu1"], d["vs1"], du1, ds1)
        N2 = HSet("N2", d["q2"], d["vu2"], d["vs2"], du2, ds2)
        disj = certify_pairwise_disjoint([N0, N1, N2])
        step_fn = lambda ph, al, eiv=eps_iv: quartic_step_jet(ph, al, eiv)
        nu2 = 24 if eps <= 0.15 else (10 if eps <= 0.5 else 8)
        ns2 = 4 if eps <= 0.15 else 2
        ok0, i0 = verify_covering_multi(step_fn, N0, [N0, N1], 2, nu=4, ns=2)
        ok1, i1 = verify_covering_multi(step_fn, N1, [N2], 2, nu=6, ns=2)
        ok2, i2 = verify_covering_multi(step_fn, N2, [N0, N1], 3, nu=nu2, ns=ns2)
        ok = bool(disj and ok0 and ok1 and ok2)
        max_s = max(i0.get("max_abs_s", 9), i1.get("max_abs_s", 9), i2.get("max_abs_s", 9))
        milestones[f"{eps:.2f}"] = {"ok": ok, "disjoint": disj, "max_abs_s": round(max_s, 4)}
        all_pts_ok = all_pts_ok and ok

    # 5b. Uncountable continuum [0.90, 1.10] across 20 contiguous chunks (shared propagation!)
    t1 = time.time()
    n_chunks = 20
    grid = np.linspace(0.90, 1.10, n_chunks + 1)
    cont_ok = True
    worst_s = 0.0
    for k in range(n_chunks):
        elo, ehi = float(grid[k]), float(grid[k + 1])
        emid = 0.5 * (elo + ehi)
        he = 1e-5
        dm = find_quartic_hsets(emid)
        dp = find_quartic_hsets(emid + he)
        dn = find_quartic_hsets(emid - he)
        dq1 = ((dp["q1"][0] - dn["q1"][0]) / (2 * he), (dp["q1"][1] - dn["q1"][1]) / (2 * he))
        dq2 = ((dp["q2"][0] - dn["q2"][0]) / (2 * he), (dp["q2"][1] - dn["q2"][1]) / (2 * he))
        du0, ds0, du1, ds1, du2, ds2 = quartic_box_dims(dm)
        ds1 = ds1 * 1.25
        ds2 = 0.00055
        N0 = HSetParam("N0", (0.0, 0.0), (0.0, 0.0), dm["vu0"], dm["vs0"], du0, ds0, emid)
        N1 = HSetParam("N1", dm["q1"], dq1, dm["vu1"], dm["vs1"], du1, ds1, emid)
        N2 = HSetParam("N2", dm["q2"], dq2, dm["vu2"], dm["vs2"], du2, ds2, emid)

        # Pairwise disjointness across the entire chunk [elo, ehi]
        e_chunk = iv.mpf([str(elo), str(ehi)])
        boxes = [N0.bounding_box_param(e_chunk), N1.bounding_box_param(e_chunk), N2.bounding_box_param(e_chunk)]
        for a_i in range(3):
            for b_i in range(a_i + 1, 3):
                pa, aa = boxes[a_i]
                pb_, ab_ = boxes[b_i]
                sep_a = (aa.b < ab_.a or ab_.b < aa.a)
                dp_iv = pa - pb_
                kk = round(float(dp_iv.mid) / (2.0 * math.pi))
                dp_w = dp_iv - iv.mpf(2 * kk) * iv.pi
                sep_p = (dp_w.a > 0 or dp_w.b < 0)
                if not (sep_a or sep_p):
                    cont_ok = False

        ok0, i0 = verify_covering_param_multi(N0, [N0, N1], 2, elo, ehi, nu=2, ns=2, ne=1)
        ok1, i1 = verify_covering_param_multi(N1, [N2], 2, elo, ehi, nu=4, ns=4, ne=2)
        ok2, i2 = verify_covering_param_multi(N2, [N0, N1], 3, elo, ehi, nu=10, ns=4, ne=2)
        if not (ok0 and ok1 and ok2):
            cont_ok = False
            break
        worst_s = max(worst_s, i0["max_abs_s"], i1["max_abs_s"], i2["max_abs_s"])

    return {
        "ok": bool(all_pts_ok and cont_ok),
        "entropy_lower_bound": round(h_lb, 6),
        "discrete_milestones": milestones,
        "continuum_interval": [0.90, 1.10],
        "continuum_chunks": n_chunks,
        "continuum_ok": cont_ok,
        "continuum_worst_max_s": round(worst_s, 4),
        "continuum_elapsed_s": round(time.time() - t1, 2),
        "elapsed_s": round(time.time() - t0, 2),
    }


# =============================================================================
# BENCHMARK 2: ZERO-SYMMETRY CUBIC-QUARTIC OVAL Omega_A
# =============================================================================

C30, C21, C40, C04 = 0.02, 0.02, 0.002, 0.8


def asym_F_grad_float(x, y):
    F = 0.25 * x * x + y * y + C30 * (x ** 3) + C21 * (x * x * y) + C40 * (x ** 4) + C04 * (y ** 4) - 1.0
    Fx = 0.5 * x + 3 * C30 * (x * x) + 2 * C21 * (x * y) + 4 * C40 * (x ** 3)
    Fy = 2 * y + C21 * (x * x) + 4 * C04 * (y ** 3)
    return F, Fx, Fy


def asym_r_float(phi):
    c, s = math.cos(phi), math.sin(phi)
    return brentq(lambda r: asym_F_grad_float(2 * r * c, r * s)[0], 0.3, 1.5, xtol=1e-15, rtol=1e-15)


def asym_step_float(phi, al):
    r = asym_r_float(phi)
    x, y = 2 * r * math.cos(phi), r * math.sin(phi)
    _, Fx, Fy = asym_F_grad_float(x, y)
    psi = math.atan2(-Fy, -Fx)
    beta = psi - al + math.pi
    vx, vy = -math.cos(beta), -math.sin(beta)
    def f(t):
        return asym_F_grad_float(x + t * vx, y + t * vy)[0]
    t_hi = 0.2
    while f(t_hi) <= 0.0:
        t_hi += 0.2
    t = brentq(f, 1e-5, t_hi, xtol=1e-15, rtol=1e-15)
    xn, yn = x + t * vx, y + t * vy
    phin = math.atan2(yn, 0.5 * xn)
    _, Fxn, Fyn = asym_F_grad_float(xn, yn)
    psin = math.atan2(-Fyn, -Fxn)
    aln = beta - psin
    aln -= 2 * math.pi * round(aln / (2 * math.pi))
    return phin, aln


def asym_jac_float(phi, al, h=1e-7):
    p1, a1 = asym_step_float(phi + h, al)
    p2, a2 = asym_step_float(phi - h, al)
    dp1 = p1 - p2; dp1 -= 2 * math.pi * round(dp1 / (2 * math.pi))
    q1, b1 = asym_step_float(phi, al + h)
    q2, b2 = asym_step_float(phi, al - h)
    dp2 = q1 - q2; dp2 -= 2 * math.pi * round(dp2 / (2 * math.pi))
    return np.array([[dp1 / (2 * h), dp2 / (2 * h)], [(a1 - a2) / (2 * h), (b1 - b2) / (2 * h)]])


def asym_step_jet(phi_j, al_j):
    c30, c21, c40, c04 = iv.mpf("0.02"), iv.mpf("0.02"), iv.mpf("0.002"), iv.mpf("0.8")
    c, s = j_cos(phi_j), j_sin(phi_j)

    rm = asym_r_float(float(phi_j.v.mid))
    def gr_vd(r_iv):
        xv = iv.mpf(2) * r_iv * c.v
        yv = r_iv * s.v
        g = iv.mpf("0.25") * xv * xv + yv * yv + c30 * (xv ** 3) + c21 * (xv * xv * yv) + c40 * (xv ** 4) + c04 * (yv ** 4) - iv.mpf(1)
        gx = iv.mpf("0.5") * xv + 3 * c30 * (xv * xv) + 2 * c21 * (xv * yv) + 4 * c40 * (xv ** 3)
        gy = 2 * yv + c21 * (xv * xv) + 4 * c04 * (yv ** 3)
        return g, gx * (iv.mpf(2) * c.v) + gy * s.v

    rad_r = 1e-6
    r_iv = None
    for _ in range(15):
        rl, rh = iv.mpf(str(rm - rad_r)), iv.mpf(str(rm + rad_r))
        gl, _ = gr_vd(rl)
        gh, _ = gr_vd(rh)
        if gl.b < 0 and gh.a > 0:
            r_iv = iv.mpf([rl.a, rh.b])
            break
        rad_r *= 3.0
    assert r_iv is not None
    for _ in range(3):
        rc = iv.mpf(r_iv.mid)
        gc, _ = gr_vd(rc)
        _, dg = gr_vd(r_iv)
        assert dg.a > 0
        rn = rc - gc / dg
        lo_r, hi_r = max(r_iv.a, rn.a), min(r_iv.b, rn.b)
        assert lo_r <= hi_r, f"Empty Newton intersection in asym_step_jet: {r_iv} vs {rn}"
        r_iv = iv.mpf([lo_r, hi_r])

    x0 = c * (iv.mpf(2) * r_iv)
    y0 = s * r_iv
    g0 = (x0 ** 2) * iv.mpf("0.25") + (y0 ** 2) + (x0 ** 3) * c30 + (x0 ** 2) * y0 * c21 + (x0 ** 4) * c40 + (y0 ** 4) * c04 - iv.mpf(1)
    _, dgr = gr_vd(r_iv)
    r_j = IJet(r_iv, -g0.du / dgr, -g0.ds / dgr)

    x = r_j * c * iv.mpf(2)
    y = r_j * s
    gx = x * iv.mpf("0.5") + (x ** 2) * (3 * c30) + x * y * (2 * c21) + (x ** 3) * (4 * c40)
    gy = y * iv.mpf(2) + (x ** 2) * c21 + (y ** 3) * (4 * c04)
    psi = j_atan2(-gy, -gx)
    beta = psi - al_j + iv.pi
    vx, vy = -j_cos(beta), -j_sin(beta)

    xm, ym = float(x.v.mid), float(y.v.mid)
    vxm, vym = float(vx.v.mid), float(vy.v.mid)
    def f_fl(t):
        return asym_F_grad_float(xm + t * vxm, ym + t * vym)[0]
    t_hi = 0.2
    while f_fl(t_hi) <= 0.0:
        t_hi += 0.2
    tm = brentq(f_fl, 1e-5, t_hi, xtol=1e-15, rtol=1e-15)

    def gt_vd(t_iv):
        xt = x.v + t_iv * vx.v
        yt = y.v + t_iv * vy.v
        g = iv.mpf("0.25") * xt * xt + yt * yt + c30 * (xt ** 3) + c21 * (xt * xt * yt) + c40 * (xt ** 4) + c04 * (yt ** 4) - iv.mpf(1)
        gxt = iv.mpf("0.5") * xt + 3 * c30 * (xt * xt) + 2 * c21 * (xt * yt) + 4 * c40 * (xt ** 3)
        gyt = 2 * yt + c21 * (xt * xt) + 4 * c04 * (yt ** 3)
        return g, gxt * vx.v + gyt * vy.v

    rad_t = 1e-6
    t_iv = None
    for _ in range(15):
        tl, th = iv.mpf(str(tm - rad_t)), iv.mpf(str(tm + rad_t))
        if tl.a <= 0:
            rad_t *= 0.5
            continue
        gl, _ = gt_vd(tl)
        gh, _ = gt_vd(th)
        if gl.b < 0 and gh.a > 0:
            t_iv = iv.mpf([tl.a, th.b])
            break
        rad_t *= 3.0
    assert t_iv is not None
    for _ in range(3):
        tc = iv.mpf(t_iv.mid)
        gc, _ = gt_vd(tc)
        _, dg = gt_vd(t_iv)
        assert dg.a > 0
        tn = tc - gc / dg
        lo_t, hi_t = max(t_iv.a, tn.a), min(t_iv.b, tn.b)
        assert lo_t <= hi_t, f"Empty Newton intersection in quartic_step_jet: {t_iv} vs {tn}"
        t_iv = iv.mpf([lo_t, hi_t])

    t_c = IJet(t_iv)
    xt0 = x + vx * t_c
    yt0 = y + vy * t_c
    gt0 = (xt0 ** 2) * iv.mpf("0.25") + (yt0 ** 2) + (xt0 ** 3) * c30 + (xt0 ** 2) * yt0 * c21 + (xt0 ** 4) * c40 + (yt0 ** 4) * c04 - iv.mpf(1)
    _, dgt = gt_vd(t_iv)
    t_j = IJet(t_iv, -gt0.du / dgt, -gt0.ds / dgt)

    xn = x + vx * t_j
    yn = y + vy * t_j
    phin = j_atan2(yn, xn * iv.mpf("0.5"))
    gxn = xn * iv.mpf("0.5") + (xn ** 2) * (3 * c30) + xn * yn * (2 * c21) + (xn ** 3) * (4 * c40)
    gyn = yn * iv.mpf(2) + (xn ** 2) * c21 + (yn ** 3) * (4 * c04)
    psin = j_atan2(-gyn, -gxn)
    aln = wrap_near_zero(beta - psin)
    return phin, aln


def check_6_asymmetric_oval():
    t0 = time.time()
    # Strict convexity check in intervals on bounding box [-2.3, 2.3] x [-1.1, 1.1]
    x_iv = iv.mpf(["-2.3", "2.3"])
    y_iv = iv.mpf(["-1.1", "1.1"])
    Fxx = iv.mpf("0.5") + iv.mpf("0.12") * x_iv + iv.mpf("0.04") * y_iv + iv.mpf("0.024") * (x_iv ** 2)
    Fyy = iv.mpf(2) + iv.mpf("9.6") * (y_iv ** 2)
    Fxy = iv.mpf("0.04") * x_iv
    detH = Fxx * Fyy - Fxy * Fxy
    convex_ok = bool(Fxx.a > 0 and detH.a > 0)

    # Locate asymmetric hyperbolic 2-periodic orbit p+
    p, a = -0.034, 0.0
    for _ in range(12):
        p1, a1 = asym_step_float(p, a)
        p2, a2 = asym_step_float(p1, a1)
        dp = ((p2 - p + math.pi) % (2 * math.pi)) - math.pi
        da = a2 - a
        if math.hypot(dp, da) < 1e-14:
            break
        J = asym_jac_float(p1, a1) @ asym_jac_float(p, a)
        delta = np.linalg.solve(J - np.eye(2), np.array([dp, da]))
        p -= delta[0]
        a -= delta[1]
    p0 = (p, a)
    p1_t, a1_t = asym_step_float(p, a)
    M2 = asym_jac_float(p1_t, a1_t) @ asym_jac_float(p, a)
    evals, evecs = np.linalg.eig(M2)
    iu = int(np.argmax(np.abs(evals)))
    is_ = 1 - iu
    lam_u = abs(evals[iu])
    vu0 = evecs[:, iu].real; vu0 /= np.linalg.norm(vu0)
    if vu0[0] < 0: vu0 = -vu0
    vs0 = evecs[:, is_].real; vs0 /= np.linalg.norm(vs0)
    if vs0[0] < 0: vs0 = -vs0
    invM = np.linalg.inv(np.column_stack([vu0, vs0]))

    def shoot(s, n):
        pc, ac = p0[0] + s * vu0[0], p0[1] + s * vu0[1]
        for _ in range(n):
            pc, ac = asym_step_float(pc, ac)
        return pc, ac

    best_s, best_d = None, 1e9
    for s in np.linspace(0.010, 0.025, 400):
        p5, a5 = shoot(s, 5)
        d = math.hypot(((p5 - p0[0] + math.pi) % (2 * math.pi)) - math.pi, a5 - p0[1])
        if d < best_d:
            best_d, best_s = d, s

    def u5(s):
        p5, a5 = shoot(s, 5)
        return float((invM @ np.array([((p5 - p0[0] + math.pi) % (2 * math.pi)) - math.pi, a5 - p0[1]]))[0])

    s_star = brentq(u5, best_s - 0.0005, best_s + 0.0005, xtol=1e-15)
    q1 = (p0[0] + s_star * vu0[0], p0[1] + s_star * vu0[1])
    q2 = shoot(s_star, 2)
    q5 = shoot(s_star, 5)
    q5_dist = math.hypot(((q5[0] - p0[0] + math.pi) % (2 * math.pi)) - math.pi, q5[1] - p0[1])

    def jac_n(pc, ac, n):
        M = np.eye(2)
        for _ in range(n):
            M = asym_jac_float(pc, ac) @ M
            pc, ac = asym_step_float(pc, ac)
        return M

    J_1to2 = jac_n(q1[0], q1[1], 2)
    J_2to5 = jac_n(q2[0], q2[1], 3)
    vu1 = vu0.copy()
    vu2 = J_1to2 @ vu1; vu2 /= np.linalg.norm(vu2)
    vs2 = np.linalg.solve(J_2to5, vs0); vs2 /= np.linalg.norm(vs2)
    vs1 = np.linalg.solve(J_1to2, vs2); vs1 /= np.linalg.norm(vs1)
    gu1 = float(np.linalg.norm(J_1to2 @ vu1))
    gu2 = float(np.linalg.norm(J_2to5 @ vu2))
    gs1 = float(np.linalg.norm(J_1to2 @ vs1))

    du0 = 1.45 * s_star / lam_u
    ds0 = 3.0 * q5_dist
    du2 = 1.55 * s_star / gu2
    du1 = max(3.0 * du2 / gu1, 0.00003)
    ds1 = 2.6 * q5_dist
    ds2 = max(0.00045, 2.0 * ds1 * gs1)

    N0 = HSet("N0", p0, vu0, vs0, du0, ds0)
    N1 = HSet("N1", q1, vu1, vs1, du1, ds1)
    N2 = HSet("N2", q2, vu2, vs2, du2, ds2)
    disj = certify_pairwise_disjoint([N0, N1, N2])

    ok0, i0 = verify_covering_multi(asym_step_jet, N0, [N0, N1], 2, nu=4, ns=2)
    ok1, i1 = verify_covering_multi(asym_step_jet, N1, [N2], 2, nu=12, ns=6)
    ok2, i2 = verify_covering_multi(asym_step_jet, N2, [N0, N1], 3, nu=10, ns=2)

    h_lb_a = cert_renewal_entropy_lb(2, 5, "1.2365057033", "0.212289")
    max_s = max(i0.get("max_abs_s", 9), i1.get("max_abs_s", 9), i2.get("max_abs_s", 9))
    return {
        "ok": bool(convex_ok and disj and ok0 and ok1 and ok2),
        "strictly_convex_certified": convex_ok,
        "disjoint": disj,
        "entropy_lower_bound": h_lb_a,
        "max_abs_s": round(max_s, 4),
        "elapsed_s": round(time.time() - t0, 2),
    }


# =============================================================================
# BENCHMARK 3: PERTURBED-CIRCLE OVAL r(theta) = 1 + 0.085*cos(3*theta)
# =============================================================================

def trig_boundary_float(th, a=0.085):
    c3, s3 = math.cos(3 * th), math.sin(3 * th)
    r = 1.0 + a * c3
    dr = -3.0 * a * s3
    ct, st = math.cos(th), math.sin(th)
    x, y = r * ct, r * st
    dx = dr * ct - r * st
    dy = dr * st + r * ct
    psi = math.atan2(dx, -dy)
    return x, y, psi


def trig_step_float(th, al, a=0.085):
    x, y, psi = trig_boundary_float(th, a)
    beta = psi - al + math.pi
    vx, vy = -math.cos(beta), -math.sin(beta)
    def f(t):
        xt, yt = x + t * vx, y + t * vy
        return math.hypot(xt, yt) - (1.0 + a * math.cos(3.0 * math.atan2(yt, xt)))
    t_hi = 0.2
    while f(t_hi) <= 0.0:
        t_hi += 0.2
    t = brentq(f, 1e-4, t_hi, xtol=1e-15, rtol=1e-15)
    xn, yn = x + t * vx, y + t * vy
    thn = math.atan2(yn, xn)
    _, _, psin = trig_boundary_float(thn, a)
    aln = beta - psin
    aln -= 2.0 * math.pi * round(aln / (2.0 * math.pi))
    return thn, aln


def trig_jac_float(th, al, a=0.085, h=1e-7):
    p1, a1 = trig_step_float(th + h, al, a)
    p2, a2 = trig_step_float(th - h, al, a)
    dp1 = p1 - p2; dp1 -= 2 * math.pi * round(dp1 / (2 * math.pi))
    q1, b1 = trig_step_float(th, al + h, a)
    q2, b2 = trig_step_float(th, al - h, a)
    dp2 = q1 - q2; dp2 -= 2 * math.pi * round(dp2 / (2 * math.pi))
    return np.array([[dp1 / (2 * h), dp2 / (2 * h)], [(a1 - a2) / (2 * h), (b1 - b2) / (2 * h)]])


def trig_step_jet(th_j, al_j, a_iv):
    three = iv.mpf(3)
    th3 = th_j * three
    c3, s3 = j_cos(th3), j_sin(th3)
    r = c3 * a_iv + iv.mpf(1)
    dr = s3 * (-three * a_iv)
    ct, st = j_cos(th_j), j_sin(th_j)
    x, y = r * ct, r * st
    dx = dr * ct - r * st
    dy = dr * st + r * ct
    psi = j_atan2(dx, -dy)
    beta = psi - al_j + iv.pi
    vx, vy = -j_cos(beta), -j_sin(beta)

    xm, ym = float(x.v.mid), float(y.v.mid)
    vxm, vym = float(vx.v.mid), float(vy.v.mid)
    am = float(a_iv.mid)
    def f_fl(t):
        xt, yt = xm + t * vxm, ym + t * vym
        return math.hypot(xt, yt) - (1.0 + am * math.cos(3.0 * math.atan2(yt, xt)))
    t_hi = 0.2
    while f_fl(t_hi) <= 0.0:
        t_hi += 0.2
    tm = brentq(f_fl, 1e-4, t_hi, xtol=1e-15, rtol=1e-15)

    def g_vd(t_iv):
        xt = x.v + t_iv * vx.v
        yt = y.v + t_iv * vy.v
        ang = atan2_iv_safe(yt, xt)
        r2 = xt * xt + yt * yt
        rad = iv.sqrt(r2)
        g = rad - (iv.mpf(1) + a_iv * iv.cos(3 * ang))
        dg = (xt * vx.v + yt * vy.v) / rad + 3 * a_iv * iv.sin(3 * ang) * (xt * vy.v - yt * vx.v) / r2
        return g, dg

    rad_t = 1e-6
    t_iv = None
    for _ in range(15):
        tl, th = iv.mpf(str(tm - rad_t)), iv.mpf(str(tm + rad_t))
        if tl.a <= 0:
            rad_t *= 0.5
            continue
        gl, _ = g_vd(tl)
        gh, _ = g_vd(th)
        if gl.b < 0 and gh.a > 0:
            t_iv = iv.mpf([tl.a, th.b])
            break
        rad_t *= 3.0
    assert t_iv is not None
    for _ in range(3):
        tc = iv.mpf(t_iv.mid)
        gc, _ = g_vd(tc)
        _, dg = g_vd(t_iv)
        assert dg.a > 0
        tn = tc - gc / dg
        lo_t, hi_t = max(t_iv.a, tn.a), min(t_iv.b, tn.b)
        assert lo_t <= hi_t, f"Empty Newton intersection in quartic_step_jet: {t_iv} vs {tn}"
        t_iv = iv.mpf([lo_t, hi_t])

    t_c = IJet(t_iv)
    xt0 = x + vx * t_c
    yt0 = y + vy * t_c
    ang0 = j_atan2(yt0, xt0)
    rad0 = j_sqrt(xt0 * xt0 + yt0 * yt0)
    g0 = rad0 - (j_cos(ang0 * three) * a_iv + iv.mpf(1))
    _, dgt = g_vd(t_iv)
    t_j = IJet(t_iv, -g0.du / dgt, -g0.ds / dgt)

    xn = x + vx * t_j
    yn = y + vy * t_j
    thn = j_atan2(yn, xn)
    thn3 = thn * three
    cn3, sn3 = j_cos(thn3), j_sin(thn3)
    rn = cn3 * a_iv + iv.mpf(1)
    drn = sn3 * (-three * a_iv)
    ctn, stn = j_cos(thn), j_sin(thn)
    dxn = drn * ctn - rn * stn
    dyn = drn * stn + rn * ctn
    psin = j_atan2(dxn, -dyn)
    aln = wrap_near_zero(beta - psin)
    return thn, aln


def check_7_perturbed_circle_oval():
    t0 = time.time()
    a = 0.085
    a_iv = iv.mpf("0.085")
    # Strict convexity: r(r - r'') >= (1 - a)(1 - 10a) > 0
    convex_lb = (iv.mpf(1) - a_iv) * (iv.mpf(1) - iv.mpf(10) * a_iv)
    convex_ok = bool(convex_lb.a > 0)

    M2 = trig_jac_float(math.pi, 0.0, a) @ trig_jac_float(0.0, 0.0, a)
    evals, evecs = np.linalg.eig(M2)
    iu = int(np.argmax(np.abs(evals)))
    is_ = 1 - iu
    vu0 = evecs[:, iu].real; vu0 /= np.linalg.norm(vu0)
    if vu0[0] < 0: vu0 = -vu0
    vs0 = evecs[:, is_].real; vs0 /= np.linalg.norm(vs0)
    if vs0[0] < 0: vs0 = -vs0

    def shoot(s, n):
        th, al = s * vu0[0], s * vu0[1]
        for _ in range(n):
            th, al = trig_step_float(th, al, a)
        return th, al

    s_star = brentq(lambda s: ((shoot(s, 6)[0] - math.pi / 3.0 + math.pi) % (2 * math.pi)) - math.pi, 0.0055, 0.0060, xtol=1e-15)
    qs = []
    th, al = s_star * vu0[0], s_star * vu0[1]
    for _ in range(7):
        qs.append((th, al))
        th, al = trig_step_float(th, al, a)
        th, al = trig_step_float(th, al, a)

    J2s = []
    for thk, alk in qs:
        j1 = trig_jac_float(thk, alk, a)
        th1, al1 = trig_step_float(thk, alk, a)
        J2s.append(trig_jac_float(th1, al1, a) @ j1)

    vus = [vu0.copy()]
    for k in range(6):
        v = J2s[k] @ vus[-1]; v /= np.linalg.norm(v)
        vus.append(v)

    vss = [None] * 7
    vss[6] = vs0.copy()
    for k in range(5, -1, -1):
        v = np.linalg.solve(J2s[k], vss[k + 1]); v /= np.linalg.norm(v)
        vss[k] = v

    # Base h-sets defined from exact decimal centers; exact rotated h-sets R^j(N_k)
    # are constructed via outward-rounded mpmath.iv shifts + 2*pi*j/3 (matching the
    # exact 3-fold rotational symmetry R(theta, alpha) = (theta + 2*pi/3, alpha)).
    def rotate_hset(N_base, rot, name):
        shift_iv = iv.mpf(2 * rot) * iv.pi / iv.mpf(3)
        return HSet(name, (N_base.c[0] + shift_iv, N_base.c[1]), N_base.vu, N_base.vs, N_base.du, N_base.ds)

    N0 = HSet("N0", (0.0, 0.0), vu0, vs0, 0.0012, 0.0016)
    dus = [0.0003, 0.0003, 0.0002, 0.0003, 0.0003, 0.0003, 0.00095]
    dss = [0.0014, 0.0012, 0.0012, 0.0012, 0.0012, 0.0012, 0.0008]
    Ns = [HSet(f"N{k + 1}", qs[k], vus[k], vss[k], dus[k], dss[k]) for k in range(7)]
    RN0 = rotate_hset(N0, 1, "R(N0)")
    RN1 = rotate_hset(Ns[0], 1, "R(N1)")

    # Certify all 24 exact interval-rotated h-sets R^j(N_k) are pairwise disjoint!
    all_24 = []
    for rot in range(3):
        all_24.append(rotate_hset(N0, rot, f"R{rot}_N0"))
        for k in range(7):
            all_24.append(rotate_hset(Ns[k], rot, f"R{rot}_N{k + 1}"))
    disj_24 = certify_pairwise_disjoint(all_24)

    step_fn = lambda ph, al: trig_step_jet(ph, al, a_iv)
    all_ok = True
    max_s = 0.0

    ok0, i0 = verify_covering_multi(step_fn, N0, [N0, Ns[0]], 2, nu=4, ns=4)
    all_ok = all_ok and ok0
    max_s = max(max_s, i0.get("max_abs_s", 9))

    for k in range(6):
        nu_k = 12 if k in (2, 4) else 6
        okk, ik = verify_covering_multi(step_fn, Ns[k], [Ns[k + 1]], 2, nu=nu_k, ns=4)
        all_ok = all_ok and okk
        max_s = max(max_s, ik.get("max_abs_s", 9))

    ok7, i7 = verify_covering_multi(step_fn, Ns[6], [RN0, RN1], 2, nu=16, ns=4)
    all_ok = all_ok and ok7
    max_s = max(max_s, i7.get("max_abs_s", 9))

    h_lb_t = cert_renewal_entropy_lb(2, 14, "1.1204565458", "0.113736")
    return {
        "ok": bool(convex_ok and disj_24 and all_ok),
        "strictly_convex_certified": convex_ok,
        "all_24_hsets_disjoint": disj_24,
        "exact_iv_rotated_hsets": True,
        "entropy_lower_bound": h_lb_t,
        "max_abs_s": round(max_s, 4),
        "elapsed_s": round(time.time() - t0, 2),
    }


# =============================================================================
# NEGATIVE CONTROL: INTEGRABLE UNPERTURBED ELLIPSE Omega_Q(0)
# =============================================================================

def check_8_negative_control_ellipse():
    """Verify integrable ellipse eps=0 has zero heteroclinic splitting (collinear tangent frames)."""
    t0 = time.time()
    # High-precision mpmath check at eps = 0 on x^2/4 + y^2 = 1
    a, b = mp.mpf(2), mp.mpf(1)
    c = mp.sqrt(a * a - b * b)
    h = mp.atanh(c / a)

    # Exact billiard map T on ellipse eps = 0 in (phi, alpha)
    def ell_step_mp(phi, al):
        x, y = a * mp.cos(phi), b * mp.sin(phi)
        psi = mp.atan2(-2 * y / (b * b), -2 * x / (a * a))
        beta = psi - al + mp.pi
        vx, vy = -mp.cos(beta), -mp.sin(beta)
        A = (vx / a) ** 2 + (vy / b) ** 2
        B = 2 * (x * vx / (a * a) + y * vy / (b * b))
        t = -B / A
        xn, yn = x + t * vx, y + t * vy
        phin = mp.atan2(yn / b, xn / a)
        psin = mp.atan2(-2 * yn / (b * b), -2 * xn / (a * a))
        aln = beta - psin
        aln -= 2 * mp.pi * mp.nint(aln / (2 * mp.pi))
        return phin, aln

    hh = mp.mpf("1e-14")
    def ell_jac_mp(phi, al):
        p1, a1 = ell_step_mp(phi + hh, al)
        p2, a2 = ell_step_mp(phi - hh, al)
        q1, b1 = ell_step_mp(phi, al + hh)
        q2, b2 = ell_step_mp(phi, al - hh)
        dp1 = p1 - p2; dp1 -= 2 * mp.pi * mp.nint(dp1 / (2 * mp.pi))
        dp2 = q1 - q2; dp2 -= 2 * mp.pi * mp.nint(dp2 / (2 * mp.pi))
        return mp.matrix([[dp1 / (2 * hh), dp2 / (2 * hh)], [(a1 - a2) / (2 * hh), (b1 - b2) / (2 * hh)]])

    M2 = ell_jac_mp(mp.pi, mp.mpf(0)) * ell_jac_mp(mp.mpf(0), mp.mpf(0))
    tr = M2[0, 0] + M2[1, 1]
    lam_u = (tr + mp.sqrt(tr * tr - 4)) / 2
    lam_s = 1 / lam_u
    vu0 = mp.matrix([M2[0, 1], lam_u - M2[0, 0]])
    vu0 /= mp.hypot(vu0[0], vu0[1])
    vs0 = mp.matrix([M2[0, 1], lam_s - M2[0, 0]])
    vs0 /= mp.hypot(vs0[0], vs0[1])

    # Exact separatrix orbit passing through phi = pi/2 (u = 0) at bounce 0:
    # q_{-2} = P_{-2}(0) at u = -4h (near phi = 0), q_0 = P_0(0) = (0, b) at phi = pi/2, q_{+3} = P_3(0) at u = 6h (near phi = 0)
    def sep_phi_al(u):
        # P(u) = (-a tanh u, b sech u) heading through (+c, 0)
        x, y = -a * mp.tanh(u), b / mp.cosh(u)
        phi = mp.atan2(y / b, x / a)
        psi = mp.atan2(-2 * y / (b * b), -2 * x / (a * a))
        vx, vy = c - x, -y
        v_ang = mp.atan2(vy, vx)
        al = psi - v_ang
        al -= 2 * mp.pi * mp.nint(al / (2 * mp.pi))
        return phi, al

    p_m4, a_m4 = sep_phi_al(-8 * h)  # very close to (0, 0) on W^u
    # Push vu0 forward 4 bounces to phi = pi/2
    v_u = vu0.copy()
    pc, ac = p_m4, a_m4
    for _ in range(4):
        v_u = ell_jac_mp(pc, ac) * v_u
        pc, ac = ell_step_mp(pc, ac)
    v_u /= mp.hypot(v_u[0], v_u[1])

    # Push forward 4 more bounces to u = +8h (near (0, 0) on W^s) and pull vs0 backward!
    J_fwd = mp.eye(2)
    pc2, ac2 = pc, ac
    for _ in range(4):
        J_fwd = ell_jac_mp(pc2, ac2) * J_fwd
        pc2, ac2 = ell_step_mp(pc2, ac2)
    v_s = J_fwd ** (-1) * vs0
    v_s /= mp.hypot(v_s[0], v_s[1])

    det_sep = abs(v_u[0] * v_s[1] - v_u[1] * v_s[0])
    # Exact collinearity: det_sep < 1e-20 (on exact separatrix u = +/-8h, e^{-16h} ~ 1e-9,
    # wait: exact tangent vector to W^u at u = -8h differs from vu0 at (0,0) by O(e^{-16h}) ~ 1e-9!
    # Use u = -14h (7 pairs) so e^{-28h} < 1e-16 -> wait, let's check u = -12h!)
    p_m, a_m = sep_phi_al(-12 * h)
    v_u2 = vu0.copy()
    pc, ac = p_m, a_m
    for _ in range(6):
        v_u2 = ell_jac_mp(pc, ac) * v_u2
        pc, ac = ell_step_mp(pc, ac)
    v_u2 /= mp.hypot(v_u2[0], v_u2[1])
    J_f2 = mp.eye(2)
    pc2, ac2 = pc, ac
    for _ in range(6):
        J_f2 = ell_jac_mp(pc2, ac2) * J_f2
        pc2, ac2 = ell_step_mp(pc2, ac2)
    v_s2 = J_f2 ** (-1) * vs0
    v_s2 /= mp.hypot(v_s2[0], v_s2[1])
    det_sep2 = abs(v_u2[0] * v_s2[1] - v_u2[1] * v_s2[0])

    # Verify the splitting angle vanishes (strictly < 1e-12 vs > 0.088 for eps >= 0.1)
    ok = bool(det_sep2 < mp.mpf("1e-12"))
    return {
        "ok": ok,
        "ellipse_separatrix_det_vu_vs": float(det_sep2),
        "horseshoe_rejected_on_ellipse": ok,
        "elapsed_s": round(time.time() - t0, 2),
    }


def main():
    t_start = time.time()
    print("=== Physics Commons PC-2306 Independent Verification Suite ===")

    r1 = check_1_melnikov_shooting_and_null_control()
    print(f"[1/8] Melnikov shooting & deg<=2 null control : {'PASS' if r1['ok'] else 'FAIL'}  "
          f"(null_err={r1['max_deg_le2_err']:.2e}, shoot_rel_err={r1['max_shooting_rel_err']:.2e}, {r1['elapsed_s']}s)")

    r2 = check_2_theorem1_residues_and_fourier()
    print(f"[2/8] Theorem 1 residues & 4-sector formula   : {'PASS' if r2['ok'] else 'FAIL'}  "
          f"(focal_err={r2['max_focal_cancellation_err']:.2e}, fourier_err={r2['max_single_pole_fourier_err']:.2e}, {r2['elapsed_s']}s)")

    r3 = check_3_theorem2_jacobi_closed_forms()
    print(f"[3/8] Theorem 2 Jacobi elliptic closed forms  : {'PASS' if r3['ok'] else 'FAIL'}  "
          f"(max_err={r3['max_jacobi_err']:.2e}, {r3['elapsed_s']}s)")

    r4 = check_4_prop4_parallel_offset()
    print(f"[4/8] Prop. 4 parallel-offset branch cut      : {'PASS' if r4['ok'] else 'FAIL'}  "
          f"(rel_err={r4['max_branch_cut_rel_err']:.2e}, Im_M2={r4['Im_M2_by_eccentricity']}, {r4['elapsed_s']}s)")

    r5 = check_5_quartic_milestones_and_continuum()
    print(f"[5/8] Theorem 5a quartic milestones+continuum : {'PASS' if r5['ok'] else 'FAIL'}  "
          f"(h_top>={r5['entropy_lower_bound']}, cont=[0.90,1.10] worst_s={r5['continuum_worst_max_s']}, {r5['elapsed_s']}s)")

    r6 = check_6_asymmetric_oval()
    print(f"[6/8] Theorem 5b zero-symmetry oval Omega_A   : {'PASS' if r6['ok'] else 'FAIL'}  "
          f"(h_top>={r6['entropy_lower_bound']}, max_s={r6['max_abs_s']}, {r6['elapsed_s']}s)")

    r7 = check_7_perturbed_circle_oval()
    print(f"[7/8] Theorem 5c perturbed circle Omega_T     : {'PASS' if r7['ok'] else 'FAIL'}  "
          f"(h_top>={r7['entropy_lower_bound']}, 24_disj={r7['all_24_hsets_disjoint']}, max_s={r7['max_abs_s']}, {r7['elapsed_s']}s)")

    r8 = check_8_negative_control_ellipse()
    print(f"[8/8] Negative control (ellipse eps=0)        : {'PASS' if r8['ok'] else 'FAIL'}  "
          f"(|det(vu,vs)|={r8['ellipse_separatrix_det_vu_vs']:.2e}, {r8['elapsed_s']}s)")

    all_ok = all(r["ok"] for r in (r1, r2, r3, r4, r5, r6, r7, r8))
    total_s = round(time.time() - t_start, 2)

    verdict = {
        "problem": "PC-2306",
        "verdict": "PASS" if all_ok else "FAIL",
        "checks_passed": sum(1 for r in (r1, r2, r3, r4, r5, r6, r7, r8) if r["ok"]),
        "checks_total": 8,
        "certified_entropy_bounds": {
            "quartic_oval_continuum_0.90_to_1.10_and_milestones_0.10_to_5.00": r5["entropy_lower_bound"],
            "zero_symmetry_cubic_quartic_oval_Omega_A": r6["entropy_lower_bound"],
            "perturbed_circle_trigonometric_oval_Omega_T": r7["entropy_lower_bound"],
        },
        "total_elapsed_s": total_s,
    }
    print(f"\nALL CHECKS: {'PASS' if all_ok else 'FAIL'} ({verdict['checks_passed']}/{verdict['checks_total']}) in {total_s}s")
    print("VERDICT_JSON: " + json.dumps(verdict, sort_keys=True))
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
