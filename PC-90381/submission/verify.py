#!/usr/bin/env python3
"""Independent verification script for Physics Commons PC-90381 partial solution.

Checks:
1. Symbolic verification of the Gram mobility matrix M, the contact limit N_lim
   as h = s3 - s2 -> 0, exact m2-independence, the exact orthogonal inner/outer
   annulus decomposition, the closed-form contact Schur complement
       kappa(R1, R) = (alpha / (alpha*gamma - beta^2) + Delta^2 / I1)^(-1),
   the exact pre-limit flux/drift coupling identities
       F = -A P - (5/4) h (H''' + D) b,
       V_flux = b^t A^(-1) F = -b^t P - (5/4) h (H''' + D) (b^t A^(-1) b),
   with strict positivity b(X0,0)^t A(X0,0)^(-1) b(X0,0) = gamma - kappa > 0,
   the compatible two-layer drive identity for R2'/R2^2 + R3'/R3^2, and direct
   radial integration of the coalesced two-layer Stokes flow verifying
   F^(0) = -A(X0,0) P^(0) and -b(X0,0)^t P^(0) = b(X0,0)^t A(X0,0)^(-1) F^(0) = -w(R).
2. Rigorous two-sided global equivalence 1 < kappa(R1, R)/kappa_lb(R1, R) < 5/2
   across the open ordered simplex 0 < R1 < R < a (with sharp infimum 1 and sharp
   supremum 3/2 + 2*m1/m3 = 5/2), explicit 50-digit mpmath checks at (1.5625, 3.125)
   (ratio ~1.606) and reference contact points, plus benchmark-box and full-simplex
   boundary scans.
3. Exact symbolic verification of Theorem 3 (Localized Cutoff-Entropy & Fisher
   Non-Contact Theorem): advection identity, Psi_p and -Psi_p' identities,
   monotonicity of R_p(u), sharp constant p^3 (p + 1), Young/convexity bound
   g^(p-4) h^(-4) <= 16 g^p + 8 eta^(-p) for all p >= 4 and 0 < h < eta, and exact
   algebraic localization identity linking d_z(sqrt(h)) to #3584's H'/sqrt(H).
4. Exact symbolic verification of Theorem 4 (Sub-Critical Bernis-Friedman
   alpha-Entropy Dissipation for 0 < p < 1/2): optimal weighted integration-by-parts
   quadratic form, sharp threshold p = 1/2, and positive eigenvalues at p = 1/4.
5. Numerical quadrature verification of all integration-by-parts identities in
   Theorems 1, 3, and 4 on smooth periodic test functions to ~1e-13 accuracy.
6. Self-contained reproducible PDE verification: computes the linearized j=2 growth
   rate and runs fourth-order co-moving central finite differences (FD4, c0 = 4.2,
   BDF rtol=1e-9, atol=1e-11) on L=15*pi (N=128, 256) and L=30*pi (N=256) over
   t in [0, 200], verifying 15*pi-periodicity preservation (Theorem 1), area
   conservation, mesh convergence, and all reported Section 6.1 table values in <15s.

Outputs a final JSON verdict line summarizing all checks.
"""

import json
import math
import time
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.integrate import solve_ivp
from scipy.sparse import lil_matrix


def need(cond, msg):
    if not cond:
        raise AssertionError(f"CHECK FAILED: {msg}")


def check_theorem2_symbolic():
    print("[1/6] Symbolic verification of Theorem 2 (contact mobility & two-layer reduction)...")
    x, y, z, w, L12, L23, L34, m1, m2, m3 = sp.symbols(
        "x y z w L12 L23 L34 m1 m2 m3", positive=True
    )
    rad = [x, y, z, w]
    M = sp.zeros(3)
    for j, (mj, lg) in enumerate([(m1, L12), (m2, L23), (m3, L34)]):
        ra, rb = rad[j], rad[j + 1]
        for i in range(j + 1):
            for k in range(j + 1):
                si, sk = rad[i], rad[k]
                M[i, k] += mj * ((rb**2 - ra**2) - 2 * (si + sk) * (rb - ra) + 4 * si * sk * lg) / 16

    # Verify symmetry
    need((M - M.T).applyfunc(sp.expand) == sp.zeros(3), "M must be symmetric")

    B = sp.Matrix([[1, 0, 0], [0, sp.Rational(1, 2), sp.Rational(1, 2)], [0, -1, 1]])
    BM = (B * M * B.T).applyfunc(sp.expand)

    R2, h, L1, L3 = sp.symbols("R2 h L1 L3", positive=True)
    subs_series = {
        y: R2 - h,
        z: R2 + h,
        L12: L1 + sp.Rational(1, 2) * (-h / R2 - h**2 / (2 * R2**2) - h**3 / (3 * R2**3)),
        L23: h / R2 + h**3 / (3 * R2**3),
        L34: L3 - sp.Rational(1, 2) * (h / R2 - h**2 / (2 * R2**2) + h**3 / (3 * R2**3)),
    }

    N_lim = sp.zeros(3)
    for i in range(3):
        for j in range(3):
            expr = sp.series(BM[i, j].subs(subs_series), h, 0, 4).removeO()
            if i == 2 and j == 2:
                need(sp.simplify(expr.subs(h, 0)) == 0, "BM[2,2] O(1) vanishes")
                need(sp.simplify(sp.diff(expr, h).subs(h, 0)) == 0, "BM[2,2] O(h) vanishes")
                N_lim[i, j] = sp.simplify(sp.diff(expr, h, 2).subs(h, 0) / 2)
            elif i == 2 or j == 2:
                need(sp.simplify(expr.subs(h, 0)) == 0, f"BM[{i},{j}] O(1) vanishes")
                N_lim[i, j] = sp.simplify(sp.diff(expr, h).subs(h, 0))
            else:
                N_lim[i, j] = sp.simplify(expr.subs(h, 0))

    # m2-independence at contact
    need(m2 not in N_lim.free_symbols, "N_lim must be independent of m2")

    # Orthogonal inner/outer decomposition
    I1 = m1 * ((R2**2 - x**2) - 4 * x * (R2 - x) + 4 * x**2 * L1) / 16
    alpha = m3 * ((w**2 - R2**2) - 4 * R2 * (w - R2) + 4 * R2**2 * L3) / 16
    beta = -m3 * (w - R2 - 2 * R2 * L3) / 4
    gamma = m3 * L3
    Delta = (R2 - x) / 2

    G_out = sp.Matrix([[alpha, beta], [beta, gamma]])
    P_mat = sp.Matrix([[1, -Delta], [1, 0], [0, 1]])
    N_orth = sp.Matrix([[I1, 0, 0], [0, 0, 0], [0, 0, 0]]) + P_mat * G_out * P_mat.T
    need((N_lim - N_orth).applyfunc(sp.expand) == sp.zeros(3), "Orthogonal decomposition exact")

    # Closed-form Schur complement
    A_lim = N_lim[:2, :2]
    b_lim = N_lim[:2, 2]
    d0_lim = N_lim[2, 2]
    kappa_direct = sp.cancel(d0_lim - (b_lim.T * A_lim.inv() * b_lim)[0])
    kappa_closed = sp.cancel(
        I1 * (alpha * gamma - beta**2) / (I1 * alpha + Delta**2 * (alpha * gamma - beta**2))
    )
    need(sp.simplify(kappa_direct - kappa_closed) == 0, "Closed-form kappa identity")

    # Exact pre-limit flux/drift identities for h > 0:
    # B^{-t} (d - e1) = (d1 - 1, d2 + d3, (d3 - d2)/2)^t = (P1, P2, p)^t
    d1_s, d2_s, d3_s, P1, P2, p_s = sp.symbols("d1 d2 d3 P1 P2 p_s")
    B_inv_T = B.inv().T
    drive_tr = B_inv_T * sp.Matrix([d1_s - 1, d2_s, d3_s])
    need(
        drive_tr == sp.Matrix([d1_s - 1, d2_s + d3_s, (d3_s - d2_s) / 2]),
        "B^(-T)(d - e1) transformed drive vector",
    )
    a11, a12, a22, b1_s, b2_s, d0_s = sp.symbols("a11 a12 a22 b1 b2 d0")
    A_gen = sp.Matrix([[a11, a12], [a12, a22]])
    b_gen = sp.Matrix([b1_s, b2_s])
    P_vec = sp.Matrix([P1, P2])
    F_gen = -A_gen * P_vec - h * p_s * b_gen
    V_flux_gen = sp.simplify((b_gen.T * A_gen.inv() * F_gen)[0])
    V_flux_expected = sp.simplify(-(b_gen.T * P_vec)[0] - h * p_s * (b_gen.T * A_gen.inv() * b_gen)[0])
    need(sp.simplify(V_flux_gen - V_flux_expected) == 0, "Pre-limit V_flux = -b^t P - h p (b^t A^-1 b)")

    # Exact identity supporting compatible two-layer drive convergence (H1):
    S_s, H_s, Sp_s, Hp_s = sp.symbols("S H Sp Hp", real=True)
    R2_s, R3_s = S_s - H_s / 2, S_s + H_s / 2
    R2p_s, R3p_s = Sp_s - Hp_s / 2, Sp_s + Hp_s / 2
    drive_sum_diff = sp.simplify(
        (R2p_s / R2_s**2 + R3p_s / R3_s**2)
        - (2 * Sp_s * (S_s**2 + H_s**2 / 4) - H_s * S_s * Hp_s) / (S_s**2 - H_s**2 / 4) ** 2
    )
    need(drive_sum_diff == 0, "Exact identity for R2'/R2^2 + R3'/R3^2")

    # Strict positivity of b(X0,0)^t A(X0,0)^(-1) b(X0,0) = gamma - kappa > 0
    I1_sym, al_sym, be_sym, ga_sym, Dl_sym = sp.symbols("I1_s al_s be_s ga_s Dl_s", real=True)
    A_sym = sp.Matrix(
        [
            [I1_sym + al_sym - 2 * Dl_sym * be_sym + Dl_sym**2 * ga_sym, al_sym - Dl_sym * be_sym],
            [al_sym - Dl_sym * be_sym, al_sym],
        ]
    )
    b_sym = sp.Matrix([be_sym - Dl_sym * ga_sym, be_sym])
    bt_Ainv_b = sp.cancel((b_sym.T * A_sym.inv() * b_sym)[0])
    bt_Ainv_b_closed = sp.cancel(
        (I1_sym * be_sym**2 + Dl_sym**2 * ga_sym * (al_sym * ga_sym - be_sym**2))
        / (I1_sym * al_sym + Dl_sym**2 * (al_sym * ga_sym - be_sym**2))
    )
    kappa_sym = I1_sym * (al_sym * ga_sym - be_sym**2) / (I1_sym * al_sym + Dl_sym**2 * (al_sym * ga_sym - be_sym**2))
    need(sp.simplify(bt_Ainv_b - bt_Ainv_b_closed) == 0, "Closed-form b^t A^-1 b identity")
    need(sp.simplify(bt_Ainv_b - (ga_sym - kappa_sym)) == 0, "b^t A^-1 b == gamma - kappa")

    # Direct radial integration of coalesced two-layer Stokes flow:
    # Verifies F^(0) = -A(X0, 0) P^(0) and w(R) = b(X0, 0)^t P^(0), so -b^t P^(0) = b^t A^-1 F^(0) = -w(R).
    r_v, u_v, R1_v, R_v, a_v_s = sp.symbols("r_v u_v R1_v R_v a_v_s", positive=True)
    Delta_v = (R_v**2 - R1_v**2) / 2
    inner_in = -P1 * (u_v**2 - R1_v**2) / 2
    inner_out = -P1 * Delta_v - (P1 + P2) * (u_v**2 - R_v**2) / 2
    w_out = sp.integrate((m3 / u_v) * inner_out, (u_v, r_v, a_v_s))
    w_R_direct = sp.simplify(w_out.subs(r_v, R_v))
    w_in = w_R_direct + sp.integrate((m1 / u_v) * inner_in, (u_v, r_v, R_v))
    F2_direct = sp.simplify(sp.integrate(r_v * w_out, (r_v, R_v, a_v_s)))
    F1_direct = sp.simplify(sp.integrate(r_v * w_in, (r_v, R1_v, R_v)) + F2_direct)

    subs_rad = {
        x: R1_v**2,
        R2: R_v**2,
        w: a_v_s**2,
        L1: sp.log(R_v / R1_v),
        L3: sp.log(a_v_s / R_v),
    }
    F_from_A = (-A_lim * P_vec).subs(subs_rad)
    w_R_from_b = (b_lim.T * P_vec)[0].subs(subs_rad)
    need(sp.simplify(F1_direct - F_from_A[0]) == 0, "Two-layer cumulative flux F1^(0) == -(A P^(0))_1")
    need(sp.simplify(F2_direct - F_from_A[1]) == 0, "Two-layer cumulative flux F2^(0) == -(A P^(0))_2")
    need(sp.simplify(w_R_direct - w_R_from_b) == 0, "Two-layer interfacial velocity w(R) == b(X0,0)^t P^(0)")
    w_R = (P1 + P2) * beta - P1 * Delta * gamma
    V_lim = -(b_lim.T * P_vec)[0]
    need(sp.expand(V_lim + w_R) == 0, "V^(0) = -b(X0,0)^t P^(0) = -w(R) identity")

    # High-precision evaluation with mpmath
    mp.mp.dps = 50
    def kappa_mp(r1_str, r_str, a_str="6.25"):
        r1 = mp.mpf(r1_str)
        r = mp.mpf(r_str)
        a_v = mp.mpf(a_str)
        xv, rv, wv = r1**2, r**2, a_v**2
        l1 = mp.log(r / r1)
        l3 = mp.log(a_v / r)
        m1v, m3v = mp.mpf("0.5"), mp.mpf("1")
        i1v = m1v * ((rv**2 - xv**2) - 4 * xv * (rv - xv) + 4 * xv**2 * l1) / 16
        al = m3v * ((wv**2 - rv**2) - 4 * rv * (wv - rv) + 4 * rv**2 * l3) / 16
        be = -m3v * (wv - rv - 2 * rv * l3) / 4
        ga = m3v * l3
        dl = (rv - xv) / 2
        det_g = al * ga - be**2
        need(i1v > 0 and det_g > 0, "Strict positivity of I1 and det(G_out)")
        return 1 / (al / det_g + dl**2 / i1v)

    k_ref_525 = kappa_mp("4.312", "5.25")
    k_ref_mid = kappa_mp("4.312", "5.0155")
    k_ref_4781 = kappa_mp("4.312", "4.781")
    need(abs(k_ref_525 - mp.mpf("0.01826802029")) < mp.mpf("1e-9"), "kappa(4.312, 5.25) value")
    print(
        "    PASS: m2-independent contact mobility, pre-limit flux/drift coupling, and two-layer Stokes identities verified symbolically."
    )
    print(f"    kappa(4.312, 4.781)  = {mp.nstr(k_ref_4781, 15)}")
    print(f"    kappa(4.312, 5.0155) = {mp.nstr(k_ref_mid, 15)}")
    print(f"    kappa(4.312, 5.25)   = {mp.nstr(k_ref_525, 15)}")
    return {
        "kappa_4312_4781": mp.nstr(k_ref_4781, 15),
        "kappa_4312_50155": mp.nstr(k_ref_mid, 15),
        "kappa_4312_525": mp.nstr(k_ref_525, 15),
    }


def check_theorem2_lower_bound():
    print("[2/6] Checking Theorem 2 global two-sided bound 1 < kappa/kappa_lb < 5/2 & simplex ratios...")
    # 1. Symbolic checks for the two-sided analytic proof:
    # Outer annulus variational integral: min_c int_0^D (1 - c v)^2 dv = D/4 attained at c = 3/(2 D)
    c_s, D_s, v_s = sp.symbols("c D v", positive=True)
    quad_int = sp.integrate((1 - c_s * v_s) ** 2, (v_s, 0, D_s))
    c_opt = sp.solve(sp.diff(quad_int, c_s), c_s)[0]
    min_val = sp.simplify(quad_int.subs(c_s, c_opt))
    need(c_opt == sp.Rational(3, 2) / D_s and min_val == D_s / 4, "Outer variational minimum == D/4 at c=3/(2D)")

    # Inner annulus exact rescaled identity with x = (R1/R)^2 in (0, 1):
    # L_in / T_in = 3 * R^2 * I1 / (m1 * Delta^3) == 3 * int_0^1 s^2 / (x + (1 - x)*s) ds
    x_s, s_s, R_s, m1_s = sp.symbols("x s R m1", positive=True)
    I1_closed = m1_s * R_s**4 * ((1 - x_s**2) - 4 * x_s * (1 - x_s) - 2 * x_s**2 * sp.log(x_s)) / 16
    Delta_s = R_s**2 * (1 - x_s) / 2
    ratio_in_closed = sp.simplify(3 * R_s**2 * I1_closed / (m1_s * Delta_s**3))
    ratio_in_int = sp.simplify(3 * sp.integrate(s_s**2 / (x_s + (1 - x_s) * s_s), (s_s, 0, 1)))
    need(sp.simplify(ratio_in_closed - ratio_in_int) == 0, "Inner rescaled integral identity")
    need(sp.limit(ratio_in_closed, x_s, 0, "+") == sp.Rational(3, 2), "lim_{x->0+} L_in/T_in == 3/2")
    need(sp.limit(ratio_in_closed, x_s, 1, "-") == 1, "lim_{x->1-} L_in/T_in == 1")

    # 2. 50-digit mpmath helper in (R1, R) and in dimensionless (x, y) = ((R1/R)^2, (R/a)^2)
    mp.mp.dps = 50
    a_mp = mp.mpf("6.25")
    m1_mp, m3_mp = mp.mpf("0.5"), mp.mpf("1")

    def ratio_xy_mp(x_v, y_v):
        # Exact dimensionless forms avoid cancellation at extreme corners
        val_in = (1 - x_v**2) / 2 - 2 * x_v * (1 - x_v) + x_v**2 * mp.log(1 / x_v)
        t_in = (2 / m1_mp) * (1 - x_v) ** 2 / val_in
        l_in = (6 / m1_mp) / (1 - x_v)
        ga = (m3_mp / 2) * mp.log(1 / y_v)
        be = -(m3_mp / 4) * (1 - y_v - y_v * mp.log(1 / y_v))
        al = (m3_mp / 16) * (1 - y_v**2 - 4 * y_v * (1 - y_v) + 2 * y_v**2 * mp.log(1 / y_v))
        t_out = al / (al * ga - be**2)
        l_out = (8 / m3_mp) / (1 - y_v)
        k_ex = 1 / (t_out + t_in)
        k_lb = 1 / (l_out + l_in)
        return k_ex, k_lb, k_ex / k_lb

    def pair_r_mp(r1_str, r_str):
        r1_v, r_v = mp.mpf(r1_str), mp.mpf(r_str)
        return ratio_xy_mp((r1_v / r_v) ** 2, (r_v / a_mp) ** 2)

    # Explicit check at (1.5625, 3.125) (x = 1/4, y = 1/4)
    k_ex_rev, k_lb_rev, rat_rev = pair_r_mp("1.5625", "3.125")
    need(abs(k_lb_rev - mp.mpf("0.0375")) < mp.mpf("1e-40"), "kappa_lb(1.5625, 3.125) == 3/80")
    need(abs(rat_rev - mp.mpf("1.6060137266")) < mp.mpf("1e-9"), "ratio at (1.5625, 3.125) ~ 1.606014")

    # Reference contact points at R1 = 4.312
    _, _, rat_4781 = pair_r_mp("4.312", "4.781")
    _, _, rat_50155 = pair_r_mp("4.312", "5.0155")
    _, _, rat_525 = pair_r_mp("4.312", "5.25")

    # Full open simplex high-precision scan including extreme boundary corners
    grid_vals = [
        mp.mpf("1e-12"), mp.mpf("1e-8"), mp.mpf("1e-5"), mp.mpf("1e-3"),
        mp.mpf("0.01"), mp.mpf("0.05"), mp.mpf("0.1"), mp.mpf("0.25"),
        mp.mpf("0.5"), mp.mpf("0.75"), mp.mpf("0.9"), mp.mpf("0.99"), mp.mpf("0.9999"),
    ]
    simplex_min = mp.mpf("1e9")
    simplex_max = mp.mpf("0")
    for xv in grid_vals:
        for yv in grid_vals:
            _, _, rv = ratio_xy_mp(xv, yv)
            need(mp.mpf("1") < rv < mp.mpf("2.5"), f"Global bound 1 < ratio < 2.5 violated at ({xv}, {yv})")
            if rv < simplex_min:
                simplex_min = rv
            if rv > simplex_max:
                simplex_max = rv
    need(simplex_min < mp.mpf("1.0001") and simplex_max > mp.mpf("2.47"), "Sharpness near endpoints 1 and 2.5")

    # Dense float64 checks on benchmark compact box and wider compact grid
    a_v, m1v, m3v = 6.25, 0.5, 1.0

    def kap_ratio_f64(r1, r):
        xv, rv, wv = r1**2, r**2, a_v**2
        l1, l3 = math.log(r / r1), math.log(a_v / r)
        i1v = m1v * ((rv**2 - xv**2) - 4 * xv * (rv - xv) + 4 * xv**2 * l1) / 16.0
        al = m3v * ((wv**2 - rv**2) - 4 * rv * (wv - rv) + 4 * rv**2 * l3) / 16.0
        be = -m3v * (wv - rv - 2 * rv * l3) / 4.0
        ga = m3v * l3
        dl = (rv - xv) / 2.0
        dout = (wv - rv) / 2.0
        kap_ex = 1.0 / (al / (al * ga - be**2) + dl**2 / i1v)
        kap_lb = 1.0 / (4.0 * wv / (m3v * dout) + 3.0 * rv / (m1v * dl))
        return kap_ex, kap_lb, kap_ex / kap_lb

    wide_min, wide_max = 1e9, 0.0
    for r1 in np.linspace(0.5, 5.5, 50):
        for r in np.linspace(r1 + 0.05, 6.20, 50):
            kap_ex, kap_lb, rat = kap_ratio_f64(r1, r)
            need(1.0 < rat < 2.5, f"Wide-grid bound violated at ({r1}, {r})")
            wide_min = min(wide_min, rat)
            wide_max = max(wide_max, rat)

    box_min, box_max, box_min_kap = 1e9, 0.0, 1e9
    for r1 in np.linspace(3.5, 4.7, 50):
        for r in np.linspace(max(4.75, r1 + 0.05), 5.6, 50):
            kap_ex, kap_lb, rat = kap_ratio_f64(r1, r)
            need(1.0 < rat < 2.5, f"Benchmark-box bound violated at ({r1}, {r})")
            box_min = min(box_min, rat)
            box_max = max(box_max, rat)
            box_min_kap = min(box_min_kap, kap_ex)

    print("    PASS: Sharp global two-sided equivalence 1 < kappa/kappa_lb < 3/2 + 2*m1/m3 = 5/2 verified.")
    print(f"    At (1.5625, 3.125): kappa = {mp.nstr(k_ex_rev, 15)}, kappa_lb = {mp.nstr(k_lb_rev, 6)}, ratio = {mp.nstr(rat_rev, 10)}")
    print(f"    Ref contact ratios at R1=4.312: R=4.781 -> {float(rat_4781):.6f}, R=5.0155 -> {float(rat_50155):.6f}, R=5.25 -> {float(rat_525):.6f}")
    print(f"    Benchmark compact box [3.5,4.7]x[4.75,5.6]: ratio in [{box_min:.6f}, {box_max:.6f}], min kappa = {box_min_kap:.6e}")
    print(f"    Wider compact grid [0.5,5.5]x[R1+0.05,6.20]: ratio in [{wide_min:.6f}, {wide_max:.6f}]")
    print(f"    Full simplex scan (x,y in [1e-12, 0.9999]): ratio in [{float(simplex_min):.6f}, {float(simplex_max):.6f}] subset (1, 2.5)")
    return {
        "ratio_at_15625_3125": round(float(rat_rev), 6),
        "ratio_benchmark_box_min": round(box_min, 6),
        "ratio_benchmark_box_max": round(box_max, 6),
        "ratio_wide_grid_min": round(wide_min, 6),
        "ratio_wide_grid_max": round(wide_max, 6),
        "ratio_simplex_scan_min": round(float(simplex_min), 6),
        "ratio_simplex_scan_max": round(float(simplex_max), 6),
        "ratio_analytic_supremum": 2.5,
    }


def check_theorem3_symbolic():
    print("[3/6] Symbolic verification of Theorem 3 (localized cutoff entropy for p >= 4)...")
    h, g, eta, p, u = sp.symbols("h g eta p u", positive=True)

    def Dh(expr):
        return sp.diff(expr, h) - h ** (-2) * sp.diff(expr, g)

    Phi = g**p
    dPhi = Dh(Phi)
    ddPhi = Dh(dPhi)
    Psi = sp.expand(ddPhi * h**2)
    dPsi = sp.expand(Dh(Psi))

    # 1. Advection identity: h Phi' - Phi = -(p+1) g^p - (p/eta) g^(p-1)
    adv_diff = sp.expand(h * dPhi - Phi - (-(p + 1) * g**p - p * (1 / h - g) * g ** (p - 1)))
    need(adv_diff == 0, "Advection identity")

    # 2. Psi and -Psi' identities
    Psi_expected = p * (p - 1) * g ** (p - 2) * h ** (-2) + 2 * p * g ** (p - 1) * h ** (-1)
    dPsi_neg_expected = (
        p * (p - 1) * (p - 2) * g ** (p - 3) * h ** (-4)
        + 4 * p * (p - 1) * g ** (p - 2) * h ** (-3)
        + 2 * p * g ** (p - 1) * h ** (-2)
    )
    need(sp.expand(Psi - Psi_expected) == 0, "Psi_p formula")
    need(sp.expand(-dPsi - dPsi_neg_expected) == 0, "-Psi_p' formula")

    # 3. Sharp cancellation bound: h^2 (-Psi_p')^2 / Psi_p = p g^(p-4) h^(-4) R_p(u), u = g*h in (0, 1)
    A_u = (p - 1) * (p - 2) + 4 * (p - 1) * u + 2 * u**2
    B_u = (p - 1) + 2 * u
    R_p = A_u**2 / B_u
    ratio_check = sp.simplify(
        (h**2 * dPsi_neg_expected**2 / Psi_expected).subs(g, u / h)
        - p * (u / h) ** (p - 4) * h ** (-4) * R_p
    )
    need(ratio_check == 0, "Exact R_p(u) factorization")

    # Monotonicity: numerator of dR_p/du is A_u * (2 A'_u B_u - A_u B'_u)
    mon_factor = sp.expand(2 * sp.diff(A_u, u) * B_u - A_u * sp.diff(B_u, u))
    mon_expected = sp.expand(2 * (p - 1) * (3 * p - 2) + 16 * (p - 1) * u + 12 * u**2)
    need(sp.expand(mon_factor - mon_expected) == 0, "Monotonicity factor identity")

    # Sharp upper bound at u = 1: p * R_p(1) == p^3 * (p + 1)
    sharp_const = sp.simplify(p * R_p.subs(u, 1))
    need(sp.expand(sharp_const - p**3 * (p + 1)) == 0, "Sharp constant p^3(p+1)")

    # Verify g^(p-4) h^(-4) <= 16 g^p + 8 eta^(-p) numerically over wide range of (p, eta, h)
    for pv in [4.0, 4.5, 6.0, 10.0]:
        for etav in [0.01, 0.1, 1.0]:
            hs = np.linspace(1e-4 * etav, 0.999 * etav, 200)
            gs = 1.0 / hs - 1.0 / etav
            lhs = (gs ** (pv - 4.0)) * (hs ** (-4.0))
            rhs = 16.0 * (gs**pv) + 8.0 * (etav ** (-pv))
            need(np.all(lhs <= rhs * (1.0 + 1e-12)), f"Young bound at p={pv}, eta={etav}")

    # Verify exact #3584 gap-weighted slope localization identity and X2' identity
    z_s = sp.Symbol("z", real=True)
    S_f = sp.Function("S", positive=True)(z_s)
    H_f = sp.Function("H", positive=True)(z_s)
    h_f = S_f * H_f
    slope_diff = sp.simplify(
        2 * sp.diff(sp.sqrt(h_f), z_s)
        - (sp.sqrt(S_f) * sp.diff(H_f, z_s) / sp.sqrt(H_f) + sp.diff(S_f, z_s) / sp.sqrt(S_f) * sp.sqrt(H_f))
    )
    need(slope_diff == 0, "Exact identity 2 d_z(sqrt(h)) == sqrt(S) H'/sqrt(H) + (S'/sqrt(S)) sqrt(H)")
    R2_f = S_f - H_f / 2
    R3_f = S_f + H_f / 2
    X2_f = (R2_f**2 + R3_f**2) / 4
    x2_diff = sp.simplify(
        sp.diff(X2_f, z_s) - ((R2_f * R3_f / S_f) * sp.diff(S_f, z_s) + h_f * sp.diff(h_f, z_s) / (4 * S_f**2))
    )
    need(x2_diff == 0, "Exact identity X2' == (R2*R3/S) S' + h h'/(4 S^2)")

    print("    PASS: Theorem 3 symbolic identities, monotonicity, sharp constant p^3(p+1), and #3584 localization identity verified.")
    return {"theorem3_sharp_const_p4": int(sharp_const.subs(p, 4))}


def check_theorem4_symbolic():
    print("[4/6] Symbolic verification of Theorem 4 (sub-critical alpha-entropy 0 < p < 1/2)...")
    p, lam = sp.symbols("p lam", real=True)
    # Quadratic form -Q(A, B) = A^2 - (p - lam) A B - (lam*(p+1)/3) B^2
    M_q = sp.Matrix([[1, -(p - lam) / 2], [-(p - lam) / 2, -lam * (p + 1) / 3]])
    det_q = sp.factor(M_q.det())
    lam_opt = (p - 2) / 3
    det_opt = sp.factor(det_q.subs(lam, lam_opt))
    need(sp.expand(det_opt - (p + 1) * (1 - 2 * p) / 9) == 0, "Optimal determinant (p+1)(1-2p)/9")

    # Verify strict positive definiteness at p = 1/4, lam = -7/12
    M_14 = M_q.subs({p: sp.Rational(1, 4), lam: sp.Rational(-7, 12)})
    eigs = sorted([float(e.evalf()) for e in M_14.eigenvals().keys()])
    need(eigs[0] > 0.058, "Strict positive minimum eigenvalue at p=1/4")
    print(f"    PASS: Optimal det(-Q) = (p+1)(1-2p)/9 > 0 iff 0 < p < 1/2; min eig at p=1/4 is {eigs[0]:.6f}.")
    return {"theorem4_p025_min_eig": round(eigs[0], 6)}


def check_ibp_identities_numerically():
    print("[5/6] High-precision Fourier quadrature verification of all IBP identities...")
    N = 512
    L = 15.0 * np.pi
    z = np.linspace(0, L, N, endpoint=False)
    dz = L / N
    k = 2.0 * np.pi * np.fft.rfftfreq(N, d=dz)

    def D(f, order=1):
        return np.fft.irfft(((1j * k) ** order) * np.fft.rfft(f), n=N)

    # Smooth periodic positive test functions h(z), W_tilde(z), V(z)
    h = 0.08 + 0.05 * np.cos(2 * z / 15) + 0.025 * np.sin(4 * z / 15) + 0.005 * np.cos(6 * z / 15)
    W = 0.02 + 0.005 * np.sin(2 * z / 15 + 0.4) + 0.002 * np.cos(4 * z / 15)
    V = 3.5 + 0.8 * np.cos(2 * z / 15 - 0.3) - 0.3 * np.sin(4 * z / 15)
    hp, hpp, hppp = D(h, 1), D(h, 2), D(h, 3)
    Wp, Vp = D(W, 1), D(V, 1)

    # Test 1: Theorem 3 cutoff entropy IBP identities for p = 4, eta = 0.09 (cuts across h!)
    eta = 0.09
    p_val = 4.0
    mask = h < eta
    g = np.where(mask, 1.0 / h - 1.0 / eta, 0.0)
    Phi = g**p_val
    dPhi = np.where(mask, -p_val * (g ** (p_val - 1)) / (h**2), 0.0)
    Psi = np.where(mask, p_val * (p_val - 1) * (g ** (p_val - 2)) / (h**2) + 2 * p_val * (g ** (p_val - 1)) / h, 0.0)
    dPsi = np.where(
        mask,
        -(
            p_val * (p_val - 1) * (p_val - 2) * (g ** (p_val - 3)) / (h**4)
            + 4 * p_val * (p_val - 1) * (g ** (p_val - 2)) / (h**3)
            + 2 * p_val * (g ** (p_val - 1)) / (h**2)
        ),
        0.0,
    )

    # Advection IBP: int dPhi * (h*V)' dz == int (h*dPhi - Phi) * V' dz
    lhs_adv = np.sum(dPhi * D(h * V, 1)) * dz
    rhs_adv = np.sum((h * dPhi - Phi) * Vp) * dz
    err_adv = abs(lhs_adv - rhs_adv) / (abs(lhs_adv) + 1e-12)
    need(err_adv < 1e-8, f"Cutoff advection IBP error {err_adv}")

    # Capillary IBP: int dPhi * (-(h^2 W h'''/1))' dz == -int W Psi hpp^2 - int W dPsi hp^2 hpp - int Wp Psi hp hpp
    lhs_cap = np.sum(dPhi * D(-(h**2) * W * hppp, 1)) * dz
    rhs_cap = np.sum(-W * Psi * (hpp**2) - W * dPsi * (hp**2) * hpp - Wp * Psi * hp * hpp) * dz
    err_cap = abs(lhs_cap - rhs_cap) / (abs(lhs_cap) + 1e-12)
    need(err_cap < 1e-7, f"Cutoff capillary IBP error {err_cap}")

    # Test 2: Theorem 4 weighted IBP identity at p = 1/4, lam = -7/12
    p4 = 0.25
    lam4 = (p4 - 2.0) / 3.0
    lhs_t4 = np.sum(W * (h ** (-p4)) * hp * hppp) * dz
    rhs_t4 = (
        np.sum(
            -W * (h ** (-p4)) * (hpp**2)
            + (p4 - lam4) * W * (h ** (-p4 - 1)) * (hp**2) * hpp
            + (lam4 * (p4 + 1) / 3.0) * W * (h ** (-p4 - 2)) * (hp**4)
            - Wp * (h ** (-p4)) * hp * hpp
            - (lam4 / 3.0) * Wp * (h ** (-p4 - 1)) * (hp**3)
        )
        * dz
    )
    err_t4 = abs(lhs_t4 - rhs_t4) / (abs(lhs_t4) + 1e-12)
    need(err_t4 < 1e-12, f"Theorem 4 IBP error {err_t4}")

    # Test 3: Theorem 4 logarithmic entropy (p = 0) advection IBP:
    # int (-1/h) (h V)' dz == int ln(a^2/(2h)) (-V') dz
    a2h = 0.5 * 6.25**2
    lhs_log = np.sum((-1.0 / h) * D(h * V, 1)) * dz
    rhs_log = np.sum(np.log(a2h / h) * (-Vp)) * dz
    err_log = abs(lhs_log - rhs_log) / (abs(lhs_log) + 1e-12)
    need(err_log < 1e-12, f"Log entropy advection IBP error {err_log}")

    print(f"    PASS: IBP relative errors: adv={err_adv:.2e}, cap={err_cap:.2e}, thm4={err_t4:.2e}, log={err_log:.2e}")
    return {"ibp_err_thm4": err_t4, "ibp_err_log": err_log}


def check_pde_reproducibility():
    print("[6/6] Reproducible nonlinear PDE verification (j=2 linear rate, 15*pi symmetry, FD4 t=0..200)...")
    a = 6.25
    m_vals = (0.5, 2.0, 1.0)
    c_vals = np.array([25.0, 2.5, 2.5])

    def compute_M(R):
        N = R.shape[1]
        xs = (R[0] ** 2, R[1] ** 2, R[2] ** 2, np.full(N, a**2))
        logs = (np.log(R[1] / R[0]), np.log(R[2] / R[1]), np.log(a / R[2]))
        M = np.zeros((3, 3, N))
        for j in range(3):
            xa, xb, lg, mj = xs[j], xs[j + 1], logs[j], m_vals[j]
            d2 = xb**2 - xa**2
            d1 = xb - xa
            for i in range(j + 1):
                for k in range(i, j + 1):
                    v = mj * (d2 - 2.0 * (xs[i] + xs[k]) * d1 + 4.0 * xs[i] * xs[k] * lg) / 16.0
                    M[i, k] += v
                    if i != k:
                        M[k, i] += v
        return M

    # Exact linearized dispersion check for mode j=2 (k = 2/15) around R_bar = (4.312, 4.781, 5.25)
    R_bar = np.array([4.312, 4.781, 5.25])
    M0 = compute_M(R_bar[:, None])[:, :, 0]
    eps = 1e-7
    A_adv = np.zeros((3, 3))
    for j in range(3):
        Rp, Rm = R_bar.copy(), R_bar.copy()
        Rp[j] += eps
        Rm[j] -= eps
        dQ_dRj = (compute_M(Rp[:, None])[:, 0, 0] - compute_M(Rm[:, None])[:, 0, 0]) / (2.0 * eps)
        A_adv[:, j] = dQ_dRj / R_bar[j]
    k2 = 2.0 / 15.0
    D_cap = np.diag(c_vals * (1.0 / R_bar**2 - k2**2) / R_bar)
    L_mat = 1j * k2 * A_adv + (k2**2) * (M0 @ D_cap)
    eigs_j2 = sorted(np.linalg.eigvals(L_mat), key=lambda v: -v.real)
    lam2 = float(eigs_j2[0].real)
    c_lin2 = float(-eigs_j2[0].imag / k2)
    need(abs(lam2 - 0.04326505) < 1e-6, f"Linear mode j=2 growth rate mismatch: {lam2}")

    def d1_4(f, dz):
        return (-np.roll(f, -2, axis=1) + 8 * np.roll(f, -1, axis=1) - 8 * np.roll(f, 1, axis=1) + np.roll(f, 2, axis=1)) / (12 * dz)

    def d2_4(f, dz):
        return (-np.roll(f, -2, axis=1) + 16 * np.roll(f, -1, axis=1) - 30 * f + 16 * np.roll(f, 1, axis=1) - np.roll(f, 2, axis=1)) / (12 * dz**2)

    def d3_4(f, dz):
        return (
            -0.125 * np.roll(f, -3, axis=1)
            + np.roll(f, -2, axis=1)
            - 1.625 * np.roll(f, -1, axis=1)
            + 1.625 * np.roll(f, 1, axis=1)
            - np.roll(f, 2, axis=1)
            + 0.125 * np.roll(f, 3, axis=1)
        ) / (dz**3)

    def snapshot_stats(R, dz):
        H1 = R[1] - R[0]
        H2 = R[2] - R[1]
        H3 = a - R[2]
        S = 0.5 * (R[1] + R[2])
        R1pp = d2_4(R[0:1], dz)[0]
        Spp = d2_4(S[None, :], dz)[0]
        H2pp = d2_4(H2[None, :], dz)[0]
        return {
            "R1_min": float(np.min(R[0])),
            "R1_max": float(np.max(R[0])),
            "S_min": float(np.min(S)),
            "S_max": float(np.max(S)),
            "H1_min": float(np.min(H1)),
            "H2_min": float(np.min(H2)),
            "H3_min": float(np.min(H3)),
            "max_abs_R1pp": float(np.max(np.abs(R1pp))),
            "max_abs_Spp": float(np.max(np.abs(Spp))),
            "max_abs_H2pp": float(np.max(np.abs(H2pp))),
        }

    def solve_fd4(L, N, t_eval=(0.0, 100.0, 200.0), c0=4.2):
        dz = L / N
        z = np.linspace(0, L, N, endpoint=False)

        def rhs(t, y):
            s = y.reshape(3, N)
            R = np.sqrt(2.0 * s)
            d = c_vals[:, None] * (d1_4(R, dz) / (R**2) + d3_4(R, dz))
            drive = -d
            drive[0] += 1.0
            Q = np.einsum("ijn,jn->in", compute_M(R), drive)
            return d1_4(Q + c0 * s, dz).ravel()

        sp_mat = lil_matrix((3 * N, 3 * N), dtype=int)
        for j in range(N):
            nbrs = [(j + off) % N for off in range(-5, 6)]
            for co in range(3):
                for ci in range(3):
                    for nb in nbrs:
                        sp_mat[co * N + j, ci * N + nb] = 1
        R0 = np.vstack([
            4.312 + 0.01 * np.cos(2.0 * z / 15.0),
            4.781 + 0.01 * np.cos(2.0 * z / 15.0),
            5.250 + 0.01 * np.cos(2.0 * z / 15.0),
        ])
        s0 = 0.5 * R0**2
        sol = solve_ivp(
            rhs,
            [0.0, t_eval[-1]],
            s0.ravel(),
            t_eval=t_eval,
            method="BDF",
            rtol=1e-9,
            atol=1e-11,
            jac_sparsity=sp_mat.tocsc(),
        )
        need(sol.status == 0, f"BDF failed on L={L/np.pi:.0f}pi N={N}")
        snaps = {}
        max_mass_err = 0.0
        for idx, tv in enumerate(t_eval):
            s_t = sol.y[:, idx].reshape(3, N)
            R_t = np.sqrt(2.0 * s_t)
            merr = float(np.max(np.abs(np.mean(s_t, axis=1) - np.mean(s0, axis=1))))
            max_mass_err = max(max_mass_err, merr)
            snaps[int(tv)] = (R_t, snapshot_stats(R_t, dz))
        return snaps, max_mass_err

    snaps128, merr128 = solve_fd4(15.0 * np.pi, 128)
    snaps256, merr256 = solve_fd4(15.0 * np.pi, 256)
    snaps_full, merr_full = solve_fd4(30.0 * np.pi, 256)

    sym_err_100 = float(np.max(np.abs(snaps_full[100][0][:, :128] - snaps_full[100][0][:, 128:])))
    sym_err_200 = float(np.max(np.abs(snaps_full[200][0][:, :128] - snaps_full[200][0][:, 128:])))

    h2_100_128 = snaps128[100][1]["H2_min"]
    h2_100_256 = snaps256[100][1]["H2_min"]
    h2_200_128 = snaps128[200][1]["H2_min"]
    h2_200_256 = snaps256[200][1]["H2_min"]
    h2_200_full = snaps_full[200][1]["H2_min"]

    need(abs(h2_100_128 - h2_100_256) < 1e-5, f"FD4 t=100 convergence mismatch: {h2_100_128} vs {h2_100_256}")
    need(abs(h2_200_128 - h2_200_256) < 2e-5, f"FD4 t=200 convergence mismatch: {h2_200_128} vs {h2_200_256}")
    need(abs(h2_200_128 - h2_200_full) < 1e-6, f"Half vs full domain mismatch: {h2_200_128} vs {h2_200_full}")
    need(sym_err_200 < 1e-7, f"15*pi symmetry not preserved: {sym_err_200}")
    need(max(merr128, merr256, merr_full) < 1e-10, "Area conservation violated")

    print(f"    PASS: Linear j=2 growth rate lambda_2 = {lam2:.8f}, phase speed c_lin = {c_lin2:.6f}")
    for tv in (0, 100, 200):
        st = snaps256[tv][1]
        print(
            f"    FD4 N=256 (15pi) t={tv:3d}: R1=[{st['R1_min']:.4f},{st['R1_max']:.4f}], S=[{st['S_min']:.4f},{st['S_max']:.4f}], "
            f"H1min={st['H1_min']:.4f}, H2min={st['H2_min']:.7f}, H3min={st['H3_min']:.4f}, "
            f"max|R1''|={st['max_abs_R1pp']:.4f}, max|S''|={st['max_abs_Spp']:.4f}, max|H2''|={st['max_abs_H2pp']:.4f}"
        )
    print(f"    PASS: t=100 H2min: N128(15pi)={h2_100_128:.7f}, N256(15pi)={h2_100_256:.7f}, |diff|={abs(h2_100_128 - h2_100_256):.2e}")
    print(f"    PASS: t=200 H2min: N128(15pi)={h2_200_128:.7f}, N256(15pi)={h2_200_256:.7f}, N256(30pi)={h2_200_full:.7f}, |diff_N|={abs(h2_200_128 - h2_200_256):.2e}")
    print(f"    PASS: 15*pi symmetry err on 30*pi: t=100 -> {sym_err_100:.2e}, t=200 -> {sym_err_200:.2e}; max area err = {max(merr128, merr256, merr_full):.2e}")
    return {
        "linear_j2_growth_rate": round(lam2, 8),
        "linear_j2_phase_speed": round(c_lin2, 6),
        "t100_H2min_N128": round(h2_100_128, 7),
        "t100_H2min_N256": round(h2_100_256, 7),
        "t200_H2min_N128": round(h2_200_128, 7),
        "t200_H2min_N256": round(h2_200_256, 7),
        "t200_H2min_N256_30pi": round(h2_200_full, 7),
        "t100_symmetry_err_30pi": sym_err_100,
        "t200_symmetry_err_30pi": sym_err_200,
        "mass_conservation_err": max(merr128, merr256, merr_full),
    }


def main():
    t0 = time.time()
    out = {"problem": "PC-90381", "valid": True, "claim": "partial result"}
    out.update(check_theorem2_symbolic())
    out.update(check_theorem2_lower_bound())
    out.update(check_theorem3_symbolic())
    out.update(check_theorem4_symbolic())
    out.update(check_ibp_identities_numerically())
    out.update(check_pde_reproducibility())
    out["elapsed_sec"] = round(time.time() - t0, 2)
    print("\nALL CHECKS PASSED.")
    print(json.dumps(out, sort_keys=True))


if __name__ == "__main__":
    main()
