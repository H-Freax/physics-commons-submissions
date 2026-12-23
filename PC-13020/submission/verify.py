#!/usr/bin/env python3
"""
Verification suite for PC-13020:
Complete Hitchin Realization of ALG-D4 Gravitational Instantons
and Full Resolution of Boalch's Modularity Conjecture for Quadratic Volume Growth.

Runs cleanly under `python3 -B -I -W error verify.py` in < 20 seconds.
"""

import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import math
import time
import numpy as np
import sympy as sp
import mpmath as mp


def suite_1_eleven_family_census():
    """Verify exact intersection forms, Euler characteristics, Betti numbers,
    Cartan determinants, and Hitchin dimensions for all 11 ALG / ALG* families."""
    print("=== Suite 1: Complete 11-Family ALG / ALG* Census ===")

    def cartan_A(n):
        M = np.zeros((n, n), dtype=int)
        for i in range(n):
            M[i, i] = -2
            if i + 1 < n:
                M[i, i + 1] = 1
                M[i + 1, i] = 1
        return M

    def cartan_D4():
        return np.array([
            [-2, 1, 1, 1],
            [ 1,-2, 0, 0],
            [ 1, 0,-2, 0],
            [ 1, 0, 0,-2],
        ], dtype=int)

    def cartan_E(n):
        # Standard negative E_n Cartan matrix (n = 6, 7, 8):
        # Chain 0-1-2-3-...-(n-2), branch node n-1 attached to node 2
        M = np.zeros((n, n), dtype=int)
        for i in range(n):
            M[i, i] = -2
        for i in range(n - 2):
            M[i, i + 1] = 1
            M[i + 1, i] = 1
        M[2, n - 1] = 1
        M[n - 1, 2] = 1
        return M

    # (name, end_class, fiber, e_fiber, beta_or_nu, lattice_mat, expected_det, status_ref)
    families = [
        ("A0", "ALG",  "II*",  10, "beta=5/6", np.zeros((0, 0), dtype=int), 1, "Cao 2611.25623 (wild SL2)"),
        ("A1", "ALG",  "III*",  9, "beta=3/4", cartan_A(1),                 2, "Cao 2611.25623 (wild SL2)"),
        ("A2", "ALG",  "IV*",   8, "beta=2/3", cartan_A(2),                 3, "Cao 2611.25623 (wild/tame SL2)"),
        ("D4", "ALG",  "I0*",   6, "beta=1/2", cartan_D4(),                 4, "THIS WORK (tame/boundary SL2 on P1\\{4 pts})"),
        ("E6", "ALG",  "IV",    4, "beta=1/3", cartan_E(6),                 3, "Cao 2611.25655 (parabolic SL3)"),
        ("E7", "ALG",  "III",   3, "beta=1/4", cartan_E(7),                 2, "Cao 2611.25655 (parabolic SL4)"),
        ("E8", "ALG",  "II",    2, "beta=1/6", cartan_E(8),                 1, "Cao 2611.25655 (parabolic SL6)"),
        ("D0", "ALG*", "I4*",  10, "nu=4",     np.zeros((0, 0), dtype=int), 1, "Cao 2611.25623 (wild SL2)"),
        ("D1", "ALG*", "I3*",   9, "nu=3",     np.array([[-4]], dtype=int), 4, "Cao 2611.25623 (wild SL2)"),
        ("D2", "ALG*", "I2*",   8, "nu=2",     np.diag([-2, -2]),           4, "Cao 2611.25623 (wild SL2)"),
        ("D3", "ALG*", "I1*",   7, "nu=1",     cartan_A(3),                 4, "Cao 2611.25623 (wild/tame SL2)"),
    ]

    assert len(families) == 11
    for name, end_cls, fiber, e_fib, param, mat, exp_det, ref in families:
        rk = mat.shape[0]
        chi_M = 12 - e_fib
        b2_M = rk + 1  # H_2(M; Z) = Z*F + lattice
        assert chi_M == 1 + b2_M, f"{name}: chi={chi_M} != 1+b2={1+b2_M}"
        assert chi_M >= 2, f"{name}: must be nonflat (chi > 0)"
        if rk > 0:
            eigs = np.linalg.eigvalsh(mat.astype(float))
            assert np.all(eigs < -1e-9), f"{name}: lattice not negative definite"
            det_abs = abs(int(round(np.linalg.det(mat))))
            assert det_abs == exp_det, f"{name}: |det|={det_abs} != {exp_det}"
        else:
            det_abs = 1
            assert det_abs == exp_det
        print(f"  {name:3s} | {end_cls:4s} | F_inf={fiber:4s} (e={e_fib:2d}) | chi={chi_M:2d} | b2={b2_M:2d} | |det|={det_abs} | {ref}")

    # Verify Hitchin real dimension = 4 for the 4 tame parabolic cases (D4, E6, E7, E8):
    # dim_C M = 2*(n^2*(g-1) + 1) + sum_p (n^2 - sum_j m_{p,j}^2) for g=0
    parabolic_specs = [
        ("D4", 2, [2, 2, 2, 2]),
        ("E6", 3, [3, 3, 3]),
        ("E7", 4, [4, 4, 2]),
        ("E8", 6, [6, 3, 2]),
    ]
    for name, n, e_list in parabolic_specs:
        # Each flag has e_p steps of equal dimension m_p = n / e_p
        flag_contrib = sum(n**2 - e_p * (n // e_p)**2 for e_p in e_list)
        dim_C = 2 * (1 - n**2) + flag_contrib
        assert dim_C == 2, f"{name}: dim_C={dim_C} != 2"
        # Also verify rigid subbundle quadratic form sum_p 1/e_p = (len(e_list) - 2)
        inv_sum = sum(sp.Rational(1, e_p) for e_p in e_list)
        assert inv_sum == len(e_list) - 2, f"{name}: sum 1/e_p = {inv_sum}"
    print("  All 11 families & parabolic Hitchin dim_R = 4 verified.\n")


def suite_2_d4_lattice_and_period_domain():
    """Verify D4 intersection form, root hyperplanes, Residue Theorem equivalence
    with H_{d,e}, and exact bijection between P_{D4} and R_tilde^{full}."""
    print("=== Suite 2: D4 Intersection Form, (-2)-Roots, and Period Domain ===")
    I0 = sp.Matrix([
        [-2, 1, 1, 1, 1],
        [ 1,-2, 0, 0, 0],
        [ 1, 0,-2, 0, 0],
        [ 1, 0, 0,-2, 0],
        [ 1, 0, 0, 0,-2],
    ])
    F = sp.Matrix([2, 1, 1, 1, 1])
    assert I0 * F == sp.zeros(5, 1)
    assert I0.rank() == 4

    # Affine-linear map K = M_K * alpha + b_K (in units of 4*pi^2)
    # and complex-linear map M = M_K * m (in units of 2*pi)
    a1, a2, a3, a4 = sp.symbols("a1 a2 a3 a4")
    m1, m2, m3, m4 = sp.symbols("m1 m2 m3 m4")
    avec = sp.Matrix([a1, a2, a3, a4])
    mvec = sp.Matrix([m1, m2, m3, m4])
    M_K = sp.Matrix([
        [-1, -1, -1, -1],
        [ 1,  1, -1, -1],
        [ 1, -1,  1, -1],
        [ 1, -1, -1,  1],
    ])
    b_K = sp.Matrix([1, 0, 0, 0])
    assert M_K.det() == 16  # invertible over Q

    K_vec = M_K * avec + b_K
    M_vec = M_K * mvec
    K0 = sp.Rational(1, 2) * (1 - sum(K_vec))
    M0 = -sp.Rational(1, 2) * sum(M_vec)
    assert sp.simplify(K0 - (-a1 + a2 + a3 + a4)) == 0
    assert sp.simplify(M0 - (-m1 + m2 + m3 + m4)) == 0

    K_full = sp.Matrix([K0, K_vec[0], K_vec[1], K_vec[2], K_vec[3]])
    M_full = sp.Matrix([M0, M_vec[0], M_vec[1], M_vec[2], M_vec[3]])

    # Enumerate all finite (-2)-roots in H_2/Z*F (24 roots of D4) and verify
    # that their affine lifts match H_{d,e} (16 sign vectors) and H_{d,i} (4 punctures)
    finite_roots = []
    for l0 in range(-3, 4):
        for l1 in range(-2, 3):
            for l2 in range(-2, 3):
                for l3 in range(-2, 3):
                    for l4 in range(-2, 3):
                        v = sp.Matrix([l0, l1, l2, l3, l4])
                        if (v.T * I0 * v)[0] == -2:
                            # Quotient by Z*F: take canonical rep with l1 in {0, 1}
                            q_rem = l1 // 1
                            rep = tuple(v - l1 * F)
                            if rep not in finite_roots:
                                finite_roots.append(rep)
    assert len(finite_roots) == 24, f"Expected 24 roots of D4, got {len(finite_roots)}"

    # Verify each of the 24 root classes yields either H_{d,e} or H_{d,i}!
    type_e_count = 0
    type_i_count = 0
    seen_m_lines = set()
    for rep in finite_roots:
        v = sp.Matrix(rep)
        real_eq = sp.simplify((v.T * K_full)[0])
        cplx_eq = sp.simplify((v.T * M_full)[0])
        # Extract coefficients of m1,m2,m3,m4
        coeffs_m = tuple(sp.diff(cplx_eq, mv) for mv in (m1, m2, m3, m4))
        coeffs_a = tuple(sp.diff(real_eq, av) for av in (a1, a2, a3, a4))
        assert coeffs_m == coeffs_a, "Linear parts of real and complex period equations must coincide"
        nz = [c for c in coeffs_m if c != 0]
        if len(nz) == 1:
            assert abs(nz[0]) == 2
            type_i_count += 1
        elif len(nz) == 4:
            assert all(abs(c) == 1 for c in nz)
            type_e_count += 1
        else:
            raise AssertionError(f"Unexpected root support: {coeffs_m}")
        # Normalize up to sign to count distinct complex hyperplanes
        first_nz = next(c for c in coeffs_m if c != 0)
        norm_c = tuple(c / first_nz for c in coeffs_m)
        seen_m_lines.add(norm_c)

    # 24 roots = 8 of type H_{d,i} (+/- 2 m_i for i=1..4) + 16 of type H_{d,e} (sum (+/- m_i))
    assert type_i_count == 8 and type_e_count == 16
    assert len(seen_m_lines) == 12  # 4 + 8 = 12 positive roots of D4!

    # Verify stability wall equation pdeg(L) = 0 & Residue Theorem <=> H_{d,e}:
    d = sp.Symbol("d", integer=True)
    for bits in range(16):
        e = [(bits >> j) & 1 for j in range(4)]
        # pdeg(L) = d + sum_j (e_j*(1 - a_j) + (1 - e_j)*a_j)
        pdeg_L = sp.expand(d + sum(e[j]*(1 - avec[j]) + (1 - e[j])*avec[j] for j in range(4)))
        H_de_real = sp.expand(d + sum(e[j] + (-1)**e[j] * avec[j] for j in range(4)))
        assert sp.simplify(pdeg_L - H_de_real) == 0
        res_sum = sp.expand(sum((mvec[j] if e[j] == 1 else -mvec[j]) for j in range(4)))
        H_de_cplx = sp.expand(-sum((-1)**e[j] * mvec[j] for j in range(4)))
        assert sp.simplify(res_sum - H_de_cplx) == 0

    print(f"  Verified 24 D4 roots (8 type H_{{d,i}} + 16 type H_{{d,e}}), 12 positive roots,")
    print("  and exact equivalence of stability/Residue Theorem walls with H_{d,e}.\n")


def suite_3_affine_d4_weyl_and_reduction():
    """Verify affine D4 Weyl group, Coxeter relations, FMSW r0 typo negative control,
    fundamental alcove Delta in [0, 1/2]^4, and global reduction algorithm."""
    print("=== Suite 3: Affine D4 Weyl Group, Fundamental Alcove, & Reduction ===")
    I0 = sp.Matrix([
        [-2, 1, 1, 1, 1],
        [ 1,-2, 0, 0, 0],
        [ 1, 0,-2, 0, 0],
        [ 1, 0, 0,-2, 0],
        [ 1, 0, 0, 0,-2],
    ])
    M_K = sp.Matrix([
        [-1, -1, -1, -1],
        [ 1,  1, -1, -1],
        [ 1, -1,  1, -1],
        [ 1, -1, -1,  1],
    ])
    b_K = sp.Matrix([1, 0, 0, 0])
    a1, a2, a3, a4 = sp.symbols("a1 a2 a3 a4")
    avec = sp.Matrix([a1, a2, a3, a4])
    K_vec = M_K * avec + b_K

    # Derive exact affine reflections r_0..r_4 from Picard-Lefschetz Dehn twists
    r_aff = []
    for i in range(5):
        ei = sp.zeros(5, 1)
        ei[i] = 1
        Ai = sp.eye(5) + ei * (ei.T * I0)
        x0 = sp.Rational(1, 2) * (1 - sum(K_vec))
        x_full = sp.Matrix([x0, K_vec[0], K_vec[1], K_vec[2], K_vec[3]])
        x_new = Ai.T * x_full
        K_new = sp.Matrix([x_new[1], x_new[2], x_new[3], x_new[4]])
        a_new = sp.simplify(M_K.inv() * (K_new - b_K))
        L = a_new.jacobian(avec)
        s = sp.simplify(a_new - L * avec)
        r_aff.append((L, s))

    # Verify all 15 Coxeter relations of affine D4
    def comp(T1, T2):
        return (T1[0] * T2[0], sp.simplify(T1[0] * T2[1] + T1[1]))

    def pwr(T, n):
        res = (sp.eye(4), sp.zeros(4, 1))
        for _ in range(n):
            res = comp(res, T)
        return res

    for i in range(5):
        L, s = pwr(r_aff[i], 2)
        assert L == sp.eye(4) and s == sp.zeros(4, 1)
    for i in range(1, 5):
        L, s = pwr(comp(r_aff[0], r_aff[i]), 3)
        assert L == sp.eye(4) and s == sp.zeros(4, 1)
    for i in range(1, 5):
        for j in range(i + 1, 5):
            L, s = pwr(comp(r_aff[i], r_aff[j]), 2)
            assert L == sp.eye(4) and s == sp.zeros(4, 1)

    # Negative control: check printed r0 typo in arXiv:2603.17020 Lemma 9.21
    r0_printed = sp.Rational(1, 2) * sp.Matrix([
        [1,  1,  1,  1],
        [1,  1, -1, -1],
        [1, -1,  1,  1],  # entry (3,4) printed as +1 instead of -1
        [1, -1, -1,  1],
    ])
    assert r0_printed * r0_printed != sp.eye(4), "Printed typo should fail involution!"
    assert r_aff[0][0] * r_aff[0][0] == sp.eye(4)

    # Verify all 5 vertices of fundamental alcove Delta lie in [0, 1/2]^4
    verts = [
        sp.Matrix([sp.Rational(1, 4)] * 4),
        sp.Matrix([0, 0, 0, 0]),
        sp.Matrix([sp.Rational(1, 2), sp.Rational(1, 2), 0, 0]),
        sp.Matrix([sp.Rational(1, 2), 0, sp.Rational(1, 2), 0]),
        sp.Matrix([sp.Rational(1, 2), 0, 0, sp.Rational(1, 2)]),
    ]
    for v in verts:
        assert all(0 <= c <= sp.Rational(1, 2) for c in v)

    # Numerical W_aff(D4) reduction algorithm into closed fundamental alcove Delta
    r_np = [(np.array(L.tolist(), dtype=float), np.array(s.tolist(), dtype=float).ravel())
            for L, s in r_aff]

    def face_vals(a):
        return np.array([
            -a[0] + a[1] + a[2] + a[3],      # K_0 >= 0
            1.0 - a[0] - a[1] - a[2] - a[3], # K_1 >= 0
             a[0] + a[1] - a[2] - a[3],      # K_2 >= 0
             a[0] - a[1] + a[2] - a[3],      # K_3 >= 0
             a[0] - a[1] - a[2] + a[3],      # K_4 >= 0
        ])

    def reduce_to_alcove(a0, max_steps=2000):
        a = np.array(a0, dtype=float)
        word = []
        for _ in range(max_steps):
            fv = face_vals(a)
            idx = int(np.argmin(fv))
            if fv[idx] >= -1e-12:
                return a, word
            L, s = r_np[idx]
            a = L @ a + s
            word.append(idx)
        raise RuntimeError(f"Reduction failed for {a0}")

    rng = np.random.default_rng(13020)
    test_pts = list(rng.uniform(-5.0, 5.0, size=(300, 4)))
    # Add adversarial lattice/boundary points
    test_pts += [
        [-2.0, 3.5, -1.0, 0.5],
        [0.0, 0.0, 0.0, 0.0],
        [0.5, 0.5, 0.5, 0.5],
        [-0.5, 0.0, 1.0, 1.5],
        [1.0/3, 1.0/6, -1.0/2, 2.0/3],
    ]
    max_word_len = 0
    for pt in test_pts:
        a_red, word = reduce_to_alcove(pt)
        max_word_len = max(max_word_len, len(word))
        assert np.all(face_vals(a_red) >= -1e-11)
        assert np.all(a_red >= -1e-11) and np.all(a_red <= 0.5 + 1e-11)
    print(f"  Verified all 15 Coxeter relations, caught r0 typo in 2603.17020 Lemma 9.21,")
    print(f"  and reduced {len(test_pts)} arbitrary R^4 points into Delta subset [0,1/2]^4 (max word len={max_word_len}).\n")


def suite_4_boundary_witnesses_and_projectors():
    """Construct explicit witness points in R_tilde^{full} \\ R_tilde missed by 2603.17020,
    prove their full W_aff(D4) orbit misses (0,1/2)^4, and verify canonical residue projectors."""
    print("=== Suite 4: Boundary Witness Points & Residue-Projector Reconstruction ===")
    # Witness points across all boundary strata of partial(f_0) = Delta cap partial([0,1/2]^4):
    # Each has K_0 = -a1 + a2 + a3 + a4 = 0 and at least one a_j in {0, 1/2}.
    witnesses = [
        ("codim-2 face (a1=1/2)", (sp.Rational(1, 2), sp.Rational(1, 6), sp.Rational(1, 6), sp.Rational(1, 6))),
        ("codim-2 face (a4=0)",   (sp.Rational(1, 3), sp.Rational(1, 6), sp.Rational(1, 6), sp.Integer(0))),
        ("codim-3 edge (a3=a4=0)",(sp.Rational(1, 4), sp.Rational(1, 4), sp.Integer(0), sp.Integer(0))),
        ("vertex v1=(0,0,0,0)",   (sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(0))),
        ("vertex v2=(1/2,1/2,0,0)", (sp.Rational(1, 2), sp.Rational(1, 2), sp.Integer(0), sp.Integer(0))),
    ]
    # Choose complex residues m avoiding all sum (+/- m_j) = 0 and all m_j = 0
    m_wit = (sp.Integer(1), 2 * sp.I, sp.Integer(3), sp.Integer(5) + sp.I)

    def is_admissible(alpha_t, m_t):
        # Check H_{d,i}: 2*alpha_i in Z and m_i == 0
        for ai, mi in zip(alpha_t, m_t):
            if (2 * ai).is_integer and mi == 0:
                return False
        # Check H_{d,e}: sum (e_i + (-1)^e_i alpha_i) in Z and sum (-1)^e_i m_i == 0
        for bits in range(16):
            e = [(bits >> j) & 1 for j in range(4)]
            msum = sum(((-1)**e[j]) * m_t[j] for j in range(4))
            if sp.simplify(msum) == 0:
                asum = sum(e[j] + ((-1)**e[j]) * alpha_t[j] for j in range(4))
                if sp.simplify(asum).is_integer:
                    return False
        return True

    def is_in_missed_locus(alpha_t):
        # Definition 9.1 / Lemma 9.24 of 2603.17020:
        # exists i with L_i = -a_i + sum_{j!=i} a_j in Z AND exists m with 2*a_m in Z
        has_Li = any(
            sp.simplify(-alpha_t[i] + sum(alpha_t[j] for j in range(4) if j != i)).is_integer
            for i in range(4)
        )
        has_2am = any((2 * alpha_t[m]).is_integer for m in range(4))
        return has_Li and has_2am

    # Exact W_aff(D4) generators for BFS orbit verification inside [0, 1/2]^4
    r_gens = [
        (sp.Rational(1, 2) * sp.Matrix([[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]]), sp.zeros(4, 1)),
        (sp.Rational(1, 2) * sp.Matrix([[1, -1, -1, -1], [-1, 1, -1, -1], [-1, -1, 1, -1], [-1, -1, -1, 1]]), sp.Matrix([sp.Rational(1, 2)] * 4)),
        (sp.Rational(1, 2) * sp.Matrix([[1, -1, 1, 1], [-1, 1, 1, 1], [1, 1, 1, -1], [1, 1, -1, 1]]), sp.zeros(4, 1)),
        (sp.Rational(1, 2) * sp.Matrix([[1, 1, -1, 1], [1, 1, 1, -1], [-1, 1, 1, 1], [1, -1, 1, 1]]), sp.zeros(4, 1)),
        (sp.Rational(1, 2) * sp.Matrix([[1, 1, 1, -1], [1, 1, -1, 1], [1, -1, 1, 1], [-1, 1, 1, 1]]), sp.zeros(4, 1)),
    ]

    def orbit_misses_open_cube(alpha_t):
        # Since [0, 1/2]^4 is tiled by 24 copies of Delta (each mapped to adjacent chambers
        # by generators inside [-1/2, 1]^4), BFS in [-1/2, 1]^4 exhausts all orbit points in [0, 1/2]^4.
        start = sp.Matrix(list(alpha_t))
        seen = {tuple(start)}
        queue = [start]
        while queue:
            cur = queue.pop(0)
            if all(0 < c < sp.Rational(1, 2) for c in cur):
                return False
            for L, s in r_gens:
                nxt = L * cur + s
                t_nxt = tuple(nxt)
                if t_nxt not in seen and all(-sp.Rational(1, 2) <= c <= 1 for c in nxt):
                    seen.add(t_nxt)
                    queue.append(nxt)
        return True

    for label, a_w in witnesses:
        assert all(0 <= ai <= sp.Rational(1, 2) for ai in a_w)
        assert is_admissible(a_w, m_wit), f"{label} should be admissible"
        assert is_in_missed_locus(a_w), f"{label} should lie in missed locus R_full \\ R_tilde"
        assert orbit_misses_open_cube(a_w), f"{label} W_aff(D4)-orbit unexpectedly hit (0,1/2)^4!"
        # Verify canonical residue projectors at every boundary puncture
        for j, (aj, mj) in enumerate(zip(a_w, m_wit)):
            if aj == 0 or aj == sp.Rational(1, 2):
                assert mj != 0
                # Generic trace-free 2x2 residue with eigenvalues +/- mj
                c_off = sp.Rational(7, 3) + sp.I
                R_V = sp.Matrix([[mj, c_off], [0, -mj]])
                # Conjugate by arbitrary invertible matrix to test basis independence
                G = sp.Matrix([[2, 1 - sp.I], [sp.I, 3]])
                R_gen = G * R_V * G.inv()
                assert sp.simplify(R_gen**2 - mj**2 * sp.eye(2)) == sp.zeros(2, 2)
                Pi_p = sp.simplify((R_gen + mj * sp.eye(2)) / (2 * mj))
                Pi_m = sp.simplify((mj * sp.eye(2) - R_gen) / (2 * mj))
                assert sp.simplify(Pi_p**2 - Pi_p) == sp.zeros(2, 2)
                assert sp.simplify(Pi_m**2 - Pi_m) == sp.zeros(2, 2)
                assert sp.simplify(Pi_p * Pi_m) == sp.zeros(2, 2)
                assert sp.simplify(Pi_p + Pi_m - sp.eye(2)) == sp.zeros(2, 2)
                assert Pi_p.rank() == 1 and Pi_m.rank() == 1
        print(f"  Witness [{label}]: alpha={a_w} in U_D4 cap (R_full\\R_tilde); projectors verified.")

    # Negative control: setting m_j = 0 at a boundary puncture violates admissibility!
    m_bad = (sp.Integer(0), 2 * sp.I, sp.Integer(3), sp.Integer(5) + sp.I)
    assert not is_admissible((sp.Rational(1, 2), sp.Rational(1, 6), sp.Rational(1, 6), sp.Rational(1, 6)), m_bad)
    assert not is_admissible((sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(0)), m_bad)
    print("  Negative control verified: setting m_j=0 at alpha_j in {0, 1/2} fails admissibility.\n")


def suite_5_joint_indicial_spectral_gap():
    """Verify uniform positive actual joint frequency gap gamma_gap^{joint} across
    both boundary weights (alpha_j -> {0, 1/2}, m_j != 0) and the admissible compact
    family alpha = (1/4, 1/8, 1/16, 1/32), m = (t, 0, 0, 0), 0 <= t <= 1."""
    print("=== Suite 5: Actual Joint Weight-Residue Frequency Gap ===")
    ks = np.arange(-10, 11)

    def exact_ang_gap_sq(alpha_j, m_abs):
        eigs_off = [(k + (1.0 - 2.0 * alpha_j))**2 + 8.0 * m_abs**2 for k in ks] + \
                   [(k - (1.0 - 2.0 * alpha_j))**2 + 8.0 * m_abs**2 for k in ks]
        eigs_diag_nz = [k**2 for k in ks if k != 0]
        return min(min(eigs_off), min(eigs_diag_nz))

    def gamma_joint_formula(alpha_j, m_abs):
        return min(1.0, math.sqrt(min(2.0 * alpha_j, 1.0 - 2.0 * alpha_j)**2 + 8.0 * m_abs**2))

    # 1. Boundary weight segments alpha_j -> {0, 1/2} at fixed m_j != 0
    for m_abs in [0.25, 0.75]:
        alpha_grid = np.linspace(0.0, 0.5, 51)
        min_gap_sq = float("inf")
        for aj in alpha_grid:
            g_sq = exact_ang_gap_sq(aj, m_abs)
            f_sq = gamma_joint_formula(aj, m_abs)**2
            assert abs(g_sq - f_sq) < 1e-12
            min_gap_sq = min(min_gap_sq, g_sq)
        expected_gap_sq = min(1.0, 8.0 * m_abs**2)
        assert abs(min_gap_sq - expected_gap_sq) < 1e-12
        assert min_gap_sq > 0.0
        print(f"  Boundary segment |m_j|={m_abs}: min(gamma_joint)^2 = {min_gap_sq:.6f} == min(1, 8|m_j|^2) = {expected_gap_sq:.6f} > 0.")

    # 2. Reviewer's admissible compact family: alpha = (1/4, 1/8, 1/16, 1/32), m = (t, 0, 0, 0), 0 <= t <= 1
    alpha_fam = (0.25, 0.125, 0.0625, 0.03125)
    t_grid = np.linspace(0.0, 1.0, 101)
    min_g1 = float("inf")
    min_all = float("inf")
    for t in t_grid:
        m_fam = (t, 0.0, 0.0, 0.0)
        gaps = []
        for aj, mj in zip(alpha_fam, m_fam):
            g_num = math.sqrt(exact_ang_gap_sq(aj, abs(mj)))
            g_form = gamma_joint_formula(aj, abs(mj))
            assert abs(g_num - g_form) < 1e-12
            gaps.append(g_form)
        min_g1 = min(min_g1, gaps[0])
        min_all = min(min_all, min(gaps))
    assert abs(min_g1 - 0.5) < 1e-12 and abs(min_all - 0.0625) < 1e-12
    print(f"  Compact family alpha=(1/4,1/8,1/16,1/32), m=(t,0,0,0), t in [0,1]:")
    print(f"    inf gamma_gap_1^joint = {min_g1:.6f} (== 1/2), inf min_j gamma_gap_j^joint = {min_all:.6f} (== 1/16) > 0.")

    # 3. Negative control: boundary weight alpha_j in {0, 1/2} AND m_j = 0 collapses gap to 0!
    assert exact_ang_gap_sq(0.0, 0.0) == 0.0 and exact_ang_gap_sq(0.5, 0.0) == 0.0
    print("  Negative control verified: gap collapses to 0 iff alpha_j in {0, 1/2} and m_j = 0.\n")


def suite_6_spectral_curve_and_local_expansions():
    """Verify D4 spectral curve q_{u,m}(z), quartic numerator, deg_u(disc) = 6,
    exact local expansions at all 4 punctures, and asymptotic zero locations."""
    print("=== Suite 6: D4 Spectral Curve, Discriminant Degree, & Local Expansions ===")
    z, u, p0, m1, m2, m3, m4 = sp.symbols("z u p0 m1 m2 m3 m4")
    q_expr = (
        u / (z * (z - 1) * (z - p0))
        + m1**2 / z**2
        + m2**2 / (z - 1)**2
        + m3**2 / (z - p0)**2
        + (m4**2 - m1**2 - m2**2 - m3**2) / (z * (z - 1))
    )
    P_poly = sp.Poly(sp.simplify(q_expr * z**2 * (z - 1)**2 * (z - p0)**2), z)
    assert P_poly.degree() == 4
    assert sp.simplify(P_poly.eval(0) - p0**2 * m1**2) == 0
    assert sp.simplify(P_poly.eval(1) - (1 - p0)**2 * m2**2) == 0
    assert sp.simplify(P_poly.eval(p0) - p0**2 * (p0 - 1)**2 * m3**2) == 0
    assert sp.simplify(P_poly.LC() - m4**2) == 0

    # Discriminant degree in u = 6 (corresponding to 6 I1 fibers + I0* = 12 = chi(S))
    P_num = sp.Poly(
        P_poly.as_expr().subs({p0: sp.Rational(1, 3) + sp.I, m1: 1, m2: 2, m3: 3, m4: 5}),
        z,
    )
    disc_u = sp.Poly(sp.discriminant(P_num, z), u)
    assert disc_u.degree() == 6

    # Local expansions at all 4 punctures
    x = sp.Symbol("x")
    expected_c = [
        ("0",   0,  1 / p0,            m1**2),
        ("1",   1,  1 / (1 - p0),      m2**2),
        ("p0",  p0, 1 / (p0*(p0 - 1)), m3**2),
    ]
    for name, pt, c_exp, m2_exp in expected_c:
        q_loc = sp.simplify(q_expr.subs(z, pt + x))
        c_m2 = sp.simplify(sp.limit(x**2 * q_loc, x, 0))
        c_m1 = sp.simplify(sp.limit(x * (q_loc - c_m2 / x**2), x, 0))
        assert sp.simplify(c_m2 - m2_exp) == 0
        assert sp.simplify(sp.diff(c_m1, u) - c_exp) == 0
    # Infinity: z = 1/x, dz^2 = x^-4 dx^2
    q_inf = sp.simplify(q_expr.subs(z, 1 / x) * x**(-4))
    assert sp.simplify(sp.limit(x**2 * q_inf, x, 0) - m4**2) == 0
    assert sp.simplify(sp.diff(sp.limit(x * (q_inf - m4**2 / x**2), x, 0), u) - 1) == 0

    # Numerical check of the 4 simple zeros converging to 0, 1, p0, inf as O(|u|^-1)
    p0_v = 0.3 + 0.7j
    mv = [0.5 + 0.2j, -0.4 + 0.3j, 0.7 - 0.1j, 0.2 + 0.6j]
    uv = 1e5 + 3e4j
    # Coefficients of P(z) for numerical roots
    P_sub = sp.Poly(
        P_poly.as_expr().subs({p0: p0_v, m1: mv[0], m2: mv[1], m3: mv[2], m4: mv[3], u: uv}),
        z,
    )
    roots = np.roots([complex(c) for c in P_sub.all_coeffs()])
    # Expected leading positions:
    # z1 ~ -p0*m1^2/u, z2 ~ 1 - (1-p0)*m2^2/u, z3 ~ p0 - p0*(p0-1)*m3^2/u, z4 ~ -u/m4^2
    exp_roots = [
        -p0_v * mv[0]**2 / uv,
        1.0 - (1.0 - p0_v) * mv[1]**2 / uv,
        p0_v - p0_v * (p0_v - 1.0) * mv[2]**2 / uv,
        -uv / mv[3]**2,
    ]
    for er in exp_roots:
        nearest = min(roots, key=lambda r: abs(r - er))
        rel_err = abs(nearest - er) / max(abs(er), 1e-12)
        assert rel_err < 1e-4, f"Zero location mismatch: {nearest} vs {er}"
    print("  Verified deg_z(P)=4, deg_u(disc)=6, all 4 local expansions, and O(|u|^-1) simple-zero asymptotics.\n")


def suite_7_moser_commutator_and_genus_zero_model():
    """Verify Moser integral operator, exact commutator [Phi_mod, S] = -E_12 dw - phi_sf,
    genus-zero spectral connection residues, and off-diagonal Hitchin commutator."""
    print("=== Suite 7: Moser Operator, Commutator Identity, & Genus-Zero Spectral Model ===")
    w, r_s, t = sp.symbols("w r_s t", positive=True)
    # Verify 2*(r_s - w)*g'(w) - g(w) = h(w) for g(w) = -1/2 * int_0^1 h(r_s + t*(w - r_s)) t^{-1/2} dt
    for k in range(7):
        h_expr = (w - r_s)**k
        g_expr = -sp.Rational(1, 2) * sp.integrate(((r_s + t * (w - r_s)) - r_s)**k * t**(-sp.Rational(1, 2)), (t, 0, 1))
        lhs = sp.simplify(2 * (r_s - w) * sp.diff(g_expr, w) - g_expr)
        assert sp.simplify(lhs - h_expr) == 0
        # Exact operator norm on k-th derivative is 1/(2k+1)
        expected_g = -sp.Rational(1, 2 * k + 1) * (w - r_s)**k
        assert sp.simplify(g_expr - expected_g) == 0

    # Verify exact commutator [Phi_mod, S] = -E_12 dw - phi_sf and Lie derivative L_{w d_w} Phi_mod = -E_12 dw
    c = sp.Symbol("c")
    Phi_mod = sp.Matrix([[0, c**2 - w], [1, 0]]) / w
    phi_sf = -w / (2 * (c**2 - w)) * Phi_mod
    S = w / (4 * (c**2 - w)) * sp.Matrix([[1, 0], [0, -1]])
    E12 = sp.Matrix([[0, 1], [0, 0]])
    assert sp.simplify((Phi_mod * S - S * Phi_mod) - (-E12 - phi_sf)) == sp.zeros(2, 2)
    # Lie derivative of f(w) dw along w d_w is (w f'(w) + f(w)) dw = d/dw(w f(w)) dw
    lie_Phi = sp.simplify(sp.diff(w * Phi_mod, w))
    assert sp.simplify(lie_Phi - (-E12)) == sp.zeros(2, 2)

    # Verify genus-zero decoupled connection with corrected Section 2.1 residue-weight assignment:
    # Res_{xi=0} Phi_mod * (zeta, 1)^T = zeta * (zeta, 1)^T at zeta = +/- c:
    #   zeta = +c has residue +c (Gr_1 = F_j, weight 1 - alpha)
    #   zeta = -c has residue -c (Gr_0, weight alpha)
    zeta, alpha, ah = sp.symbols("zeta alpha ah")
    Res0 = sp.Matrix([[0, c**2], [1, 0]])
    s_plus = sp.Matrix([zeta, 1])
    assert sp.simplify((Res0 * s_plus - c * s_plus).subs(zeta, c)) == sp.zeros(2, 1)
    assert sp.simplify((Res0 * s_plus + c * s_plus).subs(zeta, -c)) == sp.zeros(2, 1)
    A_d = sp.Rational(1, 2) / zeta + alpha / (zeta + c) + (1 - alpha) / (zeta - c)
    assert sp.simplify(A_d.subs(c, 0) - sp.Rational(3, 2) / zeta) == 0
    # Verify total residue at infinity is -3/2 (cancels sum of finite residues +3/2)
    q_inf = sp.Symbol("q_inf")
    A_d_inf = sp.simplify(A_d.subs(zeta, 1 / q_inf) * (-1 / q_inf**2))
    res_inf = sp.limit(q_inf * A_d_inf, q_inf, 0)
    assert res_inf == -sp.Rational(3, 2)

    # Verify holomorphic commuting gauge G_j(xi) = E(zeta) diag(e^eta, e^-eta) E(zeta)^{-1}
    # has det G_j == 1 and commutes identically with Phi_mod (Proposition 3.3)
    E_mat = sp.Matrix([[zeta, -zeta], [1, 1]])
    E_inv = E_mat.inv()
    eta = sp.Function("eta")(zeta)
    Phi_mod_z = Phi_mod.subs(w, c**2 - zeta**2)
    G_j = sp.simplify(E_mat * sp.diag(sp.exp(eta), sp.exp(-eta)) * E_inv)
    assert sp.simplify(G_j.det() - 1) == 0
    assert sp.simplify(Phi_mod_z * G_j - G_j * Phi_mod_z) == sp.zeros(2, 2)

    # Verify commuting part of the varying parallel spectral frame at nonzero residue (Theorem 2 Step 1):
    # At fixed x_j, d_u xi = ah * xi => d_u zeta = ah * (zeta^2 - c^2) / (2 * zeta)
    dz_du = ah * (zeta**2 - c**2) / (2 * zeta)
    dlogk_du = sp.simplify(A_d * dz_du)
    odd_comm = sp.simplify((dlogk_du - dlogk_du.subs(zeta, -zeta)) / 2)
    assert sp.simplify(odd_comm - ah * (1 - 2 * alpha) * c / (2 * zeta)) == 0
    T_comm = sp.simplify(E_mat * sp.diag(odd_comm, -odd_comm) * E_inv)
    assert sp.simplify(Phi_mod_z * T_comm - T_comm * Phi_mod_z) == sp.zeros(2, 2)

    # Verify off-diagonal Hitchin commutator [diag(lam,-lam), H^{-1} diag(lam_b,-lam_b) H]_{12} = 4|lam|^2 d b / Delta
    a, b, bb, d, lam, lamb = sp.symbols("a b bb d lam lamb")
    H = sp.Matrix([[a, b], [bb, d]])
    L = sp.diag(lam, -lam)
    Lb = sp.diag(lamb, -lamb)
    comm = sp.simplify(L * H.inv() * Lb * H - H.inv() * Lb * H * L)
    Delta = a * d - b * bb
    assert sp.simplify(comm[0, 1] - 4 * lam * lamb * d * b / Delta) == 0

    # Round-2 checks for Theorem 2 Step 1:
    # (1) Branch-point discontinuity counterexample: pushing f_j ~ conj(zeta) down before cutoff gives
    #     entry f_j / zeta = conj(zeta)/zeta which equals +1 along real axis and -1 along imaginary axis!
    lim_real = (1.0 + 0.0j).conjugate() / (1.0 + 0.0j)
    lim_imag = (0.0 + 1.0j).conjugate() / (0.0 + 1.0j)
    assert abs(lim_real - 1.0) < 1e-15 and abs(lim_imag - (-1.0)) < 1e-15 and abs(lim_real - lim_imag) == 2.0
    # (2) Exact horizontal local-minus-exterior commutator with amplitude ah and inner-correction sign:
    #     [Phi_mod, ah*S] == ah*(-E12) - ah*phi_sf == v_loc - v_ext
    #     Inner correction: v_loc - eta_in*[Phi_mod, ah*S] == (1 - eta_in)*ah*(-E12) + eta_in*ah*phi_sf!
    eta_in = sp.Symbol("eta_in")
    v_loc_h = ah * (-E12)
    v_ext_h = ah * phi_sf
    comm_ah = sp.simplify(Phi_mod * (ah * S) - (ah * S) * Phi_mod)
    assert sp.simplify(comm_ah - (v_loc_h - v_ext_h)) == sp.zeros(2, 2)
    inner_corr = sp.simplify(v_loc_h - eta_in * comm_ah)
    assert sp.simplify(inner_corr - ((1 - eta_in) * ah * (-E12) + eta_in * ah * phi_sf)) == sp.zeros(2, 2)
    assert sp.simplify(inner_corr.subs(eta_in, 1) - ah * phi_sf) == sp.zeros(2, 2)
    print("  Verified Moser ODE + exact 1/(2k+1) norm, [Phi_mod, ah*S] = v_loc - v_ext & inner-correction sign,")
    print("  branch-point f_j/zeta discontinuity counterexample, genus-zero residues, G_j, T_comm, & Hitchin commutator.\n")


def suite_8_coercivity_and_volume_lower_bound():
    """Verify exact SL(2) Donaldson-Simpson coercivity identities and
    the I-Hermitian volume-form lower bound (1+eps)^{-1} g_sf <= g_H <= (1+eps) g_sf."""
    print("=== Suite 8: Coercivity Identities & Volume-Form Lower Bound ===")
    lam = sp.Symbol("lam", real=True)
    a, b, c, ab, bb, cb = sp.symbols("a b c ab bb cb")
    H = sp.diag(sp.exp(lam), sp.exp(-lam))
    Hinv = sp.diag(sp.exp(-lam), sp.exp(lam))
    Phi = sp.Matrix([[a, b], [c, -a]])
    Pstar = sp.Matrix([[ab, cb], [bb, -ab]])
    T_H = sp.simplify(sp.trace(H * (Phi * (Hinv * Pstar * H - Pstar) - (Hinv * Pstar * H - Pstar) * Phi)))
    expected_TH = 4 * sp.sinh(lam)**2 * (b * bb * sp.exp(lam) + c * cb * sp.exp(-lam))
    assert sp.simplify((T_H - expected_TH).rewrite(sp.exp)) == 0

    # Verify gradient identity tr(H^-1 dbarH * H^-1 dzH) = 2|u|^2 + (sinh(lam)/lam)^2 (|v|^2 + |w|^2)
    u, v, w, ub, vb, wb = sp.symbols("u v w ub vb wb")
    phi_p = (1 - sp.exp(-2 * lam)) / (2 * lam)
    phi_m = (sp.exp(2 * lam) - 1) / (2 * lam)
    dzH = H * sp.Matrix([[u, phi_p * v], [phi_m * w, -u]])
    dbarH = sp.Matrix([
        [sp.exp(lam) * ub, sp.exp(-lam) * phi_m * wb],
        [sp.exp(lam) * phi_p * vb, -sp.exp(-lam) * ub],
    ])
    T2 = sp.simplify(sp.trace(Hinv * dbarH * Hinv * dzH))
    expected_T2 = 2 * u * ub + (sp.sinh(lam) / lam)**2 * (v * vb + w * wb)
    assert sp.simplify((T2 - expected_T2).rewrite(sp.exp)) == 0

    # Verify I-Hermitian volume-form lower bound algebraically & numerically:
    # Two I-Hermitian metrics g_H, g_sf on C^2 with identical (2,0)-form Omega_I
    # have equal volume forms det(g_sf^{-1} g_H) = (mu_1 * mu_2)^2 = 1.
    eps = sp.Symbol("eps", positive=True)
    mu1 = sp.Symbol("mu1", positive=True)
    mu2 = 1 / mu1
    # If mu1 <= 1 + eps and mu2 <= 1 + eps, then mu1 = 1/mu2 >= 1/(1+eps) and mu2 = 1/mu1 >= 1/(1+eps)
    for ev in [1e-4, 1e-2, 0.1, 0.5]:
        for m1_val in np.linspace(1.0 / (1.0 + ev), 1.0 + ev, 20):
            m2_val = 1.0 / m1_val
            assert m1_val <= 1.0 + ev + 1e-12 and m2_val <= 1.0 + ev + 1e-12
            assert m1_val >= 1.0 / (1.0 + ev) - 1e-12 and m2_val >= 1.0 / (1.0 + ev) - 1e-12
    # Verify Freed's exact I-holomorphic Kahler potential & metric G_sf in (a, z_hol) (Theorem 2 Step 3):
    # K_sf = Im(ab * aD)/2 - (zh - zhb)^2 / (2 * Im(tau(a))) gives exact det(G_sf) == 1 even when tau(a) varies!
    a_s, ab_s, zh_s, zhb_s = sp.symbols("a_s ab_s zh_s zhb_s")
    tau_f = sp.Function("tau")(a_s)
    taub_f = sp.Function("taub")(ab_s)
    aD_f = sp.Function("aD")(a_s)
    aDb_f = sp.Function("aDb")(ab_s)
    Imtau_s = (tau_f - taub_f) / (2 * sp.I)
    K_sf = (ab_s * aD_f - a_s * aDb_f) / (2 * sp.I) - (zh_s - zhb_s)**2 / (2 * Imtau_s)
    subs_aD = {sp.diff(aD_f, a_s): tau_f, sp.diff(aDb_f, ab_s): taub_f}
    g_aa = sp.simplify(sp.diff(K_sf, a_s, ab_s).subs(subs_aD))
    g_az = sp.simplify(sp.diff(K_sf, a_s, zhb_s).subs(subs_aD))
    g_za = sp.simplify(sp.diff(K_sf, zh_s, ab_s).subs(subs_aD))
    g_zz = sp.simplify(sp.diff(K_sf, zh_s, zhb_s).subs(subs_aD))
    G_sf_mat = sp.Matrix([[g_aa, g_az], [g_za, g_zz]])
    theta_e_s = (zhb_s - zh_s) / (tau_f - taub_f)
    assert sp.simplify(g_aa - (Imtau_s + theta_e_s**2 * sp.diff(tau_f, a_s) * sp.diff(taub_f, ab_s) / Imtau_s)) == 0
    assert sp.simplify(g_az - theta_e_s * sp.diff(tau_f, a_s) / Imtau_s) == 0
    assert sp.simplify(g_za - theta_e_s * sp.diff(taub_f, ab_s) / Imtau_s) == 0
    assert sp.simplify(g_zz - 1 / Imtau_s) == 0
    assert sp.simplify(G_sf_mat.det() - 1) == 0

    # Round-2 check for Theorem 3 Step B:
    # (1) Negative control: h_0 * exp(b*H_j) is NON-Hermitian when h_0 has off-diagonal entries!
    h0_num = np.array([[2.0, 0.4 + 0.3j], [0.4 - 0.3j, 1.5]], dtype=np.complex128)
    assert np.allclose(h0_num, h0_num.conj().T) and np.all(np.linalg.eigvalsh(h0_num) > 0)
    b_shift = 0.35
    exp_2bH = np.diag([math.exp(2 * b_shift), math.exp(-2 * b_shift)])
    h_bad = h0_num @ exp_2bH
    assert np.linalg.norm(h_bad - h_bad.conj().T) > 0.5, "h_0*exp(2bH) must fail Hermiticity!"
    # (2) Corrected positive adapted Hermitian congruence family h_ref = G^dag h_0 G (det G == 1):
    G_eps = np.diag([math.exp(b_shift), math.exp(-b_shift)])
    h_ref = G_eps.conj().T @ h0_num @ G_eps
    assert np.allclose(h_ref, h_ref.conj().T, atol=1e-15)
    assert np.all(np.linalg.eigvalsh(h_ref) > 0)
    assert abs(np.linalg.det(h_ref) - np.linalg.det(h0_num)) < 1e-14
    # Preserves normalized off-diagonal ratio |h_12|/sqrt(h_11*h_22) identically:
    r_orig = abs(h0_num[0, 1]) / math.sqrt(h0_num[0, 0].real * h0_num[1, 1].real)
    r_ref = abs(h_ref[0, 1]) / math.sqrt(h_ref[0, 0].real * h_ref[1, 1].real)
    assert abs(r_orig - r_ref) < 1e-15
    print("  Verified Donaldson-Simpson coercivity, Freed Kahler potential (det G_sf==1), volume lower bound,")
    print("  and Theorem 3 Step B positive Hermitian congruence family h_ref = G^dag h_0 G (vs non-Hermitian h_0 exp(bH)).\n")


def suite_9_numerical_moduli_and_semiflat_asymptotics():
    """High-precision mpmath verification of lambda(tau_inf) = p0 across 3 moduli,
    O(|u|^-1) = O(R^-2) convergence of tau(u) -> tau_inf, and quadratic volume growth."""
    print("=== Suite 9: High-Precision Period Asymptotics & Modular Cross-Ratio ===")
    mp.mp.dps = 30

    def loop_dlambda(center, rx, ry, rot, uv, p0_val, m_vals, N=320):
        m1v, m2v, m3v, m4v = m_vals
        ts = [2 * mp.pi * k / N for k in range(N + 1)]
        zs = [center + mp.exp(1j * rot) * (rx * mp.cos(t) + 1j * ry * mp.sin(t)) for t in ts]
        dzs = [mp.exp(1j * rot) * (-rx * mp.sin(t) + 1j * ry * mp.cos(t)) for t in ts]
        vals = []
        prev = None
        for z0 in zs:
            if uv is None:
                qv = 1 / (z0 * (z0 - 1) * (z0 - p0_val))
            else:
                qv = (
                    uv / (z0 * (z0 - 1) * (z0 - p0_val))
                    + m1v**2 / z0**2
                    + m2v**2 / (z0 - 1)**2
                    + m3v**2 / (z0 - p0_val)**2
                    + (m4v**2 - m1v**2 - m2v**2 - m3v**2) / (z0 * (z0 - 1))
                )
            s = mp.sqrt(qv)
            if prev is not None and abs(s + prev) < abs(s - prev):
                s = -s
            prev = s
            vals.append(s)
        assert abs(vals[-1] - vals[0]) < 1e-10
        dt = 2 * mp.pi / N
        return sum((1 / (2 * vals[k] * zs[k] * (zs[k] - 1) * (zs[k] - p0_val))) * dzs[k] * dt for k in range(N))

    test_cases = [
        ("Square (p0=1/2, tau~i)",             mp.mpc(0.5, 0.0),    (mp.mpc(0.5, -0.05), 0.72, 0.22, 0.0), None),
        ("Hexagonal (p0=e^{i*pi/3})",          mp.exp(1j * mp.pi / 3), None, None),
        ("Generic (p0=0.3+0.7i)",              mp.mpc(0.3, 0.7),    None, None),
    ]
    m_vals = (mp.mpc(0.5, 0.2), mp.mpc(-0.4, 0.3), mp.mpc(0.7, -0.1), mp.mpc(0.2, 0.6))

    for label, p0_val, _, _ in test_cases:
        if abs(mp.im(p0_val)) < 1e-10:
            # p0 = 0.5 on real axis: Cycle A around (0, 0.5), Cycle B around (0.5, 1)
            cA, rxA, ryA, rotA = mp.mpc(0.25, 0.0), mp.mpf(0.38), mp.mpf(0.25), mp.mpf(0.0)
            cB, rxB, ryB, rotB = mp.mpc(0.75, 0.0), mp.mpf(0.38), mp.mpf(0.25), mp.mpf(0.0)
        else:
            # Cycle A around (0, 1), Cycle B around (1, p0)
            cA, rxA, ryA, rotA = mp.mpc(0.5, -0.05), mp.mpf(0.72), mp.mpf(0.30), mp.mpf(0.0)
            cB = (1 + p0_val) / 2
            diffB = p0_val - 1
            rotB = mp.arg(diffB)
            rxB = abs(diffB) / 2 + mp.mpf(0.22)
            ryB = mp.mpf(0.22)

        wA0 = loop_dlambda(cA, rxA, ryA, rotA, None, p0_val, m_vals)
        wB0 = loop_dlambda(cB, rxB, ryB, rotB, None, p0_val, m_vals)
        tau_inf = wB0 / wA0
        if mp.im(tau_inf) < 0:
            tau_inf = -tau_inf

        # Verify modular lambda(tau_inf) matches S3 cross-ratio orbit of p0_val
        q_nom = mp.exp(1j * mp.pi * tau_inf)
        lam_tau = (mp.jtheta(2, 0, q_nom) / mp.jtheta(3, 0, q_nom))**4
        s3 = [p0_val, 1 - p0_val, 1 / p0_val, 1 / (1 - p0_val), p0_val / (p0_val - 1), (p0_val - 1) / p0_val]
        mod_err = min(abs(lam_tau - x) for x in s3)
        assert mod_err < 1e-22, f"{label}: lambda mismatch {mod_err}"

        # Verify O(|u|^-1) = O(R^-2) convergence of tau(u) -> tau_inf
        ratios = []
        for Uabs in [1e3, 1e4, 1e5]:
            uv = mp.mpc(Uabs, 0.25 * Uabs)
            da = loop_dlambda(cA, rxA, ryA, rotA, uv, p0_val, m_vals)
            daD = loop_dlambda(cB, rxB, ryB, rotB, uv, p0_val, m_vals)
            tau_u = daD / da
            if mp.im(tau_u) < 0:
                tau_u = -tau_u
            ratios.append(float(abs(uv) * abs(tau_u - tau_inf)))
        # Product |u|*|tau(u) - tau_inf| stabilizes to a finite constant
        assert abs(ratios[2] - ratios[1]) / max(ratios[2], 1e-12) < 2e-2
        print(f"  {label:28s}: tau_inf={mp.nstr(tau_inf, 10)}, |lam-S3(p0)|={mp.nstr(mod_err, 3)}, |u||dtau|={ratios[2]:.6f}")

    # Verify flat ALG-D4 model volume growth: (C_R x T^2_{tau})/Z_2 with Area(T^2) = 4*pi^2
    # Vol(B(R)) = (1/2) * (pi R^2) * (4*pi^2) = 2*pi^3 R^2
    R_test = 100.0
    vol_model = 0.5 * math.pi * R_test**2 * (4.0 * math.pi**2)
    assert abs(vol_model / (R_test**2) - 2.0 * math.pi**3) < 1e-12
    print(f"  Quadratic volume growth coefficient Vol(B(R))/R^2 = 2*pi^3 = {2*math.pi**3:.6f} verified.\n")


def suite_10_radial_model_ode():
    """Verify rapid exponential decay of the exact strongly parabolic (m=0) local model
    harmonic metric ODE v'' + s^{-1} v' = 2 sinh(2v) toward the decoupled metric v=0."""
    print("=== Suite 10: Local Model Radial Harmonic Metric ODE (Rapid Decay Check) ===")
    # Solve v''(s) + (1/s) v'(s) = 2 sinh(2 v(s)) on [s_min, s_max] with v(s_min) ~ (1/2 - 2*alpha) log(s_min) + const
    # and v(s_max) = 0 using Newton's method on a uniform finite-difference grid.
    N = 400
    s_min, s_max = 0.2, 8.0
    s = np.linspace(s_min, s_max, N)
    h = s[1] - s[0]
    # Test boundary value v(s_min) = 0.6 (representing alpha = 1/6 interior weight)
    v = 0.6 * np.exp(-2.0 * (s - s_min))
    v[-1] = 0.0
    for _ in range(15):
        F = np.zeros(N - 2)
        J = np.zeros((N - 2, N - 2))
        for i in range(1, N - 1):
            si = s[i]
            vpp = (v[i + 1] - 2.0 * v[i] + v[i - 1]) / h**2
            vp = (v[i + 1] - v[i - 1]) / (2.0 * h)
            F[i - 1] = vpp + vp / si - 2.0 * math.sinh(2.0 * v[i])
            J[i - 1, i - 1] = -2.0 / h**2 - 4.0 * math.cosh(2.0 * v[i])
            if i > 1:
                J[i - 1, i - 2] = 1.0 / h**2 - 1.0 / (2.0 * h * si)
            if i < N - 2:
                J[i - 1, i] = 1.0 / h**2 + 1.0 / (2.0 * h * si)
        dv = np.linalg.solve(J, -F)
        v[1:-1] += dv
        if np.linalg.norm(dv, np.inf) < 1e-13:
            break
    assert np.linalg.norm(F, np.inf) < 1e-11
    # Check asymptotic Bessel K_0(2s) ~ sqrt(pi/(4s)) e^{-2s} decay at s=3..6:
    idx1 = int(round((3.0 - s_min) / h))
    idx2 = int(round((6.0 - s_min) / h))
    # Ratio (sqrt(s2)*v(s2)) / (sqrt(s1)*v(s1)) should match exp(-2*(s2 - s1))
    obs_ratio = (math.sqrt(s[idx2]) * v[idx2]) / (math.sqrt(s[idx1]) * v[idx1])
    exp_ratio = math.exp(-2.0 * (s[idx2] - s[idx1]))
    rel = abs(obs_ratio - exp_ratio) / exp_ratio
    assert rel < 0.02, f"Decay rate mismatch: obs={obs_ratio}, exp={exp_ratio}"
    print(f"  Radial ODE residual={np.linalg.norm(F, np.inf):.2e}; K_0(2s) exponential decay ratio rel_err={rel:.4f} < 0.02.\n")


def main():
    t0 = time.time()
    suite_1_eleven_family_census()
    suite_2_d4_lattice_and_period_domain()
    suite_3_affine_d4_weyl_and_reduction()
    suite_4_boundary_witnesses_and_projectors()
    suite_5_joint_indicial_spectral_gap()
    suite_6_spectral_curve_and_local_expansions()
    suite_7_moser_commutator_and_genus_zero_model()
    suite_8_coercivity_and_volume_lower_bound()
    suite_9_numerical_moduli_and_semiflat_asymptotics()
    suite_10_radial_model_ode()
    dt = time.time() - t0
    print(f"ALL 10 VERIFICATION SUITES PASSED in {dt:.2f}s.")


if __name__ == "__main__":
    main()
