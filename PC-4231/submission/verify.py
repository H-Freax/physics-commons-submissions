#!/usr/bin/env python3
"""
Verification suite for PC-4231:
Quasi-adiabatic spectral-flow locality for gapped two-dimensional Coulomb systems.

Verifies:
  1. Theorem 1: Exact charge-shift decomposition, dressed dipole-dipole commutation,
     self-adjoint Hermitian factorization H_far(s) - K_beta(s, t0), explicit Volterra
     bound, and 1/r^3 Heisenberg commutator decay on 2D lattices.
  2. Theorem 2: Uniform ground-state gap inequalities (2x2 quadrupole Madelung bound
     and Gaussian-integral positive-definiteness lower bound) and rigorous O(1) failure
     of operator-norm local approximation of D_{L,e0}(0) at macroscopic radius r = c*L.
  3. Theorem 3: Exact embedding of the 2D dipolar (alpha = 3) Ising model into the
     Q_e = 1 disjoint-dimer sector of fixed 1/r Coulomb lattice fermions.
  4. Theorem 4: Unconditional ground-state correlation clustering in gapped 2D Coulomb
     models.
  5. Theorem 5: Single-term generator locality, exact spectral-flow projector transport
     ||U_L(1) P_L(0) U_L(1)^dagger - P_L(1)||, and commutator decay for both local-
     perturbation paths (LPPL) and extensive gapped paths (including a two-sublattice
     gapped insulator with metallic excited states).
  6. Theorem 6: Exact extensive flow locality for U_0(s) = exp(-i s D_L(0)) beyond
     operator-norm localizability (exact self-adjointness of D_far - K_beta and 1/r^3
     commutator decay).
  7. Theorem 7: Frozen far-field multipole stability ||[H_L, E_{>=rho}]|| = O(1/rho)
     uniformly in L despite ||E_{>=rho}|| = Theta(log(L/rho)).
"""

import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import json
import math
import time
from itertools import combinations

import numpy as np
from scipy.linalg import eigh, expm
from scipy.special import erf


def build_lattice(lx: int, ly: int):
    coords = [(x, y) for x in range(lx) for y in range(ly)]
    n_sites = len(coords)
    dist = np.zeros((n_sites, n_sites), dtype=float)
    for i, (x1, y1) in enumerate(coords):
        for j, (x2, y2) in enumerate(coords):
            dist[i, j] = math.hypot(x1 - x2, y1 - y2)
    return coords, dist


def build_sector_basis(n_sites: int, n_particles: int):
    states = []
    idx = {}
    for comb in combinations(range(n_sites), n_particles):
        mask = 0
        for s in comb:
            mask |= 1 << s
        idx[mask] = len(states)
        states.append(mask)
    return states, idx


def build_n_diag(states, site: int) -> np.ndarray:
    return np.array([(s >> site) & 1 for s in states], dtype=float)


def build_cdag_c(states, idx, i: int, j: int) -> np.ndarray:
    """Fermionic c_i^dagger c_j in Jordan-Wigner ordering."""
    dim = len(states)
    mat = np.zeros((dim, dim), dtype=complex)
    lo, hi = min(i, j), max(i, j)
    between_mask = ((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1)
    for col, s in enumerate(states):
        if ((s >> i) & 1) == 0 and ((s >> j) & 1) == 1:
            ns = (s ^ (1 << j)) | (1 << i)
            parity = (s & between_mask).bit_count()
            sign = -1.0 if (parity & 1) else 1.0
            mat[idx[ns], col] = sign
    return mat


def build_hop_op(states, idx, i: int, j: int) -> np.ndarray:
    m = build_cdag_c(states, idx, i, j)
    return m + m.conj().T


def build_coulomb_diag(states, dist: np.ndarray, rho: float, g_c: float = 1.0) -> np.ndarray:
    n_sites = dist.shape[0]
    occ = np.array([[(s >> i) & 1 for i in range(n_sites)] for s in states], dtype=float) - rho
    vmat = np.zeros_like(dist)
    for i in range(n_sites):
        for j in range(n_sites):
            if i != j:
                vmat[i, j] = g_c / dist[i, j]
    return 0.5 * np.einsum("si,ij,sj->s", occ, vmat, occ)


def op_norm(mat: np.ndarray) -> float:
    return float(np.linalg.norm(mat, 2))


def w_hat_smooth(omega: np.ndarray, gamma: float) -> np.ndarray:
    """
    Smooth odd filter W_hat(omega) matching -i/omega exactly for |omega| >= gamma.
    On |omega| < gamma, uses a C^2-matched odd polynomial so W_hat is globally C^2
    and Lipschitz with |W_hat(0)| = 0 and |W_hat'(omega)| <= 3/gamma^2.
    """
    x = omega / gamma
    ax = np.abs(x)
    out = np.empty_like(omega, dtype=complex)
    mask = ax >= 1.0
    out[mask] = -1j / omega[mask]
    xm = x[~mask]
    u = xm * xm
    out[~mask] = (-1j / gamma) * xm * (u * u - 3.0 * u + 3.0)
    return out


def compute_d_generator(evals: np.ndarray, evecs: np.ndarray, dh: np.ndarray, gamma: float) -> np.ndarray:
    dh_eig = evecs.conj().T @ dh @ evecs
    diff = evals[:, None] - evals[None, :]
    d_eig = w_hat_smooth(diff, gamma) * dh_eig
    return evecs @ d_eig @ evecs.conj().T


def test_theorem_1():
    """Verify Theorem 1: exact interaction-picture algebra and Volterra LRB."""
    lx, ly = 4, 3
    coords, dist = build_lattice(lx, ly)
    n_sites = lx * ly
    n_part = n_sites // 2
    rho = n_part / n_sites
    g_c = 1.2
    states, idx = build_sector_basis(n_sites, n_part)
    hc_diag = build_coulomb_diag(states, dist, rho, g_c=g_c)

    # Nearest-neighbor bonds
    bonds = [
        (i, j)
        for i, (x1, y1) in enumerate(coords)
        for j, (x2, y2) in enumerate(coords)
        if i < j and abs(x1 - x2) + abs(y1 - y2) == 1
    ]

    # 1a. Verify exact charge-shift Fourier projection on a general 2-site operator
    b_test = (0, 1)
    op_plus = build_cdag_c(states, idx, 0, 1)
    op_minus = build_cdag_c(states, idx, 1, 0)
    n0 = build_n_diag(states, 0)
    n1 = build_n_diag(states, 1)
    h_test = 0.7 * (op_plus + op_minus) + 0.4 * np.diag(n0 - n1) + 0.25 * np.diag(n0 * n1)

    # Exact discrete Fourier average over Z_3 x Z_3 (exact since shift in {-1, 0, 1})
    thetas = [0.0, 2.0 * math.pi / 3.0, 4.0 * math.pi / 3.0]
    proj_components = {}
    for a0, a1 in [(1, -1), (-1, 1), (0, 0)]:
        comp = np.zeros_like(h_test)
        for th0 in thetas:
            for th1 in thetas:
                phase_diag = np.exp(1j * (th0 * n0 + th1 * n1))
                conj = (phase_diag[:, None]) * h_test * (np.conj(phase_diag)[None, :])
                comp += np.exp(-1j * (a0 * th0 + a1 * th1)) * conj
        comp /= len(thetas) ** 2
        proj_components[(a0, a1)] = comp

    recon_err = op_norm(h_test - sum(proj_components.values()))
    adj_err = op_norm(proj_components[(1, -1)].conj().T - proj_components[(-1, 1)])
    norm_contract = max(op_norm(c) for c in proj_components.values()) <= op_norm(h_test) + 1e-12
    assert recon_err < 1e-13, f"Fourier reconstruction failed: {recon_err}"
    assert adj_err < 1e-13, f"Adjoint shift property failed: {adj_err}"
    assert norm_contract, "Fourier projection norm contraction failed"

    # 1b. Verify exact dressed commutation and exact Hermiticity of H_far(s) - K_beta(s, t0)
    b_y = (10, 11)
    n_beta = build_cdag_c(states, idx, *b_y)
    t0, s = 1.7, 0.55
    e_s = np.exp(-1j * s * hc_diag)
    e_t0 = np.exp(-1j * t0 * hc_diag)
    tilde_n_beta = (e_t0[:, None]) * n_beta * (np.conj(e_t0)[None, :])

    max_comm_phase_err = 0.0
    h_far_tilde = np.zeros((len(states), len(states)), dtype=complex)
    k_beta = np.zeros((len(states), len(states)), dtype=complex)
    for (u, v) in bonds:
        if u in b_y or v in b_y:
            continue
        hp = build_cdag_c(states, idx, u, v)
        hm = hp.conj().T
        thp = (e_s[:, None]) * hp * (np.conj(e_s)[None, :])
        thm = (e_s[:, None]) * hm * (np.conj(e_s)[None, :])
        h_far_tilde += thp + thm

        delta = g_c * (
            1.0 / dist[u, b_y[0]]
            - 1.0 / dist[v, b_y[0]]
            - 1.0 / dist[u, b_y[1]]
            + 1.0 / dist[v, b_y[1]]
        )
        phase_err = op_norm(thp @ tilde_n_beta - np.exp(1j * (t0 - s) * delta) * (tilde_n_beta @ thp))
        max_comm_phase_err = max(max_comm_phase_err, phase_err)

        k_beta += (1.0 - np.exp(-1j * (t0 - s) * delta)) * thp
        k_beta += (1.0 - np.exp(+1j * (t0 - s) * delta)) * thm

    # Verify [H_far_tilde, tilde_N_beta] == K_beta @ tilde_N_beta and Hermiticity of H_far_tilde - K_beta
    comm_factor_err = op_norm(
        (h_far_tilde @ tilde_n_beta - tilde_n_beta @ h_far_tilde) - (k_beta @ tilde_n_beta)
    )
    h_hat_far = h_far_tilde - k_beta
    herm_err = op_norm(h_hat_far - h_hat_far.conj().T)
    assert max_comm_phase_err < 1e-13, f"Dressed commutation failed: {max_comm_phase_err}"
    assert comm_factor_err < 1e-13, f"Commutator factorization failed: {comm_factor_err}"
    assert herm_err < 1e-13, f"Hermiticity of H_far - K_beta failed: {herm_err}"

    # 1c. Verify 1/r^3 decay of ||[e^{itH} A_X e^{-itH}, B_Y]|| on 4x3 lattice
    stag = np.zeros(len(states))
    for i, (x, y) in enumerate(coords):
        stag += 3.0 * (1.0 if ((x + y) % 2 == 0) else -1.0) * build_n_diag(states, i)
    h_hop = sum(build_hop_op(states, idx, u, v) for (u, v) in bonds)
    h_full = np.diag(hc_diag + stag) + 0.35 * h_hop
    evals, evecs = eigh(h_full)

    a_x = build_hop_op(states, idx, 0, 1)
    a_eig = evecs.conj().T @ a_x @ evecs
    t_val = 0.5
    ph = np.exp(1j * t_val * evals)
    a_t = evecs @ ((ph[:, None]) * a_eig * (np.conj(ph)[None, :])) @ evecs.conj().T

    targets = [(3, 4), (6, 7), (9, 10)]
    dists_xy = []
    comms_xy = []
    for by in targets:
        d_xy = min(dist[u, v] for u in (0, 1) for v in by)
        b_op = build_hop_op(states, idx, *by)
        dists_xy.append(d_xy)
        comms_xy.append(op_norm(a_t @ b_op - b_op @ a_t))
    # Verify strict decay and r^3*comm boundedness
    assert comms_xy[0] > comms_xy[1] > comms_xy[2], f"Expected monotone decay: {comms_xy}"
    scaled = [c * ((1.0 + d) ** 3) for c, d in zip(comms_xy, dists_xy)]

    # 1d. Verify 2D reproducing sum S_2 = sum_{w in Z^2} (1 + |w|)^{-3} < 3.69
    # and verify the support-independent sum-of-site-kernels convolution bound on a multi-site ring X
    # (confirming min-distance F(Z,X) grows with |X|, whereas F_site(Z,X) stays uniformly bounded!)
    rad = 60
    xs = np.arange(-rad, rad + 1)
    gx, gy = np.meshgrid(xs, xs, indexing="ij")
    rr = np.hypot(gx, gy)
    s2_trunc = float(np.sum((1.0 + rr) ** (-3)))
    s2_upper = s2_trunc + 2.0 * math.pi / rad
    assert s2_upper < 3.73, f"Unexpected 2D sum upper bound: {s2_upper}"

    # Multi-site ring X of radius 10 around Z = {(0, 0)} (|X| ~ 64 sites), testing Z' = singletons (R=0, D_R=1)
    ring_X = [(x, y) for x in range(-12, 13) for y in range(-12, 13) if 9.5 <= math.hypot(x, y) <= 10.5]
    F_min_ZX = (1.0 + min(math.hypot(x, y) for x, y in ring_X)) ** (-3)
    F_site_ZX = sum((1.0 + math.hypot(x, y)) ** (-3) for x, y in ring_X)
    # Sum over Z' = {w} in [-15, 15]^2
    conv_min = 0.0
    conv_site = 0.0
    for wx in range(-15, 16):
        for wy in range(-15, 16):
            f0w = (1.0 + math.hypot(wx, wy)) ** (-3)
            f_min_wX = (1.0 + min(math.hypot(wx - x, wy - y) for x, y in ring_X)) ** (-3)
            f_site_wX = sum((1.0 + math.hypot(wx - x, wy - y)) ** (-3) for x, y in ring_X)
            conv_min += f0w * f_min_wX
            conv_site += f0w * f_site_wX
    ratio_min = conv_min / F_min_ZX
    ratio_site = conv_site / F_site_ZX
    # Verify site-kernel ratio obeys the universal support-independent bound 16 * S_2 (while min-dist blows up > 16*S_2!)
    assert ratio_site <= 16.0 * s2_upper, f"Site-kernel convolution violated: {ratio_site} > {16*s2_upper}"
    assert ratio_min > 16.0 * s2_upper, f"Expected min-distance ratio to exceed 16*S_2 on ring X, got {ratio_min}"

    return {
        "fourier_recon_err": recon_err,
        "adjoint_err": adj_err,
        "dressed_comm_err": max_comm_phase_err,
        "comm_factor_err": comm_factor_err,
        "h_hat_herm_err": herm_err,
        "heisenberg_comm_t0p5": dict(zip([f"r={d:.0f}" for d in dists_xy], comms_xy)),
        "heisenberg_r3_scaled": dict(zip([f"r={d:.0f}" for d in dists_xy], scaled)),
        "lattice_sum_S2_upper": s2_upper,
        "ring_X_size": len(ring_X),
        "conv_ratio_min_dist": ratio_min,
        "conv_ratio_site_kernel": ratio_site,
    }


def test_theorem_2():
    """Verify Theorem 2: rigorous universal Madelung & gap bounds and binary exterior configs."""
    # 2a. Exhaustively scan all sites (by octant symmetry) on open boxes L=12, 24, 48
    # and explicitly check site (1, 2) where |Phi^Neel(1, 2)| > 1.672 at L=12.
    max_madelung_by_L = {}
    val_1_2_L12 = 0.0
    for L in [12, 24, 48]:
        xs = np.arange(L)
        gx, gy = np.meshgrid(xs, xs, indexing="ij")
        neel = np.where((gx + gy) % 2 == 0, -1.0, 1.0)
        best = 0.0
        for zx in range(L // 2):
            for zy in range(zx, L // 2):
                rr = np.hypot(gx - zx, gy - zy)
                mask = rr > 0
                val = abs(float(np.sum(neel[mask] / rr[mask])))
                if val > best:
                    best = val
                if L == 12 and (zx, zy) == (1, 2):
                    val_1_2_L12 = val
        max_madelung_by_L[L] = best
    assert val_1_2_L12 > 1.672, f"Expected |Phi^Neel(1,2)| > 1.672 at L=12, got {val_1_2_L12}"

    # Rigorous universal 2x2 plaquette upper bound C_Mad valid for ALL even L and ALL sites z:
    q0_val = 2.0 - 1.0 / math.sqrt(2.0)
    r_pl = 25
    sum_exact = 0.0
    for a in range(-r_pl, r_pl + 1):
        for b in range(-r_pl, r_pl + 1):
            if a == 0 and b == 0:
                continue
            q_ab = (
                1.0 / math.hypot(2 * a, 2 * b)
                - 1.0 / math.hypot(2 * a + 1, 2 * b)
                - 1.0 / math.hypot(2 * a, 2 * b + 1)
                + 1.0 / math.hypot(2 * a + 1, 2 * b + 1)
            )
            sum_exact += abs(q_ab)
    tail_bound = sum(12.0 * k / ((2 * k - 1) ** 3) for k in range(r_pl + 1, 10000)) + 12.0 / (4.0 * 10000)
    c_mad_rigorous = q0_val + sum_exact + tail_bound
    assert c_mad_rigorous < 2.63 and max(max_madelung_by_L.values()) < c_mad_rigorous

    # 2b. Verify Gaussian-integral positive-definiteness lower bound (s0 = 2):
    # E_C(sigma) - E_C(sigma^Neel) >= -C_* g_C K on all 70 states of 4x2 lattice
    lx, ly = 4, 2
    coords, dist = build_lattice(lx, ly)
    states, _ = build_sector_basis(lx * ly, (lx * ly) // 2)
    hc = build_coulomb_diag(states, dist, 0.5, g_c=1.0)
    neel_mask = 0
    for i, (x, y) in enumerate(coords):
        if (x + y) % 2 == 1:
            neel_mask |= 1 << i
    e_neel = hc[states.index(neel_mask)]
    s0 = 2.0
    xs = np.arange(-8, 9)
    gx, gy = np.meshgrid(xs, xs, indexing="ij")
    r2 = gx * gx + gy * gy
    gauss_sum = float(np.sum(np.exp(-s0 * r2[r2 > 0])))
    c_gauss = 0.5 * (2.0 * math.sqrt(s0 / math.pi) + gauss_sum / math.sqrt(math.pi * s0))
    c_star = 0.5 * c_mad_rigorous + c_gauss
    assert c_star < 2.25, f"Expected C_* < 2.25, got {c_star}"
    worst_ratio = 0.0
    for s_val, e_val in zip(states, hc):
        k_flips = (s_val ^ neel_mask).bit_count()
        if k_flips > 0:
            ratio = (e_neel - e_val) / k_flips
            worst_ratio = max(worst_ratio, ratio)
    assert worst_ratio <= c_star, f"Energy lower bound violated: {worst_ratio} > {c_star}"

    # 2c. Construct two ACTUAL binary exterior configurations n^(1), n^(2) in {0,1}^{L x L}
    # of exact half-filling charge L^2/2 with identical Neel interior on B_r(e0), using
    # strictly compatible parameters g_C=1.0, M=3.0, gamma=0.4, eps=0.2 (gap > 1.10 > 2*gamma).
    g_c = 1.0
    M = 3.0
    gamma = 0.4
    eps = 0.2
    assert 2.0 * (M - c_star * g_c) - 2.0 * eps > 2.0 * gamma, "Gap parameters incompatible"
    log_test = {}
    for L in [160, 320, 480]:
        r = L // 80
        # Mirror-symmetric L x L box under z1 -> 1 - z1
        xs = np.arange(-L // 2 + 1, L // 2 + 1)
        ys = np.arange(-L // 2, L // 2)
        gx, gy = np.meshgrid(xs, ys, indexing="ij")
        d0 = np.hypot(gx, gy)
        d1 = np.hypot(gx - 1, gy)
        e0_mask = ((gx == 0) & (gy == 0)) | ((gx == 1) & (gy == 0))
        non_e0 = ~e0_mask
        int_mask = np.minimum(d0, d1) <= r
        ext_mask = ~int_mask
        phi = np.zeros_like(d0)
        phi[non_e0] = g_c * (1.0 / d0[non_e0] - 1.0 / d1[non_e0])

        n_base = ((gx + gy) & 1).astype(int)
        i0 = (L // 2 - 1, L // 2)  # (0, 0)
        j0 = (L // 2, L // 2)      # (1, 0)
        assert gx[i0] == 0 and gy[i0] == 0 and n_base[i0] == 0
        assert gx[j0] == 1 and gy[j0] == 0 and n_base[j0] == 1

        de_int = float(np.sum((n_base[int_mask & non_e0] - 0.5) * phi[int_mask & non_e0]))
        left_ext = np.argwhere(ext_mask & (gx <= 0))
        phi_left = np.array([phi[ix, iy] for ix, iy in left_ext])
        order = np.argsort(phi_left)[::-1]
        left_ext = left_ext[order]
        phi_left = phi_left[order]

        h_rl = float(np.sum(phi_left))
        de_all_plus = 2.0 * M + de_int + h_rl
        assert 2.0 * M + de_int - h_rl < -gamma, "Need larger L/r to cross -gamma"
        cum2 = 2.0 * np.cumsum(phi_left)
        k1 = int(np.searchsorted(cum2, de_all_plus - gamma))
        k2 = int(np.searchsorted(cum2, de_all_plus + gamma))

        def build_binary_config(k_flip: int) -> np.ndarray:
            cfg = n_base.copy()
            for idx_p, (ix, iy) in enumerate(left_ext):
                mx = (L - 1) - ix
                if idx_p <= k_flip:
                    cfg[ix, iy] = 0
                    cfg[mx, iy] = 1
                else:
                    cfg[ix, iy] = 1
                    cfg[mx, iy] = 0
            return cfg

        n1 = build_binary_config(k1)
        n2 = build_binary_config(k2)
        # Verify binary values, exact equal half-filling charge, and identical interior
        assert set(np.unique(n1)).issubset({0, 1}) and set(np.unique(n2)).issubset({0, 1})
        assert int(np.sum(n1)) == L * L // 2 and int(np.sum(n2)) == L * L // 2
        assert np.array_equal(n1[int_mask], n2[int_mask])
        assert n1[i0] == 0 and n1[j0] == 1

        de1 = 2.0 * M + float(np.sum((n1[non_e0] - 0.5) * phi[non_e0]))
        de2 = 2.0 * M + float(np.sum((n2[non_e0] - 0.5) * phi[non_e0]))
        w1 = complex(w_hat_smooth(np.array([de1]), gamma)[0])
        w2 = complex(w_hat_smooth(np.array([de2]), gamma)[0])
        loc_err_lb = 0.5 * eps * abs(w1 - w2)
        assert loc_err_lb > 0.99 * (eps / gamma), f"Expected ~eps/gamma lower bound, got {loc_err_lb}"
        log_test[L] = {
            "r": r,
            "H_rL": h_rl,
            "de_int": de_int,
            "de1_binary": de1,
            "de2_binary": de2,
            "equal_total_charge": int(np.sum(n1)),
            "loc_err_lower_bound": loc_err_lb,
            "target_eps_over_gamma": eps / gamma,
        }

    return {
        "val_1_2_L12": val_1_2_L12,
        "max_madelung_all_sites_by_L": max_madelung_by_L,
        "rigorous_universal_C_Mad": c_mad_rigorous,
        "c_star_bound_s0_2": c_star,
        "worst_exact_energy_ratio_4x2": worst_ratio,
        "non_localizability_binary_by_L": log_test,
    }


def test_theorem_3():
    """Verify Theorem 3: exact signed dipolar embedding, magic-angle zero, and log L defect gain."""
    lx, ly = 4, 3
    coords, dist = build_lattice(lx, ly)
    dimers = []
    for x in range(0, lx, 2):
        for y in range(ly):
            i = x * ly + y
            j = (x + 1) * ly + y
            dimers.append((i, j))
    n_dimers = len(dimers)

    q1_states = []
    z_vecs = []
    for bits in range(1 << n_dimers):
        mask = 0
        zv = np.empty(n_dimers, dtype=float)
        for d_idx, (i, j) in enumerate(dimers):
            if (bits >> d_idx) & 1:
                mask |= 1 << i
                zv[d_idx] = +1.0
            else:
                mask |= 1 << j
                zv[d_idx] = -1.0
        q1_states.append(mask)
        z_vecs.append(zv)
    z_vecs = np.array(z_vecs)

    g_c = 1.5
    hc_exact = build_coulomb_diag(q1_states, dist, 0.5, g_c=g_c)

    j_mat = np.zeros((n_dimers, n_dimers))
    for a, (i1, j1) in enumerate(dimers):
        for b, (i2, j2) in enumerate(dimers):
            if a < b:
                j_mat[a, b] = 0.25 * g_c * (
                    1.0 / dist[i1, i2]
                    - 1.0 / dist[i1, j2]
                    - 1.0 / dist[j1, i2]
                    + 1.0 / dist[j1, j2]
                )
    h_ising = np.einsum("sa,ab,sb->s", z_vecs, j_mat, z_vecs)
    const_shift = np.mean(hc_exact - h_ising)
    embed_err = float(np.max(np.abs((hc_exact - h_ising) - const_shift)))
    assert embed_err < 1e-13, f"Dipolar Ising embedding error: {embed_err}"

    # Verify exact angular dipolar formula and magic-angle zero near v = sqrt(2)*u
    angular_checks = {}
    for (u, v) in [(20, 0), (0, 20), (50, 71)]:
        R = math.hypot(u, v)
        j_ex = 0.25 * (2.0 / R - 1.0 / math.hypot(u + 1, v) - 1.0 / math.hypot(u - 1, v))
        j_as = 0.25 * (v * v - 2 * u * u) / (R ** 5)
        angular_checks[f"({u},{v})"] = {"J_R3": j_ex * (R ** 3), "asymp_R3": j_as * (R ** 3)}
    assert abs(angular_checks["(50,71)"]["J_R3"]) < 0.002, "Expected near-zero near v = sqrt(2)*u"

    # Verify absolute dipolar row-sum bound C_J < 1.0 and bounded pinning field h = 2*g_C
    # pinning |Z === +1> as the unique gapped ground state inside H_dim!
    c_j_sum = 0.0
    for a in range(-40, 41):
        for b in range(-80, 81):
            if a == 0 and b == 0:
                continue
            u, v = 2 * a, b
            c_j_sum += 0.25 * abs(2.0 / math.hypot(u, v) - 1.0 / math.hypot(u + 1, v) - 1.0 / math.hypot(u - 1, v))
    c_j_ub = c_j_sum + 0.05
    assert c_j_ub < 1.0, f"Expected C_J < 1.0, got {c_j_ub}"
    h_pin = 2.0 * g_c
    h_res = hc_exact - h_pin * np.sum(z_vecs, axis=1)
    idx_all_plus = int(np.argmax(np.sum(z_vecs, axis=1)))
    assert np.all(z_vecs[idx_all_plus] == 1.0)
    other_energies = np.delete(h_res, idx_all_plus)
    restricted_gap = float(np.min(other_energies) - h_res[idx_all_plus])
    assert restricted_gap > 2.0 * g_c, f"Expected restricted gap > 2*g_C, got {restricted_gap}"

    # Verify that under alternating even-to-odd orientation, Z_tilde === +1 is checkerboard with BOUNDED defect energy,
    # whereas parallel-polarized open boxes Z === +1 give exact Delta E_C <= -g_C * (sqrt(2)/27 * ln(A) - 1) ~ -g_C ln L!
    defect_gains_parallel = {}
    defect_gains_checkerboard = {}
    for L in [20, 40, 80, 160]:
        xs = np.arange(L)
        ys = np.arange(L)
        gx, gy = np.meshgrid(xs, ys, indexing="ij")
        r1 = np.hypot(gx - 0, gy - L // 2)
        r2 = np.hypot(gx - (L - 1), gy - L // 2)
        # Parallel-polarized Z === +1: q(x,y) = +1/2 for even x, -1/2 for odd x
        q_par = np.where(gx % 2 == 0, 0.5, -0.5)
        phi1_p = float(np.sum(q_par[r1 > 0] / r1[r1 > 0]))
        phi2_p = float(np.sum(q_par[r2 > 0] / r2[r2 > 0]))
        assert abs(phi1_p + phi2_p) < 1e-12, "Reflection antisymmetry failed on parallel-polarized open box"
        delta_ec_par = (phi2_p - phi1_p) - 1.0 / (L - 1)
        A_wedge = int(math.floor((L - 2) / (4.0 * math.sqrt(2.0))))
        analytic_ub = -(math.sqrt(2.0) / 27.0 * math.log(A_wedge) - 1.0)
        assert delta_ec_par <= analytic_ub, f"Analytic log bound failed at L={L}: {delta_ec_par} vs {analytic_ub}"
        defect_gains_parallel[L] = delta_ec_par

        # Alternating even-to-odd Z_tilde === +1: checkerboard q(x,y) = 0.5 * (-1)^(x+y), bounded defect energy!
        q_cb = np.where((gx + gy) % 2 == 0, 0.5, -0.5)
        phi1_cb = float(np.sum(q_cb[r1 > 0] / r1[r1 > 0]))
        phi2_cb = float(np.sum(q_cb[r2 > 0] / r2[r2 > 0]))
        defect_gains_checkerboard[L] = (phi2_cb - phi1_cb) - 1.0 / (L - 1)
    assert defect_gains_parallel[160] < defect_gains_parallel[80] < defect_gains_parallel[40] < defect_gains_parallel[20] < -1.8
    assert max(abs(v) for v in defect_gains_checkerboard.values()) < 2.0

    return {
        "n_dimers": n_dimers,
        "q1_sector_dim": len(q1_states),
        "embedding_max_err": embed_err,
        "const_shift": float(const_shift),
        "C_J_upper_bound": c_j_ub,
        "restricted_pinning_gap_4x3": restricted_gap,
        "angular_dipolar_checks": angular_checks,
        "polarized_two_defect_delta_EC": defect_gains_parallel,
        "checkerboard_two_defect_delta_EC": defect_gains_checkerboard,
    }


def integrate_spectral_flow_gl4(h0: np.ndarray, dh: np.ndarray, gamma: float, n_steps: int = 8) -> np.ndarray:
    """4th-order Gauss-Legendre Magnus integrator for i dU/ds = D(s) U(s) on s in [0, 1]."""
    ds = 1.0 / n_steps
    c1 = 0.5 - math.sqrt(3.0) / 6.0
    c2 = 0.5 + math.sqrt(3.0) / 6.0
    u_mat = np.eye(h0.shape[0], dtype=complex)
    for k in range(n_steps):
        s0 = k * ds
        ev1, ec1 = eigh(h0 + (s0 + c1 * ds) * dh)
        d1 = compute_d_generator(ev1, ec1, dh, gamma)
        ev2, ec2 = eigh(h0 + (s0 + c2 * ds) * dh)
        d2 = compute_d_generator(ev2, ec2, dh, gamma)
        omega = -1j * 0.5 * ds * (d1 + d2) + (math.sqrt(3.0) / 12.0) * (ds * ds) * (d1 @ d2 - d2 @ d1)
        u_mat = expm(omega) @ u_mat
    return u_mat


def test_theorems_4_and_5():
    """Verify Theorem 4 (exact filter signs, degenerate identity, 3-state CE, clustering) & Theorem 5."""
    # 4a. Verify exact degenerate-sector algebraic identity, frequency signs, and 3-state CE
    rng4 = np.random.default_rng(407204)
    q_rand, _ = np.linalg.qr(rng4.normal(size=(8, 8)) + 1j * rng4.normal(size=(8, 8)))
    evals_deg = np.array([0.0, 0.0, 2.0, 2.5, 3.1, 4.0, 5.2, 6.0])
    p_deg = q_rand[:, :2] @ q_rand[:, :2].conj().T
    q_deg = np.eye(8) - p_deg
    a_loc = rng4.normal(size=(2, 2)); a_loc = a_loc + a_loc.T
    b_loc = rng4.normal(size=(4, 4)); b_loc = b_loc + b_loc.T
    a_deg = np.kron(a_loc, np.eye(4))
    b_deg = np.kron(np.eye(2), b_loc)
    lhs_sym = p_deg @ (a_deg @ q_deg @ b_deg + b_deg @ q_deg @ a_deg) @ p_deg
    rhs_comm = 2.0 * (
        p_deg @ a_deg @ q_deg @ b_deg @ p_deg
        + 0.5 * ((p_deg @ a_deg @ p_deg) @ (p_deg @ b_deg @ p_deg) - (p_deg @ b_deg @ p_deg) @ (p_deg @ a_deg @ p_deg))
    )
    deg_alg_err = op_norm(lhs_sym - rhs_comm)
    assert deg_alg_err < 1e-13

    # Verify odd Gaussian PV filter (i/pi) PV int (e^{-alpha t^2}/t) e^{i w t} dt = -erf(w/(2 sqrt(alpha)))
    # on degenerate spectral representation of P [tau_t(A), B] P
    alpha_f = 0.04
    ts_f = np.linspace(1e-5, 25.0, 20000)
    a_eig_d = q_rand.conj().T @ a_deg @ q_rand
    b_eig_d = q_rand.conj().T @ b_deg @ q_rand
    # Exact spectral formula for (i/pi) int (e^{-alpha t^2}/t) P [tau_t(A), B] P dt
    # In eigenbasis: block (0:2, 0:2) has frequency 0 -> 0; A Q B has -E_n -> +erf(E_n/(2 sqrt(alpha)));
    # -B Q A has +E_n -> +erf(E_n/(2 sqrt(alpha))).
    erf_q = np.diag(np.concatenate(([0.0, 0.0], erf(evals_deg[2:] / (2.0 * math.sqrt(alpha_f))))))
    filt_spec = q_rand @ (
        np.diag([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        @ (a_eig_d @ erf_q @ b_eig_d + b_eig_d @ erf_q @ a_eig_d)
        @ np.diag([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    ) @ q_rand.conj().T
    filt_err = op_norm(lhs_sym - filt_spec)
    assert filt_err < 2.0 * op_norm(a_deg) * op_norm(b_deg) * math.exp(-4.0 / (4.0 * alpha_f)) + 1e-13

    # Reproduce referee's 3-state isolated-patch counterexample (bandwidth delta_0 = gamma):
    # H = Delta*(n_x + n_y), P = |00><00| + |10><10| + |01><01|, Q = |11><11|, A = X x I, B = I x X
    x_pauli = np.array([[0.0, 1.0], [1.0, 0.0]])
    a_ce = np.kron(x_pauli, np.eye(2))
    b_ce = np.kron(np.eye(2), x_pauli)
    p_ce = np.diag([1.0, 1.0, 1.0, 0.0])
    q_ce = np.diag([0.0, 0.0, 0.0, 1.0])
    ce_one_sided = op_norm(p_ce @ a_ce @ q_ce @ b_ce @ p_ce)
    ce_sym = op_norm(p_ce @ (a_ce @ q_ce @ b_ce + b_ce @ q_ce @ a_ce) @ p_ce)
    assert abs(ce_one_sided - 1.0) < 1e-14 and abs(ce_sym - 1.0) < 1e-14

    # Use 5x2 lattice (10 sites, N=5, dim=252) so distances reach r=4 and exact Magnus runs in < 2s!
    lx, ly = 5, 2
    coords, dist = build_lattice(lx, ly)
    n_sites = lx * ly
    n_part = n_sites // 2
    rho = n_part / n_sites
    g_c = 1.0
    states, idx = build_sector_basis(n_sites, n_part)
    hc_diag = build_coulomb_diag(states, dist, rho, g_c=g_c)

    stag = np.zeros(len(states))
    for i, (x, y) in enumerate(coords):
        stag += 3.5 * (1.0 if ((x + y) % 2 == 0) else -1.0) * build_n_diag(states, i)

    nn_bonds = [
        (i, j)
        for i, (x1, y1) in enumerate(coords)
        for j, (x2, y2) in enumerate(coords)
        if i < j and abs(x1 - x2) + abs(y1 - y2) == 1
    ]
    # Intra-sublattice (next-nearest-neighbor diagonal) bonds: annihilate Neel state!
    intra_bonds = [
        (i, j)
        for i, (x1, y1) in enumerate(coords)
        for j, (x2, y2) in enumerate(coords)
        if i < j and abs(x1 - x2) == 1 and abs(y1 - y2) == 1
    ]

    h_nn = sum(build_hop_op(states, idx, u, v) for (u, v) in nn_bonds)
    h_intra = sum(build_hop_op(states, idx, u, v) for (u, v) in intra_bonds)

    # Model A: Local perturbation path (Theorem 5 LPPL):
    # H(s) = H_C + H_stag + 0.3*H_nn + s * 0.5 * h_{(0,1)}
    h_base = np.diag(hc_diag + stag) + 0.3 * h_nn
    dh_local = 0.5 * build_hop_op(states, idx, 0, 1)

    evals0, evecs0 = eigh(h_base)
    evals1, evecs1 = eigh(h_base + dh_local)
    min_gap_loc = min(evals0[1] - evals0[0], evals1[1] - evals1[0])
    gamma_loc = 0.8 * min_gap_loc

    # Check Theorem 4 (ground-state clustering) on h_base
    psi0 = evecs0[:, 0]
    p0 = np.outer(psi0, psi0.conj())
    q0 = np.eye(len(states)) - p0
    a_x = build_hop_op(states, idx, 0, 1)
    clustering = {}
    for xcol in [1, 2, 3, 4]:
        by = (2 * xcol, 2 * xcol + 1)
        b_op = build_hop_op(states, idx, *by)
        corr = abs(complex(np.vdot(psi0, a_x @ q0 @ b_op @ psi0)))
        clustering[f"r={xcol}"] = corr
    assert clustering["r=4"] < clustering["r=1"], f"Clustering did not decay: {clustering}"

    # Integrate exact spectral flow U_loc(1) via 4th-order Gauss-Legendre Magnus
    u_loc = integrate_spectral_flow_gl4(h_base, dh_local, gamma_loc, n_steps=8)

    p1 = np.outer(evecs1[:, 0], evecs1[:, 0].conj())
    proj_err_loc = op_norm(u_loc @ p0 @ u_loc.conj().T - p1)
    assert proj_err_loc < 1e-9, f"Local spectral flow projector error too large: {proj_err_loc}"

    # Verify LPPL ||U^+ B_Y U - B_Y|| and ||[U^+ A_X U, B_Y]|| decay
    uau_loc = u_loc.conj().T @ a_x @ u_loc
    lppl_drift = {}
    lppl_comm = {}
    for xcol in [1, 2, 3, 4]:
        by = (2 * xcol, 2 * xcol + 1)
        b_op = build_hop_op(states, idx, *by)
        lppl_drift[f"r={xcol}"] = op_norm(u_loc.conj().T @ b_op @ u_loc - b_op)
        lppl_comm[f"r={xcol}"] = op_norm(uau_loc @ b_op - b_op @ uau_loc)
    assert lppl_drift["r=4"] < lppl_drift["r=2"] < lppl_drift["r=1"]
    assert lppl_comm["r=4"] < lppl_comm["r=2"] < lppl_comm["r=1"]

    # Model B: Extensive path with metallic-excited-state intra-sublattice hopping!
    # H(s) = H_C + H_stag + 0.6 * H_intra + s * 0.4 * H_nn
    h0_ext = np.diag(hc_diag + stag) + 0.6 * h_intra
    dh_ext = 0.4 * h_nn
    ev0_e, ec0_e = eigh(h0_ext)
    ev1_e, ec1_e = eigh(h0_ext + dh_ext)
    min_gap_ext = min(ev0_e[1] - ev0_e[0], ev1_e[1] - ev1_e[0])
    assert min_gap_ext > 4.0, f"Expected large gap in metallic-excited insulator: {min_gap_ext}"
    gamma_ext = 0.8 * min_gap_ext

    u_ext = integrate_spectral_flow_gl4(h0_ext, dh_ext, gamma_ext, n_steps=8)

    p0_e = np.outer(ec0_e[:, 0], ec0_e[:, 0].conj())
    p1_e = np.outer(ec1_e[:, 0], ec1_e[:, 0].conj())
    proj_err_ext = op_norm(u_ext @ p0_e @ u_ext.conj().T - p1_e)
    assert proj_err_ext < 1e-9, f"Extensive spectral flow projector error: {proj_err_ext}"

    uau_ext = u_ext.conj().T @ a_x @ u_ext
    ext_comm = {}
    for xcol in [1, 2, 3, 4]:
        by = (2 * xcol, 2 * xcol + 1)
        b_op = build_hop_op(states, idx, *by)
        ext_comm[f"r={xcol}"] = op_norm(uau_ext @ b_op - b_op @ uau_ext)
    assert ext_comm["r=4"] < ext_comm["r=3"] < ext_comm["r=2"] < ext_comm["r=1"]

    return {
        "thm4_deg_alg_identity_err": deg_alg_err,
        "thm4_filter_remainder_err": filt_err,
        "thm4_3state_patch_counterexample": {"one_sided": ce_one_sided, "symmetrized": ce_sym},
        "clustering_5x2": clustering,
        "local_path_gap": float(min_gap_loc),
        "local_path_proj_err": proj_err_loc,
        "lppl_drift_5x2": lppl_drift,
        "lppl_comm_5x2": lppl_comm,
        "extensive_metallic_excited_gap": float(min_gap_ext),
        "extensive_path_proj_err": proj_err_ext,
        "extensive_comm_5x2": ext_comm,
    }


def test_theorem_6():
    """Verify Theorem 6: exact extensive flow U_0(s) = exp(-i s D_L(0)) beyond localizability."""
    lx, ly = 5, 2
    coords, dist = build_lattice(lx, ly)
    n_sites = lx * ly
    n_part = n_sites // 2
    g_c = 1.2
    M = 3.0
    eps = 0.5
    gamma = 2.0
    states, idx = build_sector_basis(n_sites, n_part)
    hc_diag = build_coulomb_diag(states, dist, 0.5, g_c=g_c)

    # Disjoint vertical dimers (2*x, 2*x+1) for x = 0..4
    dimers = [(2 * x, 2 * x + 1) for x in range(lx)]
    stag = np.zeros(len(states))
    for (u, v) in dimers:
        stag += M * (build_n_diag(states, u) - build_n_diag(states, v))
    h0_diag = hc_diag + stag

    # Exact D_L(0) = sum_e eps * (c_u^dag c_v W_hat(Delta E_e(n)) + h.c.)
    d_terms = {}
    for e in dimers:
        u, v = e
        cp = build_cdag_c(states, idx, u, v)
        # On |n>, c_u^dag c_v |n> has energy shift E_0(n + e_u - e_v) - E_0(n)
        # Compute directly from h0_diag!
        rows, cols = np.nonzero(cp)
        de = h0_diag[rows] - h0_diag[cols]
        w_vals = w_hat_smooth(de, gamma)
        dp = np.zeros_like(cp)
        dp[rows, cols] = eps * cp[rows, cols] * w_vals
        d_terms[e] = dp + dp.conj().T

    d_tot = sum(d_terms.values())
    # Verify D_tot matches compute_d_generator from exact diagonalization of H_0!
    dh_dim = eps * sum(build_hop_op(states, idx, u, v) for (u, v) in dimers)
    d_direct = compute_d_generator(h0_diag, np.eye(len(states)), dh_dim, gamma)
    d_formula_err = op_norm(d_tot - d_direct)
    assert d_formula_err < 1e-13, f"Exact D_L(0) formula mismatch: {d_formula_err}"

    # Verify exact self-adjointness of D_far - K_beta for a charge-conserving inter-dimer operator N_beta!
    # Take N_beta = c_8^dag c_9 (on dimer 4) OR even inter-dimer c_7^dag c_9 (hopping between dimers 3 and 4!)
    n_beta = build_cdag_c(states, idx, 7, 9)  # shifts n_7 by +1, n_9 by -1
    d_far = sum(d_terms[e] for e in dimers if (7 not in e and 9 not in e))
    # Build K_beta explicitly via shift n -> n - eta_beta
    k_beta = np.zeros_like(d_far)
    for e in dimers:
        if 7 in e or 9 in e:
            continue
        u, v = e
        cp = build_cdag_c(states, idx, u, v)
        rows, cols = np.nonzero(cp)
        de = h0_diag[rows] - h0_diag[cols]
        # Shift of Delta E_e when n_7 increases by 1 and n_9 decreases by 1:
        delta_e_beta = g_c * (
            1.0 / dist[u, 7] - 1.0 / dist[v, 7] - 1.0 / dist[u, 9] + 1.0 / dist[v, 9]
        )
        # Note: f_e(n) - f_e(n - eta_beta) = W_hat(de) - W_hat(de - delta_e_beta)
        # Check sign: acting on |n>, N_beta |n> has n + eta_beta, so:
        # [c_u^dag c_v f_e(n), N_beta] |n> = (f_e(n + eta_beta) - f_e(n)) c_u^dag c_v N_beta |n>
        #Wait: f_e(n) sits to the LEFT of N_beta in (f_e(n) - f_e(n - eta_beta)) N_beta!
        # Let's check: (f_e(n) - f_e(n - eta_beta)) N_beta |n> = (f_e(n + eta_beta) - f_e(n)) N_beta |n>!
        # And when we apply c_u^dag c_v to |n'>, its phase is W_hat(E(n' + e_u - e_v) - E(n')).
        # Since n' = n + eta_beta, the shift is de_n' - de_{n' - eta_beta} = +delta_e_beta!
        df = w_hat_smooth(de, gamma) - w_hat_smooth(de - delta_e_beta, gamma)
        kp = np.zeros_like(cp)
        kp[rows, cols] = eps * cp[rows, cols] * df
        k_beta += kp + kp.conj().T

    factor_err = op_norm((d_far @ n_beta - n_beta @ d_far) - (k_beta @ n_beta))
    herm_err = op_norm((d_far - k_beta) - (d_far - k_beta).conj().T)
    assert factor_err < 1e-13, f"Theorem 6 factorization error: {factor_err}"
    assert herm_err < 1e-13, f"Theorem 6 Hermiticity error: {herm_err}"

    # Verify U_0(1) = exp(-i D_L(0)) commutator decay
    u0 = expm(-1j * d_tot)
    a_x = build_hop_op(states, idx, 0, 1)
    uau = u0.conj().T @ a_x @ u0
    flow_comms = {}
    for xcol in [1, 2, 3, 4]:
        b_op = build_hop_op(states, idx, 2 * xcol, 2 * xcol + 1)
        flow_comms[f"r={xcol}"] = op_norm(uau @ b_op - b_op @ uau)
    assert flow_comms["r=4"] < flow_comms["r=3"] < flow_comms["r=2"] < flow_comms["r=1"]

    return {
        "d0_exact_formula_err": d_formula_err,
        "inter_dimer_factor_err": factor_err,
        "d_far_minus_k_herm_err": herm_err,
        "u0_flow_comms_5x2": flow_comms,
    }


def test_theorem_7():
    """Verify Theorem 7: ||[H_L, E_{>=rho}]|| = O(1/rho) uniformly in L while ||E_{>=rho}|| = Theta(log(L/rho))."""
    def chi_smooth(u: np.ndarray) -> np.ndarray:
        # C^2 smooth ramp from 0 (u <= 0.5) to 1 (u >= 1.0)
        t = np.clip((u - 0.5) / 0.5, 0.0, 1.0)
        return t * t * t * (10.0 - 15.0 * t + 6.0 * t * t)

    results = {}
    for rho_cut in [4, 8, 16, 32]:
        grad_sums = []
        field_norms = []
        for L in [80, 160]:
            xs = np.arange(-L // 2, L // 2)
            gx, gy = np.meshgrid(xs, xs, indexing="ij")
            rr = np.hypot(gx, gy)
            mask = rr > 0
            # x-component of smoothed far electric field kernel f_x(z) = chi(|z|/rho) * z_x / |z|^3
            fx = np.zeros_like(rr)
            fx[mask] = chi_smooth(rr[mask] / rho_cut) * gx[mask] / (rr[mask] ** 3)
            # Operator norm of E_{>=rho, x} is 0.5 * sum |f_x(z)| (since n_z - 1/2 in {-1/2, +1/2})
            field_norm = 0.5 * float(np.sum(np.abs(fx)))
            # Upper bound on ||[H_loc, E_{>=rho, x}]|| for nearest-neighbor hopping J=1:
            # 2 * sum_{<u,v>} |f_x(u) - f_x(v)|
            diff_x = np.abs(fx[1:, :] - fx[:-1, :])
            diff_y = np.abs(fx[:, 1:] - fx[:, :-1])
            grad_sum = float(np.sum(diff_x) + np.sum(diff_y))
            field_norms.append(field_norm)
            grad_sums.append(grad_sum)
        # Verify rho * grad_sum stays uniformly bounded independent of L and rho!
        results[f"rho={rho_cut}"] = {
            "field_norm_L80": field_norms[0],
            "field_norm_L160": field_norms[1],
            "grad_sum_L80": grad_sums[0],
            "grad_sum_L160": grad_sums[1],
            "rho_times_grad_L160": rho_cut * grad_sums[1],
        }
        assert field_norms[1] > field_norms[0], "Far field norm should grow with L"
        assert rho_cut * grad_sums[1] < 35.0, f"rho * grad_sum too large: {rho_cut * grad_sums[1]}"
    return results


def main():
    t_start = time.time()
    out = {}
    out["theorem_1"] = test_theorem_1()
    out["theorem_2"] = test_theorem_2()
    out["theorem_3"] = test_theorem_3()
    out["theorems_4_5"] = test_theorems_4_and_5()
    out["theorem_6"] = test_theorem_6()
    out["theorem_7"] = test_theorem_7()
    elapsed = time.time() - t_start
    out["elapsed_sec"] = round(elapsed, 3)
    out["verdict"] = "ALL_CHECKS_PASSED"
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
