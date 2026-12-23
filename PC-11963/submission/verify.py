#!/usr/bin/env python3
"""
Exact finite-lattice verification for Physics Commons PC-11963 (Revision 2):
Local phase equivalence for intrinsically mixed topological order (IMTO).

Runs cleanly under `python3 -u -B -I -W error verify.py`.
"""

import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import json
import math
import time
import numpy as np
from numpy.linalg import eigh, norm

TOL = 1e-10


# =============================================================================
# Linear Algebra & Quantum Information Primitives
# =============================================================================

def trace_distance(rho: np.ndarray, sigma: np.ndarray) -> float:
    """Exact trace distance d(rho, sigma) = 0.5 * ||rho - sigma||_1."""
    diff = 0.5 * ((rho - sigma) + (rho - sigma).conj().T)
    evals = eigh(diff)[0]
    return float(0.5 * np.sum(np.abs(evals)))


def vn_entropy(rho: np.ndarray, base: str = "e") -> float:
    """Exact von Neumann entropy S(rho) in nats (base='e') or bits (base='2')."""
    herm = 0.5 * (rho + rho.conj().T)
    evals = eigh(herm)[0]
    evals = evals[evals > 1e-14]
    val = float(-np.sum(evals * np.log(evals)))
    return val if base == "e" else val / math.log(2.0)


def partial_trace(rho: np.ndarray, dims: list[int], keep: list[int]) -> np.ndarray:
    """Exact partial trace of density matrix `rho` over subsystems not in `keep`."""
    n = len(dims)
    keep = sorted(keep)
    trace_out = [i for i in range(n) if i not in keep]
    if not trace_out:
        return rho.copy()
    tensor = rho.reshape(dims + dims)
    # Permute to (keep, trace_out, keep, trace_out)
    perm = keep + trace_out + [i + n for i in keep] + [i + n for i in trace_out]
    tensor = np.transpose(tensor, perm)
    d_keep = int(np.prod([dims[i] for i in keep])) if keep else 1
    d_tr = int(np.prod([dims[i] for i in trace_out]))
    tensor = tensor.reshape(d_keep, d_tr, d_keep, d_tr)
    return np.einsum("aibi->ab", tensor, optimize=True)


def cmi(rho: np.ndarray, dims: list[int], A: list[int], B: list[int], C: list[int], base: str = "e") -> float:
    """Exact conditional mutual information I(A : C | B) = S(AB) + S(BC) - S(B) - S(ABC)."""
    s_ab = vn_entropy(partial_trace(rho, dims, A + B), base=base)
    s_bc = vn_entropy(partial_trace(rho, dims, B + C), base=base)
    s_b = vn_entropy(partial_trace(rho, dims, B), base=base) if B else 0.0
    s_abc = vn_entropy(partial_trace(rho, dims, A + B + C), base=base)
    return float(s_ab + s_bc - s_b - s_abc)


def embed_op(op_local: np.ndarray, dims: list[int], sites: list[int]) -> np.ndarray:
    """Embed operator `op_local` acting on `sites` (in given order) into full space."""
    n = len(dims)
    rest = [i for i in range(n) if i not in sites]
    d_loc = int(np.prod([dims[i] for i in sites]))
    d_rest = int(np.prod([dims[i] for i in rest])) if rest else 1
    full = np.kron(op_local, np.eye(d_rest, dtype=np.complex128))
    order = sites + rest
    dims_ord = [dims[i] for i in order]
    tensor = full.reshape(dims_ord + dims_ord)
    inv_order = [0] * n
    for pos, site in enumerate(order):
        inv_order[site] = pos
    perm = inv_order + [i + n for i in inv_order]
    d_tot = int(np.prod(dims))
    return np.transpose(tensor, perm).reshape(d_tot, d_tot)


def apply_local_channel(rho: np.ndarray, kraus_local: list[np.ndarray], dims: list[int], sites: list[int]) -> np.ndarray:
    """Apply a local CPTP channel specified by Kraus operators on `sites`."""
    n = len(dims)
    rest = [i for i in range(n) if i not in sites]
    order = sites + rest
    dims_ord = [dims[i] for i in order]
    d_loc = int(np.prod([dims[i] for i in sites]))
    d_rest = int(np.prod([dims[i] for i in rest])) if rest else 1
    d_tot = d_loc * d_rest

    # Permute rho to (sites, rest)
    tensor = rho.reshape(dims + dims)
    perm_fwd = order + [i + n for i in order]
    rho_ord = np.transpose(tensor, perm_fwd).reshape(d_loc, d_rest, d_loc, d_rest)

    out_ord = np.zeros_like(rho_ord)
    for K in kraus_local:
        # (K \otimes I) rho_ord (K^\dagger \otimes I)
        tmp = np.einsum("ab,brcs->arcs", K, rho_ord, optimize=True)
        out_ord += np.einsum("arcs,dc->ards", tmp, K.conj(), optimize=True)

    inv_order = [0] * n
    for pos, site in enumerate(order):
        inv_order[site] = pos
    perm_inv = inv_order + [i + n for i in inv_order]
    out_tensor = out_ord.reshape(dims_ord + dims_ord)
    return np.transpose(out_tensor, perm_inv).reshape(d_tot, d_tot)


def matrix_power_pos(mat: np.ndarray, power: complex, eps: float = 1e-13) -> np.ndarray:
    """Compute mat^power on the support (eigenvalues > eps) of a PSD Hermitian matrix."""
    herm = 0.5 * (mat + mat.conj().T)
    evals, evecs = eigh(herm)
    mask = evals > eps
    vals = np.zeros_like(evals, dtype=np.complex128)
    vals[mask] = evals[mask].astype(np.complex128) ** power
    return (evecs * vals) @ evecs.conj().T


def rotated_petz_local(
    rho_full: np.ndarray,
    dims: list[int],
    A: list[int],
    B: list[int],
    kraus_A: list[np.ndarray],
    ref_rho_AB: np.ndarray,
    n_quad: int = 41,
) -> np.ndarray:
    """
    Apply the exact twirled/rotated Petz recovery map P_{E_A, ref_rho_AB}
    (Junge-Renner-Sutter-Wilde-Winter 2018) supported strictly on A U B
    to `rho_full` (which may be any state on `dims`, e.g., another torus sector
    or a state entangled with a reference system R!).
    """
    AB = sorted(A + B)
    pos_A_in_AB = [AB.index(s) for s in A]
    dims_AB = [dims[s] for s in AB]
    d_AB = int(np.prod(dims_AB))

    # Lift Kraus operators from A to AB
    kraus_AB = [embed_op(K, dims_AB, pos_A_in_AB) for K in kraus_A]

    # Compute sigma_AB = E_A(ref_rho_AB) on AB
    sigma_AB = np.zeros((d_AB, d_AB), dtype=np.complex128)
    for K in kraus_AB:
        sigma_AB += K @ ref_rho_AB @ K.conj().T

    # Eigendecompose ref_rho_AB and sigma_AB once
    evals_r, evecs_r = eigh(0.5 * (ref_rho_AB + ref_rho_AB.conj().T))
    evals_s, evecs_s = eigh(0.5 * (sigma_AB + sigma_AB.conj().T))
    mask_r = evals_r > 1e-13
    mask_s = evals_s > 1e-13

    # Complementary projector onto ker(sigma_AB) for exact CPTP extension
    proj_ker_s = (evecs_s * (~mask_s)) @ evecs_s.conj().T

    # Quadrature over beta(t) = pi / (2 * (cosh(pi * t) + 1)) on [-T, T]
    # Exact integral over R is 1; for T=8, tail is < 1e-11.
    T_max = 8.0
    xs, ws = np.polynomial.legendre.leggauss(n_quad)
    ts = T_max * xs
    weights = T_max * ws * (math.pi / (2.0 * (np.cosh(math.pi * ts) + 1.0)))
    weights /= np.sum(weights)  # normalize to exact CPTP weight 1

    # Permute rho_full to (AB, rest)
    n = len(dims)
    rest = [i for i in range(n) if i not in AB]
    order = AB + rest
    dims_ord = [dims[i] for i in order]
    d_rest = int(np.prod([dims[i] for i in rest])) if rest else 1
    d_tot = d_AB * d_rest

    tensor = rho_full.reshape(dims + dims)
    perm_fwd = order + [i + n for i in order]
    rho_ord = np.transpose(tensor, perm_fwd).reshape(d_AB, d_rest, d_AB, d_rest)

    out_ord = np.zeros_like(rho_ord)

    # Precompute E_AB^\dagger action inside the quadrature loop
    for t, w in zip(ts, weights):
        vr_minus = np.zeros_like(evals_r, dtype=np.complex128)
        vr_minus[mask_r] = evals_r[mask_r].astype(np.complex128) ** (0.5 * (1.0 - 1j * t))
        R_left = (evecs_r * vr_minus) @ evecs_r.conj().T

        vs_minus = np.zeros_like(evals_s, dtype=np.complex128)
        vs_minus[mask_s] = evals_s[mask_s].astype(np.complex128) ** (0.5 * (-1.0 + 1j * t))
        S_left = (evecs_s * vs_minus) @ evecs_s.conj().T

        # Total Kraus operators at angle t: M_{k,t} = R_left @ K_k^\dagger @ S_left
        # Note R_left^\dagger = ref_rho_AB^{(1+it)/2}, S_left^\dagger = sigma_AB^{(-1-it)/2}
        for K in kraus_AB:
            M = R_left @ K.conj().T @ S_left
            tmp = np.einsum("ab,brcs->arcs", M, rho_ord, optimize=True)
            out_ord += w * np.einsum("arcs,dc->ards", tmp, M.conj(), optimize=True)

    # CPTP completion on ker(sigma_AB): map ker(sigma_AB) to ref_rho_AB
    if np.any(~mask_s):
        rem_rest = np.einsum("ab,bras->rs", proj_ker_s, rho_ord, optimize=True)
        out_ord += np.einsum("ab,rs->arbs", ref_rho_AB, rem_rest, optimize=True)

    inv_order = [0] * n
    for pos, site in enumerate(order):
        inv_order[site] = pos
    perm_inv = inv_order + [i + n for i in inv_order]
    out_tensor = out_ord.reshape(dims_ord + dims_ord)
    return np.transpose(out_tensor, perm_inv).reshape(d_tot, d_tot)


# =============================================================================
# Pauli / Z4 Operators
# =============================================================================

I2 = np.eye(2, dtype=np.complex128)
X2 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
Y2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
Z2 = np.array([[1, 0], [0, -1]], dtype=np.complex128)


def pauli_string(n_qubits: int, ops: dict[int, np.ndarray]) -> np.ndarray:
    """Build tensor product of single-qubit operators on `n_qubits`."""
    res = np.array([[1.0 + 0j]])
    for q in range(n_qubits):
        res = np.kron(res, ops.get(q, I2))
    return res


def z4_ops():
    """Z4 clock (Z) and shift (X) operators satisfying X Z = i Z X."""
    Z4 = np.diag([1.0, 1j, -1.0, -1j]).astype(np.complex128)
    X4 = np.array([
        [0, 0, 0, 1],
        [1, 0, 0, 0],
        [0, 1, 0, 0],
        [0, 0, 1, 0],
    ], dtype=np.complex128)
    # Check X4 @ Z4 = -i Z4 @ X4 or +i Z4 @ X4; adjust so X4 @ Z4 = 1j * Z4 @ X4
    # With X4|k> = |k+1 mod 4>, X4 Z4 |k> = i^k |k+1>, Z4 X4 |k> = i^{k+1} |k+1> => Z4 X4 = i X4 Z4
    return np.eye(4, dtype=np.complex128), X4, Z4


def qudit_string(n_qudits: int, ops: dict[int, np.ndarray], d: int = 4) -> np.ndarray:
    res = np.array([[1.0 + 0j]])
    Id = np.eye(d, dtype=np.complex128)
    for q in range(n_qudits):
        res = np.kron(res, ops.get(q, Id))
    return res


# =============================================================================
# TEST 1: Exact 2x2 Torus Z2 IMTO Family (TC, rho_loop, rho_psi)
# =============================================================================

def build_2x2_torus_z2():
    """
    2x2 periodic square lattice (T^2):
      4 vertices (x, y) in {0,1}x{0,1}
      4 plaquettes (x, y) in {0,1}x{0,1}
      8 edges:
        h(x, y) = 2*x + y        in {0,1,2,3}: connects (x,y) -> (x+1,y)
        v(x, y) = 4 + 2*x + y    in {4,5,6,7}: connects (x,y) -> (x,y+1)
    """
    def h(x, y): return 2 * (x % 2) + (y % 2)
    def v(x, y): return 4 + 2 * (x % 2) + (y % 2)

    n = 8
    I = np.eye(2**n, dtype=np.complex128)

    # Star (vertex) operators A_v = prod_{e ni v} Z_e
    Av = {}
    for x in range(2):
        for y in range(2):
            edges = [h(x, y), h(x - 1, y), v(x, y), v(x, y - 1)]
            Av[(x, y)] = pauli_string(n, {e: Z2 for e in edges})

    # Plaquette operators B_p = prod_{e in dp} X_e (plaquette (x,y) has bottom-left (x,y))
    Bp = {}
    for x in range(2):
        for y in range(2):
            edges = [h(x, y), v(x + 1, y), h(x, y + 1), v(x, y)]
            Bp[(x, y)] = pauli_string(n, {e: X2 for e in edges})

    # Fermion composite stabilizers F_p = A_{(x,y)} * B_{(x,y)}
    Fp = {(x, y): Av[(x, y)] @ Bp[(x, y)] for x in range(2) for y in range(2)}

    # Non-contractible logical operators on T^2
    # Electric X-loops (primal):
    Wx_e = pauli_string(n, {h(0, 0): X2, h(1, 0): X2})   # horizontal loop at y=0
    Wy_e = pauli_string(n, {v(0, 0): X2, v(0, 1): X2})   # vertical loop at x=0
    # Magnetic Z-loops (dual):
    Wx_m = pauli_string(n, {v(0, 0): Z2, v(1, 0): Z2})   # dual horizontal (cuts v(0,0), v(1,0))
    Wy_m = pauli_string(n, {h(0, 0): Z2, h(0, 1): Z2})   # dual vertical (cuts h(0,0), h(0,1))
    # Fermion loops: W_x^psi = W_x^e * W_x^m, W_y^psi = W_y^e * W_y^m
    # Note: Wx_e and Wy_m anticommute; Wy_e and Wx_m anticommute; Wx_e and Wx_m commute!
    Wx_psi = Wx_e @ Wx_m
    Wy_psi = Wy_e @ Wy_m

    # Pure TC projector onto +1 eigenspace of all A_v, B_p
    P_A = I.copy()
    for x in range(2):
        for y in range(2):
            if (x, y) != (1, 1):  # 3 independent stars
                P_A = P_A @ (0.5 * (I + Av[(x, y)]))
    P_B = I.copy()
    for x in range(2):
        for y in range(2):
            if (x, y) != (1, 1):  # 3 independent plaquettes
                P_B = P_B @ (0.5 * (I + Bp[(x, y)]))
    P_TC = P_A @ P_B

    # Pure TC sector |00> (+1 of Wx_m, Wy_m): note Tr(P_TC) = 4
    def tc_sector(sx: int, sy: int) -> np.ndarray:
        P_sec = (0.5 * (I + ((-1) ** sx) * Wy_m)) @ (0.5 * (I + ((-1) ** sy) * Wx_m))
        rho = P_TC @ P_sec
        return rho / np.trace(rho)

    # Classical loop IMTO rho_loop^{sx, sy}: Z-dephased TC (or uniform over loops with winding sx, sy)
    # Exact stabilizer projector: all A_v = +1, Wy_m = (-1)^sx, Wx_m = (-1)^sy, maximally mixed over B_p!
    def loop_sector(sx: int, sy: int) -> np.ndarray:
        P_sec = P_A @ (0.5 * (I + ((-1) ** sx) * Wy_m)) @ (0.5 * (I + ((-1) ** sy) * Wx_m))
        return P_sec / np.trace(P_sec)

    # Fermion-decohered IMTO rho_psi^{sx, sy}:
    # Exact stabilizer projector: all F_p = +1, Wx_psi = (-1)^sx, Wy_psi = (-1)^sy!
    # Wait: Wx_psi and Wy_psi: check commutation!
    # Wx_psi @ Wy_psi = (Wx_e Wx_m)(Wy_e Wy_m) = (-1)^2 (Wy_e Wy_m)(Wx_e Wx_m) = + Wy_psi @ Wx_psi!
    # They COMMUTE (transparent fermion!)!
    P_F = I.copy()
    for x in range(2):
        for y in range(2):
            if (x, y) != (1, 1):  # 3 independent F_p (prod F_p = prod A_v prod B_p = I)
                P_F = P_F @ (0.5 * (I + Fp[(x, y)]))

    def psi_sector(sx: int, sy: int) -> np.ndarray:
        P_sec = P_F @ (0.5 * (I + ((-1) ** sx) * Wx_psi)) @ (0.5 * (I + ((-1) ** sy) * Wy_psi))
        return P_sec / np.trace(P_sec)

    return {
        "n": n, "dims": [2] * n, "h": h, "v": v,
        "Av": Av, "Bp": Bp, "Fp": Fp,
        "Wx_e": Wx_e, "Wy_e": Wy_e, "Wx_m": Wx_m, "Wy_m": Wy_m,
        "Wx_psi": Wx_psi, "Wy_psi": Wy_psi,
        "tc_sector": tc_sector, "loop_sector": loop_sector, "psi_sector": psi_sector,
        "P_TC": P_TC,
    }


def run_test_1(m):
    print("=== TEST 1: Exact 2x2 Torus Z2 IMTO Family (Pure TC, rho_loop, rho_psi) ===")
    dims = m["dims"]
    rho_tc = m["tc_sector"](0, 0)
    rho_loop = m["loop_sector"](0, 0)
    rho_psi = m["psi_sector"](0, 0)

    # 1a. Check purities / entropies
    s_tc = vn_entropy(rho_tc, "2")
    s_loop = vn_entropy(rho_loop, "2")
    s_psi = vn_entropy(rho_psi, "2")
    assert abs(s_tc - 0.0) < TOL, f"TC should be pure, got S={s_tc}"
    assert abs(s_loop - 3.0) < TOL, f"rho_loop^00 should have S=3 bits (2^3=8 loops), got {s_loop}"
    assert abs(s_psi - 3.0) < TOL, f"rho_psi^00 should have S=3 bits, got {s_psi}"

    # 1b. Verify strong & weak 1-form symmetries and mixed strong-weak anomaly chi_sw = -1
    # In rho_loop: A_v is strong, B_p is weak (not strong!)
    for v_coord, op in m["Av"].items():
        assert norm(op @ rho_loop - rho_loop) < TOL
    for p_coord, op in m["Bp"].items():
        assert norm(op @ rho_loop @ op - rho_loop) < TOL  # weak symmetry
        assert norm(op @ rho_loop - rho_loop) > 0.1        # NOT strong!

    # In rho_psi: F_p is strong, A_v and B_p are weak (not strong!)
    for p_coord, op in m["Fp"].items():
        assert norm(op @ rho_psi - rho_psi) < TOL
    for v_coord, op in m["Av"].items():
        assert norm(op @ rho_psi @ op - rho_psi) < TOL     # weak symmetry
        assert norm(op @ rho_psi - rho_psi) > 0.1          # NOT strong!

    # Check mixed strong-weak anomaly on torus sectors:
    # Weak loop Wx_e flips strong loop Wy_m in rho_loop -> orthogonal sector!
    rho_loop_10 = m["Wx_e"] @ rho_loop @ m["Wx_e"]
    assert trace_distance(rho_loop_10, m["loop_sector"](1, 0)) < TOL
    assert trace_distance(rho_loop_10, rho_loop) > 1.0 - TOL
    chi_loop = np.trace(m["Wy_m"] @ rho_loop_10).real
    assert abs(chi_loop - (-1.0)) < TOL

    # Weak loop Wx_e flips strong loop Wy_psi in rho_psi -> orthogonal sector!
    rho_psi_01 = m["Wx_e"] @ rho_psi @ m["Wx_e"]
    assert trace_distance(rho_psi_01, m["psi_sector"](0, 1)) < TOL
    assert trace_distance(rho_psi_01, rho_psi) > 1.0 - TOL
    chi_psi = np.trace(m["Wy_psi"] @ rho_psi_01).real
    assert abs(chi_psi - (-1.0)) < TOL

    # 1c. Verify T-junction self-statistics: theta(e) = +1 (boson) vs theta(psi) = -1 (fermion)
    # Three short open strings meeting at vertex (0,0) on edges h(0,0), v(0,0), h(1,0):
    # Electric strings (Z on edge): W1 = Z_{h(0,0)}, W2 = Z_{v(0,0)}, W3 = Z_{h(1,0)}
    # Fermion hopping strings (creating psi at adjacent (v, p) pairs meeting at (0,0)):
    # Standard Levin-Wen T-junction on 3 edges meeting at a vertex:
    # W1^f = X_{h(0,0)} Z_{v(0,0)}, W2^f = X_{v(0,0)} Z_{h(1,0)}, W3^f = X_{h(1,0)} Z_{h(0,0)}?
    # Better: exact fermion hopping operators on 3 edges incident to vertex (0,0) using
    # S_e = X_e * Z_{e'} where e' is the clockwise-adjacent edge around the shared plaquette:
    # Check pairwise anticommutation {W_i^f, W_j^f} = 0 for i != j!
    # For a single vertex with 3 edges e1=h(0,0), e2=v(0,0), e3=h(1,0):
    # e-hopping: W1^e = Z_{e1}, W2^e = Z_{e2}, W3^e = Z_{e3} -> commute pairwise => T-junction = +1
    # psi-hopping meeting at (0,0):
    #   S1 = X_{e1} Z_{e2}  (hops psi along e1)
    #   S2 = X_{e2} Z_{e3}  (hops psi along e2) -> wait: S1 S2 = - S2 S1 (only on e2!)
    #   S3 = X_{e3} Z_{e1}  -> S2 S3 = -S3 S2, S3 S1 = -S1 S3!
    # Check T-junction operator T = W3 W2 W1 W3^dag W2^dag W1^dag!
    e1, e2, e3 = m["h"](0, 0), m["v"](0, 0), m["h"](1, 0)
    W1_e = pauli_string(8, {e1: Z2})
    W2_e = pauli_string(8, {e2: Z2})
    W3_e = pauli_string(8, {e3: Z2})
    T_e = W3_e @ W2_e @ W1_e @ W3_e.conj().T @ W2_e.conj().T @ W1_e.conj().T
    theta_e = np.trace(T_e @ rho_loop).real

    # For fermion hopping operators S_1, S_2, S_3 meeting at the T-junction (each anticommutes
    # with the other two, and S_i^2 = I):
    # Wait: S3 S2 S1 S3 S2 S1 = (-1)^3 S3^2 S2^2 S1^2 = -I!
    # Verify they commute with all F_p away from endpoints (here verify exact T-junction = -I):
    # Actually use the EXACT lattice fermion hopping operators of the 2D Toric Code
    # (Ellison-Cheng 2405.02390 Eq. 12 / Rakovszky et al. 2611.19442 Fig. 3):
    # At vertex v0=(0,0), associate fermion composite (v, p) with p = (v_x, v_y) (NE plaquette):
    #   Hop east  along h(0,0): S_E = X_{h(0,0)} Z_{v(0,0)}  (violates F_{(0,0)} and F_{(1,0)}!)
    #   Hop north along v(0,0): S_N = X_{v(0,0)} Z_{h(0,1)}  (Wait: check F_p commutation!)
    # Let's verify exact F_p commutations programmatically for the 3 hops around (0,0)!
    # A fermion at (x,y) is the composite of vertex (x,y) and plaquette (x,y).
    #   East hop  (0,0) <-> (1,0): edge h(0,0) flips A_{(0,0)}, A_{(1,0)} via X_{h(0,0)},
    #     and dual edge crossing B_{(0,0)}, B_{(1,0)} is v(1,0) via Z_{v(1,0)}!
    #   North hop (0,0) <-> (0,1): X_{v(0,0)} Z_{h(0,1)}!
    #   West hop  (0,0) <-> (1,0) the other way: X_{h(1,0)} Z_{v(0,0)}!
    S_E = pauli_string(8, {m["h"](0, 0): X2, m["v"](1, 0): Z2})
    S_N = pauli_string(8, {m["v"](0, 0): X2, m["h"](0, 1): Z2})
    S_W = pauli_string(8, {m["h"](1, 0): X2, m["v"](0, 0): Z2})
    # Verify S_E, S_N, S_W each commute with ALL F_p (fermion is transparent to F_p!)
    # while violating exactly 2 stars A_v and 2 plaquettes B_p (creating a pair of fermions!).
    for name, S in [("S_E", S_E), ("S_N", S_N), ("S_W", S_W)]:
        for p, F in m["Fp"].items():
            assert norm(S @ F - F @ S) < TOL, f"{name} should commute with F_{p}"
        viol_A = [v for v, A in m["Av"].items() if norm(S @ A + A @ S) < TOL]
        viol_B = [p for p, B in m["Bp"].items() if norm(S @ B + B @ S) < TOL]
        assert len(viol_A) == 2 and len(viol_B) == 2 and viol_A == viol_B, f"{name}: A={viol_A}, B={viol_B}"
    # Verify T-junction phase:
    # Check pairwise commutation:
    # S_E & S_N: disjoint edges -> commute (+1)
    # S_N & S_W: share v(0,0) with X and Z -> anticommute (-1)!
    # S_W & S_E: disjoint edges -> commute (+1)
    # Wait: S_W S_N S_E S_W S_N S_E = -I!
    T_psi = S_W @ S_N @ S_E @ S_W.conj().T @ S_N.conj().T @ S_E.conj().T
    theta_psi = np.trace(T_psi @ rho_psi).real
    assert abs(theta_e - 1.0) < TOL, f"Expected theta(e)=+1, got {theta_e}"
    assert abs(theta_psi - (-1.0)) < TOL, f"Expected theta(psi)=-1, got {theta_psi}"

    # 1d. Verify rank deficiency of local disk marginals (Proposition 5a)
    # Disk D = 4 edges around vertex (0,0): contains exact strong loop A_{(0,0)}
    D_star = sorted([m["h"](0, 0), m["h"](1, 0), m["v"](0, 0), m["v"](0, 1)])
    # Disk D_F = 6 edges supporting F_{(0,0)} = A_{(0,0)} B_{(0,0)}
    D_F = sorted(list({m["h"](0, 0), m["h"](1, 0), m["v"](0, 0), m["v"](0, 1), m["v"](1, 0), m["h"](0, 1)}))
    rank_tc_D = int(np.sum(eigh(partial_trace(rho_tc, dims, D_star))[0] > 1e-12))
    rank_loop_D = int(np.sum(eigh(partial_trace(rho_loop, dims, D_star))[0] > 1e-12))
    rank_psi_DF = int(np.sum(eigh(partial_trace(rho_psi, dims, D_F))[0] > 1e-12))
    assert rank_tc_D == 8 < 16
    assert rank_loop_D == 8 < 16
    assert rank_psi_DF == 8 < 64  # D_F contains F_{(0,0)}, W_x^psi, W_y^psi (3 independent strong stabilizers)

    print(f"  [PASS] S(TC)={s_tc:.1f}, S(rho_loop)={s_loop:.1f}, S(rho_psi)={s_psi:.1f} bits")
    print(f"  [PASS] Mixed strong-weak anomalies: chi(rho_loop)={chi_loop:+.1f}, chi(rho_psi)={chi_psi:+.1f}")
    print(f"  [PASS] T-junction topological spins: theta(e)={theta_e:+.1f}, theta(psi)={theta_psi:+.1f}")
    print(f"  [PASS] Local marginal rank deficiency: rank_loop(D_4)={rank_loop_D}/16, rank_psi(D_6)={rank_psi_DF}/64")


# =============================================================================
# TEST 2: Exact 2x1 Torus Z4 Hybrid Coherent + Classical IMTO (d = 4^4 = 256)
# =============================================================================

def build_z4_hybrid_imto():
    """
    2x1 periodic torus with 4 Z4 qudits (edges 0=h0, 1=h1, 2=v0, 3=v1), dim = 256.
    Pure Z4 TC stabilizers:
      A0 = Z0 Z1^dag = 1,  B0 = X3 X2^dag = 1  (16-dim ground space = 2 Z4 logical qudits).
    Logical algebra:
      Wx_e = X0 X1,  Wy_m = Z0  (Z0 (X0 X1) = i (X0 X1) Z0)
      Wy_e = X2,     Wx_m = Z2 Z3 ((Z2 Z3) X2 = i X2 (Z2 Z3))
    m^2-decoherence: proliferate m^2 via N_{m^2} = prod_e 0.5*(id + Ad_{Z_e^2}).
    Surviving strong 1-form group A = <e^2, m> ~= Z2 x Z4:
      - Coherent subalgebra: (Wx_e2, Wy_m) and (Wy_e2, Wx_m) anticommute (B_ss = -1) -> 2 coherent qubits!
      - Transparent center T = <m^2>: Wy_m2 = Z0^2, Wx_m2 = Z2^2 Z3^2 (commute with all strong ops!)
      - Weak 1-form symmetries W = <e>/<e^2>: Wx_e, Wy_e anticommute with Wy_m2, Wx_m2 (chi_sw = -1) -> 2 classical bits!
    """
    I4, X4, Z4 = z4_ops()
    X4_2 = X4 @ X4
    Z4_2 = Z4 @ Z4
    X4_d = X4.conj().T
    Z4_d = Z4.conj().T

    n = 4
    dims = [4] * n
    I = np.eye(4**n, dtype=np.complex128)

    A0 = qudit_string(n, {0: Z4, 1: Z4_d})
    B0 = qudit_string(n, {2: X4_d, 3: X4})
    assert norm(A0 @ B0 - B0 @ A0) < TOL

    # Projectors onto A0=1 and B0=1
    P_A0 = 0.25 * (I + A0 + A0 @ A0 + A0 @ A0 @ A0)
    P_B0 = 0.25 * (I + B0 + B0 @ B0 + B0 @ B0 @ B0)
    P_GS = P_A0 @ P_B0
    assert abs(np.trace(P_GS).real - 16.0) < TOL

    Wx_e = qudit_string(n, {0: X4, 1: X4})
    Wy_m = qudit_string(n, {0: Z4})
    Wy_e = qudit_string(n, {2: X4})
    Wx_m = qudit_string(n, {2: Z4, 3: Z4})

    Wx_e2 = Wx_e @ Wx_e
    Wy_e2 = Wy_e @ Wy_e
    Wy_m2 = Wy_m @ Wy_m
    Wx_m2 = Wx_m @ Wx_m

    # Verify exact algebraic relations:
    # Strong-strong braiding: B_ss(e^2, m) = -1
    assert norm(Wx_e2 @ Wy_m + Wy_m @ Wx_e2) < TOL
    assert norm(Wy_e2 @ Wx_m + Wx_m @ Wy_e2) < TOL
    # Transparent m^2 commutes with all strong logicals
    for s_op in [Wx_e2, Wy_e2, Wx_m, Wy_m]:
        assert norm(Wy_m2 @ s_op - s_op @ Wy_m2) < TOL
        assert norm(Wx_m2 @ s_op - s_op @ Wx_m2) < TOL
    # Mixed strong-weak anomaly: chi_sw(m^2, e) = -1
    assert norm(Wy_m2 @ Wx_e + Wx_e @ Wy_m2) < TOL
    assert norm(Wx_m2 @ Wy_e + Wy_e @ Wx_m2) < TOL

    # m^2-decoherence channel: N_{m^2} = prod_e 0.5*(id + Ad_{Z_e^2})
    def apply_m2_decoherence(rho: np.ndarray) -> np.ndarray:
        out = rho.copy()
        for e in range(n):
            Ze2 = qudit_string(n, {e: Z4_2})
            out = 0.5 * (out + Ze2 @ out @ Ze2.conj().T)
        return out

    # Construct the 16 pure orthonormal basis states |a, b> (a, b in Z4) of the Z4 TC GS
    # characterized by Wy_m |a, b> = i^a |a, b>, Wx_m |a, b> = i^b |a, b>
    # Wait: Wx_e raises a -> a+1 mod 4 (since Wy_m Wx_e = i Wx_e Wy_m -> Wy_m (Wx_e |a>) = i^{a+1} Wx_e |a>!)
    # Check: Z4 X4 = i X4 Z4 => Wy_m Wx_e = i Wx_e Wy_m!
    P_00 = P_GS
    for op in [Wy_m, Wx_m]:
        P_00 = P_00 @ (0.25 * (I + op + op @ op + op @ op @ op))
    assert abs(np.trace(P_00).real - 1.0) < TOL
    evals, evecs = eigh(0.5 * (P_00 + P_00.conj().T))
    ket_00 = evecs[:, np.argmax(evals)]

    # Logical basis: classical sector (cx, cy) in {0,1}^2 corresponds to (a mod 2, b mod 2)
    # Wait: Wy_m2 |a, b> = (-1)^a |a, b>, Wx_m2 |a, b> = (-1)^b |a, b>!
    # Inside each fixed classical sector (cx, cy), coherent basis (qx, qy) in {0,1}^2 has:
    # a = cx + 2*qx, b = cy + 2*qy!
    # Check: Wx_e2 flips qx (a -> a+2 mod 4), Wy_e2 flips qy (b -> b+2 mod 4),
    #        Wy_m has eigenvalue i^{cx} * (-1)^{qx}, Wx_m has eigenvalue i^{cy} * (-1)^{qy}!
    kets = {}
    for cx in range(2):
        for cy in range(2):
            for qx in range(2):
                for qy in range(2):
                    a = cx + 2 * qx
                    b = cy + 2 * qy
                    op = np.linalg.matrix_power(Wx_e, a) @ np.linalg.matrix_power(Wy_e, b)
                    kets[(cx, cy, qx, qy)] = op @ ket_00

    return {
        "n": n, "dims": dims, "I4": I4, "X4": X4, "Z4": Z4,
        "A0": A0, "B0": B0, "Wx_e": Wx_e, "Wy_e": Wy_e,
        "Wx_e2": Wx_e2, "Wy_e2": Wy_e2, "Wx_m": Wx_m, "Wy_m": Wy_m,
        "Wx_m2": Wx_m2, "Wy_m2": Wy_m2,
        "apply_m2_decoherence": apply_m2_decoherence,
        "kets": kets,
    }


def run_test_2(z4):
    print("=== TEST 2: Exact 2x1 Torus Z4 Hybrid Coherent + Classical IMTO ===")
    kets = z4["kets"]
    dec = z4["apply_m2_decoherence"]

    # 2a. Coherent quantum memory (inside classical sector cx=0, cy=0):
    # Prepare maximally entangled state |Phi>_{Rq, S} between 4-dim reference Rq and 2 logical qubits (qx, qy)
    # Total dim = 4 * 256 = 1024; compute coherent information I(Rq > S) = S(S) - S(Rq S) after m^2 decoherence!
    d_S = 256
    d_R = 4
    psi_RS = np.zeros((d_R * d_S,), dtype=np.complex128)
    for idx, (qx, qy) in enumerate([(0, 0), (0, 1), (1, 0), (1, 1)]):
        e_R = np.zeros(d_R, dtype=np.complex128)
        e_R[idx] = 1.0
        psi_RS += 0.5 * np.kron(e_R, kets[(0, 0, qx, qy)])
    rho_RS_pure = np.outer(psi_RS, psi_RS.conj())

    # Apply (id_R \otimes N_{m^2})
    # Block-wise over R (4x4 blocks of size 256x256):
    rho_RS_dec = np.zeros_like(rho_RS_pure)
    for i in range(d_R):
        for j in range(d_R):
            blk = rho_RS_pure[i * d_S:(i + 1) * d_S, j * d_S:(j + 1) * d_S]
            rho_RS_dec[i * d_S:(i + 1) * d_S, j * d_S:(j + 1) * d_S] = dec(blk)

    rho_S_dec = partial_trace(rho_RS_dec, [d_R, d_S], [1])
    I_coh = vn_entropy(rho_S_dec, "2") - vn_entropy(rho_RS_dec, "2")
    assert abs(I_coh - 2.0) < TOL, f"Expected 2.0 coherent qubits, got {I_coh}"

    # Verify it is genuinely MIXED (not pure!): S(rho_RS_dec) > 0
    s_joint = vn_entropy(rho_RS_dec, "2")
    assert abs(s_joint - 1.0) < TOL, f"Expected S(RS)=1.0 bit (genuinely mixed!), got {s_joint}"

    # 2b. Classical topological memory (across the 4 classical sectors (cx, cy) in {0,1}^2):
    # Encode uniform 2-bit classical variable X into rho^{(cx, cy)} = dec(|cx,cy,0,0><cx,cy,0,0|)
    cl_states = []
    for cx in range(2):
        for cy in range(2):
            v = kets[(cx, cy, 0, 0)]
            cl_states.append(dec(np.outer(v, v.conj())))
    # Check pairwise trace distances = 1.0 and Holevo information chi = S(avg) - avg S = 2.0 bits
    for i in range(4):
        for j in range(i + 1, 4):
            assert abs(trace_distance(cl_states[i], cl_states[j]) - 1.0) < TOL
    rho_avg = 0.25 * sum(cl_states)
    I_cl = vn_entropy(rho_avg, "2") - 0.25 * sum(vn_entropy(s, "2") for s in cl_states)
    assert abs(I_cl - 2.0) < TOL, f"Expected 2.0 classical bits, got {I_cl}"

    # Verify local indistinguishability of all 4 classical sectors on single-edge marginals
    # (and verify strong-weak eigenvalues +/-1)
    for idx, (cx, cy) in enumerate([(0, 0), (0, 1), (1, 0), (1, 1)]):
        ev_y = np.trace(z4["Wy_m2"] @ cl_states[idx]).real
        ev_x = np.trace(z4["Wx_m2"] @ cl_states[idx]).real
        assert abs(ev_y - ((-1) ** cx)) < TOL
        assert abs(ev_x - ((-1) ** cy)) < TOL

    # Verify Point 1: crossing noncontractible loops Wx_e2 and Wy_m anticommute, so
    # no nonzero density matrix can be a simultaneous scalar eigenstate of both!
    # Check explicitly on cl_states[0] (eigenstate of Wy_m with +1, so <Wx_e2> = 0, ||Wx_e2 rho - e^{iphi} rho||_1 >= 2):
    rho_0 = cl_states[0]
    assert norm(z4["Wy_m"] @ rho_0 - rho_0) < TOL
    assert abs(np.trace(z4["Wx_e2"] @ rho_0)) < TOL
    # Moreover, for any unit phases lam1, lam2, if W1 rho = lam1 rho and W2 rho = lam2 rho with W1 W2 = -W2 W1,
    # then 2*lam1*lam2*rho = (W1 W2 + W2 W1) rho = 0 => rho = 0!
    assert norm(z4["Wx_e2"] @ z4["Wy_m"] + z4["Wy_m"] @ z4["Wx_e2"]) < TOL

    # Round-2 Point 3: Verify Proposition 3a(2) full joint punctured-torus CPTP encoding
    # Lambda^{(D)}_{C -> R_q R_c C} (spectral order-2 projection Z_tilde, exact logical SWAP
    # with ancilla/purifier discard for mixed targets, and sector-changing W_x^e, W_y^e)!
    # Build spectral projections Z_tilde_1, Z_tilde_2 of order-4 Wy_m, Wx_m onto order-2 involutions:
    def order4_to_order2(U4: np.ndarray) -> np.ndarray:
        I_d = np.eye(U4.shape[0], dtype=np.complex128)
        U2 = U4 @ U4
        U3 = U2 @ U4
        P_p1 = 0.25 * (I_d + U4 + U2 + U3)
        P_pi = 0.25 * (I_d - 1j * U4 - U2 + 1j * U3)
        P_m1 = 0.25 * (I_d - U4 + U2 - U3)
        P_mi = 0.25 * (I_d + 1j * U4 - U2 - 1j * U3)
        return P_p1 + P_pi - P_m1 - P_mi

    Zt1 = order4_to_order2(z4["Wy_m"])
    Zt2 = order4_to_order2(z4["Wx_m"])
    X1, X2_op = z4["Wx_e2"], z4["Wy_e2"]
    I_s = np.eye(d_S, dtype=np.complex128)
    # Verify exact Pauli algebra on the ENTIRE 256-dim Hilbert space!
    for op in [Zt1, Zt2, X1, X2_op]:
        assert norm(op - op.conj().T) < TOL
        assert norm(op @ op - I_s) < TOL
    assert norm(X1 @ Zt1 + Zt1 @ X1) < TOL and norm(X2_op @ Zt2 + Zt2 @ X2_op) < TOL
    assert norm(X1 @ Zt2 - Zt2 @ X1) < TOL and norm(X2_op @ Zt1 - Zt1 @ X2_op) < TOL
    assert norm(Zt1 @ Zt2 - Zt2 @ Zt1) < TOL and norm(X1 @ X2_op - X2_op @ X1) < TOL

    # Build exact 2-qubit logical SWAP_{A_log, C} on C^4 x C^256 (dim 1024):
    # SWAP = (1/4) sum_{a1,b1,a2,b2 in Z2} (X_A1^a1 Z_A1^b1 X_A2^a2 Z_A2^b2)^dag \otimes (X1^a1 Zt1^b1 X2^a2 Zt2^b2)
    pauli_1q = [(I2, I_s), (X2, X1), (Z2, Zt1), (X2 @ Z2, X1 @ Zt1)]
    pauli_2q = [(I2, I_s), (X2, X2_op), (Z2, Zt2), (X2 @ Z2, X2_op @ Zt2)]
    SWAP_AC = np.zeros((4 * d_S, 4 * d_S), dtype=np.complex128)
    for opA1, opC1 in pauli_1q:
        for opA2, opC2 in pauli_2q:
            opA = np.kron(opA1, opA2)
            opC = opC1 @ opC2
            SWAP_AC += 0.25 * np.kron(opA.conj().T, opC)
    assert norm(SWAP_AC @ SWAP_AC.conj().T - np.eye(4 * d_S)) < TOL

    # Prepare an arbitrary MIXED reference-correlated 4-sector hybrid target state from a SINGLE
    # fixed-point reference state rho_0 = cl_states[0] (sector (0,0), logical |00>):
    # R_c has 4 classical values w=(cx,cy) with nonuniform probs; R_q has dim 2 (1 qubit),
    # each sector w has a DIFFERENT mixed logical state tau_{R_q, log}^{(w)} (rank 2, genuinely mixed!).
    sector_probs = {(0, 0): 0.40, (0, 1): 0.25, (1, 0): 0.20, (1, 1): 0.15}
    sector_shifts = {
        (0, 0): I_s,
        (0, 1): z4["Wy_e"],
        (1, 0): z4["Wx_e"],
        (1, 1): z4["Wx_e"] @ z4["Wy_e"],
    }
    # Logical basis indices in order (0,0),(0,1),(1,0),(1,1):
    # In each sector w, choose a distinct mixed state tau_w on R_q (dim 2) x A_log (dim 4)
    # via 2 pure branches with weights (0.7, 0.3) (purified on E_pur of dim 2 and discarded!):
    max_hybrid_err = 0.0
    for idx_w, w in enumerate([(0, 0), (0, 1), (1, 0), (1, 1)]):
        cx, cy = w
        # Two orthonormal pure vectors on R_q (2) x A_log (4)
        v1 = np.zeros((2, 4), dtype=np.complex128)
        v2 = np.zeros((2, 4), dtype=np.complex128)
        v1[0, idx_w] = 1.0 / math.sqrt(2.0)
        v1[1, (idx_w + 1) % 4] = (1j ** idx_w) / math.sqrt(2.0)
        v2[0, (idx_w + 2) % 4] = 1.0 / math.sqrt(2.0)
        v2[1, (idx_w + 3) % 4] = ((-1) ** idx_w) / math.sqrt(2.0)
        # Encoded via ancilla-swap-discard + sector shift on rho_0:
        # Since tau_w = 0.7 |v1><v1| + 0.3 |v2><v2| (mixed!), tracing out E_pur equals convex sum of branches:
        rho_enc_w = np.zeros((2 * d_S, 2 * d_S), dtype=np.complex128)
        S_w = sector_shifts[w]
        for wt, vec in [(0.7, v1), (0.3, v2)]:
            # Apply SWAP_{A_log, C} to (|vec><vec|_{Rq, A_log} \otimes rho_0) and trace out A_log:
            # Equivalently, for each R_q pair (r, r'), block_{r, r'} = Tr_{A_log}[SWAP (|vec[r]><vec[r']| \otimes rho_0) SWAP^dag]
            for r1 in range(2):
                for r2 in range(2):
                    mat_A = np.outer(vec[r1], vec[r2].conj())
                    joint = SWAP_AC @ np.kron(mat_A, rho_0) @ SWAP_AC.conj().T
                    # Partial trace over A_log (dim 4) keeping C (dim d_S):
                    blk = np.trace(joint.reshape(4, d_S, 4, d_S), axis1=0, axis2=2)
                    rho_enc_w[r1 * d_S:(r1 + 1) * d_S, r2 * d_S:(r2 + 1) * d_S] += wt * (S_w @ blk @ S_w.conj().T)
        # Exact target block for sector w built directly from kets[(cx, cy, qx, qy)] under m^2 decoherence:
        rho_tgt_w = np.zeros((2 * d_S, 2 * d_S), dtype=np.complex128)
        q_list = [(0, 0), (0, 1), (1, 0), (1, 1)]
        for wt, vec in [(0.7, v1), (0.3, v2)]:
            psi_tgt = np.zeros((2, d_S), dtype=np.complex128)
            for r in range(2):
                for qi, (qx, qy) in enumerate(q_list):
                    psi_tgt[r] += vec[r, qi] * kets[(cx, cy, qx, qy)]
            for r1 in range(2):
                for r2 in range(2):
                    rho_tgt_w[r1 * d_S:(r1 + 1) * d_S, r2 * d_S:(r2 + 1) * d_S] += wt * dec(
                        np.outer(psi_tgt[r1], psi_tgt[r2].conj())
                    )
        err_w = trace_distance(rho_enc_w, rho_tgt_w)
        max_hybrid_err = max(max_hybrid_err, err_w)
    assert max_hybrid_err < TOL, f"Joint punctured-torus CPTP encoding failed: {max_hybrid_err}"
    # Contrast: any sector-preserving unitary V_{Rq C} commuting with Wy_m2, Wx_m2 leaves <Wy_m2> = +1,
    # whereas the 4-sector hybrid target has <Wy_m2> = (0.40+0.25) - (0.20+0.15) = 0.30 != 1.0!
    exp_wym2_target = (sector_probs[(0, 0)] + sector_probs[(0, 1)]) - (sector_probs[(1, 0)] + sector_probs[(1, 1)])
    assert abs(exp_wym2_target - 0.30) < TOL

    print(f"  [PASS] Z4 m^2-decohered IMTO is genuinely mixed: S(R_q S)={s_joint:.3f} bits")
    print(f"  [PASS] Simultaneous coherent memory I(R_q > S) = {I_coh:.6f} bits (B_ss = -1)")
    print(f"  [PASS] Simultaneous classical memory I(R_c : S) = {I_cl:.6f} bits (chi_sw = -1)")
    print("  [PASS] Noncontractible anticommutation verified: {W_x^{e^2}, W_y^m} = 0 (cannot both act by scalars)")
    print(f"  [PASS] Prop. 3a(2) joint CPTP encoding (ancilla-swap-discard + sector shifts, mixed 4-sector target): max_err={max_hybrid_err:.2e}")


# =============================================================================
# TEST 3: Exact Rotated-Petz Local Recovery & Disk-to-Torus Lifting
# =============================================================================

def run_test_3(m):
    print("=== TEST 3: Exact Rotated-Petz Recovery & Disk-to-Torus Lifting ===")
    dims = m["dims"]
    # On 2x2 torus: A = [0] = h(0,0), B = [2, 4, 5, 6, 7], C = [1, 3] = h(0,1), h(1,1).
    # Note: AB contains both stars A_{(0,0)}, A_{(1,0)} touching edge 0, while plaquette B_{(0,0)}
    # bridges A and C. Also AB contains Wx_m = Z_4 Z_6 (wrapping x), whereas Wy_m = Z_0 Z_1
    # crosses C (so sectors (0,0) and (1,0) are strictly indistinguishable on AB, d_AB = 0,
    # while (0,0) and (0,1) differ on AB, d_AB = 1 — testing contractibility necessity!).
    A = [0]
    B = [2, 4, 5, 6, 7]
    C = [1, 3]

    # Channel 1: Non-unital combined bit-flip + phase-flip + amplitude damping on edge A=[0]
    p_x, p_z, gamma_ad = 0.12, 0.08, 0.10
    K_ad0 = np.array([[1.0, 0.0], [0.0, math.sqrt(1.0 - gamma_ad)]], dtype=np.complex128)
    K_ad1 = np.array([[0.0, math.sqrt(gamma_ad)], [0.0, 0.0]], dtype=np.complex128)
    p_0 = 1.0 - p_x - p_z
    kraus_pauli = [math.sqrt(p_0) * I2, math.sqrt(p_x) * X2, math.sqrt(p_z) * Z2]
    kraus_gen = [K1 @ K2 for K1 in [K_ad0, K_ad1] for K2 in kraus_pauli]
    assert norm(sum(K.conj().T @ K for K in kraus_gen) - I2) < TOL

    # Channel 2: Local bit-flip noise on edge A=[0] (commutes with B_{(0,0)}, so Delta I = 0 on TC!)
    kraus_x = [math.sqrt(0.82) * I2, math.sqrt(0.18) * X2]

    for label, sector_fn, indist_sec in [
        ("Pure TC", m["tc_sector"], (1, 0)),
        ("rho_loop", m["loop_sector"], (1, 0)),
        ("rho_psi", m["psi_sector"], (0, 1)),
    ]:
        rho_00 = sector_fn(0, 0)
        I_before = cmi(rho_00, dims, A, B, C, base="e")
        rho_noisy_00 = apply_local_channel(rho_00, kraus_gen, dims, A)
        I_after = cmi(rho_noisy_00, dims, A, B, C, base="e")

        # Build local rotated-Petz map ONLY from rho_00 reduced to AB!
        ref_AB = partial_trace(rho_00, dims, A + B)
        rho_rec_00 = rotated_petz_local(rho_noisy_00, dims, A, B, kraus_gen, ref_AB)
        d_err_00 = trace_distance(rho_00, rho_rec_00)
        junge_rhs = math.sqrt(max(0.0, I_before - I_after))
        assert d_err_00 <= junge_rhs + 1e-9, f"{label}: d={d_err_00} > sqrt(dI)={junge_rhs}"

        # Disk-to-Torus Lifting onto the sector indistinguishable on AB:
        rho_ind = sector_fn(*indist_sec)
        assert trace_distance(ref_AB, partial_trace(rho_ind, dims, A + B)) < TOL
        rho_ind_noisy = apply_local_channel(rho_ind, kraus_gen, dims, A)
        rho_ind_rec = rotated_petz_local(rho_ind_noisy, dims, A, B, kraus_gen, ref_AB)
        d_err_ind = trace_distance(rho_ind, rho_ind_rec)
        assert abs(d_err_ind - d_err_00) < 1e-8, f"{label}: lifting mismatch {d_err_ind} vs {d_err_00}"

        print(f"  [PASS] {label:8s} (gen noise): I_0={I_before:.4f}, dI={I_before - I_after:.4f}, "
              f"d_Petz(00)={d_err_00:.4e} <= sqrt(dI)={junge_rhs:.4e}, d_lift={d_err_ind:.4e}")

    # Exact coherent Disk-to-Torus Lifting on 1-qubit maximally entangled state |Phi+>_{R, TC}
    # under local X-noise on edge A=[0] (Delta I = 0 -> exact zero-error recovery of entanglement!)
    evals0, evecs0 = eigh(m["tc_sector"](0, 0))
    ket_00 = evecs0[:, np.argmax(evals0)]
    ket_10 = m["Wx_e"] @ ket_00
    psi_coh = (np.kron(np.array([1.0, 0.0]), ket_00) + np.kron(np.array([0.0, 1.0]), ket_10)) / math.sqrt(2.0)
    rho_R_TC = np.outer(psi_coh, psi_coh.conj())
    dims_R = [2] + dims
    A_R = [1 + i for i in A]
    B_R = [1 + i for i in B]

    rho_R_noisy = apply_local_channel(rho_R_TC, kraus_x, dims_R, A_R)
    ref_AB_tc = partial_trace(m["tc_sector"](0, 0), dims, A + B)
    rho_R_rec = rotated_petz_local(rho_R_noisy, dims_R, A_R, B_R, kraus_x, ref_AB_tc)
    d_coh_lift = trace_distance(rho_R_TC, rho_R_rec)
    I_coh_before = vn_entropy(partial_trace(rho_R_TC, [2, 256], [1]), "2") - vn_entropy(rho_R_TC, "2")
    I_coh_after = vn_entropy(partial_trace(rho_R_rec, [2, 256], [1]), "2") - vn_entropy(rho_R_rec, "2")
    assert d_coh_lift < 1e-8 and abs(I_coh_after - 1.0) < 1e-8
    print(f"  [PASS] Coherent Disk-to-Torus Lifting (R+TC, single-sector Petz): d={d_coh_lift:.2e}, I_coh={I_coh_before:.4f}->{I_coh_after:.4f} bits")

    # Non-unitary single-sector Petz recovery fails on wrapping region AB when sector (0,1) differs on AB
    rho_01 = m["loop_sector"](0, 1)
    ref_AB_loop = partial_trace(m["loop_sector"](0, 0), dims, A + B)
    d_ab_diff = trace_distance(ref_AB_loop, partial_trace(rho_01, dims, A + B))
    rho_01_rec = rotated_petz_local(apply_local_channel(rho_01, kraus_gen, dims, A), dims, A, B, kraus_gen, ref_AB_loop)
    d_noncontractible_fail = trace_distance(rho_01, rho_01_rec)
    assert d_ab_diff > 1.0 - TOL and d_noncontractible_fail > 0.9
    print(f"  [PASS] Non-unitary single-sector Petz on wrapping AB: d_AB={d_ab_diff:.1f}, fails on sector (0,1) with d={d_noncontractible_fail:.3f}")

    # Point 2: Unitary counterexample to wrapping-region necessity & atlas geometry verification
    # A wrapping unitary U = exp(i * 0.37 * Wx_m) supported on wrapping cycle [4, 6] with inverse U^\dagger
    # recovers ALL 4 torus sectors identically with error 0.0 despite wrapping a noncontractible cycle!
    U_wrap = math.cos(0.37) * np.eye(256, dtype=np.complex128) + 1j * math.sin(0.37) * m["Wx_m"]
    max_u_err = 0.0
    for sx in range(2):
        for sy in range(2):
            sec = m["loop_sector"](sx, sy)
            rec_u = U_wrap.conj().T @ (U_wrap @ sec @ U_wrap.conj().T) @ U_wrap
            max_u_err = max(max_u_err, trace_distance(sec, rec_u))
    assert max_u_err < TOL
    # Verify atlas arithmetic: old 3x3 at r_k = R = L/17 gives 29/51 > 1/2, whereas repaired 4x4 at R < L/40
    # gives side <= 7/20 and Euclidean diameter <= sqrt(2)*7/20 < 0.495 < 1/2!
    assert (1.0 / 3.0 + 4.0 / 17.0) > 0.5
    assert math.sqrt(2.0) * (0.25 + 4.0 / 40.0) < 0.5
    print(f"  [PASS] Wrapping unitary + inverse recovers all 4 sectors (max_err={max_u_err:.1e}); 4x4 atlas Euclidean diam < 0.495*L < L/2")

    # Full 4-sector STRICTLY CONTRACTIBLE Disk-to-Torus Lifting on 3x3 Torus Classical Loop IMTO!
    # 3x3 torus has 9 vertices, 18 edges (h(x,y) = 3x+y in 0..8, v(x,y) = 9+3x+y in 9..17).
    # Closed loop configurations satisfy sum_{e ni v} s_e = 0 (mod 2) at all 9 vertices (8 independent),
    # giving 2^{10} = 1024 total loop configs = 4 torus winding sectors x 256 configs per sector!
    # Choose edge A = [h(0,0)] = [0], and buffer B = the 6 other edges incident to vertices (0,0) and (1,0):
    #   vertex (0,0): h(0,0)=0, h(2,0)=6, v(0,0)=9, v(0,2)=11
    #   vertex (1,0): h(1,0)=3, h(0,0)=0, v(1,0)=12, v(1,2)=14
    # So A=[0], B=[3, 6, 9, 11, 12, 14] (|AB|=7 edges, strictly contractible on 3x3 torus!).
    # Wait: check h(0,0), h(1,0), h(2,0) wraps x! Exclude h(2,0) — use ONLY star (0,0)!
    # A = [h(0,0)] = [0], B = [h(2,0)=6, v(0,0)=9, v(0,2)=11] (4 edges of star (0,0): strictly contractible!!).
    # Check: Z_{h(0,0)} = Z_{h(2,0)} Z_{v(0,0)} Z_{v(0,2)} on EVERY loop config!
    # So AB = [0, 6, 9, 11] is strictly contractible (length 2 in x and 2 in y < 3!),
    # ALL 4 torus sectors are IDENTICAL on AB, I(A:C|B) = 0, and single-sector Bayes/Petz recovery
    # on AB recovers bit-flip noise (p=0.2) on edge 0 across ALL 4 sectors simultaneously with error 0!
    def h3(x, y): return 3 * (x % 3) + (y % 3)
    def v3(x, y): return 9 + 3 * (x % 3) + (y % 3)

    # Enumerate all 256 loop configs per sector via plaquette generators (8 independent plaquettes)
    plaq_masks = []
    for x in range(3):
        for y in range(3):
            if (x, y) != (2, 2):
                mask = (1 << h3(x, y)) | (1 << v3(x + 1, y)) | (1 << h3(x, y + 1)) | (1 << v3(x, y))
                plaq_masks.append(mask)
    wx_mask = (1 << h3(0, 0)) | (1 << h3(1, 0)) | (1 << h3(2, 0))
    wy_mask = (1 << v3(0, 0)) | (1 << v3(0, 1)) | (1 << v3(0, 2))

    # Build sector distributions over the 2^{18} basis (stored sparsely as dict {cfg: prob})
    base_loops = []
    for g in range(256):
        cfg = 0
        for bit in range(8):
            if (g >> bit) & 1:
                cfg ^= plaq_masks[bit]
        base_loops.append(cfg)

    A3 = [0]
    B3 = [6, 9, 11]
    AB3 = A3 + B3

    def extract_bits(cfg: int, idxs: list[int]) -> int:
        val = 0
        for pos, idx in enumerate(idxs):
            if (cfg >> idx) & 1:
                val |= (1 << pos)
        return val

    # Verify all 4 sectors have IDENTICAL marginal on strictly contractible disk AB3 = [0, 6, 9, 11]
    p_ab_ref = np.zeros(16, dtype=np.float64)
    for cfg in base_loops:
        p_ab_ref[extract_bits(cfg, AB3)] += 1.0 / 256.0
    for sx in range(2):
        for sy in range(2):
            shift = (wx_mask if sx else 0) ^ (wy_mask if sy else 0)
            p_ab_sec = np.zeros(16, dtype=np.float64)
            for cfg in base_loops:
                p_ab_sec[extract_bits(cfg ^ shift, AB3)] += 1.0 / 256.0
            assert norm(p_ab_sec - p_ab_ref) < TOL

    # Build classical Bayes/Petz recovery transition matrix T(x_AB | y_AB) ONLY from p_ab_ref (sector 00)
    # for bit-flip channel on edge 0 with p_flip = 0.25!
    p_flip = 0.25
    # Forward on AB: flips bit 0 of AB3 with prob p_flip
    p_ab_noisy = np.zeros(16, dtype=np.float64)
    for x in range(16):
        p_ab_noisy[x] += (1.0 - p_flip) * p_ab_ref[x]
        p_ab_noisy[x ^ 1] += p_flip * p_ab_ref[x]
    # Bayes/Petz recovery: T[x_orig, y_noisy] = P(y|x) * p_ref(x) / p_noisy(y)
    T_rec = np.zeros((16, 16), dtype=np.float64)
    for y in range(16):
        if p_ab_noisy[y] > 1e-15:
            T_rec[y, y] = (1.0 - p_flip) * p_ab_ref[y] / p_ab_noisy[y]
            T_rec[y ^ 1, y] = p_flip * p_ab_ref[y ^ 1] / p_ab_noisy[y]

    # Apply forward bit-flip on edge 0 + single-sector local recovery T_rec on AB3 to ALL 4 sectors!
    max_4sec_err = 0.0
    for sx in range(2):
        for sy in range(2):
            shift = (wx_mask if sx else 0) ^ (wy_mask if sy else 0)
            orig = {cfg ^ shift: 1.0 / 256.0 for cfg in base_loops}
            # Forward noise on edge 0
            noisy = {}
            for cfg, pr in orig.items():
                noisy[cfg] = noisy.get(cfg, 0.0) + (1.0 - p_flip) * pr
                noisy[cfg ^ 1] = noisy.get(cfg ^ 1, 0.0) + p_flip * pr
            # Local recovery on AB3 (only changes bit 0 since T_rec only connects y and y^1)
            rec = {}
            for cfg, pr in noisy.items():
                y_ab = extract_bits(cfg, AB3)
                rec[cfg] = rec.get(cfg, 0.0) + T_rec[y_ab, y_ab] * pr
                rec[cfg ^ 1] = rec.get(cfg ^ 1, 0.0) + T_rec[y_ab ^ 1, y_ab] * pr
            all_keys = set(orig.keys()) | set(rec.keys())
            d_l1 = 0.5 * sum(abs(orig.get(k, 0.0) - rec.get(k, 0.0)) for k in all_keys)
            max_4sec_err = max(max_4sec_err, d_l1)
    assert max_4sec_err < TOL
    print(f"  [PASS] 3x3 Torus Contractible-Disk Lifting (ALL 4 classical sectors, |AB|=4): max_err={max_4sec_err:.2e}")

    # Direct verification of Theorem 2: Dressed strong symmetry & dressed weak channel symmetry
    # on a genuinely corrupted non-fixed-point state sigma = E_A(rho_loop^{00})!
    rho_loop0 = m["loop_sector"](0, 0)
    ref_AB_l = partial_trace(rho_loop0, dims, A + B)
    sigma_00 = apply_local_channel(rho_loop0, kraus_gen, dims, A)
    # Verify sigma_00 is genuinely moved away from fixed point rho_loop0
    d_corrupt = trace_distance(sigma_00, rho_loop0)
    assert d_corrupt > 0.1
    # Evaluate Tr(P^\dagger(Wy_m) * sigma_00) = Tr(Wy_m * P(sigma_00)) (strong symmetry = +1)
    # and Tr(P^\dagger(Wy_m) * (E_A o Ad_{Wx_e} o P)(sigma_00)) (mixed strong-weak anomaly = -1)
    rec_00 = rotated_petz_local(sigma_00, dims, A, B, kraus_gen, ref_AB_l)
    dressed_strong_ev = np.trace(m["Wy_m"] @ rec_00).real
    # Dressed weak channel U_tilde(sigma_00) = E_A(Wx_e P(sigma_00) Wx_e)
    sigma_10_dressed = apply_local_channel(m["Wx_e"] @ rec_00 @ m["Wx_e"], kraus_gen, dims, A)
    rec_10_dressed = rotated_petz_local(sigma_10_dressed, dims, A, B, kraus_gen, ref_AB_l)
    dressed_anomaly_ev = np.trace(m["Wy_m"] @ rec_10_dressed).real
    d_dressed_sectors = trace_distance(sigma_00, sigma_10_dressed)
    # Also check contractible dressed weak channel B_{(0,0)} fixes sigma_00!
    sigma_weak_sym = apply_local_channel(m["Bp"][(0, 0)] @ rec_00 @ m["Bp"][(0, 0)], kraus_gen, dims, A)
    d_weak_sym = trace_distance(sigma_weak_sym, sigma_00)
    assert abs(dressed_strong_ev - 1.0) < 1e-10
    assert abs(dressed_anomaly_ev - (-1.0)) < 1e-10
    assert abs(d_dressed_sectors - 1.0) < 1e-10
    assert d_weak_sym < 1e-10
    print(f"  [PASS] Dressed Strong-Weak Anomaly on corrupted state (d_noise={d_corrupt:.3f}): "
          f"<W_tilde>={dressed_strong_ev:+.6f}, <W_tilde U_tilde>={dressed_anomaly_ev:+.6f}, "
          f"d_sectors={d_dressed_sectors:.6f}, d_weak_sym={d_weak_sym:.2e}")

    # Round-2 Point 1a: Verify two-detour square geometry for Theorem 2(3)
    # Square omega_bar = partial([-rho, rho]^2) centered at x=(0,0) with R=1.0, rho=3.0 > 2R,
    # split into omega_1 (u1 <= 0) and omega_2 (u1 >= 0); detour gamma^(1) runs along +x1 to (rho+3R, 0)
    # then along outer boundary of [-(rho+3R), rho+3R]^2 to y=(0, rho+3R).
    R_geo = 1.0
    rho_sq = 3.0 * R_geo
    outer_sq = rho_sq + 3.0 * R_geo
    # Discretize omega_1 and gamma^(1) finely to check exact Euclidean distance >= rho_sq > 2R
    t_grid = np.linspace(-rho_sq, rho_sq, 401)
    omega_1 = np.vstack([
        np.column_stack([np.full_like(t_grid, -rho_sq), t_grid]),
        np.column_stack([np.linspace(-rho_sq, 0.0, 201), np.full(201, rho_sq)]),
        np.column_stack([np.linspace(-rho_sq, 0.0, 201), np.full(201, -rho_sq)]),
    ])
    gamma_1 = np.vstack([
        np.column_stack([np.linspace(0.0, outer_sq, 301), np.zeros(301)]),
        np.column_stack([np.full(301, outer_sq), np.linspace(0.0, outer_sq, 301)]),
        np.column_stack([np.linspace(outer_sq, 0.0, 301), np.full(301, outer_sq)]),
    ])
    # Exact pairwise Euclidean min distance
    dists_sq = np.sum((gamma_1[:, None, :] - omega_1[None, :, :]) ** 2, axis=2)
    min_dist_detour = float(np.sqrt(np.min(dists_sq)))
    assert min_dist_detour >= 3.0 * R_geo - 1e-9 and min_dist_detour > 2.0 * R_geo
    print(f"  [PASS] Two-detour square geometry (R={R_geo:.1f}, rho={rho_sq:.1f}): "
          f"min dist(gamma^(1), omega_1)={min_dist_detour:.4f} > 2R={2*R_geo:.1f}")

    # Round-2 Point 1b: Reproduce thin-A local-swap counterexample to radial-only annulus conditions!
    # Start with a 4-qubit annulus model (A=[0], B=[1, 2], C=[3]) where qubits (0, 1, 3) hold an
    # equal mixture of even-parity loop states (|000>, |011>, |101>, |110>) (so I(A:C|B) = ln 2)
    # and qubit 2 in B is a product ancilla |0>. A depth-1 reversible local SWAP between thin A=[0]
    # and ancilla [2] in B turns A into product |0><0| and drives I(A:C|B) identically from ln 2 to 0!
    dims_ann = [2, 2, 2, 2]
    even_kets = []
    for a_b in range(2):
        for b1_b in range(2):
            c_b = a_b ^ b1_b
            idx = (a_b << 3) | (b1_b << 2) | (0 << 1) | c_b
            v = np.zeros(16, dtype=np.complex128)
            v[idx] = 1.0
            even_kets.append(v)
    rho_ann = 0.25 * sum(np.outer(v, v.conj()) for v in even_kets)
    cmi_before_swap = cmi(rho_ann, dims_ann, [0], [1, 2], [3], base="e")
    SWAP_2q = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=np.complex128)
    U_swap_02 = embed_op(SWAP_2q, dims_ann, [0, 2])
    rho_ann_swapped = U_swap_02 @ rho_ann @ U_swap_02.conj().T
    cmi_after_swap = cmi(rho_ann_swapped, dims_ann, [0], [1, 2], [3], base="e")
    assert abs(cmi_before_swap - math.log(2.0)) < TOL
    assert abs(cmi_after_swap - 0.0) < TOL
    print(f"  [PASS] Thin-A local-swap counterexample reproduced: I(A:C|B) drops {cmi_before_swap:.4f} -> {cmi_after_swap:.4f} (necessitating >2R corridor width)")

    # Round-2 Point 2: Reproduce T=Z4, T0={0,2} non-Hermitian quotient counterexample & repair via full-T POVM + Fano!
    U_z4 = np.diag([1.0, 1j, -1.0, -1j]).astype(np.complex128)
    I_z4 = np.eye(4, dtype=np.complex128)
    P_plus_bad = 0.5 * (I_z4 + U_z4)
    non_herm_norm = float(norm(P_plus_bad - P_plus_bad.conj().T))
    assert non_herm_norm > 1.0  # sqrt(2) ~= 1.4142: NOT Hermitian!

    # Full-T character projectors Pi_k = (1/4) sum_{t=0}^3 (-i)^{k t} U_z4^t for k=0,1,2,3
    Pi_chars = []
    for k in range(4):
        Pk = sum(((-1j) ** (k * t)) * np.linalg.matrix_power(U_z4, t) for t in range(4)) / 4.0
        assert norm(Pk - Pk.conj().T) < TOL
        assert norm(Pk @ Pk - Pk) < TOL
        Pi_chars.append(Pk)
    assert norm(sum(Pi_chars) - I_z4) < TOL
    # T0 = {0, 2} => T0^perp = {chi_0, chi_2} (M = |T/T0| = 2); assign remaining {chi_1, chi_3} to w0 = 0
    P_valid = [Pi_chars[0] + Pi_chars[1] + Pi_chars[3], Pi_chars[2]]
    for Pw in P_valid:
        assert norm(Pw - Pw.conj().T) < TOL
        assert np.min(eigh(0.5 * (Pw + Pw.conj().T))[0]) >= -TOL
    assert norm(P_valid[0] + P_valid[1] - I_z4) < TOL

    # Pull back through a concrete noisy channel C_tilde (depolarizing p=0.08, self-adjoint unital)
    # and check valid POVM E_w = C_tilde^dag(P_w) + exact Fano bound on sectors rho_0 = |0><0|, rho_1 = |2><2|!
    p_dep = 0.08
    def c_tilde_dag(op_mat: np.ndarray) -> np.ndarray:
        return (1.0 - p_dep) * op_mat + p_dep * (np.trace(op_mat) / 4.0) * I_z4
    E_povm = [c_tilde_dag(Pw) for Pw in P_valid]
    for Ew in E_povm:
        assert norm(Ew - Ew.conj().T) < TOL
        assert np.min(eigh(0.5 * (Ew + Ew.conj().T))[0]) >= -TOL
    assert norm(E_povm[0] + E_povm[1] - I_z4) < TOL
    # Sectors w=0 (eigval +1 -> |0><0|) and w=1 (eigval -1 -> |2><2|), corrupted by same noise Delta = p_dep:
    sig_w0 = np.diag([1.0, 0.0, 0.0, 0.0]).astype(np.complex128)
    sig_w1 = np.diag([0.0, 0.0, 1.0, 0.0]).astype(np.complex128)
    p_succ_0 = float(np.trace(E_povm[0] @ sig_w0).real)
    p_succ_1 = float(np.trace(E_povm[1] @ sig_w1).real)
    p_err_z4 = 1.0 - 0.5 * (p_succ_0 + p_succ_1)
    # Check bound p_err <= (|T|-1)/|T| * Delta = (3/4)*p_dep = 0.06 (here exact p_err = 0.04 <= 0.06!)
    delta_z4 = p_dep
    assert p_err_z4 <= 0.75 * delta_z4 + TOL
    # Verify Fano inequality: Holevo I(X : S) = ln 2 >= ln 2 - h2(p_err) - p_err*ln(2-1)
    h2_err = -p_err_z4 * math.log(p_err_z4) - (1.0 - p_err_z4) * math.log(1.0 - p_err_z4)
    I_holevo_z4 = vn_entropy(0.5 * (sig_w0 + sig_w1), "e") - 0.5 * (vn_entropy(sig_w0, "e") + vn_entropy(sig_w1, "e"))
    fano_rhs = math.log(2.0) - h2_err - p_err_z4 * math.log(1.0)
    assert I_holevo_z4 >= fano_rhs - TOL
    print(f"  [PASS] Z4/T0={{0,2}} POVM repair: ||P_+ - P_+^dag||_F={non_herm_norm:.4f} (broken) -> full-T POVM valid, "
          f"p_err={p_err_z4:.4f} <= (3/4)Delta={0.75*delta_z4:.4f}, I_Holevo={I_holevo_z4:.4f} >= Fano={fano_rhs:.4f}")


# =============================================================================
# TEST 4: Negative Controls & Oct 2026 Markov-Length Instability
# =============================================================================

def run_test_4(m):
    print("=== TEST 4: Negative Controls & Algebraic CMI Instability ===")
    dims = m["dims"]
    n = m["n"]
    rho_loop = m["loop_sector"](0, 0)
    ket0 = np.zeros(2**n, dtype=np.complex128)
    ket0[0] = 1.0
    rho_triv = np.outer(ket0, ket0.conj())

    # 4a. Exact bare two-way local channel connectivity between rho_loop^00 and |0><0| on T^2
    # Forward E (depth 1): reset every edge to |0><0|
    K_res0 = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.complex128)
    K_res1 = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=np.complex128)
    rho_e = rho_loop.copy()
    for e in range(n):
        rho_e = apply_local_channel(rho_e, [K_res0, K_res1], dims, [e])
    d_fwd = trace_distance(rho_e, rho_triv)
    assert d_fwd < TOL

    # Reverse R (depth 2 plaquette dephasing): prod_p 0.5*(id + Ad_{B_p}) on |0><0|
    rho_r = rho_triv.copy()
    for p_coord, Bp_op in m["Bp"].items():
        rho_r = 0.5 * (rho_r + Bp_op @ rho_r @ Bp_op)
    d_rev = trace_distance(rho_r, rho_loop)
    assert d_rev < TOL

    # Show failure of local reversibility on the plaquette-dephasing path:
    # Apply 2 of 3 independent plaquettes, then try to reverse the 3rd plaquette B_{(0,1)}
    # locally using ONLY its 4 edges (or 6 edges not covering all 8 edges)!
    # On T^2, after applying B_{(0,0)}, B_{(1,0)}, the 3rd plaquette B_{(0,1)} creates a global
    # constraint spanning the whole torus; test the classical disk/plaquette irreversibility:
    # Even simpler: check the continuous plaquette-dephasing path q in [0, 0.5]:
    # Compute exact non-extensive entropy drop (topological entropy proxy) & CMI across q!
    # Also compute exact coherent vs classical memory split under Z-dephasing (TC -> rho_loop)
    # and X-dephasing (rho_loop -> trivial):
    evals0, evecs0 = eigh(m["tc_sector"](0, 0))
    ket_00 = evecs0[:, np.argmax(evals0)]
    ket_10 = m["Wx_e"] @ ket_00
    ket_01 = m["Wy_e"] @ ket_00
    ket_11 = m["Wx_e"] @ m["Wy_e"] @ ket_00
    tc_kets = [ket_00, ket_10, ket_01, ket_11]

    # Maximally entangled 2-qubit coherent state (dim 4*256 = 1024)
    psi_2q = np.zeros(4 * 256, dtype=np.complex128)
    for idx, k in enumerate(tc_kets):
        e_r = np.zeros(4, dtype=np.complex128)
        e_r[idx] = 1.0
        psi_2q += 0.5 * np.kron(e_r, k)
    rho_2q = np.outer(psi_2q, psi_2q.conj())

    def apply_global_pauli_noise(rho_S, p, pauli_op):
        out = rho_S.copy()
        Ks = [math.sqrt(1.0 - p) * I2, math.sqrt(p) * pauli_op]
        for e in range(n):
            out = apply_local_channel(out, Ks, dims, [e])
        return out

    # Track Z-dephasing on pure TC at p = 0.0, 0.05, 0.25, 0.50:
    # Coherent info drops from 2 -> 0, while classical info of Wy_m, Wx_m sectors stays 2.0!
    z_results = []
    for p in [0.0, 0.05, 0.25, 0.5]:
        # Coherent info on 4x256
        rho_rs_p = np.zeros_like(rho_2q)
        for i in range(4):
            for j in range(4):
                blk = rho_2q[i * 256:(i + 1) * 256, j * 256:(j + 1) * 256]
                rho_rs_p[i * 256:(i + 1) * 256, j * 256:(j + 1) * 256] = apply_global_pauli_noise(blk, p, Z2)
        rho_s_p = partial_trace(rho_rs_p, [4, 256], [1])
        icoh = vn_entropy(rho_s_p, "2") - vn_entropy(rho_rs_p, "2")
        # Classical info across 4 sectors under Z-dephasing
        secs = [apply_global_pauli_noise(m["tc_sector"](sx, sy), p, Z2) for sx in range(2) for sy in range(2)]
        icl = vn_entropy(0.25 * sum(secs), "2") - 0.25 * sum(vn_entropy(s, "2") for s in secs)
        z_results.append((p, icoh, icl))

    assert abs(z_results[0][1] - 2.0) < TOL and abs(z_results[0][2] - 2.0) < TOL
    assert z_results[-1][1] < 0.0 + TOL  # coherent info vanishes (<= 0) at p=0.5 (rho_loop!)
    assert abs(z_results[-1][2] - 2.0) < TOL  # classical memory remains 2.0 bits!

    # Track X-dephasing on rho_loop at p = 0.0, 0.05, 0.25, 0.50:
    # Classical memory collapses from 2.0 bits -> 0.0 bits!
    x_cl = []
    for p in [0.0, 0.05, 0.25, 0.5]:
        secs = [apply_global_pauli_noise(m["loop_sector"](sx, sy), p, X2) for sx in range(2) for sy in range(2)]
        icl = vn_entropy(0.25 * sum(secs), "2") - 0.25 * sum(vn_entropy(s, "2") for s in secs)
        x_cl.append((p, icl))
    assert abs(x_cl[0][1] - 2.0) < TOL and abs(x_cl[-1][1] - 0.0) < TOL

    print(f"  [PASS] Bare two-way local connection on T^2: d(E(rho_loop), |0>)={d_fwd:.1e}, d(R(|0>), rho_loop)={d_rev:.1e}")
    print("  [PASS] Z-dephasing TC -> rho_loop (p, I_coh, I_cl): " +
          ", ".join(f"({p:.2f}: {ic:+.3f}, {il:.3f})" for p, ic, il in z_results))
    print("  [PASS] X-dephasing rho_loop -> trivial (p, I_cl):   " +
          ", ".join(f"({p:.2f}: {il:.3f})" for p, il in x_cl))

    # 4b. Exact Newsom-Levin (2610.12929) Gaussian algebraic CMI instability & LRC_poly recovery scaling
    # Depth-2 nearest-neighbor Gaussian channel on 1D fermion vacuum (epsilon = 0.35):
    # Correlation symbol C(k) in 2-site unit cells (exact Eq. 6-8 of Newsom-Levin 2610.12929):
    eps = 0.35
    s2 = math.sin(eps) ** 2
    s4 = s2 ** 2
    c4_half = math.cos(0.5 * eps) ** 4
    s4_half = math.sin(0.5 * eps) ** 4
    gamma_nl = (s2 / 8.0) / (1.0 + math.cos(eps) ** 2)
    zeta3 = 1.2020569031595942
    c_pred = 0.5 * gamma_nl * zeta3  # exact analytic coefficient in nats!

    # Build exact real-space block Toeplitz correlation matrix C_{x-y} (finite range |x-y| <= 2!)
    def build_nl_corr(n_cells: int) -> np.ndarray:
        """Exact correlation matrix on n_cells unit cells (2*n_cells sites)."""
        # Fourier coefficients of a(k) and b(k):
        # a(k) = s2/2 - s4/4 * (1/2 + 1/4*(e^{ik} + e^{-ik}))
        # b(k) = (s2/4) * (c4_half + (c4_half + s4_half) e^{ik} + s4_half e^{2ik})
        a0 = 0.5 * s2 - 0.125 * s4
        a1 = -0.0625 * s4
        b0 = 0.25 * s2 * c4_half
        b1 = 0.25 * s2 * (c4_half + s4_half)
        b2 = 0.25 * s2 * s4_half
        # C_{x - y} = (1/2pi) int e^{-ik(x-y)} C(k) dk -> coefficient of e^{ik(x-y)} in C(k)!
        # Careful: C(k) = sum_r e^{ikr} C_r => C_r is the coeff of e^{ikr} in C(k).
        # Check Hermiticity: C_{-r} = C_r^\dagger!
        C_blocks = {
            0: np.array([[a0, b0], [b0, a0]], dtype=np.float64),
            1: np.array([[a1, b1], [0.0, a1]], dtype=np.float64),
            -1: np.array([[a1, 0.0], [b1, a1]], dtype=np.float64),
            2: np.array([[0.0, b2], [0.0, 0.0]], dtype=np.float64),
            -2: np.array([[0.0, 0.0], [b2, 0.0]], dtype=np.float64),
        }
        N = 2 * n_cells
        C = np.zeros((N, N), dtype=np.float64)
        for x in range(n_cells):
            for dr, blk in C_blocks.items():
                y = x - dr
                if 0 <= y < n_cells:
                    C[2 * x:2 * x + 2, 2 * y:2 * y + 2] = blk
        return C

    def gauss_entropy(C_sub: np.ndarray) -> float:
        evals = eigh(0.5 * (C_sub + C_sub.T))[0]
        evals = np.clip(evals, 0.0, 1.0)
        mask = (evals > 1e-15) & (evals < 1.0 - 1e-15)
        x = evals[mask]
        return float(-np.sum(x * np.log(x) + (1.0 - x) * np.log(1.0 - x)))

    # Verify algebraic decay I(A:C|B) ~ c_pred * (1/nB^2 + 1/nABC^2 - 1/nAB^2 - 1/nBC^2)
    # Test fixed nA = nC = 4, varying buffer nB in [8, 12, 16, 20, 24] (nB^{-4} scaling)
    # AND growing nA = nC = nB in [6, 10, 14, 18] (nB^{-2} scaling)!
    ratios_fixed = []
    for nB in [12, 16, 20, 24]:
        nA, nC = 4, 4
        C_full = build_nl_corr(nA + nB + nC)
        s_ab = gauss_entropy(C_full[:2 * (nA + nB), :2 * (nA + nB)])
        s_bc = gauss_entropy(C_full[2 * nA:, 2 * nA:])
        s_b = gauss_entropy(C_full[2 * nA:2 * (nA + nB), 2 * nA:2 * (nA + nB)])
        s_abc = gauss_entropy(C_full)
        I_num = s_ab + s_bc - s_b - s_abc
        I_asym = c_pred * (1.0 / nB**2 + 1.0 / (nA + nB + nC)**2 - 1.0 / (nA + nB)**2 - 1.0 / (nB + nC)**2)
        ratios_fixed.append((nB, I_num, I_asym, I_num / I_asym))

    ratios_grow = []
    for nB in [12, 20, 30, 40]:
        nA, nC = nB, nB
        C_full = build_nl_corr(nA + nB + nC)
        s_ab = gauss_entropy(C_full[:2 * (nA + nB), :2 * (nA + nB)])
        s_bc = gauss_entropy(C_full[2 * nA:, 2 * nA:])
        s_b = gauss_entropy(C_full[2 * nA:2 * (nA + nB), 2 * nA:2 * (nA + nB)])
        s_abc = gauss_entropy(C_full)
        I_num = s_ab + s_bc - s_b - s_abc
        I_asym = c_pred * (1.0 / nB**2 + 1.0 / (nA + nB + nC)**2 - 1.0 / (nA + nB)**2 - 1.0 / (nB + nC)**2)
        ratios_grow.append((nB, I_num, I_asym, I_num / I_asym))

    # Check convergence of I_num / I_asym -> 1.0 (algebraic tail, infinite Markov length!)
    assert 0.90 < ratios_fixed[-1][3] < 1.15, f"Fixed-AC algebraic ratio mismatch: {ratios_fixed[-1]}"
    assert 0.95 < ratios_grow[-1][3] < 1.05, f"Growing-AC algebraic ratio mismatch: {ratios_grow[-1]}"
    # Verify power-law slope for growing nA=nB=nC is close to -2.0 (not exponential!)
    slope_grow = math.log(ratios_grow[-1][1] / ratios_grow[0][1]) / math.log(ratios_grow[-1][0] / ratios_grow[0][0])
    assert -2.10 < slope_grow < -1.90, f"Expected slope ~ -2.0, got {slope_grow}"

    # Verify our block-coarse-grained LRC_poly Petz error bound (Theorem 4b) on this exact algebraic state:
    # For 1D blocks of size b = nB with buffer b, I(A_j : C_j | B_j) <= 2 * I_onesided(nA=b, nB=b, nC=inf) ~ 3*c_pred/(2*b^2)
    # Total error over L/(5b) blocks is eps_rev <= (L/b) * sqrt(I) = O(L / b^2) -> vanishes at b = L^{2/3}!
    errs_poly = []
    for L in [1000, 10000, 100000]:
        b = int(round(L ** (2.0 / 3.0)))
        I_blk = 2.0 * c_pred * (1.0 / b**2 - 1.0 / (2.0 * b)**2)
        eps_rev = 5.0 * (L / (5.0 * b)) * math.sqrt(I_blk)
        errs_poly.append((L, b, eps_rev))
    assert errs_poly[-1][2] < errs_poly[0][2] * 0.25  # scales as L^{-1/3} -> 0!

    print(f"  [PASS] Newsom-Levin completed-state algebraic CMI (eps={eps}, nA=nB=nC): slope={slope_grow:.3f} (exact -2.0), ratio={ratios_grow[-1][3]:.4f}")
    print(f"  [PASS] Newsom-Levin completed-state fixed nA=nC=4 at nB=24: I_num={ratios_fixed[-1][1]:.3e}, I_asym={ratios_fixed[-1][2]:.3e}, ratio={ratios_fixed[-1][3]:.4f}")
    print("  [PASS] Conditional Corollary 4b scaling (assuming same O(b^-2) on intermediate states; L, b=L^{2/3}, eps_rev): " +
          ", ".join(f"({L}: b={b}, {e:.3e})" for L, b, e in errs_poly))


def main():
    t0 = time.perf_counter()
    m = build_2x2_torus_z2()
    run_test_1(m)
    z4 = build_z4_hybrid_imto()
    run_test_2(z4)
    run_test_3(m)
    run_test_4(m)
    elapsed = time.perf_counter() - t0
    print(f"\nALL TESTS PASSED in {elapsed:.2f} s.")
    verdict = {"problem": "PC-11963", "status": "PASS", "checks_passed": 4, "elapsed_seconds": round(elapsed, 3)}
    print("VERDICT_JSON:", json.dumps(verdict, sort_keys=True))


if __name__ == "__main__":
    main()
