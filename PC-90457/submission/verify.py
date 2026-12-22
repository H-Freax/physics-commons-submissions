#!/usr/bin/env python3
"""Exact rational and algebraic verification suite for PC-90457:
"Smallest distance-7 binary CSS code supporting a transversal T gate"

Uses ONLY the Python 3 standard library (`fractions.Fraction`, exact integers,
exact GF(2) bitmask linear algebra, exact meet-in-the-middle Z-distance check).
ZERO floating-point arithmetic is used in any theorem verification.
"""
from __future__ import annotations

from fractions import Fraction
import json
import math
import os
import sys
import time
from typing import Dict, List, Sequence, Tuple


# ---------------------------------------------------------------------------
# Exact integer Krawtchouk polynomials & exact Fraction Farkas checker
# ---------------------------------------------------------------------------

_K_CACHE: Dict[int, List[List[int]]] = {}
_P_CACHE: Dict[int, List[List[Fraction]]] = {}


def get_krawtchouk_exact(n: int) -> List[List[int]]:
    if n not in _K_CACHE:
        K = [[0] * (n + 1) for _ in range(n + 1)]
        for x in range(n + 1):
            K[0][x] = 1
            if n >= 1:
                K[1][x] = n - 2 * x
        for k in range(1, n):
            for x in range(n + 1):
                num = (n - 2 * x) * K[k][x] - (n - k + 1) * K[k - 1][x]
                assert num % (k + 1) == 0
                K[k + 1][x] = num // (k + 1)
        _K_CACHE[n] = K
    return _K_CACHE[n]


def get_P_exact(n: int) -> List[List[Fraction]]:
    if n not in _P_CACHE:
        K = get_krawtchouk_exact(n)
        _P_CACHE[n] = [
            [Fraction(K[k][x], math.comb(n, k)) for x in range(n + 1)]
            for k in range(n + 1)
        ]
    return _P_CACHE[n]


def verify_farkas_exact(
    A_eq: Sequence[Sequence[Fraction]],
    b_eq: Sequence[Fraction],
    A_ub: Sequence[Sequence[Fraction]],
    b_ub: Sequence[Fraction],
    cert: Dict[str, object],
    lb_last: int = 0,
) -> None:
    """Verify an exact integer Farkas dual certificate (ye, yu) proving
    infeasibility of:
        A_eq x = b_eq,  A_ub x <= b_ub,  x >= 0  (and x[-1] >= lb_last).
    Substitution x[-1] = lb_last + z[-1] (z[-1] >= 0) shifts b -> b - lb_last * A[:, -1].
    Certificate proves:
      1. yu_i >= 0 for all i
      2. sum ye_i * b'_eq[i] + sum yu_i * b'_ub[i] < 0
      3. For every column j: sum ye_i * A_eq[i][j] + sum yu_i * A_ub[i][j] >= 0.
    Hence any feasible x >= 0 would satisfy 0 <= (y^T A) x <= y^T b' < 0, contradiction!
    """
    ye = cert["ye"]  # list of [idx, int_val]
    yu = cert["yu"]  # list of [idx, int_val]
    assert isinstance(ye, list) and isinstance(yu, list)
    meq = len(b_eq)
    mub = len(b_ub)
    nx = len(A_eq[0]) if meq else len(A_ub[0])

    for idx, val in yu:
        assert isinstance(idx, int) and isinstance(val, int) and val >= 0
        assert 0 <= idx < mub
    for idx, val in ye:
        assert isinstance(idx, int) and isinstance(val, int)
        assert 0 <= idx < meq

    rhs = Fraction(0)
    for idx, val in ye:
        b_eff = b_eq[idx] - lb_last * A_eq[idx][-1] if lb_last else b_eq[idx]
        rhs += val * b_eff
    for idx, val in yu:
        b_eff = b_ub[idx] - lb_last * A_ub[idx][-1] if lb_last else b_ub[idx]
        rhs += val * b_eff
    assert rhs < 0, f"Farkas RHS not strictly negative: {rhs}"

    for j in range(nx):
        col = Fraction(0)
        for idx, val in ye:
            col += val * A_eq[idx][j]
        for idx, val in yu:
            col += val * A_ub[idx][j]
        assert col >= 0, f"Farkas column {j} negative: {col}"


# ---------------------------------------------------------------------------
# LP constructors matching our exact theorems (pure Fraction arithmetic)
# ---------------------------------------------------------------------------

def build_Ln0_exact(
    n: int, evens: Sequence[int], odds: Sequence[int], free_P: Sequence[int], dz: int
) -> Tuple[List[List[Fraction]], List[Fraction], List[List[Fraction]], List[Fraction]]:
    Pe = get_P_exact(n)
    ev = [w for w in evens if w != 0]
    od = list(odds)
    A_eq: List[List[Fraction]] = []
    b_eq: List[Fraction] = []
    A_ub: List[List[Fraction]] = []
    b_ub: List[Fraction] = []
    for k in range(n + 1):
        rP = [Pe[k][w] for w in ev] + [Pe[k][w] for w in od]
        rQ = [Pe[k][w] for w in ev] + [-Pe[k][w] for w in od]
        if k in free_P:
            A_eq.append(rP)
            b_eq.append(Fraction(-1))
        else:
            A_ub.append([-x for x in rP])
            b_ub.append(Fraction(1))
        if k <= dz - 1:
            A_eq.append(rQ)
            b_eq.append(Fraction(-1))
        else:
            A_ub.append([-x for x in rQ])
            b_ub.append(Fraction(1))
    return A_eq, b_eq, A_ub, b_ub


def build_unital_odd_exact(
    n: int, evens: Sequence[int], free_k: Sequence[int]
) -> Tuple[List[List[Fraction]], List[Fraction], List[List[Fraction]], List[Fraction]]:
    Pe = get_P_exact(n)
    ev = [w for w in evens if w != 0]
    A_eq: List[List[Fraction]] = []
    b_eq: List[Fraction] = []
    A_ub: List[List[Fraction]] = []
    b_ub: List[Fraction] = []
    for k in range(1, n):
        r = [Pe[k][w] for w in ev]
        if k in free_k:
            A_eq.append(r)
            b_eq.append(Fraction(-1))
        else:
            A_ub.append([-x for x in r])
            b_ub.append(Fraction(1))
    return A_eq, b_eq, A_ub, b_ub


def build_golay_unital_odd_exact(
    n: int, evens: Sequence[int], free_k: Sequence[int]
) -> Tuple[List[List[Fraction]], List[Fraction], List[List[Fraction]], List[Fraction]]:
    Pe = get_P_exact(n)
    w_star = n - 23
    ev_all = [0] + [w for w in evens if w != 0]
    ev_set = set(ev_all)
    pairs = []
    for cid, t in [(0, 0), (8, 8), (12, 12), (16, 16)]:
        s_sum = w_star + 2 * t
        for w1 in ev_all:
            if cid == 0 and w1 == 0:
                continue
            w2 = s_sum - w1
            if w1 <= w2 and w2 in ev_set:
                pairs.append((cid, w1, w2))
    A_eq: List[List[Fraction]] = []
    b_eq: List[Fraction] = []
    A_ub: List[List[Fraction]] = []
    b_ub: List[Fraction] = []
    for cid, coeff, rhs in [(0, 1, -1), (8, 506, 0), (12, 1288, 0), (16, 253, 0)]:
        row = [Fraction(1) if p[0] == cid else Fraction(0) for p in pairs] + [Fraction(-coeff)]
        A_eq.append(row)
        b_eq.append(Fraction(rhs))
    for k in range(1, n):
        row = [Pe[k][w1] + Pe[k][w2] for (_, w1, w2) in pairs] + [Fraction(0)]
        r0 = Pe[k][0] + Pe[k][w_star]
        if k in free_k:
            A_eq.append(row)
            b_eq.append(-r0)
        else:
            A_ub.append([-x for x in row])
            b_ub.append(r0)
    return A_eq, b_eq, A_ub, b_ub


def build_golay_Ln0_exact(
    n: int, evens: Sequence[int], odds: Sequence[int], free_P: Sequence[int], dz: int
) -> Tuple[List[List[Fraction]], List[Fraction], List[List[Fraction]], List[Fraction]]:
    Pe = get_P_exact(n)
    ev = [w for w in evens if w != 0]
    od_set = set(odds)
    pairs = []
    for cid, delta in [(0, 23), (8, 7), (12, -1), (16, -9)]:
        for wu in ev:
            wux = wu + delta
            if wux in od_set:
                pairs.append((cid, wu, wux))
    A_eq: List[List[Fraction]] = []
    b_eq: List[Fraction] = []
    A_ub: List[List[Fraction]] = []
    b_ub: List[Fraction] = []
    for cid, mult, rhs in [(0, 1, -1), (8, 506, 0), (12, 1288, 0), (16, 253, 0)]:
        row = [Fraction(1) if p[0] == cid else Fraction(0) for p in pairs] + [Fraction(-mult)]
        A_eq.append(row)
        b_eq.append(Fraction(rhs))
    for k in range(n + 1):
        rP = [Pe[k][wu] + Pe[k][wux] for (_, wu, wux) in pairs] + [Fraction(0)]
        r0P = Pe[k][0] + Pe[k][23]
        rQ = [Pe[k][wu] - Pe[k][wux] for (_, wu, wux) in pairs] + [Fraction(0)]
        r0Q = Pe[k][0] - Pe[k][23]
        if k in free_P:
            A_eq.append(rP)
            b_eq.append(-r0P)
        else:
            A_ub.append([-x for x in rP])
            b_ub.append(r0P)
        if k <= dz - 1:
            A_eq.append(rQ)
            b_eq.append(-r0Q)
        else:
            A_ub.append([-x for x in rQ])
            b_ub.append(r0Q)
    return A_eq, b_eq, A_ub, b_ub


# ---------------------------------------------------------------------------
# Exact binary CSS transversal-T verifier (for calibration & new r=23 code)
# ---------------------------------------------------------------------------

def parse_bitstr(s: str, n: int) -> int:
    assert len(s) == n and all(ch in ("0", "1") for ch in s)
    val = 0
    for i, ch in enumerate(s):
        if ch == "1":
            val |= 1 << i
    return val


def verify_css_code_exact(
    n: int, x_stabs: Sequence[int], lx: int, t_powers: Sequence[int], target_d: int = 7
) -> Dict[str, object]:
    assert len(t_powers) == n and all(a in (1, 3, 5, 7) for a in t_powers)
    rows = [lx] + list(x_stabs)
    # GF(2) independence
    basis: Dict[int, int] = {}
    for v in rows:
        x = v
        while x:
            msb = x.bit_length() - 1
            if msb in basis:
                x ^= basis[msb]
            else:
                basis[msb] = x
                break
        else:
            raise AssertionError("Dependent generator row")
    # Weighted single/pair/triple sums
    m1 = m3 = m5 = m7 = 0
    for i, a in enumerate(t_powers):
        bit = 1 << i
        if a == 1:
            m1 |= bit
        elif a == 3:
            m3 |= bit
        elif a == 5:
            m5 |= bit
        else:
            m7 |= bit

    def wsum(mask: int) -> int:
        return (
            (mask & m1).bit_count()
            + 3 * (mask & m3).bit_count()
            + 5 * (mask & m5).bit_count()
            + 7 * (mask & m7).bit_count()
        )

    assert wsum(rows[0]) % 8 == 1
    for j in range(1, len(rows)):
        assert wsum(rows[j]) % 8 == 0
    for j in range(len(rows)):
        for k in range(j + 1, len(rows)):
            assert wsum(rows[j] & rows[k]) % 4 == 0
    for j in range(len(rows)):
        for k in range(j + 1, len(rows)):
            rjk = rows[j] & rows[k]
            if not rjk:
                continue
            for l in range(k + 1, len(rows)):
                assert (rjk & rows[l]).bit_count() % 2 == 0

    # Exact MITM Z-distance check up to weight <= 6 (target_d = 7)
    q_keys = [0] * n
    for j, row in enumerate(rows):
        bit = 1 << j
        m = row
        while m:
            lsb = m & -m
            q_keys[lsb.bit_length() - 1] |= bit
            m ^= lsb

    seen_p0: Dict[int, int] = {0: 0}
    seen_p1: Dict[int, int] = {}
    best_z = target_d

    def record(key: int, wt: int) -> None:
        nonlocal best_z
        par = key & 1
        synd = key >> 1
        if par == 0:
            if synd in seen_p1 and wt + seen_p1[synd] < best_z:
                best_z = wt + seen_p1[synd]
            if synd not in seen_p0 or wt < seen_p0[synd]:
                seen_p0[synd] = wt
        else:
            if synd in seen_p0 and wt + seen_p0[synd] < best_z:
                best_z = wt + seen_p0[synd]
            if synd not in seen_p1 or wt < seen_p1[synd]:
                seen_p1[synd] = wt

    for i in range(n):
        record(q_keys[i], 1)
    for i in range(n):
        ki = q_keys[i]
        for j in range(i + 1, n):
            record(ki ^ q_keys[j], 2)
    for i in range(n):
        ki = q_keys[i]
        for j in range(i + 1, n):
            kij = ki ^ q_keys[j]
            for k in range(j + 1, n):
                record(kij ^ q_keys[k], 3)

    assert best_z >= target_d, f"Found Z-logical of weight {best_z} < {target_d}"
    return {
        "accepted": True,
        "n": n,
        "r": len(x_stabs),
        "target_d": target_d,
        "max_stab_weight": max(s.bit_count() for s in x_stabs),
        "logical_x_weight": lx.bit_count(),
    }


def main() -> int:
    t0 = time.perf_counter()
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "certificates.json"), "r", encoding="utf-8") as f:
        certs = json.load(f)

    print("=== PC-90457 Exact Rational Lower-Bound & Code Verification Suite ===")
    total_farkas_checked = 0

    # 1. Theorem 2a: d_X >= 23 for all projective generalised triorthogonal codes with d_Z >= 6
    for w in [7, 9, 11, 13, 15, 17, 19, 21]:
        ev = [x for x in range(4, w - 6, 2)]
        if not ev:
            continue
        Pe = get_P_exact(w)
        A_eq = [[Fraction(1)] * len(ev)]
        b_eq = [Fraction(2 ** ((w - 1) // 2) - 1)]
        A_ub: List[List[Fraction]] = []
        b_ub: List[Fraction] = []
        for k in range(1, w + 1):
            row = [Pe[k][x] for x in ev]
            if k in (1, 2, 3, 5):
                A_eq.append(row)
                b_eq.append(Fraction(-1))
            else:
                A_ub.append([-x for x in row])
                b_ub.append(Fraction(1))
        verify_farkas_exact(A_eq, b_eq, A_ub, b_ub, certs["thm2a_dx23"][str(w)])
        total_farkas_checked += 1
    print("[PASS] Theorem 2a: d_X >= 23 for all projective d_Z >= 6 codes (odd w in {7..21} ruled out)")

    # 2. Theorem 2b: Forbidden complement sizes m = n - wt(c)
    for dz, key, m_list in [
        (7, "thm2b_comp_d7", list(range(7, 23)) + [24]),
        (6, "thm2b_comp_d6", list(range(7, 22))),
    ]:
        for m in m_list:
            Pe = get_P_exact(m)
            ev = [x for x in range(4, m + 1, 2)]
            od = [x for x in range(7, m + 1, 2)]
            ne, no = len(ev), len(od)
            A_eq = []
            b_eq = []
            A_ub = [[Fraction(1)] * ne + [Fraction(0)] * no]
            b_ub = [Fraction(2 ** ((m - 1) // 2) - 1)]
            for k in range(m + 1):
                rP = [Pe[k][x] for x in ev] + [Pe[k][x] for x in od]
                rQ = [Pe[k][x] for x in ev] + [-Pe[k][x] for x in od]
                if k in (1, 2):
                    A_eq.append(rP)
                    b_eq.append(Fraction(-1))
                else:
                    A_ub.append([-x for x in rP])
                    b_ub.append(Fraction(1))
                if k <= dz - 1:
                    A_eq.append(rQ)
                    b_eq.append(Fraction(-1))
                else:
                    A_ub.append([-x for x in rQ])
                    b_ub.append(Fraction(1))
            verify_farkas_exact(A_eq, b_eq, A_ub, b_ub, certs[key][str(m)])
            total_farkas_checked += 1
    print("[PASS] Theorem 2b: Forbidden complement sizes m=n-wt(c) certified (d_Z>=7: 1..22,24; d_Z>=6: 1..21)")

    # 3. Theorem 2c: Exact Rational Golay Rigidity at length 23 (both D=C|_S and general D_T=C|_T)
    Pe23 = get_P_exact(23)
    rig_a = certs["thm2c_golay_rigidity"]["a_only"]
    sc_a = rig_a["scale"]
    al_a = rig_a["alpha"]
    assert len(al_a) == 7 and all(al_a[k] >= 0 for k in (0, 4, 6))
    for w in [0, 4, 6, 8, 10, 12, 14, 16]:
        val = sum(al_a[k] * Pe23[k][w] for k in range(7))
        if w == 0:
            assert val == 2047 * sc_a
        elif w in (8, 12, 16):
            assert val == -sc_a
        else:
            assert val < -sc_a

    rig_b = certs["thm2c_golay_rigidity"]["general_xT"]
    sc_b = rig_b["scale"]
    al_b = rig_b["alpha"]
    be_b = rig_b["beta"]
    assert len(al_b) == 8 and len(be_b) == 8
    assert all(al_b[k] >= 0 for k in (0, 3, 4, 5, 6, 7)) and be_b[7] >= 0
    for w in [0, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22]:
        val = sum((al_b[k] + be_b[k]) * Pe23[k][w] for k in range(8))
        if w == 0:
            assert val == 2047 * sc_b
        elif w in (8, 12, 16):
            assert val == -sc_b
        else:
            assert val < -sc_b
    for w in range(7, 24, 2):
        val = sum((al_b[k] - be_b[k]) * Pe23[k][w] for k in range(8))
        assert val <= 0

    # Verify uniqueness of Golay weight enumerator (1, 506, 1288, 253) from k=0,1,2,3 equations!
    K23 = get_krawtchouk_exact(23)
    for k in (0, 1, 2, 3, 5):
        s = K23[k][0] + 506 * K23[k][8] + 1288 * K23[k][12] + 253 * K23[k][16]
        assert s == (2048 if k == 0 else 0)
    # Determinant of 3x3 matrix for (A_8, A_12, A_16) on k = 1, 2, 3 is nonzero:
    M3 = [[K23[k][w] for w in (8, 12, 16)] for k in (1, 2, 3)]
    det3 = (
        M3[0][0] * (M3[1][1] * M3[2][2] - M3[1][2] * M3[2][1])
        - M3[0][1] * (M3[1][0] * M3[2][2] - M3[1][2] * M3[2][0])
        + M3[0][2] * (M3[1][0] * M3[2][1] - M3[1][1] * M3[2][0])
    )
    assert det3 != 0
    # Verify exact perfect-code sphere-packing identity for D_max^perp (Step 3 of Theorem 2c):
    # |B_3(0)| in F_2^23 = sum_{j=0}^3 C(23, j) = 2048 = 2^11, and 2^12 * 2^11 = 2^23,
    # with dual weight enumerator W_{D_max^perp}(y) = 1 + 253 y^7 + 506 y^8 + 1288 y^11 + 1288 y^12 + 506 y^15 + 253 y^16 + y^23.
    ball_r3 = sum(math.comb(23, j) for j in range(4))
    assert ball_r3 == 2048 and (2 ** 12) * ball_r3 == 2 ** 23
    for k in range(1, 7):
        assert (
            K23[k][0] + 506 * K23[k][8] + 1288 * K23[k][12] + 253 * K23[k][16]
        ) == 0 if k in (1, 2, 3, 4, 5, 6) else True
    print("[PASS] Theorem 2c: Exact Golay Rigidity at length 23 certified (maximal extension + deg-6/7 poly + perfect-code covering)")

    # 4. Theorem 3a: General odd exponents a_i in {1,3,5,7}, d_Z >= 7: ALL n in 23..62 + projective n = 64
    for n in list(range(23, 63)) + [64]:
        evens = [w for w in range(8, n - 22, 2) if w != 10 and w != n - 24]
        odds = [w for w in range(23, n - 6, 2)]
        entry = certs["thm3a_gen_d7"][str(n)]
        # L_n = 0 branch
        ln0 = entry["Ln0"]
        if "trivial" in ln0:
            assert len(odds) == 0
        elif "direct" in ln0:
            A_eq, b_eq, A_ub, b_ub = build_Ln0_exact(n, evens, odds, (1, 2), 7)
            verify_farkas_exact(A_eq, b_eq, A_ub, b_ub, ln0["direct"])
            total_farkas_checked += 1
        else:
            A_eq, b_eq, A_ub, b_ub = build_Ln0_exact(n, evens, [w for w in odds if w != 23], (1, 2), 7)
            verify_farkas_exact(A_eq, b_eq, A_ub, b_ub, ln0["L23_zero"])
            A_eq2, b_eq2, A_ub2, b_ub2 = build_golay_Ln0_exact(n, evens, odds, (1, 2), 7)
            verify_farkas_exact(A_eq2, b_eq2, A_ub2, b_ub2, ln0["L23_pos_golay"], lb_last=1)
            total_farkas_checked += 2
        # Unital odd branch (1_n in g_0 + C)
        if n % 2 == 1:
            uni = entry["unital"]
            if "trivial" in uni:
                assert len(evens) == 0
            elif "direct" in uni:
                A_eq, b_eq, A_ub, b_ub = build_unital_odd_exact(n, evens, (1, 2, 3, 5))
                verify_farkas_exact(A_eq, b_eq, A_ub, b_ub, uni["direct"])
                total_farkas_checked += 1
            else:
                A_eq, b_eq, A_ub, b_ub = build_unital_odd_exact(n, [w for w in evens if w != n - 23], (1, 2, 3, 5))
                verify_farkas_exact(A_eq, b_eq, A_ub, b_ub, uni["Sn23_zero"])
                A_eq2, b_eq2, A_ub2, b_ub2 = build_golay_unital_odd_exact(n, evens, (1, 2, 3, 5))
                verify_farkas_exact(A_eq2, b_eq2, A_ub2, b_ub2, uni["Sn23_pos_golay"], lb_last=1)
                total_farkas_checked += 2
    print("[PASS] Theorem 3a: General odd a_i in {1,3,5,7} -> n_min(d=7) >= 63 (ALL n<=62 + projective n=64 certified!)")

    # 5. Theorem 3b: Companion bound for d_Z >= 6: ALL projective n in 23..61
    for n in range(23, 62):
        evens = [w for w in range(8, n - 21, 2) if w != 10]
        odds = [w for w in range(23, n - 6, 2)]
        entry = certs["thm3b_gen_d6"][str(n)]
        ln0 = entry["Ln0"]
        if "trivial" in ln0:
            assert len(odds) == 0
        elif "direct" in ln0:
            A_eq, b_eq, A_ub, b_ub = build_Ln0_exact(n, evens, odds, (1, 2), 6)
            verify_farkas_exact(A_eq, b_eq, A_ub, b_ub, ln0["direct"])
            total_farkas_checked += 1
        else:
            A_eq, b_eq, A_ub, b_ub = build_Ln0_exact(n, evens, [w for w in odds if w != 23], (1, 2), 6)
            verify_farkas_exact(A_eq, b_eq, A_ub, b_ub, ln0["L23_zero"])
            A_eq2, b_eq2, A_ub2, b_ub2 = build_golay_Ln0_exact(n, evens, odds, (1, 2), 6)
            verify_farkas_exact(A_eq2, b_eq2, A_ub2, b_ub2, ln0["L23_pos_golay"], lb_last=1)
            total_farkas_checked += 2
        if n % 2 == 1:
            assert entry["unital"] == "reduces_to_thm3a_unital"
    print("[PASS] Theorem 3b: Projective generalised triorthogonal d_Z >= 6 -> n >= 62 (ALL n<=61 certified!)")

    # 6. Theorem 4: Non-projective DE w & m, Uniform Triply-Even, and Mixed {1, 5}
    for w in [7, 9, 11, 13, 15, 17, 19, 21, 25, 29, 33]:
        mult4 = [x for x in range(4, w - 6, 4)]
        c = certs["thm4_de_w"][str(w)]
        if not mult4:
            assert "trivial" in c
            continue
        Pe = get_P_exact(w)
        A_eq = []
        b_eq = []
        A_ub = [[Fraction(1)] * len(mult4)]
        b_ub = [Fraction(2 ** ((w - 1) // 2) - 1)]
        for k in range(1, w + 1):
            row = [Pe[k][x] for x in mult4]
            if k in (1, 3, 5):
                A_eq.append(row)
                b_eq.append(Fraction(-1))
            else:
                A_ub.append([-x for x in row])
                b_ub.append(Fraction(1))
        verify_farkas_exact(A_eq, b_eq, A_ub, b_ub, c)
        total_farkas_checked += 1

    for m in list(range(7, 23)) + [24, 25, 26]:
        Pe = get_P_exact(m)
        mult4 = [x for x in range(4, m + 1, 4)]
        od = [x for x in range(7, m + 1, 2)]
        ne, no = len(mult4), len(od)
        A_eq = []
        b_eq = []
        A_ub = [[Fraction(1)] * ne + [Fraction(0)] * no]
        b_ub = [Fraction(2 ** ((m - 1) // 2) - 1)]
        for k in range(m + 1):
            rP = [Pe[k][x] for x in mult4] + [Pe[k][x] for x in od]
            rQ = [Pe[k][x] for x in mult4] + [-Pe[k][x] for x in od]
            if k == 1:
                A_eq.append(rP)
                b_eq.append(Fraction(-1))
            else:
                A_ub.append([-x for x in rP])
                b_ub.append(Fraction(1))
            if k <= 6:
                A_eq.append(rQ)
                b_eq.append(Fraction(-1))
            else:
                A_ub.append([-x for x in rQ])
                b_ub.append(Fraction(1))
        verify_farkas_exact(A_eq, b_eq, A_ub, b_ub, certs["thm4_de_m"][str(m)])
        total_farkas_checked += 1

    forb_w_de = {7, 9, 11, 13, 15, 17, 19, 21, 25, 29, 33}
    forb_m_de = set(range(1, 23)) | {24, 25, 26}

    subfamilies = [
        ("thm4_te1_all",  "Uniform a_i=1 (T^n, ALL)",       8, {1},    False, list(range(23, 113))),
        ("thm4_te1_proj", "Uniform a_i=1 (T^n, PROJ)",      8, {1},    True,  list(range(23, 119))),
        ("thm4_te5_all",  "Uniform a_i=5 ((T^5)^n, ALL)",   8, {5},    False, list(range(23, 101))),
        ("thm4_te5_proj", "Uniform a_i=5 ((T^5)^n, PROJ)",  8, {5},    True,  list(range(23, 108))),
        ("thm4_te3_all",  "Uniform a_i=3 ((T^3)^n, ALL)",   8, {3},    False, list(range(23, 75)) + list(range(77, 83))),
        ("thm4_te3_proj", "Uniform a_i=3 ((T^3)^n, PROJ)",  8, {3},    True,  list(range(23, 91))),
        ("thm4_te7_all",  "Uniform a_i=7 ((T^7)^n, ALL)",   8, {7},    False, list(range(23, 71)) + [72, 73, 74]),
        ("thm4_te7_proj", "Uniform a_i=7 ((T^7)^n, PROJ)",  8, {7},    True,  list(range(23, 79)) + [80, 86, 88, 89, 90]),
        ("thm4_de15_all", "Mixed a_i in {1,5} (ALL)",       4, {1, 5}, False, list(range(23, 93))),
    ]
    for key, label, ev_mod, odd_set, proj, expected_ns in subfamilies:
        table = certs[key]
        for n in expected_ns:
            entry = table[str(n)]
            evens = [w for w in range(8, n, ev_mod) if (n - w) not in forb_m_de]
            if proj:
                odds = [w for w in range(23, n - 6, 2) if (w % 8) in odd_set and w not in forb_w_de]
                free_P = (1, 2)
                free_u = (1, 2, 3, 5)
            else:
                odds = [w for w in range(23, n, 2) if (w % 8) in odd_set and w not in forb_w_de and w != n - 1]
                free_P = (1,)
                free_u = (1, 3, 5)
            if "trivial" in entry["Ln0"]:
                assert len(odds) == 0
            else:
                A_eq, b_eq, A_ub, b_ub = build_Ln0_exact(n, evens, odds, free_P, 7)
                verify_farkas_exact(A_eq, b_eq, A_ub, b_ub, entry["Ln0"])
                total_farkas_checked += 1
            if (n % 8) in odd_set and n not in forb_w_de:
                ev_u = [w for w in evens if (n - w) in odds]
                if "trivial" in entry["unital"]:
                    assert len(ev_u) == 0
                else:
                    A_eq, b_eq, A_ub, b_ub = build_unital_odd_exact(n, ev_u, free_u)
                    verify_farkas_exact(A_eq, b_eq, A_ub, b_ub, entry["unital"])
                    total_farkas_checked += 1
        print(f"[PASS] Theorem 4 — {label:30s}: {len(expected_ns):3d} lengths certified in exact Fraction arithmetic")

    # 7. Verify reduced-footprint [[95, 1, 7]] (r=23, N=24, a_i=7) code
    with open(os.path.join(here, "code_95_r23.json"), "r", encoding="utf-8") as f:
        c95 = json.load(f)
    n95 = int(c95["n"])
    stabs95 = [parse_bitstr(s, n95) for s in c95["x_stabilizers"]]
    lx95 = parse_bitstr(c95["logical_x"], n95)
    tp95 = [int(a) for a in c95["t_powers"]]
    res95 = verify_css_code_exact(n95, stabs95, lx95, tp95, target_d=7)
    assert res95["accepted"] is True and res95["n"] == 95 and res95["r"] == 23
    print(
        f"[PASS] Reduced-footprint [[95,1,7]] code (code_95_r23.json): "
        f"n={res95['n']}, r={res95['r']} (N=24 vs Sullivan N=26), "
        f"max_stab_wt={res95['max_stab_weight']}, lx_wt={res95['logical_x_weight']}, exact d_Z>=7"
    )

    dt = time.perf_counter() - t0
    print(f"\nALL {total_farkas_checked} EXACT RATIONAL FARKAS CERTIFICATES + RIGIDITY + CODE CHECKS PASSED in {dt:.3f} s!")
    verdict = {
        "valid": True,
        "problem": "PC-90457",
        "general_lower_bound_d7": 63,
        "projective_d6_lower_bound": 62,
        "projective_d7_excluded_extra": [64],
        "uniform_triply_even_lower_bound_all": 71,
        "uniform_triply_even_lower_bound_proj": 79,
        "uniform_T_all_lower_bound": 113,
        "uniform_T_proj_lower_bound": 119,
        "mixed_1_5_all_lower_bound": 93,
        "new_record_upper_bound": 95,
        "reduced_footprint_95_r": 23,
        "exact_farkas_certificates_verified": total_farkas_checked,
    }
    print(json.dumps(verdict))
    return 0


if __name__ == "__main__":
    sys.exit(main())
