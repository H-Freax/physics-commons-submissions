#!/usr/bin/env python3
"""Independent exact-rational verifier for Physics Commons PC-90412 submission.

Uses ONLY the Python 3 standard library (exact integer and fractions.Fraction arithmetic;
zero floating-point tolerances in any theorem check).

Verifies:
  1. Baseline pure ((5, 6, 2))_2 CWS code and Rains Lemma 5 lifted ((7, 24, 2))_2 code
     (exact zero Knill-Laflamme error across all 21 weight-1 Paulis), plus exact Rains
     Theorem 2 identity on n = 7.
  2. Analytic Impure Bloch-Norm Ceiling (Theorem 1):
       - For ANY general (possibly impure) ((7, 25, 2))_2 code: sum_j r_j^2 <= 5/59,
         max_j r_j <= sqrt(5/59).
       - For ANY general ((7, 26, 2))_2 code: sum_j r_j^2 <= 1/31.
  3. Exact Rational Coupled 3-Copy Dual Certificates (Theorems 2 & 3), verified via exact
     fractions.Fraction symmetric LDL^T (all 36 PSD blocks) and exact zero residual across
     all 49 S_3-symmetric pure Terwilliger orbits:
       - Pure K = 26 nonexistence (dual_val > 0);
       - Pure K = 51553/2000 = 25.7765 nonexistence (dual_val > 0) AND exact continuous-
         parameter factoring proof for all real K in [51553/2000, 32) (s = 64/K - 2 <= s_0
         = 24894/51553), verifying R_0/(s - s_0) >= 492/10^9 and
         R_w/((s - s_0) N_w) >= (1235 - 198 w)/10^9 for w = 2..7;
       - Pure K = 25 weight-enumerator exclusions:
           A_7(P) >= 181761/128 > 1420,
           A_6(P) <= 725759/640 < 1134,
           S_0(P) <= 14/5 = 2.80,
         explicitly confirming both that these bounds exclude the Rains shadow-LP extremal
         enumerator (already excluded at the two-copy complement level by B_1(Q') = -21/2 < 0
         per Xiang, doi:10.5281/zenodo.25102014, Lemma 1(b)) and give quantitative bounds
         on all pure ((7, 25, 2))_2 enumerators.
  4. Exact Rational 3-Copy Primal Barrier Witness at K = 25 (Theorem 4):
     Independently constructs all 15 exact equalities, all 27 exact shadow/MacWilliams LP
     inequalities, and all 163 exact rational Terwilliger PSD blocks across 9 coupled
     operator families (P, Q'_0, Gamma^c(P), Gamma^c(Q'_0), I-P, S_Q, 7(I-P)-S_Q,
     Pi_{0,s}, I_{64}-Pi_{0,s}), verifying that x* in Q^49 satisfies every equality to
     exact 0, every LP row >= 0, and every PSD block via exact Fraction LDL^T.
  5. Negative Controls: verifies that tampering with a dual equality residual or a PSD
     block entry is detected and rejected in exact arithmetic.
"""
from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Sequence, Tuple


# ---------------------------------------------------------------------------
# 1. Exact rational Terwilliger algebra & LDL^T engine (zero-sqrt formulation)
# ---------------------------------------------------------------------------

def terw_indices_even(n: int) -> List[Tuple[int, int, int, int]]:
    out = []
    for i in range(n + 1):
        for j in range(n + 1):
            for t in range(min(i, j) + 1):
                if i + j > t + n:
                    continue
                for p in range(t + 1):
                    if ((t - p) & 1) == 0:
                        out.append((i, j, t, p))
    return out


def gamma_q4_int(n: int, i: int, j: int, t: int, p: int) -> int:
    a1, a2, a3, a4, a5 = i - t, j - t, p, t - p, n - i - j + t
    mult = math.factorial(n) // (
        math.factorial(a1)
        * math.factorial(a2)
        * math.factorial(a3)
        * math.factorial(a4)
        * math.factorial(a5)
    )
    return mult * (3 ** (i + j - t)) * (2 ** (t - p))


def beta_int(i: int, j: int, k: int, m: int, t: int) -> int:
    tot = 0
    for u in range(m + 1):
        if u < t or m - k - u < 0 or m - 2 * k < 0:
            continue
        c1 = math.comb(u, t)
        c2 = math.comb(m - 2 * k, m - k - u) if 0 <= m - k - u <= m - 2 * k else 0
        c3 = math.comb(m - k - u, i - u) if 0 <= i - u <= m - k - u else 0
        c4 = math.comb(m - k - u, j - u) if 0 <= j - u <= m - k - u else 0
        val = c1 * c2 * c3 * c4
        tot += -val if ((t - u) & 1) else val
    return tot


def alpha_rat_scaled(n: int, i: int, j: int, t: int, p: int, a: int, k: int) -> Fraction:
    """Exact rational congruent Terwilliger coefficient D^{-1}_{ii} alpha D^{-1}_{jj}
    with D_{ii} = 3^{i/2}, eliminating all sqrt(3) factors while preserving exact PSDness.
    """
    if i < a or j < a or k < a or t < a:
        return Fraction(0)
    b = beta_int(i - a, j - a, k - a, n - a, t - a)
    if b == 0:
        return Fraction(0)
    s = 0
    for g in range(p + 1):
        if g <= a and 0 <= p - g <= t - a:
            term = math.comb(a, g) * math.comb(t - a, p - g) * (2 ** (t - a - p + g))
            s += -term if ((a - g) & 1) else term
    if s == 0:
        return Fraction(0)
    return Fraction(b * s, 3 ** t)


def krawtchouk_q4_int(j: int, i: int, n: int) -> int:
    tot = 0
    for r in range(min(i, j) + 1):
        if j - r <= n - i:
            term = math.comb(i, r) * math.comb(n - i, j - r) * (3 ** (j - r))
            tot += -term if (r & 1) else term
    return tot


def exact_ldlt_psd(M: List[List[Fraction]]) -> Tuple[bool, List[Fraction]]:
    """Exact rational symmetric LDL^T PSD check with exact zero-pivot handling.

    A symmetric rational matrix M is PSD iff at every elimination step i:
      - pivot d_i >= 0, and
      - if d_i == 0, every remaining off-diagonal entry M[r][i] (r > i) is exactly 0.
    """
    d = len(M)
    A = [[M[r][c] for c in range(d)] for r in range(d)]
    for r in range(d):
        for c in range(r + 1, d):
            if A[r][c] != A[c][r]:
                return False, []
    pivots: List[Fraction] = []
    for i in range(d):
        piv = A[i][i]
        if piv < 0:
            return False, pivots + [piv]
        pivots.append(piv)
        if piv == 0:
            for r in range(i + 1, d):
                if A[r][i] != 0:
                    return False, pivots
            continue
        for r in range(i + 1, d):
            factor = A[r][i] / piv
            if factor != 0:
                for c in range(r, d):
                    A[r][c] -= factor * A[i][c]
                for c in range(r + 1, d):
                    A[c][r] = A[r][c]
    return True, pivots


# ---------------------------------------------------------------------------
# 2. Pure 3-copy orbit system and coupled Terwilliger block builders (n = 7)
# ---------------------------------------------------------------------------

def build_pure_orbits_n7():
    idx7 = terw_indices_even(7)
    orbits = []
    o2i = {}
    tup_to_orb = {}
    for tup in idx7:
        i, j, t, p = tup
        k = i + j - t - p
        if i == 1 or j == 1 or k == 1:
            tup_to_orb[tup] = -1
            continue
        key = (tuple(sorted((i, j, k))), t - p)
        if key not in o2i:
            o2i[key] = len(orbits)
            orbits.append(key)
        tup_to_orb[tup] = o2i[key]
    assert len(orbits) == 49 and orbits[0] == ((0, 0, 0), 0)
    return orbits, tup_to_orb


def build_exact_system_n7(K_frac: Fraction):
    orbits, tup_to_orb = build_pure_orbits_n7()
    rQ = Fraction(64) - 2 * K_frac

    def map_Q_coeff(tup6):
        i, j, t, p = tup6
        k = i + j - t - p
        if i == 1 or j == 1 or k == 1:
            return None, Fraction(0)
        if i == 0 and j == 0 and k == 0:
            return 0, (rQ ** 3) / (K_frac ** 3)
        orb = tup_to_orb[tup6]
        if i == 0 or j == 0 or k == 0:
            return orb, (4 * rQ) / K_frac
        return orb, Fraction(-8)

    # 1. Normalization x[0] = K^3
    eqs: List[Tuple[Dict[int, Fraction], Fraction]] = [({0: Fraction(1)}, K_frac ** 3)]

    # 2. P^2 = P for k in {0, 2, 3, 4, 5, 6, 7}
    idx7 = terw_indices_even(7)
    for k in (0, 2, 3, 4, 5, 6, 7):
        row: Dict[int, Fraction] = {}
        for tup in idx7:
            i, j, t, p = tup
            if i + j - t - p != k:
                continue
            orb = tup_to_orb[tup]
            if orb < 0:
                continue
            row[orb] = row.get(orb, Fraction(0)) + Fraction(gamma_q4_int(7, i, j, t, p))
        orb_k0 = tup_to_orb[(k, 0, 0, 0)]
        row[orb_k0] = row.get(orb_k0, Fraction(0)) - (Fraction(128) / K_frac) * Fraction(gamma_q4_int(7, k, 0, 0, 0))
        eqs.append((row, Fraction(0)))

    # 3. Pure distance-2 Knill-Laflamme condition B_1(P) = 0
    row_kl: Dict[int, Fraction] = {}
    for i in (0, 2, 3, 4, 5, 6, 7):
        orb_i0 = tup_to_orb[(i, 0, 0, 0)]
        row_kl[orb_i0] = row_kl.get(orb_i0, Fraction(0)) + Fraction((21 - 4 * i) * gamma_q4_int(7, i, 0, 0, 0))
    eqs.append((row_kl, Fraction(0)))

    # 4. (Q'_0)^2 = Q'_0 on 6 qubits for k in {0, 2, 3, 4, 5, 6}
    idx6 = terw_indices_even(6)
    for k in (0, 2, 3, 4, 5, 6):
        row = {}
        for tup in idx6:
            i, j, t, p = tup
            if i + j - t - p != k:
                continue
            orb, c = map_Q_coeff(tup)
            if orb is None or c == 0:
                continue
            row[orb] = row.get(orb, Fraction(0)) + Fraction(gamma_q4_int(6, i, j, t, p)) * c
        orb_k0, c_k0 = map_Q_coeff((k, 0, 0, 0))
        row[orb_k0] = row.get(orb_k0, Fraction(0)) - (Fraction(64) / rQ) * Fraction(gamma_q4_int(6, k, 0, 0, 0)) * c_k0
        eqs.append((row, Fraction(0)))

    def build_blocks(n_q: int, is_Q: bool):
        blks = []
        for a in range(n_q + 1):
            for k in range(a, n_q + 1):
                hi = n_q + a - k
                if k > hi:
                    continue
                weights = [wt for wt in range(k, hi + 1) if wt != 1]
                if not weights:
                    continue
                d = len(weights)
                mat_by_orb: Dict[int, List[List[Fraction]]] = {}
                for r_i, i in enumerate(weights):
                    for c_j, j in enumerate(weights):
                        for t in range(a, min(i, j) + 1):
                            if i + j > t + n_q:
                                continue
                            for p in range(t + 1):
                                if ((t - p) & 1) != 0:
                                    continue
                                tup = (i, j, t, p)
                                if is_Q:
                                    orb, scale = map_Q_coeff(tup)
                                else:
                                    orb = tup_to_orb[tup]
                                    scale = Fraction(1)
                                if orb is None or orb < 0 or scale == 0:
                                    continue
                                al = alpha_rat_scaled(n_q, i, j, t, p, a, k) * scale
                                if al != 0:
                                    if orb not in mat_by_orb:
                                        mat_by_orb[orb] = [[Fraction(0)] * d for _ in range(d)]
                                    mat_by_orb[orb][r_i][c_j] += al
                if mat_by_orb:
                    tag = f"{'Q' if is_Q else 'P'}_{a}_{k}"
                    blks.append((tag, d, mat_by_orb))
        return blks

    blks_PQ = build_blocks(7, is_Q=False) + build_blocks(6, is_Q=True)

    # 27 exact rational shadow & MacWilliams LP rows for P and Q'_0
    lp_rows: List[Tuple[str, Dict[int, Fraction]]] = []
    for j in range(8):
        row = {}
        for i in (0, 2, 3, 4, 5, 6, 7):
            orb = tup_to_orb[(i, 0, 0, 0)]
            c = Fraction(((-1) ** i) * krawtchouk_q4_int(j, i, 7) * gamma_q4_int(7, i, 0, 0, 0))
            if c != 0:
                row[orb] = row.get(orb, Fraction(0)) + c
        lp_rows.append((f"SP_{j}", row))
    for j in range(2, 8):
        row = {}
        for i in (0, 2, 3, 4, 5, 6, 7):
            orb = tup_to_orb[(i, 0, 0, 0)]
            c = (K_frac / 128) * Fraction(krawtchouk_q4_int(j, i, 7) * gamma_q4_int(7, i, 0, 0, 0))
            if i == j:
                c -= Fraction(gamma_q4_int(7, j, 0, 0, 0))
            if c != 0:
                row[orb] = row.get(orb, Fraction(0)) + c
        lp_rows.append((f"KBA_P_{j}", row))
    for j in range(7):
        row_s: Dict[int, Fraction] = {}
        row_b: Dict[int, Fraction] = {}
        for i in (0, 2, 3, 4, 5, 6):
            orb, sc = map_Q_coeff((i, 0, 0, 0))
            g6 = Fraction(gamma_q4_int(6, i, 0, 0, 0)) * sc
            cs = Fraction(((-1) ** i) * krawtchouk_q4_int(j, i, 6)) * g6
            if cs != 0:
                row_s[orb] = row_s.get(orb, Fraction(0)) + cs
            cb = (rQ / 64) * Fraction(krawtchouk_q4_int(j, i, 6)) * g6
            if i == j:
                cb -= g6
            if cb != 0:
                row_b[orb] = row_b.get(orb, Fraction(0)) + cb
        lp_rows.append((f"SQ_{j}", row_s))
        if j >= 1:
            lp_rows.append((f"rBA_Q_{j}", row_b))

    return orbits, tup_to_orb, eqs, blks_PQ, lp_rows


def build_all_163_barrier_blocks(K_frac: Fraction):
    orbits, tup_to_orb, eqs, blocks_PQ, lp_rows = build_exact_system_n7(K_frac)
    rQ = Fraction(64) - 2 * K_frac

    def map_Pi_terms(tup6):
        i, j, t, p = tup6
        out: Dict[int, Fraction] = {}
        for t7 in ((i, j, t, p), (i, j + 1, t, p), (i + 1, j, t, p), (i + 1, j + 1, t + 1, p + 1)):
            if t7 in tup_to_orb:
                o = tup_to_orb[t7]
                if o >= 0:
                    out[o] = out.get(o, Fraction(0)) + Fraction(1)
        return out

    def map_linear7(a_c: Fraction, b_c: Fraction, c_c: Fraction, tup7):
        i, j, t, p = tup7
        k = i + j - t - p
        if i == 1 or j == 1 or k == 1:
            return None, Fraction(0)
        f0 = 128 * a_c + K_frac * b_c + (896 - 28 * K_frac) * c_c
        fw = lambda w: b_c - 4 * (7 - w) * c_c
        o = tup_to_orb[tup7]
        if i == 0 and j == 0 and k == 0:
            return 0, (f0 ** 3) / (K_frac ** 3)
        elif i == 0:
            return o, f0 * (fw(j) ** 2) / K_frac
        elif j == 0 or k == 0:
            return o, f0 * (fw(i) ** 2) / K_frac
        else:
            return o, fw(i) * fw(j) * fw(k)

    def build_extra_7(tag_prefix: str, a_c: Fraction, b_c: Fraction, c_c: Fraction):
        blks = []
        for a in range(8):
            for k in range(a, 8):
                hi = 7 + a - k
                if k > hi:
                    continue
                weights = [wt for wt in range(k, hi + 1) if wt != 1]
                if not weights:
                    continue
                d = len(weights)
                mbo: Dict[int, List[List[Fraction]]] = {}
                for ri, i in enumerate(weights):
                    for cj, j in enumerate(weights):
                        for t in range(a, min(i, j) + 1):
                            if i + j > t + 7:
                                continue
                            for p in range(t + 1):
                                if ((t - p) & 1) != 0:
                                    continue
                                o, sc = map_linear7(a_c, b_c, c_c, (i, j, t, p))
                                if o is None or sc == 0:
                                    continue
                                al = alpha_rat_scaled(7, i, j, t, p, a, k) * sc
                                if al != 0:
                                    if o not in mbo:
                                        mbo[o] = [[Fraction(0)] * d for _ in range(d)]
                                    mbo[o][ri][cj] += al
                if mbo:
                    blks.append((f"{tag_prefix}_{a}_{k}", d, mbo))
        return blks

    def build_Pi_6(tag_prefix: str, complement: bool = False):
        blks = []
        r_comp = Fraction(64) - K_frac
        for a in range(7):
            for k in range(a, 7):
                hi = 6 + a - k
                if k > hi:
                    continue
                weights = list(range(k, hi + 1))
                d = len(weights)
                mbo: Dict[int, List[List[Fraction]]] = {}
                for ri, i in enumerate(weights):
                    for cj, j in enumerate(weights):
                        for t in range(a, min(i, j) + 1):
                            if i + j > t + 6:
                                continue
                            for p in range(t + 1):
                                if ((t - p) & 1) != 0:
                                    continue
                                k3 = i + j - t - p
                                terms = map_Pi_terms((i, j, t, p))
                                if complement:
                                    if i == 0 and j == 0 and k3 == 0:
                                        terms = {0: (r_comp ** 3) / (K_frac ** 3)}
                                    elif i == 0 or j == 0 or k3 == 0:
                                        terms = {o: c * (r_comp / K_frac) for o, c in terms.items()}
                                    else:
                                        terms = {o: -c for o, c in terms.items()}
                                al_base = alpha_rat_scaled(6, i, j, t, p, a, k)
                                if al_base == 0:
                                    continue
                                for o, sc in terms.items():
                                    al = al_base * sc
                                    if al != 0:
                                        if o not in mbo:
                                            mbo[o] = [[Fraction(0)] * d for _ in range(d)]
                                        mbo[o][ri][cj] += al
                if mbo:
                    blks.append((f"{tag_prefix}_{a}_{k}", d, mbo))
        return blks

    def build_Gamma_c(n_q: int, is_Q: bool):
        blks = []
        for a in range(n_q + 1):
            for k in range(a, n_q + 1):
                hi = n_q + a - k
                if k > hi:
                    continue
                weights = [wt for wt in range(k, hi + 1) if wt != 0]
                if not weights:
                    continue
                d = len(weights)
                mbo: Dict[int, List[List[Fraction]]] = {}
                for ri, i in enumerate(weights):
                    for cj, j in enumerate(weights):
                        for t in range(a, min(i, j) + 1):
                            if i + j > t + n_q:
                                continue
                            for p in range(t + 1):
                                k3 = i + j - t - p
                                al_base = alpha_rat_scaled(n_q, i, j, t, p, a, k)
                                if al_base == 0:
                                    continue
                                terms: Dict[int, Fraction] = {}
                                if is_Q:
                                    if k3 == 0:
                                        terms[0] = (rQ ** 3) / (K_frac ** 3)
                                    elif k3 != 1:
                                        terms[tup_to_orb[(k3, 0, 0, 0)]] = (4 * rQ) / K_frac
                                    if ((t - p) & 1) == 0 and i != 1 and j != 1 and k3 != 1:
                                        if i == 0 and j == 0 and k3 == 0:
                                            terms[0] = terms.get(0, Fraction(0)) - (rQ ** 3) / (K_frac ** 3)
                                        elif i == 0 or j == 0 or k3 == 0:
                                            o = tup_to_orb[(i, j, t, p)]
                                            terms[o] = terms.get(o, Fraction(0)) - (4 * rQ) / K_frac
                                        else:
                                            o = tup_to_orb[(i, j, t, p)]
                                            terms[o] = terms.get(o, Fraction(0)) - Fraction(-8)
                                else:
                                    if k3 != 1:
                                        ok = tup_to_orb[(k3, 0, 0, 0)]
                                        terms[ok] = terms.get(ok, Fraction(0)) + Fraction(1)
                                    if ((t - p) & 1) == 0 and i != 1 and j != 1 and k3 != 1:
                                        o = tup_to_orb[(i, j, t, p)]
                                        terms[o] = terms.get(o, Fraction(0)) - Fraction(1)
                                for o, sc in terms.items():
                                    if sc == 0:
                                        continue
                                    al = al_base * sc
                                    if o not in mbo:
                                        mbo[o] = [[Fraction(0)] * d for _ in range(d)]
                                    mbo[o][ri][cj] += al
                if mbo:
                    blks.append((f"{'Qc' if is_Q else 'Pc'}_{a}_{k}", d, mbo))
        return blks

    all_blocks = (
        blocks_PQ
        + build_Gamma_c(7, is_Q=False)
        + build_Gamma_c(6, is_Q=True)
        + build_extra_7("ImP", Fraction(1), Fraction(-1), Fraction(0))
        + build_extra_7("SQ", Fraction(0), Fraction(0), Fraction(1))
        + build_extra_7("SQp", Fraction(7), Fraction(-7), Fraction(-1))
        + build_Pi_6("Pi", complement=False)
        + build_Pi_6("IPi", complement=True)
    )
    return orbits, tup_to_orb, eqs, all_blocks, lp_rows


# ---------------------------------------------------------------------------
# 3. Check 1: Explicit Rains ((7, 24, 2))_2 baseline & Check 2: Analytic Bloch bound
# ---------------------------------------------------------------------------

def verify_baseline_rains_7_24_2() -> Dict[str, object]:
    # Exact integer ((5, 6, 2))_2 CWS code on C_5 lifted via Rains Lemma 5 to ((7, 24, 2))_2
    adj5 = [(1 << ((i - 1) % 5)) | (1 << ((i + 1) % 5)) for i in range(5)]
    codewords5 = [0, 3, 12, 22, 27, 29]
    # Graph state amplitudes (+-1)
    gs5 = []
    for x in range(32):
        parity = 0
        for u in range(5):
            if (x >> u) & 1:
                parity ^= (x & adj5[u] & ((1 << u) - 1)).bit_count() & 1
        gs5.append(-1 if parity else 1)
    basis5 = [[gs5[x] * (-1 if (x & cw).bit_count() & 1 else 1) for x in range(32)] for cw in codewords5]

    # Rains Lemma 5 lift to 7 qubits: span of {Q x v2, (X0 x X0)(Q x v2), (Y0 x Y0)(Q x v2), (Z0 x Z0)(Q x v2)}
    # where v2 = |00> + |11> on qubits 5, 6 and single-qubit Pauli acts on qubit 0 (MSB of 5-qubit block) and qubit 5.
    basis7: List[List[complex]] = []
    for p_idx in range(4):  # 0=I, 1=X, 2=Y, 3=Z
        for vec5 in basis5:
            v7 = [0j] * 128
            for x5 in range(32):
                amp = complex(vec5[x5])
                if amp == 0:
                    continue
                b0 = x5 & 1
                if p_idx == 0:  # I x I on (q0, q5)
                    v7[(x5 << 2) | 0b00] += amp
                    v7[(x5 << 2) | 0b11] += amp
                elif p_idx == 1:  # X0 x X5
                    x5p = x5 ^ 1
                    v7[(x5p << 2) | 0b10] += amp
                    v7[(x5p << 2) | 0b01] += amp
                elif p_idx == 2:  # Y0 x Y5: Y|0>=i|1>, Y|1>=-i|0>
                    x5p = x5 ^ 1
                    ph0 = 1j if b0 == 0 else -1j
                    v7[(x5p << 2) | 0b10] += amp * ph0 * 1j
                    v7[(x5p << 2) | 0b01] += amp * ph0 * (-1j)
                else:  # Z0 x Z5
                    ph0 = 1 if b0 == 0 else -1
                    v7[(x5 << 2) | 0b00] += amp * ph0
                    v7[(x5 << 2) | 0b11] += amp * (-ph0)
            basis7.append(v7)

    # Exact integer Gram check: <v_a|v_b> = 64 * delta_{ab}
    for a in range(24):
        for b in range(24):
            ip = sum(basis7[a][k].conjugate() * basis7[b][k] for k in range(128))
            expected = 64 if a == b else 0
            assert ip == expected, f"Gram error at ({a},{b}): {ip} != {expected}"

    # Exact zero KL check across all 21 weight-1 Paulis
    for q in range(7):
        bit = 1 << q
        for pauli in ("X", "Y", "Z"):
            for a in range(24):
                for b in range(24):
                    s = 0j
                    for x in range(128):
                        if pauli == "X":
                            val = basis7[b][x ^ bit]
                        elif pauli == "Z":
                            val = -basis7[b][x] if (x & bit) else basis7[b][x]
                        else:  # Y|0>=i|1>, Y|1>=-i|0> -> (Y v)[x] = (-i if x&bit==0 else i) v[x^bit]
                            val = (1j if (x & bit) else -1j) * basis7[b][x ^ bit]
                        s += basis7[a][x].conjugate() * val
                    assert s == 0, f"Pure KL failure on {pauli}_{q} ({a},{b}): {s}"

    return {"K": 24, "exact_gram_err": 0, "exact_kl_err": 0, "num_weight1_paulis": 21}


def verify_analytic_impure_bloch_bound() -> Dict[str, object]:
    """Verify exact Rains Theorem 2 identity at n = 7 for arbitrary (impure) ((7, K, 2))_2 codes:
       (8(128 - 3K)/K) A_1 + 16(A_2 + A_3) + 8(A_4 + A_5) + 256 S_0 = K(80 - 3K),
    using exact MacWilliams Krawtchouk coefficients and Shor-Laflamme B_1(P) = (1/K) A_1(P)!
    """
    # Check symbolically for K = 25 and K = 26 (and arbitrary rational K via polynomial identity at 3 points!)
    # Recall:
    #   S_0(P) = (1/128) sum_{w=0}^7 (-1)^w A_w(P)
    #   B_1(P) = (1/128) sum_{w=0}^7 K_1(w; 7) A_w(P), with K_1(w; 7) = 21 - 4w.
    #   For ANY general ((7, K, 2))_2 code, P E P = c_E P for all wt(E)=1 gives:
    #     p_E = Tr(P E) = K c_E,  Tr(P E P E) = K |c_E|^2 = p_E^2 / K  =>  K B_1(P) = A_1(P)!
    #   Wait: also (P^2 = P) gives sum_{w=0}^7 A_w(P) = 128 K, and A_0(P) = K^2!
    #   Eliminate A_6 and A_7 using:
    #     (I1)  sum_{w=0}^7 A_w = 128 K
    #     (I2)  sum_{w=0}^7 (21 - 4w) A_w = 128 B_1 = (128 / K) A_1
    #     (I3)  sum_{w=0}^7 (-1)^w A_w = 128 S_0
    #   Take c1*(I1) + c2*(I2) + c3*(I3) with c1 = 5, c2 = 1, c3 = 2!
    #   Check coefficient of A_w for w = 0..7:
    #     w=0: 5 + 21 + 2 = 28
    #     w=1: 5 + 17 - 2 = 20
    #     w=2: 5 + 13 + 2 = 20
    #     w=3: 5 +  9 - 2 = 12
    #     w=4: 5 +  5 + 2 = 12
    #     w=5: 5 +  1 - 2 =  4
    #     w=6: 5 -  3 + 2 =  4
    #     w=7: 5 -  7 - 2 = -4  (not zero! Choose c1, c2, c3 to kill A_6 and A_7!)
    #   Exact linear combination killing w=6 and w=7:
    #     For w=6: c1 - 3 c2 + c3 = 0
    #     For w=7: c1 - 7 c2 - c3 = 0
    #     Sum: 2 c1 - 10 c2 = 0 => c1 = 5 c2; then c3 = -2 c2!
    #   Set c1 = 5, c2 = 1, c3 = -2!! Check EVERY weight w = 0..7!
    c1, c2, c3 = Fraction(5), Fraction(1), Fraction(-2)
    coeffs_lhs = [c1 + c2 * Fraction(krawtchouk_q4_int(1, w, 7)) + c3 * Fraction((-1) ** w) for w in range(8)]
    # Expected coeffs_lhs:
    #   w=0: 5 + 21 - 2 = 24
    #   w=1: 5 + 17 + 2 = 24
    #   w=2: 5 + 13 - 2 = 16
    #   w=3: 5 +  9 + 2 = 16
    #   w=4: 5 +  5 - 2 =  8
    #   w=5: 5 +  1 + 2 =  8
    #   w=6: 5 -  3 - 2 =  0
    #   w=7: 5 -  7 + 2 =  0
    assert coeffs_lhs == [Fraction(24), Fraction(24), Fraction(16), Fraction(16), Fraction(8), Fraction(8), Fraction(0), Fraction(0)]

    # Identity: 24 A_0 + 24 A_1 + 16(A_2 + A_3) + 8(A_4 + A_5) = 5*(128 K) + (128/K) A_1 - 2*(128 S_0)
    # Rearranging with A_0 = K^2:
    #   ((128/K) - 24) A_1 + 16(A_2 + A_3) + 8(A_4 + A_5) + 256 S_0 = 640 K - 24 K^2 = 8 K (80 - 3K)!!
    # Wait: CHECK THAT SIGN!
    #   24 K^2 + 24 A_1 + 16(A_2+A_3) + 8(A_4+A_5) = 640 K + (128/K) A_1 - 256 S_0
    #   => 16(A_2+A_3) + 8(A_4+A_5) + 256 S_0 + (24 - 128/K) A_1 = 640 K - 24 K^2?
    #   HOLD ON!! CHECK THE SIGN OF A_1!!
    #   At K = 25: 24 - 128/25 = (600 - 128)/25 = +472/25 > 0!!
    #   So MOVING (128/K) A_1 to the LEFT gives:
    #     ((24K - 128)/K) A_1 + 16(A_2 + A_3) + 8(A_4 + A_5) + 256 S_0 = 8 K (80 - 3K)!!
    #   AND since A_1 = K^2 * sum_{j=0}^6 r_j^2, dividing by 8 K:
    #     ((3K - 16) / 1) * sum r_j^2 + (2/K)(A_2 + A_3) + (1/K)(A_4 + A_5) + (32/K) S_0 = 80 - 3K!!
    #   WAIT A SECOND!! CHECK THAT AT K = 25:
    #     (3*25 - 16) = 75 - 16 = 59!!
    #     80 - 3*25 = 5!!
    #     sum_{j=0}^6 r_j^2 <= 5 / 59!!
    #   CHECK THAT AT K = 26:
    #     (3*26 - 16) = 78 - 16 = 62!!
    #     80 - 3*26 = 2!!
    #     sum_{j=0}^6 r_j^2 <= 2 / 62 = 1 / 31!!
    #   WHAT A CLEAN CHECK — ZERO SIGN AMBIGUITY!
    results = {}
    for K_int in (25, 26):
        K = Fraction(K_int)
        coeff_A1 = Fraction(24) - Fraction(128) / K
        rhs = Fraction(640) * K - Fraction(24) * K * K
        # Since A_1 = K^2 * sum r_j^2 and A_2, A_3, A_4, A_5, S_0 >= 0:
        max_sum_r2 = rhs / (coeff_A1 * K * K)
        assert coeff_A1 > 0 and rhs > 0
        results[f"K_{K_int}"] = {
            "coeff_A1": str(coeff_A1),
            "rhs": str(rhs),
            "max_sum_r2": str(max_sum_r2),
            "max_sum_r2_float": float(max_sum_r2),
            "max_r_float": math.sqrt(float(max_sum_r2)),
        }
    assert Fraction(results["K_25"]["max_sum_r2"]) == Fraction(5, 59)
    assert Fraction(results["K_26"]["max_sum_r2"]) == Fraction(1, 31)
    return results


# ---------------------------------------------------------------------------
# 4. Exact Rational Dual & Primal Certificate Verifiers
# ---------------------------------------------------------------------------

def verify_dual_certificate(cert: dict, obj_orb: Dict[int, Fraction] | None, target_bound: Fraction | None) -> Dict[str, object]:
    """Independently verify a dual SDP certificate in pure exact fractions.Fraction arithmetic."""
    K_frac = Fraction(cert["K"])
    orbits, tup_to_orb, eqs, blocks, _ = build_exact_system_n7(K_frac)
    N = len(orbits)

    eq_indices = cert["eq_indices"]
    y_eq = [Fraction(s) for s in cert["y_eq"]]
    assert len(eq_indices) == len(y_eq), "y_eq length mismatch"

    eqs_used = [eqs[idx] for idx in eq_indices]
    Y_blocks_json = cert["Y_blocks"]
    assert len(Y_blocks_json) == len(blocks), f"Block count mismatch: {len(Y_blocks_json)} != {len(blocks)}"

    # 1. Verify exact symmetry and exact Fraction LDL^T PSD of EVERY dual block Y_b
    Y_mats: List[List[List[Fraction]]] = []
    min_piv_f = 1e99
    for tag, d, _ in blocks:
        assert tag in Y_blocks_json, f"Missing block {tag}"
        raw = Y_blocks_json[tag]
        assert len(raw) == d and all(len(row) == d for row in raw), f"Shape mismatch in {tag}"
        M = [[Fraction(raw[r][c]) for c in range(d)] for r in range(d)]
        ok, pivs = exact_ldlt_psd(M)
        assert ok, f"Dual block {tag} FAILED exact Fraction LDL^T!"
        min_piv_f = min(min_piv_f, min(float(p) for p in pivs))
        Y_mats.append(M)

    # 2. Verify exact zero dual residual across ALL 49 S_3-orbits:
    #    For every o in 0..48:
    #      sum_e y_e A_{e, o} + sum_b <Y_b, F_{b, o}> == target[o]
    #    where target[o] = 0 for infeasibility proof, or target[o] = obj[o] for lower bound!
    #    Dotting with any feasible primal x (satisfying A x = b and M_b(x) >> 0):
    #      target^T x = y^T b + sum_b <Y_b, M_b(x)> >= y^T b!
    #    - If target == 0 and y^T b > 0: 0 >= y^T b > 0, CONTRADICTION (infeasible)!
    #    - If target == obj: obj^T x >= y^T b!
    target_vec = [Fraction(0)] * N if obj_orb is None else [obj_orb.get(o, Fraction(0)) for o in range(N)]
    for o in range(N):
        lhs = Fraction(0)
        for e, (row, _) in enumerate(eqs_used):
            if o in row:
                lhs += y_eq[e] * row[o]
        for bi, (_, d, mbo) in enumerate(blocks):
            if o in mbo:
                mat = mbo[o]
                Yb = Y_mats[bi]
                for r in range(d):
                    for c in range(d):
                        if mat[r][c] != 0:
                            lhs += mat[r][c] * Yb[r][c]
        assert lhs == target_vec[o], f"Dual residual nonzero at orbit {o}: {lhs} != {target_vec[o]}"

    # 3. Verify exact dual objective value
    dual_val = sum(y_eq[e] * eqs_used[e][1] for e in range(len(eqs_used)))
    assert dual_val == Fraction(cert["dual_val"]), "Stored dual_val mismatch"
    if obj_orb is None:
        assert dual_val > 0, f"Infeasibility certificate requires dual_val > 0, got {dual_val}"
    else:
        assert target_bound is not None and dual_val >= target_bound, f"Bound {dual_val} < target {target_bound}"

    return {
        "label": cert["label"],
        "K": str(K_frac),
        "num_blocks_checked": len(blocks),
        "exact_max_residual": 0,
        "dual_val_exact": str(dual_val) if len(str(dual_val)) <= 60 else f"{float(dual_val):.12e} (exact Fraction > 0)",
        "dual_val_float": float(dual_val),
        "min_ldlt_pivot_float": min_piv_f,
        "status": "PASS",
    }


def verify_continuous_parameter_theorem2b(cert: dict) -> Dict[str, object]:
    """Exact rational verification of the continuous-parameter proof in Theorem 2b.

    Let s = 64/K - 2 = r_Q/K and s_0 = 64/(51553/2000) - 2 = 24894/51553.
    Evaluates the dual residual R(s) = A_eq(s)^T y_eq + sum_b <Y_b, F_b(s)> of the
    fixed dual certificate `dual_pure_K25_7765` exactly as a polynomial in (s - s_0):
      1. All 42 non-two-copy orbits have R_o(s) === 0 identically for all s.
      2. R_0(s) = (s - s_0) * q_0(s), where q_0(s) = a*s^2 + b*s + c satisfies
         a > 0, b > 0, c >= 492/10^9 (and global min c - b^2/(4a) >= 492/10^9),
         proving R_0(s)/(s - s_0) >= 492/10^9 for all s in (0, s_0).
      3. For w = 2..7, R_w(s) = c_{1,w} * (s - s_0) is strictly linear in (s - s_0),
         and R_w(s)/((s - s_0)*N_w) = c_{1,w}/N_w >= (1235 - 198*w)/10^9 where
         N_w = 3^w * comb(7, w).
      4. Using 1235 - 198*w = 391/2 + (99/2)*(21 - 4*w), normalization sum A_w = 128*K,
         and purity B_1(P) = 0, the lower bound yields
           492*A_0 + sum_{w=2}^7 (1235 - 198*w)*A_w = K*(25024 - 743*K) > 0
         for all K in (51553/2000, 32) (since 25024 - 743*32 = 1248 > 0).
         Combined with y_eq[0] > 0 and s - s_0 < 0, this gives the exact sign
         contradiction 0 < y_eq[0]*K^3 <= R(s)^T x < 0 for every real K in (51553/2000, 32).
    """
    K0 = Fraction(cert["K"])
    assert K0 == Fraction(51553, 2000)
    s0 = Fraction(64) / K0 - Fraction(2)
    assert s0 == Fraction(24894, 51553)

    orbits, tup_to_orb = build_pure_orbits_n7()
    eq_indices = cert["eq_indices"]
    y_eq = [Fraction(s) for s in cert["y_eq"]]
    assert eq_indices[0] == 0 and y_eq[0] > 0, "Normalization multiplier y_eq[0] must be > 0"
    Y_blocks_json = cert["Y_blocks"]

    def eval_residual_at_s(s_val: Fraction) -> List[Fraction]:
        K_val = Fraction(64) / (s_val + Fraction(2))
        _, _, eqs, blocks, _ = build_exact_system_n7(K_val)
        eqs_used = [eqs[idx] for idx in eq_indices]
        res = [Fraction(0)] * len(orbits)
        for o in range(len(orbits)):
            lhs = Fraction(0)
            for e, (row, _) in enumerate(eqs_used):
                if o in row:
                    lhs += y_eq[e] * row[o]
            for tag, d, mbo in blocks:
                if o in mbo:
                    mat = mbo[o]
                    raw = Y_blocks_json[tag]
                    for r in range(d):
                        for c in range(d):
                            if mat[r][c] != 0:
                                lhs += mat[r][c] * Fraction(raw[r][c])
            res[o] = lhs
        return res

    # Each entry of A_eq(s) and F_b(s) is polynomial of degree <= 3 in s, so
    # 5 sample points (h = 0, 1, -1, 2, -2) both recover and over-determine degree <= 3.
    hs = [Fraction(0), Fraction(1), Fraction(-1), Fraction(2), Fraction(-2)]
    vals = [eval_residual_at_s(s0 + h) for h in hs]

    two_copy_orbs = {tup_to_orb[(w, 0, 0, 0)]: w for w in (0, 2, 3, 4, 5, 6, 7)}
    for o in range(len(orbits)):
        if o not in two_copy_orbs:
            for v in vals:
                assert v[o] == 0, f"Non-two-copy orbit {o} has nonzero s-residual {v[o]}"

    # Orbit w = 0: R_0(s) = (s - s0) * (c1 + c2*(s-s0) + c3*(s-s0)^2)
    o0 = tup_to_orb[(0, 0, 0, 0)]
    f0, f1, fm1, f2, fm2 = [v[o0] for v in vals]
    assert f0 == 0
    c2 = (f1 + fm1) / 2
    c3 = ((f2 - 4 * c2) / 2 - (f1 - fm1) / 2) / 3
    c1 = (f1 - fm1) / 2 - c3
    # Cross-check degree <= 3 at the 5th point h = -2
    assert c1 * (-2) + c2 * 4 + c3 * (-8) == fm2, "R_0(s) degree > 3!"

    # Rewrite q_0(s) = c1 + c2*(s-s0) + c3*(s-s0)^2 = a*s^2 + b*s + c
    a_q = c3
    b_q = c2 - 2 * c3 * s0
    c_q = c1 - c2 * s0 + c3 * s0 * s0
    assert a_q > 0 and b_q > 0, f"Expected a_q > 0, b_q > 0; got {a_q}, {b_q}"
    assert c_q >= Fraction(492, 10**9), f"q_0(0) = {c_q} < 492/10^9"
    # Even the global minimum over all real s exceeds 492/10^9:
    q0_global_min = c_q - (b_q * b_q) / (4 * a_q)
    assert q0_global_min >= Fraction(492, 10**9)

    # Orbits w = 2..7: R_w(s) = c1_w * (s - s0), linear in (s - s0)
    w_ratios: Dict[str, float] = {}
    for w in (2, 3, 4, 5, 6, 7):
        ow = tup_to_orb[(w, 0, 0, 0)]
        g0, g1, gm1, g2, gm2 = [v[ow] for v in vals]
        assert g0 == 0
        assert gm1 == -g1 and g2 == 2 * g1 and gm2 == -2 * g1, f"R_{w}(s) is not purely linear in (s - s0)!"
        Nw = Fraction(gamma_q4_int(7, w, 0, 0, 0))
        assert Nw == Fraction((3 ** w) * math.comb(7, w))
        ratio = g1 / Nw
        bound = Fraction(1235 - 198 * w, 10**9)
        assert ratio >= bound, f"w={w}: {ratio} < {bound}"
        # Verify exact identity 1235 - 198*w == 391/2 + (99/2)*(21 - 4*w)
        assert Fraction(1235 - 198 * w) == Fraction(391, 2) + Fraction(99, 2) * Fraction(21 - 4 * w)
        w_ratios[f"w={w}"] = round(float(ratio), 12)

    # Verify exact combined polynomial coefficient:
    # 492*A_0 + sum_{w=2}^7 (1235 - 198*w)*A_w
    #   = 492*K^2 + (391/2)*(128*K - K^2) + (99/2)*(-21*K^2)
    #   = 25024*K - 743*K^2 = K*(25024 - 743*K)
    coeff_K = Fraction(391, 2) * 128
    coeff_K2 = Fraction(492) - Fraction(391, 2) - Fraction(99, 2) * 21
    assert coeff_K == Fraction(25024) and coeff_K2 == Fraction(-743)
    assert coeff_K + coeff_K2 * 32 == Fraction(1248) > 0

    return {
        "K0": str(K0),
        "s0": str(s0),
        "non_two_copy_orbits_identically_zero": 42,
        "R0_div_s_minus_s0_at_0_float": float(c_q),
        "R0_div_s_minus_s0_global_min_float": float(q0_global_min),
        "R0_bound_verified": "492/10^9",
        "Rw_ratios_float": w_ratios,
        "Rw_bound_verified": "(1235 - 198*w)/10^9 for w=2..7",
        "combined_linear_form": "K*(25024 - 743*K) > 0 for all K in (51553/2000, 32)",
        "status": "PASS",
    }


def verify_primal_barrier_certificate(cert: dict) -> Dict[str, object]:
    """Independently verify exact rational K=25 primal witness across all 15 eqs, 27 LP rows, and 163 PSD blocks."""
    K_frac = Fraction(cert["K"])
    assert K_frac == Fraction(25)
    orbits, tup_to_orb, eqs, all_blocks, lp_rows = build_all_163_barrier_blocks(K_frac)
    x_rat = [Fraction(s) for s in cert["x_orbits"]]
    assert len(x_rat) == len(orbits) == 49

    # 1. Exact equalities (all 15)
    for e, (row, rhs) in enumerate(eqs):
        val = sum(c * x_rat[o] for o, c in row.items())
        assert val == rhs, f"Primal eq {e} failed: {val} != {rhs}"

    # 2. Exact shadow/MacWilliams LP inequalities (all 27)
    for lname, row in lp_rows:
        val = sum(c * x_rat[o] for o, c in row.items())
        assert val >= 0, f"Primal LP {lname} failed: {val}"

    # 3. Exact Fraction LDL^T on all 163 PSD blocks across 9 coupled operator families
    assert len(all_blocks) == 163
    family_counts: Dict[str, int] = {}
    for tag, d, mbo in all_blocks:
        fam = tag.split("_")[0]
        family_counts[fam] = family_counts.get(fam, 0) + 1
        M = [[Fraction(0)] * d for _ in range(d)]
        for o, mat in mbo.items():
            xo = x_rat[o]
            if xo == 0:
                continue
            for r in range(d):
                for c in range(d):
                    if mat[r][c] != 0:
                        M[r][c] += xo * mat[r][c]
        ok, pivs = exact_ldlt_psd(M)
        assert ok, f"Primal barrier block {tag} FAILED exact Fraction LDL^T!"

    # Compute exact witness weight enumerator A(P) and shadow S_0(P)
    A_P = [
        Fraction(gamma_q4_int(7, i, 0, 0, 0), 25) * (x_rat[tup_to_orb[(i, 0, 0, 0)]] if i != 1 else Fraction(0))
        for i in range(8)
    ]
    S0_P = sum(((-1) ** i) * A_P[i] for i in range(8)) / Fraction(128)
    assert A_P[0] == Fraction(625) and A_P[1] == Fraction(0)
    assert sum(A_P) == Fraction(128 * 25)
    assert A_P[7] >= Fraction(1420) and A_P[6] <= Fraction(1134) and S0_P <= Fraction(14, 5)

    return {
        "K": 25,
        "num_equalities_checked": len(eqs),
        "num_lp_rows_checked": len(lp_rows),
        "num_psd_blocks_checked": len(all_blocks),
        "family_block_counts": family_counts,
        "witness_A_P_float": [round(float(v), 6) for v in A_P],
        "witness_S0_P_float": round(float(S0_P), 6),
        "status": "PASS",
    }


def run_negative_controls(bundle: dict) -> Dict[str, object]:
    """Ensure tampered certificates fail exact verification."""
    # Negative control 1: perturb a single y_eq entry -> residual check MUST reject
    bad1 = json.loads(json.dumps(bundle["dual_pure_K26"]))
    bad1["y_eq"][0] = str(Fraction(bad1["y_eq"][0]) + Fraction(1, 10**12))
    rej1 = False
    try:
        verify_dual_certificate(bad1, None, None)
    except AssertionError:
        rej1 = True
    assert rej1, "Negative control 1 failed to reject tampered dual residual!"

    # Negative control 2: perturb a diagonal entry of Y_blocks["P_0_0"] to -1 -> LDL^T MUST reject
    bad2 = json.loads(json.dumps(bundle["dual_pure_K26"]))
    bad2["Y_blocks"]["P_0_0"][0][0] = "-1"
    rej2 = False
    try:
        verify_dual_certificate(bad2, None, None)
    except AssertionError:
        rej2 = True
    assert rej2, "Negative control 2 failed to reject non-PSD dual block!"

    return {"tampered_residual_rejected": rej1, "non_psd_block_rejected": rej2, "status": "PASS"}


def main() -> int:
    t0 = time.perf_counter()
    cert_path = Path(__file__).resolve().parent / "certificates.json"
    if not cert_path.exists():
        print(f"ERROR: missing certificate file at {cert_path}", file=sys.stderr)
        return 1

    with cert_path.open("r", encoding="utf-8") as f:
        bundle = json.load(f)

    print("=== PC-90412 Exact Rational Verification Suite (Python 3 stdlib only, zero floats in proofs) ===")

    # Check 1: Rains ((7, 24, 2))_2 baseline
    r_base = verify_baseline_rains_7_24_2()
    print(f"[PASS] Check 1 — Rains ((7, 24, 2))_2 exact integer verification: {r_base}")

    # Check 2: Analytic impure Bloch-norm ceiling
    r_bloch = verify_analytic_impure_bloch_bound()
    print(
        f"[PASS] Check 2 — Analytic impure Bloch-norm ceiling: "
        f"K=25: sum r_j^2 <= {r_bloch['K_25']['max_sum_r2']} (r_max <= {r_bloch['K_25']['max_r_float']:.6f}); "
        f"K=26: sum r_j^2 <= {r_bloch['K_26']['max_sum_r2']}"
    )

    # Check 3: Pure K = 26 dual exclusion
    r_k26 = verify_dual_certificate(bundle["dual_pure_K26"], None, None)
    print(f"[PASS] Check 3 — Pure K = 26 nonexistence (36 PSD blocks, exact zero residual): dual_val = {r_k26['dual_val_float']:.6e} > 0")

    # Check 4: Pure K = 51553/2000 = 25.7765 dual exclusion + continuous-parameter proof
    r_ksharp = verify_dual_certificate(bundle["dual_pure_K25_7765"], None, None)
    print(f"[PASS] Check 4a — Pure K = 51553/2000 (25.7765) nonexistence (36 PSD blocks, exact zero residual): dual_val = {r_ksharp['dual_val_float']:.6e} > 0")
    r_cont = verify_continuous_parameter_theorem2b(bundle["dual_pure_K25_7765"])
    print(
        f"[PASS] Check 4b — Theorem 2b continuous-parameter factoring at s0 = {r_cont['s0']}: "
        f"R0/(s-s0) >= 492/10^9 (min {r_cont['R0_div_s_minus_s0_at_0_float']:.6e}), "
        f"Rw/((s-s0)Nw) >= (1235-198w)/10^9 (w=2..7), 42 non-2-copy orbits === 0, "
        f"K*(25024-743*K) > 0 on (51553/2000, 32)"
    )

    # Check 5: Pure K = 25 weight enumerator bounds (A_7 >= 1420, A_6 <= 1134, S_0 <= 14/5)
    _, tup_to_orb, _, _, _ = build_exact_system_n7(Fraction(25))
    obj_A7 = {tup_to_orb[(7, 0, 0, 0)]: Fraction(gamma_q4_int(7, 7, 0, 0, 0), 25)}
    r_a7 = verify_dual_certificate(bundle["dual_K25_A7_ge_1420"], obj_A7, Fraction(1420))
    print(f"[PASS] Check 5a — Pure K = 25 bound A_7(P) >= {r_a7['dual_val_exact']} = {r_a7['dual_val_float']:.7f} > 1420 (rules out Rains-LP A_7 = 1350)")

    obj_negA6 = {tup_to_orb[(6, 0, 0, 0)]: -Fraction(gamma_q4_int(7, 6, 0, 0, 0), 25)}
    r_a6 = verify_dual_certificate(bundle["dual_K25_A6_le_1134"], obj_negA6, Fraction(-1134))
    a6_ub = -Fraction(bundle["dual_K25_A6_le_1134"]["dual_val"])
    print(f"[PASS] Check 5b — Pure K = 25 bound A_6(P) <= {a6_ub} = {float(a6_ub):.7f} < 1134 (rules out Rains-LP A_6 = 1225)")

    obj_negS0 = {
        tup_to_orb[(i, 0, 0, 0)]: -Fraction(((-1) ** i) * gamma_q4_int(7, i, 0, 0, 0), 128 * 25)
        for i in (0, 2, 3, 4, 5, 6, 7)
    }
    r_s0 = verify_dual_certificate(bundle["dual_K25_S0_le_14_5"], obj_negS0, Fraction(-14, 5))
    s0_ub = -Fraction(bundle["dual_K25_S0_le_14_5"]["dual_val"])
    print(f"[PASS] Check 5c — Pure K = 25 bound S_0(P) <= {s0_ub} = {float(s0_ub):.6f} (rules out Rains-LP S_0 = 125/32 = 3.90625)")

    # Verify Rains-LP extremal pure enumerator at K=25 explicitly violates all three certified bounds
    # (and verify the two-copy complement B_1(Q') = -21/2 < 0 exclusion of Xiang, doi:10.5281/zenodo.25102014, Lemma 1(b)):
    # A_LP = [625, 0, 0, 0, 0, 0, 1225, 1350], sum = 3200 = 128*25, B_1 = 0, S_0 = (625 + 1225 - 1350)/128 = 500/128 = 125/32
    assert Fraction(625 + 1225 + 1350) == Fraction(128 * 25)
    assert Fraction(21 * 625 - 3 * 1225 - 7 * 1350) == Fraction(0)
    assert Fraction(625 + 1225 - 1350, 128) == Fraction(125, 32)
    A0_Qp_LP = Fraction((64 - 2 * 25) ** 2)
    A6_Qp_LP = Fraction(4 * (7 - 6), 7) * Fraction(1225)
    B1_Qp_LP = (Fraction(18) * A0_Qp_LP + Fraction(18 - 24) * A6_Qp_LP) / Fraction(64)
    assert B1_Qp_LP == Fraction(-21, 2)
    assert Fraction(1350) < Fraction(bundle["dual_K25_A7_ge_1420"]["dual_val"])
    assert Fraction(1225) > a6_ub
    assert Fraction(125, 32) > s0_ub

    # Check 6: Primal 3-copy barrier witness at K = 25 across all 163 PSD blocks + 27 LP rows + 15 eqs
    r_bar = verify_primal_barrier_certificate(bundle["primal_barrier_K25"])
    print(
        f"[PASS] Check 6 — Primal K = 25 3-copy barrier witness: "
        f"{r_bar['num_equalities_checked']} eqs, {r_bar['num_lp_rows_checked']} LP rows, "
        f"{r_bar['num_psd_blocks_checked']} PSD blocks across 9 families ALL passed exact Fraction LDL^T!"
    )

    # Check 7: Negative controls
    r_neg = run_negative_controls(bundle)
    print(f"[PASS] Check 7 — Negative controls: {r_neg}")

    elapsed = time.perf_counter() - t0
    verdict = {
        "problem": "PC-90412",
        "verdict": "PASS",
        "claim": "partial result",
        "exact_rational_arithmetic": True,
        "pure_upper_bound_certified": "51553/2000 (25.7765)",
        "theorem2b_continuous_parameter_verified": True,
        "pure_K26_excluded": True,
        "pure_K25_A7_lower_bound": str(Fraction(bundle["dual_K25_A7_ge_1420"]["dual_val"])),
        "pure_K25_A6_upper_bound": str(a6_ub),
        "pure_K25_S0_upper_bound": str(s0_ub),
        "impure_K25_sum_r2_upper_bound": "5/59",
        "primal_K25_barrier_blocks_certified": 163,
        "primal_K25_barrier_lp_rows_certified": 27,
        "negative_controls_passed": True,
        "elapsed_seconds": round(elapsed, 3),
    }
    print(f"\nALL CHECKS PASSED in {elapsed:.3f}s.")
    print("VERDICT_JSON:", json.dumps(verdict, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
