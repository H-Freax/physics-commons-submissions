#!/usr/bin/env python3
"""Standalone independent verifier for PC-90413 (Roy-Scott least d1u target group).

Runs with Python 3.10+ standard library only (compatible with `python3 -B -I`).
Compiles and executes the co-located C++17 exhaustive search verifiers
(`exclude_20_24.cpp` and `exclude_20_23.cpp`) inside a temporary directory.
"""

import argparse
import json
import subprocess
import sys
import tempfile
import time
from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt, prod
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O so assertions remain active")

SUBMISSION_DIR = Path(__file__).resolve().parent
WITNESS_DIR = SUBMISSION_DIR / "witnesses"


class Invalid(ValueError):
    """Malformed certificate or witnessed d1u collision."""


def decode(obj):
    if type(obj) is not dict or not all(k in obj for k in ("A", "B", "f")):
        raise Invalid("expected JSON object with A, B, and f")
    for key in ("A", "B"):
        factors = obj[key]
        if type(factors) is not list or any(
            type(m) is not int or m < 2 for m in factors
        ):
            raise Invalid(f"{key} must list integer cyclic orders >= 2")
    a, b = tuple(obj["A"]), tuple(obj["B"])
    f = obj["f"]
    if prod(a) < 2 or type(f) is not list or len(f) != prod(a):
        raise Invalid("require |A| >= 2 and exactly |A| values in f")
    values = []
    for i, v in enumerate(f):
        if len(b) == 1 and type(v) is int:
            v = [v]
        if (
            type(v) is not list
            or len(v) != len(b)
            or any(type(x) is not int or not 0 <= x < m for x, m in zip(v, b))
        ):
            raise Invalid(f"invalid target coordinate(s) at f[{i}]")
        values.append(tuple(v))
    return a, b, values


def elements(group):
    return list(product(*(range(m) for m in group)))


def plus(g, x, y):
    return tuple((u + v) % m for u, v, m in zip(x, y, g))


def minus(g, x, y):
    return tuple((u - v) % m for u, v, m in zip(x, y, g))


def check_map(obj):
    a, b, f = decode(obj)
    pts = elements(a)
    table = dict(zip(pts, f))
    zero_a = pts[0]
    for h in pts[1:]:
        seen = {}
        for x in pts:
            z = minus(b, table[plus(a, x, h)], table[x])
            if z in seen:
                raise Invalid(f"shift {h}, inputs {seen[z]} and {x} give {z}")
            seen[z] = x
        if plus(a, h, h) == zero_a:
            for z in seen:
                if all((2 * u) % m == 0 for u, m in zip(z, b)):
                    raise Invalid(f"involution shift {h} hits 2-torsion element {z}")
    return a, b, f


def check_pair_sum_energy(a, b, f):
    d = prod(a)
    g = a + b
    graph = [x + y for x, y in zip(elements(a), f)]
    sums = Counter(plus(g, u, v) for u in graph for v in graph)
    energy = sum(t * t for t in sums.values())
    assert len(sums) == d * (d + 1) // 2, "unordered pair sums not distinct"
    assert energy == 2 * d * d - d, f"expected energy {2*d*d-d}, got {energy}"
    return energy


def no_duplicate_keys(pairs):
    if len(dict(pairs)) != len(pairs):
        raise Invalid("duplicate JSON field")
    return dict(pairs)


def nonfinite(s):
    raise Invalid(f"invalid JSON constant {s}")


def load_map(arg):
    if arg == "-":
        raw = sys.stdin.read()
    elif arg.lstrip().startswith(("{", "[")):
        raw = arg
    else:
        raw = Path(arg).read_text(encoding="utf-8")
    return json.loads(
        raw, object_pairs_hook=no_duplicate_keys, parse_constant=nonfinite
    )


def is_prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n) + 1))


def is_prime_power(n):
    if n < 2:
        return False
    for p in range(2, isqrt(n) + 1):
        if n % p == 0:
            while n % p == 0:
                n //= p
            return n == 1
    return True


def factorize(n):
    res = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            res[d] = res.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        res[n] = res.get(n, 0) + 1
    return res


def self_conjugate(p, L):
    if gcd(p, L) != 1:
        return False
    x = p % L
    for j in range(1, L + 1):
        if x == L - 1:
            return j
        if x == 1:
            return 0
        x = (x * p) % L
    return 0


def stage1_witnesses():
    print("=== Stage 1: Explicit Witness Verification & Energy Audit ===")
    expected = [
        ("d34_Z75.json", 34, 75),
        ("d38_Z93.json", 38, 93),
        ("d35_Z71.json", 35, 71),
        ("d39_Z79.json", 39, 79),
        ("d44_Z89.json", 44, 89),
        ("d60_F121.json", 60, 121),
        ("d62_F125.json", 62, 125),
        ("d115_Z2xF121.json", 115, 242),
        ("d118_Z3xF121.json", 118, 363),
        ("d12_Z2xZ6_Z19.json", 12, 19),
    ]
    checked = []
    for fname, exp_d, exp_n in expected:
        obj = load_map(str(WITNESS_DIR / fname))
        a, b, f = check_map(obj)
        d, n = prod(a), prod(b)
        assert (d, n) == (exp_d, exp_n), f"{fname}: got {(d, n)}, expected {(exp_d, exp_n)}"
        energy = check_pair_sum_energy(a, b, f)
        # Check single-entry mutation fails d1u (falsification control)
        mut = json.loads(json.dumps(obj))
        if isinstance(mut["f"][0], list):
            mut["f"][0][0] = (mut["f"][0][0] + 1) % mut["B"][0]
        else:
            mut["f"][0] = (mut["f"][0] + 1) % mut["B"][0]
        mut_rejected = False
        try:
            check_map(mut)
        except Invalid:
            mut_rejected = True
        assert mut_rejected, f"mutation of {fname} unexpectedly passed!"
        print(f"  PASS {fname:20s} | A={a} B={b} d={d:3d} n={n:3d} E={energy:5d} (mutated: REJECT)")
        checked.append({"file": fname, "d": d, "n": n, "A": list(a), "B": list(b)})
    return checked


def stage2_negative_controls():
    print("\n=== Stage 2: Negative & Falsification Controls ===")
    bad_cases = {
        "constant": {"A": [3], "B": [3], "f": [0, 0, 0]},
        "local_Z20_Z25": {"A": [20], "B": [25], "f": [pow(2, x, 25) for x in range(20)]},
        "out_of_range": {"A": [3], "B": [3], "f": [0, 1, 3]},
        "boolean": {"A": [3], "B": [3], "f": [0, True, 1]},
        "wrong_shape": {"A": [2, 2], "B": [3, 3], "f": [[0, 0]] * 3},
        "torsion_hit": {"A": [2], "B": [2], "f": [0, 1]},
        "involution_Z20_Z24_C2cube": {"A": [20], "B": [2, 2, 6], "f": [[0, 0, 0]] * 20},
    }
    for label, obj in bad_cases.items():
        try:
            check_map(obj)
        except Invalid as err:
            print(f"  REJECT {label:26s} | {err}")
        else:
            raise AssertionError(f"negative control {label} was accepted!")
    return len(bad_cases)


def stage3_theorem1_cyclotomic():
    print("\n=== Stage 3: Theorem 1 (Cyclotomic Norm Obstruction at |B|=d+2) ===")
    open_even = []
    ruled_out = []
    for d in range(14, 201, 2):
        if is_prime_power(d) or is_prime_power(d + 1):
            continue
        open_even.append(d)
        n = d + 2
        fn = factorize(n)
        r = fn[2]
        assert r >= 1
        # Any non-cyclic Sylow-2 subgroup of B has 2-rank >= 2, hence t_2(B) >= 3,
        # giving |B| >= d + 1 + t_2(B) >= d + 4 > d + 2.
        odd_primes = [q for q in fn if q != 2]
        sqfree_m = [1]
        for q in odd_primes:
            sqfree_m = sqfree_m + [m * q for m in sqfree_m]
        fd = factorize(d)
        cert = None
        if r == 1 and isqrt(d) ** 2 != d:
            cert = ("non-square_0mod4", 2, 1)
        else:
            for p, e in sorted(fd.items()):
                if p == 2 or e % 2 == 0:
                    continue
                for m in sqfree_m:
                    L = (1 << r) * m
                    j = self_conjugate(p, L)
                    if j:
                        assert gcd(p, L) == 1 and pow(p, j, L) == L - 1
                        cert = (f"self_conj_p={p}^{e}", L, j)
                        break
                if cert:
                    break
        if cert:
            ruled_out.append((d, cert))
    assert len(open_even) == 44 and len(ruled_out) == 22
    assert any(d == 20 for d, _ in ruled_out)
    assert any(d == 44 for d, _ in ruled_out)
    assert any(d == 114 for d, _ in ruled_out)
    assert any(d == 154 for d, _ in ruled_out)
    assert any(d == 182 for d, _ in ruled_out)
    print(f"  Open even dimensions d <= 200: {len(open_even)}")
    print(f"  Analytically proved N(d) >= d+3 via Theorem 1: {len(ruled_out)} ({[d for d, _ in ruled_out]})")
    return {"open_even_le_200": len(open_even), "ruled_out_count": len(ruled_out), "dimensions": [d for d, _ in ruled_out]}


def stage4_upper_bound_theorems():
    print("\n=== Stage 4: Literature Construction Checks (MG Props. 8 & 10 + RS Props. IV.3 & IV.4) ===")
    # Check MG Props. 8 & 10 applied to RS Prop. IV.3 (prime-power exponential) vs odd-prime MG baseline
    def least_odd_prime_ge(x):
        p = max(3, x | 1)
        while not is_prime(p):
            p += 2
        return p

    def least_prime_power_ge(x):
        q = max(2, x)
        while not is_prime_power(q):
            q += 1
        return q

    pp_wins = []
    for d in [115, 117, 118, 119, 122, 123, 2045, 2046]:
        p = least_odd_prime_ge(d - 1)
        q = least_prime_power_ge(d + 1)
        mult = 2 if d % 2 else 3
        mg = mult * p
        ours = mult * q
        assert ours < mg, f"expected {ours} < {mg} at d={d}"
        pp_wins.append((d, mg, ours, q))
    print(f"  MG Props. 8 & 10 + RS Prop. IV.3 (prime-power q) vs odd-prime MG baseline: {pp_wins}")

    # Spot-check even prime power q = 16 (d=13 odd -> 2*16=32; d=14 even -> 3*16=48)
    # F_16 = F_2[x]/(x^4 + x + 1), generator x
    irred16 = [1, 1, 0, 0, 1]
    def mul16(a, b):
        res = [0] * 7
        for i in range(4):
            for j in range(4):
                res[i + j] ^= a[i] & b[j]
        for deg in range(6, 3, -1):
            if res[deg]:
                for j in range(5):
                    res[deg - 4 + j] ^= irred16[j]
        return res[:4]
    pows16 = [[1, 0, 0, 0]]
    for _ in range(15):
        pows16.append(mul16(pows16[-1], [0, 1, 0, 0]))
    assert len({tuple(v) for v in pows16[:15]}) == 15
    check_map({"A": [13], "B": [2, 2, 2, 2, 2], "f": [[i % 2] + pows16[i] for i in range(13)]})
    check_map({"A": [14], "B": [3, 2, 2, 2, 2], "f": [[1 if i >= 7 else 0] + pows16[i] for i in range(14)]})
    print("  PASS even prime-power F_16 spot checks: d=13 -> 32, d=14 -> 48")

    # Check Roy-Scott Prop. IV.4 (q = 2d + 1 prime power, already published for d=35,39,44) on d <= 100
    sub_wins = []
    for d in range(14, 101):
        if is_prime_power(d) or is_prime_power(d + 1):
            continue
        q = 2 * d + 1
        if is_prime_power(q):
            p = least_odd_prime_ge(d - 1)
            mg = (2 if d % 2 else 3) * p
            assert q < mg
            sub_wins.append((d, mg, q))
    print(f"  Roy-Scott Prop. IV.4 (q=2d+1 prime power) verified instances (d<=100): {sub_wins}")
    return {"pp_instances": len(pp_wins), "rs_prop_iv4_instances_le_100": len(sub_wins)}


def stage5_exclude_20_24():
    print("\n=== Stage 5: Exact Exclusion of d=20 -> |B|=24 (All 3 Targets, Both Domains) ===")
    # Analytic involution check for Z_3 x Z_2^3
    g_c2cube = (3, 2, 2, 2)
    b2_size = prod(gcd(2, m) for m in g_c2cube)
    assert b2_size == 8 and 20 + b2_size == 28 > 24
    print("  PASS analytic exclusion: Z_3 x Z_2^3 has |B[2]|=8 => |B| >= 28 > 24")

    # Independent pure-Python verification of binary projections for Z_2 x Z_10 -> 24
    elems = list(product(range(2), range(10)))
    idx = {e: i for i, e in enumerate(elems)}
    add = [[idx[((a1 + b1) % 2, (a2 + b2) % 10)] for b1, b2 in elems] for a1, a2 in elems]
    neg = [idx[((-a1) % 2, (-a2) % 10)] for a1, a2 in elems]
    shifts, seen = [], set()
    for a in range(1, 20):
        if a in seen:
            continue
        seen.add(a); seen.add(neg[a])
        shifts.append((a, neg[a] == a))
    lo_tab = [[0] * 1024 for _ in range(20)]
    hi_tab = [[0] * 1024 for _ in range(20)]
    for a in range(1, 20):
        inv_r = [0] * 20
        for x in range(20):
            inv_r[add[x][a]] = x
        for m in range(1024):
            vl = vh = 0
            for b in range(10):
                if (m >> b) & 1:
                    vl |= 1 << inv_r[b]
                    vh |= 1 << inv_r[b + 10]
            lo_tab[a][m], hi_tab[a][m] = vl, vh
    raw_py = 0
    for w in range(6, 11):
        for comb in combinations(range(1, 20), w - 1):
            X = 1
            for bit in comb:
                X |= 1 << bit
            ok = True
            for a, is_inv in shifts:
                bc = (X ^ (lo_tab[a][X & 1023] | hi_tab[a][X >> 10])).bit_count()
                if is_inv:
                    if bc not in (10, 12):
                        ok = False; break
                else:
                    if bc not in (8, 10, 12):
                        ok = False; break
            if ok:
                raw_py += 1
    assert raw_py == 8323
    print(f"  PASS pure-Python cross-check A=Z_2xZ_10 binary projections: raw={raw_py}")

    # Compile and execute exclude_20_24.cpp in a fresh temporary directory
    src = SUBMISSION_DIR / "exclude_20_24.cpp"
    with tempfile.TemporaryDirectory() as td:
        exe = Path(td) / "exclude_20_24"
        subprocess.run(
            ["g++", "-O3", "-march=native", "-fopenmp", "-std=c++17", str(src), "-o", str(exe)],
            check=True,
        )
        res = subprocess.run([str(exe)], capture_output=True, text=True, check=True)
        for line in res.stdout.strip().splitlines():
            print("  " + line)
        assert "A=Z20 raw_bin=33707 canon=436 lifts4_C8=1256 lifts4_C4xC2=468 lifts8_C8=0 lifts8_C4xC2=0 pos_ctrl_cap4=1" in res.stdout
        assert "A=Z2xZ10 raw_bin=8323 canon=37 lifts4_C8=74 lifts4_C4xC2=4 lifts8_C8=0 lifts8_C4xC2=0 pos_ctrl_cap4=1" in res.stdout
    return {"Z20_lifts8": 0, "Z2xZ10_lifts8": 0, "Z2xZ10_raw_bin_py": raw_py}


def stage6_exclude_20_23(controls_only=False):
    print("\n=== Stage 6: Exact Exclusion of d=20 -> Z_23 (Both Domains) & Controls ===")
    src = SUBMISSION_DIR / "exclude_20_23.cpp"
    with tempfile.TemporaryDirectory() as td:
        exe = Path(td) / "exclude_20_23"
        subprocess.run(
            ["g++", "-O3", "-march=native", "-fopenmp", "-std=c++17", str(src), "-o", str(exe)],
            check=True,
        )
        cmd = [str(exe), "--controls-only"] if controls_only else [str(exe)]
        res = subprocess.run(cmd, capture_output=True, text=True, check=True)
        for line in res.stdout.strip().splitlines():
            print("  " + line)
        assert "CTRL Z12->Z13 thresh=18 found=1" in res.stdout
        assert "CTRL Z2xZ6->Z18 thresh=56 found=0" in res.stdout
        assert "CTRL Z2xZ6->Z19 thresh=40 found=1" in res.stdout
        assert "CTRL Z14->Z19 thresh=80 found=0" in res.stdout
        assert "CTRL Z14->Z20 thresh=142 found=1" in res.stdout
        assert "CTRL Z20->Z31_trace best_z=89 accepted=1" in res.stdout
        if not controls_only:
            assert "EXCLUDE23 A=Z2xZ10 thresh=60 found=0 nodes=64603754" in res.stdout
            assert "EXCLUDE23 A=Z20 thresh=60 found=0 nodes=94415570" in res.stdout
    return {"Z2xZ10_Z23_nodes": 64603754, "Z20_Z23_nodes": 94415570, "controls_only": controls_only}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--check-map", metavar="JSON", help="check a single d1u map (literal, path, or -)")
    modes.add_argument("--controls-only", action="store_true", help="skip the 55s d=20->Z23 full search")
    args = parser.parse_args()

    if args.check_map is not None:
        try:
            a, b, _ = check_map(load_map(args.check_map))
        except (ValueError, OSError, RecursionError) as exc:
            print(f"REJECT {exc}", file=sys.stderr)
            return 1
        print(f"PASS d1u | A={a} B={b} d={prod(a)} n={prod(b)}")
        return 0

    t0 = time.time()
    w = stage1_witnesses()
    neg_cnt = stage2_negative_controls()
    th1 = stage3_theorem1_cyclotomic()
    th34 = stage4_upper_bound_theorems()
    ex24 = stage5_exclude_20_24()
    ex23 = stage6_exclude_20_23(controls_only=args.controls_only)
    elapsed = round(time.time() - t0, 2)

    verdict = {
        "problem": "PC-90413",
        "status": "PASS",
        "elapsed_sec": elapsed,
        "independent_N20_lower_confirmed": 25 if not args.controls_only else None,
        "witnesses_verified": len(w),
        "odd_order_cyclic_target_witnesses": {
            "Z34_to_Z75": 75,
            "Z38_to_Z93": 93,
        },
        "noncyclic_domain_cyclic_target_separation": {
            "Z2xZ6_min_cyclic_Z19": 19,
        },
        "literature_construction_witnesses_verified": {
            "RS_Prop_IV_4_d35_Z71": 71,
            "RS_Prop_IV_4_d39_Z79": 79,
            "RS_Prop_IV_4_d44_Z89": 89,
            "RS_Prop_IV_4_d60_F121": 121,
            "RS_Prop_IV_4_d62_F125": 125,
            "MG_Props_8_10_RS_IV_3_d115_Z2xF121": 242,
            "MG_Props_8_10_RS_IV_3_d118_Z3xF121": 363,
        },
        "theorem1_ruled_out_even_le_200": th1["ruled_out_count"],
        "negative_controls_rejected": neg_cnt,
        "exclude_20_24": ex24,
        "exclude_20_23": ex23,
    }
    print("\nSUMMARY: Independent exclusions d=20->|B|=23,24 (N(20)>=25, confirming #3920 N(20)>=28) | Odd-order cyclic targets: 34->Z_75 (tie #3920 C75), 38->Z_93 (beats #3920 C95; #3920 holds cyclic Z_74=Z2xZ37 and Z_82=Z2xZ41 by CRT) | Z2xZ6 min cyclic Z_19 (none <=18) | Literature witnesses verified")
    print("VERDICT_JSON:", json.dumps(verdict, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
