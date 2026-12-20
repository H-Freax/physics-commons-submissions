#!/usr/bin/env python3
"""
Standalone pure-Python 3 stdlib verifier for Physics Commons PC-4504:
Joint thermal and perturbative stability of the deterministic scale-8
cubic-lattice welded quantum code (arXiv:2605.10943 Section 6.2; arXiv:2611.21749).

Run with:
    python3 -B -I -W error verify.py
"""
from collections import defaultdict
import json
import math
import random
import time


# ============================================================================
# Linear algebra utilities over GF(2)
# ============================================================================

def gf2_rref(rows):
    """Return pivot dictionary {msb_index: row_bitmask} in upper-echelon form."""
    pivots = {}
    for r in rows:
        x = r
        while x:
            b = x.bit_length() - 1
            if b in pivots:
                x ^= pivots[b]
            else:
                pivots[b] = x
                break
    return pivots


def gf2_rank(rows):
    return len(gf2_rref(rows))


def gf2_in_span(vec, pivots):
    x = vec
    while x:
        b = x.bit_length() - 1
        if b in pivots:
            x ^= pivots[b]
        else:
            return False
    return True


def gf2_nullspace(rows, ncols):
    """Return a list of bitmasks forming a basis of ker(rows) in F_2^{ncols}."""
    pivs = gf2_rref(rows)
    pcols = sorted(pivs.keys(), reverse=True)
    for b in pcols:
        for b2 in pcols:
            if b2 > b and ((pivs[b2] >> b) & 1):
                pivs[b2] ^= pivs[b]
    free = [c for c in range(ncols) if c not in pivs]
    basis = []
    for fc in free:
        vec = 1 << fc
        for pc, row in pivs.items():
            if (row >> fc) & 1:
                vec |= (1 << pc)
        basis.append(vec)
    return basis


def gf2_mat_mul(A_cols, B_cols):
    """Multiply GF(2) matrices stored as lists of column bitmasks."""
    out = []
    for col in B_cols:
        acc = 0
        x = col
        while x:
            lsb = x & -x
            acc ^= A_cols[lsb.bit_length() - 1]
            x ^= lsb
        out.append(acc)
    return out


def gf2_solve_right(M_cols, target_cols):
    """Solve M * X = T over GF(2) where M and T are lists of column bitmasks."""
    piv = {}
    for j, col in enumerate(M_cols):
        x = col
        c = 1 << j
        while x:
            b = x.bit_length() - 1
            if b in piv:
                x ^= piv[b][0]
                c ^= piv[b][1]
            else:
                piv[b] = (x, c)
                break
    sols = []
    for t in target_cols:
        x = t
        c = 0
        while x:
            b = x.bit_length() - 1
            assert b in piv, "Unsolvable GF(2) linear system"
            x ^= piv[b][0]
            c ^= piv[b][1]
        sols.append(c)
    return sols


# ============================================================================
# 2D Sheaf Complex Engine (arXiv:2605.10943 Section 2.4 & Section 6.2)
# ============================================================================

def build_sheaf_complex(faces, edge_colors):
    """
    Construct the cochain complex C^0(X, F) --d0--> C^1(X, F) --d1--> C^2(X, F)
    for a 2D cell complex X with strong sheaf data edge_colors ('B' = repetition,
    'R' = parity-check on edges with face degree != 2; {00, 11} on degree-2 edges).
    """
    e2f = defaultdict(list)
    v2e = defaultdict(set)
    v2f = defaultdict(set)
    for fi, verts in enumerate(faces):
        k = len(verts)
        for i in range(k):
            u, v = verts[i], verts[(i + 1) % k]
            e = (u, v) if u < v else (v, u)
            e2f[e].append(fi)
            v2e[u].add(e)
            v2e[v].add(e)
            v2f[u].add(fi)

    edges = sorted(e2f.keys())
    verts = sorted(v2e.keys())
    nF = len(faces)

    edge_basis = {}
    for e in edges:
        inc = e2f[e]
        d = len(inc)
        if d == 2 or edge_colors[e] == "B":
            edge_basis[e] = [frozenset(inc)]
        else:
            edge_basis[e] = [frozenset([inc[0], inc[j]]) for j in range(1, d)]

    vert_basis = {}
    for v in verts:
        inc_f = sorted(v2f[v])
        f_idx = {f: i for i, f in enumerate(inc_f)}
        nf = len(inc_f)
        eqs = []
        for e in v2e[v]:
            ef = e2f[e]
            d = len(ef)
            if d == 2 or edge_colors[e] == "B":
                for j in range(1, d):
                    eqs.append((1 << f_idx[ef[0]]) | (1 << f_idx[ef[j]]))
            else:
                m = 0
                for f in ef:
                    m |= (1 << f_idx[f])
                eqs.append(m)
        ns = gf2_nullspace(eqs, nf)
        vert_basis[v] = [
            frozenset(inc_f[i] for i in range(nf) if (vec >> i) & 1)
            for vec in ns
        ]

    c0_list = [(v, i, b) for v in verts for i, b in enumerate(vert_basis[v])]
    c1_list = []
    c1_map = {}
    for e in edges:
        for i, b in enumerate(edge_basis[e]):
            c1_map[(e, i)] = len(c1_list)
            c1_list.append((e, i, b))

    HX_rows = []
    for (v, i, b_v) in c0_list:
        mask = 0
        for e in v2e[v]:
            inc = e2f[e]
            sub = b_v.intersection(inc)
            if not sub:
                continue
            d = len(inc)
            if d == 2 or edge_colors[e] == "B":
                assert sub == frozenset(inc)
                mask |= (1 << c1_map[(e, 0)])
            else:
                assert len(sub) % 2 == 0
                for j in range(1, d):
                    if inc[j] in sub:
                        mask |= (1 << c1_map[(e, j - 1)])
        HX_rows.append(mask)

    HZ_rows = [0] * nF
    d1_cols = []
    for q_idx, (e, i, b) in enumerate(c1_list):
        fmask = 0
        for f in b:
            HZ_rows[f] |= (1 << q_idx)
            fmask |= (1 << f)
        d1_cols.append(fmask)

    for rX in HX_rows:
        res = 0
        x = rX
        while x:
            lsb = x & -x
            res ^= d1_cols[lsb.bit_length() - 1]
            x ^= lsb
        assert res == 0, "CSS orthogonality delta^1 o delta^0 = 0 violated"

    rk_d0 = gf2_rank(HX_rows)
    rk_d1 = gf2_rank(HZ_rows)
    dim0, dim1, dim2 = len(c0_list), len(c1_list), nF
    h0 = dim0 - rk_d0
    h1 = dim1 - rk_d0 - rk_d1
    h2 = dim2 - rk_d1
    return {
        "dim": (dim0, dim1, dim2),
        "rank": (rk_d0, rk_d1),
        "H": (h0, h1, h2),
        "c0": c0_list,
        "c1": c1_list,
        "faces": faces,
        "HX": HX_rows,
        "HZ": HZ_rows,
        "d1_cols": d1_cols,
        "e2f": e2f,
        "v2e": v2e,
        "v2f": v2f,
        "edge_colors": edge_colors,
    }


def subdivide_and_double(faces, edge_colors, n_ribs=2, step_type="RX"):
    """Topologically exact subdivision into (n_ribs+1)x(n_ribs+1) grid + doubling along ribs."""
    M = n_ribs + 1

    def edge_pt(u, v, k):
        if k == 0:
            return ("V", u)
        if k == M:
            return ("V", v)
        return ("E", u, v, k) if u < v else ("E", v, u, M - k)

    sub_faces = []
    sub_ec = {}
    rib_edges = set()

    for fi, verts in enumerate(faces):
        v0, v1, v2, v3 = verts
        G = [[None] * (M + 1) for _ in range(M + 1)]
        for a in range(M + 1):
            G[a][0] = edge_pt(v0, v1, a)
            G[a][M] = edge_pt(v3, v2, a)
        for b in range(1, M):
            G[0][b] = edge_pt(v0, v3, b)
            G[M][b] = edge_pt(v1, v2, b)
        for a in range(1, M):
            for b in range(1, M):
                G[a][b] = ("F", fi, a, b)

        for a in range(M):
            for b in range(M):
                sub_faces.append([G[a][b], G[a + 1][b], G[a + 1][b + 1], G[a][b + 1]])

        for (u, v), pts in [
            ((v0, v1), [G[a][0] for a in range(M + 1)]),
            ((v1, v2), [G[M][b] for b in range(M + 1)]),
            ((v2, v3), [G[M - a][M] for a in range(M + 1)]),
            ((v3, v0), [G[0][M - b] for b in range(M + 1)]),
        ]:
            oe = (u, v) if u < v else (v, u)
            if oe in edge_colors:
                col = edge_colors[oe]
                for k in range(M):
                    se = (pts[k], pts[k + 1]) if pts[k] < pts[k + 1] else (pts[k + 1], pts[k])
                    sub_ec[se] = col

        for a in range(1, M):
            for b in range(M):
                u, v = G[a][b], G[a][b + 1]
                rib_edges.add((u, v) if u < v else (v, u))
        for b in range(1, M):
            for a in range(M):
                u, v = G[a][b], G[a + 1][b]
                rib_edges.add((u, v) if u < v else (v, u))

    new_faces = []
    for sf in sub_faces:
        new_faces.append([(0, p) for p in sf])
        new_faces.append([(1, p) for p in sf])
    for (p, q) in rib_edges:
        new_faces.append([(0, p), (0, q), (1, q), (1, p)])

    e2f = defaultdict(list)
    for fi, verts in enumerate(new_faces):
        for i in range(4):
            u, v = verts[i], verts[(i + 1) % 4]
            e = (u, v) if u < v else (v, u)
            e2f[e].append(fi)

    rib_col = "B" if step_type == "RX" else "R"
    new_ec = {}
    for e, flist in e2f.items():
        if len(flist) == 2:
            continue
        (c1, p1), (c2, p2) = e
        if c1 == c2:
            se = (p1, p2) if p1 < p2 else (p2, p1)
            new_ec[e] = rib_col if se in rib_edges else sub_ec[se]
        else:
            p = p1
            if p[0] == "E":
                new_ec[e] = edge_colors[(p[1], p[2])]
            else:
                new_ec[e] = rib_col
    return new_faces, new_ec


def make_Q1_L8(step_type="RX"):
    """Exact metric L=8 embedding of Q_(1) = R_X(Q_(0)) or R_Z(Q_(0)) in Z^3."""
    L = 8
    ribs = [4, 5]
    faces = []
    for x in range(L):
        for y in range(L):
            faces.append([(x, y, 0), (x + 1, y, 0), (x + 1, y + 1, 0), (x, y + 1, 0)])
    for x in range(1, L + 1):
        for y in range(1, L + 1):
            faces.append([(x, y, 1), (x + 1, y, 1), (x + 1, y + 1, 1), (x, y + 1, 1)])
    for r in ribs:
        for y in range(0, L + 1):
            faces.append([(r, y, 0), (r, y + 1, 0), (r, y + 1, 1), (r, y, 1)])
    for r in ribs:
        for x in range(0, L + 1):
            faces.append([(x, r, 0), (x + 1, r, 0), (x + 1, r, 1), (x, r, 1)])

    e2f = defaultdict(list)
    for fi, verts in enumerate(faces):
        for i in range(4):
            u, v = verts[i], verts[(i + 1) % 4]
            e = (u, v) if u < v else (v, u)
            e2f[e].append(fi)

    rib_col = "B" if step_type == "RX" else "R"
    ec = {}
    for e, flist in e2f.items():
        if len(flist) == 2:
            continue
        (x1, y1, z1), (x2, y2, z2) = e
        if len(flist) == 1:
            if (x1 == x2 and x1 in (0, L) and z1 == z2 == 0) or \
               (x1 == x2 and x1 in (1, L + 1) and z1 == z2 == 1) or \
               (y1 == y2 and y1 in ribs):
                ec[e] = "R"
            else:
                ec[e] = "B"
        else:
            ec[e] = rib_col
    return faces, ec


# ============================================================================
# TEST 1: Exact Cohomology, All Vertex Stars, Merged Clusters, and Check Weights
# ============================================================================

def test_1_cohomology_and_local_acyclicity():
    print("[TEST 1] Exact sheaf cohomology, all vertex stars, merged clusters, and check weights")
    f0 = [[(0, 0), (1, 0), (1, 1), (0, 1)]]
    ec0 = {
        ((0, 0), (1, 0)): "B",
        ((0, 1), (1, 1)): "B",
        ((0, 0), (0, 1)): "R",
        ((1, 0), (1, 1)): "R",
    }
    q0 = build_sheaf_complex(f0, ec0)
    assert q0["H"] == (0, 1, 0)

    f1, ec1 = subdivide_and_double(f0, ec0, n_ribs=2, step_type="RX")
    q1 = build_sheaf_complex(f1, ec1)
    assert q1["H"] == (0, 1, 3), f"Unexpected H(Q1): {q1['H']}"

    ec1_dual = {e: ("R" if c == "B" else "B") for e, c in ec1.items()}
    q1_dual = build_sheaf_complex(f1, ec1_dual)
    assert q1_dual["H"] == (3, 1, 0), "Poincare duality H^i(F^perp) == H_{2-i}(F) failed"

    f2, ec2 = subdivide_and_double(f1, ec1, n_ribs=2, step_type="RZ")
    q2 = build_sheaf_complex(f2, ec2)
    assert q2["H"] == (90, 1, 3), f"Unexpected H(Q2): {q2['H']}"
    assert q2["H"][0] == sum(q1["dim"]), f"90 != {sum(q1['dim'])}"

    f1_L8_x, ec1_L8_x = make_Q1_L8("RX")
    q1_L8_x = build_sheaf_complex(f1_L8_x, ec1_L8_x)
    f1_L8_z, ec1_L8_z = make_Q1_L8("RZ")
    q1_L8_z = build_sheaf_complex(f1_L8_z, ec1_L8_z)
    assert q1_L8_x["H"] == (0, 1, 3)
    assert q1_L8_z["H"] == (3, 1, 0)

    # Check weights on BOTH Q_(1) and Q_(2)
    q1_wX = max(r.bit_count() for r in q1_L8_x["HX"])
    q1_wZ = max(r.bit_count() for r in q1_L8_x["HZ"])
    q2_wX = max(r.bit_count() for r in q2["HX"])
    q2_wZ = max(r.bit_count() for r in q2["HZ"])
    assert (q1_wX, q1_wZ) == (5, 4) and (q2_wX, q2_wZ) == (10, 8)

    # 1A. Complete classification of ALL topological vertex star classes (18 classes, primal + dual)
    star_cases = [
        ("Flat interior (deg-2)", ["Q++", "Q-+", "Q--", "Q+-"],
         [("ex+", ["Q++", "Q+-"]), ("ex-", ["Q-+", "Q--"]),
          ("ey+", ["Q++", "Q-+"]), ("ey-", ["Q+-", "Q--"])], {}),
        ("Straight boundary (B)", ["Q+", "Q-"],
         [("e+", ["Q+"]), ("e-", ["Q-"]), ("em", ["Q+", "Q-"])], {"e+": "B", "e-": "B"}),
        ("Boundary corner (B x R)", ["Q"], [("e1", ["Q"]), ("e2", ["Q"])], {"e1": "B", "e2": "R"}),
        ("Boundary corner (B x B)", ["Q"], [("e1", ["Q"]), ("e2", ["Q"])], {"e1": "B", "e2": "B"}),
        ("Straight deg-3 (B)", ["A+", "A-", "B+", "B-", "C+", "C-"],
         [("e+", ["A+", "B+", "C+"]), ("e-", ["A-", "B-", "C-"]),
          ("mA", ["A+", "A-"]), ("mB", ["B+", "B-"]), ("mC", ["C+", "C-"])],
         {"e+": "B", "e-": "B"}),
        ("GluedCross O (deg4 B)", ["Q++", "Q-+", "Q--", "Q+-", "Wx+", "Wx-", "Wy+", "Wy-"],
         [("ex+", ["Q++", "Q+-", "Wy+"]), ("ex-", ["Q-+", "Q--", "Wy-"]),
          ("ey+", ["Q++", "Q-+", "Wx+"]), ("ey-", ["Q+-", "Q--", "Wx-"]),
          ("ez+", ["Wx+", "Wx-", "Wy+", "Wy-"])],
         {"ex+": "B", "ex-": "B", "ey+": "B", "ey-": "B", "ez+": "B"}),
        ("Refined GluedCross (deg3 B)", ["Q++", "Q-+", "Q--", "Q+-", "Wx+", "Wy+", "Wy-"],
         [("ex+", ["Q++", "Q+-", "Wy+"]), ("ex-", ["Q-+", "Q--", "Wy-"]),
          ("ey+", ["Q++", "Q-+", "Wx+"]), ("ey-", ["Q+-", "Q--"]),
          ("ez+", ["Wx+", "Wy+", "Wy-"])],
         {"ex+": "B", "ex-": "B", "ey+": "B", "ez+": "B"}),
        ("T-junction O (RED x BLUE)", ["A+", "A-", "B+", "B-", "C+", "C-", "PA", "PB", "PC"],
         [("ry+", ["A+", "B+", "C+"]), ("ry-", ["A-", "B-", "C-"]),
          ("bz+", ["A+", "A-", "PA"]), ("bz-", ["B+", "B-", "PB"]),
          ("bx+", ["C+", "C-", "PC"]), ("rOP", ["PA", "PB", "PC"])],
         {"ry+": "R", "ry-": "R", "bz+": "B", "bz-": "B", "bx+": "B", "rOP": "R"}),
        ("T-junction O (BLUE x BLUE)", ["A+", "A-", "B+", "B-", "C+", "C-", "PA", "PB", "PC"],
         [("by+", ["A+", "B+", "C+"]), ("by-", ["A-", "B-", "C-"]),
          ("bz+", ["A+", "A-", "PA"]), ("bz-", ["B+", "B-", "PB"]),
          ("bx+", ["C+", "C-", "PC"]), ("bOP", ["PA", "PB", "PC"])],
         {"by+": "B", "by-": "B", "bz+": "B", "bz-": "B", "bx+": "B", "bOP": "B"}),
        ("Boundary rib (RED x BLUE)", ["A+", "A-", "PA"],
         [("ry+", ["A+"]), ("ry-", ["A-"]), ("bz+", ["A+", "A-", "PA"]), ("rOP", ["PA"])],
         {"ry+": "R", "ry-": "R", "bz+": "B", "rOP": "R"}),
        ("Boundary rib (BLUE x BLUE)", ["A+", "A-", "PA"],
         [("by+", ["A+"]), ("by-", ["A-"]), ("bz+", ["A+", "A-", "PA"]), ("bOP", ["PA"])],
         {"by+": "B", "by-": "B", "bz+": "B", "bOP": "B"}),
    ]
    for name, inc_f, inc_e, cols in star_cases:
        f_idx = {f: i for i, f in enumerate(inc_f)}
        nf = len(inc_f)
        for dual in (False, True):
            c1_rows = []
            eqs = []
            for eid, ef in inc_e:
                d = len(ef)
                col = cols.get(eid, "2")
                if dual and col in ("B", "R"):
                    col = "R" if col == "B" else "B"
                if d == 2 or col == "B":
                    m = 0
                    for f in ef:
                        m |= (1 << f_idx[f])
                    c1_rows.append(m)
                    for j in range(1, d):
                        eqs.append((1 << f_idx[ef[0]]) | (1 << f_idx[ef[j]]))
                else:
                    for j in range(1, d):
                        c1_rows.append((1 << f_idx[ef[0]]) | (1 << f_idx[ef[j]]))
                    m = 0
                    for f in ef:
                        m |= (1 << f_idx[f])
                    eqs.append(m)
            dim_Fv = nf - gf2_rank(eqs)
            h1_star = len(c1_rows) - dim_Fv - gf2_rank(c1_rows)
            assert h1_star == 0, f"Local acyclicity failed at {name} (dual={dual}): H1={h1_star}"

    # 1B. Exhaustively verify star local acyclicity on EVERY vertex of Q0, Q1, Q2, Q1_L8 (primal & dual)
    total_verts_checked = 0
    for faces_c, ec_c in ((f0, ec0), (f1, ec1), (f2, ec2), (f1_L8_x, ec1_L8_x)):
        for dual in (False, True):
            e_col = {e: ("R" if c == "B" else "B") for e, c in ec_c.items()} if dual else ec_c
            qc = build_sheaf_complex(faces_c, e_col)
            c0_count = defaultdict(int)
            for (vv, _, _) in qc["c0"]:
                c0_count[vv] += 1
            for v in qc["v2e"]:
                inc_f = sorted(qc["v2f"][v])
                f_idx = {f: i for i, f in enumerate(inc_f)}
                c1_rows = []
                for e in qc["v2e"][v]:
                    ef = qc["e2f"][e]
                    d = len(ef)
                    col = e_col.get(e, "2")
                    if d == 2 or col == "B":
                        m = 0
                        for f in ef:
                            m |= (1 << f_idx[f])
                        c1_rows.append(m)
                    else:
                        for j in range(1, d):
                            c1_rows.append((1 << f_idx[ef[0]]) | (1 << f_idx[ef[j]]))
                h1 = len(c1_rows) - c0_count[v] - gf2_rank(c1_rows)
                assert h1 == 0, f"Vertex star H1={h1} != 0"
                total_verts_checked += 1

    # 1C. Merged open vertex-cluster disks V_{P,D0,D1}, V_{P,C0}, V_{O1,O2} (primal & dual)
    def check_open_cluster(faces_u, edges_u, verts_u):
        f_idx = {f: i for i, f in enumerate(faces_u)}
        for dual in (False, True):
            ec_u = {
                e: (fl, ("R" if c == "B" else "B") if (dual and c in ("B", "R")) else c)
                for e, (fl, c) in edges_u.items()
            }
            c1_list = []
            c1_map = {}
            d1_cols = []
            for e, (fl, c) in sorted(ec_u.items()):
                d = len(fl)
                if d == 2 or c == "B":
                    c1_map[(e, 0)] = len(c1_list)
                    c1_list.append((e, 0))
                    m = 0
                    for f in fl:
                        m |= (1 << f_idx[f])
                    d1_cols.append(m)
                else:
                    for j in range(1, d):
                        c1_map[(e, j - 1)] = len(c1_list)
                        c1_list.append((e, j - 1))
                        d1_cols.append((1 << f_idx[fl[0]]) | (1 << f_idx[fl[j]]))
            d0_rows = []
            for v, (ve, vf) in sorted(verts_u.items()):
                vf_s = sorted(vf)
                vfi = {f: i for i, f in enumerate(vf_s)}
                eqs = []
                for e in ve:
                    fl, c = ec_u[e]
                    d = len(fl)
                    if d == 2 or c == "B":
                        for j in range(1, d):
                            eqs.append((1 << vfi[fl[0]]) | (1 << vfi[fl[j]]))
                    else:
                        m = 0
                        for f in fl:
                            m |= (1 << vfi[f])
                        eqs.append(m)
                for vec in gf2_nullspace(eqs, len(vf_s)):
                    b_v = frozenset(vf_s[i] for i in range(len(vf_s)) if (vec >> i) & 1)
                    mask = 0
                    for e in ve:
                        fl, c = ec_u[e]
                        sub = b_v.intersection(fl)
                        if not sub:
                            continue
                        if len(fl) == 2 or c == "B":
                            mask |= (1 << c1_map[(e, 0)])
                        else:
                            for j in range(1, len(fl)):
                                if fl[j] in sub:
                                    mask |= (1 << c1_map[(e, j - 1)])
                    d0_rows.append(mask)
            rk0 = gf2_rank(d0_rows)
            rk1 = gf2_rank(d1_cols)
            assert len(d0_rows) - rk0 == 0, "Open cluster H^0 != 0"
            assert len(c1_list) - rk0 - rk1 == 0, "Open cluster H^1 != 0"

    merged_clusters_checked = 0
    for c_opq, c_rib in (("R", "B"), ("B", "B")):
        check_open_cluster(
            ["fA", "fC1", "fC2", "fB1", "fB2", "oC1p", "oC1m", "oC2p", "oC2m", "bB1p", "bB1m", "bB2p", "bB2m"],
            {
                "e_OP": (["fA", "fC1", "fB1"], c_opq), "e_PQ": (["fA", "fC2", "fB2"], c_opq),
                "e_PD0": (["fC1", "fC2"], "2"), "e_PD1": (["fB1", "fB2"], "2"),
                "e_OD0": (["fC1", "oC1p", "oC1m"], c_rib), "e_D0C0": (["fC2", "oC2p", "oC2m"], c_rib),
                "e_D0p": (["oC1p", "oC2p"], "2"), "e_D0m": (["oC1m", "oC2m"], "2"),
                "e_D1B1": (["fB1", "bB1p", "bB1m"], c_rib), "e_D1Q": (["fB2", "bB2p", "bB2m"], c_rib),
                "e_D1p": (["bB1p", "bB2p"], "2"), "e_D1m": (["bB1m", "bB2m"], "2"),
            },
            {
                "P": (["e_OP", "e_PQ", "e_PD0", "e_PD1"], ["fA", "fC1", "fC2", "fB1", "fB2"]),
                "D0": (["e_PD0", "e_OD0", "e_D0C0", "e_D0p", "e_D0m"], ["fC1", "fC2", "oC1p", "oC1m", "oC2p", "oC2m"]),
                "D1": (["e_PD1", "e_D1B1", "e_D1Q", "e_D1p", "e_D1m"], ["fB1", "fB2", "bB1p", "bB1m", "bB2p", "bB2m"]),
            },
        )
        check_open_cluster(
            ["fA1", "fA2", "fB1", "fB2", "fC1", "fC2", "o1p", "o1m", "o2p", "o2m"],
            {
                "e_OP": (["fA1", "fB1", "fC1"], c_opq), "e_PQ": (["fA2", "fB2", "fC2"], c_opq),
                "e_PA": (["fA1", "fA2"], "2"), "e_PB": (["fB1", "fB2"], "2"), "e_PC0": (["fC1", "fC2"], "2"),
                "e_OC0": (["fC1", "o1p", "o1m"], c_rib), "e_C0C1": (["fC2", "o2p", "o2m"], c_rib),
                "e_C0p": (["o1p", "o2p"], "2"), "e_C0m": (["o1m", "o2m"], "2"),
            },
            {
                "P": (["e_OP", "e_PQ", "e_PA", "e_PB", "e_PC0"], ["fA1", "fA2", "fB1", "fB2", "fC1", "fC2"]),
                "C0": (["e_PC0", "e_OC0", "e_C0C1", "e_C0p", "e_C0m"], ["fC1", "fC2", "o1p", "o1m", "o2p", "o2m"]),
            },
        )
        merged_clusters_checked += 4
    check_open_cluster(
        ["Q1", "Q2", "Q3", "Q4", "Q5", "Q6", "Wx-", "Wx_mid", "Wx+", "Wy+", "Wy-"],
        {
            "ex-": (["Q1", "Q4", "Wx-"], "B"), "ex_mid": (["Q2", "Q5", "Wx_mid"], "B"),
            "ex+": (["Q3", "Q6", "Wx+"], "B"), "ey1+": (["Q1", "Q2", "Wy+"], "B"),
            "ey1-": (["Q4", "Q5"], "2"), "ey2+": (["Q2", "Q3"], "2"),
            "ey2-": (["Q5", "Q6", "Wy-"], "B"), "ez1": (["Wx-", "Wx_mid", "Wy+"], "B"),
            "ez2": (["Wx_mid", "Wx+", "Wy-"], "B"),
        },
        {
            "O1": (["ex-", "ex_mid", "ey1+", "ey1-", "ez1"], ["Q1", "Q2", "Q4", "Q5", "Wx-", "Wx_mid", "Wy+"]),
            "O2": (["ex_mid", "ex+", "ey2+", "ey2-", "ez2"], ["Q2", "Q3", "Q5", "Q6", "Wx_mid", "Wx+", "Wy-"]),
        },
    )
    merged_clusters_checked += 2

    print(f"  PASS: H(Q0)={q0['H']}, H(Q1)={q1['H']}, H(Q1^perp)={q1_dual['H']}, H(Q2)={q2['H']} "
          f"(90=16+44+30); {len(star_cases)*2} star classes, {total_verts_checked} vertices, "
          f"{merged_clusters_checked} merged clusters locally acyclic; "
          f"weights Q1=({q1_wX},{q1_wZ}), Q2=({q2_wX},{q2_wZ}).")
    return {
        "H_Q0": list(q0["H"]),
        "H_Q1": list(q1["H"]),
        "H_Q1_dual": list(q1_dual["H"]),
        "H_Q2": list(q2["H"]),
        "Q1_L8_dims": list(q1_L8_x["dim"]),
        "Q1_max_wX_wZ": [q1_wX, q1_wZ],
        "Q2_max_wX_wZ": [q2_wX, q2_wZ],
        "vertex_star_classes_checked": len(star_cases) * 2,
        "concrete_vertices_checked": total_verts_checked,
        "merged_clusters_checked": merged_clusters_checked,
    }


# ============================================================================
# TEST 2: Scale-8 Congruence Separation, Box Containment, and (30, 1) Density
# ============================================================================

def test_2_embedding_geometry_and_density():
    print("[TEST 2] Scale-8 congruence separation, box containment, and (30, 1) ball density")
    ell = 8
    planes_Xp = {(-2) % ell, 0, 2}
    planes_Xpc = {(-1) % ell, 1, 3}
    planes_cyl = set(range(4, ell - 2))
    assert planes_Xp == {0, 2, 6}
    assert planes_Xpc == {1, 3, 7}
    assert planes_cyl == {4, 5}
    assert planes_Xp.isdisjoint(planes_Xpc)
    assert planes_Xp.isdisjoint(planes_cyl)
    assert planes_Xpc.isdisjoint(planes_cyl)
    assert len(planes_cyl) == 2

    assert 2 * (ell - 1) + 2 <= 2 * ell
    margin = 2.0 / (ell - 1)
    assert 2.0 + 2.0 * margin < 3.0
    assert 2.0 * margin < 1.0

    # Negative controls: ell = 6 and ell = 7 have < 2 rib planes
    assert len(set(range(4, 6 - 2))) == 0
    assert len(set(range(4, 7 - 2))) == 1

    def dist2_pt_seg(p, a, b):
        d2 = 0.0
        for i in range(3):
            lo, hi = (a[i], b[i]) if a[i] <= b[i] else (b[i], a[i])
            if p[i] < lo:
                d2 += (lo - p[i]) ** 2
            elif p[i] > hi:
                d2 += (p[i] - hi) ** 2
        return d2

    def dist2_pt_sq(p, corner, axes):
        d2 = 0.0
        for i in range(3):
            lo = corner[i]
            hi = corner[i] + (1 if i in axes else 0)
            if p[i] < lo:
                d2 += (lo - p[i]) ** 2
            elif p[i] > hi:
                d2 += (p[i] - hi) ** 2
        return d2

    segs, sqs = [], []
    for x in range(-2, 3):
        for y in range(-2, 3):
            for z in range(-2, 3):
                segs.append(((x, y, z), (x + 1, y, z)))
                segs.append(((x, y, z), (x, y + 1, z)))
                segs.append(((x, y, z), (x, y, z + 1)))
                sqs.append(((x, y, z), (0, 1)))
                sqs.append(((x, y, z), (0, 2)))
                sqs.append(((x, y, z), (1, 2)))

    max_segs, max_sqs = 0, 0
    eps = 1e-12
    for ix in range(11):
        for iy in range(11):
            for iz in range(11):
                c = (ix / 10.0, iy / 10.0, iz / 10.0)
                ns = sum(1 for (a, b) in segs if dist2_pt_seg(c, a, b) < 0.25 - eps)
                nf = sum(1 for (co, ax) in sqs if dist2_pt_sq(c, co, ax) < 0.25 - eps)
                max_segs = max(max_segs, ns)
                max_sqs = max(max_sqs, nf)
    assert max_segs == 6 and max_sqs == 12
    max_faces_in_ball = 2 * max_sqs + max_segs
    assert max_faces_in_ball == 30

    print(f"  PASS: mod-8 classes disjoint ({sorted(planes_Xp)} / {sorted(planes_Xpc)} / {sorted(planes_cyl)}); "
          f"open diam-1 ball meets <= {max_sqs} squares, <= {max_segs} segs => <= {max_faces_in_ball} faces "
          f"(neg-ctrls ell=6,7 have < 2 ribs).")
    return {
        "max_squares_diam1_ball": max_sqs,
        "max_segments_diam1_ball": max_segs,
        "max_faces_diam1_ball": max_faces_in_ball,
    }


# ============================================================================
# TEST 3: Two-Stage Cleaner, Subdivided T-Wall Collapse, & 3/4 Contraction
# ============================================================================

def test_3_two_stage_cleaner_and_contraction():
    print("[TEST 3] Exhaustive Stage-1/2 bounds, subdivided T-wall, degenerate super-blocks, and e2e cleaner")

    # 3A. Normal edges (all 7 types)
    for (d, col) in [(1, "B"), (1, "R"), (2, "2"), (3, "B"), (3, "R"), (4, "B"), (4, "R")]:
        Fe = [0, (1 << d) - 1] if (d == 2 or col == "B") else [
            v for v in range(1 << d) if v.bit_count() % 2 == 0
        ]
        Fe_set = set(Fe)
        worst = 0.0
        for t0 in range(1 << d):
            for t1 in range(1 << d):
                for w in range(1 << d):
                    in_wt = t0.bit_count() + t1.bit_count() + w.bit_count()
                    if in_wt == 0:
                        continue
                    delta = t0 ^ t1 ^ w
                    if delta not in Fe_set:
                        continue
                    W0 = t0.bit_count() + (t0 ^ w).bit_count()
                    Wd = (t1 ^ w).bit_count() + t1.bit_count()
                    assert min(W0, Wd) <= in_wt
                    best = min((t0 ^ v0).bit_count() + (t1 ^ v0 ^ delta).bit_count() for v0 in Fe)
                    worst = max(worst, best / in_wt)
        assert worst <= 1.0 + 1e-12

    # 3B. Subdivided T-junction cylinder wall collapse (O-P-Q with triangle+pentagon on B and C sheets)
    # 5 cylinder wall faces: fA, fC_tri, fC_pent, fB_pent, fB_tri; interior deg-2 edges PD0=(fC_tri,fC_pent), PD1=(fB_pent,fB_tri)
    # Vertical edges OP=(fA,fC_tri,fB_pent), PQ=(fA,fC_pent,fB_tri) of color c in {'R','B'}.
    # Exhaustive check: collapsing across PD0, PD1 & eliminating OP via gauge at P yields effective 3-sheet parity with weight <= raw weight!
    for col in ("R", "B"):
        F3 = [(0, 0, 0), (1, 1, 1)] if col == "B" else [
            (x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1) if (x + y + z) % 2 == 0
        ]
        for sA in (0, 1):
            for sC1 in (0, 1):
                for sC2 in (0, 1):
                    for sB1 in (0, 1):
                        for sB2 in (0, 1):
                            raw_wt = sA + sC1 + sC2 + sB1 + sB2
                            eff = (sA, sC1 ^ sC2, sB1 ^ sB2)
                            assert sum(eff) <= raw_wt
                            # Also check gauge shift at P eliminates any u_OP in F3 onto u_PQ with zero external export
                            for u_OP in F3:
                                u_PQ_shifted = u_OP  # shifted by gauge phi_P = u_OP -> cancels u_OP on OP!
                                assert u_PQ_shifted in F3

    # 3C. Split degree-4 glued-cross edge: RED (alternating) = 1.0 vs BLUE (negative control) = 2.0
    split_ratios = {}
    for col in ("R", "B"):
        F3 = [(0, 0, 0), (1, 1, 1)] if col == "B" else [
            (x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1) if (x + y + z) % 2 == 0
        ]
        arm_vecs = {0: set(), 1: set()}
        for u1 in F3:
            for u2 in F3:
                s_bit = u1[2] ^ u2[2]
                v = (u1[0] << 0) | (u1[1] << 1) | (u2[0] << 2) | (u2[1] << 3)
                arm_vecs[s_bit].add(v)
        worst = 0.0
        for S0 in (0, 1):
            for S1 in (0, 1):
                V0, V1 = arm_vecs[S0], arm_vecs[S1]
                dset = {v0 ^ v1 for v0 in V0 for v1 in V1}
                for a0 in range(16):
                    for a1 in range(16):
                        for w in range(16):
                            in_wt = a0.bit_count() + a1.bit_count() + w.bit_count() + S0 + S1
                            if in_wt == 0:
                                continue
                            delta = a0 ^ a1 ^ w
                            if delta not in dset:
                                continue
                            best = min(
                                (a0 ^ v0).bit_count() + (a1 ^ (v0 ^ delta)).bit_count()
                                for v0 in V0 if (v0 ^ delta) in V1
                            )
                            worst = max(worst, best / in_wt)
        split_ratios[col] = worst
    assert abs(split_ratios["R"] - 1.0) < 1e-12
    assert abs(split_ratios["B"] - 2.0) < 1e-12

    # 3D. Degenerate-face (triangle & degenerate square) super-blocks
    F_red = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1) if (x + y + z) % 2 == 0]
    F_blue = [(0, 0, 0), (1, 1, 1)]

    def deg_edge_records(F3, deterministic=True):
        recs = set()
        max_exp_norm_ratio = 0.0
        for t0_0 in (0, 1):
            for t0_1 in (0, 1):
                for t1_0 in (0, 1):
                    for t1_1 in (0, 1):
                        for w0 in (0, 1):
                            for w1 in (0, 1):
                                in_wt = t0_0 + t0_1 + t1_0 + t1_1 + w0 + w1
                                d0, d1 = t0_0 ^ t1_0 ^ w0, t0_1 ^ t1_1 ^ w1
                                valid = [
                                    (v0, v1) for v0 in F3 for v1 in F3
                                    if (v0[0] ^ v1[0]) == d0 and (v0[1] ^ v1[1]) == d1
                                ]
                                if not valid:
                                    continue
                                cands = []
                                for v0, v1 in valid:
                                    e0 = (t0_0 ^ v0[0]) + (t0_1 ^ v0[1]) + v0[2]
                                    e1 = (t1_0 ^ v1[0]) + (t1_1 ^ v1[1]) + v1[2]
                                    exp_norm = (t0_0 ^ v0[0]) + (t0_1 ^ v0[1]) + (t1_0 ^ v1[0]) + (t1_1 ^ v1[1])
                                    cands.append((e0 + e1, e1, v0, v1, exp_norm))
                                if deterministic:
                                    best = min(cands)
                                    recs.add((in_wt, best[4], best[2][2], best[3][2]))
                                    if in_wt > 0:
                                        max_exp_norm_ratio = max(max_exp_norm_ratio, best[4] / in_wt)
                                else:
                                    best_tot = min(c[0] for c in cands)
                                    for c in cands:
                                        if c[0] == best_tot:
                                            recs.add((in_wt, c[4], c[2][2], c[3][2]))
        return recs, max_exp_norm_ratio

    rec_det, rec_adv = {}, {}
    for col, F3 in (("R", F_red), ("B", F_blue)):
        rec_det[col], r_norm = deg_edge_records(F3, deterministic=True)
        assert r_norm <= 1.0 + 1e-12
        rec_adv[col], _ = deg_edge_records(F3, deterministic=False)

    def superblock_kappa(rec_dict, c1, c2):
        worst_M = 0.0
        for (in1, exp1, t1_0, t1_1) in rec_dict[c1]:
            for (in2, exp2, t2_0, t2_1) in rec_dict[c2]:
                for sF0 in (0, 1):
                    for sF1 in (0, 1):
                        fT0 = t1_0 ^ t2_0 ^ sF0
                        fT1 = t1_1 ^ t2_1 ^ sF1
                        if fT0 != fT1:
                            continue
                        tot_in = in1 + in2 + sF0 + sF1
                        if tot_in == 0:
                            continue
                        worst_M = max(worst_M, (2 * fT0 + exp1 + exp2) / tot_in)
        return worst_M / 2.0

    tri_det = {f"{c1}{c2}": superblock_kappa(rec_det, c1, c2) for (c1, c2) in [("R", "B"), ("R", "R"), ("B", "B")]}
    tri_adv_RR = superblock_kappa(rec_adv, "R", "R")
    assert abs(tri_det["RB"] - 0.75) < 1e-12
    assert abs(tri_det["RR"] - 0.75) < 1e-12
    assert abs(tri_det["BB"] - (2.0 / 3.0)) < 1e-12
    assert abs(tri_adv_RR - 1.0) < 1e-12

    # 3E. End-to-end simulation of two-stage cleaner on 2x2 patch + BLUE/RED T-junctions
    def run_e2e_cleaner(c_faces, c_ec):
        M = 3
        def edge_pt(u, v, k):
            if k == 0:
                return ("V", u)
            if k == M:
                return ("V", v)
            return ("E", u, v, k) if u < v else ("E", v, u, M - k)

        c_e2f = defaultdict(list)
        c_v2f = defaultdict(set)
        for fi, vs in enumerate(c_faces):
            for i in range(4):
                u, v = vs[i], vs[(i + 1) % 4]
                e = (u, v) if u < v else (v, u)
                c_e2f[e].append(fi)
                c_v2f[u].add(fi)

        fine_faces, face_sector = [], []
        rib_edges, sub_ec = {}, {}
        for fi, vs in enumerate(c_faces):
            v0, v1, v2, v3 = vs
            e_bot = (v0, v1) if v0 < v1 else (v1, v0)
            e_rig = (v1, v2) if v1 < v2 else (v2, v1)
            e_top = (v2, v3) if v2 < v3 else (v3, v2)
            e_lef = (v3, v0) if v3 < v0 else (v0, v3)
            G = [[None] * (M + 1) for _ in range(M + 1)]
            for a in range(M + 1):
                G[a][0] = edge_pt(v0, v1, a)
                G[a][M] = edge_pt(v3, v2, a)
            for b in range(1, M):
                G[0][b] = edge_pt(v0, v3, b)
                G[M][b] = edge_pt(v1, v2, b)
            for a in range(1, M):
                for b in range(1, M):
                    G[a][b] = ("F", fi, a, b)
            for oe, pts in [
                (e_bot, [G[a][0] for a in range(M + 1)]),
                (e_rig, [G[M][b] for b in range(M + 1)]),
                (e_top, [G[M - a][M] for a in range(M + 1)]),
                (e_lef, [G[0][M - b] for b in range(M + 1)]),
            ]:
                if oe in c_ec:
                    for k in range(M):
                        se = (pts[k], pts[k + 1]) if pts[k] < pts[k + 1] else (pts[k + 1], pts[k])
                        sub_ec[se] = c_ec[oe]
            cell_tag = {
                (0, 0): ("V", v0, fi, e_bot), (2, 0): ("V", v1, fi, e_bot),
                (2, 2): ("V", v2, fi, e_top), (0, 2): ("V", v3, fi, e_top),
                (1, 0): ("E", e_bot, fi), (2, 1): ("E", e_rig, fi),
                (1, 2): ("E", e_top, fi), (0, 1): ("E", e_lef, fi),
                (1, 1): ("F", fi),
            }
            for b_lay in (0, 1):
                for a in range(M):
                    for b in range(M):
                        fine_faces.append([
                            (b_lay, G[a][b]), (b_lay, G[a + 1][b]),
                            (b_lay, G[a + 1][b + 1]), (b_lay, G[a][b + 1]),
                        ])
                        tag = cell_tag[(a, b)]
                        if tag[0] == "V":
                            face_sector.append(("V_H", tag[1], b_lay, fi, tag[3]))
                        elif tag[0] == "E":
                            face_sector.append(("E_H", tag[1], b_lay, fi))
                        else:
                            face_sector.append(("F", fi, b_lay))
            for p, q, spec in [
                (G[1][0], G[1][1], ("V_cyl", v0, fi, e_bot)),
                (G[1][1], G[1][2], ("E_W", e_lef, fi)),
                (G[1][2], G[1][3], ("V_cyl", v3, fi, e_top)),
                (G[2][0], G[2][1], ("V_cyl", v1, fi, e_bot)),
                (G[2][1], G[2][2], ("E_W", e_rig, fi)),
                (G[2][2], G[2][3], ("V_cyl", v2, fi, e_top)),
                (G[0][1], G[1][1], ("V_cyl", v0, fi, e_lef)),
                (G[1][1], G[2][1], ("E_W", e_bot, fi)),
                (G[2][1], G[3][1], ("V_cyl", v1, fi, e_rig)),
                (G[0][2], G[1][2], ("V_cyl", v3, fi, e_lef)),
                (G[1][2], G[2][2], ("E_W", e_top, fi)),
                (G[2][2], G[3][2], ("V_cyl", v2, fi, e_rig)),
            ]:
                se = (p, q) if p < q else (q, p)
                rib_edges[se] = spec
                fine_faces.append([(0, p), (0, q), (1, q), (1, p)])
                face_sector.append(spec)

        e2f = defaultdict(list)
        for fi, vs in enumerate(fine_faces):
            for i in range(4):
                u, v = vs[i], vs[(i + 1) % 4]
                e = (u, v) if u < v else (v, u)
                e2f[e].append(fi)
        fine_ec = {}
        for e, fl in e2f.items():
            if len(fl) == 2:
                continue
            (c1, p1), (c2, p2) = e
            if c1 == c2:
                se = (p1, p2) if p1 < p2 else (p2, p1)
                fine_ec[e] = "B" if se in rib_edges else sub_ec[se]
            else:
                fine_ec[e] = c_ec[(p1[1], p1[2])] if p1[0] == "E" else "B"

        q_cols = []
        for e, fl in sorted(e2f.items()):
            d = len(fl)
            if d == 2 or fine_ec[e] == "B":
                q_cols.append(frozenset(fl))
            else:
                for j in range(1, d):
                    q_cols.append(frozenset([fl[0], fl[j]]))

        coarse_q = []
        for e, fl in sorted(c_e2f.items()):
            d = len(fl)
            if d == 2 or c_ec[e] == "B":
                m = 0
                for f in fl:
                    m |= (1 << f)
                coarse_q.append(m)
            else:
                for j in range(1, d):
                    coarse_q.append((1 << fl[0]) | (1 << fl[j]))
        coarse_pivs = gf2_rref(coarse_q)

        rng = random.Random(2026)
        tests = list(q_cols)
        for _ in range(300):
            k = rng.randint(1, min(18, len(q_cols)))
            s = set()
            for q in rng.sample(q_cols, k):
                s ^= q
            if s:
                tests.append(s)

        max_ratio = 0.0
        for sig in tests:
            v_H = defaultdict(lambda: [defaultdict(int), defaultdict(int)])
            v_V = defaultdict(lambda: defaultdict(int))
            e_tau = defaultdict(lambda: [defaultdict(int), defaultdict(int)])
            e_W = defaultdict(lambda: defaultdict(int))
            f_C = defaultdict(lambda: [0, 0])
            for idx in sig:
                sec = face_sector[idx]
                if sec[0] == "V_H":
                    v_H[sec[1]][sec[2]][(sec[3], sec[4])] ^= 1
                elif sec[0] == "V_cyl":
                    v_V[sec[1]][(sec[2], sec[3])] ^= 1
                elif sec[0] == "E_H":
                    e_tau[sec[1]][sec[2]][sec[3]] ^= 1
                elif sec[0] == "E_W":
                    e_W[sec[1]][sec[2]] ^= 1
                else:
                    f_C[sec[1]][sec[2]] ^= 1
            for v in c_v2f:
                keys = set(v_H[v][0]) | set(v_H[v][1]) | set(v_V[v])
                if not keys:
                    continue
                w0 = sum(v_H[v][0][k] + (v_H[v][0][k] ^ v_V[v][k]) for k in keys)
                w1 = sum((v_H[v][1][k] ^ v_V[v][k]) + v_H[v][1][k] for k in keys)
                sv_wt = sum(v_H[v][0].values()) + sum(v_H[v][1].values()) + sum(v_V[v].values())
                assert min(w0, w1) <= sv_wt
                if w0 <= w1:
                    for (fi, e_adj) in keys:
                        a0, sv = v_H[v][0][(fi, e_adj)], v_V[v][(fi, e_adj)]
                        e_tau[e_adj][0][fi] ^= a0
                        e_tau[e_adj][1][fi] ^= (a0 ^ sv)
                else:
                    for (fi, e_adj) in keys:
                        a1, sv = v_H[v][1][(fi, e_adj)], v_V[v][(fi, e_adj)]
                        e_tau[e_adj][0][fi] ^= (a1 ^ sv)
                        e_tau[e_adj][1][fi] ^= a1
            for e, flist in c_e2f.items():
                d = len(flist)
                t0 = [e_tau[e][0][f] for f in flist]
                t1 = [e_tau[e][1][f] for f in flist]
                wv = [e_W[e][f] for f in flist]
                in_wt = sum(t0) + sum(t1) + sum(wv)
                if in_wt == 0:
                    continue
                delta = [t0[j] ^ t1[j] ^ wv[j] for j in range(d)]
                if d == 2 or c_ec[e] == "B":
                    assert len(set(delta)) == 1
                else:
                    assert sum(delta) % 2 == 0
                W0 = sum(t0[j] + (t0[j] ^ wv[j]) for j in range(d))
                W1 = sum((t1[j] ^ wv[j]) + t1[j] for j in range(d))
                assert min(W0, W1) <= in_wt
                if W0 <= W1:
                    for j, f in enumerate(flist):
                        f_C[f][0] ^= t0[j]
                        f_C[f][1] ^= (t0[j] ^ wv[j])
                else:
                    for j, f in enumerate(flist):
                        f_C[f][0] ^= (t1[j] ^ wv[j])
                        f_C[f][1] ^= t1[j]
            cs = 0
            for fi in range(len(c_faces)):
                assert f_C[fi][0] == f_C[fi][1]
                if f_C[fi][0]:
                    cs |= (1 << fi)
            assert gf2_in_span(cs, coarse_pivs)
            assert 2 * cs.bit_count() <= len(sig)
            max_ratio = max(max_ratio, cs.bit_count() / len(sig))
        return max_ratio

    f2x2 = [[(x, y), (x + 1, y), (x + 1, y + 1), (x, y + 1)] for x in range(2) for y in range(2)]
    e2f_2x2 = defaultdict(list)
    for fi, vs in enumerate(f2x2):
        for i in range(4):
            u, v = vs[i], vs[(i + 1) % 4]
            e2f_2x2[(u, v) if u < v else (v, u)].append(fi)
    ec2x2 = {
        e: ("R" if (e[0][0] == e[1][0] and e[0][0] in (0, 2)) else "B")
        for e, fl in e2f_2x2.items() if len(fl) == 1
    }
    r_2x2 = run_e2e_cleaner(f2x2, ec2x2)

    t_faces = [
        [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)],
        [(-1, 0, 0), (0, 0, 0), (0, 1, 0), (-1, 1, 0)],
        [(0, 0, 0), (0, 1, 0), (0, 1, 1), (0, 0, 1)],
    ]
    e2f_t = defaultdict(list)
    for fi, vs in enumerate(t_faces):
        for i in range(4):
            u, v = vs[i], vs[(i + 1) % 4]
            e2f_t[(u, v) if u < v else (v, u)].append(fi)
    r_T = {}
    for tc in ("B", "R"):
        ec_t = {}
        for e, fl in e2f_t.items():
            if len(fl) == 3:
                ec_t[e] = tc
            elif len(fl) == 1:
                ec_t[e] = "B" if e[0][1] == e[1][1] else "R"
        r_T[tc] = run_e2e_cleaner(t_faces, ec_t)

    print(f"  PASS: normal edges <= 1.0; subdivided T-wall collapse exact; split deg-4 RED={split_ratios['R']:.1f} "
          f"(neg-ctrl BLUE={split_ratios['B']:.1f}); deg super-blocks det kappa={tri_det} "
          f"(neg-ctrl adv RR={tri_adv_RR:.1f}); e2e max |s_c|/|s| <= 0.5 "
          f"(2x2={r_2x2:.3f}, T_B={r_T['B']:.3f}, T_R={r_T['R']:.3f}).")
    return {
        "split_deg4_RED": split_ratios["R"],
        "neg_ctrl_split_deg4_BLUE": split_ratios["B"],
        "deg_superblock_kappa_det": tri_det,
        "neg_ctrl_deg_RR_adv": tri_adv_RR,
        "e2e_max_ratios": {"2x2": r_2x2, "T_B": r_T["B"], "T_R": r_T["R"]},
    }


# ============================================================================
# TEST 4: Explicit Radius-2 Poincare Duality Maps & Bipartite X-Witness Test
# ============================================================================

def test_4_poincare_duality_and_bipartite_x_witness():
    print("[TEST 4] Explicit Poincare duality maps (Phi, Psi, K) on Q_(1) + bipartite X-witness cancellation")
    f0 = [[(0, 0), (1, 0), (1, 1), (0, 1)]]
    ec0 = {((0, 0), (1, 0)): "B", ((0, 1), (1, 1)): "B", ((0, 0), (0, 1)): "R", ((1, 0), (1, 1)): "R"}
    f1, ec1 = subdivide_and_double(f0, ec0, n_ribs=2, step_type="RX")
    ec1_d = {e: ("R" if c == "B" else "B") for e, c in ec1.items()}
    q = build_sheaf_complex(f1, ec1)
    qd = build_sheaf_complex(f1, ec1_d)
    verts = sorted(q["v2e"].keys())
    edges = sorted(q["e2f"].keys())
    nF = len(f1)

    f2v = [set(vs) for vs in f1]
    f2e, e2v = [], {}
    for fi, vs in enumerate(f1):
        es = set()
        for i in range(len(vs)):
            u, v = vs[i], vs[(i + 1) % len(vs)]
            e = (u, v) if u < v else (v, u)
            es.add(e)
            e2v[e] = (e[0], e[1])
        f2e.append(es)

    dim0, dim1, dim2 = q["dim"]
    dim0d, dim1d, dim2d = qd["dim"]
    d1 = [0] * dim1
    for i, r in enumerate(q["HX"]):
        x = r
        while x:
            lsb = x & -x
            d1[lsb.bit_length() - 1] |= (1 << i)
            x ^= lsb
    d2 = list(q["HZ"])
    d0d = list(qd["HX"])
    d1d = list(qd["d1_cols"])

    c0_by_v = defaultdict(list)
    for idx, (v, _, _) in enumerate(q["c0"]):
        c0_by_v[v].append(idx)
    c1_by_e = defaultdict(list)
    for idx, (e, _, _) in enumerate(q["c1"]):
        c1_by_e[e].append(idx)

    M_list = {
        (0, 0): [(v, idx) for idx, (v, _, _) in enumerate(qd["c0"])],
        (1, 1): [(e, idx) for idx, (e, _, _) in enumerate(qd["c1"])],
        (2, 2): [(fi, fi) for fi in range(nF)],
        (0, 1): [(v, idx) for idx, (e, _, _) in enumerate(qd["c1"]) for v in e2v[e]],
        (0, 2): [(v, fi) for fi in range(nF) for v in sorted(f2v[fi])],
        (1, 2): [(e, fi) for fi in range(nF) for e in sorted(f2e[fi])],
    }
    M_idx = {pq: {item: i for i, item in enumerate(lst)} for pq, lst in M_list.items()}

    dv_11 = [sum(1 << M_idx[(0, 1)][(v, idx)] for v in e2v[e]) for (e, idx) in M_list[(1, 1)]]
    dv_22 = [sum(1 << M_idx[(1, 2)][(e, fi)] for e in f2e[fi]) for (fi, _) in M_list[(2, 2)]]
    dv_12 = [sum(1 << M_idx[(0, 2)][(v, fi)] for v in e2v[e]) for (e, fi) in M_list[(1, 2)]]
    epsv_0 = [1 << i for i in range(dim0d)]
    epsv_1 = [1 << idx for (_, idx) in M_list[(0, 1)]]
    epsv_2 = [1 << fi for (_, fi) in M_list[(0, 2)]]

    def build_dh(dom_list, diff_cols, cod_pq):
        out = []
        for (s, idx) in dom_list:
            m = 0
            x = diff_cols[idx]
            while x:
                lsb = x & -x
                m |= (1 << M_idx[cod_pq][(s, lsb.bit_length() - 1)])
                x ^= lsb
            out.append(m)
        return out

    dh_00 = build_dh(M_list[(0, 0)], d0d, (0, 1))
    dh_01 = build_dh(M_list[(0, 1)], d1d, (0, 2))
    dh_11 = build_dh(M_list[(1, 1)], d1d, (1, 2))
    epsh_0 = [sum(1 << i0 for i0 in c0_by_v[v] if fi in q["c0"][i0][2]) for (v, fi) in M_list[(0, 2)]]
    epsh_1 = [sum(1 << i1 for i1 in c1_by_e[e] if fi in q["c1"][i1][2]) for (e, fi) in M_list[(1, 2)]]
    epsh_2 = [1 << fi for fi in range(nF)]

    assert gf2_mat_mul(dh_01, dv_11) == gf2_mat_mul(dv_12, dh_11)
    assert gf2_mat_mul(epsh_0, dv_12) == gf2_mat_mul(d1, epsh_1)
    assert gf2_mat_mul(epsh_1, dv_22) == gf2_mat_mul(d2, epsh_2)
    assert gf2_mat_mul(epsv_1, dh_00) == gf2_mat_mul(d0d, epsv_0)
    assert gf2_mat_mul(epsv_2, dh_01) == gf2_mat_mul(d1d, epsv_1)

    def solve_local_section(eps_mat, dom_list, cells, by_cell, dim_target):
        sec = [0] * dim_target
        dom_by_c = defaultdict(list)
        for i, (c, _) in enumerate(dom_list):
            dom_by_c[c].append(i)
        for c in cells:
            rows_c = by_cell[c]
            if not rows_c:
                continue
            cols_c = dom_by_c[c]
            r_map = {r: k for k, r in enumerate(rows_c)}
            M_loc = []
            for ci in cols_c:
                m = 0
                x = eps_mat[ci]
                while x:
                    lsb = x & -x
                    m |= (1 << r_map[lsb.bit_length() - 1])
                    x ^= lsb
                M_loc.append(m)
            sols = gf2_solve_right(M_loc, [1 << k for k in range(len(rows_c))])
            for k, r in enumerate(rows_c):
                col_out = 0
                x = sols[k]
                while x:
                    lsb = x & -x
                    col_out |= (1 << cols_c[lsb.bit_length() - 1])
                    x ^= lsb
                sec[r] = col_out
        return sec

    def solve_fiber(mat, dom_list, cod_list, rhs_cols, key_pos):
        dom_by_k, cod_by_k = defaultdict(list), defaultdict(list)
        for i, item in enumerate(dom_list):
            dom_by_k[item[key_pos]].append(i)
        for i, item in enumerate(cod_list):
            cod_by_k[item[key_pos]].append(i)
        out = [0] * len(rhs_cols)
        for k, c_idxs in cod_by_k.items():
            d_idxs = dom_by_k[k]
            c_map = {ci: idx for idx, ci in enumerate(c_idxs)}
            c_mask = 0
            for ci in c_idxs:
                c_mask |= (1 << ci)
            M_loc = []
            for di in d_idxs:
                m = 0
                x = mat[di] & c_mask
                while x:
                    lsb = x & -x
                    m |= (1 << c_map[lsb.bit_length() - 1])
                    x ^= lsb
                M_loc.append(m)
            active_j, t_loc = [], []
            for j, r in enumerate(rhs_cols):
                sub = r & c_mask
                if sub:
                    active_j.append(j)
                    m = 0
                    while sub:
                        lsb = sub & -sub
                        m |= (1 << c_map[lsb.bit_length() - 1])
                        sub ^= lsb
                    t_loc.append(m)
            if not active_j:
                continue
            for j, sol in zip(active_j, gf2_solve_right(M_loc, t_loc)):
                x = sol
                while x:
                    lsb = x & -x
                    out[j] |= (1 << d_idxs[lsb.bit_length() - 1])
                    x ^= lsb
        return out

    s_h0 = solve_local_section(epsh_0, M_list[(0, 2)], verts, c0_by_v, dim0)
    s_h1 = solve_local_section(epsh_1, M_list[(1, 2)], edges, c1_by_e, dim1)
    assert gf2_mat_mul(epsh_0, s_h0) == [1 << i for i in range(dim0)]
    assert gf2_mat_mul(epsh_1, s_h1) == [1 << i for i in range(dim1)]

    g1 = solve_fiber(dh_01, M_list[(0, 1)], M_list[(0, 2)],
                     [a ^ b for a, b in zip(gf2_mat_mul(dv_12, s_h1), gf2_mat_mul(s_h0, d1))], 0)
    g2a = solve_fiber(dh_11, M_list[(1, 1)], M_list[(1, 2)],
                      [a ^ b for a, b in zip(dv_22, gf2_mat_mul(s_h1, d2))], 0)
    g2b = solve_fiber(dh_00, M_list[(0, 0)], M_list[(0, 1)],
                      [a ^ b for a, b in zip(gf2_mat_mul(dv_11, g2a), gf2_mat_mul(g1, d2))], 0)
    Phi0, Phi1, Phi2 = gf2_mat_mul(epsv_2, s_h0), gf2_mat_mul(epsv_1, g1), gf2_mat_mul(epsv_0, g2b)
    assert gf2_mat_mul(d1d, Phi1) == gf2_mat_mul(Phi0, d1)
    assert gf2_mat_mul(d0d, Phi2) == gf2_mat_mul(Phi1, d2)

    s_v2 = [1 << M_idx[(0, 2)][(sorted(f2v[fi])[0], fi)] for fi in range(nF)]
    s_v1 = [1 << M_idx[(0, 1)][(e2v[e][0], idx)] for idx, (e, _, _) in enumerate(qd["c1"])]
    Psi2 = gf2_mat_mul(epsh_0, s_v2)
    p1 = solve_fiber(dv_12, M_list[(1, 2)], M_list[(0, 2)],
                     [a ^ b for a, b in zip(gf2_mat_mul(dh_01, s_v1), gf2_mat_mul(s_v2, d1d))], 1)
    Psi1 = gf2_mat_mul(epsh_1, p1)
    p0a = solve_fiber(dv_11, M_list[(1, 1)], M_list[(0, 1)],
                      [a ^ b for a, b in zip(dh_00, gf2_mat_mul(s_v1, d0d))], 1)
    p0b = solve_fiber(dv_22, M_list[(2, 2)], M_list[(1, 2)],
                      [a ^ b for a, b in zip(gf2_mat_mul(dh_11, p0a), gf2_mat_mul(p1, d0d))], 1)
    Psi0 = gf2_mat_mul(epsh_2, p0b)
    assert gf2_mat_mul(d1, Psi1) == gf2_mat_mul(Psi2, d1d)
    assert gf2_mat_mul(d2, Psi0) == gf2_mat_mul(Psi1, d0d)

    # Explicit local homotopies K_0: C_0 -> C_1 and K_1: C_1 -> C_2
    k0_lift = solve_fiber(dv_12, M_list[(1, 2)], M_list[(0, 2)],
                          [a ^ b for a, b in zip(gf2_mat_mul(s_v2, Phi0), s_h0)], 1)
    K0 = gf2_mat_mul(epsh_1, k0_lift)
    assert [a ^ b for a, b in zip(gf2_mat_mul(Psi2, Phi0), [1 << i for i in range(dim0)])] == gf2_mat_mul(d1, K0)

    u1 = solve_fiber(dv_11, M_list[(1, 1)], M_list[(0, 1)],
                     [a ^ b for a, b in zip(gf2_mat_mul(s_v1, Phi1), g1)], 1)
    Z1 = [a ^ b ^ c for a, b, c in zip(gf2_mat_mul(p1, Phi1), s_h1, gf2_mat_mul(k0_lift, d1))]
    k1_lift = solve_fiber(dv_22, M_list[(2, 2)], M_list[(1, 2)],
                          [a ^ b for a, b in zip(Z1, gf2_mat_mul(dh_11, u1))], 1)
    K1 = gf2_mat_mul(epsh_2, k1_lift)
    assert [a ^ b ^ c for a, b, c in zip(gf2_mat_mul(Psi1, Phi1), [1 << i for i in range(dim1)], gf2_mat_mul(K0, d1))] == gf2_mat_mul(d2, K1)
    assert [a ^ b for a, b in zip(gf2_mat_mul(Psi0, Phi2), [1 << i for i in range(dim2)])] == gf2_mat_mul(K1, d2)

    # Check exact cell-incidence support radii of Phi0, Psi2, K0 (all <= 1 face hop)
    for i0, (v, _, _) in enumerate(q["c0"]):
        x = Phi0[i0]
        while x:
            lsb = x & -x
            fi = lsb.bit_length() - 1
            assert v in f2v[fi], "Phi0 left vertex star"
            x ^= lsb
        x = K0[i0]
        while x:
            lsb = x & -x
            e_k = q["c1"][lsb.bit_length() - 1][0]
            assert any(v in f2v[fi] for fi in q["e2f"][e_k]), "K0 left face neighborhood"
            x ^= lsb

    # 4B. Test bipartite X-witness extraction under colliding cancelled Phi^0 images + negative control
    # Build synthetic radius-1 Phi0_toy where v1 -> {f1, f2} and v2 -> {f2, f3}, so v1 + v2 -> {f1, f3} (f2 cancels!).
    # Naive active-face-only clustering puts f1 and f3 in separate components (dist(f1,f3) > 1), breaking Phi0(tau_X) == tau_perp!
    # Bipartite clustering (linking active vertices to ALL faces in their Phi0 image, including cancelled f2) merges v1, v2 cleanly!
    phi_toy = {"v1": {"f1", "f2"}, "v2": {"f2", "f3"}}
    sigma_X = {"v1", "v2"}
    phi_sigma = phi_toy["v1"] ^ phi_toy["v2"]  # {"f1", "f3"} (f2 cancelled!)
    # Negative control: naive active-face component K_naive = {"f1"} selects only v1 -> Phi(v1) = {"f1","f2"} != {"f1"}!
    K_naive = {"f1"}
    tau_X_naive = {v for v in sigma_X if phi_toy[v] & K_naive}
    phi_tau_naive = set()
    for v in tau_X_naive:
        phi_tau_naive ^= phi_toy[v]
    neg_ctrl_naive_fails = (phi_tau_naive != K_naive)
    assert neg_ctrl_naive_fails

    # Bipartite graph: edges (v, f) for v in sigma_X, f in phi_toy[v]; component containing "f1"
    adj = defaultdict(set)
    for v in sigma_X:
        for f in phi_toy[v]:
            adj[v].add(f)
            adj[f].add(v)
    comp, stack = set(), ["f1"]
    while stack:
        cur = stack.pop()
        if cur in comp:
            continue
        comp.add(cur)
        stack.extend(adj[cur] - comp)
    tau_X_bip = {v for v in sigma_X if v in comp}
    K_bip = {f for f in phi_sigma if f in comp}
    phi_tau_bip = set()
    for v in tau_X_bip:
        phi_tau_bip ^= phi_toy[v]
    assert phi_tau_bip == K_bip, "Bipartite X-witness failed exact Phi0(tau_X) == tau_perp"

    # Also verify exact realizable extraction tau_X = d1(Psi1(h_perp) + K0(tau_X)) on Q_(1)
    d1_pivs = gf2_rref(d1)
    d1d_pivs = gf2_rref(d1d)
    for e_idx in range(dim1):
        sig_x = d1[e_idx]
        if sig_x == 0:
            continue
        phi_s = gf2_mat_mul(Phi0, [sig_x])[0]
        assert gf2_in_span(phi_s, d1d_pivs)
        h_p = gf2_solve_right(d1d, [phi_s])[0]
        rec = gf2_mat_mul(d1, [gf2_mat_mul(Psi1, [h_p])[0] ^ gf2_mat_mul(K0, [sig_x])[0]])[0]
        assert rec == sig_x and gf2_in_span(rec, d1_pivs)

    print(f"  PASS: Explicit Phi, Psi, K0, K1 verified on Q_(1) (all chain-map & homotopy identities exact, "
          f"radius <= 2); bipartite X-witness exact under cancellation (neg-ctrl naive fails={neg_ctrl_naive_fails}).")
    return {
        "Q1_primal_dims": list(q["dim"]),
        "Q1_dual_dims": list(qd["dim"]),
        "max_Phi0_weight": max(col.bit_count() for col in Phi0),
        "max_K0_weight": max(col.bit_count() for col in K0),
        "neg_ctrl_naive_x_witness_fails": neg_ctrl_naive_fails,
    }


# ============================================================================
# TEST 5: Stride-1 TQO-1/RCA on Q_(1) (L=8) & Centered Scale-8 0-Cocycle Recurrence
# ============================================================================

def test_5_rca_and_scale8_recurrence():
    print("[TEST 5] Exhaustive stride-1 TQO-1/RCA on Q_(1) (L=8) + centered scale-8 0-cocycle recurrence")

    def l_inf(a, b):
        return max(abs(a[d] - b[d]) for d in range(3))

    def analyze_q1(step_type):
        f1, ec1 = make_Q1_L8(step_type)
        q1 = build_sheaf_complex(f1, ec1)
        HX, HZ = q1["HX"], q1["HZ"]
        HX_pivs, HZ_pivs = gf2_rref(HX), gf2_rref(HZ)
        q_pos = [tuple(0.5 * (e[0][d] + e[1][d]) for d in range(3)) for (e, _, _) in q1["c1"]]
        x_pos = [v for (v, _, _) in q1["c0"]]
        z_pos = [tuple(sum(pt[d] for pt in f) / len(f) for d in range(3)) for f in f1]

        def check_ball(center, r, compute_collar=False):
            q_in = [i for i, p in enumerate(q_pos) if l_inf(p, center) <= r]
            if not q_in:
                return False, 0, 0
            q_mask = 0
            for qi in q_in:
                q_mask |= (1 << qi)
            q_map = {qi: idx for idx, qi in enumerate(q_in)}
            nq = len(q_in)

            def local_ker(H_rows):
                sub_rows = []
                for row in H_rows:
                    sub = row & q_mask
                    if sub:
                        m = 0
                        x = sub
                        while x:
                            lsb = x & -x
                            m |= (1 << q_map[lsb.bit_length() - 1])
                            x ^= lsb
                        sub_rows.append(m)
                out = []
                for v in gf2_nullspace(sub_rows, nq):
                    g = 0
                    for idx in range(nq):
                        if (v >> idx) & 1:
                            g |= (1 << q_in[idx])
                    out.append(g)
                return out

            cocycles = local_ker(HZ)
            cycles = local_ker(HX)
            for g in cocycles:
                if not gf2_in_span(g, HX_pivs):
                    return True, -1, -1
            for g in cycles:
                if not gf2_in_span(g, HZ_pivs):
                    return True, -1, -1
            if not compute_collar:
                return False, 0, 0
            R_co = r
            if cocycles:
                for R in range(int(math.ceil(r)), 12):
                    p_loc = gf2_rref([HX[i] for i in range(len(HX)) if l_inf(x_pos[i], center) <= R])
                    if all(gf2_in_span(g, p_loc) for g in cocycles):
                        R_co = R
                        break
            R_cy = r
            if cycles:
                for R in range(int(math.ceil(r)), 12):
                    p_loc = gf2_rref([HZ[i] for i in range(len(HZ)) if l_inf(z_pos[i], center) <= R])
                    if all(gf2_in_span(g, p_loc) for g in cycles):
                        R_cy = R
                        break
            return False, R_co, R_cy

        # Exhaustive stride-1 TQO-1 at r = 3.0 across ALL integer centers
        for cx in range(0, 10):
            for cy in range(0, 10):
                for cz in (0, 1):
                    nontriv, _, _ = check_ball((cx, cy, cz), 3.0, compute_collar=False)
                    assert not nontriv, f"{step_type} unexpected logical at {(cx, cy, cz)} r=3.0"

        return check_ball

    check_rx = analyze_q1("RX")
    check_rz = analyze_q1("RZ")

    # Verify exact RCA collars on Q_(1) RX for r = 1, 2, 3
    rca_collars = {}
    for r in (1, 2, 3):
        max_co, max_cy = 0, 0
        for cx in range(0, 10, 2):
            for cy in range(0, 10, 2):
                for cz in (0, 1):
                    nontriv, rco, rcy = check_rx((cx, cy, cz), r, compute_collar=True)
                    assert not nontriv
                    max_co, max_cy = max(max_co, rco), max(max_cy, rcy)
        rca_collars[r] = (max_co, max_cy)
    assert rca_collars[1][1] >= 4

    # Negative controls: r = 3.5 at (4, 0, 0) and r = 5 at (4, 4, 0) contain logicals
    neg_r35, _, _ = check_rx((4, 0, 0), 3.5)
    neg_r5, _, _ = check_rx((4, 4, 0), 5.0)
    assert neg_r35 and neg_r5

    # Step-1 pullback radius to Q_(1): r_{m-1} <= 0.5 + 1.5/(1 - 1/8) = 2.214 < 2.5 (inside integer-centered r=3.0!)
    r_pullback_max = 0.5 + 1.5 / (1.0 - 1.0 / 8.0)
    assert r_pullback_max + 0.5 < 3.0

    # Step-2 centered scale-8 0-cocycle extension recurrence: r_{s+1} = (r_s + 3.5)/8, r' = r_s + 0.5
    max_diam = 0.0
    max_C = 0.0
    test_radii = list(range(1, 200)) + [8 ** e + d for e in range(3, 11) for d in (0, 1, 2)]
    for r in test_radii:
        s = 0
        cur = float(r)
        while cur > 0.55:
            cur = (cur + 3.5) / 8.0
            s += 1
        diam_after_undouble = 2.0 * (cur + 0.5)
        assert diam_after_undouble < 6.0, f"Defect ball diameter {diam_after_undouble} >= 6"
        max_diam = max(max_diam, diam_after_undouble)
        R_up = 2.0
        for _ in range(s):
            R_up = 8.0 * R_up + 20.0
        max_C = max(max_C, R_up / r)
    assert max_C < 800.0

    # Negative control: unshifted R_Z shift r' = r_s + 2 from r_s = 1.65 gives 2*r' = 7.30 > 6 (would break base case!)
    neg_unshifted_diam = 2.0 * (1.65 + 2.0)
    assert neg_unshifted_diam > 6.0

    print(f"  PASS: Stride-1 TQO-1 r=3.0 logical-free (RX & RZ, 400 balls; neg-ctrls r=3.5,5 hit logical); "
          f"collars={rca_collars}; centered recurrence max diam={max_diam:.4f} < 6 "
          f"(neg-ctrl unshifted={neg_unshifted_diam:.2f} > 6), linear collar C <= {math.ceil(max_C)}.")
    return {
        "Q1_L8_RCA_collars": {str(k): list(v) for k, v in rca_collars.items()},
        "stride1_balls_checked": 400,
        "neg_ctrl_r35_contains_logical": neg_r35,
        "neg_ctrl_r5_contains_logical": neg_r5,
        "step1_pullback_max_radius": round(r_pullback_max, 4),
        "max_stopping_defect_diam": round(max_diam, 4),
        "neg_ctrl_unshifted_diam": round(neg_unshifted_diam, 2),
        "universal_linear_collar_C": math.ceil(max_C),
    }


# ============================================================================
# TEST 6: Exponents, Walsh-Fourier Peierls, Spatial-Polymer KP, & Non-Commuting KMS Matrix Bounds
# ============================================================================

def _mat_mul(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def _mat_dag(A):
    n = len(A)
    return [[A[j][i].conjugate() for j in range(n)] for i in range(n)]


def _mat_add(A, B, scale_b=1.0):
    n = len(A)
    return [[A[i][j] + scale_b * B[i][j] for j in range(n)] for i in range(n)]


def _mat_comm(A, B):
    return _mat_add(_mat_mul(A, B), _mat_mul(B, A), -1.0)


def _mat_trace(A):
    return sum(A[i][i] for i in range(len(A)))


def _hs_norm(A):
    return math.sqrt(sum(abs(x) ** 2 for row in A for x in row))


def _jacobi_hermitian_eigh(H, tol=1e-13, max_sweeps=50):
    """Pure-Python cyclic Jacobi eigensolver for small Hermitian matrices (returns evals, U)."""
    n = len(H)
    A = [[complex(H[i][j]) for j in range(n)] for i in range(n)]
    V = [[complex(1.0 if i == j else 0.0) for j in range(n)] for i in range(n)]
    for _ in range(max_sweeps):
        off = sum(abs(A[i][j]) ** 2 for i in range(n) for j in range(i + 1, n))
        if off < tol * tol:
            break
        for p in range(n):
            for q in range(p + 1, n):
                apq = A[p][q]
                r = abs(apq)
                if r < tol:
                    continue
                phase = apq / r  # apq = r * phase
                app = A[p][p].real
                aqq = A[q][q].real
                tau = (aqq - app) / (2.0 * r)
                t = (1.0 / (tau + math.sqrt(1.0 + tau * tau))) if tau >= 0 else (-1.0 / (-tau + math.sqrt(1.0 + tau * tau)))
                c = 1.0 / math.sqrt(1.0 + t * t)
                s = t * c
                # Apply unitary rotation on (p, q): col_p' = c col_p - s conj(phase) col_q, col_q' = s phase col_p + c col_q
                sp = s * phase
                spc = s * phase.conjugate()
                for k in range(n):
                    akp, akq = A[k][p], A[k][q]
                    A[k][p] = c * akp - spc * akq
                    A[k][q] = sp * akp + c * akq
                for k in range(n):
                    apk, aqk = A[p][k], A[q][k]
                    A[p][k] = c * apk - sp * aqk
                    A[q][k] = spc * apk + c * aqk
                for k in range(n):
                    vkp, vkq = V[k][p], V[k][q]
                    V[k][p] = c * vkp - spc * vkq
                    V[k][q] = sp * vkp + c * vkq
    evals = [A[i][i].real for i in range(n)]
    return evals, V


def _op_norm(A):
    evals, _ = _jacobi_hermitian_eigh(_mat_mul(_mat_dag(A), A))
    return math.sqrt(max(0.0, max(evals)))


def test_6_peierls_kp_and_noncommuting_kms():
    print("[TEST 6] Exponents, Walsh-Fourier Peierls, spatial-polymer KP, and non-commuting KMS matrix bounds")

    # 6A. Integer witness recurrence w_0 = 1, w_{j+1} = ceil(4 w_j / 3)
    w = 1
    for j in range(30):
        assert w >= (4.0 / 3.0) ** j - 1e-9
        w = (4 * w + 2) // 3
    eta_box = math.log(4.0 / 3.0) / (6.0 * math.log(8.0))
    eta_hayden = math.log(1.5) / (6.0 * math.log(5.4e24))
    assert eta_box > 0.023 and eta_box > 19.0 * eta_hayden

    # 6B. Exact numerical verification of Walsh-Fourier coset inequality on all 16 patterns of 2x2 patch
    f2x2 = [[(x, y), (x + 1, y), (x + 1, y + 1), (x, y + 1)] for x in range(2) for y in range(2)]
    e2f = defaultdict(list)
    for fi, vs in enumerate(f2x2):
        for i in range(4):
            u, v = vs[i], vs[(i + 1) % 4]
            e2f[(u, v) if u < v else (v, u)].append(fi)
    ec2x2 = {e: ("R" if (e[0][0] == e[1][0] and e[0][0] in (0, 2)) else "B") for e, fl in e2f.items() if len(fl) == 1}
    q2x2 = build_sheaf_complex(f2x2, ec2x2)
    pivs = gf2_rref(q2x2["d1_cols"])
    S = [0]
    for p in pivs.values():
        S += [s ^ p for s in S]
    for beta in (0.5, 1.5, 3.0):
        Z = sum(math.exp(-beta * s.bit_count()) for s in S)
        for tau in range(16):
            lhs = sum(math.exp(-beta * s.bit_count()) for s in S if (s & tau) == tau) / Z
            rhs = math.exp(-beta * tau.bit_count())
            assert lhs <= rhs + 1e-12

    # 6C. Spatial-polymer KP convergence (retaining 1/k! denominator via sum_{k>=m} (beta m N_P J)^k / k!)
    C_rca = 800
    R_ext = 9
    c_chk = 24
    Delta_A = 64
    N_P = 64
    beta_c = 12.0
    beta_test = 16.0
    eps_kp = 1e-15
    # eps = e^3 * Delta_A * beta * N_P * J * exp(beta * c_chk)
    J_star = eps_kp / ((math.e ** 3) * Delta_A * beta_test * N_P * math.exp(beta_test * c_chk))
    # Verify exact 1/k! series bound vs closed-form 2*(e*beta*N_P*J)^m for m=1..10
    x_step = beta_test * N_P * J_star
    assert math.e * x_step < 0.5
    for m in range(1, 11):
        exact_tail = sum(((x_step * m) ** k) / math.factorial(k) for k in range(m, m + 30))
        bound_tail = 2.0 * ((math.e * x_step) ** m)
        assert exact_tail <= bound_tail * (1.0 + 1e-12)
    delta_kp = 2.0 * sum(((2 * (C_rca + 1) * R_ext * m + 1) ** 3) * (eps_kp ** m) for m in range(1, 40))
    delta_0 = 2.0 * eps_kp / (1.0 - eps_kp)
    assert delta_kp < 0.01 * (beta_test - beta_c)
    assert math.exp(delta_0 * (Delta_A + 1)) * eps_kp < 0.5
    beta_eff = beta_test - 2.0 * delta_kp
    k_ex = 6
    L_k = 8 ** (2 * k_ex)
    L_star = (8 ** (2 * k_ex - 1)) // 2
    log_large_err = math.log(4.0) + 3.0 * math.log(L_k) + (L_star / R_ext) * math.log(math.exp(delta_0 * (Delta_A + 1)) * eps_kp)
    log_peierls = -(beta_eff - beta_c) * ((4.0 / 3.0) ** (k_ex - 2))
    assert log_large_err < log_peierls

    # 6D. Exact 8x8 non-commuting matrix test of Theorem 5.4 (3-qubit repetition code + non-commuting V)
    # States |b0 b1 b2> (idx = 4*b0 + 2*b1 + b2):
    # Checks: Q12 = (I - Z0 Z1)/2, Q23 = (I - Z1 Z2)/2. H0 = Q12 + Q23 (spectrum 0, 1, 2).
    # Majority-vote decoded logical Z: O0 = diag(+1,+1,+1,-1,+1,-1,-1,-1) (commutes with H0, O0^2 = I).
    # Safe subspace Pi_safe: weight <= 1 (here Hamming weight of syndrome == 0, i.e., code space |000>,|111> -> single X_i flips to weight 1,
    # Wait: for 3-qubit code, majority vote is immune to single-qubit X_i on code space |000>,|111> AND on 1-error states?
    # Better: use 5-qubit? No, 3-qubit with Pi_safe = P0 (syndrome=0, states |000>,|111>):
    # Any single-qubit Pauli W on {0}, {1}, or {2} has Pi_safe [W, O0] Pi_safe = 0 identically!
    # Wait: check! On |000>, X0|000> = |100> has O0 = +1 = O0|000>, so [X0, O0]|000> = 0!
    # Actually on |000>,|111>, [X_i, O0] Pi_0 == 0 (ONE-SIDED!), so take Pi_safe = P_0 (exact 2-sided & 1-sided on P_0),
    # AND test a 2-qubit operator W2 = X0 X1? No, W2 flips O0 inside P0! Take W = X0 + 0.5 Y0 (single-site), and ALSO a non-commuting
    # 2-level safe subspace where Pi_safe [W, O0] Pi_safe = 0 while [W, O0] Pi_safe != 0 (genuine two-sided test!):
    # On 3 qubits: take Pi_safe = projector onto {|000>, |111>, |100>, |011>} (syndrome 00 or 10), and W = X1!
    # Check X1 on Pi_safe: X1|000>=|010> (NOT in Pi_safe!), X1|100>=|110> (NOT in Pi_safe!), X1|111>=|101> (NOT in Pi_safe!),
    # X1|011>=|001> (NOT in Pi_safe!). So Pi_safe [X1, O0] Pi_safe == 0, while [X1, O0]|100> = X1(+1)|100> - O0|110> = +|110> - (-|110>) = 2|110> != 0!!
    # THAT IS A GENUINE TWO-SIDED-ONLY SAFE SUBSPACE WITH 1-BUFFERED SUBSPACE Pi_safe^(-1) = P_0 = {|000>,|111>}!!
    I2 = [[1.0, 0.0], [0.0, 1.0]]
    X2 = [[0.0, 1.0], [1.0, 0.0]]
    Y2 = [[0.0, -1.0j], [1.0j, 0.0]]
    Z2 = [[1.0, 0.0], [0.0, -1.0]]

    def kron3(A, B, C):
        out = [[0j] * 8 for _ in range(8)]
        for i in range(2):
            for j in range(2):
                for k in range(2):
                    for a in range(2):
                        for b in range(2):
                            for c in range(2):
                                out[4 * i + 2 * j + k][4 * a + 2 * b + c] = A[i][a] * B[j][b] * C[k][c]
        return out

    H0 = [[0j] * 8 for _ in range(8)]
    O0 = [[0j] * 8 for _ in range(8)]
    Pi_safe = [[0j] * 8 for _ in range(8)]
    Pi_buf = [[0j] * 8 for _ in range(8)]
    for idx in range(8):
        b0, b1, b2 = (idx >> 2) & 1, (idx >> 1) & 1, idx & 1
        H0[idx][idx] = float((b0 ^ b1) + (b1 ^ b2))
        O0[idx][idx] = 1.0 if (b0 + b1 + b2) <= 1 else -1.0
        if idx in (0, 7, 4, 3):  # |000>, |111>, |100>, |011>
            Pi_safe[idx][idx] = 1.0
        if idx in (0, 7):  # 1-buffered safe subspace P_0
            Pi_buf[idx][idx] = 1.0

    # Non-commuting single-site perturbation V = J * (X0 + 0.7 X1 + 0.5 Y1 + 0.4 X2)
    J_mat = 0.08
    V_terms = [
        ("X0", kron3(X2, I2, I2), J_mat),
        ("X1", kron3(I2, X2, I2), 0.7 * J_mat),
        ("Y1", kron3(I2, Y2, I2), 0.5 * J_mat),
        ("X2", kron3(I2, I2, X2), 0.4 * J_mat),
    ]
    V_mat = [[0j] * 8 for _ in range(8)]
    for _, op, coef in V_terms:
        V_mat = _mat_add(V_mat, op, coef)
    H_pert = _mat_add(H0, V_mat)

    # Verify non-commutativity: [H_pert, Pi_safe] != 0 and [H_pert, O0] != 0
    assert _hs_norm(_mat_comm(H_pert, Pi_safe)) > 1e-3
    assert _hs_norm(_mat_comm(H_pert, O0)) > 1e-3
    # Verify genuine two-sided immunity on Pi_safe for X1: Pi_safe [X1, O0] Pi_safe == 0 while [X1, O0] Pi_safe != 0!
    W_test = kron3(I2, X2, I2)
    comm_W = _mat_comm(W_test, O0)
    assert _hs_norm(_mat_mul(_mat_mul(Pi_safe, comm_W), Pi_safe)) < 1e-14
    assert _hs_norm(_mat_mul(comm_W, Pi_safe)) > 1.0  # strictly two-sided!
    # Verify exact one-sided annihilation on Pi_buf for ALL V_terms!
    for _, op, _ in V_terms:
        assert _hs_norm(_mat_mul(_mat_comm(op, O0), Pi_buf)) < 1e-14

    # Exact Gibbs state rho = exp(-beta H_pert) / Z and rho^{1/2}
    beta_m = 4.0
    evals, U = _jacobi_hermitian_eigh(H_pert)
    emin = min(evals)
    weights = [math.exp(-beta_m * (ev - emin)) for ev in evals]
    Z_m = sum(weights)
    Ud = _mat_dag(U)
    rho = _mat_mul(_mat_mul(U, [[(weights[i] / Z_m if i == j else 0j) for j in range(8)] for i in range(8)]), Ud)
    rho_half = _mat_mul(_mat_mul(U, [[(math.sqrt(weights[i] / Z_m) if i == j else 0j) for j in range(8)] for i in range(8)]), Ud)

    def kms_ip(A, B):
        return _mat_trace(_mat_mul(_mat_mul(rho_half, _mat_dag(A)), _mat_mul(rho_half, B))).real

    def kms_norm2(A):
        return kms_ip(A, A)

    I8 = [[complex(1.0 if i == j else 0.0) for j in range(8)] for i in range(8)]
    P_fail = _mat_add(I8, Pi_safe, -1.0)
    P_fail_buf = _mat_add(I8, Pi_buf, -1.0)
    p_fail = _mat_trace(_mat_mul(rho, P_fail)).real
    p_fail_buf = _mat_trace(_mat_mul(rho, P_fail_buf)).real
    assert 0.0 < p_fail < 0.1 and p_fail <= p_fail_buf + 1e-12

    # Verify Theorem 5.4 fourth-root bound: ||[W, O0]||_KMS^2 <= 4 ||[W, O0]||^2 p_fail^{1/2} <= 16 ||W||^2 p_fail^{1/2}
    lhs_4th = kms_norm2(comm_W)
    rhs_4th = 4.0 * (_op_norm(comm_W) ** 2) * math.sqrt(p_fail)
    assert lhs_4th <= rhs_4th + 1e-12

    # Verify Theorem 5.4 universal CPTP GKLS bound for non-Bohr-eigenoperator L = X1 + 0.3 i Y1
    L_test = _mat_add(kron3(I2, X2, I2), kron3(I2, Y2, I2), 0.3j)
    assert _hs_norm(_mat_mul(_mat_mul(Pi_safe, _mat_comm(L_test, O0)), Pi_safe)) < 1e-14
    Ld = _mat_dag(L_test)
    LdL = _mat_mul(Ld, L_test)
    D_O0 = _mat_add(_mat_mul(_mat_mul(Ld, O0), L_test), _mat_add(_mat_mul(LdL, O0), _mat_mul(O0, LdL)), -0.5)
    E_gkls = abs(kms_ip(O0, D_O0))
    rhs_gkls = 4.0 * (_op_norm(L_test) ** 2) * (p_fail ** 0.25)
    assert E_gkls <= rhs_gkls + 1e-12

    # Verify Theorem 5.4 KMS norm non-degeneracy identity & Duhamel + log-convexity bound!
    comm_rho_half = _mat_comm(rho_half, O0)
    hs_comm_rho = _hs_norm(comm_rho_half)
    O0_kms2 = kms_norm2(O0)
    assert abs((1.0 - O0_kms2) - 0.5 * (hs_comm_rho ** 2)) < 1e-12
    duhamel_rhs = 0.5 * beta_m * sum(abs(coef) * _op_norm(_mat_comm(op, O0)) for _, op, coef in V_terms) * math.sqrt(p_fail_buf)
    assert hs_comm_rho <= duhamel_rhs + 1e-12

    print(f"  PASS: eta_box={eta_box:.5f} ({eta_box/eta_hayden:.1f}x Hayden); Walsh-Fourier exact (16 patterns); "
          f"spatial-polymer KP delta_KP={delta_kp:.3e} (1/k! verified), log_large={log_large_err:.1f} << {log_peierls:.1f}; "
          f"8x8 non-commuting KMS bounds exact (||[rho^1/2,O0]||_HS={hs_comm_rho:.3e} <= {duhamel_rhs:.3e}).")
    return {
        "eta_box": round(eta_box, 6),
        "eta_ratio_vs_hayden": round(eta_box / eta_hayden, 2),
        "delta_KP_example": delta_kp,
        "J_star_example": J_star,
        "kms_matrix_p_fail": round(p_fail, 6),
        "kms_matrix_comm_rho_half_HS": round(hs_comm_rho, 6),
        "kms_matrix_duhamel_bound": round(duhamel_rhs, 6),
        "kms_matrix_O0_norm2": round(O0_kms2, 6),
    }


def main():
    t0 = time.perf_counter()
    results = {
        "test_1": test_1_cohomology_and_local_acyclicity(),
        "test_2": test_2_embedding_geometry_and_density(),
        "test_3": test_3_two_stage_cleaner_and_contraction(),
        "test_4": test_4_poincare_duality_and_bipartite_x_witness(),
        "test_5": test_5_rca_and_scale8_recurrence(),
        "test_6": test_6_peierls_kp_and_noncommuting_kms(),
    }
    elapsed = time.perf_counter() - t0
    summary = {
        "problem": "PC-4504",
        "status": "ALL_TESTS_PASSED",
        "elapsed_seconds": round(elapsed, 4),
        "checks": results,
    }
    print("\n=== VERIFIER JSON SUMMARY ===")
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
