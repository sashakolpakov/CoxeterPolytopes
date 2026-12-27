"""Counts for the surplus-five class and the developed nine-chambers."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from pathlib import Path
import hashlib
import json

from . import compact_angular_facet_transfer as ft
from . import compact_angular_prism_rigidity as prism
from .compact_angular_facet_transfer import combine, join, sections

DESCRIPTION = "research/global_formulation/compact_angular_fourteen.md"
POINTS = "results/compact_distance_20261223/n9/tube1lp/edgecount1/points.json"
SUPPLEMENTS = tuple(sorted({ft.DESCRIPTION, prism.DESCRIPTION, *ft.SUPPLEMENTS,
    POINTS,
    *prism.SUPPLEMENTS, "research/global_formulation/compact_angular_facet_transfer.py",
    "research/global_formulation/compact_angular_prism_rigidity.py",
    *("research/global_formulation/compact_angular_fourteen_"+k+".md" for k in
      ("endpoints", "sections", "seven", "intersections"))}))


def rows(n):
    assert n in (8, 9, 10)
    # Include the eight-face disjoint-pair lemma in the control dimension.
    if n == 8:
        yield "ge", "fourteen_control_pair", {"link_g_8_4_2": 1, "link_g_8_4_0": -4}
        return
    if n == 9:
        yield "eq", "fourteen_absent", {"link_g_9_5_0": 1}
        yield "ge", "fourteen_facet_floor", {"face_units_1": 1, "face_units_0": -15}
        yield "ge", "fourteen_whole", {"face_units_9": 1, "face_units_0": -144}
        return
    for m in range(9, n+1):
        prefix = "" if m == n else f"walks_{m}_"
        tag = prefix+"link_g_9_5_"
        yield "ge", join("fourteen_matching", m), {tag+"2": 1, tag+"0": -8}
    if n == 10:
        cost = sections.tree_terms(n)[2]
        for i, price in enumerate(sections.prices()):
            yield "ge", join("fourteen_developed", i), combine(
                (1, cost), (144, price), (-144, {"face_units_1": 1}))


def algebra(fixture):
    """Check the exact constants used by the projection and section tests."""
    F, B = fixture.field(5), fixture.field(2)
    phi, root = F(Q(1, 2), Q(1, 2)), B(0, 1)
    half = Q(1, 2)

    def inverse_path(T, bonds):
        A = [[T(int(i == j)) for j in range(4)] for i in range(4)]
        for i,c in enumerate(bonds):
            A[i][i+1] = A[i+1][i] = -T(1)*c
        C = fixture.inverse(A, T)
        assert all(x.sign() > 0 for row in C for x in row)
        return C

    p2 = 1+phi
    p4 = p2*p2
    H = inverse_path(F, [phi/2, half, half])
    W = inverse_path(B, [half, root/2, half])
    assert [H[i][i] for i in range(4)] == [8*p4, 12*p4, 4*p4*(3-phi), 4*p2]
    assert [W[i][i] for i in range(4)] == [4, 12, 12, 4]
    assert W[0][3] == 2*root
    assert (W[0][0]+2*W[0][3]+W[3][3])/4 == 2+root
    for T,r,expected in ((F,phi,11), (B,1+root,7)):
        t2 = 1+T(1)/(4*r)
        assert t2*t2.conjugate() == Q(expected, 16)
        assert (r-1).sign() > 0 and (3-r).sign() > 0
    # The double-bond endpoint case uses t=phi/sqrt(2).
    assert 1+F(1)/(2*phi) == p2/2
    assert (p4-F(Q(13,2))).sign() > 0
    assert (2*p2-5).sign() > 0 and (6-2*p2).sign() > 0
    assert 4 < 1+Q(161,100)*(1+Q(161,142)) < 1+Q(162,100)*(1+Q(162,141)) < 5
    assert (2+5*phi/2-6).sign() > 0 and (F(Q(13,2))-2-5*phi/2).sign() > 0
    # Elimination of the heavy edge in each possible four-wall shape.
    for T,c in ((F,phi/2), (B,root/2)):
        r = T(1)/(4*(1-c*c))
        u = 1-r
        options = (c*r+half, c*r, r) if T is F else (c*r+half,)
        for v in options:
            g = u/(4*(v*v-u*u))
            q = v/(4*(v*v-u*u))
            assert g.sign() > 0 and (1-3*g).sign() > 0
            if T is B:
                assert (1-2*q).sign() > 0 and 2*q/(1+g) == root/2
    # Counts are small enough to check all possible integer run sizes.
    ds = [(m,l) for m in range(7,10) for l in range(4)
          if comb(m,3)-4*comb(m,2)+10*m-20 == l*(m-6)]
    assert ds == [(7,1),(8,2)]
    runs = []
    for k in range(1, 5):
        if 10*k > 4*(2*k+1):
            continue
        for A in product(range(1,5), repeat=2*k+1):
            if sum(A) != 10 or not all(2 <= sum((A+A)[j:j+k]) <= 4 for j in range(len(A))):
                continue
            runs.append(tuple(sorted(A, reverse=True)))
    assert set(runs) == {(4,4,2), (4,3,3), (2,2,2,2,2)}
    return dict(section_counts=ds, indexed_run_patterns=len(runs),
                distinct_run_sizes=len(set(runs)), inverse_blocks=2,
                plane_costs=4, nonsquare_norm_numerators=[11,7])


def control(fixture):
    V = tuple(map(frozenset, fixture.example()[5]))
    facets = sorted(frozenset().union(*V))
    pairs = [(i,j) for i,j in combinations(facets, 2) if not any({i,j} <= I for I in V)]
    assert len(facets) == 11 and len(pairs) == 1
    i, j = pairs[0]
    # On this actual eight-chamber the class with twelve facets is empty.
    assert len(list(rows(8))) == 1 and all(k.startswith("link_g_8_4_") for _,_,q in rows(8) for k in q)
    # Check the two blocks on each of the three choices of a deleted
    # endpoint in a hypothetical 5+3 product. Every deletion of a 5-block
    # label from the eight leaves the entire 3-block.
    U = frozenset(range(8))
    cases = 0
    for L in map(frozenset, combinations(U, 5)):
        T = U-L
        assert len(L)*len(T) == 15 and 32-15-16 > 0
        for u in U:
            assert (L <= U-{u}) != (T <= U-{u})
            cases += 1
    assert 8*16 == 128
    data = dict(link_g_9_5_0=0, face_units_9=144, face_units_1=15, face_units_0=1)
    assert all(sum(data[k]*v for k,v in row.items()) == 0 for _,_,row in rows(9))
    raw = (Path(__file__).resolve().parents[2]/POINTS).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == "552b4bd5842653b2be9d6c1566c5a0de243f0edbcca5e589762c94b3b4db8680"
    residuals = {}
    for name, point in json.loads(raw).items():
        assert Q(point.get("link_g_9_5_0", 0)) == Q(point.get("face_units_0", 0))
        residuals[name] = {label:sum(c*Q(point.get(k, 0)) for k,c in row.items())
                           for _,label,row in rows(9)}
    assert residuals["positive"] == dict(fourteen_absent=Q(1,132),
        fourteen_facet_floor=Q(-1,132), fourteen_whole=Q(-1,11))
    assert residuals["ray"]["fourteen_absent"] == 0
    assert residuals["combined"]["fourteen_absent"] == Q(1,136)
    return dict(rows=1, algebra=algebra(fixture), previous_point_residuals=residuals,
                variables=0, h8_facets=len(facets), h8_disjoint_pair=[i,j],
                h8_surplus_four=0, block_deletions=cases, arithmetic_threshold=144,
                threshold_is_a_count_only=True)
