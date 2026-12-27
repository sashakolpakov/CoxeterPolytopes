"""Charge oriented triangle flags to the actual edge out of a product cusp.

Fix all choices in the other affine factors of a cusp. Its varying simplex
line has r+1 outgoing edges indexed by a deleted node i. An ordered pair
(i,j) gives exactly one corner there. Color a direction F if its other
endpoint is finite. For a triangle the opposite sidewall x contacts a
node k of this affine factor, by the affine-kernel argument in the parent.
At a direction i colored F, (T-i)+x is positive definite since these
distinct walls meet at its finite endpoint. At I it is positive semidefinite.
With squared root length two, any present contacted node must consequently
have deletion inverse diagonal <2 (F), or <=2 (I). If the angle at the
other end of i is right, x cannot contact the component of j in T-i.

Sum eligible directed pairs with specified first color and either or both
partner colors. In a given line direction each partner occurs at most once.
Within a pooled deletion signature take the maximum degree, then multiply
by its exact number of mixed directions, or the complementary number for I.
Right triangles have at most one right angle, at a finite corner. When
restricting to right triangles a paid/unpaid marginal can lose at most
one ideal contribution per ideal vertex of each nonright triangle.
All physical incidences use the parent's per-two-face units. No choice of
forest, upper rank template, or condition on spectator cusp factors enters.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations

from . import conic, data, edge_fork_multiplicity as forks
from . import mixed_edge_forest_transport as transport, polygon_vertex_status as status
from . import quad_local_cover as cover, supporting_counts, triangle_right_schur as right
from . import triangle_schur_capacity as schur

SOURCES = tuple(sorted(set((*transport.SOURCES, *status.SOURCES, *right.SOURCES,
    *cover.SOURCES, data.LITERAL, "research/global_formulation/mixed_edge_forest_transport.py",
    "research/global_formulation/edge_fork_multiplicity.py", "research/global_formulation/quad_local_cover.py",
    "research/global_formulation/polygon_vertex_status.py", "research/global_formulation/triangle_right_schur.py"))))


def _masks(graph):
    weak, strict = [], []
    for i in range(len(graph)):
        @cache
        def pivot(node, previous):
            return 2 - sum((F({3:1, 4:2, 6:3}[label], 1) / pivot(k, node)
                            for k, label in graph[node].items() if k not in (previous, i)), F())
        w = s = 1 << i
        for k in range(len(graph)):
            if k == i:
                continue
            d = pivot(k, -1)
            if d <= 0:
                raise ValueError("An affine deletion must be spherical")
            if 2*d >= 1:
                w |= 1 << k
            if 2*d > 1:
                s |= 1 << k
        weak.append(w)
        strict.append(s)
        pivot.cache_clear()
    return weak, strict


def _pairs(key):
    kind, r = key
    graph = supporting_counts.labelled_graph(kind, r, True)
    masks = _masks(graph)
    n = r+1
    valid = {}
    literal = data.literal_module()
    paid = cover._small_paid(kind, n) if n<=17 else {
        (i,j) for i,j in combinations(range(n),2) if literal.affine_weight(kind,n,i,j)}
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            avoid_i = right.forbidden(graph, j, i)
            avoid_j = right.forbidden(graph, i, j)
            flags = {}
            for a in (0,1):  # 1 means a finite other endpoint
                for b in (0,1):
                    nodes = masks[a][i] & masks[b][j]
                    flags[a,b,False] = bool(nodes)
                    flags[a,b,True] = bool((a and nodes & ~avoid_i) or (b and nodes & ~avoid_j))
            valid[i,j] = (int(tuple(sorted((i,j))) in paid), flags)
    return valid


def _degrees(key):
    n = key[1]+1
    sigs = [tuple(sorted(map(transport._type,s))) for s in forks._signatures(*key,True)]
    profiles = transport._profiles(key,True)
    if dict(profiles) != dict(Counter(sigs)):
        raise ValueError("Mismatch between deleted-node ordering and physical edge roles")
    pairs = _pairs(key)
    out = {}
    for a in (0,1):
        for partners in ((0,), (1,), (0,1)):
            for is_right in (False, True):
                if is_right and not (a or any(partners)):
                    continue
                counts = [[0]*n for _ in range(3)]
                for (i,j),(paid,flags) in pairs.items():
                    if any(flags[a,b,is_right] for b in partners):
                        counts[0][i] += 1
                        counts[1 if paid else 2][i] += 1
                for mode, degree in enumerate(counts):
                    out[a,partners,is_right,mode] = [
                        (max(degree[i] for i in range(n) if sigs[i]==sig), copies)
                        for sig,copies in profiles]
    return out


def _demand(a, partners, is_right, mode):
    row = {}
    for j in (1,2,3):
        # T1: FF next to the cusp; T2: FI or IF; T3: II.
        others = (1,1) if j==1 else (1,0) if j==2 else (0,0)
        multiplicity = sum(others[k]==a and others[1-k] in partners for k in (0,1))
        if not multiplicity or (is_right and j==3):
            continue
        mixed = 2 if j<3 else 0
        count = status._class_name("triangle",j,mixed)
        paid = status._role_name("triangle",j,mixed,"ideal")
        demand = ({count:F(j)} if mode==0 else {paid:F(1)} if mode==1
                  else {count:F(j),paid:F(-1)})
        if is_right:
            right_name = status._role_name("triangle",j,mixed,"right")
            demand = conic.plus(demand,{right_name:F(j),count:F(-j)})
        row = conic.plus(row,conic.times(multiplicity,demand))
    return row


def extend(parent):
    _, ideal, _, scale = transport.mixed._populations(parent)
    names = set(parent["variables"])
    if status.BANK not in parent["metadata"]["moment_coordinates"]:
        raise ValueError("Require actual polygon status marginals")
    supplies = {}
    for key, slot in ideal.items():
        for tag, degrees in _degrees(key).items():
            a = tag[0]
            row = supplies.setdefault(tag,{})
            for i,(deg,copies) in enumerate(degrees):
                if not deg:
                    continue
                direction = transport._name(True,key,i)
                row[direction] = deg if a else -deg
                if not a:
                    row[slot] = row.get(slot,0) + F(deg*copies)*scale/(transport.N*(key[1]+1))
    blocks = []
    for (a,partners,is_right,mode),supply in supplies.items():
        demand = _demand(a,partners,is_right,mode)
        if not demand:
            continue
        row = conic.plus(supply,conic.times(-1,demand))
        if not row.keys() <= names:
            raise ValueError("Unregistered flag coordinate")
        name = f"cusp_triangle_directed_{a}_{''.join(map(str,partners))}_{int(is_right)}_{mode}"
        blocks.append(dict(name=name,entries=[[conic.times(F(1)/max(map(abs,row.values())),row)]]))
    return conic.model(parent["variables"],[*parent["blocks"],*blocks],parent["equations"],parent["metadata"]), dict(
        types=len(ideal), added_rows=len(blocks), first_direction_colors=["ideal", "finite"],
        modes=["all","regular ideal payment","complement"])


def local_checks():
    count = equalities = 0
    for r in range(1,57):
        graph = supporting_counts.labelled_graph("A",r,True)
        weak, strict = _masks(graph)
        assert weak == schur.contacts("A",r)
        for i in range(r+1):
            for j in range(r+1):
                d = (j-i) % (r+1)
                assert bool(strict[i] & (1<<j)) == (d*(r+1-d)<2*(r+1))
                equalities += d*(r+1-d)==2*(r+1)
                count += 1
    assert equalities>0
    for j in (1,2,3):
        pattern = [0]*j+[1]*(3-j)  # 0=cusp, 1=finite
        for a in (0,1):
            for b in (0,1):
                direct = sum(pattern[k]==0 and pattern[(k+s)%3]==a and pattern[(k-s)%3]==b
                             for k in range(3) for s in (-1,1))
                count_name = status._class_name("triangle",j,2 if j<3 else 0)
                assert _demand(a,(b,),False,0).get(count_name,0)==direct
    return dict(cycle_inverse_diagonals_checked=count, strict_equalities_removed=equalities,
                directed_triangle_color_counts_checked=12)
