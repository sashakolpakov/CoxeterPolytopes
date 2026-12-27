"""Schur tests on the closed edges of one compact diameter frame."""

from copy import deepcopy
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement

from . import conic
from .compact_diameter_pair import TYPES
from .compact_nine_traces import trace_forms

DESCRIPTION = "research/global_formulation/compact_diameter_spherical_edge_capacity.md"
WALL_CAP = Q(7, 4)


def omitted_inverse(C, k):
    """Inverse of the remote Gram after deleting its k-th row and column."""
    indices = [a for a in range(len(C)) if a != k]
    return [(a, b, C[a][b] - C[a][k]*C[k][b]/C[k][k])
            for a in indices for b in indices]


def labels(parent):
    matrices = {b["name"]: b["entries"] for b in parent["blocks"]
                if b["name"].startswith("diameter_") and b["name"].endswith("_moment")}
    for left, right in combinations_with_replacement(TYPES, 2):
        tag = "diameter_" + (left + "_" + right).replace(":", "_")
        matrix = matrices[tag+"_moment"]
        assert len(matrix) == 101 and all(len(row) == 101 for row in matrix)
        for direction, frame in (("left", left), ("right", right)):
            yield tag + "_edge_capacity_" + direction, matrix, direction, frame


def edge_caps(C, frame):
    # The old and entering walls cannot both contain the proximal vertex
    # at the known disjoint axis. The ordinary two-end capacity applies elsewhere.
    dotted = {"D9": 0, "E8:1": 8}[frame]
    return [Q(1) if k == dotted else 1+1/C[k][k] for k in range(len(C))]


def schur_rows(matrix, direction, C):
    n = len(C)
    assert len(matrix) == 2+2*n+n*n
    projections = [omitted_inverse(C,k) for k in range(n)]
    for i in range(n):
        row = []
        z = [2+2*n+(i*n+j if direction == "right" else j*n+i) for j in range(n)]
        for coefficients in projections:
            row.append(conic.plus(matrix[1][1], *(conic.times(-c, matrix[z[a]][z[b]])
                       for a,b,c in coefficients if c)))
        yield row


def build(parent):
    meta = deepcopy(parent["metadata"])
    assert meta["threshold"] == meta["upper_dimension"] == 9
    inverse = trace_forms()[2]
    variables, blocks = [], []
    def add(name,row):
        blocks.append(dict(name=name,entries=[[row]]))
    for tag,matrix,side,frame in labels(parent):
        C = inverse[frame]
        t = [[f"{tag}_positive_{i}_{k}" for k in range(9)] for i in range(9)]
        for i, row in enumerate(schur_rows(matrix,side,C)):
            for k, delta in enumerate(row):
                name = t[i][k]
                variables.append(name)
                add(name+"_nonnegative",{name:Q(1)})
                add(name+"_schur",conic.plus({name:Q(1)},conic.times(-1,delta)))
            add(f"{tag}_one_wall_{i}",conic.plus(conic.times(WALL_CAP,matrix[1][1]),
                {name:Q(-1) for name in t[i]}))
        for k, cap in enumerate(edge_caps(C,frame)):
            add(f"{tag}_one_edge_{k}",conic.plus(conic.times(cap,matrix[1][1]),
                {t[i][k]:Q(-1) for i in range(9)}))
    assert len(variables)==len(set(variables))==486 and len(blocks)==1080
    assert set(variables).isdisjoint(parent["variables"])
    assert set(b["name"] for b in blocks).isdisjoint(b["name"] for b in parent["blocks"])
    meta["actual_polytope_lift"] = DESCRIPTION
    meta["moment_coordinates"]["marked_vertex"].extend([[[s],s] for s in variables])
    meta["uniform_strengthening_level"] += 1
    problem = conic.model(parent["variables"]+variables,parent["blocks"]+blocks,parent["equations"],meta)
    return problem, dict(added_variables=len(variables),added_equations=0,added_scalar_rows=len(blocks),
                         original_cones=len(problem["blocks"]),original_equations=len(problem["equations"]))


def lift(parent, point):
    """Smallest admissible epigraph on a fixed parent assignment."""
    result = dict(point)
    values = {}
    observations = {}
    inverse = trace_forms()[2]
    for tag,matrix,side,frame in labels(parent):
        C = inverse[frame]
        d = conic.value(matrix[1][1],point)
        positive = []
        for i, row in enumerate(schur_rows(matrix,side,C)):
            positive.append([max(0,conic.value(v,point)) for v in row])
            for k, v in enumerate(positive[i]):
                result[f"{tag}_positive_{i}_{k}"] = v
            values[f"{tag}_one_wall_{i}"] = WALL_CAP*d - sum(positive[i])
        for k, cap in enumerate(edge_caps(C,frame)):
            values[f"{tag}_one_edge_{k}"] = cap*d - sum(row[k] for row in positive)
        observations[tag] = dict(r_squared=d,largest_positive_row=max(map(sum,positive)),
                                 positive_by_edge=[sum(r[k] for r in positive) for k in range(9)])
    worst = min(values,key=values.get)
    failed = {k:v for k,v in values.items() if v<0}
    return result, dict(feasible_on_added_rows=not failed,minimum_slack=values[worst],failed=failed,
                        worst=worst,orientations=observations)


def controls(fixture):
    F, _, _, walls, gram, vertices, _, _, _ = fixture.example()
    vertices = [frozenset(v) for v in vertices]
    checked_walls = checked_edges = checked_pairs = simple_walls = nonempty_masks = 0
    sizes = {}
    for vertex in vertices:
        remote = sorted(vertex)
        n = len(remote)
        B = [[gram[a][b]/2 for b in remote] for a in remote]
        C = fixture.inverse(B,F)
        simple = all(B[a][b] == 0 or B[a][b] == Q(-1,2) for a in range(n) for b in range(a))
        projections = [omitted_inverse(C,k) for k in range(n)]
        edge_neighbours = []
        for a in remote:
            ends = [v for v in vertices if vertex-{a} <= v]
            assert len(ends)==2 and vertex in ends
            across, = [v for v in ends if v != vertex]
            entering, = across-vertex
            edge_neighbours.append(entering)
        capacities = []
        for i in range(len(walls)):
            z = [-gram[i][a]/2 for a in remote]
            ds = [F(1)-sum((z[a]*z[b]*c for a,b,c in co if c!=0),F(0)) for co in projections]
            capacities.append(ds)
            assert all((F(1)-d).sign()>=0 for d in ds)
            if i in vertex:
                assert all(d==(F(1)/C[k][k] if i==a else 0) for k,(a,d) in enumerate(zip(remote,ds)))
                continue
            # Missing faces are reconstructed from the independently stored
            # incidence list. No Gram sign from the Schur test supplies a face.
            traces = [v & vertex for v in vertices if i in v]
            missing = []
            for m in range(1,n+1):
                for choice in combinations(remote,m):
                    T = frozenset(choice)
                    if not any(s<=T for s in missing) and not any(T<=tr for tr in traces):
                        missing.append(T)
            assert missing and max(map(len,missing))<=4
            common = frozenset.intersection(*missing)
            assert common == {a for a,w in zip(remote,edge_neighbours) if w==i}
            assert common == {a for a,d in zip(remote,ds) if d.sign()>0}
            assert all(d.sign()!=0 for d in ds)
            for T in missing:
                sizes[len(T)] = sizes.get(len(T),0)+1
            bound = WALL_CAP if simple else Q(4)
            assert (F(bound)-sum((d for d in ds if d.sign()>0),F(0))).sign()>=0
            checked_walls += 1
            simple_walls += int(simple)
            nonempty_masks += int(bool(common))
        for proximal in vertices:
            if proximal==vertex:
                continue
            for k,old in enumerate(remote):
                entering = edge_neighbours[k]
                # In the fixture use the sharper bound exactly when the
                # old/entering pair has disjoint support in the chamber.
                disjoint = not any({old,entering}<=v for v in vertices)
                cap = F(1) if disjoint else F(1)+F(1)/C[k][k]
                sum_pos = sum((capacities[i][k] for i in proximal if capacities[i][k].sign()>0),F(0))
                assert (cap-sum_pos).sign()>=0
                checked_edges += 1
            checked_pairs += 1
    assert simple_walls and nonempty_masks and checked_pairs==41*40
    return dict(vertices=len(vertices),ordered_vertex_pairs=checked_pairs,
                edge_capacities=checked_edges,external_walls=checked_walls,
                simply_laced_external_walls=simple_walls,nonempty_closing_masks=nonempty_masks,
                minimal_blocker_size_multiplicities={str(k):v for k,v in sorted(sizes.items())})
