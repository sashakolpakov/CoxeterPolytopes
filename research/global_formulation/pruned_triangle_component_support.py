"""Compact triangle cover conditioned on the native types of private branches.

Fix ANY subset S of all spherical A/B/D component types. A compact
triangle with a right corner uses one unit there. If any of its vertices
has a component outside S, charge one such occurrence instead. Each
occurrence is at one finite simple vertex and can be charged by at most
binom(n,2) different triangles. All other compact triangles have three
nonright corners and supported native components at all three vertices.

Apply the simultaneous three-deletion proof of finite_triangle_classical_hosts.
Write C_a for the host of marks b,c after deleting a. The components U_b
which attach privately to b are whole components of the vertex diagram
after deleting b. In particular their labelled types belong to S. Inside
C_a they are pendant at b; the analogous assertion holds at c. Define
E(b,c) to be the multiset of components of C_a-b other than the branch
which contains c. If b is a leaf of the pruned tree H-a, its sole neighbor
in H-a points towards c, and E(b,c) consists exactly of U_b.

All core cases in the cited proof have a corner with both marks in one
fork two-ball or double-bond neighborhood, with two exceptions. For the
three unit-arm claw, each deletion leaves two leaves at distance two.
Give 1/3 only if both exterior multisets E(b,c), E(c,b) use types in S.
For the bare simple cycle with a nonempty private U_b and both other marks
adjacent to b, deleting either neighbor leaves a pair at distance one;
b is a leaf of the residual path H-a, also for a three-cycle. Give 1/2
only if one exterior multiset is nonempty and uses only types in S.
The two distinct half payments cover that triangle. A bare unadorned
simply-laced cycle is affine and cannot be the signed triangle component.
Taking the maximum applicable weight on each unordered native pair counts
every physical corner at most once. Static spectators are unrestricted.
The row is valid for polytopes with ideal vertices as only compact
triangles are on its left. All populations are per two-face.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb

from . import conic, finite_triangle_classical_hosts as classical
from . import shared_mixed_edges as mixed, supporting_counts
from .moments import Program


N = mixed.N
BANK = "pruned_triangle_component_support"
SOURCES = tuple(sorted(set((*classical.SOURCES,
    "research/global_formulation/pruned_triangle_component_support.py"))))


def _exterior(graph):
    """At i, discard the unique component of T-i containing j."""
    answer = []
    for i,adjacent in enumerate(graph):
        branches = []
        for v in adjacent:
            seen,stack = {v},[v]
            while stack:
                fresh = set(graph[stack.pop()])-seen-{i}
                seen.update(fresh)
                stack.extend(fresh)
            branches.append((seen,(supporting_counts.family(graph,seen),len(seen))))
        if sum(len(nodes) for nodes,_ in branches)!=len(graph)-1:
            raise ValueError("A native triangle host is not a tree")
        answer.append({j:tuple(t for nodes,t in branches if j not in nodes)
                       for j in range(len(graph)) if j!=i})
    return answer


def _weights(graph,support):
    outside = _exterior(graph)
    result = {}
    for (a,b),weight in classical._pairs(graph).items():
        left,right = outside[a][b],outside[b][a]
        if weight==1:
            result[a,b] = F(1)
        elif weight==F(1,2):
            if any(side and all(t in support for t in side) for side in (left,right)):
                result[a,b] = weight
        elif weight==F(1,3):
            if all(t in support for side in (left,right) for t in side):
                result[a,b] = weight
        else:
            raise ValueError("Unrecognized closed triangle cover case")
    return result


@cache
def _cost(t,support):
    return sum(_weights(supporting_counts.labelled_graph(*t),frozenset(support)).values(),F(0))


def _form(parent,support):
    finite,_,sf,_ = mixed._populations(parent)
    if len(set(support))!=len(support) or any(t not in finite or t[0] not in ("A","B","D") for t in support):
        raise ValueError("Expected a subset of the complete spherical classical types")
    compact,right = "triangles_with_0_ideals","polygon_status_triangle_0_0_right"
    if right not in parent["variables"]:
        right = "triangle_right_corner"
    if not {compact,right}<=set(parent["variables"]):
        raise ValueError("Missing compact triangle and triangle right-corner marginals")
    row = {compact:F(-1),right:F(1)}
    for t,slot in finite.items():
        cost = _cost(t,support) if t in support else comb(N,2)
        if cost:
            row[slot] = sf*cost/N**3
    return row


def _eval(row,point):
    if any(isinstance(point[v],float) for v in row):
        raise ValueError("The source pricing point must be exact")
    return sum((a*F(point[v]) for v,a in row.items()),F(0))


def extend(parent,point):
    """Select one universal alphabet inequality when the exact price is negative."""
    if BANK in parent["metadata"]:
        raise ValueError("The supported pruned triangle cover is already present")
    finite,_,_,_ = mixed._populations(parent)
    if any(isinstance(point[v],float) or F(point[v])<0 for v in finite.values()):
        raise ValueError("Expected exact nonnegative component populations")
    support = tuple(sorted(t for t,v in finite.items() if t[0] in ("A","B","D") and F(point[v])))
    row = _form(parent,support)
    slack = _eval(row,point)
    p = Program()
    if slack<0:
        p.ge(BANK+"_cover",row)
    details = dict(n=N,selected_support=support,parent_slack=slack,added_coordinates=0,
                   added_scalar_rows=len(p.blocks),off_support_toll=comb(N,2),
                   uniform_lift=__doc__,accepted_bounds_changed=False)
    return conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                       dict(parent["metadata"],**{BANK:details})),details


def verify_pricing(parent,point,details):
    support = tuple(tuple(t) for t in details["selected_support"])
    actual = _eval(_form(parent,support),point)
    if actual!=F(details["parent_slack"]) or int(actual<0)!=details["added_scalar_rows"]:
        raise ValueError("Failed exact native alphabet price replay")
    return actual


def _fixture(edges,marks,support):
    graph = [{} for _ in range(1+max(max(a,b) for a,b,_ in edges))]
    for a,b,m in edges:
        graph[a][b] = graph[b][a] = m
    weights = []
    for a in marks:
        b,c = sorted(set(marks)-{a})
        seen,stack = {b},[b]
        while stack:
            fresh = set(graph[stack.pop()])-seen-{a}
            seen.update(fresh)
            stack.extend(fresh)
        if c not in seen or supporting_counts.family(graph,seen) not in ("A","B","D"):
            raise ValueError("Expected a classical connected marked host")
        ids = {v:i for i,v in enumerate(sorted(seen))}
        native = [{ids[y]:label for y,label in graph[x].items() if y in ids} for x in sorted(seen)]
        weights.append(_weights(native,support).get((ids[b],ids[c]),F(0)))
    return weights


def local_checks():
    one = ("A",1)
    # The same two half-charge hosts lose both charges when the opposite
    # endpoint's mandatory *whole* singleton component is disallowed.
    decorated = classical._cycle(8)+[(0,8,3)]
    if (sorted(_fixture(decorated,(0,1,7),{one}))!=[0,F(1,2),F(1,2)] or
            any(_fixture(decorated,(0,1,7),set()))):
        raise ValueError("Incorrect native-private half payments")
    claw,marks = classical._arms((1,1,1))
    if _fixture(claw,marks,set())!=[F(1,3)]*3:
        raise ValueError("Unadorned claw leaf-pair identity failed")
    decorated_claw = claw+[(marks[0],4,3)]
    if _fixture(decorated_claw,marks,{one})!=[F(1,3)]*3:
        raise ValueError("Decorated claw did not retain its exact private component")
    if sum(_fixture(decorated_claw,marks,set()))!=F(1,3):
        raise ValueError("The two claw payments requiring a singleton did not disappear")
    # On a long path the only adjacent pairs which can use a nonempty
    # exterior A1 are (second,third) counting from either tip.
    if _cost(("A",17),(one,("A",17)))!=1 or classical._cost("A",17)!=13:
        raise ValueError("The supported private branch failed to sharpen the long path")
    stub = mixed._fixture()
    parent = conic.model([*stub["variables"],"triangles_with_0_ideals"],[],(),stub["metadata"])
    finite,_,sf,_ = mixed._populations(parent)
    point = dict.fromkeys(parent["variables"],F(0))
    point[finite["A",17]] = point[finite[one]] = F(1)
    point["triangles_with_0_ideals"] = 1
    child,details = extend(parent,point)
    row = _form(parent,tuple(details["selected_support"]))
    if (row[finite["E",8]]!=sf*comb(N,2)/N**3 or row[finite["A",17]]!=sf/N**3 or
            child["variables"]!=parent["variables"] or not verify_pricing(parent,point,details)<0):
        raise ValueError("Incorrect universal exception toll or native normalization")
    return dict(positive_and_negative_private_branch_controls=True,decorated_claw=True,
                native_path_A17_before=13,native_path_A17_after=1,off_support_toll=comb(N,2))
