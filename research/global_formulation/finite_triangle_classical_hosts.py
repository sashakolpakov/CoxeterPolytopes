"""A common corner cover for compact triangles with A/B/D marked hosts.

At a nonright finite corner, its two sidewalls belong to one spherical
component C_a of the deletion of the opposite mark a. For three such
corners all marks belong to one native component G. All static spectators
are positive definite. The Schur complement on the triangle's plane has a
negative direction (three independent projected side normals span its
Lorentz space), hence G has a negative direction. This signed Gram input
is essential even when all original bond labels equal three.

As in finite_triangle_pruned, U_a is the union of components of G-a other
than C_a. Each attaches only through a and lies in both C_b and C_c.
The U_a are disjoint. After pruning their union, H-a is connected and
is an induced subtree of C_a, obtained by removing the other two pendant
sets. For C_a of type A, B or D, H-a is a path, or has a unique fork
with two single-edge arms. A surviving double bond in a path is terminal.
All three marks have the same degree d in H by counting edges in the
three tree deletions. If d>=3, choose three neighbors of a. The paths
between pairs of them in H-a each form a cycle with a. Both other marks
must meet each such path, although their intersection consists only of
the tree median. Thus d=1 or 2.

For d=1, H is a tree with three distinct marked leaves. Removing a leaf
changes the degree of only one other node. Since H-a has at most one fork
and maximum degree three, H has either a single degree-four node, or one
or two nodes of degree three. Higher degrees and three or more branches
cannot survive these deletions. A degree-four node has all three marks
as immediate neighbors, and remains a fork after any deletion; its fourth
arm is unrestricted. If H has two forks, each marked leaf must be adjacent
to one. Two marks touch the same fork; the third touches the other, since
three marked leaf neighbors would leave no connection to the other fork.
Delete the third: the surviving pair is in the ball of radius one about
the intact fork.

With a single degree-three node, all three leaves are marked. Write the
three arm lengths in increasing order. If all lengths were >=2, truncating
one leaf would leave two long arms at the fork, which is impossible in D.
If exactly one arm has length one, truncating either of the two long arms
forces that arm to have had length two, so the shape is (1,2,2). Delete
one long leaf: the other marks are within two steps of an intact fork.
In (1,1,L), L>=2, deleting the long leaf leaves the other marks at a fork.
For the remaining claw (1,1,1) every pair of surviving marks has distance
two, so charge one third at each corner. A fork or the indicated paths in
H-a persists in its spherical supertree C_a.

For d=2, H is unicyclic and all three marks lie on the cycle. If a cycle
vertex v has a hanging branch, v is unmarked because its degree exceeds
two. All marks must be at cyclic distance at most two from v; deleting a
more distant mark leaves a fork with TWO long cycle arms. There are only
two neighbors of v on the cycle, so choose a deletion at distance two.
It leaves an intact fork at v and both other marks within distance two:
their paths of length at most two from v cannot go through the deleted
vertex. This argument allows additional hanging branches.

For a bare cycle with a double bond, each deletion either removes a bond
endpoint or makes the bond terminal in the surviving path. Hence all
marks are in the two endpoints and their immediate cycle neighbors. Delete
a mark outside the endpoints. Both other marks then belong to the closed
one-neighborhood of the surviving double bond. The same reasoning works
with additional double bonds, since one specified surviving bond suffices.
No higher multiplicity occurs in three A/B/D hosts.

For a bare simply-laced cycle, some U_a must be nonempty: without it G
would be an affine cycle and could not have the required negative direction.
Both other marks are at cyclic distance at most two from a, since any
more distant deletion would leave at a the surviving private branch and
two long cycle arms. A deletion at distance two leaves a fork at a with
both remaining marks within its two-ball. If instead both other marks are
neighbors of a, deleting either leaves an adjacent pair, giving a half
at each of those two distinct corners. This exhausts all possible cores
without a bound on private or static component sizes.

Count the maximum applicable weight on each unordered pair in a component:
1/2 for distance one, 1/3 for distance two, one in a fork two-ball or a
double-bond's closed one-neighborhood. Each actual marked pair determines
one two-face at its finite vertex. Any corner with a nonclassical marked
host may cover its triangle alone; count all unordered pairs in that host.
Both rows thus apply to all compact two-faces of finite-volume polytopes,
including polytopes with cusps. The second uses the independently proved
3m<n dichotomy from finite_triangle_path_hosts: an intermediate component
pays its vertex's whole corner supply. Among remaining triangles, if one
marked host has full rank then all three do, and the existing connected
triangle cover applies. No finite forest, label, or affine cusp is omitted.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb

from . import conic, finite_triangle_path_hosts as paths, shared_mixed_edges as mixed
from . import supporting_counts
from .moments import Program


N = mixed.N
BANK = "finite_triangle_classical_hosts"
SOURCES = tuple(sorted(set((*paths.SOURCES,
    "research/global_formulation/finite_triangle_classical_hosts.py"))))


def _pairs(graph):
    weights = {}
    def pay(nodes, amount):
        for pair in combinations(sorted(nodes),2):
            weights[pair] = max(weights.get(pair,0),amount)
    for x,neighbors in enumerate(graph):
        for y,label in neighbors.items():
            pay((x,y),F(1,2))
            if label==4:
                pay({x,y,*neighbors,*graph[y]},F(1))
        pay(neighbors,F(1,3))
        if len(neighbors)==3:
            ball = {x,*neighbors}
            for y in neighbors:
                ball.update(graph[y])
            pay(ball,F(1))
    return weights


@cache
def _cost(kind,rank):
    if kind not in ("A","B","D"):
        return F(comb(rank,2))
    return sum(_pairs(supporting_counts.labelled_graph(kind,rank)).values(),F(0))


def row_forms(parent):
    finite,_,scale,_ = mixed._populations(parent)
    names = set(parent["variables"])
    right = ("polygon_status_triangle_0_0_right" if "polygon_status_triangle_0_0_right" in names
             else "triangle_right_corner")
    if not {right,"triangles_with_0_ideals"} <= names:
        raise ValueError("Require the compact triangle count and a right-corner supply")
    rows = {}
    for mode in ("all_ranks","full_rank_gap"):
        row = {"triangles_with_0_ideals":F(-1),right:F(1)}
        for (kind,r),slot in finite.items():
            if mode=="full_rank_gap" and r==N:
                weight = paths._full(kind,N)
            elif mode=="full_rank_gap" and r>paths.MAX_SMALL:
                weight = F(comb(N,2))
            else:
                weight = _cost(kind,r)
            if weight:
                row[slot] = scale*weight/N**3
        rows[mode] = row
    return rows


def extend(parent):
    if BANK in parent["metadata"]:
        raise ValueError("The classical marked host family is already present")
    rows = row_forms(parent)
    p = Program()
    for name,row in rows.items():
        p.ge(BANK+"_"+name,row)
    details = dict(dimension=N,added_coordinates=0,added_scalar_rows=len(p.blocks),
        scope="all three spherical marked hosts and all private/static components",
        adjacent_weight="1/2",distance_two_weight="1/3",fork_or_bond_neighborhood_weight=1,
        normalization="finite component occurrences per two-face",uniform_lift=__doc__,
        accepted_bounds_changed=False)
    return conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                       dict(parent["metadata"],**{BANK:details})),details


def _arms(lengths):
    edges,tips = [],[]
    following = 1
    for length in lengths:
        tip = 0
        for _ in range(length):
            edges.append((tip,following,3))
            tip,following = following,following+1
        tips.append(tip)
    return edges,tips


def _cycle(order,double=False):
    return [(i,(i+1)%order,4 if i==0 and double else 3) for i in range(order)]


def _fixture(edges,marks):
    """Read native labeled deletion components, rather than the intended shape name."""
    order = 1+max(max(a,b) for a,b,_ in edges)
    graph = [{} for _ in range(order)]
    for a,b,value in edges:
        graph[a][b] = graph[b][a] = value
    weights = []
    for a in marks:
        b,c = sorted(set(marks)-{a})
        seen,stack = {b},[b]
        while stack:
            x = stack.pop()
            unseen = set(graph[x])-seen-{a}
            seen.update(unseen)
            stack.extend(unseen)
        if c not in seen or supporting_counts.family(graph,seen) not in ("A","B","D"):
            raise ValueError("The fixture failed its spherical marked-host hypothesis")
        nodes = sorted(seen)
        index = {x:i for i,x in enumerate(nodes)}
        host = [{index[y]:v for y,v in graph[x].items() if y in seen} for x in nodes]
        weights.append(_pairs(host).get((index[b],index[c]),F(0)))
    return weights


def _simple_gram(edges,vector):
    if any(label!=3 for _,_,label in edges):
        raise ValueError("Only unit single bonds have this rational norm-two Gram formula")
    return 2*sum(x*x for x in vector)-2*sum(vector[a]*vector[b] for a,b,_ in edges)


def local_checks():
    fixtures = []
    for lengths in ((1,1,1),(1,1,6),(1,2,2),(1,1,1,2)):
        edges,tips = _arms(lengths)
        fixtures.append((edges,tips[:3]))
    # Two distinct trivalent centers, with two leaf marks at one and the
    # third at the other. The fourth leaf is deliberately unmarked.
    fixtures += [([(0,1,3),(0,2,3),(0,3,3),(1,4,3),(1,5,3)],(2,3,4)),
        (_cycle(8)+[(0,8,3)],(1,7,2)),          # branch at unmarked 0
        (_cycle(8)+[(0,8,3)],(0,1,2)),          # branch at a mark, distance-two deletion
        (_cycle(8)+[(0,8,3)],(0,1,7)),          # two adjacent half-payments
        (_cycle(8,True),(7,1,2)),                # surviving terminal double bond
        (_cycle(3,True),(0,1,2))]                # degenerate cyclic neighbor positions
    for edges,marks in fixtures:
        if sum(_fixture(edges,marks)) < 1:
            raise ValueError("An admissible classical marked core lost its payment")
    if sorted(_fixture(_cycle(8)+[(0,8,3)],(0,1,7)))!=[0,F(1,2),F(1,2)]:
        raise ValueError("The two distinct half-payments are not sharp on the private-branch fixture")

    # Separate the graph classification from the signed Gram hypothesis.
    # Extending an affine D4 leaf gives an explicit negative rational
    # quadratic value. A simple cycle instead has Gram=sum (x_i-x_j)^2.
    extended_four,tips = _arms((1,1,1,2))
    if _simple_gram(extended_four,[4,2,2,2,2,1])!=-2:
        raise ValueError("A genuine negative Gram direction was lost")
    circle = _cycle(12)
    vector = list(range(12))
    if (_simple_gram(circle,vector)!=sum((vector[i]-vector[(i+1)%12])**2 for i in range(12))
            or _simple_gram(circle,[1]*12)!=0 or any(_fixture(circle,(0,4,8)))):
        raise ValueError("The zero-payment affine-cycle Gram control changed")
    # For a cycle with one double bond the all-ones Gram value is
    # 2-2*sqrt(2)<0, since its other order-1 bonds have norm-two entry -1.
    for r in range(2,N+1):
        if _cost("A",r) != F(r-1,2)+F(r-2,3):
            raise ValueError("Incorrect distance-one and distance-two path capacity")
    stub = mixed._fixture()
    parent = conic.model([*stub["variables"],"triangles_with_0_ideals"],[],(),stub["metadata"])
    finite,_,sf,_ = mixed._populations(parent)
    rows = row_forms(parent)
    if (rows["full_rank_gap"][finite["D",N]]!=sf*F(32,3)/N**3
            or rows["all_ranks"][finite["E",8]]!=sf*comb(8,2)/N**3
            or rows["all_ranks"][finite["A",17]]!=sf*13/N**3):
        raise ValueError("Full-rank, escape or ordinary path supply lost its native normalization")
    child,details = extend(parent)
    if (child["variables"]!=parent["variables"] or child["equations"]!=parent["equations"]
            or details["added_scalar_rows"]!=2):
        raise ValueError("The classical-host extension changed a parent coordinate or equality")
    return dict(status="FINITE_TRIANGLE_CLASSICAL_HOSTS_LOCAL_CHECKS_PASSED",
        distinct_labeled_graph_controls=len(fixtures),adjacent_half_payments_sharp=True,
        exact_negative_gram_control=-2,affine_cycle_zero_payment_and_sum_of_squares=True,
        ordinary_path_closed_form_ranks=N-1,complete_exceptional_escape=True,
        accepted_bounds_changed=False)
