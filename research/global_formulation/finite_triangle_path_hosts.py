"""Shared compact triangles with path hosts, and a uniform full-rank dichotomy.

A compact nonright triangle has three original sidewalls (the marks). In
each marked deletion the two remaining marks belong to the same spherical
component, since otherwise the corner is right. All three marks therefore
lie in one component G of the full star. The other, static, components are
spherical. The Schur complement of the supporting walls is the Gram matrix
of the three sides of a genuine hyperbolic triangle and has a negative
direction. Thus G has a negative direction. None of this requires a globally
compact polytope.

Write C_a for the component containing b,c in G-a, and U_a for the other
components of G-a. Each private component attaches only through a. It lies
in both C_b and C_c, because it can reach a avoiding b and c. Consequently
the three private sets are disjoint. Removing all three from G gives H, and
H-a is C_a with pendant sets U_b and U_c removed. Static components occur
in none of these formulas. In particular |U_a|=|G|-1-|C_a|.

Suppose all three C_a are simple A paths. Every H-a is a path containing
two marks. Edge-counting gives a common degree d of the marks in H. The
tree-median argument of finite_triangle_completions rules out d>=3: in
H-a, one path connects each pair of three neighbors of a. Both other marks
must lie on all three paths to destroy their cycles with a, yet the three
paths have just one common vertex. Hence d=1 or 2. If d=1, H is a tree
with three marked leaves. A branch vertex must neighbor every mark, since
any deletion giving a path removes a neighbor of that branch. It has degree
three, so H is exactly the claw. In C_a the remaining two marks are at
distance two. The private sets at these marks extend the two ends of the
three-node path, one pendant A path at each nonempty end.

If d=2, H is unicyclic and all marks are on its cycle. A hanging branch
would give a cycle vertex of degree at least three, different from every
mark. Every mark would have to be a cycle neighbor of that vertex, which
has just two. Thus H is a pure cycle, all of whose bonds are simple (each
is visible in an A deletion). Some U_a is nonempty since otherwise G is
this affine cycle and has no negative direction. If U_a is nonempty, both
other marks neighbor a on the cycle: deleting a nonneighbor would leave
at least three neighbors of a in a path. When the cycle is a triangle
the two surviving marks are adjacent. On a longer cycle only one private
set can be nonempty, since two such marks would force all three marks to be
pairwise adjacent. Deleting its mark leaves the other two at opposite ends
of C_a. This proves the heterogeneous A-path weights below.

If all three A paths have the same rank r>=5, the sizes |U_a| all equal
u, regardless of the static spectators. In the claw case r=2u+3. In the
cycle case positivity of u at all three marks forces a triangle and hence
r=2u+2. At each vertex with nonempty U_a that set is a single A_u component:
in either other deletion it extends an end of the path by u nodes. Thus
the remaining two marks at each corner form the unique central pair,
separated by two steps for odd r and one for even r. This gives two
alternative capacities. Each A_r occurrence supplies its central pair
once. Each private A_u occurrence can accompany at most floor((n-u)/r)
such central pairs at its vertex. In either bound charge one third at each
of the three corners. All other small nontrivial hosts may pay at any pair.

Finally fix m with 3m<n. A vertex carrying any component of intermediate
rank m<s<n pays for all its binomial(n,2) face corners. Among the remaining
vertices, each component is either small or has full rank. If some C_a
has full rank, there are no static components. A small C_c would give
|U_c|=n-|C_c|>2m. At the full vertex c has at most three neighbors and
has a path to the other surviving mark. Each private component needs at
least one further neighbor, so at most two are possible. As components of
the vertex at c they have rank at most m, a contradiction. All full-rank
corners thus occur together and the existing three-connected-endpoint
weight of finite_triangle_completions covers their triangle. The argument
works at every n>=9 with 3m<n and is instantiated at n=57. Increasing
m up to floor((n-1)/3) weakens the charge on intermediate components and
therefore suffices for this family.
"""
from fractions import Fraction as F
from functools import cache
from math import comb

from . import conic, finite_triangle_completions as connected
from . import finite_triangle_pruned as pruned, shared_mixed_edges as mixed, supporting_counts
from .moments import Program


N = mixed.N
MAX_SMALL = (N-1)//3
BANK = "finite_triangle_path_hosts"
SOURCES = tuple(sorted(set((*pruned.SOURCES,*mixed.SOURCES,
    "research/global_formulation/finite_triangle_path_hosts.py",
    "research/global_formulation/finite_triangle_completions.py",
    "research/global_formulation/finite_triangle_pruned.py",
    "research/global_formulation/supporting_counts.py"))))


def _path_weight(rank):
    if rank<2:
        return F(0)
    # The end pair also appears among the short pairs at ranks 2 and 3.
    return F(rank-1+max(0,rank-2),3)+(F(2,3) if rank<=3 else F(1))


@cache
def _full(kind,n):
    graph = supporting_counts.labelled_graph(kind,n)
    return sum(connected._weights(graph).values(),F(0))


def _weight(key,n,m,rank,mode):
    kind,s = key
    if s==n:
        return _full(kind,n)
    if s>m:
        return F(comb(n,2))
    if mode=="all_paths":
        return _path_weight(s) if kind=="A" else F(comb(s,2))
    private = (rank-2)//2
    if key==("A",rank):
        return F(1,3) if mode=="central" else F(0)
    amount = F(comb(s,2))
    if mode=="private" and key==("A",private):
        amount += F((n-private)//rank,3)
    return amount


def row_forms(parent):
    finite,_,scale,_ = mixed._populations(parent)
    names = set(parent["variables"])
    if "triangles_with_0_ideals" not in names:
        raise ValueError("Require the count of triangles with three finite vertices")
    right = ("polygon_status_triangle_0_0_right" if "polygon_status_triangle_0_0_right" in names
             else "triangle_right_corner")
    if right not in names:
        raise ValueError("Require a triangular right-corner supply")
    families = [(None,"all_paths")]+[(r,mode) for r in range(5,MAX_SMALL+1)
                                    for mode in ("central","private")]
    rows = {}
    for r,mode in families:
        key = mode if r is None else f"{mode}_A{r}"
        row = {"triangles_with_0_ideals":F(-1),right:F(1)}
        for t,slot in finite.items():
            cost = _weight(t,N,MAX_SMALL,r,mode)
            if cost:
                row[slot] = scale*cost/N**3
        rows[key] = row
    return rows


def extend(parent):
    if BANK in parent["metadata"]:
        raise ValueError("The finite path-host family is already present")
    p = Program()
    rows = row_forms(parent)
    for name,row in rows.items():
        p.ge(BANK+"_"+name,row)
    details = dict(dimension=N,maximum_small_rank=MAX_SMALL,
        complete_homogeneous_path_ranks=list(range(5,MAX_SMALL+1)),
        heterogeneous_all_A_paths=True,added_coordinates=0,added_scalar_rows=len(p.blocks),
        normalization="finite component occurrences per two-face",uniform_lift=__doc__,
        accepted_bounds_changed=False)
    meta = dict(parent["metadata"],**{BANK:details})
    return conic.model(parent["variables"],[*parent["blocks"],*p.blocks],
                       parent["equations"],meta),details


def _path_fixture(shape,private_sizes):
    """Construct each marked star, then read the paths after literal node deletions."""
    if shape=="claw":
        edges = [(0,3),(1,3),(2,3)]
        next_node = 4
    elif shape=="triangle":
        edges = [(0,1),(1,2),(2,0)]
        next_node = 3
    else:
        # 1 and 2 are the two neighbors of the unique nonempty private mark 0.
        edges = [(0,1),(1,3),(3,4),(4,5),(5,2),(2,0)]
        next_node = 6
    for mark,size in enumerate(private_sizes):
        tip = mark
        for _ in range(size):
            edges.append((tip,next_node))
            tip,next_node = next_node,next_node+1
    graph = [set() for _ in range(next_node)]
    for a,b in edges:
        graph[a].add(b)
        graph[b].add(a)
    values = []
    for a in range(3):
        b,c = [i for i in range(3) if i!=a]
        dist = {b:0}
        stack = [b]
        while stack:
            x = stack.pop()
            neighbors = graph[x]-{a}
            if len(neighbors)>2:
                raise ValueError("A purported path fixture contains a surviving fork")
            for y in neighbors-dist.keys():
                dist[y] = dist[x]+1
                stack.append(y)
        if len(dist)!=len(graph)-1-private_sizes[a]:
            raise ValueError("Private or static nodes leaked into the marked path")
        endpoints = [x for x in dist if len(graph[x]-{a})==1]
        if len(endpoints)!=2:
            raise ValueError("The marked fixture component is not a path")
        weight = F(1) if set(endpoints)=={b,c} else F(int(dist[c]<=2),3)
        values.append((len(dist),dist[c],weight))
    return values


def local_checks():
    for r in range(5,MAX_SMALL+1):
        u = (r-2)//2
        values = _path_fixture("claw" if r%2 else "triangle",(u,)*3)
        if any((size,d)!=(r,1+r%2) for size,d,_ in values):
            raise ValueError("Equal private sizes failed the homogeneous path formula")
        if (_weight(("A",r),N,MAX_SMALL,r,"central")!=F(1,3)
                or _weight(("A",r),N,MAX_SMALL,r,"private")!=0
                or _weight(("A",u),N,MAX_SMALL,r,"private")!=comb(u,2)+F((N-u)//r,3)):
            raise ValueError("Incorrect native or private A-path supply")
    for shape,sizes in (("claw",(0,2,5)),("triangle",(0,1,4)),("long",(3,0,0))):
        if sum(w for _,_,w in _path_fixture(shape,sizes))<1:
            raise ValueError("A heterogeneous path configuration was underpaid")
    for r in range(1,MAX_SMALL+1):
        expected = sum(max(F(int(j-i<=2),3),F(i==0 and j==r-1))
                       for j in range(r) for i in range(j))
        if _path_weight(r)!=expected:
            raise ValueError("The all-path weight double counted an endpoint pair")
    # Check the complete population scaling and the face marginal on a tiny
    # frozen-parent fixture. Components are counted extensively in units sf/n^3.
    stub = mixed._fixture()
    parent = conic.model([*stub["variables"],"triangles_with_0_ideals"],[],(),stub["metadata"])
    finite,_,sf,_ = mixed._populations(parent)
    rows = row_forms(parent)
    selected = rows["private_A17"]
    for key,cost in {("A",1):0,("A",17):0,("B",5):10,("D",5):10,("D",57):F(32,3),
                     ("E",6):15,("A",19):comb(N,2),("A",7):F(65,3)}.items():
        if selected.get(finite[key],0)!=sf*cost/N**3:
            raise ValueError("A complementary, private or full-rank cost changed")
    if selected.get("triangles_with_0_ideals")!=-1 or selected.get("triangle_right_corner")!=1:
        raise ValueError("The compact triangle demand or right-corner charge changed")
    child,details = extend(parent)
    if (parent["variables"]!=child["variables"] or parent["equations"]!=child["equations"]
            or len(rows)!=details["added_scalar_rows"]):
        raise ValueError("The path-host family failed its retention or scope count")
    return dict(status="FINITE_TRIANGLE_PATH_HOST_CHECKS_PASSED",
        homogeneous_ranks=list(range(5,MAX_SMALL+1)),unequal_private_shapes=3,
        complete_global_rows=len(rows),source_units_and_complement_checked=True,
        accepted_bounds_changed=False)
