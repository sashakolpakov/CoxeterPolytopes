"""Count walls by the order of their surviving native connected component.

For a spherical white forest W, mu_h(W) is h times the number of rank-h
components. A uniformly marked white wall of a 2-face at n=57 has law
mu_h(W)/55. Every entry below is an integer sum of mu, before that
division. Native slots use graph order: an untouched affine type of
positive rank r has r+1 native nodes. Actual cusp white forests always
delete at least one native node in every affine factor; all their surviving
orders are spherical ranks.

The component schemas and labels are supporting_counts.labelled_graph and
shared_mixed_edges._types. Coarse and regular intra-component pair gates
are the retained rules of coarse_face_capacity and face_rank_regular.
At a finite vertex, cross-component pairs receive neither intra-component
payment. Cross-component half-coupons are a separate payment term.

For each first deletion a, root the residual forest. A second deletion b
splits its tree into the descendant subtree at each child of b, plus
the parent side of size |tree|-|subtree(b)|. Other trees are unchanged.
Processing each unordered pair once uses quadratic time on the bounded
degree diagrams, including affine cycles whose first deletion is a path.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb, prod
from typing import NamedTuple

from . import coarse_face_capacity as coarse, face_rank_regular as regular_rule
from . import shared_mixed_edges as mixed, supporting_counts

N = mixed.N
SOURCE = "research/global_formulation/marked_support_census.py"
SOURCES = tuple(sorted(set((*regular_rule.SOURCES,*coarse.SOURCES,*mixed.SOURCES,
                           "research/global_formulation/supporting_counts.py",SOURCE))))


class NativeCensus(NamedTuple):
    order: int
    intact: tuple
    single: tuple
    double: tuple
    coarse: tuple
    regular: tuple
    pair_count: int
    coarse_count: int
    regular_count: int


def _root_after_one(graph,deleted):
    m = len(graph)
    parent = [-1]*m
    parent[deleted] = -2
    children = [[] for _ in graph]
    subtree = [1]*m
    groups,which = [],[-1]*m
    for root in range(m):
        if parent[root]!=-1:
            continue
        parent[root] = root
        visit = [root]
        for u in visit:
            which[u] = len(groups)
            for v in graph[u]:
                if v==deleted or v==parent[u]:
                    continue
                if parent[v]!=-1:
                    raise ValueError("A native one-node deletion did not give a spherical forest")
                parent[v] = u
                children[u].append(v)
                visit.append(v)
        for u in reversed(visit[1:]):
            subtree[parent[u]] += subtree[u]
        groups.append(len(visit))
    if sum(groups)!=m-1:
        raise ValueError("Lost nodes after the first native deletion")
    return groups,which,children,subtree


@cache
def native(t,affine=False):
    """Return rank-indexed tuples of length 58 and physical native pair counts."""
    if t not in mixed._types(affine):
        raise ValueError("Unregistered finite/affine native type")
    graph = supporting_counts.labelled_graph(*t,affine)
    m = len(graph)
    if m!=t[1]+int(affine) or not 1<=m<=N:
        raise ValueError("Incorrect native type order")
    intact,single,double,coarse_hist,regular_hist = ([0]*(N+1) for _ in range(5))
    intact[m] = m
    # _lost also verifies the length against the established finite/affine
    # regular pair counts, independently of the histogram arithmetic.
    lost = frozenset(regular_rule._lost(t,affine))
    counted = paid = 0
    for i in range(m):
        parts,group,children,subtree = _root_after_one(graph,i)
        for s in parts:
            single[s] += s
        dist = coarse._distances(graph,i) if m>17 else None
        for j in range(i+1,m):
            k = group[j]
            sizes = [s for g,s in enumerate(parts) if g!=k]
            sizes.extend(subtree[v] for v in children[j])
            parent_side = parts[k]-subtree[j]
            if parent_side:
                sizes.append(parent_side)
            if sum(sizes)!=m-2 or any(s<=0 for s in sizes):
                raise ValueError("The two-deletion white components lost a wall")
            c = m<=17 or dist[j]<=9
            regular = c and (i,j) not in lost
            counted += c
            paid += regular
            for h in sizes:
                double[h] += h
                if c:
                    coarse_hist[h] += h
                if regular:
                    regular_hist[h] += h
    pairs = comb(m,2)
    if counted!=coarse.paid_pairs(*t,affine) or counted-paid!=len(lost):
        raise ValueError("The native marked census lost a parent pair payment")
    if affine:
        expected = sum(v[0] for v in regular_rule.colors._native_counts(*t))
        if expected!=2*paid:
            raise ValueError("Native affine regular units disagree with the parent two-ended degree census")
    elif paid!=regular_rule._cost(t,False,"regular"):
        raise ValueError("Native spherical regular units disagree with the parent")
    for hist,total in ((intact,m),(single,m*(m-1)),(double,pairs*(m-2)),
                       (coarse_hist,counted*(m-2)),(regular_hist,paid*(m-2))):
        if hist[0] or sum(hist)!=total or any(v%h for h,v in enumerate(hist) if h):
            raise ValueError("Incorrect marked-wall mass or nonintegral component multiplicity")
    return NativeCensus(m,*map(tuple,(intact,single,double,coarse_hist,regular_hist)),pairs,counted,paid)


def _formula(forest,affine):
    """Three complete-support identities used for independent local fixtures."""
    tables = [native(t,affine) for t in forest]
    physical = prod(c.order for c in tables) if affine else 1
    ambient = 1+sum(r for _,r in forest) if affine else sum(r for _,r in forest)
    result = []
    for hist_name,count_name in (("double","pair_count"),("coarse","coarse_count"),("regular","regular_count")):
        aggregate = [F(0)]*(N+1)
        counts = [getattr(c,count_name) for c in tables]
        pair_count = F(0)
        for i,t in enumerate(tables):
            m = t.order
            marked = getattr(t,hist_name)
            if affine:
                # One additional deleted node belongs to the varying factor.
                # If it belongs elsewhere, the local factor only deletes one.
                copies = F(physical,m)
                spectator_rate = sum((F(c,tables[j].order) for j,c in enumerate(counts) if i!=j),F(0))
                pair_count += copies*counts[i]
                for h in range(1,N+1):
                    aggregate[h] += copies*(marked[h]+t.single[h]*spectator_rate)
            else:
                other = ambient-m
                if hist_name=="double":
                    intact_weight,single_weight = comb(other,2),other
                else:
                    intact_weight,single_weight = sum(counts)-counts[i],0
                for h in range(1,N+1):
                    aggregate[h] += marked[h]+single_weight*t.single[h]+intact_weight*t.intact[h]
        if not affine:
            pair_count = comb(ambient,2) if hist_name=="double" else sum(counts)
        if sum(aggregate)!=(ambient-2)*pair_count:
            raise ValueError("The native sum has the wrong full face-support rank")
        result.append((tuple(aggregate),pair_count))
    return result


def _direct_fixture(forest,affine):
    """Construct the complete disjoint union anew and count marked walls by DFS."""
    graphs = [supporting_counts.labelled_graph(*t,affine) for t in forest]
    graph = {(k,i):{(k,j) for j in g[i]} for k,g in enumerate(graphs) for i in range(len(g))}
    flags = []
    for t,g in zip(forest,graphs,strict=True):
        m = len(g)
        small = regular_rule.cover._small_paid(t[0],m) if affine and m<=17 else ()
        features = {i for i,row in enumerate(g) if len(row)>=3 or any(v!=3 for v in row.values())}
        d = [coarse._distances(g,i) for i in range(m)]
        near = {i for i in range(m) if any(d[i][j]<=5 for j in features)}
        local = {}
        for i,j in combinations(range(m),2):
            ds = d[i][j]
            c = m<=17 or ds<=9
            if affine:
                r = ((i,j) in small) if m<=17 else ds<=5 or (ds<=9 and (i in near or j in near))
            else:
                r = m<=17 or ds<=8 or (ds<=9 and (len(g[i])==1 or len(g[j])==1))
            if r and not c:
                raise ValueError("A literal regular fixture pair is outside the coarse gate")
            local[i,j] = c,r
        flags.append(local)
    def corners():
        if not affine:
            for (p,i),(q,j) in combinations(graph,2):
                yield ((p,i),(q,j)),flags[p][i,j] if p==q else (False,False)
            return
        for varying,g in enumerate(graphs):
            for a,b in combinations(range(len(g)),2):
                choices = [((a,b),) if i==varying else ((j,) for j in range(len(other)))
                           for i,other in enumerate(graphs)]
                for pick in product(*choices):
                    yield tuple((i,j) for i,s in enumerate(pick) for j in s),flags[varying][a,b]
    hist = [[0]*(N+1) for _ in range(3)]
    totals = [0,0,0]
    for deleted,gate in corners():
        seen = set(graph)-set(deleted)
        sizes = []
        while seen:
            stack = [seen.pop()]
            rank = 0
            while stack:
                v = stack.pop()
                rank += 1
                following = seen.intersection(graph[v])
                seen.difference_update(following)
                stack.extend(following)
            sizes.append(rank)
        for p,take in enumerate((True,*gate)):
            if take:
                totals[p] += 1
                for h in sizes:
                    hist[p][h] += h
    return [(tuple(v),s) for v,s in zip(hist,totals,strict=True)]


def local_checks():
    finite = ((("A",3),("B",3),("A",3)),(("A",18),("B",2),("D",4)))
    cusps = ((("A",2),("C",2),("A",1)),(("A",20),("A",1),("C",2)))
    for affine,forests in ((False,finite),(True,cusps)):
        for forest in forests:
            direct = _direct_fixture(forest,affine)
            if direct!=_formula(forest,affine):
                raise ValueError("Three-factor literal corner count disagrees with native marked-wall sums")
        # Exercise all three distinct pair and payment masses.
        direct = _formula(forests[-1],affine)
        if not direct[0][1]>direct[1][1]>direct[2][1]:
            raise ValueError("The long native fixture did not distinguish both payment gates")
    a = native(("A",3))
    if (a.single[1],a.single[2],a.double[1])!=(2,4,3):
        raise ValueError("Literal rank-three path control failed")
    cusp = native(("A",2),True)
    if (cusp.single[2],cusp.double[1])!=(6,3):
        raise ValueError("Literal affine triangle control failed")
    return dict(rank_slots=tuple(range(1,N+1)),three_factor_finite_checks=len(finite),
                three_factor_cusp_checks=len(cusps),separately_counted_coarse_regular=True,
                integer_wall_counts_before_division=True)
