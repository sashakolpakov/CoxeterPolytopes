"""Price shared marked cores of triangular two-faces with three finite corners.

Deleting any sidewall from the supporting-and-side diagram leaves a spherical
finite vertex diagram. The full star is indefinite by projection to the
Lorentz three-space of the triangle. A connected inclusion-minimal indefinite
principal diagram L must contain all three marks. Every proper principal
subdiagram is PSD. The hyperbolic simplex classification gives |L| <= 10.

If every proper subdiagram is spherical, L is compact Lanner of order <= 5.
The order-three triples have finite labels p,q,r with sum of reciprocals < 1.
Distinguish 2,3,4,5,6 and the full range >=7. For orders four/five use
all nine/five classical types in the retained classification. Otherwise a
proper singular principal subdiagram has a connected affine component T.
It must contain every mark. Since L is connected, some x outside T has a
bond to T. The positive null vector of T pairs strictly negatively with x,
so T+x is already indefinite. Minimality yields L=T+x. Thus |T| <= 9.

In each marked deletion x survives and has degree <=3. Its original degree
is <=4. For every actual edge xu choose a neighbor v of u in T and delete a
mark outside {u,v}. The spherical three-node diagram on x,u,v forces the
label of xu to be <=5. Similarly two labels >=4 at x cannot occur together:
delete a mark outside these two neighbors. Enumerate every attachment of
degree 1..4 with at most one heavy bond of label 4 or 5. For each attachment
use every triple of distinct deletions of T nodes giving spherical forests.
The resulting family covers all actual marked cores, including unbounded
dihedral labels. Additional candidates only weaken the capacity estimate.

In a marked deletion, when the other two marks belong to a common connected
component K, require the whole labelled marked K to embed in the native
finite component at that corner. Give its descriptor a nonnegative price.
A native unordered pair pays the maximum price of a descriptor it can host.
Disconnected deletions get price zero. At least two deletions have connected
marks by the subtree joining the three marks in a spanning tree of L.
Require the sum of the three deletion prices for each shared core to be >=1.
Summing over actual compact triangles counts each native unordered pair at
most once, since it defines a unique two-face corner at a simple finite
vertex. At a finite vertex, the two edge directions flanking that corner
must both lead to finite neighbors. Thus every finite-to-ideal edge removes
its native marked node from compact triangle availability. Subtract half
the total incident pair price of each removed node. A pair with one mixed
direction loses half its payment and a pair with two loses at most its
whole payment. For an aggregated mixed deletion role use the smallest
incident price among its actual native nodes. This proves the capacity
for all finite types, including B and E, in any dimension. Here n=57.

The auxiliary floating-point covering LP proposes prices only. The verifier
checks every shared core and rebuilds every native pair capacity over Q.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import ast
import warnings

from . import conic, data, finite_triangle_short_core as short, shared_mixed_edges as mixed
from . import supporting_counts as sc
from . import mixed_edge_forest_transport as transport
from .cusp_height_pricing import _checked_point
from .moments import Program


BANK = "finite_core_embeddings"
DEMAND = short.DEMAND
LANNER_SOURCE = "src/coxeter_polytopes/combinatorics/h9_14_coxeter_labels.py"
SOURCES = tuple(sorted(set((*short.SOURCES,*transport.SOURCES,
    "research/global_formulation/finite_core_embeddings.py",
    "research/global_formulation/mixed_edge_forest_transport.py",
    "research/global_formulation/cusp_height_pricing.py",LANNER_SOURCE))))


def _compact_representatives():
    """Read only the two literal classification tables from the frozen source."""
    source = Path(data.ROOT,LANNER_SOURCE).read_text()
    tables = [node.value for node in ast.parse(source).body if isinstance(node,ast.AnnAssign)
              and isinstance(node.target,ast.Name) and node.target.id=="_LANNER_REPRESENTATIVES"]
    if len(tables)!=1:
        raise ValueError("Missing or duplicate compact Lanner classification")
    by_order = ast.literal_eval(tables[0])
    if {order:len(cases) for order,cases in by_order.items()}!={4:9,5:5}:
        raise ValueError("Incomplete compact Lanner classification")
    for order,cases in by_order.items():
        for edges in cases:
            labels = dict(edges)
            yield order, _graph(order,[labels.get(pair,2) for pair in combinations(range(order),2)])


def _graph(order, code):
    graph = [{} for _ in range(order)]
    for (a,b),label in zip(combinations(range(order),2),code,strict=True):
        if label > 2:
            graph[a][b] = graph[b][a] = label
    return graph


def _components(graph, deleted):
    remaining = set(range(len(graph))) - {deleted}
    while remaining:
        root = remaining.pop()
        nodes = [root]
        for a in nodes:
            for b in graph[a]:
                if b in remaining:
                    remaining.remove(b)
                    nodes.append(b)
        yield sorted(nodes)


def _embeddings(pattern, host, *, pooled=False):
    """All labelled tree injections. An injection into a tree is induced."""
    if len(pattern) > len(host):
        return
    order = [max(range(len(pattern)),key=lambda i:len(pattern[i]))]
    parent = {order[0]:None}
    for a in order:
        for b in pattern[a]:
            if b not in parent:
                parent[b] = a
                order.append(b)
    if len(order)!=len(pattern):
        raise ValueError("The embedding pattern must be connected")
    image = [-1]*len(pattern)
    occupied = set()
    def visit(j):
        if j == len(order):
            yield tuple(image)
            return
        a = order[j]
        previous = parent[a]
        choices = range(len(host)) if previous is None else host[image[previous]]
        for b in choices:
            if b in occupied or len(host[b]) < len(pattern[a]):
                continue
            if previous is not None:
                label = pattern[a][previous]
                if host[image[previous]][b] != label and not (pooled and label>=5):
                    continue
            image[a] = b
            occupied.add(b)
            yield from visit(j+1)
            occupied.remove(b)
    yield from visit(0)


@cache
def _native(shape):
    kind,rank,bond = shape
    graph = sc.labelled_graph(kind,rank)
    if kind == "I":
        graph[0][1] = graph[1][0] = bond
    return graph


@cache
def _orbit(shape):
    graph = _native(shape)
    symmetries = tuple(_embeddings(graph,graph))
    return {(a,b):min(tuple(sorted((p[a],p[b]))) for p in symmetries)
            for a,b in combinations(range(len(graph)),2)}


def _deletion(graph, deleted):
    """None denotes a nonspherical deletion, {} a spherical all-isolated one."""
    result = {}
    for nodes in _components(graph,deleted):
        if len(nodes)==1:
            continue
        indices = {a:i for i,a in enumerate(nodes)}
        sub = [{indices[b]:m for b,m in graph[a].items() if b in indices} for a in nodes]
        if sum(map(len,sub)) != 2*(len(nodes)-1):
            return None
        try:
            family = sc.family(sub,set(range(len(sub))))
        except ValueError:
            return None
        kind = family[0]
        bond = sub[0][1] if kind=="I" else 0
        shape = kind,len(sub),bond
        target = _native(shape)
        mapping = next(_embeddings(sub,target), None)
        if mapping is None:
            return None
        orbit = _orbit(shape)
        for i,j in combinations(range(len(nodes)),2):
            pair = tuple(sorted((mapping[i],mapping[j])))
            result[nodes[i],nodes[j]] = (*shape,*orbit[pair])
    return result


def _patterns_for(graph, marks):
    deletions = {a:_deletion(graph,a) for a in marks}
    good = [a for a in marks if deletions[a] is not None]
    for triple in combinations(good,3):
        descriptors = []
        for a in triple:
            other = tuple(b for b in triple if b!=a)
            if other in deletions[a]:
                descriptors.append(deletions[a][other])
        if len(descriptors)<2:
            raise ValueError("Two surviving connected paths are required in a connected core")
        yield tuple(sorted(descriptors))


def _attachments(graph):
    order = len(graph)
    for degree in range(1,min(4,order)+1):
        for neighbors in combinations(range(order),degree):
            # Two adjacent neighbors form a triangle with x. Some marked
            # deletion always retains that cycle, since x is unmarked.
            if any(b in graph[a] for a,b in combinations(neighbors,2)):
                continue
            for heavy,bond in [(None,3),*((a,m) for a in neighbors for m in (4,5))]:
                extension = [row.copy() for row in graph]+[{}]
                for a in neighbors:
                    extension[a][order] = extension[order][a] = bond if a==heavy else 3
                yield extension


@cache
def _cores():
    patterns = set()
    counts = Counter()
    def add(label, graph, marks):
        for p in _patterns_for(graph,marks):
            patterns.add(p)
            counts[label] += 1
    # The reciprocal infimum is zero on the unbounded bucket. Strict crossing
    # is equivalent to attainment by some sufficiently large integer labels.
    for code in combinations_with_replacement(range(2,8),3):
        if sum((F(1,m) for m in code if m!=7),F(0)) < 1:
            add("Lanner3",_graph(3,code),range(3))
    for order,graph in _compact_representatives():
        add(f"Lanner{order}",graph,range(order))
    for kind,rank in data.affine_types():
        if not 2<=rank<=8:
            continue
        affine = sc.labelled_graph(kind,rank,affine=True)
        for full in _attachments(affine):
            add(f"affine_{kind}{rank}",full,range(rank+1))
    descriptors = sorted({d for pattern in patterns for d in pattern})
    index = {d:j for j,d in enumerate(descriptors)}
    coded = tuple(sorted(tuple(index[d] for d in pattern) for pattern in patterns))
    return tuple(descriptors),coded,dict(sorted(counts.items()))


@cache
def _pair_masks(kind,rank):
    descriptors,_,_ = _cores()
    grouped = defaultdict(dict)
    for j,descriptor in enumerate(descriptors):
        *native,a,b = descriptor
        grouped[tuple(native)][a,b] = j
    host = sc.labelled_graph(kind,rank)
    masks = defaultdict(int)
    for shape,needs in grouped.items():
        if shape[1]>rank:
            continue
        graph = _native(shape)
        for embedding in _embeddings(graph,host,pooled=(kind=="I")):
            for (a,b),j in needs.items():
                key = tuple(sorted((embedding[a],embedding[b])))
                masks[key] |= 1<<j
    return dict(masks)


@cache
def _inventory(kind,rank):
    return Counter(_pair_masks(kind,rank).values())


@cache
def _mixed_roles(kind,rank):
    """For each grouped parent role retain every constituent node's mask degrees."""
    graph = sc.labelled_graph(kind,rank)
    degrees = [Counter() for _ in graph]
    for (a,b),mask in _pair_masks(kind,rank).items():
        degrees[a][mask] += 1
        degrees[b][mask] += 1
    groups = defaultdict(list)
    for node in range(rank):
        signature = tuple(sorted(transport._type((sc.family(graph,set(piece)),len(piece)))
                                 for piece in _components(graph,node)))
        groups[signature].append(degrees[node])
    parent_profiles = transport._profiles((kind,rank),False)
    if {key:len(group) for key,group in groups.items()}!=dict(parent_profiles):
        raise ValueError("The native node classes do not reproduce the parent mixed edge roles")
    return {transport._name(False,(kind,rank),i):groups[signature]
            for i,(signature,_) in enumerate(parent_profiles)}


def _members(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask -= bit


def _coverage(prices):
    descriptors,patterns,_ = _cores()
    if len(prices)!=len(descriptors) or min(prices)<0:
        raise ValueError("Missing or negative marked deletion price")
    return min(sum((prices[d] for d in pattern),F(0)) for pattern in patterns)


def _observations(parent,point):
    finite,_,scale,_ = mixed._populations(parent)
    histogram = Counter()
    for t,slot in finite.items():
        weight = point[slot]*scale/mixed.N**3
        if weight<0:
            raise ValueError("Negative finite component population")
        if weight:
            for mask,count in _inventory(*t).items():
                histogram[mask] += count*weight
            for variable,group in _mixed_roles(*t).items():
                edges = point[variable]
                if edges<0 or edges>weight*len(group):
                    raise ValueError("Mixed endpoint supply is outside the exact native inventory")
                if edges:
                    # A coefficientwise minimum produces an affine capacity
                    # in each mask price. The final cut uses the stronger
                    # minimum of the total incident prices.
                    for mask,count in group[0].items():
                        least = min(table.get(mask,0) for table in group)
                        histogram[mask] -= F(1,2)*edges*least
    if any(h<0 for h in histogram.values()):
        raise ValueError("A mixed-adjusted native pair mask has negative supply")
    return {mask:h for mask,h in histogram.items() if h}


def _propose(observed):
    import numpy as np
    from scipy.optimize import linprog, OptimizeWarning
    from scipy.sparse import coo_matrix
    descriptors,patterns,_ = _cores()
    k = len(descriptors)
    masks = sorted(observed)
    nn = k+len(masks)
    ii,jj,vv,rhs = [],[],[],[]
    def row(terms,bound):
        i = len(rhs)
        for j,value in terms:
            ii.append(i)
            jj.append(j)
            vv.append(value)
        rhs.append(bound)
    for pattern in patterns:
        row(((j,-1) for j in pattern),-1)
    for i,mask in enumerate(masks,k):
        for j in _members(mask):
            row(((j,1),(i,-1)),0)
    matrix = coo_matrix((vv,(ii,jj)),shape=(len(rhs),nn)).tocsr()
    scale = max(observed.values(),default=F(1))
    objective = np.array([0.0]*k+[float(observed[m]/scale) for m in masks])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",OptimizeWarning)
        solved = linprog(objective,A_ub=matrix,b_ub=rhs,bounds=(0,1),method="highs-ds",
                         options={"threads":1,"time_limit":30})
    if solved.x is None:
        return [F(1,2)]*k
    prices = [max(F(0),F(float(v)).limit_denominator(10000)) for v in solved.x[:k]]
    coverage = _coverage(prices)
    return ([min(F(1),v/coverage) for v in prices] if coverage>0 else [F(1,2)]*k)


def _record(parent,point,prices):
    descriptors,patterns,counts = _cores()
    coverage = _coverage(prices)
    if coverage<1:
        raise ValueError("A compact triangle core has insufficient exact price")
    finite,_,sf,_ = mixed._populations(parent)
    form = {DEMAND:F(-1)}
    @cache
    def cost(mask):
        return max(prices[j] for j in _members(mask))
    for t,slot in finite.items():
        total = sum((m*cost(mask) for mask,m in _inventory(*t).items()),F(0))
        if total:
            form[slot] = total*sf/mixed.N**3
        for variable,group in _mixed_roles(*t).items():
            least = min(sum((m*cost(mask) for mask,m in counts.items()),F(0))
                        for counts in group)
            if least:
                form[variable] = -least/2
    slack = conic.value(form,point)
    row_id = BANK+"_"+conic.digest_bytes(conic.canonical(form))[:16]
    details = dict(n=mixed.N,core_patterns=len(patterns),marked_trials=counts,
        prices=[[list(descriptor),price] for descriptor,price in zip(descriptors,prices,strict=True)],
        exact_minimum_core_price=coverage,row_id=row_id,original_unit_slack=slack,
        source_point_sha256=conic.digest_bytes(conic.canonical(point)),
        added_scalar_rows=int(slack<0),added_variables=0,classification_reference=short.REFERENCE,
        status="EXACT_MARKED_CORE_PRICE_VIOLATED" if slack<0 else "NO_MARKED_CORE_PRICE_SEPARATION_FOUND",
        accepted_bounds_changed=False)
    return form,details


def extend(parent,point):
    point = _checked_point(parent,point)
    prices = _propose(_observations(parent,point))
    row,details = _record(parent,point,prices)
    if not details["added_scalar_rows"]:
        return parent,details
    label = details["row_id"]
    if label in parent["metadata"]:
        raise ValueError("A previously imposed row is violated by the supplied parent point")
    p = Program()
    p.ge(label,row)
    return conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                       dict(parent["metadata"],**{label:details})),details


def verify_pricing(parent,point,details):
    descriptors,_,_ = _cores()
    prices = {tuple(d):F(p) for d,p in details["prices"]}
    if set(prices)!=set(descriptors) or len(prices)!=len(details["prices"]):
        raise ValueError("The reconstructed prices do not cover every marked descriptor once")
    _,expected = _record(parent,point,[prices[d] for d in descriptors])
    if conic.plain(expected)!=conic.plain(details):
        raise ValueError("The marked-core payment or source point did not verify exactly")
    return dict(exact_coverage_verified=True,exact_source_slack_verified=True,
                added_rows=expected["added_scalar_rows"])


def local_checks():
    descriptors,patterns,counts = _cores()
    if (counts["Lanner4"]!=9*4 or counts["Lanner5"]!=5*10 or not counts["Lanner3"]
            or _coverage([F(1,2)]*len(descriptors))<1):
        raise ValueError("The compact marked-core coverage fixtures changed")
    bond_shapes = {d[:3] for d in descriptors}
    if not {("I",2,m) for m in (5,6,7)}<=bond_shapes:
        raise ValueError("A finite dihedral label class was lost")
    for kind,rank in (("A",1),("B",17),("D",57),("E",8),("I",2)):
        inv = _inventory(kind,rank)
        if sum(inv.values())>rank*(rank-1)//2:
            raise ValueError("A native unordered pair was charged more than once")
    pair = _inventory("I",2)
    if sum(pair.values())!=1 or not {("I",2,m) for m in (5,6,7)}<={
            descriptors[i][:3] for i in _members(next(iter(pair)))}:
        raise ValueError("The pooled native dihedral pair failed to host every label class")
    if _inventory("A",1) or next(_embeddings(_native(("D",4,0)),_native(("A",8,0))),None):
        raise ValueError("A singleton or a path accepted an impossible marked fork")
    finite_pairs = _pair_masks("A",3)
    groups = _mixed_roles("A",3)
    if sum(len(group)*min(sum(c.values()) for c in group)
           for group in groups.values()) != 2*len(finite_pairs):
        raise ValueError("A3 with three mixed directions must have zero compact-pair supply")
    for size in range(4):
        for removed in combinations(range(3),size):
            rebate = sum(int(a in removed)+int(b in removed) for a,b in finite_pairs)
            available = sum(a not in removed and b not in removed for a,b in finite_pairs)
            if 2*len(finite_pairs)-rebate < 2*available:
                raise ValueError("Mixed edge directions overcharged a surviving compact pair")
    # All three nodes of T may be marked. Join a leaf to affine A2 (a cycle);
    # deleting the attachment point splits off x; the other deletions are A3.
    example = _graph(4,(3,3,3,3,2,2))
    pattern, = _patterns_for(example,(0,1,2))
    if sorted(d[:2] for d in pattern)!=[("A",2),("A",3),("A",3)]:
        raise ValueError("A three-node affine core with every node marked was lost")
    return dict(status="FINITE_CORE_EMBEDDINGS_LOCAL_CHECKS_PASSED",core_patterns=len(patterns),
        descriptors=len(descriptors),labelled_marked_cases=counts,baseline_cover="1/2 per connected deletion",
        native_dihedral_wildcard_checked=True,mixed_pair_incidence_checks=8,
        accepted_bounds_changed=False)
