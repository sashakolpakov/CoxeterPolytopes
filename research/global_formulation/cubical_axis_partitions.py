"""Complete signed-axis cycle test for cubical faces of dimensions six and seven.

Assign one acute crossing to every pair of axes. A signed facet serves at
most three different axes, by simultaneous selection at a cube vertex
and spherical/affine white-path visibility. The two axis signs therefore
split their neighbors 3+3 in seven dimensions and 2+3 in six. For d=7
each pair has exactly one acute crossing, since BOTH axes exhaust their
two sign budgets and their served neighbor sets are disjoint. For d=6
the graph of chosen crossings need only be a subgraph of the true graph.

A cycle on distinct axes occurs at a common sign vertex exactly when at
each axis its two neighboring cycle axes lie in the same local part.
Projected spherical trees have only edge and triangle blocks. At a
cusp all active marks belong to one affine component; a cycle-type
component has the single d-cycle. A tree-type component yields blocks
given by the marks bounding connected white subtrees. Except in affine
D, at most three boundary marks occur. In affine D, four require both
forks in the same white region and all four tips themselves marked,
leaving exactly four marks. Thus visible cycles of lengths 4..d-1
are impossible; compact cubical faces also exclude cycles of length d.

We additionally check all seven-axis survivors at all 128 actual
vertices. The graph here is exact. Replacing each triangle by its
unmarked trivalent branch center recovers the minimal native tree on
the marks with unmarked valence-two paths suppressed. The resulting
branch lengths cannot exceed the corresponding lengths of the spherical
or affine source tree. A four-leaf affine tree is affine D, with a pair
of terminal leaves directly incident to each fork. A cusp graph must
be connected. Passing any of these checks is only necessary.
"""
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import comb, factorial

from . import hypercube_direction_supply as direction

BANK = "cubical_axis_partitions"
SOURCES = tuple(sorted({*direction.SOURCES,"research/global_formulation/cubical_axis_partitions.py"}))


def _splits(n):
    h=(n-1)//2
    options=[]
    for i in range(n):
        others=[j for j in range(n) if j!=i]
        choices=combinations(others,h)
        options.append([sum(1<<j for j in a) for a in choices if n%2==0 or others[0] in a])
    return options


def _cycles(n):
    cycles=[]
    for k in range(4,n+1):
        for axes in combinations(range(n),k):
            for tail in permutations(axes[1:]):
                if tail[0]<tail[-1]:
                    cycles.append((axes[0],*tail))
    return cycles


def _graph(parts,signs):
    graph=[set() for _ in parts]
    for i,j in combinations(range(len(parts)),2):
        if (int(bool(parts[i] & (1<<j)))==signs[i] and
                int(bool(parts[j] & (1<<i)))==signs[j]):
            graph[i].add(j)
            graph[j].add(i)
    return graph


def _components(graph):
    left=set(range(len(graph)))
    out=[]
    while left:
        vertices={left.pop()}
        todo=list(vertices)
        while todo:
            fresh=graph[todo.pop()] & left
            left.difference_update(fresh)
            vertices.update(fresh)
            todo.extend(fresh)
        out.append(vertices)
    return out


def _arms(graph,vertices):
    tree={v:set(graph[v]) for v in vertices}
    fresh=len(graph)
    for i,j,k in combinations(sorted(vertices),3):
        if j in graph[i] and k in graph[i] and k in graph[j]:
            triple={i,j,k}
            tree[fresh]=triple
            for v in triple:
                tree[v].difference_update(triple)
                tree[v].add(fresh)
            fresh+=1
    if sum(map(len,tree.values()))!=2*(len(tree)-1) or any(len(s)>3 for s in tree.values()):
        return None
    forks=[v for v,s in tree.items() if len(s)==3]
    if not forks:
        return ()
    if len(forks)==2:
        if all(sum(len(tree[w])==1 for w in tree[f])==2 for f in forks):
            return (1,1,1,1)
        return None
    if len(forks)>2:
        return None
    lengths=[]
    for v in tree[forks[0]]:
        old=forks[0]
        length=1
        while len(tree[v])==2:
            nxt,=tree[v]-{old}
            old,v=v,nxt
            length+=1
        lengths.append(length)
    return tuple(sorted(lengths))


def _fits(arms,affine):
    if arms is None:
        return False
    if not arms:
        return True
    if len(arms)==4:
        return affine
    a,b,c=arms
    if a==b==1:
        return True
    templates=((1,2,4),) if not affine else ((2,2,2),(1,3,3),(1,2,5))
    return any(a<=p and b<=q and c<=r for p,q,r in templates)


def _vertex_options(graph):
    pieces=_components(graph)
    if len(pieces)==1 and all(len(s)==2 for s in graph):
        return False,True
    arms=[_arms(graph,vs) for vs in pieces]
    return all(_fits(a,False) for a in arms),len(pieces)==1 and _fits(arms[0],True)


def _all_vertices(parts):
    compact=True
    for signs in product((0,1),repeat=len(parts)):
        finite,cusp=_vertex_options(_graph(parts,signs))
        if not finite and not cusp:
            return False,False
        compact &= finite
    return True,compact


def _check(n,shapes=False):
    options=_splits(n)
    cycles=_cycles(n)
    ends=[0]*n
    full=0
    active=[[(1<<len(cycles))-1 for _ in splits] for splits in options]
    for idx,cycle in enumerate(cycles):
        bit=1<<idx
        if len(cycle)<n:
            ends[max(cycle)]|=bit
        else:
            full|=bit
        for j,axis in enumerate(cycle):
            before=1<<cycle[j-1]
            after=1<<cycle[(j+1)%len(cycle)]
            for s,split in enumerate(options[axis]):
                if bool(split & before)!=bool(split & after):
                    active[axis][s]^=bit
    states=[0]*(n+1)
    rejected=[0]*(n+1)
    counts=Counter()
    example={}
    sizes=[len(s) if i else 1 for i,s in enumerate(options)]
    # Permuting the other axes makes all splits at axis zero equivalent.
    def visit(axis,pending,parts):
        states[axis]+=1
        if axis==n:
            if not pending & full:
                counts["compact_cycle"]+=1
                example.setdefault("compact_cycle",list(parts))
            example.setdefault("universal_cycle",list(parts))
            if shapes:
                valid,compact=_all_vertices(parts)
                if valid:
                    counts["all_shapes"]+=1
                    example.setdefault("all_shapes",list(parts))
                if compact:
                    counts["finite_shapes"]+=1
                    example.setdefault("finite_shapes",list(parts))
            return
        for s in range(sizes[axis]):
            allowed=pending & active[axis][s]
            if allowed & ends[axis]:
                rejected[axis+1]+=1
            else:
                visit(axis+1,allowed,(*parts,options[axis][s]))
    visit(0,(1<<len(cycles))-1,())
    for depth in range(1,n+1):
        if states[depth]+rejected[depth]!=states[depth-1]*sizes[depth-1]:
            raise ValueError("Partition-prefix coverage failed")
    q=len(options[0])
    if states[-1]+sum(rejected[d]*q**(n-d) for d in range(1,n+1))!=q**(n-1):
        raise ValueError("Complete partition coverage failed")
    return dict(canonical_complete_partitions=q**(n-1),unordered_partitions=q**n,
                per_axis_splits=q,prefix_survivors=states,prefix_rejections=rejected,
                cycle_counts=dict(Counter(map(len,cycles))),short_cycle_survivors=states[-1],
                compact_cycle_survivors=counts["compact_cycle"],vertex_shapes_tested=shapes,
                all_vertex_shape_survivors=counts["all_shapes"] if shapes else None,
                compact_vertex_shape_survivors=counts["finite_shapes"] if shapes else None,
                first_survivors=example)


@cache
def local_checks():
    small=_check(5)
    splits=_splits(5)
    square_free=long_free=0
    for tail in product(*splits[1:]):
        parts=(splits[0][0],*tail)
        square=pentagon=False
        for signs in product((0,1),repeat=5):
            g=_graph(parts,signs)
            square|=any(len(g[i]&g[j])>=2 for i,j in combinations(range(5),2))
            pentagon|=len(_components(g))==1 and all(len(r)==2 for r in g)
        square_free+=not square
        long_free+=not (square or pentagon)
    if (square_free,long_free)!=(small["short_cycle_survivors"],small["compact_cycle_survivors"]):
        raise ValueError("Independent five-axis graph replay failed")
    six,seven=_check(6),_check(7,True)
    for n,report in ((6,six),(7,seven)):
        if report["cycle_counts"]!={k:comb(n,k)*factorial(k-1)//2 for k in range(4,n+1)}:
            raise ValueError("Cycle list count failed")
    return dict(five_axis_oracle=small,six_axis_check=six,seven_axis_check=seven)
