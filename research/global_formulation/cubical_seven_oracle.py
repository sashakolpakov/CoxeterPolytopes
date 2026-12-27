"""Direct marked-host oracle for seven-dimensional cubical faces.

Deleting an unmarked node joins each pair of its neighbors. The remaining
edges are precisely those joined by paths with unmarked interior. All Gram
bonds have the same sign, so support of the Schur complement uses only
the unlabelled host.

A finite component has at most seven marked nodes. A path needs at most
seven nodes after suppressing white subdivisions and unused tails. For
finite D retain the status of the fork and its two tips, and put the marks
on its long arm consecutively. D10 provides seven slots on this arm.
Exceptional E ranks are fixed; the remaining finite types are paths.
Separate native spherical components can be tested independently.

At an ideal seven-cube vertex the simplex link lies in one factor line.
For affine D with two forks retain the forks, their four tips, and at
most seven marked internal nodes on the spine. White interior nodes
can be suppressed or inserted without changing visibility. Affine D12
has exactly seven internal spine nodes and suffices. Affine D4 has
only five nodes. Affine B has the unlabelled finite D shape, affine A
projects to a seven-cycle, affine C/F/G are paths, and affine E ranks
are fixed. Additional white terminal branches do not join distinct marks.

At d=7 each signed facet serves at most three foreign axes. Covering
all six saturates both signs. Thus exactly one acute signed edge occurs
per axis pair. The search grows these edges two signed vertices at a
time. A forbidden cycle newly created consists of a path of length
2..4 on distinct old axes closed by two edges to the same new sign.
Each surviving full partition is tested at all 128 sign vertices by
explicit graph isomorphisms to the marked-host atlas.
"""
from collections import Counter
from functools import cache
from itertools import combinations, permutations

from . import data


BANK = "cubical_seven_oracle"
SOURCES = ("research/global_formulation/data.py", "research/global_formulation/cubical_seven_oracle.py")
DIMENSION = 7


def _edge(i, j):
    if i > j:
        i, j = j, i
    return 1 << (j*(j-1)//2+i)


def _eliminate(host, marks):
    graph = [set(row) for row in host]
    for white in sorted(set(range(len(graph)))-set(marks)):
        neighborhood = graph[white]
        for v in neighborhood:
            graph[v].remove(white)
        for v, w in combinations(neighborhood, 2):
            graph[v].add(w)
            graph[w].add(v)
        graph[white] = set()
    return sum(_edge(i,j) for i,j in combinations(range(len(marks)),2) if marks[j] in graph[marks[i]])


def _add_orbit(atlas, order, mask):
    if mask in atlas[order]:
        return False
    edges = [(i,j) for i,j in combinations(range(order),2) if mask & _edge(i,j)]
    for perm in permutations(range(order)):
        atlas[order].add(sum(_edge(perm[i],perm[j]) for i,j in edges))
    return True


def _atlas(affine):
    finite = (("A",7),("D",10),("E",6),("E",7),("E",8))
    ideal = (("A",6),("B",9),("C",6),("D",12),("E",6),("E",7),("E",8))
    atlas = {s:set() for s in range(1,DIMENSION+1)}
    counts = Counter()
    for kind,rank in (ideal if affine else finite):
        host = data.graph(kind,rank,affine)
        for size in ((DIMENSION,) if affine else range(1,min(DIMENSION,len(host))+1)):
            for marks in combinations(range(len(host)),size):
                if _add_orbit(atlas,size,_eliminate(host,marks)):
                    counts[size] += 1
    return atlas,dict(counts)


def _components(mask):
    graph = [set() for _ in range(DIMENSION)]
    for i,j in combinations(range(DIMENSION),2):
        if mask & _edge(i,j):
            graph[i].add(j)
            graph[j].add(i)
    left = set(range(DIMENSION))
    while left:
        root = left.pop()
        vertices,queue = [root],[root]
        while queue:
            fresh = graph[queue.pop()] & left
            left.difference_update(fresh)
            vertices.extend(fresh)
            queue.extend(fresh)
        yield len(vertices),sum(_edge(i,j) for i,j in combinations(range(len(vertices)),2)
                                if vertices[j] in graph[vertices[i]])


def _forbidden_pairs(graph, endpoints):
    """Old endpoint axes that cannot both join one sign of the next axis."""
    target = {v:i for i,v in enumerate(endpoints)}
    bad = set()
    for start,i in target.items():
        def walk(v, seen, distance):
            if distance>=2 and v in target and i<target[v]:
                bad.add((i,target[v]))
            if distance<4:
                for w in graph[v]:
                    bit = 1 << (w//2)
                    if not seen & bit:
                        walk(w,seen|bit,distance+1)
        walk(start,1<<i,0)
    return bad


def _trace(graph, tag):
    return sum(_edge(i,w//2) for i in range(DIMENSION)
               for w in graph[2*i+((tag>>i)&1)]
               if i<w//2 and w%2==((tag>>(w//2))&1))


def local_checks():
    finite,finite_types = _atlas(False)
    ideal,ideal_types = _atlas(True)
    if any(not atlas for atlas in finite.values()) or not ideal[DIMENSION]:
        raise ValueError("Incomplete connected native-host atlas")

    @cache
    def vertex(mask):
        pieces = list(_components(mask))
        return (all(bits in finite[size] for size,bits in pieces),
                len(pieces)==1 and mask in ideal[DIMENSION])

    options = []
    for i in range(DIMENSION):
        others = [j for j in range(DIMENSION) if i!=j]
        options.append([sum(1<<j for j in subset) for subset in combinations(others,3)
                        if others[0] in subset])
    if any(len(row)!=10 for row in options):
        raise ValueError("Seven-axis sign partitions must give ten unlabeled choices per axis")
    # Relabeling the six remaining axes is transitive on first-axis splits.
    options[0] = options[0][:1]
    graph = [set() for _ in range(2*DIMENSION)]
    complete = Counter()
    rejected = Counter()
    rejected_shapes = Counter()
    vertex_types = Counter()

    def visit(parts):
        axis = len(parts)
        if axis==DIMENSION:
            complete["cycle"] += 1
            failures = 0
            finite_at_all = True
            for tag in range(1<<DIMENSION):
                f,a = vertex(_trace(graph,tag))
                vertex_types[f,a] += 1
                failures += not (f or a)
                finite_at_all &= f
            rejected_shapes[failures] += 1
            complete["mixed"] += failures==0
            complete["finite"] += finite_at_all
            return
        endpoints = [2*i+int(bool(mask & (1<<axis))) for i,mask in enumerate(parts)]
        bad = _forbidden_pairs(graph,endpoints)
        for split in options[axis]:
            if any(bool(split & (1<<i))==bool(split & (1<<j)) for i,j in bad):
                rejected[axis+1] += 1
                continue
            for i,other in enumerate(endpoints):
                new = 2*axis+int(bool(split & (1<<i)))
                graph[other].add(new)
                graph[new].add(other)
            visit((*parts,split))
            for i,other in enumerate(endpoints):
                new = 2*axis+int(bool(split & (1<<i)))
                graph[other].remove(new)
                graph[new].remove(other)

    visit(())
    represented = complete["cycle"] + sum(v*10**(DIMENSION-k) for k,v in rejected.items())
    if represented!=10**6 or sum(vertex_types.values())!=complete["cycle"]*(1<<DIMENSION):
        raise ValueError("Inexact sign-partition or sign-vertex coverage")
    return dict(dimension=DIMENSION,canonical_partition_count=represented,unreduced_partitions=10*represented,
                short_cycle_survivors=complete["cycle"],all_vertex_shape_survivors=complete["mixed"],
                compact_vertex_shape_survivors=complete["finite"],checked_sign_vertices=sum(vertex_types.values()),
                finite_native_unlabelled_shapes=finite_types,ideal_native_unlabelled_shapes=ideal_types,
                finite_native_labelled_shapes={k:len(v) for k,v in finite.items()},
                ideal_native_labelled_seven_shapes=len(ideal[DIMENSION]),prefix_rejections=dict(rejected),
                number_of_forbidden_vertices_per_surviving_partition=dict(sorted(rejected_shapes.items())),
                sign_vertex_classifications={f"finite_{int(f)}_ideal_{int(a)}":v for (f,a),v in vertex_types.items()})
