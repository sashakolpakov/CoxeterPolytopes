"""Count cube corners charged to connected and branching visible graphs.

Choose one acute signed crossing for each axis pair of a compact d-cube.
These are edges of its intrinsic Gram support; their trace at each sign
vertex is a subgraph of the actual visible graph. A connected trace on
s marks lies in one native spherical component. Each chosen edge (a,b)
in it is an actual acute corner of the compact square tangent to a,b.
For a branching trace (degree >=3 or a cycle), the minimal native tree
on its marks must use all three open arms of a D or E tree. A path host
can supply only a union of paths after deleting supporting nodes.

At a finite vertex of ambient dimension n the native marks of its d-face
are a d-subset of the n simple directions. A square corner fixes a,b.
If its native component has rank r and its path has p internal nodes,
all other d-2 marks avoid those p nodes for a,b to stay directly visible.
A charge with s>=k needs at least k-2 further marks in that component.
For a branching charge the remaining marks must also hit any of the three
native arms not already containing a or b. Inclusion-exclusion gives the
explicit completion_count below. Each pair of a square corner and a
d-subset of marks specifies a unique face flag at this vertex.

Consequently m[d,k] C_d is at most the sum over actual acute compact
square corners of their completion counts. The dimensions n>=d are
unbounded. The chosen trace may omit actual edges; connectivity, size and
branching are all upward-closed under adding edges. Finite faces alone
are charged, allowing arbitrary ideal vertices elsewhere. Tail dependence
uses integer arguments of fixed-order binomial polynomials, lengths of
the native A/B/D trees and the fixed exceptional graphs. The fixed-57
adapter uses two already registered compact-square populations.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb

from . import conic, cubical_axis_partitions as axes, cubical_six_witness as six, data
from . import three_face_cube_flags as cubes

BANK = "tail_cubical_vertex_cost"
SOURCES = tuple(sorted({*cubes.SOURCES, *axes.SOURCES, *six.SOURCES,
                        "research/global_formulation/tail_cubical_vertex_cost.py"}))


def _choose(n, j):
    return comb(n, j) if 0 <= j <= n else 0


@cache
def completion_count(n, d, r, p, k, missing_arms=()):
    """Completions of a directly visible pair with at least k marks in its host."""
    if not (2 <= k <= d <= n and 2 <= r <= n and 0 <= p <= r-2):
        raise ValueError("Invalid two-mark completion domain")
    free = r-2-p
    if any(a < 1 for a in missing_arms) or sum(missing_arms) > free:
        raise ValueError("Invalid disjoint unmarked arms")
    total = 0
    for t in range(len(missing_arms)+1):
        for excluded in combinations(missing_arms, t):
            sites = free-sum(excluded)
            total += (-1)**t * sum(_choose(sites, j)*_choose(n-r, d-2-j)
                                   for j in range(k-2, d-1))
    return total


def _arm_labels(graph):
    forks = [v for v,neighbors in enumerate(graph) if len(neighbors) == 3]
    if not forks:
        return {}, ()
    if len(forks) != 1:
        raise ValueError("A spherical tree has at most one fork")
    fork, = forks
    arms, sizes = {}, []
    for i, start in enumerate(sorted(graph[fork])):
        previous, node, length = fork, start, 0
        while True:
            arms[node] = i
            length += 1
            more = graph[node]-{previous}
            if not more:
                break
            previous, node = node, next(iter(more))
        sizes.append(length)
    return arms, tuple(sizes)


@cache
def _pair_profiles(kind, r):
    graph = data.graph(kind, r)
    arms, sizes = _arm_labels(graph)
    profiles = (Counter(), Counter())
    for a in range(r):
        for b, distance in cubes.coarse._distances(graph, a).items():
            if a < b:
                covered = {arms.get(a), arms.get(b)}
                missing = tuple(sorted(s for i,s in enumerate(sizes) if i not in covered))
                role = int(r > 17 and distance > 9)
                profiles[role][distance-1, missing] += 1
    return profiles


@cache
def _cycles(d):
    pairs = list(combinations(range(d), 2))
    bits = {v:1<<i for i,v in enumerate(pairs)}
    return tuple(sum(bits[tuple(sorted((v, c[(j+1)%len(c)])))] for j,v in enumerate(c))
                 for c in axes._cycles(d))


@cache
def _flags(d, mask):
    if any(mask & c == c for c in _cycles(d)):
        return None
    graph = [set() for _ in range(d)]
    for p,(a,b) in enumerate(combinations(range(d), 2)):
        if mask & 1<<p:
            graph[a].add(b)
            graph[b].add(a)
    fees = [0]*(2*(d-2))
    for part in axes._components(graph):
        edges = sum(len(graph[i]) for i in part)//2
        branched = edges >= len(part) or any(len(graph[i]) >= 3 for i in part)
        for k in range(3,len(part)+1):
            fees[k-3] += edges
            if branched:
                fees[d-2+k-3] += edges
    return tuple(fees)


def _partitions(d):
    if d == 6:
        yield from six._bases()
        return
    split = []
    for i in range(d):
        rest = [j for j in range(d) if j != i]
        choices = []
        for h in range(max(0,d-4), (d-1)//2+1):
            for s in combinations(rest, h):
                if 2*h == d-1 and rest[0] not in s:
                    continue
                if i or s == tuple(rest[:h]):
                    choices.append(sum(1<<j for j in s))
        split.append(choices)
    yield from product(*split)


@cache
def inventory(d):
    if d not in (4,5,6):
        raise ValueError("Use compact cubes in dimensions four through six")
    pairs = tuple(combinations(range(d), 2))
    signs = {(a,b,i,j):[v for v in range(1<<d) if (v>>a)&1 == i and (v>>b)&1 == j]
             for a,b in pairs for i,j in product((0,1),repeat=2)}
    examined = accepted = 0
    minima = None
    for split in _partitions(d):
        examined += 1
        words = [0]*(1<<d)
        for p,(a,b) in enumerate(pairs):
            tags = signs[a,b,int(bool(split[a] & 1<<b)),int(bool(split[b] & 1<<a))]
            for v in tags:
                words[v] |= 1<<p
        flags = [_flags(d,m) for m in words]
        if any(s is None for s in flags):
            continue
        costs = list(map(sum, zip(*flags, strict=True)))
        minima = costs if minima is None else list(map(min, minima, costs))
        accepted += 1
    if not accepted:
        raise ValueError("The compact cube sign domain unexpectedly disappeared")
    return dict(examined=examined, accepted=accepted, connected=minima[:d-2], branched=minima[d-2:])


def _price(hist, observed):
    """Minimize theta M + sum (cost-theta)_+ supply for theta >= 0."""
    total = F(0)
    for cost in sorted(hist, reverse=True):
        total += hist[cost]
        if total >= observed:
            return cost
    return 0


def _upper(finite, unit, n, d, k, branch, point):
    upper = {}
    for role,mass in enumerate(cubes._compact_masses()):
        costs = {}
        for key,slot in finite.items():
            kind,r = key
            if r < k or (branch and kind not in ("D","E")):
                continue
            profile = Counter()
            for (p,arms),many in _pair_profiles(kind,r)[role].items():
                cost = completion_count(n,d,r,p,k,arms if branch else ())
                if cost:
                    profile[cost] += many
            if profile:
                costs[slot] = profile
        theta = 0
        if point is not None:
            hist = Counter()
            for slot,table in costs.items():
                if point[slot]:
                    for cost,many in table.items():
                        hist[cost] += many * unit * point[slot]
            theta = _price(hist,conic.value(mass,point))
        native = {slot:unit*sum(max(0,c-theta)*m for c,m in table.items())
                  for slot,table in costs.items()}
        upper = conic.plus(upper, conic.times(theta,mass),native)
    return upper


def row_forms(parent, point=None):
    finite,_,scale,_ = cubes.mixed._populations(parent)
    n = cubes.N
    rows = {}
    for d in (4,5,6):
        lower = inventory(d)
        for branch,label in ((False,"connected"),(True,"branched")):
            for k,cost in enumerate(lower[label],3):
                if cost:
                    upper = _upper(finite,scale/n**3,n,d,k,branch,point)
                    rows[f"d{d}_{label}_k{k}"] = conic.plus(upper,{f"compact_cube_f{d}":F(-cost)})
    return rows


def local_checks():
    direct = 0
    for kind in ("A","D","E"):
        r,n = 6,8
        graph = data.graph(kind,r)
        arms,sizes = _arm_labels(graph)
        for a,b in combinations(range(r),2):
            tree = [(a,())]
            while tree:
                node,previous = tree.pop()
                if node == b:
                    forbidden = set(previous[1:])
                    break
                tree.extend((v,previous+(node,)) for v in graph[node] if v not in previous)
            missing = tuple(s for i,s in enumerate(sizes) if i not in {arms.get(a),arms.get(b)})
            for d in (4,5,6):
                extra = tuple(combinations(set(range(n))-{a,b}, d-2))
                for k in range(3,d+1):
                    eligible = [u for u in extra if not forbidden.intersection(u)
                                and 2+sum(v<r for v in u) >= k]
                    if completion_count(n,d,r,len(forbidden),k) != len(eligible):
                        raise ValueError("Direct marked-set connected count disagrees")
                    if sizes:
                        covers = sum(set(range(len(sizes))) <= {arms.get(v) for v in (*u,a,b)}
                                     for u in eligible)
                        if completion_count(n,d,r,len(forbidden),k,tuple(sorted(missing))) != covers:
                            raise ValueError("Direct three-arm count disagrees")
                    direct += 1
    totals = {d:inventory(d) for d in (4,5,6)}
    if totals[4]["connected"][0] < 1 or totals[6]["branched"][0] < 1:
        raise ValueError("Forced tesseract connected or six-cube branching charges disappeared")
    return dict(tail_domain="every integer n >= d", marked_subset_checks=direct,
                cube_sign_inventories=totals)
