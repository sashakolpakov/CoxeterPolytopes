"""Acute ridge and joint-facet incidence budgets for actual compact d-cubes.

Opposite facets of a finite-volume combinatorial cube have ultraparallel
intrinsic planes. An elliptic normal pair gives a common face by acute
projection; for a parallel pair their sum is a future common null point
of the closed chamber. Either contradicts the cubical face lattice. Any
two pairs of opposite facets must therefore have at least one acute
crossing, since two orthogonal indefinite planes violate index one.

Choose one such crossing for each pair of axes. If one signed facet is
used by m axes, its k-subsets give binom(m,k)*2**(d-1-k) vertex flags,
each with k acute dihedrals at that central facet. The two signs of an
axis serve d-1 axes together. Convexity on the integers puts their least
total cost at the balanced split. A cubical vertex is an actual vertex;
at a finite vertex the d active directions are a d-subset of its n
native marks. Other marked directions see the central one precisely
along paths whose interiors contain only supporting (white) nodes.
The other k visible marks form an antichain in the native tree rooted at
the central mark. Native types have at most three leaves, so at most three
other marks are visible at once. At either signed facet, choose the signs
across all axes it serves simultaneously. This bounds m by three, so a
compact cubical face has dimension at most seven.

The same cutoff holds for cubical faces with ideal vertices. A simplex
face of the product-of-simplices cusp link varies in a single affine
factor. Affine cycles have at most two visible marks and trees at most
three except affine D. In an affine D tree four distinct visible marked
neighbors require the central mark on the fork-to-fork path, with the
four tip vertices themselves marked and the rest of that path white.
The four terminal arms have length one, including affine D4 with a
single common fork. This leaves exactly five marks, impossible at d>=6.
The supply coefficients below use only compact cubes and finite ends.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import comb

from . import conic, data, three_face_cube_flags as cubes

N = cubes.N
MAX_CUBE_DIMENSION = 7
BANK = "hypercube_direction_supply"
SOURCES = tuple(sorted({*cubes.SOURCES, "research/global_formulation/three_face_cube_flags.py",
                        "research/global_formulation/hypercube_direction_supply.py"}))


def subface_multiplicity(d, k):
    if not 0 <= k <= d:
        raise ValueError("Invalid cubical subface dimension")
    return 2**(d-k) * comb(d,k)


def coface_capacity(n, d, k):
    """A positive k-face has a spherical simplex link."""
    if not 1 <= k <= d <= n:
        raise ValueError("Invalid positive subface or coface dimension")
    return comb(n-k,d-k)


def fan_demand(d, k):
    """Minimum central-facet k-fans per cube (each acute ridge has two centers)."""
    if not 1 <= k <= 3 or d < 3:
        raise ValueError("Invalid cubical fan degree")
    a,b=(d-1)//2,d//2
    if b<k:
        return 0
    return d * 2**(d-1-k) * (comb(a,k)+comb(b,k))


def _product(left,right):
    result=Counter()
    for (i,h),a in left.items():
        for (j,l),b in right.items():
            if i+j<=3:
                result[i+j,h+l]+=a*b
    return result


@cache
def _tree_histogram(kind,rank):
    """Number of rooted k-antichains by size of their union of interior paths."""
    graph=data.graph(kind,rank)
    if sum(map(len,graph))!=2*(rank-1):
        raise ValueError("A spherical component must be a tree")

    @cache
    def branch(node,parent):
        product={(0,0):1}
        for nxt in graph[node]-{parent}:
            product=_product(product,branch(nxt,node))
        result=Counter({(0,0):1,(1,0):1})
        for (k,l),count in product.items():
            if k:
                result[k,l+1]+=count
        return result

    counts=Counter()
    for root in range(rank):
        product={(0,0):1}
        for nbr in graph[root]:
            product=_product(product,branch(nbr,root))
        counts.update(product)
    return counts


def _supply(histogram,n,d,k):
    return sum(count*comb(n-k-1-l,d-k-1) for (j,l),count in histogram.items() if j==k)


def _square_ridge_upper(parent,d,point):
    """Condition unordered pair flags on the actual compact square at that corner."""
    finite,_,scale,_=cubes.mixed._populations(parent)
    unit=scale/N**3
    upper={}
    for group,mass in enumerate(cubes._compact_masses()):
        hist={t:cubes._histogram(*t)[group] for t in finite}
        # theta*observed mass plus rebates for all native pairs above theta.
        costs={l:comb(N-2-l,d-2) for table in hist.values() for l in table}
        theta=max(costs.values(),default=0)
        if point is not None:
            pop=Counter()
            for t,slot in finite.items():
                if point[slot]:
                    for l,count in hist[t].items():
                        pop[costs[l]]+=unit*point[slot]*count
            observed=conic.value(mass,point)
            theta=min({0,theta,*pop},key=lambda h:(h*observed+sum(v*(c-h) for c,v in pop.items() if c>h),h))
        native={}
        for t,slot in finite.items():
            rebate=sum(n*max(0,costs[l]-theta) for l,n in hist[t].items())
            if rebate:
                native[slot]=unit*rebate
        upper=conic.plus(upper,conic.times(theta,mass),native)
    return conic.times(Fraction(2,fan_demand(d,1)),upper)


def upper_forms(parent,dimension,point=None):
    """Each returned form separately dominates H_d, normalized per two-face."""
    d=dimension
    if not 3<=d<=N:
        raise ValueError("Use cubical face dimensions 3 through the ambient dimension")
    if d>MAX_CUBE_DIMENSION:
        return {"axis_degree_cutoff":{}}
    finite,_,scale,_=cubes.mixed._populations(parent)
    rows={"compact_square_ridge":_square_ridge_upper(parent,d,point)}
    for k in range(1,4):
        demand=fan_demand(d,k)
        if demand:
            unit=scale/(N**3*demand)
            rows[f"native_{k}_fan"]={slot:unit*count for t,slot in finite.items()
                                    if (count:=_supply(_tree_histogram(*t),N,d,k))}
    return rows


def local_checks():
    fixtures=(("A",6),("D",6),("E",6))
    for t in fixtures:
        g=data.graph(*t)
        n=t[1]
        for d in range(3,n+1):
            counted=Counter()
            for chosen in combinations(range(n),d):
                active=set(chosen)
                for center in chosen:
                    todo=list(g[center])
                    seen={center}
                    visible=0
                    while todo:
                        node=todo.pop()
                        if node in seen:
                            continue
                        seen.add(node)
                        if node in active:
                            visible+=1
                        else:
                            todo.extend(g[node]-seen)
                    if visible>3:
                        raise ValueError("Spherical transverse degree exceeded three")
                    for k in range(1,min(3,d-1)+1):
                        counted[k]+=comb(visible,k)
            if any(counted[k]!=_supply(_tree_histogram(*t),n,d,k) for k in counted):
                raise ValueError("Native fan polynomial disagrees with exhaustive markings")
    for d in range(3,8):
        for k in range(1,4):
            worst=min(comb(a,k)+comb(d-1-a,k) for a in range(d))
            if fan_demand(d,k)!=(d*2**(d-1-k)*worst if worst else 0):
                raise ValueError("Signed-axis balanced count differs")
    return dict(spherical_tree_fixtures=len(fixtures),compact_and_ideal_cube_dimension_cutoff=8,
                tesseract_one_fans=fan_demand(4,1),tesseract_two_fans=fan_demand(4,2))
